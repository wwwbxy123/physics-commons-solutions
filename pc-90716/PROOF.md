# Zero-Temperature Stationary Measure, Stochastic Potential, and Joint-Limit Ordering in the 2D Katz–Lebowitz–Spohn Driven Lattice Gas

## Status and Scope

This document establishes a rigorous **partial result** on the exact continuous-time two-dimensional Katz–Lebowitz–Spohn (KLS) driven lattice gas defined in PC-90716 (half filling, forward-only jumps of rate $1$ along $+x$, Metropolis transverse exchanges with $H = -4 \sum_{\langle i,j\rangle} n_i n_j$ at inverse temperature $\beta > 0$). It does **not** use the fast-rate limit, mean-field approximations, or any equilibrium Gibbs/FKG input.

- **What is proved.** For every rectangular torus $\Lambda_{L_x, L_y} = (\mathbb{Z}/L_x\mathbb{Z}) \times (\mathbb{Z}/L_y\mathbb{Z})$ with integers $L_x \ge L_y \ge 4$ and $L_y$ even (including every square torus $L_x = L_y = L \ge 4$ even of PC-90716), we prove:
  1. The exact zero-temperature limit $\mu_\infty = \lim_{\beta \to \infty} \mu_{\beta, L_x, L_y}$ exists and has support $\mathcal{T}_{L_x, L_y}$, the set of all row-constant ("thick") longitudinal multi-strip configurations whose maximal cyclic runs of full and empty rows all have length at least $2$; moreover, the exact Freidlin–Wentzell stochastic potential takes values $\Delta V(n) \in \{0, 3, 4\}$ when $L_y = 4$ and precisely the four values $\Delta V(n) \in \{0, 2, 3, 4\}$ when $L_y \ge 6$, with explicit membership; for the finite-drive Metropolis chain the entire limiting measure $\mu_\infty$ (and all leading coefficients) is identically invariant for every $E > 12$, at $E = 12$ the support $\mathcal{T}_{L_x, L_y}$ and $\Delta V$ are unchanged, and for every $E \in (0, 12)$ (with $L_x$ even) every vertical single strip becomes an isolated cost-$0$ sink (Theorem 1).
  2. Exact square-torus consequences: exact enumeration and asymptotics $|\mathcal{T}_L| \sim (\sqrt{2\sqrt{5}/\pi}/\phi)\,\phi^L/\sqrt{L}$, strict persistence of exponentially many non-ground-state configurations with extensive energy excess up to $L^2 - O(L)$ and strict inequality $0 < m(\infty; L) < \frac{2}{L\sin(\pi/L)}$ for all even $L \ge 8$, the exact decay jump $1 - \mu_{\beta, 4}(\mathcal{T}_4) = \Theta(e^{-12\beta})$ versus $1 - \mu_{\beta, L}(\mathcal{T}_L) = \Theta_L(e^{-8\beta})$ for all even $L \ge 6$, the exact rational $4 \times 4$ one-defect coefficient $\lim_{\beta\to\infty} e^{12\beta} \mu_{\beta, 4}(B_1 \setminus \mathcal{T}_4) = 1696/13$, and $\mu_{\beta, L}(z_{\mathrm{vert}}) = \Theta_L(e^{-16\beta})$ for vertical single strips (Theorem 2).
  3. An explicit non-asymptotic bound $\mu_{\beta, L_x, L_y}(\mathcal{T}_{L_x, L_y}^c) \le (2 L_x L_y)^{150 L_x^3 L_y^2} e^{-c(L_y)\beta}$ with $c(4) = 12$ and $c(L_y) = 8$ for $L_y \ge 6$, yielding joint-limit longitudinal ordering on square tori whenever $\beta(L) \ge 57 L^5 \ln L$ and full single-strip ordering on finite-width strips $L_y \in \{4, 6\}$ as $L_x \to \infty$ whenever $\beta(L_x) \ge 601 L_x^3 \ln L_x$ (for $L_y = 4$) or $\beta(L_x) \ge 2026 L_x^3 \ln L_x$ (for $L_y = 6$) (Theorem 3 and Corollaries 3.1–3.2).
- **What remains open.** Milestone 1 ($\chi_\perp(\beta; L) \to \infty$ as $L \to \infty$ at fixed $\beta$), the main Task ($\liminf_{L\to\infty,\, L\text{ even}} m(\beta; L) > 0$ at fixed $\beta$), and Beyond (a)–(b) at fixed $\beta$ remain **open**. In addition, the value of $\lim_{L\to\infty} m(\infty; L)$ in the iterated limit $\lim_{L\to\infty} \lim_{\beta\to\infty}$ remains open, because it depends on the $L$-asymptotics of hitting probabilities among the elements of $\mathcal{T}_L$ under the cost-$0$ chain. The order of limits in Theorem 1 ($\beta \to \infty$ at fixed $L$) and Corollary 3.1 ($\beta(L) \ge 57 L^5 \ln L$) is not the fixed-$\beta$ thermodynamic limit of the Task; indeed, Theorem 2 explains a structural obstacle to naive low-temperature Peierls or local-generator arguments, since every thick multi-strip configuration sits at the same depth $e^{-16\beta}$ as a single strip despite carrying extensive energetic excess over $H_{\min}(L)$.
- **Role of computation.** Every theorem and lemma is proved analytically below. The accompanying exact-arithmetic script `verify.py` uses only standard-library integers and rationals (no floating-point arithmetic) to cross-check the algebraic formulas, the $12{,}870$-state $4 \times 4$ model, the $5$-symbol transition table, the explicit giant-sea paths, the sink-SCC classification and $\Delta V$ tier counts on five tori, large-$L$ counterexamples/traps up to $L = 18$, the $B_1^{\mathrm{adj}}$ arborescence bounds up to $L = 16$, the $\mathbb{Q}(\sqrt{5})$ Laplace constants, the exact $4 \times 4$ rational coefficient $1696/13$, and all integer inequalities in Section 8.

---

## 1. Model, Notation, and Main Results

Fix integers $L_x \ge L_y \ge 4$ with $L_y$ even, and write $\Lambda = \Lambda_{L_x, L_y} = (\mathbb{Z}/L_x\mathbb{Z}) \times (\mathbb{Z}/L_y\mathbb{Z})$, with first coordinate $x$ along the drive and second coordinate $y$ transverse to the drive. Set $N := L_x L_y / 2$ and $\Delta := 2 L_x L_y \ge 32$. The half-filled configuration space is

$$
\Omega = \Omega_{L_x, L_y} := \Bigl\{ n \in \{0,1\}^{\Lambda} : \sum_{i \in \Lambda} n_i = N \Bigr\}, \qquad s_i := 2 n_i - 1 \in \{-1, +1\}. \tag{1}
$$

The lattice-gas Hamiltonian is

$$
H(n) := -4 \sum_{\langle i, j \rangle} n_i n_j, \tag{2}
$$

summed over the $\Delta = 2 L_x L_y$ unordered nearest-neighbor pairs $\langle i, j \rangle$ of $\Lambda$. Since every site has degree $4$ and $\sum_i n_i = L_x L_y / 2$,

$$
\sum_{\langle i, j \rangle} s_i s_j = 4 \sum_{\langle i, j \rangle} n_i n_j - 2 \sum_{\langle i, j \rangle} (n_i + n_j) + 2 L_x L_y = 4 \sum_{\langle i, j \rangle} n_i n_j - 2 L_x L_y,
$$

so $H(n) = -\sum_{\langle i, j \rangle} s_i s_j - 2 L_x L_y$.

For $\beta \in (0, \infty)$, let $(X_t)_{t \ge 0}$ be the continuous-time Markov chain on $\Omega$ with generator $Q_\beta = (q_\beta(n, n'))_{n, n' \in \Omega}$: for each site $i \in \Lambda$ and $e \in \{(1,0), (0,1)\}$ with $n_i \ne n_{i+e}$, the exchange $n \mapsto n^{i, i+e}$ occurs at rate

$$
q_\beta(n, n^{i, i+e}) =
\begin{cases}
1, & e = (1,0),\ n_i = 1,\ n_{i+e} = 0,\\
0, & e = (1,0),\ n_i = 0,\ n_{i+e} = 1,\\
\min\bigl(1, e^{-\beta (H(n^{i, i+e}) - H(n))}\bigr), & e = (0,1),
\end{cases} \tag{3}
$$

and all other off-diagonal rates vanish; diagonal entries are $q_\beta(n, n) = -\lambda_\beta(n)$ with $\lambda_\beta(n) := \sum_{n' \ne n} q_\beta(n, n') \le \Delta$ (each of the $\Delta$ undirected edges carries at most one directed transition of rate at most $1$).

For every $\beta \in (0, \infty)$, $Q_\beta$ is irreducible on $\Omega$: within each column, adjacent transverse exchanges have rate at least $e^{-12\beta} > 0$ and generate all permutations of the column, so any particle can be moved to any row; forward horizontal jumps of rate $1$ then move any particle from column $x$ to column $x + 1$ once the destination is vacated (by cycling any particles blocking a chosen row forward, or permuting the empty site in column $x + 1$ into the same row), so any column-occupation vector is reachable, and permuting within columns reaches any target configuration. Hence $Q_\beta$ admits a unique stationary probability measure $\mu_\beta = \mu_{\beta, L_x, L_y}$.

For finite drive $E \in (0, \infty)$, we also consider the Metropolis generator $Q_{\beta, E}$ obtained by replacing the $e = (1,0)$ rates in (3) with $w(\beta(\Delta H + E\ell))$, where $w(z) := \min(1, e^{-z})$, $\Delta H := H(n^{i, i+e}) - H(n)$, and $\ell = -1$ if $(n_i, n_{i+e}) = (1, 0)$ (jump in $+x$), $\ell = +1$ if $(n_i, n_{i+e}) = (0, 1)$ (jump in $-x$), with unique stationary measure $\mu_{\beta, E}$.

Define the small parameter

$$
\varepsilon := e^{-4\beta} \in (0, 1). \tag{4}
$$

The transverse Fourier mode, magnetization, and susceptibility are

$$
\varphi_{L_x, L_y}(n) := \sum_{(x,y) \in \Lambda} e^{2\pi i y / L_y} s_{(x,y)}, \quad
m(\beta; L_x, L_y) := \frac{\mathbb{E}_{\mu_\beta}[|\varphi_{L_x, L_y}|]}{L_x L_y}, \quad
\chi_\perp(\beta; L_x, L_y) := \frac{\mathbb{E}_{\mu_\beta}[|\varphi_{L_x, L_y}|^2]}{L_x L_y}, \tag{5}
$$

which coincide with the quantities $H_L, \mu_{\beta, L}, \varphi_L, m(\beta; L), \chi_\perp(\beta; L)$ of PC-90716 when $L_x = L_y = L$.

**Definition 1.1 (Row-constant and thick configurations).** A configuration $z \in \Omega$ is *row-constant* if $z_{(x,y)} = z_{(0,y)}$ for all $(x,y) \in \Lambda$. It is *thick* if it is row-constant and every maximal contiguous cyclic run of full rows ($z_{(0,y)} = 1$) and every maximal contiguous cyclic run of empty rows ($z_{(0,y)} = 0$) in $\mathbb{Z}/L_y\mathbb{Z}$ has length at least $2$. Denote the set of thick configurations by $\mathcal{T} = \mathcal{T}_{L_x, L_y}$, and write $\mathcal{T}_L := \mathcal{T}_{L, L}$. A *single horizontal strip* is a configuration in $\mathcal{T}$ with exactly one maximal run of full rows (hence of length $L_y / 2$); when $L_x$ is even, a *single vertical strip* is a configuration with $z_{(x,y)} = \mathbf{1}_{x \in I}$ for a contiguous cyclic arc $I \subset \mathbb{Z}/L_x\mathbb{Z}$ of length $L_x / 2$.

Clearly $\mathcal{T}_{L_x, 4}$ consists solely of the $4$ single horizontal strips, $\mathcal{T}_{L_x, 6}$ consists solely of the $6$ single horizontal strips, and for $L_y \ge 8$ even $\mathcal{T}_{L_x, L_y}$ strictly contains the $L_y$ single horizontal strips (since runs of length $2, 2, 2, 2$ are allowed).

As shown in Section 2, every transition with $q_\beta(n, n') > 0$ has rate $\varepsilon^{c(n, n')}$ for an integer $c(n, n') \in \{0, 1, 2, 3\}$. Letting $\mathcal{A}(n)$ be the set of spanning in-arborescences of $\Omega$ rooted at $n$ using edges with $q_\beta > 0$, define $c(T) := \sum_{(u,v) \in T} c(u, v)$, $V(n) := \min_{T \in \mathcal{A}(n)} c(T)$, $V_{\min} := \min_{n \in \Omega} V(n)$, and $\Delta V(n) := V(n) - V_{\min} \in \mathbb{Z}_{\ge 0}$. Using the families $\mathcal{S}_0^{\mathrm{adj}}(z)$, $B_1^{\mathrm{adj}, 3}(z)$ (for $z \in \mathcal{T}$), $\mathcal{S}_0^{(2)}$, level-1 traps $K_1, \dots, K_q$ with basins $\widehat{K}_j$ and sink unions $S_{K_j} := \bigcup_{C \in K_j} C$, and $\mathcal{S}_0^{(1)}$ defined explicitly in Section 6, we state our main theorems.

**Theorem 1 (Exact zero-temperature limit, stochastic potential, and finite-drive invariance).** *Let $L_x \ge L_y \ge 4$ with $L_y$ even.*

1. *The limit $\mu_\infty := \lim_{\beta \to \infty} \mu_{\beta, L_x, L_y}$ exists and satisfies $\mathrm{supp}(\mu_\infty) = \mathcal{T}_{L_x, L_y}$.*
2. *For every $n \in \Omega$, there is an explicit rational number $a_n > 0$ (depending only on $L_x, L_y, n$) such that $\mu_\beta(n) = (a_n + O(e^{-4\beta})) e^{-4\beta \Delta V(n)}$ as $\beta \to \infty$, with $a_n = \mu_\infty(n)$ for $n \in \mathcal{T}$ and $\Delta V(n) \in \{0, 2, 3, 4\}$ determined by the exact partition*
   $$
   \begin{aligned}
   \Delta V(n) = 0 &\iff n \in \mathcal{T},\\
   \Delta V(n) = 2 &\iff n \in \bigcup_{z \in \mathcal{T}} \bigcup_{C \in \mathcal{S}_0^{\mathrm{adj}}(z)} C \;\cup\; \bigcup_{C \in \mathcal{S}_0^{(2)}} C \;\cup\; \bigcup_{j=1}^q S_{K_j},\\
   \Delta V(n) = 3 &\iff n \in \bigcup_{C \in \mathcal{S}_0^{(1)}} C \;\cup\; \bigcup_{j=1}^q (\widehat{K}_j \setminus S_{K_j}) \;\cup\; \bigcup_{z \in \mathcal{T}} B_1^{\mathrm{adj}, 3}(z),\\
   \Delta V(n) = 4 &\iff n \text{ lies in none of the sets above.}
   \end{aligned} \tag{6}
   $$
   *In particular, no configuration has $\Delta V(n) = 1$, and when $L_y = 4$ the sets $\mathcal{S}_0^{\mathrm{adj}}(z)$, $\mathcal{S}_0^{(2)}$, and $\{K_j\}$ are empty (so $\Delta V(n) = 2$ is also empty), while $\mathcal{S}_0^{(1)}$ consists solely of the two alternating row-constant configurations.*
3. *For every finite drive $E > 12$ and every $n \in \Omega$,*
   $$
   \mu_{\beta, E}(n) = \bigl(a_n + O(e^{-\min(4, E-12)\beta})\bigr) e^{-4\beta \Delta V(n)} \qquad (\beta \to \infty), \tag{7}
   $$
   *with the exact same coefficients $a_n$ and exponents $\Delta V(n)$ as at $E = \infty$; hence $\lim_{\beta \to \infty} \mu_{\beta, E} = \mu_\infty$ as probability measures on $\Omega$. At $E = 12$, $\mu_{\beta, 12}(n) = \Theta(e^{-4\beta \Delta V(n)})$ holds for every $n \in \Omega$ with the same $\Delta V(n)$, and $\lim_{\beta \to \infty} \mu_{\beta, 12}$ exists with support $\mathcal{T}$. Conversely, whenever $L_x$ is even and $E \in (0, 12)$, every single vertical strip is an isolated sink of the cost-$0$ graph of $Q_{\beta, E}$ with minimum exit cost $(12 - E)/4 > 0$ in units of $4\beta$ (i.e., exit rate $e^{-\beta(12 - E)} = \varepsilon^{(12 - E)/4}$).*

**Theorem 2 (Consequences on the square torus $\Lambda_L$).** *Let $L \ge 4$ be an even integer, and let $\phi := (1 + \sqrt{5})/2$.*

1. *The cardinality of $\mathcal{T}_L$ (and of $\mathcal{T}_{L_x, L}$ for any $L_x \ge L$) is*
   $$
   |\mathcal{T}_L| = \sum_{k=1}^{\lfloor L/4 \rfloor} \frac{L}{k} \binom{L/2 - k - 1}{k - 1}^2. \tag{8}
   $$
   *With Fibonacci numbers $F_1 = F_2 = 1$, $F_{n+1} = F_n + F_{n-1}$, one has $|\mathcal{T}_L| \ge \frac{16}{L} F_{L/2 - 1}^2$ for all even $L \ge 4$, and as $L \to \infty$ through even integers,*
   $$
   |\mathcal{T}_L| \sim \frac{\sqrt{2\sqrt{5}/\pi}}{\phi}\, \frac{\phi^L}{\sqrt{L}}. \tag{9}
   $$
2. *The ground states of $H_L$ on $\Omega_L$ are precisely the $2L$ single (horizontal or vertical) strips, with $H_{\min}(L) := \min_{\Omega_L} H_L = -4 L^2 + 4 L$. Every $z \in \mathcal{T}_L$ having $k$ maximal full runs satisfies $H_L(z) = -4 L^2 + 4 k L$, with energy excess $4(k - 1)L$ ranging up to $4(\lfloor L/4 \rfloor - 1)L$ (equal to $L^2 - 4L$ if $4 \mid L$ and $L^2 - 6L$ if $L \equiv 2 \pmod 4$). Consequently, for every even $L \ge 8$, $\mathbb{E}_{\mu_{\infty, L}}[H_L] > H_{\min}(L)$ strictly, whereas the zero-drive equilibrium limit $\mu_{\infty, L}^{\mathrm{eq}}$ is uniform on the $2L$ single strips (with $m^{\mathrm{eq}}(\infty; L) = \frac{1}{L\sin(\pi/L)} \to 1/\pi$).*
3. *For every $n \in \Omega_L$, $|\varphi_L(n)| \le \frac{2L}{\sin(\pi/L)}$, with equality if and only if $n$ is one of the $L$ single horizontal strips. For $L \in \{4, 6\}$, $\mu_{\infty, L}$ is uniform on the $L$ single horizontal strips, giving $m(\infty; 4) = 1/\sqrt{2}$ and $m(\infty; 6) = 2/3$. For every even $L \ge 8$,*
   $$
   0 < m(\infty; L) := \lim_{\beta \to \infty} m(\beta; L) < \frac{2}{L \sin(\pi/L)}. \tag{10}
   $$
4. *For $L = 4$, letting $B_1 := \bigcup_{z \in \mathcal{T}_4} B_1^{\mathrm{adj}}(z)$ (so $|B_1 \setminus \mathcal{T}_4| = 256$), one has*
   $$
   \lim_{\beta \to \infty} e^{12\beta} \mu_{\beta, 4}(B_1 \setminus \mathcal{T}_4) = \frac{1696}{13}, \tag{11}
   $$
   *and $1 - \mu_{\beta, 4}(\mathcal{T}_4) = \Theta(e^{-12\beta})$ (with leading coefficient $\frac{1696}{13} + \lim_{\beta\to\infty} e^{12\beta}\mu_{\beta, 4}(\{\mathrm{alt}_0, \mathrm{alt}_1\}) > \frac{1696}{13}$). For every even $L \ge 6$, $1 - \mu_{\beta, L}(\mathcal{T}_L) = \Theta_L(e^{-8\beta})$. For every even $L \ge 4$, each single vertical strip $z_{\mathrm{vert}}$ satisfies $\mu_{\beta, L}(z_{\mathrm{vert}}) = \Theta_L(e^{-16\beta})$.*

**Theorem 3 (Explicit finite-volume tail bound).** *For all integers $L_x \ge L_y \ge 4$ with $L_y$ even and all $\beta \in (0, \infty)$, with $\Delta = 2 L_x L_y$,*

$$
\mu_{\beta, L_x, L_y}(\mathcal{T}_{L_x, L_y}^c) \le \Delta^{150 L_x^3 L_y^2}\, e^{-c(L_y)\beta}, \qquad c(L_y) := \begin{cases} 12, & L_y = 4,\\ 8, & L_y \ge 6. \end{cases} \tag{12}
$$

**Corollary 3.1 (Joint-limit longitudinal ordering on $\Lambda_L$).** *For every even integer $L \ge 4$ and every $\beta(L) \ge 57 L^5 \ln L$, one has $\mu_{\beta(L), L}(\mathcal{T}_L^c) \le L^{-6 L^5}$; in particular, letting $L \to \infty$ through even integers, $\mu_{\beta(L), L}(\mathcal{T}_L^c) \to 0$. In particular, writing $B_\parallel(n) := \sum_{(x,y) \in \Lambda_L} \mathbf{1}_{n_{(x,y)} \ne n_{(x+1,y)}}$, $\bar{s}_y := L^{-1} \sum_x s_{(x,y)}$, and $\tilde{G}_L(k) := L^{-2} \mathbb{E}_{\mu_{\beta(L), L}}\bigl[\bigl|\sum_{(x,y)} e^{2\pi i k y / L} s_{(x,y)}\bigr|^2\bigr]$, one has*

$$
\mathbb{E}_{\mu_{\beta(L), L}}[B_\parallel] \to 0, \qquad
\min_{x \in \mathbb{Z}/L\mathbb{Z}} \mathbb{E}_{\mu_{\beta(L), L}}[s_{(0,0)} s_{(x,0)}] \to 1, \qquad
\mathbb{E}_{\mu_{\beta(L), L}}[\bar{s}_0^2] \to 1, \qquad
\max_{1 \le k \le L-1} \tilde{G}_L(k) \ge \frac{L^2}{L - 1}\bigl(1 - L^{-6 L^5}\bigr) \to \infty. \tag{13}
$$

**Corollary 3.2 (Full single-strip ordering on finite-width strips).** *Fix $L_y \in \{4, 6\}$, and let $L_x \ge L_y$ diverge with $\beta(L_x) \ge 601 L_x^3 \ln L_x$ for $L_y = 4$ (resp. $\beta(L_x) \ge 2026 L_x^3 \ln L_x$ for $L_y = 6$). Then $\mu_{\beta(L_x), L_x, L_y}(\mathcal{T}_{L_x, L_y}^c) \le L_x^{-12 L_x^3}$ (resp. $\le L_x^{-8 L_x^3}$), each of the $L_y$ single horizontal strips receives probability $L_y^{-1}(1 - \mu_{\beta(L_x), L_x, L_y}(\mathcal{T}_{L_x, L_y}^c)) \to L_y^{-1}$, and*

$$
m(\beta(L_x); L_x, 4) \to \frac{1}{\sqrt{2}}, \quad \frac{\chi_\perp(\beta(L_x); L_x, 4)}{L_x} \to 2; \qquad
m(\beta(L_x); L_x, 6) \to \frac{2}{3}, \quad \frac{\chi_\perp(\beta(L_x); L_x, 6)}{L_x} \to \frac{8}{3}. \tag{14}
$$

*(The first seven values of (8) are $|\mathcal{T}_4| = 4$, $|\mathcal{T}_6| = 6$, $|\mathcal{T}_8| = 12$, $|\mathcal{T}_{10}| = 30$, $|\mathcal{T}_{12}| = 70$, $|\mathcal{T}_{14}| = 168$, and $|\mathcal{T}_{16}| = 412$.)*

---

## 2. Transition Costs and the Markov Chain Tree Theorem

**Lemma 2.1 (Transition costs and duality).** *Assume $L_x \ge L_y \ge 4$.*
1. *For any $n \in \Omega$, any $a = (x, y) \in \Lambda$ with $n_a = 1$, and any $s \in \{-1, +1\}$ such that $b = (x, y + s)$ has $n_b = 0$, the three sites $(x - 1, y), (x + 1, y), (x, y - s)$ (neighbors of $a$ other than $b$) and $(x - 1, y + s), (x + 1, y + s), (x, y + 2s)$ (neighbors of $b$ other than $a$) are six pairwise distinct sites of $\Lambda$ disjoint from $\{a, b\}$. Writing $d_a$ and $d_b$ for the numbers of occupied sites in these two triples, one has*
   $$
   H(n^{a, b}) - H(n) = 4(d_a - d_b), \qquad q_\beta(n, n^{a, b}) = \varepsilon^{c(n, n^{a, b})}, \qquad c(n, n^{a, b}) := \max(0, d_a - d_b) \in \{0, 1, 2, 3\}. \tag{15}
   $$
   *For any horizontal jump $n \mapsto n^{i, i + (1, 0)}$ with $n_i = 1, n_{i + (1, 0)} = 0$, the same formula gives $H(n^{i, i + (1, 0)}) - H(n) = 4(d_i - d_{i + (1, 0)}) \in \{-12, -8, -4, 0, 4, 8, 12\}$; under $Q_\beta$, its rate is $1 = \varepsilon^0$, so we assign $c(n, n^{i, i + (1, 0)}) := 0$.*
2. *The involution $\mathcal{J} : \Omega \to \Omega$ defined by $(\mathcal{J} n)_{(x, y)} := 1 - n_{(-x, y)}$ preserves $Q_\beta$ and $Q_{\beta, E}$ (i.e., $q_\beta(\mathcal{J} n, \mathcal{J} n') = q_\beta(n, n')$ and $q_{\beta, E}(\mathcal{J} n, \mathcal{J} n') = q_{\beta, E}(n, n')$ for all $n, n'$), as do lattice translations in $\mathbb{Z}/L_x\mathbb{Z} \times \mathbb{Z}/L_y\mathbb{Z}$ and the transverse reflection $y \mapsto -y$.*

*Proof.* Since $L_x \ge 4$, $x - 1, x, x + 1$ are distinct in $\mathbb{Z}/L_x\mathbb{Z}$; since $L_y \ge 4$, $y - s, y, y + s, y + 2s$ are distinct in $\mathbb{Z}/L_y\mathbb{Z}$. Hence all eight sites $\{a, b\} \cup N(a) \cup N(b)$ are distinct, where $N(a)$ denotes the $4$ neighbors of $a$. Moving the particle from $a$ to $b$ destroys the $d_a$ occupied bonds between $a$ and $N(a) \setminus \{b\}$, creates the $d_b$ occupied bonds between $b$ and $N(b) \setminus \{a\}$, leaves the bond $\{a, b\}$ occupied by one particle before and after, and leaves all other bonds unchanged. Thus $\Delta H = 4(d_a - d_b)$, and $\min(1, e^{-4\beta(d_a - d_b)}) = \varepsilon^{\max(0, d_a - d_b)}$. The horizontal case is identical.

For (2), $\mathcal{J}$ preserves $N = L_x L_y / 2$ and $\sum_{\langle i, j \rangle} s_i s_j$, hence preserves $H$ and $\Delta H$. A transverse exchange maps to a transverse exchange with the same $\Delta H$. A particle jump $(x, y) \to (x + 1, y)$ replaces $(n_{(x,y)}, n_{(x+1,y)}) = (1, 0)$ by $(0, 1)$, so under $\mathcal{J}$ it replaces $((\mathcal{J}n)_{(-x-1, y)}, (\mathcal{J}n)_{(-x, y)}) = (1, 0)$ by $(0, 1)$, which is again a particle jump in $+x$ (same $\ell = -1$); similarly backward jumps map to backward jumps. Translations and $y \mapsto -y$ trivially preserve both $H$ and $\ell$. $\square$

We next record a self-contained proof of the Markov Chain Tree Theorem (used for Theorem 1).

**Lemma 2.2 (Markov Chain Tree Theorem).** *Let $Q = (q(u, v))_{u, v \in \Omega}$ be the generator of an irreducible continuous-time Markov chain on a finite set $\Omega$. For each $z \in \Omega$, let $\mathcal{A}(z)$ denote the set of spanning in-arborescences rooted at $z$ (acyclic directed spanning subgraphs in which $z$ has out-degree $0$ and every $u \ne z$ has out-degree $1$, restricted to edges with $q(u, v) > 0$). Put $w(T) := \prod_{(u, v) \in T} q(u, v)$ and $W(z) := \sum_{T \in \mathcal{A}(z)} w(T)$. Then $W(z) > 0$ for all $z \in \Omega$, and the unique stationary probability measure is $\mu(z) = W(z) / \sum_{u \in \Omega} W(u)$.*

*Proof.* By irreducibility, every $u \in \Omega$ has a directed path of positive-rate edges to $z$; a reverse breadth-first search from $z$ yields an element of $\mathcal{A}(z)$, so $W(z) > 0$. Fix $z \in \Omega$ and let $\mathcal{U}(z)$ be the set of directed spanning subgraphs $U$ of $(\Omega, \{q > 0\})$ in which every vertex has out-degree $1$ and $U$ contains a unique directed cycle, which passes through $z$; set $w(U) := \prod_{(u,v) \in U} q(u, v)$. For any $T \in \mathcal{A}(z)$ and any $y \ne z$ with $q(z, y) > 0$, adding the edge $(z, y)$ creates a unique directed cycle (namely $z \to y$ followed by the unique $T$-path from $y$ to $z$), producing an element of $\mathcal{U}(z)$; conversely, deleting the unique outgoing edge from $z$ in $U \in \mathcal{U}(z)$ recovers $T \in \mathcal{A}(z)$. Thus $\sum_{U \in \mathcal{U}(z)} w(U) = \sum_{y \ne z} W(z) q(z, y)$. On the other hand, every $U \in \mathcal{U}(z)$ contains a unique edge $(x, z)$ lying on its unique directed cycle (with $x \ne z$); deleting $(x, z)$ breaks the cycle and turns $U$ into a spanning in-arborescence rooted at $x$ (since every vertex reaches the cycle and then follows the remaining cycle path to $x$). Conversely, adding $(x, z)$ with $q(x, z) > 0$ to any $T' \in \mathcal{A}(x)$ yields a unique $U \in \mathcal{U}(z)$ whose unique cycle passes through $(x, z)$. Hence $\sum_{U \in \mathcal{U}(z)} w(U) = \sum_{x \ne z} W(x) q(x, z)$. Equating the two sums gives $\sum_{x \in \Omega} W(x) q(x, z) = 0$ for all $z$, so $W / \sum_u W(u) = \mu$. $\square$

Applying Lemma 2.2 to $Q_\beta$ gives $W_\beta(n) = \sum_{T \in \mathcal{A}(n)} \varepsilon^{c(T)}$. Setting $V(n) := \min_{T \in \mathcal{A}(n)} c(T)$, $V_{\min} := \min_u V(u)$, $\Delta V(n) := V(n) - V_{\min}$, and $N_{\min}(n) := |\{T \in \mathcal{A}(n) : c(T) = V(n)\}| \ge 1$, we obtain immediately that $W_\beta(n) = \varepsilon^{V(n)} (N_{\min}(n) + O(\varepsilon))$ and therefore

$$
\mu_\beta(n) = \frac{W_\beta(n)}{\sum_{u \in \Omega} W_\beta(u)} = \bigl(a_n + O(e^{-4\beta})\bigr) e^{-4\beta \Delta V(n)}, \qquad a_n := \frac{N_{\min}(n)}{\sum_{u : \Delta V(u) = 0} N_{\min}(u)} \in \mathbb{Q}_{> 0}, \tag{16}
$$

as $\beta \to \infty$. Thus $\mu_\infty := \lim_{\beta \to \infty} \mu_\beta$ always exists with $\mathrm{supp}(\mu_\infty) = \{n \in \Omega : \Delta V(n) = 0\}$.

---

## 3. TASEP Fibers and the Row-Count Quotient

Let $G_0 = (\Omega, E_0)$ denote the directed graph of cost-$0$ transitions (edges with $c(n, n') = 0$, i.e., rate $1$ for all $\beta$). Denote by $\mathcal{S}_0$ the collection of *sink* strongly connected components (sink SCCs) of $G_0$, meaning strongly connected components $C \subset \Omega$ with no directed edge in $E_0$ leaving $C$. Because $\Omega$ is finite, every $n \in \Omega$ has a directed path in $G_0$ to some $C \in \mathcal{S}_0$.

Define the row-count space and projection $\pi : \Omega \to \mathcal{C}$ by

$$
\mathcal{C} = \mathcal{C}_{L_x, L_y} := \Bigl\{ c \in \{0, 1, \dots, L_x\}^{L_y} : \sum_{y \in \mathbb{Z}/L_y\mathbb{Z}} c_y = N \Bigr\}, \qquad (\pi(n))_y := \sum_{x \in \mathbb{Z}/L_x\mathbb{Z}} n_{(x, y)}, \tag{17}
$$

with fibers $F(c) := \pi^{-1}(\{c\})$.

**Lemma 3.1 (TASEP fiber diameter).** *For any integer $L_x \ge 2$ and any $c \in \{0, 1, \dots, L_x\}$, the 1D TASEP digraph on $\mathcal{R}_c := \{r \in \{0, 1\}^{\mathbb{Z}/L_x\mathbb{Z}} : \sum_x r_x = c\}$ (directed edges replacing $(r_x, r_{x+1}) = (1, 0)$ by $(0, 1)$) is strongly connected with diameter at most $3 c L_x - 2 c^2 - 2 c \le 2 L_x^2$ for $1 \le c \le L_x - 1$ (and $0$ for $c \in \{0, L_x\}$).*

*Proof.* The cases $c \in \{0, L_x\}$ are singletons. Assume $1 \le c \le L_x - 1$. Let $r^* \in \mathcal{R}_c$ be the canonical block with $r^*_x = 1$ iff $x \in \{0, 1, \dots, c - 1\}$.
1. *Packing any $r \in \mathcal{R}_c$ to $r^*$:* Fix an empty site $e$ with $r_e = 0$, and label sites as $e + d \pmod{L_x}$ for $d \in \{1, \dots, L_x - 1\}$. As long as the $c$ particles do not occupy $\{L_x - c, \dots, L_x - 1\}$, pick the largest $d \le L_x - 2$ with $r_{e+d} = 1$ and $r_{e+d+1} = 0$, and advance that particle by $+1$. Each of the $c$ particles moves forward at most $L_x - 1 - c$ steps (since $r_e$ remains $0$), so after at most $c(L_x - 1 - c)$ jumps the particles form a contiguous block starting at $s_0 := e + L_x - c \pmod{L_x}$. Shifting a contiguous block of length $c$ forward by $1$ takes $c$ jumps (advancing from front to back); doing this $(L_x - s_0) \bmod L_x \le L_x - 1$ times reaches $r^*$ in at most $c(L_x - 1)$ jumps.
2. *Unpacking $r^*$ to any $t \in \mathcal{R}_c$:* List the occupied positions of $t$ in $\{0, \dots, L_x - 1\}$ as $0 \le t_0 < t_1 < \dots < t_{c-1} \le L_x - 1$, so $k \le t_k \le L_x - c + k$. For $k = c - 1, c - 2, \dots, 0$ in decreasing order, advance the particle at $k$ forward to $t_k$ in $t_k - k \le L_x - c$ jumps (all intermediate sites $k + 1, \dots, t_k$ are empty because particles $k + 1, \dots, c - 1$ already sit at $t_{k+1}, \dots, t_{c-1} > t_k$). This takes at most $c(L_x - c)$ jumps.

Concatenating (1) and (2) gives at most $c(L_x - 1 - c) + c(L_x - 1) + c(L_x - c) = 3 c L_x - 2 c^2 - 2 c \le \frac{9}{8} L_x^2 \le 2 L_x^2$ jumps (as $3 c L_x - 2 c^2 = \frac{9}{8} L_x^2 - 2(c - \frac{3}{4} L_x)^2$). $\square$

**Lemma 3.2 (Row-count quotient $\Gamma_{L_x, L_y}$).** *Assume $L_x \ge L_y \ge 4$. Define the weighted digraph $\Gamma = \Gamma_{L_x, L_y}$ on $\mathcal{C}$ with a directed edge $c \to c' := c - e_y + e_{y+s}$ for each $y \in \mathbb{Z}/L_y\mathbb{Z}$ and $s \in \{-1, +1\}$ satisfying $c_y \ge 1$ and $c_{y+s} \le L_x - 1$, carrying weight*

$$
w(c; y \to y + s) := \min_{n \in F(c),\, n' \in F(c')} c(n, n') = \max\bigl(0,\, a_{\min}(c_y) + v_{\min}(c_{y-s}) - b_{\max}(c_{y+s}) - v_{\max}(c_{y+2s})\bigr), \tag{18}
$$

*where for $c \in \{0, \dots, L_x\}$,*

$$
a_{\min}(c) := \max(0, c + 2 - L_x) \ (c \ge 1), \quad b_{\max}(c) := \min(2, c) \ (c \le L_x - 1), \quad v_{\min}(c) := \mathbf{1}_{c = L_x}, \quad v_{\max}(c) := \mathbf{1}_{c \ge 1}. \tag{19}
$$

*Let $\Gamma_0$ be the spanning subgraph of weight-$0$ edges of $\Gamma$. Then:*
1. *Every fiber $F(c)$ is contained in a single SCC of $G_0$. The map $K \mapsto \bigcup_{c \in K} F(c)$ is a bijection between the sink SCCs of $\Gamma_0$ and the sink SCCs $\mathcal{S}_0$ of $G_0$.*
2. *For any $n \in F(c)$ and any edge $c \to c' = c - e_y + e_{y+s}$ of $\Gamma$, there is a directed path in $\Omega$ from $n$ to some $n' \in F(c')$ consisting of at most $8 L_x^2$ cost-$0$ horizontal jumps followed by a single vertical jump of cost $w(c; y \to y + s)$ (at most $8 L_x^2 + 1 \le 9 L_x^2$ transitions total).*
3. *The duality $(c_y)_y \mapsto (L_x - c_y)_y$ reverses every edge direction $y \to y + s$ into $y + s \to y$ (replacing $(y-s, y, y+s, y+2s)$ by $(y+2s, y+s, y, y-s)$) and preserves $w$.*

*Proof.* Since $L_y \ge 4$, the four rows $y - s, y, y + s, y + 2s$ are pairwise distinct, so the row configurations in $F(c)$ can be chosen independently across these four rows. By (15), fixing a column $x$, $d_a - d_b$ equals the sum of: (i) the number of occupied horizontal neighbors of $(x, y)$ in row $y$ (conditioned on $n_{(x,y)} = 1$), (ii) $n_{(x, y - s)}$, minus (iii) the number of occupied horizontal neighbors of $(x, y + s)$ in row $y + s$ (conditioned on $n_{(x, y + s)} = 0$), minus (iv) $n_{(x, y + 2s)}$. In a row of length $L_x \ge 4$ with $c \ge 1$ particles, placing the $L_x - c$ holes greedily at $(x - 1, y)$ and $(x + 1, y)$ leaves $\max(0, 2 - (L_x - c)) = \max(0, c + 2 - L_x) = a_{\min}(c)$ occupied neighbors, which is clearly minimal. In a row with $c \le L_x - 1$ particles, placing particles greedily at $(x - 1, y + s)$ and $(x + 1, y + s)$ achieves the maximum $\min(2, c) = b_{\max}(c)$. Finally, $\min n_{(x, y-s)} = \mathbf{1}_{c_{y-s} = L_x}$ and $\max n_{(x, y+2s)} = \mathbf{1}_{c_{y+2s} \ge 1}$. This proves (18)–(19).

By Lemma 3.1, any two configurations in $F(c)$ are joined by a sequence of cost-$0$ horizontal jumps (updating at most $L_y$ rows); hence $F(c)$ lies in a single SCC of $G_0$. To lift $c \to c' = c - e_y + e_{y+s}$ starting from $n \in F(c)$, pick $n_0 \in F(c)$ attaining the minimum in (18) and align only the four rows $y - s, y, y + s, y + 2s$ of $n$ to match $n_0$ via Lemma 3.1 (at most $4 \cdot 2 L_x^2 = 8 L_x^2$ cost-$0$ horizontal jumps), then perform the single vertical jump of cost $w(c; y \to y + s)$, giving (2). Consequently, $F(c)$ reaches $F(c')$ in $G_0$ iff $c$ reaches $c'$ in $\Gamma_0$, giving (1). Statement (3) follows directly from Lemma 2.1(2) and $\pi(\mathcal{J} n)_y = L_x - \pi(n)_y$. $\square$

**Five-symbol summary.** For $L_x \ge 4$, partition $\{0, \dots, L_x\}$ into five non-empty classes:

| Symbol | Values of $c$ | $a_{\min}(c)$ | $b_{\max}(c)$ | $v_{\min}(c)$ | $v_{\max}(c)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathtt{0}$ | $0$ | — | $0$ | $0$ | $0$ |
| $\mathtt{1}$ | $1$ | $0$ | $1$ | $0$ | $1$ |
| $\mathtt{M}$ | $\{2, \dots, L_x - 2\}$ | $0$ | $2$ | $0$ | $1$ |
| $\mathtt{H}$ | $L_x - 1$ | $1$ | $2$ | $0$ | $1$ |
| $\mathtt{F}$ | $L_x$ | $2$ | — | $1$ | $1$ |

We call a row *partial* ($\mathtt{P}$) if $c_y \in \{1, \dots, L_x - 1\}$ (i.e., symbol in $\{\mathtt{1}, \mathtt{M}, \mathtt{H}\}$). Writing $(c_{y-s}, c_y, c_{y+s}, c_{y+2s}) = (p, f, t, q)$ for a move $f \to t$, note the duality $\mathtt{0} \leftrightarrow \mathtt{F}$, $\mathtt{1} \leftrightarrow \mathtt{H}$, $\mathtt{M} \leftrightarrow \mathtt{M}$, and read off directly from (18)–(19) the exact classification of costs:
- **Cost $3$:** only $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{0})$.
- **Cost $2$:** $(\neg \mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{0})$, $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \neg \mathtt{0})$, $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{0})$, and $(\mathtt{F}, \mathtt{H}, \mathtt{0}, \mathtt{0})$.
- **Cost $1$:** $(\neg \mathtt{F}, \mathtt{F}, \mathtt{0}, \neg \mathtt{0})$; $(\neg \mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{0})$ and $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \neg \mathtt{0})$; $(\neg \mathtt{F}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ and $(\mathtt{F}, \mathtt{H}, \mathtt{0}, \neg \mathtt{0})$; $(\mathtt{F}, \mathtt{M}, \mathtt{0}, \mathtt{0})$; $(\mathtt{F}, \mathtt{F}, \mathtt{M}, \mathtt{0})$; $(\mathtt{F}, \mathtt{1}, \mathtt{0}, \mathtt{0})$; $(\mathtt{F}, \mathtt{F}, \mathtt{H}, \mathtt{0})$; and $(\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{0})$.
- **Cost $0$:** every other valid $(p, f, t, q)$ with $f \ne \mathtt{0}, t \ne \mathtt{F}$ (in particular, every move $\mathtt{P} \to \mathtt{P}$ is cost $0$ except $(\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{0})$, which has cost $1$; and every move $\mathtt{F} \to \mathtt{0}$ has cost at least $1$).

*(Across the $5 \times 4 \times 4 \times 5 = 400$ valid symbol $4$-tuples, this counts $1$ of cost $3$, $10$ of cost $2$, $37$ of cost $1$, and $352$ of cost $0$, independently of $L_x \ge 4$.)*

---

## 4. Giant-Sea Reachability

For a subset $U \subset \mathbb{Z}/L_y\mathbb{Z}$ and $c \in \mathcal{C}$, write $S_c(U) := \sum_{y \in U} c_y$ and $\bar{S}_c(U) := |U| L_x - S_c(U) = \sum_{y \in U} (L_x - c_y)$. Define the *seed set*

$$
\mathcal{G}_{\mathrm{seed}} := \Bigl\{ c \in \mathcal{C} : \exists\text{ contiguous cyclic arc } U \subset \mathbb{Z}/L_y\mathbb{Z} \text{ with } |U| \ge 3,\ c_y \in [1, L_x - 1]\ \forall y \in U,\ S_c(U) \ge L_x - 1,\ \bar{S}_c(U) \ge L_x - 1 \Bigr\}, \tag{20}
$$

and let $\mathcal{G}_{\mathrm{int}} := \{c \in \mathcal{C} : 1 \le c_y \le L_x - 1\ \forall y\} \subset \mathcal{G}_{\mathrm{seed}}$ (all rows partial; here $S_c = \bar{S}_c = L_x L_y / 2 \ge 2 L_x > L_x - 1$). Note that if $c$ has all rows in $[1, L_x - 1]$ on a contiguous arc $U$ of length $r \ge 3$, then **every** unit transfer $y \to y + s$ with $y, y + s \in U$ has cost $0$: since $r \ge 3$, at least one of $y - s$ or $y + 2s$ lies in $U$, so the $4$-tuple cannot be $(\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{0})$ (the only $\mathtt{P} \to \mathtt{P}$ move of positive cost).

**Lemma 4.1 (Arc endpoint adjustment).** *Let $U = (u_0, u_1, \dots, u_{r-1})$ be a contiguous cyclic arc of length $r \ge 3$ on which $c_{u_i} \in [1, L_x - 1]$ for all $i$. Let $t \in [1, L_x - 1]$ satisfy $r - 1 \le S_c(U) - t \le (r - 1)(L_x - 1)$. Then one can change $c_{u_0}$ to $t$ using at most $|t - c_{u_0}| (r - 1)$ cost-$0$ edges inside $U$, keeping all entries in $U$ inside $[1, L_x - 1]$ and all entries outside $U$ unchanged.*

*Proof.* If $c_{u_0} < t$, then $\sum_{i=1}^{r-1} c_{u_i} = S_c(U) - c_{u_0} > S_c(U) - t \ge r - 1$, so there is a smallest $j \in \{1, \dots, r - 1\}$ with $c_{u_j} \ge 2$. Executing $u_j \to u_{j-1}, \dots, u_1 \to u_0$ (each of cost $0$, $j \le r - 1$ moves) increments $c_{u_0}$ by $1$, decrements $c_{u_j}$ by $1$ (keeping it $\ge 1$), and leaves all other entries unchanged. Repeating $t - c_{u_0}$ times reaches $t$. The case $c_{u_0} > t$ is dual: choose the smallest $j \ge 1$ with $c_{u_j} \le L_x - 2$ (which exists since $\sum_{i=1}^{r-1} c_{u_i} < (r - 1)(L_x - 1)$) and execute $u_{j-1} \to u_j, \dots, u_0 \to u_1$ in reverse order (so $c_{u_j}$ is incremented first and every entry stays in $[1, L_x - 1]$). $\square$

**Lemma 4.2 (Giant-sea reachability).** *Assume $L_x \ge L_y \ge 4$ with $L_y$ even. For every $c^{(0)} \in \mathcal{G}_{\mathrm{seed}}$ and every $c \in \mathcal{C}$, there is a directed path in $\Gamma_0$ from $c^{(0)}$ to $c$ of length at most $2 L_x L_y^2$. Consequently, lifting via Lemma 3.2(2) and Lemma 3.1, every $n^{(0)} \in \pi^{-1}(\mathcal{G}_{\mathrm{seed}})$ has a directed path in $G_0$ to every $n \in \Omega$, and reaches any row-constant configuration $z \in \mathcal{T}$ in at most $18 L_x^3 L_y^2$ transitions.*

*Proof.* We route $c^{(0)} \to \mathcal{G}_{\mathrm{int}} \to c$ in two phases, letting $b$ denote the running row-count vector (initially $b = c^{(0)}$).

**Phase 1 (Expansion to $\mathcal{G}_{\mathrm{int}}$).** Maintain a contiguous arc $U$ of length $r \in \{3, \dots, L_y\}$ on which $b_y \in [1, L_x - 1]$, $S_b(U) \ge L_x - 1$, and $\bar{S}_b(U) \ge L_x - 1$. While $r \le L_y - 1$, let $y$ be an endpoint of $U$ bordering $u \notin U$.
- If $b_u \in [1, L_x - 1]$, replace $U$ by $U \cup \{u\}$ ($0$ moves); both $S_b(U)$ and $\bar{S}_b(U)$ strictly increase.
- If $b_u \in \{0, L_x\}$, we first verify that $S_b(U) \ge r + 1$ and $\bar{S}_b(U) \ge r + 1$. If $r \le L_y - 2$, then $r + 1 \le L_y - 1 \le L_x - 1 \le \min(S_b(U), \bar{S}_b(U))$. If $r = L_y - 1$, then $U = \mathbb{Z}/L_y\mathbb{Z} \setminus \{u\}$ with $b_u \in [0, L_x]$, so since $L_y \ge 4$ and $L_x \ge L_y$,
  $$
  S_b(U) = \frac{L_x L_y}{2} - b_u \ge L_x \Bigl(\frac{L_y}{2} - 1\Bigr) \ge L_x \ge L_y = r + 1,
  $$
  and $\bar{S}_b(U) = (L_y - 1) L_x - S_b(U) = L_x(\frac{L_y}{2} - 1) + b_u \ge L_x \ge r + 1$. Now note $[2, L_x - 2] \ne \emptyset$ since $L_x \ge 4$. If $b_y = 1$, since $S_b(U) - 2 \ge r - 1$, Lemma 4.1 raises $b_y$ to $2$ in at most $r - 1$ moves; if $b_y = L_x - 1$, since $S_b(U) - (L_x - 2) \le r L_x - r - 1 - L_x + 2 = (r - 1)(L_x - 1)$, Lemma 4.1 lowers $b_y$ to $L_x - 2$ in at most $r - 1$ moves. Now $b_y \in [2, L_x - 2]$ (symbol $\mathtt{M}$), and $y$'s neighbor $y' \in U$ is partial. If $b_u = 0$, execute $y \to u$ (cost $0$ since $a_{\min}(\mathtt{M}) = 0$ and $v_{\min}(y') = 0$), giving $b_y \in [1, L_x - 3]$ and $b_u = 1$; if $b_u = L_x$, execute $u \to y$ (cost $0$ since $b_{\max}(\mathtt{M}) = 2$ and $v_{\max}(y') = 1$), giving $b_y \in [3, L_x - 1]$ and $b_u = L_x - 1$. In both cases replace $U$ by $U \cup \{u\}$; neither $S_b(U)$ nor $\bar{S}_b(U)$ decreases.

Phase 1 takes at most $\sum_{r=3}^{L_y - 1} r \le L_y^2$ cost-$0$ edges and ends in $\mathcal{G}_{\mathrm{int}}$.

**Phase 2 (Triple-peeling from $\mathcal{G}_{\mathrm{int}}$ to $c$).** For the target $c \in \mathcal{C}$, put $\sigma_y := c_y + c_{y+1} + c_{y+2}$. Then $\sum_y \sigma_y = 3 N = \frac{3}{2} L_x L_y$, so $\min_y \sigma_y \le \frac{3}{2} L_x \le \max_y \sigma_y$, and $|\sigma_{y+1} - \sigma_y| = |c_{y+3} - c_y| \le L_x$. If $\min_y \sigma_y \ge L_x$, pick a minimizer $a$ (so $\sigma_a \in [L_x, \frac{3}{2} L_x]$); otherwise, walking forward from a minimizer to a maximizer, pick the first $a$ with $\sigma_a \ge L_x$ (so $\sigma_{a-1} < L_x$ and $\sigma_a < 2 L_x$). In either case, $U_3 := \{a, a + 1, a + 2\}$ satisfies $L_x \le S_c(U_3) \le 2 L_x$ (equivalently $L_x \le \bar{S}_c(U_3) \le 2 L_x$).

Next, choose a contiguous pair $U_2 \in \{\{a, a + 1\}, \{a + 1, a + 2\}\}$ with $2 \le S_c(U_2) \le 2 L_x - 2$. Writing $p_1 := c_a + c_{a+1}$ and $p_2 := c_{a+1} + c_{a+2}$, suppose both failed: if $p_1, p_2 \le 1$, then $S_c(U_3) \le p_1 + p_2 \le 2 < L_x$; if $p_1, p_2 \ge 2 L_x - 1$, then $S_c(U_3) = p_1 + p_2 - c_{a+1} \ge 3 L_x - 2 > 2 L_x$; if $p_1 \le 1$ and $p_2 \ge 2 L_x - 1$, then $c_{a+2} = p_2 - c_{a+1} \ge 2 L_x - 2 > L_x$ (since $L_x \ge 4$); and symmetrically for $p_1 \ge 2 L_x - 1, p_2 \le 1$. Thus such a $U_2$ exists.

Now fix the decreasing chain of contiguous arcs $U_r := \{a + 3 + (L_y - r), \dots, a + 2\}$ for $r = L_y, L_y - 1, \dots, 3$ (so $|U_r| = r$, $U_{L_y} = \mathbb{Z}/L_y\mathbb{Z}$, and $U_{r-1} = U_r \setminus \{u_r\}$ where $u_r = a + 3 + L_y - r$ is an endpoint of $U_r$ adjacent to $v_r = u_r + 1 \in U_{r-1}$).

- *Step $r \to r - 1$ for $r = L_y, \dots, 4$:* Inductively, $b_y = c_y$ for $y \notin U_r$, $b_y \in [1, L_x - 1]$ for $y \in U_r$, and $S_b(U_r) = S_c(U_r)$. Since $U_3 \subset U_{r-1}$ and $L_x \ge L_y \ge r$, we have $S_c(U_{r-1}) \ge S_c(U_3) \ge L_x \ge r$ and $\bar{S}_c(U_{r-1}) \ge \bar{S}_c(U_3) \ge L_x \ge r$, i.e., $S_c(U_{r-1}) \le (r - 1)(L_x - 1) - 1$.
  - If $1 \le c_{u_r} \le L_x - 1$, then $S_b(U_r) - c_{u_r} = S_c(U_{r-1}) \in [r - 1, (r - 1)(L_x - 1)]$, so Lemma 4.1 sets $b_{u_r} = c_{u_r}$ in at most $L_x(r - 1)$ moves.
  - If $c_{u_r} = 0$, then $S_b(U_r) = S_c(U_{r-1}) \in [r, (r - 1)(L_x - 1) - 1]$. Lemma 4.1 on $U_r$ sets $b_{u_r} = 1$ (since $S_b(U_r) - 1 \in [r - 1, (r - 1)(L_x - 1)]$) in at most $L_x(r - 1)$ moves. Since $r - 1 \ge 3$ and $S_b(U_{r-1}) = S_c(U_{r-1}) - 1 \le (r - 1)(L_x - 1) - 2$, if $b_{v_r} = L_x - 1$, then $S_b(U_{r-1}) - (L_x - 2) \le (r - 2)(L_x - 1)$, so Lemma 4.1 on $U_{r-1}$ lowers $b_{v_r}$ to $L_x - 2$ in at most $r - 2$ moves. Now execute $u_r \to v_r$ ($1$ move, cost $0$ since $a_{\min}(\mathtt{1}) = 0$ and $b_{\max}(b_{v_r}) \ge 1$), leaving $b_{u_r} = 0$ and $b_{v_r} \in [2, L_x - 1]$.
  - If $c_{u_r} = L_x$, then $S_b(U_r) = L_x + S_c(U_{r-1})$. By exact duality, Lemma 4.1 on $U_r$ sets $b_{u_r} = L_x - 1$ (as $S_c(U_{r-1}) + 1 \in [r + 1, (r - 1)(L_x - 1)]$), Lemma 4.1 on $U_{r-1}$ raises $b_{v_r}$ from $1$ to $2$ if needed (as $S_b(U_{r-1}) - 2 = S_c(U_{r-1}) - 1 \ge r - 1 > r - 2$), and executing $v_r \to u_r$ ($1$ move, cost $0$ since $b_{\max}(\mathtt{H}) = 2$ and $a_{\min}(b_{v_r}) \le 1$) leaves $b_{u_r} = L_x$ and $b_{v_r} \in [1, L_x - 2]$.

  Each step takes at most $L_x(r - 1) + (r - 2) + 1 \le (L_x + 1)(r - 1)$ moves.

- *Step $3 \to 2$:* Write $U_3 = \{u, v, w\}$ with $U_2 = \{v, w\}$ and $v$ adjacent to both $u$ and $w$. Recall $L_x \le S_b(U_3) = S_c(U_3) \le 2 L_x$, $2 \le S_c(U_2) \le 2 L_x - 2$, and $S_c(U_2) = S_c(U_3) - c_u$. Using Lemma 4.1 to set $b_u = t_u$ (at most $2(L_x - 2)$ moves) and then transferring directly between $v$ and $w$ (cost $0$ since all three rows of $U_3$ are partial, at most $L_x - 2$ moves), we place $(b_u, b_v, b_w)$ into any target triple $(t_u, t_v, t_w) \in [1, L_x - 1]^3$ summing to $S_c(U_3)$ in at most $3 L_x - 6$ moves, and then peel $u$ to $c_u$:
  - If $S_c(U_2) = L_x$: for $1 \le c_u \le L_x - 1$, pick $(c_u, 2, L_x - 2)$; for $c_u = 0$, pick $(1, 1, L_x - 2)$ and execute $u \to v$ (cost $0$); for $c_u = L_x$, pick $(L_x - 1, 3, L_x - 2)$ (noting $3 \le L_x - 1$ since $L_x \ge 4$) and execute $v \to u$ (cost $0$). All three leave $b_u = c_u$ and $(b_v, b_w) = (2, L_x - 2)$.
  - If $S_c(U_2) \ne L_x$: for $1 \le c_u \le L_x - 1$, pick any $(c_u, \alpha, \beta) \in [1, L_x - 1]^3$ with $\alpha + \beta = S_c(U_2)$; for $c_u = 0$, we have $S_c(U_2) - 1 = S_c(U_3) - 1 \in [L_x, 2 L_x - 3] \subset [2, 2 L_x - 3]$, so pick $(\alpha, \beta) \in [1, L_x - 2] \times [1, L_x - 1]$ with $\alpha + \beta = S_c(U_2) - 1$, set $(1, \alpha, \beta)$, and execute $u \to v$ (cost $0$), leaving $(0, \alpha + 1, \beta)$; for $c_u = L_x$, we have $S_c(U_2) + 1 = S_c(U_3) - L_x + 1 \in [3, L_x] \subset [3, 2 L_x - 2]$, so pick $(\alpha, \beta) \in [2, L_x - 1] \times [1, L_x - 1]$ with $\alpha + \beta = S_c(U_2) + 1$, set $(L_x - 1, \alpha, \beta)$, and execute $v \to u$ (cost $0$), leaving $(L_x, \alpha - 1, \beta)$.

  This takes at most $3 L_x$ moves.

- *Final pair $U_2 = \{v, w\}$:* Transfer $|c_v - b_v| \le L_x$ particles monotonically between $v$ and $w$ to reach $(c_v, c_w)$. Every step starts from a pair $(b_p, b_q) \in [1, L_x - 1]^2$ moving $p \to q$ with $\{p, q\} = \{v, w\}$, which has cost $0$ unless $(b_p, b_q) = (L_x - 1, 1)$ (i.e., $(\mathtt{H}, \mathtt{1})$):
  - If $2 \le S_c(U_2) \le L_x - 1$ or $L_x + 1 \le S_c(U_2) \le 2 L_x - 2$, then $b_p + b_q = S_c(U_2) \ne L_x$, so $(L_x - 1, 1)$ never occurs.
  - If $S_c(U_2) = L_x$, we start at $(b_v, b_w) = (2, L_x - 2)$. If $c_v < 2$, we move $v \to w$ through $(2, L_x - 2) \to (1, L_x - 1) \to (0, L_x)$, so $b_p \le 2$ (and if $L_x = 4$, $(2, 2)$ has $b_p = 2 \ne 3$). If $c_v > 2$, we move $w \to v$ from $(k, L_x - k)$ with $2 \le k \le L_x - 1$, so $b_q = k \ge 2 \ne 1$. Thus $(L_x - 1, 1)$ never occurs as $(b_p, b_q)$.

Summing the moves in Phases 1 and 2 gives at most

$$
L_y^2 + \frac{(L_x + 1) L_y^2}{2} + 4 L_x \le \Bigl(1 + \frac{L_x + 1}{2} + \frac{L_x}{4}\Bigr) L_y^2 = \Bigl(\frac{3}{4} L_x + \frac{3}{2}\Bigr) L_y^2 \le 2 L_x L_y^2,
$$

using $L_y \ge 4$ and $L_x \ge 4$. Lifting each edge by Lemma 3.2(2) costs at most $9 L_x^2$ transitions in $G_0$; since $F(\pi(z)) = \{z\}$ is a singleton for $z \in \mathcal{T}$, reaching $z$ takes at most $18 L_x^3 L_y^2$ transitions. (To reach a general $n \in F(c)$, finish with at most $L_y \cdot 2 L_x^2$ horizontal moves inside $F(c)$ via Lemma 3.1.) $\square$

---

## 5. Complete Classification of $G_0$-Sink SCCs and Descent Distance

By Lemma 3.2(1), classifying $\mathcal{S}_0$ is equivalent to classifying the sink SCCs of $\Gamma_0$. For $c \in \mathcal{C}$, let $p(c) := |\{y \in \mathbb{Z}/L_y\mathbb{Z} : 1 \le c_y \le L_x - 1\}|$ be the number of partial rows.

**Lemma 5.1 (Case $L_y = 4$).** *For $L_y = 4$ and any $L_x \ge 4$, the sink SCCs of $\Gamma_0$ are precisely the six singleton row-constant vectors (four in $\pi(\mathcal{T})$, plus the two alternating vectors $(L_x, 0, L_x, 0)$ and $(0, L_x, 0, L_x)$). Every $c \in \mathcal{C}$ reaches one of them in $\Gamma_0$ in at most $3 L_x L_y^2 = 48 L_x$ steps.*

*Proof.* Row-constant vectors have only $\mathtt{F} \to \mathtt{0}$ exits, all of cost $\ge 1$, so they are sink singletons. Let $c \in \mathcal{C}$ have $p(c) \ge 1$ (note $\sum_{y=0}^3 c_y = 2 L_x$). Since $2 L_x \equiv 0 \pmod{L_x}$, $p(c) \ne 1$. If $p(c) = 4$, then $c \in \mathcal{G}_{\mathrm{int}} \subset \mathcal{G}_{\mathrm{seed}}$. If $p(c) = 3$, the remaining row is $0$ or $L_x$, so the three partial rows form an arc of sum $2 L_x$ or $L_x$, hence $c \in \mathcal{G}_{\mathrm{seed}}$; in both cases Lemma 4.2 reaches a row-constant sink in at most $32 L_x$ steps. If $p(c) = 2$ and the two partial rows are adjacent, say $(a, b)$, then either $a + b \le L_x$ (so assuming without loss of generality $a \le L_x - 2$ when $a \le b$, since $a = L_x - 1$ forces $b = 1$, transferring $a \to b$ in $a \le L_x - 1$ cost-$0$ steps empties row $a$, dropping $p$ to $0$ by sum mod $L_x$) or $a + b \ge L_x + 1$ (dual, filling one row in $\le L_x - 1$ steps). Finally, if $p(c) = 2$ and the two partial rows are opposite, half filling forces the cyclic pattern $(a, 0, b, L_x)$ with $a, b \in [1, L_x - 1]$ and $a + b = L_x$; by $y$-reflection symmetry assume without loss of generality that $a \le b$, so $a \le L_x / 2 \le L_x - 2$ (as $L_x \ge 4$). If $a \ge 2$, then $(L_x, a, 0, b)$ has $a \to 0$ at cost $0$ ($a_{\min} = 0, v_{\min} = 1, v_{\max} = 1$), yielding $(L_x, a - 1, 1, b) \in \mathcal{G}_{\mathrm{seed}}$ in $1$ step (then $\le 32 L_x$ more). If $a = 1$, then $b = L_x - 1$, and $(1, 0, L_x - 1, L_x) \to (0, 1, L_x - 1, L_x) \to (0, 0, L_x, L_x)$ reaches a sink in $2$ cost-$0$ steps. In all cases the length is at most $32 L_x + 1 \le 48 L_x$. $\square$

For $L_x \ge L_y \ge 6$ with $L_y$ even, note that $2 < L_x - 2$ (both lie in $\mathtt{M}$), and any six consecutive cyclic positions $y - 3s, y - 2s, y - s, y, y + s, y + 2s$ are pairwise distinct.

**Definition 5.2 (Reduced vectors and oscillators).** Assume $L_x \ge L_y \ge 6$ with $L_y$ even. Call $c \in \mathcal{C}$ *reduced* if it has no two adjacent partial rows and every partial row $y$ ($1 \le c_y \le L_x - 1$, neighbors $c_{y-1}, c_{y+1} \in \{0, L_x\}$) satisfies:
- if $c_{y-1} = c_{y+1} = 0$, then $c_{y-2} = c_{y+2} = 0$ and $c_y = L_x - 1$ (a $(\mathtt{0}, \mathtt{0}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ defect);
- if $c_{y-1} = c_{y+1} = L_x$, then $c_{y-2} = c_{y+2} = L_x$ and $c_y = 1$ (an $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{F}, \mathtt{F})$ defect);
- if $\{c_{y-1}, c_{y+1}\} = \{0, L_x\}$, letting $s \in \{-1, +1\}$ be the unique sign with $c_{y-s} = 0$ and $c_{y+s} = L_x$, and writing $\ell_j := c_{y - js}$, $r_j := c_{y + js}$:
  - **(R1)** if $c_y \le L_x - 2$, then $\ell_2 \in \{0, L_x\}$;
  - **(R2)** if $c_y \ge 2$, then $r_2 \in \{0, L_x\}$;
  - **(R3)** if $c_y = 1$ and $\ell_2 = L_x$, then $\ell_3 \notin \{2, \dots, L_x - 1\}$;
  - **(R4)** if $c_y = L_x - 1$ and $r_2 = 0$, then $r_3 \notin \{1, \dots, L_x - 2\}$;
  - **(R5)** if $2 \le c_y \le L_x - 2$, then one of three alternatives holds:
    - *(frozen $\mathtt{M}$)* $(\ell_2, r_2) = (0, L_x)$;
    - *(locked $2$-gap)* $c_y = 2$ and $\ell_3 = \ell_2 = r_2 = L_x$, i.e., $(\mathtt{F}, \mathtt{F}, \mathtt{0}, 2, \mathtt{F}, \mathtt{F})$;
    - *(locked $(L_x - 2)$-band)* $c_y = L_x - 2$ and $\ell_2 = r_2 = r_3 = 0$, i.e., $(\mathtt{0}, \mathtt{0}, L_x - 2, \mathtt{F}, \mathtt{0}, \mathtt{0})$.

In the third branch, if $c_y = 1$ and $\ell_2 = L_x$ (so $(c_{y-2s}, c_{y-s}, c_y, c_{y+s}) = (\mathtt{F}, \mathtt{0}, \mathtt{1}, \mathtt{F})$), we call the pair $\{y - s, y\}$ a *locked $1$-gap*; dually, if $c_y = L_x - 1$ and $r_2 = 0$, we call $\{y, y + s\}$ a *locked $\mathtt{H}$-band*. In a locked $2$-gap (resp. locked $(L_x - 2)$-band), we call $\{y - s, y\}$ (resp. $\{y, y + s\}$) its *core*. The four kinds of cores are the *oscillators* of $c$.

**Lemma 5.3 (Classification of sink SCCs for $L_y \ge 6$).** *Assume $L_x \ge L_y \ge 6$ with $L_y$ even.*
1. *A subset $K \subset \mathcal{C}$ is a sink SCC of $\Gamma_0$ if and only if $K$ is the set of vectors obtained from some reduced $c \in \mathcal{C}$ by independently setting each locked $1$-gap to $(1, 0)$ or $(0, 1)$, each locked $\mathtt{H}$-band to $(L_x - 1, L_x)$ or $(L_x, L_x - 1)$, each locked $2$-gap to $(2, 0), (1, 1)$, or $(0, 2)$, and each locked $(L_x - 2)$-band to $(L_x - 2, L_x), (L_x - 1, L_x - 1)$, or $(L_x, L_x - 2)$. If $c$ has $a$ two-state and $b$ three-state oscillators, then $|K| = 2^a 3^b$, and the oscillators have pairwise disjoint, non-adjacent cores.*
2. *Every $c \in \mathcal{C}$ reaches a sink SCC of $\Gamma_0$ via a directed path in $\Gamma_0$ of length at most $13 L_x L_y^2$ (hence at most $117 L_x^3 L_y^2$ transitions in $G_0$).*

*Proof.* Note first that Definition 5.2 is invariant under the particle-hole duality $c_y \mapsto L_x - c_y$ and under $y \mapsto -y$.

**Step 1 (Sufficiency and closure of reduced oscillators).** Let $c$ be reduced. First list all cost-$0$ edges $y \to y + s'$ out of $c$: since $c$ has no adjacent partial rows and no $\mathtt{F} \to \mathtt{0}$ edge has cost $0$, the edge must be $\mathtt{P} \to \mathtt{0}$ or (dually) $\mathtt{F} \to \mathtt{P}$. Suppose it is $\mathtt{P} \to \mathtt{0}$ at $y \to y - s$ (with $c_{y-s} = 0$). If $c_{y+s} = 0$, then $c$ has $(\mathtt{0}, \mathtt{0}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ around $y$, and $(\mathtt{0}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ has cost $1$. Hence $c_{y+s} = L_x$ ($\mathtt{F}$), matching the orientation of Definition 5.2. The cost of $(\mathtt{F}, c_y, \mathtt{0}, \ell_2)$ is $\max(0, a_{\min}(c_y) + 1 - v_{\max}(\ell_2))$. If $c_y = L_x - 1$, $a_{\min} = 1$, so the cost is $\ge 1$. If $2 \le c_y \le L_x - 2$, $a_{\min} = 0$, so cost $0$ requires $\ell_2 \ne 0$; by (R1) and (R5), this holds solely when $c_y = 2$ and $\ell_3 = \ell_2 = r_2 = L_x$ (a locked $2$-gap stepping $(0, 2) \to (1, 1)$). If $c_y = 1$, $a_{\min} = 0$, so cost $0$ requires $\ell_2 \ne 0$; by (R1), $\ell_2 = L_x$ (a locked $1$-gap toggling $(0, 1) \to (1, 0)$).

Next verify that toggling a locked $1$-gap $(\ell_3, \mathtt{F}, \mathtt{0}, \mathtt{1}, \mathtt{F}, r_2, r_3) \to (\ell_3, \mathtt{F}, \mathtt{1}, \mathtt{0}, \mathtt{F}, r_2, r_3)$ yields a reduced vector with the exact same oscillators. First, we claim $r_2 \in \{0, 1, L_x\}$: if instead $r_2 \in \{2, \dots, L_x - 1\}$, then in $c$ the partial row $y + 2s$ borders $r_1 = L_x$, so its other neighbor $r_3$ is in $\{0, L_x\}$; $r_3 = L_x$ forces $r_2 = 1$ (impossible), while $r_3 = 0$ puts $r_2$ in the third branch with its $\mathtt{F}$-side distance-$2$ neighbor equal to $c_y = 1$, violating (R2). Similarly $\ell_3 \in \{0, 1, L_x\}$ by (R3). Thus the new partial row $y - s$ (value $1$) satisfies (R1)–(R5) and forms a locked $1$-gap on the same core $\{y - s, y\}$. No new adjacent partial rows arise since $\ell_2 = r_1 = L_x$. For any other partial row $z$: if $z \in \{y - 3s, y + 2s\}$ (so $c_z = 1$), changing $\{y - s, y\}$ only alters the $\mathtt{F}$-side distance-$2$ neighbor of $z$ within $\{0, 1\}$, which is unconstrained by (R1)–(R5) since $c_z = 1$ (note $z$ cannot be an $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{F}, \mathtt{F})$ defect since originally $c_{y-s} = 0$ and $c_y = 1$). If $z \in \{y - 4s, y + 3s\}$, its distance-$3$ neighbor changes between $0$ and $1$; inspecting (R3)–(R5), (R3) forbids $\{2, \dots, L_x - 1\}$, while (R4) and (R5) cannot apply to $z$ facing $\ell_2 = r_1 = L_x$ (for $z = y - 4s$, (R4) needs $c_{y-3s} = L_x, \ell_2 = 0$, false; (R5) needs $c_z = 2, c_{y-3s} = 0, \ell_2 = L_x, c_{y-s} = L_x$, false since $c_{y-s} = 0$; symmetrically for $z = y + 3s$ since $c_y = 1$). By duality, toggling a locked $\mathtt{H}$-band also preserves reducedness and all oscillators.

Moreover, every oscillator core consists of $\{0, 1\}$, $\{0, 2\}$ (flanked by $\mathtt{F}$ on both sides, or $\mathtt{F}, \mathtt{F}$ for $2$-gaps), or $\{L_x, L_x - 1\}$, $\{L_x, L_x - 2\}$ (flanked by $\mathtt{0}$ on both sides, or $\mathtt{0}, \mathtt{0}$ for $(L_x - 2)$-bands). Hence all oscillator cores are pairwise disjoint, and any two cores of the same particle/hole type (or involving a three-state core) are non-adjacent. A locked $1$-gap and a locked $\mathtt{H}$-band cannot be adjacent either: because their flanks require the touching boundary entries to be $\mathtt{F}$ and $\mathtt{0}$ respectively, an adjacent pair can only form $(\mathtt{0}, \mathtt{H}, \mathtt{F}, \mathtt{0}, \mathtt{1}, \mathtt{F})$ or its reflection, which violates (R3) at the $\mathtt{1}$-row (since $\ell_2 = \mathtt{F}$ and $\ell_3 = \mathtt{H} \in \{2, \dots, L_x - 1\}$) and (R4) at the $\mathtt{H}$-row (since $r_2 = \mathtt{0}$ and $r_3 = \mathtt{1}$). Thus all oscillator cores are pairwise disjoint and non-adjacent, and every three-state core is separated from every other oscillator core by at least two rows of $\mathtt{F}$ (or $\mathtt{0}$). When a locked $2$-gap enters its midpoint $(\mathtt{F}, \mathtt{F}, 1, 1, \mathtt{F}, \mathtt{F})$, the internal moves $(1, 1) \to (2, 0)$ and $(1, 1) \to (0, 2)$ have cost $0$ ($(\mathtt{F}, \mathtt{1}, \mathtt{1}, \mathtt{F})$ has cost $0$), while $\mathtt{F} \to \mathtt{1}$ has $4$-tuple $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{1})$ of cost $2 + 1 - 1 - 1 = 1$, and because two $\mathtt{F}$ rows flank both sides, no row outside the midpoint sees a changed value within distance $2$ of its own core; the dual holds for $(\mathtt{0}, \mathtt{0}, \mathtt{H}, \mathtt{H}, \mathtt{0}, \mathtt{0})$. Therefore the $2^a 3^b$ product set $K$ is closed under cost-$0$ out-edges and strongly connected (every step is reversed by a cost-$0$ step), so $K$ is a sink SCC of $\Gamma_0$.

**Step 2 (Necessity and descent bound).** For $c \in \mathcal{C}$, let $q(c)$ be the number of partial rows $y$ such that either $c_{y-1} = c_{y+1} = 0$ without $(c_{y-2}, c_y, c_{y+2}) = (0, L_x - 1, 0)$, or $c_{y-1} = c_{y+1} = L_x$ without $(c_{y-2}, c_y, c_{y+2}) = (L_x, 1, L_x)$. Define

$$
\Phi(c) := 10\, p(c) + q(c) \in \{0, 1, \dots, 11 L_y\}. \tag{21}
$$

Recall the elementary *adjacent merge*: if $y, y + 1$ are both partial ($1 \le c_y, c_{y+1} \le L_x - 1$), then transferring particles monotonically from $y$ to $y + 1$ (if $c_y + c_{y+1} \le L_x$ and $c_y \le L_x - 2$; if $c_y = L_x - 1$ then $c_{y+1} = 1$, so transfer $y + 1 \to y$) empties one of them in at most $L_x - 1$ cost-$0$ steps, and dually if $c_y + c_{y+1} \ge L_x + 1$ fills one of them in at most $L_x - 1$ cost-$0$ steps. Thus $p$ drops by at least $1$. Because membership of a row $z$ in $q$ depends only on $(c_{z-2}, \dots, c_{z+2})$, modifying a contiguous block of $k$ rows can change $q$-membership of at most $k + 4$ rows; whenever $\Delta p \le -1$ and $k \le 5$, we get $\Delta \Phi \le -10 + 9 = -1$.

We show that every *non-reduced* $c \in \mathcal{C}$ either reaches $\mathcal{G}_{\mathrm{seed}}$ in at most $4$ cost-$0$ steps, or reaches some $c'$ with $\Phi(c') \le \Phi(c) - 1$ in at most $L_x L_y$ cost-$0$ steps:
1. *Two adjacent partial rows:* Apply the adjacent merge ($k = 2$, $\le L_x - 1 \le L_x L_y$ steps, $\Delta p \le -1$, $\Delta \Phi \le -4$).
2. *No adjacent partial rows, and $q(c) \ge 1$:* By duality, pick $y$ with $c_{y-1} = c_{y+1} = 0$ and $(c_{y-2}, c_y, c_{y+2}) \ne (0, L_x - 1, 0)$.
   - *Subcase $1 \le c_y \le L_x - 2$:* Let $y + 1, \dots, y + d$ ($d \ge 1$) be the maximal run of zeros following $y$, so $c_{y + d + 1} \ne 0$ (since $N = L_x L_y / 2 > L_x - 1$, $d \le L_y - 2$). Slide the block of $c_y$ particles one row right at a time from $y$ to $y + d$ ($d c_y$ cost-$0$ steps: shifting $c_y$ particles from $j$ to $j + 1$ when $c_{j-1} = c_{j+1} = 0$ uses moves from value $\le c_y \le L_x - 2$ with $v_{\min}(j - 1) = 0$, all cost $0$). If $c_{y + d + 1} = L_x$, then $p$ is unchanged, while $y + d$ now borders $L_x$ (not in $q$); no other row can newly enter $q$ (setting $y$ to $0$ has $c_{y-1} = 0$, so $y - 2$ cannot newly gain a $\mathtt{0}$-flanked non-$(\mathtt{0},\mathtt{0},\mathtt{H},\mathtt{0},\mathtt{0})$ or $\mathtt{F}$-flanked defect, and setting $y + d$ from $0$ to $c_y$ leaves $c_{y + d + 1} = L_x$ still not backed by $\mathtt{F}$, so $y + d + 2$ cannot newly enter $q$; note $d \le L_y - 4$ and hence $y \ne y + d + 2$: $d = L_y - 2$ gives $y + d + 1 = y - 1$, contradicting $c_{y-1} = 0$, while $d = L_y - 3$ leaves only the two nonzero rows $y$ and $y + d + 1 = y - 2$, giving sum $c_y + L_x < 2 L_x < 3 L_x \le N$, a contradiction; and if $d = L_y - 4$, then $y + d + 2 = y - 2$ borders $c_{y-3} = L_x$ and $c_{y-1} = 0$, so it is never counted in $q$). Hence $\Delta \Phi \le -1$ in $d c_y \le L_x L_y$ steps. If $c_{y + d + 1}$ is partial, perform an adjacent merge on $\{y + d, y + d + 1\}$ ($\le L_x - 1$ steps; total $\le (L_y - 2)(L_x - 2) + L_x \le L_x L_y$): dropping $y$ to $0$ never adds to $q$, merging $\{y + d, y + d + 1\}$ adds at most $6$ to $q$, and $\Delta p \le -1$, so $\Delta \Phi \le -4$.
   - *Subcase $c_y = L_x - 1$:* By $y$-reflection symmetry, assume $c_{y+2} \ne 0$. Then $(\mathtt{0}, \mathtt{H}, \mathtt{0}, c_{y+2})$ has cost $0$, and sliding all $L_x - 1$ particles from $y$ to $y + 1$ takes $L_x - 1$ cost-$0$ steps. By the exact same check with $d = 1$, either $c_{y+2} = L_x$ ($\Delta \Phi \le -1$) or $c_{y+2}$ is partial and merging $\{y + 1, y + 2\}$ gives $\Delta \Phi \le -4$ in $\le 2 L_x \le L_x L_y$ steps.
3. *No adjacent partial rows, $q(c) = 0$, and some $y$ in the third branch violates (R1)–(R5):* By $y$-reflection symmetry set $s = +1$ (so $c_{y-1} = 0, c_{y+1} = L_x$), and by duality examine only the $\ell$-side failures:
   - *(R1) fails ($c_y \le L_x - 2$ and $\ell_2 = c_{y-2}$ is partial):* Execute $y \to y - 1$ (cost $0$ since $a_{\min}(c_y) = 0$ and $v_{\max}(\ell_2) = 1$), producing $(\ell_2, 1, c_y - 1)$ on $\{y - 2, y - 1, y\}$. If $c_y = 1$, merge $\{\ell_2, 1\}$ ($\Delta p \le -1$). If $c_y \ge 2$ and $\ell_2 = L_x - 1$, execute $y - 1 \to y - 2$ to get $(L_x, 0, c_y - 1)$ ($\Delta p = -1$). If $c_y \ge 2$ and $\ell_2 \le L_x - 2$, transfer all $\ell_2$ particles from $y - 2$ to $y - 1$ (cost $0$) to get $(0, \ell_2 + 1, c_y - 1)$, then merge $\{y - 1, y\}$ ($\Delta p \le -1$). At most $2 L_x \le L_x L_y$ steps, modifying $k = 3$ rows, so $\Delta \Phi \le -3$.
   - *(R3) fails ($c_y = 1$, $\ell_2 = L_x$, $\ell_3 \in \{2, \dots, L_x - 1\}$):* Execute $y \to y - 1$ (cost $0$), then $y - 2 \to y - 3$ (tuple $(1, \mathtt{F}, \ell_3, \ell_4)$, cost $0$ since $v_{\min}(1) = 0$ and $b_{\max}(\ell_3) = 2$), then $y - 1 \to y - 2$ (cost $0$), turning $(\ell_3, L_x, 0, 1, L_x)$ into $(\ell_3 + 1, L_x, 0, 0, L_x)$ in $3$ steps ($k = 4$, $\Delta p \le -1$, $\Delta \Phi \le -2$).
   - *(R1)–(R4) hold and (R5) fails ($2 \le c_y \le L_x - 2$):* By (R1)–(R2), $(\ell_2, r_2) \in \{0, L_x\}^2 \setminus \{(0, L_x)\}$. If $(\ell_2, r_2) = (L_x, 0)$ (so $(\mathtt{F}, \mathtt{0}, c_y, \mathtt{F}, \mathtt{0})$), execute $y \to y - 1$ (cost $0$) then $y + 1 \to y$ (tuple $(\mathtt{0}, \mathtt{F}, c_y - 1, 1)$, cost $0$), reaching $(\mathtt{F}, 1, c_y, L_x - 1, \mathtt{0})$ in $2$ steps; the middle three partial rows sum to $L_x + c_y \ge L_x + 2$ with hole sum $2 L_x - c_y \ge L_x + 2$, so this lies in $\mathcal{G}_{\mathrm{seed}}$. If $(\ell_2, r_2) = (L_x, L_x)$ and $c_y \ge 3$, execute $y \to y - 1$ then $y + 1 \to y$ (cost $0$ since $c_y - 1 \ge 2 \implies b_{\max} = 2$ and $v_{\max}(1) = 1$), reaching $(\mathtt{F}, 1, c_y, L_x - 1, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ in $2$ steps. If $(\ell_2, r_2) = (L_x, L_x)$, $c_y = 2$, and $\ell_3 \ne L_x$, execute $y \to y - 1$ twice, then $y - 2 \to y - 1$ (cost $0$ since $v_{\min}(\ell_3) = 0$ and $b_{\max}(2) = 2$), then $y - 1 \to y$ (cost $0$ since $L_x \ge 6 \implies 3 \le L_x - 3$ and $v_{\min}(\mathtt{H}) = 0$), taking $(\ell_3, \mathtt{F}, 0, 2, \mathtt{F}, \mathtt{F}) \to (\ell_3, L_x - 1, 2, 1, \mathtt{F}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ (middle sum $L_x + 2$, hole sum $2 L_x - 2$) in $4$ steps. The remaining cases $(\ell_2, r_2) = (0, 0)$ (with $c_y \le L_x - 3$, or $c_y = L_x - 2$ and $r_3 \ne 0$) are exact particle-hole duals.

Iterating this descent at most $11 L_y$ times either hits a reduced vector (which lies in a sink SCC by Step 1) in at most $11 L_x L_y^2$ steps, or hits $\mathcal{G}_{\mathrm{seed}}$, from which Lemma 4.2 reaches a thick sink in at most $2 L_x L_y^2$ further steps; total length is at most $13 L_x L_y^2$. In particular, every sink SCC of $\Gamma_0$ must contain at least one reduced vector, completing Step 1 as well. $\square$

---

## 6. Adjacent One-Defect Basins, Non-Thick Sinks, and Level-1 Traps

Let $G_{\le m}$ denote the directed graph of edges in $\Omega$ with cost $c(n, n') \le m$. For any sink SCC $C \in \mathcal{S}_0$, define its *minimum exit cost* $m_C := \min\{c(u, v) : u \in C,\ v \notin C\} \in \{1, 2, 3\}$. Write $\mathcal{G}_2 \subset \Omega$ for the set of configurations $n \in \Omega$ whose row count $\pi(n)$ can reach $\mathcal{G}_{\mathrm{seed}}$ in at most $2$ cost-$0$ edges of $\Gamma_0$ (so by Lemma 4.2 and Lemma 3.2(2), every $n \in \mathcal{G}_2$ reaches every $z \in \mathcal{T}$ in $G_0$ in at most $18 L_x^3 L_y^2 + 18 L_x^2 \le 19 L_x^3 L_y^2$ transitions).

### 6.1. Adjacent one-defect basins $B_1^{\mathrm{adj}}(z)$

Fix $z \in \mathcal{T}$ with row count $\bar{z} := \pi(z) \in \{0, L_x\}^{L_y}$, and let $I_F^{(1)}, I_E^{(1)}, \dots, I_F^{(k)}, I_E^{(k)}$ ($k \ge 1$, all lengths $\ge 2$) be the alternating maximal contiguous cyclic runs of full and empty rows of $\bar{z}$. For each adjacent pair $(I_F, I_E)$ and $(y_h, y_p) \in I_F \times I_E$, write $c_z(y_h, y_p) := \bar{z} - e_{y_h} + e_{y_p}$ (so row $y_h$ is $\mathtt{H}$ and row $y_p$ is $\mathtt{1}$). Define the *adjacent one-defect basin*

$$
B_1^{\mathrm{adj}}(z) := \{z\} \;\cup\; \bigcup_{(I_F, I_E)\text{ adjacent}} \bigcup_{y_h \in I_F,\, y_p \in I_E} F\bigl(c_z(y_h, y_p)\bigr), \tag{22}
$$

let $\mathcal{S}_0^{\mathrm{adj}}(z) := \{C \in \mathcal{S}_0 : C \subset B_1^{\mathrm{adj}}(z) \setminus \{z\}\}$, $S_z := \bigcup_{C \in \mathcal{S}_0^{\mathrm{adj}}(z)} C$, and $U_z := B_1^{\mathrm{adj}}(z) \setminus (\{z\} \cup S_z)$. Also define $B_1^{\mathrm{adj}, 3}(z)$ as the set of $w \in U_z$ whose fiber is $F(c_z(y_h, y_p))$ with at least one of $y_h, y_p$ being an endpoint of its respective run $I_F$ or $I_E$.

**Lemma 6.1 (Structure of $B_1^{\mathrm{adj}}(z)$).** *Assume $L_x \ge L_y \ge 4$ with $L_y$ even.*
1. *The sets $\{B_1^{\mathrm{adj}}(z)\}_{z \in \mathcal{T}}$ are pairwise disjoint, and each is closed under cost-$0$ out-edges. Every outgoing edge from $z \in \mathcal{T}$ has cost $3$ and lands in $U_z$ (specifically in $F(c_z(b_F, b_E))$ for a shared boundary $(b_F, b_E)$ of an adjacent pair $(I_F, I_E)$).*
2. *Orient each adjacent pair $(I_F, I_E)$ of $z$ as $I_F = \{a_F, \dots, b_F\}$ (length $r_F \ge 2$) and $I_E = \{b_E, \dots, a_E\}$ (length $r_E \ge 2$) with $b_E = b_F + 1$.*
   - *If $k = 1$ and $L_y = 4$: $\mathcal{S}_0^{\mathrm{adj}}(z) = \emptyset$.*
   - *If $k = 1$ and $L_y \ge 6$: $\mathcal{S}_0^{\mathrm{adj}}(z)$ consists of the $2$ single-fiber sinks $F(c_z(b_F, a_E))$ and $F(c_z(a_F, b_E))$.*
   - *If $k \ge 2$: each of the $2k$ adjacent pairs $(I_F, I_E)$ contributes independently: $0$ sinks if $r_F = r_E = 2$; $1$ two-fiber sink $F(c_z(a_F, a_E)) \cup F(c_z(b_F, a_E))$ if $r_F = 2, r_E \ge 3$ (and dually $F(c_z(a_F, a_E)) \cup F(c_z(a_F, b_E))$ if $r_F \ge 3, r_E = 2$); and $3$ single-fiber sinks $F(c_z(b_F, a_E))$, $F(c_z(a_F, b_E))$, and $F(c_z(a_F, a_E))$ if $r_F, r_E \ge 3$.*
3. *Every $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ has $m_C = 1$, and **no** cost-$1$ edge leaving $C$ exits $B_1^{\mathrm{adj}}(z)$. Partition $S_z = S_z^{(1)} \sqcup S_z^{(2)}$, where $S_z^{(2)}$ is the union of the sinks $F(c_z(a_F, a_E))$ occurring when $k \ge 2$ and $r_F, r_E \ge 3$, and $S_z^{(1)} := S_z \setminus S_z^{(2)}$. Then for every $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ contained in $S_z^{(1)}$ (resp. $S_z^{(2)}$), there exists a subset $Y_C \subset U_z$ (independent of $v \in C$, a union of one or two fibers) such that $q_\beta(v, Y_C) \ge \varepsilon$ for every $v \in C$, and every $u \in Y_C$ reaches $\{z\}$ (resp. $S_z^{(1)}$) in $G_0$ (staying in $U_z$ until the final vertex) in at most $L_y$ vertical moves (at most $9 L_x^2 L_y$ transitions; at most $27 L_x^2$ when $L_y = 4$). Every $u \in U_z$ reaches $\{z\} \cup S_z$ in $G_0$ in at most $9 L_x^2 L_y$ transitions (at most $27 L_x^2$ when $L_y = 4$).*
4. *There exist $u_1 \in F(c_z(b_F, b_E)) \subset U_z$ and $u_2 \in \mathcal{G}_2$ with $c(z, u_1) = 3$ and $c(u_1, u_2) = 1$.*
5. *$B_1^{\mathrm{adj}, 3}(z)$ coincides with the set of $w \in U_z$ reachable in $G_0$ from $\{u \in U_z : c(z, u) = 3\} \cup \{u \in U_z : \exists v \in S_z,\ c(v, u) = 1\}$. Moreover, for $w \in B_1^{\mathrm{adj}}(z)$ there exists a spanning in-arborescence of $B_1^{\mathrm{adj}}(z)$ rooted at $w$ of total cost $|\mathcal{S}_0^{\mathrm{adj}}(z)|$ if $w = z$, $|\mathcal{S}_0^{\mathrm{adj}}(z)| + 2$ if $w \in S_z$, and $|\mathcal{S}_0^{\mathrm{adj}}(z)| + 3$ if $w \in B_1^{\mathrm{adj}, 3}(z)$.*

*Proof.* (1) For distinct $z, z' \in \mathcal{T}$, $\sum_y |\bar{z}_y - \bar{z}'_y| \ge 2 L_x \ge 8$, whereas any $u \in B_1^{\mathrm{adj}}(z)$ has $\sum_y |\pi(u)_y - \bar{z}_y| \le 2$; thus the basins are disjoint. Every edge from $z$ crosses a boundary $(b_F, b_E)$ with $4$-tuple $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{0})$, hence has cost $3$ and lands in $F(c_z(b_F, b_E))$. In $c_z(y_h, y_p)$ (only symbols $\mathtt{0}, \mathtt{1}, \mathtt{H}, \mathtt{F}$, with $\mathtt{1} \ne \mathtt{H}$ since $L_x \ge 4$), every cost-$0$ move of $\Gamma_0$ is either:
- $\mathtt{1} \to \mathtt{H}$ when $y_h, y_p$ are adjacent (yielding $\bar{z}$);
- $\mathtt{1} \to \mathtt{0}$ moving $y_p$ to an adjacent row in $I_E$, which has cost $0$ whenever $y_p \in \mathrm{int}(I_E)$ (since then $c_{y_p - s} = \mathtt{0}$), or $y_p \in \{b_E, a_E\}$ and $r_E = 2$ (since $c_{y_p + 2s} \in \{\mathtt{H}, \mathtt{F}\}$), or $y_p = b_E$ and $y_h = b_F$ (since $c_{b_F} = \mathtt{H} \ne \mathtt{F}$), or ($k = 1$, $y_p = a_E$, and $y_h = a_F$);
- $\mathtt{F} \to \mathtt{H}$ moving $y_h$ to an adjacent row in $I_F$ (exact particle-hole dual of the above).

(Indeed, $\mathtt{H} \to \mathtt{1}$ at $(b_F, b_E)$ is $(\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{0})$ of cost $1$; $\mathtt{H} \to \mathtt{0}$ is $(\mathtt{F}, \mathtt{H}, \mathtt{0}, *)$ of cost $\ge 1$; $\mathtt{F} \to \mathtt{1}$ is $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{0})$ of cost $2$ or $(\mathtt{H}, \mathtt{F}, \mathtt{1}, \mathtt{0})$ of cost $1$, since $r_E \ge 2$ forces the row beyond $\mathtt{1}$ to be $\mathtt{0}$; and $\mathtt{F} \to \mathtt{0}$ has cost $\ge 1$.) Thus $B_1^{\mathrm{adj}}(z)$ is closed under cost-$0$ out-edges, and the subsets $I_F \times I_E$ for distinct adjacent pairs (when $k \ge 2$) are pairwise disjoint and do not communicate except through $\bar{z}$.

(2) From the three rules above, whenever $y_h \in \mathrm{int}(I_F)$ it can walk at cost $0$ to either endpoint $a_F$ or $b_F$, and whenever $y_p \in \mathrm{int}(I_E)$ it can walk at cost $0$ to either $b_E$ or $a_E$. Since $(b_F, b_E) \to \bar{z}$ (and $(a_F, a_E) \to \bar{z}$ when $k = 1$), no state with an interior coordinate or with $(y_h, y_p) = (b_F, b_E)$ lies in a sink. For $k = 1$, the remaining pair is $(b_F, a_E)$ and $(a_F, b_E)$: when $L_y = 4$ ($r_F = r_E = 2$), $(b_F, a_E) \to (b_F, b_E) \to \bar{z}$ (so $\mathcal{S}_0^{\mathrm{adj}}(z) = \emptyset$); when $L_y \ge 6$ ($r_F = r_E \ge 3$), both are frozen. For $k \ge 2$, the three corners $(b_F, a_E), (a_F, b_E), (a_F, a_E)$ behave as stated: an endpoint of a run of length $2$ freely toggles between $a$ and $b$, while an endpoint of a run of length $\ge 3$ is frozen whenever the other defect is not adjacent to it.

(3) Inspect every cost-$1$ vertical move from any $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ using the cost-$1$ table of Section 3. Every boundary of $z$ carries runs of length $\ge 2$, so at any $c_z(y_h, y_p)$ with $F(c_z(y_h, y_p)) \subset C$: each $\mathtt{H}$ at a boundary of $I_F$ faces an adjacent empty run (namely $I_E$ with $r_E \ge 3$ and $y_p = a_E$ when $y_h = b_F$, or $I_E$ with $r_E \ge 3$ and $y_p = b_E$ when $k = 1$ and $y_h = a_F$, or the opposite all-$\mathtt{0}$ run $I_E'$ of length $\ge 2$ when $k \ge 2$ and $y_h = a_F$), giving tuple $(\mathtt{F}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ of cost $2$; dually, each $\mathtt{1}$ at a boundary of $I_E$ faces $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{0})$ of cost $2$; and every $\mathtt{F} \to \mathtt{0}$ boundary is either $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{0})$ (cost $3$), $(\mathtt{H}, \mathtt{F}, \mathtt{0}, \mathtt{0})$ (cost $2$), or $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{1})$ (cost $2$). The *only* cost-$1$ moves are $\mathtt{1} \to \mathtt{0}$ stepping $y_p$ inward by $1$ into $I_E$ (when $r_E \ge 3$, tuple $(\mathtt{F}, \mathtt{1}, \mathtt{0}, \mathtt{0})$) and $\mathtt{F} \to \mathtt{H}$ stepping $y_h$ inward by $1$ into $I_F$ (when $r_F \ge 3$, tuple $(\mathtt{F}, \mathtt{F}, \mathtt{H}, \mathtt{0})$), both staying inside $B_1^{\mathrm{adj}}(z)$. Furthermore, for *every* microscopic $v \in F(c_z(y_h, y_p)) \subset C$, if $r_E \ge 3$ and $y_p \in \{a_E, b_E\}$, jumping the unique particle of row $y_p$ at its current column $x_0$ directly into the adjacent empty row of $I_E$ has $d_a = 1, d_b = 0$, hence cost $1$ with zero horizontal alignment; dually, if $r_F \ge 3$ and $y_h \in \{a_F, b_F\}$, filling the unique hole of row $y_h$ from the adjacent full row of $I_F$ at its current column has $d_a = 3, d_b = 2$, cost $1$. Thus $m_C = 1$, and choosing $Y_C \subset U_z$ as follows gives $q_\beta(v, Y_C) \ge \varepsilon$ for every $v \in C$:
- For $C \subset S_z^{(1)}$: for the single-fiber sink $C = F(c_z(b_F, a_E))$ ($r_E \ge 3$), set $Y_C := F(c_z(b_F, a_E - 1))$; for the two-fiber sink $C = F(c_z(a_F, a_E)) \cup F(c_z(b_F, a_E))$ ($k \ge 2, r_F = 2, r_E \ge 3$), set the two-fiber union $Y_C := F(c_z(a_F, a_E - 1)) \cup F(c_z(b_F, a_E - 1))$; dually, set $Y_C := F(c_z(a_F + 1, b_E))$ for $F(c_z(a_F, b_E))$ ($r_F \ge 3$) and $Y_C := F(c_z(a_F + 1, a_E)) \cup F(c_z(a_F + 1, b_E))$ when $k \ge 2, r_F \ge 3, r_E = 2$. In the first two cases, from any $u \in Y_C$, walking $y_p$ from $a_E - 1$ to $b_E$ at cost $0$, toggling $a_F \to b_F$ if $r_F = 2$ and $y_h = a_F$, and annihilating to $\bar{z}$ stays in $U_z$ until $\bar{z}$ and uses at most $(r_E - 2) + 1 + 1 = r_E \le L_y$ vertical moves (dually at most $r_F \le L_y$ moves in the dual cases).
- For $C = F(c_z(a_F, a_E)) \subset S_z^{(2)}$ ($k \ge 2, r_F, r_E \ge 3$): set $Y_C := F(c_z(a_F, a_E - 1))$; walking $y_p$ at cost $0$ to $b_E$ stays in $U_z$ until hitting $F(c_z(a_F, b_E)) \subset S_z^{(1)}$ in $r_E - 2 \le L_y$ vertical moves.

Every $u \in U_z$ walks any interior coordinate(s) to $b_F$ or $b_E$ (and, if a coordinate sits at $a_F$ with $r_F = 2$ or at $a_E$ with $r_E = 2$, toggles it to $b_F$ or $b_E$ at cost $0$, or annihilates directly at $(a_F, a_E)$ when $k = 1$) to reach $\bar{z}$ or a sink in $S_z$ in at most $r_F + r_E \le L_y$ vertical moves (at most $3$ vertical moves when $L_y = 4$), giving the lifted transition bounds by Lemma 3.2(2).

(4) Fix a boundary $(b_F, b_E)$ of $z$, take $u_1 := z^{(0, b_F), (0, b_E)}$ ($c(z, u_1) = 3$), and take $u_2 := u_1^{(1, b_F), (1, b_E)}$. At $(1, b_F)$, neighbors $(2, b_F)$ and $(1, b_F - 1)$ are occupied while $(0, b_F)$ is empty ($d_a = 2$); at $(1, b_E)$, neighbor $(0, b_E)$ is occupied while $(2, b_E)$ and $(1, b_E + 1)$ are empty ($d_b = 1$). Thus $c(u_1, u_2) = 1$, and $\pi(u_2) = \bar{z} - 2 e_{b_F} + 2 e_{b_E}$. Executing $b_E \to b_E + 1$ (cost $0$ since $a_{\min}(2) = 0$ and $v_{\min}(L_x - 2) = 0$) reaches $\bar{z} - 2 e_{b_F} + e_{b_E} + e_{b_E + 1}$, whose three consecutive rows $\{b_F, b_E, b_E + 1\}$ hold $(L_x - 2, 1, 1)$ (sum $L_x \ge L_x - 1$, hole sum $2 L_x \ge L_x - 1$), hence lies in $\mathcal{G}_{\mathrm{seed}}$. Thus $u_2 \in \mathcal{G}_2$.

(5) Starting from $z \xrightarrow{3} F(c_z(b_F, b_E))$, cost-$0$ walks cover precisely $\{b_F\} \times I_E$ and $I_F \times \{b_E\}$ (and $\{a_F\} \times I_E, I_F \times \{a_E\}$ when $k = 1$, or when $r_F = 2$ or $r_E = 2$); when $k \ge 2$ and $r_F, r_E \ge 3$, the cost-$1$ inward exits from the three sinks plus cost-$0$ walks additionally cover $\{a_F\} \times \mathrm{int}(I_E)$ and $\mathrm{int}(I_F) \times \{a_E\}$, while never altering both coordinates into $\mathrm{int}(I_F) \times \mathrm{int}(I_E)$. This proves the equivalence for $B_1^{\mathrm{adj}, 3}(z)$.

For the arborescences, use *reverse cost-$0$ BFS absorption*: given any acyclic rooted set $\mathcal{R} \subset B_1^{\mathrm{adj}}(z)$, adding every vertex reaching $\mathcal{R}$ in $G_0$ along a shortest cost-$0$ path extends the spanning in-arborescence at cost $0$.
- *Root $w = z$:* Start with $\mathcal{R} = \{z\}$, absorb, then attach every $C \subset S_z^{(1)}$ (choosing a cost-$0$ internal spanning in-arborescence rooted at a vertex $v \in C$ with a cost-$1$ edge into $Y_C \subset \mathcal{R}$), absorb, then attach every $C \subset S_z^{(2)}$ (whose $Y_C$ now lies in $\mathcal{R}$), and absorb. Total cost: $|\mathcal{S}_0^{\mathrm{adj}}(z)|$.
- *Root $w \in B_1^{\mathrm{adj}}(z) \setminus \{z\}$:* Let $(I_F, I_E)$ be the adjacent pair containing $w$. Once $z$ is placed in $\mathcal{R}$, every other adjacent pair $(I_F', I_E')$ (for $k \ge 2$) is absorbed into $z$ at cost $|\mathcal{S}_0^{\mathrm{adj}}(I_F', I_E')|$ exactly as above. Thus it suffices to route the vertices of $\{z\} \cup (I_F \times I_E)$ to $w$ at cost $s + r$ ($s := |\mathcal{S}_0^{\mathrm{adj}}(I_F, I_E)|$, $r = 2$ for $w \in S_z$, $r = 3$ for $w \in B_1^{\mathrm{adj}, 3}(z)$). Start with $\mathcal{R}$ equal to $\{w\}$ (or a cost-$0$ internal spanning in-arborescence of $C_0$ rooted at $w$ if $w \in C_0 \subset S_z$) and absorb:
  - If $F(c_z(b_F, b_E)) \subset \mathcal{R}$ (or $F(c_z(a_F, a_E)) \subset \mathcal{R}$ when $k = 1$), attach $z$ via a cost-$3$ edge into $\mathcal{R}$ and absorb; then attach all remaining sinks of $(I_F, I_E)$ at cost $1$ each (first $S_z^{(1)}$, then $S_z^{(2)}$, absorbing after each). This covers all $w \in B_1^{\mathrm{adj}, 3}(z)$ with $y_h = b_F$ or $y_p = b_E$ (or with $k = 1$, or with $r_F = 2$ or $r_E = 2$, since a length-$2$ run toggles at cost $0$ to $b_F$ or $b_E$), and all $w \in S_z^{(1)}$. Total cost: $3 + s$ if $w \in B_1^{\mathrm{adj}, 3}(z)$, or $3 + (s - 1) = 2 + s$ if $w \in S_z^{(1)}$.
  - Otherwise $k \ge 2$ and $r_F, r_E \ge 3$ ($s = 3$). If $w \in C_1 := F(c_z(a_F, a_E)) \subset S_z^{(2)}$, attach $C_2 := F(c_z(b_F, a_E))$ via its cost-$1$ edge to $F(c_z(b_F - 1, a_E)) \subset \mathcal{R}$ and absorb; now $F(c_z(b_F, b_E)) \subset \mathcal{R}$, so attach $z$ (cost $3$), absorb, and attach $C_3 := F(c_z(a_F, b_E))$ (cost $1$) and absorb (cost $1 + 3 + 1 = 5 = s + 2$). If $w \in B_1^{\mathrm{adj}, 3}(z)$ has $y_h = a_F, y_p \in \mathrm{int}(I_E)$ (the case $y_p = a_E, y_h \in \mathrm{int}(I_F)$ is dual), then $F(c_z(a_F, \mathrm{int}(I_E))) \subset \mathcal{R}$; attach $C_1$ via $F(c_z(a_F, a_E - 1)) \subset \mathcal{R}$ (cost $1$) and $C_3$ via $F(c_z(a_F, b_E + 1)) \subset \mathcal{R}$ (cost $1$), then absorb (this absorbs $F(c_z(\mathrm{int}(I_F), b_E))$ and hence $F(c_z(b_F, b_E))$); next attach $z$ (cost $3$), absorb, and attach $C_2$ (cost $1$), and absorb (cost $1 + 1 + 3 + 1 = 6 = s + 3$). $\square$

### 6.2. Classification of remaining sink SCCs and level-1 traps

Assume $L_x \ge L_y \ge 6$ with $L_y$ even, and let $\mathcal{S}_0^* := \mathcal{S}_0 \setminus \bigl(\{\{z\} : z \in \mathcal{T}\} \cup \bigcup_{z \in \mathcal{T}} \mathcal{S}_0^{\mathrm{adj}}(z)\bigr)$ be all remaining sink SCCs. (When $L_y = 4$, by Lemma 5.1, $\mathcal{S}_0^* = \{\{\mathrm{alt}_0\}, \{\mathrm{alt}_1\}\}$, and we place both in $\mathcal{S}_0^{(1)}$: each exits at cost $1$ via $(\mathtt{F}, \mathtt{0}, \mathtt{F}, \mathtt{0}) \xrightarrow{1} (\mathtt{H}, \mathtt{1}, \mathtt{F}, \mathtt{0}) \xrightarrow{0} (L_x - 2, \mathtt{1}, \mathtt{F}, \mathtt{1}) \in \mathcal{G}_{\mathrm{seed}}$ directly into $\mathcal{G}_2$, setting $\mathcal{S}_0^{(2)} := \emptyset$ and $q := 0$.)

For $L_y \ge 6$, we partition $\mathcal{S}_0^*$ into three classes as follows.

**Lemma 6.2 (Type I–III classification).** *Assume $L_x \ge L_y \ge 6$ with $L_y$ even. Every $C = \bigcup_{c \in K} F(c) \in \mathcal{S}_0^*$ falls into exactly one of three classes (with $\mathcal{S}_0^{(1)} := \text{Type I} \sqcup \text{Type II}$):*

1. **Type I:** *Some $c \in K$ contains at least one of the patterns (up to $y$-reflection): (a) $(\mathtt{0}, \mathtt{0}, \mathtt{H}, \mathtt{0}, \mathtt{0})$ or $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{F}, \mathtt{F})$; (b) a frozen $\mathtt{M}$ pattern $(\mathtt{0}, \mathtt{0}, \mathtt{M}, \mathtt{F}, \mathtt{F})$; (c) a locked $2$-gap or locked $(L_x - 2)$-band; (d) a pattern $(\mathtt{0}, \mathtt{1}, \mathtt{F}, r_2)$ with $r_2 \ne \mathtt{F}$ or dual $(\ell_2, \mathtt{0}, \mathtt{H}, \mathtt{F})$ with $\ell_2 \ne \mathtt{0}$; or (e) a pattern $(p, \mathtt{F}, \mathtt{0}, q)$ with $p \ne \mathtt{F}$ and $q \ne \mathtt{0}$. Every such $C$ has $m_C = 1$, and for every $x \in C$ there is $u_x \in C$ reachable from $x$ inside $C$ in at most $18 L_x^2$ cost-$0$ transitions with $q_\beta(u_x, \mathcal{G}_2) \ge \varepsilon$.*
2. **Type II:** *Not Type I, and $m_C = 1$, with every $c \in K$ taking values solely in $\{0, 1, L_x - 1, L_x\}$ (so $p(c)$ is constant on $K$). There exists an integer function $\Psi(C) \in \{2, \dots, L_y\}$ such that for every Type II sink $C$, there exist a fixed target sink $C' \in \mathcal{S}_0 \setminus \{C\}$ — lying either in $\{\{z\} : z \in \mathcal{T}\} \cup \bigcup_z \mathcal{S}_0^{\mathrm{adj}}(z) \cup \text{Type I} \cup \text{Type III}$ or in Type II with $\Psi(C') \le \Psi(C) - 1$ — and a fixed subset $Y_C \subset C^c$ (a finite union of fibers, independent of $x \in C$) such that: (i) for every $x \in C$, there is $u_x \in C$ reachable from $x$ inside $C$ in at most $9 L_x^2$ cost-$0$ transitions with $q_\beta(u_x, Y_C) \ge \varepsilon$; and (ii) every $u \in Y_C$ reaches $C'$ in $G_0$ in at most $L_y$ vertical moves ($\le 9 L_x^2 L_y$ transitions).*
3. **Type III:** *Not Type I, and every $c \in K$ takes values solely in $\{0, 1, L_x - 1, L_x\}$ such that, decomposing $\mathbb{Z}/L_y\mathbb{Z}$ into alternating maximal cyclic runs of *dilute* rows $\{0, 1\}$ and *dense* rows $\{L_x - 1, L_x\}$, every dilute run is one of:*
   - *pure thick empty:* $\mathtt{0}^r$ ($r \ge 2$),
   - *thin empty:* $(\mathtt{0})$,
   - *locked $1$-gap:* $(\mathtt{1}, \mathtt{0})$ or $(\mathtt{0}, \mathtt{1})$,
   - *shuttling $1$-gap:* $(\mathtt{1}, \mathtt{0}^b)$ or $(\mathtt{0}^b, \mathtt{1})$ ($b \ge 2$),
   *every dense run is the particle-hole dual (pure thick full $\mathtt{F}^r$ with $r \ge 2$, thin full $(\mathtt{F})$, locked $\mathtt{H}$-band, or shuttling $\mathtt{H}$-band $(\mathtt{H}, \mathtt{F}^a)$ or $(\mathtt{F}^a, \mathtt{H})$ with $a \ge 2$), at least one run is not pure thick, and **every** non-pure-thick run is flanked on both sides by pure thick runs. Moreover, for **every** $v \in C$, $q_\beta(v, \mathcal{G}_2) \ge \varepsilon^2$.*

*Proof.* First assume $C \in \mathcal{S}_0^*$ satisfies at least one of (a)–(e) (using $L_x \ge 6$, duality, and $y$-reflection):
- (a) $(\mathtt{0}, \mathtt{0}, \mathtt{H}, \mathtt{0}, \mathtt{0}) \xrightarrow{1} (\mathtt{0}, \mathtt{0}, L_x - 2, \mathtt{1}, \mathtt{0}) \xrightarrow{0} (\mathtt{0}, \mathtt{1}, L_x - 3, \mathtt{1}, \mathtt{0}) \in \mathcal{G}_{\mathrm{seed}}$ ($L_x - 3 \ge 3$; three-row sum $L_x - 1$, hole sum $2 L_x + 1$).
- (b) In $(\mathtt{0}, \mathtt{0}, M, \mathtt{F}, \mathtt{F})$ with $2 \le M \le L_x - 2$: if $M \ge 3$, $(\mathtt{0}, \mathtt{0}, M, \mathtt{F}, \mathtt{F}) \xrightarrow{1} (\mathtt{0}, \mathtt{1}, M - 1, \mathtt{F}, \mathtt{F}) \xrightarrow{0} (\mathtt{0}, \mathtt{1}, M, \mathtt{H}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ (sum $L_x + M$, hole sum $2 L_x - M$); if $M = 2$, $(\mathtt{0}, \mathtt{0}, 2, \mathtt{F}, \mathtt{F}) \xrightarrow{1} (\mathtt{0}, \mathtt{0}, 3, \mathtt{H}, \mathtt{F}) \xrightarrow{0} (\mathtt{0}, \mathtt{1}, 2, \mathtt{H}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ ($3 \le L_x - 2$ since $L_x \ge 6$).
- (c) In a locked $2$-gap, step inside $K$ (at most $1$ cost-$0$ vertical move) to the midpoint $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{1}, \mathtt{F}, \mathtt{F})$, then $\mathtt{F} \to \mathtt{1}$ gives $(\mathtt{F}, \mathtt{H}, 2, \mathtt{1}, \mathtt{F}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ (cost $1$, $0$ further moves; sum $L_x + 2$, hole sum $2 L_x - 2$).
- (d) In $(\mathtt{0}, \mathtt{1}, \mathtt{F}, r_2)$ with $r_2 \ne \mathtt{F}$ (for a locked $1$-gap, toggle inside $K$ in $\le 1$ cost-$0$ vertical move if the non-$\mathtt{F}$ neighbor sits on the other side): execute $\mathtt{F} \to \mathtt{1}$ (cost $1$ since $r_2 \ne \mathtt{F}$) to get $(\mathtt{0}, 2, \mathtt{H}, r_2)$. Recall from Lemma 5.3 that $r_2 \in \{0, 1\}$. If $r_2 = 1$, $(2, \mathtt{H}, \mathtt{1}) \in \mathcal{G}_{\mathrm{seed}}$ directly; if $r_2 = 0$, $2 \to \mathtt{0}$ (cost $0$ since $a_{\min}(2) = 0, v_{\min}(\mathtt{H}) = 0$) gives $(\mathtt{1}, \mathtt{1}, \mathtt{H}, \mathtt{0}) \in \mathcal{G}_{\mathrm{seed}}$ (sum $L_x + 1$, hole sum $2 L_x - 1$).
- (e) In $(p, \mathtt{F}, \mathtt{0}, q)$ with $p \ne \mathtt{F}, q \ne \mathtt{0}$: execute $\mathtt{F} \to \mathtt{0}$ (cost $1$) to get $(p, \mathtt{H}, \mathtt{1}, q)$, then $\mathtt{H} \to \mathtt{1}$ (cost $0$ since $p \ne \mathtt{F}, q \ne \mathtt{0}$) to get $(p, L_x - 2, 2, q)$. If $p$ is partial ($p \in \{1, \dots, L_x - 1\}$, including $p \in \mathtt{M}$), $(p, L_x - 2, 2) \in \mathcal{G}_{\mathrm{seed}}$ directly (sum in $[L_x + 1, 2 L_x - 1]$, hole sum in $[L_x + 1, 2 L_x - 1]$); if $p = 0$, $L_x - 2 \to \mathtt{0}$ (cost $0$) gives $(\mathtt{1}, L_x - 3, 2, q) \in \mathcal{G}_{\mathrm{seed}}$ (sum $L_x$, hole sum $2 L_x$).

Every case uses at most $2$ cost-$0$ vertical moves after the cost-$1$ edge, so it lands in $\mathcal{G}_2$ (which is disjoint from $C$, hence $m_C = 1$). Given any $x \in F(c) \subset C$, pick a single witnessing pattern of type (a)–(e) in priority order (so (d) is used only when (a)–(c) are absent throughout $K$, and (e) only when (a)–(d) are absent throughout $K$). In cases (a)–(b) the defect is frozen and present in $c$ itself ($0$ vertical moves). In case (c) a single three-state oscillator is moved to its midpoint in at most $1$ cost-$0$ vertical move. In case (d) (with (a)–(c) absent, so only locked $1$-gaps and locked $\mathtt{H}$-bands oscillate), take $(\mathtt{0}, \mathtt{1}, \mathtt{F}, r_2)$ with $r_2 \in \{0, 1\}$ (dually for $\mathtt{H}$): toggling the single locked $1$-gap on the first two rows takes at most $1$ cost-$0$ vertical move, while the third row ($\mathtt{F}$) cannot belong to a locked $\mathtt{H}$-band (by (R2)) and any locked $1$-gap touching the fourth row keeps $r_2 \in \{0, 1\}$ (still $\ne \mathtt{F}$). In case (e) (with (a)–(d) absent throughout $K$), any $(p, \mathtt{F}, \mathtt{0}, q)$ with $p \ne \mathtt{F}, q \ne \mathtt{0}$ satisfies $p \in \{0, 1, L_x - 1\}$: $p = 1$ violates (d), and $p = L_x - 1$ forms a locked $\mathtt{H}$-band whose toggle puts $(\mathtt{F}, \mathtt{H}, \mathtt{0}, q)$ in (d); hence $p = \mathtt{0}$ and dually $q = \mathtt{F}$, and no locked oscillator can touch any of the four rows of $(\mathtt{0}, \mathtt{F}, \mathtt{0}, \mathtt{F})$ (toggling a locked $1$-gap at $p$ or a locked $\mathtt{H}$-band at $q$ would violate (d)), so $(\mathtt{0}, \mathtt{F}, \mathtt{0}, \mathtt{F})$ appears in every $c \in K$ with $0$ vertical moves. Thus at most $1$ cost-$0$ vertical move inside $K$ ($\le 9 L_x^2$ transitions by Lemma 3.2(2)), followed by aligning the $4$ rows of the cost-$1$ jump ($\le 8 L_x^2$ transitions), totals at most $17 L_x^2 \le 18 L_x^2$ transitions to a state $u_x \in C$ with $q_\beta(u_x, \mathcal{G}_2) \ge \varepsilon$.

Now suppose $C \in \mathcal{S}_0^*$ contains no pattern (a)–(e) in any $c \in K$. By Lemma 5.3(1) and exclusion of (a)–(c), every $c \in K$ has entries solely in $\{0, 1, L_x - 1, L_x\}$ and no three-state oscillators, so $p(c)$ is constant on $K$. Decompose $\mathbb{Z}/L_y\mathbb{Z}$ into alternating maximal cyclic runs of dilute rows $\{0, 1\}$ and dense rows $\{L_x - 1, L_x\}$. Since no two partial rows are adjacent and (a) is excluded, no $\mathtt{1}$ lies in the interior of a dilute run and no dilute run is $(\mathtt{1})$ or $(\mathtt{1}, \mathtt{1})$; by (R1), no dilute run is $(\mathtt{1}, \mathtt{0}, \mathtt{1})$. Hence every dilute run $D$ is pure thick ($\mathtt{0}^r, r \ge 2$), thin ($(\mathtt{0})$), a locked $1$-gap ($(\mathtt{1}, \mathtt{0})$ or $(\mathtt{0}, \mathtt{1})$), a shuttling $1$-gap ($(\mathtt{1}, \mathtt{0}^b)$ or $(\mathtt{0}^b, \mathtt{1}), b \ge 2$), or a *double-$1$ run* ($(\mathtt{1}, \mathtt{0}^b, \mathtt{1}), b \ge 2$). Dually for dense runs $R$.

Inspect the flanks of each non-pure-thick dilute run $D$ (bordered by dense runs $R_L, R_R$):
- By (d), every $\mathtt{1}$ at an endpoint of $D$ borders $\mathtt{F}, \mathtt{F}$ (i.e., the adjacent dense run has length $\ge 2$ and starts with $\mathtt{F}, \mathtt{F}$ on that side).
- By (d), if $D = (\mathtt{0})$, then $R_L$ ends with $\mathtt{F}$ and $R_R$ starts with $\mathtt{F}$ (since an $\mathtt{H}$ at the end of $R_L$ cannot be $(\mathtt{H})$ by (a), hence yields $(\mathtt{F}, \mathtt{H}, \mathtt{0}, \ell_2)$ with $\ell_2 \in \{\mathtt{H}, \mathtt{F}\}$ from $R_R$, violating (d)); moreover $R_L$ cannot be $(\mathtt{F})$ (else (e)) and cannot be a locked $\mathtt{H}$-band $(\mathtt{H}, \mathtt{F})$ (since toggling $R_L$ inside $K$ gives $(\mathtt{F}, \mathtt{H})$ adjacent to $(\mathtt{0}, \mathtt{F})$, violating (d)); symmetrically for $R_R$. Thus $D = (\mathtt{0})$ is flanked by $\mathtt{F}, \mathtt{F}$ on both sides.
- For a locked $1$-gap $D = (\mathtt{1}, \mathtt{0})$, toggling inside $K$ puts $\mathtt{1}$ at both ends, so $D$ is flanked by $\mathtt{F}, \mathtt{F}$ on both sides.

Next list *every* cost-$1$ vertical move out of $c$ using the cost-$1$ table of Section 3: there are no $\mathtt{M}$ rows, no adjacent $\mathtt{H}, \mathtt{1}$, no $(p, \mathtt{F}, \mathtt{0}, q)$ with $p \ne \mathtt{F}, q \ne \mathtt{0}$, no $(\mathtt{F}, \mathtt{F}, \mathtt{1}, \neg \mathtt{0})$ or $(\neg \mathtt{F}, \mathtt{F}, \mathtt{1}, \mathtt{0})$ (since every $\mathtt{1}$ borders $\mathtt{0}$ on one side and $\mathtt{F}, \mathtt{F}$ on the other), and dually for $\mathtt{H}$. Thus the **only** cost-$1$ moves are:
- stepping a $\mathtt{1}$ at an end of a shuttling $1$-gap or double-$1$ run inward into the adjacent $\mathtt{0}$ (tuple $(\mathtt{F}, \mathtt{1}, \mathtt{0}, \mathtt{0})$, since $b \ge 2$);
- stepping an $\mathtt{H}$ at an end of a shuttling $\mathtt{H}$-band or double-$\mathtt{H}$ run inward into the adjacent $\mathtt{F}$ (dual).

Note that every such cost-$1$ move holds from *every* microscopic $u \in F(c)$ without horizontal alignment (jumping the unique particle of row $\mathtt{1}$ or filling the unique hole of row $\mathtt{H}$ in its own column).

If $C$ has no double-$1$ or double-$\mathtt{H}$ run, and every non-pure-thick run is flanked on both sides by pure thick runs, then $C$ is **Type III** (at least one run is non-pure-thick since $C \not\subset \mathcal{T}$). In every Type III configuration $v \in F(c)$, pick any non-pure-thick run (by duality, a dilute run $D$ flanked by $\mathtt{F}, \mathtt{F}$):
- If $D = (\mathtt{0})$ at row $y$, jumping $(0, y - 1) \to (0, y)$ has $d_a = 3, d_b = 1$ (cost $2$) and gives $(\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{F}, \mathtt{F}) \xrightarrow{0} (\mathtt{F}, L_x - 2, 2, \mathtt{F}, \mathtt{F}) \xrightarrow{0} (\mathtt{F}, L_x - 2, 3, \mathtt{H}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ ($2$ cost-$0$ moves; sum $2 L_x$, hole sum $L_x$).
- If $D$ is a locked $1$-gap $(\mathtt{1}, \mathtt{0})$ (putting $b := 1$) or a shuttling $1$-gap $(\mathtt{1}, \mathtt{0}^b)$ ($b \ge 2$) starting at row $y$ (the reversed orientations $(\mathtt{0}, \mathtt{1})$ and $(\mathtt{0}^b, \mathtt{1})$ are handled identically by $y$-reflection), let $x_0$ be the unique column with $v_{(x_0, y)} = 1$; jumping $(x_0 + 1, y - 1) \to (x_0 + 1, y)$ has $d_a = 3, d_b = 1$ (cost $2$) and gives $(\mathtt{F}, \mathtt{H}, 2, \mathtt{0}^b, \mathtt{F}, \mathtt{F}) \xrightarrow{0} (\mathtt{F}, \mathtt{H}, \mathtt{1}, \mathtt{1}, \mathtt{0}^{b-1}, \mathtt{F}, \mathtt{F}) \in \mathcal{G}_{\mathrm{seed}}$ ($1$ cost-$0$ move; sum $L_x + 1$, hole sum $2 L_x - 1$).

Hence $q_\beta(v, \mathcal{G}_2) \ge \varepsilon^2$ for every $v \in C$, proving (3).

Otherwise, $C$ is **Type II**, and at least one of three mutually exclusive cases holds (in priority order; recall $y$-reflection and duality):
- **Case (IIa):** $c$ has a double-$1$ run $(\mathtt{1}, \mathtt{0}^b, \mathtt{1})$ ($b \ge 2$). Stepping the left $\mathtt{1}$ inward at cost $1$ and walking it across $\mathtt{0}^b$ at cost $0$ ($b - 1$ moves), then merging $\mathtt{1} \to \mathtt{1}$ ($1$ move, cost $0$), yields $(\mathtt{F}, \mathtt{F}, \mathtt{0}^{b+1}, 2, \mathtt{F}, \mathtt{F})$ in $b \le L_y$ cost-$0$ vertical moves. Since $b + 1 \ge 3$ and both ends are buffered by $\mathtt{F}, \mathtt{F}$, the resulting vector is reduced (all other runs retain their flanks of length $\ge 2$) and contains $(\mathtt{0}, \mathtt{0}, 2, \mathtt{F}, \mathtt{F})$, so it lies in a Type I sink $C'$.
- **Case (IIb):** Not (IIa), and $c$ has a shuttling $1$-gap $D = (\mathtt{1}, \mathtt{0}^b)$ ($b \ge 2$) whose $\mathtt{0}$-end borders a dense run $R_R$ that is either $(\mathtt{F})$, starts with $\mathtt{H}$ (a shuttling $\mathtt{H}$-band $(\mathtt{H}, \mathtt{F}^a)$), or is a locked $\mathtt{H}$-band (first toggled inside $K$ in $\le 1$ cost-$0$ vertical move to $(\mathtt{H}, \mathtt{F})$). Step $\mathtt{1}$ inward at cost $1$ and walk it across $\mathtt{0}^b$ ($b - 1$ cost-$0$ moves). If $R_R = (\mathtt{F})$, we land in $(\mathtt{F}, \mathtt{F}, \mathtt{0}^b, \mathtt{1}, \mathtt{F}, \mathtt{0}, \mathtt{0})$, which is reduced and satisfies (d) (Type I). If $R_R$ starts with $\mathtt{H}$, add the cost-$0$ annihilation $\mathtt{1} \to \mathtt{H}$, turning $D R_R$ into $\mathtt{0}^{b+1} \mathtt{F}^{|R_R|}$ ($b \le L_y$ cost-$0$ moves total); this strictly decreases $p$ by $2$ and stays reduced (flanks can only thicken).
- **Case (IIc):** Not (IIa)–(IIb). Since $C$ is not Type III, some non-pure-thick run is not flanked on both sides by pure thick runs. By the flank rules above, every $(\mathtt{0})$ and locked $1$-gap is flanked by $\mathtt{F}, \mathtt{F}$ on both sides, and every shuttling $1$-gap is flanked by $\mathtt{F}, \mathtt{F}$ on its $\mathtt{1}$-end; since (IIb) fails, the dense run bordering the $\mathtt{0}$-end of every shuttling $1$-gap also starts with $\mathtt{F}, \mathtt{F}$. Thus the only non-pure-thick dense run that begins or ends with $\mathtt{F}, \mathtt{F}$ is a shuttling $\mathtt{H}$-band at its $\mathtt{F}^a$-end ($a \ge 2$). Hence two adjacent non-pure-thick runs can occur only when some shuttling $\mathtt{H}$-band $R = (\mathtt{F}^a, \mathtt{H})$ ($a \ge 2$) meets (at its $\mathtt{F}^a$-end) a thin $(\mathtt{0})$, a locked $1$-gap, a shuttling $1$-gap $(\mathtt{0}^b, \mathtt{1})$ ($b \ge 2$), or a shuttling $1$-gap $(\mathtt{1}, \mathtt{0}^b)$ ($b \ge 2$), or the dual. If $R$ meets a locked $1$-gap, first toggle that gap inside $K$ to $(\mathtt{0}, \mathtt{1})$ ($\le 1$ cost-$0$ vertical move). Now step $\mathtt{H}$ inward at cost $1$ and walk it across $\mathtt{F}^a$ ($a - 1$ cost-$0$ moves): if $R$ meets $(\mathtt{0})$, we land in a reduced Type I sink (by (d)); if $R$ meets $(\mathtt{0}, \mathtt{1})$ or $(\mathtt{0}^b, \mathtt{1})$, add the cost-$0$ annihilation $\mathtt{1} \to \mathtt{H}$ to get a reduced sink with $p' = p - 2$; if $R$ meets $(\mathtt{1}, \mathtt{0}^b)$ ($b \ge 2$), we land in a reduced sink $C'$ with $R$ replaced by $(\mathtt{H}, \mathtt{F}^a)$, which satisfies $p(C') = p(C)$ and lies either in $\bigcup_z \mathcal{S}_0^{\mathrm{adj}}(z)$ or in Case (IIb).

To obtain a single target sink $C'$ and exit set $Y_C \subset C^c$ independent of $x \in C$, fix once and for all one specific witnessing run (or adjacent pair of runs) of $C$ in Case (IIa), (IIb), or (IIc), together with a fixed side in (IIa). Every other locked $1$-gap and locked $\mathtt{H}$-band of $C$ has a disjoint core untouched by this move sequence, so the resulting reduced sink SCC $C' \in \mathcal{S}_0 \setminus \{C\}$ is independent of their phases (note $C' \ne C$: in (IIa) $C'$ contains a $2$ or $L_x - 2$ row, on annihilation $p(C') = p(C) - 2$, and in the remaining subcases the moved defect flips to the opposite end of its run). Let $K_0 \subset K$ be the set of row-count vectors in $K$ in which the at most one locked oscillator requiring a toggle in (IIb) or (IIc) is in its required phase; for each $\tilde{c} \in K_0$, let $c_1(\tilde{c}) \notin K$ be the row-count vector after the fixed alignment-free cost-$1$ inward step, and set $Y_C := \bigcup_{\tilde{c} \in K_0} F(c_1(\tilde{c})) \subset C^c$. Given any $x \in F(c) \subset C$, at most $1$ cost-$0$ vertical move inside $K$ reaches some $u_x \in \bigcup_{\tilde{c} \in K_0} F(\tilde{c})$ ($\le 9 L_x^2$ transitions by Lemma 3.2(2)), with $q_\beta(u_x, Y_C) \ge \varepsilon$; conversely, every $u \in F(c_1(\tilde{c})) \subset Y_C$ reaches $C'$ along the prescribed sequence of at most $L_y$ cost-$0$ vertical moves ($\le 9 L_x^2 L_y$ transitions by Lemma 3.2(2)). Define $\Psi(C) := p(C) + \mathbf{1}_{C \in \text{(IIc)}}$. Every Type II sink contains a double or shuttling run, so $p(C) \ge 1$; since $\sum c_y \equiv 0 \pmod{L_x}$ and only values in $\{0, 1, L_x - 1, L_x\}$ occur (with $L_x \ge 6$), in fact $p(C) \ge 2$, while no two partial rows are adjacent, so $p(C) \le L_y / 2$ and $\Psi(C) \in \{2, \dots, L_y\}$. In Case (IIa), $C'$ is Type I. In Case (IIb), either $C'$ is outside Type II or $\Psi(C') \le p(C') + 1 = p(C) - 1 = \Psi(C) - 1$. In Case (IIc), either $C'$ is outside Type II, or $p(C') = p(C) - 2$ ($\Psi(C') \le p(C) - 1 < \Psi(C)$), or $C' \in \text{(IIb)}$ with $p(C') = p(C)$ ($\Psi(C') = p(C) = \Psi(C) - 1$). Note that along the cost-$0$ walk from $u \in Y_C$ to $C'$, every state prior to entering $C'$ has either an interior $\mathtt{1}$/$\mathtt{H}$ or an adjacent $(\mathtt{1}, \mathtt{1})$, $(\mathtt{H}, \mathtt{H})$, or $(\mathtt{1}, \mathtt{H})$ pair (none in $C'$, since $C'$ has no three-state oscillators), and cannot lie in any other sink SCC $C'' \ne C'$ because sink SCCs are closed under cost-$0$ out-edges. $\square$

**Lemma 6.3 (Splitting Type III into $\mathcal{S}_0^{(2)}$ and level-1 traps $K_1, \dots, K_q$).** *Assume $L_x \ge L_y \ge 6$ with $L_y$ even, and let $C$ be a Type III sink SCC with $s \ge 0$ shuttling runs.*
1. *If $s = 0$, then $m_C = 2$. Let $\mathcal{S}_0^{(2)}$ be the set of all Type III sinks with $s = 0$.*
2. *If $s \ge 1$, then $m_C = 1$. Every cost-$1$ edge leaving $C$ moves the unique defect ($\mathtt{1}$ or $\mathtt{H}$) of a single shuttling run $(\mathtt{1}, \mathtt{0}^b)$ (resp. $(\mathtt{H}, \mathtt{F}^a)$) by one step into the interior of that run; the resulting *bridge* configurations have cost-$0$ moves only along that single defect (through all interior positions $1, \dots, b - 1$, reaching the two endpoints $0$ and $b$, which lie in $C$ and in the flipped Type III sink $C'$) and inside the locked oscillators. Consequently, the Type III sinks with $s \ge 1$ partition into finitely many pairwise disjoint *level-1 traps* $K_1, \dots, K_q$, where each $K_j$ has size $2^{s_j}$ (indexed by the binary orientations $\{0, 1\}^{s_j}$ of its $s_j$ shuttling runs). Defining $S_{K_j} := \bigcup_{C \in K_j} C$ and*
   $$
   \widehat{K}_j := S_{K_j} \;\cup\; \bigl\{ u \in \Omega : u \text{ is reachable in } G_0 \text{ from some } v' \text{ with } \exists v \in S_{K_j},\ c(v, v') = 1 \bigr\}, \tag{23}
   $$
   *the basins $\widehat{K}_1, \dots, \widehat{K}_q$ are pairwise disjoint, disjoint from every $B_1^{\mathrm{adj}}(z)$, every $C \in \mathcal{S}_0^{(2)}$, every $C \in \mathcal{S}_0^{(1)}$, and $\mathcal{G}_2$, and each $\widehat{K}_j$ is closed under cost-$0$ out-edges. Every $u \in \widehat{K}_j \setminus S_{K_j}$ reaches $S_{K_j}$ in $G_0$ in at most $L_y$ vertical moves ($\le 9 L_x^2 L_y$ transitions). For every $w \in \widehat{K}_j$, $\widehat{K}_j$ has a spanning in-arborescence rooted at $w$ of cost $|K_j| - 1$ if $w \in S_{K_j}$ and $|K_j|$ if $w \in \widehat{K}_j \setminus S_{K_j}$.*

*Proof.* From the proof of Lemma 6.2, the only cost-$1$ moves out of a Type III sink are inward hops of a shuttling $\mathtt{1}$ or $\mathtt{H}$. Thus $s = 0$ implies $m_C \ge 2$, and $q_\beta(v, \mathcal{G}_2) \ge \varepsilon^2$ gives $m_C = 2$. For $s \ge 1$, every shuttling run is flanked on both sides by pure thick runs ($\mathtt{F}^{\ge 2}$ for $(\mathtt{1}, \mathtt{0}^b)$, $\mathtt{0}^{\ge 2}$ for $(\mathtt{H}, \mathtt{F}^a)$). When one shuttling run is in transit as $(\mathtt{F}, \mathtt{F}, \mathtt{0}^i, \mathtt{1}, \mathtt{0}^{b-i}, \mathtt{F}, \mathtt{F})$ with $1 \le i \le b - 1$, the $\mathtt{1}$ is flanked by $\mathtt{0}$ on both sides, so its cost-$0$ moves are solely $i \mapsto i \pm 1$ (since $b \ge 2$, if $i = 1$ the $\mathtt{F} \to \mathtt{0}$ move to its left is $(\mathtt{F}, \mathtt{F}, \mathtt{0}, \mathtt{1})$ of cost $2$); all other runs remain buffered by pure thick runs and allow only their locked-oscillator toggles. At $i = 0$ and $i = b$ the walk hits $C$ and $C'$ (which differ solely in the orientation of that one shuttling run). Thus $\widehat{K}_j \setminus S_{K_j}$ splits into pairwise disjoint *bridge channels*, one for each undirected edge $\{C, C'\}$ of the $s_j$-dimensional hypercube $\{0, 1\}^{s_j}$; every state in a channel reaches $C$ (and $C'$) in at most $b - 1 \le L_y$ cost-$0$ vertical moves, and uniquely recovers the underlying block decomposition (hence all $\widehat{K}_j$ are pairwise disjoint, cost-$0$ closed, and disjoint from all other sink families, from $U_z$, and from $\mathcal{G}_2$).

For the internal arborescence: if $w \in C_0 \in K_j$, choose a spanning in-tree of the hypercube $\{0, 1\}^{s_j}$ rooted at $C_0$ ($|K_j| - 1$ edges). Starting from a cost-$0$ internal spanning in-arborescence of $C_0$ rooted at $w$, perform reverse cost-$0$ BFS absorption inside $\widehat{K}_j$ (absorbing all bridges incident to $C_0$); then attach the remaining sinks of $K_j$ in non-decreasing hypercube distance from $C_0$, each via one cost-$1$ edge into the bridge channel of its parent hypercube edge (already in $\mathcal{R}$), absorbing after each step. Total cost: $|K_j| - 1$. If $w \in \widehat{K}_j \setminus S_{K_j}$ lies in the bridge channel of a hypercube edge $\{C_L, C_R\}$, start from $\mathcal{R} = \{w\}$ and absorb inside $\widehat{K}_j$ (this absorbs the entire $\{C_L, C_R\}$ channel, since all interior positions $1, \dots, b - 1$ and all locked-oscillator phases communicate at cost $0$). Attach both $C_L$ and $C_R$ via one cost-$1$ edge each into that channel (cost $2$) and perform reverse cost-$0$ BFS absorption inside $\widehat{K}_j$; then choose a spanning in-forest of $\{0, 1\}^{s_j}$ rooted at $\{C_L, C_R\}$ and attach the remaining $|K_j| - 2$ sinks in non-decreasing hypercube distance from $\{C_L, C_R\}$ (cost $1$ each, using only disjoint other channels), absorbing after each step. Total cost: $|K_j|$. $\square$

*(Remark: a level-1 trap exists on $\Lambda_{18}$, for example $(18, 18, 1, 0, 0, 18, 18, 0, 0, 17, 18, 18, 0, 0, 0, 0, 18, 18)$, which has $s_j = 2$, $|K_j| = 4$ singleton-fiber sinks, and $4$ bridge fibers, $|\pi(\widehat{K}_j)| = 8$.)*

---

## 7. Proofs of Theorem 1 and Theorem 2

### 7.1. Proof of Theorem 1

By Lemma 6.1(1) and Lemma 6.3(2), the following subsets of $\Omega$ (called *blocks*) are pairwise disjoint and each is closed under cost-$0$ out-edges:

$$
\mathcal{B} := \bigl\{ B_1^{\mathrm{adj}}(z) : z \in \mathcal{T} \bigr\} \;\cup\; \mathcal{S}_0^{(2)} \;\cup\; \bigl\{ \widehat{K}_j : 1 \le j \le q \bigr\} \;\cup\; \mathcal{S}_0^{(1)}. \tag{24}
$$

Moreover, every sink SCC in $\mathcal{S}_0$ is contained in a unique block of $\mathcal{B}$. Assign to each $B \in \mathcal{B}$ its *exit weight*

$$
\kappa(B) := \begin{cases}
|\mathcal{S}_0^{\mathrm{adj}}(z)| + 4, & B = B_1^{\mathrm{adj}}(z),\\
2, & B \in \mathcal{S}_0^{(2)},\\
|K_j| + 1, & B = \widehat{K}_j,\\
1, & B \in \mathcal{S}_0^{(1)},
\end{cases}
\qquad
V_* := \sum_{B \in \mathcal{B}} \kappa(B) - 4. \tag{25}
$$

**Step 1 (Lower bounds on $V(w)$).** Let $w \in \Omega$ and $T \in \mathcal{A}(w)$. For any $B \in \mathcal{B}$, write $c(T|_B) := \sum_{(u, v) \in T,\, u \in B} c(u, v)$, so $c(T) \ge \sum_{B \in \mathcal{B}} c(T|_B)$ by disjointness. Note that for any sink SCC $C \in \mathcal{S}_0$ with $w \notin C$, $T$ must contain at least one edge leaving $C$, contributing at least $m_C$ to $c(T|_C)$.

- If $w \notin B$, we claim $c(T|_B) \ge \kappa(B)$. For $B \in \mathcal{S}_0^{(2)}$ ($m_B = 2$) and $B \in \mathcal{S}_0^{(1)}$ ($m_B = 1$) this is immediate. For $B = \widehat{K}_j$, each of the $|K_j|$ disjoint sinks $C \in K_j$ contributes at least $1$, giving $c(T|_B) \ge |K_j|$; if equality held, every sink $C \in K_j$ would have exactly one outgoing edge of cost $1$ (which lands inside $\widehat{K}_j$ by (23)) and every vertex in $\widehat{K}_j \setminus S_{K_j}$ would have an outgoing edge of cost $0$ (which stays inside $\widehat{K}_j$ by Lemma 6.3(2)), so no edge of $T$ would leave $\widehat{K}_j$, contradicting $w \notin \widehat{K}_j$. Hence $c(T|_{\widehat{K}_j}) \ge |K_j| + 1$. For $B = B_1^{\mathrm{adj}}(z)$, $z$ contributes at least $3$ and each $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ contributes at least $1$, giving $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 3$; if equality held, $z$'s outgoing edge would have cost $3$ (landing in $B$), each $C$ would exit via cost $1$ (landing in $B$ by Lemma 6.1(3)), and every $u \in U_z$ would use a cost-$0$ edge (staying in $B$ by Lemma 6.1(1)), contradicting $w \notin B$. Hence $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 4$.
- If $w \in B$ for a unique $B \in \mathcal{B}$, we lower-bound $c(T|_B) - \kappa(B)$:
  - $w = z \in B_1^{\mathrm{adj}}(z)$: each $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ contributes $\ge 1$, so $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| = \kappa(B) - 4$.
  - $w \in C_0 \subset S_z \subset B_1^{\mathrm{adj}}(z)$: $z$ contributes $\ge 3$ and each $C \in \mathcal{S}_0^{\mathrm{adj}}(z) \setminus \{C_0\}$ contributes $\ge 1$, so $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 2 = \kappa(B) - 2$.
  - $w \in B_1^{\mathrm{adj}, 3}(z) \subset B_1^{\mathrm{adj}}(z)$: $z$ contributes $\ge 3$ and each $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ contributes $\ge 1$, so $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 3 = \kappa(B) - 1$.
  - $w \in U_z \setminus B_1^{\mathrm{adj}, 3}(z)$: as above $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 3$. If equality held, follow the unique directed $T$-path from $z$ to $w$: $z$ takes a cost-$3$ edge into $U_z$, then cost-$0$ edges; by Lemma 6.1(5), since $w \notin B_1^{\mathrm{adj}, 3}(z)$, this path cannot hit $w$ and (by acyclicity) cannot return to $z$, so it must enter some $C^{(1)} \in \mathcal{S}_0^{\mathrm{adj}}(z)$. Because $c(T|_{C^{(1)}}) = 1 = m_{C^{(1)}}$, $T$ contains a unique edge leaving $C^{(1)}$, of cost $1$ and landing in $U_z$ (by Lemma 6.1(3), as every cost-$1$ exit from a sink in $\mathcal{S}_0^{\mathrm{adj}}(z)$ steps inward into $U_z$). Following that edge and subsequent cost-$0$ edges again avoids $w$ (by Lemma 6.1(5)), $z$, and $C^{(1)}$ (re-entering $C^{(1)}$ would force the path to traverse its unique exit edge again, forming a cycle), so it must enter a distinct $C^{(2)} \in \mathcal{S}_0^{\mathrm{adj}}(z)$. Repeating contradicts the finiteness of $\mathcal{S}_0^{\mathrm{adj}}(z)$. Thus $c(T|_B) \ge |\mathcal{S}_0^{\mathrm{adj}}(z)| + 4 = \kappa(B)$.
  - $w \in C \in \mathcal{S}_0^{(2)}$: $c(T|_B) \ge 0 = \kappa(B) - 2$.
  - $w \in C_0 \subset S_{K_j} \subset \widehat{K}_j$: the $|K_j| - 1$ sinks in $K_j \setminus \{C_0\}$ each contribute $\ge 1$, so $c(T|_B) \ge |K_j| - 1 = \kappa(B) - 2$.
  - $w \in \widehat{K}_j \setminus S_{K_j}$: all $|K_j|$ sinks in $K_j$ contribute $\ge 1$, so $c(T|_B) \ge |K_j| = \kappa(B) - 1$.
  - $w \in C \in \mathcal{S}_0^{(1)}$: $c(T|_B) \ge 0 = \kappa(B) - 1$.

Summing over all $B \in \mathcal{B}$ shows $V(w) \ge V_* + r(w)$ for every $w \in \Omega$, where $r(w) \in \{0, 2, 3, 4\}$ denotes the tier assigned to $w$ on the right-hand side of (6).

**Step 2 (Matching upper bounds on $V(w)$).** Fix $w \in \Omega$. We build a spanning in-arborescence rooted at $w$ by growing a set $\mathcal{R} \subset \Omega$ (equipped with an acyclic spanning in-arborescence rooted at $w$) using reverse cost-$0$ BFS absorption in $G_0$ (denoting the closure by $\overline{\mathcal{R}}$, added at cost $0$).

1. *Initialization:* If $w$ belongs to a block $B_0 \in \mathcal{B}$ with $r(w) \le 3$, initialize $\mathcal{R} = B_0$ equipped with the internal spanning in-arborescence rooted at $w$ of cost $\kappa(B_0) - 4 + r(w)$ from Lemma 6.1(5), Lemma 6.3(2), or a cost-$0$ spanning in-arborescence of the sink SCC $B_0$. If $r(w) = 4$ (either $w \notin \bigcup \mathcal{B}$, or $w \in U_{z_0} \setminus B_1^{\mathrm{adj}, 3}(z_0)$ for some $z_0 \in \mathcal{T}$), initialize $\mathcal{R} = \{w\}$ (cost $0$). Replace $\mathcal{R}$ by $\overline{\mathcal{R}}$ (cost $0$). By Lemma 4.2, $\pi^{-1}(\mathcal{G}_{\mathrm{seed}}) \subset \overline{\mathcal{R}}$ and hence $\mathcal{G}_2 \subset \overline{\mathcal{R}}$. Because every block $B \in \mathcal{B}$ is closed under cost-$0$ out-edges, $\overline{\mathcal{R}}$ is disjoint from every block $B \in \mathcal{B}$ not containing $w$.
2. *Attaching $B_1^{\mathrm{adj}}(z)$, $\mathcal{S}_0^{(2)}$, and $\widehat{K}_j$:* For each $B = B_1^{\mathrm{adj}}(z)$ not yet initialized (including $B_1^{\mathrm{adj}}(z_0)$ when $w \in U_{z_0} \setminus B_1^{\mathrm{adj}, 3}(z_0)$: note $u_1 \in F(c_{z_0}(b_F, b_E))$, $z_0$, and all $C \in \mathcal{S}_0^{\mathrm{adj}}(z_0)$ lie outside $\overline{\{w\}}$ by Lemma 6.1(1),(5)), pick $u_1, u_2$ from Lemma 6.1(4), add the cost-$1$ edge $(u_1, u_2)$ (since $u_2 \in \mathcal{G}_2 \subset \mathcal{R}$) and the cost-$3$ edge $(z, u_1)$, replace $\mathcal{R}$ by $\overline{\mathcal{R}}$, and then attach every $C \in \mathcal{S}_0^{\mathrm{adj}}(z)$ (first $S_z^{(1)}$, absorbing, then $S_z^{(2)}$, absorbing) via one cost-$1$ edge from $C$ into $Y_C$ (now inside $\mathcal{R}$) plus a cost-$0$ internal spanning in-arborescence of $C$. This covers all of $B_1^{\mathrm{adj}}(z)$ at total cost $|\mathcal{S}_0^{\mathrm{adj}}(z)| + 4 = \kappa(B)$. Next, attach each uninitialized $C \in \mathcal{S}_0^{(2)}$ via one cost-$2$ edge to $\mathcal{G}_2 \subset \mathcal{R}$ plus a cost-$0$ internal spanning in-arborescence (cost $2 = \kappa(C)$), and absorb. Next, attach each uninitialized $\widehat{K}_j$ by fixing one $C_0 \in K_j$ with a cost-$2$ edge to $\mathcal{G}_2 \subset \mathcal{R}$ and attaching the remaining $|K_j| - 1$ sinks to $C_0$ via the internal arborescence of Lemma 6.3(2) rooted at the tail of that edge (cost $2 + (|K_j| - 1) = \kappa(\widehat{K}_j)$), and absorb.
3. *Attaching $\mathcal{S}_0^{(1)}$:* Order all remaining (uninitialized) sinks of $\mathcal{S}_0^{(1)}$ with Type I (or $\{\mathrm{alt}_0\}, \{\mathrm{alt}_1\}$ when $L_y = 4$) first, followed by Type II in non-decreasing order of $\Psi(C)$ from Lemma 6.2(2). Attach each $C$ in order: by Lemma 6.2(1)–(2), $C$ has a cost-$1$ edge landing in a set that reaches $\mathcal{G}_2$, a block already attached in Step 2, or a sink $C'$ either earlier in this list or equal to the initialized $B_0$ — hence landing in the current $\mathcal{R}$. Attach $C$ using a cost-$0$ internal spanning in-arborescence rooted at the tail of that edge plus the cost-$1$ edge (cost $1 = \kappa(C)$), and absorb.

After Step 3, $\mathcal{R}$ contains every sink SCC in $\mathcal{S}_0$; since $\mathcal{R} = \overline{\mathcal{R}}$ and every vertex of $\Omega$ reaches $\mathcal{S}_0$ in $G_0$, we have $\mathcal{R} = \Omega$. Summing the added edge costs gives $V(w) \le V_* + r(w)$. Combining with Step 1 yields $V_{\min} = V_*$ and $\Delta V(w) = r(w)$ for all $w \in \Omega$. Parts (1) and (2) now follow from (16).

**Step 3 (Finite drive $E \ge 12$ and threshold).** By Lemma 2.1(1), every forward horizontal jump has $\Delta H \le 12$, so for every $E \ge 12$, $\Delta H - E \le 0$ and its rate under $Q_{\beta, E}$ is $w(\beta(\Delta H - E)) = 1$ identically. Transverse rates are identical to $Q_\beta$. Every backward horizontal jump stays within a single fiber $F(c)$ and has $\Delta H \ge -12$, hence rate $e^{-\beta(\Delta H + E)} = \varepsilon^{\tilde{c}}$ with $\tilde{c} := (\Delta H + E)/4 \ge \alpha_E := (E - 12)/4 \ge 0$. For any spanning in-arborescence $T$ of $Q_{\beta, E}$ rooted at $w$, decompose its cost into transverse plus backward-horizontal parts: $\tilde{c}(T) = \tilde{c}_{\mathrm{tr}}(T) + \tilde{c}_{\mathrm{bk}}(T)$. Because every block $B \in \mathcal{B}$, every sink SCC $C \in \mathcal{S}_0$, and each subset $U_z$ and $B_1^{\mathrm{adj}, 3}(z)$ is a union of fibers $F(c)$, no backward-horizontal edge ever leaves any of these sets (in particular, none crosses between $B_1^{\mathrm{adj}, 3}(z)$ and $U_z \setminus B_1^{\mathrm{adj}, 3}(z)$). Repeating Step 1 verbatim on the transverse edges of $T$ therefore yields $\tilde{c}_{\mathrm{tr}}(T) \ge V(w)$.

- If $E > 12$, then $\alpha_E > 0$, so $\tilde{c}(T) \ge V(w) + \alpha_E \cdot (\text{number of backward edges in } T)$, with equality $\tilde{c}(T) = V(w)$ if and only if $T$ uses zero backward edges and lies in $\{T \in \mathcal{A}(w) : c(T) = V(w)\}$. Moreover, every $T \notin \{T \in \mathcal{A}(w) : c(T) = V(w)\}$ has $\tilde{c}(T) \ge V(w) + \min(1, \alpha_E)$. Applying Lemma 2.2 gives $W_{\beta, E}(w) = \varepsilon^{V(w)} (N_{\min}(w) + O(e^{-\min(4, E-12)\beta}))$, proving (7) and $\lim_{\beta\to\infty} \mu_{\beta, E} = \mu_\infty$.
- If $E = 12$, then $\tilde{c} \in \mathbb{Z}_{\ge 0}$ (with $\tilde{c} = 0$ on backward jumps having $\Delta H = -12$), so $\min_T \tilde{c}(T) = V(w)$ still holds for every $w \in \Omega$, giving $\mu_{\beta, 12}(w) = \Theta(e^{-4\beta \Delta V(w)})$ and $\mathrm{supp}(\lim_{\beta\to\infty} \mu_{\beta, 12}) = \mathcal{T}$ (while $N_{\min}^{E=12}(w)$ can strictly exceed $N_{\min}(w)$).
- If $L_x$ is even and $E \in (0, 12)$, consider a single vertical strip $z_{\mathrm{vert}}$ ($n_{(x,y)} = \mathbf{1}_{0 \le x < L_x / 2}$). It has no vertical transitions (every column is constant). Each of the $L_y$ forward jumps across $x = L_x / 2 - 1 \to L_x / 2$ has $d_a = 3, d_b = 0$, hence $\Delta H = 12$ and rate $e^{-\beta(12 - E)}$; each of the $L_y$ backward jumps across $x = 0 \to L_x - 1$ has $\Delta H = 12$ and rate $e^{-\beta(12 + E)}$. Thus $z_{\mathrm{vert}}$ is an isolated sink of the cost-$0$ graph of $Q_{\beta, E}$ with minimum exit cost $(12 - E)/4 > 0$. $\square$

*Remark (Universality of rates).* The proof of Theorem 1 uses only the scaling $\Theta(\varepsilon^{c(n, n')})$ of transition rates and rate-$\Theta(1)$ irreducibility within each fiber $F(c)$. Thus the support $\mathcal{T}$ and the exact potential $\Delta V(n) \in \{0, 2, 3, 4\}$ remain unchanged if the Metropolis transverse rate is replaced by any local-detailed-balance rule $g(\beta \Delta H)$ with $\lim_{\beta\to\infty} e^{\beta \max(0, \Delta H)} g(\beta \Delta H) \in (0, \infty)$ (for instance, Glauber/heat-bath rates $(1 + e^{\beta \Delta H})^{-1}$), or if the forward-only horizontal jumps are replaced by symmetric rate-$1$ infinite-temperature horizontal exchanges (the two-temperature / randomly driven lattice gas at $T_\parallel = \infty$). The limiting weights $a_n$ on $\mathcal{T}$ do depend on the choice of prefactors.

### 7.2. Proof of Theorem 2

**Part (1).** Put $m := L / 2 \ge 2$. Each $z \in \mathcal{T}_L$ has some number $k \in \{1, \dots, \lfloor m / 2 \rfloor\}$ of maximal cyclic full runs and $k$ maximal cyclic empty runs. Double-count pairs $(z, y_0)$ where $z \in \mathcal{T}_L$ has $k$ full runs and $y_0 \in \mathbb{Z}/L\mathbb{Z}$ satisfies $z_{(0, y_0 - 1)} = 0, z_{(0, y_0)} = 1$. Each $z$ admits exactly $k$ choices of $y_0$. Conversely, fixing $y_0$ ($L$ choices), reading cyclically from $y_0$ assigns an ordered $k$-tuple of full-run lengths $(a_1, \dots, a_k)$ with $a_j \ge 2$ and $\sum a_j = m$ — equivalently $(a_j - 2)_{j=1}^k \in \mathbb{Z}_{\ge 0}^k$ summing to $m - 2k$, giving $\binom{m - k - 1}{k - 1}$ choices — and an independent $k$-tuple of empty-run lengths with $\binom{m - k - 1}{k - 1}$ choices. Dividing by $k$ and summing over $k$ proves (8).

The standard binomial Fibonacci identity $\sum_{k=1}^{\lfloor m/2 \rfloor} \binom{m - k - 1}{k - 1} = F_{m-1}$ (checked for $m = 2, 3$ and obeying Pascal's recurrence) together with $L / k \ge L / \lfloor m/2 \rfloor$ and Cauchy–Schwarz yields

$$
|\mathcal{T}_L| \ge \frac{L}{\lfloor m/2 \rfloor} \sum_{k=1}^{\lfloor m/2 \rfloor} \binom{m - k - 1}{k - 1}^2 \ge \frac{L}{\lfloor m/2 \rfloor^2} F_{m-1}^2 \ge \frac{16}{L} F_{L/2 - 1}^2.
$$

For the asymptotic (9), write $t_k := \frac{2m}{k} \binom{m - k - 1}{k - 1}^2 = \frac{2mk}{(m - k)^2} \binom{m - k}{k}^2$. If $m$ is even, the final term $k = m/2$ equals $4 = o(m^{-1/2} \phi^{2m})$. For $1 \le k \le \lfloor (m - 1)/2 \rfloor$, set $x := k / m \in (0, 1/2)$ and define

$$
h(x) := 2\bigl((1 - x)\ln(1 - x) - x \ln x - (1 - 2x)\ln(1 - 2x)\bigr), \qquad x \in (0, 1/2). \tag{26}
$$

Then $h'(x) = 2 \ln \frac{(1 - 2x)^2}{x(1 - x)}$ and $h''(x) = 2\bigl(\frac{1}{1 - x} - \frac{1}{x} - \frac{4}{1 - 2x}\bigr) = -2\bigl(\frac{1 - 2x}{x(1 - x)} + \frac{4}{1 - 2x}\bigr) \le -4\sqrt{\frac{4}{x(1 - x)}} < -16$ on all of $(0, 1/2)$ (by AM–GM, since $x(1 - x) < 1/4$). The unique zero of $h'$ in $(0, 1/2)$ solves $5 x^2 - 5 x + 1 = 0$, giving $x_* := \frac{5 - \sqrt{5}}{10}$, with $1 - x_* = \frac{\phi}{\sqrt{5}}$, $1 - 2 x_* = \frac{1}{\sqrt{5}}$, $(1 - x_*)/(1 - 2 x_*) = \phi$, and $(1 - x_*)(1 - 2 x_*) = \phi / 5$. Substituting $x_*(1 - x_*) = (1 - 2 x_*)^2$ yields $h(x_*) = 2 \ln \frac{1 - x_*}{1 - 2 x_*} = 2 \ln \phi$, and direct arithmetic in $\mathbb{Q}(\sqrt{5})$ gives $h''(x_*) = -10\sqrt{5}$. Since $h'' < -16$ everywhere, $h(x) \le 2 \ln \phi - 8(x - x_*)^2$ for all $x \in (0, 1/2)$.

Using Stirling's bounds $\sqrt{2\pi n} (n/e)^n \le n! \le e^{1/(12n)} \sqrt{2\pi n} (n/e)^n$ for all $n \ge 1$, we have

$$
t_k = \frac{e^{\eta_{m,k}}}{\pi m (1 - x)(1 - 2x)}\, e^{m h(x)}, \qquad |\eta_{m,k}| \le \frac{1}{6(m - k)} + \frac{1}{6k} + \frac{1}{6(m - 2k)}.
$$

Set $I_m := \{k \in \{1, \dots, \lfloor (m - 1)/2 \rfloor\} : |k/m - x_*| \le m^{-2/5}\}$. For $k \notin I_m$, we have $m - k \ge m/2$, $m - 2k \ge 1$, $e^{\eta_{m,k}} / \pi \le 1$, and $h(x) \le 2 \ln \phi - 8 m^{-4/5}$, so $\sum_{k \notin I_m} t_k \le m \cdot 2 e^{-8 m^{1/5}} \phi^{2m} = o(m^{-1/2} \phi^{2m})$. For $k \in I_m$ (with $m$ large enough that $I_m / m$ stays in a compact subinterval of $(0, 1/2)$), we have $\eta_{m,k} = O(m^{-1})$ and $m h(x) = 2m \ln \phi - 5\sqrt{5}\, m(x - x_*)^2 + O(m^{-1/5})$ uniformly in $k \in I_m$. Writing $u_k := (k - m x_*)/\sqrt{m}$ (mesh $m^{-1/2}$ covering $[-m^{1/10}, m^{1/10}]$), since $u \mapsto e^{-5\sqrt{5} u^2}$ is bounded by $1$ and monotone on $(-\infty, 0]$ and $[0, \infty)$, the Riemann sum differs from $\int_{-m^{1/10}}^{m^{1/10}} e^{-5\sqrt{5} u^2}\,du$ by at most $2 m^{-1/2}$. Thus

$$
|\mathcal{T}_L| = \bigl(1 + o(1)\bigr) \frac{\phi^{2m}}{\pi m (1 - x_*)(1 - 2 x_*)} \cdot \sqrt{m} \sqrt{\frac{\pi}{5\sqrt{5}}}.
$$

Substituting $m = L / 2$, $\phi^{2m} = \phi^L$, and $(1 - x_*)(1 - 2 x_*) = \phi / 5$ yields the prefactor $\frac{\sqrt{2}}{\pi (\phi / 5)} \sqrt{\frac{\pi}{5\sqrt{5}}} = \frac{\sqrt{2\sqrt{5}/\pi}}{\phi}$, proving (9).

**Part (2).** For $n \in \Omega_L$, let $B_\parallel(n)$ and $B_\perp(n)$ be the numbers of horizontal and vertical edges with $n_i \ne n_j$. Counting incidences on occupied sites gives $2 \sum_{\langle i, j \rangle} n_i n_j + B_\parallel + B_\perp = 4(L^2 / 2) = 2 L^2$, so $H_L(n) = -4 L^2 + 2(B_\parallel + B_\perp)$. Every row (resp. column) that is neither full nor empty contributes at least $2$ to $B_\parallel$ (resp. $B_\perp$). If all rows are constant, then $B_\parallel = 0$, $L/2$ rows are full, and if there are $k \ge 1$ maximal full runs then $B_\perp = 2 k L$, giving $H_L(n) = -4 L^2 + 4 k L \ge -4 L^2 + 4 L$ with equality iff $k = 1$ ($L$ single horizontal strips). Symmetrically, if all columns are constant, $H_L(n) \ge -4 L^2 + 4 L$ with equality iff $n$ is one of the $L$ single vertical strips. Otherwise, some row is non-constant ($B_\parallel \ge 2$) and some column is non-constant ($B_\perp \ge 2$):
- if neither a full nor an empty row exists, all $L$ rows are non-constant, so $B_\parallel + B_\perp \ge 2 L + 2 > 2 L$;
- if both a full and an empty row exist, all $L$ columns are non-constant, so $B_\parallel + B_\perp \ge 2 + 2 L > 2 L$;
- if there are $r \ge 1$ full rows and no empty rows (the empty-row/no-full-row case is dual), let $m$ be the number of columns containing at least one $0$; every such column intersects a full row and is hence non-constant, while all $L - r$ non-full rows are non-constant, and all $L^2 / 2$ zeros lie inside the $(L - r) \times m$ subgrid. Thus $m(L - r) \ge L^2 / 2$, so by AM–GM, $B_\parallel + B_\perp \ge 2(L - r) + 2 m \ge 4 \sqrt{m(L - r)} \ge 2\sqrt{2} L > 2 L$.

Hence $H_{\min}(L) = -4 L^2 + 4 L$ is attained solely on the $2L$ single strips. For $z \in \mathcal{T}_L$ with $k$ full runs, the maximum value of $k$ is $\lfloor L/4 \rfloor$ (achieved by $k$ runs of length $2$ separated by $k$ runs of length $2$, plus lengthening one pair by $1$ when $L \equiv 2 \pmod 4$), giving excess $4(k - 1)L$ up to $4(\lfloor L/4 \rfloor - 1)L$. For even $L \ge 8$, $\lfloor L/4 \rfloor \ge 2$ and $\mathrm{supp}(\mu_{\infty, L}) = \mathcal{T}_L$ by Theorem 1(1), so $\mathbb{E}_{\mu_{\infty, L}}[H_L] > H_{\min}(L)$. By contrast, the zero-drive canonical Gibbs measure $\mu_{\beta, L}^{\mathrm{eq}}(n) \propto e^{-\beta H_L(n)}$ converges as $\beta \to \infty$ to the uniform measure $\mu_{\infty, L}^{\mathrm{eq}}$ on the $2L$ ground states; since $\varphi_L(n) = 0$ on every single vertical strip (each row has $\sum_x s_{(x,y)} = 0$) and $|\varphi_L(n)| = \frac{2L}{\sin(\pi/L)}$ on every single horizontal strip (verified in Part (3) below), one obtains $m^{\mathrm{eq}}(\infty; L) = \frac{1}{2} \cdot \frac{2}{L \sin(\pi/L)} = \frac{1}{L \sin(\pi/L)} \to 1/\pi$.

**Part (3).** For any $n \in \Omega_L$, choose $\theta \in \mathbb{R}$ with $\varphi_L(n) = |\varphi_L(n)| e^{i\theta}$. Put $m := L / 2$. Since $\cos(\frac{2\pi(y + m)}{L} - \theta) = -\cos(\frac{2\pi y}{L} - \theta)$, the $L$ angles $\frac{2\pi y}{L} - \theta \pmod{2\pi}$ split into $m$ antipodal pairs, and the $m$ points lying in $[-\frac{\pi}{2}, \frac{\pi}{2})$ are of the form $-\frac{\pi}{2} + \gamma + \frac{2\pi j}{L}$ ($j = 0, \dots, m - 1$) for a unique $\gamma \in [0, \frac{2\pi}{L})$. Therefore

$$
|\varphi_L(n)| = \sum_{(x,y) \in \Lambda_L} s_{(x,y)} \cos\Bigl(\frac{2\pi y}{L} - \theta\Bigr) \le L \sum_{y=0}^{L-1} \Bigl|\cos\Bigl(\frac{2\pi y}{L} - \theta\Bigr)\Bigr| = 2 L \sum_{j=0}^{m-1} \sin\Bigl(\gamma + \frac{2\pi j}{L}\Bigr) = 2 L\, \mathrm{Im}\frac{2 e^{i\gamma}}{1 - e^{2\pi i / L}} = \frac{2 L \cos(\gamma - \pi/L)}{\sin(\pi/L)} \le \frac{2 L}{\sin(\pi/L)}. \tag{27}
$$

Equality in the last step holds iff $\gamma = \pi / L$, in which case all $m$ angles in $[-\frac{\pi}{2}, \frac{\pi}{2})$ lie strictly in $(-\frac{\pi}{2}, \frac{\pi}{2})$, so all $L$ cosines are strictly nonzero, positive on one contiguous arc of $m = L/2$ rows and negative on the complement. Equality in the first step then holds iff $s_{(x,y)} = +1$ on that contiguous $L/2$-row arc and $-1$ on its complement, i.e., iff $n$ is a single horizontal strip. For $L \in \{4, 6\}$, $\mathcal{T}_L$ consists of the $L$ single horizontal strips, which are a single orbit under $y$-translation; by Lemma 2.1(2) and Theorem 1(1), $\mu_{\infty, L}$ assigns mass $1/L$ to each, giving $m(\infty; L) = \frac{2}{L \sin(\pi/L)}$ ($1/\sqrt{2}$ for $L = 4$, $2/3$ for $L = 6$). For even $L \ge 8$, Theorem 1(1) gives $\mu_{\infty, L}(z) > 0$ for every $z \in \mathcal{T}_L$, which contains both a single horizontal strip (giving $|\varphi_L| > 0$, hence $m(\infty; L) > 0$) and a multi-strip configuration (giving $|\varphi_L| < \frac{2L}{\sin(\pi/L)}$, hence $m(\infty; L) < \frac{2}{L\sin(\pi/L)}$).

**Part (4).** By Theorem 1(2), at $L = 4$ the tier $\Delta V = 2$ is empty, while $\Delta V = 3$ is the disjoint union $(B_1 \setminus \mathcal{T}_4) \sqcup \{\mathrm{alt}_0, \mathrm{alt}_1\}$ (where $\mathrm{alt}_0, \mathrm{alt}_1$ have row-constant patterns $0101, 1010$, $|B_1 \setminus \mathcal{T}_4| = 4 \cdot 4 \cdot 16 = 256$, and the remaining $12{,}608$ states have $\Delta V = 4$). Hence $1 - \mu_{\beta, 4}(\mathcal{T}_4) = \Theta(e^{-12\beta})$. Write the stationarity equation $\mu_{\beta, 4} Q_\beta = 0$ at each $u \in B_1 \setminus \mathcal{T}_4$: by $y$-translation invariance $\mu_{\beta, 4}(z) = \frac{1}{4} + O(\varepsilon^3)$ for each $z \in \mathcal{T}_4$; every edge from $\mathrm{alt}_i$ to $B_1$ has cost $\ge 1$ (so contributes $O(\varepsilon^4)$); every $v \notin B_1 \cup \{\mathrm{alt}_0, \mathrm{alt}_1\}$ has $\mu_{\beta, 4}(v) = O(\varepsilon^4)$; and $B_1 \setminus \mathcal{T}_4$ is closed under cost-$0$ out-edges except into $\mathcal{T}_4$. Dividing by $\varepsilon^3$ and letting $\beta \to \infty$, the limiting vector $\nu(u) := \lim_{\beta\to\infty} \varepsilon^{-3} \mu_{\beta, 4}(u)$ ($u \in B_1 \setminus \mathcal{T}_4$) is the unique solution of

$$
\nu(u) \sum_{v \in B_1 : c(u, v) = 0} 1 - \sum_{w \in B_1 \setminus \mathcal{T}_4 : c(w, u) = 0} \nu(w) = \frac{1}{4} \sum_{z \in \mathcal{T}_4 : c(z, u) = 3} 1 \qquad (u \in B_1 \setminus \mathcal{T}_4), \tag{28}
$$

uniquely solvable because every $u \in B_1 \setminus \mathcal{T}_4$ has a cost-$0$ path to $\mathcal{T}_4$ (so the sub-generator matrix is strictly invertible). By Lemma 2.1(2), $\nu$ is invariant under the $64$-element symmetry group $(\mathbb{Z}/4\mathbb{Z})^2 \rtimes (\{\mathrm{id}, y \mapsto -y\} \times \{\mathrm{id}, \mathcal{J}\})$, which partitions the $256$ states of $B_1 \setminus \mathcal{T}_4$ into $8$ orbits of size $32$ indexed by whether the $\mathtt{1}$-row and $\mathtt{H}$-row are adjacent ($A_\delta$) or separated ($S_\delta$) and by the relative horizontal offset $\delta := (x_h - x_p) \bmod 4 \in \{0, 1, 2, 3\}$ between the unique hole $x_h$ and unique particle $x_p$. Note that advancing the particle ($x_p \mapsto x_p + 1$) and advancing the particle into the hole ($x_h \mapsto x_h - 1$) both send $\delta \mapsto \delta - 1 \pmod 4$, giving horizontal rate $2$ for $\delta \to \delta - 1$. For each $A_\delta$, two cost-$0$ vertical moves separate the defect pair to $S_\delta$; additionally $A_0$ ($x_p = x_h$) annihilates into $\mathcal{T}_4$ at rate $1$ and receives total cost-$3$ flux $4 \cdot \frac{1}{4} \cdot 8 = 8$ from $\mathcal{T}_4$. For $S_\delta$ with $\delta \in \{1, 2, 3\}$, two cost-$0$ vertical moves return to $A_\delta$; for $S_0$ ($x_p = x_h$, so the particle and hole lie in the same column across the boundary), both vertical jumps have $d_a - d_b = 1$ (cost $1$), leaving only horizontal rate $2$ to $S_3$. Letting $A_\delta, S_\delta$ denote the total $\nu$-mass of each $32$-state orbit, (28) reduces to

$$
\begin{aligned}
5 A_0 - 2 A_1 &= 8, & 4 A_1 - 2 A_2 - 2 S_1 &= 0, & 4 A_2 - 2 A_3 - 2 S_2 &= 0, & 4 A_3 - 2 A_0 - 2 S_3 &= 0,\\
2 S_0 - 2 A_0 - 2 S_1 &= 0, & 4 S_1 - 2 A_1 - 2 S_2 &= 0, & 4 S_2 - 2 A_2 - 2 S_3 &= 0, & 4 S_3 - 2 A_3 - 2 S_0 &= 0.
\end{aligned} \tag{29}
$$

The unique rational solution (checked directly by substitution and in `verify.py` on all $256$ microscopic equations) is

$$
(A_0, A_1, A_2, A_3) = \Bigl(8,\, 16,\, \frac{200}{13},\, \frac{176}{13}\Bigr), \qquad
(S_0, S_1, S_2, S_3) = \Bigl(\frac{320}{13},\, \frac{216}{13},\, \frac{224}{13},\, \frac{248}{13}\Bigr),
$$

giving $\sum_\delta A_\delta = \frac{688}{13}$, $\sum_\delta S_\delta = \frac{1008}{13}$, and $\sum_\delta (A_\delta + S_\delta) = \frac{1696}{13}$, proving (11).

For every even $L \ge 6$, each single horizontal strip $z \in \mathcal{T}_L$ has $|\mathcal{S}_0^{\mathrm{adj}}(z)| = 2$ by Lemma 6.1(2), so the tier $\Delta V = 2$ is nonempty and Theorem 1(2) yields $1 - \mu_{\beta, L}(\mathcal{T}_L) = \Theta_L(e^{-8\beta})$. Finally, for every even $L \ge 4$, a single vertical strip $z_{\mathrm{vert}}$ has row counts $\pi(z_{\mathrm{vert}}) = (L/2, \dots, L/2) \in \mathcal{G}_{\mathrm{int}} \subset \mathcal{G}_{\mathrm{seed}}$, so $z_{\mathrm{vert}} \in \pi^{-1}(\mathcal{G}_{\mathrm{seed}})$ lies outside all blocks of $\mathcal{B}$ in (24) (since every block in $\mathcal{B}$ is cost-$0$ closed and disjoint from $\pi^{-1}(\mathcal{G}_{\mathrm{seed}})$); hence $\Delta V(z_{\mathrm{vert}}) = 4$ and $\mu_{\beta, L}(z_{\mathrm{vert}}) = \Theta_L(e^{-16\beta})$. $\square$

---

## 8. Explicit Finite-Volume Bound: Proof of Theorem 3 and Corollaries

Throughout this section fix $L_x \ge L_y \ge 4$ with $L_y$ even, $\Delta = 2 L_x L_y \ge 32$, $\varepsilon = e^{-4\beta} \in (0, 1)$, and abbreviate $q = q_\beta$, $\lambda = \lambda_\beta$, $\mu = \mu_{\beta, L_x, L_y}$. For any $Z \subset \Omega$, write $q(u, Z) := \sum_{v \in Z} q(u, v)$, $\tau_Z := \inf\{t \ge 0 : X_t \in Z\}$, and $\sigma_Z := \tau_{Z^c} = \inf\{t \ge 0 : X_t \notin Z\}$. Recall $\lambda(u) \le \Delta$ for all $u \in \Omega$, and by irreducibility on finite $\Omega$, $\mathbb{E}_x[\tau_Z] < \infty$ for every nonempty $Z$ and every $x \in \Omega$.

### 8.1. Elementary hitting-time lemmas

**Lemma 8.1 (Stationary hitting-time identity).** *For any $\emptyset \ne A \subsetneq \Omega$,*

$$
\mu(A^c) = \sum_{x \in A} \mu(x) \sum_{y \in A^c} q(x, y)\, \mathbb{E}_y[\tau_A]. \tag{30}
$$

*Proof.* Set $h(y) := \mathbb{E}_y[\tau_A] \in [0, \infty)$, so $h = 0$ on $A$. For every $y \in A^c$, first-step analysis at the first jump time gives $h(y) = \lambda(y)^{-1} + \sum_{w \ne y} \frac{q(y, w)}{\lambda(y)} h(w)$, i.e., $(Q_\beta h)(y) = -1$. Since $\mu Q_\beta = 0$, $0 = \sum_{w \in \Omega} \mu(w) (Q_\beta h)(w) = \sum_{x \in A} \mu(x) \sum_{y \in A^c} q(x, y) h(y) - \mu(A^c)$. $\square$

**Lemma 8.2 (Cost-$0$ path bounds).** *Let $\emptyset \ne D \subsetneq \Omega$ and $x \in \Omega \setminus D$. Suppose there is a directed path $x = x_0 \to x_1 \to \dots \to x_m \in D$ in $G_0$ of length $1 \le m \le d$ with $x_0, \dots, x_{m-1} \in \Omega \setminus D$. Then*

$$
\mathbb{P}_x(X_{\tau_D} = x_m) \ge \Delta^{-d}, \qquad \mathbb{P}_x(\tau_D \le 2 d,\, X_{\tau_D} = x_m) \ge \tfrac{1}{2} \Delta^{-d}. \tag{31}
$$

*Moreover, if every $x \in \Omega \setminus D$ admits such a path of length at most $d$ (with $d \ge 1$), then $\sup_{x \in \Omega} \mathbb{E}_x[\tau_D] \le 4 d \Delta^d$.*

*Proof.* On the event $E$ that the first $m$ jumps of $(X_t)$ follow $x_0 \to x_1 \to \dots \to x_m$, we have $X_{\tau_D} = x_m$ and $\tau_D = \sum_{k=0}^{m-1} \xi_k$, where, conditionally on $E$, the holding times $\xi_k \sim \mathrm{Exp}(\lambda(x_k))$ are mutually independent. At each step, $q(x_k, x_{k+1}) = 1$ and $1 \le \lambda(x_k) \le \Delta$, so $\mathbb{P}_x(E) = \prod_{k=0}^{m-1} \lambda(x_k)^{-1} \ge \Delta^{-m} \ge \Delta^{-d}$, giving the first bound. Since $\mathbb{E}_x[\sum_{k=0}^{m-1} \xi_k \mid E] = \sum_{k=0}^{m-1} \lambda(x_k)^{-1} \le m \le d$, Markov's inequality gives $\mathbb{P}_x(\sum_{k=0}^{m-1} \xi_k \le 2 d \mid E) \ge \frac{1}{2}$, yielding the second bound. If every $x \in \Omega \setminus D$ has such a path, then $\sup_{x \in \Omega \setminus D} \mathbb{P}_x(\tau_D > 2 d) \le 1 - \frac{1}{2} \Delta^{-d}$; iterating the Markov property on $[2 k d, 2(k + 1) d]$ gives $\mathbb{P}_x(\tau_D > 2 k d) \le (1 - \frac{1}{2}\Delta^{-d})^k$, hence $\mathbb{E}_x[\tau_D] \le 2 d \sum_{k=0}^\infty \mathbb{P}_x(\tau_D > 2 k d) \le 4 d \Delta^d$. $\square$

*(Note also the standard one-line Bellman bound: if for every $x \in W \subsetneq \Omega$ there is a stopping time $\rho$ with $\mathbb{E}_x[\rho] \le M$ and $\mathbb{P}_x(\sigma_W \le \rho) \ge p > 0$, then setting $f(x) := \mathbb{E}_x[\sigma_W \wedge \infty] < \infty$ on $W$ and $0$ on $W^c$, the strong Markov property at $\sigma_W \wedge \rho$ yields $f(x) \le \mathbb{E}_x[\rho] + \mathbb{P}_x(\sigma_W > \rho) \max_W f \le M + (1 - p) \max_W f$, so $\max_{x \in W} \mathbb{E}_x[\sigma_W] \le M / p$.)*

**Lemma 8.3 (Sink-SCC exit bounds).** *Let $C \in \mathcal{S}_0$ with minimum exit cost $m = m_C \ge 1$ (so $q(u, C^c) \le \Delta \varepsilon^m$ for all $u \in C$). Let $Y \subset C^c$ and $d_C \in \mathbb{Z}_{\ge 0}$ be such that every $x \in C$ reaches some $u_x \in C$ in $G_0$ (inside $C$) in at most $d_C$ transitions with $q(u_x, Y) \ge \varepsilon^m$. Then for every $x \in C$:*
1. *If $d_C = 0$ (i.e., $q(u, Y) \ge \varepsilon^m$ for all $u \in C$), then $\mathbb{P}_x(X_{\sigma_C} \in Y) \ge \Delta^{-1}$ and $\mathbb{E}_x[\sigma_C] \le \varepsilon^{-m}$.*
2. *For any $d_C \ge 0$, $\mathbb{P}_x(X_{\sigma_C} \in Y) \ge \bigl(8 (d_C + 1) \Delta^{d_C + 2}\bigr)^{-1}$ and $\mathbb{E}_x[\sigma_C] \le 8 (d_C + 1) \Delta^{d_C + 1} \varepsilon^{-m}$.*

*Proof.* (1) For any $Z \subset C^c$, applying Dynkin's formula to $\mathbf{1}_Z$ stopped at $\sigma_C \wedge t$ and letting $t \to \infty$ (via monotone/dominated convergence) gives $\mathbb{P}_x(X_{\sigma_C} \in Z) = \mathbb{E}_x\bigl[\int_0^{\sigma_C} q(X_s, Z)\,ds\bigr]$. Taking $Z = C^c$ yields $\varepsilon^m \mathbb{E}_x[\sigma_C] \le 1 \le \Delta \varepsilon^m \mathbb{E}_x[\sigma_C]$, so $\Delta^{-1} \varepsilon^{-m} \le \mathbb{E}_x[\sigma_C] \le \varepsilon^{-m}$; taking $Z = Y$ gives $\mathbb{P}_x(X_{\sigma_C} \in Y) \ge \varepsilon^m \mathbb{E}_x[\sigma_C] \ge \Delta^{-1}$.

(2) If $|C| = 1$ or $d_C = 0$, then (1) applies and is strictly stronger. Assume $|C| \ge 2$ and $d_C \ge 1$, and put $T_0 := 2(d_C + 1)$. Since $C$ is strongly connected in $G_0$ with $|C| \ge 2$, every $u \in C$ has at least one cost-$0$ out-edge, so $\lambda(u) \ge 1$. For any $x \in C$, let $\eta := \tau_{\{u_x\} \cup C^c}$. By Lemma 8.2 (or trivially with probability $1$ if $x = u_x$), $\mathbb{P}_x(\eta \le 2 d_C,\, X_\eta = u_x) \ge \frac{1}{2} \Delta^{-d_C}$. Starting from $u_x$, the next jump goes to $Y$ with probability $q(u_x, Y) / \lambda(u_x) \ge \Delta^{-1} \varepsilon^m$, and its holding time is at most $2$ with probability $1 - e^{-2\lambda(u_x)} \ge 1 - e^{-2} > \frac{1}{2}$. By the strong Markov property at $\eta$,

$$
\mathbb{P}_x(\sigma_C \le T_0,\, X_{\sigma_C} \in Y) \ge \tfrac{1}{4} \Delta^{-(d_C + 1)} \varepsilon^m =: p_Y.
$$

In particular, $\mathbb{P}_x(\sigma_C \le T_0) \ge p_Y$, so the Bellman bound with $\rho = T_0$ gives $\mathbb{E}_x[\sigma_C] \le T_0 / p_Y = 8(d_C + 1) \Delta^{d_C + 1} \varepsilon^{-m}$, and $\mathbb{P}_x(\sigma_C > j T_0) \le (1 - p_Y)^j$ ensures $\Sigma_x := \sum_{j=0}^\infty \mathbb{P}_x(\sigma_C > j T_0) \in [1, \infty)$. On the other hand, Dynkin's formula applied to $\mathbf{1}_{C^c}$ stopped at $\sigma_C \wedge T_0$ gives $\sup_{u \in C} \mathbb{P}_u(\sigma_C \le T_0) \le T_0 \Delta \varepsilon^m$. Summing over epochs $[j T_0, (j + 1) T_0]$ by the Markov property yields

$$
\mathbb{P}_x(X_{\sigma_C} \in Y) \ge p_Y \Sigma_x, \qquad 1 = \mathbb{P}_x(\sigma_C < \infty) \le (T_0 \Delta \varepsilon^m) \Sigma_x.
$$

Dividing cancels $\Sigma_x$ and $\varepsilon^m$, giving $\mathbb{P}_x(X_{\sigma_C} \in Y) \ge \frac{p_Y}{T_0 \Delta \varepsilon^m} = \bigl(8(d_C + 1)\Delta^{d_C + 2}\bigr)^{-1}$. $\square$

**Lemma 8.4 (Exit from a level-1 trap $\widehat{K}_j$).** *Assume $L_x \ge L_y \ge 6$ with $L_y$ even, put $\ell_U := 9 L_x^2 L_y$ and $M_U := 4 \ell_U \Delta^{\ell_U}$, and let $W := \widehat{K}_j$ ($S := S_{K_j}$, $U := W \setminus S$). Then for every $x \in S$,*

$$
\mathbb{E}_x[\sigma_W] \le (1 + \Delta M_U) \varepsilon^{-2}, \qquad \mathbb{P}_x(X_{\sigma_W} \in \mathcal{G}_2) \ge \frac{1}{\Delta(1 + \Delta M_U)}. \tag{32}
$$

*Proof.* Set $g(w) := \mathbb{E}_w[\sigma_U]$ (so $g = 0$ on $U^c = S \cup W^c$ and $(Q_\beta g)(u) = -1$ for $u \in U$). By Lemma 6.3(2), every $u \in U$ reaches $S \subset U^c$ in $G_0$ in at most $\ell_U$ transitions, so Lemma 8.2 gives $0 \le g(u) \le M_U$ for all $u \in U$. For every $v \in S$, since $m_C = 1$ for $C \in K_j$, $q(v, U) \le \Delta \varepsilon$, hence $(Q_\beta g)(v) = \sum_{u \in U} q(v, u) g(u) \le \Delta M_U \varepsilon$. Fix $x \in S$ (so $g(x) = 0$) and put $A_S := \mathbb{E}_x[\int_0^{\sigma_W} \mathbf{1}_S(X_s)\,ds]$ and $A_U := \mathbb{E}_x[\int_0^{\sigma_W} \mathbf{1}_U(X_s)\,ds]$. Applying Dynkin's formula to $g$ stopped at $\sigma_W$ (noting $X_{\sigma_W} \in W^c \implies g(X_{\sigma_W}) = 0$) gives $0 = \mathbb{E}_x[\int_0^{\sigma_W} (Q_\beta g)(X_s)\,ds] \le \Delta M_U \varepsilon A_S - A_U$, so $A_U \le \Delta M_U \varepsilon A_S$. By Lemmas 6.2(3) and 6.3(2), $\mathcal{G}_2 \subset W^c$, $\varepsilon^2 \le q(v, \mathcal{G}_2) \le q(v, W^c) \le \Delta \varepsilon^2$ on $S$, and $q(u, W^c) \le \Delta \varepsilon$ on $U$. Applying Dynkin's formula to $\mathbf{1}_{W^c}$ and $\mathbf{1}_{\mathcal{G}_2}$ at $\sigma_W$ gives

$$
\varepsilon^2 A_S \le 1 = \mathbb{E}_x\Bigl[\int_0^{\sigma_W} q(X_s, W^c)\,ds\Bigr] \le \Delta \varepsilon^2 A_S + \Delta \varepsilon A_U \le \Delta(1 + \Delta M_U)\varepsilon^2 A_S,
$$

and $\mathbb{P}_x(X_{\sigma_W} \in \mathcal{G}_2) \ge \varepsilon^2 A_S$. Thus $\mathbb{E}_x[\sigma_W] = A_S + A_U \le (1 + \Delta M_U \varepsilon) A_S \le (1 + \Delta M_U)\varepsilon^{-2}$ and $\mathbb{P}_x(X_{\sigma_W} \in \mathcal{G}_2) \ge (\Delta(1 + \Delta M_U))^{-1}$. $\square$

**Lemma 8.5 (Return from $W_z := B_1^{\mathrm{adj}}(z) \setminus \{z\}$).** *Fix $z \in \mathcal{T}$ and $W_z := B_1^{\mathrm{adj}}(z) \setminus \{z\}$.*
1. *If $L_y = 4$, put $\ell_1 := 27 L_x^2$ and $M_1 := 4 \ell_1 \Delta^{\ell_1}$. For every $x \in W_z$, $\mathbb{E}_x[\sigma_{W_z}] \le M_1$ and $\mathbb{P}_x(X_{\sigma_{W_z}} \in B_1^{\mathrm{adj}}(z)^c) \le \Delta M_1 \varepsilon$.*
2. *If $L_y \ge 6$ even, recall $\ell_U = 9 L_x^2 L_y$, $M_U = 4 \ell_U \Delta^{\ell_U}$, and put $K_W := 5 M_U \Delta^{3 \ell_U + 2}$. For every $x \in W_z$,*
   $$
   \mathbb{E}_x[\sigma_{W_z}] \le K_W \varepsilon^{-1}, \qquad \mathbb{P}_x\bigl(X_{\sigma_{W_z}} \in B_1^{\mathrm{adj}}(z)^c\bigr) \le 3 \Delta^2 M_U K_W \varepsilon. \tag{33}
   $$
   *Moreover, for every $v \in S_z$ there is a stopping time $\tau_* \le \sigma_{W_z}$ with $\mathbb{E}_v[\tau_*] \le 5 M_U \varepsilon^{-1}$ and $\mathbb{P}_v(X_{\sigma_{W_z}} = z,\, \tau_* = \sigma_{W_z}) \ge \Delta^{-3 \ell_U - 2}$.*

*Proof.* (1) At $L_y = 4$, $S_z = \emptyset$, so $W_z = U_z$. By Lemma 6.1(3) and Lemma 8.2, $\mathbb{E}_x[\sigma_{W_z}] \le M_1$. Since $B_1^{\mathrm{adj}}(z)$ is cost-$0$ closed, $q(u, B_1^{\mathrm{adj}}(z)^c) \le \Delta \varepsilon$ on $W_z$, so Dynkin's formula gives $\mathbb{P}_x(X_{\sigma_{W_z}} \in B_1^{\mathrm{adj}}(z)^c) \le \Delta \varepsilon \mathbb{E}_x[\sigma_{W_z}] \le \Delta M_1 \varepsilon$.

(2) Recall $W_z = S_z^{(1)} \sqcup S_z^{(2)} \sqcup U_z$. By Lemma 6.1(3) and Lemma 8.2, $\sup_{u \in U_z} \mathbb{E}_u[\sigma_{U_z}] \le M_U$, and for every $u \in U_z$, the first exit from $U_z$ hits $\{z\}$ (if $u \in Y_C$ for $C \subset S_z^{(1)}$), $S_z^{(1)}$ (if $u \in Y_C$ for $C \subset S_z^{(2)}$), or $\{z\} \cup S_z$ (for general $u \in U_z$) with probability at least $\Delta^{-\ell_U}$. By Lemma 6.1(3) and Lemma 8.3(1) ($d_C = 0$), for every $v \in C \subset S_z^{(1)} \sqcup S_z^{(2)}$, $\mathbb{E}_v[\sigma_C] \le \varepsilon^{-1}$ and $\mathbb{P}_v(X_{\sigma_C} \in Y_C) \ge \Delta^{-1}$.

Starting from any $x \in W_z$, define the five-stage stopping time $\tau_*$ by advancing sequentially (stopping at once if $W_z$ is exited, i.e., capping each stage by $\sigma_{W_z}$): (i) if in $U_z$, run to $\sigma_{U_z}$; (ii) if in $C \subset S_z^{(2)}$, run to $\sigma_C$; (iii) if in $U_z$, run to $\sigma_{U_z}$; (iv) if in $C' \subset S_z^{(1)}$, run to $\sigma_{C'}$; (v) if in $U_z$, run to $\sigma_{U_z}$. By the strong Markov property,

$$
\mathbb{E}_x[\tau_*] \le 3 M_U + 2 \varepsilon^{-1} \le 5 M_U \varepsilon^{-1}
$$

(since $M_U \ge 1$ and $\varepsilon < 1$). In the worst case (when $x \in U_z$ enters $S_z^{(2)}$ in stage (i)), following the prescribed sequence of transitions through stages (i)–(v) exits $W_z$ at $z$ by time $\tau_*$ with probability at least $\Delta^{-\ell_U} \cdot \Delta^{-1} \cdot \Delta^{-\ell_U} \cdot \Delta^{-1} \cdot \Delta^{-\ell_U} = \Delta^{-3 \ell_U - 2}$; all other cases skip at least stage (i) (for instance, $x \in S_z^{(2)}$ runs stages (ii)–(v) with probability at least $\Delta^{-2\ell_U - 2}$) and thus have probability at least $\Delta^{-2\ell_U - 2} \ge \Delta^{-3\ell_U - 2}$. (Note: because $B_1^{\mathrm{adj}}(z) = U_z \sqcup S_z \sqcup \{z\}$ is closed under cost-$0$ out-edges, any cost-$0$ path from $u \in U_z$ remains in $B_1^{\mathrm{adj}}(z)$; truncating the prescribed path at its first visit to $S_z \cup \{z\}$, no strictly earlier vertex lies in $U_z^c$, and for $u \in Y_C$ it arrives in the prescribed target $\{z\}$ or $S_z^{(1)}$ because sink SCCs are cost-$0$ closed and cannot be exited along the path.) Thus $\mathbb{P}_x(\sigma_{W_z} \le \tau_*,\, X_{\sigma_{W_z}} = z) \ge \Delta^{-3 \ell_U - 2}$ for every $x \in W_z$, and the Bellman bound yields $\sup_{x \in W_z} \mathbb{E}_x[\sigma_{W_z}] \le 5 M_U \Delta^{3 \ell_U + 2} \varepsilon^{-1} = K_W \varepsilon^{-1}$.

Finally, set $g(w) := \mathbb{E}_w[\sigma_{U_z}] \le M_U$ ($g = 0$ on $U_z^c$), and put $A_S := \mathbb{E}_x[\int_0^{\sigma_{W_z}} \mathbf{1}_{S_z}(X_s)\,ds] \le K_W \varepsilon^{-1}$ and $A_U := \mathbb{E}_x[\int_0^{\sigma_{W_z}} \mathbf{1}_{U_z}(X_s)\,ds]$. Since $q(v, U_z) \le \Delta \varepsilon$ on $S_z$, Dynkin's formula on $g$ at $\sigma_{W_z}$ gives $-g(x) \le \Delta M_U \varepsilon A_S - A_U$, so

$$
A_U \le M_U + \Delta M_U \varepsilon (K_W \varepsilon^{-1}) = M_U(1 + \Delta K_W).
$$

By Lemma 6.1(1),(3), $q(v, B_1^{\mathrm{adj}}(z)^c) \le \Delta \varepsilon^2$ on $S_z$ and $q(u, B_1^{\mathrm{adj}}(z)^c) \le \Delta \varepsilon$ on $U_z$. Hence

$$
\mathbb{P}_x\bigl(X_{\sigma_{W_z}} \in B_1^{\mathrm{adj}}(z)^c\bigr) \le \Delta \varepsilon^2 A_S + \Delta \varepsilon A_U \le \bigl(\Delta K_W + \Delta M_U + \Delta^2 M_U K_W\bigr) \varepsilon \le 3 \Delta^2 M_U K_W \varepsilon. \quad \square
$$

### 8.2. Proof of Theorem 3

Let $\mathcal{M} := \bigcup_{C \in \mathcal{S}_0} C$ be the union of all $G_0$-sink SCCs. Set $\ell_0 := 117 L_x^3 L_y^2$ and $\ell_G' := 19 L_x^3 L_y^2$. By Lemmas 5.1, 5.3(2), and 3.2(2), every $w \in \Omega$ reaches $\mathcal{M}$ in $G_0$ in at most $\ell_0$ transitions, so Lemma 8.2 gives

$$
\sup_{w \in \Omega} \mathbb{E}_w[\tau_{\mathcal{M}}] \le 4 \ell_0 \Delta^{\ell_0} \le \Delta^{\ell_0 + 4}, \tag{34}
$$

since $4 \ell_0 = 468 L_x^3 L_y^2 \le 1024 L_x^3 L_y^2 \le 16 L_x^4 L_y^4 = \Delta^4$ (using $L_x \ge 4, L_y \ge 4$). Likewise, for every $u \in \mathcal{G}_2$, Lemma 4.2 gives a cost-$0$ path of length at most $\ell_G'$ to some $z_* \in \mathcal{T}$ (and no strictly earlier vertex lies in $\mathcal{M}$, since sinks are cost-$0$ closed), so Lemma 8.2 gives $\mathbb{P}_u(X_{\tau_{\mathcal{M}}} \in \mathcal{T}) \ge \Delta^{-\ell_G'}$.

By Lemma 8.1 with $A = \mathcal{T}$, Lemma 6.1(1) (every exit from $z \in \mathcal{T}$ lands in $W_z$ at cost $3$, with total rate $q(z, W_z) \le \Delta \varepsilon^3$), and the strong Markov property at $\sigma_{W_z} \le \tau_{\mathcal{T}}$ for $y \in W_z$,

$$
\mu(\mathcal{T}^c) \le \Delta \varepsilon^3 \max_{z \in \mathcal{T},\, y \in W_z} \mathbb{E}_y[\tau_{\mathcal{T}}] \le \Delta \varepsilon^3 \max_{z \in \mathcal{T},\, y \in W_z} \Bigl(\mathbb{E}_y[\sigma_{W_z}] + \mathbb{P}_y\bigl(X_{\sigma_{W_z}} \in B_1^{\mathrm{adj}}(z)^c\bigr) \sup_{w \in \Omega} \mathbb{E}_w[\tau_{\mathcal{T}}]\Bigr). \tag{35}
$$

**Case 1: $L_y = 4$.** Here $\mathcal{M} = \mathcal{T} \cup \{\mathrm{alt}_0, \mathrm{alt}_1\}$. From any $w \in \mathcal{T}^c$, define an attempt $\tau_{\mathrm{try}}$ (capped by $\tau_{\mathcal{T}}$): (i) run to $\tau_{\mathcal{M}}$; (ii) if at $\mathrm{alt}_i$, wait until its first jump $\sigma_{\{\mathrm{alt}_i\}}$; (iii) if not in $\mathcal{T}$, run to $\tau_{\mathcal{M}}$. By (34) and Lemma 8.3(1) ($m_{\{\mathrm{alt}_i\}} = 1, d_C = 0$, landing in $\mathcal{G}_2$ with probability $\ge \Delta^{-1}$), $\mathbb{E}_w[\tau_{\mathrm{try}}] \le 8 \ell_0 \Delta^{\ell_0} + \varepsilon^{-1} \le 9 \ell_0 \Delta^{\ell_0} \varepsilon^{-1}$, and $\mathbb{P}_w(\tau_{\mathcal{T}} \le \tau_{\mathrm{try}}) \ge \Delta^{-1} \Delta^{-\ell_G'} = \Delta^{-\ell_G' - 1}$. The Bellman bound gives $\sup_{w \in \Omega} \mathbb{E}_w[\tau_{\mathcal{T}}] \le 9 \ell_0 \Delta^{\ell_0 + \ell_G' + 1} \varepsilon^{-1}$. Note $M_1 = 4 \ell_1 \Delta^{\ell_1} \le \Delta^{\ell_1 + 3}$ (as $4 \ell_1 = 108 L_x^2 \le 512 L_x^3 = \Delta^3$ for $L_y = 4, L_x \ge 4$) and $10 \ell_0 = 1170 L_x^3 L_y^2 \le 32{,}768 L_x^3 L_y^2 \le 32 L_x^5 L_y^5 = \Delta^5$. Substituting into (35) with Lemma 8.5(1) yields

$$
\mu(\mathcal{T}^c) \le \Delta \varepsilon^3 \bigl(M_1 + \Delta M_1 \varepsilon \cdot 9 \ell_0 \Delta^{\ell_0 + \ell_G' + 1} \varepsilon^{-1}\bigr) \le 10 \ell_0 M_1 \Delta^{\ell_0 + \ell_G' + 3} \varepsilon^3 \le \Delta^{\ell_0 + \ell_G' + \ell_1 + 11} \varepsilon^3.
$$

Since $\ell_1 + 11 = 27 L_x^2 + 11 \le 14 \cdot 16 L_x^3 = 14 L_x^3 L_y^2$ (for $L_x \ge 4$), we have $\ell_0 + \ell_G' + \ell_1 + 11 \le 150 L_x^3 L_y^2$, giving $\mu(\mathcal{T}^c) \le \Delta^{150 L_x^3 L_y^2} e^{-12\beta}$.

**Case 2: $L_y \ge 6$ even.** Recall $\ell_U = 9 L_x^2 L_y$, $M_U = 4 \ell_U \Delta^{\ell_U}$, $K_W = 5 M_U \Delta^{3 \ell_U + 2}$, and put $d_1 := 18 L_x^2$. Check the elementary coefficient bounds (using $L_x \ge L_y \ge 6$, $\Delta = 2 L_x L_y \ge 72$):
- $4 \ell_U = 36 L_x^2 L_y \le 8 L_x^3 L_y^3 = \Delta^3$ (as $8 L_x L_y^2 \ge 1728 > 36$), so $M_U \le \Delta^{\ell_U + 3}$.
- $K_W = 5 M_U \Delta^{3 \ell_U + 2} \le \Delta \cdot \Delta^{\ell_U + 3} \cdot \Delta^{3 \ell_U + 2} = \Delta^{4 \ell_U + 6}$, and $3 \Delta^2 M_U K_W \le \Delta^3 \cdot \Delta^{\ell_U + 3} \cdot \Delta^{4 \ell_U + 6} = \Delta^{5 \ell_U + 12}$.
- $8(d_1 + 1) = 144 L_x^2 + 8 \le 8 L_x^3 L_y^3 = \Delta^3$ (as $8 L_x L_y^3 \ge 10{,}368 > 152$).
- $d_1 = 18 L_x^2 = \frac{2}{L_y} \ell_U \le 2 \ell_U$, $2 L_y < \Delta$, and $\ell_U + 5 \le \ell_0 + 4$.

Partition $\mathcal{M} \setminus \mathcal{T}$ into Layer 1 ($\bigcup_{z \in \mathcal{T}} S_z$), Layer 2 ($\bigcup_{C \in \mathcal{S}_0^{(2)}} C \cup \bigcup_{j=1}^q S_{K_j}$), Layer 3 (Type I sinks), and Layer 4 (Type II sinks). From any $w \in \mathcal{T}^c$, define an attempt $\tau_{\mathrm{try}}$ (capped throughout by $\tau_{\mathcal{T}}$) in three phases:
1. *Initial descent:* Run to $\tau_{\mathcal{M}}$. Expected time $\le \Delta^{\ell_0 + 4}$ by (34).
2. *Type II clearance ($L_y$ sub-steps):* Repeat $L_y$ times: if currently in a Type II sink $C$, run to $\sigma_C$ and then to $\tau_{\mathcal{M}}$ (if already outside Type II, do nothing). By Lemma 6.2(2) and Lemma 8.3(2) ($m_C = 1, d_C \le d_1$), each sub-step adds expected time at most $8(d_1 + 1)\Delta^{d_1 + 1}\varepsilon^{-1} + \Delta^{\ell_0 + 4} \le (\Delta^{d_1 + 4} + \Delta^{\ell_0 + 4})\varepsilon^{-2} \le 2 \Delta^{\ell_0 + 4} \varepsilon^{-2}$; across $L_y$ sub-steps, total expected time is at most $2 L_y \Delta^{\ell_0 + 4} \varepsilon^{-2} \le \Delta^{\ell_0 + 5} \varepsilon^{-2}$. Each sub-step starting in a Type II sink $C$ (with $Y_C \subset C^c$ and $C'$ independent of the starting state $x \in C$) jumps to $Y_C$ with probability $\ge (8(d_1 + 1)\Delta^{d_1 + 2})^{-1} \ge \Delta^{-(d_1 + 5)}$; truncating the prescribed cost-$0$ path from $X_{\sigma_C} \in Y_C$ to $C'$ at its first entry into $C'$ (no strictly earlier vertex lies in $\mathcal{M}$, since every sink SCC is cost-$0$ closed), Lemma 8.2 shows that $\tau_{\mathcal{M}}$ lands in $C'$ (outside Type II, or in Type II with $\Psi(C') \le \Psi(C) - 1$) with probability $\ge \Delta^{-\ell_U}$. Since $1 \le \Psi(C) \le L_y$ for every Type II sink $C$ (in fact $2 \le \Psi(C) \le L_y$), at most $L_y$ consecutive sub-steps can remain in Type II along this event, so starting from any Type II sink reaches $\mathcal{T} \cup \text{Layers 1–3}$ by the end of Phase 2 with probability at least $\Delta^{-L_y (d_1 + \ell_U + 5)}$.
3. *Final clearance:* If currently in:
   - Layer 1 ($v \in S_z$): run to $\tau_*$ from Lemma 8.5(2) (expected time $\le 5 M_U \varepsilon^{-1} \le \Delta^{\ell_U + 4}\varepsilon^{-2}$; hits $z \in \mathcal{T}$ with probability $\ge \Delta^{-(3 \ell_U + 2)}$).
   - Layer 2, trap ($v \in S_{K_j}$): run to $\sigma_{\widehat{K}_j}$ then to $\tau_{\mathcal{M}}$ (by Lemma 8.4 and (34), expected time $\le (1 + \Delta M_U)\varepsilon^{-2} + \Delta^{\ell_0 + 4} \le \Delta^{\ell_0 + 5} \varepsilon^{-2}$; hits $\mathcal{G}_2$ then $\mathcal{T}$ with probability $\ge (\Delta(1 + \Delta M_U))^{-1} \Delta^{-\ell_G'} \ge (2 \Delta^2 M_U)^{-1} \Delta^{-\ell_G'} \ge \Delta^{-(\ell_U + \ell_G' + 6)}$).
   - Layer 2, $C \in \mathcal{S}_0^{(2)}$: run to $\sigma_C$ then to $\tau_{\mathcal{M}}$ (by Lemma 8.3(1), expected time $\le \varepsilon^{-2} + \Delta^{\ell_0 + 4} \le \Delta^{\ell_0 + 5}\varepsilon^{-2}$; hits $\mathcal{T}$ with probability $\ge \Delta^{-(\ell_G' + 1)}$).
   - Layer 3, Type I $C$: run to $\sigma_C$ then to $\tau_{\mathcal{M}}$ (by Lemma 8.3(2), expected time $\le \Delta^{d_1 + 4}\varepsilon^{-1} + \Delta^{\ell_0 + 4} \le \Delta^{\ell_0 + 5}\varepsilon^{-2}$; hits $\mathcal{T}$ with probability $\ge \Delta^{-(d_1 + \ell_G' + 5)}$).
   - (If in $\mathcal{T}$ or still in Layer 4, do nothing.)

Summing the three phases, $\mathbb{E}_w[\tau_{\mathrm{try}}] \le (\Delta^{\ell_0 + 4} + 2 \Delta^{\ell_0 + 5})\varepsilon^{-2} \le \Delta^{\ell_0 + 6}\varepsilon^{-2}$. Since $d_1 \le 2 \ell_U$ and $\ell_U \ge 3 \ge 1$, the smallest Phase 3 success probability is bounded below by $\Delta^{-(3 \ell_U + \ell_G' + 6)}$. Multiplying by Phase 2's probability gives $\mathbb{P}_w(\tau_{\mathcal{T}} \le \tau_{\mathrm{try}}) \ge \Delta^{-(L_y(d_1 + \ell_U + 5) + 3 \ell_U + \ell_G' + 6)}$, so the Bellman bound yields

$$
\sup_{w \in \Omega} \mathbb{E}_w[\tau_{\mathcal{T}}] \le \Delta^{E_\tau} \varepsilon^{-2}, \qquad E_\tau := \ell_0 + \ell_G' + L_y(d_1 + \ell_U + 5) + 3 \ell_U + 12. \tag{36}
$$

Inserting Lemma 8.5(2) and (36) into (35) gives (noting $K_W \le 3 \Delta^2 M_U K_W \le \Delta^{5 \ell_U + 12}$, $\varepsilon \cdot \varepsilon^{-2} = \varepsilon^{-1}$, and $\varepsilon^3 \cdot \varepsilon^{-1} = \varepsilon^2 = e^{-8\beta}$):

$$
\mu(\mathcal{T}^c) \le \Delta \varepsilon^3 \bigl(\Delta^{5 \ell_U + 12} \varepsilon^{-1} + \Delta^{5 \ell_U + 12} \varepsilon \cdot \Delta^{E_\tau} \varepsilon^{-2}\bigr) \le \Delta \cdot 2 \Delta^{5 \ell_U + 12 + E_\tau} \varepsilon^2 \le \Delta^{5 \ell_U + 14 + E_\tau} e^{-8\beta}.
$$

Finally, using $L_x \ge L_y \ge 6$: $d_1 + \ell_U + 5 = 18 L_x^2 + 9 L_x^2 L_y + 5 \le 13 L_x^2 L_y$, so $L_y(d_1 + \ell_U + 5) \le 13 L_x^2 L_y^2 \le 3 L_x^3 L_y^2$; $8 \ell_U = 72 L_x^2 L_y \le 2 L_x^3 L_y^2$ (since $L_x L_y \ge 36$); and $26 \le L_x^3 L_y^2$. Hence

$$
5 \ell_U + 14 + E_\tau = \ell_0 + \ell_G' + L_y(d_1 + \ell_U + 5) + 8 \ell_U + 26 \le (117 + 19 + 3 + 2 + 1) L_x^3 L_y^2 = 142 L_x^3 L_y^2 \le 150 L_x^3 L_y^2,
$$

completing the proof of (12). $\square$

### 8.3. Proofs of Corollaries 3.1 and 3.2

*Proof of Corollary 3.1.* Set $L_x = L_y = L \ge 4$ even. Then $\Delta = 2 L^2 \le L^3$ and $c(L) \ge 8$, so (12) gives $\mu_{\beta(L), L}(\mathcal{T}_L^c) \le \exp(450 L^5 \ln L - 8 \beta(L)) \le L^{-6 L^5} \to 0$ whenever $\beta(L) \ge 57 L^5 \ln L$ (as $8 \cdot 57 = 456 = 450 + 6$). On $\mathcal{T}_L$, every configuration has $B_\parallel = 0$, $s_{(0,0)} s_{(x,0)} = 1$ for all $x$, and $\bar{s}_0^2 = 1$; since $0 \le B_\parallel \le L^2$, $|s_{(0,0)} s_{(x,0)} - 1| \le 2$, and $0 \le \bar{s}_0^2 \le 1$, the first three limits in (13) follow immediately (as $L^2 L^{-6 L^5} \to 0$). For the fourth, write $\widehat{s}(k) := \sum_{(x,y)} e^{2\pi i k y / L} s_{(x,y)} = L \sum_{y=0}^{L-1} e^{2\pi i k y / L} \bar{s}_y$. By half filling $\widehat{s}(0) = 0$, and by discrete Parseval, $\sum_{k=1}^{L-1} |\widehat{s}(k)|^2 = L^3 \sum_{y=0}^{L-1} \bar{s}_y^2$, which equals $L^4$ on $\mathcal{T}_L$. Dividing by $L^2$, taking expectation, and averaging over $k \in \{1, \dots, L - 1\}$ yields $\max_{1 \le k \le L-1} \tilde{G}_L(k) \ge \frac{L^2}{L - 1} \mu_{\beta(L), L}(\mathcal{T}_L) \ge \frac{L^2}{L - 1}(1 - L^{-6 L^5})$. $\square$

*Proof of Corollary 3.2.* For $L_y = 4$ and $L_x \ge 4$, $\Delta = 8 L_x \le L_x^3$, so $\Delta^{150 L_x^3 \cdot 16} \le \exp(7200 L_x^3 \ln L_x)$; with $\beta(L_x) \ge 601 L_x^3 \ln L_x$, $12 \cdot 601 - 7200 = 12$, giving $\mu(\mathcal{T}_{L_x, 4}^c) \le L_x^{-12 L_x^3}$. For $L_y = 6$ and $L_x \ge 6$, $\Delta = 12 L_x \le L_x^3$, so $\Delta^{150 L_x^3 \cdot 36} \le \exp(16{,}200 L_x^3 \ln L_x)$; with $\beta(L_x) \ge 2026 L_x^3 \ln L_x$, $8 \cdot 2026 - 16{,}200 = 8$, giving $\mu(\mathcal{T}_{L_x, 6}^c) \le L_x^{-8 L_x^3}$. In both cases $\mathcal{T}_{L_x, L_y}$ consists solely of the $L_y$ single horizontal strips, which are equiprobable by $y$-translation invariance (Lemma 2.1(2)) and each attain $|\varphi_{L_x, L_y}| = \frac{2 L_x}{\sin(\pi / L_y)}$ (namely $2\sqrt{2} L_x$ for $L_y = 4$ and $4 L_x$ for $L_y = 6$). Since $0 \le |\varphi_{L_x, L_y}(n)| \le L_x L_y$ for all $n \in \Omega$, we have $|m - m_{\mathrm{strip}}| \le \mu(\mathcal{T}^c)$ and $|\chi_\perp / L_x - \chi_{\mathrm{strip}} / L_x| \le L_y \mu(\mathcal{T}^c)$, yielding (14). $\square$

---

## 9. Relation to Earlier Work

The driven lattice gas was introduced by Katz, Lebowitz, and Spohn (1984), as reviewed in Schmittmann and Zia [1] and Zia [2]. Our exact Hamiltonian, infinite-drive generator, finite-drive rule $w(\beta(\Delta H + E\ell))$, and transverse order parameters $m, \chi_\perp$ follow Caracciolo, Gambassi, Gubinelli, and Pelissetto [3, Eq. (1), Sec. 2.1–2.2], with the Metropolis rate $w(z) = \min(1, e^{-z})$ specified at [3, Sec. 5.1, Eq. (55)]; they note that the model "has not yet been solved exactly" [3, p. 2], and Zia emphasizes that its stationary distribution is not known analytically [2, pp. 1–5].

Previous rigorous results on the KLS steady state focus either on the modified fast-rate limit (where horizontal jumps are infinitely faster than transverse jumps, described in [2, p. 5] and [3, footnote 2]) or on small-$\beta$ / few-particle regimes: Lefevere and Tasaki [4] construct a controlled joint high-temperature, small-drive expansion for the steady-state effective potential, and Tasaki [5] computes the exact two-particle stationary state for general local-detailed-balance transition rates, demonstrating that generic $1/r^d$ long-range correlations depend sensitively on the choice of rate function.

To our knowledge, the zero-temperature ($\beta \to \infty$) Markov-chain-tree / Freidlin–Wentzell classification of the stationary measure for the *exact* finite-rate 2D KLS chain at half filling (Theorems 1–3) has not previously been established. In contrast to Tasaki's [5] rate sensitivity at two particles and finite $\beta$, Theorem 1 shows that the zero-temperature support $\mathcal{T}_{L_x, L_y}$, the four-tier potential $\Delta V \in \{0, 2, 3, 4\}$, and (for Metropolis rates) the *entire* limiting measure $\mu_\infty$ across all $E > 12$ are exact and universal, while the breakdown of Boltzmann energetics is already maximal at $T = 0$: exponentially many thick multi-strip configurations with extensive energy excess $L^2 - O(L)$ survive with strictly positive probability in $\mu_{\infty, L}$. By contrast, the fixed-$\beta$, $L \to \infty$ phase-separation problem of PC-90716 (and the value of $\lim_{L\to\infty} m(\infty; L)$) remains completely open.

---

## References

All logical steps in Sections 1–8 are self-contained and do not invoke external theorems. The following references (all opened and verified in their arXiv versions) provide context and the exact model specification:

1. B. Schmittmann and R. K. P. Zia, "Driven Diffusive Systems: An Introduction and Recent Developments," arXiv:cond-mat/9803392v1 (1998) [published in *Phys. Rep.* 301, 45–64 (1998)].
2. R. K. P. Zia, "Twenty five years after KLS: A celebration of non-equilibrium statistical mechanics," arXiv:0911.5421v1 (2009) [published in *J. Stat. Phys.* 138, 20–28 (2010)].
3. S. Caracciolo, A. Gambassi, M. Gubinelli, and A. Pelissetto, "Finite-Size Scaling in the Driven Lattice Gas," arXiv:cond-mat/0312175v1 (2003) [published in *J. Stat. Phys.* 115, 281–322 (2004)].
4. R. Lefevere and H. Tasaki, "High-temperature expansion for steady nonequilibrium states in driven lattice gases," arXiv:cond-mat/0407552v1 (2004) [published in *Phys. Rev. Lett.* 94, 200601 (2005)].
5. H. Tasaki, "A remark on the choice of stochastic transition rates in driven nonequilibrium systems," arXiv:cond-mat/0407262v3 (2004; unrefereed preprint).
