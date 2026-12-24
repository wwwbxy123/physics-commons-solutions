# Rigorous Proof of the Universal Thermal Casimir Force Between Two Classical Coulomb Fluid Slabs

## 1. Model, notation, and main results

We consider the three-dimensional charge-symmetric restricted primitive model (RPM) in two parallel slabs separated by a vacuum gap, without dielectric boundaries or image charges. Fix parameters $\beta > 0$ (inverse temperature, with elementary charge absorbed into $\beta$), $\sigma > 0$ (hard-core diameter), $\rho > 0$ (number density), slab thicknesses $a, b > 0$, and separation $d > \sigma$. For lateral box size $L > 0$, set
$$
\Lambda_A = [-a, 0] \times [-L/2, L/2]^2, \qquad \Lambda_B = [d, d + b] \times [-L/2, L/2]^2.
\tag{1}
$$
Slab $A$ contains $N_A = \lfloor \rho a L^2 / 2 \rfloor$ particles of charge $+1$ and $N_A$ particles of charge $-1$; slab $B$ contains $N_B = \lfloor \rho b L^2 / 2 \rfloor$ particles of each charge, so each slab is canonically neutral. Write particle coordinates as $r_i = (x_i, y_i) \in \mathbb{R} \times \mathbb{R}^2$ and charges as $q_i \in \{-1, +1\}$. All pairs interact through the bare three-dimensional Coulomb potential $q_i q_j / |r_i - r_j|$ subject to the hard-core constraint $|r_i - r_j| \ge \sigma$ for all $i \ne j$ (since $d > \sigma$, the hard core acts only within each slab). The canonical partition function is
$$
Z_L(d) = \frac{1}{(N_A!)^2 (N_B!)^2} \int_{\Lambda_A^{2N_A} \times \Lambda_B^{2N_B}} \mathbf{1}\Bigl\{\min_{i \ne j} |r_i - r_j| \ge \sigma\Bigr\} \exp\Bigl(-\beta \sum_{i < j} \frac{q_i q_j}{|r_i - r_j|}\Bigr)\, dr.
\tag{2}
$$
Whenever $Z_L(d) > 0$, let $\langle \cdot \rangle_L$ denote the corresponding canonical Gibbs expectation, and let
$$
f_L(d) = \frac{1}{\beta L^2}\,\frac{\partial}{\partial d} \log Z_L(d) = -\frac{1}{L^2}\Bigl\langle \sum_{i \in A,\, j \in B} \frac{q_i q_j (x_i - x_j)}{|r_i - r_j|^3} \Bigr\rangle_L
\tag{3}
$$
be the mean force per unit area on slab $B$ in the $+x$ direction ($f_L(d) < 0$ corresponds to attraction). Let $\kappa = (4\pi\beta\rho)^{1/2}$ be the inverse Debye length, and let $v_\sigma = \frac{4\pi}{3}\sigma^3$ denote the volume of the Euclidean ball of radius $\sigma$. Throughout, we fix the explicit constants
$$
c_0 = \frac{1}{100}, \qquad \rho_0 = \frac{1}{10000}.
\tag{4}
$$
Note that when $\beta/\sigma \le c_0$ and $\rho\sigma^3 \le \rho_0$, we have $\kappa \sigma = (4\pi (\beta/\sigma)(\rho\sigma^3))^{1/2} < 1/250$ (verified in `verify.py`, Check 2), so any slab satisfying $\kappa a \ge 1$ automatically has $a > 250\sigma$.

**Theorem 1 (Full Task / Milestone 4).** *For all $\beta, \sigma, \rho, a, b > 0$ satisfying $\beta/\sigma \le c_0$ and $\rho\sigma^3 \le \rho_0$ (in particular, for all such parameters with $\kappa a \ge 1$ and $\kappa b \ge 1$), one has $Z_L(d) > 0$ for all sufficiently large $L$ and all $d > \sigma$, and*
$$
\liminf_{d \to \infty}\, d^3 \liminf_{L \to \infty} f_L(d) = \limsup_{d \to \infty}\, d^3 \limsup_{L \to \infty} f_L(d) = -\frac{\zeta(3)}{8\pi\beta}.
\tag{5}
$$

**Theorem 2 (Thick Slabs / Milestone 1).** *For all $\beta, \sigma, \rho > 0$ satisfying $\beta/\sigma \le c_0$ and $\rho\sigma^3 \le \rho_0$, setting $a = b$ in (1)--(3) gives*
$$
\liminf_{d \to \infty}\, d^3 \liminf_{a \to \infty} \liminf_{L \to \infty} f_L(d) = \limsup_{d \to \infty}\, d^3 \limsup_{a \to \infty} \limsup_{L \to \infty} f_L(d) = -\frac{\zeta(3)}{8\pi\beta}.
\tag{6}
$$

**Corollary 3 (Fixed Pair of Slabs / Milestone 2).** *Equation (5) holds for any fixed choice of $(\beta, \sigma, \rho, a, b)$ satisfying $\beta/\sigma \le c_0$ and $\rho\sigma^3 \le \rho_0$ (for example, $\beta = 1/100$, $\sigma = 1$, $\rho = 1/10000$, $a = b = 300$).*

**Scope and open milestone.** Theorems 1, 2, and Corollary 3 resolve Milestones 1, 2, and 4 (the full Task) of the problem, without assuming the existence of infinite-volume slab states, clustering, or differentiability of the free energy. Milestone 3 (the pointwise single-wall Jancovici surface-tail sum rule, which is a separate statement that neither implies nor follows from the Task) is not proved here and remains open.

**Role of certified computation.** Every numerical inequality and finite-dimensional algebraic check cited in this proof is independently certified by `verify.py` using exact rational arithmetic (`fractions.Fraction`) and 80-digit interval arithmetic (`flint.arb`), with zero floating-point operations. Specifically: Check 1 certifies the uniform-ball self-energy $C_{0,\eta}(0) = 12/(5\sigma)$; Check 2 certifies the Mayer convergence parameter, subset-removal constant $C_M < 102/100$, single-slab envelope margins $> (17/100, 157/100)$, canonical tail base ratio $< 1/5$, density ratio $\rho_1/z_A \in (19/10, 21/10)$, and cavity/fourth-moment exponents; Check 3 certifies the periodic Green's function image constant $C_G < 27$; Check 4 certifies the Gaussian-to-box constant $e^{-1/4}/(2\pi) > 1/9$ and Chernoff lower-tail exponents; Check 5 certifies the Casimir constants $\zeta(3)/(16\pi)$ and $-\zeta(3)/(8\pi)$ together with the semiconvexity bounds; Check 6 verifies the configuration-dependent GNZ identities and Schur-product positivity in exact rational arithmetic on a finite hard-core model; and Check 7 verifies the slab Green's function identities.

---

## 2. Uniform-ball smearing, hard-core sine-Gordon positivity, and correlation bounds

Let $C_0(r) = 1/|r|$ be the bare three-dimensional Coulomb kernel, and let
$$
\eta(x) = \frac{6}{\pi\sigma^3}\,\mathbf{1}_{|x| < \sigma/2}
\tag{7}
$$
be the uniform probability density on the open ball $B(0, \sigma/2)$. For any domain $D \subseteq \mathbb{R}^3$ (or $D = (-H, H) \times \mathbb{T}_R^2$) with Dirichlet Green's function $G_D$ solving $-\frac{1}{4\pi}\Delta G_D(\cdot, r') = \delta_{r'}$, denote its double smearing by
$$
G_{D, \eta}(r, r') = \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \eta(u)\, G_D(r - u, r' - v)\, \eta(v)\, du\, dv
\tag{8}
$$
whenever $\operatorname{dist}(r, \partial D) \ge \sigma/2$ and $\operatorname{dist}(r', \partial D) \ge \sigma/2$. Write $C_{0,\eta}(r - r') = G_{\mathbb{R}^3, \eta}(r, r')$.

### Lemma 2.1 (Newton shell smearing, exact self-energy, and Onsager stability)

*(a) For all $r \in \mathbb{R}^3$ with $|r| \ge \sigma$, $C_{0,\eta}(r) = 1/|r|$. Moreover, $C_{0,\eta}(0) = \frac{12}{5\sigma}$, and $C_{0,\eta}$ is continuous and positive definite on $\mathbb{R}^3$.*

*(b) Let $D \subseteq \mathbb{R}^3$ or $D = (-H, H) \times \mathbb{T}_R^2$ with $R > 2\sigma$, and let $r, r' \in D$ satisfy $\operatorname{dist}(r, \partial D) \ge \sigma/2$ and $\operatorname{dist}(r', \partial D) \ge \sigma/2$ (writing $|\cdot|_D$ for Euclidean distance on $D \subseteq \mathbb{R}^3$ and geodesic distance $|\cdot|_{\mathbb{T}}$ on $(-H, H) \times \mathbb{T}_R^2$). Then $G_{D,\eta}(r, r') = G_D(r, r')$ whenever $|r - r'|_D \ge \sigma$, and on the diagonal $G_{D,\eta}(r, r) = \frac{12}{5\sigma} + h_D(r, r)$, where $h_D(u, v) := G_D(u, v) - |u - v|^{-1}$ on $B_D(r, \sigma/2)^2$.*

*(c) For any finite configuration $(r_1, q_1), \dots, (r_N, q_N)$ in $\mathbb{R}^3 \times \{\pm 1\}$ with $\min_{i \ne j} |r_i - r_j| \ge \sigma$,*
$$
\sum_{1 \le i < j \le N} \frac{q_i q_j}{|r_i - r_j|} \ge -\frac{6}{5\sigma}\, N.
\tag{9}
$$

**Proof.** Let $V_\eta(x) = (\eta * C_0)(x)$. For any $x \in \mathbb{R}^3$ and $r > 0$, the spherical average of $|x - y|^{-1}$ over $|y| = r$ is
$$
\frac{1}{2}\int_{-1}^{1} \frac{dt}{\sqrt{|x|^2 + r^2 - 2|x|rt}} = \frac{|x| + r - ||x| - r|}{2|x|r} = \frac{1}{\max(|x|, r)}.
$$
Integrating against $\frac{6}{\pi\sigma^3}\cdot 4\pi r^2 dr = \frac{24}{\sigma^3} r^2 dr$ over $r \in [0, \sigma/2]$ gives $V_\eta(x) = 1/|x|$ for $|x| \ge \sigma/2$, and for $|x| < \sigma/2$,
$$
V_\eta(x) = \frac{24}{\sigma^3}\Bigl(\frac{1}{|x|}\int_0^{|x|} r^2 dr + \int_{|x|}^{\sigma/2} r\, dr\Bigr) = \frac{3}{\sigma} - \frac{4|x|^2}{\sigma^3}.
$$
Convolving again with $\eta$: if $|r| \ge \sigma$, then every $y \in B(0, \sigma/2)$ satisfies $|r - y| > \sigma/2$, hence $V_\eta(r - y) = |r - y|^{-1}$, and therefore $C_{0,\eta}(r) = (\eta * V_\eta)(r) = V_\eta(r) = 1/|r|$. At $r = 0$,
$$
C_{0,\eta}(0) = \frac{24}{\sigma^3}\int_0^{\sigma/2}\Bigl(\frac{3r^2}{\sigma} - \frac{4r^4}{\sigma^3}\Bigr) dr = \frac{24}{\sigma}\Bigl(\frac{1}{8} - \frac{1}{40}\Bigr) = \frac{12}{5\sigma}
$$
(verified in exact rational arithmetic in `verify.py`, Check 1). Since $\widehat{C_{0,\eta}}(p) = \frac{4\pi}{|p|^2}|\hat\eta(p)|^2 \ge 0$ is integrable on $\mathbb{R}^3$, $C_{0,\eta}$ is continuous and positive definite.

For (b), when $|r - r'|_D \ge \sigma$ (with $R > 2\sigma$ in the periodic case), the open geodesic balls $B_D(r, \sigma/2)$ and $B_D(r', \sigma/2)$ are disjoint, so $G_D(u, v)$ itself is harmonic in $u \in B_D(r, \sigma/2)$ for each fixed $v \in B_D(r', \sigma/2)$ and harmonic in $v \in B_D(r', \sigma/2)$ for each fixed $u \in B_D(r, \sigma/2)$. Applying the harmonic mean-value property directly to $G_D$ in each argument gives $G_{D,\eta}(r, r') = G_D(r, r')$ (avoiding any periodic cut locus). On the diagonal $r' = r$, every pair $u, v \in B_D(r, \sigma/2)$ satisfies $|u - v|_D = |u - v| < \sigma < R/2$ (bounded strictly away from any periodic cut locus), so $h_D(u, v) = G_D(u, v) - |u - v|^{-1}$ is harmonic in each argument on $B_D(r, \sigma/2) \times B_D(r, \sigma/2)$; combining (a) with the harmonic mean-value property for $h_D$ gives $G_{D,\eta}(r, r) = \frac{12}{5\sigma} + h_D(r, r)$.

For (c), positive definiteness of $C_{0,\eta}$ and (a) give
$$
0 \le \frac{1}{2}\sum_{i, j = 1}^N q_i q_j C_{0,\eta}(r_i - r_j) = \sum_{1 \le i < j \le N} \frac{q_i q_j}{|r_i - r_j|} + \frac{N}{2} C_{0,\eta}(0),
$$
which rearranges to (9). $\square$

---

Now let $D$ be a domain with Dirichlet Green's function $G_D$ as in Lemma 2.1(b), let $\Omega \subset D$ be a bounded measurable set with $\operatorname{dist}(\Omega, \partial D) \ge \sigma/2$, and let $\phi_\eta(r) = W(G_D \eta_r)$ be the centered continuous Gaussian random field on $\Omega$ with covariance $\mathbb{E}[\phi_\eta(r)\phi_\eta(r')] = G_{D,\eta}(r, r')$, realized via the isonormal Gaussian process $W$ on the Dirichlet Hilbert space $\mathcal{H}(D) = \dot{H}^1_0(D)$ with inner product $\langle u, v\rangle_{\mathcal{H}(D)} = \frac{1}{4\pi}\int_D \nabla u \cdot \nabla v\, dr$. Given a measurable activity $z : \Omega \to [0, z_{\max}]$ and a bounded measurable self-energy reference $C_{\mathrm{ref}} : \Omega \to [0, \infty)$ (either $C_{\mathrm{ref}}(r) \equiv C_{0,\eta}(0)$ or $C_{\mathrm{ref}}(r) = G_{D,\eta}(r, r)$), define the effective activity $\tilde z(r) = z(r) e^{\frac{\beta}{2} C_{\mathrm{ref}}(r)}$ and the hard-core sine-Gordon weight
$$
\mathcal{Z}_\Omega(\phi_\eta) = \sum_{N=0}^\infty \frac{1}{N!} \int_{\Omega^N} \mathbf{1}_{\mathrm{HC}}(r_1, \dots, r_N) \prod_{j=1}^N \bigl(2 \tilde z(r_j) \cos(\sqrt{\beta}\phi_\eta(r_j))\bigr)\, dr_1 \cdots dr_N,
\tag{10}
$$
where $\mathbf{1}_{\mathrm{HC}}(r_1, \dots, r_N) = \mathbf{1}\{\min_{i \ne j} |r_i - r_j| \ge \sigma\}$. Because $\Omega$ is bounded and $\sigma > 0$, hard-core packing limits the number of particles to a finite maximum $N_{\max}(\Omega)$, so (10) is a finite sum. Writing $2\cos(\sqrt{\beta}\phi_\eta(r_j)) = \sum_{q_j = \pm 1} e^{i\sqrt{\beta} q_j \phi_\eta(r_j)}$ and taking the Gaussian expectation gives the exact sine-Gordon identity
$$
\mathbb{E}[\mathcal{Z}_\Omega(\phi_\eta)] = \sum_{N=0}^\infty \frac{1}{N!} \sum_{q \in \{\pm 1\}^N} \int_{\Omega^N} \mathbf{1}_{\mathrm{HC}}(r) \Bigl(\prod_{j=1}^N z(r_j) e^{\frac{\beta}{2}(C_{\mathrm{ref}}(r_j) - G_{D,\eta}(r_j, r_j))}\Bigr) e^{-\beta \sum_{i < j} q_i q_j G_D(r_i, r_j)}\, dr.
\tag{11}
$$

### Lemma 2.2 (Penrose tree-graph Mayer bound and pointwise sine-Gordon positivity)

*Let $w : \Omega \to \mathbb{R}$ be measurable with $\sup_{r \in \Omega} |w(r)| \le M$. Assume $e M v_\sigma < 1$. Define the hard-core partition polynomial $\mathcal{Z}_\Omega(w) = \sum_{N=0}^\infty \frac{1}{N!} \int_{\Omega^N} \mathbf{1}_{\mathrm{HC}}(r) \prod_{j=1}^N w(r_j)\, dr$. Then:*

*(a) The Mayer series $W_\Omega(w) = \sum_{n=1}^\infty \frac{1}{n!} \int_{\Omega^n} \varphi^T(r_1, \dots, r_n) \prod_{j=1}^n w(r_j)\, dr$ converges absolutely and uniformly over all $w$ with $\|w\|_\infty \le M$, where $\varphi^T(r_1, \dots, r_n) = \sum_{G \in \mathcal{C}_n} \prod_{\{i,j\} \in E(G)} (-\mathbf{1}_{|r_i - r_j| < \sigma})$ sums over connected graphs $\mathcal{C}_n$ on $\{1, \dots, n\}$. Moreover, $\mathcal{Z}_\Omega(w) = \exp(W_\Omega(w)) > 0$.*

*(b) Writing $\varepsilon_M = \frac{e}{4}\frac{e M v_\sigma}{1 - e M v_\sigma}$ and $C_M = 1 + \frac{e}{2}\frac{e M v_\sigma}{1 - e M v_\sigma}$, one has*
$$
\Bigl|W_\Omega(w) - \int_\Omega w(r)\, dr\Bigr| \le \varepsilon_M M |\Omega|,
\tag{12}
$$
*and for every measurable subset $C \subseteq \Omega$,*
$$
\bigl|W_\Omega(w) - W_{\Omega \setminus C}(w)\bigr| \le C_M M |C|.
\tag{13}
$$

*(c) For $w_\theta(r) = 2\tilde z(r)\cos(\sqrt{\beta}\phi_\eta(r) + \theta)$ with $M = 2\tilde z_{\max}$ and $e M v_\sigma < 1$, we have $\mathcal{Z}_\Omega(w_\theta) = \exp(W_\Omega(w_\theta)) > 0$ pointwise for every $\phi_\eta$ and every $\theta \in \mathbb{R}$, and*
$$
\bigl|W_\Omega(w_\theta) - W_\Omega(w_0)\bigr| \le C_M M |\Omega|\, |\theta|.
\tag{14}
$$

*(d) Under (4), for any $z_{\max} \le 4\rho$ and $C_{\mathrm{ref}} = \frac{12}{5\sigma}$, setting $M_4 = 2(4\rho) e^{6\beta/(5\sigma)}$ gives $e M_4 v_\sigma < 1/100$, $\varepsilon_{M_4} < 1/100$, $C_{M_4} < 102/100$, and $C_{M_4} M_4 v_\sigma < 1/100$. For a single slab $\Lambda_A$ on $\mathbb{R}^3$ with constant fugacity $z = e^\mu \in [\rho/4, 2\rho]$, the finite-$L$ grand-canonical pressure satisfies*
$$
\frac{199}{100}\, a e^\mu \le \frac{1}{L^2}\log \Xi_L^A(e^\mu) \le \frac{204}{100}\, a e^\mu.
\tag{15}
$$

**Proof.** We prove Penrose's tree-graph inequality directly. Let $f_{ij} = -\mathbf{1}_{|r_i - r_j| < \sigma} \in \{-1, 0\}$. For each connected graph $G \in \mathcal{C}_n$ on $\{1, \dots, n\}$, construct its canonical breadth-first search (BFS) spanning tree $\tau(G) \in \mathcal{T}_n$ rooted at vertex $1$: assign depth $d_G(v)$ equal to the graph distance from $1$ in $G$, and for each $v \ge 2$ attach $v$ to the smallest-indexed neighbor $p(v)$ of $v$ in $G$ at depth $d_G(v) - 1$. A connected graph $G$ satisfies $\tau(G) = T$ if and only if $T \subseteq G \subseteq E^*(T)$, where $E^*(T)$ consists of $T$ together with all edges $\{u, v\}$ having $d_T(u) = d_T(v)$ and all edges $\{u, v\}$ having $d_T(v) = d_T(u) + 1$ with $u > p_T(v)$. Grouping $\mathcal{C}_n$ by fibers $\tau^{-1}(T)$ gives
$$
\varphi^T(r_1, \dots, r_n) = \sum_{T \in \mathcal{T}_n} \Bigl(\prod_{e \in T} f_e\Bigr) \prod_{e \in E^*(T) \setminus T} (1 + f_e).
$$
Since $f_e \in \{-1, 0\}$, we have $1 + f_e \in \{0, 1\}$, hence $|1 + f_e| \le 1$ and $|f_e| = \mathbf{1}_{|r_i - r_j| < \sigma}$, yielding
$$
|\varphi^T(r_1, \dots, r_n)| \le \sum_{T \in \mathcal{T}_n} \prod_{\{i,j\} \in T} \mathbf{1}_{|r_i - r_j| < \sigma}.
\tag{16}
$$
Recall Cayley's formula $|\mathcal{T}_n| = n^{n-2}$ for $n \ge 2$ (proved by the Prüfer bijection: repeatedly delete the smallest-indexed leaf and record its unique neighbor until two vertices remain, mapping $\mathcal{T}_n$ bijectively onto $\{1, \dots, n\}^{n-2}$; for $n=1$, $|\mathcal{T}_1| = 1$). For any fixed $T \in \mathcal{T}_n$ and fixed $r_1 \in \Omega$, integrating sequentially over leaves of $T$ gives $\int_{\Omega^{n-1}} \prod_{\{i,j\} \in T} \mathbf{1}_{|r_i - r_j| < \sigma}\, dr_2 \cdots dr_n \le v_\sigma^{n-1}$. Using the elementary bound $n^n / n! < e^n = \sum_{k=0}^\infty n^k/k!$, the $n$-th term of $W_\Omega(w)$ is bounded in magnitude by
$$
\frac{1}{n!} |\Omega| M^n n^{n-2} v_\sigma^{n-1} = \frac{n^n}{n!}\,\frac{1}{n^2} M (M v_\sigma)^{n-1} |\Omega| \le \frac{e}{n^2} M (e M v_\sigma)^{n-1} |\Omega|.
\tag{17}
$$
Summing (17) over $n \ge 2$ with $n^{-2} \le 1/4$ gives (12) and absolute convergence on the disk $|\lambda| < (e M v_\sigma)^{-1}$ for $W_\Omega(\lambda w)$.

To identify $\mathcal{Z}_\Omega(w) = \exp(W_\Omega(w))$, expand $\mathbf{1}_{\mathrm{HC}}(r_1, \dots, r_N) = \prod_{1 \le i < j \le N} (1 + f_{ij}) = \sum_G \prod_{e \in G} f_e$ over all labeled graphs $G$ on $\{1, \dots, N\}$ and decompose each $G$ into its connected components of sizes $n_1, \dots, n_k$. Counting the $\frac{N!}{k! n_1! \cdots n_k!}$ ways to partition $\{1, \dots, N\}$ into $k$ unordered components yields the formal power-series identity $\mathcal{Z}_\Omega(\lambda w) = \exp(W_\Omega(\lambda w))$ in a neighborhood of $\lambda = 0$. Since $\mathcal{Z}_\Omega(\lambda w)$ is a polynomial in $\lambda$ (entire on $\mathbb{C}$) and $W_\Omega(\lambda w)$ is analytic on $|\lambda| < (e M v_\sigma)^{-1}$ (which contains $\lambda = 1$), analytic continuation gives $\mathcal{Z}_\Omega(w) = \exp(W_\Omega(w))$. Since $w$ is real-valued, $W_\Omega(w) \in \mathbb{R}$, so $\mathcal{Z}_\Omega(w) > 0$. This proves (a).

For (13), $\Omega^n \setminus (\Omega \setminus C)^n \subseteq \bigcup_{i=1}^n \{r \in \Omega^n : r_i \in C\}$. By symmetry and (16), the $n$-th term of $W_\Omega(w) - W_{\Omega \setminus C}(w)$ has magnitude at most $\frac{n}{n!} |C| M^n n^{n-2} v_\sigma^{n-1}$. The $n = 1$ term is at most $M|C|$, and for $n \ge 2$ we have $\frac{n^{n-1}}{n!} \le \frac{e}{n} e^{n-1} \le \frac{e}{2} e^{n-1}$, summing to (13).

For (c), $|\cos(\sqrt{\beta}\phi_\eta(r) + \theta)| \le 1$ for all $\theta \in \mathbb{R}$, so (a) gives $\mathcal{Z}_\Omega(w_\theta) = \exp(W_\Omega(w_\theta)) > 0$. Differentiating the uniformly convergent series $W_\Omega(w_\theta)$ term-by-term with respect to $\theta$ replaces one cosine factor in each of the $n$ slots by a sine factor (still bounded by $1$ in magnitude), giving $|\partial_\theta W_\Omega(w_\theta)| \le \sum_{n=1}^\infty \frac{n}{n!} |\Omega| M^n n^{n-2} v_\sigma^{n-1} \le C_M M |\Omega|$, hence (14).

For (d), the numerical bounds on $e M_4 v_\sigma$, $\varepsilon_{M_4}$, $C_{M_4}$, and $C_{M_4} M_4 v_\sigma$ are certified in `verify.py`, Check 2. For a single slab $\Lambda_A$ on $\mathbb{R}^3$ with $z = e^\mu \in [\rho/4, 2\rho]$, $M_2 = 2 z e^{6\beta/(5\sigma)}$ satisfies $W_{\Lambda_A}(\phi_\eta) \le 2 \tilde z a L^2 (1 + \varepsilon_{M_2})$, giving the upper bound of (15) immediately. For the lower bound, Jensen's inequality gives
$$
\log \Xi_L^A(z) = \log \mathbb{E}[e^{W_{\Lambda_A}(\phi_\eta)}] \ge \mathbb{E}[W_{\Lambda_A}(\phi_\eta)] \ge \int_{\Lambda_A} 2\tilde z\,\mathbb{E}[\cos(\sqrt{\beta}\phi_\eta(r))]\, dr - \varepsilon_{M_2} M_2 a L^2.
$$
Since $\mathbb{E}[\cos(\sqrt{\beta}\phi_\eta(r))] = e^{-\frac{\beta}{2} C_{0,\eta}(0)}$, we have $\tilde z\,\mathbb{E}[\cos(\sqrt{\beta}\phi_\eta(r))] = z$, yielding $\frac{1}{L^2}\log \Xi_L^A(z) \ge 2 z a (1 - e^{6c_0/5}\varepsilon_{M_2}) \ge \frac{199}{100} a z$ (Check 2). $\square$

---

### Lemma 2.3 (Correlation, cavity, and fourth-moment bounds)

*Under the hypotheses of Lemma 2.1(b) and Lemma 2.2, let $P$ be the grand-canonical probability measure on $\Omega$ with pair interaction $G_D$ and effective activity $z(r) \le z_{\max}$, and suppose $C_\eta^{\max} := \sup_{r \in \Omega} G_{D,\eta}(r, r) \le \frac{5}{2\sigma}$ and $e M_G v_\sigma < 1$ where $M_G := 2 z_{\max} e^{\frac{\beta}{2} C_\eta^{\max}}$. Write $V_\omega(r) = \sum_{j \in \omega} q_j G_D(r, r_j)$ and $\mathbf{1}_{\mathrm{HC}}(r; \omega) = \mathbf{1}\{\min_{j \in \omega} |r - r_j| \ge \sigma\}$. Then:*

*(a) For every $m \ge 1$ and every $r_1, \dots, r_m \in \Omega$ with $\mathbf{1}_{\mathrm{HC}}(r_1, \dots, r_m) = 1$, the $m$-point particle density satisfies*
$$
\rho_m(r_1, \dots, r_m) \le M_G^m \exp\bigl(m\, C_{M_G} M_G v_\sigma\bigr).
\tag{18}
$$

*(b) For all $r_1, r_2 \in \Omega$ (including $|r_1 - r_2| < \sigma$ and $r_1 = r_2$) and all $q_1, q_2 \in \{\pm 1\}$, the two-point cavity function satisfies*
$$
y_{q_1 q_2}(r_1, r_2) := z(r_1) z(r_2)\,\mathbb{E}_P\bigl[\mathbf{1}_{\mathrm{HC}}(r_1; \omega)\mathbf{1}_{\mathrm{HC}}(r_2; \omega) e^{-\beta(q_1 V_\omega(r_1) + q_2 V_\omega(r_2))}\bigr] \le z_{\max}^2 \exp\bigl(2\beta C_\eta^{\max} + 2 C_{M_G} M_G v_\sigma\bigr).
\tag{19}
$$

*(c) For every $r \in \Omega$ and $s \in \{-4, +4\}$,*
$$
\mathbb{E}_P\bigl[\mathbf{1}_{\mathrm{HC}}(r; \omega) e^{s\beta V_\omega(r)}\bigr] \le \exp\bigl(8\beta C_\eta^{\max} + C_{M_G} M_G v_\sigma\bigr).
\tag{20}
$$

*(d) In particular, under (4) with $z(r) = z_A e^{-\frac{\beta}{2} h_D(r, r)}$ where $z_A \le 2\rho$ and $\sup_{r \in \Omega} |h_D(r, r)| \le \frac{1}{10\sigma}$ (which implies both $C_\eta^{\max} \le \frac{12}{5\sigma} + \frac{1}{10\sigma} = \frac{5}{2\sigma}$ and $e^{\frac{\beta}{2}|h_D(r, r)|} \le e^{c_0/20} < \frac{101}{100}$), one has $\frac{19}{10} z_A \le \rho_1(r) \le \frac{21}{10} z_A$, $y_{q_1 q_2}(r_1, r_2) \le e^{1/10} z_{\max}^2$, and $\mathbb{E}_P[\mathbf{1}_{\mathrm{HC}}(r; \omega)\cosh(4\beta V_\omega(r))] \le e^{1/4}$.*

**Proof.** Put $\tilde z_G(r) = z(r) e^{\frac{\beta}{2} G_{D,\eta}(r, r)}$ so that (11) with $C_{\mathrm{ref}} = G_{D,\eta}(r, r)$ gives $\Xi_\Omega = \mathbb{E}[\mathcal{Z}_\Omega(\phi_\eta)]$. Let $U = \bigcup_{i=1}^m B(r_i, \sigma) \cap \Omega$. For (a), since every $r \in \Omega \setminus U$ satisfies $|r - r_i| \ge \sigma$ and all $r_i$ are pairwise separated by at least $\sigma$, Lemma 2.1(b) gives $G_{D,\eta} = G_D$ on all interacting pairs, so
$$
\rho_m(r_1, \dots, r_m) = \frac{1}{\Xi_\Omega}\,\mathbb{E}\Bigl[\Bigl(\prod_{i=1}^m 2\tilde z_G(r_i)\cos(\sqrt{\beta}\phi_\eta(r_i))\Bigr)\,\mathcal{Z}_{\Omega \setminus U}(\phi_\eta)\Bigr].
$$
Since $\mathcal{Z}_\Omega(\phi_\eta) > 0$ pointwise and $|U| \le m v_\sigma$, Lemma 2.2(b) gives $\mathcal{Z}_{\Omega \setminus U}(\phi_\eta) \le \exp(m C_{M_G} M_G v_\sigma)\,\mathcal{Z}_\Omega(\phi_\eta)$ pointwise. Using $|\cos| \le 1$ and taking expectations cancels $\Xi_\Omega$ and yields (18).

For (b), let $U_2 = (B(r_1, \sigma) \cup B(r_2, \sigma)) \cap \Omega$. Expanding $\mathcal{Z}_{\Omega \setminus U_2}(\phi_\eta)$ in charge space, every particle $r_j \in \Omega \setminus U_2$ satisfies $|r_j - r_1| \ge \sigma$ and $|r_j - r_2| \ge \sigma$, so $G_{D,\eta}(r_1, r_j) = G_D(r_1, r_j)$ and $G_{D,\eta}(r_2, r_j) = G_D(r_2, r_j)$. Taking the Gaussian expectation of $e^{i\sqrt{\beta}(q_1 \phi_\eta(r_1) + q_2 \phi_\eta(r_2))}\,\mathcal{Z}_{\Omega \setminus U_2}(\phi_\eta)$ therefore yields
$$
y_{q_1 q_2}(r_1, r_2) = \frac{z(r_1) z(r_2)}{\Xi_\Omega}\, e^{\frac{\beta}{2}(G_{D,\eta}(r_1, r_1) + G_{D,\eta}(r_2, r_2) + 2 q_1 q_2 G_{D,\eta}(r_1, r_2))}\,\mathbb{E}\Bigl[e^{i\sqrt{\beta}(q_1 \phi_\eta(r_1) + q_2 \phi_\eta(r_2))}\,\mathcal{Z}_{\Omega \setminus U_2}(\phi_\eta)\Bigr].
$$
By positive definiteness of $G_{D,\eta}$, $|G_{D,\eta}(r_1, r_2)| \le \sqrt{G_{D,\eta}(r_1, r_1) G_{D,\eta}(r_2, r_2)} \le C_\eta^{\max}$, so the exponent is at most $2\beta C_\eta^{\max}$. Taking absolute values inside the expectation and applying Lemma 2.2(b) with $|U_2| \le 2 v_\sigma$ gives (19).

For (c), the exact same calculation with $e^{i s \sqrt{\beta} \phi_\eta(r)}$ ($s = \pm 4$, whose Gaussian factor is $e^{-\frac{1}{2} s^2 \beta G_{D,\eta}(r, r)} = e^{-8\beta G_{D,\eta}(r, r)}$) and $U_1 = B(r, \sigma) \cap \Omega$ yields (20).

For (d), the upper bound on $\rho_1(r)$ and the numerical bounds $e^{1/10}$, $e^{1/4}$ follow from (18)--(20) and `verify.py`, Check 2. For the lower bound on $\rho_1(r)$, the one-point GNZ identity and $\cosh(\beta V_\omega(r)) \ge 1$ give
$$
\rho_1(r) = 2 z(r)\,\mathbb{E}_P\bigl[\mathbf{1}_{\mathrm{HC}}(r; \omega)\cosh(\beta V_\omega(r))\bigr] \ge 2 z(r)\,P\bigl(\mathbf{1}_{\mathrm{HC}}(r; \omega) = 1\bigr) \ge 2 z(r)\Bigl(1 - \int_{B(r, \sigma) \cap \Omega} \rho_1(r')\, dr'\Bigr)
$$
by the union bound $\mathbf{1}\{\exists j \in \omega : |r - r_j| < \sigma\} \le \sum_{j \in \omega} \mathbf{1}_{|r - r_j| < \sigma}$. Substituting the certified upper bound for $\sup \rho_1$ gives $\rho_1(r) \ge \frac{19}{10} z_A$ (Check 2). $\square$

---

### Lemma 2.4 (Reflection positivity and convexity for equal slabs $a = b$)

*When $a = b$ (so $N_A = N_B = N$), for every $L > 0$ with $Z_L(d) > 0$ on $(\sigma, \infty)$, there exists a $\sigma$-finite non-negative Borel measure $\nu_L$ on $[0, \infty)$ satisfying $\int_0^\infty e^{-d E}\, d\nu_L(E) = Z_L(d) < \infty$ for all $d > \sigma$. Consequently, $f_L(d) \le 0$ and $\frac{\partial^2}{\partial d^2}\log Z_L(d) \ge 0$ for all $d > \sigma$.*

**Proof.** Change variables in slab $B$ by mapping each particle $(x_j, y_j, q_j) \in \Lambda_B \times \{\pm 1\}$ to $(\tilde x_j, \tilde y_j, \tilde q_j) = (d - x_j, y_j, -q_j) \in \Lambda_A \times \{\pm 1\}$. This bijection preserves neutrality ($N_+ = N_- = N$), hard cores, and intra-slab Coulomb energy $U_B$. For $r_i \in \Lambda_A$ and $r_j = (d - \tilde x_j, \tilde y_j) \in \Lambda_B$, we have $x_j - x_i = d - x_i - \tilde x_j \ge d > \sigma > 0$ and $q_i q_j = -q_i \tilde q_j$. Substituting the two-dimensional Fourier integral
$$
\frac{1}{\sqrt{X^2 + |Y|^2}} = \int_{\mathbb{R}^2} \frac{d^2 k}{(2\pi)^2}\,\frac{2\pi}{|k|} e^{-|k| X} e^{i k \cdot Y} \qquad (X > 0)
\tag{21}
$$
into $-\beta U_{AB}(\omega_A, \omega_B)$ gives
$$
-\beta U_{AB}(\omega_A, \omega_B) = \int_{\mathbb{R}^2} \frac{d^2 k}{(2\pi)^2}\,\frac{2\pi\beta}{|k|} e^{-|k| d}\, \hat\rho(\omega_A; k)\,\overline{\hat\rho(\tilde\omega_A; k)}, \qquad \hat\rho(\omega; k) := \sum_{j \in \omega} q_j e^{|k| x_j + i k \cdot y_j}.
$$
Since each neutral configuration $\omega$ on $\Lambda_A$ satisfies $\sum_{j \in \omega} q_j = 0$ and $x_j \le 0$, we have $|\hat\rho(\omega; k)| \le C_{N, L, a} \min(|k|, 1)$, so the integral converges absolutely and uniformly on the compact configuration space $\Omega_A^2$. Expanding $\exp(-\beta U_{AB}) = \sum_{n=0}^\infty \frac{1}{n!}(-\beta U_{AB})^n$ and applying Fubini's theorem against the positive canonical Boltzmann weight $d\mu_A(\omega_A)\, d\mu_A(\tilde\omega_A)$ yields
$$
Z_L(d) = \sum_{n=0}^\infty \frac{1}{n!} \int_{(\mathbb{R}^2)^n} \Bigl(\prod_{m=1}^n \frac{d^2 k_m}{(2\pi)^2}\frac{2\pi\beta}{|k_m|}\Bigr)\, e^{-d \sum_{m=1}^n |k_m|}\,\Bigl|\int_{\Omega_A} \Bigl(\prod_{m=1}^n \hat\rho(\omega_A; k_m)\Bigr)\, d\mu_A(\omega_A)\Bigr|^2.
$$
Pushing forward the non-negative weight under $(k_1, \dots, k_n) \mapsto E = \sum_{m=1}^n |k_m|$ yields a $\sigma$-finite non-negative Borel measure $\nu_L$ on $[0, \infty)$ (finite on every compact interval $[0, E_0]$ because $e^{-d E_0} \nu_L([0, E_0]) \le Z_L(d) < \infty$ for any $d > \sigma$) such that $Z_L(d) = \int_0^\infty e^{-d E}\, d\nu_L(E) < \infty$ for every $d > \sigma$. For any $d > \sigma$, choosing $d_0 \in (\sigma, d)$ gives $E^k e^{-d E} \le C_{k, d - d_0} e^{-d_0 E} \in L^1(\nu_L)$ for every integer $k \ge 1$, justifying differentiation under the integral sign. Thus $Z_L'(d) \le 0$ (hence $f_L(d) \le 0$) and, by Cauchy--Schwarz, $Z_L''(d) Z_L(d) - Z_L'(d)^2 \ge 0$, so $\frac{\partial^2}{\partial d^2}\log Z_L(d) \ge 0$. $\square$

---

## 3. Canonical-to-grand-canonical equivalence and envelope theorem

For general integers $n_A, n_B \ge 0$, write $Z_L(n_A, n_B; d)$ for the canonical partition function (2) with $n_A$ pairs in $\Lambda_A$ and $n_B$ pairs in $\Lambda_B$ (so $Z_L(0, 0; d) = 1$, $Z_L(n_A, 0; d) = Z_L^A(n_A)$, and $Z_L(0, n_B; d) = Z_L^B(n_B)$). Set
$$
\rho_1 = \frac{1}{100\sigma^3}, \qquad \rho_1' = \frac{1}{80\sigma^3}.
\tag{22}
$$
Note that $\rho_1' v_\sigma = \frac{\pi}{60} < 1/10 < 1/4$ (Check 2).

### Lemma 3.1 (Superadditivity, neutral-pair insertion, and canonical free-energy density)

*Fix $\beta, \sigma, a, b > 0$ and $d > \sigma$. Then:*

*(a) (Superadditivity.) For every $L > 0$, integer $k \ge 1$, and $n_A, n_B \ge 0$, setting $L_k = k(L + \sigma) - \sigma$ gives $Z_{L_k}(k^2 n_A, k^2 n_B; d) \ge Z_L(n_A, n_B; d)^{k^2}$.*

*(b) (Neutral-pair insertion.) Whenever $|\Lambda_A| \ge 3 v_\sigma$ and $0 \le 2 n_A \le \rho_1' |\Lambda_A|$, one has $Z_L(n_A + 1, n_B; d) \ge \frac{|\Lambda_A|^2}{4(n_A + 1)^2} Z_L(n_A, n_B; d)$ (and symmetrically for slab $B$). In particular, $Z_L(\lfloor \rho a L^2 / 2\rfloor, \lfloor \rho b L^2 / 2\rfloor; d) > 0$ whenever $\min(a, b) L^2 \ge 3 v_\sigma$ and $\rho \le \rho_1'$.*

*(c) (Thermodynamic limit and concavity.) For every $(\rho_A, \rho_B) \in [0, \rho_1']^2$, the limit*
$$
s(\rho_A, \rho_B; d) := \lim_{L \to \infty} \frac{1}{L^2}\log Z_L\bigl(\lfloor \rho_A a L^2 / 2\rfloor, \lfloor \rho_B b L^2 / 2\rfloor; d\bigr)
\tag{23}
$$
*exists, is finite, and is concave on $[0, \rho_1']^2$ (hence continuous on the open square $(0, \rho_1')^2$). Moreover, for every $L > 0$, every $(n_A, n_B)$ with $\tilde\rho_A := \frac{2 n_A}{a(L + \sigma)^2} \le \rho_1$ and $\tilde\rho_B := \frac{2 n_B}{b(L + \sigma)^2} \le \rho_1$, and every $\varepsilon \in (0, \rho_1' - \rho_1)$,*
$$
\frac{1}{(L + \sigma)^2}\log Z_L(n_A, n_B; d) \le s(\tilde\rho_A + \varepsilon, \tilde\rho_B + \varepsilon; d) + |\log \rho_1'|(a + b)\varepsilon.
\tag{24}
$$
*The same statements hold for isolated slabs, defining $s_A(\rho_A) = s(\rho_A, 0; d)$ and $s_B(\rho_B) = s(0, \rho_B; d)$.*

**Proof.** For (a), pack $k^2$ disjoint squares of side $L$ inside $[-L_k/2, L_k/2]^2$ separated by corridors of width $\sigma$. Restricting the integral defining $Z_{L_k}(k^2 n_A, k^2 n_B; d)$ to configurations placing $n_A$ charges of each sign in each tile of $A$ and $n_B$ of each sign in each tile of $B$, there are $\binom{k^2 n_A}{n_A, \dots, n_A}^2 \binom{k^2 n_B}{n_B, \dots, n_B}^2$ identical ways to assign labels to tiles, which converts $((k^2 n_A)!)^{-2}((k^2 n_B)!)^{-2}$ into $((n_A!)^{-2}(n_B!)^{-2})^{k^2}$. Because adjacent tiles are separated by distance $\ge \sigma$, no cross-tile hard-core violation occurs. Let $\varepsilon_1, \dots, \varepsilon_{k^2} \in \{\pm 1\}$ be independent Rademacher signs flipping all charges (in both $A$ and $B$) inside each tile; this preserves intra-tile energies while sending every cross-tile Coulomb interaction $U_{\alpha\gamma}$ ($\alpha \ne \gamma$) to $\varepsilon_\alpha \varepsilon_\gamma U_{\alpha\gamma}$ of mean zero. Averaging over $\varepsilon$ and applying Jensen's inequality yields $Z_{L_k}(k^2 n_A, k^2 n_B; d) \ge Z_L(n_A, n_B; d)^{k^2}$.

For (b), fix any valid configuration $\omega$ of $n_A$ pairs in $\Lambda_A$ and $n_B$ pairs in $\Lambda_B$. The available set $G(\omega) = \{r \in \Lambda_A : \min_{i \in \omega} |r - r_i| \ge \sigma\}$ has Lebesgue measure $|G(\omega)| \ge |\Lambda_A| - 2 n_A v_\sigma \ge (1 - \rho_1' v_\sigma)|\Lambda_A| > \frac{9}{10}|\Lambda_A|$. For each $r_+ \in G(\omega)$, the available set for $r_- \in G(\omega) \setminus B(r_+, \sigma)$ has measure $\ge |G(\omega)| - v_\sigma \ge (\frac{9}{10} - \frac{1}{3})|\Lambda_A| > \frac{1}{2}|\Lambda_A|$. Thus the pair-insertion domain $\{(r_+, r_-) \in G(\omega)^2 : |r_+ - r_-| \ge \sigma\}$ has measure at least $\frac{9}{20}|\Lambda_A|^2 > \frac{1}{4}|\Lambda_A|^2$. Symmetrizing $(r_+, r_-) \leftrightarrow (r_-, r_+)$ in the Boltzmann factor gives
$$
\frac{1}{2}\Bigl(e^{-\beta(V_\omega(r_+) - V_\omega(r_-))} + e^{-\beta(V_\omega(r_-) - V_\omega(r_+))}\Bigr) e^{+\beta/|r_+ - r_-|} = e^{+\beta/|r_+ - r_-|}\cosh\bigl(\beta(V_\omega(r_+) - V_\omega(r_-))\bigr) \ge 1.
$$
Multiplying by the factorial ratio $\frac{(n_A!)^2}{((n_A+1)!)^2} = (n_A + 1)^{-2}$ gives (b). Notice that for $m \le \frac{1}{2}\rho_1' |\Lambda_A|$, the insertion factor satisfies $\frac{|\Lambda_A|^2}{4 m^2} \ge \frac{1}{(\rho_1')^2}$, so each insertion changes $\log Z_L$ by at least $-2|\log \rho_1'|$.

For (c), Onsager stability (9) gives the uniform upper bound
$$
Z_L(n_A, n_B; d) \le \frac{|\Lambda_A|^{2n_A}}{(n_A!)^2}\frac{|\Lambda_B|^{2n_B}}{(n_B!)^2}\, e^{\frac{6\beta}{5\sigma}(2n_A + 2n_B)},
\tag{25}
$$
while (b) iterated from $Z_L(0, 0; d) = 1$ gives the uniform lower bound $\frac{1}{L^2}\log Z_L(n_A, n_B; d) \ge -|\log \rho_1'|(a\rho_A + b\rho_B)$ for $n_A \le \frac{1}{2}\rho_1' a L^2$, $n_B \le \frac{1}{2}\rho_1' b L^2$. Now fix $L > 0$, $(n_A, n_B)$ with $\tilde\rho_A = \frac{2n_A}{a(L+\sigma)^2}$ and $\tilde\rho_B = \frac{2n_B}{b(L+\sigma)^2}$, and any $(\rho_A, \rho_B) \in [0, \rho_1']^2$ with $\rho_A > \tilde\rho_A$ (or $\rho_A = \tilde\rho_A = 0$) and $\rho_B > \tilde\rho_B$ (or $\rho_B = \tilde\rho_B = 0$). For large $L'$, set $k = \lfloor \frac{L' + \sigma}{L + \sigma}\rfloor$, $n_A' = \lfloor \rho_A a (L')^2 / 2\rfloor$, and $n_B' = \lfloor \rho_B b (L')^2 / 2\rfloor$. Since $k^2 / (L')^2 \to (L + \sigma)^{-2}$, we have $k^2 n_A \le n_A'$ and $k^2 n_B \le n_B'$ for all sufficiently large $L'$. Applying (a), domain monotonicity $Z_{L'} \ge Z_{L_k}$, and (b) to insert $\Delta n_A = n_A' - k^2 n_A$ and $\Delta n_B = n_B' - k^2 n_B$ pairs gives
$$
\frac{1}{(L')^2}\log Z_{L'}(n_A', n_B'; d) \ge \frac{k^2}{(L')^2}\log Z_L(n_A, n_B; d) - 2|\log\rho_1'|\,\frac{\Delta n_A + \Delta n_B}{(L')^2}.
$$
Taking $\liminf_{L' \to \infty}$ yields
$$
\liminf_{L' \to \infty} \frac{1}{(L')^2}\log Z_{L'}\bigl(\lfloor \rho_A a (L')^2 / 2\rfloor, \lfloor \rho_B b (L')^2 / 2\rfloor; d\bigr) \ge \frac{1}{(L + \sigma)^2}\log Z_L(n_A, n_B; d) - |\log\rho_1'|\bigl(a(\rho_A - \tilde\rho_A) + b(\rho_B - \tilde\rho_B)\bigr).
\tag{26}
$$
First, for any fixed $(\rho_A, \rho_B) \in [0, \rho_1']^2$, put $n_A = \lfloor \rho_A a L^2 / 2\rfloor$, $n_B = \lfloor \rho_B b L^2 / 2\rfloor$ in (26); then $\tilde\rho_A \le \rho_A \frac{L^2}{(L+\sigma)^2} < \rho_A$ whenever $\rho_A > 0$ (and $\tilde\rho_A = 0$ if $\rho_A = 0$), with $\tilde\rho_A \to \rho_A$ and $\tilde\rho_B \to \rho_B$ as $L \to \infty$. Sending $L \to \infty$ along a $\limsup$ subsequence in (26) gives $\liminf \ge \limsup$, proving existence of the finite limit (23). Setting $(\rho_A, \rho_B) = (\tilde\rho_A + \varepsilon, \tilde\rho_B + \varepsilon)$ in (26) immediately gives (24). Finally, packing two tiles of side $L$ at $\rho^{(1)}$ and two tiles of side $L$ at $\rho^{(2)}$ inside side $2L + \sigma$ with independent Rademacher flips and inserting the $O(L)$ remaining neutral pairs gives midpoint concavity $s(\frac{1}{2}(\rho^{(1)} + \rho^{(2)}); d) \ge \frac{1}{2}(s(\rho^{(1)}; d) + s(\rho^{(2)}; d))$; combined with local boundedness, this implies full concavity on $[0, \rho_1']^2$ and continuity on $(0, \rho_1')^2$. $\square$

---

Define the grand-canonical partition function and its canonically neutral projection at fugacities $z_A = e^{\mu_A}$, $z_B = e^{\mu_B}$:
$$
\Xi_L(z_A, z_B; d) = \sum_{N_A^\pm, N_B^\pm \ge 0} z_A^{N_A^+ + N_A^-} z_B^{N_B^+ + N_B^-} Z_L(N_A^+, N_A^-, N_B^+, N_B^-; d),
\qquad
\Xi_L^{\mathrm{neut}}(z_A, z_B; d) = \sum_{n_A, n_B \ge 0} z_A^{2n_A} z_B^{2n_B} Z_L(n_A, n_B; d),
\tag{27}
$$
and similarly $\Xi_L^A(z_A)$, $\Xi_L^B(z_B)$ for isolated slabs. Define the compact chemical-potential box
$$
B := B_1 \times B_1, \qquad B_1 := \bigl[\log(\rho/4),\, \log(2\rho)\bigr].
\tag{28}
$$

### Lemma 3.2 (Neutrality equivalence, exponential tail truncation, and Legendre duality)

*Assume (4) and fix $a, b > 0$, $d > \sigma$. For every $(\mu_A, \mu_B) \in B$ (so $z_A = e^{\mu_A}, z_B = e^{\mu_B} \in [\rho/4, 2\rho]$):*

*(a) For all $L > 0$, setting $\delta_A = \min(\pi, (3 z_A a L^2)^{-1})$ and $\delta_B = \min(\pi, (3 z_B b L^2)^{-1})$,*
$$
\frac{\delta_A \delta_B}{\pi^2 e^2}\,\Xi_L(z_A, z_B; d) \le \Xi_L^{\mathrm{neut}}(z_A, z_B; d) \le \Xi_L(z_A, z_B; d).
\tag{29}
$$

*(b) For every integer $n_A \ge 0$ and every $L > 0$,*
$$
\sum_{n_B = 0}^\infty z_B^{2n_B} Z_L(n_A, n_B; d) \le \frac{|\Lambda_A|^{2n_A}}{(n_A!)^2}\, e^{\frac{12\beta}{5\sigma} n_A}\,\Xi_L^B(z_B).
\tag{30}
$$
*Consequently, letting $T_L(z_A, z_B; d)$ be the sub-sum of $\Xi_L^{\mathrm{neut}}(z_A, z_B; d)$ over $\{(n_A, n_B) : n_A > \frac{1}{2}\rho_1 a L^2 \text{ or } n_B > \frac{1}{2}\rho_1 b L^2\}$, one has $T_L(z_A, z_B; d) / \Xi_L^{\mathrm{neut}}(z_A, z_B; d) \to 0$ exponentially fast as $L \to \infty$.*

*(c) The grand-canonical pressure $g(\mu_A, \mu_B; d) := \lim_{L \to \infty} \frac{1}{L^2}\log \Xi_L(e^{\mu_A}, e^{\mu_B}; d)$ exists on $B$, equals $\lim_{L \to \infty}\frac{1}{L^2}\log \Xi_L^{\mathrm{neut}}(e^{\mu_A}, e^{\mu_B}; d)$, and satisfies*
$$
g(\mu_A, \mu_B; d) = \sup_{(\rho_A, \rho_B) \in [0, \rho_1']^2}\bigl[s(\rho_A, \rho_B; d) + \rho_A a \mu_A + \rho_B b \mu_B\bigr].
\tag{31}
$$
*Analogously, $g_A(\mu_A) = \lim_{L\to\infty}\frac{1}{L^2}\log \Xi_L^A(e^{\mu_A})$ and $g_B(\mu_B) = \lim_{L\to\infty}\frac{1}{L^2}\log \Xi_L^B(e^{\mu_B})$ exist on $B_1$ and satisfy $g_A(\mu_A) = \sup_{\rho_A \in [0, \rho_1']}[s_A(\rho_A) + \rho_A a \mu_A]$ and $g_B(\mu_B) = \sup_{\rho_B \in [0, \rho_1']}[s_B(\rho_B) + \rho_B b \mu_B]$.*

**Proof.** For (a), Fourier projection gives
$$
\Xi_L^{\mathrm{neut}}(z_A, z_B; d) = \int_{[-\pi, \pi]^2} \frac{d\theta_A\, d\theta_B}{(2\pi)^2}\,\mathbb{E}_{\gamma_{\mathbb{R}^3}}\Bigl[\mathcal{Z}_{\Lambda_A}(w_{\theta_A})\,\mathcal{Z}_{\Lambda_B}(w_{\theta_B})\Bigr],
$$
where $w_{\theta_A}(r) = 2\tilde z_A \cos(\sqrt{\beta}\phi_\eta(r) + \theta_A)$ and $w_{\theta_B}(r) = 2\tilde z_B \cos(\sqrt{\beta}\phi_\eta(r) + \theta_B)$. By Lemma 2.2(c)--(d), $\mathcal{Z}_{\Lambda_A}(w_{\theta_A}) > 0$ and $\mathcal{Z}_{\Lambda_B}(w_{\theta_B}) > 0$ pointwise for all $(\theta_A, \theta_B) \in [-\pi, \pi]^2$, and since $C_{M_4} \cdot 2 e^{6c_0/5} < 3$, (14) gives $\mathcal{Z}_{\Lambda_A}(w_{\theta_A}) \ge e^{-1}\mathcal{Z}_{\Lambda_A}(w_0)$ for $|\theta_A| \le \delta_A$ and $\mathcal{Z}_{\Lambda_B}(w_{\theta_B}) \ge e^{-1}\mathcal{Z}_{\Lambda_B}(w_0)$ for $|\theta_B| \le \delta_B$. Restricting the positive integral to $[-\delta_A, \delta_A] \times [-\delta_B, \delta_B]$ proves (29).

For (b), dropping the neutrality constraint on $B$ and applying the sine-Gordon representation on $\mathbb{R}^3$ (with $C_{\mathrm{ref}} = C_{0,\eta}(0) = \frac{12}{5\sigma}$) gives
$$
\sum_{n_B = 0}^\infty z_B^{2n_B} Z_L(n_A, n_B; d) \le \frac{1}{(n_A!)^2} \int_{\Lambda_A^{2n_A}} \mathbf{1}_{\mathrm{HC}}(r_A)\, e^{\frac{12\beta}{5\sigma} n_A}\,\mathbb{E}_{\gamma_{\mathbb{R}^3}}\Bigl[e^{i\sqrt{\beta}\sum_{j=1}^{2n_A} q_j \phi_\eta(r_j)}\,\mathcal{Z}_{\Lambda_B}(\phi_\eta)\Bigr]\, dr_A.
$$
Because $\mathcal{Z}_{\Lambda_B}(\phi_\eta) > 0$ pointwise (Lemma 2.2(c)) and $|e^{i\sqrt{\beta}\sum q_j \phi_\eta(r_j)}| = 1$, the expectation is bounded by $\mathbb{E}_{\gamma_{\mathbb{R}^3}}[\mathcal{Z}_{\Lambda_B}(\phi_\eta)] = \Xi_L^B(z_B)$, yielding (30). Using $(n_A!)^{-2} \le (e/n_A)^{2n_A}$, for every $n_A > \frac{1}{2}\rho_1 |\Lambda_A|$ we have
$$
\frac{e z_A |\Lambda_A| e^{6\beta/(5\sigma)}}{n_A} < \frac{2 e (2\rho) e^{6c_0/5}}{\rho_1} < \frac{1}{5}
$$
(certified in `verify.py`, Check 2). Summing (30) multiplied by $z_A^{2n_A}$ over $n_A > \frac{1}{2}\rho_1 a L^2$ yields at most $2 \cdot 5^{-\rho_1 a L^2} \Xi_L^B(z_B)$. On the other hand, flipping all charges in slab $A$ and applying Jensen's inequality in charge space gives $\Xi_L^{\mathrm{neut}}(z_A, z_B; d) \ge \Xi_L^{\mathrm{neut}, A}(z_A)\,\Xi_L^{\mathrm{neut}, B}(z_B) \ge 1 \cdot \frac{\delta_B}{\pi e}\Xi_L^B(z_B)$ (using the one-slab version of (29) and $\Xi_L^{\mathrm{neut}, A} \ge Z_L^A(0) = 1$). Dividing cancels $\Xi_L^B(z_B)$ and leaves a ratio $O(b z_B L^2 5^{-\rho_1 a L^2}) \to 0$. The symmetric bound controls $n_B > \frac{1}{2}\rho_1 b L^2$, proving (b).

For (c), by (29) it suffices to consider $\frac{1}{L^2}\log \Xi_L^{\mathrm{neut}}(e^{\mu_A}, e^{\mu_B}; d)$. For any $(\rho_A, \rho_B) \in [0, \rho_1']^2$, retaining the single term $n_A = \lfloor \rho_A a L^2 / 2\rfloor$, $n_B = \lfloor \rho_B b L^2 / 2\rfloor$ gives $\liminf_{L\to\infty} \frac{1}{L^2}\log \Xi_L^{\mathrm{neut}} \ge s(\rho_A, \rho_B; d) + \rho_A a \mu_A + \rho_B b \mu_B$. Conversely, by (b), for large $L$ we have $\Xi_L^{\mathrm{neut}} \le 2 \sum_{0 \le n_A \le \frac{1}{2}\rho_1 a L^2} \sum_{0 \le n_B \le \frac{1}{2}\rho_1 b L^2} e^{2n_A\mu_A + 2n_B\mu_B} Z_L(n_A, n_B; d)$. There are at most $(1 + \rho_1 a L^2)(1 + \rho_1 b L^2)$ terms in this sum. For each term, $\tilde\rho_A = \frac{2n_A}{a(L+\sigma)^2} \le \rho_1$ and $\tilde\rho_B \le \rho_1$, so for any fixed $\varepsilon \in (0, \rho_1' - \rho_1)$, (24) bounds every term by
$$
\frac{1}{(L+\sigma)^2}\log\bigl(e^{2n_A\mu_A + 2n_B\mu_B} Z_L(n_A, n_B; d)\bigr) \le \sup_{\rho' \in [0, \rho_1']^2}\bigl[s(\rho'; d) + \rho'_A a \mu_A + \rho'_B b \mu_B\bigr] + \bigl(|\log\rho_1'| + |\mu_A| + |\mu_B|\bigr)(a + b)\varepsilon.
$$
Taking $\limsup_{L\to\infty}$ (the factor $(1 + \rho_1 a L^2)(1 + \rho_1 b L^2)$ contributes $O(L^{-2}\log L) \to 0$) and then sending $\varepsilon \downarrow 0$ yields the matching upper bound and (31). $\square$

---

Define the excess grand-canonical and canonical free-energy densities:
$$
\Delta g(\mu_A, \mu_B; d) := g(\mu_A, \mu_B; d) - g_A(\mu_A) - g_B(\mu_B), \qquad \Delta s(d) := s(\rho, \rho; d) - s_A(\rho) - s_B(\rho).
\tag{32}
$$
Note that by charge-flip Jensen on slab $A$, $\Xi_L(z_A, z_B; d) \ge \Xi_L^A(z_A)\,\Xi_L^B(z_B)$ for all $L$, hence $\Delta g(\mu_A, \mu_B; d) \ge 0$ identically on $B$.

### Proposition 3.3 (Uniform Envelope Theorem)

*Assume (4) and suppose that for some $d > \sigma$,*
$$
0 \le \Delta g(\mu_A, \mu_B; d) \le \frac{\zeta(3)}{16\pi(d - \sigma)^2} < \frac{17}{100}\,\rho \min(a, b) \qquad \forall (\mu_A, \mu_B) \in B.
\tag{33}
$$
*(The upper bound in (33) will be proved for all $d > \sigma$ in Proposition 4.4.) Then*
$$
s(\rho, \rho; d) = \min_{\mu \in B}\bigl[g(\mu_A, \mu_B; d) - \rho a \mu_A - \rho b \mu_B\bigr],
\tag{34}
$$
*with the minimum attained strictly in $\operatorname{int}(B)$, and analogously $s_A(\rho) = \min_{\mu_A \in B_1}[g_A(\mu_A) - \rho a \mu_A]$, $s_B(\rho) = \min_{\mu_B \in B_1}[g_B(\mu_B) - \rho b \mu_B]$. Consequently,*
$$
\Bigl|\Delta s(d) - \frac{\zeta(3)}{16\pi d^2}\Bigr| \le \sup_{\mu \in B}\Bigl|\Delta g(\mu_A, \mu_B; d) - \frac{\zeta(3)}{16\pi d^2}\Bigr|.
\tag{35}
$$

**Proof.** Extend the right-hand side of (31) to all $\mu \in \mathbb{R}^2$ by setting $\tilde g(\mu; d) := \sup_{\rho' \in [0, \rho_1']^2}[s(\rho'; d) + \rho'_A a \mu_A + \rho'_B b \mu_B]$; then $\tilde g(\cdot; d)$ is finite and convex on $\mathbb{R}^2$ and agrees with $g(\cdot; d)$ on $B$. Because $s(\cdot; d)$ is concave on $[0, \rho_1']^2$ and $(\rho, \rho) \in (0, \rho_1')^2$ is an interior point ($\rho \le \rho_0 \sigma^{-3} \ll \rho_1'$), the supporting hyperplane theorem provides $(p_A, p_B) \in \mathbb{R}^2$ with $s(\rho'; d) \le s(\rho, \rho; d) + p_A(\rho'_A - \rho) + p_B(\rho'_B - \rho)$ for all $\rho' \in [0, \rho_1']^2$, which means $\Psi(\mu) := \tilde g(\mu; d) - \rho a \mu_A - \rho b \mu_B$ achieves its global infimum $\inf_{\mu \in \mathbb{R}^2}\Psi(\mu) = s(\rho, \rho; d)$ (at $\mu = (-p_A/a, -p_B/b)$).

Put $\Phi_A(\mu_A) = g_A(\mu_A) - \rho a \mu_A$ and $\Phi_B(\mu_B) = g_B(\mu_B) - \rho b \mu_B$ on $B_1$, and let $\mu_0 = \log(\rho/2) \in \operatorname{int}(B_1)$. By (15) (Check 2),
$$
\Phi_A(\log(\rho/4)) - \Phi_A(\mu_0) \ge \Bigl(\frac{199}{400} + \log 2 - \frac{204}{200}\Bigr)\rho a > \frac{17}{100}\rho a,
$$
$$
\Phi_A(\log(2\rho)) - \Phi_A(\mu_0) \ge \Bigl(\frac{398}{100} - \log 4 - \frac{204}{200}\Bigr)\rho a > \frac{157}{100}\rho a,
$$
and identically for $\Phi_B$. Let $\mu_A^* \in \arg\min_{B_1} \Phi_A$ and $\mu_B^* \in \arg\min_{B_1} \Phi_B$. Then $\mu_A^*, \mu_B^* \in \operatorname{int}(B_1)$, and for every $\mu = (\mu_A, \mu_B) \in \partial B$, at least one coordinate lies on $\partial B_1$ while the other satisfies $\Phi(\mu) \ge \Phi(\mu^*)$, so
$$
\bigl(\Phi_A(\mu_A) - \Phi_A(\mu_A^*)\bigr) + \bigl(\Phi_B(\mu_B) - \Phi_B(\mu_B^*)\bigr) \ge \frac{17}{100}\,\rho \min(a, b).
$$
Since $0 \le \Delta g(\mu; d) \le \frac{\zeta(3)}{16\pi(d-\sigma)^2}$ on $B$, hypothesis (33) yields
$$
\Psi(\mu) - \Psi(\mu_A^*, \mu_B^*) \ge \frac{17}{100}\rho\min(a, b) - \Delta g(\mu_A^*, \mu_B^*; d) > 0 \qquad \forall \mu \in \partial B.
$$
Hence any minimizer $\hat\mu$ of $\Psi$ on $B$ lies strictly in $\operatorname{int}(B)$. By convexity of $\Psi$ on $\mathbb{R}^2$, for any $\mu \notin B$ the segment $[\hat\mu, \mu]$ intersects $\partial B$ at some $\mu_t = (1-t)\hat\mu + t\mu$ ($t \in (0, 1)$), whence $\Psi(\hat\mu) < \Psi(\mu_t) \le (1-t)\Psi(\hat\mu) + t\Psi(\mu)$ and thus $\Psi(\mu) > \Psi(\hat\mu)$. Therefore $\min_{\mu \in B}\Psi(\mu) = \inf_{\mu \in \mathbb{R}^2}\Psi(\mu) = s(\rho, \rho; d)$, proving (34) (and the single-slab versions identically with $\Delta g = 0$). Finally, for any two functions $F, G$ on $B$, $|\min_B F - \min_B G| \le \sup_B |F - G|$; applying this to $F(\mu) = \Phi_A(\mu_A) + \Phi_B(\mu_B) + \Delta g(\mu; d)$ and $G(\mu) = \Phi_A(\mu_A) + \Phi_B(\mu_B) + \frac{\zeta(3)}{16\pi d^2}$ gives (35). $\square$

---

## 4. Universal ideal-conductor upper bound and reduction to the periodic slab box

### Lemma 4.1 (Abstract Hilbert-space Ideal-Conductor Upper Bound and Schur Chain Rule)

*(a) Let $\mathcal{H}_A, \mathcal{H}_B$ be separable Hilbert spaces and let $T : \mathcal{H}_B \to \mathcal{H}_A$ be a Hilbert--Schmidt operator with $\|T\| < 1$. Let $(W_A, W_B)$ be a centered isonormal Gaussian process on $\mathcal{H}_A \oplus \mathcal{H}_B$ with block covariance $\bigl(\begin{smallmatrix} I & T \\ T^* & I \end{smallmatrix}\bigr)$, and suppose $\phi_\eta(r) = W_A(h_A(r))$ on $\Lambda_A$ and $\phi_\eta(r') = W_B(h_B(r'))$ on $\Lambda_B$ for continuous maps $h_A : \Lambda_A \to \mathcal{H}_A$ and $h_B : \Lambda_B \to \mathcal{H}_B$. If $\mathcal{Z}_A(W_A)$ and $\mathcal{Z}_B(W_B)$ are hard-core sine-Gordon weights (10) satisfying the hypothesis $e M v_\sigma < 1$ of Lemma 2.2 (so $\mathcal{Z}_A > 0$ and $\mathcal{Z}_B > 0$ pointwise), then*
$$
\mathbb{E}\bigl[\mathcal{Z}_A(W_A)\,\mathcal{Z}_B(W_B)\bigr] \le \det(I - T^* T)^{-1/2}\,\mathbb{E}\bigl[\mathcal{Z}_A(W_A)\bigr]\,\mathbb{E}\bigl[\mathcal{Z}_B(W_B)\bigr].
\tag{36}
$$

*(b) Let $A, B, C$ be closed subspaces of a separable Hilbert space $\mathcal{H}$ with orthogonal projections $\Pi_A, \Pi_B, \Pi_C$. Define the mutual-information functional $I_{\mathcal{H}}(A; B) := -\frac{1}{2}\log\det(I - \Pi_A \Pi_B \Pi_A) \in [0, \infty]$ whenever $\Pi_A \Pi_B$ is Hilbert--Schmidt and $\|\Pi_A \Pi_B\| < 1$. Then:*
1. *(Symmetry and monotonicity.) $I_{\mathcal{H}}(A; B) = I_{\mathcal{H}}(B; A)$, and if $B \subseteq B'$ then $I_{\mathcal{H}}(A; B) \le I_{\mathcal{H}}(A; B')$.*
2. *(Trace upper bound.) $I_{\mathcal{H}}(A; B) \le \frac{\operatorname{Tr}(\Pi_A \Pi_B \Pi_A)}{2(1 - \|\Pi_A \Pi_B\|^2)}$.*
3. *(Chain rule.) If $\Pi_A \Pi_{B \vee C}$ is Hilbert--Schmidt with $\|\Pi_A \Pi_{B \vee C}\| < 1$, let $Q_C = I - \Pi_C$, $\tilde A = \overline{Q_C(A)} \subseteq C^\perp$, and $\tilde B = \overline{Q_C(B)} \subseteq C^\perp$. Then*
$$
I_{\mathcal{H}}(A; B \vee C) = I_{\mathcal{H}}(A; C) + I_{C^\perp}(\tilde A; \tilde B).
\tag{37}
$$

**Proof.** For (a), decompose $W_B(h) = W_A(T h) + W_B^{\mathrm{cond}}(h)$ for $h \in \mathcal{H}_B$, where $W_B^{\mathrm{cond}}$ is a centered Gaussian process independent of $\mathcal{F}_A := \sigma(W_A)$ with covariance $\langle h_1, (I - T^* T) h_2\rangle_{\mathcal{H}_B}$. Writing $m_A(r') = W_A(T h_B(r'))$ ($\mathcal{F}_A$-measurable) and expanding the finite sum (10) for $\mathcal{Z}_B(m_A + W_B^{\mathrm{cond}}(h_B))$ into its charge-space representation (11) (which has positive Boltzmann weights for every configuration and unit-modulus phase factors $e^{i\sqrt{\beta}\sum_j q_j m_A(r_j)}$), we obtain pointwise in $\mathcal{F}_A$:
$$
\mathbb{E}\bigl[\mathcal{Z}_B(W_B) \mid \mathcal{F}_A\bigr] \le \mathbb{E}\bigl[\mathcal{Z}_B(W_B^{\mathrm{cond}})\bigr].
$$
Let $\{e_n\}_{n \ge 1}$ be an orthonormal eigenbasis of the non-negative trace-class operator $T^* T$ on $\mathcal{H}_B$ with eigenvalues $\lambda_n \in [0, 1)$, $\sum_n \lambda_n < \infty$. In coordinates $v_n = W_B(e_n) \sim \mathcal{N}(0, 1)$ versus $v_n^{\mathrm{cond}} = W_B^{\mathrm{cond}}(e_n) \sim \mathcal{N}(0, 1 - \lambda_n)$, the Radon--Nikodym derivative on $\mathbb{R}^{\mathbb{N}}$ is
$$
\frac{d\gamma_B^{\mathrm{cond}}}{d\gamma_B}(v) = \prod_{n=1}^\infty (1 - \lambda_n)^{-1/2} \exp\Bigl(-\frac{\lambda_n}{2(1 - \lambda_n)} v_n^2\Bigr) \le \prod_{n=1}^\infty (1 - \lambda_n)^{-1/2} = \det(I - T^* T)^{-1/2}.
\tag{38}
$$
Since $\mathcal{Z}_B > 0$ pointwise, integrating (38) against $\mathcal{Z}_B$ gives $\mathbb{E}[\mathcal{Z}_B(W_B^{\mathrm{cond}})] \le \det(I - T^* T)^{-1/2} \mathbb{E}[\mathcal{Z}_B(W_B)]$. Multiplying by $\mathcal{Z}_A(W_A) > 0$ and taking $\mathbb{E}$ yields (36).

For (b), symmetry follows from Sylvester's determinant identity $\det(I - (\Pi_A \Pi_B)(\Pi_A \Pi_B)^*) = \det(I - (\Pi_A \Pi_B)^*(\Pi_A \Pi_B))$; monotonicity follows from $\Pi_A \Pi_B \Pi_A \le \Pi_A \Pi_{B'} \Pi_A$ and Weyl's monotonicity theorem for compact self-adjoint eigenvalues; and the trace bound follows from $-\log(1 - \lambda) = \int_0^\lambda (1 - t)^{-1} dt \le \lambda / (1 - \lambda) \le \lambda / (1 - \|\Pi_A \Pi_B\|^2)$ summed over eigenvalues $\lambda_n$. For (37), decompose $B \vee C = C \oplus \tilde B$ orthogonally, so $\Pi_{B \vee C} = \Pi_C + \Pi_{\tilde B}$ with $\Pi_C \Pi_{\tilde B} = 0$. On $A$, the operator $S := I_A - \Pi_A \Pi_C \Pi_A = \Pi_A Q_C \Pi_A$ is strictly positive invertible (since $\|\Pi_A \Pi_C\| \le \|\Pi_A \Pi_{B \vee C}\| < 1$), and $V := Q_C \Pi_A S^{-1/2} : A \to C^\perp$ is an isometry ($V^* V = I_A$) with closed range $\tilde A = Q_C(A)$. Conjugating by $S^{-1/2}$ gives
$$
S^{-1/2}\bigl(I_A - \Pi_A \Pi_{B \vee C} \Pi_A\bigr) S^{-1/2} = I_A - S^{-1/2} \Pi_A Q_C \Pi_{\tilde B} Q_C \Pi_A S^{-1/2} = I_A - V^* \Pi_{\tilde B} V,
$$
which is unitarily equivalent via $V$ to $I_{\tilde A} - \Pi_{\tilde A} \Pi_{\tilde B} \Pi_{\tilde A}$ inside $C^\perp$. Taking Fredholm determinants gives $\det(I_A - \Pi_A \Pi_{B \vee C} \Pi_A) = \det(S)\,\det(I_{\tilde A} - \Pi_{\tilde A} \Pi_{\tilde B} \Pi_{\tilde A})$, whose $-\frac{1}{2}\log$ is (37). $\square$

---

For any domain $D$ and closed subset $K \subset D$ (including codimension-one surfaces such as $\partial \mathcal{B}_{R, H}$, $\Sigma_{\mathrm{seam}}$, $\{x = x_A\}$, and $\{x = x_B\}$), define $\mathcal{H}_K(D) := H^1_0(D \setminus K)^\perp \subseteq \mathcal{H}(D)$ (equivalently, $\overline{\operatorname{span}}\{G_D \mu : \mu \in \dot{H}^{-1}(D),\, \operatorname{supp}(\mu) \subset K\}$), so that the orthogonal projection $\Pi_K$ onto $\mathcal{H}_K(D)$ is the harmonic extension of $u|_K$ to $D \setminus K$. We write $I_D(K_1; K_2) := I_{\mathcal{H}(D)}(\mathcal{H}_{K_1}(D); \mathcal{H}_{K_2}(D))$.

For $L > 0$, define the periodic slab box and the finite Dirichlet box
$$
\mathcal{P}_{R, H} := (-H, H) \times \mathbb{T}_R^2, \qquad \mathcal{B}_{R, H} := (-H, H) \times (-R/2, R/2)^2,
\tag{39}
$$
where $\mathbb{T}_R^2 = (\mathbb{R} / R\mathbb{Z})^2$, with $R = L + 2 \sigma^{1/4} L^{3/4}$ and $H = R$. Let $\Sigma_{\mathrm{seam}} := (-H, H) \times \partial[-R/2, R/2]^2 \subset \mathcal{P}_{R, H}$ so that $\mathcal{P}_{R, H} \setminus \Sigma_{\mathrm{seam}} = \mathcal{B}_{R, H}$. Write $|r - r'|_{\mathbb{T}} := \sqrt{(x - x')^2 + |y - y'|_{\mathbb{T}}^2}$ for the geodesic distance on $\mathcal{P}_{R, H}$.

### Lemma 4.2 (Periodic slab Green's function $G_{\mathcal{P}_{R, H}}$)

*Let $G_{\mathcal{P}_{R, H}}$ be the Dirichlet Green's function of $-\frac{1}{4\pi}\Delta$ on $\mathcal{P}_{R, H}$ with $H = R$. In the real orthonormal Fourier basis $\{e_k\}_{k \in \Lambda_R^*}$ of $L^2(\mathbb{T}_R^2)$ ($\Lambda_R^* = \frac{2\pi}{R}\mathbb{Z}^2$, with $e_0(y) = R^{-1}$ and $e_k^c(y) = \frac{\sqrt{2}}{R}\cos(k\cdot y)$, $e_k^s(y) = \frac{\sqrt{2}}{R}\sin(k\cdot y)$ for half-lattice pairs),*
$$
G_{\mathcal{P}_{R, H}}(x, y; x', y') = \sum_{k \in \Lambda_R^*} \widehat G(x, x'; k)\, e_k(y) e_k(y'),
\tag{40}
$$
*where, with $x_> = \max(x, x')$ and $x_< = \min(x, x')$,*
$$
\widehat G(x, x'; k) = \frac{4\pi}{|k|\sinh(2|k|H)} \sinh\bigl(|k|(H - x_>)\bigr)\sinh\bigl(|k|(H + x_<)\bigr) \quad (k \ne 0), \qquad \widehat G(x, x'; 0) = \frac{2\pi}{H}(H - x_>)(H + x_<).
\tag{41}
$$
*Moreover, with $C_G = 27$, for every $r, r' \in \mathcal{P}_{R, H}$,*
$$
G_{\mathcal{P}_{R, H}}(r, r') \le \frac{1}{|r - r'|_{\mathbb{T}}} + \frac{C_G}{R},
\tag{42}
$$
*and whenever $|x|, |x'| \le H/2$,*
$$
G_{\mathcal{P}_{R, H}}(r, r') \ge \frac{1}{|r - r'|_{\mathbb{T}}} - \frac{2}{R}.
\tag{43}
$$
*In particular, $h_{\mathcal{P}}(r, r') := G_{\mathcal{P}_{R, H}}(r, r') - |r - r'|_{\mathbb{T}}^{-1}$ depends on $(r, r)$ only through $x$ and satisfies $|h_{\mathcal{P}}(x, x)| \le C_G / R$ for all $|x| \le H/2$.*

**Proof.** On $(-H, H)$, $(-\partial_x^2 + |k|^2)\widehat G(\cdot, x'; k) = 4\pi \delta_{x'}$ with $\widehat G(\pm H, x'; k) = 0$ is solved directly by (41), giving (40). In position space, summing the Dirichlet Green's function $G_{\mathrm{slab}, H}$ of the infinite slab $(-H, H) \times \mathbb{R}^2$ over periodic images gives
$$
G_{\mathcal{P}_{R, H}}(x, y; x', y') = \sum_{m \in \mathbb{Z}^2} G_{\mathrm{slab}, H}(x, x'; y - y' + m R).
$$
Here $G_{\mathrm{slab}, H} \ge 0$, and by Dirichlet domain monotonicity $G_{\mathrm{slab}, H}(x, x'; y) \le (|x - x'|^2 + |y|^2)^{-1/2}$, which bounds the $m = 0$ term (taking the representative $y - y' \in [-R/2, R/2]^2$) by $|r - r'|_{\mathbb{T}}^{-1}$. Expanding $G_{\mathrm{slab}, H}$ in the normalized Dirichlet eigenfunctions $H^{-1/2}\sin(\frac{\pi n (x + H)}{2H})$ ($n \ge 1$) gives
$$
G_{\mathrm{slab}, H}(x, x'; Y) = \frac{2}{H}\sum_{n=1}^\infty \sin\Bigl(\frac{\pi n(x + H)}{2H}\Bigr)\sin\Bigl(\frac{\pi n(x' + H)}{2H}\Bigr) K_0\Bigl(\frac{\pi n |Y|}{2H}\Bigr) \le \frac{2}{H}\sum_{n=1}^\infty K_0\Bigl(\frac{\pi n |Y|}{2H}\Bigr),
$$
since the Green's function of $(-\Delta_Y + \lambda^2)$ in $\mathbb{R}^2$ is $\frac{1}{2\pi} K_0(\lambda|Y|)$ and $4\pi \cdot \frac{1}{H}\cdot \frac{1}{2\pi} = \frac{2}{H}$. For all $t > 0$, $\cosh s \ge 1 + s^2/2$ yields $K_0(t) = \int_0^\infty e^{-t\cosh s}\, ds \le e^{-t}\int_0^\infty e^{-t s^2/2}\, ds = \sqrt{\frac{\pi}{2t}}\, e^{-t}$. For every $m \in \mathbb{Z}^2 \setminus \{0\}$ and $y - y' \in [-R/2, R/2]^2$, each coordinate satisfies $|(y_j - y'_j) + m_j R| \ge \frac{1}{2}|m_j| R$, hence $|y - y' + m R| \ge \frac{1}{2}|m| R$. Substituting $H = R$ and summing over $n \ge 1$ gives
$$
\sum_{m \ne 0} G_{\mathrm{slab}, H}(x, x'; y - y' + m R) \le \frac{1}{R}\sum_{m \ne 0} \frac{2\sqrt{2/|m|}}{e^{\pi |m| / 4} - 1} \le \frac{27}{R},
$$
where the explicit sum over $|m|_\infty \le 20$ plus geometric shell tail over $|m|_\infty \ge 21$ is certified $< 27$ in `verify.py`, Check 3. This proves (42).

For (43), dropping all $m \ne 0$ terms gives $G_{\mathcal{P}_{R, H}} \ge G_{\mathrm{slab}, H}(x, x'; y - y')$. By the method of images on $(-H, H)$,
$$
G_{\mathrm{slab}, H}(x, x'; Y) = \frac{1}{\sqrt{(x - x')^2 + |Y|^2}} + \sum_{n=1}^\infty \sum_{\pm} \Bigl(\frac{1}{\sqrt{(x - x' \pm 4 n H)^2 + |Y|^2}} - \frac{1}{\sqrt{(x + x' \pm (4n - 2)H)^2 + |Y|^2}}\Bigr).
$$
When $|x|, |x'| \le H/2$, the image distances from $x$ satisfy $0 < (2H - (x + x')) \le (4H - (x - x')) \le (6H - (x + x')) \le \cdots$ on the positive side (and symmetrically on the negative side), forming two alternating series with monotonically decreasing magnitudes whose first negative terms are at distance $\ge 2H - H = H = R$. Hence each alternating tail is $\ge -1/R$, giving (43). $\square$

---

### Lemma 4.3 (Boundary-condition mutual-information bound)

*Fix $a, b > 0$ and $d > \sigma$. Let $\Omega_A = \Lambda_A + \overline{B(0, \sigma/2)}$, $\Omega_B = \Lambda_B + \overline{B(0, \sigma/2)}$, and $K = \Omega_A \cup \Omega_B$. Let $R = H = L + 2 \sigma^{1/4} L^{3/4}$ and $\delta_L = \sigma^{1/4} L^{3/4} - \sigma/2$. Then there exist constants $C_1, L_1$ (depending only on $a, b, d, \sigma$) such that for all $L \ge L_1$,*
$$
I_{\mathbb{R}^3}(K; \partial \mathcal{B}_{R, H}) \le C_1 \Bigl(\frac{L}{\sigma}\Bigr)^{1/2}\log\frac{L}{\sigma}, \qquad I_{\mathcal{P}_{R, H}}(K; \Sigma_{\mathrm{seam}}) \le C_1 \Bigl(\frac{L}{\sigma}\Bigr)^{1/2}\log\frac{L}{\sigma}.
\tag{44}
$$
*Moreover, for fixed $a, b, \sigma$, the bound for $I_{\mathbb{R}^3}(\Omega_B; \partial \mathcal{B}_{R, H})$ holds uniformly for all $r$ in any compact interval $[d_-, d_+] \subset (\sigma, \infty)$.*

**Proof.** Let $(D, \Sigma)$ denote either $(\mathbb{R}^3, \mathbb{R}^3 \setminus \mathcal{B}_{R, H})$ or $(\mathcal{P}_{R, H}, \Sigma_{\mathrm{seam}})$, and set $T = \Pi_K \Pi_\Sigma$ in $\mathcal{H}(D)$. By Lemma 4.1(b), it suffices to bound $1 - \|T\|^2$ from below and $\operatorname{Tr}(T^* T)$ from above.

*Step 1: Lower bound on $1 - \|T\|^2$ via an explicit two-dimensional subharmonic barrier.* Let $u \in \mathcal{H}_K(D)$ be any eigenfunction of $T^* T = \Pi_K \Pi_\Sigma \Pi_K$ with eigenvalue $\lambda \in (0, 1]$, and put $v = \Pi_\Sigma u$. Since $v$ is harmonic on $\mathcal{B}_{R, H} \supset K$ and $u|_K = \lambda^{-1} v|_K$, $u$ is smooth on $K$, harmonic on $D \setminus K$, and attains $M := \max_{\partial K} |u| > 0$. Let $w_K$ be the equilibrium potential of $K$ in $D$ ($w_K = 1$ on $K$, $\Delta w_K = 0$ on $D \setminus K$, $w_K = 0$ at $\infty$ for $D = \mathbb{R}^3$ or on $\{x = \pm H\}$ for $D = \mathcal{P}_{R, H}$). By the maximum principle on $D \setminus K$, $|u| \le M w_K$ on $D \setminus K$, so $|v| = |u| \le M \sup_{\partial \mathcal{B}_{R, H} \cap \Sigma} w_K$ on $\partial \mathcal{B}_{R, H}$ (noting $v = 0$ on $\{x = \pm H\}$ when $D = \mathcal{P}_{R, H}$). By the maximum principle for $v$ on $\mathcal{B}_{R, H}$, $\lambda M = \max_K |v| \le M \sup_{\partial \mathcal{B}_{R, H} \cap \Sigma} w_K$, hence
$$
\|T\|^2 \le \sup_{z \in \partial \mathcal{B}_{R, H} \cap \Sigma} w_K(z).
\tag{45}
$$
Put $x_c = \frac{d + b - a}{2}$, $W_x = \frac{a + b + d + \sigma}{2}$, $\tilde x = x - x_c$, and consider for $L$ large enough that $\delta_L \ge 5 W_x$ and $H \ge 8 W_x$ the two-dimensional function
$$
g(\tilde x, u) := \operatorname{Re}\sqrt{\delta_L^2 - (u + i\tilde x)^2} = \sqrt{\frac{\sqrt{(u^2 - \delta_L^2 + \tilde x^2)^2 + 4\delta_L^2 \tilde x^2} - (u^2 - \delta_L^2 - \tilde x^2)}{2}}.
$$
This function is continuous on $\mathbb{R}^2$, non-negative everywhere, even in both $\tilde x$ and $u$, and harmonic on $\mathbb{R}^2 \setminus \{\tilde x = 0, |u| \ge \delta_L\}$. Since $g \ge 0$ everywhere and $g = 0$ on the branch cut $\{\tilde x = 0, |u| \ge \delta_L\}$, the sub-mean-value property holds at every point of the branch cut as well, so $g$ is subharmonic on all of $\mathbb{R}^2$. Writing $s = u^2$, $A = s - \delta_L^2 + \tilde x^2$, and $\Delta_0 = \sqrt{A^2 + 4\delta_L^2 \tilde x^2} > |A|$ (for $\tilde x \ne 0$), we have $2 g^2 = \Delta_0 - A + 2\tilde x^2$, hence $\frac{\partial (2g^2)}{\partial s} = \frac{A}{\Delta_0} - 1 < 0$ strictly for all $u > 0, \tilde x \ne 0$. Thus $g(\tilde x, u)$ is strictly decreasing in $|u|$ for fixed $\tilde x \ne 0$. Consequently, identifying $u = y_1 - R/2 \in [-R/2, R/2]$ on $\mathbb{T}_R$, the periodic extension of $g(\tilde x, y_1 - R/2)$ reaches its minimum along the period seam $u = \pm R/2$ (positive jump in $\partial_u g$), so it is subharmonic on all of $\mathcal{P}_{R, H} \setminus K$.

For every point in $K$, we have $|\tilde x| \le W_x$ and $|u| \ge \delta_L$. Using $\sqrt{X^2 + Y^2} \le |X| + |Y|$ with $X = u^2 - \delta_L^2 + \tilde x^2 \ge 0$ and $Y = 2\delta_L |\tilde x|$ gives $2 g(\tilde x, u)^2 \le 2\tilde x^2 + 2\delta_L |\tilde x|$, so $g \le \sqrt{W_x^2 + \delta_L W_x}$ on $K$. Along the entire face $u = 0$ ($y_1 = R/2$), $g(\tilde x, 0) = \sqrt{\delta_L^2 + \tilde x^2} \ge \delta_L$.

In $D = \mathcal{P}_{R, H}$, on $\{x = \pm H\}$ we have $g(\tilde x, u) \le \sqrt{\delta_L^2 + (R/2)^2 + (2H)^2} \le 3 H$. Hence $h(\tilde x, u) := 1 - \frac{1}{3H}\max(0, g(\tilde x, u) - \sqrt{W_x^2 + \delta_L W_x})$ is superharmonic on $\mathcal{P}_{R, H} \setminus K$, satisfies $h = 1 = w_K$ on $K$, and satisfies $h \ge 0 = w_K$ on $\{x = \pm H\}$. By the maximum principle, $w_K \le h$ on $\mathcal{P}_{R, H} \setminus K$. Since $\delta_L \ge 5 W_x$ implies $\sqrt{W_x^2 + \delta_L W_x} \le \delta_L / 2$, evaluating at $u = 0$ (and symmetrically in $y_2$) gives $w_K \le 1 - \frac{\delta_L}{6 H}$ on $\Sigma_{\mathrm{seam}}$.

In $D = \mathbb{R}^3$, let $D_{\mathrm{big}} = (-2H, 2H) \times (-2R, 2R)^2$. For large $L$, $K \subset B(0, R)$ and $\partial D_{\mathrm{big}}$ lies outside $B(0, 2R)$, so comparison with the ball equilibrium potential $R/|r|$ gives $w_K \le 1/2$ on $\partial D_{\mathrm{big}}$. On $D_{\mathrm{big}}$, $g(\tilde x, u) \le 6 H$ (shifting $u = y_1 - R/2$ for the face $y_1 = R/2$, $u = y_1 + R/2$ for $y_1 = -R/2$, and symmetrically in $y_2$), so $h_2(\tilde x, u) := 1 - \frac{1}{12 H}\max(0, g(\tilde x, u) - \sqrt{W_x^2 + \delta_L W_x})$ is superharmonic on $D_{\mathrm{big}} \setminus K$, equals $1$ on $K$, and is $\ge 1/2 \ge w_K$ on $\partial D_{\mathrm{big}}$. Hence on the side faces $|y_1| = R/2$ or $|y_2| = R/2$, $w_K \le 1 - \frac{\delta_L}{24 H}$, while on the top/bottom faces $|x| = H$ we have $g(\pm H - x_c, u) \ge H/2$ and $w_K \le 1 - \frac{1}{48}$. Thus in both cases,
$$
1 - \|T\|^2 \ge \frac{\delta_L}{24 R}.
\tag{46}
$$

*Step 2: Upper bound on $\operatorname{Tr}(T^* T)$ via Caccioppoli's identity.* Let $\{u_j\}_{j \ge 1}$ be an orthonormal basis of $\mathcal{H}_K(D)$. Choose a piecewise-linear cutoff $\zeta \in W^{1,\infty}(D)$ equal to $1$ on $\Sigma$ and $0$ on the $\frac{1}{2}\delta_L$-neighborhood of $K$: specifically, let $\chi_1(t) = 0$ for $|t| \le \frac{L+\sigma}{2} + \frac{\delta_L}{2}$ and $\chi_1(t) = 1$ for $|t| \ge R/2$ with $|\chi_1'| \le 2/\delta_L$; for $D = \mathcal{P}_{R, H}$ set $\zeta(y) = 1 - (1 - \chi_1(y_1))(1 - \chi_1(y_2))$, and for $D = \mathbb{R}^3$ set $\zeta(x, y) = 1 - (1 - \chi_x(x))(1 - \chi_1(y_1))(1 - \chi_1(y_2))$ where $\chi_x(x) = 0$ for $|x| \le H/2$ and $1$ for $|x| \ge H$ with $|\chi_x'| \le 2/H$. Since $\Pi_\Sigma u_j$ minimizes Dirichlet energy among functions agreeing with $u_j$ on $\Sigma$, and $\Delta u_j = 0$ on $\operatorname{supp}(\zeta) \subset D \setminus K$, integration by parts gives the Caccioppoli identity
$$
\|\Pi_\Sigma u_j\|_{\mathcal{H}(D)}^2 \le \|\zeta u_j\|_{\mathcal{H}(D)}^2 = \frac{1}{4\pi}\int_D \bigl(|\nabla\zeta|^2 u_j^2 + \operatorname{div}(\zeta^2 u_j \nabla u_j)\bigr)\, dr = \frac{1}{4\pi}\int_D |\nabla\zeta|^2 u_j(r)^2\, dr.
$$
(For $D = \mathbb{R}^3$, $u_j(r) = O(|r|^{-1})$ and $|\nabla u_j(r)| = O(|r|^{-2})$ at $\infty$, so the boundary flux at infinity vanishes; for $D = \mathcal{P}_{R, H}$, $u_j = 0$ on $\{x = \pm H\}$.) Summing over $j$ gives the reproducing kernel on the diagonal: for every $r \in D \setminus K$, letting $w_r = \Pi_K G_D(\cdot, r)$,
$$
\sum_{j=1}^\infty u_j(r)^2 = \|w_r\|_{\mathcal{H}(D)}^2 = w_r(r) \le \sup_{z \in K} G_D(r, z) \le \frac{1}{\operatorname{dist}(r, K)} + \frac{C_G}{R}\mathbf{1}_{D = \mathcal{P}_{R, H}},
$$
by the maximum principle and (42). On the four side shells of $\operatorname{supp}(\nabla\zeta)$ (each of lateral length $R$, thickness $\delta_L/2$, height $2H$, with $|\nabla\zeta|^2 \le 8/\delta_L^2$), we have $\operatorname{dist}(r, K) \ge \max(\delta_L/2, |x| - W_x)$, so integrating over $x \in [-H, H]$ yields
$$
\int_{\text{side shells}} |\nabla\zeta|^2 \Bigl(\frac{1}{\operatorname{dist}(r, K)} + \frac{C_G}{R}\Bigr)\, dr \le C \frac{R}{\delta_L} \Bigl(\log\frac{R}{\delta_L} + C_G\Bigr).
$$
For $D = \mathbb{R}^3$, the two top/bottom shells $|x| \in [H/2, H]$ (volume $H R^2$, $|\nabla\zeta|^2 \le 4/H^2$, $\operatorname{dist}(r, K) \ge H/4$) contribute at most $O(R^2 / H^2) = O(1)$. Hence $\operatorname{Tr}(T^* T) \le C' \frac{R}{\delta_L}\log\frac{R}{\delta_L}$. Combining this with (46) in Lemma 4.1(b) gives $I \le C'' \frac{R^2}{\delta_L^2}\log\frac{R}{\delta_L} \le C_1 (L/\sigma)^{1/2}\log(L/\sigma)$. All estimates depend on $r$ only through $W_x$, giving the uniformity statement for $\Omega_B$. $\square$

---

### Proposition 4.4 (Reduction to $\mathcal{P}_{R, H}$ and sharp Casimir upper bound)

*Assume (4) and fix $a, b > 0$, $d > \sigma$, and $(\mu_A, \mu_B) \in B$. Define the periodic slabs $\Lambda_A^{\mathrm{per}} = [-a, 0] \times \mathbb{T}_R^2$ and $\Lambda_B^{\mathrm{per}} = [d, d + b] \times \mathbb{T}_R^2$ inside $\mathcal{P}_{R, H}$ ($R = H = L + 2\sigma^{1/4} L^{3/4}$), and let $\Xi_{\mathcal{P}}(a, b; d) = \mathbb{E}_{\gamma_{\mathcal{P}_{R, H}}}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}(\phi_\eta)\mathcal{Z}_{\Lambda_B^{\mathrm{per}}}(\phi_\eta)]$ (with fixed $\mathbb{R}^3$ self-energy $C_{\mathrm{ref}} = \frac{12}{5\sigma}$ in $\tilde z_A, \tilde z_B$), and $\Xi_{\mathcal{P}}^A$, $\Xi_{\mathcal{P}}^B$ for the isolated periodic slabs. Then:*

*(a) As $L \to \infty$,*
$$
\Delta g(\mu_A, \mu_B; d) = \lim_{L \to \infty} \frac{1}{R^2}\log \frac{\Xi_{\mathcal{P}}(a, b; d)}{\Xi_{\mathcal{P}}^A\,\Xi_{\mathcal{P}}^B}.
\tag{47}
$$

*(b) For all $a, b > 0$, $d > \sigma$, and $(\mu_A, \mu_B) \in B$,*
$$
\Delta g(\mu_A, \mu_B; d) \le \frac{\zeta(3)}{16\pi (d - \sigma)^2}.
\tag{48}
$$

**Proof.** Keep the fixed functional $\mathcal{F}(\phi_\eta) := \mathcal{Z}_{\Lambda_A}(\phi_\eta)\mathcal{Z}_{\Lambda_B}(\phi_\eta) > 0$ (supported on $K = \Omega_A \cup \Omega_B$) and compare $\Xi^{\mathbb{R}^3} = \mathbb{E}_{\gamma_{\mathbb{R}^3}}[\mathcal{F}]$, $\Xi^{\mathcal{B}} = \mathbb{E}_{\gamma_{\mathcal{B}_{R, H}}}[\mathcal{F}]$, and $\Xi^{\mathcal{P}, \mathrm{cut}} = \mathbb{E}_{\gamma_{\mathcal{P}_{R, H}}}[\mathcal{F}]$. Since $\mathcal{B}_{R, H} \subset \mathbb{R}^3$ and $\mathcal{B}_{R, H} \subset \mathcal{P}_{R, H}$, Dirichlet domain monotonicity gives $G_{\mathcal{B}} \le G_{\mathbb{R}^3}$ and $G_{\mathcal{B}} \le G_{\mathcal{P}}$ as positive-definite kernels on $K \times K$. Expanding (11) term by term immediately implies $\Xi^{\mathbb{R}^3} \le \Xi^{\mathcal{B}}$ and $\Xi^{\mathcal{P}, \mathrm{cut}} \le \Xi^{\mathcal{B}}$. Conversely, conditioning $\phi_\eta|_K$ under $\gamma_{\mathbb{R}^3}$ (resp. $\gamma_{\mathcal{P}_{R, H}}$) on $\phi|_{\partial\mathcal{B}_{R, H}} = 0$ (resp. $\phi|_{\Sigma_{\mathrm{seam}}} = 0$) yields $\gamma_{\mathcal{B}_{R, H}}$ on $K$, so the Radon--Nikodym bound (38) applied to $\mathcal{F} > 0$ gives
$$
\Xi^{\mathcal{B}} \le e^{I_{\mathbb{R}^3}(K; \partial \mathcal{B}_{R, H})}\,\Xi^{\mathbb{R}^3}, \qquad \Xi^{\mathcal{B}} \le e^{I_{\mathcal{P}_{R, H}}(K; \Sigma_{\mathrm{seam}})}\,\Xi^{\mathcal{P}, \mathrm{cut}}.
$$
By Lemma 4.3, both exponents are $O((L/\sigma)^{1/2}\log(L/\sigma)) = o(L^2/\sigma^2)$. Next, replacing $\Lambda_A, \Lambda_B$ by $\Lambda_A^{\mathrm{per}}, \Lambda_B^{\mathrm{per}}$ adds collars of total volume $(a + b)(R^2 - L^2) = O((a + b)\sigma^{1/4} L^{7/4})$, which by Lemma 2.2(b) shifts $\log \Xi^{\mathcal{P}, \mathrm{cut}}$ by at most $C(a + b) \rho \sigma^{1/4} L^{7/4} = o(L^2)$. Applying the same sandwich to the isolated slabs $\Lambda_A$ and $\Lambda_B$ and using $R^2 / L^2 \to 1$ proves (47).

For (b), let $x_A = \sigma/2$, $x_B = d - \sigma/2$, and $d' = x_B - x_A = d - \sigma > 0$. Inside $\mathcal{P}_{R, H}$, $\Omega_A^{\mathrm{per}} \subset \{x \le x_A\}$ and $\Omega_B^{\mathrm{per}} \subset \{x \ge x_B\}$, so by the Markov property of the Dirichlet GFF across the planes $\{x = x_A\}$ and $\{x = x_B\}$, the cross-operator $T$ between $\mathcal{H}_{\Omega_B^{\mathrm{per}}}$ and $\mathcal{H}_{\Omega_A^{\mathrm{per}}}$ is dominated (as in Lemma 4.1(b)) by the cross-operator between the planes $\{x = x_A\}$ and $\{x = x_B\}$, which is exactly diagonalized in the Fourier basis $\{e_k\}_{k \in \Lambda_R^*}$ with squared singular values
$$
\alpha_k^2 := \frac{\widehat G(x_A, x_B; k)^2}{\widehat G(x_A, x_A; k)\,\widehat G(x_B, x_B; k)} = \frac{\sinh(|k|(H - x_B))\sinh(|k|(H + x_A))}{\sinh(|k|(H - x_A))\sinh(|k|(H + x_B))} \quad (k \ne 0),
\tag{49}
$$
and $\alpha_0^2 = \frac{(H - x_B)(H + x_A)}{(H - x_A)(H + x_B)} \le 1 - \frac{d'}{H}$. For every $0 < u \le v$, $\frac{\sinh u}{\sinh v} = e^{u - v}\frac{1 - e^{-2u}}{1 - e^{-2v}} \le e^{u - v}$; applying this to both factors of (49) gives $\alpha_k^2 \le e^{-2|k| d'}$ for all $k \ne 0$. Hence Lemma 4.1(a) gives
$$
\frac{1}{R^2}\log \frac{\Xi_{\mathcal{P}}(a, b; d)}{\Xi_{\mathcal{P}}^A\,\Xi_{\mathcal{P}}^B} \le -\frac{1}{2 R^2}\sum_{k \in \Lambda_R^*} \log(1 - \alpha_k^2) \le \frac{1}{2 R^2}\log\frac{R}{d'} - \frac{1}{2 R^2}\sum_{k \in \Lambda_R^* \setminus \{0\}} \log\bigl(1 - e^{-2|k| d'}\bigr).
\tag{50}
$$
As $R \to \infty$, the first term vanishes and the Riemann sum converges to
$$
-\frac{1}{2}\int_{\mathbb{R}^2} \frac{d^2 k}{(2\pi)^2} \log\bigl(1 - e^{-2|k| d'}\bigr) = \frac{1}{4\pi}\sum_{n=1}^\infty \frac{1}{n}\int_0^\infty r e^{-2 n r d'}\, dr = \frac{1}{16\pi (d')^2}\sum_{n=1}^\infty \frac{1}{n^3} = \frac{\zeta(3)}{16\pi (d - \sigma)^2},
\tag{51}
$$
proving (48). $\square$

---

## 5. Sharp lower bound via boundary-field Jensen, configuration-dependent GNZ, Schur positivity, and pigeonhole scale selection

Throughout this section we work inside $\mathcal{P}_{R, H}$ with $R = H \ge 4(a + b + d + \sigma)$. By (11) and Lemma 4.2, the isolated periodic slab $A$ partition function $\Xi_{\mathcal{P}}^A = \mathbb{E}_{\gamma_{\mathcal{P}_{R, H}}}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}(\phi_\eta)]$ (with $C_{\mathrm{ref}} = \frac{12}{5\sigma}$) is identically the grand-canonical partition function of the hard-core Coulomb gas on $\Lambda_A^{\mathrm{per}}$ with pair interaction $G_{\mathcal{P}_{R, H}}$ and $y$-independent activity $z_{\mathcal{P}}(x) := z_A e^{-\frac{\beta}{2} h_{\mathcal{P}}(x, x)}$. Let $P_{0, R}$ denote this grand-canonical probability measure on $\Lambda_A^{\mathrm{per}}$ (which is $\mathbb{T}_R^2$-translation invariant).

### Lemma 5.1 (Boundary-field Jensen inequality on $\mathcal{P}_{R, H}$)

*Put $x_A = \sigma/2$, $x_B = d - \sigma/2$, $d' = d - \sigma$, $a_k = \widehat G(x_A, x_A; k)$, $b_k = \widehat G(x_B, x_B; k)$, and define for each real Fourier mode $e_k$ ($k \in \Lambda_R^*$)*
$$
\hat Q_A(k) := \sum_{j \in \omega_A} q_j\,\frac{\widehat G(x_j, x_A; k)}{a_k}\, e_k(y_j), \qquad \lambda_A(k) := 1 - \beta a_k\,\mathbb{E}_{P_{0, R}}\bigl[\hat Q_A(k)^2\bigr],
\tag{52}
$$
*and analogously $\hat Q_B(k)$, $\lambda_B(k)$ for the isolated slab $B$ on $\Lambda_B^{\mathrm{per}}$. Then $\lambda_A(k), \lambda_B(k) \in [0, 1]$, and*
$$
\frac{1}{R^2}\log \frac{\Xi_{\mathcal{P}}(a, b; d)}{\Xi_{\mathcal{P}}^A\,\Xi_{\mathcal{P}}^B} \ge -\frac{1}{2 R^2}\sum_{k \in \Lambda_R^*} \log(1 - \alpha_k^2) - \frac{1}{2 R^2}\sum_{k \in \Lambda_R^*} \frac{\alpha_k^2}{1 - \alpha_k^2}\bigl(\lambda_A(k) + \lambda_B(k)\bigr).
\tag{53}
$$
*Moreover, for every $k \ne 0$,*
$$
1 - \alpha_k^2 = \frac{\sinh(2|k|H)\sinh(|k|d')}{\sinh(|k|(H - x_A))\sinh(|k|(H + x_B))},
\tag{54}
$$
*and the contribution of all modes with $|k| < 10/R$ to the second sum in (53) is at most $\frac{9 e^{10}}{R d'}$.*

**Proof.** Let $u_k = \langle \phi|_{\{x = x_A\}}, e_k\rangle_{L^2(\mathbb{T}_R^2)}$ and $v_k = \langle \phi|_{\{x = x_B\}}, e_k\rangle_{L^2(\mathbb{T}_R^2)}$ be the boundary-field mode coordinates under $\gamma_{\mathcal{P}_{R, H}}$. Across distinct modes $k$, the pairs $(u_k, v_k)$ are independent centered bivariate Gaussians with covariance $\bigl(\begin{smallmatrix} a_k & c_k \\ c_k & b_k \end{smallmatrix}\bigr)$, $c_k = \widehat G(x_A, x_B; k)$, and correlation squared $\alpha_k^2 = c_k^2 / (a_k b_k) \le e^{-2|k|d'}$. Since $\sum_k \alpha_k^2 < \infty$, the joint Gaussian law $\gamma_{AB}$ of $(u, v)$ is mutually absolutely continuous with the product marginal law $\gamma_A \otimes \gamma_B$, with exact Radon--Nikodym derivative
$$
\frac{d\gamma_{AB}}{d(\gamma_A \otimes \gamma_B)}(u, v) = \prod_{k \in \Lambda_R^*} (1 - \alpha_k^2)^{-1/2} \exp\Bigl(-\frac{1}{2}\sum_k \frac{\alpha_k^2}{1 - \alpha_k^2}\Bigl(\frac{u_k^2}{a_k} + \frac{v_k^2}{b_k}\Bigr) + \sum_k \frac{\alpha_k}{1 - \alpha_k^2}\frac{u_k v_k}{\sqrt{a_k b_k}}\Bigr).
$$
By the Markov property of $\gamma_{\mathcal{P}_{R, H}}$, conditioned on $(u, v)$ the fields on $\{x \le x_A\}$ and $\{x \ge x_B\}$ are independent, so $F_A(u) := \mathbb{E}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}(\phi_\eta) \mid u, v] = \mathbb{E}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}(\phi_\eta) \mid u] > 0$ and $F_B(v) := \mathbb{E}[\mathcal{Z}_{\Lambda_B^{\mathrm{per}}}(\phi_\eta) \mid v] > 0$. Defining the probability measures $d\nu_A(u) = (\Xi_{\mathcal{P}}^A)^{-1} F_A(u)\, d\gamma_A(u)$ and $d\nu_B(v) = (\Xi_{\mathcal{P}}^B)^{-1} F_B(v)\, d\gamma_B(v)$, we have $\frac{\Xi_{\mathcal{P}}(a,b;d)}{\Xi_{\mathcal{P}}^A \Xi_{\mathcal{P}}^B} = \mathbb{E}_{\nu_A \otimes \nu_B}[\frac{d\gamma_{AB}}{d(\gamma_A \otimes \gamma_B)}]$. By symmetry $\phi \mapsto -\phi$, $\mathbb{E}_{\nu_A}[u_k] = \mathbb{E}_{\nu_B}[v_k] = 0$, so Jensen's inequality gives (53) with $\lambda_A(k) = \mathbb{E}_{\nu_A}[u_k^2] / a_k \ge 0$ and $\lambda_B(k) = \mathbb{E}_{\nu_B}[v_k^2] / b_k \ge 0$.

To identify $\lambda_A(k)$ in charge space, differentiate $\log \mathbb{E}_{\gamma_{\mathcal{P}_{R, H}}}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}(\phi_\eta) e^{t u_k}]$ twice at $t = 0$. Expanding $\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}$ in charge space, for every $r_j = (x_j, y_j) \in \Lambda_A^{\mathrm{per}}$ we have $x_j \le 0$ and $x_A = \sigma/2$, so $r \mapsto \widehat G(x, x_A; k) e_k(y)$ is harmonic on $B(r_j, \sigma/2) \subset \{x < x_A\}$. By the mean-value property, $\mathbb{E}_{\gamma_{\mathcal{P}_{R, H}}}[\phi_\eta(r_j) u_k] = \widehat G(x_j, x_A; k) e_k(y_j)$ identically. Completing the square in the Gaussian expectation therefore yields $\mathbb{E}_{\nu_A}[u_k^2] = a_k - \beta\,\mathbb{E}_{P_{0, R}}[(\sum_j q_j \widehat G(x_j, x_A; k) e_k(y_j))^2]$, dividing by $a_k$ gives (52), and $\hat Q_A(k)^2 \ge 0$ implies $\lambda_A(k) \le 1$.

Identity (54) follows from $2\sinh A \sinh B = \cosh(A+B) - \cosh(A-B)$ applied to the numerator $\sinh(|k|(H-x_A))\sinh(|k|(H+x_B)) - \sinh(|k|(H-x_B))\sinh(|k|(H+x_A))$ (certified in Check 7). There are at most $9$ modes $k = \frac{2\pi}{R} m \in \Lambda_R^*$ with $|k| < 10/R$ (since $|m|^2 < (5/\pi)^2 < 3$, so $m \in \{-1, 0, 1\}^2$). For $k = 0$, $1 - \alpha_0^2 \ge d'/H$; for $0 < |k| < 10/R$ (with $H = R \ge 4(d + \sigma)$), $H + x_B \le 2H$ and $H - x_A \le H$ give via (54):
$$
1 - \alpha_k^2 \ge \frac{\sinh(|k|d')}{\sinh(|k|H)} \ge \frac{|k| d'}{e^{10} |k| H} = \frac{d'}{e^{10} R}.
$$
Using $\lambda_A(k) + \lambda_B(k) \le 2$ and summing over these $\le 9$ modes yields at most $\frac{9 e^{10}}{R d'}$. $\square$

---

### Lemma 5.2 (Configuration-dependent GNZ identities and Schur-product cancellation)

*Under the grand-canonical measure $P_{0, R}$ on $\Lambda_A^{\mathrm{per}}$, abbreviate*
$$
\hat\xi(\omega; r) := 2 z_{\mathcal{P}}(x)\,\mathbf{1}_{\mathrm{HC}}(r; \omega)\cosh(\beta V_\omega(r)), \qquad \hat\zeta(\omega; r) := -2 z_{\mathcal{P}}(x)\,\mathbf{1}_{\mathrm{HC}}(r; \omega)\sinh(\beta V_\omega(r)).
\tag{55}
$$

*(a) Let $\psi(\omega; r)$ be any bounded measurable function depending on the configuration $\omega$ only through its particle positions (independent of the charges $q_j$), and define*
$$
F_\psi(\omega) := \sum_{i \in \omega} q_i\,\psi(\omega \setminus \{i\}; r_i) - \int_{\Lambda_A^{\mathrm{per}}} \psi(\omega; r)\,\hat\zeta(\omega; r)\, dr.
\tag{56}
$$
*Then for every deterministic bounded measurable $h : \Lambda_A^{\mathrm{per}} \to \mathbb{R}$, with $Q(\omega) = \sum_{j \in \omega} q_j h(r_j)$,*
$$
\mathbb{E}_{P_{0, R}}\bigl[F_\psi(\omega)\, Q(\omega)\bigr] = \int_{\Lambda_A^{\mathrm{per}}} h(r)\,\mathbb{E}_{P_{0, R}}\bigl[\psi(\omega; r)\,\hat\xi(\omega; r)\bigr]\, dr.
\tag{57}
$$
*Moreover, writing $\psi_1 = \psi(\omega; r_1)$, $\psi_2 = \psi(\omega; r_2)$, $\Delta_2 \psi_1 = \psi(\omega \cup \{r_2\}; r_1) - \psi(\omega; r_1)$, $\Delta_1 \psi_2 = \psi(\omega \cup \{r_1\}; r_2) - \psi(\omega; r_2)$, and $G = G_{\mathcal{P}_{R, H}}(r_1, r_2)$,*
$$
\begin{aligned}
\mathbb{E}_{P_{0, R}}\bigl[F_\psi(\omega)^2\bigr] &= \int \mathbb{E}\bigl[\psi_1^2 \hat\xi_1\bigr]\, dr_1 + \iint_{|r_1 - r_2|_{\mathbb{T}} < \sigma} \mathbb{E}\bigl[\psi_1 \psi_2 \hat\zeta_1 \hat\zeta_2\bigr]\, dr_1\, dr_2 \\
&\quad + \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \mathbb{E}\Bigl[\psi_1 \psi_2 \bigl(\hat\xi_1 \hat\xi_2 \sinh(\beta G) - \hat\zeta_1 \hat\zeta_2(\cosh(\beta G) - 1)\bigr)\Bigr]\, dr_1\, dr_2 \\
&\quad + \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \mathbb{E}\Bigl[(\Delta_2 \psi_1)(\Delta_1 \psi_2)\bigl(\hat\zeta_1 \hat\zeta_2 \cosh(\beta G) - \hat\xi_1 \hat\xi_2 \sinh(\beta G)\bigr)\Bigr]\, dr_1\, dr_2.
\end{aligned}
\tag{58}
$$

*(b) For every deterministic bounded measurable $\phi : \Lambda_A^{\mathrm{per}} \to \mathbb{R}$, setting $G_\phi(\omega) := \sum_{i \in \omega} \phi(r_i) - \int \phi(r)\,\hat\xi(\omega; r)\, dr$,*
$$
\begin{aligned}
\mathbb{E}_{P_{0, R}}\bigl[G_\phi(\omega)^2\bigr] &= \int \phi(r_1)^2\,\mathbb{E}\bigl[\hat\xi_1\bigr]\, dr_1 + \iint_{|r_1 - r_2|_{\mathbb{T}} < \sigma} \phi(r_1)\phi(r_2)\,\mathbb{E}\bigl[\hat\xi_1 \hat\xi_2\bigr]\, dr_1\, dr_2 \\
&\quad + \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \phi(r_1)\phi(r_2)\,\mathbb{E}\Bigl[-\hat\xi_1 \hat\xi_2(\cosh(\beta G) - 1) + \hat\zeta_1 \hat\zeta_2 \sinh(\beta G)\Bigr]\, dr_1\, dr_2.
\end{aligned}
\tag{59}
$$

*(c) (Schur-product positivity.) For every bounded measurable function $h : \Lambda_A^{\mathrm{per}} \to \mathbb{R}$,*
$$
\iint_{(\Lambda_A^{\mathrm{per}})^2} G_{\mathcal{P}_{R, H}}(r_1, r_2)^2\, h(r_1) h(r_2)\, dr_1\, dr_2 \ge 0.
\tag{60}
$$

**Proof.** Since $P_{0, R}$ is a finite-volume grand-canonical point process, re-indexing $N \mapsto N + 1$ (resp. $N \mapsto N + 2$) yields the one- and two-point GNZ identities:
$$
\mathbb{E}\Bigl[\sum_{i \in \omega} H(\omega \setminus \{i\}; r_i, q_i)\Bigr] = \sum_{q = \pm 1} \int \mathbb{E}\bigl[H(\omega; r, q)\, z_{\mathcal{P}}(x)\mathbf{1}_{\mathrm{HC}}(r; \omega) e^{-\beta q V_\omega(r)}\bigr]\, dr,
$$
$$
\mathbb{E}\Bigl[\sum_{i \ne j \in \omega} H(\omega \setminus \{i, j\}; r_i, q_i, r_j, q_j)\Bigr] = \sum_{q_1, q_2 = \pm 1} \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \mathbb{E}\bigl[H(\omega; r_1, q_1, r_2, q_2)\, z_{\mathcal{P}}(x_1) z_{\mathcal{P}}(x_2)\mathbf{1}_1\mathbf{1}_2 e^{-\beta(q_1 V_1 + q_2 V_2) - \beta q_1 q_2 G}\bigr]\, dr_1\, dr_2.
$$
Note that $\sum_{q = \pm 1} z_{\mathcal{P}}(x)\mathbf{1}_{\mathrm{HC}}(r;\omega) e^{-\beta q V_\omega(r)} = \hat\xi(\omega; r)$ and $\sum_{q = \pm 1} q\, z_{\mathcal{P}}(x)\mathbf{1}_{\mathrm{HC}}(r;\omega) e^{-\beta q V_\omega(r)} = \hat\zeta(\omega; r)$.

For (57), write $Q(\omega) = q_i h(r_i) + Q(\omega \setminus \{i\})$ inside $\sum_{i \in \omega} q_i \psi(\omega \setminus \{i\}; r_i) Q(\omega)$. Applying one-point GNZ gives $\int h(r)\mathbb{E}[\psi\hat\xi]\, dr + \int \mathbb{E}[\psi(\omega; r) Q(\omega) \hat\zeta(\omega; r)]\, dr$; the second term cancels $-\mathbb{E}[Q \int \psi\hat\zeta]$ identically.

For (58), write $F_\psi = A - B$ with $A = \sum_{i \in \omega} q_i \psi(\omega \setminus \{i\}; r_i)$ and $B = \int \psi(\omega; r)\hat\zeta(\omega; r)\, dr$, so $\mathbb{E}[F_\psi^2] = \mathbb{E}[A^2] - 2\mathbb{E}[AB] + \mathbb{E}[B^2]$. Expanding $A^2$ into $i = j$ and $i \ne j$ and applying one- and two-point GNZ, the charge sum in the $i \ne j$ term is
$$
\sum_{q_1, q_2 = \pm 1} q_1 q_2\, e^{-\beta(q_1 V_1 + q_2 V_2) - \beta q_1 q_2 G} = 4\sinh(\beta V_1)\sinh(\beta V_2)\cosh(\beta G) - 4\cosh(\beta V_1)\cosh(\beta V_2)\sinh(\beta G),
$$
so multiplying by $z_{\mathcal{P}}(x_1) z_{\mathcal{P}}(x_2)\mathbf{1}_1\mathbf{1}_2$ produces $X_{12} := \hat\zeta_1 \hat\zeta_2 \cosh(\beta G) - \hat\xi_1 \hat\xi_2 \sinh(\beta G)$ (which is symmetric in $(r_1, r_2)$) times $(\psi_1 + \Delta_2 \psi_1)(\psi_2 + \Delta_1 \psi_2)$. Next, in $\mathbb{E}[AB]$, one-point GNZ inserts $(r_1, q_1)$ into $B$, turning $\hat\zeta(\omega; r_2)$ into
$$
\hat\zeta(\omega \cup \{(r_1, q_1)\}; r_2) = \mathbf{1}_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma}\bigl(\hat\zeta_2 \cosh(\beta G) - q_1 \hat\xi_2 \sinh(\beta G)\bigr).
$$
Summing over $q_1 = \pm 1$ yields $\mathbb{E}[AB] = \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \mathbb{E}[\psi_1(\psi_2 + \Delta_1 \psi_2) X_{12}]\, dr_1\, dr_2$. By $r_1 \leftrightarrow r_2$ symmetry of $X_{12}$,
$$
(\psi_1 + \Delta_2 \psi_1)(\psi_2 + \Delta_1 \psi_2) - \psi_1(\psi_2 + \Delta_1 \psi_2) - \psi_2(\psi_1 + \Delta_2 \psi_1) = -\psi_1 \psi_2 + (\Delta_2 \psi_1)(\Delta_1 \psi_2);
$$
all terms linear in $\Delta\psi$ cancel identically. Adding $\mathbb{E}[B^2] = \iint \mathbb{E}[\psi_1 \psi_2 \hat\zeta_1 \hat\zeta_2]\, dr_1\, dr_2$ yields (58). Identity (59) follows analogously from $\sum_{q_1, q_2} e^{-\beta(q_1 V_1 + q_2 V_2) - \beta q_1 q_2 G} = 4\cosh(\beta V_1)\cosh(\beta V_2)\cosh(\beta G) - 4\sinh(\beta V_1)\sinh(\beta V_2)\sinh(\beta G)$ and $\hat\xi(\omega \cup \{(r_1, q_1)\}; r_2) = \mathbf{1}_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma}(\hat\xi_2 \cosh(\beta G) - q_1 \hat\zeta_2 \sinh(\beta G))$. Identities (57)--(59) are independently verified with zero error in exact rational arithmetic in `verify.py`, Check 6.

For (c), let $\{\varphi_n\}_{n \ge 1}$ and $\{\mu_n\}_{n \ge 1}$ ($\mu_n > 0$) be the $L^2(\mathcal{P}_{R, H})$-orthonormal Dirichlet eigenfunctions and eigenvalues of $-\Delta$ on $\mathcal{P}_{R, H}$, and let $p_t(r_1, r_2) = \sum_{n=1}^\infty e^{-t\mu_n} \varphi_n(r_1)\varphi_n(r_2)$ be the Dirichlet heat kernel. For every $\varepsilon > 0$, $G^{(\varepsilon)}(r_1, r_2) := 4\pi \int_\varepsilon^\infty p_t(r_1, r_2)\, dt$ increases monotonically to $G_{\mathcal{P}_{R, H}}(r_1, r_2)$ as $\varepsilon \downarrow 0$ and satisfies
$$
\iint \bigl(G^{(\varepsilon)}(r_1, r_2)\bigr)^2 h(r_1) h(r_2)\, dr_1\, dr_2 = (4\pi)^2 \int_\varepsilon^\infty \int_\varepsilon^\infty \sum_{m, n = 1}^\infty e^{-(t\mu_m + s\mu_n)}\Bigl(\int_{\Lambda_A^{\mathrm{per}}} h(r)\varphi_m(r)\varphi_n(r)\, dr\Bigr)^2 dt\, ds \ge 0.
$$
Since $0 \le (G^{(\varepsilon)})^2 \le G_{\mathcal{P}_{R, H}}^2 \in L^1((\Lambda_A^{\mathrm{per}})^2)$ (by (42), $G_{\mathcal{P}}^2 = O(|r_1 - r_2|^{-2})$ is integrable in three dimensions) and $h \in L^\infty$, dominated convergence as $\varepsilon \downarrow 0$ proves (60). $\square$

---

We now fix a depth layer $I_M \subseteq [-a, 0]$ of slab $A$:
- For Theorem 1 (fixed $a > 0$), take $I_M := [-a, 0]$ (so $|I_M| = a$).
- For Theorem 2 ($a \to \infty$), fix $M = M(\beta, \sigma, \rho) \ge \max\bigl(200\sigma,\, (28000 / \rho)^{1/3}\bigr)$ (independent of $a$) and take $I_M := [-M, 0]$ (so $|I_M| = M$, valid for all $a \ge 2M$).

Define the layer density integral $g_{0, M} := \int_{I_M} \rho_1(x)\, dx$. For all $R \ge 10 C_G \sigma$ (so $|h_{\mathcal{P}}(x, x)| \le C_G / R \le \frac{1}{10\sigma}$), Lemma 2.3(d) gives $g_{0, M} \in [\frac{19}{10}|I_M| z_A,\, \frac{21}{10}|I_M| z_A]$. For any scale $\ell > 0$ with $R \ge 10\ell$, define the periodized two-dimensional Gaussian kernel on $\mathbb{T}_R^2$:
$$
\chi_\ell(y) := \sum_{m \in \mathbb{Z}^2} g_\ell(y + m R), \qquad g_\ell(u) = \frac{1}{2\pi\ell^2} e^{-|u|^2 / (2\ell^2)},
\tag{61}
$$
which satisfies $\int_{\mathbb{T}_R^2} \chi_\ell(y)\, dy = 1$ and $\hat\chi_\ell(p) := \int_{\mathbb{T}_R^2} \chi_\ell(y) e^{-i p \cdot y}\, dy = e^{-\frac{1}{2}\ell^2 |p|^2}$ for all $p \in \Lambda_R^*$. Define the smoothed empirical surface density and its floored version:
$$
\bar\rho_\ell(\omega; y) := \sum_{j \in \omega} \mathbf{1}_{I_M}(x_j)\,\chi_\ell(y - y_j), \qquad \tilde\rho_\ell(\omega; y) := \max\Bigl(\frac{1}{40} g_{0, M},\, \bar\rho_\ell(\omega; y)\Bigr).
\tag{62}
$$

### Lemma 5.3 (Pigeonhole scale selection and uniform Chernoff lower tail)

*Assume (4) and $(\mu_A, \mu_B) \in B$, with $I_M$ as above. Fix any $\epsilon \in (0, 1)$, integers $J \ge 1$ and $M_0 \ge 2$, and an initial scale $\ell_1 \ge \max\bigl(100 |I_M|,\, 100\sigma,\, (|I_M| z_A)^{-1/2}\bigr)$ (choosing $\ell_1$ independent of $a$ in the Milestone 1 case $I_M = [-M, 0]$). Set $\ell_{j+1} = M_0 \ell_j$ for $j = 1, \dots, J$.*

*(a) (Pigeonhole telescoping.) There is a universal constant $C_{\mathrm{tel}} > 0$ (independent of $M, a, R, \mu, J, M_0, \ell_1$) such that for every $R \ge 10\ell_{J+1}$, there exists an index $j(R) \in \{1, \dots, J\}$ for which $\ell' := \ell_{j(R)}$ and $\ell := \ell_{j(R)+1} = M_0 \ell'$ satisfy*
$$
\mathbb{E}_{P_{0, R}}\Bigl[\bigl(\bar\rho_{\ell'}(\omega; 0) - \bar\rho_\ell(\omega; 0)\bigr)^2\Bigr] \le \frac{C_{\mathrm{tel}}}{J}\, g_{0, M}^2.
\tag{63}
$$

*(b) (Uniform Chernoff lower tail.) There exists a constant $\ell_{\mathrm{ch}} = \ell_{\mathrm{ch}}(|I_M|, \beta, \sigma, \rho)$ (independent of $a \ge 2M$ in the Milestone 1 case, and independent of $R$ and $\mu \in B$) such that for every $\ell \ge \ell_{\mathrm{ch}}$ and every $R \ge 12 C_G \ell + 4(d + |I_M| + \sigma)$ (note $R \ge 12 C_G \ell \ge 1200 C_G \sigma > 10 C_G \sigma$),*
$$
P_{0, R}\Bigl(\bar\rho_\ell(\omega; 0) < \frac{1}{40} g_{0, M}\Bigr) \le \exp\Bigl(-\frac{1}{10}\, z_A |I_M|\, \ell^2\Bigr).
\tag{64}
$$

**Proof.** For (a), by $\mathbb{T}_R^2$-translation invariance and Parseval's identity, writing $\hat N(p) := \sum_{i \in \omega} \mathbf{1}_{I_M}(x_i) e^{-i p \cdot y_i}$, we have
$$
\mathbb{E}\Bigl[\bigl(\bar\rho_{\ell_j}(0) - \bar\rho_{\ell_{j+1}}(0)\bigr)^2\Bigr] = \frac{1}{R^4}\sum_{p \in \Lambda_R^*} \bigl(\hat\chi_{\ell_j}(p) - \hat\chi_{\ell_{j+1}}(p)\bigr)^2\,\mathbb{E}\bigl[|\hat N(p)|^2\bigr].
$$
Since $0 \le \hat\chi_{\ell_{j+1}}(p) \le \hat\chi_{\ell_j}(p) \le 1$, the elementary inequality $(u - v)^2 \le u^2 - v^2$ (for $0 \le v \le u$) telescopes over $j = 1, \dots, J$:
$$
\sum_{j=1}^J \mathbb{E}\Bigl[\bigl(\bar\rho_{\ell_j}(0) - \bar\rho_{\ell_{j+1}}(0)\bigr)^2\Bigr] \le \frac{1}{R^4}\sum_{p \in \Lambda_R^*} \hat\chi_{\ell_1}(p)^2\,\mathbb{E}\bigl[|\hat N(p)|^2\bigr] = \mathbb{E}\bigl[\bar\rho_{\ell_1}(0)^2\bigr].
$$
Expanding $\mathbb{E}[\bar\rho_{\ell_1}(0)^2]$ into one- and two-point correlations via Lemma 2.3(a) gives $\mathbb{E}[\bar\rho_{\ell_1}(0)^2] \le g_{0,M}\int_{\mathbb{T}_R^2} \chi_{\ell_1}(y)^2 dy + C g_{0,M}^2 \le \frac{g_{0,M}}{2\pi \ell_1^2} + C g_{0,M}^2 \le C_{\mathrm{tel}} g_{0,M}^2$ (since $\ell_1^2 g_{0,M} \ge 1$). Choosing $j(R)$ minimizing the $j$-th summand gives (63).

For (b), let $Q_\ell = [-\ell/2, \ell/2]^2 \subset \mathbb{T}_R^2$ and $S = I_M \times Q_\ell$. For every $y \in Q_\ell$, $|y|^2 \le \ell^2/2$, so $\chi_\ell(y) \ge g_\ell(y) \ge \frac{e^{-1/4}}{2\pi\ell^2} > \frac{1}{9\ell^2}$ (Check 4). Hence $\bar\rho_\ell(\omega; 0) \ge \frac{1}{9\ell^2} N(S)$, where $N(S) = \sum_{j \in \omega} \mathbf{1}_S(r_j)$. Since $g_{0, M} \le \frac{21}{10}|I_M| z_A$, the event $\{\bar\rho_\ell(0) < \frac{1}{40} g_{0,M}\}$ implies $N(S) < \frac{9 \cdot 21}{400}|I_M| z_A \ell^2 < \frac{1}{2}|I_M| z_A \ell^2$ (Check 4).

To bound $P_{0, R}(N(S) \le \frac{1}{2}|I_M| z_A \ell^2)$, apply Markov's inequality at $t = \log 2$:
$$
P_{0, R}\bigl(N(S) \le \tfrac{1}{2}|I_M| z_A \ell^2\bigr) \le e^{\frac{\log 2}{2}|I_M| z_A \ell^2}\,\mathbb{E}_{P_{0, R}}\bigl[e^{-(\log 2) N(S^\circ)}\bigr],
\tag{65}
$$
for an interior sub-box $S^\circ \subset S$ defined as follows:
- In the Milestone 1 case ($I_M = [-M, 0]$), set $\delta_x = \delta_y = M/20 \ge 10\sigma$ and $S^\circ = [-M + \delta_x, 0] \times [-\ell/2 + \delta_y, \ell/2 - \delta_y]^2$. Since $\ell \ge 100 M$, the buffer $S_{\mathrm{buf}} := S \setminus S^\circ$ has volume $|S_{\mathrm{buf}}| \le (\frac{1}{20} + \frac{1}{50}) M \ell^2 = \frac{7}{100} M \ell^2$, and $|S^\circ| \ge \frac{93}{100} M \ell^2$.
- In the fixed-$a$ case ($I_M = [-a, 0]$), no particles exist in $\{x < -a\}$, so set $\delta_x = \delta_y = \sqrt{\sigma \ell}$ (note $\delta_y \ge 10\sigma$ since $\ell \ge 100\sigma$) and $S^\circ = [-a, 0] \times [-\ell/2 + \delta_y, \ell/2 - \delta_y]^2$; then $|S_{\mathrm{buf}}| \le 4 a \sqrt{\sigma}\, \ell^{3/2}$ and $|S^\circ| \ge a \ell^2 (1 - 4\sqrt{\sigma/\ell})$.

Removing $S_{\mathrm{buf}}$ from both numerator and denominator of $\mathbb{E}_{P_{0, R}}[e^{-(\log 2) N(S^\circ)}] = \mathbb{E}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}^{(1/2 \text{ on } S^\circ)}] / \mathbb{E}[\mathcal{Z}_{\Lambda_A^{\mathrm{per}}}]$ incurs a factor at most $\exp(2 C_{M_4} \cdot 2 z_{\max}^{\mathcal{P}} e^{6c_0/5} |S_{\mathrm{buf}}|)$ by Lemma 2.2(b). With $S_{\mathrm{buf}}$ removed, $S^\circ$ and $\Lambda_{\mathrm{out}} := \Lambda_A^{\mathrm{per}} \setminus S$ have zero hard-core overlap; hence in the denominator, charge-flip Jensen on $S^\circ$ gives $\mathbb{E}[\mathcal{Z}_{S^\circ} \mathcal{Z}_{\Lambda_{\mathrm{out}}}] \ge \Xi_{S^\circ} \Xi_{\Lambda_{\mathrm{out}}}$, while in the numerator, Lemma 4.1(a) gives $\mathbb{E}[\mathcal{Z}_{S^\circ}^{(1/2)} \mathcal{Z}_{\Lambda_{\mathrm{out}}}] \le e^{I_{\mathcal{P}_{R, H}}(K_1; K_2)} \Xi_{S^\circ}^{(1/2)} \Xi_{\Lambda_{\mathrm{out}}}$, where $K_1 = S^\circ + \overline{B(0, \sigma/2)}$ and $K_2 = \Lambda_{\mathrm{out}} + \overline{B(0, \sigma/2)}$. The factor $\Xi_{\Lambda_{\mathrm{out}}}$ cancels identically.

We bound $I_{\mathcal{P}_{R, H}}(K_1; K_2)$ using Lemma 4.1(b). Surround $K_1$ by the large box $\mathcal{B}_{\mathrm{big}} = (-2\ell, 2\ell) \times (-\ell, \ell)^2$. Since $\ell \ge 100\max(|I_M|, \sigma)$, every $r \in K_1$ satisfies $|r|^2 \le (|I_M| + \sigma)^2 + \frac{1}{2}\ell^2 \le 0.5004\ell^2 < (\frac{3}{4}\ell)^2$, so $K_1 \subset B(0, \frac{3}{4}\ell)$, whereas every $r \in \partial \mathcal{B}_{\mathrm{big}}$ satisfies $|r| \ge \ell$. On $\mathcal{P}_{R, H} \setminus B(0, \frac{3}{4}\ell)$, the harmonic function $f(r) := \frac{4}{5}\ell\, G_{\mathcal{P}_{R, H}}(r, 0)$ satisfies $f(r) \ge \frac{4}{5}\ell(\frac{4}{3\ell} - \frac{2}{R}) \ge 1$ on $\partial B(0, \frac{3}{4}\ell)$ by (43) (for $R \ge 12 C_G \ell$), so $w_{K_1}^{\mathcal{P}}(r) \le f(r)$ outside $B(0, \frac{3}{4}\ell)$. Evaluating on $\partial \mathcal{B}_{\mathrm{big}}$ via (42) gives $w_{K_1}^{\mathcal{P}}(r) \le \frac{4}{5}\ell(\frac{1}{\ell} + \frac{C_G}{R}) \le \frac{4}{5} + \frac{1}{15} = \frac{13}{15}$, hence $1 - \|\Pi_{K_1}\Pi_{\partial \mathcal{B}_{\mathrm{big}}}\|^2 \ge \frac{2}{15}$ by (45). Moreover, the Caccioppoli trace estimate with the radial piecewise-linear cutoff $\zeta(r) = \min(1, \max(0, 8(|r|/\ell - \frac{7}{8})))$ (which equals $0$ on $B(0, \frac{7}{8}\ell) \supset K_1$ and $1$ on $\mathcal{P}_{R, H} \setminus B(0, \ell) \supset \partial \mathcal{B}_{\mathrm{big}}$, with $|\nabla\zeta| \le 8/\ell$, $\operatorname{vol}(\operatorname{supp}\nabla\zeta) < 16\ell^3$, $\operatorname{dist}(r, K_1) \ge \ell/8$, and $C_G / R \le 1/(12\ell)$) yields $\operatorname{Tr}(\Pi_{K_1}\Pi_{\partial \mathcal{B}_{\mathrm{big}}}\Pi_{K_1}) \le \frac{16 \cdot 64}{4\pi}(8 + \frac{1}{12}) < 700$, so $I_{\mathcal{P}_{R, H}}(K_1; \partial \mathcal{B}_{\mathrm{big}}) \le 3000$ uniformly in $\ell, M, a, R$.

Next, let $P_1, P_2$ be the cross-sections of $\mathcal{B}_{\mathrm{big}}$ at $x = -|I_M| + \delta_x/2$ (or $x = -a - \sigma/2 - \delta_x/2$ in the fixed-$a$ case) and $x = \sigma/2 + \delta_x/2$; let $P_3, P_4$ be $\{y_1 = \pm(\ell/2 - \delta_y/2)\} \cap \mathcal{B}_{\mathrm{big}}$; and let $P_5, P_6$ be $\{y_2 = \pm(\ell/2 - \delta_y/2)\} \cap \mathcal{B}_{\mathrm{big}}$. These six planes enclose $K_1$ at distance at least $\frac{1}{2}\delta_x - \frac{1}{2}\sigma > \frac{1}{3}\delta_x$ and separate $K_1$ from $K_2$ inside $\mathcal{B}_{\mathrm{big}}$, so monotonicity and the chain rule (37) give
$$
I_{\mathcal{P}_{R, H}}(K_1; K_2) \le 3000 + I_{\mathcal{B}_{\mathrm{big}}}(K_1; P_1 \cup P_2) + I_{B_1}(K_1; P_3 \cup P_4) + I_{B_2}(K_1; P_5 \cup P_6),
$$
where $B_1$ is the Dirichlet box obtained by cutting $\mathcal{B}_{\mathrm{big}}$ along $P_1, P_2$ (thickness $\le |I_M| + \sigma + \delta_x$ in $x$, cross-section $2\ell$ in $y_2$) and $B_2$ cuts $B_1$ along $P_3, P_4$. In each rectangular Dirichlet box, applying the chain rule to the two opposite faces and diagonalizing in the two-dimensional Dirichlet sine basis on the face of area $A_{\mathrm{face}}$ at distance $\ge \delta/3$ from $K_1$ (using the exact first-quadrant integral domination $-\frac{1}{2}\sum_{m_1, m_2 \ge 1}\log(1 - e^{-2 s \sqrt{(\pi m_1/L_1)^2 + (\pi m_2/L_2)^2}}) \le \frac{\zeta(3) A_{\mathrm{face}}}{16\pi s^2}$) yields:
- $I_{\mathcal{B}_{\mathrm{big}}}(K_1; P_1 \cup P_2) \le 2 \cdot \frac{\zeta(3)}{16\pi}\frac{4\ell^2}{(\delta_x/3)^2} = \frac{9\zeta(3)}{2\pi \delta_x^2}\ell^2$;
- $I_{B_1}(K_1; P_3 \cup P_4) + I_{B_2}(K_1; P_5 \cup P_6) \le \frac{27\zeta(3)}{8\pi \delta_y^2}(|I_M| + \sigma + \delta_x)\ell$.

Finally, with fixed $C_{\mathrm{ref}} = \frac{12}{5\sigma}$ under $G_{\mathcal{P}_{R, H}}$ and $|h_{\mathcal{P}}(x, x)| \le \frac{1}{10\sigma}$, we have $\tilde z_A = z_A e^{\frac{6\beta}{5\sigma}}$ and $\mathbb{E}[\cos(\sqrt{\beta}\phi_\eta(r))] = e^{-\frac{6\beta}{5\sigma}} e^{-\frac{\beta}{2} h_{\mathcal{P}}(x, x)} \ge \frac{100}{101} e^{-\frac{6\beta}{5\sigma}}$, so Lemma 2.2(b) and Jensen's inequality give $\log \Xi_{S^\circ}^{(1/2)} \le \frac{102}{100} z_A |S^\circ|$ and $\log \Xi_{S^\circ} \ge 2(\frac{100}{101} - e^{6c_0/5}\varepsilon_{M_2}) z_A |S^\circ| > \frac{199}{101} z_A |S^\circ|$, hence $\log(\Xi_{S^\circ}^{(1/2)} / \Xi_{S^\circ}) \le (\frac{102}{100} - \frac{199}{101}) z_A |S^\circ| < -\frac{9}{10} z_A |S^\circ|$ (certified in Check 4). Substituting into (65):
- In the Milestone 1 case ($\delta_x = \delta_y = M/20$, $M^3 \ge 28000/\rho \ge 7000/z_A$), the decoupling prefactor satisfies $\frac{9\zeta(3)}{2\pi (1/20)^2} = \frac{1800\zeta(3)}{\pi} < 700$, so $\frac{700}{M^2}\ell^2 \le \frac{1}{10} z_A M \ell^2$, and Check 4 certifies the total exponent coefficient is $< -0.135 < -1/10$ (absorbing the $O(\ell/M)$ side-face and constant $3000$ terms for $\ell \ge \ell_{\mathrm{ch}}$).
- In the fixed-$a$ case ($\delta_x = \delta_y = \sqrt{\sigma\ell}$), both the buffer cost $O(a z_A \sigma^{1/2}\ell^{3/2})$ and decoupling cost $O(\ell/\sigma + a/\sigma)$ are $o(z_A a \ell^2)$, while the leading exponent coefficient is $\frac{\log 2}{2} - \frac{9}{10} < -1/2$ (Check 4), hence $\le -\frac{1}{10} z_A a \ell^2$ for all $\ell \ge \ell_{\mathrm{ch}}$. $\square$

---

### Lemma 5.4 (Three-piece $L^2$ fluctuation bound)

*Under the setup of Lemma 5.3 with $\ell_1 \ge \ell_{\mathrm{ch}}$, put $X(\omega; y) := \int_{I_M} \hat\xi(\omega; x, y)\, dx$, $\tilde U(\omega; y) := \frac{X(\omega; y)}{\tilde\rho_\ell(\omega; y)} - m_0$ with $m_0 := \mathbb{E}_{P_{0, R}}[\frac{X(\omega; 0)}{\tilde\rho_\ell(\omega; 0)}]$, and $W(\omega) := \int_{\mathbb{T}_R^2} \chi_{\ell'}(y)\frac{X(\omega; y)}{\tilde\rho_\ell(\omega; y)}\, dy$. Then there exists a universal dimensionless constant $C_W > 0$ (independent of $M, a, R, \mu, J, M_0, \ell_1, \beta, \sigma$) such that for $\ell' = \ell_{j(R)}$, $\ell = M_0 \ell' \ge \ell_{\mathrm{ch}}$, and $R \ge \max\bigl(12 C_G \ell + 4(d + |I_M| + \sigma),\, 10 C_G \sigma\bigr)$,*
$$
\mathbb{E}_{P_{0, R}}\bigl[(W - 1)^2\bigr] \le C_W\Bigl(\frac{1}{M_0^2} + \frac{1}{J} + \frac{\beta}{\ell'} + \frac{1}{g_{0, M}(\ell')^2} + \frac{\beta}{R} + e^{-\frac{1}{10} z_A |I_M| \ell^2}\Bigr).
\tag{66}
$$
*In particular, both $\mathbb{E}_{P_{0, R}}[((\chi_{\ell'} * \tilde U)(0))^2] \le \mathbb{E}[(W - 1)^2]$ and $|m_0 - 1| \le (\mathbb{E}[(W - 1)^2])^{1/2}$.*

**Proof.** Since $\mathbb{E}[W] = m_0$ by $\mathbb{T}_R^2$-translation invariance, $(\chi_{\ell'} * \tilde U)(0) = W - m_0$, so $\mathbb{E}[((\chi_{\ell'} * \tilde U)(0))^2] = \operatorname{Var}(W) \le \mathbb{E}[(W - 1)^2]$ and $|m_0 - 1| = |\mathbb{E}[W - 1]| \le (\mathbb{E}[(W - 1)^2])^{1/2}$. Decompose $W - 1 = \mathrm{I} + \mathrm{II} + \mathrm{III}$ identically:
$$
\mathrm{I} = \frac{(\chi_{\ell'} * X)(0) - \bar\rho_{\ell'}(0)}{\tilde\rho_\ell(0)}, \qquad
\mathrm{II} = \int_{\mathbb{T}_R^2} \chi_{\ell'}(y) X(y)\Bigl(\frac{1}{\tilde\rho_\ell(y)} - \frac{1}{\tilde\rho_\ell(0)}\Bigr)\, dy, \qquad
\mathrm{III} = \frac{\bar\rho_{\ell'}(0) - \tilde\rho_\ell(0)}{\tilde\rho_\ell(0)}.
$$
By $(a + b + c)^2 \le 3(a^2 + b^2 + c^2)$, we bound each piece separately.

*Piece I.* Since $\tilde\rho_\ell(0) \ge \frac{1}{40} g_{0,M}$, $\mathbb{E}[\mathrm{I}^2] \le \frac{1600}{g_{0,M}^2}\mathbb{E}[G_\phi^2]$ where $\phi(r) = \mathbf{1}_{I_M}(x)\chi_{\ell'}(y)$. Applying the uncharged GNZ identity (59) and dropping the non-positive $-\hat\xi_1 \hat\xi_2(\cosh(\beta G) - 1)$ term gives
$$
\mathbb{E}[G_\phi^2] \le g_{0,M}\int_{\mathbb{T}_R^2}\chi_{\ell'}^2 + C z_A^2 |I_M| v_\sigma \int_{\mathbb{T}_R^2}\chi_{\ell'}^2 + \iint_{|r_1 - r_2|_{\mathbb{T}} \ge \sigma} \phi(r_1)\phi(r_2)\,\mathbb{E}[\hat\zeta_1 \hat\zeta_2]\sinh(\beta G_{\mathcal{P}_{R, H}})\, dr_1\, dr_2.
$$
By Lemma 2.3(b),(d), $|\mathbb{E}[\hat\zeta_1\hat\zeta_2]| \le C z_A^2$, and on $|r_1 - r_2|_{\mathbb{T}} \ge \sigma$, $\sinh(\beta G_{\mathcal{P}}) \le C \beta G_{\mathcal{P}} \le C \beta(|y_1 - y_2|_{\mathbb{T}}^{-1} + C_G/R)$ by (42). Using $\int \chi_{\ell'}^2 \le (2\pi (\ell')^2)^{-1}$ and $\iint \chi_{\ell'}(y_1)\chi_{\ell'}(y_2)|y_1 - y_2|_{\mathbb{T}}^{-1}\, dy_1\, dy_2 = \int \chi_{\sqrt{2}\ell'}(y)|y|_{\mathbb{T}}^{-1}\, dy \le 2/\ell'$ (for $R \ge 10\ell'$), we get $\mathbb{E}[\mathrm{I}^2] \le C_1(\frac{1}{g_{0,M}(\ell')^2} + \frac{\beta}{\ell'} + \frac{\beta}{R})$.

*Piece II.* Since $t \mapsto \max(\frac{1}{40} g_{0,M}, t)^{-1}$ is $(40/g_{0,M})^2$-Lipschitz, Cauchy--Schwarz with respect to $\chi_{\ell'}(y)\, dy$ and then in $\omega$ gives
$$
\mathbb{E}[\mathrm{II}^2] \le \frac{40^4}{g_{0,M}^4}\int_{\mathbb{T}_R^2} \chi_{\ell'}(y)\,\bigl(\mathbb{E}[X(0)^4]\bigr)^{1/2}\,\Bigl(\mathbb{E}\bigl[(\bar\rho_\ell(y) - \bar\rho_\ell(0))^4\bigr]\Bigr)^{1/2}\, dy.
$$
By Jensen on $|I_M|^{-1}\int_{I_M} \hat\xi\, dx$ and Lemma 2.3(d), $\mathbb{E}[X(0)^4] \le C g_{0,M}^4$. Put $\Delta_y(y') := \chi_\ell(y - y') - \chi_\ell(-y')$. Expanding $\mathbb{E}[(\sum_{j \in \omega}\mathbf{1}_{I_M}(x_j)\Delta_y(y_j))^4]$ into $m$-point correlations ($m = 1, 2, 3, 4$) bounded by $C^m z_A^m$ via Lemma 2.3(a) gives
$$
\mathbb{E}\bigl[(\bar\rho_\ell(y) - \bar\rho_\ell(0))^4\bigr] \le C\Bigl(g_{0,M}\|\Delta_y\|_4^4 + g_{0,M}^2\|\Delta_y\|_3^3\|\Delta_y\|_1 + g_{0,M}^2\|\Delta_y\|_2^4 + g_{0,M}^3\|\Delta_y\|_2^2\|\Delta_y\|_1^2 + g_{0,M}^4\|\Delta_y\|_1^4\Bigr).
$$
By Minkowski's integral inequality along the shortest geodesic on $\mathbb{T}_R^2$ from $0$ to $y$, $\|\Delta_y\|_p \le |y|_{\mathbb{T}}\|\nabla \chi_\ell\|_{L^p(\mathbb{T}_R^2)} \le C_p |y|_{\mathbb{T}} \ell^{-3 + 2/p}$ for $p \in \{1, 2, 3, 4\}$ and $R \ge 10\ell$. Since $g_{0,M}\ell^2 \ge 1$, every term above is bounded by $C' g_{0,M}^4 |y|_{\mathbb{T}}^4 / \ell^4$. Taking square roots and integrating against $\chi_{\ell'}(y)\, dy$ (using $\int_{\mathbb{T}_R^2} \chi_{\ell'}(y) |y|_{\mathbb{T}}^2\, dy \le \int_{\mathbb{R}^2} g_{\ell'}(u)|u|^2\, du = 2(\ell')^2$) yields $\mathbb{E}[\mathrm{II}^2] \le C_2 (\ell'/\ell)^2 = C_2 / M_0^2$.

*Piece III.* Since $|\bar\rho_{\ell'}(0) - \tilde\rho_\ell(0)| \le |\bar\rho_{\ell'}(0) - \bar\rho_\ell(0)| + \frac{1}{40} g_{0,M}\mathbf{1}_{\{\bar\rho_\ell(0) < \frac{1}{40} g_{0,M}\}}$ and $\tilde\rho_\ell(0) \ge \frac{1}{40} g_{0,M}$, Lemma 5.3 gives
$$
\mathbb{E}[\mathrm{III}^2] \le \frac{3200}{g_{0,M}^2}\mathbb{E}\bigl[(\bar\rho_{\ell'}(0) - \bar\rho_\ell(0))^2\bigr] + 2\, P_{0, R}\Bigl(\bar\rho_\ell(0) < \frac{1}{40} g_{0,M}\Bigr) \le \frac{3200 C_{\mathrm{tel}}}{J} + 2 e^{-\frac{1}{10} z_A |I_M| \ell^2}.
$$
Combining Pieces I, II, III gives (66). $\square$

---

### Proposition 5.5 (Uniform grand-canonical Casimir lower bound)

*Assume (4). Then:*

*(a) For every fixed $a, b > 0$,*
$$
\lim_{d \to \infty} d^2 \Delta g(\mu_A, \mu_B; d) = \frac{\zeta(3)}{16\pi} \qquad \text{uniformly for } (\mu_A, \mu_B) \in B.
\tag{67}
$$

*(b) For $a = b$, for every $\epsilon > 0$ there exist $M(\epsilon) > 0$ and $d_0(\epsilon) > \sigma$ (both depending only on $\beta, \sigma, \rho, \epsilon$) such that for all $a \ge 2 M(\epsilon)$, all $d \ge d_0(\epsilon)$, and all $(\mu_A, \mu_B) \in B$,*
$$
\frac{\zeta(3)}{16\pi (d - \sigma)^2} - \frac{\epsilon}{d^2} \le \Delta g_a(\mu_A, \mu_B; d) \le \frac{\zeta(3)}{16\pi (d - \sigma)^2}.
\tag{68}
$$

**Proof.** The upper bounds in (a) and (b) are already established by Proposition 4.4(b). For the lower bound, let $C_0 := 6 C_W$ (with $C_W$ from Lemma 5.4), fix $\epsilon_0 \in (0, \min(\frac{1}{4}, \frac{1}{4 C_0})]$, and choose $J = \lceil 1/\epsilon_0 \rceil$, $M_0 = \lceil 1/\epsilon_0^{1/2} \rceil$, and a common initial scale $\ell_1 \ge \max(\ell_1^A, \ell_1^B)$ where $\ell_1^A := \max(100|I_M|, 100\sigma, (|I_M| z_{\min})^{-1/2}, \ell_{\mathrm{ch}}^A, \beta/\epsilon_0, (|I_M| z_{\min} \epsilon_0)^{-1/2}, (10/(z_{\min}|I_M|)\log(1/\epsilon_0))^{1/2})$ (with $z_{\min} = \rho/4$) and analogously $\ell_1^B$ for slab $B$ with layer $I_M^B$ (in case (b), $I_M = [-M, 0]$ and $I_M^B = [d, d + M]$ have the same thickness $M$, so $\ell_1^A = \ell_1^B$ is independent of $a$). Then for each slab independently (with pigeonhole indices $j_A(R), j_B(R) \in \{1, \dots, J\}$), Lemma 5.4 yields $\mathbb{E}[(W - 1)^2] \le C_0 \epsilon_0$ (and hence $|m_0 - 1| \le \sqrt{C_0 \epsilon_0} \le 1/2$, so $m_0 \ge 1/2$) uniformly in $\mu \in B$, $R \ge R_0 := 12 C_G \ell_{J+1} + 4(a + b + d + \sigma) + 10 C_G \sigma$, and (in case (b)) uniformly in $a \ge 2M$.

For each mode $k \in \Lambda_R^*$ with $|k| \ge 10/R$, apply Lemma 5.2(a) to the configuration-dependent test function $\psi_k(\omega; r) := \mathbf{1}_{I_M}(x)\frac{e_k(y)}{\tilde\rho_\ell(\omega; y)}$ (with $\ell = M_0 \ell'$, $\ell' = \ell_{j(R)}$ from Lemma 5.3(a)). By Cauchy--Schwarz, $\mathbb{E}[\hat Q_A(k)^2] \ge (\mathbb{E}[F_{\psi_k} \hat Q_A(k)])^2 / \mathbb{E}[F_{\psi_k}^2]$.

*Numerator.* By (57) and $\mathbb{T}_R^2$-translation invariance (setting $m(x) := \mathbb{E}[\hat\xi(\omega; x, 0)/\tilde\rho_\ell(\omega; 0)]$, so $\int_{I_M} m(x)\, dx = m_0$),
$$
\mathbb{E}\bigl[F_{\psi_k} \hat Q_A(k)\bigr] = \int_{I_M} m(x)\,\frac{\widehat G(x, x_A; k)}{a_k}\, dx.
$$
For $x \in I_M = [-|I_M|, 0]$ and $x_A = \sigma/2$ (with $H \ge 2|I_M|$ and $|k| H \ge 10$),
$$
\frac{\widehat G(x, x_A; k)}{a_k} = \frac{\sinh(|k|(H + x))}{\sinh(|k|(H + x_A))} = e^{-|k|(x_A - x)}\frac{1 - e^{-2|k|(H + x)}}{1 - e^{-2|k|(H + x_A)}} \ge e^{-|k|(|I_M| + \sigma/2)}\bigl(1 - e^{-|k| H}\bigr),
$$
so $\mathbb{E}[F_{\psi_k} \hat Q_A(k)] \ge m_0 e^{-|k|(|I_M| + \sigma/2)}(1 - e^{-|k| H})$.

*Denominator.* In (58), bound the four parts systematically:
1. *One-point and short-range $|r_1 - r_2|_{\mathbb{T}} < \sigma$ terms:* bounded by $C_*(|I_M|, \beta, \sigma, \rho)$ independent of $k, R, a$ using Lemma 2.3(b),(d) and $\int_{\mathbb{T}_R^2} e_k(y)^2\, dy = 1$.
2. *Quadratic $(\Delta_2 \psi_1)(\Delta_1 \psi_2)$ term:* adding one particle at $r_2$ shifts $\tilde\rho_\ell(\omega; y_1)$ by at most $\mathbf{1}_{I_M}(x_2)\chi_\ell(y_1 - y_2)$, so $|(\Delta_2\psi_1)(\Delta_1\psi_2)| \le \frac{40^4}{g_{0,M}^4}\mathbf{1}_{I_M}(x_1)\mathbf{1}_{I_M}(x_2)|e_k(y_1)||e_k(y_2)|\chi_\ell(y_1 - y_2)^2$. On $|r_1 - r_2|_{\mathbb{T}} \ge \sigma$, $\cosh(\beta G_{\mathcal{P}}) \le e^{2\beta/\sigma}$, so using $|e_k(y_1)||e_k(y_2)| \le \frac{1}{2}(e_k(y_1)^2 + e_k(y_2)^2)$ and $\int \chi_\ell^2 \le (2\pi \ell^2)^{-1}$ bounds this term by $C_* / \ell^2 \le C_*$.
3. *Higher-order Coulomb terms and Schur cancellation:* on $|r_1 - r_2|_{\mathbb{T}} \ge \sigma$, write $\sinh(\beta G) = \beta G + (\sinh(\beta G) - \beta G)$ and $-(\cosh(\beta G) - 1) = -\frac{\beta^2}{2} G^2 - (\cosh(\beta G) - 1 - \frac{\beta^2}{2} G^2)$. Both $\sinh(\beta G) - \beta G = O(\beta^3 G^3)$ and $\cosh(\beta G) - 1 - \frac{\beta^2}{2} G^2 = O(\beta^4 G^4)$ are integrable over $I_M \times \mathbb{T}_R^2$ uniformly in $R$ (since by (42), $G_{\mathcal{P}}^3 \le 4(|r_1 - r_2|_{\mathbb{T}}^{-3} + C_G^3 R^{-3})$ integrates on $|r_1 - r_2|_{\mathbb{T}} \ge \sigma$ to $O(|I_M|/\sigma + |I_M|/R)$), contributing at most $C_*$. Next, extend both $+\beta G_{\mathcal{P}} \psi_1 \psi_2 \hat\xi_1 \hat\xi_2$ and $-\frac{\beta^2}{2} G_{\mathcal{P}}^2 \psi_1 \psi_2 \hat\zeta_1 \hat\zeta_2$ across $|r_1 - r_2|_{\mathbb{T}} < \sigma$; since $G_{\mathcal{P}} \in L^2$ locally in three dimensions ($\int_{|r| < \sigma} |r|^{-2} dr = 4\pi\sigma$), the extension error is at most $C_*$. By Schur-product positivity (60) applied to $h_\omega(r) = \psi_k(\omega; r)\hat\zeta(\omega; r)$, the extended quadratic term $-\frac{\beta^2}{2}\iint G_{\mathcal{P}}^2 \mathbb{E}[h_\omega(r_1) h_\omega(r_2)]\, dr_1\, dr_2 \le 0$ is dropped with zero loss.
4. *Main $+\beta G_{\mathcal{P}}$ term:* write $\frac{\hat\xi(\omega; r)}{\tilde\rho_\ell(\omega; y)} = m(x) + \tilde u(\omega; x, y)$ with $\mathbb{E}[\tilde u] = 0$. The cross terms vanish, leaving $\mathcal{M}_k^{(A)} + \mathcal{M}_k^{(B)}$.
   - For the mean term $\mathcal{M}_k^{(A)} = \beta \iint_{I_M^2} \widehat G(x_1, x_2; k) m(x_1) m(x_2)\, dx_1\, dx_2$: since $\widehat G(x_1, x_2; k) \le \widehat G(0, 0; k)$ for all $x_1, x_2 \in (-H, H)$ and
     $$
     \frac{a_k}{\widehat G(0, 0; k)} = 1 - \frac{\sinh^2(|k|\sigma/2)}{\sinh^2(|k|H)} \ge 1 - e^{-2|k|(H - \sigma/2)} \ge 1 - e^{-|k| H},
     $$
     we have $\mathcal{M}_k^{(A)} \le \beta a_k m_0^2 (1 + 2 e^{-|k| H})$ for all $|k| H \ge 10$.
   - For the fluctuation term $\mathcal{M}_k^{(B)}$: by $\mathbb{T}_R^2$-translation invariance, averaging the two equal real modes $e_k^c, e_k^s$ replaces $e_k(y_1) e_k(y_2)$ by $\frac{1}{R^2}\cos(k \cdot (y_1 - y_2))$. By Parseval on $\mathbb{T}_R^2$,
     $$
     \mathcal{M}_k^{(B)} = \frac{\beta}{R^2}\sum_{p \in \Lambda_R^*} \iint_{I_M^2} \widehat G(x_1, x_2; p + k)\,\widehat C_{\tilde u}(x_1, x_2; p)\, dx_1\, dx_2,
     $$
     where $\widehat C_{\tilde u}(x_1, x_2; p) := \frac{1}{R^2}\mathbb{E}[\widehat{\tilde u}(\omega; x_1, p)\overline{\widehat{\tilde u}(\omega; x_2, p)}]$ is a positive semidefinite kernel on $I_M \times I_M$. Split $\widehat G(x_1, x_2; q) = \widehat G(0, 0; q) - D(x_1, x_2; q)$. Using $\sinh A \sinh B = \frac{1}{2}(\cosh(A+B) - \cosh(A-B))$, for all $q > 0$ and $x_1, x_2 \in [-|I_M|, 0]$ (with $H \ge 2|I_M|$),
     $$
     0 \le D(x_1, x_2; q) = \frac{2\pi}{q\sinh(2qH)}\Bigl[\bigl(\cosh(2qH) - \cosh(2qH - q(x_> - x_<))\bigr) + \bigl(\cosh(q(x_> + x_<)) - 1\bigr)\Bigr] \le 4\pi |I_M|
     \tag{69}
     $$
     (by the mean-value theorem on $\cosh$, since $|x_> + x_<| \le 2|I_M| \le H$ gives $\sinh(q|x_> + x_<|) \le \frac{1}{2}\sinh(2qH)$; the same $4\pi |I_M|$ bound holds at $q = 0$ directly from (41); see Check 7). Hence $\|D(\cdot, \cdot; q)\|_{\mathrm{op}} \le \|D(\cdot, \cdot; q)\|_{\mathrm{HS}} \le 4\pi |I_M|^2$, and $|\operatorname{Tr}(D(p+k)\widehat C_{\tilde u}(p))| \le 4\pi |I_M|^2 \operatorname{Tr}(\widehat C_{\tilde u}(p))$. Summing over $p$ gives
     $$
     \frac{\beta}{R^2}\sum_{p \in \Lambda_R^*} 4\pi |I_M|^2 \int_{I_M} \widehat C_{\tilde u}(x, x; p)\, dx = 4\pi\beta |I_M|^2 \int_{I_M} \operatorname{Var}\Bigl(\frac{\hat\xi(\omega; x, 0)}{\tilde\rho_\ell(\omega; 0)}\Bigr)\, dx \le C_*.
     $$
     The remaining $\widehat G(0, 0; p + k)$ part is $\widetilde{\mathcal{M}}_k^{(B)} := \frac{\beta}{R^2}\sum_{p \in \Lambda_R^*} \widehat G(0, 0; p + k)\, S_R(p)$, where $S_R(p) := \frac{1}{R^2}\mathbb{E}[|\int_{I_M} \widehat{\tilde u}(\omega; x, p)\, dx|^2] \ge 0$ satisfies $\frac{1}{R^2}\sum_p S_R(p) = \operatorname{Var}(\int_{I_M}\tilde u(\omega; x, 0)\, dx) \le C_S$ (with $C_S$ independent of $|I_M|, a, R, \ell$).

Combining numerator and denominator and using $1 - \frac{X}{Y + Z} \le (1 - \frac{X}{Y}) + \frac{Z}{Y}$ (valid for $0 < X \le Y, Z \ge 0$) with $Y = \beta a_k m_0^2(1 + 2 e^{-|k| H})$ yields, for all $|k| \ge 10/R$,
$$
\lambda_A(k) \le \Bigl(1 - \frac{e^{-2|k|(|I_M| + \sigma/2)}(1 - e^{-|k| H})^2}{1 + 2 e^{-|k| H}}\Bigr) + \frac{C_*}{\beta a_k m_0^2} + \frac{1}{m_0^2 R^2}\sum_{p \in \Lambda_R^*} \frac{\widehat G(0, 0; p + k)}{a_k}\, S_R(p).
\tag{70}
$$
Now multiply (70) by $\frac{1}{2 R^2}\frac{\alpha_k^2}{1 - \alpha_k^2}$ and sum over $|k| \ge 10/R$. Using $e^t - 1 \ge t e^{t/2}$ for all $t > 0$, we have $\frac{\alpha_k^2}{1 - \alpha_k^2} \le \frac{e^{-|k| d'}}{2|k| d'}$, and comparing lattice cells $Q_k = k + [-\frac{\pi}{R}, \frac{\pi}{R}]^2$ (on which $|u|/2 \le |k| \le 2|u|$ for $|k| \ge 10/R$) to integrals over $\mathbb{R}^2$ gives
$$
\frac{1}{R^2}\sum_{|k| \ge 10/R} \frac{\alpha_k^2}{1 - \alpha_k^2} \le \frac{1}{\pi (d')^2}, \qquad \frac{1}{R^2}\sum_{|k| \ge 10/R} |k|\,\frac{\alpha_k^2}{1 - \alpha_k^2} \le \frac{1}{\pi (d')^3}.
\tag{71}
$$
Since $a_k \ge \frac{\pi}{|k|}$ for $|k| H \ge 10$ (Check 5: $\tanh(10) > 9999/10000$) and $1 - \frac{u(1-v)^2}{1+2v} \le (1 - u) + 4v$ for $u \in [0, 1], v \in [0, 1/2]$ (applied with $u = e^{-2|k|(|I_M|+\sigma/2)}$ and $v = e^{-|k|H}$), the first term of (70) is bounded by $2|k|(|I_M| + \sigma/2) + 4 e^{-|k|H}$. Summing against $\frac{1}{2 R^2}\frac{\alpha_k^2}{1 - \alpha_k^2}$ over $|k| \ge 10/R$ using (71) and $\frac{1}{R^2}\sum_{|k|\ge 10/R}\frac{\alpha_k^2}{1-\alpha_k^2} e^{-|k|H} \le \frac{1}{R^2}\sum_{|k|\ge 10/R}\frac{e^{-|k|(d'+H)}}{2|k|d'} \le \frac{1}{\pi d'(d' + H)} \le \frac{1}{\pi R d'}$ bounds the first two terms of (70) by $O(\frac{|I_M| + \sigma + C_* / \beta}{(d')^3}) + \frac{2}{\pi R d'}$. The third term equals $\frac{1}{R^2}\sum_{p \in \Lambda_R^*} S_R(p)\, K_{R, d'}(p)$, where
$$
K_{R, d'}(p) := \frac{1}{2 m_0^2 R^2}\sum_{|k| \ge 10/R} \frac{\alpha_k^2}{1 - \alpha_k^2}\frac{\widehat G(0, 0; p + k)}{a_k}.
$$
The single term $k = -p$ (when $|p| \ge 10/R$) has $\widehat G(0, 0; 0) = 2\pi R$, $a_{-p} \ge \pi/|p|$, and $|p|\frac{\alpha_{-p}^2}{1-\alpha_{-p}^2} \le \frac{1}{2 d'}$, contributing at most $\frac{1}{2 m_0^2 R d'}$. For all $k \ne -p$, $\frac{\widehat G(0, 0; p + k)}{a_k} \le \frac{2|k|}{|p + k|}$. Using the lattice bound $\frac{1}{R^2}\sum_{0 < |q| \le r} |q|^{-1} \le \frac{r}{\pi} + \frac{4}{R}$ and (71):
- For every $p \in \Lambda_R^*$ (splitting $|p + k| \ge |k|/2$ and $|p + k| < |k|/2$, where $\frac{2}{3}|p| < |k| < 2|p|$):
  $$
  K_{R, d'}(p) \le \frac{C_1}{(d')^2} + \frac{C_1'}{R d'}.
  $$
- For every $|p| > 1/\ell'$ and $d' \ge 4\ell'$: split $|k| \le |p|/2$ (where $|p + k| \ge \frac{1}{2}|p| > \frac{1}{2\ell'}$, so $\frac{|k|}{|p+k|} \le 2\ell'|k|$ and (71) yields $\frac{C_2 \ell'}{(d')^3}$) and $|k| > |p|/2$ (where $|k| d' > \frac{d'}{2\ell'} \ge 2$, so $\frac{\alpha_k^2}{1 - \alpha_k^2} \le \frac{e^{-2|k| d'}}{1 - e^{-4}} \le 2 e^{-2|k| d'}$). In the latter regime, further splitting $|p + k| \ge |p|/4$ versus $0 < |p + k| < |p|/4$ (where $|k| > \frac{3}{4}|p|$, giving $|k| e^{-2|k| d'} \cdot |p| \le \frac{5}{4}|p|^2 e^{-\frac{3}{2}|p| d'} \le C (\ell')^{-2} e^{-d'/\ell'}$ since $(|p| d')^2 e^{-\frac{1}{2}|p| d'}$ is bounded and $|p| d' > d'/\ell'$) yields:
  $$
  K_{R, d'}(p) \le \frac{C_2 \ell'}{(d')^3} + \frac{C_3}{(\ell')^2} e^{-d'/\ell'} + \frac{C_1'}{R d'}.
  $$
Therefore, multiplying by $(d')^2$ and splitting the $p$-sum at $|p| = 1/\ell'$:
- For $|p| > 1/\ell'$: bounded by $C_S\bigl(C_2 \frac{\ell'}{d'} + C_3 \frac{(d')^2}{(\ell')^2} e^{-d'/\ell'} + C_1'\frac{d'}{R}\bigr)$.
- For $|p| \le 1/\ell'$: since $e^{-(\ell')^2 |p|^2} \ge e^{-1}$,
  $$
  \frac{1}{R^2}\sum_{|p| \le 1/\ell'} S_R(p) \le e\,\frac{1}{R^2}\sum_{p \in \Lambda_R^*} e^{-(\ell')^2 |p|^2} S_R(p) = e\,\mathbb{E}_{P_{0, R}}\Bigl[\bigl((\chi_{\ell'} * \tilde U)(0)\bigr)^2\Bigr] \le e C_0 \epsilon_0.
  $$

For slab $B$ (occupying $[d, d + b]$ with layer $I_M^B = [d, d + b]$ in case (a) and $I_M^B = [d, d + M]$ in case (b)), the identical argument applies using the common scale ladder $\ell_1 < \dots < \ell_{J+1}$ and slab $B$'s independent pigeonhole index $j_B(R) \in \{1, \dots, J\}$: we use $b_k = \widehat G(0, 0; k)(1 - \sinh^2(|k|x_B)/\sinh^2(|k|H)) \ge \widehat G(0, 0; k)(1 - e^{-\frac{3}{2}|k|H})$ (for $H \ge 4d$), split $\widehat G(x_1, x_2; q) = \widehat G(d, d; q) - (\widehat G(d, d; q) - \widehat G(x_1, x_2; q))$ where $0 \le \widehat G(d, d; q) - \widehat G(x_1, x_2; q) \le 4\pi |I_M^B|$ uniformly in $d$ and $H \ge 4(d + |I_M^B|)$ (Check 7), and center $\mathcal{B}_{\mathrm{big}}$ at $(d, 0, 0)$ in Lemma 5.3(b).

Substituting both $\lambda_A$ and $\lambda_B$ into (53), and taking $L \to \infty$ (hence $R = H \to \infty$), every $O(1/(R d'))$ term vanishes; moreover, for any fixed $k_0 > 0$, $\alpha_k^2 \ge e^{-2|k|d'}(1 - e^{-k_0 R})^2$ on $|k| \ge k_0$, so sending $R \to \infty$ and then $k_0 \downarrow 0$ gives $\liminf_{R\to\infty}(-\frac{1}{2R^2}\sum_k \log(1-\alpha_k^2)) \ge \frac{\zeta(3)}{16\pi (d')^2}$. Together with (47), for all $d \ge \sigma + 4\ell_{J+1}$ (so $d' = d - \sigma \ge 4\ell_{J+1} \ge 4\max(\ell'_{j_A(R)}, \ell'_{j_B(R)})$) this yields
$$
\Delta g(\mu_A, \mu_B; d) \ge \frac{\zeta(3)}{16\pi (d - \sigma)^2} - \frac{C_4 \epsilon_0}{(d - \sigma)^2} - \frac{C_5(\epsilon_0, |I_M|, |I_M^B|, \beta, \sigma, \rho)}{(d - \sigma)^3} - \frac{C_6}{(\ell_1)^2} e^{-(d - \sigma)/\ell_{J+1}}
\tag{72}
$$
uniformly for $(\mu_A, \mu_B) \in B$ (and in case (b), uniformly for all $a = b \ge 2M$). Given any $\epsilon > 0$, choosing $\epsilon_0 = \min(\frac{1}{8}, \frac{1}{8 C_0}, \frac{\epsilon}{4 C_4})$ and then $d_0(\epsilon) \ge \sigma + 4\ell_{J+1}$ sufficiently large establishes (68) and, letting $\epsilon \downarrow 0$, establishes (67). $\square$

---

## 6. Proof of Theorems 1 and 2

Combining Propositions 3.3 and 5.5 immediately gives the exact canonical Casimir free-energy asymptotic:
$$
\lim_{d \to \infty} d^2 \Delta s(d) = \frac{\zeta(3)}{16\pi} \quad (\text{fixed } a, b > 0), \qquad \lim_{d \to \infty} d^2 \liminf_{a \to \infty} \Delta s_a(d) = \lim_{d \to \infty} d^2 \limsup_{a \to \infty} \Delta s_a(d) = \frac{\zeta(3)}{16\pi} \quad (a = b).
\tag{73}
$$
To differentiate (73) with respect to $d$, Theorem 2 ($a = b$) uses the exact convexity of Lemma 2.4 directly, whereas Theorem 1 (general $a, b > 0$) requires a semiconvexity lower bound on $h_L''(r)$ where $h_L(r) := \frac{1}{\beta L^2}\log Z_L(r)$.

Define the non-negative canonical--grand-canonical ensemble gap on $B$ at separation $r > \sigma$:
$$
E_L(r) := \inf_{\mu \in B}\Bigl[\frac{1}{L^2}\log \Xi_L(e^{\mu_A}, e^{\mu_B}; r) - \frac{2 N_A}{L^2}\mu_A - \frac{2 N_B}{L^2}\mu_B\Bigr] - \frac{1}{L^2}\log Z_L(N_A, N_B; r) \ge 0.
\tag{74}
$$
(Non-negativity holds because $e^{2N_A\mu_A + 2N_B\mu_B} Z_L(N_A, N_B; r)$ is a single positive term in $\Xi_L(e^{\mu_A}, e^{\mu_B}; r)$.)

### Lemma 6.1 (Uniform force and second-derivative bounds via perturbed cross-kernels)

*Assume (4), fix $a, b > 0$ and a compact interval $I = [d_-, d_+] \subset (\sigma, \infty)$, and let $R = H = L + 2 \sigma^{1/4} L^{3/4}$. Then there exist $L_2 = L_2(a, b, d_-, d_+, \sigma)$ and $C_I = C_I(a, b, d_-, d_+, \sigma)$ such that for every $L \ge L_2$, every $r \in I$ (writing $r' = r - \sigma$), and every $\mu \in B$:*

*(a) The grand-canonical force $f_L^{\mathrm{GC}}(\mu; r) := \frac{1}{\beta L^2}\frac{\partial}{\partial r}\log \Xi_L(e^{\mu_A}, e^{\mu_B}; r)$ and canonical force $f_L(r)$ satisfy*
$$
\bigl|\beta f_L^{\mathrm{GC}}(\mu; r)\bigr| \le \frac{\zeta(3) R^2}{\pi L^2 (r')^3} + \frac{4 C_I \log(L/\sigma)}{r' \sigma^{1/2} L^{3/2}}, \qquad \bigl|\beta f_L(r)\bigr| \le \frac{\zeta(3) R^2}{\pi L^2 (r')^3} + \frac{4 C_I \log(L/\sigma)}{r' \sigma^{1/2} L^{3/2}} + \frac{4}{r'} E_L(r).
\tag{75}
$$

*(b) The second derivative $h_L''(r) = \frac{1}{\beta L^2}\frac{\partial^2}{\partial r^2}\log Z_L(r)$ satisfies*
$$
h_L''(r) \ge -\frac{2\zeta(3) R^2}{\pi\beta L^2 (r')^4} - \frac{8 C_I \log(L/\sigma)}{\beta (r')^2 \sigma^{1/2} L^{3/2}} - \frac{8}{\beta (r')^2} E_L(r).
\tag{76}
$$

**Proof.** Parameterize slab $B$ by $\tilde x_j = x_j - r \in [0, b]$ so that $r$ enters $U_{AB}$ only through $x_j - x_i = r + \tilde x_j - x_i \ge r > \sigma$. Using the 2D Fourier integral (21), differentiating under the integral sign gives
$$
\frac{1}{|r_i - r_j|} \mp \theta_1 \frac{\partial}{\partial r}\frac{1}{|r_i - r_j|} = \int_{\mathbb{R}^2}\frac{d^2 k}{(2\pi)^2}\frac{2\pi}{|k|} e^{-|k|(x_j - x_B)} e^{-|k|(x_A - x_i)} m_{\pm\theta_1}(k) e^{i k\cdot(y_j - y_i)},
$$
$$
\frac{1}{|r_i - r_j|} - \theta \frac{\partial^2}{\partial r^2}\frac{1}{|r_i - r_j|} = \int_{\mathbb{R}^2}\frac{d^2 k}{(2\pi)^2}\frac{2\pi}{|k|} e^{-|k|(x_j - x_B)} e^{-|k|(x_A - x_i)} m_{-\theta}(k) e^{i k\cdot(y_j - y_i)},
$$
where $x_A = \sigma/2$, $x_B = r - \sigma/2$, $r' = x_B - x_A = r - \sigma$, and the multipliers are $m_{\pm\theta_1}(k) = e^{-|k| r'}(1 \pm \theta_1 |k|)$ and $m_{-\theta}(k) = e^{-|k| r'}(1 - \theta |k|^2)$. Set $\theta_1 = \frac{1}{4} r'$ and $\theta = \frac{1}{8}(r')^2$. For every $u \ge 0$, $e^{u/2} \ge 1 + \frac{u}{2} + \frac{u^2}{8}$ implies $|1 \pm \frac{u}{4}| \le e^{u/2}$ and $|1 \pm \frac{u^2}{8}| \le e^{u/2}$ (see also Check 5), hence
$$
|m_{\pm \theta_1}(k)| \le e^{-|k| r'/2}, \qquad |m_{-\theta}(k)| \le e^{-|k| r'/2} \qquad \forall k \in \mathbb{R}^2.
\tag{77}
$$

Let $\mathcal{S}_{x_A}, \mathcal{S}_{x_B} \subset \mathcal{H}(\mathbb{R}^3)$ be the hyperplane-trace subspaces on $\{x = x_A\}$ and $\{x = x_B\}$, each canonically isometric to $L^2(\mathbb{R}^2, \frac{|k|}{2\pi}\frac{d^2 k}{(2\pi)^2})$. For any real multiplier $m \in \{m_{+\theta_1}, m_{-\theta_1}, m_{-\theta}\}$, let $M : \mathcal{S}_{x_B} \to \mathcal{S}_{x_A}$ multiply $\hat v(x_B, k)$ by $m(k)$, and define $T_m := \Pi_{\mathcal{H}_{\Omega_A}} M \Pi_{\mathcal{S}_{x_B}}|_{\mathcal{H}_{\Omega_B}} : \mathcal{H}_{\Omega_B} \to \mathcal{H}_{\Omega_A}$. Since each perturbed kernel is harmonic in both variables on $\Omega_A \times \Omega_B$, Lemma 2.1(b) preserves it identically under $\eta$-smearing, so $\langle C_0 \eta_{r_i}, T_m C_0 \eta_{r_j}\rangle_{\mathcal{H}_{\Omega_A}}$ reproduces the exact perturbed cross-kernel on $\Lambda_A \times \Lambda_B$. By $\|\Pi_{\mathcal{H}_{\Omega_A}}\| \le 1$ and (77),
$$
T_m^* T_m \le (\Pi_{\mathcal{S}_{x_B}}|_{\mathcal{H}_{\Omega_B}})^* (M^* M) (\Pi_{\mathcal{S}_{x_B}}|_{\mathcal{H}_{\Omega_B}}) \le \Pi_{\mathcal{H}_{\Omega_B}} \Pi_{\mathcal{S}_{x_0}} \Pi_{\mathcal{H}_{\Omega_B}},
$$
where $x_0 = x_B - r'/2$ (the multiplier $e^{-|k| r'/2}$ is exact harmonic projection from $\{x = x_B\}$ onto $\{x = x_0\}$).

Now apply Lemma 4.1(b) (monotonicity and chain rule (37)) with $A = \mathcal{H}_{\Omega_B}$, $B = \mathcal{S}_{x_0}$, and $C = \mathcal{H}_{\mathbb{R}^3 \setminus \mathcal{B}_{R, H}}$ (for which $C^\perp = H^1_0(\mathcal{B}_{R, H})$, $\tilde A = \mathcal{H}_{\Omega_B}(\mathcal{B}_{R, H})$, and $\tilde B = \mathcal{S}_{x_0}(\mathcal{B}_{R, H})$):
$$
-\frac{1}{2}\log\det(I - T_m^* T_m) \le I_{\mathbb{R}^3}(\Omega_B; \{x = x_0\}) \le I_{\mathbb{R}^3}(\Omega_B; \partial \mathcal{B}_{R, H}) + I_{\mathcal{B}_{R, H}}(\Omega_B; \{x = x_0\} \cap \mathcal{B}_{R, H}).
$$
By Lemma 4.3, the first term is $\le C_I (L/\sigma)^{1/2}\log(L/\sigma)$ uniformly for $r \in I$. In the second term, $\{x = x_B\} \cap \mathcal{B}_{R, H}$ separates $\Omega_B$ from $\{x = x_0\} \cap \mathcal{B}_{R, H}$ inside $\mathcal{B}_{R, H}$, so monotonicity and exact diagonalization in the 2D Dirichlet sine basis on $(-R/2, R/2)^2$ (with wavenumbers $k_n = (\frac{\pi n_1}{R}, \frac{\pi n_2}{R})$, $n_1, n_2 \ge 1$, and correlation squared $\le e^{-|k_n| r'}$) give
$$
I_{\mathcal{B}_{R, H}}(\Omega_B; \{x = x_0\} \cap \mathcal{B}_{R, H}) \le -\frac{1}{2}\sum_{n_1, n_2 = 1}^\infty \log\bigl(1 - e^{-\frac{\pi r'}{R}\sqrt{n_1^2 + n_2^2}}\bigr) \le -\frac{1}{2}\int_0^\infty \int_0^\infty \log\bigl(1 - e^{-\frac{\pi r'}{R}\sqrt{u_1^2 + u_2^2}}\bigr)\, du_1\, du_2 = \frac{\zeta(3) R^2}{4\pi (r')^2},
\tag{78}
$$
where each grid point $(n_1, n_2)$ is dominated by the unit square $[n_1 - 1, n_1] \times [n_2 - 1, n_2]$ because $-\log(1 - e^{-t})$ is strictly decreasing.

Applying Lemma 4.1(a) to the perturbed Gaussian block covariance with cross-operator $T_m$, and dividing by $\Xi_L(\mu; r) \ge \Xi_L^A(\mu_A)\,\Xi_L^B(\mu_B)$ (charge-flip Jensen), gives for all $\mu \in B$ and all $r \in I$:
$$
\log \mathbb{E}_{\mathrm{GC}, \mu}\bigl[e^{\pm \theta_1 \beta \partial_r U_{AB}}\bigr] \le \frac{\zeta(3) R^2}{4\pi (r')^2} + C_I \Bigl(\frac{L}{\sigma}\Bigr)^{1/2}\log\frac{L}{\sigma}, \qquad \log \mathbb{E}_{\mathrm{GC}, \mu}\bigl[e^{+\theta \beta \partial_r^2 U_{AB}}\bigr] \le \frac{\zeta(3) R^2}{4\pi (r')^2} + C_I \Bigl(\frac{L}{\sigma}\Bigr)^{1/2}\log\frac{L}{\sigma}.
\tag{79}
$$
By Jensen's inequality $\pm \theta_1 \beta \langle \partial_r U_{AB}\rangle_{\mathrm{GC}, \mu} \le \log \mathbb{E}_{\mathrm{GC}, \mu}[e^{\pm \theta_1 \beta \partial_r U_{AB}}]$, dividing by $\theta_1 L^2 = \frac{1}{4} r' L^2$ yields the first inequality of (75). For the canonical bounds, conditioning on the neutral event $\{N_A^+ = N_A^- = N_A, N_B^+ = N_B^- = N_B\}$ of grand-canonical probability $p_L(\mu; r) = \Xi_L(\mu; r)^{-1} e^{2N_A\mu_A + 2N_B\mu_B} Z_L(N_A, N_B; r)$ gives, for any observable $X$ and any $\mu \in B$,
$$
\mathbb{E}_{\mathrm{can}}[X] \le \log \mathbb{E}_{\mathrm{can}}[e^X] \le \log \mathbb{E}_{\mathrm{GC}, \mu}[e^X] - \log p_L(\mu; r).
$$
Taking the infimum over $\mu \in B$ replaces $-\log p_L(\mu; r)$ by $L^2 E_L(r)$. Setting $X = \pm \theta_1 \beta \partial_r U_{AB}$ and dividing by $\theta_1 L^2$ gives the second inequality of (75). Finally, $h_L''(r) = \frac{\beta}{L^2}\operatorname{Var}_{\mathrm{can}}(\partial_r U_{AB}) - \frac{1}{L^2}\langle \partial_r^2 U_{AB}\rangle_{\mathrm{can}} \ge -\frac{1}{L^2}\langle \partial_r^2 U_{AB}\rangle_{\mathrm{can}}$; setting $X = +\theta \beta \partial_r^2 U_{AB}$ and dividing by $\theta \beta L^2 = \frac{1}{8}(r')^2 \beta L^2$ gives (76). $\square$

---

### Lemma 6.2 (Uniform convergence of the ensemble gap)

*Assume (4) and fix $a, b > 0$. Let $d_0 > \sigma$ be large enough that (33) holds for all $r \ge d_0$. Then for every compact interval $I = [d_-, d_+] \subset [d_0, \infty)$,*
$$
\lim_{L \to \infty} \sup_{r \in I} E_L(r) = 0.
\tag{80}
$$

**Proof.** First, fix any $r \in I$. By Proposition 3.3, there exists $\mu^*(r) \in B$ such that $g(\mu^*(r); r) - \rho a \mu_A^*(r) - \rho b \mu_B^*(r) = s(\rho, \rho; r)$. Bounding the infimum in (74) by its value at $\mu^*(r)$ gives
$$
0 \le \limsup_{L \to \infty} E_L(r) \le \lim_{L \to \infty}\Bigl(\frac{1}{L^2}\log \Xi_L(e^{\mu_A^*(r)}, e^{\mu_B^*(r)}; r) - \frac{2N_A}{L^2}\mu_A^*(r) - \frac{2N_B}{L^2}\mu_B^*(r) - \frac{1}{L^2}\log Z_L(r)\Bigr) = 0,
$$
so $E_L(r) \to 0$ pointwise on $I$.

Next, by Lemma 6.1(a), there exist constants $K_1, K_2 > 0$ (depending only on $I$) such that for all $L \ge L_2$ and all $r \in I$, $\sup_{\mu \in B} |\beta f_L^{\mathrm{GC}}(\mu; r)| \le K_1$ and $|\beta f_L(r)| \le K_1 + K_2 E_L(r)$. The infimum of a family of $K_1$-Lipschitz functions is $K_1$-Lipschitz, while $-\frac{1}{L^2}\log Z_L(r)$ is $C^1$ with derivative $-\beta f_L(r)$. Hence $E_L$ is absolutely continuous on $I$ and satisfies $|E_L'(r)| \le 2 K_1 + K_2 E_L(r)$ for a.e. $r \in I$. By Grönwall's inequality from $r_0 = d_-$,
$$
E_L(r) \le e^{K_2 (d_+ - d_-)} E_L(d_-) + \frac{2 K_1}{K_2}\bigl(e^{K_2(d_+ - d_-)} - 1\bigr) \qquad \forall r \in I.
$$
Since $E_L(d_-) \to 0$, we have $\sup_{r \in I} E_L(r) \le M_I$ uniformly for all sufficiently large $L$, and therefore $E_L$ is uniformly $L_{\mathrm{Lip}}$-Lipschitz on $I$ with $L_{\mathrm{Lip}} := 2 K_1 + K_2 M_I$. Given any $\eta > 0$, cover $I$ by finitely many points $r_1, \dots, r_m \in I$ within distance $\eta / (2 L_{\mathrm{Lip}})$ of every point of $I$; since $\max_{1 \le j \le m} E_L(r_j) < \eta/2$ for all sufficiently large $L$, we conclude $\sup_{r \in I} E_L(r) < \eta$, proving (80). $\square$

---

### Completion of the proof of Theorem 1 and Corollary 3

Fix $\beta, \sigma, \rho, a, b > 0$ satisfying (4) and fix $\delta \in (0, 1/4)$. For all $d$ large enough that $d(1 - \delta) \ge \max(d_0, 2\sigma)$, set $I = [d(1 - \delta), d(1 + \delta)]$ and let $M_L(d, \delta) := \sup_{r \in I} \bigl(\frac{2\zeta(3) R^2}{\pi\beta L^2 (r - \sigma)^4} + \frac{8 C_I \log(L/\sigma)}{\beta (r - \sigma)^2 \sigma^{1/2} L^{3/2}} + \frac{8}{\beta (r - \sigma)^2} E_L(r)\bigr)$. By Lemma 6.1(b), $h_L''(r) \ge -M_L(d, \delta)$ for all $r \in I$ and $L \ge L_2$. Integrating Taylor's remainder on $[d, d + \delta d]$ and $[d - \delta d, d]$ yields
$$
\frac{h_L(d) - h_L(d - \delta d)}{\delta d} - \frac{1}{2}\delta d\, M_L(d, \delta) \le f_L(d) \le \frac{h_L(d + \delta d) - h_L(d)}{\delta d} + \frac{1}{2}\delta d\, M_L(d, \delta).
$$
Sending $L \to \infty$, we have $h_L(r) \to \frac{1}{\beta} s(\rho, \rho; r)$, $R/L \to 1$, and $\sup_{r \in I} E_L(r) \to 0$ by Lemma 6.2, whence
$$
\limsup_{L \to \infty} f_L(d) \le \frac{\Delta s(d + \delta d) - \Delta s(d)}{\beta \delta d} + \frac{\zeta(3)\,\delta d}{\pi\beta (d(1 - \delta) - \sigma)^4},
$$
$$
\liminf_{L \to \infty} f_L(d) \ge \frac{\Delta s(d) - \Delta s(d - \delta d)}{\beta \delta d} - \frac{\zeta(3)\,\delta d}{\pi\beta (d(1 - \delta) - \sigma)^4}.
$$
Multiplying by $d^3$ and letting $d \to \infty$ using (73) gives
$$
\limsup_{d \to \infty} d^3 \limsup_{L \to \infty} f_L(d) \le \frac{\zeta(3)}{16\pi\beta}\,\frac{(1 + \delta)^{-2} - 1}{\delta} + \frac{\zeta(3)\,\delta}{\pi\beta (1 - \delta)^4},
$$
$$
\liminf_{d \to \infty} d^3 \liminf_{L \to \infty} f_L(d) \ge \frac{\zeta(3)}{16\pi\beta}\,\frac{1 - (1 - \delta)^{-2}}{\delta} - \frac{\zeta(3)\,\delta}{\pi\beta (1 - \delta)^4}.
$$
Sending $\delta \downarrow 0$ yields $\frac{(1+\delta)^{-2} - 1}{\delta} \to -2$ and $\frac{1 - (1-\delta)^{-2}}{\delta} \to -2$, proving (5) and hence Theorem 1 and Corollary 3. (The certified value $-\zeta(3)/(8\pi) \in (-0.0478283245038964, -0.0478283245038962)$ is checked in `verify.py`, Check 5.) $\square$

---

### Completion of the proof of Theorem 2 (Milestone 1)

Assume (4) and $a = b$. Fix $\delta \in (0, 1/4)$. By Lemma 2.4, $h_{L, a}(r) = \frac{1}{\beta L^2}\log Z_{L, a}(r)$ is convex in $r > \sigma$ for every $L > 0$ and every $a > 0$, so
$$
\frac{h_{L, a}(d) - h_{L, a}(d - \delta d)}{\delta d} \le f_{L, a}(d) \le \frac{h_{L, a}(d + \delta d) - h_{L, a}(d)}{\delta d}
$$
for all $d > 2\sigma$. Subtracting $\frac{2}{\beta L^2}\log Z_{L, a}^{\mathrm{iso}}$ from $h_{L, a}$ leaves both difference quotients unchanged. Taking $L \to \infty$ at fixed $a > 0$ gives
$$
\frac{\Delta s_a(d) - \Delta s_a(d - \delta d)}{\beta \delta d} \le \liminf_{L \to \infty} f_{L, a}(d) \le \limsup_{L \to \infty} f_{L, a}(d) \le \frac{\Delta s_a(d + \delta d) - \Delta s_a(d)}{\beta \delta d}.
$$
Now take $\limsup_{a \to \infty}$ on the right and $\liminf_{a \to \infty}$ on the left, multiply by $d^3$, and take $d \to \infty$. By the second relation in (73) (obtained from Proposition 3.3 and Proposition 5.5(b), noting that in (33) the condition $\frac{\zeta(3)}{16\pi(d-\sigma)^2} < \frac{17}{100}\rho a$ holds uniformly for all $a \ge 2 M(\epsilon)$ once $d$ is large enough), we obtain
$$
\frac{\zeta(3)}{16\pi\beta}\,\frac{1 - (1 - \delta)^{-2}}{\delta} \le \liminf_{d \to \infty}\, d^3 \liminf_{a \to \infty}\liminf_{L \to \infty} f_{L, a}(d) \le \limsup_{d \to \infty}\, d^3 \limsup_{a \to \infty}\limsup_{L \to \infty} f_{L, a}(d) \le \frac{\zeta(3)}{16\pi\beta}\,\frac{(1 + \delta)^{-2} - 1}{\delta}.
$$
Sending $\delta \downarrow 0$ gives (6) and completes the proof of Theorem 2. $\square$

---

## 7. Relation to earlier work

The microscopic slab model (1)--(3) and the conjecture that $f_L(d) \sim -\zeta(3)/(8\pi\beta d^3)$ as $L \to \infty$ then $d \to \infty$ are due to Buenzli and Martin [1], who derived this law via resummed Mayer expansions assuming existence of translation-invariant infinite-volume slab states, integrable approach of density profiles to bulk values, and integrable clustering; their finite-thickness control in [1, Appendices A--B] required bounds non-uniform in $a$. Jancovici and Šamaj [2] gave a complementary physical derivation and Debye--Hückel correction, while the surface-tail sum rule of Milestone 3 originates in [3]. The classical Coulomb gas literature at weak coupling (reviewed by Brydges and Martin [4]) established bulk Debye screening and Debye--Hückel asymptotics via multiscale Mayer and cluster/contour expansions, while noting that insulating boundaries introduce power-law surface correlations that obstruct standard bulk screening proofs.

The present proof uses standard foundational tools from statistical mechanics—Newton's shell theorem, Onsager stability, Penrose's tree-graph inequality for hard cores, the sine-Gordon representation, Ruelle superadditivity, the Georgii--Nguyen--Zessin (GNZ) identity, and Schur's product theorem—combined in a new architecture that bypasses cluster expansions, contour expansions, and pointwise screening estimates altogether:

1. Uniform-ball charge smearing yields pointwise strict positivity of the hard-core sine-Gordon weight (Lemma 2.2), from which $m$-point correlation and cavity bounds (Lemma 2.3), canonical-to-grand-canonical neutrality equivalence and tail truncation (Lemma 3.2), and the Hilbert-space ideal-conductor upper bound and Schur chain rule (Lemma 4.1) follow directly.
2. In the periodic slab box $\mathcal{P}_{R, H}$, the boundary-field Jensen inequality reduces the Casimir lower bound to showing that long-wavelength surface charge fluctuations saturate the Stillinger--Lovett screening bound $\beta a_k \mathbb{E}[\hat Q_A(k)^2] \to 1$. Rather than proving decay of correlations, we obtain this directly by testing $\hat Q_A(k)$ against a configuration-dependent GNZ observable normalized by a pigeonhole-selected Gaussian-smoothed empirical density (Lemmas 5.2--5.4), where all linear density-variation terms cancel identically, the negative-definite $G^2$ pair term is dropped by Schur positivity, and macroscopic fluctuations are controlled by scale telescoping plus a Chernoff lower tail proved via the Hilbert-space chain rule.
3. For asymmetric slabs ($a \ne b$), where reflection positivity (Lemma 2.4) is unavailable, applying the ideal-conductor upper bound to Fourier-perturbed cross-kernels $e^{-|k|r'}(1 \pm \frac{1}{4}|k|r')$ and $e^{-|k|r'}(1 - \frac{1}{8}(|k|r')^2)$ gives uniform Lipschitz and semiconvexity bounds on the finite-$L$ canonical free energy (Lemmas 6.1--6.2), allowing exact differentiation of the Casimir free-energy asymptotic.

### References

1. P. R. Buenzli and Ph. A. Martin, "Microscopic origin of universality in Casimir forces", J. Stat. Phys. 119 (2005) 273--307, arXiv:cond-mat/0407808.
2. B. Jancovici and L. Šamaj, "Casimir force between two ideal-conductor walls revisited", Europhys. Lett. 72 (2005) 35--41, arXiv:cond-mat/0506363.
3. B. Jancovici and L. Šamaj, "Charge correlations in a Coulomb system along a plane wall: a relation between asymptotic behavior and dipole moment", J. Stat. Phys. 105 (2001) 193--209, arXiv:cond-mat/0102491.
4. D. C. Brydges and Ph. A. Martin, "Coulomb systems at low density: a review", J. Stat. Phys. 96 (1999) 1163--1330, arXiv:cond-mat/9904122.
