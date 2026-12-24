# Spectral Splitting, Absence of Level Repulsion, and Asymptotic Regular–Chaotic Independence for the Bunimovich Mushroom Billiard (PC-90721)

**Status:** Partial result on PC-90721 (OpenRSI-Foundation/physics-commons, issue #5709). The full Task (Milestone 2), Milestone 1, and Milestone 3 remain open.

---

## 1. Setup, Notation, and Main Results

### 1.1. Model, unfolding, phase space, and empirical statistics

For each stem half-width $w \in (0, 1)$, consider the desymmetrized Bunimovich mushroom billiard

$$
\Omega_w = Q \cup S_w \subset \mathbb{R}^2, \qquad
Q := \{(x, y) : x > 0,\ y > 0,\ x^2 + y^2 < 1\}, \qquad
S_w := \{(x, y) : 0 < x < w,\ -1 < y \le 0\}.
\tag{1}
$$

The set $\Omega_w$ is a bounded connected open domain with piecewise smooth boundary $\partial \Omega_w$ consisting of five smooth embedded arcs (four line segments and one quarter-circle) meeting at five corners: $(0, -1)$, $(w, -1)$, $(1, 0)$, and $(0, 1)$ of interior angle $\pi/2$, and the reentrant corner $(w, 0)$ of interior angle $3\pi/2$. Its area and perimeter are

$$
A(w) := |\Omega_w| = \frac{\pi}{4} + w, \qquad L_\partial := |\partial \Omega_w| = 4 + \frac{\pi}{2}.
\tag{2}
$$

We write $\beta_w := 4\pi / A(w)$ for the asymptotic mean raw-energy spacing at parameter $w$. Throughout, $L^2(\Omega_w)$ denotes the complex Hilbert space $L^2(\Omega_w; \mathbb{C})$ with inner product $\langle u, v \rangle = \int_{\Omega_w} u \overline{v}\, dx\, dy$, and $H(w) = -\Delta_{\Omega_w}$ denotes the Dirichlet Laplacian defined as the Friedrichs self-adjoint operator associated with the closed nonnegative quadratic form $\mathfrak{q}_w(u, v) := \int_{\Omega_w} \nabla u \cdot \overline{\nabla v}\, dx\, dy$ on $H_0^1(\Omega_w)$. Because of the reentrant corner $(w, 0)$, its operator domain is $\mathrm{Dom}(H(w)) = \{u \in H_0^1(\Omega_w) : \Delta u \in L^2(\Omega_w)\}$ (not $H^2(\Omega_w) \cap H_0^1(\Omega_w)$). By the Rellich–Kondrachov and Poincaré theorems, $H(w)$ has compact resolvent and strictly positive discrete spectrum

$$
0 < \lambda_1(w) \le \lambda_2(w) \le \cdots \to \infty,
$$

listed with multiplicity. Set $N_w(\lambda) := \#\{n \ge 1 : \lambda_n(w) \le \lambda\}$. The two-term Weyl unfolding function, unfolded eigenvalues, spacings, and empirical spacing distribution function are

$$
\bar N_w(\lambda) := \frac{A(w)}{4\pi}\,\lambda - \frac{L_\partial}{4\pi}\,\sqrt{\lambda}, \qquad
\tilde e_n(w) := \bar N_w(\lambda_n(w)), \qquad
s_n(w) := \tilde e_{n+1}(w) - \tilde e_n(w),
\tag{3}
$$

and, for every $K > 0$ with $N_w(K^2) \ge 2$ (which holds for all $w \in (0, 1)$ whenever $K \ge 15$; see Lemma 2.1),

$$
F_{w,K}(s) := \frac{\#\{1 \le n < N_w(K^2) : s_n(w) \le s\}}{N_w(K^2) - 1}, \qquad s \ge 0.
\tag{4}
$$

On the open unit cosphere bundle $S^*\Omega_w = \Omega_w \times \mathbb{S}^1$, let $\mu_L$ denote the normalized Liouville probability measure $d\mu_L(x, \xi) = (2\pi A(w))^{-1}\, dx\, d\sigma(\xi)$, where $d\sigma$ is arc-length measure on $\mathbb{S}^1$ (we occasionally write $x = (x_1, x_2)$ and $\xi = (\xi_1, \xi_2)$ for phase-space points, and $(x, y)$ for planar coordinates). Define the open regular region and the open chaotic (ergodic) region

$$
\mathcal{R}_w := \{(x, \xi) \in S^*\Omega_w : x \in Q,\ |x_1 \xi_2 - x_2 \xi_1| > w\}, \qquad
U_w := S^*\Omega_w \setminus \overline{\mathcal{R}_w},
\tag{5}
$$

so that $U_w = \{(x, \xi) \in S^*\Omega_w : x \in S_w \text{ or } (x \in Q \text{ and } |x_1 \xi_2 - x_2 \xi_1| < w)\}$ and $S^*\Omega_w \setminus (\mathcal{R}_w \cup U_w) = \{(x, \xi) \in S^*\Omega_w : x \in Q,\ |x_1 \xi_2 - x_2 \xi_1| = w\}$ has $\mu_L$-measure zero. For $\rho \in [0, 1]$ and $w \in (0, 1)$, set

$$
A_r(\rho) := \frac{1}{2}\bigl(\arccos \rho - \rho\sqrt{1 - \rho^2}\bigr), \qquad
A_c(w) := A(w) - A_r(w), \qquad
\mu_r(w) := \frac{A_r(w)}{A(w)}, \qquad
\mu_c(w) := 1 - \mu_r(w) = \frac{A_c(w)}{A(w)}.
\tag{6}
$$

By Lemma 2.1, $\mu_L(\mathcal{R}_w) = \mu_r(w)$ and $\mu_L(U_w) = \mu_c(w)$. For $t \ge 0$, the GOE bulk gap probability at unit mean spacing is $E_1(0) := 1$ and, for $t > 0$,

$$
E_1(t) := \det\bigl(I - K_t^+\bigr)_{L^2(-t/2,\, t/2)}, \qquad
K_t^+(x, y) := \frac{1}{2}\bigl(S(x - y) + S(x + y)\bigr), \qquad
S(u) := \frac{\sin(\pi u)}{\pi u}
$$

(with $S(0) := 1$), and the Berry–Robnik functions for $\mu_c \in [0, 1]$, $\mu_r = 1 - \mu_c$, and $s \ge 0$ are

$$
E_{\mathrm{BR}}(s; \mu_c) := e^{-\mu_r s} E_1(\mu_c s), \qquad
F_{\mathrm{BR}}(s; \mu_c) := 1 + \frac{\partial}{\partial s} E_{\mathrm{BR}}(s; \mu_c).
\tag{7}
$$

**Bessel-zero multisets and empirical functionals.** For integers $m, n \ge 1$, let $j_{2m,n}$ denote the $n$-th strictly positive zero of the Bessel function of the first kind $J_{2m}$. For $\rho \in [0, 1)$, define the index set

$$
\mathcal{I}_\rho := \left\{ (m, n) \in \mathbb{Z}_{\ge 1}^2 : \frac{2m}{j_{2m,n}} > \rho \right\}, \qquad
\alpha_i := j_{2m,n}, \qquad E_i := j_{2m,n}^2 \quad \text{for } i = (m, n).
$$

(For $\rho = 0$, $\mathcal{I}_0 = \mathbb{Z}_{\ge 1}^2$.) We write $R_\rho := (E_i)_{i \in \mathcal{I}_\rho}$ as a multiset indexed by $\mathcal{I}_\rho$ (so that our arguments never require simplicity of distinct-order Bessel zeros), $N_\rho^{\mathrm{reg}}(\lambda) := \#\{i \in \mathcal{I}_\rho : E_i \le \lambda\}$, and $\tilde R_w := (\bar N_w(E_i))_{i \in \mathcal{I}_w}$. For any $M_0 > 0$, set $\mathcal{I}_{\rho, M_0} := \{i \in \mathcal{I}_\rho : \alpha_i \ge M_0\}$, $R_{\rho, M_0} := (E_i)_{i \in \mathcal{I}_{\rho, M_0}}$, and $N_{\rho, M_0}^{\mathrm{reg}}(\lambda) := \#\{i \in \mathcal{I}_{\rho, M_0} : E_i \le \lambda\}$. Throughout, $\#(Y \cap J)$ counts elements of a multiset $Y$ in $J$ with multiplicity, and $Y \sqcup Z$ denotes multiset disjoint union.

For any finite multiset $Y$ of real numbers sorted as $y_1 \le y_2 \le \cdots \le y_M$ and any $\tau \ge 0$, define

$$
g_\le(Y; \tau) := \#\{1 \le k < M : y_{k+1} - y_k \le \tau\}, \qquad
F(Y; \tau) := \begin{cases} g_\le(Y; \tau)/(M - 1), & M \ge 2, \\ 0, & M \le 1. \end{cases}
$$

Let $I_{\mathrm{diff}} := \{w \in (0, 1) : \lambda_j'(w) \text{ exists in } \mathbb{R} \text{ for all } j \ge 1\}$. For $w \in (0, 1)$ and $\varepsilon \in (0, 1)$, define the velocity-selected chaotic index sets

$$
\mathcal{C}_{w,\varepsilon} := \left\{ j \ge 1 : w \in I_{\mathrm{diff}} \text{ and } -\frac{\lambda_j'(w)}{\lambda_j(w)} \ge \frac{1 - \varepsilon}{A_c(w)} \right\}, \qquad
\mathcal{C}_w := \mathcal{C}_{w, 1/2},
\tag{8}
$$

and the corresponding multisets $C_w := (\lambda_j(w))_{j \in \mathcal{C}_w}$ and $\tilde C_w := (\tilde e_j(w))_{j \in \mathcal{C}_w}$. By Lemma 3.1, $I_{\mathrm{diff}}$ is a Borel subset of $(0, 1)$ of full Lebesgue measure, and $\{w \in (0, 1) : j \in \mathcal{C}_{w,\varepsilon}\}$ is Borel for every $j \ge 1$. For $K \ge 15$ and $s, \tau \ge 0$, set

$$
F_{R,w,K}(s) := F\bigl((\bar N_w(E_i))_{i \in \mathcal{I}_w,\, E_i \le K^2};\, s\bigr), \qquad
F_{C,w,K}(s) := F\bigl((\tilde e_j(w))_{j \in \mathcal{C}_w,\, \lambda_j(w) \le K^2};\, s\bigr),
$$

and $F_{\rho, K}^{\mathrm{raw}}(\tau) := F((E_i)_{i \in \mathcal{I}_\rho,\, E_i \le K^2};\, \tau)$. Note that $F_{R,w,K}$ and $F_{C,w,K}$ are measured in the full-spectrum unfolded scale $\bar N_w$ (so a Poisson regular subsequence has $F_{R,w,K}(s) \to 1 - e^{-\mu_r(w) s}$, and a GOE chaotic subsequence has $F_{C,w,K}(s) \to 1 + E_1'(\mu_c(w) s)$). For any locally finite multiset $Y \subset \mathbb{R}$ and any bounded open set $U \subset \mathbb{R}$, define the void indicator

$$
g_{Y, U}(E) := \mathbf{1}_{(E + U) \cap Y = \emptyset}, \qquad g_{Y, \tau}(E) := g_{Y, (0, \tau)}(E) \quad (\tau \ge 0),
$$

with $(0, 0) := \emptyset$ so $g_{Y, 0} \equiv 1$. For $K \ge 15$ (so $\bar N_w(K^2) > 0$ for all $w \in (0, 1)$ by Lemma 2.1) and $s \ge 0$, define the empirical unfolded gap probabilities

$$
E_{w,K}(s) := \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} g_{\tilde X_w, s}(x)\, dx, \qquad
E_{R,w,K}(s) := \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} g_{\tilde R_w, s}(x)\, dx, \qquad
E_{C,w,K}(s) := \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} g_{\tilde C_w, s}(x)\, dx,
$$

where $\tilde X_w := (\tilde e_n(w))_{n \ge 1}$. For a Borel function $g : (0, \infty) \to [-1, 1]$, $K \ge 1$, and $\Theta \ge 1$, define its logarithmic-dilation autocorrelation average

$$
\mathcal{D}_K(g; \Theta) := \frac{1}{\Theta} \int_0^\Theta \left| \frac{1}{K^2} \int_0^{K^2} g(E)\, g\bigl(E e^{y/K^2}\bigr)\, dE \right| dy,
\tag{9}
$$

and for $Y \in \{R_w, C_w\}$, $s \ge 0$, put $\mathcal{D}_{R,w,K}(s; \Theta) := \mathcal{D}_K(g_{R_w, \beta_w s} - \bar g_{R_w, \beta_w s, K}; \Theta)$ and $\mathcal{D}_{C,w,K}(s; \Theta) := \mathcal{D}_K(g_{C_w, \beta_w s} - \bar g_{C_w, \beta_w s, K}; \Theta)$, where $\bar g_{Y, \tau, K} := K^{-2} \int_0^{K^2} g_{Y, \tau}(E)\, dE$.

Finally, for $a \in C_c^\infty(T^*\Omega_w)$ (identifying $T^*\Omega_w = \Omega_w \times \mathbb{R}^2$) and $h > 0$, choose $\tilde\chi \in C_c^\infty(\Omega_w)$ with $0 \le \tilde\chi \le 1$ and $\tilde\chi \equiv 1$ on a neighborhood of the spatial projection $\pi_x(\mathrm{supp}\, a)$, and set

$$
\bigl(\mathrm{Op}_h(a) u\bigr)(x) := \frac{1}{(2\pi h)^2} \iint_{\mathbb{R}^2 \times \mathbb{R}^2} e^{i(x - z)\cdot \xi / h}\, a(x, \xi)\, \tilde\chi(z) u(z)\, dz\, d\xi \qquad (u \in L^2(\Omega_w)).
\tag{10}
$$

(Different choices of $\tilde\chi$ alter $\mathrm{Op}_h(a)$ by $O(h^\infty)_{L^2 \to L^2}$; see Lemma 4.1.) A nonnegative Borel measure $\mu$ on $S^*\Omega_w$ is a *semiclassical defect measure* of a normalized sequence $(u_{j_k})$ with eigenvalues $\lambda_{j_k} \to \infty$ (and $h_j := \lambda_j^{-1/2}$) if $\lim_{k \to \infty} \langle \mathrm{Op}_{h_{j_k}}(a) u_{j_k}, u_{j_k} \rangle = \int_{S^*\Omega_w} a\, d\mu$ for every $a \in C_c^\infty(T^*\Omega_w)$. We write $|E|$ for one-dimensional Lebesgue measure of a measurable set $E \subset \mathbb{R}$ (and two-dimensional area for subsets of $\mathbb{R}^2$, clear from context), and $\|\cdot\|_{\mathrm{op}}$, $\|\cdot\|_{\mathrm{tr}}$ for the operator and trace-class norms.

### 1.2. External inputs and scope

All proofs in this paper are purely analytical and rely logically only on standard functional analysis, real analysis, and PDE (Friedrichs extension, Rellich–Kondrachov, Courant–Fischer, Rademacher's theorem, Plancherel, Riesz representation, and von Neumann's mean ergodic theorem), together with two published inputs:

1. **Semiclassical Weyl law and boundary Egorov theorem** from Dyatlov and Zworski [DZ13] (*Nonlinearity* 26, 2013; opened as `arXiv:1204.0284v3`): specifically, the piecewise-smooth boundary setup and closedness/nullity of the singular-trajectory set $B_T$ (Appendix A, pp. 15–16, (A.1)–(A.2)), the local Weyl law (2.6) and Lemma 2.2 (2.7) (pp. 7–8), Egorov's theorem (Lemma A.1, p. 16), Weyl's law (A.3) (p. 16), and boundary non-concentration (Lemma A.2, pp. 16–17).
2. **Classical ergodicity of the full mushroom** (Bunimovich's theorem, [Bun01]): for every $w \in (0, 1)$, on the full symmetric mushroom $M_w = \{(x, y) : y > 0,\ x^2 + y^2 < 1\} \cup \{(x, y) : |x| < w,\ -1 < y \le 0\}$, the broken billiard flow is ergodic with respect to Liouville measure on the complement of the regular region $\{(x, \xi) \in S^* M_w : x_2 > 0,\ |x_1 \xi_2 - x_2 \xi_1| > w\}$ (up to a Liouville-null set). Because [Bun01] is closed-access, only its Crossref abstract was inspected; this statement is taken directly from the problem specification and as recorded in the opened published works [Gal14, Sec. 5, p. 14], [OLRY26, Sec. II.A, p. 2], [BB07, Sec. I, p. 2; Sec. IV, pp. 5–6], and [LPB06, "One-Particle Billiards," p. 3]. We verify its descent to $\Omega_w$ by folding in Lemma 4.3.

Theorem 1 and Theorem 4(d) use only Weyl's law [DZ13, (A.3)] and do not use [Bun01], Egorov's theorem, or microlocal analysis. No result here depends logically on any unrefereed preprint or on the proofs of [Gom18], [Gom17], [Gal14], or [Has10]; those works are cited strictly for context and attribution.

**What remains open.** The full Task (Milestone 2: uniform convergence $F_{w,K} \to F_{\mathrm{BR}}(\cdot; \mu_c(w))$ as $K \to \infty$ for a.e. $w$), Milestone 1 (both $\liminf_{K\to\infty}$ and $\limsup_{K\to\infty}$ of $F_{w,K}(s)/s$ converging to $1 - \mu_c(w)^2$ as $s \downarrow 0$ for a.e. $w$), and Milestone 3 remain open. Specifically, we do not prove Poisson statistics for the quarter-disk Bessel zeros $R_w$, GOE statistics for the chaotic subsequence $C_w$, or a quantitative quantum-ergodicity rate that would upgrade the $w$-averaged, $L^1((0, 1), dw)$, and a.e.-$\limsup_{K\to\infty}$ spacing results of Theorems 3–5 and Corollary 6 to full a.e. $\lim_{K\to\infty}$ convergence.

### 1.3. Main results

**Theorem 1 (Bessel-zero counting, trace-class block-diagonalization, and deterministic spacing bound).**
*(a)* For every $\rho \in (0, 1)$ and every $K \ge 2$,

$$
\left| N_\rho^{\mathrm{reg}}(K^2) - \frac{A_r(\rho)}{4\pi}\, K^2 \right| \le 3 K + \frac{K \log K}{8\pi}.
\tag{11}
$$

*(b)* For every $0 < w_2 < \rho < 1$, put $\eta := \rho - w_2$ and $r_0 := w_2 + \eta/3$, and define $Q_{r_0} := \{(x, y) \in Q : x^2 + y^2 \ge r_0^2\}$. There exist constants $\kappa = \kappa(w_2, \rho) > 0$, $C = C(w_2, \rho) > 0$, and $M_* = M_*(w_2, \rho) \ge 2$ such that for every $M_0 \ge M_*$, there exist a closed subspace $V = V_{w_2, \rho, M_0} \subset L^2(Q_{r_0})$, a unitary operator $U : \ell^2(\mathcal{I}_{\rho, M_0}) \to V$, and a bounded self-adjoint trace-class operator $\mathcal{K}_{\rho, M_0}$ on $L^2(Q_{r_0})$ (all independent of $w \in (0, w_2]$, and extended by zero on $L^2(\Omega_w \setminus Q_{r_0})$) with $\|\mathcal{K}_{\rho, M_0}\|_{\mathrm{tr}} \le \min(1, C e^{-\kappa M_0})$, such that for every $w \in (0, w_2]$,

$$
H(w) = H_0(w) + \mathcal{K}_{\rho, M_0}, \qquad
H_0(w) := (U D U^*) \oplus H_c(w), \qquad
\mathrm{Dom}(H(w)) = \mathrm{Dom}(H_0(w)),
\tag{12}
$$

where $D = \mathrm{diag}(E_i)_{i \in \mathcal{I}_{\rho, M_0}}$ on $\ell^2(\mathcal{I}_{\rho, M_0})$ and $H_c(w)$ is the Friedrichs operator of $\mathfrak{q}_w$ restricted to $H_0^1(\Omega_w) \cap V^\perp$ (with $\mathrm{Dom}(H_c(w)) = \mathrm{Dom}(H(w)) \cap V^\perp$). Listing the eigenvalues of $H_c(w)$ as $0 < \gamma_1(w) \le \gamma_2(w) \le \cdots$ and the sorted multiset $R_{\rho, M_0} \sqcup (\gamma_k(w))_{k \ge 1}$ of eigenvalues of $H_0(w)$ as $\lambda_1^0(w) \le \lambda_2^0(w) \le \cdots$, one has for every $w \in (0, w_2]$,

$$
\sum_{j=1}^\infty \bigl| \lambda_j(w) - \lambda_j^0(w) \bigr| \le \|\mathcal{K}_{\rho, M_0}\|_{\mathrm{tr}} \le C e^{-\kappa M_0}.
\tag{13}
$$

*(c)* For every $w \in (0, 1)$ and every $0 < \varepsilon < s$,

$$
\liminf_{K \to \infty} \bigl( F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s - \varepsilon) \bigr) \ge 0.
\tag{14}
$$

In particular, if $\alpha_0 := \lim_{\tau \downarrow 0} \limsup_{K \to \infty} F_{\rho, K}^{\mathrm{raw}}(\tau) > 0$ for some $\rho \in (0, 1)$, then for every $w \in (0, \rho)$ one has $\lim_{s \downarrow 0} \limsup_{K \to \infty} F_{w,K}(s) \ge (A_r(\rho)/A(w))\alpha_0 > 0$, and hence $\limsup_{K \to \infty} \sup_{s \ge 0} |F_{w,K}(s) - F_{\mathrm{BR}}(s; \mu_c(w))| \ge (A_r(\rho)/A(w))\alpha_0 > 0$.

---

**Theorem 2 (Full natural-density Percival splitting, bimodal velocity law, and non-resonance).**
There exists a Borel subset $\mathcal{W} \subset I_{\mathrm{diff}} \subset (0, 1)$ of Lebesgue measure $1$ such that (a)–(c) hold for every $w \in \mathcal{W}$; moreover, (d) holds.

*(a)* For every orthonormal eigenbasis $(u_j)_{j \ge 1}$ of $H(w)$ with $H(w) u_j = \lambda_j(w) u_j$, there exist disjoint subsets $\mathcal{A}_w, \mathcal{B}_w \subset \mathbb{Z}_{\ge 1}$ of exact natural densities

$$
\lim_{N \to \infty} \frac{\#(\mathcal{A}_w \cap [1, N])}{N} = \mu_c(w), \qquad
\lim_{N \to \infty} \frac{\#(\mathcal{B}_w \cap [1, N])}{N} = \mu_r(w),
\tag{15}
$$

such that:
- $(u_j)_{j \in \mathcal{A}_w}$ equidistributes on $U_w$: for every $a \in C_c^\infty(T^*\Omega_w)$, $\lim_{j \to \infty,\, j \in \mathcal{A}_w} \langle \mathrm{Op}_{h_j}(a) u_j, u_j \rangle = \mu_c(w)^{-1} \int_{U_w} a\, d\mu_L$, and for every $\chi \in C_c^\infty(\Omega_w)$ with $0 \le \chi \le 1$, $\lim_{j \to \infty,\, j \in \mathcal{A}_w} \int_{\Omega_w} (1 - \chi)|u_j|^2\, dx\, dy = \mu_c(w)^{-1} \int_{U_w} (1 - \chi)\, d\mu_L$;
- every semiclassical defect measure $\mu$ of a subsequence of $(u_j)_{j \in \mathcal{B}_w}$ on $S^*\Omega_w$ satisfies $\mu|_{U_w} = 0$ (so $\mathrm{supp}\, \mu \subset S^*\Omega_w \setminus U_w = \overline{\mathcal{R}_w} \cap S^*\Omega_w$), $\lim_{j \to \infty,\, j \in \mathcal{B}_w} \int_{Q \cap \{x^2 + y^2 \ge w^2\}} |u_j|^2\, dx\, dy = 1$, and for every $a \in C_c^\infty(T^*\Omega_w)$, $\lim_{N \to \infty} N^{-1} \sum_{j \in \mathcal{B}_w \cap [1, N]} \langle \mathrm{Op}_{h_j}(a) u_j, u_j \rangle = \int_{\mathcal{R}_w} a\, d\mu_L$.

*(b)* Along $\mathcal{A}_w$ and $\mathcal{B}_w$, the logarithmic eigenvalue velocities satisfy

$$
\lim_{\substack{j \to \infty \\ j \in \mathcal{A}_w}} \left( -\frac{\lambda_j'(w)}{\lambda_j(w)} \right) = \frac{1}{A_c(w)}, \qquad
0 \le -\frac{\lambda_j'(w)}{\lambda_j(w)} < \frac{1}{j} \quad \text{for all } j \in \mathcal{B}_w.
\tag{16}
$$

Consequently, for every $\varepsilon \in (0, 1)$, $\mathcal{C}_{w,\varepsilon} \triangle \mathcal{A}_w$ has natural density $0$, and

$$
\lim_{K \to \infty} \frac{1}{K^2} \sum_{\lambda_j(w) \le K^2} \left| -\frac{\lambda_j'(w)}{\lambda_j(w)} - \frac{1}{A_c(w)}\, \mathbf{1}_{j \in \mathcal{C}_w} \right| = 0.
\tag{17}
$$

*(c)* For every $\delta > 0$, there exists $J_\delta(w) \ge 1$ such that for all $j \in \mathcal{C}_w$ with $j \ge J_\delta(w)$,

$$
\inf_{m, n \ge 1} \bigl| \lambda_j(w) - j_{2m,n}^2 \bigr| \ge \lambda_j(w)^{-1} \bigl(\log \lambda_j(w)\bigr)^{-1 - \delta},
\tag{18}
$$

and, setting $s_K := (\log K)^{-1 - \delta}$,

$$
\lim_{K \to \infty} \frac{\#\{j \in \mathcal{C}_w : \lambda_j(w) \le K^2,\ \mathrm{dist}(\tilde e_j(w), \tilde R_w) \le s_K\}}{N_w(K^2)} = 0.
\tag{19}
$$

*(d)* For every $0 < w_1 < w_2 < \rho < 1$ and every $M_0 \ge M_*(w_2, \rho)$, the eigenvalues $(\gamma_k(w))_{k \ge 1}$ of the compressed operator $H_c(w)$ from Theorem 1(b) are non-increasing and Lipschitz on $[w_1, w_2]$, and satisfy

$$
\lim_{K \to \infty} \int_{w_1}^{w_2} \frac{1}{K^2} \sum_{\gamma_k(w) \le K^2} \left| -\frac{\gamma_k'(w)}{\gamma_k(w)} - \frac{1}{A_c(w)} \right| dw
= \int_{w_1}^{w_2} \frac{A_r(w) - A_r(\rho)}{4\pi A_c(w)}\, dw.
\tag{20}
$$

*Remark.* In Theorem 2(a), one cannot assert $\mu(S^*\Omega_w) = 1$ or $\mu(\mathcal{R}_w) = 1$ for every individual subsequence of a set $\mathcal{B}_w$ of natural density $\mu_r(w)$: even in the pure quarter disk $Q$, every density-one subset intersects the positive-density bands $\{2m/j_{2m,n} > 1 - 1/k\}$ (whose diagonal subsequences escape to the boundary arc $r = 1$) and $\{w < 2m/j_{2m,n} < w + 1/k\}$ (whose diagonal subsequences concentrate on the separatrix $|x_1 \xi_2 - x_2 \xi_1| = w$). The Cesàro identity in (a) shows that the average mass of $\mathcal{B}_w$ on $\mathcal{R}_w$ is full, while every individual defect measure of $\mathcal{B}_w$ vanishes on $U_w$.

---

**Theorem 3 (Total-variation chaotic equidistribution, Palm independence, and cross-pair correlation).**
*(a)* For every $\varphi \in L^1((0, 1))$,

$$
\lim_{K \to \infty} \sup_{\substack{f : [0, \infty) \to \mathbb{C}\text{ Borel} \\ \|f\|_\infty \le 1}}
\left| \int_0^1 \varphi(w) \left( \frac{1}{N_w(K^2)} \sum_{\substack{j \in \mathcal{C}_w \\ \lambda_j(w) \le K^2}} f(\lambda_j(w)) - \frac{\mu_c(w)}{K^2} \int_0^{K^2} f(E)\, dE \right) dw \right| = 0.
\tag{21}
$$

*(b)* For every $\varphi \in L^1((0, 1))$, every integer $r \ge 1$, all compact intervals $J_\ell = [a_\ell, b_\ell] \subset \mathbb{R}$ ($1 \le \ell \le r$), and all $(m_1, \dots, m_r) \in \mathbb{Z}_{\ge 0}^r$,

$$
\lim_{K \to \infty} \int_0^1 \varphi(w) \left(
\frac{1}{N_w(K^2)} \sum_{\substack{j \in \mathcal{C}_w \\ \lambda_j(w) \le K^2}} \prod_{\ell=1}^r \mathbf{1}_{\#(\tilde R_w \cap (\tilde e_j(w) + J_\ell)) = m_\ell}
- \frac{\mu_c(w)}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} \prod_{\ell=1}^r \mathbf{1}_{\#(\tilde R_w \cap (x + J_\ell)) = m_\ell}\, dx
\right) dw = 0.
\tag{22}
$$

In particular, for every $s \ge 0$, the $\varphi$-averaged fraction of eigenvalues with $j \in \mathcal{C}_w$ and $\mathrm{dist}(\tilde e_j(w), \tilde R_w) \le s$ satisfies

$$
\lim_{K \to \infty} \int_0^1 \varphi(w) \left(
\frac{\#\{j \in \mathcal{C}_w : \lambda_j(w) \le K^2,\ \mathrm{dist}(\tilde e_j(w), \tilde R_w) \le s\}}{N_w(K^2)}
- \mu_c(w)\bigl(1 - E_{R,w,K}(2s)\bigr)
\right) dw = 0.
\tag{23}
$$

*(c)* For every $-\infty < a < b < \infty$ and every $\varphi \in C_c((0, 1))$ (or $\varphi = \mathbf{1}_{[w_1, w_2]}$ with $0 < w_1 < w_2 < 1$),

$$
\lim_{K \to \infty} \int_0^1 \varphi(w)\, \frac{1}{N_w(K^2)} \sum_{\lambda_j(w) \le K^2}
\left( -A_c(w) \frac{\lambda_j'(w)}{\lambda_j(w)} \right) \#\bigl(\tilde R_w \cap [\tilde e_j(w) + a, \tilde e_j(w) + b]\bigr)\, dw
= (b - a) \int_0^1 \varphi(w)\, \mu_r(w)\mu_c(w)\, dw.
\tag{24}
$$

If $\varphi \ge 0$ is as above and $\varepsilon \in (0, 1)$, then the unweighted cross-pair count $P_{w,K,\varepsilon}(a, b) := N_w(K^2)^{-1} \sum_{j \in \mathcal{C}_{w,\varepsilon},\, \lambda_j(w) \le K^2} \#(\tilde R_w \cap [\tilde e_j(w) + a, \tilde e_j(w) + b])$ satisfies

$$
\limsup_{K \to \infty} \int_0^1 \varphi(w)\, P_{w,K,\varepsilon}(a, b)\, dw \le \frac{b - a}{1 - \varepsilon} \int_0^1 \varphi(w)\, \mu_r(w)\mu_c(w)\, dw,
$$

and if in addition $\lim_{\delta \downarrow 0} \limsup_{K \to \infty} F_{R,w,K}(\delta) = 0$ for a.e. $w \in \{\varphi > 0\}$, then

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w)\, P_{w,K,\varepsilon}(a, b)\, dw \ge (b - a) \int_0^1 \varphi(w)\, \mu_r(w)\mu_c(w)\, dw.
$$

---

**Theorem 4 (Nearest-neighbor spacing bounds and absence of level repulsion).**
*(a)* For every nonnegative $\varphi \in L^1((0, 1))$, every $s > 0$, and every $\varepsilon \in (0, s)$,

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w) \Bigl[ F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s - \varepsilon) - \mu_c(w)\bigl(1 - E_{R,w,K}(2s)\bigr) \Bigr] dw \ge 0,
\tag{25}
$$

and

$$
\limsup_{K \to \infty} \int_0^1 \varphi(w) \Bigl[ F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s + \varepsilon) - \mu_c(w) F_{C,w,K}(s) - 2\mu_c(w)\bigl(1 - E_{R,w,K}(s)\bigr) \Bigr] dw \le 0.
\tag{26}
$$

*(b)* For every nonnegative $\varphi \in L^1((0, 1))$ and every $s \ge 0$,

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w)\, F_{w,K}(s)\, dw \ge \int_0^1 \varphi(w)\, \min\bigl(\mu_r(w)\mu_c(w) s,\, \mu_r(w)\bigr)\, dw.
\tag{27}
$$

Moreover, for every $s \ge 0$ and every nonnegative $\varphi \in L^1((0, 1))$ vanishing outside $\{w \in (0, 1) : \mu_c(w) s \le 1\}$ (in particular, for every nonnegative $\varphi \in L^1((0, 1))$ when $s \in [0, 1]$),

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w) \Bigl[ F_{w,K}(s) + \mu_c(w) s\, F_{w,K}(2s) \Bigr] dw \ge \int_0^1 \varphi(w)\, 2\mu_r(w)\mu_c(w) s\, dw,
\tag{28}
$$

and, when $s > 0$,

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w)\, \max\!\left( \frac{F_{w,K}(s)}{s},\, \frac{F_{w,K}(2s)}{2s} \right) dw
\ge \int_0^1 \varphi(w)\, \frac{2\mu_r(w)\mu_c(w)}{1 + 2\mu_c(w) s}\, dw.
\tag{29}
$$

*(c)* There exists a Borel subset $\mathcal{W}_* \subset \mathcal{W}$ of Lebesgue measure $1$ such that for every $w \in \mathcal{W}_*$:
1. for all $0 < \varepsilon < s$,

$$
\limsup_{K \to \infty} F_{w,K}(s) \ge \limsup_{K \to \infty} \Bigl[ \mu_r(w) F_{R,w,K}(s - \varepsilon) + \mu_c(w)\bigl(1 - E_{R,w,K}(2s)\bigr) \Bigr],
\tag{30}
$$

   and

$$
\liminf_{K \to \infty} \Bigl[ F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s + \varepsilon) - \mu_c(w) F_{C,w,K}(s + \varepsilon) \Bigr] \le 2\mu_r(w)\mu_c(w) s;
\tag{31}
$$

2. for all $s \ge 0$, $\limsup_{K \to \infty} F_{w,K}(s) \ge \min(\mu_r(w)\mu_c(w) s, \mu_r(w))$, and for all $s \in [0, 1/\mu_c(w)]$, $\limsup_{K \to \infty} (F_{w,K}(s) + \mu_c(w) s F_{w,K}(2s)) \ge 2\mu_r(w)\mu_c(w) s$;
3. the upper short-spacing intercept satisfies (in $[0, +\infty]$)

$$
\liminf_{s \downarrow 0}\, \limsup_{K \to \infty} \frac{F_{w,K}(s)}{s}
\ge 2\mu_r(w)\mu_c(w) + \mu_r(w)\, \liminf_{s \downarrow 0}\, \limsup_{K \to \infty} \frac{F_{R,w,K}(s)}{s}
\ge 2\mu_r(w)\mu_c(w) > 0.
\tag{32}
$$

In particular, for every $w \in \mathcal{W}_*$, if $F_{w,K}(s) \to F_w(s)$ for all $s \ge 0$, then $\liminf_{s \downarrow 0} F_w(s)/s \ge 2\mu_r(w)\mu_c(w)$. This excludes every limiting spacing law with $F_w(s) = o(s)$ (including pure GOE), every Berry–Robnik law $F_{\mathrm{BR}}(\cdot; \tilde\mu_c)$ with $\tilde\mu_c > \sqrt{\mu_r(w)^2 + \mu_c(w)^2}$, and—for $w > w_*$, where $w_* \in (0.1574715851, 0.1574715852)$ is the unique root of $\mu_c(w_*) = 1/3$—every limiting law with intercept at most the regular-only value $\mu_r(w)^2$.

*(d)* (Uniform bound down to exponentially small scales; independent of ergodicity.) For every compact interval $[a, b] \subset (0, 1)$ with $a < b$, there exist constants $c_{a,b} > 0$ and $\kappa_{a,b} > 0$ such that for every subinterval $I = [w_1, w_2] \subset [a, b]$ with $w_1 < w_2$, there exists $K_0(I) \ge 15$ such that for all $K \ge K_0(I)$ and all $s \in [e^{-\kappa_{a,b} K}, 1]$,

$$
\frac{1}{|I|} \int_I F_{w,K}(s)\, dw \ge c_{a,b}\, s.
\tag{33}
$$

Table 1 compares the unconditional lower bound $2\mu_r(w)\mu_c(w)$ in (32) against the Berry–Robnik intercept $1 - \mu_c(w)^2 = \mu_r(w)^2 + 2\mu_r(w)\mu_c(w)$ (note that their ratio is $2\mu_c(w)/(1 + \mu_c(w)) \to 1$ as $w \uparrow 1$, and $2\mu_r(w)\mu_c(w)$ attains its maximum $1/2$ at the unique root $w_{1/2} \in (0.2638624768, 0.2638624769)$ of $\mu_c(w_{1/2}) = 1/2$). All entries are rounded to six decimal places (certified within $5 \times 10^{-7}$ in `verify.py`).

| $w$ | $\mu_r(w)$ | $\mu_c(w)$ | $2\mu_r(w)\mu_c(w)$ | $1 - \mu_c(w)^2$ | $2\mu_c/(1+\mu_c)$ | $\sqrt{\mu_r^2 + \mu_c^2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.774301 | 0.225699 | 0.349517 | 0.949060 | 0.368277 | 0.806525 |
| 0.2 | 0.595434 | 0.404566 | 0.481785 | 0.836326 | 0.576073 | 0.719872 |
| 0.3 | 0.451411 | 0.548589 | 0.495278 | 0.699050 | 0.708502 | 0.710438 |
| 0.4 | 0.334349 | 0.665651 | 0.445120 | 0.556909 | 0.799268 | 0.744903 |
| 0.5 | 0.238908 | 0.761092 | 0.363662 | 0.420740 | 0.864341 | 0.797708 |
| 0.6 | 0.161432 | 0.838568 | 0.270743 | 0.296804 | 0.912197 | 0.853965 |
| 0.7 | 0.099468 | 0.900532 | 0.179148 | 0.189042 | 0.947663 | 0.906009 |
| 0.8 | 0.051565 | 0.948435 | 0.097812 | 0.100470 | 0.973535 | 0.949836 |
| 0.9 | 0.017422 | 0.982578 | 0.034237 | 0.034540 | 0.991212 | 0.982732 |

---

**Theorem 5 (Unconditional relative-shift invariance and $L^1$ gap-factorization inequality).**
*(a)* For every $\varphi \in L^1((0, 1))$, every pair of finite unions of bounded open intervals $U_1, U_2 \subset \mathbb{R}$, and every $y \in \mathbb{R}$,

$$
\lim_{K \to \infty} \int_0^1 \varphi(w) \left[
\frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} g_{\tilde R_w, U_1}(x) \Bigl( g_{\tilde C_w, U_2}(x) - g_{\tilde C_w, U_2}(x + y) \Bigr) dx
\right] dw = 0.
\tag{34}
$$

*(b)* For every $s \ge 0$ and every $\Theta \ge 1$,

$$
\limsup_{K \to \infty} \int_0^1 \bigl| E_{w,K}(s) - E_{R,w,K}(s)\, E_{C,w,K}(s) \bigr|\, dw
\le \frac{\pi^2}{2}\, \limsup_{K \to \infty} \int_0^1 \min\bigl( \mathcal{D}_{R,w,K}(s; \Theta),\, \mathcal{D}_{C,w,K}(s; \Theta) \bigr)^{1/2}\, dw.
\tag{35}
$$

---

We say that a locally finite multiset $Y \subset [0, \infty)$ has an *asymptotically mean-ergodic gap indicator* at scale $\tau > 0$ if the limits

$$
\bar g := \lim_{T \to \infty} \frac{1}{T} \int_0^T g_{Y, \tau}(E)\, dE, \qquad
c_Y(z) := \lim_{T \to \infty} \frac{1}{T} \int_0^T \bigl(g_{Y, \tau}(E) - \bar g\bigr)\bigl(g_{Y, \tau}(E + z) - \bar g\bigr)\, dE
$$

exist for every $z \ge 0$ and satisfy $\lim_{M \to \infty} M^{-1} \int_0^M c_Y(z)\, dz = 0$. (In particular, this holds if $Y$ has Poisson two-interval gap probabilities at intensity $\varrho$, meaning $\bar g = e^{-\varrho \tau}$ and $c_Y(z) = e^{-\varrho(\tau + \min(z, \tau))} - e^{-2\varrho \tau}$, which vanishes for all $z \ge \tau$; it also holds for purely periodic sequences such as $\mathbb{Z}_{\ge 0}$, without requiring mixing.)

**Corollary 6 (Conditional $L^1$ Berry–Robnik factorization and reduction of the Task).**
*(a)* Assume that for Lebesgue-a.e. $w \in (0, 1)$ and every $\tau > 0$, either $R_w$ or $C_w$ has an asymptotically mean-ergodic gap indicator at scale $\tau$. Then for every $S > 0$,

$$
\lim_{K \to \infty} \int_0^1 \sup_{s \in [0, S]} \bigl| E_{w,K}(s) - E_{R,w,K}(s)\, E_{C,w,K}(s) \bigr|\, dw = 0.
\tag{36}
$$

*(b)* Assume that the hypothesis of (a) holds and that for a.e. $w \in (0, 1)$ and every $s \ge 0$, $\lim_{K \to \infty} E_{R,w,K}(s) = e^{-\mu_r(w) s}$ (for instance, that $R_w$ has Poisson two-interval gap probabilities at intensity $A_r(w)/(4\pi)$, with no assumption on $C_w$). Then

$$
\lim_{K \to \infty} \int_0^1 \sup_{s \ge 0} \bigl| E_{w,K}(s) - e^{-\mu_r(w) s} E_{C,w,K}(s) \bigr|\, dw = 0,
\tag{37}
$$

and for every $s \in [0, 1]$,

$$
\lim_{K \to \infty} \int_0^1 \Bigl( 1 - e^{-\mu_r(w) s}\bigl(1 - \mu_r(w)\mu_c(w) s\bigr) - F_{w,K}(s) \Bigr)_+\, dw = 0,
\tag{38}
$$

where $1 - e^{-\mu_r s}(1 - \mu_r \mu_c s) = (1 - \mu_c^2) s + O(s^2)$ as $s \downarrow 0$.

*(c)* Assume in addition to (b) that for a.e. $w \in (0, 1)$ and every $s \ge 0$, $\lim_{K \to \infty} E_{C,w,K}(s) = E_1(\mu_c(w) s)$ (equivalently, $\lim_{K \to \infty} F_{C,w,K}(s) = 1 + E_1'(\mu_c(w) s)$ for every $s \ge 0$). Then

$$
\lim_{K \to \infty} \int_0^1 \sup_{s \ge 0} \bigl| F_{w,K}(s) - F_{\mathrm{BR}}\bigl(s; \mu_c(w)\bigr) \bigr|\, dw = 0.
\tag{39}
$$

In particular, there exists a deterministic sequence $K_m \to \infty$ such that $\lim_{m \to \infty} \sup_{s \ge 0} |F_{w, K_m}(s) - F_{\mathrm{BR}}(s; \mu_c(w))| = 0$ for Lebesgue-a.e. $w \in (0, 1)$.

### 1.4. Relation to earlier work

For the eigenfunction problem, Galkowski [Gal14, Theorem 4] showed that in a billiard with a piecewise smooth boundary and an ergodic invariant component $U$, a full-density subsequence of eigenfunctions has defect measures restricting to scalar multiples of Liouville measure on $U$. Adapting Hassell's interior Hadamard-variation method for the stadium [Has10], Gomes [Gom18] studied the full mushroom family $M_t$ parametrized by stem length $t \in (0, 2]$ at fixed stem width. In the preprint `arXiv:1504.07332v3` [Gom18, Prop. 5.7, p. 26], an interchange of $\limsup$ and integration is asserted to pass from a $t$-averaged bound on fixed-width windows $[\alpha_i^2 - c, \alpha_i^2 + c]$ to a pointwise $\limsup$; in Gomes's thesis [Gom17, Def. 3.5.2, Prop. 3.5.8, pp. 38, 44] that step is replaced by Fatou's lemma for $\liminf$, yielding only the weak form of Percival's conjecture (upper densities $\mu_r$ and $\mu_c$, not natural densities), and the Crossref abstract of the published *Nonlinearity* 31 (2018) version of [Gom18] likewise states full upper density (the weak form). See also the survey [Dya22, p. 3] for context.

Theorem 2(a)–(b) strengthens this in two respects on the exact desymmetrized stem-width family $\Omega_w$ (where the reentrant corner $(w, 0)$ moves and $A_r(w)$ decreases with $w$): it establishes exact *natural* densities $\mu_c(w)$ and $\mu_r(w)$ for a.e. $w \in (0, 1)$, and it gives the exact bimodal velocity law (16) and non-resonance bounds (18)–(19). The mechanism is to replace Gomes's fixed-width windows and upper-speed argument by shrinking windows of half-width $E_i^{-3}$, a one-sided interior Hadamard *lower* bound supported strictly inside the stem (away from the reentrant corner), and the 1D coarea identity plus Borel–Cantelli. Because the upper bound on the boundary-strip gradient follows from a single integration by parts (Lemma 3.3) combined with [DZ13, Lemma A.2], no wave-kernel spectral-cluster estimate or $H^2$ corner regularity is needed. Moreover, in Theorem 2(d), although $A_c'(w) = 1 + \sqrt{1 - w^2}$, the chaotic velocity is $1/A_c(w)$ rather than $A_c'(w)/A_c(w)$: the remaining $\sqrt{1 - w^2} = -A_r'(w)$ arises from regular modes with $2m/j_{2m,n} \approx w$ converting into chaotic modes in place, contributing zero flux across fixed energy.

For spectral statistics of mushroom billiards, prior results are numerical, notably Barnett and Betcke [BB07, Sec. VI] and Orel, Lozej, Robnik, and Yan [OLRY26, Sec. IV]. Theorems 1(b), 3, 4, and 5 and Corollary 6 give, to our knowledge, the first rigorous spectral-statistics results for $\Omega_w$: a $w$-uniform trace-class decoupling (12)–(13) with finite $\ell^1$ eigenvalue shift, total-variation equidistribution and Palm independence of the chaotic levels relative to the regular Bessel zeros (Theorem 3), unconditional absence of level repulsion with the sharp cross-term intercept $2\mu_r(w)\mu_c(w)$ for a.e. $w$ and a uniform bound down to $s = e^{-\kappa_{a,b} K}$ (Theorem 4), unconditional relative-shift invariance of joint void probabilities (Theorem 5(a)), and the $L^1(dw)$ reduction of the Berry–Robnik law to the two marginal statistics (Theorem 5(b) and Corollary 6).

The remaining gap between $L^1(dw)$ convergence (or a.e. $\limsup_{K\to\infty}$) and full a.e. $\lim_{K\to\infty}$ convergence in Theorems 3–5 is quantitative: our rigid-dilation coupling (Proposition 6.2) controls shifts of length $\Theta$ only while $\Theta \cdot \varepsilon_K \ll 1$, where $\varepsilon_K$ is the $L^1$ velocity-fluctuation error from quantum ergodicity. Applying Borel–Cantelli along geometric scales $K_m = (1 + \delta)^m$ would require $\varepsilon_{K_m}$ to decay faster than $(\log K_m)^{-1}$, whereas [DZ13] gives no quantitative rate (and even for smooth Anosov surfaces, standard Ehrenfest-time arguments do not yield summability along geometric scales).

### 1.5. How the computation enters

Every theorem and corollary above is proved analytically without computer assistance, except that the ten-digit numerical enclosures for $w_*$ (in Theorem 4(c)) and $w_{1/2}$ and the 54 rounded decimal entries of Table 1 are certified in 200-bit ball arithmetic (`python-flint` `arb`) by the companion script `verify.py` (existence and uniqueness of $w_*$ and $w_{1/2}$ follow analytically from Lemma 2.1(1)). Specifically, `verify.py` (1) certifies in 200-bit ball arithmetic all elementary numerical inequalities used in the text, the enclosures for $w_*$ and $w_{1/2}$, and all 54 rounded decimal entries of Table 1; (2) checks the exact symbolic identities of the proof using SymPy; and (3) runs independent, deterministic numerical sanity checks (clearly separated from the certified checks and not used as proof steps) of the Prüfer count, Agmon decay, trace-class block-diagonalization, Hadamard formula, coarea identity, multiset spacing inequalities, Fourier–Schur dilation bound, and Fredholm-determinant values of $E_1$ and $F_{\mathrm{BR}}$.

---

## 2. Elementary Spectral Bounds, Bessel Quasimodes, and Proof of Theorem 1

**Lemma 2.1 (Geometry, phase space, unfolding, and uniform Weyl bounds).**
1. $A_r$ is strictly decreasing on $[0, 1]$ with $A_r(0) = \pi/4$, $A_r(1) = 0$, and $A_r'(\rho) = -\sqrt{1 - \rho^2}$ on $(0, 1)$, so $0 \le A_r(\rho_1) - A_r(\rho_2) \le \rho_2 - \rho_1$ for $0 \le \rho_1 \le \rho_2 \le 1$. Moreover, $A_c$ is strictly increasing on $(0, 1)$ with $A_c'(w) = 1 + \sqrt{1 - w^2} \in (1, 2)$, $0 < A_c(w) < A(w) < 2$, $\mu_c$ is strictly increasing from $0$ to $1$ on $(0, 1)$, and $\mu_L(\mathcal{R}_w) = \mu_r(w)$, $\mu_L(U_w) = \mu_c(w)$.
2. For all $w \in (0, 1)$, $2\pi < \beta_w < 16$, and for $0 < w_1 \le w_2 < 1$, $0 \le \beta_{w_1} - \beta_{w_2} \le 21(w_2 - w_1)$.
3. For all $w \in (0, 1)$: $\bar N_w'(\lambda) < A(w)/(4\pi) < 1/2$ for all $\lambda > 0$; $\bar N_w$ is strictly increasing on $[16, \infty)$; $\bar N_w(\lambda) > 0$ for all $\lambda \ge 64$; $\bar N_w(\lambda) \le \bar N_w(100)$ for all $\lambda \in [0, 100]$; $\bar N_w'(\lambda) \ge 1/32$ for all $\lambda \ge 100$; and $\bar N_w(K^2) \ge K^2/32$ for all $K \ge 15$.
4. For all $w \in (0, 1)$, $E > 0$, and $j \ge 1$: $\lambda_1(w) > 12$, $N_w(E) \le E/(2\pi)$, $2\pi j \le \lambda_j(w) < 320 j$ (hence $N_w(E) \ge \lfloor E/320 \rfloor$), and $N_w(K^2) \ge 2$ for all $K \ge 15$. Moreover, $N_0^{\mathrm{reg}}(E) \le E/(4\pi)$, and listing $R_0$ in non-decreasing order as $e_1^0 \le e_2^0 \le \cdots$ gives $e_1^0 > 19$ and $e_i^0 \ge 4\pi i$ for all $i \ge 1$.
5. For every $w \in (0, 1)$, $\lim_{E \to \infty} N_w(E)/E = A(w)/(4\pi)$, and the convergence is uniform on every compact interval $[w_1, w_2] \subset (0, 1)$.

*Proof.*
(1) Differentiating (6) on $(0, 1)$ gives $A_r'(\rho) = \frac{1}{2}(-(1-\rho^2)^{-1/2} - (1-\rho^2)^{1/2} + \rho^2(1-\rho^2)^{-1/2}) = -\sqrt{1-\rho^2} \in (-1, 0)$. Since $A'(w) = 1$, $A_c'(w) = 1 + \sqrt{1-w^2} \in (1, 2)$, and $A(w) < \pi/4 + 1 < 2$. Since $A_r$ strictly decreases and $A$ strictly increases, $\mu_r = A_r/A$ strictly decreases from $1$ to $0$ and $\mu_c = 1 - \mu_r$ strictly increases from $0$ to $1$. In polar coordinates $x = (r\cos\theta, r\sin\theta) \in Q$ and $\xi = (\cos(\theta + \alpha), \sin(\theta + \alpha))$, we have $|x_1 \xi_2 - x_2 \xi_1| = r|\sin\alpha|$. Thus $(x, \xi) \in \mathcal{R}_w$ requires $r \in (w, 1)$ and $|\sin\alpha| > w/r$, a set of $\alpha \in [0, 2\pi)$ of measure $4\arccos(w/r)$. Integrating over $\theta \in (0, \pi/2)$ and $r \in (w, 1)$ and integrating by parts gives

$$
\int_0^{\pi/2} \int_w^1 4\arccos(w/r)\, r\, dr\, d\theta
= 2\pi \left( \left[\frac{r^2}{2}\arccos(w/r)\right]_w^1 - \frac{w}{2} \int_w^1 \frac{r\, dr}{\sqrt{r^2 - w^2}} \right)
= 2\pi A_r(w).
$$

Dividing by $2\pi A(w)$ yields $\mu_L(\mathcal{R}_w) = \mu_r(w)$. For each $r \in (w, 1)$, $|\sin\alpha| = w/r$ consists of four points, so $\mu_L(S^*\Omega_w \setminus (\mathcal{R}_w \cup U_w)) = 0$ and $\mu_L(U_w) = 1 - \mu_r(w) = \mu_c(w)$.

(2) Since $\pi/4 < A(w) < 2$, we have $2\pi < 4\pi/A(w) < 16$, and $\beta_{w_1} - \beta_{w_2} = 4\pi(w_2 - w_1)/(A(w_1)A(w_2)) \le (64/\pi)(w_2 - w_1) \le 21(w_2 - w_1)$ (as $\pi > 3.14$ gives $64/\pi < 21$).

(3) We have $\bar N_w'(\lambda) = \frac{A(w)}{4\pi} - \frac{L_\partial}{8\pi\sqrt{\lambda}} < \frac{A(w)}{4\pi} < \frac{2}{4\pi} < \frac{1}{2}$. Moreover, $\bar N_w'(\lambda) > 0$ iff $\lambda > \lambda_*(w) := (L_\partial/(2A(w)))^2$. Since $A(w) > \pi/4$, $\lambda_*(w) < (2L_\partial/\pi)^2 = (8/\pi + 1)^2 < (8/3 + 1)^2 < 16$. Similarly $\bar N_w(\lambda) > 0$ iff $\lambda > 4\lambda_*(w)$, and $4\lambda_*(w) < 64$. Because $\bar N_w$ decreases on $[0, \lambda_*(w)]$ from $0$ and increases on $[\lambda_*(w), 100]$ to $\bar N_w(100) > 0$, we have $\bar N_w(\lambda) \le \bar N_w(100)$ on $[0, 100]$. For $\lambda \ge 100$, $\bar N_w'(\lambda) \ge \frac{1}{16} - \frac{4 + \pi/2}{80\pi} = \frac{1}{16} - \frac{1}{20\pi} - \frac{1}{160} > \frac{1}{32}$. For $K \ge 15$, $\bar N_w(K^2)/K^2 \ge \frac{1}{16} - \frac{4 + \pi/2}{60\pi} = \frac{1}{16} - \frac{1}{15\pi} - \frac{1}{120} > \frac{1}{32}$ (since $\frac{1}{15\pi} < \frac{1}{45}$ and $\frac{1}{45} + \frac{1}{120} = \frac{11}{360} < \frac{1}{32}$).

(4) Since $(0, 1/2)^2 \subset Q \subset \Omega_w \subset (0, 1) \times (-1, 1)$ (as $(1/2)^2 + (1/2)^2 = 1/2 < 1$), Dirichlet domain monotonicity applies. The Dirichlet eigenvalues of $(0, 1) \times (-1, 1)$ are $\pi^2(a^2 + b^2/4)$ ($a, b \in \mathbb{Z}_{\ge 1}$), so $\lambda_1(w) \ge 5\pi^2/4 > 12$. Each pair $(a, b)$ with $a^2 + b^2/4 \le E/\pi^2$ places the unit square $[a-1, a] \times [b-1, b]$ inside $\{u, v \ge 0 : u^2 + v^2/4 \le E/\pi^2\}$, whose area is $E/(2\pi)$; hence $N_w(E) \le E/(2\pi)$, and setting $E = \lambda_j(w)$ gives $\lambda_j(w) \ge 2\pi j$. The Dirichlet eigenvalues of $(0, 1/2)^2$ are $4\pi^2(a^2 + b^2)$ ($a, b \ge 1$): for $j \ge 1$, putting $k := \lceil \sqrt{j} \rceil \le 2\sqrt{j}$ yields $k^2 \ge j$ pairs in $\{1, \dots, k\}^2$ with $4\pi^2(a^2 + b^2) \le 8\pi^2 k^2 \le 32\pi^2 j < 320 j$, so $\lambda_j(w) < 320 j$. Also $\lambda_2(w) \le 4\pi^2(1 + 4) = 20\pi^2 < 200 < 15^2$, so $N_w(K^2) \ge 2$ for $K \ge 15$. For $Q \subset (0, 1)^2$, the functions $J_{2m}(j_{2m,n} r)\sin(2m\theta)$ ($m, n \ge 1$) are pairwise orthogonal Dirichlet eigenfunctions of $-\Delta_Q$ with eigenvalues $j_{2m,n}^2$ (see Lemma 2.4 for orthogonality and smoothness), so $N_0^{\mathrm{reg}}(E) \le N_Q(E) \le N_{(0,1)^2}(E) \le E/(4\pi)$ (by the same unit-square packing on $\{u, v \ge 0 : u^2 + v^2 \le E/\pi^2\}$), giving $e_i^0 \ge 4\pi i$ and $e_1^0 \ge 2\pi^2 > 19$.

(5) Fix $w \in (0, 1)$ and $\delta \in (0, 1)$. Applying [DZ13, (A.3)] to $P(h) = -h^2 \Delta_{\Omega_w}$ ($V \equiv 0$, $n = 2$, $h = E^{-1/2}$) on $[\delta, 1]$ (where $dp \ne 0$ and (A.1) is vacuous) gives

$$
\frac{N_w(E) - N_w((\delta E)^-)}{E} = \frac{\mu_\sigma(\Omega_w \times \{\delta \le |\xi|^2 \le 1\})}{(2\pi)^2} + o(1) = \frac{(1 - \delta) A(w)}{4\pi} + o(1)
$$

as $E \to \infty$, where $N_w((\delta E)^-) := \#\{n \ge 1 : \lambda_n(w) < \delta E\}$ satisfies $0 \le N_w((\delta E)^-)/E \le N_w(\delta E)/E \le \delta/(2\pi)$ by (4). Letting $\delta \downarrow 0$ yields $N_w(E)/E \to A(w)/(4\pi)$. On $[w_1, w_2]$, given $\varepsilon > 0$, choose a finite grid $w_1 = t_0 < t_1 < \cdots < t_m = w_2$ with $t_k - t_{k-1} < \varepsilon$. Since $w \mapsto N_w(E)$ is non-decreasing and $A(t_k) - A(t_{k-1}) < \varepsilon$, for $w \in [t_{k-1}, t_k]$ we have $N_{t_{k-1}}(E)/E \le N_w(E)/E \le N_{t_k}(E)/E$, so uniform convergence on $[w_1, w_2]$ follows. $\square$

---

**Lemma 2.2 (Elementary multiset spacing and void-indicator inequalities).**
Let $\tau \ge 0$.
1. For any finite multiset $Y$ and any $c \in \mathbb{R}$, $g_\le(Y; \tau) \le g_\le(Y \sqcup \{c\}; \tau) \le g_\le(Y; \tau) + 2$. If $Y \ne \emptyset$ and $\mathrm{dist}(c, Y) \le \tau$, then $g_\le(Y \sqcup \{c\}; \tau) \ge g_\le(Y; \tau) + 1$.
2. For any finite multisets $R, C$ with $R \ne \emptyset$,

$$
g_\le(R \sqcup C; \tau) \ge g_\le(R; \tau) + \#\{c \in C : \mathrm{dist}(c, R) \le \tau\}.
$$

3. For any finite multisets $R, C$,

$$
g_\le(R \sqcup C; \tau) \le g_\le(R; \tau) + g_\le(C; \tau) + \#\{c \in C : c \in R + [0, \tau]\} + \#\{c \in C : c \in R + [-\tau, 0]\}.
$$

4. If $x_1 \le \cdots \le x_M$ and $y_1 \le \cdots \le y_M$ are sorted, and $\delta \ge 0$ with $\tau \ge 2\delta$, then $g_\le(Y; \tau) \ge g_\le(X; \tau - 2\delta) - 2\,\#\{k : |x_k - y_k| > \delta\}$. Moreover, if $(x_k)_{k=1}^M$ and $(y_k)_{k=1}^M$ are unsorted with $|x_k - y_k| \le \delta$ for all $k$, then their sorted rearrangements satisfy $|x_{(k)} - y_{(k)}| \le \delta$ for all $k$.
5. Let $U = \bigcup_{\ell=1}^r (a_\ell, b_\ell)$ be a finite union of $r \ge 0$ bounded open intervals. For any locally finite multisets $X = (x_j)_{j \in J}$ and $Y = (y_j)_{j \in J}$ indexed by the same countable set $J$,

$$
\int_{\mathbb{R}} \bigl| \#(X \cap (E + U)) - \#(Y \cap (E + U)) \bigr|\, dE \le 2 r \sum_{j \in J} |x_j - y_j|.
$$

   For any locally finite multisets $X \subset Y$ and any interval $I \subset \mathbb{R}$, $\int_I |\#(Y \cap (E + U)) - \#(X \cap (E + U))|\, dE \le |U| \cdot \#((Y \setminus X) \cap (I + U))$. In both cases, $|g_{X, U}(E) - g_{Y, U}(E)| \le |\#(X \cap (E + U)) - \#(Y \cap (E + U))|$.

*Proof.*
(1) If $Y = \emptyset$, both counts are $0$. Otherwise sort $Y$ as $y_1 \le \cdots \le y_M$. If $c \le y_1$, inserting $c$ at the left adds the single gap $y_1 - c = \mathrm{dist}(c, Y)$, changing $g_\le$ by $\mathbf{1}_{y_1 - c \le \tau} \in \{0, 1\}$; the case $c \ge y_M$ is symmetric. If $y_a \le c \le y_{a+1}$, inserting $c$ between $y_a$ and $y_{a+1}$ replaces the gap $y_{a+1} - y_a$ by $c - y_a$ and $y_{a+1} - c$. If $y_{a+1} - y_a \le \tau$, both new gaps are $\le \tau$, so the net change is $+1$. If $y_{a+1} - y_a > \tau$, the net change is $\mathbf{1}_{c - y_a \le \tau} + \mathbf{1}_{y_{a+1} - c \le \tau} \in \{0, 1, 2\}$, which is at least $1$ whenever $\min(c - y_a, y_{a+1} - c) = \mathrm{dist}(c, Y) \le \tau$.

(2) Insert the elements of $C$ into $R$ sequentially and apply (1), noting that $\mathrm{dist}(c, Y) \le \mathrm{dist}(c, R)$ whenever $R \subset Y$.

(3) Tag each element of $R \sqcup C$ by its source ($R$ or $C$) and sort as $z_1 \le \cdots \le z_N$. Each adjacent pair $(z_k, z_{k+1})$ with $z_{k+1} - z_k \le \tau$ falls into one of four disjoint classes: $(R, R)$ pairs are distinct consecutive pairs in $R$ (at most $g_\le(R; \tau)$); $(C, C)$ pairs are distinct consecutive pairs in $C$ (at most $g_\le(C; \tau)$); $(R, C)$ pairs have distinct right endpoints $z_{k+1} \in C$ with $0 \le z_{k+1} - z_k \le \tau$ (so $z_{k+1} \in R + [0, \tau]$); and $(C, R)$ pairs have distinct left endpoints $z_k \in C$ with $0 \le z_{k+1} - z_k \le \tau$ (so $z_k \in R + [-\tau, 0]$).

(4) If $x_{k+1} - x_k \le \tau - 2\delta$ and $|x_k - y_k|, |x_{k+1} - y_{k+1}| \le \delta$, then $y_{k+1} - y_k \le \tau$. Each index $k$ with $|x_k - y_k| > \delta$ belongs to at most two adjacent pairs $(k-1, k)$ and $(k, k+1)$. For the sorting claim, $\#\{j : y_j \le x_{(k)} + \delta\} \ge \#\{j : x_j \le x_{(k)}\} \ge k$, so $y_{(k)} \le x_{(k)} + \delta$; swapping $x$ and $y$ gives $x_{(k)} \le y_{(k)} + \delta$.

(5) Since $\mathbf{1}_{x \in E + U} = \mathbf{1}_{E \in x - U}$ and $|(x - U) \triangle (y - U)| \le \sum_{\ell=1}^r |(x - b_\ell, x - a_\ell) \triangle (y - b_\ell, y - a_\ell)| \le 2r|x - y|$, the triangle inequality and Tonelli's theorem give the first bound. For $X \subset Y$, $\#(Y \cap (E + U)) - \#(X \cap (E + U)) = \sum_{y \in Y \setminus X} \mathbf{1}_{E \in y - U}$; only $y \in I + U$ satisfy $(y - U) \cap I \ne \emptyset$, and $|y - U| = |U|$. Finally, $|\mathbf{1}_{n = 0} - \mathbf{1}_{m = 0}| \le |n - m|$ for all $n, m \in \mathbb{Z}_{\ge 0}$. $\square$

---

**Lemma 2.3 (Prüfer-angle Bessel-zero count).**
For every integer $\nu \ge 2$, we have $j_{\nu, 1} > \nu + 1$, and for every $X > \nu$, setting $Z_\nu(X) := \#\{n \ge 1 : j_{\nu, n} \le X\}$,

$$
\left| Z_\nu(X) - \frac{1}{\pi}\left( \sqrt{X^2 - \nu^2} - \nu \arccos\frac{\nu}{X} \right) \right| \le 2 + \frac{\log X}{4\pi}.
\tag{40}
$$

*Proof.*
Put $y(x) := \sqrt{x}\, J_\nu(x)$ for $x > 0$ and $a := \sqrt{\nu^2 - 1/4}$. Since $\nu \ge 2$, $a \ge \sqrt{15}/2 > 1$ and $0 < \nu - a = \frac{1}{4(\nu + a)} < \frac{1}{8}$. From Bessel's equation $x^2 J_\nu'' + x J_\nu' + (x^2 - \nu^2) J_\nu = 0$, a direct differentiation yields $y''(x) + q(x) y(x) = 0$ on $(0, \infty)$ with $q(x) := 1 - a^2/x^2$. From the power series $J_\nu(x) = \sum_{k=0}^\infty \frac{(-1)^k}{k!(k+\nu)!}(x/2)^{\nu + 2k}$, we have $y(x) = \frac{x^{\nu + 1/2}}{2^\nu \nu!}(1 + O(x^2)) > 0$ for small $x > 0$ and $\lim_{x \downarrow 0} y(x) = \lim_{x \downarrow 0} y'(x) = 0$.

On $(0, a]$, $q(x) \le 0$. If $y$ vanished on $(0, a]$ with first positive zero $z \le a$, integrating $-y'' y = q y^2$ by parts on $[\varepsilon, z]$ and letting $\varepsilon \downarrow 0$ would give $\int_0^z (y')^2\, dx = \int_0^z q y^2\, dx \le 0$, contradicting $y \not\equiv 0$. Thus $y > 0$ and $y'' = -q y \ge 0$ on $(0, a]$, so $y'(a) = \int_0^a y''(x)\, dx > 0$. On $[a, a + \pi/2]$, $y^2 + (y')^2 > 0$ by ODE uniqueness, so there is a unique $\theta_0 \in C^1([a, a + \pi/2])$ with $y = R_0 \sin\theta_0$, $y' = R_0 \cos\theta_0$ ($R_0 > 0$), and $\theta_0(a) \in (0, \pi/2)$. Then $\theta_0' = \cos^2\theta_0 + q(x)\sin^2\theta_0 \in [0, 1]$ (since $0 \le q(x) < 1$ on $[a, \infty)$), so $0 < \theta_0(a) \le \theta_0(x) < \pi/2 + (x - a) \le \pi$ for all $x \in [a, a + \pi/2]$. Hence $y > 0$ on $(0, a + \pi/2]$, and $j_{\nu, 1} > a + \pi/2 > \nu - 1/8 + 3/2 > \nu + 1$.

Set $x_1 := a + 1 \in (\nu, a + \pi/2)$, so $y > 0$ on $(0, x_1]$. Note that $\frac{d}{dx}(\sqrt{x^2 - \nu^2} - \nu\arccos(\nu/x)) = \sqrt{1 - \nu^2/x^2}$ for $x > \nu$, so $\sqrt{X^2 - \nu^2} - \nu\arccos(\nu/X) = \int_\nu^X \sqrt{1 - \nu^2/x^2}\, dx$. If $\nu < X \le x_1$, then $Z_\nu(X) = 0$ and $0 \le \frac{1}{\pi}\int_\nu^X \sqrt{1 - \nu^2/x^2}\, dx \le \frac{x_1 - \nu}{\pi} < \frac{1}{\pi} < 2$, giving (40).

Assume now $X > x_1$. On $[x_1, X]$, $0 < q(x) < 1$ and $q'(x) = 2a^2/x^3 > 0$. Since $q y^2 + (y')^2 > 0$, there is a unique $\theta \in C^1([x_1, X])$ with $\sqrt{q}\, y = R \sin\theta$, $y' = R \cos\theta$ ($R > 0$), and $\theta(x_1) \in (0, \pi)$ (as $y(x_1) > 0$). Differentiating gives

$$
\theta'(x) = \frac{(\sqrt{q}\, y)' y' - (\sqrt{q}\, y) y''}{R^2} = \sqrt{q(x)} + \frac{q'(x)}{4 q(x)} \sin\bigl(2\theta(x)\bigr).
$$

Whenever $\theta(x) \in \pi \mathbb{Z}$, we have $\theta'(x) = \sqrt{q(x)} > 0$. Therefore $\theta$ stays strictly positive on $[x_1, X]$ and crosses each multiple $k\pi$ ($k \ge 1$) at most once, strictly upwards, so $Z_\nu(X) = \lfloor \theta(X)/\pi \rfloor$. Since $\theta(x_1)/\pi \in (0, 1)$ and $\theta(X)/\pi - \lfloor \theta(X)/\pi \rfloor \in [0, 1)$, we have $|Z_\nu(X) - (\theta(X) - \theta(x_1))/\pi| \le 1$. Integrating $\theta'$ over $[x_1, X]$ and using $q' > 0$, $q(X) < 1$, and $q(x_1) = (2a + 1)/(a + 1)^2 > 1/(a + 1) > 1/X$, we get

$$
\left| \theta(X) - \theta(x_1) - \int_{x_1}^X \sqrt{q(x)}\, dx \right|
\le \int_{x_1}^X \frac{q'(x)}{4 q(x)}\, dx = \frac{1}{4}\log\frac{q(X)}{q(x_1)} \le \frac{1}{4}\log X.
$$

Furthermore, $0 \le \int_\nu^{x_1} \sqrt{1 - \nu^2/x^2}\, dx \le x_1 - \nu < 1$, and on $[x_1, X]$,

$$
0 \le \sqrt{1 - a^2/x^2} - \sqrt{1 - \nu^2/x^2}
= \frac{1/4}{x\bigl(\sqrt{x^2 - a^2} + \sqrt{x^2 - \nu^2}\bigr)}
\le \frac{1}{4 x \sqrt{x^2 - a^2}},
$$

whose integral over $[x_1, X]$ is at most $\int_a^\infty \frac{dx}{4x\sqrt{x^2 - a^2}} = \frac{\pi}{8a} < \frac{\pi}{8}$ (via $x = a/\cos t$). Combining these bounds yields $|Z_\nu(X) - \pi^{-1}\int_\nu^X \sqrt{1 - \nu^2/x^2}\, dx| \le 1 + \frac{1}{\pi} + \frac{1}{8} + \frac{\log X}{4\pi} \le 2 + \frac{\log X}{4\pi}$. $\square$

---

**Lemma 2.4 (Radial Agmon decay and quasimode estimates).**
Fix $0 < w_2 < \rho < 1$, and set $\eta := \rho - w_2$, $r_0 := w_2 + \eta/3$, $r_* := w_2 + 2\eta/3$, $\rho_1 := \rho - \eta/6$, $\gamma_0 := \sqrt{\eta/24}$, $\kappa_0 := \gamma_0 \eta / 6 = \eta^{3/2}/(12\sqrt{6})$, and $\kappa := \frac{1}{2}\kappa_0 \rho > 0$. Fix $\chi \in C^\infty([0, \infty))$ with $0 \le \chi \le 1$, $\chi \equiv 0$ on $[0, r_0]$, and $\chi \equiv 1$ on $[r_*, \infty)$. For each $i = (m, n) \in \mathcal{I}_0$ (with $\nu = \nu_i = 2m$, $\alpha_i = j_{\nu, n}$, $E_i = \alpha_i^2$), let $f_i(r) := c_i \sqrt{r}\, J_\nu(\alpha_i r)$ be normalized so that $\int_0^1 f_i(r)^2\, dr = 1$ ($c_i > 0$), and define on $Q$ (in polar coordinates)

$$
u_i(r, \theta) := \frac{2}{\sqrt{\pi}}\, \frac{f_i(r)}{\sqrt{r}} \sin(\nu \theta), \qquad v_i(r, \theta) := \chi(r) u_i(r, \theta),
$$

extending $v_i$ by $0$ to $\Omega_w \setminus Q$. Then $(u_i)_{i \in \mathcal{I}_0}$ is an orthonormal family in $L^2(Q)$ of real Dirichlet eigenfunctions of $-\Delta_Q$ with eigenvalues $E_i$, each $v_i$ lies in $C^\infty(\overline{\Omega_w}) \cap H_0^1(\Omega_w) \subset \mathrm{Dom}(H(w))$ for all $w \in (0, w_2]$ with $\mathrm{supp}\, v_i \subset \overline{Q_{r_0}}$, and there exists $C_1 = C_1(w_2, \rho) > 0$ such that for all $i, j \in \mathcal{I}_\rho$ with $\alpha_i, \alpha_j \ge \rho^{-1}\sqrt{3/\eta}$,

$$
\int_0^{r_*} \bigl( f_i'(r)^2 + \gamma_0^2 \nu_i^2 f_i(r)^2 \bigr)\, dr \le \alpha_i^2 e^{-2\kappa_0 \rho \alpha_i},
\tag{41}
$$

$$
\|r_i\|_{L^2(Q)} \le C_1 \alpha_i e^{-\kappa_0 \rho \alpha_i}, \qquad
\bigl| \langle v_i, v_j \rangle - \delta_{ij} \bigr| \le \frac{1}{\gamma_0^2 \rho^2}\, e^{-\kappa_0 \rho (\alpha_i + \alpha_j)},
\tag{42}
$$

where $r_i := (H(w) - E_i) v_i$ is supported in $\{(x, y) \in \overline{Q} : r_0 \le \sqrt{x^2 + y^2} \le r_*\}$ and is independent of $w \in (0, w_2]$.

*Proof.*
Since $\int_0^{\pi/2} \sin(2m\theta)\sin(2m'\theta)\, d\theta = (\pi/4)\delta_{mm'}$, we have $\|u_i\|_{L^2(Q)} = 1$ and $\langle u_i, u_j \rangle = 0$ for $m_i \ne m_j$. Each $f_i$ satisfies $-f_i''(r) + V_i(r) f_i(r) = 0$ on $(0, 1)$ with $V_i(r) := (\nu^2 - 1/4)/r^2 - \alpha_i^2$, $f_i(1) = 0$, and $f_i(r) = O(r^{\nu + 1/2})$, $f_i'(r) = O(r^{\nu - 1/2})$ as $r \downarrow 0$ (since $\nu \ge 2$). For $m_i = m_j$ and $n_i \ne n_j$, integrating $f_i'' f_j - f_i f_j''$ on $[\varepsilon, 1]$ and letting $\varepsilon \downarrow 0$ gives $(\alpha_j^2 - \alpha_i^2)\int_0^1 f_i f_j\, dr = 0$, so $\langle u_i, u_j \rangle = 0$. Also $u_i$ is smooth on $\overline{Q}$ (as $J_\nu(\alpha_i r)\sin(\nu\theta) = \mathrm{Im}((x + iy)^\nu) \sum_{k \ge 0} \frac{(-1)^k (\alpha_i/2)^{\nu + 2k}}{k!(k+\nu)!} (x^2 + y^2)^k$), vanishes on $\partial Q$, and satisfies $-\Delta u_i = E_i u_i$. Since $\chi(r) = 0$ for $r \le r_0$ and $w \le w_2 < r_0$, $v_i$ vanishes in a neighborhood of $S_w$ and of $(w, 0)$, so $v_i \in C^\infty(\overline{\Omega_w}) \cap H_0^1(\Omega_w) \subset \mathrm{Dom}(H(w))$ and is supported in $\overline{Q_{r_0}}$.

Now let $i \in \mathcal{I}_\rho$ satisfy $\alpha_i \ge \rho^{-1}\sqrt{3/\eta}$. Then $\nu = \nu_i > \rho \alpha_i \ge \sqrt{3/\eta}$, so $\nu^2 \ge 3/\eta$ and $\alpha_i < \nu/\rho$. For $r \in (0, \rho_1]$, since $\nu^2 - 1/4 > 0$, $\rho_1 < \rho < 1$, and $(\rho + \rho_1)/\rho^2 > 1/\rho > 1$,

$$
V_i(r) \ge \frac{\nu^2 - 1/4}{\rho_1^2} - \frac{\nu^2}{\rho^2}
= \frac{\nu^2(\rho^2 - \rho_1^2)}{\rho^2 \rho_1^2} - \frac{1}{4\rho_1^2}
\ge \frac{\eta \nu^2}{6\rho_1^2} - \frac{\eta \nu^2}{12\rho_1^2}
= \frac{\eta \nu^2}{12\rho_1^2} \ge \frac{\eta}{12}\nu^2 = 2\gamma_0^2 \nu^2.
$$

Define the piecewise-linear Lipschitz weight $\Phi : [0, 1] \to [0, \infty)$ by $\Phi(r) := \gamma_0 \nu (\rho_1 - r_*) = \kappa_0 \nu$ on $[0, r_*]$, $\Phi(r) := \gamma_0 \nu (\rho_1 - r)$ on $[r_*, \rho_1]$, and $\Phi(r) := 0$ on $[\rho_1, 1]$. For $\varepsilon \in (0, r_*)$, integrating $(-f_i'' + V_i f_i) e^{2\Phi} f_i = 0$ by parts on $[\varepsilon, 1]$ (using $f_i(1) = 0$ and the pointwise a.e. identity $f_i'(e^{2\Phi} f_i)' = ((e^\Phi f_i)')^2 - (\Phi')^2 e^{2\Phi} f_i^2$) and sending $\varepsilon \downarrow 0$ (since $f_i'(\varepsilon) f_i(\varepsilon) = O(\varepsilon^4)$ and $V_i(r) f_i(r)^2 = O(r^3)$) gives

$$
\int_0^1 \bigl((e^\Phi f_i)'\bigr)^2\, dr + \int_0^1 \bigl(V_i(r) - \Phi'(r)^2\bigr) e^{2\Phi(r)} f_i(r)^2\, dr = 0.
$$

On $(0, \rho_1)$ we have $\Phi'(r)^2 \le \gamma_0^2 \nu^2$ a.e. and hence $V_i - (\Phi')^2 \ge \gamma_0^2 \nu^2$; on $(\rho_1, 1)$ we have $\Phi = \Phi' = 0$ and $V_i \ge -\alpha_i^2$. Therefore

$$
\int_0^{r_*} e^{2\kappa_0 \nu}\bigl(f_i'(r)^2 + \gamma_0^2 \nu^2 f_i(r)^2\bigr)\, dr
\le \alpha_i^2 \int_{\rho_1}^1 f_i(r)^2\, dr \le \alpha_i^2.
$$

Since $\nu > \rho \alpha_i$, dividing by $e^{2\kappa_0 \nu}$ yields (41).

Next, in polar coordinates on $Q$, $r_i = (-\Delta - E_i)(\chi u_i) = -(\chi''(r) + r^{-1}\chi'(r)) u_i - 2\chi'(r) \partial_r u_i$, which vanishes outside $\{r_0 \le r \le r_*\}$. Since $\partial_r(r^{-1/2} f_i) = r^{-1/2}(f_i' - (2r)^{-1} f_i)$ and $r \ge r_0$ on $[r_0, r_*]$, integrating out $\theta$ gives

$$
\|r_i\|_{L^2(Q)} \le \left( \|\chi''\|_\infty + \frac{2\|\chi'\|_\infty}{r_0} \right) \|f_i\|_{L^2(0, r_*)} + 2\|\chi'\|_\infty \|f_i'\|_{L^2(0, r_*)}.
$$

By (41), $\|f_i'\|_{L^2(0, r_*)} \le \alpha_i e^{-\kappa_0 \rho \alpha_i}$ and $\|f_i\|_{L^2(0, r_*)} \le \frac{\alpha_i}{\gamma_0 \nu} e^{-\kappa_0 \rho \alpha_i} \le \frac{1}{\gamma_0 \rho} e^{-\kappa_0 \rho \alpha_i}$ (and $\alpha_i \ge 1$ by Lemma 2.3), yielding the first bound in (42). Finally, since $\langle u_i, u_j \rangle = \delta_{ij}$ and $1 - \chi^2$ vanishes on $[r_*, 1]$, Cauchy–Schwarz gives

$$
\bigl|\langle v_i, v_j \rangle - \delta_{ij}\bigr|
= \left| \int_{Q \cap \{r \le r_*\}} (1 - \chi^2) u_i u_j\, dx\, dy \right|
\le \|f_i\|_{L^2(0, r_*)} \|f_j\|_{L^2(0, r_*)}
\le \frac{1}{\gamma_0^2 \rho^2}\, e^{-\kappa_0 \rho (\alpha_i + \alpha_j)}. \quad \square
$$

---

**Lemma 2.5 (Trace-class $\ell^1$ eigenvalue-shift bound).**
Let $A_0$ be a nonnegative self-adjoint operator on an infinite-dimensional separable Hilbert space $\mathcal{H}$ with compact resolvent, and let $\mathcal{K}$ be a bounded self-adjoint trace-class operator on $\mathcal{H}$ such that $A_1 := A_0 + \mathcal{K} \ge 0$. Let $(\mu_j)_{j \ge 1}$ and $(\nu_j)_{j \ge 1}$ be the eigenvalues of $A_0$ and $A_1$, respectively, listed in non-decreasing order with multiplicity. Then

$$
\sum_{j=1}^\infty |\nu_j - \mu_j| \le \|\mathcal{K}\|_{\mathrm{tr}}.
\tag{43}
$$

*Proof.*
First suppose $T \ge 0$ is bounded, self-adjoint, and trace-class, and let $B \ge 0$ be self-adjoint with compact resolvent, eigenvalues $(b_j)_{j \ge 1}$, and orthonormal eigenbasis $(e_j)_{j \ge 1}$. Then $B + T$ is self-adjoint on $\mathrm{Dom}(B)$ with compact resolvent, eigenvalues $(d_k)_{k \ge 1}$, and orthonormal eigenbasis $(w_k)_{k \ge 1}$. By Courant–Fischer, $d_j \ge b_j$ for all $j \ge 1$. For any $N \ge 1$, put $p_k := \sum_{j=1}^N |\langle e_j, w_k \rangle|^2 \in [0, 1]$, so $\sum_{k=1}^\infty p_k = N$. Since $e_j \in \mathrm{Dom}(B + T)$ and $d_k \ge 0$, Parseval and Tonelli give

$$
\sum_{j=1}^N \langle (B + T) e_j, e_j \rangle = \sum_{k=1}^\infty d_k p_k
= \sum_{k=1}^N d_k + \sum_{k=N+1}^\infty (d_k - d_N) p_k + \sum_{k=1}^N (d_N - d_k)(1 - p_k)
\ge \sum_{k=1}^N d_k.
$$

Thus $\sum_{j=1}^N (d_j - b_j) \le \sum_{j=1}^N \langle T e_j, e_j \rangle \le \mathrm{Tr}(T)$. Now decompose $\mathcal{K} = \mathcal{K}_+ - \mathcal{K}_-$ with $\mathcal{K}_\pm \ge 0$ trace-class and $\mathrm{Tr}(\mathcal{K}_+) + \mathrm{Tr}(\mathcal{K}_-) = \|\mathcal{K}\|_{\mathrm{tr}}$. Let $(\sigma_j)_{j \ge 1}$ be the eigenvalues of $A_0 + \mathcal{K}_+ = A_1 + \mathcal{K}_-$. Then $\sigma_j \ge \mu_j$ and $\sigma_j \ge \nu_j$, so $|\nu_j - \mu_j| \le (\sigma_j - \mu_j) + (\sigma_j - \nu_j)$. Applying the nonnegative case to $(A_0, \mathcal{K}_+)$ and $(A_1, \mathcal{K}_-)$ gives $\sum_{j=1}^N |\nu_j - \mu_j| \le \mathrm{Tr}(\mathcal{K}_+) + \mathrm{Tr}(\mathcal{K}_-) = \|\mathcal{K}\|_{\mathrm{tr}}$ for all $N \ge 1$. Letting $N \to \infty$ gives (43). $\square$

---

*Proof of Theorem 1.*
*(a)* Fix $\rho \in (0, 1)$ and $K \ge 2$. By Lemma 2.3, $j_{2m, n} > 2m$, so $(m, n) \in \mathcal{I}_\rho$ with $j_{2m, n} \le K$ requires $1 \le m \le M := \lfloor K/2 \rfloor$ and $j_{2m, n} \le X_m := \min(K, 2m/\rho)$ (with strict inequality $j_{2m, n} < 2m/\rho$ when $2m/\rho \le K$). If $2m = K$, then $X_m = 2m$ and the count is $0$. For $2m < K$, $X_m > 2m$, and since $Z_{2m}(X_m) - Z_{2m}(X_m^-) \in \{0, 1\}$ (the zeros of $J_{2m}$ are strictly increasing), Lemma 2.3 gives that the count $z_m$ of such $n$ satisfies

$$
\left| z_m - \frac{K}{\pi}\, g_\rho(2m/K) \right| \le 3 + \frac{\log K}{4\pi},
$$

where $g_\rho : [0, 1] \to [0, \infty)$ is defined by $g_\rho(u) := u(\sqrt{\rho^{-2} - 1} - \arccos\rho)$ for $u \in [0, \rho]$ and $g_\rho(u) := \sqrt{1 - u^2} - u\arccos u$ for $u \in [\rho, 1]$ (this also holds when $2m = K$, since $g_\rho(1) = 0$). Note that $g_\rho$ is continuous on $[0, 1]$, $g_\rho(0) = g_\rho(1) = 0$, $g_\rho$ is non-decreasing on $[0, \rho]$ (since $\sqrt{1 - \rho^2} - \rho\arccos\rho = \int_\rho^1 \arccos u\, du > 0$), and $g_\rho'(u) = -\arccos u \le 0$ on $(\rho, 1)$, with $g_\rho(\rho) \le \sqrt{1 - \rho^2} \le 1$. Thus the total variation of $g_\rho$ on $[0, 1]$ is $2 g_\rho(\rho) \le 2$. Bounding $|g_\rho(2m/K) - g_\rho(u)|$ on $[2(m-1)/K, 2m/K]$ and $|g_\rho(u) - g_\rho(1)|$ on $[2M/K, 1]$ by the variation of $g_\rho$ on each subinterval yields

$$
\left| \frac{2}{K} \sum_{m=1}^M g_\rho(2m/K) - \int_0^1 g_\rho(u)\, du \right| \le \frac{2}{K} \cdot 2 = \frac{4}{K}.
$$

Moreover, integrating by parts gives $\int_0^\rho g_\rho(u)\, du = \frac{1}{2}\rho\sqrt{1 - \rho^2} - \frac{1}{2}\rho^2 \arccos\rho$, $\int_\rho^1 \sqrt{1 - u^2}\, du = \frac{1}{2}(\arccos\rho - \rho\sqrt{1 - \rho^2})$, and $-\int_\rho^1 u\arccos u\, du = \frac{1}{2}\rho^2 \arccos\rho - \frac{1}{4}(\arccos\rho + \rho\sqrt{1 - \rho^2})$, whose sum is $\frac{1}{4}(\arccos\rho - \rho\sqrt{1 - \rho^2}) = \frac{1}{2} A_r(\rho)$. Hence $\frac{K^2}{2\pi}\int_0^1 g_\rho(u)\, du = \frac{A_r(\rho)}{4\pi} K^2$, and summing over $1 \le m \le M \le K/2$ gives

$$
\left| N_\rho^{\mathrm{reg}}(K^2) - \frac{A_r(\rho)}{4\pi}\, K^2 \right| \le \frac{K}{2}\left(3 + \frac{\log K}{4\pi}\right) + \frac{2K}{\pi} \le 3 K + \frac{K \log K}{8\pi},
$$

since $3/2 + 2/\pi < 3$. This proves (11).

*(b)* Adopt the notation of Lemma 2.4, with $\kappa = \frac{1}{2}\kappa_0 \rho$. By Lemma 2.1(4), for every integer $k \ge 1$, $\#\{i \in \mathcal{I}_\rho : k \le \alpha_i < k + 1\} \le N_0^{\mathrm{reg}}((k+1)^2) \le (k+1)^2/(4\pi)$. Hence for all $M_0 \ge \max(2, \rho^{-1}\sqrt{3/\eta})$,

$$
\sum_{i \in \mathcal{I}_{\rho, M_0}} (1 + E_i)\, e^{-\kappa_0 \rho \alpha_i}
\le e^{-\kappa M_0} \sum_{k=1}^\infty \frac{(k+1)^2}{4\pi}\bigl(1 + (k+1)^2\bigr) e^{-\kappa k}
\le C_2 e^{-\kappa M_0},
$$

where $C_2$ depends only on $(w_2, \rho)$. Put $\mathcal{I} := \mathcal{I}_{\rho, M_0}$, $\ell^2 := \ell^2(\mathcal{I})$ with standard orthonormal basis $(\delta_i)_{i \in \mathcal{I}}$, and define $(\Delta_G)_{ij} := \langle v_j, v_i \rangle - \delta_{ij}$ (real symmetric). By (42),

$$
\delta_0 := \sum_{i, j \in \mathcal{I}} (1 + E_i)(1 + E_j) |(\Delta_G)_{ij}|
\le \frac{C_2^2}{\gamma_0^2 \rho^2}\, e^{-2\kappa M_0}, \qquad
\delta_1 := \sum_{i \in \mathcal{I}} \|r_i\|_{L^2(Q)} \le C_1 C_2 e^{-\kappa M_0}.
$$

Set $C := 12 C_2^2/(\gamma_0^2 \rho^2) + 6 C_1 C_2$, and choose $M_* \ge \max(2, \rho^{-1}\sqrt{3/\eta})$ large enough that for all $M_0 \ge M_*$, we have $\delta_0 \le 1/4$ and $C e^{-\kappa M_0} \le 1$ (so also $12\delta_0 + 6\delta_1 \le C e^{-\kappa M_0} \le 1$).

Recall that any operator $T$ on $\ell^2$ with matrix $(T_{ij})$ satisfies $\|T\|_{\mathrm{op}} \le \|T\|_{\mathrm{tr}} \le \sum_{i,j} |T_{ij}|$. Thus $\Delta_G$, $(I + D)\Delta_G$, $\Delta_G(I + D)$, and $(I + D)\Delta_G(I + D)$ all extend to bounded trace-class operators on $\ell^2$ of trace norm at most $\delta_0 \le 1/4$. In particular, $G := I + \Delta_G$ satisfies $\frac{3}{4} I \le G \le \frac{5}{4} I$, so the synthesis map $S c := \sum_{i \in \mathcal{I}} c_i v_i$ defines a bounded operator $S : \ell^2 \to L^2(Q_{r_0})$ with $S^* S = G$ and closed range $V := S(\ell^2) \subset L^2(Q_{r_0})$. Using the binomial series $G^{-1/2} = I + F_-$ and $G^{1/2} = I + F_+$, where $F_\pm := \sum_{k=1}^\infty \binom{\pm 1/2}{k} \Delta_G^k$ and $|\binom{\pm 1/2}{k}| \le 1$ for all $k \ge 1$ (indeed, $|\binom{-1/2}{k}| = \prod_{s=1}^k \frac{2s-1}{2s} \le 1$ and $|\binom{1/2}{k}| = \frac{1}{2k-1}|\binom{-1/2}{k}| \le 1$), we obtain for every $k \ge 1$ that $\|(I + D)\Delta_G^k(I + D)\|_{\mathrm{tr}} \le \delta_0^k$ (writing $(I + D)\Delta_G^k(I + D) = ((I+D)\Delta_G)\Delta_G^{k-2}(\Delta_G(I+D))$ for $k \ge 2$). Hence

$$
\|(I + D) F_\pm (I + D)\|_{\mathrm{tr}} \le \sum_{k=1}^\infty \delta_0^k = \frac{\delta_0}{1 - \delta_0} \le \frac{4}{3}\delta_0.
$$

In particular, $F_\pm$ maps $\ell^2$ into $\mathrm{Dom}(D) = \{c \in \ell^2 : \sum_i E_i^2 |c_i|^2 < \infty\}$, so $G^{\pm 1/2}$ maps $\mathrm{Dom}(D)$ into $\mathrm{Dom}(D)$, and $\|G^{-1/2}\|_{\mathrm{op}} \le (3/4)^{-1/2} < 2$. Set $U := S G^{-1/2} : \ell^2 \to V$; then $U^* U = I$ and $\mathrm{ran}\, U = V$, so $U$ is unitary. Viewing $U$ as an isometry into $L^2(\Omega_w)$ (for any $w \in (0, w_2]$), let $P_V := U U^*$ and $P_\perp := I - P_V$.

Define $R_0^{\mathrm{op}} : \ell^2 \to L^2(Q_{r_0})$ by $R_0^{\mathrm{op}} c := \sum_{i \in \mathcal{I}} c_i r_i$; then $\|R_0^{\mathrm{op}}\|_{\mathrm{tr}} \le \sum_i \|r_i\|_{L^2} = \delta_1$. For finitely supported $c \in \ell^2$, $S c \in \mathrm{Dom}(H(w))$ and $H(w) S c = S D c + R_0^{\mathrm{op}} c$. Because $H(w)$ is closed and $S, R_0^{\mathrm{op}}$ are bounded, the same holds for all $c \in \mathrm{Dom}(D)$. For any $a \in \mathrm{Dom}(D)$, setting $c = G^{-1/2} a \in \mathrm{Dom}(D)$ gives $U a \in \mathrm{Dom}(H(w))$ and

$$
H(w) U a = S D G^{-1/2} a + R_0^{\mathrm{op}} G^{-1/2} a = U D a + U(F_+ D + D F_- + F_+ D F_-) a + R_0^{\mathrm{op}} G^{-1/2} a
$$

(using $S = U G^{1/2}$). Since $\|D(I + D)^{-1}\|_{\mathrm{op}} \le 1$ and $\|(I + D)^{-1}\|_{\mathrm{op}} \le 1$, we have $\|F_+ D\|_{\mathrm{tr}} \le \frac{4}{3}\delta_0$, $\|D F_-\|_{\mathrm{tr}} \le \frac{4}{3}\delta_0$, $\|F_-\|_{\mathrm{op}} \le \frac{4}{3}\delta_0$, and $\|F_+ D F_-\|_{\mathrm{tr}} \le \|F_+ D\|_{\mathrm{tr}} \|F_-\|_{\mathrm{op}} \le \frac{16}{9}\delta_0^2 \le \frac{4}{9}\delta_0$; thus the operator $W_1 := U(F_+ D + D F_- + F_+ D F_-) U^* + R_0^{\mathrm{op}} G^{-1/2} U^*$ extends to a trace-class operator on $L^2(Q_{r_0})$ (independent of $w$) with $\|W_1\|_{\mathrm{tr}} \le 4\delta_0 + 2\delta_1$, and $H(w) x = U D U^* x + W_1 x$ for all $x \in U(\mathrm{Dom}(D))$.

Set $\mathcal{K}_V := P_V W_1 P_V$, $B := P_\perp W_1 P_V = P_\perp R_0^{\mathrm{op}} G^{-1/2} U^*$, and $\mathcal{K}_{\rho, M_0} := \mathcal{K}_V + B + B^*$. Because $V$ and $\mathrm{ran}\, R_0^{\mathrm{op}}$ lie in $L^2(Q_{r_0})$, $\mathcal{K}_{\rho, M_0}$ maps $L^2(Q_{r_0})$ into itself, vanishes on $L^2(\Omega_w \setminus Q_{r_0})$, and is independent of $w \in (0, w_2]$. For all $x, y \in U(\mathrm{Dom}(D))$ (dense in $V$), $\langle \mathcal{K}_V x, y \rangle = \langle H(w) x, y \rangle - \langle U D U^* x, y \rangle$ is Hermitian symmetric, so $\mathcal{K}_V = \mathcal{K}_V^*$ and $\mathcal{K}_{\rho, M_0}$ is self-adjoint. Moreover,

$$
\|\mathcal{K}_{\rho, M_0}\|_{\mathrm{tr}} \le \|\mathcal{K}_V\|_{\mathrm{tr}} + 2\|B\|_{\mathrm{tr}} \le 3\|W_1\|_{\mathrm{tr}} \le 12\delta_0 + 6\delta_1 \le C e^{-\kappa M_0} \le 1.
$$

Put $T := H(w) - \mathcal{K}_{\rho, M_0}$, which is self-adjoint with $\mathrm{Dom}(T) = \mathrm{Dom}(H(w))$. For every $a \in \mathrm{Dom}(D)$, since $B^* U a = 0$, we have $T(U a) = H(w) U a - (\mathcal{K}_V + B) U a = H(w) U a - W_1 U a = U D a$. Therefore, for every $u \in \mathrm{Dom}(T)$ and every $a \in \mathrm{Dom}(D)$,

$$
\langle U^* u, D a \rangle = \langle u, T(U a) \rangle = \langle T u, U a \rangle = \langle U^* T u, a \rangle.
$$

By self-adjointness of $D$, $U^* u \in \mathrm{Dom}(D)$ and $D U^* u = U^* T u$. Thus $P_V u = U U^* u \in U(\mathrm{Dom}(D)) \subset \mathrm{Dom}(T)$ and $T(P_V u) = U D U^*(P_V u) = P_V T u$. Consequently, $P_\perp u = u - P_V u \in \mathrm{Dom}(H(w)) \cap V^\perp$ and $T(P_\perp u) = P_\perp T u \in V^\perp$. Hence $T$ decomposes orthogonally as $(U D U^*) \oplus T_\perp$, where $T_\perp$ is self-adjoint on $V^\perp$ with $\mathrm{Dom}(T_\perp) = \mathrm{Dom}(H(w)) \cap V^\perp$. For $y \in \mathrm{Dom}(T_\perp)$, $\mathcal{K}_{\rho, M_0} y = B^* y \in V$, so $T_\perp y = P_\perp H(w) y$.

Let $\mathcal{D}_w := H_0^1(\Omega_w) \cap V^\perp$. Since $V^\perp$ is closed in $L^2(\Omega_w)$, $\mathcal{D}_w$ is closed in $H_0^1(\Omega_w)$, and since $\mathrm{Dom}(T_\perp) \subset \mathcal{D}_w$ is dense in $V^\perp$, $\mathcal{D}_w$ is dense in $V^\perp$. Let $H_c(w)$ be the Friedrichs operator of $\mathfrak{q}_w|_{\mathcal{D}_w}$ on $V^\perp$. For every $y \in \mathrm{Dom}(T_\perp)$ and every $z \in \mathcal{D}_w$, $\mathfrak{q}_w(y, z) = \langle H(w) y, z \rangle = \langle P_\perp H(w) y, z \rangle = \langle T_\perp y, z \rangle$, so $T_\perp \subset H_c(w)$ by the first representation theorem. Since both $T_\perp$ and $H_c(w)$ are self-adjoint on $V^\perp$, $T_\perp = H_c(w)$, proving (12). Because $\mathcal{D}_w \hookrightarrow L^2(\Omega_w)$ is compact and $\mathfrak{q}_w(y, y) \ge \lambda_1(w)\|y\|^2$, $H_c(w)$ has compact resolvent and strictly positive eigenvalues $\gamma_1(w) \le \gamma_2(w) \le \cdots \to \infty$ (and $H_0(w) \ge 0$ has compact resolvent since $E_i \to \infty$). Applying Lemma 2.5 to $A_0 = H_0(w)$ and $\mathcal{K} = \mathcal{K}_{\rho, M_0}$ yields (13).

*(c)* Fix $w \in (0, 1)$, $0 < \varepsilon < s$, and $\rho \in (w, 1)$. Put $w_2 := (w + \rho)/2$ and apply (b) with $M_0 := M_*(w_2, \rho)$, so $\sum_{j=1}^\infty |\lambda_j(w) - \lambda_j^0(w)| \le 1$. By Lemma 2.1(3), for all $\lambda \ge 16$, $0 < \bar N_w'(\lambda) < 1/2$. Let $K \ge 15$ and set $J_K := \{j \ge 1 : 17 \le \lambda_j^0(w) \le K^2 - 1\}$. For every $j \in J_K$, we have $16 \le \lambda_j(w) \le K^2$ (since $|\lambda_j(w) - \lambda_j^0(w)| \le 1$), so $|\bar N_w(\lambda_j(w)) - \bar N_w(\lambda_j^0(w))| \le \frac{1}{2}|\lambda_j(w) - \lambda_j^0(w)|$, and both $(\tilde e_j(w))_{j \in J_K}$ and $(\bar N_w(\lambda_j^0(w)))_{j \in J_K}$ are sorted in non-decreasing order of $j$. Since $J_K$ is a contiguous block of indices in $\{1, \dots, N_w(K^2)\}$, and $\#\{j \in J_K : |\bar N_w(\lambda_j(w)) - \bar N_w(\lambda_j^0(w))| > \varepsilon/2\} \le 1/\varepsilon$ by (13), Lemma 2.2(4) gives

$$
(N_w(K^2) - 1) F_{w,K}(s) \ge g_\le\bigl((\tilde e_j(w))_{j \in J_K};\, s\bigr)
\ge g_\le\bigl((\bar N_w(\lambda_j^0(w)))_{j \in J_K};\, s - \varepsilon\bigr) - \frac{2}{\varepsilon}.
$$

Set $R_K' := (E_i)_{i \in \mathcal{I}_{\rho, M_0},\, E_i \le K^2 - 1}$ (every $E_i > 19 > 17$ by Lemma 2.1(4)). Then $\bar N_w(R_K')$ is a sub-multiset of both $(\bar N_w(\lambda_j^0(w)))_{j \in J_K}$ and $\tilde R_{w,K} := (\bar N_w(E_i))_{i \in \mathcal{I}_w,\, E_i \le K^2}$. By Lemma 2.2(1),

$$
g_\le\bigl((\bar N_w(\lambda_j^0(w)))_{j \in J_K};\, s - \varepsilon\bigr)
\ge g_\le\bigl(\bar N_w(R_K');\, s - \varepsilon\bigr)
\ge g_\le(\tilde R_{w,K};\, s - \varepsilon) - 2\bigl(N_w^{\mathrm{reg}}(K^2) - \# R_K'\bigr).
$$

By (11), $N_w^{\mathrm{reg}}(K^2) - \# R_K' \le \frac{A_r(w) - A_r(\rho)}{4\pi} K^2 + O(K \log K) + N_0^{\mathrm{reg}}(M_0^2)$, and $(N_w^{\mathrm{reg}}(K^2) - 1)/(N_w(K^2) - 1) \to \mu_r(w)$ by Lemma 2.1(5). Dividing by $N_w(K^2) - 1$ and taking $\liminf_{K \to \infty}$ gives

$$
\liminf_{K \to \infty} \bigl(F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s - \varepsilon)\bigr) \ge -\frac{2(A_r(w) - A_r(\rho))}{A(w)} \ge -\frac{2(\rho - w)}{A(w)}.
$$

Letting $\rho \downarrow w$ proves (14). For the final assertion, if $\rho \in (w, 1)$ and $s > 0$, put $\tau := \beta_w s / 2$. Since $0 < \bar N_w'(\lambda) < \beta_w^{-1}$ on $[16, \infty)$ (with every $E_i > 19$) and $R_\rho \subset R_w$, Lemma 2.2(1) gives $g_\le(\tilde R_{w,K}; s/2) \ge g_\le((E_i)_{i \in \mathcal{I}_\rho,\, E_i \le K^2}; \tau)$, so (14) (with $\varepsilon = s/2$) yields $\limsup_{K \to \infty} F_{w,K}(s) \ge (A_r(\rho)/A(w)) \limsup_{K \to \infty} F_{\rho, K}^{\mathrm{raw}}(\tau) \ge (A_r(\rho)/A(w))\alpha_0$. Since $F_{\mathrm{BR}}(s; \mu_c(w)) \to F_{\mathrm{BR}}(0; \mu_c(w)) = 0$ as $s \downarrow 0$ (Lemma 6.4), $\limsup_{K \to \infty} \sup_{u \ge 0} |F_{w,K}(u) - F_{\mathrm{BR}}(u; \mu_c(w))| \ge (A_r(\rho)/A(w))\alpha_0 - F_{\mathrm{BR}}(s; \mu_c(w))$, and sending $s \downarrow 0$ concludes the proof. $\square$

---

**Lemma 2.6 (Cluster-wise matching of quasimodes into shrinking windows).**
Define the Borel set

$$
W^{(0)} := \bigcup_{i \in \mathcal{I}_0} \bigl[E_i - E_i^{-3},\, E_i + E_i^{-3}\bigr].
\tag{44}
$$

For every $0 < w_2 < \rho < 1$, there exists $M_{**} = M_{**}(w_2, \rho) \ge M_*(w_2, \rho)$ such that for every $w \in (0, w_2]$ and every $K \ge \max(15, M_{**}^2)$, putting $\mathcal{S}_{\rho, K} := \{i \in \mathcal{I}_\rho : K \le E_i \le K^2 - 1\}$, there exists an injection $\iota : \mathcal{S}_{\rho, K} \to \{j \ge 1 : \lambda_j(w) \in W^{(0)} \cap [K - 1, K^2]\}$ satisfying

$$
\bigl| \lambda_{\iota(i)}(w) - E_i \bigr| \le 2 K^{-1} \qquad \text{for all } i \in \mathcal{S}_{\rho, K}.
\tag{45}
$$

*Proof.*
With the notation of Lemma 2.4, choose $M_{**} \ge M_*(w_2, \rho)$ so large that $\sum_{i \in \mathcal{I}_{\rho, M_{**}}} E_i^3 \|r_i\|_{L^2} \le 1/4$ (possible since $E_i^3 \|r_i\|_{L^2} \le C_1 \alpha_i^7 e^{-\kappa_0 \rho \alpha_i}$ and $N_0^{\mathrm{reg}}((k+1)^2) \le (k+1)^2/(4\pi)$). Note that $\sum_{i, j \in \mathcal{I}_{\rho, M_{**}}} |\langle v_i, v_j \rangle - \delta_{ij}| \le \delta_0 \le 1/4$ since $M_{**} \ge M_*$. For $K \ge \max(15, M_{**}^2)$, every $i \in \mathcal{S}_{\rho, K}$ satisfies $\alpha_i \ge \sqrt{K} \ge M_{**}$ and $E_i^{-3} \le K^{-3} < 1$, so $[E_i - E_i^{-3}, E_i + E_i^{-3}] \subset W^{(0)} \cap [K - 1, K^2]$.

Let $J_1, \dots, J_q$ be the pairwise disjoint connected components (closed intervals) of $\bigcup_{i \in \mathcal{S}_{\rho, K}} [E_i - E_i^{-3}, E_i + E_i^{-3}]$, and put $\mathcal{S}_\ell := \{i \in \mathcal{S}_{\rho, K} : E_i \in J_\ell\}$, $m_\ell := \#\mathcal{S}_\ell$. Since $m_\ell \le N_0^{\mathrm{reg}}(K^2) \le K^2/(4\pi) \le K^2$, we have $|J_\ell| \le \sum_{i \in \mathcal{S}_\ell} 2 E_i^{-3} \le 2 m_\ell K^{-3} \le 2 K^{-1}$. Let $\Pi_\ell$ be the spectral projection of $H(w)$ onto $J_\ell$. For each $i \in \mathcal{S}_\ell$, $\mathrm{dist}(E_i, \mathbb{R} \setminus J_\ell) \ge E_i^{-3}$, so by the spectral theorem $\|(I - \Pi_\ell) v_i\|_{L^2} \le E_i^3 \|(H(w) - E_i) v_i\|_{L^2} = E_i^3 \|r_i\|_{L^2}$. Hence, for all $i, i' \in \mathcal{S}_\ell$,

$$
\bigl| \langle \Pi_\ell v_i, \Pi_\ell v_{i'} \rangle - \delta_{ii'} \bigr|
\le \bigl| \langle v_i, v_{i'} \rangle - \delta_{ii'} \bigr| + \|(I - \Pi_\ell) v_i\|_{L^2} \|(I - \Pi_\ell) v_{i'}\|_{L^2}.
$$

Summing over $i, i' \in \mathcal{S}_\ell$ gives at most $\frac{1}{4} + (\frac{1}{4})^2 = \frac{5}{16} < 1$. Thus the Gram matrix of $(\Pi_\ell v_i)_{i \in \mathcal{S}_\ell}$ is invertible, so $\#\{j \ge 1 : \lambda_j(w) \in J_\ell\} = \mathrm{rank}\, \Pi_\ell \ge m_\ell$. Selecting $m_\ell$ distinct indices $j$ with $\lambda_j(w) \in J_\ell$ for each $\ell = 1, \dots, q$ (disjoint across $\ell$ because the $J_\ell$ are disjoint) yields an injection $\iota$ with $|\lambda_{\iota(i)}(w) - E_i| \le |J_\ell| \le 2 K^{-1}$. $\square$

---

## 3. Domain Variation, Hadamard Formula, and the Coarea Identity

For a real-valued function $X \in C^\infty(\mathbb{R}^2)$ with bounded derivatives, write $M_X := \|X_x\|_\infty + \|X_y\|_\infty$ and $\Phi_s(x, y) := (x + s X(x, y), y)$. For $w \in (0, 1)$ and $\lambda \in \mathbb{R}$, define the Hermitian sesquilinear form on $H_0^1(\Omega_w)$:

$$
q_{X, \lambda}(v, z) := \int_{\Omega_w} \Bigl[ X_x \bigl(v_x \overline{z_x} - v_y \overline{z_y} + \lambda v \overline{z}\bigr) + X_y \bigl(v_x \overline{z_y} + v_y \overline{z_x}\bigr) \Bigr] dx\, dy.
\tag{46}
$$

**Lemma 3.1 (Horizontal deformations, exact pullback identity, and Lipschitz continuity).**
1. Let $X \in C^\infty(\mathbb{R}^2; \mathbb{R})$ satisfy $M_X < \infty$ and let $|s| M_X \le 1/2$. Then $\Phi_s : \mathbb{R}^2 \to \mathbb{R}^2$ is a $C^\infty$ diffeomorphism with Jacobian $J_s = 1 + s X_x \ge 1/2$. For every $w \in (0, 1)$, every $v \in H_0^1(\Omega_w)$, and every $\lambda \in \mathbb{R}$, setting $\tilde v := v \circ \Phi_s^{-1} \in H_0^1(\Phi_s(\Omega_w))$, we have

$$
\int_{\Phi_s(\Omega_w)} |\nabla \tilde v|^2\, dx\, dy - \lambda \int_{\Phi_s(\Omega_w)} |\tilde v|^2\, dx\, dy
= \int_{\Omega_w} \bigl(|\nabla v|^2 - \lambda |v|^2\bigr)\, dx\, dy
- s\, q_{X, \lambda}(v, v)
+ s^2 \int_{\Omega_w} \frac{X_x^2 + X_y^2}{1 + s X_x}\, |v_x|^2\, dx\, dy,
\tag{47}
$$

   and $\int_{\Phi_s(\Omega_w)} |\tilde v|^2\, dx\, dy = \int_{\Omega_w} (1 + s X_x)|v|^2\, dx\, dy$.
2. *(Full-domain deformation.)* Let $0 < w_1 \le w_2 < 1$ and $0 < \eta < \min(w_1/2, (1 - w_2)/4)$. Let $\alpha \in C_c^\infty((0, w_2 + \eta))$ satisfy $0 \le \alpha \le 1$ and $\alpha \equiv 1$ on $[w_1 - \eta/4, w_2 + \eta/4]$, and let $\beta \in C^\infty(\mathbb{R})$ satisfy $0 \le \beta \le 1$, $\beta(y) = 1$ for $y \le 0$, and $\beta(y) = 0$ for $y \ge \eta$. Put $X(x, y) := \alpha(x)\beta(y)$. Then for every $w \in [w_1, w_2]$ and every $s$ with $|s| \le \min(\eta/4, (2 M_X)^{-1})$, we have $\Phi_s(\Omega_w) = \Omega_{w+s}$, and $\Phi_s$ is the identity on $\{(x, y) \in Q : x^2 + y^2 \ge (w_2 + 2\eta)^2\}$.
3. *(Stem-only deformation.)* Fix $w \in (0, 1)$, let $\phi \in C^\infty(\mathbb{R})$ satisfy $0 \le \phi \le 1$, $\phi(x) = 0$ for $x \le w/4$, and $\phi(x) = 1$ for $x \ge 3w/4$, and let $\psi \in C_c^\infty((-1, 0))$ satisfy $0 \le \psi \le 1$. Put $X^{\mathrm{in}}(x, y) := \phi(x)\psi(y)$. Then for every $s \in (0, 1 - w)$ with $s M_{X^{\mathrm{in}}} \le 1/2$, we have $\Phi_s(\Omega_w) \subset \Omega_{w+s}$, and $\Phi_s$ is the identity on $Q$.
4. *(Uniform Lipschitz continuity and measurability.)* For every $0 < w_1 < w_2 < 1$, with $X$ as in (2) and $C_I := 4 M_X$, every $j \ge 1$ and $w_1 \le u \le v \le w_2$ satisfy

$$
0 \le \log \lambda_j(u) - \log \lambda_j(v) \le C_I (v - u).
\tag{48}
$$

   If in addition $\rho \in (w_2, 1)$ and $\eta < (\rho - w_2)/6$, then for every $M_0 \ge M_*(w_2, \rho)$ and every $k \ge 1$, the eigenvalues $\gamma_k$ of $H_c$ from Theorem 1(b) satisfy $0 \le \log \gamma_k(u) - \log \gamma_k(v) \le C_I (v - u)$ (with $C_I$ independent of $M_0$ and $k$). Consequently, $I_{\mathrm{diff}}$ is a Borel subset of $(0, 1)$ with $|I_{\mathrm{diff}}| = 1$, each $\lambda_j'$ is Borel measurable on $I_{\mathrm{diff}}$, and $\{w \in (0, 1) : j \in \mathcal{C}_{w,\varepsilon}\}$ is Borel for all $j \ge 1$ and $\varepsilon \in (0, 1)$.

*Proof.*
(1) Since $|s X_x| \le |s| M_X \le 1/2$, for each fixed $y \in \mathbb{R}$ the map $x \mapsto x + s X(x, y)$ has derivative $J_s = 1 + s X_x \ge 1/2$, hence maps $\mathbb{R}$ strictly monotonically onto $\mathbb{R}$. Since $\det D\Phi_s = J_s \ge 1/2$ and $D\Phi_s, D\Phi_s^{-1}$ are uniformly bounded, $\Phi_s$ is a global $C^\infty$ diffeomorphism and $v \mapsto \tilde v = v \circ \Phi_s^{-1}$ maps $H_0^1(\Omega_w)$ bijectively onto $H_0^1(\Phi_s(\Omega_w))$ (by mapping $C_c^\infty(\Omega_w)$ onto $C_c^\infty(\Phi_s(\Omega_w))$ and passing to the closure). Differentiating $v(x, y) = \tilde v(x + s X(x, y), y)$ gives $v_x = J_s (\tilde v_x \circ \Phi_s)$ and $v_y = s X_y (\tilde v_x \circ \Phi_s) + (\tilde v_y \circ \Phi_s)$, so $\tilde v_x \circ \Phi_s = J_s^{-1} v_x$ and $\tilde v_y \circ \Phi_s = v_y - s J_s^{-1} X_y v_x$. Hence

$$
J_s\bigl(|\tilde v_x \circ \Phi_s|^2 + |\tilde v_y \circ \Phi_s|^2\bigr)
= \frac{1 + s^2 X_y^2}{1 + s X_x}|v_x|^2 + (1 + s X_x)|v_y|^2 - 2 s X_y \operatorname{Re}(v_x \overline{v_y}).
$$

Substituting the exact identity $\frac{1 + s^2 X_y^2}{1 + s X_x} = 1 - s X_x + s^2 \frac{X_x^2 + X_y^2}{1 + s X_x}$, changing variables in $\int_{\Phi_s(\Omega_w)} (|\nabla \tilde v|^2 - \lambda |\tilde v|^2)$, and recalling (46) gives (47).

(2) On $\{y \ge 0\}$, $\mathrm{supp}\, X \subset [0, w_2 + \eta] \times [0, \eta]$, where $x^2 + y^2 \le (w_2 + \eta)^2 + \eta^2 < (w_2 + 2\eta)^2 < 1$ (since $2\eta^2 < 2 w_2 \eta + 4\eta^2$ and $\eta < (1 - w_2)/4$). Thus $\Phi_s = \mathrm{id}$ on $Q \cap \{x^2 + y^2 \ge (w_2 + 2\eta)^2\}$. For each $y \in (-1, 0]$, $\beta(y) = 1$, $\alpha(0) = 0$, and $\alpha(w) = 1$, so the strictly increasing map $x \mapsto x + s\alpha(x)$ maps $(0, w)$ onto $(0, w + s)$ (note $w + s \in (0, 1)$ since $|s| \le \eta/4$). For $y \in (0, \eta)$, $\sqrt{1 - y^2} > w_2 + \eta$, so $\alpha(0) = \alpha(\sqrt{1 - y^2}) = 0$ and $x \mapsto x + s\alpha(x)\beta(y)$ maps $(0, \sqrt{1 - y^2})$ onto itself; for $y \in [\eta, 1)$, $\beta(y) = 0$. Since $\Phi_s$ preserves $y$, $\Phi_s(\Omega_w) = \Omega_{w+s}$.

(3) For $y \ge 0$, $\psi(y) = 0$, so $\Phi_s = \mathrm{id}$ on $Q$ and on $\{y = 0\}$. For $y \in (-1, 0)$, $x \mapsto x + s\phi(x)\psi(y)$ is strictly increasing and maps $(0, w)$ onto $(0, w + s\psi(y)) \subset (0, w + s)$ since $0 \le \psi(y) \le 1$ and $s > 0$.

(4) For $u \le v$, extension by zero embeds $H_0^1(\Omega_u) \subset H_0^1(\Omega_v)$ (and $H_0^1(\Omega_u) \cap V^\perp \subset H_0^1(\Omega_v) \cap V^\perp$ since $V \subset L^2(Q_{r_0}) \subset L^2(\Omega_u)$), so Courant–Fischer gives $\lambda_j(v) \le \lambda_j(u)$ and $\gamma_k(v) \le \gamma_k(u)$. For $w \in [w_1, w_2]$ and $s = -t$ with $0 < t \le \min(\eta/4, (2 M_X)^{-1})$ and $w - t \ge w_1$, applying (47) with $\lambda = 0$ and $1 + s X_x \ge 1/2$ gives, for every nonzero $v \in H_0^1(\Omega_w)$,

$$
\int_{\Omega_{w-t}} |\nabla \tilde v|^2 \le \bigl(1 + t M_X + 2 t^2 M_X^2\bigr) \int_{\Omega_w} |\nabla v|^2 \le (1 + 2 M_X t) \int_{\Omega_w} |\nabla v|^2 \le e^{2 M_X t} \int_{\Omega_w} |\nabla v|^2,
$$

and $\int_{\Omega_{w-t}} |\tilde v|^2 \ge (1 - M_X t)\int_{\Omega_w} |v|^2 \ge e^{-2 M_X t}\int_{\Omega_w} |v|^2$ (since $h(\tau) := 1 - \tau - e^{-2\tau}$ is concave on $[0, 1/2]$ with $h(0) = 0$ and $h(1/2) = 1/2 - e^{-1} > 0$). When $\eta < (\rho - w_2)/6$, $w_2 + 2\eta < w_2 + (\rho - w_2)/3 = r_0$, so $\Phi_s = \mathrm{id}$ on $Q_{r_0}$, whence $\langle \tilde v, z \rangle = \langle v, z \rangle = 0$ for all $v \in V^\perp$ and $z \in V$. Applying Courant–Fischer to the image of the first $j$ (resp. $k$) eigenfunctions gives $\lambda_j(w - t) \le e^{4 M_X t} \lambda_j(w)$ (resp. $\gamma_k(w - t) \le e^{4 M_X t} \gamma_k(w)$). Subdividing $[u, v]$ into steps of length at most $\min(\eta/4, (2 M_X)^{-1})$ proves (48).

Covering $(0, 1)$ by $[1/m, 1 - 1/m]$ ($m \ge 3$), each $\lambda_j$ is locally Lipschitz, hence differentiable a.e. by Rademacher's theorem. Since $\lambda_j$ is continuous, its four Dini derivatives at $w \in (0, 1)$ equal $\lim_{n \to \infty} \sup_{q \in \mathbb{Q} \cap (0, 1/n),\, w + q < 1} (\lambda_j(w + q) - \lambda_j(w))/q$ (and analogously with $\inf$ and $q \in \mathbb{Q} \cap (-1/n, 0)$ with $w + q > 0$), which are Borel measurable. Thus $I_{\mathrm{diff}}$ (the countable intersection over $j \ge 1$ of the sets where all four Dini derivatives are finite and equal) is Borel of measure $1$, $\lambda_j'$ is Borel on $I_{\mathrm{diff}}$, and $\{w : j \in \mathcal{C}_{w,\varepsilon}\}$ is Borel. $\square$

---

**Lemma 3.2 (Interior Hadamard formulas at differentiability points).**
Let $w \in I_{\mathrm{diff}}$, let $j \ge 1$, and let $u \in \mathrm{Dom}(H(w))$ be any normalized eigenfunction with $H(w) u = \lambda_j(w) u$ and $\|u\|_{L^2(\Omega_w)} = 1$.
1. For every stem-only field $X^{\mathrm{in}} = \phi \psi$ as in Lemma 3.1(3), $-\lambda_j'(w) \ge q_{X^{\mathrm{in}}, \lambda_j(w)}(u, u)$.
2. For every full-domain field $X = \alpha \beta$ as in Lemma 3.1(2) (with $w \in [w_1, w_2]$), $-\lambda_j'(w) = q_{X, \lambda_j(w)}(u, u)$.
3. For any $0 < w_2 < \rho < 1$ and $M_0 \ge M_*(w_2, \rho)$, at every $w \in (0, w_2)$ where all $\gamma_k$ ($k \ge 1$) are differentiable, for every $k \ge 1$, every normalized eigenfunction $\tilde u \in \mathrm{Dom}(H_c(w))$ with $H_c(w)\tilde u = \gamma_k(w)\tilde u$, and every $X^{\mathrm{in}}$ as in Lemma 3.1(3), we have $-\gamma_k'(w) \ge q_{X^{\mathrm{in}}, \gamma_k(w)}(\tilde u, \tilde u)$.

*Proof.*
We prove a single estimate covering all three statements. Consider either $H(w)$ (with form domain $\mathcal{D}_w = H_0^1(\Omega_w)$ and eigenvalues $\mu_n = \lambda_n$) or $H_c(w)$ (with $\mathcal{D}_w = H_0^1(\Omega_w) \cap V^\perp$ and $\mu_n = \gamma_n$). Fix $j \ge 1$ and a normalized eigenfunction $u$ for $\lambda := \mu_j(w)$. Let $p := \min\{n \ge 1 : \mu_n(w) = \lambda\}$. Because $\mu_j - \mu_p \ge 0$ everywhere in a neighborhood of $w$, vanishes at $w$, and is differentiable at $w$, we have $\mu_j'(w) = \mu_p'(w)$.

Let $e_1, \dots, e_{p-1}$ be orthonormal eigenfunctions for $\mu_1(w), \dots, \mu_{p-1}(w)$ (empty if $p = 1$). Then $u \perp \mathrm{span}(e_1, \dots, e_{p-1})$, and if $p > 1$ the spectral gap $g := \lambda - \mu_{p-1}(w)$ is strictly positive (set $g := 1$ if $p = 1$). Let $Y \in \{X^{\mathrm{in}}, X\}$ and let $s \ne 0$ be small enough that $|s| M_Y \le 1/2$, $\Phi_s(\Omega_w) \subset \Omega_{w+s}$, and $v \mapsto \tilde v = v \circ \Phi_s^{-1}$ maps $\mathcal{D}_w$ into $\mathcal{D}_{w+s}$ (extending by zero from $\Phi_s(\Omega_w)$ to $\Omega_{w+s}$; in case (3), we also take $w + s \in (0, w_2)$, and $\Phi_s = \mathrm{id}$ on $Q \supset Q_{r_0}$, preserving $V^\perp$).

Consider the $p$-dimensional subspace $\mathcal{S} := \mathrm{span}(e_1, \dots, e_{p-1}, u) \subset \mathcal{D}_w$. Every $v \in \mathcal{S}$ with $\|v\|_{L^2(\Omega_w)} = 1$ writes as $v = v_- + c u$ with $v_- \in \mathrm{span}(e_1, \dots, e_{p-1})$, $c \in \mathbb{C}$, $\|v_-\|^2 + |c|^2 = 1$, $\|\nabla v_-\|^2 \le \lambda \|v_-\|^2$, $\|\nabla v\|^2 \le \lambda$, and $\int_{\Omega_w} (|\nabla v|^2 - \lambda |v|^2) \le -g \|v_-\|^2$. By (46) and Cauchy–Schwarz, $|q_{Y, \lambda}(a, b)| \le M_Y (\|\nabla a\|\|\nabla b\| + \lambda \|a\|\|b\|) \le 2 M_Y \lambda \|a\|\|b\|$ for all $a, b \in \mathcal{S}$. Put $C_p := 4 M_Y \lambda$. Using $|c|^2 = 1 - \|v_-\|^2$ and (47),

$$
\int_{\Phi_s(\Omega_w)} |\nabla \tilde v|^2 - \lambda \int_{\Phi_s(\Omega_w)} |\tilde v|^2
\le -g \|v_-\|^2 - s\, q_{Y, \lambda}(u, u) + |s| C_p \|v_-\| + |s| C_p \|v_-\|^2 + 2 s^2 M_Y^2 \lambda.
$$

By Young's inequality, $|s| C_p \|v_-\| \le \frac{g}{2}\|v_-\|^2 + \frac{C_p^2}{2g} s^2$. Hence, for $|s| \le g/(2 C_p)$ (with $C_p > 0$; if $M_Y = 0$ then $q_{Y,\lambda} = 0$ and the bound is trivial),

$$
\int_{\Phi_s(\Omega_w)} |\nabla \tilde v|^2 - \lambda \int_{\Phi_s(\Omega_w)} |\tilde v|^2
\le -s\, q_{Y, \lambda}(u, u) + C_p' s^2, \qquad C_p' := \frac{C_p^2}{2g} + 2 M_Y^2 \lambda.
$$

Since $\int_{\Phi_s(\Omega_w)} |\tilde v|^2 = 1 + O(|s|)$ (specifically, $|\int |\tilde v|^2 - 1| \le M_Y |s| \le 1/2$), dividing by $\int_{\Phi_s(\Omega_w)} |\tilde v|^2$ gives

$$
\frac{\int_{\Phi_s(\Omega_w)} |\nabla \tilde v|^2}{\int_{\Phi_s(\Omega_w)} |\tilde v|^2}
\le \lambda - s\, q_{Y, \lambda}(u, u) + C_p'' s^2, \qquad C_p'' := 2 C_p' + 4 M_Y^2 \lambda.
$$

Because $v \mapsto \tilde v$ is injective, Courant–Fischer yields $\mu_p(w + s) \le \lambda - s\, q_{Y, \lambda}(u, u) + C_p'' s^2$. Taking $s > 0$, dividing by $s$, and letting $s \downarrow 0$ gives $\mu_p'(w) \le -q_{Y, \lambda}(u, u)$, i.e., $-\mu_j'(w) \ge q_{Y, \lambda}(u, u)$, proving (1), (3), and one inequality of (2). In case (2), $\Phi_s(\Omega_w) = \Omega_{w+s}$ also holds for small $s < 0$; setting $s = -t$ ($t > 0$), dividing $\mu_p(w - t) - \lambda \le t\, q_{X, \lambda}(u, u) + C_p'' t^2$ by $t$, and letting $t \downarrow 0$ gives $-\mu_j'(w) = -\mu_p'(w) \le q_{X, \lambda}(u, u)$. $\square$

---

**Lemma 3.3 (Boundary-gradient identity).**
Let $w \in (0, 1)$, let $z \in \mathrm{Dom}(H(w))$ satisfy $\|z\|_{L^2(\Omega_w)} = 1$, and write $H(w) z = \lambda z + r$ with $\lambda > 0$ and $r \in L^2(\Omega_w)$. Then for every real-valued $\chi \in C_c^\infty(\Omega_w)$ with $0 \le \chi \le 1$,

$$
\frac{1}{\lambda} \int_{\Omega_w} (1 - \chi)|\nabla z|^2\, dx\, dy
= \int_{\Omega_w} (1 - \chi)|z|^2\, dx\, dy
- \frac{1}{2\lambda} \int_{\Omega_w} (\Delta \chi)|z|^2\, dx\, dy
+ \frac{1}{\lambda} \operatorname{Re} \langle r, (1 - \chi) z \rangle.
\tag{49}
$$

*Proof.*
Since $(1 - \chi) z \in H_0^1(\Omega_w)$ (as $z \in H_0^1(\Omega_w)$ and $\chi \in C_c^\infty(\Omega_w)$), testing $H(w) z = \lambda z + r$ against $(1 - \chi) z$ gives

$$
\lambda \int_{\Omega_w} (1 - \chi)|z|^2\, dx\, dy + \langle r, (1 - \chi) z \rangle
= \int_{\Omega_w} \nabla z \cdot \nabla\bigl((1 - \chi)\overline{z}\bigr)\, dx\, dy
= \int_{\Omega_w} (1 - \chi)|\nabla z|^2\, dx\, dy - \int_{\Omega_w} \overline{z}\, \nabla z \cdot \nabla \chi\, dx\, dy.
$$

Taking real parts and noting $\operatorname{Re}(\overline{z}\,\nabla z) = \frac{1}{2}\nabla(|z|^2)$ (with $|z|^2 \in W^{1,1}(\Omega_w)$ and $\chi \in C_c^\infty(\Omega_w)$), integration by parts gives $-\operatorname{Re}\int_{\Omega_w} \overline{z}\,\nabla z \cdot \nabla \chi = \frac{1}{2}\int_{\Omega_w} (\Delta \chi)|z|^2$. Rearranging and dividing by $\lambda$ yields (49). $\square$

---

**Lemma 3.4 (Monotone change of variables and spectral coarea identity).**
Let $0 < w_1 < w_2 < 1$.
1. If $g : [w_1, w_2] \to (0, \infty)$ is non-increasing and Lipschitz, then for every nonnegative real-valued (or bounded complex-valued) Borel function $h$ on $(0, \infty)$,

$$
\int_{w_1}^{w_2} h(g(w))\, \bigl(-g'(w)\bigr)\, dw = \int_{g(w_2)}^{g(w_1)} h(E)\, dE.
\tag{50}
$$

2. Let $(\mu_j)_{j \ge 1}$ be a sequence of non-increasing Lipschitz functions on $[w_1, w_2]$ with $0 < \mu_1(w) \le \mu_2(w) \le \cdots \to \infty$, and put $M_w(E) := \#\{j \ge 1 : \mu_j(w) \le E\}$. Then for every $E_0 > 0$ and every nonnegative real-valued (or bounded complex-valued) Borel function $f$ on $(0, E_0]$,

$$
\int_{w_1}^{w_2} \sum_{\mu_j(w) \le E_0} f(\mu_j(w)) \left( -\frac{\mu_j'(w)}{\mu_j(w)} \right) dw
= \int_0^{E_0} f(E)\, \frac{M_{w_2}(E) - M_{w_1}(E)}{E}\, dE.
\tag{51}
$$

*Proof.*
(1) Since $g$ is Lipschitz and non-increasing, it is absolutely continuous with $-g' \ge 0$ a.e. Let $\nu$ be the pushforward of the finite Borel measure $(-g'(w))\, dw$ on $[w_1, w_2]$ under $g$. For any $u \le v$ in $[g(w_2), g(w_1)]$, the preimage $g^{-1}([u, v])$ is a closed interval $[a, b] \subset [w_1, w_2]$ with $g(a) = v$ and $g(b) = u$ (by continuity and monotonicity of $g$), so $\nu([u, v]) = \int_a^b (-g'(w))\, dw = g(a) - g(b) = v - u$. In particular, $\nu$ assigns measure $0$ to singletons and agrees with Lebesgue measure on the $\pi$-system of closed subintervals of $[g(w_2), g(w_1)]$. By Dynkin's $\pi$-$\lambda$ theorem, $\nu$ equals Lebesgue measure on $[g(w_2), g(w_1)]$, and (50) follows by standard approximation from simple functions.

(2) Only the finitely many indices $j \le M_{w_2}(E_0)$ satisfy $\mu_j(w) \le E_0$ for some $w \in [w_1, w_2]$ (since $\mu_j(w) \ge \mu_j(w_2)$). For each such $j$, apply (50) to $h(E) := \mathbf{1}_{[\mu_1(w_2), E_0]}(E) f(E)/E$ (note $E \ge \mu_1(w_2) > 0$ on $[\mu_j(w_2), \mu_j(w_1)]$):

$$
\int_{w_1}^{w_2} \mathbf{1}_{\mu_j(w) \le E_0}\, f(\mu_j(w)) \left(-\frac{\mu_j'(w)}{\mu_j(w)}\right) dw
= \int_0^{E_0} \mathbf{1}_{[\mu_j(w_2),\, \mu_j(w_1))}(E)\, \frac{f(E)}{E}\, dE.
$$

Summing over the finite set $1 \le j \le M_{w_2}(E_0)$ and observing that for every $E \in (0, E_0]$, $\sum_{j=1}^{M_{w_2}(E_0)} \mathbf{1}_{[\mu_j(w_2),\, \mu_j(w_1))}(E) = M_{w_2}(E) - M_{w_1}(E)$ (which vanishes for $E < \mu_1(w_2)$) yields (51). $\square$


---

## 4. Mixed Quantum Ergodicity and Proof of Theorem 2

Throughout this section, fix a smooth radial cutoff $\theta \in C_c^\infty((3/4, 5/4))$ with $0 \le \theta \le 1$ and $\theta \equiv 1$ on $[7/8, 9/8]$. For $a_0 \in C_c^\infty(S^*\Omega_w)$, write $\tilde a_0(x, \xi) := a_0(x, \xi/|\xi|)\theta(|\xi|^2) \in C_c^\infty(T^*\Omega_w)$ (understood as $0$ for $\xi = 0$). For $h > 0$, denote the semiclassical Fourier transform on $L^2(\mathbb{R}^2)$ by $(\mathcal{F}_h v)(\xi) := \int_{\mathbb{R}^2} e^{-ix\cdot\xi/h} v(x)\, dx$, with inverse $(\mathcal{F}_h^{-1} g)(x) = (2\pi h)^{-2} \int_{\mathbb{R}^2} e^{ix\cdot\xi/h} g(\xi)\, d\xi$ and Plancherel identity $\|v\|_{L^2}^2 = (2\pi h)^{-2} \|\mathcal{F}_h v\|_{L^2}^2$.

**Lemma 4.1 (Euclidean left quantization and frequency localization).**
For $a \in C_c^\infty(\mathbb{R}^2 \times \mathbb{R}^2)$ and $h > 0$, define $\mathrm{Op}_h^{\mathrm{L}}(a)$ on $L^2(\mathbb{R}^2)$ as the integral operator with kernel $K_{a,h}(x, z) := (2\pi h)^{-2} \int_{\mathbb{R}^2} e^{i(x-z)\cdot\xi/h} a(x, \xi)\, d\xi$, so that for $a \in C_c^\infty(T^*\Omega_w)$ the operator (10) is $\mathrm{Op}_h(a) u = \mathrm{Op}_h^{\mathrm{L}}(a)(\tilde\chi u)|_{\Omega_w}$.
1. For every $a \in C_c^\infty(\mathbb{R}^2 \times \mathbb{R}^2)$ and $N \in \mathbb{Z}_{\ge 0}$, $|K_{a,h}(x, z)| \le C_{a,N} h^{-2}(1 + |x - z|^2/h^2)^{-N}$ with $C_{a,N} := (2\pi)^{-2} \sup_{y \in \mathbb{R}^2} \int_{\mathbb{R}^2} |(1 - \Delta_\xi)^N a(y, \xi)|\, d\xi$. In particular, $\|\mathrm{Op}_h^{\mathrm{L}}(a)\|_{\mathrm{op}} \le \pi C_{a,2}$ for all $h > 0$. If $a \in C_c^\infty(T^*\Omega_w)$ and $\tilde\chi_1, \tilde\chi_2 \in C_c^\infty(\Omega_w)$ both equal $1$ on a neighborhood of $\pi_x(\mathrm{supp}\, a)$, then $\|\mathrm{Op}_h^{\mathrm{L}}(a)(\tilde\chi_1 - \tilde\chi_2)\|_{\mathrm{op}} = O_N(h^{2N})$ for every $N \ge 1$.
2. For all $a, b \in C_c^\infty(\mathbb{R}^2 \times \mathbb{R}^2)$, $\|\mathrm{Op}_h^{\mathrm{L}}(a)^* - \mathrm{Op}_h^{\mathrm{L}}(\overline{a})\|_{\mathrm{op}} = O_a(h)$ and $\|\mathrm{Op}_h^{\mathrm{L}}(a)\mathrm{Op}_h^{\mathrm{L}}(b) - \mathrm{Op}_h^{\mathrm{L}}(ab)\|_{\mathrm{op}} = O_{a,b}(h)$.
3. For every $a \in C_c^\infty(T^*\Omega_w)$ and every $\varepsilon > 0$, $\|\mathrm{Op}_h(a)\|_{\mathrm{op}} \le \|a\|_\infty + \varepsilon + O_{a,\varepsilon}(h)$. If $a$ is real-valued, then $|\operatorname{Im}\langle \mathrm{Op}_h(a) u, u \rangle| \le O_a(h)\|u\|_{L^2}^2$, and if $a \ge 0$, then $\operatorname{Re}\langle \mathrm{Op}_h(a) u, u \rangle \ge -(\varepsilon + O_{a,\varepsilon}(h))\|u\|_{L^2}^2$ for all $u \in L^2(\Omega_w)$.
4. Fix $w \in (0, 1)$ and a bounded self-adjoint operator $\mathcal{K}$ on $L^2(\Omega_w)$ with $\|\mathcal{K}\|_{\mathrm{op}} \le 1$. Let $z \in \mathrm{Dom}(H(w))$ satisfy $\|z\|_{L^2(\Omega_w)} = 1$ and $(H(w) - \mathcal{K}) z = \lambda z$. Then $\lambda > 11$, and setting $h_z := \lambda^{-1/2}$:
   - for every $a \in C_c^\infty(T^*\Omega_w)$ vanishing on $S^*\Omega_w$, $\|\mathrm{Op}_{h_z}(a) z\|_{L^2} = O_a(h_z)$;
   - for every $f \in C_c^\infty(\Omega_w)$, $\bigl|\int_{\Omega_w} f |z|^2\, dx\, dy - \langle \mathrm{Op}_{h_z}(\tilde f) z, z \rangle\bigr| = O_f(h_z)$ (viewing $f$ as a function on $S^*\Omega_w$ independent of $\omega$);
   - for all $f_1, f_2 \in C_c^\infty(\Omega_w; \mathbb{R})$, putting $a_0(x, \omega) := 2 f_1(x)\omega_1^2 + 2 f_2(x)\omega_1\omega_2 \in C_c^\infty(S^*\Omega_w)$,

$$
\left| \frac{1}{\lambda} \int_{\Omega_w} \Bigl[ f_1\bigl(|z_x|^2 - |z_y|^2 + \lambda |z|^2\bigr) + 2 f_2 \operatorname{Re}(z_x \overline{z_y}) \Bigr] dx\, dy - \langle \mathrm{Op}_{h_z}(\tilde a_0) z, z \rangle \right| = O_{f_1, f_2}(h_z);
\tag{52}
$$

   - for any $0 < c_1 < c_2$, any $\theta_2 \in C_c^\infty((0, \infty))$ with $0 \le \theta_2 \le 1$ and $\theta_2 \equiv 1$ on $[\frac{3}{4} c_1, \frac{5}{4} c_2]$, any $a_0 \in C_c^\infty(S^*\Omega_w)$, and any $h > 0$ with $h^2 \lambda \in [c_1, c_2]$, putting $b_2(x, \xi) := a_0(x, \xi/|\xi|)\theta_2(|\xi|^2)$ (and using the same cutoff $\tilde\chi$ for $\tilde a_0$ and $b_2$), we have $\|\mathrm{Op}_h(b_2) z - \mathrm{Op}_{h_z}(\tilde a_0) z\|_{L^2} = O_{a_0, \theta_2}(h_z)$ uniformly in $z$ and $h$.

   (In all four items, the implied constants are independent of $z$, $\lambda$, and $\mathcal{K}$ once the cutoff $\tilde\chi$ is fixed.)

*Proof.*
(1) Integrating by parts with $(1 + |x - z|^2/h^2)^N e^{i(x-z)\cdot\xi/h} = (1 - \Delta_\xi)^N e^{i(x-z)\cdot\xi/h}$ gives the pointwise kernel bound. Since $\int_{\mathbb{R}^2} h^{-2}(1 + |v|^2/h^2)^{-2}\, dv = \pi$, Schur's test with $N = 2$ gives $\|\mathrm{Op}_h^{\mathrm{L}}(a)\|_{\mathrm{op}} \le \pi C_{a,2}$. If $\tilde\chi_1 \ne \tilde\chi_2$ and $a \not\equiv 0$, then $d := \mathrm{dist}(\pi_x(\mathrm{supp}\, a), \mathrm{supp}(\tilde\chi_1 - \tilde\chi_2)) > 0$; on $|x - z| \ge d$, $(1 + |x - z|^2/h^2)^{-(N+2)} \le (h/d)^{2N}(1 + |x - z|^2/h^2)^{-2}$, so Schur's test yields $\|\mathrm{Op}_h^{\mathrm{L}}(a)(\tilde\chi_1 - \tilde\chi_2)\|_{\mathrm{op}} \le \pi C_{a, N+2} \|\tilde\chi_1 - \tilde\chi_2\|_\infty (h/d)^{2N}$.

(2) The kernel of $\mathrm{Op}_h^{\mathrm{L}}(a)^* - \mathrm{Op}_h^{\mathrm{L}}(\overline{a})$ is $(2\pi h)^{-2} \int e^{i(x-z)\cdot\xi/h} (\overline{a(z, \xi)} - \overline{a(x, \xi)})\, d\xi$. Writing $\overline{a(z, \xi)} - \overline{a(x, \xi)} = (z - x) \cdot \int_0^1 \nabla_x \overline{a}(x + t(z - x), \xi)\, dt$ and integrating by parts with $(1 - \Delta_\xi)^3$ bounds this kernel by $C_a h^{-2} |x - z| (1 + |x - z|^2/h^2)^{-3} \le C_a h \cdot h^{-2}(1 + |x - z|^2/h^2)^{-2}$ (since $|v|/h \le 1 + |v|^2/h^2$), so Schur's test gives $O_a(h)$. For the product, put $R_h(b) := \mathrm{Op}_h^{\mathrm{L}}(\overline{b})^*$, which has kernel $(2\pi h)^{-2} \int e^{i(y-z)\cdot\xi/h} b(z, \xi)\, d\xi$ and satisfies $\|\mathrm{Op}_h^{\mathrm{L}}(b) - R_h(b)\|_{\mathrm{op}} = O_b(h)$ by the adjoint bound. For $u \in \mathcal{S}(\mathbb{R}^2)$, $g(\xi) := \int e^{-iz\cdot\xi/h} b(z, \xi) u(z)\, dz \in C_c^\infty(\mathbb{R}^2)$ satisfies $R_h(b) u = \mathcal{F}_h^{-1} g$, so $\mathcal{F}_h(R_h(b) u) = g$ and $\mathrm{Op}_h^{\mathrm{L}}(a) R_h(b)$ has kernel $(2\pi h)^{-2} \int e^{i(x-z)\cdot\xi/h} a(x, \xi) b(z, \xi)\, d\xi$. Subtracting $K_{ab, h}(x, z)$, expanding $b(z, \xi) - b(x, \xi) = (z - x) \cdot \int_0^1 \nabla_x b(x + t(z - x), \xi)\, dt$, integrating by parts with $(1 - \Delta_\xi)^3$, and applying Schur's test gives $\|\mathrm{Op}_h^{\mathrm{L}}(a) R_h(b) - \mathrm{Op}_h^{\mathrm{L}}(ab)\|_{\mathrm{op}} = O_{a,b}(h)$. Together with $\|\mathrm{Op}_h^{\mathrm{L}}(a)\|_{\mathrm{op}} = O_a(1)$, this yields the product bound.

(3) Put $M := \|a\|_\infty + \varepsilon$ and $c := \sqrt{M^2 - |a|^2} - M \in C_c^\infty(\mathbb{R}^2 \times \mathbb{R}^2; \mathbb{R})$, so $c^2 + 2Mc + |a|^2 = 0$. Setting $C_h := M I + \mathrm{Op}_h^{\mathrm{L}}(c)$ and $A_h := \mathrm{Op}_h^{\mathrm{L}}(a)$, part (2) gives $C_h^* C_h + A_h^* A_h = M^2 I + \mathrm{Op}_h^{\mathrm{L}}(c^2 + 2Mc + |a|^2) + O_{a,\varepsilon}(h) = M^2 I + O_{a,\varepsilon}(h)$. Since $C_h^* C_h \ge 0$, $\|A_h\|_{\mathrm{op}}^2 \le M^2 + C_{a,\varepsilon} h$, whence $\|\mathrm{Op}_h(a)\|_{\mathrm{op}} \le \|A_h\|_{\mathrm{op}} \le M + C_{a,\varepsilon} h / (2M)$ (as $0 \le \tilde\chi \le 1$). Next, because $\tilde\chi \equiv 1$ on $\pi_x(\mathrm{supp}\, a)$, $\langle \mathrm{Op}_h(a) u, u \rangle = \langle A_h(\tilde\chi u), \tilde\chi u \rangle$. For real $a$, $|\operatorname{Im}\langle A_h(\tilde\chi u), \tilde\chi u \rangle| = \frac{1}{2}|\langle (A_h - A_h^*)(\tilde\chi u), \tilde\chi u \rangle| \le O_a(h)\|u\|_{L^2}^2$. If $a \ge 0$, put $c_1 := \sqrt{a + \varepsilon} - \sqrt{\varepsilon} \in C_c^\infty(\mathbb{R}^2 \times \mathbb{R}^2; \mathbb{R})$ (so $c_1^2 + 2\sqrt{\varepsilon}\, c_1 = a$); then $(\sqrt{\varepsilon}\, I + \mathrm{Op}_h^{\mathrm{L}}(c_1))^*(\sqrt{\varepsilon}\, I + \mathrm{Op}_h^{\mathrm{L}}(c_1)) = \varepsilon I + A_h + O_{a,\varepsilon}(h)$ is nonnegative, giving $\operatorname{Re}\langle A_h(\tilde\chi u), \tilde\chi u \rangle \ge -(\varepsilon + O_{a,\varepsilon}(h))\|\tilde\chi u\|_{L^2}^2 \ge -(\varepsilon + O_{a,\varepsilon}(h))\|u\|_{L^2}^2$.

(4) By Lemma 2.1(4) and $\|\mathcal{K}\|_{\mathrm{op}} \le 1$, $\lambda = \langle H(w) z, z \rangle - \langle \mathcal{K} z, z \rangle > 12 - 1 = 11$, and $\|\nabla z\|_{L^2}^2 = \lambda + \langle \mathcal{K} z, z \rangle \le \lambda + 1 < 2\lambda$, so $\|h_z \nabla z\|_{L^2} \le \sqrt{2}$ and $h_z < 1$. For any $\tilde\chi \in C_c^\infty(\Omega_w)$ with $0 \le \tilde\chi \le 1$, extend $v := \tilde\chi z$ by $0$ to $\mathbb{R}^2$. Since $z \in H_0^1(\Omega_w)$ and $-\Delta z = \lambda z + \mathcal{K} z$ in $\mathcal{D}'(\Omega_w)$, testing against $\varphi \in C_c^\infty(\mathbb{R}^2)$ yields $(-h_z^2 \Delta - 1) v = -h_z^2 (\Delta \tilde\chi) z - 2 h_z^2 \nabla \tilde\chi \cdot \nabla z + h_z^2 \tilde\chi \mathcal{K} z$ in $\mathcal{D}'(\mathbb{R}^2)$. Thus $v \in H^2(\mathbb{R}^2)$, $\mathcal{F}_{h_z}((-h_z^2 \Delta - 1) v)(\xi) = (|\xi|^2 - 1)\mathcal{F}_{h_z} v(\xi)$, and

$$
\|(-h_z^2 \Delta - 1) v\|_{L^2(\mathbb{R}^2)} \le h_z \bigl( \|\Delta \tilde\chi\|_\infty + 2\sqrt{2}\,\|\nabla \tilde\chi\|_\infty + 1 \bigr) = O_{\tilde\chi}(h_z).
$$

If $a \in C_c^\infty(T^*\Omega_w)$ vanishes on $S^*\Omega_w$, define $b(x, \xi) := a(x, \xi)/(|\xi|^2 - 1)$ for $|\xi| \ne 1$. On $\{|\xi| < 3/4\}$, $|\xi|^2 - 1 \le -7/16$; on $\{|\xi| > 1/2\}$, writing $\omega = \xi/|\xi|$ gives $b(x, \xi) = (|\xi| + 1)^{-1} \int_0^1 \omega \cdot \nabla_\xi a(x, (1 + t(|\xi| - 1))\omega)\, dt$. Thus $b$ extends to $C_c^\infty(T^*\Omega_w)$ with $a(x, \xi) = b(x, \xi)(|\xi|^2 - 1)$, so $\mathrm{Op}_{h_z}(a) z = \mathrm{Op}_{h_z}^{\mathrm{L}}(b)((-h_z^2 \Delta - 1) v)|_{\Omega_w}$ and $\|\mathrm{Op}_{h_z}(a) z\|_{L^2} \le \pi C_{b,2} \|(-h_z^2 \Delta - 1) v\|_{L^2} = O_a(h_z)$.

Next, set $v^{\mathrm{loc}} := \mathcal{F}_{h_z}^{-1}(\theta(|\xi|^2)\mathcal{F}_{h_z} v) \in \bigcap_{k \ge 0} H^k(\mathbb{R}^2)$. Whenever $|\xi|^2 \notin [7/8, 9/8]$, we have $||\xi|^2 - 1|^{-1} < 8$ and $|\xi|/||\xi|^2 - 1| < 6\sqrt{2}$ (for $|\xi|^2 < 7/8$ it is $< 8 < 6\sqrt{2}$; for $s = |\xi| > 3/(2\sqrt{2})$, $s/(s^2 - 1) = (s - s^{-1})^{-1}$ decreases and is $< (3/(2\sqrt{2}))/(1/8) = 6\sqrt{2}$). Since $0 \le 1 - \theta(|\xi|^2) \le \mathbf{1}_{|\xi|^2 \notin [7/8, 9/8]}$ and $8 + 6\sqrt{2} < 20$, Plancherel gives

$$
\|v - v^{\mathrm{loc}}\|_{L^2} + \|h_z \nabla(v - v^{\mathrm{loc}})\|_{L^2} \le 20 \|(-h_z^2 \Delta - 1) v\|_{L^2} = O_{\tilde\chi}(h_z).
$$

For $f \in C_c^\infty(\Omega_w)$ with $\tilde\chi \equiv 1$ near $\mathrm{supp}\, f$, we have $\mathrm{Op}_{h_z}(\tilde f) z = f v^{\mathrm{loc}}$ and $v = z$ on $\mathrm{supp}\, f$, so $|\int f |z|^2 - \langle \mathrm{Op}_{h_z}(\tilde f) z, z \rangle| = |\int f (v - v^{\mathrm{loc}})\overline{v}| \le \|f\|_\infty \|v - v^{\mathrm{loc}}\|_{L^2} = O_f(h_z)$. For $\alpha, \beta \in \{1, 2\}$, put $a_{f, \alpha\beta}(x, \xi) := f(x)\xi_\alpha \xi_\beta \theta(|\xi|^2) \in C_c^\infty(T^*\Omega_w)$. Then $\mathrm{Op}_{h_z}(a_{f, \alpha\beta}) z = -h_z^2 f \partial_\beta \partial_\alpha v^{\mathrm{loc}}$, so integrating by parts against $\overline{v} \in H^1(\mathbb{R}^2)$ gives

$$
\langle \mathrm{Op}_{h_z}(a_{f, \alpha\beta}) z, z \rangle
= h_z^2 \int_{\mathbb{R}^2} f (\partial_\alpha v^{\mathrm{loc}})\overline{\partial_\beta v}\, dx\, dy
+ h_z^2 \int_{\mathbb{R}^2} (\partial_\beta f)(\partial_\alpha v^{\mathrm{loc}})\overline{v}\, dx\, dy.
$$

Since $\|h_z \nabla v^{\mathrm{loc}}\|_{L^2} \le \|h_z \nabla v\|_{L^2} \le \sqrt{2} + \|\nabla \tilde\chi\|_\infty$ and $\nabla v = \nabla z$ on $\mathrm{supp}\, f$, it follows that $|h_z^2 \int f (\partial_\alpha z)\overline{\partial_\beta z} - \langle \mathrm{Op}_{h_z}(a_{f, \alpha\beta}) z, z \rangle| = O_f(h_z)$. Taking the linear combination $a := a_{f_1, 11} - a_{f_1, 22} + \tilde f_1 + a_{f_2, 12} + a_{f_2, 21}$ (with a common $\tilde\chi \equiv 1$ near $\mathrm{supp}\, f_1 \cup \mathrm{supp}\, f_2$), noting that on $S^*\Omega_w$ we have $\omega_1^2 - \omega_2^2 + 1 = 2\omega_1^2$ so $a - \tilde a_0$ vanishes on $S^*\Omega_w$, and applying the first bullet (and part (1) if $\tilde a_0$ uses a different cutoff) yields (52).

Finally, for $E := h^2 \lambda \in [c_1, c_2]$, put $\tau := h/h_z = \sqrt{E}$. Substituting $\xi = \tau \eta$ in (10) gives $\mathrm{Op}_{h_z}(\tilde a_0) z = \mathrm{Op}_h(a_0(x, \xi/|\xi|)\theta(|\xi|^2/E)) z$. Whenever $\theta(|\xi|^2/E) \ne 0$, we have $|\xi|^2 \in (\frac{3}{4} E, \frac{5}{4} E) \subset [\frac{3}{4} c_1, \frac{5}{4} c_2]$, where $\theta_2(|\xi|^2) = 1$; hence $\theta_2(|\xi|^2) - \theta(|\xi|^2/E) = \theta_2(|\xi|^2)(1 - \theta(|\xi|^2/E))$ for all $\xi \in \mathbb{R}^2$. Since $\mathcal{F}_h(v - v^{\mathrm{loc}})(\xi) = (1 - \theta(|\xi|^2/E))\mathcal{F}_h v(\xi)$, we obtain $\mathrm{Op}_h(b_2) z - \mathrm{Op}_{h_z}(\tilde a_0) z = \mathrm{Op}_h^{\mathrm{L}}(b_2)(v - v^{\mathrm{loc}})|_{\Omega_w}$, whose $L^2$ norm is at most $\pi C_{b_2, 2} \|v - v^{\mathrm{loc}}\|_{L^2} = O_{a_0, \theta_2}(h_z)$. $\square$

---

**Lemma 4.2 (Trace-class transfer of the local Weyl law and boundary non-concentration).**
Fix $w \in (0, 1)$ and a bounded self-adjoint trace-class operator $\mathcal{K}$ on $L^2(\Omega_w)$ with $\|\mathcal{K}\|_{\mathrm{tr}} \le 1$. Set $H_0 := H(w) - \mathcal{K}$ (on $\mathrm{Dom}(H(w))$), $P(h) := h^2 H(w)$, and $P_0(h) := h^2 H_0$. Let $11 < \lambda_1^0 \le \lambda_2^0 \le \cdots$ be the eigenvalues of $H_0$ with multiplicity, $(z_j)_{j \ge 1}$ any orthonormal eigenbasis of $H_0$, $E_j^0(h) := h^2 \lambda_j^0$, $h_j := (\lambda_j^0)^{-1/2}$, and $N_0^{\mathrm{op}}(E) := \#\{j \ge 1 : \lambda_j^0 \le E\}$. Then $N_w(E - 1) \le N_0^{\mathrm{op}}(E) \le N_w(E + 1)$ for all $E \in \mathbb{R}$ (so $N_0^{\mathrm{op}}(E)/E \to A(w)/(4\pi)$ as $E \to \infty$, $N/\lambda_N^0 \to A(w)/(4\pi)$, and $(N_0^{\mathrm{op}}(\lambda_N^0) - N)/\lambda_N^0 \to 0$ as $N \to \infty$), and:
1. For all $h > 0$ and $t \in \mathbb{R}$, $\|e^{it P_0(h)/h} - e^{it P(h)/h}\|_{\mathrm{op}} \le |t| h \|\mathcal{K}\|_{\mathrm{op}}$. For every $f \in C_c^\infty(\mathbb{R})$ and every bounded operator $A$ on $L^2(\Omega_w)$,

$$
\bigl| \mathrm{Tr}\bigl(f(P_0(h)) A\bigr) - \mathrm{Tr}\bigl(f(P(h)) A\bigr) \bigr| \le C_f h^2 \|\mathcal{K}\|_{\mathrm{tr}} \|A\|_{\mathrm{op}}, \qquad
C_f := \frac{1}{2\pi} \int_{\mathbb{R}} |s|\, |\hat f(s)|\, ds,
\tag{53}
$$

   where $\hat f(s) := \int_{\mathbb{R}} f(E) e^{-isE}\, dE$.
2. For every $f \in C_c^\infty((0, \infty))$ and every $A \in \Psi_h^0(\Omega_w)$ compactly supported away from $\partial\Omega_w$ (in the sense of [DZ13], with principal symbol $\sigma(A)$ and $\|A\|_{\mathrm{op}} = O(1)$),

$$
(2\pi h)^2 \sum_{j=1}^\infty f(E_j^0(h)) \langle A z_j, z_j \rangle = \int_{\Omega_w \times \mathbb{R}^2} f(|\xi|^2) \sigma(A)(x, \xi)\, dx\, d\xi + O(h) \qquad (h \downarrow 0).
\tag{54}
$$

   Moreover, for all $0 < a_0 < a < b < b_0$ and every $A \in \Psi_h^{\mathrm{comp}}(\Omega_w)$ compactly supported away from $\partial\Omega_w$,

$$
(2\pi h)^2 \sum_{E_j^0(h) \in [a, b]} \|A z_j\|_{L^2}^2 \le \int_{\Omega_w \times \{a_0 \le |\xi|^2 \le b_0\}} |\sigma(A)(x, \xi)|^2\, dx\, d\xi + O(h) \qquad (h \downarrow 0).
\tag{55}
$$

3. For every $\zeta \in C_c^\infty(\Omega_w)$ with $0 \le \zeta \le 1$ and all $0 < a < b$,

$$
\lim_{h \downarrow 0} h^2 \sum_{E_j^0(h) \in [a, b]} \int_{\Omega_w} \zeta |z_j|^2\, dx\, dy = \frac{b - a}{4\pi} \int_{\Omega_w} \zeta\, dx\, dy, \qquad
\lim_{h \downarrow 0} h^2 \sum_{E_j^0(h) \in [a, b]} \int_{\Omega_w} (1 - \zeta)|z_j|^2\, dx\, dy = \frac{b - a}{4\pi} \int_{\Omega_w} (1 - \zeta)\, dx\, dy.
$$

   Consequently, $\lim_{K \to \infty} K^{-2} \sum_{\lambda_j^0 \le K^2} \int_{\Omega_w} \zeta |z_j|^2\, dx\, dy = (4\pi)^{-1} \int_{\Omega_w} \zeta\, dx\, dy$, $\lim_{N \to \infty} N^{-1} \sum_{j=1}^N \int_{\Omega_w} \zeta |z_j|^2\, dx\, dy = A(w)^{-1} \int_{\Omega_w} \zeta\, dx\, dy$, and the same two limits hold with $1 - \zeta$ in place of $\zeta$.
4. For every $a \in C_c^\infty(T^*\Omega_w)$, $\lim_{N \to \infty} N^{-1} \sum_{j=1}^N \langle \mathrm{Op}_{h_j}(a) z_j, z_j \rangle = \int_{S^*\Omega_w} a\, d\mu_L$.

*Proof.*
Since $\|\mathcal{K}\|_{\mathrm{op}} \le \|\mathcal{K}\|_{\mathrm{tr}} \le 1$, Courant–Fischer gives $|\lambda_j^0 - \lambda_j(w)| \le 1$ (and $\lambda_1^0 > 11$ by Lemma 2.1(4)), so $N_w(E - 1) \le N_0^{\mathrm{op}}(E) \le N_w(E + 1)$. Lemma 2.1(5) gives $N_0^{\mathrm{op}}(E)/E \to A(w)/(4\pi)$, and $N_0^{\mathrm{op}}(\lambda_N^0 - 1) < N \le N_0^{\mathrm{op}}(\lambda_N^0)$ yields $N/\lambda_N^0 \to A(w)/(4\pi)$ and $(N_0^{\mathrm{op}}(\lambda_N^0) - N)/\lambda_N^0 \to 0$.

(1) For $u \in \mathrm{Dom}(H(w)) = \mathrm{Dom}(H_0)$ and $s \in \mathbb{R}$, by Stone's theorem the map $\tau \mapsto e^{i(s-\tau)P(h)} e^{i\tau P_0(h)} u$ is continuously differentiable in $L^2(\Omega_w)$ with derivative $-i h^2 e^{i(s-\tau)P(h)} \mathcal{K} e^{i\tau P_0(h)} u$. Integrating from $0$ to $s$ and extending by density of $\mathrm{Dom}(H(w))$ gives, for all $u \in L^2(\Omega_w)$,

$$
\bigl(e^{is P_0(h)} - e^{is P(h)}\bigr) u = -i h^2 \int_0^s e^{i(s-\tau)P(h)} \mathcal{K} e^{i\tau P_0(h)} u\, d\tau.
$$

Taking norms and putting $s = t/h$ yields $\|e^{it P_0(h)/h} - e^{it P(h)/h}\|_{\mathrm{op}} \le |t| h \|\mathcal{K}\|_{\mathrm{op}}$. Next, write the spectral decomposition $\mathcal{K} v = \sum_{\ell=1}^\infty \kappa_\ell \langle v, \phi_\ell \rangle \phi_\ell$ with $(\phi_\ell)$ orthonormal and $\sum_{\ell=1}^\infty |\kappa_\ell| = \|\mathcal{K}\|_{\mathrm{tr}}$. For any orthonormal basis $(e_n)_{n \ge 1}$ and any $N \ge 1$, Cauchy–Schwarz and Bessel's inequality give

$$
\sum_{n=1}^N \bigl|\langle (e^{is P_0(h)} - e^{is P(h)}) A e_n, e_n \rangle\bigr|
\le h^2 \left| \int_0^s \sum_{\ell=1}^\infty |\kappa_\ell| \sum_{n=1}^N \bigl|\langle e_n, A^* e^{-i\tau P_0(h)} \phi_\ell \rangle\bigr|\, \bigl|\langle e^{i(s-\tau)P(h)} \phi_\ell, e_n \rangle\bigr|\, d\tau \right|
\le h^2 |s|\, \|\mathcal{K}\|_{\mathrm{tr}} \|A\|_{\mathrm{op}}.
$$

Since $f \in C_c^\infty(\mathbb{R})$, both $f(P_0(h))$ and $f(P(h))$ have finite rank (so their products with $A$ are trace-class), $\hat f \in \mathcal{S}(\mathbb{R})$, and $\langle (f(P_0(h)) - f(P(h))) A e_n, e_n \rangle = (2\pi)^{-1} \int_{\mathbb{R}} \hat f(s) \langle (e^{is P_0(h)} - e^{is P(h)}) A e_n, e_n \rangle\, ds$ by Fourier inversion and the spectral theorem. Summing over $1 \le n \le N$, integrating in $s$, and sending $N \to \infty$ gives (53).

(2) Here $M = \overline{\Omega_w} \subset \mathbb{R}^2$ has piecewise smooth boundary with $M^\circ = \Omega_w$, $n = 2$, $V \equiv 0$, $p(x, \xi) = |\xi|^2$, and $d\mu_\sigma = dx\, d\xi$; on $\mathrm{supp}\, f \subset (0, \infty)$, $dp \ne 0$ and [DZ13, (A.1)] is vacuous. Since $\mathrm{Tr}(f(P_0(h)) A) = \sum_j f(E_j^0(h))\langle A z_j, z_j \rangle$ (and similarly for $P(h)$), combining [DZ13, (2.6)] with (53) (which adds $O(h^4)$ after multiplying by $(2\pi h)^2$) gives (54). For (55), choose $f \in C_c^\infty((a_0, b_0))$ with $0 \le f \le 1$ and $f \equiv 1$ on $[a, b]$ and apply (54) to $A^* A \in \Psi_h^{\mathrm{comp}}(\Omega_w)$ (which has $\sigma(A^* A) = |\sigma(A)|^2$), exactly as in [DZ13, Lemma 2.2, (2.7), pp. 7–8].

(3) Multiplication by $\zeta \in C_c^\infty(\Omega_w)$ lies in $\Psi_h^0(\Omega_w)$, is compactly supported away from $\partial\Omega_w$, and has principal symbol $\zeta(x)$. For $\delta' \in (0, \min(a/2, (b - a)/4))$, choose $f_- \in C_c^\infty((a, b))$ and $f_+ \in C_c^\infty((a - \delta', b + \delta'))$ with $0 \le f_- \le \mathbf{1}_{[a, b]} \le f_+ \le 1$, $f_- \equiv 1$ on $[a + \delta', b - \delta']$, and $f_+ \equiv 1$ on $[a, b]$. Since $\int_{\mathbb{R}^2} f_\pm(|\xi|^2)\, d\xi = \pi \int_0^\infty f_\pm(E)\, dE$ lies in $[\pi(b - a - 2\delta'), \pi(b - a + 2\delta')]$, applying (54) to $f_\pm$ and $\zeta$ (as $\int \zeta |z_j|^2 \ge 0$) and letting $h \downarrow 0$ and then $\delta' \downarrow 0$ yields the first limit. Subtracting from $h^2 \#\{j : E_j^0(h) \in [a, b]\} = h^2(N_0^{\mathrm{op}}(b h^{-2}) - N_0^{\mathrm{op}}((a h^{-2})^-)) \to (b - a) A(w)/(4\pi)$ yields the second limit (cf. [DZ13, Lemma A.2]). Taking $h = K^{-1}$, $[a, b] = [\delta, 1]$ for $\delta \in (0, 1)$, noting $0 \le K^{-2} N_0^{\mathrm{op}}(\delta K^2) \le (\delta + K^{-2})/(2\pi)$ by Lemma 2.1(4), and letting $\delta \downarrow 0$ gives the $K \to \infty$ limits; setting $K = (\lambda_N^0)^{1/2}$ and using $N/\lambda_N^0 \to A(w)/(4\pi)$ and $(N_0^{\mathrm{op}}(\lambda_N^0) - N)/\lambda_N^0 \to 0$ gives the $N \to \infty$ limits.

(4) Put $a_0 := a|_{S^*\Omega_w}$. By Lemma 4.1(4), $|\langle \mathrm{Op}_{h_j}(a - \tilde a_0) z_j, z_j \rangle| = O_a(h_j) \to 0$, so it suffices to treat $\tilde a_0$. Fix $\delta \in (0, 1/4)$, choose $\theta_2 \in C_c^\infty((\delta/4, 3))$ with $0 \le \theta_2 \le 1$ and $\theta_2 \equiv 1$ on $[\delta/2, 2] \supset [\frac{3}{4}\delta, \frac{5}{4}]$, and put $b_2(x, \xi) := a_0(x, \xi/|\xi|)\theta_2(|\xi|^2)$ (using the same $\tilde\chi$ as $\tilde a_0$). Set $E_N := \lambda_N^0$ and $h := E_N^{-1/2}$. By Lemma 4.1(1), $\|\mathrm{Op}_{h_j}(\tilde a_0)\|_{\mathrm{op}} \le C_0$ independently of $j$ and $\delta$, so replacing $\sum_{j=1}^N$ by $\sum_{E_j^0(h) \in [\delta, 1]}$ incurs an error at most $C_0 (N_0^{\mathrm{op}}(\delta E_N) + N_0^{\mathrm{op}}(E_N) - N) \le C_0 (\frac{\delta}{2\pi} + o(1)) E_N$. On $E_j^0(h) \in [\delta, 1]$, we have $h_j \le \delta^{-1/2} h$, so Lemma 4.1(4) gives $|\langle (\mathrm{Op}_{h_j}(\tilde a_0) - \mathrm{Op}_h(b_2)) z_j, z_j \rangle| = O_{a_0, \delta}(h)$. Choose $f \in C_c^\infty((\delta, 1))$ with $0 \le f \le 1$ and $f \equiv 1$ on $[2\delta, 1 - \delta]$. Since $\|\mathrm{Op}_h(b_2)\|_{\mathrm{op}} \le \|a_0\|_\infty + 1 + O_{a_0, \delta}(h)$ by Lemma 4.1(3) and $\#\{j : E_j^0(h) \in [\delta, 2\delta] \cup [1 - \delta, 1]\} = (\frac{2\delta A(w)}{4\pi} + o(1)) E_N$, replacing $\mathbf{1}_{[\delta, 1]}$ by $f$ changes $E_N^{-1}$ times the sum by at most $(\|a_0\|_\infty + 1)\frac{\delta A(w)}{2\pi} + o(1)$. Since $\theta_2 = 1$ on $\mathrm{supp}\, f$ and $dx\, d\xi = \frac{1}{2}\, dE\, dx\, d\sigma(\omega) = \pi A(w)\, dE\, d\mu_L$, (54) yields

$$
\frac{1}{E_N} \sum_{j=1}^\infty f(E_j^0(h)) \langle \mathrm{Op}_h(b_2) z_j, z_j \rangle
= \frac{A(w)}{4\pi} \left(\int_0^\infty f(E)\, dE\right) \int_{S^*\Omega_w} a_0\, d\mu_L + O_{a_0, \delta}(h).
$$

Since $1 - 3\delta \le \int_0^\infty f(E)\, dE \le 1$ and $N/E_N \to A(w)/(4\pi)$, taking $\limsup_{N \to \infty}$ and then sending $\delta \downarrow 0$ yields (4). $\square$

---

**Lemma 4.3 (Folding to $\Omega_w$ and mixed quantum ergodicity).**
Fix $w \in (0, 1)$.
1. Let $\phi_s^{(1)}$ denote the unit-speed broken billiard flow on $S^*\Omega_w$ (related to the broken Hamiltonian flow $\phi_t$ of $p(x, \xi) = |\xi|^2$ by $\phi_t(x, \sqrt{E}\,\omega) = (x', \sqrt{E}\,\omega')$ with $(x', \omega') = \phi_{2\sqrt{E}\, t}^{(1)}(x, \omega)$ for $E > 0$). Then $\mathcal{R}_w$ and $U_w$ are $\phi_s^{(1)}$-invariant up to $\mu_L$-null sets, and $\phi_s^{(1)}$ is ergodic on $(U_w, \mu_c(w)^{-1}\mu_L|_{U_w})$.
2. In the setting of Lemma 4.2, for every $a_0 \in C_c^\infty(U_w)$ satisfying $\int_{U_w} a_0\, d\mu_L = 0$,

$$
\lim_{N \to \infty} \frac{1}{N} \sum_{j=1}^N \bigl| \langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle \bigr| = 0.
\tag{56}
$$

*Proof.*
(1) For each $T > 0$, let $B_T \subset T^*\overline{\Omega_w} \cap p^{-1}([1/4, 9])$ be the closed set of points whose broken Hamiltonian trajectory $\phi_t$ cannot be defined on $[-T, T]$ (hitting a corner of $\partial\Omega_w$ or a glancing covector), as in [DZ13, (A.2), p. 16]. By [DZ13, p. 16], $B_T \cap p^{-1}(E)$ has measure zero in $p^{-1}(E)$ for each $E \in [1/4, 9]$, and $\phi_t$ preserves the Liouville measure on $p^{-1}(E) \setminus B_T$ for $|t| \le T$. Thus $B_\infty := \bigcup_{k=1}^\infty (B_k \cap S^*\Omega_w)$ satisfies $\mu_L(B_\infty) = 0$. (For each fixed $s \in \mathbb{R}$, the set of $z \in S^*\Omega_w \setminus B_\infty$ lying on $\partial^\circ\Omega_w$ at time $s$ is also $\mu_L$-null: assigning the inward reflected covector in $\Omega_1^-$ at reflection times, $\phi_{s/2}$ preserves Liouville measure on $p^{-1}(1) \setminus B_{|s|+1}$ and $\partial\Omega_w$ has two-dimensional Lebesgue measure zero.)

For $(x, \omega) \in \mathcal{R}_w \setminus B_\infty$, the angular momentum $\ell(x, \omega) := x_1 \omega_2 - x_2 \omega_1$ satisfies $|\ell| > w$. Along free flight, $\ell(x + s\omega, \omega) = \ell(x, \omega)$ and $|x + s\omega| \ge |\ell| > w$, so the ray stays in $Q$ and cannot reach the stem opening $[0, w] \times \{0\}$. At the circular arc $|x| = 1$, specular reflection sends $\omega \mapsto \omega - 2(x \cdot \omega) x$, preserving $\ell$; at $\{x_1 = 0,\ x_2 > w\}$ it sends $\omega \mapsto (-\omega_1, \omega_2)$, negating $\ell$; and at $\{x_2 = 0,\ x_1 > w\}$ it sends $\omega \mapsto (\omega_1, -\omega_2)$, negating $\ell$. Thus $\mathcal{R}_w \setminus B_\infty$ is $\phi_s^{(1)}$-invariant (at all non-reflection times). Because $\phi_s^{(1)}$ is invertible and $\mu_L$-preserving and $\mu_L(S^*\Omega_w \setminus (\mathcal{R}_w \cup U_w)) = 0$, $U_w$ is also $\phi_s^{(1)}$-invariant modulo $\mu_L$-null sets.

On the full mushroom $M_w$ (with normalized Liouville measure $\mu_L^{M_w}$ and unit-speed broken billiard flow $\phi_s^{M_w}$), define $\Pi : S^* M_w \setminus \{x_1 = 0\} \to S^*\Omega_w$ by $\Pi(x_1, x_2, \omega_1, \omega_2) := (|x_1|, x_2, \mathrm{sgn}(x_1)\omega_1, \omega_2)$. Since $|M_w| = 2 A(w)$ and $\Pi$ restricts to the identity on $\{x_1 > 0\}$ and to the measure-preserving reflection $(x_1, x_2, \omega_1, \omega_2) \mapsto (-x_1, x_2, -\omega_1, \omega_2)$ on $\{x_1 < 0\}$, we have $\Pi_* \mu_L^{M_w} = \mu_L$, and $\Pi$ maps $U_w^{\mathrm{full}} \setminus \{x_1 = 0\}$ onto $U_w$, where $U_w^{\mathrm{full}} := \{(x, \omega) \in S^* M_w : x_2 \le 0 \text{ or } |x_1\omega_2 - x_2\omega_1| < w\}$. The set $\mathcal{N} := \{x_1 = 0\} \cup \Pi^{-1}(B_\infty)$ has $\mu_L^{M_w}(\mathcal{N}) = 0$. For every $z \in S^* M_w \setminus \mathcal{N}$, every encounter of $\phi_s^{M_w}(z)$ with $\{x_1 = 0\}$ occurs at $x_2 \in (-1, 1)$ with $\omega_1 \ne 0$ (otherwise $\Pi(z)$ would hit a corner $(0, \pm 1)$ or glance at $\{x_1 = 0\}$, contradicting $\Pi(z) \notin B_\infty$), where crossing $\{x_1 = 0\}$ reverses $\mathrm{sgn}(x_1)$ and thus matches specular reflection $\omega_1 \mapsto -\omega_1$ in $\Omega_w$; likewise, every encounter with $\partial M_w \setminus \{x_1 = 0\}$ is a transverse reflection matching that of $\phi_s^{(1)}(\Pi(z))$ on $\partial^\circ\Omega_w \setminus \{x_1 = 0\}$. Hence $\phi_s^{M_w}(z)$ is defined for all $s \in \mathbb{R}$ and satisfies $\Pi(\phi_s^{M_w}(z)) = \phi_s^{(1)}(\Pi(z))$ whenever $\phi_s^{(1)}(\Pi(z))$ lies in $S^*\Omega_w$. If $E \subset U_w$ is a Borel set with $\mu_L((\phi_s^{(1)})^{-1}(E) \triangle E) = 0$ for all $s \in \mathbb{R}$, then $\Pi^{-1}(E) \subset U_w^{\mathrm{full}}$ is $\phi_s^{M_w}$-invariant modulo $\mu_L^{M_w}$-null sets. By Bunimovich's theorem [Bun01] (Section 1.2), $\mu_L^{M_w}(\Pi^{-1}(E)) \in \{0, \mu_L^{M_w}(U_w^{\mathrm{full}})\}$, so $\mu_L(E) \in \{0, \mu_L(U_w)\}$.

(2) Fix $\theta_2 \in C_c^\infty((1/4, 9))$ with $0 \le \theta_2 \le 1$ and $\theta_2 \equiv 1$ on $[1/2, 5]$, and set $b(x, \xi) := a_0(x, \xi/|\xi|)\theta_2(|\xi|^2) \in C_c^\infty(T^*\Omega_w)$ (extending $a_0$ by $0$ outside $U_w$) and $S := \Omega_w \times \{1/2 \le |\xi|^2 \le 5\}$. Fix a cutoff $\tilde\chi \in C_c^\infty(\Omega_w)$ with $0 \le \tilde\chi \le 1$ and $\tilde\chi \equiv 1$ near $\pi_x(\mathrm{supp}\, a_0)$, used for all quantizations of symbols supported in $\mathrm{supp}\, b$ below.

Fix $T \ge 1$. Since $dx\, d\xi = \frac{1}{2}\, dE\, dx\, d\sigma(\omega)$, Tonelli's theorem gives $\mu_\sigma(B_T) = 0$. As $B_T \cap \mathrm{supp}\, b$ is a compact subset of $T^*\Omega_w$ of $\mu_\sigma$-measure zero, choose an open neighborhood $V_T \subset T^*\Omega_w$ of $B_T \cap \mathrm{supp}\, b$ with $(\|a_0\|_\infty + 1)^2 \mu_\sigma(V_T) \le T^{-2}$, and choose $\eta_T \in C_c^\infty(V_T)$ with $0 \le \eta_T \le 1$ and $\eta_T \equiv 1$ on a neighborhood of $B_T \cap \mathrm{supp}\, b$. Put $b_T' := (1 - \eta_T) b$ and $b_T'' := \eta_T b$, so $b = b_T' + b_T''$, $\|b_T'\|_\infty \le \|a_0\|_\infty$, $\mathrm{supp}\, b_T' \subset p^{-1}((1/4, 9)) \setminus B_T$, and $\|b_T''\|_{L^2(S, \mu_\sigma)} \le T^{-1}$. Also choose $\chi_T \in C_c^\infty(\Omega_w)$ with $0 \le \chi_T \le 1$ and $\int_{\Omega_w} (1 - \chi_T)\, dx\, dy \le T^{-1}$.

Set $B_T' := \mathrm{Op}_h(b_T')$ and $B_T'' := \mathrm{Op}_h(b_T'')$. Fix an integer $M \ge 1$ and put $t_m := m T / M \in [0, T]$ ($1 \le m \le M$). Because $P_0(h) z_j = E_j^0(h) z_j$, we have $\langle B_T' z_j, z_j \rangle = M^{-1} \sum_{m=1}^M \langle e^{it_m P_0(h)/h} B_T' e^{-it_m P_0(h)/h} z_j, z_j \rangle$. Putting $Q_{T,M} := M^{-1} \sum_{m=1}^M e^{it_m P(h)/h} B_T' e^{-it_m P(h)/h}$, Lemma 4.2(1) gives $|\langle B_T' z_j, z_j \rangle - \langle Q_{T,M} z_j, z_j \rangle| \le 2 T h \|B_T'\|_{\mathrm{op}}$. Writing $\langle Q_{T,M} z_j, z_j \rangle = \langle \chi_T Q_{T,M} z_j, z_j \rangle + \langle Q_{T,M} z_j, (1 - \chi_T) z_j \rangle$ and noting $\|Q_{T,M}\|_{\mathrm{op}} \le \|B_T'\|_{\mathrm{op}}$, we obtain

$$
\bigl|\langle \mathrm{Op}_h(b) z_j, z_j \rangle\bigr|
\le \|B_T'' z_j\|_{L^2} + 2 T h \|B_T'\|_{\mathrm{op}} + \|\chi_T Q_{T,M} z_j\|_{L^2} + \|B_T'\|_{\mathrm{op}} \|(1 - \chi_T) z_j\|_{L^2}.
$$

Since $B_T' \in \Psi_h^{\mathrm{comp}}(\Omega_w)$ is compactly supported away from $\partial\Omega_w$ with $\mathrm{WF}_h(B_T') \subset \mathrm{supp}\, b_T' \subset p^{-1}([1/4, 9]) \setminus B_T$, applying [DZ13, Lemma A.1, p. 16] to each $t_m \in [0, T]$ gives $\chi_T Q_{T,M} = A_{T,M} + O_{T,M}(h^\infty)_{L^2 \to L^2}$, where $A_{T,M} \in \Psi_h^{\mathrm{comp}}(\Omega_w)$ is compactly supported away from $\partial\Omega_w$ and has principal symbol $\sigma(A_{T,M}) = \chi_T M^{-1} \sum_{m=1}^M (b_T' \circ \phi_{t_m})$ (with $b_T'$ extended by $0$ on $T^*_{\partial\Omega_w}\overline{\Omega_w}$). For $h \in (0, 1]$, $\#\{j : E_j^0(h) \in [1, 4]\} \le N_w(4 h^{-2} + 1) \le (4 h^{-2} + 1)/(2\pi) \le h^{-2}$ (since $5/(2\pi) < 1$). Applying Cauchy–Schwarz over $E_j^0(h) \in [1, 4]$, (55) on $[1, 4] \subset (1/2, 5)$, Lemma 4.2(3) (with $\|(1 - \chi_T) z_j\|_{L^2}^2 \le \int (1 - \chi_T)|z_j|^2$), and Lemma 4.1(3) ($\|B_T'\|_{\mathrm{op}} \le \|a_0\|_\infty + 1 + O_T(h)$), and sending $h \downarrow 0$ with $T, M$ fixed, we get

$$
\limsup_{h \downarrow 0} h^2 \sum_{E_j^0(h) \in [1, 4]} \bigl|\langle \mathrm{Op}_h(b) z_j, z_j \rangle\bigr|
\le \frac{1}{2\pi} \|b_T''\|_{L^2(S, \mu_\sigma)}
+ \frac{1}{2\pi} \left\| \frac{1}{M} \sum_{m=1}^M b_T' \circ \phi_{t_m} \right\|_{L^2(S, \mu_\sigma)}
+ (\|a_0\|_\infty + 1) \left(\frac{3}{4\pi T}\right)^{1/2}.
$$

For every $(x, \xi) \in S \setminus B_T$, the spatial trajectory $t \mapsto \pi_x(\phi_t(x, \xi))$ is continuous on $[0, T]$ and $b_T'$ vanishes in a neighborhood of $\partial\Omega_w$ (hence near every reflection time), so $t \mapsto b_T'(\phi_t(x, \xi))$ is continuous on $[0, T]$ and bounded by $\|a_0\|_\infty$. Letting $M \to \infty$ by dominated convergence replaces the Riemann sum by $T^{-1} \int_0^T b_T' \circ \phi_t\, dt$. By Minkowski's integral inequality and $\mu_\sigma$-invariance of $\phi_t$ on $S \setminus \bigcup_{k=1}^\infty B_k$,

$$
\left\| \frac{1}{T} \int_0^T b_T' \circ \phi_t\, dt \right\|_{L^2(S, \mu_\sigma)}
\le \left\| \frac{1}{T} \int_0^T b \circ \phi_t\, dt \right\|_{L^2(S, \mu_\sigma)} + \|b_T''\|_{L^2(S, \mu_\sigma)}.
$$

On $S$, $\theta_2(|\xi|^2) = 1$, so for $\xi = \sqrt{E}\,\omega$ ($E \in [1/2, 5]$) we have $T^{-1} \int_0^T b(\phi_t(x, \sqrt{E}\,\omega))\, dt = (2\sqrt{E}\, T)^{-1} \int_0^{2\sqrt{E}\, T} a_0(\phi_s^{(1)}(x, \omega))\, ds$. By part (1), $a_0 \circ \phi_s^{(1)}$ vanishes $\mu_L$-a.e. on $S^*\Omega_w \setminus U_w$. Moreover, the unitary Koopman group $V_s g := g \circ \phi_s^{(1)}$ on $L^2(U_w, \mu_L)$ is strongly continuous (by dominated convergence on the dense subspace $C_c^\infty(U_w)$), and $\phi_s^{(1)}$ is ergodic on $U_w$ with $\int_{U_w} a_0\, d\mu_L = 0$; hence von Neumann's mean ergodic theorem gives $\lim_{R \to \infty} \|R^{-1} \int_0^R a_0 \circ \phi_s^{(1)}\, ds\|_{L^2(S^*\Omega_w, \mu_L)} = 0$. Since $dx\, d\xi = \pi A(w)\, dE\, d\mu_L$ and $2\sqrt{E}\, T \ge \sqrt{2}\, T$ on $[1/2, 5]$,

$$
\left\| \frac{1}{T} \int_0^T b \circ \phi_t\, dt \right\|_{L^2(S, \mu_\sigma)}^2
\le \frac{9}{2}\pi A(w) \sup_{R \ge \sqrt{2}\, T} \left\| \frac{1}{R} \int_0^R a_0 \circ \phi_s^{(1)}\, ds \right\|_{L^2(S^*\Omega_w, \mu_L)}^2 \xrightarrow[T \to \infty]{} 0.
$$

Since $\|b_T''\|_{L^2(S, \mu_\sigma)} \le T^{-1}$, letting $T \to \infty$ gives $\lim_{h \downarrow 0} h^2 \sum_{E_j^0(h) \in [1, 4]} |\langle \mathrm{Op}_h(b) z_j, z_j \rangle| = 0$. By Lemma 4.1(4) (with $c_1 = 1$, $c_2 = 4$, since $[3/4, 5] \subset [1/2, 5]$ and $h_j \le h$ on $E_j^0(h) \in [1, 4]$), we deduce $\lim_{h \downarrow 0} h^2 \sum_{\lambda_j^0 \in [h^{-2}, 4 h^{-2}]} |\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle| = 0$.

Given $\varepsilon > 0$, choose $k_0 \ge 1$ so that $4^{-k} \sum_{\lambda_j^0 \in [4^k, 4^{k+1}]} |\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle| \le \varepsilon$ for all $k \ge k_0$. For $N$ with $E_N := \lambda_N^0 \ge 4^{k_0}$, let $K_N \ge k_0$ satisfy $4^{K_N} \le E_N < 4^{K_N + 1}$. Then

$$
\sum_{j=1}^N \bigl|\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle\bigr|
\le \sum_{\lambda_j^0 < 4^{k_0}} \bigl|\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle\bigr| + \varepsilon \sum_{k=k_0}^{K_N} 4^k
\le C_{k_0} + \frac{4}{3}\varepsilon E_N.
$$

Dividing by $N$, sending $N \to \infty$ (using $E_N / N \to 4\pi / A(w)$), and letting $\varepsilon \downarrow 0$ yields (56) (and Lemma 4.1(1) extends it to any choice of cutoff $\tilde\chi$ for $\tilde a_0$). $\square$

---

**Lemma 4.4 (Cesàro extraction, defect measures, and stem-mass estimates).**
1. If $(x_j^{(r)})_{j \ge 1}$ ($r \ge 1$) are nonnegative sequences with $\lim_{N \to \infty} N^{-1} \sum_{j=1}^N x_j^{(r)} = 0$ for each $r \ge 1$, then there exists $\mathcal{G} \subset \mathbb{Z}_{\ge 1}$ with $\lim_{N \to \infty} N^{-1} \#(\mathcal{G} \cap [1, N]) = 1$ such that $\lim_{j \to \infty,\, j \in \mathcal{G}} x_j^{(r)} = 0$ for every $r \ge 1$.
2. In the setting of Lemma 4.2, every infinite subsequence of $(z_j)_{j \ge 1}$ has a further subsequence admitting a semiclassical defect measure $\mu$ on $S^*\Omega_w$, and every semiclassical defect measure of a subsequence of $(z_j)$ satisfies $\mu(S^*\Omega_w) \le 1$.
3. In the setting of Lemma 4.2, fix $\zeta \in C_c^\infty((0, w) \times (-1, 0))$ with $0 \le \zeta \le 1$ and $c_0 := \int_{\Omega_w} \zeta\, dx\, dy > 0$, and put $m_j := c_0^{-1} \int_{\Omega_w} \zeta |z_j|^2\, dx\, dy \in [0, c_0^{-1}]$. Then for every $a_0 \in C_c^\infty(U_w)$ and every stem-only field $X^{\mathrm{in}} = \phi \psi$ as in Lemma 3.1(3),

$$
\lim_{N \to \infty} \frac{1}{N} \sum_{j=1}^N \left| \langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle - m_j A(w) \int_{U_w} a_0\, d\mu_L \right| = 0, \qquad
\lim_{N \to \infty} \frac{1}{N} \sum_{j=1}^N \bigl(m_j - A_c(w)^{-1}\bigr)_+ = 0,
\tag{57}
$$

   and

$$
\lim_{N \to \infty} \frac{1}{N} \sum_{j=1}^N \left| \frac{1}{\lambda_j^0}\, q_{X^{\mathrm{in}}, \lambda_j^0}(z_j, z_j) - m_j \int_{-1}^0 \psi(y)\, dy \right| = 0.
\tag{58}
$$

*Proof.*
(1) Put $y_j := \sum_{r=1}^\infty 2^{-r} \min(x_j^{(r)}, 1) \in [0, 1]$. For every $R \ge 1$, $\limsup_{N \to \infty} N^{-1} \sum_{j=1}^N y_j \le 2^{-R}$, so $N^{-1} \sum_{j=1}^N y_j \to 0$. Choose integers $1 \le N_1 < N_2 < \cdots$ with $N_{m+1} \ge 2 N_m$ and $N^{-1} \sum_{j=1}^N y_j \le 4^{-m}$ for all $N \ge N_m$. Set $\mathcal{G} := \bigcup_{m=1}^\infty \{j \in \mathbb{Z} \cap [N_m, N_{m+1}) : y_j \le 2^{-m}\}$. Then $y_j \to 0$ (hence $x_j^{(r)} \to 0$ for each $r$) as $j \to \infty$ in $\mathcal{G}$. For $N \in [N_m, N_{m+1})$ with $m \ge 2$, Markov's inequality and $N_{\ell+1} \le 2^{-(m - 1 - \ell)} N_m$ ($1 \le \ell \le m - 1$) give

$$
\#\bigl(\{1, \dots, N\} \setminus \mathcal{G}\bigr)
\le N_1 + \sum_{\ell=1}^{m-1} 2^\ell \sum_{j=1}^{N_{\ell+1}} y_j + 2^m \sum_{j=1}^N y_j
\le N_1 + \sum_{\ell=1}^{m-1} 2^{-\ell} N_{\ell+1} + 2^{-m} N
\le N_1 + m 2^{-(m-1)} N,
$$

so $N^{-1} \#(\{1, \dots, N\} \setminus \mathcal{G}) \to 0$ as $N \to \infty$.

(2) Since $S^*\Omega_w$ is a second-countable locally compact smooth manifold, there is a countable subset $\mathcal{F} \subset C_c^\infty(S^*\Omega_w)$ dense in $C_0(S^*\Omega_w)$ in the supremum norm. By Lemma 4.1(3), $\limsup_{j \to \infty} |\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle| \le \|a_0\|_\infty$ for every $a_0 \in C_c^\infty(S^*\Omega_w)$. Given a subsequence of $(z_j)$, a diagonal extraction gives a further subsequence $(z_{j_k})$ along which $\Lambda(a_0) := \lim_{k \to \infty} \langle \mathrm{Op}_{h_{j_k}}(\tilde a_0) z_{j_k}, z_{j_k} \rangle$ exists for all $a_0 \in \mathcal{F}$. By Lemma 4.1(1) and (3), for any $a_0 \in C_c^\infty(S^*\Omega_w)$ and $f \in \mathcal{F}$, $\limsup_{k \to \infty} |\langle (\mathrm{Op}_{h_{j_k}}(\tilde a_0) - \mathrm{Op}_{h_{j_k}}(\tilde f)) z_{j_k}, z_{j_k} \rangle| \le \|a_0 - f\|_\infty$, so the limit $\Lambda(a_0)$ exists for all $a_0 \in C_c^\infty(S^*\Omega_w)$ and extends uniquely to a bounded linear functional on $C_0(S^*\Omega_w)$ with $\|\Lambda\| \le 1$. By Lemma 4.1(3), $\Lambda(a_0) \in [0, \infty)$ for every real $a_0 \ge 0$. By the Riesz–Markov–Kakutani theorem, $\Lambda(a_0) = \int_{S^*\Omega_w} a_0\, d\mu$ for a unique nonnegative Borel Radon measure $\mu$ on $S^*\Omega_w$ with $\mu(S^*\Omega_w) = \|\Lambda\| \le 1$. For any $a \in C_c^\infty(T^*\Omega_w)$, $a - \widetilde{a|_{S^*\Omega_w}}$ vanishes on $S^*\Omega_w$, so Lemma 4.1(4) gives $\langle \mathrm{Op}_{h_{j_k}}(a) z_{j_k}, z_{j_k} \rangle \to \int_{S^*\Omega_w} a\, d\mu$. Finally, for any defect measure $\mu$, taking $0 \le a_0 \in C_c^\infty(S^*\Omega_w)$ increasing pointwise to $1$ and using $\int a_0\, d\mu \le \|a_0\|_\infty \le 1$ yields $\mu(S^*\Omega_w) \le 1$.

(3) Because $\mathrm{supp}\, \zeta \times \mathbb{S}^1 \subset U_w$ and $\int_{U_w} \zeta\, d\mu_L = c_0 / A(w)$, the function $\bar a_0 := a_0 - \frac{A(w)}{c_0}(\int_{U_w} a_0\, d\mu_L)\zeta$ lies in $C_c^\infty(U_w)$ and has $\int_{U_w} \bar a_0\, d\mu_L = 0$. Applying (56) to $\bar a_0$, together with Lemma 4.1(1) and (4) ($\int \zeta |z_j|^2 = \langle \mathrm{Op}_{h_j}(\tilde\zeta) z_j, z_j \rangle + O(h_j)$), gives the first limit in (57). For the second, given $\varepsilon \in (0, \mu_c(w))$, choose $a_0 \in C_c^\infty(U_w)$ with $0 \le a_0 \le 1$ and $\int_{U_w} a_0\, d\mu_L \ge \mu_c(w) - \varepsilon$. By Lemma 4.1(3), $|\langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle| \le 1 + \varepsilon + O_{a_0, \varepsilon}(h_j)$, so

$$
m_j A(w)\bigl(\mu_c(w) - \varepsilon\bigr)
\le 1 + \varepsilon + O_{a_0, \varepsilon}(h_j) + \left| \langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle - m_j A(w) \int_{U_w} a_0\, d\mu_L \right|.
$$

Dividing by $A(w)(\mu_c(w) - \varepsilon)$, subtracting $A_c(w)^{-1} = (A(w)\mu_c(w))^{-1}$, taking positive parts, averaging over $1 \le j \le N$, sending $N \to \infty$ (via the first limit in (57)), and then letting $\varepsilon \downarrow 0$ yields the second limit in (57).

For (58), fix $\varepsilon > 0$ and pick $\chi \in C_c^\infty(\Omega_w)$ with $0 \le \chi \le 1$ and $\int_{\Omega_w} (1 - \chi)\, dx\, dy \le \varepsilon$. Split the integral in (46) using $1 = \chi + (1 - \chi)$. Because $\mathrm{supp}\, \psi \subset (-1, 0)$ is compact, $f_1 := \chi X^{\mathrm{in}}_x$ and $f_2 := \chi X^{\mathrm{in}}_y$ lie in $C_c^\infty((0, w) \times (-1, 0))$, so $a_0(x, \omega) := 2 f_1(x)\omega_1^2 + 2 f_2(x)\omega_1\omega_2 \in C_c^\infty(U_w)$. Since $(2\pi)^{-1} \int_{\mathbb{S}^1} 2\omega_1^2\, d\sigma = 1$ and $(2\pi)^{-1} \int_{\mathbb{S}^1} 2\omega_1\omega_2\, d\sigma = 0$, we have $A(w)\int_{U_w} a_0\, d\mu_L = \int_{\Omega_w} \chi X^{\mathrm{in}}_x\, dx\, dy$. Moreover, $\int_{\Omega_w} X^{\mathrm{in}}_x\, dx\, dy = \int_{-1}^0 \psi(y)(\phi(w) - \phi(0))\, dy = \int_{-1}^0 \psi(y)\, dy$, so $|\int_{\Omega_w} \chi X^{\mathrm{in}}_x - \int_{-1}^0 \psi| \le M_{X^{\mathrm{in}}} \varepsilon$. By (52) and Lemma 3.3 (49) (with $r = \mathcal{K} z_j$, $\|r\|_{L^2} \le 1$),

$$
\begin{aligned}
\left| \frac{1}{\lambda_j^0}\, q_{X^{\mathrm{in}}, \lambda_j^0}(z_j, z_j) - m_j \int_{-1}^0 \psi(y)\, dy \right|
&\le \left| \langle \mathrm{Op}_{h_j}(\tilde a_0) z_j, z_j \rangle - m_j A(w) \int_{U_w} a_0\, d\mu_L \right|
+ c_0^{-1} M_{X^{\mathrm{in}}} \varepsilon \\
&\quad + 2 M_{X^{\mathrm{in}}} \int_{\Omega_w} (1 - \chi)|z_j|^2\, dx\, dy + O_{\chi, X^{\mathrm{in}}}(h_j),
\end{aligned}
$$

since $(\lambda_j^0)^{-1} = h_j^2 < h_j$. Averaging over $1 \le j \le N$, sending $N \to \infty$ via (57) and Lemma 4.2(3), and then letting $\varepsilon \downarrow 0$ gives (58). $\square$

---

**Lemma 4.5 (Borel–Cantelli non-resonance and the full-measure set $\mathcal{W}$).**
There exists a Borel subset $\mathcal{W} \subset I_{\mathrm{diff}}$ with $|\mathcal{W}| = 1$ such that for every $w \in \mathcal{W}$:
1. there exists $J_0(w) \ge 1$ such that for all $j \ge J_0(w)$, if $\lambda_j(w) \in W^{(0)}$ (from (44)), then $0 \le -\lambda_j'(w)/\lambda_j(w) < 1/j$;
2. for every $\delta > 0$, both (18) and (19) hold.

*Proof.*
(1) For each $j \ge 1$, put $B_j := \{w \in I_{\mathrm{diff}} : \lambda_j(w) \in W^{(0)} \text{ and } -\lambda_j'(w)/\lambda_j(w) \ge 1/j\}$, which is Borel by Lemma 3.1(4). For any $0 < w_1 < w_2 < 1$, Lemma 3.4(1) and $\lambda_j(w_2) \ge 2\pi j$ (Lemma 2.1(4)) give

$$
|B_j \cap [w_1, w_2]| \le j \int_{\lambda_j(w_2)}^{\lambda_j(w_1)} \frac{\mathbf{1}_{W^{(0)}}(E)}{E}\, dE
\le \frac{1}{2\pi} \bigl| W^{(0)} \cap [2\pi j, \infty) \bigr|.
$$

In the sorted listing $e_1^0 \le e_2^0 \le \cdots$ of $R_0$, we have $e_i^0 > 19$ and $e_i^0 \ge 4\pi i$ (Lemma 2.1(4)). If $e_i^0 + (e_i^0)^{-3} \ge 2\pi j$, then $e_i^0 \ge 2\pi j - 1 > \pi j$. Splitting into $i \le j$ (at most $j$ terms, each with $e_i^0 > \pi j$) and $i > j$ (with $e_i^0 \ge 4\pi i$) yields

$$
\bigl| W^{(0)} \cap [2\pi j, \infty) \bigr|
\le \frac{2 j}{(\pi j)^3} + \sum_{i=j+1}^\infty \frac{2}{(4\pi i)^3}
\le \left( \frac{2}{\pi^3} + \frac{1}{64\pi^3} \right) \frac{1}{j^2} < \frac{1}{j^2},
$$

using $\sum_{i=j+1}^\infty i^{-3} \le \int_j^\infty x^{-3}\, dx = (2 j^2)^{-1}$ and $\pi > 3$. Letting $w_1 \downarrow 0$ and $w_2 \uparrow 1$ gives $|B_j| \le (2\pi j^2)^{-1}$. Since $\sum_{j=1}^\infty |B_j| < \infty$, the Borel set $\mathcal{W}_0 := I_{\mathrm{diff}} \setminus \limsup_{j \to \infty} B_j$ has measure $1$, and every $w \in \mathcal{W}_0$ satisfies (1) (as $\lambda_j'(w) \le 0$).

(2) Fix $\delta \in (0, 1]$. Set $c_i := 2 E_i^{-1}(\log E_i)^{-1-\delta}$ and $W^{(\delta)} := \bigcup_{i \in \mathcal{I}_0} [E_i - c_i, E_i + c_i]$. Since $E_i > 19 > e^2$, we have $\log E_i > 2$ and $c_i < 1$. For $j \ge 2$, put $B_j^{(\delta)} := \{w \in I_{\mathrm{diff}} : j \in \mathcal{C}_w \text{ and } \lambda_j(w) \in W^{(\delta)}\}$ (Borel). Whenever $j \in \mathcal{C}_w$, $A_c(w) < 2$ implies $-\lambda_j'(w)/\lambda_j(w) \ge (2 A_c(w))^{-1} > 1/4$. By (50) and $2\pi j \le \lambda_j(w) < 320 j$ (Lemma 2.1(4)), for every $0 < w_1 < w_2 < 1$,

$$
|B_j^{(\delta)} \cap [w_1, w_2]| \le 4 \int_{2\pi j}^{320 j} \frac{\mathbf{1}_{W^{(\delta)}}(E)}{E}\, dE
\le \frac{2}{\pi j} \bigl| W^{(\delta)} \cap [2\pi j, 320 j] \bigr|.
$$

Every $i \in \mathcal{I}_0$ with $[E_i - c_i, E_i + c_i] \cap [2\pi j, 320 j] \ne \emptyset$ satisfies $E_i \ge 2\pi j - 1 > \pi j > j$ (so $\log E_i > \log j > 0$) and $E_i \le 320 j + 1 \le 321 j$. There are at most $N_0^{\mathrm{reg}}(321 j) \le \frac{321}{4\pi} j < 30 j$ such indices, each contributing $2 c_i \le 4/(\pi j (\log j)^{1+\delta})$. Letting $w_1 \downarrow 0$, $w_2 \uparrow 1$ gives $|B_j^{(\delta)}| \le \frac{240}{\pi^2 j (\log j)^{1+\delta}}$, which is summable over $j \ge 2$. Thus $\mathcal{W}_{1, \delta} := I_{\mathrm{diff}} \setminus \limsup_{j \to \infty} B_j^{(\delta)}$ is Borel of measure $1$. If $w \in \mathcal{W}_{1, \delta}$, $j \in \mathcal{C}_w$ is large enough that $\lambda := \lambda_j(w) \notin W^{(\delta)}$, and some $i \in \mathcal{I}_0$ satisfied $|\lambda - E_i| < \lambda^{-1}(\log \lambda)^{-1-\delta}$, then (since $\lambda > 12 > e$) we would have $|\lambda - E_i| < 1$, so $E_i/\lambda < 1 + 1/\lambda < 13/12$ and $\log E_i / \log \lambda < 1 + \log(1 + 1/\lambda)/\log \lambda < 13/12$, whence $E_i(\log E_i)^{1+\delta} < (13/12)^3 \lambda(\log \lambda)^{1+\delta} < 2 \lambda(\log \lambda)^{1+\delta}$ (as $2197 < 3456$) and $|\lambda - E_i| < c_i$, a contradiction. Thus (18) holds for $\delta$.

Next, for $m \ge 4$, put $K_m := 2^m \ge 16$, $s_{K_m} := (\log K_m)^{-1-\delta} < 1$, $\tau_m := 32 s_{K_m} < 32$, $S_m := \bigcup_{i \in \mathcal{I}_0} [E_i - \tau_m, E_i + \tau_m]$, and $Y_m(w) := K_m^{-2} \#\{j \in \mathcal{C}_w : 200 \le \lambda_j(w) \le K_{m+1}^2,\ \lambda_j(w) \in S_m\}$ (Borel). For any $0 < w_1 < w_2 < 1$, using $1 \le 4(-\lambda_j'(w)/\lambda_j(w))$ on $\mathcal{C}_w$, (51), and $N_{w_2}(E)/E \le (2\pi)^{-1}$ (Lemma 2.1(4)),

$$
\int_{w_1}^{w_2} Y_m(w)\, dw
\le \frac{4}{K_m^2} \int_{200}^{4 K_m^2} \mathbf{1}_{S_m}(E)\, \frac{N_{w_2}(E) - N_{w_1}(E)}{E}\, dE
\le \frac{2}{\pi K_m^2} \cdot 2 \tau_m N_0^{\mathrm{reg}}(4 K_m^2 + 32)
\le \frac{160}{\pi^2 (m \log 2)^{1 + \delta}},
$$

since $4 K_m^2 + 32 \le 5 K_m^2$ and $N_0^{\mathrm{reg}}(5 K_m^2) \le 5 K_m^2 / (4\pi)$. Letting $w_1 \downarrow 0$, $w_2 \uparrow 1$ and summing over $m \ge 4$ via Tonelli's theorem shows that $\mathcal{W}_{2, \delta} := \{w \in I_{\mathrm{diff}} : \sum_{m=4}^\infty Y_m(w) < \infty\}$ is Borel of measure $1$. For $w \in \mathcal{W}_{2, \delta}$ and $K \in [K_m, K_{m+1}]$ ($m \ge 5$), we have $s_K \le s_{K_m} < 1$. If $\lambda_j(w) \ge 200$ and $|\bar N_w(\lambda_j(w)) - \bar N_w(E_i)| \le s_K$, then by Lemma 2.1(3), $\bar N_w(E_i) \ge \bar N_w(200) - 1 \ge \bar N_w(100) + \frac{100}{32} - 1 > \bar N_w(100)$, forcing $E_i > 100$, and hence $|\lambda_j(w) - E_i| \le 32 s_{K_m} = \tau_m$ (so $\lambda_j(w) \in S_m$). Since $N_w(K^2) \ge \lfloor K^2/320 \rfloor \ge K_m^2/640$ (as $K_m^2 \ge 1024$) and $N_w(200) \le 200/(2\pi) < 32$, the ratio in (19) is at most $640(32 K_m^{-2} + Y_m(w)) \to 0$ as $K \to \infty$.

Finally, set $\mathcal{W} := \mathcal{W}_0 \cap \bigcap_{r=1}^\infty (\mathcal{W}_{1, 1/r} \cap \mathcal{W}_{2, 1/r})$, a Borel subset of $I_{\mathrm{diff}}$ of measure $1$. For any $\delta > 0$, choosing $r \in \mathbb{Z}_{\ge 1}$ with $1/r \le \delta$ implies (18) and (19) for $\delta$ (since $\log \lambda_j(w) > 1$ and $\log K > 1$ for $K \ge 15$). $\square$

---

*Proof of Theorem 2.*
Let $\mathcal{W}$ be the Borel set of Lemma 4.5. Part (c) is already proved by Lemma 4.5(2).

*(a)* Fix $w \in \mathcal{W}$ and an orthonormal eigenbasis $(u_j)_{j \ge 1}$ of $H(w)$, and apply Lemmas 4.1–4.4 with $\mathcal{K} = 0$ (so $\lambda_j^0 = \lambda_j(w)$, $z_j = u_j$). Fix $\zeta \in C_c^\infty((0, w) \times (-1, 0))$ with $0 \le \zeta \le 1$ and $c_0 := \int_{\Omega_w} \zeta\, dx\, dy > 0$, put $m_j := c_0^{-1} \int_{\Omega_w} \zeta |u_j|^2\, dx\, dy$, choose a countable subset $\mathcal{F}_U \subset C_c^\infty(U_w)$ dense in $C_0(U_w)$ in the supremum norm, and fix a stem-only field $X_1^{\mathrm{in}} = \phi \psi_1$ as in Lemma 3.1(3) with $\int_{-1}^0 \psi_1(y)\, dy \ge 1/2$. Applying Lemma 4.4(1) to the sequences in (57) (for all $a_0 \in \mathcal{F}_U$) and (58) (for $X_1^{\mathrm{in}}$) yields a subset $\mathcal{G}_1 \subset \mathbb{Z}_{\ge 1}$ of natural density $1$.

Set $\mathcal{B}_w^{(0)} := \{j \ge J_0(w) : \lambda_j(w) \in W^{(0)}\}$, where $J_0(w)$ is from Lemma 4.5(1), so $0 \le -\lambda_j'(w)/\lambda_j(w) < 1/j$ for all $j \in \mathcal{B}_w^{(0)}$. To bound its lower density, fix $\rho \in (w, 1)$, set $w_2 := (w + \rho)/2$, and let $M_{**} = M_{**}(w_2, \rho)$ be as in Lemma 2.6. For $N$ large enough that $K := \sqrt{\lambda_N(w) - 1} \ge \max(15, M_{**}^2, \lambda_{J_0(w)}(w) + 2)$, Lemma 2.6 gives an injection $\iota : \mathcal{S}_{\rho, K} \to \{j \ge 1 : \lambda_j(w) \in W^{(0)} \cap [K - 1, K^2]\}$. Every $j$ in the image satisfies $\lambda_j(w) \ge K - 1 > \lambda_{J_0(w)}(w)$ (so $j > J_0(w)$) and $\lambda_j(w) \le \lambda_N(w) - 1 < \lambda_N(w)$ (so $j < N$). Hence $\#(\mathcal{B}_w^{(0)} \cap [1, N]) \ge \#\mathcal{S}_{\rho, K} \ge N_\rho^{\mathrm{reg}}(K^2 - 1) - N_0^{\mathrm{reg}}(K)$. By (11), Lemma 2.1(4), and $N/\lambda_N(w) \to A(w)/(4\pi)$, we get $\liminf_{N \to \infty} N^{-1} \#(\mathcal{B}_w^{(0)} \cap [1, N]) \ge A_r(\rho)/A(w)$; letting $\rho \downarrow w$ gives $\liminf_{N \to \infty} N^{-1} \#(\mathcal{B}_w^{(0)} \cap [1, N]) \ge \mu_r(w)$.

Put $\mathcal{B}_w^{(1)} := \mathcal{B}_w^{(0)} \cap \mathcal{G}_1$ and $\mathcal{A}_w^{(0)} := \mathcal{G}_1 \setminus \mathcal{B}_w^{(0)}$. Since $\mathcal{G}_1$ has density $1$, $\limsup_{N \to \infty} N^{-1} \#(\mathcal{A}_w^{(0)} \cap [1, N]) \le 1 - \mu_r(w) = \mu_c(w)$. For $j \in \mathcal{B}_w^{(1)}$, Lemma 3.2(1) gives

$$
\frac{1}{2} m_j \le m_j \int_{-1}^0 \psi_1(y)\, dy
\le -\frac{\lambda_j'(w)}{\lambda_j(w)} + \left| \frac{1}{\lambda_j(w)}\, q_{X_1^{\mathrm{in}}, \lambda_j(w)}(u_j, u_j) - m_j \int_{-1}^0 \psi_1(y)\, dy \right|
< \frac{1}{j} + o(1),
$$

so $\lim_{j \to \infty,\, j \in \mathcal{B}_w^{(1)}} m_j = 0$. By Lemma 4.2(3), $N^{-1} \sum_{j=1}^N m_j \to A(w)^{-1} = \mu_c(w)/A_c(w)$. Since $m_j \in [0, c_0^{-1}]$, $\mathcal{G}_1^c$ has density $0$, and $m_j \to 0$ along $\mathcal{B}_w^{(1)}$, we obtain $\lim_{N \to \infty} N^{-1} \sum_{j \in \mathcal{A}_w^{(0)} \cap [1, N]} m_j = \mu_c(w)/A_c(w)$. Using $(A_c(w)^{-1} - m_j)_+ = A_c(w)^{-1} - m_j + (m_j - A_c(w)^{-1})_+$ and (57),

$$
0 \le \frac{1}{N} \sum_{j \in \mathcal{A}_w^{(0)} \cap [1, N]} \bigl(A_c(w)^{-1} - m_j\bigr)_+
= \frac{\#(\mathcal{A}_w^{(0)} \cap [1, N])}{N A_c(w)} - \frac{\mu_c(w)}{A_c(w)} + o(1).
$$

This forces $\liminf_{N \to \infty} N^{-1} \#(\mathcal{A}_w^{(0)} \cap [1, N]) \ge \mu_c(w)$, and therefore $\lim_{N \to \infty} N^{-1} \#(\mathcal{A}_w^{(0)} \cap [1, N]) = \mu_c(w)$, $\lim_{N \to \infty} N^{-1} \#(\mathcal{B}_w^{(1)} \cap [1, N]) = \mu_r(w)$, and $\lim_{N \to \infty} N^{-1} \sum_{j \in \mathcal{A}_w^{(0)} \cap [1, N]} (A_c(w)^{-1} - m_j)_+ = 0$.

Next, set $O_w := \Omega_w \setminus (Q \cap \{x^2 + y^2 \ge w^2\}) = S_w \cup (Q \cap \{x^2 + y^2 < w^2\})$, which is open with $O_w \times \mathbb{S}^1 \subset U_w$. For each $k \ge 1$, choose $\psi_k' \in C_c^\infty(O_w)$ and $\tilde\psi_k' \in C_c^\infty(Q \cap \{x^2 + y^2 > w^2\})$ taking values in $[0, 1]$ with $|O_w| - \int \psi_k' \le 1/k$ and $|Q \cap \{x^2 + y^2 > w^2\}| - \int \tilde\psi_k' \le 1/k$. Then $\chi_k := \psi_k' + \tilde\psi_k' \in C_c^\infty(\Omega_w)$ satisfies $0 \le \chi_k \le 1$, $\int_{\Omega_w} (1 - \chi_k)\, dx\, dy \le 2/k$, and $\mathbf{1}_{O_w} \le \psi_k' + (1 - \chi_k)$. By Lemma 4.1(4), (57) applied to $\psi_k' \in C_c^\infty(U_w)$, and $m_j \to 0$ on $\mathcal{B}_w^{(1)}$, we have $N^{-1} \sum_{j \in \mathcal{B}_w^{(1)} \cap [1, N]} \int \psi_k' |u_j|^2 \to 0$; combining with Lemma 4.2(3) gives $\limsup_{N \to \infty} N^{-1} \sum_{j \in \mathcal{B}_w^{(1)} \cap [1, N]} \int_{O_w} |u_j|^2 \le 2/(k A(w))$. Letting $k \to \infty$ shows that this Cesàro average vanishes.

Apply Lemma 4.4(1) to $\mathbf{1}_{j \in \mathcal{A}_w^{(0)}} (A_c(w)^{-1} - m_j)_+$ and $\mathbf{1}_{j \in \mathcal{B}_w^{(1)}} \int_{O_w} |u_j|^2$ to obtain a density-one set $\mathcal{G}_2$, and define $\mathcal{A}_w := \mathcal{A}_w^{(0)} \cap \mathcal{G}_2$ and $\mathcal{B}_w := \mathcal{B}_w^{(1)} \cap \mathcal{G}_2$. Then $\mathcal{A}_w$ and $\mathcal{B}_w$ are disjoint and satisfy (15). For any subsequence $(u_{j_k})$ of $(u_j)_{j \in \mathcal{G}_1}$ with defect measure $\mu$ and $m_{j_k} \to m_*$, we have $\int_{U_w} a_0\, d\mu = m_* A(w) \int_{U_w} a_0\, d\mu_L$ for all $a_0 \in \mathcal{F}_U$, hence $\mu|_{U_w} = m_* A(w) \mu_L|_{U_w}$ by density of $\mathcal{F}_U$ in $C_0(U_w)$ and Riesz uniqueness.
- Along $\mathcal{A}_w$, $m_j \to A_c(w)^{-1}$, so every defect measure $\mu$ satisfies $\mu|_{U_w} = \mu_c(w)^{-1} \mu_L|_{U_w}$, giving $\mu(U_w) = 1$. Since $\mu(S^*\Omega_w) \le 1$ by Lemma 4.4(2), $\mu(S^*\Omega_w \setminus U_w) = 0$ and $\mu = \mu_c(w)^{-1} \mu_L|_{U_w}$. Because every subsequence of $(u_j)_{j \in \mathcal{A}_w}$ admits a further subsequence with this unique defect measure, $\lim_{j \to \infty,\, j \in \mathcal{A}_w} \langle \mathrm{Op}_{h_j}(a) u_j, u_j \rangle = \mu_c(w)^{-1} \int_{U_w} a\, d\mu_L$ for all $a \in C_c^\infty(T^*\Omega_w)$. For $\chi \in C_c^\infty(\Omega_w)$ with $0 \le \chi \le 1$, Lemma 4.1(4) gives $\int_{\Omega_w} \chi |u_j|^2 \to \mu_c(w)^{-1} \int_{U_w} \chi\, d\mu_L$, and subtracting from $\|u_j\|_{L^2}^2 = 1 = \mu_c(w)^{-1} \mu_L(U_w)$ gives the claim for $1 - \chi$.
- Along $\mathcal{B}_w$, $m_j \to 0$, so every defect measure satisfies $\mu|_{U_w} = 0$, and $\int_{Q \cap \{x^2 + y^2 \ge w^2\}} |u_j|^2 = 1 - \int_{O_w} |u_j|^2 \to 1$. For any $a \in C_c^\infty(T^*\Omega_w)$, since $\|\mathrm{Op}_{h_j}(a)\|_{\mathrm{op}} = O_a(1)$, $(\mathcal{A}_w \cup \mathcal{B}_w)^c$ has density $0$, and $N^{-1} \sum_{j \in \mathcal{A}_w \cap [1, N]} \langle \mathrm{Op}_{h_j}(a) u_j, u_j \rangle \to \int_{U_w} a\, d\mu_L$, subtracting from Lemma 4.2(4) (and using $\mu_L(S^*\Omega_w \setminus (\mathcal{R}_w \cup U_w)) = 0$) yields $N^{-1} \sum_{j \in \mathcal{B}_w \cap [1, N]} \langle \mathrm{Op}_{h_j}(a) u_j, u_j \rangle \to \int_{\mathcal{R}_w} a\, d\mu_L$.

*(b)* Since $\mathcal{B}_w \subset \mathcal{B}_w^{(0)}$, the second assertion of (16) holds. Fix a smooth bump $\rho_0 \in C_c^\infty((0, 1))$ with $\rho_0 \ge 0$, $\int_0^1 \rho_0 = 1$, and $\|\rho_0\|_\infty \le 2$ (obtained by normalizing a $[0, 1]$-valued bump in $C_c^\infty((0, 1))$ equal to $1$ on $[1/4, 3/4]$). For any $\eta \in (0, \min(w/2, (1 - w)/4))$, note that $w - \eta/4 - w/2 = w/2 - \eta/4 > 3\eta/4$ and $(w + \eta) - (w + \eta/4) = 3\eta/4$. Integrating rescaled copies of $\rho_0$ on $(w/2, w - \eta/4)$, $(w + \eta/4, w + \eta)$, and $(0, \eta)$ produces $\alpha \in C_c^\infty((0, w + \eta))$ and $\beta \in C^\infty(\mathbb{R})$ as in Lemma 3.1(2) (with $w_1 = w_2 = w$) satisfying $|\alpha'| \le 8/(3\eta) < 4/\eta$ and $|\beta'| \le 2/\eta < 4/\eta$. Put $X := \alpha \beta$.

For any $\chi \in C_c^\infty(\Omega_w)$ with $0 \le \chi \le 1$, Lemma 3.2(2) gives $-\lambda_j'(w)/\lambda_j(w) = \lambda_j(w)^{-1} q_{X, \lambda_j(w)}(u_j, u_j)$. Splitting with $1 = \chi + (1 - \chi)$ and applying (52), (49) (with $r = 0$), and part (a), we obtain

$$
\limsup_{\substack{j \to \infty \\ j \in \mathcal{A}_w}}
\left| -\frac{\lambda_j'(w)}{\lambda_j(w)} - \frac{1}{\mu_c(w)} \int_{U_w} \chi\bigl(2 X_x \omega_1^2 + 2 X_y \omega_1 \omega_2\bigr)\, d\mu_L \right|
\le \frac{2 M_X}{\mu_c(w)} \int_{U_w} (1 - \chi)\, d\mu_L
\le \frac{2 M_X}{A_c(w)} \int_{\Omega_w} (1 - \chi)\, dx\, dy.
$$

Letting $\chi \uparrow \mathbf{1}_{\Omega_w}$ (with $\eta$ fixed) shows that $L := \lim_{j \to \infty,\, j \in \mathcal{A}_w} (-\lambda_j'(w)/\lambda_j(w))$ exists and equals $\mu_c(w)^{-1} \int_{U_w} (2 X_x \omega_1^2 + 2 X_y \omega_1 \omega_2)\, d\mu_L$. Integrating over all of $S^*\Omega_w$ gives

$$
\int_{S^*\Omega_w} \bigl(2 X_x \omega_1^2 + 2 X_y \omega_1 \omega_2\bigr)\, d\mu_L
= \frac{1}{A(w)} \int_{\Omega_w} X_x(x, y)\, dx\, dy
= \frac{1}{A(w)} \int_{-1}^0 \bigl(\alpha(w) - \alpha(0)\bigr)\, dy
= \frac{1}{A(w)},
$$

since for $y \in (0, \eta)$ we have $\sqrt{1 - y^2} > w + \eta$ so $\alpha(\sqrt{1 - y^2}) = \alpha(0) = 0$, and for $y \in [\eta, 1)$ we have $\beta(y) = 0$. On $\mathcal{R}_w \cap (\mathrm{supp}\, X \times \mathbb{S}^1)$, we have $0 < y \le \eta$, $x \le w + \eta$, and $x^2 > w^2 - y^2 \ge w^2 - \eta^2 > (w - \eta)^2$ (as $w > 2\eta$), so $(x, y) \in (w - \eta, w + \eta) \times (0, \eta)$, a rectangle of area $2\eta^2$. Since $|2 X_x \omega_1^2 + 2 X_y \omega_1 \omega_2| \le 2|X_x| + |X_y| \le 12/\eta$, we obtain

$$
\left| L - \frac{1}{A_c(w)} \right|
= \frac{1}{\mu_c(w)} \left| \int_{\mathcal{R}_w} \bigl(2 X_x \omega_1^2 + 2 X_y \omega_1 \omega_2\bigr)\, d\mu_L \right|
\le \frac{24\eta}{A_c(w)}.
$$

Letting $\eta \downarrow 0$ yields $L = 1/A_c(w)$, proving (16). For any $\varepsilon \in (0, 1)$, (16) implies that all sufficiently large $j \in \mathcal{A}_w$ belong to $\mathcal{C}_{w,\varepsilon}$ and all sufficiently large $j \in \mathcal{B}_w$ lie outside $\mathcal{C}_{w,\varepsilon}$, so $\mathcal{C}_{w,\varepsilon} \triangle \mathcal{A}_w$ differs from a subset of $(\mathcal{A}_w \cup \mathcal{B}_w)^c$ by finitely many elements and therefore has natural density $0$. By (48) on $[w/2, (w + 1)/2]$, $0 \le -\lambda_j'(w)/\lambda_j(w) \le C_w$ uniformly in $j \ge 1$. Thus the summands in (17) are uniformly bounded by $C_w + A_c(w)^{-1}$ and tend to $0$ along both $\mathcal{A}_w$ and $\mathcal{B}_w$; since $(\mathcal{A}_w \cup \mathcal{B}_w)^c$ has density $0$ and $N_w(K^2)/K^2 \to A(w)/(4\pi)$, (17) follows.

*(d)* Fix $0 < w_1 < w_2 < \rho < 1$ and $M_0 \ge M_*(w_2, \rho)$. By Lemma 3.1(4) (choosing $\eta < \min(w_1/2, (1 - w_2)/4, (\rho - w_2)/6)$), each $\gamma_k$ is non-increasing and Lipschitz on $[w_1, w_2]$ (as $\gamma_k(w) \le \gamma_k(w_1)$ and $\log \gamma_k$ is $C_I$-Lipschitz), with $0 \le -\gamma_k'(w)/\gamma_k(w) \le C_I$ on the Borel set $I_c \subset (w_1, w_2)$ of measure $w_2 - w_1$ where all $\gamma_k$ are differentiable (and each $\gamma_k'$ is Borel on $I_c$, as in Lemma 3.1(4)). Put $N_{c, w}(E) := \#\{k \ge 1 : \gamma_k(w) \le E\} = N_{H_0(w)}(E) - N_{\rho, M_0}^{\mathrm{reg}}(E)$, where $N_{H_0(w)}(E) := \#\{j \ge 1 : \lambda_j^0(w) \le E\} \in [N_w(E - 1), N_w(E + 1)]$. Since $0 \le N_\rho^{\mathrm{reg}}(E) - N_{\rho, M_0}^{\mathrm{reg}}(E) \le N_0^{\mathrm{reg}}(M_0^2)$, Lemma 2.1(5) and (11) give

$$
\lim_{E \to \infty} \frac{N_{c, w}(E)}{E} = \frac{A(w) - A_r(\rho)}{4\pi} = \frac{A_c(w) + A_r(w) - A_r(\rho)}{4\pi}
\tag{59}
$$

uniformly for $w \in [w_1, w_2]$. Also $\gamma_1(w) \ge \lambda_1(w) > 12$ and $N_{c, w}(E) \le N_w(E + 1) \le (E + 1)/(2\pi)$ for all $E > 0$.

Fix $w \in I_c$ and apply Lemmas 4.2 and 4.4 to $H_0(w) = H(w) - \mathcal{K}_{\rho, M_0}$ (since $\|\mathcal{K}_{\rho, M_0}\|_{\mathrm{tr}} \le 1$), using an orthonormal eigenbasis $(z_j)$ obtained by sorting $(U \delta_i)_{i \in \mathcal{I}_{\rho, M_0}}$ (eigenvalues $E_i$) together with an orthonormal eigenbasis $(\tilde u_k)_{k \ge 1}$ of $H_c(w)$ (eigenvalues $\gamma_k(w)$). Fix $\zeta \in C_c^\infty((0, w) \times (-1, 0))$ with $0 \le \zeta \le 1$ and $c_0 := \int_{\Omega_w} \zeta\, dx\, dy > 0$, and put $\tilde m_k := c_0^{-1} \int_{\Omega_w} \zeta |\tilde u_k|^2\, dx\, dy$. Because every $U \delta_i \in V \subset L^2(Q_{r_0})$ vanishes on $(0, w) \times (-1, 0)$, Lemma 4.2(3) gives $\lim_{K \to \infty} K^{-2} \sum_{\gamma_k(w) \le K^2} \tilde m_k = (4\pi)^{-1}$, and (57) (at $N = N_{H_0(w)}(K^2)$) gives $\lim_{K \to \infty} K^{-2} \sum_{\gamma_k(w) \le K^2} (\tilde m_k - A_c(w)^{-1})_+ = 0$. Combining with (59) yields

$$
\lim_{K \to \infty} \frac{1}{K^2} \sum_{\gamma_k(w) \le K^2} \bigl(A_c(w)^{-1} - \tilde m_k\bigr)_+
= \frac{A_c(w) + A_r(w) - A_r(\rho)}{4\pi A_c(w)} - \frac{1}{4\pi}
= \frac{A_r(w) - A_r(\rho)}{4\pi A_c(w)}.
$$

Set $x_k(w) := -\gamma_k'(w)/\gamma_k(w) - A_c(w)^{-1}$. For any $\varepsilon \in (0, 1)$, choose $X^{\mathrm{in}} = \phi \psi$ as in Lemma 3.1(3) with $1 - \varepsilon \le \int_{-1}^0 \psi(y)\, dy \le 1$. By Lemma 3.2(3),

$$
\bigl(-x_k(w)\bigr)_+
\le \bigl(A_c(w)^{-1} - \tilde m_k\bigr)_+ + \varepsilon \tilde m_k
+ \left| \frac{1}{\gamma_k(w)}\, q_{X^{\mathrm{in}}, \gamma_k(w)}(\tilde u_k, \tilde u_k) - \tilde m_k \int_{-1}^0 \psi(y)\, dy \right|.
$$

Summing over $\gamma_k(w) \le K^2$, dividing by $K^2$, sending $K \to \infty$ using (58) (at $N = N_{H_0(w)}(K^2)$), and then letting $\varepsilon \downarrow 0$, we obtain $\limsup_{K \to \infty} K^{-2} \sum_{\gamma_k(w) \le K^2} (-x_k(w))_+ \le \frac{A_r(w) - A_r(\rho)}{4\pi A_c(w)}$ for every $w \in I_c$. Since $0 \le K^{-2} \sum_{\gamma_k(w) \le K^2} (-x_k(w))_+ \le N_{c, w}(K^2)/(K^2 A_c(w_1)) \le (\pi A_c(w_1))^{-1}$ for all $K \ge 1$ and $w \in I_c$, reverse Fatou's lemma (applied along any sequence $K_n \to \infty$) gives

$$
\limsup_{K \to \infty} \int_{w_1}^{w_2} \frac{1}{K^2} \sum_{\gamma_k(w) \le K^2} \bigl(-x_k(w)\bigr)_+\, dw
\le L_0 := \int_{w_1}^{w_2} \frac{A_r(w) - A_r(\rho)}{4\pi A_c(w)}\, dw.
$$

On the other hand, applying (51) to $(\gamma_k)_{k \ge 1}$ with $f \equiv 1$ and $E_0 = K^2$ yields

$$
\int_{w_1}^{w_2} \frac{1}{K^2} \sum_{\gamma_k(w) \le K^2} \left(-\frac{\gamma_k'(w)}{\gamma_k(w)}\right) dw
= \frac{1}{K^2} \int_0^{K^2} \frac{N_{c, w_2}(E) - N_{c, w_1}(E)}{E}\, dE
\xrightarrow[K \to \infty]{} \frac{A(w_2) - A(w_1)}{4\pi} = \frac{w_2 - w_1}{4\pi},
$$

because the integrand vanishes for $E \le 12$, is bounded by $(E + 1)/(2\pi E) \le \pi^{-1}$ for $E > 12$, and converges to $(w_2 - w_1)/(4\pi)$ as $E \to \infty$ by (59). Subtracting $\int_{w_1}^{w_2} \frac{N_{c, w}(K^2)}{K^2 A_c(w)}\, dw \to \frac{w_2 - w_1}{4\pi} + L_0$ (by uniform convergence in (59)) gives $\lim_{K \to \infty} \int_{w_1}^{w_2} K^{-2} \sum_{\gamma_k(w) \le K^2} x_k(w)\, dw = -L_0$. Using $-x \le |x| = x + 2(-x)_+$ yields both $\liminf \ge L_0$ and $\limsup \le -L_0 + 2 L_0 = L_0$, establishing (20). $\square$


---

## 5. Proofs of Theorems 3 and 4

**Lemma 5.1 (Unfolding comparison, gap-probability/CDF relation, and measurability).**
1. Fix $M \ge 0$. For every $w \in (0, 1)$, every $E \ge 400 + 100 M$, and every $E' \ge 0$, put $\eta_E := 256 M / \sqrt{E}$ (so $\eta_E < 16 M$ when $M > 0$). If $|\bar N_w(E') - \bar N_w(E)| \le M$, then $E' > 100$ and $|E' - E| \le 32 M$. Moreover, for every $a, b \in [-M, M]$ with $a \le b$,

$$
\bar N_w(E') - \bar N_w(E) \in [a, b] \implies E' - E \in [\beta_w a - \eta_E,\, \beta_w b + \eta_E],
\tag{60}
$$

   and conversely $E' - E \in [\beta_w a + \eta_E, \beta_w b - \eta_E] \implies \bar N_w(E') - \bar N_w(E) \in [a, b]$ (with the same two implications holding when all four intervals are open).
2. For every $w \in (0, 1)$, every $K \ge 15$, and every Borel function $H : \mathbb{R} \to \mathbb{C}$ with $\|H\|_\infty \le 1$,

$$
\left| \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} H(x)\, dx - \frac{1}{K^2} \int_0^{K^2} H(\bar N_w(E))\, dE \right| \le \frac{21}{K}.
\tag{61}
$$

   Furthermore, if $U = \bigcup_{\ell=1}^r (a_\ell, b_\ell) \subset [-M, M]$ ($r \ge 0$, $M \ge 0$) and $Y \subset [0, \infty)$ is a locally finite multiset satisfying $\#(Y \cap [0, T]) \le T/(2\pi)$ for all $T > 0$, then setting $\tilde Y := \bar N_w(Y)$, we have for all $w \in (0, 1)$ and all $K \ge 400 + 100 M$,

$$
\frac{1}{K^2} \int_0^{K^2} \bigl| g_{\tilde Y, U}(\bar N_w(E)) - g_{Y, \beta_w U}(E) \bigr|\, dE
\le \frac{1}{K} + \frac{1024 r M}{\pi \sqrt{K}}.
\tag{62}
$$

3. For $w \in (0, 1)$, $K \ge 15$, and $s \ge 0$, set $N_{w,K}^C := \#\{j \in \mathcal{C}_w : \lambda_j(w) \le K^2\}$ and define

$$
\begin{aligned}
\tilde E_{w,K}(s) &:= 1 - \rho_{w,K} \int_0^s \bigl(1 - F_{w,K}(u)\bigr)\, du, & \rho_{w,K} &:= \frac{N_w(K^2) - 1}{\bar N_w(K^2)}, \\
\tilde E_{R,w,K}(s) &:= 1 - \rho_{R,w,K} \int_0^s \bigl(1 - F_{R,w,K}(u)\bigr)\, du, & \rho_{R,w,K} &:= \frac{\max(N_w^{\mathrm{reg}}(K^2) - 1, 0)}{\bar N_w(K^2)}, \\
\tilde E_{C,w,K}(s) &:= 1 - \rho_{C,w,K} \int_0^s \bigl(1 - F_{C,w,K}(u)\bigr)\, du, & \rho_{C,w,K} &:= \frac{\max(N_{w,K}^C - 1, 0)}{\bar N_w(K^2)}.
\end{aligned}
$$

   Then $\rho_{w,K}, \rho_{R,w,K}, \rho_{C,w,K} \in [0, 6]$, all three functions $\tilde E_{\bullet, w, K}$ are convex, non-increasing, and $6$-Lipschitz on $[0, \infty)$, and

$$
\max\Bigl( \bigl|E_{w,K}(s) - \tilde E_{w,K}(s)\bigr|,\, \bigl|E_{R,w,K}(s) - \tilde E_{R,w,K}(s)\bigr|,\, \bigl|E_{C,w,K}(s) - \tilde E_{C,w,K}(s)\bigr| \Bigr)
\le \frac{22 s}{\bar N_w(K^2)} \le \frac{704 s}{K^2}.
\tag{63}
$$

4. For every $K \ge 15$, $s \ge 0$, and $\Theta \ge 1$, the functions $F_{w,K}(s)$, $F_{R,w,K}(s)$, $F_{C,w,K}(s)$, $E_{w,K}(s)$, $E_{R,w,K}(s)$, $E_{C,w,K}(s)$, $\mathcal{D}_{R,w,K}(s; \Theta)$, and $\mathcal{D}_{C,w,K}(s; \Theta)$ are Borel measurable in $w \in (0, 1)$, as are $\sup_{s \in [0, S]}$ and $\sup_{s \ge 0}$ of continuous combinations of $F_{\bullet, w, K}(s)$, $E_{\bullet, w, K}(s)$, $e^{-\mu_r(w) s}$, and $F_{\mathrm{BR}}(s; \mu_c(w))$, as well as $\limsup_{K \to \infty}$ and $\liminf_{K \to \infty}$ of continuous combinations of $F_{\bullet, w, K}(s)$, $\mathcal{D}_{R,w,K}(s; \Theta)$, and $\mathcal{D}_{C,w,K}(s; \Theta)$.

*Proof.*
(1) Since $E \ge 400 + 100 M > 100 + 32 M$, if $|\bar N_w(E') - \bar N_w(E)| \le M$, then Lemma 2.1(3) gives $\bar N_w(E') \ge \bar N_w(E) - M \ge \bar N_w(100) + (E - 100)/32 - M > \bar N_w(100) \ge \sup_{[0, 100]} \bar N_w$, so $E' > 100$; the mean value theorem and $\bar N_w' \ge 1/32$ on $[100, \infty)$ then give $|E' - E| \le 32 M$. Now, for any $E' \ge 0$ with $|E' - E| \le 32 M$, every $\lambda$ between $E$ and $E'$ satisfies $\lambda \ge E - 32 M \ge E/2 \ge 200$. Since $L_\partial = 4 + \pi/2 < 6 < 2\pi$ and $\sqrt{2} < 2$, we have $0 < \beta_w^{-1} - \bar N_w'(\lambda) = L_\partial/(8\pi\sqrt{\lambda}) \le L_\partial/(8\pi\sqrt{E/2}) < (2\sqrt{E})^{-1}$. Since $\beta_w < 16$ (Lemma 2.1(2)),

$$
\bigl| (E' - E) - \beta_w\bigl(\bar N_w(E') - \bar N_w(E)\bigr) \bigr|
= \beta_w \left| \int_E^{E'} \bigl(\beta_w^{-1} - \bar N_w'(\lambda)\bigr)\, d\lambda \right|
\le \frac{8 |E' - E|}{\sqrt{E}} \le \frac{256 M}{\sqrt{E}} = \eta_E.
$$

This immediately gives (60) (and its open-interval version). Conversely, if $E' - E \in [\beta_w a + \eta_E, \beta_w b - \eta_E]$, then $|E' - E| \le \beta_w M \le 16 M \le 32 M$, so the same inequality gives $\beta_w(\bar N_w(E') - \bar N_w(E)) \in [\beta_w a, \beta_w b]$ (and strictly inside for open intervals).

(2) Let $E_0(w) := 4(L_\partial/(2 A(w)))^2 \in (0, 64)$ be the unique positive zero of $\bar N_w$. Since $\bar N_w$ maps $[E_0(w), K^2]$ strictly increasingly onto $[0, \bar N_w(K^2)]$, substituting $x = \bar N_w(E)$ gives $\int_0^{\bar N_w(K^2)} H(x)\, dx = \int_{E_0(w)}^{K^2} H(\bar N_w(E))\bar N_w'(E)\, dE$. Note that $\beta_w L_\partial / (4\pi) = L_\partial / A(w) < 16/\pi + 2 < 8$ (as $\pi > 3$) and $\beta_w^{-1} K^2 - \bar N_w(K^2) = L_\partial K / (4\pi)$. Hence

$$
\begin{aligned}
\left| \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} H(x)\, dx - \frac{1}{K^2} \int_0^{K^2} H(\bar N_w(E))\, dE \right|
&\le \left| 1 - \frac{\beta_w \bar N_w(K^2)}{K^2} \right|
+ \frac{\beta_w}{K^2} \int_{E_0(w)}^{K^2} \bigl(\beta_w^{-1} - \bar N_w'(E)\bigr)\, dE
+ \frac{E_0(w)}{K^2} \\
&\le \frac{8}{K} + \frac{\beta_w L_\partial}{4\pi K^2}\bigl(K - \sqrt{E_0(w)}\bigr) + \frac{64}{K^2}
\le \frac{8}{K} + \frac{8}{K} + \frac{5}{K} = \frac{21}{K},
\end{aligned}
$$

since $K \ge 15$ gives $64/K < 5$, proving (61). For (62), put $\eta_K := 256 M / \sqrt{K} \le 16 M$. For $E \in [K, K^2]$, part (1) implies that $g_{\tilde Y, U}(\bar N_w(E)) \ne g_{Y, \beta_w U}(E)$ only if there exist $\ell \in \{1, \dots, r\}$ and $y \in Y$ with $y - E \in [\beta_w a_\ell - \eta_K, \beta_w a_\ell + \eta_K] \cup [\beta_w b_\ell - \eta_K, \beta_w b_\ell + \eta_K]$. Any such $y$ satisfies $y \le K^2 + 32 M \le 2 K^2$ (since $32 M < K < K^2$), and each such $y$ restricts $E$ to a set of measure at most $4 r \eta_K$. Counting $[0, K)$ with measure $K$ and using $\#(Y \cap [0, 2 K^2]) \le K^2/\pi$ gives (62).

(3) By Lemma 2.1(3)–(4), $\bar N_w(K^2) \ge K^2/32$ and $\max(N_w(K^2), N_w^{\mathrm{reg}}(K^2), N_{w,K}^C) \le K^2/(2\pi)$, so all three densities lie in $[0, 16/\pi] \subset [0, 6]$. Since $u \mapsto 1 - F(u)$ is non-increasing and takes values in $[0, 1]$, each $\tilde E_{\bullet, w, K}$ is convex, non-increasing, and $6$-Lipschitz.

For any locally finite multiset $Z \subset \mathbb{R}$ and $T > 0$, let $Z_T := Z \cap [0, T]$ have size $m$, sorted as $0 \le z_1 \le \cdots \le z_m \le T$. Since $g_{Z, s}(x) = g_{Z_T, s}(x)$ for all $x \in [0, T - s]$, we have $|\int_0^T g_{Z, s} - \int_0^T g_{Z_T, s}| \le s$. If $m = 0$, $\int_0^T g_{Z_T, s} = T$. If $m \ge 1$, then

$$
\int_0^T g_{Z_T, s}(x)\, dx
= (z_1 - s)_+ + \sum_{k=1}^{m-1} (z_{k+1} - z_k - s)_+ + (T - z_m)
= T - \min(z_1, s) - (m - 1) \int_0^s \bigl(1 - F(Z_T; u)\bigr)\, du,
$$

using $(d - s)_+ = d - \min(d, s) = d - \int_0^s \mathbf{1}_{d > u}\, du$ and $z_1 + \sum_{k=1}^{m-1} (z_{k+1} - z_k) + (T - z_m) = T$. Thus in both cases,

$$
\left| \frac{1}{T} \int_0^T g_{Z, s}(x)\, dx - \left(1 - \frac{\max(m - 1, 0)}{T} \int_0^s \bigl(1 - F(Z_T; u)\bigr)\, du\right) \right| \le \frac{2 s}{T}.
$$

Take $T := \bar N_w(K^2)$. For $Y \in \{(\lambda_j(w))_{j \ge 1}, R_w, C_w\}$, since every element of $Y$ is strictly positive, $K^2 \ge 225 > 100$, and $\bar N_w \le \bar N_w(100) < T$ on $[0, 100]$, we have $Z_T := \bar N_w(Y) \cap [0, T] = \bar N_w(Y \cap [E_0(w), K^2])$, which is obtained from $\tilde Y_K := \bar N_w(Y \cap [0, K^2])$ by removing $q := \#(Y \cap [0, E_0(w))) \le \lfloor 64/(2\pi) \rfloor = 10$ elements. For $Y \in \{R_w, C_w\}$, Lemma 2.2(1) gives $0 \le g_\le(\tilde Y_K; u) - g_\le(Z_T; u) \le 2q \le 20$ and $0 \le \max(\#\tilde Y_K - 1, 0) - \max(m - 1, 0) \le q \le 10$, so $|\max(\#\tilde Y_K - 1, 0)(1 - F(\tilde Y_K; u)) - \max(m - 1, 0)(1 - F(Z_T; u))| \le 20$. For $Y = (\lambda_j(w))_{j \ge 1}$, since $\bar N_w$ is strictly increasing on $[E_0(w), K^2]$, $Z_T$ is the contiguous sorted tail $(\tilde e_j(w))_{q+1 \le j \le N_w(K^2)}$, so $0 \le (N_w(K^2) - 1)(1 - F_{w,K}(u)) - \max(m - 1, 0)(1 - F(Z_T; u)) \le q \le 10$. Integrating over $u \in [0, s]$ adds at most $20 s / T$, giving $22 s / T \le 704 s / K^2$ and proving (63).

(4) Each $\lambda_j(w)$ is continuous, each $\{w : j \in \mathcal{C}_w\}$ is Borel (Lemma 3.1(4)), and each $\{w : i \in \mathcal{I}_w\} = (0, 2m/j_{2m,n}) \cap (0, 1)$ is Borel. For fixed $K$, only indices with $j \le \lfloor K^2/(2\pi) \rfloor$ or $E_i \le K^2$ enter the spacing distributions; partitioning over the finitely many active subsets of indices (each a Borel event in $w$), the sorted order statistics are continuous functions of $w$, so $F_{w,K}(s)$, $F_{R,w,K}(s)$, and $F_{C,w,K}(s)$ are Borel in $w$. Likewise, the void indicators $g_{\tilde X_w, s}(x)$, $g_{\tilde R_w, s}(x)$, $g_{\tilde C_w, s}(x)$, $g_{R_w, \beta_w s}(E)$, and $g_{C_w, \beta_w s}(E)$ are countable products of jointly Borel indicators, so Tonelli's theorem gives Borel measurability of $E_{\bullet, w, K}(s)$ and $\mathcal{D}_{\bullet, w, K}(s; \Theta)$. Finally, for fixed $w$ and $K$, $s \mapsto F_{\bullet, w, K}(s)$ is right-continuous and $s \mapsto E_{\bullet, w, K}(s)$ is continuous (by dominated convergence, as $g_{Z, s'}(x) \to g_{Z, s}(x)$ for all $x \notin Z - s$), and $F_{\mathrm{BR}}$ is continuous (Lemma 6.4), so $\sup_{s \in [0, S]}$ and $\sup_{s \ge 0}$ coincide with the suprema over rational $s$ (together with $S$). For fixed $w$ and $s$, $K \mapsto F_{\bullet, w, K}(s)$ is right-continuous, and for any locally finite multiset $Y \subset [0, \infty)$ and $\tau \ge 0$, $K \mapsto \mathcal{D}_K(g_{Y, \tau} - \bar g_{Y, \tau, K}; \Theta)$ is continuous on $[1, \infty)$ (by dominated convergence, since $g_{Y, \tau}$ is continuous outside the countable set $Y \cup (Y - \tau)$), so $\limsup_{K \to \infty}$ and $\liminf_{K \to \infty}$ of their continuous combinations coincide with those over $K \in \mathbb{Q}$. $\square$

---

*Proof of Theorem 3.*
*(a)* For $K \ge 15$, $w \in (0, 1)$, and Borel $f : [0, \infty) \to \mathbb{C}$ with $\|f\|_\infty \le 1$, denote the parenthesized expression in (21) by $\Delta_K(w; f)$; it is Borel in $w$ and satisfies $|\Delta_K(w; f)| \le 2$. Given $\varphi \in L^1((0, 1))$ and $\varepsilon > 0$, choose $0 < a < b < 1$ with $\int_{(0, 1) \setminus [a, b]} |\varphi(w)|\, dw < \varepsilon$. On $[a, b]$, replacing $N_w(K^2)^{-1}$ by $4\pi/(A(w) K^2) = 4\pi \mu_c(w) / (A_c(w) K^2)$ alters the sum by at most $|1 - 4\pi N_w(K^2)/(A(w) K^2)|$, which tends to $0$ uniformly on $[a, b]$ by Lemma 2.1(5). Next, for $w \in [a, b] \cap I_{\mathrm{diff}}$, replacing $A_c(w)^{-1} \mathbf{1}_{j \in \mathcal{C}_w}$ by $-\lambda_j'(w)/\lambda_j(w)$ alters the sum by at most

$$
r_K(w) := \frac{4\pi \mu_c(w)}{K^2} \sum_{\lambda_j(w) \le K^2} \left| -\frac{\lambda_j'(w)}{\lambda_j(w)} - \frac{1}{A_c(w)}\, \mathbf{1}_{j \in \mathcal{C}_w} \right|.
$$

By (48) on $[a, b]$ (with constant $C_{[a,b]}$) and Lemma 2.1(4), $0 \le r_K(w) \le 2(C_{[a,b]} + A_c(a)^{-1})$, and $r_K(w) \to 0$ for every $w \in \mathcal{W} \cap [a, b]$ by (17); hence $\int_a^b |\varphi(w)| r_K(w)\, dw \to 0$ by dominated convergence, independently of $f$. Put $\psi(w) := \varphi(w)\mu_c(w) \in L^1([a, b])$ and

$$
G_K(w; f) := \frac{4\pi}{K^2} \sum_{\lambda_j(w) \le K^2} f(\lambda_j(w)) \left(-\frac{\lambda_j'(w)}{\lambda_j(w)}\right) - \frac{1}{K^2} \int_0^{K^2} f(E)\, dE.
$$

Then $|G_K(w; f)| \le 2 C_{[a,b]} + 1$ on $[a, b] \cap I_{\mathrm{diff}}$. Choose a step function $\psi_0 = \sum_{q=1}^Q c_q \mathbf{1}_{[u_q, v_q]}$ ($a \le u_q < v_q \le b$) with $\int_a^b |\psi - \psi_0|\, dw < \varepsilon / (2 C_{[a,b]} + 1)$. For each $q$, (51) gives

$$
\left| \int_{u_q}^{v_q} G_K(w; f)\, dw \right|
\le \frac{1}{K^2} \int_0^{K^2} \left| 4\pi\, \frac{N_{v_q}(E) - N_{u_q}(E)}{E} - (v_q - u_q) \right| dE \xrightarrow[K \to \infty]{} 0,
$$

because the integrand is bounded by $3$ (Lemma 2.1(4)) and tends to $0$ as $E \to \infty$ (Lemma 2.1(5), since $A(v_q) - A(u_q) = v_q - u_q$). Thus $\limsup_{K \to \infty} \sup_{\|f\|_\infty \le 1} |\int_0^1 \varphi(w)\Delta_K(w; f)\, dw| \le 3\varepsilon$. Letting $\varepsilon \downarrow 0$ proves (21).

*(b)* Put $M := \max_{1 \le \ell \le r} \max(|a_\ell|, |b_\ell|)$ and $H_w(x) := \prod_{\ell=1}^r \mathbf{1}_{\#(\tilde R_w \cap (x + J_\ell)) = m_\ell} \in \{0, 1\}$. Since the parenthesized integrand in (22) is bounded in modulus by $2$, fix $\varepsilon > 0$, choose $0 < a_0 < b_0 < 1$ with $\int_{(0,1)\setminus [a_0, b_0]} |\varphi|\, dw < \varepsilon$, and partition $[a_0, b_0]$ into finitely many subintervals $I = [w_1, w_2]$ of length $\le \eta$ (for any $\eta \in (0, 1)$). On a given $I = [w_1, w_2]$, define the $w$-independent Borel function $f_I(E) := \prod_{\ell=1}^r \mathbf{1}_{\#(R_{w_1} \cap [E + \beta_{w_1} a_\ell, E + \beta_{w_1} b_\ell]) = m_\ell}$.

For $K \ge 400 + 100 M$, put $\delta_{I, K} := 21 M \eta + 256 M / \sqrt{K} \le 37 M$. For every $w \in I$, we have $R_{w_2} \subset R_w \subset R_{w_1}$ and $0 \le \beta_{w_1} - \beta_w \le 21 \eta$ (Lemma 2.1(2)). Hence, by Lemma 5.1(1), for every $w \in I$ and every $E \in [0, K^2]$, $|H_w(\bar N_w(E)) - f_I(E)| \le \mathbf{1}_{Z_K}(E)$, where $Z_K \subset \mathbb{R}$ is the $w$-independent Borel set

$$
\begin{aligned}
Z_K &:= [0, K) \cup \bigcup_{\ell=1}^r \bigcup_{\substack{i \in \mathcal{I}_0 \\ E_i \le K^2 + 53 M}}
\Bigl( [E_i - \beta_{w_1} a_\ell - \delta_{I,K},\, E_i - \beta_{w_1} a_\ell + \delta_{I,K}]
\cup [E_i - \beta_{w_1} b_\ell - \delta_{I,K},\, E_i - \beta_{w_1} b_\ell + \delta_{I,K}] \Bigr) \\
&\quad \cup \bigcup_{\substack{i \in \mathcal{I}_{w_1} \setminus \mathcal{I}_{w_2} \\ E_i \le K^2 + 16 M}} [E_i - 16 M,\, E_i + 16 M]
\end{aligned}
$$

(note $\beta_{w_1} M + \delta_{I,K} \le 53 M$). By Lemma 2.1(1), (4) and (11),

$$
\limsup_{K \to \infty} \frac{|Z_K \cap [0, K^2]|}{K^2}
\le \limsup_{K \to \infty} \frac{K + 4 r \delta_{I,K} N_0^{\mathrm{reg}}(K^2 + 53 M) + 32 M\bigl(N_{w_1}^{\mathrm{reg}}(K^2 + 16 M) - N_{w_2}^{\mathrm{reg}}(K^2 + 16 M)\bigr)}{K^2}
\le \frac{(21 r + 8) M}{\pi}\, \eta.
$$

Using (61) to replace $\bar N_w(K^2)^{-1} \int_0^{\bar N_w(K^2)} H_w(x)\, dx$ by $K^{-2} \int_0^{K^2} H_w(\bar N_w(E))\, dE$ up to $21/K$, and applying (21) both to $\varphi \mathbf{1}_I$ with $f = f_I$ and to $|\varphi| \mathbf{1}_I$ with $f = \mathbf{1}_{Z_K \cap [0, K^2]}$ (using the uniformity of (21) in $f$), we get

$$
\limsup_{K \to \infty} \left| \int_I \varphi(w) \left( \frac{1}{N_w(K^2)} \sum_{\substack{j \in \mathcal{C}_w \\ \lambda_j(w) \le K^2}} H_w(\tilde e_j(w)) - \frac{\mu_c(w)}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} H_w(x)\, dx \right) dw \right|
\le \frac{2(21 r + 8) M}{\pi}\, \eta \int_I |\varphi(w)|\, dw.
$$

Summing over the partition of $[a_0, b_0]$, adding $2\varepsilon$ from $(0, 1) \setminus [a_0, b_0]$, and sending $\eta \downarrow 0$ and then $\varepsilon \downarrow 0$ proves (22).

Note that for any compact interval $J = [c, d]$ of length $L = d - c \ge 0$, subtracting (22) (with $r = 1$, $J_1 = J$, $m_1 = 0$) from (21) (with $f \equiv 1$) and observing that $\mathbf{1}_{\#(\tilde R_w \cap [x + c, x + d]) = 0} = g_{\tilde R_w, L}(x + c)$ for all $x$ outside the countable set $(\tilde R_w - c) \cup (\tilde R_w - d)$, while $|\bar N_w(K^2)^{-1} \int_0^{\bar N_w(K^2)} (g_{\tilde R_w, L}(x + c) - g_{\tilde R_w, L}(x))\, dx| \le 2|c|/\bar N_w(K^2) \le 64|c|/K^2$, yields

$$
\lim_{K \to \infty} \int_0^1 \varphi(w) \left(
\frac{\#\{j \in \mathcal{C}_w : \lambda_j(w) \le K^2,\ \tilde R_w \cap [\tilde e_j(w) + c, \tilde e_j(w) + d] \ne \emptyset\}}{N_w(K^2)}
- \mu_c(w)\bigl(1 - E_{R,w,K}(d - c)\bigr)
\right) dw = 0.
\tag{64}
$$

Taking $[c, d] = [-s, s]$ (since $\tilde R_w$ is locally finite, $\mathrm{dist}(\tilde e_j(w), \tilde R_w) \le s$ iff $\tilde R_w \cap [\tilde e_j(w) - s, \tilde e_j(w) + s] \ne \emptyset$) gives (23).

*(c)* Set $M := \max(|a|, |b|) > 0$ and, for $w \in I_{\mathrm{diff}}$, put $Q_{w,K} := \frac{4\pi}{K^2} \sum_{\lambda_j(w) \le K^2} (-\lambda_j'(w)/\lambda_j(w)) \#(\tilde R_w \cap [\tilde e_j(w) + a, \tilde e_j(w) + b]) \ge 0$. We first show that $\lim_{K \to \infty} \int_u^v Q_{w,K}\, dw = (b - a) \int_u^v \mu_r(w)\, dw$ for every $0 < u < v < 1$. Partition $[u, v]$ into subintervals $I = [w_1, w_2]$ of length $\le \eta$, where $0 < \eta < \min(1, \pi(b - a)/(42 M))$ (so $21 M \eta < \frac{1}{4}\beta_{w_1}(b - a)$ since $\beta_{w_1} > 2\pi$). For $K$ large enough that $K^{1/2} \ge 400 + 100 M$ and $\eta_K := 256 M / K^{1/4} < \frac{1}{4}\beta_{w_1}(b - a)$, put $\delta_{I,K} := 21 M \eta + \eta_K < \frac{1}{2}\beta_{w_1}(b - a)$ (note also $\delta_{I,K} \le 37 M$).

If $\lambda_j(w) < K^{1/2}$ and $\bar N_w(E_i) \le \tilde e_j(w) + b$, then by Lemma 2.1(3), $\bar N_w(E_i) \le \bar N_w(K^{1/2}) + M$, forcing $E_i \le K^{1/2} + 32 M$. By (48) on $[u, v]$ and Lemma 2.1(4), the terms with $\lambda_j(w) < K^{1/2}$ contribute to $Q_{w,K}$ at most $\frac{4\pi}{K^2} C_{[u,v]} N_w(K^{1/2}) N_0^{\mathrm{reg}}(K^{1/2} + 32 M) = O_{u, v, M}(K^{-1})$. For $E \in [K^{1/2}, K^2]$ and $w \in I$, Lemma 5.1(1), $R_{w_2} \subset R_w \subset R_{w_1}$, and $0 \le \beta_{w_1} - \beta_w \le 21\eta$ give $f_-(E) \le \#(\tilde R_w \cap [\bar N_w(E) + a, \bar N_w(E) + b]) \le f_+(E)$, where

$$
f_-(E) := \#\bigl(R_{w_2} \cap [E + \beta_{w_1} a + \delta_{I,K},\, E + \beta_{w_1} b - \delta_{I,K}]\bigr), \qquad
f_+(E) := \#\bigl(R_{w_1} \cap [E + \beta_{w_1} a - \delta_{I,K},\, E + \beta_{w_1} b + \delta_{I,K}]\bigr).
$$

Applying (51) to $\mathbf{1}_{[K^{1/2}, K^2]} f_\pm$ yields

$$
\int_{w_1}^{w_2} \frac{4\pi}{K^2} \sum_{K^{1/2} \le \lambda_j(w) \le K^2} \left(-\frac{\lambda_j'(w)}{\lambda_j(w)}\right) f_\pm(\lambda_j(w))\, dw
= \frac{1}{K^2} \int_{K^{1/2}}^{K^2} f_\pm(E) \cdot 4\pi\, \frac{N_{w_2}(E) - N_{w_1}(E)}{E}\, dE.
$$

By Lemma 2.1(5), $\sup_{E \ge K^{1/2}} |4\pi (N_{w_2}(E) - N_{w_1}(E))/E - (w_2 - w_1)| \to 0$ as $K \to \infty$. By Tonelli's theorem, $\int_{K^{1/2}}^{K^2} f_+(E)\, dE \le (\beta_{w_1}(b - a) + 2\delta_{I,K}) N_{w_1}^{\mathrm{reg}}(K^2 + 53 M)$ and $\int_{K^{1/2}}^{K^2} f_-(E)\, dE \ge (\beta_{w_1}(b - a) - 2\delta_{I,K})(N_{w_2}^{\mathrm{reg}}(K^2 - 53 M) - N_{w_2}^{\mathrm{reg}}(K^{1/2} + 53 M))$. Dividing by $K^2$ and applying (11) gives

$$
\begin{aligned}
(w_2 - w_1)\bigl(\beta_{w_1}(b - a) - 42 M \eta\bigr)\frac{A_r(w_2)}{4\pi}
&\le \liminf_{K \to \infty} \int_{w_1}^{w_2} Q_{w,K}\, dw \\
&\le \limsup_{K \to \infty} \int_{w_1}^{w_2} Q_{w,K}\, dw
\le (w_2 - w_1)\bigl(\beta_{w_1}(b - a) + 42 M \eta\bigr)\frac{A_r(w_1)}{4\pi}.
\end{aligned}
$$

Since $\beta_w A_r(w)/(4\pi) = \mu_r(w)$, summing over the partition of $[u, v]$ and letting $\eta \downarrow 0$ yields $\lim_{K \to \infty} \int_u^v Q_{w,K}\, dw = (b - a) \int_u^v \mu_r(w)\, dw$.

Now let $\varphi$ be nonnegative and either $\mathbf{1}_{[w_1, w_2]}$ (put $[u_0, v_0] := [w_1, w_2]$) or in $C_c((0, 1))$ (choose $[u_0, v_0] \subset (0, 1)$ containing $\mathrm{supp}\, \varphi$). The integrand in (24) equals $\varphi(w)\mu_c(w) \frac{A(w) K^2}{4\pi N_w(K^2)} Q_{w,K}$, and $A(w) K^2 / (4\pi N_w(K^2)) \to 1$ uniformly on $[u_0, v_0]$ by Lemma 2.1(5). Since $\varphi \mu_c$ is continuous on $[u_0, v_0]$, for any $\delta > 0$ we can sandwich $\psi_- \le \varphi \mu_c \le \psi_+$ on $[u_0, v_0]$ by nonnegative step functions with $\psi_+ - \psi_- \le \delta$. Applying the interval limit to $\psi_\pm$ and sending $\delta \downarrow 0$ proves (24) for nonnegative $\varphi$; decomposing a general complex-valued $\varphi \in C_c((0, 1))$ into the positive and negative parts of its real and imaginary parts gives (24) in full.

For $\varphi \ge 0$ and $\varepsilon \in (0, 1)$, the upper bound on $P_{w,K,\varepsilon}(a, b)$ follows directly from (24) and $\mathbf{1}_{j \in \mathcal{C}_{w,\varepsilon}} \le (1 - \varepsilon)^{-1}(-A_c(w)\lambda_j'(w)/\lambda_j(w))$ on $I_{\mathrm{diff}}$. For the lower bound, fix $q \in \mathbb{Z}_{\ge 1}$, put $\delta := (b - a)/q$, fix $\delta' \in (0, \delta/2)$, and consider the pairwise disjoint subintervals $J_\ell := [a + (\ell - 1)\delta, a + \ell\delta - \delta'] \subset [a, b]$ ($1 \le \ell \le q$). Then $\#(\tilde R_w \cap [\tilde e_j + a, \tilde e_j + b]) \ge \sum_{\ell=1}^q \mathbf{1}_{\tilde R_w \cap (\tilde e_j + J_\ell) \ne \emptyset}$. Replacing $\mathcal{C}_{w,\varepsilon}$ by $\mathcal{C}_w$ in this sum changes it by at most $q\, \#((\mathcal{C}_w \triangle \mathcal{C}_{w,\varepsilon}) \cap [1, N_w(K^2)]) / N_w(K^2)$, which is $\le q$ and vanishes as $K \to \infty$ for every $w \in \mathcal{W}$ by Theorem 2(b), hence vanishes in $\varphi$-integral by dominated convergence. Applying (64) to each $J_\ell$, Fatou's lemma (along any sequence $K_n \to \infty$), and (63) (which gives $\liminf_{K \to \infty} (1 - E_{R,w,K}(\delta - \delta')) \ge \mu_r(w)(\delta - \delta')(1 - \limsup_{K \to \infty} F_{R,w,K}(\delta))$ since $\rho_{R,w,K} \to \mu_r(w)$) yields

$$
\liminf_{K \to \infty} \int_0^1 \varphi(w)\, P_{w,K,\varepsilon}(a, b)\, dw
\ge q(\delta - \delta') \int_0^1 \varphi(w)\, \mu_r(w)\mu_c(w) \Bigl(1 - \limsup_{K \to \infty} F_{R,w,K}(\delta)\Bigr) dw.
$$

Letting $\delta' \downarrow 0$ (so $q(\delta - \delta') \to b - a$) and then $q \to \infty$ by dominated convergence yields the stated lower bound. $\square$

---

*Proof of Theorem 4.*
*(a)* Fix $s > 0$, $\varepsilon \in (0, s)$, and nonnegative $\varphi \in L^1((0, 1))$. We first record the common decomposition for any $w \in \mathcal{W}$ and any $w \le w_2 < \rho < 1$. Put $J_1(w) := \max(J_0(w), 5)$ (with $J_0(w)$ from Lemma 4.5(1)) and $M_{**} := M_{**}(w_2, \rho)$ (Lemma 2.6). For any $\delta \in (0, s)$ and all $K \ge \max(17, M_{**}^2, \lambda_{J_1(w)}(w) + 2, 2/\varepsilon, 1/\delta, 400 + 100 s)$ large enough that $\mathcal{S}_{\rho, K} = \{i \in \mathcal{I}_\rho : K \le E_i \le K^2 - 1\}$ is nonempty, let $\iota : \mathcal{S}_{\rho, K} \to \{j \ge 1 : \lambda_j(w) \in W^{(0)} \cap [K - 1, K^2]\}$ be the injection from Lemma 2.6. Every $i \in \mathcal{S}_{\rho, K}$ satisfies $\lambda_{\iota(i)}(w) \ge K - 1 > \max(16, \lambda_{J_1(w)}(w))$, so $\iota(i) > J_1(w) \ge 5$, and Lemma 4.5(1) gives $-\lambda_{\iota(i)}'(w)/\lambda_{\iota(i)}(w) < 1/5 < 1/4 < (2 A_c(w))^{-1}$; hence $\iota(i) \notin \mathcal{C}_w$. By (45) and $0 < \bar N_w' < 1/2$ on $[16, \infty)$, $|\tilde e_{\iota(i)}(w) - \bar N_w(E_i)| \le K^{-1} \le \min(\varepsilon/2, \delta)$.

Partition $\mathcal{J}_K := \{j \ge 1 : 16 \le \lambda_j(w) \le K^2\}$ into the disjoint sets $\mathcal{M}_K := \iota(\mathcal{S}_{\rho, K})$, $\mathcal{C}_K' := \mathcal{C}_w \cap \mathcal{J}_K$, and $\mathcal{E}_K := \mathcal{J}_K \setminus (\mathcal{M}_K \cup \mathcal{C}_K')$, with unfolded multisets $\hat R_K := (\tilde e_{\iota(i)}(w))_{i \in \mathcal{S}_{\rho, K}}$, $\tilde C_K' := (\tilde e_j(w))_{j \in \mathcal{C}_K'}$, and $\tilde E_K := (\tilde e_j(w))_{j \in \mathcal{E}_K}$. Also put $\tilde R_K' := (\bar N_w(E_i))_{i \in \mathcal{S}_{\rho, K}}$ and $\tilde R_{w,K} := (\bar N_w(E_i))_{i \in \mathcal{I}_w,\, E_i \le K^2}$. Since $\mathcal{J}_K$ is a contiguous tail of $\{1, \dots, N_w(K^2)\}$ omitting at most $N_w(16) \le \lfloor 16/(2\pi) \rfloor = 2$ indices and $\bar N_w$ is strictly increasing on $[16, \infty)$,

$$
g_\le(\hat R_K \sqcup \tilde C_K' \sqcup \tilde E_K; s)
\le (N_w(K^2) - 1) F_{w,K}(s)
\le g_\le(\hat R_K \sqcup \tilde C_K' \sqcup \tilde E_K; s) + 2.
$$

*Proof of (25).* Fix $0 < a_0 < b_0 < 1$, $\eta \in (0, (1 - b_0)/2)$, and $\delta \in (0, s)$. Partition $[a_0, b_0]$ into finitely many subintervals $I = [w_1, w_2]$ of length $\le \eta$, and on each $I$ put $\rho := w_2 + \eta < 1$, $\tau_- := \beta_{w_2}(s - \delta) \in (0, 16 s)$, and $S_- := R_\rho + [-\tau_-, \tau_-]$. For $w \in \mathcal{W} \cap I$ and $K$ large as above, if $j \in \mathcal{C}_w$ has $\lambda_j(w) \in S_- \cap [K + 16 s, K^2 - 16 s - 1]$, then some $i \in \mathcal{I}_\rho$ satisfies $|E_i - \lambda_j(w)| \le \tau_- < 16 s$, so $i \in \mathcal{S}_{\rho, K}$, and since $0 < \bar N_w' < \beta_w^{-1} \le \beta_{w_2}^{-1}$ on $[16, \infty)$, $|\tilde e_j(w) - \tilde e_{\iota(i)}(w)| \le \beta_w^{-1} \tau_- + K^{-1} \le (s - \delta) + \delta = s$. By Lemma 2.2(1), (2), and (4),

$$
\begin{aligned}
(N_w(K^2) - 1) F_{w,K}(s)
&\ge g_\le(\tilde R_{w,K}; s - \varepsilon) - 2\bigl(N_w^{\mathrm{reg}}(K^2) - \#\mathcal{S}_{\rho, K}\bigr) \\
&\quad + \#\{j \in \mathcal{C}_w : \lambda_j(w) \le K^2,\ \lambda_j(w) \in S_-\}
- N_w(K + 16 s) - \bigl(N_w(K^2) - N_w(K^2 - 16 s - 1)\bigr).
\end{aligned}
$$

Hence the Borel function $D_K(w) := F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s - \varepsilon) - N_w(K^2)^{-1} \sum_{j \in \mathcal{C}_w,\, \lambda_j(w) \le K^2} \mathbf{1}_{S_-}(\lambda_j(w)) \in [-2, 1]$ satisfies $\liminf_{K \to \infty} D_K(w) \ge -2(A_r(w) - A_r(\rho))/A(w) \ge -4\eta / A(a_0)$ for every $w \in \mathcal{W} \cap I$ (by (11) and Lemma 2.1(1), (5)). Applying Fatou's lemma to $\varphi \mathbf{1}_I (D_K + 2)$ and combining with (21) for $\varphi \mathbf{1}_I$ and $f = \mathbf{1}_{S_-}$ gives

$$
\liminf_{K \to \infty} \int_I \varphi(w) \left[ F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s - \varepsilon) - \frac{\mu_c(w)}{K^2} \int_0^{K^2} \mathbf{1}_{S_-}(E)\, dE \right] dw
\ge -\frac{4\eta}{A(a_0)} \int_I \varphi(w)\, dw.
$$

Now $K^{-2} \int_0^{K^2} \mathbf{1}_{S_-}(E)\, dE = 1 - \bar g_{R_\rho, 2\tau_-, K} + O(s/K^2)$ (shifting by $\tau_-$). For every $w \in I$, since $0 \le 2\beta_w s - 2\tau_- \le 42 s \eta + 32 \delta$ and $R_\rho \subset R_w$, Lemma 2.2(5), Lemma 2.1(1), (4), and (11) give

$$
\begin{aligned}
\bar g_{R_\rho, 2\tau_-, K} - \bar g_{R_w, 2\beta_w s, K}
&\le \frac{2\beta_w s - 2\tau_-}{K^2}\, N_0^{\mathrm{reg}}(K^2 + 32 s)
+ \frac{2\beta_w s}{K^2}\bigl(N_{w_1}^{\mathrm{reg}}(K^2 + 32 s) - N_\rho^{\mathrm{reg}}(K^2 + 32 s)\bigr) \\
&\le \frac{42 s \eta + 32 \delta + 64 s \eta}{4\pi} + o(1)
\end{aligned}
$$

uniformly on $I$, while $|E_{R,w,K}(2s) - \bar g_{R_w, 2\beta_w s, K}| = O_s(K^{-1/2})$ uniformly by (61)–(62). Summing over the partition of $[a_0, b_0]$, bounding the integrand on $(0, 1) \setminus [a_0, b_0]$ by $2$, and letting $\delta \downarrow 0$, $\eta \downarrow 0$, and then $a_0 \downarrow 0$, $b_0 \uparrow 1$ proves (25).

*Proof of (26).* Fix $\delta \in (0, s)$. For any $w \in \mathcal{W}$ and $\rho \in (w, 1)$, take $w_2 := (w + \rho)/2$ and $K$ large as above. By Lemma 2.2(1), (3), and (4), $g_\le(\hat R_K; s) \le g_\le(\tilde R_K'; s + \varepsilon) \le g_\le(\tilde R_{w,K}; s + \varepsilon)$ and $g_\le(\tilde C_K'; s) \le \max(N_{w,K}^C - 1, 0) F_{C,w,K}(s)$. Moreover, if $\tilde e_j(w) \in \hat R_K + [0, s]$, then $\tilde R_w \cap [\tilde e_j(w) - s - \delta, \tilde e_j(w) + \delta] \ne \emptyset$; if $\tilde e_j(w) \in \hat R_K + [-s, 0]$, then $\tilde R_w \cap [\tilde e_j(w) - \delta, \tilde e_j(w) + s + \delta] \ne \emptyset$. Thus

$$
\begin{aligned}
(N_w(K^2) - 1) F_{w,K}(s)
&\le 2 + 2\#\mathcal{E}_K + g_\le(\tilde R_{w,K}; s + \varepsilon) + \max(N_{w,K}^C - 1, 0) F_{C,w,K}(s) \\
&\quad + \sum_{\substack{j \in \mathcal{C}_w \\ \lambda_j(w) \le K^2}}
\Bigl( \mathbf{1}_{\tilde R_w \cap [\tilde e_j(w) - s - \delta,\, \tilde e_j(w) + \delta] \ne \emptyset}
+ \mathbf{1}_{\tilde R_w \cap [\tilde e_j(w) - \delta,\, \tilde e_j(w) + s + \delta] \ne \emptyset} \Bigr).
\end{aligned}
$$

Since $\#\mathcal{C}_K' / N_w(K^2) \to \mu_c(w)$ (Theorem 2(a)–(b)) and $\#\mathcal{S}_{\rho, K} / N_w(K^2) \to A_r(\rho)/A(w)$, we have $\#\mathcal{E}_K / N_w(K^2) \to (A_r(w) - A_r(\rho))/A(w)$. Dividing by $N_w(K^2) - 1$, taking $\limsup_{K \to \infty}$, and then letting $\rho \downarrow w$ shows that for every $w \in \mathcal{W}$, the Borel function

$$
U_K(w) := F_{w,K}(s) - \mu_r(w) F_{R,w,K}(s + \varepsilon) - \mu_c(w) F_{C,w,K}(s)
- \frac{1}{N_w(K^2)} \sum_{\substack{j \in \mathcal{C}_w \\ \lambda_j(w) \le K^2}}
\Bigl( \mathbf{1}_{\tilde R_w \cap [\tilde e_j(w) - s - \delta,\, \tilde e_j(w) + \delta] \ne \emptyset}
+ \mathbf{1}_{\tilde R_w \cap [\tilde e_j(w) - \delta,\, \tilde e_j(w) + s + \delta] \ne \emptyset} \Bigr)
$$

(which lies in $[-4, 1]$) satisfies $\limsup_{K \to \infty} U_K(w) \le 0$. Applying reverse Fatou's lemma to $\varphi U_K$ and then (64) to $[-s - \delta, \delta]$ and $[-\delta, s + \delta]$ yields (26) with $E_{R,w,K}(s + 2\delta)$ in place of $E_{R,w,K}(s)$. By Lemma 5.1(3), $|E_{R,w,K}(s + 2\delta) - E_{R,w,K}(s)| \le 12\delta + 704(2s + 2\delta)/K^2$ uniformly in $w \in (0, 1)$; letting $\delta \downarrow 0$ proves (26).

*(b)* For $s = 0$, (27) and (28) are trivial. Fix $s > 0$ and $\varepsilon \in (0, s)$. By Lemma 5.1(3),

$$
1 - E_{R,w,K}(2s) \ge \mu_r(w) \int_0^{2s} \bigl(1 - F_{R,w,K}(u)\bigr)\, du - 2 s |\rho_{R,w,K} - \mu_r(w)| - \frac{1408 s}{K^2}.
$$

Since $\rho_{R,w,K} \in [0, 6]$ and $\rho_{R,w,K} \to \mu_r(w)$ for every $w \in (0, 1)$ by (11), $\int_0^1 \varphi(w) |\rho_{R,w,K} - \mu_r(w)|\, dw \to 0$ by dominated convergence. Since $F_{R,w,K}$ is non-decreasing and takes values in $[0, 1]$, we have $\int_0^{2s} (1 - F_{R,w,K}(u))\, du \ge (s - \varepsilon)(1 - F_{R,w,K}(s - \varepsilon))$, and hence

$$
\mu_r(w) F_{R,w,K}(s - \varepsilon) + \mu_c(w)\mu_r(w)(s - \varepsilon)\bigl(1 - F_{R,w,K}(s - \varepsilon)\bigr)
\ge \min\bigl(\mu_r(w)\mu_c(w)(s - \varepsilon),\, \mu_r(w)\bigr).
$$

Inserting this into (25) and letting $\varepsilon \downarrow 0$ by monotone convergence gives (27). Similarly, splitting $[0, 2s - \varepsilon] = [0, s - \varepsilon] \cup [s - \varepsilon, 2s - \varepsilon]$ gives $\int_0^{2s} (1 - F_{R,w,K}(u))\, du \ge (s - \varepsilon)(1 - F_{R,w,K}(s - \varepsilon)) + s(1 - F_{R,w,K}(2s - \varepsilon))$. Whenever $\mu_c(w) s \le 1$, we have $1 - \mu_c(w)(s - \varepsilon) \ge 0$, so

$$
\mu_r(w) F_{R,w,K}(s - \varepsilon) + \mu_c(w)\mu_r(w) \int_0^{2s} \bigl(1 - F_{R,w,K}(u)\bigr)\, du
\ge \mu_r(w)\mu_c(w)(2s - \varepsilon) - \mu_c(w) s\, \mu_r(w) F_{R,w,K}(2s - \varepsilon).
$$

By (14) (at $2s$) and Fatou's lemma (since $F_{w,K}(2s) - \mu_r(w) F_{R,w,K}(2s - \varepsilon) \ge -1$), $\liminf_{K \to \infty} \int_0^1 \varphi(w) \mu_c(w) s (F_{w,K}(2s) - \mu_r(w) F_{R,w,K}(2s - \varepsilon))\, dw \ge 0$. Adding this to (25) and letting $\varepsilon \downarrow 0$ proves (28). Finally, since $F_{w,K}(s) + \mu_c(w) s F_{w,K}(2s) \le s(1 + 2\mu_c(w) s)\max(F_{w,K}(s)/s, F_{w,K}(2s)/(2s))$, applying (28) to $\varphi(w)/(s(1 + 2\mu_c(w) s)) \in L^1((0, 1))$ yields (29).

*(c)* We construct $\mathcal{W}_*$ by removing countably many Borel null sets from $\mathcal{W}$ (using Lemma 5.1(4) for Borel measurability).

First, consider the countable collection $\mathcal{T}$ of rational tuples $p = (\alpha, \beta, \rho, s', \varepsilon', \tau_1, \tau_2) \in \mathbb{Q}^7$ satisfying $0 < \alpha < \beta < \rho < 1$, $0 < \varepsilon' < s'$, $0 < \tau_1 \le \beta_\beta(s' - \varepsilon')$, and $0 < \tau_2 \le 2\beta_\beta s'$. For each $p \in \mathcal{T}$, define the $w$-independent function

$$
H_p(K) := \frac{A_r(\rho)}{A(\beta)}\, F_{\rho, K}^{\mathrm{raw}}(\tau_1) + \mu_c(\alpha)\bigl(1 - \bar g_{R_\rho, \tau_2, K}\bigr), \qquad L_p := \limsup_{K \to \infty} H_p(K),
$$

and choose a deterministic sequence $K_m \to \infty$ ($K_m \ge 15$) with $\lim_{m \to \infty} H_p(K_m) = L_p$. For every $w \in (\alpha, \beta)$, since $0 < \bar N_w' < \beta_w^{-1} < \beta_\beta^{-1}$ on $[16, \infty)$ (with every $E_i > 19$), $R_\rho \subset R_w$, and $\tau_2 < 2\beta_w s'$, Lemma 2.2(1) gives $g_\le(\tilde R_{w,K}; s' - \varepsilon') \ge g_\le((E_i)_{i \in \mathcal{I}_\rho,\, E_i \le K^2}; \tau_1)$, and $1 - \bar g_{R_w, 2\beta_w s', K} \ge 1 - \bar g_{R_\rho, \tau_2, K}$. By (11) and (61)–(62), $\liminf_{m \to \infty} [\mu_r(w) F_{R, w, K_m}(s' - \varepsilon') + \mu_c(w)(1 - E_{R, w, K_m}(2s'))] \ge L_p$ for every $w \in (\alpha, \beta)$. Let $B_p := \{w \in (\alpha, \beta) : \limsup_{m \to \infty} F_{w, K_m}(s') < L_p\}$ (Borel). Applying reverse Fatou's lemma, (25) with $\varphi = \mathbf{1}_{B_p}$ along $(K_m)$, and Fatou's lemma gives

$$
\int_{B_p} \limsup_{m \to \infty} F_{w, K_m}(s')\, dw
\ge \limsup_{m \to \infty} \int_{B_p} F_{w, K_m}(s')\, dw
\ge \liminf_{m \to \infty} \int_{B_p} \Bigl[ \mu_r(w) F_{R, w, K_m}(s' - \varepsilon') + \mu_c(w)\bigl(1 - E_{R, w, K_m}(2s')\bigr) \Bigr] dw
\ge L_p |B_p|,
$$

forcing $|B_p| = 0$.

Second, for each pair of rationals $0 < \delta < q$, set $B_{q, \delta}^{(1)} := \{w \in (0, 1) : \liminf_{m \to \infty} [F_{w, m}(q) - \mu_r(w) F_{R, w, m}(q + \delta) - \mu_c(w) F_{C, w, m}(q)] > 2\mu_r(w)\mu_c(w) q\}$. Since $1 - E_{R, w, m}(q) \le \rho_{R, w, m} q + 704 q / m^2$ by (63) and $\rho_{R, w, m} \to \mu_r(w)$, Fatou's lemma and (26) with $\varphi = \mathbf{1}_{B_{q, \delta}^{(1)}}$ give $|B_{q, \delta}^{(1)}| = 0$. Third, for each rational $q > 0$, set $B_q^{(2)} := \{w \in (0, 1) : \limsup_{m \to \infty} F_{w, m}(q) < \min(\mu_r(w)\mu_c(w) q, \mu_r(w))\}$ and $B_q^{(3)} := \{w \in (0, 1) : \mu_c(w) q \le 1 \text{ and } \limsup_{m \to \infty} (F_{w, m}(q) + \mu_c(w) q F_{w, m}(2q)) < 2\mu_r(w)\mu_c(w) q\}$. Reverse Fatou's lemma combined with (27) and (28) gives $|B_q^{(2)}| = |B_q^{(3)}| = 0$.

Define $\mathcal{W}_* := \mathcal{W} \setminus \bigl(\bigcup_{p \in \mathcal{T}} B_p \cup \bigcup_{\delta, q \in \mathbb{Q},\, 0 < \delta < q} B_{q, \delta}^{(1)} \cup \bigcup_{q \in \mathbb{Q},\, q > 0} (B_q^{(2)} \cup B_q^{(3)})\bigr)$, a Borel set of measure $1$, and fix $w \in \mathcal{W}_*$.

For (30), let $0 < \varepsilon < s$. Given any rational $s' \in (s - \varepsilon/4, s)$, fix rational $\varepsilon' \in (0, \varepsilon/4)$ (so $s' - \varepsilon' > s - \varepsilon/2$). Choose rationals $0 < \alpha < w < \beta < \rho < 1$ close enough to $w$ that $\beta_\beta(s' - \varepsilon') > \beta_w(s - \varepsilon)$, and choose rationals $\tau_1 \in (\beta_w(s - \varepsilon), \beta_\beta(s' - \varepsilon'))$ and $\tau_2 \in (0, 2\beta_\beta s')$. Then $p = (\alpha, \beta, \rho, s', \varepsilon', \tau_1, \tau_2) \in \mathcal{T}$, so $\limsup_{K \to \infty} F_{w,K}(s) \ge \limsup_{K \to \infty} F_{w,K}(s') \ge L_p$. Choose $E_1 \ge 16$ so that $\bar N_w'(\lambda) \ge (s - \varepsilon)/\tau_1$ for all $\lambda \ge E_1$ (possible since $\bar N_w'(\lambda) \to \beta_w^{-1} > (s - \varepsilon)/\tau_1$). Then any consecutive pair in $R_w \cap [E_1, K^2]$ with unfolded gap $\le s - \varepsilon$ has raw gap $\le \tau_1$, so Lemma 2.2(1) gives

$$
g_\le\bigl((E_i)_{i \in \mathcal{I}_\rho,\, E_i \le K^2};\, \tau_1\bigr)
\ge g_\le(\tilde R_{w,K}; s - \varepsilon) - N_0^{\mathrm{reg}}(E_1) - 2\bigl(N_w^{\mathrm{reg}}(K^2) - N_\rho^{\mathrm{reg}}(K^2)\bigr).
$$

By (11) and Lemma 2.1(1), it follows that $\frac{A_r(\rho)}{A(\beta)} F_{\rho, K}^{\mathrm{raw}}(\tau_1) \ge \mu_r(w) F_{R,w,K}(s - \varepsilon) - \frac{\beta - w + 2(\rho - w)}{A(w)} - o(1)$ as $K \to \infty$. Likewise, as in the proof of (25), $1 - \bar g_{R_\rho, \tau_2, K} \ge 1 - E_{R,w,K}(2s) - \frac{2\beta_w s - \tau_2 + 2\beta_w s (\rho - w)}{4\pi} - o(1)$. Hence

$$
\begin{aligned}
\limsup_{K \to \infty} F_{w,K}(s) \ge L_p
&\ge \limsup_{K \to \infty} \Bigl[ \mu_r(w) F_{R,w,K}(s - \varepsilon) + \mu_c(w)\bigl(1 - E_{R,w,K}(2s)\bigr) \Bigr] \\
&\quad - \frac{\beta - w + 2(\rho - w)}{A(w)} - \bigl(\mu_c(w) - \mu_c(\alpha)\bigr) - \frac{2\beta_w s - \tau_2 + 32 s(\rho - w)}{4\pi}.
\end{aligned}
$$

Sending $\tau_2 \uparrow 2\beta_\beta s'$, then $\alpha \uparrow w$ and $\beta, \rho \downarrow w$, and finally $s' \uparrow s$ yields (30).

For (31), given $0 < \varepsilon < s$, pick rationals $q \in (s, s + \varepsilon/2)$ and $\delta \in (0, \min(q, \varepsilon/2))$. By monotonicity of $F_{w,K}$, $F_{R,w,K}$, and $F_{C,w,K}$ in the spacing variable, the left-hand side of (31) is at most $\liminf_{m \to \infty} [F_{w,m}(q) - \mu_r(w) F_{R,w,m}(q + \delta) - \mu_c(w) F_{C,w,m}(q)] \le 2\mu_r(w)\mu_c(w) q$; letting $q \downarrow s$ proves (31). For item 2, $s = 0$ is trivial, and for $s > 0$ (resp. $s \in (0, 1/\mu_c(w)]$), choosing rationals $q \in (0, s)$ increasing to $s$ and using monotonicity of $F_{w,K}$ gives both inequalities from $w \notin B_q^{(2)} \cup B_q^{(3)}$.

For (32), put $\eta(t) := \limsup_{K \to \infty} F_{R,w,K}(t)$ (non-decreasing in $t > 0$) and $\eta_0 := \lim_{t \downarrow 0} \eta(t) \in [0, 1]$. If $\eta_0 > 0$, then (14) gives $\limsup_{K \to \infty} F_{w,K}(s) \ge \mu_r(w) \eta(s/2) \ge \mu_r(w) \eta_0 > 0$ for all $s > 0$, so the left-hand side of (32) is $+\infty$ and (32) holds. If $\eta_0 = 0$, fix $\theta \in (0, 1)$. For every $s > 0$, (63) gives $\liminf_{K \to \infty} (1 - E_{R,w,K}(2s)) \ge 2\mu_r(w) s (1 - \eta(2s))$, so (30) with $\varepsilon = (1 - \theta) s$ yields

$$
\limsup_{K \to \infty} \frac{F_{w,K}(s)}{s}
\ge 2\mu_r(w)\mu_c(w)\bigl(1 - \eta(2s)\bigr) + \theta \mu_r(w)\, \limsup_{K \to \infty} \frac{F_{R,w,K}(\theta s)}{\theta s}.
$$

Taking $\liminf_{s \downarrow 0}$ (since $\eta(2s) \to 0$) and then letting $\theta \uparrow 1$ gives (32). The final exclusions follow immediately: by Lemma 6.4, $\lim_{s \downarrow 0} F_{\mathrm{BR}}(s; \tilde\mu_c)/s = 1 - \tilde\mu_c^2$, which is strictly less than $2\mu_r(w)\mu_c(w) = 1 - (\mu_r(w)^2 + \mu_c(w)^2)$ iff $\tilde\mu_c > \sqrt{\mu_r(w)^2 + \mu_c(w)^2}$; and $2\mu_r(w)\mu_c(w) > \mu_r(w)^2$ iff $\mu_c(w) > 1/3$ iff $w > w_*$, where the unique root $w_* \in (0, 1)$ exists by Lemma 2.1(1) and satisfies $\mu_c(0.1574715851) < 1/3 < \mu_c(0.1574715852)$ (certified in `verify.py`).

*(d)* Fix $0 < a < b < 1$ and put $\rho := (b + 1)/2 \in (b, 1)$. Let $\kappa, C, M_*$ be the constants of Theorem 1(b) for $(w_2, \rho) = (b, \rho)$, and let $C_{[a,b]} := 4 M_X > 0$ be the constant of Lemma 3.1(4) on $[a, b]$ (with $\eta < \min(a/2, (1 - b)/4, (\rho - b)/6)$), which is independent of $M_0$ and $k$. Set

$$
\kappa_{a,b} := \frac{\kappa}{4} > 0, \qquad
c_{a,b} := \frac{A_r(\rho)}{4} \min\left(1,\, \frac{1}{2\pi C_{[a,b]}}\right) > 0.
$$

Given a subinterval $I = [w_1, w_2] \subset [a, b]$ with $w_1 < w_2$, choose $K_0(I) \ge \max(15, 2 M_*)$ so large that for all $K \ge K_0(I)$: (i) $C e^{-\kappa K / 4} \le 1/4$; (ii) $(N_{w_2}(E - 1) - N_{w_1}(E + 1))/E \ge |I|/(8\pi)$ for all $E \ge K^2/4$ (possible by Lemma 2.1(5), as the limit is $|I|/(4\pi)$); and (iii) $N_\rho^{\mathrm{reg}}(K^2 - 1) - N_\rho^{\mathrm{reg}}(K^2/4) - 1 \ge \frac{A_r(\rho)}{8\pi} K^2 \ge 1$ (possible by (11), as the leading coefficient is $\frac{3 A_r(\rho)}{16\pi}$).

Fix $K \ge K_0(I)$ and $s \in [e^{-\kappa_{a,b} K}, 1]$, and apply Theorem 1(b) with $M_0 := K/2 \ge M_*$. By (13) and (i), $|\lambda_j(w) - \lambda_j^0(w)| \le C e^{-\kappa K / 2} \le \frac{1}{4} e^{-\kappa_{a,b} K} \le s/4 \le 1/4$ for all $j \ge 1$ and $w \in I$. Put $J_K := \{j \ge 1 : 17 \le \lambda_j^0(w) \le K^2 - 1\}$ (a contiguous block). For every $j, j + 1 \in J_K$ with $\lambda_{j+1}^0(w) - \lambda_j^0(w) \le 4 s$, we have $16 < \lambda_j(w) \le \lambda_{j+1}(w) < K^2$ and $\lambda_{j+1}(w) - \lambda_j(w) \le \frac{9}{2} s < 2\pi s$, so $s_j(w) \le \frac{A(w)}{4\pi}(\lambda_{j+1}(w) - \lambda_j(w)) < \frac{1}{2\pi} \cdot 2\pi s = s$ (since $A(w) < 2$).

Write $(\lambda_j^0(w))_{j \in J_K} = R_K \sqcup \Gamma_K(w)$, where $R_K := (E_i)_{i \in \mathcal{I}_{\rho, K/2},\, E_i \le K^2 - 1}$ (every element lies in $[K^2/4, K^2 - 1] \subset [17, K^2 - 1]$) and $\Gamma_K(w) := (\gamma_k(w))_{17 \le \gamma_k(w) \le K^2 - 1}$. By (iii), $M_R := \# R_K \ge 2$ and $M_R - 1 \ge \frac{A_r(\rho)}{8\pi} K^2$. Sort $R_K$ as $r_1 \le \cdots \le r_{M_R}$ and define the pairwise disjoint union

$$
S_K := \bigcup_{\substack{1 \le \ell < M_R \\ r_{\ell+1} - r_\ell > 4 s}} (r_\ell,\, r_\ell + 4 s) \subset [K^2/4,\, K^2 - 1],
$$

so $|S_K| = 4 s (M_R - 1 - g_\le(R_K; 4 s))$ and every $E \in S_K$ satisfies $\mathrm{dist}(E, R_K) \le 4 s$. By Lemma 2.2(2), $(N_w(K^2) - 1) F_{w,K}(s) \ge g_\le(R_K; 4 s) + \#\{k \ge 1 : \gamma_k(w) \le K^2 - 1,\ \gamma_k(w) \in S_K\}$. Since $0 \le -\gamma_k'(w)/\gamma_k(w) \le C_{[a,b]}$ a.e. on $I$, applying (51) to $(\gamma_k)_{k \ge 1}$ with $f = \mathbf{1}_{S_K}$ and $E_0 = K^2 - 1$, and noting that (with $N_{c, w}(E) := \#\{k \ge 1 : \gamma_k(w) \le E\}$ and $N_{H_0(w)}(E) := \#\{j \ge 1 : \lambda_j^0(w) \le E\}$) we have $N_{c, w_2}(E) - N_{c, w_1}(E) = N_{H_0(w_2)}(E) - N_{H_0(w_1)}(E) \ge N_{w_2}(E - 1) - N_{w_1}(E + 1)$ (as $N_{\rho, K/2}^{\mathrm{reg}}(E)$ cancels and $|\lambda_j(w) - \lambda_j^0(w)| \le 1$), we obtain from (ii)

$$
\frac{1}{|I|} \int_I (N_w(K^2) - 1) F_{w,K}(s)\, dw
\ge g_\le(R_K; 4 s) + \frac{|S_K|}{8\pi C_{[a,b]}}
\ge s \min\left(1,\, \frac{1}{2\pi C_{[a,b]}}\right) (M_R - 1),
$$

using $s \le 1$. Since $N_w(K^2) - 1 \le K^2 / (2\pi)$ for all $w \in I$ (Lemma 2.1(4)) and $M_R - 1 \ge \frac{A_r(\rho)}{8\pi} K^2$, multiplying by $2\pi / K^2$ yields (33). $\square$

---

## 6. Proofs of Theorem 5 and Corollary 6

Throughout this section, write $X_w := (\lambda_j(w))_{j \ge 1}$, and for $0 < w_2 < \rho < 1$ and $M_0 \ge M_*(w_2, \rho)$, write $\Gamma_w := (\gamma_k(w))_{k \ge 1}$ and $X_w^0 := (\lambda_j^0(w))_{j \ge 1} = R_{\rho, M_0} \sqcup \Gamma_w$ for the eigenvalue multisets from Theorem 1(b).

**Lemma 6.1 (Window-count comparison of $C_w$ and $\Gamma_w$).**
Fix $0 < w_2 < \rho < 1$, $M_0 \ge M_*(w_2, \rho)$, and a finite union of bounded open intervals $U = \bigcup_{\ell=1}^r (a_\ell, b_\ell) \subset [-M_U, M_U]$ ($r \ge 0$, $M_U \ge 0$). Then for every $w \in \mathcal{W} \cap (0, w_2]$,

$$
\limsup_{K \to \infty} \frac{1}{K^2} \int_0^{K^2} \bigl| g_{C_w, U}(E) - g_{\Gamma_w, U}(E) \bigr|\, dE
\le |U|\, \frac{A_r(w) - A_r(\rho)}{4\pi}.
\tag{65}
$$

*Proof.*
If $r = 0$, both sides vanish. Fix $w \in \mathcal{W} \cap (0, w_2]$, put $J_1(w) := \max(J_0(w), 5)$, and let $M_{**} := M_{**}(w_2, \rho)$ from Lemma 2.6. For $K \ge \max(17, M_0^2, M_{**}^2, \lambda_{J_1(w)}(w) + 2, 2 M_U + 4)$, set $I_K := [K + M_U + 1, K^2 - M_U - 2] \subset [0, K^2]$ (so $|[0, K^2] \setminus I_K| = K + 2 M_U + 3$). Let $\iota : \mathcal{S}_{\rho, K} \to \{j \ge 1 : \lambda_j(w) \in W^{(0)} \cap [K - 1, K^2]\}$ be the injection of Lemma 2.6. As in the proof of Theorem 4(a), $\mathcal{M}_K := \iota(\mathcal{S}_{\rho, K})$ is disjoint from $\mathcal{C}_w$. Set $M_K := (\lambda_{\iota(i)}(w))_{i \in \mathcal{S}_{\rho, K}}$, $R_K' := (E_i)_{i \in \mathcal{S}_{\rho, K}}$, and $E_{\mathrm{rem}} := (\lambda_j(w))_{j \notin \mathcal{C}_w \cup \mathcal{M}_K}$, so $X_w = C_w \sqcup M_K \sqcup E_{\mathrm{rem}}$.

For every $E \in I_K$, we have $E + U \subset [K + 1, K^2 - 2] \subset [K, K^2 - 1]$; since $K \ge M_0^2$, $R_{\rho, M_0} \cap (E + U) = R_K' \cap (E + U)$. Writing $n_Y(E) := \#(Y \cap (E + U))$, we therefore have on $I_K$:

$$
n_{C_w}(E) - n_{\Gamma_w}(E)
= \bigl(n_{X_w}(E) - n_{X_w^0}(E)\bigr) - \bigl(n_{M_K}(E) - n_{R_K'}(E)\bigr) - n_{E_{\mathrm{rem}}}(E).
$$

Applying Lemma 2.2(5), (13), (45), and Lemma 2.1(4) gives

$$
\begin{aligned}
\int_0^{K^2} \bigl| g_{C_w, U}(E) - g_{\Gamma_w, U}(E) \bigr|\, dE
&\le (K + 2 M_U + 3) + 2 r \sum_{j=1}^\infty \bigl|\lambda_j(w) - \lambda_j^0(w)\bigr|
+ 2 r \sum_{i \in \mathcal{S}_{\rho, K}} \bigl|\lambda_{\iota(i)}(w) - E_i\bigr| \\
&\quad + |U| \cdot \#(E_{\mathrm{rem}} \cap [0, K^2]) \\
&\le K + 2 M_U + 3 + 2 r + \frac{r}{\pi} K + |U|\bigl(N_w(K^2) - N_{w,K}^C - \#\mathcal{S}_{\rho, K}\bigr).
\end{aligned}
$$

Dividing by $K^2$ and letting $K \to \infty$, we have $N_w(K^2)/K^2 \to A(w)/(4\pi)$ (Lemma 2.1(5)), $N_{w,K}^C / K^2 \to A_c(w)/(4\pi)$ (Theorem 2(a)–(b)), and $\#\mathcal{S}_{\rho, K}/K^2 \to A_r(\rho)/(4\pi)$ (by (11)), yielding (65). $\square$

---

**Proposition 6.2 (Rigid-dilation coupling of $\Gamma_w$).**
Fix $0 < w_1 < w_2 < \rho < 1$, $M_0 \ge M_*(w_2, \rho)$, $\Theta > 0$, and $U = \bigcup_{\ell=1}^r (a_\ell, b_\ell) \subset [-M_U, M_U]$ ($r \ge 0$, $M_U \ge 0$). Put $I := [w_1, w_2]$ and $\Delta_K := A_c(w_1)\Theta / K^2$. For $K$ large enough that $\Delta_K < |I|$, define on $[w_1, w_2 - \Delta_K]$:

$$
\mathcal{E}_K(w_0) := \sup_{\theta \in [0, \Theta]} \frac{1}{K^2} \int_0^{K^2}
\Bigl| g_{\Gamma_{w_0 + A_c(w_1)\theta / K^2},\, U}(E) - g_{\Gamma_{w_0},\, U}\bigl(E e^{\theta / K^2}\bigr) \Bigr|\, dE.
$$

Then $\mathcal{E}_K$ is Borel measurable and satisfies

$$
\limsup_{K \to \infty} \int_{w_1}^{w_2 - \Delta_K} \mathcal{E}_K(w_0)\, dw_0
\le \frac{2 r \Theta}{\pi} \left( \rho - w_1 + \frac{4(w_2 - w_1)}{A_c(w_1)} \right) |I|.
\tag{66}
$$

*Proof.*
For each fixed $w_0$, the integral inside $\mathcal{E}_K(w_0)$ is continuous in $\theta \in [0, \Theta]$ (by continuity of each $\gamma_k$, Lemma 2.2(5), and dominated convergence), so $\mathcal{E}_K(w_0)$ equals the supremum over $\theta \in (\mathbb{Q} \cap [0, \Theta]) \cup \{\Theta\}$ and is therefore Borel measurable. Let $C_I$ be the Lipschitz constant of $\log \gamma_k$ on $I$ from Lemma 3.1(4), and take $K \ge 15$ large enough that $\Delta_K < |I|$, $\Theta / K^2 \le 1/4$, $M_U \le K^2 / 4$, and $e^{C_I \Delta_K} \le 5/4$.

Fix $w_0 \in [w_1, w_2 - \Delta_K]$, $\theta \in [0, \Theta]$, and put $w := w_0 + A_c(w_1)\theta / K^2 \in [w_0, w_0 + \Delta_K] \subset I$. First, note that $g_{e^{-\theta/K^2}\Gamma_{w_0}, U}(E) = g_{\Gamma_{w_0}, e^{\theta/K^2} U}(E e^{\theta/K^2})$. Substituting $E' = E e^{\theta/K^2} \in [0, 2 K^2]$ (as $e^{1/4} < 2$) and using $|(e^{\theta/K^2} U) \triangle U| \le 2 r M_U (e^{\theta/K^2} - 1) \le 4 r M_U \Theta / K^2$ (since $e^x - 1 \le 2x$ on $[0, 1/4]$), we obtain

$$
\frac{1}{K^2} \int_0^{K^2} \Bigl| g_{e^{-\theta/K^2}\Gamma_{w_0},\, U}(E) - g_{\Gamma_{w_0},\, U}\bigl(E e^{\theta/K^2}\bigr) \Bigr|\, dE
\le \frac{4 r M_U \Theta}{K^4}\, N_{c, w_0}(2 K^2 + 2 M_U)
= O_{r, M_U, \Theta}(K^{-2})
$$

uniformly in $w_0$ and $\theta$, since $N_{c, w_0}(E) \le (E + 1)/(2\pi)$.

Next, if $\gamma_k(w_0) > 2 K^2$, then $\gamma_k(w) \ge e^{-C_I \Delta_K} \gamma_k(w_0) > \frac{8}{5} K^2 > K^2 + M_U$ and $e^{-\theta/K^2}\gamma_k(w_0) > e^{-1/4} \cdot 2 K^2 \ge \frac{3}{2} K^2 > K^2 + M_U$, so neither point meets $[0, K^2] + U$. For every $k$ with $\gamma_k(w_0) \le 2 K^2$, both $\gamma_k(w)$ and $e^{-\theta/K^2}\gamma_k(w_0)$ lie in $(0, 2 K^2]$, and $\gamma_k(u) \le \gamma_k(w_0) \le 2 K^2$ for all $u \in [w_0, w_0 + \Delta_K]$. Since $\theta / K^2 = (w - w_0)/A_c(w_1)$ and $|e^x - e^y| \le \max(e^x, e^y)|x - y|$,

$$
\bigl| \gamma_k(w) - e^{-\theta/K^2}\gamma_k(w_0) \bigr|
\le 2 K^2 \left| \int_{w_0}^w \left( -\frac{\gamma_k'(u)}{\gamma_k(u)} - \frac{1}{A_c(w_1)} \right) du \right|
\le 2 K^2 \int_{w_0}^{w_0 + \Delta_K} \left| -\frac{\gamma_k'(u)}{\gamma_k(u)} - \frac{1}{A_c(w_1)} \right| du.
$$

Applying Lemma 2.2(5) to the finite multisets indexed by $\{k \ge 1 : \gamma_k(w_0) \le 2 K^2\}$ yields

$$
\mathcal{E}_K(w_0) \le 4 r \int_{w_0}^{w_0 + \Delta_K} V_K(u)\, du + O_{r, M_U, \Theta}(K^{-2}), \qquad
V_K(u) := \sum_{\gamma_k(u) \le 2 K^2} \left| -\frac{\gamma_k'(u)}{\gamma_k(u)} - \frac{1}{A_c(w_1)} \right|.
$$

Integrating over $w_0 \in [w_1, w_2 - \Delta_K]$ by Tonelli's theorem (each $u \in I$ lies in $[w_0, w_0 + \Delta_K]$ for a set of $w_0$ of measure at most $\Delta_K = A_c(w_1)\Theta / K^2$) gives

$$
\int_{w_1}^{w_2 - \Delta_K} \mathcal{E}_K(w_0)\, dw_0
\le 8 r A_c(w_1) \Theta \int_{w_1}^{w_2} \frac{V_K(u)}{2 K^2}\, du + O_{r, M_U, \Theta}(K^{-2}).
$$

By Lemma 2.1(1), for $u \in I$ we have $|A_c(u)^{-1} - A_c(w_1)^{-1}| = (A_c(u) - A_c(w_1))/(A_c(u) A_c(w_1)) \le 2(w_2 - w_1)/A_c(w_1)^2$ and $A_r(u) - A_r(\rho) \le \rho - w_1$. Applying (20) at $\sqrt{2}\, K$ and $N_{c, u}(2 K^2)/(2 K^2) \le (2 K^2 + 1)/(4\pi K^2)$ yields

$$
\limsup_{K \to \infty} \int_{w_1}^{w_2} \frac{V_K(u)}{2 K^2}\, du
\le \int_{w_1}^{w_2} \frac{A_r(u) - A_r(\rho)}{4\pi A_c(u)}\, du + \frac{w_2 - w_1}{\pi A_c(w_1)^2}\, |I|
\le \frac{|I|}{A_c(w_1)} \left( \frac{\rho - w_1}{4\pi} + \frac{w_2 - w_1}{\pi A_c(w_1)} \right).
$$

Multiplying by $8 r A_c(w_1) \Theta$ gives (66). $\square$

---

**Lemma 6.3 (Fourier–Schur logarithmic-dilation inequality).**
Let $g, h : (0, \infty) \to [-1, 1]$ be Borel functions, let $\Theta \ge 1$, and let $K \ge 1$ satisfy $\Theta / K^2 \le 1/4$. Put $\Phi(\theta) := K^{-2} \int_0^{K^2} g(E)\, h(E e^{\theta / K^2})\, dE$ for $\theta \in [0, \Theta]$. Then

$$
\frac{1}{\Theta} \int_0^\Theta |\Phi(\theta)|^2\, d\theta
\le \frac{\pi^4}{4}\, e^{3\Theta / (2 K^2)} \left( \min\bigl(\mathcal{D}_K(g; \Theta),\, \mathcal{D}_K(h; \Theta)\bigr) + \frac{2\Theta}{K^2} \right).
\tag{67}
$$

*Proof.*
Define real-valued functions $G, H \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ by

$$
G(u) := \frac{1}{K}\, e^{u / (2 K^2)} g\bigl(K^2 e^{u / K^2}\bigr)\, \mathbf{1}_{(-\infty, 0]}(u), \qquad
H(u) := \frac{1}{K}\, e^{u / (2 K^2)} h\bigl(K^2 e^{u / K^2}\bigr)\, \mathbf{1}_{(-\infty, \Theta]}(u).
$$

Then $\|G\|_{L^2}^2 \le K^{-2} \int_{-\infty}^0 e^{u/K^2}\, du = 1$ and $\|H\|_{L^2}^2 \le K^{-2} \int_{-\infty}^\Theta e^{u/K^2}\, du = e^{\Theta/K^2}$. Set $\tilde\Phi(\theta) := \int_{\mathbb{R}} G(u) H(u + \theta)\, du$. For $\theta \in [0, \Theta]$, substituting $E = K^2 e^{u/K^2}$ ($dE = e^{u/K^2}\, du$) gives $\tilde\Phi(\theta) = e^{\theta / (2 K^2)} \Phi(\theta)$, so $|\Phi(\theta)| \le |\tilde\Phi(\theta)|$.

Write $\hat F(\xi) := \int_{\mathbb{R}} F(u) e^{-2\pi i u \xi}\, du$ for the unitary Fourier transform on $L^2(\mathbb{R})$. By Plancherel, $\tilde\Phi(\theta) = \int_{\mathbb{R}} \overline{\hat G(\xi)} \hat H(\xi) e^{2\pi i \theta \xi}\, d\xi$ for all $\theta \in \mathbb{R}$, with $\overline{\hat G} \hat H \in L^1(\mathbb{R})$. Let $\psi(x) := (\frac{\sin(\pi x / 2)}{\pi x / 2})^2$ (with $\psi(0) := 1$). Since $\int_{-1/4}^{1/4} 2 e^{2\pi i x \xi}\, d\xi = \frac{\sin(\pi x / 2)}{\pi x / 2}$, its Fourier transform is the convolution $\hat\psi(t) = (2\mathbf{1}_{[-1/4, 1/4]} * 2\mathbf{1}_{[-1/4, 1/4]})(t) = 2(1 - 2|t|)_+ \ge 0$, and similarly $\psi(2 s) = (\frac{\sin(\pi s)}{\pi s})^2 = \int_{-1}^1 (1 - |v|) e^{-2\pi i v s}\, dv$. By concavity of $\sin$ on $[0, \pi/2]$, $\psi(x) \ge 4/\pi^2$ for all $|x| \le 1$. Thus $\mathbf{1}_{[0, \Theta]}(\theta) \le \frac{\pi^2}{4}\psi(\theta/\Theta)$, and Fubini's theorem plus the inequality $|\hat G(\xi)\hat H(\eta)|\,|\hat G(\eta)\hat H(\xi)| \le \frac{1}{2}(|\hat G(\xi)|^2 |\hat H(\eta)|^2 + |\hat G(\eta)|^2 |\hat H(\xi)|^2)$ (and evenness of $\hat\psi$) yield

$$
\begin{aligned}
\frac{1}{\Theta} \int_0^\Theta |\Phi(\theta)|^2\, d\theta
&\le \frac{\pi^2}{4\Theta} \int_{\mathbb{R}} \psi(\theta / \Theta)\, |\tilde\Phi(\theta)|^2\, d\theta \\
&= \frac{\pi^2}{4} \iint_{\mathbb{R}^2} \overline{\hat G(\xi)} \hat H(\xi) \hat G(\eta) \overline{\hat H(\eta)}\, \hat\psi\bigl(\Theta(\eta - \xi)\bigr)\, d\xi\, d\eta \\
&\le \frac{\pi^2}{4} \iint_{\mathbb{R}^2} |\hat G(\xi)|^2 |\hat H(\eta)|^2\, \hat\psi\bigl(\Theta(\xi - \eta)\bigr)\, d\xi\, d\eta.
\end{aligned}
$$

For every $t \in \mathbb{R}$, $\hat\psi(t) \le 2\mathbf{1}_{|t| \le 1/2} \le \frac{\pi^2}{2}\psi(2t)$. Hence, for any real $F \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ and any $\eta \in \mathbb{R}$, setting $C_F(y) := \int_{\mathbb{R}} F(u) F(u + y)\, du$ (even in $y$) and using Fubini and Plancherel,

$$
\begin{aligned}
\int_{\mathbb{R}} |\hat F(\xi)|^2\, \hat\psi\bigl(\Theta(\xi - \eta)\bigr)\, d\xi
&\le \frac{\pi^2}{2} \int_{\mathbb{R}} |\hat F(\xi)|^2 \left( \frac{1}{\Theta} \int_{-\Theta}^\Theta \left(1 - \frac{|y|}{\Theta}\right) e^{-2\pi i y (\xi - \eta)}\, dy \right) d\xi \\
&= \frac{\pi^2}{2\Theta} \int_{-\Theta}^\Theta \left(1 - \frac{|y|}{\Theta}\right) e^{2\pi i y \eta} C_F(y)\, dy
\le \frac{\pi^2}{\Theta} \int_0^\Theta |C_F(y)|\, dy.
\end{aligned}
$$

For $y \in [0, \Theta]$, substituting $E = K^2 e^{u/K^2}$ gives $C_G(y) = e^{y/(2K^2)} K^{-2} \int_0^{K^2 e^{-y/K^2}} g(E) g(E e^{y/K^2})\, dE$ and $C_H(y) = e^{y/(2K^2)} K^{-2} \int_0^{K^2 e^{(\Theta - y)/K^2}} h(E) h(E e^{y/K^2})\, dE$. Since $1 - e^{-y/K^2} \le \Theta / K^2$ and $e^{(\Theta - y)/K^2} - 1 \le 2\Theta / K^2$ (as $\Theta / K^2 \le 1/4$), and $|g|, |h| \le 1$, we have

$$
\frac{1}{\Theta} \int_0^\Theta |C_G(y)|\, dy \le e^{\Theta / (2 K^2)} \left( \mathcal{D}_K(g; \Theta) + \frac{\Theta}{K^2} \right), \qquad
\frac{1}{\Theta} \int_0^\Theta |C_H(y)|\, dy \le e^{\Theta / (2 K^2)} \left( \mathcal{D}_K(h; \Theta) + \frac{2\Theta}{K^2} \right).
$$

Bounding the double integral first by pulling out $\sup_\eta \int |\hat G(\xi)|^2 \hat\psi(\Theta(\xi - \eta))\, d\xi$ (with $\|\hat H\|_{L^2}^2 \le e^{\Theta/K^2}$) and second by pulling out $\sup_\xi \int |\hat H(\eta)|^2 \hat\psi(\Theta(\xi - \eta))\, d\eta$ (with $\|\hat G\|_{L^2}^2 \le 1 \le e^{\Theta/K^2}$) yields (67). $\square$

---

*Proof of Theorem 5.*
*(a)* If $y = 0$ or $U_2 = \emptyset$, (34) is trivial. If $y < 0$, setting $z := -y > 0$ and $U_2' := U_2 - z$ gives $g_{\tilde C_w, U_2}(x) - g_{\tilde C_w, U_2}(x + y) = -(g_{\tilde C_w, U_2'}(x) - g_{\tilde C_w, U_2'}(x + z))$, reducing to $y > 0$. Assume $y > 0$, write $U_1 = \bigcup_{\ell=1}^{r_1} (a_\ell, b_\ell)$ and $U_2 = \bigcup_{\ell=1}^{r_2} (c_\ell, d_\ell)$, and choose $M \ge 1$ with $U_1, U_2, U_2 + y \subset [-M, M]$. Since the bracketed integrand in (34) has modulus at most $1$, by $L^1$-density of step functions compactly supported in $(0, 1)$, it suffices to prove (34) for $\varphi = \mathbf{1}_{[a, b]}$ with $0 < a < b < 1$.

Fix $\sigma \in (0, 1/2)$, $B \in \mathbb{Z}_{\ge 1}$, and $\eta \in (0, (1 - b)/2)$, and set $\Theta := 16 y / \sigma$. Partition $[a, b]$ into finitely many subintervals $I = [w_1, w_2]$ of length $\le \eta$. On each $I$, put $\rho := w_2 + \eta < 1$, $M_0 := M_*(w_2, \rho)$, $V_1 := \beta_{w_1} U_1$, $V_2 := \beta_{w_1} U_2$, $z_1 := \beta_{w_1} y \in (0, 16 y)$, and $\Delta_K := A_c(w_1)\Theta / K^2$. For any $w \in I$, $U \in \{U_1, U_2, U_2 + y\}$ (with $r$ intervals), and $Y \in \{R_w, C_w\}$, we have $|(\beta_w U) \triangle (\beta_{w_1} U)| \le 2 r M (\beta_{w_1} - \beta_w) \le 42 r M \eta$, so $K^{-2} \int_0^{K^2} |g_{Y, \beta_w U} - g_{Y, \beta_{w_1} U}|\, dE \le \frac{21 r M \eta}{\pi} + O_{r, M}(K^{-2})$. Also $K^{-2} \int_0^{K^2} |g_{R_w, V_1} - g_{R_{\rho, M_0}, V_1}|\, dE \le \frac{|V_1| \eta}{2\pi} + o(1)$ by Lemma 2.2(5) and (11) (since $\rho - w \le 2\eta$), and for $w \in \mathcal{W} \cap I$, Lemma 6.1 gives $\limsup_{K \to \infty} K^{-2} \int_0^{K^2} |g_{C_w, V} - g_{\Gamma_w, V}|\, dE \le \frac{|V_2| \eta}{2\pi}$ for both $V = V_2$ and $V = V_2 + z_1$. Together with (61)–(62) and reverse Fatou's lemma, replacing the bracket in (34) on $I$ by

$$
\Psi_{I, K}(w) := \frac{1}{K^2} \int_0^{K^2} g_{R_{\rho, M_0}, V_1}(E) \Bigl( g_{\Gamma_w, V_2}(E) - g_{\Gamma_w, V_2}(E + z_1) \Bigr) dE
$$

incurs an integrated error whose $\limsup_{K \to \infty}$ is at most $C_1 \eta |I|$, where $C_1$ depends only on $(r_1, r_2, M)$ (since $|V_1|, |V_2| \le 32 M$).

Split $[0, K^2]$ into $[0, \sigma K^2]$ (contributing at most $\sigma |I|$ to $|\int_I \Psi_{I, K}|$) and the $B$ bands $J_m := [t_m K^2, t_{m+1} K^2]$, where $t_m := \sigma + m(1 - \sigma)/B$ ($0 \le m < B$). For each $m$, put $\theta_m := z_1 / t_m \in (0, \Theta)$ and $\delta_m := A_c(w_1)\theta_m / K^2 \in (0, \Delta_K)$. Take $K$ large enough that $\Delta_K < |I|$, $\Theta / K^2 \le 1/4$, and $16 M + \Theta^2/K^2 + \Theta/B \le K^2$. Substituting $w = w_0 + \delta_m$ in the first term on $J_m$ and restricting $w_0$ to $[w_1, w_2 - \Delta_K]$ in both terms (losing at most $2 \Delta_K |J_m|/K^2$ per band, so $2 \Delta_K$ in total), we obtain

$$
\left| \int_I \Psi_{I, K}(w)\, dw \right|
\le \sigma |I| + 2 \Delta_K + \int_{w_1}^{w_2 - \Delta_K} \sum_{m=0}^{B-1} \frac{1}{K^2} \int_{J_m}
\bigl| g_{\Gamma_{w_0 + \delta_m}, V_2}(E) - g_{\Gamma_{w_0}, V_2}(E + z_1) \bigr|\, dE\, dw_0.
$$

On each band $J_m$, insert $g_{\Gamma_{w_0}, V_2}(E e^{\theta_m / K^2})$. The first difference is bounded by $\mathcal{E}_K(w_0)$ (from Proposition 6.2 with $U = V_2$), summing to $B \mathcal{E}_K(w_0)$. For the second, since $t_m \theta_m = z_1$ and $0 \le e^x - 1 - x \le x^2$ on $[0, 1/4]$, every $E \in J_m$ satisfies

$$
0 \le E e^{\theta_m / K^2} - (E + z_1)
= E\bigl(e^{\theta_m / K^2} - 1 - \theta_m / K^2\bigr) + \bigl(E / K^2 - t_m\bigr)\theta_m
\le \frac{\Theta^2}{K^2} + \frac{\Theta}{B} =: \varepsilon_{B, K}.
$$

Since $(c, d) \triangle (c + u, d + u) \subset [c, c + \varepsilon_{B, K}] \cup [d, d + \varepsilon_{B, K}]$ for all $u \in [0, \varepsilon_{B, K}]$, if $g_{\Gamma_{w_0}, V_2}(E e^{\theta_m / K^2}) \ne g_{\Gamma_{w_0}, V_2}(E + z_1)$ for $E \in J_m$, then some $\ell \in \{1, \dots, r_2\}$ and some $\gamma \in \Gamma_{w_0} \cap [0, K^2 + 16 M + \varepsilon_{B, K}] \subset [0, 2 K^2]$ satisfy $\gamma - (E + z_1) \in [\beta_{w_1} c_\ell, \beta_{w_1} c_\ell + \varepsilon_{B, K}] \cup [\beta_{w_1} d_\ell, \beta_{w_1} d_\ell + \varepsilon_{B, K}]$. Because this set of $E$ is independent of $m$ and the bands $J_m$ have pairwise disjoint interiors,

$$
\sum_{m=0}^{B-1} \frac{1}{K^2} \int_{J_m} \bigl| g_{\Gamma_{w_0}, V_2}(E e^{\theta_m / K^2}) - g_{\Gamma_{w_0}, V_2}(E + z_1) \bigr|\, dE
\le \frac{2 r_2 \varepsilon_{B, K}}{K^2}\, N_{c, w_0}(2 K^2)
\le \frac{2 r_2 \varepsilon_{B, K}}{\pi}\bigl(1 + K^{-2}\bigr).
$$

Applying (66) (with $\rho - w_1 \le 2\eta$ and $A_c(w_1) \ge A_c(a)$) and summing over the partition of $[a, b]$ yields

$$
\limsup_{K \to \infty} \left| \int_a^b \frac{1}{\bar N_w(K^2)} \int_0^{\bar N_w(K^2)} g_{\tilde R_w, U_1}(x)\bigl(g_{\tilde C_w, U_2}(x) - g_{\tilde C_w, U_2}(x + y)\bigr)\, dx\, dw \right|
\le (b - a) \left[ C_1 \eta + \sigma + \frac{2 B r_2 \Theta}{\pi}\left(2 + \frac{4}{A_c(a)}\right)\eta + \frac{2 r_2 \Theta}{\pi B} \right].
$$

Letting $\eta \downarrow 0$, then $B \to \infty$, and finally $\sigma \downarrow 0$ proves (34).

*(b)* For $s = 0$, $E_{w,K}(0) = E_{R,w,K}(0) = E_{C,w,K}(0) = 1$, so (35) is trivial. Fix $s > 0$, $\Theta \ge 1$, $0 < a < b < 1$, and $\eta \in (0, (1 - b)/2)$. Partition $[a, b]$ into finitely many subintervals $I = [w_1, w_2]$ of length $\le \eta$. On each $I$, put $\rho := w_2 + \eta < 1$, $M_0 := M_*(w_2, \rho)$, $\tau := \beta_{w_1} s \in (0, 16 s)$, and $\Delta_K := A_c(w_1)\Theta / K^2$, and define

$$
\begin{aligned}
D_{I, K}(w) &:= \left| \frac{1}{K^2} \int_0^{K^2} g_{R_{\rho, M_0}, \tau}(E)\, g_{\Gamma_w, \tau}(E)\, dE - \bar g_{R_{\rho, M_0}, \tau, K}\, \bar g_{\Gamma_w, \tau, K} \right| \in [0, 1], \\
\alpha_{I, K}(w) &:= \frac{1}{K^2} \int_0^{K^2} \bigl| g_{R_w, \beta_w s}(E) - g_{R_{\rho, M_0}, \tau}(E) \bigr|\, dE, \qquad
\gamma_{I, K}(w) := \frac{1}{K^2} \int_0^{K^2} \bigl| g_{C_w, \beta_w s}(E) - g_{\Gamma_w, \tau}(E) \bigr|\, dE.
\end{aligned}
$$

Since $g_{R_{\rho, M_0}, \tau} g_{\Gamma_w, \tau} = g_{X_w^0, \tau}$, Lemma 2.2(5) and (13) give $K^{-2} \int_0^{K^2} |g_{X_w, \tau} - g_{R_{\rho, M_0}, \tau} g_{\Gamma_w, \tau}|\, dE \le 2/K^2$. For every $Y \in \{X_w, R_w, C_w\}$ and $w \in I$, since $0 \le \tau - \beta_w s \le 21 s \eta$, we have $K^{-2} \int_0^{K^2} |g_{Y, \tau} - g_{Y, \beta_w s}|\, dE \le \frac{21 s \eta}{2\pi} + O_s(K^{-2})$. Hence, by (61)–(62), for all $w \in I$ and $K \ge 400 + 100 s$,

$$
\bigl| E_{w,K}(s) - E_{R,w,K}(s) E_{C,w,K}(s) \bigr|
\le D_{I, K}(w) + \alpha_{I, K}(w) + \gamma_{I, K}(w) + \frac{21 s \eta}{2\pi} + O_s(K^{-1/2}).
$$

Moreover, for every $w \in \mathcal{W} \cap I$, Lemma 2.2(5), (11), and Lemma 6.1 (with $\rho - w \le 2\eta$ and $\tau < 16 s$) give $\limsup_{K \to \infty} \alpha_{I, K}(w) \le \frac{37 s \eta}{2\pi}$ and $\limsup_{K \to \infty} \gamma_{I, K}(w) \le \frac{37 s \eta}{2\pi}$ (since $\frac{21}{2\pi} + \frac{8}{\pi} = \frac{37}{2\pi}$).

Take $K \ge 400 + 100 s$ large enough that $2 \Delta_K < |I|$ and $\Theta / K^2 \le 1/4$ for every $I$ in the partition. By Tonelli's theorem (since $D_{I, K} \in [0, 1]$ and $[w - \Delta_K, w] \subset [w_1, w_2 - \Delta_K]$ for all $w \in [w_1 + \Delta_K, w_2 - \Delta_K]$),

$$
\int_{w_1}^{w_2} D_{I, K}(w)\, dw
\le 2 \Delta_K + \int_{w_1}^{w_2 - \Delta_K} \left( \frac{1}{\Theta} \int_0^\Theta D_{I, K}\bigl(w_0 + A_c(w_1)\theta / K^2\bigr)\, d\theta \right) dw_0.
$$

For $w_0 \in [w_1, w_2 - \Delta_K]$, put $g := g_{R_{\rho, M_0}, \tau} - \bar g_{R_{\rho, M_0}, \tau, K}$ and $h_{w_0} := g_{\Gamma_{w_0}, \tau} - \bar g_{\Gamma_{w_0}, \tau, K}$ (both taking values in $[-1, 1]$). Because $\int_0^{K^2} g(E)\, dE = 0$, we have $\Phi_{w_0}(\theta) := K^{-2} \int_0^{K^2} g(E) h_{w_0}(E e^{\theta/K^2})\, dE = K^{-2} \int_0^{K^2} g_{R_{\rho, M_0}, \tau}(E) g_{\Gamma_{w_0}, \tau}(E e^{\theta/K^2})\, dE - \bar g_{R_{\rho, M_0}, \tau, K} K^{-2} \int_0^{K^2} g_{\Gamma_{w_0}, \tau}(E e^{\theta/K^2})\, dE$. Thus $D_{I, K}(w_0 + A_c(w_1)\theta/K^2) \le |\Phi_{w_0}(\theta)| + 2 \mathcal{E}_{I, K}(w_0)$, where $\mathcal{E}_{I, K}$ is as in Proposition 6.2 with $U = (0, \tau)$.

Observe also that for any Borel functions $f_1, f_2 : (0, \infty) \to [0, 1]$ with means $\bar f_j := K^{-2} \int_0^{K^2} f_j$, putting $g_j := f_j - \bar f_j \in [-1, 1]$ and substituting $E' = E e^{y/K^2}$ (for $y \in [0, \Theta]$, using $e^{y/K^2} - 1 \le 2\Theta/K^2$) gives

$$
\bigl| \mathcal{D}_K(g_1; \Theta) - \mathcal{D}_K(g_2; \Theta) \bigr|
\le \frac{2}{K^2} \int_0^{K^2} |g_1 - g_2|\, dE + \frac{4\Theta}{K^2}
\le \frac{4}{K^2} \int_0^{K^2} |f_1 - f_2|\, dE + \frac{4\Theta}{K^2}.
$$

Hence $\min(\mathcal{D}_K(g; \Theta), \mathcal{D}_K(h_{w_0}; \Theta)) \le \min(\mathcal{D}_{R, w_0, K}(s; \Theta), \mathcal{D}_{C, w_0, K}(s; \Theta)) + 4(\alpha_{I, K}(w_0) + \gamma_{I, K}(w_0)) + 4\Theta / K^2$. Applying Cauchy–Schwarz in $\theta$, Lemma 6.3 (67), and $\sqrt{x + y} \le \sqrt{x} + \sqrt{y}$, and summing over all $I$ in the partition of $[a, b]$ before taking $\limsup_{K \to \infty}$ (plus at most $a + 1 - b$ from $(0, 1) \setminus [a, b]$), we obtain

$$
\begin{aligned}
\int_0^1 \bigl| E_{w,K}(s) - E_{R,w,K}(s) E_{C,w,K}(s) \bigr|\, dw
&\le a + (1 - b)
+ \frac{\pi^2}{2}\, e^{3\Theta / (4 K^2)} \int_0^1 \min\bigl(\mathcal{D}_{R,w,K}(s; \Theta),\, \mathcal{D}_{C,w,K}(s; \Theta)\bigr)^{1/2}\, dw \\
&\quad + \sum_I \left[ 2 \Delta_K + 2 \int_{w_1}^{w_2 - \Delta_K} \mathcal{E}_{I, K}(w_0)\, dw_0
+ \int_I \Bigl( \alpha_{I, K} + \gamma_{I, K} + \pi^2 e^{3\Theta/(4K^2)} (\alpha_{I, K} + \gamma_{I, K})^{1/2} \Bigr) dw \right] \\
&\quad + \frac{21 s \eta}{2\pi} + O_{s, \Theta}(K^{-1/2}).
\end{aligned}
$$

Taking $\limsup_{K \to \infty}$ using (66) (with $r = 1$, $\rho - w_1 \le 2\eta$, $A_c(w_1) \ge A_c(a)$) and reverse Fatou's lemma on $\alpha_{I, K}, \gamma_{I, K} \in [0, 1]$ (noting $\sum_I |I| = b - a \le 1$) bounds the error terms by $a + (1 - b) + C_{a, s, \Theta}(\eta + \eta^{1/2})$. Letting $\eta \downarrow 0$, and then $a \downarrow 0$ and $b \uparrow 1$, proves (35). $\square$

---

**Lemma 6.4 (Elementary properties of $E_1$ and $F_{\mathrm{BR}}$).**
The function $E_1$ extends to an entire function on $\mathbb{C}$, satisfies $0 < E_1(t) \le 1$ for all $t \ge 0$, and has $E_1(0) = 1$, $E_1'(0) = -1$, $E_1''(0) = 0$, and $E_1'''(0) = \pi^2/6$. Consequently, $F_{\mathrm{BR}}(s; \mu_c)$ is smooth on $[0, \infty) \times [0, 1]$ with $F_{\mathrm{BR}}(0; \mu_c) = 0$ and $\partial_s F_{\mathrm{BR}}(0; \mu_c) = 1 - \mu_c^2$.

*Proof.*
For $x, y \in \mathbb{C}$, put $k(x, y) := \int_{-1/2}^{1/2} \cos(2\pi \xi x)\cos(2\pi \xi y)\, d\xi = \frac{1}{2}(S(x - y) + S(x + y))$ (by the product-to-sum identity). For $t > 0$, define the Hilbert–Schmidt operator $T_t : L^2(-t/2, t/2) \to L^2(-1/2, 1/2)$ by $(T_t f)(\xi) := \int_{-t/2}^{t/2} \cos(2\pi \xi x) f(x)\, dx$. Then $K_t^+ = T_t^* T_t$ is positive, self-adjoint, and trace-class. For any nonzero $f \in L^2(-t/2, t/2)$, let $f_{\mathrm{ev}}(x) := \frac{1}{2}(f(x) + f(-x))$ (extended by $0$ outside $(-t/2, t/2)$), so $(T_t f)(\xi) = \widehat{f_{\mathrm{ev}}}(\xi)$. If $f_{\mathrm{ev}} = 0$, then $\langle K_t^+ f, f \rangle = 0 < \|f\|_{L^2}^2$; if $f_{\mathrm{ev}} \ne 0$, then $\widehat{f_{\mathrm{ev}}}$ extends to a nonzero entire function, so it cannot vanish a.e. on $\mathbb{R} \setminus [-1/2, 1/2]$, and Plancherel gives $\langle K_t^+ f, f \rangle = \int_{-1/2}^{1/2} |\widehat{f_{\mathrm{ev}}}(\xi)|^2\, d\xi < \|f_{\mathrm{ev}}\|_{L^2}^2 \le \|f\|_{L^2}^2$. Thus every eigenvalue $\nu_j(t)$ of $K_t^+$ satisfies $0 \le \nu_j(t) < 1$ with $\sum_{j=1}^\infty \nu_j(t) = \mathrm{Tr}(K_t^+) < \infty$, whence $E_1(t) = \prod_{j=1}^\infty (1 - \nu_j(t)) \in (0, 1]$ (and $E_1(0) = 1$).

Rescaling unitarily via $(U_t f)(u) := \sqrt{t}\, f(t u)$ identifies $K_t^+$ with the trace-class integral operator on $L^2(-1/2, 1/2)$ having continuous kernel $t\, k(t u, t v)$. Its Fredholm expansion (matching $\prod_{j=1}^\infty (1 - \nu_j(t))$ for $z = t > 0$ by Mercer's theorem, as the $n$-th summand equals $(-1)^n \sum_{j_1 < \cdots < j_n} \nu_{j_1}(t)\cdots \nu_{j_n}(t)$) is

$$
E_1(z) = 1 + \sum_{n=1}^\infty \frac{(-z)^n}{n!} \int_{[-1/2, 1/2]^n} \det\bigl(k(z u_i, z u_j)\bigr)_{1 \le i, j \le n}\, du_1 \cdots du_n.
\tag{68}
$$

For $|z| \le R$ and $u, v \in [-1/2, 1/2]$, $|\cos(2\pi \xi z u)| \le e^{\pi R / 2}$ for $|\xi| \le 1/2$, so $|k(z u, z v)| \le e^{\pi R}$. By Hadamard's inequality and $n! \ge (n/e)^n$, the $n$-th term in (68) has modulus at most $|z|^n n^{n/2} e^{n \pi R} / n! \le (|z| e^{\pi R + 1})^n n^{-n/2}$. Hence (68) converges uniformly on compact subsets of $\mathbb{C}$ to an entire function extending $E_1$.

For $|t| \le 1$ and $u, v \in [-1/2, 1/2]$, expanding $S(w) = 1 - \frac{\pi^2}{6} w^2 + O(w^4)$ gives $k(t u, t v) = 1 - \frac{\pi^2}{6} t^2 (u^2 + v^2) + O(t^4)$ uniformly. In (68): the $n = 1$ term is $-t \int_{-1/2}^{1/2} (1 - \frac{\pi^2}{3} t^2 u^2 + O(t^4))\, du = -t + \frac{\pi^2}{36} t^3 + O(t^5)$; for $n = 2$, $k(t u_1, t u_1) k(t u_2, t u_2) - k(t u_1, t u_2)^2 = O(t^4)$ (the $1$ and $t^2$ terms cancel), contributing $O(t^6)$; for $n = 3$, subtracting row $1$ from rows $2$ and $3$ leaves two rows of size $O(t^2)$, so the determinant is $O(t^4)$, contributing $O(t^7)$; and the tail $n \ge 4$ is bounded by $|t|^4 \sum_{n=4}^\infty e^{n(\pi + 1)} n^{-n/2} = O(t^4)$. Thus $E_1(t) = 1 - t + \frac{\pi^2}{36} t^3 + O(t^4)$, yielding $E_1(0) = 1$, $E_1'(0) = -1$, $E_1''(0) = 0$, and $E_1'''(0) = \pi^2/6$. Differentiating (7) gives $F_{\mathrm{BR}}(s; \mu_c) = 1 + e^{-\mu_r s}(-\mu_r E_1(\mu_c s) + \mu_c E_1'(\mu_c s))$ and $\partial_s F_{\mathrm{BR}}(s; \mu_c) = e^{-\mu_r s}(\mu_r^2 E_1(\mu_c s) - 2\mu_r \mu_c E_1'(\mu_c s) + \mu_c^2 E_1''(\mu_c s))$, so $F_{\mathrm{BR}}(0; \mu_c) = 0$ and $\partial_s F_{\mathrm{BR}}(0; \mu_c) = \mu_r^2 + 2\mu_r \mu_c = 1 - \mu_c^2$. $\square$

---

*Proof of Corollary 6.*
*(a)* Fix $s > 0$ and suppose $w \in (0, 1)$ is such that $Y \in \{R_w, C_w\}$ has an asymptotically mean-ergodic gap indicator at scale $\tau := \beta_w s > 0$, with limits $\bar g$ and $c_Y$. Recall $\#(Y \cap [0, T]) \le T/(2\pi)$ for all $T > 0$ (Lemma 2.1(4)). Since $g_{Y, \tau}, \bar g \in [0, 1]$, we have $|c_Y(z)| \le 1$, and for $0 \le z_1 \le z_2$, Lemma 2.2(5) (applied to the shifted copies of $Y \cap [0, T + z_2 + \tau]$) gives $T^{-1} \int_0^T |g_{Y, \tau}(E + z_1) - g_{Y, \tau}(E + z_2)|\, dE \le \frac{z_2 - z_1}{\pi}(1 + (z_2 + \tau)/T)$, so $|c_Y(z_1) - c_Y(z_2)| \le (z_2 - z_1)/\pi$; thus $c_Y$ is continuous on $[0, \infty)$.

Fix $\Theta \ge 1$, $y \in (0, \Theta]$, and $B \in \mathbb{Z}_{\ge 1}$, and put $t_m := m/B$ and $J_m := [t_m K^2, t_{m+1} K^2]$ ($0 \le m < B$). For $K$ large enough that $\Theta / K^2 \le 1/4$, $\eta_{B, K} := y^2/K^2 + y/B$ satisfies $\tau + \eta_{B, K} < K^2 / B$ and $\Theta + \tau + \eta_{B, K} \le K^2$, every $E \in J_m$ satisfies $0 \le E e^{y/K^2} - (E + t_m y) \le \eta_{B, K}$. Thus $g_{Y, \tau}(E e^{y/K^2}) \ne g_{Y, \tau}(E + t_m y)$ on $J_m$ only if some $p \in Y \cap P_m$ satisfies $p - (E + t_m y) \in [0, \eta_{B, K}] \cup [\tau, \tau + \eta_{B, K}]$, where $P_m := [t_m K^2 + t_m y, t_{m+1} K^2 + t_m y + \tau + \eta_{B, K}] \subset [0, 2 K^2]$. Since $t_{m+2} K^2 + t_{m+2} y > t_{m+1} K^2 + t_m y + \tau + \eta_{B, K}$, each $p \in Y \cap [0, 2 K^2]$ belongs to at most two intervals $P_m$, whence

$$
\sum_{m=0}^{B-1} \frac{1}{K^2} \int_{J_m} \bigl| g_{Y, \tau}(E e^{y / K^2}) - g_{Y, \tau}(E + t_m y) \bigr|\, dE
\le \frac{4 \eta_{B, K}}{K^2}\, \#(Y \cap [0, 2 K^2])
\le \frac{4 \eta_{B, K}}{\pi}.
$$

Writing $h_0 := g_{Y, \tau} - \bar g \in [-1, 1]$, for each $0 \le m < B$ we have $K^{-2} \int_{J_m} h_0(E) h_0(E + t_m y)\, dE \to B^{-1} c_Y(t_m y)$ as $K \to \infty$ (subtracting the $[0, t_m K^2]$ integral from the $[0, t_{m+1} K^2]$ integral when $m \ge 1$). Replacing $\bar g_{Y, \tau, K}$ by $\bar g$ changes the inner integral of $\mathcal{D}_K$ by at most $2|\bar g_{Y, \tau, K} - \bar g| \to 0$. Letting $K \to \infty$ and then $B \to \infty$ (using continuity of $c_Y$) yields

$$
\lim_{K \to \infty} \frac{1}{K^2} \int_0^{K^2} \bigl(g_{Y, \tau}(E) - \bar g_{Y, \tau, K}\bigr)\bigl(g_{Y, \tau}(E e^{y / K^2}) - \bar g_{Y, \tau, K}\bigr)\, dE
= \int_0^1 c_Y(t y)\, dt = \frac{1}{y} \int_0^y c_Y(z)\, dz.
$$

By dominated convergence on $y \in (0, \Theta]$, $\lim_{K \to \infty} \mathcal{D}_K(g_{Y, \tau} - \bar g_{Y, \tau, K}; \Theta) = \Theta^{-1} \int_0^\Theta |y^{-1} \int_0^y c_Y(z)\, dz|\, dy$, which tends to $0$ as $\Theta \to \infty$ since $\lim_{y \to \infty} y^{-1} \int_0^y c_Y(z)\, dz = 0$.

Set $d_\Theta(w) := \limsup_{K \to \infty} \min(\mathcal{D}_{R, w, K}(s; \Theta), \mathcal{D}_{C, w, K}(s; \Theta))^{1/2} \in [0, 1]$, which is Borel measurable by Lemma 5.1(4) and satisfies $\lim_{\Theta \to \infty} d_\Theta(w) = 0$ for a.e. $w \in (0, 1)$ by the limit just proved. Applying (35) and reverse Fatou's lemma (along any sequence $K_n \to \infty$) gives $\limsup_{K \to \infty} \int_0^1 |E_{w,K}(s) - E_{R,w,K}(s) E_{C,w,K}(s)|\, dw \le \frac{\pi^2}{2} \int_0^1 d_\Theta(w)\, dw$; sending $\Theta \to \infty$ by dominated convergence yields $\lim_{K \to \infty} \int_0^1 |E_{w,K}(s) - E_{R,w,K}(s) E_{C,w,K}(s)|\, dw = 0$ for every $s \ge 0$ (the case $s = 0$ being trivial).

Given $S > 0$ and $G \in \mathbb{Z}_{\ge 1}$, set $s_q := q S / G$ ($0 \le q \le G$). By Lemma 5.1(3), for $s \in [s_{q-1}, s_q]$, $|E_{\bullet, w, K}(s) - E_{\bullet, w, K}(s_q)| \le 6 S / G + 1408 S / K^2$ for each of $E_{w,K}, E_{R,w,K}, E_{C,w,K}$. Since all three lie in $[0, 1]$,

$$
\sup_{s \in [0, S]} \bigl| E_{w,K}(s) - E_{R,w,K}(s) E_{C,w,K}(s) \bigr|
\le \sum_{q=0}^G \bigl| E_{w,K}(s_q) - E_{R,w,K}(s_q) E_{C,w,K}(s_q) \bigr| + \frac{18 S}{G} + \frac{4224 S}{K^2}.
$$

Integrating over $(0, 1)$, letting $K \to \infty$, and then sending $G \to \infty$ proves (36).

*(b)* (Note that if $R_w$ has Poisson two-interval gap probabilities at intensity $A_r(w)/(4\pi)$, then (61)–(62) give $E_{R,w,K}(s) = \bar g_{R_w, \beta_w s, K} + o(1) \to e^{-\mu_r(w) s}$.) Fix $\varepsilon \in (0, 1/4)$, $S > 0$, and $G \in \mathbb{Z}_{\ge 1}$, with $s_q := q S / G$. Since $E_{R,w,K}$ and $e^{-\mu_r(w) s}$ are non-increasing in $s$ and $e^{-\mu_r(w) s}$ is $1$-Lipschitz, $\sup_{s \in [0, S]} |E_{R,w,K}(s) - e^{-\mu_r(w) s}| \le \sum_{q=0}^G |E_{R,w,K}(s_q) - e^{-\mu_r(w) s_q}| + S/G$. By dominated convergence (sending $K \to \infty$, then $G \to \infty$) and (36), $\lim_{K \to \infty} \int_0^1 \sup_{s \in [0, S]} |E_{w,K}(s) - e^{-\mu_r(w) s} E_{C,w,K}(s)|\, dw = 0$. For $w \in [\varepsilon, 1 - \varepsilon]$ and $s > S$, since $0 \le E_{w,K}(s) \le E_{w,K}(S)$ and $0 \le e^{-\mu_r(w) s} E_{C,w,K}(s) \le e^{-\mu_r(1-\varepsilon) S}$, we have $|E_{w,K}(s) - e^{-\mu_r(w) s} E_{C,w,K}(s)| \le |E_{w,K}(S) - e^{-\mu_r(w) S} E_{C,w,K}(S)| + e^{-\mu_r(1-\varepsilon) S}$. Bounding the integrand by $1$ on $(0, 1) \setminus [\varepsilon, 1 - \varepsilon]$, sending $K \to \infty$, then $S \to \infty$ (as $\mu_r(1 - \varepsilon) > 0$), and finally $\varepsilon \downarrow 0$ yields (37).

For (38), $s = 0$ is trivial. Fix $s \in (0, 1]$ and $\delta \in (0, s)$. Put $r_\delta(w) := \delta^{-1}(e^{-\mu_r(w)(s - \delta)} - e^{-\mu_r(w) s}) \in [0, \mu_r(w) e^{-\mu_r(w)(s - \delta)}]$ and $q_K(w) := \delta^{-1}(\tilde E_{C,w,K}(s - \delta) - \tilde E_{C,w,K}(s))$. Because $u \mapsto 1 - F_{C,w,K}(u)$ is non-increasing and lies in $[0, 1]$, we have $0 \le q_K(w) \le \rho_{C,w,K}$ and $\rho_{C,w,K}(1 - F_{C,w,K}(u)) \ge q_K(w)$ for all $u \in [0, s - \delta]$, so $\tilde E_{C,w,K}(s) \le 1 - s q_K(w)$. Since $s \le 1$, we have $0 \le e^{-\mu_r(w)(s - \delta)}(1 - \mu_r(w) s) \le e^{-\mu_r(w)(s - \delta)} - s r_\delta(w) \le 1$, and therefore

$$
\begin{aligned}
\frac{e^{-\mu_r(w)(s - \delta)} \tilde E_{C,w,K}(s - \delta) - e^{-\mu_r(w) s} \tilde E_{C,w,K}(s)}{\delta}
&= r_\delta(w) \tilde E_{C,w,K}(s) + e^{-\mu_r(w)(s - \delta)} q_K(w) \\
&\le r_\delta(w) + \bigl(e^{-\mu_r(w)(s - \delta)} - s r_\delta(w)\bigr) q_K(w) \\
&\le r_\delta(w) + \bigl(e^{-\mu_r(w)(s - \delta)} - s r_\delta(w)\bigr) \mu_c(w) + |\rho_{C,w,K} - \mu_c(w)|.
\end{aligned}
$$

Meanwhile, $1 - F_{w,K}(s) \le \rho_{w,K}(1 - F_{w,K}(s)) + |1 - \rho_{w,K}| \le \delta^{-1}(\tilde E_{w,K}(s - \delta) - \tilde E_{w,K}(s)) + |1 - \rho_{w,K}|$, and (63) gives $|\tilde E_{w,K}(u) - e^{-\mu_r(w) u} \tilde E_{C,w,K}(u)| \le |E_{w,K}(u) - e^{-\mu_r(w) u} E_{C,w,K}(u)| + 1408 u / K^2$. Since $\rho_{w,K}, \rho_{C,w,K} \in [0, 6]$ converge to $1$ and $\mu_c(w)$ on $\mathcal{W}$ (Lemma 2.1(5) and Theorem 2(a)–(b)), combining with (37) and dominated convergence gives

$$
\limsup_{K \to \infty} \int_0^1 \Bigl( 1 - e^{-\mu_r(w) s}\bigl(1 - \mu_r(w)\mu_c(w) s\bigr) - F_{w,K}(s) \Bigr)_+\, dw
\le \int_0^1 \Bigl( r_\delta(w) + \bigl(e^{-\mu_r(w)(s - \delta)} - s r_\delta(w)\bigr)\mu_c(w) - e^{-\mu_r(w) s}\bigl(1 - \mu_r(w)\mu_c(w) s\bigr) \Bigr)_+\, dw.
$$

As $\delta \downarrow 0$, $r_\delta(w) + (e^{-\mu_r(w)(s - \delta)} - s r_\delta(w))\mu_c(w) \to e^{-\mu_r(w) s}(\mu_r(w) + \mu_c(w) - \mu_r(w)\mu_c(w) s) = e^{-\mu_r(w) s}(1 - \mu_r(w)\mu_c(w) s)$ uniformly on $(0, 1)$, proving (38). Expanding at $s = 0$ gives $1 - e^{-\mu_r s}(1 - \mu_r \mu_c s) = \mu_r(1 + \mu_c) s + O(s^2) = (1 - \mu_c^2) s + O(s^2)$.

*(c)* First verify the equivalence of the two hypotheses on $C_w$ for any $w \in \mathcal{W}$ (where $\rho_{C,w,K} \to \mu_c(w) > 0$). If $F_{C,w,K}(u) \to 1 + E_1'(\mu_c(w) u)$ for all $u \ge 0$, then (63), dominated convergence, and $E_1(0) = 1$ (Lemma 6.4) give $E_{C,w,K}(s) \to 1 + \mu_c(w) \int_0^s E_1'(\mu_c(w) u)\, du = E_1(\mu_c(w) s)$. Conversely, if $E_{C,w,K}(s) \to E_1(\mu_c(w) s)$ for all $s \ge 0$, then for $s \ge 0$ and $\delta > 0$, $\rho_{C,w,K}(1 - F_{C,w,K}(s)) \ge \delta^{-1}(\tilde E_{C,w,K}(s) - \tilde E_{C,w,K}(s + \delta))$; sending $K \to \infty$ and then $\delta \downarrow 0$ yields $\limsup_{K \to \infty} F_{C,w,K}(s) \le 1 + E_1'(\mu_c(w) s)$. At $s = 0$, $F_{C,w,K}(0) \ge 0 = 1 + E_1'(0)$; for $s > 0$ and $\delta \in (0, s)$, $\rho_{C,w,K}(1 - F_{C,w,K}(s)) \le \delta^{-1}(\tilde E_{C,w,K}(s - \delta) - \tilde E_{C,w,K}(s))$ similarly yields $\liminf_{K \to \infty} F_{C,w,K}(s) \ge 1 + E_1'(\mu_c(w) s)$.

Choosing one such $w \in \mathcal{W}$, we see that $1 + E_1'(t) = \lim_{K \to \infty} F_{C,w,K}(t/\mu_c(w))$ takes values in $[0, 1]$ and is non-decreasing on $[0, \infty)$; by Lemma 6.4, $-1 \le E_1'(t) \le 0$, $E_1''(t) \ge 0$, and $0 < E_1(t) \le 1$ for all $t \ge 0$. Hence, for all $\mu_c \in [0, 1]$ and $s \ge 0$, $0 \le 1 - F_{\mathrm{BR}}(s; \mu_c) = e^{-\mu_r s}(\mu_r E_1(\mu_c s) - \mu_c E_1'(\mu_c s)) \le e^{-\mu_r s}$ (so $F_{\mathrm{BR}}(s; \mu_c) \in [0, 1]$) and $\partial_s F_{\mathrm{BR}}(s; \mu_c) = \partial_s^2 E_{\mathrm{BR}}(s; \mu_c) \ge 0$ (so $E_{\mathrm{BR}}(\cdot; \mu_c)$ is convex and $F_{\mathrm{BR}}(\cdot; \mu_c)$ is non-decreasing).

For every fixed $u \ge 0$, (37), (63), and dominated convergence give $\lim_{K \to \infty} \int_0^1 |\tilde E_{w,K}(u) - E_{\mathrm{BR}}(u; \mu_c(w))|\, dw = 0$. Fix $s > 0$ and $\delta \in (0, s)$. Then

$$
\frac{\tilde E_{w,K}(s) - \tilde E_{w,K}(s + \delta)}{\delta} - |1 - \rho_{w,K}|
\le 1 - F_{w,K}(s)
\le \frac{\tilde E_{w,K}(s - \delta) - \tilde E_{w,K}(s)}{\delta} + |1 - \rho_{w,K}|,
$$

while convexity of $E_{\mathrm{BR}}(\cdot; \mu_c(w))$ gives

$$
\frac{E_{\mathrm{BR}}(s; \mu_c(w)) - E_{\mathrm{BR}}(s + \delta; \mu_c(w))}{\delta}
\le 1 - F_{\mathrm{BR}}(s; \mu_c(w))
\le \frac{E_{\mathrm{BR}}(s - \delta; \mu_c(w)) - E_{\mathrm{BR}}(s; \mu_c(w))}{\delta}.
$$

Comparing the two two-sided bounds (using $|x - y| \le (B_0 - A_0) + |A - A_0| + |B - B_0|$ whenever $A \le x \le B$ and $A_0 \le y \le B_0$), integrating over $(0, 1)$, sending $K \to \infty$, and then sending $\delta \downarrow 0$ (by smoothness of $E_{\mathrm{BR}}$ on $[0, 2s] \times [0, 1]$) yields $\lim_{K \to \infty} \int_0^1 |F_{w,K}(s) - F_{\mathrm{BR}}(s; \mu_c(w))|\, dw = 0$ for every $s > 0$.

Now fix $\varepsilon \in (0, 1/4)$, $S > 0$, and $G \in \mathbb{Z}_{\ge 1}$, put $s_q := q S / G$ ($0 \le q \le G$), and set $L_S := \sup_{(s, \mu) \in [0, S] \times [0, 1]} \partial_s F_{\mathrm{BR}}(s; \mu) < \infty$. For $w \in [\varepsilon, 1 - \varepsilon]$, monotonicity of $F_{w,K}$ and $F_{\mathrm{BR}}(\cdot; \mu_c(w))$, together with $F_{w,K}(0) \ge 0 = F_{\mathrm{BR}}(0; \mu_c(w))$ and $1 - F_{\mathrm{BR}}(S; \mu_c(w)) \le e^{-\mu_r(1 - \varepsilon) S}$, yields (checking $[0, s_1]$, each $[s_{q-1}, s_q]$ for $2 \le q \le G$, and $(S, \infty)$)

$$
\sup_{s \ge 0} \bigl| F_{w,K}(s) - F_{\mathrm{BR}}(s; \mu_c(w)) \bigr|
\le 2 \sum_{q=1}^G \bigl| F_{w,K}(s_q) - F_{\mathrm{BR}}(s_q; \mu_c(w)) \bigr| + \frac{L_S S}{G} + e^{-\mu_r(1 - \varepsilon) S}.
$$

Bounding the supremum by $1$ on $(0, 1) \setminus [\varepsilon, 1 - \varepsilon]$, integrating over $(0, 1)$, and sending $K \to \infty$, then $G \to \infty$, then $S \to \infty$, and finally $\varepsilon \downarrow 0$ proves (39). Finally, choose a deterministic sequence $15 \le K_1 < K_2 < \cdots$ with $K_m \ge m$ and $\int_0^1 \sup_{s \ge 0} |F_{w, K_m}(s) - F_{\mathrm{BR}}(s; \mu_c(w))|\, dw \le 2^{-m}$. By Tonelli's theorem, $\sum_{m=1}^\infty \sup_{s \ge 0} |F_{w, K_m}(s) - F_{\mathrm{BR}}(s; \mu_c(w))| < \infty$ for Lebesgue-a.e. $w \in (0, 1)$, so $\lim_{m \to \infty} \sup_{s \ge 0} |F_{w, K_m}(s) - F_{\mathrm{BR}}(s; \mu_c(w))| = 0$ for Lebesgue-a.e. $w \in (0, 1)$. $\square$

---

## References

- **[BB07]** A. H. Barnett and T. Betcke, "Quantum mushroom billiards," *Chaos* 17(4), 043125 (2007), doi:10.1063/1.2816946, arXiv:nlin/0611059v2 (7 Sep 2007). Opened in the arXiv version (context and classical-dynamics record).
- **[Bun01]** L. A. Bunimovich, "Mushrooms and other billiards with divided phase space," *Chaos* 11(4), 802–808 (2001), doi:10.1063/1.1418763. Closed-access; only the Crossref abstract was inspected (full text not opened). Classical ergodicity of the full mushroom is taken from the problem specification and as recorded in [Gal14], [OLRY26], [BB07], and [LPB06].
- **[Dya22]** S. Dyatlov, "Around quantum ergodicity," *Ann. Math. Qué.* 46(1), 11–26 (2022), doi:10.1007/s40316-021-00165-7, arXiv:2103.08093v2 (19 May 2021). Opened in the arXiv version (context only).
- **[DZ13]** S. Dyatlov and M. Zworski, "Quantum ergodicity for restrictions to hypersurfaces," *Nonlinearity* 26(1), 35–52 (2013), doi:10.1088/0951-7715/26/1/35, arXiv:1204.0284v3 (17 Oct 2012). Opened in the arXiv version (used logically for (2.6), Lemma 2.2 (2.7), (A.1)–(A.3), Lemma A.1, and Lemma A.2).
- **[Gal14]** J. Galkowski, "Quantum ergodicity for a class of mixed systems," *J. Spectr. Theory* 4(1), 65–85 (2014), doi:10.4171/JST/62, arXiv:1209.2968v6 (19 Feb 2014). Opened in the arXiv version (context and classical-dynamics record; proofs not used logically).
- **[Gom17]** S. P. Gomes, "Quantum ergodicity in mixed and KAM Hamiltonian systems," PhD thesis, The Australian National University (2017), doi:10.48550/arxiv.1709.09919, arXiv:1709.09919v1 (28 Sep 2017). Opened in the arXiv version (unrefereed thesis; context only).
- **[Gom18]** S. P. Gomes, "Percival's conjecture for the Bunimovich mushroom billiard," *Nonlinearity* 31(9), 4108–4136 (2018), doi:10.1088/1361-6544/aa776f, arXiv:1504.07332v3 (28 Nov 2016). Opened in the arXiv version, together with the Crossref abstract of the published 2018 version (context only; proofs not used logically).
- **[Has10]** A. Hassell (with an appendix by A. Hassell and L. Hillairet), "Ergodic billiards that are not quantum unique ergodic," *Ann. of Math.* (2) 171(1), 605–618 (2010), doi:10.4007/annals.2010.171.605, arXiv:0807.0666v3 (4 Dec 2008). Opened in the arXiv version (context only; proofs not used logically).
- **[LPB06]** S. Lansel, M. A. Porter, and L. A. Bunimovich, "One-particle and few-particle billiards," *Chaos* 16, 013129 (2006), doi:10.1063/1.2147740, arXiv:nlin/0508037v2 (11 Oct 2005). Opened in the arXiv version (context and classical-dynamics record).
- **[OLRY26]** M. Orel, Č. Lozej, M. Robnik, and H. Yan, "Quantum chaos and semiclassical behavior in mushroom billiards I: Spectral statistics," *Phys. Rev. E* 113(4), 044217 (2026), doi:10.1103/9zkv-ht7l, arXiv:2507.13823v1 (18 Jul 2025). Opened in the arXiv version (context and classical-dynamics record).
