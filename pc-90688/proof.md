# Quantitative Rotational Invariance for Critical 3D Ising Energy (up to $\gamma = 9$, Near-Record Scales) and One- or Two-Energy Mixed Correlations on Angle/Cone Domains (Partial Result, PC-90688)

## 1. Setup, Main Results, and Scope

This manuscript proves a **partial result** for Physics Commons problem PC-90688 (3D Ising collection, block B3: quantitative rotational invariance of the critical 3D Ising scaling limit). Every proof is self-contained apart from four peer-reviewed theorems listed in Section 1.3 and standard textbook analysis. No unrefereed preprint, Monte Carlo estimate, or conformal-bootstrap input is used as a premise; all arguments adapted from accepted Physics Commons submissions or unrefereed preprints are re-proved in full and explicitly credited.

### 1.1. Model and conventions

Let $\mathbb{Z}^3$ carry the nearest-neighbor graph structure in which $x \sim y$ means $\|x - y\|_1 = 1$, and write $e_1 = (1,0,0)$, $e_2 = (0,1,0)$, $e_3 = (0,0,1)$. For $x \in \mathbb{R}^d$ we write $\|x\|_1 = \sum_i |x_i|$, $\|x\|_2 = (\sum_i x_i^2)^{1/2}$, and $\|x\|_\infty = \max_i |x_i|$; for $z \in \mathbb{C}^d$ we write $\|z\|_2 = (\sum_i |z_i|^2)^{1/2}$ and $\|z\|_\infty = \max_i |z_i|$. Let $O_h$ denote the group of $48$ signed permutations of the coordinates of $\mathbb{R}^3$, and let $D_4$ denote the group of $8$ signed permutations of $\mathbb{R}^2$. Let
$$
\mathcal{V}_{18} := \{\pm e_i : 1 \le i \le 3\} \cup \{\pm e_i \pm e_j : 1 \le i < j \le 3\}
$$
be the set of $18$ signed axial and face-diagonal lattice vectors.

For a finite subset $\Lambda \subset \mathbb{Z}^3$ and $\beta \ge 0$, the zero-field nearest-neighbor ferromagnetic Ising measure on $\Lambda$ with free boundary conditions (each unordered nearest-neighbor bond counted once) assigns to $\sigma \in \{-1, 1\}^\Lambda$ the probability proportional to
$$
\exp\!\left(\beta \sum_{\substack{\{x, y\} \subset \Lambda \\ \|x - y\|_1 = 1}} \sigma_x \sigma_y\right),
$$
with expectation $\langle \cdot \rangle_{\Lambda, \beta}$. By Griffiths' inequalities (Lemma 2.1), as $\Lambda \uparrow \mathbb{Z}^3$ along any exhaustion, $\langle \cdot \rangle_{\Lambda, \beta}$ converges weakly to the infinite-volume free-boundary Gibbs state $\langle \cdot \rangle_\beta$, which is invariant under lattice translations, $O_h$, and global spin flip $\sigma \mapsto -\sigma$. Let $\beta_c \in (0, \infty)$ be the critical inverse temperature defined by the onset of spontaneous plus-state magnetization, $\beta_c := \inf\{\beta > 0 : \langle \sigma_0 \rangle_\beta^+ > 0\}$. By Duminil-Copin and Tassion [DCT16, Theorem 2.1 and Proposition 2.2] (with correction [DCT18]) and Aizenman, Duminil-Copin, and Sidoravicius [ADCS15, Corollary 1.5 and Proposition B.1], $\beta_c$ coincides with the susceptibility threshold $\inf\{\beta \ge 0 : \sum_{x \in \mathbb{Z}^3} \langle \sigma_0 \sigma_x \rangle_\beta = \infty\}$, and at every $\beta \le \beta_c$ (including $\beta = \beta_c$) there is a unique infinite-volume Gibbs state, so $\langle \cdot \rangle_{\beta_c}$ equals the free-boundary limit and satisfies $\lim_{\beta \uparrow \beta_c} \langle F \rangle_\beta = \langle F \rangle_{\beta_c}$ for every local observable $F$. (Here $\beta_c > 0$ follows from $6\tanh\beta_c \ge 1$ via [DCT16, Section 2.2, item 4], and $\beta_c < \infty$ is classical; see [DCP25, Section 1, (1.3)].)

Following PC-90688, define for $x \in \mathbb{Z}^3$ the microscopic spin field and centered six-bond energy density
$$
\phi_\sigma(x) := \sigma_x, \qquad \phi_\varepsilon(x) := \sum_{y : \|y - x\|_1 = 1} \big(\sigma_x \sigma_y - \langle \sigma_x \sigma_y \rangle_{\beta_c}\big).
$$
Write $G_\beta(x) := \langle \sigma_0 \sigma_x \rangle_\beta$, $g_\beta(m) := G_\beta(m e_1)$, $G_\sigma(x) := G_{\beta_c}(x)$, $G_\varepsilon(x) := \langle \phi_\varepsilon(0)\,\phi_\varepsilon(x) \rangle_{\beta_c}$, and for integers $R \ge 0$,
$$
g_\sigma(R) := G_\sigma(R e_1) = \langle \phi_\sigma(0)\,\phi_\sigma(R e_1) \rangle_{\beta_c}, \qquad g_\varepsilon(R) := G_\varepsilon(R e_1) = \langle \phi_\varepsilon(0)\,\phi_\varepsilon(R e_1) \rangle_{\beta_c}.
$$
Because $R e_1$ lies in $\mathbb{Z}^3$, the scale parameter $R$ ranges over positive integers (specifically $R \ge 4$, where $g_\varepsilon(R) > 0$ and $g_\sigma(R) > 0$ hold by Proposition 1.3 and Theorem 1.4). For integers $R \ge 1$, write $\Lambda_R := [-R, R]^3 \cap \mathbb{Z}^3$ and $\chi_R(\beta) := \sum_{x \in \Lambda_R} G_\beta(x)$, with $\chi_R := \chi_R(\beta_c)$. For a vector $v \in \mathbb{R}^3$, $\lfloor v \rfloor := (\lfloor v_1 \rfloor, \lfloor v_2 \rfloor, \lfloor v_3 \rfloor) \in \mathbb{Z}^3$ denotes coordinatewise floor, and for $u = (u_1, \dots, u_n) \in (\mathbb{R}^3)^n$ and $O \in O(3)$ we set $x_i(R, O) := \lfloor R O u_i \rfloor$.

For any $v \in \mathcal{V}_{18}$ and $h \in \frac{1}{2}\mathbb{Z}$ with $2h \in (v \cdot v)\mathbb{Z}$ when $v \cdot v = 2$ (that is, $h \in \frac{1}{2}\mathbb{Z}$ for axial $v$ and $h \in \mathbb{Z}$ for face-diagonal $v$), define the orthogonal lattice reflection across the hyperplane $\{x \in \mathbb{R}^3 : x \cdot v = h\}$ by
$$
\vartheta_{v, h}(x) := x + \frac{2(h - x \cdot v)}{v \cdot v}\, v \in \mathbb{Z}^3.
$$
We say that a bounded, real-valued, $O_h$-invariant function $G : \mathbb{Z}^3 \to \mathbb{R}$ is a **delayed reflection-positive (delayed-RP) kernel** (with delay $2$) if for every finite subset $S \subset \{x \in \mathbb{Z}^3 : x \cdot v \ge 2\}$ and every $c : S \to \mathbb{C}$,
$$
\sum_{x, y \in S} \overline{c_x}\, c_y\, G\big(x - \vartheta_{v, h}(y)\big) \ge 0
$$
holds for: (i) every $v \in \mathcal{V}_{18}$ with $h = 0$ (axial and face-diagonal site mirrors), and (ii) every axial $v \in \{\pm e_1, \pm e_2, \pm e_3\}$ with $h = -1/2$ (axial bond mirrors). Note that by translation invariance, the condition for $v$ axial and $h = -1/2$ on $x \cdot v \ge 2$ is equivalent to $h = 1/2$ on $x \cdot v \ge 3$, and for $v$ face-diagonal ($v \cdot v = 2$) the condition for $h = 0$ on $x \cdot v \ge 2$ implies the condition for $h = -1$ on $x \cdot v \ge 1$ (since $v$ is primitive, picking $w \in \mathbb{Z}^3$ with $w \cdot v = 1$ gives $(x + w) - \vartheta_{v, 0}(y + w) = x - \vartheta_{v, -1}(y)$). By Lemma 2.3, both $G_\sigma$ and $G_\varepsilon$ are delayed-RP kernels, and for any delayed-RP kernel $G$ with $g(m) := G(m e_1)$, the sequence $(g(m))_{m \ge 4}$ is nonnegative and nonincreasing with $|G(x)| \le g(\|x\|_\infty)$ for $\|x\|_\infty \ge 4$.

For $\gamma \ge 0$ and integers $R \ge 4$, define the running envelope and, for $\tau > 0$, the near-record scale set and its logarithmic density (for $G_\varepsilon$, and analogously $B_R^{(\gamma)}(G) := \max_{4 \le m \le R} m^\gamma G(m e_1)$ for a general delayed-RP kernel $G$):
$$
B_R^{(\gamma)} := \max_{4 \le m \le R} m^\gamma g_\varepsilon(m), \qquad \mathcal{E}_{\gamma, \tau} := \big\{R \in \mathbb{Z}_{\ge 4} : B_R^{(\gamma)} \le R^\tau R^\gamma g_\varepsilon(R)\big\},
$$
$$
D_{\gamma, \tau}(X) := \frac{1}{\log X} \sum_{\substack{4 \le R \le X \\ R \in \mathcal{E}_{\gamma, \tau}}} \frac{1}{R} \qquad (X \ge 4).
$$
Notice that whenever $0 \le \gamma \le \gamma'$, one has $R^{-\gamma'} B_R^{(\gamma')}(G) \le R^{-\gamma} B_R^{(\gamma)}(G)$ for all $R \ge 4$. Throughout, $\log$ denotes the natural logarithm, and $C, c > 0$ denote finite positive constants whose dependencies are stated explicitly (in the Ising results they may depend on $\beta_c$, which is a fixed universal constant of the 3D model, and never on $R$, $u$, or $O$).

### 1.2. Main results

**Theorem 1.1 (Two-point rotational anisotropy up to $\gamma = 9$).** *Let $G : \mathbb{Z}^3 \to \mathbb{R}$ be a delayed-RP kernel, and fix $0 < c_1 \le C_1 < \infty$ and $A_0 \ge 0$.*

*(a) For every $\gamma \in [5, 9)$, put $\epsilon := 9 - \gamma \in (0, 4]$ and*
$$
\delta_{\mathrm{env}}(\epsilon) := \frac{23\,\epsilon}{500(8 + \epsilon)}.
$$
*There exists $C = C(\gamma, c_1, C_1, A_0) < \infty$ (independent of $G$) such that for all integers $R \ge 4$ and all $x, y \in \mathbb{Z}^3$ satisfying $c_1 R \le \|x\|_2, \|y\|_2 \le C_1 R$, $\|x\|_\infty, \|y\|_\infty \ge 4$, and $\big|\|x\|_2 - \|y\|_2\big| \le A_0$,*
$$
|G(x) - G(y)| \le C\, R^{-\delta_{\mathrm{env}}(\epsilon)}\, R^{-\gamma} B_R^{(\gamma)}(G).
$$

*(b) For every $\gamma \in [0, 5)$ and every $0 < \delta < \min\!\big(\frac{1}{6}, \frac{5 - \gamma}{12}\big)$, there exists $C = C(\gamma, \delta, c_1, C_1, A_0) < \infty$ (independent of $G$) such that for all integers $R \ge 4$ and all $x, y \in \mathbb{Z}^3$ satisfying $c_1 R \le \|x\|_2, \|y\|_2 \le C_1 R$ and $\big|\|x\|_2 - \|y\|_2\big| \le A_0$,*
$$
|G(x) - G(y)| \le C\, R^{-\delta}\, R^{-\gamma}\big(B_R^{(\gamma)}(G) + \|G\|_\infty\big).
$$
*In particular, both (a) and (b) apply to $G = G_\varepsilon$, where $\|G_\varepsilon\|_\infty \le 144 \le C_0 B_R^{(\gamma)}$ since $g_\varepsilon(4) > 0$.*

The threshold $\gamma = 9$ in Theorem 1.1(a) is sharp within the class of delayed-RP kernels on $\mathbb{Z}^3$, even when strict positivity and positive definiteness are additionally imposed. (Note that the counterexample below is constructed from a mollified three-dimensional continuum Gaussian free field covariance, not from the critical Ising model, and satisfies reflection positivity on strictly separated half-spaces $x \cdot v \ge 1$; sites lying on a site mirror $x \cdot v = 0$ are excluded because the radius-$1/4$ mollifier crosses the mirror.)

**Proposition 1.2 (Sharpness of $\gamma = 9$ for delayed-RP kernels).** *There exists a bounded, strictly positive, $O_h$-invariant, positive-definite kernel $G_* : \mathbb{Z}^3 \to (0, \infty)$ that satisfies reflection positivity on $\{x \in \mathbb{Z}^3 : x \cdot v \ge 1\}$ across every site mirror $x \cdot v = 0$ ($v \in \mathcal{V}_{18}$) and every axial bond mirror $x \cdot v = 1/2$ ($v = \pm e_i$)—and hence is a delayed-RP kernel—such that $G_*(m e_1) = 9 m^{-9}$ for every integer $m \ge 1$, $R^{-\gamma} B_R^{(\gamma)}(G_*) = G_*(R e_1)$ for every $\gamma \ge 9$ and $R \ge 4$, and for every integer $k \ge 1$, setting $x = (5k, 0, 0)$ and $y = (3k, 4k, 0)$ (so $\|x\|_2 = \|y\|_2 = 5k$),*
$$
\frac{G_*(x) - G_*(y)}{G_*(5k e_1)} = \frac{6048}{78125}.
$$
*In particular, no bound of the form $|G(x) - G(y)| = o(R^{-\gamma} B_R^{(\gamma)}(G))$ holds for all delayed-RP kernels at any $\gamma \ge 9$, and $G_*(m R e_1)/G_*(R e_1) = m^{-9}$ for all integers $m, R \ge 1$.*

**Proposition 1.3 (Critical spin scale bounds).** *At $\beta = \beta_c$, there exist constants $0 < c \le C < \infty$ such that for all integers $1 \le r \le R$,*
$$
g_\sigma(R) \ge c\, R^{-3/2}, \qquad c\, R^3 g_\sigma(R) \le \chi_R \le C\, R^3 g_\sigma(R), \qquad c\left(\frac{r}{R}\right)^2 \le \frac{g_\sigma(R)}{g_\sigma(r)} \le C\,\frac{r}{R}.
$$
*In particular, $c (1 + \|x\|_\infty)^{-3/2} \le G_\sigma(x) \le C (1 + \|x\|_\infty)^{-1}$ for all $x \in \mathbb{Z}^3$ (after adjusting $c, C$).*

**Theorem 1.4 (Critical energy scale bounds and logarithmic densities).** *At $\beta = \beta_c$:*

*(a) There exist constants $0 < c \le C < \infty$ such that for every integer $R \ge 4$,*
$$
c\, R^{-5} \le g_\varepsilon(R) \le C\, R^{-2}.
$$

*(b) One has*
$$
\limsup_{R \to \infty} R^4 (\log R)^2 g_\varepsilon(R) > 0.
$$

*(c) For every $\gamma > 4$ and every $\tau > 0$,*
$$
\limsup_{X \to \infty} D_{\gamma, \tau}(X) \ge \frac{\gamma - 4}{\gamma - 1},
$$
*and for every $\gamma > 5$ and every $\tau > 0$,*
$$
\liminf_{X \to \infty} D_{\gamma, \tau}(X) \ge \frac{\gamma - 5}{\gamma - 1}.
$$

Combining Theorem 1.1 and Theorem 1.4 gives the normalized two-point energy bound of PC-90688 on $\mathcal{E}_{\gamma, \tau}$, as well as two conditional all-scale reductions.

**Corollary 1.5 (Normalized $n = 2$ energy rotational invariance).** *Fix any nonempty compact set $K \subset (\mathbb{R}^3)^2$ with $\min_{u \in K} \|u_1 - u_2\|_2 \ge c_0 > 0$ and $\max_{u \in K} \max(\|u_1\|_2, \|u_2\|_2) \le C_0$.*

*(a) (Near-record scales.) For every $\gamma \in [5, 9)$, put $\epsilon := 9 - \gamma \in (0, 4]$, $\delta_2(\epsilon) := \frac{\epsilon}{22(8 + \epsilon)}$, and $\tau_2(\epsilon) := \frac{\epsilon}{2000(8 + \epsilon)}$. There exists $C = C(\gamma, c_0, C_0) < \infty$ such that for all $R \in \mathcal{E}_{\gamma, \tau_2(\epsilon)}$, uniformly over $u \in K$ and $O \in O(3)$ (in particular $O \in SO(3)$),*
$$
\left|\frac{\langle \phi_\varepsilon(x_1(R, O))\,\phi_\varepsilon(x_2(R, O)) \rangle_{\beta_c} - \langle \phi_\varepsilon(x_1(R, I))\,\phi_\varepsilon(x_2(R, I)) \rangle_{\beta_c}}{g_\varepsilon(R)}\right| \le C\, R^{-\delta_2(\epsilon)}.
$$
*More generally, for any $0 < \tau < \delta_{\mathrm{env}}(\epsilon)$ the exponent $\delta_{\mathrm{env}}(\epsilon) - \tau$ holds on $\mathcal{E}_{\gamma, \tau}$. For $\gamma \in (4, 5)$ and any $0 < \delta < \frac{5 - \gamma}{12}$, putting $\tau := \frac{1}{2}\big(\frac{5 - \gamma}{12} - \delta\big)$, the same bound holds with exponent $\delta$ on $\mathcal{E}_{\gamma, \tau}$ (which has upper logarithmic density at least $\frac{\gamma - 4}{\gamma - 1}$).*

*(b) (Conditional reduction: reverse doubling.) Assume that there exists a single integer $m \ge 2$ such that $\lambda_* := \liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R) > m^{-9}$. Then for every $\gamma \in (0, 9)$ with $m^{-\gamma} < \lambda_*$, there exists $C_m < \infty$ such that $B_R^{(\gamma)} \le C_m R^\gamma g_\varepsilon(R)$ for all integers $R \ge 4$. Consequently, the normalized bound in (a) holds for all integers $R \ge 4$ with exponent $\delta_{\mathrm{env}}(9 - \gamma)$ when $\gamma \in [5, 9)$, and with every $0 < \delta < \min\!\big(\frac{1}{6}, \frac{5 - \gamma}{12}\big)$ when $\gamma \in (0, 5)$.*

*(c) (Conditional reduction: existence of a logarithmic exponent.) Assume that the limit $-\kappa := \lim_{R \to \infty} \frac{\log g_\varepsilon(R)}{\log R}$ exists in $[-\infty, \infty]$. Then $2 \le \kappa \le 4$, and for every $0 < \delta < \min\!\big(\frac{1}{6}, \frac{5 - \kappa}{12}\big)$—in particular for every $0 < \delta < \frac{1}{12}$—the normalized bound in (a) holds for all integers $R \ge 4$ (with $C = C(\delta, c_0, C_0)$).*

Representative values of Corollary 1.5(a) and Theorem 1.4(c) are summarized below (for comparison, the prior accepted result [Dam26, density.md (D1)–(D2)] on PC-90688 gives exponent $1/4000000$ at $\gamma = 15/2$ with lower logarithmic density at least $49/143$ and upper logarithmic density at least $5/13$).

| $\gamma$ | $\epsilon = 9 - \gamma$ | Exponent on $\mathcal{E}_{\gamma, \tau}$ | Lower log density bound | Upper log density bound |
| --- | --- | --- | --- | --- |
| $9/2$ | $9/2$ | any $\delta < 1/24$ (e.g. $1/25$) | none proved | $1/7$ |
| $5$ | $4$ | $1/66$ | $0$ (trivial) | $1/4$ |
| $7$ | $2$ | $1/110$ | $1/3$ | $1/2$ |
| $15/2$ | $3/2$ | $3/418$ | $5/13$ | $7/13$ |
| $8$ | $1$ | $1/198$ | $3/7$ | $4/7$ |
| $17/2$ | $1/2$ | $1/374$ | $7/15$ | $3/5$ |
| $89/10$ | $1/10$ | $1/1782$ | $39/79$ | $49/79$ |
| $9 - \epsilon$ ($\epsilon \downarrow 0$) | $\epsilon \downarrow 0$ | $\epsilon / (22(8 + \epsilon))$ | $(4 - \epsilon)/(8 - \epsilon) \to 1/2$ | $(5 - \epsilon)/(8 - \epsilon) \to 5/8$ |

*Remark on [Goe26].* The unrefereed preprint [Goe26, Theorem 1.1] asserts that critical nearest-neighbor bond covariances separated by distance $n$ behave as $n^{-2E + o(1)}$ with $1 < E < 2.71$, uniformly in positions and orientations, which (summing the $36$ nonnegative bond pairs in $G_\varepsilon$) would verify the hypothesis of Corollary 1.5(c) and Corollary 1.7(b) below. We have not independently verified [Goe26] or its inputs, and it is never used as a premise in this manuscript.

Next we state our quantitative higher-point result for tuples containing one or two energy insertions.

**Theorem 1.6 (Higher-point energy-containing correlations).**

*(a) (Odd number of spins.) For every $n \ge 2$ and every $\alpha \in \{\sigma, \varepsilon\}^n$ containing an odd number of $\sigma$ labels, $\langle \prod_{i=1}^n \phi_{\alpha_i}(x_i) \rangle_{\beta_c} = 0$ for all $(x_1, \dots, x_n) \in (\mathbb{Z}^3)^n$, so the normalized rotation difference in PC-90688 is identically $0$ for all integers $R \ge 4$.*

*(b) (One or two energy insertions and $2k$ spins.) Let $n \ge 3$, let $\alpha \in \{\sigma, \varepsilon\}^n$ contain $\nu \in \{1, 2\}$ energy labels and $2k = n - \nu$ spin labels ($k \ge 1$), and fix $\gamma \in [5, 9)$ with $\epsilon := 9 - \gamma \in (0, 4]$. Fix $c_0, C_0, \eta > 0$ and let $K \subset (\mathbb{R}^3)^n$ be a compact set such that every $u = (u_1, \dots, u_n) \in K$ satisfies $\min_{1 \le i < j \le n} \|u_i - u_j\|_2 \ge c_0$, $\max_{1 \le i \le n} \|u_i\|_2 \le C_0$, and the applicable $O(3)$-invariant geometric condition below:*

- *(i) If $\nu = 1$ and $n = 3$, with energy index $i_1$ and spin indices $j, \ell$ (angle at $u_{i_1}$ strictly below $\arccos(-1/\sqrt{3})$):*

$$
\frac{(u_j - u_{i_1}) \cdot (u_\ell - u_{i_1})}{\|u_j - u_{i_1}\|_2\,\|u_\ell - u_{i_1}\|_2} \ge -\frac{1}{\sqrt{3}} + \eta.
$$

- *(ii) If $\nu = 1$ and $n = 2k + 1 \ge 5$, with energy index $i_1$ (cone of half-angle strictly below $\arccos(1/\sqrt{3})$): there exists $w \in S^2$ (possibly depending on $u$) such that for all $j \ne i_1$,*

$$
\frac{u_j - u_{i_1}}{\|u_j - u_{i_1}\|_2} \cdot w \ge \frac{1}{\sqrt{3}} + \eta.
$$

- *(iii) If $\nu = 2$ and $n = 2k + 2 \ge 4$, with energy indices $i_1, i_2$ (opposite cones of half-angle strictly below $\pi/6$): there exists $w \in S^2$ (possibly depending on $u$, and up to swapping $i_1$ and $i_2$) such that for all $j \notin \{i_1, i_2\}$,*

$$
\frac{u_j - u_{i_1}}{\|u_j - u_{i_1}\|_2} \cdot w \ge \frac{\sqrt{3}}{2} + \eta \qquad \text{and} \qquad \frac{u_{i_2} - u_j}{\|u_{i_2} - u_j\|_2} \cdot w \ge \frac{\sqrt{3}}{2} + \eta.
$$

*Define the explicit positive exponent*
$$
\delta_n(\epsilon; c_0, C_0, \eta) := \epsilon \cdot 2^{-82 - 11 n} \cdot 5^{-L}, \qquad L := \left\lceil 2^{130 n^3}\,\frac{\max(C_0, 1) + n}{\min(c_0, 1)\,\min(\eta, 1/10)} \right\rceil.
$$
*Then there exists $C = C(n, \gamma, c_0, C_0, \eta) < \infty$ such that for all integers $R \ge 4$, uniformly over $u \in K$ and $O \in O(3)$ (in particular $O \in SO(3)$),*
$$
\left|\left\langle \prod_{i=1}^n \phi_{\alpha_i}(x_i(R, O)) \right\rangle_{\beta_c} - \left\langle \prod_{i=1}^n \phi_{\alpha_i}(x_i(R, I)) \right\rangle_{\beta_c}\right| \le C\, R^{-2\delta_n(\epsilon; c_0, C_0, \eta)}\, \big(R^{-\gamma} B_R^{(\gamma)}\big)^{\nu/2}\, g_\sigma(R)^k.
$$
*In particular, for every $R \in \mathcal{E}_{\gamma, \delta_n(\epsilon; c_0, C_0, \eta)}$ (whose logarithmic densities satisfy Theorem 1.4(c)), uniformly over $u \in K$ and $O \in O(3)$,*
$$
\left|\frac{\langle \prod_{i=1}^n \phi_{\alpha_i}(x_i(R, O)) \rangle_{\beta_c} - \langle \prod_{i=1}^n \phi_{\alpha_i}(x_i(R, I)) \rangle_{\beta_c}}{\prod_{i=1}^n g_{\alpha_i}(R)^{1/2}}\right| \le C\, R^{-\delta_n(\epsilon; c_0, C_0, \eta)}.
$$

**Corollary 1.7 (Conditional all-scale $n \ge 3$ bounds).** *Under the hypotheses of Theorem 1.6(b):*

*(a) If $\liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R) > m^{-9}$ for some integer $m \ge 2$, choose $\gamma \in [5, 9)$ with $m^{-\gamma} < \liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R)$. Then the normalized bound of Theorem 1.6(b) holds for all integers $R \ge 4$ with exponent $2\delta_n(9 - \gamma; c_0, C_0, \eta)$.*

*(b) If $\lim_{R \to \infty} \frac{\log g_\varepsilon(R)}{\log R}$ exists in $[-\infty, \infty]$, then the normalized bound of Theorem 1.6(b) holds for all integers $R \ge 4$ with exponent $\delta_n(4; c_0, C_0, \eta)$.*

*Scope and what remains open.* This manuscript does **not** prove the full statement of PC-90688. Specifically, three parts remain open: (1) removing the near-record scale restriction $R \in \mathcal{E}_{\gamma, \tau}$ without an extra hypothesis on $g_\varepsilon$ (by Corollary 1.5(b) and Corollary 1.7(a), proving $\liminf_{R \to \infty} g_\varepsilon(m R)/g_\varepsilon(R) > m^{-9}$ for a single integer $m \ge 2$ would suffice for all-large-$R$ bounds in our regimes); (2) removing the angle/cone restrictions (i)–(iii) in Theorem 1.6(b) (which ensure that every $O(3)$-rotate of $u$ admits a separating lattice mirror keeping $\phi_\varepsilon$ at the outer ends, and note that $\delta_n$ is deliberately unoptimized and depends on $c_0, C_0, \eta$); and (3) treating tuples with $\nu \ge 3$ energy insertions (and an even number of spins), where bounding an interior $\phi_\varepsilon$ insertion in units of $g_\varepsilon(R)^{1/2}$ requires an energy-sector analogue of Wick domination or a multi-energy operator-norm bound not proved here. Also note that for $n = 2$ and $\gamma \in [5, 9)$ the exponent $\delta_2(\epsilon)$ is independent of $K$, whereas for $n \ge 3$ the exponent $\delta_n$ depends on $(n, \epsilon, c_0, C_0, \eta)$.

### 1.3. External peer-reviewed premises

Only the following four peer-reviewed statistical-mechanics results are invoked as external premises (together with standard real, complex, Fourier, and functional analysis, such as the spectral theorem for bounded self-adjoint operators, Morera's theorem, Cauchy's integral formula, the subharmonic maximum principle, Poisson summation, and the spherical mean-value property of harmonic functions):

1. **Continuity and uniqueness of the critical Gibbs state:** [ADCS15, Corollary 1.5 and Proposition B.1] (for the nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$, $\langle \sigma_0 \rangle_{\beta_c}^+ = 0$, the Gibbs state is unique for all $\beta \le \beta_c$, and $\langle \cdot \rangle_\beta \to \langle \cdot \rangle_{\beta_c}$ as $\beta \uparrow \beta_c$).
2. **Sharpness of the phase transition and subcritical exponential decay:** [DCT16, Theorem 2.1, Section 2.2 item 4, and Proposition 2.2] (with publisher correction [DCT18]; for every $\beta < \beta_c$ there exists $c(\beta) > 0$ with $\langle \sigma_0 \sigma_x \rangle_\beta^+ \le e^{-c(\beta)\|x\|_1}$, and at $\beta_c$ one has $\sum_{x \in S, y \notin S, x \sim y} \tanh(\beta_c) \langle \sigma_0 \sigma_x \rangle_{S, \beta_c} \ge 1$ for every finite $S \ni 0$, hence $\sum_x \langle \sigma_0 \sigma_x \rangle_{\beta_c}^+ = \infty$ and $\beta_c > 0$).
3. **Maximization of spin-spin covariance at zero external field:** [DSS23, Corollary 1.3, (1.4)] (on any finite ferromagnetic Ising graph and for any real external field $g : V \to \mathbb{R}$ and $u, v \in V$, $\langle \sigma_u \sigma_v \rangle_g - \langle \sigma_u \rangle_g \langle \sigma_v \rangle_g \le \langle \sigma_u \sigma_v \rangle_0$).
4. **Reflected-current critical inequality and $\beta_c < \infty$:** [DCP25, Section 1 (1.3) and Theorem 1.2, (1.12)] (for $d = 3$, $\beta_c \in (0, \infty)$, and there exist $c_0, N_0 > 0$ such that for all $\beta \le \beta_c$ and $N_0 \le n \le L(\beta)$, $\beta \sum_{x, y \in \Lambda_n, y \sim x} (\langle \sigma_0 \sigma_x \rangle_\beta - \langle \sigma_0 \sigma_{\mathcal{R}_n(x)} \rangle_\beta) \langle \sigma_y \sigma_{\mathcal{R}_n(y)} \rangle_\beta \ge c_0$; note that [DCP25, Definition 2.1, (2.2)] uses the same unordered-bond convention as ours, and $L(\beta_c) = \infty$ follows directly from premise 2 since $\beta_c \ge \tanh \beta_c$).

In particular, Messager–Miracle-Sole monotonicity (Lemma 2.4), the sliding-scale infrared bound (Lemma 3.1, originally [ADC21, Theorem 5.6]; see also the separate corrigendum [ADC24], noting that Crossref `filter=updates:` returns $0$ for `10.4007/annals.2021.194.1.3`), and the deduction of [DCP25, Theorem 1.3] from [DCP25, Theorem 1.2] (Lemma 3.3) are all proved in full here, so [ADC21] and [ADC24] are cited for attribution and disclosure rather than used as external premises.

### 1.4. Prior-art comparison table

Every numbered theorem, proposition, corollary, and lemma in this manuscript is classified below against the closest prior work.

| Result | Classification | Closest prior work and exact relation |
| --- | --- | --- |
| Theorem 1.1(a) | generalization/refinement | [Dam26, density.md (D1)] ($\gamma = 8 - \epsilon$, rate $2 \cdot 10^{-6}\epsilon^2$ up to $\log(2R)$); [Hos26] (2D $\mathbb{Z}^2$ qualitative $a < 8$, no rate); [Qiu26a, Theorem A]. Raises 3D threshold from $8$ to $9$ with linear-in-$\epsilon$ rate $23\epsilon/(500(8+\epsilon))$. |
| Theorem 1.1(b) | generalization/refinement | [Yu26, (1)] ($\delta < 1/6$ in $X_R/R^3$ units); [Dam26, proof.md (I)] ($\gamma = 11/2$, rate $2 \cdot 10^{-6}$ up to $\log(2R)$). Gives every $\delta < \min(1/6, (5-\gamma)/12)$ in $R^{-\gamma}(B_R^{(\gamma)} + \lVert G \rVert_\infty)$ units via 2D $x_3$-smearing and $K_0$ multiplier. |
| Proposition 1.2 | new | 3D counterpart of the 2D $a \ge 8$ failure announced in [Hos26]; explicit strictly positive, positive-definite delayed-RP kernel on $\mathbb{Z}^3$ refuting $\gamma \ge 9$ with ratio $6048/78125$ on $(5k,0,0)$ vs $(3k,4k,0)$. |
| Proposition 1.3 | independent re-derivation / rigorous certification of known result | [Shm26, Theorem 16] ($g_\sigma(R) \ge c R^{-3/2}$); [Hua26a, Proposition 7.1, Corollary 7.2]; [Hua26b, Theorem 3.2, (3.9)]; [ADC21, Theorem 5.6]; [DCP25, Theorems 1.2–1.3]. Re-proved in full with quadratic iteration for $g_\sigma(R) \asymp \chi_R/R^3$ and $c(r/R)^2 \le g_\sigma(R)/g_\sigma(r) \le C(r/R)$. |
| Theorem 1.4(a) | generalization/refinement | [Dam26, density.md Section 1 and Section 2, (D8)] ($c R^{-6} \le g_\varepsilon(R) \le C R^{-2}$). Combines (D8) with Proposition 1.3 to raise the pointwise lower bound to $c R^{-5}$. |
| Theorem 1.4(b) | new | Improves [Dam26, proof.md (VIII)] ($\limsup R^5 g_\varepsilon(R) > 0$) to $\limsup R^4 (\log R)^2 g_\varepsilon(R) > 0$ via a 1D-segment average of Lemma 2.2 on good bubble scales. |
| Theorem 1.4(c) | generalization/refinement | [Dam26, density.md (D2)] (lower $(\gamma-4)^2/((\gamma-2)(\gamma-1)) \to 8/21$, upper $(\gamma-5)/(\gamma-1) \to 3/7$ for $\gamma < 8$). Raises bounds to $(\gamma-5)/(\gamma-1) \to 1/2$ and $(\gamma-4)/(\gamma-1) \to 5/8$ as $\gamma \uparrow 9$. |
| Corollary 1.5 | generalization/refinement | [Dam26, proof.md (II), Section 3; density.md (D1)–(D2)] ($1/4000000$ at $\gamma = 15/2$; $1/1000000$ if $\log g_\varepsilon(R)/\log R$ converges); [Hos26] (2D $m^{-8}$ condition). Gives $m^{-9}$ reverse-doubling criterion, $2 \le \kappa \le 4$, and every $\delta < 1/12$ under exponent existence. |
| Theorem 1.6(a) | restatement of known/textbook result | Global spin-flip symmetry $\sigma \mapsto -\sigma$ of the zero-field Ising measure. |
| Theorem 1.6(b) | new | Prior higher-point results treat pure-spin tuples only: [Qiu26b, Theorem 1.2, (25)] (qualitative), [Wan26, Theorem D, (14.1)] (qualitative), [Hua26b, Theorem 6.2] (non-explicit rate, unrefereed). Gives a quantitative explicit-exponent bound for $\nu \in \{1, 2\}$ energy-containing $n$-point tuples in $g_\alpha(R)^{1/2}$ normalization, on the stated angle/cone domains and scale sets. |
| Corollary 1.7 | new | Conditional all-scale specialization of Theorem 1.6(b) under Corollary 1.5(b) or (c). |
| Lemma 2.1 | restatement of known/textbook result | [Gri67a], [Gri67b], [GHS70], [Leb74], [New75], [Aiz82]; four-spin lower bound as in [Dam26, proof.md (VII)]; Hafnian pairing bound as in [Hua26b, Section 6.1]. |
| Lemma 2.2 | independent re-derivation / rigorous certification of known result | [Sim80], [Lie80] (Lieb's inequality); [AG83] and [FFS92, Theorem 12.5(a), (12.32)] (Aizenman–Graham inequality, specialized to $x_1 = x_2 = 0$ with $(\tanh \beta_c)^{-1}$ prefactor). |
| Lemma 2.3 | restatement of known/textbook result | Classical lattice reflection positivity and OS reconstruction (cf. [FSS76], [Yu26, Section 3], [Dam26, proof.md Section 1], [Qiu26b, Section 6]). |
| Lemma 2.4 | restatement of known/textbook result | [MMS77]; [ADC21, Proposition 5.1, (5.3)]. Proved directly via a diagonal reflection-parity decomposition. |
| Lemma 2.5 | generalization/refinement | [Hua26b, Theorem 6.1, (6.4)–(6.6)]. Replaces finite-width cylinders and strict $\eta > 0$ summability by infinite-volume symmetric multi-spin slab operators and spectral truncation at $m = R$. |
| Lemma 3.1 | independent re-derivation / rigorous certification of known result | [ADC21, Propositions 5.3–5.4, Corollary 5.5, Theorem 5.6, (5.24)]; high-frequency bound adapts [Yu26, Section 4] to avoid invoking [FSS76]. |
| Lemma 3.2 | independent re-derivation / rigorous certification of known result | [Shm26, Lemmas 14–15]; [Hua26a, Proposition 7.1 and Corollary 7.2], using [DSS23, Corollary 1.3]. |
| Lemma 3.3 | independent re-derivation / rigorous certification of known result | [DCP25, Theorem 1.3, (1.13)], with the transverse quadratic-form gradient step of [Dam26, proof.md Section 2]. |
| Lemma 3.4 | independent re-derivation / rigorous certification of known result | [Dam26, proof.md (VII)–(VIII) and density.md (D3), (D5)–(D8)]. |
| Lemma 3.5 | generalization/refinement | [Dam26, density.md Section 2.2] (block counting for $\mathcal{E}_{\gamma, \tau}$ with arbitrary $\tau > 0$), plus the $m^{-\gamma}$ reverse-doubling implication (cf. [Hos26]). |
| Lemma 4.1 | restatement of known/textbook result | Standard harmonic measure and Lagrange interpolation; formulated as in [Yu26, Section 5] and [Hua26b, Section 3.4, Lemma 3.7]. |
| Lemma 4.2 | generalization/refinement | [Qiu26b, Section 6, (28)] (lattice Fourier–Newton analyticity), extended to unimodular mirror bases in $d \in \{2, 3\}$ with explicit closed-form radii and [Hua26b, Lemma 3.8] pigeonhole tie-breaking. |
| Lemma 4.3 | new | Transfers Lemma 4.2 from $4k$-spin correlations to one-energy $(\varepsilon, \sigma^{2k})$ correlations across a single separating mirror via OS Cauchy–Schwarz. |
| Lemma 4.4 | generalization/refinement | [Hua26b, Lemma 3.6]. Uses shifted asymmetric intervals $[-D_0, 2S - D_0]$, Chebyshev–Laurent truncation, and independent-degree geometric-mean bounds to obtain strip height $h_0 = 7/20$. |
| Lemma 5.1 | generalization/refinement | Reduces 3D delayed-RP kernels to 2D via real cosine/sine $x_3$-smearing (gaining one power of decay from $\gamma$ to $\gamma - 1$); two-plane 3D reduction as in [Dam26, angles.md Section 4.1]. |
| Lemma 5.2 | generalization/refinement | [Hua26b, Section 6.2.1, (6.7)–(6.8)], extended to the two-parameter weight $\psi_{B, \beta_0, \mu}$ and multi-chart contour shifting along $[-L_0, L_0]$. |
| Lemma 5.3 | new | Adapts the two-step branches of [Hua26b, Sections 6.2.2–6.2.4] to planar delayed-RP kernels with $\gamma - 1 < 8$ and eliminates the $m = \pm 4$ harmonic using positivity at both $iH$ and $\pi/4 + iH$. |
| Lemma 5.4 | generalization/refinement | [Yu26, Sections 3, 5–7] and [Qiu26a, Section 4] combined with the massive-multiplier idea of [Dam26, proof.md Section 1], using the 2D kernel $K_0$ and subtracted $T(p) = S(p) - S(0)$ for $0 < a < 2$. |
| Lemma 6.1 | generalization/refinement | [Hua26b, Lemmas 6.4–6.5], adapted to height-indexed slab-truncated branches $A_{\gamma, Y_0}$ in infinite volume with optional $x_3$-smeared $\phi_\varepsilon$ endpoints. |
| Lemma 6.2 | independent re-derivation / rigorous certification of known result | [Hua26b, Lemma 6.6], stated on the two-arc period contour with explicit constants. |
| Lemma 6.3 | new | Combines Lemma 5.3, Lemma 6.1, and Lemma 6.2 to obtain explicit-exponent rotation bounds for $(\varepsilon, \sigma^{2k})$ and $(\varepsilon, \varepsilon, \sigma^{2k})$ on a reference ball, including $k_3$-inversion. |
| Lemma 6.4 | new | Quantitative $B_3$ Weyl-chamber separation ($-1/\sqrt{3}$), single-normal covering ($\sqrt{2/3}$), and unimodular triple covering ($1/2$) with explicit linear margins. |
| Lemma 6.5 | new | Explicit collision-free paths of bounded Euclidean length preserving separation and angle/cone margins in the three domains of Theorem 1.6(b). |

The accompanying standalone script `verify.py` (pure Python standard library, exact integer and rational arithmetic, no floating-point operations, no `assert` statements) deterministically checks the finite-graph Ising inequalities, the exact polynomial $P_8 = 124740 Q_8$ and ratio $6048/78125$, the algebraic identities of Lemmas 3.4, 4.1, and 5.4, the four-subinterval Bernstein-ellipse table of Lemma 4.4, the $B_3$ geometry checks of Lemma 6.4, every rational exponent and density inequality in Theorems 1.1, 1.4, and 1.6, and ten negative controls.

---

## 2. Preliminaries: Random Currents, Reflection Positivity, and Slab Operators

### 2.1. Random currents and correlation inequalities

Let $\Gamma = (V, E)$ be a finite simple graph with nonnegative edge couplings $(J_e)_{e \in E}$, and let $\langle \cdot \rangle_\Gamma$ be the zero-field Ising expectation on $\{-1, 1\}^V$ with weight $\exp(\sum_{e = \{u, v\} \in E} J_e \sigma_u \sigma_v)$. A *current* on $\Gamma$ is a map $\mathbf{n} : E \to \mathbb{Z}_{\ge 0}$, with weight $w(\mathbf{n}) := \prod_{e \in E} J_e^{\mathbf{n}_e} / \mathbf{n}_e!$ (using $0^0 = 1$) and source set $\partial \mathbf{n} := \{x \in V : \sum_{e \in E, e \ni x} \mathbf{n}_e \text{ is odd}\}$. Expanding $\exp(J_e \sigma_u \sigma_v) = \sum_{k \ge 0} (J_e^k / k!) (\sigma_u \sigma_v)^k$ and summing over $\sigma \in \{-1, 1\}^V$ yields, for every $A \subset V$ and $\sigma_A := \prod_{x \in A} \sigma_x$,
$$
\langle \sigma_A \rangle_\Gamma = \frac{Z_\Gamma(A)}{Z_\Gamma}, \qquad Z_\Gamma(A) := \sum_{\substack{\mathbf{n} \text{ on } \Gamma \\ \partial \mathbf{n} = A}} w(\mathbf{n}), \qquad Z_\Gamma := Z_\Gamma(\emptyset) \ge 1.
$$
Write $G_\Gamma(x, y) := \langle \sigma_x \sigma_y \rangle_\Gamma = Z_\Gamma(\{x\} \triangle \{y\}) / Z_\Gamma$ (where $\triangle$ is symmetric difference, so $\{x\} \triangle \{x\} = \emptyset$). For a current $\mathbf{m}$ on $\Gamma$, write $x \xleftrightarrow{\mathbf{m}} y$ if $x = y$ or there is a path from $x$ to $y$ using edges $e$ with $\mathbf{m}_e > 0$, and let $\mathcal{F}_A(\mathbf{m})$ be the event that every connected component of $(V, \{e \in E : \mathbf{m}_e > 0\})$ contains an even number of vertices of $A$. Note that for $A = \{x\} \triangle \{y\}$, $\mathcal{F}_A(\mathbf{m})$ is precisely $\{x \xleftrightarrow{\mathbf{m}} y\}$.

**Lemma 2.1 (Switching, GKS, four-spin bounds, Wick domination, and Hafnian bound).** *Let $\Gamma = (V, E)$ be a finite simple graph with couplings $J_e \ge 0$.*

*(a) (Subgraph switching.) For any subgraph $H = (V_H, E_H) \subset \Gamma$, any $A \subset V_H$, any $B \subset V$, and any nonnegative (or bounded) function $F$ of a current on $\Gamma$ (extending $\mathbf{n}_1$ by $0$ on $E \setminus E_H$),*
$$
\sum_{\substack{\mathbf{n}_1 \text{ on } H,\, \partial \mathbf{n}_1 = A \\ \mathbf{n}_2 \text{ on } \Gamma,\, \partial \mathbf{n}_2 = B}} w(\mathbf{n}_1) w(\mathbf{n}_2) F(\mathbf{n}_1 + \mathbf{n}_2) = \sum_{\substack{\mathbf{n}_1 \text{ on } H,\, \partial \mathbf{n}_1 = \emptyset \\ \mathbf{n}_2 \text{ on } \Gamma,\, \partial \mathbf{n}_2 = A \triangle B}} w(\mathbf{n}_1) w(\mathbf{n}_2) F(\mathbf{n}_1 + \mathbf{n}_2)\, \mathbf{1}_{\mathcal{F}_A((\mathbf{n}_1 + \mathbf{n}_2)|_H)}.
$$

*(b) (GKS-I and GKS-II.) For all $A, B \subset V$, $\langle \sigma_A \rangle_\Gamma \ge 0$ and $\langle \sigma_A \sigma_B \rangle_\Gamma \ge \langle \sigma_A \rangle_\Gamma \langle \sigma_B \rangle_\Gamma$. In particular, $\langle \sigma_A \rangle_\Gamma$ is nondecreasing in each $J_e$ and under adding vertices or edges.*

*(c) (Four-spin bounds and Lebowitz.) For all $x_1, x_2, x_3, x_4 \in V$ (not necessarily distinct),*
$$
\operatorname{Cov}_\Gamma(\sigma_{x_1}\sigma_{x_2}, \sigma_{x_3}\sigma_{x_4}) \le G_\Gamma(x_1, x_3) G_\Gamma(x_2, x_4) + G_\Gamma(x_1, x_4) G_\Gamma(x_2, x_3).
$$
*If $x_1, x_2, x_3, x_4$ are pairwise distinct, then also*
$$
\big|G_\Gamma(x_1, x_3) G_\Gamma(x_2, x_4) - G_\Gamma(x_1, x_4) G_\Gamma(x_2, x_3)\big| \le \operatorname{Cov}_\Gamma(\sigma_{x_1}\sigma_{x_2}, \sigma_{x_3}\sigma_{x_4}).
$$

*(d) (Wick domination and Hafnian bound.) For every integer $r \ge 1$ and all $x_1, \dots, x_{2r} \in V$ (not necessarily distinct),*
$$
0 \le \left\langle \prod_{i=1}^{2r} \sigma_{x_i} \right\rangle_\Gamma \le \sum_{\pi \in \mathcal{P}_{2r}} \prod_{\{i, j\} \in \pi} G_\Gamma(x_i, x_j),
$$
*where $\mathcal{P}_{2r}$ is the set of all partitions of $\{1, \dots, 2r\}$ into $r$ unordered pairs. Moreover, for any nonnegative symmetric $2r \times 2r$ array $(c_{ij})$,*
$$
\sum_{\pi \in \mathcal{P}_{2r}} \prod_{\{i, j\} \in \pi} c_{ij} \le \left(\max_{1 \le i \le 2r} \sum_{j = i + 1}^{2r} c_{ij}\right)^r.
$$

*Proof.* (a) Group terms by $\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$ (which satisfies $\partial \mathbf{m} = A \triangle B$ on both sides). Because $w(\mathbf{n}_1) w(\mathbf{n}_2) = w(\mathbf{m}) \prod_{e \in E_H} \binom{\mathbf{m}_e}{\mathbf{n}_{1, e}}$, viewing $\mathbf{m}|_H$ as a multigraph $M_H$ with $\mathbf{m}_e$ labeled parallel copies of each $e \in E_H$, the sum of $\prod_{e \in E_H} \binom{\mathbf{m}_e}{\mathbf{n}_{1, e}}$ over $\partial \mathbf{n}_1 = S$ counts sub-multigraphs $N \subset M_H$ with $\partial N = S$. By the handshaking lemma in each connected component, $M_H$ contains a sub-multigraph $K$ with $\partial K = A$ if and only if $\mathcal{F}_A(\mathbf{m}|_H)$ holds (when it holds, pair the vertices of $A$ within each component and take the symmetric difference of simple paths joining each pair). Fixing one such $K$ when $\mathcal{F}_A(\mathbf{m}|_H)$ holds, the involution $N \mapsto N \triangle K$ maps $\{N \subset M_H : \partial N = A\}$ bijectively onto $\{N \subset M_H : \partial N = \emptyset\}$. Summing over $\mathbf{m}$ (by Tonelli's theorem for nonnegative $F$, and absolute convergence since $\sum_{\mathbf{n}} w(\mathbf{n}) = \exp(\sum_e J_e) < \infty$ for bounded $F$) yields (a); see [GHS70] and [Aiz82].

(b) Nonnegativity of $w$ gives $\langle \sigma_A \rangle_\Gamma \ge 0$. Applying (a) with $H = \Gamma$ and $F \equiv 1$ gives $Z_\Gamma(A) Z_\Gamma(B) \le Z_\Gamma(\emptyset) Z_\Gamma(A \triangle B)$, and dividing by $Z_\Gamma^2$ gives $\langle \sigma_A \rangle_\Gamma \langle \sigma_B \rangle_\Gamma \le \langle \sigma_A \sigma_B \rangle_\Gamma$ (cf. [Gri67a], [Gri67b]). Differentiating gives $\partial_{J_e} \langle \sigma_A \rangle_\Gamma = \operatorname{Cov}_\Gamma(\sigma_A, \sigma_u \sigma_v) \ge 0$.

(c) If $x_1 = x_2$ or $x_3 = x_4$, the covariance is $0$ and the right-hand side is nonnegative. If $x_1 \ne x_2$ and $x_3 \ne x_4$ with $x_1 = x_3$ (and symmetrically for any other single or double coincidence), then $\operatorname{Cov}_\Gamma(\sigma_{x_1}\sigma_{x_2}, \sigma_{x_1}\sigma_{x_4}) = G_\Gamma(x_2, x_4) - G_\Gamma(x_1, x_2) G_\Gamma(x_1, x_4) \le G_\Gamma(x_2, x_4) = G_\Gamma(x_1, x_3) G_\Gamma(x_2, x_4)$. Now suppose $x_1, x_2, x_3, x_4$ are pairwise distinct, and put $S = \{x_1, x_2, x_3, x_4\}$. For $(\mathbf{n}_1, \mathbf{n}_2)$ on $\Gamma$ with $\partial \mathbf{n}_1 = S$ and $\partial \mathbf{n}_2 = \emptyset$, every component of $\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$ meets $S$ evenly, so $S$ is partitioned by the components of $\mathbf{m}$ into exactly one of four events: all four connected (normalized weight $T_0$, dividing by $Z_\Gamma^2$), or the three disjoint-pair partitions $\{x_1, x_2\}\mid\{x_3, x_4\}$, $\{x_1, x_3\}\mid\{x_2, x_4\}$, $\{x_1, x_4\}\mid\{x_2, x_3\}$ (normalized weights $p_A, p_B, p_C \ge 0$). Then $\langle \sigma_S \rangle_\Gamma = p_A + p_B + p_C + T_0$. Applying (a) with $A = \{x_1, x_2\}$ and $B = \{x_3, x_4\}$ gives $G_\Gamma(x_1, x_2) G_\Gamma(x_3, x_4) = p_A + T_0$, and similarly $G_\Gamma(x_1, x_3) G_\Gamma(x_2, x_4) = p_B + T_0$ and $G_\Gamma(x_1, x_4) G_\Gamma(x_2, x_3) = p_C + T_0$. Hence
$$
\operatorname{Cov}_\Gamma(\sigma_{x_1}\sigma_{x_2}, \sigma_{x_3}\sigma_{x_4}) = p_B + p_C,
$$
which satisfies $|(p_B + T_0) - (p_C + T_0)| = |p_B - p_C| \le p_B + p_C \le (p_B + T_0) + (p_C + T_0)$ (cf. [Leb74] and [Dam26, proof.md (VII)]).

(d) We induct on $r$ (cf. [New75], [Aiz82]). For $r = 1$ both sides equal $G_\Gamma(x_1, x_2)$. For $r \ge 2$, if $x_i = x_j$ for some $i < j$, then $\sigma_{x_i}\sigma_{x_j} = 1 = G_\Gamma(x_i, x_j)$, and applying the induction hypothesis to the remaining $2r - 2$ spins yields a subsum of $\mathcal{P}_{2r}$. If $x_1, \dots, x_{2r}$ are pairwise distinct, let $S = \{x_1, \dots, x_{2r}\}$. In any pair $(\mathbf{n}_1, \mathbf{n}_2)$ with $\partial \mathbf{n}_1 = S$ and $\partial \mathbf{n}_2 = \emptyset$, the component of $x_1$ in $\mathbf{n}_1 + \mathbf{n}_2$ meets $S$ evenly, so $x_1 \xleftrightarrow{\mathbf{n}_1 + \mathbf{n}_2} x_j$ for at least one $j \in \{2, \dots, 2r\}$. By a union bound and (a) with $A = \{x_1, x_j\}$ and $B = S \setminus \{x_1, x_j\}$,
$$
\langle \sigma_S \rangle_\Gamma \le \sum_{j=2}^{2r} G_\Gamma(x_1, x_j)\, \langle \sigma_{S \setminus \{x_1, x_j\}} \rangle_\Gamma,
$$
and the induction hypothesis yields the Wick bound. For the Hafnian bound, let $L := \max_{1 \le i \le 2r} \sum_{j = i+1}^{2r} c_{ij}$ and induct on $r$: grouping $\pi \in \mathcal{P}_{2r}$ by the partner $j \in \{2, \dots, 2r\}$ of $1$, the remaining $2r - 2$ indices keep forward row sums at most $L$, so the sum is at most $(\sum_{j=2}^{2r} c_{1j}) L^{r-1} \le L^r$ (as in [Hua26b, Section 6.1]). $\square$

By weak convergence, parts (b), (c), and (d) of Lemma 2.1 hold verbatim for $\langle \cdot \rangle_\beta$ on $\mathbb{Z}^3$ for all $\beta \ge 0$. Note also that for any $u \sim v$ in $\mathbb{Z}^3$ and $\beta > 0$, $G_\beta(u - v) \ge \langle \sigma_u \sigma_v \rangle_{\{u, v\}, \beta} = \tanh \beta > 0$, so by GKS-II, $G_\beta(x) \ge (\tanh \beta)^{\|x\|_1} > 0$ for all $x \in \mathbb{Z}^3$, and $G_\beta(v) \le (\tanh \beta)^{-1} G_\beta(u)$ for all $u \sim v$. Furthermore, for every $\beta < \beta_c$, $\langle \sigma_0 \sigma_x \rangle_\beta \le \langle \sigma_0 \sigma_x \rangle_\beta^+$ (in fact they are equal by [ADCS15, Proposition B.1]), so [DCT16, Theorem 2.1] gives $G_\beta(x) \le e^{-c(\beta)\|x\|_1}$.

**Lemma 2.2 (Lieb's inequality and pointwise Aizenman–Graham inequality).** *Let $\Gamma = (V, E)$ be a finite simple graph with couplings $J_e \ge 0$.*

*(a) For any $S \subset V$, any $y \in S$, and any $o \in V \setminus S$, writing $\Gamma[S]$ for the induced subgraph on $S$ and $\partial_{\mathrm{in}} S := \{v \in S : \exists u \in V \setminus S \text{ with } \{u, v\} \in E\}$,*
$$
G_\Gamma(y, o) \le \sum_{v \in \partial_{\mathrm{in}} S} G_{\Gamma[S]}(y, v)\, G_\Gamma(v, o).
$$

*(b) For all $o, a, y \in V$ (not necessarily distinct),*
$$
G_\Gamma(o, a)\, G_\Gamma(o, y) \le G_\Gamma(o, y)^2\, G_\Gamma(y, a) + \sum_{\substack{(u, v) \in V^2 \\ \{u, v\} \in E}} G_\Gamma(o, u)\, G_\Gamma(o, v)\, \operatorname{Cov}_\Gamma(\sigma_u \sigma_v, \sigma_a \sigma_y),
$$
*where the sum runs over ordered pairs $(u, v)$ of adjacent vertices.*

*Proof.* (a) Consider $(\mathbf{n}_1, \mathbf{n}_2)$ with $\mathbf{n}_1$ on $\Gamma[S]$, $\partial \mathbf{n}_1 = \emptyset$, and $\mathbf{n}_2$ on $\Gamma$, $\partial \mathbf{n}_2 = \{y, o\}$. Because $y \in S$ and $o \notin S$, $\mathbf{n}_2$ contains a path from $y$ to $o$; taking the last vertex $v \in S$ before its first exit from $S$ gives $v \in \partial_{\mathrm{in}} S$ and $y \xleftrightarrow{(\mathbf{n}_1 + \mathbf{n}_2)|_{\Gamma[S]}} v$. A union bound over $v \in \partial_{\mathrm{in}} S$ and Lemma 2.1(a) with $H = \Gamma[S]$, $A = \{y\} \triangle \{v\}$, and $B = \{v, o\}$ (so $A \triangle B = \{y, o\}$) yield
$$
Z_{\Gamma[S]} Z_\Gamma(\{y, o\}) \le \sum_{v \in \partial_{\mathrm{in}} S} Z_{\Gamma[S]}(\{y\} \triangle \{v\})\, Z_\Gamma(\{v, o\}).
$$
Dividing by $Z_{\Gamma[S]} Z_\Gamma$ proves (a) (cf. [Sim80], [Lie80]).

(b) For any $C \subset V$ and $x, z \in C$, let $p(C; x, z)$ be the sum of $w(\mathbf{n}_1) w(\mathbf{n}_2)$ over pairs of currents on $\Gamma[C]$ with $\partial \mathbf{n}_1 = \{x\} \triangle \{z\}$, $\partial \mathbf{n}_2 = \emptyset$, such that the connected component of $x$ in $\mathbf{n}_1 + \mathbf{n}_2$ equals all of $C$. For any induced subgraph $H = \Gamma[U]$ containing $x, z$, decomposing a pair $(\mathbf{n}_1, \mathbf{n}_2)$ on $H$ (with $\partial \mathbf{n}_1 = \{x\} \triangle \{z\}$, $\partial \mathbf{n}_2 = \emptyset$) according to the connected component $C$ of $x$ in $\mathbf{n}_1 + \mathbf{n}_2$ forces $\mathbf{n}_1 = \mathbf{n}_2 = 0$ on all edges between $C$ and $U \setminus C$ and leaves arbitrary sourceless currents on $\Gamma[U \setminus C]$ (with $Z_{\Gamma[\emptyset]} := 1$). Hence
$$
G_H(x, z) = \sum_{\substack{C \subset U \\ x, z \in C}} p(C; x, z)\, \frac{Z_{\Gamma[U \setminus C]}^2}{Z_H^2},
$$
and for any $u \in U$, restricting to $u \in C$ (the event $x \xleftrightarrow{\mathbf{n}_1 + \mathbf{n}_2} u$) and applying Lemma 2.1(a) with $A = \{x\} \triangle \{u\}$ and $B = \{u\} \triangle \{z\}$ gives
$$
\sum_{\substack{C \subset U \\ x, z, u \in C}} p(C; x, z)\, \frac{Z_{\Gamma[U \setminus C]}^2}{Z_H^2} = G_H(x, u)\, G_H(u, z).
$$

Apply the first identity with $H = \Gamma$ and $(x, z) = (o, a)$, multiply by $G_\Gamma(o, y)$, and split into $y \in C$ and $y \notin C$. By the second identity, the $y \in C$ sum equals $G_\Gamma(o, y) G_\Gamma(y, a) G_\Gamma(o, y) = G_\Gamma(o, y)^2 G_\Gamma(y, a)$. For each $C$ with $y \notin C$, apply (a) with $S = V \setminus C$ and bound $\mathbf{1}_{v \in \partial_{\mathrm{in}}(V \setminus C)} \le \sum_{u \in C : \{u, v\} \in E} 1$, then expand $G_{\Gamma[V \setminus C]}(y, v)$ over components $D \subset V \setminus C$ containing $y, v$. The factors $Z_{\Gamma[V \setminus C]}^2$ cancel, and exchanging the sums over disjoint $C, D \subset V$ bounds the $y \notin C$ contribution by
$$
\sum_{\substack{(u, v) \in V^2 \\ \{u, v\} \in E}} G_\Gamma(o, v) \sum_{\substack{D \subset V : y, v \in D \\ o, a, u \notin D}} p(D; y, v)\, \frac{Z_{\Gamma[V \setminus D]}^2}{Z_\Gamma^2} \sum_{\substack{C \subset V \setminus D \\ o, a, u \in C}} p(C; o, a)\, \frac{Z_{\Gamma[V \setminus (C \cup D)]}^2}{Z_{\Gamma[V \setminus D]}^2}.
$$
The inner sum equals $G_{\Gamma[V \setminus D]}(o, u) G_{\Gamma[V \setminus D]}(u, a) \le G_\Gamma(o, u) G_{\Gamma[V \setminus D]}(u, a)$ by Lemma 2.1(b). Dropping the restriction $o \notin D$, it remains to verify that for every edge $\{u, v\} \in E$ (so $u \ne v$),
$$
M_\Gamma(u, a; v, y) := \sum_{\substack{D \subset V : y, v \in D \\ a, u \notin D}} p(D; y, v)\, \frac{Z_{\Gamma[V \setminus D]}(\{u\} \triangle \{a\})\, Z_{\Gamma[V \setminus D]}}{Z_\Gamma^2} \le \operatorname{Cov}_\Gamma(\sigma_u \sigma_v, \sigma_a \sigma_y).
$$
If $\{u, a\} \cap \{v, y\} \ne \emptyset$ (namely $a = y$, $u = y$, or $v = a$), the sum is empty and $M_\Gamma(u, a; v, y) = 0 \le \operatorname{Cov}_\Gamma(\sigma_u \sigma_v, \sigma_a \sigma_y)$ by Lemma 2.1(b). Otherwise $\{u, a\}$ and $\{v, y\}$ are disjoint (allowing $u = a$ and/or $v = y$), so $(\{u\} \triangle \{a\}) \cup (\{v\} \triangle \{y\}) = \{u, v\} \triangle \{a, y\}$. Reassembling $(\mathbf{n}_1, \mathbf{n}_2)$ on $\Gamma$ with $D$ as the connected component of $v$ in $\mathbf{n}_1 + \mathbf{n}_2$ (and zero current on edges between $D$ and $V \setminus D$) gives
$$
M_\Gamma(u, a; v, y) = \frac{1}{Z_\Gamma^2} \sum_{\substack{\partial \mathbf{n}_1 = \{u, v\} \triangle \{a, y\} \\ \partial \mathbf{n}_2 = \emptyset}} w(\mathbf{n}_1) w(\mathbf{n}_2)\, \mathbf{1}_{\{v \leftrightarrow y,\; u \not\leftrightarrow v,\; a \not\leftrightarrow v\}},
$$
where connectivity is in $\mathbf{n}_1 + \mathbf{n}_2$. Meanwhile, Lemma 2.1(a) with $A = \{u, v\}$ and $B = \{a, y\}$ expresses $\operatorname{Cov}_\Gamma(\sigma_u \sigma_v, \sigma_a \sigma_y)$ as the same normalized sum with indicator $\mathbf{1}_{\{u \not\leftrightarrow v\}}$. Since $\{v \leftrightarrow y, u \not\leftrightarrow v, a \not\leftrightarrow v\} \subset \{u \not\leftrightarrow v\}$, this gives $M_\Gamma(u, a; v, y) \le \operatorname{Cov}_\Gamma(\sigma_u \sigma_v, \sigma_a \sigma_y)$ (compare [AG83] and [FFS92, Theorem 12.5(a), (12.32)] at $x_1 = x_2 = o$). $\square$

### 2.2. Reflection positivity, OS Hilbert spaces, and MMS monotonicity

For a local complex-valued observable $A$ on $\{-1, 1\}^{\mathbb{Z}^3}$ (a finite linear combination of spin monomials $\sigma_S$), define the shift $\tau_y A$ ($y \in \mathbb{Z}^3$) linearly by $\tau_y(\sigma_S) := \sigma_{S + y}$, and for $v \in \mathcal{V}_{18}$ and an admissible mirror height $h$ ($h \in \frac{1}{2}\mathbb{Z}$ for axial $v$, $h \in \mathbb{Z}$ for face-diagonal $v$), define the conjugate-linear reflection $\Theta_{v, h}$ by $\Theta_{v, h}(\sum c_S \sigma_S) := \sum \overline{c_S}\, \sigma_{\vartheta_{v, h}(S)}$. Note that $\Theta_{v, h}(AB) = (\Theta_{v, h} A)(\Theta_{v, h} B)$, $\Theta_{v, h}(\overline{A}) = \overline{\Theta_{v, h} A}$, and $\Theta_{v, h} \tau_{k v} = \tau_{-k v} \Theta_{v, h}$ for all $k \in \mathbb{Z}$. Let $\mathcal{A}_{v, h}^+$ denote the algebra of local complex observables supported in $\{x \in \mathbb{Z}^3 : x \cdot v \ge h\}$, and $\mathcal{A}_{v, h}^{++}$ those supported in $\{x \in \mathbb{Z}^3 : x \cdot v > h\}$.

**Lemma 2.3 (Reflection positivity, OS spaces, and delayed-RP kernels).**

*(a) (Ising reflection positivity.) Fix $\beta \ge 0$, $v \in \mathcal{V}_{18}$, and an admissible mirror height $h$. For every $A \in \mathcal{A}_{v, h}^+$, one has $\langle (\Theta_{v, h} A)\, A \rangle_\beta \ge 0$.*

*(b) (OS Hilbert space and transfer operator.) Fix $\beta \ge 0$, $v \in \mathcal{V}_{18}$, and $h \in \mathbb{Z}$. Equip $\mathcal{A}_{v, h}^{++}$ with the positive semidefinite sesquilinear form $(A, B) := \langle (\Theta_{v, h} A)\, B \rangle_\beta$ (conjugate-linear in the first argument, linear in the second), and let $\mathcal{H}_{v, h}$ be the Hilbert-space completion of $\mathcal{A}_{v, h}^{++} / \mathcal{N}$, where $\mathcal{N} := \{A : (A, A) = 0\}$, writing $[A]$ for the class of $A$ and $\langle \cdot, \cdot \rangle_{\mathcal{H}_{v, h}}$ for its inner product. Then $T[A] := [\tau_v A]$ is well-defined and extends to a bounded self-adjoint operator on $\mathcal{H}_{v, h}$ satisfying $0 \le T \le I$. For $\Re w > 0$, defining $T^w := f_w(T)$ via continuous functional calculus with $f_w(t) := t^w = e^{w \log t}$ for $t \in (0, 1]$ and $f_w(0) := 0$, we have $\|T^w\| \le 1$, $(T^w)^* = T^{\bar w}$, $T^{w_1} T^{w_2} = T^{w_1 + w_2}$ ($\Re w_1, \Re w_2 > 0$), $T^k$ agrees with the $k$-th power of $T$ for $k \in \mathbb{Z}_{\ge 1}$, and $w \mapsto T^w$ is operator-norm holomorphic on $\{\Re w > 0\}$. Moreover, for every integer $a \ge 0$ and $\ell \ge 1$, $\|T^{2\ell}(T - I)^a\| \le (a / (2\ell))^a$ (with $0^0 = 1$). The antiunitary map $J[A] := [\overline{A}]$ satisfies $J T^w J = T^{\bar w}$, and for every $y \in \mathbb{Z}^3$ with $y \cdot v = 0$, $U_y[A] := [\tau_y A]$ is unitary and commutes with $T^w$.*

*(c) (Delayed-RP kernels and their Gram spaces.) Both $G_\sigma$ and $G_\varepsilon$ are delayed-RP kernels on $\mathbb{Z}^3$. For any delayed-RP kernel $G$ with $g(m) := G(m e_1)$, there is a finite positive Borel measure $\mu$ on $[0, 1]$ such that $g(4 + j) = \int_0^1 t^j\, d\mu(t)$ for all $j \ge 0$; hence $(g(m))_{m \ge 4}$ is nonnegative, nonincreasing, convex, and log-convex (whenever positive). Moreover, $|G(x)| \le g(\|x\|_\infty)$ for all $x \in \mathbb{Z}^3$ with $\|x\|_\infty \ge 4$. The same holds for $G_\beta$ starting at $m = 0$: $g_\beta(j) = \int_0^1 t^j\, d\mu_\beta(t)$ for all $j \ge 0$, and $0 \le G_\beta(x) \le g_\beta(\|x\|_\infty)$ for all $x \in \mathbb{Z}^3$. Finally, for any delayed-RP kernel $G$ (or any $D_4$-invariant bounded real kernel $K : \mathbb{Z}^2 \to \mathbb{R}$ obeying the same delayed-RP condition for the $8$ planar vectors $v \in \{\pm e_1, \pm e_2, \pm e_1 \pm e_2\}$), on the formal linear span of $\{b_x : x \cdot v \ge 2\}$ with $(b_x, b_y) := G(x - \vartheta_{v, 0}(y))$, the quotient-completion $\mathcal{H}_v(G)$ carries a self-adjoint operator $T_v b_x := b_{x + v}$ with $0 \le T_v \le I$ and the same properties as in (b), including the antiunitary conjugation $J(\sum c_x b_x) := \sum \overline{c_x} b_x$ and transverse-shift unitaries $U_y b_x := b_{x + y}$ ($y \cdot v = 0$).*

*Proof.* (a) Choose a $\vartheta_{v, h}$-invariant exhaustion $\Lambda_L \uparrow \mathbb{Z}^3$ (for instance $\Lambda_L = \{x \in \mathbb{Z}^3 : |x \cdot v - h| \le L, |x \cdot v'| \le L, |x \cdot v''| \le L\}$ where $v', v'' \in \mathbb{Z}^3$ are linearly independent and orthogonal to $v$). Write $\Lambda_+ = \{x \in \Lambda_L : x \cdot v > h\}$, $\Lambda_- = \{x \in \Lambda_L : x \cdot v < h\}$, and $\Lambda_0 = \{x \in \Lambda_L : x \cdot v = h\}$. Every nearest-neighbor bond changes $x \cdot v$ by at most $1$. If $h \in \mathbb{Z}$ (site mirror), no bond joins $\Lambda_+$ to $\Lambda_-$; conditioning on $\sigma|_{\Lambda_0}$, the fields $\sigma|_{\Lambda_+}$ and $\sigma|_{\Lambda_-}$ are independent and mirror images, so $\langle (\Theta_{v, h} A) A \rangle_{\Lambda_L, \beta} = \mathbb{E}[|\mathbb{E}[A \mid \sigma|_{\Lambda_0}]|^2] \ge 0$. If $v$ is axial and $h \in \mathbb{Z} + \frac{1}{2}$ (bond mirror), $\Lambda_0 = \emptyset$ and the crossing bonds are precisely $\{x, \vartheta_{v, h}(x)\}$ with $x \in \Lambda_+$ and $x \cdot v = h + \frac{1}{2}$. Expanding $\prod \exp(\beta \sigma_x \sigma_{\vartheta_{v, h}(x)}) = \prod \cosh(\beta)(1 + \tanh(\beta) \sigma_x \sigma_{\vartheta_{v, h}(x)})$ into a sum over subsets $S$ of crossing sites with nonnegative coefficients $(\cosh \beta)^M (\tanh \beta)^{|S|}$, each term factors over $\Lambda_-$ and $\Lambda_+$ as a squared modulus $|\sum_{\sigma_+} e^{-H_+(\sigma_+)} \sigma_S A(\sigma_+)|^2 \ge 0$. Letting $L \to \infty$ gives (a) (cf. [FSS76], [Yu26, Section 3]).

(b) Symmetry of the form follows from $\vartheta_{v, h}$-invariance of $\langle \cdot \rangle_\beta$, so Cauchy–Schwarz gives $|(A, B)|^2 \le (A, A)(B, B)$. For $A, B \in \mathcal{A}_{v, h}^{++}$, translation invariance and $\Theta_{v, h} \tau_v = \tau_{-v} \Theta_{v, h}$ give $(A, \tau_v B) = \langle (\tau_{-v} \Theta_{v, h} A) B \rangle_\beta = (\tau_v A, B)$. Put $q_m := (\tau_{m v} A, \tau_{m v} A) \ge 0$ for $m \ge 0$. By symmetry and Cauchy–Schwarz, $q_m = (\tau_{(m-1)v} A, \tau_{(m+1)v} A) \le q_{m-1}^{1/2} q_{m+1}^{1/2}$. If $q_0 = 0$ then $q_1 = 0$ (so $\tau_v$ preserves $\mathcal{N}$). In general, by induction $q_1^m \le q_0^{m-1} q_m$ for all $m \ge 1$ (trivial if $q_1 = 0$; otherwise $q_j > 0$ for all $j$ and $q_j / q_{j-1}$ is nondecreasing). Since $q_m \le \|A\|_\infty^2$, taking $m$-th roots and letting $m \to \infty$ gives $q_1 \le q_0$, so $T$ is well-defined and extends to a self-adjoint contraction on $\mathcal{H}_{v, h}$. For positivity, write $d_v := v \cdot v \in \{1, 2\}$; then $\tau_{-v} \Theta_{v, h} A = \Theta_{v, h - d_v/2} A$ (since $\vartheta_{v, h}(x) - v = \vartheta_{v, h - d_v/2}(x)$), and $h - d_v/2$ is admissible (an axial bond mirror when $d_v = 1$, a diagonal site mirror $h - 1$ when $d_v = 2$). Since $A \in \mathcal{A}_{v, h}^{++} \subset \mathcal{A}_{v, h - d_v/2}^+$, (a) yields $(A, \tau_v A) = \langle (\Theta_{v, h - d_v/2} A) A \rangle_\beta \ge 0$. Thus $0 \le T \le I$ (cf. [Qiu26b, Section 6]).

The algebraic properties and $\|T^w\| \le 1$ follow from continuous functional calculus on $[0, 1]$ since $\sup_{t \in [0, 1]} |f_w(t)| = 1$ for $\Re w > 0$. On $\{\Re w \ge \delta_0\}$ ($\delta_0 > 0$), $g_w(t) := t^w \log t$ ($t > 0$), $g_w(0) := 0$, is continuous on $[0, 1]$, and for $|z| \le \delta_0 / 2$ Taylor's remainder gives $|(f_{w+z}(t) - f_w(t))/z - g_w(t)| \le \frac{1}{2}|z| t^{\delta_0/2} (\log t)^2 \le C_{\delta_0} |z|$ uniformly in $t \in (0, 1]$, proving operator-norm holomorphy. For $t \in [0, 1]$, $a \ge 1$, and $\ell \ge 1$, setting $s = 2\ell(1 - t) \ge 0$ gives $t^{2\ell}(1 - t)^a \le e^{-s} (s / (2\ell))^a \le (a / (2\ell))^a$ since $s^a e^{-s}$ attains its maximum $(a/e)^a \le a^a$ at $s = a$. Finally, $(J A, J B) = \overline{(A, B)}$ and $J$ commutes with $T$, hence $J p(T) J = \bar p(T)$ for all polynomials $p$, and by Weierstrass approximation $J T^w J = T^{\bar w}$; similarly $U_y$ preserves the inner product (since $\vartheta_{v, h}(x + y) = \vartheta_{v, h}(x) + y$ for $y \cdot v = 0$), has inverse $U_{-y}$, and commutes with $T$, hence with $T^w$.

(c) For $x \in \mathbb{Z}^3$ with $x \cdot v \ge 2$, every neighbor $y \sim x$ has $y \cdot v \ge 1 > 0 > -1/2$, so $\phi_\varepsilon(x), \phi_\sigma(x) \in \mathcal{A}_{v, 0}^{++} \subset \mathcal{A}_{v, -1/2}^{++}$. By $O_h$-invariance, $\Theta_{v, h} \phi_\varepsilon(x) = \phi_\varepsilon(\vartheta_{v, h}(x))$ and $\Theta_{v, h} \phi_\sigma(x) = \phi_\sigma(\vartheta_{v, h}(x))$, so (a) and translation invariance (using $y - \vartheta_{v, h}(x) = -\vartheta_{v, 0}(x - \vartheta_{v, h}(y))$ and $-\vartheta_{v, 0} \in O_h$) show that $G_\sigma$ and $G_\varepsilon$ are delayed-RP kernels (also $|\phi_\varepsilon(x)| \le 12$, so $\|G_\varepsilon\|_\infty \le 144$). For any delayed-RP kernel $G$ (or its 2D analogue $K$), the exact same argument as in (b) constructs $\mathcal{H}_v(G)$ and $0 \le T_v \le I$: $(b_y, b_x) = G(-\vartheta_{v, 0}(x - \vartheta_{v, 0}(y))) = (b_x, b_y)$, $(b_x, b_{y+v}) = G(x - \vartheta_{v, 0}(y) + v) = (b_{x+v}, b_y)$, $(\sum c_x b_{x + mv}, \sum c_x b_{x + mv}) \le (\sum |c_x|)^2 \|G\|_\infty$, and $(b_x, b_{y+v}) = G(x - \vartheta_{v, -d_v/2}(y))$, which is positive semidefinite on $x \cdot v \ge 2$ (directly for $d_v = 1$, and by the shift $w \cdot v = 1$ for $d_v = 2$). Taking $v = e_1$ and the spectral measure $\mu$ of $T_{e_1}$ at $b_{2 e_1}$ gives $g(4 + j) = \langle b_{2 e_1}, T_{e_1}^j b_{2 e_1} \rangle = \int_{[0, 1]} t^j\, d\mu(t)$ for $j \ge 0$ (with $T_{e_1}^0 := I$ and $0^0 = 1$); Cauchy–Schwarz gives $g(m)^2 \le g(m - 1) g(m + 1)$ for $m \ge 5$, and $(1 - t) \ge 0$, $(1 - t)^2 \ge 0$ give monotonicity and convexity. For $\|x\|_\infty = m \ge 4$, by $O_h$-invariance assume $x_1 = m$ and write $x = (m, x_\perp)$. If $m = 2k$ ($k \ge 2$), apply Cauchy–Schwarz to $(b_{(k, x_\perp)}, b_{(k, 0)}) = G(x)$ to get $|G(x)| \le g(2k)$; if $m = 2k + 1$ ($k \ge 2$), apply Cauchy–Schwarz to the positive semidefinite form $(u, T_{e_1} u')$ at $b_{(k, x_\perp)}$ and $b_{(k, 0)}$ to get $|G(x)| \le g(2k + 1)$ (cf. [Dam26, proof.md (III)]). For $G_\beta$, using $\mathcal{A}_{e_1, 0}^+$ (which contains $\sigma_{(0, x_\perp)}$ and lies in $\mathcal{A}_{e_1, -1/2}^+$) yields the same moment representation $g_\beta(j) = \int_0^1 t^j\, d\mu_\beta(t)$ and $G_\beta(x) \le g_\beta(\|x\|_\infty)$ for all $j \ge 0$ and all $x \in \mathbb{Z}^3$. $\square$

**Lemma 2.4 (Messager–Miracle-Sole monotonicity).** *For every $\beta \ge 0$ and every $x \in \mathbb{Z}^3$,*
$$
g_\beta(\|x\|_1) \le G_\beta(x) \le g_\beta(\|x\|_\infty).
$$

*Proof.* The upper bound is in Lemma 2.3(c). For the lower bound (cf. [MMS77] and [ADC21, Proposition 5.1, (5.3)]), by $O_h$-invariance assume $x = (x_1, x_2, x_3)$ with $x_1 \ge x_2 \ge x_3 \ge 0$. It suffices to show that whenever $x_1 \ge x_2 \ge 1$, one has $G_\beta(x_1, x_2, x_3) \ge G_\beta(x_1 + 1, x_2 - 1, x_3)$: repeating $x_2$ times gives $G_\beta(x_1 + x_2, 0, x_3)$, and repeating $x_3$ times in coordinates $(1, 3)$ gives $g_\beta(\|x\|_1)$.

Put $v = e_1 - e_2$, $c = x_1 - x_2 + 1 \ge 1$, and $R := \vartheta_{v, c}$, so $R(y_1, y_2, y_3) = (y_2 + c, y_1 - c, y_3)$ and $R(x) = (x_1 + 1, x_2 - 1, x_3)$. Both $0$ and $x$ lie in $\{y : y \cdot v < c\}$. For large $L$, let $\Lambda_L := \{y \in \mathbb{Z}^3 : |y_1 - y_2 - c| \le L, |y_1 + y_2| \le L, |y_3| \le L\}$, partitioned into $H_- = \{y \in \Lambda_L : y \cdot v < c\}$, $H_0 = \{y \cdot v = c\}$, and $H_+ = R(H_-)$. No nearest-neighbor edge joins $H_-$ to $H_+$. Change variables bijectively from $\sigma \in \{-1, 1\}^{\Lambda_L}$ to $(\sigma|_{H_- \cup H_0}, s|_{H_-})$ by setting $s_y := \sigma_y \sigma_{R(y)}$ for $y \in H_-$, and put $s_y := +1$ on $H_0$. Each edge $\{p, q\} \subset H_- \cup H_0$ not wholly inside $H_0$ pairs with $\{R(p), R(q)\}$ to contribute $\exp(\beta \sigma_p \sigma_q (1 + s_p s_q))$, which vanishes in the exponent when $s_p \ne s_q$ and equals $\exp(2\beta \sigma_p \sigma_q)$ when $s_p = s_q$. Thus, conditioned on $s$ and $\sigma|_{\{s = +1\}}$ (which includes $H_0$), the spins on $M := \{y \in H_- : s_y = -1\}$ follow a zero-field ferromagnetic Ising model on $\Lambda_L[M]$ with coupling $2\beta$. By $R$-symmetry,
$$
2\big(\langle \sigma_0 \sigma_x \rangle_{\Lambda_L, \beta} - \langle \sigma_0 \sigma_{R(x)} \rangle_{\Lambda_L, \beta}\big) = \langle (\sigma_0 - \sigma_{R(0)})(\sigma_x - \sigma_{R(x)}) \rangle_{\Lambda_L, \beta} = 4\,\langle \mathbf{1}_{\{0, x \in M\}} \sigma_0 \sigma_x \rangle_{\Lambda_L, \beta} \ge 0,
$$
since $\langle \sigma_0 \sigma_x \rangle_{\Lambda_L[M], 2\beta} \ge 0$ by Lemma 2.1(b). Letting $L \to \infty$ completes the proof. $\square$

### 2.3. Symmetric slab operators and spectral truncation

The next lemma adapts the spin-insertion argument of [Hua26b, Theorem 6.1, (6.4)–(6.6)] directly to the infinite-volume OS Hilbert space $\mathcal{H}_{v, h_0}$ at $\beta = \beta_c$, replacing finite-width cylinders and strict summability of $\sum_{j \ge 1} g_\sigma(2 j a)$ by a finite-order spectral truncation. It handles both single-spin insertions ($s = 1$) and symmetric multi-spin slabs ($s = 2r$).

**Lemma 2.5 (Symmetric slab operator and spectral truncation).** *Fix $\beta = \beta_c$, $v \in \mathcal{V}_{18}$ (with $d_v := v \cdot v \in \{1, 2\}$), $h_0 \in \mathbb{Z}$, and an integer $M' \ge 1$. Put $h := h_0 + M' d_v$. Let $S = \{z_1, \dots, z_s\} \subset \{x \in \mathbb{Z}^3 : h_0 < x \cdot v < h_0 + 2 M' d_v\}$ be a nonempty finite set of $s \ge 1$ distinct sites invariant under $\vartheta_{v, h}$, and put $Q := \prod_{i=1}^s \sigma_{z_i}$.*

*(a) The map $W_Q[D] := [Q\, \tau_{2 M' v} D]$ ($D \in \mathcal{A}_{v, h_0}^{++}$) is well-defined and extends to a bounded self-adjoint operator on $\mathcal{H}_{v, h_0}$ with $\|W_Q\| \le 1$. It commutes with the antiunitary conjugation $J$, and for every $y \in \mathbb{Z}^3$ with $y \cdot v = 0$, $U_y W_Q U_y^{-1} = W_{\tau_y Q}$. For any $M > 0$, the spectral truncation $W_Q^{[M]} := W_Q \mathbf{1}_{[-M, M]}(W_Q)$ (via Borel functional calculus) is self-adjoint, satisfies $\|W_Q^{[M]}\| \le \min(1, M)$, commutes with $J$, and satisfies $U_y W_Q^{[M]} U_y^{-1} = W_{\tau_y Q}^{[M]}$.*

*(b) Let $D = \sum_{\alpha} c_\alpha \sigma_{I_\alpha} \in \mathcal{A}_{v, h_0}^{++}$ be a finite linear combination of spin monomials with $|I_\alpha| \le d_0$ for every $\alpha$ and $\sum_\alpha |c_\alpha| \le K_0$. Fix an integer $m \ge 1$ with $m s > d_0$, and define the forward-sum bound*
$$
L_m := \max_{1 \le i \le s} \sum_{j = 0}^{2m - 1} \sum_{\substack{1 \le i' \le s \\ (j, i') \ne (0, i)}} G_\sigma\big(z_{i'} + 2 j M' v - z_i\big).
$$
*Then, for any $L \ge L_m$ with $L > 0$,*
$$
\|W_Q^m [D]\|_{\mathcal{H}_{v, h_0}}^2 \le K_0^2\, (2 m s + 2 d_0)^{2 d_0}\, \max\!\big(L^{m s - d_0}, L^{m s}\big).
$$
*Consequently, setting $M := 2 L^{s/2}$: if $M \ge 1$ then $W_Q^{[M]} = W_Q$; if $M < 1$ (so $L < 1$), then*
$$
\big\|(W_Q - W_Q^{[M]})[D]\big\|_{\mathcal{H}_{v, h_0}} \le K_0\, (2 m s + 2 d_0)^{d_0}\, 2^{1 - m}\, L^{s/2 - d_0/2},
$$
*and in either case (for $M \ge 1$ the second term may be dropped),*
$$
\big|\langle [D], W_Q [D] \rangle_{\mathcal{H}_{v, h_0}}\big| \le 2 L^{s/2}\, \|[D]\|_{\mathcal{H}_{v, h_0}}^2 + K_0^2\, (2 m s + 2 d_0)^{2 d_0}\, 2^{1 - 2m}\, L^{s/2 - d_0}\, \mathbf{1}_{\{M < 1\}}.
$$

*Proof.* (a) Since $S \subset \{x \cdot v > h_0\}$ and $M' \ge 1$, $Q\, \tau_{2 M' v} D \in \mathcal{A}_{v, h_0}^{++}$. For every $p \in \mathbb{Z}^3$, $\vartheta_{v, h}(p) = \vartheta_{v, h_0}(p) + 2 M' v$, so $\Theta_{v, h_0} Q = \tau_{-2 M' v} \Theta_{v, h} Q = \tau_{-2 M' v} Q$ (as $\vartheta_{v, h}(S) = S$ and $Q$ is real). For $E, D \in \mathcal{A}_{v, h_0}^{++}$, translation by $-2 M' v$ gives
$$
(E, Q\, \tau_{2 M' v} D) = \langle (\tau_{-2 M' v} \Theta_{v, h_0} E)(\tau_{-2 M' v} Q)\, D \rangle_{\beta_c} = \langle \Theta_{v, h_0}(Q\, \tau_{2 M' v} E)\, D \rangle_{\beta_c} = (Q\, \tau_{2 M' v} E, D).
$$
Iterating gives $W_Q^m [D] = \big[\big(\prod_{j=0}^{m-1} \tau_{2 j M' v} Q\big)\, \tau_{2 m M' v} D\big]$. Since $|Q| = 1$, the squared seminorm $q_m := (W_Q^m D, W_Q^m D)$ obeys $q_m \le \|D\|_\infty^2$ and $q_m^2 \le q_{m-1} q_{m+1}$, so just as in Lemma 2.3(b), $q_1 \le q_0$; hence $W_Q$ is well-defined and extends to a self-adjoint contraction on $\mathcal{H}_{v, h_0}$. Because $Q$ is real, $J W_Q = W_Q J$, so for every real continuous function $g$ on $[-1, 1]$, $J g(W_Q) = g(W_Q) J$ (by polynomial approximation). Taking a uniformly bounded sequence of real continuous functions $g_r(t) \to t \mathbf{1}_{[-M, M]}(t)$ pointwise on $[-1, 1]$ (for instance linear ramps on $[M, M + 1/r]$ and $[-M - 1/r, -M]$), $g_r(W_Q) \to W_Q^{[M]}$ strongly by the spectral theorem and dominated convergence, so $J W_Q^{[M]} = W_Q^{[M]} J$. The unitary intertwining $U_y W_Q U_y^{-1} = W_{\tau_y Q}$ is immediate on $\mathcal{A}_{v, h_0}^{++}$ and passes to $W_Q^{[M]}$ by the same limit.

(b) By symmetry of $W_Q$,
$$
\|W_Q^m [D]\|_{\mathcal{H}_{v, h_0}}^2 = \langle [D], W_Q^{2m} [D] \rangle_{\mathcal{H}_{v, h_0}} = \sum_{\alpha, \alpha'} \overline{c_\alpha}\, c_{\alpha'} \left\langle \sigma_{\vartheta_{v, h_0}(I_\alpha)} \left(\prod_{j=0}^{2m-1} \prod_{i=1}^s \sigma_{z_i + 2 j M' v}\right) \sigma_{I_{\alpha'} + 4 m M' v} \right\rangle_{\beta_c}.
$$
Fix $(\alpha, \alpha')$ and put $e := |I_\alpha| + |I_{\alpha'}| \le 2 d_0$. If $e$ is odd, the expectation vanishes by spin-flip symmetry (since $2 m s$ is even). If $e$ is even, apply Lemma 2.1(d) to the $2 m s + e$ spin labels (ordered with the $e$ end labels first, and the $2 m s$ interior labels $(j, i)$ in lexicographic order). Each pairing $\pi$ is uniquely determined by first choosing, for each of the $e$ end labels (in order, if not already paired to an earlier end label), its partner among the at most $2 m s + e$ labels—at most $(2 m s + 2 d_0)^{2 d_0}$ choices in total, since $2 m s + e \le 2 m s + 2 d_0$ and each pair involving an end label has $G_\sigma \le 1$—and then pairing the remaining $2 r$ interior labels among themselves. If $p \in \{0, \dots, e\}$ end labels pair with interior labels, then $p$ is even and $2 r = 2 m s - p$, so $m s - d_0 \le r \le m s$. For every interior label $(j, i)$, the sum of $G_\sigma$ over all lexicographically later interior labels $(j', i')$ is at most $L_m \le L$. By the Hafnian bound of Lemma 2.1(d), the sum over pairings of the remaining $2 r$ interior labels is at most $L^r \le \max(L^{m s - d_0}, L^{m s})$. Summing $|c_\alpha| |c_{\alpha'}|$ yields the first inequality.

Let $\mu_D$ be the spectral measure of $W_Q$ at $[D]$, supported in $[-1, 1]$ with total mass $\|[D]\|_{\mathcal{H}_{v, h_0}}^2$. If $M \ge 1$, then $\mathbf{1}_{[-M, M]} = 1$ on $[-1, 1]$, so $W_Q^{[M]} = W_Q$ and $|\langle [D], W_Q [D] \rangle| \le \|[D]\|^2 \le M \|[D]\|^2$. If $M < 1$, then $L < 1$ and $\max(L^{m s - d_0}, L^{m s}) = L^{m s - d_0}$. For $|t| > M$, we have $t^2 \le M^{2 - 2m} t^{2m}$ and $|t| \le M^{1 - 2m} t^{2m}$. Hence
$$
\big\|(W_Q - W_Q^{[M]})[D]\big\|_{\mathcal{H}_{v, h_0}}^2 = \int_{|t| > M} t^2\, d\mu_D(t) \le M^{2 - 2m} \|W_Q^m [D]\|_{\mathcal{H}_{v, h_0}}^2,
$$
and since $M^{2 - 2m} L^{m s - d_0} = 2^{2 - 2m} L^{(1 - m)s + m s - d_0} = 2^{2 - 2m} L^{s - d_0}$, taking square roots gives the second bound. Similarly,
$$
\big|\langle [D], W_Q [D] \rangle_{\mathcal{H}_{v, h_0}}\big| \le \int_{|t| \le M} M\, d\mu_D(t) + \int_{|t| > M} M^{1 - 2m} t^{2m}\, d\mu_D(t) \le M \|[D]\|_{\mathcal{H}_{v, h_0}}^2 + M^{1 - 2m} \|W_Q^m [D]\|_{\mathcal{H}_{v, h_0}}^2,
$$
and $M^{1 - 2m} L^{m s - d_0} = 2^{1 - 2m} L^{s/2 - d_0}$ gives the third bound. $\square$

---

## 3. Critical Spin and Energy Scale Bounds

### 3.1. Sliding-scale infrared bound and spin scale bounds

For $0 < \beta < \beta_c$, subcritical exponential decay [DCT16, Theorem 2.1] (together with [ADCS15, Proposition B.1]) gives $G_\beta(x) \le e^{-c(\beta)\|x\|_1}$, so the Fourier transform
$$
F_\beta(p) := \sum_{x \in \mathbb{Z}^3} G_\beta(x)\, e^{i p \cdot x} \qquad (p \in \mathbb{R}^3)
$$
converges absolutely and is real, continuous, $2\pi$-periodic in each coordinate, and $O_h$-invariant. Taking $Q_L = [-L, L]^3 \cap \mathbb{Z}^3$, we have $F_\beta(p) = \lim_{L \to \infty} |Q_L|^{-1} \langle |\sum_{x \in Q_L} e^{i p \cdot x} \sigma_x|^2 \rangle_\beta \ge 0$, and $(2\pi)^{-3} \int_{[-\pi, \pi]^3} F_\beta(p)\, dp = G_\beta(0) = 1$.

We first give a self-contained proof of the sliding-scale infrared bound of Aizenman and Duminil-Copin [ADC21, Propositions 5.3–5.4, Corollary 5.5, and Theorem 5.6, (5.24)] (see also the separate corrigendum [ADC24]), bounding the high-frequency tail directly from $\int_{\mathbb{T}^3} F_\beta = (2\pi)^3$ as in [Yu26, Section 4] (so that the classical infrared bound of [FSS76] is not invoked and the constant is independent of $\beta$).

**Lemma 3.1 (Spectral monotonicity and sliding-scale infrared bound).**

*(a) For every $0 < \beta < \beta_c$ and each $i \in \{1, 2, 3\}$, with the other two coordinates of $p \in [-\pi, \pi]^3$ fixed, $F_\beta(p)$ is nonincreasing in $|p_i|$ on $[0, \pi]$, while $(1 - \cos p_i) F_\beta(p)$ and $p_i^2 F_\beta(p)$ are nondecreasing in $|p_i|$ on $[0, \pi]$.*

*(b) There exists an absolute constant $C_{\mathrm{IR}} < \infty$ such that for all $0 < \beta \le \beta_c$ and all integers $1 \le \ell \le L$,*
$$
\frac{\chi_L(\beta)}{L^2} \le C_{\mathrm{IR}}\, \frac{\chi_\ell(\beta)}{\ell^2}, \qquad g_\beta(L) \le \frac{6\,\chi_L(\beta)}{L^3} \le \frac{6 C_{\mathrm{IR}}\,\chi_\ell(\beta)}{\ell^2 L}.
$$
*In particular, $g_\beta(L) \le 162 C_{\mathrm{IR}} / L$ for all $L \ge 1$ and $0 < \beta \le \beta_c$.*

*Proof.* Fix $0 < \beta < \beta_c$, $v \in \mathcal{V}_{18}$, and $k \in \mathbb{R}^3$ with $k \cdot v = 0$. Set $A_l(k) := \sum_{x \in \mathbb{Z}^3 : x \cdot v = l} G_\beta(x) e^{i k \cdot x}$. Since $G_\beta$ is real and invariant under $x \mapsto -x$ and $\vartheta_{v, 0}$, while $k \cdot \vartheta_{v, 0}(x) = k \cdot x$, each $A_l(k)$ is real and $A_{-l}(k) = A_l(k)$. Pick a $\mathbb{Z}$-basis $\{u_1, u_2\}$ of $\{x \in \mathbb{Z}^3 : x \cdot v = 0\}$ and $w_0 \in \mathbb{Z}^3$ with $w_0 \cdot v = 1$. For $L \ge 1$ and $i \ge 0$, set $S_{i, L} := \{i w_0 + n_1 u_1 + n_2 u_2 : |n_1|, |n_2| \le L\}$. Given $c_0, \dots, c_N \in \mathbb{C}$, apply Lemma 2.3(a) to $A := \sum_{i=0}^N c_i \sum_{x \in S_{i, L}} e^{i k \cdot x} \sigma_x \in \mathcal{A}_{v, 0}^+$ (and also to $h = -1/2$ when $v$ is axial, since $\mathcal{A}_{v, 0}^+ \subset \mathcal{A}_{v, -1/2}^+$). Dividing by $(2L + 1)^2$ and writing $z = x - \vartheta_{v, h}(y)$ (which satisfies $z \cdot v = i + j - 2h$ and $e^{-i k \cdot x + i k \cdot y} = e^{-i k \cdot z}$), for each fixed $z$ with $z \cdot v = i + j - 2h$ the fraction of $y \in S_{j, L}$ with $z + \vartheta_{v, h}(y) \in S_{i, L}$ lies in $[0, 1]$ and converges to $1$ as $L \to \infty$. By dominated convergence (since $G_\beta \in \ell^1(\mathbb{Z}^3)$) and reality of $A_l(k)$, the Hankel matrix $[A_{i+j}(k)]_{i, j \ge 0}$ is positive semidefinite for all $v \in \mathcal{V}_{18}$, and $[A_{1+i+j}(k)]_{i, j \ge 0}$ is also positive semidefinite for axial $v$.

Equipping polynomials $\mathbb{C}[t]$ with $(P, Q) := \sum_{i, j} \overline{p_i} q_j A_{i+j}(k)$, multiplication by $t$ is symmetric, and since $|A_l(k)| \le \|G_\beta\|_{\ell^1}$ is bounded, the log-convexity argument of Lemma 2.3(b) yields a self-adjoint contraction on the quotient-completion (positive when $v$ is axial). The spectral theorem at the vector $1$ gives a finite positive Borel measure $\mu_k$ on $[-1, 1]$ (on $[0, 1]$ for axial $v$) with $A_l(k) = \int \lambda^{|l|}\, d\mu_k(\lambda)$ for all $l \in \mathbb{Z}$. Since $|x \cdot v| \le \|x\|_1$, we have $|A_l(k)| \le C_\beta \rho^{|l|}$ with $\rho := e^{-c(\beta)/2} < 1$; for any $\rho' > \rho$, $\mu_k(\{|\lambda| > \rho'\}) \le (\rho')^{-2j} A_{2j}(k) \to 0$ as $j \to \infty$, so $\operatorname{supp} \mu_k \subset [-\rho, \rho]$. Summing $F_\beta(k + \theta v) = A_0(k) + 2 \sum_{l=1}^\infty A_l(k) \cos(l \theta)$ by Fubini's theorem gives, for all $\theta \in \mathbb{R}$,
$$
F_\beta(k + \theta v) = \int_{-\rho}^{\rho} \frac{1 - \lambda^2}{1 - 2\lambda \cos \theta + \lambda^2}\, d\mu_k(\lambda).
$$

(a) For $v = e_i$, $\operatorname{supp} \mu_k \subset [0, \rho]$ and $1 - 2\lambda \cos \theta + \lambda^2 = (1 - \lambda)^2 + 2\lambda(1 - \cos \theta)$. As $|\theta|$ increases on $[0, \pi]$, $w := 1 - \cos \theta$ increases on $[0, 2]$, so $((1 - \lambda)^2 + 2\lambda w)^{-1}$ decreases and $w / ((1 - \lambda)^2 + 2\lambda w)$ increases for every $\lambda \in [0, \rho]$. Since $\theta^2 / (1 - \cos \theta) = 2 ((\theta/2) / \sin(\theta/2))^2$ is also nondecreasing on $(0, \pi]$ (as $\frac{d}{du}(u / \sin u) = (\sin u - u \cos u)/\sin^2 u \ge 0$ on $(0, \pi/2]$), part (a) follows.

(b) First bound $F_\beta(\pi/2, 0, 0)$. For $\theta \in [\pi/8, 7\pi/8]$ and $\lambda \in [-1, 1]$, putting $\kappa_0 := \cos(\pi/8) < 1$, we have $1 - 2\lambda \cos \theta + \lambda^2 \ge (1 - \kappa_0)(1 + \lambda^2) + \kappa_0(1 - |\lambda|)^2 \ge 1 - \kappa_0$ and $1 - 2\lambda \cos \theta + \lambda^2 \le 4$. Thus $F_\beta(k + \theta v) \le \frac{4}{1 - \kappa_0} F_\beta(k + \theta' v)$ whenever $\theta, \theta' \in [\pi/8, 7\pi/8]$. For any $r, t, s \in [-\pi/16, \pi/16]$: moving $(\pi/2, 0, 0)$ by $t(e_1 + e_2)$ shifts $\theta = (p \cdot v)/(v \cdot v)$ from $\pi/4$ to $\pi/4 + t \in [3\pi/16, 5\pi/16]$; moving $(\pi/2 + t, t, 0)$ by $s(e_1 + e_3)$ shifts $\theta$ from $\pi/4 + t/2 \in [7\pi/32, 9\pi/32]$ to $\pi/4 + t/2 + s \in [5\pi/32, 11\pi/32]$; and moving $(\pi/2 + t + s, t, s)$ by $r e_1$ shifts $\theta$ from $\pi/2 + t + s \in [3\pi/8, 5\pi/8]$ to $\pi/2 + t + s + r \in [5\pi/16, 11\pi/16]$. All six values lie in $[\pi/8, 7\pi/8]$. Averaging over $(r, t, s) \in [-\pi/16, \pi/16]^3$ (the map $(r, t, s) \mapsto (\pi/2 + t + s + r, t, s)$ is injective into $[-\pi, \pi]^3$ with Jacobian $1$) gives
$$
F_\beta(\pi/2, 0, 0) \le \left(\frac{4}{1 - \kappa_0}\right)^3 \left(\frac{8}{\pi}\right)^3 \int_{[-\pi, \pi]^3} F_\beta(q)\, dq = \left(\frac{64}{1 - \kappa_0}\right)^3 =: C_*.
$$
By (a) and $O_h$-symmetry, $F_\beta(q) \le C_*$ for all $q \in [-\pi, \pi]^3$ with $\|q\|_\infty \ge \pi/2$.

Next, for $v = e_1 - e_2$ and $q = (q_1, q_2, q_3)$, since $1 + e^{i\pi(x_1 + x_2)} = 2\,\mathbf{1}_{\{x_1 - x_2 \text{ even}\}}$, setting $k = \frac{q_1 + q_2}{2}(e_1 + e_2) + q_3 e_3 \perp v$ and using $A_{2m}(k) = \int_{-\rho}^\rho (\lambda^2)^{|m|}\, d\mu_k(\lambda)$ yields
$$
F_\beta(q) + F_\beta(q + (\pi, \pi, 0)) = 2 \sum_{m \in \mathbb{Z}} A_{2m}(k)\, e^{i m (q_1 - q_2)} = 2 \int_{-\rho}^{\rho} \frac{1 - \lambda^4}{(1 - \lambda^2)^2 + 2\lambda^2(1 - \cos(q_1 - q_2))}\, d\mu_k(\lambda),
$$
which is nonincreasing in $|q_1 - q_2| \in [0, \pi]$ at fixed $q_1 + q_2$ and $q_3$. For any $q \in \mathbb{R}^3$ with $\|q\|_1 \le \pi/2$, by evenness assume $q_1, q_2, q_3 \ge 0$. Since $|q_1 - q_2| \le q_1 + q_2 \le \pi/2$ and $F_\beta \ge 0$, we obtain $F_\beta(q_1, q_2, q_3) + F_\beta(q_1 - \pi, q_2 - \pi, q_3) \ge F_\beta(q_1 + q_2, 0, q_3)$. As $q_1 - \pi \in [-\pi, -\pi/2]$, the second term is at most $C_*$. Repeating in coordinates $(1, 3)$ gives $F_\beta(q) \ge F_\beta(\|q\|_1, 0, 0) - 2 C_*$.

For any integer $L \ge 1$, counting nonnegative triples with $y_1 + y_2 + y_3 \le L$ gives $|\{y \in \mathbb{Z}^3 : \|y\|_1 \le L\}| \ge \binom{L+3}{3} > L^3 / 6$, so Lemma 2.4 gives $\chi_L(\beta) \ge (L^3 / 6) g_\beta(L)$, i.e., $g_\beta(L) \le 6 \chi_L(\beta) / L^3$. Put $\tilde\chi_L := \sum_{x \in \mathbb{Z}^3} e^{-\|x\|_2^2 / (4 L^2)} G_\beta(x)$. Clearly $\tilde\chi_L \ge e^{-3/4} \chi_L(\beta)$ and $\tilde\chi_L \ge G_\beta(0) = 1$. For $\|x\|_\infty > L$, $G_\beta(x) \le g_\beta(L) \le 6 \chi_L(\beta) / L^3$, and $\sum_{n \in \mathbb{Z}} e^{-n^2 / (4 L^2)} \le 1 + 2 \int_0^\infty e^{-t^2 / (4 L^2)}\, dt = 1 + 2\sqrt{\pi} L \le 5 L$, so $\tilde\chi_L \le (1 + 6 \cdot 125) \chi_L(\beta) = 751 \chi_L(\beta)$.

By Poisson summation, $\sum_{n \in \mathbb{Z}} e^{-n^2 / (4 L^2)} e^{-i n t} = 2\sqrt{\pi} L \sum_{m \in \mathbb{Z}} e^{-L^2 (t + 2\pi m)^2}$. For $t \in [-\pi, \pi]$ and $L \ge 1$, we have $|t + 2\pi m| \ge |t|$ for all $m \in \mathbb{Z}$, and for $|m| \ge 2$, $(t + 2\pi m)^2 - t^2 \ge ((2|m| - 1)^2 - 1)\pi^2 \ge 4\pi^2 |m|$. Since $4\pi^2 > 36$ and $e^4 > 16$, $2 \sum_{m \ge 2} e^{-4\pi^2 m} < 1$, so $e^{-L^2 t^2} \le \sum_{m \in \mathbb{Z}} e^{-L^2 (t + 2\pi m)^2} \le 4 e^{-L^2 t^2}$. By Parseval (and $F_\beta \ge 0$),
$$
\pi^{-3/2} L^3 I_L \le \tilde\chi_L \le 64 \pi^{-3/2} L^3 I_L, \qquad I_L := \int_{[-\pi, \pi]^3} e^{-L^2 \|p\|_2^2} F_\beta(p)\, dp.
$$
By (a), for any fixed $p_2, p_3$,
$$
\int_{\pi/(6L)}^{\pi} e^{-L^2 p_1^2} F_\beta(p_1, p_2, p_3)\, dp_1 \le F_\beta\!\left(\frac{\pi}{6L}, p_2, p_3\right) \frac{\sqrt{\pi}}{2 L} \le \frac{3 e^{\pi^2 / 36}}{\sqrt{\pi}} \int_0^{\pi/(6L)} e^{-L^2 p_1^2} F_\beta(p_1, p_2, p_3)\, dp_1.
$$
Applying this in each of the three coordinates gives $I_L \le C_0 \int_{B_L} e^{-L^2 \|p\|_2^2} F_\beta(p)\, dp$, where $B_L := [-\pi/(6L), \pi/(6L)]^3$ and $C_0 := (1 + 3 e^{\pi^2/36}/\sqrt{\pi})^3$. Now let $1 \le \ell \le L$. For $p \in B_L \setminus \{0\}$, set $q := (L/\ell) p \in [-\pi/(6\ell), \pi/(6\ell)]^3 \subset [-\pi/6, \pi/6]^3$, so $\|q\|_1 \le \pi/2$ and $\|p\|_\infty \le \|q\|_1 \le (3L/\ell)\|p\|_\infty$. By (a) and the diagonal comparison above,
$$
F_\beta(p) \le F_\beta(\|p\|_\infty, 0, 0) \le \left(\frac{\|q\|_1}{\|p\|_\infty}\right)^2 F_\beta(\|q\|_1, 0, 0) \le 9\left(\frac{L}{\ell}\right)^2 \big(F_\beta(q) + 2 C_*\big).
$$
Changing variables $q = (L/\ell) p$ ($dp = (\ell/L)^3 dq$) gives
$$
L^3 I_L \le 9 C_0 \left(\frac{L}{\ell}\right)^2 \ell^3 \int_{[-\pi, \pi]^3} e^{-\ell^2 \|q\|_2^2} \big(F_\beta(q) + 2 C_*\big)\, dq \le 9 C_0 \left(\frac{L}{\ell}\right)^2 \big(\ell^3 I_\ell + 2 C_* \pi^{3/2}\big).
$$
Since $\ell^3 I_\ell \le \pi^{3/2} \tilde\chi_\ell$ and $1 \le \tilde\chi_\ell$, we obtain $\tilde\chi_L \le C (L/\ell)^2 \tilde\chi_\ell$ and hence $\chi_L(\beta)/L^2 \le C_{\mathrm{IR}} \chi_\ell(\beta)/\ell^2$ for an absolute constant $C_{\mathrm{IR}}$. Taking $\ell = 1$ gives $\chi_1(\beta) \le |\Lambda_1| = 27$, so $g_\beta(L) \le 162 C_{\mathrm{IR}} / L$. Letting $\beta \uparrow \beta_c$ in the finite sums $\chi_L(\beta), \chi_\ell(\beta)$ extends (b) to $\beta = \beta_c$. $\square$

Next we re-prove the Fourier lower bound and boundary linear-prediction lemma of Shmalo [Shm26, Lemmas 14–15] (the latter adapted from Huang [Hua26a, Proposition 7.1 and Corollary 7.2] using [DSS23, Corollary 1.3]). For finitely supported real vectors $f, h$, write $G_\Gamma(f, h) := \sum_{x, y} f(x) G_\Gamma(x, y) h(y)$ and $G_\beta(f, h) := \sum_{x, y} f(x) G_\beta(x - y) h(y)$.

**Lemma 3.2 (Fourier lower bound and boundary linear prediction).**

*(a) For every $0 < \beta \le \beta_c$, every finite $\Lambda \subset \mathbb{Z}^3$, and every $c : \Lambda \to \mathbb{C}$,*
$$
\sum_{x, y \in \Lambda} \overline{c_x}\, c_y\, G_{\Lambda, \beta}(x, y) \ge \frac{1}{2}\operatorname{sech}^2(6\beta_c) \sum_{x \in \Lambda} |c_x|^2.
$$
*Consequently, for $0 < \beta < \beta_c$, $F_\beta(k) \ge \frac{1}{2}\operatorname{sech}^2(6\beta_c)$ for all $k \in \mathbb{R}^3$. Moreover, there is an absolute constant $c_F > 0$ such that for all $0 < \beta < \beta_c$, all integers $R \ge 1$, and all $k \in \mathbb{R}^3$ with $\|k\|_\infty \le 1/R$, one has $F_\beta(k) \ge c_F \chi_R(\beta)$.*

*(b) Let $\Gamma = (V, E)$ be a finite simple graph with couplings $J_e \ge 0$, let $D \subset V$ be nonempty, and let $f, h : V \to [0, \infty)$ be supported in two distinct connected components of the graph $\Gamma'$ obtained from $\Gamma$ by deleting every edge incident to $D$. Then*
$$
2\, G_\Gamma(f, h) \le \sup\left\{\frac{G_\Gamma(b, f + h)^2}{G_\Gamma(b, b)} : b : V \to \mathbb{R},\; b \ne 0,\; \operatorname{supp} b \subset D\right\}.
$$

*Proof.* (a) Partition $\Lambda = \Lambda_{\mathrm{e}} \sqcup \Lambda_{\mathrm{o}}$ by the parity of $x_1 + x_2 + x_3$, and set $Z := \sum_{x \in \Lambda} c_x \sigma_x$. Conditioned on $\sigma|_{\Lambda_{\mathrm{o}}}$, the spins $(\sigma_x)_{x \in \Lambda_{\mathrm{e}}}$ are mutually independent with $\mathbb{E}[\sigma_x \mid \sigma|_{\Lambda_{\mathrm{o}}}] = \tanh(\beta \sum_{y \in \Lambda, y \sim x} \sigma_y)$, whose modulus is at most $\tanh(6\beta_c)$. By the law of total variance, $\mathbb{E}[|Z|^2] \ge \mathbb{E}[\mathbb{E}[|Z - \mathbb{E}[Z \mid \sigma|_{\Lambda_{\mathrm{o}}}]|^2 \mid \sigma|_{\Lambda_{\mathrm{o}}}]] \ge \operatorname{sech}^2(6\beta_c) \sum_{x \in \Lambda_{\mathrm{e}}} |c_x|^2$. Averaging with the symmetric bound obtained by conditioning on $\sigma|_{\Lambda_{\mathrm{e}}}$ proves the first inequality. Taking $c_x = |Q_L|^{-1/2} e^{i k \cdot x} \mathbf{1}_{x \in Q_L}$, letting $\Lambda \uparrow \mathbb{Z}^3$, and then letting $L \to \infty$ gives $F_\beta(k) \ge \frac{1}{2}\operatorname{sech}^2(6\beta_c)$ for $\beta < \beta_c$.

For the second bound, let $D_m(t) := m^{-1} |\sum_{j=0}^{m-1} e^{i j t}|^2 = \sum_{|j| < m} (1 - |j|/m) e^{i j t} \ge 0$ be the Fejér kernel, so $(2\pi)^{-1} \int_{-\pi}^\pi D_m(t)\, dt = 1$. Since $G_\beta \ge 0$,
$$
\int_{[-\pi, \pi]^3} F_\beta(q) \prod_{i=1}^3 D_{2R}(q_i)\, \frac{dq}{(2\pi)^3} = \sum_{x \in \mathbb{Z}^3} G_\beta(x) \prod_{i=1}^3 \left(1 - \frac{|x_i|}{2R}\right)_+ \ge \frac{\chi_R(\beta)}{8}.
$$
Let $A \ge 4$ be an integer. For $0 < |t| \le 1/(AR)$, $|AR t / 2| \le 1/2 < \pi/2$, so $|\sin(AR t / 2)| \ge AR |t| / \pi$ and $|\sin(t/2)| \le |t|/2$, giving $D_{AR}(t) \ge (4/\pi^2) AR \ge \frac{2}{5} AR$ (also at $t = 0$, where $D_{AR}(0) = AR$), while $D_{2R}(t) \le 2R$; thus $D_{2R}(t) \le \frac{5}{A} D_{AR}(t)$. Replacing one factor $D_{2R}(q_i)$ by $D_{AR}(q_i)$ yields at most $\sum_{|x_i| \le AR,\, |x_j| \le 2R\, (j \ne i)} G_\beta(x)$. By Lemma 3.1(b) and Lemma 2.3(c), this is at most
$$
\chi_{2R}(\beta) + 2 \sum_{j = 2R + 1}^{AR} (4R + 1)^2 g_\beta(j) \le 4 C_{\mathrm{IR}} \chi_R(\beta) + 300 C_{\mathrm{IR}} \chi_R(\beta) \sum_{j = 2R + 1}^{AR} \frac{1}{j} \le C_1 (1 + \log A)\, \chi_R(\beta).
$$
Hence the union of the three strips $\{|q_i| \le 1/(AR)\}$ contributes at most $\frac{15 C_1 (1 + \log A)}{A} \chi_R(\beta)$. Fix an absolute integer $A \ge 4$ so that this is at most $\chi_R(\beta)/16$. Since the product Fejér kernel is a probability density on $[-\pi, \pi]^3$, there exists $q \in [-\pi, \pi]^3$ with $|q_i| \ge 1/(AR)$ for all $i$ and $F_\beta(q) \ge \chi_R(\beta)/16$. Given $k$ with $\|k\|_\infty \le 1/R$, change $q_i$ to $k_i$ one coordinate at a time using Lemma 3.1(a): if $|k_i| \le |q_i|$, $F_\beta$ does not decrease; if $|q_i| < |k_i| \le 1/R$, then $F_\beta$ drops by at most the factor $(q_i / k_i)^2 \ge A^{-2}$. Thus $F_\beta(k) \ge (16 A^6)^{-1} \chi_R(\beta)$.

(b) For any coupling vector $K = (K_e)_{e \in E} \in [0, \infty)^E$, every configuration in $\{-1, 1\}^V$ has positive probability, so the covariance matrix $M_D(K) := (G_K(u, v))_{u, v \in D}$ is strictly positive definite (if $\sum_{u \in D} b_u \sigma_u \equiv 0$, flipping one spin gives $b_u = 0$). Hence
$$
P(K) := \inf_{\operatorname{supp} b \subset D} G_K(f + h - b, f + h - b) = G_K(f + h, f + h) - \sup_{\substack{b \ne 0 \\ \operatorname{supp} b \subset D}} \frac{G_K(b, f + h)^2}{G_K(b, b)}
$$
has a unique minimizer $b^*(K)$ depending smoothly on $K$, characterized by $G_K(W, u) = 0$ for all $u \in D$, where $W := f + h - b^*(K)$. For any edge $e = \{u, v\}$ with $u \in D$, writing $\sigma_W := \sum_{x \in V} W_x \sigma_x$ and differentiating $P(K)$ using $G_K(W, \partial_{K_e} b^*) = 0$ gives
$$
\partial_{K_e} P(K) = \langle \sigma_u \sigma_v \sigma_W^2 \rangle_K - \langle \sigma_u \sigma_v \rangle_K \langle \sigma_W^2 \rangle_K.
$$
Let $c(t) := \langle \sigma_u \sigma_v \rangle_{K, tW} - \langle \sigma_u \rangle_{K, tW} \langle \sigma_v \rangle_{K, tW}$ be the covariance in the model with external field $g_x = t W_x$ ($t \in \mathbb{R}$). Since odd moments vanish at $t = 0$, $c''(0) = \langle \sigma_u \sigma_v \sigma_W^2 \rangle_K - \langle \sigma_u \sigma_v \rangle_K \langle \sigma_W^2 \rangle_K - 2 G_K(W, u) G_K(W, v) = \partial_{K_e} P(K)$ (as $G_K(W, u) = 0$). By [DSS23, Corollary 1.3, (1.4)], $c(t) \le c(0)$ for all $t \in \mathbb{R}$, so $c''(0) \le 0$. Interpolating linearly from the couplings $K'$ of $\Gamma'$ to $J$ (increasing only edges incident to $D$) gives $P(J) \le P(K')$. Taking $b = 0$ in $\Gamma'$, using independence of the components carrying $f$ and $h$, and applying Lemma 2.1(b) (since $f, h \ge 0$), we get $P(K') \le G_{\Gamma'}(f, f) + G_{\Gamma'}(h, h) \le G_\Gamma(f, f) + G_\Gamma(h, h)$. Since $G_\Gamma(f + h, f + h) - G_\Gamma(f, f) - G_\Gamma(h, h) = 2 G_\Gamma(f, h)$, rearranging proves (b). $\square$

For $0 < \beta \le \beta_c$ and integers $R \ge 0$, set $S_R(\beta) := \sum_{j=0}^R (j + 2) g_\beta(j)$ and $S_R := S_R(\beta_c)$. We record the deduction of [DCP25, Theorem 1.3, (1.13)] from [DCP25, Theorem 1.2, (1.12)] using the positive-operator gradient bound (as in [Dam26, proof.md Section 2], avoiding any positivity assumption on a signed transverse spectral measure).

**Lemma 3.3 (Critical lower bound from [DCP25, Theorem 1.2]).** *There exist constants $c_{\mathrm{DCP}} > 0$ and $R_1 \in \mathbb{Z}_{\ge 4}$ such that for every integer $r \ge R_1$,*
$$
g_\sigma(r) \ge \frac{c_{\mathrm{DCP}}}{r\, S_{4r}}.
$$

*Proof.* By [DCT16, Section 2.2, item 4], for every finite $S \subset \mathbb{Z}^3$ containing $0$, $\beta_c \sum_{x \in S, y \notin S, x \sim y} \langle \sigma_0 \sigma_x \rangle_{S, \beta_c} \ge \tanh(\beta_c) \sum_{x \in S, y \notin S, x \sim y} \langle \sigma_0 \sigma_x \rangle_{S, \beta_c} \ge 1 > 1/2$, so the sharp length $L(\beta_c)$ of [DCP25, Definition 1.1] is $\infty$. Let $c_0, N_0 > 0$ be the constants of [DCP25, Theorem 1.2, (1.12)] for $d = 3$, set $R_1 := \max(\lceil N_0 \rceil, 4)$, and apply (1.12) at $\beta = \beta_c$ with $n = 4r$ ($r \ge R_1$), where $\mathcal{R}_{4r}(x) = (8r - x_1, x_2, x_3)$.

First note a gradient bound: in the OS space built on $\mathcal{A}_{e_1, 0}^+$ (as in Lemma 2.3(c)), $0 \le T \le I$ implies $T^m(I - T) \ge 0$ for every $m \ge 0$. For any $x_\perp \in \mathbb{Z}^2$, Cauchy–Schwarz for the positive semidefinite form $(u, T^m(I - T) u')$ applied to $[\sigma_{(0, 0)}]$ and $[\sigma_{(0, x_\perp)}]$ gives $|G_\sigma(m, x_\perp) - G_\sigma(m + 1, x_\perp)| \le g_\sigma(m) - g_\sigma(m + 1)$. By convexity of $g_\sigma$, for $m \ge 2$, $g_\sigma(m) - g_\sigma(m + 1) \le (m - \lfloor m/2 \rfloor)^{-1} (g_\sigma(\lfloor m/2 \rfloor) - g_\sigma(m)) \le \frac{2}{m} g_\sigma(\lfloor m/2 \rfloor)$.

Note that the reflection-parity argument of Lemma 2.4 applied across the axial site mirror $x_1 = 4r$ gives $0 \le G_\sigma(x) - G_\sigma(\mathcal{R}_{4r}(x)) \le G_\sigma(x)$ for every $x \in \Lambda_{4r}$ (trivial when $x_1 = 4r$), so summing over all ordered pairs $(x, y) \in \Lambda_{4r}^2$ with $y \sim x$ upper-bounds the sum in (1.12). Split according to $x_1$:
- For $-4r \le x_1 \le 2r$: $y_1 \le 2r + 1$, so $\|y - \mathcal{R}_{4r}(y)\|_\infty = 2(4r - y_1) \ge 4r - 2 \ge r$, giving $G_\sigma(y - \mathcal{R}_{4r}(y)) \le g_\sigma(r)$. Summing over $x$ and its at most $6$ neighbors $y$ yields at most $6 \chi_{4r} g_\sigma(r)$.
- For $2r < x_1 \le 4r$: telescoping the gradient bound over $m = x_1, \dots, 8r - x_1 - 1$ (each satisfying $m \ge 2r + 1$, so $\lfloor m/2 \rfloor \ge r$ and $2/m \le 1/r$) gives $|G_\sigma(x) - G_\sigma(\mathcal{R}_{4r}(x))| \le \frac{2(4r - x_1)}{r} g_\sigma(r)$. Since $y \in \Lambda_{4r}$ and $y \sim x$, $k := 2(4r - y_1)$ lies in $\{0, 2, \dots, 4r\}$ and $2(4r - x_1) \le k + 2$. For each $k$ there are $(8r + 1)^2 \le 81 r^2$ choices of $(y_2, y_3)$ and at most $6$ neighbors $x$, yielding at most $486 r g_\sigma(r) S_{4r}$.

Finally, since $|\{x \in \mathbb{Z}^3 : \|x\|_\infty = j\}| = (2j + 1)^3 - (2j - 1)^3 = 24 j^2 + 2 \le 26 j^2$ for $j \ge 1$, Lemma 2.3(c) gives $\chi_M(\beta) \le 1 + \sum_{j=1}^M 26 j^2 g_\beta(j) \le 26 M S_M(\beta)$ for every $M \ge 1$. Applying this at $M = 4r$ gives $c_0 / \beta_c \le (6 \cdot 104 + 486) r g_\sigma(r) S_{4r} = 1110 r g_\sigma(r) S_{4r}$. $\square$

*Proof of Proposition 1.3.* We follow [Shm26, Theorem 16] to prove $g_\sigma(20 R) \le C_2 R^2 g_\sigma(R)^2 / S_R$ and $g_\sigma(R) \ge c R^{-3/2}$, and then iterate the same inequality to deduce $R^2 g_\sigma(R) \ge c S_R$ (compare [Hua26b, Theorem 3.2, (3.9)]).

Fix $0 < \beta < \beta_c$ and an integer $R \ge 10$. Choose a smooth $\phi \in C_c^\infty((-1, 1)^3)$ with $\phi \ge 0$, $\phi(0) = 1$, and $\phi \ge 1/2$ on $[-1/2, 1/2]^3$, and define $f(x) := \phi(x/R) / Z_R$ and $h(x) := f(x - 8 R e_1)$ on $\mathbb{Z}^3$, where $Z_R := \sum_{x \in \mathbb{Z}^3} \phi(x/R) \ge c_\phi R^3$ for all $R \ge 10$. Let $D := \{x \in \mathbb{Z}^3 : \|x\|_\infty = 4R\}$. For every integer $L \ge 10 R$, deleting all edges incident to $D$ in $\Lambda_L$ separates $\operatorname{supp} f \subset \Lambda_R$ from $\operatorname{supp} h \subset 8 R e_1 + \Lambda_R$. Apply Lemma 3.2(b) on $\Lambda_L$; since $D$ is finite and $(G_{\Lambda_L, \beta}(u, v))_{u, v \in D} \succeq \frac{1}{2}\operatorname{sech}^2(6\beta_c) I$ uniformly in $L$ by Lemma 3.2(a), the supremum equals $v_L^\top M_L^{-1} v_L$ and converges as $L \to \infty$ to give
$$
2\, G_\beta(f, h) \le \sup\left\{\frac{G_\beta(b, f + h)^2}{G_\beta(b, b)} : b : \mathbb{Z}^3 \to \mathbb{R},\; b \ne 0,\; \operatorname{supp} b \subset D\right\}.
$$
For $x \in \operatorname{supp} f$ and $y \in \operatorname{supp} h$, $\|x - y\|_1 \le 10 R + 2 R + 2 R = 14 R \le 20 R$, so Lemma 2.4 gives $G_\beta(f, h) \ge g_\beta(20 R)$.

Put $\psi := G_\beta * (f + h)$. Fix $\rho_0 \in C_c^\infty((-1, 1))$ with $0 \le \rho_0 \le 1$ and $\rho_0 = 1$ on $[-1/2, 1/2]$, and $\chi_0 \in C_c^\infty((-5, 5))$ with $0 \le \chi_0 \le 1$ and $\chi_0 = 1$ on $[-9/2, 9/2]$. For each integer $1 \le s \le R$, define
$$
\theta_s(x) := \left(\prod_{i=1}^3 \chi_0(x_i / R)\right)\left(1 - \prod_{i=1}^3 \big(1 - \rho_0((x_i - 4R)/s)\big)\big(1 - \rho_0((x_i + 4R)/s)\big)\right).
$$
Then $\theta_s = 1$ on $D$, and $\operatorname{supp} \theta_s \subset \{x : \|x\|_\infty < 5R \text{ and } \min_i \big||x_i| - 4R\big| < s\}$. The $1$-step neighborhood $U_s$ of $\operatorname{supp} \theta_s \cap \mathbb{Z}^3$ has at most $6 (2s + 3)(10 R + 3)^2 \le C R^2 s$ sites, and every $x$ in the $3$-step neighborhood of $\operatorname{supp} \theta_s$ has $\|x - y\|_\infty \ge 2R - 3 \ge R$ for all $y \in \operatorname{supp} f \cup \operatorname{supp} h$ (since some $|x_i| \ge 3R - 3$ and $x_1 \le 5R + 3$). Let $(\Delta u)(x) := \sum_{y \sim x} (u(y) - u(x))$ be the lattice Laplacian, with Fourier symbol $-\omega(k)$ where $\omega(k) := 2 \sum_{i=1}^3 (1 - \cos k_i) = 4 \sum_{i=1}^3 \sin^2(k_i / 2)$. On $U_s$, finite differences of $\theta_s$ of order $j \le 2$ are bounded by $C s^{-j}$ (as $s \le R$), and moving finite differences of $\psi$ of order $j \le 2$ onto $f + h$ (whose $j$-th difference has $\ell^1$ norm $O(R^{-j})$ and support within distance $2$ of $\operatorname{supp} f \cup \operatorname{supp} h$) gives, by Lemma 2.3(c), $|\psi(x)| \le 2 g_\beta(R)$ and $j$-th differences of $\psi$ bounded by $C R^{-j} g_\beta(R) \le C s^{-j} g_\beta(R)$. By the discrete product rule, $|(1 - s^2 \Delta)(\theta_s \psi)(x)| \le C g_\beta(R)$ on $U_s$ and vanishes off $U_s$, so $\|(1 - s^2 \Delta)(\theta_s \psi)\|_{\ell^2}^2 \le C R^2 s\, g_\beta(R)^2$.

For any nonzero $b$ supported on $D$, $G_\beta(b, f + h) = \sum_x b(x) (\theta_s \psi)(x)$. Writing $\hat u(k) := \sum_x u(x) e^{i k \cdot x}$, Plancherel and Cauchy–Schwarz give
$$
G_\beta(b, f + h)^2 \le C R^2 s\, g_\beta(R)^2 \int_{[-\pi, \pi]^3} |\hat b(k)|^2 \big(1 + s^2 \omega(k)\big)^{-2}\, \frac{dk}{(2\pi)^3}.
$$
Let $1 = s_0 < s_1 < \dots < s_p = R$ list $\{2^j : 0 \le j, 2^j \le R\} \cup \{R\}$ in increasing order, and put $d_{s_0} := \chi_1(\beta)$ and $d_{s_r} := \chi_{s_r}(\beta) - \chi_{s_{r-1}}(\beta) \ge 0$ for $r \ge 1$. Every $x \in \mathbb{Z}^3$ with $\|x\|_1 = j \le R$ first lies in $\Lambda_{s_r}$ for some $s_r \le 2(j + 1)$ (since $s_r \le 2 s_{r-1}$ for all $r \ge 1$). Since $|\{x : \|x\|_1 = j\}| \ge \binom{j+2}{2} = \frac{1}{2}(j+1)(j+2)$, Lemma 2.4 yields
$$
\sum_{r=0}^p \frac{d_{s_r}}{s_r} \ge \sum_{j=0}^R \frac{1}{2(j + 1)} \binom{j + 2}{2} g_\beta(j) = \frac{1}{4}\, S_R(\beta).
$$
On the other hand, we claim $\sum_{r=0}^p d_{s_r} (1 + s_r^2 \omega(k))^{-2} \le C' F_\beta(k)$ uniformly in $k \in [-\pi, \pi]^3$ and $0 < \beta < \beta_c$ (with $C'$ depending only on $\beta_c$). At $k = 0$ the sum is $\chi_R(\beta) \le F_\beta(0)$. If $0 < \|k\|_\infty \le 1$, set $N := \lfloor 1 / \|k\|_\infty \rfloor \ge 1$, so $\|k\|_\infty \in (\frac{1}{N+1}, \frac{1}{N}]$ and $\omega(k) \ge \frac{4}{\pi^2} \|k\|_\infty^2 \ge \frac{1}{\pi^2 N^2}$. The terms with $s_r \le N$ sum to at most $\chi_N(\beta)$; for $s_r > N$, Lemma 3.1(b) gives $d_{s_r} \le \chi_{s_r}(\beta) \le C_{\mathrm{IR}} (s_r / N)^2 \chi_N(\beta)$, so $d_{s_r} (1 + s_r^2 \omega(k))^{-2} \le C_{\mathrm{IR}} \pi^4 (N / s_r)^2 \chi_N(\beta)$. Since the $s_r > N$ are distinct powers of $2$ plus possibly $R$, $\sum_{s_r > N} (N / s_r)^2 \le \frac{4}{3} + 1 < 3$, and Lemma 3.2(a) gives $\chi_N(\beta) \le c_F^{-1} F_\beta(k)$. If $1 < \|k\|_\infty \le \pi$, then $\omega(k) \ge 4/\pi^2$ and $d_{s_r} \le 27 C_{\mathrm{IR}} s_r^2$, so the sum is at most $C \sum_{r=0}^p s_r^{-2} \le C'' \le C' F_\beta(k)$ by Lemma 3.2(a).

Multiplying the Plancherel bound by $d_{s_r} / s_r$, summing over $r$, and noting $\int_{[-\pi, \pi]^3} |\hat b(k)|^2 F_\beta(k)\, \frac{dk}{(2\pi)^3} = G_\beta(b, b)$ gives $G_\beta(b, f + h)^2 S_R(\beta) \le C_2 R^2 g_\beta(R)^2 G_\beta(b, b)$, hence $g_\beta(20 R) \le C_2 R^2 g_\beta(R)^2 / S_R(\beta)$. Letting $\beta \uparrow \beta_c$ yields, for all integers $R \ge 10$,
$$
g_\sigma(20 R) \le \frac{C_2\, R^2 g_\sigma(R)^2}{S_R}.
$$

Now apply Lemma 3.3 at $r = 20 R$ for $R \ge R_0 := \max(10, R_1)$. By monotonicity of $g_\sigma$, $S_R \ge g_\sigma(R) \sum_{j=0}^R (j + 2) \ge \frac{1}{2} R^2 g_\sigma(R)$, while $S_{80 R} - S_R = \sum_{j = R+1}^{80 R} (j + 2) g_\sigma(j) \le 80 R \cdot 82 R\, g_\sigma(R) \le 13120\, S_R$. Hence $g_\sigma(20 R) \ge c_1 / (R S_R)$. Comparing with the upper bound cancels $S_R$ and gives $R^3 g_\sigma(R)^2 \ge c_1 / C_2$, so $g_\sigma(R) \ge c_2 R^{-3/2}$ for all $R \ge R_0$ (and for $1 \le R < R_0$ by shrinking $c_2$, since $g_\sigma(R) \ge (\tanh \beta_c)^R > 0$).

Next, for $R \ge R_0$, put $R_k := 20^k R$ and $u_k := R_k^2 g_\sigma(R_k) / S_{R_k}$ ($k \ge 0$). Since $S_{R_{k+1}} \ge S_{R_k}$,
$$
u_{k+1} = \frac{400 R_k^2 g_\sigma(20 R_k)}{S_{20 R_k}} \le 400 C_2\, u_k^2.
$$
If $400 C_2 u_0 \le 1/2$, induction yields $400 C_2 u_k \le 2^{-2^k}$ for all $k \ge 0$. Yet Lemma 3.1(b) gives $S_M \le 2 + \sum_{j=1}^M (j + 2) \frac{162 C_{\mathrm{IR}}}{j} \le C_3 M$, so $u_k \ge (c_2 / C_3) R_k^{-1/2} = (c_2 / C_3) R^{-1/2} 20^{-k/2}$, a contradiction for large $k$. Thus $R^2 g_\sigma(R) \ge c_3 S_R$ for all $R \ge R_0$, and hence (shrinking $c_3$) for all $R \ge 1$.

Consequently, for every $R \ge 1$, $\frac{1}{6} R^3 g_\sigma(R) \le \chi_R \le 26 R S_R \le (26 / c_3) R^3 g_\sigma(R)$. For all $1 \le r \le R$, we get $R^2 g_\sigma(R) \ge c_3 S_R \ge c_3 S_r \ge \frac{c_3}{2} r^2 g_\sigma(r)$, and by Lemma 3.1(b), $g_\sigma(R) \le 6 C_{\mathrm{IR}} \chi_r / (r^2 R) \le (156 C_{\mathrm{IR}} / c_3) (r / R) g_\sigma(r)$. The pointwise bounds on $G_\sigma(x)$ follow from Lemma 2.4 and $G_\sigma(0) = 1$. $\square$

### 3.2. Energy scale bounds, the 1D-segment Aizenman–Graham bound, and densities

We first re-prove the spin-to-energy lower bound and the sub-unitarity scale decay of $g_\varepsilon$ from Damböck [Dam26, proof.md (VII)–(VIII) and density.md (D3), (D5)–(D8)].

**Lemma 3.4 (Spin-to-energy lower bound and sub-unitarity decay).**

*(a) There exist constants $0 < c_\varepsilon \le C_\varepsilon < \infty$ such that for every integer $m \ge 4$,*
$$
c_\varepsilon\, \frac{g_\sigma(m)^2}{m^2} \le g_\varepsilon(m) \le C_\varepsilon\, m^{-2}.
$$

*(b) For every $\theta \in (0, 1)$, there exists $C_\theta < \infty$ such that for all integers $m \ge n \ge 4$,*
$$
g_\varepsilon(m) \le C_\theta \left(\frac{n}{m}\right)^\theta g_\varepsilon(n).
$$

*Proof.* (a) For the upper bound, expand $g_\varepsilon(m) = \sum_{e, e'} \operatorname{Cov}_{\beta_c}(\sigma_0 \sigma_e, \sigma_{m e_1} \sigma_{m e_1 + e'})$ over the $36$ pairs of signed unit vectors $e, e'$. By Lemma 2.1(c) and Lemma 2.3(c), each term is at most $2 g_\sigma(m - 2)^2 \le C m^{-2}$ (by Proposition 1.3, since $m - 2 \ge m/2$ for $m \ge 4$).

For the lower bound, fix $m \ge 4$ and walk along the $4m$-step nearest-neighbor path $x^{(0)}, x^{(1)}, \dots, x^{(4m)}$ in $\mathbb{Z}^2 \times \{0\}$ going $(-m, 0, 0) \to (-m, m, 0) \to (m, m, 0) \to (m, 0, 0)$. Every vertex $x = x^{(t)}$ has $\|x\|_\infty = m \ge 4$ and $\|x\|_1 \le 2m$, so for each step $e = x^{(t+1)} - x^{(t)} \in \{\pm e_1, \pm e_2\}$, the four sites $x, x - e_1, x + e, x + e - e_1$ all have $\ell^1$ norm at most $2m + 1 \le 3m$, and hence their $G_\sigma$-values are at least $g_\sigma(3m) > 0$ by Lemma 2.4. Moreover, $0, e_1, x, x + e$ are pairwise distinct (as $\|x\|_\infty = \|x + e\|_\infty = m \ge 4$). Set $D(x) := \log G_\sigma(x) - \log G_\sigma(x - e_1)$. By Lemma 2.1(c), nonnegativity of all $36$ bond covariances in $G_\varepsilon(x)$ (Lemma 2.1(b)), and Lemma 2.3(c),
$$
\big|G_\sigma(x + e) G_\sigma(x - e_1) - G_\sigma(x) G_\sigma(x + e - e_1)\big| \le \operatorname{Cov}_{\beta_c}(\sigma_0 \sigma_{e_1}, \sigma_x \sigma_{x + e}) \le G_\varepsilon(x) \le g_\varepsilon(m).
$$
Using $|\log a - \log b| \le |a - b| / \min(a, b)$ and summing over the $4m$ steps gives $|D(m e_1) - D(-m e_1)| \le 4 m g_\varepsilon(m) / g_\sigma(3m)^2$. At the endpoints, $D(-m e_1) = \log(g_\sigma(m)/g_\sigma(m + 1)) \ge 0$ and $D(m e_1) = -\log(g_\sigma(m - 1)/g_\sigma(m)) \le 0$. By Proposition 1.3, fix an integer $L \ge 2$ such that $g_\sigma(L m) \le \frac{1}{2} g_\sigma(m)$ for all $m \ge 1$. By log-convexity of $g_\sigma$ (Lemma 2.3(c)), $j \mapsto \log(g_\sigma(j)/g_\sigma(j + 1))$ is nonincreasing, so
$$
\frac{4 m g_\varepsilon(m)}{g_\sigma(3m)^2} \ge \log\frac{g_\sigma(m)}{g_\sigma(m + 1)} \ge \frac{1}{(L - 1) m} \log\frac{g_\sigma(m)}{g_\sigma(L m)} \ge \frac{\log 2}{(L - 1) m}.
$$
Since $g_\sigma(3m) \ge c g_\sigma(m)$ by Proposition 1.3, this yields $g_\varepsilon(m) \ge c_\varepsilon g_\sigma(m)^2 / m^2$ (in particular $g_\varepsilon(m) > 0$ for all $m \ge 4$).

(b) Write $\delta_w^2 U(x) := U(x + w) + U(x - w) - 2 U(x)$. First, let $v \in \mathcal{V}_{18}$ ($d_v := v \cdot v \in \{1, 2\}$), $k \in \{1, 2\}$, and $x \in \mathbb{Z}^3$ with $l := x \cdot v \ge 64$. Put $l' := l - k d_v \ge l - 4$, $q_1 := \lfloor l'/2 \rfloor$, $p_1 := \lceil l'/2 \rceil$, pick $w_0 \in \mathbb{Z}^3$ with $w_0 \cdot v = 1$, and set $q := q_1 w_0$ and $p := x - k v + \vartheta_{v, 0}(q)$, so $p \cdot v = p_1$ and $p - \vartheta_{v, 0}(q) = x - k v$. With $j := \lfloor l / 16 \rfloor \ge 4$, set $p' := p - j v$ and $q' := q - j v$; then $p' \cdot v, q' \cdot v \ge \frac{l - 5}{2} - \frac{l}{8} = \frac{3l}{8} - \frac{5}{2} \ge \frac{l}{4} \ge 16$. In $\mathcal{H}_v(G_\varepsilon)$ (Lemma 2.3(c)), $\delta_{k v}^2 G_\varepsilon(x) = \langle b_{p'}, T_v^{2j}(I - T_v^k)^2 b_{q'} \rangle$. Since $0 \le 1 - t^k \le 2(1 - t)$ on $[0, 1]$, $\|T_v^{2j}(I - T_v^k)^2\| \le 4 / j^2 \le C l^{-2}$, while $\|b_{p'}\|^2 = G_\varepsilon(\frac{2(p' \cdot v)}{d_v} v) \le g_\varepsilon(p' \cdot v) \le g_\varepsilon(\lfloor l / 4 \rfloor)$ and similarly for $b_{q'}$. Thus $|\delta_{k v}^2 G_\varepsilon(x)| \le C l^{-2} g_\varepsilon(\lfloor l / 4 \rfloor)$.

Next, for any signed axis $e$ and any $x \in \mathbb{Z}^3$ with $r := \|x\|_\infty \ge 256$, we obtain $|\delta_e^2 G_\varepsilon(x)| \le C_0 r^{-2} g_\varepsilon(\lfloor r / 12 \rfloor)$: if $|x \cdot e| \ge r/2$, apply the previous bound to $\pm e$; otherwise pick a signed axis $w \perp e$ with $x \cdot w = r$ and apply it to each term of the exact identity (from [Dam26, density.md Section 1.1], checked in `verify.py`)
$$
\delta_e^2 U(x) = \frac{1}{2}\big[\delta_{e + w}^2 U(x - w) + \delta_{e - w}^2 U(x + w)\big] + \delta_w^2 U(x) - \frac{1}{2}\delta_{2w}^2 U(x - e),
$$
using $\delta_{e - w}^2 = \delta_{w - e}^2$ and noting $(x - w) \cdot (e + w) \ge r/2 - 1 \ge r/3 \ge 85$, $(x + w) \cdot (w - e) \ge r/2 + 1 \ge r/3$, and $(x - e) \cdot w = r$. Observe also that for any even sequence $f : \mathbb{Z} \to \mathbb{R}$ and integer $s \ge 0$, $f(1) - f(0) = \frac{1}{2}\delta_1^2 f(0)$ and $f(k + 1) - f(k) = \frac{1}{2}\delta_1^2 f(0) + \sum_{i=1}^k \delta_1^2 f(i)$, so $|f(s) - f(0)| \le \frac{s^2}{2} \max_{0 \le i < s} |\delta_1^2 f(i)|$.

Now fix $\theta \in (0, 1)$. For each $n \ge 4$, since $g_\varepsilon(n) > 0$ and $j^\theta g_\varepsilon(j) \le C_\varepsilon j^{\theta - 2} \to 0$ by (a), choose $m = m(n) \ge n$ maximizing $j^\theta g_\varepsilon(j)$ over $j \ge n$. If $\sup_{n \ge 4} m(n)/n =: K < \infty$, then for all $j \ge n \ge 4$, $j^\theta g_\varepsilon(j) \le m^\theta g_\varepsilon(m) \le K^\theta n^\theta g_\varepsilon(n)$ by monotonicity of $g_\varepsilon$. Suppose for contradiction that $m/n$ can be arbitrarily large (so $m$ is also arbitrarily large). Then $g_\varepsilon(2m) \le 2^{-\theta} g_\varepsilon(m)$ and $g_\varepsilon(j) \le (m/j)^\theta g_\varepsilon(m)$ for all $j \ge n$. Fix $\rho \in (0, 1/2)$, set $M := \lfloor \rho m \rfloor$, $Q := \{1, \dots, M\}^2$, and define $H(t) := M^{-4} \sum_{p, q \in Q} G_\varepsilon(t, p - q)$ for $t \ge 4$. Writing $u_Q := \sum_{p \in Q} b_{(2, p)} \in \mathcal{H}_{e_1}(G_\varepsilon)$, we have $H(t) = M^{-4} \langle u_Q, T_{e_1}^{t - 4} u_Q \rangle$, so $H$ is nonincreasing and convex on $\mathbb{Z}_{\ge 4}$. Clearly $H(2m) \le g_\varepsilon(2m) \le 2^{-\theta} g_\varepsilon(m)$. For $m \ge 12 \max(n, 256)$ and $z = p - q \in [-M, M]^2$, moving $z_1$ and then $z_2$ from $0$ by the even-sequence bound gives $|G_\varepsilon(m, z) - g_\varepsilon(m)| \le M^2 C_0 m^{-2} g_\varepsilon(\lfloor m / 12 \rfloor) \le 13^\theta C_0 \rho^2 g_\varepsilon(m)$. Choose $\rho \in (0, 1/2)$ depending only on $\theta$ so that $13^\theta C_0 \rho^2 \le \frac{1}{2}(1 - 2^{-\theta}) =: c_\theta$; then $H(m) - H(2m) \ge c_\theta g_\varepsilon(m)$.

Next fix $\eta \in (0, \rho / 4)$ and take $m/n$ so large that $t := \lfloor \eta m \rfloor \ge 13 \max(n, 256)$ and $M \ge \rho m / 2$. Since $4 \le t < 2t < m$, convexity of $H$ implies $(H(t) - H(2t))/t \ge (H(m) - H(2m))/m \ge c_\theta g_\varepsilon(m) / m$. On the other hand, split $H(t) - H(2t)$ according to $l := \|p - q\|_\infty$:
- Pairs with $l \le t$: at most $M^2 (2t + 1)^2 \le 9 M^2 t^2$ pairs, each contributing $|G_\varepsilon(t, p - q) - G_\varepsilon(2t, p - q)| \le 2 g_\varepsilon(t) \le 2 (m/t)^\theta g_\varepsilon(m)$, for a total of at most $72 \rho^{-2} (t/m)^{2 - \theta} g_\varepsilon(m)$.
- Pairs with $l > t$: at most $8 l M^2$ pairs for each $l$. Applying the even-sequence bound in the first coordinate (where $\|(i, p - q)\|_\infty \in [l, 2l]$ for $0 \le i < 2t$ and $\lfloor l / 12 \rfloor \ge \max(n, l/13)$) gives $|G_\varepsilon(t, p - q) - G_\varepsilon(2t, p - q)| \le \frac{t^2 + 4t^2}{2} C_0 l^{-2} g_\varepsilon(\lfloor l / 12 \rfloor) \le 3 \cdot 13^\theta C_0 t^2 l^{-2} (m/l)^\theta g_\varepsilon(m)$. Summing over $l > t$ using $\sum_{l = t+1}^\infty l^{-1 - \theta} \le \theta^{-1} t^{-\theta}$ yields at most $96 \cdot 13^\theta C_0 \theta^{-1} \rho^{-2} (t/m)^{2 - \theta} g_\varepsilon(m)$.

Combining gives $c_\theta \le C'_{\theta} (t/m)^{1 - \theta} \le C'_\theta \eta^{1 - \theta}$. Since $1 - \theta > 0$, choosing $\eta$ small enough (depending only on $\theta$) gives a contradiction. $\square$

**Lemma 3.5 (Logarithmic density of near-record radii and reverse doubling).**

*(a) Let $\gamma > 1$ and $\tau > 0$. Assume that $g_\varepsilon(R) \ge c R^{-5}$ for all $R \ge 4$. Then*
$$
\liminf_{X \to \infty} D_{\gamma, \tau}(X) \ge \frac{1}{\gamma - 1} \liminf_{X \to \infty} \frac{\log B_{\lfloor X \rfloor}^{(\gamma)}}{\log X}, \qquad \limsup_{X \to \infty} D_{\gamma, \tau}(X) \ge \frac{1}{\gamma - 1} \limsup_{X \to \infty} \frac{\log B_{\lfloor X \rfloor}^{(\gamma)}}{\log X}.
$$

*(b) Let $m \ge 2$ be an integer and $\gamma > 0$. If $\liminf_{R \to \infty} g_\varepsilon(m R) / g_\varepsilon(R) > m^{-\gamma}$, then there exists $C_m < \infty$ such that $B_R^{(\gamma)} \le C_m R^\gamma g_\varepsilon(R)$ for all integers $R \ge 4$.*

*Proof.* (a) We follow [Dam26, density.md Section 2.2]. Fix $\alpha \in (0, 1)$ and $\theta \in (0, 1)$, and take $X$ large enough that $X_0 := \lfloor X^\alpha \rfloor \ge 4$. Write $B_j := B_j^{(\gamma)}$, and call $j \ge 4$ an exact record if $j^\gamma g_\varepsilon(j) = B_j$. List the exact records in $\{X_0 + 1, \dots, \lfloor X \rfloor\}$ in increasing order, and split the list between two consecutive records $q < p'$ whenever there exists an integer $r \in (q, p')$ with $r \notin \mathcal{E}_{\gamma, \tau}$. Let the resulting blocks be $[p_1, q_1], \dots, [p_K, q_K]$ (with $K = 0$ if no records lie in $\{X_0 + 1, \dots, \lfloor X \rfloor\}$). For each $i \in \{1, \dots, K - 1\}$, picking $r \in (q_i, p_{i+1}) \setminus \mathcal{E}_{\gamma, \tau}$, since no exact record lies in $(q_i, r]$ we have $B_r = q_i^\gamma g_\varepsilon(q_i) > r^{\gamma + \tau} g_\varepsilon(r) \ge q_i^\gamma r^\tau g_\varepsilon(r)$. By monotonicity of $g_\varepsilon$ and $r > X_0$,
$$
\log\frac{g_\varepsilon(q_i)}{g_\varepsilon(p_{i+1})} \ge \log\frac{g_\varepsilon(q_i)}{g_\varepsilon(r)} > \tau \log r \ge \tau \alpha \log X.
$$
Summing over $i = 1, \dots, K - 1$ gives $(K - 1) \tau \alpha \log X \le \log(g_\varepsilon(4) / g_\varepsilon(\lfloor X \rfloor)) \le 5 \log X + C_1$, so $K \le C_{\tau, \alpha}$ uniformly for all large $X$.

For every $j \in \{X_0 + 1, \dots, \lfloor X \rfloor\}$ that is not an exact record, $B_j = B_{j-1}$. At the first record $p_i$ of each block, $B_{p_i - 1} \ge (p_i - 1)^\gamma g_\varepsilon(p_i - 1) \ge (p_i - 1)^\gamma g_\varepsilon(p_i)$, so $\log B_{p_i} - \log B_{p_i - 1} \le \gamma \log(p_i / (p_i - 1)) \le \gamma$. Across each block $[p_i, q_i]$, Lemma 3.4(b) gives
$$
\log B_{q_i} - \log B_{p_i} = \gamma \log\frac{q_i}{p_i} + \log\frac{g_\varepsilon(q_i)}{g_\varepsilon(p_i)} \le (\gamma - \theta) \log\frac{q_i}{p_i} + \log C_\theta.
$$
Every integer in $[p_i, q_i]$ belongs to $\mathcal{E}_{\gamma, \tau}$, the blocks are pairwise disjoint subsets of $[4, X]$, and $\log(q_i / p_i) = \int_{p_i}^{q_i} t^{-1}\, dt \le \sum_{j = p_i}^{q_i} j^{-1}$. Since $\log B_{X_0} \le \gamma \alpha \log X + \log g_\varepsilon(4)$, telescoping $\log B_{\lfloor X \rfloor} - \log B_{X_0}$ gives
$$
\frac{\log B_{\lfloor X \rfloor}}{\log X} \le \gamma \alpha + (\gamma - \theta) D_{\gamma, \tau}(X) + \frac{\log g_\varepsilon(4) + K(\gamma + \max(0, \log C_\theta))}{\log X}.
$$
Taking $\liminf$ (resp. $\limsup$) as $X \to \infty$, then letting $\alpha \downarrow 0$ and $\theta \uparrow 1$, yields (a).

(b) Choose an integer $n_0 \ge 4$ such that $g_\varepsilon(m n) \ge m^{-\gamma} g_\varepsilon(n)$ for all $n \ge n_0$. For any integers $R \ge r \ge n_0$, choose $j \in \mathbb{Z}_{\ge 0}$ with $m^j r \le R < m^{j+1} r$. By monotonicity of $g_\varepsilon$ and $j + 1$ applications of the hypothesis, $g_\varepsilon(R) \ge g_\varepsilon(m^{j+1} r) \ge m^{-(j+1)\gamma} g_\varepsilon(r) \ge m^{-\gamma} (r / R)^\gamma g_\varepsilon(r)$, so $r^\gamma g_\varepsilon(r) \le m^\gamma R^\gamma g_\varepsilon(R)$. For $4 \le r < n_0 \le R$, $r^\gamma g_\varepsilon(r) \le B_{n_0}^{(\gamma)} = (B_{n_0}^{(\gamma)} / (n_0^\gamma g_\varepsilon(n_0))) n_0^\gamma g_\varepsilon(n_0) \le C' R^\gamma g_\varepsilon(R)$. The finitely many radii $4 \le R < n_0$ are absorbed since $g_\varepsilon(R) > 0$. $\square$

*Proof of Theorem 1.4.* (a) Combine Lemma 3.4(a) with $g_\sigma(R) \ge c R^{-3/2}$ from Proposition 1.3.

(b) First pass Lemma 2.2(b) to $\mathbb{Z}^3$ at $\beta = \beta_c$. Fix $a, y \in \mathbb{Z}^3$ and apply Lemma 2.2(b) on $\Lambda_L$ (for $L > \max(\|a\|_\infty, \|y\|_\infty)$) with $o = 0$. By Lemma 2.1(b)–(c) and Proposition 1.3, for every ordered adjacent pair $(u, v)$ in $\Lambda_L$,
$$
0 \le G_{\Lambda_L, \beta_c}(0, u) G_{\Lambda_L, \beta_c}(0, v) \operatorname{Cov}_{\Lambda_L, \beta_c}(\sigma_u \sigma_v, \sigma_a \sigma_y) \le G_\sigma(u) G_\sigma(v)\big(G_\sigma(u - a) G_\sigma(v - y) + G_\sigma(u - y) G_\sigma(v - a)\big),
$$
which is bounded by $C_{a, y} (1 + \|u\|_\infty)^{-4}$ and hence summable over all $(u, v)$ with $\|u - v\|_1 = 1$. Letting $L \to \infty$ by dominated convergence, and then using $G_\sigma(v) \le (\tanh \beta_c)^{-1} G_\sigma(u)$ and $\operatorname{Cov}_{\beta_c}(\sigma_u \sigma_v, \sigma_a \sigma_y) \ge 0$, we obtain for all $a, y \in \mathbb{Z}^3$ (including $a = y$),
$$
G_\sigma(a)\, G_\sigma(y) \le G_\sigma(y)^2\, G_\sigma(y - a) + \frac{1}{\tanh \beta_c} \sum_{u \in \mathbb{Z}^3} G_\sigma(u)^2\, \operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), \sigma_a \sigma_y).
$$

Next, put $\mathcal{B}_R := \sum_{x \in \Lambda_R} G_\sigma(x)^2$. By Proposition 1.3, $\mathcal{B}_{2^k} \ge c \sum_{m=1}^{2^k} m^2 m^{-3} \ge c_0 k$ for all $k \ge 1$. We claim that infinitely many integers $k \ge 4$ satisfy $\mathcal{B}_{2^k} - \mathcal{B}_{2^{k-1}} \ge \mathcal{B}_{2^k} / (2k)$. Otherwise, for all $k \ge k_0 \ge 4$, $\mathcal{B}_{2^{k-1}} > (1 - \frac{1}{2k}) \mathcal{B}_{2^k} \ge e^{-3/(4k)} \mathcal{B}_{2^k}$ (since for $t \in [0, 1/8]$, $e^{-3t/2} \le 1 - \frac{3}{2}t + \frac{9}{8}t^2 \le 1 - t$), giving $\mathcal{B}_{2^k} \le \mathcal{B}_{2^{k_0}} \exp(\frac{3}{4} \sum_{j = k_0 + 1}^k j^{-1}) \le C_{k_0} k^{3/4}$, contradicting $\mathcal{B}_{2^k} \ge c_0 k$. At every such $R = 2^k$, Proposition 1.3 gives $g_\sigma(R/2) \le C g_\sigma(R)$, so $\mathcal{B}_R - \mathcal{B}_{R/2} \le (2R + 1)^3 g_\sigma(R/2)^2 \le C R^3 g_\sigma(R)^2$, whence $\mathcal{B}_R \le 2k (\mathcal{B}_R - \mathcal{B}_{R/2}) \le C (\log R) R^3 g_\sigma(R)^2$. Adding $\mathcal{B}_{4R} - \mathcal{B}_R \le (8R + 1)^3 g_\sigma(R)^2$ gives $\mathcal{B}_{4R} \le C_B (\log R) R^3 g_\sigma(R)^2$.

Now fix $\eta \in (0, 1)$ and suppose there exists an integer $s_0 \ge 16$ such that $g_\varepsilon(s) \le \eta^2 s^{-4} (\log s)^{-2}$ for all integers $s \ge s_0$. By Lemma 3.4(a), for every integer $m \ge s_0$,
$$
g_\sigma(m) \le c_\varepsilon^{-1/2} m\, g_\varepsilon(m)^{1/2} \le C_1\, \frac{\eta}{m \log m}.
$$
Let $R = 2^k$ be a scale as above with $R^{1/4} \ge s_0$ (so $R \ge 16^4$). Consider the one-dimensional segment $A := \{2R\} \times \{-R, \dots, R\} \times \{0\}$, of cardinality $|A| = 2R + 1$, and put $S_A := |A|^{-1} \sum_{a \in A} \sigma_a$. Average the infinite-volume Aizenman–Graham inequality over $(a, y) \in A \times A$:
- On the left-hand side, every $a \in A$ has $\|a\|_1 \le 3R$, so $G_\sigma(a) \ge g_\sigma(3R) \ge c_1 g_\sigma(R)$ by Lemma 2.4 and Proposition 1.3; thus the left-hand side is at least $c_1^2 g_\sigma(R)^2$.
- For the first term on the right-hand side, every $y \in A$ has $\|y\|_\infty = 2R$, so $G_\sigma(y) \le g_\sigma(R)$, and $|A|^{-2} \sum_{a, y \in A} G_\sigma(y - a) \le |A|^{-1} (1 + 2 \sum_{w=1}^{2R} g_\sigma(w)) \le C \frac{\log R}{R}$ by Proposition 1.3, contributing at most $C \frac{\log R}{R} g_\sigma(R)^2$.

To estimate $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2)$ when $u \in \mathbb{Z}^3$ has $d_i := \min_{a \in A} |u_i - a_i| \ge 4$ in some coordinate $i \in \{1, 2, 3\}$, let $a_i^*$ be the $i$-th coordinate of $A$ closest to $u_i$ and set $h := (u_i + a_i^*)/2 \in \frac{1}{2}\mathbb{Z}$. Every site in $\operatorname{supp} \phi_\varepsilon(u)$ lies at distance at least $d_i / 2 - 1 \ge 1$ from $\{x_i = h\}$ on $u$'s side, and every site of $A$ lies at distance at least $d_i / 2 \ge 2$ on the opposite side. Writing $\vartheta := \vartheta_{e_i, h}$, Lemma 2.3(a) (using $v = e_i$ with height $h$ if $u_i > a_i^*$ and $v = -e_i$ with height $-h$ if $u_i < a_i^*$, and applying Cauchy–Schwarz to $\phi_\varepsilon(u)$ and $\Theta_{e_i, h}(S_A^2 - \langle S_A^2 \rangle_{\beta_c})$, since $\langle \phi_\varepsilon(u) \rangle_{\beta_c} = 0$) gives
$$
0 \le \operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le \langle \phi_\varepsilon(u)\, \phi_\varepsilon(\vartheta u) \rangle_{\beta_c}^{1/2}\, \operatorname{Cov}_{\beta_c}\!\big(S_A^2, (\Theta_{e_i, h} S_A)^2\big)^{1/2}.
$$
Here $u - \vartheta u = (u_i - a_i^*) e_i = \pm d_i e_i$, so the first factor is $g_\varepsilon(d_i)^{1/2}$. Averaging Lemma 2.1(c) over $(a, y, a', y') \in A^4$ gives $\operatorname{Cov}_{\beta_c}(S_A^2, (\Theta_{e_i, h} S_A)^2) \le 2 \langle S_A\, \Theta_{e_i, h} S_A \rangle_{\beta_c}^2$. Thus
$$
\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le \sqrt{2}\, g_\varepsilon(d_i)^{1/2}\, \langle S_A\, \Theta_{e_i, h} S_A \rangle_{\beta_c}.
$$
If $i \in \{1, 3\}$ and $R^{1/4} \le d_i \le R$, then for $a, a' \in A$ we have $\|a - \vartheta a'\|_\infty \ge \max(d_i, |a_2 - a'_2|)$ and $d_i \ge s_0$, so
$$
\langle S_A\, \Theta_{e_i, h} S_A \rangle_{\beta_c} \le \frac{1}{2R + 1} \sum_{w = -2R}^{2R} g_\sigma(\max(d_i, |w|)) \le \frac{C_1 \eta}{2R}\left(\frac{2 d_i + 1}{d_i \log d_i} + 2 \int_{d_i}^{2R} \frac{dt}{t \log t}\right) \le \frac{C_2 \eta}{R},
$$
because $\int_{d_i}^{2R} (t \log t)^{-1}\, dt = \log(\log(2R)/\log d_i) \le \log 8$. If instead $i \in \{1, 2, 3\}$ and $d_i \ge R$, then $\|a - \vartheta a'\|_\infty \ge d_i \ge s_0$ for all $a, a' \in A$, so $\langle S_A\, \Theta_{e_i, h} S_A \rangle_{\beta_c} \le g_\sigma(d_i) \le C_1 \eta / (d_i \log d_i)$.

Put $s := \max(|u_1 - 2R|, |u_3|)$ and partition $\mathbb{Z}^3$ into four disjoint regions:
1. *$|u_2| \le 2R$ and $0 \le s < R^{1/4}$* (including $s < 4$ and $u \in A$): here $u_1 \ge 2R - s \ge R$, so $G_\sigma(u)^2 \le g_\sigma(R)^2$. By Lemma 2.1(c), $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le 2 \sum_{v \sim u} (|A|^{-1} \sum_{a \in A} G_\sigma(u - a))(|A|^{-1} \sum_{y \in A} G_\sigma(v - y))$. For any $z \in \mathbb{Z}^3$, the integers $z_2 - a_2$ ($a \in A$) are $2R + 1$ distinct integers, so $\sum_{a \in A} G_\sigma(z - a) \le 1 + 2 \sum_{w=1}^{2R} g_\sigma(w) \le C \log R$. Thus $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le C (\log R)^2 / R^2$. There are at most $(4R + 1)(2 R^{1/4} + 1)^2 \le C R^{3/2}$ such sites $u$, giving at most $C R^{-1/2} (\log R)^2 g_\sigma(R)^2$.
2. *$|u_2| \le 2R$ and $R^{1/4} \le s \le R$*: again $u_1 \ge R$, so $G_\sigma(u)^2 \le g_\sigma(R)^2$. Choosing $i \in \{1, 3\}$ with $d_i = s \ge s_0$, the reflection bound gives $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le \sqrt{2}\, \frac{\eta}{s^2 \log s}\, \frac{C_2 \eta}{R}$. For each integer $s$ there are $8s$ pairs $(u_1, u_3)$ and $4R + 1 \le 5R$ values of $u_2$. Setting $s_1 := \lceil R^{1/4} \rceil$, the sum is at most
$$
40\sqrt{2}\, C_2 \eta^2 g_\sigma(R)^2 \sum_{s = s_1}^R \frac{1}{s \log s} \le 40\sqrt{2}\, C_2 \eta^2 g_\sigma(R)^2 \left(\frac{1}{s_1 \log s_1} + \int_{s_1}^R \frac{dt}{t \log t}\right) \le C_3 \eta^2 g_\sigma(R)^2,
$$
since $\int_{s_1}^R (t \log t)^{-1}\, dt \le \log 4$.
3. *$\|u\|_\infty \le 4R$, and ($s > R$ or $|u_2| > 2R$)* (including $u$ near $0$, where $s = 2R > R$): here $\max_{1 \le i \le 3} d_i > R$ (either $d_1 = s$, $d_3 = s$, or $d_2 = |u_2| - R > R$). The reflection bound gives $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le \sqrt{2} C_1 \eta^2 / (R^3 (\log R)^2)$. Summing $G_\sigma(u)^2$ over $\Lambda_{4R}$ gives at most $\mathcal{B}_{4R} \cdot \sqrt{2} C_1 \eta^2 / (R^3 (\log R)^2) \le C_4 \eta^2 (\log R)^{-1} g_\sigma(R)^2$.
4. *$\|u\|_\infty > 4R$*: for $m := \|u\|_\infty > 4R$, a coordinate $i$ with $|u_i| = m$ satisfies $d_i \ge m - 2R > m/2 > 2R \ge s_0$, so $\operatorname{Cov}_{\beta_c}(\phi_\varepsilon(u), S_A^2) \le C \eta^2 / (m^3 (\log R)^2)$. By Proposition 1.3, $G_\sigma(u)^2 \le g_\sigma(m)^2 \le C (R/m)^2 g_\sigma(R)^2$. Summing over the at most $26 m^2$ sites at $\|u\|_\infty = m$ gives at most $C \eta^2 (\log R)^{-2} R^2 g_\sigma(R)^2 \sum_{m > 4R} m^{-3} \le C_5 \eta^2 (\log R)^{-2} g_\sigma(R)^2$.

Note that regions 1 and 2 satisfy $\|u\|_\infty \le 3R \le 4R$, so regions 1–4 exhaust $\mathbb{Z}^3$. All constants $c_1, C, C_3, C_4, C_5$ are independent of $\eta$, $s_0$, and $R$. Dividing by $g_\sigma(R)^2 > 0$ and letting $R = 2^k \to \infty$ along the chosen scales gives $c_1^2 \le C_{\mathrm{tot}} \eta^2$ with $C_{\mathrm{tot}} := C_3 / \tanh \beta_c > 0$. Choosing $\eta := \min(1/2, c_1 / (2\sqrt{C_{\mathrm{tot}}}))$ yields a contradiction, so $\limsup_{R \to \infty} R^4 (\log R)^2 g_\varepsilon(R) \ge \eta^2 > 0$.

(c) By (a), $B_R^{(\gamma)} \ge R^\gamma g_\varepsilon(R) \ge c R^{\gamma - 5}$, so $\liminf_{X \to \infty} \log B_{\lfloor X \rfloor}^{(\gamma)} / \log X \ge \gamma - 5$. By (b), along infinitely many integers $R \to \infty$, $B_R^{(\gamma)} \ge R^\gamma g_\varepsilon(R) \ge \frac{1}{2}\eta^2 R^{\gamma - 4} (\log R)^{-2}$, so $\limsup_{X \to \infty} \log B_{\lfloor X \rfloor}^{(\gamma)} / \log X \ge \gamma - 4$. Lemma 3.5(a) completes the proof. $\square$

---

## 4. Lattice Analyticity and Polynomial Interpolation

### 4.1. Harmonic measure, Lagrange extrapolation, and consecutive-node rules

**Lemma 4.1 (Elementary analytic-continuation and interpolation bounds).**

*(a) (Two-constants bound on a rectangle.) Let $W, h_1 > 0$, $Y \ge 0$, $x_0 \in \mathbb{R}$, and $\lambda := \pi / W$. Suppose $f$ is continuous on $\mathcal{Q}_+ := [x_0 - W/2, x_0 + W/2] \times [0, Y + h_1]$ (identified with $\{x + iy\}$), holomorphic on its interior, with $|f| \le M$ on $\mathcal{Q}_+$ and $|f(x)| \le \varepsilon$ for $x \in [x_0 - W/2, x_0 + W/2]$, where $0 < \varepsilon \le M$. Then for all $|s| \le W/2$ and $0 \le y \le Y$,*
$$
|f(x_0 + s + i y)| \le M \left(\frac{\varepsilon}{M}\right)^{\omega(s, y)}, \qquad \omega(s, y) := \cos(\lambda s)\,(1 - e^{-2\lambda h_1})\, e^{-\lambda y}.
$$
*The same bound holds on $\mathcal{Q}_- := [x_0 - W/2, x_0 + W/2] \times [-(Y + h_1), 0]$ with $y$ replaced by $|y|$.*

*(b) (One-dimensional Lagrange extrapolation.)*
- *(i) Let $u > 0$, $0 < \lambda \le 1$, $R \ge 1$, $A > 0$, $K \ge 1$, and $I = [a_I, b_I] \subset (-u, u)$ of length $b_I - a_I = \lambda u$. Suppose $f$ is holomorphic on $\{|z| < 8u\}$ with $|f| \le A$, and $|f(t)| \le K A e^{-M}$ for all $t \in I \cap R^{-1}\mathbb{Z}$, where $0 \le M \le \lambda u R / 3$. Then with $\theta := (2 \log(12 / \lambda))^{-1} \in (0, 1/2)$,*

$$
|f(0)| \le 4 K A\, e^{-\theta M}.
$$

- *(ii) Let $r > 0$, $A > 0$, and $0 \le \varepsilon \le A$. Suppose $f$ is holomorphic on $\{|z| < 8r\}$ with $|f| \le A$, and $|f(t)| \le \varepsilon$ for all $t \in [-r, r]$. Then for all $|z| \le 2r$,*

$$
|f(z)| \le 3\, A^{4/5} \varepsilon^{1/5}.
$$

*(c) (Consecutive-node rule.) For an integer $p \ge 1$ and $x \in \mathbb{R}$, let $w_{p, n_0}(x; k)$ ($k \in \{n_0 - p, \dots, n_0 + p\}$) be the Lagrange cardinal weights at $x$ for the $2p + 1$ consecutive integers centered at $n_0 \in \mathbb{Z}$. Define $c_p(x; k) := w_{p, n_0}(x; k)$ when $x$ has a unique nearest integer $n_0$, and $c_p(x; k) := \frac{1}{2}(w_{p, \lfloor x \rfloor}(x; k) + w_{p, \lfloor x \rfloor + 1}(x; k))$ when $x \in \mathbb{Z} + \frac{1}{2}$ (setting $c_p(x; k) = 0$ outside the nodes). Then $c_p(x; \cdot)$ is real, supported in $\{k \in \mathbb{Z} : |k - x| \le p + 1/2\}$, satisfies $c_p(-x; -k) = c_p(x; k)$, reproduces every polynomial of degree at most $2p$, and obeys*
$$
\sum_{k \in \mathbb{Z}} |c_p(x; k)| \le 1 + 2 \sum_{j=1}^p \frac{1}{j} \le 3 + 2 \log p.
$$

*Proof.* (a) Put $V(s, y) := \cos(\lambda s) \frac{\sinh(\lambda(Y + h_1 - y))}{\sinh(\lambda(Y + h_1))}$ (as in [Yu26, Section 5]). It is harmonic on $\mathcal{Q}_+$, vanishes on $s = \pm W/2$ and $y = Y + h_1$, and satisfies $0 \le V(s, 0) \le 1$. Since $\log(\varepsilon / M) \le 0$, the subharmonic function $s + iy \mapsto \log(|f(x_0 + s + iy)|/M) - V(s, y) \log(\varepsilon / M)$ is at most $0$ on $\partial \mathcal{Q}_+$, hence on $\mathcal{Q}_+$ by the maximum principle. For $0 \le y \le Y$, $\frac{\sinh(\lambda(Y + h_1 - y))}{\sinh(\lambda(Y + h_1))} = e^{-\lambda y} \frac{1 - e^{-2\lambda(Y + h_1 - y)}}{1 - e^{-2\lambda(Y + h_1)}} \ge (1 - e^{-2\lambda h_1}) e^{-\lambda y}$, so $V(s, y) \ge \omega(s, y)$. Applying this to $z \mapsto \overline{f(\bar z)}$ gives $\mathcal{Q}_-$.

(b)(i) Put $B_0 := 12 / \lambda \ge 12$, so $2 \log B_0 > 4$ and $\theta = (2 \log B_0)^{-1} < 1/4$. If $M < 2 \log B_0$, then $\theta M < 1$, so $|f(0)| \le A \le e A e^{-\theta M} \le 4 K A e^{-\theta M}$. Assume $M \ge 2 \log B_0$ and set $l := \lfloor \theta M \rfloor \ge 1$. Then $l \le M / 4 \le \lambda u R / 12 < \lambda u R / 4$. For $i = 1, \dots, l$, let $t_i \in R^{-1}\mathbb{Z}$ be a nearest mesh point to $a_I + (i - \frac{1}{2}) \frac{\lambda u}{l}$. Since $\frac{1}{2R} < \frac{\lambda u}{8l}$, we have $t_i \in I$ and $t_{i+1} - t_i \ge \frac{\lambda u}{l} - \frac{1}{R} \ge \frac{\lambda u}{2l}$. By the Hermite–Lagrange remainder formula on $|w| = 4u$,
$$
f(0) = \sum_{i=1}^l w_i f(t_i) + \frac{1}{2\pi i} \int_{|w| = 4u} \frac{f(w)}{w} \prod_{i=1}^l \frac{-t_i}{w - t_i}\, dw, \qquad w_i := \prod_{j \ne i} \frac{-t_j}{t_i - t_j}.
$$
Since $|t_j| < u$ and $|t_i - t_j| \ge |i - j| \frac{\lambda u}{2l}$, we have $\sum_{i=1}^l |w_i| \le \sum_{i=1}^l \frac{(2l/\lambda)^{l-1}}{(i-1)!(l-i)!} = \frac{(4l/\lambda)^{l-1}}{(l-1)!} = (4/\lambda)^{l-1} \frac{l^l}{l!} \le (4e/\lambda)^l \le B_0^l$ (using $l^l / l! \le e^l$ and $4e < 12$). On $|w| = 4u$, $|t_i / (w - t_i)| \le 1/3$, so $|f(0)| \le K A B_0^l e^{-M} + A 3^{-l}$. Since $B_0^l \le B_0^{\theta M} = e^{M/2} \le e^{(1 - \theta) M}$ and $3^{-l} \le 3 \cdot 3^{-\theta M} \le 3 e^{-\theta M}$ (as $e < 3$), we get $|f(0)| \le 4 K A e^{-\theta M}$.

(b)(ii) If $\varepsilon = 0$, $f \equiv 0$ by the identity theorem. If $A/32 < \varepsilon \le A$, then $|f(z)| \le A < 2 A^{4/5} \varepsilon^{1/5}$. Assume $0 < \varepsilon \le A/32$ and set $q := \lfloor \frac{1}{5} \log_2(A / \varepsilon) \rfloor \ge 1$. Use the $q + 1$ nodes $t_j := -r + 2 j r / q \in [-r, r]$ ($0 \le j \le q$) and the contour $|w| = 7r$ (as in [Hua26b, Lemma 3.7]). For $|z| \le 2r$, $|z - t_j| \le 3r$, $|w - t_j| \ge 6r$, and $|w - z| \ge 5r$. The Lagrange weights satisfy $\sum_{j=0}^q |w_j(z)| \le \sum_{j=0}^q \frac{(3q/2)^q}{j!(q-j)!} = \frac{(3q)^q}{q!} \le (3e)^q \le 16^q$ (as $3e < 16$), and the remainder is at most $\frac{7}{5} A 2^{-(q+1)} \le A 2^{-q}$. Since $16^q \varepsilon \le A^{4/5} \varepsilon^{1/5}$ and $A 2^{-q} \le 2 A^{4/5} \varepsilon^{1/5}$, we get $|f(z)| \le 3 A^{4/5} \varepsilon^{1/5}$.

(c) Symmetry (including at $x \in \mathbb{Z} + \frac{1}{2}$), support, and reproduction of polynomials of degree at most $2p$ are immediate from Lagrange interpolation (cf. [Hua26b, Section 3.4]). For $n_0 = 0$ and $|s| \le 1/2$, $w_{p, 0}(s; 0) = \prod_{j=1}^p (1 - s^2 / j^2) \in [0, 1]$, and for $1 \le |k| \le p$,
$$
|w_{p, 0}(s; k)| = \frac{|s|}{|s - k|}\, \frac{(p!)^2}{(p - k)!(p + k)!} \prod_{j=1}^p \left(1 - \frac{s^2}{j^2}\right) \le \frac{1/2}{|k| - 1/2} = \frac{1}{2|k| - 1} \le \frac{1}{|k|},
$$
since $(p!)^2 / ((p - k)!(p + k)!) = \binom{2p}{p - k} / \binom{2p}{p} \le 1$. Summing over $k$ (and averaging at ties) yields (c). $\square$

### 4.2. Explicit lattice analyticity in a unimodular mirror basis

For $d \in \{2, 3\}$, call a tuple $\mathcal{B} = (b_1, \dots, b_d)$ of vectors in $\mathbb{Z}^d$ a *standard unimodular mirror basis* if there exist a permutation $\pi$ of $\{1, \dots, d\}$ and signs $s_1, \dots, s_d \in \{-1, 1\}$ such that $b_1 = s_1 e_{\pi(1)}$ and $b_r = s_1 e_{\pi(1)} + s_r e_{\pi(r)}$ for $2 \le r \le d$. Then $\det(b_1, \dots, b_d) = \pm 1$ (so $\mathcal{B}$ is a $\mathbb{Z}$-basis of $\mathbb{Z}^d$), $d_1 := b_1 \cdot b_1 = 1$, $d_r := b_r \cdot b_r = 2$ for $r \ge 2$, and $b_r \cdot b_{r'} = 1$ for all $r \ne r'$. Writing $v = \sum_{r=1}^d c_r b_r$, we have $c_r = s_r v_{\pi(r)}$ ($r \ge 2$) and $c_1 = s_1 v_{\pi(1)} - \sum_{r=2}^d c_r$, so $\|c\|_\infty \le \|v\|_1 \le \sqrt{d}\, \|v\|_2 \le 2 \|v\|_2$ and $\|v\|_2 \le d\sqrt{2}\, \|c\|_\infty$. Also $v_{\pi(1)} = s_1 (b_1 \cdot v)$ and $v_{\pi(r)} = s_r (b_r \cdot v - b_1 \cdot v)$, so $\max_r |b_r \cdot v| \ge \frac{1}{2}\|v\|_\infty \ge \frac{1}{2\sqrt{d}}\|v\|_2 > \frac{1}{4}\|v\|_2$ for $v \ne 0$.

The next lemma adapts Qiu's lattice analyticity argument [Qiu26b, Section 6, (28)] to $\mathcal{B}$, with explicit constants and the pigeonhole tie-breaking of [Hua26b, Lemma 3.8].

**Lemma 4.2 (Explicit lattice analyticity and tensor Newton interpolation).** *Let $d \in \{2, 3\}$, $k \ge 2$, $\mathcal{B} = (b_1, \dots, b_d)$ be a standard unimodular mirror basis of $\mathbb{Z}^d$, $x_0 = (x_{0, 1}, \dots, x_{0, k}) \in (\mathbb{R}^d)^k$, $a > 0$, $R \in \mathbb{Z}_{\ge 1}$, and $F : (\mathbb{Z}^d)^k \to \mathbb{R}$ be invariant under simultaneous translations $Y_i \mapsto Y_i + y$ ($y \in \mathbb{Z}^d$). Let $A > 0$, $\rho_{\mathrm{nb}} > 0$, and $\delta_* > 0$. Say that $F$ has the **$(\mathcal{B}, A, \rho_{\mathrm{nb}}, \delta_*)$-cut property** around $x_0$ at scale $R$ if for every $Y \in (\mathbb{Z}^d)^k$ with $\max_i \|Y_i / R - x_{0, i}\|_2 \le \rho_{\mathrm{nb}}$, one has $|F(Y)| \le A$, and whenever $r \in \{1, \dots, d\}$ and $(L, U)$ is a partition of $\{1, \dots, k\}$ into nonempty sets with $\min_{i \in U} b_r \cdot Y_i - \max_{i \in L} b_r \cdot Y_i \ge \delta R$ for some $\delta \ge \delta_*$, setting $\ell := \lfloor \delta R / (8 d_r) \rfloor$ and $v_i := b_r \mathbf{1}_{i \in U}$, there exist a Hilbert space $\mathcal{H}$, a self-adjoint operator $0 \le T \le I$, and vectors $\Phi_L, \Phi_U \in \mathcal{H}$ with $\|\Phi_L\|\, \|\Phi_U\| \le A$ such that $F(Y + j v) = \langle \Phi_L, T^{2\ell + j} \Phi_U \rangle_{\mathcal{H}}$ for every integer $j$ with $2\ell + j \ge 1$.*

*(a) (Strictly ordered 2D case.) Suppose $d = 2$, $|b_r \cdot (x_{0, i} - x_{0, j})| \ge a$ for all $i \ne j$ and $r \in \{1, 2\}$, and $F$ has the $(\mathcal{B}, A, a/4, a/2)$-cut property. Set $s_b := \frac{a}{5 \cdot 10^5 k^3}$.*

*(b) (General 3D case.) Suppose $d = 3$, $\|x_{0, i} - x_{0, j}\|_2 \ge a$ for all $i \ne j$, and $F$ has the $(\mathcal{B}, A, a/8, a / (8192 k^5))$-cut property. Set $s_b := 2^{-16 k^3} a$.*

*In both (a) and (b), there exist constants $K_k, R_*(k) < \infty$ depending only on $k$ such that whenever $R a \ge R_*(k)$, there is a polynomial $P_R : \mathbb{C}^{d k} \to \mathbb{C}$ satisfying, on the domain $\Omega := \{z \in (\mathbb{C}^d)^k : \max_{1 \le i \le k} \|z_i - x_{0, i}\|_2 < s_b / 2\}$ (and in fact on $\{z : \max_{i, r} |c_{i, r}(z - x_0)| < s_b\}$, which also contains $\{\|z - x_0\|_\infty < s_b / d\}$):*
1. *$P_R(Y / R) = F(Y)$ for every $Y \in (\mathbb{Z}^d)^k$ with $Y / R \in \Omega$ (and every $Y$ with $\max_{i, r} |c_{i, r}(Y/R - x_0)| < s_b$);*
2. *$|P_R(z)| \le 2 K_k A$;*
3. *for every integer $p \ge 0$, there is a polynomial $P_{R, p}$ of total degree at most $p$ such that $|P_R(z) - P_{R, p}(z)| \le K_k A\, 2^{-p}$ on the same domain.*

*Proof.* Put $D := d k$ and write $B : \mathbb{C}^D \to (\mathbb{C}^d)^k$ for the linear bijection $(B c)_i := \sum_{r=1}^d c_{i, r} b_r$, with inverse $c(z)$.

*Step 1: Parameters and tie-breaking cuts.* In case (a), set $J := 0$, $\rho_0 := a/32$, $\rho_1 := a/16$, $\tau := a/2 = 8\rho_1$, $\eta_k := 1$, and $C_0 := 20 k / \rho_1 = 320 k / a$. For any $X \in (\mathbb{Z}^2)^k$ with $\max_i \|X_i / R - x_{0, i}\|_2 \le \rho_0$ and any $Z \in \mathbb{Z}^D$ with $\|Z\|_\infty \le \rho_1 R$, we have $\|(X_i + (BZ)_i)/R - x_{0, i}\|_2 \le \rho_0 + (1 + \sqrt{2})\rho_1 < 7a/32 < a/4$, and since $|b_r \cdot (BZ)_i| \le 3 \rho_1 R$ and $2\sqrt{2}\rho_0 < a/8$, every pair $i \ne j$ and $r \in \{1, 2\}$ keeps $|b_r \cdot (X_i + (BZ)_i - X_j - (BZ)_j)| \ge (a - a/8 - 3a/8) R = \tau R$.

In case (b), list all pairs $\alpha = (r, \{i, j\})$ ($r \in \{1, 2, 3\}$, $1 \le i < j \le k$) for which $|b_r \cdot (x_{0, i} - x_{0, j})| < a/4$; let $J$ be their number. Because $\max_r |b_r \cdot (x_{0, i} - x_{0, j})| > a/4$ for each $\{i, j\}$, we have $0 \le J \le k(k - 1)$ (so $J + 1 \le k^2$ and $J + 2 \le 2 k^2$). For each $\alpha = (r, \{i, j\})$, pick $r' \in \{1, 2, 3\} \setminus \{r\}$ with $|b_{r'} \cdot (x_{0, i} - x_{0, j})| \ge a/4$. Sorting the $k$ values $(b_{r'} \cdot x_{0, m})_{m=1}^k$, at most $k - 1$ consecutive gaps lie between $b_{r'} \cdot x_{0, i}$ and $b_{r'} \cdot x_{0, j}$, so some consecutive gap has length at least $a / (4k)$; let $(L_\alpha, U_\alpha)$ be the resulting partition separating $i$ and $j$, and set $v_{\alpha, m} := b_{r'} \mathbf{1}_{m \in U_\alpha}$. Put
$$
u := \frac{a}{512 k (J + 1)}, \qquad \rho_0 := \frac{u}{32(J + 2)}, \qquad \rho_1 := \frac{u}{64(J + 2)}, \qquad \tau := \frac{u}{8(J + 2)} = 8\rho_1,
$$
and $C_0 := 20 k (J + 1) / \rho_1$. Note $\tau \ge a / (8192 k^5) = \delta_*$. For any $X$ with $\max_i \|X_i / R - x_{0, i}\|_2 \le \rho_0$, any $s \in [-u, u]^J$, and any $Z \in \mathbb{Z}^D$ with $\|Z\|_\infty \le \rho_1 R$, setting $W_i := X_i/R + \sum_{\beta=1}^J s_\beta v_{\beta, i} + (BZ)_i/R$, we have
$$
\|W_i - x_{0, i}\|_2 \le \rho_0 + \sqrt{2} J u + 3\sqrt{2}\rho_1 \le \frac{a}{256 k} + \frac{a}{256 k} < \frac{a}{8},
$$
and each cut $(L_\alpha, U_\alpha)$ keeps $b_{r'}$-gap at least $\frac{a}{4k} - 2 J u - 2\sqrt{2}\rho_0 - 8\rho_1 \ge \frac{a}{8k}$ (since $|b_{r'} \cdot (v_{\beta, m} - v_{\beta, m'})| \le 2$ and $|b_{r'} \cdot (BZ)_m| \le 4 \rho_1 R$). Also, every pair $(r, \{i, j\})$ not in the list keeps $|b_r \cdot (W_i - W_j)| \ge a/4 - a/16 > \tau$.

If $J \ge 1$, evaluate $s^*(m) := (\frac{m_\beta}{J + 2} u)_{\beta=1}^J$ for $m \in \{1, \dots, J + 1\}^J$. For each $\alpha = (r, \{i, j\})$, fixing $(m_\beta)_{\beta \ne \alpha}$, changing $m_\alpha$ by $1$ shifts $b_r \cdot \big((x_{0, i} - x_{0, j}) + \sum_\beta s_\beta^*(m)(v_{\beta, i} - v_{\beta, j})\big)$ by $\pm (b_r \cdot b_{r'}) \frac{u}{J + 2} = \pm \frac{u}{J + 2}$, so at most one choice of $m_\alpha$ puts its modulus strictly below $\frac{u}{2(J + 2)}$. Since $J(J + 1)^{J - 1} < (J + 1)^J$, some $m^*$ yields modulus at least $\frac{u}{2(J + 2)}$ for all $\alpha$. Set $\lambda := \frac{1}{8 J (J + 2)}$ and $I_\beta := [s_\beta^*(m^*) - \frac{\lambda u}{2}, s_\beta^*(m^*) + \frac{\lambda u}{2}] \subset (0, u)$. For every $s \in I_1 \times \dots \times I_J$, changing $s^*$ to $s$ shifts any $b_r$-difference by at most $2 J \cdot \frac{\lambda u}{2} = \frac{u}{8(J + 2)}$, while $X$ and $Z$ shift it by at most $2\sqrt{2}\rho_0 \le \frac{u}{8(J + 2)}$ and $8\rho_1 = \frac{u}{8(J + 2)}$. Thus $|b_r \cdot (W_i - W_j)| \ge \frac{u}{8(J + 2)} = \tau$ for all $r \in \{1, 2, 3\}$ and all $i \ne j$. Set $\theta := (2 \log(12 / \lambda))^{-1}$ and $\eta_k := \theta^J$ (with $\eta_k := 1$ if $J = 0$).

*Step 2: Localized Fourier decay in the strictly ordered regime.* For an integer $q \ge 1$ with $q \le \rho_1 R / 8$, put $\delta_q := \rho_1 / (4q)$ and define $\phi_q : \mathbb{R} \to [0, 1]$ as the convolution of $\mathbf{1}_{[-\rho_1/2, \rho_1/2]}$ with $q$ copies of $K_q := (2\delta_q)^{-1} \mathbf{1}_{[-\delta_q, \delta_q]}$. Then $\phi_q = 1$ on $[-\rho_1/4, \rho_1/4]$ and $\operatorname{supp} \phi_q \subset [-\frac{3}{4}\rho_1, \frac{3}{4}\rho_1]$. For the backward shift $(S_1 g)(t) := g(t - 1/R)$, since $(S_1 - I)(g * K_q)(t) = (2\delta_q)^{-1}(\int_{t - \delta_q - 1/R}^{t - \delta_q} g - \int_{t + \delta_q - 1/R}^{t + \delta_q} g)$, we have $\|(S_1 - I)(g * K_q)\|_\infty \le (R \delta_q)^{-1} \|g\|_\infty$; by induction, $\|(S_1 - I)^j \phi_q\|_\infty \le (4q / (\rho_1 R))^j$ for all $0 \le j \le q$. Set $\psi_q(c) := \prod_{\mu=1}^D \phi_q(c_\mu)$. For any $Y \in (\mathbb{Z}^d)^k$, $\xi \in [-\pi R, \pi R]^D$, and bounded $\psi$ supported in $[-\rho_1, \rho_1]^D$, define
$$
H_\psi(Y, \xi) := R^{-D} \sum_{Z \in \mathbb{Z}^D} F(Y + B Z)\, \psi(Z / R)\, e^{-i \xi \cdot Z / R}.
$$
For $R \rho_1 \ge 1$, the box $\{Z \in \mathbb{Z}^D : \|Z\|_\infty \le \rho_1 R\}$ has at most $(3 \rho_1 R)^D$ points, so $|H_\psi(Y, \xi)| \le A' \|\psi\|_\infty$ with $A' := A (3\rho_1)^D$ whenever $Y + BZ$ stays in the $\rho_{\mathrm{nb}}$-neighborhood.

Fix $X$ with $\max_i \|X_i / R - x_{0, i}\|_2 \le \rho_0$, and take $Y = X + R \sum_{\beta=1}^J s_\beta v_\beta$ with $s_\beta \in I_\beta \cap R^{-1}\mathbb{Z}$ (or $Y = X$ if $J = 0$). For each $r \in \{1, \dots, d\}$, order $\{1, \dots, k\}$ by strictly increasing $b_r \cdot Y_i$ (by Step 1, the shift from $Z$ is strictly smaller than every initial $b_r$-gap, so this ordering is preserved for all $\|Z\|_\infty \le \rho_1 R$), and let $U$ be any suffix in this ordering, with $w \in \{0, 1\}^D$ defined by $w_{i, r'} := \mathbf{1}_{\{i \in U,\, r' = r\}}$. Put $(E_w H_\psi)(Y, \xi) := H_\psi(Y + B w, \xi)$, $(R_w \psi)(c) := \psi(c - w/R)$, and $\zeta := e^{i \xi \cdot w / R}$. Reindexing $Z' = Z + w$ gives $E_w H_\psi = \zeta H_{R_w \psi}$, hence $(\zeta - 1) H_\psi = (E_w - 1) H_\psi - \zeta H_{(R_w - 1)\psi}$. Since $E_w$ and $R_w$ commute, iterating $q$ times yields
$$
(\zeta - 1)^q H_{\psi_q}(Y, \xi) = \sum_{j=0}^q \binom{q}{j} (-\zeta)^j (E_w - 1)^{q - j} H_{(R_w - 1)^j \psi_q}(Y, \xi).
$$
Because $q \le \rho_1 R / 8$, $(R_w - 1)^j \psi_q$ is supported in $[-\frac{7}{8}\rho_1, \frac{7}{8}\rho_1]^D \subset [-\rho_1, \rho_1]^D$. Telescoping $R_w - 1$ over the $|U| \le k$ coordinates with $w_\mu = 1$ expresses $(R_w - 1)^j \psi_q$ as a sum of at most $k^j$ products of shifted $(S_1 - I)^{j_\mu} \phi_q$ with $\sum j_\mu = j$, so $\|(R_w - 1)^j \psi_q\|_\infty \le (4 k q / (\rho_1 R))^j$. For each $Z$ with $\|Z\|_\infty \le \rho_1 R$ and $a_0 := q - j$: if $U = \emptyset$ or $U = \{1, \dots, k\}$, then $(E_w - 1)^{a_0} F(Y + BZ) = 0$ for $a_0 \ge 1$ by translation invariance (and has modulus $\le A$ for $a_0 = 0$); if $U$ is a proper nonempty suffix, the cut property at $\delta = \tau = 8\rho_1$ gives $\ell = \lfloor \tau R / (8 d_r) \rfloor = \lfloor \rho_1 R / d_r \rfloor \ge \rho_1 R / 4$ (for $\rho_1 R \ge 4$), so $2\ell \ge \rho_1 R / 2$ and Lemma 2.3(b) yields $|(E_w - 1)^{a_0} F(Y + BZ)| = |\langle \Phi_L, T^{2\ell}(T - I)^{a_0} \Phi_U \rangle| \le A (a_0 / (2\ell))^{a_0} \le A (2 q / (\rho_1 R))^{a_0}$. By the binomial theorem,
$$
|\zeta - 1|^q |H_{\psi_q}(Y, \xi)| \le A' \left(\frac{(4k + 2) q}{\rho_1 R}\right)^q.
$$
Pick a coordinate $\mu = (i, r)$ with $|\xi_\mu| = \|\xi\|_\infty$. The unit vector $e_\mu \in \mathbb{Z}^D$ is $w_1 - w_2$ for two consecutive suffixes in direction $r$, so $|e^{i \xi \cdot w_1 / R} - 1| + |e^{i \xi \cdot w_2 / R} - 1| \ge |e^{i \xi_\mu / R} - 1| = 2|\sin(\xi_\mu / (2R))| \ge 2 \|\xi\|_\infty / (\pi R)$. Hence at least one of the two suffixes has $|\zeta - 1| \ge \|\xi\|_\infty / (\pi R)$. Since $\pi(4k + 2) < \frac{16}{5} \cdot 5 k = 16 k < 20 k (J + 1)$ and $|H_{\psi_q}(Y, \xi)| \le A'$, we obtain
$$
|H_{\psi_q}(Y, \xi)| \le A'\, e^{-M_0}, \qquad M_0 := q \log \max\!\left(1, \frac{\|\xi\|_\infty}{C_0 q}\right).
$$

*Step 3: Propagation back to $X$ and finite-difference bounds.* If $J \ge 1$, notice $C_0 = \frac{20 k (J + 1)}{\rho_1} > \frac{J}{2\rho_1} = \frac{4}{\lambda u}$. Using $\log t \le t / e$ for $t \ge 1$, we have $0 \le M_0 \le \frac{\|\xi\|_\infty}{e C_0} \le \frac{\pi R}{e C_0} \le \frac{\pi}{4 e} \lambda u R < \frac{\lambda u R}{3}$. Fix $\beta \in \{1, \dots, J\}$, hold $s_1, \dots, s_{\beta - 1} \in I_\cdot \cap R^{-1}\mathbb{Z}$ and $s_{\beta + 1} = \dots = s_J = 0$, and put $Y' := X + R \sum_{\gamma < \beta} s_\gamma v_\gamma$. For each $Z$ with $\|Z\|_\infty \le \rho_1 R$, the cut $(L_\beta, U_\beta)$ at $Y' + BZ$ has gap at least $\frac{a}{8k} R$, so $\ell_\beta = \lfloor a R / (64 k d_{r'}) \rfloor$ satisfies $2\ell_\beta \ge \frac{a R}{64 k} - 2$. Since $8 u = \frac{a}{64 k (J + 1)} \le \frac{a}{128 k}$, for $R a \ge 512 k$ we have $\Re(2\ell_\beta + R z) \ge 1$ on $\{|z| < 8u\}$. Thus $f(z) := R^{-D} \sum_Z \langle \Phi_{L, Z}, T^{2\ell_\beta + R z} \Phi_{U, Z} \rangle \psi_q(Z/R) e^{-i \xi \cdot Z / R}$ is holomorphic on $\{|z| < 8u\}$, obeys $|f(z)| \le A'$, and equals $H_{\psi_q}(Y' + (R t) v_\beta, \xi)$ at every $t \in I_\beta \cap R^{-1}\mathbb{Z}$. Applying Lemma 4.1(b)(i) successively for $\beta = J, J - 1, \dots, 1$ (noting $\theta^{J - \beta} M_0 \le M_0 \le \lambda u R / 3$) yields
$$
|H_{\psi_q}(X, \xi)| \le 4^J A'\, e^{-\eta_k M_0} = 4^J A' \min\!\left(1, \left(\frac{C_0 q}{\|\xi\|_\infty}\right)^{\eta_k q}\right),
$$
which also holds trivially when $J = 0$.

Put $\sigma := \eta_k \rho_1 / 16$, and assume $R a \ge R_*(k)$ is large enough that $D + 2 \le \sigma R$ (and $\rho_1 R \ge 8$, $s_b R \ge 4$). For any multi-index $\alpha \in \mathbb{Z}_{\ge 0}^D$ with $m := |\alpha| \le \sigma R$, set $q := \lceil (m + D + 1)/\eta_k \rceil \le (m + D + 2)/\eta_k \le \rho_1 R / 8$. Since $m \le \rho_1 R / 16 < \rho_1 R / 4$, the forward-difference stencil of $\Delta_b^\alpha F(X)$ (where $\Delta_{b, \mu} F(X) := F(X + B e_\mu) - F(X)$) lies where $\psi_q = 1$. By Fourier inversion and $|e^{i \xi_\mu / R} - 1| \le \|\xi\|_\infty / R$, using $\frac{d}{dt}(2t)^D = D 2^D t^{D - 1}$ and $\eta_k q - m - D \ge 1$,
$$
R^m |\Delta_b^\alpha F(X)| \le \frac{4^J A'}{(2\pi)^D} \int_{[-\pi R, \pi R]^D} \|\xi\|_\infty^m \min\!\left(1, \left(\frac{C_0 q}{\|\xi\|_\infty}\right)^{\eta_k q}\right) d\xi \le 4^J A' \cdot 2 D (C_0 q)^{m + D}.
$$
Since $m + D + 2 \le (D + 3) \max(m, 1)$, $\max(m, 1)^D \le D!\, e^m$, and $\max(m, 1)^m \le e^m m!$, setting $C_1 := e^2 (D + 3) C_0 / \eta_k$ and $K_k := 4^J \cdot 2 D \cdot D!\, (3 \rho_1 C_0 (D + 3) / \eta_k)^D$ (note $\rho_1 C_0 = 20 k (J + 1)$, so $K_k$ depends only on $k$ after maximizing over $0 \le J \le k(k - 1)$), we obtain
$$
R^m |\Delta_b^\alpha F(X)| \le K_k A\, C_1^m\, m! \qquad (|\alpha| = m \le \sigma R).
$$

*Step 4: Tensor Newton polynomial.* Check that $s_b \le (18 D C_1)^{-1}$ in both cases (using $e^2 < 8$):
- In case (a), $D = 2k$, $D + 3 \le 4k$, so $18 D C_1 \le 18 \cdot 2k \cdot 8 \cdot 4k \cdot 320 k / a = 368640 k^3 / a < 5 \cdot 10^5 k^3 / a = s_b^{-1}$.
- In case (b), $D = 3k$, $D + 3 \le 5k$. If $J \ge 1$, $12/\lambda = 96 J(J + 2) \le 192 k^4 \le k^{12}$ (as $k \ge 2$), so $2 \log(12/\lambda) \le 24 \log k \le 24 k \le k^6$, giving $\theta \ge k^{-6}$ and $\eta_k^{-1} \le k^{6 k^2}$ (also true for $J = 0$). Also $18 D e^2 (D + 3) C_0 a \le 18 \cdot 3 \cdot 8 \cdot 5 \cdot 20 \cdot 64 \cdot 2 \cdot 512\, k^{10} < 2^{32} k^{10}$. Since $\log_2 k \le k$, we have $32 + 10 \log_2 k + 6 k^2 \log_2 k \le 32 + 10 k + 6 k^3 \le 16 k^3$ for all $k \ge 2$, so $18 D C_1 \le 2^{16 k^3} / a = s_b^{-1}$.

Put $c_0 := c(x_0)$, $N_\mu := \lfloor R(c_{0, \mu} - 2 s_b) \rfloor$, $X := B N \in (\mathbb{Z}^d)^k$, and $L_R := \lceil 4 s_b R \rceil + 2 \le 5 s_b R$ (for $s_b R \ge 4$). Then $D L_R \le 5 D s_b R \le \frac{5 R}{18 C_1} < \frac{\eta_k \rho_1 R}{16} = \sigma R$, and $\|X_i / R - x_{0, i}\|_2 \le d\sqrt{2} (2 s_b + 1/R) \le 15 s_b < \rho_1 / 2 \le \rho_0$. Define
$$
P_R(z) := \sum_{0 \le \alpha_\mu \le L_R} \Delta_b^\alpha F(X) \prod_{\mu=1}^D \binom{R c_\mu(z) - N_\mu}{\alpha_\mu}, \qquad P_{R, p}(z) := \sum_{\substack{0 \le \alpha_\mu \le L_R \\ |\alpha| \le p}} \Delta_b^\alpha F(X) \prod_{\mu=1}^D \binom{R c_\mu(z) - N_\mu}{\alpha_\mu}.
$$
If $Y \in (\mathbb{Z}^d)^k$ has $\|c(Y/R) - c_0\|_\infty < s_b$, then $n_\mu := c_\mu(Y) - N_\mu$ satisfies $0 < n_\mu < 3 s_b R + 1 \le L_R$, so $P_R(Y/R) = F(Y)$ by the binomial identity $E_\mu^{n_\mu} = (I + \Delta_{b, \mu})^{n_\mu}$. For any $z \in (\mathbb{C}^d)^k$ with $\|c(z) - c_0\|_\infty < s_b$ and $0 \le j < \alpha_\mu \le L_R$, we have $|R c_\mu(z) - N_\mu - j| \le s_b R + (2 s_b R + 1) + (4 s_b R + 2) \le 9 s_b R$. Using $\sum_{|\alpha| = m} m! / \alpha! = D^m$ and $9 C_1 D s_b \le 1/2$, the terms of total degree $m$ sum in modulus to at most $K_k A (9 C_1 D s_b)^m \le K_k A 2^{-m}$. Summing over $m \ge 0$ gives $|P_R(z)| \le 2 K_k A$, and summing over $m \ge p + 1$ gives $|P_R(z) - P_{R, p}(z)| \le K_k A 2^{-p}$. $\square$

### 4.3. One-energy analyticity transfer and shifted 2D Bernstein interpolation

**Lemma 4.3 (Analyticity transfer for one-energy correlations).** *Fix $k \ge 1$, $\gamma \in [5, 9)$, and $a_0 \in (0, 1]$. Let $y_0 = (y_{0, 1}, \dots, y_{0, 2k}) \in (\mathbb{R}^3)^{2k}$ satisfy $\|y_{0, i} - y_{0, j}\|_2 \ge a_0$ ($i \ne j$), and suppose there exists $b \in \mathcal{V}_{18}$ with $b \cdot y_{0, i} \ge a_0$ for all $1 \le i \le 2k$. Put $a := \frac{3}{5} a_0$ and $s_1 := \frac{1}{108} 2^{-16 (4k)^3} a$. Then there exist $C = C(k, \gamma, a_0) < \infty$ and $R_0 = R_0(k, a_0) \ge 4$ such that for every integer $R \ge R_0$, there is a polynomial $Q_R : \mathbb{C}^{6k} \to \mathbb{C}$ satisfying, on $\{z \in \mathbb{C}^{6k} : \|z - y_0\|_\infty < s_1\}$:*
1. *$Q_R(Y / R) = \langle \phi_\varepsilon(0) \prod_{i=1}^{2k} \sigma_{Y_i} \rangle_{\beta_c}$ for every $Y \in (\mathbb{Z}^3)^{2k}$ with $\|Y / R - y_0\|_\infty < s_1$;*
2. *$|Q_R(z)| \le C\, \big(R^{-\gamma} B_R^{(\gamma)}\big)^{1/2}\, g_\sigma(R)^k$.*

*Proof.* Set $h := \lfloor a_0 R / 2 \rfloor \in \mathbb{Z}$. For $R$ large enough, $h \ge \frac{12}{25} a_0 R \ge 4$ and $b \cdot y_{0, i} - h / R \ge \frac{12}{25} a_0$ for all $i$. Define the scaled affine reflection $\tilde\vartheta(x) := x + \frac{2(h/R - b \cdot x)}{b \cdot b} b$ (so $R \tilde\vartheta(x) = \vartheta_{b, h}(R x)$), and consider the $4k$-spin configuration $z_0 := (y_0, \tilde\vartheta(y_0)) \in (\mathbb{R}^3)^{4k}$. Pairs within $y_0$ or within $\tilde\vartheta(y_0)$ have separation at least $a_0 > a$, and for any $i, j$, $b \cdot (y_{0, i} - \tilde\vartheta(y_{0, j})) \ge \frac{24}{25} a_0$, so $\|y_{0, i} - \tilde\vartheta(y_{0, j})\|_2 \ge \frac{24}{25\sqrt{2}} a_0 > \frac{3}{5} a_0 = a$ (since $\frac{2}{25\sqrt{2}} \ge \frac{1}{20}$ and $12/20 = 3/5$).

Apply Lemma 4.2(b) to the pure $4k$-spin function $F_{4k}(W) := \langle \prod_{m=1}^{4k} \sigma_{W_m} \rangle_{\beta_c}$ around $z_0$ with $\mathcal{B} = (e_1, e_1 + e_2, e_1 + e_3)$ and separation $a$. To check the cut property, let $W \in (\mathbb{Z}^3)^{4k}$ satisfy $\max_m \|W_m / R - z_{0, m}\|_2 \le a/8$ (so pairwise separations are at least $3a/4$), and let $(L, U)$ have $\min_{U} b_r \cdot W_m - \max_L b_r \cdot W_m \ge \delta R$ with $\delta \ge \delta_* := a / (8192 (4k)^5)$. Pick an integer $h'$ nearest the midpoint of $\max_L b_r \cdot W_m$ and $\min_U b_r \cdot W_m$, and set $\ell := \lfloor \delta R / (8 d_r) \rfloor$. In $\mathcal{H}_{b_r, h'}$, put $\Phi_L := [\tau_{-\ell b_r} \Theta_{b_r, h'} \prod_{m \in L} \sigma_{W_m}]$ and $\Phi_U := [\tau_{-\ell b_r} \prod_{m \in U} \sigma_{W_m}]$. For $R$ large enough, every spin in $\Phi_L$ and $\Phi_U$ has $b_r$-height at least $h' + \delta R / 4$, so both lie in $\mathcal{A}_{b_r, h'}^{++}$, and since $\Theta_{b_r, h'} \tau_{-\ell b_r} \Theta_{b_r, h'} = \tau_{\ell b_r}$, translation by $-\ell b_r$ gives $\langle \Phi_L, T^{2\ell + j} \Phi_U \rangle = F_{4k}(W + j v)$ for all $2\ell + j \ge 1$. Moreover, in $\|\Phi_L\|^2$ (a $2|L|$-spin expectation), all $2|L|$ sites are pairwise separated by at least $c(k) a R$, so Lemma 2.1(d) and Proposition 1.3 give $\|\Phi_L\|^2 \le C_{k, a_0} g_\sigma(R)^{|L|}$, and similarly $\|\Phi_U\|^2 \le C_{k, a_0} g_\sigma(R)^{|U|}$. Since $|L| + |U| = 4k$, $\|\Phi_L\|\, \|\Phi_U\| \le C_{k, a_0} g_\sigma(R)^{2k} =: A$ (and $|F_{4k}(W)| \le A$).

Thus Lemma 4.2(b) gives a polynomial $P_R$ on $\{\|w - z_0\|_\infty < s_0\}$, where $s_0 := \frac{1}{3} 2^{-16(4k)^3} a = 36 s_1$, bounded by $2 K_{4k} A$ and agreeing with $F_{4k}$ on the mesh there. Because $\tilde\vartheta$ is an affine signed permutation of coordinates, it preserves $\|\cdot\|_\infty$, so $g(y, y') := P_R(y, \tilde\vartheta(y'))$ is holomorphic and bounded by $2 K_{4k} A$ on $\{\|y - y_0\|_\infty < s_0,\, \|y' - y_0\|_\infty < s_0\}$. By Cauchy's integral formula on polydisks of radius $s_0 / 2$, for all $\alpha \in \mathbb{Z}_{\ge 0}^{6k}$ and all $\|y - y_0\|_\infty, \|y' - y_0\|_\infty \le s_0 / 4$,
$$
|\partial_y^\alpha \partial_{y'}^\alpha g(y, y')| \le 2 K_{4k} A\, (\alpha!)^2 \left(\frac{2}{s_0}\right)^{2|\alpha|}.
$$

Now set $N_\mu := \lfloor R(y_{0, \mu} - 2 s_1) \rfloor$ and $L_R := \lceil 4 s_1 R \rceil + 2 \le 5 s_1 R$ (for $s_1 R \ge 4$). For every $\beta \in \mathbb{Z}_{\ge 0}^{6k}$ with $\beta_\mu \le L_R$, $\|(N + \beta)/R - y_0\|_\infty \le 4 s_1 = s_0 / 9 < s_0 / 4$ (and $b \cdot (N_i + \beta_i) > h$, since $8 s_1 < a_0 / 100$). In $\mathcal{H}_{b, h}$, set $\Psi_\varepsilon := [\phi_\varepsilon(\vartheta_{b, h}(0))]$ (supported in $x \cdot b \ge 2h - 1 > h$) and $v(Y) := [\prod_{i=1}^{2k} \sigma_{Y_i}]$. Then $F(Y) := \langle \phi_\varepsilon(0) \prod_{i=1}^{2k} \sigma_{Y_i} \rangle_{\beta_c} = \langle \Psi_\varepsilon, v(Y) \rangle_{\mathcal{H}_{b, h}}$, and $\|\Psi_\varepsilon\|^2 = G_\varepsilon(\frac{2h}{b \cdot b} b) \le g_\varepsilon(h) \le (R / \min(h, R))^\gamma R^{-\gamma} B_R^{(\gamma)} \le C_{\gamma, a_0} R^{-\gamma} B_R^{(\gamma)}$ (using monotonicity of $g_\varepsilon$ if $h > R$). For any $\alpha$ with $0 \le \alpha_\mu \le L_R$, the standard-basis forward difference $\Delta^\alpha v(N)$ satisfies
$$
\|\Delta^\alpha v(N)\|_{\mathcal{H}_{b, h}}^2 = \sum_{\beta, \beta' \le \alpha} (-1)^{|\alpha - \beta| + |\alpha - \beta'|} \binom{\alpha}{\beta}\binom{\alpha}{\beta'} g\!\left(\frac{N + \beta}{R}, \frac{N + \beta'}{R}\right) \le 2 K_{4k} A\, (\alpha!)^2 \left(\frac{2}{s_0 R}\right)^{2|\alpha|},
$$
by iterating the fundamental theorem of calculus $\Delta_{e_\mu} h(t) = \int_0^1 \partial_\mu h(t + \xi e_\mu)\, d\xi$. By Cauchy–Schwarz, $|\Delta^\alpha F(N)| \le \|\Psi_\varepsilon\| \sqrt{2 K_{4k} A}\, \alpha!\, (2 / (s_0 R))^{|\alpha|}$. Defining $Q_R(z) := \sum_{0 \le \alpha_\mu \le L_R} \Delta^\alpha F(N) \prod_{\mu=1}^{6k} \binom{R z_\mu - N_\mu}{\alpha_\mu}$, on $\{\|z - y_0\|_\infty < s_1\}$ we have $|R z_\mu - N_\mu - j| \le 9 s_1 R$ and $9 s_1 \cdot (2 / s_0) = 1/2$, so $|Q_R(z)| \le \|\Psi_\varepsilon\| \sqrt{2 K_{4k} A} \prod_{\mu=1}^{6k} \sum_{\alpha_\mu \ge 0} 2^{-\alpha_\mu} = 2^{6k} \|\Psi_\varepsilon\| \sqrt{2 K_{4k} A}$, and $Q_R(Y/R) = F(Y)$ on the mesh as in Lemma 4.2. $\square$

Next we prove a shifted two-dimensional Bernstein-ellipse interpolation lemma (refining [Hua26b, Lemma 3.6]) that gives the explicit contour-shift height $h_0 = 7/20$ used in Theorem 1.1(a). For $\rho > 1$, let $E_\rho := \{z \in \mathbb{C} : |z - 1| + |z + 1| \le \rho + \rho^{-1}\}$ be the closed Bernstein ellipse with foci $\pm 1$ and semi-major axis $\frac{1}{2}(\rho + \rho^{-1}) = \cosh(\log \rho)$, the image of $\{\rho^{-1} \le |w| \le \rho\}$ under $w \mapsto \frac{1}{2}(w + w^{-1})$.

**Lemma 4.4 (Shifted 2D Bernstein-ellipse interpolation).** *Let $K : \mathbb{Z}^2 \to \mathbb{R}$ be a planar delayed-RP kernel (in the sense of Lemma 2.3(c)), and suppose that for some $\gamma \in [5, 9)$, $R \ge 4$, and $E_0 > 0$, one has $|K(x)| \le E_0 \max(1, (R / \|x\|_\infty)^{\gamma - 1})$ for all $x \in \mathbb{Z}^2$ with $\|x\|_\infty \ge 4$. Let $x_0, p_1 \in \mathbb{R}^2$ satisfy $\rho_* := \|x_0\|_2 > 0$, $\|p_1\|_2 \le \rho_*$, and $p_1 \cdot x_0 \ge \|p_1\|_2 \rho_* \cos(\pi/12)$. Assume $R \rho_* \ge 10^5$, and let $m \ge 1$ be an integer with $m^2 \le \frac{1}{2} R \rho_*$. Then there exists a polynomial $P : \mathbb{C}^2 \to \mathbb{C}$ of total degree at most $2m$ and an absolute constant $C_B < \infty$ such that, setting $A_* := E_0 \max(1, \rho_*^{-(\gamma - 1)})$:*
1. *$|P(y / R) - K(y)| \le C_B A_* (m + 2)^2 e^{-0.206\, m}$ for every $y \in \mathbb{Z}^2$ with $\|y / R - x_0\|_2 \le \frac{1}{20} \rho_*$;*
2. *for all $t \in [-1/200, 1/200]$ and $h \in [-9/25, 9/25]$, $|P(x_0 + p_1 (e^{t + i h} - 1))| \le C_B A_*$;*
3. *for all $z \in \mathbb{C}^2$ with $\|z - x_0\|_2 \le \frac{1}{20} \rho_*$, $|P(z)| \le C_B A_*$.*

*Proof.* First record three elementary facts for polynomials on $[-1, 1]$. (i) If $\deg q \le j$ and $\|q\|_{[-1, 1]} \le 1$, then $w \mapsto w^{-j} q((w + w^{-1})/2)$ is holomorphic on $\{|w| > 1\}$ (including $\infty$) and bounded by $1$ on $|w| = 1$, so $|q(z)| \le \rho^j$ on $E_\rho$ for every $\rho > 1$. (ii) For $x \in [-1, 1]$ and $\rho = 1 + 1/j$ ($j \ge 1$), the disk $|z - x| \le r_j := (\rho - 1)^2 / (2\rho) = (2j(j+1))^{-1} \ge (4j^2)^{-1}$ lies in $E_\rho$ (since $|z - 1| + |z + 1| \le |x - 1| + |x + 1| + 2 r_j = \rho + \rho^{-1}$), so Cauchy's estimate gives $|q'(x)| \le \rho^j / r_j \le 4 e j^2 \|q\|_{[-1, 1]}$. (iii) If $g$ is holomorphic and bounded by $A$ on a neighborhood of $E_{\rho_0}$, then $g((w + w^{-1})/2) = c_0 + \sum_{k=1}^\infty c_k (w^k + w^{-k})$ has $|c_k| \le A \rho_0^{-k}$ by Cauchy's estimate on $|w| = \rho_0$; since $w^k + w^{-k} = 2 T_k((w + w^{-1})/2)$ has degree $k$, the truncation $q_j$ of degree $j$ obeys $\|g - q_j\|_{[-1, 1]} \le 2 A \rho_0^{-j-1} / (1 - \rho_0^{-1})$.

Choose $Q \in D_4$ so that $Q x_0 = (x_{0, 1}, x_{0, 2})$ satisfies $x_{0, 1} \ge x_{0, 2} \ge 0$ (angle $\alpha \in [0, \pi/4]$). Then $x_{0, 1} \ge \rho_* / \sqrt{2} > \frac{7}{10} \rho_*$ and $x_{0, 1} + x_{0, 2} \ge \rho_*$. Since $Q$ is orthogonal, $Q p_1 = \lambda \rho_* (\cos \beta, \sin \beta)$ for some $\lambda \in [0, 1]$ and $\beta \in [\alpha - \pi/12, \alpha + \pi/12] \subset [-\pi/12, \pi/3]$ (if $p_1 = 0$, take $\lambda = 0, \beta = 0$). By $D_4$-invariance of $K$, replacing $P$ by $P \circ Q$, we may assume $Q = I$.

Put $x_0^{\mathrm{g}} := \lfloor R x_0 \rfloor \in \mathbb{Z}^2$ (so $\|x_0^{\mathrm{g}} / R - x_0\|_\infty \le 1/R \le 10^{-5} \rho_*$), $S := \lfloor 16 R \rho_* \rfloor \in [\frac{1599}{100} R \rho_*, 16 R \rho_*]$, and $D_0 := \lfloor \frac{1}{10} R \rho_* \rfloor$. On $\{-S, \dots, S\}^2$, define $H(n_1, n_2) := K(x_0^{\mathrm{g}} + u_1 e_1 + u_2 (e_1 + e_2))$ where $u_i := S - D_0 + n_i \in [-D_0, 2S - D_0]$. Put $\rho_{1, 0} := e^{245/1000}$ and $\rho_{2, 0} := e^{206/1000}$, so $\cosh(245/1000) - 1 < 302/10000$ and $\cosh(206/1000) - 1 < 213/10000$ (checked in `verify.py`). Set $a_0 := \lfloor \frac{4}{1000} R \rho_* \rfloor \ge 400$ and $A_1 := (1/0.003)^8 A_* \le C A_*$ (since $\gamma - 1 < 8$ and $a_0 \ge 0.003 R \rho_*$).
- For fixed $n_2 \in \{-S, \dots, S\}$ and $z_1$ in a small neighborhood of $E_{\rho_{1, 0}}$, $\Re(x_{0, 1}^{\mathrm{g}} + u_2 + S - D_0 + S z_1) \ge (0.7 - 0.0001 - 0.1 - 0.1 - 16 \cdot 0.0302) R \rho_* > 0.01 R \rho_* > 2 a_0$. Writing $y_2 := x_{0, 2}^{\mathrm{g}} + u_2$, in $\mathcal{H}_{e_1}(K)$ the function $z_1 \mapsto \langle b_{a_0 e_1}, T_{e_1}^{x_{0, 1}^{\mathrm{g}} + u_2 + S - D_0 + S z_1 - 2 a_0} b_{a_0 e_1 - y_2 e_2} \rangle$ is holomorphic there, agrees with $H(n_1, n_2)$ at $z_1 = n_1 / S$, and is bounded by $K(2 a_0, 0) \le A_1$.
- For fixed $n_1 \in \{-S, \dots, S\}$ and $z_2$ in a small neighborhood of $E_{\rho_{2, 0}}$, put $b_2 := e_1 + e_2$ and $L_1 := x_{0, 1}^{\mathrm{g}} + x_{0, 2}^{\mathrm{g}} + u_1$. Then $\Re(L_1 + 2(S - D_0 + S z_2)) \ge (1 - 0.0002 - 0.1 - 2(0.1 + 16 \cdot 0.0213)) R \rho_* > 0.01 R \rho_* > 2 a_0 + 1$. Let $\varepsilon_1 \in \{0, 1\}$ be $L_1 \bmod 2$, set $p_0 := (a_0, 0)$ (so $p_0 \cdot b_2 = a_0$), $k_0 := (L_1 - 2 a_0 - \varepsilon_1)/2 \in \mathbb{Z}$, and $q_0 := \vartheta_{b_2, 0}(p_0 + k_0 b_2 - (x_0^{\mathrm{g}} + u_1 e_1))$ (so $q_0 \cdot b_2 = a_0 + \varepsilon_1 \ge a_0$ and $p_0 - \vartheta_{b_2, 0}(q_0) + (k_0 + u_2) b_2 = x_0^{\mathrm{g}} + u_1 e_1 + u_2 b_2$). In $\mathcal{H}_{b_2}(K)$, $z_2 \mapsto \langle b_{p_0}, T_{b_2}^{k_0 + S - D_0 + S z_2} b_{q_0} \rangle$ is holomorphic on a neighborhood of $E_{\rho_{2, 0}}$ (as $\Re(k_0 + S - D_0 + S z_2) > 0$), agrees with $H(n_1, n_2)$ at $z_2 = n_2 / S$, and is bounded by $|K(a_0, a_0)|^{1/2} |K(a_0 + \varepsilon_1, a_0 + \varepsilon_1)|^{1/2} \le A_1$.

For $0 \le j \le m$ (note $m < S$), choose $j + 1$ nodes in $\{-1, (-S+1)/S, \dots, 1\}$ maximizing the absolute Vandermonde determinant, and let $I_j$ be the resulting Lagrange interpolation operator; by Cramer's rule each cardinal polynomial has modulus at most $1$ on the grid, so $\|I_j\|_{\mathrm{grid}} \le j + 1$. Set $I_{-1} := 0$ and $\Delta_j := I_j - I_{j-1}$ ($\|\Delta_j\|_{\mathrm{grid}} \le 2j + 1$). By (iii) and polynomial reproduction, on a line with ellipse $\rho_{i, 0}$, $\|g - I_j g\|_{\mathrm{grid}} \le (j + 2) \frac{2 A_1}{1 - \rho_{i, 0}^{-1}} \rho_{i, 0}^{-j-1}$ and $\|\Delta_j g\|_{\mathrm{grid}} \le C_0 A_1 (j + 2) \rho_{i, 0}^{-j}$ for all $j \ge 0$ (with $C_0 := 4 / (1 - \rho_{2, 0}^{-1})$). Put $\widetilde P(z_1, z_2) := (I_m \otimes I_m) H(z_1, z_2) = \sum_{j_1, j_2 = 0}^m (\Delta_{j_1} \otimes \Delta_{j_2}) H(z_1, z_2)$. Telescoping $I - I_m \otimes I_m = (I - I_m) \otimes I + I_m \otimes (I - I_m)$ gives $\|H - \widetilde P\|_{\mathrm{grid}} \le C A_1 (m + 2)^2 \rho_{2, 0}^{-m}$. Moreover, $\|(\Delta_{j_1} \otimes \Delta_{j_2}) H\|_{\mathrm{grid}}$ is bounded by both $2 C_0 A_1 (j_1 + 2)(j_2 + 2) \rho_{1, 0}^{-j_1}$ and $2 C_0 A_1 (j_1 + 2)(j_2 + 2) \rho_{2, 0}^{-j_2}$, hence by $2 C_0 A_1 (j_1 + 2)(j_2 + 2) \rho_{1, 0}^{-\theta j_1} \rho_{2, 0}^{-(1 - \theta) j_2}$ for every $\theta \in [0, 1]$. For any polynomial $q$ of degree at most $m$ in each variable, moving a real maximizer on $[-1, 1]^2$ to a nearest grid point (distance at most $(2S)^{-1}$ per coordinate) and applying (ii) gives $\|q\|_{[-1, 1]^2} - \|q\|_{\mathrm{grid}} \le 2 \cdot \frac{1}{2S} \cdot 4 e m^2 \|q\|_{[-1, 1]^2} \le \frac{1}{2} \|q\|_{[-1, 1]^2}$ (since $4 e m^2 / S \le 2 e / 15.99 < 1/2$), so $\|q\|_{[-1, 1]^2} \le 2 \|q\|_{\mathrm{grid}}$. Therefore, by (i), whenever $(z_1, z_2) \in E_{\rho_1} \times E_{\rho_2}$ with $\theta_1 + \theta_2 \le 19/20$, where $\theta_i := \log \rho_i / \log \rho_{i, 0} \ge 0$, choosing $\theta := \theta_1 + 1/40 \in [0, 1]$ gives
$$
|\widetilde P(z_1, z_2)| \le 4 C_0 A_1 \sum_{j_1, j_2 = 0}^m (j_1 + 2)(j_2 + 2)\, \rho_{1, 0}^{-j_1 / 40}\, \rho_{2, 0}^{-j_2 / 40} \le C_B A_*.
$$

Define $P(w) := \widetilde P(z_1(w), z_2(w))$ where $R w - x_0^{\mathrm{g}} = u_1 e_1 + u_2 (e_1 + e_2)$ (so $u_1 = (R w_1 - x_{0, 1}^{\mathrm{g}}) - (R w_2 - x_{0, 2}^{\mathrm{g}})$, $u_2 = R w_2 - x_{0, 2}^{\mathrm{g}}$) and $z_i = -1 + (D_0 + u_i)/S$. For $y \in \mathbb{Z}^2$ with $\|y/R - x_0\|_2 \le \rho_* / 20$, $|u_i| \le (\frac{\sqrt{2}}{20} + 10^{-4}) R \rho_* < 0.08 R \rho_* < D_0$, proving (1).

For (2), note that for $z = -1 + \xi + i \eta$ with $0 < \xi \le 1/4$ and $\eta \ge 0$, the quantity $a(\xi, \eta) := \frac{1}{2}(|z + 1| + |z - 1|) = \frac{1}{2}(\sqrt{\xi^2 + \eta^2} + \sqrt{(2 - \xi)^2 + \eta^2})$ is nonincreasing in $\xi$ (its $\xi$-derivative is $\frac{1}{2}(\frac{\xi}{\sqrt{\xi^2 + \eta^2}} - \frac{2 - \xi}{\sqrt{(2 - \xi)^2 + \eta^2}}) \le 0$) and nondecreasing in $\eta$. Since $\sqrt{(2 - \xi)^2 + \eta^2} \le 2 - \xi + \frac{\eta^2}{2(2 - \xi)}$ and $4(2 - \xi) \ge 7$, we have $a(\xi, \eta) - 1 \le x(\xi, \eta) := \frac{\eta^2}{2(\sqrt{\xi^2 + \eta^2} + \xi)} + \frac{\eta^2}{7}$. Because $\cosh(\tau) \ge 1 + \tau^2 / 2$ for all $\tau \ge 0$, $z \in E_{\exp(\sqrt{2 x(\xi, \eta)})}$.

For $w = x_0 + p_1 (e^{t + i h} - 1)$ with $|t| \le 1/200$ and $|h| \le 9/25$, we have $|\Re(e^{t + i h} - 1)| < 7/100$ and $|\Im(e^{t + i h} - 1)| < 3545/10000$. Writing $c_1(\beta) := |\cos \beta - \sin \beta|$ and $c_2(\beta) := |\sin \beta|$, since $\lambda \in [0, 1]$, $R x_0 - x_0^{\mathrm{g}}$ is real of $\ell^\infty$ norm at most $1$, $D_0 \ge 0.1 R \rho_* - 1$, and $S \in [15.99 R \rho_*, 16 R \rho_*]$, we obtain for $i = 1, 2$:
$$
\frac{98/1000 - (7/100) c_i(\beta)}{16} \le \xi_i \le \frac{102/1000 + (7/100) c_i(\beta)}{1599/100} < \frac{1}{4}, \qquad |\Im z_i| \le \frac{(355/1000) c_i(\beta)}{16}.
$$
Since $[-\pi/12, \pi/3] \subset [-27/100, 105/100] \subset [-\pi/4, \pi/2]$, on which $\cos \beta - \sin \beta$ is strictly decreasing and $\sin \beta$ is strictly increasing, we partition $[-27/100, 105/100]$ into four subintervals of width $33/100$ and evaluate the upper bound $\sqrt{2 x(\xi_1, \eta_1)} / 0.245 + \sqrt{2 x(\xi_2, \eta_2)} / 0.206$ at the rational caps $(\bar c_1, \bar c_2)$ (all four rows verified in exact rational arithmetic in `verify.py`):

| Subinterval for $\beta$ | $\bar c_1 \ge \max \lvert \cos \beta - \sin \beta \rvert$ | $\bar c_2 \ge \max \lvert \sin \beta \rvert$ | Upper bound on $\theta_1 + \theta_2$ |
| --- | --- | --- | --- |
| $[-27/100, 6/100]$ | $124/100$ | $27/100$ | $\le 930/1000 < 19/20$ |
| $[6/100, 39/100]$ | $94/100$ | $39/100$ | $\le 918/1000 < 19/20$ |
| $[39/100, 72/100]$ | $55/100$ | $66/100$ | $\le 917/1000 < 19/20$ |
| $[72/100, 105/100]$ | $38/100$ | $87/100$ | $\le 929/1000 < 19/20$ |

(If $\eta_i = 0$, replace $\rho_i = 1$ by $\rho_i = 1 + \varepsilon$ with $\varepsilon \downarrow 0$.) Thus $\theta_1 + \theta_2 \le 19/20$ on every subinterval, proving (2). For (3), if $\|z - x_0\|_2 \le \rho_* / 20$, then $|\Re u_i|, |\Im u_i| \le (\sqrt{2}/20 + 2 \cdot 10^{-5}) R \rho_* < 0.072 R \rho_*$, so $0 < 0.026/16 = (0.098 - 0.072)/16 \le \xi_i \le (0.102 + 0.072)/15.99 < 1/4$ and $|\Im z_i| \le 0.072/15.99 < 0.08/16$, which gives $a(\xi_i, |\Im z_i|) - 1 \le x(0.026/16, 0.08/16) \le 0.0026$ and $\theta_1 + \theta_2 \le \sqrt{0.0052}(1/0.245 + 1/0.206) < 0.7 < 19/20$. $\square$

---

## 5. Two-Point Rotational Invariance and Sharpness at $\gamma = 9$

### 5.1. Reduction from $\mathbb{Z}^3$ to $\mathbb{Z}^2$ by transverse smearing

**Lemma 5.1 (Transverse $x_3$-smearing and 3D rotation reduction).** *Let $G : \mathbb{Z}^3 \to \mathbb{R}$ be a delayed-RP kernel, let $\gamma > 1$, and let $R \ge 4$ be an integer.*

*(a) Fix $K_0 \ge 1$ and any real function $f : \mathbb{Z} \to \mathbb{R}$ satisfying $|f(w)| \le R^{-1} \mathbf{1}_{\{|w| \le K_0 R\}}$. Define $G_f : \mathbb{Z}^2 \to \mathbb{R}$ by*
$$
G_f(x_1, x_2) := \sum_{w_1, w_2 \in \mathbb{Z}} f(w_1) f(w_2)\, G(x_1, x_2, w_1 - w_2).
$$
*Then $G_f$ is a planar delayed-RP kernel, and there exists $C = C(\gamma, K_0) < \infty$ (independent of $G$, $f$, and $R$) such that*
$$
|G_f(x)| \le C\, R^{-\gamma} B_R^{(\gamma)}(G)\, \max\!\left(1, \left(\frac{R}{\|x\|_\infty}\right)^{\gamma - 1}\right) \qquad (\|x\|_\infty \ge 4),
$$
*and $|G_f(x)| \le C\, R^{-1}\big(B_R^{(\gamma)}(G) + \|G\|_\infty\big)$ for $\|x\|_\infty \le 3$.*

*(b) Fix $\delta_0 \in (0, 1)$, $0 < \nu < \delta_0$, $0 < c_1 \le C_1 < \infty$, and $A_0 \ge 0$. Set $c_2 := c_1 / 2$, $C_2 := C_1$, and $K_0 := \max(1, 3 C_1 + 1)$. Suppose that for some $E_R \ge R^{-\gamma} B_R^{(\gamma)}(G)$ and $M_0 < \infty$ (independent of $f$), every real $f$ with $|f(w)| \le R^{-1} \mathbf{1}_{\{|w| \le K_0 R\}}$ and all $x', y' \in \mathbb{Z}^2$ with $c_2 R \le \|x'\|_2, \|y'\|_2 \le C_2 R$ and $\big|\|x'\|_2 - \|y'\|_2\big| \le 2$ satisfy $|G_f(x') - G_f(y')| \le M_0 R^{-\delta_0} E_R$. Then there exist $C' = C'(\gamma, \nu, c_1, C_1, A_0) < \infty$ and $R_1 = R_1(\nu, c_1, C_1) \ge 4$ (independent of $G$ and $M_0$) such that whenever $R \ge R_1$, for all $x, y \in \mathbb{Z}^3$ with $c_1 R \le \|x\|_2, \|y\|_2 \le C_1 R$ and $\big|\|x\|_2 - \|y\|_2\big| \le A_0$,*
$$
|G(x) - G(y)| \le C' (1 + M_0)\, R^{-(\delta_0 - \nu)}\, E_R.
$$

*Proof.* (a) Clearly $G_f$ is bounded, real, and $D_4$-invariant. For any planar mirror vector $v$ (embedded in $\mathbb{Z}^2 \times \{0\}$), admissible $h \in \{0, -1/2\}$, and finite $S \subset \{x \in \mathbb{Z}^2 : x \cdot v \ge 2\}$, since $\vartheta_{v, h}(y, w_2) = (\vartheta_{v, h}(y), w_2)$, we have
$$
\sum_{x, y \in S} \overline{c_x}\, c_y\, G_f(x - \vartheta_{v, h}(y)) = \sum_{x, y \in S} \sum_{w_1, w_2 \in \mathbb{Z}} \overline{c_x f(w_1)}\, c_y f(w_2)\, G\big((x, w_1) - \vartheta_{v, h}(y, w_2)\big) \ge 0.
$$
Write $g(m) := G(m e_1)$ and $B := B_R^{(\gamma)}(G)$. Since $\sum_{w_2} |f(w_2)| \le 2 K_0 + 1$, changing variables $w = w_1 - w_2$ gives $|G_f(x)| \le (2 K_0 + 1) R^{-1} \sum_{|w| \le 2 K_0 R} |G(x_1, x_2, w)|$. For $t := \|x\|_\infty \ge 4$, Lemma 2.3(c) gives $|G(x_1, x_2, w)| \le g(\max(t, |w|))$. If $t \ge R$, each of the at most $(4 K_0 + 1) R$ terms is at most $g(R) \le R^{-\gamma} B$, yielding $|G_f(x)| \le (2 K_0 + 1)(4 K_0 + 1) R^{-\gamma} B$. If $4 \le t < R$, split the sum into $|w| \le t$ (at most $(2t + 1) t^{-\gamma} B \le 3 t^{1 - \gamma} B$), $t < |w| \le R$ (at most $2 B \sum_{w = t+1}^R w^{-\gamma} \le \frac{2}{\gamma - 1} t^{1 - \gamma} B$), and $R < |w| \le 2 K_0 R$ (at most $4 K_0 R \cdot R^{-\gamma} B \le 4 K_0 t^{1 - \gamma} B$, as $\gamma > 1$). Multiplying by $(2 K_0 + 1) R^{-1}$ gives $C R^{-\gamma} B (R / t)^{\gamma - 1}$. For $t \le 3$, the terms with $|w| \le 3$ give at most $7 \|G\|_\infty$, and $|w| \ge 4$ gives at most $2 B (4^{-\gamma} + \frac{1}{\gamma - 1} 4^{1 - \gamma} + 2 K_0 R^{1 - \gamma}) \le C_{\gamma, K_0} B$.

(b) If $E_R = 0$, then $G(4 e_1) = 0$, so $G(x) = G(y) = 0$ whenever $c_1 R / \sqrt{3} \ge 4$ by Lemma 2.3(c); assume $E_R > 0$. Fix a real even $\chi \in C_c^\infty((-3 C_1 - 1, 3 C_1 + 1))$ with $0 \le \chi \le 1$ and $\chi = 1$ on $[-2 C_1, 2 C_1]$, and put $\Phi_R(w) := R^{-1} \sum_{w_2 \in \mathbb{Z}} \chi((w_2 + w)/R) \chi(w_2 / R)$. Then $\Phi_R$ is even, supported in $\{|w| \le 2 K_0 R\}$, and for $|w_0| \le C_1 R$ we have $\Phi_R(w_0) \ge R^{-1}(2 \lfloor C_1 R \rfloor + 1) \ge C_1$. For $k_3 \in [-\pi, \pi]$, set $f_c(w) := R^{-1} \chi(w/R) \cos(k_3 w)$ and $f_s(w) := R^{-1} \chi(w/R) \sin(k_3 w)$. Since $\cos(k_3 w_1)\cos(k_3 w_2) + \sin(k_3 w_1)\sin(k_3 w_2) = \cos(k_3(w_1 - w_2))$ and both $\Phi_R$ and $G(x', \cdot)$ are even in $w$,
$$
S(x', k_3) := G_{f_c}(x') + G_{f_s}(x') = R^{-1} \sum_{w \in \mathbb{Z}} \Phi_R(w)\, G(x'_1, x'_2, w)\, e^{i k_3 w}.
$$
Hence, for any $|w_0| \le C_1 R$, Fourier inversion gives $G(x'_1, x'_2, w_0) = \frac{R}{\Phi_R(w_0)} \int_{-\pi}^\pi S(x', k_3) e^{-i k_3 w_0}\, \frac{dk_3}{2\pi}$.

To bound the high-frequency tail, fix $j := \lceil 2 / \nu \rceil + 2$. For any $x' \in \mathbb{Z}^2$ with $\|x'\|_2 \ge c_2 R$ and any $w \in \mathbb{Z}$, apply Lemma 4.2(b) with $k = 2$, $\mathcal{B} = (e_1, e_1 + e_2, e_1 + e_3)$, and $a = c_2$ to $F(u, v) := G(v - u)$ around $(0, (x'_1, x'_2, w)/R)$. (For any cut with $b_r \cdot (Y_2 - Y_1) = l \ge \delta R$, $\delta \ge c_2 / (8192 \cdot 32)$, setting $\ell = \lfloor \delta R / (8 d_r) \rfloor$ and splitting $l$ into $\lfloor l/2 \rfloor + \lceil l/2 \rceil$ as in Lemma 3.4(b) gives $F(Y_1, Y_2 + m b_r) = \langle b_{p'}, T_{b_r}^{2\ell + m} b_{q'} \rangle_{\mathcal{H}_{b_r}(G)}$ with $p' \cdot b_r, q' \cdot b_r \ge \delta R / 4 \ge 4$ for large $R$, so $\|\Phi_L\| \|\Phi_U\| \le g(\lfloor \delta_* R / 4 \rfloor) \le C_{\gamma, c_1} E_R$; when $Y_1$ is above $Y_2$, use $G(-z) = G(z)$.) By Cauchy's estimate and the fundamental theorem of calculus on the resulting polynomial $P_R$, for $R \ge R_1(\nu, c_1, C_1)$ and all $0 \le b \le j$, $|\Delta_{e_3}^b G(x'_1, x'_2, w)| \le C_j R^{-b} E_R$ uniformly in $w \in \mathbb{Z}$. Since $|\Delta_w^{j - b} \Phi_R(w)| \le C_j R^{-(j - b)}$, the discrete Leibniz rule and $j$-fold summation by parts (using $|e^{-i k_3} - 1| = 2|\sin(k_3/2)| \ge 2|k_3|/\pi$) yield $|S(x', k_3)| \le C_j' E_R (R |k_3|)^{-j}$ for $0 < |k_3| \le \pi$.

Therefore, for any $x', y' \in \mathbb{Z}^2$ with $c_2 R \le \|x'\|_2, \|y'\|_2 \le C_2 R$, $\big|\|x'\|_2 - \|y'\|_2\big| \le 2$, and $|w_0| \le C_1 R$, splitting the $k_3$-integral at $|k_3| = R^{\nu - 1}$ gives
$$
|G(x', w_0) - G(y', w_0)| \le \frac{R}{C_1}\left(\frac{2 R^{\nu - 1}}{2\pi} \cdot 2 M_0 R^{-\delta_0} E_R + \frac{2}{\pi} \int_{R^{\nu - 1}}^\pi C_j' E_R (R t)^{-j}\, dt\right) \le C'' (1 + M_0) R^{-(\delta_0 - \nu)} E_R,
$$
since $(j - 1)\nu \ge 2 > \delta_0$.

Finally, reduce 3D to two planar steps (as in [Dam26, angles.md Section 4.1]). Given $x \in \mathbb{Z}^3$ with $c_1 R \le \|x\|_2 \le C_1 R$, by $O_h$-symmetry assume $x_1 \ge x_2 \ge x_3 \ge 0$, so $x_1 \ge c_1 R / \sqrt{3}$. Put $s_1 := \lfloor \sqrt{x_1^2 + x_2^2} \rfloor$ and $r_0 := \lfloor \|x\|_2 \rfloor$. For $R$ large enough, $s_1 \ge c_1 R / \sqrt{3} - 1 \ge c_2 R$, and both $\big|\sqrt{x_1^2 + x_2^2} - s_1\big| < 1$ and $\big|\sqrt{s_1^2 + x_3^2} - r_0\big| < 1$ (since $0 \le \|x\|_2 - \sqrt{s_1^2 + x_3^2} \le \sqrt{x_1^2 + x_2^2} - s_1 < 1$ and $0 \le \|x\|_2 - r_0 < 1$). Comparing $G(x_1, x_2, x_3)$ with $G(s_1, 0, x_3) = G(s_1, x_3, 0)$ and then with $G(r_0, 0, 0) = g(r_0)$ gives $|G(x) - g(r_0)| \le 2 C''(1 + M_0) R^{-(\delta_0 - \nu)} E_R$. Doing the same for $y$ with $r_1 := \lfloor \|y\|_2 \rfloor$, we have $|r_0 - r_1| \le A_0 + 1$, and by convexity of $g$ on $\mathbb{Z}_{\ge 4}$, $0 \le g(m) - g(m + 1) \le \frac{2}{m} g(\lfloor m/2 \rfloor) \le C_{\gamma, c_1} R^{-1} E_R$ for $m \ge c_2 R$ (with $\lfloor c_2 R / 2 \rfloor \ge 4$), so $|g(r_0) - g(r_1)| \le C R^{-1} E_R$. $\square$

### 5.2. Position-space two-step continuation and proof of Theorem 1.1(a)

For $B \ge 1$, $\beta_0 \ge 1$, and $\mu \in (0, 1)$, define the entire, even, real-on-$\mathbb{R}$ smoothing kernel (extending [Hua26b, Section 6.2.1])
$$
\psi_{B, \beta_0, \mu}(l) := e^{-\beta_0 (\cosh(\mu l) - 1)}\, \frac{\sin(B l)}{\pi l} \qquad \big(\psi_{B, \beta_0, \mu}(0) := B / \pi\big).
$$

**Lemma 5.2 (Smoothing kernel bounds and contour-shift inversion).**

*(a) For all $B \ge 1$, $\beta_0 \ge 1$, $\mu \in (0, 1)$, $w \in \mathbb{R}$, and $|s| \le \pi/2$,*
$$
|\psi_{B, \beta_0, \mu}(w + i s)| \le \frac{B}{\pi}\, \exp\!\big(\beta_0 + \tfrac{\pi}{2} B - \beta_0 \cos(\mu \pi / 2) \cosh(\mu w)\big),
$$
*and for $s = 0$, $|\psi_{B, \beta_0, \mu}(w)| \le \frac{B}{\pi} e^{-\beta_0 (\cosh(\mu w) - 1)}$.*

*(b) (Multi-chart shift.) Set $\mu = 99/100$, $h_0 = 7/20$, $s_0 = 1/200$, and for an integer $N_0 \ge 1$ put $L_0 := (N_0 + 1/2) s_0$ and $I_k := [(k - 1/2) s_0, (k + 1/2) s_0]$ ($-N_0 \le k \le N_0$). Suppose each $f_k$ is holomorphic on a neighborhood of $I_k \times [-h_0, h_0]$ with $|f_k(t + i y)| \le M_0 e^{8|t|}$, and $|f_k(z) - f_{k+1}(z)| \le \varepsilon_{\mathrm{s}}$ for all $z = (k + 1/2) s_0 + i y$, $|y| \le h_0$, $-N_0 \le k < N_0$. Then for an absolute constant $C < \infty$ and all $B \ge 1$,*
$$
\left|\sum_{k = -N_0}^{N_0} \int_{I_k} f_k(l)\, \psi_{B, 1, \mu}(l)\, dl - f_0(0)\right| \le C M_0 \Big(e^{-h_0 B} + e^{-\frac{1}{8} e^{\mu L_0}}\Big) + C (N_0 + 1)\, \varepsilon_{\mathrm{s}}.
$$

*(c) (Single-chart shift.) Let $B \ge 2$, $0 < l_0 \le 1$, and $h := l_0 / 4$. If $f$ is holomorphic on a neighborhood of $[-l_0, l_0] \times [-h, h]$ with $|f| \le M_0$ there, then for an absolute constant $C < \infty$,*
$$
\left|\int_{-l_0}^{l_0} f(l)\, \psi_{B, B, 1/2}(l)\, dl - f(0)\right| \le C l_0^{-1} M_0\, e^{-B l_0^2 / 16}.
$$

*Proof.* (a) Since $\frac{\sin z}{z} = \frac{1}{2}\int_{-1}^1 e^{i t z}\, dt$, we have $|\frac{\sin(B(w + is))}{\pi(w + is)}| \le \frac{B}{\pi} e^{B|s|}$. Also $\Re \cosh(\mu(w + is)) = \cosh(\mu w) \cos(\mu s) \ge \cosh(\mu w) \cos(\mu \pi / 2)$, with equality to $\cosh(\mu w)$ at $s = 0$.

(b) Put $g_k(l) := f_k(l) e^{-(\cosh(\mu l) - 1)}$ and write the sum of integrals as the $\varepsilon \downarrow 0$ limit of $J_+(\varepsilon) - J_-(\varepsilon)$, where $J_\pm(\varepsilon) := \frac{1}{2\pi i} \sum_k \int_{I_k \setminus (-\varepsilon, \varepsilon)} g_k(l) e^{\pm i B l} l^{-1}\, dl$. For $J_+(\varepsilon)$, apply Cauchy's theorem on each rectangle $I_k \times [0, h_0]$, indenting $I_0$ around $0$ by the clockwise upper semicircle $C_\varepsilon^+ = \{\varepsilon e^{i\phi} : \phi \text{ from } \pi \text{ to } 0\}$. As $\varepsilon \downarrow 0$, $-\frac{1}{2\pi i} \int_{C_\varepsilon^+} g_0(l) e^{i B l} l^{-1}\, dl \to \frac{1}{2} g_0(0) = \frac{1}{2} f_0(0)$. Since $\cos(\mu h_0) > 1/2$, on $|y| \le h_0$ we have $|e^{-(\cosh(\mu(t + iy)) - 1)}| \le e \cdot e^{-\frac{1}{2}\cosh(\mu t)} \le e \cdot e^{-\frac{1}{4} e^{\mu |t|}}$. On the top edges $t + i h_0$, $|e^{i B(t + i h_0)}| = e^{-h_0 B}$ and $|t + i h_0| \ge h_0$, giving at most $C M_0 e^{-h_0 B} \int_{\mathbb{R}} e^{8|t| - \frac{1}{4} e^{\mu |t|}}\, dt \le C' M_0 e^{-h_0 B}$. On each interior vertical seam $(k + 1/2) s_0 + i y$ ($0 \le y \le h_0$), $|l| \ge s_0 / 2$ and $|e^{i B l}| \le 1$, contributing at most $C \varepsilon_{\mathrm{s}}$ per seam. On the outer vertical edges $\pm L_0 + i y$, $|l| \ge s_0 / 2$ and $e^{8 L_0 - \frac{1}{4} e^{\mu L_0}} \le C e^{-\frac{1}{8} e^{\mu L_0}}$. Shifting $-J_-(\varepsilon)$ to $I_k \times [-h_0, 0]$ (indenting by the counterclockwise lower semicircle, giving another $+\frac{1}{2} f_0(0)$) yields the same bounds and proves (b).

(c) Perform the same single-rectangle shift on $[-l_0, l_0] \times [0, h]$ and $[-l_0, l_0] \times [-h, 0]$ with $g(l) := f(l) e^{-B(\cosh(l/2) - 1)}$. On $t \pm i h$, $\Re(\cosh((t \pm ih)/2) - 1) \ge \cos(h/2) - 1 \ge -h^2 / 8$, so $|g(t \pm ih) e^{\pm i B(t \pm ih)}| \le M_0 e^{-B(h - h^2/8)} \le M_0 e^{-B l_0 / 8} \le M_0 e^{-B l_0^2 / 16}$ (as $l_0 \le 1$), and $|t \pm ih| \ge l_0 / 4$. On $\pm l_0 + i y$ ($0 \le |y| \le h$), $\cosh(l_0/2)\cos(y/2) - 1 \ge (1 + l_0^2/8)(1 - h^2/8) - 1 \ge (\frac{1}{8} - \frac{1}{128} - \frac{1}{1024}) l_0^2 > l_0^2 / 16$, and $|l| \ge l_0$. Integrating yields (c). $\square$

We now set up the four planar transfer frames and two-step complex-angle branches (adapting [Hua26b, Sections 6.2.2–6.2.4]). For $\theta \in \mathbb{R}$, write $e(\theta) := (\cos \theta, \sin \theta) \in \mathbb{R}^2$. For each frame angle $\alpha \in (\pi/4)\mathbb{Z}$, let $v_\alpha \in \{\pm e_1, \pm e_2, \pm e_1 \pm e_2\}$ be the primitive lattice vector in direction $e(\alpha)$ (so $v_0 = e_1$, $v_{\pi/4} = e_1 + e_2$, $v_{-\pi/4} = e_1 - e_2$), let $v_\alpha^\perp := v_{\alpha + \pi/2}$ (so $v_\alpha \cdot v_\alpha^\perp = 0$ and $\|v_\alpha^\perp\|_2 = \|v_\alpha\|_2$), and put $\delta_\alpha := \|v_\alpha\|_2 / R \in \{1/R, \sqrt{2}/R\}$.

Given $0 < \varphi \le \pi/16$ and $0 < \eta < \min(\varphi, \pi/8 - \varphi)$, define the closed real angle intervals
$$
S_{-\pi/4}^+ := [-\tfrac{\pi}{4} + \varphi + \eta,\, \tfrac{\pi}{4} - \varphi - \eta], \qquad S_0^+ := [\varphi + \eta,\, \tfrac{\pi}{2} - \varphi - \eta],
$$
$$
S_0^0 := [-\varphi + \eta,\, \varphi - \eta] \subset S_{-\pi/4}^+, \qquad S_{\pi/4}^0 := [\tfrac{\pi}{4} - \varphi + \eta,\, \tfrac{\pi}{4} + \varphi - \eta] \subset S_0^+,
$$
and $S_{\pi/4}^+ := S_{-\pi/4}^+ + \pi/2$. Note that $S_{-\pi/4}^+ \cap S_0^+ = [\varphi + \eta, \pi/4 - \varphi - \eta]$ has center $\pi/8$ and width $W_Y := \pi/4 - 2\varphi - 2\eta$, $S_0^+ \cap S_{\pi/4}^+$ has center $3\pi/8$ and width $W_Y$, while $S_0^0$ (center $0$) and $S_{\pi/4}^0$ (center $\pi/4$) have width $W_H := 2\varphi - 2\eta$. Put $\lambda_Y := \pi / W_Y$ and $\lambda_H := \pi / W_H$. For any of these sectors $S$ (with frame angle $\alpha$ given by its subscript), any $z = x + i y$ with $x \in S$, and any $\varphi_j \in \{-\varphi, +\varphi\}$, the angle $\zeta_j := z + \varphi_j - \alpha$ satisfies $|\Re \zeta_j| \in [\eta, \pi/2 - \eta]$, and $\epsilon_j := \operatorname{sgn} \sin(\Re \zeta_j) \in \{-1, 1\}$ is constant on $S$. Using $\sin(x' + iy) = \sin x' \cosh y + i \cos x' \sinh y$ and $\cot(x' + iy) = \frac{\sin 2x' - i \sinh 2y}{\cosh 2y - \cos 2x'}$, we have:
$$
\Re(\epsilon_j \sin \zeta_j) = |\sin(\Re \zeta_j)| \cosh y > 0, \qquad \frac{\sin \eta}{2} e^{|y|} \le |\sin \zeta_j| \le e^{|y|}, \qquad \epsilon_j \Re \cot \zeta_j \ge \frac{\sin(2\eta)}{2} e^{-2|y|}.
$$
Let $\log$ on $\{\Re \zeta > 0\}$ denote the principal branch (so $|\Im \log \zeta| < \pi/2$ and $\log \bar\zeta = \overline{\log \zeta}$).

For a planar delayed-RP kernel $K$, parameters $r_1 > 0$, $(\varphi_1, \varphi_2) = (-\varphi, +\varphi)$ or $(+\varphi, -\varphi)$, $p \in \mathbb{Z}_{\ge 1}$, $v_{\min} := -\frac{1}{2}\log R$, $v_{\max} := 2 \log R$, and a sector $S$ with frame angle $\alpha$, define for $v = (v_1, v_2) \in [v_{\min}, v_{\max}]^2$ and $z$ with $\Re z \in S$ (whenever $\Re(u_j / \delta_\alpha) \ge 4$):
$$
u_j := \epsilon_j e^{v_j} \cot \zeta_j, \qquad d_j := \epsilon_j e^{v_j}, \qquad W_j(v_j, z) := \psi_{B, \beta_0, \mu}\!\big(v_j - \log(r_1 \epsilon_j \sin \zeta_j)\big),
$$
$$
H_S(u, d) := \sum_{n_1, n_2 \in \mathbb{Z}} c_p\!\left(\frac{d_1}{\delta_\alpha}; n_1\right) c_p\!\left(\frac{d_2}{\delta_\alpha}; n_2\right) \big\langle T_{v_\alpha}^{\overline{u_1}/\delta_\alpha - 2} b_{2 v_\alpha},\; T_{v_\alpha}^{u_2/\delta_\alpha - 2} b_{2 v_\alpha + (n_1 + n_2) v_\alpha^\perp} \big\rangle_{\mathcal{H}_{v_\alpha}(K)},
$$
$$
A_S(z) := \int_{[v_{\min}, v_{\max}]^2} H_S(u, d)\, W_1(v_1, z)\, W_2(v_2, z)\, dv_1\, dv_2.
$$

**Lemma 5.3 (Two-step continuation and two-mirror positivity).** *Fix $\gamma \in [5, 9)$ ($\epsilon := 9 - \gamma \in (0, 4]$), $0 < c_r \le C_r < \infty$, $0 < \varphi \le \pi/16$, $0 < \eta < \min(\varphi, \pi/8 - \varphi)$, $\mu \in (0, 1)$, $0 < \alpha_l < 1/2$, $0 < \beta_p < \mu \alpha_l$, and $\kappa > 0$ such that $\frac{1}{2} + 2\kappa < 1$ and $\max(\lambda_Y \kappa, \lambda_H \frac{\epsilon}{8} \kappa) < \beta_p$. Set $p := \lfloor R^{\beta_p} \rfloor$, $Y := \kappa \log R$, and $H := \frac{\epsilon}{8} Y$. Let $K : \mathbb{Z}^2 \to \mathbb{R}$ be a planar delayed-RP kernel with $|K(x)| \le E_0 \max(1, (R / \|x\|_\infty)^{\gamma - 1})$ for all $\|x\|_\infty \ge 4$ ($E_0 > 0$). Let $r_1 \in [c_r, C_r]$, $(\varphi_1, \varphi_2) \in \{(-\varphi, +\varphi), (+\varphi, -\varphi)\}$, $1 \le B \le \log R$, and $1 \le \beta_0 \le B$, and put $E := E_0 e^{2\beta_0 + \pi B} (\log(2R))^4$. Then there exist $C, R_0 < \infty$ (depending only on the fixed parameters, not on $K, E_0, r_1, B, \beta_0, R$) such that for all integers $R \ge R_0$:*
1. *For every $h \in [0, H]$, $A_{S_0^0}(i h)$ is real and satisfies $0 \le A_{S_0^0}(i h) \le C E$.*
2. *Defining $A(\theta) := A_{S_{-\pi/4}^+}(\theta)$ for $\theta \in [-\pi/8, \pi/8]$ and $A(\theta) := A_{S_0^+}(\theta)$ for $\theta \in (\pi/8, 3\pi/8]$, one has $|A(\theta) - A(\theta')| \le C E\, e^{-4 H}$ for all $\theta, \theta' \in [-\pi/8, 3\pi/8]$.*
3. *For every sector $S$, real $\theta \in S$, and $l = (l_1, l_2) \in [-\alpha_l \log R, \alpha_l \log R]^2$, setting $u_j = r_1 e^{l_j} \cos(\theta + \varphi_j - \alpha)$ and $d_j = r_1 e^{l_j} \sin(\theta + \varphi_j - \alpha)$, if $P : \mathbb{C}^2 \to \mathbb{C}$ is any polynomial of total degree at most $2p$ obeying $|P(y/R) - K(y)| \le \varepsilon_P$ for all $y \in \mathbb{Z}^2$ within Euclidean distance $8(p + 1)$ of $R x(l) := R r_1 (e^{l_1} e(\theta + \varphi_1) + e^{l_2} e(\theta + \varphi_2))$, then*

$$
|H_S(u, d) - P(x(l))| \le C (\log(2R))^4 \big(\varepsilon_P + E_0 R^{\gamma - 1} 2^{-2p}\big).
$$

*Proof.* *Step 1: Holomorphy, symmetry, and growth.* For $z = x + iy$ with $x \in S$, $|y| \le Y + 1$, and $v_j \ge v_{\min}$, we have $\Re(u_j / \delta_\alpha) \ge \frac{\sin(2\eta)}{2\sqrt{2}} R e^{v_j - 2(Y + 1)} \ge c R^{1/2 - 2\kappa} \ge 8$ for $R \ge R_0$. For each fixed $v$, the integrand is holomorphic on the interior of $S \times [-(Y+1), Y+1]$ and continuous on its closure (note $T_{v_\alpha}^{\overline{u_1}/\delta_\alpha - 2}$ in the first slot equals $T_{v_\alpha}^{u_1/\delta_\alpha - 2}$ in the second slot); in $v$, it is bounded and piecewise continuous (discontinuous only on finitely many lines $e^{v_j} / \delta_\alpha \in \mathbb{Z} + \frac{1}{2}$). By Fubini's and Morera's theorems, $A_S$ is holomorphic on the interior and continuous on $S \times [-(Y+1), Y+1]$. By the conjugation $J$ of Lemma 2.3(c), $A_S(\bar z) = \overline{A_S(z)}$. By $D_4$-invariance (rotation by $\pi/2$ maps $(v_{-\pi/4}, v_{-\pi/4}^\perp)$ to $(v_{\pi/4}, v_{\pi/4}^\perp)$), $A_{S_{\pi/4}^+}(z + \pi/2) = A_{S_{-\pi/4}^+}(z)$.

Set $a_j := \lfloor \Re(u_j / \delta_\alpha) \rfloor - 1 \ge 2$, so $\Re(u_j / \delta_\alpha - a_j) \ge 1 > 0$. By Lemma 2.3(c), $\|T_{v_\alpha}^{u_j / \delta_\alpha - 2} b_{2 v_\alpha + y}\|^2 \le \|b_{a_j v_\alpha + y}\|^2 = K(2 a_j v_\alpha) \le E_0 \max(1, (R / (2 a_j))^{\gamma - 1})$. Writing $v_j = w_j + \log(r_1 |\sin \zeta_j|)$, we have $\Re u_j \ge c e^{w_j - |y|}$, so $2 a_j \ge c' R e^{w_j - |y|}$ and hence $|H_S(u, d)| \le C E_0 (\log(2R))^2 e^{(\gamma - 1)|y|} e^{\frac{\gamma - 1}{2}(|w_1| + |w_2|)}$ by Lemma 4.1(c). Combining with Lemma 5.2(a) (using $\beta_0 \ge 1$, $\cos(\mu \pi / 2) > 0$, and $B \le \log R$) and integrating over $w_1, w_2 \in \mathbb{R}$ gives
$$
|A_S(x + i y)| \le C_1 E\, e^{(\gamma - 1)|y|} = C_1 E\, e^{(8 - \epsilon)|y|} \qquad (x \in S,\; |y| \le Y + 1).
$$

*Step 2: Proof of (3) and real overlaps.* For real $\theta \in S$ and $|l_j| \le \alpha_l \log R$, we have $u_j / \delta_\alpha \ge c R^{1 - \alpha_l}$. Since $\beta_p < \alpha_l < 1/2 < 1 - \alpha_l$, for $R \ge R_0$ we have $p + 1 \le \frac{1}{4} (u_j / \delta_\alpha)$ and $\frac{1}{2}(u_j / \delta_\alpha) \ge 4$. On the bidisk $|w_j - u_j / \delta_\alpha| \le \frac{1}{2}(u_j / \delta_\alpha)$, the function $h(w_1, w_2) := H_S(\delta_\alpha w_1, \delta_\alpha w_2, d)$ is holomorphic and bounded by $C (\log(2R))^2 E_0 R^{\gamma - 1}$ (as $|K(4 v_\alpha)| \le E_0 R^{\gamma - 1}$). In each variable, its Taylor polynomial of degree $2p$ at $u_j / \delta_\alpha$ has error at most $2^{-2p}$ times the disk bound on $|w_j - u_j / \delta_\alpha| \le \frac{1}{4}(u_j / \delta_\alpha)$ (by Cauchy's estimate) and is reproduced by $c_p(u_j / \delta_\alpha; \cdot)$. Telescoping the two rules and noting that at integers $k_1, k_2 \ge 3$, $\langle b_{2 v_\alpha}, T_{v_\alpha}^{k_1 + k_2 - 4} b_{2 v_\alpha + (n_1 + n_2) v_\alpha^\perp} \rangle = K((k_1 + k_2) v_\alpha + (n_1 + n_2) v_\alpha^\perp)$ (since $2 v_\alpha - \vartheta_{v_\alpha, 0}(2 v_\alpha + (n_1 + n_2) v_\alpha^\perp) = 4 v_\alpha - (n_1 + n_2) v_\alpha^\perp$, and $K(a v_\alpha - b v_\alpha^\perp) = K(a v_\alpha + b v_\alpha^\perp)$ by the $D_4$-reflection fixing $v_\alpha$ and negating $v_\alpha^\perp$), we get
$$
\left|H_S(u, d) - \sum_{k_1, k_2, n_1, n_2} \left(\prod_{j=1}^2 c_p\!\left(\frac{u_j}{\delta_\alpha}; k_j\right) c_p\!\left(\frac{d_j}{\delta_\alpha}; n_j\right)\right) K\big((k_1 + k_2) v_\alpha + (n_1 + n_2) v_\alpha^\perp\big)\right| \le C (\log(2R))^4 E_0 R^{\gamma - 1} 2^{-2p}.
$$
Every node $y = (k_1 + k_2) v_\alpha + (n_1 + n_2) v_\alpha^\perp$ lies within $4(p + 1)\sqrt{2} < 8(p + 1)$ of $R x(l)$. Replacing $K(y)$ by $P(y/R)$ costs at most $(3 + 2\log p)^4 \varepsilon_P$, and since $P(y/R)$ is a polynomial of degree at most $2p$ in each of $k_1, k_2, n_1, n_2$, the four consecutive-node rules evaluate it identically to $P(x(l))$. This proves (3).

Now let $\theta \in S \cap S'$ for any two overlapping sectors. Change variables $v_j = l_j + \log(r_1 |\sin(\theta + \varphi_j - \alpha)|)$ in $A_S(\theta)$ (and similarly in $A_{S'}(\theta)$). For $R \ge R_0$, the box $[-\alpha_l \log R, \alpha_l \log R]^2$ maps inside $[v_{\min}, v_{\max}]^2$ for both sectors (as $\alpha_l < 1/2$). Outside this box, $|H_S| \le C (\log(2R))^2 E_0 R^{\gamma - 1}$ and Lemma 5.2(a) gives tail at most $C E_0 R^\gamma e^{-\frac{1}{4} R^{\mu \alpha_l}} \le C E_0 e^{-c_0 p}$ (since $\beta_p < \mu \alpha_l$). Inside the box, pick $Q \in D_4$ sending $e(\theta)$ into angle $[0, \pi/4]$, and set $\mathcal{B} = (Q^{-1} e_1, Q^{-1}(e_1 + e_2))$. Since $\varphi \le \pi/16$, both $Q e(\theta + \varphi_j)$ have angles in $[-\pi/16, 5\pi/16]$, so $b_r \cdot e(\theta + \varphi_j) \ge \cos(5\pi/16) > 1/2$ for $r, j \in \{1, 2\}$. Thus $b_r \cdot x(l) \ge c_r R^{-\alpha_l} =: a$. Applying Lemma 4.2(a) ($k = 2$) to $F(y_1, y_2) := K(y_2 - y_1)$ around $(0, x(l))$ with $A = E_0 R^{\gamma - 1}$ (valid since $R a = c_r R^{1 - \alpha_l} \to \infty$, and $8(p + 1)/R < s_b / 2$ for large $R$) gives $P_{R, p}(0, \cdot)$ of total degree at most $p \le 2p$ with $\varepsilon_P \le K_2 E_0 R^{\gamma - 1} 2^{-p}$. Applying (3) to both $S$ and $S'$ and integrating against $|\psi_{B, \beta_0, \mu}(l_1) \psi_{B, \beta_0, \mu}(l_2)|$ (whose $L^1$ norm is $O(B^2)$) gives $|A_S(\theta) - A_{S'}(\theta)| \le E_0 e^{-c_1 R^{\beta_p}}$ for all $\theta \in S \cap S'$ and $R \ge R_0$.

*Step 3: Two-mirror positivity.* Let $\alpha \in \{0, \pi/4\}$, $S = S_\alpha^0$, and $z = \alpha + i h$ ($h \in [0, H]$). Since $\varphi_2 = -\varphi_1$, we have $\zeta_2 = i h - \varphi_1 = -\overline{\zeta_1}$, $\epsilon_2 = -\epsilon_1$, $\epsilon_2 \sin \zeta_2 = \overline{\epsilon_1 \sin \zeta_1}$, and $\epsilon_2 \cot \zeta_2 = \overline{\epsilon_1 \cot \zeta_1}$. Hence, writing $u(t) := \epsilon_2 e^t \cot \zeta_2$, $d(t) := \epsilon_2 e^t$, and $W(t) := W_2(t, z)$, we have $u_1(t) = \overline{u(t)}$, $d_1(t) = -d(t)$, and $W_1(t, z) = \overline{W(t)}$. Applying the transverse-shift unitary $U_{-n_1 v_\alpha^\perp}$ and substituting $m_1 = -n_1$ (using $c_p(-d/\delta_\alpha; -m_1) = c_p(d/\delta_\alpha; m_1)$ from Lemma 4.1(c)), we obtain
$$
A_{S_\alpha^0}(\alpha + i h) = \int_{[v_{\min}, v_{\max}]^2} \langle \xi(v_1), \xi(v_2) \rangle_{\mathcal{H}_{v_\alpha}(K)}\, dv_1\, dv_2,
$$
where $\xi(t) := W(t) \sum_{m \in \mathbb{Z}} c_p(d(t)/\delta_\alpha; m)\, T_{v_\alpha}^{u(t)/\delta_\alpha - 2} b_{2 v_\alpha + m v_\alpha^\perp}$. Because $t \mapsto \xi(t)$ is bounded and continuous outside finitely many points in $[v_{\min}, v_{\max}]$, approximating by Riemann sums yields $A_{S_\alpha^0}(\alpha + i h) = \lim \big\|\sum_r \Delta t_r\, \xi(t_r)\big\|^2 \ge 0$ (in particular real).

*Step 4: Seam propagation and elimination of $m = \pm 4$.* Put $\eta_0 := \beta_p - \max(\lambda_Y \kappa, \lambda_H \frac{\epsilon}{8} \kappa) > 0$ and $M := 2 C_1 E e^{8(Y + 1)}$ (so $\log(M / E_0) = O(\log R)$). By Lemma 4.1(a) (with $h_1 = 1$), for $R \ge R_0$:
- on $|\Re z - \pi/8| \le W_Y / 4$ and $|\Im z| \le Y$, $|A_{S_{-\pi/4}^+}(z) - A_{S_0^+}(z)| \le E_0 e^{-c_2 R^{\eta_0}}$ (and the same for $A_{S_0^+} - A_{S_{\pi/4}^+}$ on $|\Re z - 3\pi/8| \le W_Y / 4$);
- for $0 \le h \le H$, $|A_{S_0^0}(i h) - A_{S_{-\pi/4}^+}(i h)| \le E_0 e^{-c_2 R^{\eta_0}}$ and $|A_{S_{\pi/4}^0}(\pi/4 + i h) - A_{S_0^+}(\pi/4 + i h)| \le E_0 e^{-c_2 R^{\eta_0}}$.

For $\sigma_s \in \{0, W_Y / 4\}$, let $J_1 := [-\pi/8 + \sigma_s, \pi/8 + \sigma_s]$ and $J_2 := [\pi/8 + \sigma_s, 3\pi/8 + \sigma_s]$, and write $\widetilde A(w)$ for $A_{S_{-\pi/4}^+}(w)$ on $J_1 \times [-Y, Y]$ and $A_{S_0^+}(w)$ on $J_2 \times [-Y, Y]$. The kernel $\frac{1}{2\pi i} \cdot 2 \cot(2(w - z))$ is $\pi/2$-periodic with simple poles of residue $1$ (before $(2\pi i)^{-1}$) at $z + \frac{\pi}{2}\mathbb{Z}$, and satisfies $|\cot(2(w - z))| \le (\sin(2\delta_0))^{-1}$ whenever $\operatorname{dist}(\Re(w - z), \frac{\pi}{2}\mathbb{Z}) \ge \delta_0 \in (0, \pi/4]$ (since $(\cos^2 u + \sinh^2 v)/(\sin^2 u + \sinh^2 v) \le 1/\sin^2 u$). For any $z \in (J_1 \cup J_2) \times [-H, H]$ at horizontal distance at least $W_Y / 8$ from the endpoints of $J_1$ and $J_2$, integrating $\widetilde A(w) \frac{2\cot(2(w - z))}{2\pi i}\, dw$ counterclockwise around $J_1 \times [-Y, Y]$ and $J_2 \times [-Y, Y]$ and summing gives $\widetilde A(z)$. By quarter-turn symmetry $A_{S_{-\pi/4}^+}(-\pi/8 + \sigma_s + iy) = A_{S_{\pi/4}^+}(3\pi/8 + \sigma_s + iy)$, the vertical sides cancel up to $O((1 + Y) E_0 e^{-c_2 R^{\eta_0}})$. Expanding $2\cot(2\zeta) = -2i - 4i \sum_{k=1}^\infty e^{4 i k \zeta}$ on the top edge ($\Im \zeta > 0$, oriented right to left) and $2\cot(2\zeta) = 2i + 4i \sum_{k=1}^\infty e^{-4 i k \zeta}$ on the bottom edge ($\Im \zeta < 0$, oriented left to right) yields
$$
\widetilde A(z) = c_0(\sigma_s) + \sum_{k=1}^\infty \big(c_{4k}(\sigma_s) e^{4 i k z} + c_{-4k}(\sigma_s) e^{-4 i k z}\big) + O\big((1 + Y) E_0 e^{-c_2 R^{\eta_0}}\big),
$$
where $c_0(\sigma_s) := \frac{1}{\pi} \int_{J_1 \cup J_2} (\widetilde A(x + iY) + \widetilde A(x - iY))\, dx$, $c_{4k}(\sigma_s) := \frac{2}{\pi} \int_{J_1 \cup J_2} \widetilde A(x - iY) e^{-4 i k (x - iY)}\, dx$, and $c_{-4k}(\sigma_s) := \frac{2}{\pi} \int_{J_1 \cup J_2} \widetilde A(x + iY) e^{4 i k (x + iY)}\, dx$. By $\widetilde A(\bar w) = \overline{\widetilde A(w)}$, $c_0(\sigma_s) \in \mathbb{R}$ and $c_{-4k}(\sigma_s) = \overline{c_{4k}(\sigma_s)}$. By Step 1, $|c_{\pm 4k}(\sigma_s)| \le C_1 E e^{(8 - \epsilon - 4k) Y}$. Shifting the $c_0$ contour back to the real axis gives $|c_0(\sigma_s)| \le C_1 E + O((1 + Y) E_0 e^{-c_2 R^{\eta_0}}) \le 2 C_1 E$. Also, $|c_m(W_Y / 4) - c_m(0)| \le C E_0 e^{-c_2 R^{\eta_0}}$ for $m \in \{0, \pm 4\}$ (by the overlap bound at $y = \pm Y$ and $|e^{\pm 4 i (x \pm i Y)}| = e^{-4Y} \le 1$).

Write $c_m := c_m(0)$. Since $H = \frac{\epsilon}{8} Y \le Y / 2$, for every $k \ge 2$ and $|\Im z| \le H$, we have $(8 - \epsilon - 4k) Y + 4k H = -4(k - 2)(Y - H) \le -2(k - 2) Y$, so $\sum_{k=2}^\infty (|c_{4k}| + |c_{-4k}|) e^{4k H} \le 4 C_1 E$ (for $Y \ge 1$). Note that $c_4 e^{-4H} + \overline{c_4} e^{4H} = 2 (\Re c_4) \cosh(4H) - 2 i (\Im c_4) \sinh(4H)$, and $e^{\pm 4 i (\pi/4)} = -1$. Evaluating at $z = i H$ and $z = \pi/4 + i H$ (with $\sigma_s = 0$, horizontal distance $\pi/8 > W_Y / 8$ from the seams) and applying Step 3 plus the seam bounds (for $R \ge R_0$ so $H \ge 1$ and $(1 + Y) e^{-c_2 R^{\eta_0}} \le e^{-2Y}$):
- $\Im A_{S_0^0}(i H) = 0$ gives $2 |\Im c_4| \sinh(4H) \le C_2 E$, so $|\Im c_4| \le C_3 E e^{-4H}$;
- $A_{S_0^0}(i H) \ge 0$ and $A_{S_{\pi/4}^0}(\pi/4 + i H) \ge 0$ give $c_0 \pm 2 (\Re c_4) \cosh(4H) \ge -C_2 E$, so $2 |\Re c_4| \cosh(4H) \le |c_0| + C_2 E \le C_3 E$, hence $|\Re c_4| \le C_3 E e^{-4H}$.

Thus $|c_4| = |c_{-4}| \le 2 C_3 E e^{-4H}$. For any $h \in [0, H]$, evaluating the $\sigma_s = 0$ expansion at $z = i h$ gives $A_{S_0^0}(i h) \le |c_0| + 2 |c_4| e^{4h} + 4 C_1 E + E \le C E$, proving (1). For any real $\theta \in [-\pi/8, 3\pi/8]$, choose $\sigma_s = 0$ if $\operatorname{dist}(\theta, \{-\pi/8, \pi/8, 3\pi/8\}) \ge W_Y / 8$, and $\sigma_s = W_Y / 4$ otherwise (if $\theta \in [-\pi/8, -\pi/8 + W_Y/8)$, replace $\theta$ by $\theta + \pi/2 \in J_2$ using $A_{S_{-\pi/4}^+}(\theta) = A_{S_{\pi/4}^+}(\theta + \pi/2)$ and the real-overlap bound with $A_{S_0^+}$; if $\theta \in (\pi/8, \pi/8 + W_Y/8)$, replace $A(\theta) = A_{S_0^+}(\theta)$ by $\widetilde A(\theta) = A_{S_{-\pi/4}^+}(\theta)$ using the real-overlap bound). Since $\sum_{k=2}^\infty (|c_{4k}(\sigma_s)| + |c_{-4k}(\sigma_s)|) \le 4 C_1 E e^{-\epsilon Y} \le 4 C_1 E e^{-4H}$ (as $4H = \frac{\epsilon}{2} Y < \epsilon Y$), we obtain $|A(\theta) - c_0| \le C E e^{-4H}$, proving (2). $\square$

### 5.3. Two-dimensional $K_0$-multiplier Fourier bound for $0 < a < 2$

We next combine the two-dimensional massive Green function $K_0$ (in the spirit of [Dam26, proof.md Section 1]) with the delayed divided-difference and complex-angle Fourier method of Yu [Yu26, Sections 3, 5–7] and Qiu [Qiu26a, Section 4, Theorem 4.3].

First record the elementary subordination identity: for all $\omega > 0$ and $s > 0$,
$$
\frac{1}{\sqrt{\pi}} \int_0^\infty \tau^{-1/2} e^{-\tau \omega^2 - s^2 / (4\tau)}\, d\tau = \frac{e^{-s \omega}}{\omega}.
$$
Indeed, substituting $v = \omega \sqrt{\tau}$ yields $\frac{2 e^{-s\omega}}{\omega \sqrt{\pi}} \int_0^\infty e^{-(v - b/v)^2}\, dv$ with $b := s\omega / 2 > 0$; averaging with the change of variables $v \mapsto b/v$ gives $\frac{e^{-s\omega}}{\omega \sqrt{\pi}} \int_0^\infty e^{-(v - b/v)^2} (1 + b/v^2)\, dv = \frac{e^{-s\omega}}{\omega \sqrt{\pi}} \int_{-\infty}^\infty e^{-u^2}\, du = \frac{e^{-s\omega}}{\omega}$.

**Lemma 5.4 (Planar $K_0$-multiplier anisotropy bound).** *Fix $a \in (0, 2)$, $0 < \delta_0 < \frac{2 - a}{12}$, and $0 < c_2 \le C_2 < \infty$. There exist $C = C(a, \delta_0, c_2, C_2) < \infty$ and $R_0 = R_0(a, \delta_0, c_2, C_2) \ge 4$ such that for every integer $R \ge R_0$, every planar delayed-RP kernel $K : \mathbb{Z}^2 \to \mathbb{R}$ satisfying $|K(x)| \le E_0 \max(1, (R / \|x\|_\infty)^{2 + a})$ for $\|x\|_\infty \ge 4$ and $|K(x)| \le E_0 R^{2 + a}$ for $\|x\|_\infty \le 3$ ($E_0 > 0$), and all $x, y \in \mathbb{Z}^2$ with $c_2 R \le \|x\|_2, \|y\|_2 \le C_2 R$ and $\big|\|x\|_2 - \|y\|_2\big| \le 2$,*
$$
|K(x) - K(y)| \le C\, R^{-\delta_0}\, E_0.
$$

*Proof.* *Step 1: The $K_0$ multiplier and moment bound.* For $r > 0$, define $K_0(r) := \frac{1}{2} \int_0^\infty t^{-1} e^{-t - r^2 / (4t)}\, dt > 0$. For $0 < r \le 1$, splitting at $t = r^2 / 4$ and $t = 1$ gives $K_0(r) \le 1 + \log(2/r)$. For $r \ge 1$, since $t/2 + r^2/(8t) \ge r/2$ and $t/2 + r^2/(8t) \ge t/2 + 1/(8t)$, substituting $s = t/2$ gives $K_0(r) \le e^{-r/2} K_0(1/2)$. On $[c_2, C_2]$, $K_0$ is smooth, bounded below by a positive constant, and has bounded derivative. Moreover, for any $m_0, s > 0$ and $u \in \mathbb{R}$, inserting the subordination identity with $\omega = \sqrt{k^2 + m_0^2}$, applying Fubini's theorem, and evaluating $\int_{\mathbb{R}} e^{i k u - \tau k^2}\, dk = \sqrt{\pi / \tau}\, e^{-u^2 / (4\tau)}$ gives (with $t = \tau m_0^2$)
$$
K_0\!\big(m_0 \sqrt{s^2 + u^2}\big) = \frac{1}{2} \int_{\mathbb{R}} e^{i k u}\, \frac{e^{-s \sqrt{k^2 + m_0^2}}}{\sqrt{k^2 + m_0^2}}\, dk.
$$
Hence, for any line $\{z \in \mathbb{R}^2 : z \cdot n = c\}$ ($\|n\|_2 = 1$) and points $x, y$ with $x \cdot n, y \cdot n > c$, the matrix $K_0(\|x - \vartheta y\|_2 / R)$ is positive semidefinite (writing $s = (x \cdot n - c) + (y \cdot n - c) > 0$ and $u = x_\perp - y_\perp$). Recall Schur's product theorem: if $A, B$ are $N \times N$ Hermitian positive semidefinite matrices, writing $A_{ij} = \sum_r \lambda_r u_{ri} \overline{u_{rj}}$ ($\lambda_r \ge 0$) gives $\sum_{i, j} \overline{c_i} c_j A_{ij} B_{ij} = \sum_r \lambda_r \sum_{i, j} \overline{(c_i \overline{u_{ri}})} (c_j \overline{u_{rj}}) B_{ij} \ge 0$. Thus $K_R(x) := K_0(\|x\|_2 / R) K(x)$ ($x \ne 0$), $K_R(0) := 0$, is a planar delayed-RP kernel.

Set $M_a := \sum_{x \in \mathbb{Z}^2} (1 + \|x\|_2^a) |K_R(x)|$. Summing over $m = \|x\|_\infty$: the $48$ sites with $1 \le m \le 3$ contribute $O(E_0 R^{2 + a} \log(2R))$; the shells $4 \le m \le R$ ($8m$ sites each) contribute $O(E_0 R^{2 + a} \sum_{m=4}^R m^{-1} (1 + \log(R/m))) = O(E_0 R^{2 + a} (\log(2R))^2)$; and the shells $m > R$ contribute $O(E_0 \sum_{m > R} m^{1 + a} e^{-m/(2R)}) = O(E_0 R^{2 + a})$. Thus $M_a \le C E_0 R^{2 + a} (\log(2R))^2$. If $M_a = 0$, $K_R \equiv 0$ and there is nothing to prove; assume $M_a > 0$.

*Step 2: Subtracted structure factor and divided differences.* Put $S(p) := \sum_{x \in \mathbb{Z}^2} K_R(x) e^{i p \cdot x}$ and $T(p) := S(p) - S(0) = \sum_{x \in \mathbb{Z}^2} K_R(x) (\cos(p \cdot x) - 1)$. Since $K_R$ decays exponentially, $T$ is real, $C^\infty$, $2\pi$-periodic, and $D_4$-invariant. Because $0 \le 1 - \cos t \le \min(2, t^2/2) \le 2 \min(1, |t|^a)$ for all $t \in \mathbb{R}$ and $a \in (0, 2)$, we have $|T(p)| \le 2 M_a \min(1, \|p\|_2^a)$ for all $p \in \mathbb{R}^2$.

For any planar mirror vector $v \in \{\pm e_1, \pm e_2, \pm e_1 \pm e_2\}$, $n := v / \|v\|_2$, and real $k \in \mathbb{R}^2$ with $k \cdot v = 0$, put $A_l(k) := \sum_{x \cdot v = l} K_R(x) e^{i k \cdot x}$ (real and even in $l$). By the exact same growing-segment Hankel argument as in Lemma 3.1 (now on layers $2 + i$, $i \ge 0$, using delayed RP of $K_R$), there is a finite positive Borel measure $\mu_k$ on $[-1, 1]$ (on $[0, 1]$ for axial $v$) such that $A_{4 + j}(k) = \int \lambda^j\, d\mu_k(\lambda)$ for all $j \ge 0$. Since $|x \cdot v| \le \sqrt{2}\|x\|_2$ and $\frac{1}{2} - \frac{\sqrt{2}}{4} > \frac{1}{8}$, we have $|A_l(k)| \le C_R e^{-|l|/(4R)}$, so $\operatorname{supp} \mu_k \subset [-\rho_R, \rho_R]$ with $\rho_R := e^{-1/(4R)} < 1$. Writing $c = \cos(s / \|v\|_2)$ and $T_j(\cos t) = \cos(j t)$, since $2 \sum_{j=0}^\infty \lambda^j \cos((4 + j) t) = 2 \Re \frac{e^{4it}(1 - \lambda e^{-it})}{1 - 2\lambda c + \lambda^2}$, we obtain (as in [Yu26, (7)])
$$
T(k + s n) = P_k(c) + \int_{-\rho_R}^{\rho_R} \frac{2[T_4(c) - \lambda T_3(c)]}{1 - 2\lambda c + \lambda^2}\, d\mu_k(\lambda),
$$
where $P_k$ is a polynomial of degree at most $3$ (absorbing $-S(0)$ and $|l| \le 3$). This continues $s \mapsto T(k + s n)$ holomorphically wherever $1 - 2\lambda c + \lambda^2 \ne 0$ for all $\lambda \in \operatorname{supp} \mu_k$. (Moreover, for fixed $R$ it is continuous in real $k$ since the integrand is uniformly approximated on $[-\rho_R, \rho_R]$ by polynomials in $\lambda$ and each $A_l(k)$ is continuous, with $\mu_k([-\rho_R, \rho_R]) = A_4(k) \le \|K_R\|_{\ell^1}$.) For $\lambda \ne 0$, at $c_* := \frac{1}{2}(\lambda + \lambda^{-1})$ we have $2[T_4(c_*) - \lambda T_3(c_*)] = (\lambda^4 + \lambda^{-4}) - \lambda(\lambda^3 + \lambda^{-3}) = \lambda^{-4}(1 - \lambda^2)$, and the $4$-th divided difference of $(1 - 2\lambda c + \lambda^2)^{-1}$ is $(2\lambda)^4 / \prod_{j=0}^4 (1 - 2\lambda c_j + \lambda^2)$; for $\lambda = 0$, $2 T_4(c)$ has leading term $16 c^4$. Hence, for any distinct $c_0, \dots, c_4$ avoiding the poles, writing $F_k(c) := T(k + s n)$,
$$
F_k[c_0, c_1, c_2, c_3, c_4] = \int_{-\rho_R}^{\rho_R} \frac{16 (1 - \lambda^2)}{\prod_{j=0}^4 (1 - 2\lambda c_j + \lambda^2)}\, d\mu_k(\lambda).
$$
For distinct real $c_0, \dots, c_4 \in [-1, 1]$ this is nonnegative. By Newton's interpolation formula $F_k(c') = L_3(c') + \big(\prod_{j=0}^3 (c' - c_j)\big) F_k[c_0, c_1, c_2, c_3, c']$ (with $L_3$ interpolating $c_0, \dots, c_3$, and continuity if $c'$ hits a node), if $|c_i - c_j| \ge c_* D$ ($i \ne j$), $|c' - c_j| \le C_* D$, and $M := \sup_{\lambda \in \operatorname{supp} \mu_k} \big|\frac{1 - 2\lambda c_4 + \lambda^2}{1 - 2\lambda c' + \lambda^2}\big|$, then $|F_k(c')| \le C(c_*, C_*)(1 + M) \max_{0 \le j \le 4} |F_k(c_j)|$.

For $s \in \mathbb{C}$ with $0 < |s| \le 1/4$ and $\Re s \ne 0$, pick $s_j := (1 + j/4)|s|$ ($0 \le j \le 4$), $c_j := \cos(s_j / \|v\|_2)$, $c' := \cos(s / \|v\|_2)$, and $D := |s|^2$. For $\lambda \in [-1, 1/2]$, $|1 - 2\lambda c' + \lambda^2| \ge 1/8$ (since $|c' - 1| \le 1/16$ and $1 - 2\lambda + \lambda^2 \ge 1/4$). For $\lambda \in [1/2, 1]$, write $1 - 2\lambda c' + \lambda^2 = (1 - \lambda)^2 + 4\lambda z^2$ with $z := \sin(s / (2\|v\|_2))$. For any $a_0, b_0 \ge 0$ and $z = u + i w \ne 0$, $|a_0 + b_0 z^2|^2 |z|^2 - (a_0 + b_0 |z|^2)^2 u^2 = w^2 (a_0 - b_0 |z|^2)^2 \ge 0$, so $|a_0 + b_0 z^2| \ge (a_0 + b_0 |z|^2) |\Re z| / |z|$. Since $|s / (2\|v\|_2)| \le 1/8$, we have $\frac{1}{2}|s|/(2\|v\|_2) \le |z| \le |s|/\|v\|_2$ and $|\Re z| \ge \frac{1}{2}|\Re s|/(2\|v\|_2)$, giving $M \le C |s| / |\Re s|$. Hence, for an absolute constant $C$,
$$
|T(k + s n)| \le C M_a\, \frac{|s|}{|\Re s|}\, (\|k\|_2 + |s|)^a \qquad (0 < |s| \le 1/4,\; \Re s \ne 0,\; k \perp v).
$$

Two derivative bounds follow by Cauchy's estimate: (i) for any real $p$ with $0 < \|p\|_2 \le 1/8$ and any allowed $n$ with $|p \cdot n| \ge c \|p\|_2$, $|\partial_n^j T(p)| \le C_{c, j} M_a \|p\|_2^{a - j}$ for all $j \ge 0$ (in particular, $\|\nabla T(p)\|_2 \le C M_a \|p\|_2^{a - 1}$ using two spanning normals); (ii) on $[-\pi, \pi]^2 \setminus B(0, 1/10)$, pick the spanning pair $\{e_1, e_2\}$ when $|p_1|, |p_2| \ge 1/32$, $\{e_1, e_1 + e_2\}$ when $|p_2| < 3/64$ (so $|p_1| > 1/12$ and $|p_1 + p_2|/2 \in [1/64, \pi - 1/64]$), and $\{e_2, e_1 + e_2\}$ when $|p_1| < 3/64$. Using the fixed nodes $c_j = \cos(\pi/4 + j/10)$ ($0 \le j \le 4$), $|T| \le 2 M_a$, and the fact that $\Re(1 - 2\lambda \cos(\theta + z) + \lambda^2)$ is uniformly bounded below on a fixed small disk $|z| \le \delta_c$ (for $\lambda \in [0, 1]$ when $\operatorname{dist}(\theta, 2\pi\mathbb{Z}) \ge 1/64$, and for $\lambda \in [-1, 1]$ when $\operatorname{dist}(\theta, \pi\mathbb{Z}) \ge 1/128$), we get $|\partial_n^j T(p)| \le C_j M_a$ along both normals on each open patch of a finite periodic cover of $\mathbb{T}^2 \setminus B(0, 1/10)$ (enlarging the first patch to $|p_1|, |p_2| > 1/64$ and the other two slightly past $\|p\|_2 = 1/10$).

*Step 3: Complex-angle estimate and radial inversion.* Since $\delta_0 < (2 - a)/12$, pick $\eta \in (0, 1/4)$, $\varepsilon \in (0, \pi/16)$ with $\kappa \eta < 1$ where $\kappa := \pi / (\pi/4 - 2\varepsilon)$, and $\rho \in (0, \pi/2)$ such that $d_{\mathrm{bal}} := \frac{(2 - a) \eta \rho}{\pi + \rho} > \delta_0$. Put $d_0 := \frac{1}{2}(d_{\mathrm{bal}} + \delta_0)$ and $b_0 := \frac{1}{8} \sin \varepsilon$. Fix $\psi \in C^\infty([0, \infty))$ with $0 \le \psi \le 1$, $\psi = 1$ on $[0, b_0/2]$, and $\psi = 0$ on $[b_0, \infty)$. For $0 < r \le b_0 / 4$, set
$$
H_\theta(t) := e^{2t - e^t} \psi(r e^t)^2\, \frac{T(r e^t e(\theta))}{M_a r^a}, \qquad \Psi_\tau(\theta) := \int_{\mathbb{R}} e^{-i \tau t} H_\theta(t)\, dt \qquad (\tau, \theta \in \mathbb{R}).
$$
Then $\Psi_\tau$ is $\pi/2$-periodic, and $|\Psi_\tau(\theta)| + |\partial_\theta \Psi_\tau(\theta)| \le C$ uniformly in $\tau, r, \theta$ (since $|T(r e^t e(\theta))| + r e^t \|\nabla T(r e^t e(\theta))\|_2 \le C M_a r^a e^{a t}$).

For $\alpha \in (\pi/4)\mathbb{Z}$, put $n = e(\alpha)$, $e_\perp = e(\alpha + \pi/2)$, $u = \theta - \alpha$, and $s = \sin u$. On the strip $\varepsilon \le \Re u \le \pi/2 - \varepsilon$, define
$$
\mathcal{A}_\alpha(\theta) := \int_0^{b_0} \left(\frac{b}{r s}\right)^{2 - i\tau} \exp\!\left(-\frac{b}{r s}\right) \frac{T(b \cot u\, n + b e_\perp)}{M_a r^a}\, \frac{db}{b}.
$$
Here $|\cot u| \le (\sin \varepsilon)^{-1}$ (so $|b \cot u| \le 1/8 \le 1/4$), $\frac{1}{2}\sin\varepsilon\, e^{|y|} \le |s| \le e^{|y|}$ ($y := \Im u$), $\Re(1/s) \ge (\sin \varepsilon)/|s|$, $|\arg s| < \pi/2$, and $|\cot u| / |\Re \cot u| = \sqrt{\sin^2(2\Re u) + \sinh^2(2y)} / \sin(2\Re u) \le \frac{2}{\sin(2\varepsilon)} e^{2|y|}$. By Step 2, $|T(b \cot u\, n + b e_\perp)| / (M_a r^a) \le C_\varepsilon e^{2|y|} (b/r)^a \le C_\varepsilon e^{(a + 2)|y|} (b / (r|s|))^a$. Substituting $v = b / (r|s|)$ yields holomorphy on the interior, continuity on the closed strip, and $|\mathcal{A}_\alpha(\theta)| \le C_\varepsilon e^{\pi|\tau|/2 + (a + 2)|y|}$. For real $u \in [\varepsilon, \pi/2 - \varepsilon]$, substituting $b = r e^t \sin u$ shows that $\mathcal{A}_\alpha(\theta)$ and $\Psi_\tau(\theta)$ agree except where $e^t \ge b_0 / (2r)$, so $|\mathcal{A}_\alpha(\theta) - \Psi_\tau(\theta)| \le C_\varepsilon e^{-b_0 / (4r)}$.

Set $Y := \eta \log(1/r)$ (for $r \le r_0$ small). Neighboring strips $\mathcal{A}_\alpha$ and $\mathcal{A}_{\alpha + \pi/4}$ overlap in width $W = \pi/4 - 2\varepsilon$. By Lemma 4.1(a) (with $h_1 = 1$, $M = 2 C_\varepsilon e^{\pi|\tau|/2 + (a + 2)(Y + 1)}$, and $\varepsilon_0 = 2 C_\varepsilon e^{-b_0 / (4r)} \le M$, so $M (\varepsilon_0 / M)^\omega \le M e^{-\omega b_0 / (4r)}$), since $\kappa \eta < 1$, on the central vertical seam up to $|y| \le Y$ we have $|\mathcal{A}_\alpha - \mathcal{A}_{\alpha + \pi/4}| \le C_\varepsilon e^{\pi|\tau|/2} r^5$ (for $r \le r_0$, uniformly in $\tau$). For each nonzero $m \in 4\mathbb{Z}$, compute $\hat\Psi_\tau(m) = \frac{1}{2\pi} \int_0^{2\pi} \Psi_\tau(\theta) e^{-i m \theta}\, d\theta$ by partitioning at the eight seams $\frac{\pi}{8} + \frac{\pi}{4}\mathbb{Z}$, replacing $\Psi_\tau$ by $\mathcal{A}_\alpha$, and shifting to height $y = -\operatorname{sgn}(m) Y$ (so $|e^{-i m (x + iy)}| \le 1$ on the vertical seams). This gives $|\hat\Psi_\tau(m)| \le C e^{\pi|\tau|/2} (r^{\eta(|m| - a - 2)} + r^4)$. Summing over $0 < |m| \le r^{-2}$ and bounding $\sum_{|m| > r^{-2}} |\hat\Psi_\tau(m)| \le (\sum_{|m| > r^{-2}} m^{-2})^{1/2} \|\partial_\theta \Psi_\tau\|_{L^2} \le C r$ yields $|\Psi_\tau(\theta) - \Psi_\tau(\theta')| \le C e^{\pi|\tau|/2} r^{(2 - a)\eta}$.

To invert in $\tau$ (as in [Yu26, Section 6]), fix $\theta$ and put $c_\theta := |\cos \theta|$, $s_\theta := |\sin \theta|$. By $D_4$-symmetry, $H_\theta(t) = \mathcal{K}(t, t)$ where
$$
\mathcal{K}(u, v) := e^{u + v - (e^u + e^v)/2} \psi(r e^u) \psi(r e^v)\, \frac{T(r c_\theta e^u, r s_\theta e^v)}{M_a r^a}.
$$
Let $\widehat{\mathcal{K}}(\xi, \zeta) := \iint_{\mathbb{R}^2} \mathcal{K}(u, v) e^{-i(\xi u + \zeta v)}\, du\, dv$ and $L := \max(|\xi|, |\zeta|)$. Since $e^{1/4} b_0 < 1/4$, shifting $u$ (when $|\xi| = L$, with $v$ real) or $v$ (when $|\zeta| = L$, with $u$ real) vertically by $-\operatorname{sgn}(\xi) \rho$ (resp. $-\operatorname{sgn}(\zeta) \rho$, with $\operatorname{sgn}(0) := 0$) after replacing $\psi(r e^u)$ by $\mathbf{1}_{u \le \log(b_0 / r)}$ (resp. $\psi(r e^v)$ by $\mathbf{1}_{v \le \log(b_0 / r)}$; if $c_\theta = 0$, $T$ is constant in $u$, and otherwise Step 2 applies along $e_1$ with $|s|/|\Re s| \le (\cos \rho)^{-1}$, and symmetrically for $s_\theta$ along $e_2$) gives $|\widehat{\mathcal{K}}(\xi, \zeta)| \le C_\rho (e^{-\rho L} + e^{-c_\rho / r})$, while Cauchy estimates on disks of radius $\min(\rho, 1/4)$ and integration by parts give $|\widehat{\mathcal{K}}(\xi, \zeta)| \le C_{4, \rho} (1 + L)^{-4}$. By Fourier inversion and uniqueness, $\Psi_\tau(\theta) = (2\pi)^{-1} \int_{\mathbb{R}} \widehat{\mathcal{K}}(\xi, \tau - \xi)\, d\xi$ for all $\tau \in \mathbb{R}$. Hence for $T_0 \ge 1$, splitting $\{L > T_0 / 2\}$ at $L = r^{-1}$ gives $\int_{|\tau| > T_0} |\Psi_\tau(\theta)|\, d\tau \le C_\rho (1 + T_0) e^{-\rho T_0 / 2} + C_\rho r^2$. Taking $T_0 := \frac{2(2 - a)\eta}{\pi + \rho} \log(1/r)$ (with $T_0 \ge 1$ for $r \le r_0$ small) and inverting at $t = 0$ (where $H_\theta(0) = e^{-1} T(r e(\theta)) / (M_a r^a)$) yields $|T(r e(\theta)) - T(r e(\theta'))| \le C M_a r^{a + d_0}$ for all $0 < r \le r_0$ (absorbing $\log(1/r)$ since $d_0 < d_{\mathrm{bal}}$).

*Step 4: Spatial Fourier inversion.* Fix a smooth radial $\zeta_0 \in C_c^\infty(\mathbb{R}^2)$ with $\zeta_0(p) = 1$ for $\|p\|_2 \le 1$ and $\zeta_0(p) = 0$ for $\|p\|_2 \ge 2$. Set $\nu_p := \frac{d_0 - \delta_0}{2(2 + a + d_0)} > 0$, $P := R^{-1 + \nu_p}$ (so $2P \le \min(r_0, 1/10)$ for $R \ge R_0$), and $j := \lceil 2 + a + 2/\nu_p \rceil + 1$. For $x \in \mathbb{Z}^2 \setminus \{0\}$, $K_R(x) = (2\pi)^{-2} \int_{\mathbb{T}^2} e^{-i p \cdot x} T(p)\, dp$. Fix also a smooth radial $\zeta_1 \in C_c^\infty(\mathbb{R}^2)$ with $\zeta_1 = 1$ on $B(0, 1/10)$ and $\zeta_1 = 0$ outside $B(0, 1/8)$. On the high-frequency part $1 - \zeta_0(p / P) = \zeta_1(p)(1 - \zeta_0(p / P)) + (1 - \zeta_1(p))$, decompose the first term into dyadic annuli of radii $q \in [P, 1/8]$ (each partitioned smoothly into patches carrying two spanning allowed normals with $|p \cdot n| \ge c q$) and the second using the finite periodic cover of $\mathbb{T}^2 \setminus B(0, 1/10)$ from Step 2. On each patch at least one of the two spanning normals satisfies $|x \cdot n| \ge c \|x\|_2 \ge c c_2 R$; integrating by parts $j$ times in that direction gives $O_j(M_a q^{2 + a} (q R)^{-j})$ on annulus $q$ (and $O_j(M_a R^{-j})$ on the compact part). Summing over dyadic $q \ge P$ gives $O_j(M_a R^{-2 - a} (R P)^{2 + a - j}) = O_j(M_a R^{-2 - a - 2})$.

On the low-frequency part $\zeta_0(p / P)$, choose $O \in SO(2)$ aligning $O y$ with the positive ray of $x$, so $\|x - O y\|_2 = \big|\|x\|_2 - \|y\|_2\big| \le 2$. Substituting $p = O q$ in the $y$-integral gives
$$
\left|\int_{\|p\|_2 \le 2P} \zeta_0(p/P)\big(e^{-i p \cdot x} T(p) - e^{-i p \cdot O y} T(O^{-1} p)\big)\, dp\right| \le C M_a \int_0^{2P} \big(q^{1 + a + d_0} + 2 q^{2 + a}\big)\, dq \le C M_a P^{2 + a + d_0},
$$
since $d_0 < 1/6 < 1$. Because $P^{2 + a + d_0} = R^{-2 - a - (d_0 + \delta_0)/2}$ and $M_a \le C E_0 R^{2 + a} (\log(2R))^2$, the gap $(d_0 - \delta_0)/2 > 0$ absorbs $(\log(2R))^2$ and gives $|K_R(x) - K_R(y)| \le C R^{-\delta_0} E_0$. Finally, since $K_0(\|x\|_2 / R) \ge c > 0$, $|K_0(\|x\|_2 / R) - K_0(\|y\|_2 / R)| \le C / R$, and $|K(y)| \le C E_0$, dividing by $K_0$ yields $|K(x) - K(y)| \le C' R^{-\delta_0} E_0$. $\square$

### 5.4. Proofs of Theorem 1.1, Proposition 1.2, and Corollary 1.5

*Proof of Theorem 1.1.* (a) Fix $\gamma \in [5, 9)$ and $\epsilon := 9 - \gamma \in (0, 4]$. If $G(4 e_1) = 0$, then $G(m e_1) = 0$ for all $m \ge 4$ by Lemma 2.3(c), so $G(x) = G(y) = 0$ and the bound holds trivially. Assume $G(4 e_1) > 0$, so $E_R := R^{-\gamma} B_R^{(\gamma)}(G) > 0$. For $4 \le R < R_1$ (with $R_1 = R_1(\gamma, c_1, C_1)$ chosen below), $|G(x) - G(y)| \le 2 G(4 e_1) \le 2 B_R^{(\gamma)}(G) \le 2 R_1^{\gamma + 1} R^{-\delta_{\mathrm{env}}(\epsilon)} E_R$.

For large $R$, apply Lemma 5.1(b) with $c_2 = c_1 / 2$, $C_2 = C_1$, $K_0 = \max(1, 3 C_1 + 1)$, $\delta_0 := \frac{47 \epsilon}{1000(8 + \epsilon)}$, and $\nu := \frac{\epsilon}{1000(8 + \epsilon)}$ (so $\delta_0 - \nu = \frac{23 \epsilon}{500(8 + \epsilon)} = \delta_{\mathrm{env}}(\epsilon)$). Fix any real $f$ with $|f(w)| \le R^{-1} \mathbf{1}_{\{|w| \le K_0 R\}}$; by Lemma 5.1(a), $K := G_f$ obeys $|K(z)| \le E_0 \max(1, (R / \|z\|_\infty)^{\gamma - 1})$ for $\|z\|_\infty \ge 4$ with $E_0 := C_{\gamma, K_0} E_R$. Choose the parameters in Lemma 5.3:
$$
\varphi := \frac{\epsilon}{8(8 + \epsilon)}\,\pi, \qquad \eta := \frac{\epsilon}{800(8 + \epsilon)}\,\pi, \qquad \mu := \frac{99}{100}, \qquad \alpha_l := \frac{498}{1000}, \qquad \beta_p := \frac{49}{100},
$$
$$
\kappa := \frac{24}{25(8 + \epsilon)}, \qquad \beta_0 := 1, \qquad B := \frac{24\,\epsilon}{175(8 + \epsilon)} \log R.
$$
Since $0 < \epsilon \le 4$, we have $\varphi \le \pi/24 < \pi/16$, $\mu \alpha_l = \frac{49302}{100000} > \beta_p$, $\frac{1}{2} + 2\kappa \le \frac{37}{50} < 1$, $W_H = \frac{99}{100} \frac{\epsilon}{4(8 + \epsilon)} \pi$, and $W_Y = \frac{8 - \epsilon/100}{4(8 + \epsilon)} \pi \ge \frac{99}{100} \frac{8}{4(8 + \epsilon)} \pi$. Hence $\lambda_Y \kappa \le \frac{100}{99} \cdot \frac{12}{25} = \frac{16}{33}$ and $\lambda_H \frac{\epsilon}{8} \kappa = \frac{16}{33}$, with $\beta_p - \frac{16}{33} = \frac{17}{3300} > 0$. Also $1 \le B \le \log R$ for large $R$, and $4 H = \frac{12 \epsilon}{25(8 + \epsilon)} \log R$. Since $\pi < 63/20$, we have $\frac{12}{25} - \pi \cdot \frac{24}{175} > \frac{12}{25} - \frac{54}{125} = \frac{6}{125}$ and $\frac{7}{20} \cdot \frac{24}{175} = \frac{6}{125}$ (all checked in `verify.py`).

Given $x', y' \in \mathbb{Z}^2$ with $c_2 R \le \|x'\|_2, \|y'\|_2 \le C_2 R$ and $\big|\|x'\|_2 - \|y'\|_2\big| \le 2$, put $r := \|x'\|_2 / R \in [c_2, C_2]$ and $r_1 := r / (2 \cos \varphi) \in [c_2 / 2, C_2]$, with $(\varphi_1, \varphi_2) = (-\varphi, +\varphi)$. By $D_4$-symmetry, rotate $x'$ and $y'$ into angles $\theta_x, \theta_y \in [0, \pi/4] \subset [-\pi/8, 3\pi/8]$. Lemma 5.3(2) gives
$$
|A(\theta_x) - A(\theta_y)| \le C E_0 (\log(2R))^4 e^{\pi B - 4 H} \le C E_0 (\log(2R))^4 R^{-\frac{6 \epsilon}{125(8 + \epsilon)}}.
$$
Now fix $\theta \in [0, \pi/4]$ and let $S$ be its sector ($S_{-\pi/4}^+$ or $S_0^+$). Set $s_0 := 1/200$, $h_0 := 7/20$, $N_0 := \lfloor (\log R) / (4 s_0) \rfloor$, $L_0 := (N_0 + 1/2) s_0$, and $m := \lfloor R^{1/4} \rfloor$ (so for large $R$, $N_0 \ge 1$, $L_0 \in [\frac{1}{4}\log R - s_0, \frac{1}{4}\log R + s_0]$, $L_0 + s_0 < \alpha_l \log R$, and $2m \le 2p$). Change variables to $(l_1, l_2)$ in $A_S(\theta)$ and write $F(l_1, l_2) := H_S(u(l), d(l))$ and $x(l_1, l_2) := p_1(l_1) + p_2(l_2)$ with $p_j(l_j) := r_1 e^{l_j} e(\theta + \varphi_j)$. Outside $[-L_0, L_0]^2$, $|F| \le C (\log(2R))^2 E_0 R^{\gamma - 1}$ and Lemma 5.2(a) bounds the tail by $C E_0 R^\gamma e^{-c R^{\mu / 4}} \le C E_0 R^{-2}$.

Fix $l_2 \in [-L_0, L_0]$. For each $k \in \{-N_0, \dots, N_0\}$, put $l_* := k s_0$, $x_0 := x(l_*, l_2)$, $p_1 := p_1(l_*)$, and $\rho_* := \|x_0\|_2$. Since $p_1 \cdot p_2(l_2) = \|p_1\|_2 \|p_2(l_2)\|_2 \cos(2\varphi) > 0$ and $2\varphi \le \pi/12$, we have $\rho_* \ge \|p_1\|_2 = r_1 e^{l_*} \ge c R^{-1/4}$ and $p_1 \cdot x_0 \ge \|p_1\|_2 (\|p_1\|_2 + \|p_2(l_2)\|_2) \cos(2\varphi) \ge \|p_1\|_2 \rho_* \cos(\pi/12)$. For large $R$, $R \rho_* \ge 10^5$ and $m^2 \le R^{1/2} \le \frac{1}{2} R \rho_*$. Apply Lemma 4.4 to obtain a polynomial $P_k$ of total degree at most $2m \le 2p$, and set $f_k(l) := P_k(x(l, l_2)) = P_k(x_0 + p_1(e^{l - l_*} - 1))$. On $[l_* - s_0, l_* + s_0] \times [-9/25, 9/25]$, $|f_k(l)| \le C_B E_0 \max(1, \rho_*^{-8}) \le C E_0 e^{8|l_*|} \le C' E_0 e^{8|\Re l|}$. For real $l \in [l_* - s_0, l_* + s_0]$, $\|x(l, l_2) - x_0\|_2 \le 2 s_0 \rho_* = 0.01 \rho_*$ and $8(p + 1)/R \le 0.01 \rho_*$ for large $R$ (since $p / R \le R^{-0.51}$ and $\rho_* \ge c R^{-1/4}$), so Lemma 4.4(1) and Lemma 5.3(3) give $|F(l, l_2) - f_k(l)| \le C E_0 R^2 e^{-0.2 R^{1/4}}$ (as $e^{8 L_0} \le C R^2$). Hence on the overlap $[k s_0, (k + 1) s_0]$ of width $s_0$, $|f_k - f_{k+1}| \le C E_0 R^2 e^{-0.2 R^{1/4}}$, while $|f_k - f_{k+1}| \le C E_0 R^2$ on $[k s_0, (k + 1) s_0] \times [-9/25, 9/25]$. Lemma 4.1(a) (with $W = s_0$, $Y = h_0 = 7/20$, $h_1 = 1/100$) yields $|f_k - f_{k+1}| \le C E_0 R^2 e^{-c_3 R^{1/4}}$ on the seam $(k + 1/2) s_0 + i[-h_0, h_0]$ for a fixed positive constant $c_3 > 0$. Applying Lemma 5.2(b) (and replacing $f_k$ by $F$ on $I_k$ and $f_0(0)$ by $F(0, l_2)$) gives, uniformly in $l_2 \in [-L_0, L_0]$,
$$
\left|\int_{-L_0}^{L_0} F(l_1, l_2)\, \psi_{B, 1, \mu}(l_1)\, dl_1 - F(0, l_2)\right| \le C E_0 \big(e^{-h_0 B} + R^{-2}\big).
$$
Integrating against $\psi_{B, 1, \mu}(l_2)$ (whose $L^1$ norm is $O(B)$) and repeating the identical argument for $l_2 \mapsto F(0, l_2)$ gives $|A(\theta) - F(0, 0)| \le C E_0 B (e^{-h_0 B} + R^{-2})$. Since $x(0, 0) = r e(\theta)$, Lemma 4.4(1),(3) (with Cauchy's estimate for the gradient of $P_0$ on $\|z - r e(\theta)\|_2 \le r / 20$) and Lemma 5.3(3) give $|F(0, 0) - K(z')| \le C E_0 / R$ for any $z' \in \mathbb{Z}^2$ with $\|z' - R r e(\theta)\|_2 \le 2$ (in particular $z' = x'$ at $\theta_x$ and $z' = y'$ at $\theta_y$). Since $h_0 B = \frac{6 \epsilon}{125(8 + \epsilon)} \log R$ and $\frac{6}{125} - \frac{47}{1000} = \frac{1}{1000} > 0$ absorbs $(\log(2R))^4$, we get $|K(x') - K(y')| \le C R^{-\delta_0} E_R$. Lemma 5.1(b) concludes (a).

(b) Fix $\gamma \in [0, 5)$ and $0 < \delta < \min(\frac{1}{6}, \frac{5 - \gamma}{12})$. If $\gamma \le 3$, pick $\gamma' \in (3, 5)$ with $\delta < (5 - \gamma')/12$; since $R^{-\gamma'}(B_R^{(\gamma')}(G) + \|G\|_\infty) \le R^{-\gamma}(B_R^{(\gamma)}(G) + \|G\|_\infty)$, we may assume $\gamma \in (3, 5)$ and set $a := \gamma - 3 \in (0, 2)$. If $\|G\|_\infty = 0$ the bound is trivial; otherwise put $E_R := R^{-\gamma}(B_R^{(\gamma)}(G) + \|G\|_\infty) > 0$. Choose $\delta_0 := \frac{1}{2}(\delta + \frac{2 - a}{12})$ and $\nu := \delta_0 - \delta > 0$. By Lemma 5.1(a), every $G_f$ obeys the hypotheses of Lemma 5.4 with $E_0 = C_{\gamma, K_0} E_R$ (since $R^{-1}(B_R^{(\gamma)}(G) + \|G\|_\infty) = E_R R^{2 + a}$). Applying Lemma 5.4 and Lemma 5.1(b) gives the bound for $R \ge R_1$; for $4 \le R < R_1$, $|G(x) - G(y)| \le 2 \|G\|_\infty \le 2 R_1^{\gamma + 1} R^{-\delta} E_R$. $\square$

*Proof of Proposition 1.2.* Fix a radial, nonnegative $\rho \in C_c^\infty(B(0, 1/4))$ on $\mathbb{R}^3$ with $\int_{\mathbb{R}^3} \rho(z)\, dz = 1$, and let $\hat\rho(p) := \int_{\mathbb{R}^3} \rho(z) e^{-i p \cdot z}\, dz \in \mathcal{S}(\mathbb{R}^3)$. Define $L_4 := \partial_1^4 + \partial_2^4 + \partial_3^4$, and for $x \in \mathbb{R}^3$,
$$
K_1(x) := \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{\rho(z)\, \rho(w)}{\|x - z + w\|_2}\, dz\, dw, \qquad K_{\mathrm{an}}(x) := \frac{1}{124740}\, L_4^2 K_1(x), \qquad G_*(x) := 8 K_1(x)^9 + K_{\mathrm{an}}(x).
$$
For $m_0 > 0$, spherical coordinates give $\int_{\mathbb{R}^3} \frac{e^{-m_0 \|y\|_2}}{4\pi \|y\|_2} e^{-i p \cdot y}\, dy = (\|p\|_2^2 + m_0^2)^{-1}$. By Fourier inversion on the convolution $\rho * \rho * (e^{-m_0 \|\cdot\|_2} / \|\cdot\|_2)$ and dominated convergence as $m_0 \downarrow 0$ (since $|\hat\rho(p)|^2 \|p\|_2^{-2} \in L^1(\mathbb{R}^3)$),
$$
K_1(x) = 4\pi \int_{\mathbb{R}^3} e^{i p \cdot x}\, \frac{|\hat\rho(p)|^2}{\|p\|_2^2}\, \frac{dp}{(2\pi)^3}, \qquad K_{\mathrm{an}}(x) = \frac{4\pi}{124740} \int_{\mathbb{R}^3} e^{i p \cdot x}\, \frac{(p_1^4 + p_2^4 + p_3^4)^2 |\hat\rho(p)|^2}{\|p\|_2^2}\, \frac{dp}{(2\pi)^3}.
$$
Hence both $K_1$ and $K_{\mathrm{an}}$ are real, bounded, $O_h$-invariant, and positive definite on $\mathbb{Z}^3$ (with $K_1(0) > 0$ and $K_{\mathrm{an}}(0) > 0$, so $G_*(0) > 0$). By Schur's product theorem (recalled in Lemma 5.4), $K_1^9$ and hence $G_*$ are positive definite on $\mathbb{Z}^3$ (indeed $\sum_{x, y} \overline{c_x} c_y G_*(x - y) > 0$ for every nonzero finitely supported $c$, since $\hat\rho(0) = 1$ makes the Fourier density of $K_{\mathrm{an}}$ strictly positive on a punctured ball near $0$).

For reflection positivity, let $v \in \mathcal{V}_{18}$, $n := v / \|v\|_2$, and $h = 0$ (or $h = 1/2$ for axial $v$), and put $c := h / \|v\|_2$. Every $x \in \mathbb{Z}^3$ with $x \cdot v \ge 1$ satisfies $x \cdot n - c \ge 1/2$ (namely $1$ for axial $h = 0$, $1/2$ for axial $h = 1/2$, and $1/\sqrt{2} > 1/2$ for diagonal $h = 0$). Let $\psi$ be either $\rho$ or $L_4 \rho$; both are real, $O_h$-invariant, and supported in $B(0, 1/4)$. Because $\vartheta_{v, h}$ is an affine $O_h$-map, $\psi(w' - \vartheta_{v, h}(y)) = \psi(\vartheta_{v, h}(w') - y)$, so (integrating $L_4$ by parts onto each factor of $\rho$ in the case of $K_{\mathrm{an}}$, using $(-1)^4 = 1$)
$$
\iint \frac{\psi(z - x)\, \psi(w - y)}{\|z - \vartheta_{v, h}(w)\|_2}\, dz\, dw
$$
equals $K_1(x - \vartheta_{v, h}(y))$ for $\psi = \rho$ and $124740\, K_{\mathrm{an}}(x - \vartheta_{v, h}(y))$ for $\psi = L_4 \rho$. On the support of the integrand, $z \cdot n - c \ge 1/4$ and $w \cdot n - c \ge 1/4$, so $s := (z \cdot n - c) + (w \cdot n - c) \ge 1/2 > 0$. By the subordination identity of Section 5.3 with $\omega = \|k\|_2$ and the 2D Gaussian integral $\int_{\mathbb{R}^2} e^{i k \cdot u - \tau \|k\|_2^2}\, dk = (\pi / \tau) e^{-\|u\|_2^2 / (4\tau)}$, we have $(s^2 + \|u\|_2^2)^{-1/2} = \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{i k \cdot u} e^{-s \|k\|_2} \|k\|_2^{-1}\, dk$ for all $s > 0$ and $u \in \mathbb{R}^2$. Since $e^{-\|k\|_2 / 2} \|k\|_2^{-1} \in L^1(\mathbb{R}^2)$, Fubini's theorem gives, for any finite $S \subset \{x \in \mathbb{Z}^3 : x \cdot v \ge 1\}$ and $c_x \in \mathbb{C}$,
$$
\sum_{x, y \in S} \overline{c_x}\, c_y \iint \frac{\psi(z - x)\, \psi(w - y)}{\|z - \vartheta_{v, h}(w)\|_2}\, dz\, dw = \frac{1}{2\pi} \int_{\mathbb{R}^2} \left|\sum_{x \in S} c_x \int_{\mathbb{R}^3} \psi(z - x)\, e^{-(z \cdot n - c)\|k\|_2 - i k \cdot z_\perp}\, dz\right|^2 \frac{dk}{\|k\|_2} \ge 0.
$$
Thus $K_1$ and $K_{\mathrm{an}}$ are both reflection positive on $\{x \cdot v \ge 1\}$ across these mirrors; by Schur's product theorem, so are $K_1^9$ and $G_*$. (Shifting by $v$ gives axial bond RP across $h = -1/2$ on $\{x \cdot v \ge 0\} \supset \{x \cdot v \ge 2\}$, so $G_*$ is a delayed-RP kernel.)

For $\|x\|_2 > 1/2$, since $\rho * \rho$ is radial, supported in $B(0, 1/2)$, and of integral $1$, while $y \mapsto \|x - y\|_2^{-1}$ is harmonic on $B(0, 1/2)$, the spherical mean-value property gives $K_1(x) = \|x\|_2^{-1}$ identically on $\{\|x\|_2 > 1/2\}$. Differentiating gives $L_4(\|x\|_2^{-1}) = 42 (\sum_i x_i^4 - 3 \sum_{i < j} x_i^2 x_j^2) \|x\|_2^{-9}$ and $L_4^2(\|x\|_2^{-1}) = 124740\, Q_8(x) \|x\|_2^{-17}$ (verified as an exact polynomial identity in `verify.py`), where, setting $s_1 := x_1^2 + x_2^2 + x_3^2$, $s_2 := x_1^2 x_2^2 + x_1^2 x_3^2 + x_2^2 x_3^2$, and $s_3 := x_1^2 x_2^2 x_3^2$,
$$
Q_8(x) = \sum_{i=1}^3 x_i^8 - 14 \sum_{i \ne j} x_i^6 x_j^2 + 35 \sum_{i < j} x_i^4 x_j^4 = s_1^4 - 18 s_1^2 s_2 + 65 s_2^2 - 52 s_1 s_3.
$$
(Compare the planar $a \ge 8$ threshold announced in [Hos26].) For every $x \in \mathbb{Z}^3 \setminus \{0\}$, $\|x\|_2 \ge 1 > 1/2$, $0 \le s_2 \le s_1^2 / 3$, and $0 \le s_3 \le s_1^3 / 27$ (by AM–GM), so $Q_8(x) / s_1^4 \ge 1 - \frac{18}{3} - \frac{52}{27} = -\frac{187}{27}$ and hence $G_*(x) \ge (8 - \frac{187}{27}) \|x\|_2^{-9} = \frac{29}{27} \|x\|_2^{-9} > 0$. (Note that $Q_8$ itself changes sign on $S^2$, reaching $-16/65$ at $s_1 = 1, s_2 = 9/65, s_3 = 0$, so the $8 K_1^9$ term is used to ensure positivity.) At $x = m e_1$ ($m \ge 1$), $s_2 = s_3 = 0$, so $G_*(m e_1) = 9 m^{-9}$. For $\gamma \ge 9$, $m^\gamma G_*(m e_1) = 9 m^{\gamma - 9}$ is nondecreasing, so $B_R^{(\gamma)}(G_*) = 9 R^{\gamma - 9} = R^\gamma G_*(R e_1)$. Finally, at $x = (5k, 0, 0)$ and $y = (3k, 4k, 0)$ ($k \ge 1$), $\|x\|_2 = \|y\|_2 = 5k$, and for $y$ we have $s_2 / s_1^2 = \frac{9 \cdot 16}{625} = \frac{144}{625}$, $s_3 = 0$, giving $Q_8(y) / s_1^4 = 1 - 18 \cdot \frac{144}{625} + 65 \cdot \frac{144^2}{625^2} = \frac{23693}{78125}$. Hence $(G_*(x) - G_*(y)) / G_*(5k e_1) = (1 - \frac{23693}{78125}) / 9 = \frac{6048}{78125}$. $\square$

*Proof of Corollary 1.5.* For $u \in K$ and $O \in O(3)$, put $x := x_2(R, O) - x_1(R, O)$ and $y := x_2(R, I) - x_1(R, I)$. Since $\|\lfloor v \rfloor - v\|_2 \le \sqrt{3}$, we have $\|x - R O(u_2 - u_1)\|_2 \le 2\sqrt{3}$ and $\|y - R(u_2 - u_1)\|_2 \le 2\sqrt{3}$, so $\big|\|x\|_2 - \|y\|_2\big| \le 4\sqrt{3} < 7$. For $R \ge R_0 := \max(4, \lceil 16 / c_0 \rceil)$, we have $\frac{c_0}{2} R \le \|x\|_2, \|y\|_2 \le 3 C_0 R$ (as $2 C_0 \ge c_0$ implies $4 \le C_0 R$) and $\|x\|_\infty, \|y\|_\infty \ge \frac{c_0 R}{2\sqrt{3}} \ge 4$. Bounded radii $4 \le R < R_0$ are absorbed into $C$ since $\|G_\varepsilon\|_\infty \le 144$ and $g_\varepsilon(R) > 0$.

(a) For $\gamma \in [5, 9)$, apply Theorem 1.1(a) to $G_\varepsilon$ with $c_1 = c_0 / 2$, $C_1 = 3 C_0$, $A_0 = 7$. On $\mathcal{E}_{\gamma, \tau}$, $R^{-\gamma} B_R^{(\gamma)} / g_\varepsilon(R) \le R^\tau$, giving exponent $\delta_{\mathrm{env}}(\epsilon) - \tau$. Since $\frac{1}{22} + \frac{1}{2000} = \frac{1011}{22000} < \frac{1012}{22000} = \frac{23}{500}$, we have $\delta_{\mathrm{env}}(\epsilon) - \tau_2(\epsilon) > \delta_2(\epsilon)$. For $\gamma \in (4, 5)$ and $0 < \delta < \frac{5 - \gamma}{12}$, apply Theorem 1.1(b) with exponent $\delta + \tau < \frac{5 - \gamma}{12}$ (and $\|G_\varepsilon\|_\infty \le (144 / g_\varepsilon(4)) B_R^{(\gamma)}$), and invoke Theorem 1.4(c).

(b) Combine Lemma 3.5(b) with Theorem 1.1(a) (for $\gamma \in [5, 9)$) or Theorem 1.1(b) (for $\gamma \in (0, 5)$).

(c) Assume $\lim_{R \to \infty} (\log g_\varepsilon(R)) / \log R = -\kappa$. Theorem 1.4(a) gives $\kappa \ge 2$ and Theorem 1.4(b) gives $\kappa \le 4$. Fix $0 < \delta < \min(\frac{1}{6}, \frac{5 - \kappa}{12})$, and choose $\gamma \in (\kappa, 5)$ and $\delta' \in (\delta, \min(\frac{1}{6}, \frac{5 - \gamma}{12}))$. Set $\eta_0 := \frac{1}{3} \min(\delta' - \delta, \gamma - \kappa) > 0$. There exists $C_1 \ge 1$ such that $C_1^{-1} m^{-\kappa - \eta_0} \le g_\varepsilon(m) \le C_1 m^{-\kappa + \eta_0}$ for all $m \ge 4$. Since $\gamma - \kappa + \eta_0 > 0$, $B_R^{(\gamma)} \le C_1 R^{\gamma - \kappa + \eta_0}$, so $R^{-\gamma} B_R^{(\gamma)} / g_\varepsilon(R) \le C_1^2 R^{2\eta_0} \le C_1^2 R^{\delta' - \delta}$. Applying Theorem 1.1(b) with $(\gamma, \delta')$ yields the bound for all $R \ge 4$. $\square$

---

## 6. Higher-Point Energy-Containing Correlations ($n \ge 3$)

Qualitative rotational invariance of pure-spin $n$-point correlations in the 3D Ising model was recently shown in [Qiu26b, Theorem 1.2, (25)] and [Wan26, Theorem D, (14.1)], and a quantitative pure-spin mesh bound with a non-explicit exponent is given in [Hua26b, Theorem 6.2] (using strict power bounds on $\chi_R$ and finite-width cylinders). Here we adapt the position-space complex-angle and splitting method of [Hua26b, Chapter 6] to tuples with $\nu \in \{1, 2\}$ energy insertions at the outer ends, replacing cylinders and $\eta > 0$ by the infinite-volume spectral truncation of Lemma 2.5 and height-indexed branches, and keeping every exponent explicit.

### 6.1. Height-indexed branches and imaginary-axis splitting

Fix $\gamma \in [5, 9)$ ($\epsilon := 9 - \gamma \in (0, 4]$), and set the fixed Section 6 parameters:
$$
\varphi := \frac{\pi}{32}, \qquad \eta_s := \frac{\pi}{128}, \qquad \mu := \frac{1}{2}, \qquad \alpha_l := \frac{1}{3}, \qquad \beta_p := \frac{1}{8}, \qquad \kappa := \frac{1}{256},
$$
$p := \lfloor R^{1/8} \rfloor$, $Y := \kappa \log R$, $H_0 := \frac{\epsilon}{8} Y = \frac{\epsilon}{2048} \log R$, $v_{\min} := -\frac{1}{2}\log R$, $v_{\max} := 2 \log R$, and $E_{\varepsilon, R} := R^{-\gamma} B_R^{(\gamma)}$. Define the sectors $S_{-\pi/4}^+, S_0^+, S_{\pi/4}^+, S_0^0, S_{\pi/4}^0$ as in Section 5.2 with $(\varphi, \eta_s)$. Then $W_Y = \frac{11\pi}{64}$ ($\lambda_Y = \frac{64}{11} < 6$), $W_H = \frac{3\pi}{64}$ ($\lambda_H = \frac{64}{3} < 22$), $\frac{1}{8} - 22 \kappa = \frac{10}{256} > \frac{1}{32}$, $\mu \alpha_l = \frac{1}{6} > \frac{1}{8}$, and $\frac{1}{2} + 2\kappa = \frac{65}{128} < 1$. Also $\sin(2\eta_s) = \sin(\pi/64) > 1/25$, so for every sector $S$, every $z = x + i y$ with $x \in S$ and $|y| \le Y_0$, and every $\varphi_j \in \{-\varphi, +\varphi\}$, since $\delta_\alpha \le \sqrt{2}/R < 2/R$,
$$
\Re\!\left(\frac{u_j}{\delta_\alpha}\right) \ge \frac{\sin(\pi/64)}{2 \delta_\alpha}\, e^{v_j - 2 Y_0} \ge \frac{1}{100}\, R\, e^{v_j - 2 Y_0}.
$$

First record the single-spin slab truncation from Lemma 2.5 and Proposition 1.3. For any $v \in \mathcal{V}_{18}$, integer $a \in [1, R]$, and $y \in \mathbb{Z}^3$ with $y \cdot v = 0$, put $W_{a, y} := W_{\sigma_{a v + y}}$ on $\mathcal{H}_{v, 0}$ (taking $h_0 = 0$, $M' = a$, $s = 1$, $S = \{a v + y\}$). At $m = R$, the forward sum of Lemma 2.5(b) is $L_R = \sum_{j=1}^{2R - 1} G_\sigma(2 j a v) \le \sum_{j=1}^{2R - 1} g_\sigma(2 j a)$. By Proposition 1.3, splitting at $2 j a \le R$ (where $g_\sigma(2 j a) \le C g_\sigma(R) (R / (2 j a))^2$) and $2 j a > R$ (where $g_\sigma(2 j a) \le C g_\sigma(R) (R / (2 j a))$) gives
$$
L_R \le C_{\mathrm{sl}}\, g_\sigma(R) \left(\frac{R}{a}\right)^2 \log(2R) =: L_a,
$$
for a universal constant $C_{\mathrm{sl}} \ge 1$ (so $L_a \ge g_\sigma(R) \ge c R^{-3/2}$). Put $M_a := 2 L_a^{1/2}$ and $W_{a, y}^{[M_a]} := W_{a, y} \mathbf{1}_{[-M_a, M_a]}(W_{a, y})$, so $\|W_{a, y}^{[M_a]}\| \le \min(1, M_a) \le 2 C_{\mathrm{sl}}^{1/2} (\log(2R))^{1/2} (R / a) g_\sigma(R)^{1/2}$.

Define an *admissible list* $\mathcal{L}$ of length $m \ge 2$ (with $q := 2(m - 1)$ steps) of one of three types:
- **Type $\Sigma_m$** ($m \ge 2$ even): all $m$ slots are spins, with third coordinates $z_1, \dots, z_m \in \mathbb{Z}$; $\nu = 0$, $m_\sigma = m$, growth rate $b(\mathcal{L}) := m$.
- **Type $\mathrm{E}\Sigma_{2k}$** ($k \ge 1$, $m = 2k + 1$): slot $1$ is a smeared energy $f_1$, slots $2, \dots, m$ are spins with $z_2, \dots, z_m \in \mathbb{Z}$; $\nu = 1$, $m_\sigma = 2k$, $b(\mathcal{L}) := 2k + 4$.
- **Type $\mathrm{E}\Sigma_r\mathrm{E}$** ($r \ge 0$ even, $m = r + 2$): slots $1$ and $m$ are smeared energies $f_1, f_m$, slots $2, \dots, m - 1$ are spins with $z_2, \dots, z_{m-1} \in \mathbb{Z}$; $\nu = 2$, $m_\sigma = r$, $b(\mathcal{L}) := r + 8$.

Here each energy weight $f_i : \mathbb{Z} \to \mathbb{R}$ is real and satisfies $|f_i(w)| \le R^{-1} \mathbf{1}_{\{|w| \le R / 8\}}$ (so $\sum_w |f_i(w)| \le 1$ for $R \ge 4$), and $\mathcal{L}$ also specifies step lengths $r_1, \dots, r_q \in [1/2, 3/2]$ and offsets $\varphi_1, \dots, \varphi_q \in \{-\varphi, +\varphi\}$. For a planar site $x \in \mathbb{Z}^2$ (identified with $(x_1, x_2, 0) \in \mathbb{Z}^3$), write $O_i(x) := \sigma_{x + z_i e_3}$ if slot $i$ is a spin, and $O_i(x) := \sum_{w \in \mathbb{Z}} f_i(w) \phi_\varepsilon(x + w e_3)$ if slot $i$ is a smeared energy. Put $\mathcal{Z}(\mathcal{L}) := E_{\varepsilon, R}^{\nu / 2} g_\sigma(R)^{m_\sigma / 2}$.

For a fixed height parameter $Y_0 \in [0, Y + 1]$, a sector $S$ (frame angle $\alpha$), $v = (v_1, \dots, v_q) \in [v_{\min}, v_{\max}]^q$, and each interior spin $i \in \{2, \dots, m - 1\}$, set
$$
a_i(v; Y_0) := \min\!\left(R,\; \left\lfloor \frac{1}{200}\, R\, e^{\min(v_{2i - 2}, v_{2i - 1}) - 2 Y_0} \right\rfloor\right).
$$
For $R$ large enough, $\frac{1}{200} R e^{v_{\min} - 2(Y + 1)} = \frac{1}{200 e^2} R^{63/128} \ge 4$, so $a_i \in [4, R]$ and $\Re(u_{2i - 2}/\delta_\alpha) - a_i \ge \frac{1}{2}\Re(u_{2i - 2}/\delta_\alpha) \ge 4$, $\Re(u_{2i - 1}/\delta_\alpha) - a_i \ge \frac{1}{2}\Re(u_{2i - 1}/\delta_\alpha) \ge 4$ whenever $\Re z \in S$ and $|\Im z| \le Y_0$ (and likewise $\Re(u_1/\delta_\alpha) - 2, \Re(u_q/\delta_\alpha) - 2 \ge 4$). Given integer transverse increments $n = (n_1, \dots, n_q) \in \mathbb{Z}^q$, put $y_i := (\sum_{j=1}^{2i - 2} n_j) v_\alpha^\perp$ ($y_1 = 0$), $\Phi_1(y_1) := [O_1(2 v_\alpha + y_1)]$, $\Phi_m(y_m) := [O_m(2 v_\alpha + y_m)] \in \mathcal{H}_{v_\alpha, 0}$, and define (with the empty interior product equal to $I$ when $m = 2$)
$$
\mathcal{K}_{S, Y_0}(u, n) := \mathcal{Z}(\mathcal{L})^{-1} \left\langle T^{\overline{u_1}/\delta_\alpha - 2} \Phi_1(y_1),\; \left(\prod_{i=2}^{m-1} T^{u_{2i-2}/\delta_\alpha - a_i} W_{a_i, y_i + z_i e_3}^{[M_{a_i}]} T^{u_{2i-1}/\delta_\alpha - a_i}\right) T^{u_q/\delta_\alpha - 2} \Phi_m(y_m) \right\rangle_{\mathcal{H}_{v_\alpha, 0}},
$$
where the ordered product runs from $i = 2$ on the left to $i = m - 1$ on the right. Set
$$
H_{S, Y_0}(u, d) := \sum_{n \in \mathbb{Z}^q} \left(\prod_{j=1}^q c_p\!\left(\frac{d_j}{\delta_\alpha}; n_j\right)\right) \mathcal{K}_{S, Y_0}(u, n), \qquad A_{S, Y_0}^{\mathcal{L}}(z) := \int_{[v_{\min}, v_{\max}]^q} H_{S, Y_0}(u, d) \prod_{j=1}^q W_j(v_j, z)\, dv,
$$
where $u_j = \epsilon_j e^{v_j} \cot \zeta_j$, $d_j = \epsilon_j e^{v_j}$, and $W_j(v_j, z) := \psi_{B, B, 1/2}(v_j - \log(r_j \epsilon_j \sin \zeta_j))$ ($2 \le B \le \log R$).

**Lemma 6.1 (Properties of height-indexed branches).** *Fix $m \ge 2$ and $\gamma \in [5, 9)$. There exist constants $C_m, C_m', R_0(m, \gamma) < \infty$ (depending only on $m, \gamma$) and $c_0, c_1 > 0$ such that for all integers $R \ge R_0(m, \gamma)$, all admissible lists $\mathcal{L}$ of length $m$, all $2 \le B \le \log R$, and all $Y_0 \in [0, Y + 1]$, setting $E_m := e^{3 q B} (\log(2R))^{3 m}$ and $b := b(\mathcal{L})$:*

*(a) (Holomorphy, symmetry, and growth.) Each $A_{S, Y_0}^{\mathcal{L}}$ is continuous on $S \times [-Y_0, Y_0]$, holomorphic on its interior (when $Y_0 > 0$), obeys $A_{S, Y_0}^{\mathcal{L}}(\bar z) = \overline{A_{S, Y_0}^{\mathcal{L}}(z)}$ and $A_{S_{\pi/4}^+, Y_0}^{\mathcal{L}}(z + \pi/2) = A_{S_{-\pi/4}^+, Y_0}^{\mathcal{L}}(z)$, and satisfies*
$$
|A_{S, Y_0}^{\mathcal{L}}(x + i y)| \le C_m E_m\, e^{b (2 Y_0 - |y|)} \qquad (x \in S,\; |y| \le Y_0).
$$
*In particular, $|A_{S, Y+1}^{\mathcal{L}}(x \pm i Y)| \le C_m e^{2b} E_m e^{b Y}$ and $|A_{S, Y+1}^{\mathcal{L}}(z)| \le C_m E_m e^{2 b (Y + 1)}$ on $S \times [-(Y+1), Y+1]$. Moreover, for $Y_0 = 0$, real $\theta \in S$, and $l \in \mathbb{R}^q$ with $v_j = l_j + \log(r_j |\sin \zeta_j|) \in [v_{\min}, v_{\max}]$, one has $|H_{S, 0}(u(l), d(l))| \le C_m (\log(2R))^{3m} e^{4 \sum_{j=1}^q |l_j|}$.*

*(b) (Polynomial matching, real overlaps, and imaginary-axis bound.) For any sector $S$, real $\theta \in S$, and $l \in [-\frac{1}{3}\log R, \frac{1}{3}\log R]^q$, put $X_i(\theta, l) := \sum_{j=1}^{2i - 2} r_j e^{l_j} e(\theta + \varphi_j) \in \mathbb{R}^2$. If $P : (\mathbb{C}^2)^m \to \mathbb{C}$ is a polynomial of total degree at most $2p$ obeying $|P(x/R) - \mathcal{Z}(\mathcal{L})^{-1} \langle \prod_{i=1}^m O_i(x_i) \rangle_{\beta_c}| \le \varepsilon_P$ for all $x \in (\mathbb{Z}^2)^m$ with $\max_i \|x_i - R X_i(\theta, l)\|_2 \le 4 q (p + 1)$, then*
$$
|H_{S, Y_0}(u(l), d(l)) - P(X(\theta, l))| \le C_m (\log(2R))^{2q} \varepsilon_P + C_m e^{-c_0 R^{1/8}}.
$$
*Consequently, for any two sectors $S, S'$, any $\theta \in S \cap S'$, and any $Y_0, Y_0' \in [0, Y + 1]$, $|A_{S, Y_0}^{\mathcal{L}}(\theta) - A_{S', Y_0'}^{\mathcal{L}}(\theta)| \le C_m e^{-c_0 R^{1/8}}$. Furthermore, for all $h \in [0, Y]$,*
$$
|A_{S_0^0, Y+1}^{\mathcal{L}}(i h)| \le C_m' E_m\, e^{b h},
$$
*and for all $z$ with $|\Re z - \pi/8| \le W_Y / 4$ and $|\Im z| \le Y$, $|A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(z) - A_{S_0^+, Y+1}^{\mathcal{L}}(z)| \le e^{-c_1 R^{1/32}}$ (and similarly for $S_0^+, S_{\pi/4}^+$ near $3\pi/8$, and for $|A_{S_0^0, Y+1}^{\mathcal{L}}(i h) - A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(i h)|$ on $0 \le h \le Y$).*

*(c) (Imaginary-axis splitting.) For every $h \in [0, Y]$ and every $1 \le s < m$,*
$$
\big|A_{S_0^0, Y+1}^{\mathcal{L}}(i h)\big|^2 \le A_{S_0^0, Y+1}^{\mathcal{L}_L}(i h)\, A_{S_0^0, Y+1}^{\mathcal{L}_R}(i h),
$$
*where both factors on the right are real and nonnegative, $\mathcal{L}_L$ (length $2s$) has slots $(1, \dots, s, s, \dots, 1)$ (carrying the same $z_i$ or $f_i$) and steps $(r_1, \varphi_1), \dots, (r_{2s-1}, \varphi_{2s-1}), (r_{2s-1}, -\varphi_{2s-1}), \dots, (r_1, -\varphi_1)$, and $\mathcal{L}_R$ (length $2(m - s)$) has slots $(m, \dots, s+1, s+1, \dots, m)$ and steps $(r_q, -\varphi_q), \dots, (r_{2s}, -\varphi_{2s}), (r_{2s}, \varphi_{2s}), \dots, (r_q, \varphi_q)$.*

*Proof.* (a) For fixed $v$, $a_i(v; Y_0)$ is constant and each $T^{u_j / \delta_\alpha - \cdot}$ is operator-norm holomorphic in $z$ with strictly positive real part on $S \times [-Y_0, Y_0]$; in $v$, the integrand is bounded and continuous outside finitely many coordinate hyperplanes (where $e^{v_j}/\delta_\alpha \in \mathbb{Z} + \frac{1}{2}$ or $\frac{1}{200} R e^{v_j - 2 Y_0} \in \mathbb{Z}$). Fubini and Morera give holomorphy and continuity. Reality $A(\bar z) = \overline{A(z)}$ follows from $J T^w J = T^{\bar w}$ and $J W_{a, y}^{[M_a]} J = W_{a, y}^{[M_a]}$ (Lemmas 2.3(b) and 2.5(a)), and quarter-turn symmetry follows from the unitary $\mathcal{H}_{v_{-\pi/4}, 0} \to \mathcal{H}_{v_{\pi/4}, 0}$ induced by the $\pi/2$ rotation in the $(x_1, x_2)$ plane fixing $x_3$.

Write $v_j = w_j + \log(r_j |\sin \zeta_j|)$, so $|\sin \zeta_j| \ge c e^{|y|}$ and $e^{v_j - 2 Y_0} \ge c e^{w_j + |y| - 2 Y_0}$. For each interior spin $i \in \{2, \dots, m - 1\}$, $R / a_i \le C \max(1, e^{2 Y_0 - |y| + |w_{2i - 2}| + |w_{2i - 1}|})$, so $g_\sigma(R)^{-1/2} \|W_{a_i, y_i + z_i e_3}^{[M_{a_i}]}\| \le C (\log(2R))^{1/2} e^{2 Y_0 - |y| + |w_{2i - 2}| + |w_{2i - 1}|}$. For an outer slot ($i = 1$ with $j = 1$, or $i = m$ with $j = q$), splitting off $a_{\mathrm{end}} := \lfloor \Re(u_j / \delta_\alpha) \rfloor - 1 \ge c R e^{w_j - |y|}$ and using $|y| \le 2 Y_0 - |y|$ (as $|y| \le Y_0$): if it is a spin, Proposition 1.3 gives $g_\sigma(R)^{-1/2} \|T^{u_j/\delta_\alpha - 2} \Phi_i\| \le C e^{|y| + |w_j|} \le C e^{2 Y_0 - |y| + |w_j|}$; if it is a smeared energy, Lemma 5.1(a) (with $K_0 = 1$ and $(\gamma - 1)/2 < 4$) gives $E_{\varepsilon, R}^{-1/2} \|T^{u_j/\delta_\alpha - 2} \Phi_i\| \le C e^{4(|y| + |w_j|)} \le C e^{4(2 Y_0 - |y|) + 4|w_j|}$. Multiplying all factors (each $w_j$ appears at most once, with coefficient at most $4$) and applying Lemma 4.1(c) gives $|H_{S, Y_0}(u, d)| \le C_m (\log(2R))^{q + m/2} e^{b(2 Y_0 - |y|) + 4 \sum_j |w_j|}$. Setting $Y_0 = y = 0$ (so $w_j = l_j$) gives the real bound on $H_{S, 0}$. By Lemma 5.2(a), since $3 - (1 + \pi/2) > 2/5$, $B \ge 2$, and $\cos(\pi/4) = 1/\sqrt{2} > 1/2$, we have $\frac{B}{\pi} e^{(1 + \pi/2) B} \le C e^{3 B}$ and hence $|W_j(v_j, z)| \le C e^{3B - \frac{1}{2}\cosh(w_j/2)}$; since $q + m/2 = \frac{5}{2} m - 2 \le 3m$, integrating over $w \in \mathbb{R}^q$ yields $|A_{S, Y_0}^{\mathcal{L}}(x + iy)| \le C_m E_m e^{b(2 Y_0 - |y|)}$.

(b) At real $\theta \in S$ and $|l_j| \le \frac{1}{3}\log R$, we have $u_j / \delta_\alpha \ge c R^{2/3}$ and $a_i \le \frac{1}{2}(u_j / \delta_\alpha)$ (since $Y_0 \ge 0$). On the polydisk $|w_j - u_j / \delta_\alpha| \le \frac{1}{4}(u_j / \delta_\alpha)$, every transfer exponent has real part at least $\frac{1}{4}(u_j / \delta_\alpha) \ge 4$, so using $\|T^w\| \le 1$, $\|W^{[M]}\| \le 1$, and $\|\Phi_1\|, \|\Phi_m\| \le 12$, we get $|H_{S, Y_0}(\delta_\alpha w, d)| \le 144 (3 + 2\log p)^q \mathcal{Z}(\mathcal{L})^{-1}$. By Proposition 1.3 and Theorem 1.4(a), $\mathcal{Z}(\mathcal{L})^{-1} \le C_m R^{5 + 3 m_\sigma / 4} \le C_m R^{5 + m}$. Since $p + 1 \le \frac{1}{8}(u_j / \delta_\alpha)$ for large $R$, telescoping the $q$ consecutive-node rules in $u_1/\delta_\alpha, \dots, u_q/\delta_\alpha$ (via degree-$2p$ Taylor polynomials as in Lemma 5.3) replaces $u_j / \delta_\alpha$ by integers $k_j$ at error $O_m((\log R)^{2q} R^{5 + m} 2^{-2p})$.

At each integer tuple $(k_1, \dots, k_q)$ and $n \in \mathbb{Z}^q$, replace $W_{a_i, y_i + z_i e_3}^{[M_{a_i}]}$ by the untruncated $W_{a_i, y_i + z_i e_3}$ successively from right to left ($i = m - 1, m - 2, \dots, 2$). At step $i$, the operators to the left are all contractions (with $\|\Phi_1\| \le 12$), and the operators to the right are already untruncated, so the vector to the right is $[D_i]$ where $D_i \in \mathcal{A}_{v_\alpha, 0}^{++}$ is a product of $m - 1 - i$ spins and one translate of $O_m$, hence a finite linear combination of spin monomials of size at most $d_0 := m + 1$ with coefficient $\ell^1$ norm at most $K_0 := 12$. By Lemma 2.5(b) with $m$ replaced by $R$ (for $R > m + 1$) and $s = 1$ (using $L_{a_i} \ge g_\sigma(R)$), $\|(W_{a_i} - W_{a_i}^{[M_{a_i}]})[D_i]\| \le 12 (2R + 2m + 2)^{m + 1} 2^{1 - R} g_\sigma(R)^{-m/2} \le C_m R^{2m + 2} 2^{-R}$. Multiplying by $\mathcal{Z}(\mathcal{L})^{-1}$ and summing over $i$ (and the interpolation weights over $k, n$) gives error $O_m((\log R)^{2q} R^{3m + 7} 2^{-R})$. With all $W_{a_i}$ untruncated, backward induction from $i = m$ to $i = 2$ shows that the right vector equals $[\prod_{i=2}^m O_i((\sum_{j=2}^{2i-2} k_j) v_\alpha + y_i)]$, while $\Theta_{v_\alpha, 0}(\tau_{(k_1 - 2) v_\alpha} O_1(2 v_\alpha)) = O_1(-k_1 v_\alpha)$; translating by $+k_1 v_\alpha$ yields $\langle \prod_{i=1}^m O_i(x_i) \rangle_{\beta_c}$ with $x_i := \sum_{j=1}^{2i-2} (k_j v_\alpha + n_j v_\alpha^\perp)$. Since $\|x_i - R X_i(\theta, l)\|_2 \le 2 q (p + 1) \sqrt{2} < 4 q (p + 1)$ and $P(x/R)$ has degree at most $2p$ in each $k_j, n_j$, replacing the correlator by $P(x/R)$ proves the first bound in (b).

For the real-overlap bound, change variables to $l \in \mathbb{R}^q$: outside $[-\frac{1}{3}\log R, \frac{1}{3}\log R]^q$, the tail is $O_m(R^{6 + m} e^{-\frac{1}{4} R^{1/6}}) \le C_m e^{-c_0 R^{1/8}}$ (since $\mu \alpha_l = 1/6 > 1/8$). Inside, choose $\mathcal{B} = (Q^{-1} e_1, Q^{-1}(e_1 + e_2))$ as in Lemma 5.3 so $b_r \cdot e(\theta + \varphi_j) \ge \cos(5\pi/16) > 1/2$, whence $|b_r \cdot (X_i - X_{i'})| \ge \frac{1}{2} R^{-1/3} =: a$ for all $i \ne i'$. Apply Lemma 4.2(a) to $F(x) := \mathcal{Z}(\mathcal{L})^{-1} \langle \prod_{i=1}^m O_i(x_i) \rangle_{\beta_c}$ with the crude cut bound $A := 144 \mathcal{Z}(\mathcal{L})^{-1} \le C_m R^{5 + m}$ (since $\|O_i\|_\infty \le 12$ for energies and $1$ for spins, and $O_i(x_i)$ sits within $b_r$-distance $1$ of $b_r \cdot x_i$); the polynomial $P_{R, p}$ gives $\varepsilon_P \le K_m A 2^{-p}$, yielding $|A_{S, Y_0}^{\mathcal{L}}(\theta) - A_{S', Y_0'}^{\mathcal{L}}(\theta)| \le C_m e^{-c_0 R^{1/8}}$.

Finally, apply Lemma 4.1(a) (with $h_1 = 1$ and $M = 2 C_m E_m e^{2 b (Y + 1)}$, so $\log M = O_m(\log R)$). Since $\lambda_Y \kappa < \lambda_H \kappa < 22/256$ and $\frac{1}{8} - \frac{22}{256} > \frac{1}{32}$, this yields the three seam bounds, and applied to $A_{S_0^0, Y+1}^{\mathcal{L}} - A_{S_0^0, h+1}^{\mathcal{L}}$ on $S_0^0 \times [0, h + 1]$ (for any $h \in [0, Y]$) it gives $|A_{S_0^0, Y+1}^{\mathcal{L}}(i h) - A_{S_0^0, h+1}^{\mathcal{L}}(i h)| \le e^{-c_1 R^{1/32}}$. Combining with $|A_{S_0^0, h+1}^{\mathcal{L}}(i h)| \le C_m E_m e^{b(h + 2)}$ from (a) (and $E_m \ge 1$) yields $|A_{S_0^0, Y+1}^{\mathcal{L}}(i h)| \le C_m' E_m e^{b h}$.

(c) Fix $z = i h$ on $S_0^0$ ($\alpha = 0$) and $1 \le s < m$. Apply the transverse-shift unitary $U_{-y_{\mathrm{aux}}}$ with $y_{\mathrm{aux}} := (\sum_{j=1}^{2s - 1} n_j) e_2$ (which commutes with $T^w$ and shifts $W_{a, y}^{[M_a]}$ to $W_{a, y - y_{\mathrm{aux}}}^{[M_a]}$ by Lemma 2.5(a)). Then $y_i - y_{\mathrm{aux}} = -(\sum_{j = 2i - 1}^{2s - 1} n_j) e_2$ for $i \le s$ and $y_i - y_{\mathrm{aux}} = (\sum_{j = 2s}^{2i - 2} n_j) e_2$ for $i \ge s + 1$. Moving the factors for $i = 2, \dots, s$ to the first slot of the inner product via $(T^w)^* = T^{\bar w}$ and $(W^{[M]})^* = W^{[M]}$, and noting $\mathcal{Z}(\mathcal{L})^2 = \mathcal{Z}(\mathcal{L}_L) \mathcal{Z}(\mathcal{L}_R)$, we obtain
$$
A_{S_0^0, Y+1}^{\mathcal{L}}(i h) = \int_{[v_{\min}, v_{\max}]^{2s - 1}} \int_{[v_{\min}, v_{\max}]^{q - 2s + 1}} \langle \xi_L(v_L), \xi_R(v_R) \rangle_{\mathcal{H}_{e_1, 0}}\, dv_R\, dv_L,
$$
where $\xi_L(v_L)$ carries $\mathcal{Z}(\mathcal{L}_L)^{-1/2} \prod_{j=1}^{2s-1} \overline{W_j(v_j, i h)}$ and $\xi_R(v_R)$ carries $\mathcal{Z}(\mathcal{L}_R)^{-1/2} \prod_{j=2s}^q W_j(v_j, i h)$. Because $\varphi_j' = -\varphi_j$ gives $\zeta_j' = -\overline{\zeta_j}$, $\epsilon_j' = -\epsilon_j$, $u_j' = \overline{u_j}$, $d_j' = -d_j$, $W_j' = \overline{W_j}$, while $c_p(-d; -n) = c_p(d; n)$ and $a_i(v; Y + 1)$ is symmetric in $(v_{2i - 2}, v_{2i - 1})$, the double integrals $\iint \langle \xi_L(v_L), \xi_L(v_L') \rangle$ and $\iint \langle \xi_R(v_R), \xi_R(v_R') \rangle$ equal $A_{S_0^0, Y+1}^{\mathcal{L}_L}(i h)$ and $A_{S_0^0, Y+1}^{\mathcal{L}_R}(i h)$, respectively. Approximating by Riemann sums on the compact boxes (the discontinuity sets are finite unions of coordinate hyperplanes, of measure zero) and applying Cauchy–Schwarz in $\mathcal{H}_{e_1, 0}$ gives (c). $\square$

### 6.2. Frequency elimination and the reference-ball rotation bound

**Lemma 6.2 (One angular period).** *Fix $m \ge 2$ and $\gamma \in [5, 9)$, and write $A_0 := A_{S_0^0, Y+1}^{\mathcal{L}}$, $A_- := A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}$ for an admissible list $\mathcal{L}$ of length $m$. There exist $C_m'', R_0(m, \gamma) < \infty$ such that for all $R \ge R_0(m, \gamma)$, all $2 \le B \le \log R$, and all $1 \le H \le Y / 2$:*
$$
|A_-(\theta) - A_-(0)| \le C_m'' \left(E_m e^{-2 Y} + e^{-4 H} \sup_{H - 1 \le h \le H} |A_0(i h)|\right) \qquad (|\theta| \le \pi / 16),
$$
*and for all $0 \le h \le H$,*
$$
|A_0(i h)| \le C_m'' \left(E_m + e^{-4(H - h)} \sup_{H - 1 \le t \le H} |A_0(i t)|\right).
$$

*Proof.* We follow [Hua26b, Lemma 6.6]. Apply the $2\cot(2(w - z))$ contour integral of Lemma 5.3, Step 4 (with $\sigma_s = 0$, arcs $J_1 = [-\pi/8, \pi/8]$ with $A_-$ and $J_2 = [\pi/8, 3\pi/8]$ with $A_{S_0^+, Y+1}^{\mathcal{L}}$). For any $z$ with $|\Re z| \le \pi/16$ and $|\Im z| \le Y / 2$, the horizontal distance to $\pm \pi/8$ is at least $\pi/16$. By Lemma 6.1(a)–(b), $|c_{\pm 4k}| \le C_m e^{2b} E_m e^{(b - 4k) Y}$ with $c_{-4k} = \overline{c_{4k}}$ and $c_0 \in \mathbb{R}$, and the vertical seam error is $O((1 + Y) e^{-c_1 R^{1/32}}) \le E_m e^{-2Y}$ for large $R$. Set $B_* := \lceil b / 2 \rceil \ge 1$. For $k \ge B_* + 1$, $4k \ge 2b + 4$, so $(b - 4k) Y + 4k (Y/2) \le -2Y - 2(k - B_* - 1) Y$. Summing the tail gives
$$
A_-(z) = \sum_{r = -B_*}^{B_*} c_{4r}\, e^{4 i r z} + O_m(E_m e^{-2Y}) \qquad (|\Re z| \le \pi/16,\; |\Im z| \le Y / 2).
$$
Evaluate at $z = i(H - t_\ell)$ for $t_\ell := \ell / (2 B_*) \in [0, 1]$, $\ell = 0, 1, \dots, 2 B_*$. Writing $x_r := c_{4r} e^{-4 r H}$, we have $\sum_{r = -B_*}^{B_*} (e^{4 t_\ell})^{r + B_*} x_r = e^{4 B_* t_\ell} A_-(i(H - t_\ell)) + O_m(E_m e^{-2Y})$. The $(2 B_* + 1) \times (2 B_* + 1)$ matrix $((e^{4 t_\ell})^{r + B_*})$ is Vandermonde with strictly distinct nodes $e^{4 t_\ell}$, hence invertible with inverse norm depending only on $B_*$. Since $|A_-(i t) - A_0(i t)| \le e^{-c_1 R^{1/32}} \le E_m e^{-2Y}$ by Lemma 6.1(b), putting $S_H := \sup_{H - 1 \le t \le H} |A_0(i t)|$, we get $|c_{-4r}| e^{4 r H} = |x_{-r}| \le C_m (S_H + E_m e^{-2Y})$ for every $1 \le r \le B_*$. By $c_{4r} = \overline{c_{-4r}}$, $|c_{\pm 4r}| \le C_m (S_H + E_m e^{-2Y}) e^{-4 r H}$. Hence, for $|\Re z| \le \pi/16$ and $|\Im z| \le H$,
$$
|A_-(z) - A_-(0)| \le \sum_{r = 1}^{B_*} 2 |c_{4r}| (e^{4 r |\Im z|} + 1) + C_m E_m e^{-2Y} \le C_m' \big(E_m e^{-2Y} + e^{-4(H - |\Im z|)} S_H\big).
$$
Setting $z = \theta$ gives the first bound; setting $z = i h$ and using $|A_-(0)| \le |A_0(0)| + e^{-c_1 R^{1/32}} \le C_m' E_m$ (Lemma 6.1(b) at $h = 0$) and $|A_0(i h) - A_-(i h)| \le e^{-c_1 R^{1/32}}$ gives the second. $\square$

Before proving the reference-ball estimate, we record the **outer-energy reflected-norm bound** used to verify the cut property of Lemma 4.2 whenever $\phi_\varepsilon$ lies at the outer end of a cut. Fix $v \in \mathcal{V}_{18}$ ($d_v = v \cdot v$), $h \in \mathbb{Z}$, $r \ge 0$, and $c_1 \in (0, 1]$. Suppose $x_\varepsilon \in \mathbb{Z}^3$ and $y_1, \dots, y_r \in \mathbb{Z}^3$ satisfy $v \cdot x_\varepsilon \le h - c_1 R$, $v \cdot x_\varepsilon + c_1 R \le v \cdot y_j \le h - c_1 R$ for all $j$, and $\|y_i - y_j\|_2 \ge c_1 R$ for $i \ne j$. We claim that in $\mathcal{H}_{v, h}$, for $\Psi := [\phi_\varepsilon(\vartheta_{v, h}(x_\varepsilon)) \prod_{j=1}^r \sigma_{\vartheta_{v, h}(y_j)}]$ and all $R \ge R_0(r, c_1)$,
$$
\|\Psi\|_{\mathcal{H}_{v, h}}^2 \le C_{r, \gamma, c_1}\, (\log(2R))^r\, E_{\varepsilon, R}\, g_\sigma(R)^r.
$$
Indeed, for $r = 0$, $\|\Psi\|^2 = G_\varepsilon(\frac{2(h - v \cdot x_\varepsilon)}{d_v} v) \le g_\varepsilon(h - v \cdot x_\varepsilon) \le C_{\gamma, c_1} E_{\varepsilon, R}$. For $r \ge 1$, put $m_y := \min_j v \cdot y_j$, $M' := \lfloor (h - (v \cdot x_\varepsilon + m_y)/2) / d_v \rfloor \ge 1$, and $h_0 := h - M' d_v$. For large $R$, $h_0 - v \cdot x_\varepsilon \ge \frac{1}{3} c_1 R \ge 4$ and $m_y - h_0 \ge \frac{1}{3} c_1 R$ (and $M' d_v = h - h_0 \ge c_1 R$). Put $S := \{y_1, \dots, y_r, \vartheta_{v, h}(y_1), \dots, \vartheta_{v, h}(y_r)\}$ ($s = 2r$ distinct sites, $\vartheta_{v, h}$-invariant, lying in $\{h_0 + \frac{1}{3} c_1 R \le x \cdot v \le h_0 + 2 M' d_v - \frac{1}{3} c_1 R\}$) and $D := \phi_\varepsilon(\vartheta_{v, h_0}(x_\varepsilon)) \in \mathcal{A}_{v, h_0}^{++}$ ($d_0 = 2$, $K_0 = 12$). Since $\vartheta_{v, h_0}(x_\varepsilon) + 2 M' v = \vartheta_{v, h}(x_\varepsilon)$, we have $\|\Psi\|_{\mathcal{H}_{v, h}}^2 = \langle [D], W_Q [D] \rangle_{\mathcal{H}_{v, h_0}}$ with $Q := \prod_{z \in S} \sigma_z$. In Lemma 2.5(b) at $m = R$: for $j = 0$ and $z' \ne z$ in $S$, $\|z' - z\|_2 \ge c_1 R$ (as $v \cdot (\vartheta_{v, h}(y_{i'}) - y_i) \ge 2 c_1 R$); for $j \ge 1$, $v \cdot (z' + 2 j M' v - z) \ge 2(j - 1) M' d_v + \frac{2}{3} c_1 R \ge \frac{2}{3} j c_1 R$, so $\|z' + 2 j M' v - z\|_\infty \ge \frac{1}{3} j c_1 R$. By Proposition 1.3, $L_R \le C'_{r, c_1} g_\sigma(R) \log(2R) =: L$ (taking $C'_{r, c_1} \ge 1$). Since $\|[D]\|_{\mathcal{H}_{v, h_0}}^2 \le g_\varepsilon(h_0 - v \cdot x_\varepsilon) \le C_{\gamma, c_1} E_{\varepsilon, R}$, Lemma 2.5(b) gives $\|\Psi\|^2 \le 2 L^r C_{\gamma, c_1} E_{\varepsilon, R} + 144 (4 r R + 4)^4 2^{1 - 2R} L^{r - 2} \mathbf{1}_{\{2 L^r < 1\}}$. Whenever $2 L^r < 1$, we have $g_\sigma(R) \le L < 1$, so $L^{r - 2} \le g_\sigma(R)^{-1}$ for all $r \ge 1$. Because $E_{\varepsilon, R} \ge g_\varepsilon(R) \ge c R^{-5}$ (Theorem 1.4(a)) and $g_\sigma(R) \ge c R^{-3/2}$ (Proposition 1.3), the second term is at most $C_r R^{11/2} 2^{-2R} \le E_{\varepsilon, R} g_\sigma(R)^r$ for $R \ge R_0(r, c_1)$, and is thus absorbed into the first. By the triangle inequality in $\mathcal{H}_{v, h}$, the same bound holds when $\phi_\varepsilon(x_\varepsilon)$ is replaced by $\sum_w f(w) \phi_\varepsilon(x_\varepsilon + w e_3)$ with $v \cdot e_3 = 0$ and $\sum_w |f(w)| \le 1$; and by replacing $v$ by $-v$ (or reflecting across $h$), it holds identically for an upper group with $\phi_\varepsilon$ at the highest $v$-height.

Now set $s_* := 2 \cos(\pi/32) \in (19/10, 2)$ and $r_{\mathrm{ref}} := 1/128$. For $n \ge 3$, $\nu \in \{1, 2\}$, and $2k = n - \nu$ ($k \ge 1$), work in the canonical ordering with $u_1 = 0$ (first energy):
- for $\nu = 1$ ($n = 2k + 1$): $X = (u_2, \dots, u_n) \in (\mathbb{R}^3)^{n - 1}$ (all spins), reference point $X_0 := (s_* e_1, 2 s_* e_1, \dots, 2k s_* e_1)$, and normalized lattice function $D_R(X) := E_{\varepsilon, R}^{-1/2} g_\sigma(R)^{-k} \langle \phi_\varepsilon(0) \prod_{j=2}^n \sigma_{\lfloor R u_j \rfloor} \rangle_{\beta_c}$;
- for $\nu = 2$ ($n = 2k + 2$): $X = (u_2, u_3, \dots, u_n) \in (\mathbb{R}^3)^{n - 1}$ ($u_2$ second energy, $u_3, \dots, u_n$ spins), reference point $X_0 := ((2k + 1) s_* e_1, s_* e_1, 2 s_* e_1, \dots, 2k s_* e_1)$, and $D_R(X) := E_{\varepsilon, R}^{-1} g_\sigma(R)^{-k} \langle \phi_\varepsilon(0) \phi_\varepsilon(\lfloor R u_2 \rfloor) \prod_{j=3}^n \sigma_{\lfloor R u_j \rfloor} \rangle_{\beta_c}$.

Let $R_{12}(\theta) \in SO(3)$ denote rotation by $\theta$ in the $(e_1, e_2)$ plane fixing $e_3$, acting diagonally on $(\mathbb{R}^3)^{n - 1}$.

**Lemma 6.3 (Reference-ball rotation estimate).** *Fix $n \ge 3$, $\nu \in \{1, 2\}$ with $2k = n - \nu$ ($k \ge 1$), and $\gamma \in [5, 9)$ ($\epsilon := 9 - \gamma \in (0, 4]$). Put $\alpha_0 := \epsilon \cdot 2^{-80 - 11 n}$. There exist $C = C(n, \gamma) < \infty$ and $R_0 = R_0(n, \gamma) \ge 4$ such that for all integers $R \ge R_0$, all $X \in (\mathbb{R}^3)^{n - 1}$ with $\|X - X_0\|_2 \le r_{\mathrm{ref}}$, and all $|\theta| \le \pi/16$,*
$$
|D_R(R_{12}(\theta) X) - D_R(X)| \le C\, R^{-\alpha_0}.
$$

*Proof.* *Step 1: Growth reduction below frequency $4$.* Set $N_s := 12 k$, $N_q := 6 k + 10$ (both even), and $E := e^{102 k B} (\log(2R))^{60 k}$ for $2 \le B \le \log R$. For every admissible list of length $m \le \max(N_s, N_q + 2)$, we have $q = 2(m - 1) \le \max(24 k - 2, 12 k + 22) \le 34 k$ (so $3 q \le 102 k$) and $3 m \le 54 k \le 60 k$, whence $E_m \le E$. Since $2k \le n - 1$, we also have $102 k \le 51 n$. Assume $R$ is large enough that $\min(4^{-2k} Y, 4^{1 - k} H_0) \ge 1$.

*Pure spins.* For even $m \in \{2, 4, \dots, N_s\}$ and $h \in [0, Y]$, let $M_m(h) := \max(E, \sup_{\mathcal{L} \in \Sigma_m} |A_{S_0^0, Y+1}^{\mathcal{L}}(i h)|)$. By Lemma 6.1(c) with $s = m/2 - 1$, $M_m(h)^2 \le M_{m - 2}(h) M_{m + 2}(h)$ for $4 \le m \le N_s - 2$. By Lemma 6.1(b), $M_2(h) \le C E e^{2h}$ and $M_{N_s}(h) \le C_k E e^{N_s h}$. Put $Y_m := 4^{-m/2} Y$. Applying Lemma 6.2 at $m = 2$ with $H = Y/2$ gives $M_2(h) \le C E$ for $0 \le h \le Y_2 = Y/4$ (since $e^{-4(H - h) + 2H} = e^{-2H + 4h} \le 1$). Inductively, for even $m = 4, 6, \dots, 4k$, given $M_{m - 2}(h) \le C_{k, m-2} E$ on $[0, Y_{m - 2}]$, log-convexity of $j \mapsto M_j(h)$ between $m - 2$ and $N_s$ (weight $t = \frac{2}{N_s - m + 2}$ at $N_s$) gives $M_m(h) \le C E \exp(\frac{2 N_s}{N_s - m + 2} h) \le C E e^{3 h}$ on $[0, Y_{m - 2}]$, since $\frac{24 k}{8 k + 2} < 3$. Lemma 6.2 with $H = Y_{m - 2} \le Y/4$ then gives $M_m(h) \le C_{k, m} E$ on $[0, Y_m]$ (as $e^{-4(H - h) + 3H} = e^{-H + 4h} \le 1$ for $h \le H/4$). Thus $M_{4k}(h) \le C_k E$ on $[0, 4^{-2k} Y]$.

*Energy pair anchor.* For any $\mathcal{L} \in \mathrm{E}\Sigma_0\mathrm{E}$ (length $2$, weights $f_1, f_2$), Lemma 6.1(c) at $s = 1$ gives $|A_{S_0^0, Y+1}^{\mathcal{L}}(i h)|^2 \le A_{S_0^0, Y+1}^{\mathcal{L}_L}(i h) A_{S_0^0, Y+1}^{\mathcal{L}_R}(i h)$, where $\mathcal{L}_L$ has equal weights $(f_1, f_1)$, equal step lengths $r_1$, and offsets $(\varphi_1, -\varphi_1)$. Since $m = 2$ has no interior spins, approximating $t^w$ uniformly on $[0, 1]$ by polynomials vanishing at $0$ shows that $E_{\varepsilon, R} A_{S_0^0, Y+1}^{\mathcal{L}_L}(i h)$ coincides with the branch $A_{S_0^0}(i h)$ of Lemma 5.3 for $K = G_{f_1}$ (with $\beta_0 = B$, $\mu = 1/2$, $\varphi = \pi/32$, $\eta = \pi/128$, $\alpha_l = 1/3$, $\beta_p = 1/8$, $\kappa = 1/256$, and $E_0 = C_\gamma E_{\varepsilon, R}$ by Lemma 5.1(a)). Hence Lemma 5.3(1) (noting $2\beta_0 + \pi B = (2 + \pi) B < 6 B \le 102 k B$) gives $Q_0(h) := \max(E, \sup_{\mathcal{L} \in \mathrm{E}\Sigma_0\mathrm{E}} |A_{S_0^0, Y+1}^{\mathcal{L}}(i h)|) \le C_\gamma E$ for all $h \in [0, H_0]$.

*One energy ($\nu = 1$).* Put $H_k := \min(H_0, 4^{-2k} Y) \le Y / 2$. For any $\mathcal{L} \in \mathrm{E}\Sigma_{2k}$, Lemma 6.1(c) at $s = 1$ gives $|A_{S_0^0, Y+1}^{\mathcal{L}}(i h)|^2 \le Q_0(h) M_{4k}(h) \le C_{k, \gamma} E^2$ on $[0, H_k]$. Lemma 6.2 at $H = H_k$ gives $|A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(\theta) - A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(0)| \le C_{k, \gamma} E e^{-4 H_k}$ for $|\theta| \le \pi/16$ (as $4 H_k \le 2 Y$).

*Two energies ($\nu = 2$).* For even $r \in \{0, 2, \dots, N_q\}$ and $h \in [0, H_0]$, let $Q_r(h) := \max(E, \sup_{\mathcal{L} \in \mathrm{E}\Sigma_r\mathrm{E}} |A_{S_0^0, Y+1}^{\mathcal{L}}(i h)|)$. By Lemma 6.1(c) at $s = r/2$ (splitting $(\varepsilon, \sigma^{r/2 - 1})$ from $(\sigma^{r/2 + 1}, \varepsilon)$), $Q_r(h)^2 \le Q_{r - 2}(h) Q_{r + 2}(h)$ for $2 \le r \le N_q - 2$. Also $Q_{N_q}(h) \le C_k E e^{(N_q + 8) h}$ by Lemma 6.1(b). Put $Z_r := 4^{-r/2} H_0$. Inductively, for even $r = 2, 4, \dots, 2k$, given $Q_{r - 2}(h) \le C_{k, r-2} E$ on $[0, Z_{r - 2}]$, log-convexity between $r - 2$ and $N_q$ gives $Q_r(h) \le C E e^{3 h}$ on $[0, Z_{r - 2}]$, because $\frac{2(N_q + 8)}{N_q - r + 2} \le \frac{2(6k + 18)}{4k + 12} = 3$. Lemma 6.2 at $H = Z_{r - 2} \le H_0 \le Y/2$ gives $Q_r(h) \le C_{k, r} E$ on $[0, Z_r]$, and at $r = 2k$ gives $|A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(\theta) - A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(0)| \le C_{k, \gamma} E e^{-Z_{2k - 2}} = C_{k, \gamma} E e^{-4^{1 - k} H_0}$ for $|\theta| \le \pi/16$.

In both cases $\nu \in \{1, 2\}$, setting $\sigma_n := \frac{\epsilon}{2048 \cdot 4^n}$, we have $4 H_k \ge \sigma_n \log R$ (when $\nu = 1$, $2k = n - 1$, $\epsilon \le 4$) and $4^{1 - k} H_0 \ge \sigma_n \log R$ (when $\nu = 2$, $2k = n - 2$), so $|A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(\theta) - A_{S_{-\pi/4}^+, Y+1}^{\mathcal{L}}(0)| \le C_{n, \gamma} E R^{-\sigma_n}$ for all $|\theta| \le \pi/16$.

*Step 2: Removing $\psi_{B, B, 1/2}$ on the reference ball.* Let $X \in (\mathbb{R}^3)^{n - 1}$ satisfy $\|X - X_0\|_2 \le r_{\mathrm{ref}} = 1/128$. List the $n$ points in slot order $p_1, \dots, p_n$ (so $p_1 = 0$, $p_2, \dots, p_{2k+1}$ are the spins, and if $\nu = 2$, $p_n = u_2$). Each planar displacement $(p_{i+1} - p_i)' = (s_* + \Delta_1, \Delta_2)$ has $|\Delta_1|, |\Delta_2| \le 2 r_{\mathrm{ref}} = 1/64$, so it equals $r_{2i - 1} e(-\varphi) + r_{2i} e(+\varphi)$ with $r_{2i - 1} = 1 + \frac{\Delta_1}{2\cos\varphi} - \frac{\Delta_2}{2\sin\varphi}$ and $r_{2i} = 1 + \frac{\Delta_1}{2\cos\varphi} + \frac{\Delta_2}{2\sin\varphi}$. Since $\sin(\pi/32) > 1/11$ and $2\cos(\pi/32) > 19/10$, we have $r_j \in [1/2, 3/2]$ for all $1 \le j \le q := 2(n - 1)$. Take spin third coordinates $z_i := \lfloor R p_{i, 3} \rfloor$ and arbitrary real energy weights $f_1$ (and $f_n$ if $\nu = 2$) with $|f_i(w)| \le R^{-1} \mathbf{1}_{\{|w| \le R/8\}}$.

Fix $|\theta| \le \pi/16$ and write $S := S_{-\pi/4}^+$. By Lemma 6.1(b), $|A_{S, Y+1}^{\mathcal{L}}(\theta) - A_{S, 0}^{\mathcal{L}}(\theta)| \le C_n e^{-c_0 R^{1/8}}$. At $X(\theta, 0) = (R_{12}(\theta) p_i')_{i=1}^n$, choose $\mathcal{B} = (e_1, e_1 + e_2)$ if $\theta \ge 0$ and $\mathcal{B} = (e_1, e_1 - e_2)$ if $\theta < 0$; then $b_r \cdot e(\theta \pm \varphi) \ge \cos(5\pi/16) > 1/2$, so $b_r \cdot (X_j(\theta, 0) - X_i(\theta, 0)) \ge 1/2$ for all $1 \le i < j \le n$ and $r \in \{1, 2\}$. Apply Lemma 4.2(a) ($d = 2$, $k' = n$, $a = 1/2$) to $F_f(x) := \mathcal{Z}(\mathcal{L})^{-1} \langle \prod_{i=1}^n O_i(x_i) \rangle_{\beta_c}$ around $X(\theta, 0)$: on $\max_i \|Y_i/R - X_i(\theta, 0)\|_2 \le 1/8$, every pair keeps $b_r$-gap at least $(1/2 - 2\sqrt{2}/8) R > R / 8$, so slot $1$ is strictly lowest and (if $\nu = 2$) slot $n$ is strictly highest in both $b_1$ and $b_2$. By the outer-energy reflected-norm bound above (and Wick domination for any pure-spin side), the cut property holds with $A = C_{n, \gamma} (\log(2R))^k$ (including $|F_f(Y)| \le A$ by cutting between $\{1\}$ and $\{2, \dots, n\}$). Thus Lemma 4.2(a) yields a polynomial $P_{R, p}$ of total degree at most $p$ bounded by $3 K_n A$ on $\max_i \|z_i - X_i(\theta, 0)\|_2 < s_b / 2 = (2 \cdot 10^6 n^3)^{-1}$, with mesh error $K_n A 2^{-p}$.

Put $l_0 := (2 \cdot 10^7 n^4)^{-1}$. For $l \in ([-l_0, l_0] \times [-l_0/4, l_0/4])^q$, $|l_j| \le \frac{5}{4} l_0 < 1/2$, so $|e^{l_j} - 1| \le 2 |l_j| \le \frac{5}{2} l_0$ and $\|X_i(\theta, l) - X_i(\theta, 0)\|_2 \le 2 n \cdot \frac{3}{2} \cdot \frac{5}{2} l_0 \le 8 n l_0 = \frac{4}{10^7 n^3} < \frac{s_b}{2}$ (with room for $4 q (p + 1)/R$ for large $R$). Change variables to $l$ in $A_{S, 0}^{\mathcal{L}}(\theta)$. Outside $[-l_0, l_0]^q$, Lemma 6.1(a) and Lemma 5.2(a) (using $\cosh(l_j/2) - 1 \ge l_0^2 / 8$ for $|l_j| > l_0$ and $B \ge 2$) bound the tail by $C_n (\log(2R))^{3n + q} e^{-B l_0^2 / 16}$. Inside $[-l_0, l_0]^q$, replace $H_{S, 0}(u(l), d(l))$ by $P_{R, p}(X(\theta, l))$ via Lemma 6.1(b) (error $O_n(e^{-c R^{1/8}})$), and apply Lemma 5.2(c) successively in $l_1, \dots, l_q$ (each remaining integral has $\int |\psi_{B, B, 1/2}| \le C B \le C \log R$), obtaining $|A_{S, 0}^{\mathcal{L}}(\theta) - P_{R, p}(X(\theta, 0))| \le C_{n, \gamma} (\log(2R))^{5n} (e^{-B l_0^2 / 16} + R^{-1})$. By Cauchy's estimate on $P_{R, p}$, $|P_{R, p}(X(\theta, 0)) - F_f(\lfloor R X(\theta, 0) \rfloor)| \le C_{n, \gamma} (\log(2R))^k R^{-1}$.

Set $B := \frac{\sigma_n}{102 n} \log R$ (so $2 \le B \le \log R$ for large $R$). Then $102 k B \le 51 n B = \frac{1}{2} \sigma_n \log R$, and since $l_0^2 / 16 = (6.4 \cdot 10^{15} n^8)^{-1} > (10^{16} n^8)^{-1}$ and $2048 \cdot 102 \cdot 10^{16} < 10^{22}$, we have $B l_0^2 / 16 \ge \alpha_1 \log R$ where $\alpha_1 := \frac{\epsilon}{10^{22} n^9 4^n} < \frac{1}{2}\sigma_n$. Combining Step 1 and Step 2 gives, uniformly in the energy weights $f_i$,
$$
\big|F_f(\lfloor R X(\theta, 0) \rfloor) - F_f(\lfloor R X(0, 0) \rfloor)\big| \le C_{n, \gamma} (\log(2R))^{60 k}\, R^{-\alpha_1}.
$$

*Step 3: Inverting the $x_3$-smearing.* Fix a real even $\chi \in C_c^\infty((-1/8, 1/8))$ with $0 \le \chi \le 1$ and $\chi = 1$ on $[-1/16, 1/16]$. Set $\nu_k := \alpha_1 / 4$ and $j := \lceil 12 / \alpha_1 \rceil + 2$. For $k_3 \in [-\pi, \pi]$, write $R^{-1} \chi(w/R) e^{i k_3 w} = f_c(w) + i f_s(w)$ with $f_c, f_s$ real and obeying $|f_c(w)|, |f_s(w)| \le R^{-1} \mathbf{1}_{\{|w| \le R/8\}}$. Note that for every $|\theta| \le \pi/16$, each rotated step $R_{12}(\theta)(p_{i+1} - p_i)'$ has first coordinate at least $\frac{19}{10}\cos(\pi/16) - \frac{2}{128} > \frac{3}{2}$ and second coordinate of modulus at most $2\sin(\pi/16) + \frac{2}{128} < \frac{3}{10}$ times its first coordinate (checked in `verify.py`). Thus, for all $w_1, w_2 \in [-R/8, R/8] \cap \mathbb{Z}$ and all $1 \le i < i' \le n$, the lattice points $q_i$ (with $q_1 = (0, 0, w_1)$, $q_i = (\lfloor R X_i(\theta, 0) \rfloor, z_i)$ for spins, and $q_n = (\lfloor R X_n(\theta, 0) \rfloor, w_2)$ if $\nu = 2$) satisfy $b_r \cdot (q_{i'} - q_i) \ge \frac{1}{2} R$ for all $b_r \in \{e_1, e_1 + e_2, e_1 + e_3\}$ and $\|q_{i'} - q_i\|_2 \ge \frac{1}{2} R$ (for large $R$; moreover, since $\operatorname{supp} \chi$ is a compact subset of $(-1/8, 1/8)$, every $j$-step forward-difference stencil meeting $\operatorname{supp} \chi(\cdot / R)$ stays inside $[-R/8, R/8]$ for large $R$).

- If $\nu = 1$: set $\widehat F_\theta(k_3) := F_{f_c}(\lfloor R X(\theta, 0) \rfloor) + i F_{f_s}(\lfloor R X(\theta, 0) \rfloor)$, so $D_R(R_{12}(\theta) X) = R \int_{-\pi}^\pi \widehat F_\theta(k_3)\, \frac{dk_3}{2\pi}$ (as $\chi(0) = 1$). On $|k_3| \le R^{\nu_k - 1}$, Step 2 gives $O_{n, \gamma}((\log R)^{60 k} R^{\nu_k - \alpha_1})$. On $|k_3| > R^{\nu_k - 1}$, by translation invariance shifting $w_1$ shifts all spin coordinates by $-w_1 e_3$; applying Lemma 4.3 (with $b = e_1$, $a_0 = 1/2$) and Cauchy's estimate gives $b$-th forward differences in $w_1$ bounded by $C_b R^{-b}$ ($0 \le b \le j$). Summing by parts $j$ times gives $|\widehat F_\theta(k_3)| \le C_j (R |k_3|)^{-j}$, whose integral times $R$ is $O_j(R^{-(j - 1)\nu_k}) = O_j(R^{-3})$.
- If $\nu = 2$: put $w_0 := \lfloor R u_{2, 3} \rfloor$ (so $|w_0| \le R / 16$ and $\chi(w_0 / R) = 1$ for large $R$, as $|u_{2, 3}| \le 1/128$). Expanding $e^{i k_3 w_1} e^{i k_3' w_2}$ into four real cosine/sine products defines $\widehat F_\theta(k_3, k_3')$ with $D_R(R_{12}(\theta) X) = R^2 \iint_{[-\pi, \pi]^2} \widehat F_\theta(k_3, k_3') e^{-i k_3' w_0}\, \frac{dk_3\, dk_3'}{(2\pi)^2}$. On $\max(|k_3|, |k_3'|) \le R^{\nu_k - 1}$, Step 2 gives $O_{n, \gamma}((\log R)^{60 k} R^{2\nu_k - \alpha_1}) = O_{n, \gamma}((\log R)^{60 k} R^{-\alpha_1 / 2})$. On $\max(|k_3|, |k_3'|) > R^{\nu_k - 1}$, applying Lemma 4.2(b) ($k' = n$, $\mathcal{B} = (e_1, e_1 + e_2, e_1 + e_3)$, $a = 1/2$) with the outer-energy reflected-norm bound ($A = C_{n, \gamma} (\log(2R))^k$, since on $\max_i \|Y_i / R - q_i / R\|_2 \le 1/16$ every $b_r$-gap between $q_1$ or $q_n$ and the spins remains at least $(1/2 - 2\sqrt{2}/16) R > R / 4$) and summing by parts $j$ times in the variable of larger frequency gives $|\widehat F_\theta(k_3, k_3')| \le C_j (\log(2R))^k (R \max(|k_3|, |k_3'|))^{-j}$. Integrating and multiplying by $R^2$ gives $O_j((\log R)^k R^{1 - (j - 1)\nu_k}) = O_j((\log R)^k R^{-2})$.

Since $10^{23} < 2^{80}$ and $n^9 4^n \le 2^{11 n}$ (as $n \le 2^n$), we have $\alpha_0 = \epsilon \cdot 2^{-80 - 11 n} < \alpha_1 / 10 < \alpha_1 / 2$, which absorbs $(\log(2R))^{60 k}$ for $R \ge R_0(n, \gamma)$. $\square$

### 6.3. $B_3$ mirror geometry, explicit paths, and proofs of Theorem 1.6 and Corollary 1.7

**Lemma 6.4 (Quantitative $B_3$ separation and covering).**

*(a) (Weyl-chamber pair separation.) Let $u, v \in S^2$ satisfy $u \cdot v \ge -\frac{1}{\sqrt{3}} + \eta$ for some $\eta > 0$. Setting $\delta := \min(\eta / 12, 1/12)$, there exists $b \in \mathcal{V}_{18}$ such that $b \cdot u \ge \delta$ and $b \cdot v \ge \delta$.*

*(b) (Single-normal covering.) For every $w \in S^2$, there exists $b \in \mathcal{V}_{18}$ such that $w \cdot (b / \|b\|_2) \ge \sqrt{2/3}$. Consequently, if $u \in S^2$ satisfies $u \cdot w \ge \frac{1}{\sqrt{3}} + \eta$ ($\eta > 0$), then $b \cdot u \ge \eta / 2$.*

*(c) (Unimodular triple covering.) For every $w \in S^2$, there exists a standard unimodular mirror basis $\mathcal{B} = (b_1, b_2, b_3)$ of $\mathbb{Z}^3$ such that $w \cdot (b_r / \|b_r\|_2) \ge 1/2$ for all $r \in \{1, 2, 3\}$. Consequently, if $u \in S^2$ satisfies $u \cdot w \ge \frac{\sqrt{3}}{2} + \eta$ ($\eta > 0$), then $b_r \cdot u \ge \eta / 2$ for all $r \in \{1, 2, 3\}$.*

*Proof.* (a) By $O_h$-invariance of $\mathcal{V}_{18}$, assume $u_1 \ge u_2 \ge u_3 \ge 0$, and put $w := -v \in S^2$. Suppose for contradiction that $\min(b \cdot u, b \cdot v) < \delta$ for every $b \in \mathcal{V}_{18}$; thus whenever $b \in \mathcal{V}_{18}$ obeys $b \cdot u \ge \delta$, we have $b \cdot w > -\delta$. Write $u = \alpha_1 r^{(1)} + \alpha_2 r^{(2)} + \alpha_3 r^{(3)}$ with $r^{(1)} = (1, 0, 0)$, $r^{(2)} = (1, 1, 0)$, $r^{(3)} = (1, 1, 1)$, and $\alpha_1 := u_1 - u_2 \ge 0$, $\alpha_2 := u_2 - u_3 \ge 0$, $\alpha_3 := u_3 \ge 0$. Note $\alpha_1 + \alpha_2 + \alpha_3 = u_1 \le 1$, and by the triangle inequality $\sum_{j=1}^3 \sqrt{j}\, \alpha_j \ge \|u\|_2 = 1$. Also, for any $x > -\delta$, putting $t := x + \delta > 0$, we have $x^2 \le t^2 + \delta^2$ (if $x \ge 0$, $x^2 \le t^2$; if $-\delta < x < 0$, $x^2 < \delta^2$), and since $\delta \le 1/12$, $(1 - \delta)^2 \le 1 - 3\delta^2$.
- If $\alpha_1 \ge \delta$, then $e_1, e_1 \pm e_2, e_1 \pm e_3$ all have inner product at least $\delta$ with $u$, so $w_1 > -\delta$ and $w_1 + \delta > \max(|w_2|, |w_3|)$. Thus $1 = w_1^2 + w_2^2 + w_3^2 \le 3(w_1 + \delta)^2 + \delta^2$, giving $w_1 + \delta \ge \sqrt{(1 - \delta^2)/3} \ge (1 - \delta)/\sqrt{3}$, so $r^{(1)} \cdot w = w_1 \ge \frac{1}{\sqrt{3}} - 2\delta$.
- If $\alpha_2 \ge \delta$, then $e_1, e_2, e_1 \pm e_3, e_2 \pm e_3$ all have inner product at least $\delta$ with $u$, so $t_1 := w_1 + \delta > |w_3|$ and $t_2 := w_2 + \delta > |w_3|$. Thus $(t_1 + t_2)^2 = t_1^2 + t_2^2 + 2 t_1 t_2 \ge (w_1^2 - \delta^2) + (w_2^2 - \delta^2) + 2 w_3^2 \ge 1 - 2\delta^2 \ge (1 - \delta)^2$, so $r^{(2)} \cdot w = w_1 + w_2 \ge 1 - 3\delta \ge \sqrt{2/3} - 3\delta$.
- If $\alpha_3 \ge \delta$, then $e_1, e_2, e_3$ all have inner product at least $\delta$ with $u$, so $t_i := w_i + \delta > 0$ ($i = 1, 2, 3$) and $(t_1 + t_2 + t_3)^2 \ge t_1^2 + t_2^2 + t_3^2 \ge 1 - 3\delta^2 \ge (1 - \delta)^2$, giving $r^{(3)} \cdot w \ge 1 - 4\delta = \sqrt{3/3} - 4\delta$.
- For any $j \in \{1, 2, 3\}$ with $\alpha_j < \delta$, $\alpha_j (r^{(j)} \cdot w - \sqrt{j/3}) \ge -\delta (\sqrt{j} + \sqrt{j/3})$.

Summing over $j = 1, 2, 3$ yields
$$
u \cdot w \ge \frac{1}{\sqrt{3}} \sum_{j=1}^3 \sqrt{j}\, \alpha_j - 4\delta (\alpha_1 + \alpha_2 + \alpha_3) - \delta \sum_{j=1}^3 \big(\sqrt{j} + \sqrt{j/3}\big) > \frac{1}{\sqrt{3}} - 12\delta \ge \frac{1}{\sqrt{3}} - \eta,
$$
since $4 + \sum_{j=1}^3 (\sqrt{j} + \sqrt{j/3}) < 11 < 12$ (checked in `verify.py`). This contradicts $u \cdot v = -u \cdot w \ge -\frac{1}{\sqrt{3}} + \eta$.

(b) Choose a permutation $\pi$ and signs $s_i \in \{-1, 1\}$ so that $t_i := s_i w_{\pi(i)} = |w_{\pi(i)}|$ satisfy $t_1 \ge t_2 \ge t_3 \ge 0$ (hence $t_1 \ge 1/\sqrt{3}$). Set $b_1 := s_1 e_{\pi(1)}$, $b_2 := s_1 e_{\pi(1)} + s_2 e_{\pi(2)}$, and $b_3 := s_1 e_{\pi(1)} + s_3 e_{\pi(3)}$. If $t_1 \ge \sqrt{2/3}$, take $b = b_1$. If $t_1 \in [1/\sqrt{3}, \sqrt{2/3})$, then $2 t_2^2 \ge t_2^2 + t_3^2 = 1 - t_1^2$, so $t_1 + t_2 \ge f(t_1) := t_1 + \sqrt{(1 - t_1^2)/2}$. Because $f$ is concave on $[1/\sqrt{3}, \sqrt{2/3}]$ (as $f''(t) = -(2(1 - t^2)^3)^{-1/2} < 0$), $f(t_1) \ge \min(f(1/\sqrt{3}), f(\sqrt{2/3})) = \min(2/\sqrt{3}, \sqrt{3/2}) = 2/\sqrt{3}$, so $w \cdot (b_2 / \sqrt{2}) = (t_1 + t_2)/\sqrt{2} \ge \sqrt{2/3}$. For the second assertion, decomposing $u$ and $\hat b := b / \|b\|_2$ orthogonally to $w$ gives
$$
u \cdot \hat b \ge (u \cdot w)(\hat b \cdot w) - \sqrt{1 - (u \cdot w)^2}\sqrt{1 - (\hat b \cdot w)^2} \ge \left(\frac{1}{\sqrt{3}} + \eta\right)\sqrt{\frac{2}{3}} - \sqrt{\frac{2}{3}}\,\frac{1}{\sqrt{3}} = \sqrt{\frac{2}{3}}\,\eta > \frac{\eta}{2},
$$
and $b \cdot u = \|b\|_2 (u \cdot \hat b) \ge u \cdot \hat b$.

(c) With the same $(b_1, b_2, b_3)$, we have $w \cdot \hat b_1 = t_1 \ge 1/\sqrt{3} > 1/2$, and since $t_1 \ge t_2 \ge t_3 \ge 0$, $2(t_1 + t_3)^2 \ge 2 t_1^2 + t_3^2 \ge t_1^2 + t_2^2 + t_3^2 = 1$, so $w \cdot \hat b_2 \ge w \cdot \hat b_3 = (t_1 + t_3)/\sqrt{2} \ge 1/2$. If $u \cdot w \ge \frac{\sqrt{3}}{2} + \eta$, the same orthogonal decomposition gives $b_r \cdot u \ge u \cdot \hat b_r \ge (\frac{\sqrt{3}}{2} + \eta)\frac{1}{2} - \frac{1}{2}\frac{\sqrt{3}}{2} = \frac{\eta}{2}$. $\square$

For $n \ge 3$, $\nu \in \{1, 2\}$, $c_0' \in (0, 1]$, and $\eta' \in (0, 1/10]$, let $\mathcal{U}(n, \nu; c_0', \eta') \subset (\mathbb{R}^3)^{n - 1}$ denote the set of all $X = (u_2, \dots, u_n)$ such that $(0, u_2, \dots, u_n)$ has pairwise Euclidean separations at least $c_0'$ and obeys the applicable condition (i), (ii), or (iii) of Theorem 1.6(b) with margin $\eta'$ (with $i_1 = 1$, and $i_2 = 2$ when $\nu = 2$). Note that $\mathcal{U}(n, \nu; c_0', \eta')$ is $O(3)$-invariant and contains $X_0$ (since $s_* > 19/10 > 1 \ge c_0'$ and $\frac{\sqrt{3}}{2} + \frac{1}{10} < 1$).

**Lemma 6.5 (Explicit collision-free paths).** *Let $c_0' \in (0, 1]$, $C_0' \ge 1$, $\eta' \in (0, 1/10]$, and $X \in \mathcal{U}(n, \nu; c_0', \eta')$ with $\max_{2 \le i \le n} \|u_i\|_2 \le 2 C_0'$. After possibly permuting the spin coordinates of $X$, there exists a continuous piecewise-$C^1$ path $\Gamma : [0, 1] \to \mathcal{U}(n, \nu; c_0', \eta')$ from $\Gamma(0) = X_0$ to $\Gamma(1) = X$ of Euclidean arc length (in $\mathbb{R}^{3(n - 1)}$) at most $100 n^2 (C_0' + n)$.*

*Proof.* We construct the reverse path from $X$ to $X_0$ and bound its length in the norm $\|Y\|_{\max} := \max_{2 \le i \le n} \|Y_i\|_2$ by $100 n (C_0' + n)$; since $\|Y\|_2 \le \sqrt{n}\, \|Y\|_{\max} \le n \|Y\|_{\max}$, this gives the claim. Observe that whenever $0 < \|p\|_2 \le t$ and $\hat q \in S^2$, $\frac{d}{dt} \|t \hat q - p\|_2^2 = 2(t - p \cdot \hat q) \ge 0$, so pushing a point radially outward past all points of smaller or equal radius never decreases its distance to them.

*Case (i): $\nu = 1, n = 3$.* Swap $u_2, u_3$ if needed so $r_2 := \|u_2\|_2 \le r_3 := \|u_3\|_2 \le 2 C_0'$. Rotate $X$ in $SO(3)$ (angle $\le \pi$) to send $u_2$ to $r_2 e_1$, then rotate about $e_1$ (angle $\le \pi$) so $u_3 = (r_3 \cos \psi, r_3 \sin \psi, 0)$ with $\psi \in [0, \pi]$ and $\cos \psi \ge -1/\sqrt{3} + \eta'$ (combined $\|\cdot\|_{\max}$-length $\le 4\pi C_0'$). Next increase $r_3$ linearly to $R_3 := \max(r_3, r_2 + c_0', 2 s_*) \le 2 C_0' + 4$ (length $\le 2 C_0' + 4$; $\|u_3 - u_2\|_2$ is nondecreasing, $\psi$ fixed). Next decrease $\psi$ linearly to $0$ (length $\le \pi(2 C_0' + 4)$; $\|u_3 - u_2\|_2 \ge R_3 - r_2 \ge c_0'$ and $\cos \psi$ increases). Finally interpolate $(r_2, R_3)$ linearly to $(s_*, 2 s_*)$ (length $\le 2 C_0' + 4$; by convexity $r_2(t) \ge c_0'$ and $R_3(t) - r_2(t) \ge c_0'$). The total $\|\cdot\|_{\max}$-length is at most $(3\pi + 2)(2 C_0' + 4) \le 40(C_0' + 3) \le 100 n (C_0' + n)$.

*Case (ii): $\nu = 1, n = 2k + 1 \ge 5$.* First permute the spins of $X$ so that $c_0' \le r_2 \le r_3 \le \dots \le r_n \le 2 C_0'$ ($r_j := \|u_j\|_2$). Let $w \in S^2$ be a cone axis for $X$, and rotate $X$ in $SO(3)$ (angle $\le \pi$, preserving all $r_j$) to map $w$ to $e_1$ (length $\le 2\pi C_0'$). Successively for $j = n, n - 1, \dots, 2$, push $u_j$ radially outward (fixing $u_j / \|u_j\|_2$) to radius $R_j := 2 C_0' + (j - 1) s_* \le 2(C_0' + n)$: distances to $u_i$ ($i < j$) are nondecreasing, distances to $u_i$ ($i > j$) are at least $R_i - R_j \ge s_* > c_0'$, and the cone angle is unchanged (total length $\le (n - 1) \cdot 2(C_0' + n) \le 2 n (C_0' + n)$). Next rotate every $u_j$ simultaneously along its great-circle meridian on the sphere of radius $R_j$ to $R_j e_1$ (angle $\le \pi/2$, length $\le \pi(C_0' + n)$; $\|u_j - u_i\|_2 \ge |R_j - R_i| \ge s_* > c_0'$ and $u_j \cdot e_1 / R_j$ increases to $1$). Finally translate all $u_j$ simultaneously by $-2 C_0' e_1$ to $(j - 1) s_* e_1$ (length $2 C_0'$). Total length: at most $(2n + 3\pi + 2)(C_0' + n) \le 100 n (C_0' + n)$.

*Case (iii): $\nu = 2, n = 2k + 2 \ge 4$.* First permute the spins $u_3, \dots, u_n$ of $X$ by nondecreasing norm. Rotate $X$ in $SO(3)$ (angle $\le \pi$) to map $w$ to $e_1$ (length $\le 2\pi C_0'$). Note $u_{2, 1} = (u_2 - u_3) \cdot e_1 + u_3 \cdot e_1 > 0$ and $\|u_{2, \perp}\|_2 \le 2 C_0'$, where $u_{2, \perp} := (0, u_{2, 2}, u_{2, 3})$. First move $u_2$ linearly to $u_2 + T e_1$ with $T := 20(C_0' + n)$ (length $T$): increasing $u_{2, 1} > 0$ increases $\|u_2\|_2 \ge c_0'$, and for each $j \ge 3$, increasing $(u_2 - u_j)_1 > 0$ increases both $\|u_2 - u_j\|_2$ and $(u_2 - u_j)_1 / \|u_2 - u_j\|_2$. Now $20(C_0' + n) < u_{2, 1} \le 22(C_0' + n)$. Next apply the three spin moves of Case (ii) to $u_3, \dots, u_n$ (pushing to $R_j = 2 C_0' + (j - 2) s_* \le 2(C_0' + n)$, rotating to $R_j e_1$, and shifting to $(j - 2) s_* e_1$; length $\le (2n + \pi + 2)(C_0' + n)$). Throughout these moves, $\|u_2\|_2 \ge u_{2, 1} > c_0'$ and every spin satisfies $\|u_j\|_2 \le 2(C_0' + n)$, so $u_{2, 1} - u_{j, 1} \ge 18(C_0' + n) > c_0'$ and $\|u_{2, \perp} - u_{j, \perp}\|_2 \le 4(C_0' + n)$, whence $(u_2 - u_j)_1 / \|u_2 - u_j\|_2 \ge 18 / \sqrt{18^2 + 4^2} > \frac{\sqrt{3}}{2} + \frac{1}{10} \ge \frac{\sqrt{3}}{2} + \eta'$ (checked in `verify.py`). Finally, shrink $u_{2, \perp}$ linearly to $0$ (length $\le 2 C_0'$, keeping $\|u_2\|_2 \ge u_{2, 1} > c_0'$ and the same cone bound), then decrease $u_{2, 1}$ linearly to $(2k + 1) s_* < 2n < 20(C_0' + n)$ (length $\le 22(C_0' + n)$; since all spins sit on $[s_*, 2k s_*] e_1$, $\|u_2\|_2 = u_{2, 1} > c_0'$, $u_{2, 1} - u_{j, 1} \ge s_* > c_0'$, and the cosine is $1$). Total length: at most $(2n + 3\pi + 46)(C_0' + n) \le 100 n (C_0' + n)$. $\square$

*Proof of Theorem 1.6.* (a) Under $\sigma \mapsto -\sigma$, $\phi_\sigma(x) \mapsto -\phi_\sigma(x)$ and $\phi_\varepsilon(x) \mapsto +\phi_\varepsilon(x)$, while $\langle \cdot \rangle_{\beta_c}$ is invariant. Hence any product with an odd number of $\sigma$ labels has expectation $0$.

(b) If $K = \emptyset$ the claim is vacuous. By permuting the commuting factors in $\prod_{i=1}^n \phi_{\alpha_i}(x_i)$, assume $i_1 = 1$ (and $i_2 = 2$ if $\nu = 2$). Put $c_0' := \min(c_0, 1)$, $C_0' := \max(C_0, 1)$, $\eta' := \min(\eta, 1/10)$, $\mathcal{U} := \mathcal{U}(n, \nu; c_0', \eta')$, and $r := 2^{-128 n^3 - 15} c_0' \eta' < 1/128 = r_{\mathrm{ref}}$.

*Step 1: Uniform local holomorphic charts on $\mathcal{U}$.* We claim there exist $C_1, R_1 < \infty$ (depending only on $n, \gamma, c_0', \eta'$) such that for every $R \ge R_1$ and every $X_* \in \mathcal{U}$, there is a polynomial $Q_{X_*} : \mathbb{C}^{3(n - 1)} \to \mathbb{C}$ satisfying $|Q_{X_*}(Z)| \le C_1 (\log(2R))^k$ on $\{Z : \|Z - X_*\|_2 < 8 r\}$ and $Q_{X_*}(Y / R) = D_R(Y / R)$ for every $Y \in (\mathbb{Z}^3)^{n - 1}$ with $\|Y / R - X_*\|_2 < 8 r$.
- For $\nu = 1$ ($2k = n - 1$, so $4k < 2n$): by Lemma 6.4(a) (if $n = 3$) or Lemma 6.4(b) (if $n \ge 5$), there exists $b \in \mathcal{V}_{18}$ with $b \cdot X_{*, j} \ge \frac{1}{12} c_0' \eta' =: a_0$ for all $j \ge 2$. Lemma 4.3 (dividing $Q_R$ by $E_{\varepsilon, R}^{1/2} g_\sigma(R)^k$) yields $Q_{X_*}$ on $\{\|Z - X_*\|_\infty < s_1\}$ with $s_1 = \frac{1}{108} \cdot \frac{3}{5} \cdot \frac{1}{12} 2^{-16(4k)^3} c_0' \eta' = \frac{1}{2160} 2^{-16(4k)^3} c_0' \eta' \ge 2^{-128 n^3 - 12} c_0' \eta' = 8 r$ (since $2160 < 2^{12}$).
- For $\nu = 2$ ($2k = n - 2$): by Lemma 6.4(c), there exists a standard unimodular mirror basis $\mathcal{B} = (b_1, b_2, b_3)$ such that $b_m \cdot X_{*, j} \ge \frac{1}{2} c_0' \eta' =: a$ and $b_m \cdot (X_{*, 2} - X_{*, j}) \ge a$ for all $j \ge 3$ and $m \in \{1, 2, 3\}$ (and hence $b_m \cdot X_{*, 2} \ge 2a$). For any $Y \in (\mathbb{Z}^3)^n$ with $\max_i \|Y_i / R - (0, X_*)_i\|_2 \le a / 8$, the $b_m$-gaps from $Y_1$ and $Y_2$ to every spin stay at least $(a - 2\sqrt{2} a / 8) R > a R / 2$, so every nonempty cut in direction $b_m$ keeps $1 \in L$ (lowest) and $2 \in U$ (highest). By the outer-energy reflected-norm bound of Section 6.2 (with $c_1 = \frac{1}{4} \delta_* = a / (32768 n^5)$, noting pairwise separations stay at least $\frac{3}{4} a R > c_1 R$, and bounding the unshifted value by cutting between $\{1\}$ and $\{2, \dots, n\}$), Lemma 4.2(b) applies (to the $E_{\varepsilon, R}^{-1} g_\sigma(R)^{-k}$-normalized correlator) with $k' = n$ and $A = C (\log(2R))^k$. Restricting $P_R$ to first coordinate $0$ gives $Q_{X_*}$ on $\{\|Z - X_*\|_2 < s_b / 2\}$, and $s_b / 2 = \frac{1}{4} 2^{-16 n^3} c_0' \eta' > 8 r$.

By Cauchy's estimate on $\{Z : \|Z - X_*\|_2 < 8 r\}$, on the ball $\|Z - X_*\|_2 \le 3 r$ the gradient of $Q_{X_*}$ is bounded by $C_2 (\log(2R))^k$ (with $C_2 = C_2(n, \gamma, c_0', \eta')$), so for any real $X$ with $\|X - X_*\|_2 \le 2 r$ and any $Y \in (\mathbb{Z}^3)^{n - 1}$ with $\max_j \|Y_j - R X_j\|_\infty \le 2$ (and $R$ large enough that $2\sqrt{3n}/R \le r$), $|D_R(Y / R) - Q_{X_*}(X)| \le C_3 (\log(2R))^k R^{-1}$.

*Step 2: Ball-chain continuation for small $(1, 2)$-rotations.* Fix $|\theta| \le \pi/16$ and any $X \in \mathcal{U}$ with $\max_j \|X_j\|_2 \le 2 C_0'$. Permuting spin coordinates commutes with $R_{12}(\theta)$ and leaves $D_R$ unchanged, so by Lemma 6.5 there is a path $\Gamma$ in $\mathcal{U}$ from $X_0$ to $X$ of Euclidean length at most $100 n^2 (C_0' + n)$. Since $100 \cdot 2^{15} < 2^{22} < 2^{n^3}$ and $n^2 \le 2^{2n} < 2^{n^3}$ for all $n \ge 3$, we have $100 n^2 (C_0' + n) / r \le 2^{130 n^3} (C_0' + n) / (c_0' \eta') \le L$. Subdivide $\Gamma$ into $L$ segments of equal arc length, obtaining $X^{(0)} = X_0, X^{(1)}, \dots, X^{(L)} = X$ in $\mathcal{U}$ with $\|X^{(t+1)} - X^{(t)}\|_2 \le r$.

Put $A_R := 2 C_1 (\log(2R))^k$ and $\alpha_0 := \epsilon \cdot 2^{-80 - 11 n}$. Define $M_0 := C$ (the constant of Lemma 6.3) and $M_{t+1} := 3 (2 C_1)^{4/5} (M_t + 2 C_3)^{1/5} + 2 C_3$ for $0 \le t < L$ (depending only on $t, n, \gamma, c_0', \eta'$), and choose $R_2 = R_2(n, \gamma, c_0', C_0', \eta') \ge \max(R_1, R_0(n, \gamma))$ large enough that $2\sqrt{3n}/R_2 \le r$ and $(M_t + 2 C_3) R^{-\alpha_0 5^{-t}} \le 2 C_1$ for all $0 \le t < L$ and $R \ge R_2$. We show by induction on $t = 0, 1, \dots, L$ that, for $R \ge R_2$,
$$
\sup_{\|W - X^{(t)}\|_2 \le r} |D_R(R_{12}(\theta) W) - D_R(W)| \le M_t (\log(2R))^k R^{-\alpha_0 5^{-t}}.
$$
For $t = 0$, this holds by Lemma 6.3 since $r < r_{\mathrm{ref}}$. Given step $t < L$, since $R_{12}(\theta) X^{(t)} \in \mathcal{U}$ and $R_{12}(\theta)$ preserves $\|\cdot\|_2$ on $\mathbb{C}^{3(n - 1)}$, the polynomial $F(Z) := Q_{R_{12}(\theta) X^{(t)}}(R_{12}(\theta) Z) - Q_{X^{(t)}}(Z)$ is bounded by $A_R$ on $\{\|Z - X^{(t)}\|_2 < 8 r\}$. On the real ball $\|W - X^{(t)}\|_2 \le r$, $|F(W)| \le \varepsilon_t := (M_t + 2 C_3) (\log(2R))^k R^{-\alpha_0 5^{-t}}$ (as $\alpha_0 < 1$). Since $\varepsilon_t \le A_R$ by our choice of $R_2$, for any real $W$ with $\|W - X^{(t)}\|_2 \le 2 r$ we restrict $F$ to the complex line $z \mapsto X^{(t)} + z \hat v$ (with $\hat v \in \mathbb{R}^{3(n - 1)}$ a unit vector along $W - X^{(t)}$, or any unit vector if $W = X^{(t)}$) and apply Lemma 4.1(b)(ii) to get $|F(W)| \le 3 A_R^{4/5} \varepsilon_t^{1/5}$. Adding back $2 C_3 (\log(2R))^k R^{-1}$ and noting $B(X^{(t+1)}, r) \subset B(X^{(t)}, 2r)$ completes the induction. At $t = L$, since $\alpha_0 5^{-L} = 4 \delta_n$, we obtain $|D_R(R_{12}(\theta) X) - D_R(X)| \le C_4 R^{-2 \delta_n}$ (absorbing $(\log(2R))^k$ by $R^{-2 \delta_n}$).

*Step 3: Arbitrary $O \in O(3)$ and rounding.* Every $O' \in SO(3)$ factors as $R_{12}(\alpha) R_{13}(\beta) R_{12}(\gamma')$ with $\alpha, \beta, \gamma' \in [-\pi, \pi]$ (choose $\alpha$ so $R_{12}(-\alpha) O' e_3$ lies in $\operatorname{span}(e_1, e_3)$, then $\beta$ so $R_{13}(-\beta) R_{12}(-\alpha) O' e_3 = e_3$; the remaining element of $SO(3)$ fixes $e_3$). Each of the three rotations is a product of at most $16$ rotations of angle in $[-\pi/16, \pi/16]$. Since $R_{13}(\theta) = P_{23} R_{12}(\theta) P_{23}$ where the coordinate swap $P_{23} \in O_h$ commutes with $\lfloor \cdot \rfloor$ and preserves $\mathcal{U}$ and $D_R$, telescoping at most $48$ steps yields $|D_R(O' X) - D_R(X)| \le 48 C_4 R^{-2\delta_n}$ for all $O' \in SO(3)$ and all $X \in \mathcal{U}$ with $\max_j \|X_j\|_2 \le 2 C_0'$. If $O \in O(3)$ has $\det O = -1$, write $O = S_1 O'$ with $S_1 := \operatorname{diag}(-1, 1, 1) \in O_h$ and $O' \in SO(3)$; by $O_h$-invariance and $\|S_1 \lfloor R v \rfloor - R S_1 v\|_\infty = \|\lfloor R v \rfloor - R v\|_\infty \le 1 \le 2$, Step 1 (applied at $S_1 O' X$ to $\lfloor R S_1 O' X \rfloor$ and $S_1 \lfloor R O' X \rfloor$) gives $|D_R(S_1 O' X) - D_R(O' X)| \le 2 C_3 (\log(2R))^k R^{-1}$.

Finally, for $u \in K$, set $X := (u_2 - u_1, \dots, u_n - u_1) \in \mathcal{U}$ (so $\max_j \|X_j\|_2 \le 2 C_0'$). By lattice translation invariance, shifting by $-x_1(R, O)$ puts the first energy at $0$ and the remaining sites at $Y_j := \lfloor R O u_j \rfloor - \lfloor R O u_1 \rfloor$, which obey $\|Y_j - R O (u_j - u_1)\|_\infty \le 2$. Applying the rounding estimate of Step 1 at $O X$ and at $X$ yields the envelope bound for all $R \ge R_2$. Bounded radii $4 \le R < R_2$ are absorbed into $C$ since $|\langle \prod_{i=1}^n \phi_{\alpha_i} \rangle_{\beta_c}| \le 12^\nu \le 144$ and $g_\varepsilon(R), g_\sigma(R) > 0$. On $\mathcal{E}_{\gamma, \delta_n}$, since $\prod_{i=1}^n g_{\alpha_i}(R)^{1/2} = g_\varepsilon(R)^{\nu/2} g_\sigma(R)^k$ and $(E_{\varepsilon, R} / g_\varepsilon(R))^{\nu/2} \le R^{\delta_n \nu / 2} \le R^{\delta_n}$ (as $\nu \le 2$), dividing gives $C R^{-\delta_n}$. $\square$

*Proof of Corollary 1.7.* (a) By Lemma 3.5(b), $E_{\varepsilon, R} = R^{-\gamma} B_R^{(\gamma)} \le C_m g_\varepsilon(R)$ for all $R \ge 4$; substitute into the envelope bound of Theorem 1.6(b).

(b) By Corollary 1.5(c), $-\kappa := \lim_{R \to \infty} (\log g_\varepsilon(R)) / \log R$ satisfies $2 \le \kappa \le 4$. Put $\delta := \delta_n(4; c_0, C_0, \eta) > 0$ and $\eta_0 := \frac{1}{3} \min(\delta, 1) > 0$. As in the proof of Corollary 1.5(c), for $\gamma = 5$ (so $\epsilon = 4$ and $5 - \kappa + \eta_0 > 0$), $R^{-5} B_R^{(5)} / g_\varepsilon(R) \le C_1^2 R^{2\eta_0} \le C_1^2 R^\delta$ for all $R \ge 4$. Substituting into Theorem 1.6(b) at $\gamma = 5$ gives $C C_1^2 R^{-2\delta + \delta} = C C_1^2 R^{-\delta}$ for all $R \ge 4$. $\square$

---

## 7. References

*Peer-reviewed premises (directly opened primary PDFs; see Section 1.3):*

- [ADCS15] Michael Aizenman, Hugo Duminil-Copin, and Vladas Sidoravicius, *Random Currents and Continuity of Ising Model's Spontaneous Magnetization*, Communications in Mathematical Physics **334**(2), 719–742 (2015), doi:10.1007/s00220-014-2093-y, arXiv:1311.1937v3 (29 June 2014).
- [DCT16] Hugo Duminil-Copin and Vincent Tassion, *A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model*, Communications in Mathematical Physics **343**(2), 725–745 (2016), doi:10.1007/s00220-015-2480-z, arXiv:1502.03050v3 (21 January 2018).
- [DSS23] Jian Ding, Jian Song, and Rongfeng Sun, *A new correlation inequality for Ising models with external fields*, Probability Theory and Related Fields **186**(1–2), 477–492 (2023), doi:10.1007/s00440-022-01132-1, arXiv:2107.09243v3 (28 March 2022).
- [DCP25] Hugo Duminil-Copin and Romain Panis, *New Lower Bounds for the (Near) Critical Ising and $\varphi^4$ Models' Two-Point Functions*, Communications in Mathematical Physics **406**(3), Article 56 (2025), doi:10.1007/s00220-025-05236-2, arXiv:2404.05700v2 (10 January 2025).

*Other directly opened peer-reviewed works and monographs (cited for attribution; not used as premises):*

- [ADC21] Michael Aizenman and Hugo Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and $\lambda\phi_4^4$ models*, Annals of Mathematics **194**(1), 163–235 (2021), doi:10.4007/annals.2021.194.1.3, arXiv:1912.07973v4 (17 June 2021; arXiv title omits $\lambda$). (Crossref `filter=updates:` returns 0; see also the separate corrigendum [ADC24].)
- [FFS92] Roberto Fernández, Jürg Fröhlich, and Alan D. Sokal, *Random Walks, Critical Phenomena, and Triviality in Quantum Field Theory*, Springer (1992), doi:10.1007/978-3-662-02866-7 (author-hosted PDF dated 8 February 2012, https://webspace.science.uu.nl/~ferna107/papers/root.pdf).

*Accepted Physics Commons submissions (directly opened; adapted arguments re-proved in full, not used as premises):*

- [Dam26] Jacob Damböck, *Power gain for energy correlations on a positive fraction of scales*, Physics Commons PC-90688, accepted solution #5985 (Grade B, 24 December 2026; text CC BY 4.0, code Apache-2.0), https://github.com/JD-AI-Research-Labs/physics-commons-pc90688/tree/f4b58e2a997262d8b3e71a040c5e53e273aa93bf.
- [Yu26] Huai-Ming Yu, *Power-law bounds on rotational anisotropy of spin and energy correlations*, Physics Commons PC-10886, accepted solution #4785 (Grade B, 22 December 2026), https://github.com/hmyuuu/OP/blob/aea57b40f9cae45b02cb906b08e5708d76044886/problems/Ising3D-Track3B-rotational-anisotropy/proof.md.

*Unrefereed preprints (directly opened; never used as premises; cited for attribution and comparison only):*

- [Qiu26a] Zhongpu Qiu, *Universal rotational invariance of two-point functions in cubic lattice models: Ising, Potts and $O(N)$*, arXiv:2611.35889v1 (26 November 2026), https://arxiv.org/abs/2611.35889.
- [Qiu26b] Zhongpu Qiu, *Universal rotational invariance of three-dimensional spin models*, arXiv:2612.26587v1 (16 December 2026), https://arxiv.org/abs/2612.26587.
- [Hua26a] Tzu Chen Huang, *A one-bubble inequality and non-Gaussian limits of the critical three-dimensional Ising model*, Hexagon preprint 2612.01421v1 (12 December 2026), https://hexagonmath.org/2612.01421v1.
- [Shm26] Yitzchak Shmalo, *Strict power decay of critical Ising correlations in three dimensions*, Zenodo preprint (14 December 2026), doi:10.5281/zenodo.25190341, https://zenodo.org/records/25190341.
- [Hua26b] Tzu Chen Huang, *Construction of the three-dimensional Ising conformal field theory*, Hexagon preprint 2612.02399v2 (PDF dated 15 December 2026; published 16 December 2026), https://hexagonmath.org/2612.02399v2.
- [Wan26] guochen wang, *Strict infrared decay, non-Gaussianity and rotational invariance in the critical three-dimensional Ising model*, Hexagon preprint 2612.02303v2 (PDF dated 16 December 2026; record created 15 December 2026), https://hexagonmath.org/2612.02303v2.
- [Goe26] Dave Goel, *Thermal Critical Exponents and Hyperscaling Proved for 3D Ising Magnets*, Hexagon preprint 2612.03280v1 (17 December 2026), https://hexagonmath.org/2612.03280v1.
- [Hos26] Leon Hostetler, *Rotation invariance of planar two-point functions from reflection positivity: scaling limits, and from the axis to the plane*, Hexagon preprint 2612.06251v1 (22 December 2026; abstract page opened), https://hexagonmath.org/2612.06251v1.

*Publisher corrections and classical bibliography (metadata verified via Crossref; full texts not opened; cited for historical attribution and disclosure only, not as premises):*

- [DCT18] Hugo Duminil-Copin and Vincent Tassion, *Correction to: A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model*, Communications in Mathematical Physics **359**(2), 821–822 (2018), doi:10.1007/s00220-018-3118-8.
- [ADC24] Michael Aizenman and Hugo Duminil-Copin, *Corrigendum: Marginal triviality of the scaling limits of critical 4D Ising and $\phi_4^4$ models*, Annals of Mathematics **199**(1), 479 (2024), doi:10.4007/annals.2024.199.1.7.
- [Gri67a] Robert B. Griffiths, *Correlations in Ising Ferromagnets. I*, Journal of Mathematical Physics **8**(3), 478–483 (1967), doi:10.1063/1.1705219.
- [Gri67b] Robert B. Griffiths, *Correlations in Ising Ferromagnets. II. External Magnetic Fields*, Journal of Mathematical Physics **8**(3), 484–489 (1967), doi:10.1063/1.1705220.
- [GHS70] Robert B. Griffiths, C. A. Hurst, and S. Sherman, *Concavity of Magnetization of an Ising Ferromagnet in a Positive External Field*, Journal of Mathematical Physics **11**(3), 790–795 (1970), doi:10.1063/1.1665211.
- [Leb74] Joel L. Lebowitz, *GHS and other inequalities*, Communications in Mathematical Physics **35**(2), 87–92 (1974), doi:10.1007/BF01646608.
- [New75] Charles M. Newman, *Gaussian correlation inequalities for ferromagnets*, Zeitschrift für Wahrscheinlichkeitstheorie und Verwandte Gebiete **33**(2), 75–93 (1975), doi:10.1007/BF00538350.
- [FSS76] J. Fröhlich, B. Simon, and T. Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, Communications in Mathematical Physics **50**(1), 79–95 (1976), doi:10.1007/BF01608557.
- [MMS77] A. Messager and S. Miracle-Sole, *Correlation functions and boundary conditions in the ising ferromagnet*, Journal of Statistical Physics **17**(4), 245–262 (1977), doi:10.1007/BF01040105.
- [Sim80] Barry Simon, *Correlation inequalities and the decay of correlations in ferromagnets*, Communications in Mathematical Physics **77**(2), 111–126 (1980), doi:10.1007/BF01982711.
- [Lie80] Elliott H. Lieb, *A refinement of Simon's correlation inequality*, Communications in Mathematical Physics **77**(2), 127–135 (1980), doi:10.1007/BF01982712.
- [Aiz82] Michael Aizenman, *Geometric analysis of $\varphi^4$ fields and Ising models. Parts I and II*, Communications in Mathematical Physics **86**(1), 1–48 (1982), doi:10.1007/BF01205659.
- [AG83] Michael Aizenman and Ross Graham, *On the renormalized coupling constant and the susceptibility in $\varphi_4^4$ field theory and the Ising model in four dimensions*, Nuclear Physics B **225**(2), 261–288 (1983), doi:10.1016/0550-3213(83)90053-6.
