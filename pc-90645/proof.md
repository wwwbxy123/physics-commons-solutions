# A Rigorous Lower Bound $p_{\mathrm{th}} \ge 1.16 \times 10^{-3}$ for the Sweep Decoder on the 3D BCC Toric Code

## 1. Statement of the Result

We work in the setting of Kubica and Preskill [1] for the three-dimensional toric code of type $k = 2$ (qubits on triangular faces, $X$-stabilizers on edges, $Z$-stabilizers on tetrahedra) on the body-centred cubic (BCC) lattice triangulation of the 3-torus of linear size $L$, with sweep direction $\vec{t} = (1, 1, 1)$, independent Pauli $Z$ errors of probability $p \in [0, 1]$ on each face, and perfect syndrome measurement $\sigma = \partial_2 \varepsilon$.

**Chosen Sweep Rule (supremum-cone rule).** We use a deterministic, translation-invariant, strictly trailing-vertex member of the Sweep Rule family of [1, Appendix B] (not the greedy variant). At each vertex $v$, if $v$ is trailing (i.e., $\sigma|_v \neq \emptyset$ and $\sigma|_v \subseteq \mathrm{St}_1(v) \cap \uparrow(v)$), let $c(v) = \sup \Delta_0(\sigma|_v)$ be the local supremum of the vertices of $\sigma|_v$ with respect to the causal order $\preceq$, and set
$$\varphi(v) := \bigl\{\, \{v, w, c(v)\} : \{v, w\} \in \sigma|_v \text{ and } w \neq c(v) \,\bigr\}.$$
If $v$ is not trailing, set $\varphi(v) := \emptyset$. (Section 3 verifies that $\varphi(v)$ is well-defined and satisfies all requirements of [1, Appendix B], as well as [1, Appendix A, condition (ii)].)

**Chosen time cutoff.** We set $T_{\max} := L$ (uniform in $p$, hence $T_{\max} = O(L)$).

**Theorem 1.** *Let $\mathcal{L}_L = \tilde{\mathcal{L}} / \Lambda_L$ be any family of 3-torus quotients of the BCC lattice triangulation $\tilde{\mathcal{L}}$ indexed by $L \to \infty$, where $\Lambda_L$ is a full-rank translation sublattice whose shortest non-contractible closed walk has graph length $\ell_L \ge c_0 L$ for a constant $c_0 > 0$, and $|\Delta_0(\mathcal{L}_L)| = \mathrm{poly}(L)$. (In particular, this includes the convention $\ell_L = L$ of [1, Appendix D], the cubic quotient by $(2L\mathbb{Z})^3$ with $\ell_L = L$ and $2L^3$ vertices, the cubic quotient by $(L\mathbb{Z})^3$ for even $L$ with $\ell_L = L/2$ and $L^3/4$ vertices, and the primitive quotient by $L\mathbb{Z}^3$ with $\ell_L = L$ and $L^3$ vertices.)*

*Set $q := 29/25000 = 0.00116$ and $K_L := \lfloor \min(\ell_L, L)/16 \rfloor$. For every $L$ with $\min(\ell_L, L) \ge 32$ and every $p \in [0, q)$, the Sweep Decoder [1, Algorithm] using the supremum-cone rule and $T_{\max} = L$ satisfies*
$$\Pr(\text{fail}) \le \frac{1}{3}\, |\Delta_0(\mathcal{L}_L)| \left(\frac{p}{q}\right)^{K_L}.$$
*Consequently, $\Pr(\text{fail}) \to 0$ as $L \to \infty$ for every $p \in [0, q)$, and therefore*
$$p_{\mathrm{th}} \ge \frac{29}{25000} = 1.16 \times 10^{-3} > 10^{-3}.$$

This improves on the previous rigorous bound $p^*_{\mathrm{th}} = 1/2{,}888{,}816{,}545{,}234{,}944 \approx 3.46 \times 10^{-16}$ of [1, Theorem 3 and Eq. (D13)] (with $d = 3$, $c_B = 24$, $c_D = 2$, $c_P = 3$, $Q = 6 c_D c_P = 36$, and $|\mathrm{St}_2(v)| = 36$) by a factor exceeding $3.35 \times 10^{12}$, and achieves both Milestone 1 ($10^{-4}$) and Milestone 2 ($10^{-3}$).

*Remark (proof idea and related work).* The proof replaces the hierarchical chunk decomposition of [1, Appendix D] with a direct merge-forest decomposition of the evolving syndrome in the universal cover, exploiting three facts about the supremum-cone rule: (1) in primitive BCC coordinates, the BCC triangulation is the Freudenthal–Kuhn triangulation of $\mathbb{Z}^3$ and $\preceq$ is the coordinatewise order; (2) a subadditive simplex-size functional $r(W)$ drops by at least $1$ on every sweep step (the same functional appears for cubical $(d, d')$-toric codes with $d', d - d' \ge 2$ in [2], though we do not invoke any result from [2]); and (3) the number of syndrome vertices $|V(S(\sigma))|$ never increases under a sweep step, because each trailing vertex $v$ is eliminated and introduces at most one new vertex $c(v)$. Because a fixed cluster's syndrome is a deterministic set of at most $|V|$ vertices rather than an expanding 3D ball of volume $O(t^3)$, translation invariance and a bipartite spanning-tree encoding bound the collision generating function with no $O(t^3)$ or $Q^{2d}$ volume factor. Note also that the proof uses only $\Pr(F \subseteq \varepsilon) \le p^{|F|}$ for finite face sets $F$, so the same bound holds for local-stochastic $Z$ noise of rate $p$ (and in particular for i.i.d. Bernoulli($p$) noise).

---

## 2. The BCC Triangulation in Primitive Coordinates

### 2.1. Isomorphism with the Freudenthal–Kuhn triangulation of $\mathbb{Z}^3$

Let $V_{\mathrm{bcc}} := (2\mathbb{Z})^3 \cup (2\mathbb{Z}+1)^3 \subset \mathbb{R}^3$, and let $\hat{u}_1 = (1,0,0)$, $\hat{u}_2 = (0,1,0)$, $\hat{u}_3 = (0,0,1)$ be the standard basis of $\mathbb{R}^3$. Define the invertible linear map $\Phi : \mathbb{R}^3 \to \mathbb{R}^3$ by
$$\Phi(a, b, c) := (-a + b + c,\; a - b + c,\; a + b - c) = a b_1 + b b_2 + c b_3,$$
where $b_1 = (-1, 1, 1)$, $b_2 = (1, -1, 1)$, $b_3 = (1, 1, -1)$. Its determinant is $\det \Phi = 4$, and its inverse is
$$\Phi^{-1}(x, y, z) = \left(\frac{y+z}{2},\; \frac{x+z}{2},\; \frac{x+y}{2}\right).$$
For $(a, b, c) \in \mathbb{Z}^3$, all three coordinates of $\Phi(a, b, c)$ are congruent to $a + b + c \pmod 2$, so $\Phi(\mathbb{Z}^3) \subseteq V_{\mathrm{bcc}}$. Conversely, if $(x, y, z) \in V_{\mathrm{bcc}}$, then $x \equiv y \equiv z \pmod 2$, so $y+z$, $x+z$, and $x+y$ are even and $\Phi^{-1}(x, y, z) \in \mathbb{Z}^3$. Thus $\Phi$ restricts to a group isomorphism $\mathbb{Z}^3 \xrightarrow{\sim} V_{\mathrm{bcc}}$.

Let $e_1 = (1,0,0)$, $e_2 = (0,1,0)$, $e_3 = (0,0,1)$ denote the standard basis of $\mathbb{Z}^3$, write $u \preceq w$ for the coordinatewise order ($u_i \le w_i$ for $i = 1, 2, 3$) and $u \prec w$ when $u \preceq w$ and $u \neq w$, and set
$$P := \{0, 1\}^3 \setminus \{(0, 0, 0)\}, \qquad |P| = 7.$$
Define the Freudenthal–Kuhn simplicial complex $\tilde{\mathcal{L}}$ on vertex set $\Delta_0(\tilde{\mathcal{L}}) = \mathbb{Z}^3$: for $k \in \{0, 1, 2, 3\}$, a $(k+1)$-element subset $\kappa \subset \mathbb{Z}^3$ belongs to $\Delta_k(\tilde{\mathcal{L}})$ if and only if its elements can be ordered as
$$u_0 \prec u_1 \prec \dots \prec u_k \quad \text{with} \quad u_k - u_0 \in \{0, 1\}^3.$$
Equivalently, the 3-simplices of $\tilde{\mathcal{L}}$ are the translates $u + \tau_\pi$ ($u \in \mathbb{Z}^3$, $\pi \in S_3$), where $\tau_\pi = \{0,\, e_{\pi(1)},\, e_{\pi(1)} + e_{\pi(2)},\, e_1 + e_2 + e_3\}$ has convex hull $\{x \in [0, 1]^3 : 1 \ge x_{\pi(1)} \ge x_{\pi(2)} \ge x_{\pi(3)} \ge 0\}$; these 6 simplices subdivide each unit cube $u + [0, 1]^3$ and form a simplicial triangulation of $\mathbb{R}^3$.

**Lemma 1 (Identification with the BCC triangulation).** *The image $\Phi(\tilde{\mathcal{L}})$ is the unique Delaunay triangulation of $V_{\mathrm{bcc}}$ (the BCC lattice triangulation of [1, Appendix A]). Moreover, with sweep direction $\vec{t} = (1, 1, 1)$:*
1. *For every $v = (a, b, c) \in \mathbb{Z}^3$, $\vec{t} \cdot \Phi(v) = a + b + c =: h(v)$. No edge is perpendicular to $\vec{t}$; the 14 edges incident to $v$ are $\{v, v + a\}$ ($a \in P$, future-directed) and $\{v, v - a\}$ ($a \in P$, past-directed). The causal partial order of [1] coincides with the coordinatewise order $\preceq$ on $\mathbb{Z}^3$.*
2. *Every vertex $v \in \mathbb{Z}^3$ has $|\mathrm{St}_1(v)| = 14$, $|\mathrm{St}_2(v)| = 36$, and $|\mathrm{St}_3(v)| = 24$. Among the 36 faces $\{u_0, u_1, u_2\} \in \mathrm{St}_2(v)$ (with $u_0 \prec u_1 \prec u_2$), exactly 18 satisfy $h(u_2) - h(u_0) = 2$ and exactly 18 satisfy $h(u_2) - h(u_0) = 3$.*

*Proof.* Under $\Phi$, the 7 vectors of $P$ map to
$$b_1, b_2, b_3 \in \{(-1,1,1),(1,-1,1),(1,1,-1)\}, \quad b_i + b_j = 2\hat{u}_k \; (\{i,j,k\}=\{1,2,3\}), \quad b_1+b_2+b_3 = (1,1,1).$$
Together with $-P$, these are the 8 nearest-neighbor vectors $(\pm 1, \pm 1, \pm 1)$ and 6 next-nearest-neighbor vectors $(\pm 2, 0, 0), (0, \pm 2, 0), (0, 0, \pm 2)$ of $V_{\mathrm{bcc}}$. For each $\pi \in S_3$, writing $(i, j, k) = (\pi(1), \pi(2), \pi(3))$, the four vertices of $\Phi(\tau_\pi)$ are $0$, $2\hat{u}_k$, $(1,1,1) - 2\hat{u}_i$, and $(1,1,1)$ (a tetragonal disphenoid with four edges of squared length $3$ and two opposite edges of squared length $4$). Consider the point $o_\pi := \hat{u}_k + \frac{1}{2}\hat{u}_j$. For any $w = (w_1, w_2, w_3) \in V_{\mathrm{bcc}}$,
$$\|w - o_\pi\|_2^2 = w_i^2 + \bigl(w_j - \tfrac{1}{2}\bigr)^2 + (w_k - 1)^2.$$
If $w \in (2\mathbb{Z})^3$, then $w_i^2 \ge 0$, $(w_j - \frac{1}{2})^2 \ge \frac{1}{4}$, and $(w_k - 1)^2 \ge 1$, so $\|w - o_\pi\|_2^2 \ge \frac{5}{4}$ with equality iff $(w_i, w_j, w_k) \in \{(0, 0, 0), (0, 0, 2)\}$, i.e., $w \in \{0, 2\hat{u}_k\}$. If $w \in (2\mathbb{Z}+1)^3$, then $w_i^2 \ge 1$, $(w_j - \frac{1}{2})^2 \ge \frac{1}{4}$, and $(w_k - 1)^2 \ge 0$, so $\|w - o_\pi\|_2^2 \ge \frac{5}{4}$ with equality iff $(w_i, w_j, w_k) \in \{(-1, 1, 1), (1, 1, 1)\}$, i.e., $w \in \{(1,1,1) - 2\hat{u}_i, (1,1,1)\}$. By translation invariance, every 3-simplex of $\Phi(\tilde{\mathcal{L}})$ has a strictly empty circumsphere in $V_{\mathrm{bcc}}$ (no other vertex of $V_{\mathrm{bcc}}$ lies in or on it). Since $\Phi(\tilde{\mathcal{L}})$ triangulates $\mathbb{R}^3$, it is the unique Delaunay triangulation of $V_{\mathrm{bcc}}$ (dual to the truncated-octahedron Voronoi tessellation, matching [1, Fig. 2(c)] and $|\mathrm{St}_2(v)| = 36$ in [1, Appendix D]).

For (1), $\vec{t} \cdot \Phi(a, b, c) = (-a+b+c) + (a-b+c) + (a+b-c) = a + b + c = h(a, b, c)$. For $a \in P$, $h(a) \in \{1, 2, 3\} > 0$, so $\vec{t} \cdot (\Phi(v+a) - \Phi(v)) = h(a) > 0$ and $\vec{t} \cdot (\Phi(v-a) - \Phi(v)) = -h(a) < 0$. (Normalizing $\vec{t}$ to a unit vector $\vec{t}/\sqrt{3}$ does not change any sign.) Every future-directed edge increases coordinates by a vector in $P \subset \mathbb{Z}_{\ge 0}^3$, and conversely any $w - u \in \mathbb{Z}_{\ge 0}^3$ is a finite sum of $e_1, e_2, e_3 \in P$; hence a future-directed causal path from $u$ to $w$ exists (allowing the empty path when $u = w$) iff $u \preceq w$.

For (2), each 2-simplex of $\tilde{\mathcal{L}}$ has a unique representation $\{u, u+a, u+b\}$ with $u \in \mathbb{Z}^3$ and $a, b \in P$, $a \prec b$. Since $1 \le h(a) < h(b) \le 3$:
- if $h(b) = 2$, there are $\binom{3}{2} = 3$ choices of $b$ and $2$ choices of $a \prec b$, giving $6$ pairs $(a, b)$;
- if $h(b) = 3$, then $b = (1, 1, 1)$ and $a \in P \setminus \{(1, 1, 1)\}$ has $6$ choices, giving $6$ pairs $(a, b)$.

Thus there are $12$ face types per vertex. A face $\{u, u+a, u+b\}$ contains $v$ iff $u \in \{v, v-a, v-b\}$ (three distinct choices), so $|\mathrm{St}_2(v)| = 3 \times 12 = 36$, consisting of $3 \times 6 = 18$ faces with $h(u_2) - h(u_0) = h(b) = 2$ and $3 \times 6 = 18$ faces with $h(b) = 3$. Similarly, $|\mathrm{St}_1(v)| = 2 \times 7 = 14$ and $|\mathrm{St}_3(v)| = 4 \times 6 = 24$. $\square$

Henceforth we identify $V_{\mathrm{bcc}}$ with $\mathbb{Z}^3$ via $\Phi^{-1}$ and work directly in $\tilde{\mathcal{L}}$. For any finite nonempty $W \subset \mathbb{Z}^3$, its infimum and supremum in $(\mathbb{Z}^3, \preceq)$ are the coordinatewise minimum and maximum:
$$\inf W = \bigl(\min_{x \in W} x_1, \min_{x \in W} x_2, \min_{x \in W} x_3\bigr), \qquad \sup W = \bigl(\max_{x \in W} x_1, \max_{x \in W} x_2, \max_{x \in W} x_3\bigr),$$
and its causal diamond is $\Diamond(W) = \uparrow(\inf W) \cap \downarrow(\sup W)$, the set of all simplices of $\tilde{\mathcal{L}}$ whose vertices $x$ satisfy $\inf W \preceq x \preceq \sup W$. For a collection of simplices $S$, we write $\Delta_0(S) := \bigcup_{\kappa \in S} \Delta_0(\kappa)$ and $\Diamond(S) := \Diamond(\Delta_0(S))$.

### 2.2. Graph distance and the 3-torus quotient

Let $d(u, w)$ be the shortest-path graph distance in the 1-skeleton of $\tilde{\mathcal{L}}$, and let $\|w\|_\infty := \max(|w_1|, |w_2|, |w_3|)$.

**Lemma 2 (Distance bound).** *For all $u, w \in \mathbb{Z}^3$, $\|w - u\|_\infty \le d(u, w) \le 2 \|w - u\|_\infty$.*

*Proof.* Set $z = w - u$. Every edge step lies in $P \cup (-P) \subseteq \{-1, 0, 1\}^3$, so $\|z\|_\infty \le d(0, z)$. Conversely, write $z = z^+ - z^-$ with $z^+_i = \max(z_i, 0)$ and $z^-_i = \max(-z_i, 0)$, and let $a = \|z^+\|_\infty$, $b = \|z^-\|_\infty$. For $1 \le j \le a$, the vector $p^{(j)}$ with $p^{(j)}_i = \mathbf{1}_{z^+_i \ge j}$ lies in $P$, and $\sum_{j=1}^a p^{(j)} = z^+$. Similarly, $z^- = \sum_{j=1}^b q^{(j)}$ with $q^{(j)} \in P$. Concatenating the steps $p^{(1)}, \dots, p^{(a)}, -q^{(1)}, \dots, -q^{(b)}$ gives a path of length $a + b \le 2 \|z\|_\infty$. $\square$

Let $\Lambda_L \subset \mathbb{Z}^3$ be a full-rank sublattice, and let $\pi : \tilde{\mathcal{L}} \to \mathcal{L}_L := \tilde{\mathcal{L}} / \Lambda_L$ be the quotient projection. Every closed walk in the 1-skeleton of $\mathcal{L}_L$ lifts to a walk in $\tilde{\mathcal{L}}$ from some $u$ to $u + \lambda$ ($\lambda \in \Lambda_L$), and is non-contractible in $\mathbb{R}^3 / \Lambda_L \cong \mathbb{T}^3$ iff $\lambda \neq 0$; hence
$$\ell_L = \min_{\lambda \in \Lambda_L \setminus \{0\}} d(0, \lambda).$$
(For $\Lambda_L = \Phi^{-1}((2L\mathbb{Z})^3)$, any nonzero $\lambda$ has the form $L(b+c, a+c, a+b)$ with $(a, b, c) \in \mathbb{Z}^3 \setminus \{0\}$, so $\|\lambda\|_\infty \ge L$, giving $\ell_L \ge L$, while $(a, b, c) = (1, 0, 0)$ gives $\lambda = (0, L, L) = L(0, 1, 1)$ with $d(0, \lambda) = L$; the index is $|\mathbb{Z}^3 / \Lambda_L| = (2L)^3 / \det \Phi = 2L^3$. Replacing $2L$ by even $L$ gives $\ell_L = L/2$ and $L^3/4$ vertices. For $\Lambda_L = L\mathbb{Z}^3$, $\ell_L = L$ and $|\Delta_0(\mathcal{L}_L)| = L^3$.)

Whenever $\ell_L \ge 5$, for any $v \in \mathbb{Z}^3$ and any distinct $x, y \in v + \{-1, 0, 1\}^3$, Lemma 2 gives $d(x, y) \le 2 \|x - y\|_\infty \le 4 < \ell_L$, so $x - y \notin \Lambda_L$. Thus $\pi$ is injective on $v + \{-1, 0, 1\}^3$. Consequently, $\mathcal{L}_L$ is a genuine simplicial complex (if two simplices $\kappa_1, \kappa_2$ of $\tilde{\mathcal{L}}$ satisfy $\pi(\kappa_1) = \pi(\kappa_2)$, translating $\kappa_2$ by $\lambda \in \Lambda_L$ so that they share a vertex $v$ puts both in $v + \{-1, 0, 1\}^3$, forcing $\kappa_1 = \kappa_2 + \lambda$), $\pi$ maps each unit ball (open star) $B_v(1) = \bigsqcup_{k=0}^3 \mathrm{St}_k(v)$, its closure, and each local cube $v + \{0, 1\}^3$ isomorphically onto its image in $\mathcal{L}_L$, and the local sweep orientation of every edge is well-defined because $\Lambda_L$ acts by translations.

We denote by $C_k(\tilde{\mathcal{L}})$ the $\mathbb{F}_2$-vector space of *finite* $k$-chains (finite subsets of $\Delta_k(\tilde{\mathcal{L}})$, with addition given by symmetric difference), and by $\widehat{C}_k(\tilde{\mathcal{L}}) := 2^{\Delta_k(\tilde{\mathcal{L}})}$ the $\mathbb{F}_2$-vector space of *all* (possibly infinite) subsets of $\Delta_k(\tilde{\mathcal{L}})$. Because every simplex of $\tilde{\mathcal{L}}$ belongs to finitely many higher-dimensional simplices (by Lemma 1(2)), the boundary operators $\partial_k : \widehat{C}_k(\tilde{\mathcal{L}}) \to \widehat{C}_{k-1}(\tilde{\mathcal{L}})$ are well-defined and satisfy $\partial_{k-1} \partial_k = 0$. On finite chains, $\pi$ induces a chain map $\pi_* : C_k(\tilde{\mathcal{L}}) \to C_k(\mathcal{L}_L)$ sending each basis simplex $\kappa$ to $\pi(\kappa)$, satisfying $\partial_k \pi_* = \pi_* \partial_k$.

### 2.3. Vanishing of $H_2(\tilde{\mathcal{L}}; \mathbb{F}_2)$

For completeness, we give a self-contained proof that every finite 2-cycle in $\tilde{\mathcal{L}}$ is a 2-boundary (using the $k = 3$ analogue of the supremum-cone rule).

**Lemma 3.** *For every $z \in C_2(\tilde{\mathcal{L}})$ with $\partial_2 z = 0$, there exists $\beta \in C_3(\tilde{\mathcal{L}})$ such that $z = \partial_3 \beta$.*

*Proof.* If $z = \emptyset$, take $\beta = \emptyset$. Otherwise, let $s := \sup \Delta_0(z)$ and $m_0 := \inf \Delta_0(z)$, so $\Delta_0(z)$ lies in the finite box $B := \{x \in \mathbb{Z}^3 : m_0 \preceq x \preceq s\}$. Given any nonempty $z \in C_2(\tilde{\mathcal{L}})$ with $\partial_2 z = 0$ and $\Delta_0(z) \subseteq B$, choose $v \in \Delta_0(z)$ minimizing $h(v)$. Every face $f \in z|_v := z \cap \mathrm{St}_2(v)$ contains only vertices of height $\ge h(v)$; since the vertices of $f$ form a strict $\preceq$-chain, $v$ is the minimum vertex of $f$, so $f = \{v, v+a, v+b\}$ with $a, b \in P$ and $a \prec b$. Let $c := \sup \Delta_0(z|_v) - v \in P$, and define
$$\psi(v) := \bigl\{\, \{v, v+a, v+b, v+c\} : \{v, v+a, v+b\} \in z|_v \text{ and } b \neq c \,\bigr\}.$$
Whenever $\{v, v+a, v+b\} \in z|_v$ and $b \neq c$, we have $0 \prec a \prec b \prec c \preceq (1, 1, 1)$, so $\{v, v+a, v+b, v+c\} \in \Delta_3(\tilde{\mathcal{L}})$ and all its vertices lie in $B$ (since $m_0 \preceq v$ and $v + c \preceq s$).

Compute $(\partial_3 \psi(v))|_v = \partial_3 \psi(v) \cap \mathrm{St}_2(v)$: each tetrahedron $\{v, v+a, v+b, v+c\} \in \psi(v)$ contributes the three faces $\{v, v+a, v+b\}$, $\{v, v+a, v+c\}$, and $\{v, v+b, v+c\}$ incident to $v$ (its fourth face $\{v+a, v+b, v+c\}$ does not contain $v$).
- Each face $\{v, v+a, v+b\}$ with $a \prec b \prec c$ appears in $(\partial_3 \psi(v))|_v$ iff it lies in $z|_v$.
- For each $x \in P$ with $x \prec c$, the face $\{v, v+x, v+c\}$ appears once for every face of $z|_v$ containing the edge $\{v, v+x\}$ and not containing $v+c$. Since $\partial_2 z = 0$, the total number of faces of $z$ containing $\{v, v+x\}$ (all of which belong to $z|_v$) is even. Hence the number of such faces not containing $v+c$ is odd iff $\{v, v+x, v+c\} \in z|_v$.
- No other face incident to $v$ occurs in either $z|_v$ or $(\partial_3 \psi(v))|_v$.

Thus $(\partial_3 \psi(v))|_v = z|_v$. Setting $z' := z + \partial_3 \psi(v) \in C_2(\tilde{\mathcal{L}})$, we have $\partial_2 z' = \partial_2 z + \partial_2 \partial_3 \psi(v) = 0$, $\Delta_0(z') \subseteq B$, $v \notin \Delta_0(z')$, and $\Delta_0(z') \subseteq (\Delta_0(z) \setminus \{v\}) \cup \{v + c\}$ with $h(v + c) > h(v)$. Hence if $z' \neq \emptyset$, the pair $\bigl(h(s) - \min_{x \in \Delta_0(z')} h(x),\; |\{x \in \Delta_0(z') : h(x) = \min_{y \in \Delta_0(z')} h(y)\}|\bigr) \in \mathbb{Z}_{\ge 0}^2$ is strictly smaller lexicographically than the corresponding pair for $z$. Repeating terminates in finitely many steps at $z = \emptyset$; summing the resulting 3-chains $\psi(v)$ gives $\beta \in C_3(\tilde{\mathcal{L}})$ with $\partial_3 \beta = z$. $\square$

---

## 3. The Supremum-Cone Sweep Rule and Its Deterministic Properties

For any 1-chain $\sigma \in \widehat{C}_1(\tilde{\mathcal{L}})$, write $V(\sigma) := \Delta_0(\sigma)$ and $\sigma|_v := \sigma \cap \mathrm{St}_1(v)$. A vertex $v \in \mathbb{Z}^3$ is *trailing* for $\sigma$ iff $\sigma|_v \neq \emptyset$ and $\sigma|_v \subseteq \mathrm{St}_1(v) \cap \uparrow(v)$, i.e., $\sigma|_v = \{\{v, v+a\} : a \in A_v\}$ for a nonempty subset $A_v \subseteq P$.

**Lemma 4 (Membership in the Sweep Rule family).** *Let $\sigma \in \widehat{C}_1(\tilde{\mathcal{L}})$ satisfy $\partial_1 \sigma = 0$, and let $v \in \mathbb{Z}^3$ be trailing for $\sigma$ with $\sigma|_v = \{\{v, v+a\} : a \in A_v\}$. Put $c_v := \sup A_v \in P$, $c(v) := v + c_v = \sup \Delta_0(\sigma|_v)$, and*
$$\varphi_\sigma(v) := \bigl\{\, \{v, v+a, c(v)\} : a \in A_v \setminus \{c_v\} \,\bigr\}.$$
*Then:*
1. *$\varphi_\sigma(v) \subseteq \mathrm{St}_2(v) \cap \uparrow(v)$, and $\varphi_\sigma(v)$ depends only on $\sigma|_v$ (deterministically and translation-equivariantly).*
2. *$(\partial_2 \varphi_\sigma(v))|_v = \sigma|_v$, and $\partial_2 \varphi_\sigma(v) \setminus \sigma|_v = \{\{v+a, c(v)\} : a \in A_v \setminus \{c_v\}\}$.*
3. *$\Diamond(\varphi_\sigma(v)) = \Diamond(\partial_2 \varphi_\sigma(v)) = \Diamond(\sigma|_v) = \uparrow(v) \cap \downarrow(c(v))$.*
4. *For distinct trailing vertices $v \neq v'$, $\varphi_\sigma(v) \cap \varphi_\sigma(v') = \emptyset$ and $\sigma|_v \cap \sigma|_{v'} = \emptyset$.*

*Proof.* Since $\partial_1 \sigma = 0$, $|A_v| = |\sigma|_v|$ is even and nonzero, so $|A_v| \in \{2, 4, 6\}$ and $A_v \setminus \{c_v\} \neq \emptyset$. For every $a \in A_v \setminus \{c_v\}$, we have $0 \prec a \prec c_v \preceq (1, 1, 1)$, so $\{v, v+a, c(v)\} \in \mathrm{St}_2(v) \cap \uparrow(v)$, proving (1).

For (2),
$$\partial_2 \varphi_\sigma(v) = \sum_{a \in A_v \setminus \{c_v\}} \bigl(\{v, v+a\} + \{v, c(v)\} + \{v+a, c(v)\}\bigr).$$
The edges $\{v, v+a\}$ ($a \in A_v \setminus \{c_v\}$) and $\{v+a, c(v)\}$ ($a \in A_v \setminus \{c_v\}$) are all pairwise distinct and distinct from $\{v, c(v)\}$. The edge $\{v, c(v)\}$ appears $|A_v \setminus \{c_v\}|$ times; since $|A_v|$ is even, $|A_v \setminus \{c_v\}|$ is odd if $c_v \in A_v$ and even if $c_v \notin A_v$. Thus the edges of $\partial_2 \varphi_\sigma(v)$ incident to $v$ are precisely $\{\{v, v+a\} : a \in A_v\} = \sigma|_v$, and the remaining edges are $\{\{v+a, c(v)\} : a \in A_v \setminus \{c_v\}\}$.

For (3), $\Delta_0(\sigma|_v) = \{v\} \cup \{v+a : a \in A_v\}$ has infimum $v$ and supremum $c(v)$. Since $A_v \setminus \{c_v\} \neq \emptyset$, $\Delta_0(\varphi_\sigma(v)) = \Delta_0(\sigma|_v) \cup \{c(v)\}$, which also has infimum $v$ and supremum $c(v)$. Since $\sigma|_v \subseteq \partial_2 \varphi_\sigma(v)$ by (2), we have $\Delta_0(\sigma|_v) \subseteq \Delta_0(\partial_2 \varphi_\sigma(v)) \subseteq \Delta_0(\varphi_\sigma(v))$, so all three causal diamonds equal $\uparrow(v) \cap \downarrow(c(v))$. (This satisfies both condition (ii) of [1, Appendix B], written $\Diamond(\partial_k \varphi(v)) = \Diamond(\sigma|_v)$, and condition (ii) of [1, Appendix A], written $\Diamond(\varphi(v)) = \Diamond(\sigma|_v)$.)

For (4), $v$ is the unique $\preceq$-minimum vertex of every face in $\varphi_\sigma(v)$ and of every edge in $\sigma|_v$. $\square$

For any $\sigma \in \widehat{C}_1(\tilde{\mathcal{L}})$ with $\partial_1 \sigma = 0$, setting $\varphi_\sigma(v) := \emptyset$ when $v$ is not trailing, define the one-step correction and updated syndrome:
$$\rho(\sigma) := \sum_{v \in \mathbb{Z}^3} \varphi_\sigma(v) = \bigsqcup_{v \in \mathbb{Z}^3} \varphi_\sigma(v) \in \widehat{C}_2(\tilde{\mathcal{L}}), \qquad S(\sigma) := \sigma + \partial_2 \rho(\sigma) \in \widehat{C}_1(\tilde{\mathcal{L}}).$$
Note that $\partial_1 S(\sigma) = \partial_1 \sigma + \partial_1 \partial_2 \rho(\sigma) = 0$, so the iterates $S^t(\sigma)$ ($t \ge 0$, with $S^0(\sigma) = \sigma$) are well-defined. Also $\rho(\emptyset) = \emptyset$, $S(\emptyset) = \emptyset$, and both $\rho$ and $S$ commute with all $\mathbb{Z}^3$-translations. On $\mathcal{L}_L$ (for $\ell_L \ge 5$), because $\pi$ is a simplicial isomorphism on each $v + \{-1, 0, 1\}^3$ preserving local edge orientations, the same rule defines $\rho_{\mathcal{L}_L}$ and $S_{\mathcal{L}_L}$ on $\mathcal{L}_L$, and for every $\varepsilon \subseteq \Delta_2(\mathcal{L}_L)$ with lift $\tilde{\varepsilon} := \pi^{-1}(\varepsilon) \in \widehat{C}_2(\tilde{\mathcal{L}})$, writing $\sigma_0 := \partial_2 \varepsilon$, $\rho_t := \rho_{\mathcal{L}_L}(\sigma_t)$, $\sigma_{t+1} := \sigma_t + \partial_2 \rho_t$ (so $\sigma_t = \sigma^{(t+1)}$ and $\rho_t = \rho^{(t+1)}$ in [1, Algorithm]), induction on $t$ yields
$$\pi^{-1}(\sigma_t) = S^t(\partial_2 \tilde{\varepsilon}), \qquad \pi^{-1}(\rho_t) = \rho\bigl(S^t(\partial_2 \tilde{\varepsilon})\bigr) \qquad (t \ge 0).$$
(Note also that by Lemma 4(4), no two vertices of $\mathcal{L}_L$ flip the same face in a single step, so $\rho_t$ is both the disjoint union and the $\mathbb{F}_2$-sum of the local sets $\varphi(v)$.)

For any finite nonempty subset $W \subset \mathbb{Z}^3$, define its *simplex size*
$$r(W) := \sum_{i=1}^3 \max_{x \in W} x_i - \min_{x \in W} h(x) = \sum_{\alpha=1}^4 \max_{x \in W} \ell_\alpha(x),$$
where $\ell_i(x) := x_i$ for $i \in \{1, 2, 3\}$ and $\ell_4(x) := -h(x) = -(x_1 + x_2 + x_3)$, so that $\sum_{\alpha=1}^4 \ell_\alpha(x) = 0$ identically. Note that $r(W)$ is translation-invariant, nonnegative (for any $x \in W$, $r(W) \ge \sum_{\alpha=1}^4 \ell_\alpha(x) = 0$), and monotone ($\emptyset \neq W_1 \subseteq W_2 \implies r(W_1) \le r(W_2)$).

**Lemma 5 (Deterministic properties of $r$ and $S$).**
1. *(Subadditivity of $r$.) If $W_1, W_2 \subset \mathbb{Z}^3$ are finite and $W_1 \cap W_2 \neq \emptyset$, then $r(W_1 \cup W_2) \le r(W_1) + r(W_2)$.*
2. *(Additivity on vertex-disjoint 1-cycles.) Let $(\sigma_i)_{i \in I}$ be a family in $\widehat{C}_1(\tilde{\mathcal{L}})$ with $\partial_1 \sigma_i = 0$ and pairwise disjoint vertex sets $V(\sigma_i)$, and put $\sigma := \sum_{i \in I} \sigma_i$. Then $\rho(\sigma) = \sum_{i \in I} \rho(\sigma_i)$ and $S(\sigma) = \sum_{i \in I} S(\sigma_i)$, and for every $x \in \mathbb{Z}^3$ at most $8$ indices $i \in I$ satisfy $x \in V(S(\sigma_i))$.*
3. *(Propagation, vertex-count non-increase, and strict shrinking.) Let $\sigma \in C_1(\tilde{\mathcal{L}})$ satisfy $\partial_1 \sigma = 0$. Then:*
   - *(a) $V(S(\sigma)) \subseteq V(\sigma) + \{0, 1\}^3$;*
   - *(b) $|V(S(\sigma))| \le |V(\sigma)|$;*
   - *(c) if $\sigma \neq \emptyset$, then $|V(\sigma)| \ge 3$ and $r(V(\sigma)) \ge 2$;*
   - *(d) if $S(\sigma) \neq \emptyset$, then $r(V(S(\sigma))) \le r(V(\sigma)) - 1$.*
4. *(Single-face erasure.) For every $f = \{u_0, u_1, u_2\} \in \Delta_2(\tilde{\mathcal{L}})$ with $u_0 \prec u_1 \prec u_2$, we have $V(\partial_2 f) = \{u_0, u_1, u_2\}$, $r(V(\partial_2 f)) = h(u_2) - h(u_0) \in \{2, 3\}$, and $S(\partial_2 f) = \emptyset$.*

*Proof.*
(1) Pick $x \in W_1 \cap W_2$. By translation invariance, $r(W) = \sum_{\alpha=1}^4 \max_{y \in W} \ell_\alpha(y - x)$. For each $\alpha \in \{1, 2, 3, 4\}$, both $a_\alpha := \max_{y \in W_1} \ell_\alpha(y - x)$ and $b_\alpha := \max_{y \in W_2} \ell_\alpha(y - x)$ are at least $\ell_\alpha(0) = 0$, so $\max_{y \in W_1 \cup W_2} \ell_\alpha(y - x) = \max(a_\alpha, b_\alpha) \le a_\alpha + b_\alpha$. Summing over $\alpha$ gives $r(W_1 \cup W_2) \le r(W_1) + r(W_2)$.

(2) Because the sets $V(\sigma_i)$ are pairwise disjoint, each vertex $v \in \mathbb{Z}^3$ lies in at most one $V(\sigma_i)$: if $v \in V(\sigma_i)$, then $\sigma|_v = \sigma_i|_v$ and $\varphi_\sigma(v) = \varphi_{\sigma_i}(v)$; otherwise $\sigma|_v = \emptyset$ and $\varphi_\sigma(v) = \emptyset$. Hence $\rho(\sigma) = \sum_{i \in I} \rho(\sigma_i)$ (a disjoint union by Lemma 4(4)), and taking $\partial_2$ (which commutes with locally finite sums) gives $S(\sigma) = \sum_{i \in I} S(\sigma_i)$. For each $i$, every vertex of $S(\sigma_i)$ lies in $V(\sigma_i) + \{0, 1\}^3$ (since every face in $\varphi_{\sigma_i}(v)$ has vertices in $v + \{0, 1\}^3$ and $v \in V(\sigma_i)$). Thus $x \in V(S(\sigma_i))$ implies $(x - \{0, 1\}^3) \cap V(\sigma_i) \neq \emptyset$. Since $|\{0, 1\}^3| = 8$ and the $V(\sigma_i)$ are pairwise disjoint, at most $8$ indices $i$ satisfy $x \in V(S(\sigma_i))$.

(3) Let $T \subseteq V(\sigma)$ be the set of trailing vertices of $\sigma$. By Lemma 4(2) and 4(4), the sets $\sigma|_v$ ($v \in T$) are pairwise disjoint subsets of $\sigma$, so
$$S(\sigma) = \Bigl(\sigma \setminus \bigsqcup_{v \in T} \sigma|_v\Bigr) + \sum_{v \in T} \bigl\{\, \{v+a, c(v)\} : a \in A_v \setminus \{c_v\} \,\bigr\}.$$
No edge of $\sigma \setminus \bigsqcup_{v \in T} \sigma|_v$ is incident to any $v \in T$, so all its endpoints lie in $V(\sigma) \setminus T$. For each $v \in T$ and $a \in A_v \setminus \{c_v\}$, the edge $\{v, v+a\}$ belongs to $\sigma$ and satisfies $v \prec v+a$, so $v+a$ has a past-directed incident edge in $\sigma$ and is therefore *not* trailing; thus $v+a \in V(\sigma) \setminus T$. Hence
$$V(S(\sigma)) \subseteq \bigl(V(\sigma) \setminus T\bigr) \cup \{c(v) : v \in T\}.$$
Since $c(v) = v + c_v \in v + \{0, 1\}^3$ for every $v \in T \subseteq V(\sigma)$, this gives (a). Since $T \subseteq V(\sigma)$ and $|\{c(v) : v \in T\}| \le |T|$, it also gives
$$|V(S(\sigma))| \le |V(\sigma) \setminus T| + |\{c(v) : v \in T\}| \le |V(\sigma)| - |T| + |T| = |V(\sigma)|,$$
proving (b).

For (c), if $\sigma \neq \emptyset$, then since $\partial_1 \sigma = 0$ and the 1-skeleton of $\tilde{\mathcal{L}}$ is a simple graph, every vertex of $V(\sigma)$ has even degree at least $2$ in $\sigma$, so $|V(\sigma)| \ge 3$. Put $s := \sup V(\sigma)$. If $r(V(\sigma)) \le 1$, then every $x \in V(\sigma)$ satisfies $x \preceq s$ and $h(s) - h(x) \le 1$, so $V(\sigma) \subseteq \{s, s - e_1, s - e_2, s - e_3\}$. Since $|V(\sigma)| \ge 3$, some $s - e_i$ lies in $V(\sigma)$; because every edge of $\tilde{\mathcal{L}}$ joins $\preceq$-comparable vertices, its only possible neighbor in $V(\sigma)$ is $s$, contradicting degree $\ge 2$. Hence $r(V(\sigma)) \ge 2$.

For (d), assume $S(\sigma) \neq \emptyset$ (so $\sigma \neq \emptyset$). For every $v \in T$, $c(v) = \sup \Delta_0(\sigma|_v) \preceq \sup V(\sigma)$, so $\max_{y \in V(S(\sigma))} y_i \le \max_{x \in V(\sigma)} x_i$ for $i = 1, 2, 3$. Let $m := \min_{x \in V(\sigma)} h(x)$. Every $x \in V(\sigma)$ with $h(x) = m$ has $\sigma|_x \neq \emptyset$ and cannot be joined in $\sigma$ to any $u \prec x$ (since $h(u) < m$), so $x \in T$. Thus every $y \in V(\sigma) \setminus T$ satisfies $h(y) \ge m + 1$. Also, for every $v \in T$, $c_v \in P$ gives $h(c(v)) = h(v) + h(c_v) \ge m + 1$. Therefore $\min_{y \in V(S(\sigma))} h(y) \ge m + 1$, and hence $r(V(S(\sigma))) \le r(V(\sigma)) - 1$.

(4) For $f = \{u_0, u_1, u_2\}$ with $u_0 \prec u_1 \prec u_2$, $\partial_2 f = \{\{u_0, u_1\}, \{u_0, u_2\}, \{u_1, u_2\}\}$, so $V(\partial_2 f) = \{u_0, u_1, u_2\}$, $\sup V(\partial_2 f) = u_2$, and $\min_{V(\partial_2 f)} h = h(u_0)$, giving $r(V(\partial_2 f)) = h(u_2) - h(u_0) \in \{2, 3\}$. Both $u_1$ and $u_2$ are incident to past-directed edges from $u_0$, so $u_0$ is the unique trailing vertex, with $(\partial_2 f)|_{u_0} = \{\{u_0, u_1\}, \{u_0, u_2\}\}$ and $c(u_0) = u_2$. Thus $\varphi_{\partial_2 f}(u_0) = \{\{u_0, u_1, u_2\}\} = \{f\}$, and $S(\partial_2 f) = \partial_2 f + \partial_2 f = \emptyset$. $\square$

---

## 4. The Merge-Forest Decomposition and Reduction to a Cluster Event

For any subset $E \subseteq \Delta_2(\tilde{\mathcal{L}})$, define inductively for $t = 0, 1, 2, \dots$ the *pre-merge* and *post-merge* cluster families $\mathfrak{P}_t(E)$ and $\mathfrak{Q}_t(E)$ as follows:
- $\mathfrak{P}_0(E) := \{\{f\} : f \in E\}$.
- Given $\mathfrak{P}_t(E)$, let $\Gamma_t(E)$ be the simple graph with vertex set $\mathfrak{P}_t(E)$ in which distinct $M, M' \in \mathfrak{P}_t(E)$ are adjacent iff $V(S^t(\partial_2 M)) \cap V(S^t(\partial_2 M')) \neq \emptyset$. Set
  $$\mathfrak{Q}_t(E) := \Bigl\{\, \bigsqcup_{M \in \mathcal{C}} M : \mathcal{C} \text{ is a connected component of } \Gamma_t(E) \,\Bigr\}.$$
- Set $\mathfrak{P}_{t+1}(E) := \{N \in \mathfrak{Q}_t(E) : S^{t+1}(\partial_2 N) \neq \emptyset\}$ and $\mathfrak{D}_t(E) := \{N \in \mathfrak{Q}_t(E) : S^{t+1}(\partial_2 N) = \emptyset\}$.

By induction on $t$, $\mathfrak{P}_t(E)$ and $\mathfrak{Q}_t(E)$ each consist of pairwise disjoint nonempty subsets of $E$, every $M \in \mathfrak{P}_t(E)$ satisfies $S^t(\partial_2 M) \neq \emptyset$, the construction commutes with all $\mathbb{Z}^3$-translations, and for every $t \ge 0$,
$$E = \Bigl(\bigsqcup_{s=0}^{t-1} \bigsqcup_{N \in \mathfrak{D}_s(E)} N\Bigr) \sqcup \Bigl(\bigsqcup_{M \in \mathfrak{P}_t(E)} M\Bigr).$$

For a finite nonempty $M \subset \Delta_2(\tilde{\mathcal{L}})$ with $S^t(\partial_2 M) \neq \emptyset$, write
$$V_t(M) := V(S^t(\partial_2 M)), \qquad n_t(M) := |V_t(M)| - 1, \qquad r_t(M) := r(V_t(M)),$$
and for any finite nonempty $W \subset \mathbb{Z}^3$, write $\mathrm{diam}_\infty(W) := \max_{x, y \in W} \|x - y\|_\infty$. Define the families of *irreducible* finite clusters:
$$\mathcal{P}_t := \{M \subset \Delta_2(\tilde{\mathcal{L}}) \text{ finite} : \mathfrak{P}_t(M) = \{M\}\}, \qquad \mathcal{Q}_t := \{N \subset \Delta_2(\tilde{\mathcal{L}}) \text{ finite} : \mathfrak{Q}_t(N) = \{N\}\}.$$
Since $\mathfrak{P}_0(\emptyset) = \emptyset$, every element of $\mathcal{P}_t$ or $\mathcal{Q}_t$ is nonempty. Moreover, $\mathcal{P}_0 = \{\{f\} : f \in \Delta_2(\tilde{\mathcal{L}})\}$, and for $t \ge 0$, if $N \in \mathcal{P}_{t+1}$ then $N \in \mathfrak{P}_{t+1}(N) \subseteq \mathfrak{Q}_t(N)$; since $\mathfrak{Q}_t(N)$ consists of pairwise disjoint nonempty subsets of $N$, we have $\mathfrak{Q}_t(N) = \{N\}$ (so $N \in \mathcal{Q}_t$) and $S^{t+1}(\partial_2 N) \neq \emptyset$ (hence also $S^t(\partial_2 N) \neq \emptyset$).

**Lemma 6 (Restriction and exact syndrome decomposition).** *Let $E \subseteq \Delta_2(\tilde{\mathcal{L}})$ be arbitrary and let $t \ge 0$.*
1. *If $B \subseteq E$ is a union of a subset of $\mathfrak{P}_t(E)$ (respectively, of $\mathfrak{Q}_t(E)$), then $\mathfrak{P}_s(B) = \{M \in \mathfrak{P}_s(E) : M \subseteq B\}$ for all $0 \le s \le t$, and $\mathfrak{Q}_s(B) = \{N \in \mathfrak{Q}_s(E) : N \subseteq B\}$ for all $0 \le s < t$ (respectively, for all $0 \le s \le t$). In particular, every finite $M \in \mathfrak{P}_t(E)$ belongs to $\mathcal{P}_t$, and every finite $N \in \mathfrak{Q}_t(E)$ belongs to $\mathcal{Q}_t$.*
2. *The sum $S^t(\partial_2 E) = \sum_{M \in \mathfrak{P}_t(E)} S^t(\partial_2 M)$ holds and is locally finite (each vertex lies in $V(S^t(\partial_2 M))$ for at most $36$ clusters $M \in \mathfrak{P}_t(E)$). Furthermore, the sets $V(S^t(\partial_2 N))$ ($N \in \mathfrak{Q}_t(E)$) are pairwise disjoint, and $\rho(S^t(\partial_2 E)) = \sum_{N \in \mathfrak{Q}_t(E)} \rho(S^t(\partial_2 N))$.*

*Proof.*
(1) Because $\mathfrak{P}_{s+1}(E) \subseteq \mathfrak{Q}_s(E)$ and each element of $\mathfrak{Q}_s(E)$ is a union of elements of $\mathfrak{P}_s(E)$, downward induction from $t$ to $0$ shows that $B$ is a union of a subset $\mathcal{A}_s \subseteq \mathfrak{P}_s(E)$ for every $0 \le s \le t$, and of a subset $\mathcal{B}_s \subseteq \mathfrak{Q}_s(E)$ for every $0 \le s < t$ (and also $s = t$ when $B$ is a union of elements of $\mathfrak{Q}_t(E)$). Since the members of $\mathfrak{P}_s(E)$ (resp. $\mathfrak{Q}_s(E)$) are pairwise disjoint and nonempty, $\mathcal{A}_s = \{M \in \mathfrak{P}_s(E) : M \subseteq B\}$ and $\mathcal{B}_s = \{N \in \mathfrak{Q}_s(E) : N \subseteq B\}$.

Now induct upward on $s$. For $s = 0$, $\mathfrak{P}_0(B) = \{\{f\} : f \in B\} = \mathcal{A}_0$. Whenever $\mathfrak{P}_s(B) = \mathcal{A}_s$ and $B = \bigsqcup \mathcal{B}_s$, the graph $\Gamma_s(B)$ is the induced subgraph of $\Gamma_s(E)$ on $\mathcal{A}_s$; since $\mathcal{A}_s$ is the exact union of the connected components of $\Gamma_s(E)$ corresponding to $\mathcal{B}_s$, no edge of $\Gamma_s(E)$ connects $\mathcal{A}_s$ to $\mathfrak{P}_s(E) \setminus \mathcal{A}_s$, so $\mathfrak{Q}_s(B) = \mathcal{B}_s$. For $s < t$, this in turn gives $\mathfrak{P}_{s+1}(B) = \{N \in \mathcal{B}_s : S^{s+1}(\partial_2 N) \neq \emptyset\} = \{N \in \mathfrak{P}_{s+1}(E) : N \subseteq B\} = \mathcal{A}_{s+1}$. Taking $B = M \in \mathfrak{P}_t(E)$ (resp. $B = N \in \mathfrak{Q}_t(E)$) yields $\mathfrak{P}_t(M) = \{M\}$ (resp. $\mathfrak{Q}_t(N) = \{N\}$).

(2) We prove the first statement simultaneously for all $E \subseteq \Delta_2(\tilde{\mathcal{L}})$ by induction on $t$. For $t = 0$, $S^0(\partial_2 E) = \partial_2 E = \sum_{f \in E} \partial_2 f$, and each vertex $x$ lies in $V(\partial_2 f)$ for at most $|\mathrm{St}_2(x)| = 36$ faces $f$.

Suppose the first statement holds at step $t$ for all subsets of $\Delta_2(\tilde{\mathcal{L}})$. Fix $E$. For each $N \in \mathfrak{Q}_t(E)$, applying (1) and the induction hypothesis to $N$ gives
$$S^t(\partial_2 N) = \sum_{M \in \mathfrak{P}_t(N)} S^t(\partial_2 M), \qquad \mathfrak{P}_t(N) = \{M \in \mathfrak{P}_t(E) : M \subseteq N\}.$$
Hence $V(S^t(\partial_2 N)) \subseteq U_t(N) := \bigcup_{M \in \mathfrak{P}_t(N)} V(S^t(\partial_2 M))$. Since the families $\mathfrak{P}_t(N)$ ($N \in \mathfrak{Q}_t(E)$) are the distinct connected components of $\Gamma_t(E)$, the sets $U_t(N)$ — and hence the sets $V(S^t(\partial_2 N))$ — are pairwise disjoint. Grouping the locally finite sum $S^t(\partial_2 E) = \sum_{M \in \mathfrak{P}_t(E)} S^t(\partial_2 M)$ by connected components gives $S^t(\partial_2 E) = \sum_{N \in \mathfrak{Q}_t(E)} S^t(\partial_2 N)$. By Lemma 5(2),
$$\rho(S^t(\partial_2 E)) = \sum_{N \in \mathfrak{Q}_t(E)} \rho(S^t(\partial_2 N))$$
and
$$S^{t+1}(\partial_2 E) = \sum_{N \in \mathfrak{Q}_t(E)} S^{t+1}(\partial_2 N) = \sum_{N \in \mathfrak{P}_{t+1}(E)} S^{t+1}(\partial_2 N),$$
with each vertex lying in $V(S^{t+1}(\partial_2 N))$ for at most $8 \le 36$ clusters $N \in \mathfrak{P}_{t+1}(E)$. This completes the induction. $\square$

For any $t \ge 0$, call a finite nonempty collection $\mathcal{S} = \{M_1, \dots, M_s\}$ of pairwise disjoint elements of $\mathcal{P}_t$ a *connected $t$-family* if the intersection graph of $\{V_t(M_1), \dots, V_t(M_s)\}$ is connected. Write $M^*(\mathcal{S}) := \bigsqcup_{i=1}^s M_i$ and $U(\mathcal{S}) := \bigcup_{i=1}^s V_t(M_i)$.

**Lemma 7 (Diameter, lifetime, and merge bounds).** *For every $t \ge 0$:*
1. *Every $M \in \mathcal{P}_t$ satisfies $V_t(M) \subseteq \Delta_0(M) + \{0, 1, \dots, t\}^3$ and*
   $$\mathrm{diam}_\infty(\Delta_0(M)) + r_t(M) + t \le 4 |M|.$$
2. *Every connected $t$-family $\mathcal{S} = \{M_1, \dots, M_s\}$ satisfies*
   $$|U(\mathcal{S})| - 1 \le \sum_{i=1}^s n_t(M_i), \qquad r(U(\mathcal{S})) \le \sum_{i=1}^s r_t(M_i),$$
   *and*
   $$\mathrm{diam}_\infty\bigl(\Delta_0(M^*(\mathcal{S}))\bigr) + r(U(\mathcal{S})) + t \le 4 |M^*(\mathcal{S})|.$$

*Proof.* We induct on $t$. For $t = 0$, every $M \in \mathcal{P}_0$ is a singleton $\{f\}$; we have $V_0(M) = \Delta_0(f)$, $\mathrm{diam}_\infty(\Delta_0(f)) = 1$, and $r_0(M) \le 3$ by Lemma 5(4), so $1 + r_0(M) + 0 \le 4 = 4|M|$, proving (1) at $t = 0$.

Assume (1) holds at step $t$, and let $\mathcal{S} = \{M_1, \dots, M_s\}$ be a connected $t$-family. Since the intersection graph is connected, we may order $\mathcal{S}$ so that for each $j \in \{2, \dots, s\}$, writing $A_{j-1} := \bigsqcup_{i=1}^{j-1} M_i$ and $W_{j-1} := \bigcup_{i=1}^{j-1} V_t(M_i)$, there exists $x \in W_{j-1} \cap V_t(M_j)$. We verify the three bounds of (2) for $(A_j, W_j)$ by induction on $j$. For $j = 1$ they hold by (1). For $j \ge 2$:
- $|W_j| = |W_{j-1} \cup V_t(M_j)| \le |W_{j-1}| + |V_t(M_j)| - 1$, so $|W_j| - 1 \le (|W_{j-1}| - 1) + n_t(M_j)$.
- $r(W_j) \le r(W_{j-1}) + r_t(M_j)$ by Lemma 5(1).
- By (1), $x = u + \delta_1 = v + \delta_2$ for some $u \in \Delta_0(A_{j-1})$, $v \in \Delta_0(M_j)$, and $\delta_1, \delta_2 \in \{0, \dots, t\}^3$, so $\|u - v\|_\infty = \|\delta_2 - \delta_1\|_\infty \le t$. By the triangle inequality, $\mathrm{diam}_\infty(\Delta_0(A_j)) \le \mathrm{diam}_\infty(\Delta_0(A_{j-1})) + t + \mathrm{diam}_\infty(\Delta_0(M_j))$. Adding $r(W_j) \le r(W_{j-1}) + r_t(M_j)$ and $t$ gives
  $$\mathrm{diam}_\infty(\Delta_0(A_j)) + r(W_j) + t \le \bigl(\mathrm{diam}_\infty(\Delta_0(A_{j-1})) + r(W_{j-1}) + t\bigr) + \bigl(\mathrm{diam}_\infty(\Delta_0(M_j)) + r_t(M_j) + t\bigr) \le 4|A_{j-1}| + 4|M_j| = 4|A_j|,$$
  since $A_{j-1}$ and $M_j$ are disjoint.

This proves (2) at step $t$. Now let $N \in \mathcal{P}_{t+1}$. Then $N \in \mathcal{Q}_t$ and $S^{t+1}(\partial_2 N) \neq \emptyset$, so $S^t(\partial_2 N) \neq \emptyset$. By Lemma 6(1)–(2), $\mathcal{S} := \mathfrak{P}_t(N)$ is a connected $t$-family with $M^*(\mathcal{S}) = N$ and $V_t(N) \subseteq U(\mathcal{S})$. By (1) and Lemma 5(3a), $V_{t+1}(N) \subseteq V_t(N) + \{0, 1\}^3 \subseteq U(\mathcal{S}) + \{0, 1\}^3 \subseteq \Delta_0(N) + \{0, \dots, t+1\}^3$. By Lemma 5(3d) and monotonicity of $r$, $r_{t+1}(N) \le r_t(N) - 1 \le r(U(\mathcal{S})) - 1$. Therefore, by (2),
$$\mathrm{diam}_\infty(\Delta_0(N)) + r_{t+1}(N) + (t + 1) \le \mathrm{diam}_\infty(\Delta_0(N)) + r(U(\mathcal{S})) + t \le 4|N|,$$
proving (1) at step $t + 1$. $\square$

For integers $t \ge 0$ and $K \ge 1$ and a vertex $x \in \mathbb{Z}^3$, let $\mathfrak{F}_{t, x}^{(K)}$ denote the set of all connected $t$-families $\mathcal{S}$ with $|M^*(\mathcal{S})| \le K$ and $x \in U(\mathcal{S})$.

**Lemma 8 (Reduction of decoder failure).** *Assume $\min(\ell_L, L) \ge 32$, and set $K_L := \lfloor \min(\ell_L, L)/16 \rfloor \ge 2$, $K := 2 K_L - 2 \ge K_L$, and $t^* := 4 K_L$. Fix a fundamental domain $F_L \subset \mathbb{Z}^3$ of $\mathbb{Z}^3 / \Lambda_L$ (so $|F_L| = |\Delta_0(\mathcal{L}_L)|$). For every $\varepsilon \subseteq \Delta_2(\mathcal{L}_L)$ with lift $\tilde{\varepsilon} = \pi^{-1}(\varepsilon)$:*
1. *If the Sweep Decoder with the supremum-cone rule and $T_{\max} = L$ fails on $\varepsilon$, then there exist $t \in \{0, 1, \dots, t^* - 1\}$, $x_0 \in F_L$, and $\mathcal{S} \in \mathfrak{F}_{t, x_0}^{(K)}$ such that $K_L \le |M^*(\mathcal{S})| \le K$ and $M^*(\mathcal{S}) \subseteq \tilde{\varepsilon}$.*
2. *For every $t \ge 0$, $x_0 \in \mathbb{Z}^3$, and $\mathcal{S} \in \mathfrak{F}_{t, x_0}^{(K)}$, the projection $\pi$ is injective on $M^*(\mathcal{S})$.*

*Proof.* Note first that $\ell_L \ge 32 \ge 5$, so $\mathcal{L}_L$ and the lifted dynamics are well-defined, and $t^* = 4 K_L \le L/4 \le L - 1 = T_{\max} - 1$.

For (2), let $\mathcal{S} \in \mathfrak{F}_{t, x_0}^{(K)}$. Pick any $M_1 \in \mathcal{S}$; by Lemma 5(3c), $r(U(\mathcal{S})) \ge r_t(M_1) \ge 2$. By Lemma 7(2),
$$\mathrm{diam}_\infty\bigl(\Delta_0(M^*(\mathcal{S}))\bigr) \le 4 |M^*(\mathcal{S})| - r(U(\mathcal{S})) - t \le 4(2 K_L - 2) - 2 = 8 K_L - 10.$$
For any distinct $u, v \in \Delta_0(M^*(\mathcal{S}))$, Lemma 2 gives $d(u, v) \le 2 \|u - v\|_\infty \le 16 K_L - 20 < 16 K_L \le \ell_L$, so $u - v \notin \Lambda_L$. Thus $\pi$ is injective on $\Delta_0(M^*(\mathcal{S}))$, and therefore injective on the face set $M^*(\mathcal{S})$.

For (1), consider two cases for the merge-forest of $\tilde{\varepsilon}$.

*Case A: There exists $t \in \{0, 1, \dots, t^* - 1\}$ such that some $N \in \mathfrak{Q}_t(\tilde{\varepsilon})$ has $|N| \ge K_L$ (including $|N| = \infty$).* Let $t$ be the smallest such index. Then every $M \in \mathfrak{P}_t(\tilde{\varepsilon})$ is finite with $|M| \le K_L - 1$ (for $t = 0$, $|M| = 1 \le K_L - 1$ since $K_L \ge 2$; for $t \ge 1$, $\mathfrak{P}_t(\tilde{\varepsilon}) \subseteq \mathfrak{Q}_{t-1}(\tilde{\varepsilon})$ and we use minimality of $t$). By Lemma 6(1), every $M \in \mathfrak{P}_t(\tilde{\varepsilon})$ belongs to $\mathcal{P}_t$. Let $\mathcal{C}$ be the connected component of $\Gamma_t(\tilde{\varepsilon})$ with $\bigsqcup_{M \in \mathcal{C}} M = N$, so $\sum_{M \in \mathcal{C}} |M| \ge K_L$. Starting from a single element $M_1 \in \mathcal{C}$ and repeatedly adjoining an element of $\mathcal{C}$ adjacent in $\Gamma_t(\tilde{\varepsilon})$ to at least one already-chosen element (always possible while the chosen subset is a proper subset of the connected component $\mathcal{C}$), stop at the first step $s$ at which $\sum_{i=1}^s |M_i| \ge K_L$. Since $\sum_{i=1}^{s-1} |M_i| \le K_L - 1$ and $|M_s| \le K_L - 1$, the resulting connected $t$-family $\mathcal{S}_0 := \{M_1, \dots, M_s\}$ satisfies
$$K_L \le |M^*(\mathcal{S}_0)| \le 2 K_L - 2 = K, \qquad M^*(\mathcal{S}_0) \subseteq \tilde{\varepsilon}.$$
Pick any $x \in U(\mathcal{S}_0)$ and the unique $\lambda \in \Lambda_L$ such that $x_0 := x + \lambda \in F_L$. By translation invariance of $\mathcal{P}_t$ and $\Lambda_L$-invariance of $\tilde{\varepsilon}$, $\mathcal{S} := \{M_i + \lambda : 1 \le i \le s\}$ belongs to $\mathfrak{F}_{t, x_0}^{(K)}$ and satisfies $K_L \le |M^*(\mathcal{S})| \le K$ and $M^*(\mathcal{S}) \subseteq \tilde{\varepsilon}$.

*Case B: For every $t \in \{0, 1, \dots, t^* - 1\}$ and every $N \in \mathfrak{Q}_t(\tilde{\varepsilon})$, $|N| \le K_L - 1$.* We show the decoder succeeds (so Case B cannot occur when the decoder fails). First, every $M \in \mathfrak{P}_{t^*}(\tilde{\varepsilon}) \subseteq \mathfrak{Q}_{t^*-1}(\tilde{\varepsilon})$ lies in $\mathcal{P}_{t^*}$ and has $|M| \le K_L - 1$, which by Lemma 7(1) would force $t^* \le 4|M| \le 4 K_L - 4 < t^*$, a contradiction. Thus $\mathfrak{P}_{t^*}(\tilde{\varepsilon}) = \emptyset$. By Lemma 6(2), $\pi^{-1}(\sigma_{t^*}) = S^{t^*}(\partial_2 \tilde{\varepsilon}) = \emptyset$, so $\sigma_{t^*} = \emptyset$.

In [1, Algorithm], $\sigma^{(t^*+1)} = \sigma_{t^*} = \emptyset$ with $t^* + 1 \le L = T_{\max}$. Hence the loop terminates at the smallest $T \in \{1, \dots, t^* + 1\}$ with $\sigma^{(T)} = \emptyset$ (after $T - 1 \le t^* < T_{\max}$ applications of the Sweep Rule), satisfies $T \le T_{\max}$ (so it does not return `FAIL`), and outputs $\rho = \sum_{s=0}^{T-2} \rho_s$. Since $\sigma_s = \emptyset$ and hence $\rho_s = \emptyset$ for all $s \ge T - 1$, we have $\rho = \sum_{s=0}^{t^*-1} \rho_s$.

It remains to verify that $\varepsilon + \rho \in \mathrm{im}\,\partial_3$. Because $\mathfrak{P}_{t^*}(\tilde{\varepsilon}) = \emptyset$, the family $\mathfrak{D} := \bigsqcup_{t=0}^{t^*-1} \mathfrak{D}_t(\tilde{\varepsilon})$ is a $\Lambda_L$-invariant partition of $\tilde{\varepsilon}$ into finite nonempty sets (each of size $\le K_L - 1$). Since every $N \in \mathfrak{D}$ is finite and nonempty, $\Lambda_L$ acts freely on $\mathfrak{D}$ ($N + \lambda = N$ implies $\lambda = 0$). Choose one representative from each $\Lambda_L$-orbit in $\mathfrak{D}$, forming a set $\mathcal{R}$; it is finite because $|\mathcal{R}| \le |\tilde{\varepsilon} / \Lambda_L| = |\varepsilon| < \infty$.

For each $N \in \mathfrak{D}_t(\tilde{\varepsilon})$ ($0 \le t \le t^* - 1$) and each $s \in \{0, \dots, t^* - 1\}$, put $\tilde{\rho}_s(N) := \rho(S^s(\partial_2 N)) \in C_2(\tilde{\mathcal{L}})$. Note that since $S^{t+1}(\partial_2 N) = \emptyset$, we have $S^s(\partial_2 N) = \emptyset$ and $\tilde{\rho}_s(N) = \emptyset$ for all $s > t$. For $0 \le s \le t$, Lemma 6(1)–(2) applied to $N \in \mathfrak{Q}_t(\tilde{\varepsilon})$ yields $\tilde{\rho}_s(N) = \sum_{B \in \mathfrak{Q}_s(\tilde{\varepsilon}),\, B \subseteq N} \rho(S^s(\partial_2 B))$. Moreover, every $B \in \mathfrak{Q}_s(\tilde{\varepsilon})$ is contained in a unique $N \in \bigsqcup_{t=s}^{t^*-1} \mathfrak{D}_t(\tilde{\varepsilon})$ (since $\mathfrak{Q}_s(\tilde{\varepsilon}) = \mathfrak{D}_s(\tilde{\varepsilon}) \sqcup \mathfrak{P}_{s+1}(\tilde{\varepsilon})$ and $\mathfrak{P}_{t^*}(\tilde{\varepsilon}) = \emptyset$). Therefore, by Lemma 6(2), for every $s \in \{0, \dots, t^* - 1\}$,
$$\pi^{-1}(\rho_s) = \sum_{B \in \mathfrak{Q}_s(\tilde{\varepsilon})} \rho(S^s(\partial_2 B)) = \sum_{N' \in \mathfrak{D}} \tilde{\rho}_s(N'),$$
a locally finite sum (in fact, a disjoint union by Lemma 4(4)). Note also that $\tilde{\rho}_s(N + \lambda) = \tilde{\rho}_s(N) + \lambda$ for all $\lambda \in \Lambda_L$.

For any face $f \in \Delta_2(\mathcal{L}_L)$ with a chosen lift $\tilde{f} \in \pi^{-1}(f)$, the $\mathbb{F}_2$-coefficient of $f$ in $\sum_{N \in \mathcal{R}} \pi_*(N)$ is
$$\sum_{N \in \mathcal{R}} \sum_{\lambda \in \Lambda_L} \mathbf{1}_{\tilde{f} + \lambda \in N} = \sum_{N \in \mathcal{R}} \sum_{\lambda \in \Lambda_L} \mathbf{1}_{\tilde{f} \in N - \lambda} = \sum_{N' \in \mathfrak{D}} \mathbf{1}_{\tilde{f} \in N'} = \mathbf{1}_{\tilde{f} \in \tilde{\varepsilon}} = \mathbf{1}_{f \in \varepsilon} \pmod 2,$$
because $\Lambda_L$ acts freely on $\mathfrak{D}$ and $\mathfrak{D}$ partitions $\tilde{\varepsilon}$. By the same identity applied to $\tilde{\rho}_s(N)$, $\sum_{N \in \mathcal{R}} \pi_*(\tilde{\rho}_s(N)) = \rho_s$ for each $0 \le s \le t^* - 1$. Setting $\tilde{\rho}(N) := \sum_{s=0}^{t^*-1} \tilde{\rho}_s(N) \in C_2(\tilde{\mathcal{L}})$, we obtain
$$\partial_2\bigl(N + \tilde{\rho}(N)\bigr) = \partial_2 N + \sum_{s=0}^{t^*-1} \partial_2 \rho\bigl(S^s(\partial_2 N)\bigr) = S^{t^*}(\partial_2 N) = \emptyset.$$
By Lemma 3, for each $N \in \mathcal{R}$ there exists $\beta_N \in C_3(\tilde{\mathcal{L}})$ with $N + \tilde{\rho}(N) = \partial_3 \beta_N$. Summing over $N \in \mathcal{R}$ gives
$$\varepsilon + \rho = \sum_{N \in \mathcal{R}} \pi_*\bigl(N + \tilde{\rho}(N)\bigr) = \sum_{N \in \mathcal{R}} \pi_*(\partial_3 \beta_N) = \partial_3\!\left(\sum_{N \in \mathcal{R}} \pi_*(\beta_N)\right) \in \mathrm{im}\,\partial_3.$$
(Note that this covers zero-syndrome errors as well: if $\varepsilon$ is a nontrivial 2-cycle, Case B is impossible, so its lift already triggers Case A at $t = 0$.) $\square$

---

## 5. Generating-Function Bound via Bipartite Spanning Trees

Fix real numbers $q > 0$ and $y > 1$, and an integer $K \ge 1$. For each $t \ge 0$, write $\mathcal{P}_t^{(\le K)} := \{M \in \mathcal{P}_t : |M| \le K\}$. For any $x \in \mathbb{Z}^3$, the set $\{M \in \mathcal{P}_t^{(\le K)} : x \in V_t(M)\}$ is finite: by Lemma 7(1), $x \in \Delta_0(M) + \{0, \dots, t\}^3$ and $\mathrm{diam}_\infty(\Delta_0(M)) \le 4K$, so $\Delta_0(M) \subseteq x + \{-t - 4K, \dots, 4K\}^3$.

For $z \ge 1$, define the finite, non-decreasing function
$$U_t^{(K)}(z) := \sum_{\substack{M \in \mathcal{P}_t^{(\le K)} \\ 0 \in V_t(M)}} q^{|M|} z^{n_t(M)} y^{r_t(M)}.$$
By translation invariance, replacing $0$ by any $x \in \mathbb{Z}^3$ leaves $U_t^{(K)}(z)$ unchanged. At $t = 0$, since $K \ge 1$, $\mathcal{P}_0^{(\le K)} = \mathcal{P}_0$, and $\{M \in \mathcal{P}_0 : 0 \in V_0(M)\} = \{\{f\} : f \in \mathrm{St}_2(0)\}$. By Lemma 1(2) and Lemma 5(4), every such face has $n_0(\{f\}) = 2$, with $18$ faces of $r_0 = 2$ and $18$ of $r_0 = 3$, so
$$U_0^{(K)}(z) = 18\, q\, z^2 (y^2 + y^3). \tag{1}$$

**Lemma 9 (One-step tree bound).** *Fix $t \ge 0$, $z \ge 1$, and $h \ge 0$ such that $U_t^{(K)}(z e^h) \le h$. Then:*
1. *$\displaystyle \sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} z^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le e^h - 1$.*
2. *If $t = 0$, then $\displaystyle \sum_{\substack{\mathcal{S} \in \mathfrak{F}_{0, 0}^{(K)} \\ |\mathcal{S}| \ge 2}} q^{|M^*(\mathcal{S})|} z^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le e^h - 1 - U_0^{(K)}(z)$.*
3. *Consequently, $U_1^{(K)}(z) \le \frac{1}{y}\bigl(e^h - 1 - U_0^{(K)}(z)\bigr)$ when $t = 0$, and $U_{t+1}^{(K)}(z) \le \frac{1}{y}(e^h - 1)$ for all $t \ge 1$.*

*Proof.* For each $x \in \mathbb{Z}^3$ and integer $m \ge 0$, define recursively a finite set $\mathfrak{T}_{t, x}^{(m)}$ of rooted decorated trees: set $\mathfrak{T}_{t, x}^{(0)} := \emptyset$, and for $m \ge 1$ let $\mathfrak{T}_{t, x}^{(m)}$ be the set of all pairs $\tau = \bigl(M_0, (C(x'))_{x' \in V_t(M_0) \setminus \{x\}}\bigr)$ where $M_0 \in \mathcal{P}_t^{(\le K)}$ satisfies $x \in V_t(M_0)$ and each $C(x')$ is a (possibly empty) subset of $\mathfrak{T}_{t, x'}^{(m-1)}$. Define the weight of $\tau$ recursively by
$$w(\tau) := q^{|M_0|} z^{n_t(M_0)} y^{r_t(M_0)} \prod_{x' \in V_t(M_0) \setminus \{x\}} \prod_{\tau' \in C(x')} w(\tau'),$$
and set $H_m := \sum_{\tau \in \mathfrak{T}_{t, x}^{(m)}} w(\tau)$ (finite, and independent of $x$ by translation invariance).

We claim $H_m \le h$ for all $m \ge 0$. For $m = 0$, $H_0 = 0 \le h$. Assuming $H_{m-1} \le h$ for some $m \ge 1$, expanding the sum over subsets $C(x') \subseteq \mathfrak{T}_{t, x'}^{(m-1)}$ and applying $1 + u \le e^u$ ($u \ge 0$) gives
$$\begin{aligned}
H_m &= \sum_{\substack{M_0 \in \mathcal{P}_t^{(\le K)} \\ 0 \in V_t(M_0)}} q^{|M_0|} z^{n_t(M_0)} y^{r_t(M_0)} \prod_{x' \in V_t(M_0) \setminus \{0\}} \prod_{\tau' \in \mathfrak{T}_{t, x'}^{(m-1)}} \bigl(1 + w(\tau')\bigr) \\
&\le \sum_{\substack{M_0 \in \mathcal{P}_t^{(\le K)} \\ 0 \in V_t(M_0)}} q^{|M_0|} z^{n_t(M_0)} y^{r_t(M_0)} \bigl(e^{H_{m-1}}\bigr)^{|V_t(M_0) \setminus \{0\}|} \\
&= U_t^{(K)}\bigl(z e^{H_{m-1}}\bigr) \le U_t^{(K)}(z e^h) \le h,
\end{aligned}$$
since $|V_t(M_0) \setminus \{0\}| = n_t(M_0)$ and $U_t^{(K)}$ is non-decreasing.

Now let $\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}$. Every $M \in \mathcal{S}$ is nonempty with $|M| \le |M^*(\mathcal{S})| \le K$, so $M \in \mathcal{P}_t^{(\le K)}$ and $|\mathcal{S}| \le K$. Form the bipartite graph $G_{\mathcal{S}}$ on vertex set $\mathcal{S} \sqcup U(\mathcal{S})$ with an edge $\{M, x\}$ iff $x \in V_t(M)$. Because the intersection graph of $\{V_t(M) : M \in \mathcal{S}\}$ is connected and every $x \in U(\mathcal{S})$ belongs to some $V_t(M)$, $G_{\mathcal{S}}$ is connected. Choose a spanning tree $T_{\mathcal{S}}$ of $G_{\mathcal{S}}$ rooted at $0 \in U(\mathcal{S})$ and orient all its edges away from $0$. For each $M \in \mathcal{S}$ with parent vertex $x \in V_t(M)$ in $T_{\mathcal{S}}$, define recursively $\tau(M) := \bigl(M, (C_M(x'))_{x' \in V_t(M) \setminus \{x\}}\bigr)$, where $C_M(x') := \{\tau(M') : M' \text{ is a child of } x' \text{ in } T_{\mathcal{S}}\}$ if $x'$ is a child of $M$ in $T_{\mathcal{S}}$, and $C_M(x') := \emptyset$ otherwise. Notice that:
- distinct children $M'$ of $x'$ yield distinct trees $\tau(M')$ (their root clusters $M'$ differ);
- by induction on the number $s_M \le |\mathcal{S}| \le K$ of clusters in the subtree of $T_{\mathcal{S}}$ rooted at $M$, we have $\tau(M) \in \mathfrak{T}_{t, x}^{(s_M)} \subseteq \mathfrak{T}_{t, x}^{(K)}$ (since $\mathfrak{T}_{t, x}^{(0)} \subseteq \mathfrak{T}_{t, x}^{(1)} \subseteq \dots$);
- setting $\Psi(\mathcal{S}) := \{\tau(M) : M \text{ is a child of } 0 \text{ in } T_{\mathcal{S}}\}$, we obtain a nonempty subset $\Psi(\mathcal{S}) \subseteq \mathfrak{T}_{t, 0}^{(K)}$ (nonempty because $\mathcal{S} \neq \emptyset$ and $T_{\mathcal{S}}$ is connected);
- every $M \in \mathcal{S}$ appears as the root cluster of a unique node across the trees in $\Psi(\mathcal{S})$, so $\mathcal{S}$ is uniquely recovered from $\Psi(\mathcal{S})$ (hence $\Psi$ is injective), and $\prod_{\tau \in \Psi(\mathcal{S})} w(\tau) = \prod_{M \in \mathcal{S}} q^{|M|} z^{n_t(M)} y^{r_t(M)}$.

Since the elements of $\mathcal{S}$ are pairwise disjoint, $|M^*(\mathcal{S})| = \sum_{M \in \mathcal{S}} |M|$. By Lemma 7(2) and $z \ge 1$, $y > 1$,
$$q^{|M^*(\mathcal{S})|} z^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le \prod_{M \in \mathcal{S}} q^{|M|} z^{n_t(M)} y^{r_t(M)} = \prod_{\tau \in \Psi(\mathcal{S})} w(\tau).$$
Summing over $\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}$ and using injectivity of $\Psi$, nonnegativity of $w$, and $1 + u \le e^u$:
$$\sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} z^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le \sum_{\emptyset \neq C \subseteq \mathfrak{T}_{t, 0}^{(K)}} \prod_{\tau \in C} w(\tau) = \prod_{\tau \in \mathfrak{T}_{t, 0}^{(K)}} \bigl(1 + w(\tau)\bigr) - 1 \le e^{H_K} - 1 \le e^h - 1,$$
proving (1).

For (2), when $t = 0$, each face $f \in \mathrm{St}_2(0)$ yields a singleton family $\mathcal{S}_f = \{\{f\}\} \in \mathfrak{F}_{0, 0}^{(K)}$ whose image $\Psi(\mathcal{S}_f) = \{\tau_f\}$ consists of the single childless tree $\tau_f$ with root $\{f\}$ and weight $w(\tau_f) = q z^{n_0(\{f\})} y^{r_0(\{f\})}$. These 36 sets $\{\tau_f\}$ are pairwise distinct and disjoint from $\{\Psi(\mathcal{S}) : \mathcal{S} \in \mathfrak{F}_{0, 0}^{(K)},\, |\mathcal{S}| \ge 2\}$ by injectivity of $\Psi$, and their weights sum to $U_0^{(K)}(z)$. Subtracting them from the sum over all nonempty $C \subseteq \mathfrak{T}_{0, 0}^{(K)}$ yields
$$\sum_{\substack{\mathcal{S} \in \mathfrak{F}_{0, 0}^{(K)} \\ |\mathcal{S}| \ge 2}} q^{|M^*(\mathcal{S})|} z^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le \prod_{\tau \in \mathfrak{T}_{0, 0}^{(K)}} \bigl(1 + w(\tau)\bigr) - 1 - U_0^{(K)}(z) \le e^h - 1 - U_0^{(K)}(z).$$

For (3), the group $\mathbb{Z}^3$ acts freely by translation on $\mathcal{P}_{t+1}^{(\le K)}$ (each $N$ is finite and nonempty), and the set of orbits $\mathcal{P}_{t+1}^{(\le K)} / \mathbb{Z}^3$ is finite (since every orbit has a representative with $0 \in V_{t+1}(N)$). For each $N \in \mathcal{P}_{t+1}^{(\le K)}$, we have $N \in \mathcal{Q}_t$ and $S^{t+1}(\partial_2 N) \neq \emptyset$, so $S^t(\partial_2 N) \neq \emptyset$. By Lemma 6(1)–(2), $\mathcal{S}(N) := \mathfrak{P}_t(N)$ is a connected $t$-family with $M^*(\mathcal{S}(N)) = N$ and $V_t(N) \subseteq U(\mathcal{S}(N))$; the map $N \mapsto \mathcal{S}(N)$ is translation-equivariant and injective (as $N = M^*(\mathcal{S}(N))$). By Lemma 5(3b), 5(3d), and monotonicity of $r$,
$$|V_{t+1}(N)| \le |V_t(N)| \le |U(\mathcal{S}(N))|, \qquad n_{t+1}(N) \le |U(\mathcal{S}(N))| - 1, \qquad r_{t+1}(N) \le r_t(N) - 1 \le r(U(\mathcal{S}(N))) - 1.$$
Moreover, when $t = 0$, we must have $|\mathcal{S}(N)| \ge 2$, because if $|\mathcal{S}(N)| = 1$ then $N = \{f\}$ and $S^1(\partial_2 f) = \emptyset$ by Lemma 5(4), contradicting $N \in \mathcal{P}_1$. For any finite nonempty $W \subset \mathbb{Z}^3$, $|\{x \in \mathbb{Z}^3 : 0 \in W + x\}| = |W|$. Therefore, using $z \ge 1$ and $y > 1$,
$$\begin{aligned}
U_{t+1}^{(K)}(z)
&= \sum_{[N] \in \mathcal{P}_{t+1}^{(\le K)} / \mathbb{Z}^3} |V_{t+1}(N)|\, q^{|N|} z^{n_{t+1}(N)} y^{r_{t+1}(N)} \\
&\le \frac{1}{y} \sum_{[N] \in \mathcal{P}_{t+1}^{(\le K)} / \mathbb{Z}^3} |U(\mathcal{S}(N))|\, q^{|N|} z^{|U(\mathcal{S}(N))| - 1} y^{r(U(\mathcal{S}(N)))} \\
&= \frac{1}{y} \sum_{\substack{N \in \mathcal{P}_{t+1}^{(\le K)} \\ 0 \in U(\mathcal{S}(N))}} q^{|N|} z^{|U(\mathcal{S}(N))| - 1} y^{r(U(\mathcal{S}(N)))}.
\end{aligned}$$
By injectivity of $N \mapsto \mathcal{S}(N)$, the last sum is bounded by the left-hand side of (2) when $t = 0$ and by the left-hand side of (1) when $t \ge 1$, giving (3). $\square$

**Lemma 10 (Multi-step criterion).** *Suppose $q > 0$, $y > 1$, $h_0 > 0$, $h_1 > 0$, and $\eta \in (0, 1)$ satisfy, with $S_1 := h_1 / (1 - \eta)$, $Z_1 := e^{S_1}$, and $Z_0 := e^{h_0 + S_1}$,*
$$\begin{aligned}
18\, q\, Z_0^2 (y^2 + y^3) &\le h_0, & &\text{(I1)} \\
\frac{1}{y}\bigl(e^{h_0} - 1 - 18\, q\, Z_1^2 (y^2 + y^3)\bigr) &\le h_1, & &\text{(I2)} \\
e^{h_1} - 1 &\le y\, \eta\, h_1. & &\text{(I3)}
\end{aligned}$$
*Then for every integer $K \ge 1$,*
$$\sum_{t=0}^{\infty} \sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} \le (e^{h_0} - 1) + y\, \eta\, S_1.$$

*Proof.* Define $h_t := h_1 \eta^{t-1}$ for all $t \ge 1$. Since $\eta \in (0, 1)$, $\sum_{j=1}^\infty h_j = S_1 < \infty$. For each $t \ge 0$, set $Z_t := \exp\bigl(\sum_{j=t}^\infty h_j\bigr) \ge 1$, so $Z_0 = e^{h_0 + S_1}$, $Z_1 = e^{S_1}$, and $Z_t = Z_{t+1} e^{h_t}$ for all $t \ge 0$. Also, because $(e^x - 1)/x = \sum_{k=1}^\infty x^{k-1}/k!$ is non-decreasing on $(0, \infty)$ and $0 < h_t \le h_1$ for all $t \ge 1$, inequality (I3) yields
$$e^{h_t} - 1 \le \frac{e^{h_1} - 1}{h_1}\, h_t \le y\, \eta\, h_t = y\, h_{t+1} \qquad (t \ge 1). \tag{2}$$

We verify $U_t^{(K)}(Z_{t+1} e^{h_t}) = U_t^{(K)}(Z_t) \le h_t$ by induction on $t \ge 0$:
- For $t = 0$, $U_0^{(K)}(Z_0) = 18 q Z_0^2 (y^2 + y^3) \le h_0$ by (1) and (I1).
- For $t = 1$, applying Lemma 9(3) at $t = 0$ with $z = Z_1$ and $h = h_0$ (valid by the $t = 0$ case) and using (1) and (I2) gives
  $$U_1^{(K)}(Z_1) \le \frac{1}{y}\bigl(e^{h_0} - 1 - 18 q Z_1^2 (y^2 + y^3)\bigr) \le h_1.$$
- For $t \ge 1$, assuming $U_t^{(K)}(Z_t) \le h_t$, applying Lemma 9(3) at step $t$ with $z = Z_{t+1}$ and $h = h_t$ and using (2) gives
  $$U_{t+1}^{(K)}(Z_{t+1}) \le \frac{1}{y}(e^{h_t} - 1) \le h_{t+1}.$$

Therefore, for every $t \ge 0$, since $Z_{t+1} \ge 1$, $y > 1$, $|U(\mathcal{S})| - 1 \ge 0$, and $r(U(\mathcal{S})) \ge 0$, Lemma 9(1) with $z = Z_{t+1}$ and $h = h_t$ gives
$$\sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} \le \sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} Z_{t+1}^{|U(\mathcal{S})| - 1} y^{r(U(\mathcal{S}))} \le e^{h_t} - 1.$$
Summing over $t \ge 0$ and applying (2) gives
$$\sum_{t=0}^{\infty} (e^{h_t} - 1) \le (e^{h_0} - 1) + y \sum_{t=1}^{\infty} h_{t+1} = (e^{h_0} - 1) + y\, \eta\, S_1. \qquad \square$$

---

## 6. Numerical Verification and Proof of Theorem 1

Choose the rational parameters
$$q = \frac{29}{25000} = 0.00116, \quad y = \frac{119}{100} = 1.19, \quad h_0 = \frac{119}{1000} = 0.119, \quad h_1 = \frac{137}{5000} = 0.0274, \quad \eta = \frac{213}{250} = 0.852.$$
Then
$$S_1 = \frac{h_1}{1 - \eta} = \frac{137}{740}, \qquad 2 S_1 = \frac{137}{370}, \qquad 2(h_0 + S_1) = \frac{11253}{18500}, \qquad y^2 + y^3 = \frac{3101259}{1000000} = 3.101259.$$
Note that $h_0$, $h_1$, $2 S_1$, and $2(h_0 + S_1)$ all lie in $[0, 1]$. For any $x \in [0, 1]$ and any integer $N \ge 0$, since $(N + 1 + j)! \ge (N + 1)!\, (N + 2)^j \ge (N + 1)!\, 2^j$ and $0 \le x^j \le 1$, we have the rigorous rational Taylor enclosure
$$\sum_{k=0}^{N} \frac{x^k}{k!} \le e^x \le \sum_{k=0}^{N} \frac{x^k}{k!} + \frac{2 x^{N+1}}{(N + 1)!}.$$
Evaluating this enclosure at $N = 10$ in exact rational arithmetic (verified by `verify.py`, with lower bounds rounded down and upper bounds rounded up to 9 decimal places) gives:
- $Z_1^2 = e^{2 S_1} \in [1.448125947,\; 1.448125948]$,
- $Z_0^2 = e^{2(h_0 + S_1)} \in [1.837250701,\; 1.837250702]$,
- $e^{h_0} - 1 \in [0.126369918,\; 0.126369919]$,
- $e^{h_1} - 1 \in [0.027778832,\; 0.027778833]$.

Substituting the conservative endpoint of each exact Taylor enclosure (using the upper bound on $Z_0^2$ in (I1), the upper bound on $e^{h_0} - 1$ and the lower bound on $Z_1^2$ in (I2), and the upper bound on $e^{h_1} - 1$ in (I3)) yields:
- **(I1):** $18\, q\, Z_0^2 (y^2 + y^3) \le 0.118969861 < 0.119 = h_0$ (margin $> 3.0 \times 10^{-5}$).
- **(I2):** $\frac{1}{y}\bigl(e^{h_0} - 1 - 18\, q\, Z_1^2 (y^2 + y^3)\bigr) \le 0.027392903 < 0.0274 = h_1$ (margin $> 7.0 \times 10^{-6}$).
- **(I3):** $e^{h_1} - 1 \le 0.027778833 < 0.027780312 = \frac{27780312}{10^9} = y\, \eta\, h_1$ (margin $> 1.4 \times 10^{-6}$).
- **Prefactor:** $C := (e^{h_0} - 1) + y\, \eta\, S_1 \le 0.314074730 < \frac{1}{3}$.

*(All four displayed 9-decimal enclosures and inequalities are checked directly against the exact output of `verify.py` in `check_output.txt`.)*

*Proof of Theorem 1.* Let $L$ satisfy $\min(\ell_L, L) \ge 32$, and set $K_L := \lfloor \min(\ell_L, L)/16 \rfloor \ge 2$, $K := 2 K_L - 2$, and $t^* := 4 K_L$. Let $p \in [0, q)$. By Lemma 8(1), a union bound over $t \in \{0, \dots, t^* - 1\}$, $x_0 \in F_L$, and $\mathcal{S} \in \mathfrak{F}_{t, x_0}^{(K)}$ with $|M^*(\mathcal{S})| \ge K_L$ gives
$$\Pr(\text{fail}) \le \sum_{t=0}^{t^*-1} \sum_{x_0 \in F_L} \sum_{\substack{\mathcal{S} \in \mathfrak{F}_{t, x_0}^{(K)} \\ K_L \le |M^*(\mathcal{S})| \le K}} \Pr\bigl(M^*(\mathcal{S}) \subseteq \tilde{\varepsilon}\bigr).$$
For each such $\mathcal{S}$, $M^*(\mathcal{S}) \subseteq \tilde{\varepsilon}$ iff $\pi(M^*(\mathcal{S})) \subseteq \varepsilon$. By Lemma 8(2), $|\pi(M^*(\mathcal{S}))| = |M^*(\mathcal{S})|$, so since faces fail independently with probability $p$,
$$\Pr\bigl(M^*(\mathcal{S}) \subseteq \tilde{\varepsilon}\bigr) = p^{|M^*(\mathcal{S})|} = \left(\frac{p}{q}\right)^{|M^*(\mathcal{S})|} q^{|M^*(\mathcal{S})|} \le \left(\frac{p}{q}\right)^{K_L} q^{|M^*(\mathcal{S})|},$$
using $0 \le p/q < 1$ and $|M^*(\mathcal{S})| \ge K_L \ge 2$ (including $p = 0$, where both sides are $0$). By translation invariance of $\mathfrak{F}_{t, x_0}^{(K)}$, $|F_L| = |\Delta_0(\mathcal{L}_L)|$, and Lemma 10 (with the verified parameters above),
$$\Pr(\text{fail}) \le |\Delta_0(\mathcal{L}_L)| \left(\frac{p}{q}\right)^{K_L} \sum_{t=0}^{t^*-1} \sum_{\mathcal{S} \in \mathfrak{F}_{t, 0}^{(K)}} q^{|M^*(\mathcal{S})|} \le C\, |\Delta_0(\mathcal{L}_L)| \left(\frac{p}{q}\right)^{K_L} \le \frac{1}{3}\, |\Delta_0(\mathcal{L}_L)| \left(\frac{p}{q}\right)^{K_L}.$$
Since $\ell_L \ge c_0 L$, we have $K_L \ge \lfloor \min(c_0, 1) L / 16 \rfloor$, while $|\Delta_0(\mathcal{L}_L)| = \mathrm{poly}(L)$ and $0 \le p/q < 1$. Therefore $\Pr(\text{fail}) \to 0$ as $L \to \infty$ for every $p \in [0, q)$. By definition of $p_{\mathrm{th}}$, this proves $p_{\mathrm{th}} \ge q = 29/25000 = 1.16 \times 10^{-3}$. $\square$

---

## References

1. A. Kubica and J. Preskill, "Cellular-automaton decoders with provable thresholds for topological codes," *Phys. Rev. Lett.* **123**, 020501 (2019), doi:10.1103/PhysRevLett.123.020501, https://arxiv.org/abs/1809.10145v1 (Theorem 3, Sweep Decoder Algorithm, Fig. 2(c), Appendices A, B, and D, Eq. (D13)).
2. D. Ponarovsky, "Local Quantum Fault Tolerance Without Expansion," preprint (2026), https://arxiv.org/abs/2610.38847v3 (related work on cubical $(d, d')$-toric codes with $d', d - d' \ge 2$; cited only for the analogous simplex-size functional in its "Outline of the Proof" section).
