# The equilateral triangle maximizes the nonlinear kick on the unit disk (PC-90356)

## 1. Statement of the result

Let $\mathbb{D} = B_1(0) = \{z \in \mathbb{C} : |z| < 1\}$, $S^1 = \partial \mathbb{D}$, and identify $\mathbb{R}^2$ with $\mathbb{C}$ via $z = x + iy$. Call a domain $\Omega \subset \mathbb{R}^2$ *admissible* if it is bounded, open, and convex with $0 \in \Omega$, and its continuous Dirichlet solution $u \in C(\overline{\Omega}) \cap C^2(\Omega)$ to
$$
-\Delta u = 1 \quad \text{in } \Omega, \qquad u = 0 \quad \text{on } \partial\Omega
\tag{1}
$$
satisfies
$$
u(0) = \frac{1}{3}, \qquad \nabla u(0) = 0, \qquad D^2 u(0) = -\frac{1}{2} I.
\tag{2}
$$
(Every bounded open convex domain is Dirichlet-regular: at any $p \in \partial\Omega$ with outward unit normal $\nu$ to a supporting line, $\operatorname{Re}((p - z)\bar\nu) > 0$ on $\Omega$, so $z \mapsto \operatorname{Re}\sqrt{(p - z)\bar\nu}$ is a continuous harmonic barrier vanishing strictly only at $p$ on $\overline{\Omega}$. Thus $u$ exists uniquely by Perron's method and the maximum principle, and $u > 0$ in $\Omega$ since $\Delta u = -1 < 0$.)

Set $U = 12u$. Since $U(z) + 3|z|^2 - 4$ is harmonic on the simply connected domain $\Omega$, it is real-analytic and equals $\operatorname{Re} P(z)$ for a unique holomorphic function $P : \Omega \to \mathbb{C}$ with $P(0) = 0$ (using $U(0) = 4$). Writing $2\partial_z = \partial_x - i\partial_y$, we have
$$
2 U_z = U_x - i U_y = -6\bar z + P'(z), \qquad
U_{xx} = -6 + \operatorname{Re} P''(z), \qquad
U_{yy} = -6 - \operatorname{Re} P''(z), \qquad
U_{xy} = -\operatorname{Im} P''(z).
$$
Thus (2) is equivalent to $P(0) = P'(0) = P''(0) = 0$, so $P(z) = z^3 g(z)$ with $g$ holomorphic on $\Omega$, and near $0$ (in fact on $\mathbb{D}$, once $\mathbb{D} \subset \Omega$ is proved in Lemma 2.1),
$$
P(z) = \sum_{n=3}^{\infty} c_n z^n, \qquad
F(z) := \frac{P'(z)}{3 z^2} = g(z) + \frac{1}{3} z g'(z) = \sum_{n=3}^{\infty} \frac{n}{3} c_n z^{n-3},
\tag{3}
$$
with the removable singularity at $0$ filled by $F(0) = g(0) = c_3$. In complex notation, $\nabla u(z) + \frac{1}{2} z = \overline{P'(z)}/12$, so $|\nabla u(z) + \frac{1}{2} z| = \frac{1}{4}|z|^2 |F(z)|$. For $0 < r < 1$ and $e_\theta = (\cos\theta, \sin\theta)$, Parseval's identity gives
$$
K(r)^2 := \frac{1}{2\pi} \int_0^{2\pi} \left|\nabla u(r e_\theta) + \frac{1}{2} r e_\theta\right|^2 d\theta
= \frac{r^4}{16} \cdot \frac{1}{2\pi} \int_0^{2\pi} |F(r e^{i\theta})|^2 \, d\theta
= \frac{r^4}{144} \sum_{n=3}^{\infty} n^2 |c_n|^2 r^{2n-6}.
\tag{4}
$$
For the reference equilateral triangle
$$
T_1 := \{x + iy \in \mathbb{C} : 1 + x > 0,\ 2 - x - \sqrt{3}\,y > 0,\ 2 - x + \sqrt{3}\,y > 0\},
$$
centered at $0$ of inradius $1$, the identity $(1+x)(2-x-\sqrt{3}\,y)(2-x+\sqrt{3}\,y) = 4 - 3|z|^2 + \operatorname{Re}(z^3)$ shows that $T_1$ is admissible with $P(z) = z^3$ and $F \equiv 1$. For each $c = e^{i\alpha} \in S^1$, the rotated triangle $T_c := e^{-i\alpha/3} T_1$ is admissible with $P(z) = c z^3$ and $F \equiv c$; call any such $T_c$ an *extremal triangle*.

**Theorem 1.1.** *For every admissible domain $\Omega$, we have $\mathbb{D} \subset \Omega$ and the pointwise bound*
$$
|F(z)| \le 1 \qquad (z \in \mathbb{D}),
$$
*equivalently $|P'(z)| \le 3|z|^2$ and $|\nabla u(z) + \frac{1}{2} z| \le \frac{1}{4}|z|^2$ on $\mathbb{D}$. Consequently,*
$$
K(r) \le \frac{r^2}{4} \quad (0 < r < 1) \qquad \text{and} \qquad \sum_{n=3}^{\infty} n^2 |c_n|^2 \le 9.
\tag{5}
$$
*Unless $\Omega$ is an extremal triangle, $|F(z)| < 1$ for every $z \in \mathbb{D}$, $|F(z)| \le 1$ for every $z \in \overline{\mathbb{D}}$, $K(r) < r^2/4$ for every $0 < r < 1$, and $\sum_{n=3}^{\infty} n^2 |c_n|^2 < 9$. Every extremal triangle attains equality in all of these bounds.*

The proof is by contradiction and is computer-assisted in its final step. Assuming $|F(z_1)| > 1$ for some admissible $\Omega$ and $z_1 \in \mathbb{D}$, we approximate $\Omega$ by an admissible convex polygon of at most $m$ sides ($m \ge 30$), choose a first-crossing radius $r_0 \in (23/32, 1)$ where the maximum $M = M_m(r_0)$ satisfies $1 < M \le 1 + \min(2^{-20}, 1 - r_0)$, and take a maximizing polygon $Q$ and point $z_0$ ($|z_0| = r_0$). First-order Hadamard variation of the edges forces $Q$ to be a convex quadrilateral ($k = 4$), with a Lagrange-multiplier kernel $\Psi(t)$ having two simple zeros on each of the four open boundary arcs. A corner-cutting perturbation fixes the sign $\Psi(\theta_j) > 0$ at all four prevertices. Parametrizing $Q$ by the Schur parameters $(\gamma_1, \gamma_2, \gamma_3) \in \mathbb{D}^3$ of $B = (H - 1)/(H + 1)$ (with $\gamma_4 = 1$ and $w = -\gamma_3$ reduced by $D_4$ symmetry to $0 \le r < 1$, $0 \le \arg w \le \pi/4$), the certified verifier `verify.py` (calling `verify_core.cpp`) contracts $(\gamma_1, \gamma_2)$ from the moment constraints $q_1 = q_2 = 0$ and rules out every candidate $(a, c, \kappa)$ across the entire sector using exact rational, Arb, and IEEE-754 `FE_UPWARD` interval arithmetic.

**What is not proved.** For a nontriangle admissible domain $\Omega$, we prove $|F| < 1$ on $\mathbb{D}$, $|F| \le 1$ on $\overline{\mathbb{D}}$, and that $|F|$ is not identically $1$ on $S^1$ (hence $\sum_{n \ge 3} n^2 |c_n|^2 < 9$). We do not prove the strict pointwise bound $|F(z)| < 1$ at every individual point $z \in S^1$, and we do not study $|F(z)|$ for $|z| > 1$ or nonconvex domains.

---

## 2. Rotating-triangle comparison and torsion estimates

The arguments of Lemmas 2.1, 2.2 (parts 1–2), and the moment inequality in Lemma 3.1 follow [1, Sections 3–5]; we give complete self-contained proofs here.

**Lemma 2.1 (Rotating-triangle comparison).** *Let $\Omega$ be admissible. If $\Omega$ is an extremal triangle, then $B_1(0) \subset \Omega \subset B_2(0)$ and $g$ is constant of modulus $1$. Otherwise,*
$$
\overline{B_1(0)} \subset \Omega \subset B_2(0), \qquad |g(z)| < 1 \quad (z \in \Omega),
$$
*and in particular $|c_3| = |g(0)| < 1$.*

*Proof.* The outward unit normals of $T_1$ are $n_1 = (-1, 0)$, $n_2 = (\frac{1}{2}, \frac{\sqrt{3}}{2})$, $n_3 = (\frac{1}{2}, -\frac{\sqrt{3}}{2})$, with $T_1 = \{z : z \cdot n_j < 1 \text{ for } j = 1, 2, 3\}$. Thus $B_1(0) \subset T_1$, and the vertices $(-1, \pm\sqrt{3})$, $(2, 0)$ have modulus $2$, so $T_1 \subset B_2(0)$. Any two distinct normals sum to a unit vector (for example $n_1 + n_2 = -n_3$). If $z \in B_2(0)$ satisfied $z \cdot n_i > 1$ and $z \cdot n_j > 1$ for $i \ne j$, then $|z| \ge z \cdot (n_i + n_j) > 2$, impossible. Hence on $B_2(0) \setminus T_1$ at most one factor of $4 - 3|z|^2 + \operatorname{Re}(z^3)$ is negative and at least one is nonpositive, so $v_1(z) := \frac{1}{12}(4 - 3|z|^2 + \operatorname{Re}(z^3)) \le 0$. By rotation, for every $c \in S^1$, $v_c(z) := \frac{1}{12}(4 - 3|z|^2 + \operatorname{Re}(c z^3)) \le 0$ on $B_2(0) \setminus T_c$.

Assume now that $\Omega$ is not an extremal triangle, and fix $c \in S^1$. Set $D := \Omega \cap T_c$ and $A(z) := P(z) - c z^3$. On $D$, $\operatorname{Re} A = 12(u - v_c)$ is harmonic, continuous on $\overline{D}$, and $A$ vanishes to order at least $3$ at $0$. If $\operatorname{Re} A \equiv 0$ on $D$, then $u = v_c$ on $\overline{D}$; along every ray from $0$, the first point hitting $\partial D$ cannot lie in $\Omega$ (where $u > 0$) nor in $T_c$ (where $v_c > 0$), so $\Omega = T_c$, excluded.

Because $D$ is bounded, open, and convex, $\partial D$ is a Jordan curve. Let $\varphi : \mathbb{D} \to D$ be a Riemann map with $\varphi(0) = 0$; by Carathéodory's theorem, $\varphi$ extends to a homeomorphism $\overline{\mathbb{D}} \to \overline{D}$. Put $w(t) := 12(u - v_c)(\varphi(e^{it}))$, continuous and not identically zero on $\mathbb{R}/2\pi\mathbb{Z}$. Since $A(0) = 0$, the Schwarz integral formula gives
$$
A(\varphi(\zeta)) = \frac{1}{2\pi} \int_0^{2\pi} \frac{e^{it} + \zeta}{e^{it} - \zeta} w(t) \, dt \qquad (\zeta \in \mathbb{D}).
\tag{6}
$$
Expanding $(e^{it} + \zeta)/(e^{it} - \zeta) = 1 + 2\sum_{k=1}^{\infty} e^{-ikt} \zeta^k$ and using $A(\varphi(\zeta)) = O(\zeta^3)$, we see that $w$ is orthogonal to all real trigonometric polynomials of degree at most $2$. In particular $w$ has zero mean, so both $\{w > 0\}$ and $\{w < 0\}$ are nonempty.

On $\partial D$, since $u \ge 0$ with $u = 0$ on $\partial\Omega$ and $v_c \ge 0$ with $v_c = 0$ on $\partial T_c$, we have $\{u - v_c > 0\} = \partial T_c \cap \Omega$. By convexity of $\Omega$, each closed side of $T_c$ meets $\Omega$ in at most one connected arc, and if a vertex of $T_c$ lies in $\Omega$, the two adjacent arcs merge into one. Hence $\{t : w(t) > 0\}$ has at most $3$ connected components on $S^1$. Merge consecutive positive components whenever the closed gap between them contains no point of $\{w < 0\}$. This yields $\ell \in \{1, 2, 3\}$ pairwise disjoint closed arcs $J_1, \dots, J_\ell \subset S^1$ with $w \ge 0$ on each $J_i$, $w = 0$ at their $2\ell$ distinct endpoints $t_1, \dots, t_{2\ell}$, and $w \le 0$ on each complementary open arc (each containing a point with $w < 0$). Pairing factors via $2\sin(\frac{t - t_i}{2})\sin(\frac{t - t_j}{2}) = \cos(\frac{t_i - t_j}{2}) - \cos(t - \frac{t_i + t_j}{2})$, the function $Q(t) := \sigma \prod_{j=1}^{2\ell} \sin((t - t_j)/2)$ (with $\sigma \in \{\pm 1\}$ chosen appropriately) is a real trigonometric polynomial of degree $\ell$ satisfying $Q(t) w(t) \ge 0$ everywhere and $Q(t) w(t) > 0$ wherever $w(t) \ne 0$, so $\int_0^{2\pi} Q(t) w(t)\,dt > 0$.

If $\ell \le 2$, this contradicts orthogonality. Therefore $\ell = 3$: every open side of $T_c$ meets $\Omega$, and no vertex of $T_c$ lies in $\Omega$. Varying $c \in S^1$, every unit vector $\nu$ satisfies $\sup_{z \in \Omega} z \cdot \nu > 1$ (since $\Omega$ contains a point on the open side $\{z \cdot \nu = 1\}$ of a suitable $T_c$, and $\Omega$ is open), and no point of $\partial B_2(0)$ lies in $\Omega$. By continuity of the support function on the compact circle $S^1$, $\min_{\nu \in S^1} \sup_{z \in \Omega} z \cdot \nu > 1$, so $\overline{B_1(0)} \subset \Omega$; by connectedness of $\Omega$ and $0 \in \Omega$, $\Omega \subset B_2(0)$.

Moreover, with $\ell = 3$, $\int_0^{2\pi} Q w \, dt > 0$ shows that $w$ is not orthogonal to all trigonometric polynomials of degree $3$, so $A(\varphi(\zeta))$ cannot vanish to order $4$ at $0$; hence $g(0) = c_3 \ne c$. Suppose next that $A(\varphi(a)) = 0$ for some $a \in \mathbb{D} \setminus \{0\}$. By (6), $w$ is orthogonal to $K_1(t) = \operatorname{Re}\frac{e^{it}+a}{e^{it}-a}$ and $K_2(t) = \operatorname{Im}\frac{e^{it}+a}{e^{it}-a}$. Together with $\{1, \cos t, \sin t, \cos 2t, \sin 2t\}$, these $7$ functions all lie in the $7$-dimensional space $\{q(t)/|e^{it} - a|^2 : q \text{ real trigonometric polynomial of degree} \le 3\}$. They are linearly independent because for any $\alpha \in \mathbb{C} \setminus \{0\}$, $\operatorname{Re}(\alpha \frac{e^{it}+a}{e^{it}-a})$ has $e^{-3it}$ Fourier coefficient $\alpha a^3 \ne 0$. Hence $Q(t)/|e^{it} - a|^2$ lies in their span, contradicting $\int_0^{2\pi} \frac{Q(t) w(t)}{|e^{it}-a|^2}\,dt > 0$.

Thus $g$ omits $c$ on all of $\Omega$: if $z \in \Omega \setminus \{0\}$ had $g(z) = c$, then $P(z) = c z^3$, so $v_c(z) = u(z) > 0$; since $z \in B_2(0)$, this forces $z \in T_c$, hence $z \in D$ and $A(z) = 0$, impossible. As $c \in S^1$ is arbitrary and $\Omega$ is connected, either $|g| < 1$ on $\Omega$ or $|g| > 1$ on $\Omega$. If $|g| > 1$ on $\Omega$, then $g$ is nonvanishing on $\overline{\mathbb{D}}$, so $P(z) = z^3 g(z)$ has winding number $3$ about $0$ on $S^1$; thus $P(z_*) = -|P(z_*)| < -1$ for some $z_* \in S^1$, contradicting $U(z_*) = 4 - 3 + \operatorname{Re} P(z_*) > 0$. Therefore $|g| < 1$ on $\Omega$. $\square$

**Lemma 2.2 (Square-root concavity, strict level curvature, and Payne's gradient bound).** *Let $\Omega \subset \mathbb{R}^2$ be any bounded open convex domain, let $u$ solve (1), and set $U = 12u$ and $U_{\max} = \max_{\overline{\Omega}} U$.*
1. *The function $w := -\sqrt{u}$ is convex on $\overline{\Omega}$.*
2. *For every $t \in (0, U_{\max})$, the superlevel set $D_t := \{U > t\}$ is convex with real-analytic boundary $\partial D_t$, and at every $x \in \partial D_t$ we have $\nabla U(x) \ne 0$ and $D^2 U(x)[\tau, \tau] < 0$ for the unit tangent $\tau$ to $\partial D_t$.*
3. *Everywhere in $\Omega$, $|\nabla U|^2 + 24 U \le 24 U_{\max}$. In particular, if $\Omega \subset B_{R_{\mathrm{out}}}(0)$, then $U_{\max} \le 3 R_{\mathrm{out}}^2$ and $|\nabla U| \le 6\sqrt{2}\, R_{\mathrm{out}}$.*
4. *Writing $U = 4 - 3|z|^2 + \operatorname{Re} P(z)$, $q := 2 U_z = -6\bar z + P'(z)$, and $s := P''(z)$, we have*
$$
2 U (|s|^2 - 36) \le 6 |q|^2 + \operatorname{Re}(s \bar q^2) \qquad \text{in } \Omega.
\tag{7}
$$

*Proof.* (1) Since $u = w^2 > 0$ in $\Omega$, $-1 = \Delta u = 2 w \Delta w + 2|\nabla w|^2$, so $\Delta w = \mathcal{F}(w, \nabla w)$ with $\mathcal{F}(w, p) := -(1/2 + |p|^2)/w$. First suppose $\Omega$ admits an interior tangent ball at every boundary point. Suppose $C(x, y) := w(\frac{x+y}{2}) - \frac{1}{2}(w(x) + w(y))$ attains a strictly positive maximum on $\overline{\Omega} \times \overline{\Omega}$ at $(x, y)$, and set $m = (x+y)/2$. If $m \in \partial\Omega$, a supporting line $\{z \cdot \nu = m \cdot \nu\}$ with $\Omega \subset \{z \cdot \nu < m \cdot \nu\}$ forces $x, y \in \partial\Omega$, giving $C(x, y) = 0$, impossible. Thus $m \in \Omega$. If $x \in \partial\Omega$, let $B_\rho(x + \rho e) \subset \Omega$ be an interior tangent ball ($|e| = 1$). By comparison with the torsion function $\frac{1}{4}(\rho^2 - |z - (x + \rho e)|^2)$ of $B_\rho(x + \rho e)$, for small $\varepsilon \in (0, \rho)$ we have $u(x + \varepsilon e) \ge \frac{1}{4}\varepsilon(2\rho - \varepsilon) \ge \frac{\rho}{4}\varepsilon$, so $-w(x + \varepsilon e) \ge \frac{1}{2}\sqrt{\rho\varepsilon}$, while $w(m + \frac{\varepsilon}{2} e) - w(m) = O(\varepsilon)$ since $m \in \Omega$. Thus $C(x + \varepsilon e, y) > C(x, y)$ for small $\varepsilon$, impossible. Symmetrically $y \in \Omega$.

At the interior maximum $(x, y) \in \Omega \times \Omega$, $\nabla_x C = \nabla_y C = 0$ gives $\nabla w(x) = \nabla w(y) = \nabla w(m) =: p$. Put $\alpha = -w(x) > 0$, $\beta = -w(y) > 0$, $\gamma = -w(m) > 0$; then $C(x, y) > 0$ means $\gamma < (\alpha + \beta)/2$. For each standard basis vector $e_i$ ($i = 1, 2$), $\left.\frac{d^2}{d\tau^2}\right|_{\tau=0} C(x + \tau \alpha e_i, y + \tau \beta e_i) \le 0$. Summing over $i = 1, 2$ gives
$$
\left(\frac{\alpha + \beta}{2}\right)^2 \Delta w(m) \le \frac{1}{2}\bigl(\alpha^2 \Delta w(x) + \beta^2 \Delta w(y)\bigr).
$$
Substituting $\Delta w = (1/2 + |p|^2)/(-w)$ and dividing by $1/2 + |p|^2 > 0$ yields $(\frac{\alpha+\beta}{2})^2 / \gamma \le \frac{\alpha+\beta}{2}$, i.e., $\gamma \ge (\alpha + \beta)/2$, a contradiction. Thus $C \le 0$, so $w$ is midpoint convex and, by continuity, convex.

For a general bounded open convex $\Omega$, translate so $B_d(0) \subset \Omega$ for some $d > 0$, and consider $\Omega_\varepsilon := \Omega + \varepsilon \mathbb{D}$ ($\varepsilon > 0$). Every $p \in \partial\Omega_\varepsilon$ has some $q_0 \in \overline{\Omega}$ with $|p - q_0| = \varepsilon$, and $B_\varepsilon(q_0) \subset \Omega_\varepsilon$ (if $|z - q_0| < \varepsilon$, choose $q_1 \in \Omega$ with $|q_1 - q_0| < \varepsilon - |z - q_0|$). Also $\Omega \subset \Omega_\varepsilon \subset (1 + \varepsilon/d)\Omega$, so by the maximum principle $u(z) \le u_{\Omega_\varepsilon}(z) \le (1 + \varepsilon/d)^2 u(z/(1 + \varepsilon/d))$ on $\Omega$. Letting $\varepsilon \downarrow 0$, $u_{\Omega_\varepsilon} \to u$ pointwise on $\Omega$, so convexity of $-\sqrt{u_{\Omega_\varepsilon}}$ passes to $w$ on $\Omega$, and by continuity to $\overline{\Omega}$.

(2) Since $D_t = \{w < -\sqrt{t/12}\}$, $D_t$ is convex. Pick $x_* \in \Omega$ with $U(x_*) = U_{\max}$. For any $x \in \partial D_t$, convexity of $w$ gives $0 > w(x_*) - w(x) \ge \nabla w(x) \cdot (x_* - x)$, so $\nabla w(x) \ne 0$ and $\nabla U(x) = 24 w(x) \nabla w(x) \ne 0$. Since $U$ is real-analytic, $\partial D_t$ is a real-analytic closed curve. Fix a unit vector $e$ and set $W := w_{ee} + w_e^2 \ge 0$ in $\Omega$. Differentiating $\Delta w = \mathcal{F}(w, \nabla w)$ gives $(\Delta - \mathcal{F}_p \cdot \nabla) w_e = \mathcal{F}_w w_e$ and
$$
(\Delta - \mathcal{F}_p \cdot \nabla) w_{ee} = \mathcal{F}_w w_{ee} + D^2 \mathcal{F}(w, \nabla w)\bigl[(w_e, \nabla w_e), (w_e, \nabla w_e)\bigr],
$$
while $(\Delta - \mathcal{F}_p \cdot \nabla)(w_e^2) = 2 \mathcal{F}_w w_e^2 + 2|\nabla w_e|^2$. Since $D^2 w$ is symmetric positive semidefinite, $|\nabla w_e|^2 = |D^2 w\, e|^2 \le \|D^2 w\|\, w_{ee}$. Therefore, on every connected open set $V \Subset \Omega$, there exists $C_V > 0$ such that $(\Delta - \mathcal{F}_p \cdot \nabla - C_V) W \le 0$. If $W$ vanished at an interior point of $\Omega$, the strong minimum principle (applied on an exhaustion by connected $V \Subset \Omega$) would force $W \equiv 0$ on $\Omega$, hence $w_e \equiv 0$, contradicting $u > 0$ in $\Omega$ and $u = 0$ on $\partial\Omega$. Thus $W > 0$ in $\Omega$. At $x \in \partial D_t$ with unit tangent $\tau$, $w_\tau(x) = 0$, so $w_{\tau\tau}(x) > 0$, and $D^2 U(x)[\tau, \tau] = 24(w w_{\tau\tau} + w_\tau^2) = 24 w w_{\tau\tau} < 0$.

(3) Fix $t \in (0, U_{\max})$ and $\varepsilon > 0$, and set $\Phi_\varepsilon := |\nabla U|^2 + (24 + \varepsilon) U$ on $\overline{D_t}$. On $\partial D_t$, let $\nu$ be the outward unit normal and $\tau$ a unit tangent; then $U_\tau = 0$, $U_\nu = -|\nabla U| < 0$, $U_{\tau\tau} < 0$ by (2), and $U_{\nu\nu} = -12 - U_{\tau\tau}$. Hence
$$
\partial_\nu \Phi_\varepsilon = 2 U_\nu U_{\nu\nu} + (24 + \varepsilon) U_\nu = -2 U_\nu U_{\tau\tau} + \varepsilon U_\nu < 0,
$$
so $\Phi_\varepsilon$ cannot attain its maximum on $\partial D_t$. Let $x_0 \in D_t$ be an interior maximizer. If $\nabla U(x_0) \ne 0$, rotate coordinates so that $U_x(x_0) = \gamma_0 > 0$ and $U_y(x_0) = 0$. Then $0 = (\Phi_\varepsilon)_x(x_0) = \gamma_0(2 U_{xx} + 24 + \varepsilon)$ and $0 = (\Phi_\varepsilon)_y(x_0) = 2 \gamma_0 U_{xy}$ give $U_{xx} = -12 - \varepsilon/2$, $U_{xy} = 0$, and $U_{yy} = -12 - U_{xx} = \varepsilon/2$. Since $\Delta U = -12$ is constant,
$$
\Delta \Phi_\varepsilon(x_0) = 2(U_{xx}^2 + 2 U_{xy}^2 + U_{yy}^2) + (24 + \varepsilon)(-12)
= 2\bigl((12 + \varepsilon/2)^2 + \varepsilon^2/4\bigr) - 288 - 12\varepsilon = 12\varepsilon + \varepsilon^2 > 0,
$$
contradicting maximality. Thus $\nabla U(x_0) = 0$ and $\Phi_\varepsilon \le (24 + \varepsilon) U(x_0) \le (24 + \varepsilon) U_{\max}$ on $D_t$. Letting $\varepsilon \downarrow 0$ and $t \downarrow 0$ yields $|\nabla U|^2 + 24 U \le 24 U_{\max}$ on $\Omega$. If $\Omega \subset B_{R_{\mathrm{out}}}(0)$, then $U(z) - 3(R_{\mathrm{out}}^2 - |z|^2)$ is harmonic and nonpositive on $\partial\Omega$, so $U_{\max} \le 3 R_{\mathrm{out}}^2$ and $|\nabla U| \le \sqrt{72}\, R_{\mathrm{out}} = 6\sqrt{2}\, R_{\mathrm{out}}$.

(4) Since $\sqrt{U}$ is concave, $M_U := 4 U^{3/2} D^2(\sqrt{U}) = 2 U D^2 U - \nabla U \otimes \nabla U$ is negative semidefinite, so $\det M_U \ge 0$. Writing $q = q_1 + i q_2$ and $s = s_1 + i s_2$, we have $U_x = q_1$, $U_y = -q_2$, $U_{xx} = -6 + s_1$, $U_{yy} = -6 - s_1$, $U_{xy} = -s_2$, and
$$
\begin{aligned}
\det M_U &= \bigl(2U(-6 + s_1) - q_1^2\bigr)\bigl(2U(-6 - s_1) - q_2^2\bigr) - (-2U s_2 + q_1 q_2)^2 \\
&= 4 U^2 (36 - |s|^2) + 2 U \bigl(6(q_1^2 + q_2^2) + s_1(q_1^2 - q_2^2) + 2 s_2 q_1 q_2\bigr) \\
&= 2 U \bigl(6|q|^2 + \operatorname{Re}(s \bar q^2) - 2 U (|s|^2 - 36)\bigr).
\end{aligned}
$$
Dividing by $2U > 0$ gives (7). $\square$

---

## 3. Conformal radius, Fourier identity, and initial Schur bounds

Let $\Omega$ be an admissible nontriangle, and let $f : \mathbb{D} \to \Omega$ be the unique Riemann map with $f(0) = 0$ and $f'(0) = R > 0$. By Carathéodory's theorem, $f$ extends homeomorphically to $\overline{\mathbb{D}} \to \overline{\Omega}$. Write
$$
f(\zeta) = R \tilde f(\zeta), \qquad \tilde f(\zeta) = \sum_{j=1}^{\infty} \tilde a_j \zeta^j \quad (\tilde a_1 = 1), \qquad
q_k := \sum_{j=1}^{\infty} \tilde a_{j+k} \overline{\tilde a_j} \quad (k \ge 0), \qquad
\tilde\delta := \sum_{j=2}^{\infty} |\tilde a_j|^2 = q_0 - 1.
$$
Set $H(\zeta) := 1 + \zeta f''(\zeta)/f'(\zeta)$ and $B(\zeta) := (H(\zeta) - 1)/(H(\zeta) + 1)$.

**Lemma 3.1 (Fourier identity and a priori bounds).** *For every admissible nontriangle $\Omega$:*
1. *We have $q_0 = \frac{4}{3 R^2}$, $q_1 = q_2 = 0$, $c_3 = \frac{6}{R} q_3$ (so $c_3 R = 6 q_3$), and*
$$
P(f(\zeta)) = 6 R^2 \sum_{k=3}^{\infty} q_k \zeta^k \qquad (\zeta \in \mathbb{D}).
\tag{8}
$$
2. *Putting $\mathbb{E}[\psi] := \frac{1}{2\pi}\int_0^{2\pi} \psi(t)\,dt$ and $X(t) := |f(e^{it})|^2 - 1 \in [0, 3]$, we have $\mathbb{E}[X] = \frac{1}{3}$, $15\,\mathbb{E}[X^2] - \mathbb{E}[X^3] \le 4$, and $2 \log R = \mathbb{E}[\log(1 + X)]$.*
3. *With the certified Step 0 inequality (Section 10), $R^2 > \frac{1273}{1000}$, $\tilde\delta < \delta_{\mathrm{cap}} := \frac{474}{10000}$, $|\tilde a_2| \le \tilde\delta$, $|\tilde a_3| \le \tilde\delta$, and if $\gamma_1, \gamma_2$ are defined by $B(\zeta)/\zeta = \gamma_1 + (1 - |\gamma_1|^2)\gamma_2 \zeta + O(\zeta^2)$, then*
$$
\gamma_1 = \tilde a_2, \qquad (1 - |\gamma_1|^2)\gamma_2 = 3\tilde a_3 - 3\gamma_1^2, \qquad
|\gamma_1| \le \frac{474}{10000}, \qquad |\gamma_2| < \frac{1495}{10000}.
\tag{9}
$$
4. *For every $a \in \mathbb{D}$ with $|a| \le \rho_{\min} := \frac{17}{32}$, we have $|f(a)| < r_{0,\min} := \frac{23}{32}$.*

*Proof.* (1) The function $\operatorname{Re} P(f(\zeta)) = U(f(\zeta)) + 3|f(\zeta)|^2 - 4$ is harmonic on $\mathbb{D}$, vanishes at $0$, and extends continuously to $\overline{\mathbb{D}}$ with boundary value $3|f(e^{it})|^2 - 4$. By the mean-value property, $\mathbb{E}[|f(e^{it})|^2] = 4/3$. Since $f(s e^{it}) \to f(e^{it})$ uniformly as $s \uparrow 1$, Parseval and monotone convergence give $R^2 q_0 = \lim_{s \uparrow 1} R^2 \sum_{j=1}^{\infty} |\tilde a_j|^2 s^{2j} = 4/3$. For each $k \ge 1$, $\sum_{j=1}^{\infty} |\tilde a_{j+k} \tilde a_j| \le q_0 < \infty$ by Cauchy–Schwarz, so dominated convergence yields $\mathbb{E}[|f(e^{it})|^2 e^{-ikt}] = \lim_{s \uparrow 1} R^2 \sum_{j=1}^{\infty} \tilde a_{j+k} \overline{\tilde a_j} s^{2j+k} = R^2 q_k$. Since $P(f(0)) = 0$, the Schwarz integral formula gives
$$
P(f(\zeta)) = \frac{1}{2\pi}\int_0^{2\pi} \frac{e^{it} + \zeta}{e^{it} - \zeta}\bigl(3|f(e^{it})|^2 - 4\bigr)\,dt
= 6 R^2 \sum_{k=1}^{\infty} q_k \zeta^k.
$$
Comparing with $P(f(\zeta)) = c_3 R^3 \zeta^3 + O(\zeta^4)$ gives $q_1 = q_2 = 0$, $c_3 R = 6 q_3$, and (8).

(2) By Lemma 2.1, $1 < |f(e^{it})| \le 2$, so $X \in [0, 3]$, and $\mathbb{E}[X] = 4/3 - 1 = 1/3$. For $0 < s < 1$, since $P(f(0)) = 0$, $\mathbb{E}[P(f(s e^{it}))^2] = 0$, so $\mathbb{E}[(\operatorname{Re} P(f(s e^{it})))^2] = \mathbb{E}[(\operatorname{Im} P(f(s e^{it})))^2]$. Using $|g| < 1$ on $\Omega$,
$$
2\,\mathbb{E}\bigl[(\operatorname{Re} P(f(s e^{it})))^2\bigr] = \mathbb{E}\bigl[|P(f(s e^{it}))|^2\bigr] \le \mathbb{E}\bigl[|f(s e^{it})|^6\bigr].
$$
Letting $s \uparrow 1$ by uniform continuity of $\operatorname{Re}(P \circ f)$ and $f$ on $\overline{\mathbb{D}}$ gives $2\,\mathbb{E}[(3X - 1)^2] \le \mathbb{E}[(1 + X)^3]$. Expanding with $\mathbb{E}[X] = 1/3$ gives $18\,\mathbb{E}[X^2] - 2 \le 2 + 3\,\mathbb{E}[X^2] + \mathbb{E}[X^3]$, i.e., $15\,\mathbb{E}[X^2] - \mathbb{E}[X^3] \le 4$. Finally, $f(\zeta)/\zeta$ (with value $R$ at $0$) is holomorphic and nonvanishing on $\mathbb{D}$ and continuous and nonvanishing on $\overline{\mathbb{D}}$, so $\log|f(\zeta)/\zeta|$ is harmonic on $\mathbb{D}$ and continuous on $\overline{\mathbb{D}}$; its mean value at $0$ gives $2\log R = \mathbb{E}[\log(1 + X)]$.

(3) Set $\alpha_1 = \frac{91886}{100000}$ and $\alpha_2 = \frac{162235}{10000000}$. Step 0 of `verify.py` certifies that $h(x) := \log(1 + x) - \alpha_1 x + \alpha_2 (15 x^2 - x^3) \ge 0$ for all $x \in [0, 3]$ (via $h(0) = 0$ and $h' > 0$ on $[0, 1/100]$, and centered mean-value bisection on $[1/100, 3]$). Taking expectations and using (2) yields
$$
2\log R \ge \frac{\alpha_1}{3} - 4\alpha_2,
$$
and Step 0 certifies $R^2 \ge \exp(\alpha_1/3 - 4\alpha_2) > \frac{1273}{1000}$ and $\tilde\delta = \frac{4}{3 R^2} - 1 < \delta_{\mathrm{cap}} = \frac{474}{10000}$. For $k \in \{1, 2\}$, $0 = q_k = \tilde a_{1+k} + \sum_{j=2}^{\infty} \tilde a_{j+k} \overline{\tilde a_j}$ and Cauchy–Schwarz give $|\tilde a_{1+k}| \le \tilde\delta$. Expanding $\tilde f'(\zeta) = 1 + 2\tilde a_2 \zeta + 3\tilde a_3 \zeta^2 + O(\zeta^3)$ gives $H(\zeta) = 1 + 2\tilde a_2 \zeta + (6\tilde a_3 - 4\tilde a_2^2)\zeta^2 + O(\zeta^3)$, hence
$$
B(\zeta) = \frac{\tilde a_2 \zeta + (3\tilde a_3 - 2\tilde a_2^2)\zeta^2 + O(\zeta^3)}{1 + \tilde a_2 \zeta + O(\zeta^2)}
= \tilde a_2 \zeta + (3\tilde a_3 - 3\tilde a_2^2)\zeta^2 + O(\zeta^3).
$$
Thus $\gamma_1 = \tilde a_2$, $(1 - |\gamma_1|^2)\gamma_2 = 3\tilde a_3 - 3\gamma_1^2$, and $|\gamma_2| \le (3\delta_{\mathrm{cap}} + 3\delta_{\mathrm{cap}}^2)/(1 - \delta_{\mathrm{cap}}^2) < \frac{1495}{10000}$ (verified exactly in Step 0).

(4) Since $q_0 \ge 1$, $R \le \sqrt{4/3}$. For $\rho = |a| \le \rho_{\min}$, Cauchy–Schwarz gives
$$
|f(a)| \le R\left(\rho + \sum_{j=2}^{\infty} |\tilde a_j| \rho^j\right)
\le \sqrt{\frac{4}{3}}\left(\rho_{\min} + \frac{\sqrt{\delta_{\mathrm{cap}}}\,\rho_{\min}^2}{\sqrt{1 - \rho_{\min}^2}}\right),
$$
which Step 0 certifies to be strictly less than $\frac{23}{32}$. $\square$

---

## 4. Polygonal reduction, first-crossing radius, and the bound $\kappa < 2$

For any bounded open convex domain $D$ containing $0$, write $U_D = 12 u_D = 4 - 3|z|^2 + \operatorname{Re} P_D(z)$ with $P_D$ holomorphic on $D$ and $\operatorname{Im} P_D(0) = 0$, and define the normalization map
$$
G(D) := \left(U_D(0) - 4,\ (U_D)_{x_1}(0),\ (U_D)_{x_2}(0),\ \frac{(U_D)_{x_1 x_1}(0) + 6}{2},\ \frac{(U_D)_{x_1 x_2}(0)}{2}\right) \in \mathbb{R}^5,
$$
where $z = x_1 + i x_2$. Since $\Delta U_D = -12$, $D$ is admissible if and only if $G(D) = 0$. For an integer $m \ge 3$, let $\mathcal{P}_m$ denote the set of admissible bounded open convex polygons with at most $m$ sides.

**Lemma 4.1 (Polygonal approximation and first-crossing extremizer).** *Suppose there exist an admissible domain $\Omega$ and $z_1 \in \mathbb{D}$ with $|F_\Omega(z_1)| > 1$. Then there exist an integer $m \ge 30$, a radius $r_0 \in (\frac{23}{32}, 1)$, a real number $M$ satisfying*
$$
1 < M \le 1 + \min(2^{-20}, 1 - r_0),
\tag{10}
$$
*a polygon $Q \in \mathcal{P}_m$ (not an extremal triangle), and a point $z_0$ with $|z_0| = r_0$ such that*
$$
M = M_m(r_0) := \sup_{D \in \mathcal{P}_m,\ |z| = r_0} |F_D(z)| = |F_Q(z_0)|.
$$

*Proof.* Since $|F_\Omega(z_1)| > 1$, $\Omega$ is not an extremal triangle, so $\overline{\mathbb{D}} \subset \Omega \subset B_2(0)$ and $r_1 := |z_1| \in (0, 1)$ (as $|F_\Omega(0)| = |c_3| < 1$). For small $t \in (0, 1/3)$, put $s_t = (1 - 3t)^{-1/2}$, $\Omega_0 := s_t \{u_\Omega > t\}$, and $U_0(z) := s_t^2 (U_\Omega(z/s_t) - 12t)$. Then $\Omega_0$ is admissible and $F_{\Omega_0}(z) = s_t^{-1} F_\Omega(z/s_t) \to F_\Omega(z)$ as $t \downarrow 0$, so fixing $t > 0$ small enough yields $|F_{\Omega_0}(z_1)| = 1 + \delta_0 > 1$. By Lemma 2.1, $\overline{B_{1 + 2\eta}(0)} \subset \Omega_0 \subset B_2(0)$ for some $\eta > 0$. By Lemma 2.2(2), $U_0$ is real-analytic on an open neighborhood $W$ of $\overline{\Omega_0}$, and on $\partial\Omega_0$ we have $D^2 U_0[\tau, \tau] < 0$. Moreover, for $w_\Omega := -\sqrt{u_\Omega}$ and any $z \in \partial\Omega_0$, we have $z/s_t \in \Omega$ with $u_\Omega(z/s_t) = t < 1/3 = u_\Omega(0)$, so convexity of $w_\Omega$ (Lemma 2.2(1)) gives $0 > w_\Omega(0) - w_\Omega(z/s_t) \ge \nabla w_\Omega(z/s_t) \cdot (-z/s_t)$, hence $z \cdot \nabla U_0(z) = s_t z \cdot \nabla U_\Omega(z/s_t) = 24 s_t w_\Omega(z/s_t)\,(z \cdot \nabla w_\Omega(z/s_t)) < 0$ on $\partial\Omega_0$.

For $y = (y_0, y_1, y_2, y_3, y_4) \in \mathbb{R}^5$, put $U_y(z) := U_0(z) + y_0 + y_1 x_1 + y_2 x_2 + y_3(x_1^2 - x_2^2) + 2 y_4 x_1 x_2$. Then $-\Delta U_y = 12$. By the implicit function theorem in polar coordinates and compactness of $S^1$, for $\rho_y > 0$ sufficiently small and every $|y| \le \rho_y$, there is a unique smooth radial function $\rho(\theta; y)$, depending continuously on $y$ in $C^2(S^1)$, close to the radial function of $\partial\Omega_0$, such that $U_y(\rho(\theta; y) e_\theta) = 0$, $U_y > 0$ on $\Omega_y := \{r e_\theta : 0 \le r < \rho(\theta; y)\}$, $\nabla U_y \ne 0$ and $D^2 U_y[\tau, \tau] < 0$ on $\partial\Omega_y$ (so the simple closed curve $\partial\Omega_y$ has strictly positive curvature everywhere and hence $\Omega_y$ is convex), $\overline{B_{1+\eta}(0)} \subset \Omega_y \subset B_{5/2}(0)$, and $|P_y'(z_1)/(3 z_1^2)| \ge 1 + \delta_0/2$ (where $P_y' = 2\partial_z(U_y + 3|z|^2)$). By uniqueness of the Dirichlet solution, $U_{\Omega_y} = U_y$, so $G(\Omega_y) = y$.

For $m \ge 30$, let $e_j := (\cos\frac{2\pi j}{m}, \sin\frac{2\pi j}{m})$, let $h_y(\nu) := \sup_{z \in \Omega_y} z \cdot \nu$ (continuous in $y$ and $\frac{5}{2}$-Lipschitz in $\nu$, with $1 + \eta \le h_y \le 5/2$), and define the circumscribed polygon
$$
Q_m(y) := \bigcap_{j=1}^{m} \{z \in \mathbb{R}^2 : z \cdot e_j < h_y(e_j)\}.
$$
Clearly $\Omega_y \subset Q_m(y)$. For any $z \in Q_m(y) \setminus \{0\}$, pick $e_j$ within angle $\pi/m$ of $z/|z|$; since $\cos(\pi/m) \ge 1 - \frac{1}{2}(\pi/30)^2 > 5/6$, we get $|z| < \frac{5/2}{5/6} = 3$, so $Q_m(y) \subset B_3(0)$. For any $\nu \in S^1$, choosing $e_j$ with $|\nu - e_j| \le \pi/m$ gives, for every $z \in Q_m(y)$,
$$
z \cdot \nu \le z \cdot e_j + \frac{3\pi}{m} < h_y(e_j) + \frac{3\pi}{m} \le h_y(\nu) + \frac{6\pi}{m} \le \left(1 + \frac{6\pi}{m}\right) h_y(\nu).
$$
Since $\Omega_y$ is open and convex, $\Omega_y = \bigcap_{\nu \in S^1} \{z \cdot \nu < h_y(\nu)\}$, so $\Omega_y \subset Q_m(y) \subset s_m \Omega_y$ with $s_m := 1 + 6\pi/m$. By the maximum principle, $U_y(z) \le U_{Q_m(y)}(z) \le s_m^2 U_y(z/s_m)$ on $\Omega_y$. Using the uniform Lipschitz bound $|\nabla U_y| \le 18\sqrt{2}$ and $U_y \le 27$ from Lemma 2.2(3), $\sup_{\Omega_y} |U_{Q_m(y)} - U_y| = O(1/m)$ uniformly in $|y| \le \rho_y$. Because $U_{Q_m(y)} - U_y$ is harmonic on $B_{1+\eta}(0)$, interior derivative estimates yield $|G(Q_m(y)) - y| = O(1/m)$ and $|P_{Q_m(y)}'(z_1) - P_y'(z_1)| = O(1/m)$ uniformly in $|y| \le \rho_y$. Likewise, if $|h_{y'}(e_j) - h_y(e_j)| < \varepsilon$ for all $j$, then $(1 - \varepsilon) Q_m(y) \subset Q_m(y') \subset (1 + \varepsilon) Q_m(y)$, so the same scaling sandwich shows that $y \mapsto G(Q_m(y))$ is continuous on $\overline{B_{\rho_y}(0)}$. Choosing $m \ge 30$ large enough that $|G(Q_m(y)) - y| \le \rho_y$ and $|P_{Q_m(y)}'(z_1)/(3 z_1^2)| > 1$ for all $|y| \le \rho_y$, Brouwer's fixed-point theorem applied to $y \mapsto y - G(Q_m(y))$ on $\overline{B_{\rho_y}(0)}$ yields $y_*$ with $G(Q_m(y_*)) = 0$. Thus $Q_m(y_*) \in \mathcal{P}_m$ and $M_m(r_1) > 1$.

Next we show $\mathcal{P}_m$ is compact. Every $D \in \mathcal{P}_m$ satisfies $B_1(0) \subset D \subset B_2(0)$ by Lemma 2.1, so (repeating an active side if $D$ has fewer than $m$ sides) $D = \bigcap_{j=1}^m \{z \cdot \nu_j < h_j\}$ with $(\nu_j, h_j) \in (S^1 \times [1, 2])^m$. Given a sequence $D^{(n)} \in \mathcal{P}_m$, pass to a subsequence with $(\nu_j^{(n)}, h_j^{(n)}) \to (\nu_j, h_j)$ and set $D := \bigcap_{j=1}^m \{z \cdot \nu_j < h_j\}$. Then $B_1(0) \subset D$, and any $z \in D$ belongs to $D^{(n)} \subset B_2(0)$ for large $n$, so $D \subset B_2(0)$. For any $\varepsilon \in (0, 1)$, once $2|\nu_j^{(n)} - \nu_j| + |h_j^{(n)} - h_j| < \varepsilon$ for all $j$, we have $(1 - \varepsilon) D \subset D^{(n)} \subset (1 + \varepsilon) D$ (since $|z| < 2$ and $h_j, h_j^{(n)} \ge 1$). Hence $(1 - \varepsilon)^2 U_D(z/(1 - \varepsilon)) \le U_{D^{(n)}}(z) \le (1 + \varepsilon)^2 U_D(z/(1 + \varepsilon))$ on $(1 - \varepsilon) D$. By uniform continuity of $U_D$ on $\overline{D}$, $U_{D^{(n)}} \to U_D$ locally uniformly on $\mathbb{D}$; since $U_{D^{(n)}} - U_D$ is harmonic on $\mathbb{D}$, all derivatives converge locally uniformly on $\mathbb{D}$, so $G(D) = 0$ ($D \in \mathcal{P}_m$) and $F_{D^{(n)}} \to F_D$ locally uniformly on $\mathbb{D}$ (including near $0$, by the maximum modulus principle on small circles centered at $0$). Therefore $M_m(r)$ is attained for every $r \in [0, 1)$.

For every $D \in \mathcal{P}_m$, $|g_D| \le 1$ on $\mathbb{D}$, so Schwarz–Pick gives $|g_D'(z)| \le (1 - |g_D(z)|^2)/(1 - |z|^2)$ (trivially $0 \le 0$ when $|g_D| \equiv 1$) and thus, for $r = |z| < 1$,
$$
1 - |F_D(z)| \ge 1 - |g_D(z)| - \frac{r(1 - |g_D(z)|^2)}{3(1 - r^2)}
= (1 - |g_D(z)|)\left(1 - \frac{r(1 + |g_D(z)|)}{3(1 - r^2)}\right).
$$
In particular, $|F_D|$ is uniformly bounded on compact subsets of $\mathbb{D}$, so by Cauchy's estimate $|F_D'|$ is uniformly bounded on $\overline{B_{r_1}(0)}$, making $M_m$ continuous on $[0, r_1]$. For $r \le \frac{23}{32}$, $3 r^2 + 2 r - 3 \le 3(\frac{23}{32})^2 + 2(\frac{23}{32}) - 3 = -\frac{13}{1024} < 0$, so $2r < 3(1 - r^2)$ and $|F_D(z)| \le 1$. Since $T_1 \in \mathcal{P}_m$, $M_m(r) = 1$ for all $r \in [0, \frac{23}{32}]$. Put $r_* := \sup\{r \in [0, r_1] : M_m(r) = 1\}$; then $\frac{23}{32} \le r_* < r_1 < 1$ and $M_m(r_*) = 1$. By continuity of $M_m$ at $r_*$, there exists $r_0 \in (r_*, r_1) \subset (\frac{23}{32}, 1)$ satisfying (10). Any $(Q, z_0)$ attaining $M_m(r_0)$ has $M > 1$, so $Q$ is not an extremal triangle. $\square$

**Lemma 4.2 (Julia's lemma, Makar-Limanov constraint, and $\kappa < 2$).** *Let $\Omega$ be an admissible nontriangle, let $z_0 \in \overline{\mathbb{D}} \setminus \{0\}$ with $r_0 = |z_0|$, and suppose $M := |F(z_0)| = \max_{|z| \le r_0} |F(z)| \ge 1$. Write $F(z_0) = M c$ with $c = e^{i\gamma} \in S^1$, $\zeta_0 := c z_0^3 / r_0^3$, and $x := \operatorname{Re}\zeta_0 \in [-1, 1]$. Then:*
1. *The number $\kappa := z_0 F'(z_0) / F(z_0)$ is real and strictly positive, and $P''(z_0) = 3(2 + \kappa) M c z_0$. Put $h(\zeta) := \frac{\bar c}{M} F(z_0 \zeta)$ and $\phi_J(r, s) := \frac{1 - r}{1 + r} + \frac{4 r s}{1 - r^2}$. For every $w = r e^{i\theta} \in \mathbb{D}$, $\frac{|1 - w|^2}{1 - |w|^2} = \phi_J(r, \sin^2(\theta/2))$ (taking $s = 0$ if $w = 0$). For every $\zeta \in \mathbb{D}$, we have $|h(\zeta)| < 1$ and $\frac{|1 - h(\zeta)|^2}{1 - |h(\zeta)|^2} \le \kappa \frac{|1 - \zeta|^2}{1 - |\zeta|^2}$. In particular, with $w_0 := h(0) = \frac{\bar c}{M} c_3$, $r_w := |w_0| < 1$, and $s_w := \sin^2(\frac{\gamma - \arg c_3}{2})$ (or $s_w = 0$ if $c_3 = 0$),*
$$
\kappa \ge \frac{|1 - w_0|^2}{1 - |w_0|^2} = \phi_J(r_w, s_w).
\tag{11}
$$
   *On $[0, 1)$, $r \mapsto \frac{1 - r}{1 + r}$ is strictly decreasing and $r \mapsto \frac{4r}{1 - r^2}$ is strictly increasing. For fixed $s \ge 0$, $\partial_r \phi_J(r, s) = \frac{2(2s(1 + r^2) - (1 - r)^2)}{(1 - r^2)^2}$, so if $2s(1 + r_{\mathrm{lo}}^2) \ge (1 - r_{\mathrm{lo}})^2$ then $\phi_J(\cdot, s)$ is nondecreasing on $[r_{\mathrm{lo}}, 1)$.*
2. *At $z_0$, inequality (7) takes the form*
$$
2 U(z_0)\bigl(9(M r_0)^2 (2 + \kappa)^2 - 36\bigr)
\le 54 r_0^2 \bigl((M r_0)^2 + 4 - 4 M r_0 x\bigr)
  + 27 (2 + \kappa) r_0^2 (M r_0)\bigl(((M r_0)^2 + 4) x - 4 M r_0\bigr).
\tag{12}
$$
3. *Define $m(\kappa) := 3 \int_0^1 t^2 \frac{\kappa(1 - t)}{1 + t + \kappa(1 - t)}\,dt \in (0, 1)$, which is strictly increasing on $(0, \infty)$. Setting $w_g := \frac{\bar c}{M} g(z_0)$, $r_g := |w_g| < 1$, and $s_g := \sin^2(\frac{\gamma - \arg g(z_0)}{2})$ (or $s_g = 0$ if $g(z_0) = 0$), we have $1 - \operatorname{Re} w_g = (1 - r_g) + 2 r_g s_g > 0$ and*
$$
m(\kappa) \ge \frac{|1 - w_g|^2}{2(1 - \operatorname{Re} w_g)} = \frac{\phi_J(r_g, s_g)}{1 + \phi_J(r_g, s_g)} \ge \frac{1 - r_g}{2} \ge \frac{1 - |g(z_0)|}{2}.
$$
   *If $M - 1 \le 1 - r_0$, then*
$$
U(z_0) \ge (1 - r_0)\bigl((2 + r_0)^2 - r_0^3\bigr) + M r_0^3 (1 + x)\bigl(1 - m(\kappa)\bigr).
\tag{13}
$$
4. *For $\kappa \ge 1$, $1 - m(\kappa) \ge \frac{101}{32(\kappa + 3)} > \frac{3}{\kappa + 3}$. If in addition $r_0 \in [\frac{23}{32}, 1)$ and $1 < M \le 1 + \min(2^{-20}, 1 - r_0)$, then $\kappa < 2$.*

*Proof.* (1) Since $\overline{\mathbb{D}} \subset \Omega$, $h(\zeta) := \frac{\bar c}{M} F(z_0 \zeta)$ is holomorphic on a neighborhood of $\overline{\mathbb{D}}$, satisfies $|h| \le 1$ on $\mathbb{D}$, $h(1) = 1$, and $|h(0)| = |c_3|/M < 1$ (Lemma 2.1), so $|h| < 1$ on $\mathbb{D}$ by the maximum modulus principle. Since $\theta \mapsto |h(e^{i\theta})|^2$ has a maximum at $\theta = 0$, $0 = 2\operatorname{Re}(i h'(1)) = -2\operatorname{Im} h'(1)$, so $\kappa = h'(1) \in \mathbb{R}$. For any $\zeta \in \mathbb{D}$ and $s \in (0, 1)$, Schwarz–Pick gives $|\frac{h(s) - h(\zeta)}{1 - \overline{h(s)} h(\zeta)}|^2 \le |\frac{s - \zeta}{1 - s\zeta}|^2$; subtracting both sides from $1$ and rearranging gives
$$
\frac{|1 - \overline{h(s)} h(\zeta)|^2}{1 - |h(\zeta)|^2}
\le \frac{1 - |h(s)|^2}{1 - s^2} \cdot \frac{|1 - s\zeta|^2}{1 - |\zeta|^2}.
$$
Letting $s \uparrow 1$ and using $\lim_{s \uparrow 1} \frac{1 - |h(s)|^2}{1 - s^2} = \lim_{s \uparrow 1} \frac{1 - \operatorname{Re} h(s)}{1 - s} = \kappa$ yields $|1 - h(\zeta)|^2 / (1 - |h(\zeta)|^2) \le \kappa |1 - \zeta|^2 / (1 - |\zeta|^2)$ for every $\zeta \in \mathbb{D}$. For $w = r e^{i\theta} \in \mathbb{D}$, expanding $|1 - w|^2 = (1 - r)^2 + 4 r \sin^2(\theta/2)$ gives $|1 - w|^2/(1 - |w|^2) = \phi_J(r, \sin^2(\theta/2))$; setting $\zeta = 0$ gives (11) and $\kappa > 0$. On $[0, 1)$, $\frac{d}{dr}\frac{1 - r}{1 + r} = \frac{-2}{(1 + r)^2} < 0$ and $\frac{d}{dr}\frac{4r}{1 - r^2} = \frac{4(1 + r^2)}{(1 - r^2)^2} > 0$; combining them gives the stated formula for $\partial_r \phi_J(r, s)$, and $2s(1 + r^2) - (1 - r)^2$ is strictly increasing in $r \in [0, 1]$. Also $P''(z_0) = (3 z^2 F)'(z_0) = 3(2 + \kappa) M c z_0$.

(2) At $z_0$, $q = 3\bar z_0 (M r_0 \zeta_0 - 2)$ (since $c z_0^2 / \bar z_0 = c z_0^3 / r_0^2 = r_0 \zeta_0$) and $s = 3(2 + \kappa) M c z_0$. Thus $|s|^2 = 9(M r_0)^2 (2 + \kappa)^2$, $|q|^2 = 9 r_0^2 ((M r_0)^2 + 4 - 4 M r_0 x)$, and
$$
s \bar q^2 = 27(2 + \kappa) M c z_0^3 (M r_0 \bar\zeta_0 - 2)^2
= 27(2 + \kappa) r_0^2 (M r_0)\bigl((M r_0)^2 \bar\zeta_0 - 4 M r_0 + 4\zeta_0\bigr).
$$
Taking the real part and substituting into (7) gives (12).

(3) For $t \in [0, 1)$, put $\lambda_t := \kappa(1 - t)/(1 + t)$ and $v_t := 1 - h(t)$. Since $1 - |h(t)|^2 = 2\operatorname{Re} v_t - |v_t|^2$, Julia's inequality $|v_t|^2 \le \lambda_t (2\operatorname{Re} v_t - |v_t|^2)$ rearranges to $|v_t - m_t| \le m_t$ with $m_t := \lambda_t / (1 + \lambda_t) = \frac{\kappa(1 - t)}{1 + t + \kappa(1 - t)}$. Since $P(z_0) = \int_0^1 z_0 P'(t z_0)\,dt = 3 M c z_0^3 \int_0^1 t^2 h(t)\,dt = M r_0^3 \zeta_0 (1 - \eta)$ with $\eta := 3\int_0^1 t^2 v_t\,dt$, the triangle inequality gives $|\eta - m(\kappa)| \le m(\kappa)$. For each $t \in [0, 1)$, $m_t = 1 - \frac{1 + t}{1 + t + \kappa(1 - t)}$ is strictly increasing in $\kappa$, so $m(\kappa)$ is strictly increasing on $(0, \infty)$. Since $P(z_0) = z_0^3 g(z_0) = M c z_0^3 (1 - \eta)$, we have $1 - \eta = w_g$, and Lemma 2.1 gives $r_g = |g(z_0)|/M \le |g(z_0)| < 1$. Thus $\operatorname{Re}\eta = 1 - \operatorname{Re} w_g = (1 - r_g) + 2 r_g s_g \ge 1 - r_g > 0$. Squaring $|\eta - m(\kappa)| \le m(\kappa)$ yields $|\eta|^2 \le 2 m(\kappa)\operatorname{Re}\eta$, and using $2(1 - \operatorname{Re} w_g) = |1 - w_g|^2 + (1 - |w_g|^2)$ gives
$$
m(\kappa) \ge \frac{|1 - w_g|^2}{2(1 - \operatorname{Re} w_g)} = \frac{\phi_J(r_g, s_g)}{1 + \phi_J(r_g, s_g)} \ge \frac{(1 - r_g)/(1 + r_g)}{1 + (1 - r_g)/(1 + r_g)} = \frac{1 - r_g}{2} \ge \frac{1 - |g(z_0)|}{2},
$$
since $\tau \mapsto \tau/(1 + \tau)$ is increasing on $[0, \infty)$ and $\phi_J(r_g, s_g) \ge (1 - r_g)/(1 + r_g)$. Furthermore,
$$
\operatorname{Re}\bigl(\zeta_0(1 - \eta)\bigr) = (1 - m(\kappa)) x - \operatorname{Re}\bigl(\zeta_0(\eta - m(\kappa))\bigr)
\ge (1 - m(\kappa)) x - m(\kappa) = -1 + (1 + x)(1 - m(\kappa)).
$$
Using $4 - 3 r_0^2 - r_0^3 = (1 - r_0)(2 + r_0)^2$ and $M - 1 \le 1 - r_0$, we obtain
$$
U(z_0) \ge (1 - r_0)(2 + r_0)^2 - (M - 1) r_0^3 + M r_0^3 (1 + x)(1 - m(\kappa)),
$$
which implies (13).

(4) For $\kappa \ge 1$, $t \mapsto 1 + t + \kappa(1 - t)$ is nonincreasing, so on $[1/2, 1]$ it is at most $(\kappa + 3)/2$. Thus
$$
1 - m(\kappa) = 3 \int_0^1 \frac{t^2(1 + t)}{1 + t + \kappa(1 - t)}\,dt
\ge \frac{6}{\kappa + 3} \int_{1/2}^1 (t^2 + t^3)\,dt
= \frac{101}{32(\kappa + 3)} > \frac{3}{\kappa + 3}.
$$
Now suppose $\kappa = 2 + \tau$ with $\tau \ge 0$, $r_0 \in [\frac{23}{32}, 1)$, and $1 < M \le 1 + \min(2^{-20}, 1 - r_0)$. Then $(2 + \kappa) M r_0 \ge 4 r_0 \ge \frac{23}{8} > 2$, so $|s|^2 - 36 = 9(M r_0)^2 (4 + \tau)^2 - 36 > 0$. Replacing $U(z_0)$ in (12) by the right-hand side $U_{\mathrm{lb}}(x)$ of (13), the difference $\Delta_{\mathrm{ML}}(x) := 2 U_{\mathrm{lb}}(x)(|s|^2 - 36) - \mathrm{RHS}(x)$ is affine in $x \in [-1, 1]$. At $x = -1$, $U_{\mathrm{lb}}(-1) \ge 0$ while $\mathrm{RHS}(-1) = 27 r_0^2 (2 + M r_0)^2 (2 - (2 + \kappa) M r_0) < 0$, so $\Delta_{\mathrm{ML}}(-1) > 0$. At $x = 1$, since $(2 + r_0)^2 - r_0^3 > 6$ on $[\frac{23}{32}, 1]$ and $1 - m(\kappa) > 3/(5 + \tau)$, we have $(5 + \tau) U_{\mathrm{lb}}(1) \ge a_0 + a_1 \tau$ with $a_0 = 30(1 - r_0) + 6 r_0^3 M$ and $a_1 = 6(1 - r_0)$. Writing $|s|^2 - 36 = b_0 + b_1 \tau + b_2 \tau^2$ ($b_0 = 144(M r_0)^2 - 36$, $b_1 = 72(M r_0)^2$, $b_2 = 9(M r_0)^2$) and $\mathrm{RHS}(1) = c_0 + c_1 \tau$ with $c_0 = 27 r_0^2 (2 - M r_0)^2 (2 + 4 M r_0)$ and $c_1 = 27 r_0^2 (2 - M r_0)^2 M r_0$, we get $(5 + \tau)\Delta_{\mathrm{ML}}(1) \ge p_0 + p_1 \tau + p_2 \tau^2 + p_3 \tau^3$, where $p_0 = 2 a_0 b_0 - 5 c_0$, $p_1 = 2(a_0 b_1 + a_1 b_0) - (c_0 + 5 c_1)$, $p_2 = 2(a_0 b_2 + a_1 b_1) - c_1$, $p_3 = 2 a_1 b_2 \ge 0$. Step 0 of `verify.py` certifies $(2 + r_0)^2 - r_0^3 > 6$, $b_0, b_1, b_2 > 0$, $p_0, p_1, p_2 > 0$, and $p_3 \ge 0$ on $20$ uniform subintervals covering $[\frac{23}{32}, 1]$. Hence $\Delta_{\mathrm{ML}}(1) > 0$, so $\Delta_{\mathrm{ML}}(x) > 0$ for all $x \in [-1, 1]$, contradicting (12). Therefore $\kappa < 2$. $\square$

The next lemma is the one-sided contact rule of [2, Sections 2–3], applied here to a rescaled superlevel set (since $|z_1| < 1$, only the interior cases are needed); we give a complete self-contained proof.

**Lemma 4.3 (One-sided contact rule).** *Let $\Omega$ be an admissible nontriangle, let $z_0 = r_0 e^{i\theta_{z_0}} \in \mathbb{D} \setminus \{0\}$, and suppose $F(z_0) = M c$ with $c = e^{i\gamma} \in S^1$ and $1 \le M \le 2 - r_0$. Then*
$$
\operatorname{Re}\bigl(M c z_0^3 - P(z_0)\bigr) > 0, \qquad \text{equivalently} \qquad \operatorname{Re}\bigl(e^{3i\theta_{z_0}}(M c - g(z_0))\bigr) > 0.
$$
*Writing $\zeta_0 := c e^{3i\theta_{z_0}} = x + iy$ and $w_g := \frac{\bar c}{M} g(z_0)$, this is equivalent to $x(1 - \operatorname{Re} w_g) + y \operatorname{Im} w_g > 0$. In particular, if $x < 0$, then $y \operatorname{Im} w_g > (-x)(1 - \operatorname{Re} w_g) > 0$ (so $y \ne 0$, and if $g(z_0) \ne 0$ then $y \sin(\arg g(z_0) - \gamma) > 0$), and*
$$
\frac{|1 - w_g|^2}{2(1 - \operatorname{Re} w_g)} > \frac{1 - \operatorname{Re} w_g}{2 y^2}.
$$

*Proof.* If $M = 1$, set $(\Omega_1, u_1, P_1, z_1) := (\Omega, u, P, z_0)$. If $M > 1$, put $t := (1 - M^{-2})/3 \in (0, 1/3)$, $\Omega_1 := M\{u > t\}$, and $u_1(z) := M^2(u(z/M) - t)$. Since $0 < 12t < 4 = U(0) \le U_{\max}$, Lemma 2.2(2) shows that $\Omega_1$ is bounded, open, and convex with $0 \in \Omega_1$ and real-analytic boundary, so $\Omega_1$ is not an extremal triangle. Direct differentiation checks $-\Delta u_1 = 1$ in $\Omega_1$, $u_1 = 0$ on $\partial\Omega_1$, $u_1(0) = 1/3$, $\nabla u_1(0) = 0$, and $D^2 u_1(0) = -\frac{1}{2} I$, so $\Omega_1$ is an admissible nontriangle. Moreover, $12 u_1(z) = 4 - 3|z|^2 + \operatorname{Re}(M^2 P(z/M))$, so $P_1(z) = M^2 P(z/M)$ and $F_{\Omega_1}(z) = M^{-1} F(z/M)$. Set $z_1 := M z_0$. Because $0 < r_0 < 1$ and $1 \le M \le 2 - r_0$, we have $0 < |z_1| = M r_0 \le r_0(2 - r_0) = 1 - (1 - r_0)^2 < 1$. By Lemma 2.1, $\overline{\mathbb{D}} \subset \Omega_1$, so $z_1 \in \mathbb{D} \setminus \{0\} \subset \Omega_1 \cap T_c$, $F_{\Omega_1}(z_1) = c$, and $c z_1^3 - P_1(z_1) = M^2(M c z_0^3 - P(z_0))$.

Set $D := \Omega_1 \cap T_c$ (bounded, open, and convex), $A(z) := P_1(z) - c z^3$, and $W := \operatorname{Re} A = 12(u_1 - v_c) \in C(\overline{D})$. By Lemma 2.1, $|F_{\Omega_1}(0)| < 1$, so $A(z) = (F_{\Omega_1}(0) - c) z^3 + O(z^4)$ vanishes to exact order $3$ at $0$; in particular $W$ is nonconstant and harmonic on $D$. Also $A'(z_1) = P_1'(z_1) - 3 c z_1^2 = 0$, so $A(z) - A(z_1)$ vanishes to some finite order $j \ge 2$ at $z_1$.

We record two properties of $W$ for any $b \in \mathbb{R}$. First, every connected component $C$ of $\{z \in D : W(z) > b\}$ satisfies $\overline{C} \cap \{q \in \partial D : W(q) > b\} \ne \emptyset$: by the strong maximum principle, $\max_{\overline{C}} W > b$ is attained at some $q \in \partial C$, and $W = b$ on $\partial C \cap D$, so $q \in \partial D$. Conversely, any connected set $I \subset \{q \in \partial D : W(q) > b\}$ meets the closure of at most one component of $\{W > b\}$: for each $q \in I$, choose $\delta_q > 0$ such that $W > b$ on $\overline{D} \cap B_{\delta_q}(q)$; by convexity of $D$, $D \cap B_{\delta_q}(q)$ is nonempty and connected, hence lies in a unique component $C_q$ of $\{W > b\}$, and any component whose closure contains $q$ intersects $D \cap B_{\delta_q}(q)$ and thus equals $C_q$. If $q' \in I \cap B_{\delta_q}(q)$, then $D \cap B_{\delta_q}(q) \cap B_{\delta_{q'}}(q') \ne \emptyset$ (as $q' \in \overline{D}$), so $q \mapsto C_q$ is locally constant, hence constant, on $I$.

Second, if $p \in D$ has $W(p) = b$ and $A(z) - A(p)$ vanishes to order $j \ge 2$ at $p$, taking a local holomorphic $j$-th root $\psi$ of $A - A(p)$ with $\psi(p) = 0$ and $\psi'(p) \ne 0$ gives an open neighborhood $V_p \Subset D$ of $p$ mapped biholomorphically by $\psi$ onto $B_{\varepsilon_p}(0)$ (for arbitrarily small $\varepsilon_p > 0$). Since $W - b = \operatorname{Re}(\psi^j)$ on $V_p$, the $j$ open positive sectors $S_m^+ := \psi^{-1}(\{\rho e^{i\theta} : 0 < \rho < \varepsilon_p,\ |\theta - 2\pi m/j| < \pi/(2j)\})$ alternate with $j$ open negative sectors $S_m^- := \psi^{-1}(\{\rho e^{i\theta} : 0 < \rho < \varepsilon_p,\ |\theta - (2m + 1)\pi/j| < \pi/(2j)\})$ ($0 \le m < j$). Observe that no Jordan curve $\Gamma \subset D$ with $W \ge b$ on $\Gamma$ can pass through $p$ in such a way that, for some $\rho_0 \in (0, \varepsilon_p)$ and distinct $m_1, m_2$, $\psi(\Gamma \cap \psi^{-1}(B_{\rho_0}(0))) = [0, \rho_0) e^{2\pi i m_1/j} \cup [0, \rho_0) e^{2\pi i m_2/j}$: by the Jordan curve theorem, both the bounded component $U_\Gamma$ and the unbounded component of $\mathbb{C} \setminus \Gamma$ have $p$ on their boundary, so each must contain one of the two connected open wedges of $\psi^{-1}(B_{\rho_0}(0)) \setminus \Gamma$; because $m_1 \ne m_2$, both wedges intersect some $S_m^-$, so $U_\Gamma$ contains a point with $W < b$, while $U_\Gamma \subset D$ (since $D$ is convex, every point of $\mathbb{C} \setminus D$ connects to $\infty$ in $\mathbb{C} \setminus D$ inside a closed supporting half-plane), contradicting the minimum principle on $\overline{U_\Gamma}$. Consequently, distinct sectors $S_{m_1}^+, S_{m_2}^+$ lie in distinct components of $\{W > b\}$: if both lay in one component $C$, taking $\gamma_i := \psi^{-1}([0, \varepsilon_p/2] e^{2\pi i m_i/j})$ ($i = 1, 2$), joining their outer endpoints by a simple arc $\sigma \subset C$ (compact, with $p \notin \sigma$), and trimming $\sigma$ between its last point on $\gamma_1$ and its first subsequent point on $\gamma_2$ would yield such a Jordan curve $\Gamma \subset C \cup \{p\}$.

Applying this at $p = 0$ and $b = 0$ ($j = 3$), $\{W > 0\}$ has at least three distinct components $C_1, C_2, C_3$, containing the three distinct positive sectors of $V_0$. As in the proof of Lemma 2.1, $\{q \in \partial D : W(q) > 0\} = \partial T_c \cap \Omega_1$ consists of three disjoint open line segments $J_1, J_2, J_3$, one inside each open side of $T_c$. By the first property, $\{W > 0\}$ has precisely the three components $C_1, C_2, C_3$, and after relabeling, $\overline{C_r} \cap \{q \in \partial D : W(q) > 0\} \subset J_r$ for $r = 1, 2, 3$.

Suppose for contradiction that $b := W(z_1) \ge 0$. If $b > 0$, then $z_1 \in C_r$ for some $r$; choose $V_{z_1} \subset C_r$. By the second property at $z_1$ ($j \ge 2$), two distinct positive sectors of $V_{z_1}$ lie in distinct components $K_1, K_2$ of $\{W > b\}$. Since each $K_i$ is a connected subset of $\{W > 0\}$ intersecting $V_{z_1} \subset C_r$, we have $K_1, K_2 \subset C_r$, so each $\overline{K_i}$ meets $\{q \in J_r : W(q) > b\}$. On $J_r \subset \partial T_c$, $W = 12 u_1$, so $\{q \in J_r : W(q) > b\} = \{q \in J_r : -\sqrt{u_1(q)} < -\sqrt{b/12}\}$ is convex (hence connected) by Lemma 2.2(1), forcing $K_1 = K_2$ by the first property, a contradiction. If instead $b = 0$, choose $V_0$ and $V_{z_1}$ disjoint. Two distinct positive sectors of $V_{z_1}$ lie in distinct components of $\{W > 0\}$, say $C_1$ and $C_2$. For $i = 1, 2$, take the radial arc $\gamma_{0,i} \subset C_i \cup \{0\}$ in $V_0$ inside $C_i$'s positive sector at $0$ and the radial arc $\gamma_{1,i} \subset C_i \cup \{z_1\}$ in $V_{z_1}$ inside $C_i$'s positive sector at $z_1$, join their outer endpoints by a simple arc $\sigma_i \subset C_i$, and trim $\sigma_i$ between its last point on $\gamma_{0,i}$ and its first subsequent point on $\gamma_{1,i}$ to get a simple arc $\alpha_i \subset C_i \cup \{0, z_1\}$ from $0$ to $z_1$. Since $C_1 \cap C_2 = \emptyset$, $\Gamma := \alpha_1 \cup \alpha_2 \subset D$ is a Jordan curve with $W \ge 0$ on $\Gamma$ that agrees near $0$ with two radial segments in distinct positive sectors of $V_0$, contradicting the observation above.

Therefore $W(z_1) < 0$, so $\operatorname{Re}(M c z_0^3 - P(z_0)) = -M^{-2} W(z_1) > 0$. Dividing by $r_0^3 > 0$ gives $\operatorname{Re}(e^{3i\theta_{z_0}}(M c - g(z_0))) > 0$. Since $e^{3i\theta_{z_0}}(M c - g(z_0)) = M \zeta_0 (1 - w_g) = M(x + iy)\bigl((1 - \operatorname{Re} w_g) - i \operatorname{Im} w_g\bigr)$, dividing by $M > 0$ yields $x(1 - \operatorname{Re} w_g) + y \operatorname{Im} w_g > 0$. When $x < 0$, since $1 - \operatorname{Re} w_g \ge 1 - |w_g| > 0$, we obtain $y \operatorname{Im} w_g > (-x)(1 - \operatorname{Re} w_g) > 0$, hence $y \ne 0$ (and if $g(z_0) \ne 0$, $\operatorname{Im} w_g = |w_g|\sin(\arg g(z_0) - \gamma)$ gives the sign of $y\sin(\arg g(z_0) - \gamma)$). Squaring yields $(\operatorname{Im} w_g)^2 > (x^2/y^2)(1 - \operatorname{Re} w_g)^2$, so using $x^2 + y^2 = 1$, $|1 - w_g|^2 > (1 - \operatorname{Re} w_g)^2 / y^2$; dividing by $2(1 - \operatorname{Re} w_g) > 0$ gives the final inequality. $\square$

---

## 5. Hadamard variation, reduction to quadrilaterals, and multipliers

Throughout Sections 5–9, let $(m, r_0, M, Q, z_0)$ be as in Lemma 4.1, with $F_Q(z_0) = M c$, $c = e^{i\gamma} \in S^1$, and $\kappa = z_0 F_Q'(z_0)/F_Q(z_0) \in (0, 2)$ (by the maximum modulus principle, $\max_{|z| \le r_0} |F_Q(z)| = M$, so Lemma 4.2 applies). Fix $\eta > 0$ such that $\overline{B_{1+\eta}(0)} \subset Q \subset B_2(0)$. Let $f : \mathbb{D} \to Q$ be the Riemann map with $f(0) = 0$ and $f'(0) = R > 0$, and set $a := f^{-1}(z_0) \in \mathbb{D}$; by Lemma 3.1(4), $|a| > \frac{17}{32}$. Let $Q$ have $k$ ($3 \le k \le m$) positive-length open edges $E_0, \dots, E_{k-1}$ and vertices $v_0, \dots, v_{k-1}$ in counterclockwise order (indices mod $k$, with $E_j$ joining $v_j$ to $v_{j+1}$), outward unit normals $\nu_j = (\cos\alpha_j, \sin\alpha_j)$, unit tangents $\tau_j = (-\sin\alpha_j, \cos\alpha_j)$, support heights $h_j > 1$, and exterior turning angles $\pi \beta_j \in (0, \pi)$ at $v_j$ ($\sum_{j=0}^{k-1} \beta_j = 2$). Let $e^{i\theta_j} = f^{-1}(v_j)$ with $\theta_0 < \theta_1 < \dots < \theta_{k-1} < \theta_k := \theta_0 + 2\pi$, so $f$ maps each open arc $I_j := (\theta_j, \theta_{j+1})$ homeomorphically onto $E_j$.

For $v = (\delta h_0, \dots, \delta h_{k-1}, \delta\alpha_0, \dots, \delta\alpha_{k-1}) \in \mathbb{R}^{2k}$, set $\nu_j(v) := (\cos(\alpha_j + \delta\alpha_j), \sin(\alpha_j + \delta\alpha_j))$, $d_j(z; v) := h_j + \delta h_j - z \cdot \nu_j(v)$, and $Q_v := \bigcap_{j=0}^{k-1} \{d_j(z; v) > 0\}$. For $|v| \le v_*$ small, $Q_v$ is a convex $k$-gon with $\overline{B_{1+\eta}(0)} \subset Q_v \subset B_3(0)$ and vertices $v_j(v) = v_j + O(|v|)$. Define $\varphi_j(z; v) := \delta h_j - (z \cdot \tau_j)\delta\alpha_j$, and for any bounded open convex $D \supset \overline{\mathbb{D}}$ set
$$
J(D) := \operatorname{Re}\left(\frac{\bar c\, P_D'(z_0)}{3 z_0^2}\right).
$$
Notice that on each open edge $E_j$, $U_Q(z) + 6(h_j - z \cdot \nu_j)^2$ is harmonic in $Q$ and vanishes continuously on $E_j$, so by odd Schwarz reflection across the line $L_j := \{z \cdot \nu_j = h_j\}$, $U_Q$ extends real-analytically across $E_j$. Moreover, $-\partial_{\nu_j} U_Q > 0$ at every $p \in E_j$: choosing an interior ball $B_\rho(p - \rho \nu_j) \subset Q$, comparison with $3(\rho^2 - |z - (p - \rho\nu_j)|^2)$ yields $-\partial_{\nu_j} U_Q(p) \ge 6\rho > 0$. By Lemma 2.2(3), $|\nabla U_{Q_v}| \le C_P := 18\sqrt{2}$ and $U_{Q_v} \le 27$ for all $|v| \le v_*$.

**Lemma 5.1 (Fréchet Hadamard derivative).** *Define $h_v(z) := (-\partial_{\nu_j} U_Q(z))\,\varphi_j(z; v)$ for $z \in E_j$, and let $H_v$ be the bounded harmonic function on $Q$ defined by*
$$
H_v(f(\zeta)) := \frac{1}{2\pi} \int_0^{2\pi} \frac{1 - |\zeta|^2}{|e^{it} - \zeta|^2} h_v(f(e^{it})) \, dt \qquad (\zeta \in \mathbb{D}).
$$
*Then $\sup_{\overline{B_{1+\eta}(0)}} |U_{Q_v} - U_Q - H_v| = o(|v|)$ as $v \to 0$. Consequently, $v \mapsto G(Q_v)$ and $v \mapsto J(Q_v)$ are continuous on $\overline{B_{v_*}(0)}$ and Fréchet differentiable at $v = 0$.*

*Proof.* Continuity follows from the scaling sandwich of Lemma 4.1. Put $D_v := Q \cap Q_v$ and $W_v := U_{Q_v} - U_Q$, which is harmonic on $D_v$. There is a constant $C_0 > 0$ (independent of $v$) such that $\operatorname{dist}(z, \partial Q_v) \le C_0 |v|$ for $z \in \partial Q \cap \overline{Q_v}$ and $\operatorname{dist}(z, \partial Q) \le C_0 |v|$ for $z \in \partial Q_v \cap \overline{Q}$. By the Lipschitz bound $C_P$ and the maximum principle on $D_v$, $\sup_{D_v} |W_v| \le C_P C_0 |v| =: C_1 |v|$. Also $|h_v| \le C_2 |v|$ on $\partial Q \setminus \{v_0, \dots, v_{k-1}\}$ (taking $C_2 = 4 C_P$).

Write $K_r := \bigcup_{j=0}^{k-1} \overline{B_r(v_j)}$. Fix $\delta > 0$ small enough that the balls $B_{4\delta}(v_j)$ are pairwise disjoint and disjoint from $\overline{B_{1+\eta}(0)}$ and from all edges not incident to $v_j$. Choose $\delta_1 = \delta_1(\delta) > 0$ so that for every $j$ and every $p \in E_j \setminus K_{2\delta}$, $B_{\delta_1}(p)$ meets no other edge of $Q$ (nor of $Q_v$ for $|v|$ sufficiently small). Let $V_0$ be the odd Schwarz reflection of $U_Q + 6 d_j(\cdot; 0)^2$ across $L_j$ on $B_{\delta_1}(p)$, and, letting $p_v$ be the orthogonal projection of $p$ onto $L_j(v) := \{d_j(\cdot; v) = 0\}$ (so $B_{3\delta_1/4}(p) \subset B_{7\delta_1/8}(p_v) \subset B_{\delta_1}(p)$ for $|v|$ sufficiently small), let $V_v$ be the odd Schwarz reflection of $U_{Q_v} + 6 d_j(\cdot; v)^2$ across $L_j(v)$ on $B_{7\delta_1/8}(p_v)$. Both are harmonic on $B_{3\delta_1/4}(p)$, uniformly bounded by a constant independent of $v$, and uniformly Lipschitz (since $|\nabla U_{Q_v}| \le C_P$ and $d_j$ is $1$-Lipschitz). Because the orthogonal reflections across $L_j(v)$ and $L_j$ differ by $O(|v|)$ and $|U_{Q_v} - U_Q| \le C_1 |v|$ on $D_v$ (while $|U_Q|, |U_{Q_v}| = O(|v|)$ in the $O(|v|)$-strip between $L_j$ and $L_j(v)$), we have $\sup_{B_{3\delta_1/4}(p)} |V_v - V_0| = O(|v|)$. Interior derivative estimates for harmonic functions yield $|D^2 U_Q|, |D^2 U_{Q_v}| \le C_\delta$ and $|\nabla U_{Q_v} - \nabla U_Q| = O_\delta(|v|)$ uniformly on $B_{\delta_1/2}(p)$ for all $p \in E_j \setminus K_{2\delta}$.

Choose $\chi_\delta \in C(\partial Q, [0, 1])$ equal to $0$ on $K_\delta$ and $1$ outside $K_{2\delta}$, and let $H_{v,\delta} \in C(\overline{Q})$ be the harmonic extension of $\chi_\delta h_v$ (so $H_{v,\delta} = \sum_{i=1}^{2k} v_i H_{e_i,\delta}$, where each $H_{e_i,\delta}$ is uniformly continuous on $\overline{Q}$ and $|H_{v,\delta}| \le C_2 |v|$). Also let $\beta_\delta \in C(\overline{Q})$ be the harmonic extension of a continuous function on $\partial Q$ with values in $[0, 1]$, equal to $1$ on $\partial Q \cap K_{7\delta/2}$ and $0$ outside $K_{4\delta}$. For $|v|$ sufficiently small (depending on $\delta$), inspect $z \in \partial D_v$:
- If $z \in (E_j \cap \overline{Q_v}) \setminus K_{3\delta}$, then $\chi_\delta(z) = 1$, $U_Q(z) = 0$, $z_v := z + d_j(z; v)\nu_j(v) \in E_j(v)$ has $U_{Q_v}(z_v) = 0$, and $0 \le d_j(z; v) = \varphi_j(z; v) + O(|v|^2)$. Taylor's theorem and $|\nabla U_{Q_v} - \nabla U_Q| = O_\delta(|v|)$ give $W_v(z) = U_{Q_v}(z) = (-\partial_{\nu_j} U_Q(z))\varphi_j(z; v) + O_\delta(|v|^2) = H_{v,\delta}(z) + O_\delta(|v|^2)$.
- If $z \in (E_j(v) \cap \overline{Q}) \setminus K_{3\delta}$, then $U_{Q_v}(z) = 0$, $p := z + d_j(z; 0)\nu_j \in E_j \setminus K_{2\delta}$ has $U_Q(p) = 0$, $\chi_\delta(p) = 1$, and $0 \le d_j(z; 0) = -\varphi_j(p; v) + O(|v|^2)$. Taylor's theorem gives $W_v(z) = -U_Q(z) = h_v(p) + O_\delta(|v|^2) = H_{v,\delta}(p) + O_\delta(|v|^2)$, and uniform continuity of the $2k$ basis functions $H_{e_i,\delta}$ gives $|H_{v,\delta}(z) - H_{v,\delta}(p)| = o_\delta(|v|)$.
- If $z \in \partial D_v \cap K_{3\delta}$, then $\operatorname{dist}(z, \partial Q \cap K_{7\delta/2}) \le C_0 |v|$, so $\beta_\delta(z) \ge 1/2$ for $|v|$ sufficiently small, while $|W_v(z) - H_{v,\delta}(z)| \le (C_1 + C_2)|v| \le 2(C_1 + C_2)|v| \beta_\delta(z)$.

By the maximum principle on $D_v$, $|W_v - H_{v,\delta}| \le 2(C_1 + C_2)|v| \beta_\delta + o_\delta(|v|)$ on $D_v$. Since $1 - \chi_\delta$ vanishes outside $K_{2\delta} \subset K_{7\delta/2}$, comparing Poisson integrals gives $|H_v - H_{v,\delta}| \le C_2 |v| \beta_\delta$ on $Q$. Hence
$$
\limsup_{v \to 0} \frac{1}{|v|} \sup_{\overline{B_{1+\eta}(0)}} |W_v - H_v|
\le (2 C_1 + 3 C_2) \sup_{\overline{B_{1+\eta}(0)}} \beta_\delta.
$$
As $\delta \downarrow 0$, $f^{-1}(\partial Q \cap K_{4\delta})$ shrinks to the finite set $\{e^{i\theta_0}, \dots, e^{i\theta_{k-1}}\}$ of Lebesgue measure $0$, while the Poisson kernel is uniformly bounded on the compact set $f^{-1}(\overline{B_{1+\eta}(0)}) \subset \mathbb{D}$. Thus $\sup_{\overline{B_{1+\eta}(0)}} \beta_\delta \to 0$, proving the first claim. Since $W_v - H_v$ is harmonic on $B_{1+\eta}(0)$, interior derivative estimates at $0$ and $z_0$ give Fréchet differentiability of $G(Q_v)$ and $J(Q_v)$ at $v = 0$. $\square$

**Lemma 5.2 (Reduction to $k = 4$ and multiplier identities).** *We have:*
1. *For every $j$, $|v_j| > \sec(\pi\beta_j / 2)$ and $\beta_j < 2/3$.*
2. *$k = 4$, and $DG(0) : \mathbb{R}^8 \to \mathbb{R}^5$ has rank $5$.*
3. *There exist $\lambda \in \mathbb{R}^5$ with $DJ(0) - \lambda \cdot DG(0) = 0$, and corresponding constants $l_0 \in \mathbb{R}$, $L_1 \in \mathbb{C}$, $L_2 \in \mathbb{C} \setminus \{0\}$, such that, setting*
$$
\mu := \frac{2\bar c}{3 z_0^2 f'(a)}, \qquad
K(t) := \operatorname{Re}\frac{\mu e^{it}}{(e^{it} - a)^2}, \qquad
\Psi(t) := K(t) - l_0 - \operatorname{Re}(\bar L_1 e^{it}) - \operatorname{Re}(\bar L_2 e^{2it}),
\tag{14}
$$
   *the polynomial $P_8(w)$ defined by*
$$
\begin{aligned}
P_8(w) &:= \frac{\mu}{2} w^3 (1 - \bar a w)^2 + \frac{\bar\mu}{2} w^3 (w - a)^2 - (w - a)^2 (1 - \bar a w)^2 T(w), \\
T(w) &:= \frac{L_2}{2} + \frac{L_1}{2} w + l_0 w^2 + \frac{\bar L_1}{2} w^3 + \frac{\bar L_2}{2} w^4
\end{aligned}
\tag{15}
$$
   *satisfies $P_8(e^{it}) = e^{4it} |e^{it} - a|^4 \Psi(t)$, has degree $8$, and has all $8$ of its roots simple and lying on $S^1 \setminus \{e^{i\theta_0}, e^{i\theta_1}, e^{i\theta_2}, e^{i\theta_3}\}$, with exactly two roots in each open arc $I_j = (\theta_j, \theta_{j+1})$. In particular, $\Psi(\theta_0), \Psi(\theta_1), \Psi(\theta_2), \Psi(\theta_3)$ are all nonzero and share the same sign.*
4. *Moreover, $l_0$ and $L_1$ are determined by*
$$
l_0 = -\frac{(1 + \kappa) M}{8}, \qquad
L_{1,0} := \frac{2\bar c / z_0^2 - (2 + \kappa) M / \bar z_0}{3 R}, \qquad
L_1 = L_{1,0} - \tilde a_2 L_2 + \frac{1}{2} \bar c_3 R \bar L_2.
\tag{16}
$$
   *Consequently, $\Psi(t) = K(t) - l_0 - \operatorname{Re}(\bar L_{1,0} e^{it}) - \operatorname{Re}(\bar L_2 g(t))$ with $g(t) := e^{2it} - \overline{\tilde a_2} e^{it} + \frac{1}{2}\bar c_3 R e^{-it}$, and $T(w) = T_0(w) + A(w) L_2 + B(w) \bar L_2$ (here and in Section 9, $g(t)$ and $B(w)$ denote these multiplier coefficients, distinct from $g(z) = P(z)/z^3$ and the Blaschke product $B(\zeta)$ of Sections 3, 7, and 8) with*
$$
T_0(w) = \frac{L_{1,0}}{2} w + l_0 w^2 + \frac{\bar L_{1,0}}{2} w^3, \quad
A(w) = \frac{1}{2} - \frac{\tilde a_2}{2} w + \frac{c_3 R}{4} w^3, \quad
B(w) = \frac{\bar c_3 R}{4} w - \frac{\overline{\tilde a_2}}{2} w^3 + \frac{1}{2} w^4.
\tag{17}
$$

*Proof.* (1) At $v_j$, $\nu_{j-1} \cdot \nu_j = \cos(\pi\beta_j)$, so $|\nu_{j-1} + \nu_j| = 2\cos(\pi\beta_j / 2) > 0$. Since $v_j \cdot \nu_{j-1} = h_{j-1} > 1$ and $v_j \cdot \nu_j = h_j > 1$, we get $2 < v_j \cdot (\nu_{j-1} + \nu_j) \le 2|v_j|\cos(\pi\beta_j / 2)$, so $|v_j| > \sec(\pi\beta_j / 2)$. As $v_j \in \overline{Q} \subset \overline{B_2(0)}$, $\sec(\pi\beta_j / 2) < 2$, hence $\beta_j < 2/3$. Since $\sum_{j=0}^{k-1} \beta_j = 2$, this forces $k \ge 4$.

(2)–(3) Put $\Phi(v) := (J(Q_v) - J(Q), G(Q_v)) \in \mathbb{R}^6$. By Lemma 5.1, $\Phi$ is continuous near $0$ and $\Phi(v) = D\Phi(0) v + o(|v|)$. If $D\Phi(0)$ were surjective, choose a linear right inverse $S : \mathbb{R}^6 \to \mathbb{R}^{2k}$ and pick $\rho > 0$ small enough that $|\Phi(Sy) - y| \le \rho/2$ for all $|y| \le \rho$. With $w_0 = (\rho/2, 0, 0, 0, 0, 0)$, Brouwer's fixed-point theorem applied to $y \mapsto y + w_0 - \Phi(Sy)$ on $\overline{B_\rho(0)}$ gives $y_*$ with $G(Q_{Sy_*}) = 0$ and $J(Q_{Sy_*}) = M + \rho/2 > M$; since $Q_{Sy_*} \in \mathcal{P}_m$ and $|F_{Q_{Sy_*}}(z_0)| \ge J(Q_{Sy_*})$, this contradicts maximality of $M$. Thus there exists $(\mu_0, \lambda) \in (\mathbb{R} \times \mathbb{R}^5) \setminus \{0\}$ such that $\mu_0 DJ(0) - \lambda \cdot DG(0) = 0$.

For any $v \in \mathbb{R}^{2k}$, let $\dot P_v$ be the holomorphic function on $Q$ with $\operatorname{Re} \dot P_v = H_v$ and $\operatorname{Im} \dot P_v(0) = 0$. By the Schwarz integral formula,
$$
A_v(\zeta) := \dot P_v(f(\zeta)) = \frac{1}{2\pi} \int_0^{2\pi} \frac{e^{it} + \zeta}{e^{it} - \zeta} h_v(f(e^{it})) \, dt = \sum_{n=0}^{\infty} d_n(v) \zeta^n.
$$
Differentiating at $\zeta = a$ gives $\dot P_v'(z_0) f'(a) = \frac{1}{2\pi}\int_0^{2\pi} \frac{2 e^{it}}{(e^{it} - a)^2} h_v(f(e^{it}))\,dt$, so $DJ(0) v = \frac{1}{2\pi}\int_0^{2\pi} K(t) h_v(f(e^{it}))\,dt$. Moreover, $d_0 = \dot P_v(0) \in \mathbb{R}$, $d_1 = R \dot P_v'(0)$, and $d_2 = \frac{1}{2} R^2 \dot P_v''(0) + R \tilde a_2 \dot P_v'(0)$, so $(d_0, \operatorname{Re} d_1, \operatorname{Im} d_1, \operatorname{Re} d_2, \operatorname{Im} d_2)$ is an invertible real-linear image of $DG(0) v$ (as $R > 0$). Hence $\lambda \cdot DG(0) v = l_0 d_0 + \frac{1}{2}\operatorname{Re}(L_1 d_1) + \frac{1}{2}\operatorname{Re}(L_2 d_2)$ for unique $(l_0, L_1, L_2) \in \mathbb{R} \times \mathbb{C} \times \mathbb{C}$, nonzero whenever $\lambda \ne 0$. Since $d_0 = \frac{1}{2\pi}\int h_v(f(e^{it}))\,dt$ and $d_n = \frac{2}{2\pi}\int h_v(f(e^{it})) e^{-int}\,dt$ ($n \ge 1$), we have $\frac{1}{2}\operatorname{Re}(L_n d_n) = \frac{1}{2\pi}\int \operatorname{Re}(\bar L_n e^{int}) h_v(f(e^{it}))\,dt$. Putting $\Psi_0(t) := \mu_0 K(t) - l_0 - \operatorname{Re}(\bar L_1 e^{it}) - \operatorname{Re}(\bar L_2 e^{2it})$, the relation $\mu_0 DJ(0) - \lambda \cdot DG(0) = 0$ becomes, upon varying $(\delta h_j, \delta\alpha_j)$ independently on each edge $E_j$,
$$
\int_{\theta_j}^{\theta_{j+1}} \Psi_0(t)\, \rho_j(t)\,\bigl(\alpha + \beta s_j(t)\bigr)\,dt = 0 \qquad (\alpha, \beta \in \mathbb{R},\ 0 \le j < k),
$$
where $\rho_j(t) := -\partial_{\nu_j} U_Q(f(e^{it})) > 0$ on $I_j$ and $s_j(t) := f(e^{it}) \cdot \tau_j$ is continuous and strictly monotone on $I_j$. Note that $\Psi_0$ is real-analytic and not identically zero: if $\mu_0 \ne 0$, the $e^{-3it}$ Fourier coefficient of $K(t) = \operatorname{Re}(\mu \sum_{n=1}^{\infty} n a^{n-1} e^{-int})$ is $\frac{3}{2}\mu a^2 \ne 0$; if $\mu_0 = 0$, then $(l_0, L_1, L_2) \ne 0$.

On each $I_j$, $\Psi_0$ must change sign at least twice: if it kept one sign, taking $(\alpha, \beta) = (\pm 1, 0)$ would force $\Psi_0 \equiv 0$ on $I_j$; if it changed sign only once, say at $t_0 \in I_j$, taking $\alpha + \beta s_j(t) = \pm(s_j(t) - s_j(t_0))$ would give a nonnegative integrand not identically zero, again impossible. Thus $\Psi_0$ has at least $2$ distinct zeros in each $I_j$, hence at least $2k \ge 8$ distinct zeros on $S^1 \setminus \{e^{i\theta_j}\}$.

If $\mu_0 = 0$, $\Psi_0$ is a nonzero real trigonometric polynomial of degree at most $2$, which has at most $4$ zeros on $S^1$, a contradiction. This proves both $\mu_0 \ne 0$ (so we rescale to $\mu_0 = 1$ and write $\Psi = \Psi_0$) and, by the same argument applied to any $\lambda \ne 0$ with $\lambda \cdot DG(0) = 0$, that $\operatorname{rank} DG(0) = 5$.

For $w = e^{it}$, $|w - a|^2 = (w - a)(w^{-1} - \bar a) = w^{-1}(w - a)(1 - \bar a w)$, so $w^4 |w - a|^4 = w^2 (w - a)^2 (1 - \bar a w)^2$. Using $\overline{w/(w-a)^2} = w/(1 - \bar a w)^2$ and $w^2(l_0 + \operatorname{Re}(\bar L_1 w) + \operatorname{Re}(\bar L_2 w^2)) = T(w)$, we obtain $P_8(e^{it}) = e^{4it} |e^{it} - a|^4 \Psi(t)$. Since $P_8 \not\equiv 0$ and $\deg P_8 \le 8$, we get $2k \le 8$, hence $k = 4$. Therefore $P_8$ has exact degree $8$ (so its $w^8$ coefficient $-\frac{1}{2}\bar a^2 \bar L_2$ is nonzero, giving $L_2 \ne 0$), and all $8$ roots are simple and lie on $S^1 \setminus \{e^{i\theta_0}, \dots, e^{i\theta_3}\}$, exactly two in each $I_j$. Since $\Psi$ changes sign twice across each $I_j$ and vanishes at no $\theta_j$, all four $\Psi(\theta_j)$ share the same nonzero sign.

(4) For $s$ near $1$, $s Q = Q_{(s-1) v_{\mathrm{sc}}}$ with $v_{\mathrm{sc}} = (h_0, \dots, h_3, 0, \dots, 0)$, and $U_{sQ}(z) = s^2 U_Q(z/s) = 4 s^2 - 3|z|^2 + \operatorname{Re}(s^2 P_Q(z/s))$. Differentiating at $s = 1$ gives $\dot P_{v_{\mathrm{sc}}}(z) = 8 + 2 P_Q(z) - z P_Q'(z)$, so $d_0 = 8$, $d_1 = d_2 = 0$, and $\dot P_{v_{\mathrm{sc}}}'(z_0) = P_Q'(z_0) - z_0 P_Q''(z_0) = 3 M c z_0^2 - 3(2 + \kappa) M c z_0^2 = -3(1 + \kappa) M c z_0^2$. Thus $8 l_0 = DJ(0) v_{\mathrm{sc}} = -(1 + \kappa) M$, giving $l_0 = -(1 + \kappa)M/8$.

For $h \in \mathbb{C}$ near $0$, $Q + h = Q_{v_h}$ with $v_h = (h \cdot \nu_0, \dots, h \cdot \nu_3, 0, \dots, 0)$, and $U_{Q+h}(z) = U_Q(z - h) = 4 - 3|z - h|^2 + \operatorname{Re} P_Q(z - h)$. Differentiating along $\varepsilon h$ at $\varepsilon = 0$ gives $\dot P_{v_h}(z) = 6\bar h z - h P_Q'(z) = 6\bar h z - 3 h c_3 z^2 + O(z^3)$. Composing with $f(\zeta) = R\zeta + R\tilde a_2 \zeta^2 + O(\zeta^3)$ yields $d_0 = 0$, $d_1 = 6\bar h R$, and $d_2 = 6\bar h R \tilde a_2 - 3 h c_3 R^2$. Hence
$$
\frac{1}{2}\operatorname{Re}(L_1 d_1 + L_2 d_2)
= 3 R \operatorname{Re}\!\left(\bar h \Bigl(L_1 + \tilde a_2 L_2 - \frac{1}{2}\bar c_3 R \bar L_2\Bigr)\right),
$$
while $\dot P_{v_h}'(z_0) = 6\bar h - 3(2 + \kappa) M c z_0 h$ gives
$$
DJ(0) v_h = \operatorname{Re}\!\left(\frac{2\bar c}{z_0^2} \bar h - \frac{(2 + \kappa) M}{z_0} h\right)
= \operatorname{Re}\!\left(\bar h \Bigl(\frac{2\bar c}{z_0^2} - \frac{(2 + \kappa) M}{\bar z_0}\Bigr)\right).
$$
Since $h \in \mathbb{C}$ is arbitrary, (16) follows. Substituting (16) into (14) and (15) (using $\operatorname{Re}(c_3 R L_2 e^{it}) = \operatorname{Re}(\bar L_2 \bar c_3 R e^{-it})$) yields $g(t)$ and (17). $\square$

---

## 6. Positivity of $\Psi$ at the vertices

**Lemma 6.1 (Vertex sign).** *We have $\Psi(\theta_j) > 0$ for all $j \in \{0, 1, 2, 3\}$.*

*Proof.* By Lemma 5.2(3), all four $\Psi(\theta_j)$ share one nonzero sign. Suppose for contradiction that $\Psi(\theta_0) = -c_0 < 0$.

Let $\mathcal{L}$ be the linear differential functional on harmonic functions $h$ on $B_{1+\eta/2}(0)$ defined by
$$
\mathcal{L}[h] := \operatorname{Re}\!\left(\frac{2\bar c\, h_z(z_0)}{3 z_0^2}\right) - \lambda \cdot \mathcal{G}[h], \qquad
\mathcal{G}[h] := \bigl(h(0), h_{x_1}(0), h_{x_2}(0), \tfrac{1}{2} h_{x_1 x_1}(0), \tfrac{1}{2} h_{x_1 x_2}(0)\bigr),
$$
so that for any two bounded open convex domains $D_1, D_2 \supset \overline{B_{1+\eta}(0)}$, $\mathcal{G}[U_{D_1} - U_{D_2}] = G(D_1) - G(D_2)$ and $\mathcal{L}[U_{D_1} - U_{D_2}] = (J(D_1) - J(D_2)) - \lambda \cdot (G(D_1) - G(D_2))$.

For any bounded open convex domain $D$ with $\overline{B_{1+\eta}(0)} \subset D \subset B_3(0)$, let $G_D(x, w) = \frac{1}{2\pi}\log\frac{1}{|x - w|} - \mathcal{H}_D(x, w)$ be its Dirichlet Green's function (where $\mathcal{H}_D(\cdot, w) \in C(\overline{D})$ is harmonic and equals $\frac{1}{2\pi}\log\frac{1}{|\cdot - w|}$ on $\partial D$). By conformal invariance, if $f_D : \mathbb{D} \to D$ is a Riemann map with $f_D(0) = 0$, then $G_D(f_D(\zeta), f_D(\xi)) = \frac{1}{2\pi}\log\left|\frac{1 - \bar\xi \zeta}{\zeta - \xi}\right|$, which is symmetric and harmonic in each variable away from the diagonal. For $w \in B_{1+\eta/2}(0)$ and $x \in \partial B_{1 + 3\eta/4}(0)$, $|x - w| \ge \eta/4$ and $|y - w| \le 6$ for $y \in \partial D$, so $0 \le G_D(x, w) \le \frac{1}{2\pi}\log\frac{24}{\eta}$. For any $p \in \partial D$ with outward supporting normal $\nu$, $(p - x) \cdot \nu \ge \eta/4$ on $\partial B_{1 + 3\eta/4}(0)$ (since $B_{1+\eta}(0) \subset D$) and $(p - x) \cdot \nu \ge 0$ on $\partial D$. By the maximum principle on $D \setminus \overline{B_{1 + 3\eta/4}(0)}$ and taking $p \in \partial D$ nearest to $x$,
$$
0 \le G_D(x, w) \le C_0 \operatorname{dist}(x, \partial D) \qquad \bigl(x \in D \setminus B_{1 + 3\eta/4}(0),\ w \in B_{1+\eta/2}(0)\bigr),
$$
with $C_0 := \frac{2}{\pi\eta}\log\frac{24}{\eta}$ independent of $D$. Applying interior derivative estimates in $w \in B_{1+\eta/2}(0)$ to $q_D(x) := \mathcal{L}_w[G_D(x, w)]$ and $q_D^{(i)}(x) := \mathcal{G}_{i,w}[G_D(x, w)]$ ($i = 1, \dots, 5$) gives $|q_D(x)| \le C_1 \operatorname{dist}(x, \partial D)$ and $|q_D^{(i)}(x)| \le C_1 \operatorname{dist}(x, \partial D)$ on $D \setminus B_{1 + 3\eta/4}(0)$. Since $G_D(\cdot, w)$, $q_D$, and $q_D^{(i)}$ are harmonic on $D \setminus \overline{B_{1 + 3\eta/4}(0)}$, applying the interior gradient estimate in $x$ on $B_{d/2}(x)$ with $d = \min(\operatorname{dist}(x, \partial D), \eta/8)$ gives $|\nabla_x G_D(x, w)| \le C_2$ and likewise $|\nabla_x q_D(x)|, |\nabla_x q_D^{(i)}(x)| \le C_2$ uniformly on $D \setminus B_{1 + 7\eta/8}(0)$ for $w \in B_{1+\eta/2}(0)$.

On $Q$, write $G_Q(f(\zeta), f(\xi)) = \frac{1}{4\pi}\log\bigl(1 + \frac{(1 - |\zeta|^2)(1 - |\xi|^2)}{|\zeta - \xi|^2}\bigr)$ and $G_Q(f(\zeta), 0) = \frac{1}{2\pi}\log(1/|\zeta|)$. As $\zeta = r e^{it}$ approaches $S^1$ ($r \uparrow 1$), since $\frac{1 - r^2}{2\log(1/r)} \to 1$ and $\log(1 + s) = s + O(s^2)$, the ratio $G_Q(f(r e^{it}), f(\xi)) / G_Q(f(r e^{it}), 0)$ converges uniformly (in $t \in \mathbb{R}$ and $\xi \in f^{-1}(\overline{B_{1+\eta/2}(0)})$) to the Poisson kernel $P_\xi(t) = \frac{1 - |\xi|^2}{|e^{it} - \xi|^2}$. Since both are harmonic in $w = f(\xi)$, applying $\mathcal{L}_w$ and $\mathcal{G}_w$ yields $q_Q(f(r e^{it})) / G_Q(f(r e^{it}), 0) \to \mathcal{L}_w[P_{f^{-1}(w)}(t)] = \Psi(t)$ uniformly in $t$ as $r \uparrow 1$, and boundedness of $q_Q^{(i)}(f(r e^{it})) / G_Q(f(r e^{it}), 0)$. Because $f^{-1}$ is continuous at $v_0$ with $f^{-1}(v_0) = e^{i\theta_0}$ and $\Psi(\theta_0) = -c_0 < 0$, we may choose $r_\delta > 0$ small enough that $B_{2 r_\delta}(v_0)$ is disjoint from $\overline{B_{1 + \eta}(0)}$ and from $E_1, E_2$ and $v_1, v_2, v_3$, and such that on $Q \cap \overline{B_{2 r_\delta}(v_0)}$,
$$
q_Q \le -\frac{c_0}{2} G_Q(\cdot, 0) \qquad \text{and} \qquad |q_Q^{(i)}| \le \frac{C_3}{2} G_Q(\cdot, 0) \quad (1 \le i \le 5)
$$
for a constant $C_3 > 0$.

By Lemma 5.2(2), let $S : \mathbb{R}^5 \to \mathbb{R}^8$ be a linear right inverse of $DG(0)$, and set $Q(y) := Q_{Sy}$ for $|y| \le y_0$ small. Because the logarithmic singularity cancels, $q_{Q(y)} - q_Q = \mathcal{L}_w[\mathcal{H}_Q(\cdot, w) - \mathcal{H}_{Q(y)}(\cdot, w)]$ is harmonic on all of $Q(y) \cap Q$; by the barrier bound $|q_D(x)| \le C_1 \operatorname{dist}(x, \partial D)$ on $\partial(Q(y) \cap Q)$ and the maximum principle, $\sup_{Q(y) \cap Q} |q_{Q(y)} - q_Q| = O(|y|)$, and similarly for $G_{Q(y)}(\cdot, 0) - G_Q(\cdot, 0)$ and $q_{Q(y)}^{(i)} - q_Q^{(i)}$. Let $p_1 \in E_3$ and $p_2 \in E_0$ be the two points of $\partial B_{r_\delta}(v_0) \cap \partial Q$. By odd Schwarz reflection across $E_3, E_0$ (and $E_3(Sy), E_0(Sy)$) as in Lemma 5.1, the reflected functions $q_{Q(y)}$, $q_{Q(y)}^{(i)}$, and $G_{Q(y)}(\cdot, 0)$ converge in $C^1$ to those of $Q$ on $B_{\rho_0}(p_1) \cup B_{\rho_0}(p_2)$ as $y \to 0$ (for fixed small $\rho_0 \in (0, r_\delta/4)$). At each $p_\ell$, choosing an interior ball $B_\rho(p_\ell - \rho\nu) \subset Q \setminus \overline{B_{1/2}(0)}$ and comparing $G_Q(\cdot, 0)$ on the annulus $B_\rho \setminus \overline{B_{\rho/2}}$ with a positive multiple of $\log(\rho / |x - (p_\ell - \rho\nu)|)$ gives $-\partial_\nu G_Q(p_\ell, 0) > 0$. Since $q_Q + \frac{c_0}{4} G_Q(\cdot, 0) \le -\frac{c_0}{4} G_Q(\cdot, 0)$ in $Q \cap B_{2 r_\delta}(v_0)$ and vanishes on $E_3 \cup E_0$, its inward normal derivative $-\partial_\nu$ at $p_1, p_2$ is strictly negative. By $C^1$ convergence near $p_1, p_2$ (integrating inward from $\partial Q(y)$ along the normal) and uniform convergence on the compact middle portion of $Q \cap \partial B_{r_\delta}(v_0)$ (where $G_Q(\cdot, 0)$ has a positive minimum), shrinking $y_0 > 0$ gives $q_{Q(y)} + \frac{c_0}{4} G_{Q(y)}(\cdot, 0) \le 0$ on $Q(y) \cap \partial B_{r_\delta}(v_0)$, and it vanishes on $\partial Q(y) \cap B_{r_\delta}(v_0)$. By the maximum principle on $Q(y) \cap B_{r_\delta}(v_0)$ (and the identical argument for $\pm q_{Q(y)}^{(i)} - C_3 G_{Q(y)}(\cdot, 0)$), for all $|y| \le y_0$ and all $x \in Q(y) \cap B_{r_\delta}(v_0)$,
$$
q_{Q(y)}(x) \le -\frac{c_0}{4} G_{Q(y)}(x, 0) \qquad \text{and} \qquad |q_{Q(y)}^{(i)}(x)| \le C_3 G_{Q(y)}(x, 0).
\tag{18}
$$
Put $C_4 := \sqrt{5}\, C_3$. Shrink $y_0 > 0$ further so that for all $|y| \le y_0$, $|G(Q(y)) - y| \le \frac{1}{2}|y|$ and $|J(Q(y)) - J(Q) - \lambda \cdot G(Q(y))| \le \frac{c_0}{16 C_4} |y|$ (using $(DJ(0) - \lambda \cdot DG(0)) S = 0$ and Lemma 5.1).

Set $e_0 := (\nu_3 + \nu_0)/|\nu_3 + \nu_0|$. Shrinking $y_0 > 0$ if needed, $e_0$ is a strictly positive linear combination of $\nu_3(Sy)$ and $\nu_0(Sy)$ uniformly in $|y| \le y_0$, so for $\varepsilon \in (0, \varepsilon_0)$ small, the cut polygon
$$
Q_\varepsilon(y) := Q(y) \cap \{z \in \mathbb{R}^2 : (z - v_0(Sy)) \cdot e_0 < -\varepsilon\}
$$
is a convex polygon with at most $5 \le m$ sides, and $Q(y) \setminus Q_\varepsilon(y)$ is a nonempty triangular region (of positive area) contained in $B_{r_\delta}(v_0)$, separated from $Q_\varepsilon(y)$ by the open segment $\Gamma_\varepsilon(y) := Q(y) \cap \{(z - v_0(Sy)) \cdot e_0 = -\varepsilon\}$. For $D = Q(y)$, $D_\varepsilon = Q_\varepsilon(y)$, and $w \in B_{1+\eta/2}(0)$, apply Green's second identity to $U_{D_\varepsilon}$ and $G_D(\cdot, w)$ on $D_\varepsilon$ minus $B_\sigma(w)$ and $\sigma$-balls around the vertices of $D_\varepsilon$. On each vertex arc of length at most $2\pi\sigma$, $|U_{D_\varepsilon}| \le C_P \sigma$, $|\nabla U_{D_\varepsilon}| \le C_P$, $|G_D| \le C_0 \cdot 6$, and $|\nabla_x G_D| \le C_2$, so the vertex-arc integrals are $O(\sigma) \to 0$. On $\partial D_\varepsilon \cap \partial D$, both $U_{D_\varepsilon}$ and $G_D(\cdot, w)$ vanish; on $\Gamma_\varepsilon(y)$, $U_{D_\varepsilon} = 0$ and $-\partial_\nu U_{D_\varepsilon} \ge 0$ (where $\nu = e_0$ is outward from $D_\varepsilon$, and $U_{D_\varepsilon}$ extends smoothly across $\Gamma_\varepsilon(y)$ by odd Schwarz reflection of $U_{D_\varepsilon}(z) + 6((z - v_0(Sy))\cdot e_0 + \varepsilon)^2$, as in Section 5). Letting $\sigma \downarrow 0$ gives $U_{D_\varepsilon}(w) = 12 \int_{D_\varepsilon} G_D(x, w)\,dA(x) - \int_{\Gamma_\varepsilon(y)} G_D(x, w)(-\partial_\nu U_{D_\varepsilon}(x))\,ds(x)$. Subtracting from the analogous identity $U_D(w) = 12 \int_D G_D(x, w)\,dA(x)$ gives
$$
U_D(w) - U_{D_\varepsilon}(w) = 12 \int_{D \setminus D_\varepsilon} G_D(x, w)\,dA(x) + \int_{\Gamma_\varepsilon(y)} G_D(x, w)\bigl(-\partial_\nu U_{D_\varepsilon}(x)\bigr)\,ds(x).
\tag{19}
$$
Since $G_D(x, w)$ and its $w$-derivatives are uniformly bounded for $x \in D \cap B_{r_\delta}(v_0)$ and $w \in B_{1+\eta/4}(0)$, and $0 \le -\partial_\nu U_{D_\varepsilon} \le C_P$, we may differentiate under the integral sign. Setting $\eta_\varepsilon(y) := U_D(0) - U_{D_\varepsilon}(0) > 0$ (strictly positive since $D \setminus D_\varepsilon$ has positive area and $G_D(\cdot, 0) > 0$ in $D$), (18) and (19) yield
$$
|G(Q(y)) - G(Q_\varepsilon(y))| \le C_4 \eta_\varepsilon(y), \qquad
\bigl(J(Q(y)) - J(Q_\varepsilon(y))\bigr) - \lambda \cdot \bigl(G(Q(y)) - G(Q_\varepsilon(y))\bigr) \le -\frac{c_0}{4} \eta_\varepsilon(y).
$$
Also $\eta_\varepsilon(y) = O(\varepsilon^2)$ uniformly in $|y| \le y_0$ (since $D \setminus D_\varepsilon$ has area $O(\varepsilon^2)$, $\Gamma_\varepsilon(y)$ has length $O(\varepsilon)$, and $G_D(\cdot, 0) = O(\varepsilon)$ there). Fix $\varepsilon \in (0, \varepsilon_0)$ small enough that $C_4 \eta_\varepsilon(y) \le y_0/2$ for all $|y| \le y_0$. Then $y \mapsto y - G(Q_\varepsilon(y))$ is continuous on $\overline{B_{y_0}(0)}$ (by the scaling sandwich, since $v_0(Sy)$ is continuous in $y$) and satisfies $|y - G(Q_\varepsilon(y))| \le |y - G(Q(y))| + |G(Q(y)) - G(Q_\varepsilon(y))| \le y_0/2 + y_0/2 = y_0$. By Brouwer's fixed-point theorem, there exists $y_* \in \overline{B_{y_0}(0)}$ with $G(Q_\varepsilon(y_*)) = 0$, so $Q_\varepsilon(y_*) \in \mathcal{P}_m$. Since $\frac{1}{2}|y_*| \le |G(Q(y_*))| = |G(Q(y_*)) - G(Q_\varepsilon(y_*))| \le C_4 \eta_\varepsilon(y_*)$, we have $|y_*| \le 2 C_4 \eta_\varepsilon(y_*)$. Adding the two estimates on $J$ gives
$$
J(Q_\varepsilon(y_*)) - J(Q)
\ge \frac{c_0}{4} \eta_\varepsilon(y_*) - \bigl|J(Q(y_*)) - J(Q) - \lambda \cdot G(Q(y_*))\bigr|
\ge \frac{c_0}{4} \eta_\varepsilon(y_*) - \frac{c_0}{16 C_4} \cdot 2 C_4 \eta_\varepsilon(y_*)
= \frac{c_0}{8} \eta_\varepsilon(y_*) > 0,
$$
contradicting the maximality of $M = J(Q)$ over $\mathcal{P}_m$. Hence $\Psi(\theta_j) > 0$ for all $j$. $\square$

---

## 7. Schur parametrization, $D_4$ reduction, and Hankel–Abel tail bounds

**Lemma 7.1 (Schur parametrization, starlikeness, and $D_4$ reduction).** *For the extremal quadrilateral $Q$, the function $H(\zeta) = 1 + \zeta f''(\zeta)/f'(\zeta)$ satisfies $\operatorname{Re} H > 0$ on $\mathbb{D}$, and $r \mapsto |f(r e^{i\phi})|$ is strictly increasing on $[0, 1)$ for every $\phi \in \mathbb{R}$. After applying a rotation and possibly a reflection to $Q$ (preserving admissibility, membership in $\mathcal{P}_m$, and maximality of $M$), the map $B = (H - 1)/(H + 1) = \zeta \phi_0(\zeta)$ is generated by unique Schur parameters $(\gamma_1, \gamma_2, \gamma_3) \in \mathbb{D}^3$ via*
$$
\phi_2(\zeta) = \frac{\gamma_3 + \zeta}{1 + \bar\gamma_3 \zeta}, \qquad
\phi_1(\zeta) = \frac{\gamma_2 + \zeta \phi_2(\zeta)}{1 + \bar\gamma_2 \zeta \phi_2(\zeta)}, \qquad
\phi_0(\zeta) = \frac{\gamma_1 + \zeta \phi_1(\zeta)}{1 + \bar\gamma_1 \zeta \phi_1(\zeta)},
\tag{20}
$$
*with $w := -\gamma_3 = r e^{i(\pi/4) s}$ for some $(r, s) \in [0, 1) \times [0, 1]$. Moreover, defining the smooth phase $\Phi : \mathbb{R} \to \mathbb{R}$ using the principal argument $\arg : \{\operatorname{Re} z > 0\} \to (-\pi/2, \pi/2)$ by*
$$
\begin{aligned}
\alpha_3(t) &= \arg(1 + \gamma_3 e^{-it}), \qquad
\alpha_2(t) = \arg\bigl(1 + \gamma_2 e^{-i(2t + 2\alpha_3(t))}\bigr), \\
\alpha_1(t) &= \arg\bigl(1 + \gamma_1 e^{-i(3t + 2\alpha_3(t) + 2\alpha_2(t))}\bigr), \qquad
\Phi(t) = 4t + 2\bigl(\alpha_3(t) + \alpha_2(t) + \alpha_1(t)\bigr),
\end{aligned}
\tag{21}
$$
*we have $B(e^{it}) = e^{i\Phi(t)}$, $\Phi(t + 2\pi) = \Phi(t) + 8\pi$, and $\Phi'(t) = 1 + k_1(1 + k_2(1 + k_3)) > 1$, where*
$$
k_3 = \frac{1 - |\gamma_3|^2}{|1 + \bar\gamma_3 e^{it}|^2}, \qquad
k_2 = \frac{1 - |\gamma_2|^2}{|1 + \bar\gamma_2 e^{it}\phi_2(e^{it})|^2}, \qquad
k_1 = \frac{1 - |\gamma_1|^2}{|1 + \bar\gamma_1 e^{it}\phi_1(e^{it})|^2}.
$$
*Relabeling the vertices, the unique solutions $\theta_k$ of $\Phi(\theta_k) = 2\pi k$ ($k = 0, 1, 2, 3$) satisfy $\theta_0 < \theta_1 < \theta_2 < \theta_3 < \theta_0 + 2\pi$, give the four prevertices $e^{i\theta_k}$ in counterclockwise order, and satisfy $\beta_k = 2/\Phi'(\theta_k)$. Furthermore, $H(\zeta) - 1 = \sum_{n=1}^{\infty} s_n \zeta^n$ with $s_n = \sum_{k=0}^3 \beta_k e^{-in\theta_k}$, $|s_n| \le 2$, $s_1 = 2\gamma_1$, and $s_2 = 2(\gamma_1^2 + (1 - |\gamma_1|^2)\gamma_2)$.*

*Proof.* By the Schwarz–Christoffel formula (since $f'(0) = R > 0$), $\tilde f'(\zeta) = \prod_{k=0}^3 (1 - e^{-i\theta_k} \zeta)^{-\beta_k}$ (principal branches). Logarithmic differentiation and $\sum_{k=0}^3 \beta_k = 2$ give
$$
\frac{f''(\zeta)}{f'(\zeta)} = \sum_{k=0}^3 \frac{\beta_k}{e^{i\theta_k} - \zeta}, \qquad
H(\zeta) = \sum_{k=0}^3 \frac{\beta_k}{2} \frac{1 + e^{-i\theta_k}\zeta}{1 - e^{-i\theta_k}\zeta}
= 1 + \sum_{n=1}^{\infty} s_n \zeta^n.
\tag{22}
$$
Thus $\operatorname{Re} H > 0$ on $\mathbb{D}$ and $|s_n| \le \sum \beta_k = 2$. To see starlikeness, put $p(\zeta) := \zeta f'(\zeta)/f(\zeta)$ ($p(0) = 1$), holomorphic and nonvanishing on $\mathbb{D}$. If $\operatorname{Re} p$ were not strictly positive on $\mathbb{D}$, let $r \in (0, 1)$ be minimal with $\min_{|\zeta| = r} \operatorname{Re} p(\zeta) = 0$, attained at $\zeta_0 = r e^{it_0}$. Then $p(\zeta_0) = i y$ with $y \in \mathbb{R} \setminus \{0\}$, $\left.\partial_t\right|_{t_0} \operatorname{Re} p(r e^{it}) = 0$ gives $\operatorname{Im}(\zeta_0 p'(\zeta_0)) = 0$, and $\left.\partial_r\right|_{r} \operatorname{Re} p(r e^{it_0}) \le 0$ gives $\zeta_0 p'(\zeta_0) = -c_1 \le 0$. Then $H(\zeta_0) = p(\zeta_0) + \zeta_0 p'(\zeta_0)/p(\zeta_0) = i(y + c_1/y)$ has real part $0$, contradicting $\operatorname{Re} H(\zeta_0) > 0$. Hence $\partial_r \log|f(r e^{i\phi})| = r^{-1} \operatorname{Re} p(r e^{i\phi}) > 0$ on $(0, 1)$.

Since $H$ is rational with $4$ distinct simple poles $e^{i\theta_k}$ on $S^1$, $H(0) = 1$, $\operatorname{Re} H > 0$ on $\mathbb{D}$, and $\operatorname{Re} H = 0$ on $S^1 \setminus \{e^{i\theta_k}\}$, $B = (H - 1)/(H + 1)$ is a finite Blaschke product of degree $4$ with $B(0) = 0$, and $B(e^{it}) = 1$ precisely at the four prevertices. Thus $\phi_0(\zeta) = B(\zeta)/\zeta$ is a finite Blaschke product of degree $3$. Inductively for $j = 0, 1, 2$, $\gamma_{j+1} := \phi_j(0) \in \mathbb{D}$ (as $\deg \phi_j = 3 - j \ge 1$), and $\phi_{j+1}(\zeta) := \frac{\phi_j(\zeta) - \gamma_{j+1}}{\zeta(1 - \bar\gamma_{j+1}\phi_j(\zeta))}$ is a finite Blaschke product of degree $2 - j$; hence $\phi_3 \equiv \gamma_4 \in S^1$. Replacing $Q$ by $e^{-i\alpha} Q$ replaces $f(\zeta)$ by $e^{-i\alpha} f(e^{i\alpha}\zeta)$ (preserving $f'(0) = R > 0$, admissibility, and $M$), so $B(\zeta)$ becomes $B(e^{i\alpha}\zeta)$; by induction $\phi_j(\zeta)$ becomes $e^{i(j+1)\alpha}\phi_j(e^{i\alpha}\zeta)$ and $\gamma_k$ becomes $e^{ik\alpha}\gamma_k$ ($1 \le k \le 4$). Choose $\alpha$ so $\gamma_4 = 1$, yielding (20). Further rotations by $\alpha = n\pi/2$ ($n \in \{0, 1, 2, 3\}$) fix $\gamma_4 = 1$ and send $\gamma_3 \mapsto e^{3in\pi/2}\gamma_3 = (-i)^n \gamma_3$; reflection $Q \mapsto \overline{Q}$ sends $f(\zeta) \mapsto \overline{f(\bar\zeta)}$ and $\gamma_k \mapsto \bar\gamma_k$, fixing $\gamma_4 = 1$. Together these map $w = -\gamma_3 \in \mathbb{D}$ into $\{r e^{i(\pi/4)s} : 0 \le r < 1,\ 0 \le s \le 1\}$.

For any $\gamma \in \mathbb{D}$ and $u(t) = e^{i\psi(t)}$, $\frac{\gamma + u}{1 + \bar\gamma u} = u \frac{1 + \gamma \bar u}{\overline{1 + \gamma \bar u}} = \exp\bigl(i(\psi(t) + 2\arg(1 + \gamma \bar u))\bigr)$ (since $\operatorname{Re}(1 + \gamma \bar u) \ge 1 - |\gamma| > 0$), and differentiating gives $\frac{d}{dt}\bigl(\psi(t) + 2\arg(1 + \gamma \bar u)\bigr) = \frac{1 - |\gamma|^2}{|1 + \bar\gamma u|^2} \psi'(t)$. Applying this successively to $\phi_2, \phi_1, \phi_0$ and multiplying by $e^{it}$ gives (21) and the formula for $\Phi'(t) > 1$. Since $\Phi(t + 2\pi) = \Phi(t) + 8\pi$, the four roots $\theta_k$ of $\Phi(\theta_k) = 2\pi k$ satisfy $\theta_0 < \theta_1 < \theta_2 < \theta_3 < \theta_0 + 2\pi$ and list all four prevertices. Comparing poles as $\zeta \to e^{i\theta_k}$, $H(\zeta) \sim \frac{\beta_k e^{i\theta_k}}{e^{i\theta_k} - \zeta}$ and $\frac{1 + B(\zeta)}{1 - B(\zeta)} \sim \frac{2}{B'(e^{i\theta_k})(e^{i\theta_k} - \zeta)}$ with $e^{i\theta_k} B'(e^{i\theta_k}) = \Phi'(\theta_k)$, giving $\beta_k = 2/\Phi'(\theta_k)$. Finally, $H - 1 = 2B/(1 - B) = 2B + 2B^2 + O(\zeta^3)$ and $B(\zeta) = \gamma_1 \zeta + (1 - |\gamma_1|^2)\gamma_2 \zeta^2 + O(\zeta^3)$ give $s_1$ and $s_2$. $\square$

**Lemma 7.2 (Hankel–Abel tail bounds and Fejér cluster bound).** *Let $d_{\ell m} \in [0, \pi]$ denote the angular distance between $e^{i\theta_\ell}$ and $e^{i\theta_m}$.*
1. *For any subset $I \subset \{0, 1, 2, 3\}$ contained in a closed arc of $S^1$ of half-length $h < 2\pi/3$, let $K_2(\phi) := 1 + \frac{4}{3}\cos\phi + \frac{2}{3}\cos 2\phi$. Then $K_2$ is even, nonnegative on $\mathbb{R}$, strictly decreasing on $[0, 2\pi/3]$, and if $K_2(h) > 0$,*
$$
\sum_{m \in I} \beta_m \le \frac{2\bigl(1 + \frac{2}{3}|s_1| + \frac{1}{3}|s_2|\bigr)}{K_2(h)}.
$$
2. *For each $\ell \in \{0, 1, 2, 3\}$, choose a subset $I_\ell \subset \{0, 1, 2, 3\}$ containing $\ell$ such that $b_\ell := \sum_{m \in I_\ell} \beta_m < 1$, and set $\Pi_\ell := \prod_{m \notin I_\ell} (2\sin(d_{\ell m}/2))^{-\beta_m}$ and*
$$
A_\ell := \begin{cases}
\Pi_\ell / \Gamma(\beta_\ell) & \text{if } I_\ell = \{\ell\}, \\
\frac{\sin(\pi\beta_\ell)}{\pi}\, \Pi_\ell\, \Gamma(1 - b_\ell) & \text{otherwise.}
\end{cases}
$$
   *Then $1/\Gamma(b)$ and $\Gamma(1 - b)$ are strictly increasing on $(0, 1)$, and for every $j \ge 1$, $j |\tilde a_j| \le \sum_{\ell=0}^3 A_\ell j^{b_\ell - 1}$. Moreover, for every $n_t \ge 1$ and $k \ge 0$, setting $n_1 := n_t + 1$ and $p_{\ell m} := 4 - b_\ell - b_m > 2$,*
$$
\left|\sum_{j=n_1}^{\infty} \tilde a_{j+k} \overline{\tilde a_j}\right|
\le \sum_{\ell=0}^3 \sum_{m=0}^3 A_\ell A_m \, \min\!\left\{
  n_1^{-p_{\ell m}}\!\left(1 + \frac{n_1}{p_{\ell m} - 1}\right),\
  (n_1 + k)^{b_\ell - 2} n_1^{b_m - 2}\!\left(1 + \frac{n_1}{1 - b_m}\right),\
  \frac{(n_1 + k)^{b_\ell - 2} n_1^{b_m - 2}}{\sin(d_{\ell m}/2)}
\right\},
\tag{23}
$$
   *where the third entry is omitted when $\ell = m$. Also $\sum_{j=j_0}^{\infty} |\tilde a_j| \le \sum_{\ell=0}^3 A_\ell j_0^{b_\ell - 2}(1 + \frac{j_0}{1 - b_\ell})$ for every $j_0 \ge 1$.*

*Proof.* (1) We have $K_2(\phi) = \frac{1}{3}|1 + e^{i\phi} + e^{2i\phi}|^2 \ge 0$ and $K_2'(\phi) = -\frac{4}{3}\sin\phi(1 + 2\cos\phi) < 0$ on $(0, 2\pi/3)$. If the arc has center $\theta_c$, then $K_2(h) \sum_{m \in I} \beta_m \le \sum_{m=0}^3 \beta_m K_2(\theta_m - \theta_c) = 2 + \frac{4}{3}\operatorname{Re}(s_1 e^{i\theta_c}) + \frac{2}{3}\operatorname{Re}(s_2 e^{2i\theta_c}) \le 2(1 + \frac{2}{3}|s_1| + \frac{1}{3}|s_2|)$.

(2) Since $\Gamma''(x) = \int_0^\infty (\log t)^2 t^{x-1} e^{-t}\,dt > 0$ on $(0, \infty)$ and $\Gamma(1) = \Gamma(2) = 1$, Rolle's theorem gives $\Gamma'(x_0) = 0$ for some $x_0 \in (1, 2)$, so $\Gamma'(x) < 0$ on $(0, 1]$; thus $1/\Gamma(b)$ and $\Gamma(1 - b)$ are strictly increasing on $(0, 1)$.

The function $\tilde f'(\zeta) = \prod_{m=0}^3 (1 - \zeta e^{-i\theta_m})^{-\beta_m}$ is holomorphic on $\mathbb{C} \setminus \bigcup_{\ell=0}^3 [1, \infty) e^{i\theta_\ell}$. For $j \ge 1$, deform the Cauchy integral $j \tilde a_j = \frac{1}{2\pi i}\int_{|\zeta|=1/2} \tilde f'(\zeta)\zeta^{-j}\,d\zeta$ to $|\zeta| = R_1$ with four keyhole contours around $[1, R_1] e^{i\theta_\ell}$ and small circles of radius $\varepsilon$ around $e^{i\theta_\ell}$. As $R_1 \to \infty$, $|\tilde f'(\zeta)| = O(R_1^{-2})$ (since $\sum \beta_m = 2$), so the outer integral is $O(R_1^{-1-j}) \to 0$; as $\varepsilon \downarrow 0$, each small-circle integral is $O(\varepsilon^{1 - \beta_\ell}) \to 0$ (since $\beta_\ell < 1$). Along the $\ell$-th slit, the contour runs inward on $r e^{i(\theta_\ell - 0)}$ and outward on $r e^{i(\theta_\ell + 0)}$ ($r > 1$), where $(1 - r e^{\pm i 0})^{-\beta_\ell} = (r - 1)^{-\beta_\ell} e^{\pm i\pi\beta_\ell}$, giving $(e^{i\pi\beta_\ell} - e^{-i\pi\beta_\ell})/(2\pi i) = \sin(\pi\beta_\ell)/\pi$. Substituting $r = e^t$ ($t > 0$) gives
$$
j \tilde a_j = \sum_{\ell=0}^3 e^{-i(j-1)\theta_\ell} \int_0^\infty g_\ell(t) e^{-jt}\,dt, \qquad
g_\ell(t) := \frac{\sin(\pi\beta_\ell)}{\pi}\, e^t (e^t - 1)^{-\beta_\ell} \prod_{m \ne \ell} \bigl(1 - e^t e^{i(\theta_\ell - \theta_m)}\bigr)^{-\beta_m}.
$$
For $t > 0$ and any $d \in [0, \pi]$, $|1 - e^t e^{id}|^2 = (e^t - 1)^2 + 4 e^t \sin^2(d/2)$. For $m \in I_\ell$ we use $|1 - e^t e^{id}| \ge e^t - 1 = 2 e^{t/2}\sinh(t/2) \ge t e^{t/2}$; for $m \notin I_\ell$ we use $|1 - e^t e^{id}| \ge 2 e^{t/2} \sin(d_{\ell m}/2)$. Since $\sum_{m=0}^3 \beta_m = 2$, the factors $e^{-\beta_m t/2}$ multiply to $e^{-t}$ and cancel $e^t$, yielding $|g_\ell(t)| \le \frac{\sin(\pi\beta_\ell)}{\pi} \Pi_\ell t^{-b_\ell}$. Integrating against $e^{-jt}$ gives $\int_0^\infty |g_\ell(t)| e^{-jt}\,dt \le \frac{\sin(\pi\beta_\ell)}{\pi} \Pi_\ell \Gamma(1 - b_\ell) j^{b_\ell - 1} = A_\ell j^{b_\ell - 1}$ (using Euler's reflection formula $\frac{\sin(\pi\beta_\ell)}{\pi}\Gamma(1 - \beta_\ell) = 1/\Gamma(\beta_\ell)$ when $I_\ell = \{\ell\}$). Summing over $\ell$ gives $j|\tilde a_j| \le \sum_\ell A_\ell j^{b_\ell - 1}$.

For any $p > 1$ and $n_1 \ge 1$, $\sum_{j=n_1}^\infty j^{-p} \le n_1^{-p} + \int_{n_1}^\infty x^{-p}\,dx = n_1^{-p}(1 + \frac{n_1}{p - 1})$. This gives the $\ell^1$ tail bound (with $p = 2 - b_\ell > 1$) and, for each $(\ell, m)$ pair in $\sum_{j=n_1}^\infty \tilde a_{j+k} \overline{\tilde a_j}$, the first two bounds in (23) (using $(j+k)^{b_\ell - 2} \le j^{b_\ell - 2}$ and $(j+k)^{b_\ell - 2} \le (n_1 + k)^{b_\ell - 2}$, respectively), as well as absolute convergence justifying Fubini's theorem. For $\ell \ne m$, Fubini gives the $(\ell, m)$ contribution as
$$
e^{-i(k-1)\theta_\ell - i\theta_m} \int_0^\infty \int_0^\infty g_\ell(t) \overline{g_m(s)}
\left(\sum_{j=n_1}^{\infty} u_j(t, s)\, e^{-ij(\theta_\ell - \theta_m)}\right) dt\,ds,
\qquad u_j(t, s) := \frac{e^{-(j+k)t - js}}{(j+k) j}.
$$
For fixed $t, s > 0$, $u_j(t, s)$ is positive and strictly decreasing to $0$, and every partial sum $S_N := \sum_{j=n_1}^N e^{-ij(\theta_\ell - \theta_m)}$ satisfies $|S_N| \le 2/|1 - e^{-i(\theta_\ell - \theta_m)}| = 1/\sin(d_{\ell m}/2)$. Summation by parts yields $|\sum_{j=n_1}^\infty u_j e^{-ij(\theta_\ell - \theta_m)}| \le \sum_{j=n_1}^\infty (u_j - u_{j+1})/\sin(d_{\ell m}/2) = u_{n_1}(t, s)/\sin(d_{\ell m}/2)$. Integrating $|g_\ell(t)| e^{-(n_1+k)t}/(n_1+k)$ and $|g_m(s)| e^{-n_1 s}/n_1$ yields the third bound in (23). (Note that in (23), replacing $b_\ell$ by any upper bound $\bar b_\ell \in [b_\ell, 1)$ and $A_\ell$ by an upper bound preserves all inequalities since $n_1, n_1 + k \ge 1$.) $\square$

---

## 8. Direct bounds on $F$, Schwarz–Christoffel evaluation, and affine-disk contraction

Let $M_{\mathrm{hi}} := 1 + 2^{-20}$. Throughout this section, $g(z) = P_Q(z)/z^3$ and $B(\zeta) = (H(\zeta) - 1)/(H(\zeta) + 1)$ are as in Sections 1 and 3. For each integer $m \ge 1$, let $C_m \ge \sup_{j \ge m} j|\tilde a_j|$ (by Lemma 7.2(2), $C_m := \sum_{\ell=0}^3 A_\ell m^{b_\ell - 1}$ is valid since $b_\ell < 1$), and let $L_1 \ge \sum_{j=1}^\infty |\tilde a_j|$ (bounded via the $\ell^1$ tail of Lemma 7.2(2); distinct from the multiplier $L_1$ of Section 5, which does not appear in this section).

**Lemma 8.1 (Direct $g$, $F$, and $z_0 F'$ bounds, ring test, and Schwarz–Pick filter).** *Write $\tilde f(\zeta)^3 = \sum_{k=3}^\infty u_k \zeta^k$ ($u_3 = 1$), and define*
$$
\begin{aligned}
Q_P(\zeta) &:= \sum_{k=3}^{\infty} q_k \zeta^k, &
Q_{\mathrm{rem}}(\zeta) &:= Q_P(\zeta) - q_3 \tilde f(\zeta)^3 = \sum_{k=4}^{\infty} (q_k - q_3 u_k)\zeta^k, \\
S(\zeta) &:= \sum_{k=3}^{\infty} k q_k \zeta^{k-1}, &
S_{\mathrm{rem}}(\zeta) &:= S(\zeta) - 3 q_3 \tilde f(\zeta)^2 \tilde f'(\zeta) = \sum_{k=4}^{\infty} k(q_k - q_3 u_k)\zeta^{k-1}.
\end{aligned}
$$
1. *For every $\zeta \in \mathbb{D} \setminus \{0\}$, $g(f(\zeta)) = \frac{6 R^2}{f(\zeta)^3} Q_P(\zeta) = c_3 + \frac{6 R^2}{f(\zeta)^3} Q_{\mathrm{rem}}(\zeta)$,*
$$
F_Q(f(\zeta)) = \frac{2 R^2}{f(\zeta)^2 f'(\zeta)} S(\zeta) = c_3 + \frac{2 R^2}{f(\zeta)^2 f'(\zeta)} S_{\mathrm{rem}}(\zeta),
\tag{24}
$$
   *and at $a = f^{-1}(z_0)$,*
$$
z_0 F_Q'(z_0) = \frac{2 R^2}{z_0 f'(a)^2}\left[S_{\mathrm{rem}}'(a) - S_{\mathrm{rem}}(a)\left(\frac{2 f'(a)}{z_0} + \frac{f''(a)}{f'(a)}\right)\right],
\tag{25}
$$
   *where $f''(a)/f'(a) = \sum_{k=0}^3 \beta_k / (e^{i\theta_k} - a)$ satisfies $|f''(a)/f'(a)| \le 2/(1 - |a|)$. Moreover, $\bar c z_0 F_Q'(z_0) = \kappa M$ is real and strictly positive, so $\operatorname{Im}(\bar c z_0 F_Q'(z_0)) = 0$ and $\operatorname{Re}(\bar c z_0 F_Q'(z_0))/M_{\mathrm{hi}} \le \kappa \le \operatorname{Re}(\bar c z_0 F_Q'(z_0)) = |z_0 F_Q'(z_0)|$.*
2. *We have $k|q_k| \le C_{k+1} L_1$ for all $k \ge 3$, and $k|u_k| \le 9 C_{\lceil k/3 \rceil} L_1^2$ for all $k \ge 4$. Consequently, if $|d_k| \le C_{\mathrm{tail}}$ for all $k \ge K + 1$ and $|z| \le \rho < 1$, then*
$$
\left|\sum_{k=K+1}^{\infty} d_k z^{k-1}\right| \le \frac{C_{\mathrm{tail}} \rho^K}{1 - \rho}, \qquad
\left|\sum_{k=K+1}^{\infty} (k - 1) d_k z^{k-2}\right| \le C_{\mathrm{tail}}\left(\frac{K \rho^{K-1}}{1 - \rho} + \frac{\rho^K}{(1 - \rho)^2}\right),
$$
   *and $\bigl|\sum_{k=K+1}^{\infty} (d_k / k) z^k\bigr| \le \frac{C_{\mathrm{tail}} \rho^{K+1}}{(K + 1)(1 - \rho)}$. Moreover, for every $|z| \le \rho \le 1$, $\bigl|\sum_{k=K+1}^{\infty} q_k z^k\bigr| \le \rho^{K+1} L_1 \sum_{m=K+2}^{\infty} |\tilde a_m|$.*
3. *For any $r_{\mathrm{cut}} \in [r_{0,\min}, 1]$, if $|F_Q(f(\zeta))| \le 1$ for every $\zeta \in \mathbb{D}$ with $|\zeta| \ge \rho_{\min}$ and $|f(\zeta)| = r_{\mathrm{cut}}$, then $|F_Q| \le 1$ on $\overline{B_{r_{\mathrm{cut}}}(0)}$; hence $r_0 > r_{\mathrm{cut}}$ (impossible when $r_{\mathrm{cut}} = 1$).*
4. *For $\rho = |a| < 1$ and any upper bound $r_{g,\mathrm{hi}} \ge |g(z_0)|$, we have $3|f'(a)|(1 - \rho^2) < r_0 (1 + r_{g,\mathrm{hi}})$. In particular, if $|c_3| \le r_{c,\mathrm{hi}} \le 1$ and $\rho \le \rho_{\mathrm{hi}} < 1$, this holds with $r_{g,\mathrm{hi}} = g_{\max} := (r_{c,\mathrm{hi}} + \rho_{\mathrm{hi}})/(1 + r_{c,\mathrm{hi}}\rho_{\mathrm{hi}})$.*

*Proof.* (1) Dividing (8) by $f(\zeta)^3$ gives $g(f(\zeta)) = \frac{6 R^2}{f(\zeta)^3} Q_P(\zeta)$; since $f = R\tilde f$, $c_3 = 6 q_3 / R$ (Lemma 3.1(1)), and $u_3 = 1$, subtracting $\frac{6 R^2}{f^3} q_3 \tilde f^3 = c_3$ gives the $Q_{\mathrm{rem}}$ identity. Differentiating (8) gives $P_Q'(f(\zeta)) f'(\zeta) = 6 R^2 S(\zeta)$, and dividing by $3 f(\zeta)^2 f'(\zeta)$ gives the first equality in (24). Since $f = R\tilde f$ and $c_3 = 6 q_3 / R$ (Lemma 3.1(1)), $\frac{2 R^2}{f^2 f'} \cdot 3 q_3 \tilde f^2 \tilde f' = c_3$, and $3\tilde f^2 \tilde f' = (\tilde f^3)' = \sum_{k=3}^\infty k u_k \zeta^{k-1}$ with $u_3 = 1$, giving the second equality. Differentiating (24) at $\zeta = a$ and multiplying by $z_0 / f'(a)$ yields (25). The formula for $f''/f'$ is (22), and $|e^{i\theta_k} - a| \ge 1 - |a|$ with $\sum \beta_k = 2$ gives $|f''(a)/f'(a)| \le 2/(1 - |a|)$. Since $F_Q(z_0) = M c$, $\kappa > 0$, and $1 < M \le M_{\mathrm{hi}}$, the relations for $\bar c z_0 F_Q'(z_0) = \kappa M$ follow immediately.

(2) For $k \ge 3$, $k|q_k| \le \sum_{j=1}^\infty (j + k)|\tilde a_{j+k}|\,|\tilde a_j| \le C_{k+1} L_1$. For $k \ge 4$, in each term of $u_k = \sum_{j_1 + j_2 + j_3 = k} \tilde a_{j_1} \tilde a_{j_2} \tilde a_{j_3}$ ($j_i \ge 1$), at least one index $j_i$ satisfies $j_i \ge \lceil k/3 \rceil$ and hence $k \le 3 j_i$. By symmetry over the three indices,
$$
k|u_k| \le 3 \sum_{\substack{j_2, j_3 \ge 1 \\ k - j_2 - j_3 \ge \lceil k/3 \rceil}} 3(k - j_2 - j_3)|\tilde a_{k - j_2 - j_3}|\,|\tilde a_{j_2}|\,|\tilde a_{j_3}| \le 9 C_{\lceil k/3 \rceil} L_1^2.
$$
The first two tail sums follow from $\sum_{m=K}^\infty \rho^m = \rho^K/(1 - \rho)$ and differentiating with respect to $\rho$, and the third uses $1/k \le 1/(K + 1)$ for $k \ge K + 1$. For $|z| \le \rho \le 1$, Tonelli's theorem gives $\sum_{k=K+1}^\infty |q_k| \rho^k \le \rho^{K+1} \sum_{j=1}^\infty |\tilde a_j| \sum_{k=K+1}^\infty |\tilde a_{j+k}| \le \rho^{K+1} L_1 \sum_{m=K+2}^\infty |\tilde a_m|$ (since $j + k \ge K + 2$).

(3) Since $\overline{\mathbb{D}} \subset Q$ (Lemma 2.1), every $z$ with $|z| = r_{\mathrm{cut}}$ equals $f(\zeta)$ for a unique $\zeta \in \mathbb{D}$, and Lemma 3.1(4) gives $|\zeta| > \rho_{\min}$. The maximum modulus principle yields $|F_Q| \le 1$ on $\overline{B_{r_{\mathrm{cut}}}(0)}$; since $|F_Q(z_0)| = M > 1$ and $r_0 < 1$, we obtain $r_0 > r_{\mathrm{cut}}$.

(4) Put $G_0 := g \circ f : \mathbb{D} \to \mathbb{D}$. By Lemma 2.1, $|G_0| < 1$ and $|G_0(0)| = |c_3|$. Schwarz–Pick applied to $(0, a)$ gives $|G_0(a)| \le (|c_3| + \rho)/(1 + |c_3|\rho) \le g_{\max}$ (since $(x, y) \mapsto (x + y)/(1 + xy)$ is nondecreasing in each variable on $[0, 1]^2$), and $|g'(z_0)|\,|f'(a)| = |G_0'(a)| \le (1 - |G_0(a)|^2)/(1 - \rho^2)$. By (3),
$$
0 > 1 - |F_Q(z_0)| \ge \bigl(1 - |G_0(a)|\bigr)\left(1 - \frac{r_0(1 + |G_0(a)|)}{3|f'(a)|(1 - \rho^2)}\right).
$$
Since $1 - |G_0(a)| > 0$ and $|G_0(a)| = |g(z_0)| \le r_{g,\mathrm{hi}}$, this forces $3|f'(a)|(1 - \rho^2) < r_0(1 + r_{g,\mathrm{hi}})$, and in particular for $r_{g,\mathrm{hi}} = g_{\max}$. $\square$

**Lemma 8.2 (Polar logarithm, cluster merging, and vanishing-kite bounds).**
1. *For $s \in [0, 1]$ and $d \in \mathbb{R}$ with $w := 1 - s e^{id} \ne 0$, we have $w \in \mathbb{C} \setminus (-\infty, 0]$, $|w|^2 = (1 - s)^2 + 4s\sin^2(d/2) \le 4$, $\operatorname{Re} w = (1 - s) + 2s\sin^2(d/2) \ge 0$, $\operatorname{Im} w = -s\sin d$, and the principal argument $\vartheta(s, d) := \operatorname{Im}\log w \in [-\pi/2, \pi/2]$ is smooth with*
$$
\partial_s \vartheta = -\frac{\sin d}{|w|^2}, \qquad
\partial_d \vartheta = -\frac{s(\cos d - s)}{|w|^2}, \qquad
\cos d - s = (1 - s) - 2\sin^2(d/2).
$$
2. *If $\beta_p, \beta_r > 0$ with $\beta_p + \beta_r \in [b_{\mathrm{lo}}, b_{\mathrm{hi}}]$ and $z_p, z_r$ lie in a convex set $\mathcal{R} \subset \mathbb{C}$, then $\beta_p z_p + \beta_r z_r = (\beta_p + \beta_r) z_*$ for some $z_* \in \mathcal{R}$. For any permutation $(p, r, s, t)$ of $(0, 1, 2, 3)$ and any $\ell_0, \dots, \ell_3 \in \mathbb{C}$, $\beta_p \ell_p + \beta_r \ell_r = (2 - \beta_s - \beta_t)\frac{\ell_p + \ell_r}{2} + \frac{\beta_p - \beta_r}{2}(\ell_p - \ell_r)$.*
3. *Suppose $\beta_q \in (0, \bar\beta]$ with $\bar\beta \le 1/3$, and let $\zeta \in \mathbb{D}$ satisfy $|f(\zeta)| \le 1$. Let $C_{\mathrm{rest}} \ge R \sup_{\xi \in [\zeta, e^{i\theta_q}]} \prod_{k \ne q} |\xi - e^{i\theta_k}|^{-\beta_k}$ and $K_1 := \max(1, 8 C_{\mathrm{rest}}/\pi^2)$. Then for $w_q := 1 - \zeta e^{-i\theta_q}$,*
$$
-\bar\beta \log 2 \le -\beta_q \log|w_q| \le \frac{\bar\beta}{1 - \bar\beta}\log\frac{K_1}{(1 - \bar\beta)\bar\beta^2}, \qquad
\bigl|-\beta_q \arg w_q\bigr| \le \frac{\pi}{2}\bar\beta.
\tag{26}
$$
4. *For $0 \le s_0 < s_1 \le 1$, $h = s_1 - s_0$, $\phi \in \mathbb{R}$, and $\beta_q \in (0, \bar\beta]$ ($\bar\beta < 1$), write $\tilde f'_{\mathrm{rest}}(\zeta) := \prod_{k \ne q} (1 - \zeta e^{-i\theta_k})^{-\beta_k}$. If $|\tilde f'_{\mathrm{rest}}(s e^{i\phi})| \le M_{\mathrm{rest}}$ for all $s \in [s_0, s_1)$, then*
$$
\left|\int_{s_0}^{s_1} \bigl(\tilde f'(s e^{i\phi}) - \tilde f'_{\mathrm{rest}}(s e^{i\phi})\bigr)\,ds\right|
\le M_{\mathrm{rest}}\left[\left(\frac{(1 - s_0)^{1 - \bar\beta}}{1 - \bar\beta} - (1 - s_0)\right) + h\left(1 - 2^{-\bar\beta} + \frac{\pi}{2}\bar\beta\right)\right],
\tag{27}
$$
   *and the first bracketed term is nondecreasing in $1 - s_0 \in [0, 1]$.*

*Proof.* (1) The algebraic identities follow from $1 - \cos d = 2\sin^2(d/2)$. Since $\operatorname{Re} w \ge 0$ and $w \ne 0$, $w \notin (-\infty, 0]$, so $\log w$ is holomorphic in $w$ near the point. Taking imaginary parts of $\partial_s \log w = -e^{id}\bar w / |w|^2 = (-e^{id} + s)/|w|^2$ and $\partial_d \log w = -i s e^{id}\bar w / |w|^2 = i s(s - e^{id})/|w|^2$ gives the two partial derivatives.

(2) Set $z_* = (\beta_p z_p + \beta_r z_r)/(\beta_p + \beta_r) \in \mathcal{R}$; the second identity follows from $\beta_p + \beta_r = 2 - \beta_s - \beta_t$.

(3) For $x \in (0, \pi/2)$, $\frac{d}{dx}[(1 + x^2/2)\cos x] = (x\cos x - \sin x) - \frac{x^2}{2}\sin x < 0$ (since $\tan x > x$), so $(1 + x^2/2)\cos x < 1$, i.e., $\sec x > 1 + x^2/2$. Put $d := |w_q| = |e^{i\theta_q} - \zeta| \in (0, 2]$. Integrating $f'$ along the segment $[\zeta, e^{i\theta_q})$ (using continuity of $f$ at $e^{i\theta_q}$ with $f(e^{i\theta_q}) = v_q$, and Lemma 5.2(1)) yields
$$
\frac{\pi^2 \beta_q^2}{8} < \sec\!\left(\frac{\pi\beta_q}{2}\right) - 1 < |v_q| - |f(\zeta)| \le |v_q - f(\zeta)|
\le C_{\mathrm{rest}} \int_0^d t^{-\beta_q}\,dt = \frac{C_{\mathrm{rest}}\, d^{1 - \beta_q}}{1 - \beta_q}.
$$
Hence $d^{1 - \beta_q} \ge (1 - \beta_q)\beta_q^2 / K_1$, so $-\beta_q \log d \le \chi(\beta_q) := \frac{1}{1 - \beta_q}\bigl(\beta_q \log K_1 + \beta_q \log\frac{1}{1 - \beta_q} + 2\beta_q \log\frac{1}{\beta_q}\bigr)$. Since $K_1 \ge 1$ and $\frac{d}{db}(b\log(1/b)) = -1 - \log b > 0$ for $0 < b \le 1/3 < 1/e$ (Step 0), each factor and summand is nonnegative and nondecreasing on $(0, 1/3]$, so $\chi(\beta_q) \le \chi(\bar\beta)$. Also $d \le 2$ gives $-\beta_q \log d \ge -\bar\beta \log 2$, and $|\arg w_q| \le \pi/2$ gives the angle bound.

(4) For $s \in [s_0, s_1)$, write $1 - s e^{i(\phi - \theta_q)} = \rho_w e^{i\alpha_w}$ with $\rho_w \in [1 - s, 2]$ and $|\alpha_w| \le \pi/2$. Then
$$
\bigl|\rho_w^{-\beta_q} e^{-i\beta_q \alpha_w} - 1\bigr|
\le \bigl|\rho_w^{-\beta_q} - 1\bigr| + \bigl|e^{-i\beta_q \alpha_w} - 1\bigr|
\le \bigl((1 - s)^{-\bar\beta} - 1\bigr) + (1 - 2^{-\bar\beta}) + \frac{\pi}{2}\bar\beta,
$$
using $\rho_w^{-\beta_q} - 1 \le (1 - s)^{-\beta_q} - 1 \le (1 - s)^{-\bar\beta} - 1$ when $\rho_w \le 1$, and $1 - \rho_w^{-\beta_q} \le 1 - 2^{-\bar\beta}$ when $\rho_w > 1$. Since $(1 - s)^{-\bar\beta} - 1 \ge 0$ on $[s_0, 1)$, integrating over $[s_0, s_1]$ and extending the first integral to $[s_0, 1]$ yields (27). For $x \in (0, 1]$, $\frac{d}{dx}\bigl(\frac{x^{1 - \bar\beta}}{1 - \bar\beta} - x\bigr) = x^{-\bar\beta} - 1 \ge 0$. $\square$

**Lemma 8.3 (Affine-disk Schur arithmetic, Taylor enclosures, and $(\gamma_1, \gamma_2)$ contraction).** *On a box $\gamma_m = \gamma_{m,c} + r_m \varepsilon_m$ ($|\varepsilon_m| \le 1$, $m = 1, 2, 3$) with $|\gamma_3| \in [r_{w,\mathrm{lo}}, 1)$, put $\eta := (\varepsilon_1, \bar\varepsilon_1, \varepsilon_2, \bar\varepsilon_2, \varepsilon_3, \bar\varepsilon_3) \in \overline{\mathbb{D}}^6$, and represent a quantity $x$ as an affine disk $x = c + \sum_{i=0}^5 a_i \eta_i + e$ with $|e| \le r$.*
1. *If $y = d + \sum_{i=0}^5 b_i \eta_i + e'$ ($|e'| \le r'$), then $xy = cd + \sum_{i=0}^5 (c b_i + d a_i)\eta_i + e''$ with $|e''| \le |c| r' + |d| r + (r + \sum_i |a_i|)(r' + \sum_i |b_i|)$. Conjugation swaps $\eta_{2m} \leftrightarrow \eta_{2m+1}$. For any $\gamma = \gamma_c + r\varepsilon$ ($|\varepsilon| \le 1$), $1 - |\gamma|^2 = (1 - |\gamma_c|^2 - \frac{1}{2}r^2) - \bar\gamma_c r\varepsilon - \gamma_c r\bar\varepsilon + e_0$ with $|e_0| \le \frac{1}{2}r^2$.*
2. *In (20), $\phi_2(\zeta) = \gamma_3 + (1 - |\gamma_3|^2)\sum_{k=1}^\infty (-\bar\gamma_3)^{k-1}\zeta^k$ satisfies $|(-\bar\gamma_3)^{k-1}| \le 1$ and $|[\zeta^k]\phi_2| \le 1 - r_{w,\mathrm{lo}}^2$ ($k \ge 1$). For formal series $u, v$ with $u(0) = v(0) = 0$, $u/(1 - v) \equiv u \prod_{0 \le j,\ 2^j < n} (1 + v^{2^j}) \pmod{\zeta^n}$. For every $p \ge 1$ and $k \ge 0$, $|[\zeta^k] B^p| \le 1$, and $|[\zeta^k](2B/(1 - B))| \le 2$ for $k \ge 1$.*
3. *Write $\log \tilde f'(\zeta) = \sum_{m=1}^\infty (s_m/m)\zeta^m = L_c(\zeta) + \sum_{i=0}^5 L_{a,i}(\zeta)\eta_i + L_e(\zeta)$ with $s_{c,m} = m[\zeta^m]L_c$, $|[\zeta^m]L_e| \le \ell_{r,m}$, and $\sigma_m \ge \ell_{r,m} + \sum_{i=0}^5 |[\zeta^m]L_{a,i}|$. Define $b_{c,0} = 1$, $b_{c,k} = \frac{1}{k}\sum_{m=1}^k s_{c,m} b_{c,k-m}$, and $e_0 = 1$, $\rho_k := \frac{1}{k}\sum_{m=1}^{k-1} m \sigma_m e_{k-m}$, $e_k := \sigma_k + \rho_k$ ($k \ge 1$). Then $b_{c,k} = [\zeta^k] e^{L_c}$, and writing $\Delta L := \log\tilde f' - L_c$, we have $|[\zeta^k](e^{\Delta L} - 1 - \Delta L)| \le \rho_k$ for all $k \ge 1$, so $[\zeta^k]\tilde f' = b_{c,k} + \sum_{i=0}^5 \bigl(\sum_{m=1}^k b_{c,k-m}[\zeta^m]L_{a,i}\bigr)\eta_i + e_k'$ with $|e_k'| \le \sum_{m=1}^k |b_{c,k-m}|(\ell_{r,m} + \rho_m)$.*
4. *For $J, R_0 \in \mathbb{R}^{4 \times 4}$, if $E := I - R_0 J$ satisfies $\|E\|_\infty := \max_i \sum_j |E_{ij}| \le \alpha < 1$, then $J$ is invertible and $|(J^{-1} - R_0)_{ij}| \le \frac{\alpha}{1 - \alpha}\max_k |(R_0)_{kj}|$. For any $M_2 \in \mathbb{R}^{2 \times 2}$ with $f_2 := \|M_2\|_F^2$, its Euclidean operator norm satisfies $\|M_2\|_2 = \frac{1}{2}\bigl(\sqrt{f_2 + 2|\det M_2|} + \sqrt{f_2 - 2|\det M_2|}\bigr)$.*
5. *For any polynomial $p(z) = \sum_{d=0}^D c_d z^d$, any $N \ge 1$, and any $z, z_* \in \overline{B_\rho(0)}$, setting $m_N := \sum_{d=N}^D \binom{d}{N}|c_d|\rho^{d-N}$, we have $\bigl|p(z) - \sum_{m=0}^{N-1} \frac{p^{(m)}(z_*)}{m!}(z - z_*)^m\bigr| \le m_N |z - z_*|^N$, and for $N \ge 2$, $\bigl|p'(z) - \sum_{m=1}^{N-1} m \frac{p^{(m)}(z_*)}{m!}(z - z_*)^{m-1}\bigr| \le N m_N |z - z_*|^{N-1}$.*

*Proof.* (1) Putting $\delta_x = \sum_i a_i \eta_i + e$ and $\delta_y = \sum_i b_i \eta_i + e'$, we have $e'' = c e' + d e + \delta_x \delta_y$, and the triangle inequality with $|\eta_i| \le 1$ gives the bound. Also $1 - |\gamma_c + r\varepsilon|^2 = 1 - |\gamma_c|^2 - \bar\gamma_c r\varepsilon - \gamma_c r\bar\varepsilon - r^2|\varepsilon|^2$, and $e_0 = r^2(\frac{1}{2} - |\varepsilon|^2)$ satisfies $|e_0| \le \frac{1}{2}r^2$ since $|\varepsilon|^2 \in [0, 1]$.

(2) Expanding $(\gamma_3 + \zeta)/(1 + \bar\gamma_3\zeta) = \gamma_3 + (1 - |\gamma_3|^2)\zeta/(1 + \bar\gamma_3\zeta)$ gives the series and bounds since $r_{w,\mathrm{lo}} \le |\gamma_3| < 1$. The identity $(1 - v)\prod_{j=0}^{r-1}(1 + v^{2^j}) = 1 - v^{2^r}$ with $2^r \ge n$ gives the geometric-doubling congruence. Since $|B| \le 1$ on $\mathbb{D}$, Cauchy's estimate yields $|[\zeta^k]B^p| \le 1$; Lemma 7.1 gives $|s_k| \le 2$.

(3) Differentiating $e^{L_c}$ gives $\zeta(e^{L_c})' = (\zeta L_c') e^{L_c}$, yielding the recurrence for $b_{c,k}$. Likewise, for $\tilde L(\zeta) = \sum_{m \ge 1} \sigma_m \zeta^m$ and $E = e^{\tilde L} = \sum_{k \ge 0} e_k \zeta^k$, we have $e_k = \frac{1}{k}\sum_{m=1}^k m\sigma_m e_{k-m} = \sigma_k + \rho_k$ (separating the $m = k$ term since $e_0 = 1$), so $\rho_k = [\zeta^k](e^{\tilde L} - 1 - \tilde L)$. Because $e^z - 1 - z = \sum_{p=2}^\infty z^p/p!$ has nonnegative coefficients and $|[\zeta^m]\Delta L| \le \sigma_m$, the coefficientwise bound $|[\zeta^k](e^{\Delta L} - 1 - \Delta L)| \le \rho_k$ holds. Expanding $\tilde f' = e^{L_c}\bigl(1 + \sum_i L_{a,i}\eta_i + L_e + (e^{\Delta L} - 1 - \Delta L)\bigr)$ gives the stated bound on $|e_k'|$.

(4) Since $\|E\|_\infty \le \alpha < 1$, $R_0 J = I - E$ is invertible with $(I - E)^{-1} = \sum_{p=0}^\infty E^p$, so $J$ is invertible and $J^{-1} - R_0 = \sum_{p=1}^\infty E^p R_0$. Applying this to the $j$-th standard basis vector $e_j$ gives $\|(J^{-1} - R_0) e_j\|_\infty \le \sum_{p=1}^\infty \alpha^p \|R_0 e_j\|_\infty = \frac{\alpha}{1 - \alpha}\max_k |(R_0)_{kj}|$. For $M_2$ with singular values $\sigma_1 \ge \sigma_2 \ge 0$, $\sigma_1^2 + \sigma_2^2 = f_2$ and $\sigma_1 \sigma_2 = |\det M_2|$, so $(\sigma_1 \pm \sigma_2)^2 = f_2 \pm 2|\det M_2|$; averaging $\sigma_1 + \sigma_2$ and $\sigma_1 - \sigma_2$ gives $\sigma_1 = \|M_2\|_2$.

(5) Since $\overline{B_\rho(0)}$ is convex, the segment $[z_*, z]$ lies in $\overline{B_\rho(0)}$, where $|p^{(N)}(\xi)|/N! \le m_N$. Taylor's theorem with integral remainder gives the first bound, and applying it to $p'$ of order $N - 1$ (noting $|(p')^{(N-1)}(\xi)|/(N - 1)! = N |p^{(N)}(\xi)|/N! \le N m_N$) gives the second. $\square$

---

## 9. Exclusion of the remaining multiplier $L_2$

Throughout this section, $l_0, L_1, L_{1,0}, L_2, g(t), A(w), B(w), T_0(w), T(w), P_8(w), \Psi(t)$ are as in Lemma 5.2. Put $u := \kappa M \in (0, 2 M_{\mathrm{hi}})$ (distinct from the torsion function of Section 1), and write
$$
l_0 = l_{0,0} + l_{0,1} u, \qquad L_{1,0} = L_{1,0}^{(0)} + L_{1,0}^{(1)} u,
$$
with $l_{0,0} = -M/8$, $l_{0,1} = -1/8$, $L_{1,0}^{(0)} = (2\bar c / z_0^2 - 2 M / \bar z_0)/(3R)$, and $L_{1,0}^{(1)} = -1/(3 R \bar z_0)$. For $x, y \in \mathbb{C} \cong \mathbb{R}^2$, write $x \cdot y := \operatorname{Re}(\bar x y) = x_1 y_1 + x_2 y_2$ and $x \times y := \operatorname{Im}(\bar x y) = x_1 y_2 - x_2 y_1$.

**Lemma 9.1 (Herglotz–Schwarz–Pick bound at $a$ and root-moment bounds at $0$).** *Put $\rho := |a| \in (0, 1)$ and $\omega := 1 - \rho^2$.*
1. *Setting $\Phi_a := \frac{5\rho^2 - 3}{5 - 3\rho^2}$, we have $|\Phi_a| / \rho \le 1$. With $B_a := \frac{1 - (|\Phi_a|/\rho)^2}{\omega} \ge 0$,*
$$
C_\psi := \frac{(15\rho^4 - 18\rho^2 + 15)\mu a - 16 \bar\mu a^3}{32 \omega^2}, \qquad
R_\psi := \frac{B_a |\mu| \rho^3 (5 - 3\rho^2)^2}{32 \omega^2},
\tag{28}
$$
   *we have $|T(a) + C_\psi| \le R_\psi$. Writing $p_0 := C_\psi + T_0(a)$, every $d \in S^1$ yields $L_2 \cdot g_d \le R_\psi - d \cdot p_0$ with $g_d := \overline{A(a)}\, d + B(a)\,\bar d$; if $|A(a)| > |B(a)|$, then $|L_2| \le (R_\psi + |p_0|)/(|A(a)| - |B(a)|)$.*
2. *Setting $\sigma_1 := 2/a + 2\bar a$ and $\sigma_2 := 2/a^2 + 2\bar a^2$, we have*
$$
|\sigma_1 L_2 - L_1| \le 8|L_2|, \qquad
|\sigma_2 L_2^2 - 4 l_0 L_2 + L_1^2| \le 8|L_2|^2, \qquad
|\sigma_2 L_2 - 4 l_0| \le 8|L_2| + (8 + |\sigma_1|)|L_1|.
\tag{29}
$$

*Proof.* By Lemma 5.2(3), $P_8(w) = C \prod_{j=1}^8 (w - e^{i\alpha_j})$ with $C = -\frac{1}{2}\bar a^2 \bar L_2 \ne 0$ and $\alpha_j \in \mathbb{R}$. Define
$$
H_8(w) := 4 - \frac{w P_8'(w)}{P_8(w)}
= \frac{1}{2} \sum_{j=1}^8 \frac{e^{i\alpha_j} + w}{e^{i\alpha_j} - w}
= 4 + \sum_{k=1}^{\infty} m_k w^k \qquad (w \in \mathbb{D}),
$$
where $m_k := \sum_{j=1}^8 e^{-ik\alpha_j}$ satisfies $|m_k| \le 8$. Then $H_8$ is holomorphic on $\mathbb{D}$ with $\operatorname{Re} H_8 > 0$ and $H_8(0) = 4$, so $\Phi_8 := (H_8 - 4)/(H_8 + 4)$ maps $\mathbb{D}$ into $\mathbb{D}$ with $\Phi_8(0) = 0$. By Schwarz's lemma, $\psi(w) := \Phi_8(w)/w$ (with $\psi(0) = \Phi_8'(0)$) satisfies $|\psi| \le 1$ on $\mathbb{D}$, and by Schwarz–Pick (or trivially when $\psi$ is a unimodular constant), $|\psi'(a)| \le (1 - |\psi(a)|^2)/\omega$.

(1) Write $P_8(w) = P_0(w) + (w - a)^2 R_0(w)$ with $P_0(w) := \frac{\mu}{2} w^3 (1 - \bar a w)^2$ and $R_0(w) := \frac{\bar\mu}{2} w^3 - (1 - \bar a w)^2 T(w)$. Since $P_0(a) = \frac{\mu}{2} a^3 \omega^2 \ne 0$, we have $P_8'(w)/P_8(w) = P_0'(w)/P_0(w) + \frac{2 R_0(a)}{P_0(a)}(w - a) + O((w - a)^2)$. Using $4 - w P_0'(w)/P_0(w) = 1 + \frac{2\bar a w}{1 - \bar a w}$, we obtain $H_8(a) = \frac{1 + \rho^2}{\omega}$ and
$$
H_8'(a) = \frac{2\bar a}{\omega^2} - \frac{2 a R_0(a)}{P_0(a)}
= \frac{2\bar a - 2 a \bar\mu / \mu}{\omega^2} + \frac{4 T(a)}{\mu a^2}.
$$
Thus $H_8(a) - 4 = (5\rho^2 - 3)/\omega$, $H_8(a) + 4 = (5 - 3\rho^2)/\omega$, $\Phi_8(a) = \Phi_a$, and $|\psi(a)| = |\Phi_a|/\rho \le 1$. Differentiating $\psi(w) = \Phi_8(w)/w$ with $\Phi_8'(a) = 8 H_8'(a)/(H_8(a) + 4)^2$ gives
$$
\begin{aligned}
\psi'(a) &= \frac{8 \omega^2 a H_8'(a) - (5\rho^2 - 3)(5 - 3\rho^2)}{a^2 (5 - 3\rho^2)^2} \\
&= \frac{16\rho^2 - (-15\rho^4 + 34\rho^2 - 15) - 16 a^2 \bar\mu / \mu + 32 \omega^2 T(a)/(\mu a)}{a^2 (5 - 3\rho^2)^2}
= \frac{32 \omega^2}{\mu a^3 (5 - 3\rho^2)^2}\bigl(T(a) + C_\psi\bigr).
\end{aligned}
$$
Applying $|\psi'(a)| \le B_a$ yields $|T(a) + C_\psi| \le R_\psi$. Since $T(a) + C_\psi = p_0 + A(a) L_2 + B(a) \bar L_2$, for any $d \in S^1$ we have $d \cdot (A(a) L_2 + B(a)\bar L_2) = \operatorname{Re}(\bar d A(a) L_2 + \bar d B(a)\bar L_2) = L_2 \cdot g_d \le R_\psi - d \cdot p_0$. The reverse triangle inequality gives $(|A(a)| - |B(a)|)|L_2| \le R_\psi + |p_0|$.

(2) Since $L_2 \ne 0$, (15) gives $P_8(w) = -\frac{1}{2} a^2 L_2 (1 - w/a)^2 (1 - \bar a w)^2 \bigl(1 + \frac{L_1}{L_2} w + \frac{2 l_0}{L_2} w^2 + O(w^3)\bigr)$. Expanding $-w P_8'(w)/P_8(w)$ to order $w^2$ yields $m_1 = \sigma_1 - L_1/L_2$ and $m_2 = \sigma_2 - 4 l_0/L_2 + (L_1/L_2)^2$. Multiplying $|m_1| \le 8$ by $|L_2|$ and $|m_2| \le 8$ by $|L_2|^2$ gives the first two inequalities in (29). From the first, $|L_1| \le (8 + |\sigma_1|)|L_2|$; inserting this into $|L_2|\,|\sigma_2 L_2 - 4 l_0| \le 8|L_2|^2 + |L_1|^2$ and dividing by $|L_2| > 0$ gives the third. $\square$

**Lemma 9.2 (Cramer–Farkas certificates, triangle enclosure, and side-minimum exclusion).**
1. *For any $g_1, g_2, g_3 \in \mathbb{C}$, setting $\lambda_1 := g_2 \times g_3$, $\lambda_2 := g_3 \times g_1$, and $\lambda_3 := g_1 \times g_2$, we have $\lambda_1 g_1 + \lambda_2 g_2 + \lambda_3 g_3 = 0$. If $L \in \mathbb{C}$ satisfies $L \cdot g_1 \le r_1$ and $L \cdot g_2 \le r_2$ with $\lambda_1, \lambda_2 \ge 0$, and either ($L \cdot g_3 \le r_3$ with $\lambda_3 \ge 0$) or ($L \cdot g_3 = r_3$ with $\lambda_3 \in \mathbb{R}$ arbitrary), then $\lambda_1 r_1 + \lambda_2 r_2 + \lambda_3 r_3 \ge 0$. More generally, if $|L| \le L_{\max}$ and $w_1, w_2 \ge 0$ (with $w_3 \ge 0$ for an inequality, or $w_3 \in \mathbb{R}$ for $L \cdot g_3 = r_3$), then $\sum_{q=1}^3 w_q r_q + L_{\max} \bigl|\sum_{q=1}^3 w_q g_q\bigr| \ge 0$.*
2. *If $\lambda_1, \lambda_2, \lambda_3 > 0$, define $v_3 := \bigl((r_1 \operatorname{Im} g_2 - r_2 \operatorname{Im} g_1) + i(r_2 \operatorname{Re} g_1 - r_1 \operatorname{Re} g_2)\bigr)/\lambda_3$ and cyclically $v_1, v_2$. Every $L \in \mathbb{C}$ satisfying $L \cdot g_q \le r_q$ ($q = 1, 2, 3$) belongs to $\operatorname{conv}(v_1, v_2, v_3)$.*
3. *On each open arc $I_j = (\theta_j, \theta_{j+1})$ ($j \in \{0, 1, 2, 3\}$), there exists $t_* \in I_j$ such that $\Psi(t_*) < 0$, $\Psi'(t_*) = 0$, and $\Psi''(t_*) \ge 0$. Setting $h := \frac{1}{2}\bar c_3 R$ and $q := a e^{-it}$, we have*
$$
\begin{aligned}
k_0(t) &:= \frac{e^{it}}{(e^{it} - a)^2} = \frac{e^{-it}}{(1 - q)^2}, \qquad
k_1(t) := \frac{-i e^{it}(e^{it} + a)}{(e^{it} - a)^3} = \frac{-i(1 + q) e^{-it}}{(1 - q)^3}, \\
k_2(t) &:= \frac{-e^{it}(e^{2it} + 4 a e^{it} + a^2)}{(e^{it} - a)^4} = \frac{-(1 + 4q + q^2) e^{-it}}{(1 - q)^4},
\end{aligned}
$$
   *so that $K^{(n)}(t) = \operatorname{Re}(\mu k_n(t))$ ($n = 0, 1, 2$), and*
$$
\begin{aligned}
g'(t) &= i(2 e^{2it} - \overline{\tilde a_2} e^{it} - h e^{-it}), \qquad
g''(t) = -4 e^{2it} + \overline{\tilde a_2} e^{it} - h e^{-it}, \\
g'''(t) &= i(-8 e^{2it} + \overline{\tilde a_2} e^{it} + h e^{-it}),
\end{aligned}
$$
   *with $\Psi(t) = r(t) - L_2 \cdot g(t)$, $\Psi'(t) = r'(t) - L_2 \cdot g'(t)$, $\Psi''(t) = r''(t) - L_2 \cdot g''(t)$, where $r(t) = K(t) - l_0 - L_{1,0} \cdot e^{it}$, $r'(t) = K'(t) - L_{1,0} \cdot (i e^{it})$, and $r''(t) = K''(t) + L_{1,0} \cdot e^{it}$. Moreover,*
$$
\begin{aligned}
g'(t) \times (-g(t)) &= 2 + |\tilde a_2|^2 - |h|^2 + h \cdot e^{3it} - 3\,\overline{\tilde a_2} \cdot e^{it}, \\
g'(t) \times g''(t) &= 8 + |\tilde a_2|^2 - |h|^2 - 2\, h \cdot e^{3it} - 6\,\overline{\tilde a_2} \cdot e^{it}.
\end{aligned}
\tag{30}
$$
4. *For any constraints $r_q = r_{q,0} + r_{q,1} u = \operatorname{Re}(\mu \kappa_q) - c_{\ell,q} l_0 - L_{1,0} \cdot e_q + x_{q,0} + x_{q,1} u$ ($q = 1, 2, 3$), any weights $w_q = m_q + \delta w_q \in \mathbb{R}$, and any shifts $K_w = \sum m_q \kappa_q = K_{w,m} + \delta K_w$, $E_w = \sum m_q e_q = E_{w,m} + \delta E_w$, $C_w = \sum m_q c_{\ell,q}$, writing $z_0 = r_0 e^{i\theta_{z_0}}$, $\theta_{z_0} = \theta_m + \delta\theta$, $f'(a) = r_{f'} e^{i\theta_{f'}}$, and $\alpha := -(\gamma + 2\theta_{z_0}) = \alpha_m + \delta\alpha$, we have $r_0^2 \sum_{q=1}^3 w_q r_q = s_0 + s_1 u$, where*
$$
\begin{aligned}
Z_r &:= \frac{2}{3 r_{f'}} e^{i(\alpha_m - \theta_{f'})} K_{w,m} - \frac{2}{3 R} e^{i\alpha_m} \overline{E_{w,m}}, \qquad
E_r := E_{w,m} e^{-i\theta_m}, \\
c_8 &:= \frac{r_0^2}{8} C_w, \qquad
d_z := \frac{r_0}{3 R}\bigl(\cos(\delta\theta)\operatorname{Re} E_r + \sin(\delta\theta)\operatorname{Im} E_r\bigr), \\
s_0 &:= \cos(\delta\alpha)\operatorname{Re} Z_r - \sin(\delta\alpha)\operatorname{Im} Z_r + M(c_8 + 2 d_z) \\
    &\quad + r_0^2\Bigl(\operatorname{Re}(\mu\,\delta K_w) - L_{1,0}^{(0)} \cdot \delta E_w + \sum_{q=1}^3 (\delta w_q r_{q,0} + m_q x_{q,0})\Bigr), \\
s_1 &:= c_8 + d_z + r_0^2\Bigl(-L_{1,0}^{(1)} \cdot \delta E_w + \sum_{q=1}^3 (\delta w_q r_{q,1} + m_q x_{q,1})\Bigr).
\end{aligned}
\tag{31}
$$

*Proof.* (1) Direct expansion gives $\lambda_1 g_1 + \lambda_2 g_2 + \lambda_3 g_3 = 0$. Taking the dot product with $L$ and using $w_q (L \cdot g_q) \le w_q r_q$ (with equality for $q = 3$ when $L \cdot g_3 = r_3$) yields $-L_{\max}|\sum w_q g_q| \le L \cdot (\sum w_q g_q) \le \sum w_q r_q$, and $0 \le \sum \lambda_q r_q$ when $w_q = \lambda_q$.

(2) By Cramer's rule, $v_3 \cdot g_1 = r_1$ and $v_3 \cdot g_2 = r_2$, and cyclically for $v_1, v_2$. Put $\sigma_q := r_q - L \cdot g_q \ge 0$ and $S := \sum_{q=1}^3 \lambda_q r_q = \sum_{q=1}^3 \lambda_q \sigma_q \ge 0$ (using $\sum \lambda_q g_q = 0$). If $S = 0$, then $\sigma_1 = \sigma_2 = \sigma_3 = 0$ since $\lambda_q > 0$, so $L \cdot g_1 = r_1$ and $L \cdot g_2 = r_2$, forcing $L = v_3 \in \operatorname{conv}(v_1, v_2, v_3)$. If $S > 0$, then $\lambda_1(r_1 - v_1 \cdot g_1) = \sum_q \lambda_q (r_q - v_1 \cdot g_q) = S$, and cyclically for $v_2, v_3$. Setting $L' := S^{-1}\sum_{q=1}^3 \lambda_q \sigma_q v_q \in \operatorname{conv}(v_1, v_2, v_3)$, we have $r_1 - L' \cdot g_1 = S^{-1}\lambda_1 \sigma_1 (r_1 - v_1 \cdot g_1) = \sigma_1 = r_1 - L \cdot g_1$ and similarly $L' \cdot g_2 = L \cdot g_2$; since $\lambda_3 = g_1 \times g_2 \ne 0$, $L = L'$.

(3) By Lemmas 5.2(3) and 6.1, $\Psi$ is smooth on $[\theta_j, \theta_{j+1}]$, strictly positive at both endpoints, and has two simple zeros in $I_j$, so it is strictly negative between them. Hence its global minimum on $[\theta_j, \theta_{j+1}]$ is attained at an interior point $t_* \in I_j$ with $\Psi(t_*) < 0$, $\Psi'(t_*) = 0$, and $\Psi''(t_*) \ge 0$. Differentiating $k_0(t) = e^{it}(e^{it} - a)^{-2}$ twice (using $\partial_t = i w \partial_w$ for $w = e^{it}$) and factoring $e^{it} - a = e^{it}(1 - q)$ gives $k_1, k_2$; differentiating $g(t)$ and $e^{it}$ gives $g', g'', g'''$ and $r, r', r''$. For (30), since $(i A) \times (-B) = \operatorname{Im}(i \bar A B) = \operatorname{Re}(\bar A B)$, with $A = 2 e^{2it} - \overline{\tilde a_2} e^{it} - h e^{-it}$ and $B = \nu e^{2it} - \overline{\tilde a_2} e^{it} + h e^{-it}$ ($\nu = 1$ for $-g$, $\nu = 4$ for $g''$), expanding gives
$$
\operatorname{Re}(\bar A B) = 2\nu + |\tilde a_2|^2 - |h|^2 + (2 - \nu)\operatorname{Re}(h e^{-3it}) - (2 + \nu)\operatorname{Re}(\tilde a_2 e^{it}),
$$
because the cross terms $-\tilde a_2 h e^{-2it}$ and $+\overline{\tilde a_2 h}\, e^{2it}$ are negative conjugates and cancel in the real part. Since $\operatorname{Re}(h e^{-3it}) = h \cdot e^{3it}$ and $\operatorname{Re}(\tilde a_2 e^{it}) = \overline{\tilde a_2} \cdot e^{it}$, taking $\nu = 1$ and $\nu = 4$ yields (30).

(4) Splitting $w_q = m_q + \delta w_q$, $K_w = K_{w,m} + \delta K_w$, and $E_w = E_{w,m} + \delta E_w$, and substituting $r_0^2 \mu = \frac{2}{3 r_{f'}} e^{i(\alpha - \theta_{f'})}$, $r_0^2 L_{1,0} = \frac{2}{3R} e^{i\alpha} - \frac{(2M + u) r_0}{3R} e^{i\theta_{z_0}}$, and $-r_0^2 l_0 = \frac{r_0^2}{8}(M + u)$, we have $r_0^2 \operatorname{Re}(\mu K_{w,m}) - \frac{2}{3R}(e^{i\alpha} \cdot E_{w,m}) = \operatorname{Re}(e^{i\delta\alpha} Z_r) = \cos(\delta\alpha)\operatorname{Re} Z_r - \sin(\delta\alpha)\operatorname{Im} Z_r$ and $e^{i\theta_{z_0}} \cdot E_{w,m} = \operatorname{Re}(e^{-i\delta\theta} E_r) = \cos(\delta\theta)\operatorname{Re} E_r + \sin(\delta\theta)\operatorname{Im} E_r$. Collecting the $u^0$ and $u^1$ terms gives (31). $\square$

**Lemma 9.3 (Rescaled midpoint-homotopy contour exclusion).** *For any parameter tuple $\xi = (\rho, \phi, r_\mu, \theta_\mu, l_{0,0}, l_{0,1}, L_{1,0}^{(0)}, L_{1,0}^{(1)}, u, \tilde a_2, c_{3,q})$ with $\rho \in [\rho_{\min}, 1]$ and $r_\mu > 0$, put $a_\xi = \rho e^{i\phi}$, $\mu_\xi = r_\mu e^{i\theta_\mu}$, $v = \mu_\xi e^{-i\phi} = v_r + i v_i$, $\omega = 1 - \rho^2$, $l_0 = l_{0,0} + l_{0,1} u$, $L_{1,0} = L_{1,0}^{(0)} + L_{1,0}^{(1)} u$, and define $Q(z; L, \xi) := e^{-2i\phi} P_8(a_\xi z) / a_\xi^2$ (with $c_3 R / 4 = c_{3,q}$ and $L_2 = L$).*
1. *For every $z \in \mathbb{C}$,*
$$
Q(z; L, \xi) = \frac{1}{2}\rho z^3 \mathcal{C}(z) - (1 - z)^2 (1 - \rho^2 z)^2 T_{\mathrm{rot}}(z; L, \xi),
\tag{32}
$$
   *where $1 - \rho^2 z = (1 - z) + \omega z$, $T_{\mathrm{rot}}(z; L, \xi) = e^{-2i\phi} T(a_\xi z) = T_{0,r}(z) + A_r(z) L + B_r(z) \bar L$ with (putting $L_{1,0,r} = L_{1,0} e^{-i\phi}$, $a_{2,r} = \tilde a_2 e^{-i\phi}$, $c_{3,q,r} = c_{3,q} e^{i\phi}$)*
$$
\begin{aligned}
T_{0,r}(z) &= \tfrac{1}{2} L_{1,0,r} \rho z + l_0 \rho^2 z^2 + \tfrac{1}{2}\overline{L_{1,0,r}}\,\rho^3 z^3, \\
A_r(z) &= \tfrac{1}{2} e^{-2i\phi} - \tfrac{1}{2} a_{2,r} \rho z + c_{3,q,r} \rho^3 z^3, \qquad
B_r(z) = \overline{c_{3,q,r}}\,\rho z - \tfrac{1}{2}\overline{a_{2,r}}\,\rho^3 z^3 + \tfrac{1}{2} e^{2i\phi} \rho^4 z^4,
\end{aligned}
$$
   *and $\mathcal{C}(z) := v(1 - \rho^2 z)^2 + \rho^2 \bar v (1 - z)^2$ satisfies*
$$
\begin{aligned}
\mathcal{C}(z) &= v_r \bigl((1 + \rho^2)(1 - z)^2 + 2\omega z(1 - z) + \omega^2 z^2\bigr) + i v_i \omega (1 - \rho^2 z^2) \\
&= (v + \rho^2 \bar v)(1 - z)^2 + 2\omega v z(1 - z) + \omega^2 v z^2,
\end{aligned}
\tag{33}
$$
   *with $|v + \rho^2 \bar v| = \sqrt{(1 + \rho^2)^2 v_r^2 + \omega^2 v_i^2}$ and $|\mathcal{C}(z)| \ge r_\mu \omega (1 - \rho^2 |z|^2)$. Whenever $|A_r(z)| > |B_r(z)|$ and $z \notin \{1, \rho^{-2}\}$, $Q(z; L, \xi) = 0$ has the unique solution $L_w = (\overline{A_r}\, y - B_r \bar y)/(|A_r|^2 - |B_r|^2)$, where $y := \frac{\rho z^3 \mathcal{C}(z)}{2(1 - z)^2(1 - \rho^2 z)^2} - T_{0,r}(z)$.*
2. *Let $\mathcal{B}$ be a convex box of such tuples containing the true extremal tuple $\xi_1$ (with $\rho_1 < 1$) and a reference tuple $\xi_0 \in \mathcal{B}$. Let $D_z := \{z \in \mathbb{C} : |z - c_f| < r_f\}$ with $c_f, r_f > 0$ and $c_f + r_f < 1$, let $z_* \in D_z$, and suppose $L_2^* \in \mathbb{C}$ satisfies $Q(z_*; L_2^*, \xi_0) = 0$. Let $K \subset \mathbb{C}$ be a set containing $L_2$. Suppose that for every $z \in \partial D_z$, we have (i) $Q(z; L_2^*, \xi) \ne 0$ for all $\xi \in \mathcal{B}$, and (ii) $Q(z; (1 - s) L_2^* + s L, \xi_1) \ne 0$ for all $L \in K$ and $s \in [0, 1]$. Then $P_8$ has a zero in $\mathbb{D}$, contradicting Lemma 5.2(3).*

*Proof.* (1) Substituting $w = a_\xi z$ into (15) and (17), using $e^{-2i\phi} \mu_\xi a_\xi = \rho v$ and $e^{-2i\phi} \bar\mu_\xi a_\xi^3 = \rho^3 \bar v$, gives (32) and the formulas for $T_{0,r}, A_r, B_r$. Writing $1 - \rho^2 z = (1 - z) + \omega z$ gives both lines of (33), since $(1 - \rho^2 z)^2 - \rho^2(1 - z)^2 = (1 - \rho^2) + (\rho^4 - \rho^2) z^2 = \omega(1 - \rho^2 z^2)$. Also $|1 - \rho^2 z|^2 - \rho^2|1 - z|^2 = (1 - \rho^2) + (\rho^4 - \rho^2)|z|^2 = \omega(1 - \rho^2|z|^2)$, so the reverse triangle inequality and $|v| = r_\mu$ give $|\mathcal{C}(z)| \ge r_\mu \omega (1 - \rho^2|z|^2)$. Solving $A_r L + B_r \bar L = y$ together with its conjugate $\overline{B_r} L + \overline{A_r} \bar L = \bar y$ yields the formula for $L_w$.

(2) Consider the continuous path of pairs $(\xi, L)$ concatenating $\bigl((1 - s)\xi_0 + s\xi_1, L_2^*\bigr)$ and $\bigl(\xi_1, (1 - s)L_2^* + s L_2\bigr)$ for $s \in [0, 1]$. By convexity of $\mathcal{B}$ and hypotheses (i)–(ii), the polynomial $z \mapsto Q(z; L, \xi)$ never vanishes on $\partial D_z$ along this path (in particular, $Q(\cdot; L_2^*, \xi_0) \not\equiv 0$). By the argument principle, the integer-valued zero count $\frac{1}{2\pi i}\int_{\partial D_z} \frac{\partial_z Q(z; L, \xi)}{Q(z; L, \xi)}\,dz$ is constant along the path. Since $Q(z_*; L_2^*, \xi_0) = 0$ with $z_* \in D_z$, this count is at least $1$, so $Q(z_1; L_2, \xi_1) = 0$ for some $z_1 \in D_z$. Because $|z_1| < c_f + r_f < 1$ and $\rho_1 < 1$, the point $a z_1 \in \mathbb{D}$ satisfies $P_8(a z_1) = 0$, contradicting Lemma 5.2(3). $\square$

**Lemma 9.4 (Four-side Herglotz–Poisson and root-moment exclusions).** *Write $a = \rho e^{i\phi}$ ($\rho \in (0, 1)$), $\omega = 1 - \rho^2$, $v = \mu e^{-i\phi} = v_r + i v_i$, $h = \frac{1}{2}\bar c_3 R$, and $c_{3,q} = \frac{1}{4} c_3 R$, and let $H_8$, $m_1, m_2$, and $\sigma_1, \sigma_2$ be as in Lemma 9.1. For $r \in (0, 1)$ and $s \in [0, 1]$, put $\mathcal{P}_r(s) := \frac{1 - r^2}{(1 - r)^2 + 4 r s}$. For each $j \in \{0, 1, 2, 3\}$, let $0 \le s_{j,\mathrm{lo}} \le s_{j,\mathrm{hi}} \le 1$ satisfy $\sin^2((t - \phi)/2) \in [s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]$ for all $t \in I_j = (\theta_j, \theta_{j+1})$.*
1. *We have $\sum_{j=0}^3 \frac{\omega^2}{(1 - \rho)^2 + 4\rho s_{j,\mathrm{hi}}} \le 1 + \rho^2$. For every $z \in (0, 1)$, setting $r := z\rho \in (0, 1)$,*
$$
\sum_{j=0}^3 \mathcal{P}_r(s_{j,\mathrm{hi}}) \le \operatorname{Re} H_8(za) \le \sum_{j=0}^3 \mathcal{P}_r(s_{j,\mathrm{lo}}).
\tag{34}
$$
   *Moreover, for any $\lambda > 0$, putting $\varphi_\lambda(s) := \mathcal{P}_r(s) - \lambda \mathcal{P}_\rho(s)$, we have $\operatorname{Re} H_8(za) \le \lambda \frac{1 + \rho^2}{\omega} + \sum_{j=0}^3 \max_{s \in [s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]} \varphi_\lambda(s)$. With $\kappa_\lambda := \sqrt{\lambda \omega / (z(1 - r^2))} > 0$, whenever $1 - z\kappa_\lambda \ne 0$, the only possible critical point of $\varphi_\lambda$ on $[0, 1]$ is $s_c := \frac{\kappa_\lambda(1 - r)^2 - (1 - \rho)^2}{4\rho(1 - z\kappa_\lambda)}$.*
2. *For $z \in (0, 1)$, put $L_{2,r} := L_2 e^{-2i\phi}$, $L_{1,0,r} := L_{1,0} e^{-i\phi}$, $f_1(z) := \frac{\rho z^3}{2(1 - z)^2}$, $f_2(z) := \frac{\rho^3 z^3}{2(1 - \rho^2 z)^2}$, and*
$$
G_r(z) := T_{0,r}(z) - (f_1(z) + f_2(z)) v_r - i(f_1(z) - f_2(z)) v_i + \tilde A(z) L_{2,r} + \tilde B(z) \overline{L_{2,r}},
\tag{35}
$$
   *where $T_{0,r}(z) = \frac{1}{2}(\rho z + \rho^3 z^3)\operatorname{Re} L_{1,0,r} + l_0 \rho^2 z^2 + \frac{i}{2}(\rho z - \rho^3 z^3)\operatorname{Im} L_{1,0,r}$, $\tilde A(z) := \frac{1}{2} - \frac{1}{2}\tilde a_2 e^{i\phi}\rho z + c_{3,q} e^{3i\phi}\rho^3 z^3$, and $\tilde B(z) := \overline{c_{3,q}} e^{-3i\phi}\rho z - \frac{1}{2}\overline{\tilde a_2} e^{-i\phi}\rho^3 z^3 + \frac{1}{2}\rho^4 z^4$. Then $z f_1'(z) = \frac{3 - z}{1 - z} f_1(z)$, $z f_2'(z) = \frac{3 - \rho^2 z}{1 - \rho^2 z} f_2(z)$, $G_r(z) \ne 0$, and*
$$
H_8(za) = H_{8,0}(z, \rho) - \frac{z G_r'(z)}{G_r(z)}, \qquad H_{8,0}(z, \rho) := \frac{2}{1 - z} + \frac{2}{1 - \rho^2 z}.
\tag{36}
$$
   *Hence for any $C_{\mathrm{hi}} \le H_{8,0}(z, \rho) - \operatorname{Re} H_8(za)$ and $C_{\mathrm{lo}} \ge H_{8,0}(z, \rho) - \operatorname{Re} H_8(za)$, we have $(C_{\mathrm{hi}} G_r(z) - z G_r'(z)) \cdot G_r(z) \le 0$ and $(z G_r'(z) - C_{\mathrm{lo}} G_r(z)) \cdot G_r(z) \le 0$. Also $L_2 \cdot g_k = L_{2,r} \cdot (g_k e^{-2i\phi})$ for every $g_k \in \mathbb{C}$.*
3. *Let $q(x) = x^T Q x + 2 b \cdot x + c_0$ on $\mathbb{R}^2$ with $Q = \begin{pmatrix} q_{00} & q_{01} \\ q_{01} & q_{11} \end{pmatrix}$, $q_{00} > 0$, and $\Delta := q_{00} q_{11} - q_{01}^2 > 0$. For any $x_0, g_1, g_2 \in \mathbb{R}^2$, $r_1, r_2 \in \mathbb{R}$, and $t_1, t_2 \ge 0$, setting $v_0 := q(x_0) + 2\sum_{m=1}^2 t_m(g_m \cdot x_0 - r_m)$ and $\delta = (\delta_0, \delta_1) := Q x_0 + b + \sum_{m=1}^2 t_m g_m$, every $x \in \mathbb{R}^2$ with $g_m \cdot x \le r_m$ ($m = 1, 2$) satisfies*
$$
q(x) \ge v_0 - \delta^T Q^{-1} \delta, \qquad \delta^T Q^{-1} \delta = \frac{q_{11}\delta_0^2 - 2 q_{01}\delta_0\delta_1 + q_{00}\delta_1^2}{\Delta}.
$$
   *If $c_0 = 0$ and $q(x) \le 0$, then setting $x_c := -Q^{-1} b$ and $R_2 := b^T Q^{-1} b \ge 0$, we have $|x_1 - x_{c,1}| \le \sqrt{R_2 q_{11}/\Delta}$ and $|x_2 - x_{c,2}| \le \sqrt{R_2 q_{00}/\Delta}$. Separately, if $U, G : \mathbb{C} \to \mathbb{C}$ are real-affine, $w_0, w_1, w_2 \in \mathbb{C}$, $q_{ij} := \frac{1}{2}(U(w_i)\cdot G(w_j) + U(w_j)\cdot G(w_i))$, $0 < s_i \le \sqrt{q_{ii}}$ ($i = 0, 1, 2$), and $p_{ij} \in [0, 1)$ satisfy $q_{ij} \ge -p_{ij} s_i s_j$ ($0 \le i < j \le 2$) and $p_{01}^2 + p_{02}^2 + p_{12}^2 + 2 p_{01} p_{02} p_{12} < 1$, then $U(L) \cdot G(L) > 0$ for every $L \in \operatorname{conv}(w_0, w_1, w_2)$.*
4. *For every $d \in \mathbb{R}$ and $k \in \{1, 2\}$, $\operatorname{Re}(e^{id} m_k) \le S_k(d) := 2\sum_{j=0}^3 \sup_{t \in I_j} \cos(kt - d)$. For $d = \phi$, $S_1(\phi) \le 2\sum_{j=0}^3 (1 - 2 s_{j,\mathrm{lo}})$, and for every $\lambda > 0$,*
$$
\operatorname{Re}(e^{i\phi} m_1) \le \lambda \frac{1 + \rho^2}{\omega} + \sum_{j=0}^3 \max_{s \in [s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]} \psi_\lambda(s), \qquad
\psi_\lambda(s) := 2(1 - 2s) - \lambda \mathcal{P}_\rho(s),
$$
   *where $\psi_\lambda$ has at most one critical point on $[0, 1]$, at $s_{c,1} := (\sqrt{\lambda\rho\omega} - (1 - \rho)^2)/(4\rho)$, and satisfies $\psi_\lambda(s) \le 2 + (1 - \rho)^2/\rho - 2\sqrt{\lambda\omega/\rho}$ for all $s \ge 0$. Letting $e^{i\alpha_1}, e^{i\alpha_2}$ ($\alpha_1, \alpha_2 \in I_0$) be the two roots of $P_8$ on $I_0$ and $e_{I_0} := e^{-2i\alpha_1} + e^{-2i\alpha_2}$, we have $|m_2 - e_{I_0}| \le 6$, $|(\sigma_2 - e_{I_0}) L_2^2 - 4 l_0 L_2 + L_1^2| \le 6|L_2|^2$, and $|(\sigma_2 - e_{I_0}) L_2 - 4 l_0| \le 6|L_2| + (8 + |\sigma_1|)|L_1|$; if $\{e^{-2it} : t \in I_0\}$ lies in a convex set $\mathcal{R}$, then $e_{I_0} \in 2\mathcal{R}$. Moreover, $\sigma_1 = (2/\rho + 2\rho) e^{-i\phi}$ and $\sigma_2 = (2/\rho^2 + 2\rho^2) e^{-2i\phi}$, with both radial factors strictly decreasing on $(0, 1]$. Finally, for any $d \in \mathbb{R}$, any $\bar S_1 \ge \operatorname{Re}(e^{id} m_1)$, and any $D_a \le \operatorname{Re}(e^{id}(\sigma_1 + \tilde a_2)) - \bar S_1$, setting $p = p_r + i p_i := e^{id} h$, $Q_d := \begin{pmatrix} D_a - p_r & -p_i \\ -p_i & D_a + p_r \end{pmatrix}$ ($\det Q_d = D_a^2 - |p|^2$), and $b_d := -\frac{1}{2} e^{id} L_{1,0}$, we have*
$$
q_d(L_2) := L_2^T Q_d L_2 + 2 b_d \cdot L_2 = D_a |L_2|^2 - \operatorname{Re}(p \bar L_2^2) - (e^{id} L_{1,0}) \cdot L_2 \le 0,
\tag{37}
$$
   *with $2 b_d \cdot x_0 = -L_{1,0} \cdot (e^{-id} x_0)$ for every $x_0 \in \mathbb{C}$. If $D_m \in (0, D_a - |h|]$, then $|L_2 - \frac{e^{id} L_{1,0}}{2 D_m}| \le \frac{|L_{1,0}|}{2 D_m}$.*

*Proof.* (1) By Lemma 5.2(3), the eight roots $e^{i\alpha_1}, \dots, e^{i\alpha_8}$ of $P_8$ consist of two angles in each open arc $I_j$. For any $r \in (0, 1)$ and $\alpha \in \mathbb{R}$, $\operatorname{Re}\frac{e^{i\alpha} + r e^{i\phi}}{e^{i\alpha} - r e^{i\phi}} = \frac{1 - r^2}{|e^{i\alpha} - r e^{i\phi}|^2} = \mathcal{P}_r(\sin^2((\alpha - \phi)/2))$, so $\operatorname{Re} H_8(r e^{i\phi}) = \frac{1}{2}\sum_{n=1}^8 \mathcal{P}_r(s_n)$ with $s_n := \sin^2((\alpha_n - \phi)/2)$. Since $\mathcal{P}_r$ is decreasing on $[0, 1]$ and each $I_j$ contributes two indices with $s_n \in [s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]$, (34) follows for $r = z\rho$; taking $r = \rho$, using $H_8(a) = (1 + \rho^2)/\omega$ (Lemma 9.1), and multiplying by $\omega > 0$ gives the first inequality. For $\lambda > 0$, $\operatorname{Re} H_8(za) - \lambda \operatorname{Re} H_8(a) = \frac{1}{2}\sum_{n=1}^8 \varphi_\lambda(s_n) \le \sum_{j=0}^3 \max_{[s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]} \varphi_\lambda$. With $D_r := (1 - r)^2 + 4rs > 0$ and $D_\rho := (1 - \rho)^2 + 4\rho s > 0$, we have $\varphi_\lambda'(s) = -4 z\rho(1 - r^2)/D_r^2 + 4\lambda\rho\omega/D_\rho^2$, which vanishes if and only if $D_\rho = \kappa_\lambda D_r$, i.e., $4\rho(1 - z\kappa_\lambda) s = \kappa_\lambda(1 - r)^2 - (1 - \rho)^2$.

(2) Comparing (35) with (32)–(33) (using $L_2 = L_{2,r} e^{2i\phi}$ and $f_1 v + f_2 \bar v = (f_1 + f_2) v_r + i(f_1 - f_2) v_i$) gives $P_8(za) = -a^2 e^{2i\phi}(1 - z)^2 (1 - \rho^2 z)^2 G_r(z)$. Since $|za| = \rho z < 1$ and all roots of $P_8$ lie on $S^1$, $G_r(z) \ne 0$. Logarithmic differentiation gives $z f_1'(z)/f_1(z) = 3 + \frac{2z}{1 - z} = \frac{3 - z}{1 - z}$, $z f_2'(z)/f_2(z) = 3 + \frac{2\rho^2 z}{1 - \rho^2 z} = \frac{3 - \rho^2 z}{1 - \rho^2 z}$, and
$$
H_8(za) = 4 - z \frac{d}{dz}\log P_8(za) = 4 + \frac{2z}{1 - z} + \frac{2\rho^2 z}{1 - \rho^2 z} - \frac{z G_r'(z)}{G_r(z)},
$$
which is (36). Thus $C_{\mathrm{hi}} \le \operatorname{Re}(z G_r'(z)/G_r(z)) \le C_{\mathrm{lo}}$; multiplying by $|G_r(z)|^2 > 0$ yields both inner-product inequalities. Rotation by $e^{-2i\phi}$ preserves the Euclidean inner product.

(3) Since $q_{00} > 0$ and $\Delta > 0$, $Q$ is symmetric positive definite with $Q^{-1} = \Delta^{-1}\begin{pmatrix} q_{11} & -q_{01} \\ -q_{01} & q_{00} \end{pmatrix}$. Writing $y = x - x_0$, for any $x$ with $g_m \cdot x \le r_m$ we have
$$
q(x) \ge q(x) + 2\sum_{m=1}^2 t_m(g_m \cdot x - r_m) = v_0 + 2\delta \cdot y + y^T Q y
= v_0 - \delta^T Q^{-1}\delta + (y + Q^{-1}\delta)^T Q (y + Q^{-1}\delta) \ge v_0 - \delta^T Q^{-1}\delta.
$$
If $c_0 = 0$ and $q(x) \le 0$, then $(x - x_c)^T Q (x - x_c) = q(x) + b^T Q^{-1} b \le R_2$; by Cauchy–Schwarz with the symmetric positive-definite square root $Q^{1/2}$, for each standard basis vector $e_i$, $|e_i \cdot (x - x_c)| = |(Q^{-1/2} e_i) \cdot (Q^{1/2}(x - x_c))| \le \sqrt{(e_i^T Q^{-1} e_i) R_2}$, giving the two coordinate bounds. For the triangle claim, write $L = \sum_{i=0}^2 \tau_i w_i$ with $\tau_i \ge 0$ and $\sum \tau_i = 1$, and put $y_i := s_i \tau_i \ge 0$ (not all zero). By real-affinity and $q_{ii} \ge s_i^2$, $q_{ij} \ge -p_{ij} s_i s_j$,
$$
\begin{aligned}
U(L) \cdot G(L) &= \sum_{i=0}^2 q_{ii}\tau_i^2 + 2\sum_{0 \le i < j \le 2} q_{ij}\tau_i\tau_j
\ge y_0^2 + y_1^2 + y_2^2 - 2 p_{01} y_0 y_1 - 2 p_{02} y_0 y_2 - 2 p_{12} y_1 y_2 \\
&= (y_0 - p_{01} y_1 - p_{02} y_2)^2
 + (1 - p_{01}^2)\!\left(y_1 - \frac{p_{12} + p_{01} p_{02}}{1 - p_{01}^2} y_2\right)^2
 + \frac{1 - p_{01}^2 - p_{02}^2 - p_{12}^2 - 2 p_{01} p_{02} p_{12}}{1 - p_{01}^2}\, y_2^2 > 0,
\end{aligned}
$$
since all three coefficients are strictly positive and $(y_0, y_1, y_2) \ne (0, 0, 0)$.

(4) We have $\operatorname{Re}(e^{id} m_k) = \sum_{n=1}^8 \cos(k\alpha_n - d) \le S_k(d)$ because each $I_j$ holds two roots. At $d = \phi$, $\cos(\alpha_n - \phi) = 1 - 2 s_n$, giving $S_1(\phi) \le 2\sum_j (1 - 2 s_{j,\mathrm{lo}})$ and $\operatorname{Re}(e^{i\phi} m_1) - \lambda \operatorname{Re} H_8(a) = \frac{1}{2}\sum_{n=1}^8 \psi_\lambda(s_n) \le \sum_j \max_{[s_{j,\mathrm{lo}}, s_{j,\mathrm{hi}}]} \psi_\lambda$. Putting $X := (1 - \rho)^2 + 4\rho s > 0$, we have $\psi_\lambda'(s) = -4 + 4\lambda\rho\omega / X^2$ (vanishing only at $X = \sqrt{\lambda\rho\omega}$, i.e., $s = s_{c,1}$) and, by AM–GM, $\psi_\lambda(s) = 2 + (1 - \rho)^2/\rho - (X/\rho + \lambda\omega/X) \le 2 + (1 - \rho)^2/\rho - 2\sqrt{\lambda\omega/\rho}$. Subtracting the two $I_0$ roots leaves six unit-modulus terms in $m_2 - e_{I_0}$, so $|m_2 - e_{I_0}| \le 6$; the two cleared-denominator bounds follow exactly as in Lemma 9.1(2) with $\sigma_2$ replaced by $\sigma_2 - e_{I_0}$ and $8$ by $6$, and $e_{I_0} = 2 \cdot \frac{1}{2}(e^{-2i\alpha_1} + e^{-2i\alpha_2}) \in 2\mathcal{R}$ by convexity. On $(0, 1)$, $\frac{d}{d\rho}(2\rho^{-k} + 2\rho^k) = -2k\rho^{-k-1}(1 - \rho^{2k}) < 0$ ($k = 1, 2$). Finally, substituting (16) into $m_1 = \sigma_1 - L_1/L_2$ gives $m_1 = (\sigma_1 + \tilde a_2) - h \bar L_2 / L_2 - L_{1,0}/L_2$. Multiplying $\operatorname{Re}(e^{id} m_1) - \bar S_1 \le 0$ by $|L_2|^2 > 0$, using $D_a \le \operatorname{Re}(e^{id}(\sigma_1 + \tilde a_2)) - \bar S_1$, and expanding $\operatorname{Re}((p_r + i p_i)(x_1 - i x_2)^2) = p_r(x_1^2 - x_2^2) + 2 p_i x_1 x_2$ yields (37). Also $2 b_d \cdot x_0 = -\operatorname{Re}(e^{-id}\overline{L_{1,0}} x_0) = -L_{1,0} \cdot (e^{-id} x_0)$. When $0 < D_m \le D_a - |h| = D_a - |p|$, $\operatorname{Re}(p\bar L_2^2) \le |p|\,|L_2|^2$ gives $D_m |L_2|^2 - (e^{id} L_{1,0}) \cdot L_2 \le 0$; dividing by $D_m$ and completing the square yields $|L_2 - \frac{e^{id} L_{1,0}}{2 D_m}| \le \frac{|L_{1,0}|}{2 D_m}$. $\square$

---

## 10. Certified computation and proof of Theorem 1.1

### 10.1. Arithmetic layer, embedded constants, and driver (`iv.hpp`, `gamma_table.hpp`, `verify.py`)

The C++17 header `iv.hpp` implements IEEE-754 binary64 interval arithmetic (checked at compile time via `static_assert` on `is_iec559`, `radix == 2`, and `digits == 53`) under persistent `FE_UPWARD` rounding. Every thread calls `init_rounding()` once before any computation; it sets `FE_UPWARD`, checks `std::fegetround() == FE_UPWARD`, and runs runtime self-tests on $1/3$, $1 + 2^{-60}$, and $\sqrt{2}$ from `volatile` seeds. Downward-rounded operations use negation duality (for instance, `add_dn(a, b) = -((-a) + (-b))` and `mul_dn(a, b) = -((-a) * b)`), guarded by a register barrier `fence` (inline assembly on x86-64/SSE2 and AArch64, `volatile` fallback elsewhere) to prevent compile-time folding or reassociation, and the code is compiled with `-frounding-math -ffp-contract=off -fno-fast-math`. The helpers `min_nan` and `max_nan` propagate NaN, and `Iv::mid()` returns an exact binary64 value clamped to `[lo, hi]`. The helper `intersect_sup(a, b)` intersects two enclosures of the same quantity of a hypothetical extremizer; if they are disjoint, it returns the finite gap interval `[h, l]`, which remains a superset of the empty set (so any subsequent exclusion is vacuously valid).

The functions `sqrt_up` and `sqrt_dn` scale inputs outside $[2^{-900}, 2^{900}]$ by an exact even power of $2$ into $[1/2, 2)$ using `std::frexp`, use `std::sqrt` only as an initial seed, step with `std::nextafter` until `mul_dn(u, u) >= m` (respectively `mul_up(d, d) <= m`), and rescale exactly with `std::ldexp`. No `libm` transcendental function is called anywhere. Starting from exact binary64 hexfloat enclosures `PI_LO < pi < PI_HI` and `LN2_LO < ln 2 < LN2_HI` (and their exact power-of-$2$ multiples), `iv.hpp` evaluates five elementary functions via Taylor series with explicit remainder bounds (writing $t_0 := 205/1024 = \text{0x1.9ap-3}$):
- `exp_pt`: for $x < -700$, returns $[0, \exp(-700)_{\mathrm{hi}}]$; for $x > 700$, returns NaN; otherwise reduces $x = k \ln 2 + r$ with verified $|k| \le 1010$ and $|r| \le 1/2$, sums $\sum_{n=0}^{16} r^n / n!$ with remainder bounded by $e^{1/2}(1/2)^{17}/17! < 2(1/2)^{17}/17! < 2^{-62}$, verifies $s \in (1/2, 2)$, and scales exactly by $2^k$ via `std::ldexp` (no subnormal or overflow).
- `log_pt`: for $x > 0$, uses `std::frexp` to write $x = m \cdot 2^e$ with $t = (m - 1)/(m + 1)$ verified in $[-t_0, t_0]$, and sums $2t\sum_{n=0}^{12} t^{2n}/(2n + 1)$ with remainder $\le 2 t_0^{27}/(27(1 - t_0^2)) < 2^{-64}$. Also `pow_iv(x, y) = exp_iv(y * log_iv(x))` for $x > 0$.
- `sincos_pt` and `sincos_iv`: quarter-turn reduction $x = q(\pi/2) + r$ with verified $|r| \le 13/16$, degree-$17$ sine (remainder $\le (13/16)^{19}/19! < 2^{-62}$) and degree-$18$ cosine (remainder $\le (13/16)^{20}/20! < 2^{-64}$). On an interval $x$, `sincos_iv` returns $[-1, 1]$ if the width is at least $2\pi_{\mathrm{lo}}$, and otherwise takes the hull of the endpoint enclosures and expands to $\pm 1$ whenever $x/(2\pi)$ (shifted by $\mp 1/4$, $0$, or $-1/2$) may contain an integer.
- `atan_pt` and `asin_pt`: sign and reciprocal reduction to $[0, 1]$, followed by two half-angle steps $t \mapsto t/(1 + \sqrt{1 + t^2})$ to verified $t \in [0, t_0]$, and the alternating sum $t\sum_{n=0}^{12} (-1)^n t^{2n}/(2n + 1)$ with remainder $\le t_0^{27}/27 < 2^{-64}$. `asin_pt` reduces to `atan_iv` via $\sqrt{1 - x^2}$ (splitting near $1/\sqrt{2}$).
- `c_inv` and `c_arg_pt`: for a complex rectangle $z$ enclosed in $\overline{B_r(c_m)}$, `c_inv` intersects $\bar z / |z|^2$ (when $|z|^2 > 0$) with the exact Möbius image $\overline{B_{r/d}(\bar c_m / d)}$ whenever $d := |c_m|^2 - r^2 > 0$ (since $|d - \bar c_m z|^2 - r^2|z|^2 = d(|z - c_m|^2 - r^2) \le 0$). For a nonzero exact point, `c_arg_pt` returns a branch-cut-free argument in $[-3\pi/4, 5\pi/4]$ using `atan_iv` on the smaller-to-larger coordinate ratio.

The header `gamma_table.hpp` stores $251$ exact binary64 hexfloats each in `RGAMMA_UB` and `GAMMA_OM_UB` (`RGAMMA_UB[0] = 0`, and normal binary64 values for all nonzero entries), satisfying `RGAMMA_UB[j]` $\ge 1/\Gamma(j/256)$ and `GAMMA_OM_UB[j]` $\ge \Gamma(1 - j/256)$ for $0 \le j \le 250$. For any $\bar b \in (0, 250/256]$, taking $j = \lceil 256 \bar b \rceil \in \{1, \dots, 250\}$ yields valid upper bounds on $1/\Gamma(\bar b)$ and $\Gamma(1 - \bar b)$ by Lemma 7.2(2).

The Python driver `verify.py` contains no `assert` statements and no Python `float` literals or `float` calls (all failures raise `VerifyError`, so running under `python -O` keeps every check active). It performs four steps:
1. *Step 0* (exact `Fraction` and `python-flint` Arb ball arithmetic at `--prec` bits): certifies $h'(x) > 0$ on $[0, 1/100]$ and $h(x) > 0$ on $[1/100, 3]$ by centered mean-value bisection, $R^2 > 1273/1000$, $\tilde\delta < 474/10000$, $|\gamma_2| < 1495/10000$, $3 r_{0,\min}^2 + 2 r_{0,\min} - 3 = -13/1024$, the Lemma 3.1(4) bound $|f(a)| < 23/32$ for $|a| \le 17/32$, $1/3 < e^{-1}$, the phase-bracket margin $\pi + 2(\arcsin\frac{474}{10000} + \arcsin\frac{1495}{10000}) < 5$, the angular-shift margin $9 + \pi < 6\pi$, the exact integral $101/32 > 3$, and the $20$-bin positivity of $p_0, p_1, p_2$ and $p_3 \ge 0$ in Lemma 4.2(4).
2. *Header audit*: parses `PI_LO`, `PI_HI`, `LN2_LO`, `LN2_HI`, and all $251 + 251$ Gamma entries as exact `Fraction`s, verifies binary64 exactness (zero, or at most $53$ significant bits with unbiased exponent in $[-1022, 1023]$), checks the enclosures against Arb, checks all five Taylor remainder bounds in exact rational arithmetic (and the range-reduction inequalities in Arb), confirms the absence of `std::` transcendental calls in `iv.hpp` and `verify_core.cpp`, and verifies that the five interface constants (`R0_MIN`, `RHO_MIN`, `EPS_M`, `delta_cap`, `g2_cap`) in `verify_core.cpp` match Step 0.
3. *Compilation and execution*: compiles `verify_core.cpp` in a temporary directory with `-std=c++17 -O2 -frounding-math -ffp-contract=off -fno-fast-math -Wall -Wextra -Wno-unknown-pragmas -Werror -pthread`, runs it, and requires exit code $0$, empty stderr, and final line `CORE_VERIFIED`.
4. *Exact partition check*: reads the emitted dyadic leaves $(d_r, i_r, d_s, i_s, \mathrm{kind})$, checks the exact count, $0 \le d_r, d_s \le 22$, $0 \le i_r < 2^{d_r}$, $0 \le i_s < 2^{d_s}$, and $\mathrm{kind} \in \{0, 1\}$, scales all rectangles to the integer grid $[0, 2^{\max d_r}] \times [0, 2^{\max d_s}]$, verifies total area $2^{\max d_r + \max d_s}$, and runs an exact integer sweep-line in $r$ (processing removals before insertions) confirming zero overlap and full coverage of $[0, 2^{\max d_s}]$ on every slab.

### 10.2. Dyadic polar covering and Step A (`verify_core.cpp`)

The square $[0, 1]^2$ (covering $(r, s) \in [0, 1) \times [0, 1]$ of Lemma 7.1) is initially divided into $16 \times 8 = 128$ root tiles $[i_r/16, (i_r + 1)/16] \times [i_s/8, (i_s + 1)/8]$, dispatched heaviest-first across worker threads and aggregated in canonical index order so that output and leaf order are independent of thread count. On a dyadic tile $[r_{\mathrm{lo}}, r_{\mathrm{hi}}] \times [s_0, s_1]$, set $r_m = (r_{\mathrm{lo}} + r_{\mathrm{hi}})/2$, $h_r = (r_{\mathrm{hi}} - r_{\mathrm{lo}})/2$ (both exact), enclose $[\frac{\pi}{4} s_0, \frac{\pi}{4} s_1] \subset [a_0, a_1]$ with midpoint $a_m$ and half-width $\delta_a$ (checking $\delta_a/2 < 1/2 < \pi/2$), and pick an exact $w_c$ with $|r_m e^{i a_m} - w_c| \le e_w$. For every $(r, \alpha) \in [r_{\mathrm{lo}}, r_{\mathrm{hi}}] \times [a_0, a_1]$,
$$
|r e^{i\alpha} - r_m e^{i a_m}|^2 = (r - r_m)^2 + 4 r r_m \sin^2\!\left(\frac{\alpha - a_m}{2}\right)
\le h_r^2 + 4 r_{\mathrm{hi}} r_m \sin^2\!\left(\frac{\delta_a}{2}\right),
$$
so $\gamma_3 = -w$ lies in $\overline{B_{r_3}(\gamma_{3,c})}$ with $\gamma_{3,c} = -w_c$ (checked $|\gamma_{3,c}| < 1$) and $r_3$ rounded upward from the square root plus $e_w$. Note that we only ever seek $\gamma_3 \in \mathbb{D}$, so $|\gamma_3| \in [r_{\mathrm{lo}}, \min(r_{\mathrm{hi}}, 1))$ and $1 - |\gamma_3|^2 \in [\max(0, 1 - r_{\mathrm{hi}}^2), 1 - r_{\mathrm{lo}}^2]$.

Given enclosing disks $\gamma_m \in \overline{B_{r_m}(\gamma_{m,c})}$ ($m = 1, 2$, initialized to $\overline{B_{g_{1,\mathrm{cap}}}(0)}$ and $\overline{B_{g_{2,\mathrm{cap}}}(0)}$) and $m_j := \min(g_{j,\mathrm{cap}}, |\gamma_{j,c}| + r_j)$, `enclose_verts` brackets each $\theta_k$ ($k = 0, 1, 2, 3$) on $[k\pi/2 - 1.25, k\pi/2 + 1.25]$ (since $|2(\alpha_1 + \alpha_2 + \alpha_3)| \le \pi + 2(\arcsin m_1 + \arcsin m_2) < 5 = 4 \cdot 1.25$, and explicitly checks $\Phi < 2\pi k$ at the left endpoint and $\Phi > 2\pi k$ at the right), performs $26$ bisections for each endpoint using strict monotonicity of $\Phi$ (Lemma 7.1), and checks $\theta_k \in [-2, 7]$. It returns empty if $\max(0, |\gamma_{j,c}| - r_j) > m_j$ ($j = 1, 2$). It bounds $\beta_k = 2/\Phi'(\theta_k) \in [0, 2/3]$ (Lemma 5.2(1)) using $(1 - m_j)/(1 + m_j) \le k_j \le (1 + m_j)/(1 - m_j)$ (refined directly from (20) when $|1 + \bar\gamma_3 e^{i\theta_k}| > 1/16$), runs two passes of $\sum_{k=0}^3 \beta_k = 2$, and, when $|e^{-i\theta_0} - e^{-i\theta_1}| > 1/8$, tightens $(\beta_0, \beta_1)$ from $s_1 = 2\gamma_1$ (Lemma 7.1) via $s_{01} = 2 - \beta_2 - \beta_3$, $w_{01} = 2\gamma_1 - \beta_2 e^{-i\theta_2} - \beta_3 e^{-i\theta_3}$, $\beta_0 = (w_{01} - s_{01} e^{-i\theta_1})/(e^{-i\theta_0} - e^{-i\theta_1})$, and $\beta_1 = (s_{01} e^{-i\theta_0} - w_{01})/(e^{-i\theta_0} - e^{-i\theta_1})$.

For angular distances, `ang_int_dist` takes the minimum of $\pi_{\mathrm{lo}}$ and the distances between $[a_0, a_1]$ and $[b_0, b_1] + 2\pi s$ for $s \in \{-2, -1, 0, 1, 2\}$; since both intervals lie in $[-2, 7]$, any $|s| \ge 3$ gives $|b + 2\pi s - a| \ge 6\pi - 9 > \pi$ (Step 0). Then `hankel_params` forms up to four cluster configurations with distance thresholds $\{5/32, 5/16, 1/2, 13/16\}$, bounding $b_\ell$ by $\min(\sum_{m \in I_\ell} \beta_{m,\mathrm{hi}}, 2 - \sum_{m \notin I_\ell} \beta_{m,\mathrm{lo}})$ and the Fejér bound of Lemma 7.2(1) (with $|s_1| \le 2 m_1$ and $|s_2| \le 2(m_1^2 + m_2)$), keeping configurations with all $b_\ell \le 250/256$.

In `contract_g12` (up to $12$ iterations), `af_taylor_schur6` computes affine-disk enclosures of $\tilde a_1, \dots, \tilde a_{n_{\max}}$ ($n_{\max} \in \{18, 32, 48, 64, 96\}$) via Lemma 8.3(1)–(3). For each truncation $n_t \ge 1$, it computes $\ell_{\mathrm{sq}} \le \sum_{j=2}^{n_t} |\tilde a_j|^2$ (returning empty if $\ell_{\mathrm{sq}} > \delta_{\mathrm{cap}}$); by Cauchy–Schwarz, $|\sum_{j=n_t+1}^\infty \tilde a_{j+k}\overline{\tilde a_j}| \le \sum_{j=n_t+1}^\infty |\tilde a_j|^2 \le \delta_{\mathrm{cap}} - \ell_{\mathrm{sq}}$, which is combined with (23) to bound the tail $t_k$ ($k = 1, 2$). Writing $\delta\gamma_m = \gamma_m - \gamma_{m,c} = r_m \varepsilon_m = u_m + i v_m$ ($m = 1, 2$), the identity $a_{2m-2}\varepsilon_m + a_{2m-1}\bar\varepsilon_m = \frac{a_{2m-2} + a_{2m-1}}{r_m} u_m + i\frac{a_{2m-2} - a_{2m-1}}{r_m} v_m$ rewrites $q_1 = q_2 = 0$ as $J(u_1, v_1, u_2, v_2)^T = -(q_{1,c}, q_{2,c}) - (\rho_1, \rho_2)$ with $|\rho_k| \le q_{k,r} + t_k + |a_{k,4}| + |a_{k,5}|$. Applying `inv4_certified` and `mat2_op_norm_up` (Lemma 8.3(4)) yields new enclosing disks $\overline{B_{r_m'}(\gamma_{m,c}')}$; if either is disjoint from $\overline{B_{r_m}(\gamma_{m,c})}$, the tile is certified empty (`kind = 0`).

Next, `compute_box_data` computes $q_0 \in [1, 1 + \delta_{\mathrm{cap}}]$, $R = \sqrt{4/(3 q_0)}$, $c_3 R = 6 q_3$, $c_3$, $L_1$, and affine-disk series for $S, S_{\mathrm{rem}}, Q_P, Q_{\mathrm{rem}}$ up to $K_q \in \{52, 80\}$ (clamping any coefficient whose error exceeds its Lemma 7.2(2) or Lemma 8.1(2) bound to a centered zero disk of that radius). It merges at most one close prevertex pair (distance $< 5/16$ and either $\beta$-width $> 0.05$) into a single cluster using Lemma 8.2(2), precomputes $20$ exact angles $d$ ($16$ uniform plus the $4$ vertex-interval midpoints) with certified upper bounds on $S_1(d)$ and $S_2(d)$ (Lemma 9.4(4)), and builds depth-$7$ dyadic segment trees ($255$ nodes) for $I_0$ and $I_3$, storing (30) and mean-value-tightened cross products of $g'$, $-g$, and $g''$ against each fixed vertex vector $g(\theta_k)$ (using $g''$, $-g'$, and $g'''$ from Lemma 9.2(3)).

### 10.3. Step B: evaluation, filters, and $L_2$ exclusion

Polynomials are evaluated at an exact point $z_*$ by `horner_step` and `horner_step_s`: given a disk $\overline{B_{p_r}(p)}$, enclosing $p z_* + c$ in $[r_\ell, r_h] \times [i_\ell, i_h]$ and setting the new center to $(r_\ell, i_\ell)$ and new radius to $p_r |z_*| + (r_h - r_\ell) + (i_h - i_\ell)$ avoids rectangular wrapping (using $|dx + i dy| \le dx + dy$ for $dx, dy \ge 0$). On a polar box $[\rho_\ell, \rho_h] \times [\phi_0, \phi_1]$ with midpoint $\phi_m$, `taylor_f_fp` encloses $\tilde f(\zeta) e^{-i\phi_m}$ (and optionally $\tilde f'(\zeta)$) via Lemma 8.3(5) (taking the tighter of orders $2$ and $4$ for the center polynomial, plus the tail $C_{n+1}\rho^{n+1}/((n+1)(1-\rho))$). For $\rho > s_c$ ($s_c \in \{13/16, 7/8, 29/32\}$), `enclose_f_at_rho` and `enclose_f_fp_box` integrate radially via $\tilde f(\rho e^{i\phi}) e^{-i\phi_m} = \tilde f(s_c e^{i\phi}) e^{-i\phi_m} + e^{i(\phi - \phi_m)} \int_{s_c}^\rho \tilde f'(s e^{i\phi})\,ds$, using `log_1_minus_polar` (Lemma 8.2(1), with mean-value tightening of $\arg(1 - s e^{id})$), cluster merging and the four-term identity (Lemma 8.2(2)), and the vanishing-kite integral bound (27) (Lemma 8.2(4)). When enclosing $f'(a)$, `sc_fp_polar` enables the vanishing-kite bound (26) (Lemma 8.2(3)), which requires $|f(a)| \le 1$; this holds in both `verify_ring_direct` (where we test $|f(a)| = r_{\mathrm{cut}} \le 1$) and `verify_stepb_box` (where $|f(a)| = r_0 < 1$).

For $r_{\mathrm{hi}} \le 3/4$, `verify_ring_direct` applies Lemma 8.1(3) at $r_{\mathrm{cut}} \in \{1, 31/32, 15/16, 7/8\}$ to either close the tile immediately (`ring_g3`, when $r_{\mathrm{cut}} = 1$) or raise the tile's lower bound $r_{0,\min,\mathrm{box}}$ on $r_0$.

For the remaining search, `make_init_rp` covers $[\frac{17}{32}, 1] \times [0, 2\pi] \times [0, 2\pi]$ by $4 \times 16 \times 8 = 512$ initial $(\rho, \phi, \gamma)$ boxes ($\rho$-edges $\{17/32, 23/32, 27/32, 15/16, 1\}$, outward-rounded $\phi$ and $\gamma$ endpoints). With `MAX_RP_DEP = 14` and `MAX_G_DEP = 7`, each $(\rho, \phi, \gamma)$ box is assigned the exact `uint64_t` weight $2^{14 - d_{\rho\phi}} \cdot 2^{7 - d_\gamma}$, with initial total $512 \cdot 2^{21} = 2^{30}$. Every bisection splits at `Iv::mid()` (preserving both coverage and total weight), and every call to `verify_stepb_box` checks `vol_closed + rp_vec_vol(out_rp) == vol_in` (aside from the immediate exit when $|c_3| \ge 1$ is certified, excluding the entire tile by Lemma 2.1). Unclosed boxes in `out_rp` are either processed once more on the same tile at slightly larger depth (when few remain) or passed identically to both children when the $(r, s)$ tile splits, together with the certified $r_{0,\min,\mathrm{box}}$ and $(\gamma_1, \gamma_2)$ disks.

On each $(\rho, \phi)$ box and surviving $\gamma$ bin, `verify_stepb_box` applies the following certified exclusions (in every case, floating-point hints such as polygon clipping, Farkas index selection, KKT proposals $(x_0, t_1, t_2)$, Newton seeds $w_*$, approximate inverses $R_0$, the ring index, and the split vector $u_{\mathrm{dir}}$ are uncertified proposals checked afterwards in interval arithmetic):
1. *Radius and Schwarz–Pick*: prunes via starlikeness (Lemma 7.1) if $|f(\rho_\ell e^{i\phi})| > 1$, $|f(s_{\mathrm{try}} e^{i\phi})| > 1$ for some $s_{\mathrm{try}} < \rho_\ell$, or $|f(\rho_h e^{i\phi})| < r_{0,\min,\mathrm{box}}$; restricts $r_0$ to $[r_{0,\mathrm{lo}}, r_{0,\mathrm{hi}}] \subset [r_{0,\min,\mathrm{box}}, 1]$; and applies Lemma 8.1(4).
2. *Interior-ring Julia, direct $g$, direct $F$, and Makar-Limanov*: `init_julia_ring` precomputes $f(a_1)$ and $F_Q(f(a_1))$ at fixed points $a_1 = s_1 e^{i\phi_k}$ ($s_1 \in \{1/2, 5/8, 23/32\}$, $64$ angles) and, whenever $|f(a_1)| < r_{0,\mathrm{lo}}$, applies Lemma 4.2(1) to $\zeta = f(a_1)/z_0 \in \mathbb{D}$ (pruning if $|h(\zeta)| \ge 1$ and otherwise bounding $\kappa \ge \phi_J(|h(\zeta)|, s_f)/\phi_J(|\zeta|, s_\zeta)$ using the monotonicity of the two terms of $\phi_J$). `enclose_Q_disk` (order-$4$ center Taylor, order-$2$ affine Taylor, Lemma 8.1(1)–(2)) encloses $g(z_0)$ uniformly up to $\rho_h = 1$, feeding $|g(z_0)| < 1$, Lemma 8.1(4), the integrated Julia bound on $m(\kappa)$ (Lemma 4.2(3)), and the contact rule of Lemma 4.3 (including the $x < 0$ sign, magnitude, and $m(\kappa) > (1 - \operatorname{Re} w_g)/(2 y^2)$ bounds, using $y^2 = 1 - x^2 \le 1 - x_{\mathrm{hi}}^2$). Lower bounds on $m(\kappa)$ are converted to lower bounds on $\kappa$ by `kappa_from_m_lo` against `G.m_grid[j]`, a $512$-panel certified upper bound on $m(j/128)$ ($0 \le j \le 256$, using that $t^2$ is increasing and $\frac{k(1-t)}{1+t+k(1-t)}$ is decreasing on $[0, 1]$). `enclose_S_disk` (order-$5$ center Taylor, order-$2$ affine Taylor, Lemma 8.1(1)–(2)) prunes $|F_Q(z_0)| \le 1$, $|F_Q(z_0) - M c| > 0$, and enforces $\bar c z_0 F_Q'(z_0) = \kappa M > 0$. Combining with (11) gives $\kappa_{\min}$, and `ml_kappa_max` scans $[0, 2]$ downward over the $256$ bins (plus $6$ bisections in the highest surviving bin), ruling out a subinterval $[k_0, k_1]$ whenever $9(M r_0)^2(2 + k_0)^2 > 36$ and $2 U_{\mathrm{lb}}(x)(|s|^2 - 36)$ exceeds the right-hand side of (12) at both endpoints of $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ (using (13) with the `G.m_grid` upper bound on $m(\kappa)$ and affinity in $x$).
3. *Vertex Farkas and $u$-trimming*: with $u = \kappa M \in [\kappa_{\min}, M_{\mathrm{hi}}\kappa_{\max}]$, `check_p8_box` keeps every vertex $k$ with $|1 - \rho e^{i(\phi - \theta_k)}| > 1/16$, intersects $L_{1,0}^{(0)}$ with its common-denominator form $2(e^{i\alpha} - M r_0 e^{i\theta_{z_0}})/(3 R r_0^2)$, and intersects each $r_{k,0}$ with the single-constraint grouped form of (31). It runs $3$-vector Cramer–Farkas (Lemma 9.2(1),(4)) with `trim_u_neg`, which uses $s_0 + s_1 u \le s_{0,\mathrm{hi}} + s_{1,\mathrm{hi}} u$ ($u \ge 0$) and explicitly checks $s_{0,\mathrm{hi}} + s_{1,\mathrm{hi}} u_c < 0$ before tightening $u_\ell$ or $u_h$.
4. *Four-side Herglotz–Poisson and root-moment exclusion (`check_herglotz`, Lemma 9.4)*: `build_rp_pre` checks $|\Phi_a|/\rho \le 1$ (Lemma 9.1(1)), checks the $H_8(a)$ lower bound (when $\rho_h < 1$), computes $C_{\mathrm{hi}}, C_{\mathrm{lo}}$ at $z \in \{1/2, 3/8, 1/4, 5/8, 9/16, 3/4\}$ across $n_r \in \{1, 2, 4\}$ $\rho$-subintervals (tightening with $\lambda \in \{1/32, 1/16, 1/8, 1/4, 1/2\}$ when $\rho_b < 255/256$), tightens $S_1(\phi)$ with $\lambda \in \{1/16, 1/8, 1/4, 1/2, 1\}$ (when $\rho_h < 255/256$), and stores every direction among $d = \phi$ and the $20$ precomputed angles with certified $D_a > |h|$ and $\det Q_d > 0$. In `check_herglotz`, the constant terms of $G_r$ and $C_{\mathrm{hi}} G_r - z G_r'$ are intersected with the grouped form in $\beta := \alpha - \phi = \beta_m + \delta\beta$: putting $q_L := \frac{2}{3R} e^{i\beta_m}$ and $q_V := \frac{2}{3 r_{f'}} e^{i(\beta_m - \theta_{f'})}$, we have $r_0^2(\ell_r \operatorname{Re} L_{1,0,r}^{(0)} - f_+ v_r) = \operatorname{Re}(e^{i\delta\beta}(\ell_r q_L - f_+ q_V)) - \frac{2 M r_0}{3R}\ell_r \cos(\theta_{z_0} - \phi)$ and $r_0^2(\ell_i \operatorname{Im} L_{1,0,r}^{(0)} - f_- v_i) = \operatorname{Im}(e^{i\delta\beta}(\ell_i q_L - f_- q_V)) - \frac{2 M r_0}{3R}\ell_i \sin(\theta_{z_0} - \phi)$. On each $u$-subinterval (with optional bisection), it applies the quadratic certificate of Lemma 9.4(3) to $q_d$ (optionally grouping $2 t_1 r_{i_1} + 2 t_2 r_{i_2} + L_{1,0} \cdot (e^{-id} x_0)$ via (31) with exact weight $w_3 = 1$, so $\delta w_3 = 0$) and to $(C_{\mathrm{hi}} G_r - z G_r') \cdot G_r$; if needed, it intersects the SPD $m_1$ ellipse coordinate boxes and isotropic disks and runs `check_m12_box_rec` (1D interval bound propagation `clip_box_hp` against $g_k \cdot L_2 \le r_{u,k}$, followed by `m12_excludes` testing the direct and cleared-denominator $m_1, m_2$ bounds of Lemmas 9.1(2) and 9.4(4)); and when some $C_{\mathrm{hi}} < 0.45$, it applies `copos3_pos` (Lemma 9.4(3)) on a vertex-only triangle enclosure (Lemma 9.2(2)) for both $C_{\mathrm{hi}}$ and (for $z \ge 9/16$) $C_{\mathrm{lo}}$.
5. *Side-minimum exclusion (`check_side_min`, Lemma 9.2)*: traverses the dyadic tree of $I_0$ (and, when needed, $I_3$). A segment is excluded if every $t_*$ in it with $\Psi(t_*) < 0$, $\Psi'(t_*) = 0$, $\Psi''(t_*) \ge 0$ is ruled out by triangle-vertex sign checks, Cramer pairs with free-sign weight on $g'(t)$ and `trim_u_neg`, a two-branch case split when $c_q = g' \times g_q$ straddles $0$ (ruling out both $c_q \in [0, c_{q,\mathrm{hi}}]$ and $-c_q \in [0, -c_{q,\mathrm{lo}}]$ on the full current $[u_\ell, u_h]$), bounded-residual triples, or $3$-inequality Cramer triples, optionally appending $\psi'$ half-planes from Lemma 9.1(1).
6. *Midpoint-homotopy contour (Lemma 9.3) and $m_2$ split*: on the exact dyadic disks $(c_f, r_f) \in \{(1/2, 29/64), (13/32, 1/2), (11/32, 29/64)\}$ (each checked to satisfy $c_f + r_f < 1$), `check_p8_convex` takes the midpoint tuple $\xi_0 \in \mathcal{B}$, verifies $z_* \in D_z$, and solves $Q(z_*; L_2^*, \xi_0) = 0$ via `solve_l2_at_w` (requiring $|A|^2 - |B|^2 > 0$). It covers $\partial D_z$ by adaptive dyadic arcs (from $16$ up to $16 \cdot 2^6 = 1024$); each arc is certified by one of five tests: (a) dividing (32) by $(1 - z)^2$ and bounding $|\mathcal{C}(z)/(1 - z)^2|$ below from the second line of (33); (b) $|\mathcal{C}(z)| \ge r_\mu \omega (1 - \rho^2 |z|^2)$; (c) direct lower bound on $|\mathcal{C}(z)|$ from the first line of (33); (d) a separating line (`sep4_from_zero`) proving $0$ lies strictly outside the convex hull of the four values of $Q$ (or $Q/((1 - z)^2(1 - \rho^2 z)^2)$) at the three triangle vertices $v_1, v_2, v_3$ enclosing $K$ and at $L_2^*$ (or, without a triangle, a direct modulus/box bound over $K \cup \{L_2^*\}$); or (e) when $|A_r| > |B_r|$, solving for $L_w(\xi) = L_{w,0} + L_{w,1} u$ and checking either (for some constraint $k$) both $r_k - L_w \cdot g_k < 0$ and $(L_w - L_2^*) \cdot g_k > 0$ (the second gives $L_w(\xi) \ne L_2^*$ on segment (i) for any fixed $g_k$ in its box, and both together give $L_w(\xi_1) \cdot g_k > \max(L_2 \cdot g_k, L_2^* \cdot g_k)$ on segment (ii)), or $|\Lambda_u(L_w)| > B_{a,\mathrm{eff}} := \max(R_\psi, \sup_{u \in u_{\mathrm{iv}}} |\Lambda_u(L_2^*)|)$ for the real-affine map $\Lambda_u(L) := p_{0,0}(\xi_1) + p_{0,1}(\xi_1) u + A(a_1) L + B(a_1)\bar L$ (on segment (i), setting $u = u(\xi) \in u_{\mathrm{iv}}$ gives $|\Lambda_u(L_2^*)| \le B_{a,\mathrm{eff}} < |\Lambda_u(L_w(\xi))|$, so $L_w(\xi) \ne L_2^*$; on segment (ii), setting $u = u_1$, $|\Lambda_{u_1}(L_2)| \le R_\psi \le B_{a,\mathrm{eff}}$ and $|\Lambda_{u_1}(L_2^*)| \le B_{a,\mathrm{eff}}$, so convexity of $L \mapsto |\Lambda_{u_1}(L)|$ gives $L_w(\xi_1) \notin [L_2^*, L_2]$). Finally, at highest effort, `verify_stepb_box` may split $u$ into $2$ or $4$ contiguous subintervals, and `check_p8_box` may split $\mathbb{C}$ along an exact vector $u_{\mathrm{dir}}$ and $\tau \in \{1/16, 3/32\}$ into $\{L_2 \cdot u_{\mathrm{dir}} \le \tau\}$ (excluded by `check_m2_region` using (29)) and $\{L_2 \cdot (-u_{\mathrm{dir}}) \le -\tau\}$ (excluded by `check_p8_convex`).

### 10.4. Verified output and completion of the proof

Running
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py --threads 2 --prec 256
```
(with `nice -n 10` and `--dump-leaves` on a shared x86-64 Linux host, Python 3.13.18, `python-flint` 0.9.0, `g++` 15.2.0) exited with status `0`, empty stderr, and the following verbatim output (saved in `check_output.txt`):
```text
Config: prec=256 threads=2 opt=-O2 python-flint=0.9.0
Step 0 OK: dual_leaves=39 hp0_lb=0.071234 min_h_lb=0.00000503 R2_lb=1.2730208100 delta_ub=0.0473774843 g2_ub=0.1492756666 fa_ub=0.69718041 kappa_min_p0=198.8442 kappa_min_p1=498.6861 kappa_min_p2=72.7475
Headers OK: PI, LN2, 5 Taylor remainders, 0 libm transcendentals, 251+251 Gamma entries
Compile OK
Core OK: leaves=4276 empty_g3=0 ring_g3=16 max_dr=9 max_ds=9 step_a=8424 rp_nodes=6123455 g_nodes=41546125 r_prune=260086 sp=255102 f_prune=241527 f_gprune=4039909 ml=3824490 farkas=312857 h8=7085419 side=4317725 contour=40440 m2=4265 max_g1_ub=0x1.d9545c76643e7p-8 max_g2_ub=0x1.cccb9cde86ebep-7
Schur caps OK: max_g1_ub <= 0.00722244 max_g2_ub <= 0.01406236
Partition OK: 4276 disjoint dyadic leaves, exact area = 1 (grid 2^9 x 2^9), sha256=bf1b673790b5e2e53d50624eadfde1d6e8e12f646aefbd5e961eb5d07a83ca2e
Elapsed: 2229.153s
VERIFIED
```
Resource usage measured by `time -v` was `37:09.50` wall, `4162.09s` user, `24.58s` system, and `345,976` KiB peak RSS (dominated by `g++` compilation; standalone `verify_core` used `6,548`–`7,764` KiB RSS on the eight single-thread root tiles below). All `4276` leaves had `kind = 1` (none empty; `16` closed by `verify_ring_direct` at $r_{\mathrm{cut}} = 1$), with maximum depth $(d_r, d_s) = (9, 9)$ (`24` leaves at $(9, 9)$) and `step_a = 8424 = 2 * 4276 - 128`.

Independent consistency checks (not part of the proof itself) confirmed: (i) `--step0-only` without `-O` at `--prec` `64`, `128`, and `512` produced identical `Step 0 OK` and `Headers OK` lines (and identical rounded `Schur caps OK` bounds `0.00722244` and `0.01406236`); (ii) single-thread `--single` reruns on eight of the `128` root tiles (`4 0 3 0`, `4 4 3 4`, `4 8 3 4`, `4 10 3 4`, `4 12 3 4`, `4 14 3 7`, `4 15 3 0`, and `4 15 3 7`, including the square, vanishing-kite, and colliding-trapezoid corners) matched their contiguous slices of the `2`-thread leaf dump byte-for-byte (`631/4276` leaves), with all `128` root tiles appearing in canonical order (a full `128`-tile single-thread rerun was not performed); (iii) `-O0`, `-O2`, `-O3`, and `-O2 -fsanitize=address,undefined` (with `halt_on_error=1` and `detect_leaks=1`) produced byte-identical stdout and empty stderr on five representative tiles (`5 0 0 0`, `7 64 7 64`, `7 102 7 64`, `8 255 8 0`, `9 511 9 511`), and `-O2` matched `-O3` on `6 63 6 0`, `5 27 5 16`, and `5 31 5 0`; (iv) the compiled `-O2` binary contained zero forbidden `libm` transcendental symbols, zero FMA or x87 instructions, and zero `_GLOBAL__sub_I_` constructors, and all non-dyadic decimal literals in `iv.hpp` and `verify_core.cpp` are strictly uncertified hints or branching thresholds; (v) an external cross-check passed `597` `iv.hpp` queries against `512`-bit Arb (maximum scaled width `2.778e-09`), `21` symbolic/`mpmath` analytic identity checks (including `4` valid `8`-root-on-$S^1$ polynomials of the form (15)), `6` admissible quadrilaterals, and `4` sample boxes against an independent `python-flint` Step A prototype; and (vi) `34/34` CLI, partition, and mutation negative tests passed (including `FE_TONEAREST`, dropped-box volume conservation, square ring threshold `0.5`, disabled `check_p8_box`, dropped vertex-sign constraints, and relaxed `r_0` cutoff `1.5` without the $r_0 < 1$ filters).

We now complete the proof of Theorem 1.1.

*Proof.* Let $\Omega$ be admissible. If $\Omega = T_c$ ($c = e^{i\alpha} \in S^1$) is an extremal triangle, then $\mathbb{D} \subset T_c$ by Lemma 2.1, $P(z) = c z^3$, $F \equiv c$, $|F(z)| = 1$ on $\mathbb{D}$, $|P'(z)| = 3|z|^2$, $|\nabla u(z) + \frac{1}{2}z| = \frac{1}{4}|z|^2$, $K(r) = r^2/4$ for all $0 < r < 1$, and $\sum_{n=3}^\infty n^2 |c_n|^2 = 9|c|^2 = 9$.

Assume now that $\Omega$ is not an extremal triangle. By Lemma 2.1, $\overline{\mathbb{D}} \subset \Omega$ (so $P$ and $F$ are holomorphic on an open neighborhood of $\overline{\mathbb{D}}$) and $|F(0)| = |c_3| < 1$. Suppose for contradiction that $|F(z_1)| > 1$ for some $z_1 \in \mathbb{D}$. Lemma 4.1 produces $m \ge 30$, $r_0 \in (\frac{23}{32}, 1)$, $M$ satisfying (10), a nontriangle polygon $Q \in \mathcal{P}_m$, and $z_0$ with $|z_0| = r_0$ and $|F_Q(z_0)| = M = M_m(r_0)$. By Lemmas 3.1, 4.2, 5.2, 6.1, and 7.1, after a rotation and possibly a reflection, $Q$ is a convex quadrilateral whose Schur parameters $(\gamma_1, \gamma_2, \gamma_3) \in \mathbb{D}^3$ satisfy $|\gamma_1| \le \frac{474}{10000}$, $|\gamma_2| < \frac{1495}{10000}$, and $w = -\gamma_3 = r e^{i(\pi/4)s}$ for some $(r, s) \in [0, 1) \times [0, 1]$, with $a = f^{-1}(z_0) = \rho e^{i\phi}$ ($\rho \in (\frac{17}{32}, 1)$, $\phi \in [0, 2\pi]$), $F_Q(z_0) = M e^{i\gamma}$ ($\gamma \in [0, 2\pi]$), $\kappa \in (0, 2)$, and a multiplier $L_2 \in \mathbb{C} \setminus \{0\}$ satisfying Lemmas 5.2, 6.1, and 9.1–9.4. The certified run of `verify.py` partitions $[0, 1]^2$ into disjoint dyadic leaves and excludes every such tuple on the leaf containing $(r, s)$, a contradiction.

Thus $|F(z)| \le 1$ for all $z \in \mathbb{D}$. Since $|F(0)| < 1$, the maximum modulus principle gives $|F(z)| < 1$ for every $z \in \mathbb{D}$, and continuity on $\overline{\mathbb{D}} \subset \Omega$ gives $|F(z)| \le 1$ for every $z \in \overline{\mathbb{D}}$. For each $0 < r < 1$, continuity of $|F(r e^{i\theta})| < 1$ on $[0, 2\pi]$ and (4) yield $K(r) < r^2/4$. Because $F$ is holomorphic on a neighborhood of $\overline{\mathbb{D}}$, its Taylor series (3) converges uniformly on $S^1$, so Parseval's identity (equivalently, monotone convergence in (4) as $r \uparrow 1$) gives
$$
\frac{1}{9}\sum_{n=3}^{\infty} n^2 |c_n|^2 = \frac{1}{2\pi} \int_0^{2\pi} |F(e^{i\theta})|^2 \, d\theta \le 1.
$$
Suppose for contradiction that $\sum_{n=3}^\infty n^2 |c_n|^2 = 9$. Since $|F| \le 1$ is continuous on $S^1$, we have $|F(z)| = 1$ for every $z \in S^1$. Then $z \mapsto z^3 F(z)$ is holomorphic on a neighborhood of $\overline{\mathbb{D}}$, maps $S^1$ into $S^1$, and vanishes to order at least $3$ at $0$; by the argument principle its winding number about $0$ on $S^1$ is at least $3$, so there exists $z_0 \in S^1$ with $z_0^3 F(z_0) = -1$. Applying Lemma 4.2 at $z_0$ with $r_0 = 1$, $M = 1 = \max_{|z| \le 1} |F(z)|$, $c = F(z_0)$, $\zeta_0 = -1$, and $x = -1$ gives $\kappa > 0$. Since $z_0 \in \overline{\mathbb{D}} \subset \Omega$, we have $U(z_0) > 0$, so (12) yields
$$
0 < 2 U(z_0)\bigl(9(2 + \kappa)^2 - 36\bigr) \le 54 \cdot 9 + 27(2 + \kappa)(-9) = -243\kappa < 0,
$$
a contradiction. Therefore $\sum_{n=3}^\infty n^2 |c_n|^2 < 9$. $\square$

---

## 11. Relation to earlier work

Problem PC-90356 (Physics Commons issue [#3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284)) was posed by Zhang and Cui together with the supporting note [1], which proved $K(r) \le r^2/4$ for $0 < r \le 161/200$ (strictly for nontriangles), $|c_3| \le 1$, and $|g(z)| \le 1$ on $\Omega$, and left $161/200 < r < 1$ open. Three accepted partial results subsequently addressed restricted classes of harmonic remainders over the full range $0 < r < 1$:
- Zhang and Cui [2] (issue #3381) established the one-sided contact rule $\operatorname{Re}(z P'(z) - 3 P(z)) > 0$ at $|F(z)| = 1$ ($0 < |z| \le 1$) and deduced $\sum_{n \ge 3} n^2 |c_n|^2 \le 9$ for supports in one nonzero residue class (where they also proved $|F| \le 1$ on $\mathbb{D}$), under a sector condition, and for at most two nonzero harmonics.
- Titov [3] (issue #3624) extended the full-radius bound to at most three nonzero harmonics (only the issue text of #3624 was opened; its linked proof file was not opened, and [3] is not used in our proof).
- Titov [4] (issue #4564) proved $\sum_{n \ge 4} n^2 |c_n|^2 < 452/53 < 9$ whenever $c_3 = 0$ (not used in our proof).

**What is borrowed and what is new.** From [1, Sections 3–5] we borrow the rotating-triangle comparison and complex-zero exclusion (Lemma 2.1), the proofs of square-root concavity of $u$ and strict curvature of interior level sets (Lemma 2.2, parts 1–2), the normalization-preserving superlevel-set rescaling $\{u > t\} \mapsto (1 - 3t)^{-1/2}\{u > t\}$ (used in Lemmas 4.1 and 4.3), and the conformal-radius and boundary-moment relations (Lemma 3.1, part 2). From [2, Sections 2–3] we borrow the interior one-sided contact rule (Lemma 4.3), applied to a rescaled superlevel set. All borrowed results are reproved in full above so that the proof is self-contained (together with standard theorems: Perron's method, Carathéodory's theorem, the Schwarz–Christoffel formula, Brouwer's fixed-point theorem, the Jordan curve theorem, the maximum/minimum principles, Schwarz–Pick, and the argument principle). The classical Payne gradient bound (Lemma 2.2, part 3) and the Makar-Limanov determinant form (Lemma 2.2, part 4) are likewise proved directly.

The remaining parts of the proof are new to this work: strengthening the target to the pointwise bound $|F(z)| \le 1$ on $\mathbb{D}$ for unrestricted admissible convex domains; the polygonal approximation and first-crossing extremizer (Lemma 4.1); the integrated Julia/Makar-Limanov bound $\kappa < 2$ and strict-equality deduction (Lemma 4.2 and Section 10.4); the Fréchet Hadamard variation reducing any first-crossing maximizer to a convex quadrilateral ($k = 4$) with exact scaling and translation multipliers $l_0, L_1$ and two simple zeros of $P_8$ per open side (Lemmas 5.1–5.2); the corner-cutting Green's-function proof that $\Psi(\theta_j) > 0$ (Lemma 6.1); the Schur parametrization, $D_4$ reduction, Hankel–Abel and Fejér cluster tail bounds, vanishing-kite bounds, and affine-disk $(\gamma_1, \gamma_2)$ contraction (Lemmas 7.1–7.2 and 8.1–8.3); the $L_2$ exclusion suite combining $\psi'(a)$, root moments, grouped Cramer–Farkas side-minimum tests, rescaled midpoint-homotopy contours, and four-side Herglotz–Poisson and directional root-moment bounds (Lemmas 9.1–9.4); and the certified verifier `verify.py` / `verify_core.cpp`.

### References

1. Xinglang Zhang and Zhiqing Cui, *A sharp inner bound for nonlinear plasma focusing*, supporting note for Physics Commons PC-90356 (issue [#3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284)), 18 December 2026. https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md
2. Xinglang Zhang and Zhiqing Cui, *Contact with the triangular kick in a convex plasma cavity*, Physics Commons PC-90356 (issue [#3381](https://github.com/OpenRSI-Foundation/physics-commons/issues/3381)), 19 December 2026. https://github.com/DelicateNorman/pc-90356-contact/blob/937e02688e1c885ee3a3f15b5d3deb134f59c439/submission/proof.md
3. Denis Titov (`DTitovAI`), *[PC-90356] Solution: Sharp rms kick bound at all radii for three arbitrary harmonics*, Physics Commons issue [#3624](https://github.com/OpenRSI-Foundation/physics-commons/issues/3624), 19 December 2026 (accepted 20 December 2026; issue text only inspected, not used in proof). https://github.com/DTitovAI/physics-commons-research/tree/cab8444f9d5cbce532b04e1782966f60087264a4/pc-90356-three-harmonics
4. Denis Titov, *A square comparison for the nonlinear ring kick with vanishing cubic term*, Physics Commons PC-90356 (issue [#4564](https://github.com/OpenRSI-Foundation/physics-commons/issues/4564)), not used in proof. https://github.com/DTitovAI/physics-commons-research/blob/289f9cfef01cdd4aace8a0e32fc8a8c2cf05dd24/pc-90356-square-comparison/proof.md
