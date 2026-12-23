# No uniform sublinear cold-start acceleration for standard fixed-parameter Metropolized OBABO (PC-90699)

## 1. Main result and overview

We follow the definitions and notation of Bou-Rabee [1, Sections 1 and 7], [2, Section 2], and Physics Commons problem PC-90699 (issue #5618) [6]. For a smooth potential $U : \mathbb{R}^2 \to \mathbb{R}$ and Hamiltonian $H_U(x, v) := U(x) + \frac{1}{2}|v|^2$ on $\mathbb{R}^2 \times \mathbb{R}^2 \cong \mathbb{R}^4$ (with $|\cdot|$ the Euclidean norm and $\log$ the natural logarithm), let
$$\mu_U(dx, dv) := Z_U^{-1} e^{-H_U(x, v)}\,dx\,dv, \qquad Z_U := \int_{\mathbb{R}^2 \times \mathbb{R}^2} e^{-H_U(x, v)}\,dx\,dv,$$
be the invariant Gibbs probability measure. For $h > 0$ and $\gamma > 0$, set
$$r := e^{-\gamma h / 2} \in (0, 1), \qquad \rho := r^2 = e^{-\gamma h} \in (0, 1), \qquad \sigma := (1 - r^2)^{1/2} \in (0, 1),$$
and define the maps on $\mathbb{R}^4$:
$$O_{h/2}^\xi(x, v) := (x,\, r v + \sigma \xi), \qquad B_{h/2}(x, v) := \bigl(x,\, v - \tfrac{h}{2}\nabla U(x)\bigr), \qquad A_h(x, v) := (x + h v,\, v),$$
$$\Phi := B_{h/2} \circ A_h \circ B_{h/2}, \qquad S(x, v) := (x, -v), \qquad \Delta H_U(w) := H_U(\Phi(w)) - H_U(w).$$
Explicitly, for $w = (x, v)$, writing $(x', v') = \Phi(w)$ gives
$$x' = x + h v - \frac{h^2}{2}\nabla U(x), \qquad v' = v - \frac{h}{2}\bigl(\nabla U(x) + \nabla U(x')\bigr) = \frac{x' - x}{h} - \frac{h}{2}\nabla U(x'). \tag{1.1}$$
One step of standard Metropolized OBABO, with Markov transition kernel $M_{h, \gamma}^U$ on $\mathbb{R}^4$, maps $z \in \mathbb{R}^4$ to $z^+$ by drawing mutually independent $\xi^{(1)}, \xi^{(2)} \sim \mathcal{N}(0, I_2)$ and $\vartheta \sim \mathrm{Unif}(0, 1)$, setting $w := O_{h/2}^{\xi^{(1)}}(z)$, setting $w' := \Phi(w)$ if $\vartheta < \exp(-\Delta H_U(w))$ (accept) and $w' := S(w)$ otherwise (reject), and returning $z^+ := O_{h/2}^{\xi^{(2)}}(w')$. (The kernel $M_{h, \gamma}^U$ preserves $\mu_U$, as in [2, Lemma 2.3] with epoch length $E = 1$; our proof does not invoke invariance, as it bounds the total variation distance directly at every step $0 \le n \le N$.)

For $\kappa > 1$, let
$$\mathcal{U}_\kappa^2 := \bigl\{ U \in C^\infty(\mathbb{R}^2) : I_2 \preceq \nabla^2 U(x) \preceq \kappa I_2 \text{ for every } x \in \mathbb{R}^2 \bigr\},$$
where $\preceq$ is the Loewner order on real symmetric $2 \times 2$ matrices. A *fixed-parameter tuning rule* $\mathfrak{t}$ assigns $(h_{K, L, d}, \gamma_{K, L, d}) \in (0, \infty)^2$ to each triple $(K, L, d)$ with $0 < K < L$ and $d \ge 1$, independently of the potential, current state, iteration number, and realized noise; write $(h_\kappa, \gamma_\kappa) := \mathfrak{t}(1, \kappa, 2)$ and $M_\kappa^U := M_{h_\kappa, \gamma_\kappa}^U$. For Borel probability measures $\nu, \widetilde{\nu}$ on $\mathbb{R}^4$, write $\|\nu - \widetilde{\nu}\|_{\mathrm{TV}} := \sup_A |\nu(A) - \widetilde{\nu}(A)|$ (over Borel sets $A \subset \mathbb{R}^4$) and $W_2(\nu, \widetilde{\nu})$ for the Euclidean $2$-Wasserstein distance. For $z \in \mathbb{R}^4$ and $\varepsilon \in (0, 1)$, set
$$t_{\mathrm{mix}}(z, \varepsilon; M_{h, \gamma}^U, \mu_U) := \inf\bigl\{ n \ge 0 : \|\delta_z (M_{h, \gamma}^U)^n - \mu_U\|_{\mathrm{TV}} \le \varepsilon \bigr\}, \qquad \inf\emptyset := +\infty.$$

We resolve PC-90699 by proving the lower bound (option 1 of [6]) in full, for all $(h_\kappa, \gamma_\kappa) \in (0, \infty)^2$ without any stability restriction and without assuming uniqueness of the invariant law.

**Theorem 1.1 (Quantitative $\Omega(\kappa)$ cold-start lower bound).** *Set $\kappa_* := 10^8$ and $c_0 := 10^{-5}$. For every $\kappa \ge \kappa_*$ and every $(h, \gamma) \in (0, \infty)^2$, there exist a separable potential $U \in \mathcal{U}_\kappa^2$ of the form $U(x_1, x_2) = u(x_1) + \frac{1}{2} x_2^2$ (with $u(0) = u'(0) = 0$) and a sequence of deterministic initial states $(z_m)_{m \ge 1}$ in $\mathbb{R}^4$ with $\lim_{m \to \infty} W_2(\delta_{z_m}, \mu_U) = \infty$ such that, for every $m \ge 1$ and every integer $n$ satisfying*
$$0 \le n \le \bigl\lfloor c_0 \kappa \log\bigl(1 + W_2(\delta_{z_m}, \mu_U)\bigr) \bigr\rfloor,$$
*one has*
$$\bigl\|\delta_{z_m}(M_{h, \gamma}^U)^n - \mu_U\bigr\|_{\mathrm{TV}} \ge \frac{1}{2}. \tag{1.2}$$
*In particular, for every $\varepsilon \in (0, 1/2)$ and every $m \ge 1$,*
$$t_{\mathrm{mix}}(z_m, \varepsilon; M_{h, \gamma}^U, \mu_U) > c_0 \kappa \log\bigl(1 + W_2(\delta_{z_m}, \mu_U)\bigr). \tag{1.3}$$

**Corollary 1.2 (Resolution of PC-90699).** *For every fixed-parameter tuning rule $\mathfrak{t}$ (in particular, every rule such that $M_\kappa^U$ has unique invariant law $\mu_U$ for every $\kappa > 1$ and $U \in \mathcal{U}_\kappa^2$), every function $\tau : (1, \infty) \to (0, \infty)$ satisfying $\tau(\kappa) = o(\kappa)$ as $\kappa \to \infty$, every $C \ge 1$, $a, b \ge 0$, $c > 0$, and every $\kappa_0 > 1$, there exist $\kappa \ge \kappa_0$, $U \in \mathcal{U}_\kappa^2$, $z \in \mathbb{R}^4$, and $\varepsilon \in (0, 1/2)$ (specifically $\varepsilon = 1/4$) such that*
$$t_{\mathrm{mix}}(z, \varepsilon; M_\kappa^U, \mu_U) > \left\lceil \frac{\tau(\kappa)}{c} \log\left( \frac{C \kappa^a \bigl(1 + W_2(\delta_z, \mu_U)\bigr)^b}{\varepsilon} \right) \right\rceil. \tag{1.4}$$
*Moreover, denoting the right-hand side of (1.4) by $n_*$, one has*
$$\bigl\|\delta_z (M_\kappa^U)^{n_*} - \mu_U\bigr\|_{\mathrm{TV}} > C \kappa^a \bigl(1 + W_2(\delta_z, \mu_U)\bigr)^b \exp\left(-\frac{c n_*}{\tau(\kappa)}\right).$$
*Thus option 1 of [6] holds and option 2 of [6] is false.*

### Idea of the proof

For fixed $\kappa \ge 10^8$ and $(h, \gamma) \in (0, \infty)^2$, we work on a single event $\mathcal{G}_N$ of probability at least $3/4$ on which all $4N$ Gaussian noise coordinates are bounded by $B_N = \sqrt{2\log(64 N)}$ and all $N$ Metropolis uniforms lie in $[1/(8N), 1)$, and we take $R \to \infty$ with $N \asymp \kappa \log R$. We split $(0, \infty)^2$ into four regimes:

1. **Unstable step size ($h > 2/\sqrt{\kappa}$, Lemma 3.1(a)).** On $U(x) = \frac{\kappa}{2} x_1^2 + \frac{1}{2} x_2^2$ started at $(R, 0, 0, 0)$, the Verlet proposal overshoots to $|x_1'| > (1 + \delta_h/2) R$, giving $\Delta H_U = \Omega(R^2) \ge \log(8N)$. Every step is rejected on $\mathcal{G}_N$, so $X_n = (R, 0)$ for all $0 \le n \le N$.
2. **Boundary step size ($h = 2/\sqrt{\kappa}$, Lemma 3.1(b)).** On the same quadratic, the first-coordinate Verlet map is $(y, q) \mapsto (-y + h q, -q)$. Regardless of acceptance or rejection, $|v_1|$ stays $O(N B_N)$ and $|x_1|$ drops by at most $h |v_1|$ per step, so $|X_{n, 1}| \ge R - 2 h N^2 B_N \ge R^{1/2}$.
3. **Stable step size with moderate or large damping ($0 < h < 2/\sqrt{\kappa}$, $\gamma h \ge 10^{-3}$, Lemma 3.1(c)).** On $U(x) = \frac{1}{2}(x_1^2 + x_2^2)$ started at $(R, 0, 0, 0)$, the factor $\rho = e^{-\gamma h} \le 1 - 9 \cdot 10^{-4}$ keeps $|V_{n, 1}| \le 2000 h |X_{n, 1}|$ regardless of acceptance or rejection. Hence $|X_{n, 1}|$ shrinks by at most $1 - 2001 h^2 \ge 1 - 8004/\kappa$ per step, remaining at least $R^{1/2}$ for $N = \lfloor 2 c_0 \kappa \log R \rfloor$ steps.
4. **Stable step size with small damping ($0 < h < 2/\sqrt{\kappa}$, $0 < \gamma h < 10^{-3}$, Section 4).** On $U(x) = u(x_1) + \frac{1}{2} x_2^2$, the exact Verlet energy error in $x_1$ is the trapezoidal error $\int_{x_1}^{x_1'} (\frac{x_1 + x_1'}{2} - t) u''(t)\,dt$ plus $\frac{h^2}{8}(u'(x_1')^2 - u'(x_1)^2)$ (Lemma 2.1). We place narrow smooth curvature bumps (with $u'' \in [1, \kappa]$) on $[p_k - \delta_k, p_k]$ at a geometric sequence $p_k = \Lambda^k$, $\Lambda = (1 - \alpha)^{-1}$, $\alpha = 2 L h^2$, $L = 6.08$, so that $u'(p_k) = g_k = 2 p_k$ and $p_k - p_{k-1} = 6.08 h^2 g_k$ for all $k \ge 2$, with $u'' \equiv 1$ between bumps. When the particle arrives just to the right of $p_k$ with velocity near $-3.5 h g_k$, every leftward jump across the full bump has a strictly positive trapezoidal error dominating the gradient-squared drop and is rejected, while every rightward jump is also rejected. Velocity reversals and Ornstein–Uhlenbeck damping therefore trap the particle at $p_k$ until $|v_1|$ drops to $\approx \frac{1}{2} h g_k$, after which it creeps leftward through the narrow bump $[p_k - \delta_k, p_k]$ with $v_1$ pinned near $\pm \frac{1}{2} h g_k$ (if $v_1$ dips slightly below $+\frac{1}{2} h g_k$, a short leftward step is forced to accept and resets $v_1' = v_1 - h g_k$ slightly below $-\frac{1}{2} h g_k$). Upon leaving the bump with $v_1 \approx -\frac{1}{2} h g_k$, three forced-accept free-fall steps in the flat valley cover distances $\approx (1 + 2 + 3) h^2 g_k = 6 h^2 g_k$, landing in the trapping plateau $[p_{k-1} + 0.044 h^2 g_{k-1}, p_{k-1} + 0.12 h^2 g_{k-1}]$ with velocity near $-3.5 h g_{k-1}$. Because the trapping box resets the position and velocity to a narrow window at every bump, borderline steps near $\Delta H_U = 0$ may be either accepted or rejected without breaking the invariant, and the cell index decreases by at most $1$ per step. Since $\alpha < 50/\kappa$, $X_{n, 1}$ stays above $R^{1/2}$ for at least $2 c_0 \kappa \log R$ steps.

### How computation enters

The proof is purely analytic and does not rely on any computer-assisted step; every inequality can be checked by hand using elementary arithmetic. The accompanying script `verify.py` (using exact rational arithmetic in `fractions`, exact symbolic algebra in SymPy, and certified ball arithmetic in `python-flint`, with no floating-point literals, no `assert` statements, and no file I/O) independently checks the symbolic Verlet and energy-error identities, symplecticity and $S$-reversibility of $\Phi$, the passive-coordinate invariant norm, the bump normalization, every elementary inequality in Lemmas 2.2, 3.1, 4.1, and 4.2, and all eight state-transition inclusions of Proposition 4.3 (both in exact rational arithmetic and via certified interval enclosures), plus explicit concrete witness scales $R$ and $K$ in each regime.

---

## 2. Preliminaries: energy error, Gibbs bounds, and the good event

We record three elementary inequalities used below: for all $t > 0$, $e^{-t} > 1 - t$ and (integrating from $0$ to $t$) $e^{-t} \le 1 - t + t^2/2$; for all $t \in [0, 1/2]$, $1 - t \ge e^{-2t}$ (since $t \mapsto 1 - t - e^{-2t}$ is concave with value $0$ at $t = 0$ and $\frac{1}{2} - e^{-1} > 0$ at $t = 1/2$); and for all $t > 0$, $\log t \le t - 1 < t$.

**Lemma 2.1 (Velocity Verlet energy error and short-step bounds; cf. [2, Lemma 2.1]).** *Let $h > 0$.*

1. *For every $U \in C^2(\mathbb{R}^2)$ and $w = (x, v) \in \mathbb{R}^4$, writing $(x', v') = \Phi(w)$,*
   $$\Delta H_U(w) = U(x') - U(x) - \frac{1}{2}\langle x' - x,\, \nabla U(x) + \nabla U(x') \rangle + \frac{h^2}{8}\bigl(|\nabla U(x')|^2 - |\nabla U(x)|^2\bigr). \tag{2.1}$$
2. *If $U(x_1, x_2) = u(x_1) + \frac{1}{2} x_2^2$ with $u \in C^2(\mathbb{R})$, then $\Delta H_U(w) = \Delta_1(x_1, x_1') + \Delta_2(x_2, x_2')$, where for all $a, b \in \mathbb{R}$,*
   $$\Delta_1(a, b) := \int_a^b \left(\frac{a + b}{2} - t\right) u''(t)\,dt + \frac{h^2}{8}\bigl(u'(b)^2 - u'(a)^2\bigr), \qquad \Delta_2(a, b) := \frac{h^2}{8}(b^2 - a^2). \tag{2.2}$$
   *In particular, $\Delta_1(b, a) = -\Delta_1(a, b)$, and whenever $u''$ is constant on the closed interval between $a$ and $b$, one has $\Delta_1(a, b) = \frac{h^2}{8}(u'(b)^2 - u'(a)^2)$.*
3. *If $u \in C^2(\mathbb{R})$ satisfies $u'' \ge 0$ on $\mathbb{R}$, then for all $a \le b$,*
   $$\Delta_1(a, b) \ge \bigl(u'(b) - u'(a)\bigr)\left(\frac{h^2}{8}\bigl(u'(a) + u'(b)\bigr) - \frac{b - a}{2}\right). \tag{2.3}$$

*Proof.* For (1), put $v_{1/2} := v - \frac{h}{2}\nabla U(x)$, $g_0 := \nabla U(x)$, and $g_1 := \nabla U(x')$. By (1.1), $v = v_{1/2} + \frac{h}{2} g_0$, $v' = v_{1/2} - \frac{h}{2} g_1$, and $h v_{1/2} = x' - x$. Expanding the squares gives
$$\frac{1}{2}|v'|^2 - \frac{1}{2}|v|^2 = -\frac{h}{2}\langle v_{1/2}, g_0 + g_1 \rangle + \frac{h^2}{8}\bigl(|g_1|^2 - |g_0|^2\bigr) = -\frac{1}{2}\langle x' - x, g_0 + g_1 \rangle + \frac{h^2}{8}\bigl(|g_1|^2 - |g_0|^2\bigr).$$
Adding $U(x') - U(x)$ yields (2.1).

For (2), for any $f \in C^2(\mathbb{R})$ and $a, b \in \mathbb{R}$, integration by parts gives
$$f(b) - f(a) = \int_a^b f'(t)\,dt = \left[\left(t - \frac{a + b}{2}\right) f'(t)\right]_a^b - \int_a^b \left(t - \frac{a + b}{2}\right) f''(t)\,dt = \frac{b - a}{2}\bigl(f'(a) + f'(b)\bigr) + \int_a^b \left(\frac{a + b}{2} - t\right) f''(t)\,dt.$$
Since $\int_a^b (\frac{a + b}{2} - t)\,dt = 0$, the integral vanishes whenever $f''$ is constant between $a$ and $b$. Applying this to $f = u$ and to $f(t) = \frac{1}{2} t^2$ in (2.1) yields (2.2), and swapping $a$ and $b$ negates both terms of $\Delta_1(a, b)$.

For (3), if $a \le b$ and $t \in [a, b]$, then $\frac{a + b}{2} - t \ge -\frac{b - a}{2}$. Since $u''(t) \ge 0$,
$$\int_a^b \left(\frac{a + b}{2} - t\right) u''(t)\,dt \ge -\frac{b - a}{2}\int_a^b u''(t)\,dt = -\frac{b - a}{2}\bigl(u'(b) - u'(a)\bigr).$$
Adding $\frac{h^2}{8}(u'(b)^2 - u'(a)^2) = \frac{h^2}{8}(u'(b) - u'(a))(u'(a) + u'(b))$ gives (2.3). $\square$

Given $U \in \mathcal{U}_\kappa^2$, $(h, \gamma) \in (0, \infty)^2$, an initial state $z \in \mathbb{R}^4$, and an integer $N \ge 1$, we realize $N$ steps of $M_{h, \gamma}^U$ starting at $Z_0 = z$ on a probability space carrying mutually independent random variables $\xi_n^{(1)}, \xi_n^{(2)} \sim \mathcal{N}(0, I_2)$ and $\vartheta_n \sim \mathrm{Unif}(0, 1)$ ($1 \le n \le N$): for each $n = 1, \dots, N$,
$$W_n := O_{h/2}^{\xi_n^{(1)}}(Z_{n-1}), \qquad W_n' := \begin{cases} \Phi(W_n) & \text{if } \vartheta_n < e^{-\Delta H_U(W_n)}, \\ S(W_n) & \text{otherwise}, \end{cases} \qquad Z_n := O_{h/2}^{\xi_n^{(2)}}(W_n').$$
Then $Z_n$ has law $\delta_z (M_{h, \gamma}^U)^n$ for every $0 \le n \le N$. Write $Z_n = (X_n, V_n)$, $W_n = (X_{n-1}, V_n^{(a)})$, $\Phi(W_n) = (X_n^{\mathrm{prop}}, V_n^{\mathrm{prop}})$, and $W_n' = (X_n, V_n')$ (since $O_{h/2}$ leaves position unchanged), with coordinate subscripts $i \in \{1, 2\}$. Define
$$B_N := \sqrt{2 \log(64 N)}, \qquad \Theta_N := \log(8 N),$$
and the measurable event
$$\mathcal{G}_N := \left\{ \max_{1 \le n \le N} \max_{j \in \{1, 2\}} \max_{i \in \{1, 2\}} \bigl|\xi_{n, i}^{(j)}\bigr| \le B_N \right\} \cap \left\{ \frac{1}{8 N} \le \vartheta_n < 1 \;\text{ for all } 1 \le n \le N \right\}. \tag{2.4}$$

**Lemma 2.2 (Gibbs bounds, good event, and passive coordinate).** *Let $\kappa > 1$, and let $U(x_1, x_2) = u(x_1) + \frac{1}{2} x_2^2$ where $u \in C^\infty(\mathbb{R})$ satisfies $u(0) = u'(0) = 0$ and $1 \le u''(t) \le \kappa$ for all $t \in \mathbb{R}$.*

1. *$U \in \mathcal{U}_\kappa^2$, and for $Z = (Y_1, Y_2, Q_1, Q_2) \sim \mu_U$ we have $\mathbb{E}_{\mu_U}[Y_1^2] \le \sqrt{\kappa}$ and $\mathbb{E}_{\mu_U}[|Z|^2] \le \sqrt{\kappa} + 3$. For every $R \ge \max(16, 4\sqrt{\kappa})$, we have $\mu_U(\{|Y_1| \ge R^{1/2}\}) \le \frac{1}{4}$; if in addition $z \in \mathbb{R}^4$ satisfies $R \le |z| \le 2 R$, then*
   $$W_2(\delta_z, \mu_U) \ge \frac{R}{2} \qquad \text{and} \qquad \log\bigl(1 + W_2(\delta_z, \mu_U)\bigr) \le 2 \log R.$$
2. *For every integer $N \ge 1$, $\mathbb{P}(\mathcal{G}_N) \ge \frac{3}{4}$. On $\mathcal{G}_N$, for each $1 \le n \le N$, step $n$ is rejected whenever $\Delta H_U(W_n) \ge \Theta_N$, and accepted whenever $\Delta H_U(W_n) \le 0$. Moreover, if $R \ge \max(16, 4\sqrt{\kappa})$ and $|X_{n, 1}| \ge R^{1/2}$ holds on $\mathcal{G}_N$ for some $n \in \{0, \dots, N\}$, then $\|\delta_z (M_{h, \gamma}^U)^n - \mu_U\|_{\mathrm{TV}} \ge \frac{1}{2}$.*
3. *Suppose $0 < h \le 1$ and $z$ satisfies $X_{0, 2} = V_{0, 2} = 0$. Then on $\mathcal{G}_N$, for every $1 \le n \le N$,*
   $$\bigl|\Delta_2(X_{n-1, 2}, X_{n, 2}^{\mathrm{prop}})\bigr| \le 2 N^2 B_N^2.$$

*Proof.* For (1), $\nabla^2 U(x) = \operatorname{diag}(u''(x_1), 1)$, whose eigenvalues lie in $[1, \kappa]$, so $U \in \mathcal{U}_\kappa^2$. Integrating $1 \le u'' \le \kappa$ twice from $0$ yields $\frac{1}{2} t^2 \le u(t) \le \frac{\kappa}{2} t^2$ for all $t \in \mathbb{R}$. Under $\mu_U$, the four coordinates are independent, with $Y_2, Q_1, Q_2 \sim \mathcal{N}(0, 1)$ and $Y_1$ having density $Z_u^{-1} e^{-u(t)}$, where $Z_u = \int_{\mathbb{R}} e^{-u(t)}\,dt \ge \int_{\mathbb{R}} e^{-\kappa t^2/2}\,dt = \sqrt{2\pi/\kappa}$. Since $\int_{\mathbb{R}} t^2 e^{-u(t)}\,dt \le \int_{\mathbb{R}} t^2 e^{-t^2/2}\,dt = \sqrt{2\pi}$, we get $\mathbb{E}_{\mu_U}[Y_1^2] \le \sqrt{\kappa}$ and $\mathbb{E}_{\mu_U}[|Z|^2] \le \sqrt{\kappa} + 3$. For $R \ge \max(16, 4\sqrt{\kappa})$, Markov's inequality gives $\mu_U(\{|Y_1| \ge R^{1/2}\}) \le \mathbb{E}_{\mu_U}[Y_1^2]/R \le \sqrt{\kappa}/R \le \frac{1}{4}$. Also $\sqrt{\kappa} + 3 \le \frac{R}{4} + 3 \le R$, so $(\mathbb{E}_{\mu_U}[|Z|^2])^{1/2} \le \sqrt{R} \le \frac{R}{4}$ (as $R \ge 16$). Because $\delta_z \otimes \mu_U$ is the unique coupling of $\delta_z$ and $\mu_U$, we have $W_2(\delta_z, \mu_U) = (\mathbb{E}_{\mu_U}[|z - Z|^2])^{1/2}$. When $R \le |z| \le 2 R$, Minkowski's inequality gives $W_2(\delta_z, \mu_U) \ge |z| - \frac{R}{4} \ge \frac{3}{4} R \ge \frac{R}{2}$ and
$$1 + W_2(\delta_z, \mu_U) \le 1 + 2 R + \frac{R}{4} \le 4 R \le R^2,$$
whence $\log(1 + W_2(\delta_z, \mu_U)) \le 2 \log R$.

For (2), if $G \sim \mathcal{N}(0, 1)$ and $t > 0$, Markov's inequality gives $\mathbb{P}(G > t) \le e^{-t^2}\mathbb{E}[e^{t G}] = e^{-t^2/2}$, so $\mathbb{P}(|G| > t) \le 2 e^{-t^2/2}$. Taking $t = B_N$ gives $\mathbb{P}(|G| > B_N) \le 2/(64 N) = 1/(32 N)$. Since $\mathbb{P}(\vartheta_n \notin [1/(8N), 1)) = 1/(8N)$, a union bound over the $4N$ Gaussian coordinates and $N$ uniforms in (2.4) yields $\mathbb{P}(\mathcal{G}_N^c) \le 4 N \cdot \frac{1}{32 N} + N \cdot \frac{1}{8 N} = \frac{1}{4}$, so $\mathbb{P}(\mathcal{G}_N) \ge \frac{3}{4}$. On $\mathcal{G}_N$, if $\Delta H_U(W_n) \ge \Theta_N$ then $e^{-\Delta H_U(W_n)} \le \frac{1}{8N} \le \vartheta_n$ (rejection), while if $\Delta H_U(W_n) \le 0$ then $\vartheta_n < 1 \le e^{-\Delta H_U(W_n)}$ (acceptance). Finally, testing against the Borel set $A := \{(x, v) \in \mathbb{R}^4 : |x_1| \ge R^{1/2}\}$ and using (1) gives $\|\delta_z (M_{h, \gamma}^U)^n - \mu_U\|_{\mathrm{TV}} \ge \mathbb{P}(Z_n \in A) - \mu_U(A) \ge \frac{3}{4} - \frac{1}{4} = \frac{1}{2}$.

For (3), since $0 < h \le 1$, we have $1 - h^2/4 \ge 3/4 > 1/4$, so $\|(y, q)\|_h := \bigl(y^2 + q^2/(1 - h^2/4)\bigr)^{1/2}$ is a norm on $\mathbb{R}^2$. By (1.1), the second-coordinate Verlet map sends $(y, q)$ to $y' = (1 - \frac{h^2}{2}) y + h q$ and $q' = -h(1 - \frac{h^2}{4}) y + (1 - \frac{h^2}{2}) q$. Using $(1 - \frac{h^2}{2})^2 + h^2(1 - \frac{h^2}{4}) = 1$, direct expansion gives
$$y'^2 + \frac{q'^2}{1 - h^2/4} = y^2 + \frac{q^2}{1 - h^2/4},$$
so $\|(y', q')\|_h = \|(y, q)\|_h = \|(y, -q)\|_h$. Moreover, for any $\xi \in \mathbb{R}$, since $r, \sigma \in (0, 1)$ and $(1 - h^2/4)^{-1/2} < 2$, the triangle inequality gives $\|(y, r q + \sigma \xi)\|_h \le \|(y, r q)\|_h + \|(0, \sigma \xi)\|_h \le \|(y, q)\|_h + 2|\xi|$. On $\mathcal{G}_N$, starting from $\|(X_{0, 2}, V_{0, 2})\|_h = 0$, induction on $n$ shows that for every $1 \le n \le N$,
$$\|(X_{n, 2}^{\mathrm{prop}}, V_{n, 2}^{\mathrm{prop}})\|_h = \|(X_{n, 2}, V_{n, 2}')\|_h = \|(X_{n-1, 2}, V_{n, 2}^{(a)})\|_h \le (4n - 2) B_N \le 4 N B_N$$
and $\|(X_{n, 2}, V_{n, 2})\|_h \le 4 n B_N$. Thus $0 \le X_{n-1, 2}^2, (X_{n, 2}^{\mathrm{prop}})^2 \le 16 N^2 B_N^2$, and since $h \le 1$, (2.2) gives $|\Delta_2(X_{n-1, 2}, X_{n, 2}^{\mathrm{prop}})| \le \frac{h^2}{8} \cdot 16 N^2 B_N^2 \le 2 N^2 B_N^2$. $\square$

---

## 3. The three quadratic regimes

Recall $\kappa_* = 10^8$ and $c_0 = 10^{-5}$. For $\kappa \ge \kappa_*$ and $R \ge 16$, note that $2 c_0 \kappa \log R \ge 2000 \log 16 > 2000$ (since $16 > e$).

**Lemma 3.1 (Quadratic regimes).** *Let $\kappa \ge \kappa_*$ and $(h, \gamma) \in (0, \infty)^2$ satisfy one of:*
- *(a) $h > 2/\sqrt{\kappa}$ (set $u(t) := \frac{\kappa}{2} t^2$);*
- *(b) $h = 2/\sqrt{\kappa}$ (set $u(t) := \frac{\kappa}{2} t^2$);*
- *(c) $0 < h < 2/\sqrt{\kappa}$ and $\gamma h \ge 10^{-3}$ (set $u(t) := \frac{1}{2} t^2$).*

*Put $U(x_1, x_2) := u(x_1) + \frac{1}{2} x_2^2 \in \mathcal{U}_\kappa^2$. Then there exists $R_0 \ge \max(16, 4\sqrt{\kappa})$ (depending on $\kappa$ and $h$) such that for every $R \ge R_0$, setting $z_R := (R, 0, 0, 0)$ and $N := \lfloor 2 c_0 \kappa \log R \rfloor$, we have $|X_{n, 1}| \ge R^{1/2}$ for all $0 \le n \le N$ on $\mathcal{G}_N$.*

*Proof.* Note that $1 \le N \le 2 c_0 \kappa \log R$, $B_N = \sqrt{2\log(64 N)} \le \sqrt{128 N}$, and $\Theta_N = \log(8 N) \le 8 N$, so $B_N, \Theta_N, N B_N, N^2 B_N$ are all $O((\log R)^{5/2})$ as $R \to \infty$ (with $\kappa, h$ fixed), and in particular $o(R^{1/2})$. We work on $\mathcal{G}_N$ throughout.

*(a) $h > 2/\sqrt{\kappa}$.* Set $\delta_h := \frac{\kappa h^2}{2} - 2 > 0$, so $1 - \frac{\kappa h^2}{2} = -(1 + \delta_h)$. Choose $R_0 \ge \max(16, 4\sqrt{\kappa})$ so that for all $R \ge R_0$,
$$2 h N B_N \le \frac{\delta_h}{2} R \qquad \text{and} \qquad \frac{\kappa^2 h^2}{8}\,\delta_h R^2 \ge \Theta_N.$$
We prove by induction on $n \in \{0, \dots, N\}$ that $X_n = (R, 0)$ and $|V_{n, 1}| \le 2 n B_N$. This holds at $n = 0$. Given it at $n - 1$ (for $1 \le n \le N$), since $r, \sigma \in (0, 1)$ we have $|V_{n, 1}^{(a)}| = |r V_{n-1, 1} + \sigma \xi_{n, 1}^{(1)}| \le (2n - 1) B_N \le 2 N B_N$. By (1.1), $X_{n, 1}^{\mathrm{prop}} = -(1 + \delta_h) R + h V_{n, 1}^{(a)}$, so
$$|X_{n, 1}^{\mathrm{prop}}| \ge (1 + \delta_h) R - 2 h N B_N \ge \left(1 + \frac{\delta_h}{2}\right) R, \qquad (X_{n, 1}^{\mathrm{prop}})^2 - R^2 \ge \left(\delta_h + \frac{\delta_h^2}{4}\right) R^2 > \delta_h R^2.$$
Since $X_{n-1, 2} = 0$, Lemma 2.1(2) gives $\Delta_2(0, X_{n, 2}^{\mathrm{prop}}) = \frac{h^2}{8}(X_{n, 2}^{\mathrm{prop}})^2 \ge 0$ and
$$\Delta H_U(W_n) \ge \Delta_1(R, X_{n, 1}^{\mathrm{prop}}) = \frac{\kappa^2 h^2}{8}\bigl((X_{n, 1}^{\mathrm{prop}})^2 - R^2\bigr) \ge \frac{\kappa^2 h^2}{8}\,\delta_h R^2 \ge \Theta_N.$$
By Lemma 2.2(2), step $n$ is rejected, so $X_n = X_{n-1} = (R, 0)$ and $V_{n, 1}' = -V_{n, 1}^{(a)}$, giving $|V_{n, 1}| = |-r V_{n, 1}^{(a)} + \sigma \xi_{n, 1}^{(2)}| \le (2n - 1) B_N + B_N = 2 n B_N$. Thus $|X_{n, 1}| = R \ge R^{1/2}$ for all $0 \le n \le N$.

*(b) $h = 2/\sqrt{\kappa}$.* Here $\kappa h^2 = 4$, so $1 - \frac{\kappa h^2}{2} = -1$. By (1.1), for every $1 \le n \le N$,
$$X_{n, 1}^{\mathrm{prop}} = -X_{n-1, 1} + h V_{n, 1}^{(a)}, \qquad V_{n, 1}^{\mathrm{prop}} = V_{n, 1}^{(a)} - \frac{h\kappa}{2}\bigl(X_{n-1, 1} + X_{n, 1}^{\mathrm{prop}}\bigr) = \left(1 - \frac{\kappa h^2}{2}\right) V_{n, 1}^{(a)} = -V_{n, 1}^{(a)}.$$
Hence, whether step $n$ is accepted or rejected, $V_{n, 1}' = -V_{n, 1}^{(a)}$ and $|X_{n, 1}| \ge |X_{n-1, 1}| - h |V_{n, 1}^{(a)}|$. Starting from $V_{0, 1} = 0$, induction gives $|V_{n, 1}^{(a)}| \le (2n - 1) B_N \le 2 N B_N$ and $|V_{n, 1}| \le 2 n B_N$ for all $1 \le n \le N$. Summing yields $|X_{n, 1}| \ge R - 2 h N^2 B_N$ for all $0 \le n \le N$. Choosing $R_0 \ge \max(16, 4\sqrt{\kappa})$ so that $2 h N^2 B_N \le R/2$ for all $R \ge R_0$, we obtain $|X_{n, 1}| \ge R/2 \ge R^{1/2}$ for all $0 \le n \le N$.

*(c) $0 < h < 2/\sqrt{\kappa}$ and $\gamma h \ge 10^{-3}$.* We have $\rho = e^{-\gamma h} \le e^{-10^{-3}} \le 1 - 10^{-3} + \frac{1}{2}\cdot 10^{-6} < 1 - \frac{9}{10^4}$ and $h^2 < \frac{4}{\kappa} \le 4 \cdot 10^{-8}$. Put $C_v := 2000$ and $\lambda_0 := 2001 h^2$, so $0 < \lambda_0 < \frac{8004}{\kappa} \le \frac{8004}{10^8} < 10^{-4} < \frac{1}{2}$. Using $1 - \lambda_0 \ge e^{-2\lambda_0}$ and $N \le 2 \cdot 10^{-5} \kappa \log R$, for every $0 \le n \le N$ we have
$$R(1 - \lambda_0)^n \ge R \exp(-2\lambda_0 N) \ge R \exp\left(-\frac{16008}{\kappa} \cdot 2 \cdot 10^{-5} \kappa \log R\right) = R^{1 - 0.32016} \ge R^{1/2}.$$
Choose $R_0 \ge \max(16, 4\sqrt{\kappa})$ so that $B_N \le \frac{1}{20} h R^{1/2}$ for all $R \ge R_0$. We prove by induction on $n \in \{0, \dots, N\}$ that
$$|X_{n, 1}| \ge R(1 - \lambda_0)^n \qquad \text{and} \qquad |V_{n, 1}| \le C_v h |X_{n, 1}|.$$
This holds at $n = 0$. Given it at $n - 1$ (for $1 \le n \le N$), write $x := X_{n-1, 1}$; then $|x| \ge R(1 - \lambda_0)^{n-1} \ge R^{1/2}$, so $B_N \le \frac{1}{20} h |x|$. Since $r, \sigma \in (0, 1)$,
$$|V_{n, 1}^{(a)}| \le r |V_{n-1, 1}| + B_N \le \left(r C_v + \frac{1}{20}\right) h |x| \le \left(C_v + \frac{1}{20}\right) h |x|.$$
By (1.1), $X_{n, 1}^{\mathrm{prop}} = x + h V_{n, 1}^{(a)} - \frac{h^2}{2} x$, so
$$|X_{n, 1}^{\mathrm{prop}} - x| \le h |V_{n, 1}^{(a)}| + \frac{h^2}{2}|x| \le \left(C_v + \frac{11}{20}\right) h^2 |x| \le 2001 h^2 |x| = \lambda_0 |x|.$$
Thus $(1 - \lambda_0)|x| \le |X_{n, 1}^{\mathrm{prop}}| \le (1 + \lambda_0)|x| \le \frac{101}{100}|x|$. Whether step $n$ is accepted (where $X_{n, 1} = X_{n, 1}^{\mathrm{prop}}$ and $V_{n, 1}' = V_{n, 1}^{(a)} - \frac{h}{2}(x + X_{n, 1}^{\mathrm{prop}})$) or rejected (where $X_{n, 1} = x$ and $V_{n, 1}' = -V_{n, 1}^{(a)}$), we have $|X_{n, 1}| \ge (1 - \lambda_0)|x| \ge R(1 - \lambda_0)^n$ and
$$|V_{n, 1}'| \le |V_{n, 1}^{(a)}| + \frac{h}{2}\bigl(|x| + |X_{n, 1}^{\mathrm{prop}}|\bigr) \le |V_{n, 1}^{(a)}| + \frac{101}{100} h |x|.$$
Using $r^2 = \rho < 1 - \frac{9}{10^4}$ and $r, \sigma < 1$, we obtain
$$|V_{n, 1}| \le r |V_{n, 1}'| + B_N \le \left(\rho C_v + \frac{1}{20} + \frac{101}{100} + \frac{1}{20}\right) h |x| \le \left(2000 - \frac{9}{5} + \frac{111}{100}\right) h |x| = \frac{199931}{100}\, h |x|.$$
On the other hand, $C_v h |X_{n, 1}| \ge 2000(1 - 10^{-4}) h |x| = \frac{199980}{100}\, h |x| > \frac{199931}{100}\, h |x|$. This closes the induction and gives $|X_{n, 1}| \ge R(1 - \lambda_0)^n \ge R^{1/2}$ for all $0 \le n \le N$. $\square$

---

## 4. The low-friction regime: a geometric curvature-bump ratchet

Throughout this section, fix $\kappa \ge \kappa_* = 10^8$ and $0 < h < 2/\sqrt{\kappa}$, so $h^2 < \frac{4}{\kappa} \le 4 \cdot 10^{-8}$ and $h < 2 \cdot 10^{-4} < 1$. Set
$$L := \frac{152}{25} = 6.08, \qquad \alpha := 2 L h^2 = \frac{304}{25} h^2, \qquad \Lambda := \frac{1}{1 - \alpha}, \qquad \tilde\delta := \frac{2 L}{\kappa - 1} = \frac{304}{25(\kappa - 1)}. \tag{4.1}$$
Observe that
$$0 < \alpha < \frac{1216}{25\kappa} < \frac{50}{\kappa} \le 5 \cdot 10^{-7}, \qquad 1 < \Lambda = \frac{1}{1 - \alpha} < 1 + 10^{-6}, \qquad 0 < \tilde\delta < 10^{-6}, \tag{4.2}$$
since $\frac{\alpha}{1 - \alpha} < \frac{5 \cdot 10^{-7}}{1/2} = 10^{-6}$ and $\frac{304}{25(10^8 - 1)} < \frac{13}{9 \cdot 10^7} < 10^{-6}$. For each integer $k \ge 1$, define
$$p_k := \Lambda^k, \qquad g_k := 2 p_k, \qquad s_k := h^2 g_k, \qquad J_k := \begin{cases} p_1 & \text{if } k = 1, \\ p_k - p_{k-1} & \text{if } k \ge 2, \end{cases} \qquad \delta_k := \frac{2 J_k}{\kappa - 1}.$$
For every $k \ge 2$, since $p_{k-1} = (1 - \alpha) p_k$, we have $g_{k-1} = (1 - \alpha) g_k$, $s_{k-1} = (1 - \alpha) s_k$, $J_k = p_k - p_{k-1} = \alpha p_k = L s_k$, and $\delta_k = \tilde\delta s_k$.

**Lemma 4.1 (Curvature-bump potential).** *There exists $u \in C^\infty(\mathbb{R})$ with $u(0) = u'(0) = 0$ and $1 \le u''(t) \le \kappa$ for all $t \in \mathbb{R}$ (so $U(x_1, x_2) := u(x_1) + \frac{1}{2} x_2^2 \in \mathcal{U}_\kappa^2$) such that:*

1. *$p_1 - \delta_1 > 0$, and for every $k \ge 2$, $p_{k-1} < p_k - \delta_k < p_k$ and $p_{k+1} - \delta_{k+1} - p_k > 6 s_k$;*
2. *$u''(t) = 1$ for all $t \in (-\infty, p_1 - \delta_1]$ and all $t \in [p_{k-1}, p_k - \delta_k]$ ($k \ge 2$), and $\int_{p_k - \delta_k}^{p_k} (u''(t) - 1)\,dt = J_k$ for every $k \ge 1$;*
3. *$u'(p_k) = g_k$ for every $k \ge 1$, and for every $k \ge 2$,*
   $$(1 - 10^{-6}) g_k \le u'(x) \le (1 + 10^{-6}) g_k \qquad \text{for all } x \in [p_{k-1}, p_{k+1}]. \tag{4.3}$$

*Proof.* Define $\psi_0 \in C^\infty(\mathbb{R})$ by $\psi_0(s) := e^{-1/s}$ for $s > 0$ and $\psi_0(s) := 0$ for $s \le 0$. Since $\psi_0(s) + \psi_0(1 - s) > 0$ for all $s \in \mathbb{R}$, the function $\chi_0(s) := \psi_0(s)/(\psi_0(s) + \psi_0(1 - s))$ belongs to $C^\infty(\mathbb{R})$ and satisfies $0 \le \chi_0 \le 1$, $\chi_0(s) = 0$ for $s \le 0$, $\chi_0(s) = 1$ for $s \ge 1$, and $\chi_0(s) + \chi_0(1 - s) = 1$ (so $\int_0^1 \chi_0(s)\,ds = \frac{1}{2}$). Put $\tilde\varphi(t) := \chi_0(8t - 1)\chi_0(7 - 8t)$ and $\varphi(t) := \frac{8}{5}\tilde\varphi(t)$. Then $\varphi \in C^\infty(\mathbb{R})$, $\operatorname{supp}\varphi \subset [1/8, 7/8] \subset (0, 1)$, $0 \le \varphi \le \frac{8}{5} < 2$, and
$$\int_0^1 \tilde\varphi(t)\,dt = \int_{1/8}^{1/4} \chi_0(8t - 1)\,dt + \int_{1/4}^{3/4} 1\,dt + \int_{3/4}^{7/8} \chi_0(7 - 8t)\,dt = \frac{1}{16} + \frac{1}{2} + \frac{1}{16} = \frac{5}{8},$$
so $\int_0^1 \varphi(t)\,dt = 1$.

For (1), $p_1 - \delta_1 = p_1\bigl(1 - \frac{2}{\kappa - 1}\bigr) > 0$ since $\kappa \ge 10^8$. For $k \ge 2$, $p_k - \delta_k - p_{k-1} = (L - \tilde\delta) s_k > 6 s_k > 0$ by (4.1)–(4.2), and since $s_{k+1} = \Lambda s_k > s_k$, we also have $p_{k+1} - \delta_{k+1} - p_k = (L - \tilde\delta) s_{k+1} > 6 s_k$. Thus the closed intervals $[p_k - \delta_k, p_k]$ ($k \ge 1$) are pairwise disjoint subsets of $(0, \infty)$. Because $p_k - \delta_k > p_{k-1} = \Lambda^{k-1} \to \infty$ as $k \to \infty$, every bounded open interval in $\mathbb{R}$ intersects only finitely many of them.

Define
$$q(t) := 1 + \sum_{k=1}^\infty \frac{J_k}{\delta_k}\,\varphi\left(\frac{t - (p_k - \delta_k)}{\delta_k}\right), \qquad u(x) := \int_0^x \left(\int_0^s q(t)\,dt\right) ds.$$
By local finiteness, $q \in C^\infty(\mathbb{R})$, so $u \in C^\infty(\mathbb{R})$ with $u(0) = u'(0) = 0$ and $u'' = q$. Since $J_k/\delta_k = (\kappa - 1)/2$, $0 \le \varphi \le \frac{8}{5} < 2$, and the supports are pairwise disjoint and contained in $(p_k - \delta_k, p_k)$, we have $1 \le u''(t) \le 1 + \frac{4}{5}(\kappa - 1) < \kappa$ everywhere (hence $U \in \mathcal{U}_\kappa^2$ by Lemma 2.2(1)), and (2) follows by substituting $y = (t - (p_k - \delta_k))/\delta_k$.

For (3), integrating $u''$ from $0$ to $p_k$ and using (2) gives, for every $k \ge 1$,
$$u'(p_k) = p_k + \sum_{j=1}^k J_j = p_k + p_1 + \sum_{j=2}^k (p_j - p_{j-1}) = 2 p_k = g_k.$$
For $k \ge 2$, since $u'$ is strictly increasing, every $x \in [p_{k-1}, p_{k+1}]$ satisfies $(1 - \alpha) g_k = g_{k-1} = u'(p_{k-1}) \le u'(x) \le u'(p_{k+1}) = g_{k+1} = \Lambda g_k$, which yields (4.3) by (4.2). $\square$

**Lemma 4.2 (Energy-error bounds in cell $k$).** *Let $u$ be as in Lemma 4.1, and fix an integer $k \ge 2$. Write $g := g_k$.*

1. *If $p_k \le x < x' \le p_k + 6 s_k$, then $\Delta_1(x, x') \ge \frac{1}{5} h^2 g (x' - x)$.*
2. *If $x, x' \in [p_{k-1}, p_{k+1}]$ and $0 < x' - x \le \frac{1}{20} s_k$, then $\Delta_1(x, x') \ge \frac{1}{5} h^2 g (x' - x)$.*
3. *If $x, x' \in [p_{k-1}, p_{k+1}]$ and $0 < x - x' \le \frac{1}{20} s_k$, then $\Delta_1(x, x') \le -\frac{1}{5} h^2 g (x - x')$.*
4. *If $p_{k-1} \le x' < x \le p_k - \delta_k$, then $\Delta_1(x, x') \le -\frac{1}{5} h^2 g (x - x')$.*
5. *If $x \in [p_k, p_k + 0.14 s_k]$, $x' \in [p_{k-1}, p_k - \delta_k]$, and $x - x' \ge 0.995 s_k$, then $\Delta_1(x, x') \ge \frac{3}{10} h^4 g^2$.*

*Proof.* For (1), Lemma 4.1(1)–(2) gives $[x, x'] \subset [p_k, p_{k+1} - \delta_{k+1}]$ and $u'' \equiv 1$ on $[x, x']$, so $u'(x') - u'(x) = x' - x$. By Lemma 2.1(2) and (4.3),
$$\Delta_1(x, x') = \frac{h^2}{8}(x' - x)\bigl(u'(x) + u'(x')\bigr) \ge \frac{1 - 10^{-6}}{4}\, h^2 g (x' - x) \ge \frac{1}{5} h^2 g (x' - x).$$

For (2), since $u'' \ge 1$ we have $u'(x') - u'(x) \ge x' - x > 0$. By (4.3) and $x' - x \le \frac{1}{20} s_k = \frac{1}{20} h^2 g$,
$$\frac{h^2}{8}\bigl(u'(x) + u'(x')\bigr) - \frac{x' - x}{2} \ge \left(\frac{1 - 10^{-6}}{4} - \frac{1}{40}\right) h^2 g = 0.22499975\, h^2 g > \frac{1}{5} h^2 g > 0.$$
Multiplying by $u'(x') - u'(x) \ge x' - x$ in (2.3) gives (2). Part (3) follows immediately from (2) and $\Delta_1(x, x') = -\Delta_1(x', x)$.

For (4), $u'' \equiv 1$ on $[x', x]$ by Lemma 4.1(2), so Lemma 2.1(2) and (4.3) give
$$\Delta_1(x, x') = -\frac{h^2}{8}(x - x')\bigl(u'(x) + u'(x')\bigr) \le -\frac{1 - 10^{-6}}{4}\, h^2 g (x - x') \le -\frac{1}{5} h^2 g (x - x').$$

For (5), write $s := x - x' = \tilde s s_k$ with $\tilde s \ge 0.995$. By Lemma 4.1(1)–(2), $[x', x] \subset [p_{k-1}, p_{k+1} - \delta_{k+1}]$, and on $[x', x]$ the function $u'' - 1$ is nonnegative, vanishes outside $[p_k - \delta_k, p_k]$, and integrates to $J_k = L s_k$. For every $t \in [p_k - \delta_k, p_k]$, using (4.2) we have $x - t \le (0.14 + \tilde\delta) s_k < 0.141 s_k$, so $t - \frac{x + x'}{2} = \frac{s}{2} - (x - t) \ge (\frac{\tilde s}{2} - 0.141) s_k$. Since $\int_{x'}^x (t - \frac{x + x'}{2})\,dt = 0$,
$$\int_x^{x'} \left(\frac{x + x'}{2} - t\right) u''(t)\,dt = \int_{p_k - \delta_k}^{p_k} \left(t - \frac{x + x'}{2}\right)\bigl(u''(t) - 1\bigr)\,dt \ge L\left(\frac{\tilde s}{2} - 0.141\right) s_k^2.$$
Furthermore, $u'(x) - u'(x') = s + J_k = (\tilde s + L) s_k > 0$ and $0 < u'(x) + u'(x') \le 2(1 + 10^{-6}) g$ by (4.3). Using $h^2 g s_k = s_k^2 = h^4 g^2$ and $\frac{1 + 10^{-6}}{4} = 0.25000025 < 0.251$, we obtain
$$\frac{h^2}{8}\bigl(u'(x')^2 - u'(x)^2\bigr) = -\frac{h^2}{8}\bigl(u'(x) - u'(x')\bigr)\bigl(u'(x) + u'(x')\bigr) \ge -0.251(\tilde s + L) h^4 g^2.$$
Combining both bounds in (2.2) and recalling $L = 6.08$ gives
$$\frac{\Delta_1(x, x')}{h^4 g^2} \ge \left(\frac{L}{2} - 0.251\right)\tilde s - L(0.141 + 0.251) = 2.789\,\tilde s - 2.38336 \ge 2.789(0.995) - 2.38336 = 0.391695 > \frac{3}{10}. \qquad \square$$

**Proposition 4.3 (Low-friction ratchet lower bound).** *Assume $\kappa \ge \kappa_*$, $0 < h < 2/\sqrt{\kappa}$, and $0 < \gamma h < 10^{-3}$, and let $U(x_1, x_2) = u(x_1) + \frac{1}{2} x_2^2$ be the potential of Lemma 4.1. For each integer $K \ge 2$, set*
$$R_K := p_K = \Lambda^K, \qquad z^{(K)} := (p_K + 0.10 s_K,\, 0,\, -3.5 h g_K,\, 0), \qquad N_K := \lfloor 2 c_0 \kappa \log R_K \rfloor + 1.$$
*Then $R_K \le |z^{(K)}| \le 2 R_K$ for all $K \ge 2$, and there exists an integer $K_0 \ge 2$ (depending on $\kappa$ and $h$) such that for every $K \ge K_0$, we have $R_K \ge \max(16, 4\sqrt{\kappa})$ and, for the chain started at $Z_0 = z^{(K)}$, on $\mathcal{G}_{N_K}$ we have $X_{j, 1} \ge R_K^{1/2}$ for all $0 \le j \le N_K - 1 = \lfloor 2 c_0 \kappa \log R_K \rfloor$.*

*Proof.* Since $s_K = 2 h^2 R_K$, $h g_K = 2 h R_K$, and $h < 2 \cdot 10^{-4}$, we have $|z^{(K)}| \ge R_K + 0.2 h^2 R_K > R_K$ and $|z^{(K)}| \le (1 + 0.2 h^2 + 7 h) R_K < 2 R_K$. Since $0 < \gamma h < 10^{-3}$, we have $0.999 = 1 - 10^{-3} < 1 - \gamma h < \rho < r < 1$.

For $R = R_K \ge 16$, write $N := N_K$ and $\varepsilon_N := \frac{1}{100 N}$. Since $2 c_0 \kappa \log R > 2000$, we have $N \ge 100$ (so $\varepsilon_N \le 10^{-4}$ and $\frac{1}{1000 N} \le 10^{-5}$) and $N \le 4 c_0 \kappa \log R = 4 \cdot 10^{-5} \kappa \log R$. As $K \to \infty$, $R = \Lambda^K \to \infty$, while $B_N \le \sqrt{128 N}$ and $\Theta_N \le 8 N$ imply $N B_N = O((\log R)^{3/2}) = o(R^{1/2})$ and $N(\Theta_N + 2 N^2 B_N^2) = O((\log R)^4) = o(R)$. Hence we may pick $K_0 \ge 2$ such that for all $K \ge K_0$,
$$R \ge \max\bigl(16,\, 4\sqrt{\kappa},\, p_2^2\bigr), \qquad 2 B_N \le \frac{1}{1000 N}\, h R^{1/2}, \qquad \frac{1}{5}\varepsilon_N h^4 R \ge \Theta_N + 2 N^2 B_N^2. \tag{4.4}$$
Fix $K \ge K_0$. By (4.2), $2\alpha < 100/\kappa$ and $\alpha < 1/2$, so $1 - \alpha \ge e^{-2\alpha}$ and
$$\Lambda^{K - N} = R(1 - \alpha)^N \ge R \exp(-2\alpha N) \ge R \exp\left(-\frac{100}{\kappa} \cdot 4 \cdot 10^{-5} \kappa \log R\right) = R^{0.996} \ge R^{1/2} \ge p_2 = \Lambda^2.$$
Since $\Lambda > 1$, it follows that $K - N \ge 2$, and for every integer $k \ge K - N$ we have $p_k \ge R^{1/2}$, $g_k = 2 p_k > R^{1/2}$, and $g_k^2 > R$.

For each integer $k \ge 2$ and each $n \in \{1, \dots, N\}$, put $\eta_n := \frac{n}{1000 N} \in (0, 10^{-3}]$. In the normalized coordinates $\tilde x := (x - p_k)/s_k$ and $\tilde v := v / (h g_k)$ of a pair $(x, v) \in \mathbb{R}^2$, define five subsets of $\mathbb{R}^2$:
$$\begin{aligned}
\mathcal{B}_{k, n}^+ &:= \left\{ (x, v) : 0 \le \tilde x \le 0.12 + \frac{n}{100 N},\;\; \tilde v \in [-3.6 - \eta_n,\, -0.496] \cup [0.495,\, 3.6 + \eta_n] \right\}, \\
\mathcal{B}_{k, n}^- &:= \left\{ (x, v) : -\tilde\delta \le \tilde x < 0,\;\; \tilde v \in [-0.506 - \eta_n,\, -0.496] \cup [0.495,\, 0.506 + \eta_n] \right\}, \\
\mathcal{F}_{k, 0} &:= \bigl\{ (x, v) : -0.006 \le \tilde x < -\tilde\delta,\;\; -0.507 \le \tilde v \le -0.496 \bigr\}, \\
\mathcal{F}_{k, 1} &:= \bigl\{ (x, v) : -1.014 \le \tilde x \le -0.995,\;\; -1.509 \le \tilde v \le -1.493 \bigr\}, \\
\mathcal{F}_{k, 2} &:= \bigl\{ (x, v) : -3.024 \le \tilde x \le -2.987,\;\; -2.511 \le \tilde v \le -2.489 \bigr\},
\end{aligned}$$
and set $\mathcal{S}_{k, n} := \mathcal{B}_{k, n}^+ \cup \mathcal{B}_{k, n}^- \cup \mathcal{F}_{k, 0} \cup \mathcal{F}_{k, 1} \cup \mathcal{F}_{k, 2}$.

Work on $\mathcal{G}_N$. We prove by induction on $n \in \{1, \dots, N\}$ that
$$(X_{n-1, 1}, V_{n, 1}^{(a)}) \in \bigcup_{k = K - n + 1}^{K} \mathcal{S}_{k, n}. \tag{4.5}$$

*Base case $n = 1$.* For $k = K$, we have $(X_{0, 1} - p_K)/s_K = 0.10 \in [0, 0.12 + \frac{1}{100 N}]$. Since $V_{1, 1}^{(a)} = -3.5 r h g_K + \sigma \xi_{1, 1}^{(1)}$, $r \in (0.999, 1)$, and $|\sigma \xi_{1, 1}^{(1)}|/(h g_K) \le B_N / (h R^{1/2}) \le 10^{-5}$ by (4.4),
$$\frac{V_{1, 1}^{(a)}}{h g_K} \in \bigl[-3.5 - 10^{-5},\, -3.5(0.999) + 10^{-5}\bigr] = [-3.50001,\, -3.49649] \subset [-3.6 - \eta_1,\, -0.496].$$
Thus $(X_{0, 1}, V_{1, 1}^{(a)}) \in \mathcal{B}_{K, 1}^+ \subset \mathcal{S}_{K, 1}$.

*Inductive step.* Fix $n \in \{1, \dots, N - 1\}$ and assume $(x, v) := (X_{n-1, 1}, V_{n, 1}^{(a)}) \in \mathcal{S}_{k, n}$ for some $k \in \{K - n + 1, \dots, K\}$. Then $k \ge K - N + 2 \ge 4$ and $k - 1 \ge K - N + 1 \ge 3$. Write $g := g_k$, $x' := X_{n, 1}^{\mathrm{prop}}$, $v' := V_{n, 1}'$, $(x_{\mathrm{next}}, v_{\mathrm{next}}) := (X_{n, 1}, V_{n+1, 1}^{(a)})$, and normalize by $\tilde x := (x - p_k)/s_k$, $\tilde x' := (x' - p_k)/s_k$, $\tilde x_{\mathrm{next}} := (x_{\mathrm{next}} - p_k)/s_k$, $\tilde d := \tilde x' - \tilde x$, $\tilde v := v/(h g)$, $\tilde v' := v'/(h g)$, $\tilde v_{\mathrm{next}} := v_{\mathrm{next}}/(h g)$, and $\tilde u'(y) := u'(y)/g$. Note that $0.12 + \frac{n}{100 N} \le 0.13$ and $\eta_n < \eta_{n+1} = \eta_n + \frac{1}{1000 N} \le 10^{-3}$. By (4.3), whenever $y \in [p_{k-1}, p_{k+1}]$ (in particular, whenever $(y - p_k)/s_k \in [-6.08, 6]$), we have
$$\frac{1}{2}\tilde u'(y) \in [0.4999995,\, 0.5000005]. \tag{4.6}$$
In all of $\mathcal{S}_{k, n}$ we have $\tilde x \in [-3.024, 0.13] \subset [-6.08, 6]$, so (4.6) applies at $y = x$, and by (1.1), $\tilde d = \tilde v - \frac{1}{2}\tilde u'(x)$, while on an accepted step $\tilde v' = \tilde d - \frac{1}{2}\tilde u'(x')$. Between $W_n'$ and $W_{n+1}$,
$$v_{\mathrm{next}} = r\bigl(r v' + \sigma \xi_{n, 1}^{(2)}\bigr) + \sigma \xi_{n+1, 1}^{(1)} = \rho v' + \zeta_n, \qquad |\zeta_n| \le 2 B_N,$$
so $\tilde v_{\mathrm{next}} = \rho \tilde v' + \tilde\zeta$ with $|\tilde\zeta| \le \frac{2 B_N}{h g} \le \frac{1}{1000 N} \le 10^{-5}$ by (4.4). Because $\rho \in (0.999, 1)$, if $\tilde v' \in [a_1, a_2]$ with $a_2 < 0$ then $\rho \tilde v' \in [a_1, 0.999 a_2]$, and if $a_1 > 0$ then $\rho \tilde v' \in [0.999 a_1, a_2]$. Furthermore, by Lemma 2.2(3), (4.4), $g^2 > R$, and $\Theta_N = \log(8N) > 0$, we have $|\Delta_2(X_{n-1, 2}, X_{n, 2}^{\mathrm{prop}})| \le 2 N^2 B_N^2$ and $\frac{1}{5}\varepsilon_N h^4 g^2 \ge \Theta_N + 2 N^2 B_N^2$. Hence, by Lemma 2.2(2):
- if $\Delta_1(x, x') \ge \frac{1}{5}\varepsilon_N h^4 g^2$, then $\Delta H_U(W_n) \ge \Theta_N$ and step $n$ is rejected;
- if $\Delta_1(x, x') \le -\frac{1}{5}\varepsilon_N h^4 g^2$, then $\Delta H_U(W_n) \le -\Theta_N < 0$ and step $n$ is accepted.

We check the eight exhaustive subcases covering $\mathcal{S}_{k, n}$.

- *Case 1: $(x, v) \in \mathcal{B}_{k, n}^+ \cup \mathcal{B}_{k, n}^-$, $\tilde v \ge 0.495$, and $\tilde d \ge \varepsilon_N$.*
  If $(x, v) \in \mathcal{B}_{k, n}^+$, then $\tilde x \in [0, 0.13]$ and $\tilde v \le 3.601$, so $\tilde x' \le 0.13 + 3.601 - 0.4999995 = 3.2310005 < 6$, and Lemma 4.2(1) gives $\Delta_1(x, x') \ge \frac{1}{5}\varepsilon_N h^4 g^2$. If $(x, v) \in \mathcal{B}_{k, n}^-$, then $\tilde x \in [-\tilde\delta, 0)$ and $\tilde v \le 0.507$, so $\varepsilon_N \le \tilde d \le 0.507 - 0.4999995 = 0.0070005 < \frac{1}{20}$ and $\tilde x' \in [-10^{-6}, 0.008] \subset [-6.08, 6]$, so Lemma 4.2(2) gives $\Delta_1(x, x') \ge \frac{1}{5}\varepsilon_N h^4 g^2$. Thus step $n$ is rejected in both cases: $\tilde x_{\mathrm{next}} = \tilde x$ and $\tilde v' = -\tilde v$. Since $\tilde v = \tilde d + \frac{1}{2}\tilde u'(x) > 0.4999995$, we have
  $$\tilde v_{\mathrm{next}} \le -0.999(0.4999995) + 10^{-5} = -0.4994895005 < -0.496.$$
  Writing $M_n := 3.6 + \eta_n$ if $(x, v) \in \mathcal{B}_{k, n}^+$ and $M_n := 0.506 + \eta_n$ if $(x, v) \in \mathcal{B}_{k, n}^-$, we also have $\tilde v_{\mathrm{next}} \ge -\tilde v - \frac{1}{1000 N} \ge -(M_n + \frac{1}{1000 N})$. Hence $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^+$ (respectively $\mathcal{B}_{k, n+1}^-$).

- *Case 2: $(x, v) \in \mathcal{B}_{k, n}^+ \cup \mathcal{B}_{k, n}^-$, $\tilde v \ge 0.495$, and $-0.002 \le \tilde d < \varepsilon_N$.*
  Since $\varepsilon_N \le 10^{-4}$, (4.6) gives $\tilde v = \tilde d + \frac{1}{2}\tilde u'(x) \in [0.4979995, 0.5001005]$. We allow either outcome of the Metropolis test. If step $n$ is rejected, then $\tilde x_{\mathrm{next}} = \tilde x$, $\tilde v' = -\tilde v \in [-0.5001005, -0.4979995]$, and
  $$\tilde v_{\mathrm{next}} \in \bigl[-0.5001105,\, -0.999(0.4979995) + 10^{-5}\bigr] = [-0.5001105,\, -0.4974915005] \subset [-0.506,\, -0.496],$$
  so $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^+ \cup \mathcal{B}_{k, n+1}^-$. If step $n$ is accepted, then using $\tilde\delta < 10^{-6}$ and $\varepsilon_N = \frac{1}{100 N}$,
  $$\tilde x_{\mathrm{next}} = \tilde x + \tilde d \in \left[-0.002001,\, 0.12 + \frac{n + 1}{100 N}\right] \subset \left[-0.006,\, 0.12 + \frac{n + 1}{100 N}\right] \subset [-6.08, 6],$$
  so (4.6) applies at $x'$ and gives $\tilde v' = \tilde d - \frac{1}{2}\tilde u'(x') \in [-0.5020005, -0.4998995]$, whence
  $$\tilde v_{\mathrm{next}} \in \bigl[-0.5020105,\, -0.999(0.4998995) + 10^{-5}\bigr] = [-0.5020105,\, -0.4993896005] \subset [-0.506,\, -0.496].$$
  According as $\tilde x_{\mathrm{next}} \ge 0$, $\tilde x_{\mathrm{next}} \in [-\tilde\delta, 0)$, or $\tilde x_{\mathrm{next}} < -\tilde\delta$, we obtain $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^+ \cup \mathcal{B}_{k, n+1}^- \cup \mathcal{F}_{k, 0}$.

- *Case 3: $(x, v) \in \mathcal{B}_{k, n}^+ \cup \mathcal{B}_{k, n}^-$, $\tilde v \ge 0.495$, and $\tilde d < -0.002$.*
  Here $\tilde d = \tilde v - \frac{1}{2}\tilde u'(x) \ge 0.495 - 0.5000005 = -0.0050005$, so $0.002 < -\tilde d \le 0.0050005 < \frac{1}{20}$ and $\tilde x' = \tilde x + \tilde d \in [-0.0050015, 0.12 + \frac{n}{100 N}] \subset [-0.006, 0.12 + \frac{n+1}{100 N}] \subset [-6.08, 6]$. Since $0.002 > \varepsilon_N$, Lemma 4.2(3) gives $\Delta_1(x, x') \le -\frac{1}{5}(0.002) h^4 g^2 \le -\frac{1}{5}\varepsilon_N h^4 g^2$, so step $n$ is accepted. By (4.6) at $x'$, $\tilde v' = \tilde d - \frac{1}{2}\tilde u'(x') \in [-0.505001, -0.5019995]$, so
  $$\tilde v_{\mathrm{next}} \in \bigl[-0.505011,\, -0.999(0.5019995) + 10^{-5}\bigr] = [-0.505011,\, -0.5014875005] \subset [-0.506,\, -0.496].$$
  Thus $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^+ \cup \mathcal{B}_{k, n+1}^- \cup \mathcal{F}_{k, 0}$.

- *Case 4: $(x, v) \in \mathcal{B}_{k, n}^+$ and $\tilde v \in [-3.6 - \eta_n, -0.496]$.*
  Since $\eta_n \le 10^{-3}$, (4.6) gives $-\tilde d = -\tilde v + \frac{1}{2}\tilde u'(x) \in [0.9959995, 4.1010005]$. Since $\tilde x \in [0, 0.13] \subset [0, 0.14]$, we have $\tilde x' \in [-4.1010005, -0.8659995] \subset [-6.08, -\tilde\delta]$ and $x - x' \ge 0.995 s_k$. By Lemma 4.2(5), $\Delta_1(x, x') \ge \frac{3}{10} h^4 g^2 > \frac{1}{5}\varepsilon_N h^4 g^2$, so step $n$ is rejected. Hence $\tilde x_{\mathrm{next}} = \tilde x \in [0, 0.12 + \frac{n+1}{100 N}]$, $\tilde v' = -\tilde v \in [0.496, 3.6 + \eta_n]$, and
  $$\tilde v_{\mathrm{next}} \in \left[0.999(0.496) - 10^{-5},\, 3.6 + \eta_n + \frac{1}{1000 N}\right] = [0.495494,\, 3.6 + \eta_{n+1}] \subset [0.495,\, 3.6 + \eta_{n+1}],$$
  so $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^+$.

- *Case 5: $(x, v) \in \mathcal{B}_{k, n}^-$ and $\tilde v \in [-0.506 - \eta_n, -0.496]$.*
  We allow either outcome. If step $n$ is rejected, then $\tilde x_{\mathrm{next}} = \tilde x \in [-\tilde\delta, 0)$ and $\tilde v_{\mathrm{next}} \in [0.495494, 0.506 + \eta_{n+1}] \subset [0.495, 0.506 + \eta_{n+1}]$, so $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k, n+1}^-$. If step $n$ is accepted, note that $\tilde x \in [-0.006, 0)$ and $\tilde v \in [-0.507, -0.496]$, so (4.6) gives $\tilde d \in [-1.0070005, -0.9959995]$ and $\tilde x' \in [-1.0130005, -0.9959995] \subset [-1.014, -0.995] \subset [-6.08, -\tilde\delta]$. Applying (4.6) at $x'$ gives $\tilde v' = \tilde d - \frac{1}{2}\tilde u'(x') \in [-1.507001, -1.495999]$, whence
  $$\tilde v_{\mathrm{next}} \in \bigl[-1.507011,\, -0.999(1.495999) + 10^{-5}\bigr] = [-1.507011,\, -1.494493001] \subset [-1.509,\, -1.493],$$
  so $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{F}_{k, 1}$.

- *Case 6: $(x, v) \in \mathcal{F}_{k, 0}$.*
  Here $\tilde x \in [-0.006, -\tilde\delta) \subset [-0.006, 0)$ and $\tilde v \in [-0.507, -0.496]$, so the same computation as in Case 5 yields $\tilde d \in [-1.0070005, -0.9959995]$ and $\tilde x' \in [-1.014, -0.995] \subset [-6.08, -\tilde\delta]$. Since $p_{k-1} \le x' < x < p_k - \delta_k$ and $x - x' \ge 0.995 s_k > \varepsilon_N s_k$, Lemma 4.2(4) gives $\Delta_1(x, x') \le -\frac{1}{5}\varepsilon_N h^4 g^2$, so step $n$ is accepted, and the Case 5 bounds place $(x_{\mathrm{next}}, v_{\mathrm{next}})$ in $\mathcal{F}_{k, 1}$.

- *Case 7: $(x, v) \in \mathcal{F}_{k, 1}$.*
  By (4.6), $\tilde d \in [-2.0090005, -1.9929995]$ and $\tilde x' \in [-3.0230005, -2.9879995] \subset [-3.024, -2.987] \subset [-6.08, -\tilde\delta]$. Since $\tilde x \le -0.995 < -\tilde\delta$ and $x - x' > \varepsilon_N s_k$, Lemma 4.2(4) forces acceptance. Then $\tilde v' \in [-2.509001, -2.492999]$ and
  $$\tilde v_{\mathrm{next}} \in \bigl[-2.509011,\, -0.999(2.492999) + 10^{-5}\bigr] = [-2.509011,\, -2.490496001] \subset [-2.511,\, -2.489],$$
  so $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{F}_{k, 2}$.

- *Case 8: $(x, v) \in \mathcal{F}_{k, 2}$.*
  By (4.6), $\tilde d \in [-3.0110005, -2.9889995]$ and $\tilde x' \in [-6.0350005, -5.9759995] \subset [-6.036, -5.975] \subset [-6.08, -\tilde\delta]$. Since $\tilde x \le -2.987 < -\tilde\delta$ and $x - x' > \varepsilon_N s_k$, Lemma 4.2(4) forces acceptance. Then $\tilde v' \in [-3.511001, -3.488999]$ and
  $$\tilde v_{\mathrm{next}} \in \bigl[-3.511011,\, -0.999(3.488999) + 10^{-5}\bigr] = [-3.511011,\, -3.485500001] \subset [-3.512,\, -3.485].$$
  Now rewrite $(x_{\mathrm{next}}, v_{\mathrm{next}})$ in the normalized coordinates of cell $k - 1$. Since $p_k - p_{k-1} = L s_k = 6.08 s_k$, we have $x_{\mathrm{next}} - p_{k-1} = (\tilde x' + 6.08) s_k \in [0.044 s_k, 0.105 s_k]$. Since $s_k / s_{k-1} = g_k / g_{k-1} = \Lambda \in (1, 1 + 10^{-6})$ by (4.2),
  $$\frac{x_{\mathrm{next}} - p_{k-1}}{s_{k-1}} \in \bigl[0.044,\, 0.105(1 + 10^{-6})\bigr] = [0.044,\, 0.105000105] \subset \left[0,\, 0.12 + \frac{n + 1}{100 N}\right],$$
  $$\frac{v_{\mathrm{next}}}{h g_{k-1}} \in \bigl[-3.512(1 + 10^{-6}),\, -3.485\bigr] = [-3.512003512,\, -3.485] \subset [-3.6 - \eta_{n+1},\, -0.496].$$
  Hence $(x_{\mathrm{next}}, v_{\mathrm{next}}) \in \mathcal{B}_{k-1, n+1}^+ \subset \mathcal{S}_{k-1, n+1}$, with $k - 1 \ge K - n = K - (n + 1) + 1$.

This completes the induction and proves (4.5). Finally, for every $j \in \{0, \dots, N - 1\}$, applying (4.5) at $n = j + 1 \in \{1, \dots, N\}$ yields some $k \ge K - j \ge K - N + 1$ with $(X_{j, 1}, V_{j+1, 1}^{(a)}) \in \mathcal{S}_{k, j+1}$. Every point of $\mathcal{S}_{k, j+1}$ satisfies $(x - p_k)/s_k \ge -3.024 > -6.08 = -L$, so $X_{j, 1} > p_k - L s_k = p_{k-1} \ge p_{K - N} = \Lambda^{K - N} \ge R^{1/2}$. $\square$

---

## 5. Proofs of Theorem 1.1 and Corollary 1.2

*Proof of Theorem 1.1.* Fix $\kappa \ge \kappa_* = 10^8$ and $(h, \gamma) \in (0, \infty)^2$.

If $h \ge 2/\sqrt{\kappa}$, or if $0 < h < 2/\sqrt{\kappa}$ and $\gamma h \ge 10^{-3}$, let $U$ and $R_0 \ge \max(16, 4\sqrt{\kappa})$ be given by Lemma 3.1, and for each $m \ge 1$ set $R_m := R_0 + m$, $z_m := (R_m, 0, 0, 0)$, and $N_m := \lfloor 2 c_0 \kappa \log R_m \rfloor$. Then $|z_m| = R_m$, so Lemma 2.2(1) gives $W_2(\delta_{z_m}, \mu_U) \ge R_m / 2 \to \infty$ and $\lfloor c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U)) \rfloor \le N_m$. By Lemma 3.1 and Lemma 2.2(2), (1.2) holds for every $0 \le n \le N_m$.

Otherwise, $0 < h < 2/\sqrt{\kappa}$ and $0 < \gamma h < 10^{-3}$. Let $U$ and $K_0 \ge 2$ be given by Proposition 4.3, and for each $m \ge 1$ put $K := K_0 + m - 1$ and $z_m := z^{(K)}$. Since $R_K = \Lambda^K \ge \max(16, 4\sqrt{\kappa})$ with $\Lambda > 1$ and $R_K \le |z_m| \le 2 R_K$, Lemma 2.2(1) gives $W_2(\delta_{z_m}, \mu_U) \ge R_K / 2 \to \infty$ and $\lfloor c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U)) \rfloor \le \lfloor 2 c_0 \kappa \log R_K \rfloor = N_K - 1$. By Proposition 4.3 and Lemma 2.2(2), (1.2) holds for every $0 \le n \le N_K - 1$.

In both cases, for any $\varepsilon \in (0, 1/2)$ and $m \ge 1$, (1.2) shows that $\|\delta_{z_m}(M_{h, \gamma}^U)^n - \mu_U\|_{\mathrm{TV}} \ge \frac{1}{2} > \varepsilon$ for every integer $0 \le n \le \lfloor c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U)) \rfloor$. Because $t_{\mathrm{mix}}(z_m, \varepsilon; M_{h, \gamma}^U, \mu_U)$ lies in $\{0, 1, 2, \dots\} \cup \{+\infty\}$, it is at least $\lfloor c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U)) \rfloor + 1 > c_0 \kappa \log(1 + W_2(\delta_{z_m}, \mu_U))$, proving (1.3). $\square$

*Proof of Corollary 1.2.* Let $\mathfrak{t}$, $\tau$, $C \ge 1$, $a, b \ge 0$, $c > 0$, and $\kappa_0 > 1$ be given. Since $\lim_{\kappa \to \infty} \tau(\kappa)/\kappa = 0$, we may choose $\kappa \ge \max(\kappa_0, \kappa_*)$ such that
$$\frac{b\,\tau(\kappa)}{c} \le \frac{c_0}{2}\,\kappa$$
(which holds trivially if $b = 0$). Apply Theorem 1.1 to $\kappa$ and $(h_\kappa, \gamma_\kappa) = \mathfrak{t}(1, \kappa, 2)$ to obtain $U \in \mathcal{U}_\kappa^2$ and $(z_m)_{m \ge 1}$. Put $\varepsilon := \frac{1}{4} \in (0, 1/2)$ and $L_m := \log(1 + W_2(\delta_{z_m}, \mu_U))$. Since $4 C \kappa^a \ge 4 > 1$ and $\tau(\kappa), c > 0$, the quantity $A := \frac{\tau(\kappa)}{c}\log(4 C \kappa^a) + 1$ is strictly greater than $1$. Because $L_m \to \infty$, we may pick $m \ge 1$ such that $\frac{c_0}{2}\kappa L_m \ge A$, and set $z := z_m$. Then
$$n_* := \left\lceil \frac{\tau(\kappa)}{c} \log\left( \frac{C \kappa^a \bigl(1 + W_2(\delta_z, \mu_U)\bigr)^b}{\varepsilon} \right) \right\rceil < \frac{\tau(\kappa)}{c}\log(4 C \kappa^a) + \frac{b\,\tau(\kappa)}{c} L_m + 1 = A + \frac{b\,\tau(\kappa)}{c} L_m \le c_0 \kappa L_m.$$
By (1.3), $t_{\mathrm{mix}}(z, \varepsilon; M_\kappa^U, \mu_U) > c_0 \kappa L_m > n_*$, giving (1.4). Moreover, since $n_*$ is a positive integer with $n_* \le \lfloor c_0 \kappa L_m \rfloor$, (1.2) and the definition of $n_*$ yield
$$\bigl\|\delta_z (M_\kappa^U)^{n_*} - \mu_U\bigr\|_{\mathrm{TV}} \ge \frac{1}{2} > \varepsilon \ge C \kappa^a \bigl(1 + W_2(\delta_z, \mu_U)\bigr)^b \exp\left(-\frac{c n_*}{\tau(\kappa)}\right).$$
Since no uniqueness assumption on $\mu_U$ was used, this establishes option 1 of [6] and directly refutes option 2 of [6]. $\square$

---

## 6. Relation to earlier work and remaining scope

- **Comparison with unadjusted OBABO.** For unadjusted OBABO under numerically stable fixed-parameter tunings ($0 < h_\kappa < 2/\sqrt{\kappa}$), Bou-Rabee [1, Theorem 1.1 and Corollary 1.3(ii)] proved the analogous $\Omega(\kappa)$ cold-start non-acceleration theorem (extended to the other five standard Strang splittings in [1, Corollaries 6.4 and 6.7], and matched by an $O(\kappa)$ upper bound in [1, Corollary 1.3(i) and Theorem 5.1], building on the heavy-ball dichotomy of Goujaud–Taylor–Dieuleveut and the coupling/regularization bounds of Leimkuhler–Paulin–Whalley and Bou-Rabee–Cox–Schieven, as recalled in [1, Section 1]; see also Sharma [5] for unadjusted heavy-ball-structured samplers with additive noise). In [1, Section 7], Bou-Rabee posed the corresponding cold-start lower bound for Metropolized OBABO as an open problem, noting that the Metropolis filter and momentum reversal may break the attracting cycles of the unadjusted chain. Indeed, in the noise-free limit, any Ornstein–Uhlenbeck step with $\gamma > 0$ strictly lowers $H_U$ whenever $v \ne 0$, so no periodic cycle with a nonzero velocity can satisfy $\Delta H_U \le 0$ at every step. Theorem 1.1 confirms the conjectured lower bound by a different mechanism: instead of an attracting cycle, it uses the Metropolis rejection and velocity reversal themselves, driven by the positive trapezoidal error of velocity Verlet (Lemma 2.1) across narrow curvature bumps, to construct a self-resetting one-dimensional ratchet. It also covers the unstable and boundary regimes $h_\kappa \ge 2/\sqrt{\kappa}$ (where the unadjusted chain lacks an invariant law on $\frac{\kappa}{2}|x|^2$, whereas $M_{h, \gamma}^U$ still preserves $\mu_U$). Note that in Proposition 4.3 the chain is actually trapped in each cell while $|\tilde v|$ decays from near $3.5$ to near $1/2$ by roughly $\rho = e^{-\gamma h}$ per rejected step, though the proof only uses that the cell index drops by at most $1$ per step.

- **Comparison with warm-start and modified-sampler results.** In [2, Theorem 1], Bou-Rabee proved an $\tilde O(\sqrt{\kappa d} + \sqrt{L_H}(d/m)^{3/4})$ bound for OBABO adjusted with Neal's non-reversibly updated uniform under an $L_H$-Lipschitz Hessian assumption and a Gaussian warm start at an approximate minimizer (more generally, an initial law with finite $L^2(\mu_U)$ density ratio $M_2$, with step size and epoch length allowed to depend on $M_2$ and $L_H$); related warm-start acceleration was shown for Metropolis-adjusted randomized HMC in [3] and for the randomized midpoint discretization of underdamped Langevin dynamics in [4] (whose $\tilde O(\kappa^{5/6})$ rate from $\chi^2$-bounded initial laws is recalled in [1, Section 7] and [2, Section 1]). Note that the potential $u$ of Lemma 4.1 in fact has globally bounded third derivative, since $\delta_k$ increases geometrically for $k \ge 2$ and $\delta_1 = \frac{2\Lambda}{\kappa - 1} > \frac{2\alpha\Lambda^2}{\kappa - 1} = \delta_2 > 0$ (as $\alpha\Lambda < 1$); there is no contradiction with [2, Theorem 1] because Theorem 1.1 considers standard (fresh-uniform) Metropolized OBABO with $(h, \gamma)$ fixed independently of $U$ and $z$, evaluated from distant point-mass cold starts $W_2(\delta_{z_m}, \mu_U) \to \infty$ (cf. [2, Section 8]).

- **What remains open.** Theorem 1.1 and Corollary 1.2 settle the uniform cold-start question in [6] with a single separable potential per $(\kappa, h, \gamma)$, and the constants $\kappa_* = 10^8$ and $c_0 = 10^{-5}$ are not optimized. They do not address: (i) a matching $O(\kappa)$ uniform cold-start upper bound for standard Metropolized OBABO over $\mathcal{U}_\kappa^2$ (so whether the optimal worst-case cold-start scale is $\Theta(\kappa)$ or strictly slower remains open); (ii) warm-start mixing or cold starts with bounded initial distance $W_2(\delta_z, \mu_U) = O(1)$ (including the empirical $3/4$-power scaling in the condition number at the posterior mode reported for standard adjusted OBABO in [2, abstract]); (iii) tunings allowed to depend on $U$, $z$, or a global Hessian-Lipschitz constant $L_H$; or (iv) Metropolized OBABO with Neal's non-reversibly updated uniform from arbitrary point-mass cold starts (noted as open in [2, Section 8]).

- **What is ours vs. cited.** No external research theorem is invoked in the proof; only elementary calculus, Gaussian and uniform tail bounds, Markov's and Minkowski's inequalities, and induction are used. The exact Verlet energy-error identity (2.1) and its trapezoidal-rule form appear in [2, Lemma 2.1] and are re-proved in Lemma 2.1 for completeness. The short-step bound (2.3), the quadratic-regime bounds (Lemma 3.1), the geometric curvature-bump potential and ratchet analysis (Lemmas 4.1–4.2 and Proposition 4.3), Theorem 1.1, and Corollary 1.2 are proved directly above.

---

## References

All entries listed below were opened directly (earlier works of Goujaud–Taylor–Dieuleveut, Leimkuhler–Paulin–Whalley, Bou-Rabee–Cox–Schieven, and Neal are mentioned above only as recalled in [1] and [2]).

- [1] N. Bou-Rabee, *Provable Non-Acceleration of Standard Strang Splittings of Kinetic Langevin Dynamics*, arXiv:2608.25279v1 (2026) (Sections 1 and 7 consulted; theorem and corollary numbering in Sections 5 and 6 checked).
- [2] N. Bou-Rabee, *Persistence Pays: Square-root condition-number dependence for Metropolis-adjusted kinetic Langevin Monte Carlo with a non-reversibly updated accept/reject uniform*, arXiv:2610.35781v1 (2026) (abstract and Sections 1, 2, and 8 consulted).
- [3] N. Bou-Rabee, *Breaking Resonance: Square-root acceleration for Metropolis-adjusted randomized Hamiltonian Monte Carlo*, arXiv:2611.32322v1 (2026) (abstract and Section 1 excerpt consulted).
- [4] J. M. Altschuler, S. Chewi, and M. S. Zhang, *Shifted Composition IV: Toward Ballistic Acceleration for Log-Concave Sampling*, arXiv:2506.23062v3 (2025; v3 updated 2026) (abstract consulted; the $\tilde O(\kappa^{5/6})$ rate is recalled from [1, Section 7] and [2, Section 1]).
- [5] A. Sharma, *Stochastic counterpart of Nesterov's method for sampling and provable non-acceleration of samplers with heavy-ball structure*, arXiv:2611.26575v1 (2026) (abstract and Metropolis-related passages consulted).
- [6] Physics Commons problem PC-90699 (proposal issue #5618), *Does fixed-parameter Metropolized OBABO admit sublinear cold-start mixing over 2D smooth strongly convex potentials?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/5618`.
