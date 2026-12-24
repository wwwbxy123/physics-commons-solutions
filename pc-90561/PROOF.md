# Continuation of Fixed-Particle-Number Isotropic King Branches Through the First Binding-Energy Maximum

## 1. Setting and Main Theorem

We consider the static, spherically symmetric, asymptotically flat massive Einstein–Vlasov system in geometric units $G = c = 1$ with particle rest mass $1$. In Schwarzschild-type radial coordinates $(t, r, \vartheta, \varphi)$, the spacetime metric takes the form
$$
ds^2 = -e^{2\mu(r)}\,dt^2 + e^{2\lambda_g(r)}\,dr^2 + r^2\bigl(d\vartheta^2 + \sin^2\vartheta\,d\varphi^2\bigr), \qquad e^{-2\lambda_g(r)} = 1 - \frac{2m(r)}{r}, \qquad \lim_{r\to\infty}\mu(r) = 0. \tag{1.1}
$$
In the associated Cartesian coordinates $(t, x) \in \mathbb R \times \mathbb R^3$ with $r = |x|$, the spatial metric is
$$
g_{ij}(x) = \delta_{ij} + \frac{e^{2\lambda_g(r)} - 1}{r^2}\,x_i x_j, \qquad g_{00}(x) = -e^{2\mu(r)}, \qquad g_{0i}(x) = 0. \tag{1.2}
$$
For a future-directed unit-mass four-momentum $p^\alpha$ ($g_{\alpha\beta}p^\alpha p^\beta = -1$, $p^0 > 0$), introduce the orthonormalized spatial momentum $v \in \mathbb R^3$ by
$$
v^i = p^i + \frac{e^{\lambda_g(r)} - 1}{r^2}(x \cdot p)\,x^i, \qquad \varepsilon_v := \sqrt{1 + |v|^2}. \tag{1.3}
$$
Then $g_{ij}p^i p^j = |v|^2$, $p^0 = e^{-\mu(r)}\varepsilon_v$, and the conserved Killing particle energy is $E(r, v) := -p_0 = e^{\mu(r)}\varepsilon_v$. Because $\partial v / \partial p$ has eigenvalue $e^{\lambda_g(r)}$ along $x$ and $1$ on $x^\perp$, we have $\det(\partial v / \partial p) = e^{\lambda_g(r)}$ and $\sqrt{-\det g} = e^{\mu(r)+\lambda_g(r)}$, so the Lorentz-invariant mass-shell volume element is
$$
\sqrt{-\det g}\,\frac{dp^1\,dp^2\,dp^3}{-p_0} = \frac{dv}{\varepsilon_v}.
$$

Fix an amplitude $A_0 > 0$. For a shape parameter $a > 0$ and cutoff energy $E_0 > 0$, the isotropic King distribution function is
$$
f_{\kappa,a}(r, v) = \begin{cases}
A_0\bigl(\exp\bigl[a\bigl(1 - E(r, v)/E_0\bigr)\bigr] - 1\bigr), & E(r, v) < E_0,\\
0, & E(r, v) \ge E_0,
\end{cases} \tag{1.4}
$$
with central depth $\kappa := \log E_0 - \mu(0) > 0$. Define the relative potential $y(r) := \log E_0 - \mu(r)$, so that $y(0) = \kappa$ and $E(r, v)/E_0 = e^{-y(r)}\varepsilon_v$. For a compact star whose matter radius $R \in (0, \infty)$ is the first positive zero of $y$, the ADM mass, particle number, and binding fraction are
$$
M(\kappa, a) = m(R), \qquad N(\kappa, a) = 4\pi \int_0^R e^{\lambda_g(r)} r^2 \left(\int_{\mathbb R^3} f_{\kappa,a}(r, v)\,dv\right) dr, \qquad b(\kappa, a) = 1 - \frac{M(\kappa, a)}{N(\kappa, a)}. \tag{1.5}
$$

**Definition 1.1.** Given $A_0, \kappa, a > 0$, a *regular, compact, horizonless, asymptotically flat King equilibrium* consists of a cutoff $E_0 \in (0, 1)$, a radius $R \in (0, \infty)$, and radial functions $m, \mu, \lambda_g$ on $[0, \infty)$ such that:
1. $m(0) = 0$, $\lambda_g(0) = 0$, $\mu'(0) = \lambda_g'(0) = 0$, $0 < 2m(r) < r$ for all $r > 0$, and $e^{-2\lambda_g(r)} = 1 - 2m(r)/r$ for $r > 0$;
2. the Cartesian metric (1.2) belongs to $C^3(\mathbb R \times \mathbb R^3)$ (and is real-analytic on $\{|x| < R\}$ and $\{|x| > R\}$) and satisfies the Einstein equations $G_{\alpha\beta} = 8\pi T_{\alpha\beta}$ classically on $\mathbb R \times \mathbb R^3$, where $T^{\alpha\beta} = \int_{\mathbb R^3} p^\alpha p^\beta f_{\kappa,a}\,\varepsilon_v^{-1}\,dv$;
3. $y = \log E_0 - \mu$ satisfies $y(0) = \kappa$, $y(r) > 0$ on $[0, R)$, $y(R) = 0$, $y'(R) < 0$, and $y(r) < 0$ on $(R, \infty)$; for $r \ge R$, $m(r) = M := m(R) > 0$ and $e^{2\mu(r)} = e^{-2\lambda_g(r)} = 1 - 2M/r$ (in particular $\mu(\infty) = 0$ and the ADM mass equals $M$);
4. $f_{\kappa,a}$ in (1.4) is globally Lipschitz and compactly supported in $\mathbb R^3 \times \mathbb R^3$ with $\operatorname{supp}\rho = \{|x| \le R\}$, is constant along every future-directed unit-mass timelike geodesic, and solves the stationary Vlasov equation weakly (and almost everywhere).

Define the compact trapezoid $\mathcal T \subset \mathbb R^2$ and its exit boundary $\Gamma_{\mathrm{exit}}$ by
$$
\kappa_* := \frac{1}{2}, \qquad W_{\max}(\kappa) := \frac{79}{10} - \frac{17}{5}\kappa, \qquad \mathcal T := \bigl\{(\kappa, W) \in \mathbb R^2 : 0 \le \kappa \le \kappa_*,\ 0 \le W \le W_{\max}(\kappa)\bigr\}, \tag{1.6}
$$
$$
\Gamma_{\mathrm{exit}} := \Gamma_{\mathrm{top}} \cup \Gamma_{\mathrm{right}}, \qquad \Gamma_{\mathrm{top}} := \bigl\{(\kappa, W_{\max}(\kappa)) : 0 \le \kappa \le \kappa_*\bigr\}, \qquad \Gamma_{\mathrm{right}} := \bigl\{(\kappa_*, W) : 0 \le W \le W_{\max}(\kappa_*)\bigr\}. \tag{1.7}
$$
Note that $W_{\max}$ decreases linearly from $W_{\max}(0) = 79/10$ to $W_{\max}(1/2) = 31/5 > 0$.

Our main result answers PC-090561 [2] (Conjecture 8.3 of Lin and Wang [1]) in the affirmative by a self-contained computer-assisted proof.

**Theorem 1.2.** *Let $A_0 > 0$ and $N_{\mathrm{tar}} > 0$ be arbitrary, and set $\Lambda := (32\sqrt{2}\,\pi^2 A_0)^{1/2} N_{\mathrm{tar}}$. There exist constants $\kappa_b, \kappa_{\mathrm{end}}, \delta, \eta > 0$ with $0 < \kappa_b < \kappa_b + \delta \le \kappa_{\mathrm{end}} \le 1/2$ and a real-analytic function $a : (0, \kappa_{\mathrm{end}} + \eta) \to (0, \infty)$ with the following properties:*
1. *(Small-depth germ and uniqueness.)* *The map $\varsigma \mapsto a(\varsigma^2)$ on $(0, \sqrt{\kappa_{\mathrm{end}} + \eta})$ extends real-analytically across $\varsigma = 0$ to an open interval $(-\varsigma_0, \sqrt{\kappa_{\mathrm{end}} + \eta})$ (for some $\varsigma_0 > 0$) with value $0$ at $\varsigma = 0$, and*
   $$
   a(\kappa) = \Lambda^{-2}\widehat N(0, 0)^2 \sqrt{\kappa} + O(\kappa^{3/2}), \qquad \lim_{\kappa\downarrow 0} \sqrt{\kappa}\,a'(\kappa) = \frac{1}{2}\Lambda^{-2}\widehat N(0, 0)^2, \tag{1.8}
   $$
   *where $\widehat N(0, 0) > 0$ is the universal Newtonian linear-polytrope constant of Section 3. For every $\kappa \in (0, \kappa_{\mathrm{end}}]$, $a(\kappa)$ is the unique value in $(0, W_{\max}(\kappa)/(1 - e^{-\kappa})]$ satisfying $N(\kappa, a) = N_{\mathrm{tar}}$. In particular, $a$ coincides near $\kappa = 0$ with the unique small-$\kappa$ King equilibrium branch germ satisfying $a(\kappa) \to 0$ and $N(\kappa, a(\kappa)) = N_{\mathrm{tar}}$.*
2. *(Regular graph and persistence of $\partial_a N < 0$.)* *For every $\kappa \in (0, \kappa_{\mathrm{end}} + \eta)$, the pair $(\kappa, a(\kappa))$ determines a unique regular, compact, horizonless, asymptotically flat King equilibrium in the sense of Definition 1.1. The observables $R, M, E_0, N, b$ are real-analytic in $(\kappa, a)$ on an open neighborhood of the graph $\{(\kappa, a(\kappa)) : \kappa \in (0, \kappa_{\mathrm{end}} + \eta)\}$, and throughout $(0, \kappa_{\mathrm{end}} + \eta)$,*
   $$
   N(\kappa, a(\kappa)) = N_{\mathrm{tar}}, \qquad \partial_a N(\kappa, a(\kappa)) < 0. \tag{1.9}
   $$
   *Moreover, for every $\kappa \in (0, \kappa_{\mathrm{end}}]$, one has $a(\kappa)(1 - e^{-\kappa}) \le W_{\max}(\kappa)$, $2m(r)/r \le 2/5$ for all $r > 0$, and $-\frac{a(\kappa)}{N_{\mathrm{tar}}}\partial_a N(\kappa, a(\kappa)) \ge 2/5$.*
3. *(First strict binding-energy maximum.)* *The real-analytic function $\widehat b(\kappa) := b(\kappa, a(\kappa))$ satisfies $\lim_{\kappa\downarrow 0}\widehat b(\kappa) = 0$, $\lim_{\kappa\downarrow 0}\widehat b'(\kappa) = \beta(0, 0) \ge 6/25 > 0$, and $\widehat b'(\kappa_{\mathrm{end}}) < 0$. It is strictly increasing on $(0, \kappa_b]$ and strictly decreasing on $[\kappa_b, \kappa_b + \delta]$. In particular, $\kappa_b$ is the first local maximum (weak or strict) of $\widehat b$ on $(0, \kappa_{\mathrm{end}} + \eta)$, it is a strict local maximum with $\widehat b(\kappa_b) > 0$, and the branch continues on the nonempty interval $(\kappa_b, \kappa_{\mathrm{end}} + \eta)$ beyond $\kappa_b$.*

*Proof outline.* Introducing the scaled concentration parameter $W := a(1 - e^{-\kappa})$ and rescaling the radial ODE (Section 3) removes $A_0$ and both singular limits $\kappa \downarrow 0$ and $W \downarrow 0$, yielding $N(\kappa, a) = (32\sqrt{2}\,\pi^2 A_0)^{-1/2}\kappa^{3/4}W^{-1/2}\widehat N(\kappa, W)$ and $b(\kappa, a) = \kappa\beta(\kappa, W)$. A two-phase formulation—a center integral equation in $\tau = \xi^2$ and a fixed-endpoint shell ODE in $s = \sqrt{u}$ (Section 4)—together with a certified interval-arithmetic computation on $\mathcal T$ (Section 5, Proposition 5.4) establishes that $\widehat N$ and $\beta$ are real-analytic on an open neighborhood of $\mathcal T$, that every point of $\mathcal T$ gives a compact horizonless star with $2m/r \le 2/5$, that $G_N := \frac{1}{2} - W\partial_W\log\widehat N \ge 2/5$ on $\mathcal T$, that $\beta(0, 0) \ge 6/25$, and that the slope numerator $J = G_N \widehat b'$ satisfies $J \le -1/100$ on $\Gamma_{\mathrm{exit}}$. For every $\Lambda > 0$, the level curve $\kappa^{3/4}W^{-1/2}\widehat N(\kappa, W) = \Lambda$ enters $\mathcal T$ at $(0, 0)$ with positive $\widehat b'$, stays a unique real-analytic graph over $\kappa$ until its first exit point on $\Gamma_{\mathrm{exit}}$ where $\widehat b' < 0$, and therefore crosses a first strict local maximum strictly before exiting (Section 6).

---

## 2. Static Spherical Einstein–Vlasov Reduction

Fix $A_0, a > 0$ and write $\Phi_0(w) := A_0(e^{a(1-w)} - 1)$, so $\Phi_0 \in C^\infty(\mathbb R)$, $\Phi_0(1) = 0$, and $\Phi_0(w) > 0$ for $w < 1$. Because $f_{\kappa,a}(r, v) = \Phi_0(e^{-y(r)}\varepsilon_v)\mathbf 1_{\{\varepsilon_v < e^{y(r)}\}}$ depends on $v$ only through $|v|$, the macroscopic moments
$$
n(y) := \int_{\mathbb R^3} f\,dv, \qquad \rho(y) := \int_{\mathbb R^3} \varepsilon_v f\,dv, \qquad p(y) := \frac{1}{3}\int_{\mathbb R^3} \frac{|v|^2}{\varepsilon_v} f\,dv \tag{2.1}
$$
vanish identically for $y \le 0$. For $y > 0$, passing to spherical coordinates in $v$ and substituting $\varepsilon = \sqrt{1 + |v|^2}$ (so $|v|\,d|v| = \varepsilon\,d\varepsilon$ and $4\pi |v|^2\,d|v| = 4\pi \varepsilon\sqrt{\varepsilon^2 - 1}\,d\varepsilon$) gives
$$
\begin{aligned}
n(y) &= 4\pi \int_1^{e^y} \varepsilon\sqrt{\varepsilon^2 - 1}\,\Phi_0(e^{-y}\varepsilon)\,d\varepsilon,\\
\rho(y) &= 4\pi \int_1^{e^y} \varepsilon^2\sqrt{\varepsilon^2 - 1}\,\Phi_0(e^{-y}\varepsilon)\,d\varepsilon,\\
p(y) &= \frac{4\pi}{3} \int_1^{e^y} (\varepsilon^2 - 1)^{3/2}\,\Phi_0(e^{-y}\varepsilon)\,d\varepsilon.
\end{aligned} \tag{2.2}
$$
For $y > 0$, all three integrands are strictly positive on $(1, e^y)$, so $n(y), \rho(y), p(y) > 0$.

**Lemma 2.1 (Moment regularity and hydrostatic identity).** *For every $A_0, a > 0$, the functions $n, \rho$ belong to $C^2(\mathbb R)$, $p$ belongs to $C^3(\mathbb R)$, all three are real-analytic on $(0, \infty)$ and vanish on $(-\infty, 0]$, and*
$$
p'(y) = \rho(y) + p(y) \qquad \text{for all } y \in \mathbb R. \tag{2.3}
$$

*Proof.* For $y > 0$, set $\alpha = e^y - 1 > 0$ and substitute $\varepsilon = 1 + \alpha t^2$ ($t \in [0, 1]$). Then $d\varepsilon = 2\alpha t\,dt$, $\varepsilon^2 - 1 = 2\alpha t^2(1 + \frac{\alpha}{2}t^2)$, and $1 - e^{-y}\varepsilon = (1 - e^{-y})(1 - t^2)$. Writing the entire function
$$
\varphi_1(z) := \int_0^1 e^{\vartheta z}\,d\vartheta = \sum_{j=0}^\infty \frac{z^j}{(j+1)!} \qquad \bigl(\varphi_1(z) = (e^z - 1)/z \text{ for } z \ne 0\bigr), \tag{2.4}
$$
we have $\alpha = y\varphi_1(y)$, $1 - e^{-y} = y\varphi_1(-y)$, and $\Phi_0(e^{-y}\varepsilon) = A_0 a y\varphi_1(-y)(1 - t^2)\varphi_1(a(1 - e^{-y})(1 - t^2))$. Substituting into (2.2) yields, for all $y > 0$,
$$
n(y) = y^{5/2} H_n(y), \qquad \rho(y) = y^{5/2} H_\rho(y), \qquad p(y) = y^{7/2} H_p(y),
$$
where
$$
\begin{aligned}
H_n(y) &= 8\sqrt{2}\,\pi A_0 a\,\varphi_1(y)^{3/2}\varphi_1(-y)\int_0^1 t^2(1-t^2)(1+\alpha t^2)\sqrt{1+\tfrac{\alpha}{2}t^2}\,\varphi_1\bigl(a(1-e^{-y})(1-t^2)\bigr)\,dt,\\
H_\rho(y) &= 8\sqrt{2}\,\pi A_0 a\,\varphi_1(y)^{3/2}\varphi_1(-y)\int_0^1 t^2(1-t^2)(1+\alpha t^2)^2\sqrt{1+\tfrac{\alpha}{2}t^2}\,\varphi_1\bigl(a(1-e^{-y})(1-t^2)\bigr)\,dt,\\
H_p(y) &= \frac{16\sqrt{2}\,\pi}{3} A_0 a\,\varphi_1(y)^{5/2}\varphi_1(-y)\int_0^1 t^4(1-t^2)\bigl(1+\tfrac{\alpha}{2}t^2\bigr)^{3/2}\,\varphi_1\bigl(a(1-e^{-y})(1-t^2)\bigr)\,dt.
\end{aligned}
$$
For every real $y \in \mathbb R$, we have $\varphi_1(y) > 0$ and $1 + \frac{\alpha}{2}t^2 = 1 - \frac{1}{2}t^2 + \frac{1}{2}e^y t^2 \ge \frac{1}{2} > 0$ for all $t \in [0, 1]$. Hence $H_n, H_\rho, H_p$ extend holomorphically to an open complex neighborhood of $\mathbb R$ and are real-analytic on $\mathbb R$. Since $y_+^{5/2} \in C^2(\mathbb R)$ (with second derivative $\frac{15}{4}y_+^{1/2}$), $y_+^{7/2} \in C^3(\mathbb R)$ (with third derivative $\frac{105}{8}y_+^{1/2}$), and both are real-analytic on $(0, \infty)$, the regularity assertions follow.

For (2.3), when $y > 0$, differentiating the third integral in (2.2) under the integral sign gives no boundary term at $\varepsilon = e^y$ because $\Phi_0(1) = 0$:
$$
p'(y) = \frac{4\pi}{3}\int_1^{e^y} (\varepsilon^2 - 1)^{3/2}(-e^{-y}\varepsilon)\Phi_0'(e^{-y}\varepsilon)\,d\varepsilon = -\frac{4\pi}{3}\int_1^{e^y} \varepsilon(\varepsilon^2 - 1)^{3/2}\frac{d}{d\varepsilon}\bigl[\Phi_0(e^{-y}\varepsilon)\bigr]\,d\varepsilon.
$$
Integrating by parts, the boundary terms vanish at $\varepsilon = 1$ (since $(\varepsilon^2 - 1)^{3/2} = 0$) and at $\varepsilon = e^y$ (since $\Phi_0(1) = 0$). Using $\frac{d}{d\varepsilon}[\varepsilon(\varepsilon^2 - 1)^{3/2}] = (\varepsilon^2 - 1)^{3/2} + 3\varepsilon^2\sqrt{\varepsilon^2 - 1}$, we obtain $p'(y) = p(y) + \rho(y)$. For $y < 0$ both sides vanish, and at $y = 0$ equality holds by continuity of $p', \rho, p$. $\square$

Consider the static Tolman–Oppenheimer–Volkoff (TOV) initial-value problem
$$
m'(r) = 4\pi r^2 \rho(y(r)), \qquad y'(r) = -\frac{m(r)/r^2 + 4\pi r p(y(r))}{1 - 2m(r)/r}, \qquad m(0) = 0, \quad y(0) = \kappa. \tag{2.5}
$$

**Lemma 2.2 (Equivalence with the static Einstein–Vlasov system).** *Fix $A_0, \kappa, a > 0$. Suppose $(m, y) \in C([0, R])^2 \cap C^1((0, R))^2$ solves (2.5) on $(0, R)$ for some $R \in (0, \infty)$, with $y > 0$ on $[0, R)$, $y(R) = 0$, $2m(r) < r$ on $(0, R]$, and such that $y(r)$ and $m(r)/r^3$ are real-analytic functions of $r^2$ on $[0, r_0^2)$ for some $r_0 \in (0, R)$. Set $M := m(R)$, $E_0 := \sqrt{1 - 2M/R}$, extend $m(r) := M$ and $y(r) := \log E_0 - \frac{1}{2}\log(1 - 2M/r)$ for $r \ge R$, and define $\mu(r) := \log E_0 - y(r)$ and $\lambda_g(r) := -\frac{1}{2}\log(1 - 2m(r)/r)$ for $r > 0$ (with $\lambda_g(0) := 0$). Then $(E_0, R, m, \mu, \lambda_g)$ is a regular, compact, horizonless, asymptotically flat King equilibrium, with $y'(R) = -M/(R(R - 2M)) < 0$ and $\sup_{r>0} 2m(r)/r = \sup_{0 < r \le R} 2m(r)/r$. Conversely, every regular, compact, horizonless, asymptotically flat King equilibrium with parameters $(A_0, \kappa, a)$ satisfies (2.5) on $(0, R)$ and has $E_0 = \sqrt{1 - 2m(R)/R}$.*

*Proof.* Since $\rho(y(r)) > 0$ on $[0, R)$, $m(r) = 4\pi \int_0^r \tilde r^2 \rho(y(\tilde r))\,d\tilde r > 0$ for all $r \in (0, R]$; in particular $M = m(R) > 0$. Since $2M < R$, we have $E_0 = \sqrt{1 - 2M/R} \in (0, 1)$, and for $r > R$ we have $0 < 2m(r)/r = 2M/r < 2M/R < 1$, proving the compactness bound and $\sup_{r>0} 2m(r)/r = \sup_{0<r\le R} 2m(r)/r$. On $(R, \infty)$, $1 - 2M/r > 1 - 2M/R = E_0^2$, so $y(r) < 0$, $\rho(y(r)) = p(y(r)) = 0$, $m'(r) = 0$, and $y'(r) = -M/(r(r - 2M)) = -(m/r^2)/(1 - 2m/r)$. As $r \uparrow R$, $m'(r) \to 0$ and $y'(r) \to -M/(R(R - 2M)) < 0$ by continuity of $\rho, p$ and $\rho(0) = p(0) = 0$. By the mean value theorem, $(m, y) \in C^1((0, \infty))^2$ and solves (2.5) on all of $(0, \infty)$.

By Lemma 2.1, $\rho \in C^2(\mathbb R)$ and $p \in C^3(\mathbb R)$. Bootstrapping (2.5) on $(0, \infty)$ (where $1 - 2m/r > 0$) gives $(m, y) \in C^2((0, \infty))^2$ and then $m \in C^3((0, \infty))$, $y \in C^4((0, \infty))$. Hence $\lambda_g \in C^3((0, \infty))$ and $\mu \in C^4((0, \infty))$. On $(0, R)$, $y > 0$ so $\rho, p$ are real-analytic and $(m, y)$ is real-analytic in $r$; on $(R, \infty)$, $m = M$ and $\mu, \lambda_g$ are explicitly real-analytic in $r$. On $[0, r_0)$, writing $q_3(r^2) := m(r)/r^3$ (real-analytic in $r^2$), we have
$$
\frac{e^{2\lambda_g(r)} - 1}{r^2} = \frac{2 q_3(r^2)}{1 - 2 r^2 q_3(r^2)}, \qquad \lambda_g(r) = -\frac{1}{2}\log\bigl(1 - 2 r^2 q_3(r^2)\bigr),
$$
both real-analytic in $r^2 = |x|^2$, as is $\mu(r) = \log E_0 - y(r)$. Thus $\lambda_g(0) = 0$, $\mu'(0) = \lambda_g'(0) = 0$, and the Cartesian metric (1.2) belongs to $C^3(\mathbb R \times \mathbb R^3)$ and is real-analytic on $\{|x| < R\}$ and $\{|x| > R\}$.

For the Einstein equations, on $r > 0$ (and $\sin\vartheta \ne 0$) the standard Einstein tensor of (1.1) has vanishing off-diagonal components and diagonal mixed components
$$
\begin{aligned}
G^t{}_t &= -\frac{1 - e^{-2\lambda_g}(1 - 2r\lambda_g')}{r^2} = -\frac{2m'}{r^2},\\
G^r{}_r &= \frac{e^{-2\lambda_g}(1 + 2r\mu') - 1}{r^2},\\
G^\vartheta{}_\vartheta = G^\varphi{}_\varphi &= e^{-2\lambda_g}\left(\mu'' + (\mu')^2 - \mu'\lambda_g' + \frac{\mu' - \lambda_g'}{r}\right).
\end{aligned} \tag{2.6}
$$
Since $f_{\kappa,a}$ is isotropic in $v$, in the orthonormal frame $(e^{-\mu}\partial_t, e^{-\lambda_g}\partial_r, r^{-1}\partial_\vartheta, (r\sin\vartheta)^{-1}\partial_\varphi)$ we have $T^{\hat 0\hat 0} = \rho(y)$, $T^{\hat 0\hat i} = 0$, and $T^{\hat i\hat j} = p(y)\delta^{ij}$, so $T^t{}_t = -\rho(y)$, $T^r{}_r = T^\vartheta{}_\vartheta = T^\varphi{}_\varphi = p(y)$, and all off-diagonal components vanish. From (2.5) and $\mu' = -y'$, $G^t{}_t = -8\pi\rho(y)$ and
$$
G^r{}_r = \frac{(1 - 2m/r) + 2r(m/r^2 + 4\pi r p(y)) - 1}{r^2} = 8\pi p(y).
$$
For the tangential component, write $P(r) := p(y(r))$ and $D(r) := e^{-2\lambda_g(r)} = 1 - 2m/r$, so $D' = -2\lambda_g' D = \frac{2m}{r^2} - 8\pi r\rho(y)$ and $D(1 + 2r\mu') = 1 + 8\pi r^2 P$. Differentiating the latter gives
$$
D'(1 + 2r\mu') + D(2\mu' + 2r\mu'') = 16\pi r P + 8\pi r^2 P'.
$$
Dividing by $2r$ and substituting $D' = -2\lambda_g' D$ yields
$$
D\left(\mu'' - \mu'\lambda_g' + \frac{\mu' - \lambda_g'}{r}\right) - \mu'\lambda_g' D = 8\pi P + 4\pi r P'.
$$
On the other hand, adding $G^r{}_r - G^t{}_t = 8\pi(\rho(y) + P)$ gives $\frac{2}{r}D(\mu' + \lambda_g') = 8\pi(\rho(y) + P)$, i.e., $D(\mu' + \lambda_g') = 4\pi r(\rho(y) + P)$. Multiplying by $\mu'$ and adding to the previous identity produces
$$
G^\vartheta{}_\vartheta = 8\pi P + 4\pi r\bigl(P' + (\rho(y) + P)\mu'\bigr) = 8\pi P,
$$
since $P' = p'(y)y' = -(\rho(y) + P)\mu'$ by (2.3). By spherical symmetry and continuity of $G_{\alpha\beta}$ and $T_{\alpha\beta}$ (as $g \in C^3$ and $\rho(y), p(y) \in C^2$), $G_{\alpha\beta} = 8\pi T_{\alpha\beta}$ holds everywhere on $\mathbb R \times \mathbb R^3$, including the polar axis and $x = 0$.

For the ADM mass, on $r > R$ write $h(r) := e^{2\lambda_g(r)} - 1 = \frac{2M}{r - 2M}$. Then $g_{jj} = 3 + h(r)$, $\partial_i g_{jj}\,(x_i/r) = h'(r)$, and $\partial_j(h(r)x_i x_j/r^2)\,(x_i/r) = h'(r) + 2h(r)/r$, so
$$
M_{\mathrm{ADM}} = \frac{1}{16\pi}\lim_{r\to\infty}\int_{|x|=r} (\partial_j g_{ij} - \partial_i g_{jj})\frac{x_i}{r}\,dS = \frac{1}{16\pi}\lim_{r\to\infty} 4\pi r^2 \cdot \frac{2h(r)}{r} = M.
$$

For the Vlasov equation, since $y'(r) < 0$ on $(0, \infty)$ we have $y(r) \le \kappa$ everywhere, so $E(r, v) < E_0$ implies $r < R$ and $1 + |v|^2 < e^{2y(r)} \le e^{2\kappa}$. Thus $\operatorname{supp} f_{\kappa,a} \subset \{|x| \le R,\ |v| \le \sqrt{e^{2\kappa} - 1}\}$ is compact, and $\operatorname{supp}\rho = \{|x| \le R\}$. Since $E(x, v) = e^{\mu(|x|)}\varepsilon_v$ is $C^3$ and $\Phi(E) := A_0(e^{a(1 - E/E_0)} - 1)_+$ is Lipschitz on $[0, \infty)$, $f_{\kappa,a}$ is globally Lipschitz and in $W^{1,\infty}_c(\mathbb R^6)$. Because $\partial_t$ is a Killing vector field of $g$, $E = -g(\dot\gamma, \partial_t)$ is constant along every future-directed unit-mass timelike geodesic $\gamma$, so $f_{\kappa,a}$ is constant along every characteristic. In canonical phase-space coordinates $(x, p_\flat) \in \mathbb R^3 \times \mathbb R^3$ ($p_i = g_{ij}p^j$), the Hamiltonian $\mathcal H(x, p_\flat) = e^{\mu(|x|)}\sqrt{1 + g^{ij}(x)p_i p_j} = E$ is $C^3$, and the geodesic transport vector field $Z_{\mathcal H} = (\nabla_{p_\flat}\mathcal H, -\nabla_x\mathcal H)$ is $C^2$ and divergence-free. Choosing smooth $\Phi_\epsilon$ vanishing on $[E_0 + 1, \infty)$ and converging uniformly to $\Phi$ on $[0, E_0 + 1]$, for every $\psi \in C_c^1(\mathbb R^6)$ we have $\int \Phi_\epsilon(\mathcal H) Z_{\mathcal H}\psi\,dx\,dp_\flat = -\int \Phi_\epsilon'(\mathcal H) Z_{\mathcal H}(\mathcal H)\psi\,dx\,dp_\flat = 0$; letting $\epsilon \downarrow 0$ yields $\int f_{\kappa,a} Z_{\mathcal H}\psi\,dx\,dp_\flat = 0$, and $Z_{\mathcal H} f_{\kappa,a} = 0$ almost everywhere (since $f_{\kappa,a} \in W^{1,\infty}_c$ and $Z_{\mathcal H}\mathcal H = 0$). Equivalently, on spherically symmetric functions in the $(x, v)$ coordinates of (1.3), for $X = e^{\mu-\lambda_g}v/\varepsilon_v$ and $V = -e^{\mu-\lambda_g}\varepsilon_v\nabla_x\mu$, one has $X\cdot\nabla_x E + V\cdot\nabla_v E = 0$ and $\nabla_x\cdot(e^{\lambda_g}X) + \nabla_v\cdot(e^{\lambda_g}V) = 0$, so $X\cdot\nabla_x f_{\kappa,a} + V\cdot\nabla_v f_{\kappa,a} = 0$ almost everywhere and weakly against $e^{\lambda_g}\,dx\,dv$.

Conversely, for any equilibrium in Definition 1.1, $G^t{}_t = -8\pi\rho(y)$ and $G^r{}_r = 8\pi p(y)$ in (2.6) directly yield (2.5) on $(0, R)$ with $m(0) = 0$ and $y(0) = \kappa$, and $y(R) = 0$ together with $e^{2\mu(R)} = 1 - 2m(R)/R$ yields $E_0 = e^{\mu(R)} = \sqrt{1 - 2m(R)/R}$. $\square$

---

## 3. Uniform Rescaling and Exact Moment Representation

For $\kappa > 0$ and $a > 0$, define the scaled concentration parameter and normalized potential
$$
W := a(1 - e^{-\kappa}) = a\kappa\varphi_1(-\kappa) > 0, \qquad u := \frac{y}{\kappa}, \qquad s := \sqrt{u} \quad (u \ge 0). \tag{3.1}
$$
For $(u, \kappa, W)$ with $\varphi_1(-\kappa) \ne 0$, set
$$
z(u, \kappa) := u\,\frac{\varphi_1(-\kappa u)}{\varphi_1(-\kappa)}, \qquad \gamma(u, \kappa) := \frac{1}{2}\kappa u\,\varphi_1(\kappa u), \qquad \zeta(u, \kappa, W) := W z(u, \kappa). \tag{3.2}
$$
When $\kappa \ne 0$, we have $\gamma = \frac{1}{2}(e^{\kappa u} - 1)$ and $z = (1 - e^{-\kappa u})/(1 - e^{-\kappa})$. Moreover, the cancellation-free identity
$$
z(u, \kappa) - 1 = -(1 - u)\,e^{-\kappa u}\,\frac{\varphi_1(-\kappa(1 - u))}{\varphi_1(-\kappa)} \tag{3.3}
$$
holds for all $\kappa \ne 0$ because $(1 - e^{-\kappa u}) - (1 - e^{-\kappa}) = -e^{-\kappa u}(1 - e^{-\kappa(1-u)}) = -\kappa(1 - u)e^{-\kappa u}\varphi_1(-\kappa(1-u))$, and at $\kappa = 0$ by continuity (both sides equal $u - 1$).

For each integer $\ell \ge 0$ and $\zeta \in \mathbb C$, define the entire Gaussian moment
$$
L_\ell(\zeta) := \int_0^1 t^{2\ell} e^{-\zeta t^2}\,dt. \tag{3.4}
$$
Define the binomial coefficients $b_m := \binom{1/2}{m}$ by $b_0 = 1$ and $b_m = b_{m-1}\frac{3 - 2m}{2m}$ ($m \ge 1$), set $b_{-1} := 0$, and put
$$
c_m := b_m + 2b_{m-1}, \qquad d_m := b_m + b_{m-1}, \qquad \alpha_m^{(n)} := \frac{2c_m}{2m+3}, \qquad \alpha_m^{(k)} := \frac{2c_m}{2m+5}, \qquad \alpha_m^{(p)} := \frac{2d_m}{2m+5}. \tag{3.5}
$$
(Note that $d_m = \binom{3/2}{m}$ and $\alpha_m^{(n)} = \frac{2}{3}d_m$.) For $|\gamma| < 1$ and $\zeta \in \mathbb C$, define
$$
G_n(\gamma, \zeta) := \sum_{m=0}^\infty \alpha_m^{(n)} \gamma^m L_{m+2}(\zeta), \qquad G_k(\gamma, \zeta) := \sum_{m=0}^\infty \alpha_m^{(k)} \gamma^m L_{m+3}(\zeta), \qquad G_p(\gamma, \zeta) := \sum_{m=0}^\infty \alpha_m^{(p)} \gamma^m L_{m+3}(\zeta). \tag{3.6}
$$

**Lemma 3.1 (Properties of $\varphi_1$, $L_\ell$, and $G_n, G_k, G_p$).**
1. *For every integer $d \ge 0$, $\varphi_1^{(d)}(x) = \int_0^1 \vartheta^d e^{\vartheta x}\,d\vartheta = \sum_{j=0}^\infty \frac{x^j}{j!(j+d+1)}$ is strictly increasing on $\mathbb R$. For every $x \in [-1, 1]$ and integer $P \ge 1$,*
   $$
   \left|\varphi_1^{(d)}(x) - \sum_{j=0}^{P-1} \frac{x^j}{j!(j+d+1)}\right| \le \frac{e}{P!} < \frac{3}{P!}. \tag{3.7}
   $$
2. *For every integer $\ell \ge 0$ and $\zeta \in \mathbb C$, $L_\ell$ is entire, satisfies $L_\ell^{(q)}(\zeta) = (-1)^q L_{\ell+q}(\zeta)$ for all $q \ge 0$, and obeys the backward recurrence*
   $$
   L_\ell(\zeta) = \frac{e^{-\zeta} + 2\zeta L_{\ell+1}(\zeta)}{2\ell + 1}. \tag{3.8}
   $$
   *For all $\zeta \in \mathbb R$, $L_\ell$ is strictly decreasing and $0 < L_\ell(\zeta) \le \frac{\max(1, e^{-\zeta})}{2\ell + 1}$.*
3. *The series (3.6) converge uniformly on compact subsets of $\{|\gamma| < 1\} \times \mathbb C$ and define holomorphic functions there. For every $G \in \{G_n, G_k, G_p\}$ (with corresponding coefficients $\alpha_m$ and index shift $\ell_0 \in \{2, 3\}$), every pair of integers $p, q \ge 0$, every integer $M_{\mathrm{ord}} \ge \max(2, p)$, every $\gamma \in (-1, 1)$, and every $\zeta \in \mathbb R$,*
   $$
   \partial_\gamma^p \partial_\zeta^q G(\gamma, \zeta) = (-1)^q \sum_{m=p}^\infty \alpha_m \frac{m!}{(m-p)!} \gamma^{m-p} L_{m+\ell_0+q}(\zeta), \tag{3.9}
   $$
   *and the truncation remainder satisfies*
   $$
   \left|\sum_{m=M_{\mathrm{ord}}}^\infty \alpha_m \frac{m!}{(m-p)!} \gamma^{m-p} L_{m+\ell_0+q}(\zeta)\right| \le \frac{6\,|b_{M_{\mathrm{ord}}-1}|\,\max(1, e^{-\zeta})}{(2M_{\mathrm{ord}}+3)(2M_{\mathrm{ord}}+5)} \cdot \frac{M_{\mathrm{ord}}!}{(M_{\mathrm{ord}}-p)!}\,\frac{|\gamma|^{M_{\mathrm{ord}}-p}}{(1 - |\gamma|)^{p+1}}. \tag{3.10}
   $$
4. *For all $\gamma \in [0, 1)$ and $\zeta \in \mathbb R$, we have $G_n(\gamma, \zeta) > 0$, $G_k(\gamma, \zeta) > 0$, and $G_p(\gamma, \zeta) > 0$. Moreover, for all $A_0, \kappa, a > 0$ and $u = s^2 > 0$ with $\gamma(u, \kappa) < 1$, setting $C_0 := 8\sqrt{2}\,\pi$ and*
   $$
   \begin{aligned}
   \check n(s; \kappa, W) &:= s^5 \varphi_1(\kappa u)^{3/2}\frac{\varphi_1(-\kappa u)}{\varphi_1(-\kappa)}\,G_n(\gamma, \zeta),\\
   \check k(s; \kappa, W) &:= s^7 \varphi_1(\kappa u)^{5/2}\frac{\varphi_1(-\kappa u)}{\varphi_1(-\kappa)}\,G_k(\gamma, \zeta),\\
   \check\rho(s; \kappa, W) &:= \check n(s; \kappa, W) + \kappa \check k(s; \kappa, W),\\
   \check p(s; \kappa, W) &:= \frac{2}{3} s^7 \varphi_1(\kappa u)^{5/2}\frac{\varphi_1(-\kappa u)}{\varphi_1(-\kappa)}\,G_p(\gamma, \zeta),
   \end{aligned} \tag{3.11}
   $$
   *the physical moments (2.1) at $y = \kappa u$ satisfy*
   $$
   \begin{aligned}
   n(\kappa u) &= C_0 A_0 W \kappa^{3/2} e^\zeta \check n, & \rho(\kappa u) - n(\kappa u) &= C_0 A_0 W \kappa^{5/2} e^\zeta \check k,\\
   \rho(\kappa u) &= C_0 A_0 W \kappa^{3/2} e^\zeta \check\rho, & p(\kappa u) &= C_0 A_0 W \kappa^{5/2} e^\zeta \check p.
   \end{aligned} \tag{3.12}
   $$

*Proof.* (1) Differentiating (2.4) under the integral sign gives $\varphi_1^{(d)}(x) = \int_0^1 \vartheta^d e^{\vartheta x}\,d\vartheta$, which is strictly increasing on $\mathbb R$ since $\vartheta^d > 0$ on $(0, 1]$ and $\varphi_1^{(d+1)}(x) > 0$. Expanding $e^{\vartheta x}$ and integrating termwise yields the series. For $|x| \le 1$, since $j + d + 1 \ge 1$ and $(P + r)! \ge P!\,r!$,
$$
\left|\sum_{j=P}^\infty \frac{x^j}{j!(j+d+1)}\right| \le \sum_{r=0}^\infty \frac{1}{(P+r)!} \le \frac{1}{P!}\sum_{r=0}^\infty \frac{1}{r!} = \frac{e}{P!} < \frac{3}{P!}.
$$

(2) Expanding $e^{-\zeta t^2}$ gives $L_\ell(\zeta) = \sum_{j=0}^\infty \frac{(-\zeta)^j}{j!(2\ell+2j+1)}$, converging uniformly on compact subsets of $\mathbb C$, so $L_\ell$ is entire; differentiating under the integral sign gives $L_\ell'(\zeta) = -L_{\ell+1}(\zeta)$ and inductively $L_\ell^{(q)}(\zeta) = (-1)^q L_{\ell+q}(\zeta)$. Integrating by parts yields
$$
L_\ell(\zeta) = \left[\frac{t^{2\ell+1}}{2\ell+1}e^{-\zeta t^2}\right]_0^1 + \frac{2\zeta}{2\ell+1}\int_0^1 t^{2\ell+2}e^{-\zeta t^2}\,dt = \frac{e^{-\zeta} + 2\zeta L_{\ell+1}(\zeta)}{2\ell+1}.
$$
For $\zeta \in \mathbb R$ and $t \in [0, 1]$, $0 < e^{-\zeta t^2} \le \max(1, e^{-\zeta})$, giving $0 < L_\ell(\zeta) \le \max(1, e^{-\zeta})/(2\ell+1)$ and $L_\ell'(\zeta) = -L_{\ell+1}(\zeta) < 0$.

(3) For every $m \ge 1$, $|b_{m+1}/b_m| = (2m - 1)/(2m + 2) < 1$, so $|b_m|$ is strictly decreasing for $m \ge 1$. Hence for all $m \ge M_{\mathrm{ord}} \ge 2$, $|b_m| \le |b_{m-1}| \le |b_{M_{\mathrm{ord}}-1}|$, which implies $|c_m| \le 3|b_{M_{\mathrm{ord}}-1}|$, $|d_m| \le 2|b_{M_{\mathrm{ord}}-1}| \le 3|b_{M_{\mathrm{ord}}-1}|$, and $|\alpha_m| \le 6|b_{M_{\mathrm{ord}}-1}|/(2M_{\mathrm{ord}}+3)$. Since $|L_\ell(\zeta)| \le e^{\max(0, -\operatorname{Re}\zeta)}/(2\ell+1)$ for all $\zeta \in \mathbb C$, the Weierstrass $M$-test gives uniform convergence on compact subsets of $\{|\gamma| < 1\} \times \mathbb C$, holomorphicity, and (3.9) by termwise differentiation. For (3.10), note $2(m + \ell_0 + q) + 1 \ge 2M_{\mathrm{ord}} + 5$ whenever $m \ge M_{\mathrm{ord}}$, $\ell_0 \ge 2$, and $q \ge 0$. Writing $m = M_{\mathrm{ord}} + j$ ($j \ge 0$), for each $0 \le i \le p - 1$ we have $M_{\mathrm{ord}} - i \ge p - i \ge 1$, so
$$
\frac{(M_{\mathrm{ord}}+j)!/(M_{\mathrm{ord}}+j-p)!}{M_{\mathrm{ord}}!/(M_{\mathrm{ord}}-p)!} = \prod_{i=0}^{p-1}\left(1 + \frac{j}{M_{\mathrm{ord}}-i}\right) \le \prod_{i=0}^{p-1}\left(1 + \frac{j}{p-i}\right) = \binom{p+j}{j}
$$
(with the empty product equal to $1$ when $p = 0$). Multiplying by $|\gamma|^j$ and summing $\sum_{j=0}^\infty \binom{p+j}{j}|\gamma|^j = (1 - |\gamma|)^{-(p+1)}$ yields (3.10).

(4) For any integer $r \ge 0$ and $\zeta \in \mathbb C \setminus \{0\}$, integrating by parts with $dv = t^{2r}\,dt$ gives
$$
K_r(\zeta) := e^{-\zeta}\int_0^1 t^{2r}(1 - t^2)\varphi_1\bigl(\zeta(1 - t^2)\bigr)\,dt = \int_0^1 t^{2r}\frac{e^{-\zeta t^2} - e^{-\zeta}}{\zeta}\,dt = \frac{2}{2r+1}\int_0^1 t^{2r+2}e^{-\zeta t^2}\,dt = \frac{2}{2r+1}L_{r+1}(\zeta),
$$
since $t^{2r+1}(e^{-\zeta t^2} - e^{-\zeta})$ vanishes at $t = 0$ and $t = 1$; by continuity this also holds at $\zeta = 0$. For $|x| < 1$, the binomial series gives $(1 + 2x)\sqrt{1+x} = \sum_{m=0}^\infty c_m x^m$ and $(1 + x)^{3/2} = (1 + x)\sqrt{1+x} = \sum_{m=0}^\infty d_m x^m$. Setting $x = \gamma t^2$ (uniformly convergent on $t \in [0, 1]$ for $|\gamma| < 1$) and integrating termwise yields
$$
\begin{aligned}
G_n(\gamma, \zeta) &= e^{-\zeta}\int_0^1 t^2(1-t^2)(1+2\gamma t^2)\sqrt{1+\gamma t^2}\,\varphi_1\bigl(\zeta(1-t^2)\bigr)\,dt,\\
G_k(\gamma, \zeta) &= e^{-\zeta}\int_0^1 t^4(1-t^2)(1+2\gamma t^2)\sqrt{1+\gamma t^2}\,\varphi_1\bigl(\zeta(1-t^2)\bigr)\,dt,\\
G_p(\gamma, \zeta) &= e^{-\zeta}\int_0^1 t^4(1-t^2)(1+\gamma t^2)^{3/2}\,\varphi_1\bigl(\zeta(1-t^2)\bigr)\,dt.
\end{aligned}
$$
All three are strictly positive for $\gamma \in [0, 1)$ and $\zeta \in \mathbb R$. Substituting $y = \kappa u$, $\alpha = \kappa u\varphi_1(\kappa u) = 2\gamma$, $\alpha^{3/2} = \kappa^{3/2} s^3 \varphi_1(\kappa u)^{3/2}$, $\alpha^{5/2} = \kappa^{5/2} s^5 \varphi_1(\kappa u)^{5/2}$, $a(1 - e^{-\kappa u}) = W z = \zeta$, and $\varepsilon - 1 = \alpha t^2$ into the formulas of Lemma 2.1 gives (3.12). $\square$

Now normalize by the central density. At $u = s = 1$, we have $z = 1$, $\zeta = W$, and $\gamma_0(\kappa) := \frac{1}{2}\kappa\varphi_1(\kappa)$. Set
$$
\check\rho_0(\kappa, W) := \check\rho(1; \kappa, W) = \varphi_1(\kappa)^{3/2} G_n(\gamma_0, W) + \kappa \varphi_1(\kappa)^{5/2} G_k(\gamma_0, W), \qquad \tilde\rho_0(\kappa, W) := e^W \check\rho_0(\kappa, W), \tag{3.13}
$$
and for each $h \in \{n, k, \rho, p\}$ define the normalized moment (using (3.3) for $z - 1$)
$$
\bar h(s; \kappa, W) := e^{W(z(s^2, \kappa) - 1)}\,\frac{\check h(s; \kappa, W)}{\check\rho_0(\kappa, W)}. \tag{3.14}
$$
On $[0, 1] \times \mathcal T$, we have $\kappa u \in [0, 1/2]$, so $0 \le \gamma(u, \kappa) \le \frac{1}{2}(e^{1/2} - 1) < \frac{1}{3} < 1$, $\varphi_1(\kappa u) \ge 1$, $\varphi_1(-\kappa) > 0$, and $\check\rho_0(\kappa, W) > 0$ by Lemma 3.1(4). Hence $\bar n, \bar k, \bar\rho, \bar p$ extend holomorphically in $(s, \kappa, W)$ to an open complex neighborhood of $[0, 1] \times \mathcal T$; and for $u$ bounded away from $0$, writing $\bar h(\sqrt{u}; \kappa, W)$, they extend holomorphically in $(u, \kappa, W)$ to an open complex neighborhood of $[1/2, 9/8] \times \mathcal T$ (since at $u = 9/8, \kappa = 1/2$, $\gamma = \frac{1}{2}(e^{9/16} - 1) < \frac{1}{2}(e - 1) < 1$).

For $A_0, \kappa, W > 0$ (with $\gamma_0(\kappa) < 1$), define the length scale
$$
\mathcal L := \bigl(4\pi C_0 A_0 W \kappa^{1/2} \tilde\rho_0(\kappa, W)\bigr)^{-1/2} = \bigl(32\sqrt{2}\,\pi^2 A_0 W \kappa^{1/2} \tilde\rho_0(\kappa, W)\bigr)^{-1/2}, \tag{3.15}
$$
and set $r = \mathcal L \xi$, $m(r) = \kappa \mathcal L \mathcal M(\xi)$, and $y(r) = \kappa u(\xi)$. Using $4\pi \mathcal L^2 C_0 A_0 W \kappa^{1/2}\tilde\rho_0 = 1$ and (3.12), the TOV system (2.5) on $\{u > 0\}$ transforms identically into
$$
\frac{d\mathcal M}{d\xi} = \xi^2 \bar\rho(\sqrt{u}; \kappa, W), \qquad \frac{du}{d\xi} = -\frac{\mathcal M + \kappa \xi^3 \bar p(\sqrt{u}; \kappa, W)}{\xi^2(1 - q)}, \qquad \mathcal M(0) = 0, \quad u(0) = 1, \tag{3.16}
$$
where $q_0 := 2\mathcal M/\xi$ and $q := \kappa q_0 = 2m(r)/r$. If $u$ reaches a finite first zero $\Xi \in (0, \infty)$ with $q < 1$ on $(0, \Xi]$, then $R = \mathcal L\Xi$, $M = \kappa\mathcal L\mathcal M(\Xi)$, and defining
$$
\mathcal N := \int_0^\Xi \frac{\xi^2 \bar n}{\sqrt{1 - q}}\,d\xi, \qquad \mathcal B := \int_0^\Xi \xi^2\left[\bar n\,\frac{q_0}{\sqrt{1 - q}\,(1 + \sqrt{1 - q})} - \bar k\right] d\xi, \tag{3.17}
$$
we have $N = 4\pi \mathcal L^3 C_0 A_0 W \kappa^{3/2}\tilde\rho_0\,\mathcal N = \kappa\mathcal L\mathcal N$. Using $\bar\rho = \bar n + \kappa\bar k$ and the algebraic identity
$$
\frac{1}{\sqrt{1 - q}} - 1 = \frac{1 - \sqrt{1 - q}}{\sqrt{1 - q}} = \frac{q}{\sqrt{1 - q}\,(1 + \sqrt{1 - q})} = \frac{\kappa q_0}{\sqrt{1 - q}\,(1 + \sqrt{1 - q})},
$$
we obtain $\mathcal N - \mathcal M(\Xi) = \kappa\mathcal B$, so $N - M = \kappa^2 \mathcal L\mathcal B$. Setting
$$
\widehat N(\kappa, W) := \tilde\rho_0(\kappa, W)^{-1/2}\,\mathcal N(\kappa, W) = e^{-W/2}\check\rho_0(\kappa, W)^{-1/2}\,\mathcal N(\kappa, W), \qquad \beta(\kappa, W) := \frac{\mathcal B(\kappa, W)}{\mathcal N(\kappa, W)}, \tag{3.18}
$$
and noting $\kappa\mathcal L = (32\sqrt{2}\,\pi^2 A_0)^{-1/2}\kappa^{3/4}W^{-1/2}\tilde\rho_0^{-1/2}$, we obtain the exact scaling relations
$$
N(\kappa, a) = \bigl(32\sqrt{2}\,\pi^2 A_0\bigr)^{-1/2}\,\kappa^{3/4} W^{-1/2}\,\widehat N(\kappa, W), \qquad b(\kappa, a) = \kappa\,\beta(\kappa, W). \tag{3.19}
$$
Notice that (3.16)–(3.18) contain neither $A_0$ nor $\pi$ and remain completely smooth at $\kappa = 0$ and $W = 0$.

---

## 4. Two-Phase ODE Formulation and Real-Analyticity

Fix the exact matching constants
$$
s_0 := \frac{99}{100}, \qquad u_0 := s_0^2 = \frac{9801}{10000}, \qquad \tau_{\max} := \frac{3}{20}. \tag{4.1}
$$

### 4.1. Phase 1 (center)

For a continuous function $h$ on $[0, \tau_{\max}]$, define the radial averaging operator
$$
(\mathcal A h)(\tau) := \int_0^1 \vartheta^2 h(\tau\vartheta^2)\,d\vartheta. \tag{4.2}
$$
Given a parameter $p = (\kappa, W)$ and a continuous function $u : [0, \tau_{\max}] \to (1/2, 9/8)$, set $\widehat m[u] := \mathcal A\bigl[\bar\rho(\sqrt{u}; p)\bigr]$, $q_0[u](\tau) := 2\tau\widehat m[u](\tau)$, $q[u](\tau) := \kappa q_0[u](\tau)$, and (whenever $q[u] < 1$)
$$
F[u](\tau; p) := -\frac{\widehat m[u](\tau) + \kappa \bar p(\sqrt{u(\tau)}; p)}{2\bigl(1 - q[u](\tau)\bigr)}, \qquad (T_p u)(\tau) := 1 + \int_0^\tau F[u](\tilde\tau; p)\,d\tilde\tau. \tag{4.3}
$$
If $u$ is a fixed point of $T_p$ on $[0, \tau_{\max}]$ with $u'(\tau) = F[u](\tau; p) < 0$ on $[0, \tau_{\max}]$ and $u(\tau_{\max}) < u_0 < 1$, there is a unique $\tau_0(p) \in (0, \tau_{\max})$ such that $u(\tau_0(p)) = u_0$. Setting
$$
\iota_N := \frac{\bar n}{\sqrt{1 - q}}, \qquad \iota_B := \bar n\,\frac{q_0}{\sqrt{1 - q}\,(1 + \sqrt{1 - q})} - \bar k, \qquad \nu := \mathcal A[\iota_N], \qquad \eta := \mathcal A[\iota_B], \tag{4.4}
$$
and $\xi_0 := \tau_0^{1/2}$, $\mathcal M_0 := \tau_0^{3/2}\widehat m(\tau_0)$ (assuming $\mathcal M_0 > 0$), we define the Phase 1 exit data
$$
X_0 := \frac{1}{2}\log\tau_0, \qquad Y_0 := \log\mathcal M_0, \qquad \mathcal N_0 := \tau_0^{3/2}\nu(\tau_0), \qquad \mathcal B_0 := \tau_0^{3/2}\eta(\tau_0). \tag{4.5}
$$
Note that for any continuous $h$, substituting $\tilde\xi = \tau^{1/2}\vartheta$ gives $\tau^{3/2}(\mathcal A h)(\tau) = \int_0^{\tau^{1/2}} \tilde\xi^2 h(\tilde\xi^2)\,d\tilde\xi$, whose $\tau$-derivative for $\tau > 0$ is $\frac{1}{2}\tau^{1/2}h(\tau)$.

### 4.2. Phase 2 (shell)

Set $t = s_0 - s \in [0, s_0]$, so $s(t) = s_0 - t$ runs from $s_0$ down to $0$. For $x = (X, Y) \in \mathbb R^2$ (representing $X = \log\xi$, $Y = \log\mathcal M$), define $w_1 := e^{Y-X}$, $w_2 := e^{2X}$, $w_3 := e^{3X-Y}$, $D := w_1 + \kappa w_2 \bar p(s; p)$, and $q := 2\kappa w_1$. On the open domain $\{D > 0,\ q < 1\}$, consider the two-dimensional ODE $x'(t) = f(t, x(t); p) = (f_X, f_Y)$ with initial data $x(0) = (X_0, Y_0)$:
$$
f_X(t, X, Y; p) := \frac{2s(1 - 2\kappa w_1)}{w_1 + \kappa w_2 \bar p(s; p)}, \qquad f_Y(t, X, Y; p) := w_3 \bar\rho(s; p)\,f_X(t, X, Y; p), \tag{4.6}
$$
together with the decoupled quadratures
$$
\mathcal N_1 := \int_0^{s_0} e^{3X}\frac{\bar n(s; p)}{\sqrt{1 - q}}\,f_X\,dt, \qquad \mathcal B_1 := \int_0^{s_0} e^{3X}\left[\bar n(s; p)\,\frac{2w_1}{\sqrt{1 - q}\,(1 + \sqrt{1 - q})} - \bar k(s; p)\right] f_X\,dt, \tag{4.7}
$$
and set $\mathcal N := \mathcal N_0 + \mathcal N_1$, $\mathcal B := \mathcal B_0 + \mathcal B_1$, $\Xi := e^{X(s_0)}$. Because $\bar\rho$ and $\bar p$ are independent of $(X, Y)$, writing $P := \kappa w_2 \bar p$ and $U_X := 4s\kappa w_1$, direct differentiation of (4.6) gives the exact Jacobian $A = D_x f$:
$$
\begin{aligned}
A_{00} &= \frac{U_X - f_X(2P - w_1)}{D}, & A_{01} &= \frac{-U_X - f_X w_1}{D},\\
A_{10} &= 3f_Y + w_3\bar\rho\,A_{00}, & A_{11} &= -f_Y + w_3\bar\rho\,A_{01}.
\end{aligned} \tag{4.8}
$$

**Lemma 4.1 (Equivalence, uniqueness, and real-analyticity).** *Suppose that for every $p = (\kappa, W) \in \mathcal T$: (i) $T_p$ admits a fixed point $u(\cdot; p) \in C([0, \tau_{\max}])$ with $u \in (1/2, 9/8)$, $q[u] < 1$, $F[u] < 0$ on $[0, \tau_{\max}]$, $u(\tau_{\max}; p) < u_0$, and $\mathcal M_0(p) > 0$; and (ii) the Phase 2 initial-value problem (4.6) admits a solution $(X, Y)$ on $[0, s_0]$ satisfying $D > 0$ and $q < 1$ on $[0, s_0]$, with $\mathcal N(p) > 0$. Then there exists an open neighborhood $\mathcal U$ of $\mathcal T$ in $\mathbb R^2$ such that:*
1. *Conditions (i) and (ii) hold for every $p \in \mathcal U$, and the functions $\tau_0, \Xi, e^{Y(s_0)}, \mathcal N, \mathcal B, \widehat N, \beta$ are real-analytic on $\mathcal U$. Moreover, for each $p_0 \in \mathcal T$, $u(\tau; p)$ is real-analytic on an open neighborhood of $[0, \tau_{\max}] \times \{p_0\}$, and for every directional derivative $\partial_\sigma = \sigma_\kappa \partial_\kappa + \sigma_W \partial_W$ with $(\sigma_\kappa, \sigma_W) \in \{(0, 1), (1, 0)\}$, $u_\sigma := \partial_\sigma u$ solves the linear equation $u_\sigma = D_u T_p[u](u_\sigma) + (\partial_\sigma T_p)[u]$ on $[0, \tau_{\max}]$, the exit derivatives obey*
   $$
   \begin{aligned}
   \partial_\sigma \tau_0 &= -\frac{u_\sigma(\tau_0)}{u'(\tau_0)}, & \partial_\sigma \mathcal M_0 &= \tau_0^{3/2}(\partial_\sigma \widehat m)(\tau_0) + \frac{1}{2}\tau_0^{1/2}\bar\rho(s_0; p)\,\partial_\sigma\tau_0,\\
   \partial_\sigma \mathcal N_0 &= \tau_0^{3/2}(\partial_\sigma \nu)(\tau_0) + \frac{1}{2}\tau_0^{1/2}\iota_N(\tau_0)\,\partial_\sigma\tau_0, & \partial_\sigma \mathcal B_0 &= \tau_0^{3/2}(\partial_\sigma \eta)(\tau_0) + \frac{1}{2}\tau_0^{1/2}\iota_B(\tau_0)\,\partial_\sigma\tau_0,
   \end{aligned} \tag{4.9}
   $$
   *and $x_\sigma := \partial_\sigma x$ solves $x_\sigma'(t) = D_x f(t, x(t); p)\,x_\sigma(t) + \partial_\sigma f(t, x(t); p)$ on $[0, s_0]$ with $x_\sigma(0) = (\frac{1}{2}\tau_0^{-1}\partial_\sigma\tau_0, \mathcal M_0^{-1}\partial_\sigma\mathcal M_0)$.*
2. *For every $A_0 > 0$ and every $(\kappa, W) \in \mathcal U$ with $\kappa > 0$ and $W > 0$, setting $a = W/(1 - e^{-\kappa})$, there exists a unique regular, compact, horizonless, asymptotically flat King equilibrium with parameters $(A_0, \kappa, a)$. It satisfies $R = \mathcal L\Xi$, $M = \kappa\mathcal L e^{Y(s_0)}$, $E_0 = \sqrt{1 - 2\kappa e^{Y(s_0)-X(s_0)}}$, (3.19), and*
   $$
   \sup_{r > 0} \frac{2m(r)}{r} = \max\left(\sup_{\tau \in [0, \tau_0]} q[u](\tau),\ \sup_{t \in [0, s_0]} 2\kappa e^{Y(t)-X(t)}\right) < 1. \tag{4.10}
   $$
   *The observables $R, M, E_0, N, b$ are real-analytic in $(\kappa, a)$ on $\{(\kappa, a) \in (0, \infty)^2 : (\kappa, a(1 - e^{-\kappa})) \in \mathcal U\}$.*

*Proof.* (1) Fix $p_0 \in \mathcal T$. Choose $r_u \in (0, 1/16]$, $\varepsilon > 0$, and $\tau_1 \in (0, \tau_{\max})$ small enough that $\bar\rho, \bar p, \bar n, \bar k$ are holomorphic and bounded with bounded $u$-derivatives on $\{|u - 1| \le r_u\} \times \overline{D}_{p_0, \varepsilon} \subset \mathbb C \times \mathbb C^2$ (note $[1 - r_u, 1 + r_u] \subset (1/2, 9/8)$; here $\overline{D}_{p_0, \varepsilon}$ is the closed polydisk of radius $\varepsilon$ centered at $p_0$). Let $\mathcal X$ be the Banach space of continuous functions on $\overline{D}_{\tau_1} \times \overline{D}_{p_0, \varepsilon}$ (where $\overline{D}_{\tau_1} = \{\tau \in \mathbb C : |\tau| \le \tau_1\}$) that are holomorphic on the interior, endowed with the supremum norm. Rewrite (4.3) as
$$
(T u)(\tau, p) = 1 + \tau \int_0^1 F[u(\cdot, p)](\tau\lambda; p)\,d\lambda.
$$
By Morera's and Fubini's theorems (together with Osgood's lemma), whenever $|q[u]| \le 1/2$, $T$ preserves holomorphicity on the interior. Since $|\widehat m[u]| \le \frac{1}{3}\sup|\bar\rho|$ and $|q[u]| = O(\tau_1)$, shrinking $\tau_1 > 0$ ensures $|q[u]| \le 1/2$, $\|Tu - 1\|_\infty \le r_u$, and $\|Tu_1 - Tu_2\|_\infty \le \frac{1}{2}\|u_1 - u_2\|_\infty$ on the closed ball $B := \{u \in \mathcal X : \|u - 1\|_\infty \le r_u\}$, as well as on the real closed ball $\{v \in C([0, \tau_1]) : \|v - 1\|_\infty \le r_u\}$ for every real $p \in \overline{D}_{p_0, \varepsilon} \cap \mathbb R^2$. By the Banach fixed-point theorem, $T$ has a unique fixed point $u_{\mathrm{loc}} \in B$. For any real fixed point $v$ of $T_p$ on $[0, \tau_{\max}]$ (with $v(0) = 1$), choosing $\tau_2 \in (0, \tau_1]$ with $|v - 1| \le r_u$ on $[0, \tau_2]$ gives $v = u_{\mathrm{loc}}(\cdot, p)$ on $[0, \tau_2]$ by the same contraction on $[0, \tau_2]$.

For $\tau > 0$, any fixed point $v$ of $T_p$ with $\mathcal M(\tau) := \tau^{3/2}\widehat m[v](\tau)$ satisfies the nonsingular ODE
$$
\frac{d\mathcal M}{d\tau} = \frac{1}{2}\tau^{1/2}\bar\rho(\sqrt{v}; p), \qquad \frac{dv}{d\tau} = -\frac{\tau^{-3/2}\mathcal M + \kappa\bar p(\sqrt{v}; p)}{2(1 - 2\kappa\tau^{-1/2}\mathcal M)}, \tag{4.11}
$$
whose right-hand side is holomorphic in $(\tau, v, \mathcal M, p)$ wherever $\operatorname{Re}\tau > 0$, $v$ is near $[1/2, 9/8]$, $p$ is near $\mathcal T$, and $2\kappa\tau^{-1/2}\mathcal M \ne 1$. By Picard–Lindelöf uniqueness, $v = u_{\mathrm{loc}}(\cdot, p)$ on $[0, \tau_1]$ (and in particular the fixed point $u(\cdot; p)$ in (i) is unique). Starting (4.11) at $\tau = \tau_1/2$ with the holomorphic initial data $(u_{\mathrm{loc}}(\tau_1/2, p), (\tau_1/2)^{3/2}\widehat m[u_{\mathrm{loc}}](\tau_1/2, p))$, since at $p_0$ the solution exists on $[\tau_1/2, \tau_{\max}]$ with $u \in (1/2, 9/8)$ and $q < 1$, standard holomorphic dependence on initial data and parameters (and compactness of $[\tau_1/2, \tau_{\max}]$) yields, after shrinking $\varepsilon > 0$, a holomorphic extension of $u(\tau, p)$ to an open complex neighborhood of $[0, \tau_{\max}] \times \{p_0\}$ (agreeing with $u_{\mathrm{loc}}$ near $\tau = 0$).

Because $u(\tau_0(p_0), p_0) = u_0$ and $\partial_\tau u(\tau_0(p_0), p_0) = F[u](\tau_0(p_0); p_0) < 0$, the holomorphic implicit function theorem gives, after shrinking $\varepsilon > 0$, a holomorphic root $\tau_0(p)$ near $p_0$ satisfying $u(\tau_0(p), p) = u_0$, with condition (i) preserved for all real $p$ in $U_{p_0} := D_{p_0, \varepsilon} \cap \mathbb R^2$. Consequently $\widehat m, \nu, \eta$ are holomorphic in $(\tau, p)$ and $(X_0, Y_0, \mathcal N_0, \mathcal B_0)$ are holomorphic in $p$ on $D_{p_0, \varepsilon}$. Differentiating $u = T_p u$ under the integral sign gives the linear Volterra equation for $u_\sigma$; differentiating $u(\tau_0(p), p) = u_0$ and $\tau_0^{3/2}(\mathcal A h)(\tau_0, p)$ using $\partial_\tau[\tau^{3/2}(\mathcal A h)(\tau, p)] = \frac{1}{2}\tau^{1/2}h(\tau, p)$ and $u(\tau_0) = u_0 = s_0^2$ gives (4.9).

Next, the Phase 2 system (4.6) coupled with the quadrature ODEs for (4.7) has a right-hand side holomorphic in $(t, X, Y, p)$ on an open complex neighborhood of $\{(t, X(t; p_0), Y(t; p_0), p_0) : t \in [0, s_0]\}$ (since $D > 0$ and $1 - q > 0$ along the compact trajectory at $p_0$). By holomorphic dependence on initial data and parameters, shrinking $\varepsilon > 0$ gives a holomorphic solution $(X, Y, \mathcal N_1, \mathcal B_1)$ on a complex neighborhood of $[0, s_0] \times \{p_0\}$ such that condition (ii) (including $D > 0$, $q < 1$, and $\mathcal N > 0$) and $\check\rho_0 > 0$, $\gamma_0 < 1$ hold on $U_{p_0}$. Differentiating (4.6) with respect to $p$ yields the variational ODE for $x_\sigma$. Setting $\mathcal U := \bigcup_{p_0 \in \mathcal T} U_{p_0}$ (uniqueness ensures agreement on overlaps) proves (1).

(2) Fix $A_0 > 0$ and $p = (\kappa, W) \in \mathcal U$ with $\kappa, W > 0$, and set $a = W/(1 - e^{-\kappa})$. On $[0, \xi_0]$ ($\xi_0 = \tau_0^{1/2}$), define $\tilde u(\xi) := u(\xi^2; p)$ and $\mathcal M(\xi) := \xi^3 \widehat m[u](\xi^2) = \int_0^\xi \tilde\xi^2 \bar\rho(\sqrt{\tilde u(\tilde\xi)}; p)\,d\tilde\xi$. Differentiating gives $\mathcal M'(\xi) = \xi^2\bar\rho(\sqrt{\tilde u})$ and $\tilde u'(\xi) = 2\xi F[u](\xi^2; p) = -(\mathcal M + \kappa\xi^3\bar p)/(\xi^2(1 - q))$ on $(0, \xi_0]$, with $\tilde u(\xi_0) = u_0$ and $\mathcal M(\xi_0) = \mathcal M_0$. On $[0, s_0]$, set $\xi(t) := e^{X(t)}$ and $\widetilde{\mathcal M}(t) := e^{Y(t)}$. For $t \in [0, s_0)$, $s = s_0 - t > 0$, $1 - q(t) > 0$, and $D(t) > 0$, so
$$
\xi'(t) = \xi(t) f_X(t, X(t), Y(t); p) = \frac{2s\,\xi(t)^2(1 - q(t))}{\widetilde{\mathcal M}(t) + \kappa\xi(t)^3\bar p(s; p)} > 0.
$$
Hence $\xi : [0, s_0] \to [\xi_0, \Xi]$ is a strictly increasing homeomorphism and a $C^1$ diffeomorphism of $[0, s_0)$ onto $[\xi_0, \Xi)$, where $\Xi = e^{X(s_0)} \in (\xi_0, \infty)$. Writing $t(\xi)$ for its inverse and setting $\tilde u(\xi) := (s_0 - t(\xi))^2$, $\mathcal M(\xi) := \widetilde{\mathcal M}(t(\xi))$ for $\xi \in [\xi_0, \Xi]$, we have on $[\xi_0, \Xi)$:
$$
\tilde u'(\xi) = -\frac{2(s_0 - t(\xi))}{\xi'(t(\xi))} = -\frac{\mathcal M + \kappa\xi^3\bar p(\sqrt{\tilde u}; p)}{\xi^2(1 - 2\kappa\mathcal M/\xi)}, \qquad \mathcal M'(\xi) = \frac{\widetilde{\mathcal M} f_Y}{\xi f_X} = \xi^2\bar\rho(\sqrt{\tilde u}; p).
$$
Since $(\tilde u, \mathcal M)$ matches continuously at $\xi_0$ with the same differential equation, $(\mathcal M, \tilde u) \in C([0, \Xi])^2 \cap C^1((0, \Xi))^2$ solves (3.16) on $(0, \Xi)$, with $\tilde u > 0$ on $[0, \Xi)$, $\tilde u(\Xi) = 0$, and $q < 1$ on $(0, \Xi]$. Changing variables $\xi = \xi(t)$ on $[0, s_0)$ shows that $\mathcal N_0 + \mathcal N_1$ and $\mathcal B_0 + \mathcal B_1$ equal (3.17). Rescaling back via $r = \mathcal L\xi$, $m = \kappa\mathcal L\mathcal M$, $y = \kappa\tilde u$ (so $y$ and $m/r^3$ are real-analytic in $r^2$ on $[0, (\mathcal L\xi_0)^2)$) and applying Lemma 2.2 gives existence, (3.19), and (4.10).

For uniqueness, let $(E_0^\dagger, R^\dagger, m^\dagger, \mu^\dagger, \lambda_g^\dagger)$ be any equilibrium in Definition 1.1 with parameters $(A_0, \kappa, a)$, and set $y^\dagger := \log E_0^\dagger - \mu^\dagger$. By Lemma 2.2, $(m^\dagger, y^\dagger)$ solves (2.5) on $(0, R^\dagger)$ with $m^\dagger(0) = 0$, $y^\dagger(0) = \kappa$. Since $(y^\dagger)' < 0$ on $(0, R^\dagger)$, we have $0 < y^\dagger \le \kappa$ on $[0, R^\dagger)$, so $\gamma(y^\dagger/\kappa, \kappa) \le \gamma_0(\kappa) < 1$ and (3.12) applies; rescaling gives $(\mathcal M^\dagger, \tilde u^\dagger)$ solving (3.16) on $(0, \Xi^\dagger)$ with $\Xi^\dagger = R^\dagger/\mathcal L$. Setting $v(\tau) := \tilde u^\dagger(\sqrt{\tau})$ for $\tau \in [0, (\Xi^\dagger)^2)$, we have $v \in C([0, (\Xi^\dagger)^2))$, $\mathcal M^\dagger(\sqrt{\tau}) = \tau^{3/2}\widehat m[v](\tau)$, and substituting $\tilde\tau = \tilde\xi^2$ ($\tilde\xi\,d\tilde\xi = \frac{1}{2}\,d\tilde\tau$) into $\tilde u^\dagger(\sqrt{\tau}) = 1 + \int_0^{\sqrt{\tau}} (\tilde u^\dagger)'(\tilde\xi)\,d\tilde\xi$ shows $v = T_p v$. By the local contraction in (1), $v = u(\cdot; p)$ on $[0, \tau_2]$ for some $\tau_2 > 0$. Since (3.16) is locally Lipschitz on $\{\xi > 0,\ u > 0,\ q < 1\}$, Picard–Lindelöf uniqueness forces $(\mathcal M^\dagger, \tilde u^\dagger) = (\mathcal M, \tilde u)$ on $(0, \min(\Xi, \Xi^\dagger))$. Because $\tilde u > 0$ on $[0, \Xi)$, $\tilde u(\Xi) = 0$, and likewise for $\tilde u^\dagger$ and $\Xi^\dagger$, we obtain $\Xi^\dagger = \Xi$, hence $R^\dagger = R$, $m^\dagger = m$, $E_0^\dagger = \sqrt{1 - 2M/R} = E_0$, $\mu^\dagger = \mu$, and $\lambda_g^\dagger = \lambda_g$. Finally, $(\kappa, a) \mapsto (\kappa, a(1 - e^{-\kappa}))$ and $\mathcal L$ are real-analytic on $(0, \infty)^2$ (where $\check\rho_0 > 0$), giving real-analyticity of $R, M, E_0, N, b$. $\square$

---

## 5. Rigorous Enclosure Method and Certified Bounds

We parameterize $\mathcal T$ bijectively by $(\kappa, \theta) \in [0, \kappa_*] \times [0, 1]$ via
$$
W(\kappa, \theta) := \theta\bigl(w_0 - w_s \kappa\bigr), \qquad w_0 := \frac{79}{10}, \qquad w_s := \frac{17}{5}, \qquad \kappa_* := \frac{1}{2}. \tag{5.1}
$$
Under (5.1), $\Gamma_{\mathrm{top}}$ is $\{\theta = 1,\ \kappa \in [0, \kappa_*]\}$ and $\Gamma_{\mathrm{right}}$ is $\{\kappa = \kappa_*,\ \theta \in [0, 1]\}$. On a closed rational box $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}] \times [\theta_{\mathrm{lo}}, \theta_{\mathrm{hi}}]$, put $\kappa_c := \frac{1}{2}(\kappa_{\mathrm{lo}} + \kappa_{\mathrm{hi}})$, $r_1 := \frac{1}{2}(\kappa_{\mathrm{hi}} - \kappa_{\mathrm{lo}})$, $\theta_c := \frac{1}{2}(\theta_{\mathrm{lo}} + \theta_{\mathrm{hi}})$, $r_2 := \frac{1}{2}(\theta_{\mathrm{hi}} - \theta_{\mathrm{lo}})$, and introduce local offsets $\mathbf s = (s_1, s_2) := (\kappa - \kappa_c, \theta - \theta_c) \in S := [-r_1, r_1] \times [-r_2, r_2]$. (Note that $W(\kappa_c + s_1, \theta_c + s_2)$ is an exact polynomial of total degree $2$ in $(s_1, s_2)$.)

Throughout this section, a compact real interval is written $[a, b]$, and $\operatorname{hull}(I, J)$ denotes the smallest closed interval containing $I \cup J$. For $I = [a, b]$, we write $\operatorname{sqr}(I) := \{x^2 : x \in I\}$ and $\operatorname{cube}(I) := [a^3, b^3]$.

### 5.1. Second-order Taylor models, univariate jets, and dual numbers

Index the six monomials of total degree at most $2$ in $\mathbf s = (s_1, s_2)$ by
$$
(\mathbf s^{(0)}, \mathbf s^{(1)}, \mathbf s^{(2)}, \mathbf s^{(3)}, \mathbf s^{(4)}, \mathbf s^{(5)}) := (1,\ s_1,\ s_2,\ s_1^2,\ s_1 s_2,\ s_2^2),
$$
with exponents $(i_m, j_m)$, and let $M_{i,j}$ be an interval enclosing $\{s_1^i s_2^j : \mathbf s \in S\}$ (using $s_k^2 \in [0, r_k^2]$ and $s_k^4 \in [0, r_k^4]$ for $k = 1, 2$). Let $I_t \subset \mathbb R$ be a compact interval. A *second-order Taylor model* (`T2`) is a tuple $\mathsf a = (C_0, \dots, C_5; R)$ of seven compact intervals. We say $\mathsf a$ *represents* a function $a : I_t \times S \to \mathbb R$ with *nominal tuple* $(a_0, \dots, a_5) : I_t \to \mathbb R^6$ if for every $t \in I_t$ and every $\mathbf s \in S$,
$$
a_m(t) \in C_m \quad (0 \le m \le 5), \qquad a(t, \mathbf s) - \sum_{m=0}^5 a_m(t)\,\mathbf s^{(m)} \in R. \tag{5.2}
$$
In particular, $a(t, \mathbf s) \in \operatorname{rng}(\mathsf a) := C_0 + \operatorname{\Delta}(\mathsf a)$, where $\operatorname{\Delta}(\mathsf a) := R + \sum_{m=1}^5 C_m M_{i_m, j_m}$, and $a(t, \mathbf s) - a_0(t) \in \operatorname{\Delta}(\mathsf a)$. Write $\operatorname{tail}(\mathsf a) := ([0,0], C_1, \dots, C_5; R)$ and $P(\mathsf a) := C_0 + \sum_{m=1}^5 C_m M_{i_m, j_m}$.

Fix $d := 5$. A *univariate jet* (`Ser`) $\mathsf u = (U_0, \dots, U_d)$ encloses a $C^d$ function $u$ on $I_t$ if $u^{[k]}(t) := u^{(k)}(t)/k! \in U_k$ for all $t \in I_t$ and $0 \le k \le d$. A `J2` object is a $6$-tuple of `Ser` objects representing a nominal tuple $(a_0, \dots, a_5)$ in the truncated polynomial algebra $\mathbb R[s_1, s_2]/(s_1, s_2)^3$.

**Lemma 5.1 (Soundness of `T2`, `Ser`, `J2`, and `Dual` arithmetic).**
1. *Suppose $\mathsf a, \mathsf b$ represent $(a, (a_m))$ and $(b, (b_m))$ on $I_t \times S$. Then componentwise addition, subtraction, and multiplication by an interval $B$ enclosing a function $\beta_0(t)$ on $I_t$ preserve (5.2). Defining $\mathsf a \cdot \mathsf b$ by*
   $$
   C^{\mathrm{out}}_m := \sum_{\substack{0 \le u, v \le 5\\ (i_u+i_v, j_u+j_v) = (i_m, j_m)}} C^{\mathsf a}_u C^{\mathsf b}_v, \qquad R^{\mathrm{out}} := \sum_{3 \le i+j \le 4}\Biggl(\sum_{\substack{i_u+i_v=i\\ j_u+j_v=j}} C^{\mathsf a}_u C^{\mathsf b}_v\Biggr) M_{i,j} + R^{\mathsf a}\bigl(P(\mathsf b) + R^{\mathsf b}\bigr) + P(\mathsf a) R^{\mathsf b},
   $$
   *$\mathsf a \cdot \mathsf b$ represents $ab$ with the truncated product of $(a_m)$ and $(b_m)$ in $\mathbb R[s_1, s_2]/(s_1, s_2)^3$.*
2. *Let $\mathsf d := \operatorname{tail}(\mathsf a)$, $\Delta := \operatorname{\Delta}(\mathsf a)$, and $J := \operatorname{hull}(C_0, C_0 + \Delta)$. For any $h \in C^3(J)$, the model $h(C_0) + h'(C_0)\mathsf d + \frac{1}{2}h''(C_0)(\mathsf d \cdot \mathsf d)$ with $\frac{1}{6}h'''(J)\operatorname{cube}(\Delta)$ added to its remainder represents $h \circ a$ with nominal tuple $h(\sum_m a_m \mathbf s^{(m)}) \bmod (s_1, s_2)^3$. (This applies to $\exp$, $\sqrt{\cdot}$ and $\log$ when $J \subset (0, \infty)$, and $\varphi_1^{(\mathrm{ord})}$ when $J \subset [-1, 1]$.) If $0 \notin C_0$ and $0 \notin C_0 + \Delta$, setting $I_c := 1/C_0$, the model $I_c - I_c^2 \mathsf d + I_c^3 (\mathsf d \cdot \mathsf d)$ with $-I_c^3 \operatorname{cube}(\Delta)/(C_0 + \Delta)$ added to its remainder represents $1/a$ with the same truncated-algebra nominal tuple.*
3. *For $\mathsf g, \mathsf z$ representing $g, z$, let $\mathsf d_g = \operatorname{tail}(\mathsf g)$, $\mathsf d_z = \operatorname{tail}(\mathsf z)$, $\Delta_g = \operatorname{\Delta}(\mathsf g)$, $\Delta_z = \operatorname{\Delta}(\mathsf z)$, $J_g = \operatorname{hull}(C_0^{\mathsf g}, C_0^{\mathsf g} + \Delta_g)$, $J_z = \operatorname{hull}(C_0^{\mathsf z}, C_0^{\mathsf z} + \Delta_z)$. For any $G \in C^3(J_g \times J_z)$,*
   $$
   \sum_{i+j \le 2} \frac{\partial_\gamma^i \partial_\zeta^j G(C_0^{\mathsf g}, C_0^{\mathsf z})}{i!\,j!}\,\mathsf d_g^i \mathsf d_z^j
   $$
   *plus remainder $\frac{1}{6}\bigl(G_{3,0}\operatorname{cube}(\Delta_g) + G_{0,3}\operatorname{cube}(\Delta_z)\bigr) + \frac{1}{2}\bigl(G_{2,1}\operatorname{sqr}(\Delta_g)\Delta_z + G_{1,2}\Delta_g\operatorname{sqr}(\Delta_z)\bigr)$ (with $G_{i,j}$ enclosing $\partial_\gamma^i\partial_\zeta^j G$ on $J_g \times J_z$) represents $G(g, z)$ with nominal tuple $G(\sum g_m \mathbf s^{(m)}, \sum z_m \mathbf s^{(m)}) \bmod (s_1, s_2)^3$.*
4. *For `Ser` on $I_t$, the Cauchy product $(uv)^{[k]} = \sum_{i=0}^k u^{[i]}v^{[k-i]}$, the recurrences $(u^{-1})^{[k]} = -(u^{-1})^{[0]}\sum_{i=1}^k u^{[i]}(u^{-1})^{[k-i]}$ ($0 \notin U_0$), $(e^u)^{[k]} = \frac{1}{k}\sum_{i=1}^k i u^{[i]}(e^u)^{[k-i]}$, and $(\sqrt{u})^{[k]} = (2(\sqrt{u})^{[0]})^{-1}(u^{[k]} - \sum_{i=1}^{k-1}(\sqrt{u})^{[i]}(\sqrt{u})^{[k-i]})$ ($U_0 \subset (0, \infty)$) for $1 \le k \le d$, as well as composition with $\varphi_1^{(\mathrm{ord})}$ and $G$ via their degree-$d$ Taylor polynomials in $\delta u = u - u^{[0]}$ and $(\delta g, \delta z)$, are exact. If $g \in C^d([0, h])$, $g^{[k]}(0) \in G_k^0$, $g^{[d]}(\xi) \in G_d^{\mathrm{iv}}$ for all $\xi \in [0, h]$, and $p(\tau) = \sum_{k=0}^d p_k \tau^k$, then for all $\tau \in [0, h]$,*
   $$
   \begin{aligned}
   g(\tau) - p'(\tau) &\in \sum_{k=0}^{d-1}\bigl(G_k^0 - (k+1)p_{k+1}\bigr)\tau^k + G_d^{\mathrm{iv}}\tau^d,\\
   \int_0^\tau g(\tilde\tau)\,d\tilde\tau - \bigl(p(\tau) - p(0)\bigr) &\in \sum_{k=0}^{d-1}\left(\frac{G_k^0}{k+1} - p_{k+1}\right)\tau^{k+1} + \frac{G_d^{\mathrm{iv}}}{d+1}\tau^{d+1}.
   \end{aligned} \tag{5.3}
   $$
   *Moreover, for $g \in C^d([0, \tau_{\max}])$, if $g^{[k]}(\xi) \in G_k^{\mathrm{iv}}$ for all $\xi \in [0, \tau_{\max}]$, then $(\mathcal A g)^{[k]}(\xi) \in G_k^{\mathrm{iv}}/(2k + 3)$ for all $\xi \in [0, \tau_{\max}]$, and $(\mathcal A g)^{[k]}(0) = g^{[k]}(0)/(2k + 3)$.*
5. *Applying the first-order `Dual` rules $(v, v') \mapsto (h(v), h'(v)v')$, $(u, u')(v, v') = (uv, uv' + u'v)$, and $G((g, g'), (z, z')) = (G(g, z), G_\gamma(g, z)g' + G_\zeta(g, z)z')$ over `T2` (resp. `J2`) propagates exact directional derivatives (and their matching nominal tuples in $\mathbb R[s_1, s_2]/(s_1, s_2)^3$).*

*Proof.* (1) Fix $t \in I_t$ and $\mathbf s \in S$, and write $a(t, \mathbf s) = P_a + \rho_a$, $b(t, \mathbf s) = P_b + \rho_b$ with $P_a = \sum_{m=0}^5 a_m(t)\mathbf s^{(m)} \in P(\mathsf a)$, $\rho_a \in R^{\mathsf a}$, and similarly for $b$. Expanding $P_a P_b$ partitions all $36$ pairs $(u, v) \in \{0, \dots, 5\}^2$ into total degree $\le 2$ ($15$ pairs) and total degree $3$ or $4$ ($21$ pairs), and $(P_a + \rho_a)(P_b + \rho_b) - P_a P_b = \rho_a(P_b + \rho_b) + P_a \rho_b$. Inclusion monotonicity of interval arithmetic yields (5.2).

(2) Fix $(t, \mathbf s)$ and set $\delta := a(t, \mathbf s) - a_0(t) \in \Delta$. Then $\mathsf d$ represents $\delta$ with nominal tuple $(0, a_1, \dots, a_5)$. Since $a_0(t)$ and $a_0(t) + \delta$ both lie in $J$, Taylor's theorem gives $h(a_0(t) + \delta) = h(a_0(t)) + h'(a_0(t))\delta + \frac{1}{2}h''(a_0(t))\delta^2 + \frac{1}{6}h'''(\xi)\delta^3$ for some $\xi \in J$. Applying (1) to $\mathsf d \cdot \mathsf d$ and noting $\delta^3 \in \operatorname{cube}(\Delta)$ yields the claim (for $h(x) = x^{1/2}$, $\frac{1}{2}h'' = -\frac{1}{8}x^{-3/2}$ and $\frac{1}{6}h''' = \frac{1}{16}x^{-5/2}$; for $h(x) = \log x$, $\frac{1}{2}h'' = -\frac{1}{2}x^{-2}$ and $\frac{1}{6}h''' = \frac{1}{3}x^{-3}$). For $1/a$, the algebraic identity $(a_0^{-1} - a_0^{-2}\delta + a_0^{-3}\delta^2)(a_0 + \delta) = 1 + a_0^{-3}\delta^3$ gives $(a_0 + \delta)^{-1} = a_0^{-1} - a_0^{-2}\delta + a_0^{-3}\delta^2 - a_0^{-3}\delta^3/(a_0 + \delta)$ whenever $a_0 \ne 0$ and $a_0 + \delta \ne 0$.

(3) Apply one-dimensional Taylor's theorem to $\lambda \mapsto G(g_0(t) + \lambda\delta_g, z_0(t) + \lambda\delta_z)$ on $[0, 1]$; convexity of $J_g \times J_z$ keeps the intermediate point in $J_g \times J_z$, and (1) gives the `T2` enclosure of the degree-$\le 2$ part.

(4) The `Ser` recurrences follow by equating coefficients of $\eta^k$ in $u(\xi+\eta)w(\xi+\eta) = 1$, $w' = u' w$, and $w^2 = u$, and for composition from truncating Taylor's expansion in $\eta$ at $\eta^d$ (since $\delta u(\eta) = O(\eta)$). Note that for a polynomial $p(\tau) = \sum_{k=0}^d p_k \tau^k$, $p^{[m]}(\xi) = \sum_{k=m}^d \binom{k}{m} p_k \xi^{k-m}$. For (5.3), Taylor's theorem gives $g(\tau) = \sum_{k=0}^{d-1} g^{[k]}(0)\tau^k + g^{[d]}(\xi_\tau)\tau^d$ with $\xi_\tau \in [0, \tau] \subset [0, h]$; subtracting $p'(\tau)$ gives the first inclusion, and integrating over $[0, \tau]$ using $\tilde\tau^d \ge 0$ and $\int_0^\tau \tilde\tau^d\,d\tilde\tau = \tau^{d+1}/(d+1)$ gives the second (and setting $p = 0, \tau = h$ gives the quadrature bound; by inclusion monotonicity, evaluating either right-hand side by Horner's rule at an interval containing $[0, h]$ encloses it uniformly on $[0, h]$). For $\mathcal A$, differentiating (4.2) $k$ times gives $(\mathcal A g)^{[k]}(\xi) = \int_0^1 \vartheta^{2k+2} g^{[k]}(\xi\vartheta^2)\,d\vartheta$; since $\vartheta^{2k+2} \ge 0$, $\xi\vartheta^2 \in [0, \tau_{\max}]$, and $\int_0^1 \vartheta^{2k+2}\,d\vartheta = 1/(2k+3)$, the claim follows.

(5) Each `Dual` formula is the classical product/chain rule and is composed solely of the operations in (1)–(4); because `T2` and `J2` apply the identical operations in $\mathbb R[s_1, s_2]/(s_1, s_2)^3$ to the same inputs, their nominal tuples coincide identically. $\square$

### 5.2. Phase 1 enclosure

**Lemma 5.2 (Phase 1 certification).** *Fix a box $S$, a direction $\sigma = (\sigma_\kappa, \sigma_W) \in \{(0, 1), (1, 0)\}$, and nominal polynomials $\bar u(\tau, \mathbf s) = \sum_{m=0}^5 u_m(\tau)\mathbf s^{(m)}$ and $\bar u_\sigma(\tau, \mathbf s) = \sum_{m=0}^5 u_{\sigma,m}(\tau)\mathbf s^{(m)}$ of degree $\le d$ in $\tau$ with $\bar u(0, \mathbf s) \equiv 1$ and $\bar u_\sigma(0, \mathbf s) \equiv 0$. Let $E_u, E_{u,\sigma}$ be compact intervals with $0 \in \operatorname{int}(E_u)$. On $I_\tau := [0, \tau_{\max}]$, evaluate `Dual<T2>` for $F$ at $(\bar u + E_u, \bar u_\sigma + E_{u,\sigma})$ (replacing $\mathcal A$ by multiplication by $1/3$), obtaining `T2` enclosures $\mathsf F_v, \mathsf F_d$, $\mathsf q$, and $\mathsf U = \widehat{\mathsf m}_v + \kappa \bar{\mathsf p}_v$, and evaluate the nominal integral defects $d_{T,v}, d_{T,d}$ of $(\bar u, \bar u_\sigma)$ via (5.3) from `Dual<J2>`. Suppose:*
1. *$U_{\mathrm{rng}} := \operatorname{rng}(\bar u + E_u) \subset (1/2, 9/8)$, $\operatorname{rng}(\check\rho_0) \subset (0, \infty)$, and $Q_{\mathrm{rng}} := \operatorname{rng}(\mathsf q) \subset (-\infty, 1)$ (with $D_{\mathrm{lb}} := \min(1 - Q_{\mathrm{rng}}) > 0$);*
2. *$E_u^{\mathrm{new}} := d_{T,v} + I_\tau R^{\mathsf F_v} \subset \operatorname{int}(E_u)$ and $E_{u,\sigma}^{\mathrm{new}} := d_{T,d} + I_\tau R^{\mathsf F_d} \subset \operatorname{int}(E_{u,\sigma})$;*
3. *with $L_\rho \ge \sup |\partial_u \bar\rho|$, $L_p \ge \sup |\partial_u \bar p|$ over $U_{\mathrm{rng}} \times p(S)$, $U_{\mathrm{ub}} := \max|\operatorname{rng}(\mathsf U)|$, and $\kappa_{\mathrm{ub}} := \max|\operatorname{rng}(\kappa)|$,*
   $$
   L_T := \frac{\tau_{\max}}{2}\left(\frac{L_\rho/3 + \kappa_{\mathrm{ub}} L_p}{D_{\mathrm{lb}}} + \frac{2\kappa_{\mathrm{ub}}\tau_{\max} U_{\mathrm{ub}} (L_\rho/3)}{D_{\mathrm{lb}}^2}\right) < 1; \tag{5.4}
   $$
4. *$F'_{\mathrm{rng}} := \operatorname{rng}(\mathsf F_v) \subset (-\infty, 0)$ and $\max \operatorname{rng}(\bar u(\tau_{\max}, \cdot) + E_u^{\mathrm{new}}) < u_0$.*

*Then for every $\mathbf s \in S$ (setting $p = p(\mathbf s)$), $T_p$ has a unique fixed point $u(\cdot; p)$ in $C(I_\tau)$ with $u(0; p) = 1$, satisfying $u(\tau; p) - \bar u(\tau, \mathbf s) \in E_u^{\mathrm{new}}$, $u'(\tau; p) \in F'_{\mathrm{rng}}$, and $q[u](\tau) \in Q_{\mathrm{rng}}$ on $I_\tau$; the unique solution $u_\sigma$ of $v = D_u T_p[u](v) + (\partial_\sigma T_p)[u]$ in $C(I_\tau)$ satisfies $u_\sigma(\tau; p) - \bar u_\sigma(\tau, \mathbf s) \in E_{u,\sigma}^{\mathrm{new}}$ on $I_\tau$; and $u(\cdot; p) = u_0$ has a unique root $\tau_0(p) \in (0, \tau_{\max})$. Moreover, for any polynomial $\bar\tau(\mathbf s) = \sum_{m=0}^5 \tau_m \mathbf s^{(m)}$ with $\bar\tau(S) \subset (0, \tau_{\max})$,*
$$
\tau_0(p) - \bar\tau(\mathbf s) \in -\frac{\operatorname{rng}\bigl(\bar u(\bar\tau, \cdot) - u_0 + E_u^{\mathrm{new}}\bigr)}{F'_{\mathrm{rng}}}. \tag{5.5}
$$

*Proof.* Fix $\mathbf s \in S$ and let $\mathcal B_u := \{v \in C(I_\tau) : v(\tau) - \bar u(\tau, \mathbf s) \in E_u\ \forall \tau \in I_\tau\}$. For any `T2` model $\mathsf h$ representing $h$ with nominal $(h_m)$ on $I_\tau \times S$, since $\vartheta^2 \ge 0$, $\tau\vartheta^2 \in I_\tau$, and $\int_0^1 \vartheta^2\,d\vartheta = 1/3$, the model $\frac{1}{3}\mathsf h$ represents $\mathcal A h$ with nominal $(\mathcal A h_m)$ on $I_\tau \times S$. Thus for every $v \in \mathcal B_u$, Lemma 5.1 implies $F[v](\tau; p) - \sum_{m=0}^5 F_m(\tau)\mathbf s^{(m)} \in R^{\mathsf F_v}$ for all $\tau \in I_\tau$, where $(F_m)$ is the nominal tuple of $F[\bar u]$. Since $\bar u(0, \mathbf s) = 1$, integrating from $0$ to $\tau \in I_\tau$ gives $(T_p v)(\tau) - \bar u(\tau, \mathbf s) \in d_{T,v} + \tau R^{\mathsf F_v} \subset E_u^{\mathrm{new}} \subset \operatorname{int}(E_u)$, so $T_p(\mathcal B_u) \subset \mathcal B_u$.

For any $v_1, v_2 \in \mathcal B_u$, put $\Delta := \|v_1 - v_2\|_\infty$, $U_i := \widehat m[v_i] + \kappa\bar p(\sqrt{v_i}; p)$, and $D_i := 1 - 2\kappa\tau\widehat m[v_i] \ge D_{\mathrm{lb}}$. By the mean value theorem, $|\widehat m[v_1] - \widehat m[v_2]| \le \frac{1}{3}L_\rho\Delta$, $|U_1 - U_2| \le (L_\rho/3 + \kappa_{\mathrm{ub}} L_p)\Delta$, and $|D_1 - D_2| \le 2\kappa_{\mathrm{ub}}\tau_{\max}(L_\rho/3)\Delta$. Using
$$
\left|\frac{U_1}{D_1} - \frac{U_2}{D_2}\right| = \left|\frac{U_1 - U_2}{D_1} + \frac{U_2(D_2 - D_1)}{D_1 D_2}\right| \le \left(\frac{L_\rho/3 + \kappa_{\mathrm{ub}}L_p}{D_{\mathrm{lb}}} + \frac{2\kappa_{\mathrm{ub}}\tau_{\max} U_{\mathrm{ub}}(L_\rho/3)}{D_{\mathrm{lb}}^2}\right)\Delta
$$
and integrating over $[0, \tau] \subset [0, \tau_{\max}]$ gives $\|T_p v_1 - T_p v_2\|_\infty \le L_T \Delta$. Since $L_T < 1$, Banach's theorem gives a unique fixed point $u \in \mathcal B_u$, and $u = T_p u$ implies $u - \bar u \in E_u^{\mathrm{new}}$. (Any other fixed point $\tilde u$ with $\tilde u(0) = 1$ starts in $\bar u(0) + \operatorname{int}(E_u)$; if $\tilde u - \bar u$ ever left $\operatorname{int}(E_u)$, then at the first time $\tau_* \in (0, \tau_{\max}]$ with $\tilde u(\tau_*) - \bar u(\tau_*) \in \partial E_u$ we have $\tilde u - \bar u \in E_u$ on $[0, \tau_*]$, and since $(T_p \tilde u)(\tau_*)$ depends only on $\tilde u|_{[0, \tau_*]}$, we would get $\tilde u(\tau_*) - \bar u(\tau_*) \in E_u^{\mathrm{new}} \subset \operatorname{int}(E_u)$, a contradiction; hence $\tilde u = u$.)

For the variational map $S_p(w) := D_u T_p[u](w) + (\partial_\sigma T_p)[u]$ on $C(I_\tau)$, the same bound on $D_u(U/D)[w] = (D_u U[w])/D - U(D_u D[w])/D^2$ yields $\|S_p(w_1) - S_p(w_2)\|_\infty \le L_T \|w_1 - w_2\|_\infty$ globally on $C(I_\tau)$. Since $\bar u_\sigma(0, \mathbf s) = 0$, the `Dual<T2>` enclosure shows $S_p$ maps the closed set $\mathcal B_{u,\sigma} := \{w : w - \bar u_\sigma \in E_{u,\sigma}\}$ into $\{w : w - \bar u_\sigma \in E_{u,\sigma}^{\mathrm{new}}\} \subset \mathcal B_{u,\sigma}$. Hence the unique fixed point $u_\sigma$ of $S_p$ in $C(I_\tau)$ satisfies $u_\sigma - \bar u_\sigma \in E_{u,\sigma}^{\mathrm{new}}$.

Finally, $u(0) = 1 > u_0 > u(\tau_{\max})$ and $u' = F[u] \in F'_{\mathrm{rng}} \subset (-\infty, 0)$ yield a unique root $\tau_0(p) \in (0, \tau_{\max})$. By the mean value theorem, $u_0 - u(\bar\tau(\mathbf s); p) = u(\tau_0(p); p) - u(\bar\tau(\mathbf s); p) = u'(\xi; p)(\tau_0(p) - \bar\tau(\mathbf s))$ for some $\xi \in (0, \tau_{\max})$, giving (5.5). $\square$

Once $\tau_0$ is enclosed as a `T2` with $\operatorname{rng}(\tau_0) \subset (0, \tau_{\max})$, we evaluate $u'(\tau_0)$ from $\partial_\tau \bar u(\tau_0)$ plus the pointwise defect $d_{F,v} + R^{\mathsf F_v}$, $u_\sigma(\tau_0)$ from $\bar u_\sigma(\tau_0) + E_{u,\sigma}^{\mathrm{new}}$, and each averaged quantity $g \in \{\widehat m, \partial_\sigma\widehat m, \nu, \partial_\sigma\nu, \eta, \partial_\sigma\eta\}$ at $\tau_0$ via its degree-$(d-1)$ Taylor polynomial at $\tau = 0$ (evaluated in `T2` at $\tau_0$) plus the degree-$d$ remainder $(\sum_{m=0}^5 G_{m,d}^{\mathrm{iv}} M_{i_m,j_m})\operatorname{rng}(\tau_0)^d$ and the `T2` remainder $R^{\mathsf g}$ (one-third of the integrand's `T2` remainder). Formulas (4.5) and (4.9) (with `bar_moments` evaluated at the exact $s_0, u_0$) then produce `Dual<T2>` enclosures of $(X_0, Y_0, \mathcal N_0, \mathcal B_0)$.

### 5.3. Phase 2 step enclosure and discrete variation of constants

Partition $[0, s_0]$ by a strictly decreasing rational grid $s_0 = \tilde s_0 > \tilde s_1 > \dots > \tilde s_K = 0$, setting $t_j := s_0 - \tilde s_j$ and $h_j := \tilde s_j - \tilde s_{j+1} > 0$. On step $j$, write $\tau = t - t_j \in [0, h_j]$.

**Lemma 5.3 (Phase 2 exit-time bootstrap and variation of constants).** *On step $j$, let $\bar x(\tau, \mathbf s) = \sum_{m=0}^5 x_m(\tau)\mathbf s^{(m)}$ and $\bar x_\sigma(\tau, \mathbf s) = \sum_{m=0}^5 x_{\sigma,m}(\tau)\mathbf s^{(m)}$ be $\mathbb R^2$-valued polynomials of degree $\le d$ in $\tau$, and let $\Phi(\tau)$ be a $2\times 2$ matrix polynomial of degree $\le d$ with $\Phi(0) = I$. Let $A_0(\tau) := D_x f(t_j + \tau, x_0(\tau); p(\mathbf 0))$. Assume that for every $\mathbf s \in S$, $e_j(\mathbf s) := x(t_j; p(\mathbf s)) - \bar x(0, \mathbf s) \in E_j$ and $e_{\sigma,j}(\mathbf s) := x_\sigma(t_j; p(\mathbf s)) - \bar x_\sigma(0, \mathbf s) \in E_{\sigma,j}$. Let $\Phi_{\mathrm{iv}}$ enclose $\Phi([0, h_j])$ with $\det \Phi_{\mathrm{iv}} \subset (0, \infty)$ and $P_{\mathrm{inv}}$ enclose $\Phi_{\mathrm{iv}}^{-1}$; let $D_\Phi$ enclose $A_0(\tau)\Phi(\tau) - \Phi'(\tau)$ on $[0, h_j]$; and let $d_v$ enclose $f(t_j + \tau, \bar x(\tau, \mathbf s); p(\mathbf s)) - \partial_\tau \bar x(\tau, \mathbf s)$ on $[0, h_j] \times S$, with $g_v := P_{\mathrm{inv}} d_v$.*

*Suppose a compact box $W_b \subset \mathbb R^2$ satisfies, with $E_s := \Phi_{\mathrm{iv}} W_b$ and $\mathsf x_{\mathrm{mvt}} := \bar x + [0, 1]E_s$ on $[0, h_j] \times S$:*
1. *$\operatorname{rng}(D(\mathsf x_{\mathrm{mvt}})) \subset (0, \infty)$ and $Q_j := \operatorname{rng}(2\kappa w_1(\mathsf x_{\mathrm{mvt}})) \subset (-\infty, 1)$;*
2. *with $\Delta A$ enclosing $\operatorname{\Delta}(D_x f(t_j + [0, h_j], \mathsf x_{\mathrm{mvt}}; p))$ and $K_{\mathrm{box}} := P_{\mathrm{inv}}(D_\Phi + \Delta A\,\Phi_{\mathrm{iv}})$, setting $\delta w := h_j(K_{\mathrm{box}} W_b + g_v)$ and $W_{\mathrm{new}} := E_j + [0, 1]\delta w$, we have $W_{\mathrm{new}} \subset \operatorname{int}(W_b)$.*

*Then for every $\mathbf s \in S$, the solution $x(t_j + \tau; p(\mathbf s))$ of (4.6) exists on all of $[0, h_j]$, satisfies $D > 0$, $q \in Q_j$, and $e(\tau) := x(t_j + \tau) - \bar x(\tau) = \Phi(\tau) w(\tau)$ with $w(\tau) \in W_{\mathrm{new}} \subset W_b$. Setting $\delta w_1 := h_j(K_{\mathrm{box}} W_{\mathrm{new}} + g_v)$ and $W_{\mathrm{new},1} := E_j + [0, 1]\delta w_1$, we also have $w(\tau) \in W_{\mathrm{new},1}$ and $w(h_j) - w(0) \in \delta w_1$.*

*Furthermore, with $E_{\mathrm{step}} := \Phi_{\mathrm{iv}} W_{\mathrm{new},1}$, let $d_\sigma$ enclose $D_x f(t_j+\tau, x; p)\bar x_\sigma + \partial_\sigma f(t_j+\tau, x; p) - \partial_\tau \bar x_\sigma$ on $[0, h_j] \times S$ (using $x \in \bar x + E_{\mathrm{step}}$), and $g_\sigma := P_{\mathrm{inv}} d_\sigma$. If a compact box $W_{b,\sigma} \subset \mathbb R^2$ satisfies $W_{\mathrm{new},\sigma} := E_{\sigma,j} + [0, 1]h_j(K_{\mathrm{box}} W_{b,\sigma} + g_\sigma) \subset \operatorname{int}(W_{b,\sigma})$, then $e_\sigma(\tau) := x_\sigma(t_j+\tau) - \bar x_\sigma(\tau) = \Phi(\tau) w_\sigma(\tau)$ satisfies $w_\sigma(\tau) \in W_{\mathrm{new},\sigma,1} := E_{\sigma,j} + [0, 1]\delta w_{\sigma,1}$ and $w_\sigma(h_j) - w_\sigma(0) \in \delta w_{\sigma,1} := h_j(K_{\mathrm{box}} W_{\mathrm{new},\sigma} + g_\sigma)$.*

*Finally, for any point matrix $M_j \in \mathbb R^{2\times 2}$ and next-step initial polynomial $\bar x^{(j+1)}(0, \mathbf s)$, writing $e_{j+1} := x(t_{j+1}) - \bar x^{(j+1)}(0)$, we have $e_{j+1} = M_j e_j + r_j$ with*
$$
r_j \in R_j := \Phi(h_j)\,\delta w_1 + \bigl(\Phi(h_j) - M_j\bigr) E_j + \operatorname{rng}\bigl(\bar x(h_j, \cdot) - \bar x^{(j+1)}(0, \cdot)\bigr), \tag{5.6}
$$
*and inductively (with $r_{-1} := e_0 \in R_{-1}$ and $T_{j, i} := M_{j-1} M_{j-2} \cdots M_i$, $T_{j,j} := I$),*
$$
e_j(\mathbf s) = \sum_{i=-1}^{j-1} T_{j, i+1} r_i(\mathbf s) \in \sum_{i=-1}^{j-1} T_{j, i+1} R_i, \tag{5.7}
$$
*with the identical recurrence (using the same matrices $T_{j, i+1}$) for $e_{\sigma, j}$.*

*Proof.* Fix $\mathbf s \in S$ and let $[0, \tau_{\mathrm{esc}})$ (with $\tau_{\mathrm{esc}} \le h_j$, or $[0, h_j]$) be the maximal interval of existence of $x(t_j + \tau)$ in the open domain $\Omega := \{D > 0,\ q < 1\}$ where $f$ is smooth. Since $\Phi(0) = I$, $w(0) = e_j(\mathbf s) \in E_j \subset W_{\mathrm{new}} \subset \operatorname{int}(W_b)$, and whenever $w(\tau) \in W_b$, we have $x(t_j + \tau) = \bar x(\tau) + \Phi(\tau)w(\tau) \in \bar x(\tau) + E_s$, which stays in a compact subset of $\Omega$ by (1). Suppose for contradiction that $w(\tau)$ leaves $\operatorname{int}(W_b)$ at some time; let $\tau_* \in (0, h_j]$ be the smallest time with $w(\tau_*) \in \partial W_b$. For every $\tau \in [0, \tau_*]$, $w(\tau) \in W_b$, so $\bar x(\tau) + \lambda e(\tau) \in \bar x(\tau) + [0, 1]E_s \subset \Omega$ for all $\lambda \in [0, 1]$. By the fundamental theorem of calculus,
$$
f(t_j+\tau, \bar x + e; p) - f(t_j+\tau, \bar x; p) = \bar A(\tau)\,e, \qquad \bar A(\tau) := \int_0^1 D_x f(t_j+\tau, \bar x + \lambda e; p)\,d\lambda.
$$
Since the $0$-th nominal component of $D_x f(t_j+\tau, \mathsf x_{\mathrm{mvt}}; p)$ is $A_0(\tau)$, Lemma 5.1 gives $\bar A(\tau) - A_0(\tau) \in \Delta A$. Differentiating $e = \Phi w$ and multiplying by $\Phi(\tau)^{-1}$ gives
$$
w'(\tau) = \Phi(\tau)^{-1}\Bigl[\bigl((A_0\Phi - \Phi') + (\bar A - A_0)\Phi\bigr) w(\tau) + \bigl(f(t_j+\tau, \bar x; p) - \partial_\tau \bar x\bigr)\Bigr] \in K_{\mathrm{box}} W_b + g_v.
$$
Integrating over $[0, \tau_*]$ and noting $\tau_*/h_j \in [0, 1]$ yields $w(\tau_*) = w(0) + \int_0^{\tau_*} w'(\tau)\,d\tau \in E_j + \tau_*(K_{\mathrm{box}} W_b + g_v) \subset E_j + [0, 1]\delta w = W_{\mathrm{new}} \subset \operatorname{int}(W_b)$, contradicting $w(\tau_*) \in \partial W_b$. Thus $w(\tau) \in \operatorname{int}(W_b)$ throughout the maximal interval; because $x$ remains in a compact subset of $\Omega$, the solution extends to all of $[0, h_j]$, and the same integration gives $w(\tau) \in W_{\mathrm{new}}$ for all $\tau \in [0, h_j]$. Reinserting $w(\tau) \in W_{\mathrm{new}}$ into $w'(\tau) \in K_{\mathrm{box}} W_{\mathrm{new}} + g_v$ (valid since $w(\tau) \in W_b$) yields $w(\tau) \in W_{\mathrm{new},1}$ and $w(h_j) - w(0) \in \delta w_1$.

For $x_\sigma$, the linear ODE $x_\sigma' = D_x f(t_j+\tau, x; p)x_\sigma + \partial_\sigma f(t_j+\tau, x; p)$ exists globally on $[0, h_j]$. Because $x(t_j+\tau) \in \bar x(\tau) + E_s$, we still have $D_x f(t_j+\tau, x; p) - A_0(\tau) \in \Delta A$. Differentiating $e_\sigma = \Phi w_\sigma$ gives
$$
w_\sigma'(\tau) = \Phi(\tau)^{-1}\Bigl[\bigl((A_0\Phi - \Phi') + (D_x f(t_j+\tau, x; p) - A_0)\Phi\bigr) w_\sigma + \bigl(D_x f(t_j+\tau, x; p)\bar x_\sigma + \partial_\sigma f(t_j+\tau, x; p) - \partial_\tau \bar x_\sigma\bigr)\Bigr],
$$
so the exact same exit-time argument and single tightening pass yield $w_\sigma(\tau) \in W_{\mathrm{new},\sigma,1}$ and $w_\sigma(h_j) - w_\sigma(0) \in \delta w_{\sigma,1}$.

Finally, $e(h_j) = \Phi(h_j)w(h_j) = M_j e_j + (\Phi(h_j) - M_j)e_j + \Phi(h_j)(w(h_j) - w(0))$ and $e_{j+1} = e(h_j) + \bar x(h_j) - \bar x^{(j+1)}(0)$ give (5.6); induction on $j$ using $T_{j+1, i+1} = M_j T_{j, i+1}$ and $T_{j+1, j+1} = I$ gives (5.7). $\square$

*Remark (No circularity in $x_\sigma$).* Once the primary-state checks of Lemmas 5.2 and 5.3 succeed on every box covering $\mathcal T$, Lemma 4.1(1) guarantees that $u$ and $x$ are real-analytic in $p$ and that $\partial_\sigma u, \partial_\sigma x$ satisfy the stated variational equations; the variational enclosures in Lemmas 5.2 and 5.3 therefore rigorously enclose $\partial_\sigma u$ and $\partial_\sigma x$. Likewise, the candidate polynomial coefficients of $\bar x, \bar x_\sigma, \Phi$ (and $\bar u, \bar u_\sigma, \bar\tau$) may be generated by any uncertified predictor (in `verify_ode.cpp`, `predict_step` uses scalar `double` Picard iteration), because Lemmas 5.2 and 5.3 treat them strictly as exact binary64 polynomials and certify their defects in interval arithmetic.

On each step $j$, the quadrature integrands of (4.7) (and their $\partial_\sigma$-derivatives) are integrated by combining the nominal `Dual<J2>` quadrature from (5.3) ($p = 0, \tau = h_j$) with $h_j$ times the `Dual<T2>` remainder evaluated on $(\bar x + E_{\mathrm{step}}, \bar x_\sigma + \Phi_{\mathrm{iv}} W_{\mathrm{new},\sigma,1})$. At $s = 0$, we compute in `T2`
$$
\frac{\partial_\sigma \widehat N}{\widehat N} = \frac{\partial_\sigma \mathcal N}{\mathcal N} - \frac{1}{2}\left(\sigma_W + \frac{\partial_\sigma \check\rho_0}{\check\rho_0}\right), \qquad \widehat N = \frac{\mathcal N\,e^{-W/2}}{\sqrt{\check\rho_0}}, \qquad \beta = \frac{\mathcal B}{\mathcal N}, \tag{5.8}
$$
and form the two observables
$$
G_N(\kappa, W) := \frac{1}{2} - W\,\frac{\partial_W \widehat N}{\widehat N}, \qquad J(\kappa, W) := G_N(\kappa, W)\bigl(\beta + \kappa\,\partial_\kappa \beta\bigr) + W(\partial_W \beta)\left(\frac{3}{4} + \kappa\,\frac{\partial_\kappa \widehat N}{\widehat N}\right). \tag{5.9}
$$

### 5.4. Implementation and directed-rounding soundness

The computation is carried out by `iv.hpp` and `verify_ode.cpp`, orchestrated and audited by `verify.py`:

- **Directed-rounding arithmetic (`iv.hpp`).** Every thread sets IEEE-754 binary64 rounding mode to `FE_UPWARD` and verifies it at start and finish (`set_round_up_and_check`, `check_round_up`), compiled with `-frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2 -fno-fast-math -fno-math-errno`. Downward rounding uses $\operatorname{RN}_{\downarrow}(a \circ b) = -\operatorname{RN}_{\uparrow}(-(a \circ b))$ via exact sign-bit negation. Every operation checks finiteness and propagates NaN on overflow or invalid input. In `mul_add_fin`, called only after verifying both inputs are finite, all four endpoint products and their negations are rounded upward to update `hi` and `nlo` $= -\mathrm{lo}$; no product is NaN, any positive overflow gives $+\infty$ in `hi`, and any negative overflow of $a b$ gives $+\infty$ in `-(a b)` and hence in `nlo` (under `FE_UPWARD`, negative overflow of a product gives the most negative finite binary64 value, never $-\infty$), so `make(-nlo, hi)` rejects every overflow as NaN.
- **Elementary functions (zero `libm` transcendentals).** `iv_sqrt` uses `std::sqrt` solely as an initial guess and steps endpoints via bit-level `next_dn`/`next_up` until $\operatorname{RN}_{\uparrow}(s_{\mathrm{lo}}^2) \le x_{\mathrm{lo}}$ and $\operatorname{RN}_{\downarrow}(s_{\mathrm{hi}}^2) \ge x_{\mathrm{hi}}$. `iv_exp` reduces $x \le 700$ (clamping $x < -700$ to $-700$ for the upper bound and returning $0$ for the lower bound) by choosing an integer $k \in [-1012, 1012]$ and computing an upper (resp. lower) bound $r$ on $x - k\log 2$ using the 1-ULP bracket `LN2_LO` $< \log 2 <$ `LN2_HI`, verifying $r \in [0, 3/4]$ and $t = r/4 \in [0, 3/16]$ (rounded upward, resp. downward and clamped at $0$), evaluating the nonnegative-term sum $\sum_{n=0}^{12} t^n/n!$ with remainder in $[0, e^{3/16}(3/16)^{13}/13!] \subset [0, 2^{-62}]$, squaring twice, and multiplying by the exact binary64 power $2^k$. `iv_log` decomposes $x > 0$ exactly as $m \cdot 2^e$ with $m \in [1, 2)$ (scaling subnormals by $2^{54}$ and verifying $m \cdot 2^{e_0} = x$ under both roundings), sets $t = (m - 1)/(m + 1) \in [0, 1/3)$ and $u = t^2 \in [0, 1/9)$, and uses $\log m = 2t\sum_{k=0}^{17} u^k/(2k+1) + 2t R_{\log}$ with $0 \le R_{\log} \le \sum_{k=18}^\infty 9^{-k}/37 = 1/(296 \cdot 9^{17}) < 2^{-62}$. Output endpoints are formatted directly from IEEE-754 bits as exact hexadecimal floats (`fmt_hex`).
- **Truncation parameters and $s$-grid (`verify_ode.cpp`).** We use $d = 5$ (`DEG`), $D_{\max} = 8$ (`MAX_DER` $= d + 3$), $M_{\mathrm{ord}} = 60$, $S_{\mathrm{top}} = 104$ (starting (3.8) from $L_{104}(\zeta) \in [0, \max(1, e^{-\zeta})/209]$ and checking $\zeta \in [-1, 9]$, $|\gamma| < 1/2$), and $P_{\mathrm{ord}} = 22$ (`PHI_ORD`, checking $|x| \le 1$, tail $< 3/22! < 2^{-68}$). Interval evaluations of $\varphi_1^{(d)}$ and $L_\ell$ use exact two-endpoint monotonicity (Lemma 3.1(1)–(2)). The Phase 2 grid has common denominator $10^6$: starting from $1 - s = 10000/10^6$, it repeats $\mathrm{oms} \leftarrow \lfloor 26\,\mathrm{oms}/25 \rfloor$ while $\mathrm{oms} < 150000$ ($70$ steps to $850000/10^6$), followed by $170$ uniform steps of $5000/10^6 = 1/200$ from $17/20$ down to $0$, giving $K = 240$ steps in total. Time-constant parameter jets are converted via `J2c::from_j2`, which checks that all coefficients of $t^1, \dots, t^d$ are identically $[0, 0]$.
- **Independent Python audit (`verify.py`).** Using only exact `int`/`Fraction` and `python-flint` `arb` (at `prec = 256` by default), `verify.py` parses `iv.hpp` and `verify_ode.cpp` to verify `LN2_LO`/`LN2_HI`, `INV_N[12]`, `ODD_INV[18]`, the `exp`/`log`/`phi_1` tail bounds, $(e^{1/2}-1)/2 < 1/3$, `BINOM[6][6]`, all $36$ monomial pairs of `T2::operator*`, all $15$ pairs of `J2::operator*` and `J2 * J2c`, and the $240$-step $s$-grid; compiles `verify_ode.cpp` and checks via `nm -u` that no `libm` transcendental symbol is imported; runs `verify_ode` starting from a $32 \times 64$ dyadic grid on $[0, 1/2] \times [0, 1]$, $64$ segments on $\Gamma_{\mathrm{top}}$, and $128$ segments on $\Gamma_{\mathrm{right}}$ (with deterministic dyadic subdivision up to depth $3$); and parses every emitted leaf box to verify an exact, gap-free, overlap-free partition (via an exact integer bitmap of size $256 \times 512 = 131072$ and exact `Fraction` area sum $1/2$ for the interior, and sorted exact-`Fraction` adjacency for both edges) and recompute all global extrema.

### 5.5. Certified bounds

**Proposition 5.4 (Certified trapezoid bounds).** *On the compact trapezoid $\mathcal T$ and exit boundary $\Gamma_{\mathrm{exit}}$ of (1.6)–(1.7), the hypotheses (i)–(ii) of Lemma 4.1 hold, and the following four statements are valid:*
- *(A) (Existence, compactness, horizonlessness, positivity.)* *For every $(\kappa, W) \in \mathcal T$, the Phase 1 solution satisfies $L_T < 1$, $\tau_0 \in (0, 3/20)$, and $\mathcal M_0 > 0$; the Phase 2 solution exists on $[0, 99/100]$ with $D > 0$ and $\Xi(\kappa, W) \le 70$; $q \le 2/5 < 1$ throughout both phases; and $\widehat N(\kappa, W) \ge 4/5$.*
- *(B) (Strict monotonicity in $W$.)* *For every $(\kappa, W) \in \mathcal T$, $G_N(\kappa, W) \ge 2/5$.*
- *(C) (Positive initial binding slope.)* *At the origin, $\beta(0, 0) \ge 6/25$.*
- *(D) (Negative exit slope.)* *For every $(\kappa, W) \in \Gamma_{\mathrm{exit}}$, $J(\kappa, W) \le -1/100$.*

*Proof.* Executing `verify.py` (verbatim output recorded in `check_output.txt`) verifies the hypotheses of Lemmas 5.1–5.3 on every leaf of an exact partition of $[0, 1/2] \times [0, 1]$, $[0, 1/2]$ ($\Gamma_{\mathrm{top}}$), and $[0, 1]$ ($\Gamma_{\mathrm{right}}$), and at $(0, 0)$, producing the certified bounds summarized below (all decimals rounded outward from the exact binary64 hexadecimal endpoints in `check_output.txt`).

The interior partition consists of $2309$ leaves (maximum refinement depth $1$: $1961$ root cells of size $\frac{1}{64} \times \frac{1}{64}$ and $87$ root cells in $\theta \in [7/8, 1]$ each subdivided once into four cells of size $\frac{1}{128} \times \frac{1}{128}$, covering all $256 \times 512 = 131072$ bitmap cells with exact area $1/2$). The exit boundary requires no subdivision: $64$ uniform segments on $\Gamma_{\mathrm{top}}$ and $128$ uniform segments on $\Gamma_{\mathrm{right}}$.

| Statement | Quantity | Certified bound (outward-rounded) | Exact binary64 hex endpoint(s) | Required |
|---|---|---|---|---|
| (C) | $\beta(0, 0)$ | $[0.245050,\ 0.245054]$ | `0x1.f5dcdfc03442ep-3`, `0x1.f5de7ce481232p-3` | $\ge 6/25 = 0.24$ |
| (C) | $\widehat N(0, 0)$ | $[5.989881,\ 5.989905]$ | `0x1.7f5a35decdebap+2`, `0x1.7f5a99ca8e8c4p+2` | $> 0$ |
| (A) | $\max_{\mathcal T} L_T$ | $\le 0.298618$ | `0x1.31c8e0bb60d48p-2` | $< 1$ |
| (A) | $\max_{\mathcal T} q$ | $\le 0.353537$ | `0x1.6a059808112f5p-2` | $\le 2/5 = 0.4$ |
| (A) | $\max_{\mathcal T} \Xi$ | $\le 67.787191$ | `0x1.0f261526d8d5ap+6` | $\le 70$ |
| (A) | $\min_{\mathcal T} \widehat N$ | $\ge 0.863506$ | `0x1.ba1d90dd450ebp-1` | $\ge 4/5 = 0.8$ |
| (B) | $\min_{\mathcal T} G_N$ | $\ge 0.402361$ | `0x1.9c04a01565448p-2` | $\ge 2/5 = 0.4$ |
| (D) | $\max_{\Gamma_{\mathrm{top}}} J$ | $\le -0.015905$ | `-0x1.0499fda1c610bp-6` | $\le -1/100 = -0.01$ |
| (D) | $\max_{\Gamma_{\mathrm{right}}} J$ | $\le -0.011953$ | `-0x1.87b31320b7623p-7` | $\le -1/100 = -0.01$ |

The tightest certified leaf bounds occur at $\kappa \in [19/64, 5/16]$, $\theta \in [61/64, 31/32]$ for $G_N$ (an unsplit depth-$0$ leaf already clearing $2/5$), at $\kappa \in [55/128, 7/16]$ for $J$ on $\Gamma_{\mathrm{top}}$, and at $\theta \in [117/128, 59/64]$ for $J$ on $\Gamma_{\mathrm{right}}$.

Interior bounds by $\theta$-band (outward-rounded):

| $\theta$-band | Leaves | $\min G_N \ge$ | $\min \widehat N \ge$ | $\max q \le$ | $\max \Xi \le$ | $\max L_T \le$ |
|---|---:|---:|---:|---:|---:|---:|
| $[0, 1/8]$ | 256 | 0.496834 | 1.675765 | 0.353537 | 7.0433 | 0.175539 |
| $[1/8, 1/4]$ | 256 | 0.568682 | 1.511911 | 0.346993 | 7.9573 | 0.194207 |
| $[1/4, 3/8]$ | 256 | 0.647738 | 1.353988 | 0.339309 | 9.3067 | 0.214387 |
| $[3/8, 1/2]$ | 256 | 0.730947 | 1.206080 | 0.330440 | 11.3948 | 0.235096 |
| $[1/2, 5/8]$ | 256 | 0.808745 | 1.073274 | 0.320389 | 14.8283 | 0.255824 |
| $[5/8, 3/4]$ | 256 | 0.774227 | 0.961138 | 0.309257 | 21.2808 | 0.276267 |
| $[3/4, 7/8]$ | 256 | 0.489495 | 0.882584 | 0.297406 | 36.3185 | 0.296167 |
| $[7/8, 1]$ | 517 | 0.402361 | 0.863506 | 0.284867 | 67.7872 | 0.298618 |

Exit-boundary bounds by band (outward-rounded):

| $\Gamma_{\mathrm{top}}$: $\kappa$-band | Segs | $\max J \le$ | $\min G_N \ge$ | $\Gamma_{\mathrm{right}}$: $\theta$-band | Segs | $\max J \le$ | $\min G_N \ge$ |
|---|---:|---:|---:|---|---:|---:|---:|
| $[0, 1/16]$ | 8 | $-0.044030$ | 0.674436 | $[0, 1/8]$ | 16 | $-0.035607$ | 0.499956 |
| $[1/16, 1/8]$ | 8 | $-0.033033$ | 0.659446 | $[1/8, 1/4]$ | 16 | $-0.038694$ | 0.597318 |
| $[1/8, 3/16]$ | 8 | $-0.024931$ | 0.640892 | $[1/4, 3/8]$ | 16 | $-0.040339$ | 0.710871 |
| $[3/16, 1/4]$ | 8 | $-0.019655$ | 0.617259 | $[3/8, 1/2]$ | 16 | $-0.037013$ | 0.837046 |
| $[1/4, 5/16]$ | 8 | $-0.016861$ | 0.587271 | $[1/2, 5/8]$ | 16 | $-0.030117$ | 0.965192 |
| $[5/16, 3/8]$ | 8 | $-0.015943$ | 0.549964 | $[5/8, 3/4]$ | 16 | $-0.020589$ | 1.070637 |
| $[3/8, 7/16]$ | 8 | $-0.015905$ | 0.503659 | $[3/4, 7/8]$ | 16 | $-0.012625$ | 0.945381 |
| $[7/16, 1/2]$ | 8 | $-0.015946$ | 0.449995 | $[7/8, 1]$ | 16 | $-0.011953$ | 0.451333 |

Every stated rational inequality follows directly from these certified bounds. $\square$

---

## 6. Proof of Theorem 1.2

*Proof of Theorem 1.2.* By Proposition 5.4(A) and Lemma 4.1, there is an open neighborhood $\mathcal U$ of $\mathcal T$ in $\mathbb R^2$ on which $\widehat N$ and $\beta$ (as well as $\Xi$ and $e^{Y(s_0)}$) are real-analytic, and every $(\kappa, W) \in \mathcal U$ with $\kappa, W > 0$ yields a unique regular, compact, horizonless, asymptotically flat King equilibrium at $a = W/(1 - e^{-\kappa})$ satisfying (3.19) and (4.10). Shrinking $\mathcal U$ around $\mathcal T$ by continuity (using Proposition 5.4(A)–(B)), we may assume $\widehat N(\kappa, W) > 0$ and $G_N(\kappa, W) > 0$ throughout $\mathcal U$.

*Step 1: Derivative identities.* For $(\kappa, W) \in \mathcal U$ with $\kappa, W > 0$, define the real-analytic function
$$
\Psi(\kappa, W) := \kappa^{3/4} W^{-1/2} \widehat N(\kappa, W) > 0, \tag{6.1}
$$
so that by (3.19), $N(\kappa, a) = N_{\mathrm{tar}}$ is equivalent to $\Psi(\kappa, W) = \Lambda$ with $W = a(1 - e^{-\kappa})$. Differentiating (6.1) gives
$$
\partial_W \Psi(\kappa, W) = \Psi(\kappa, W)\left(-\frac{1}{2W} + \frac{\partial_W \widehat N}{\widehat N}\right) = -\frac{\Psi(\kappa, W)}{W}\,G_N(\kappa, W) < 0, \tag{6.2}
$$
$$
\partial_\kappa \Psi(\kappa, W) = \frac{\Psi(\kappa, W)}{\kappa}\left(\frac{3}{4} + \kappa\,\frac{\partial_\kappa \widehat N}{\widehat N}\right). \tag{6.3}
$$
At fixed $\kappa > 0$, $\partial_a W = 1 - e^{-\kappa} = W/a$, so (3.19) and (6.2) give
$$
\partial_a N(\kappa, a) = \bigl(32\sqrt{2}\,\pi^2 A_0\bigr)^{-1/2}\,\frac{W}{a}\,\partial_W \Psi(\kappa, W) = -\frac{N(\kappa, a)}{a}\,G_N(\kappa, W) < 0. \tag{6.4}
$$
Along any $C^1$ curve $\kappa \mapsto W(\kappa)$ satisfying $\Psi(\kappa, W(\kappa)) = \Lambda$, differentiating in $\kappa$ and using (6.2)–(6.3) yields
$$
\kappa W'(\kappa) = \frac{W(\kappa)}{G_N(\kappa, W(\kappa))}\left(\frac{3}{4} + \kappa\,\frac{\partial_\kappa \widehat N}{\widehat N}\right).
$$
Hence for $\widehat b(\kappa) = b(\kappa, a(\kappa)) = \kappa\beta(\kappa, W(\kappa))$, comparing with (5.9) gives
$$
\widehat b'(\kappa) = \beta + \kappa\,\partial_\kappa\beta + \kappa W'(\kappa)\,\partial_W\beta = \frac{J(\kappa, W(\kappa))}{G_N(\kappa, W(\kappa))}. \tag{6.5}
$$

*Step 2: Construction of the graph up to $\Gamma_{\mathrm{exit}}$ and slightly beyond.* Define $\psi_{\mathrm{top}} : [0, 1/2] \to [0, \infty)$ by $\psi_{\mathrm{top}}(0) := 0$ and $\psi_{\mathrm{top}}(\kappa) := \Psi(\kappa, W_{\max}(\kappa))$ for $\kappa \in (0, 1/2]$. Since $W_{\max}(\kappa) \ge 31/5 > 0$ and $\widehat N$ is continuous on $\mathcal T$, $\psi_{\mathrm{top}}$ is continuous on $[0, 1/2]$. Put $S_\Lambda := \{\kappa \in (0, 1/2] : \psi_{\mathrm{top}}(\kappa) \ge \Lambda\}$.
- If $S_\Lambda \ne \emptyset$, then since $\psi_{\mathrm{top}}(0) = 0 < \Lambda$ and $\psi_{\mathrm{top}}$ is continuous, $S_\Lambda = \{\kappa \in [0, 1/2] : \psi_{\mathrm{top}}(\kappa) \ge \Lambda\}$ is compact and excludes $0$; set $\kappa_{\mathrm{end}} := \min S_\Lambda \in (0, 1/2]$. Then $\psi_{\mathrm{top}}(\kappa) < \Lambda$ for all $\kappa \in (0, \kappa_{\mathrm{end}})$ and $\psi_{\mathrm{top}}(\kappa_{\mathrm{end}}) = \Lambda$.
- If $S_\Lambda = \emptyset$, set $\kappa_{\mathrm{end}} := 1/2$. Then $\psi_{\mathrm{top}}(\kappa) < \Lambda$ for all $\kappa \in (0, 1/2]$.

For every $\kappa \in (0, \kappa_{\mathrm{end}}]$, the map $W \mapsto \Psi(\kappa, W)$ is continuous and strictly decreasing on $(0, W_{\max}(\kappa)]$ by (6.2), satisfies $\Psi(\kappa, W) \ge \frac{4}{5}\kappa^{3/4}W^{-1/2} \to +\infty$ as $W \downarrow 0$ (by Proposition 5.4(A)), and satisfies $\Psi(\kappa, W_{\max}(\kappa)) = \psi_{\mathrm{top}}(\kappa) \le \Lambda$. By the intermediate value theorem, there exists a unique $W(\kappa) \in (0, W_{\max}(\kappa)]$ with $\Psi(\kappa, W(\kappa)) = \Lambda$. At $\kappa = \kappa_{\mathrm{end}}$, if $S_\Lambda \ne \emptyset$ then $W(\kappa_{\mathrm{end}}) = W_{\max}(\kappa_{\mathrm{end}})$, so $(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}})) \in \Gamma_{\mathrm{top}}$; if $S_\Lambda = \emptyset$ then $\kappa_{\mathrm{end}} = 1/2$ and $W(1/2) \in (0, W_{\max}(1/2))$, so $(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}})) \in \Gamma_{\mathrm{right}}$. In both cases, $(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}})) \in \Gamma_{\mathrm{exit}}$.

Next, $W$ is continuous on $(0, \kappa_{\mathrm{end}}]$: if $\kappa_n \to \kappa_0 \in (0, \kappa_{\mathrm{end}}]$, then $W(\kappa_n) \in (0, 79/10]$ and $W(\kappa_n) = \Lambda^{-2}\kappa_n^{3/2}\widehat N(\kappa_n, W(\kappa_n))^2 \ge \frac{16}{25}\Lambda^{-2}\kappa_n^{3/2}$ is bounded away from $0$; any subsequential limit $W_*$ lies in $(0, W_{\max}(\kappa_0)]$ and satisfies $\Psi(\kappa_0, W_*) = \Lambda$, so $W_* = W(\kappa_0)$ by uniqueness. Since $\partial_W \Psi(\kappa_0, W(\kappa_0)) < 0$ for every $\kappa_0 \in (0, \kappa_{\mathrm{end}}]$, the real-analytic implicit function theorem applied to $\Psi(\kappa, W) = \Lambda$ on $\mathcal U \cap (0, \infty)^2$ produces a locally unique real-analytic solution near each $(\kappa_0, W(\kappa_0))$, which by continuity of $W$ agrees with $W$ on $(0, \kappa_{\mathrm{end}}]$ near $\kappa_0$. Applying this at $\kappa_0 = \kappa_{\mathrm{end}}$ yields $\eta > 0$ and a real-analytic extension $W : (0, \kappa_{\mathrm{end}} + \eta) \to (0, \infty)$ with $(\kappa, W(\kappa)) \in \mathcal U$ and $\Psi(\kappa, W(\kappa)) = \Lambda$ throughout. Setting $a(\kappa) := W(\kappa)/(1 - e^{-\kappa})$ gives a real-analytic function on $(0, \kappa_{\mathrm{end}} + \eta)$. Together with Lemma 4.1(2), (6.4), and Proposition 5.4(A)–(B), this proves all of part 2 and the uniqueness of $a(\kappa)$ in $(0, W_{\max}(\kappa)/(1 - e^{-\kappa})]$ for $\kappa \in (0, \kappa_{\mathrm{end}}]$.

*Step 3: Small-depth germ and uniqueness.* Since $(0, 0) \in \mathcal U$ and $\varphi_1(0) = 1$, the function
$$
\mathcal F(\varsigma, \alpha) := \alpha - \Lambda^{-2}\varsigma\,\frac{\widehat N\bigl(\varsigma^2,\ \alpha\varsigma^2\varphi_1(-\varsigma^2)\bigr)^2}{\varphi_1(-\varsigma^2)}
$$
is real-analytic on an open neighborhood of $(0, 0)$ in $\mathbb R^2$, with $\mathcal F(0, 0) = 0$ and $\partial_\alpha \mathcal F(0, 0) = 1$. By the real-analytic implicit function theorem, there exist $\varsigma_0 > 0$ and a real-analytic function $\tilde a : (-\varsigma_0, \varsigma_0) \to \mathbb R$ with $\tilde a(0) = 0$ and $\mathcal F(\varsigma, \tilde a(\varsigma)) = 0$. Since $\tilde a(\varsigma)\varsigma^2\varphi_1(-\varsigma^2) = O(\varsigma^3)$ and $\varphi_1(-\varsigma^2) = 1 + O(\varsigma^2)$, we have
$$
\tilde a(\varsigma) = \Lambda^{-2}\varsigma\bigl(\widehat N(0, 0)^2 + O(\varsigma^2)\bigr) = \Lambda^{-2}\widehat N(0, 0)^2 \varsigma + O(\varsigma^3).
$$
Since $\widehat N(0, 0) \ge 4/5 > 0$, shrinking $\varsigma_0 > 0$ ensures that for every $\varsigma \in (0, \varsigma_0)$, $\kappa := \varsigma^2 \in (0, \kappa_{\mathrm{end}})$, $\tilde a(\varsigma) > 0$, and $\tilde W := \tilde a(\varsigma)(1 - e^{-\kappa}) = \tilde a(\varsigma)\varsigma^2\varphi_1(-\varsigma^2) \in (0, W_{\max}(\kappa))$. Then $\mathcal F(\varsigma, \tilde a(\varsigma)) = 0$ rearranges to $\tilde W = \Lambda^{-2}\kappa^{3/2}\widehat N(\kappa, \tilde W)^2$, so $\Psi(\kappa, \tilde W) = \Lambda$. By uniqueness in Step 2, $a(\varsigma^2) = \tilde a(\varsigma)$ for all $\varsigma \in (0, \varsigma_0)$. Gluing $\tilde a$ with $\varsigma \mapsto a(\varsigma^2)$ on $(0, \sqrt{\kappa_{\mathrm{end}} + \eta})$ gives the real-analytic extension to $(-\varsigma_0, \sqrt{\kappa_{\mathrm{end}} + \eta})$ and (1.8) (since $\sqrt{\kappa}\,a'(\kappa) = \frac{1}{2}\tilde a'(\sqrt{\kappa}) \to \frac{1}{2}\Lambda^{-2}\widehat N(0, 0)^2$). Moreover, if $\hat a(\kappa) > 0$ is any function defined on $(0, \kappa_1)$ with $\hat a(\kappa) \to 0$ as $\kappa \downarrow 0$ and $N(\kappa, \hat a(\kappa)) = N_{\mathrm{tar}}$, then for all sufficiently small $\kappa \in (0, \min(\kappa_1, \kappa_{\mathrm{end}}))$ we have $\hat a(\kappa)(1 - e^{-\kappa}) \le 31/5 \le W_{\max}(\kappa)$, so $\hat a(\kappa) = a(\kappa)$ by Lemma 4.1(2) and Step 2. This proves part 1.

*Step 4: First strict local maximum of $\widehat b$.* As $\kappa \downarrow 0$, $W(\kappa) = a(\kappa)(1 - e^{-\kappa}) \to 0$, so $(\kappa, W(\kappa)) \to (0, 0)$. Hence $\widehat b(\kappa) = \kappa\beta(\kappa, W(\kappa)) \to 0$, and by (6.5), (5.9), and Proposition 5.4(C),
$$
\lim_{\kappa\downarrow 0} \widehat b'(\kappa) = \frac{J(0, 0)}{G_N(0, 0)} = \frac{\frac{1}{2}\beta(0, 0)}{\frac{1}{2}} = \beta(0, 0) \ge \frac{6}{25} > 0.
$$
Thus there exists $\kappa_0 \in (0, \kappa_{\mathrm{end}})$ such that $\widehat b'(\kappa) > 0$ for all $\kappa \in (0, \kappa_0]$. On the other hand, since $(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}})) \in \Gamma_{\mathrm{exit}}$, (6.5) and Proposition 5.4(B), (D) give
$$
\widehat b'(\kappa_{\mathrm{end}}) = \frac{J(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}}))}{G_N(\kappa_{\mathrm{end}}, W(\kappa_{\mathrm{end}}))} < 0.
$$
By continuity of $\widehat b'$, the set $E_- := \{\kappa \in (0, \kappa_{\mathrm{end}}) : \widehat b'(\kappa) < 0\}$ is nonempty (it contains $(\kappa_{\mathrm{end}} - \epsilon, \kappa_{\mathrm{end}})$ for some $\epsilon > 0$) and satisfies $\kappa_b := \inf E_- \in (\kappa_0, \kappa_{\mathrm{end}})$ (since $\widehat b'(\kappa_0) > 0$). By definition of $\kappa_b$ and continuity, $\widehat b'(\kappa) \ge 0$ for all $\kappa \in (0, \kappa_b]$ and $\widehat b'(\kappa_b) = 0$.

Because $\widehat b'$ is real-analytic on the connected open interval $(0, \kappa_{\mathrm{end}} + \eta)$ and $\widehat b'(\kappa_0) > 0$, its zeros are isolated; in particular, $\widehat b'$ has only finitely many zeros in $[\kappa_0, \kappa_{\mathrm{end}}]$ (and none in $(0, \kappa_0]$). Therefore, for any $0 < \kappa_1 < \kappa_2 \le \kappa_b$, the continuous nonnegative function $\widehat b'$ is strictly positive on a nonempty subinterval of $(\kappa_1, \kappa_2)$, so $\widehat b(\kappa_2) - \widehat b(\kappa_1) = \int_{\kappa_1}^{\kappa_2} \widehat b'(t)\,dt > 0$; thus $\widehat b$ is strictly increasing on $(0, \kappa_b]$, and $\widehat b(\kappa_b) > \lim_{\kappa\downarrow 0}\widehat b(\kappa) = 0$. Likewise, since $\kappa_b$ is an isolated zero of $\widehat b'$, there exists $\delta \in (0, \kappa_{\mathrm{end}} - \kappa_b]$ such that $\widehat b'$ does not vanish on $(\kappa_b, \kappa_b + \delta]$. By continuity $\widehat b'$ has constant sign there, and by definition of $\kappa_b = \inf E_-$ the interval $(\kappa_b, \kappa_b + \delta)$ meets $E_-$, so $\widehat b' < 0$ throughout $(\kappa_b, \kappa_b + \delta]$. Hence $\widehat b$ is strictly decreasing on $[\kappa_b, \kappa_b + \delta]$. Consequently $\widehat b(\kappa) < \widehat b(\kappa_b)$ for all $\kappa \in (0, \kappa_b + \delta] \setminus \{\kappa_b\}$, so $\kappa_b$ is a strict local maximum, and strict monotonicity on $(0, \kappa_b]$ precludes any weak or strict local maximum on $(0, \kappa_b)$. Since $\kappa_b < \kappa_{\mathrm{end}} < \kappa_{\mathrm{end}} + \eta$, the branch continues strictly past $\kappa_b$ on $(\kappa_b, \kappa_{\mathrm{end}} + \eta)$. $\square$

---

## 7. Relation to Earlier Work and Scope

**Earlier work.** The problem was posed as PC-090561 by Yan [2], asking for a proof or refutation of Conjecture 8.3 of Lin and Wang [1]. In [1], Lin and Wang construct the unique small-depth fixed-particle-number King germ with $a(\kappa) \to 0$ for arbitrary $A_0, N_{\mathrm{tar}} > 0$ (Proposition 10.2), and prove continuation through a first binding-energy maximum (together with radial linear stability) for analytic simple-cutoff laws when $A_0 \Phi'(0) N_{\mathrm{tar}}^2$ is sufficiently large (Theorem 8.2, with $\Phi'(0) = 1$ for the King law), leaving arbitrary positive $(A_0, N_{\mathrm{tar}})$ open as Conjecture 8.3. They also state a conditional radial linear stability result (Corollary 12.6) asserting a uniform coercivity gap and bounded spherical linearized evolution on their accessible space $H_\kappa$ through $\kappa_b + \delta'$ whenever Conjecture 8.3 holds for the given pair. The present proof is completely self-contained: it uses the standard static spherical TOV reduction and the idea of integrating in the potential down to the surface, and it does not invoke or independently verify any theorem of [1] (in particular, we do not claim or verify Corollary 12.6 here; Theorem 1.2 supplies its continuation hypothesis).

A prior partial submission to PC-090561 by Qian and Yu [3] (issue `#4854`, 21 December 2026) treats the regime of sufficiently small $A_0 N_{\mathrm{tar}}^2$ as a curve parametrized by $\chi = a\kappa$ through a first strict peak in $\chi$, leaving open the persistence of $\partial_a N < 0$ through the peak (hence projection to a regular graph in $\kappa$) as well as intermediate and general $A_0 N_{\mathrm{tar}}^2$. We do not rely on [3].

The key mechanism here is the uniform change of variables $W = a(1 - e^{-\kappa})$, which maps both the small-$A_0 N_{\mathrm{tar}}^2$ regime (where the curve exits through $\Gamma_{\mathrm{top}}$ at small $\kappa_{\mathrm{end}}$ with $W = W_{\max}(\kappa_{\mathrm{end}})$) and the large-$A_0 N_{\mathrm{tar}}^2$ regime (where the curve exits through $\Gamma_{\mathrm{right}}$ at $\kappa_{\mathrm{end}} = 1/2$ with small $W$) into the single compact trapezoid $\mathcal T$ on which $\widehat N$ and $\beta$ are real-analytic up to $\kappa = 0$ and $W = 0$, together with the exact Gaussian-moment backward recurrence (3.8) and the certified interval-arithmetic enclosure of Proposition 5.4. No asymptotic matching between regimes is needed.

**Scope and limitations.** Theorem 1.2 proves that $\kappa_b$ is a strict local maximum and that $\widehat b$ is strictly increasing on $(0, \kappa_b]$, as requested in [2], without proving nondegeneracy $\widehat b''(\kappa_b) < 0$ or ruling out finitely many isolated stationary inflection points of $\widehat b$ in $(0, \kappa_b)$. It does not describe the branch beyond $\kappa_{\mathrm{end}} + \eta$ (such as the location of any subsequent fold where $\partial_a N = 0$ or later extrema of $\widehat b$), does not assert uniqueness of $a$ outside $(0, W_{\max}(\kappa)/(1 - e^{-\kappa})]$ at fixed $\kappa$, and applies only to the isotropic King law (1.4), not to general microscopic laws.

## References

1. Z. Lin and Y. Wang, *Binding Energy and Radial Stability in the Einstein–Vlasov System*, arXiv:2612.26846v1, 16 December 2026 (`https://arxiv.org/abs/2612.26846v1`).
2. L. Yan, *PC-090561: Fixed-particle-number King branches through the first binding-energy maximum for arbitrary normalization and particle number*, Physics Commons issue `#4122`, 20 December 2026 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/4122`).
3. Q. Qian and H.-M. Yu, *[PC-90561] Solution: The small-number King curve crosses a strict binding peak in scaled depth*, Physics Commons issue `#4854`, 21 December 2026 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/4854`).
