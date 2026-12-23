# Failure of the local Demuth–Hansmann–Katriel Lieb–Thirring bound for complex potentials when $0 < \gamma < 1/2$ (PC-90496)

## 1. Main results and overview

Fix an integer $d \ge 1$ and let $V \in L^p(\mathbb{R}^d; \mathbb{C})$ with $p = \gamma + d/2$, where $\gamma \in (0, 1)$ and $\gamma \ge 1/2$ if $d = 1$. Let $H_V := -\Delta + V$ in $L^2(\mathbb{R}^d)$ be the $m$-sectorial operator associated with the closed sectorial quadratic form
$$\mathfrak{h}_V[u, v] := \langle (-\Delta)^{1/2} u, (-\Delta)^{1/2} v \rangle + \int_{\mathbb{R}^d} V(x)\,\overline{u(x)}\,v(x)\,dx, \qquad u, v \in H^1(\mathbb{R}^d),$$
where throughout this paper inner products $\langle \cdot, \cdot \rangle$ are conjugate-linear in the first argument and linear in the second. Its essential spectrum is $[0, \infty)$, and $\sigma_d(H_V) := \sigma(H_V) \setminus [0, \infty)$ consists of isolated eigenvalues of finite algebraic multiplicity ([2, Lemma 4.2, Lemma B.1, Proposition B.2]). Write $\delta(E) := \operatorname{dist}(E, [0, \infty))$, and write $\{E_j(H_V)\}$ for the discrete eigenvalues of $H_V$ in $\mathbb{C} \setminus [0, \infty)$, repeated according to algebraic multiplicity.

Question 1 of Cuenin and Frank [1, Section 1.2] (posed as PC-90496 in [8]) asks whether, for every fixed $d \ge 1$, $\gamma \in (0, 1)$ (with $\gamma \ge 1/2$ if $d = 1$), and $\sigma > d/2$, there exists a finite constant $C_{\gamma, \sigma, d}$ such that for all complex-valued $V \in L^{\gamma + d/2}(\mathbb{R}^d)$,
$$\sum_j |E_j(H_V)|^{-\sigma}\,\delta(E_j(H_V))^{\gamma + \sigma} \le C_{\gamma, \sigma, d} \int_{\mathbb{R}^d} |V(x)|^{\gamma + d/2}\,dx, \tag{1.1}$$
or equivalently, for $-\hbar^2 \Delta + V$ and all $\hbar > 0$, the same bound with $\hbar^{-d}$ on the right-hand side.

We answer this question in the negative across the entire range $d \ge 2$, $0 < \gamma < 1/2$, and all $\sigma \in \mathbb{R}$ (in particular all $\sigma > d/2$).

**Theorem 1.1.** *Let $d \ge 2$ be an integer and let $\varepsilon > 0$. There exist constants $\mu \in (0, 1/4]$ and $C \in (0, \infty)$ (depending only on $d$ and $\varepsilon$) and a Borel-measurable complex-valued potential $V : \mathbb{R}^d \to \mathbb{C}$ satisfying*
$$0 < \|V\|_{L^\infty(\mathbb{R}^d)} < \infty \qquad \text{and} \qquad |V(x)| \le C (1 + |x|)^{-2} \quad \text{for all } x \in \mathbb{R}^d$$
*(so in particular $V \in L^p(\mathbb{R}^d)$ for every $p \in (d/2, \infty]$), such that for every integer $j \ge 1$ the strictly negative number*
$$E_j := -\frac{\mu^2}{16}\, j^{-2(1 + \varepsilon)}$$
*is a discrete eigenvalue of $H_V = -\Delta + V$, with a nonzero eigenfunction $\psi_j \in H^2(\mathbb{R}^d) \cap \operatorname{dom}(H_V)$ satisfying $H_V \psi_j = E_j \psi_j$.*

**Corollary 1.2.** *Let $d \ge 2$ be an integer, $\gamma \in (0, 1/2)$, and $\sigma \in \mathbb{R}$ (in particular any $\sigma > d/2$).*

1. *There exists a nonzero complex-valued potential $V \in \bigcap_{p \in (d/2, \infty]} L^p(\mathbb{R}^d)$ (hence $V \in L^{\gamma + d/2}(\mathbb{R}^d)$) such that*
   $$\sum_j |E_j(H_V)|^{-\sigma}\,\delta(E_j(H_V))^{\gamma + \sigma} \ge \sum_{E \in \sigma_d(H_V) \cap (-\infty, 0)} |E|^\gamma = +\infty.$$
   *In particular, no finite constant $C_{\gamma, \sigma, d}$ satisfies (1.1), and for every $\hbar > 0$ the semiclassical inequality fails for $-\hbar^2 \Delta + V_\hbar$ with $V_\hbar(x) := V(x/\hbar)$. Moreover, for every $\alpha \in (0, 1/2)$, $\beta \in \mathbb{R}$, $p \in (d/2, \infty]$, and finite-valued function $F : [0, \infty) \to [0, \infty)$, the bound $\sum_j |E_j(H_V)|^\alpha (\delta(E_j(H_V))/|E_j(H_V)|)^\beta \le F(\|V\|_{L^p(\mathbb{R}^d)})$ fails on $\bigcap_{q \in (d/2, \infty]} L^q(\mathbb{R}^d)$.*

2. *There exists a sequence of nonzero potentials $V_n \in C_c^\infty(\mathbb{R}^d; \mathbb{C})$ with $\sup_{n \ge 1} \|V_n\|_{L^{\gamma + d/2}(\mathbb{R}^d)} < \infty$ such that*
   $$\frac{\sum_j |E_j(H_{V_n})|^{-\sigma}\,\delta(E_j(H_{V_n}))^{\gamma + \sigma}}{\int_{\mathbb{R}^d} |V_n(x)|^{\gamma + d/2}\,dx} \longrightarrow +\infty \qquad (n \to \infty).$$

### Idea of the proof

Write $x = (x_1, x_2, x') \in \mathbb{R}^2 \times \mathbb{R}^{d-2}$, $r = |x|$, $\omega = x/r$, and $P_\pm(\omega) := (x_1 \pm i x_2)^2 / r^2$. We take
$$V(x) = V_0(r) + V_-(x) + V_+(x),$$
where $V_0(r) = -V_* \mathbf{1}_{[0, 1]}(r) - c_d r^{-2} \mathbf{1}_{(1, \infty)}(r)$ with $c_d = (d^2 - 1)/4$, $V_-(x) = \mu^{1/2} \mathbf{1}_{(1/2, 3/4)}(r) P_-(\omega)$, and $V_+(x) = w(r) P_+(\omega)$ supported on $r \ge 1/\mu$.

1. The tail $-c_d r^{-2} \mathbf{1}_{(1, \infty)}$ belongs to $L^p(\mathbb{R}^d)$ for every $p > d/2$ and cancels the $\ell = 1$ centrifugal barrier on $(1, \infty)$, reducing the radial operator in the two degenerate $\ell = 1$, $m = \pm 1$ channels to $-\partial_r^2$ on $(1, \infty)$. Choosing $V_* > 0$ so that the regular interior $\ell = 1$ solution has zero derivative at $r = 1$ gives both channels a zero-energy resonance with matching Wronskian $\mathcal{W}(k) = i k + O(k^2)$, while every channel of odd degree $\ell \ge 3$ remains strictly positive with exterior Bessel index $\nu_\ell \ge \sqrt{33}/2 > 5/2$.
2. A single-channel perturbation $w(r) = \eta \mu^2 \tilde w(\mu r)$ at momentum $k = \mu q$ contributes $O(\eta \mu)$ against $\mathcal{W}(\mu q) = O(\mu)$, leaving no small parameter. Coupling the two channels unidirectionally—$V_-$ shifts azimuthal weight $m \mapsto m - 2$ inside $(1/2, 3/4)$ and $V_+$ shifts $m \mapsto m + 2$ outside $1/\mu$—produces a $2 \times 2$ secular determinant whose leading part is
   $$\mathcal{W}(\mu q)^2 - \mu^{1/2} c_-(\mu q)\,\alpha_d \int_{1/\mu}^\infty w(r)\,e^{2 i \mu q (r - 1)}\,dr.$$
   Setting $w(r) = 2 \mu^{5/2} h(2(\mu r - 1))$ balances both terms at order $\mu^2$ while keeping the weighted integral norms of both $V_-$ and $V_+$ at order $\mu^{1/2} \to 0$.
3. Because the sequence $q_j = i \tau_j$ with $\tau_j = \frac{1}{4} j^{-(1+\varepsilon)}$ is summable, multiplying its Blaschke product by $\exp(-(-i z)^{-\beta})$ for $\beta \in (\frac{1}{1+\varepsilon}, 1)$ yields a function $\Psi_0$ holomorphic on $\mathbb{C}_+$ and $C^\infty$ on $\mathbb{R}$ vanishing at every $q_j$ (Section 2). A Cauchy–Pompeiu cutoff gives a bounded linear operator $\mathcal{E}$ sending any holomorphic function $A$ on $D(0, 2)$ to an element of the weighted Beurling convolution algebra $\mathcal{A}_3 = L^1([0, \infty), (1 + t)^3\,dt)$ whose Laplace transform equals $A(q_j)$ at every $j \ge 1$.
4. Every free Bessel Green's function for $\nu \ge 5/2$ is written as a Laplace transform with an explicit kernel bounded uniformly in $\nu$ in $\mathcal{A}_3$ (Section 3), and Krein matching at $r = 1$ lifts all radial Green's functions to $\mathcal{A}_3$ uniformly in odd $\ell \ge 1$ (Section 4). Working on the $O(d-2)$-invariant odd-$m$ spherical harmonics (Section 5), a tame convolution estimate makes the full multi-channel Neumann series and the resulting fixed-point map for $h \in \mathcal{A}_3$ a strict contraction for sufficiently small $\mu > 0$, and gives $|w(r)| \le C (1 + r)^{-3}$ (Section 6). Evaluating the Laplace transform at each $q_j$ yields a nonzero $\psi_j \in H^2(\mathbb{R}^d)$ solving $(-\Delta + V)\psi_j = E_j \psi_j$ (Section 7).

### How computation enters

The proofs of Theorem 1.1 and Corollary 1.2 are purely analytic and do not rely on any computer-assisted step. The accompanying script `verify.py` (using exact symbolic arithmetic in SymPy and certified ball arithmetic in `python-flint`, with no floating-point literals) serves as an independent check of the algebraic identities, signs, differential-operator and recurrence formulas, Krein matching identities, fixed-point determinant equivalence, explicit elementary inequalities, and sample certified evaluations of the Bessel Laplace-kernel representation and interior resonance parameters.

---

## 2. The Beurling algebra $\mathcal{A}_3$ and the interpolation operator $\mathcal{E}$

Write $\mathbb{C}_+ := \{z \in \mathbb{C} : \operatorname{Im} z > 0\}$, $\overline{\mathbb{C}_+} := \{z \in \mathbb{C} : \operatorname{Im} z \ge 0\}$, and $D(z_0, R) := \{z \in \mathbb{C} : |z - z_0| < R\}$. Define the weighted Lebesgue space
$$\mathcal{A}_3 := \left\{ f \in L^1([0, \infty); \mathbb{C}) : \|f\|_3 := \int_0^\infty (1 + t)^3 |f(t)|\,dt < \infty \right\},$$
and write $\|f\|_0 := \int_0^\infty |f(t)|\,dt \le \|f\|_3$. For $f, g \in \mathcal{A}_3$, define the convolution $(f * g)(t) := \int_0^t f(t - s) g(s)\,ds$ ($t \ge 0$), and for $a \ge 0$ define the right shift $(T_a f)(t) := f(t - a)$ for $t \ge a$ and $(T_a f)(t) := 0$ for $0 \le t < a$. Let $\mathcal{A}_3^+ := \mathbb{C} \oplus \mathcal{A}_3$ be the unitalization with product
$$(c_1, f_1) * (c_2, f_2) := (c_1 c_2,\; c_1 f_2 + c_2 f_1 + f_1 * f_2),$$
unit $\mathbf{1} := (1, 0)$, and norms $\|(c, f)\|_0 := |c| + \|f\|_0$ and $\|(c, f)\|_3 := |c| + \|f\|_3$. We identify $c \in \mathbb{C}$ with $(c, 0)$ and $f \in \mathcal{A}_3$ with $(0, f)$. For $q \in \overline{\mathbb{C}_+}$, define the Laplace–Fourier transform
$$\widehat{f}(q) := \int_0^\infty f(t)\,e^{i q t}\,dt \quad (f \in \mathcal{A}_3), \qquad \widehat{(c, f)}(q) := c + \widehat{f}(q) \quad ((c, f) \in \mathcal{A}_3^+).$$

**Lemma 2.1.** *The space $\mathcal{A}_3$ is a separable Banach space, and $\mathcal{A}_3^+$ is a commutative unital Banach algebra under $\|\cdot\|_3$. For all $x, y \in \mathcal{A}_3^+$, $f, g \in \mathcal{A}_3$, $a \ge 0$, and $q \in \overline{\mathbb{C}_+}$:*

1. *$\|x * y\|_0 \le \|x\|_0 \|y\|_0$, $\|x * y\|_3 \le \|x\|_3 \|y\|_3$, and $\|f * g\|_3 \le 4\bigl(\|f\|_3 \|g\|_0 + \|f\|_0 \|g\|_3\bigr)$.*
2. *$\|T_a f\|_0 = \|f\|_0$, $\|T_a f\|_3 \le (1 + a)^3 \|f\|_3$, and $\widehat{T_a f}(q) = e^{i q a} \widehat{f}(q)$.*
3. *The map $x \mapsto \widehat{x}(q)$ is a unital algebra homomorphism with $|\widehat{x}(q)| \le \|x\|_0 \le \|x\|_3$.*
4. *If $f \in \mathcal{A}_3$ has a continuous representative (still denoted $f$) on $[0, \infty)$ with $f(0) = 0$ and $M_f := \sup_{u \ge 0} (1 + u)^3 |f(u)| < \infty$, then the function $t \mapsto \int_0^t f(t - s) g(s)\,ds$ is continuous on $[0, \infty)$, vanishes at $t = 0$, and satisfies $(1 + t)^3 |(f * g)(t)| \le M_f \|g\|_3$ for every $t \ge 0$.*

*Proof.* The map $f \mapsto (1 + t)^3 f$ is a surjective linear isometry from $\mathcal{A}_3$ onto $L^1([0, \infty); \mathbb{C})$, so $\mathcal{A}_3$ is a separable Banach space (and $\mathcal{A}_3^+$ is a Banach space). For all $u, s \ge 0$, we have $1 + u + s \le (1 + u)(1 + s)$ and, setting $A = 1 + u$ and $B = 1 + s$,
$$4(A^3 + B^3) - (A + B)^3 = 3(A + B)(A - B)^2 \ge 0,$$
so $(1 + u + s)^3 \le (A + B)^3 \le 4\bigl((1 + u)^3 + (1 + s)^3\bigr)$. By Tonelli's theorem, for $f, g \in \mathcal{A}_3$,
$$\int_0^\infty \int_0^t |f(t - s)|\,|g(s)|\,ds\,dt = \int_0^\infty \int_0^\infty |f(u)|\,|g(s)|\,du\,ds = \|f\|_0 \|g\|_0,$$
and the same substitution $t = u + s$ with the two weight inequalities gives $\|f * g\|_3 \le \|f\|_3 \|g\|_3$ and $\|f * g\|_3 \le 4(\|f\|_3 \|g\|_0 + \|f\|_0 \|g\|_3)$. In particular $f * g$ is finite a.e. and lies in $\mathcal{A}_3$. Commutativity and associativity of $*$ follow from Fubini's theorem. For $x = (c_1, f_1)$ and $y = (c_2, f_2)$,
$$\|x * y\|_k \le |c_1||c_2| + |c_1|\|f_2\|_k + |c_2|\|f_1\|_k + \|f_1\|_k \|f_2\|_k = \|x\|_k \|y\|_k \qquad (k \in \{0, 3\}),$$
proving (1).

For (2), substituting $t = a + u$ gives $\|T_a f\|_0 = \|f\|_0$, $\|T_a f\|_3 = \int_0^\infty (1 + a + u)^3 |f(u)|\,du \le (1 + a)^3 \|f\|_3$, and $\widehat{T_a f}(q) = e^{i q a} \widehat{f}(q)$. For (3), since $\operatorname{Im} q \ge 0$, $|e^{i q t}| = e^{-t \operatorname{Im} q} \le 1$, so $|\widehat{(c, f)}(q)| \le |c| + \|f\|_0 = \|(c, f)\|_0 \le \|(c, f)\|_3$, and Fubini's theorem yields $\widehat{f * g}(q) = \widehat{f}(q)\widehat{g}(q)$, hence $\widehat{x * y}(q) = \widehat{x}(q)\widehat{y}(q)$.

For (4), extend $f$ by $0$ on $(-\infty, 0)$. Since $f(0) = 0$ and $|f(u)| \le M_f (1 + u)^{-3}$ for $u \ge 0$, $f$ is continuous and bounded on $\mathbb{R}$ by $M_f$. For every $t \ge 0$, $(f * g)(t) = \int_0^\infty f(t - s) g(s)\,ds$; since $|f(t - s) g(s)| \le M_f |g(s)| \in L^1([0, \infty))$ and $f$ is continuous on $\mathbb{R}$, dominated convergence shows continuity in $t$, and at $t = 0$ the integrand vanishes for all $s \ge 0$. Finally,
$$(1 + t)^3 |(f * g)(t)| \le \int_0^t (1 + t - s)^3 |f(t - s)| \cdot (1 + s)^3 |g(s)|\,ds \le M_f \|g\|_3. \qquad \square$$

Now fix $\varepsilon > 0$ and set
$$\tau_j := \frac{1}{4}\, j^{-(1 + \varepsilon)}, \qquad q_j := i \tau_j \quad (j \in \mathbb{N} := \{1, 2, \dots\}), \qquad \beta := \frac{1 + \varepsilon/2}{1 + \varepsilon} \in \left(\frac{1}{1 + \varepsilon}, 1\right).$$
Observe that $\frac{1}{4} = \tau_1 > \tau_2 > \dots > 0$ and
$$S_\varepsilon := \sum_{j=1}^\infty \tau_j \le \frac{1}{4}\left(1 + \int_1^\infty t^{-(1 + \varepsilon)}\,dt\right) = \frac{1}{4}\left(1 + \frac{1}{\varepsilon}\right) < \infty.$$
Let $\Omega := \mathbb{C} \setminus (-i[0, \infty))$. For $z \in \Omega$, we have $-i z \in \mathbb{C} \setminus (-\infty, 0]$, so $(-i z)^{-\beta} := \exp(-\beta \operatorname{Log}(-i z))$ is holomorphic on $\Omega$, where $\operatorname{Log}$ is the principal logarithm with $\arg \in (-\pi, \pi)$. Define
$$B(z) := \prod_{j=1}^\infty \frac{z - i \tau_j}{z + i \tau_j}, \qquad \Psi_0(z) := B(z)\exp\!\bigl(-(-i z)^{-\beta}\bigr) \quad (z \in \Omega), \qquad \Psi_0(0) := 0.$$

**Lemma 2.2.** *The product defining $B$ converges locally uniformly on $\Omega$. The function $\Psi_0$ is holomorphic on $\Omega$, and its zero set in $\Omega$ is precisely $\{q_j : j \in \mathbb{N}\}$. Moreover, $\Psi_0$ is continuous and bounded on $\overline{\mathbb{C}_+}$, its restriction to $\mathbb{R}$ belongs to $C^\infty(\mathbb{R})$ with $\Psi_0^{(n)}(0) = 0$, and $\sup_{x \in \mathbb{R}} |\Psi_0^{(n)}(x)| < \infty$ for every integer $n \ge 0$.*

*Proof.* On any compact $E \subset \Omega$, $\delta_E := \operatorname{dist}(E, -i[0, \infty)) > 0$, so for every $z \in E$ and $j \ge 1$,
$$\left|\frac{z - i \tau_j}{z + i \tau_j} - 1\right| = \frac{2 \tau_j}{|z + i \tau_j|} \le \frac{2 \tau_j}{\delta_E}.$$
Since $\sum_{j=1}^\infty \tau_j = S_\varepsilon < \infty$, the infinite product converges uniformly on $E$ to a holomorphic function $B$ on $\Omega$ that vanishes solely where a factor vanishes, namely at $\{q_j : j \in \mathbb{N}\}$. Since $\exp(-(-i z)^{-\beta})$ is holomorphic and nonvanishing on $\Omega$, $\Psi_0$ is holomorphic on $\Omega$ with the same zero set.

Set
$$\theta_0 := \min\!\left(\frac{\pi}{4},\, \frac{\pi(1 - \beta)}{4 \beta}\right) \in \left(0, \frac{\pi}{4}\right], \qquad \rho := \min\!\left(\frac{1}{2},\, \sin\theta_0\right) \in \left(0, \frac{1}{2}\right].$$
Let $q \in \overline{\mathbb{C}_+} \setminus \{0\}$ and let $z \in \mathbb{C}$ satisfy $|z - q| \le \rho |q|$. Writing $w := -i q$ (so $|w| = |q|$ and $|\arg w| \le \pi/2$) and $\xi := (z - q)/q$ (so $|\xi| \le \rho \le \sin\theta_0 \le 1/\sqrt{2}$), we have $\operatorname{Re}(1 + \xi) \ge 1 - \rho \ge 1/2 > 0$ (so $\arg(1 + \xi) \in (-\pi/2, \pi/2)$). Writing $\xi = x + i y$ with $x, y \in \mathbb{R}$, the identity $|\xi|^2 |1 + \xi|^2 - y^2 = (x^2 + y^2 + x)^2 \ge 0$ gives $|\sin\arg(1 + \xi)| = |y|/|1 + \xi| \le |\xi| \le \sin\theta_0$, so $|\arg(1 + \xi)| \le \theta_0$. Hence $-i z = w(1 + \xi)$ has argument in $[-\frac{\pi}{2} - \theta_0, \frac{\pi}{2} + \theta_0] \subset [-\frac{3\pi}{4}, \frac{3\pi}{4}] \subset (-\pi, \pi)$, so $\overline{D(q, \rho |q|)} \subset \Omega$ and
$$\beta |\arg(-i z)| \le \frac{\pi \beta}{2} + \frac{\pi(1 - \beta)}{4} = \frac{\pi}{2} - \frac{\pi(1 - \beta)}{4}.$$
Since $|{-i z}| = |z| \le (1 + \rho)|q| \le 2|q|$, it follows that
$$\operatorname{Re}\bigl((-i z)^{-\beta}\bigr) = |z|^{-\beta}\cos\bigl(\beta \arg(-i z)\bigr) \ge c_2 |q|^{-\beta}, \qquad c_2 := 2^{-\beta}\sin\!\left(\frac{\pi(1 - \beta)}{4}\right) > 0.$$

Next, since $\operatorname{Im} q \ge 0$ and $\tau_j > 0$, we have $|q + i\tau_j|^2 = (\operatorname{Re} q)^2 + (\operatorname{Im} q + \tau_j)^2 \ge |q|^2 + \tau_j^2$, so $|q + i\tau_j| \ge \max(|q|, \tau_j)$. Because $|z - q| \le \frac{1}{2}|q|$:
- if $\tau_j \le |q|$, then $|z + i\tau_j| \ge |q| - \frac{1}{2}|q| = \frac{1}{2}|q|$, so $\bigl|\frac{z - i\tau_j}{z + i\tau_j}\bigr| \le 1 + \frac{4\tau_j}{|q|} \le \min\bigl(5, e^{4\tau_j/|q|}\bigr)$;
- if $\tau_j > |q|$, then $|z + i\tau_j| \ge \tau_j - \frac{1}{2}|q| > \frac{1}{2}\tau_j$ and $|z - i\tau_j| \le \frac{3}{2}|q| + \tau_j < \frac{5}{2}\tau_j$, so $\bigl|\frac{z - i\tau_j}{z + i\tau_j}\bigr| \le 5$.

If $|q| > 1$, then $\tau_j \le 1/4 < |q|$ for all $j \ge 1$, so $|B(z)| \le \exp(4 S_\varepsilon / |q|) \le e^{4 S_\varepsilon}$ and $|\Psi_0(z)| \le e^{4 S_\varepsilon}$. If $0 < |q| \le 1$, set $J := \lfloor |q|^{-1/(1+\varepsilon)} \rfloor \ge 1$. Then $J > |q|^{-1/(1+\varepsilon)} - 1 \ge 0$, and since $J \ge 1$ we have $2J \ge J + 1 > |q|^{-1/(1+\varepsilon)}$, so $J \ge \frac{1}{2}|q|^{-1/(1+\varepsilon)}$. For every $j > J$, $\tau_j = \frac{1}{4} j^{-(1+\varepsilon)} < \frac{1}{4}|q| < |q|$, and
$$\sum_{j = J + 1}^\infty \tau_j \le \frac{1}{4}\int_J^\infty t^{-(1+\varepsilon)}\,dt = \frac{J^{-\varepsilon}}{4\varepsilon} \le \frac{2^\varepsilon}{4\varepsilon}\,|q|^{\varepsilon/(1+\varepsilon)}.$$
Bounding each of the first $J$ factors by $5$ gives
$$|B(z)| \le 5^J \exp\!\left(\frac{2^\varepsilon}{\varepsilon}\,|q|^{-1/(1+\varepsilon)}\right) \le \exp\!\bigl(C_\varepsilon |q|^{-1/(1+\varepsilon)}\bigr), \qquad C_\varepsilon := \log 5 + \frac{2^\varepsilon}{\varepsilon}.$$
Since $\beta > \frac{1}{1+\varepsilon}$, we have $C_\varepsilon s^{1/(1+\varepsilon)} - \frac{c_2}{2} s^\beta \to -\infty$ as $s \to +\infty$, so $K_\varepsilon := \sup_{s \ge 1} \exp\bigl(C_\varepsilon s^{1/(1+\varepsilon)} - \frac{c_2}{2} s^\beta\bigr) < \infty$. Hence for all $0 < |q| \le 1$ and $|z - q| \le \rho |q|$,
$$|\Psi_0(z)| \le K_\varepsilon \exp\!\left(-\frac{c_2}{2}\,|q|^{-\beta}\right).$$

Applying Cauchy's estimate on the circle $|z - q| = \rho |q|$ yields, for every integer $n \ge 0$,
$$|\Psi_0^{(n)}(q)| \le \begin{cases} \dfrac{n!\, K_\varepsilon}{(\rho |q|)^n}\exp\!\left(-\dfrac{c_2}{2}\,|q|^{-\beta}\right), & q \in \overline{\mathbb{C}_+},\; 0 < |q| \le 1, \\[8pt] \dfrac{n!\, e^{4 S_\varepsilon}}{(\rho |q|)^n}, & q \in \overline{\mathbb{C}_+},\; |q| > 1. \end{cases}$$
In particular, $\lim_{q \to 0,\, q \in \overline{\mathbb{C}_+} \setminus \{0\}} \Psi_0^{(n)}(q) = 0$ and $\sup_{q \in \overline{\mathbb{C}_+} \setminus \{0\}} |\Psi_0^{(n)}(q)| < \infty$ for every $n \ge 0$. For $n = 0$ this shows that $\Psi_0$ is continuous and bounded on $\overline{\mathbb{C}_+}$. On $\mathbb{R}$, $\Psi_0$ is $C^\infty$ on $\mathbb{R} \setminus \{0\}$; by induction on $n$, applying the mean value theorem to the real and imaginary parts of $\Psi_0^{(n)}$ between $0$ and $x \ne 0$ shows that $\Psi_0^{(n+1)}(0)$ exists and equals $0$, and $\Psi_0^{(n+1)}$ is continuous at $0$. Thus $\Psi_0|_{\mathbb{R}} \in C^\infty(\mathbb{R})$ with all derivatives bounded and vanishing at $0$. $\square$

Let $\mathcal{O}(D(0, 2))$ denote the vector space of holomorphic functions $A : D(0, 2) \to \mathbb{C}$, equipped with the norm $\|A\|_* := \sup_{|\zeta| \le 3/2} |A(\zeta)|$ (a norm by the identity theorem).

**Lemma 2.3.** *There exist a linear operator $\mathcal{E} : \mathcal{O}(D(0, 2)) \to \mathcal{A}_3$ and a constant $C_{\mathcal{E}} \in (0, \infty)$ (depending only on $\varepsilon$) such that for every $A \in \mathcal{O}(D(0, 2))$, the function $a := \mathcal{E}(A)$ is continuous on $[0, \infty)$ with $a(0) = 0$, satisfies*
$$\sup_{t \ge 0} (1 + t)^5 |a(t)| \le C_{\mathcal{E}} \|A\|_*, \qquad \|a\|_3 \le C_{\mathcal{E}} \|A\|_*, \qquad \sup_{t \ge 0} (1 + t)^3 |a(t)| \le C_{\mathcal{E}} \|A\|_*,$$
*and satisfies $\widehat{a}(q_j) = A(q_j)$ for every $j \in \mathbb{N}$.*

*Proof.* Fix $\chi_1 \in C_c^\infty(\mathbb{C})$ with $\chi_1(z) = 1$ for $|z| \le 1/2$ and $\chi_1(z) = 0$ for $|z| \ge 1$, and fix $\chi_2 \in C^\infty(\mathbb{R})$ with $\chi_2(y) = 1$ for $y \ge -1/8$ and $\chi_2(y) = 0$ for $y \le -1/4$. Set
$$K := \left\{\zeta \in \mathbb{C} : \tfrac{1}{2} \le |\zeta| \le 1,\; \operatorname{Im}\zeta \ge -\tfrac{1}{4}\right\}, \qquad U_K := \left\{\zeta \in \mathbb{C} : \tfrac{3}{8} < |\zeta| < \tfrac{5}{4},\; \operatorname{Im}\zeta > -\tfrac{5}{16}\right\}.$$
If $\zeta \in U_K$ has $\operatorname{Re}\zeta = 0$ and $\operatorname{Im}\zeta \le 0$, then $|\zeta| = -\operatorname{Im}\zeta < 5/16 < 3/8$, a contradiction; and $|q_j| = \tau_j \le 1/4 < 3/8$ for all $j \ge 1$. Hence $K \subset U_K \subset \Omega \setminus \{q_j : j \in \mathbb{N}\}$, so by Lemma 2.2 the function $1/\Psi_0$ is holomorphic on $U_K$.

Write $\partial_{\bar\zeta} := \frac{1}{2}(\partial_x + i \partial_y)$ for $\zeta = x + i y$, and let $dA(\zeta) = dx\,dy$ be Lebesgue measure on $\mathbb{C}$. Given $A \in \mathcal{O}(D(0, 2))$, define
$$g_A(\zeta) := \begin{cases} \dfrac{(1 - i\zeta)^2\, A(\zeta)\, \chi_2(\operatorname{Im}\zeta)\, \partial_{\bar\zeta}\chi_1(\zeta)}{\Psi_0(\zeta)}, & \zeta \in U_K, \\[8pt] 0, & \zeta \notin U_K. \end{cases}$$
Since $\operatorname{supp}(\partial_{\bar\zeta}\chi_1) \subset \{1/2 \le |\zeta| \le 1\}$ and $\operatorname{supp}\chi_2 \subset [-1/4, \infty)$, we have $g_A \in C_c^\infty(\mathbb{C})$ with $\operatorname{supp} g_A \subset K$. By Cauchy's estimates on disks of radius $1/2$ centered at points of $\overline{D(0, 1)}$, $\sup_{|\zeta| \le 1} |A^{(n)}(\zeta)| \le n!\, 2^n \|A\|_*$ for all $n \ge 0$. By the Leibniz rule, for every multi-index $\alpha = (\alpha_1, \alpha_2) \in \mathbb{Z}_{\ge 0}^2$ there is $c_{\alpha, \varepsilon} < \infty$ with $\|\partial_x^{\alpha_1} \partial_y^{\alpha_2} g_A\|_{L^\infty(\mathbb{C})} \le c_{\alpha, \varepsilon} \|A\|_*$.

Define
$$u_A(q) := \frac{1}{\pi} \iint_{\mathbb{C}} \frac{g_A(\zeta)}{q - \zeta}\,dA(\zeta) = \frac{1}{\pi} \iint_{\mathbb{C}} \frac{g_A(q - \xi)}{\xi}\,dA(\xi), \qquad q \in \mathbb{C}.$$
Since $\xi^{-1} \in L^1_{\mathrm{loc}}(\mathbb{C})$ and $g_A \in C_c^\infty(\mathbb{C})$, differentiating under the integral sign gives $u_A \in C^\infty(\mathbb{C})$ and $\partial^\alpha u_A(q) = \frac{1}{\pi} \iint_K \frac{\partial^\alpha g_A(\zeta)}{q - \zeta}\,dA(\zeta)$. For $|q| \le 2$, every $\zeta \in K$ satisfies $|q - \zeta| \le 3$, so
$$|\partial^\alpha u_A(q)| \le \frac{\|\partial^\alpha g_A\|_\infty}{\pi} \iint_{|\xi| \le 3} \frac{dA(\xi)}{|\xi|} = 6 \|\partial^\alpha g_A\|_\infty.$$
For $|q| > 2$, every $\zeta \in K$ satisfies $|q - \zeta| \ge |q| - 1 > |q|/2$, and $\operatorname{area}(K) \le \pi$, so for every integer $n \ge 0$,
$$|\partial_x^n u_A(q)| = \left|\frac{1}{\pi}\iint_K g_A(\zeta)\,\frac{(-1)^n n!}{(q - \zeta)^{n+1}}\,dA(\zeta)\right| \le n!\, 2^{n+1} |q|^{-n-1} \|g_A\|_\infty.$$
Moreover, for any $q \in \mathbb{C}$, using $d\bar\zeta \wedge d\zeta = 2 i\, dA(\zeta)$ and Stokes' theorem on $D(0, R) \setminus D(q, \delta)$ (with $R > |q| + 2$ and $\delta \in (0, 1)$, so $g_A = 0$ on $\partial D(0, R)$; reversing the clockwise inner boundary to counterclockwise flips $q - \zeta$ to $\zeta - q$),
$$\partial_{\bar q} u_A(q) = \lim_{\delta \to 0^+} \frac{1}{2\pi i} \iint_{D(0, R) \setminus D(q, \delta)} d\!\left(\frac{g_A(\zeta)}{q - \zeta}\,d\zeta\right) = \lim_{\delta \to 0^+} \frac{1}{2\pi i} \oint_{|\zeta - q| = \delta} \frac{g_A(\zeta)}{\zeta - q}\,d\zeta = g_A(q).$$

Now define $F_A$ on $\overline{\mathbb{C}_+}$ by
$$F_A(q) := \chi_1(q) A(q) - \Psi_0(q)(1 - i q)^{-2} u_A(q),$$
interpreting $\chi_1(q) A(q)$ as $0$ for $|q| \ge 1$. For $q \in \overline{\mathbb{C}_+}$, $|1 - i q|^2 = (1 + \operatorname{Im} q)^2 + (\operatorname{Re} q)^2 \ge 1 + |q|^2 \ge \frac{1}{2}(1 + |q|)^2$, so $(1 - i q)^{-2}$ is holomorphic on $\mathbb{C}_+$ and bounded with all derivatives: $|\partial_x^n (1 - i x)^{-2}| = (n + 1)!\, |1 - i x|^{-n-2}$. On $\mathbb{C}_+$, $F_A$ is $C^\infty$ and $\chi_2(\operatorname{Im} q) = 1$; since $A$, $\Psi_0$, and $(1 - i q)^{-2}$ are holomorphic (where defined),
$$\partial_{\bar q} F_A(q) = A(q)\,\partial_{\bar q}\chi_1(q) - \Psi_0(q)(1 - i q)^{-2} g_A(q) = 0$$
both for $q \in U_K \cap \mathbb{C}_+$ and (as both terms vanish) for $q \in \mathbb{C}_+ \setminus K$. Thus $F_A$ is holomorphic on $\mathbb{C}_+$. By Lemma 2.2 and the bounds on $u_A$ and $A$, $F_A$ is continuous on $\overline{\mathbb{C}_+}$, $F_A|_{\mathbb{R}} \in C^\infty(\mathbb{R})$, and there exist constants $B_{n, \varepsilon} < \infty$ such that
$$|F_A(q)| \le B_{0, \varepsilon} (1 + |q|)^{-3} \|A\|_* \quad (q \in \overline{\mathbb{C}_+}), \qquad |F_A^{(n)}(x)| \le B_{n, \varepsilon} (1 + |x|)^{-3} \|A\|_* \quad (x \in \mathbb{R},\; 0 \le n \le 5).$$

Define $a(t) := \frac{1}{2\pi} \int_{-\infty}^\infty F_A(x) e^{-i x t}\,dx$ for $t \in \mathbb{R}$, and set $\mathcal{E}(A) := a|_{[0, \infty)}$. Linearity of $\mathcal{E}$ is immediate. Since $F_A \in L^1(\mathbb{R})$, $a$ is continuous on $\mathbb{R}$ by dominated convergence. For $t \le 0$ and any $\delta > 0$, Cauchy's theorem on the upper half-disk $\{z : |z - i\delta| \le R,\, \operatorname{Im} z \ge \delta\}$ gives $\int_{-R}^R F_A(x + i\delta) e^{-i(x + i\delta)t}\,dx + \int_{\Gamma_{R,\delta}} F_A(z) e^{-i z t}\,dz = 0$; since $|e^{-i z t}| = e^{t \operatorname{Im} z} \le 1$ and $|F_A(z)| = O(R^{-3})$ on $\Gamma_{R, \delta}$, letting $R \to \infty$ gives $\int_{-\infty}^\infty F_A(x + i\delta) e^{-i(x + i\delta)t}\,dx = 0$, and letting $\delta \to 0^+$ by dominated convergence yields $a(t) = 0$. In particular, $a(0) = 0$.

For $t \ge 0$, integrating by parts $5$ times (all boundary terms vanish since $F_A^{(n)}(x) = O(|x|^{-3})$) gives $(i t)^5 a(t) = \frac{1}{2\pi} \int_{-\infty}^\infty F_A^{(5)}(x) e^{-i x t}\,dx$. Since $\int_{-\infty}^\infty (1 + |x|)^{-3}\,dx = 1$, we obtain $|a(t)| \le \frac{B_{0,\varepsilon}}{2\pi} \|A\|_*$ and $t^5 |a(t)| \le \frac{B_{5,\varepsilon}}{2\pi} \|A\|_*$. Using $(1 + t)^5 \le 16(1 + t^5)$ (by convexity of $s \mapsto s^5$ on $[0, \infty)$), we get
$$\sup_{t \ge 0} (1 + t)^5 |a(t)| \le \frac{8(B_{0,\varepsilon} + B_{5,\varepsilon})}{\pi}\,\|A\|_* =: C_{\mathcal{E}} \|A\|_*.$$
Since $(1 + t)^3 \le (1 + t)^5$ and $\int_0^\infty (1 + t)^{-2}\,dt = 1$, both $\sup_{t \ge 0} (1 + t)^3 |a(t)| \le C_{\mathcal{E}} \|A\|_*$ and $\|a\|_3 \le C_{\mathcal{E}} \|A\|_*$ follow with the same constant.

Finally, for any $q \in \mathbb{C}_+$, since $\int_{-\infty}^\infty \int_0^\infty |F_A(x)| e^{-t \operatorname{Im} q}\,dt\,dx < \infty$, Fubini's theorem gives
$$\widehat{a}(q) = \frac{1}{2\pi} \int_{-\infty}^\infty F_A(x) \left(\int_0^\infty e^{i(q - x)t}\,dt\right) dx = \frac{1}{2\pi i} \int_{-\infty}^\infty \frac{F_A(x)}{x - q}\,dx.$$
For $0 < \delta < \operatorname{Im} q$, Cauchy's integral formula on $\{z : |z - i\delta| \le R,\, \operatorname{Im} z \ge \delta\}$ with $R \to \infty$ gives $F_A(q) = \frac{1}{2\pi i} \int_{-\infty}^\infty \frac{F_A(x + i\delta)}{x + i\delta - q}\,dx$, and letting $\delta \to 0^+$ by dominated convergence (since $|x + i\delta - q| \ge \frac{1}{2}\operatorname{Im} q$ for $\delta \le \frac{1}{2}\operatorname{Im} q$) yields $\widehat{a}(q) = F_A(q)$. At $q = q_j = i \tau_j$, we have $|q_j| \le 1/4 < 1/2$, so $\chi_1(q_j) = 1$ and $\Psi_0(q_j) = 0$, whence $\widehat{a}(q_j) = A(q_j)$. $\square$

---

## 3. Laplace representation of the free Bessel Green's function

For $\lambda > 0$ and $z \in \mathbb{C}$, define the normalized Bessel entire function
$$\mathcal{J}_\lambda(z) := \sum_{n=0}^\infty \frac{(-1)^n}{n!\,(\lambda + 1)_n}\left(\frac{z}{4}\right)^n, \qquad (\lambda + 1)_0 := 1, \quad (\lambda + 1)_n := \prod_{m=1}^n (\lambda + m).$$
Since $(\lambda + 1)_n \ge (\lambda + 1)^n$, the series converges locally uniformly on $\mathbb{C}$, with $\mathcal{J}_\lambda(0) = 1$. For any $z \in \mathbb{C}$, setting $u(r) := r^{\lambda + 1/2} \mathcal{J}_\lambda(z r^2)$ on $(0, \infty)$ and differentiating term by term gives, using $(\lambda + 2n + \frac{1}{2})(\lambda + 2n - \frac{1}{2}) - (\lambda^2 - \frac{1}{4}) = 4n(\lambda + n)$,
$$-u''(r) + \frac{\lambda^2 - 1/4}{r^2}\,u(r) = z\,u(r) \qquad (r > 0), \tag{3.1}$$
and $u(1) = \mathcal{J}_\lambda(z)$, $u'(1) = (\lambda + \frac{1}{2})\mathcal{J}_\lambda(z) + 2 z \mathcal{J}_\lambda'(z)$.

For $\nu > 1/2$ and $\kappa > 0$, define on $(0, \infty)$
$$u_{1, \nu}(r; \kappa) := r^{\nu + 1/2} \mathcal{J}_\nu(-\kappa^2 r^2), \qquad v_{1, \nu}(r; \kappa) := u_{1, \nu}(r; \kappa) \int_r^\infty \frac{ds}{u_{1, \nu}(s; \kappa)^2}.$$
Every term in $\mathcal{J}_\nu(-\kappa^2 r^2) = \sum_{n=0}^\infty \frac{(\kappa r / 2)^{2n}}{n!\,(\nu + 1)_n}$ is nonnegative, so $u_{1, \nu}(\cdot; \kappa)$ is strictly positive, strictly increasing, and satisfies $u_{1, \nu}(r; \kappa) \ge r^{\nu + 1/2}$. Thus $u_{1, \nu}(s; \kappa)^{-2} \le s^{-2\nu - 1}$ is integrable on $[r, \infty)$, and $u_{1, \nu}, v_{1, \nu} \in C^\infty((0, \infty))$. Moreover, $(v_{1,\nu}/u_{1,\nu})' = -u_{1,\nu}^{-2}$, so the Wronskian satisfies
$$u_{1, \nu}(r; \kappa)\, v_{1, \nu}'(r; \kappa) - u_{1, \nu}'(r; \kappa)\, v_{1, \nu}(r; \kappa) = -1 \qquad (r > 0). \tag{3.2}$$
Differentiating (3.2) gives $u_{1,\nu} v_{1,\nu}'' = u_{1,\nu}'' v_{1,\nu}$, so both $u_{1,\nu}$ and $v_{1,\nu}$ solve $-u'' + \bigl(\frac{\nu^2 - 1/4}{r^2} + \kappa^2\bigr) u = 0$ on $(0, \infty)$. Define the free Bessel Green's function
$$G_\nu^{\mathrm{free}}(r, r'; i\kappa) := u_{1, \nu}(r_<; \kappa)\, v_{1, \nu}(r_>; \kappa), \qquad r_< := \min(r, r'), \quad r_> := \max(r, r').$$

For $\nu \ge 5/2$, $x = \cos\theta \in (-1, 1)$ ($\theta \in (0, \pi)$), and $z = \cosh u_0 \in (1, \infty)$ ($u_0 > 0$), define
$$p_\nu(x) := \frac{\sqrt{2}}{\pi} \int_0^\theta \frac{\cos(\nu \alpha)}{\sqrt{\cos\alpha - \cos\theta}}\,d\alpha, \qquad q_\nu(z) := \int_{u_0}^\infty \frac{e^{-\nu u}}{\sqrt{2(\cosh u - \cosh u_0)}}\,du,$$
and for $r, r' > 0$ and $\tau \ge 0$, define
$$K_\nu(r, r'; \tau) := \begin{cases}
\dfrac{1}{2}\, p_\nu\!\left(\dfrac{r^2 + r'^2 - \tau^2}{2 r r'}\right), & r_> - r_< < \tau < r_> + r_<, \\[10pt]
\dfrac{\cos(\nu \pi)}{\pi}\, q_\nu\!\left(\dfrac{\tau^2 - r^2 - r'^2}{2 r r'}\right), & \tau > r_> + r_<, \\[8pt]
0, & \text{otherwise.}
\end{cases}$$

**Lemma 3.1.** *There exists an absolute constant $C_K \in (0, \infty)$ such that for every $\nu \ge 5/2$:*

1. *For all $x \in (-1, 1)$, $|p_\nu(x)| \le \frac{4}{\pi}\log\frac{18}{1 + x}$. For all $z \in (1, 2]$, $0 < q_\nu(z) \le \frac{1}{2}\log\frac{81}{z - 1} + 1$. For all $z \ge 2$, $0 < q_\nu(z) \le 2 z^{-3}$. Moreover, $p_\nu$ is continuous on $(-1, 1)$ and $q_\nu$ is continuous on $(1, \infty)$.*
2. *For all $r, r' > 0$ and all $\mu \in (0, 1]$,*
   $$\int_0^\infty |K_\nu(r, r'; \tau)|\,d\tau \le C_K \min(r, r'),$$
   $$\int_0^\infty (1 + \mu \tau)^3 |K_\nu(r, r'; \tau)|\,d\tau \le C_K \min(r, r')\,(1 + \mu(r + r'))^3,$$
   *and*
   $$\int_0^\infty \tau (1 + \tau)^3 |K_\nu(1, 1; \tau)|\,d\tau \le C_K.$$
3. *For every $\mu \in (0, 1]$, setting $K_\nu^{(\mu)}(r, r'; t) := \mu^{-1} K_\nu(r, r'; t/\mu)$, the map $(r, r') \mapsto K_\nu^{(\mu)}(r, r'; \cdot)$ is continuous from $(0, \infty)^2$ into $\mathcal{A}_3$.*

*Proof.* First note that for any $\delta \in (0, 1]$, substituting $v = \delta \sinh^2 y$ gives
$$\int_0^1 \frac{dv}{\sqrt{v(v + \delta)}} = 2 \operatorname{arsinh}(\delta^{-1/2}) = 2 \log\!\bigl(\delta^{-1/2} + \sqrt{1 + \delta^{-1}}\bigr) \le 2 \log(3 \delta^{-1/2}) = \log\frac{9}{\delta}, \tag{3.3}$$
since $1 + \sqrt{2} < 3$.

For $x = \cos\theta \in (-1, 1)$, set $k := \sin(\theta/2) \in (0, 1)$, so $1 - k^2 = \cos^2(\theta/2) = \frac{1 + x}{2} \in (0, 1)$. Using $\cos\alpha - \cos\theta = 2(k^2 - \sin^2(\alpha/2))$ and substituting $s = k^{-1}\sin(\alpha/2) \in (0, 1)$ (so $d\alpha = 2 k (1 - k^2 s^2)^{-1/2}\,ds$), we obtain
$$p_\nu(x) = \frac{2}{\pi} \int_0^1 \frac{\cos(2\nu \arcsin(k s))}{\sqrt{(1 - s^2)(1 - k^2 s^2)}}\,ds.$$
On any compact subset of $(-1, 1)$, $k$ is bounded away from $1$, so the integrand is dominated by a constant times $(1 - s^2)^{-1/2} \in L^1(0, 1)$; hence $p_\nu$ is continuous on $(-1, 1)$ by dominated convergence. For all $k \in (0, 1)$ and $s \in [0, 1)$, we have $1 - s^2 \ge 1 - s$ and $1 - k^2 s^2 \ge \frac{1}{4}(1 - k^2 + 1 - s)$: indeed, if $k^2 \ge 1/2$ then $1 - k^2 s^2 = (1 - k^2) + k^2(1 - s^2) \ge \frac{1}{2}(1 - k^2 + 1 - s)$, while if $k^2 < 1/2$ then $1 - k^2 s^2 > 1/2 \ge \frac{1}{4}(1 - k^2 + 1 - s)$. Substituting $v = 1 - s$ and applying (3.3) with $\delta = 1 - k^2 = (1 + x)/2$ yields $|p_\nu(x)| \le \frac{4}{\pi}\log\frac{18}{1 + x}$.

For $z = \cosh u_0 > 1$ ($u_0 > 0$), substitute $u = u_0 + v$ and use $2(\cosh(u_0 + v) - \cosh u_0) = 4 \sinh(u_0 + v/2)\sinh(v/2)$:
$$q_\nu(z) = \int_0^\infty \frac{e^{-\nu(u_0 + v)}}{\sqrt{4\sinh(u_0 + v/2)\sinh(v/2)}}\,dv.$$
For $u_0 \ge u_* > 0$, $\sinh(u_0 + v/2) \ge u_0 + v/2 \ge u_*$ and $\sinh(v/2) \ge v/2$, so the integrand is bounded by $(2 u_* v)^{-1/2} e^{-\nu v} \in L^1(0, \infty)$; thus $q_\nu$ is continuous on $(1, \infty)$ by dominated convergence. Since $\nu \ge 5/2$ and $u_0 + v > 0$, we have $0 < q_\nu(z) \le q_{5/2}(z)$. If $z \ge 2$, then $e^{u_0} = z + \sqrt{z^2 - 1} > z$ and $\sinh(u_0 + v/2) \ge \sinh u_0 = \sqrt{z^2 - 1} \ge \frac{\sqrt{3}}{2} z$, so $4\sinh(u_0 + v/2)\sinh(v/2) \ge \sqrt{3}\, z v > z v$, and therefore
$$q_{5/2}(z) \le z^{-3} \int_0^\infty v^{-1/2} e^{-5v/2}\,dv = \sqrt{\frac{2\pi}{5}}\, z^{-3} \le 2 z^{-3}.$$
If $1 < z \le 2$, then $\cosh u_0 \le 2 < e^2/2 < \cosh 2$, so $0 < u_0 < 2$. For $y \in (0, 1]$, since $(2n + 1)! \ge 6 \cdot 20^{n - 1}$ for all $n \ge 1$ (as $(2n + 2)(2n + 3) \ge 20$), $\sinh(y)/y = \sum_{n=0}^\infty \frac{y^{2n}}{(2n+1)!} \le 1 + \frac{1}{6}\sum_{m=0}^\infty 20^{-m} = \frac{67}{57} < \sqrt{2}$, so $z - 1 = 2\sinh^2(u_0/2) \le u_0^2$, i.e. $u_0 \ge \sqrt{z - 1} \in (0, 1]$. Thus $4\sinh(u_0 + v/2)\sinh(v/2) \ge v(2 u_0 + v) \ge v(v + \sqrt{z - 1})$, and by (3.3) with $\delta = \sqrt{z - 1}$,
$$q_{5/2}(z) \le \int_0^1 \frac{dv}{\sqrt{v(v + \sqrt{z - 1})}} + \int_1^\infty e^{-5v/2}\,dv \le \log\frac{9}{\sqrt{z - 1}} + 1 = \frac{1}{2}\log\frac{81}{z - 1} + 1.$$
This proves (1).

For (2), by symmetry assume $0 < r \le r'$. Split $(0, \infty)$ into three intervals (noting $K_\nu = 0$ for $\tau \le r' - r$):
- On $I_1 := (r' - r, r' + r)$, set $x = (r^2 + r'^2 - \tau^2)/(2 r r') \in (-1, 1)$, so $\tau = \sqrt{(r' - r)^2 + 2 r r'(1 - x)}$ and $d\tau = \frac{r r'}{\tau}\,|dx|$. If $r \le r'/2$, then $\tau \ge r'/2$, so $\frac{r r'}{\tau} \le 2 r \le \frac{2\sqrt{2}\, r}{\sqrt{1 - x}}$ (since $1 - x < 2$). If $r'/2 < r \le r'$, then $\tau \ge \sqrt{2 r r'(1 - x)}$ and $\sqrt{r r'} \le \sqrt{2}\, r$, so $\frac{r r'}{\tau} \le \frac{r}{\sqrt{1 - x}}$. In both cases $\frac{r r'}{\tau} \le \frac{2\sqrt{2}\, r}{\sqrt{1 - x}}$, and hence
  $$\int_{I_1} |K_\nu(r, r'; \tau)|\,d\tau \le \frac{4\sqrt{2}}{\pi}\, r \int_{-1}^1 \frac{\log(18/(1 + x))}{\sqrt{1 - x}}\,dx \le \frac{4\sqrt{2}}{\pi}(3\log 18 + 1)\, r,$$
  where we split at $x = 0$: $\int_{-1}^0 \log\frac{18}{1+x}\,dx = \log 18 + 1$ and $\int_0^1 \frac{\log 18}{\sqrt{1-x}}\,dx = 2\log 18$. Since $\tau < r + r'$ on $I_1$, $(1 + \mu\tau)^3 \le (1 + \mu(r + r'))^3$.
- On $I_2 := \{\tau > r + r' : 1 < z \le 2\}$, where $z = (\tau^2 - r^2 - r'^2)/(2 r r')$, we have $d\tau = \frac{r r'}{\tau}\,dz \le \frac{r r'}{r + r'}\,dz \le r\,dz$ and $\tau = \sqrt{(r + r')^2 + 2 r r'(z - 1)} \le \sqrt{2}(r + r') \le 2(r + r')$, so $(1 + \mu\tau)^3 \le 8(1 + \mu(r + r'))^3$. Also
  $$\int_{I_2} |K_\nu(r, r'; \tau)|\,d\tau \le \frac{r}{\pi} \int_1^2 \left(\frac{1}{2}\log\frac{81}{z - 1} + 1\right) dz = \frac{\log 9 + 3/2}{\pi}\, r.$$
- On $I_3 := \{\tau > r + r' : z > 2\}$, we have $d\tau = \frac{r r'}{\tau}\,dz \le r\,dz$ and, since $2 r r' \le (r + r')^2$ and $1 < \sqrt{z}$,
  $$\tau = \sqrt{r^2 + r'^2 + 2 r r' z} \le (r + r')(1 + \sqrt{z}) \le 2\sqrt{z}\,(r + r'),$$
  so $1 + \mu\tau \le 2\sqrt{z}\,(1 + \mu(r + r'))$ and $(1 + \mu\tau)^3 \le 8 z^{3/2}(1 + \mu(r + r'))^3$. Using $|K_\nu| \le \frac{2}{\pi} z^{-3}$ and $\int_2^\infty z^{-3/2}\,dz = \sqrt{2}$, we obtain
  $$\int_{I_3} (1 + \mu\tau)^3 |K_\nu(r, r'; \tau)|\,d\tau \le \frac{16\sqrt{2}}{\pi}\, r\,(1 + \mu(r + r'))^3,$$
  and $\int_{I_3} |K_\nu(r, r'; \tau)|\,d\tau \le \frac{2}{\pi}\, r \int_2^\infty z^{-3}\,dz = \frac{r}{4\pi}$.

Summing over $I_1, I_2, I_3$ gives the first two bounds in (2) with an absolute constant $C_K'$. At $r = r' = 1$, $z = 2$ corresponds to $\tau = \sqrt{6} < 3$. For $\tau \le \sqrt{6}$, $\tau(1 + \tau)^3 \le 3 \cdot 4^3 = 192$, while for $\tau > \sqrt{6}$ ($z > 2$), $\tau^2 = 2 + 2z$ gives $\tau\,d\tau = dz$ and $1 + \tau \le 1 + 2\sqrt{z} \le 3\sqrt{z}$, so
$$\int_0^\infty \tau(1 + \tau)^3 |K_\nu(1, 1; \tau)|\,d\tau \le 192 C_K' + \int_2^\infty 27 z^{3/2} \cdot \frac{2}{\pi} z^{-3}\,dz = 192 C_K' + \frac{54\sqrt{2}}{\pi}.$$
Taking $C_K := 192 C_K' + \frac{54\sqrt{2}}{\pi}$ proves (2).

For (3), substituting $t = \mu\tau$ gives $\|K_\nu^{(\mu)}(r_n, r_n') - K_\nu^{(\mu)}(r, r')\|_3 = \int_0^\infty (1 + \mu\tau)^3 |K_\nu(r_n, r_n'; \tau) - K_\nu(r, r'; \tau)|\,d\tau$. Let $(r_n, r_n') \to (r, r')$ in $(0, \infty)^2$, and choose a compact set $E \subset (0, \infty)^2$ containing $(r, r')$ and all $(r_n, r_n')$. Put $s_n := r_n + r_n'$, $s := r + r'$, and $T := 2 \max_{(a, b) \in E}(a + b)$. For any $(a, b) \in E$:
- if $|a - b| < \tau < a + b$, then $1 + x = \frac{(a + b)^2 - \tau^2}{2 a b} \ge \frac{a + b}{2 a b}|a + b - \tau|$;
- if $\tau > a + b$ and $1 < z \le 2$, then $z - 1 = \frac{\tau^2 - (a + b)^2}{2 a b} \ge \frac{a + b}{2 a b}|\tau - (a + b)|$;
- if $\tau \ge T \ge 2(a + b)$, then $\tau^2 - a^2 - b^2 \ge \frac{3}{4}\tau^2$ and $2 a b \le \frac{1}{2}(a + b)^2 \le \frac{1}{8}\tau^2$, so $z \ge 6 > 2$ and $z \ge \frac{3\tau^2}{8 a b}$.

Hence by (1) there exists $C_E < \infty$ such that for all $(a, b) \in E$, $|K_\nu(a, b; \tau)| \le C_E(1 + |\log|\tau - (a + b)||)$ for $\tau \in [0, T] \setminus \{a + b\}$, and $|K_\nu(a, b; \tau)| \le C_E \tau^{-6}$ for $\tau \ge T$. Given $\delta \in (0, T/4)$, note that $s + 2\delta \le T/2 + 2\delta < T$; once $|s_n - s| \le \delta$ we have
$$\int_{\{\tau \ge 0 : |\tau - s| \le 2\delta\}} (1 + \tau)^3 \bigl(|K_\nu(r_n, r_n'; \tau)| + |K_\nu(r, r'; \tau)|\bigr)\,d\tau \le 2 C_E (1 + T)^3 \int_{-3\delta}^{3\delta} (1 + |\log|y||)\,dy,$$
which vanishes as $\delta \to 0^+$. On $\{\tau \ge 0 : |\tau - s| > 2\delta\}$, we have $|\tau - s_n| > \delta$, so $(1 + \tau)^3 |K_\nu(r_n, r_n'; \tau)|$ is uniformly dominated by $C_{E, \delta}(1 + \tau)^{-3} \in L^1([0, \infty))$, and by (1), $K_\nu(r_n, r_n'; \tau) \to K_\nu(r, r'; \tau)$ for every $\tau \notin \{|r - r'|, s\}$. Dominated convergence followed by $\delta \to 0^+$ yields (3). $\square$

**Lemma 3.2.** *For every $\nu \ge 5/2$, all $r, r' > 0$, and all $\kappa > 0$,*
$$G_\nu^{\mathrm{free}}(r, r'; i\kappa) = \int_0^\infty e^{-\kappa \tau} K_\nu(r, r'; \tau)\,d\tau, \qquad |G_\nu^{\mathrm{free}}(r, r'; i\kappa)| \le C_K \min(r, r')\, e^{-\kappa |r - r'|},$$
*and $\int_0^\infty K_\nu(1, 1; \tau)\,d\tau = \frac{1}{2\nu}$.*

*Proof.* For $x > 0$, define $K_0(x) := \int_0^\infty e^{-x \cosh v}\,dv$. Substituting $\tau = R \cosh v$ gives $K_0(\kappa R) = \int_R^\infty \frac{e^{-\kappa \tau}}{\sqrt{\tau^2 - R^2}}\,d\tau$ for all $\kappa, R > 0$. Differentiating under the integral sign and integrating by parts yields
$$K_0''(x) - K_0(x) = \int_0^\infty \sinh^2 v\, e^{-x \cosh v}\,dv = -\frac{1}{x}\int_0^\infty \sinh v\,\frac{d}{dv}\bigl(e^{-x \cosh v}\bigr)\,dv = \frac{1}{x}\int_0^\infty \cosh v\, e^{-x \cosh v}\,dv = -\frac{1}{x} K_0'(x),$$
so $K_0''(x) + \frac{1}{x} K_0'(x) = K_0(x)$, i.e. $(x K_0'(x))' = x K_0(x)$. Substituting $t = x \sinh v$ gives
$$K_0(x) = \int_0^\infty \frac{e^{-\sqrt{t^2 + x^2}}}{\sqrt{t^2 + x^2}}\,dt, \qquad -x K_0'(x) = \int_0^\infty e^{-\sqrt{t^2 + x^2}}\,dt.$$
For $0 < x \le 1$, $K_0(x) \le \int_0^1 (t^2 + x^2)^{-1/2}\,dt + \int_1^\infty e^{-t}\,dt = \operatorname{arsinh}(1/x) + e^{-1} \le \log(3/x) + 1$. For $x \ge 1$, $\cosh v \ge 1 + v^2/2$ gives $K_0(x) \le \sqrt{\pi/2}\, e^{-x}$; and for $x \ge 2$ and $m \in \{0, 1, 2\}$, since for all $s \ge 1$ we have $s^m e^{-s/2} \le s^2 e^{-s/2} \le 16 e^{-2} < 3$ (so $(\cosh v)^m \le 3 e^{(\cosh v)/2}$), $|K_0^{(m)}(x)| \le 3 K_0(x - 1/2) \le 3\sqrt{\pi/2}\, e^{-(x - 1/2)}$. Also, by dominated convergence, $\lim_{x \to 0^+} (-x K_0'(x)) = \int_0^\infty e^{-t}\,dt = 1$, so for all $x > 0$,
$$0 \le K_0'(x) + \frac{1}{x} = \frac{1}{x}\int_0^x y K_0(y)\,dy,$$
which is bounded on $(0, X]$ for every $X > 0$ (since $y K_0(y)$ is bounded on $(0, X]$).

Fix $\nu \ge 5/2$ and $\kappa > 0$. For $r, r' > 0$, $\alpha \in [0, \pi]$, and $u \ge 0$, set
$$R_1(\alpha) := \sqrt{r^2 + r'^2 - 2 r r' \cos\alpha}, \qquad R_2(u) := \sqrt{r^2 + r'^2 + 2 r r' \cosh u},$$
and define $g(r, r') := \sqrt{r r'}\, h(r, r')$, where
$$h(r, r') := \frac{1}{\pi}\int_0^\pi \cos(\nu\alpha)\, K_0(\kappa R_1(\alpha))\,d\alpha - \frac{\sin(\nu\pi)}{\pi}\int_0^\infty e^{-\nu u}\, K_0(\kappa R_2(u))\,du.$$
For $r \in [r'/2, 2r']$ and $\alpha \in (0, \pi]$, $R_1(\alpha) = \sqrt{(r - r')^2 + 4 r r' \sin^2(\alpha/2)} \ge \sqrt{2}\, r' \sin(\alpha/2) \ge \frac{\sqrt{2}\, r'}{\pi}\alpha$, so $K_0(\kappa R_1(\alpha))$ is bounded by a constant times $1 + |\log\alpha| \in L^1(0, \pi)$; and $R_2(u) \ge r + r' \ge \frac{3}{2} r'$, so $e^{-\nu u} K_0(\kappa R_2(u)) \le K_0(\frac{3}{2}\kappa r') e^{-\nu u} \in L^1(0, \infty)$. For $r \notin [r'/2, 2r']$, $R_1(\alpha) \ge |r - r'| > 0$ and $R_2(u) \ge r + r' > 0$, so $K_0(\kappa R_1(\alpha)) \le K_0(\kappa |r - r'|)$ and $K_0(\kappa R_2(u)) \le K_0(\kappa(r + r'))$. Thus $h(r, r')$ is well-defined for all $r, r' > 0$ and continuous in $r$ at $r = r'$ by dominated convergence.

*Step 1: $g(r, r') = G_\nu^{\mathrm{free}}(r, r'; i\kappa)$.* Fix $r' > 0$ and let $r \in (0, \infty) \setminus \{r'\}$. Set $L_1 := \partial_r^2 + \frac{1}{r}\partial_r + \frac{1}{r^2}\partial_\alpha^2$ and $L_2 := \partial_r^2 + \frac{1}{r}\partial_r - \frac{1}{r^2}\partial_u^2$. Direct differentiation gives
$$(\partial_r R_1)^2 + \frac{1}{r^2}(\partial_\alpha R_1)^2 = \frac{(r - r'\cos\alpha)^2 + r'^2\sin^2\alpha}{R_1^2} = 1, \qquad L_1(R_1^2) = 4,$$
$$(\partial_r R_2)^2 - \frac{1}{r^2}(\partial_u R_2)^2 = \frac{(r + r'\cosh u)^2 - r'^2\sinh^2 u}{R_2^2} = 1, \qquad L_2(R_2^2) = 4.$$
Since $L_1(R_1^2) = 2 R_1 L_1(R_1) + 2$ and $L_2(R_2^2) = 2 R_2 L_2(R_2) + 2$, we get $L_1(R_1) = R_1^{-1}$ and $L_2(R_2) = R_2^{-1}$. By the chain rule and $K_0''(x) + x^{-1} K_0'(x) = K_0(x)$, setting $F(\alpha) := K_0(\kappa R_1(\alpha))$ and $H(u) := K_0(\kappa R_2(u))$, we have $L_1 F = \kappa^2 F$ and $L_2 H = \kappa^2 H$. Because $R_1(\alpha) \ge |r - r'| > 0$ and $R_2(u) \ge \sqrt{r r'}\, e^{u/2}$ (so $K_0^{(m)}(\kappa R_2(u))$ decays like $\exp(-c e^{u/2})$ as $u \to \infty$, absorbing all polynomial factors in $e^u$ from derivatives of $R_2$), we may differentiate $h(\cdot, r')$ twice under the integral sign on $(0, \infty) \setminus \{r'\}$. Since $F'(0) = F'(\pi) = 0$, $H'(0) = 0$, and $F(\pi) = H(0) = K_0(\kappa(r + r'))$, integrating by parts twice gives
$$\int_0^\pi \cos(\nu\alpha)\,(-F''(\alpha))\,d\alpha = \bigl[-\cos(\nu\alpha) F'(\alpha) - \nu\sin(\nu\alpha) F(\alpha)\bigr]_0^\pi + \nu^2 \int_0^\pi \cos(\nu\alpha) F(\alpha)\,d\alpha = -\nu\sin(\nu\pi) K_0(\kappa(r + r')) + \nu^2 \int_0^\pi \cos(\nu\alpha) F(\alpha)\,d\alpha,$$
$$-\sin(\nu\pi)\int_0^\infty e^{-\nu u} H''(u)\,du = -\sin(\nu\pi)\bigl[e^{-\nu u} H'(u) + \nu e^{-\nu u} H(u)\bigr]_0^\infty - \nu^2\sin(\nu\pi)\int_0^\infty e^{-\nu u} H(u)\,du = +\nu\sin(\nu\pi) K_0(\kappa(r + r')) - \nu^2\sin(\nu\pi)\int_0^\infty e^{-\nu u} H(u)\,du.$$
The boundary terms cancel, so $\bigl(-\partial_r^2 - \frac{1}{r}\partial_r + \frac{\nu^2}{r^2} + \kappa^2\bigr) h(r, r') = 0$ for $r \ne r'$. Since $\partial_r^2(r^{1/2} h) = r^{1/2}\bigl(\partial_r^2 h + \frac{1}{r}\partial_r h - \frac{1}{4 r^2} h\bigr)$, $g(\cdot, r')$ solves $-u'' + \bigl(\frac{\nu^2 - 1/4}{r^2} + \kappa^2\bigr) u = 0$ on $(0, r')$ and on $(r', \infty)$.

Next compute the jump of $\partial_r g(\cdot, r')$ at $r = r'$. The $u$-integral in $h$ is $C^1$ across $r = r'$ because $R_2(u) \ge r + r'$. For the $\alpha$-integral, write
$$\partial_r K_0(\kappa R_1(\alpha)) = -\frac{r - r'\cos\alpha}{R_1(\alpha)^2} + \kappa\left(K_0'(\kappa R_1(\alpha)) + \frac{1}{\kappa R_1(\alpha)}\right)\frac{r - r'\cos\alpha}{R_1(\alpha)}.$$
Since $|r - r'\cos\alpha| \le R_1(\alpha)$ and $K_0'(x) + x^{-1}$ is bounded on $(0, 3\kappa r']$, the integral of the second term times $\cos(\nu\alpha)$ is continuous at $r = r'$ by dominated convergence. For the first term,
$$\frac{r - r'\cos\alpha}{R_1(\alpha)^2} = \frac{1}{2r} + \frac{1}{2r}\,\frac{r^2 - r'^2}{r^2 + r'^2 - 2 r r'\cos\alpha}.$$
Setting $\varrho := \min(r/r', r'/r) \in (0, 1)$, the Poisson kernel $P_\varrho(\alpha) := \frac{1 - \varrho^2}{1 - 2\varrho\cos\alpha + \varrho^2} = 1 + 2\sum_{n=1}^\infty \varrho^n \cos(n\alpha)$ is positive, satisfies $\frac{1}{\pi}\int_0^\pi P_\varrho(\alpha)\,d\alpha = 1$, and tends to $0$ uniformly on $[\delta, \pi]$ for every $\delta \in (0, \pi)$ as $\varrho \to 1^-$. Hence $\frac{1}{\pi}\int_0^\pi \frac{r^2 - r'^2}{R_1(\alpha)^2}\cos(\nu\alpha)\,d\alpha \to \pm \cos 0 = \pm 1$ as $r \to (r')^\pm$. Therefore $\partial_r h((r')^+, r') - \partial_r h((r')^-, r') = -\frac{1}{r'}$, and since $h(\cdot, r')$ is continuous at $r'$,
$$\partial_r g((r')^+, r') - \partial_r g((r')^-, r') = r'\bigl(\partial_r h((r')^+, r') - \partial_r h((r')^-, r')\bigr) = -1.$$

For $0 < r \le r'/2$, $R_1(\alpha) \ge r'/2$ and $R_2(u) \ge r'$, so $|h(r, r')| \le (1 + (\pi\nu)^{-1}) K_0(\kappa r'/2)$ and hence $g(r, r') \to 0$ as $r \to 0^+$. For $r \ge r' + \kappa^{-1}$, $R_1(\alpha) \ge r - r'$ and $R_2(u) \ge r + r'$, so $|g(r, r')| \le C \sqrt{r r'}\, e^{-\kappa(r - r')} \to 0$ as $r \to \infty$. On the other hand, writing $u_1 := u_{1,\nu}(\cdot; \kappa)$ and $v_1 := v_{1,\nu}(\cdot; \kappa)$, we have $u_1(r) \to 0$ as $r \to 0^+$ and $u_1(r) \ge r^{\nu + 1/2} \to \infty$ as $r \to \infty$; since $u_1(s) \le \mathcal{J}_\nu(-\kappa^2) s^{\nu + 1/2}$ on $(0, 1]$, $v_1(r) \ge \mathcal{J}_\nu(-\kappa^2)^{-2} r^{\nu + 1/2} \int_r^1 s^{-2\nu - 1}\,ds \to \infty$ as $r \to 0^+$; and since $u_1$ is increasing, $v_1(r) \le \int_r^\infty u_1(s)^{-1}\,ds \le \int_r^\infty s^{-\nu - 1/2}\,ds = \frac{r^{-\nu + 1/2}}{\nu - 1/2} \to 0$ as $r \to \infty$. By (3.2), $\{u_1, v_1\}$ is a fundamental system, so $g(r, r') = a u_1(r)$ for $r < r'$ and $g(r, r') = b v_1(r)$ for $r > r'$. Continuity and the derivative jump at $r'$ read $a u_1(r') = b v_1(r')$ and $b v_1'(r') - a u_1'(r') = -1$; by (3.2), $a = v_1(r')$ and $b = u_1(r')$. Thus $g(r, r') = G_\nu^{\mathrm{free}}(r, r'; i\kappa)$.

*Step 2: Laplace representation.* Insert $K_0(\kappa R) = \int_R^\infty \frac{e^{-\kappa\tau}}{\sqrt{\tau^2 - R^2}}\,d\tau$ into $g(r, r')$. Since $\int_0^\pi K_0(\kappa R_1(\alpha))\,d\alpha < \infty$ and $\int_0^\infty e^{-\nu u} K_0(\kappa R_2(u))\,du < \infty$, Fubini's theorem yields $g(r, r') = \int_0^\infty e^{-\kappa\tau} \widetilde{K}(\tau)\,d\tau$, where:
- for $0 \le \tau < r_> - r_<$, both $R_1(\alpha) \ge r_> - r_<$ and $R_2(u) \ge r_> + r_<$ exceed $\tau$, so $\widetilde{K}(\tau) = 0$;
- for $r_> - r_< < \tau < r_> + r_<$, $R_2(u) > \tau$, while $R_1(\alpha) < \tau \iff \cos\alpha > \cos\theta := \frac{r^2 + r'^2 - \tau^2}{2 r r'} \iff \alpha \in [0, \theta)$, and $\tau^2 - R_1(\alpha)^2 = 2 r r'(\cos\alpha - \cos\theta)$, so $\widetilde{K}(\tau) = \frac{1}{\pi}\int_0^\theta \frac{\cos(\nu\alpha)}{\sqrt{2(\cos\alpha - \cos\theta)}}\,d\alpha = \frac{1}{2} p_\nu(\cos\theta) = K_\nu(r, r'; \tau)$;
- for $\tau > r_> + r_<$, setting $\cosh u_0 := \frac{\tau^2 - r^2 - r'^2}{2 r r'} > 1$ ($u_0 > 0$), we have $R_1(\alpha) < \tau$ for all $\alpha \in [0, \pi]$ and $R_2(u) < \tau \iff u \in [0, u_0)$, so
  $$\widetilde{K}(\tau) = \frac{1}{\pi}\int_0^\pi \frac{\cos(\nu\alpha)}{\sqrt{2(\cosh u_0 + \cos\alpha)}}\,d\alpha - \frac{\sin(\nu\pi)}{\pi}\int_0^{u_0} \frac{e^{-\nu u}}{\sqrt{2(\cosh u_0 - \cosh u)}}\,du.$$

To identify $\widetilde{K}(\tau)$ for $\tau > r_> + r_<$, consider the open half-strip $S := \{\zeta = \alpha + i u : 0 < \alpha < \pi,\, u > 0\}$. On $S$, $\cos\zeta = \cos\alpha\cosh u - i\sin\alpha\sinh u$ has strictly negative imaginary part, so $w(\zeta) := 2(\cosh u_0 + \cos\zeta) \in \{z : \operatorname{Im} z < 0\}$. Let $\sqrt{w(\zeta)}$ be the holomorphic branch on $S$ with argument in $(-\pi/2, 0)$; it extends continuously to $\overline{S}$ and vanishes only at $\zeta_0 := \pi + i u_0$. Its boundary values are $+\sqrt{2(\cosh u_0 + \cos\alpha)}$ on $[0, \pi]$, $+\sqrt{2(\cosh u_0 - \cosh u)}$ on $\{\pi + i u : 0 \le u < u_0\}$, $-i\sqrt{2(\cosh u - \cosh u_0)}$ on $\{\pi + i u : u > u_0\}$ (since $\arg w(\zeta) \to -\pi$ from inside $S$), and $+\sqrt{2(\cosh u_0 + \cosh u)}$ on $\{i u : u \ge 0\}$. Apply Cauchy's theorem to $\Phi(\zeta) := e^{i\nu\zeta}/\sqrt{w(\zeta)}$ on the rectangle $[0, \pi] \times [0, Y]$ ($Y > u_0 + 1$) indented around $\zeta_0$ by the semicircle $C_\delta := \{\zeta_0 + \delta e^{i\varphi} : \varphi \in [\pi/2, 3\pi/2]\}$ ($0 < \delta < \min(u_0/2, 1)$); this is valid since $\Phi$ is holomorphic on the interior and continuous on the closure (passing to the limit from the shrunken domain $([\eta, \pi - \eta] \times [\eta, Y]) \setminus D(\zeta_0, \delta)$ as $\eta \to 0^+$). Since $w'(\zeta_0) = -2\sin(\pi + i u_0) = 2 i \sinh u_0 \ne 0$, $|w(\zeta)| \ge (\sinh u_0)\delta$ on $C_\delta$ for small $\delta$, so $\int_{C_\delta} \Phi\,d\zeta = O(\delta^{1/2}) \to 0$. On the top segment $\zeta = \alpha + i Y$, $|\cos\zeta| \ge \sinh Y$ and $|e^{i\nu\zeta}| = e^{-\nu Y}$, so the integral is $O(e^{-(\nu + 1/2)Y}) \to 0$ as $Y \to \infty$. Letting $\delta \to 0^+$ and $Y \to \infty$ (each boundary integral converges absolutely) and taking the real part:
- on $[0, \pi]$ ($d\zeta = d\alpha$): $\int_0^\pi \frac{\cos(\nu\alpha)}{\sqrt{2(\cosh u_0 + \cos\alpha)}}\,d\alpha$;
- on $\pi + i(0, u_0)$ ($d\zeta = i\,du$, $\operatorname{Re}(i e^{i\nu\pi}) = -\sin(\nu\pi)$): $-\sin(\nu\pi)\int_0^{u_0} \frac{e^{-\nu u}}{\sqrt{2(\cosh u_0 - \cosh u)}}\,du$;
- on $\pi + i(u_0, \infty)$ ($d\zeta = i\,du$, $i/(-i) = -1$, $\operatorname{Re}(-e^{i\nu\pi}) = -\cos(\nu\pi)$): $-\cos(\nu\pi)\, q_\nu(\cosh u_0)$;
- on $i(0, \infty)$ traversed downward ($d\zeta = -i\,du$, $e^{i\nu(iu)} = e^{-\nu u} \in \mathbb{R}$): real part $0$.

Since the sum is $0$, dividing by $\pi$ yields $\widetilde{K}(\tau) = \frac{\cos(\nu\pi)}{\pi}\, q_\nu(\cosh u_0) = K_\nu(r, r'; \tau)$. This gives the Laplace representation.

Since $K_\nu(r, r'; \tau) = 0$ for $\tau \le |r - r'|$, Lemma 3.1(2) immediately gives
$$|G_\nu^{\mathrm{free}}(r, r'; i\kappa)| \le e^{-\kappa |r - r'|} \int_{|r - r'|}^\infty |K_\nu(r, r'; \tau)|\,d\tau \le C_K \min(r, r')\, e^{-\kappa |r - r'|}.$$
Finally, at $r = r' = 1$, $G_\nu^{\mathrm{free}}(1, 1; i\kappa) = u_{1,\nu}(1; \kappa)^2 \int_1^\infty u_{1,\nu}(s; \kappa)^{-2}\,ds$. As $\kappa \to 0^+$, $u_{1,\nu}(s; \kappa) \downarrow s^{\nu + 1/2}$ monotonically, so $u_{1,\nu}(s; \kappa)^{-2} \uparrow s^{-2\nu - 1}$; monotone convergence gives $\lim_{\kappa \to 0^+} G_\nu^{\mathrm{free}}(1, 1; i\kappa) = \int_1^\infty s^{-2\nu - 1}\,ds = \frac{1}{2\nu}$, while dominated convergence (using Lemma 3.1(2)) gives $\lim_{\kappa \to 0^+} \int_0^\infty e^{-\kappa\tau} K_\nu(1, 1; \tau)\,d\tau = \int_0^\infty K_\nu(1, 1; \tau)\,d\tau$. $\square$

---

## 4. Radial background potential and lifted Green's functions

Fix an integer $d \ge 2$ and set $c_d := \frac{d^2 - 1}{4}$. For every odd integer $\ell \ge 1$, define
$$\mu_\ell := \ell + \frac{d - 2}{2}, \qquad \nu_\ell := \sqrt{\mu_\ell^2 - c_d}.$$
Note that $\mu_\ell^2 - \frac{1}{4} = \ell(\ell + d - 2) + \frac{(d - 1)(d - 3)}{4}$. For $\ell = 1$, $\mu_1 = d/2 \ge 1$, $\mu_1^2 - \frac{1}{4} = c_d$, and $\nu_1 = 1/2$ (so $\nu_1^2 - \frac{1}{4} = 0$). For every odd $\ell \ge 3$, $\mu_\ell \ge \frac{d}{2} + 2 \ge 3$ and
$$\nu_\ell^2 = \ell(\ell + d - 2) - (d - 1) + \frac{1}{4} \ge 3(d + 1) - d + 1 + \frac{1}{4} = 2d + \frac{17}{4} \ge \frac{33}{4} > \frac{25}{4},$$
so $\nu_\ell > 5/2$.

**Lemma 4.1.** *There exist constants $V_* \in (0, 4\mu_1^2 + 4\pi^2 + 1)$, $k_0 \in (0, 1]$, and $C_{\mathrm{rad}} \in (0, \infty)$ (depending only on $d$) such that the following hold.*

1. *For every odd $\ell \ge 1$, every $r \in [0, 1]$, and every $k \in \overline{D(0, k_0)}$, $\mathcal{J}_{\mu_\ell}((V_* + k^2) r^2) \ne 0$. Hence*
   $$\phi_\ell(r, k) := r^{\mu_\ell + 1/2}\,\frac{\mathcal{J}_{\mu_\ell}((V_* + k^2) r^2)}{\mathcal{J}_{\mu_\ell}(V_* + k^2)}, \qquad m_\ell^{\mathrm{in}}(k) := \partial_r \phi_\ell(1, k) = \mu_\ell + \frac{1}{2} + \frac{2(V_* + k^2)\mathcal{J}_{\mu_\ell}'(V_* + k^2)}{\mathcal{J}_{\mu_\ell}(V_* + k^2)}$$
   *are holomorphic in $k$ on an open neighborhood of $\overline{D(0, k_0)}$, and $\phi_\ell(\cdot, k)$ solves $-u'' + \bigl(\frac{\mu_\ell^2 - 1/4}{r^2} - V_* - k^2\bigr) u = 0$ on $(0, 1]$ with $\phi_\ell(1, k) = 1$.*
2. *For $\ell = 1$, $\phi_1(r, 0) > 0$ on $(0, 1]$ and $m_1^{\mathrm{in}}(0) = 0$. Setting $\mathcal{W}(k) := i k - m_1^{\mathrm{in}}(k)$ and $I_-(k) := \int_{1/2}^{3/4} \phi_1(r, k)^2\,dr$, we have $\mathcal{W}(0) = 0$, $I_-(0) > 0$, $|\mathcal{W}(k)| \le C_{\mathrm{rad}} |k|$, and $\frac{1}{2} I_-(0) \le |I_-(k)| \le C_{\mathrm{rad}}$ for all $k \in \overline{D(0, k_0)}$.*
3. *For every odd $\ell \ge 1$, $r, r' \in (0, 1]$, and $k \in \overline{D(0, k_0)}$, setting $\psi_\ell(r, k) := \phi_\ell(r, k)\int_r^1 \phi_\ell(s, k)^{-2}\,ds$ and $G_\ell^D(r, r'; k) := \phi_\ell(r_<, k)\,\psi_\ell(r_>, k)$, we have*
   $$|\phi_\ell(r, k)| \le C_{\mathrm{rad}}\, r^{\mu_\ell + 1/2}, \qquad |G_\ell^D(r, r'; k)| \le C_{\mathrm{rad}} \min(r, r'),$$
   *and for $0 < r \le 1/2 \le r' \le 3/4$, $|G_\ell^D(r, r'; k)| \le C_{\mathrm{rad}} (2 r)^{d/2 + 1/2}$.*
4. *For every odd $\ell \ge 3$ and $k \in \overline{D(0, k_0)}$, $\mathcal{J}_{\nu_\ell}(k^2) \ne 0$; setting*
   $$m_\ell^0(k) := \nu_\ell + \frac{1}{2} + \frac{2 k^2 \mathcal{J}_{\nu_\ell}'(k^2)}{\mathcal{J}_{\nu_\ell}(k^2)}, \qquad \Delta_\ell(k) := m_\ell^{\mathrm{in}}(k) - m_\ell^0(k),$$
   *we have $m_\ell^{\mathrm{in}}(0) > 0$, $\gamma_\ell := 1 + \frac{\Delta_\ell(0)}{2\nu_\ell} > \frac{2}{5}$, $|\Delta_\ell(k)| \le C_{\mathrm{rad}}$, and $|\Delta_\ell(k) - \Delta_\ell(0)| \le C_{\mathrm{rad}} |k|$.*

*Proof.* First observe a general power-series bound: whenever $\lambda > 0$ and $|z| \le \lambda + 1$, using $(4/3)^4 = 256/81 > 3 > e$ (so $e^{1/4} < 4/3$),
$$|\mathcal{J}_\lambda(z) - 1| \le \sum_{n=1}^\infty \frac{1}{n!}\left(\frac{|z|}{4(\lambda + 1)}\right)^n \le e^{1/4} - 1 < \frac{1}{3},$$
hence $\frac{2}{3} \le |\mathcal{J}_\lambda(z)| \le \frac{4}{3}$, and
$$|2 z \mathcal{J}_\lambda'(z)| \le \sum_{n=1}^\infty \frac{2 n}{n!}\left(\frac{|z|}{4(\lambda + 1)}\right)^n = \frac{|z|}{2(\lambda + 1)}\sum_{m=0}^\infty \frac{1}{m!}\left(\frac{|z|}{4(\lambda + 1)}\right)^m \le \frac{1}{2} e^{1/4} < \frac{2}{3},$$
so $|2 z \mathcal{J}_\lambda'(z) / \mathcal{J}_\lambda(z)| \le 1$.

Next we show that $\mathcal{J}_{\mu_1}$ has a positive zero. Set $z_0 := 4\mu_1^2 + 4\pi^2 + 1$, $u(r) := r^{\mu_1 + 1/2} \mathcal{J}_{\mu_1}(z_0 r^2)$, and $s(r) := \sin(2\pi(r - 1/2))$. If $u > 0$ on $[1/2, 1]$, then using (3.1), $-s'' = 4\pi^2 s$, and $\frac{\mu_1^2 - 1/4}{r^2} \le 4\mu_1^2$ on $[1/2, 1]$, integration by parts gives
$$2\pi\bigl(u(1) + u(1/2)\bigr) = \bigl[u' s - u s'\bigr]_{1/2}^1 = \int_{1/2}^1 \left(4\pi^2 - z_0 + \frac{\mu_1^2 - 1/4}{r^2}\right) u(r) s(r)\,dr \le -\int_{1/2}^1 u(r) s(r)\,dr < 0,$$
a contradiction. Since $\mathcal{J}_{\mu_1}(0) = 1$ and $\mathcal{J}_{\mu_1}$ is continuous, it has a smallest positive zero $z_D \in (0, z_0]$. Define $F(\alpha) := \alpha^{\mu_1 + 1/2} \mathcal{J}_{\mu_1}(\alpha^2)$ on $[0, \sqrt{z_D}]$. Then $F$ is continuous on $[0, \sqrt{z_D}]$, differentiable and strictly positive on $(0, \sqrt{z_D})$, and $F(0) = F(\sqrt{z_D}) = 0$. By Rolle's theorem there exists $\alpha_* \in (0, \sqrt{z_D})$ with $F'(\alpha_*) = 0$. Set $V_* := \alpha_*^2 \in (0, z_D) \subset (0, z_0)$. Then $u_0(r) := r^{\mu_1 + 1/2}\mathcal{J}_{\mu_1}(V_* r^2) = \alpha_*^{-(\mu_1 + 1/2)} F(\alpha_* r)$ is strictly positive on $(0, 1]$ and satisfies $u_0'(1) = 0$.

For every odd $\ell \ge 3$, set $u_\ell(r) := r^{\mu_\ell + 1/2}\mathcal{J}_{\mu_\ell}(V_* r^2)$ and $W_\ell(r) := u_0(r) u_\ell'(r) - u_0'(r) u_\ell(r)$. By (3.1),
$$W_\ell'(r) = u_0(r) u_\ell''(r) - u_0''(r) u_\ell(r) = \frac{\mu_\ell^2 - \mu_1^2}{r^2}\, u_0(r) u_\ell(r),$$
and $W_\ell(r) = O(r^{\mu_1 + \mu_\ell}) \to 0$ as $r \to 0^+$. Since $u_\ell(r) > 0$ for sufficiently small $r > 0$ and $\mu_\ell > \mu_1$, if $u_\ell$ had a smallest zero $r_0 \in (0, 1]$, then $u_\ell'(r_0) \le 0$ and $0 \ge u_0(r_0) u_\ell'(r_0) = W_\ell(r_0) = \int_0^{r_0} W_\ell'(r)\,dr > 0$, impossible. Hence $\mathcal{J}_{\mu_\ell}(V_* r^2) > 0$ for all $r \in [0, 1]$, and since $u_0'(1) = 0$, $u_0(1) u_\ell'(1) = W_\ell(1) = \int_0^1 W_\ell'(r)\,dr > 0$, so $m_\ell^{\mathrm{in}}(0) = u_\ell'(1)/u_\ell(1) > 0$.

For all odd $\ell \ge 3$ with $\mu_\ell \ge V_*$, all $r \in [0, 1]$, and all $|k| \le 1$, we have $|(V_* + k^2) r^2| \le V_* + 1 \le \mu_\ell + 1$, so the power-series bound gives $\frac{2}{3} \le |\mathcal{J}_{\mu_\ell}((V_* + k^2) r^2)| \le \frac{4}{3}$ and $|m_\ell^{\mathrm{in}}(k) - (\mu_\ell + \frac{1}{2})| \le 1$. There are only finitely many odd $\ell \ge 1$ with $\ell = 1$ or $\mu_\ell < V_*$; for each of them, $\mathcal{J}_{\mu_\ell}(V_* r^2)$ is strictly positive on $[0, 1]$. Also $I_-(0) = \int_{1/2}^{3/4} \phi_1(r, 0)^2\,dr > 0$. By continuity and compactness, we can pick $k_0 \in (0, 1/2]$, $\delta_0 \in (0, 1/2]$, and $0 < a_d \le 2/3 < 4/3 \le b_d < \infty$ such that for all odd $\ell \ge 1$, all $r \in [0, 1]$, and all $k \in D(0, k_0 + \delta_0)$ (in particular all $k \in \overline{D(0, k_0)}$),
$$a_d \le |\mathcal{J}_{\mu_\ell}((V_* + k^2) r^2)| \le b_d,$$
and $\frac{1}{2} I_-(0) \le |I_-(k)| \le 2 I_-(0)$. This gives (1), and since $\mathcal{W}$ is holomorphic on a neighborhood of $\overline{D(0, k_0)}$ with $\mathcal{W}(0) = 0$, Schwarz's lemma gives $|\mathcal{W}(k)| \le \bigl(k_0^{-1} \sup_{|z| = k_0} |\mathcal{W}(z)|\bigr) |k|$, proving (2).

Setting $Q_d := b_d / a_d$, we have $Q_d^{-1} r^{\mu_\ell + 1/2} \le |\phi_\ell(r, k)| \le Q_d r^{\mu_\ell + 1/2}$ on $(0, 1] \times \overline{D(0, k_0)}$. Thus for $0 < r \le r' \le 1$,
$$|G_\ell^D(r, r'; k)| \le Q_d^4\, r^{\mu_\ell + 1/2} (r')^{\mu_\ell + 1/2} \int_{r'}^1 s^{-2\mu_\ell - 1}\,ds \le \frac{Q_d^4}{2\mu_\ell}\, r^{\mu_\ell + 1/2} (r')^{-\mu_\ell + 1/2}.$$
Since $\mu_\ell \ge d/2 \ge 1$, we have $r^{\mu_\ell + 1/2}(r')^{-\mu_\ell + 1/2} = r (r/r')^{\mu_\ell - 1/2} \le r = \min(r, r')$ (and the case $r' < r$ follows by symmetry of $G_\ell^D$); and if $0 < r \le 1/2 \le r' \le 3/4$, then $r^{\mu_\ell + 1/2}(r')^{-\mu_\ell + 1/2} = \frac{1}{2}(2r)^{\mu_\ell + 1/2}(2r')^{-\mu_\ell + 1/2} \le \frac{1}{2}(2r)^{d/2 + 1/2}$. This proves (3).

For (4), let $\ell \ge 3$ be odd and $|k| \le k_0 \le 1$. Since $|k^2| \le 1 < \nu_\ell + 1$, the power-series bound gives $|\mathcal{J}_{\nu_\ell}(k^2)| \ge 2/3$ and $|m_\ell^0(k) - (\nu_\ell + \frac{1}{2})| \le 1$. Also $0 < \mu_\ell - \nu_\ell = \frac{c_d}{\mu_\ell + \nu_\ell} < \frac{c_d}{5}$. Hence for $\mu_\ell \ge V_*$, $|\Delta_\ell(k)| \le 2 + \frac{c_d}{5}$; combining with the finitely many odd $\ell \ge 3$ with $\mu_\ell < V_*$ gives $|\Delta_\ell(k)| \le M_d$ uniformly in odd $\ell \ge 3$ and $k \in \overline{D(0, k_0)}$. By Schwarz's lemma applied to $\Delta_\ell(k) - \Delta_\ell(0)$ on $D(0, k_0)$, $|\Delta_\ell(k) - \Delta_\ell(0)| \le (2 M_d / k_0)|k|$. Finally, since $m_\ell^0(0) = \nu_\ell + \frac{1}{2}$, $m_\ell^{\mathrm{in}}(0) > 0$, and $\nu_\ell > 5/2$,
$$\gamma_\ell = 1 + \frac{m_\ell^{\mathrm{in}}(0) - (\nu_\ell + 1/2)}{2\nu_\ell} = \frac{m_\ell^{\mathrm{in}}(0) + \nu_\ell - 1/2}{2\nu_\ell} > \frac{1}{2} - \frac{1}{4\nu_\ell} > \frac{1}{2} - \frac{1}{10} = \frac{2}{5}.$$
Taking $C_{\mathrm{rad}}$ to be the maximum of the resulting $d$-dependent constants finishes the proof. $\square$

For $\kappa \in (0, k_0]$, define the radial background potential $V_0(r) := -V_*$ for $0 \le r \le 1$ and $V_0(r) := -c_d r^{-2}$ for $r > 1$, the $\ell = 1$ reference function
$$\eta(r, i\kappa) := \begin{cases} \phi_1(r, i\kappa), & 0 < r \le 1, \\ e^{-\kappa(r - 1)}, & r > 1, \end{cases}$$
and the regularized radial Green's functions $G_\ell^{\mathrm{reg}}(r, r'; i\kappa)$ for $r, r' > 0$ as follows. For $\ell = 1$:
$$G_1^{\mathrm{reg}}(r, r'; i\kappa) := \begin{cases} G_1^D(r, r'; i\kappa), & r, r' \in (0, 1], \\ \dfrac{\sinh(\kappa(r_< - 1))}{\kappa}\, e^{-\kappa(r_> - 1)}, & r, r' \in (1, \infty), \\ 0, & \text{otherwise.} \end{cases}$$
For odd $\ell \ge 3$, whenever $1 + \Delta_\ell(i\kappa) G_{\nu_\ell}^{\mathrm{free}}(1, 1; i\kappa) \ne 0$, put $\sigma_\ell(i\kappa) := \bigl(1 + \Delta_\ell(i\kappa) G_{\nu_\ell}^{\mathrm{free}}(1, 1; i\kappa)\bigr)^{-1}$ and define
$$G_\ell^{\mathrm{reg}}(r, r'; i\kappa) := \begin{cases}
G_\ell^D(r, r'; i\kappa) + \sigma_\ell(i\kappa)\, G_{\nu_\ell}^{\mathrm{free}}(1, 1; i\kappa)\, \phi_\ell(r, i\kappa)\,\phi_\ell(r', i\kappa), & r, r' \in (0, 1], \\
\sigma_\ell(i\kappa)\, \phi_\ell(r, i\kappa)\, G_{\nu_\ell}^{\mathrm{free}}(1, r'; i\kappa), & r \in (0, 1],\; r' \in (1, \infty), \\
\sigma_\ell(i\kappa)\, G_{\nu_\ell}^{\mathrm{free}}(r, 1; i\kappa)\, \phi_\ell(r', i\kappa), & r \in (1, \infty),\; r' \in (0, 1], \\
G_{\nu_\ell}^{\mathrm{free}}(r, r'; i\kappa) - \Delta_\ell(i\kappa)\,\sigma_\ell(i\kappa)\, G_{\nu_\ell}^{\mathrm{free}}(r, 1; i\kappa)\, G_{\nu_\ell}^{\mathrm{free}}(1, r'; i\kappa), & r, r' \in (1, \infty).
\end{cases}$$

**Lemma 4.2.** *There exist constants $\mu_0 \in (0, \min(k_0/2, 1/4)]$ and $C_G \in (0, \infty)$ (depending only on $d$ and $\varepsilon$) such that for every $\mu \in (0, \mu_0]$ and every odd $\ell \ge 1$, there is a kernel $\widetilde{G}_\ell : (0, \infty)^2 \to \mathcal{A}_3$ with the following properties:*

1. *$\widetilde{G}_\ell$ is continuous into $\mathcal{A}_3$ on each of the four sets $(0, 1] \times (0, 1]$, $(0, 1] \times (1, \infty)$, $(1, \infty) \times (0, 1]$, and $(1, \infty) \times (1, \infty)$.*
2. *For all $r, r' > 0$,*
   $$\|\widetilde{G}_\ell(r, r')\|_0 \le C_G \min(r, r'), \qquad \|\widetilde{G}_\ell(r, r')\|_3 \le C_G \min(r, r')\bigl((1 + \mu r)^3 + (1 + \mu r')^3\bigr).$$
3. *For every $j \in \mathbb{N}$ (setting $\kappa_j := \mu \tau_j \in (0, k_0/8]$), if $\ell \ge 3$ then $1 + \Delta_\ell(i\kappa_j) G_{\nu_\ell}^{\mathrm{free}}(1, 1; i\kappa_j) \ne 0$ and $|\sigma_\ell(i\kappa_j)| \le 5$; and for all odd $\ell \ge 1$ and all $r, r' > 0$,*
   $$\widehat{\widetilde{G}_\ell(r, r')}(q_j) = G_\ell^{\mathrm{reg}}(r, r'; i\kappa_j).$$

*Proof.* Let $\mu \in (0, \min(k_0/2, 1/4)]$. Then $|\mu q| < k_0$ for all $q \in D(0, 2)$ and $|\mu q| \le \frac{3}{2}\mu$ for $|q| \le 3/2$.

For $\ell = 1$, set $\widetilde{G}_1(r, r') := \mathcal{E}(q \mapsto G_1^D(r, r'; \mu q))$ for $r, r' \in (0, 1]$, set $\widetilde{G}_1(r, r'; t) := \frac{1}{2\mu}\mathbf{1}_{[\mu(r_> - r_<),\, \mu(r_> + r_< - 2)]}(t)$ for $r, r' \in (1, \infty)$, and set $\widetilde{G}_1(r, r') := 0$ otherwise. On $(0, 1]^2$, $(r, r') \mapsto G_1^D(r, r'; \mu \cdot)$ is continuous in $\|\cdot\|_*$ (by compactness of $\overline{D(0, 3/2)}$ and continuity of $\phi_1, \psi_1$), so Lemma 2.3 and Lemma 4.1(3) give continuity in $\mathcal{A}_3$, $\|\widetilde{G}_1(r, r')\|_0 \le \|\widetilde{G}_1(r, r')\|_3 \le C_{\mathcal{E}} C_{\mathrm{rad}} \min(r, r')$, and $\widehat{\widetilde{G}_1(r, r')}(q_j) = G_1^D(r, r'; i\kappa_j)$. On $(1, \infty)^2$, continuity in $\mathcal{A}_3$ holds because the interval endpoints depend continuously on $(r, r')$; moreover, $\|\widetilde{G}_1(r, r')\|_0 = r_< - 1 \le \min(r, r')$, $\|\widetilde{G}_1(r, r')\|_3 \le (r_< - 1)(1 + \mu(r + r'))^3 \le 4\min(r, r')((1 + \mu r)^3 + (1 + \mu r')^3)$, and for $q_j = i\tau_j$ (with $\sigma = t/\mu$),
$$\widehat{\widetilde{G}_1(r, r')}(q_j) = \frac{1}{2}\int_{r_> - r_<}^{r_> + r_< - 2} e^{-\kappa_j \sigma}\,d\sigma = \frac{e^{-\kappa_j(r_> - r_<)} - e^{-\kappa_j(r_> + r_< - 2)}}{2\kappa_j} = \frac{\sinh(\kappa_j(r_< - 1))}{\kappa_j}\,e^{-\kappa_j(r_> - 1)}.$$

Now let $\ell \ge 3$ be odd and write $\nu := \nu_\ell > 5/2$. Set $H_\nu(\sigma) := \int_\sigma^\infty K_\nu(1, 1; \tau)\,d\tau$ for $\sigma \ge 0$ and $H_\nu^{(\mu)}(t) := \mu^{-1} H_\nu(t/\mu)$. By Tonelli's theorem and Lemma 3.1(2),
$$\|H_\nu^{(\mu)}\|_3 = \int_0^\infty (1 + \mu\sigma)^3 |H_\nu(\sigma)|\,d\sigma \le \int_0^\infty |K_\nu(1, 1; \tau)| \left(\int_0^\tau (1 + \tau)^3\,d\sigma\right) d\tau \le C_K.$$
For each $j \in \mathbb{N}$, since $e^{-\kappa_j \tau} - 1 = -\kappa_j \int_0^\tau e^{-\kappa_j \sigma}\,d\sigma$ and $\int_0^\infty \tau |K_\nu(1, 1; \tau)|\,d\tau \le C_K$, Lemma 3.2 and Fubini's theorem give
$$G_\nu^{\mathrm{free}}(1, 1; i\kappa_j) - \frac{1}{2\nu} = \int_0^\infty K_\nu(1, 1; \tau)(e^{-\kappa_j \tau} - 1)\,d\tau = -\kappa_j \int_0^\infty H_\nu(\sigma) e^{-\kappa_j \sigma}\,d\sigma = \mu (i q_j)\, \widehat{H_\nu^{(\mu)}}(q_j).$$
Define in $\mathcal{A}_3^+$:
$$\widetilde{g}_\nu := \left(\frac{1}{2\nu},\; \mu\, \mathcal{E}(q \mapsto i q) * H_\nu^{(\mu)}\right), \qquad \widetilde{\Delta}_\ell := \bigl(\Delta_\ell(0),\; \mathcal{E}(q \mapsto \Delta_\ell(\mu q) - \Delta_\ell(0))\bigr).$$
By Lemmas 2.1, 2.3, and 4.1(4), since $\|q \mapsto i q\|_* = 3/2$ and $\|\Delta_\ell(\mu \cdot) - \Delta_\ell(0)\|_* \le \frac{3}{2} C_{\mathrm{rad}} \mu$,
$$\left\|\widetilde{g}_\nu - \frac{1}{2\nu}\right\|_3 \le \frac{3}{2} C_{\mathcal{E}} C_K \mu, \qquad \|\widetilde{\Delta}_\ell - \Delta_\ell(0)\|_3 \le \frac{3}{2} C_{\mathcal{E}} C_{\mathrm{rad}} \mu, \qquad \|\widetilde{\Delta}_\ell\|_3 \le C_{\mathrm{rad}}\!\left(1 + \frac{3}{8} C_{\mathcal{E}}\right) =: C_\Delta.$$
Write $\mathbf{1} + \widetilde{\Delta}_\ell * \widetilde{g}_\nu = \gamma_\ell \mathbf{1} + \rho_\ell$, where $\gamma_\ell = 1 + \frac{\Delta_\ell(0)}{2\nu} > \frac{2}{5}$ and
$$\rho_\ell := \frac{1}{2\nu}\bigl(\widetilde{\Delta}_\ell - \Delta_\ell(0)\bigr) + \widetilde{\Delta}_\ell * \left(\widetilde{g}_\nu - \frac{1}{2\nu}\right) \in \mathcal{A}_3.$$
Since $2\nu > 5$, $\|\rho_\ell\|_3 \le \bigl(\frac{3}{10} C_{\mathcal{E}} C_{\mathrm{rad}} + \frac{3}{2} C_\Delta C_{\mathcal{E}} C_K\bigr)\mu =: C_\rho \mu$, independent of $\ell$. Choose $\mu_0 := \min\bigl(k_0/2, 1/4, (5 C_\rho)^{-1}\bigr)$. Then for all $\mu \in (0, \mu_0]$, $\|\gamma_\ell^{-1} \rho_\ell\|_3 \le \frac{5}{2} \cdot \frac{1}{5} = \frac{1}{2}$, so the Neumann series $s_\ell := \gamma_\ell^{-1} \sum_{n=0}^\infty (-\gamma_\ell^{-1} \rho_\ell)^{*n}$ converges in $\mathcal{A}_3^+$, satisfies $(\mathbf{1} + \widetilde{\Delta}_\ell * \widetilde{g}_\nu) * s_\ell = \mathbf{1}$, and obeys $\|s_\ell\|_0 \le \|s_\ell\|_3 \le 2 \gamma_\ell^{-1} < 5$. Applying the homomorphism $x \mapsto \widehat{x}(q_j)$ (Lemma 2.1(3)) gives $\bigl(1 + \Delta_\ell(i\kappa_j) G_\nu^{\mathrm{free}}(1, 1; i\kappa_j)\bigr)\widehat{s_\ell}(q_j) = 1$, so $\sigma_\ell(i\kappa_j) = \widehat{s_\ell}(q_j)$ is well-defined and $|\sigma_\ell(i\kappa_j)| \le \|s_\ell\|_0 \le 5$.

Now define $\widetilde{G}_\ell(r, r') \in \mathcal{A}_3$ by
$$\widetilde{G}_\ell(r, r') := \begin{cases}
\mathcal{E}(G_\ell^D(r, r'; \mu \cdot)) + \mathcal{E}(\phi_\ell(r, \mu \cdot)\phi_\ell(r', \mu \cdot)) * s_\ell * K_\nu^{(\mu)}(1, 1), & r, r' \in (0, 1], \\
\mathcal{E}(\phi_\ell(r, \mu \cdot)) * s_\ell * K_\nu^{(\mu)}(1, r'), & r \in (0, 1],\; r' \in (1, \infty), \\
\mathcal{E}(\phi_\ell(r', \mu \cdot)) * s_\ell * K_\nu^{(\mu)}(r, 1), & r \in (1, \infty),\; r' \in (0, 1], \\
K_\nu^{(\mu)}(r, r') - (\widetilde{\Delta}_\ell * s_\ell) * K_\nu^{(\mu)}(r, 1) * K_\nu^{(\mu)}(1, r'), & r, r' \in (1, \infty).
\end{cases}$$
(Here $\mathcal{A}_3$ is an ideal in $\mathcal{A}_3^+$, so every expression lies in $\mathcal{A}_3$.) Property (1) follows from continuity of $\phi_\ell$ and $G_\ell^D$ in $\|\cdot\|_*$, Lemma 2.3, Lemma 3.1(3), and continuity of convolution. Property (3) follows immediately from Lemma 2.1(3), Lemma 2.3, and $\widehat{K_\nu^{(\mu)}(a, b)}(q_j) = G_\nu^{\mathrm{free}}(a, b; i\kappa_j)$ (Lemma 3.2).

For (2), note that by Lemma 3.1(2) and $\mu \le 1/4$, for all $a, b > 0$, $\|K_\nu^{(\mu)}(a, b)\|_0 \le C_K \min(a, b)$ and $\|K_\nu^{(\mu)}(a, b)\|_3 \le C_K \min(a, b)(1 + \mu(a + b))^3 \le 4 C_K \min(a, b)((1 + \mu a)^3 + (1 + \mu b)^3)$. Also, for $a \ge 1$, $\|K_\nu^{(\mu)}(a, 1)\|_0 \le C_K$ and $\|K_\nu^{(\mu)}(a, 1)\|_3 \le C_K (1 + \mu(a + 1))^3 \le 8 C_K (1 + \mu a)^3$ (since $1 + \mu + \mu a \le 2(1 + \mu a)$). For $r \in (0, 1]$, Lemma 4.1(3) gives $|\phi_\ell(r, \mu q)| \le C_{\mathrm{rad}} r^{\mu_\ell + 1/2} \le C_{\mathrm{rad}} r$. Thus:
- on $(0, 1]^2$, using $r r' \le \min(r, r')$ and $\|K_\nu^{(\mu)}(1, 1)\|_3 \le 8 C_K$, we get $\|\widetilde{G}_\ell(r, r')\|_0 \le \|\widetilde{G}_\ell(r, r')\|_3 \le C_{\mathcal{E}} C_{\mathrm{rad}}(1 + 40 C_{\mathrm{rad}} C_K)\min(r, r')$;
- on $(0, 1] \times (1, \infty)$ (and symmetrically on $(1, \infty) \times (0, 1]$), $\min(r, r') = r$, $\|\widetilde{G}_\ell(r, r')\|_0 \le 5 C_{\mathcal{E}} C_{\mathrm{rad}} C_K r$, and $\|\widetilde{G}_\ell(r, r')\|_3 \le 40 C_{\mathcal{E}} C_{\mathrm{rad}} C_K r (1 + \mu r')^3$;
- on $(1, \infty)^2$, $1 \le \min(r, r')$, so $\|\widetilde{G}_\ell(r, r')\|_0 \le (C_K + 5 C_\Delta C_K^2)\min(r, r')$; and applying the tame inequality of Lemma 2.1(1) to $K_\nu^{(\mu)}(r, 1) * K_\nu^{(\mu)}(1, r')$ gives
  $$\|K_\nu^{(\mu)}(r, 1) * K_\nu^{(\mu)}(1, r')\|_3 \le 4 \cdot 8 C_K^2 \bigl((1 + \mu r)^3 + (1 + \mu r')^3\bigr),$$
  whence $\|\widetilde{G}_\ell(r, r')\|_3 \le (4 C_K + 160 C_\Delta C_K^2)\min(r, r')\bigl((1 + \mu r)^3 + (1 + \mu r')^3\bigr)$.

All constants are independent of $\ell$ and $\mu$, establishing (2). $\square$

---

## 5. Angular decomposition

For $d \ge 2$, write $x = (x_1, x_2, x') \in \mathbb{R}^2 \times \mathbb{R}^{d-2}$ (with $x'$ omitted when $d = 2$), $z := x_1 + i x_2$, $\bar z := x_1 - i x_2$, and $\omega = x/|x| \in S^{d-1}$. Let $d\sigma$ be the standard surface measure on $S^{d-1}$, and define
$$P_+(\omega) := (\omega_1 + i \omega_2)^2, \qquad P_-(\omega) := (\omega_1 - i \omega_2)^2 = \overline{P_+(\omega)},$$
so $|P_\pm(\omega)| = \omega_1^2 + \omega_2^2 \le 1$. Define the index set
$$I_d := \begin{cases} \{(|m|, m) : m \in \mathbb{Z} \text{ odd}\}, & d = 2, \\ \{(\ell, m) \in \mathbb{Z}^2 : \ell \ge 1 \text{ odd},\; m \text{ odd},\; |m| \le \ell\}, & d \ge 3. \end{cases}$$
Note that in both cases the only elements of $I_d$ with $\ell = 1$ are $(1, -1)$ and $(1, +1)$; all other elements satisfy $\ell \ge 3$.

**Lemma 5.1.** *There exists an orthonormal family $\{Y_{\ell, m} : (\ell, m) \in I_d\}$ in $L^2(S^{d-1}, d\sigma)$ of spherical harmonics (so $Y_{\ell, m} \in C^\infty(S^{d-1})$ and $-\Delta_{S^{d-1}} Y_{\ell, m} = \ell(\ell + d - 2) Y_{\ell, m}$) such that:*

1. *For every $(\ell', m') \in I_d$ and each sign $\pm$,*
   $$P_\pm Y_{\ell', m'} = \sum_{\substack{\ell \in \{\ell' - 2,\, \ell',\, \ell' + 2\} \\ (\ell, m' \pm 2) \in I_d}} c^\pm_{\ell, \ell'; m'}\, Y_{\ell, m' \pm 2},$$
   *where $c^\pm_{\ell, \ell'; m'} := \langle Y_{\ell, m' \pm 2}, P_\pm Y_{\ell', m'} \rangle_{L^2(S^{d-1})}$ satisfies $|c^\pm_{\ell, \ell'; m'}| \le 1$.*
2. *$c^+_{1, 1; -1} = c^-_{1, 1; +1} = \alpha_d := \dfrac{4}{d + 2} > 0$.*

*Proof.* Let $\mathcal{P}_\ell$ be the space of complex homogeneous polynomials of degree $\ell$ on $\mathbb{R}^d$, and $\mathcal{H}_\ell := \{H \in \mathcal{P}_\ell : \Delta H = 0\}$. For $\theta \in \mathbb{R}$, let $R_\theta \in O(d)$ rotate $(x_1, x_2)$ by $z \mapsto e^{i\theta} z$ and fix $x'$. For $\ell \ge 0$ and odd $m \in \mathbb{Z}$, let $\mathcal{H}_{\ell, m}^{\mathrm{inv}}$ be the subspace of $H \in \mathcal{H}_\ell$ satisfying $H(R_\theta x) = e^{i m \theta} H(x)$ for all $\theta \in \mathbb{R}$ and (when $d \ge 3$) $H(x_1, x_2, O x') = H(x_1, x_2, x')$ for all $O \in O(d - 2)$.

We show that $\dim \mathcal{H}_{\ell, m}^{\mathrm{inv}} = 1$ if $(\ell, m) \in I_d$ and $0$ otherwise. Let $H \in \mathcal{H}_{\ell, m}^{\mathrm{inv}}$. When $d \ge 3$, $t \mapsto H(x_1, x_2, (t, 0, \dots, 0))$ is an even polynomial (since $-I \in O(d - 2)$), and $O(d - 2)$-invariance gives $H(x_1, x_2, x') = H(x_1, x_2, (|x'|, 0, \dots, 0))$, so $H$ is a polynomial in $(z, \bar z, |x'|^2)$. Each monomial $z^a \bar z^b (|x'|^2)^c$ appearing in $H$ satisfies $a - b = m$ and $a + b + 2c = \ell$, so $\ell - |m| = 2(\min(a, b) + c) \ge 0$ is even; since $m$ is odd, $\ell$ is odd and $|m| \le \ell$. Put $k := (\ell - |m|)/2 \in \mathbb{Z}_{\ge 0}$ and $z_m := z^m$ if $m > 0$, $z_m := \bar z^{|m|}$ if $m < 0$. Then $H = z_m \sum_{j=0}^k a_j |z|^{2j} |x'|^{2(k - j)}$ (with only $j = k$ when $d = 2$). Using $\partial_{x_1}^2 + \partial_{x_2}^2 = 4 \partial_z \partial_{\bar z}$, we have $4\partial_z\partial_{\bar z}(z_m |z|^{2j}) = 4 j (|m| + j) z_m |z|^{2j - 2}$ for $j \ge 1$ (and $0$ for $j = 0$). If $d = 2$, $\Delta H = 4 k (|m| + k) a_k z_m |z|^{2k - 2}$, which vanishes for $a_k \ne 0$ iff $k = 0$ (i.e. $\ell = |m|$), giving $\dim = 1$. If $d \ge 3$, $\Delta_{x'}(|x'|^{2s}) = 2 s (2s + d - 4) |x'|^{2s - 2}$ for $s \ge 1$, so
$$\Delta H = z_m \sum_{j=0}^{k - 1} \bigl[4(j + 1)(|m| + j + 1) a_{j+1} + 2(k - j)(2(k - j) + d - 4) a_j\bigr] |z|^{2j} |x'|^{2(k - 1 - j)}.$$
Because the monomials $|z|^{2j} |x'|^{2(k - 1 - j)}$ are linearly independent on $\mathbb{R}^d$ (for $z \ne 0$) and $4(j + 1)(|m| + j + 1) > 0$, $\Delta H = 0$ uniquely determines $a_1, \dots, a_k$ from $a_0 \in \mathbb{C}$; and $a_0 = 1$ gives a nonzero polynomial (evaluate at $|z| = 1, |x'| \to \infty$). Hence $\dim \mathcal{H}_{\ell, m}^{\mathrm{inv}} = 1$ for $(\ell, m) \in I_d$ and $0$ otherwise.

For each $(\ell, m) \in I_d$, choose $H_{\ell, m} \in \mathcal{H}_{\ell, m}^{\mathrm{inv}}$ so that $Y_{\ell, m} := H_{\ell, m}|_{S^{d-1}}$ has unit norm in $L^2(S^{d-1}, d\sigma)$, taking specifically $Y_{1, \pm 1}(\omega) := c_Y (\omega_1 \pm i \omega_2)$ with $c_Y := \bigl(\int_{S^{d-1}} (\omega_1^2 + \omega_2^2)\,d\sigma\bigr)^{-1/2}$. Since $0 = \Delta(r^\ell Y_{\ell, m}) = r^{\ell - 2}\bigl(\ell(\ell + d - 2) Y_{\ell, m} + \Delta_{S^{d-1}} Y_{\ell, m}\bigr)$, we have $-\Delta_{S^{d-1}} Y_{\ell, m} = \ell(\ell + d - 2) Y_{\ell, m}$. Distinct $\ell$ give orthogonal $Y_{\ell, m}$ because $-\Delta_{S^{d-1}}$ is symmetric with strictly increasing eigenvalues $\ell(\ell + d - 2)$ for $\ell \ge 0$; distinct $m$ give orthogonal $Y_{\ell, m}$ because $R_\theta$ preserves $d\sigma$ and $e^{i(m' - m)\theta} \ne 1$ for suitable $\theta$.

Recall the canonical decomposition $\mathcal{P}_N = \mathcal{H}_N \oplus |x|^2 \mathcal{P}_{N - 2}$ for $N \ge 2$ (under the inner product $(P, Q) := \sum_{|\alpha| = N} \alpha!\, \overline{p_\alpha} q_\alpha = (\overline{P}(\partial) Q)(0)$ on $\mathcal{P}_N$, $\Delta : \mathcal{P}_N \to \mathcal{P}_{N-2}$ is adjoint to multiplication by $|x|^2$, so $\ker\Delta = (|x|^2 \mathcal{P}_{N-2})^\perp$). Iterating gives the unique direct sum $\mathcal{P}_N = \bigoplus_{j=0}^{\lfloor N/2 \rfloor} |x|^{2j} \mathcal{H}_{N - 2j}$. For $(\ell', m') \in I_d$, the polynomial $Q(x) := (x_1 \pm i x_2)^2 H_{\ell', m'}(x) \in \mathcal{P}_{\ell' + 2}$ therefore writes uniquely as $Q = \sum_{j=0}^{(\ell' + 1)/2} |x|^{2j} K_{\ell' + 2 - 2j}$ with $K_\ell \in \mathcal{H}_\ell$. Since $\Delta$ and multiplication by $|x|^2$ commute with $O(d)$, uniqueness implies each $K_\ell \in \mathcal{H}_{\ell, m' \pm 2}^{\mathrm{inv}}$. Restricting to $S^{d-1}$ gives $P_\pm Y_{\ell', m'} = \sum_{\ell \le \ell' + 2,\, (\ell, m' \pm 2) \in I_d} c^\pm_{\ell, \ell'; m'} Y_{\ell, m' \pm 2}$. If $\ell < \ell' - 2$, then $P_\mp Y_{\ell, m' \pm 2}$ is a linear combination of $Y_{\ell'', m'}$ with $\ell'' \le \ell + 2 < \ell'$, so $c^\pm_{\ell, \ell'; m'} = \langle P_\mp Y_{\ell, m' \pm 2}, Y_{\ell', m'} \rangle = 0$. By Cauchy–Schwarz, $|c^\pm_{\ell, \ell'; m'}| \le \|P_\pm\|_\infty \|Y_{\ell, m'\pm 2}\|_2 \|Y_{\ell', m'}\|_2 \le 1$, proving (1).

For (2), $\overline{Y_{1, +1}} P_+ Y_{1, -1} = \overline{Y_{1, -1}} P_- Y_{1, +1} = c_Y^2 (\omega_1^2 + \omega_2^2)^2$. Using polar coordinates for the standard Gaussian measure $d\gamma(x) = (2\pi)^{-d/2} e^{-|x|^2/2}\,dx$, for $k \in \{1, 2\}$ we have
$$\frac{1}{|S^{d-1}|}\int_{S^{d-1}} (\omega_1^2 + \omega_2^2)^k\,d\sigma = \frac{\int_{\mathbb{R}^d} (x_1^2 + x_2^2)^k\,d\gamma}{\int_{\mathbb{R}^d} |x|^{2k}\,d\gamma}.$$
Since $\int x_i^2\,d\gamma = 1$ and $\int x_i^4\,d\gamma = 3$, this equals $\frac{2}{d}$ for $k = 1$ and $\frac{3 + 3 + 2}{3d + d(d - 1)} = \frac{8}{d(d + 2)}$ for $k = 2$. Dividing gives $\alpha_d = \frac{8/(d(d+2))}{2/d} = \frac{4}{d + 2}$. $\square$

---

## 6. Multi-channel Neumann series and fixed point in $\mathcal{A}_3$

Keep $d \ge 2$ and $\varepsilon > 0$ fixed, and let $\mu \in (0, \mu_0]$ with $\mu_0$ from Lemma 4.2 (so $\mu \le 1/4$ and $1/\mu \ge 4$). Set $c_-(k) := \alpha_d I_-(k) = \alpha_d \int_{1/2}^{3/4} \phi_1(r, k)^2\,dr$. By Lemma 4.1(2) and Lemma 5.1(2), $c_-(0) > 0$ and $\frac{1}{2} c_-(0) \le |c_-(k)| \le \alpha_d C_{\mathrm{rad}}$ for all $k \in \overline{D(0, k_0)}$.

Let $C_{\mathrm{pw}}((0, \infty); \mathcal{A}_3)$ be the space of functions $f : (0, \infty) \to \mathcal{A}_3$ whose restrictions to $(0, 1]$ and to $(1, \infty)$ are continuous. Define the Banach space
$$\mathcal{Y} := \left\{ u = (u_{\ell, m})_{(\ell, m) \in I_d} : u_{\ell, m} \in C_{\mathrm{pw}}((0, \infty); \mathcal{A}_3),\; \|u\|_{\mathcal{Y}} < \infty \right\},$$
where, writing $\|f\|_{\mathcal{Y}, 1} := \sup_{r > 0} \|f(r)\|_0 + \sup_{r > 0} (1 + \mu r)^{-3} \|f(r)\|_3$,
$$\|u\|_{\mathcal{Y}} := \sum_{(\ell, m) \in I_d} \|u_{\ell, m}\|_{\mathcal{Y}, 1}, \qquad \|u\|_{\mathrm{in}} := \sum_{(\ell, m) \in I_d} \sup_{0 < r \le 1} \|u_{\ell, m}(r)\|_3.$$
(Completeness of $\mathcal{Y}$ is standard: convergence in $\|\cdot\|_{\mathcal{Y}, 1}$ implies uniform convergence in $\mathcal{A}_3$ on compact subsets of $(0, 1]$ and of $(1, \infty)$, preserving $C_{\mathrm{pw}}$, and $\mathcal{Y}$ is an $\ell^1$ direct sum of Banach spaces.) Since $(1 + \mu r)^3 \le 8$ for $r \in (0, 1]$, we have $\|u\|_{\mathrm{in}} \le 8 \|u\|_{\mathcal{Y}}$.

Set $e_0 := \mathcal{E}(1) \in \mathcal{A}_3$, and define $\tilde\eta \in C_{\mathrm{pw}}((0, \infty); \mathcal{A}_3)$ by
$$\tilde\eta(r) := \begin{cases} \mathcal{E}(q \mapsto \phi_1(r, \mu q)), & 0 < r \le 1, \\ T_{\mu(r - 1)} e_0, & r > 1. \end{cases}$$
Continuity of $\tilde\eta$ on $(0, 1]$ follows from Lemma 2.3 and continuity of $r \mapsto \phi_1(r, \mu \cdot)$ in $\|\cdot\|_*$. On $(1, \infty)$, extending $e_0$ by $0$ on $(-\infty, 0)$, Lemma 2.3 shows $e_0$ is continuous on $\mathbb{R}$ with $|e_0(t)| \le C_{\mathcal{E}}(1 + t)^{-5}$ for $t \ge 0$; so if $r_n \to r > 1$ with $a_n := \mu(r_n - 1) \le A$, then $(1 + t)^3 |e_0(t - a_n)| \le C_{\mathcal{E}}(1 + A)^5 (1 + t)^{-2} \in L^1([0, \infty))$, and dominated convergence gives $T_{a_n} e_0 \to T_{\mu(r-1)} e_0$ in $\mathcal{A}_3$. By Lemmas 2.1(2), 2.3, and 4.1(3),
$$\|\tilde\eta(r)\|_0 \le C_\eta, \qquad \|\tilde\eta(r)\|_3 \le C_\eta (1 + \mu r)^3 \qquad (r > 0), \qquad C_\eta := C_{\mathcal{E}} \max(1, C_{\mathrm{rad}}),$$
and $\widehat{\tilde\eta(r)}(q_j) = \eta(r, i\kappa_j)$ for all $r > 0$ and $j \in \mathbb{N}$. For $b \in \{-1, +1\}$, let $\tilde\eta^{(b)} \in \mathcal{Y}$ be the element with $(\tilde\eta^{(b)})_{1, b} := \tilde\eta$ and all other components $0$; then $\|\tilde\eta^{(b)}\|_{\mathcal{Y}} \le 2 C_\eta$.

Given $h \in \mathcal{A}_3$, define $w_h : (0, \infty) \to \mathbb{C}$ by $w_h(r) := 2 \mu^{5/2} h(2(\mu r - 1))$ for $r \ge 1/\mu$ and $w_h(r) := 0$ for $0 < r < 1/\mu$. Substituting $t = 2(\mu r - 1)$ (so $\mu r = 1 + t/2$, $2\mu^{5/2}\,dr = \mu^{3/2}\,dt$, and $2 + t/2 \le 2(1 + t)$) gives
$$\int_{1/\mu}^\infty (1 + \mu r)^3 |w_h(r)|\,dr = \mu^{3/2} \int_0^\infty \left(2 + \frac{t}{2}\right)^3 |h(t)|\,dt \le 8 \mu^{3/2} \|h\|_3, \tag{6.1}$$
$$\int_{1/\mu}^\infty r |w_h(r)|\,dr \le \frac{1}{\mu}\int_{1/\mu}^\infty (1 + \mu r)^3 |w_h(r)|\,dr \le 8 \mu^{1/2} \|h\|_3, \tag{6.2}$$
and, since $2\mu(r - 1) = t + 2(1 - \mu)$, for every $q \in \overline{\mathbb{C}_+}$,
$$\int_{1/\mu}^\infty w_h(r)\, e^{2 i \mu q (r - 1)}\,dr = \mu^{3/2} e^{2 i q (1 - \mu)} \widehat{h}(q). \tag{6.3}$$

For $u \in \mathcal{Y}$, $h \in \mathcal{A}_3$, $(\ell, m) \in I_d$, and $r > 0$, define (via Bochner integrals in the separable Banach space $\mathcal{A}_3$)
$$(B_- u)_{\ell, m}(r) := \mu^{1/2} \sum_{\substack{\ell' \in \{\ell - 2,\, \ell,\, \ell + 2\} \\ (\ell', m + 2) \in I_d}} c^-_{\ell, \ell'; m + 2} \int_{1/2}^{3/4} \widetilde{G}_\ell(r, r') * u_{\ell', m + 2}(r')\,dr',$$
$$(B_+(h) u)_{\ell, m}(r) := \sum_{\substack{\ell' \in \{\ell - 2,\, \ell,\, \ell + 2\} \\ (\ell', m - 2) \in I_d}} c^+_{\ell, \ell'; m - 2} \int_{1/\mu}^\infty w_h(r')\, \widetilde{G}_\ell(r, r') * u_{\ell', m - 2}(r')\,dr',$$
and for $a \in \{-1, +1\}$, define the $\mathcal{A}_3$-valued functionals
$$L_{a, -}(u) := \mu^{1/2} \sum_{\substack{\ell' \in \{1, 3\} \\ (\ell', a + 2) \in I_d}} c^-_{1, \ell'; a + 2} \int_{1/2}^{3/4} \tilde\eta(r) * u_{\ell', a + 2}(r)\,dr,$$
$$L_{a, +}(h; u) := \sum_{\substack{\ell' \in \{1, 3\} \\ (\ell', a - 2) \in I_d}} c^+_{1, \ell'; a - 2} \int_{1/\mu}^\infty w_h(r)\, \tilde\eta(r) * u_{\ell', a - 2}(r)\,dr.$$

**Lemma 6.1.** *There exist constants $C_1, C_2 \in (0, \infty)$ (depending only on $d$ and $\varepsilon$, independent of $\mu$) such that for all $\mu \in (0, \mu_0]$, $h \in \mathcal{A}_3$, $u \in \mathcal{Y}$, and $a \in \{-1, +1\}$, the operators $B_-$ and $B_+(h)$ map $\mathcal{Y}$ linearly into $\mathcal{Y}$, $B_+(h)$ is linear in $h$, $L_{a, -} : \mathcal{Y} \to \mathcal{A}_3$ is linear, $L_{a, +} : \mathcal{A}_3 \times \mathcal{Y} \to \mathcal{A}_3$ is bilinear, and*
$$\|B_- u\|_{\mathcal{Y}} \le C_1 \mu^{1/2} \|u\|_{\mathcal{Y}}, \qquad \|B_- u\|_{\mathrm{in}} \le C_1 \mu^{1/2} \|u\|_{\mathrm{in}},$$
$$\|B_+(h) u\|_{\mathcal{Y}} \le C_1 \mu^{1/2} \|h\|_3 \|u\|_{\mathcal{Y}}, \qquad \|B_+(h) u\|_{\mathrm{in}} \le C_1 \mu^{3/2} \|h\|_3 \|u\|_{\mathcal{Y}},$$
$$\|L_{a, -}(u)\|_3 \le C_2 \mu^{1/2} \|u\|_{\mathrm{in}}, \qquad \|L_{a, +}(h; u)\|_3 \le C_2 \mu^{3/2} \|h\|_3 \|u\|_{\mathcal{Y}}.$$

*Proof.* First check the elementary inequality, valid for all $r, r' > 0$ and $\mu > 0$:
$$\frac{\min(r, r')\,(1 + \mu r')^3}{(1 + \mu r)^3} \le \frac{1}{\mu}(1 + \mu r')^3, \qquad \min(r, r') \le \frac{1}{\mu}(1 + \mu r')^3. \tag{6.4}$$
Indeed, $\min(r, r') \le r' < \mu^{-1}(1 + \mu r') \le \mu^{-1}(1 + \mu r')^3$. For the first bound, if $r \le r'$ then $\frac{r}{(1 + \mu r)^3} \le \frac{r}{1 + \mu r} < \frac{1}{\mu}$; if $r > r'$ then $\frac{r'(1 + \mu r')^3}{(1 + \mu r)^3} \le r' < \frac{1}{\mu}(1 + \mu r')^3$.

For any odd $\ell \ge 1$, any $f \in C_{\mathrm{pw}}((0, \infty); \mathcal{A}_3)$ with $\|f\|_{\mathcal{Y}, 1} < \infty$, and any $r, r' > 0$, Lemmas 2.1(1) and 4.2(2) give
$$\|\widetilde{G}_\ell(r, r') * f(r')\|_0 \le C_G \min(r, r') \sup_{s > 0} \|f(s)\|_0,$$
and, by the tame inequality,
$$\|\widetilde{G}_\ell(r, r') * f(r')\|_3 \le 4 C_G \min(r, r')\bigl((1 + \mu r)^3 + (1 + \mu r')^3\bigr) \sup_{s > 0} \|f(s)\|_0 + 4 C_G \min(r, r')(1 + \mu r')^3 \sup_{s > 0} \frac{\|f(s)\|_3}{(1 + \mu s)^3}.$$
Dividing by $(1 + \mu r)^3$ and applying (6.4) yields
$$\frac{\|\widetilde{G}_\ell(r, r') * f(r')\|_3}{(1 + \mu r)^3} \le \frac{8 C_G}{\mu}(1 + \mu r')^3 \|f\|_{\mathcal{Y}, 1}. \tag{6.5}$$
If in addition $r \in (0, 1]$ and $r' \ge 1/\mu$, then $\min(r, r') \le 1$ and $(1 + \mu r)^3 \le 8 \le 8(1 + \mu r')^3$, so
$$\|\widetilde{G}_\ell(r, r') * f(r')\|_3 \le 36 C_G (1 + \mu r')^3 \|f\|_{\mathcal{Y}, 1}. \tag{6.6}$$

For fixed $r > 0$, $r' \mapsto \widetilde{G}_\ell(r, r') * f(r')$ is continuous on $[1/2, 3/4]$ and on $[1/\mu, \infty)$ into $\mathcal{A}_3$ (Lemma 4.2(1)), and $w_h$ is measurable, so the integrands of $B_-$ and $B_+(h)$ are Bochner measurable; by (6.1) and (6.5) they are Bochner integrable (depending only on the a.e. equivalence class of $h$). As $r_n \to r$ inside $(0, 1]$ or inside $(1, \infty)$, $(1 + \mu r_n)^3$ stays bounded, so Bochner dominated convergence and Lemma 4.2(1) yield $(B_- u)_{\ell, m}, (B_+(h) u)_{\ell, m} \in C_{\mathrm{pw}}((0, \infty); \mathcal{A}_3)$.

Integrating (6.5) and the $\|\cdot\|_0$ bound against $|w_h(r')|\,dr'$ via (6.1)–(6.2) (using that the bounded inclusion $\mathcal{A}_3 \hookrightarrow L^1([0, \infty))$ commutes with Bochner integration) gives
$$\left\|\int_{1/\mu}^\infty w_h(r')\,\widetilde{G}_\ell(\cdot, r') * f(r')\,dr'\right\|_{\mathcal{Y}, 1} \le (8 C_G + 64 C_G)\mu^{1/2} \|h\|_3 \|f\|_{\mathcal{Y}, 1} = 72 C_G \mu^{1/2} \|h\|_3 \|f\|_{\mathcal{Y}, 1},$$
and integrating (6.6) gives $\sup_{0 < r \le 1} \bigl\|\int_{1/\mu}^\infty w_h(r')\,\widetilde{G}_\ell(r, r') * f(r')\,dr'\bigr\|_3 \le 288 C_G \mu^{3/2} \|h\|_3 \|f\|_{\mathcal{Y}, 1}$. Since $|c^+_{\ell, \ell'; m'}| \le 1$ and each $(\ell', m') \in I_d$ contributes to at most three pairs $(\ell, m' + 2) \in I_d$ ($\ell \in \{\ell' - 2, \ell', \ell' + 2\}$), summing over $(\ell, m) \in I_d$ gives $\|B_+(h) u\|_{\mathcal{Y}} \le 216 C_G \mu^{1/2} \|h\|_3 \|u\|_{\mathcal{Y}}$ and $\|B_+(h) u\|_{\mathrm{in}} \le 864 C_G \mu^{3/2} \|h\|_3 \|u\|_{\mathcal{Y}}$.

For $B_-$, when $r' \in [1/2, 3/4]$ we have $\min(r, r') \le 1$ and $(1 + \mu r')^3 \le 8$, so $\|\widetilde{G}_\ell(r, r')\|_0 \le C_G$ and $\|\widetilde{G}_\ell(r, r')\|_3 \le 9 C_G (1 + \mu r)^3$. Hence $\|\widetilde{G}_\ell(r, r') * f(r')\|_3 \le 9 C_G (1 + \mu r)^3 \sup_{0 < s \le 1} \|f(s)\|_3 \le 72 C_G (1 + \mu r)^3 \|f\|_{\mathcal{Y}, 1}$. Integrating over $[1/2, 3/4]$ (length $1/4$), multiplying by $\mu^{1/2}$, and summing over $(\ell, m) \in I_d$ (factor $3$) gives $\|B_- u\|_{\mathcal{Y}} \le \frac{3}{4}(1 + 72) C_G \mu^{1/2} \|u\|_{\mathcal{Y}} \le 55 C_G \mu^{1/2} \|u\|_{\mathcal{Y}}$, and (since $(1 + \mu r)^3 \le 8$ on $(0, 1]$) $\|B_- u\|_{\mathrm{in}} \le \frac{3}{4} \cdot 72 C_G \mu^{1/2} \|u\|_{\mathrm{in}} = 54 C_G \mu^{1/2} \|u\|_{\mathrm{in}}$. Thus $C_1 := 864 C_G$ works.

For $L_{a, -}$, on $[1/2, 3/4]$ we have $\|\tilde\eta(r)\|_3 \le 8 C_\eta$, so $\|\tilde\eta(r) * f(r)\|_3 \le 8 C_\eta \sup_{0 < s \le 1} \|f(s)\|_3$; integrating over $[1/2, 3/4]$ and summing over the distinct indices $(\ell', a + 2)$ with $|c^-| \le 1$ yields $\|L_{a, -}(u)\|_3 \le 2 C_\eta \mu^{1/2} \|u\|_{\mathrm{in}}$. For $L_{a, +}$, on $[1/\mu, \infty)$ the tame inequality gives
$$\|\tilde\eta(r) * f(r)\|_3 \le 4 C_\eta (1 + \mu r)^3 \|f\|_{\mathcal{Y}, 1};$$
integrating against $|w_h(r)|\,dr$ via (6.1) and summing over the distinct indices $(\ell', a - 2)$ yields $\|L_{a, +}(h; u)\|_3 \le 32 C_\eta \mu^{3/2} \|h\|_3 \|u\|_{\mathcal{Y}}$. Thus $C_2 := 32 C_\eta$ works. $\square$

For $\mu \in (0, \mu_0]$, define in $\mathcal{A}_3$:
$$q_\mu := \mathcal{E}\!\left(q \mapsto \frac{e^{-2 i q (1 - \mu)}}{\alpha_d c_-(\mu q)}\right), \qquad \widetilde{w}_0 := \mathcal{E}\!\left(q \mapsto \frac{\mathcal{W}(\mu q)}{\mu}\right), \qquad \tilde{c}_- := \mathcal{E}\bigl(q \mapsto c_-(\mu q)\bigr).$$
By Lemmas 2.3 and 4.1(2), since $|e^{-2 i q (1 - \mu)}| \le e^3$ for $|q| \le 3/2$ and $\mu \in (0, 1/4]$, there is a constant $C_0 \in (0, \infty)$ depending only on $d$ and $\varepsilon$ (independent of $\mu$) such that
$$\|q_\mu\|_3 \le C_0, \qquad \sup_{t \ge 0} (1 + t)^3 |q_\mu(t)| \le C_0, \qquad \|\widetilde{w}_0\|_3 \le C_0, \qquad \|\tilde{c}_-\|_3 \le C_0.$$
Fix $R_0 := 2 C_0^3 > 0$, and let $\mathcal{B} := \{h \in \mathcal{A}_3 : \|h\|_3 \le R_0\}$.

Whenever $C_1(1 + R_0)\mu^{1/2} \le 1/2$ and $h \in \mathcal{B}$, set $B(h) := B_- + B_+(h)$, so $\|B(h)\|_{\mathcal{Y} \to \mathcal{Y}} \le 1/2$ and $\|B_-\|_{\mathcal{Y} \to \mathcal{Y}} \le 1/2$. Thus $S(h) := (I + B(h))^{-1} = \sum_{n=0}^\infty (-B(h))^n$ and $S_- := (I + B_-)^{-1} = \sum_{n=0}^\infty (-B_-)^n$ are bounded on $\mathcal{Y}$. Define the four remainder elements in $\mathcal{A}_3$:
$$\begin{aligned}
\tilde{r}_{--}(h) &:= L_{-1, -}\bigl(S(h)\tilde\eta^{(-1)}\bigr) + L_{-1, +}\bigl(h;\, S(h)\tilde\eta^{(-1)}\bigr), \\
\tilde{r}_{++}(h) &:= L_{+1, -}\bigl(S(h)\tilde\eta^{(+1)}\bigr) + L_{+1, +}\bigl(h;\, S(h)\tilde\eta^{(+1)}\bigr), \\
\tilde{r}_{-+}(h) &:= L_{-1, -}\bigl((S(h) - I)\tilde\eta^{(+1)}\bigr) + L_{-1, +}\bigl(h;\, S(h)\tilde\eta^{(+1)}\bigr), \\
\tilde{r}_{+-}(h) &:= L_{+1, -}\bigl(S(h)\tilde\eta^{(-1)}\bigr) + L_{+1, +}\bigl(h;\, (S(h) - I)\tilde\eta^{(-1)}\bigr),
\end{aligned}$$
and define $\Phi_\mu : \mathcal{B} \to \mathcal{A}_3$ by
$$\Phi_\mu(h) := q_\mu * \left[ \left(\widetilde{w}_0 - \frac{\tilde{r}_{--}(h)}{\mu}\right) * \left(\widetilde{w}_0 - \frac{\tilde{r}_{++}(h)}{\mu}\right) - \alpha_d\,\frac{\tilde{r}_{-+}(h)}{\mu^{1/2}} * T_{2(1 - \mu)} h - \left(\tilde{c}_- + \frac{\tilde{r}_{-+}(h)}{\mu^{1/2}}\right) * \frac{\tilde{r}_{+-}(h)}{\mu^{3/2}} \right].$$

**Lemma 6.2.** *There exists $\mu \in (0, \mu_0]$ (depending only on $d$ and $\varepsilon$) with $C_1(1 + R_0)\mu^{1/2} \le 1/2$ such that $\Phi_\mu$ maps $\mathcal{B}$ into $\mathcal{B}$ and has a unique fixed point $h \in \mathcal{B}$. Moreover, $h$ has a continuous representative on $[0, \infty)$ satisfying $h(0) = 0$ and $\sup_{t \ge 0} (1 + t)^3 |h(t)| < \infty$.*

*Proof.* Assume $\mu \in (0, \mu_0]$ satisfies $C_1(1 + R_0)\mu^{1/2} \le 1/2$. For all $h, h_1, h_2 \in \mathcal{B}$, Lemma 6.1 gives $\|S(h)\|_{\mathcal{Y} \to \mathcal{Y}} \le 2$, $\|S(h) - I\|_{\mathcal{Y} \to \mathcal{Y}} = \|B(h) S(h)\|_{\mathcal{Y} \to \mathcal{Y}} \le 2 C_1(1 + R_0)\mu^{1/2}$, and
$$\|S(h_1) - S(h_2)\|_{\mathcal{Y} \to \mathcal{Y}} = \|S(h_1) B_+(h_2 - h_1) S(h_2)\|_{\mathcal{Y} \to \mathcal{Y}} \le 4 C_1 \mu^{1/2} \|h_1 - h_2\|_3.$$
Since $\|B_- u\|_{\mathrm{in}} \le \frac{1}{2}\|u\|_{\mathrm{in}}$ and $\|\cdot\|_{\mathrm{in}} \le 8 \|\cdot\|_{\mathcal{Y}}$ is continuous on $\mathcal{Y}$, summing $S_- u = \sum_{n=0}^\infty (-B_-)^n u$ gives $\|S_- u\|_{\mathrm{in}} \le 2 \|u\|_{\mathrm{in}}$. From $(I + B_-) S(h) = (I + B(h) - B_+(h)) S(h) = I - B_+(h) S(h)$, we obtain $S(h) - S_- = -S_- B_+(h) S(h)$. Therefore, for all $u \in \mathcal{Y}$,
$$(S(h_1) - S(h_2)) u = -S_-\bigl[B_+(h_1 - h_2) S(h_1) u + B_+(h_2)(S(h_1) - S(h_2)) u\bigr],$$
and since $C_1 R_0 \mu^{1/2} \le 1/2$, Lemma 6.1 gives
$$\|(S(h_1) - S(h_2)) u\|_{\mathrm{in}} \le 2 C_1 \mu^{3/2}\bigl(2 + 4 C_1 R_0 \mu^{1/2}\bigr)\|h_1 - h_2\|_3 \|u\|_{\mathcal{Y}} \le 8 C_1 \mu^{3/2} \|h_1 - h_2\|_3 \|u\|_{\mathcal{Y}}. \tag{6.7}$$

Next check the azimuthal support of $S_- \tilde\eta^{(b)}$ for $b \in \{-1, +1\}$. Since $(B_- u)_{\ell, m}$ depends only on components with azimuthal index $m + 2$, induction on $n \ge 0$ shows that $((-B_-)^n \tilde\eta^{(b)})_{\ell, m} = 0$ unless $m = b - 2n$. Hence $(S_- \tilde\eta^{(b)})_{\ell, m} = 0$ for all $m > b$, and $((S_- - I)\tilde\eta^{(b)})_{\ell, m} = 0$ for all $m > b - 2$. Because $L_{a, -}(u)$ depends only on components with $m = a + 2$, we obtain
$$L_{-1, -}(S_- \tilde\eta^{(-1)}) = 0 \;\; (1 > -1), \qquad L_{+1, -}(S_- \tilde\eta^{(+1)}) = 0 \;\; (3 > 1),$$
$$L_{+1, -}(S_- \tilde\eta^{(-1)}) = 0 \;\; (3 > -1), \qquad L_{-1, -}\bigl((S_- - I)\tilde\eta^{(+1)}\bigr) = 0 \;\; (1 > -1).$$
Since $S(0) = S_-$ and $L_{a, +}(0; \cdot) = 0$, it follows that
$$\tilde{r}_{--}(0) = \tilde{r}_{++}(0) = \tilde{r}_{-+}(0) = \tilde{r}_{+-}(0) = 0.$$

Now estimate $\tilde{r}_{ab}(h_1) - \tilde{r}_{ab}(h_2)$ for $h_1, h_2 \in \mathcal{B}$, using $\|\tilde\eta^{(b)}\|_{\mathcal{Y}} \le 2 C_\eta$, Lemma 6.1, (6.7), and $C_1 R_0 \mu^{1/2} \le 1/2$. For every $(a, b) \in \{-1, +1\}^2$,
$$\bigl\|L_{a, -}\bigl((S(h_1) - S(h_2))\tilde\eta^{(b)}\bigr)\bigr\|_3 \le C_2 \mu^{1/2} \cdot 8 C_1 \mu^{3/2} \|h_1 - h_2\|_3 \cdot 2 C_\eta = 16 C_1 C_2 C_\eta \mu^2 \|h_1 - h_2\|_3.$$
For $(a, b) \in \{(-1, -1), (+1, +1), (-1, +1)\}$, writing $L_{a, +}(h_1; S(h_1)\tilde\eta^{(b)}) - L_{a, +}(h_2; S(h_2)\tilde\eta^{(b)}) = L_{a, +}(h_1 - h_2; S(h_1)\tilde\eta^{(b)}) + L_{a, +}(h_2; (S(h_1) - S(h_2))\tilde\eta^{(b)})$, we get
$$\bigl\|L_{a, +}(h_1; S(h_1)\tilde\eta^{(b)}) - L_{a, +}(h_2; S(h_2)\tilde\eta^{(b)})\bigr\|_3 \le 2 C_2 C_\eta \mu^{3/2}\bigl(2 + 4 C_1 R_0 \mu^{1/2}\bigr)\|h_1 - h_2\|_3 \le 8 C_2 C_\eta \mu^{3/2} \|h_1 - h_2\|_3.$$
For $(a, b) = (+1, -1)$, replacing $S(h_1)$ by $S(h_1) - I$ gives
$$\begin{aligned}
\bigl\|L_{+1, +}(h_1; (S(h_1) - I)\tilde\eta^{(-1)}) - L_{+1, +}(h_2; (S(h_2) - I)\tilde\eta^{(-1)})\bigr\|_3
&\le 2 C_2 C_\eta \mu^{3/2}\bigl(2 C_1(1 + R_0)\mu^{1/2} + 4 C_1 R_0 \mu^{1/2}\bigr)\|h_1 - h_2\|_3 \\
&= 4 C_1 C_2 C_\eta (1 + 3 R_0) \mu^2 \|h_1 - h_2\|_3.
\end{aligned}$$
Set $C_3 := C_2 C_\eta \max\bigl(8 + 16 C_1,\; 4 C_1(5 + 3 R_0)\bigr)$ (independent of $\mu$), and define the rescaled maps $X_1(h) := \widetilde{w}_0 - \mu^{-1}\tilde{r}_{--}(h)$, $X_2(h) := \widetilde{w}_0 - \mu^{-1}\tilde{r}_{++}(h)$, $Y(h) := \mu^{-1/2}\tilde{r}_{-+}(h)$, and $Z(h) := \mu^{-3/2}\tilde{r}_{+-}(h)$. Since $\mu \le 1$, each of $X_1, X_2, Y, Z$ satisfies
$$\|F(h_1) - F(h_2)\|_3 \le C_3 \mu^{1/2} \|h_1 - h_2\|_3 \qquad (h_1, h_2 \in \mathcal{B}).$$
In particular, taking $h_2 = 0$ and using $\tilde{r}_{ab}(0) = 0$, we have $\|Y(h)\|_3 \le C_3 R_0 \mu^{1/2}$, $\|Z(h)\|_3 \le C_3 R_0 \mu^{1/2}$, and $\|X_1(h)\|_3, \|X_2(h)\|_3, \|\tilde{c}_- + Y(h)\|_3 \le C_0 + C_3 R_0$ for all $h \in \mathcal{B}$.

Also $\alpha_d = \frac{4}{d + 2} \le 1$ and, by Lemma 2.1(2), $\|T_{2(1 - \mu)} f\|_3 \le (3 - 2\mu)^3 \|f\|_3 \le 27 \|f\|_3$. Using $\|u_1 * v_1 - u_2 * v_2\|_3 \le \|u_1 - u_2\|_3 \|v_1\|_3 + \|u_2\|_3 \|v_1 - v_2\|_3$ and $\|q_\mu\|_3 \le C_0$, we obtain for all $h_1, h_2 \in \mathcal{B}$:
$$\begin{aligned}
\|\Phi_\mu(h_1) - \Phi_\mu(h_2)\|_3
&\le C_0 \bigl[ 2(C_0 + C_3 R_0) C_3 + 27 R_0 C_3 + 27 C_3 R_0 + C_3(C_3 R_0) + (C_0 + C_3 R_0) C_3 \bigr] \mu^{1/2} \|h_1 - h_2\|_3 \\
&= C_4 \mu^{1/2} \|h_1 - h_2\|_3,
\end{aligned}$$
where $C_4 := C_0 C_3 \bigl(3 C_0 + (4 C_3 + 54) R_0\bigr)$ is independent of $\mu$.

Choose $\mu \in (0, \mu_0]$ so small that $C_1(1 + R_0)\mu^{1/2} \le 1/2$ and $C_4 \mu^{1/2} \le 1/2$. Since $\Phi_\mu(0) = q_\mu * \widetilde{w}_0 * \widetilde{w}_0$, we have $\|\Phi_\mu(0)\|_3 \le C_0^3 = R_0/2$. Hence for every $h \in \mathcal{B}$,
$$\|\Phi_\mu(h)\|_3 \le \|\Phi_\mu(0)\|_3 + \|\Phi_\mu(h) - \Phi_\mu(0)\|_3 \le \frac{R_0}{2} + \frac{1}{2}\|h\|_3 \le R_0,$$
and $\|\Phi_\mu(h_1) - \Phi_\mu(h_2)\|_3 \le \frac{1}{2}\|h_1 - h_2\|_3$. Because $\mathcal{B}$ is a closed subset of the Banach space $\mathcal{A}_3$, the Banach fixed-point theorem yields a unique $h \in \mathcal{B}$ with $h = \Phi_\mu(h)$. Writing $\Phi_\mu(h) = q_\mu * G$ with $G \in \mathcal{A}_3$, since $q_\mu \in \mathcal{A}_3$ is continuous on $[0, \infty)$ with $q_\mu(0) = 0$ and $\sup_{u \ge 0} (1 + u)^3 |q_\mu(u)| \le C_0$ (Lemma 2.3), Lemma 2.1(4) shows that $t \mapsto \int_0^t q_\mu(t - s) G(s)\,ds$ is a continuous representative of $h$ with $h(0) = 0$ and $\sup_{t \ge 0} (1 + t)^3 |h(t)| \le C_0 \|G\|_3 < \infty$. $\square$

---

## 7. Proofs of Theorem 1.1 and Corollary 1.2

First record the domain characterization for bounded potentials: if $W \in L^\infty(\mathbb{R}^d; \mathbb{C})$, then $\operatorname{dom}(H_W) = H^2(\mathbb{R}^d)$ and $H_W v = -\Delta v + W v$. Indeed, by the first representation theorem for the closed sectorial form $\mathfrak{h}_W$ on $H^1(\mathbb{R}^d)$, a vector $v \in H^1(\mathbb{R}^d)$ belongs to $\operatorname{dom}(H_W)$ with $H_W v = f \in L^2(\mathbb{R}^d)$ if and only if $\langle (-\Delta)^{1/2} u, (-\Delta)^{1/2} v \rangle = \langle u, f - W v \rangle$ for all $u \in H^1(\mathbb{R}^d)$; by Plancherel's theorem (with $\mathcal{F} u(\xi) = (2\pi)^{-d/2}\int_{\mathbb{R}^d} e^{-i x \cdot \xi} u(x)\,dx$), this holds if and only if $|\xi|^2 \mathcal{F} v = \mathcal{F}(f - W v) \in L^2(\mathbb{R}^d)$, i.e. $v \in H^2(\mathbb{R}^d)$ and $f = -\Delta v + W v$.

*Proof of Theorem 1.1.* Fix $d \ge 2$ and $\varepsilon > 0$. Let $\mu \in (0, \mu_0] \subset (0, 1/4]$ and $h \in \mathcal{B}$ (taken to be its continuous representative) be given by Lemma 6.2, and set $w := w_h$. Since $h(0) = 0$ and $M_h := \sup_{t \ge 0} (1 + t)^3 |h(t)| < \infty$, $w$ is continuous on $[0, \infty)$, vanishes on $[0, 1/\mu]$, and for $r \ge 1/\mu$ satisfies $1 + 2(\mu r - 1) = 2\mu r - 1 \ge \mu r \ge \frac{\mu}{2}(1 + r)$ (as $r \ge 4 > 1$), so
$$|w(r)| \le 2 \mu^{5/2} M_h \left(\frac{2}{\mu}\right)^3 (1 + r)^{-3} = 16 \mu^{-1/2} M_h (1 + r)^{-3} \qquad (r \ge 0). \tag{7.1}$$
Define $V(x) := V_0(|x|) + U(x)$ on $\mathbb{R}^d$ (with $V_0$ as in Section 4, also written $V_0(x) := V_0(|x|)$ below), where $U := V_- + V_+$ and
$$V_0(x) := \begin{cases} -V_*, & |x| \le 1, \\ -c_d |x|^{-2}, & |x| > 1, \end{cases} \qquad V_-(x) := \begin{cases} \mu^{1/2} P_-(x/|x|), & \tfrac{1}{2} < |x| < \tfrac{3}{4}, \\ 0, & \text{otherwise}, \end{cases} \qquad V_+(x) := \begin{cases} w(|x|) P_+(x/|x|), & |x| \ge 1/\mu, \\ 0, & |x| < 1/\mu. \end{cases}$$
Each piece of $V$ is continuous on its Borel domain, so $V$ is Borel measurable; $\|V\|_{L^\infty} \ge V_* > 0$ (since $V = -V_*$ on $B_{1/2}(0)$), and since $|P_\pm| \le 1$ and $|x|^{-2} \le 4(1 + |x|)^{-2}$ for $|x| > 1$, there exists $C < \infty$ with $|V(x)| \le C(1 + |x|)^{-2}$ for all $x \in \mathbb{R}^d$. For every $p \in (d/2, \infty)$, $2p - (d - 1) = 2(p - d/2) + 1 > 1$, so $\int_{\mathbb{R}^d} |V(x)|^p\,dx \le C^p |S^{d-1}| \int_0^\infty (1 + r)^{-2p} r^{d - 1}\,dr < \infty$.

Now fix $j \in \mathbb{N}$, and put $q_j = i \tau_j$, $\kappa := \kappa_j = \mu \tau_j > 0$, and $E_j = -\kappa^2 = -\frac{\mu^2}{16} j^{-2(1+\varepsilon)}$. Write $\mathrm{ev}_j(x) := \widehat{x}(q_j)$ for $x \in \mathcal{A}_3^+$. By Lemma 2.1(3), $\mathrm{ev}_j$ is a continuous unital algebra homomorphism (with $|\mathrm{ev}_j(f)| \le \|f\|_0 \le \|f\|_3$), so it commutes with Bochner integrals in $\mathcal{A}_3$.

*Step 1: The $2 \times 2$ secular matrix.* For $b \in \{-1, +1\}$, set $v^{(b)} := S(h)\tilde\eta^{(b)} \in \mathcal{Y}$ and $\psi^{(b)}_{\ell, m}(r) := \mathrm{ev}_j(v^{(b)}_{\ell, m}(r))$. Define
$$g^{(b)}_{\ell, m}(r) := \mu^{1/2}\mathbf{1}_{(1/2, 3/4)}(r) \sum_{\substack{\ell' \in \{\ell - 2,\, \ell,\, \ell + 2\} \\ (\ell', m + 2) \in I_d}} c^-_{\ell, \ell'; m + 2}\, \psi^{(b)}_{\ell', m + 2}(r) + w(r) \sum_{\substack{\ell' \in \{\ell - 2,\, \ell,\, \ell + 2\} \\ (\ell', m - 2) \in I_d}} c^+_{\ell, \ell'; m - 2}\, \psi^{(b)}_{\ell', m - 2}(r).$$
Applying $\mathrm{ev}_j$ to $v^{(b)} + (B_- + B_+(h)) v^{(b)} = \tilde\eta^{(b)}$ and using Lemma 4.2(3) and $\mathrm{ev}_j(\tilde\eta(r)) = \eta(r, i\kappa)$ gives, for all $(\ell, m) \in I_d$ and all $r > 0$,
$$\psi^{(b)}_{\ell, m}(r) + \int_0^\infty G_\ell^{\mathrm{reg}}(r, r'; i\kappa)\, g^{(b)}_{\ell, m}(r')\,dr' = \delta_{(\ell, m), (1, b)}\, \eta(r, i\kappa). \tag{7.2}$$
Define the $2 \times 2$ matrix $M = (M_{ab})_{a, b \in \{-1, +1\}}$ by
$$M_{ab} := \mathcal{W}(i\kappa)\,\delta_{ab} - \int_0^\infty \eta(r, i\kappa)\, g^{(b)}_{1, a}(r)\,dr = \mathcal{W}(i\kappa)\,\delta_{ab} - \mathrm{ev}_j\bigl(L_{a, -}(v^{(b)}) + L_{a, +}(h; v^{(b)})\bigr).$$
Put $r_{ab} := \mathrm{ev}_j(\tilde{r}_{ab}(h))$. By Lemma 5.1(2) and (6.3),
$$\mathrm{ev}_j\bigl(L_{-1, -}(\tilde\eta^{(+1)})\bigr) = \mu^{1/2} \alpha_d \int_{1/2}^{3/4} \phi_1(r, i\kappa)^2\,dr = \mu^{1/2} c_-(i\kappa),$$
$$\mathrm{ev}_j\bigl(L_{+1, +}(h; \tilde\eta^{(-1)})\bigr) = \alpha_d \int_{1/\mu}^\infty w(r)\, e^{-2\kappa(r - 1)}\,dr = \alpha_d \mu^{3/2} e^{2 i q_j (1 - \mu)} \widehat{h}(q_j).$$
Hence
$$M = \begin{pmatrix} \mathcal{W}(i\kappa) - r_{--} & -\mu^{1/2} c_-(i\kappa) - r_{-+} \\ -\alpha_d \mu^{3/2} e^{2 i q_j (1 - \mu)} \widehat{h}(q_j) - r_{+-} & \mathcal{W}(i\kappa) - r_{++} \end{pmatrix}.$$
Applying $\mathrm{ev}_j$ to the fixed-point equation $h = \Phi_\mu(h)$ and using Lemmas 2.1(2)–(3) and 2.3 (so $\mathrm{ev}_j(q_\mu) = \frac{e^{-2 i q_j (1 - \mu)}}{\alpha_d c_-(i\kappa)}$, $\mathrm{ev}_j(\widetilde{w}_0) = \frac{\mathcal{W}(i\kappa)}{\mu}$, $\mathrm{ev}_j(\tilde{c}_-) = c_-(i\kappa)$, and $\mathrm{ev}_j(T_{2(1-\mu)} h) = e^{2 i q_j (1 - \mu)} \widehat{h}(q_j)$), then multiplying by $\mu^2 \alpha_d c_-(i\kappa) e^{2 i q_j (1 - \mu)}$, gives
$$\begin{aligned}
\mu^2 \alpha_d c_-(i\kappa) e^{2 i q_j (1 - \mu)} \widehat{h}(q_j)
&= \bigl(\mathcal{W}(i\kappa) - r_{--}\bigr)\bigl(\mathcal{W}(i\kappa) - r_{++}\bigr) \\
&\quad - \alpha_d \mu^{3/2} r_{-+} e^{2 i q_j (1 - \mu)} \widehat{h}(q_j) - \bigl(\mu^{1/2} c_-(i\kappa) + r_{-+}\bigr) r_{+-},
\end{aligned}$$
which rearranges directly to $\det M = 0$.

Choose $(c_{-1}, c_{+1}) \in \mathbb{C}^2 \setminus \{(0, 0)\}$ such that $\sum_{b \in \{-1, +1\}} M_{ab} c_b = 0$ for $a \in \{-1, +1\}$, and set
$$u_{\ell, m} := c_{-1}\psi^{(-1)}_{\ell, m} + c_{+1}\psi^{(+1)}_{\ell, m}, \qquad g_{\ell, m} := c_{-1} g^{(-1)}_{\ell, m} + c_{+1} g^{(+1)}_{\ell, m}.$$
By (7.2), for all $(\ell, m) \in I_d$ and $r > 0$,
$$u_{\ell, m}(r) = \sum_{a \in \{-1, +1\}} c_a\,\delta_{(\ell, m), (1, a)}\,\eta(r, i\kappa) - \int_0^\infty G_\ell^{\mathrm{reg}}(r, r'; i\kappa)\, g_{\ell, m}(r')\,dr', \tag{7.3}$$
and for $a \in \{-1, +1\}$,
$$\mathcal{W}(i\kappa)\, c_a = \int_0^\infty \eta(r', i\kappa)\, g_{1, a}(r')\,dr'. \tag{7.4}$$

*Step 2: $L^2$ bounds and behavior near $r = 0$.* Since $|\psi^{(b)}_{\ell, m}(r)| \le \|v^{(b)}_{\ell, m}(r)\|_0$, we have $\sum_{(\ell, m) \in I_d} \|u_{\ell, m}\|_{L^\infty(0, \infty)} < \infty$. Setting $a_{\ell, m} := \sum_{\ell' \in \{\ell-2, \ell, \ell+2\}} \bigl(\|u_{\ell', m+2}\|_\infty + \|u_{\ell', m-2}\|_\infty\bigr)$ (counting only indices in $I_d$), we have $\sum_{(\ell, m) \in I_d} a_{\ell, m} \le 6 \sum_{(\ell, m) \in I_d} \|u_{\ell, m}\|_\infty < \infty$, and by (7.1) there is $C_w < \infty$ such that $|g_{\ell, m}(r')| \le C_w a_{\ell, m} (1 + r')^{-3}$ for all $r' > 0$. Moreover, $g_{\ell, m}$ is continuous on $(1/2, 3/4)$ and on $[1/\mu, \infty)$, and vanishes outside $(1/2, 3/4) \cup [1/\mu, \infty)$.

Using Lemmas 3.2, 4.1(3)–(4), and 4.2(3) ($|\sigma_\ell(i\kappa)| \le 5$), there exists $C' < \infty$ (independent of $\ell$) such that for all odd $\ell \ge 1$:
- for $r \in (0, 1/2]$ and $r' \in (1/2, 3/4) \cup [1/\mu, \infty)$, $|G_\ell^{\mathrm{reg}}(r, r'; i\kappa)| \le C' (2 r)^{d/2 + 1/2}$ (since $r^{\mu_\ell + 1/2} \le (2r)^{d/2 + 1/2}$ and $|G_{\nu_\ell}^{\mathrm{free}}(1, r'; i\kappa)| \le C_K$);
- for $r \in (1, \infty)$ and $r' \in (1/2, 3/4)$, $|G_\ell^{\mathrm{reg}}(r, r'; i\kappa)| \le C' e^{-\kappa(r - 1)}$;
- for $r \in (1, \infty)$ and $r' \in [1/\mu, \infty)$, $|G_\ell^{\mathrm{reg}}(r, r'; i\kappa)| \le C'\bigl(r' e^{-\kappa |r - r'|} + e^{-\kappa(r - 1)}\bigr)$ (for $\ell = 1$, $\frac{\sinh(\kappa(r_< - 1))}{\kappa} e^{-\kappa(r_> - 1)} = \frac{1}{2}\int_{r_> - r_<}^{r_> + r_< - 2} e^{-\kappa\sigma}\,d\sigma \le r' e^{-\kappa |r - r'|}$).

Also $|\eta(r, i\kappa)| \le C_{\mathrm{rad}} r^{d/2 + 1/2}$ on $(0, 1/2]$ and $\eta(r, i\kappa) = e^{-\kappa(r - 1)}$ on $(1, \infty)$. Since $r'(1 + r')^{-3} \le (1 + r')^{-2} \in L^2(1, \infty)$ and $\|e^{-\kappa |\cdot|}\|_{L^1(\mathbb{R})} = 2/\kappa$, Young's convolution inequality applied to (7.3) gives, for a constant $C_\kappa < \infty$ independent of $(\ell, m)$,
$$\|u_{\ell, m}\|_{L^2(0, \infty)} \le C_\kappa \bigl(a_{\ell, m} + \|u_{\ell, m}\|_\infty + \delta_{\ell, 1}(|c_{-1}| + |c_{+1}|)\bigr),$$
and for all $r \in (0, 1/2]$,
$$|u_{\ell, m}(r)| \le C_\kappa \bigl(a_{\ell, m} + \delta_{\ell, 1}(|c_{-1}| + |c_{+1}|)\bigr)\, r^{d/2 + 1/2}. \tag{7.5}$$
Hence $\sum_{(\ell, m) \in I_d} \|u_{\ell, m}\|_{L^2(0, \infty)} < \infty$. Setting $\psi_{\ell, m}(x) := |x|^{-(d-1)/2} u_{\ell, m}(|x|) Y_{\ell, m}(x/|x|)$ (for $x \ne 0$), we have $\|\psi_{\ell, m}\|_{L^2(\mathbb{R}^d)} = \|u_{\ell, m}\|_{L^2(0, \infty)}$, so $\psi_j := \sum_{(\ell, m) \in I_d} \psi_{\ell, m}$ converges absolutely in $L^2(\mathbb{R}^d)$. Since $U \in L^\infty(\mathbb{R}^d)$, applying Lemma 5.1(1) to each term and rearranging the absolutely convergent series in $L^2(\mathbb{R}^d)$ yields
$$U \psi_j = \sum_{(\ell, m) \in I_d} |x|^{-(d-1)/2} g_{\ell, m}(|x|) Y_{\ell, m}(x/|x|) \qquad \text{in } L^2(\mathbb{R}^d). \tag{7.6}$$
Moreover, $\psi_j \ne 0$ in $L^2(\mathbb{R}^d)$: if $\psi_j = 0$, orthonormality of $\{Y_{\ell, m}\}$ gives $u_{\ell, m} = 0$ a.e. for all $(\ell, m) \in I_d$, hence $g_{\ell, m} = 0$ a.e., so (7.3) gives $c_a e^{-\kappa(r - 1)} = 0$ for a.e. $r > 1$ and $a \in \{-1, +1\}$, contradicting $(c_{-1}, c_{+1}) \ne (0, 0)$.

*Step 3: Radial ODE and $C^1$ matching at $r = 1$.* For each $(\ell, m) \in I_d$, put $q_\ell(r) := \frac{\mu_\ell^2 - 1/4}{r^2} + V_0(r) + \kappa^2$ (so $q_\ell(r) = \frac{\mu_\ell^2 - 1/4}{r^2} - V_* + \kappa^2$ on $(0, 1]$ and $q_\ell(r) = \frac{\nu_\ell^2 - 1/4}{r^2} + \kappa^2$ on $(1, \infty)$). We verify that $u_{\ell, m} \in C^1((0, \infty))$ with $u_{\ell, m}'$ locally absolutely continuous on $(0, \infty)$ and
$$-u_{\ell, m}''(r) + q_\ell(r)\, u_{\ell, m}(r) = -g_{\ell, m}(r) \qquad \text{for a.e. } r > 0. \tag{7.7}$$
Recall that whenever $f_1, f_2 \in C^\infty(J)$ solve $f'' = q_\ell f$ on an interval $J = (r_0, r_1)$ with $f_1 f_2' - f_1' f_2 = -1$ and $g \in L^1_{\mathrm{loc}}(J)$ satisfies $f_1 g \in L^1(r_0, r)$ and $f_2 g \in L^1(r, r_1)$ for all $r \in J$, the function $v(r) := -f_1(r)\int_r^{r_1} f_2 g - f_2(r)\int_{r_0}^r f_1 g$ has locally absolutely continuous derivative $v'(r) = -f_1'(r)\int_r^{r_1} f_2 g - f_2'(r)\int_{r_0}^r f_1 g$ and satisfies $v''(r) = q_\ell(r) v(r) + (f_1' f_2 - f_1 f_2') g(r) = q_\ell(r) v(r) + g(r)$ a.e. on $J$.

- *Case $\ell = 1$, $m = a \in \{-1, +1\}$.* On $(0, 1]$, take $f_1 = \phi_1(\cdot, i\kappa)$ and $f_2 = \psi_1(\cdot, i\kappa)$ (so $f_1 f_2' - f_1' f_2 = -1$, $f_1(1) = 1$, $f_1'(1) = m_1^{\mathrm{in}}(i\kappa)$, $f_2(1) = 0$, $f_2'(1) = -1$); on $(1, \infty)$, take $f_1(r) = \kappa^{-1}\sinh(\kappa(r - 1))$ and $f_2(r) = e^{-\kappa(r - 1)}$ (so $f_1 f_2' - f_1' f_2 = -(\sinh + \cosh)e^{-\kappa(r-1)} = -1$, $f_1(1) = 0$, $f_1'(1) = 1$). Since $g_{1, a} = 0$ on $(0, 1/2] \cup [3/4, 1/\mu)$, (7.7) holds on $(0, 1)$ and on $(1, \infty)$, and at $r = 1$:
  $$u_{1, a}(1^-) = c_a = u_{1, a}(1^+),$$
  $$u_{1, a}'(1^-) = m_1^{\mathrm{in}}(i\kappa)\, c_a + \int_{1/2}^{3/4} \phi_1(r', i\kappa)\, g_{1, a}(r')\,dr', \qquad u_{1, a}'(1^+) = -\kappa c_a - \int_{1/\mu}^\infty e^{-\kappa(r' - 1)} g_{1, a}(r')\,dr'.$$
  Since $\mathcal{W}(i\kappa) = -\kappa - m_1^{\mathrm{in}}(i\kappa)$, (7.4) yields $u_{1, a}'(1^+) - u_{1, a}'(1^-) = \mathcal{W}(i\kappa)\, c_a - \int_0^\infty \eta(r', i\kappa) g_{1, a}(r')\,dr' = 0$.

- *Case $\ell \ge 3$ odd.* Write $\nu := \nu_\ell$, $u_1 := u_{1,\nu}(\cdot; \kappa)$, $v_1 := v_{1,\nu}(\cdot; \kappa)$, $g_{11} := G_\nu^{\mathrm{free}}(1, 1; i\kappa) = u_1(1) v_1(1)$, $\delta_\ell := \Delta_\ell(i\kappa)$, $s := \sigma_\ell(i\kappa) = (1 + \delta_\ell g_{11})^{-1}$, $m_0 := m_\ell^0(i\kappa) = u_1'(1)/u_1(1)$, $m_{\mathrm{in}} := m_\ell^{\mathrm{in}}(i\kappa) = m_0 + \delta_\ell$, and
  $$I_{\mathrm{in}} := \int_{1/2}^{3/4} \phi_\ell(r', i\kappa)\, g_{\ell, m}(r')\,dr', \qquad I_{\mathrm{out}} := \int_{1/\mu}^\infty G_\nu^{\mathrm{free}}(1, r'; i\kappa)\, g_{\ell, m}(r')\,dr'.$$
  Note $v_1(r') = G_\nu^{\mathrm{free}}(1, r'; i\kappa)/u_1(1) \le C_K u_1(1)^{-1} e^{-\kappa(r'-1)}$ for $r' \ge 1$, so $v_1 g_{\ell, m} \in L^1([1, \infty))$. On $(0, 1]$, (7.3) uses $(\phi_\ell, \psi_\ell)$ plus $-C_{\ell, m}\phi_\ell(r, i\kappa)$ with $C_{\ell, m} := s(g_{11} I_{\mathrm{in}} + I_{\mathrm{out}})$. On $(1, \infty)$, (7.3) uses $(u_1, v_1)$ plus $-D_{\ell, m} u_1(1) v_1(r)$ with $D_{\ell, m} := s(I_{\mathrm{in}} - \delta_\ell I_{\mathrm{out}})$. Hence (7.7) holds on $(0, 1)$ and on $(1, \infty)$. Since $g_{\ell, m} = 0$ on $[3/4, 1/\mu)$, $u_1(1)\int_{1/\mu}^\infty v_1 g_{\ell, m} = I_{\mathrm{out}}$, $u_1'(1)\int_{1/\mu}^\infty v_1 g_{\ell, m} = m_0 I_{\mathrm{out}}$, and $u_1(1) v_1'(1) = u_1'(1) v_1(1) - 1 = m_0 g_{11} - 1$ by (3.2), we obtain
  $$u_{\ell, m}(1^+) = -I_{\mathrm{out}} - D_{\ell, m} g_{11} = -s\bigl[(1 + \delta_\ell g_{11}) I_{\mathrm{out}} + g_{11}(I_{\mathrm{in}} - \delta_\ell I_{\mathrm{out}})\bigr] = -C_{\ell, m} = u_{\ell, m}(1^-),$$
  $$u_{\ell, m}'(1^+) = -m_0 I_{\mathrm{out}} - D_{\ell, m}(m_0 g_{11} - 1) = -m_0 C_{\ell, m} + D_{\ell, m},$$
  and
  $$u_{\ell, m}'(1^-) = I_{\mathrm{in}} - (m_0 + \delta_\ell) C_{\ell, m} = -m_0 C_{\ell, m} + s\bigl[(1 + \delta_\ell g_{11}) I_{\mathrm{in}} - \delta_\ell(g_{11} I_{\mathrm{in}} + I_{\mathrm{out}})\bigr] = -m_0 C_{\ell, m} + D_{\ell, m} = u_{\ell, m}'(1^+).$$

Thus in both cases $u_{\ell, m} \in C^1((0, \infty))$ with $u_{\ell, m}'$ locally absolutely continuous on $(0, \infty)$, and (7.7) holds.

*Step 4: $\psi_j \in H^2(\mathbb{R}^d)$ and $H_V \psi_j = E_j \psi_j$.* Let $\varphi \in C_c^\infty(\mathbb{R}^d \setminus \{0\})$. For each $(\ell, m) \in I_d$, set $\varphi_{\ell, m}(r) := r^{(d-1)/2} \int_{S^{d-1}} \varphi(r\omega) Y_{\ell, m}(\omega)\,d\sigma(\omega) \in C_c^\infty((0, \infty))$. Since $-\Delta = -\partial_r^2 - \frac{d-1}{r}\partial_r - \frac{1}{r^2}\Delta_{S^{d-1}}$, $\Delta_{S^{d-1}}$ has real coefficients (hence is symmetric for the bilinear pairing $\int_{S^{d-1}} f g\,d\sigma$), $-\Delta_{S^{d-1}} Y_{\ell, m} = \ell(\ell + d - 2) Y_{\ell, m}$, and $(\partial_r^2 + \frac{d-1}{r}\partial_r)(r^{-(d-1)/2} v) = r^{-(d-1)/2}\bigl(v'' - \frac{(d-1)(d-3)}{4 r^2} v\bigr)$, we have
$$r^{(d-1)/2}\int_{S^{d-1}} (-\Delta\varphi)(r\omega) Y_{\ell, m}(\omega)\,d\sigma(\omega) = -\varphi_{\ell, m}''(r) + \frac{\mu_\ell^2 - 1/4}{r^2}\,\varphi_{\ell, m}(r).$$
Integrating by parts twice on $(0, \infty)$ (valid since $u_{\ell, m} \in C^1$ and $u_{\ell, m}'$ is locally absolutely continuous) and using (7.7) gives
$$\int_{\mathbb{R}^d} \psi_{\ell, m}\,(-\Delta\varphi)\,dx = \int_0^\infty \left(-u_{\ell, m}'' + \frac{\mu_\ell^2 - 1/4}{r^2}\,u_{\ell, m}\right)\varphi_{\ell, m}\,dr = -\int_0^\infty \bigl((V_0 + \kappa^2) u_{\ell, m} + g_{\ell, m}\bigr)\varphi_{\ell, m}\,dr.$$
Summing over $(\ell, m) \in I_d$ and using $L^2(\mathbb{R}^d)$ convergence of $\sum \psi_{\ell, m} = \psi_j$ and (7.6) (since $\varphi, -\Delta\varphi \in L^2(\mathbb{R}^d)$ and $V_0 \in L^\infty(\mathbb{R}^d)$), we get
$$\int_{\mathbb{R}^d} \psi_j\,(-\Delta\varphi)\,dx = -\int_{\mathbb{R}^d} (V + \kappa^2)\psi_j\,\varphi\,dx \qquad \text{for all } \varphi \in C_c^\infty(\mathbb{R}^d \setminus \{0\}). \tag{7.8}$$

Now let $\varphi \in C_c^\infty(\mathbb{R}^d)$. Fix $\zeta \in C^\infty(\mathbb{R}^d)$ with $\zeta(x) = 0$ for $|x| \le 1$ and $\zeta(x) = 1$ for $|x| \ge 2$, and for $\delta \in (0, 1/4)$ put $\zeta_\delta(x) := \zeta(x/\delta)$. By (7.5),
$$\|\psi_j\|_{L^2(B_{2\delta}(0))} \le \sum_{(\ell, m) \in I_d} \|u_{\ell, m}\|_{L^2(0, 2\delta)} \le C_\kappa' \left(\int_0^{2\delta} r^{d + 1}\,dr\right)^{1/2} = C_\kappa''\, \delta^{d/2 + 1}.$$
Meanwhile $(1 - \zeta_\delta)\varphi$ is supported in $\overline{B_{2\delta}(0)}$ with $\|\Delta((1 - \zeta_\delta)\varphi)\|_{L^\infty} \le C_\varphi \delta^{-2}$, so $\|\Delta((1 - \zeta_\delta)\varphi)\|_{L^2} \le C_\varphi' \delta^{d/2 - 2}$ and $\|(1 - \zeta_\delta)\varphi\|_{L^2} \le C_\varphi' \delta^{d/2}$. By Cauchy–Schwarz,
$$\left|\int_{\mathbb{R}^d} \psi_j\,\Delta\bigl((1 - \zeta_\delta)\varphi\bigr)\,dx\right| \le C_\kappa'' C_\varphi'\, \delta^{d - 1} \to 0, \qquad \left|\int_{\mathbb{R}^d} (V + \kappa^2)\psi_j\,(1 - \zeta_\delta)\varphi\,dx\right| \le C_\kappa'' C_\varphi' \|V + \kappa^2\|_\infty\, \delta^{d + 1} \to 0$$
as $\delta \to 0^+$, since $d \ge 2$. Applying (7.8) to $\zeta_\delta \varphi \in C_c^\infty(\mathbb{R}^d \setminus \{0\})$ and letting $\delta \to 0^+$ shows that (7.8) holds for all $\varphi \in C_c^\infty(\mathbb{R}^d)$, and hence by density for all $\varphi \in \mathcal{S}(\mathbb{R}^d)$. Since $f := -(V + \kappa^2)\psi_j \in L^2(\mathbb{R}^d)$, Plancherel's theorem (replacing $\varphi$ by $\overline{\varphi}$) gives $\int_{\mathbb{R}^d} \overline{\mathcal{F}\varphi(\xi)}\,|\xi|^2 \mathcal{F}\psi_j(\xi)\,d\xi = \int_{\mathbb{R}^d} \overline{\mathcal{F}\varphi(\xi)}\,\mathcal{F} f(\xi)\,d\xi$ for all $\varphi \in \mathcal{S}(\mathbb{R}^d)$, so $|\xi|^2 \mathcal{F}\psi_j = \mathcal{F} f \in L^2(\mathbb{R}^d)$. Thus $\psi_j \in H^2(\mathbb{R}^d) = \operatorname{dom}(H_V)$ and $H_V \psi_j = -\Delta\psi_j + V\psi_j = -\kappa^2 \psi_j = E_j \psi_j$.

Finally, since $V \in L^{d/2 + 1/4}(\mathbb{R}^d)$ and $E_j < 0$ lies in $\mathbb{C} \setminus [0, \infty)$, [2, Lemma 4.2, Proposition B.2] implies that $E_j$ is an isolated eigenvalue of $H_V$ of finite algebraic multiplicity (at least $1$, since for a small counterclockwise circle $\Gamma_j$ isolating $E_j$ in $\sigma(H_V)$, the Riesz projection $P_j := -\frac{1}{2\pi i}\oint_{\Gamma_j} (H_V - z)^{-1}\,dz$ satisfies $P_j \psi_j = -\frac{1}{2\pi i}\oint_{\Gamma_j} (E_j - z)^{-1}\psi_j\,dz = \psi_j \ne 0$). $\square$

*Proof of Corollary 1.2.* For any $z = x + i y \in \mathbb{C}$ with $x < 0$ and any $t \ge 0$, $|z - t|^2 = x^2 - 2 x t + t^2 + y^2 \ge |z|^2$ with equality at $t = 0$, so $\delta(z) = |z| > 0$. Also, every $E \in \mathbb{C} \setminus [0, \infty)$ satisfies $|E| \ge \delta(E) > 0$, so every summand $|E|^{-\sigma}\delta(E)^{\gamma + \sigma}$ is strictly positive.

For (1), given $d \ge 2$ and $\gamma \in (0, 1/2)$, set $\varepsilon := \frac{1}{2\gamma} - 1 > 0$ and let $V$ and $\mu$ be given by Theorem 1.1. The eigenvalues $E_j = -\frac{\mu^2}{16} j^{-2(1 + \varepsilon)}$ ($j \ge 1$) are pairwise distinct, strictly negative, and each has algebraic multiplicity at least $1$. Since $2\gamma(1 + \varepsilon) = 1$,
$$\sum_j |E_j(H_V)|^{-\sigma}\,\delta(E_j(H_V))^{\gamma + \sigma} \ge \sum_{E \in \sigma_d(H_V) \cap (-\infty, 0)} |E|^\gamma \ge \sum_{j=1}^\infty |E_j|^\gamma = \left(\frac{\mu}{4}\right)^{2\gamma} \sum_{j=1}^\infty \frac{1}{j} = +\infty,$$
while $0 < \int_{\mathbb{R}^d} |V(x)|^p\,dx < \infty$ for every $p \in (d/2, \infty)$ (and $0 < \|V\|_{L^\infty} < \infty$). For any $\hbar > 0$, the unitary dilation $(U_\hbar u)(x) := \hbar^{-d/2} u(x/\hbar)$ satisfies $(-\hbar^2 \Delta + V_\hbar) U_\hbar = U_\hbar H_V$ on $H^2(\mathbb{R}^d)$ and $\hbar^{-d}\int_{\mathbb{R}^d} |V_\hbar|^{\gamma + d/2}\,dx = \int_{\mathbb{R}^d} |V|^{\gamma + d/2}\,dx < \infty$, so the semiclassical inequality fails at $\hbar$. Applying the same construction with $\gamma$ replaced by $\alpha \in (0, 1/2)$ and $\sigma = \beta - \alpha$ yields $\sum_j |E_j(H_V)|^\alpha (\delta(E_j(H_V))/|E_j(H_V)|)^\beta = +\infty$ while $\|V\|_{L^p} < \infty$ for every $p \in (d/2, \infty]$.

For (2), let $p := \gamma + d/2 \in (d/2, d/2 + 1/2)$ and keep $V$ from (1). Fix a nonnegative $\rho \in C_c^\infty(B_1(0))$ with $\int_{\mathbb{R}^d} \rho\,dx = 1$, and put $\rho_\eta(x) := \eta^{-d}\rho(x/\eta)$. For $R \ge 1$ and $\eta \in (0, 1)$, set $W_{R, \eta} := \rho_\eta * (V \mathbf{1}_{B_R(0)}) \in C_c^\infty(\mathbb{R}^d; \mathbb{C})$. By Young's inequality, $\|W_{R, \eta}\|_{L^p} \le \|V\|_{L^p}$ and $\|W_{R, \eta}\|_{L^\infty} \le \|V\|_{L^\infty}$. Choosing $R_m \to \infty$ and then $\eta_m \in (0, 1)$ so that $\|\rho_{\eta_m} * (V \mathbf{1}_{B_{R_m}(0)}) - V \mathbf{1}_{B_{R_m}(0)}\|_{L^p} < 1/m$, we obtain $W_m := W_{R_m, \eta_m} \in C_c^\infty(\mathbb{R}^d; \mathbb{C})$ with $\|W_m - V\|_{L^p} \to 0$ (since $\|V \mathbf{1}_{B_{R_m}(0)} - V\|_{L^p} \to 0$ by dominated convergence). Set $q := d + 1 > \max(2, p)$; then
$$\|W_m - V\|_{L^q} \le \bigl(2\|V\|_{L^\infty}\bigr)^{1 - p/q} \|W_m - V\|_{L^p}^{p/q} \longrightarrow 0 \qquad (m \to \infty).$$
Set $r := \frac{2(d + 1)}{d - 1} \in (2, \infty)$ and $r' := \frac{2(d + 1)}{d + 3} \in (1, 2)$, so $\frac{1}{q} + \frac{1}{r} = \frac{1}{2}$ and $\frac{1}{r'} = \frac{1}{2} + \frac{1}{q}$. For any $u \in H^2(\mathbb{R}^d)$, Hölder's inequality and the Hausdorff–Young inequality ($\|u\|_{L^r} \le (2\pi)^{d(1/r - 1/2)} \|\mathcal{F} u\|_{L^{r'}} \le \|\mathcal{F} u\|_{L^{r'}}$) give
$$\|(W_m - V) u\|_{L^2} \le \|W_m - V\|_{L^q} \|u\|_{L^r} \le \|W_m - V\|_{L^q} \|(1 + |\xi|^2)^{-1}\|_{L^q} \|(-\Delta + 1) u\|_{L^2},$$
where $\int_{\mathbb{R}^d} (1 + |\xi|^2)^{-(d+1)}\,d\xi < \infty$ since $2(d + 1) > d$. Hence $\|(W_m - V)(-\Delta + 1)^{-1}\| \to 0$ as $m \to \infty$.

For each integer $n \ge 1$, since $E_1, \dots, E_n$ are pairwise distinct isolated points of $\sigma(H_V)$ in $(-\infty, 0)$, pick radii $\rho_1, \dots, \rho_n > 0$ such that $\rho_j \le \frac{1}{2}|E_j|$, the closed disks $\overline{D(E_j, \rho_j)}$ are pairwise disjoint, and $\overline{D(E_j, \rho_j)} \cap \sigma(H_V) = \{E_j\}$ for $1 \le j \le n$. Let $\Gamma_j := \partial D(E_j, \rho_j)$ (counterclockwise). On the compact set $\Gamma := \bigcup_{j=1}^n \Gamma_j \subset \rho(H_V)$, $(-\Delta + 1)(H_V - z)^{-1} = I + (1 + z - V)(H_V - z)^{-1}$ is uniformly bounded in operator norm, so $\sup_{z \in \Gamma} \|(W_m - V)(H_V - z)^{-1}\| \to 0$ as $m \to \infty$. Since $\operatorname{dom}(H_{W_m}) = \operatorname{dom}(H_V) = H^2(\mathbb{R}^d)$, once this supremum is $< 1$ we have $\Gamma \subset \rho(H_{W_m})$ and
$$(H_{W_m} - z)^{-1} = (H_V - z)^{-1}\bigl(I + (W_m - V)(H_V - z)^{-1}\bigr)^{-1} \longrightarrow (H_V - z)^{-1}$$
uniformly in operator norm on $\Gamma$. Therefore $P_{m, j} := -\frac{1}{2\pi i}\oint_{\Gamma_j} (H_{W_m} - z)^{-1}\,dz$ converges in operator norm to $P_j := -\frac{1}{2\pi i}\oint_{\Gamma_j} (H_V - z)^{-1}\,dz$. Since $P_j \psi_j = \psi_j \ne 0$, $\|P_j\| \ge 1$. Pick $m = m(n)$ so large that $\|W_m\|_{L^p} \ge \frac{1}{2}\|V\|_{L^p} > 0$ and $\|P_{m, j} - P_j\| < 1/2$ for all $1 \le j \le n$, and set $V_n := W_{m(n)}$. Then $P_{m(n), j} \ne 0$, so $D(E_j, \rho_j)$ must meet $\sigma(H_{V_n})$ (otherwise $(H_{V_n} - z)^{-1}$ would be holomorphic on a neighborhood of $\overline{D(E_j, \rho_j)}$ and $P_{m(n), j} = 0$ by Cauchy's theorem). Since every $z \in D(E_j, \rho_j)$ satisfies $\operatorname{Re} z < E_j + \rho_j \le -\frac{1}{2}|E_j| < 0$, we have $D(E_j, \rho_j) \subset \mathbb{C} \setminus [0, \infty)$, so we may pick $E_{n, j} \in D(E_j, \rho_j) \cap \sigma_d(H_{V_n})$ (each of algebraic multiplicity at least $1$, since $V_n \in L^p(\mathbb{R}^d)$). Then $E_{n, 1}, \dots, E_{n, n}$ are pairwise distinct and $\delta(E_{n, j}) = |E_{n, j}| \ge \frac{1}{2}|E_j|$. Since $0 < \|V_n\|_{L^p} \le \|V\|_{L^p}$,
$$\frac{\sum_j |E_j(H_{V_n})|^{-\sigma}\,\delta(E_j(H_{V_n}))^{\gamma + \sigma}}{\int_{\mathbb{R}^d} |V_n(x)|^p\,dx} \ge \frac{2^{-\gamma} (\mu/4)^{2\gamma}}{\|V\|_{L^p}^p} \sum_{j=1}^n \frac{1}{j} \longrightarrow +\infty \qquad (n \to \infty). \qquad \square$$

---

## 8. Relation to earlier work and remaining scope

- **Status of Cuenin–Frank Question 1 (PC-90496).** For $\gamma \ge 1$ and $\sigma > d/2$, the local bound (1.1) holds for all $d \ge 1$ by the work of Frank–Laptev–Lieb–Seiringer (2006) and Demuth–Hansmann–Katriel (2009), sharpened to integrable weights by Bögli (2023) (recalled in [1, Section 1.2] and [3, Section 1]). For $\sigma \le d/2$, (1.1) fails in $d = 1$ by Bögli–Štampach (2021, recalled in [1, Section 2.1]) and in $d \ge 2$ for all $\gamma > 0$ by Bögli–Petpradittha–Štampach (2025, recalled in [3, Remark 2.6]) and Bögli–Petpradittha [3, Corollaries 2.3, 2.5, and 2.7]. In the sublinear regime, Bögli and Petpradittha [4, Sections 2–3] showed that an abstract non-self-adjoint eigenvalue counting estimate in terms of the negative part of the real part of the Birman–Schwinger operator (reducing to $(\operatorname{Re} V)_-$ when $\operatorname{Re} V \le 0$) fails, leaving the Schrödinger case open. For $1/2 < \gamma < 1$, all $d \ge 1$, and all $\sigma > d/2$, Denis Titov [7] (accepted submission #4379 on PC-90496) proved (1.1) via a regularized-determinant sector estimate whose angular-aperture condition $\pi/\gamma < 2\pi$ stops at $\gamma = 1/2$ (we do not reprove [7] here). Theorem 1.1 and Corollary 1.2 show that this threshold $\gamma = 1/2$ is sharp in every dimension $d \ge 2$: (1.1) fails for all $d \ge 2$, all $0 < \gamma < 1/2$, and all $\sigma \in \mathbb{R}$, giving a negative answer to Question 1 as stated in [1] and [8].

- **What remains open.** The single borderline exponent $\gamma = 1/2$ with $\sigma > d/2$ remains open for all $d \ge 1$ (including $d = 1$, $p = 1$, where for the half-line $L^1$ analogue with positive parameters $(\alpha, \beta)$, [6, Section 2.2] proves finiteness of $\sup_{0 \ne q \in L^1(\mathbb{R}_+)} S_{\alpha, \beta}(H_q)/\|q\|_1$ for $\alpha > 1/2, \beta \ge 1$ and infinitude for $0 < \beta < 1$ or $0 < \alpha \le 1/2, \beta = 1$, leaving in particular $\alpha = 1/2, \beta > 1$ open). In $d = 1$, exponents $\gamma < 1/2$ lie outside the admissible range of Question 1. Note also that our potential $V$ is non-radial, its imaginary part changes sign, and $V_0$ decays like $|x|^{-2}$ (so $V \notin L^{d/2}(\mathbb{R}^d)$); whether (1.1) holds for $0 < \gamma \le 1/2$ under a sign condition such as $\operatorname{Im} V \ge 0$, or whether Theorem 1.1 extends to $V \in L^{d/2}(\mathbb{R}^d)$ (for $d \ge 3$) or to radial potentials, is not addressed here.

- **Consistency with known upper bounds.** For the eigenvalues $E_j$ in Theorem 1.1, $\sum_{j=1}^\infty |E_j|^{1/2} = \frac{\mu}{4} S_\varepsilon < \infty$, which is consistent with the Frank–Sabin bound $\bigl(\sum_j \delta(E_j) |E_j|^{-1/2}\bigr)^{2\gamma} \le L \int |V|^{\gamma + d/2}\,dx$ for $d \ge 2$ and $0 < \gamma < d/(2(2d - 1))$ (recalled in [1, Section 2.2(a)] and [2, (1.5)]). Conversely, the final assertion of Corollary 1.2(1) shows that in [1, Section 2.2(a)] (cf. [1, Question 3]) the moment exponent $\alpha = 1/2$ cannot be lowered to any $\alpha < 1/2$, for any $\beta \in \mathbb{R}$ and any $p \in (d/2, \infty]$; we do not address the $\hbar \to 0$ sharpness at $\alpha = 1/2$. Because $V$ decays only polynomially, Theorem 1.1 is also consistent with the finiteness bounds of Frank, Laptev, and Safronov [5, Theorems 1.1–1.2] for exponentially decaying potentials (on the half-line and in odd dimensions $d \ge 3$) and with Pavlov's $e^{-c|x|^{1/2}}$ threshold for infinitely many eigenvalues (recalled in [5, Section 1]); notice that the damping factor $\exp(-(-i z)^{-\beta})$ in Lemma 2.2 uses $\beta < 1$, and unlike Pavlov's accumulation at a positive energy $\lambda > 0$, our eigenvalues accumulate at $0$ along $(-\infty, 0)$, where $\delta(E_j) = |E_j|$.

- **What is ours vs. cited.** The only external result invoked in the proof is the standard fact that $\sigma(H_V) \setminus [0, \infty)$ consists of isolated eigenvalues of finite algebraic multiplicity for $V \in L^{\gamma + d/2}(\mathbb{R}^d)$ ([2, Lemma 4.2, Lemma B.1, Proposition B.2]), together with standard textbook analysis (Cauchy's theorem, Stokes' theorem, Fubini/Tonelli, dominated/monotone convergence, Bochner integration, Plancherel, Hausdorff–Young, Young's inequality, the Banach fixed-point theorem, and the first representation theorem for closed sectorial forms). Lemmas 2.1–6.2, Theorem 1.1, and Corollary 1.2 are proved completely above.

---

## References

All entries listed below were opened directly (earlier works of Frank–Laptev–Lieb–Seiringer, Demuth–Hansmann–Katriel, Bögli, Bögli–Štampach, Bögli–Petpradittha–Štampach, Frank–Sabin, and Pavlov are cited above only as recalled in [1], [2], [3], and [5]).

- [1] J.-C. Cuenin and R. L. Frank, *Open problem: Violation of locality for Schrödinger operators with complex potentials*, arXiv:2409.11285v1 (2024).
- [2] R. L. Frank, *Eigenvalue bounds for Schrödinger operators with complex potentials. III*, arXiv:1510.03411v1 (2015); published in *Trans. Amer. Math. Soc.* **370**(1), 219–240 (2018) (journal citation as listed in [1]).
- [3] S. Bögli and S. Petpradittha, *Optimal Lieb–Thirring type inequalities for Schrödinger and Jacobi operators with complex potentials*, arXiv:2510.02288v1 (2025) (Sections 1 and 2.1 consulted).
- [4] S. Bögli and S. Petpradittha, *On the discrete spectrum of non-selfadjoint operators: a counterexample*, arXiv:2602.02359v4 (2026).
- [5] R. L. Frank, A. Laptev, and O. Safronov, *On the number of eigenvalues of Schrödinger operators with complex potentials*, arXiv:1601.03122v1 (2016) (Sections 1 and 2 consulted).
- [6] L. Golinskii and A. Stepanenko, *Lieb–Thirring and Jensen sums for non-self-adjoint Schrödinger operators on the half-line*, arXiv:2111.09629v3 (2022) (Introduction and Section 2.2 consulted).
- [7] D. Titov, *A sector estimate for complex Schrödinger operators below moment one*, Physics Commons issue #4379 (accepted 2026-12-22), `https://github.com/DTitovAI/physics-commons-research/blob/ec6c7fef6b0d228b73da1733e0bd97c103b67e9e/pc-90496-sector-moments/proof.md`.
- [8] Physics Commons proposal issue #3732 (PC-90496), *Does the local Demuth–Hansmann–Katriel Lieb–Thirring bound hold for complex potentials when 0 < gamma < 1?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/3732`.
