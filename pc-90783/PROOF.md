# The Jancovici-Lebowitz-Manificat Law for the Two-Dimensional One-Component Plasma at All $\beta \in (0, 2]$ and Universal High-Fluctuation Bounds

## Problem Statement and Scope of Results

Fix an inverse temperature $\beta > 0$ and an integer $N \ge 2$. The two-dimensional one-component plasma (2DOCP) with soft quadratic confinement is the probability measure $\mathbb{P}_{N,\beta}$ on $(\mathbb{R}^2)^N$ given by
$$
d\mathbb{P}_{N,\beta}(x_1,\dots,x_N) = \frac{1}{Z_{N,\beta}} \exp\bigl(-\beta H_N(x_1,\dots,x_N)\bigr)\,dx_1\cdots dx_N,
\tag{1}
$$
with Hamiltonian
$$
H_N(x_1,\dots,x_N) = \sum_{1 \le j < k \le N} \log\frac{1}{|x_j - x_k|} + \frac{1}{2}\sum_{j=1}^N |x_j|^2
\tag{2}
$$
and partition function $Z_{N,\beta} = \int_{(\mathbb{R}^2)^N} e^{-\beta H_N(x)}\,dx \in (0,\infty)$. The equilibrium density is $\frac{1}{\pi}\mathbf{1}_{D_{\sqrt{N}}}$, where $D_R := \{x \in \mathbb{R}^2 : |x| < R\}$. For any Borel set $A \subset \mathbb{R}^2$, let $N(A) := \sum_{j=1}^N \mathbf{1}_A(x_j)$, and define the charge fluctuation on $D_R$ by
$$
\nu_N(R) := N(D_R) - R^2.
\tag{3}
$$
The Jancovici-Lebowitz-Manificat (JLM) exponent $\varphi : (\frac{1}{2}, \infty) \to (0,\infty)$ is the continuous piecewise-linear function
$$
\varphi(\alpha) :=
\begin{cases}
2\alpha - 1, & \frac{1}{2} < \alpha \le 1,\\
3\alpha - 2, & 1 \le \alpha \le 2,\\
2\alpha, & \alpha \ge 2.
\end{cases}
\tag{4}
$$

**Exact scope.** We prove unconditionally:
1. **Theorem 1 (Full JLM law for all $0 < \beta \le 2$, solving Milestone 2 and strengthening Milestone 1).** For every $\beta \in (0, 2]$, every $\alpha > \frac{1}{2}$, and every $\varepsilon > 0$, there exists $R_0(\beta,\alpha,\varepsilon) > 0$ such that for all $R \ge R_0$,
$$
\exp\bigl(-R^{\varphi(\alpha)+\varepsilon}\bigr)
\le \liminf_{N\to\infty}\mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr)
\le \limsup_{N\to\infty}\mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr)
\le \exp\bigl(-R^{\varphi(\alpha)-\varepsilon}\bigr).
\tag{5}
$$
In fact, we obtain non-$\varepsilon$ exponential upper bounds on every regime (with explicit constants $c_1(\beta) = \frac{\beta}{640}$ on $(\frac{1}{2}, 1]$ and $\frac{\beta}{8}$ on $(2,\infty)$) and non-$\varepsilon$ lower bounds on $(\frac{1}{2}, 2]$, with $\exp(-C_{\beta,\alpha} R^{2\alpha}\log R)$ on $(2,\infty)$.
2. **Theorem 2 (Universal high-fluctuation bounds at every $\beta > 0$).** For every $\beta > 0$ (including all $\beta > 2$):
   - (a) For every $\alpha \ge 1$ and $\varepsilon > 0$, there exists $R_0(\beta,\alpha,\varepsilon) > 0$ such that $\liminf_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \ge \exp(-R^{\varphi(\alpha)+\varepsilon})$ for all $R \ge R_0$.
   - (b) For every $\alpha > 2$ and $\varepsilon > 0$, there exists $R_0(\beta,\alpha,\varepsilon) > 0$ such that $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \exp(-R^{2\alpha-\varepsilon})$ for all $R \ge R_0$.
3. **Proposition 2.4 (Sharp threshold at $\beta = 2$ for Lorentzian sub-Poissonian variance).** The universal sub-Poissonian variance inequality $\operatorname{Var}_{\mathbb{P}_{N,\beta}^W}(X(f)) \le \mathbb{E}_{\mathbb{P}_{N,\beta}^W}[\sum_{j=1}^N f(x_j)^2]$ holds for every dimension $d \ge 1$, every $N \ge 2$, every measurable external potential $W$, and every bounded measurable $f$ whenever $0 < \beta \le 2$, and fails for every $\beta > 2$ on an explicit $4$-point configuration.

**External dependencies (preprints not yet peer-reviewed).** Theorem 2 and Proposition 2.4 rely only on self-contained arguments and published papers [1, 2, 3, 4]. In Theorem 1, the soft-to-hard confinement bridge (Lemma 3.3) imports two results from preprints not yet peer-reviewed: (i) the finite-volume Combes-Thomas covariance framework of Boursier-Lebl\'e [6] (`arXiv:2611.17174v1`, November 2026), whose extension to the smooth convex barrier $s\phi_{\mathrm{wall}}(|z_i| - \sqrt{N})$ at fixed $s \ge 0$ is verified step-by-step in Lemma 3.3, Step 1; and (ii) stationarity and bulk intensity $\frac{1}{\pi}$ of hard-wall infinite-volume limit points from Lebl\'e [5] (`arXiv:2410.04958`, 2024) and [6, Proposition 2.4 and Appendix B.9] (where [6, Appendix B.9] corrects a step in the proof of [5, Claim 8.5]).

**What remains open (Milestone 3 for $\beta > 2$).** The upper bound in (5) for $\beta > 2$ on $\frac{1}{2} < \alpha \le 2$ (in particular the range $\frac{1}{2} < \alpha \le \frac{4}{3}$ where cube local laws do not reach the JLM exponent) remains open. The lower bound for $\beta > 2$ on $\frac{1}{2} < \alpha < 1$ is also left open as an unconditional soft-confinement statement here, though Section 6 notes its direct reduction to soft-confinement infinite-volume stationarity and the variance transfer theorem of [7].

---

## 1. Preliminaries, Explicit Auxiliary Functions, and Exact Identities

Throughout, we write $X(f) := \sum_{j=1}^N f(x_j)$ for a measurable test function $f : \mathbb{R}^d \to \mathbb{R}$, $g(u) := \log\frac{1}{|u|}$ for the two-dimensional Coulomb kernel, and $B(y, r) := \{x \in \mathbb{R}^2 : |x - y| < r\}$ with $D_r := B(0, r)$. We use three explicit smooth auxiliary functions whose constants are certified in `verify.py` (Check 1).

1. **Quintic Hermite cutoff $\eta \in C^2(\mathbb{R})$.** Define $\eta(s) = 1$ for $s \le -1$, $\eta(s) = 0$ for $s \ge 1$, and
$$
\eta(s) := \frac{1}{2} - \frac{15}{16}s + \frac{5}{8}s^3 - \frac{3}{16}s^5, \qquad s \in [-1, 1].
\tag{6}
$$
Direct differentiation gives $\eta(-1) = 1$, $\eta(1) = 0$, $\eta(-s) + \eta(s) = 1$, and for $s \in [-1, 1]$,
$$
\eta'(s) = -\frac{15}{16}(1 - s^2)^2 \in \Bigl[-\frac{15}{16}, 0\Bigr], \qquad
\eta''(s) = \frac{15}{4}s(1 - s^2),
\tag{7}
$$
with $\eta'(\pm 1) = \eta''(\pm 1) = 0$. The extrema of $\eta''$ occur at $s = \pm 3^{-1/2}$, yielding exact derivative bounds
$$
M_1 := \|\eta'\|_\infty = \frac{15}{16} < 1, \qquad M_2 := \|\eta''\|_\infty = \frac{5}{2\sqrt{3}} < \frac{3}{2}.
\tag{8}
$$
For any radial cutoff $\chi(x) = \eta((|x| - r_0)/\delta)$ supported where $|x| \ge r_{\min} > 0$,
$$
|\nabla \chi(x)| \le \frac{M_1}{\delta}, \qquad
|\Delta \chi(x)| = \Bigl|\frac{1}{\delta^2}\eta''\Bigl(\frac{|x|-r_0}{\delta}\Bigr) + \frac{1}{|x|\delta}\eta'\Bigl(\frac{|x|-r_0}{\delta}\Bigr)\Bigr| \le \frac{M_2}{\delta^2} + \frac{M_1}{r_{\min}\delta}.
\tag{9}
$$
In particular, for $r_0 = R \ge 4$ and $\delta = 1$ (so $r_{\min} = R - 1 \ge 3$), $|\Delta \chi| \le M_2 + \frac{M_1}{3} < 2$; for $r_0 = R \pm \delta$ and $\delta \le \frac{R}{50}$ (so $r_{\min} = R - 2\delta \ge \frac{24}{25}R \ge 48\delta$), $|\Delta \chi| \le \frac{1}{\delta^2}(M_2 + \frac{M_1}{48}) < \frac{2}{\delta^2}$.

2. **Radial transition spline $\xi \in C^2(\mathbb{R})$.** Define $\xi(u) = 0$ for $u \le 0$, $\xi(u) = 1$ for $u \ge 1$, and
$$
\xi(u) := 10 u^3 - 15 u^4 + 6 u^5, \qquad u \in [0, 1].
\tag{10}
$$
Then $\xi(0) = 0$, $\xi(1) = 1$, $\xi'(0) = \xi'(1) = \xi''(0) = \xi''(1) = 0$, and $\xi'(u) = 30 u^2(1-u)^2 \in [0, \frac{15}{8}]$ on $[0, 1]$.

3. **Smooth convex wall barrier $\phi_{\mathrm{wall}} \in C^3(\mathbb{R})$.** Define $\phi_{\mathrm{wall}}(u) := 0$ for $u \le 0$ and
$$
\phi_{\mathrm{wall}}(u) := \frac{u^4}{1 + u^2}, \qquad u > 0.
\tag{11}
$$
Since $\phi_{\mathrm{wall}}(u) = O(u^4)$ as $u \downarrow 0$, $\phi_{\mathrm{wall}} \in C^3(\mathbb{R})$. For $u > 0$, setting $x = u^2 > 0$,
$$
\phi'_{\mathrm{wall}}(u) = \frac{2 u^3(2 + u^2)}{(1 + u^2)^2} > 0, \qquad
\phi''_{\mathrm{wall}}(u) = \frac{2 u^2(6 + 3 u^2 + u^4)}{(1 + u^2)^3} > 0,
\tag{12}
$$
and the exact polynomial identity $4(1+x)^3 - 3x(2+x)^2 = 4 + x^3 > 0$ implies
$$
\bigl(\phi'_{\mathrm{wall}}(u)\bigr)^2 = \frac{4 x(2+x)^2}{(1+x)^3}\,\phi_{\mathrm{wall}}(u) \le \frac{16}{3}\,\phi_{\mathrm{wall}}(u) \qquad \forall u \ge 0.
\tag{13}
$$

4. **Newton's shell theorem (Jensen's formula) and the finite-$N$ virial identity.** For every $z \in \mathbb{R}^2$ and every $\rho > 0$,
$$
\frac{1}{2\pi}\int_0^{2\pi} \log\frac{1}{|z - \rho e^{\mathrm{i}\theta}|}\,d\theta = -\log\max(|z|, \rho) \le \log\frac{1}{|z|}.
\tag{14}
$$
Indeed, identifying $\mathbb{R}^2 \cong \mathbb{C}$, the function $\zeta \mapsto \log|\zeta - z|$ is harmonic on $D_\rho$ if $|z| > \rho$ (giving $\log|z|$) and $\zeta \mapsto \log|\rho - z\zeta/\rho| = \log|1 - z\zeta/\rho^2| + \log\rho$ is harmonic on $D_\rho$ if $|z| < \rho$ (giving $\log\rho$), with continuity at $|z| = \rho$. Applying (14) to the uniform disk $\mu_0 := \frac{1}{\pi}\mathbf{1}_{D_{\sqrt{N}}}\,dx$ gives the exact Newtonian potential
$$
U_0(y) := \int_{D_{\sqrt{N}}} \log\frac{1}{|y - u|}\,\frac{du}{\pi} =
\begin{cases}
-\frac{1}{2}|y|^2 + \frac{N}{2}(1 - \log N), & |y| \le \sqrt{N},\\
-N\log|y|, & |y| \ge \sqrt{N}.
\end{cases}
\tag{15}
$$
Finally, rescaling $x_j \mapsto \lambda x_j$ in $Z_{N,\beta}$ gives $\lambda^{2N + \beta\binom{N}{2}} \int e^{-\beta H_N(\lambda x)} \,dx = Z_{N,\beta}$ with $H_N(\lambda x) = H_N(x) - \binom{N}{2}\log\lambda + \frac{\lambda^2 - 1}{2}\sum_{j=1}^N |x_j|^2$; differentiating at $\lambda = 1$ yields the exact virial identity
$$
\mathbb{E}_{\mathbb{P}_{N,\beta}}\Bigl[\sum_{j=1}^N |x_j|^2\Bigr] = \frac{N(N-1)}{2} + \frac{2N}{\beta}.
\tag{16}
$$

---

## 2. Lorentzian Partition Polynomials and Universal Sub-Poissonian Bounds for $0 < \beta \le 2$

The main obstacle to proving the JLM upper bound in the moderate-deviation regime $\frac{1}{2} < \alpha < 1$ is the jump discontinuity of the indicator $\mathbf{1}_{D_R}$. Smooth spectral-gap methods control a smooth radial approximation $\chi_1$ of width $1$, leaving a discontinuous boundary statistic $\psi_1 = \mathbf{1}_{D_R} - \chi_1$ supported on an annulus of area $O(R)$. In this section we establish a universal sub-Poissonian variance and exponential-moment inequality for arbitrary measurable potentials and observables whenever $0 < \beta \le 2$, using the theory of Lorentzian polynomials [1].

### Lemma 2.1 (Conditional negative semidefiniteness of Euclidean distance powers)

*For every dimension $d \ge 1$, every $\beta \in (0, 2]$, every integer $M \ge 1$, and any points $y_1, \dots, y_M \in \mathbb{R}^d$, the symmetric matrix $K_{ab} := |y_a - y_b|^\beta$ ($1 \le a, b \le M$) is conditionally negative semidefinite: for every $c \in \mathbb{R}^M$ with $\sum_{a=1}^M c_a = 0$,*
$$
\sum_{a,b=1}^M c_a c_b |y_a - y_b|^\beta \le 0.
\tag{17}
$$

*Proof.* When $\beta = 2$, expanding $|y_a - y_b|^2 = |y_a|^2 + |y_b|^2 - 2 y_a \cdot y_b$ and using $\sum_{a=1}^M c_a = 0$ gives
$$
\sum_{a,b=1}^M c_a c_b |y_a - y_b|^2 = 2\Bigl(\sum_{a=1}^M c_a |y_a|^2\Bigr)\Bigl(\sum_{b=1}^M c_b\Bigr) - 2\Bigl|\sum_{a=1}^M c_a y_a\Bigr|^2 = -2\Bigl|\sum_{a=1}^M c_a y_a\Bigr|^2 \le 0.
\tag{18}
$$
When $0 < \beta < 2$, set $C_\beta := \int_0^\infty (1 - e^{-s}) s^{-1 - \beta/2}\,ds = \frac{2}{\beta}\Gamma(1 - \frac{\beta}{2}) \in (0,\infty)$ (integrable at $0$ since $1 - e^{-s} \le s$ and $\frac{\beta}{2} < 1$, and at $\infty$ since $1 + \frac{\beta}{2} > 1$). Substituting $s = t u$ yields $u^{\beta/2} = C_\beta^{-1}\int_0^\infty (1 - e^{-tu}) t^{-1-\beta/2}\,dt$ for all $u \ge 0$, so
$$
|y_a - y_b|^\beta = C_\beta^{-1} \int_0^\infty \bigl(1 - e^{-t|y_a - y_b|^2}\bigr) t^{-1 - \beta/2}\,dt.
\tag{19}
$$
For every $t > 0$, the $d$-dimensional Gaussian Fourier transform gives
$$
\sum_{a,b=1}^M c_a c_b e^{-t|y_a - y_b|^2}
= (4\pi t)^{-d/2} \int_{\mathbb{R}^d} \Bigl|\sum_{a=1}^M c_a e^{\mathrm{i}\xi \cdot y_a}\Bigr|^2 e^{-|\xi|^2/(4t)}\,d\xi \ge 0.
\tag{20}
$$
Since $\sum_{a,b=1}^M c_a c_b = (\sum_{a=1}^M c_a)^2 = 0$, substituting (19) and (20) yields
$$
\sum_{a,b=1}^M c_a c_b |y_a - y_b|^\beta = -C_\beta^{-1}\int_0^\infty \Bigl(\sum_{a,b=1}^M c_a c_b e^{-t|y_a - y_b|^2}\Bigr) t^{-1 - \beta/2}\,dt \le 0.
\tag{21}
$$
The integrand is $O(t^{-\beta/2})$ as $t \downarrow 0$ and $O(t^{-1-\beta/2})$ as $t \to \infty$, justifying linearity. $\square$

### Theorem 2.2 (Lorentzian partition polynomials and continuum sub-Poissonian variance)

*Fix $d \ge 1$, $N \ge 2$, and $\beta \in (0, 2]$.*
1. *For any $M \ge N$ and pairwise distinct points $y_1, \dots, y_M \in \mathbb{R}^d$, the degree-$N$ homogeneous multiaffine partition polynomial*
$$
P_{N,\beta}(w_1,\dots,w_M) := \sum_{\substack{S \subset [M] \\ |S| = N}} \biggl(\prod_{\substack{a,b \in S \\ a < b}} |y_a - y_b|^\beta\biggr) \prod_{a \in S} w_a
\tag{22}
$$
*is Lorentzian in the sense of [1, Definitions 2.1 and 2.6], and both $\log P_{N,\beta}$ and $P_{N,\beta}^{1/N}$ are concave on $\mathbb{R}_{>0}^M$.*
2. *Let $W : \mathbb{R}^d \to (-\infty, +\infty]$ be any Borel measurable potential such that $e^{-W} \in L^1_{\mathrm{loc}}(\mathbb{R}^d)$ and*
$$
0 < Z_{N,\beta}(W) := \int_{(\mathbb{R}^d)^N} \biggl(\prod_{1 \le j < k \le N} |x_j - x_k|^\beta\biggr) \exp\Bigl(-\sum_{j=1}^N W(x_j)\Bigr)\,dx_1\cdots dx_N < \infty,
\tag{23}
$$
*and let $d\mathbb{P}_{N,\beta}^W(x) := Z_{N,\beta}(W)^{-1} \prod_{j<k} |x_j - x_k|^\beta e^{-\sum_j W(x_j)}\,dx$. Then for every bounded Borel measurable function $f : \mathbb{R}^d \to \mathbb{R}$,*
$$
\operatorname{Var}_{\mathbb{P}_{N,\beta}^W}\bigl(X(f)\bigr) + \frac{1}{N}\Bigl(\mathbb{E}_{\mathbb{P}_{N,\beta}^W}\bigl[X(f)\bigr]\Bigr)^2 \le \mathbb{E}_{\mathbb{P}_{N,\beta}^W}\Bigl[\sum_{j=1}^N f(x_j)^2\Bigr].
\tag{24}
$$

*Proof.* **Part 1 (Lorentzianity).** By [1, Definition 2.6 and Theorem 2.25], a degree-$N$ homogeneous polynomial $P \in \mathbb{R}_{\ge 0}[w_1,\dots,w_M]$ is Lorentzian (belongs to $\mathrm{L}_M^N$) if and only if its support $\operatorname{supp}(P) \subset \Delta_M^N$ is $\mathrm{M}$-convex and for every multi-index $\gamma \in \Delta_M^{N-2}$, the quadratic form $\partial^\gamma P$ belongs to $\mathrm{L}_M^2 = \mathrm{S}_M^2$.
- *$\mathrm{M}$-convexity of support:* Since $y_1,\dots,y_M$ are pairwise distinct, every coefficient of $P_{N,\beta}$ on $\binom{[M]}{N}$ is strictly positive, so $\operatorname{supp}(P_{N,\beta}) = \{\gamma \in \{0,1\}^M : |\gamma|_1 = N\}$. If $\gamma, \gamma' \in \operatorname{supp}(P_{N,\beta})$ and $\gamma_i > \gamma'_i$, then $\gamma_i = 1$, $\gamma'_i = 0$; since $|\gamma|_1 = |\gamma'|_1 = N$, there exists $j$ with $\gamma_j = 0 < 1 = \gamma'_j$, and $\gamma - e_i + e_j \in \operatorname{supp}(P_{N,\beta})$.
- *Quadratic derivatives:* Let $\gamma \in \Delta_M^{N-2}$. If $\gamma_i \ge 2$ for some $i$, then $\partial^\gamma P_{N,\beta} \equiv 0 \in \mathrm{S}_M^2$ because $P_{N,\beta}$ is multiaffine. Otherwise $\gamma = \mathbf{1}_I$ for a subset $I \subset [M]$ with $|I| = N - 2$. Writing $J := [M] \setminus I$ ($|J| = M - N + 2 \ge 2$),
$$
\partial^I P_{N,\beta}(w) = \sum_{\substack{a,b \in J \\ a < b}} c_I\,d_a d_b\,|y_a - y_b|^\beta\,w_a w_b,
\tag{25}
$$
where $c_I := \prod_{p<q \in I} |y_p - y_q|^\beta > 0$ (empty product $1$ when $N=2$) and $d_a := \prod_{p \in I} |y_a - y_p|^\beta > 0$. Its Hessian $H := \mathscr{H}_{\partial^I P_{N,\beta}}$ vanishes in rows and columns indexed by $I$ and on the diagonal, and satisfies $H_{ab} = c_I d_a d_b |y_a - y_b|^\beta$ for $a,b \in J$. On the codimension-$1$ hyperplane $\mathcal{V}_I := \{u \in \mathbb{R}^M : \sum_{a \in J} d_a u_a = 0\}$, setting $c_a := d_a u_a$ ($a \in J$) gives $\sum_{a \in J} c_a = 0$, so Lemma 2.1 yields
$$
u^\top H u = c_I \sum_{a,b \in J} c_a c_b |y_a - y_b|^\beta \le 0 \qquad \forall u \in \mathcal{V}_I.
\tag{26}
$$
By the Courant-Fischer min-max principle, the second largest eigenvalue of $H$ satisfies $\lambda_2(H) \le \max_{u \in \mathcal{V}_I, |u|=1} u^\top H u \le 0$, so $H$ has at most one positive eigenvalue. Since $H$ has nonnegative entries and $H \ne 0$, for every $u \in \mathbb{R}_{>0}^M$ we have $u^\top H u > 0$, and Cauchy interlacing on $\operatorname{span}\{u, v\}$ gives $(u^\top H u)(v^\top H v) - (u^\top H v)^2 \le 0$ for every $v \in \mathbb{R}^M$. Hence $t \mapsto \partial^I P_{N,\beta}(tu - v)$ has only real zeros, so $\partial^I P_{N,\beta} \in \mathrm{S}_M^2 = \mathrm{L}_M^2$.

Thus $P_{N,\beta} \in \mathrm{L}_M^N$. By [1, Theorem 2.16, Theorem 2.30, and Proposition 2.33], both $\log P_{N,\beta}$ and $P_{N,\beta}^{1/N}$ are concave on $\mathbb{R}_{>0}^M$. (Remark: in dimension $d=2$, one can also deduce $P_{N,\beta} \in \mathrm{L}_M^N$ in one step from Cauchy-Binet at $\beta = 2$ — where $P_{N,2}(w) = \det(\sum_{a=1}^M w_a v_a v_a^*) \in \mathrm{S}_M^N \subset \mathrm{L}_M^N$ with $v_a = (1, z_a, \dots, z_a^{N-1})^\top$ — combined with [1, Proposition 3.25], which states that $R_{\beta/2}$ preserves $\mathrm{L}_M^N$ for $0 \le \beta/2 \le 1$. The proof via Lemma 2.1 works in all dimensions $d \ge 1$.)

**Part 2 (Discrete-to-continuum variance bound).** Fix $w \in \mathbb{R}_{>0}^M$ and define the probability measure $\mathbb{Q}_w$ on $\binom{[M]}{N}$ by $\mathbb{Q}_w(S) := P_{N,\beta}(w)^{-1} \bigl(\prod_{a<b \in S} |y_a - y_b|^\beta\bigr) \prod_{a \in S} w_a$, with occupation variables $n_a := \mathbf{1}_{a \in S} \in \{0,1\}$. Direct differentiation gives $w_a \partial_a P / P = \mathbb{E}_{\mathbb{Q}_w}[n_a]$, $w_a w_b \partial_a \partial_b P / P = \mathbb{E}_{\mathbb{Q}_w}[n_a n_b]$ for $a \ne b$, and $\partial_a^2 P \equiv 0$ (multiaffinity). Since $n_a^2 = n_a$ implies $\operatorname{Var}(n_a) - \mathbb{E}[n_a] = -(\mathbb{E}[n_a])^2$, we obtain for all $a, b \in [M]$:
$$
w_a w_b\,\partial_a\partial_b(\log P_{N,\beta})(w) = \operatorname{Cov}_{\mathbb{Q}_w}(n_a, n_b) - \delta_{ab}\,\mathbb{E}_{\mathbb{Q}_w}[n_a].
\tag{27}
$$
By concavity of $P_{N,\beta}^{1/N}$ on $\mathbb{R}_{>0}^M$ [1, Proposition 2.33], the matrix $\nabla^2(\log P_{N,\beta}) + \frac{1}{N}(\nabla\log P_{N,\beta})(\nabla\log P_{N,\beta})^\top$ is negative semidefinite at $w$. Contracting it with $v_a := f_a w_a$ for any $f \in \mathbb{R}^M$ yields
$$
\operatorname{Var}_{\mathbb{Q}_w}\Bigl(\sum_{a=1}^M f_a n_a\Bigr) + \frac{1}{N}\Bigl(\mathbb{E}_{\mathbb{Q}_w}\Bigl[\sum_{a=1}^M f_a n_a\Bigr]\Bigr)^2 \le \mathbb{E}_{\mathbb{Q}_w}\Bigl[\sum_{a=1}^M f_a^2 n_a\Bigr].
\tag{28}
$$

We pass to the continuum in three steps.
1. *Compactly supported continuous $f$ and compactly supported $\mu_L$.* For $L > 0$ large enough that $\mu_L(A) := \int_{A \cap [-L,L]^d} e^{-W(x)}\,dx$ has $\mu_L([-L,L]^d) > 0$, note that $\mu_L$ is a finite atomless Borel measure on $K := [-L,L]^d$ (since $e^{-W} \in L^1_{\mathrm{loc}}$). Partition $K$ into $m^d$ half-open cubes $Q_1, \dots, Q_{m^d}$ of side $2L/m$ with distinct centers $y_a \in Q_a$, and let $I_+ := \{a : \mu_L(Q_a) > 0\}$. Since $\mu_L \ll dx$, $\max_a \mu_L(Q_a) \to 0$, so $|I_+| \ge N$ for all sufficiently large $m$. Setting $w_a := \mu_L(Q_a) > 0$ ($a \in I_+$) and defining $\pi_m(x) := y_a$ for $x \in Q_a$, the vanishing of $|y_a - y_b|^\beta$ on the diagonal $a = b$ ($\beta > 0$) gives the exact identity
$$
N!\,P_{N,\beta}(w) = \sum_{a_1,\dots,a_N \in I_+} \biggl(\prod_{1 \le j < k \le N} |y_{a_j} - y_{a_k}|^\beta\biggr) \prod_{j=1}^N w_{a_j}
= \int_{K^N} \biggl(\prod_{1 \le j < k \le N} |\pi_m(x_j) - \pi_m(x_k)|^\beta\biggr) d\mu_L^{\otimes N}(x).
\tag{29}
$$
Analogous identities hold for the first and second moments of $\sum_{a \in I_+} f(y_a) n_a$ and $\sum_{a \in I_+} f(y_a)^2 n_a$. For $f \in C_b(\mathbb{R}^d)$, the integrands are bounded and converge uniformly on $K^N$ as $m \to \infty$ (since $|\pi_m(x) - x| \le \sqrt{d}\,L/m \to 0$). Since $\mu_L$ is atomless and nonzero, $Z_{N,\beta}(\mu_L) > 0$, so taking $m \to \infty$ in (28) proves (24) for $\mathbb{P}_{N,\beta}^{\mu_L}$ and every $f \in C_b(\mathbb{R}^d)$.
2. *General bounded Borel $f$.* Let $\rho_1^{(L)}$ be the $1$-point intensity measure of $\mathbb{P}_{N,\beta}^{\mu_L}$, a finite Radon measure on $K$ of mass $N$. Given bounded Borel $f$, choose $f_k \in C_b(K)$ with $\|f_k\|_\infty \le \|f\|_\infty$ and $f_k \to f$ in $L^2(\rho_1^{(L)})$. By Cauchy-Schwarz,
$$
\mathbb{E}_{\mathbb{P}_{N,\beta}^{\mu_L}}\bigl[(X(f_k) - X(f))^2\bigr] \le N\,\mathbb{E}_{\mathbb{P}_{N,\beta}^{\mu_L}}\Bigl[\sum_{j=1}^N (f_k(x_j) - f(x_j))^2\Bigr] = N\int_K |f_k - f|^2\,d\rho_1^{(L)} \xrightarrow{k\to\infty} 0.
\tag{30}
$$
Thus $X(f_k) \to X(f)$ in $L^2(\mathbb{P}_{N,\beta}^{\mu_L})$ and $\mathbb{E}[\sum f_k(x_j)^2] \to \mathbb{E}[\sum f(x_j)^2]$, extending (24) to all bounded Borel $f$.
3. *Full space $L \to \infty$.* Since $\mathbf{1}_{([-L,L]^d)^N} \uparrow 1$ pointwise and $Z_{N,\beta}(W) < \infty$, monotone convergence gives $Z_{N,\beta}(\mu_L) \uparrow Z_{N,\beta}(W)$, and dominated convergence (using $|X(f)| \le N\|f\|_\infty$) passes (24) from $\mathbb{P}_{N,\beta}^{\mu_L}$ to $\mathbb{P}_{N,\beta}^W$. $\square$

### Corollary 2.3 (Universal sub-Poissonian exponential moment bounds)

*Under the hypotheses of Theorem 2.2(2), let $A \subset \mathbb{R}^d$ be any Borel set and let $\psi : \mathbb{R}^d \to [-1, 1]$ be any Borel measurable function vanishing outside $A$. Then for every $t \in \mathbb{R}$,*
$$
\log \mathbb{E}_{\mathbb{P}_{N,\beta}^W}\!\Bigl[\exp\Bigl(t\bigl(X(\psi) - \mathbb{E}_{\mathbb{P}_{N,\beta}^W}[X(\psi)]\bigr)\Bigr)\Bigr]
\le \bigl(e^{|t|} - 1 - |t|\bigr)\,\mathbb{E}_{\mathbb{P}_{N,\beta}^W}\bigl[N(A)\bigr].
\tag{31}
$$
*In particular, taking $\psi = \mathbf{1}_A$ yields for every $t \in \mathbb{R}$,*
$$
\log \mathbb{E}_{\mathbb{P}_{N,\beta}^W}\!\bigl[e^{t N(A)}\bigr] \le (e^t - 1)\,\mathbb{E}_{\mathbb{P}_{N,\beta}^W}\bigl[N(A)\bigr].
\tag{32}
$$

*Proof.* For $t \in \mathbb{R}$, define the tilted potential $W_t(x) := W(x) - t\psi(x)$. Because $e^{t\psi(x)} \in [e^{-|t|}, e^{|t|}]$, we have $e^{-W_t} \in L^1_{\mathrm{loc}}(\mathbb{R}^d)$ and $0 < Z_{N,\beta}(W_t) < \infty$, so Theorem 2.2(2) applies to $\mathbb{P}_t := \mathbb{P}_{N,\beta}^{W_t}$. Set $\Lambda(t) := \log \mathbb{E}_{\mathbb{P}_0}[\exp(t(X(\psi) - \mathbb{E}_{\mathbb{P}_0}[X(\psi)]))]$ and $m(t) := \mathbb{E}_{\mathbb{P}_t}[N(A)] \ge 0$. Since $|X(\psi)| \le N$ and $0 \le N(A) \le N$, $\Lambda$ and $m$ are $C^\infty(\mathbb{R})$ with $\Lambda(0) = \Lambda'(0) = 0$. Applying Theorem 2.2(2) under $\mathbb{P}_t$ (dropping the nonnegative $\frac{1}{N}(\mathbb{E}[\cdot])^2$ term) and $|\psi|^2 \le \mathbf{1}_A$ gives
$$
\Lambda''(t) = \operatorname{Var}_{\mathbb{P}_t}\bigl(X(\psi)\bigr) \le \mathbb{E}_{\mathbb{P}_t}\Bigl[\sum_{j=1}^N \psi(x_j)^2\Bigr] \le m(t),
\tag{33}
$$
and by Cauchy-Schwarz together with $\operatorname{Var}_{\mathbb{P}_t}(N(A)) \le m(t)$,
$$
|m'(t)| = \bigl|\operatorname{Cov}_{\mathbb{P}_t}\bigl(N(A), X(\psi)\bigr)\bigr|
\le \operatorname{Var}_{\mathbb{P}_t}\bigl(N(A)\bigr)^{1/2} \operatorname{Var}_{\mathbb{P}_t}\bigl(X(\psi)\bigr)^{1/2} \le m(t).
\tag{34}
$$
For $t \ge 0$, $\frac{d}{dt}(e^{-t} m(t)) = e^{-t}(m'(t) - m(t)) \le 0$ implies $m(t) \le e^t m(0)$; for $t \le 0$, $\frac{d}{dt}(e^t m(t)) = e^t(m'(t) + m(t)) \ge 0$ implies $m(t) \le e^{-t} m(0)$. Thus $m(t) \le e^{|t|} m(0)$ for all $t \in \mathbb{R}$. Integrating $\Lambda''(s) \le e^{|s|} m(0)$ twice from $0$ to $t$ gives (31):
$$
\Lambda(t) = \int_0^{|t|} (|t| - s)\,\Lambda''(\operatorname{sgn}(t) s)\,ds \le m(0)\int_0^{|t|} (|t| - s) e^s\,ds = (e^{|t|} - 1 - |t|)\,m(0).
\tag{35}
$$
When $\psi = \mathbf{1}_A$, we have $m'(s) = \operatorname{Var}_{\mathbb{P}_s}(N(A)) \in [0, m(s)]$, so $\frac{d}{ds}(e^{-s} m(s)) \le 0$ for all $s \in \mathbb{R}$. Thus $m(s) \le e^s m(0)$ for $s \ge 0$ and $m(s) \ge e^s m(0)$ for $s \le 0$. Integrating $\frac{d}{ds}\log\mathbb{E}_{\mathbb{P}_0}[e^{s N(A)}] = m(s)$ from $0$ to $t$ gives $\log\mathbb{E}_{\mathbb{P}_0}[e^{t N(A)}] \le (e^t - 1) m(0)$ for both $t \ge 0$ and $t \le 0$, proving (32). $\square$

### Proposition 2.4 (Sharpness at $\beta = 2$: counterexample for every $\beta > 2$)

*For every $\beta > 2$, both Lorentzianity of $P_{2,\beta}$ and the sub-Poissonian variance inequality (24) fail.*

*Proof.* Consider $N = 2$ particles on the four collinear points $y_a = (a, 0) \in \mathbb{R}^2$ ($a = 0, 1, 2, 3$) with uniform weights $w = (1, 1, 1, 1)$. The Hessian $K_{ab} = |a - b|^\beta$ commutes with the reflection $(0, 1, 2, 3) \mapsto (3, 2, 1, 0)$ and decomposes in the orthonormal basis of even vectors $\frac{1}{\sqrt{2}}(1,0,0,1), \frac{1}{\sqrt{2}}(0,1,1,0)$ and odd vectors $\frac{1}{\sqrt{2}}(1,0,0,-1), \frac{1}{\sqrt{2}}(0,1,-1,0)$ into the two $2 \times 2$ blocks
$$
K_{\mathrm{even}} = \begin{pmatrix} 3^\beta & 1 + 2^\beta \\ 1 + 2^\beta & 1 \end{pmatrix}, \qquad
K_{\mathrm{odd}} = \begin{pmatrix} -3^\beta & -(2^\beta - 1) \\ -(2^\beta - 1) & -1 \end{pmatrix}.
\tag{36}
$$
For all $\beta > 0$, $\det K_{\mathrm{even}} = 3^\beta - (1 + 2^\beta)^2 < 0$, so $K_{\mathrm{even}}$ has one positive and one negative eigenvalue. Meanwhile $\operatorname{tr} K_{\mathrm{odd}} = -(3^\beta + 1) < 0$ and $\det K_{\mathrm{odd}} = 3^\beta - (2^\beta - 1)^2$. The ratio $g(\beta) := (2^\beta - 1) 3^{-\beta/2} = (\frac{4}{3})^{\beta/2} - 3^{-\beta/2}$ satisfies $g(2) = 1$ and $g'(\beta) = \frac{1}{2}\log(\frac{4}{3})(\frac{4}{3})^{\beta/2} + \frac{1}{2}(\log 3) 3^{-\beta/2} > 0$ for all $\beta > 0$. Hence $\det K_{\mathrm{odd}} < 0$ for every $\beta > 2$, so $K$ has two positive eigenvalues and $P_{2,\beta}$ is not Lorentzian. Moreover, choosing the odd test vector $f = (1, -(2^\beta - 1), 2^\beta - 1, -1)$ gives $\mathbb{E}_{\mathbb{Q}_w}[X(f)] = 0$ by reflection symmetry and
$$
\operatorname{Var}_{\mathbb{Q}_w}\bigl(X(f)\bigr) - \mathbb{E}_{\mathbb{Q}_w}\Bigl[\sum_{j=1}^2 f(x_j)^2\Bigr]
= \frac{f^\top K f}{P_{2,\beta}(1,1,1,1)}
= \frac{2\bigl((2^\beta - 1)^2 - 3^\beta\bigr)}{P_{2,\beta}(1,1,1,1)} > 0
\tag{37}
$$
for every $\beta > 2$ (certified in `verify.py`, Check 2). Replacing the four atoms by uniform weights on disjoint disks $B(y_a, \varepsilon)$ and letting $\varepsilon \downarrow 0$ yields a continuum counterexample to (24) for every $\beta > 2$. $\square$

---

## 3. Soft-Wall Tilted H\"ormander Spectral Gap, Simultaneous Isotropic Averaging, and Soft-to-Hard Bridge ($0 < \beta \le 2$)

### Proposition 3.1 (Smooth-regularized tilted H\"ormander spectral gap on $\mathbb{C}^N$)

*Fix $N \ge 2$, $\beta \in (0, 2]$, and a radial compactly supported function $\chi \in C_c^2(\mathbb{R}^2; \mathbb{R})$. Let $t \in \mathbb{R}$ satisfy $|t|\,\|\Delta \chi\|_\infty \le \beta$, and define the tilted soft-confinement probability measure*
$$
d\mathbb{G}_t(Z) := \frac{1}{Z_t} \biggl(\prod_{1 \le j < k \le N} |z_j - z_k|^\beta\biggr) \exp\Bigl(-\sum_{j=1}^N V_t(z_j)\Bigr)\,dZ, \qquad V_t(z) := \frac{\beta}{2}|z|^2 - t\chi(|z|).
\tag{38}
$$
*Then*
$$
\operatorname{Var}_{\mathbb{G}_t}\bigl(X(\chi)\bigr) \le \frac{1}{\beta}\,\mathbb{E}_{\mathbb{G}_t}\Bigl[\sum_{j=1}^N |\nabla \chi(z_j)|^2\Bigr].
\tag{39}
$$

*Proof.* Identify $(\mathbb{R}^2)^N \cong \mathbb{C}^N$ via $z_j = x_{j,1} + \mathrm{i}x_{j,2}$, with $\partial_j := \frac{1}{2}(\partial_{x_{j,1}} - \mathrm{i}\partial_{x_{j,2}})$, $\bar\partial_j := \frac{1}{2}(\partial_{x_{j,1}} + \mathrm{i}\partial_{x_{j,2}})$, $4\partial_j\bar\partial_j = \Delta_{x_j}$, and $|\bar\partial_j F|^2 = \frac{1}{4}|\nabla_{x_j} F|^2$ for real-valued $F$. Write $V_N(Z) := \prod_{1 \le j < k \le N} (z_j - z_k)$ for the holomorphic Vandermonde polynomial of homogeneous degree $d_N := \frac{N(N-1)}{2}$.

For each $\epsilon > 0$, introduce the smooth regularized shifted weight on $\mathbb{C}^N$:
$$
\Phi_\epsilon(Z) := \sum_{j=1}^N V_t(z_j) + \frac{2-\beta}{2}\sum_{1 \le j < k \le N} \log\bigl(|z_j - z_k|^2 + \epsilon^2\bigr),
\tag{40}
$$
and the probability measure $d\mathbb{G}_{t,\epsilon}(Z) := Z_{t,\epsilon}^{-1}|V_N(Z)|^2 e^{-\Phi_\epsilon(Z)}\,dZ$. Because $0 < \beta \le 2$, we have $1 - \frac{\beta}{2} \ge 0$, so the density factor satisfies
$$
0 \le |V_N(Z)|^2 e^{-\Phi_\epsilon(Z)} = \biggl(\prod_{1 \le j < k \le N} \frac{|z_j - z_k|^2}{(|z_j - z_k|^2 + \epsilon^2)^{1-\beta/2}}\biggr) e^{-\sum_j V_t(z_j)} \uparrow |V_N(Z)|^\beta e^{-\sum_j V_t(z_j)}
\tag{41}
$$
monotonically as $\epsilon \downarrow 0$. Since $|t|\|\Delta\chi\|_\infty \le \beta$, we have $\partial_z\bar\partial_z V_t(z) = \frac{\beta}{2} - \frac{t}{4}\Delta\chi(z) \ge \frac{\beta}{4} =: a$ everywhere on $\mathbb{C}$. Moreover, for every pair $p < q$,
$$
\sum_{j,k=1}^N \bigl(\partial_j\bar\partial_k \log(|z_p - z_q|^2 + \epsilon^2)\bigr) v_j\overline{v_k}
= \frac{\epsilon^2}{(|z_p - z_q|^2 + \epsilon^2)^2}\,|v_p - v_q|^2 \ge 0 \qquad \forall v \in \mathbb{C}^N.
\tag{42}
$$
Since $2 - \beta \ge 0$, the complex Levi matrix of $\Phi_\epsilon$ satisfies $\sum_{j,k=1}^N (\bar\partial_k\partial_j \Phi_\epsilon) v_j\overline{v_k} \ge a|v|^2$ pointwise on $\mathbb{C}^N$.

Work in the weighted Hilbert space $L^2_\epsilon := L^2(\mathbb{C}^N, e^{-\Phi_\epsilon} dZ)$ with inner product $\langle \cdot, \cdot \rangle_\epsilon$ and formal adjoint $\bar\partial_j^* u := -\partial_j u + (\partial_j \Phi_\epsilon) u$. On smooth compactly supported $(0,1)$-forms $v = (v_1,\dots,v_N) \in C_c^\infty(\mathbb{C}^N; \mathbb{C}^N)$, the commutator $[\bar\partial_k, \bar\partial_j^*] = \bar\partial_k\partial_j \Phi_\epsilon$ gives
$$
\begin{aligned}
\Bigl\|\sum_{j=1}^N \bar\partial_j^* v_j\Bigr\|_\epsilon^2
&= \sum_{j,k=1}^N \langle \bar\partial_k\bar\partial_j^* v_j, v_k \rangle_\epsilon
= \sum_{j,k=1}^N \langle \bar\partial_k v_j, \bar\partial_j v_k \rangle_\epsilon + \sum_{j,k=1}^N \langle (\bar\partial_k\partial_j \Phi_\epsilon) v_j, v_k \rangle_\epsilon\\
&= \sum_{j,k=1}^N \|\bar\partial_k v_j\|_\epsilon^2 - \sum_{1 \le j < k \le N} \|\bar\partial_k v_j - \bar\partial_j v_k\|_\epsilon^2 + \sum_{j,k=1}^N \langle (\bar\partial_k\partial_j \Phi_\epsilon) v_j, v_k \rangle_\epsilon.
\end{aligned}
\tag{43}
$$
Writing $\|\bar\partial v\|_\epsilon^2 := \sum_{j<k} \|\bar\partial_k v_j - \bar\partial_j v_k\|_\epsilon^2$, we obtain the Bochner-H\"ormander estimate
$$
a\|v\|_\epsilon^2 \le \|\bar\partial^* v\|_\epsilon^2 + \|\bar\partial v\|_\epsilon^2 \qquad \forall v \in C_c^\infty(\mathbb{C}^N; \mathbb{C}^N).
\tag{44}
$$
Because $\mathbb{C}^N$ has no boundary and $\Phi_\epsilon \in C^2(\mathbb{C}^N)$ has continuous first derivatives on every compact ball (ensuring that Friedrichs mollification converges in the graph norm), multiplying any $v \in \operatorname{Dom}(\bar\partial) \cap \operatorname{Dom}(\bar\partial^*)$ by radial cutoffs $\eta(|Z|/M - 2)$ (whose gradients are $O(M^{-1})$ uniformly on $\mathbb{C}^N$) and mollifying shows that $C_c^\infty(\mathbb{C}^N; \mathbb{C}^N)$ is dense in $\operatorname{Dom}(\bar\partial) \cap \operatorname{Dom}(\bar\partial^*)$ for the graph norm, so (44) extends to all $v \in \operatorname{Dom}(\bar\partial) \cap \operatorname{Dom}(\bar\partial^*)$.

Let $f \in L^2_\epsilon$ satisfy $\bar\partial f \in L^2_\epsilon$ and $f \perp \ker\bar\partial$, and set $g := \bar\partial f$. Since $\bar\partial g = 0$ weakly, every $v \in \operatorname{Dom}(\bar\partial^*)$ decomposes orthogonally as $v = v_1 + v_2$ with $v_1 \in \ker\bar\partial_{(0,1)}$ and $v_2 \in (\ker\bar\partial_{(0,1)})^\perp \subset \ker\bar\partial^*$ (as $\operatorname{Ran}\bar\partial \subset \ker\bar\partial_{(0,1)}$), yielding $\bar\partial^* v = \bar\partial^* v_1$ and
$$
|\langle g, v \rangle_\epsilon|^2 = |\langle g, v_1 \rangle_\epsilon|^2 \le \|g\|_\epsilon^2 \|v_1\|_\epsilon^2 \le a^{-1}\|g\|_\epsilon^2 \|\bar\partial^* v_1\|_\epsilon^2 = a^{-1}\|g\|_\epsilon^2 \|\bar\partial^* v\|_\epsilon^2.
\tag{45}
$$
By the Hahn-Banach and Riesz representation theorems, there exists $u \in L^2_\epsilon$ with $\|u\|_\epsilon^2 \le a^{-1}\|g\|_\epsilon^2$ and $\langle u, \bar\partial^* v \rangle_\epsilon = \langle g, v \rangle_\epsilon$ for all $v \in \operatorname{Dom}(\bar\partial^*)$, i.e., $\bar\partial u = g = \bar\partial f$. Hence $f - u \in \ker\bar\partial$; since $f \perp \ker\bar\partial$,
$$
\|f\|_\epsilon^2 \le \|f - (f - u)\|_\epsilon^2 = \|u\|_\epsilon^2 \le a^{-1}\|\bar\partial f\|_\epsilon^2.
\tag{46}
$$

Now set $F := X(\chi) - \mathbb{E}_{\mathbb{G}_{t,\epsilon}}[X(\chi)]$ and $f := V_N F$. Because $\chi \in C_c^2$ is bounded, both $f$ and $\bar\partial f = V_N \bar\partial F$ lie in $L^2_\epsilon$. Moreover, $\Phi_\epsilon$ is invariant under coordinate permutations and simultaneous rotations $Z \mapsto e^{\mathrm{i}\theta} Z$, so the orthogonal projection $h := \Pi_{\ker\bar\partial} f \in L^2_\epsilon$ is antisymmetric and has rotational character $d_N$, i.e., $h(e^{\mathrm{i}\theta} Z) = e^{\mathrm{i}d_N \theta} h(Z)$. Since $e^{-\Phi_\epsilon}$ is locally bounded below by a positive constant, $h \in L^2_{\mathrm{loc}}(\mathbb{C}^N)$ solves $\bar\partial_j h = 0$ weakly, hence is an entire holomorphic function on $\mathbb{C}^N$ by Weyl's lemma. Its Taylor series at $0$ must consist solely of terms of homogeneous degree $d_N$, so $h$ is an antisymmetric homogeneous polynomial of degree $d_N$. Vanishing on every hyperplane $\{z_j = z_k\}$ implies that $h$ is divisible by $V_N(Z) = \prod_{j<k}(z_j - z_k)$, and comparing degrees forces $h = c V_N$ for a constant $c \in \mathbb{C}$. Taking the inner product with $V_N \in L^2_\epsilon$ gives $c \|V_N\|_\epsilon^2 = \langle f, V_N \rangle_\epsilon = Z_{t,\epsilon}\mathbb{E}_{\mathbb{G}_{t,\epsilon}}[F] = 0$, so $h = 0$ and $f \perp \ker\bar\partial$.

Applying (46) to $f = V_N F$ with $a = \frac{\beta}{4}$ and $|\bar\partial_j F|^2 = \frac{1}{4}|\nabla\chi(z_j)|^2$ gives
$$
Z_{t,\epsilon}\operatorname{Var}_{\mathbb{G}_{t,\epsilon}}\bigl(X(\chi)\bigr) = \|V_N F\|_\epsilon^2 \le \frac{4}{\beta}\|\bar\partial(V_N F)\|_\epsilon^2 = \frac{Z_{t,\epsilon}}{\beta}\,\mathbb{E}_{\mathbb{G}_{t,\epsilon}}\Bigl[\sum_{j=1}^N |\nabla\chi(z_j)|^2\Bigr].
\tag{47}
$$
Dividing by $Z_{t,\epsilon}$ and letting $\epsilon \downarrow 0$ via (41) and dominated convergence (as $X(\chi)$ and $\sum_j |\nabla\chi(z_j)|^2$ are bounded) yields (39). $\square$

### Lemma 3.2 (Simultaneous isotropic averaging for disjoint ball families, $0 < \beta \le 2$)

*Fix $N \ge 2$, $\beta \in (0, 2]$, $r \ge 1$, and centers $y_1,\dots,y_m \in \mathbb{R}^2$ such that the enlarged disks $B(y_a, 7r)$ ($1 \le a \le m$) are pairwise disjoint. Set $\Omega_a := B(y_a, 7r) \setminus B(y_a, 3r)$ and $\Omega := \bigsqcup_{a=1}^m \Omega_a$. Then*
$$
\log \mathbb{E}_{\mathbb{P}_{N,\beta}}\!\Bigl[\exp\Bigl(\frac{\beta}{4}\sum_{a=1}^m N\bigl(B(y_a, r)\bigr)^2\Bigr)\Bigr]
\le 500\beta m r^4 + \frac{1}{20}\,\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[N(\Omega)\bigr].
\tag{48}
$$

*Proof.* Fix any configuration $x = (x_1,\dots,x_N) \in (\mathbb{R}^2)^N$. Let $I_a(x) := \{j \in [N] : x_j \in B(y_a, r)\}$ and $N_a(x) := |I_a(x)|$. Because the balls $B(y_a, r)$ are pairwise disjoint, the index sets $I_1(x),\dots,I_m(x)$ are pairwise disjoint. Define a probability measure $\nu_x$ on $(\mathbb{R}^2)^N$ by leaving $x'_j := x_j$ fixed for $j \notin \bigcup_{a=1}^m I_a(x)$ and sampling $x'_j$ independently and uniformly on the annulus $A(x_j) := B(x_j, 6r) \setminus B(x_j, 4r)$ (of area $20\pi r^2$) for each $j \in \bigcup_{a=1}^m I_a(x)$.

We bound $\mathbb{E}_{\nu_x}[H_N(x')] - H_N(x)$ using Newton's shell identity (14):
1. *Moved against fixed ($j \in I_a$, $k \notin \bigcup_b I_b$):* Averaging $x'_j$ over circles of radius $\rho \in [4r, 6r]$ centered at $x_j$ gives $\mathbb{E}_{\nu_x}[g(x'_j - x_k)] \le g(x_j - x_k)$ by (14).
2. *Different balls ($j \in I_a$, $k \in I_b$, $a \ne b$):* Conditioning on $x'_k$ and averaging $x'_j$ first yields $\mathbb{E}_{x'_j}[g(x'_j - x'_k)] \le g(x_j - x'_k)$; then averaging $x'_k$ gives $\mathbb{E}_{\nu_x}[g(x'_j - x'_k)] \le g(x_j - x_k)$.
3. *Same ball ($j, k \in I_a$, $j < k$):* For every fixed $x'_k \in \mathbb{R}^2$ and every $\rho \in [4r, 6r]$, (14) gives $\frac{1}{2\pi}\int_0^{2\pi} g(x_j + \rho e^{\mathrm{i}\theta} - x'_k)\,d\theta = -\log\max(\rho, |x_j - x'_k|) \le -\log(4r)$. Meanwhile $|x_j - x_k| \le 2r$ implies $g(x_j - x_k) \ge -\log(2r)$, so
$$
\mathbb{E}_{\nu_x}\bigl[g(x'_j - x'_k)\bigr] - g(x_j - x_k) \le -\log(4r) + \log(2r) = -\log 2.
\tag{49}
$$
4. *Quadratic confinement ($j \in I_a$):* Writing $x'_j = x_j + \rho e^{\mathrm{i}\theta}$, the cross term $x_j \cdot \rho e^{\mathrm{i}\theta}$ averages to $0$ over $\theta \in [0, 2\pi]$, leaving
$$
\mathbb{E}_{\nu_x}\Bigl[\frac{1}{2}|x'_j|^2 - \frac{1}{2}|x_j|^2\Bigr] = \frac{1}{2}\cdot\frac{1}{20\pi r^2}\int_{4r}^{6r} \rho^2 \cdot 2\pi \rho\,d\rho = \frac{(6r)^2 + (4r)^2}{4} = 13 r^2.
\tag{50}
$$
Summing over all pairs and particles gives $\mathbb{E}_{\nu_x}[H_N(x')] - H_N(x) \le \sum_{a=1}^m \bigl(-(\log 2)\binom{N_a}{2} + 13 r^2 N_a\bigr)$. For $r \ge 1$ and every integer $n \ge 0$, setting $\kappa := \frac{\log 2}{2} - \frac{1}{4} > \frac{1}{11}$ and $B_{\mathrm{iso}} := \frac{\log 2}{2} + 13$, completing the square gives (certified in `verify.py`, Check 4: $\frac{B_{\mathrm{iso}}^2}{4\kappa} < 462 < 500$):
$$
\frac{\beta}{4} n^2 - \beta(\log 2)\binom{n}{2} + 13\beta r^2 n \le -\kappa\beta n^2 + \beta B_{\mathrm{iso}} r^2 n \le \frac{\beta B_{\mathrm{iso}}^2}{4\kappa} r^4 \le 500\beta r^4.
\tag{51}
$$
By Jensen's inequality on $\exp(-\beta H_N(x'))$,
$$
\exp\Bigl(\frac{\beta}{4}\sum_{a=1}^m N_a(x)^2 - \beta H_N(x)\Bigr)
\le e^{500\beta m r^4} \int_{(\mathbb{R}^2)^N} e^{-\beta H_N(x')}\,d\nu_x(x').
\tag{52}
$$
Fix any disjoint tuple $(I_1,\dots,I_m)$ of subsets of $[N]$ with $|I_a| = n_a$, and integrate (52) over the event $E(I_1,\dots,I_m) := \{x : I_a(x) = I_a \text{ for all } a = 1,\dots,m\}$. For each $j \in I_a$, $x_j \in B(y_a, r)$ and $|x'_j - x_j| \in [4r, 6r]$ force $x'_j \in \Omega_a$, and $\int_{B(y_a, r)} \frac{\mathbf{1}_{4r \le |x'_j - x_j| \le 6r}}{20\pi r^2}\,dx_j \le \frac{\pi r^2}{20\pi r^2} = \frac{1}{20}$. By Tonelli's theorem,
$$
\int_{E(I_1,\dots,I_m)} e^{\frac{\beta}{4}\sum_a n_a^2 - \beta H_N(x)}\,dx
\le e^{500\beta m r^4}\Bigl(\frac{1}{20}\Bigr)^{\sum_{a=1}^m n_a} \int_{(\mathbb{R}^2)^N} \biggl(\prod_{a=1}^m \prod_{j \in I_a} \mathbf{1}_{\Omega_a}(x'_j)\biggr) e^{-\beta H_N(x')}\,dx'.
\tag{53}
$$
Summing over all disjoint tuples $(I_1,\dots,I_m)$, the left-hand side partitions $(\mathbb{R}^2)^N$; on the right-hand side, since $\Omega_1,\dots,\Omega_m$ are pairwise disjoint, the index sets $J_a(x') := \{j \in [N] : x'_j \in \Omega_a\}$ are pairwise disjoint, and summing $(1/20)^{\sum |I_a|}$ over all $I_a \subseteq J_a(x')$ gives $\prod_{a=1}^m (1 + \frac{1}{20})^{|J_a(x')|} = (\frac{21}{20})^{N(\Omega)(x')}$. Dividing by $Z_{N,\beta}$ and applying Corollary 2.3 (32) with $t = \log(\frac{21}{20})$ (so $e^t - 1 = \frac{1}{20}$) yields (48). $\square$

### Lemma 3.3 (Soft-to-hard confinement bridge and bulk mean convergence for $0 < \beta \le 2$)

*For every $\beta \in (0, 2]$ and every $R > 0$,*
$$
\lim_{N\to\infty} \mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[N(D_R)\bigr] = R^2.
\tag{54}
$$

*Proof.* Let $\mathbb{G}_{N,\sqrt{N}}$ denote the hard-wall 2DOCP obtained by restricting $\mathbb{P}_{N,\beta}$ to $D_{\sqrt{N}}^N$ (matching the finite-volume model of [5, 6] up to spatial rescaling by $\sqrt{\pi}$). For $N \ge \max(16, 4/\beta)$ and $s \ge 0$, define the smooth radial barrier $w(z) := \phi_{\mathrm{wall}}(|z| - \sqrt{N}) \in C^3(\mathbb{R}^2)$ from (11) and the interpolating family
$$
d\mathbb{P}^{(s)}(Z) := \frac{1}{Z_N(s)} \biggl(\prod_{1 \le j < k \le N} |z_j - z_k|^\beta\biggr) \exp\Bigl(-\frac{\beta}{2}\sum_{j=1}^N |z_j|^2 - s\sum_{j=1}^N w(z_j)\Bigr)\,dZ,
\tag{55}
$$
so that $\mathbb{P}^{(0)} = \mathbb{P}_{N,\beta}$. By (12), $\Delta w(z) = \phi''_{\mathrm{wall}}(|z|-\sqrt{N}) + |z|^{-1}\phi'_{\mathrm{wall}}(|z|-\sqrt{N}) \ge 0$ everywhere on $\mathbb{R}^2$, and by (13), $|\nabla w(z)|^2 \le \frac{16}{3} w(z)$.

*Step 1 (Interpolation from $s = 0$ to $s = N^{18}$).* Fix any bounded $C^1$ $D_{R+2}$-local observable $F$ with $\|\nabla F\|_\infty := \sup_Z \max_j |\nabla_{z_j} F(Z)| < \infty$. We verify that the finite-volume Combes-Thomas framework of [6, Section 5 and Appendices A.3, B.3] (stated there for the quartic wall $\lambda\sum_{k=1}^N (|z_k|^2 - L^2)_+^4$ prior to taking $\lambda \to \infty$) applies verbatim to the barrier $s\sum_{k=1}^N w(z_k)$ at every fixed $s \ge 0$, with $a = \frac{\beta}{2}$ and $\ell_{\mathrm{D}} = (4a)^{-1/2} = (2\beta)^{-1/2}$ in our normalization:
- *Regularized shifted weight and $\varepsilon \downarrow 0$ convergence:* For $\varepsilon \in (0, 1]$ and radial nonnegative $\psi \in C_c^\infty(D_1)$ with $\int \psi = 1$, set $g_\varepsilon := g * \psi_\varepsilon$ and $\Phi^{(s),\mathrm{sh}}_\varepsilon(Z) := \frac{\beta}{2}|Z|^2 + s\sum_{k=1}^N w(z_k) + (\beta - 2)\sum_{i<j} g_\varepsilon(z_i - z_j)$, with normalized density $\propto |V_N(Z)|^2 e^{-\Phi^{(s),\mathrm{sh}}_\varepsilon(Z)}$. Since $w \ge 0$ and $g_\varepsilon \le g$, we have the uniform integrable domination $|V_N(Z)|^2 e^{-\Phi^{(s),\mathrm{sh}}_\varepsilon(Z)} \le e^{-\frac{\beta}{2}|Z|^2}\prod_{i<j}|z_i - z_j|^\beta$, so partition functions, covariances, and Dirichlet energies of bounded observables with bounded gradients converge to their $\mathbb{P}^{(s)}$-values as $\varepsilon \downarrow 0$ at fixed $s \ge 0$ by dominated convergence.
- *Levi curvature lower bound and commutation with $M$:* Because $w \in C^3(\mathbb{R}^2)$ is radial and subharmonic ($\frac{1}{4}\Delta w(z) \ge 0$), the complex Levi matrix of $\Phi^{(s),\mathrm{sh}}_\varepsilon$ acts by $(\mathbf{C}_{\Phi^{(s),\mathrm{sh}}_\varepsilon} U)_k = (\frac{\beta}{2} + \frac{s}{4}\Delta w(z_k)) U_k + \sum_{j\ne k}\omega_{kj,\varepsilon}(U_k - U_j)$, which satisfies $\mathbf{C}_{\Phi^{(s),\mathrm{sh}}_\varepsilon} \ge \frac{\beta}{2} I_N$ for every $s \ge 0$ and $\varepsilon \in (0,1]$; moreover, the diagonal wall term $\frac{s}{4}\Delta w(z_k)$ commutes identically with the diagonal Combes-Thomas multiplier $M = \operatorname{diag}(e^{\zeta(z_1)/\ell},\dots,e^{\zeta(z_N)/\ell})$ (cf. [6, Section 5.3 and Appendix A.3]).
- *Symmetries, anti-analytic signal, and vanishing collision error:* Since $w \in C^3(\mathbb{R}^2)$ is radial and locally bounded, $\Phi^{(s),\mathrm{sh}}_\varepsilon$ is invariant under permutations and simultaneous rotations $Z \mapsto e^{\mathrm{i}\theta} Z$, and $e^{-\Phi^{(s),\mathrm{sh}}_\varepsilon}$ has a strictly positive lower bound on every compact set uniformly in $\varepsilon \in (0, 1]$ at fixed $s$. Together with the Gaussian domination $|V_N|^2 e^{-\Phi^{(s),\mathrm{sh}}_\varepsilon} \le e^{-\frac{\beta}{2}|Z|^2}\prod_{i<j}|z_i - z_j|^\beta$ (which supplies tightness at infinity), every hypothesis of [6, Appendices A.3 and B.3] holds at fixed $s \ge 0$: the anti-analytic signal $H$ satisfies $\Pi_{\ker\bar\partial}(V_N H) = 0$ and $\|V_N\bar\partial H\|^2 \le Z_{N,\varepsilon}(s)\operatorname{Dir}_{\mathbb{P}^{(s)}_\varepsilon}(F)$, the Helffer-Sj\"ostrand solution $u_\varepsilon$ inherits permutation antisymmetry, and the collision error satisfies $\mathcal{B}_\varepsilon(u_\varepsilon) \to 0$ as $\varepsilon \downarrow 0$.

Applying the resulting finite-volume covariance bound (as in [6, Section 5.6, proof of Proposition 5.1], with $\ell = 2\ell_{\mathrm{D}} = \sqrt{2/\beta}$, so $\frac{1}{2(a - 1/(4\ell^2))} = \frac{4}{3\beta}$) to $(F, X(w_{M,\rho}))$, where $w_M(z) := \eta(|z|/M - 2) w(z) \in C_c^2(\mathbb{R}^2)$ vanishes on $D_{\sqrt{N}}$ and $w_{M,\rho} := w_M * \rho$ is a standard $C_c^\infty$ mollification at radius $\rho \downarrow 0$ supported outside $D_{\sqrt{N}-\rho}$, then letting $\rho \downarrow 0$ (where $X(w_{M,\rho}) \to X(w_M)$ in $L^2(\mathbb{P}^{(s)})$ and in Dirichlet energy while $\operatorname{dist}(D_{R+2}, \operatorname{supp}(w_{M,\rho})) \to \sqrt{N} - R - 2$) and finally $M \to \infty$ by dominated convergence (using $0 \le w_M \uparrow w$, $|\nabla w_M|^2 \le 2|\nabla w|^2 + 2M^{-2} w^2$, and the Gaussian confinement $e^{-\frac{\beta}{2}|Z|^2}$), gives for every $s \ge 0$ and $N > 4(R+2)^2$:
$$
\Bigl|\frac{d}{ds}\mathbb{E}_{\mathbb{P}^{(s)}}[F]\Bigr|
= \bigl|\operatorname{Cov}_{\mathbb{P}^{(s)}}[F, X(w)]\bigr|
\le \frac{4}{3\beta}\,e^{-\sqrt{\beta/2}\,(\sqrt{N} - R - 2)}\,\operatorname{Dir}_{\mathbb{P}^{(s)}}(F)^{1/2}\,\operatorname{Dir}_{\mathbb{P}^{(s)}}(X(w))^{1/2}.
\tag{56}
$$
Here $\operatorname{Dir}_{\mathbb{P}^{(s)}}(F) \le N\|\nabla F\|_\infty^2$. Moreover, $\frac{d}{ds}\mathbb{E}_{\mathbb{P}^{(s)}}[X(w)] = -\operatorname{Var}_{\mathbb{P}^{(s)}}(X(w)) \le 0$, so by (13), $w(z) \le |z|^2$, and the virial identity (16),
$$
\operatorname{Dir}_{\mathbb{P}^{(s)}}(X(w)) \le \frac{16}{3}\,\mathbb{E}_{\mathbb{P}^{(s)}}[X(w)] \le \frac{16}{3}\,\mathbb{E}_{\mathbb{P}^{(0)}}[X(w)] \le \frac{16}{3}\Bigl(\frac{N(N-1)}{2} + \frac{2N}{\beta}\Bigr) \le \frac{16}{3} N^2.
\tag{57}
$$
Integrating (56) over $s \in [0, N^{18}]$ gives
$$
\bigl|\mathbb{E}_{\mathbb{P}_{N,\beta}}[F] - \mathbb{E}_{\mathbb{P}^{(N^{18})}}[F]\bigr|
\le \frac{16}{3\beta}\,\|\nabla F\|_\infty\,N^{39/2}\,e^{-\sqrt{\beta/2}\,(\sqrt{N} - R - 2)} \xrightarrow{N\to\infty} 0.
\tag{58}
$$

*Step 2 (Comparison of $\mathbb{P}^{(N^{18})}$ with $\mathbb{G}_{N,\sqrt{N}}$).* Set $r_0 := \sqrt{N} + N^{-3}$ and $Z_N^{\mathrm{hard}}(r) := \int_{D_r^N} |V_N(z)|^\beta e^{-\frac{\beta}{2}|z|^2}\,dz$. Because $w \equiv 0$ on $D_{\sqrt{N}}$, conditioning $\mathbb{P}^{(N^{18})}$ on $D_{\sqrt{N}}^N$ yields $\mathbb{G}_{N,\sqrt{N}}$ exactly, so $\|\mathbb{P}^{(N^{18})} - \mathbb{G}_{N,\sqrt{N}}\|_{\mathrm{TV}} \le 2\,\mathbb{P}^{(N^{18})}((D_{\sqrt{N}}^N)^c)$. We split $(D_{\sqrt{N}}^N)^c$ into $D_{r_0}^N \setminus D_{\sqrt{N}}^N$ and $(D_{r_0}^N)^c$:
- *Inner shell:* Changing variables $z_j = \frac{r_0}{\sqrt{N}} y_j$ ($y \in D_{\sqrt{N}}^N$) and using $e^{-\frac{\beta}{2}(r_0/\sqrt{N})^2|y|^2} \le e^{-\frac{\beta}{2}|y|^2}$ gives
$$
\mathbb{P}^{(N^{18})}\bigl(D_{r_0}^N \setminus D_{\sqrt{N}}^N\bigr)
\le \frac{Z_N^{\mathrm{hard}}(r_0) - Z_N^{\mathrm{hard}}(\sqrt{N})}{Z_N^{\mathrm{hard}}(\sqrt{N})}
\le \Bigl(1 + N^{-7/2}\Bigr)^{2N + \beta\binom{N}{2}} - 1 = O_\beta(N^{-3/2}).
\tag{59}
$$
- *Outer tail:* On $(D_{r_0}^N)^c$, at least one particle satisfies $|z_j| - \sqrt{N} \ge N^{-3}$, so $N^{18}\sum_j w(z_j) \ge N^{18}\frac{N^{-12}}{1 + N^{-6}} \ge \frac{1}{2} N^6$. For an elementary ratio bound, note first that $|z_j - z_k|^2 \le 2(|z_j|^2 + |z_k|^2) \le 2(1+|z_j|^2)(1+|z_k|^2)$ implies
$$
Z_N(0) \le 2^{\frac{\beta}{2}\binom{N}{2}} \biggl(\pi \int_0^\infty (1+u)^{\frac{\beta}{2}(N-1)} e^{-\frac{\beta}{2} u}\,du\biggr)^N \le e^{C_1(\beta) N^2 \log N}.
\tag{60}
$$
Second, for $N \ge 16$, place $k := \lceil \sqrt{N} \rceil$ grid points along each axis in $[-\frac{5}{8}\sqrt{N}, \frac{5}{8}\sqrt{N}]^2$; since $k - 1 < \sqrt{N}$, the grid spacing exceeds $\frac{5}{4}$, and since $\frac{5\sqrt{2}}{8}\sqrt{N} + \frac{1}{4} < \sqrt{N}$ (Check 5), selecting $N$ grid points $p_1,\dots,p_N$ gives disjoint disks $B(p_j, \frac{1}{4}) \subset D_{\sqrt{N}}$ with pairwise separation at least $\frac{3}{4}$, yielding $Z_N^{\mathrm{hard}}(\sqrt{N}) \ge (\frac{\pi}{16})^N (\frac{3}{4})^{\beta\binom{N}{2}} e^{-\frac{\beta}{2} N^2} \ge e^{-C_2(\beta) N^2}$. Thus
$$
\mathbb{P}^{(N^{18})}\bigl((D_{r_0}^N)^c\bigr) \le e^{-\frac{1}{2} N^6} \frac{Z_N(0)}{Z_N^{\mathrm{hard}}(\sqrt{N})} \le e^{-\frac{1}{2} N^6 + C_3(\beta) N^2 \log N} \xrightarrow{N\to\infty} 0.
\tag{61}
$$
Combining (58), (59), and (61) gives $\lim_{N\to\infty} |\mathbb{E}_{\mathbb{P}_{N,\beta}}[F] - \mathbb{E}_{\mathbb{G}_{N,\sqrt{N}}}[F]| = 0$ for every bounded $C^1$ $D_{R+2}$-local observable $F$.

*Step 3 (Deduction of (54)).* For any $\epsilon \in (0, \frac{1}{2})$, define radial smooth cutoffs $\chi_\epsilon^-(x) := \eta(\frac{|x| - (R - \epsilon)}{\epsilon})$ and $\chi_\epsilon^+(x) := \eta(\frac{|x| - (R + \epsilon)}{\epsilon})$, so $\chi_\epsilon^- \le \mathbf{1}_{D_R} \le \chi_\epsilon^+$ and $\operatorname{supp}(\chi_\epsilon^\pm) \subset D_{R+1}$. First note that $\sup_{N \ge 16(R+1)^2} \mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_{R+1})^2] < \infty$ (from [2, Theorem 1(2)] on $[-(R+1), R+1]^2$) and likewise $\sup_{N \ge 16(R+1)^2} \mathbb{E}_{\mathbb{G}_{N,\sqrt{N}}}[N(D_{R+1})^2] < \infty$: choosing a smooth majorant $\zeta \in C_c^\infty(\mathbb{R}^2)$ with $\mathbf{1}_{D_{R+1}} \le \zeta \le \mathbf{1}_{D_{R+2}}$, if $\mathbb{E}_{\mathbb{G}_{N,\sqrt{N}}}[X(\zeta)^2]$ were unbounded, a diverging subsequence would admit a further locally converging subsequence by [6, Proposition 2.4(i) (imported DLR and stationarity results)] along which $\mathbb{E}_{\mathbb{G}_{N,\sqrt{N}}}[X(\zeta)^2]$ converges to a finite limit by [6, Proposition 2.4(iii)], a contradiction. Now let $M > 0$ and choose $\tau_M \in C^\infty(\mathbb{R})$ with $0 \le \tau_M(u) \le u$, $\tau_M(u) = u$ on $[0, M]$, $\tau_M(u) = M+1$ for $u \ge M+2$, and $|\tau'_M| \le 1$. Given any subsequence of $N$, [6, Proposition 2.4(i),(ii)] (building on [5, Theorem 3] and [6, Appendix B.9]) yields a further subsequence $N_k \to \infty$ along which $\mathbb{G}_{N_k,\sqrt{N_k}}$ converges in the local topology to a stationary infinite-volume limit point $\mathbb{P}_\infty$ of intensity $\frac{1}{\pi}$ (rescaled from intensity $1$ in [6]). Applying Steps 1-2 to the bounded $C^1$ $D_{R+1}$-local observable $F = \tau_M(X(\chi_\epsilon^\pm))$ gives $\lim_{k\to\infty} \mathbb{E}_{\mathbb{P}_{N_k,\beta}}[\tau_M(X(\chi_\epsilon^\pm))] = \lim_{k\to\infty} \mathbb{E}_{\mathbb{G}_{N_k,\sqrt{N_k}}}[\tau_M(X(\chi_\epsilon^\pm))] = \mathbb{E}_{\mathbb{P}_\infty}[\tau_M(X(\chi_\epsilon^\pm))]$. Using the uniform $L^2$ bounds above (and the finite second moment under $\mathbb{P}_\infty$ from [6, Proposition 2.4(iii)]), letting $M \to \infty$ gives $\lim_{k\to\infty}\mathbb{E}_{\mathbb{P}_{N_k,\beta}}[X(\chi_\epsilon^\pm)] = \mathbb{E}_{\mathbb{P}_\infty}[X(\chi_\epsilon^\pm)] = \int_{\mathbb{R}^2} \chi_\epsilon^\pm(x)\,\frac{dx}{\pi} = R^2 + O(R\epsilon)$. Since this limit does not depend on the subsequence, the full sequence converges:
$$
\lim_{N\to\infty} \mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[X(\chi_\epsilon^\pm)\bigr] = \int_{\mathbb{R}^2} \chi_\epsilon^\pm(x)\,\frac{dx}{\pi} = R^2 + O(R\epsilon).
\tag{62}
$$
Since $\mathbb{E}_{\mathbb{P}_{N,\beta}}[X(\chi_\epsilon^-)] \le \mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)] \le \mathbb{E}_{\mathbb{P}_{N,\beta}}[X(\chi_\epsilon^+)]$, letting $\epsilon \downarrow 0$ yields (54). $\square$

---

## 4. Proof of the JLM Upper Bound

### Theorem 4.1 (Upper bound in the moderate-deviation regime $\frac{1}{2} < \alpha \le 1$, $0 < \beta \le 2$)

*For every $\beta \in (0, 2]$, every $\alpha \in (\frac{1}{2}, 1]$, and every $R \ge 4$,*
$$
\limsup_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr)
\le 4\exp\Bigl(-\frac{\beta}{640}\,R^{2\alpha - 1}\Bigr).
\tag{63}
$$

*Proof.* Fix $R \ge 4$ and define the smooth radial cutoff $\chi_1(x) := \eta(|x| - R)$ using (6), the boundary annulus $A_1 := \{x \in \mathbb{R}^2 : R - 1 \le |x| \le R + 1\}$, and the boundary discrepancy $\psi_1(x) := \mathbf{1}_{D_R}(x) - \chi_1(x)$. Note that $|\psi_1(x)| \le \mathbf{1}_{A_1}(x)$ everywhere and $\operatorname{supp}(\nabla\chi_1) \subset A_1$. Set $m_1 := \mathbb{E}_{\mathbb{P}_{N,\beta}}[N(A_1)]$, and decompose
$$
N(D_R) - \mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)] = S_1 + B_1,
\tag{64}
$$
where $S_1 := X(\chi_1) - \mathbb{E}_{\mathbb{P}_{N,\beta}}[X(\chi_1)]$ and $B_1 := X(\psi_1) - \mathbb{E}_{\mathbb{P}_{N,\beta}}[X(\psi_1)]$.

1. *Smooth radial part $S_1$.* Set $\Lambda_1(t) := \log \mathbb{E}_{\mathbb{P}_{N,\beta}}[e^{t S_1}]$, and let $\mathbb{G}_t$ be the tilted measure (38) with $\chi = \chi_1$. By (9) and Check 1, $|\Delta \chi_1| \le M_2 + \frac{M_1}{3} < 2$ on $\mathbb{R}^2$ and $|\nabla \chi_1| \le M_1 < 1$ on $A_1$. Hence for every $|t| \le \frac{\beta}{2}$, Proposition 3.1 applies and gives
$$
\Lambda_1''(t) = \operatorname{Var}_{\mathbb{G}_t}\bigl(X(\chi_1)\bigr) \le \frac{1}{\beta}\,\mathbb{E}_{\mathbb{G}_t}\Bigl[\sum_{j=1}^N |\nabla\chi_1(x_j)|^2\Bigr] \le \frac{1}{\beta}\,\mathbb{E}_{\mathbb{G}_t}\bigl[N(A_1)\bigr].
\tag{65}
$$
By the Donsker-Varadhan variational inequality with parameter $\lambda = 1$, Jensen's inequality $\Lambda_1(t) \ge 0$, and Corollary 2.3 (32) with $t = 1$,
$$
\mathbb{E}_{\mathbb{G}_t}\bigl[N(A_1)\bigr]
\le D_{\mathrm{KL}}(\mathbb{G}_t \| \mathbb{P}_{N,\beta}) + \log\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[e^{N(A_1)}\bigr]
= t\Lambda_1'(t) - \Lambda_1(t) + \log\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[e^{N(A_1)}\bigr]
\le t\Lambda_1'(t) + (e - 1) m_1.
\tag{66}
$$
Substituting (66) into (65) yields the linear differential inequality
$$
\Lambda_1''(t) - \frac{t}{\beta}\,\Lambda_1'(t) \le \frac{e - 1}{\beta}\,m_1, \qquad |t| \le \frac{\beta}{2}.
\tag{67}
$$
For $t \in [0, \frac{\beta}{2}]$, multiplying by the integrating factor $e^{-t^2/(2\beta)} \in [e^{-\beta/8}, 1]$ gives $\frac{d}{dt}(e^{-t^2/(2\beta)}\Lambda_1'(t)) \le \frac{e-1}{\beta} m_1$; since $\Lambda_1'(0) = 0$, integrating once gives $\Lambda_1'(t) \le \frac{(e-1)e^{\beta/8}}{\beta} m_1 t$, and integrating again yields
$$
\Lambda_1(t) \le K_\beta m_1 t^2, \qquad K_\beta := \frac{(e - 1)e^{\beta/8}}{2\beta} < \frac{6}{5\beta} \qquad \Bigl(|t| \le \frac{\beta}{2}\Bigr),
\tag{68}
$$
where the case $t \in [-\frac{\beta}{2}, 0]$ follows identically by applying (67) to $u \mapsto \Lambda_1(-u)$, and $(e-1)e^{1/4}/2 < \frac{6}{5}$ is certified in `verify.py` (Check 3).

2. *Discontinuous boundary part $B_1$.* Because $|\psi_1| \le \mathbf{1}_{A_1}$, Corollary 2.3 (31) gives directly
$$
\log\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[e^{t B_1}\bigr] \le \bigl(e^{|t|} - 1 - |t|\bigr) m_1 \le m_1 t^2 \qquad (|t| \le 1),
\tag{69}
$$
using $e^u - 1 - u \le (e - 2)u^2 < u^2$ for $u \in [0, 1]$ (Check 3).

3. *Chernoff assembly.* For any $u > 0$, choosing $t = \pm \min(\frac{\beta}{2}, \frac{u}{4 K_\beta m_1})$ in (68) and $t = \pm \min(1, \frac{u}{4 m_1})$ in (69) gives via Markov's inequality and a union bound on $\{|S_1| \ge \frac{u}{2}\} \cup \{|B_1| \ge \frac{u}{2}\}$:
$$
\mathbb{P}_{N,\beta}\Bigl(\bigl|N(D_R) - \mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)]\bigr| \ge u\Bigr)
\le 2\exp\Bigl(-\min\Bigl(\frac{u^2}{16 K_\beta m_1},\,\frac{\beta u}{8}\Bigr)\Bigr)
  + 2\exp\Bigl(-\min\Bigl(\frac{u^2}{16 m_1},\,\frac{u}{4}\Bigr)\Bigr).
\tag{70}
$$
By Lemma 3.3, $\lim_{N\to\infty}\mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)] = R^2$ and $\lim_{N\to\infty} m_1 = \lim_{N\to\infty}(\mathbb{E}[N(D_{R+1})] - \mathbb{E}[N(D_{R-1})]) = 4R$ (as $\partial D_{R+1}$ has Lebesgue measure zero). Hence for all sufficiently large $N$, $|\mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_R)] - R^2| \le \frac{1}{2} R^\alpha$ and $m_1 \le 5R$, so $\{|\nu_N(R)| \ge R^\alpha\} \subseteq \{|N(D_R) - \mathbb{E}[N(D_R)]| \ge \frac{1}{2} R^\alpha\}$. Setting $u = \frac{1}{2} R^\alpha$ in (70), using $K_\beta < \frac{6}{5\beta}$, $m_1 \le 5R$, $\beta \in (0, 2]$, and $R^\alpha \ge R^{2\alpha - 1}$ for $\alpha \le 1$, each of the four exponent branches is bounded below by $\frac{\beta}{640} R^{2\alpha - 1}$ (Check 3). Taking $\limsup_{N\to\infty}$ proves (63). $\square$

### Theorem 4.2 (Upper bound in the intermediate regime $1 < \alpha \le 2$, $0 < \beta \le 2$)

*For every $\beta \in (0, 2]$ and every $\alpha \in (1, 2]$, there exist constants $c_2(\beta) > 0$ and $R_2(\alpha) \ge 50$ such that for all $R \ge R_2(\alpha)$,*
$$
\limsup_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr)
\le 2\exp\bigl(-c_2(\beta)\,R^{3\alpha - 2}\bigr).
\tag{71}
$$

*Proof.* Set $\delta := \frac{1}{50} R^{\alpha - 1}$ for $1 < \alpha < 2$ and $\delta := \frac{1}{50} R$ for $\alpha = 2$, and choose $R \ge R_2(\alpha)$ large enough that $\delta \ge 1$ (specifically $R_2(\alpha) = 50^{1/(\alpha-1)}$ for $\alpha < 2$ and $R_2(2) = 50$). Note that $1 \le \delta \le \frac{R}{50}$ in all cases. Define the smooth radial sandwich cutoffs
$$
\chi_\delta^+(x) := \eta\Bigl(\frac{|x| - (R + \delta)}{\delta}\Bigr), \qquad
\chi_\delta^-(x) := \eta\Bigl(\frac{|x| - (R - \delta)}{\delta}\Bigr),
\tag{72}
$$
so that $\mathbf{1}_{D_{R-2\delta}} \le \chi_\delta^- \le \mathbf{1}_{D_R} \le \chi_\delta^+ \le \mathbf{1}_{D_{R+2\delta}}$. Their gradients are supported in $A^+ := \{R \le |x| \le R + 2\delta\}$ and $A^- := \{R - 2\delta \le |x| \le R\}$ respectively.

1. *Bias control.* By Lemma 3.3, $\lim_{N\to\infty}\mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_{R+2\delta})] = (R + 2\delta)^2$ and $\lim_{N\to\infty}\mathbb{E}_{\mathbb{P}_{N,\beta}}[N(D_{R-2\delta})] = (R - 2\delta)^2$. Since $\delta \le \frac{1}{50} R$ and $R\delta = \frac{1}{50} R^\alpha$,
$$
(R + 2\delta)^2 - R^2 = 4 R\delta + 4\delta^2 \le \frac{51}{625}\,R^\alpha < \frac{1}{2} R^\alpha, \qquad
R^2 - (R - 2\delta)^2 = 4 R\delta - 4\delta^2 \le \frac{49}{625}\,R^\alpha < \frac{1}{2} R^\alpha
\tag{73}
$$
(Check 4). Therefore, for all sufficiently large $N$, $\mathbb{E}[X(\chi_\delta^+)] \le R^2 + \frac{1}{2} R^\alpha$ and $\mathbb{E}[X(\chi_\delta^-)] \ge R^2 - \frac{1}{2} R^\alpha$, whence
$$
\bigl\{\nu_N(R) \ge R^\alpha\bigr\} \subseteq \Bigl\{X(\chi_\delta^+) - \mathbb{E}[X(\chi_\delta^+)] \ge \frac{1}{2} R^\alpha\Bigr\}, \qquad
\bigl\{\nu_N(R) \le -R^\alpha\bigr\} \subseteq \Bigl\{X(\chi_\delta^-) - \mathbb{E}[X(\chi_\delta^-)] \le -\frac{1}{2} R^\alpha\Bigr\}.
\tag{74}
$$

2. *Exponential moment of $N(A^\pm)$ at scale $\lambda = \beta\delta^2$.* Set $q := \lceil \frac{2\pi R}{67\delta} \rceil$, $N_c := 67 q$, and place $N_c$ equally spaced centers $y_k = R e^{2\pi\mathrm{i} k / N_c}$ ($0 \le k < N_c$) on the circle $|y| = R$. Let $r := 3\delta$. Because the arc spacing satisfies $s_{\mathrm{step}} = \frac{2\pi R}{N_c} \le \delta$, every point in $A^\pm \subset \{R - 2\delta \le |x| \le R + 2\delta\}$ lies within distance $\sqrt{(2\delta)^2 + (\delta/2)^2} = \frac{\sqrt{17}}{2}\delta < 3\delta = r$ of the nearest center $y_k$, so $A^\pm \subset \bigcup_{k=0}^{N_c - 1} B(y_k, r)$. Partition the centers into $M_0 := 67$ residue classes $\mathcal{F}_\ell := \{B(y_{67 j + \ell}, r) : 0 \le j < q\}$ ($0 \le \ell < 67$). Since $x := \frac{2\pi R}{67\delta} \ge \frac{100\pi}{67} > 4$, we have $q \ge 5$ and $q < x + 1 \le \frac{5}{4} x$, so within each family $\mathcal{F}_\ell$ any two distinct centers are separated by chord distance at least
$$
2R\sin\Bigl(\frac{\pi}{q}\Bigr) = \frac{2\pi R}{q}\cdot\frac{\sin(\pi/q)}{\pi/q} \ge \frac{268}{5}\delta \cdot \frac{\sin(\pi/5)}{\pi/5} > 50\delta > 42\delta = 14 r
\tag{75}
$$
(Check 4). Consequently the enlarged disks $B(y, 7r)$ ($B(y, r) \in \mathcal{F}_\ell$) are pairwise disjoint for each $\ell$. Setting $\Omega_\ell := \bigsqcup_{B(y,r) \in \mathcal{F}_\ell} (B(y, 7r) \setminus B(y, 3r)) \subset D_{R+21\delta} \setminus D_{R-21\delta}$, H\"older's inequality over the $67$ families, the AM-GM bound $67\beta\delta^2 N(B) \le \frac{\beta}{4} N(B)^2 + 67^2 \beta\delta^4$, and Lemma 3.2 give
$$
\begin{aligned}
\log\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[e^{\beta\delta^2 N(A^\pm)}\bigr]
&\le \frac{1}{67}\sum_{\ell=0}^{66} \log\mathbb{E}_{\mathbb{P}_{N,\beta}}\Bigl[\exp\Bigl(67\beta\delta^2\sum_{B \in \mathcal{F}_\ell} N(B)\Bigr)\Bigr]\\
&\le q\bigl(67^2\beta\delta^4 + 500\beta(3\delta)^4\bigr) + \frac{1}{20}\,\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[N(D_{R+21\delta} \setminus D_{R-21\delta})\bigr].
\end{aligned}
\tag{76}
$$
Since $q \le \frac{5}{4}\cdot\frac{2\pi R}{67\delta} < \frac{R}{8\delta}$ and $\lim_{N\to\infty}\mathbb{E}[N(D_{R+21\delta} \setminus D_{R-21\delta})] = (R+21\delta)^2 - (R-21\delta)^2 = 84 R\delta \le 84 R\delta^3$ (Lemma 3.3, using $\delta \ge 1$), for all sufficiently large $N$ we obtain
$$
\log\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[e^{\beta\delta^2 N(A^\pm)}\bigr] \le C_1(\beta)\,R\delta^3, \qquad C_1(\beta) := 5624\beta + 5.
\tag{77}
$$

3. *Tilted H\"ormander-Gr\"onwall estimate.* Set $\Lambda_\pm(t) := \log\mathbb{E}_{\mathbb{P}_{N,\beta}}[\exp(t(X(\chi_\delta^\pm) - \mathbb{E}[X(\chi_\delta^\pm)]))]$. By (9) and Check 1, $|\nabla \chi_\delta^\pm| \le \frac{1}{\delta}\mathbf{1}_{A^\pm}$ and $|\Delta \chi_\delta^\pm| \le \frac{1}{\delta^2}(M_2 + \frac{M_1}{48}) < \frac{2}{\delta^2}$. Hence Proposition 3.1 applies for all $|t| \le \frac{\beta}{2}\delta^2$:
$$
\Lambda_\pm''(t) \le \frac{1}{\beta\delta^2}\,\mathbb{E}_{\mathbb{G}_t^\pm}\bigl[N(A^\pm)\bigr].
\tag{78}
$$
Applying Donsker-Varadhan with $\lambda = \beta\delta^2$, Jensen ($\Lambda_\pm \ge 0$), and (77) gives
$$
\Lambda_\pm''(t) - \frac{t}{\beta^2\delta^4}\Lambda_\pm'(t) \le \frac{C_1(\beta)}{\beta^2}\,\frac{R}{\delta}, \qquad |t| \le \frac{\beta}{2}\delta^2.
\tag{79}
$$
Multiplying by the integrating factor $\exp(-\frac{t^2}{2\beta^2\delta^4}) \in [e^{-1/8}, 1]$ (with $e^{1/8} < \frac{6}{5}$, Check 4) and integrating twice from $0$ to $|t|$ yields
$$
\Lambda_\pm(t) \le \frac{3 C_1(\beta)}{5\beta^2}\,\frac{R}{\delta}\,t^2, \qquad |t| \le \frac{\beta}{2}\delta^2.
\tag{80}
$$
Applying Chernoff's bound to (74) at $t = \pm \min\bigl(\frac{\beta}{2}\delta^2,\, \frac{5\beta^2 R^\alpha \delta}{12 C_1(\beta) R}\bigr)$ and noting that both $\delta^2 R^\alpha$ and $\frac{R^{2\alpha}\delta}{R}$ equal a constant multiple of $R^{3\alpha - 2}$ (with $\delta = \frac{1}{50}R^{\alpha-1}$ for $\alpha < 2$ and $\delta = \frac{1}{50} R$ for $\alpha = 2$, Check 7) gives (71) with $c_2(\beta) := \min\bigl(\frac{\beta}{20000},\, \frac{\beta^2}{480 C_1(\beta)}\bigr) > 0$. $\square$

### Theorem 4.3 (Upper bound in the overcrowding regime $\alpha > 2$, all $\beta > 0$)

*For every $\beta > 0$ and every $\alpha > 2$, there exist $c_3(\beta) > 0$ and $R_3(\beta, \alpha) > 1$ such that for all $R \ge R_3(\beta, \alpha)$,*
$$
\limsup_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr) \le \exp\bigl(-c_3(\beta)\,R^{2\alpha}\bigr).
\tag{81}
$$
*When $0 < \beta \le 2$, one may take $c_3(\beta) = \frac{\beta}{8}$ via Lemma 3.2 directly.*

*Proof.* Since $N(D_R) \ge 0$, $\alpha > 2$, and $R > 1$, we have $\nu_N(R) = N(D_R) - R^2 \ge -R^2 > -R^\alpha$, so $\{|\nu_N(R)| \ge R^\alpha\} = \{N(D_R) \ge R^2 + R^\alpha\}$.
- *Self-contained proof for $0 < \beta \le 2$:* Applying Lemma 3.2 with a single ball $B(0, R)$ ($m = 1$, $y_1 = 0$, $r = R$) and Lemma 3.3 ($\lim_{N\to\infty}\mathbb{E}[N(D_{7R} \setminus D_{3R})] = 40 R^2$) gives $\limsup_{N\to\infty}\log\mathbb{E}_{\mathbb{P}_{N,\beta}}[\exp(\frac{\beta}{4} N(D_R)^2)] \le 500\beta R^4 + 2 R^2$. Markov's inequality yields $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(N(D_R) \ge R^2 + R^\alpha) \le \exp(-\frac{\beta}{4} R^{2\alpha} + 500\beta R^4 + 2 R^2) \le \exp(-\frac{\beta}{8} R^{2\alpha})$ for all sufficiently large $R$ (since $2\alpha > 4$, Check 7).
- *General $\beta > 0$:* Enclosing $D_R$ in the square $Q_R := [-R, R]^2$ (of side length $2R$ and area $4 R^2$), on $\{N(D_R) \ge R^2 + R^\alpha\}$ we have $D := N(Q_R) - \frac{4}{\pi} R^2 \ge R^\alpha - (\frac{4}{\pi} - 1) R^2 \ge \frac{1}{2} R^\alpha$ for large $R$. By Armstrong-Serfaty [2, Theorem 1(2)] (applied to $Q_R$ of side length $2R$ in the bulk of $D_{\sqrt{N}}$, where the thermal equilibrium density $\mu_{\theta,N}'$ agrees with $\frac{1}{\pi}$ up to $O(N^{-2})$ by [3, Eq. (2.8)]), $\log\mathbb{E}_{\mathbb{P}_{N,\beta}}[\exp(\frac{\beta}{C} D^2 \min(1, |D|/(4 R^2)))] \le 4 C\beta\chi(\beta) R^2$ uniformly for large $N$. Since $|D|/(4 R^2) \ge \frac{1}{8} R^{\alpha - 2} \ge 1$ for large $R$, Markov's inequality yields $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \exp(-\frac{\beta}{4C} R^{2\alpha} + 4 C\beta\chi(\beta) R^2) \le \exp(-\frac{\beta}{8C} R^{2\alpha})$ for large $R$. (Alternatively, [4, Theorem 1] yields the sharper rate $\exp(-(\frac{\beta}{4} - o(1)) R^{2\alpha}\log R)$ directly on $D_R$.) $\square$

---

## 5. Proof of the JLM Lower Bound

### Lemma 5.1 (KL data-processing lower bound and pushforward symmetrization)

*Let $\mathbb{P}$ and $\mu$ be probability measures on a measurable space $(\Omega, \mathcal{F})$ with $\mu \ll \mathbb{P}$, and let $E \in \mathcal{F}$ satisfy $\mu(E) > 0$. Then*
$$
\log \mathbb{P}(E) \ge \log \mu(E) - \frac{D_{\mathrm{KL}}(\mu \| \mathbb{P}) + e^{-1}}{\mu(E)}.
\tag{82}
$$
*Moreover, if $T_+, T_- : (\mathbb{R}^2)^N \to (\mathbb{R}^2)^N$ are $C^1$ diffeomorphisms and $\mu_\pm := (T_\pm)_\# \mathbb{P}_{N,\beta}$, then*
$$
0 \le D_{\mathrm{KL}}(\mu_+ \| \mathbb{P}_{N,\beta})
\le D_{\mathrm{KL}}(\mu_+ \| \mathbb{P}_{N,\beta}) + D_{\mathrm{KL}}(\mu_- \| \mathbb{P}_{N,\beta}).
\tag{83}
$$

*Proof.* Let $f := \frac{d\mu}{d\mathbb{P}}$. By Jensen's inequality on the probability measure $\mathbf{1}_E \frac{d\mu}{\mu(E)}$ applied to $-\log f$,
$$
\log\frac{\mathbb{P}(E)}{\mu(E)} = \log\int_E f^{-1}\,\frac{d\mu}{\mu(E)} \ge -\frac{1}{\mu(E)}\int_E f\log f\,d\mathbb{P}.
\tag{84}
$$
Since $u \log u \ge -e^{-1}$ for all $u \ge 0$ (Check 6), $\int_{E^c} f\log f\,d\mathbb{P} \ge -e^{-1}\mathbb{P}(E^c) \ge -e^{-1}$, so $\int_E f\log f\,d\mathbb{P} = D_{\mathrm{KL}}(\mu \| \mathbb{P}) - \int_{E^c} f\log f\,d\mathbb{P} \le D_{\mathrm{KL}}(\mu \| \mathbb{P}) + e^{-1}$, proving (82). Inequality (83) follows directly from $D_{\mathrm{KL}}(\mu_\pm \| \mathbb{P}_{N,\beta}) \ge 0$. $\square$

### Theorem 5.2 (Symmetrized radial pushforward lower bound for $\frac{1}{2} < \alpha < 2$)

1. *For every $\beta \in (0, 2]$ and every $\alpha \in (\frac{1}{2}, 2)$, there exist constants $C_4(\beta, \alpha) > 0$ and $R_4(\beta, \alpha) > 0$ such that for all $R \ge R_4(\beta, \alpha)$,*
$$
\liminf_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr) \ge \exp\bigl(-C_4(\beta,\alpha)\,R^{\varphi(\alpha)}\bigr).
\tag{85}
$$
2. *For every $\beta > 0$ and every $\alpha \in (1, 2)$, (85) holds unconditionally with $R^{\varphi(\alpha)} = R^{3\alpha - 2}$; for every $\beta > 0$ at $\alpha = 1$, there exist $C_4'(\beta) > 0$ and $R_4'(\beta) > 0$ such that for all $R \ge R_4'(\beta)$,*
$$
\liminf_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R\bigr) \ge \exp\bigl(-C_4'(\beta)\,R(\log R)^6\bigr).
\tag{86}
$$

*Proof.* Fix $\beta > 0$, $\alpha \in (\frac{1}{2}, 2)$, and a smooth radial bump $\varphi_0 \in C_c^\infty((-2, 2))$ with $0 \le \varphi_0 \le 1$ and $\varphi_0(s) = 1$ for $s \in [-\frac{1}{2}, \frac{1}{2}]$. Choose the radial shift $\delta$ and annulus half-width $W$ as follows:
- *Case A ($\beta \in (0, 2]$, $\frac{1}{2} < \alpha < 1$):* $\delta := R^{\alpha - 1}$ and $W := 1$.
- *Case B ($\beta \in (0, 2]$, $\alpha = 1$):* $\delta := 1$ and $W := M_0$, where $M_0 = M_0(\beta) \ge \max(10, R_\beta, 4\|\varphi_0'\|_\infty)$ is chosen sufficiently large to satisfy the $C^1$ and $C^2$ smallness conditions of [3, Proposition 4.2] below.
- *Case C ($\beta > 0$, $1 < \alpha < 2$):* $\delta := R^{\alpha - 1}$ and $W := M_0 \delta$ with $M_0 = M_0(\beta)$ as above.
- *Case D ($\beta > 2$, $\alpha = 1$):* $\delta := (\log R)^2$ and $W := M_0 \delta$ with $M_0 = M_0(\beta)$ as above.

Take $R$ large enough that $\delta/W \le \frac{1}{2}$, $\frac{\delta}{W}\|\varphi_0'\|_\infty \le \frac{1}{4}$, and $4W \le \frac{R}{4}$, and let $N \ge 16 R^2$. Define $\phi(r) := \delta\,\varphi_0\bigl(\frac{r - R}{W}\bigr)$, $\psi(x) := -\phi(|x|)\frac{x}{|x|}$, and the radial $C^\infty$ diffeomorphisms
$$
T_\pm(x) := x \pm \psi(x) = s_\pm(|x|)\,\frac{x}{|x|}, \qquad s_\pm(r) := r \mp \phi(r).
\tag{87}
$$
Since $|\phi'(r)| \le \frac{1}{4}$, $s'_\pm(r) \in [\frac{3}{4}, \frac{5}{4}]$, so $T_\pm$ are global diffeomorphisms coinciding with the identity outside $A := \{R - 2W \le |x| \le R + 2W\} \subset D_{\sqrt{N}/2}$. Because $\frac{\delta}{W} \in (0, \frac{1}{2}]$, we have $\phi(R + \delta) = \delta$, hence $s_+(R + \delta) = R$ and $T_+(D_{R+\delta}) = D_R$. Thus the pre-image event $E_{\mathrm{pre}} := \{N(D_{R+\delta}) \ge R^2 + R^\alpha\}$ satisfies $T_+(E_{\mathrm{pre}}) \subseteq \{\nu_N(R) \ge R^\alpha\} \subseteq \{|\nu_N(R)| \ge R^\alpha\}$, so $\mu_+(|\nu_N(R)| \ge R^\alpha) \ge \mathbb{P}_{N,\beta}(E_{\mathrm{pre}})$, where $\mu_\pm := (T_\pm)_\#\mathbb{P}_{N,\beta}$.

*Step 1 (Pre-image probability $\liminf_{N\to\infty}\mathbb{P}_{N,\beta}(E_{\mathrm{pre}}) \ge \frac{1}{2}$).* Notice $(R + \delta)^2 - (R^2 + R^\alpha) = 2 R\delta + \delta^2 - R^\alpha$.
- In Cases A and B ($0 < \beta \le 2$, $\frac{1}{2} < \alpha \le 1$), $2R\delta + \delta^2 - R^\alpha \ge R^\alpha$, so $E_{\mathrm{pre}}^c \subseteq \{|\nu_N(R+\delta)| \ge R^\alpha\}$. By Theorem 4.1, $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(E_{\mathrm{pre}}^c) \le 4\exp(-\frac{\beta}{640}(R+\delta)^{2\alpha-1}) \le \frac{1}{2}$ for large $R$.
- In Cases C and D ($\beta > 0$, $1 < \alpha < 2$ or $\alpha = 1$ with $\delta = (\log R)^2$), tile $D_{R+\delta}$ from the inside by a Whitney decomposition $U_{\mathrm{sq}} = \bigsqcup_{q \in \mathcal{Q}} q \subset D_{R+\delta}$ of axis-aligned dyadic squares of side lengths $\ell_k = 2^k s_0 \in [s_0, R]$ with finest scale $s_0 := \frac{1}{10}\delta$ (so $s_0 \ge R_\beta$ for large $R$, with $R_\beta$ as in [2, Theorem 1]). Every point of $D_{R + \delta - \sqrt{2} s_0} \supset D_{R + \frac{4}{5}\delta}$ lies in $U_{\mathrm{sq}}$, giving
$$
\frac{|U_{\mathrm{sq}}|}{\pi} \ge \Bigl(R + \frac{4}{5}\delta\Bigr)^2 = R^2 + \frac{8}{5} R\delta + \frac{16}{25}\delta^2.
\tag{88}
$$
At each dyadic scale $\ell_k$, there are $O(R/\ell_k)$ squares in $\mathcal{Q}$, and [2, Theorem 1(2)] gives $\|N(q) - \mu_{\theta,N}'(q)\|_{L^2(\mathbb{P}_{N,\beta})} \le C_\beta \ell_k$ uniformly for large $N$, where $|\mu_{\theta,N}' - \frac{1}{\pi}| \le C_\beta N^{-2}$ on $D_{\sqrt{N}/2}$. By Minkowski's inequality,
$$
\limsup_{N\to\infty}\Bigl\|N(U_{\mathrm{sq}}) - \frac{|U_{\mathrm{sq}}|}{\pi}\Bigr\|_{L^2(\mathbb{P}_{N,\beta})}
\le \sum_{k : s_0 \le \ell_k \le R} O\Bigl(\frac{R}{\ell_k}\Bigr) C_\beta \ell_k
\le C'_\beta R \log\Bigl(\frac{R}{s_0}\Bigr).
\tag{89}
$$
In both Case C ($R\delta = R^\alpha \gg R\log R$) and Case D ($R\delta = R(\log R)^2 \gg R\log R$), we have $\frac{8}{5} R\delta - R^\alpha \ge \frac{1}{2} R\delta \gg C'_\beta R\log(R/s_0)$ for large $R$, so Chebyshev's inequality yields $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(E_{\mathrm{pre}}^c) \le \frac{1}{2}$.

*Step 2 (Exact thermal splitting and decomposition of the symmetrized KL divergence).* Let $\mu_{\theta,N}'$ be the blown-up thermal equilibrium density of [2, Section 2], which is $C^\infty(\mathbb{R}^2)$, radially symmetric (by uniqueness of the minimizer for radial confinement), of total mass $N$, and satisfies $\|\mu_{\theta,N}' - \frac{1}{\pi}\|_{C^2(D_{\sqrt{N}/2})} \le C_\beta N^{-2}$ by [3, Eq. (2.8)] (choosing $m$ sufficiently large for quadratic $V$, where every iterative term $f_k \equiv \frac{1}{\pi}$). By the exact thermal splitting formula [2, Lemma 2.1],
$$
d\mathbb{P}_{N,\beta}(x) = \frac{1}{N^N \mathsf{K}(\mu_{\theta,N}')} \exp\bigl(-\beta \mathcal{F}_N(x, \mu_{\theta,N}')\bigr) \prod_{j=1}^N \mu_{\theta,N}'(x_j)\,dx_j,
\tag{90}
$$
where $\mathcal{F}_N(x, \mu) := \frac{1}{2}\iint_{\triangle^c} g(u - v)\,d(\sum_j \delta_{x_j} - \mu)(u)\,d(\sum_j \delta_{x_j} - \mu)(v)$. Writing $\mu_\pm^{\mathrm{th}} := (T_\pm)_\# \mu_{\theta,N}'$ and $\rho_\pm := \mu_\pm^{\mathrm{th}} - \mu_{\theta,N}'$ (supported in $A$ with $\int_A \rho_\pm = 0$), we compute
$$
\begin{aligned}
D_{\mathrm{KL}}(\mu_+ \| \mathbb{P}_{N,\beta}) + D_{\mathrm{KL}}(\mu_- \| \mathbb{P}_{N,\beta})
&= \beta\,\mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[\mathcal{F}_N(T_+ x, \mu_{\theta,N}') + \mathcal{F}_N(T_- x, \mu_{\theta,N}') - 2\mathcal{F}_N(x, \mu_{\theta,N}')\bigr]\\
&\quad - \mathbb{E}_{\mathbb{P}_{N,\beta}}\Bigl[\sum_{j=1}^N \log\Bigl(\frac{\mu_{\theta,N}'(T_+(x_j))\,\mu_{\theta,N}'(T_-(x_j))}{\mu_{\theta,N}'(x_j)^2}\,\det DT_+(x_j)\,\det DT_-(x_j)\Bigr)\Bigr].
\end{aligned}
\tag{91}
$$
We split $\mathcal{F}_N(T_\pm x, \mu_{\theta,N}') - \mathcal{F}_N(x, \mu_{\theta,N}')$ by adding and subtracting $\mathcal{F}_N(T_\pm x, \mu_\pm^{\mathrm{th}})$:
$$
\begin{aligned}
\mathcal{F}_N(T_\pm x, \mu_{\theta,N}') - \mathcal{F}_N(x, \mu_{\theta,N}')
&= \bigl(\mathcal{F}_N(T_\pm x, \mu_\pm^{\mathrm{th}}) - \mathcal{F}_N(x, \mu_{\theta,N}')\bigr)
 + \frac{1}{2}\iint g(u - v)\,\rho_\pm(u)\,\rho_\pm(v)\,du\,dv\\
&\quad + \int_{\mathbb{R}^2} V_\pm\bigl(T_\pm(u)\bigr)\,d\Delta_N^{\mathrm{th}}(u),
\end{aligned}
\tag{92}
$$
where $\Delta_N^{\mathrm{th}} := \sum_{j=1}^N \delta_{x_j} - \mu_{\theta,N}'$ and $V_\pm(y) := \int_A g(y - v)\,\rho_\pm(v)\,dv$. We bound each of the four resulting contributions in (91)-(92) as $N \to \infty$:

1. *Jacobian and thermal-density ratio:* On $A$, $\det DT_\pm(u) = (1 \mp \frac{\phi(r)}{r})(1 \mp \phi'(r))$, so
$$
\det DT_+(u)\,\det DT_-(u) = \Bigl(1 - \frac{\phi(r)^2}{r^2}\Bigr)\bigl(1 - \phi'(r)^2\bigr) \ge \Bigl(1 - \frac{\delta^2}{(R-2W)^2}\Bigr)\Bigl(1 - \frac{C\delta^2}{W^2}\Bigr).
\tag{93}
$$
Using $-\log(1-x) \le 2x$ on $[0, \frac{1}{2}]$ (Check 6), $|\log(\mu_{\theta,N}'(T_\pm(u))/\mu_{\theta,N}'(u))| \le C_\beta N^{-2}$ on $A$, and $\mathbb{E}[N(A)] \le C_\beta R W$ (for large $N$: by Lemma 3.3 in Case A where $W=1$, and by covering $A$ with $O(R/W)$ squares of side $4W \ge R_\beta$ via [2, Theorem 1(2)] in Cases B-D), the second line of (91) is bounded above by $C_\beta \frac{R\delta^2}{W} + O_{\beta,R}(N^{-2}) \le C_\beta R W\delta^2 + O_{\beta,R}(N^{-2})$.

2. *Transported renormalized energy:* Define $\Xi(t) := \mathcal{F}_N^{U_{2W}}(\Phi_t(x), (\Phi_t)_\# \mu_{\theta,N}') + C_0 \# I_{U_{2W}}$ for $\Phi_t := \mathrm{id} + t\psi$ ($t \in [-1, 1]$) on the $2W$-neighborhood $U_{2W} := \{R - 4W \le |x| \le R + 4W\}$ of $\operatorname{supp}(D\psi) \subset A$. By Taylor's theorem with remainder,
$$
\mathcal{F}_N(T_+ x, \mu_+^{\mathrm{th}}) + \mathcal{F}_N(T_- x, \mu_-^{\mathrm{th}}) - 2\mathcal{F}_N(x, \mu_{\theta,N}')
= \int_{-1}^{1} (1 - |t|)\,\Xi''(t)\,dt.
\tag{94}
$$
Notice $|\psi|_{L^\infty} \le \delta$, $|\psi|_{C^1} \le C\frac{\delta}{W}$, $|\psi|_{C^2} \le C\frac{\delta}{W^2}$, $|\psi|_{C^3} \le C\frac{\delta}{W^3}$. In Case A ($\delta = R^{\alpha-1} \to 0$, $W=1$), $|\psi|_{C^1}$ and $|\psi|_{C^2}\log(2W)$ tend to $0$ as $R\to\infty$; in Cases B-D ($W = M_0 \delta$), $|\psi|_{C^1} \le C M_0^{-1}$ and $|\psi|_{C^2}\log(2W) \le C M_0^{-2}\delta^{-1}\log(2 M_0\delta)$ are arbitrarily small for $M_0(\beta)$ large enough. Thus Serfaty [3, Proposition 4.2 and Remark 4.3] applies verbatim (in microscopic coordinates with smooth density $\frac{1}{N}\mu_{\theta,N}'$ and neighborhood width $2W$) and gives, uniformly in $|t| \le 1$,
$$
|\Xi''(t)| \le C\Bigl(\frac{\delta^2}{W^2}\log(2W) + \frac{\delta^2}{W^3}(\log(2W))^2\Bigr)\Xi(0) \le C'\frac{\delta^2(1 + \log(2W))}{W^2}\,\Xi(0).
\tag{95}
$$
Covering $U_{2W}$ by $O(R/L_0)$ squares of side $L_0 := \max(2 R_\beta, 8W)$ and applying [2, Theorem 1(1)] (equivalently [3, Proposition 3.7(1)]) together with Jensen's inequality on each square yields $\mathbb{E}_{\mathbb{P}_{N,\beta}}[\Xi(0)] \le C_\beta R L_0 \le C'_\beta R \max(R_\beta, W)$. Hence
$$
\limsup_{N\to\infty} \mathbb{E}_{\mathbb{P}_{N,\beta}}\bigl[|\Xi(1) + \Xi(-1) - 2\Xi(0)|\bigr]
\le C''_\beta \frac{R\delta^2(1 + \log(2W))\max(R_\beta, W)}{W^2}
\le C'''_\beta R W \delta^2,
\tag{96}
$$
where the final inequality holds since $W = 1$ in Case A and $W = M_0\delta \ge 10$ in Cases B-D (so $(1+\log(2W))/W \le C W$).

3. *Radial background Coulomb self-energy:* Because $\mu_{\theta,N}'$ and $T_\pm$ are radial, $\rho_\pm = (T_\pm)_\#\mu_{\theta,N}' - \mu_{\theta,N}'$ is radial and neutral on $A$. By Gauss's law (radial Newton's shell theorem (14)), the enclosed excess charge $Q_\pm(r) := \int_{D_r} \rho_\pm(v)\,dv = \mu_{\theta,N}'(D_{s_\pm^{-1}(r)}) - \mu_{\theta,N}'(D_r)$ satisfies $V'_\pm(r) = -Q_\pm(r)/r$ on $A$ and $V'_\pm(r) = 0$ outside $A$. Since $|s_\pm^{-1}(r) - r| \le \delta$ and $\mu_{\theta,N}'(r) = \frac{1}{\pi} + O_\beta(N^{-2})$ on $A$, we have $|Q_\pm(r)| \le 4 r\delta$ for large $N$, so
$$
0 \le \frac{1}{2}\iint g(u - v)\,\rho_\pm(u)\,\rho_\pm(v)\,du\,dv = \frac{1}{4\pi}\int_{\mathbb{R}^2} |\nabla V_\pm(y)|^2\,dy = \frac{1}{2}\int_{R-2W}^{R+2W} \frac{Q_\pm(r)^2}{r}\,dr \le 32 R W \delta^2.
\tag{97}
$$

4. *Symmetrized cross term $\int (V_+(T_+ u) + V_-(T_- u))\,d\Delta_N^{\mathrm{th}}(u)$:* Writing $\mu_{\theta,N}'(z) = \mu_{\theta,N}'(|z|)$ and applying Newton's shell identity (14) to the radial angle integral in $V_\pm(y) = \int_A (g(y - T_\pm(z)) - g(y - z))\,\mu_{\theta,N}'(|z|)\,dz$ gives, for every $u \in \mathbb{R}^2$ with $|u| = r$ (using monotonicity of $s_\pm$),
$$
V_\pm\bigl(T_\pm(u)\bigr) = -2\pi\int_{R-2W}^{R+2W} \Bigl(\log s_\pm(\max(r, \rho)) - \log\max(s_\pm(r), \rho)\Bigr)\,\mu_{\theta,N}'(\rho)\,\rho\,d\rho.
\tag{98}
$$
We evaluate $W_{\mathrm{sym}}(r) := V_+(T_+(u)) + V_-(T_-(u))$ in three radial zones:
- For $r \ge R + 2W$: $s_\pm(r) = r \ge \max(s_\pm(\rho), \rho)$ on $A$, so $W_{\mathrm{sym}}(r) \equiv 0$.
- For $r \le R - 2W$: $s_\pm(r) = r \le \min(s_\pm(\rho), \rho)$ on $A$, so $W_{\mathrm{sym}}(r)$ equals the constant
$$
c_+ + c_- = -2\pi\int_{R-2W}^{R+2W} \log\Bigl(1 - \frac{\phi(\rho)^2}{\rho^2}\Bigr)\mu_{\theta,N}'(\rho)\,\rho\,d\rho \in \Bigl[0,\, \frac{32 W\delta^2}{R}\Bigr],
\tag{99}
$$
using $-\log(1 - x) \le 2x$ on $[0, \frac{1}{2}]$ (Check 6), $\mu_{\theta,N}'(\rho) \le \frac{3}{2\pi}$ on $A$ for large $N$, and $R - 2W \ge \frac{7}{8}R > \frac{3}{4}R$ (so the integrand is at most $\frac{6\delta^2}{\rho} \le \frac{8\delta^2}{R}$ over an interval of length $4W$). Multiplying by $\mathbb{E}[\Delta_N^{\mathrm{th}}(D_{R-2W})]$ contributes at most $C_\beta W\delta^2 \log R \le C_\beta R W\delta^2$ for large $R$: indeed, tiling the interior of $D_{R-2W}$ by Whitney dyadic squares of side lengths $\ell_k = 2^k R_\beta \le R$ leaves a boundary strip of width at most $2\sqrt{2} R_\beta$ around $\partial D_{R-2W}$, which is covered by $O(R/R_\beta)$ squares of side $2 R_\beta$; applying [2, Theorem 1(2)] to each Whitney square gives $\sum_k O(R/\ell_k)\cdot C_\beta \ell_k = O_\beta(R\log R)$ while the boundary strip contributes $O_\beta(R/R_\beta \cdot R_\beta^2) = O_\beta(R)$, so $|\mathbb{E}[\Delta_N^{\mathrm{th}}(D_{R-2W})]| = O_\beta(R\log R)$ uniformly for large $N$ (and in fact $o_N(1)$ for $0 < \beta \le 2$ by Lemma 3.3).
- For $r \in (R - 2W, R + 2W)$: split the integral in (98) at $\rho = r$. For $\rho \ge r + \phi(r)$, $\max(s_\pm(r), \rho) = \rho$ for both signs, giving $-2\pi\int_{r+\phi(r)}^{R+2W} \log(1 - \phi(\rho)^2/\rho^2)\mu_{\theta,N}'(\rho)\rho\,d\rho = O(W\delta^2/R)$. For $\rho \le r - \phi(r)$, $\max(s_\pm(r), \rho) = s_\pm(r)$ for both signs, giving $0$. On the remaining interval $|\rho - r| \le \phi(r)$ of length at most $2\delta$, every logarithmic difference in (98) has magnitude $O(\delta/R)$ and $\mu_{\theta,N}'(\rho)\rho = O(R)$, so that subinterval contributes $O(\delta^2)$. Thus $|W_{\mathrm{sym}}(r)| \le C(\delta^2 + W\delta^2/R) \le 2C\delta^2$ pointwise on $A$. Integrating against $\mathbb{E}[|\Delta_N^{\mathrm{th}}|(A)] \le \mathbb{E}[N(A)] + \mu_{\theta,N}'(A) \le C_\beta R W$ bounds the annulus cross term by $C'_\beta R W\delta^2$.

Combining items 1-4 in (91)-(92) and applying Lemma 5.1 with $\liminf_{N\to\infty}\mu_+(|\nu_N(R)| \ge R^\alpha) \ge \frac{1}{2}$ from Step 1 gives
$$
\liminf_{N\to\infty} \log\mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr) \ge -\log 2 - 2\bigl(C''_\beta R W \delta^2 + e^{-1}\bigr).
\tag{100}
$$
Substituting $R W\delta^2 = R^{2\alpha - 1}$ (Case A), $M_0 R$ (Case B), $M_0 R^{3\alpha - 2}$ (Case C), and $M_0 R(\log R)^6$ (Case D) establishes (85) and (86). $\square$

### Theorem 5.3 (Direct radial contraction lower bound for $\alpha \ge 2$, all $\beta > 0$)

*For every $\beta > 0$ and every $\alpha \ge 2$, there exist $C_5(\beta, \alpha) > 0$ and $R_5(\beta, \alpha) > 0$ such that for all $R \ge R_5(\beta, \alpha)$,*
$$
\liminf_{N\to\infty} \mathbb{P}_{N,\beta}\bigl(|\nu_N(R)| \ge R^\alpha\bigr)
\ge \exp\Bigl(-C_5(\beta, \alpha)\,R^{2\alpha}\bigl(1 + \mathbf{1}_{\{\alpha > 2\}}\log R\bigr)\Bigr).
\tag{101}
$$

*Proof.* Fix $\beta > 0$, $\alpha \ge 2$, and $R \ge 4$. Set $R_1 := \sqrt{2 R^2 + 4 R^\alpha}$ and $\lambda := R/R_1 \in (0, 1)$, and take $N \ge 256 R_1^2$. Using the spline $\xi \in C^2(\mathbb{R})$ of (10), define the radial map $T(x) := \frac{s(|x|)}{|x|} x$ where
$$
s(r) :=
\begin{cases}
\lambda r, & 0 \le r \le R_1,\\
\lambda r + (1 - \lambda) r\,\xi\Bigl(\frac{r - R_1}{R_1}\Bigr), & R_1 \le r \le 2 R_1,\\
r, & r \ge 2 R_1.
\end{cases}
\tag{102}
$$
By Check 1, $s'(r) \in [\lambda, \frac{19}{4}]$ and $\lambda r \le s(r) \le r$ for all $r \ge 0$, so $T$ is a global $C^2$ diffeomorphism with $T(D_{R_1}) = D_R$, $T(x) = x$ for $|x| \ge 2 R_1$, and $\det DT(x) = \frac{s(r)}{r} s'(r) \ge \lambda^2$ on $D_{2 R_1}$. Moreover, for any $x = r_1 e^{\mathrm{i}\theta_1}$ and $y = r_2 e^{\mathrm{i}\theta_2}$ with $0 \le r_1 \le r_2$, $s(r_2) - s(r_1) \ge \lambda(r_2 - r_1)$ and $s(r_1) s(r_2) \ge \lambda^2 r_1 r_2$ imply
$$
|T(x) - T(y)|^2 = \bigl(s(r_2) - s(r_1)\bigr)^2 + 4 s(r_1) s(r_2)\sin^2\Bigl(\frac{\theta_1 - \theta_2}{2}\Bigr) \ge \lambda^2 |x - y|^2 \qquad \forall x, y \in \mathbb{R}^2.
\tag{103}
$$

*Step 1 (Pre-image probability via a single inscribed square).* The inscribed square $Q_1 := [-\frac{R_1}{\sqrt{2}}, \frac{R_1}{\sqrt{2}}]^2 \subset D_{R_1}$ satisfies $\frac{|Q_1|}{\pi} = \frac{2}{\pi} R_1^2 = \frac{4}{\pi} R^2 + \frac{8}{\pi} R^\alpha > R^2 + 2 R^\alpha$ (Check 6: $\frac{4}{\pi} > \frac{5}{4}$, $\frac{8}{\pi} > \frac{5}{2}$). Hence $N(D_{R_1}) < R^2 + R^\alpha$ implies $N(Q_1) - \frac{|Q_1|}{\pi} < -R^\alpha$. By [2, Theorem 1(2)] on the single square $Q_1$, $\limsup_{N\to\infty}\mathbb{E}_{\mathbb{P}_{N,\beta}}[(N(Q_1) - \frac{|Q_1|}{\pi})^2] \le C_\beta R_1^2$, so Chebyshev's inequality gives $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(N(D_{R_1}) < R^2 + R^\alpha) \le \frac{C_\beta R_1^2}{R^{2\alpha}} \le \frac{6 C_\beta}{R^\alpha} \le \frac{1}{2}$ for large $R$. Thus $\mu := T_\#\mathbb{P}_{N,\beta}$ satisfies $\liminf_{N\to\infty}\mu(|\nu_N(R)| \ge R^\alpha) \ge \frac{1}{2}$.

*Step 2 (Direct KL divergence bound).* We evaluate $D_{\mathrm{KL}}(\mu \| \mathbb{P}_{N,\beta}) = \beta\,\mathbb{E}[H_N(T(x)) - H_N(x)] - \mathbb{E}[\sum_j \log\det DT(x_j)]$:
1. *Confinement and Jacobian:* Since $|T(x_j)| = s(|x_j|) \le |x_j|$, $\frac{1}{2}\sum_{j=1}^N (|T(x_j)|^2 - |x_j|^2) \le 0$. Since $\det DT \ge \lambda^2$ on $D_{2R_1}$ and $1$ outside, $-\mathbb{E}[\sum_j \log\det DT(x_j)] \le 2(\log\frac{R_1}{R})\mathbb{E}[N(D_{2R_1})] \le C_\beta R_1^2 \log\frac{R_1}{R}$.
2. *Near pairs ($x_j, x_k \in D_{4 R_1}$):* By (103), $g(T(x_j) - T(x_k)) - g(x_j - x_k) \le \log\frac{R_1}{R}$ for every pair, and pairs with both points outside $D_{2 R_1}$ contribute $0$. Summing over $x_j, x_k \in D_{4 R_1}$ gives at most $\binom{N(D_{4 R_1})}{2}\log\frac{R_1}{R}$, whose expectation is bounded by $C_\beta R_1^4 \log\frac{R_1}{R}$ (using [2, Theorem 1(2)] on $[-4 R_1, 4 R_1]^2$).
3. *Cross pairs ($x_j \in D_{2 R_1}$, $x_k \notin D_{4 R_1}$):* Because the thermal equilibrium density $\mu_{\theta,N}'$ is radial, Newton's shell identity (14) gives $\int_{|v| \ge 4 R_1} (g(T(z) - v) - g(z - v))\,\mu_{\theta,N}'(v)\,dv = 0$ identically for every $z \in D_{2 R_1}$. Choose a smooth radial partition of unity $\chi_{\mathrm{mid}} + \chi_{\mathrm{edge}}$ equal to $1$ on $\{|v| \ge 4 R_1\}$ and $0$ on $D_{3 R_1}$, with $\chi_{\mathrm{mid}} = \sum_{k=0}^{K_N} \theta_k$ supported on $\{3 R_1 \le |v| \le \frac{1}{2}\sqrt{N}\}$ ($\operatorname{supp}\theta_k \subset \{L_k \le |v| \le 4 L_k\}$, $L_k := 2^k \cdot 3 R_1$) and $\chi_{\mathrm{edge}}$ supported on $\{|v| \ge \frac{1}{4}\sqrt{N} + 1\}$ (feasible since $\frac{1}{4}\sqrt{N} + 1 < \frac{1}{2}\sqrt{N}$ for $N \ge 256 R_1^2$). Replacing $\mathbf{1}_{|v| \ge 4 R_1}$ by $\chi_{\mathrm{mid}} + \chi_{\mathrm{edge}}$ introduces a transition error on $3 R_1 \le |v| \le 4 R_1$ where $|g(T(z)-v) - g(z-v)| \le \log 6$, contributing at most $C_\beta R_1^4$ in expectation. For $|z| < 2 R_1$ and $|v| \ge 3 R_1$, the complex multipole expansion
$$
g(T(z) - v) - g(z - v) = \operatorname{Re}\sum_{m=1}^\infty \frac{1}{m}\,\bigl(T(z)^m - z^m\bigr)\,v^{-m}
\tag{104}
$$
separates $z$ and $v$, with $|T(z)^m - z^m| \le 2(2 R_1)^m$.
- *Middle shells:* For each $k \ge 0$ and $m \ge 1$, the deterministic test function $\psi_{k,m}(v) := L_k^m v^{-m} \theta_k(v)$ satisfies $|\nabla^j \psi_{k,m}| \le C m^j L_k^{-j}$ ($0 \le j \le 3$) on $\{L_k \le |v| \le 4 L_k\}$. Splitting $\psi_{k,m}$ into its real and imaginary parts and applying Serfaty [3, Corollary 2.1 (2D Laplace transform bound)] with $M = C m^3$ and $\tau = c/M$ (permitted since $L_k \ge 3 R_1 \ge 1$) yields $\|\int \psi_{k,m}\,d\Delta_N^{\mathrm{th}}\|_{L^2} \le C_\beta m^3$, hence $\|\int \theta_k(v) v^{-m} d\Delta_N^{\mathrm{th}}(v)\|_{L^2} \le C_\beta m^3 L_k^{-m}$. By Minkowski's inequality and the certified series $\sum_{k=0}^\infty \sum_{m=1}^\infty m^2 (\frac{2}{3\cdot 2^k})^m < 33$ (Check 6),
$$
\Bigl\|\sup_{z \in D_{2 R_1}}\Bigl|\int \chi_{\mathrm{mid}}(v)\bigl(g(T(z)-v) - g(z-v)\bigr)\,d\Delta_N^{\mathrm{th}}(v)\Bigr|\Bigr\|_{L^2(\mathbb{P}_{N,\beta})}
\le 66\,C_\beta.
\tag{105}
$$
- *Edge shell:* Set $g_m(v) := \chi_{\mathrm{edge}}(v) v^{-m}$. Then $\operatorname{supp}(g_m) \subset \{|v| \ge \frac{1}{4}\sqrt{N} + 1\}$ and $|\nabla g_m(v)| \le C m |v|^{-m-1}$, so $\int |\nabla g_m|^2\,dv \le C' m^2 (N/16)^{-m}$. Integrating by parts against the truncated electric field $E_{\vec\eta} = -\nabla h_{\vec\eta}^{\mu_{\theta,N}'}$ with $\eta_j := \frac{1}{8}\min(\min_{k\ne j}|x_j - x_k|, 1) \le \frac{1}{8}$ (so any smearing disk $B(x_j, \eta_j)$ meeting $\operatorname{supp}(g_m)$ lies inside $\{|v| \ge \frac{1}{4}\sqrt{N}\}$) gives $|\int g_m d\Delta_N^{\mathrm{th}}| \le \frac{1}{2\pi}\|\nabla g_m\|_{L^2}\|E_{\vec\eta}\|_{L^2} + N \sup_{|v|\ge\sqrt{N}/4}|\nabla g_m(v)|$. By [2, Corollary 3.9 (exponential moment of energy)] with Jensen's inequality ($\mathbb{E}[\mathcal{F}_N] \le C_\beta N$) combined with [3, Lemma 3.3] (adapted from [2, Appendix B, Lemma B.2]), $\mathbb{E}[\int_{\mathbb{R}^2}|E_{\vec\eta}|^2] \le C_\beta N$, so $\|\int g_m d\Delta_N^{\mathrm{th}}\|_{L^2} \le C'_\beta m \sqrt{N} (\sqrt{N}/4)^{-m}$. Multiplying by $\frac{2(2 R_1)^m}{m}$ and summing over $m \ge 1$ (using $8 R_1 / \sqrt{N} \le \frac{1}{2}$) yields
$$
\Bigl\|\sup_{z \in D_{2 R_1}}\Bigl|\int \chi_{\mathrm{edge}}(v)\bigl(g(T(z)-v) - g(z-v)\bigr)\,d\Delta_N^{\mathrm{th}}(v)\Bigr|\Bigr\|_{L^2(\mathbb{P}_{N,\beta})}
\le 32\,C'_\beta R_1.
\tag{106}
$$
Multiplying (105) and (106) by $\|N(D_{2 R_1})\|_{L^2} \le C_\beta R_1^2$ via Cauchy-Schwarz bounds the cross-pair expectation by $C''_\beta (R_1^4 + R_1^3) \le 2 C''_\beta R_1^4$.

Summing items 1-3 gives $D_{\mathrm{KL}}(\mu \| \mathbb{P}_{N,\beta}) \le C'''_\beta R_1^4 (1 + \log\frac{R_1}{R})$. When $\alpha = 2$, $R_1 = \sqrt{6} R$ gives $R_1^4(1 + \log\frac{R_1}{R}) = O(R^4)$; when $\alpha > 2$, $R_1^4 \sim 16 R^{2\alpha}$ and $\log\frac{R_1}{R} \sim \frac{\alpha - 2}{2}\log R$ give $O_\alpha(R^{2\alpha}\log R)$ (so the prefactor $C_5(\beta, \alpha)$ depends on both $\beta$ and $\alpha$). Applying Lemma 5.1 with $\liminf_{N\to\infty}\mu(|\nu_N(R)| \ge R^\alpha) \ge \frac{1}{2}$ yields (101). $\square$

---

## 6. Proof of Theorems 1 and 2, Structural Obstructions at $\beta > 2$, and References

*Proof of Theorem 1.* Fix $\beta \in (0, 2]$, $\alpha > \frac{1}{2}$, and $\varepsilon > 0$.
- *Upper bound:* Combine Theorem 4.1 ($\frac{1}{2} < \alpha \le 1$, exponent $2\alpha - 1$), Theorem 4.2 ($1 < \alpha \le 2$, exponent $3\alpha - 2$), and Theorem 4.3 ($\alpha > 2$, exponent $2\alpha$). For every constant $c(\beta) > 0$, choosing $R_0(\beta,\alpha,\varepsilon)$ large enough that $c(\beta) R^{\varphi(\alpha)} - \log 4 \ge R^{\varphi(\alpha) - \varepsilon}$ for all $R \ge R_0$ gives $\limsup_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \le \exp(-R^{\varphi(\alpha) - \varepsilon})$.
- *Lower bound:* Combine Theorem 5.2(1) ($\frac{1}{2} < \alpha < 2$, exponent $\varphi(\alpha)$) and Theorem 5.3 ($\alpha \ge 2$, exponent $2\alpha$ with at most a $\log R$ factor for $\alpha > 2$). Choosing $R_0(\beta,\alpha,\varepsilon)$ large enough that $C(\beta,\alpha) R^{\varphi(\alpha)}(1 + \log R) \le R^{\varphi(\alpha) + \varepsilon}$ for all $R \ge R_0$ gives $\liminf_{N\to\infty}\mathbb{P}_{N,\beta}(|\nu_N(R)| \ge R^\alpha) \ge \exp(-R^{\varphi(\alpha) + \varepsilon})$.

This proves (5) for all $\beta \in (0, 2]$, $\alpha > \frac{1}{2}$, and $\varepsilon > 0$, completing Milestone 2 and strictly strengthening Milestone 1. $\square$

*Proof of Theorem 2.* Fix $\beta > 0$ and $\varepsilon > 0$. Part (a) ($\alpha \ge 1$ lower bound) follows immediately from Theorem 5.2(2) ($1 \le \alpha < 2$, noting $C_4'(\beta) R(\log R)^6 \le R^{1+\varepsilon}$ for large $R$) and Theorem 5.3 ($\alpha \ge 2$, noting $C_5(\beta, \alpha) R^{2\alpha}(1 + \log R) \le R^{2\alpha + \varepsilon}$ for large $R$). Part (b) ($\alpha > 2$ upper bound) follows immediately from Theorem 4.3. $\square$

### Remark 6.1 (Structural obstructions at $\beta > 2$ and open regime for Milestone 3)

Both analytical mechanisms used to prove the upper bound in Theorem 1 break down sharply at $\beta = 2$:
1. **Lorentzian / Schoenberg barrier.** By Proposition 2.4, for every $\beta > 2$ the multiaffine partition polynomial $P_{2,\beta}$ is not Lorentzian, and the universal sub-Poissonian variance bound (24) fails on an explicit $4$-point configuration.
2. **Plurisubharmonicity barrier.** In the Vandermonde factorization $|V_N(Z)|^\beta = |V_N(Z)|^2 \exp(-(2-\beta)\sum_{j<k}\log\frac{1}{|z_j - z_k|})$, the distributional Levi curvature at pair collisions is $\frac{\pi}{2}(2-\beta)\delta_0$, which is nonnegative if and only if $\beta \le 2$ and becomes negatively singular for every $\beta > 2$.

Consequently, proving the upper bound in (5) for $\beta > 2$ in the range $\frac{1}{2} < \alpha \le 2$ (particularly $\frac{1}{2} < \alpha \le \frac{4}{3}$, where the cube local laws of [2] yield an error $O(R^2)$ larger than $R^{3\alpha - 2}$) remains open. For the lower bound when $\beta > 2$ and $\frac{1}{2} < \alpha < 1$, Step 2 of Theorem 5.2 already controls the symmetrized KL divergence by $O_\beta(R^{2\alpha - 1})$ unconditionally at every $\beta > 0$; the only missing ingredient in Step 1 is $\liminf_{N\to\infty}\mathbb{P}_{N,\beta}(N(D_{R+\delta}) \ge R^2 + R^\alpha) \ge c > 0$. If one extends the hard-wall translation invariance of [5, Theorem 3] to soft quadratic confinement at $\beta > 2$, then the variance transfer theorem of Lachi\`eze-Rey [7, Theorem 4.1] gives $\operatorname{Var}_{\mathbb{P}_\infty}(N(D_R)) = O_\beta(R)$ for every infinite-volume limit point $\mathbb{P}_\infty$, whence Chebyshev's inequality supplies Step 1 and extends the JLM lower bound to all $\beta > 0$ and all $\alpha > \frac{1}{2}$.

---

## References

- **[1]** P. Br\"and\'en and J. Huh, *Lorentzian polynomials*, preprint (`arXiv:1902.03719`; Ann. of Math., 2020). Read directly in the arXiv source: Section 2 (Definitions 2.1, 2.6, Theorems 2.16, 2.25, 2.30, Proposition 2.33) and Section 3 (Theorem 3.22, Proposition 3.25).
- **[2]** S. Armstrong and S. Serfaty, *Local laws and rigidity for Coulomb gases at any temperature*, Ann. Probab. **49** (2021), no. 1, 46-121 (`arXiv:1906.09848v3`). Read directly in the arXiv source: Section 1 (Theorem 1), Section 2 (Lemma 2.1), Section 3 (Lemma 3.7, Proposition 3.8, Corollary 3.9, with Definition 3.1 sharing the section counter), and Appendix B (Lemma B.2).
- **[3]** S. Serfaty, *Gaussian fluctuations and free energy expansion for Coulomb gases at any temperature*, Ann. Inst. Henri Poincar\'e Probab. Stat. **59** (2023), no. 2, 1074-1142 (`arXiv:2003.11704`). Read directly in the arXiv source: Section 2 (Eq. (2.8), Theorem 1, Corollary 2.1, Theorem 3; Theorem uses an independent global counter), Section 3 (Lemma 3.3, Proposition 3.7), Section 4 (Lemma 4.1, Proposition 4.2, Remark 4.3), and Section 8 (proof of Proposition 4.2).
- **[4]** E. Thoma, *Overcrowding and separation estimates for the Coulomb gas*, Comm. Pure Appl. Math. **77** (2024), 3227-3276 (`arXiv:2210.05902v2`). Read directly in the arXiv source: Section 1 (Theorems 1-5).
- **[5]** T. Lebl\'e, *DLR equations, number-rigidity and translation-invariance for infinite-volume limit points of the 2DOCP*, preprint (2024) (`arXiv:2410.04958`). Read directly in the arXiv source: Section 1 (Theorems 0-3, hard vs. soft confinement discussion) and Section 8 (localized translations and proof of Theorem 3).
- **[6]** J. Boursier and T. Lebl\'e, *Existence of a fluid phase for the two-dimensional one-component plasma*, preprint (2026) (`arXiv:2611.17174v1`). Read directly in the arXiv source: Section 2 (Proposition 2.4, with Lemma 2.1, Remark 2.2, and Definition 2.3 sharing the section counter), Section 4 (concentration estimates), Section 5 (Proposition 5.1, Sections 5.3-5.6), and Appendices A.3, B.3, B.9.
- **[7]** R. Lachi\`eze-Rey, *From smooth to discontinuous kernels: a variance transfer principle for hyperuniform processes*, preprint (2026) (`arXiv:2606.22940v3`). Read directly in the arXiv source: Sections 2 and 4 (Theorem 4.1, Theorem 4.2).
- **[8]** B. Jancovici, J. L. Lebowitz, and G. Manificat, *Large charge fluctuations in classical Coulomb systems*, J. Stat. Phys. **72** (1993), 773-787. Not opened directly; cited as in problem `#5786` and [5, 6].
