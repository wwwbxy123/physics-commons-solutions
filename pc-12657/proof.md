# Uniform Log-Sobolev Inequality for the Two-Dimensional Lattice Sinh–Gordon Model in the Full Subcritical Regime

## 1. Statement of results and relation to prior work

We answer Physics Commons problem PC-12657 (PC-012657) in the affirmative. For every real $b$ with $1/2 \le b^2 < 1$ (and in fact for every $0 < b^2 < 1$) and every $\mu > 0$, the massless two-dimensional lattice sinh–Gordon Gibbs measure on a discrete square torus satisfies a log-Sobolev inequality with an explicit, strictly positive, scale-invariant constant $\gamma(b, \mu) = c(b)\,\mu^{1/(1+b^2)}$ independent of the lattice spacing $\varepsilon > 0$ and the side length $L > 0$ (in particular, all $L \ge 1$) whenever $L/\varepsilon$ is a positive integer. The proof is self-contained and does not rely on any unrefereed preprint as a premise.

### 1.1. Model, normalization, and conventions

Let $L > 0$ and $\varepsilon > 0$ be such that $N := L/\varepsilon \in \mathbb{Z}_{\ge 1}$, and write
$$\Lambda_{\varepsilon, L} := (\varepsilon \mathbb{Z} / L \mathbb{Z})^2$$
for the two-dimensional discrete square torus of side length $L$ and spacing $\varepsilon$, with $N^2$ vertices. Equip $\mathbb{R}^{\Lambda_{\varepsilon, L}}$ with the $\varepsilon^2$-weighted lattice $L^2$ inner product, norm, and gradient:
$$(\varphi, \psi)_\varepsilon := \varepsilon^2 \sum_{x \in \Lambda_{\varepsilon, L}} \varphi_x \psi_x, \qquad \|\varphi\|_{L^2(\Lambda_{\varepsilon, L})}^2 := (\varphi, \varphi)_\varepsilon, \qquad (\nabla_\varepsilon f(\varphi))_x := \varepsilon^{-2} \frac{\partial f}{\partial \varphi_x}(\varphi).$$
Let $e_1 = (1, 0)$ and $e_2 = (0, 1)$. Following [ABBD26a, (2.2) and (A.9)], define the nearest-neighbor discrete Laplacian on $\Lambda_{\varepsilon, L}$ by
$$(\Delta_\varepsilon \varphi)_x := \varepsilon^{-2} \sum_{e \in \{\pm e_1, \pm e_2\}} (\varphi_{x + \varepsilon e} - \varphi_x),$$
with addition modulo $L\mathbb{Z}^2$. For $N = 1$ this gives $\Delta_\varepsilon = 0$. For $N \ge 3$ the four shifts $x \pm \varepsilon e_1, x \pm \varepsilon e_2$ are distinct, so the periodic-shift and simple-graph Laplacians coincide. For $N = 2$ each neighbor appears twice in the periodic-shift sum above, whereas the simple-graph convention sums over the two distinct neighbors and yields $\frac{1}{2}\Delta_\varepsilon$; our proof covers both conventions for $N = 2$ with the same constant $\gamma(b, \mu)$.

For $b \in \mathbb{R}$ with $b \ne 0$ and $\mu > 0$, define the action (matching [ABBD26a, (2.1)–(2.3)])
$$S_{\varepsilon, L}(\varphi) := -\frac{1}{4\pi} (\varphi, \Delta_\varepsilon \varphi)_\varepsilon + \frac{\mu \varepsilon^{2b^2}}{4b^2} \sum_{x \in \Lambda_{\varepsilon, L}} \varepsilon^2 \cosh(2b \varphi_x),$$
and the resulting Gibbs probability measure on $\mathbb{R}^{\Lambda_{\varepsilon, L}}$,
$$\nu(d\varphi) := \frac{1}{Z_{\varepsilon, L}} e^{-S_{\varepsilon, L}(\varphi)}\, d\varphi, \qquad Z_{\varepsilon, L} := \int_{\mathbb{R}^{\Lambda_{\varepsilon, L}}} e^{-S_{\varepsilon, L}(\varphi)}\, d\varphi,$$
where $d\varphi = \prod_{x \in \Lambda_{\varepsilon, L}} d\varphi_x$ is Lebesgue measure. Under the periodic-shift convention,
$$-(\varphi, \Delta_\varepsilon \varphi)_\varepsilon = \sum_{x \in \Lambda_{\varepsilon, L}} \sum_{i=1}^2 (\varphi_{x + \varepsilon e_i} - \varphi_x)^2 \ge 0$$
(and half of this sum under the $N = 2$ simple-graph convention). Since $\cosh(2bs) \ge 1 + 2b^2 s^2$ for all $s \in \mathbb{R}$, we have
$$S_{\varepsilon, L}(\varphi) \ge \frac{\mu \varepsilon^{2+2b^2}}{2} \sum_{x \in \Lambda_{\varepsilon, L}} \varphi_x^2,$$
so $0 < Z_{\varepsilon, L} < \infty$ and $\nu$ is a well-defined probability measure. Notice that $-\frac{1}{4\pi}(\varphi, \Delta_\varepsilon \varphi)_\varepsilon = \frac{1}{2}(\varphi, A_\varepsilon \varphi)_\varepsilon$ with $A_\varepsilon = -\frac{1}{2\pi}\Delta_\varepsilon$. In two dimensions, the massive Gaussian free field with covariance operator $(A_\varepsilon + t^{-1} I)^{-1}$ (with respect to $(\cdot, \cdot)_\varepsilon$) has pointwise covariance $\log(\sqrt{t}/(|x| + \varepsilon)) + O(1)$ (Lemma 6.2), so $\mathbb{E}[\cosh(2b\varphi_x)] = e^{2b^2 \operatorname{Var}(\varphi_x)}$ scales as $(t/\varepsilon^2)^{b^2}$, matching the counterterm $\varepsilon^{2b^2}$. The corresponding Gaussian multiplicative chaos (GMC) parameter is $2|b|$, whose $L^2$ threshold is $(2|b|)^2 = 2$ ($b^2 = 1/2$) and whose subcritical $L^1$ threshold is $(2|b|)^2 = 4$ ($b^2 = 1$).

For any probability measure $\pi$ on $\mathbb{R}^n$ and any measurable $F : \mathbb{R}^n \to [0, \infty)$ with $0 < \mathbb{E}_\pi[F] < \infty$, define the relative entropy (with $0 \log 0 := 0$)
$$\operatorname{Ent}_\pi(F) := \mathbb{E}_\pi\!\left[F \log \frac{F}{\mathbb{E}_\pi[F]}\right] = \mathbb{E}_\pi[F \log F] - \mathbb{E}_\pi[F] \log \mathbb{E}_\pi[F] \in [0, \infty],$$
which is always well-defined in $[0, \infty]$ because $u \log u \ge -e^{-1}$ for all $u \ge 0$ (and nonnegative by Jensen's inequality); for $\mathbb{E}_\pi[F] = 0$ (i.e., $F = 0$ $\pi$-a.e.) we set $\operatorname{Ent}_\pi(F) := 0$. Throughout, $\log$ denotes the natural logarithm and $\log_+(u) := \max(0, \log u)$ for $u > 0$.

For $t > 0$, we also define the massive regularized sinh–Gordon measure (matching [ABBD26a, (2.9)–(2.10)])
$$\nu^{(t)}(d\varphi) \propto \exp\!\left(-S_{\varepsilon, L}(\varphi) - \frac{1}{2t}(\varphi, \varphi)_\varepsilon\right) d\varphi,$$
with expectation $\langle \cdot \rangle_t$, and its susceptibility
$$\chi_t := \varepsilon^2 \sum_{x \in \Lambda_{\varepsilon, L}} \langle \varphi_0 \varphi_x \rangle_t.$$

### 1.2. Main results

For $b \in \mathbb{R}$ with $0 < b^2 < 1$, $q \in (0, 1)$, and $K_+, K_- \ge 0$, define
$$C_0(b, q, K_+, K_-) := 9 \cdot 2^{4b^2} 3^{2b^2(1-q)} \exp\!\left(6 b^2 K_+ + 2 b^2 (1 - q) K_-\right).$$
Specializing to $K_+ = 18$, $K_- = 10$, and $q(b) := (1 - b^2)/2 \in (0, 1/2)$, define the strictly positive quantities (depending only on $b^2$):
$$\eta(b) := (1 - b^2)^2 \left(1 - \frac{b^2}{2}\right), \qquad \delta_1(b) := \frac{8 b^2}{C_0(b, q(b), 18, 10)} \left(\frac{b^2 (1 - 2^{-\eta(b)})}{432}\right)^{1/q(b)},$$
$$\delta_2(b) := \delta_1(b)\, e^{-2 b^2 (2 + q(b))}, \qquad \delta_0(b) := 4^{-(2 + 2b^2)} \delta_2(b),$$
$$c(b) := \frac{1}{65} e^{-20 b^2} \delta_0(b)^{\frac{b^2}{1 + b^2}} > 0.$$

**Theorem 1.1 (Uniform log-Sobolev inequality).** *Let $b \in \mathbb{R}$ satisfy $0 < b^2 < 1$ (in particular, any $b$ with $1/2 \le b^2 < 1$), and let $\mu > 0$. Set $\gamma(b, \mu) := c(b)\,\mu^{1/(1+b^2)} > 0$. Then for every $L > 0$ (in particular, every $L \ge 1$) and every $\varepsilon > 0$ such that $N = L/\varepsilon \in \mathbb{Z}_{\ge 1}$ (under either the periodic-shift or the simple-graph Laplacian convention when $N = 2$), the Gibbs measure $\nu$ satisfies*
$$\operatorname{Ent}_\nu(F) \le \frac{2}{\gamma(b, \mu)}\, \mathbb{E}_\nu\!\left[\|\nabla_\varepsilon \sqrt{F}\|_{L^2(\Lambda_{\varepsilon, L})}^2\right]$$
*for every $F \in C^1(\mathbb{R}^{\Lambda_{\varepsilon, L}}; (0, \infty))$ (in particular, every positive smooth $F$) with $\mathbb{E}_\nu[F] < \infty$, where both sides may take values in $[0, \infty]$. The same inequality holds for every $F \in C^1(\mathbb{R}^{\Lambda_{\varepsilon, L}}; [0, \infty))$ with $\mathbb{E}_\nu[F] < \infty$ when $\nabla_\varepsilon \sqrt{F}$ is interpreted as $\frac{\nabla_\varepsilon F}{2\sqrt{F}}\mathbf{1}_{\{F > 0\}}$ (which coincides with the classical gradient at every point where $\sqrt{F}$ is differentiable, and with the weak gradient $\nu$-almost everywhere whenever $\sqrt{F} \in W^{1,1}_{\mathrm{loc}}$).*

The same localization and fractional-moment argument yields the Euclidean fractional-power susceptibility bound anticipated in [ABBD26a, Remark 2.6, (2.13)] for every exponent $p$ strictly below the GMC moment threshold $\min(2, b^{-2})$.

**Theorem 1.2 (Fractional-power massive susceptibility bound).** *Let $b \in \mathbb{R}$ satisfy $0 < b^2 < 1$, and let $p \in (1, \min(2, b^{-2}))$. Set $q_0 := p - 1$, $q_* := \min(1, b^{-2} - 1)$,*
$$k := \left\lfloor \frac{q_*}{2(q_* - q_0)} \right\rfloor + 1, \qquad q := \frac{2k}{2k - 1} q_0 \in (0, q_*), \qquad \eta_q := 2q\bigl(1 - b^2(1 + q)\bigr) > 0,$$
*and define*
$$c_1(b) := 2^{-(1 + 2b^2)} e^{-20 b^2}, \qquad C_p(b) := \left(1 + \frac{3\sqrt{2k}}{2|b|}\right) e^{12 b^2} \left(\frac{3}{1 - 2^{-\eta_q}}\right)^{\frac{2k-1}{2k}} \left(\frac{C_0(b, q, 6, 10)}{8 b^2}\right)^{p-1}.$$
*Then for every $\mu > 0$, every $L > 0$, every $\varepsilon > 0$ with $L/\varepsilon \in \mathbb{Z}_{\ge 1}$, and every $t \in [\varepsilon^2, L^2/16]$,*
$$\chi_t \le t \left[1 - c_1(b)\,\mu t^{1+b^2} + C_p(b)\,(\mu t^{1+b^2})^p\right].$$

*Proof idea.* After rescaling to the unit-lattice torus $\Lambda_N = (\mathbb{Z}/N\mathbb{Z})^2$ with single dimensionless coupling $\kappa = \mu \varepsilon^{2+2b^2}$ (Lemma 1.3), we consider the isotropic Gaussian convolution flow $S_s(x) = -\log(g_s * e^{-H})(x)$ (which is equivalent to the Pauli–Villars Polchinski flow of [ABBD26a, Section 2.2] via the linear change of variables $\psi = (s Q_0 + I)\varphi$, without ever inverting the singular Laplacian $Q_0$). Combining the Polchinski log-Sobolev criterion (Proposition 2.3; cf. [BB21, BBD24, BD24], and [BE85] at $t_0 = 0$) with pairwise FKG positivity (Lemma 3.3) and the Ding–Song–Sun (DSS) inequality for smooth convex even potentials in the Griffiths–Hurst–Sherman (GHS) class of [EMN76] (Proposition 3.4, reproved following [ABBD26b] with an explicit quadratic barrier on $[0, 1]$), we reduce the unit-lattice log-Sobolev constant $\rho = \gamma \varepsilon^2$ to finding a single scale $\tau > 0$ with a strictly positive lower bound on $m^2 := \tau^{-1} - \tilde\chi_\tau \tau^{-2}$, giving $\rho^{-1} \le \tau + m^{-2}$ (Corollary 3.5).

Integrating by parts along the constant mode gives the Schwinger–Dyson identity
$$\frac{1}{\tau} - \frac{\tilde\chi_\tau}{\tau^2} = \frac{\kappa}{2b\tau} \sum_{x \in \Lambda_N} \langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau.$$
In [ABBD26a, Sections 2.3–2.4], the right-hand side was bounded on the entire torus using a second-order Gaussian correlation inequality, which requires finite $L^2$ GMC moments ($b^2 < 1/2$). Instead, in the large-torus regime we observe that every summand $\langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau$ is nonnegative and increasing in the ferromagnetic edge couplings by the Griffiths–Kelley–Sherman (GKS) inequalities (Lemma 4.2). Dropping $x \notin B_M$ and deleting all edges leaving a square box $B_M = \{-M, \dots, M\}^2$ of half-side $M \asymp \sqrt{\tau}$ ($2M + 2 \le N$) localizes the expectation to the finite-box Dirichlet measure on $B_M$, whose partition-function ratio satisfies $0 < \mathbb{E}[e^{-V_{B_M}}] \le 1$ uniformly in $N$ (Proposition 4.3). Applying spin-flip symmetry and a Girsanov shift by $2b G(\cdot, 0)$, the inequality $1 - e^{-W} \le W^q$ for $q \in (0, \min(1, b^{-2} - 1))$, a dyadic-annulus decomposition, and Kahane's concavity inequality for $u \mapsto u^q$ (comparing each annulus against a single Gaussian of variance $\min_{y, z \in A_k} G(y, z)$) produces a convergent geometric series with ratio $2^{-2q(1 - b^2(1+q))} < 1$ whenever $b^2 < 1$ (Proposition 5.2).

Finally, three regimes exhaust all $(N, \kappa) \in \mathbb{Z}_{\ge 1} \times (0, \infty)$: (i) coarse lattice $\kappa \ge \delta_0(b)$ and $s := \kappa N^{2+2b^2} > \delta_2(b)$, handled directly by Bakry–Émery ($t_0 = 0$); (ii) large torus, fine lattice $\kappa < \delta_0(b)$ and $s > \delta_2(b)$, handled by the Dirichlet box at $\tau = M^2$; and (iii) small torus $s \le \delta_2(b)$ (where the correlation scale exceeds $L$), handled by applying the exact same Girsanov–Kahane estimate directly on the whole torus $\Lambda_N$ with zero-mode variance $h_0 = \tau/N^2 = \frac{1}{2b^2(2+q)}\log(\delta_1(b)/s) \ge 1$. Because $(1 + q)/(2 + q) < 1/(1 + b^2)$ is equivalent to $b^2(1 + q) < 1$, the third regime preserves the exact scaling $\gamma(b, \mu) = c(b)\,\mu^{1/(1+b^2)}$.

*Scope note.* We do not study the critical or supercritical regime $b^2 \ge 1$, the sharpness of the prefactor $c(b)$ (which is not optimized and decays rapidly as $b^2 \uparrow 1$), or the downstream continuum/infinite-volume Osterwalder–Schrader construction discussed in [ABBD26a, Corollaries 2.2–2.3]. Note also that the discrete hierarchical sinh–Gordon model without ultraviolet renormalization in [Win26, Theorem 1.5] and the pathwise Langevin dynamics on a fixed unit torus in [CH26, Example 1.2] address different questions and do not establish a uniform Euclidean log-Sobolev inequality.

### 1.3. Prior-art comparison and provenance

None of the unrefereed preprints [ABBD26a, ABBD26b, ABHZ26, Ho26, Win26, CH26] is used as a logical premise; every lemma, proposition, corollary, and theorem below is proved from elementary finite-dimensional calculus, measure theory, linear algebra, and Cauchy's integral theorem, with all explicit numerical constants certified in `verify.py`.

| Result | Classification | Closest prior work and relation |
|---|---|---|
| Theorem 1.1 | New for $1/2 \le b^2 < 1$; generalization/refinement for $0 < b^2 < 1/2$ | [ABBD26a, Theorem 2.1] (unrefereed) states $1/\gamma \lesssim 1 + \mu^{-1/(1+b^2)}$ for $b^2 \in (0, 1/2)$, $L \ge 1$. [ABHZ26, Theorem 1.3(iii)] (unrefereed) treats the hierarchical model for $b^2 \in (0, 1)$. Here we prove the Euclidean lattice bound for all $b^2 \in (0, 1)$ with explicit scale-invariant $\gamma = c(b)\mu^{1/(1+b^2)}$ for all $L > 0$, covering $\mu L^{2+2b^2} \le \delta_2(b)$ and $\mu \varepsilon^{2+2b^2} \ge \delta_0(b)$ explicitly, with no unrefereed premises. |
| Theorem 1.2 | New for $1/2 \le b^2 < 1$; generalization/refinement of method for $0 < b^2 < 1/2$ | [ABBD26a, Proposition 2.5] (unrefereed) gives $p = 2$ for $b^2 \in (0, 1/2)$ and conjectures (2.13) in Remark 2.6 for $b^2 \in [1/2, 1)$. [ABHZ26, Proposition 2.4] (unrefereed) proves the hierarchical analogue for some $p \in (1, 2)$. Here we establish the Euclidean bound for every $p \in (1, \min(2, b^{-2}))$ and all $t \in [\varepsilon^2, L^2/16]$ with explicit constants. |
| Lemma 1.3 | Restatement of known/textbook result | Standard lattice scaling of [ABBD26a, (2.1)–(2.4), (C.5)]. |
| Lemma 2.1 | Restatement of known/textbook result | Elementary Taylor/Gaussian comparison for strongly convex potentials with bounded Hessian. |
| Lemma 2.2 | Independent re-derivation / rigorous certification of known result | Preservation of log-concavity along Gaussian convolution (cf. [BBD24, Proposition 3.13]); proved here via an explicit parabolic barrier. |
| Proposition 2.3 | Independent re-derivation / rigorous certification of known result | Special case of the Polchinski LSI criterion [BB21, Theorem 2.5], [BBD24, Theorem 3.6] (and Bakry–Émery [BE85], [BBD24, Theorem 2.8] at $t_0 = 0$), formulated directly for isotropic Gaussian convolution with full regularity verification. |
| Lemma 2.4 | Restatement of known/textbook result | Standard truncation, cutoff, and mollification extension of finite-dimensional LSI. |
| Lemma 3.1 | Independent re-derivation / rigorous certification of known result | [ABBD26b, Remark 1.2 and Lemma 1.3] (unrefereed), specialized to $\cosh$ with a $C^\infty$ cutoff; GHS class from [EMN76]. |
| Lemma 3.2 | Independent re-derivation / rigorous certification of known result | [ABBD26b, Lemmas 1.5 and 1.10] (unrefereed), restricted to $t \in [0, 1]$ with explicit joint continuity at $t = 0$ and Lemma 2.1 replacing Holley–Stroock. |
| Lemma 3.3 | Independent re-derivation / rigorous certification of known result | Classical pairwise FKG covariance positivity; proved here via a Polchinski maximum principle (cf. remark in [ABBD26b, Section 1]). |
| Proposition 3.4 | Independent re-derivation / rigorous certification of known result | Ising case: [DSS23, Theorem 1.1 and Corollary 1.3]. GHS-potential extension: [ABBD26b, Theorem 1.1] and [Ho26, Theorem 1.3 and Corollary 1.4] (both unrefereed). Reproved here for convex $C^\infty$ bounded-Hessian GHS potentials on $t \in [0, 1]$ using an explicit quadratic barrier (no external PDE theorem cited). |
| Corollary 3.5 | Independent re-derivation / rigorous certification of known result | Follows the susceptibility-to-LSI reduction of [BD24, Theorem 2.1 and Proposition 2.5] and [ABBD26a, Section 2.2, (2.23)], using isotropic Gaussian convolution and passing $R \to \infty$. |
| Lemma 4.1 | Independent re-derivation / rigorous certification of known result | Integrated form of [ABBD26a, Proposition 2.9, (2.49)], obtained directly by constant-mode integration by parts. |
| Lemma 4.2 | Independent re-derivation / rigorous certification of known result | Classical GKS inequalities for even ferromagnets [Gin70], proved in full via Ginibre's cone. |
| Proposition 4.3 | New (in this application) | Combines Lemma 4.1 with GKS Dirichlet decoupling (Lemma 4.2) to localize the Euclidean sinh–Gordon susceptibility deficit to a single finite box $B_M$, replacing [ABBD26a, Proposition 2.7]. |
| Lemma 5.1 | Independent re-derivation / rigorous certification of known result | Kahane's convexity/concavity inequality [Kah85], [RV14, Theorem 2.1], proved directly for $u \mapsto u^q$ ($q \in (0, 1)$) by trigonometric Gaussian interpolation. |
| Proposition 5.2 | New (combining standard GMC tools) | Uses Girsanov tilting, $1 - e^{-W} \le W^q$, dyadic annuli, and Lemma 5.1 (related to [ABHZ26, Section 2.3] and standard GMC moment bounds in [RV14]) to bound $\langle \Phi_S \sinh(2b\varphi_0)\rangle_{G, V_S}$ uniformly in $M$ and with an arbitrary zero-mode shift $h_0 \ge 0$. |
| Lemma 6.1, Lemma 6.2 | Independent re-derivation / rigorous certification of known result | Standard 1D lattice heat-kernel and 2D massive Green's function bounds (cf. [ABBD26a, Lemma 2.10 and Appendix A]), proved here with explicit certified additive constants $5$ and $3$. |
| Proposition 6.3, Proposition 6.4 | Independent re-derivation / rigorous certification of known result | Standard 2D lattice Dirichlet-box and torus Green's function estimates, proved here with explicit certified constants for all $M \ge 1$, $\tau \in [M^2, (M+1)^2)$, and all $N \ge 1$, $\tau \ge N^2$ (including both $N = 2$ conventions). |

### 1.4. Unit-lattice reduction

For $N \in \mathbb{Z}_{\ge 1}$, write $\Lambda_N := (\mathbb{Z}/N\mathbb{Z})^2$ and equip $\mathbb{R}^{\Lambda_N}$ with the standard Euclidean inner product $\langle u, w \rangle := \sum_{x \in \Lambda_N} u_x w_x$, norm $\|u\| := \langle u, u \rangle^{1/2}$, and gradient $\nabla f := (\partial_{\varphi_x} f)_{x \in \Lambda_N}$. (For a general finite-dimensional space $\mathbb{R}^n$ or $\mathbb{R}^\Lambda$, we use the same notation $\langle \cdot, \cdot \rangle$, $\|\cdot\|$, $\nabla$, and $\Delta := \sum_i \partial_i^2$; the discrete Laplacian is always decorated with a subscript.) Define the unit-lattice Laplacian $\Delta_1$ on $\Lambda_N$ by
$$(\Delta_1 \varphi)_x := \sum_{e \in \{\pm e_1, \pm e_2\}} (\varphi_{x + e} - \varphi_x)$$
under the periodic-shift convention (and half of this expression when $N = 2$ under the simple-graph convention), and set
$$Q_0 := -\frac{1}{2\pi} \Delta_1 \in \mathbb{R}^{\Lambda_N \times \Lambda_N}.$$
Then $Q_0$ is symmetric, positive semidefinite, translation-invariant, ferromagnetic ($(Q_0)_{xy} \le 0$ for all $x \ne y$), and satisfies $Q_0 \mathbf{1} = 0$, where $\mathbf{1} \in \mathbb{R}^{\Lambda_N}$ is the all-ones vector.

**Lemma 1.3 (Unit-lattice rescaling).** *Let $b \in \mathbb{R} \setminus \{0\}$, $\mu > 0$, $L > 0$, and $\varepsilon > 0$ with $N = L/\varepsilon \in \mathbb{Z}_{\ge 1}$. Set $\kappa := \mu \varepsilon^{2+2b^2} > 0$, and identify $\Lambda_{\varepsilon, L}$ with $\Lambda_N$ via $x \leftrightarrow \varepsilon x$. Then $\nu$ coincides with the probability measure $\tilde\nu$ on $\mathbb{R}^{\Lambda_N}$ with density proportional to $e^{-H(\varphi)}$, where*
$$H(\varphi) := \frac{1}{2} \langle \varphi, Q_0 \varphi \rangle + \sum_{x \in \Lambda_N} v(\varphi_x), \qquad v(s) := \frac{\kappa}{4b^2} \cosh(2|b| s).$$
*Moreover, for any $f \in C^1(\mathbb{R}^{\Lambda_N})$, $\|\nabla_\varepsilon f\|_{L^2(\Lambda_{\varepsilon, L})}^2 = \varepsilon^{-2} \|\nabla f\|^2$, so $\nu$ satisfies the log-Sobolev inequality of Theorem 1.1 with constant $\gamma > 0$ if and only if $\tilde\nu$ satisfies*
$$\operatorname{Ent}_{\tilde\nu}(F) \le \frac{2}{\rho}\, \mathbb{E}_{\tilde\nu}\!\left[\|\nabla \sqrt{F}\|^2\right] \qquad \text{with } \rho = \gamma \varepsilon^2.$$
*In particular, $\rho \ge c(b)\,\kappa^{1/(1+b^2)}$ is equivalent to $\gamma \ge c(b)\,\mu^{1/(1+b^2)}$. Finally, for every $t > 0$, setting $\tau := t/\varepsilon^2$, the measure $\nu^{(t)}$ coincides with $\tilde\nu^{(\tau)}(d\varphi) \propto \exp(-H(\varphi) - \frac{1}{2\tau}\|\varphi\|^2)\,d\varphi$, and $\chi_t = \varepsilon^2 \tilde\chi_\tau$ where $\tilde\chi_\tau := \sum_{x \in \Lambda_N} \langle \varphi_0 \varphi_x \rangle_{\tilde\nu^{(\tau)}}$, while $\kappa \tau^{1+b^2} = \mu t^{1+b^2}$.*

*Proof.* Under $x \leftrightarrow \varepsilon x$, $\Delta_\varepsilon = \varepsilon^{-2} \Delta_1$, so
$$-\frac{1}{4\pi}(\varphi, \Delta_\varepsilon \varphi)_\varepsilon = -\frac{1}{4\pi} \varepsilon^2 \sum_{x \in \Lambda_N} \varphi_x \varepsilon^{-2} (\Delta_1 \varphi)_x = \frac{1}{2} \langle \varphi, Q_0 \varphi \rangle.$$
Since $\cosh$ is even, $\frac{\mu \varepsilon^{2b^2}}{4b^2} \varepsilon^2 \cosh(2b \varphi_x) = v(\varphi_x)$, and $\frac{1}{2t}(\varphi, \varphi)_\varepsilon = \frac{\varepsilon^2}{2t}\|\varphi\|^2 = \frac{1}{2\tau}\|\varphi\|^2$. For the gradient norm,
$$\|\nabla_\varepsilon f\|_{L^2(\Lambda_{\varepsilon, L})}^2 = \varepsilon^2 \sum_{x \in \Lambda_N} \left(\varepsilon^{-2} \partial_{\varphi_x} f\right)^2 = \varepsilon^{-2} \|\nabla f\|^2.$$
Finally, $\kappa^{1/(1+b^2)} = \mu^{1/(1+b^2)} \varepsilon^{(2+2b^2)/(1+b^2)} = \mu^{1/(1+b^2)} \varepsilon^2$ and $\kappa \tau^{1+b^2} = \mu \varepsilon^{2+2b^2} t^{1+b^2} \varepsilon^{-(2+2b^2)} = \mu t^{1+b^2}$. $\square$

In view of Lemma 1.3, from Section 2 onward we assume without loss of generality that $b \in (0, 1)$, and we write $\langle \cdot \rangle_\tau$ for expectation under $\tilde\nu^{(\tau)}$.

---

## 2. Isotropic Polchinski flow and log-Sobolev criterion

Throughout this section, $n \in \mathbb{Z}_{\ge 1}$, $I_n$ is the $n \times n$ identity matrix, and for symmetric matrices $M_1, M_2$ we write $M_1 \le M_2$ to mean $\langle w, M_1 w \rangle \le \langle w, M_2 w \rangle$ for all $w \in \mathbb{R}^n$.

**Lemma 2.1 (Gaussian-sandwich moment bound).** *Let $\Psi \in C^2(\mathbb{R}^n)$, and let $D_-, D_+ \in \mathbb{R}^{n \times n}$ be symmetric strictly positive definite matrices such that $D_- \le \operatorname{Hess} \Psi(z) \le D_+$ for all $z \in \mathbb{R}^n$. Then $\Psi$ has a unique global minimizer $z_* \in \mathbb{R}^n$, the probability measure $\mu_\Psi(dz) \propto e^{-\Psi(z)}\,dz$ is well-defined, and for every measurable $h : \mathbb{R}^n \to [0, \infty)$,*
$$\mathbb{E}_{\mu_\Psi}[h(z - z_*)] \le \left(\frac{\det D_+}{\det D_-}\right)^{1/2} \mathbb{E}[h(Y)], \qquad Y \sim \mathcal{N}(0, D_-^{-1}).$$
*In particular, for every integer $k \ge 1$,*
$$\mathbb{E}_{\mu_\Psi}[\|z - z_*\|^2] \le \left(\frac{\det D_+}{\det D_-}\right)^{1/2} \operatorname{tr}(D_-^{-1}), \qquad \mathbb{E}_{\mu_\Psi}[\|z - z_*\|^k] \le \left(\frac{\det D_+}{\det D_-}\right)^{1/2} \lambda_{\min}(D_-)^{-k/2} \mathbb{E}[\|\xi\|^k],$$
*where $\xi \sim \mathcal{N}(0, I_n)$, and for every $L_g$-Lipschitz function $g : \mathbb{R}^n \to \mathbb{R}$, $\operatorname{Var}_{\mu_\Psi}(g(z)) \le L_g^2 \mathbb{E}_{\mu_\Psi}[\|z - z_*\|^2]$.*

*Proof.* By Taylor's theorem with integral remainder, for any $z, z_0 \in \mathbb{R}^n$,
$$\Psi(z) - \Psi(z_0) - \langle \nabla \Psi(z_0), z - z_0 \rangle = \int_0^1 (1 - \theta) \langle z - z_0, \operatorname{Hess}\Psi(z_0 + \theta(z - z_0))(z - z_0) \rangle\, d\theta,$$
which lies between $\frac{1}{2}\langle z - z_0, D_-(z - z_0)\rangle$ and $\frac{1}{2}\langle z - z_0, D_+(z - z_0)\rangle$. Taking $z_0 = 0$ shows $\Psi(z) \to +\infty$ as $\|z\| \to \infty$, so $\Psi$ attains a global minimum at some $z_* \in \mathbb{R}^n$ with $\nabla \Psi(z_*) = 0$. Taking $z_0 = z_*$ gives
$$\frac{1}{2}\langle z - z_*, D_-(z - z_*)\rangle \le \Psi(z) - \Psi(z_*) \le \frac{1}{2}\langle z - z_*, D_+(z - z_*)\rangle,$$
which implies uniqueness of $z_*$ (as $D_- > 0$) and, after substituting $y = z - z_*$,
$$\int_{\mathbb{R}^n} e^{-(\Psi(z) - \Psi(z_*))}\, dz \ge \int_{\mathbb{R}^n} e^{-\frac{1}{2}\langle y, D_+ y\rangle}\, dy = (2\pi)^{n/2} (\det D_+)^{-1/2},$$
$$\int_{\mathbb{R}^n} h(z - z_*) e^{-(\Psi(z) - \Psi(z_*))}\, dz \le \int_{\mathbb{R}^n} h(y) e^{-\frac{1}{2}\langle y, D_- y\rangle}\, dy = (2\pi)^{n/2} (\det D_-)^{-1/2} \mathbb{E}[h(Y)].$$
Taking $h \equiv 1$ ensures $0 < \int e^{-\Psi} < \infty$, and dividing yields the first estimate. Writing $Y = D_-^{-1/2}\xi$ with $\xi \sim \mathcal{N}(0, I_n)$ gives $\mathbb{E}[\|Y\|^2] = \operatorname{tr}(D_-^{-1})$ and $\|Y\| \le \lambda_{\min}(D_-)^{-1/2}\|\xi\|$. Finally, $\operatorname{Var}_{\mu_\Psi}(g(z)) = \mathbb{E}_{\mu_\Psi}[(g(z) - g(z_*))^2] - (\mathbb{E}_{\mu_\Psi}[g(z)] - g(z_*))^2 \le L_g^2 \mathbb{E}_{\mu_\Psi}[\|z - z_*\|^2]$. $\square$

Now fix $H \in C^\infty(\mathbb{R}^n)$ satisfying $c I_n \le \operatorname{Hess} H(x) \le C I_n$ for all $x \in \mathbb{R}^n$, with $0 < c \le C < \infty$. Let $x_0 \in \mathbb{R}^n$ be the unique global minimizer of $H$. For $s > 0$, write $g_s(y) := (2\pi s)^{-n/2} e^{-\|y\|^2/(2s)}$, and define
$$Z_s(x) := \int_{\mathbb{R}^n} g_s(x - y) e^{-H(y)}\, dy, \qquad S_s(x) := -\log Z_s(x), \qquad \mu_s^x(dy) := \frac{g_s(x - y) e^{-H(y)}}{Z_s(x)}\, dy,$$
together with $Z_0(x) := e^{-H(x)}$ and $S_0(x) := H(x)$.

**Lemma 2.2 (Regularity and convexity propagation).** *Under the above assumptions on $H$:*
1. *For all $s \ge 0$ and $x \in \mathbb{R}^n$, $0 < Z_s(x) \le e^{-H(x_0)}$. The functions $Z_s, S_s$ belong to $C^\infty((0, \infty) \times \mathbb{R}^n)$, satisfy $\partial_s Z_s = \frac{1}{2}\Delta Z_s$ and $\partial_s S_s = \frac{1}{2}\Delta S_s - \frac{1}{2}\|\nabla S_s\|^2$ on $(0, \infty) \times \mathbb{R}^n$, and $S_s, \nabla S_s, \operatorname{Hess} S_s$ are jointly continuous on $[0, \infty) \times \mathbb{R}^n$.*
2. *For all $s > 0$ and $x \in \mathbb{R}^n$,*
   $$\operatorname{Hess} S_s(x) = \frac{1}{s} I_n - \frac{1}{s^2} \operatorname{Cov}(\mu_s^x),$$
   *where $(\operatorname{Cov}(\mu_s^x))_{ij} := \operatorname{Cov}_{\mu_s^x}(y_i, y_j)$.*
3. *Uniformly in $s \ge 0$, $x \in \mathbb{R}^n$, and $1 \le i, j \le n$,*
   $$|\partial_i \partial_j S_s(x)| \le M_S := C + C^2 \frac{n}{c} \left(\frac{C}{c}\right)^{n/2}.$$
   *Moreover, for every integer $k \ge 1$, there is a constant $C_k < \infty$ (depending only on $n, c, C, k, \|\nabla H(0)\|$) such that $\mathbb{E}_{\mu_s^x}[(1 + \|x - y\|)^k] \le C_k (1 + \|x\|)^k$ for all $s > 0$ and $x \in \mathbb{R}^n$.*
4. *If $s_0 \ge 0$ and $\rho \ge 0$ satisfy $\operatorname{Hess} S_{s_0}(x) \ge \rho I_n$ for all $x \in \mathbb{R}^n$, then for all $s \ge s_0$ and $x \in \mathbb{R}^n$,*
   $$\operatorname{Hess} S_s(x) \ge \frac{\rho}{1 + \rho(s - s_0)} I_n.$$

*Proof.* (1) Since $H(y) \ge H(x_0) + \frac{c}{2}\|y - x_0\|^2$, we have $0 < Z_s(x) \le e^{-H(x_0)}$. For $(s, x)$ in any compact subset of $(0, \infty) \times \mathbb{R}^n$, every partial derivative $\partial_s^m \partial_x^\alpha g_s(x - y)$ is bounded in magnitude by a polynomial in $\|x - y\|$ times $g_s(x - y)$, hence by a constant (independent of $y$), while $e^{-H(y)} \in L^1(\mathbb{R}^n)$. Dominated convergence gives $Z_s \in C^\infty((0, \infty) \times \mathbb{R}^n)$ and $\partial_s Z_s = \frac{1}{2}\Delta Z_s$ (since $\partial_s g_s = \frac{1}{2}\Delta g_s$). As $Z_s = e^{-S_s} > 0$, we have $S_s \in C^\infty((0, \infty) \times \mathbb{R}^n)$, $\partial_s Z_s = -Z_s \partial_s S_s$, and $\Delta Z_s = Z_s(-\Delta S_s + \|\nabla S_s\|^2)$, yielding $\partial_s S_s = \frac{1}{2}\Delta S_s - \frac{1}{2}\|\nabla S_s\|^2$.

Substituting $y = x + \sqrt{s}\,w$ gives, for all $s \ge 0$ (including $s = 0$),
$$Z_s(x) = \int_{\mathbb{R}^n} g_1(w) e^{-H(x + \sqrt{s}\,w)}\, dw.$$
Because $\|\nabla H(z)\| \le \|\nabla H(0)\| + C\|z\|$, $\|\operatorname{Hess} H(z)\|_{\mathrm{op}} \le C$, and $e^{-H(z)} \le e^{-H(x_0)}$, the integrand and its first and second $x$-derivatives are bounded on any compact set of $(s, x) \in [0, \infty) \times \mathbb{R}^n$ by a constant times $(1 + \|w\|^2) g_1(w) \in L^1(\mathbb{R}^n)$. Dominated convergence yields joint continuity of $Z_s, \nabla Z_s, \operatorname{Hess} Z_s$ (and hence of $S_s, \nabla S_s, \operatorname{Hess} S_s$, since $Z_s > 0$) on $[0, \infty) \times \mathbb{R}^n$, together with, for $s > 0$,
$$\partial_i S_s(x) = \mathbb{E}_{\mu_s^x}[\partial_i H(y)], \qquad \partial_i \partial_j S_s(x) = \mathbb{E}_{\mu_s^x}[\partial_i \partial_j H(y)] - \operatorname{Cov}_{\mu_s^x}(\partial_i H(y), \partial_j H(y)).$$

(2) For $s > 0$, differentiating $S_s(x) = \frac{n}{2}\log(2\pi s) + \frac{\|x\|^2}{2s} - \log \int_{\mathbb{R}^n} e^{-\frac{\|y\|^2}{2s} + \frac{1}{s}\langle x, y\rangle - H(y)}\,dy$ twice in $x$ (justified by the same dominated convergence as in (1)) gives $\partial_i S_s(x) = s^{-1}(x_i - \mathbb{E}_{\mu_s^x}[y_i])$ and $\partial_i \partial_j S_s(x) = s^{-1}\delta_{ij} - s^{-2}\operatorname{Cov}_{\mu_s^x}(y_i, y_j)$.

(3) For $s = 0$, $|\partial_i \partial_j H(x)| \le C \le M_S$. For $s > 0$, apply Lemma 2.1 to $\Psi(y) := \frac{\|y - x\|^2}{2s} + H(y)$ with $D_- = (c + s^{-1})I_n$ and $D_+ = (C + s^{-1})I_n$. Since $0 < c \le C$ and $s^{-1} > 0$, we have $\frac{C + s^{-1}}{c + s^{-1}} \le \frac{C}{c}$ and $c + s^{-1} > c$. Thus, for the unique minimizer $z_*$ of $\Psi$,
$$\mathbb{E}_{\mu_s^x}[\|y - z_*\|^2] \le \frac{n}{c}\left(\frac{C}{c}\right)^{n/2}, \qquad \mathbb{E}_{\mu_s^x}[\|y - z_*\|^k] \le \left(\frac{C}{c}\right)^{n/2} c^{-k/2} \mathbb{E}[\|\xi\|^k].$$
Each $\partial_i H$ is $C$-Lipschitz, so Cauchy–Schwarz and Lemma 2.1 give $|\operatorname{Cov}_{\mu_s^x}(\partial_i H(y), \partial_j H(y))| \le C^2 \frac{n}{c}(C/c)^{n/2}$, proving $|\partial_i \partial_j S_s(x)| \le M_S$. Furthermore, since $\nabla \Psi(z_*) = 0$, $\nabla \Psi(x) = \nabla H(x)$, and $\operatorname{Hess} \Psi \ge (c + s^{-1})I_n$,
$$(c + s^{-1})\|z_* - x\|^2 \le \langle \nabla \Psi(z_*) - \nabla \Psi(x), z_* - x \rangle = -\langle \nabla H(x), z_* - x \rangle \le \|\nabla H(x)\|\,\|z_* - x\|,$$
so $\|z_* - x\| \le c^{-1}(\|\nabla H(0)\| + C\|x\|)$. Since $1 + \|x - y\| \le 1 + \|x - z_*\| + \|y - z_*\|$, using $(a + d)^k \le 2^{k-1}(a^k + d^k)$ gives $\mathbb{E}_{\mu_s^x}[(1 + \|x - y\|)^k] \le C_k (1 + \|x\|)^k$.

(4) Fix any $T > s_0$ and work on $[s_0, T] \times \mathbb{R}^n \times S^{n-1}$, where $S^{n-1} := \{e \in \mathbb{R}^n : \|e\| = 1\}$. Set $u(s, x, e) := \langle e, (\operatorname{Hess} S_s(x)) e \rangle = \partial_e^2 S_s(x)$ and $q(s) := \frac{\rho}{1 + \rho(s - s_0)}$. By (3) and Cauchy–Schwarz, $|u(s, x, e)| \le n M_S =: M_0$, and since $\rho \le u(s_0, 0, e) \le M_0$, we have $0 \le q(s) \le M_0$. Also, by (1) and (3), $K_1 := \max(\sup_{s \in [s_0, T]} \|\nabla S_s(0)\|, n M_S) < \infty$ satisfies $\|\nabla S_s(x)\| \le K_1(1 + \|x\|)$ on $[s_0, T] \times \mathbb{R}^n$.

For each fixed $e \in S^{n-1}$ and $s \in (s_0, T]$, applying $\partial_e^2$ to $\partial_s S_s = \frac{1}{2}\Delta S_s - \frac{1}{2}\|\nabla S_s\|^2$ gives
$$\partial_s u = \frac{1}{2}\Delta_x u - \langle \nabla S_s, \nabla_x u \rangle - \|(\operatorname{Hess} S_s) e\|^2,$$
while $q'(s) = -q(s)^2$. Set $K := n + 3 K_1 + 2 M_0 + 1$, $\Phi(s, x) := e^{K(s - s_0)}(1 + \|x\|^2)$, and for any $\eta > 0$ define $\tilde u(s, x, e) := u(s, x, e) - q(s) + \eta \Phi(s, x)$. Suppose for contradiction that $E := \{(s, x, e) \in [s_0, T] \times \mathbb{R}^n \times S^{n-1} : \tilde u(s, x, e) \le 0\}$ is nonempty. Since $u - q \ge -2 M_0$ and $\Phi(s, x) \ge 1 + \|x\|^2$, every point of $E$ satisfies $\|x\|^2 \le 2 M_0 / \eta$. By (1), $\tilde u$ is continuous, so $E$ is compact; choose $(s_*, x_*, e_*) \in E$ minimizing $s$. At $s = s_0$ we have $\tilde u \ge \eta > 0$, so $s_* \in (s_0, T]$. By minimality of $s_*$ and continuity, $\tilde u(s, x, e) > 0$ for all $s \in [s_0, s_*)$, $\tilde u(s_*, x, e) \ge 0$ for all $(x, e) \in \mathbb{R}^n \times S^{n-1}$, and $\tilde u(s_*, x_*, e_*) = 0$. Consequently, at $(s_*, x_*, e_*)$:
- $\partial_s \tilde u \le 0$, $\nabla_x \tilde u = 0$, and $\Delta_x \tilde u \ge 0$;
- $e_*$ minimizes $e \mapsto \langle e, (\operatorname{Hess} S_{s_*}(x_*)) e \rangle$ over $S^{n-1}$, so $e_*$ is an eigenvector of the symmetric matrix $\operatorname{Hess} S_{s_*}(x_*)$ with eigenvalue $\lambda := u(s_*, x_*, e_*) = q(s_*) - r$, where $r := \eta \Phi(s_*, x_*) > 0$.

Hence $\|(\operatorname{Hess} S_{s_*}(x_*)) e_*\|^2 = \lambda^2$, and $-\lambda^2 - q'(s_*) = q(s_*)^2 - \lambda^2 = r(q(s_*) + \lambda) \ge -2 M_0 r$. Moreover, $\partial_s \Phi = K\Phi$, $\frac{1}{2}\Delta_x \Phi = n e^{K(s-s_0)} \le n\Phi$, and $|\langle \nabla S_s, \nabla_x \Phi \rangle| \le 2 K_1 (1 + \|x\|)\|x\| e^{K(s-s_0)} \le 3 K_1 \Phi$ (since $2\|x\| \le 1 + \|x\|^2$). Evaluating at $(s_*, x_*, e_*)$ yields
$$0 \ge \partial_s \tilde u - \frac{1}{2}\Delta_x \tilde u + \langle \nabla S_{s_*}, \nabla_x \tilde u \rangle = \eta\left(\partial_s \Phi - \frac{1}{2}\Delta_x \Phi + \langle \nabla S_{s_*}, \nabla_x \Phi \rangle\right) - \lambda^2 - q'(s_*)$$
$$\ge r(K - n - 3 K_1 - 2 M_0) = r > 0,$$
a contradiction. Thus $\tilde u > 0$ everywhere; letting $\eta \downarrow 0$ and noting $T > s_0$ was arbitrary proves (4). $\square$

**Proposition 2.3 (Polchinski log-Sobolev inequality from convexity at one scale).** *Let $H \in C^\infty(\mathbb{R}^n)$ satisfy $c I_n \le \operatorname{Hess} H \le C I_n$ ($0 < c \le C < \infty$), and let $\nu_H(dy) \propto e^{-H(y)}\,dy$. Suppose there exist $t_0 \ge 0$ and $m^2 > 0$ such that $\operatorname{Hess} S_{t_0}(x) \ge m^2 I_n$ for all $x \in \mathbb{R}^n$. Then for every $F = a + f$ with $a > 0$, $f \in C_c^\infty(\mathbb{R}^n)$, and $f \ge 0$,*
$$\operatorname{Ent}_{\nu_H}(F) \le 2\left(t_0 + \frac{1}{m^2}\right) \mathbb{E}_{\nu_H}\!\left[\|\nabla \sqrt{F}\|^2\right].$$
*In particular (taking $t_0 = 0$ and $m^2 = c$), $\operatorname{Ent}_{\nu_H}(F) \le \frac{2}{c}\,\mathbb{E}_{\nu_H}[\|\nabla \sqrt{F}\|^2]$.*

*Proof.* Set $B := a + \|f\|_\infty$, so $0 < a \le F \le B$. For $0 \le s < t$ and any measurable $G : \mathbb{R}^n \to \mathbb{R}$ of at most polynomial growth, define
$$P_{s, t} G(x) := \frac{1}{Z_t(x)} \int_{\mathbb{R}^n} g_{t - s}(x - y) Z_s(y) G(y)\, dy,$$
so that $P_{0, t} G(x) = \mathbb{E}_{\mu_t^x}[G(y)]$ and $P_{s, t} 1 = 1$ (by definition for $s = 0$, and since $g_{t-s} * g_s = g_t$ for $s > 0$). Set $W_s(y) := \int_{\mathbb{R}^n} g_s(y - z) e^{-H(z)} f(z)\,dz$ and $G_s(y) := P_{0, s} F(y) = a + W_s(y)/Z_s(y)$ for $s > 0$, with $G_0 := F$. Then $a \le G_s(y) \le B$ everywhere. As in Lemma 2.2(1), $W_s \in C^\infty((0, \infty) \times \mathbb{R}^n)$ satisfies $\partial_s W_s = \frac{1}{2}\Delta W_s$, so $Z_s G_s = a Z_s + W_s$ satisfies $\partial_s(Z_s G_s) = \frac{1}{2}\Delta(Z_s G_s)$. Subtracting $G_s \partial_s Z_s = \frac{1}{2} G_s \Delta Z_s$ and using $\nabla Z_s = -Z_s \nabla S_s$ gives
$$\partial_s G_s = L_s G_s, \qquad L_s g := \frac{1}{2}\Delta g - \langle \nabla S_s, \nabla g \rangle.$$

Fix $T > t_0$, and let $\delta$ satisfy $0 < \delta < \min(t_0, T - t_0)$ if $t_0 > 0$, or $0 < \delta < T/2$ if $t_0 = 0$ (in both cases $\delta < T/2$). For any multi-index $\alpha$ with $|\alpha| \le 3$ and any $s \in [\delta, T]$, we have $|\partial_y^\alpha g_s(y - z)| \le C_{\alpha, \delta}(1 + \|y - z\|)^{|\alpha|} g_s(y - z)$. Since $0 \le f \le B - a$, Lemma 2.2(3) gives
$$\frac{|\partial_y^\alpha Z_s(y)|}{Z_s(y)} \le C_{\alpha, \delta} \mathbb{E}_{\mu_s^y}[(1 + \|y - z\|)^{|\alpha|}] \le C'_{\alpha, \delta}(1 + \|y\|)^{|\alpha|}, \qquad \frac{|\partial_y^\alpha W_s(y)|}{Z_s(y)} \le (B - a) C'_{\alpha, \delta}(1 + \|y\|)^{|\alpha|},$$
uniformly in $s \in [\delta, T]$ and $y \in \mathbb{R}^n$. By the Leibniz and quotient rules (and $\nabla S_s = -(\nabla Z_s)/Z_s$), for $1 \le |\alpha| \le 3$ both $|\partial_y^\alpha G_s(y)|$ and $|\partial_y^\alpha S_s(y)|$ are bounded by $C_\delta(1 + \|y\|)^{|\alpha|}$ uniformly on $[\delta, T] \times \mathbb{R}^n$.

Consider any $\Psi_s \in C^\infty((0, \infty) \times \mathbb{R}^n)$ such that $\Psi_s, \nabla \Psi_s, \Delta \Psi_s, \partial_s \Psi_s$ are bounded by $C'_\delta(1 + \|y\|)^4$ uniformly on $[\delta, T] \times \mathbb{R}^n$. For $s \in [\delta, T - \delta]$, we have $T - s \in [\delta, T]$, so $g_{T-s}(y)$ and its derivatives $\partial_s g_{T-s}(y), \nabla g_{T-s}(y), \Delta g_{T-s}(y)$ are bounded by $C_{\delta, T}(1 + \|y\|)^2 e^{-\|y\|^2/(2T)}$, while $Z_s(y) \le e^{-H(x_0)}$ and $|\partial_y^\alpha Z_s(y)| \le C'_{\alpha, \delta} e^{-H(x_0)}(1 + \|y\|)^{|\alpha|}$ for $|\alpha| \le 2$. Differentiating under the integral sign (by dominated convergence), using $\partial_s g_{T-s} = -\frac{1}{2}\Delta_y g_{T-s}$ and $\partial_s Z_s = \frac{1}{2}\Delta Z_s$, and applying Green's second identity on $\{\|y\| \le R\}$ with $R \to \infty$ (the boundary flux is $O(R^{n+6} e^{-R^2/(2T)}) \to 0$), we obtain for all $s \in [\delta, T - \delta]$:
$$Z_T(0) \frac{d}{ds} P_{s, T} \Psi_s(0) = \int_{\mathbb{R}^n} g_{T-s}(y)\left[-\frac{1}{2}\Delta(Z_s \Psi_s) + \frac{1}{2}(\Delta Z_s)\Psi_s + Z_s \partial_s \Psi_s\right](y)\, dy.$$
Since $-\frac{1}{2}\Delta(Z_s \Psi_s) + \frac{1}{2}(\Delta Z_s)\Psi_s = -\frac{1}{2} Z_s \Delta \Psi_s - \langle \nabla Z_s, \nabla \Psi_s \rangle = -Z_s L_s \Psi_s$, this gives
$$\frac{d}{ds} P_{s, T} \Psi_s(0) = P_{s, T}(\partial_s \Psi_s - L_s \Psi_s)(0), \qquad s \in [\delta, T - \delta].$$

Because $a \le G_s \le B$ and $\partial_s G_s = L_s G_s$, both $\Psi_s^{(1)} := G_s \log G_s$ and $\Psi_s^{(2)} := \|\nabla G_s\|^2 / G_s$ satisfy the $O((1 + \|y\|)^4)$ bound above. Write $h_s := \log G_s$, so $G_s = e^{h_s}$, $\Psi_s^{(2)} = e^{h_s}\|\nabla h_s\|^2$, and $\partial_s h_s = e^{-h_s} L_s(e^{h_s}) = \frac{1}{2}\Delta h_s + \frac{1}{2}\|\nabla h_s\|^2 - \langle \nabla S_s, \nabla h_s \rangle$. Define $\mathcal{I}(s) := P_{s, T} \Psi_s^{(2)}(0) \ge 0$.
1. For $\Psi_s^{(1)}$: $\partial_s(G_s \log G_s) = (\log G_s + 1) L_s G_s$ and $L_s(G_s \log G_s) = (\log G_s + 1) L_s G_s + \frac{1}{2}\|\nabla G_s\|^2 / G_s$, so
   $$\frac{d}{ds} P_{s, T}(G_s \log G_s)(0) = -\frac{1}{2} \mathcal{I}(s).$$
2. For $\Psi_s^{(2)}$: expanding the derivatives gives
   $$\begin{aligned}
   \partial_s(e^{h_s}\|\nabla h_s\|^2) &= (L_s e^{h_s})\|\nabla h_s\|^2 + e^{h_s}\bigl(\langle \nabla h_s, \nabla \Delta h_s \rangle + \langle \nabla h_s, \nabla(\|\nabla h_s\|^2) \rangle \\
   &\qquad - 2\langle \nabla h_s, (\operatorname{Hess} S_s)\nabla h_s \rangle - \langle \nabla S_s, \nabla(\|\nabla h_s\|^2) \rangle\bigr), \\
   L_s(e^{h_s}\|\nabla h_s\|^2) &= (L_s e^{h_s})\|\nabla h_s\|^2 + e^{h_s}\bigl(\langle \nabla h_s, \nabla \Delta h_s \rangle + \|\operatorname{Hess} h_s\|_{\mathrm{HS}}^2 \\
   &\qquad - \langle \nabla S_s, \nabla(\|\nabla h_s\|^2) \rangle + \langle \nabla h_s, \nabla(\|\nabla h_s\|^2) \rangle\bigr),
   \end{aligned}$$
   where $\|\operatorname{Hess} h_s\|_{\mathrm{HS}}^2 := \sum_{i, j = 1}^n (\partial_i \partial_j h_s)^2 \ge 0$. Subtracting yields
   $$\mathcal{I}'(s) = -P_{s, T}\!\left[e^{h_s}\!\left(\|\operatorname{Hess} h_s\|_{\mathrm{HS}}^2 + 2\langle \nabla h_s, (\operatorname{Hess} S_s)\nabla h_s \rangle\right)\right](0).$$

By Lemma 2.2(4) applied at $s_0 = 0$ (with $\rho = c > 0$) and at $s_0 = t_0$ (with $\rho = m^2$), we have $\operatorname{Hess} S_s \ge 0$ for all $s \ge 0$ and $\operatorname{Hess} S_s \ge \frac{m^2}{1 + m^2(s - t_0)} I_n$ for all $s \ge t_0$. Thus $\mathcal{I}'(s) \le 0$ on $[\delta, T - \delta]$, and on $[\max(\delta, t_0), T - \delta]$ we have
$$\frac{d}{ds}\!\left[\bigl(1 + m^2(s - t_0)\bigr)^2 \mathcal{I}(s)\right] = \bigl(1 + m^2(s - t_0)\bigr)^2 \left(\mathcal{I}'(s) + \frac{2 m^2}{1 + m^2(s - t_0)} \mathcal{I}(s)\right) \le 0.$$
Set $s_1 := \max(\delta, t_0)$. Then $\mathcal{I}(s) \le \mathcal{I}(\delta)$ for $s \in [\delta, s_1]$, and $\mathcal{I}(s) \le \frac{(1 + m^2(s_1 - t_0))^2}{(1 + m^2(s - t_0))^2} \mathcal{I}(\delta)$ for $s \in [s_1, T - \delta]$. Integrating $\frac{d}{ds} P_{s, T}(G_s \log G_s)(0) = -\frac{1}{2}\mathcal{I}(s)$ over $[\delta, T - \delta]$ gives
$$P_{\delta, T}(G_\delta \log G_\delta)(0) - P_{T-\delta, T}(G_{T-\delta} \log G_{T-\delta})(0) \le \frac{1}{2}\left(t_0 + \frac{1 + m^2(s_1 - t_0)}{m^2}\right) \mathcal{I}(\delta),$$
since $\int_{s_1}^\infty (1 + m^2(s - t_0))^{-2}\,ds = [m^2(1 + m^2(s_1 - t_0))]^{-1}$ and $s_1 - \delta \le t_0$.

We now pass to the limit $\delta \downarrow 0$. Note $s_1 - t_0 \to 0$.
- Since $G_\delta(y) = \frac{\int g_1(w) e^{-H(y+\sqrt{\delta}w)} F(y+\sqrt{\delta}w)\,dw}{\int g_1(w) e^{-H(y+\sqrt{\delta}w)}\,dw} \to F(y)$ and $Z_\delta(y) \to Z_0(y)$ pointwise, while $G_\delta \in [a, B]$, $Z_\delta \le e^{-H(x_0)}$, and $g_{T-\delta}(y) \le (\pi T)^{-n/2} e^{-\|y\|^2/(2T)}$, dominated convergence gives $P_{\delta, T}(G_\delta \log G_\delta)(0) \to P_{0, T}(F \log F)(0) = \mathbb{E}_{\mu_T^0}[F \log F]$.
- Substituting $y = \sqrt{\delta}\,w$ gives
  $$P_{T-\delta, T}(G_{T-\delta}\log G_{T-\delta})(0) = \frac{1}{Z_T(0)} \int_{\mathbb{R}^n} g_1(w) Z_{T-\delta}(\sqrt{\delta}\,w) (G_{T-\delta}\log G_{T-\delta})(\sqrt{\delta}\,w)\,dw,$$
  which converges to $G_T(0)\log G_T(0) = \mathbb{E}_{\mu_T^0}[F]\log \mathbb{E}_{\mu_T^0}[F]$ by continuity at $(T, 0)$ and dominated convergence.
- Differentiating the shifted representation of $G_\delta(y)$ in $y$ (justified by dominated convergence as in Lemma 2.2(1)) gives $\partial_i G_\delta(y) = \mathbb{E}_{\mu_\delta^y}[\partial_i F(z)] - \operatorname{Cov}_{\mu_\delta^y}(F(z), \partial_i H(z))$. By Cauchy–Schwarz and the variance bound in Lemma 2.2(3),
  $$|\partial_i G_\delta(y)| \le \|\nabla F\|_\infty + (B - a) C \sqrt{\frac{n}{c}\left(\frac{C}{c}\right)^{n/2}}$$
  uniformly in $\delta > 0$ and $y \in \mathbb{R}^n$, while $\partial_i G_\delta(y) \to \partial_i F(y)$ pointwise as $\delta \downarrow 0$ by dominated convergence in $w$. Since $G_\delta \ge a$, dominated convergence yields $\mathcal{I}(\delta) \to \mathbb{E}_{\mu_T^0}[\|\nabla F\|^2 / F] = 4 \mathbb{E}_{\mu_T^0}[\|\nabla \sqrt{F}\|^2]$.

Hence $\operatorname{Ent}_{\mu_T^0}(F) \le 2(t_0 + m^{-2}) \mathbb{E}_{\mu_T^0}[\|\nabla \sqrt{F}\|^2]$ for every $T > t_0$. Since $\mu_T^0(dy) \propto e^{-\|y\|^2/(2T) - H(y)}\,dy$ with $e^{-\|y\|^2/(2T)} \le 1$, $e^{-H} \in L^1(\mathbb{R}^n)$, and $F, F\log F, \|\nabla \sqrt{F}\|^2$ all bounded, letting $T \to \infty$ by dominated convergence yields the claim. $\square$

*Remark 2.1 (Relation to Pauli–Villars).* When $H(\sigma) = \frac{1}{2}\langle \sigma, A\sigma \rangle + V(\sigma)$ with $A$ symmetric positive semidefinite and $t > 0$, the identity
$$\langle \varphi, A(tA + I_n)\varphi \rangle + \langle \sigma - \varphi, (A + t^{-1} I_n)(\sigma - \varphi) \rangle = \frac{1}{t}\|(tA + I_n)\varphi - \sigma\|^2 + \langle \sigma, A\sigma \rangle$$
shows that under $\psi = (tA + I_n)\varphi$, the isotropic convolution potential $S_t(\psi)$ coincides (up to an additive constant) with the Pauli–Villars renormalized action of [ABBD26a, (2.18)], and $\mu_t^\psi$ coincides with its fluctuation measure, without requiring $A$ to be invertible.

**Lemma 2.4 (Extension to general $C^1$ functions).** *Let $\pi$ be a Borel probability measure on $\mathbb{R}^n$ and $\rho > 0$. Suppose $\operatorname{Ent}_\pi(F) \le \frac{2}{\rho}\mathbb{E}_\pi[\|\nabla \sqrt{F}\|^2]$ holds for every $F = a + f$ with $a > 0$, $f \in C_c^\infty(\mathbb{R}^n)$, and $f \ge 0$. Then for every $F \in C^1(\mathbb{R}^n; [0, \infty))$ with $\mathbb{E}_\pi[F] < \infty$,*
$$\operatorname{Ent}_\pi(F) \le \frac{2}{\rho}\,\mathbb{E}_\pi\!\left[\frac{\|\nabla F\|^2}{4F}\mathbf{1}_{\{F > 0\}}\right].$$
*In particular, if $F > 0$ everywhere, the integrand on the right-hand side is $\|\nabla \sqrt{F}\|^2$; if $F \ge 0$, it equals $\|\nabla \sqrt{F}\|^2$ at every point where $\sqrt{F}$ is differentiable (and Lebesgue-almost everywhere whenever $\sqrt{F} \in W^{1,1}_{\mathrm{loc}}(\mathbb{R}^n)$).*

*Proof.* Write $D(x) := \frac{\|\nabla F(x)\|^2}{4F(x)}\mathbf{1}_{\{F(x) > 0\}}$. If $\mathbb{E}_\pi[F] = 0$ (so $F = 0$ $\pi$-a.e.) or $\mathbb{E}_\pi[D] = \infty$, the inequality is trivial; assume $0 < \mathbb{E}_\pi[F] < \infty$ and $\mathbb{E}_\pi[D] < \infty$. Fix $\delta \in (0, 1)$ and $B > 1$. Choose $\theta_B \in C^\infty([0, \infty))$ such that $\theta_B(r) = r$ for $0 \le r \le B$, $0 \le \theta_B'(r) \le 1$ for all $r \ge 0$, and $\theta_B'(r) = 0$ for $r \ge B + 1$ (obtained by integrating a smooth cutoff from $1$ on $[0, B]$ to $0$ on $[B + 1, \infty)$). Then $\theta_B(r) \le \min(r, B + 1)$ for all $r \ge 0$. Set $g_{\delta, B}(x) := \theta_B(\sqrt{F(x) + \delta}) \in C^1(\mathbb{R}^n)$. Then $\sqrt{\delta} \le g_{\delta, B}(x) \le \min(\sqrt{F(x) + \delta}, B + 1)$. At any $x$ with $F(x) = 0$, $F$ attains a global minimum, so $\nabla F(x) = 0$; hence for all $x \in \mathbb{R}^n$,
$$\|\nabla g_{\delta, B}(x)\|^2 \le \frac{\|\nabla F(x)\|^2}{4(F(x) + \delta)} \le D(x).$$

Next, choose $\zeta \in C_c^\infty(\mathbb{R}^n)$ with $0 \le \zeta \le 1$, $\zeta(x) = 1$ for $\|x\| \le 1$, and $\zeta(x) = 0$ for $\|x\| \ge 2$. For $K \ge 1$, set $u_K(x) := \zeta(x/K)(g_{\delta, B}(x) - \sqrt{\delta}) \in C_c^1(\mathbb{R}^n)$, so $0 \le u_K \le B + 1$. Let $\omega \in C_c^\infty(\mathbb{R}^n)$ be a nonnegative function supported in $\{\|x\| \le 1\}$ with $\int \omega = 1$, and set $\omega_j(x) := j^n \omega(jx)$ and $u_{K, j} := \omega_j * u_K \in C_c^\infty(\mathbb{R}^n)$ for $j \in \mathbb{Z}_{\ge 1}$. Then $u_{K, j} \ge 0$, and $F_{K, j} := (\sqrt{\delta} + u_{K, j})^2 = \delta + (2\sqrt{\delta}\,u_{K, j} + u_{K, j}^2)$ is of the required form, so
$$\operatorname{Ent}_\pi(F_{K, j}) \le \frac{2}{\rho}\,\mathbb{E}_\pi[\|\nabla u_{K, j}\|^2].$$
As $j \to \infty$, $u_{K, j} \to u_K$ and $\nabla u_{K, j} = \omega_j * \nabla u_K \to \nabla u_K$ uniformly on $\mathbb{R}^n$, so letting $j \to \infty$ gives $\operatorname{Ent}_\pi((\sqrt{\delta} + u_K)^2) \le \frac{2}{\rho}\mathbb{E}_\pi[\|\nabla u_K\|^2]$. As $K \to \infty$, $\sqrt{\delta} + u_K \to g_{\delta, B}$ pointwise with $\delta \le (\sqrt{\delta} + u_K)^2 \le (B + 1)^2$, and $\nabla u_K(x) = \zeta(x/K)\nabla g_{\delta, B}(x) + K^{-1}(g_{\delta, B}(x) - \sqrt{\delta})\nabla \zeta(x/K) \to \nabla g_{\delta, B}(x)$ pointwise with $\|\nabla u_K\|^2 \le 2 D + 2(B + 1)^2 \|\nabla \zeta\|_\infty^2 \in L^1(\pi)$. Dominated convergence yields
$$\operatorname{Ent}_\pi(g_{\delta, B}^2) \le \frac{2}{\rho}\,\mathbb{E}_\pi[\|\nabla g_{\delta, B}\|^2] \le \frac{2}{\rho}\,\mathbb{E}_\pi[D].$$

Now let $B \to \infty$ with $\delta$ fixed. Since $0 \le g_{\delta, B}^2 \le F + \delta \in L^1(\pi)$ and $g_{\delta, B}^2 \to F + \delta$ pointwise, $\mathbb{E}_\pi[g_{\delta, B}^2] \to \mathbb{E}_\pi[F + \delta]$ by dominated convergence. Since $r \log r + e^{-1} \ge 0$ for all $r \ge 0$, Fatou's lemma gives
$$\mathbb{E}_\pi[(F + \delta)\log(F + \delta) + e^{-1}] \le \liminf_{B \to \infty} \mathbb{E}_\pi[g_{\delta, B}^2 \log(g_{\delta, B}^2) + e^{-1}],$$
and subtracting $e^{-1} + \mathbb{E}_\pi[F + \delta]\log \mathbb{E}_\pi[F + \delta]$ yields $\operatorname{Ent}_\pi(F + \delta) \le \frac{2}{\rho}\mathbb{E}_\pi[D]$. Finally, letting $\delta \downarrow 0$ with the same dominated convergence ($0 \le F + \delta \le F + 1 \in L^1(\pi)$, $\mathbb{E}_\pi[F] > 0$) and Fatou's lemma for $(F + \delta)\log(F + \delta) + e^{-1} \ge 0$ yields $\operatorname{Ent}_\pi(F) \le \frac{2}{\rho}\mathbb{E}_\pi[D]$. For the final remark, if $F(x) = 0$ and $\sqrt{F}$ is differentiable at $x$, then $x$ is a global minimum of $\sqrt{F}$, so $\nabla \sqrt{F}(x) = 0$ and $\|\nabla \sqrt{F}(x)\|^2 = 0 = D(x)$; if $u := \sqrt{F} \in W^{1,1}_{\mathrm{loc}}(\mathbb{R}^n)$, then for $h_\eta(r) := r^2/(r + \eta)$ ($\eta > 0$, so $0 \le r - h_\eta(r) \le \eta$ and $h_\eta'(r) = 1 - \eta^2/(r + \eta)^2 \in [0, 1)$ on $[0, \infty)$), mollifying $u_j := \omega_j * u \ge 0$ (which converges to the continuous function $u$ locally uniformly with $\partial_i u_j = \omega_j * \partial_i u \to \partial_i u$ in $L^1_{\mathrm{loc}}$) yields $\int h_\eta(u)\,\partial_i \psi = -\int h_\eta'(u)\,(\partial_i u)\,\psi$ for every $\psi \in C_c^\infty(\mathbb{R}^n)$, and letting $\eta \downarrow 0$ by dominated convergence gives $\partial_i u = \mathbf{1}_{\{u > 0\}}\partial_i u$ Lebesgue-a.e., so the weak gradient vanishes Lebesgue-a.e. on $\{F = 0\}$ and agrees with $\frac{\nabla F}{2\sqrt{F}}$ on the open set $\{F > 0\}$. $\square$

---

## 3. FKG and Ding–Song–Sun inequalities and reduction to susceptibility

In this section we give a self-contained proof of pairwise FKG positivity and the Ding–Song–Sun inequality for smooth convex even GHS potentials with bounded second derivative, following [ABBD26b] (see also [Ho26] for a rank-one interpolation proof and [DSS23] for the original Ising result), and deduce the reduction of the unit-lattice log-Sobolev inequality to the massive susceptibility $\tilde\chi_\tau$.

**Lemma 3.1 (GHS difference inequality and smooth truncation).**
1. *Let $V \in C^2(\mathbb{R})$ be even with $V''$ nondecreasing on $[0, \infty)$. Then for all $g \in \mathbb{R}$ and $h \ge 0$,*
   $$V'(g + h) - V'(g - h) \ge V'(h) - V'(-h).$$
2. *For $b \in (0, 1)$, $\kappa > 0$, and $v(s) = \frac{\kappa}{4b^2}\cosh(2bs)$, there exists for every $R > 0$ an even function $v_R \in C^\infty(\mathbb{R})$ and a constant $M_R < \infty$ such that: $v_R''$ is nondecreasing on $[0, \infty)$; $\kappa \le v_R''(s) \le M_R$ for all $s \in \mathbb{R}$; $v_R(s) \ge \frac{\kappa}{2} s^2$ for all $s \in \mathbb{R}$; and $v_R(s) = v(s)$ for all $|s| \le R$.*

*Proof.* (1) Set $I_g := [g - h, g + h]$ and $I_0 := [-h, h]$. Both intervals have length $2h$, so
$$\bigl(V'(g + h) - V'(g - h)\bigr) - \bigl(V'(h) - V'(-h)\bigr) = \int_{I_g} \bigl(V''(s) - V''(h)\bigr)\, ds - \int_{I_0} \bigl(V''(s) - V''(h)\bigr)\, ds$$
$$= \int_{I_g \setminus I_0} \bigl(V''(s) - V''(h)\bigr)\, ds - \int_{I_0 \setminus I_g} \bigl(V''(s) - V''(h)\bigr)\, ds \ge 0,$$
because $V''(s) = V''(|s|)$ satisfies $V''(s) \ge V''(h)$ for $|s| > h$ and $V''(s) \le V''(h)$ for $|s| \le h$.

(2) Note $v(0) = \frac{\kappa}{4b^2} > 0$, $v'(0) = 0$, $v''(s) = \kappa \cosh(2bs)$ (so $v''(0) = \kappa$), and $v'''(s) = 2b\kappa \sinh(2bs)$, which is odd and nonnegative on $[0, \infty)$. Fix an even function $\chi \in C_c^\infty(\mathbb{R})$ with $0 \le \chi \le 1$, $\chi(r) = 1$ for $|r| \le 1$, and $\chi(r) = 0$ for $|r| \ge 2$. For $R > 0$, define $w_R(s) := v'''(s)\chi(s/R)$ (odd, $C^\infty$, nonnegative on $[0, \infty)$, vanishing for $|s| \ge 2R$), and set successively
$$v_R''(s) := \kappa + \int_0^s w_R(r)\, dr, \qquad v_R'(s) := \int_0^s v_R''(r)\, dr, \qquad v_R(s) := v(0) + \int_0^s v_R'(r)\, dr.$$
Then $v_R \in C^\infty(\mathbb{R})$, $v_R''$ is even and nondecreasing on $[0, \infty)$ with $\kappa \le v_R''(s) \le v_R''(2R) =: M_R$, $v_R'$ is odd, and $v_R$ is even. Integrating $v_R'' \ge \kappa$ twice yields $v_R(s) \ge v(0) + \frac{\kappa}{2}s^2 \ge \frac{\kappa}{2}s^2$. For $|s| \le R$, $w_R = v'''$ on $[-R, R]$, so $v_R(s) = v(s)$. $\square$

For a finite nonempty set $\Lambda$, a symmetric strictly positive definite matrix $A \in \mathbb{R}^{\Lambda \times \Lambda}$, and even potentials $V = (V_x)_{x \in \Lambda}$ with $V_x \in C^\infty(\mathbb{R})$ and $0 \le V_x'' \le M_V < \infty$, define for each external field $u \in \mathbb{R}^\Lambda$ the probability measure
$$\mu_{A, V}^u(d\sigma) \propto \exp\!\left(-\frac{1}{2}\langle \sigma, A\sigma \rangle + \langle \sigma, u \rangle - \sum_{x \in \Lambda} V_x(\sigma_x)\right) d\sigma.$$
We call $A$ *ferromagnetic* if $A_{xy} \le 0$ for all $x \ne y$. For any expectation $\langle \cdot \rangle$, write $\langle X; Y \rangle := \langle XY \rangle - \langle X \rangle \langle Y \rangle$.

Given $P \subseteq \Lambda$, set $P^c := \Lambda \setminus P$, $|w|_P^2 := \sum_{x \in P} w_x^2$, $\nabla_P := (\partial_x)_{x \in P}$, $\Delta_P := \sum_{x \in P} \partial_x^2$ (with empty sums equal to $0$), let $I_P$ be the diagonal matrix with entries $\mathbf{1}_{x \in P}$, and for $t > 0$ set $D_t^P := t^{-1} I_P + I_{P^c}$. Set
$$U_x(s) := V_x(s) - \frac{1}{2}s^2, \qquad F_0(\sigma) := \frac{1}{2}\langle \sigma, A\sigma \rangle + \sum_{x \in \Lambda} U_x(\sigma_x),$$
$$\alpha := \lambda_{\min}(A) > 0, \qquad \alpha' := \min(\alpha, 1) \in (0, 1], \qquad t_{\max} := \left(1 - \frac{\alpha'}{2}\right)^{-1} > 1, \qquad \beta := \|A\|_{\mathrm{op}} + M_V.$$
For $t \in (0, t_{\max})$ and $u \in \mathbb{R}^\Lambda$, define
$$z_t^{P, \Lambda}(u) := (2\pi t)^{-|P|/2} \int_{\mathbb{R}^\Lambda} \exp\!\left(-\frac{|\sigma - u|_P^2}{2t} - \frac{|\sigma - u|_{P^c}^2}{2} - F_0(\sigma)\right) d\sigma, \qquad v_t^{P, \Lambda}(u) := -\log z_t^{P, \Lambda}(u),$$
and denote by $\langle \cdot \rangle_{u, t}^{P, \Lambda}$ the expectation with respect to the probability measure on $\mathbb{R}^\Lambda$ whose density is proportional to the integrand of $z_t^{P, \Lambda}(u)$. For $t = 0$, define
$$z_0^{P, \Lambda}(u) := \int_{\mathbb{R}^{P^c}} \exp\!\left(-\frac{|\sigma_{P^c} - u_{P^c}|^2}{2} - F_0(u_P, \sigma_{P^c})\right) d\sigma_{P^c}, \qquad v_0^{P, \Lambda}(u) := -\log z_0^{P, \Lambda}(u),$$
understood as $z_0^{\Lambda, \Lambda}(u) := e^{-F_0(u)}$ and $v_0^{\Lambda, \Lambda}(u) := F_0(u)$ when $P = \Lambda$.

**Lemma 3.2 (Regularity and Hessian bound for $v_t^{P, \Lambda}$).** *Under the above assumptions on $(\Lambda, A, V)$ and any $P \subseteq \Lambda$:*
1. *For all $t \in (0, t_{\max})$ and $u \in \mathbb{R}^\Lambda$, $z_t^{P, \Lambda}(u) \in (0, \infty)$, $v_t^{P, \Lambda} \in C^\infty((0, t_{\max}) \times \mathbb{R}^\Lambda)$ is even in $u$, and*
   $$\partial_t v_t^{P, \Lambda} = \frac{1}{2}\Delta_P v_t^{P, \Lambda} - \frac{1}{2}\|\nabla_P v_t^{P, \Lambda}\|^2.$$
2. *For all $t \in (0, 1]$ and $u \in \mathbb{R}^\Lambda$, the measure $\langle \cdot \rangle_{u, t}^{P, \Lambda}$ equals $\mu_{A + (t^{-1}-1)I_P, V}^{D_t^P u}$, and for all $x, y \in \Lambda$,*
   $$\partial_{u_x} v_t^{P, \Lambda}(u) = (D_t^P)_{xx}\bigl(u_x - \langle \sigma_x \rangle_{u, t}^{P, \Lambda}\bigr), \qquad \partial_{u_x}\partial_{u_y} v_t^{P, \Lambda}(u) = (D_t^P)_{xx}\delta_{xy} - (D_t^P)_{xx}(D_t^P)_{yy}\langle \sigma_x; \sigma_y \rangle_{u, t}^{P, \Lambda}.$$
3. *The functions $v_t^{P, \Lambda}$, $\nabla v_t^{P, \Lambda}$, and $\operatorname{Hess} v_t^{P, \Lambda}$ are jointly continuous on $[0, 1] \times \mathbb{R}^\Lambda$. Moreover, setting*
   $$M_2 := (\beta + 1) + (\beta + 1)^2 \frac{|\Lambda|}{\alpha}\left(\frac{\beta}{\alpha}\right)^{|\Lambda|/2},$$
   *we have $|\partial_{u_x}\partial_{u_y} v_t^{P, \Lambda}(u)| \le M_2$ and $\|\nabla v_t^{P, \Lambda}(u)\| \le M_2 |\Lambda|\,\|u\|$ for all $(t, u) \in [0, 1] \times \mathbb{R}^\Lambda$ and $x, y \in \Lambda$.*

*Proof.* Since each $V_x$ is even with $V_x'' \ge 0$, we have $V_x'(0) = 0$ and $V_x(s) \ge V_x(0)$; set $V_{\min} := \sum_{x \in \Lambda} V_x(0)$. Also $\langle \sigma, A\sigma \rangle \ge \alpha' \|\sigma\|^2$.

(1) For $t \in (0, t_{\max})$, we have $t^{-1} - 1 + \alpha' > \alpha'/2$ and $\alpha' > \alpha'/2$, so
$$\frac{|\sigma - u|_P^2}{2t} + \frac{|\sigma - u|_{P^c}^2}{2} + F_0(\sigma) \ge \frac{\alpha'}{4}\|\sigma\|^2 - \langle D_t^P u, \sigma \rangle + V_{\min} \ge \frac{\alpha'}{8}\|\sigma\|^2 - \frac{2}{\alpha'}\|D_t^P u\|^2 + V_{\min}.$$
On any compact subset of $(0, t_{\max}) \times \mathbb{R}^\Lambda$, every $(t, u)$-derivative of the integrand of $z_t^{P, \Lambda}(u)$ is therefore dominated by a polynomial in $\|\sigma\|$ times $e^{-\frac{\alpha'}{8}\|\sigma\|^2} \in L^1(\mathbb{R}^\Lambda)$. By dominated convergence, $z_t^{P, \Lambda} \in C^\infty((0, t_{\max}) \times \mathbb{R}^\Lambda)$ with $z_t^{P, \Lambda} > 0$, and differentiating the $|P|$-dimensional heat kernel $(2\pi t)^{-|P|/2} e^{-|\sigma - u|_P^2/(2t)}$ gives $\partial_t z_t^{P, \Lambda} = \frac{1}{2}\Delta_P z_t^{P, \Lambda}$ (trivially $0 = 0$ if $P = \emptyset$). Setting $z_t^{P, \Lambda} = e^{-v_t^{P, \Lambda}}$ yields the PDE for $v_t^{P, \Lambda}$. Substituting $\sigma \mapsto -\sigma$ shows $v_t^{P, \Lambda}(-u) = v_t^{P, \Lambda}(u)$.

(2) Expanding $\frac{1}{2}\langle \sigma - u, D_t^P(\sigma - u)\rangle + F_0(\sigma) = \frac{1}{2}\langle u, D_t^P u\rangle + \frac{1}{2}\langle \sigma, (A + (t^{-1}-1)I_P)\sigma\rangle - \langle \sigma, D_t^P u\rangle + \sum_x V_x(\sigma_x)$ identifies $\langle \cdot \rangle_{u, t}^{P, \Lambda}$ with $\mu_{A + (t^{-1}-1)I_P, V}^{D_t^P u}$ (note $t^{-1} - 1 \ge 0$ for $t \in (0, 1]$). Differentiating $v_t^{P, \Lambda}(u) = \frac{|P|}{2}\log(2\pi t) + \frac{1}{2}\langle u, D_t^P u\rangle - \log \int \exp(-\frac{1}{2}\langle \sigma, (A + (t^{-1}-1)I_P)\sigma\rangle + \langle \sigma, D_t^P u\rangle - \sum_x V_x(\sigma_x))\,d\sigma$ once and twice in $u$ gives the two derivative formulas.

(3) For $t \in [0, 1]$, define the diagonal operator $T_t := \sqrt{t}\, I_P + I_{P^c}$. Substituting $\sigma = u + T_t w$ for $t \in (0, 1]$ (and integrating out the standard Gaussian factor $(2\pi)^{-|P|/2} e^{-|w|_P^2/2}$ at $t = 0$) gives, for all $t \in [0, 1]$,
$$z_t^{P, \Lambda}(u) = (2\pi)^{-|P|/2} \int_{\mathbb{R}^\Lambda} \exp\!\left(-\frac{\|w\|^2}{2} - F_0(u + T_t w)\right) dw.$$
Since $\|T_t w\| \le \|w\|$, Young's inequality gives $\|u + T_t w\|^2 \le (1 + \frac{\alpha'}{2})\|w\|^2 + (1 + \frac{2}{\alpha'})\|u\|^2$. Because $1 - \alpha' \in [0, 1)$ and $(1 - \alpha')(1 + \frac{\alpha'}{2}) = 1 - \frac{\alpha'}{2} - \frac{(\alpha')^2}{2} \le 1 - \frac{\alpha'}{2}$, we obtain
$$\frac{\|w\|^2}{2} + F_0(u + T_t w) \ge \frac{\|w\|^2}{2} - \frac{1 - \alpha'}{2}\|u + T_t w\|^2 + V_{\min} \ge \frac{\alpha'}{4}\|w\|^2 - \frac{1}{2}\left(1 + \frac{2}{\alpha'}\right)\|u\|^2 + V_{\min}.$$
Furthermore, $\operatorname{Hess} F_0(\sigma) = A + \operatorname{diag}(V_x''(\sigma_x) - 1)$ satisfies $\|\operatorname{Hess} F_0(\sigma)\|_{\mathrm{op}} \le \|A\|_{\mathrm{op}} + \max(M_V, 1) \le \beta + 1$, and $\nabla F_0(0) = 0$, so $\|\nabla F_0(\sigma)\| \le (\beta + 1)\|\sigma\|$. Thus on any compact subset of $[0, 1] \times \mathbb{R}^\Lambda$, the integrand and its first and second $u$-derivatives are bounded by a constant times $(1 + \|w\|^2) e^{-\frac{\alpha'}{4}\|w\|^2} \in L^1(\mathbb{R}^\Lambda)$. Dominated convergence gives joint continuity of $v_t^{P, \Lambda}, \nabla v_t^{P, \Lambda}, \operatorname{Hess} v_t^{P, \Lambda}$ on $[0, 1] \times \mathbb{R}^\Lambda$ and, for $t \in (0, 1]$,
$$\partial_{u_x}\partial_{u_y} v_t^{P, \Lambda}(u) = \langle \partial_x \partial_y F_0(\sigma) \rangle_{u, t}^{P, \Lambda} - \langle \partial_x F_0(\sigma); \partial_y F_0(\sigma) \rangle_{u, t}^{P, \Lambda}.$$
For $t \in (0, 1]$, apply Lemma 2.1 to $\Psi(\sigma) := \frac{1}{2}\langle \sigma - u, D_t^P(\sigma - u)\rangle + F_0(\sigma)$ with $D_- := (t^{-1} - 1)I_P + \alpha I_\Lambda$ and $D_+ := (t^{-1} - 1)I_P + \beta I_\Lambda$. Since $t^{-1} - 1 \ge 0$ and $0 < \alpha \le \beta$, we have $\frac{t^{-1} - 1 + \beta}{t^{-1} - 1 + \alpha} \le \frac{\beta}{\alpha}$, so $\det D_+ / \det D_- \le (\beta/\alpha)^{|\Lambda|}$ and $\operatorname{tr}(D_-^{-1}) \le |\Lambda|/\alpha$. Each $\partial_x F_0$ is $(\beta + 1)$-Lipschitz, so Cauchy–Schwarz and Lemma 2.1 give $|\partial_{u_x}\partial_{u_y} v_t^{P, \Lambda}(u)| \le M_2$ for all $t \in (0, 1]$, and hence also at $t = 0$ by continuity. Since $v_t^{P, \Lambda}$ is even, $\nabla v_t^{P, \Lambda}(0) = 0$; hence $|\partial_{u_x} v_t^{P, \Lambda}(u)| = |\int_0^1 \sum_y \partial_{u_x}\partial_{u_y} v_t^{P, \Lambda}(\theta u) u_y\,d\theta| \le M_2 \sqrt{|\Lambda|}\,\|u\|$, and summing squares over $x \in \Lambda$ yields $\|\nabla v_t^{P, \Lambda}(u)\| \le M_2 |\Lambda|\,\|u\|$. $\square$

**Lemma 3.3 (Pairwise FKG positivity).** *Let $(\Lambda, A, V)$ be as in Lemma 3.2, and assume $A$ is ferromagnetic. Then for all $u \in \mathbb{R}^\Lambda$ and all $x, y \in \Lambda$,*
$$\operatorname{Cov}_{\mu_{A, V}^u}(\sigma_x, \sigma_y) \ge 0.$$

*Proof.* If $x = y$, the covariance is a variance and hence nonnegative. Assume $|\Lambda| \ge 2$, write $v_t := v_t^{\Lambda, \Lambda}$, and for distinct $x, y \in \Lambda$ set $M_{xy}(t, u) := -\partial_{u_x}\partial_{u_y} v_t(u)$. By Lemma 3.2, each $M_{xy}$ is continuous on $[0, 1] \times \mathbb{R}^\Lambda$, smooth on $(0, t_{\max}) \times \mathbb{R}^\Lambda$, and satisfies $|M_{xy}(t, u)| \le M_2$, while $|\partial_{u_x}^2 v_t(u)| \le M_2$ and $\|\nabla v_t(u)\| \le M_2 |\Lambda|\,\|u\|$. At $t = 0$, $M_{xy}(0, u) = -\partial_x\partial_y F_0(u) = -A_{xy} \ge 0$. Applying $-\partial_{u_x}\partial_{u_y}$ to $\partial_t v_t = \frac{1}{2}\Delta v_t - \frac{1}{2}\sum_{z \in \Lambda} (\partial_{u_z} v_t)^2$ gives, for $t \in (0, 1]$ and $x \ne y$,
$$\partial_t M_{xy} = \frac{1}{2}\Delta M_{xy} - \langle \nabla v_t, \nabla M_{xy} \rangle - (\partial_{u_x}^2 v_t + \partial_{u_y}^2 v_t) M_{xy} + \sum_{z \in \Lambda \setminus \{x, y\}} M_{xz} M_{zy}.$$

Set $K := |\Lambda| + 5 M_2 |\Lambda| + 2 M_2 + 1$, $\Phi(t, u) := e^{Kt}(1 + \|u\|^2)$, and for $\eta > 0$ define $\widetilde M_{xy}(t, u) := M_{xy}(t, u) + \eta \Phi(t, u)$. Let $\mathcal{P} := \{(x, y) \in \Lambda^2 : x \ne y\}$ and suppose for contradiction that $E := \{(t, u, x, y) \in [0, 1] \times \mathbb{R}^\Lambda \times \mathcal{P} : \widetilde M_{xy}(t, u) \le 0\}$ is nonempty. Since $M_{xy} \ge -M_2$, every element of $E$ satisfies $\|u\|^2 \le M_2/\eta$, so $E$ is compact. Choose $(t_*, u_*, x, y) \in E$ minimizing $t$. Since $\widetilde M_{xy}(0, u) \ge \eta > 0$, we have $t_* \in (0, 1]$. By minimality of $t_*$ and continuity, $\widetilde M_{x' y'}(t_*, u) \ge 0$ for all $(x', y') \in \mathcal{P}$ and $u \in \mathbb{R}^\Lambda$, while $\widetilde M_{xy}(t_*, u_*) = 0$. Thus $r := \eta \Phi(t_*, u_*) = -M_{xy}(t_*, u_*) \in (0, M_2]$, and at $(t_*, u_*)$ we have $\partial_t \widetilde M_{xy} \le 0$, $\nabla \widetilde M_{xy} = 0$, and $\Delta \widetilde M_{xy} \ge 0$. For every $z \in \Lambda \setminus \{x, y\}$, $(M_{xz} + r)(M_{zy} + r) \ge 0$ gives
$$M_{xz} M_{zy} \ge -r(M_{xz} + M_{zy} + r) \ge -3 M_2 r.$$
Also $-(\partial_{u_x}^2 v_{t_*} + \partial_{u_y}^2 v_{t_*}) M_{xy} = (\partial_{u_x}^2 v_{t_*} + \partial_{u_y}^2 v_{t_*}) r \ge -2 M_2 r$, $\frac{1}{2}\Delta \Phi = |\Lambda| e^{Kt_*} \le |\Lambda|\Phi$, and $|\langle \nabla v_{t_*}, \nabla \Phi \rangle| \le 2 M_2 |\Lambda|\,\|u_*\|^2 e^{Kt_*} \le 2 M_2 |\Lambda|\Phi$. Hence at $(t_*, u_*)$,
$$0 \ge \partial_t \widetilde M_{xy} - \frac{1}{2}\Delta \widetilde M_{xy} + \langle \nabla v_{t_*}, \nabla \widetilde M_{xy} \rangle \ge r\bigl(K - |\Lambda| - 2 M_2 |\Lambda| - 2 M_2 - 3 M_2 |\Lambda|\bigr) = r > 0,$$
a contradiction. Letting $\eta \downarrow 0$ and setting $t = 1$ gives $\operatorname{Cov}_{\mu_{A, V}^u}(\sigma_x, \sigma_y) = M_{xy}(1, u) \ge 0$ by Lemma 3.2(2). $\square$

**Proposition 3.4 (Ding–Song–Sun inequality for convex GHS potentials).** *Let $\Lambda$ be a finite nonempty set, let $A \in \mathbb{R}^{\Lambda \times \Lambda}$ be symmetric, strictly positive definite, and ferromagnetic, and let $V = (V_x)_{x \in \Lambda}$ be even $C^\infty(\mathbb{R})$ functions with $0 \le V_x'' \le M_V < \infty$ and $V_x''$ nondecreasing on $[0, \infty)$. Write $\langle \cdot \rangle_u$ for expectation under $\mu_{A, V}^u$. Then for all $g \in \mathbb{R}^\Lambda$, $h \in [0, \infty)^\Lambda$, and $x \in \Lambda$,*
$$\langle \sigma_x \rangle_{g + h} - \langle \sigma_x \rangle_{g - h} \le \langle \sigma_x \rangle_h - \langle \sigma_x \rangle_{-h}.$$
*Consequently, for all $g \in \mathbb{R}^\Lambda$ and all $x, y \in \Lambda$,*
$$0 \le \langle \sigma_x; \sigma_y \rangle_g \le \langle \sigma_x; \sigma_y \rangle_0 = \langle \sigma_x \sigma_y \rangle_0.$$

*Proof.* For any such $(\Lambda, A, V)$ and any $P \subseteq \Lambda$, define on $[0, t_{\max}) \times \mathbb{R}^\Lambda \times \mathbb{R}^\Lambda$ the doubled potential and deficit vector:
$$\mathcal{V}_t^{P, \Lambda}(u, v) := v_t^{P, \Lambda}(u + v) + v_t^{P, \Lambda}(u - v), \qquad W_{t, x}^{P, \Lambda}(u, v) := \partial_{v_x} \mathcal{V}_t^{P, \Lambda}(u, v) - \partial_{v_x} \mathcal{V}_t^{P, \Lambda}(0, v) \quad (x \in \Lambda).$$
Note $\partial_{u_x}\mathcal{V}_t^{P, \Lambda}(u, v) = \partial_x v_t^{P, \Lambda}(u + v) + \partial_x v_t^{P, \Lambda}(u - v)$ and $\partial_{v_x}\mathcal{V}_t^{P, \Lambda}(u, v) = \partial_x v_t^{P, \Lambda}(u + v) - \partial_x v_t^{P, \Lambda}(u - v)$. For $t \in (0, 1]$, Lemma 3.2(2) gives (since the $2(D_t^P)_{xx} v_x$ terms cancel)
$$W_{t, x}^{P, \Lambda}(u, v) = (D_t^P)_{xx}\Bigl[\bigl(\langle \sigma_x \rangle_{v, t}^{P, \Lambda} - \langle \sigma_x \rangle_{-v, t}^{P, \Lambda}\bigr) - \bigl(\langle \sigma_x \rangle_{u + v, t}^{P, \Lambda} - \langle \sigma_x \rangle_{u - v, t}^{P, \Lambda}\bigr)\Bigr].$$
Set $X_P := \{(u, v) \in \mathbb{R}^\Lambda \times \mathbb{R}^\Lambda : v_y \ge 0 \text{ for } y \in P,\; v_y = 0 \text{ for } y \in P^c\}$ and $\partial X_P := \{(u, v) \in X_P : v_y = 0 \text{ for some } y \in P\}$.

We prove the statement $\mathrm{DSS}(P, \Lambda)$: *for all admissible $(A, V)$ on $\Lambda$, $W_{t, x}^{P, \Lambda}(u, v) \ge 0$ for all $(t, u, v) \in [0, 1] \times X_P$ and all $x \in \Lambda$*. We proceed by outer induction on $|\Lambda| \ge 1$ and inner induction on $|P| \in \{0, 1, \dots, |\Lambda|\}$.

*Base case $P = \emptyset$.* For $(u, v) \in X_\emptyset$ we have $v = 0$, so $\partial_{v_x}\mathcal{V}_t^{\emptyset, \Lambda}(u, 0) = \partial_x v_t^{\emptyset, \Lambda}(u) - \partial_x v_t^{\emptyset, \Lambda}(u) = 0$ and thus $W_{t, x}^{\emptyset, \Lambda}(u, 0) = 0$ for all $t \in [0, 1]$ and $x \in \Lambda$.

Now fix $P \subseteq \Lambda$ with $|P| \ge 1$, assuming $\mathrm{DSS}(Q, Q)$ for all nonempty $Q$ with $|Q| < |\Lambda|$ and $\mathrm{DSS}(P', \Lambda)$ for all $P' \subsetneq P$.

*Step 1: Cooperative PDE on $(0, 1] \times \mathbb{R}^\Lambda \times \mathbb{R}^\Lambda$.* Abbreviate $v_t = v_t^{P, \Lambda}$, $\mathcal{V}_t = \mathcal{V}_t^{P, \Lambda}$, and $W_{t, x} = W_{t, x}^{P, \Lambda}$. For $t \in (0, t_{\max})$, $\partial_{v_y}^2 \mathcal{V}_t(u, v) = (\partial_y^2 v_t)(u + v) + (\partial_y^2 v_t)(u - v)$, and by the parallelogram law,
$$(\partial_y v_t(u + v))^2 + (\partial_y v_t(u - v))^2 = \frac{1}{2}(\partial_{u_y}\mathcal{V}_t(u, v))^2 + \frac{1}{2}(\partial_{v_y}\mathcal{V}_t(u, v))^2.$$
Summing Lemma 3.2(1) at $u + v$ and $u - v$ therefore yields
$$2 \partial_t \mathcal{V}_t = \sum_{y \in P} \partial_{v_y}^2 \mathcal{V}_t - \frac{1}{2}\sum_{y \in P} (\partial_{u_y}\mathcal{V}_t)^2 - \frac{1}{2}\sum_{y \in P} (\partial_{v_y}\mathcal{V}_t)^2.$$
Differentiate with respect to $v_x$ for an arbitrary $x \in \Lambda$ (either $x \in P$ or $x \in P^c$), using smoothness of $\mathcal{V}_t$ on $(0, t_{\max}) \times \mathbb{R}^\Lambda \times \mathbb{R}^\Lambda$ to commute partial derivatives:
$$2 \partial_t (\partial_{v_x}\mathcal{V}_t) = \sum_{y \in P} \partial_{v_y}^2 (\partial_{v_x}\mathcal{V}_t) - \sum_{y \in P} (\partial_{u_y}\mathcal{V}_t)\,\partial_{u_y}(\partial_{v_x}\mathcal{V}_t) - \sum_{y \in P} (\partial_{v_y}\mathcal{V}_t)\,\partial_{v_y}(\partial_{v_x}\mathcal{V}_t).$$
Since $v_t$ is even, $\nabla v_t$ is odd and $\operatorname{Hess} v_t$ is even; hence $\partial_{u_y}\mathcal{V}_t(0, v) = \partial_y v_t(v) + \partial_y v_t(-v) = 0$ and $\partial_{v_y}\partial_{v_x}\mathcal{V}_t(0, v) = 2\partial_x\partial_y v_t(v)$. Also $\partial_{u_y} W_{t, x}(u, v) = \partial_{u_y}\partial_{v_x}\mathcal{V}_t(u, v)$. Subtracting the equation evaluated at $(0, v)$ from that at $(u, v)$ and dividing by $2$ gives
$$\partial_t W_{t, x}(u, v) = \mathcal{L}_t W_{t, x}(u, v) + \sum_{y \in P} C_{xy}(t, v) W_{t, y}(u, v),$$
where $C_{xy}(t, v) := -\partial_x\partial_y v_t(v)$ and
$$\mathcal{L}_t f(u, v) := \frac{1}{2}\sum_{y \in P} \partial_{v_y}^2 f(u, v) - \frac{1}{2}\sum_{y \in P} \partial_{u_y}\mathcal{V}_t(u, v)\,\partial_{u_y} f(u, v) - \frac{1}{2}\sum_{y \in P} \partial_{v_y}\mathcal{V}_t(u, v)\,\partial_{v_y} f(u, v).$$
Notice that $\mathcal{L}_t$ differentiates only with respect to $u_y$ and $v_y$ for $y \in P$. Moreover, for $t \in (0, 1]$ and $x \ne y$, $A + (t^{-1} - 1)I_P$ is symmetric, strictly positive definite, and ferromagnetic, so Lemma 3.2(2) and Lemma 3.3 imply
$$C_{xy}(t, v) = (D_t^P)_{xx}(D_t^P)_{yy} \langle \sigma_x; \sigma_y \rangle_{v, t}^{P, \Lambda} \ge 0.$$

*Step 2: Initial condition at $t = 0$.* Let $(g, h) \in \mathbb{R}^\Lambda \times [0, \infty)^\Lambda$ (in particular, any $(g, h) \in X_P$). Observe that for any quadratic form $q(u)$ on $\mathbb{R}^\Lambda$, $\nabla q(g + h) - \nabla q(g - h) = 2\nabla q(h)$ is independent of $g$ and therefore cancels in $W_0^{P, \Lambda}(g, h)$; similarly, $U_x'(g_x + h_x) - U_x'(g_x - h_x) - (U_x'(h_x) - U_x'(-h_x)) = V_x'(g_x + h_x) - V_x'(g_x - h_x) - (V_x'(h_x) - V_x'(-h_x)) \ge 0$ by Lemma 3.1(1). If $P = \Lambda$, then $v_0^{\Lambda, \Lambda}(u) = \frac{1}{2}\langle u, Au\rangle + \sum_{x \in \Lambda} U_x(u_x)$, so $W_{0, x}^{\Lambda, \Lambda}(g, h) \ge 0$ immediately (requiring no induction hypothesis, which covers $|\Lambda| = 1$).

If $\emptyset \ne P \subsetneq \Lambda$, set $Q := P^c$ (so $1 \le |Q| < |\Lambda|$) and decompose $A$ into blocks $A_{PP}, A_{QP}, A_{QQ}$. Define the linear map $B : \mathbb{R}^\Lambda \to \mathbb{R}^Q$ by $Bu := u_Q - A_{QP} u_P$. Since $A$ is ferromagnetic and $Q \cap P = \emptyset$, every entry of $B$ is nonnegative. Completing the square gives
$$-\frac{1}{2}\|\sigma_Q - u_Q\|^2 - \langle \sigma_Q, A_{QP} u_P \rangle = -\frac{1}{2}\|\sigma_Q - Bu\|^2 + \frac{1}{2}\|Bu\|^2 - \frac{1}{2}\|u_Q\|^2.$$
Substituting into $z_0^{P, \Lambda}(u)$ and comparing with $z_1^{Q, Q}(Bu)$ (defined for the principal submatrix $A_{QQ}$, which is symmetric, strictly positive definite, and ferromagnetic, and potentials $(V_x)_{x \in Q}$) yields
$$v_0^{P, \Lambda}(u) = \sum_{x \in P} U_x(u_x) + q(u) + v_1^{Q, Q}(Bu) - \frac{|Q|}{2}\log(2\pi),$$
where $q(u) := \frac{1}{2}\langle u_P, A_{PP} u_P\rangle + \frac{1}{2}\|u_Q\|^2 - \frac{1}{2}\|Bu\|^2$ is quadratic. By the chain rule, $\nabla_u[v_1^{Q, Q}(Bu)] = B^T (\nabla v_1^{Q, Q})(Bu)$, so
$$W_{0, x}^{P, \Lambda}(g, h) = \mathbf{1}_{x \in P}\Bigl[V_x'(g_x + h_x) - V_x'(g_x - h_x) - \bigl(V_x'(h_x) - V_x'(-h_x)\bigr)\Bigr] + \bigl(B^T W_1^{Q, Q}(Bg, Bh)\bigr)_x.$$
Since $h \in [0, \infty)^\Lambda$ and $B$ has nonnegative entries, $Bh \in [0, \infty)^Q$, so $(Bg, Bh) \in \mathbb{R}^Q \times [0, \infty)^Q$ (the domain of $\mathrm{DSS}(Q, Q)$). By the outer induction hypothesis $\mathrm{DSS}(Q, Q)$, $W_1^{Q, Q}(Bg, Bh) \ge 0$ entrywise; since $B^T$ has nonnegative entries, $W_{0, x}^{P, \Lambda}(g, h) \ge 0$ for all $x \in \Lambda$.

*Step 3: Spatial boundary on $(0, 1] \times \partial X_P$.* Let $t \in (0, 1]$ and $(g, h) \in \partial X_P$. Then $P' := \{y \in P : h_y > 0\} \subsetneq P$. For any $u \in \mathbb{R}^\Lambda$ and $y \in P \setminus P'$,
$$-\frac{(\sigma_y - u_y)^2}{2t} = -\frac{(\sigma_y - u_y/t)^2}{2} - \frac{1}{2}\left(\frac{1}{t} - 1\right)\sigma_y^2 + \frac{1}{2}\left(\frac{1}{t^2} - \frac{1}{t}\right) u_y^2.$$
Set $\tilde A := A + (t^{-1} - 1) I_{P \setminus P'}$ and define $\tilde u \in \mathbb{R}^\Lambda$ by $\tilde u_y := u_y / t$ for $y \in P \setminus P'$ and $\tilde u_y := u_y$ otherwise. Because $t \in (0, 1]$, $t^{-1} - 1 \ge 0$, so $\tilde A$ is symmetric, strictly positive definite, and ferromagnetic, and $\langle \cdot \rangle_{u, t}^{P, \Lambda}$ (for $A$) coincides with $\widetilde{\langle \cdot \rangle}_{\tilde u, t}^{P', \Lambda}$ (for $\tilde A$). Since $h_y = 0$ for all $y \in P \setminus P'$, we have $\widetilde{g \pm h} = \tilde g \pm h$ and $\widetilde{\pm h} = \pm h$. Writing $\widetilde W^{P', \Lambda}$ for the deficit vector associated with $(\tilde A, V)$, the expectation formula for $W_{t, x}$ gives
$$W_{t, x}^{P, \Lambda}(g, h) = \frac{(D_t^P)_{xx}}{(D_t^{P'})_{xx}}\, \widetilde W_{t, x}^{P', \Lambda}(\tilde g, h) \ge 0$$
for all $x \in \Lambda$, since $(D_t^P)_{xx}, (D_t^{P'})_{xx} > 0$, $(\tilde g, h) \in X_{P'}$, and $\mathrm{DSS}(P', \Lambda)$ holds by the inner induction hypothesis.

*Step 4: Maximum principle on $[0, 1] \times X_P$.* By Lemma 3.2(3), on $[0, 1] \times \mathbb{R}^\Lambda \times \mathbb{R}^\Lambda$ we have $|C_{xy}(t, v)| \le M_2$,
$$\|\nabla_u \mathcal{V}_t(u, v)\| \le 2 M_2 |\Lambda|(\|u\| + \|v\|), \qquad \|\nabla_v \mathcal{V}_t(u, v)\| \le 2 M_2 |\Lambda|(\|u\| + \|v\|),$$
and $|W_{t, x}(u, v)| \le L_0(\|u\| + \|v\|)$ with $L_0 := 4 M_2 |\Lambda|$. Set $K := |P| + 6 M_2 |\Lambda| + |P| M_2 + 1$, $\Phi(t, u, v) := e^{Kt}(1 + \|u\|^2 + \|v\|^2)$, and for $\eta > 0$ define $\widehat W_{t, x}(u, v) := W_{t, x}(u, v) + \eta \Phi(t, u, v)$. Whenever $r_0 := (\|u\|^2 + \|v\|^2)^{1/2} > 2 L_0 / \eta$, we have $\eta \Phi \ge \eta r_0^2 > 2 L_0 r_0 \ge \sqrt{2}\,L_0 r_0 \ge L_0(\|u\| + \|v\|) \ge |W_{t, x}(u, v)|$, so $\widehat W_{t, x}(u, v) > 0$.

Suppose for contradiction that $E := \{(t, u, v, x) \in [0, 1] \times X_P \times \Lambda : \widehat W_{t, x}(u, v) \le 0\}$ is nonempty. By continuity of $W$ on $[0, 1] \times X_P$ (Lemma 3.2(3)) and the bound above, $E$ is compact. Choose $(t_*, u_*, v_*, x_*) \in E$ minimizing $t$. By Steps 2 and 3, $\widehat W \ge \eta > 0$ on $(\{0\} \times X_P) \cup ((0, 1] \times \partial X_P)$, so $t_* \in (0, 1]$ and $(v_*)_y > 0$ for every $y \in P$. By minimality of $t_*$ and continuity, $\widehat W_{t_*, y}(u, v) \ge 0$ for all $(u, v) \in X_P$ and $y \in \Lambda$, while $\widehat W_{t_*, x_*}(u_*, v_*) = 0$. Therefore, at $(t_*, u_*, v_*)$: $\partial_t \widehat W_{t_*, x_*} \le 0$; $\partial_{u_y}\widehat W_{t_*, x_*} = \partial_{v_y}\widehat W_{t_*, x_*} = 0$ and $\partial_{v_y}^2 \widehat W_{t_*, x_*} \ge 0$ for every $y \in P$ (so $\mathcal{L}_{t_*} \widehat W_{t_*, x_*} \ge 0$); and
$$\sum_{y \in P} C_{x_* y}(t_*, v_*) \widehat W_{t_*, y}(u_*, v_*) = \sum_{y \in P \setminus \{x_*\}} C_{x_* y}(t_*, v_*) \widehat W_{t_*, y}(u_*, v_*) \ge 0$$
since $C_{x_* y} \ge 0$ for $y \ne x_*$. On the other hand, using $(\|u\| + \|v\|)\|u\| \le \frac{3}{2}\|u\|^2 + \frac{1}{2}\|v\|^2 \le \frac{3}{2}(1 + \|u\|^2 + \|v\|^2)$ (and symmetrically with $u, v$ swapped), we have $\frac{1}{2}\sum_{y \in P} \partial_{v_y}^2 \Phi = |P| e^{Kt} \le |P|\Phi$,
$$\left|\frac{1}{2}\sum_{y \in P} \partial_{u_y}\mathcal{V}_t \cdot \partial_{u_y}\Phi\right| \le \|\nabla_u \mathcal{V}_t\|\,\|u\| e^{Kt} \le 3 M_2 |\Lambda|\Phi, \qquad \left|\frac{1}{2}\sum_{y \in P} \partial_{v_y}\mathcal{V}_t \cdot \partial_{v_y}\Phi\right| \le 3 M_2 |\Lambda|\Phi,$$
and $|\sum_{y \in P} C_{x_* y}\Phi| \le |P| M_2 \Phi$. Using Step 1 at $(t_*, u_*, v_*)$,
$$0 \ge (\partial_t - \mathcal{L}_{t_*})\widehat W_{t_*, x_*} - \sum_{y \in P} C_{x_* y}\widehat W_{t_*, y} = \eta\left[(\partial_t - \mathcal{L}_{t_*})\Phi - \sum_{y \in P} C_{x_* y}\Phi\right]$$
$$\ge \eta \Phi(t_*, u_*, v_*)\bigl(K - |P| - 6 M_2 |\Lambda| - |P| M_2\bigr) = \eta \Phi(t_*, u_*, v_*) > 0,$$
a contradiction. Letting $\eta \downarrow 0$ completes the proof of $\mathrm{DSS}(P, \Lambda)$ and hence the induction.

*Conclusion.* Taking $P = \Lambda$ and $t = 1$ gives $W_{1, x}^{\Lambda, \Lambda}(g, h) \ge 0$, which is the first claimed inequality. For the second, take $h = \delta \mathbf{e}_y$ ($\delta > 0$, where $\mathbf{e}_y$ is the coordinate unit vector at $y$), divide by $2\delta$, and let $\delta \downarrow 0$; since $\partial_{u_y}\langle \sigma_x \rangle_u = \langle \sigma_x; \sigma_y \rangle_u$ by Lemma 3.2(2), we obtain $\langle \sigma_x; \sigma_y \rangle_g \le \langle \sigma_x; \sigma_y \rangle_0$. The lower bound $0 \le \langle \sigma_x; \sigma_y \rangle_g$ is Lemma 3.3, and $\langle \sigma_x \rangle_0 = 0$ by spin-flip symmetry $\sigma \mapsto -\sigma$. $\square$

**Corollary 3.5 (Reduction to the massive susceptibility).** *Let $N \in \mathbb{Z}_{\ge 1}$, $b \in (0, 1)$, and $\kappa > 0$, and let $\tilde\nu$, $\tilde\nu^{(\tau)}$, and $\tilde\chi_\tau$ be as in Lemma 1.3 (under either $N = 2$ convention). Then for every $F \in C^1(\mathbb{R}^{\Lambda_N}; [0, \infty))$ with $\mathbb{E}_{\tilde\nu}[F] < \infty$, the inequality*
$$\operatorname{Ent}_{\tilde\nu}(F) \le \frac{2}{\rho}\,\mathbb{E}_{\tilde\nu}\!\left[\frac{\|\nabla F\|^2}{4F}\mathbf{1}_{\{F > 0\}}\right]$$
*holds with:*
1. *$\rho = \kappa$ (for all $N, b, \kappa$); and*
2. *$\rho = (\tau + m^{-2})^{-1}$ for any $\tau > 0$ such that $m^2 := \tau^{-1} - \tilde\chi_\tau \tau^{-2} > 0$.*

*Proof.* By Lemma 2.4, it suffices to consider $F = a + f$ with $a > 0$, $f \in C_c^\infty(\mathbb{R}^{\Lambda_N})$, and $f \ge 0$. For $R > 0$, let $v_R$ be as in Lemma 3.1(2), and set $H_R(\sigma) := \frac{1}{2}\langle \sigma, Q_0 \sigma \rangle + \sum_{x \in \Lambda_N} v_R(\sigma_x)$ and $\tilde\nu_R(d\sigma) \propto e^{-H_R(\sigma)}\,d\sigma$. Since $Q_0 \ge 0$ and $\kappa \le v_R'' \le M_R$, we have $\kappa I \le \operatorname{Hess} H_R \le (\|Q_0\|_{\mathrm{op}} + M_R) I$. Moreover, $H_R(\sigma) \ge \frac{\kappa}{2}\|\sigma\|^2$ uniformly in $R > 0$ and $H_R(\sigma) \to H(\sigma)$ pointwise as $R \to \infty$.

(1) Proposition 2.3 with $t_0 = 0$ and $m^2 = \kappa$ gives $\operatorname{Ent}_{\tilde\nu_R}(F) \le \frac{2}{\kappa}\mathbb{E}_{\tilde\nu_R}[\|\nabla \sqrt{F}\|^2]$. Since $F, F\log F, \|\nabla \sqrt{F}\|^2$ are bounded and $e^{-H_R(\sigma)} \le e^{-\frac{\kappa}{2}\|\sigma\|^2} \in L^1(\mathbb{R}^{\Lambda_N})$, letting $R \to \infty$ by dominated convergence yields (1).

(2) Let $S_{s, R}$ and $\mu_{s, R}^x$ denote the objects of Lemma 2.2 for $H_R$. At $s = \tau$, we have $\mu_{\tau, R}^x = \mu_{Q_0 + \tau^{-1} I, v_R}^{x/\tau}$. Since $Q_0 + \tau^{-1} I$ is symmetric, strictly positive definite, and ferromagnetic, Proposition 3.4 gives, for all $x \in \mathbb{R}^{\Lambda_N}$ and all $y, z \in \Lambda_N$,
$$0 \le \operatorname{Cov}_{\mu_{\tau, R}^x}(\sigma_y, \sigma_z) \le \mathbb{E}_{\mu_{\tau, R}^0}[\sigma_y \sigma_z].$$
Set $\tilde\chi_{\tau, R} := \sum_{z \in \Lambda_N} \mathbb{E}_{\mu_{\tau, R}^0}[\sigma_0 \sigma_z]$. For any $w \in \mathbb{R}^{\Lambda_N}$, using $w_y w_z \le |w_y||w_z| \le \frac{1}{2}(w_y^2 + w_z^2)$, symmetry, and translation invariance of $\mu_{\tau, R}^0$,
$$\langle w, \operatorname{Cov}(\mu_{\tau, R}^x) w \rangle \le \sum_{y, z \in \Lambda_N} \frac{w_y^2 + w_z^2}{2}\, \mathbb{E}_{\mu_{\tau, R}^0}[\sigma_y \sigma_z] = \sum_{y \in \Lambda_N} w_y^2 \sum_{z \in \Lambda_N} \mathbb{E}_{\mu_{\tau, R}^0}[\sigma_y \sigma_z] = \tilde\chi_{\tau, R} \|w\|^2.$$
Hence $\operatorname{Cov}(\mu_{\tau, R}^x) \le \tilde\chi_{\tau, R} I$, and Lemma 2.2(2) yields $\operatorname{Hess} S_{\tau, R}(x) \ge m_R^2 I$ for all $x \in \mathbb{R}^{\Lambda_N}$, where $m_R^2 := \tau^{-1} - \tilde\chi_{\tau, R}\tau^{-2}$. Since $(1 + |\sigma_0 \sigma_z|) e^{-H_R(\sigma) - \frac{1}{2\tau}\|\sigma\|^2} \le (1 + \|\sigma\|^2) e^{-\frac{\kappa}{2}\|\sigma\|^2} \in L^1(\mathbb{R}^{\Lambda_N})$, dominated convergence gives $\tilde\chi_{\tau, R} \to \tilde\chi_\tau$ and thus $m_R^2 \to m^2 > 0$ as $R \to \infty$. For all sufficiently large $R$, $m_R^2 > 0$, and Proposition 2.3 gives $\operatorname{Ent}_{\tilde\nu_R}(F) \le 2(\tau + m_R^{-2})\mathbb{E}_{\tilde\nu_R}[\|\nabla \sqrt{F}\|^2]$. Letting $R \to \infty$ by dominated convergence proves (2). $\square$

---

## 4. Schwinger–Dyson identity and Dirichlet-box localization

**Lemma 4.1 (Zero-mode Schwinger–Dyson identity).** *For all $N \in \mathbb{Z}_{\ge 1}$ (under either $N = 2$ convention), $b \in (0, 1)$, $\kappa > 0$, and $\tau > 0$,*
$$\frac{1}{\tau} - \frac{\tilde\chi_\tau}{\tau^2} = \frac{\kappa}{2b\tau} \sum_{x \in \Lambda_N} \langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau.$$

*Proof.* Write $H_\tau(\varphi) := H(\varphi) + \frac{1}{2\tau}\|\varphi\|^2$ and $\Phi_{\Lambda_N}(\varphi) := \sum_{y \in \Lambda_N} \varphi_y$. For each $x \in \Lambda_N$, $\partial_{\varphi_x} H_\tau(\varphi) = (Q_0 \varphi)_x + \tau^{-1}\varphi_x + \frac{\kappa}{2b}\sinh(2b\varphi_x)$. Since $H_\tau(\varphi) \ge \frac{1}{2\tau}\|\varphi\|^2$ and $|\sinh(2b\varphi_x)| \le e^{2b|\varphi_x|}$, both $\Phi_{\Lambda_N} e^{-H_\tau}$ and $\partial_{\varphi_x}(\Phi_{\Lambda_N} e^{-H_\tau}) = (1 - \Phi_{\Lambda_N}\partial_{\varphi_x} H_\tau) e^{-H_\tau}$ lie in $L^1(\mathbb{R}^{\Lambda_N})$, and $\lim_{|\varphi_x| \to \infty} \Phi_{\Lambda_N}(\varphi) e^{-H_\tau(\varphi)} = 0$ for every fixed $(\varphi_y)_{y \ne x}$. By Fubini's theorem and the fundamental theorem of calculus, $\langle \Phi_{\Lambda_N} \partial_{\varphi_x} H_\tau \rangle_\tau = 1$ for each $x \in \Lambda_N$. Summing over $x \in \Lambda_N$ and using $\sum_{x \in \Lambda_N} (Q_0 \varphi)_x = \langle \mathbf{1}, Q_0 \varphi \rangle = \langle Q_0 \mathbf{1}, \varphi \rangle = 0$ gives
$$N^2 = \frac{1}{\tau}\langle \Phi_{\Lambda_N}^2 \rangle_\tau + \frac{\kappa}{2b} \sum_{x \in \Lambda_N} \langle \Phi_{\Lambda_N} \sinh(2b\varphi_x) \rangle_\tau.$$
By translation invariance of $\tilde\nu^{(\tau)}$, $\langle \Phi_{\Lambda_N}^2 \rangle_\tau = N^2 \tilde\chi_\tau$ and $\langle \Phi_{\Lambda_N}\sinh(2b\varphi_x)\rangle_\tau = \langle \Phi_{\Lambda_N}\sinh(2b\varphi_0)\rangle_\tau$ for every $x \in \Lambda_N$. Dividing by $N^2 \tau$ and rearranging gives the identity. $\square$

**Lemma 4.2 (GKS inequalities via Ginibre's cone).** *Let $\Lambda$ be a finite nonempty set, let $E$ be a set of unordered pairs $\{u, w\} \subseteq \Lambda$ with $u \ne w$, let $\bar J = (\bar J_e)_{e \in E}$ satisfy $\bar J_e \ge 0$, and let $\varrho$ be a nonzero finite symmetric (even) Borel measure on $\mathbb{R}$ such that for every $c_0 > 0$,*
$$\int_{\mathbb{R}^\Lambda} \exp\!\left(\sum_{\{u, w\} \in E} \bar J_{\{u, w\}} |\varphi_u \varphi_w| + c_0 \sum_{x \in \Lambda} |\varphi_x|\right) d\varrho^{\otimes \Lambda}(\varphi) < \infty.$$
*For any $J = (J_e)_{e \in E}$ with $0 \le J_e \le \bar J_e$, define the probability expectation*
$$\langle F \rangle_J := \frac{1}{Z_J} \int_{\mathbb{R}^\Lambda} F(\varphi) \exp\!\left(\sum_{\{u, w\} \in E} J_{\{u, w\}} \varphi_u \varphi_w\right) d\varrho^{\otimes \Lambda}(\varphi).$$
*Then for all multi-indices $\alpha, \beta \in \mathbb{Z}_{\ge 0}^\Lambda$ (writing $\varphi^\alpha := \prod_{x \in \Lambda} \varphi_x^{\alpha_x}$) and all $J', J$ with $0 \le J'_e \le J_e \le \bar J_e$,*
$$\langle \varphi^\alpha \rangle_J \ge 0, \qquad \langle \varphi^\alpha \varphi^\beta \rangle_J - \langle \varphi^\alpha \rangle_J \langle \varphi^\beta \rangle_J \ge 0, \qquad \text{and} \qquad \langle \varphi^\alpha \rangle_J \ge \langle \varphi^\alpha \rangle_{J'}.$$

*Proof.* First note $0 < Z_J < \infty$ (since $\varrho$ is nonzero and the exponential is strictly positive, while the integrability hypothesis bounds $Z_J$ and every monomial moment, as $|s|^m \le m!\, e^{|s|}$). Let $\mathcal{K}$ be the set of all finite nonnegative linear combinations of functions on $\mathbb{R}^\Lambda \times \mathbb{R}^\Lambda$ of the form
$$P_{p, q}(\varphi, \psi) := \prod_{x \in \Lambda} (\varphi_x + \psi_x)^{p_x} (\varphi_x - \psi_x)^{q_x}, \qquad p, q \in \mathbb{Z}_{\ge 0}^\Lambda.$$
Clearly $\mathcal{K}$ is closed under nonnegative linear combinations and pointwise products. For every $p, q \in \mathbb{Z}_{\ge 0}^\Lambda$,
$$\iint_{\mathbb{R}^\Lambda \times \mathbb{R}^\Lambda} P_{p, q}(\varphi, \psi)\, d\varrho^{\otimes \Lambda}(\varphi)\, d\varrho^{\otimes \Lambda}(\psi) = \prod_{x \in \Lambda} \iint_{\mathbb{R}^2} (s + r)^{p_x}(s - r)^{q_x}\, d\varrho(s)\, d\varrho(r) \ge 0,$$
because each factor vanishes if $q_x$ is odd (under $(s, r) \mapsto (r, s)$), vanishes if $p_x$ is odd (under $(s, r) \mapsto (-r, -s)$, using evenness of $\varrho$), and has a pointwise nonnegative integrand if both $p_x$ and $q_x$ are even. Hence every element of $\mathcal{K}$ has nonnegative integral against $\varrho^{\otimes \Lambda} \otimes \varrho^{\otimes \Lambda}$.

Next, we verify by induction on $|\gamma| := \sum_{x \in \Lambda} \gamma_x$ that $\varphi^\gamma + \psi^\gamma \in \mathcal{K}$ and $\varphi^\gamma - \psi^\gamma \in \mathcal{K}$ for every $\gamma \in \mathbb{Z}_{\ge 0}^\Lambda$. For $|\gamma| = 0$ these are $2$ and $0$; for $|\gamma| = 1$ they are $\varphi_x \pm \psi_x$. The inductive step follows from the identities (as in [Gin70])
$$a_1 a_2 \pm b_1 b_2 = \frac{1}{2}(a_1 + b_1)(a_2 \pm b_2) + \frac{1}{2}(a_1 - b_1)(a_2 \mp b_2).$$
In particular, $\varphi^\alpha = \frac{1}{2}(\varphi^\alpha + \psi^\alpha) + \frac{1}{2}(\varphi^\alpha - \psi^\alpha) \in \mathcal{K}$, $\varphi^\beta - \psi^\beta \in \mathcal{K}$, and $\mathcal{J}(\varphi, \psi) := \sum_{\{u, w\} \in E} J_{\{u, w\}}(\varphi_u \varphi_w + \psi_u \psi_w) \in \mathcal{K}$.

Expanding $e^{\mathcal{J}(\varphi, \psi)} = \sum_{m=0}^\infty \frac{1}{m!}\mathcal{J}(\varphi, \psi)^m$ and interchanging summation and integration by Fubini's theorem (justified by the integrability hypothesis, since $\sum_{m=0}^\infty \frac{1}{m!}|\mathcal{J}(\varphi, \psi)|^m \le \exp(\sum_{\{u,w\}} \bar J_{\{u,w\}}(|\varphi_u\varphi_w| + |\psi_u\psi_w|))$ and $|\varphi^\alpha|(1 + |\varphi^\beta| + |\psi^\beta|)$ is bounded by a constant times $\exp(\sum_x (|\varphi_x| + |\psi_x|))$), we obtain
$$Z_J^2 \langle \varphi^\alpha \rangle_J = \sum_{m=0}^\infty \frac{1}{m!} \iint \varphi^\alpha \mathcal{J}(\varphi, \psi)^m\, d\varrho^{\otimes \Lambda}(\varphi)\, d\varrho^{\otimes \Lambda}(\psi) \ge 0,$$
$$Z_J^2\bigl(\langle \varphi^\alpha \varphi^\beta \rangle_J - \langle \varphi^\alpha \rangle_J \langle \varphi^\beta \rangle_J\bigr) = \sum_{m=0}^\infty \frac{1}{m!} \iint \varphi^\alpha (\varphi^\beta - \psi^\beta) \mathcal{J}(\varphi, \psi)^m\, d\varrho^{\otimes \Lambda}(\varphi)\, d\varrho^{\otimes \Lambda}(\psi) \ge 0.$$
Finally, for $\theta \in [0, 1]$, set $J(\theta) := J' + \theta(J - J')$. Differentiating under the integral sign (again justified by the integrability hypothesis and dominated convergence) gives
$$\frac{d}{d\theta}\langle \varphi^\alpha \rangle_{J(\theta)} = \sum_{\{u, w\} \in E} (J_{\{u, w\}} - J'_{\{u, w\}})\bigl(\langle \varphi^\alpha \varphi_u \varphi_w \rangle_{J(\theta)} - \langle \varphi^\alpha \rangle_{J(\theta)}\langle \varphi_u \varphi_w \rangle_{J(\theta)}\bigr) \ge 0.$$
Integrating over $\theta \in [0, 1]$ yields $\langle \varphi^\alpha \rangle_J \ge \langle \varphi^\alpha \rangle_{J'}$. $\square$

For $M \in \mathbb{Z}_{\ge 1}$, let $B_M := \{-M, -M + 1, \dots, M\}^2 \subset \mathbb{Z}^2$. For $\tau > 0$, define the Dirichlet matrix $Q_{\tau, B_M}^D \in \mathbb{R}^{B_M \times B_M}$ by
$$(Q_{\tau, B_M}^D)_{x, y} := \begin{cases} \frac{2}{\pi} + \frac{1}{\tau}, & x = y, \\ -\frac{1}{2\pi}, & |x - y|_1 = 1, \\ 0, & \text{otherwise}, \end{cases}$$
where $|z|_1 := |z_1| + |z_2|$ (and below $|z|_2 := (z_1^2 + z_2^2)^{1/2}$, $|z|_\infty := \max(|z_1|, |z_2|)$). Since every $x \in B_M$ has at most four neighbors in $B_M$, $Q_{\tau, B_M}^D$ is symmetric and strictly diagonally dominant with $Q_{\tau, B_M}^D \ge \tau^{-1} I_{B_M}$, hence strictly positive definite. Define the finite-box Dirichlet sinh–Gordon expectation on $\mathbb{R}^{B_M}$ by
$$\langle F \rangle_{\tau, B_M}^D := \frac{1}{Z_{\tau, B_M}^D} \int_{\mathbb{R}^{B_M}} F(\varphi) \exp\!\left(-\frac{1}{2}\langle \varphi, Q_{\tau, B_M}^D \varphi \rangle - V_{B_M}(\varphi)\right) d\varphi, \qquad V_{B_M}(\varphi) := \frac{\kappa}{4b^2}\sum_{y \in B_M} \cosh(2b\varphi_y),$$
where $Z_{\tau, B_M}^D \in (0, \infty)$ is the normalizing integral with $F \equiv 1$, and write $\Phi_{B_M}(\varphi) := \sum_{x \in B_M} \varphi_x$.

**Proposition 4.3 (Dirichlet-box localization).** *Let $M, N \in \mathbb{Z}_{\ge 1}$ satisfy $2M + 2 \le N$, and let $b \in (0, 1)$, $\kappa > 0$, and $\tau > 0$. Then*
$$\frac{1}{\tau} - \frac{\tilde\chi_\tau}{\tau^2} \ge \frac{\kappa}{2b\tau} \langle \Phi_{B_M} \sinh(2b\varphi_0) \rangle_{\tau, B_M}^D \ge 0.$$

*Proof.* Since $N \ge 2M + 2 \ge 4$, the nearest-neighbor graph of $\Lambda_N$ is a simple $4$-regular graph with edge set $E(\Lambda_N)$, and
$$-\frac{1}{2}\langle \varphi, Q_0 \varphi \rangle - \frac{1}{2\tau}\|\varphi\|^2 = -\left(\frac{1}{\pi} + \frac{1}{2\tau}\right)\sum_{x \in \Lambda_N} \varphi_x^2 + \sum_{\{u, w\} \in E(\Lambda_N)} \frac{1}{2\pi}\varphi_u \varphi_w.$$
Thus $\langle \cdot \rangle_\tau = \langle \cdot \rangle_J$ in Lemma 4.2 with $\bar J_e = J_e := \frac{1}{2\pi}$ and even single-spin measure
$$d\varrho(s) := \exp\!\left(-\left(\frac{1}{\pi} + \frac{1}{2\tau}\right) s^2 - \frac{\kappa}{4b^2}\cosh(2bs)\right) ds.$$
Since $\sum_{\{u, w\} \in E(\Lambda_N)} \frac{1}{2\pi}|\varphi_u \varphi_w| \le \frac{1}{4\pi}\sum_{\{u, w\} \in E(\Lambda_N)} (\varphi_u^2 + \varphi_w^2) = \frac{1}{\pi}\sum_{x \in \Lambda_N} \varphi_x^2$ and $\cosh(2bs) > 0$, the integrand in the hypothesis of Lemma 4.2 is bounded by $\exp(-\frac{1}{2\tau}\|\varphi\|^2 + c_0 \sum_x |\varphi_x|) \in L^1(\mathbb{R}^{\Lambda_N})$ for every $c_0 > 0$.

Identify $B_M$ with its image in $\Lambda_N$ modulo $N\mathbb{Z}^2$. Because $2M \le N - 2$, this map is injective, and for any $u, w \in B_M$ and $i \in \{1, 2\}$, $|u_i - w_i| \le 2M < N - 1$, so $u_i - w_i \equiv \pm 1 \pmod N$ if and only if $u_i - w_i = \pm 1$; hence $\{u, w\} \in E(\Lambda_N)$ if and only if $|u - w|_1 = 1$ in $\mathbb{Z}^2$ (no wrap-around edges). Define $J'_{\{u, w\}} := \frac{1}{2\pi}$ if $u, w \in B_M$, and $J'_{\{u, w\}} := 0$ otherwise. Then $0 \le J'_e \le J_e$, and under $\langle \cdot \rangle_{J'}$ the coordinates in $B_M$ are independent of those in $\Lambda_N \setminus B_M$, with marginal on $\mathbb{R}^{B_M}$ equal to $\langle \cdot \rangle_{\tau, B_M}^D$ (since for every $x \in B_M$, including boundary vertices, the diagonal coefficient $-\frac{1}{\pi} - \frac{1}{2\tau} = -\frac{1}{2}(Q_{\tau, B_M}^D)_{x, x}$ is retained in $\varrho$).

For every $x \in \Lambda_N$, expand $\varphi_x \sinh(2b\varphi_0) = \sum_{m=0}^\infty \frac{(2b)^{2m+1}}{(2m+1)!}\varphi_x \varphi_0^{2m+1}$. Since $b > 0$ and $\sum_{m=0}^\infty \frac{(2b)^{2m+1}}{(2m+1)!}|\varphi_x||\varphi_0|^{2m+1} = |\varphi_x|\sinh(2b|\varphi_0|) \le \exp((2b + 1)\sum_y |\varphi_y|)$, Fubini's theorem and Lemma 4.2 yield
$$\langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau \ge \langle \varphi_x \sinh(2b\varphi_0) \rangle_{J'} \ge 0.$$
In particular, $\langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau \ge 0$ for $x \in \Lambda_N \setminus B_M$, and $\langle \varphi_x \sinh(2b\varphi_0) \rangle_\tau \ge \langle \varphi_x \sinh(2b\varphi_0) \rangle_{\tau, B_M}^D \ge 0$ for $x \in B_M$. Summing over $x \in \Lambda_N$ and invoking Lemma 4.1 gives the proposition. $\square$

---

## 5. Kahane concavity and the Girsanov fractional-moment estimate

**Lemma 5.1 (Kahane concavity inequality).** *Let $U$ be a finite nonempty set, let $X = (X_y)_{y \in U}$ and $Y = (Y_y)_{y \in U}$ be centered (possibly degenerate) Gaussian vectors satisfying $\mathbb{E}[Y_y Y_z] \le \mathbb{E}[X_y X_z]$ for all $y, z \in U$, let $w_y > 0$ for $y \in U$, and let $q \in (0, 1)$. Then*
$$\mathbb{E}\!\left[\left(\sum_{y \in U} w_y e^{X_y - \frac{1}{2}\mathbb{E}[X_y^2]}\right)^q\right] \le \mathbb{E}\!\left[\left(\sum_{y \in U} w_y e^{Y_y - \frac{1}{2}\mathbb{E}[Y_y^2]}\right)^q\right].$$
*In particular, if $\varphi = (\varphi_y)_{y \in U}$ is a centered Gaussian vector with covariance $G(y, z) := \mathbb{E}[\varphi_y \varphi_z] \ge 0$ for all $y, z \in U$, then for any $b > 0$, $q \in (0, 1)$, and $a_y > 0$ ($y \in U$),*
$$\mathbb{E}\!\left[\left(\sum_{y \in U} a_y e^{2b\varphi_y}\right)^q\right] \le \left(\sum_{y \in U} a_y e^{2b^2 G(y, y)}\right)^q \exp\!\left(-2 b^2 q(1 - q) \min_{y, z \in U} G(y, z)\right).$$

*Proof.* First recall Gaussian integration by parts: if $X = B\xi$ with $B \in \mathbb{R}^{U \times m}$ and $\xi \sim \mathcal{N}(0, I_m)$, and $g \in C^1(\mathbb{R}^U)$ satisfies $|g(x)| + \|\nabla g(x)\| \le C_1 e^{c_1 \|x\|}$, then one-dimensional integration by parts against $e^{-\xi_j^2/2}$ gives $\mathbb{E}[\xi_j g(B\xi)] = \sum_{z \in U} B_{zj}\mathbb{E}[\partial_z g(B\xi)]$, and multiplying by $B_{yj}$ and summing over $j$ gives $\mathbb{E}[X_y g(X)] = \sum_{z \in U} \mathbb{E}[X_y X_z]\,\mathbb{E}[\partial_z g(X)]$.

Also recall that for any $u_1, \dots, u_m \ge 0$ and $q \in (0, 1]$, $(\sum_{j=1}^m u_j)^q \le \sum_{j=1}^m u_j^q$ (if $T := \sum_j u_j > 0$, then $(u_j/T)^q \ge u_j/T$, and summing gives $\sum_j u_j^q \ge T^q$).

Take $X$ and $Y$ independent on a common probability space. For $\alpha \in [0, \pi/2]$, set $Z_y^\alpha := (\sin\alpha) X_y + (\cos\alpha) Y_y$, $v_y^\alpha := (\sin^2\alpha)\mathbb{E}[X_y^2] + (\cos^2\alpha)\mathbb{E}[Y_y^2] \ge 0$, $e_y^\alpha := w_y \exp(Z_y^\alpha - \frac{1}{2}v_y^\alpha) > 0$, and $M_\alpha := \sum_{y \in U} e_y^\alpha > 0$. Write $f(u) := u^q$ for $u > 0$, so $f'(u) = q u^{q-1}$ and $f''(u) = -q(1 - q) u^{q-2} < 0$. Since $0 < e_y^\alpha / M_\alpha \le 1$, we have
$$0 < f'(M_\alpha) e_y^\alpha \le q M_\alpha^q, \qquad |f''(M_\alpha) e_y^\alpha e_z^\alpha| \le q(1 - q) M_\alpha^q,$$
and by subadditivity, $M_\alpha^q \le \sum_{u \in U} w_u^q e^{q(|X_u| + |Y_u|)}$ uniformly in $\alpha \in [0, \pi/2]$. Therefore,
$$|\partial_\alpha f(M_\alpha)| \le q M_\alpha^q \sum_{y \in U} \bigl(|X_y| + |Y_y| + \mathbb{E}[X_y^2] + \mathbb{E}[Y_y^2]\bigr),$$
which has an integrable $\alpha$-independent majorant (as $X, Y$ are Gaussian). Differentiating $\psi(\alpha) := \mathbb{E}[f(M_\alpha)]$ under the expectation gives, for all $\alpha \in [0, \pi/2]$,
$$\psi'(\alpha) = \sum_{y \in U} \mathbb{E}\!\left[f'(M_\alpha) e_y^\alpha \Bigl((\cos\alpha) X_y - (\sin\alpha) Y_y - \sin\alpha\cos\alpha\bigl(\mathbb{E}[X_y^2] - \mathbb{E}[Y_y^2]\bigr)\Bigr)\right].$$
For each fixed $Y$, the function $x \mapsto f'(M_\alpha) e_y^\alpha$ and its partial derivatives $\sin\alpha\,(f''(M_\alpha) e_y^\alpha e_z^\alpha + \delta_{yz} f'(M_\alpha) e_y^\alpha)$ are bounded in magnitude by $2q M_\alpha^q$, so Gaussian integration by parts in $X$ (and symmetrically in $Y$ for fixed $X$) gives
$$\mathbb{E}[X_y f'(M_\alpha) e_y^\alpha] = \sin\alpha \sum_{z \in U} \mathbb{E}[X_y X_z]\,\mathbb{E}\!\left[f''(M_\alpha) e_y^\alpha e_z^\alpha + \delta_{yz} f'(M_\alpha) e_y^\alpha\right],$$
$$\mathbb{E}[Y_y f'(M_\alpha) e_y^\alpha] = \cos\alpha \sum_{z \in U} \mathbb{E}[Y_y Y_z]\,\mathbb{E}\!\left[f''(M_\alpha) e_y^\alpha e_z^\alpha + \delta_{yz} f'(M_\alpha) e_y^\alpha\right].$$
The $\delta_{yz} f'(M_\alpha) e_y^\alpha$ terms cancel $-\sin\alpha\cos\alpha(\mathbb{E}[X_y^2] - \mathbb{E}[Y_y^2])\mathbb{E}[f'(M_\alpha) e_y^\alpha]$, leaving
$$\psi'(\alpha) = \sin\alpha\cos\alpha \sum_{y, z \in U} \bigl(\mathbb{E}[X_y X_z] - \mathbb{E}[Y_y Y_z]\bigr)\,\mathbb{E}\!\left[f''(M_\alpha) e_y^\alpha e_z^\alpha\right] \le 0,$$
since $\sin\alpha\cos\alpha \ge 0$, $\mathbb{E}[X_y X_z] - \mathbb{E}[Y_y Y_z] \ge 0$, $e_y^\alpha e_z^\alpha > 0$, and $f''(M_\alpha) < 0$. Thus $\psi(\pi/2) \le \psi(0)$, proving the first inequality (cf. [Kah85], [RV14, Theorem 2.1]).

For the second inequality, set $\sigma_0 := (\min_{y, z \in U} G(y, z))^{1/2} \ge 0$, $X_y := 2b\varphi_y$, $Y_y := 2b\sigma_0 \xi$ (with a single $\xi \sim \mathcal{N}(0, 1)$ for all $y \in U$), and $w_y := a_y e^{2b^2 G(y, y)} > 0$. Then $\mathbb{E}[Y_y Y_z] = 4b^2 \sigma_0^2 \le 4b^2 G(y, z) = \mathbb{E}[X_y X_z]$, $\frac{1}{2}\mathbb{E}[X_y^2] = 2b^2 G(y, y)$, and $\frac{1}{2}\mathbb{E}[Y_y^2] = 2b^2 \sigma_0^2$. Applying the first inequality and evaluating $\mathbb{E}[e^{2b q \sigma_0 \xi - 2b^2 q \sigma_0^2}] = e^{2b^2(q^2 - q)\sigma_0^2} = e^{-2b^2 q(1-q)\sigma_0^2}$ yields the claim. $\square$

**Proposition 5.2 (Girsanov–Kahane estimate).** *Let $S$ be a finite set containing a distinguished element $0$, equipped with an integer-valued metric $d : S \times S \to \mathbb{Z}_{\ge 0}$. Let $M \in \mathbb{Z}_{\ge 1}$, $h_0 \ge 0$, and $K_+, K_- \ge 0$, and set $S_{\mathrm{in}} := \{y \in S : d(y, 0) \le M/2\}$. Assume:*
- *$|S| \le 9 M^2$, and $|\{y \in S : d(y, 0) \le r\}| \le (2r + 1)^2$ for every real $r \ge 0$;*
- *either $h_0 = 0$, or $S_{\mathrm{in}} = S$;*
- *$G \in \mathbb{R}^{S \times S}$ is symmetric and strictly positive definite, and satisfies*
  $$0 \le G(y, z) \le h_0 + \log_+\!\left(\frac{M}{d(y, z) + 1}\right) + K_+ \qquad \text{for all } y, z \in S, \tag{G1}$$
  $$G(y, z) \ge h_0 + \log\!\left(\frac{M}{d(y, z) + 1}\right) - K_- \qquad \text{for all } y, z \in S_{\mathrm{in}}. \tag{G2}$$

*Fix $b \in (0, 1)$ and $\kappa > 0$. Write $\mathbb{E}_G$ for expectation under $\varphi \sim \mathcal{N}(0, G)$, set $\Phi_S(\varphi) := \sum_{x \in S} \varphi_x$, $V_S(\varphi) := \frac{\kappa}{4b^2}\sum_{y \in S} \cosh(2b\varphi_y)$, $I_S := 2b \sum_{x \in S} G(x, 0)$, $\sigma_\Phi := (\sum_{x, y \in S} G(x, y))^{1/2}$, and*
$$W(\varphi) := \frac{\kappa}{4b^2} \sum_{y \in S} \cosh\bigl(2b\varphi_y + 4b^2 G(y, 0)\bigr) > 0.$$
*Then:*
1. *$\mathbb{E}_G[\Phi_S \sinh(2b\varphi_0) e^{-V_S(\varphi)}] = e^{2b^2 G(0, 0)}\,\mathbb{E}_G[(\Phi_S + I_S) e^{-W(\varphi)}]$.*
2. *For every $q \in (0, \min(1, b^{-2} - 1))$, setting $\eta := 2q(1 - b^2(1 + q)) > 0$ and $\Lambda_0 := M^{2+2b^2} e^{2b^2(2+q) h_0}$,*
   $$\mathbb{E}_G[W^q] \le \frac{3}{1 - 2^{-\eta}} \left(\frac{C_0(b, q, K_+, K_-)}{8 b^2}\,\kappa \Lambda_0\right)^q.$$
3. *Suppose in addition that $\tau > 0$ satisfies $I_S \ge b\tau$ and $\sigma_\Phi \le 3\tau$, and that $\mathbb{E}_G[W^q] \le b^2 / 144$ for some $q \in (0, 1)$. Then, writing $\langle F \rangle_{G, V_S} := \mathbb{E}_G[F e^{-V_S}] / \mathbb{E}_G[e^{-V_S}]$,*
   $$\frac{\kappa}{2b\tau} \langle \Phi_S \sinh(2b\varphi_0) \rangle_{G, V_S} \ge \frac{e^{-2b^2 K_-}}{4}\,\kappa M^{2b^2} e^{2b^2 h_0}.$$

*Proof.* (1) Since $\varphi \stackrel{d}{=} -\varphi$, $V_S(-\varphi) = V_S(\varphi)$, and $\Phi_S(-\varphi) = -\Phi_S(\varphi)$, we have $\mathbb{E}_G[-\Phi_S e^{-2b\varphi_0} e^{-V_S(\varphi)}] = \mathbb{E}_G[\Phi_S e^{2b\varphi_0} e^{-V_S(\varphi)}]$, so $\mathbb{E}_G[\Phi_S \sinh(2b\varphi_0) e^{-V_S(\varphi)}] = \mathbb{E}_G[\Phi_S e^{2b\varphi_0} e^{-V_S(\varphi)}]$. Define $g \in \mathbb{R}^S$ by $g_y := 2b G(y, 0)$, so $G^{-1} g = 2b \mathbf{e}_0$ and $\langle g, G^{-1} g \rangle = 4b^2 G(0, 0)$. Completing the square in the Gaussian density gives
$$-\frac{1}{2}\langle \varphi, G^{-1}\varphi \rangle + 2b\varphi_0 = -\frac{1}{2}\langle \varphi - g, G^{-1}(\varphi - g)\rangle + 2b^2 G(0, 0).$$
Translating $\varphi \mapsto \varphi + g$ yields (1), since $\sum_{x \in S} g_x = I_S$ and $V_S(\varphi + g) = W(\varphi)$ (all integrals converge absolutely because $0 < e^{-V_S}, e^{-W} < 1$ and $\varphi$ is Gaussian).

(2) Abbreviate $C_0 := C_0(b, q, K_+, K_-) = 9 \cdot 2^{4b^2} 3^{2b^2(1-q)} e^{6b^2 K_+ + 2b^2(1-q) K_-}$. Write $W = \frac{\kappa}{8b^2}(W_+ + W_-)$, where for $U \subseteq S$ we set
$$W_+(U) := \sum_{y \in U} e^{4b^2 G(y, 0)} e^{2b\varphi_y}, \qquad W_+ := W_+(S), \qquad W_- := \sum_{y \in S} e^{-4b^2 G(y, 0)} e^{-2b\varphi_y}.$$
Let $K_M := \lfloor \log_2 M \rfloor \in \mathbb{Z}_{\ge 0}$, so $2^{-K_M} M \ge 1$ and $2^{-K_M - 1} M < 1$. Define
$$A_{\mathrm{out}} := S \setminus S_{\mathrm{in}} = \{y \in S : d(y, 0) > M/2\}, \qquad A_0 := \{0\},$$
and, for $k = 1, \dots, K_M$ (an empty collection when $M = 1$),
$$A_k := \{y \in S : 2^{-k-1} M < d(y, 0) \le 2^{-k} M\} \subseteq S_{\mathrm{in}}.$$
Since $d(y, 0) \in \mathbb{Z}_{\ge 0}$ and $d(y, 0) = 0 \iff y = 0$, the condition $d(y, 0) \le 2^{-K_M - 1} M < 1$ holds if and only if $y = 0$. Thus $S = A_{\mathrm{out}} \sqcup A_0 \sqcup \bigsqcup_{k=1}^{K_M} A_k$. By subadditivity of $u \mapsto u^q$,
$$\mathbb{E}_G[W^q] \le \left(\frac{\kappa}{8b^2}\right)^q \left(\mathbb{E}_G[W_-^q] + \mathbb{E}_G[W_+(A_{\mathrm{out}})^q] + \mathbb{E}_G[W_+(A_0)^q] + \sum_{k=1}^{K_M} \mathbb{E}_G[W_+(A_k)^q]\right).$$
Note from (G1) that $G(y, y) \le h_0 + \log M + K_+$ for all $y \in S$ (as $M \ge 1$). We bound each term:
- *Term $W_-$.* Since $G(y, 0) \ge 0$, $e^{-4b^2 G(y, 0)} \le 1$. By Jensen's inequality for the concave function $u \mapsto u^q$, $\mathbb{E}_G[e^{-2b\varphi_y}] = e^{2b^2 G(y, y)}$, $|S| \le 9 M^2$, and $h_0 \ge 0$,
  $$\mathbb{E}_G[W_-^q] \le (\mathbb{E}_G[W_-])^q \le \left(9 M^2 e^{2b^2(h_0 + \log M + K_+)}\right)^q = \left(9 e^{2b^2 K_+} M^{2+2b^2} e^{2b^2 h_0}\right)^q \le (C_0 \Lambda_0)^q.$$
- *Term $A_{\mathrm{out}}$.* If $A_{\mathrm{out}} = \emptyset$, then $W_+(A_{\mathrm{out}}) = 0 \le C_0 \Lambda_0$. Otherwise, by hypothesis $h_0 = 0$ (so $\Lambda_0 = M^{2+2b^2}$). For every $y \in A_{\mathrm{out}}$, $d(y, 0) + 1 > M/2$, so $\log_+(M/(d(y, 0) + 1)) \le \log 2$ and $G(y, 0) \le \log 2 + K_+$. By Jensen's inequality,
  $$\mathbb{E}_G[W_+(A_{\mathrm{out}})^q] \le \bigl(\mathbb{E}_G[W_+(A_{\mathrm{out}})]\bigr)^q \le \left(9 M^2 \cdot 2^{4b^2} e^{4b^2 K_+} \cdot M^{2b^2} e^{2b^2 K_+}\right)^q \le (C_0 \Lambda_0)^q.$$
- *Term $A_0$.* Directly, $\mathbb{E}_G[W_+(A_0)^q] = e^{4b^2 q G(0, 0)} \mathbb{E}_G[e^{2b q \varphi_0}] = e^{2b^2 q(2 + q) G(0, 0)}$. By (G1),
  $$\mathbb{E}_G[W_+(A_0)^q] \le \left(e^{2b^2(2+q) K_+} M^{2b^2(2+q)} e^{2b^2(2+q) h_0}\right)^q \le (C_0 \Lambda_0)^q,$$
  since $2b^2(2 + q) - (2 + 2b^2) = -2(1 - b^2(1 + q)) < 0$ (so $M^{2b^2(2+q)} \le M^{2+2b^2}$ as $M \ge 1$) and $2 + q < 3$ (so $e^{2b^2(2+q) K_+} \le e^{6b^2 K_+} \le C_0$).
- *Terms $A_k$ ($1 \le k \le K_M$).* If $A_k = \emptyset$, then $\mathbb{E}_G[W_+(A_k)^q] = 0$. Otherwise, set $r_k := 2^{-k} M \ge 1$. Then $|A_k| \le (2r_k + 1)^2 \le (3r_k)^2 = 9 M^2 2^{-2k}$. For every $y \in A_k$, $d(y, 0) + 1 > 2^{-k-1} M$, so $\log_+(M/(d(y, 0) + 1)) \le (k + 1)\log 2$, and (G1) gives
  $$e^{4b^2 G(y, 0) + 2b^2 G(y, y)} \le 2^{4b^2(k+1)} e^{6b^2 K_+} M^{2b^2} e^{6b^2 h_0}.$$
  For all $y, z \in A_k \subseteq S_{\mathrm{in}}$, the triangle inequality gives $d(y, z) + 1 \le d(y, 0) + d(z, 0) + 1 \le 2r_k + 1 \le 3 r_k = 3 \cdot 2^{-k} M$. Thus (G2) implies
  $$\min_{y, z \in A_k} G(y, z) \ge h_0 + k\log 2 - \log 3 - K_-.$$
  (Note that $\min_{y, z \in A_k} G(y, z) \ge 0$ by (G1), and because $-2b^2 q(1 - q) < 0$, inserting the lower bound above into the negative exponential remains valid even when $h_0 + k\log 2 - \log 3 - K_- < 0$.) Applying Lemma 5.1 with $a_y = e^{4b^2 G(y, 0)}$ gives
  $$\mathbb{E}_G[W_+(A_k)^q] \le \left(9 \cdot 2^{4b^2} e^{6b^2 K_+} M^{2+2b^2} e^{6b^2 h_0} 2^{(4b^2 - 2)k}\right)^q \exp\!\Bigl(-2b^2 q(1 - q)(h_0 + k\log 2 - \log 3 - K_-)\Bigr).$$
  Since $6b^2 q - 2b^2 q(1 - q) = 2b^2 q(2 + q)$ and $q(4b^2 - 2) - 2b^2 q(1 - q) = -2q(1 - b^2(1 + q)) = -\eta$, this simplifies to
  $$\mathbb{E}_G[W_+(A_k)^q] \le (C_0 \Lambda_0)^q\, 2^{-\eta k}.$$

Summing the four bounds and using $3 + \sum_{k=1}^{K_M} 2^{-\eta k} \le 3 + \frac{2^{-\eta}}{1 - 2^{-\eta}} = 2 + \frac{1}{1 - 2^{-\eta}} \le \frac{3}{1 - 2^{-\eta}}$ (as $0 < 1 - 2^{-\eta} < 1$) proves (2).

(3) For every $u \ge 0$ and $q \in (0, 1)$, we have $0 \le 1 - e^{-u} \le \min(1, u) \le u^q$, and hence also $(1 - e^{-u})^2 \le 1 - e^{-u} \le u^q$. Since $\mathbb{E}_G[\Phi_S] = 0$ and $\mathbb{E}_G[\Phi_S^2] = \sigma_\Phi^2$, Cauchy–Schwarz gives
$$\mathbb{E}_G[(\Phi_S + I_S) e^{-W}] = I_S\bigl(1 - \mathbb{E}_G[1 - e^{-W}]\bigr) - \mathbb{E}_G[\Phi_S(1 - e^{-W})] \ge I_S\bigl(1 - \mathbb{E}_G[W^q]\bigr) - \sigma_\Phi \bigl(\mathbb{E}_G[W^q]\bigr)^{1/2}.$$
Since $b \in (0, 1)$ and $\mathbb{E}_G[W^q] \le b^2 / 144 < 1/4$, we have $1 - \mathbb{E}_G[W^q] \ge 3/4$ and $(\mathbb{E}_G[W^q])^{1/2} \le b/12$. Together with $I_S \ge b\tau$ and $\sigma_\Phi \le 3\tau$,
$$\mathbb{E}_G[(\Phi_S + I_S) e^{-W}] \ge \frac{3}{4} b\tau - 3\tau \cdot \frac{b}{12} = \frac{1}{2} b\tau > 0.$$
In particular, $\mathbb{E}_G[\Phi_S \sinh(2b\varphi_0) e^{-V_S}] > 0$ by (1). Since $V_S > 0$, we have $0 < \mathbb{E}_G[e^{-V_S}] < 1$. Combining with (G2) at $y = z = 0$ (which gives $G(0, 0) \ge h_0 + \log M - K_-$) yields
$$\frac{\kappa}{2b\tau}\langle \Phi_S \sinh(2b\varphi_0) \rangle_{G, V_S} \ge \frac{\kappa}{2b\tau} e^{2b^2 G(0, 0)} \cdot \frac{1}{2} b\tau \ge \frac{e^{-2b^2 K_-}}{4}\,\kappa M^{2b^2} e^{2b^2 h_0}. \qquad \square$$

---

## 6. Explicit two-dimensional lattice Green's function bounds

We now verify the hypotheses of Proposition 5.2 with explicit constants for both the Dirichlet box $B_M$ and the torus $\Lambda_N$. All elementary numerical inequalities on $\pi$ and $e$ stated below are independently certified in 128-bit ball arithmetic in `verify.py` (Part B).

For $s \ge 0$ and $n \in \mathbb{Z}$, define the one-dimensional continuous-time lattice heat kernel
$$p_s(n) := \frac{1}{2\pi} \int_{-\pi}^{\pi} e^{-4s \sin^2(\theta/2)} e^{-i n \theta}\, d\theta = \frac{1}{\pi} \int_0^\pi e^{-4s \sin^2(\theta/2)} \cos(n\theta)\, d\theta,$$
and for $s > 0$ define the continuum one-dimensional heat kernel
$$\bar p_s(n) := \frac{1}{2\pi} \int_{-\infty}^{\infty} e^{-s\theta^2} e^{-i n \theta}\, d\theta = \frac{1}{\sqrt{4\pi s}}\, e^{-n^2/(4s)}.$$
For $N \in \mathbb{Z}_{\ge 1}$, $s \ge 0$, and $n \in \mathbb{Z}$, define the periodic heat kernel
$$p_s^{(N)}(n) := \frac{1}{N} \sum_{j=0}^{N-1} e^{-4s \sin^2(\pi j / N)} e^{i 2\pi j n / N}.$$

**Lemma 6.1 (One-dimensional lattice heat kernel).**
1. *For all $s \ge 0$ and $n \in \mathbb{Z}$, $p_s(n) = p_s(-n) \ge 0$, $\sum_{k \in \mathbb{Z}} p_s(k) = 1$, $\sum_{k \in \mathbb{Z}} p_s(k) e^{-i k \theta} = e^{-4s\sin^2(\theta/2)}$ for all $\theta \in \mathbb{R}$, and $p_s(n) \le p_s(0) \le 1$. For all $s > 0$, $p_s(0) \le \frac{\sqrt{\pi}}{4\sqrt{s}}$ and $0 \le \bar p_s(n) \le \frac{1}{2\sqrt{\pi s}}$.*
2. *For all $s > 0$ and $x = (x_1, x_2) \in \mathbb{Z}^2$,*
   $$2\pi \bigl|p_s(x_1) p_s(x_2) - \bar p_s(x_1) \bar p_s(x_2)\bigr| \le c_{2d}\, s^{-2},$$
   *where $c_{\mathrm{diff}} := \frac{\pi^{9/2}}{1024} + \frac{1}{4\pi^3} < \frac{1}{5}$ and $c_{2d} := 2\pi c_{\mathrm{diff}}\bigl(\frac{\sqrt{\pi}}{4} + \frac{1}{2\sqrt{\pi}}\bigr) < \frac{17}{20}$.*
3. *For all $s \ge 0$, $n \in \mathbb{Z}$, and $\alpha \in [0, 1]$,*
   $$p_s(n) \le e^{-\alpha |n| + \frac{6}{5} s \alpha^2}\, p_s(0).$$
4. *For all $N \in \mathbb{Z}_{\ge 1}$, $s \ge 0$, and $n \in \mathbb{Z}$, we have $p_s^{(N)}(n) = \sum_{m \in \mathbb{Z}} p_s(n + mN)$ and $0 \le p_s(n) \le p_s^{(N)}(n) \le p_s^{(N)}(0) \le 1$. For all $s > 0$, $p_s^{(N)}(0) \le \frac{1}{N} + \frac{\sqrt{\pi}}{4\sqrt{s}}$.*

*Proof.* (1) Since $-4s\sin^2(\theta/2) = 2s(\cos\theta - 1) = -2s + s e^{i\theta} + s e^{-i\theta}$, expanding the exponentials gives the uniformly and absolutely convergent series
$$e^{-4s\sin^2(\theta/2)} = e^{-2s} \sum_{a, c = 0}^\infty \frac{s^{a+c}}{a!\, c!} e^{i(a - c)\theta}.$$
Integrating against $\frac{1}{2\pi} e^{-i n \theta}$ yields $p_s(n) = e^{-2s} \sum_{a, c \ge 0,\, a - c = n} \frac{s^{a+c}}{a!\, c!} \ge 0$, whence $p_s(-n) = p_s(n)$, $\sum_{k \in \mathbb{Z}} p_s(k) = e^{-2s}(e^s)^2 = 1$, and $\sum_{k \in \mathbb{Z}} p_s(k) e^{-i k \theta} = \sum_{k \in \mathbb{Z}} p_s(k) e^{i k \theta} = e^{-4s\sin^2(\theta/2)}$. Using $\cos(n\theta) \le 1$ gives $p_s(n) \le p_s(0) \le 1$. By concavity of $\sin$ on $[0, \pi/2]$, $\sin(\theta/2) \ge \theta/\pi$ for $\theta \in [0, \pi]$, so $4\sin^2(\theta/2) \ge \frac{4}{\pi^2}\theta^2$. For $s > 0$, substituting $u = \frac{2}{\pi}\sqrt{s}\,\theta$ gives
$$p_s(0) \le \frac{1}{\pi} \int_0^\infty e^{-\frac{4}{\pi^2} s \theta^2}\, d\theta = \frac{1}{2\sqrt{s}} \int_0^\infty e^{-u^2}\, du = \frac{\sqrt{\pi}}{4\sqrt{s}}.$$
The bound on $\bar p_s(n)$ is immediate from its formula.

(2) For $\theta \in [0, \pi]$, we have $0 \le \sin(\theta/2) \le \theta/2$ (so $4\sin^2(\theta/2) \le \theta^2$) and, by Taylor's theorem, $\cos\theta = 1 - \frac{\theta^2}{2} + \frac{\cos\xi}{24}\theta^4 \le 1 - \frac{\theta^2}{2} + \frac{\theta^4}{24}$ for some $\xi \in [0, \theta]$; hence $0 \le \theta^2 - 4\sin^2(\theta/2) = \theta^2 - 2(1 - \cos\theta) \le \frac{\theta^4}{12}$. Using $0 \le e^{-a} - e^{-d} \le (d - a) e^{-a}$ for $a \le d$ and $4\sin^2(\theta/2) \ge \frac{4}{\pi^2}\theta^2$, we obtain for every $n \in \mathbb{Z}$ and $s > 0$:
$$|p_s(n) - \bar p_s(n)| \le \frac{1}{\pi} \int_0^\pi \frac{s \theta^4}{12} e^{-\frac{4}{\pi^2} s \theta^2}\, d\theta + \frac{1}{\pi} \int_\pi^\infty e^{-s\theta^2}\, d\theta.$$
Extending the first integral to $[0, \infty)$ and substituting $u = \frac{2}{\pi}\sqrt{s}\,\theta$ (with $\int_0^\infty u^4 e^{-u^2}\,du = \frac{3\sqrt{\pi}}{8}$) yields $\frac{\pi^{9/2}}{1024} s^{-3/2}$. For the second integral, using $1 \le \theta/\pi$ on $[\pi, \infty)$ and $e^y \ge 1 + y \ge 2\sqrt{y}$ at $y = \pi^2 s > 0$ gives
$$\frac{1}{\pi} \int_\pi^\infty e^{-s\theta^2}\, d\theta \le \frac{1}{\pi^2} \int_\pi^\infty \theta e^{-s\theta^2}\, d\theta = \frac{e^{-\pi^2 s}}{2\pi^2 s} \le \frac{1}{4\pi^3} s^{-3/2}.$$
Thus $|p_s(n) - \bar p_s(n)| \le c_{\mathrm{diff}} s^{-3/2}$. By the triangle inequality and (1),
$$|p_s(x_1) p_s(x_2) - \bar p_s(x_1) \bar p_s(x_2)| \le p_s(x_1)|p_s(x_2) - \bar p_s(x_2)| + \bar p_s(x_2)|p_s(x_1) - \bar p_s(x_1)| \le c_{\mathrm{diff}}\left(\frac{\sqrt{\pi}}{4} + \frac{1}{2\sqrt{\pi}}\right) s^{-2}.$$
Multiplying by $2\pi$ yields (2); numerically $c_{\mathrm{diff}} < 0.177 < 1/5$ and $c_{2d} < 0.806 < 17/20$.

(3) For $\alpha = 0$ this reduces to $p_s(n) \le p_s(0)$ from (1); assume $\alpha \in (0, 1]$, and by symmetry $p_s(-n) = p_s(n)$, assume $n \ge 0$. The function $f(z) := e^{2s(\cos z - 1) - i n z}$ is entire and $2\pi$-periodic. By Cauchy's integral theorem on the rectangle with vertices $-\pi, \pi, \pi - i\alpha, -\pi - i\alpha$ (whose vertical-side integrals cancel by $2\pi$-periodicity),
$$p_s(n) = \frac{1}{2\pi} \int_{-\pi}^{\pi} e^{2s(\cos(\theta - i\alpha) - 1)} e^{-\alpha n - i n \theta}\, d\theta.$$
Since $\operatorname{Re}(\cos(\theta - i\alpha) - 1) = \cos\theta \cosh\alpha - 1 = (\cosh\alpha - 1) - (1 - \cos\theta)\cosh\alpha \le (\cosh\alpha - 1) - (1 - \cos\theta)$ (as $1 - \cos\theta \ge 0$ and $\cosh\alpha \ge 1$), taking moduli gives $p_s(n) \le e^{-\alpha n + 2s(\cosh\alpha - 1)} p_s(0)$. For $\alpha \in [0, 1]$,
$$2(\cosh\alpha - 1) = 2 \sum_{k=1}^\infty \frac{\alpha^{2k}}{(2k)!} \le 2(\cosh 1 - 1)\alpha^2 \le \frac{6}{5}\alpha^2,$$
since $2(\cosh 1 - 1) < 1.087 < 6/5$.

(4) Set $q_s(n) := \sum_{m \in \mathbb{Z}} p_s(n + mN)$, which converges absolutely by (1) and is $N$-periodic. For each $j \in \{0, \dots, N - 1\}$, $\sum_{n=0}^{N-1} q_s(n) e^{-i 2\pi j n / N} = \sum_{k \in \mathbb{Z}} p_s(k) e^{-i 2\pi j k / N} = e^{-4s\sin^2(\pi j / N)}$ by (1). Finite Fourier inversion on $\mathbb{Z}/N\mathbb{Z}$ gives $q_s(n) = p_s^{(N)}(n)$. Hence $0 \le p_s(n) \le p_s^{(N)}(n)$ (keeping the $m = 0$ term), while $|e^{i 2\pi j n / N}| = 1$ gives $p_s^{(N)}(n) \le p_s^{(N)}(0) = \sum_{m \in \mathbb{Z}} p_s(mN) \le 1$. Finally, set $J_N := \{-\lfloor (N - 1)/2 \rfloor, \dots, \lfloor N/2 \rfloor\}$ (a complete set of $N$ residues modulo $N$). By $N$-periodicity of $\sin^2(\pi j / N)$ and Jordan's inequality $4\sin^2(\pi r / N) \ge 16 r^2 / N^2$ for $1 \le r \le \lfloor N/2 \rfloor$,
$$p_s^{(N)}(0) = \frac{1}{N} \sum_{j \in J_N} e^{-4s\sin^2(\pi j / N)} \le \frac{1}{N} + \frac{2}{N} \sum_{r=1}^{\lfloor N/2 \rfloor} e^{-16 s r^2 / N^2} \le \frac{1}{N} + \frac{2}{N} \int_0^\infty e^{-16 s u^2 / N^2}\, du = \frac{1}{N} + \frac{\sqrt{\pi}}{4\sqrt{s}},$$
using $e^{-16 s r^2 / N^2} \le \int_{r-1}^r e^{-16 s u^2 / N^2}\,du$ (and when $N = 1$ the sum over $r$ is empty). $\square$

For $\tau > 0$ and $x = (x_1, x_2) \in \mathbb{Z}^2$, set $m := \sqrt{2\pi / \tau} > 0$ (so $m^2 = 2\pi / \tau$) and define the free-lattice massive Green's function
$$G_\tau^{\mathbb{Z}^2}(x) := 2\pi \int_0^\infty e^{-m^2 s} p_s(x_1) p_s(x_2)\, ds,$$
and write $(\Delta_{\mathbb{Z}^2} f)(x) := \sum_{e \in \{\pm e_1, \pm e_2\}} (f(x + e) - f(x))$.

**Lemma 6.2 (Free-lattice massive Green's function).** *For every $\tau > 0$ and every $x \in \mathbb{Z}^2$, $G_\tau^{\mathbb{Z}^2}(x) \in [0, \infty)$ satisfies $\bigl(-\frac{1}{2\pi}\Delta_{\mathbb{Z}^2} + \tau^{-1}\bigr) G_\tau^{\mathbb{Z}^2}(x) = \delta_{x, 0}$, together with*
$$2\pi \int_1^\infty e^{-(2\pi/\tau) s} p_s(x_1) p_s(x_2)\, ds < \log_+\!\left(\frac{\sqrt{\tau}}{|x|_\infty + 1}\right) + \frac{17}{10}$$
*and*
$$\log\!\left(\frac{\sqrt{\tau}}{|x|_\infty + 1}\right) - 3 < G_\tau^{\mathbb{Z}^2}(x) < \log_+\!\left(\frac{\sqrt{\tau}}{|x|_\infty + 1}\right) + 5.$$

*Proof.* Since $0 \le p_s(x_i) \le 1$, we have $0 \le G_\tau^{\mathbb{Z}^2}(x) \le 2\pi / m^2 = \tau < \infty$. Writing $\hat\lambda(k) := 4\sin^2(k_1/2) + 4\sin^2(k_2/2)$, Fubini's theorem gives
$$G_\tau^{\mathbb{Z}^2}(x) = \frac{1}{(2\pi)^2} \int_{[-\pi, \pi]^2} \frac{e^{-i k \cdot x}}{\frac{1}{2\pi}\hat\lambda(k) + \tau^{-1}}\, dk.$$
Since $-\Delta_{\mathbb{Z}^2}(e^{-i k \cdot x}) = \hat\lambda(k) e^{-i k \cdot x}$, applying $-\frac{1}{2\pi}\Delta_{\mathbb{Z}^2} + \tau^{-1}$ gives $\frac{1}{(2\pi)^2}\int_{[-\pi, \pi]^2} e^{-i k \cdot x}\,dk = \delta_{x, 0}$.

Next, note $2\pi \bar p_s(x_1) \bar p_s(x_2) = \frac{1}{2s} e^{-r^2/(4s)}$ where $r := |x|_2$, and define
$$J(m, r) := \frac{1}{2} \int_1^\infty \frac{1}{s} e^{-m^2 s - r^2/(4s)}\, ds.$$
By Lemma 6.1(2),
$$\left|2\pi \int_1^\infty e^{-m^2 s} p_s(x_1) p_s(x_2)\, ds - J(m, r)\right| \le c_{2d} \int_1^\infty s^{-2}\, ds = c_{2d} < \frac{17}{20}.$$
Set $s_0 := \max(1, r^2/4)$ and $s_1 := \max(s_0, m^{-2})$. For the upper bound on $J(m, r)$, split $[1, \infty) = [1, s_0] \cup [s_0, s_1] \cup [s_1, \infty)$:
- if $s_0 > 1$ (so $s_0 = r^2/4$), substituting $u = s_0/s$ gives $\int_1^{s_0} s^{-1} e^{-s_0/s}\,ds = \int_1^{s_0} u^{-1} e^{-u}\,du \le \int_1^\infty e^{-u}\,du = e^{-1}$ (and if $s_0 = 1$ the integral is $0$);
- $\int_{s_0}^{s_1} s^{-1}\,ds = \log(s_1/s_0) = \log_+\bigl(\frac{1}{m^2 s_0}\bigr)$;
- since $s_1 \ge m^{-2}$, substituting $u = m^2 s$ gives $\int_{s_1}^\infty s^{-1} e^{-m^2 s}\,ds \le \int_1^\infty u^{-1} e^{-u}\,du \le e^{-1}$.

Thus $J(m, r) \le \frac{1}{2}\log_+\bigl(\frac{\tau}{2\pi s_0}\bigr) + e^{-1}$. For every $x \in \mathbb{Z}^2$, $(|x|_\infty + 1)^2 \le 16 s_0$ (trivially $1 \le 16$ if $x = 0$, and $(|x|_\infty + 1)^2 \le 4|x|_\infty^2 \le 4 r^2 = 16(r^2/4)$ if $|x|_\infty \ge 1$). Since $\frac{8}{\pi} > 1$ and $\log_+(a d) \le \log a + \log_+ d$ for $a > 1, d > 0$,
$$J(m, r) \le \log_+\!\left(\frac{\sqrt{\tau}}{|x|_\infty + 1}\right) + c_{J, +}, \qquad c_{J, +} := \frac{1}{2}\log\frac{8}{\pi} + e^{-1} < \frac{17}{20}.$$
Adding $c_{2d} < \frac{17}{20}$ yields the stated bound on the $[1, \infty)$ integral (since $\frac{17}{20} + \frac{17}{20} = \frac{17}{10}$). For the $[0, 1]$ integral, Lemma 6.1(1) and $\frac{\pi}{16} < 1$ give
$$0 \le 2\pi \int_0^1 e^{-m^2 s} p_s(x_1) p_s(x_2)\, ds \le 2\pi \int_0^1 \min\!\left(1, \frac{\pi}{16 s}\right) ds = \frac{\pi^2}{8}\left(1 + \log\frac{16}{\pi}\right) =: c_{\mathrm{short}} < \frac{33}{10}.$$
Since $\frac{33}{10} + \frac{17}{10} = 5$, we obtain $G_\tau^{\mathbb{Z}^2}(x) < \log_+(\frac{\sqrt{\tau}}{|x|_\infty + 1}) + 5$.

For the lower bound on $J(m, r)$, if $s_0 < m^{-2}$, then using $e^{-u} \ge 1 - u$ and $r^2/4 \le s_0$ gives
$$2 J(m, r) \ge \int_{s_0}^{m^{-2}} \left(\frac{1}{s} - m^2 - \frac{s_0}{s^2}\right) ds = \log\frac{1}{m^2 s_0} - 2(1 - m^2 s_0) \ge \log\frac{1}{m^2 s_0} - 2;$$
if $s_0 \ge m^{-2}$, then $2 J(m, r) \ge 0 \ge \log\frac{1}{m^2 s_0} - 2$ holds trivially. Since $r^2 \le 2|x|_\infty^2$, we have $s_0 \le \max(1, |x|_\infty^2/2) \le (|x|_\infty + 1)^2$, so
$$J(m, r) \ge \log\!\left(\frac{\sqrt{\tau}}{|x|_\infty + 1}\right) - c_{J, -}, \qquad c_{J, -} := \frac{1}{2}\log(2\pi) + 1 < 2.$$
Because the $[0, 1]$ integral is nonnegative and $c_{2d} + c_{J, -} < \frac{17}{20} + 2 < 3$, the lower bound on $G_\tau^{\mathbb{Z}^2}(x)$ follows. $\square$

**Proposition 6.3 (Dirichlet-box Green's function).** *Let $M \in \mathbb{Z}_{\ge 1}$ and $\tau \in [M^2, (M + 1)^2)$. Equip $B_M = \{-M, \dots, M\}^2$ with $d(y, z) := |y - z|_\infty$, and set $G_{\tau, B_M}^D := (Q_{\tau, B_M}^D)^{-1}$. Then $(B_M, d, G_{\tau, B_M}^D)$ satisfies all hypotheses of Proposition 5.2 with $h_0 = 0$, $K_+ = 6$, and $K_- = 10$. Moreover,*
$$\frac{\tau}{2} < \sum_{x \in B_M} G_{\tau, B_M}^D(x, 0) \le \tau \qquad \text{and} \qquad \sum_{x, y \in B_M} G_{\tau, B_M}^D(x, y) \le 9 \tau^2.$$

*Proof.* Clearly $d$ is an integer-valued metric, $|B_M| = (2M + 1)^2 \le (3M)^2 = 9 M^2$, $|\{y \in B_M : |y|_\infty \le r\}| \le (2\lfloor r \rfloor + 1)^2 \le (2r + 1)^2$ for all $r \ge 0$, $h_0 = 0$, and $G_{\tau, B_M}^D$ is symmetric and strictly positive definite.

Set $\partial_{\mathrm{ext}} B_M := \{w \in \mathbb{Z}^2 \setminus B_M : |w - z|_1 = 1 \text{ for some } z \in B_M\}$ (note $|w|_\infty = M + 1$ for every $w \in \partial_{\mathrm{ext}} B_M$) and $L_\tau := -\frac{1}{2\pi}\Delta_{\mathbb{Z}^2} + \tau^{-1}$. We use the discrete maximum principle: if $f : B_M \cup \partial_{\mathrm{ext}} B_M \to \mathbb{R}$ satisfies $L_\tau f \ge 0$ on $B_M$ and $f \ge 0$ on $\partial_{\mathrm{ext}} B_M$, then $f \ge 0$ on $B_M$. Indeed, if $\min_{B_M} f < 0$ were attained at $z_* \in B_M$, then $f(z_*) \le f(z_* + e)$ for all $e \in \{\pm e_1, \pm e_2\}$, giving $L_\tau f(z_*) = \frac{1}{2\pi}\sum_e (f(z_*) - f(z_* + e)) + \tau^{-1} f(z_*) \le \tau^{-1} f(z_*) < 0$, a contradiction.

For fixed $y \in B_M$, extend $g_y(z) := G_{\tau, B_M}^D(z, y)$ by $0$ on $\partial_{\mathrm{ext}} B_M$. Then $L_\tau g_y(z) = (Q_{\tau, B_M}^D g_y)_z = \delta_{z, y}$ on $B_M$. Set $h_y(z) := G_\tau^{\mathbb{Z}^2}(z - y) - g_y(z)$ and $C_{\mathrm{bd}}(y) := \max_{w \in \partial_{\mathrm{ext}} B_M} G_\tau^{\mathbb{Z}^2}(w - y) \ge 0$. By Lemma 6.2, $L_\tau h_y = 0$ on $B_M$, while $0 \le h_y \le C_{\mathrm{bd}}(y)$ on $\partial_{\mathrm{ext}} B_M$ and $L_\tau(C_{\mathrm{bd}}(y) - h_y) = \tau^{-1} C_{\mathrm{bd}}(y) \ge 0$ on $B_M$. Applying the discrete maximum principle to $g_y$, $h_y$, and $C_{\mathrm{bd}}(y) - h_y$ yields, for all $z \in B_M$,
$$0 \le G_{\tau, B_M}^D(z, y) \le G_\tau^{\mathbb{Z}^2}(z - y) \qquad \text{and} \qquad G_{\tau, B_M}^D(z, y) \ge G_\tau^{\mathbb{Z}^2}(z - y) - C_{\mathrm{bd}}(y).$$
Since $M \le \sqrt{\tau} < M + 1 \le 2M$ (as $M \ge 1$), Lemma 6.2 and $\log 2 < 1$ give, for all $y, z \in B_M$,
$$G_{\tau, B_M}^D(y, z) < \log_+\!\left(\frac{2M}{|y - z|_\infty + 1}\right) + 5 \le \log_+\!\left(\frac{M}{|y - z|_\infty + 1}\right) + \log 2 + 5 < \log_+\!\left(\frac{M}{|y - z|_\infty + 1}\right) + 6,$$
establishing (G1) with $K_+ = 6$. For $y, z \in S_{\mathrm{in}}$ (so $|y|_\infty \le M/2$) and any $w \in \partial_{\mathrm{ext}} B_M$, we have $|w - y|_\infty \ge (M + 1) - M/2 = M/2 + 1$, so $\frac{\sqrt{\tau}}{|w - y|_\infty + 1} < \frac{2M}{M/2 + 2} < 4$, and Lemma 6.2 gives $C_{\mathrm{bd}}(y) < \log 4 + 5$. Since also $\sqrt{\tau} \ge M$, Lemma 6.2 and symmetry of $G_{\tau, B_M}^D$ give
$$G_{\tau, B_M}^D(y, z) > \log\!\left(\frac{M}{|y - z|_\infty + 1}\right) - 3 - (\log 4 + 5) > \log\!\left(\frac{M}{|y - z|_\infty + 1}\right) - 10,$$
since $8 + 2\log 2 < 10$, establishing (G2) with $K_- = 10$.

Finally, define $u(z) := \sum_{y \in B_M} G_{\tau, B_M}^D(z, y)$ for $z \in B_M$ and $u(z) := 0$ on $\partial_{\mathrm{ext}} B_M$, so $L_\tau u = 1$ on $B_M$. Applying the discrete maximum principle to $\tau - u$ (as $L_\tau(\tau - u) = 0$ on $B_M$ and $\tau - u = \tau > 0$ on $\partial_{\mathrm{ext}} B_M$) gives $u(z) \le \tau$ for all $z \in B_M$. Hence $\sum_{x, y \in B_M} G_{\tau, B_M}^D(x, y) = \sum_{x \in B_M} u(x) \le |B_M| \tau \le 9 M^2 \tau \le 9 \tau^2$. For the lower bound, set
$$w(z) := c_w\bigl((M + 1)^2 - |z|_2^2\bigr), \qquad c_w := \left(\frac{2}{\pi} + \frac{(M + 1)^2}{\tau}\right)^{-1}.$$
On $\partial_{\mathrm{ext}} B_M$, $|z|_2^2 \ge |z|_\infty^2 = (M + 1)^2$, so $w(z) \le 0 = u(z)$. On $B_M$, $-\Delta_{\mathbb{Z}^2}((M + 1)^2 - z_1^2 - z_2^2) = 4$, so
$$L_\tau w(z) = c_w\left(\frac{2}{\pi} + \frac{(M + 1)^2 - |z|_2^2}{\tau}\right) \le c_w\left(\frac{2}{\pi} + \frac{(M + 1)^2}{\tau}\right) = 1 = L_\tau u(z).$$
The discrete maximum principle gives $u \ge w$ on $B_M$. Using $\tau < (M + 1)^2$ and $\frac{2}{\pi} < 1$,
$$\sum_{x \in B_M} G_{\tau, B_M}^D(x, 0) = u(0) \ge w(0) = \frac{\tau}{1 + \frac{2}{\pi}\frac{\tau}{(M + 1)^2}} > \frac{\tau}{1 + 2/\pi} > \frac{\tau}{2}. \qquad \square$$

**Proposition 6.4 (Torus Green's function).** *Let $N \in \mathbb{Z}_{\ge 1}$ (under either the periodic-shift or the simple-graph convention when $N = 2$) and let $\tau \ge N^2$. Equip $\Lambda_N = (\mathbb{Z}/N\mathbb{Z})^2$ with the quotient $\ell^\infty$ metric*
$$d(y, z) := \max_{i \in \{1, 2\}} \min_{m \in \mathbb{Z}} |y_i - z_i + mN|,$$
*and set $G_\tau^{\mathrm{tor}} := (Q_0 + \tau^{-1} I_{\Lambda_N})^{-1}$. Then $(\Lambda_N, d, G_\tau^{\mathrm{tor}})$ satisfies all hypotheses of Proposition 5.2 with $M = N$, $h_0 = \tau / N^2 \ge 1$, $S_{\mathrm{in}} = \Lambda_N$, $K_+ = 18$, and $K_- = 6$. Moreover,*
$$\sum_{x \in \Lambda_N} G_\tau^{\mathrm{tor}}(x, 0) = \tau \qquad \text{and} \qquad \sum_{x, y \in \Lambda_N} G_\tau^{\mathrm{tor}}(x, y) = N^2 \tau \le \tau^2.$$

*Proof.* Clearly $d$ is an integer-valued metric taking values in $\{0, 1, \dots, \lfloor N/2 \rfloor\}$, so $S_{\mathrm{in}} = \Lambda_N$. Also $|\Lambda_N| = N^2 \le 9 N^2$, and every $y \in \Lambda_N$ with $d(y, 0) \le r$ has a representative in $[-\lfloor r \rfloor, \lfloor r \rfloor]^2 \cap \mathbb{Z}^2$, so $|\{y \in \Lambda_N : d(y, 0) \le r\}| \le (2r + 1)^2$. Since $Q_0$ is symmetric positive semidefinite, $G_\tau^{\mathrm{tor}}$ is symmetric strictly positive definite. For each $y \in \Lambda_N$, $G_\tau^{\mathrm{tor}}(z, y) \ge 0$ for all $z \in \Lambda_N$: if $f(z) := G_\tau^{\mathrm{tor}}(z, y)$ had a strictly negative minimum at $z_*$, then since $Q_0$ is ferromagnetic with $Q_0 \mathbf{1} = 0$, we would have $\delta_{z_*, y} = \sum_{w \ne z_*} (-(Q_0)_{z_*, w})(f(z_*) - f(w)) + \tau^{-1} f(z_*) \le \tau^{-1} f(z_*) < 0$, a contradiction. Since $(Q_0 + \tau^{-1} I)\mathbf{1} = \tau^{-1}\mathbf{1}$, we have $G_\tau^{\mathrm{tor}}\mathbf{1} = \tau \mathbf{1}$, giving $\sum_x G_\tau^{\mathrm{tor}}(x, 0) = \tau$ and $\sum_{x, y} G_\tau^{\mathrm{tor}}(x, y) = N^2 \tau \le \tau^2$.

It remains to verify (G1) and (G2) with $K_+ = 18$ and $K_- = 6$.

*Case $N = 1$.* Here $Q_0 = 0$ and $G_\tau^{\mathrm{tor}}(0, 0) = \tau = h_0 + \log 1$, so (G1) and (G2) hold trivially.

*Case $N = 2$, simple-graph convention.* The orthonormal basis $\psi_j(x) := \frac{1}{2}(-1)^{j_1 x_1 + j_2 x_2}$ ($j \in \{0, 1\}^2$) diagonalizes $Q_0$ with eigenvalues $(j_1 + j_2)/\pi \in \{0, \pi^{-1}, \pi^{-1}, 2\pi^{-1}\}$. Thus
$$\left|G_\tau^{\mathrm{tor}}(y, z) - \frac{\tau}{4}\right| = \left|\frac{1}{4}\sum_{j \in \{0, 1\}^2 \setminus \{0\}} \frac{(-1)^{j \cdot (y - z)}}{(j_1 + j_2)/\pi + \tau^{-1}}\right| \le \frac{1}{4}\left(\pi + \pi + \frac{\pi}{2}\right) = \frac{5\pi}{8} < 2.$$
Since $d(y, z) \in \{0, 1\}$, we have $0 \le \log\frac{2}{d(y, z) + 1} \le \log 2 < 1$, so (G1) and (G2) hold with $K_+ = 2 < 18$ and $K_- = 3 < 6$.

*Case $N \ge 2$, periodic-shift convention (covering all $N \ge 3$ and the $N = 2$ multigraph convention).* With $J_N = \{-\lfloor (N - 1)/2 \rfloor, \dots, \lfloor N/2 \rfloor\}$, the orthonormal Fourier basis $\psi_j(x) := N^{-1} e^{i 2\pi j \cdot x / N}$ ($j \in J_N^2$) diagonalizes $Q_0$ with eigenvalues $\mu_j := \frac{1}{2\pi}\bigl(4\sin^2\frac{\pi j_1}{N} + 4\sin^2\frac{\pi j_2}{N}\bigr)$. Hence, for any $\tau' > 0$ and any representative $x = (x_1, x_2) \in \mathbb{Z}^2$ of $y - z \pmod{N\mathbb{Z}^2}$ with $|x|_\infty = d(y, z) \le N/2$,
$$G_{\tau'}^{\mathrm{tor}}(y, z) = \frac{1}{N^2} \sum_{j \in J_N^2} \frac{e^{i 2\pi j \cdot x / N}}{\mu_j + (\tau')^{-1}}.$$

First compare $\tau \ge N^2$ with $\tau' = N^2$ after removing the $j = 0$ mode. For $j \in J_N^2 \setminus \{0\}$, Jordan's inequality gives $\mu_j \ge \frac{1}{2\pi} \cdot \frac{16 |j|_2^2}{N^2} = \frac{8 |j|_2^2}{\pi N^2} \ge \frac{8 |j|_\infty^2}{\pi N^2}$, and $0 \le (\mu_j + \tau^{-1})^{-1} - (\mu_j + N^{-2})^{-1} \le N^{-2} \mu_j^{-2}$. Since $|\{j \in \mathbb{Z}^2 : |j|_\infty = r\}| = (2r + 1)^2 - (2r - 1)^2 = 8r$ and $\sum_{r=1}^\infty r^{-3} \le 1 + \int_1^\infty u^{-3}\,du = \frac{3}{2}$,
$$\left|\bigl(G_\tau^{\mathrm{tor}}(y, z) - h_0\bigr) - \bigl(G_{N^2}^{\mathrm{tor}}(y, z) - 1\bigr)\right| \le \frac{1}{N^2} \sum_{j \in J_N^2 \setminus \{0\}} \frac{\pi^2 N^2}{64 |j|_\infty^4} \le \frac{\pi^2}{64} \sum_{r=1}^\infty \frac{8r}{r^4} \le \frac{3\pi^2}{16} =: c_{\mathrm{dft}} < \frac{19}{10}.$$

Next, substituting $(\mu_j + N^{-2})^{-1} = 2\pi \int_0^\infty e^{-(2\pi \mu_j + 2\pi/N^2)s}\,ds$ yields the heat-kernel representation of $G_{N^2}^{\mathrm{tor}}(y, z)$:
$$G_{N^2}^{\mathrm{tor}}(y, z) = 2\pi \int_0^\infty e^{-(2\pi/N^2) s} p_s^{(N)}(x_1) p_s^{(N)}(x_2)\, ds.$$
For the lower bound, Lemma 6.1(4) gives $p_s^{(N)}(x_i) \ge p_s(x_i) \ge 0$, so $G_{N^2}^{\mathrm{tor}}(y, z) \ge G_{N^2}^{\mathbb{Z}^2}(x) > \log\frac{N}{d(y, z) + 1} - 3$ by Lemma 6.2. Combining with $c_{\mathrm{dft}} < 2$ gives
$$G_\tau^{\mathrm{tor}}(y, z) > h_0 + \log\!\left(\frac{N}{d(y, z) + 1}\right) - 3 - 1 - 2 = h_0 + \log\!\left(\frac{N}{d(y, z) + 1}\right) - 6,$$
proving (G2) with $K_- = 6$.

For the upper bound, set $s_* := \max(1, N^2/64)$ and split $[0, \infty) = [0, 1] \cup [1, s_*] \cup [s_*, \infty)$:
- *On $[0, 1]$:* since $p_s^{(N)}(x_i) \le 1$, the integral is at most $2\pi < \frac{63}{10}$.
- *On $[1, s_*]$:* if $N \le 8$, then $s_* = 1$ and the integral is $0$. If $N > 8$, expand $p_s^{(N)}(x_1) p_s^{(N)}(x_2) = \sum_{m \in \mathbb{Z}^2} p_s(x_1 + m_1 N) p_s(x_2 + m_2 N)$ by Lemma 6.1(4) and Tonelli's theorem. By Lemma 6.2, the $m = (0, 0)$ term is strictly less than $\log_+(\frac{N}{d(y, z) + 1}) + \frac{17}{10}$. For $m \in \mathbb{Z}^2 \setminus \{0\}$ with $r := |m|_\infty \ge 1$, we have $|x + mN|_\infty \ge rN - N/2 = (r - \frac{1}{2})N$. Applying Lemma 6.1(3) with $\alpha = s^{-1/2} \in (0, 1]$ to a coordinate attaining $|x + mN|_\infty$ and Lemma 6.1(1) to the other gives $p_s(x_1 + m_1 N) p_s(x_2 + m_2 N) \le e^{-(r - 1/2)N/\sqrt{s} + 6/5} \frac{\pi}{16 s}$. Substituting $u = (r - \frac{1}{2})N/\sqrt{s}$ ($ds/s = -2\,du/u$, with $u = 8r - 4$ at $s = N^2/64$) yields
  $$2\pi \int_1^{N^2/64} e^{-(2\pi/N^2)s} p_s(x_1 + m_1 N) p_s(x_2 + m_2 N)\, ds \le \frac{\pi^2}{4} e^{6/5} \int_{8r - 4}^\infty \frac{e^{-u}}{u}\, du \le \frac{\pi^2}{4} e^{6/5} \frac{e^{-(8r - 4)}}{8r - 4}.$$
  Summing over $m \ne 0$ and using $\frac{8r}{8r - 4} = \frac{2r}{2r - 1} \le 2$ for all $r \ge 1$ bounds the $m \ne 0$ sum by
  $$\frac{\pi^2}{2} e^{6/5} \sum_{r=1}^\infty e^{-(8r - 4)} = \frac{\pi^2}{2} \frac{e^{-14/5}}{1 - e^{-8}} =: c_{\mathrm{lo}} < \frac{1}{3}.$$
  Thus, for all $N \ge 2$, the $[1, s_*]$ integral is strictly less than $\log_+(\frac{N}{d(y, z) + 1}) + \frac{17}{10} + \frac{1}{3}$.
- *On $[s_*, \infty)$:* extending to $[N^2/64, \infty)$, applying Lemma 6.1(4), and substituting $u = s/N^2$ gives
  $$2\pi \int_{N^2/64}^\infty e^{-(2\pi/N^2)s} \left(\frac{1}{N} + \frac{\sqrt{\pi}}{4\sqrt{s}}\right)^2 ds = 2\pi \int_{1/64}^\infty e^{-2\pi u}\left(1 + \frac{\sqrt{\pi}}{2\sqrt{u}} + \frac{\pi}{16 u}\right) du.$$
  Using $2\pi \int_0^\infty e^{-2\pi u}\,du = 1$, $\int_0^\infty u^{-1/2} e^{-2\pi u}\,du = 2^{-1/2}$, and (since $\frac{1}{64} < \frac{1}{2\pi}$)
  $$\int_{1/64}^\infty \frac{e^{-2\pi u}}{u}\, du \le \int_{1/64}^{1/(2\pi)} \frac{du}{u} + \int_{1/(2\pi)}^\infty 2\pi e^{-2\pi u}\, du = \log\frac{32}{\pi} + e^{-1},$$
  this integral is at most $c_{\mathrm{hi}} := 1 + \frac{\pi^{3/2}}{\sqrt{2}} + \frac{\pi^2}{8}\bigl(\log\frac{32}{\pi} + e^{-1}\bigr) < \frac{17}{2}$.

Combining the three intervals with the Fourier comparison to $\tau \ge N^2$ yields
$$G_\tau^{\mathrm{tor}}(y, z) - h_0 < \log_+\!\left(\frac{N}{d(y, z) + 1}\right) + \frac{63}{10} + \frac{17}{10} + \frac{1}{3} + \frac{17}{2} - 1 + \frac{19}{10} = \log_+\!\left(\frac{N}{d(y, z) + 1}\right) + \frac{266}{15},$$
and since $\frac{266}{15} < 18$, this establishes (G1) with $K_+ = 18$. $\square$

---

## 7. Proofs of Theorems 1.1 and 1.2

*Proof of Theorem 1.2.* By Lemma 1.3, we may assume $b \in (0, 1)$ and set $N := L/\varepsilon \in \mathbb{Z}_{\ge 1}$, $\kappa := \mu \varepsilon^{2+2b^2}$, and $\tau := t/\varepsilon^2$. If $L < 4\varepsilon$, the interval $[\varepsilon^2, L^2/16]$ is empty and there is nothing to prove. Otherwise $t \in [\varepsilon^2, L^2/16]$ gives $1 \le \tau \le N^2 / 16$. Set $M := \lfloor \sqrt{\tau} \rfloor \in \mathbb{Z}_{\ge 1}$. Then $M \le \sqrt{\tau} < M + 1 \le 2M$ (so $\tau \in [M^2, (M + 1)^2)$ and $M > \frac{1}{2}\sqrt{\tau}$), and $N \ge 4\sqrt{\tau} \ge 4M \ge 2M + 2$.

Check the exponent choice: since $0 < q_0 = p - 1 < q_* = \min(1, b^{-2} - 1) \le 1$, the integer $k = \lfloor \frac{q_*}{2(q_* - q_0)} \rfloor + 1 \ge 1$ satisfies $2k > \frac{q_*}{q_* - q_0}$, hence $2k q_0 < (2k - 1) q_*$, so $q = \frac{2k}{2k - 1} q_0 \in (q_0, q_*)$ and $\eta_q = 2q(1 - b^2(1 + q)) > 0$. Set $r := 2k$ and $r' := \frac{2k}{2k - 1}$, so $\frac{1}{r} + \frac{1}{r'} = 1$ and $q_0 r' = q$.

Write $G^D := G_{\tau, B_M}^D$. By Proposition 6.3, Proposition 5.2 applies to $(B_M, d, G^D)$ with $h_0 = 0$, $K_+ = 6$, and $K_- = 10$, and we have $b\tau \le I_{B_M} \le 2b\tau$ and $\sigma_\Phi \le 3\tau$. Since $M \le \sqrt{\tau}$, we have $M^{2+2b^2} \le \tau^{1+b^2}$, so Proposition 5.2(2) raised to the power $1/r'$ yields
$$\bigl(\mathbb{E}_{G^D}[W^q]\bigr)^{1/r'} \le A_{b, p}\, (\kappa \tau^{1+b^2})^{p-1}, \qquad A_{b, p} := \left(\frac{3}{1 - 2^{-\eta_q}}\right)^{\frac{2k-1}{2k}} \left(\frac{C_0(b, q, 6, 10)}{8 b^2}\right)^{p-1}.$$
For a standard Gaussian $Z \sim \mathcal{N}(0, 1)$, integration by parts gives $\mathbb{E}[Z^{2j}] = (2j - 1)\mathbb{E}[Z^{2j-2}]$, so $\mathbb{E}[Z^{2k}] = \prod_{j=1}^k (2j - 1) \le (2k)^k$. Since $\Phi_{B_M} \sim \mathcal{N}(0, \sigma_\Phi^2)$, we have $(\mathbb{E}_{G^D}[\Phi_{B_M}^{2k}])^{1/(2k)} \le \sqrt{2k}\,\sigma_\Phi$. Using $0 \le 1 - e^{-W} \le W^{q_0}$ and Hölder's inequality with exponents $(r, r')$ (also for $\mathbb{E}_{G^D}[1 - e^{-W}] \le (\mathbb{E}_{G^D}[(1 - e^{-W})^{r'}])^{1/r'}$), we obtain
$$\mathbb{E}_{G^D}[(\Phi_{B_M} + I_{B_M}) e^{-W}] = I_{B_M} - I_{B_M}\mathbb{E}_{G^D}[1 - e^{-W}] - \mathbb{E}_{G^D}[\Phi_{B_M}(1 - e^{-W})]$$
$$\ge I_{B_M} - (I_{B_M} + \sqrt{2k}\,\sigma_\Phi)\bigl(\mathbb{E}_{G^D}[W^q]\bigr)^{1/r'} \ge b\tau - (2b + 3\sqrt{2k})\tau A_{b, p}(\kappa \tau^{1+b^2})^{p-1}.$$
By (G1) and (G2) at $y = z = 0$ and $\frac{1}{2}\sqrt{\tau} < M \le \sqrt{\tau}$,
$$2^{-2b^2} e^{-20 b^2} \tau^{b^2} \le e^{2b^2 G^D(0, 0)} \le e^{12 b^2} \tau^{b^2}.$$
By Proposition 4.3, $\langle \Phi_{B_M}\sinh(2b\varphi_0)\rangle_{\tau, B_M}^D \ge 0$, so its numerator $\mathbb{E}_{G^D}[\Phi_{B_M}\sinh(2b\varphi_0) e^{-V_{B_M}}]$ is nonnegative; since $0 < \mathbb{E}_{G^D}[e^{-V_{B_M}}] < 1$, combining Proposition 4.3 with Proposition 5.2(1) gives
$$1 - \frac{\tilde\chi_\tau}{\tau} \ge \frac{\kappa}{2b} e^{2b^2 G^D(0, 0)}\,\mathbb{E}_{G^D}[(\Phi_{B_M} + I_{B_M}) e^{-W}]$$
$$\ge 2^{-(1 + 2b^2)} e^{-20 b^2} (\kappa \tau^{1+b^2}) - \left(1 + \frac{3\sqrt{2k}}{2b}\right) e^{12 b^2} A_{b, p}\, (\kappa \tau^{1+b^2})^p,$$
where we applied the lower bound on $e^{2b^2 G^D(0, 0)}$ to the positive term and the upper bound to the subtracted nonnegative term. By Lemma 1.3, $\tilde\chi_\tau / \tau = \chi_t / t$ and $\kappa \tau^{1+b^2} = \mu t^{1+b^2}$. Rearranging and multiplying by $t$ yields Theorem 1.2 (which matches the form of [ABBD26a, (2.13)] upon replacing $C_p(b)$ by $C_p(b)^{1/p}$). $\square$

*Proof of Theorem 1.1.* By Lemma 1.3, we may assume $b \in (0, 1)$, set $N := L/\varepsilon \in \mathbb{Z}_{\ge 1}$ and $\kappa := \mu \varepsilon^{2+2b^2} > 0$, and it suffices to prove that $\tilde\nu$ satisfies the log-Sobolev inequality of Corollary 3.5 with a constant $\rho \ge c(b)\,\kappa^{1/(1+b^2)}$ (noting also that $\nu$ has a strictly positive density with respect to Lebesgue measure, so Lebesgue-a.e. and $\nu$-a.e. coincide).

Write $q := q(b) = (1 - b^2)/2 \in (0, 1/2)$, $\eta := \eta(b)$, $C_0 := C_0(b, q, 18, 10)$, $\delta_1 := \delta_1(b)$, $\delta_2 := \delta_2(b)$, and $\delta_0 := \delta_0(b)$. Observe that
$$1 - b^2(1 + q) = (1 - b^2)\left(1 - \frac{b^2}{2}\right) > 0, \qquad 2q\bigl(1 - b^2(1 + q)\bigr) = (1 - b^2)^2\left(1 - \frac{b^2}{2}\right) = \eta > 0,$$
so $q \in (0, \min(1, b^{-2} - 1))$ and $0 < 1 - 2^{-\eta} < 1$. Because $C_0 > 9 > 8$ (so $8 b^2 / C_0 < b^2$), $0 < \frac{b^2(1 - 2^{-\eta})}{432} < b^2 < 1$, and $1/q > 2$, we have
$$0 < \delta_0 < \delta_2 < \delta_1 < b^2 \cdot (b^2)^2 = b^6 < 1.$$
Moreover, whenever Proposition 5.2 applies with $K_+ = 18$, $K_- = 10$, and $\kappa \Lambda_0 \le \delta_1$, Proposition 5.2(2) yields
$$\mathbb{E}_G[W^q] \le \frac{3}{1 - 2^{-\eta}}\left(\frac{C_0}{8 b^2}\,\delta_1\right)^q = \frac{3}{1 - 2^{-\eta}} \cdot \frac{b^2(1 - 2^{-\eta})}{432} = \frac{b^2}{144}.$$

Set $s := \kappa N^{2+2b^2} > 0$, and note that $\kappa^{1/(1+b^2)} = N^{-2} s^{1/(1+b^2)}$. We partition all pairs $(N, \kappa) \in \mathbb{Z}_{\ge 1} \times (0, \infty)$ into three exhaustive cases.

*Case 1: $\kappa \ge \delta_0$ and $s > \delta_2$ (coarse lattice).* By Corollary 3.5(1), we may take $\rho = \kappa$. Then
$$\frac{1}{\rho} = \kappa^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}} \le \delta_0^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}} \le 65 e^{20 b^2} \delta_0^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}}.$$

*Case 2: $\kappa < \delta_0$ and $s > \delta_2$ (large torus, fine lattice).* Set $R_* := (\delta_0 / \kappa)^{1/(2+2b^2)} = \frac{1}{4}(\delta_2 / \kappa)^{1/(2+2b^2)} > 1$ and $M := \lfloor R_* \rfloor \in \mathbb{Z}_{\ge 1}$. Then $R_* < M + 1 \le 2M$, so $\frac{1}{2} R_* < M \le R_*$. Since $s = \kappa N^{2+2b^2} > \delta_2$, we have
$$N > \left(\frac{\delta_2}{\kappa}\right)^{\frac{1}{2+2b^2}} = 4 R_* \ge 4 M \ge 2M + 2.$$
Set $\tau := M^2 \ge 1$ and $h_0 := 0$. By Proposition 6.3 (since $6 \le 18$), $(B_M, d, G_{\tau, B_M}^D)$ satisfies the hypotheses of Proposition 5.2 with $K_+ = 18$, $K_- = 10$, $I_{B_M} \ge b\tau$, and $\sigma_\Phi \le 3\tau$. Furthermore,
$$\kappa \Lambda_0 = \kappa M^{2+2b^2} \le \kappa R_*^{2+2b^2} = \delta_0 < \delta_1,$$
so $\mathbb{E}_{G_{\tau, B_M}^D}[W^q] \le b^2 / 144$. By Proposition 4.3 and Proposition 5.2(3),
$$m^2 := \frac{1}{\tau} - \frac{\tilde\chi_\tau}{\tau^2} \ge \frac{e^{-20 b^2}}{4}\,\kappa M^{2b^2} = \frac{e^{-20 b^2}}{4}\,\frac{\kappa M^{2+2b^2}}{M^2} > \frac{e^{-20 b^2} \delta_0}{4 \cdot 2^{2+2b^2} M^2} > 0,$$
using $\kappa M^{2+2b^2} > 2^{-(2+2b^2)} \kappa R_*^{2+2b^2} = 2^{-(2+2b^2)} \delta_0$. Since $\tau = M^2 \le R_*^2 = \delta_0^{1/(1+b^2)} \kappa^{-1/(1+b^2)}$, Corollary 3.5(2) gives a log-Sobolev constant $\rho$ satisfying
$$\frac{1}{\rho} = \tau + \frac{1}{m^2} \le \left(1 + \frac{4 \cdot 2^{2+2b^2} e^{20 b^2}}{\delta_0}\right) \delta_0^{\frac{1}{1+b^2}} \kappa^{-\frac{1}{1+b^2}} = \left(\delta_0^{\frac{1}{1+b^2}} + 4 \cdot 2^{2+2b^2} e^{20 b^2} \delta_0^{-\frac{b^2}{1+b^2}}\right) \kappa^{-\frac{1}{1+b^2}}.$$
Since $0 < \delta_0 < 1$ (so $\delta_0^{1/(1+b^2)} < 1 < e^{20 b^2} \delta_0^{-b^2/(1+b^2)}$) and $4 \cdot 2^{2+2b^2} < 4 \cdot 16 = 64$, we obtain
$$\frac{1}{\rho} \le 65 e^{20 b^2} \delta_0^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}}.$$

*Case 3: $s \le \delta_2$ (small torus).* Recall $\delta_2 = \delta_1 e^{-2b^2(2+q)}$, so $\log(\delta_1 / s) \ge 2b^2(2 + q)$. Define
$$h_0 := \frac{1}{2 b^2 (2 + q)} \log\!\left(\frac{\delta_1}{s}\right) \ge 1, \qquad \tau := h_0 N^2 \ge N^2.$$
By Proposition 6.4 (since $6 \le 10$), $(\Lambda_N, d, G_\tau^{\mathrm{tor}})$ satisfies the hypotheses of Proposition 5.2 with $M = N$, $h_0 = \tau/N^2$, $S_{\mathrm{in}} = \Lambda_N$, $K_+ = 18$, $K_- = 10$, $I_{\Lambda_N} = 2b\tau \ge b\tau$, and $\sigma_\Phi = N\sqrt{\tau} \le \tau \le 3\tau$. Moreover,
$$\kappa \Lambda_0 = \kappa N^{2+2b^2} e^{2b^2(2+q) h_0} = s \cdot \frac{\delta_1}{s} = \delta_1,$$
so $\mathbb{E}_{G_\tau^{\mathrm{tor}}}[W^q] \le b^2 / 144$. Since $\langle \cdot \rangle_\tau = \langle \cdot \rangle_{G_\tau^{\mathrm{tor}}, V_{\Lambda_N}}$, Lemma 4.1 and Proposition 5.2(3) yield
$$m^2 := \frac{1}{\tau} - \frac{\tilde\chi_\tau}{\tau^2} \ge \frac{e^{-20 b^2}}{4}\,\kappa N^{2b^2} e^{2b^2 h_0} = \frac{e^{-20 b^2}}{4 N^2}\, s \left(\frac{\delta_1}{s}\right)^{\frac{1}{2+q}} = \frac{e^{-20 b^2}}{4 N^2}\,\delta_1 \left(\frac{s}{\delta_1}\right)^{\frac{1+q}{2+q}} > 0.$$
Because
$$\frac{1}{1 + b^2} - \frac{1 + q}{2 + q} = \frac{1 - b^2(1 + q)}{(1 + b^2)(2 + q)} > 0$$
and $0 < s/\delta_1 < 1$, we have $(s/\delta_1)^{(1+q)/(2+q)} > (s/\delta_1)^{1/(1+b^2)}$. Therefore,
$$m^2 > \frac{e^{-20 b^2}}{4 N^2}\,\delta_1^{\frac{b^2}{1+b^2}} s^{\frac{1}{1+b^2}} = \frac{e^{-20 b^2}}{4}\,\delta_1^{\frac{b^2}{1+b^2}} \kappa^{\frac{1}{1+b^2}}, \qquad \text{so} \qquad \frac{1}{m^2} \le 4 e^{20 b^2} \delta_1^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}}.$$
To bound $\tau$, apply $y \le e^{y - 1}$ to $y = \frac{1}{1 + b^2}\log(\delta_1 / s)$, obtaining $\log(\delta_1 / s) \le \frac{1 + b^2}{e} (\delta_1 / s)^{1/(1+b^2)}$. Since $1 + b^2 < 2 < 2 + q$, $\delta_1 < b^6 < 1$, and $\frac{1}{1 + b^2} > \frac{1}{2}$ (so $\delta_1^{1/(1+b^2)} < b^3 < b^2$), we get
$$\tau = \frac{N^2}{2 b^2 (2 + q)} \log\!\left(\frac{\delta_1}{s}\right) \le \frac{1 + b^2}{2 e b^2 (2 + q)} \delta_1^{\frac{1}{1+b^2}} N^2 s^{-\frac{1}{1+b^2}} \le \frac{1}{2e}\, \kappa^{-\frac{1}{1+b^2}} \le \kappa^{-\frac{1}{1+b^2}}.$$
By Corollary 3.5(2) and $0 < \delta_0 < \delta_1 < 1$,
$$\frac{1}{\rho} = \tau + \frac{1}{m^2} \le \left(1 + 4 e^{20 b^2} \delta_1^{-\frac{b^2}{1+b^2}}\right) \kappa^{-\frac{1}{1+b^2}} \le 5 e^{20 b^2} \delta_0^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}} \le 65 e^{20 b^2} \delta_0^{-\frac{b^2}{1+b^2}} \kappa^{-\frac{1}{1+b^2}}.$$

In all three cases, $\rho \ge \frac{1}{65} e^{-20 b^2} \delta_0^{b^2/(1+b^2)} \kappa^{1/(1+b^2)} = c(b)\,\kappa^{1/(1+b^2)}$, completing the proof of Theorem 1.1. $\square$

*Remark 7.1 (Certified numerical checks and sample values).* The standalone script `verify.py` verifies the key symbolic identities of Sections 1–7 in exact symbolic algebra (on representative low-dimensional instances for the PDE and matrix identities) and certifies every numerical inequality of Section 6 in 128-bit ball arithmetic (in particular, $c_{\mathrm{short}} + c_{2d} + c_{J, +} \in [4.882241306 \pm 1.87 \times 10^{-10}] < 5$, $c_{2d} + c_{J, -} \in [2.723953678 \pm 1.70 \times 10^{-10}] < 3$, and $2\pi + c_{2d} + c_{J, +} + c_{\mathrm{lo}} + c_{\mathrm{hi}} - 1 + c_{\mathrm{dft}} \in [17.32885483 \pm 3.96 \times 10^{-9}] < 18$), along with independent finite-lattice cross-checks of Propositions 6.3 and 6.4 and the dyadic-annulus partition in Proposition 5.2 (see `check_output.txt`). For illustration, representative certified enclosures of $\log_{10} c(b)$ (with $K_+ = 18$, $K_- = 10$, not optimized) are:

| $b^2$ | $q(b)$ | $\log_{10} \delta_0(b)$ | $\log_{10} c(b)$ |
|---|---|---|---|
| $1/4$ | $3/8$ | $[-26.278179 \pm 3.97 \times 10^{-7}]$ | $[-9.2400216 \pm 4.54 \times 10^{-8}]$ |
| $1/2$ | $1/4$ | $[-46.206948 \pm 4.98 \times 10^{-7}]$ | $[-21.558174 \pm 3.42 \times 10^{-7}]$ |
| $3/5$ | $1/5$ | $[-56.758337 \pm 2.80 \times 10^{-7}]$ | $[-28.308823 \pm 4.10 \times 10^{-7}]$ |
| $3/4$ | $1/8$ | $[-80.744520 \pm 3.43 \times 10^{-7}]$ | $[-42.932125 \pm 1.78 \times 10^{-8}]$ |
| $4/5$ | $1/10$ | $[-94.351586 \pm 4.25 \times 10^{-7}]$ | $[-50.695663 \pm 4.79 \times 10^{-7}]$ |
| $9/10$ | $1/20$ | $[-157.54434 \pm 2.36 \times 10^{-6}]$ | $[-84.256481 \pm 4.63 \times 10^{-7}]$ |
| $19/20$ | $1/40$ | $[-286.68543 \pm 2.70 \times 10^{-6}]$ | $[-149.73177 \pm 2.04 \times 10^{-6}]$ |
| $99/100$ | $1/200$ | $[-1480.4465 \pm 4.16 \times 10^{-5}]$ | $[-746.91550 \pm 7.0 \times 10^{-8}]$ |

---

## References

### Directly inspected primary sources

- **[ABBD26a]** Omar Abdelghani, Roland Bauerschmidt, Thierry Bodineau, and Benoit Dagallier, *Log-Sobolev inequality for the sinh-Gordon model*, arXiv:2609.28091v2 (2026), https://arxiv.org/abs/2609.28091 (unrefereed preprint; not used as a premise).
- **[ABBD26b]** Omar Abdelghani, Roland Bauerschmidt, Thierry Bodineau, and Benoit Dagallier, *The Ding-Song-Sun inequality for a class of even ferromagnets*, arXiv:2609.08980v2 (2026), https://arxiv.org/abs/2609.08980 (unrefereed preprint; not used as a premise).
- **[ABHZ26]** Omar Abdelghani, Roland Bauerschmidt, Michael Hofstetter, and Ofer Zeitouni, *Mass gap for the hierarchical sinh-Gordon model*, arXiv:2609.17461v1 (2026), https://arxiv.org/abs/2609.17461 (unrefereed preprint; not used as a premise).
- **[BB21]** Roland Bauerschmidt and Thierry Bodineau, *Log-Sobolev Inequality for the Continuum Sine-Gordon Model*, Communications on Pure and Applied Mathematics 74 (2021), no. 10, 2064–2113, DOI: 10.1002/cpa.21926, arXiv:1907.12308v2, https://arxiv.org/abs/1907.12308.
- **[BBD24]** Roland Bauerschmidt, Thierry Bodineau, and Benoit Dagallier, *Stochastic dynamics and the Polchinski equation: An introduction*, Probability Surveys 21 (2024), 200–290, DOI: 10.1214/24-ps27, arXiv:2307.07619v2, https://arxiv.org/abs/2307.07619.
- **[BD24]** Roland Bauerschmidt and Benoit Dagallier, *Log-Sobolev inequality for the $\varphi^4_2$ and $\varphi^4_3$ measures*, Communications on Pure and Applied Mathematics 77 (2024), no. 5, 2579–2612, DOI: 10.1002/cpa.22173, arXiv:2202.02295v2, https://arxiv.org/abs/2202.02295.
- **[CH26]** Ilya Chevyrev and Michael Hofstetter, *Langevin dynamics for weighted exponential models in the $L^1$ regime*, arXiv:2612.07704v1 (2026), https://arxiv.org/abs/2612.07704 (unrefereed preprint; not used as a premise).
- **[DSS23]** Jian Ding, Jian Song, and Rongfeng Sun, *A new correlation inequality for Ising models with external fields*, Probability Theory and Related Fields 186 (2023), no. 1–2, 477–492, DOI: 10.1007/s00440-022-01132-1, arXiv:2107.09243v3, https://arxiv.org/abs/2107.09243.
- **[Ho26]** Fu-Hsuan Ho, *The Ding–Song–Sun inequality via a maximum principle*, arXiv:2609.10528v1 (2026), https://arxiv.org/abs/2609.10528 (unrefereed preprint; not used as a premise).
- **[RV14]** Rémi Rhodes and Vincent Vargas, *Gaussian multiplicative chaos and applications: A review*, Probability Surveys 11 (2014), 315–392, DOI: 10.1214/13-ps218, arXiv:1305.6221v1, https://arxiv.org/abs/1305.6221.
- **[Win26]** Vilas Winstein, *Renormalizing small ball events for branching random walk*, arXiv:2609.17520v1 (2026), https://arxiv.org/abs/2609.17520 (unrefereed preprint; not used as a premise).

### Classic works cited for historical attribution only (not opened directly; not used as premises)

- **[BE85]** D. Bakry and M. Émery, *Diffusions hypercontractives*, in Séminaire de Probabilités XIX 1983/84, Lecture Notes in Mathematics, vol. 1123, Springer, Berlin, 1985, pp. 177–206, DOI: 10.1007/BFb0075847 (metadata verified via Crossref and [BBD24]).
- **[EMN76]** Richard S. Ellis, James L. Monroe, and Charles M. Newman, *The GHS and other correlation inequalities for a class of even ferromagnets*, Communications in Mathematical Physics 46 (1976), no. 2, 167–182, DOI: 10.1007/bf01608495 (metadata verified via Crossref and [ABBD26a]).
- **[Gin70]** J. Ginibre, *General formulation of Griffiths' inequalities*, Communications in Mathematical Physics 16 (1970), no. 4, 310–328, DOI: 10.1007/bf01646537 (metadata verified via Crossref).
- **[Kah85]** J.-P. Kahane, *Sur le chaos multiplicatif*, Ann. Sci. Math. Québec 9 (1985), no. 2, 105–150 (bibliographic entry verified via [RV14]).
