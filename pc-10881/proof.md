# Quasi-Long-Range Order for the Two-Dimensional Random-Phase XY Model on the Nishimori Line (PC-10881)

## 1. Setup and Main Results

Let $\Lambda \subset \mathbb{Z}^2$ be a finite subset (in particular, any finite box), and let $E(\Lambda)$ denote the set of undirected nearest-neighbour bonds $\{u, v\} \subseteq \Lambda$ with $\|u - v\|_1 = 1$. Fix one chosen orientation per bond in $E(\Lambda)$, obtaining a set of directed bonds $\vec E_0(\Lambda)$. For a parameter $u > 0$, draw independent random phase shifts $\omega_{ab} \in [-\pi, \pi)$ for $(a, b) \in \vec E_0(\Lambda)$ with von Mises density
$$\rho_u(w) := \frac{1}{Z_{\rho_u}} e^{u \cos w}, \qquad Z_{\rho_u} := \int_{-\pi}^{\pi} e^{u \cos w}\,dw,$$
and extend $\omega$ antisymmetrically to the reverse orientations by setting $\omega_{ba} := -\omega_{ab}$. (Note that $\omega_{ba} \in (-\pi, \pi]$, and $\omega_{ab}, \omega_{ba} \in (-\pi, \pi)$ almost surely.)

At fixed disorder $\omega$ and inverse temperature $\beta > 0$, place a spin angle $\theta_v \in [0, 2\pi)$ at each site $v \in \Lambda$, and let $d\mu_\Lambda(\theta) := \prod_{v \in \Lambda} \frac{d\theta_v}{2\pi}$ be the normalized uniform product measure on $[0, 2\pi)^\Lambda$. With free boundary conditions, the quenched Gibbs expectation of a bounded Borel function $F : [0, 2\pi)^\Lambda \to \mathbb{C}$ is
$$\langle F(\theta) \rangle_{\omega, \beta, \Lambda} := \frac{1}{Z(\omega)} \int_{[0, 2\pi)^\Lambda} F(\theta) \prod_{(a, b) \in \vec E_0(\Lambda)} e^{\beta \cos(\theta_a - \theta_b + \omega_{ab})} \, d\mu_\Lambda(\theta),$$
where
$$Z(\omega) := \int_{[0, 2\pi)^\Lambda} \prod_{(a, b) \in \vec E_0(\Lambda)} e^{\beta \cos(\theta_a - \theta_b + \omega_{ab})} \, d\mu_\Lambda(\theta) \ge e^{-\beta |E(\Lambda)|} > 0.$$
Each undirected bond is summed once (matching Definitions 1.1 and 1.2 of Garban and Spencer [GS22]); since $\cos$ is even and $\omega_{ba} = -\omega_{ab}$, we have $\cos(\theta_a - \theta_b + \omega_{ab}) = \cos(\theta_b - \theta_a + \omega_{ba})$, so the Gibbs weight does not depend on the chosen orientation. Along the Nishimori line $u = \beta$, we write $\mathbb{P}_\beta$ and $\mathbb{E}_\beta$ for the probability and expectation over $\omega$. Throughout, $\mathrm{i} := \sqrt{-1}$ and $\log$ denotes the natural logarithm.

We give an independent, self-contained proof answering the finite-volume question of PC-10881 (and Question 2 of [GS22, Section 6]) in the affirmative, with explicit constants and $O(1/\beta)$ decay exponent. (See Remark 1.4 for the relation to the prior unrefereed preprint of Goel [Goe26], which independently and earlier reports the qualitative BKT transition on sufficiently large square tori and in the limit along free boxes exhausting $\mathbb{Z}^2$; we do not claim priority over [Goe26] for that qualitative result.)

**Theorem 1.1 (Power-law lower bound on the Nishimori line).** *Set*
$$\beta^* := 2 \times 10^8, \qquad c(\beta) := \frac{1}{2}, \qquad \eta(\beta) := \frac{6 \times 10^6}{\beta}$$
*(so $0 < \eta(\beta) \le \frac{3}{100}$ for all $\beta \ge \beta^*$). Let $|\cdot| = \|\cdot\|_q$ be any $\ell_q$ norm on $\mathbb{R}^2$ with $q \in [1, \infty]$ (in particular, $\ell_2$, $\ell_1$, or $\ell_\infty$), and let $B(z, R)$ denote either the open lattice ball $\{v \in \mathbb{Z}^2 : |v - z| < R\}$ or the closed lattice ball $\{v \in \mathbb{Z}^2 : |v - z| \le R\}$. Then for all $\beta \ge \beta^*$, all finite subsets $\Lambda \subset \mathbb{Z}^2$ (in particular, all finite boxes), and all $x, y \in \Lambda$ with $B((x+y)/2, 2|x-y|) \subset \Lambda$,*
$$\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big] \ge \frac{1}{2}\,(1 + |x - y|)^{-\eta(\beta)}.$$
*The same conclusion holds if the center $(x+y)/2$ is replaced by any lattice point $\tilde z_0 \in \mathbb{Z}^2$ satisfying $\|\tilde z_0 - (x+y)/2\|_\infty \le \frac{1}{2}$.*

To confirm that the low-temperature phase exhibits genuine quasi-long-range order (no true long-range order) and that the $O(1/\beta)$ scaling of $\eta(\beta)$ is sharp up to multiplicative constants, we also record a short self-contained complex-translation (McBryan–Spencer) upper bound.

**Proposition 1.2 (Power-law upper bound).** *Let $|\cdot| = \|\cdot\|_q$ with $q \in [1, \infty]$. For all $\beta \ge 1$, all finite subsets $\Lambda \subset \mathbb{Z}^2$, all disorder realizations $\omega$, and all $x, y \in \Lambda$,*
$$\big|\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big| \le 2\,(1 + |x - y|)^{-1/(100\beta)}.$$

Combined with the known exponential decay of correlations at small $\beta$ (see [GS22, Remark 2]), Theorem 1.1 and Proposition 1.2 establish a Berezinskii–Kosterlitz–Thouless transition from exponential decay at small $\beta$ to a quasi-long-range-ordered phase at large $\beta$ along the Nishimori line, consistent with the numerical phase diagram of Alba, Pelissetto, and Vicari [APV10].

**Remark 1.3 (Pure 2D XY model).** By the Messager–Miracle-Solé–Pfister correlation inequality (stated for $\cos(\theta_x - \theta_y)$ in [GS22, Remark 1] and proved for $\cos\theta_0 \cos\theta_x$ in [GS22, Section 7, Theorem 7.1], which is equivalent under free boundary conditions by translation, global rotation $\theta \mapsto \theta + \pi/2$, and $\omega \mapsto -\omega$), $\langle \cos(\theta_x - \theta_y) \rangle_{\omega = 0, \beta, \Lambda} \ge \langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}$ for every $\omega$, so Theorem 1.1 also yields the same power-law lower bound for the disorder-free two-dimensional XY model.

**Remark 1.4 (Relation to prior unrefereed work).** After the initial version of this proof was completed, independent verification identified a prior unrefereed preprint by Goel [Goe26] (v1 and v2 posted 2026-12-20, v3 posted 2026-12-23, post-dating the 2026-12-05 PC-10881 catalog check and not submitted to Physics Commons), accompanied by a Lean 4 formalization registered on Palomar as `PALOMAR-2026-12-23-000012` v1 (published `2026-12-23T00:45:08Z`, listing `BoseGas2D.Planar.nishimori_line`; we have not independently re-run the Lean 4 proof). For the same two-dimensional von Mises random-phase XY model on the Nishimori line $u = \beta$ (written in turns on $\mathbb{R}/\mathbb{Z}$), [Goe26, Section 10, Corollary 10.1] reports that on sufficiently large square tori and in the limit along free boxes exhausting $\mathbb{Z}^2$, the disorder-averaged correlation $\overline C_{ab}$ is real, nonnegative, and nondecreasing in $\beta$, the free-box limit exists, and for every $\epsilon > 0$ and all sufficiently large $\beta$ there exist positive constants with $c_\epsilon (1 + \operatorname{dist}(a, b))^{-\epsilon} \le \overline C_{ab} \le C_\beta (1 + \operatorname{dist}(a, b))^{-c_\beta}$ (together with a positive twist-response lower limit at large $\beta$ and exponential upper bounds at small $\beta > 0$); its synchronization statement [Goe26, Theorem 2.1(2)] uses observations in a ball of radius $C(1 + D)$ about $a$ for an unspecified constant $C$ (where $D$ is the sup distance between $a$ and $b$), with non-explicit constants and without stating $\eta(\beta) = O(1/\beta)$ scaling. We do not claim priority over [Goe26] for the qualitative infinite-volume or large-torus BKT transition. The proof below was written independently without consulting or using [Goe26] (only its public metadata and the statements of Theorem 2.1 and Corollary 10.1 were inspected afterward for this comparison, and no argument was copied or adapted). It establishes the exact finite-volume statement of PC-10881 for all finite subsets $\Lambda \subset \mathbb{Z}^2$ with $B((x+y)/2, 2|x-y|) \subset \Lambda$ (all $\ell_q$ norms, open or closed balls, and rounded centers), with explicit $\beta^* = 2 \times 10^8$, $c(\beta) = \frac{1}{2}$, explicit $\eta(\beta) = 6 \times 10^6 / \beta = O(1/\beta)$, and the explicit quenched upper bound $2(1 + |x - y|)^{-1/(100\beta)}$ for all $\beta \ge 1$.

### Overview of the proof

1. **Nishimori variational reduction (Section 2).** Using Nishimori gauge invariance and Cauchy–Schwarz, the quenched partition function drops out completely: $\mathbb{E}_\beta[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}] \ge |\mathbb{E}_\beta[f(\omega)]|^2$ for every unit-modulus, $2\pi$-periodic, Borel-measurable estimator $f(\omega)$ satisfying $f(\omega^\phi) = e^{\mathrm{i}(\phi_x - \phi_y)} f(\omega)$.
2. **Holonomy-unwrapping estimator and explicit flow (Section 4).** Inside a sub-rectangle $\Lambda_0 \subseteq \Lambda$ of $\ell_\infty$-half-width $\frac{7}{8}\|x-y\|_\infty$ around $(x+y)/2$, we pick an explicit monotone staircase path $\gamma$ from $x$ to $y$ and an explicit rational dual function $h$ supported strictly inside $\Lambda_0$, producing a unit flow $J = \mathbf{1}_\gamma - d^* h$ with $|J_e| \le 192 / \operatorname{dist}_\infty(\bar e, \{x, y\})$. For any integer-valued 2-cochain $K(\alpha)$ depending solely on the gauge-invariant wrapped plaquette holonomies $\alpha_p = \operatorname{wrap}((d\omega)_p) \in [-\pi, \pi)$, the estimator $f(\omega) = \exp(\mathrm{i}\sum_{e \in \gamma} \omega_e - \mathrm{i}\sum_p h(p)(\alpha_p + 2\pi K_p(\alpha)))$ is strictly $2\pi$-periodic, gauge-covariant, and unit-modulus. In the true gauge $\omega_e \in [-\pi, \pi)$, discrete Stokes' theorem gives
   $$f(\omega) = \exp\!\left(\mathrm{i}\sum_e J_e \omega_e - 2\pi \mathrm{i} \sum_p h(p)\,\Delta K_p\right), \qquad \Delta K_p = K_p(\alpha) - K_p^{\mathrm{true}}.$$
3. **Multiscale vortex neutralization (Sections 5–6).** Using doubly exponential scales $s_j = s_{j-1}^{12}$ (with $s_0 = 2^{16 k_0}$, $k_0 = \lfloor \beta / 10^5 \rfloor$), logarithmic cutoff functions $\varphi_{c, a, b}$ of Dirichlet energy $\le 10/\log(b/a)$, and a deterministic pigeonhole clustering rule, we construct an odd, strictly local, gauge-invariant $K(\alpha)$ that detects and rounds away isolated net vortex charges. In the true gauge, $\Delta K$ decomposes into odd, finite-range, integer-valued *neutral* dipoles $\rho^{(j)}_B$ (whose probability and dipole-moment variance shrink rapidly at every scale) plus rare frozen residual charges $\eta^{(j)}_Q$ near $\{x, y\}$ and at the top scale. The probability that a scale-$j$ interior box retains a nonzero residual charge satisfies $\mathbb{P}_\beta(\eta^{(j)}_B \ne 0) \le s_j^{-300}$, closed inductively by a sub-Gaussian bound for the von Mises noise and Bernstein's inequality for the interference of smaller-scale neutral dipoles.
4. **One-dependent transfer-operator bound (Sections 3 and 7).** We partition $E(\Lambda_0)$ into a linear chain of $2N + 1 = O(\log \|x-y\|_\infty)$ pairwise disjoint edge sets $E_0, \dots, E_{2N}$ (dyadic $\ell_\infty$-shells expanding from $x$, a single middle region, and dyadic shells contracting to $y$). Because level $j$ is run only at clearance $\ge 10 s_j$ from $\{x, y\}$ and $\partial \Lambda_0$ (and with $s_j \le 2^N/64$), every flow edge, every neutral dipole, and every frozen residual depends on at most two consecutive edge sets $E_m, E_{m+1}$. Thus $f(\omega) = \prod_{m=0}^{2N-1} W_m(\xi_m, \xi_{m+1})$ with $|W_m| = 1$, $\operatorname{Im} \mathbb{E}_\beta[W_m] = 0$, and $\mathbb{E}_\beta[|W_m - 1|^2] \le \varepsilon^2 = 250{,}000/\beta$ (handling correlations between $J \cdot \omega$, dipoles, and frozen residuals without any Gaussian or Villain reduction). A Hilbert–Schmidt contraction on the resulting $L^2$ transfer operators yields $|\mathbb{E}_\beta[f(\omega)]| \ge (1 - 3\varepsilon^2)^{2N} \ge e^{-8 N \varepsilon^2}$, giving the power-law lower bound.

All numerical inequalities in the proof use only the elementary rational bounds
$$\frac{314}{100} < \pi < \frac{315}{100}, \qquad \frac{69}{100} < \log 2 < \frac{70}{100}, \qquad \frac{271}{100} < e < \frac{272}{100},$$
and are verified in exact rational arithmetic by the standalone companion script `verify.py`.

---

## 2. Nishimori Variational Inequality

For $\omega \in \mathbb{R}^{\vec E_0(\Lambda)}$ and $\phi \in \mathbb{R}^\Lambda$, define the gauge-transformed configuration $\omega^\phi \in \mathbb{R}^{\vec E_0(\Lambda)}$ by $(\omega^\phi)_{ab} := \omega_{ab} + \phi_a - \phi_b$ for $(a, b) \in \vec E_0(\Lambda)$. Extending both $\omega$ and $\omega^\phi$ antisymmetrically gives $(\omega^\phi)_{ba} = -(\omega^\phi)_{ab} = \omega_{ba} + \phi_b - \phi_a$ for every reverse bond as well.

**Lemma 2.1 (Nishimori identity and variational bound).** *Let $\Lambda \subset \mathbb{Z}^2$ be finite, $\beta > 0$, and $x, y \in \Lambda$.*
1. *For every bounded Borel function $g : \mathbb{R}^{\vec E_0(\Lambda)} \to \mathbb{C}$ that is $2\pi$-periodic in each coordinate,*
   $$\mathbb{E}_\beta\big[\langle g(\omega^\theta) \rangle_{\omega, \beta, \Lambda}\big] = \mathbb{E}_\beta[g(\omega)].$$
2. *We have $\mathbb{E}_\beta[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}] = \mathbb{E}_\beta\big[|\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}|^2\big]$.*
3. *For every bounded Borel function $f : \mathbb{R}^{\vec E_0(\Lambda)} \to \mathbb{C}$ that is $2\pi$-periodic in each coordinate, satisfies $\mathbb{E}_\beta[|f(\omega)|^2] > 0$, and obeys the gauge covariance*
   $$f(\omega^\phi) = e^{\mathrm{i}(\phi_x - \phi_y)} f(\omega) \qquad \text{for all } \omega \in \mathbb{R}^{\vec E_0(\Lambda)} \text{ and } \phi \in \mathbb{R}^\Lambda,$$
   *we have*
   $$\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big] \ge \frac{|\mathbb{E}_\beta[f(\omega)]|^2}{\mathbb{E}_\beta[|f(\omega)|^2]}.$$
   *In particular, if $|f(\omega)| = 1$ everywhere, then $\mathbb{E}_\beta[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}] \ge |\mathbb{E}_\beta[f(\omega)]|^2$.*

*Proof.* (Compare [GS22, Lemma 2.1 and Corollary 2.3].) Write $\mathcal{E} := \vec E_0(\Lambda)$ and $W(\omega) := \prod_{(a,b) \in \mathcal{E}} e^{\beta \cos \omega_{ab}}$, and let $d\omega := \prod_{e \in \mathcal{E}} d\omega_e$ on $[-\pi, \pi)^{\mathcal{E}}$. Note that $Z(\omega) = \int_{[0,2\pi)^\Lambda} W(\omega^\theta)\,d\mu_\Lambda(\theta)$ is continuous, bounded below by $e^{-\beta |\mathcal{E}|}$, and $2\pi$-periodic in each coordinate. For any $\phi \in \mathbb{R}^\Lambda$ and $\tilde\omega \in \mathbb{R}^{\mathcal{E}}$, substituting $\theta = \tilde\theta - \phi$ and using $2\pi$-periodicity of $\cos$ gives $(\tilde\omega^\phi)^{\tilde\theta - \phi} = \tilde\omega^{\tilde\theta}$, hence $Z(\tilde\omega^\phi) = Z(\tilde\omega)$.

For (1), fix $\phi \in [0, 2\pi)^\Lambda$. In the integral
$$\mathbb{E}_\beta\big[\langle g(\omega^\theta) \rangle_{\omega, \beta, \Lambda}\big] = Z_{\rho_\beta}^{-|\mathcal{E}|} \int_{[-\pi, \pi)^{\mathcal{E}}} \frac{W(\omega)}{Z(\omega)} \left(\int_{[0, 2\pi)^\Lambda} g(\omega^\theta) W(\omega^\theta)\,d\mu_\Lambda(\theta)\right) d\omega,$$
the integrand is bounded and $2\pi$-periodic in every coordinate of $\omega$ and $\theta$. Substituting $\omega = \tilde\omega^\phi$ in the outer integral and $\theta = \tilde\theta - \phi$ in the inner integral yields
$$\mathbb{E}_\beta\big[\langle g(\omega^\theta) \rangle_{\omega, \beta, \Lambda}\big] = Z_{\rho_\beta}^{-|\mathcal{E}|} \int_{[-\pi, \pi)^{\mathcal{E}}} \frac{W(\tilde\omega^\phi)}{Z(\tilde\omega)} \left(\int_{[0, 2\pi)^\Lambda} g(\tilde\omega^{\tilde\theta}) W(\tilde\omega^{\tilde\theta})\,d\mu_\Lambda(\tilde\theta)\right) d\tilde\omega.$$
Integrating both sides over $\phi \in [0, 2\pi)^\Lambda$ with respect to the probability measure $d\mu_\Lambda(\phi)$ and applying Fubini's theorem, the factor $\int_{[0, 2\pi)^\Lambda} W(\tilde\omega^\phi)\,d\mu_\Lambda(\phi) = Z(\tilde\omega)$ cancels $Z(\tilde\omega)^{-1}$. Applying Fubini's theorem again and substituting $\omega = \tilde\omega^{\tilde\theta}$ for each fixed $\tilde\theta$ (using $2\pi$-periodicity of $g$ and $W$), we obtain
$$\mathbb{E}_\beta\big[\langle g(\omega^\theta) \rangle_{\omega, \beta, \Lambda}\big] = \int_{[0, 2\pi)^\Lambda} \left(Z_{\rho_\beta}^{-|\mathcal{E}|} \int_{[-\pi, \pi)^{\mathcal{E}}} g(\omega) W(\omega)\,d\omega\right) d\mu_\Lambda(\tilde\theta) = \mathbb{E}_\beta[g(\omega)].$$

For (2), define $f_*(\omega) := \overline{\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}} = \langle e^{-\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}$. Then $f_*$ is continuous, bounded by $1$, and $2\pi$-periodic in each coordinate. For any $\phi \in \mathbb{R}^\Lambda$, substituting $\theta = \tilde\theta - \phi$ gives
$$f_*(\omega^\phi) = \frac{1}{Z(\omega)} \int_{[0, 2\pi)^\Lambda} e^{-\mathrm{i}(\tilde\theta_x - \tilde\theta_y)} e^{\mathrm{i}(\phi_x - \phi_y)} W(\omega^{\tilde\theta})\,d\mu_\Lambda(\tilde\theta) = e^{\mathrm{i}(\phi_x - \phi_y)} f_*(\omega).$$
Applying (1) to $g = f_*$ gives
$$\mathbb{E}_\beta\big[\langle e^{-\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}\big] = \mathbb{E}_\beta\big[\langle e^{\mathrm{i}(\theta_x - \theta_y)} f_*(\omega) \rangle_{\omega, \beta, \Lambda}\big] = \mathbb{E}_\beta\big[|\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}|^2\big].$$
Taking real parts yields (2).

For (3), applying (1) to $g = f$ and using $f(\omega^\theta) = e^{\mathrm{i}(\theta_x - \theta_y)} f(\omega)$ gives
$$\mathbb{E}_\beta[f(\omega)] = \mathbb{E}_\beta\big[f(\omega)\,\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}\big].$$
By the Cauchy–Schwarz inequality and (2),
$$|\mathbb{E}_\beta[f(\omega)]|^2 \le \mathbb{E}_\beta[|f(\omega)|^2]\,\mathbb{E}_\beta\big[|\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}|^2\big] = \mathbb{E}_\beta[|f(\omega)|^2]\,\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big].$$
Dividing by $\mathbb{E}_\beta[|f(\omega)|^2]$ completes the proof. $\square$

---

## 3. Probabilistic Preliminaries

**Lemma 3.1 (Sub-Gaussian bound for von Mises noise).** *Let $\beta \ge 1$, and let $\omega$ be a real random variable supported on $[-\pi, \pi]$ with density $\rho_\beta(w) = Z_{\rho_\beta}^{-1} e^{\beta \cos w}$ with respect to Lebesgue measure.*
1. *For every $\lambda \in \mathbb{R}$, $\mathbb{E}[e^{\lambda \omega}] \le \exp(5\lambda^2 / \beta)$.*
2. *$\mathbb{E}[\omega] = 0$ and $\mathbb{E}[\omega^2] \le 10 / \beta$.*
3. *If $\omega_1, \dots, \omega_n$ are independent copies of $\omega$, $c_1, \dots, c_n \in \mathbb{R}$ satisfy $S_2 := \sum_{k=1}^n c_k^2 > 0$, and $t > 0$, then*
   $$\mathbb{P}\!\left(\left|\sum_{k=1}^n c_k \omega_k\right| \ge t\right) \le 2 \exp\!\left(-\frac{t^2 \beta}{20 S_2}\right).$$

*Proof.* For all $w \in [-\pi, \pi]$, we have $1 - \cos w = 2\sin^2(w/2) \le w^2 / 2$, and by concavity of $\sin$ on $[0, \pi/2]$ (Jordan's inequality, $\sin s \ge \frac{2}{\pi} s$ for $s \in [0, \pi/2]$),
$$1 - \cos w = 2\sin^2\!\left(\frac{|w|}{2}\right) \ge 2\left(\frac{|w|}{\pi}\right)^2 = \frac{2}{\pi^2} w^2.$$
Since $\pi\sqrt{\beta} \ge \pi > 2$, substituting $s = \sqrt{\beta}\,w$ yields
$$Z_{\rho_\beta} e^{-\beta} = \int_{-\pi}^{\pi} e^{-\beta(1 - \cos w)}\,dw \ge \int_{-\pi}^{\pi} e^{-\beta w^2 / 2}\,dw \ge \frac{2}{\sqrt{\beta}} \int_0^2 e^{-s^2 / 2}\,ds.$$
Using $e^{-x} \ge 1 - x$ (valid for all $x \in \mathbb{R}$) on $[0, 3/2]$ and $e^{-s^2/2} \ge e^{-2}$ on $[3/2, 2]$, together with $e^2 < (272/100)^2 < 8$, we get
$$\int_0^2 e^{-s^2/2}\,ds \ge \int_0^{3/2} \left(1 - \frac{s^2}{2}\right) ds + \frac{1}{2} e^{-2} = \frac{15}{16} + \frac{1}{2 e^2} > \frac{15}{16} + \frac{1}{16} = 1,$$
so $Z_{\rho_\beta} e^{-\beta} > 2 \beta^{-1/2}$.

To prove (1), consider two cases.

*Case 1: $|\lambda| \ge \frac{1}{2}\sqrt{\beta}$.* Completing the square gives
$$\int_{-\pi}^{\pi} e^{\lambda w - \beta(1 - \cos w)}\,dw \le \int_{-\infty}^{\infty} e^{\lambda w - \frac{2\beta}{\pi^2} w^2}\,dw = \sqrt{\frac{\pi^3}{2\beta}} \exp\!\left(\frac{\pi^2 \lambda^2}{8\beta}\right).$$
Dividing by $Z_{\rho_\beta} e^{-\beta} > 2\beta^{-1/2}$ and using $\pi^3 / 8 < (315/100)^3 / 8 < 4$ (so $\sqrt{\pi^3/8} < 2$), $1 \le 4\lambda^2/\beta$, and $4\log 2 + \pi^2/8 < 4(70/100) + (315/100)^2/8 < 5$, we obtain
$$\mathbb{E}[e^{\lambda \omega}] \le 2 \exp\!\left(\frac{\pi^2 \lambda^2}{8\beta}\right) = \exp\!\left(\log 2 + \frac{\pi^2 \lambda^2}{8\beta}\right) \le \exp\!\left(\left(4\log 2 + \frac{\pi^2}{8}\right)\frac{\lambda^2}{\beta}\right) \le \exp\!\left(\frac{5\lambda^2}{\beta}\right).$$

*Case 2: $|\lambda| < \frac{1}{2}\sqrt{\beta}$.* First note that $(2k)! \ge 2 \cdot 12^{k-1}(k-1)!$ for all integers $k \ge 1$: equality holds at $k = 1$, and for the induction step $(2k+1)(2k+2) - 12k = 4k^2 - 6k + 2 = 2(2k-1)(k-1) \ge 0$. Hence, for all $s \in \mathbb{R}$,
$$\cosh s - 1 = \sum_{k=1}^{\infty} \frac{s^{2k}}{(2k)!} \le \frac{s^2}{2} \sum_{k=1}^{\infty} \frac{(s^2/12)^{k-1}}{(k-1)!} = \frac{s^2}{2} e^{s^2/12}.$$
Because $\rho_\beta$ is even, $\mathbb{E}[e^{\lambda \omega}] = \mathbb{E}[\cosh(\lambda \omega)]$. Since $\frac{2}{\pi^2} - \frac{1}{48} > \frac{2}{(315/100)^2} - \frac{1}{48} > \frac{1}{6}$, we have $\frac{2\beta}{\pi^2} - \frac{\lambda^2}{12} > \frac{\beta}{6}$. Using $\int_{-\infty}^{\infty} w^2 e^{-a w^2}\,dw = \frac{\sqrt{\pi}}{2 a^{3/2}}$ at $a = \beta/6$ (which equals $3\sqrt{6\pi}\,\beta^{-3/2}$), we find
$$\mathbb{E}[\cosh(\lambda \omega) - 1] \le \frac{\sqrt{\beta}}{2} \cdot \frac{\lambda^2}{2} \int_{-\infty}^{\infty} w^2 e^{-\beta w^2 / 6}\,dw = \frac{3\sqrt{6\pi}}{4}\,\frac{\lambda^2}{\beta} \le \frac{5\lambda^2}{\beta},$$
since $(3\sqrt{6\pi}/4)^2 = 27\pi/8 < 27(315/100)/8 < 25$. Applying $1 + x \le e^x$ gives $\mathbb{E}[e^{\lambda \omega}] \le \exp(5\lambda^2/\beta)$.

For (2), $\mathbb{E}[\omega] = 0$ by evenness of $\rho_\beta$, and since $\frac{2}{\pi^2} > \frac{1}{6}$, the same Gaussian integral gives
$$\mathbb{E}[\omega^2] \le \frac{\sqrt{\beta}}{2} \int_{-\infty}^{\infty} w^2 e^{-\beta w^2 / 6}\,dw = \frac{3\sqrt{6\pi}}{2\beta} < \frac{10}{\beta}.$$

For (3), let $\lambda := \frac{t\beta}{10 S_2} > 0$. By Markov's inequality, independence, and (1),
$$\mathbb{P}\!\left(\sum_{k=1}^n c_k \omega_k \ge t\right) \le e^{-\lambda t} \prod_{k=1}^n \mathbb{E}[e^{\lambda c_k \omega_k}] \le \exp\!\left(-\lambda t + \frac{5\lambda^2 S_2}{\beta}\right) = \exp\!\left(-\frac{t^2 \beta}{20 S_2}\right).$$
Applying the same bound to $(-c_1, \dots, -c_n)$ and taking a union bound yields (3). $\square$

**Lemma 3.2 (Bernstein's inequality).** *Let $X_1, \dots, X_n$ ($n \ge 0$) be independent real random variables with $\mathbb{E}[X_k] = 0$ and $|X_k| \le U$ almost surely, where $U > 0$. Let $V \ge \sum_{k=1}^n \mathbb{E}[X_k^2]$ with $V \ge 0$. Then for every $\tau > 0$,*
$$\mathbb{P}\!\left(\left|\sum_{k=1}^n X_k\right| \ge \tau\right) \le 2 \exp\!\left(-\frac{\tau^2}{2V + \frac{2}{3} U \tau}\right).$$

*Proof.* If $n = 0$ or $V = 0$, then $\sum_{k=1}^n X_k = 0$ almost surely and the left-hand side is $0$. Assume $n \ge 1$ and $V > 0$. For every integer $m \ge 2$, $m! \ge 2 \cdot 3^{m-2}$ (by induction from $2! = 2$). For any $\lambda \in (0, 3/U)$ and each $k$, since $|X_k| \le U$ a.s. and $\mathbb{E}[X_k] = 0$, dominated convergence allows term-by-term integration of the exponential series:
$$\mathbb{E}[e^{\lambda X_k}] = 1 + \sum_{m=2}^{\infty} \frac{\lambda^m \mathbb{E}[X_k^m]}{m!} \le 1 + \frac{\lambda^2 \mathbb{E}[X_k^2]}{2} \sum_{m=2}^{\infty} \left(\frac{\lambda U}{3}\right)^{m-2} = 1 + \frac{\lambda^2 \mathbb{E}[X_k^2]}{2(1 - \lambda U / 3)} \le \exp\!\left(\frac{\lambda^2 \mathbb{E}[X_k^2]}{2(1 - \lambda U / 3)}\right).$$
Choose $\lambda := \frac{\tau}{V + U\tau/3}$. Since $V > 0$, we have $0 < \lambda < 3/U$ and $1 - \lambda U/3 = \frac{V}{V + U\tau/3}$. By Markov's inequality and independence,
$$\mathbb{P}\!\left(\sum_{k=1}^n X_k \ge \tau\right) \le \exp\!\left(-\lambda \tau + \frac{\lambda^2 V}{2(1 - \lambda U / 3)}\right) = \exp\!\left(-\frac{\tau^2}{2V + \frac{2}{3} U \tau}\right).$$
Applying the same bound to $(-X_1, \dots, -X_n)$ and taking a union bound yields the claim. $\square$

**Lemma 3.3 (Transfer-operator bound for 1-dependent unit-modulus products).** *Let $M \ge 1$ and let $\xi_0, \dots, \xi_M$ be independent random elements in measurable spaces $(\mathcal{X}_0, \mathcal{B}_0), \dots, (\mathcal{X}_M, \mathcal{B}_M)$ with laws $\mu_0, \dots, \mu_M$. For each $m \in \{0, \dots, M-1\}$, let $W_m : \mathcal{X}_m \times \mathcal{X}_{m+1} \to \mathbb{C}$ be $(\mathcal{B}_m \otimes \mathcal{B}_{m+1})$-measurable and satisfy $|W_m| = 1$ everywhere, $\operatorname{Im} \mathbb{E}[W_m(\xi_m, \xi_{m+1})] = 0$, and*
$$\mathbb{E}\big[|W_m(\xi_m, \xi_{m+1}) - 1|^2\big] \le \varepsilon^2,$$
*where $0 \le \varepsilon \le \frac{1}{10}$. Then*
$$\left|\mathbb{E}\!\left[\prod_{m=0}^{M-1} W_m(\xi_m, \xi_{m+1})\right]\right| \ge (1 - 3\varepsilon^2)^M \ge e^{-4 M \varepsilon^2}.$$

*Proof.* Define bounded $\mathcal{B}_m$-measurable functions $\psi_m : \mathcal{X}_m \to \mathbb{C}$ recursively for $m = M, M-1, \dots, 0$ by setting $\psi_M \equiv 1$ and
$$\psi_m(x_m) := \int_{\mathcal{X}_{m+1}} W_m(x_m, x_{m+1})\,\psi_{m+1}(x_{m+1})\,d\mu_{m+1}(x_{m+1}) \qquad (0 \le m \le M-1).$$
Since $|W_m| = 1$, we have $|\psi_m| \le 1$ everywhere, and Fubini's theorem implies that each $\psi_m$ is $\mathcal{B}_m$-measurable and that $\mathbb{E}[\psi_0(\xi_0)] = \mathbb{E}[\prod_{m=0}^{M-1} W_m(\xi_m, \xi_{m+1})]$.

For each $m$, set $a_m := \mathbb{E}[\psi_m(\xi_m)]$ and $\zeta_m := \psi_m(\xi_m) - a_m$, and write $\|\cdot\|_2$ for the $L^2$ norm. Since $\mathbb{E}[\zeta_m] = 0$, we have $\|\psi_m(\xi_m)\|_2^2 = |a_m|^2 + \|\zeta_m\|_2^2$. We show by downward induction on $m$ that $\|\zeta_m\|_2 \le 2\varepsilon |a_m|$ for all $0 \le m \le M$, and $|a_m| \ge (1 - 3\varepsilon^2)|a_{m+1}|$ for all $0 \le m \le M-1$.

At $m = M$, $a_M = 1$ and $\zeta_M = 0$, so $\|\zeta_M\|_2 = 0 \le 2\varepsilon |a_M|$. Suppose now that $0 \le m \le M-1$ and $\|\zeta_{m+1}\|_2 \le 2\varepsilon |a_{m+1}|$. Put $U_m := W_m - 1$. Then $\psi_m(x_m) = a_{m+1} + g_m(x_m)$, where
$$g_m(x_m) := \int_{\mathcal{X}_{m+1}} U_m(x_m, x_{m+1})\,\psi_{m+1}(x_{m+1})\,d\mu_{m+1}(x_{m+1}).$$
Because $|W_m| = 1$, we have $|U_m|^2 = (W_m - 1)(\overline{W_m} - 1) = 2 - 2\operatorname{Re} W_m = -2\operatorname{Re} U_m$. Together with $\operatorname{Im} \mathbb{E}[U_m(\xi_m, \xi_{m+1})] = \operatorname{Im} \mathbb{E}[W_m(\xi_m, \xi_{m+1})] = 0$, this gives
$$\mathbb{E}[U_m(\xi_m, \xi_{m+1})] = -\frac{1}{2}\,\mathbb{E}\big[|U_m(\xi_m, \xi_{m+1})|^2\big] \in \left[-\frac{\varepsilon^2}{2},\, 0\right].$$
By Fubini's theorem and Cauchy–Schwarz,
$$\begin{aligned}
|\mathbb{E}[g_m(\xi_m)]|
&= \big|a_{m+1}\,\mathbb{E}[U_m(\xi_m, \xi_{m+1})] + \mathbb{E}[U_m(\xi_m, \xi_{m+1})\,\zeta_{m+1}]\big| \\
&\le \frac{\varepsilon^2}{2}|a_{m+1}| + \|U_m(\xi_m, \xi_{m+1})\|_2\,\|\zeta_{m+1}\|_2 \\
&\le \frac{\varepsilon^2}{2}|a_{m+1}| + 2\varepsilon^2 |a_{m+1}| = \frac{5}{2}\varepsilon^2 |a_{m+1}| \le 3\varepsilon^2 |a_{m+1}|.
\end{aligned}$$
Since $a_m = a_{m+1} + \mathbb{E}[g_m(\xi_m)]$ and $\varepsilon \le \frac{1}{10}$, it follows that
$$|a_m| \ge (1 - 3\varepsilon^2)|a_{m+1}| \ge \frac{97}{100}|a_{m+1}|.$$
Next, applying Cauchy–Schwarz to the integral defining $g_m(x_m)$ for each $x_m \in \mathcal{X}_m$ and integrating over $\mu_m$ (using Tonelli's theorem and independence of $\xi_m$ and $\xi_{m+1}$), we obtain
$$\|g_m(\xi_m)\|_2^2 \le \mathbb{E}\big[|U_m(\xi_m, \xi_{m+1})|^2\big]\,\|\psi_{m+1}(\xi_{m+1})\|_2^2 \le \varepsilon^2 (1 + 4\varepsilon^2)|a_{m+1}|^2.$$
Since $\zeta_m = g_m(\xi_m) - \mathbb{E}[g_m(\xi_m)]$, we have $\|\zeta_m\|_2 \le \|g_m(\xi_m)\|_2$. Using $1 + 4\varepsilon^2 \le \frac{104}{100} < \left(\frac{11}{10}\right)^2$ and $\frac{11/10}{97/100} = \frac{110}{97} < 2$, we get
$$\|\zeta_m\|_2 \le \frac{11}{10}\varepsilon |a_{m+1}| \le \frac{110}{97}\varepsilon |a_m| \le 2\varepsilon |a_m|,$$
closing the induction.

Consequently, $|a_0| \ge (1 - 3\varepsilon^2)^M |a_M| = (1 - 3\varepsilon^2)^M$. Finally, for $u := 3\varepsilon^2 \in [0, \frac{3}{100}]$, we have $(1 - u)^{-1} = 1 + \frac{u}{1 - u} \le \exp\!\big(\frac{u}{1 - u}\big) \le \exp\!\big(\frac{300}{97}\varepsilon^2\big) \le e^{4\varepsilon^2}$, so $1 - 3\varepsilon^2 \ge e^{-4\varepsilon^2}$ and $(1 - 3\varepsilon^2)^M \ge e^{-4 M \varepsilon^2}$. $\square$

---

## 4. Geometry, Discrete Stokes' Theorem, and the Staircase Flow

Let $\mathbb{Z}^2_* := (\mathbb{Z} + \frac{1}{2})^2$ denote the dual lattice of plaquette centers. Each $p = (u + \frac{1}{2}, v + \frac{1}{2}) \in \mathbb{Z}^2_*$ represents the unit square with vertices $(u, v), (u+1, v), (u+1, v+1), (u, v+1)$, and $\partial p$ denotes the set of its four undirected boundary edges. For any subset $S \subseteq \mathbb{Z}^2_*$, write $E(S) := \bigcup_{p \in S} \partial p$. For $c \in \mathbb{R}^2$ and $R \ge 0$, write $B_\infty(c, R) := \{z \in \mathbb{R}^2 : \|z - c\|_\infty \le R\}$ and $B_\infty^*(c, R) := B_\infty(c, R) \cap \mathbb{Z}^2_*$. For an undirected (or directed) nearest-neighbour edge $e$ with endpoints $a, b \in \mathbb{Z}^2$, write $\bar e := \frac{a + b}{2}$ for its midpoint.

Let $E^+(\mathbb{Z}^2)$ be the set of positively oriented nearest-neighbour edges: rightward edges $(u, v) \to (u+1, v)$ and upward edges $(u, v) \to (u, v+1)$. For a finite rectangle $\Lambda_0 = ([a_1, b_1] \times [a_2, b_2]) \cap \mathbb{Z}^2$ (with integers $a_1 < b_1$, $a_2 < b_2$), let $E(\Lambda_0)$ be its undirected edges, $E^+(\Lambda_0)$ the corresponding positively oriented edges, and
$$P_0 := P(\Lambda_0) := \big\{(u + \tfrac{1}{2}, v + \tfrac{1}{2}) \in \mathbb{Z}^2_* : a_1 \le u \le b_1 - 1,\ a_2 \le v \le b_2 - 1\big\},$$
with complement $P_0^c := \mathbb{Z}^2_* \setminus P_0$.

For any antisymmetric 1-form $\omega$ on the directed edges of $\Lambda_0$ (meaning $\omega_{ba} = -\omega_{ab}$) and any $p = (u + \frac{1}{2}, v + \frac{1}{2}) \in P_0$, define the counterclockwise plaquette curl
$$(d\omega)_p := \omega_{(u,v),(u+1,v)} + \omega_{(u+1,v),(u+1,v+1)} + \omega_{(u+1,v+1),(u,v+1)} + \omega_{(u,v+1),(u,v)}.$$
Define the Borel wrapping map $\operatorname{wrap}(s) := s - 2\pi \lfloor (s + \pi)/(2\pi) \rfloor \in [-\pi, \pi)$ for $s \in \mathbb{R}$, and set
$$\alpha_p(\omega) := \operatorname{wrap}((d\omega)_p) \in [-\pi, \pi), \qquad K_p^{\mathrm{true}}(\omega) := \frac{(d\omega)_p - \alpha_p(\omega)}{2\pi} = \left\lfloor \frac{(d\omega)_p + \pi}{2\pi} \right\rfloor \in \mathbb{Z}.$$
For any function $g : \mathbb{Z}^2_* \to \mathbb{R}$, define $d^* g : E^+(\mathbb{Z}^2) \to \mathbb{R}$ by
$$\begin{aligned}
(d^* g)_{(u,v)\to(u+1,v)} &:= g(u + \tfrac{1}{2}, v + \tfrac{1}{2}) - g(u + \tfrac{1}{2}, v - \tfrac{1}{2}), \\
(d^* g)_{(u,v)\to(u,v+1)} &:= g(u - \tfrac{1}{2}, v + \tfrac{1}{2}) - g(u + \tfrac{1}{2}, v + \tfrac{1}{2}).
\end{aligned}$$

**Lemma 4.1 (Discrete Stokes' theorem and holonomy-unwrapping estimator).** *Suppose $\Lambda_0 \subseteq \Lambda$ is a finite rectangle as above.*
1. *For every $g : \mathbb{Z}^2_* \to \mathbb{R}$ vanishing on $P_0^c$ and every antisymmetric 1-form $\omega$ on $\Lambda_0$,*
   $$\sum_{p \in P_0} g(p)\,(d\omega)_p = \sum_{e \in E^+(\Lambda_0)} (d^* g)_e\,\omega_e.$$
2. *Let $\gamma = (e_1, \dots, e_L)$ be a simple directed path from $x \in \Lambda_0$ to $y \in \Lambda_0$ consisting of edges in $E^+(\Lambda_0)$, let $h : \mathbb{Z}^2_* \to \mathbb{R}$ vanish on $P_0^c$, and set $J_e := \mathbf{1}_{e \in \gamma} - (d^* h)_e$ for $e \in E^+(\Lambda_0)$. For any Borel function $K : [-\pi, \pi)^{P_0} \to \mathbb{Z}^{P_0}$, define $f : \mathbb{R}^{\vec E_0(\Lambda)} \to \mathbb{C}$ (extending $\omega$ antisymmetrically) by*
   $$f(\omega) := \exp\!\left(\mathrm{i}\sum_{e \in \gamma} \omega_e - \mathrm{i}\sum_{p \in P_0} h(p)\big(\alpha_p(\omega) + 2\pi K_p(\alpha(\omega))\big)\right).$$
   *Then $f$ is Borel measurable, satisfies $|f(\omega)| = 1$ everywhere, is $2\pi$-periodic in each coordinate of $\mathbb{R}^{\vec E_0(\Lambda)}$, obeys $f(\omega^\phi) = e^{\mathrm{i}(\phi_x - \phi_y)} f(\omega)$ for all $\phi \in \mathbb{R}^\Lambda$, and satisfies*
   $$f(\omega) = \exp\!\left(\mathrm{i}\sum_{e \in E^+(\Lambda_0)} J_e\,\omega_e - 2\pi \mathrm{i} \sum_{p \in P_0} h(p)\,\Delta K_p(\omega)\right), \qquad \Delta K_p(\omega) := K_p(\alpha(\omega)) - K_p^{\mathrm{true}}(\omega).$$

*Proof.* For (1), using antisymmetry to rewrite $(d\omega)_p = \omega_{(u,v),(u+1,v)} - \omega_{(u,v+1),(u+1,v+1)} + \omega_{(u+1,v),(u+1,v+1)} - \omega_{(u,v),(u,v+1)}$, and collecting the coefficient of each $e \in E^+(\Lambda_0)$ in $\sum_{p \in P_0} g(p)(d\omega)_p$ (with $g(p) = 0$ whenever $p \in P_0^c$, which handles the boundary edges of $\Lambda_0$ directly), we obtain the stated identity.

For (2), Borel measurability is immediate since $\operatorname{wrap}$ and $K$ are Borel and $P_0$ is finite, and $|f| = 1$ since the exponent is purely imaginary. Shifting a single coordinate $\omega_{ab} \mapsto \omega_{ab} + 2\pi n$ ($n \in \mathbb{Z}$, so $\omega_{ba} \mapsto \omega_{ba} - 2\pi n$) shifts each $(d\omega)_p$ and $\sum_{e \in \gamma} \omega_e$ by integer multiples of $2\pi$; since $\operatorname{wrap}(s + 2\pi m) = \operatorname{wrap}(s)$ for all $m \in \mathbb{Z}$, $\alpha(\omega)$ and $K(\alpha(\omega))$ are unchanged, and $e^{\mathrm{i}\sum_{e \in \gamma} \omega_e}$ is unchanged. Under $\omega \mapsto \omega^\phi$, the $\phi$-differences telescope to $0$ around each closed 4-cycle $\partial p$, so $(d\omega^\phi)_p = (d\omega)_p$ and $\alpha(\omega^\phi) = \alpha(\omega)$, while $\sum_{e \in \gamma} \omega^\phi_e = \sum_{e \in \gamma} \omega_e + \phi_x - \phi_y$, giving $f(\omega^\phi) = e^{\mathrm{i}(\phi_x - \phi_y)} f(\omega)$. Finally, substituting $\alpha_p + 2\pi K_p = (d\omega)_p + 2\pi \Delta K_p$ and applying (1) to $g = h$ gives the last formula. $\square$

### The sub-rectangle $\Lambda_0$ and the staircase flow

For the remainder of Sections 4–6, fix integers $r \ge 1024$ and $0 \le y_2 \le r$, and set $x := (0, 0)$, $y := (r, y_2)$, and $z_0 := \frac{x + y}{2} = (\frac{r}{2}, \frac{y_2}{2})$. Define
$$\Lambda_0 := \big\{v \in \mathbb{Z}^2 : \|v - z_0\|_\infty \le \tfrac{7}{8} r\big\} = ([a_1, b_1] \times [a_2, b_2]) \cap \mathbb{Z}^2,$$
where $a_1 := \lceil -\frac{3}{8} r \rceil$, $b_1 := \lfloor \frac{11}{8} r \rfloor$, $a_2 := \lceil \frac{y_2}{2} - \frac{7}{8} r \rceil$, and $b_2 := \lfloor \frac{y_2}{2} + \frac{7}{8} r \rfloor$. Observe that for every $v \in \Lambda_0$, every $q \in [1, \infty]$, and every $\tilde z_0 \in \mathbb{R}^2$ with $\|\tilde z_0 - z_0\|_\infty \le \frac{1}{2}$ (including $\tilde z_0 = z_0$),
$$\|v - \tilde z_0\|_q \le \|v - z_0\|_1 + \|\tilde z_0 - z_0\|_1 \le 2 \cdot \frac{7}{8} r + 1 = \frac{7}{4} r + 1 < 2r \le 2\|x - y\|_q,$$
since $r \ge 1024 > 4$. Also $b_1 - a_1 \le \frac{7}{4} r < 2r$ and $b_2 - a_2 \le \frac{7}{4} r < 2r$, so $|P_0| = (b_1 - a_1)(b_2 - a_2) < 4r^2$.

Define the staircase heights $g_u := \lfloor y_2 u / r \rfloor$ for $u \in \{0, 1, \dots, r\}$. Since $0 \le y_2 \le r$, we have $g_0 = 0$, $g_r = y_2$, $0 \le g_u \le \min(u, y_2)$, and $g_{u+1} - g_u \in \{0, 1\}$ for every $0 \le u \le r - 1$ (because $0 \le \frac{y_2(u+1)}{r} - \frac{y_2 u}{r} = \frac{y_2}{r} \le 1$). Let $\gamma$ be the simple directed path from $x = (0, 0)$ to $y = (r, y_2)$ obtained by taking, for $u = 0, 1, \dots, r - 1$ in order, the rightward edge $(u, g_u) \to (u+1, g_u)$, followed by the upward edge $(u+1, g_u) \to (u+1, g_{u+1})$ whenever $g_{u+1} = g_u + 1$.

For each $u \in \{0, 1, \dots, r - 1\}$, set
$$w_u := \max\!\left(1,\; \left\lfloor \frac{\min(u + 1, r - u)}{8} \right\rfloor\right).$$
Define $h : \mathbb{Z}^2_* \to \mathbb{R}$ by
$$h(u + \tfrac{1}{2}, v + \tfrac{1}{2}) := \begin{cases} \max\!\left(0,\; 1 - \dfrac{v - g_u + 1}{w_u}\right) & \text{if } 0 \le u \le r - 1 \text{ and } v \ge g_u, \\[8pt] 0 & \text{otherwise,} \end{cases}$$
and set $J_e := \mathbf{1}_{e \in \gamma} - (d^* h)_e$ for $e \in E^+(\mathbb{Z}^2)$. Let $\operatorname{supp}(h) := \{p \in \mathbb{Z}^2_* : h(p) \ne 0\}$.

**Lemma 4.2 (Properties of the staircase flow).** *With $r \ge 1024$ and $0 \le y_2 \le r$ as above:*
1. *Every edge of $\gamma$ lies in $E^+(\Lambda_0)$. Moreover, $\operatorname{supp}(h) \subseteq P_0 \cap ([0, r] \times [0, 2r])$, and every $p \in \operatorname{supp}(h)$ satisfies $\operatorname{dist}_\infty(p, P_0^c) \ge \frac{5}{16} r - 1$.*
2. *We have $w_0 = w_{r-1} = 1$, $|w_u - w_{u-1}| \le 1$ for all $1 \le u \le r - 1$, and $w_u \ge \frac{1}{16}\min(u + 1, r - u)$ for all $0 \le u \le r - 1$.*
3. *For each $u \in \mathbb{Z}$, let $C_u \subset E^+(\mathbb{Z}^2)$ be the set of all rightward edges $(u, v) \to (u+1, v)$ and all upward edges $(u, v) \to (u, v+1)$ ($v \in \mathbb{Z}$). Then:*
   - *For $u \notin \{0, \dots, r\}$, $J_e = 0$ for all $e \in C_u$.*
   - *For $u = r$, $\sum_{e \in C_r} J_e^2 \le 1$, and any $e \in C_r$ with $J_e \ne 0$ satisfies $J_e = 1$, $\|\bar e - x\|_\infty = r$, and $\|\bar e - y\|_\infty = \frac{1}{2}$.*
   - *For $0 \le u \le r - 1$, $\sum_{e \in C_u} J_e^2 \le \frac{33}{w_u}$, and every $e \in C_u$ with $J_e \ne 0$ satisfies $|J_e| \le \frac{4}{w_u}$, $u \le \|\bar e - x\|_\infty \le 2(u + 1)$, and $(r - u) - \frac{1}{2} \le \|\bar e - y\|_\infty \le 3(r - u)$.*
   - *For every $e \in E^+(\Lambda_0)$, $|J_e| \le \dfrac{192}{\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty)}$.*
4. *Let $s \ge 1$ be an integer, and let $S = ([u_0, u_0 + 3s) \times [v_0, v_0 + 3s)) \cap \mathbb{Z}^2_* \subseteq P_0$ (with $u_0, v_0 \in \mathbb{Z}$) satisfy $\min_{e \in E(S)} \min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) \ge L$ for some $L \ge 6s$. Then there exists a function $h^{(S)} : S \to \mathbb{R}$ such that $h^{(S)}(p) - h(p) \in \{0, 1\}$ for all $p \in S$ and*
   $$|h^{(S)}(p) - h^{(S)}(p')| \le \frac{1152 s}{L} \qquad \text{for all } p, p' \in S.$$

*Proof.* For (1), using $0 \le y_2 \le r$ we have $a_1 \le -\frac{3}{8} r + 1 < 0$, $b_1 \ge \frac{11}{8} r - 1 > r$, $a_2 \le \frac{r}{2} - \frac{7}{8} r + 1 = -\frac{3}{8} r + 1 < 0$, and $b_2 \ge \frac{y_2}{2} + \frac{7}{8} r - 1 \ge y_2 + \frac{3}{8} r - 1 > y_2$. Every vertex of $\gamma$ lies in $[0, r] \times [0, y_2] \subseteq [a_1, b_1] \times [a_2, b_2]$, so $\gamma \subseteq E^+(\Lambda_0)$. If $p = (u + \frac{1}{2}, v + \frac{1}{2}) \in \operatorname{supp}(h)$, then $0 \le u \le r - 1$, $w_u \ge 2$, and $0 \le g_u \le v \le g_u + w_u - 2$. Since $\min(u + 1, r - u) \le \frac{r + 1}{2}$, we have $w_u - 2 \le \frac{r + 1}{16} - 2 < \frac{r}{16}$, so $\frac{1}{2} \le p_1 \le r - \frac{1}{2}$ and $\frac{1}{2} \le p_2 \le y_2 + \frac{r}{16} + \frac{1}{2} < 2r$. Any $p' \in P_0^c$ satisfies $p'_1 \le a_1 - \frac{1}{2}$, $p'_1 \ge b_1 + \frac{1}{2}$, $p'_2 \le a_2 - \frac{1}{2}$, or $p'_2 \ge b_2 + \frac{1}{2}$. Checking the four gaps gives $p_1 - (a_1 - \frac{1}{2}) \ge \frac{3}{8} r$, $(b_1 + \frac{1}{2}) - p_1 \ge \frac{3}{8} r$, $p_2 - (a_2 - \frac{1}{2}) \ge \frac{3}{8} r$, and $(b_2 + \frac{1}{2}) - p_2 \ge (y_2 + \frac{3}{8} r - \frac{1}{2}) - (y_2 + \frac{r}{16} + \frac{1}{2}) = \frac{5}{16} r - 1 > 0$. Thus $p \in P_0$ and $\operatorname{dist}_\infty(p, P_0^c) \ge \frac{5}{16} r - 1$.

For (2), $w_0 = w_{r-1} = \max(1, \lfloor 1/8 \rfloor) = 1$. For $1 \le u \le r - 1$, let $n_u := \min(u + 1, r - u)$; then $|n_u - n_{u-1}| \le 1$, so $|\lfloor n_u/8 \rfloor - \lfloor n_{u-1}/8 \rfloor| \le 1$, and hence $|w_u - w_{u-1}| \le 1$ (in particular $w_{u-1} \ge \max(1, w_u - 1) \ge \frac{1}{2} w_u$). For any integer $n \ge 1$, if $n \le 15$ then $\max(1, \lfloor n/8 \rfloor) = 1 > n/16$, while if $n \ge 16$ then $\lfloor n/8 \rfloor > n/8 - 1 \ge n/16$; thus $w_u \ge n_u / 16$.

For (3), note first that $h(u + \frac{1}{2}, \cdot) \equiv 0$ for $u \le 0$ and for $u \ge r - 1$ (since $w_0 = w_{r-1} = 1$). Also note that for every $u \in \{0, \dots, r\}$, $y_2 - g_u < y_2 - \frac{y_2 u}{r} + 1 = \frac{y_2}{r}(r - u) + 1 \le r - u + 1$.

- *Rightward edges* $e = (u, v) \to (u+1, v)$: $J_e = \mathbf{1}_{e \in \gamma} - (h(u+\frac{1}{2}, v+\frac{1}{2}) - h(u+\frac{1}{2}, v-\frac{1}{2}))$. For $u \notin \{0, \dots, r-1\}$, $J_e = 0$. For $0 \le u \le r - 1$: if $v = g_u$, then $J_e = 1 - (1 - \frac{1}{w_u}) = \frac{1}{w_u}$; if $g_u + 1 \le v \le g_u + w_u - 1$, then $J_e = -((1 - \frac{v - g_u + 1}{w_u}) - (1 - \frac{v - g_u}{w_u})) = \frac{1}{w_u}$; otherwise $J_e = 0$. Thus there are exactly $w_u$ nonzero rightward edges in $C_u$, contributing $w_u \cdot w_u^{-2} = \frac{1}{w_u}$ to $\sum_{e \in C_u} J_e^2$. For each such edge, $\bar e = (u + \frac{1}{2}, v)$ satisfies $0 \le v \le u + \lfloor (u+1)/8 \rfloor \le 2(u+1)$, so $u < u + \frac{1}{2} \le \|\bar e - x\|_\infty \le 2(u+1)$; and $y_2 - v \le y_2 - g_u < r - u + 1 \le 2(r - u)$ while $v - y_2 \le w_u - 1 \le \lfloor (r - u)/8 \rfloor \le r - u$, so $(r - u) - \frac{1}{2} \le \|\bar e - y\|_\infty \le 2(r - u) \le 3(r - u)$.

- *Upward edges* $e = (u, v) \to (u, v+1)$: $J_e = \mathbf{1}_{e \in \gamma} - (h(u-\frac{1}{2}, v+\frac{1}{2}) - h(u+\frac{1}{2}, v+\frac{1}{2}))$. For $u \le 0$ or $u \ge r + 1$, $J_e = 0$. For $u = r$, $(d^* h)_e = 0$, so $J_e \ne 0$ only when $g_r = g_{r-1} + 1$ and $v = y_2 - 1$, giving $J_e = 1$, $\bar e = (r, y_2 - \frac{1}{2})$, $\|\bar e - x\|_\infty = r$, and $\|\bar e - y\|_\infty = \frac{1}{2}$. For $1 \le u \le r - 1$, write $A := h(u-\frac{1}{2}, v+\frac{1}{2})$ and $B := h(u+\frac{1}{2}, v+\frac{1}{2})$. If $v < g_{u-1}$, then $A = B = 0$ and $J_e = 0$. If $v \ge g_u + w_u$, then $v - g_u + 1 \ge w_u + 1 > w_u$ and $v - g_{u-1} + 1 \ge w_u + 1 \ge w_{u-1}$, so $A = B = 0$ and $J_e = 0$. If $g_u = g_{u-1} + 1$ and $v = g_{u-1}$, then $e \in \gamma$, $A = 1 - \frac{1}{w_{u-1}}$, $B = 0$, and $J_e = \frac{1}{w_{u-1}} \le \frac{2}{w_u} \le \frac{4}{w_u}$. If $g_u \le v \le g_u + w_u - 1$, then $e \notin \gamma$; setting $k := v - g_u + 1 \in \{1, \dots, w_u\}$ and $k' := v - g_{u-1} + 1 = k + (g_u - g_{u-1}) \in \{k, k+1\}$, the $1$-Lipschitz property of $s \mapsto \max(0, s)$ yields
  $$|J_e| = |A - B| \le \left|\frac{k'}{w_{u-1}} - \frac{k}{w_u}\right| = \left|\frac{k' - k}{w_{u-1}} + \frac{k}{w_u}\cdot\frac{w_u - w_{u-1}}{w_{u-1}}\right| \le \frac{1}{w_{u-1}} + \frac{1}{w_{u-1}} = \frac{2}{w_{u-1}} \le \frac{4}{w_u}.$$
  There are at most $(g_u + w_u - 1) - g_{u-1} + 1 \le w_u + 1 \le 2 w_u$ integers $v \in [g_{u-1}, g_u + w_u - 1]$, so the upward edges in $C_u$ contribute at most $2 w_u \cdot (4/w_u)^2 = \frac{32}{w_u}$, giving $\sum_{e \in C_u} J_e^2 \le \frac{1}{w_u} + \frac{32}{w_u} = \frac{33}{w_u}$. For each such edge, $\bar e = (u, v + \frac{1}{2})$ satisfies $0 < v + \frac{1}{2} \le u + \max(1, \frac{u+1}{8}) - \frac{1}{2} \le u + \frac{1}{2} + \frac{u+1}{8} \le 2(u+1)$, so $u \le \|\bar e - x\|_\infty \le 2(u+1)$; and $y_2 - (v + \frac{1}{2}) \le y_2 - g_{u-1} - \frac{1}{2} < r - u + \frac{3}{2} \le 3(r - u)$ (since $r - u \ge 1$) while $(v + \frac{1}{2}) - y_2 \le w_u - \frac{1}{2} \le \max(\frac{1}{2}, \frac{r-u}{8} - \frac{1}{2}) \le r - u$, so $r - u \le \|\bar e - y\|_\infty \le 3(r - u)$.

For the pointwise bound on $J_e$, note that $\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) \ge \frac{1}{2}$ for every edge $e$. If $e \in C_r$ and $J_e \ne 0$, then $|J_e| = 1 \le 192 / (1/2)$. If $e \in C_u$ ($0 \le u \le r - 1$) and $J_e \ne 0$, then $\min(u + 1, r - u) \ge \frac{1}{3}\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty)$, so by (2), $w_u \ge \frac{1}{48}\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty)$, giving $|J_e| \le \frac{4}{w_u} \le \frac{192}{\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty)}$.

For (4), consider two cases:
- If $u_0 \ge 0$ and $u_0 + 3s - 1 \le r - 1$, define $h^{(S)}(u + \frac{1}{2}, v + \frac{1}{2}) := h(u + \frac{1}{2}, v + \frac{1}{2}) + \mathbf{1}_{v < g_u}$. For adjacent $(u+\frac{1}{2}, v+\frac{1}{2}), (u+\frac{1}{2}, v-\frac{1}{2}) \in S$ separated by $e = (u, v) \to (u+1, v)$, we have $\mathbf{1}_{v < g_u} - \mathbf{1}_{v-1 < g_u} = -\mathbf{1}_{v = g_u} = -\mathbf{1}_{e \in \gamma}$, so $h^{(S)}(u+\frac{1}{2}, v+\frac{1}{2}) - h^{(S)}(u+\frac{1}{2}, v-\frac{1}{2}) = (d^* h)_e - \mathbf{1}_{e \in \gamma} = -J_e$. For adjacent $(u-\frac{1}{2}, v+\frac{1}{2}), (u+\frac{1}{2}, v+\frac{1}{2}) \in S$ (so $1 \le u \le r - 1$) separated by $e = (u, v) \to (u, v+1)$, we have $\mathbf{1}_{v < g_{u-1}} - \mathbf{1}_{v < g_u} = -\mathbf{1}_{g_{u-1} \le v < g_u} = -\mathbf{1}_{e \in \gamma}$, so $h^{(S)}(u-\frac{1}{2}, v+\frac{1}{2}) - h^{(S)}(u+\frac{1}{2}, v+\frac{1}{2}) = -J_e$.
- Otherwise, either $u_0 \le -1$ or $u_0 + 3s - 1 \ge r$. Set $h^{(S)} := h|_S$. We claim no edge $e \in \gamma$ lies in $E(S)$. Every $e \in \gamma$ satisfies $0 \le \bar e_2 \le \bar e_1 \le r$ and $0 \le y_2 - \bar e_2 < r - \bar e_1 + \frac{3}{2}$ (for $e = (u, g_u) \to (u+1, g_u)$, $g_u \le u < u + \frac{1}{2}$ and $y_2 - g_u < r - u + 1 = r - \bar e_1 + \frac{3}{2}$; for $e = (u, g_{u-1}) \to (u, g_u)$ with $g_u = g_{u-1} + 1$, $g_{u-1} + \frac{1}{2} \le u - \frac{1}{2} < u$ and $y_2 - (g_u - \frac{1}{2}) < r - u + \frac{3}{2}$). If $u_0 \le -1$, every $e \in E(S)$ has $\bar e_1 \le u_0 + 3s \le 3s - 1$, so any $e \in \gamma \cap E(S)$ would satisfy $\|\bar e - x\|_\infty = \bar e_1 < 3s < 6s \le L$, a contradiction. If $u_0 + 3s - 1 \ge r$, every $e \in E(S)$ has $\bar e_1 \ge u_0 \ge r - 3s + 1$, so any $e \in \gamma \cap E(S)$ would satisfy $\|\bar e - y\|_\infty < (3s - 1) + \frac{3}{2} = 3s + \frac{1}{2} < 6s \le L$, a contradiction. Hence $\mathbf{1}_{e \in \gamma} = 0$ for every edge $e$ separating two adjacent plaquettes of $S$, so $|h^{(S)}(p_1) - h^{(S)}(p_2)| = |(d^* h)_e| = |J_e|$.

In both cases, any two adjacent plaquettes in $S$ satisfy $|h^{(S)}(p_1) - h^{(S)}(p_2)| = |J_e| \le 192 / L$ by (3). Since any $p, p' \in S$ are joined by a path of $\|p - p'\|_1 \le 2(3s - 1) < 6s$ dual steps inside $S$, the triangle inequality gives $|h^{(S)}(p) - h^{(S)}(p')| \le 6s \cdot (192/L) = 1152 s / L$. $\square$

### Dyadic shell partition of $E(\Lambda_0)$

Set $N := \lfloor \log_2 \lfloor r / 8 \rfloor \rfloor$. Since $r \ge 1024$, we have $N \ge 7$ and $2^N \le \lfloor r/8 \rfloor < 2^{N+1}$, hence $8 \cdot 2^N \le r < 16 \cdot 2^N$. Define $2N + 1$ subsets of $E(\Lambda_0)$ (identified with $E^+(\Lambda_0)$ when summing over edges):
$$\begin{aligned}
E_0 &:= \{e \in E(\Lambda_0) : \|\bar e - x\|_\infty < 2\}, \\
E_k &:= \{e \in E(\Lambda_0) : 2^k \le \|\bar e - x\|_\infty < 2^{k+1}\} && (1 \le k \le N - 1), \\
E_N &:= \{e \in E(\Lambda_0) : \|\bar e - x\|_\infty \ge 2^N \text{ and } \|\bar e - y\|_\infty \ge 2^N\}, \\
E_{2N - k} &:= \{e \in E(\Lambda_0) : 2^k \le \|\bar e - y\|_\infty < 2^{k+1}\} && (1 \le k \le N - 1), \\
E_{2N} &:= \{e \in E(\Lambda_0) : \|\bar e - y\|_\infty < 2\}.
\end{aligned}$$

**Lemma 4.3 (Shell partition, containment, and flow energy).**
1. *The sets $E_0, E_1, \dots, E_{2N}$ are pairwise disjoint and their union is $E(\Lambda_0)$.*
2. *Let $F \subseteq E(\Lambda_0)$ be nonempty, and put $D := \operatorname{diam}_\infty(\{\bar e : e \in F\})$. Suppose $D < 6 \cdot 2^N$, and suppose that either $D \le 1$ or $D \le \min_{e \in F} \min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty)$. Then $I(F) := \{n \in \{0, \dots, 2N\} : F \cap E_n \ne \emptyset\}$ satisfies $\max I(F) - \min I(F) \le 1$; hence, setting $m(F) := \min(\min I(F), 2N - 1) \in \{0, \dots, 2N - 1\}$, we have $F \subseteq E_{m(F)} \cup E_{m(F)+1}$.*
3. *We have $\sum_{e \in E_N} J_e^2 \le 6000$ and $\sum_{e \in E_n} J_e^2 \le 3168$ for all $n \ne N$. In particular, $\sum_{e \in E_m \cup E_{m+1}} J_e^2 \le 10{,}000$ for every $m \in \{0, \dots, 2N - 1\}$.*

*Proof.* For (1), since $\|x - y\|_\infty = r \ge 8 \cdot 2^N$, no edge $e$ can satisfy both $\|\bar e - x\|_\infty < 2^N$ and $\|\bar e - y\|_\infty < 2^N$. Thus $E_0, \dots, E_{N-1}$ partition $\{\|\bar e - x\|_\infty < 2^N\}$, $E_{N+1}, \dots, E_{2N}$ partition $\{\|\bar e - y\|_\infty < 2^N\}$, and $E_N$ is their complement in $E(\Lambda_0)$.

For (2), suppose for contradiction that there exist $n_1, n_2 \in I(F)$ with $n_2 - n_1 \ge 2$, and pick $e_1 \in F \cap E_{n_1}$, $e_2 \in F \cap E_{n_2}$.
- If $n_1 \le N - 1$ and $n_2 \ge N + 1$, then $\|\bar e_1 - x\|_\infty < 2^N$ and $\|\bar e_2 - y\|_\infty < 2^N$, so $D \ge \|\bar e_1 - \bar e_2\|_\infty \ge r - \|\bar e_1 - x\|_\infty - \|\bar e_2 - y\|_\infty > 6 \cdot 2^N$, contradicting $D < 6 \cdot 2^N$.
- If $n_2 \le N$, then $0 \le n_1 \le N - 2$ and $n_2 \ge n_1 + 2$, so $\|\bar e_1 - x\|_\infty < 2^{n_1 + 1}$ and $\|\bar e_2 - x\|_\infty \ge 2^{n_1 + 2}$. Thus $D \ge \|\bar e_2 - x\|_\infty - \|\bar e_1 - x\|_\infty > 2^{n_1 + 1}$, which contradicts both $D \le 1$ (since $2^{n_1 + 1} \ge 2$) and $D \le \|\bar e_1 - x\|_\infty$ (since $\|\bar e_1 - x\|_\infty < 2^{n_1 + 1}$).
- If $n_1 \ge N$, set $k_2 := 2N - n_2 \in \{0, \dots, N - 2\}$ and $k_1 := 2N - n_1 \in \{k_2 + 2, \dots, N\}$; then $\|\bar e_2 - y\|_\infty < 2^{k_2 + 1}$ and $\|\bar e_1 - y\|_\infty \ge 2^{k_2 + 2}$, giving $D > 2^{k_2 + 1}$ and the same contradiction.

Thus $\max I(F) - \min I(F) \le 1$. If $\min I(F) = 2N$ then $I(F) = \{2N\} \subseteq \{2N - 1, 2N\}$; otherwise $I(F) \subseteq \{\min I(F), \min I(F) + 1\}$.

For (3), we use Lemma 4.2(2)–(3) and bound $\sum_{e \in E_n} J_e^2$ by summing $\sum_{e \in C_u} J_e^2$ over all columns $u$ containing at least one edge $e \in E_n$ with $J_e \ne 0$:
- For $n = 0$: $\|\bar e - x\|_\infty < 2$ forces $u \in \{0, 1\}$, so the sum is at most $2 \cdot 33 = 66 \le 3168$.
- For $n = k \in \{1, \dots, N - 1\}$: $2^k \le \|\bar e - x\|_\infty < 2^{k+1}$ excludes $u = r$ and forces $u < 2^{k+1}$ and $2(u + 1) \ge 2^k$, i.e. $2^{k-1} \le u + 1 \le 2^{k+1}$ (at most $2^{k+1}$ columns). Since $u + 1 \le 2^N \le r/8$, we have $r - u = r + 1 - (u + 1) > u + 1$, so $w_u \ge \frac{u+1}{16} \ge \frac{2^{k-1}}{16}$. Hence $\sum_{e \in E_k} J_e^2 \le 2^{k+1} \cdot \frac{33 \cdot 16}{2^{k-1}} = 2112 \le 3168$.
- For $n = 2N$: $\|\bar e - y\|_\infty < 2$ forces either $u = r$ or $(r - u) - \frac{1}{2} < 2$, i.e. $r - u \in \{1, 2\}$, so the sum is at most $1 + 2 \cdot 33 = 67 \le 3168$.
- For $n = 2N - k$ with $k \in \{1, \dots, N - 1\}$: $2^k \le \|\bar e - y\|_\infty < 2^{k+1}$ excludes $u = r$ (where $\|\bar e - y\|_\infty = \frac{1}{2}$) and forces $(r - u) - \frac{1}{2} < 2^{k+1}$ (so $r - u \le 2^{k+1}$ since both are integers) and $3(r - u) \ge 2^k$. There are at most $2^{k+1}$ such columns, and since $r - u \le 2^N \le r/8$, we have $u + 1 > r - u$, so $w_u \ge \frac{r - u}{16} \ge \frac{2^k}{48}$. Hence $\sum_{e \in E_{2N - k}} J_e^2 \le 2^{k+1} \cdot \frac{33 \cdot 48}{2^k} = 3168$.
- For $n = N$: $\|\bar e - x\|_\infty \ge 2^N$ and $\|\bar e - y\|_\infty \ge 2^N$ exclude $u = r$ and force $u + 1 \ge 2^{N-1}$ and $r - u \ge 2^N / 3 > 2^{N-2}$. Using $\frac{1}{w_u} \le \frac{16}{\min(u+1, r-u)} \le \frac{16}{u+1} + \frac{16}{r-u}$ and $r < 16 \cdot 2^N = 64 \cdot 2^{N-2}$,
  $$\sum_{e \in E_N} J_e^2 \le 33 \cdot 16 \left(\sum_{t = 2^{N-1}}^{r} \frac{1}{t} + \sum_{t = 2^{N-2}}^{r} \frac{1}{t}\right) \le 1056 \left(\frac{1}{2^{N-2}} + \int_{2^{N-2}}^{r} \frac{ds}{s}\right) \le 1056(1 + 6\log 2) < 6000,$$
  since $1056(1 + 6 \cdot \frac{70}{100}) = \frac{27456}{5} < 6000$.

Finally, for every $m \in \{0, \dots, 2N - 1\}$, at most one of $m, m + 1$ equals $N$, so $\sum_{e \in E_m \cup E_{m+1}} J_e^2 \le 6000 + 3168 = 9168 \le 10{,}000$. $\square$

---

## 5. Logarithmic Cutoffs and Pigeonhole Clustering

For $c \in \mathbb{Z}^2_*$ and integers $1 \le a < b$, define the logarithmic cutoff $\varphi_{c, a, b} : \mathbb{Z}^2_* \to [0, 1]$ by
$$\varphi_{c, a, b}(p) := \frac{\log b - \log\big(\max(a, \min(b, \|p - c\|_\infty))\big)}{\log(b / a)}.$$

**Lemma 5.1 (Logarithmic cutoff).** *Let $c \in \mathbb{Z}^2_*$ and let $a, b$ be integers with $a \ge 200$ and $b / a \ge 256$. Write $\varphi := \varphi_{c, a, b}$.*
1. *$0 \le \varphi(p) \le 1$ for all $p \in \mathbb{Z}^2_*$, $\varphi(p) = 1$ for $p \in B_\infty^*(c, a)$, $\varphi(p) = 0$ for $p \notin B_\infty^*(c, b - 1)$, and $\log(b/a) > 5$.*
2. *For any $p, p' \in \mathbb{Z}^2_*$, setting $d_0 := \max(a, \min(\|p - c\|_\infty, \|p' - c\|_\infty, b))$, we have*
   $$|\varphi(p) - \varphi(p')| \le \frac{\|p - p'\|_\infty}{d_0 \log(b/a)}.$$
   *In particular, $|\varphi(p) - \varphi(p')| \le \|p - p'\|_\infty / a$.*
3. *$\sum_{e \in E^+(\mathbb{Z}^2)} (d^* \varphi)_e^2 \le \dfrac{10}{\log(b/a)}$.*

*Proof.* For (1), note that $\|p - c\|_\infty \in \mathbb{Z}_{\ge 0}$ for all $p \in \mathbb{Z}^2_*$, so $p \notin B_\infty^*(c, b - 1)$ implies $\|p - c\|_\infty \ge b$; also $\log(b/a) \ge \log 256 = 8\log 2 > 8 \cdot \frac{69}{100} = \frac{552}{100} > 5$.

For (2), put $u_p := \max(a, \min(b, \|p - c\|_\infty))$ and $u_{p'} := \max(a, \min(b, \|p' - c\|_\infty))$. Then $u_p, u_{p'} \ge d_0$, and since $s \mapsto \max(a, \min(b, s))$ is $1$-Lipschitz, $|u_p - u_{p'}| \le |\|p - c\|_\infty - \|p' - c\|_\infty| \le \|p - p'\|_\infty$. By the mean value theorem, $|\log u_p - \log u_{p'}| \le |u_p - u_{p'}| / d_0$, giving (2).

For (3), let $e \in E^+(\mathbb{Z}^2)$ separate adjacent plaquettes $p, p' \in \mathbb{Z}^2_*$. Then $|\|p - c\|_\infty - \|p' - c\|_\infty| \le 1$. If $\|p - c\|_\infty = \|p' - c\|_\infty$, then $(d^*\varphi)_e = 0$. Otherwise, $(d^*\varphi)_e \ne 0$ only when $\{\|p - c\|_\infty, \|p' - c\|_\infty\} = \{d, d + 1\}$ for some integer $d \in \{a, a + 1, \dots, b - 1\}$, in which case $|(d^*\varphi)_e| = \frac{\log(1 + 1/d)}{\log(b/a)} \le \frac{1}{d \log(b/a)}$. For each integer $d \ge 1$, the set $B_\infty^*(c, d)$ is a $(2d + 1) \times (2d + 1)$ square of plaquettes, so exactly $4(2d + 1)$ edges separate it from its complement; since $d \ge a \ge 200 \ge 4$, we have $4(2d + 1) \le 9d$. Furthermore, $\sum_{d=a}^{b-1} \frac{1}{d} \le \frac{1}{a} + \int_a^{b-1} \frac{ds}{s} \le \frac{1}{200} + \log(b/a) \le \frac{10}{9}\log(b/a)$ (since $\frac{1}{200} < \frac{5}{9} < \frac{1}{9}\log(b/a)$). Therefore
$$\sum_{e \in E^+(\mathbb{Z}^2)} (d^*\varphi)_e^2 \le \frac{1}{(\log(b/a))^2} \sum_{d=a}^{b-1} \frac{9d}{d^2} \le \frac{9}{(\log(b/a))^2} \cdot \frac{10}{9}\log(b/a) = \frac{10}{\log(b/a)}. \qquad \square$$

Next we record a deterministic clustering lemma (with the convention $\operatorname{diam}_\infty(\{z\}) = 0$).

**Lemma 5.2 (Pigeonhole clustering and maximal admissible components).** *Let $X \subset \mathbb{R}^2$ be a finite set, and let $0 < \rho_0 < \rho_1 < \dots < \rho_{13}$ satisfy $\rho_{\ell+1} \ge 100 \rho_\ell$ for all $\ell \in \{0, \dots, 12\}$. For each $\ell \in \{0, \dots, 12\}$, let $G_\ell(X)$ be the graph on vertex set $X$ joining distinct $u, v \in X$ whenever $\|u - v\|_\infty \le 4\rho_{\ell+1}$. Call a connected component $C$ of $G_\ell(X)$ **admissible at step $\ell$** if $\operatorname{diam}_\infty(C) \le 100\rho_\ell$. Let $\mathcal{S}(X)$ be the family of inclusion-maximal subsets $C \subseteq X$ that are admissible at some step $\ell \in \{0, \dots, 12\}$, and for $C \in \mathcal{S}(X)$ let $\ell(C)$ denote the largest step at which $C$ is admissible.*
1. *(Disjointness and separation.) If $C_1$ is admissible at step $\ell_1$, $C_2$ is admissible at step $\ell_2$ with $\ell_1 \le \ell_2$, and $C_1 \cap C_2 \ne \emptyset$, then $C_1 \subseteq C_2$. Consequently, the members of $\mathcal{S}(X)$ are pairwise disjoint, and for any distinct $C_1, C_2 \in \mathcal{S}(X)$, $\operatorname{dist}_\infty(C_1, C_2) > 4\rho_{\max(\ell(C_1), \ell(C_2)) + 1}$.*
2. *(Locality.) For any $x_0 \in \mathbb{R}^2$ and any finite $X' \subset \mathbb{R}^2$ with $X \cap B_\infty(x_0, 5\rho_{13}) = X' \cap B_\infty(x_0, 5\rho_{13})$, the point $x_0$ belongs to a member of $\mathcal{S}(X)$ if and only if it belongs to a member of $\mathcal{S}(X')$, and when it does, the unique member $C \ni x_0$ and its index $\ell(C)$ coincide for $X$ and $X'$.*
3. *(Diameter under a bounded cover.) Let $x_0 \in X$, $T > 0$, $d_0 \ge 0$, and $k \ge 1$. If $X \cap B_\infty(x_0, k d_0 + k T)$ is covered by $k$ sets $D_1, \dots, D_k \subseteq \mathbb{R}^2$, each of $\ell_\infty$-diameter at most $d_0$, then the connected component $C$ of $x_0$ in the graph on $X$ with edge threshold $\|u - v\|_\infty \le T$ satisfies $\operatorname{diam}_\infty(C) \le k d_0 + (k - 1)T$ (and hence $C \subseteq B_\infty(x_0, k d_0 + (k - 1)T)$).*
4. *(Existence.) If $x_0 \in X$ and $X \cap B_\infty(x_0, 5\rho_{13})$ is covered by $k$ sets $D_1, \dots, D_k$ with $1 \le k \le 13$, each of $\ell_\infty$-diameter at most $3\rho_0$, then there exists $\ell \in \{0, \dots, 12\}$ such that the $G_\ell(X)$-component of $x_0$ is admissible at step $\ell$; in particular, $x_0$ belongs to a unique member of $\mathcal{S}(X)$.*

*Proof.* For (1), since $G_{\ell_1}(X)$ is a spanning subgraph of $G_{\ell_2}(X)$, any $G_{\ell_1}(X)$-component meeting a $G_{\ell_2}(X)$-component is contained in it. Thus two distinct inclusion-maximal admissible sets $C_1, C_2 \in \mathcal{S}(X)$ cannot intersect. If $\ell(C_1) \le \ell(C_2) =: \ell$, then $C_2$ is a connected component of $G_\ell(X)$ and $C_1 \subseteq X \setminus C_2$, so no edge of $G_\ell(X)$ joins $C_1$ to $C_2$, giving $\operatorname{dist}_\infty(C_1, C_2) > 4\rho_{\ell+1}$.

For (2), if $x_0 \notin X$ then $x_0 \notin X'$ and there is nothing to prove. Assume $x_0 \in X \cap X'$. For each $\ell \in \{0, \dots, 12\}$, let $C_\ell$ be the $G_\ell(X)$-component of $x_0$ and put $H_\ell := X \cap B_\infty(x_0, 100\rho_\ell)$. Because $100\rho_\ell \le \rho_{\ell+1} < 4\rho_{\ell+1}$, every point of $H_\ell$ is within $4\rho_{\ell+1}$ of $x_0$, so $H_\ell \subseteq C_\ell$. Therefore $C_\ell$ is admissible at step $\ell$ if and only if $\operatorname{diam}_\infty(H_\ell) \le 100\rho_\ell$ and no point $w \in X \setminus H_\ell$ satisfies $\operatorname{dist}_\infty(w, H_\ell) \le 4\rho_{\ell+1}$ (and when this holds, $C_\ell = H_\ell$). By the triangle inequality, any such $w$ satisfies $\|w - x_0\|_\infty \le 100\rho_\ell + 4\rho_{\ell+1} \le 5\rho_{\ell+1} \le 5\rho_{13}$. Hence, for every $\ell \in \{0, \dots, 12\}$, whether $C_\ell$ is admissible at step $\ell$ (and the set $C_\ell$ itself when admissible) depends only on $X \cap B_\infty(x_0, 5\rho_{13})$. Since $C_0 \subseteq C_1 \subseteq \dots \subseteq C_{12}$ and every admissible set containing $x_0$ is one of the $C_\ell$, $x_0$ lies in a member of $\mathcal{S}(X)$ iff the set $L(x_0) := \{\ell \in \{0, \dots, 12\} : C_\ell \text{ is admissible at step } \ell\}$ is nonempty, in which case $\ell^* := \max L(x_0)$ gives the unique member $C = C_{\ell^*} \in \mathcal{S}(X)$ containing $x_0$ and $\ell(C) = \ell^*$.

For (3), set $U := B_\infty(x_0, k d_0 + k T)$ and let $C'$ be the connected component of $x_0$ in the threshold-$T$ graph restricted to $X \cap U$. Let $I := \{a \in \{1, \dots, k\} : C' \cap D_a \ne \emptyset\}$, and form a graph on $I$ joining distinct $a, b \in I$ whenever there exist $u \in C' \cap D_a$ and $v \in C' \cap D_b$ with $\|u - v\|_\infty \le T$ (allowing $u = v$). Because $C'$ is connected and covered by $\bigcup_{a \in I} D_a$, this graph on $I$ is connected. Given any $z, z' \in C'$, choose $a_1, a_s \in I$ with $z \in D_{a_1}$, $z' \in D_{a_s}$, and a simple path $a_1, a_2, \dots, a_s$ in $I$ (so $1 \le s \le |I| \le k$). For each $1 \le t \le s - 1$, pick $u_t \in C' \cap D_{a_t}$ and $v_t \in C' \cap D_{a_{t+1}}$ with $\|u_t - v_t\|_\infty \le T$; set $v_0 := z$ and $u_s := z'$. Then
$$\|z - z'\|_\infty \le \sum_{t=1}^{s} \|v_{t-1} - u_t\|_\infty + \sum_{t=1}^{s-1} \|u_t - v_t\|_\infty \le s d_0 + (s - 1)T \le k d_0 + (k - 1)T.$$
Thus $\operatorname{diam}_\infty(C') \le k d_0 + (k - 1)T$. Since $x_0 \in C'$, any $w \in X$ within distance $T$ of some $u \in C'$ satisfies $\|w - x_0\|_\infty \le k d_0 + (k - 1)T + T = k d_0 + k T$, so $w \in X \cap U$ and hence $w \in C'$. Therefore $C = C'$.

For (4), set $U := B_\infty(x_0, 5\rho_{13})$, and for $Y \subseteq X \cap U$ write $I(Y) := \{a \in \{1, \dots, k\} : Y \cap D_a \ne \emptyset\}$. Let $C_{-1}$ be the component of $x_0$ in the graph $G_{-1}(X)$ with edge threshold $3\rho_0$, and for $\ell \in \{0, \dots, 12\}$ let $C_\ell$ be the $G_\ell(X)$-component of $x_0$. Note that $C_{-1} \subseteq C_0 \subseteq \dots \subseteq C_{12}$ (since $3\rho_0 < 4\rho_1$). Applying (3) with $d_0 = 3\rho_0$ and $k \le 13$:
- for $C_{-1}$ ($T = 3\rho_0$), $k d_0 + k T \le 78\rho_0 < 5\rho_{13}$, so $\operatorname{diam}_\infty(C_{-1}) \le 75\rho_0 \le 100\rho_0$ and $C_{-1} \subseteq U$;
- for each $\ell \in \{0, \dots, 11\}$ ($T = 4\rho_{\ell+1}$), $k d_0 + k T \le 39\rho_0 + 52\rho_{\ell+1} \le 91\rho_{\ell+1} \le 91\rho_{12} < \rho_{13} < 5\rho_{13}$, so $\operatorname{diam}_\infty(C_\ell) \le 39\rho_0 + 48\rho_{\ell+1} \le 87\rho_{\ell+1} \le 100\rho_{\ell+1}$ and $C_\ell \subseteq U$.

Suppose for contradiction that $\operatorname{diam}_\infty(C_\ell) > 100\rho_\ell$ for every $\ell \in \{0, \dots, 12\}$. Then for each $\ell \in \{0, \dots, 12\}$, since $C_{\ell-1} \subseteq C_\ell$ and $\operatorname{diam}_\infty(C_{\ell-1}) \le 100\rho_\ell$, the inclusion $C_{\ell-1} \subsetneq C_\ell$ is strict, so there is an edge of $G_\ell(X)$ between some $u \in C_{\ell-1}$ and some $v \in C_\ell \setminus C_{\ell-1}$. Then $\|v - x_0\|_\infty \le \|u - x_0\|_\infty + \|v - u\|_\infty \le 100\rho_\ell + 4\rho_{\ell+1} \le 5\rho_{\ell+1} \le 5\rho_{13}$, so $v \in X \cap U$. Pick $b \in \{1, \dots, k\}$ with $v \in D_b$. Because the edge threshold of $G_{\ell-1}(X)$ is at least $3\rho_0 \ge \operatorname{diam}_\infty(D_b)$ and $v \notin C_{\ell-1}$, we must have $C_{\ell-1} \cap D_b = \emptyset$, so $b \notin I(C_{\ell-1})$. Hence $|I(C_\ell \cap U)| \ge |I(C_{\ell-1})| + 1$ for all $\ell \in \{0, \dots, 12\}$ (noting $C_{\ell-1} \subseteq U$ for all $\ell \in \{0, \dots, 12\}$). Since $|I(C_{-1})| \ge 1$, this yields $|I(C_{12} \cap U)| \ge 1 + 13 = 14 > k$, a contradiction. Thus $C_\ell$ is admissible for some $\ell \in \{0, \dots, 12\}$, and since $X$ is finite, $x_0$ belongs to a unique member of $\mathcal{S}(X)$ by (1). $\square$

---

## 6. Multiscale Holonomy Unwrapping and Dipole Decomposition

Fix $\beta \ge \beta^* = 2 \times 10^8$, and keep $r \ge 1024$, $x = (0, 0)$, $y = (r, y_2)$, $\Lambda_0$, $P_0$, and $N$ from Section 4.

### 6.1. Scales, grids, and clearance

Set $k_0 := \lfloor \beta / 10^5 \rfloor$ (so $k_0 \ge 2000 \ge 16$), and define the doubly exponential scale sequence
$$s_0 := 2^{16 k_0}, \qquad s_j := s_{j-1}^{12} = 2^{16 k_0 \cdot 12^j} \quad (j \ge 1).$$
Note that $s_0 \ge 2^{256}$ and $12^j \ge j + 1$ for all $j \ge 0$, so $s_j \ge 2^{256(j+1)}$ and $s_j \ge s_0^{j+1} \ge 2^j s_0$ for all $j \ge 0$. In particular, for all integers $j \ge 0$:
$$\begin{aligned}
637(10^j + 1) &\le 1274 \cdot 16^j < 2^{11 + 4j} < 2^{128(j+1)} \le s_j^{1/2}, \\
3456 \cdot 10^j &< 4096 \cdot 16^j = 2^{12 + 4j} < 2^{128(j+1)} \le s_j^{1/2}, \\
2^j &< 2^{64(j+1)} \le s_j^{1/4}, \qquad 32 j < 2^{5 + j} < 2^{256(j+1)} \le s_j,
\end{aligned}$$
and for all $j \ge 1$, $4^j = 2^{2j} < 2^{256 j} \le s_{j-1}$. We also record two bounds relating $s_0$ and $\beta$:
- Since $k_0 \le \beta / 10^5$, $k_0 \ge 1$, and $\log 2 < 1$, we have $\log(2 s_0^{302}) = (1 + 4832 k_0)\log 2 < 4833 k_0 \le \frac{4833}{10^5}\beta < \frac{\beta}{10}$, so $2 s_0^2 e^{-\beta/10} \le s_0^{-300}$.
- Since $k_0 > \frac{\beta}{10^5} - 1 \ge \frac{\beta}{2 \times 10^5}$ (as $\beta \ge 2 \times 10^5$), the integer $n := 1600 k_0$ satisfies $n \ge 20$ and $n > \frac{\beta}{125}$. Using $2^m \ge m$ for all $m \ge 0$, we obtain $s_0^{100} = 2^n = 2^{10} \cdot 2^{n-10} \ge 1024(n - 10) \ge 512 n > 125 n > \beta$, so $s_0^{-100} < \frac{1}{\beta}$.

For each $j \ge 1$, define the integer sub-scales (all exact powers of $2$):
$$\lambda_j := s_{j-1}^{1/16} = 2^{k_0 \cdot 12^{j-1}} \ge 2^{16} = 65{,}536,$$
$$r_{j, \ell} := s_{j-1}^4 \lambda_j^\ell, \qquad R_{j, \ell} := s_{j-1}^8 \lambda_j^\ell \qquad (\ell \in \{0, 1, \dots, 13\}).$$
Note the elementary scale inequalities (valid for all $j \ge 1$):
- $\lambda_j \ge 65{,}536 > 200^2 = 40{,}000$, so $\lambda_j / 200 > \lambda_j^{1/2} = s_{j-1}^{1/32} \ge 256$ (and $\lambda_j > 200 > 100$);
- $s_{j-1} < r_{j, 0} = s_{j-1}^4 \le r_{j, 13} = s_{j-1}^{77/16} < s_{j-1}^5 < s_{j-1}^8 = R_{j, 0} \le R_{j, 13} = s_{j-1}^{141/16} < s_{j-1}^9$;
- $1000\, r_{j, 13} < R_{j, 0}$ and $1000\, R_{j, 13} < s_j$ (since $s_{j-1}^3 \ge 2^{768} > 1000$).

For any integer $s \ge 1$ and $(u, v) \in \mathbb{Z}^2$, write $Q_s(u, v) := ([u s, (u+1)s) \times [v s, (v+1)s)) \cap \mathbb{Z}^2_*$, and let $o(Q_s(u, v)) := (u s + \frac{1}{2}, v s + \frac{1}{2})$ be its lexicographically smallest plaquette. For $j \ge 0$, let $\mathcal{Q}_j := \{Q_{s_j}(u, v) : (u, v) \in \mathbb{Z}^2\}$; for $j \ge 1$, let $\mathcal{Q}'_j := \{Q_{r_{j, 0}}(u, v) : (u, v) \in \mathbb{Z}^2\}$. Since $s_{j-1} \mid r_{j, 0} \mid s_j$, the partition $\mathcal{Q}_{j-1}$ refines $\mathcal{Q}'_j$, which refines $\mathcal{Q}_j$. For $p \in \mathbb{Z}^2_*$ (or $Q \in \mathcal{Q}_{j-1}$), let $B_j(p)$ (or $B_j(Q)$) be the unique box in $\mathcal{Q}_j$ containing $p$ (or $Q$). For $B = Q_{s_j}(u, v) \in \mathcal{Q}_j$, define
$$3B := \big([(u-1)s_j, (u+2)s_j) \times [(v-1)s_j, (v+2)s_j)\big) \cap \mathbb{Z}^2_*.$$
Note that:
- $3B = \{p \in \mathbb{Z}^2_* : \operatorname{dist}_\infty(p, B) \le s_j\}$, $|3B| = 9 s_j^2$, $\operatorname{diam}_\infty(B) = s_j - 1$, $\operatorname{diam}_\infty(3B) = 3 s_j - 1$, and $3B \subseteq B_\infty^*(o(B), 2 s_j - 1)$;
- every edge in $E(3B)$ has both endpoints in $[(u-1)s_j, (u+2)s_j] \times [(v-1)s_j, (v+2)s_j]$; hence if $B = Q_{s_j}(u, v)$ and $B' = Q_{s_j}(u', v')$ satisfy $\|o(B) - o(B')\|_\infty \ge 4 s_j$ (equivalently $\max(|u - u'|, |v - v'|) \ge 4$), then $E(3B) \cap E(3B') = \emptyset$ (for instance, if $u' \ge u + 4$, then $(u' - 1)s_j \ge (u + 3)s_j > (u + 2)s_j$).

For $p \in \mathbb{Z}^2_*$, define the clearance
$$\delta(p) := \min\big(\|p - x\|_\infty,\; \|p - y\|_\infty,\; \operatorname{dist}_\infty(p, P_0^c)\big),$$
and for a nonempty finite set $S \subseteq \mathbb{Z}^2_*$ set $\delta(S) := \min_{p \in S} \delta(p)$. Clearly $\delta$ is $1$-Lipschitz with respect to $\|\cdot\|_\infty$, and $\delta(p) > 0 \iff p \in P_0$.

Set the top scale index
$$j_{\max} := \max\big(\{0\} \cup \{j \ge 1 : s_j \le 2^N / 64\}\big).$$
In particular, $s_{j_{\max} + 1} > 2^N / 64 > r / 1024$ (since $r < 16 \cdot 2^N$), so $r < 1024\, s_{j_{\max}}^{12}$. For each $j \in \{1, \dots, j_{\max}\}$, define the deterministic set of active detector boxes
$$\mathcal{A}_j := \big\{Q' \in \mathcal{Q}'_j : \delta(o(Q')) \ge 10 s_j\big\}.$$

### 6.2. The gauge-invariant unwrapping algorithm

Define the strictly odd rounding function $\operatorname{round}_{\mathrm{odd}} : \mathbb{R} \to \mathbb{Z}$ by
$$\operatorname{round}_{\mathrm{odd}}(s) := \begin{cases} \lfloor s + \tfrac{1}{2} \rfloor & \text{if } s > 0, \\ 0 & \text{if } s = 0, \\ -\lfloor -s + \tfrac{1}{2} \rfloor & \text{if } s < 0. \end{cases}$$
Then $\operatorname{round}_{\mathrm{odd}}$ is Borel measurable, $\operatorname{round}_{\mathrm{odd}}(-s) = -\operatorname{round}_{\mathrm{odd}}(s)$ and $|\operatorname{round}_{\mathrm{odd}}(s)| \le |s| + \frac{1}{2}$ for all $s \in \mathbb{R}$, and $\operatorname{round}_{\mathrm{odd}}(s) = n$ whenever $n \in \mathbb{Z}$ and $|s - n| < \frac{1}{2}$.

Given any $\alpha \in \mathbb{R}^{P_0}$ (which will be evaluated at $\alpha = \alpha(\omega) \in [-\pi, \pi)^{P_0}$), set $K^{(0)}_p(\alpha) := 0$ for all $p \in P_0$. Recursively for $j = 1, \dots, j_{\max}$, put $\tilde\alpha^{(j-1)}_p := \alpha_p + 2\pi K^{(j-1)}_p(\alpha)$ for $p \in P_0$, and perform three steps:

1. **Flagging.** For each $Q' \in \mathcal{A}_j$ and $\ell \in \{0, \dots, 12\}$, compute
   $$\Phi_{j, Q', \ell}(\alpha) := \frac{1}{2\pi} \sum_{p \in P_0} \varphi_{o(Q'),\, 200 r_{j, \ell},\, r_{j, \ell+1}}(p)\,\tilde\alpha^{(j-1)}_p,$$
   and let $F_j(\alpha) := \big\{o(Q') : Q' \in \mathcal{A}_j,\ \max_{0 \le \ell \le 12} |\Phi_{j, Q', \ell}(\alpha)| \ge \frac{1}{4}\big\} \subseteq P_0$.

2. **Clustering.** Apply Lemma 5.2 to the finite set $X = F_j(\alpha)$ with radii $\rho_\ell = R_{j, \ell}$ ($0 \le \ell \le 13$), obtaining the family $\mathcal{S}_j(\alpha) := \mathcal{S}(F_j(\alpha))$ of inclusion-maximal admissible components and, for each $\mathcal{C} \in \mathcal{S}_j(\alpha)$, its largest admissible step $\ell(\mathcal{C}) \in \{0, \dots, 12\}$. Set $p_{\mathcal{C}} := \min_{\mathrm{lex}} \mathcal{C}$ (lexicographically smallest point of $\mathcal{C}$), and define
   $$B_{\mathcal{C}} := B_\infty^*(p_{\mathcal{C}}, 200 R_{j, \ell(\mathcal{C})}), \qquad V_{\mathcal{C}} := B_\infty^*(p_{\mathcal{C}}, R_{j, \ell(\mathcal{C}) + 1}).$$

3. **Neutralization.** For each $\mathcal{C} \in \mathcal{S}_j(\alpha)$, compute
   $$\Psi_{j, \mathcal{C}}(\alpha) := \frac{1}{2\pi} \sum_{p \in P_0} \varphi_{p_{\mathcal{C}},\, 200 R_{j, \ell(\mathcal{C})},\, R_{j, \ell(\mathcal{C})+1}}(p)\,\tilde\alpha^{(j-1)}_p, \qquad k_{j, \mathcal{C}}(\alpha) := -\operatorname{round}_{\mathrm{odd}}\big(\Psi_{j, \mathcal{C}}(\alpha)\big) \in \mathbb{Z},$$
   and set
   $$K^{(j)}_p(\alpha) := K^{(j-1)}_p(\alpha) + \sum_{\mathcal{C} \in \mathcal{S}_j(\alpha)} k_{j, \mathcal{C}}(\alpha)\,\mathbf{1}_{p = p_{\mathcal{C}}} \qquad (p \in P_0).$$

Finally, set $K(\alpha) := K^{(j_{\max})}(\alpha)$.

In what follows, we identify a disorder configuration on $\Lambda_0$ with the vector $\omega = (\omega_e)_{e \in E^+(\Lambda_0)} \in [-\pi, \pi]^{E^+(\Lambda_0)}$ (obtained from $\omega \in [-\pi, \pi)^{\vec E_0(\Lambda)}$ via $\omega_{ba} = -\omega_{ab}$). Because $\rho_\beta$ is even and $\mathbb{P}_\beta(\omega_e = \pm \pi) = 0$, the coordinates $(\omega_e)_{e \in E^+(\Lambda_0)}$ are independent with density $\rho_\beta$ on $[-\pi, \pi]$, and the law of $\omega$ is invariant under $\omega \mapsto -\omega$. Define the regular set
$$\Omega_{\mathrm{reg}} := \big\{\omega \in (-\pi, \pi)^{E^+(\Lambda_0)} : (d\omega)_p \notin \pi + 2\pi\mathbb{Z} \text{ for all } p \in P_0\big\}.$$
Since $[-\pi, \pi]^{E^+(\Lambda_0)} \setminus \Omega_{\mathrm{reg}}$ is contained in a finite union of affine hyperplanes in $\mathbb{R}^{E^+(\Lambda_0)}$, we have $\mathbb{P}_\beta(\Omega_{\mathrm{reg}}) = 1$, and $\Omega_{\mathrm{reg}} = -\Omega_{\mathrm{reg}}$. For every $\omega \in \Omega_{\mathrm{reg}}$ and $p \in P_0$, we have $\alpha_p(-\omega) = -\alpha_p(\omega)$ and $K_p^{\mathrm{true}}(-\omega) = -K_p^{\mathrm{true}}(\omega)$ (since $(s + \pi)/(2\pi) \notin \mathbb{Z}$ implies $\lfloor (-s + \pi)/(2\pi) \rfloor = \lfloor 1 - (s + \pi)/(2\pi) \rfloor = -\lfloor (s + \pi)/(2\pi) \rfloor$). Also, for every $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$, $|(d\omega)_p| \le 4\pi$, so $\frac{(d\omega)_p + \pi}{2\pi} \in [-\frac{3}{2}, \frac{5}{2}]$ and hence $|K_p^{\mathrm{true}}(\omega)| \le 2$.

Set $\varrho_0 := 0$ and $\varrho_j := 6 R_{j, 13}$ for $j \ge 1$ (note $\varrho_j < s_j$ for all $j \ge 0$).

**Lemma 6.1 (Basic properties of $K^{(j)}$).** *For every $j \in \{0, \dots, j_{\max}\}$:*
1. *$K^{(j)} : \mathbb{R}^{P_0} \to \mathbb{Z}^{P_0}$ is Borel measurable and strictly odd: $K^{(j)}(-\alpha) = -K^{(j)}(\alpha)$ for all $\alpha \in \mathbb{R}^{P_0}$. Moreover, for $j \ge 1$, $F_j(-\alpha) = F_j(\alpha)$, $\mathcal{S}_j(-\alpha) = \mathcal{S}_j(\alpha)$, and $k_{j, \mathcal{C}}(-\alpha) = -k_{j, \mathcal{C}}(\alpha)$ for every $\mathcal{C} \in \mathcal{S}_j(\alpha)$.*
2. *For $j \ge 1$, every $Q' \in \mathcal{A}_j$ satisfies $B_\infty^*(o(Q'), R_{j, 13}) \subseteq \{p \in P_0 : \delta(p) \ge 9 s_j\} \subseteq P_0$, and the boxes $\{V_{\mathcal{C}} : \mathcal{C} \in \mathcal{S}_j(\alpha)\}$ (hence also $\{B_{\mathcal{C}}\}$) are pairwise disjoint subsets of $P_0$.*
3. *(Locality.) For every $p \in P_0$, $K^{(j)}_p(\alpha(\omega))$ depends only on $\omega|_{E(B_\infty^*(p, \varrho_j) \cap P_0)}$. For $j \ge 1$ and every $Q'_0 \in \mathcal{A}_j$ with $p = o(Q'_0)$, whether $p = p_{\mathcal{C}}$ for some $\mathcal{C} \in \mathcal{S}_j(\alpha(\omega))$, together with $\ell(\mathcal{C})$ and $k_{j, \mathcal{C}}(\alpha(\omega))$ when this holds, depends only on $\omega|_{E(B_\infty^*(p, 6 R_{j, 13}))}$.*
4. *($\ell^1$ bound.) For every $\alpha \in [-\pi, \pi]^{P_0}$ and every $B \in \mathcal{Q}_j$, $\sum_{p \in B \cap P_0} |K^{(j)}_p(\alpha)| \le (10^j - 1) s_j^2$. Moreover, for $j \ge 1$, $\sum_{\mathcal{C} \in \mathcal{S}_j(\alpha) : p_{\mathcal{C}} \in B} |k_{j, \mathcal{C}}(\alpha)| \le 9 \cdot 10^{j-1} s_j^2$.*

*Proof.* All four assertions are proved by induction on $j$. For $j = 0$, $K^{(0)} \equiv 0$, so (1), (3), and (4) are trivial. Let $j \ge 1$ and assume the lemma for $j - 1$.

For (1), $\tilde\alpha^{(j-1)}$ is Borel and odd in $\alpha$, so each $\Phi_{j, Q', \ell}$ is Borel and odd. Thus $F_j(-\alpha) = F_j(\alpha)$, and the map $\alpha \mapsto F_j(\alpha)$ into the finite power set of $\{o(Q') : Q' \in \mathcal{A}_j\}$ is Borel. On each fiber $\{F_j(\alpha) = F\}$, the collection $\mathcal{S}_j$, the steps $\ell(\mathcal{C})$, and the points $p_{\mathcal{C}}$ are fixed, while each $\Psi_{j, \mathcal{C}}$ is Borel and odd; hence $k_{j, \mathcal{C}}$ and $K^{(j)}$ are Borel and odd (since $\operatorname{round}_{\mathrm{odd}}$ is Borel and odd).

For (2), if $Q' \in \mathcal{A}_j$ and $p \in B_\infty^*(o(Q'), R_{j, 13})$, then $\delta(p) \ge 10 s_j - R_{j, 13} > 9 s_j > 0$, so $p \in P_0$. For distinct $\mathcal{C}_1, \mathcal{C}_2 \in \mathcal{S}_j(\alpha)$ with $\ell_1 := \ell(\mathcal{C}_1) \le \ell(\mathcal{C}_2) =: \ell_2$, Lemma 5.2(1) gives $\|p_{\mathcal{C}_1} - p_{\mathcal{C}_2}\|_\infty > 4 R_{j, \ell_2 + 1} > R_{j, \ell_1 + 1} + R_{j, \ell_2 + 1}$, so $V_{\mathcal{C}_1} \cap V_{\mathcal{C}_2} = \emptyset$. Also $B_{\mathcal{C}} \subseteq V_{\mathcal{C}}$ since $200 R_{j, \ell} < R_{j, \ell + 1}$.

For (3), for any $Q' \in \mathcal{A}_j$, whether $o(Q') \in F_j(\alpha(\omega))$ depends on $\alpha_q(\omega)$ and $K^{(j-1)}_q(\alpha(\omega))$ for $q \in B_\infty^*(o(Q'), r_{j, 13})$, hence by the induction hypothesis on $\omega|_{E(B_\infty^*(o(Q'), r_{j, 13} + \varrho_{j-1}) \cap P_0)}$. For $Q'_0 \in \mathcal{A}_j$ with $p = o(Q'_0)$, note that $B_\infty^*(p, 6 R_{j, 13}) \subseteq P_0$ (as $\delta(p) \ge 10 s_j > 6 R_{j, 13}$). By Lemma 5.2(2), whether $p$ lies in some $\mathcal{C} \in \mathcal{S}_j$, and if so $\mathcal{C}$ (hence whether $p = \min_{\mathrm{lex}} \mathcal{C}$) and $\ell(\mathcal{C})$, depends only on $F_j \cap B_\infty(p, 5 R_{j, 13})$, hence on edges of plaquettes within distance $5 R_{j, 13} + r_{j, 13} + \varrho_{j-1} \le 5 R_{j, 13} + r_{j, 13} + s_{j-1} < 6 R_{j, 13}$ of $p$. When $p = p_{\mathcal{C}}$, $\Psi_{j, \mathcal{C}}$ uses $\tilde\alpha^{(j-1)}_q$ for $q \in B_\infty^*(p, R_{j, 13})$, hence edges of plaquettes within distance $R_{j, 13} + \varrho_{j-1} < 6 R_{j, 13}$ of $p$. Since $K^{(j)}_p - K^{(j-1)}_p = 0$ unless $p = o(Q'_0)$ for some $Q'_0 \in \mathcal{A}_j$, and $\varrho_{j-1} < 6 R_{j, 13}$, the locality of $K^{(j)}_p$ follows.

For (4), let $\alpha \in [-\pi, \pi]^{P_0}$ and $B \in \mathcal{Q}_j$. For each $\mathcal{C} \in \mathcal{S}_j(\alpha)$ with $p_{\mathcal{C}} \in B$, we have $V_{\mathcal{C}} \subseteq 3B \cap P_0$ (since $R_{j, 13} < s_j$), $|V_{\mathcal{C}}| \ge 1$, and
$$|k_{j, \mathcal{C}}(\alpha)| \le |\Psi_{j, \mathcal{C}}(\alpha)| + \frac{1}{2} \le \frac{1}{2}|V_{\mathcal{C}}| + \sum_{p \in V_{\mathcal{C}}} |K^{(j-1)}_p(\alpha)| + \frac{1}{2} \le |V_{\mathcal{C}}| + \sum_{p \in V_{\mathcal{C}}} |K^{(j-1)}_p(\alpha)|.$$
Since the sets $V_{\mathcal{C}}$ are pairwise disjoint and $3B$ is the disjoint union of $9(s_j / s_{j-1})^2$ boxes of $\mathcal{Q}_{j-1}$, summing over $\mathcal{C}$ with $p_{\mathcal{C}} \in B$ and applying the induction hypothesis yields
$$\sum_{\mathcal{C} \in \mathcal{S}_j(\alpha) : p_{\mathcal{C}} \in B} |k_{j, \mathcal{C}}(\alpha)| \le |3B| + \sum_{p \in 3B \cap P_0} |K^{(j-1)}_p(\alpha)| \le 9 s_j^2 + 9 s_j^2 (10^{j-1} - 1) = 9 \cdot 10^{j-1} s_j^2.$$
Adding $\sum_{p \in B \cap P_0} |K^{(j-1)}_p(\alpha)| \le (10^{j-1} - 1) s_j^2$ gives $\sum_{p \in B \cap P_0} |K^{(j)}_p(\alpha)| \le (10^j - 1) s_j^2$. $\square$

### 6.3. True-gauge decomposition into neutral dipoles and residuals

We now decompose $\Delta^{(j)}(\omega) := K^{(j)}(\alpha(\omega)) - K^{\mathrm{true}}(\omega) \in \mathbb{Z}^{P_0}$ for $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$. (This decomposition is used solely in the analysis; $K(\alpha)$ itself depends only on $\alpha$.)

Define deterministic families of boxes:
- $\mathcal{U}_0 := \mathcal{U}_0^{\mathrm{int}} := \{Q \in \mathcal{Q}_0 : Q \cap P_0 \ne \emptyset\}$;
- for $1 \le j \le j_{\max}$, $\mathcal{U}_j := \{B \in \mathcal{Q}_j : \delta(B) \ge 8 s_j\}$ and $\mathcal{U}_j^{\mathrm{int}} := \{B \in \mathcal{U}_j : \delta(B) \ge 11 s_j\}$;
- for $1 \le j \le j_{\max}$, $\mathcal{U}_{j-1}^{\mathrm{pass}} := \{Q \in \mathcal{U}_{j-1} : B_j(Q) \in \mathcal{U}_j\}$ and $\mathcal{U}_{j-1}^{\mathrm{frz}} := \mathcal{U}_{j-1} \setminus \mathcal{U}_{j-1}^{\mathrm{pass}}$;
- $\mathcal{U}_{j_{\max}}^{\mathrm{frz}} := \mathcal{U}_{j_{\max}}$.

Note that for $1 \le j \le j_{\max}$ and any $B \in \mathcal{U}_j$, every $p \in 3B$ has $\delta(p) \ge 8 s_j - s_j = 7 s_j > 0$, so $3B \subseteq P_0$; moreover, every $Q \in \mathcal{Q}_{j-1}$ with $Q \subseteq 3B$ satisfies $\delta(Q) \ge 7 s_j > 11 s_{j-1}$ (since $s_j = s_{j-1}^{12} > 2 s_{j-1}$), hence $Q \in \mathcal{U}_{j-1}^{\mathrm{int}}$ (including at $j = 1$, where $Q \subseteq P_0$). In particular, $\mathcal{U}_{j-1}^{\mathrm{pass}} = \{Q \in \mathcal{Q}_{j-1} : B_j(Q) \in \mathcal{U}_j\}$. Also, for every $Q' \in \mathcal{A}_j$, $\delta(o(Q')) \ge 10 s_j$ implies $\delta(B_j(o(Q'))) \ge 10 s_j - s_j = 9 s_j > 8 s_j$, so $B_j(p_{\mathcal{C}}) \in \mathcal{U}_j$ for every $\mathcal{C} \in \mathcal{S}_j(\alpha(\omega))$.

At $j = 0$, define $\eta^{(0)}_Q : P_0 \to \mathbb{Z}$ for $Q \in \mathcal{U}_0$ by $\eta^{(0)}_Q(p) := -K_p^{\mathrm{true}}(\omega)\,\mathbf{1}_{p \in Q \cap P_0}$.

Recursively for $j = 1, \dots, j_{\max}$, initialize $\rho^{(j)}_B \equiv 0$ and $\eta^{(j)}_B \equiv 0$ on $P_0$ for all $B \in \mathcal{U}_j$, and proceed as follows (writing $\mathcal{S}_j = \mathcal{S}_j(\alpha(\omega))$ and $k_{j, \mathcal{C}} = k_{j, \mathcal{C}}(\alpha(\omega))$):
1. Set $\mathcal{W}_j := \{Q \in \mathcal{U}_{j-1}^{\mathrm{pass}} : \eta^{(j-1)}_Q \not\equiv 0\}$. Form the graph $H_j$ on $\mathcal{W}_j$ joining distinct $Q, Q_1 \in \mathcal{W}_j$ whenever $\|o(Q) - o(Q_1)\|_\infty \le 4 r_{j, 13}$. Call a connected component $\mathcal{G}$ of $H_j$ **small** if $\operatorname{diam}_\infty(\{o(Q) : Q \in \mathcal{G}\}) \le 100 r_{j, 13}$, and **large** otherwise. For each component $\mathcal{G}$, set $o(\mathcal{G}) := \min_{\mathrm{lex}} \{o(Q) : Q \in \mathcal{G}\}$, $\eta_{\mathcal{G}} := \sum_{Q \in \mathcal{G}} \eta^{(j-1)}_Q$, and $\operatorname{ch}(\mathcal{G}) := \sum_{p \in P_0} \eta_{\mathcal{G}}(p) \in \mathbb{Z}$.
2. For each $\mathcal{C} \in \mathcal{S}_j$, define
   $$\gamma_{\mathcal{C}} := k_{j, \mathcal{C}}\,\mathbf{1}_{\{p_{\mathcal{C}}\}} + \sum_{\substack{\mathcal{G} \text{ small} \\ o(\mathcal{G}) \in B_{\mathcal{C}}}} \eta_{\mathcal{G}}.$$
   If $\sum_{p \in P_0} \gamma_{\mathcal{C}}(p) = 0$, add $\gamma_{\mathcal{C}}$ to $\rho^{(j)}_{B_j(p_{\mathcal{C}})}$. Otherwise, for each $p \in P_0$ with $\gamma_{\mathcal{C}}(p) \ne 0$, add $\gamma_{\mathcal{C}}(p)\,\mathbf{1}_{\{p\}}$ to $\eta^{(j)}_{B_j(p)}$ (note $B_j(p) \in \mathcal{U}_j$ because either $p = p_{\mathcal{C}}$ or $p \in Q$ for some $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}$).
3. For each small component $\mathcal{G}$ with $o(\mathcal{G}) \notin \bigcup_{\mathcal{C} \in \mathcal{S}_j} B_{\mathcal{C}}$: if $\operatorname{ch}(\mathcal{G}) = 0$, add $\eta_{\mathcal{G}}$ to $\rho^{(j)}_{B_j(o(\mathcal{G}))}$; otherwise, for each $Q \in \mathcal{G}$, add $\eta^{(j-1)}_Q$ to $\eta^{(j)}_{B_j(Q)}$.
4. For each large component $\mathcal{G}$: for each $Q \in \mathcal{G}$, add $\eta^{(j-1)}_Q$ to $\eta^{(j)}_{B_j(Q)}$.

**Lemma 6.2 (Deterministic properties of the decomposition).** *For every $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$ and every $j \in \{0, \dots, j_{\max}\}$:*
1. *(Exactness.) On $P_0$,*
   $$\Delta^{(j)} = \sum_{q=1}^{j} \sum_{B \in \mathcal{U}_q} \rho^{(q)}_B + \sum_{q=0}^{j-1} \sum_{Q \in \mathcal{U}_q^{\mathrm{frz}}} \eta^{(q)}_Q + \sum_{B \in \mathcal{U}_j} \eta^{(j)}_B.$$
2. *(Support and neutrality.) Each $\eta^{(j)}_B$ ($B \in \mathcal{U}_j$) is integer-valued and supported in $B \cap P_0$. For $j \ge 1$, each $\rho^{(j)}_B$ ($B \in \mathcal{U}_j$) is integer-valued, supported in $3B \subseteq P_0$, and satisfies $\sum_{p \in P_0} \rho^{(j)}_B(p) = 0$.*
3. *($\ell^1$ bounds.) $\|\eta^{(j)}_B\|_1 \le (10^j + 1) s_j^2$ for all $B \in \mathcal{U}_j$, and (for $j \ge 1$) $\|\rho^{(j)}_B\|_1 \le 3 \cdot 10^j s_j^2$ for all $B \in \mathcal{U}_j$.*
4. *(Locality and measurability.) For every $B \in \mathcal{U}_j$, $\eta^{(j)}_B$ (and $\rho^{(j)}_B$ if $j \ge 1$) is Borel measurable in $\omega$ and depends only on $\omega|_{E(3B \cap P_0)}$.*
5. *(Oddness.) For every $\omega \in \Omega_{\mathrm{reg}}$ and $B \in \mathcal{U}_j$, $\eta^{(j)}_B(-\omega) = -\eta^{(j)}_B(\omega)$, and (for $j \ge 1$) $\rho^{(j)}_B(-\omega) = -\rho^{(j)}_B(\omega)$. In particular, $\mathbb{E}_\beta[\rho^{(j)}_B(p)] = 0$ for all $p \in P_0$.*
6. *(No frozen charges at clearance $\ge 9 s_j$.) For $j \ge 1$ and every $p \in P_0$ with $\delta(p) \ge 9 s_j$, we have $\eta^{(q)}_Q(p) = 0$ for all $0 \le q \le j - 1$ and all $Q \in \mathcal{U}_q^{\mathrm{frz}}$.*
7. *(Dipole trigger.) For $j \ge 1$ and $B \in \mathcal{U}_j$, if $\rho^{(j)}_B \not\equiv 0$, then there exists $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}$ with $Q \subseteq 3B$ and $\eta^{(j-1)}_Q \not\equiv 0$.*

*Proof.* We induct on $j$ for (1)–(5). At $j = 0$, $\Delta^{(0)} = -K^{\mathrm{true}} = \sum_{Q \in \mathcal{U}_0} \eta^{(0)}_Q$, $\operatorname{supp}(\eta^{(0)}_Q) \subseteq Q \cap P_0$, $\|\eta^{(0)}_Q\|_1 \le 2 s_0^2 = (10^0 + 1) s_0^2$, $\eta^{(0)}_Q$ is Borel and depends only on $\omega|_{E(Q \cap P_0)}$ (with $E(Q \cap P_0) \subseteq E(3Q \cap P_0)$), and $\eta^{(0)}_Q(-\omega) = -\eta^{(0)}_Q(\omega)$ on $\Omega_{\mathrm{reg}}$.

Let $j \ge 1$ and assume (1)–(5) for $j - 1$.

For (1), since the boxes $\{B_{\mathcal{C}} : \mathcal{C} \in \mathcal{S}_j\}$ are pairwise disjoint (Lemma 6.1(2)), each small component $\mathcal{G}$ has $o(\mathcal{G})$ in at most one $B_{\mathcal{C}}$. Hence every $k_{j, \mathcal{C}} \mathbf{1}_{\{p_{\mathcal{C}}\}}$ ($\mathcal{C} \in \mathcal{S}_j$) and every $\eta^{(j-1)}_Q$ ($Q \in \mathcal{W}_j$) is accounted for once and only once in Steps 2–4, giving
$$\sum_{B \in \mathcal{U}_j} \big(\rho^{(j)}_B + \eta^{(j)}_B\big) = \sum_{Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}} \eta^{(j-1)}_Q + \sum_{\mathcal{C} \in \mathcal{S}_j} k_{j, \mathcal{C}}\,\mathbf{1}_{\{p_{\mathcal{C}}\}}.$$
Since $\Delta^{(j)} - \Delta^{(j-1)} = \sum_{\mathcal{C} \in \mathcal{S}_j} k_{j, \mathcal{C}}\,\mathbf{1}_{\{p_{\mathcal{C}}\}}$ and $\mathcal{U}_{j-1} = \mathcal{U}_{j-1}^{\mathrm{frz}} \sqcup \mathcal{U}_{j-1}^{\mathrm{pass}}$, (1) follows from the induction hypothesis.

For (2), $\operatorname{supp}(\eta^{(j)}_B) \subseteq B \subseteq P_0$ and neutrality of $\rho^{(j)}_B$ hold by construction. For any small $\mathcal{G}$ and any $p \in Q \in \mathcal{G}$, $\|p - o(\mathcal{G})\|_\infty \le (s_{j-1} - 1) + 100 r_{j, 13} < 101 r_{j, 13}$. If $\gamma_{\mathcal{C}}$ is added to $\rho^{(j)}_B$, then $p_{\mathcal{C}} \in B$, so every $p \in \operatorname{supp}(\gamma_{\mathcal{C}})$ satisfies $\|p - p_{\mathcal{C}}\|_\infty \le 200 R_{j, 12} + 101 r_{j, 13} < R_{j, 13} < s_j$, hence $p \in 3B$. If $\eta_{\mathcal{G}}$ is added to $\rho^{(j)}_B$ in Step 3, then $o(\mathcal{G}) \in B$, so every $p \in \operatorname{supp}(\eta_{\mathcal{G}})$ satisfies $\operatorname{dist}_\infty(p, B) < 101 r_{j, 13} < s_j$, hence $p \in 3B$.

For (3), in Steps 2–4 each $k_{j, \mathcal{C}} \mathbf{1}_{\{p_{\mathcal{C}}\}}$ and each $\eta^{(j-1)}_Q$ contributes at most once. Using Lemma 6.1(4) and the induction hypothesis,
$$\|\eta^{(j)}_B\|_1 \le \sum_{\mathcal{C} \in \mathcal{S}_j : p_{\mathcal{C}} \in B} |k_{j, \mathcal{C}}| + \sum_{Q \in \mathcal{U}_{j-1}^{\mathrm{pass}} : Q \subseteq B} \|\eta^{(j-1)}_Q\|_1 \le 9 \cdot 10^{j-1} s_j^2 + (10^{j-1} + 1) s_j^2 = (10^j + 1) s_j^2.$$
Similarly, every $Q \in \mathcal{W}_j$ contributing to $\rho^{(j)}_B$ satisfies $Q \subseteq 3B$ (by the distance bound in (2)), so
$$\|\rho^{(j)}_B\|_1 \le \sum_{\mathcal{C} \in \mathcal{S}_j : p_{\mathcal{C}} \in B} |k_{j, \mathcal{C}}| + \sum_{Q \in \mathcal{U}_{j-1}^{\mathrm{pass}} : Q \subseteq 3B} \|\eta^{(j-1)}_Q\|_1 \le 9 \cdot 10^{j-1} s_j^2 + 9(10^{j-1} + 1) s_j^2 \le 3 \cdot 10^j s_j^2,$$
since $18 \cdot 10^{j-1} + 9 \le 27 \cdot 10^{j-1} < 30 \cdot 10^{j-1}$.

For (4), Borel measurability holds because $\mathcal{U}_{j-1}^{\mathrm{pass}}$ and $\mathcal{A}_j$ are finite, so $\mathcal{W}_j$, its $H_j$-components, $\mathcal{S}_j$, and the zero-sum indicators partition the space into finitely many Borel sets on each of which $\rho^{(j)}_B$ and $\eta^{(j)}_B$ are finite sums of Borel functions. For locality, fix $B \in \mathcal{U}_j$ (so $3B \subseteq P_0$) and suppose $\omega, \omega'$ agree on $E(3B)$.
- For every $Q'_0 \in \mathcal{A}_j$ with $\operatorname{dist}_\infty(o(Q'_0), B) \le 2 R_{j, 13}$, we have $B_\infty^*(o(Q'_0), 6 R_{j, 13}) \subseteq 3B$ (since $8 R_{j, 13} < s_j$). By Lemma 6.1(3), $\omega$ and $\omega'$ agree on whether $o(Q'_0) = p_{\mathcal{C}}$ for some $\mathcal{C} \in \mathcal{S}_j$, and if so on $\ell(\mathcal{C})$ (hence $B_{\mathcal{C}}$) and $k_{j, \mathcal{C}}$.
- For every $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}$ with $\operatorname{dist}_\infty(o(Q), B) \le 3 R_{j, 13}$, consider $H(Q) := \{Q_1 \in \mathcal{W}_j : \|o(Q_1) - o(Q)\|_\infty \le 100 r_{j, 13}\}$. When $Q \in \mathcal{W}_j$, the $H_j$-component of $Q$ is small iff the $H_j$-component $\mathcal{G}'$ of $Q$ inside $H(Q)$ has $\operatorname{diam}_\infty(\{o(Q_1) : Q_1 \in \mathcal{G}'\}) \le 100 r_{j, 13}$ and no $Q_2 \in \mathcal{W}_j \setminus H(Q)$ satisfies $\min_{Q_1 \in \mathcal{G}'} \|o(Q_2) - o(Q_1)\|_\infty \le 4 r_{j, 13}$ (in which case $\mathcal{G}'$ is the full $H_j$-component of $Q$). Any such $Q_2$ (as well as every $Q_1 \in H(Q)$) satisfies $\|o(Q_2) - o(Q)\|_\infty \le 104 r_{j, 13}$, so $3 Q_2 \subseteq B_\infty^*(o(Q), 104 r_{j, 13} + 2 s_{j-1}) \subseteq 3B$ (since $3 R_{j, 13} + 104 r_{j, 13} + 2 s_{j-1} < 4 R_{j, 13} < s_j$). By the induction hypothesis, $\omega$ and $\omega'$ agree on $\eta^{(j-1)}_Q$, whether $Q \in \mathcal{W}_j$, whether its $H_j$-component $\mathcal{G}$ is small, and (if small) on $\mathcal{G}$, $o(\mathcal{G})$, and $\eta_{\mathcal{G}}$.
- Any $\mathcal{C} \in \mathcal{S}_j$ that has $p_{\mathcal{C}} \in B$, or $\operatorname{supp}(\gamma_{\mathcal{C}}) \cap B \ne \emptyset$, or $o(\mathcal{G}) \in B_{\mathcal{C}}$ for some small $\mathcal{G}$ containing a box $Q \subseteq B$, satisfies $\operatorname{dist}_\infty(p_{\mathcal{C}}, B) \le 200 R_{j, 12} + 101 r_{j, 13} < R_{j, 13} \le 2 R_{j, 13}$. Moreover, for any such $\mathcal{C}$, every small $\mathcal{G}'$ with $o(\mathcal{G}') \in B_{\mathcal{C}}$ satisfies $\operatorname{dist}_\infty(o(\mathcal{G}'), B) \le R_{j, 13} + 200 R_{j, 12} < 2 R_{j, 13} \le 3 R_{j, 13}$.

Thus $\omega$ and $\omega'$ agree on every cluster $\mathcal{C}$ (and its $\gamma_{\mathcal{C}}$) and every component $\mathcal{G}$ entering $\rho^{(j)}_B$ and $\eta^{(j)}_B$, so $\rho^{(j)}_B(\omega) = \rho^{(j)}_B(\omega')$ and $\eta^{(j)}_B(\omega) = \eta^{(j)}_B(\omega')$.

For (5), on $\Omega_{\mathrm{reg}}$, $\eta^{(j-1)}_Q(-\omega) = -\eta^{(j-1)}_Q(\omega)$ and $\alpha(-\omega) = -\alpha(\omega)$. By Lemma 6.1(1), $\mathcal{W}_j$, the $H_j$-components, $\mathcal{S}_j$, $B_{\mathcal{C}}$, and $p_{\mathcal{C}}$ are all unchanged under $\omega \mapsto -\omega$, while $k_{j, \mathcal{C}}$, $\eta_{\mathcal{G}}$, and $\gamma_{\mathcal{C}}$ negate; hence the zero-sum conditions $\sum_p \gamma_{\mathcal{C}}(p) = 0$ and $\operatorname{ch}(\mathcal{G}) = 0$ are unchanged, so $\rho^{(j)}_B$ and $\eta^{(j)}_B$ negate. Since $\rho^{(j)}_B$ is bounded, $\mathbb{P}_\beta(\Omega_{\mathrm{reg}}) = 1$, and $\omega \mapsto -\omega$ preserves $\mathbb{P}_\beta$, we get $\mathbb{E}_\beta[\rho^{(j)}_B(p)] = 0$.

For (6), if $0 \le q \le j - 1$ and $Q \in \mathcal{U}_q^{\mathrm{frz}}$, then $B_{q+1}(Q) \notin \mathcal{U}_{q+1}$, so $\delta(B_{q+1}(Q)) < 8 s_{q+1}$. Because $\operatorname{diam}_\infty(B_{q+1}(Q)) = s_{q+1} - 1 < s_{q+1}$ and $\delta$ is $1$-Lipschitz, every $p \in Q \subseteq B_{q+1}(Q)$ satisfies $\delta(p) < 9 s_{q+1} \le 9 s_j$.

For (7), suppose no $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}$ with $Q \subseteq 3B$ satisfies $\eta^{(j-1)}_Q \not\equiv 0$. Then no small $\mathcal{G}$ has $o(\mathcal{G}) \in 3B$ (as the box $Q \in \mathcal{G}$ with $o(Q) = o(\mathcal{G})$ would lie in $3B$ and belong to $\mathcal{W}_j$). Thus Step 3 adds nothing to $\rho^{(j)}_B$, and for every $\mathcal{C} \in \mathcal{S}_j$ with $p_{\mathcal{C}} \in B$ (so $B_{\mathcal{C}} \subseteq 3B$), we have $\gamma_{\mathcal{C}} = k_{j, \mathcal{C}} \mathbf{1}_{\{p_{\mathcal{C}}\}}$; if $\sum_p \gamma_{\mathcal{C}}(p) = 0$ then $k_{j, \mathcal{C}} = 0$ and $\gamma_{\mathcal{C}} \equiv 0$, while if $k_{j, \mathcal{C}} \ne 0$ it goes into $\eta^{(j)}_B$, not $\rho^{(j)}_B$. Hence $\rho^{(j)}_B \equiv 0$. $\square$

### 6.4. Deterministic neutralization on a good box

For $1 \le j \le j_{\max}$ and any function $\varphi : \mathbb{Z}^2_* \to \mathbb{R}$ vanishing outside $\{p \in P_0 : \delta(p) \ge 9 s_j\}$, define the noise and dipole-interference functionals
$$\mathcal{N}_\varphi(\omega) := \frac{1}{2\pi} \sum_{e \in E^+(\Lambda_0)} (d^*\varphi)_e\,\omega_e, \qquad \mathcal{I}_{j, \varphi}(\omega) := \sum_{q=1}^{j-1} \sum_{B' \in \mathcal{U}_q} \sum_{p \in P_0} \varphi(p)\,\rho^{(q)}_{B'}(p)$$
(with $\mathcal{I}_{1, \varphi} \equiv 0$). Since $\tilde\alpha^{(j-1)} = d\omega + 2\pi \Delta^{(j-1)}$, Lemmas 4.1(1), 6.2(1), and 6.2(6) yield the exact identity
$$\frac{1}{2\pi} \sum_{p \in P_0} \varphi(p)\,\tilde\alpha^{(j-1)}_p = \mathcal{N}_\varphi(\omega) + \mathcal{I}_{j, \varphi}(\omega) + \sum_{Q \in \mathcal{W}_j} \langle \varphi, \eta^{(j-1)}_Q \rangle, \tag{6.1}$$
where $\langle \varphi, \eta \rangle := \sum_{p \in P_0} \varphi(p)\,\eta(p)$. By Lemma 6.1(2), (6.1) applies to every cutoff $\varphi_{o(Q'), 200 r_{j, \ell}, r_{j, \ell+1}}$ and $\varphi_{o(Q'), 200 R_{j, \ell}, R_{j, \ell+1}}$ with $Q' \in \mathcal{A}_j$ and $\ell \in \{0, \dots, 12\}$.

For $1 \le j \le j_{\max}$ and $B \in \mathcal{U}_j^{\mathrm{int}}$, set
$$\widetilde{\mathcal{Q}}(B) := \{Q \in \mathcal{Q}_{j-1} : \operatorname{dist}_\infty(o(Q), B) \le 30 R_{j, 13}\}, \qquad \widetilde{\mathcal{A}}(B) := \{Q' \in \mathcal{Q}'_j : \operatorname{dist}_\infty(o(Q'), B) \le 25 R_{j, 13}\}.$$
Since $\delta(B) \ge 11 s_j$ and $30 R_{j, 13} < s_j / 10$, every $Q \in \widetilde{\mathcal{Q}}(B)$ satisfies $Q \subseteq 3B$ and $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}} \cap \mathcal{U}_{j-1}^{\mathrm{int}}$ (as $\delta(B_j(Q)) \ge 11 s_j - 30 R_{j, 13} - s_j > 9 s_j > 8 s_j$), and every $Q' \in \widetilde{\mathcal{A}}(B)$ satisfies $Q' \subseteq 3B$ and $\delta(o(Q')) \ge 11 s_j - 25 R_{j, 13} > 10 s_j$, so $\widetilde{\mathcal{A}}(B) \subseteq \mathcal{A}_j$. Consider the three events:
- **(G1)** $\mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)$ contains no $14$ boxes $Q_1, \dots, Q_{14}$ satisfying $\|o(Q_a) - o(Q_b)\|_\infty \ge 4 s_{j-1}$ for all $1 \le a < b \le 14$.
- **(G2)** For every $Q' \in \widetilde{\mathcal{A}}(B)$ and every $\ell \in \{0, \dots, 12\}$, the cutoff $\varphi = \varphi_{o(Q'), 200 r_{j, \ell}, r_{j, \ell+1}}$ satisfies $|\mathcal{N}_\varphi| < \frac{1}{16}$ and $|\mathcal{I}_{j, \varphi}| < \frac{1}{16}$.
- **(G3)** For every $Q' \in \widetilde{\mathcal{A}}(B)$ and every $\ell \in \{0, \dots, 12\}$, the cutoff $\psi = \varphi_{o(Q'), 200 R_{j, \ell}, R_{j, \ell+1}}$ satisfies $|\mathcal{N}_\psi| < \frac{1}{16}$ and $|\mathcal{I}_{j, \psi}| < \frac{1}{16}$.

**Lemma 6.3 (Deterministic neutralization).** *Let $1 \le j \le j_{\max}$ and $B \in \mathcal{U}_j^{\mathrm{int}}$. Whenever $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$ satisfies (G1), (G2), and (G3), we have $\eta^{(j)}_B(\omega) \equiv 0$.*

*Proof.* By (G1), choose a maximal subset $\{Q_1, \dots, Q_k\} \subseteq \mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)$ with pairwise $\|o(Q_a) - o(Q_b)\|_\infty \ge 4 s_{j-1}$; then $0 \le k \le 13$. Every $Q \in \mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)$ lies in $\{Q \in \mathcal{Q}_{j-1} : \|o(Q) - o(Q_a)\|_\infty \le 3 s_{j-1}\}$ for some $a \in \{1, \dots, k\}$. Since each such set contains $7^2 = 49$ boxes of $\mathcal{Q}_{j-1}$, we have $|\mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)| \le 13 \cdot 49 = 637$, and by Lemma 6.2(3) and Section 6.1,
$$\sum_{Q \in \mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)} \|\eta^{(j-1)}_Q\|_1 \le 637(10^{j-1} + 1) s_{j-1}^2 \le s_{j-1}^{5/2}.$$

*Step A (Flag localization, smallness, and detection of charged components).* First, let $Q' \in \widetilde{\mathcal{A}}(B)$ satisfy $o(Q') \in F_j$. Then $|\Phi_{j, Q', \ell}| \ge \frac{1}{4}$ for some $\ell \in \{0, \dots, 12\}$. By (6.1) and (G2), $|\mathcal{N}_\varphi| + |\mathcal{I}_{j, \varphi}| < \frac{1}{8} < \frac{1}{4}$, so some $Q \in \mathcal{W}_j$ must intersect $B_\infty^*(o(Q'), r_{j, \ell+1})$. Then $\|o(Q) - o(Q')\|_\infty \le r_{j, 13} + s_{j-1}$, whence $\operatorname{dist}_\infty(o(Q), B) \le 25 R_{j, 13} + r_{j, 13} + s_{j-1} < 30 R_{j, 13}$, so $Q \in \mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)$. Thus $k \ge 1$ and $\|o(Q') - o(Q_a)\|_\infty \le r_{j, 13} + 4 s_{j-1} < R_{j, 0}$ for some $a \in \{1, \dots, k\}$. Hence $F_j \cap \{z : \operatorname{dist}_\infty(z, B) \le 25 R_{j, 13}\}$ is covered by the $k$ balls $D_a := B_\infty(o(Q_a), R_{j, 0})$, each of $\ell_\infty$-diameter $2 R_{j, 0} \le 3 R_{j, 0}$. (In particular, if $k = 0$, then no $Q \subseteq B$ lies in $\mathcal{W}_j$ and no $p_{\mathcal{C}}$ lies in $B$, so $\eta^{(j)}_B \equiv 0$ immediately; assume $1 \le k \le 13$ henceforth.)

Second, let $\mathcal{G}$ be any $H_j$-component containing a box $Q_0$ with $\operatorname{dist}_\infty(o(Q_0), B) \le 28 R_{j, 13}$. Apply Lemma 5.2(3) to $X = \{o(Q) : Q \in \mathcal{W}_j\}$, $x_0 = o(Q_0)$, $T = 4 r_{j, 13}$, $d_0 = 6 s_{j-1}$, and the $k$ balls $B_\infty(o(Q_a), 3 s_{j-1})$ (of diameter $6 s_{j-1}$): since $k d_0 + k T \le 78 s_{j-1} + 52 r_{j, 13} < 53 r_{j, 13} < R_{j, 13}$, we have $B_\infty(x_0, k d_0 + k T) \subseteq \{z : \operatorname{dist}_\infty(z, B) \le 30 R_{j, 13}\}$, so $\operatorname{diam}_\infty(\{o(Q) : Q \in \mathcal{G}\}) \le 78 s_{j-1} + 48 r_{j, 13} < 49 r_{j, 13} \le 100 r_{j, 13}$. Thus $\mathcal{G}$ is small and $\mathcal{G} \subseteq \widetilde{\mathcal{Q}}(B)$.

Third, suppose such a component $\mathcal{G}$ contains a box $Q_0$ with $\operatorname{dist}_\infty(o(Q_0), B) \le 20 R_{j, 13}$ and satisfies $\operatorname{ch}(\mathcal{G}) \ne 0$. Apply Lemma 5.2 to $X_{\mathcal{G}} := \{o(Q) : Q \in \mathcal{G}\}$ with radii $\rho_\ell = r_{j, \ell}$ ($0 \le \ell \le 13$). Since $X_{\mathcal{G}}$ is covered by the $k \le 13$ balls $B_\infty(o(Q_a), 3 s_{j-1})$ of diameter $6 s_{j-1} \le 3 r_{j, 0}$, Lemma 5.2(1) and (4) show that $\mathcal{S}(X_{\mathcal{G}})$ partitions $X_{\mathcal{G}}$. Because $\operatorname{ch}(\mathcal{G}) \ne 0$, there is some $C \in \mathcal{S}(X_{\mathcal{G}})$ (admissible at step $\ell := \ell(C) \in \{0, \dots, 12\}$) such that the corresponding subset $\mathcal{G}' := \{Q \in \mathcal{G} : o(Q) \in C\}$ has $q' := \sum_{Q \in \mathcal{G}'} \sum_p \eta^{(j-1)}_Q(p) \in \mathbb{Z} \setminus \{0\}$. Pick $Q_* \in \mathcal{G}'$ and let $Q'_* \in \mathcal{Q}'_j$ be the unique box containing $o(Q_*)$, so $\|o(Q'_*) - o(Q_*)\|_\infty < r_{j, 0}$. Then $\operatorname{dist}_\infty(o(Q'_*), B) \le 20 R_{j, 13} + 100 r_{j, 13} + r_{j, 0} < 25 R_{j, 13}$, so $Q'_* \in \widetilde{\mathcal{A}}(B)$. Let $\varphi := \varphi_{o(Q'_*), 200 r_{j, \ell}, r_{j, \ell+1}}$.
- For every $Q \in \mathcal{G}'$ and $p \in Q$, $\|p - o(Q'_*)\|_\infty \le s_{j-1} + 100 r_{j, \ell} + r_{j, 0} \le 102 r_{j, \ell} \le 200 r_{j, \ell}$, so $\varphi(p) = 1$.
- For every $Q \in \mathcal{W}_j \setminus \mathcal{G}'$, we have $\|o(Q) - o(Q_*)\|_\infty > 4 r_{j, \ell+1}$ (if $Q \in \mathcal{G} \setminus \mathcal{G}'$, because $C$ is a $G_\ell(X_{\mathcal{G}})$-component; if $Q \in \mathcal{W}_j \setminus \mathcal{G}$, because $\|o(Q) - o(Q_*)\|_\infty > 4 r_{j, 13} \ge 4 r_{j, \ell+1}$). Thus every $p \in Q$ satisfies $\|p - o(Q'_*)\|_\infty > 4 r_{j, \ell+1} - s_{j-1} - r_{j, 0} > r_{j, \ell+1}$, so $\varphi(p) = 0$.

By (6.1) and (G2), $|\Phi_{j, Q'_*, \ell} - q'| \le |\mathcal{N}_\varphi| + |\mathcal{I}_{j, \varphi}| < \frac{1}{8}$. Since $|q'| \ge 1$, we get $|\Phi_{j, Q'_*, \ell}| > \frac{7}{8} \ge \frac{1}{4}$, so $o(Q'_*) \in F_j$. Moreover, $\|o(Q'_*) - o(\mathcal{G})\|_\infty \le r_{j, 0} + 100 r_{j, 13} \le 101 r_{j, 13}$.

*Step B (Every nearby flag is clustered).* If $z \in F_j$ satisfies $\operatorname{dist}_\infty(z, B) \le 10 R_{j, 13}$, then $B_\infty(z, 5 R_{j, 13}) \subseteq \{w : \operatorname{dist}_\infty(w, B) \le 25 R_{j, 13}\}$, so $F_j \cap B_\infty(z, 5 R_{j, 13})$ is covered by $D_1, \dots, D_k$. By Lemma 5.2(4), $z$ belongs to a unique $\mathcal{C} \in \mathcal{S}_j$.

*Step C (Every nearby cluster neutralizes).* Let $\mathcal{C} \in \mathcal{S}_j$ satisfy $\operatorname{dist}_\infty(p_{\mathcal{C}}, B) \le 5 R_{j, 13}$, and set $\ell := \ell(\mathcal{C})$ and $\psi := \varphi_{p_{\mathcal{C}}, 200 R_{j, \ell}, R_{j, \ell+1}}$. Since $p_{\mathcal{C}} = o(Q')$ for some $Q' \in \widetilde{\mathcal{A}}(B)$, (G3) gives $|\mathcal{N}_\psi| + |\mathcal{I}_{j, \psi}| < \frac{1}{8}$. Let $\mathfrak{G}$ be the set of all $H_j$-components $\mathcal{G}$ such that $\big(\bigcup_{Q \in \mathcal{G}} Q\big) \cap V_{\mathcal{C}} \ne \emptyset$. Any $\mathcal{G} \notin \mathfrak{G}$ satisfies $\langle \psi, \eta_{\mathcal{G}} \rangle = 0$ and $o(\mathcal{G}) \notin B_{\mathcal{C}}$ (since $B_{\mathcal{C}} \subseteq V_{\mathcal{C}}$ and $o(\mathcal{G}) \in \bigcup_{Q \in \mathcal{G}} Q$). Every $\mathcal{G} \in \mathfrak{G}$ contains a box $Q_0$ with $\operatorname{dist}_\infty(o(Q_0), B) \le 5 R_{j, 13} + R_{j, 13} + s_{j-1} < 7 R_{j, 13} \le 20 R_{j, 13}$, so by Step A, $\mathcal{G}$ is small and $\mathcal{G} \subseteq \widetilde{\mathcal{Q}}(B)$.
- If $\mathcal{G} \in \mathfrak{G}$ has $\operatorname{ch}(\mathcal{G}) \ne 0$, Step A yields $z_* = o(Q'_*) \in F_j$ with $\|z_* - o(\mathcal{G})\|_\infty \le 101 r_{j, 13}$. Picking $p_0 \in Q_0 \cap V_{\mathcal{C}}$ ($Q_0 \in \mathcal{G}$), we have
  $$\|z_* - p_{\mathcal{C}}\|_\infty \le 101 r_{j, 13} + 100 r_{j, 13} + s_{j-1} + R_{j, \ell+1} < 2 R_{j, \ell+1} \le 4 R_{j, \ell+1}.$$
  Since $p_{\mathcal{C}} \in \mathcal{C}$ and $\mathcal{C}$ is a $G_\ell(F_j)$-component, $z_* \in \mathcal{C}$, so $\|z_* - p_{\mathcal{C}}\|_\infty \le \operatorname{diam}_\infty(\mathcal{C}) \le 100 R_{j, \ell}$. Hence, for every $Q \in \mathcal{G}$ and every $p \in Q$,
  $$\|p - p_{\mathcal{C}}\|_\infty \le s_{j-1} + 100 r_{j, 13} + 101 r_{j, 13} + 100 R_{j, \ell} < 101 R_{j, \ell} \le 200 R_{j, \ell}.$$
  Therefore $o(\mathcal{G}) \in B_{\mathcal{C}}$ and $\psi \equiv 1$ on $\bigcup_{Q \in \mathcal{G}} Q$, giving $\langle \psi, \eta_{\mathcal{G}} \rangle = \operatorname{ch}(\mathcal{G})$.
- If $\mathcal{G} \in \mathfrak{G}$ has $\operatorname{ch}(\mathcal{G}) = 0$, then every $p \in \bigcup_{Q \in \mathcal{G}} Q$ satisfies $\|p - o(\mathcal{G})\|_\infty \le 101 r_{j, 13}$, so by Lemma 5.1(2),
  $$|\langle \psi, \eta_{\mathcal{G}} \rangle| = \left|\sum_{p \in P_0} \big(\psi(p) - \psi(o(\mathcal{G}))\big)\,\eta_{\mathcal{G}}(p)\right| \le \|\eta_{\mathcal{G}}\|_1 \cdot \frac{101 r_{j, 13}}{200 R_{j, \ell}} \le \|\eta_{\mathcal{G}}\|_1 \cdot \frac{r_{j, 13}}{R_{j, 0}}.$$
  Because the components $\mathcal{G} \in \mathfrak{G}$ are pairwise disjoint subsets of $\mathcal{W}_j \cap \widetilde{\mathcal{Q}}(B)$,
  $$\sum_{\mathcal{G} \in \mathfrak{G} : \operatorname{ch}(\mathcal{G}) = 0} |\langle \psi, \eta_{\mathcal{G}} \rangle| \le s_{j-1}^{5/2} \cdot \frac{s_{j-1}^5}{s_{j-1}^8} = s_{j-1}^{-1/2} < \frac{1}{8}.$$

Let $q_{\mathcal{C}} := \sum_{\mathcal{G} \text{ small},\, o(\mathcal{G}) \in B_{\mathcal{C}}} \operatorname{ch}(\mathcal{G}) = \sum_{\mathcal{G} \in \mathfrak{G} : \operatorname{ch}(\mathcal{G}) \ne 0} \operatorname{ch}(\mathcal{G}) \in \mathbb{Z}$. By (6.1), $|\Psi_{j, \mathcal{C}} - q_{\mathcal{C}}| < \frac{1}{8} + \frac{1}{8} = \frac{1}{4} < \frac{1}{2}$, so $k_{j, \mathcal{C}} = -\operatorname{round}_{\mathrm{odd}}(\Psi_{j, \mathcal{C}}) = -q_{\mathcal{C}}$ and $\sum_{p \in P_0} \gamma_{\mathcal{C}}(p) = k_{j, \mathcal{C}} + q_{\mathcal{C}} = 0$.

*Step D (Conclusion).* No term enters $\eta^{(j)}_B$ in Steps 2–4 of Section 6.3:
- If $\mathcal{C} \in \mathcal{S}_j$ has $\operatorname{supp}(\gamma_{\mathcal{C}}) \cap B \ne \emptyset$, then $\operatorname{dist}_\infty(p_{\mathcal{C}}, B) \le 200 R_{j, 12} + 101 r_{j, 13} < R_{j, 13} \le 5 R_{j, 13}$, so $\sum_p \gamma_{\mathcal{C}}(p) = 0$ by Step C.
- If $\mathcal{G}$ is an $H_j$-component containing a box $Q \subseteq B$, then $\mathcal{G}$ is small by Step A (ruling out Step 4). If in addition $\operatorname{ch}(\mathcal{G}) \ne 0$, Step A gives $z_* \in F_j$ with $\|z_* - o(\mathcal{G})\|_\infty \le 101 r_{j, 13}$, so $\operatorname{dist}_\infty(z_*, B) \le 201 r_{j, 13} < 10 R_{j, 13}$. By Step B, $z_* \in \mathcal{C}$ for some $\mathcal{C} \in \mathcal{S}_j$, and then $\|o(\mathcal{G}) - p_{\mathcal{C}}\|_\infty \le 101 r_{j, 13} + 100 R_{j, \ell(\mathcal{C})} \le 200 R_{j, \ell(\mathcal{C})}$, so $o(\mathcal{G}) \in B_{\mathcal{C}}$ (ruling out Step 3).

Hence $\eta^{(j)}_B \equiv 0$. $\square$

### 6.5. Inductive probability bounds

**Lemma 6.4 (Inductive probability bounds).** *For every $\beta \ge \beta^* = 2 \times 10^8$ and every $j \in \{0, \dots, j_{\max}\}$:*
1. *$\mathbb{P}_\beta(\eta^{(j)}_B \not\equiv 0) \le s_j^{-300}$ for all $B \in \mathcal{U}_j^{\mathrm{int}}$.*
2. *If $j \ge 1$, then $\mathbb{P}_\beta(\rho^{(j)}_B \not\equiv 0) \le 9 s_{j-1}^{-278}$ for all $B \in \mathcal{U}_j$.*
3. *If $j \ge 1$, then $\mathbb{P}_\beta(\eta^{(j)}_B \not\equiv 0) \le 10 s_{j-1}^{-278}$ for all $B \in \mathcal{U}_j \setminus \mathcal{U}_j^{\mathrm{int}}$.*

*Proof.* We induct on $j$. For $j = 0$, each plaquette $p \in P_0$ has $(d\omega)_p$ equal to a signed sum of $4$ independent von Mises variables ($S_2 = 4$). Since $K_p^{\mathrm{true}}(\omega) \ne 0$ implies $|(d\omega)_p| \ge \pi$, Lemma 3.1(3) and $\pi^2 / 80 > (314/100)^2 / 80 > \frac{1}{10}$ give
$$\mathbb{P}_\beta(K_p^{\mathrm{true}} \ne 0) \le \mathbb{P}_\beta(|(d\omega)_p| \ge \pi) \le 2 \exp\!\left(-\frac{\pi^2 \beta}{80}\right) \le 2 e^{-\beta / 10}.$$
For any $Q \in \mathcal{U}_0 = \mathcal{U}_0^{\mathrm{int}}$, a union bound over $|Q \cap P_0| \le s_0^2$ plaquettes and Section 6.1 yield $\mathbb{P}_\beta(\eta^{(0)}_Q \not\equiv 0) \le 2 s_0^2 e^{-\beta/10} \le s_0^{-300}$.

Now fix $1 \le j \le j_{\max}$ and assume (1)–(3) hold for all indices strictly less than $j$.

*Proof of (2).* Let $B \in \mathcal{U}_j$. Every $Q \in \mathcal{Q}_{j-1}$ with $Q \subseteq 3B$ belongs to $\mathcal{U}_{j-1}^{\mathrm{int}}$, and there are $9(s_j / s_{j-1})^2 = 9 s_{j-1}^{22}$ such boxes. By Lemma 6.2(7) and the induction hypothesis (1) at level $j - 1$,
$$\mathbb{P}_\beta(\rho^{(j)}_B \not\equiv 0) \le 9 s_{j-1}^{22} \cdot s_{j-1}^{-300} = 9 s_{j-1}^{-278}.$$

*Tail bounds for $\mathcal{N}_\varphi$ and $\mathcal{I}_{j, \varphi}$.* Let $\varphi = \varphi_{c, a, b}$ be any cutoff with $c \in P_0$, $B_\infty^*(c, b - 1) \subseteq \{p \in P_0 : \delta(p) \ge 9 s_j\}$, $a$ an even integer satisfying $a \ge 200 s_{j-1}^4$, and $b$ an integer with $b / a = \lambda_j / 200$. Then $b / a > \lambda_j^{1/2} = s_{j-1}^{1/32} \ge 256$, so $\log(b/a) > 5$ and $\log(b/a) \ge \frac{1}{32}\log s_{j-1}$.

By Lemma 5.1(3), $0 < S_2 := \sum_{e \in E^+(\Lambda_0)} (d^*\varphi)_e^2 \le \frac{10}{\log(b/a)}$ (note $S_2 > 0$ since $\varphi(c) = 1$ and $\varphi = 0$ on $P_0^c$). Applying Lemma 3.1(3) with $t = 2\pi / 16 = \pi / 8$, and using $\frac{\pi^2}{64 \cdot 200} = \frac{\pi^2}{12{,}800} > \frac{(314/100)^2}{12{,}800} > \frac{1}{1300}$ and $32 \cdot 1300 = 41{,}600$, we obtain
$$\mathbb{P}_\beta\!\left(|\mathcal{N}_\varphi| \ge \frac{1}{16}\right) \le 2 \exp\!\left(-\frac{(\pi/8)^2 \beta}{20 S_2}\right) \le 2 \exp\!\left(-\frac{\beta}{1300}\log(b/a)\right) \le 2 s_{j-1}^{-\beta / 41{,}600} \le 2 s_{j-1}^{-3620},$$
since $\beta \ge 2 \times 10^8 > 41{,}600 \cdot 3620 = 150{,}592{,}000$.

Next we show $\mathbb{P}_\beta(|\mathcal{I}_{j, \varphi}| \ge \frac{1}{16}) \le s_{j-1}^{-3620}$. For $j = 1$, $\mathcal{I}_{1, \varphi} \equiv 0$ and the bound is trivial. Assume $j \ge 2$. For each $q \in \{1, \dots, j - 1\}$ and $B' \in \mathcal{U}_q$, put $X_{q, B'} := \langle \varphi, \rho^{(q)}_{B'} \rangle$. Let
$$\mathcal{B}_q := \big\{B' \in \mathcal{U}_q : 3B' \not\subseteq B_\infty^*(c, a) \text{ and } 3B' \cap B_\infty^*(c, b - 1) \ne \emptyset\big\}.$$
If $B' \in \mathcal{U}_q \setminus \mathcal{B}_q$, then $\varphi$ is constant ($1$ or $0$) on $3B'$, so $X_{q, B'} = 0$ by Lemma 6.2(2). For $B' \in \mathcal{B}_q$, set $d_{B'} := \max(a, \min_{z \in 3B'} \|z - c\|_\infty)$; since $3B'$ meets $B_\infty^*(c, b - 1)$, we have $a \le d_{B'} \le b - 1$. Fixing $p_0 \in 3B'$, Lemmas 5.1(2), 6.2(2)–(3), and Section 6.1 ($9 \cdot 10^q < 3456 \cdot 10^q \le s_q^{1/2}$) give
$$|X_{q, B'}| = \left|\sum_{p \in 3B'} \big(\varphi(p) - \varphi(p_0)\big)\,\rho^{(q)}_{B'}(p)\right| \le \frac{3 s_q \cdot 3 \cdot 10^q s_q^2}{d_{B'} \log(b/a)} \le \frac{s_q^{7/2}}{d_{B'} \log(b/a)}.$$
Since $d_{B'} \ge a \ge 200 s_{j-1}^4$ and $s_q \le s_{j-1}$, we have $|X_{q, B'}| \le U_q := \frac{1}{200 s_{j-1}^{1/2} \log(b/a)}$.

To bound the variance sum, observe that $3 s_q \le 3 s_{j-1} < 100 s_{j-1}^4 \le a/2$. For every $B' \in \mathcal{B}_q$ and every $p \in B'$, since $\operatorname{diam}_\infty(3B') < 3 s_q$, $3B'$ contains a point with $\|z - c\|_\infty \ge a + 1$, and $3B'$ contains a point with $\|z - c\|_\infty \le b - 1$, we have $a/2 < \|p - c\|_\infty < 2b$ and $\|p - c\|_\infty \le \min_{z \in 3B'} \|z - c\|_\infty + 3 s_q \le d_{B'} + a/2 < 2 d_{B'}$. Since the boxes $B' \in \mathcal{B}_q$ are pairwise disjoint with $|B'| = s_q^2$, and $|\{p \in \mathbb{Z}^2_* : \|p - c\|_\infty = d\}| = (2d + 1)^2 - (2d - 1)^2 = 8d$ for every integer $d \ge 1$,
$$\sum_{B' \in \mathcal{B}_q} \frac{s_q^2}{d_{B'}^2} \le \sum_{B' \in \mathcal{B}_q} \sum_{p \in B'} \frac{4}{\|p - c\|_\infty^2} \le \sum_{d = a/2}^{2b} \frac{32}{d} \le 32\left(\frac{2}{a} + \int_{a/2}^{2b} \frac{ds}{s}\right) = 32\left(\frac{2}{a} + 2\log 2 + \log(b/a)\right) \le 64\log(b/a),$$
using $\frac{2}{a} + 2\log 2 \le \frac{1}{100} + \frac{140}{100} < 5 < \log(b/a)$. By the induction hypothesis (2) at level $q$ and $s_q^5 = s_{q-1}^{60}$,
$$\sum_{B' \in \mathcal{B}_q} \mathbb{E}_\beta[X_{q, B'}^2] \le \frac{9 s_{q-1}^{-278} s_q^5}{(\log(b/a))^2} \sum_{B' \in \mathcal{B}_q} \frac{s_q^2}{d_{B'}^2} \le \frac{576\, s_{q-1}^{-218}}{\log(b/a)} \le \frac{s_{q-1}^{-200}}{\log(b/a)} =: V_q,$$
since $576 < 2^{256} \le s_{q-1}^{18}$.

Partition $\mathcal{B}_q$ into $16$ residue classes $\mathcal{B}_{q, \nu} := \{Q_{s_q}(u, v) \in \mathcal{B}_q : (u \bmod 4, v \bmod 4) = \nu\}$ for $\nu \in \{0, 1, 2, 3\}^2$. For fixed $q$ and $\nu$, distinct boxes in $\mathcal{B}_{q, \nu}$ have pairwise disjoint edge sets $E(3B')$, so by Lemma 6.2(4)–(5) the variables $\{X_{q, B'} : B' \in \mathcal{B}_{q, \nu}\}$ are independent with mean $0$. Set $\tau_q := \frac{1}{256 \cdot 2^q}$, so that $\sum_{q=1}^{j-1} 16 \tau_q = \frac{1}{16}\sum_{q=1}^{j-1} 2^{-q} < \frac{1}{16}$. Using $4^q \le s_{q-1}$, $131{,}072 \cdot 10^6 < 2^{256} \le s_{q-1}^{199}$, $2^q \le 2^{j-1} \le s_{j-1}^{1/4}$, and $s_{j-1}^{1/4} \ge 2^{64} > 10^6$, we have
$$\frac{2 V_q}{\tau_q^2} = \frac{131{,}072 \cdot 4^q s_{q-1}^{-200}}{\log(b/a)} \le \frac{10^{-6}}{\log(b/a)}, \qquad \frac{2 U_q}{3 \tau_q} = \frac{256 \cdot 2^q}{300\, s_{j-1}^{1/2} \log(b/a)} \le \frac{1}{s_{j-1}^{1/4}\log(b/a)} \le \frac{10^{-6}}{\log(b/a)}.$$
Hence $\frac{\tau_q^2}{2 V_q + \frac{2}{3} U_q \tau_q} \ge 5 \times 10^5 \log(b/a) \ge \frac{5 \times 10^5}{32}\log s_{j-1} > 15{,}000 \log s_{j-1}$. By Lemma 3.2 and a union bound over $q \in \{1, \dots, j - 1\}$ and $\nu \in \{0, 1, 2, 3\}^2$ (using $32(j - 1) \le s_{j-1}$),
$$\mathbb{P}_\beta\!\left(|\mathcal{I}_{j, \varphi}| \ge \frac{1}{16}\right) \le \sum_{q=1}^{j-1} \sum_{\nu \in \{0,1,2,3\}^2} 2 s_{j-1}^{-15{,}000} = 32(j - 1) s_{j-1}^{-15{,}000} \le s_{j-1}^{-14{,}999} \le s_{j-1}^{-3620}.$$

*Proof of (1).* Let $B \in \mathcal{U}_j^{\mathrm{int}}$. By Lemma 6.3, $\mathbb{P}_\beta(\eta^{(j)}_B \not\equiv 0) \le \mathbb{P}_\beta(\neg\text{G1}) + \mathbb{P}_\beta(\neg\text{G2}) + \mathbb{P}_\beta(\neg\text{G3})$.
- Every $Q \in \widetilde{\mathcal{Q}}(B)$ satisfies $Q \subseteq 3B$ and $Q \in \mathcal{U}_{j-1}^{\mathrm{int}}$, so $|\widetilde{\mathcal{Q}}(B)| \le 9 s_{j-1}^{22}$. For any $14$ boxes $Q_1, \dots, Q_{14} \in \widetilde{\mathcal{Q}}(B)$ with pairwise $\|o(Q_a) - o(Q_b)\|_\infty \ge 4 s_{j-1}$, the edge sets $E(3 Q_a \cap P_0)$ are pairwise disjoint, so the events $\{\eta^{(j-1)}_{Q_a} \not\equiv 0\}$ are mutually independent by Lemma 6.2(4). Hence
  $$\mathbb{P}_\beta(\neg\text{G1}) \le \binom{|\widetilde{\mathcal{Q}}(B)|}{14} s_{j-1}^{-14 \cdot 300} \le (9 s_{j-1}^{22})^{14} s_{j-1}^{-4200} = 9^{14} s_{j-1}^{-3892}.$$
- Every $Q' \in \widetilde{\mathcal{A}}(B)$ satisfies $Q' \subseteq 3B$, so $|\widetilde{\mathcal{A}}(B)| \le 9(s_j / r_{j, 0})^2 = 9 s_{j-1}^{16}$. There are $13$ values of $\ell$ in (G2) and $13$ in (G3), giving at most $26 \cdot 9 s_{j-1}^{16} = 234 s_{j-1}^{16}$ cutoffs $\varphi$, each meeting the hypotheses of the tail bounds above (note $200 r_{j, \ell}$ and $200 R_{j, \ell}$ are even integers $\ge 200 s_{j-1}^4$). Thus
  $$\mathbb{P}_\beta(\neg\text{G2}) + \mathbb{P}_\beta(\neg\text{G3}) \le 234 s_{j-1}^{16} \cdot (2 + 1) s_{j-1}^{-3620} = 702 s_{j-1}^{-3604}.$$

Since $2 \cdot 9^{14} < 2^{256} \le s_{j-1}^{292}$ and $2 \cdot 702 = 1404 < 2^{256} \le s_{j-1}^4$, we conclude
$$\mathbb{P}_\beta(\eta^{(j)}_B \not\equiv 0) \le \frac{1}{2} s_{j-1}^{-3600} + \frac{1}{2} s_{j-1}^{-3600} = s_{j-1}^{-3600} = s_j^{-300}.$$

*Proof of (3).* Let $B \in \mathcal{U}_j \setminus \mathcal{U}_j^{\mathrm{int}}$. Suppose $\eta^{(j)}_B \not\equiv 0$. If no $Q \in \mathcal{U}_{j-1}^{\mathrm{pass}}$ with $Q \subseteq 3B$ satisfies $\eta^{(j-1)}_Q \not\equiv 0$, then no $Q \subseteq B$ lies in $\mathcal{W}_j$, so some $\mathcal{C} \in \mathcal{S}_j$ must have $p_{\mathcal{C}} \in B$ and $k_{j, \mathcal{C}} \ne 0$. Then $p_{\mathcal{C}} = o(Q')$ for some $Q' \in \mathcal{A}_j$ with $Q' \subseteq B$ and $|\Phi_{j, Q', \ell}| \ge \frac{1}{4}$ for some $\ell \in \{0, \dots, 12\}$. Since $B_\infty^*(o(Q'), r_{j, \ell+1}) \subseteq 3B$ and $\mathcal{Q}_{j-1}$ refines $\mathcal{Q}_j$, it contains no point of any $Q \in \mathcal{W}_j$, so (6.1) gives $\Phi_{j, Q', \ell} = \mathcal{N}_\varphi + \mathcal{I}_{j, \varphi}$, forcing $|\mathcal{N}_\varphi| \ge \frac{1}{16}$ or $|\mathcal{I}_{j, \varphi}| \ge \frac{1}{16}$. There are at most $(s_j / r_{j, 0})^2 = s_{j-1}^{16}$ boxes $Q' \subseteq B$ and $13$ values of $\ell$. Combining with the union bound over the $9 s_{j-1}^{22}$ boxes $Q \subseteq 3B$ (all in $\mathcal{U}_{j-1}^{\mathrm{int}}$) and using $39 < 2^{256} \le s_{j-1}^{3326}$, we get
$$\mathbb{P}_\beta(\eta^{(j)}_B \not\equiv 0) \le 9 s_{j-1}^{-278} + 13 s_{j-1}^{16} \cdot 3 s_{j-1}^{-3620} = 9 s_{j-1}^{-278} + 39 s_{j-1}^{-3604} \le 10 s_{j-1}^{-278}. \qquad \square$$

---

## 7. Proofs of Theorem 1.1 and Proposition 1.2

### Proof of Theorem 1.1

Fix $\beta \ge \beta^* = 2 \times 10^8$, $q \in [1, \infty]$, a finite subset $\Lambda \subset \mathbb{Z}^2$, and $x, y \in \Lambda$ such that $\{v \in \mathbb{Z}^2 : \|v - \tilde z_0\|_q < 2\|x - y\|_q\} \subseteq \Lambda$ for some $\tilde z_0 \in \mathbb{R}^2$ with $\|\tilde z_0 - (x+y)/2\|_\infty \le \frac{1}{2}$ (this covers both open and closed balls, and both $\tilde z_0 = (x+y)/2$ and any rounded lattice center). Put $r := \|x - y\|_\infty$ and $z_0 := (x + y)/2$.

**Case 1: $r = 0$.** Then $x = y$, so $\mathbb{E}_\beta[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}] = 1 \ge \frac{1}{2}(1 + 0)^{-\eta(\beta)}$.

**Case 2: $1 \le r < 1024$.** Let $\gamma = (v_0, v_1, \dots, v_L)$ be the L-shaped nearest-neighbour path from $x = (x_1, x_2)$ to $(y_1, x_2)$ and then to $y = (y_1, y_2)$, of length $L = \|x - y\|_1 \le 2r \le 2046$ (using $L$ distinct undirected bonds). Every vertex $v$ on $\gamma$ satisfies $|v_1 - z_{0,1}| \le \frac{1}{2}|x_1 - y_1|$ and $|v_2 - z_{0,2}| \le \frac{1}{2}|x_2 - y_2|$, hence $\|v - z_0\|_q \le \frac{1}{2}\|x - y\|_q$. Since $\|\tilde z_0 - z_0\|_q \le \|\tilde z_0 - z_0\|_1 \le 1$ and $\|x - y\|_q \ge r \ge 1$, we have
$$\|v - \tilde z_0\|_q \le \frac{1}{2}\|x - y\|_q + 1 < \frac{1}{2}\|x - y\|_q + \frac{3}{2}\|x - y\|_q = 2\|x - y\|_q,$$
so $v \in \Lambda$ and every bond of $\gamma$ lies in $E(\Lambda)$. Define $f(\omega) := \exp\!\big(\mathrm{i}\sum_{k=0}^{L-1} \omega_{v_k, v_{k+1}}\big)$. Then $f$ is continuous, $|f| = 1$, $2\pi$-periodic in each coordinate of $\mathbb{R}^{\vec E_0(\Lambda)}$, and satisfies $f(\omega^\phi) = e^{\mathrm{i}(\phi_x - \phi_y)} f(\omega)$. Since $\omega_{v_k, v_{k+1}}$ are independent with even density $\rho_\beta$ and $\cos w \ge 1 - w^2/2$, Lemma 3.1(2) and Bernoulli's inequality give
$$\mathbb{E}_\beta[f(\omega)] = \prod_{k=0}^{L-1} \mathbb{E}_\beta[\cos \omega_{v_k, v_{k+1}}] \ge \left(1 - \frac{5}{\beta}\right)^L \ge 1 - \frac{5 \cdot 2046}{\beta} = 1 - \frac{10{,}230}{\beta} \ge \frac{9}{10}.$$
By Lemma 2.1(3), $\mathbb{E}_\beta[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}] \ge \frac{81}{100} \ge \frac{1}{2} \ge \frac{1}{2}(1 + \|x - y\|_q)^{-\eta(\beta)}$.

**Case 3: $r \ge 1024$.** Applying a lattice isometry of $\mathbb{Z}^2$ (a composition of a translation, coordinate reflections, and possibly a coordinate swap), which preserves nearest-neighbour bonds, all $\ell_q$ norms, midpoints, and—upon relabeling spins and oriented bonds—the exact distribution of the model (as $\rho_\beta$ is even), we may assume without loss of generality that $x = (0, 0)$ and $y = (r, y_2)$ with $0 \le y_2 \le r$. As verified in Section 4, $\Lambda_0 \subseteq \Lambda$.

Let $\gamma, h, J$ and $E_0, \dots, E_{2N}$ be as in Section 4, let $K = K^{(j_{\max})}$ be the gauge-invariant cochain of Section 6.2, and let $f$ be the corresponding estimator of Lemma 4.1(2). By Lemmas 2.1(3), 4.1(2), and 6.1(1),
$$\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big] \ge |\mathbb{E}_\beta[f(\omega)]|^2,$$
and for every $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$, Lemma 6.2(1) at $j = j_{\max}$ (where $\mathcal{U}_{j_{\max}}^{\mathrm{frz}} = \mathcal{U}_{j_{\max}}$) gives
$$\sum_{p \in P_0} h(p)\,\Delta K_p = \sum_{j=1}^{j_{\max}} \sum_{\substack{B \in \mathcal{U}_j \\ 3B \cap \operatorname{supp}(h) \ne \emptyset}} \langle h, \rho^{(j)}_B \rangle + \sum_{j=1}^{j_{\max}} \sum_{\substack{Q \in \mathcal{U}_j^{\mathrm{frz}} \\ Q \cap \operatorname{supp}(h) \ne \emptyset}} \langle h, \eta^{(j)}_Q \rangle - \sum_{Q \in \mathcal{U}_0^{\mathrm{frz}}} \sum_{p \in Q \cap \operatorname{supp}(h)} h(p)\,K_p^{\mathrm{true}}.$$

We assign each summand deterministically to an index $m \in \{0, \dots, 2N - 1\}$ using Lemma 4.3(2):
- Each edge $e \in E^+(\Lambda_0)$ has $F = \{e\}$ with $D = 0 \le 1 < 6 \cdot 2^N$; set $m(e) := m(\{e\})$.
- Each plaquette $p \in P_0$ has $F = \partial p$ with $D = 1 < 6 \cdot 2^N$; set $m(p) := m(\partial p)$.
- Each box $B \in \mathcal{U}_j$ with $1 \le j \le j_{\max}$ has $F = E(3B) \subseteq E(\Lambda_0)$. Since $\delta(B) \ge 8 s_j$, every $p \in 3B$ satisfies $\delta(p) \ge 7 s_j$, so every $e \in E(3B)$ (being at $\ell_\infty$-distance $\frac{1}{2}$ from some $p \in 3B$) satisfies $\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) \ge 7 s_j - \frac{1}{2} > 6 s_j$. Meanwhile, $D = \operatorname{diam}_\infty(\{\bar e : e \in E(3B)\}) \le (3 s_j - 1) + 1 = 3 s_j \le 6 s_j$, and since $j \le j_{\max}$, $3 s_j \le \frac{3}{64} 2^N < 6 \cdot 2^N$. Thus Lemma 4.3(2) applies; set $m(B) := m(E(3B))$.

For each $j \in \{1, \dots, j_{\max}\}$ and $B \in \mathcal{U}_j$, let $h^{(3B)} : 3B \to \mathbb{R}$ be the deterministic function supplied by Lemma 4.2(4) (applied with $s = s_j$ and $L := \min_{e \in E(3B)} \min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) > 6 s_j$). Because $h^{(3B)} - h|_{3B}$ and $\rho^{(j)}_B$ are both integer-valued and $\operatorname{supp}(\rho^{(j)}_B) \subseteq 3B$, writing $\langle h^{(3B)}, \rho^{(j)}_B \rangle := \sum_{p \in 3B} h^{(3B)}(p)\,\rho^{(j)}_B(p)$, we have $2\pi \langle h^{(3B)}, \rho^{(j)}_B \rangle \equiv 2\pi \langle h, \rho^{(j)}_B \rangle \pmod{2\pi}$.

For each $m \in \{0, \dots, 2N - 1\}$, define
$$\begin{aligned}
X_m &:= \sum_{\substack{e \in E^+(\Lambda_0) \\ m(e) = m}} J_e\,\omega_e, \qquad
Y_m := -2\pi \sum_{j=1}^{j_{\max}} \sum_{\substack{B \in \mathcal{U}_j,\ m(B) = m \\ 3B \cap \operatorname{supp}(h) \ne \emptyset}} \langle h^{(3B)}, \rho^{(j)}_B \rangle, \\
T_m &:= -2\pi \sum_{j=1}^{j_{\max}} \sum_{\substack{Q \in \mathcal{U}_j^{\mathrm{frz}},\ m(Q) = m \\ Q \cap \operatorname{supp}(h) \ne \emptyset}} \langle h, \eta^{(j)}_Q \rangle + 2\pi \sum_{Q \in \mathcal{U}_0^{\mathrm{frz}}} \sum_{\substack{p \in Q \cap \operatorname{supp}(h) \\ m(p) = m}} h(p)\,K_p^{\mathrm{true}},
\end{aligned}$$
and set $Z_m := X_m + Y_m + T_m$ and $W_m := e^{\mathrm{i} Z_m}$. Then $f(\omega) = \prod_{m=0}^{2N-1} W_m(\omega)$ for every $\omega \in [-\pi, \pi]^{E^+(\Lambda_0)}$.

Let $\xi_n := (\omega_e)_{e \in E_n} \in [-\pi, \pi]^{E_n}$ for $n \in \{0, \dots, 2N\}$. By Lemma 4.3(1), $\xi_0, \dots, \xi_{2N}$ are mutually independent. By Lemma 6.2(4) and the definition of $m(\cdot)$, each $W_m$ is a Borel function of $(\xi_m, \xi_{m+1})$ alone (hence measurable with respect to the product Borel $\sigma$-algebra $\mathcal{B}([-\pi, \pi]^{E_m}) \otimes \mathcal{B}([-\pi, \pi]^{E_{m+1}})$), with $|W_m| = 1$ everywhere. On $\Omega_{\mathrm{reg}}$, Lemma 6.2(5) and oddness of $K_p^{\mathrm{true}}$ give $Z_m(-\omega) = -Z_m(\omega)$, so $\operatorname{Im} W_m(-\omega) = -\operatorname{Im} W_m(\omega)$; by $\mathbb{P}_\beta$-invariance of $\omega \mapsto -\omega$, $\operatorname{Im} \mathbb{E}_\beta[W_m] = 0$.

Using $|e^{\mathrm{i} z} - 1| = 2|\sin(z/2)| \le \min(|z|, 2)$, we have $|W_m - 1|^2 \le (X_m + Y_m)^2 \le 2 X_m^2 + 2 Y_m^2$ when $T_m = 0$, and $|W_m - 1|^2 \le 4$ when $T_m \ne 0$. Hence, for every $m \in \{0, \dots, 2N - 1\}$,
$$\mathbb{E}_\beta\big[|W_m - 1|^2\big] \le 2\,\mathbb{E}_\beta[X_m^2] + 2\,\mathbb{E}_\beta[Y_m^2] + 4\,\mathbb{P}_\beta(T_m \ne 0). \tag{7.1}$$
We bound the three terms on the right-hand side of (7.1).

*1. Flow term $X_m$.* Since $\{e : m(e) = m\} \subseteq E_m \cup E_{m+1}$ and the $\omega_e$ are independent with mean $0$, Lemmas 3.1(2) and 4.3(3) give
$$2\,\mathbb{E}_\beta[X_m^2] \le \frac{20}{\beta} \sum_{e \in E_m \cup E_{m+1}} J_e^2 \le \frac{200{,}000}{\beta}.$$

*2. Dipole term $Y_m$.* If $j_{\max} = 0$, then $Y_m = 0$. Also, if $m = 0$ (respectively $m = 2N - 1$), every $e \in E_m \cup E_{m+1}$ has $\|\bar e - x\|_\infty < 4$ (respectively $\|\bar e - y\|_\infty < 4$), whereas every $B \in \mathcal{U}_j$ ($j \ge 1$) has $\min_{e \in E(3B)} \min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) > 6 s_j > 4$; hence $Y_0 = Y_{2N-1} = 0$.

Assume now $j_{\max} \ge 1$ and $1 \le m \le 2N - 2$. Define a scale $L_m$ as follows:
- If $1 \le m \le N - 2$, set $L_m := 2^m$. Every $e \in E_m \cup E_{m+1}$ satisfies $2^m \le \|\bar e - x\|_\infty < 2^{m+2} \le 2^N$ and $\|\bar e - y\|_\infty > r - 2^N \ge 7 \cdot 2^N > L_m$. For any $B \in \mathcal{U}_j$ with $m(B) = m$ and any $p \in B$, all four edges of $\partial p$ lie in $E_m \cup E_{m+1}$, so $|p_1 - x_1| + \frac{1}{2} < 4 L_m$ and $|p_2 - x_2| + \frac{1}{2} < 4 L_m$, i.e. $p \in \{z \in \mathbb{Z}^2_* : \|z - x\|_\infty < 4 L_m\}$, a set of cardinality $(8 L_m)^2 = 64 L_m^2$. Thus at most $64 L_m^2 / s_j^2 \le 4096 L_m^2 / s_j^2$ boxes $B \in \mathcal{U}_j$ satisfy $m(B) = m$.
- If $N + 1 \le m \le 2N - 2$, set $k := 2N - 1 - m \in \{1, \dots, N - 2\}$ and $L_m := 2^k$. Then $E_m \cup E_{m+1} = E_{2N - (k+1)} \cup E_{2N - k} = \{e \in E(\Lambda_0) : 2^k \le \|\bar e - y\|_\infty < 2^{k+2}\}$, so by the same argument with $y$ in place of $x$, every $e \in E_m \cup E_{m+1}$ satisfies $\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) \ge L_m$, and at most $64 L_m^2 / s_j^2 \le 4096 L_m^2 / s_j^2$ boxes $B \in \mathcal{U}_j$ satisfy $m(B) = m$.
- If $m \in \{N - 1, N\}$, set $L_m := 2^{N-1}$. Every $e \in E_m \cup E_{m+1}$ satisfies $\min(\|\bar e - x\|_\infty, \|\bar e - y\|_\infty) \ge 2^{N-1} = L_m$, and since every $B \in \mathcal{U}_j$ lies in $P_0$ with $|P_0| < 4r^2 < (32 \cdot 2^N)^2 = (64 L_m)^2 = 4096 L_m^2$, at most $4096 L_m^2 / s_j^2$ boxes $B \in \mathcal{U}_j$ satisfy $m(B) = m$.

For each $j \in \{1, \dots, j_{\max}\}$ and each $B \in \mathcal{U}_j$ with $m(B) = m$, fixing $p_0 \in 3B$ and applying Lemmas 4.2(4) (noting that $E(3B) \subseteq E_m \cup E_{m+1}$ gives $L \ge L_m$), 6.2(2)–(3), and Section 6.1 ($3456 \cdot 10^j \le s_j^{1/2}$) yields
$$\big|\langle h^{(3B)}, \rho^{(j)}_B \rangle\big| = \left|\sum_{p \in 3B} \big(h^{(3B)}(p) - h^{(3B)}(p_0)\big)\,\rho^{(j)}_B(p)\right| \le \frac{1152 s_j}{L_m} \cdot 3 \cdot 10^j s_j^2 = \frac{3456 \cdot 10^j s_j^3}{L_m} \le \frac{s_j^{7/2}}{L_m}.$$
Partition $\mathcal{M}_{m, j} := \{B \in \mathcal{U}_j : m(B) = m,\ 3B \cap \operatorname{supp}(h) \ne \emptyset\}$ into the $16$ residue classes $\mathcal{M}_{m, j, \nu} := \{Q_{s_j}(u, v) \in \mathcal{M}_{m, j} : (u \bmod 4, v \bmod 4) = \nu\}$ ($\nu \in \{0, 1, 2, 3\}^2$), and let $S_{m, j, \nu} := \sum_{B \in \mathcal{M}_{m, j, \nu}} \langle h^{(3B)}, \rho^{(j)}_B \rangle$. By Lemma 6.2(4)–(5), the summands of $S_{m, j, \nu}$ are independent with mean $0$, so by Lemma 6.4(2) and $s_j^5 = s_{j-1}^{60}$,
$$\|S_{m, j, \nu}\|_2^2 = \sum_{B \in \mathcal{M}_{m, j, \nu}} \mathbb{E}_\beta\big[\langle h^{(3B)}, \rho^{(j)}_B \rangle^2\big] \le \frac{4096 L_m^2}{s_j^2} \cdot 9 s_{j-1}^{-278} \cdot \frac{s_j^7}{L_m^2} = 36{,}864\, s_{j-1}^{-218} \le s_{j-1}^{-200},$$
since $36{,}864 < 2^{256} \le s_{j-1}^{18}$. By Minkowski's inequality, $s_{j-1} \ge 2^{j-1} s_0$, and $64\pi < 64 \cdot \frac{315}{100} < 2^{256} \le s_0$,
$$\|Y_m\|_2 \le 2\pi \sum_{j=1}^{j_{\max}} \sum_{\nu \in \{0,1,2,3\}^2} \|S_{m, j, \nu}\|_2 \le 32\pi \sum_{j=1}^{\infty} s_{j-1}^{-100} \le 32\pi s_0^{-100} \sum_{j=1}^{\infty} 2^{-(j-1)} = 64\pi s_0^{-100} \le s_0^{-99}.$$
Thus $2\,\mathbb{E}_\beta[Y_m^2] \le 2 s_0^{-198}$ for every $m \in \{0, \dots, 2N - 1\}$.

*3. Frozen-residual term $T_m$.* Observe that $\{T_m \ne 0\} \subseteq \bigcup_{j=0}^{j_{\max}} \bigcup_{Q \in \mathcal{U}_j^{\mathrm{frz}},\, Q \cap \operatorname{supp}(h) \ne \emptyset} \{\eta^{(j)}_Q \not\equiv 0\}$. When $j_{\max} \ge 1$, Lemma 4.2(1) and $r \ge 8 \cdot 2^N$ (with $2^N \ge 128$) imply that every $p \in \operatorname{supp}(h)$ satisfies
$$\operatorname{dist}_\infty(p, P_0^c) \ge \frac{5}{16} r - 1 \ge \frac{5}{2} \cdot 2^N - 1 > 2 \cdot 2^N \ge 128\, s_{j_{\max}}.$$
Also note that for any $z \in \mathbb{Z}^2$ and any integer $R \ge 1$, $|\{p \in \mathbb{Z}^2_* : \|p - z\|_\infty < R\}| = (2R)^2$.
- For $0 \le j \le j_{\max} - 1$ and any $Q \in \mathcal{U}_j^{\mathrm{frz}}$ meeting $\operatorname{supp}(h)$, we have $\delta(B_{j+1}(Q)) < 8 s_{j+1}$, while every $p \in B_{j+1}(Q)$ has $\operatorname{dist}_\infty(p, P_0^c) > 128 s_{j_{\max}} - s_{j+1} \ge 127 s_{j+1} > 8 s_{j+1}$. Thus some $p_1 \in B_{j+1}(Q)$ lies at $\ell_\infty$-distance $< 8 s_{j+1}$ from $x$ or $y$, so every $p \in Q \subseteq B_{j+1}(Q)$ lies at $\ell_\infty$-distance $< 9 s_{j+1}$ from $x$ or $y$. Hence there are at most $2(18 s_{j+1} / s_j)^2 = 648 s_j^{22}$ such boxes $Q$. By Lemma 6.4(1), those in $\mathcal{U}_j^{\mathrm{int}}$ contribute at most $648 s_j^{22} \cdot s_j^{-300} = 648 s_j^{-278} \le s_j^{-200}$.
- For $j = j_{\max}$, since $\operatorname{supp}(h) \subseteq [0, r] \times [0, 2r]$, any $Q = Q_{s_{j_{\max}}}(u, v)$ meeting $\operatorname{supp}(h)$ satisfies $0 \le u \le \lfloor r / s_{j_{\max}} \rfloor$ and $0 \le v \le \lfloor 2r / s_{j_{\max}} \rfloor$. Using $r < 1024\, s_{j_{\max}}^{12}$, there are at most $(1025\, s_{j_{\max}}^{11})(2049\, s_{j_{\max}}^{11}) = 2{,}100{,}225\, s_{j_{\max}}^{22} < 3 \times 10^6\, s_{j_{\max}}^{22}$ such boxes. By Lemma 6.4(1), those in $\mathcal{U}_{j_{\max}}^{\mathrm{int}}$ contribute at most $3 \times 10^6\, s_{j_{\max}}^{-278} \le s_{j_{\max}}^{-200}$ (since $3 \times 10^6 < 2^{256} \le s_{j_{\max}}^{78}$).
- For $1 \le j \le j_{\max}$ and any $Q \in \mathcal{U}_j \setminus \mathcal{U}_j^{\mathrm{int}}$ meeting $\operatorname{supp}(h)$, we have $\delta(Q) < 11 s_j$ while every $p \in Q$ has $\operatorname{dist}_\infty(p, P_0^c) > 128 s_{j_{\max}} - s_j \ge 127 s_j > 11 s_j$, so every $p \in Q$ lies at $\ell_\infty$-distance $< 12 s_j$ from $x$ or $y$. There are at most $2(24)^2 = 1152$ such boxes, and by Lemma 6.4(3) they contribute at most $1152 \cdot 10 s_{j-1}^{-278} = 11{,}520\, s_{j-1}^{-278} \le s_{j-1}^{-200}$ (since $11{,}520 < 2^{256} \le s_{j-1}^{78}$).

Summing these bounds (and recalling $\mathcal{U}_0 = \mathcal{U}_0^{\mathrm{int}}$ and $s_j \ge 2^j s_0$) yields
$$\mathbb{P}_\beta(T_m \ne 0) \le \sum_{j=0}^{j_{\max}} s_j^{-200} + \sum_{j=1}^{j_{\max}} s_{j-1}^{-200} \le 2 \sum_{j=0}^{\infty} 2^{-j} s_0^{-200} = 4 s_0^{-200}.$$

*4. Combining via Lemma 3.3.* Inserting the three estimates into (7.1) and using $s_0^{-100} < 1/\beta$ (Section 6.1), we get for every $m \in \{0, \dots, 2N - 1\}$,
$$\mathbb{E}_\beta\big[|W_m - 1|^2\big] \le \frac{200{,}000}{\beta} + 2 s_0^{-198} + 16 s_0^{-200} \le \frac{200{,}000}{\beta} + 18 s_0^{-100} \le \frac{200{,}018}{\beta} \le \frac{250{,}000}{\beta} =: \varepsilon^2.$$
Since $\beta \ge 2 \times 10^8$, we have $\varepsilon^2 \le \frac{250{,}000}{2 \times 10^8} = \frac{1}{800} < \frac{1}{100}$, so $0 < \varepsilon < \frac{1}{10}$. Applying Lemma 3.3 with $M = 2N$ yields $|\mathbb{E}_\beta[f(\omega)]| \ge e^{-8 N \varepsilon^2}$, and hence
$$\mathbb{E}_\beta\big[\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big] \ge |\mathbb{E}_\beta[f(\omega)]|^2 \ge e^{-16 N \varepsilon^2}.$$
Because $2^N \le r/8 < 1 + r \le 1 + \|x - y\|_q$, we have $N < \frac{\log(1 + \|x - y\|_q)}{\log 2}$. Using $\frac{16}{\log 2} < \frac{16}{69/100} = \frac{1600}{69} < 24$ and $24 \varepsilon^2 = \frac{6 \times 10^6}{\beta} = \eta(\beta)$, we obtain
$$e^{-16 N \varepsilon^2} \ge (1 + \|x - y\|_q)^{-24 \varepsilon^2} = (1 + \|x - y\|_q)^{-\eta(\beta)} \ge \frac{1}{2}\,(1 + \|x - y\|_q)^{-\eta(\beta)}.$$
This completes the proof of Theorem 1.1. $\square$

### Proof of Proposition 1.2

Fix $\beta \ge 1$, a finite subset $\Lambda \subset \mathbb{Z}^2$, a disorder realization $\omega$, $q \in [1, \infty]$, and $x, y \in \Lambda$. Put $r := \|x - y\|_\infty$, so $\|x - y\|_q \le \|x - y\|_1 \le 2r$.

If $r \le 2$, then $1 + \|x - y\|_q \le 5 < 2^{100} \le 2^{100\beta}$, so $2(1 + \|x - y\|_q)^{-1/(100\beta)} > 1 \ge |\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}|$.

Assume $r \ge 3$, so $\log r \ge \log 3 > 1$ (since $e < 272/100 < 3$). For each $v \in \Lambda$, define
$$a_v := \frac{1}{50\beta}\log\!\left(\frac{r}{\max(1, \min(r, \|v - x\|_\infty))}\right),$$
so $a_x = \frac{\log r}{50\beta}$ and $a_y = 0$. The function
$$(\theta_v)_{v \in \Lambda} \longmapsto e^{\mathrm{i}(\theta_x - \theta_y)} \prod_{(u, w) \in \vec E_0(\Lambda)} e^{\beta \cos(\theta_u - \theta_w + \omega_{uw})}$$
is entire and $2\pi$-periodic in each complex variable $\theta_v \in \mathbb{C}$. Shifting the integration contour of each variable $\theta_v$ successively from $[0, 2\pi]$ to $[0, 2\pi] + \mathrm{i} a_v$ (by Cauchy's integral theorem on the rectangle with vertices $0, 2\pi, 2\pi + \mathrm{i} a_v, \mathrm{i} a_v$, whose vertical sides cancel by $2\pi$-periodicity) gives
$$\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda} = \frac{e^{-(a_x - a_y)}}{Z(\omega)} \int_{[0, 2\pi)^\Lambda} e^{\mathrm{i}(\theta_x - \theta_y)} \prod_{(u, w) \in \vec E_0(\Lambda)} e^{\beta \cos(\theta_u - \theta_w + \omega_{uw} + \mathrm{i}(a_u - a_w))}\,d\mu_\Lambda(\theta).$$
For any $(u, w) \in \vec E_0(\Lambda)$, put $\delta_{uw} := a_u - a_w$ and $\alpha_{uw} := \theta_u - \theta_w + \omega_{uw} \in \mathbb{R}$. Since $\cosh \delta_{uw} - 1 \ge 0$ and $\cos \alpha_{uw} \le 1$,
$$\operatorname{Re}\cos(\alpha_{uw} + \mathrm{i}\delta_{uw}) = \cos \alpha_{uw} \cosh \delta_{uw} = \cos \alpha_{uw} + \cos \alpha_{uw}(\cosh \delta_{uw} - 1) \le \cos \alpha_{uw} + (\cosh \delta_{uw} - 1).$$
Moreover, $\delta_{uw} \ne 0$ only when $\{\|u - x\|_\infty, \|w - x\|_\infty\} = \{d, d + 1\}$ for some integer $d \in \{1, \dots, r - 1\}$, in which case $|\delta_{uw}| = \frac{\log(1 + 1/d)}{50\beta} \le \frac{1}{50\beta d} \le 1$. For $|s| \le 1$, we have $\cosh s - 1 = \sum_{k=1}^\infty \frac{s^{2k}}{(2k)!} \le s^2 \sum_{k=1}^\infty \frac{1}{(2k)!} \le s^2(e - 2) \le s^2$. Taking moduli inside the integral cancels $Z(\omega)$ and yields
$$\big|\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}\big| \le \big|\langle e^{\mathrm{i}(\theta_x - \theta_y)} \rangle_{\omega, \beta, \Lambda}\big| \le \exp\!\left(-(a_x - a_y) + \beta \sum_{\{u, w\} \in E(\Lambda)} \delta_{uw}^2\right).$$
For each integer $d \ge 1$, the square $\{v \in \mathbb{Z}^2 : \|v - x\|_\infty \le d\}$ has $(2d + 1)^2$ sites and exactly $4(2d + 1) \le 12 d$ undirected bonds of $\mathbb{Z}^2$ leaving it. Since $E(\Lambda) \subseteq E(\mathbb{Z}^2)$ and $\log r > 1$,
$$\beta \sum_{\{u, w\} \in E(\Lambda)} \delta_{uw}^2 \le \frac{1}{2500\beta} \sum_{d=1}^{r-1} \frac{12 d}{d^2} \le \frac{12}{2500\beta}\left(1 + \int_1^{r-1} \frac{ds}{s}\right) \le \frac{12(1 + \log r)}{2500\beta} \le \frac{24\log r}{2500\beta} \le \frac{\log r}{100\beta}.$$
Hence $|\langle \cos(\theta_x - \theta_y) \rangle_{\omega, \beta, \Lambda}| \le \exp\!\big(-\frac{\log r}{50\beta} + \frac{\log r}{100\beta}\big) = r^{-1/(100\beta)}$. Since $1 + \|x - y\|_q \le 1 + 2r \le 3r$ and $3 < 2^{100} \le 2^{100\beta}$, we conclude $r^{-1/(100\beta)} \le 3^{1/(100\beta)}(1 + \|x - y\|_q)^{-1/(100\beta)} \le 2(1 + \|x - y\|_q)^{-1/(100\beta)}$. $\square$

---

## References

- **[GS22]** C. Garban and T. Spencer, *Continuous symmetry breaking along the Nishimori line*, Journal of Mathematical Physics **63**, 093302 (2022), DOI: `10.1063/5.0087024`, arXiv:2109.01617v3 (`https://arxiv.org/abs/2109.01617`). (All section, definition, lemma, corollary, theorem, remark, and question numbers cited above match the arXiv:2109.01617v3 source.)
- **[APV10]** V. Alba, A. Pelissetto, and E. Vicari, *Magnetic and glassy transitions in the square-lattice XY model with random phase shifts*, Journal of Statistical Mechanics: Theory and Experiment **2010**, P03006 (2010), DOI: `10.1088/1742-5468/2010/03/P03006`, arXiv:1001.3737 (`https://arxiv.org/abs/1001.3737`).
- **[Goe26]** D. Goel, *Berezinskii-Kosterlitz-Thouless Superfluid Transition Proven for Dilute 2D Continuum Bose Gases*, unrefereed preprint, Zenodo concept DOI: `10.5281/zenodo.25435166` (v1: `10.5281/zenodo.25435167`, 2026-12-20; v2: `10.5281/zenodo.25448979`, 2026-12-20; v3: `10.5281/zenodo.25563869`, 2026-12-23, `https://zenodo.org/records/25563869`; also `https://mathpreprints.org/AYKPQ.QGWNY`). Associated Palomar registry entry: `PALOMAR-2026-12-23-000012` v1 (`2026-12-23T00:45:08Z`, `https://palomar-registry.org/entry?id=PALOMAR-2026-12-23-000012&version=1`, listing `BoseGas2D.Planar.nishimori_line`; Lean 4 proof not independently re-run by us). Cited for prior-art disclosure only; not used in the proof.
