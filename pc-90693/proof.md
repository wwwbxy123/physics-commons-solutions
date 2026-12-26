# Explicit Critical Separation of Two Magnetic Ratios in the Three-Dimensional Ising Model

**Problem:** PC-90693 (3D Ising collection, block P3: Analytic understanding)

---

## 1. Statement of results, conventions, and prior art

### 1.1. Model and notation

Consider the nearest-neighbor ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$ with unit coupling, counting each unordered nearest-neighbor bond once. Let $e_1, e_2, e_3$ be the standard basis vectors of $\mathbb{Z}^3$. For $x = (x_1, x_2, x_3) \in \mathbb{Z}^3$, write
$$
|x| := \|x\|_\infty = \max_{1 \le i \le 3} |x_i|, \qquad \|x\|_1 := \sum_{i=1}^3 |x_i|.
$$
Two sites $x, y \in \mathbb{Z}^3$ are nearest neighbors, written $x \sim y$, if $\|x - y\|_1 = 1$. For a finite subset $\Lambda \subset \mathbb{Z}^3$, let $E(\Lambda) := \{\{x, y\} \subset \Lambda : x \sim y\}$ be the set of unordered nearest-neighbor edges inside $\Lambda$. For inverse temperature $\beta \ge 0$ and uniform magnetic field $h \in \mathbb{C}$, the free-boundary partition function on a nonempty finite set $\Lambda \subset \mathbb{Z}^3$ is
$$
Z_\Lambda(\beta, h) := \sum_{\sigma \in \{-1, +1\}^\Lambda} \exp\!\left(\beta \sum_{\{x, y\} \in E(\Lambda)} \sigma_x \sigma_y + h \sum_{x \in \Lambda} \sigma_x\right),
$$
and for $h \in \mathbb{R}$ we write $p_\Lambda(\beta, h) := |\Lambda|^{-1} \log Z_\Lambda(\beta, h)$ and $\langle \cdot \rangle_{\Lambda, \beta, h}$ for expectation under the corresponding Gibbs probability measure $\mathbb{P}_{\Lambda, \beta, h}(\sigma) \propto \exp(\beta \sum_{\{x,y\}\in E(\Lambda)} \sigma_x \sigma_y + h \sum_{x \in \Lambda} \sigma_x)$. We write $\log$ and $\ln$ interchangeably for the natural logarithm (using $\log$ for the pressure and $\ln$ in calculus steps). (Replacing the field term $h \sum_{x \in \Lambda} \sigma_x$ by $\beta h \sum_{x \in \Lambda} \sigma_x$ for $\beta > 0$ multiplies the $j$-th zero-field derivative by $\beta^j$ and the first zero modulus by $\beta^{-1}$, so both ratios $A(\beta)$ and $B(\beta)$ defined below are invariant under $h \mapsto \beta h$ for every $\beta \in (0, \beta_c)$.)

For integers $L \ge 1$ and reals $r \ge 0$, define the side-$L$ cube and centered cube
$$
Q^{(L)} := \{0, 1, \dots, L-1\}^3, \qquad \Lambda_r := \{x \in \mathbb{Z}^3 : |x| \le r\} = \Lambda_{\lfloor r \rfloor}.
$$
Write $Z_L(\beta, h) := Z_{Q^{(L)}}(\beta, h)$ and $p_L(\beta, h) := L^{-3} \log Z_L(\beta, h)$. As proved in Lemma 2.3, the infinite-volume free-boundary pressure
$$
p(\beta, h) := \lim_{L \to \infty} L^{-3} \log Z_L(\beta, h)
$$
exists in $\mathbb{R}$ for every $\beta \ge 0$ and $h \in \mathbb{R}$, and coincides with $\lim_{n \to \infty} p_{\Lambda_n}(\beta, h)$ since $\Lambda_n$ is a translate of $Q^{(2n+1)}$.

By the Griffiths–Kelly–Sherman (GKS) inequalities (Lemma 2.1), for every $\beta \ge 0$ and $h \ge 0$, the measures $\mathbb{P}_{\Lambda_n, \beta, h}$ converge weakly as $n \to \infty$ to a translation-invariant infinite-volume measure with expectation $\langle \cdot \rangle_{\beta, h}$, and as $h \downarrow 0$ these converge weakly to $\langle \cdot \rangle_\beta^+$. The critical inverse temperature is
$$
\beta_c := \inf\{\beta > 0 : \langle \sigma_0 \rangle_\beta^+ > 0\}.
$$
For $\beta \ge 0$ and $x, y \in \mathbb{Z}^3$, write $G_\beta(x) := \langle \sigma_0 \sigma_x \rangle_{\beta, 0}$, $G_\beta(x, y) := G_\beta(y - x)$, $g(n) := G_\beta(n e_1)$ for $n \in \mathbb{Z}_{\ge 0}$, and define the truncated susceptibility and full susceptibility
$$
X_r = X_r(\beta) := \sum_{x \in \Lambda_r} G_\beta(x) \quad (r \ge 0), \qquad \chi(\beta) := \sum_{x \in \mathbb{Z}^3} G_\beta(x) \in [1, \infty].
$$
For $0 \le \beta < \beta_c$, the function $h \mapsto p(\beta, h)$ is real-analytic near $h = 0$ and infinitely differentiable on $\mathbb{R}$ (Section 1.3 and Proposition 2.7). Define the zero-field pressure derivatives (taking $L \to \infty$ first at fixed $\beta < \beta_c$)
$$
\chi_j(\beta) := \left.\frac{\partial^j p(\beta, h)}{\partial h^j}\right|_{h = 0^+} = \left.\frac{\partial^j p(\beta, h)}{\partial h^j}\right|_{h = 0} \qquad (j = 2, 4, 6),
$$
and set $D_4(\beta) := -\chi_4(\beta)$. By Proposition 2.7, $\chi_2(\beta) = \chi(\beta) \in [1, \infty)$ and $D_4(\beta) \ge 2 \chi_2(\beta)^2 > 0$, so the fourth-cumulant length
$$
R(\beta) := \left(\frac{D_4(\beta)}{\chi_2(\beta)^2}\right)^{1/3}
$$
is well-defined and positive. Moreover, let $\alpha_1(\Lambda, \beta) > 0$ denote the smallest modulus of a zero of $h \mapsto Z_\Lambda(\beta, h)$ in $\mathbb{C}$ (all such zeros lie on $i\mathbb{R} \setminus \{0\}$ by Lemma 2.4). Proposition 2.7 shows that for every $\beta \in [0, \beta_c)$ the following three definitions of the first Lee–Yang zero modulus $\theta(\beta) \in (0, \pi/2]$ coincide:
1. the monotone limit $\lim_{L \to \infty} \alpha_1(Q^{(L)}, \beta) = \lim_{n \to \infty} \alpha_1(\Lambda_n, \beta)$;
2. the radius $r(\beta)$ of the largest open disk centered at $0$ in $\mathbb{C}$ to which $p(\beta, \cdot)$ extends holomorphically (with $\pm i r(\beta)$ genuine singularities of $p(\beta, \cdot)$);
3. $\inf \operatorname{supp}(\mu_\beta)$, where $\mu_\beta$ is the unique vague limit on $(0, \infty)$ of the normalized empirical measures of positive imaginary zero ordinates of $Z_L(\beta, \cdot)$.

Define the two dimensionless magnetic ratios
$$
A(\beta) := \frac{\chi_2(\beta)\,\chi_6(\beta)}{\chi_4(\beta)^2}, \qquad B(\beta) := \frac{\theta(\beta)^2\,(-\chi_4(\beta))}{6\,\chi_2(\beta)}.
$$
At $\beta = 0$, $p(0, h) = \log(2\cosh h)$ gives $\chi_2(0) = 1$, $\chi_4(0) = -2$, $\chi_6(0) = 16$, and $\theta(0) = \pi/2$, so $A(0) = 4$ and $B(0) = \pi^2/12$.

Throughout the paper, a *dyadic* integer means an integer of the form $2^k$ with $k \in \mathbb{Z}_{\ge 0}$. On $\mathbb{Z}^d$ ($d \in \{1, 2, 3\}$), we fix the Fourier transform convention
$$
\widehat{f}(k) := \sum_{x \in \mathbb{Z}^d} f(x) e^{-i k \cdot x}, \qquad f(x) = \int_{[-\pi, \pi]^d} \widehat{f}(k) e^{i k \cdot x} \frac{dk}{(2\pi)^d},
$$
so that $\widehat{f * g} = \widehat{f}\,\widehat{g}$ and $\langle f, g \rangle_{\ell^2} := \sum_x f(x)\overline{g(x)} = \int_{[-\pi,\pi]^d} \widehat{f}(k)\overline{\widehat{g}(k)}\,\frac{dk}{(2\pi)^d}$. For $G_\beta \in \ell^1(\mathbb{Z}^3)$ (at $\beta < \beta_c$), symmetry $G_\beta(-x) = G_\beta(x)$ implies $\widehat{G}_\beta(k) = \sum_{x \in \mathbb{Z}^3} G_\beta(x) e^{i k \cdot x}$ is real, continuous, $2\pi$-periodic in each coordinate, and invariant under all coordinate sign flips and permutations. For a kernel $K$ and real vectors $f, g$ we write $K(f, g) := \sum_{x, y} f(x) K(x, y) g(y)$, and for $u, v \in \ell^2(\mathbb{Z}^3)$ we write $\langle u, v \rangle_G := \langle u, G_\beta * v \rangle_{\ell^2}$ and $\|u\|_G := \langle u, u \rangle_G^{1/2}$. The lattice Laplacian is $(\Delta f)(x) := \sum_{j=1}^3 (f(x+e_j) + f(x-e_j) - 2 f(x))$, whose negative has Fourier symbol
$$
E(p) := \sum_{j=1}^3 E_1(p_j), \qquad E_1(t) := 2(1 - \cos t) = 4\sin^2(t/2).
$$
For $k \in [-\pi, \pi]^3$ we write $|k|_\infty := \max_{1 \le j \le 3} |k_j|$ and $\|k\|_1 := \sum_{j=1}^3 |k_j|$. We use the standard convention $0^0 = 1$ in moment formulas and power series.

### 1.2. Main results

All three theorems below are proved for the exact model of Section 1.1 on $\mathbb{Z}^3$, using only the five published peer-reviewed theorems listed in Section 1.3 and no unrefereed preprint premises, no scaling-limit or normal-families compactness arguments, no Monte Carlo inputs, and no numerical bootstrap inputs.

**Theorem 1.1 (Explicit critical separation of both magnetic ratios).** *For the nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ with unit coupling and free-boundary pressure $p(\beta, h)$ as in Section 1.1, set $\varepsilon_* := 10^{-3 \times 10^8}$. Then*
$$
\liminf_{\beta \uparrow \beta_c} \frac{\chi_2(\beta)\,\chi_6(\beta)}{\chi_4(\beta)^2} \ge 4 + \varepsilon_* > 4
\qquad\text{and}\qquad
\limsup_{\beta \uparrow \beta_c} \frac{\theta(\beta)^2\,(-\chi_4(\beta))}{6\,\chi_2(\beta)} \le \frac{\pi^2}{12} - \varepsilon_* < \frac{\pi^2}{12}.
$$
*More precisely, there exists $\beta_0 \in [1/6, \beta_c)$ (explicitly determined by a finite lower threshold on $\chi_2(\beta)$) such that for every $\beta \in [\beta_0, \beta_c)$, both $A(\beta) - 4 > 10^{-253400023} > \varepsilon_*$ and $\frac{\pi^2}{12} - B(\beta) > 10^{-253400023} > \varepsilon_*$.*

Theorem 1.1 follows directly by combining two modular results: an explicit subcritical box-susceptibility lower bound on the fourth-cumulant length $R(\beta)$, and an explicit quantitative Lee–Yang kernel stability bound.

**Theorem 1.2 (Explicit subcritical box lemma).** *Set $M := 2^{174}$, $r_0 := 2^{11300000}$, $\epsilon_0 := \frac{10^{-5}}{8000 M^2}$, $\epsilon' := \frac{\epsilon_0}{32000}$, $c_{D4} := 10^{-54200000}$, $\kappa_R := (c_{D4} (\epsilon')^2)^{1/3}$, and $c_{\mathrm{box}} := 10^{-36200000}$. For every $\beta \in [1/6, \beta_c)$ satisfying $\chi_2(\beta) > (2 r_0 + 1)^3 / \epsilon'$, let $s$ be the smallest dyadic integer with $X_s(\beta) \ge \epsilon' \chi_2(\beta)$. Then $s > r_0$, $R(\beta) \ge \kappa_R s$, and for every real $b \in (0, 1]$ with $b R(\beta) \ge 1$,*
$$
\frac{X_{b R(\beta)}(\beta)}{\chi_2(\beta)} \ge c_{\mathrm{box}}\, b^2.
$$
*In particular, $\lim_{\beta \uparrow \beta_c} R(\beta) = \infty$.*

**Theorem 1.3 (Quantitative Lee–Yang stability from a box-susceptibility floor).** *Let $\beta \in [0, \beta_c)$ and $c \in (0, 1]$, and put $b := c / 6000$. Assume that $b R(\beta) \ge 100$ and $X_{b R(\beta)}(\beta) / \chi_2(\beta) \ge c b^2$. Then*
$$
A(\beta) - 4 > 10^{-23} c^7 \qquad\text{and}\qquad \frac{\pi^2}{12} - B(\beta) > 10^{-23} c^7.
$$

### 1.3. External published premises

Aside from elementary analysis, linear algebra, and probability (Fourier inversion, Plancherel's theorem, Fubini's theorem, dominated/monotone convergence, Minkowski's integral inequality, Cauchy's residue theorem, Euler's product for $\sin z$, Weierstrass approximation, Helly's selection theorem on compact intervals, the Riesz representation theorem, the Kolmogorov extension theorem, the finite-dimensional Perron–Frobenius theorem, and the Kolmogorov forward equation for finite-state continuous-time Markov chains), the proof invokes **only** the following five peer-reviewed published results (each directly checked in its cited arXiv PDF and verified for errata via Crossref):

1. **Duminil-Copin and Tassion [DCT16]** (including the 2018 correction; checked in `arXiv:1502.03050v3`, unordered-pair convention verified in Definition 2.4): Theorem 2.1(2)–(3) and Section 2.1–2.2, giving for $\mathbb{Z}^3$ the equality $\beta_c = \tilde{\beta}_c := \sup\{\beta \ge 0 : \phi_\beta(S) < 1 \text{ for some finite } S \ni 0\}$ where $\phi_\beta(S) = \sum_{x \in S, y \in \mathbb{Z}^3 \setminus S, x \sim y} \tanh(\beta) \langle \sigma_0 \sigma_x \rangle_{S, \beta, 0}$; finiteness of $\sum_{x \in \mathbb{Z}^3} \langle \sigma_0 \sigma_x \rangle_\beta^+$ and exponential decay $\langle \sigma_0 \sigma_x \rangle_\beta^+ \le e^{-c(\beta)\|x\|_1}$ with $c(\beta) > 0$ for every $\beta \in (0, \beta_c)$; and the square-lattice critical point $\beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1 + \sqrt{2})$ (Section 2.2, item 3). (Continuity of the 3D phase transition at $\beta_c$ is not needed.)
2. **Aizenman and Duminil-Copin [ADC21]** (checked in `arXiv:1912.07973v4`, (1.16)–(1.18) and Sections 5.1–5.2; $\pm 1$ Ising spins lie in the Griffiths–Simon class and $d = 3 > 2$): Proposition 5.1 (Messager–Miracle-Solé monotonicity: $g(n)$ is nonincreasing and $g(\|x\|_1) \le G_\beta(x) \le g(|x|)$) and Proposition 5.2(1)–(3) (for $\beta < \beta_c$: uniqueness of the infinite-volume Gibbs state, convergence of finite-volume correlations under arbitrary specified or periodic boundary conditions to $\langle \cdot \rangle_{\beta, 0}$, and pointwise convergence of the periodic-torus Fourier transform $\sum_{x \in (-L, L]^3} e^{i p \cdot x} \langle \sigma_0 \sigma_x \rangle_{\mathbb{T}_{2L}^3, \beta, 0} \to \widehat{G}_\beta(p)$).
   *Note on printed typos in [ADC21, Section 5]:* We do **not** invoke [ADC21, (5.9), (5.20), or (5.27)–(5.35)] as premises. Specifically, for $H = -J\sum_{\{x,y\}} \tau_x \tau_y$ with scalar nearest-neighbor coupling $J > 0$ (on a periodic torus of even side $2L \ge 4$) and $E(p) = 2\sum_{j=1}^d (1-\cos p_j)$, (5.6) omits the prefactor $J/2$ and the additive term $-d J \sum_x \tau_x^2$ (a constant $-d J (2L)^d$ for $\pm 1$ spins), and (5.9) prints $E(p)\widehat{S}(p) \le 1/(2|J|\beta)$, whereas the correct bound is $1/(J\beta)$; in the Section 5 notation $|J| := \sum_y J_{0,y} = 2d J$ of [ADC21, p. 23], this equals $2d/(|J|\beta)$ (a factor of $4d$ relative to (5.9), or a factor of $2$ if $|J|$ is read as the scalar coupling $J$; for instance, at $J = 1$ on the 1D cycle of length $4$ at $\beta = \ln 2$, $E(\pi)\widehat{G}(\pi) > 1/(2\beta)$, verified in `verify.py`); (5.20) prints $(|p_1-p_2|+\delta, |p_1-p_2|-\delta)$ in place of $(s+\delta, s-\delta)$ with $s=(p_1+p_2)/2$; and (5.35) prints $(\ell/L)^{d-2}$ in place of $(L/\ell)^2$. Instead, we prove the infrared bound, Cartesian and diagonal spectral representations, and explicit sliding-scale bound completely in Section 3 (following [FSS76], [FILS78], and [ADC21, Proposition 5.3, Appendix A.3]).
3. **Ding, Song, and Sun [DSS23]** (checked in `arXiv:2107.09243v3`): Corollary 1.3, stating that on any finite graph with nonnegative ferromagnetic pair couplings and any real external field $g : V \to \mathbb{R}$ (possibly signed), $\langle \sigma_u \sigma_v \rangle_g - \langle \sigma_u \rangle_g \langle \sigma_v \rangle_g \le \langle \sigma_u \sigma_v \rangle_0$ for all $u, v \in V$.
4. **Ott [Ott20]** (checked in `arXiv:1905.12928v2`, Section 1.1, 1.3–1.4): Corollary 1.4, stating that for every $d \ge 1$ and $\beta < \beta_c(d)$, the periodic-torus infinite-volume pressure $\psi(\beta, h)$ is analytic in a neighborhood of $(\beta, 0)$.
5. **Jiang and Newman [JN24]** (checked in `arXiv:2210.03602v2`): Theorem 2 (attributed there to Lebowitz [Leb72] together with subcritical exponential decay), stating that for every $\beta \in [0, \beta_c)$, $h \mapsto p(\beta, h)$ is $C^\infty$ on $\mathbb{R}$ and for every $k \ge 1$, $\partial_h^k p_{\Lambda_n}(\beta, h) \to \partial_h^k p(\beta, h)$ uniformly on every compact subset of $\mathbb{R}$ as $n \to \infty$.
   *Note on [CJN23] and [JN24]:* Theorem 2 of [JN24] does not depend on [CJN23]. By contrast, Theorem 1 and Proposition 1 of [JN24] rely on [CJN23, Theorem 1], whose original proof contained an incorrect inequality (43) in Proposition 2, corrected in the unrefereed erratum [CJN26]. To avoid relying on [CJN26] (or the flawed step of [CJN23]) as a premise, we give the complete proof of Ursell monotonicity (Lemma 2.5 and Proposition 2.6) and of the subcritical part of [JN24, Propositions 1–3 and Theorem 1] (Proposition 2.7, also restoring the factor $1/|\Lambda|$ omitted on the right-hand side of [JN24, (26)]).

All unrefereed preprints and prior Physics Commons submissions cited below ([CJN26], [Hua26], [Nar26], [Shm26], [CX26], [Yu26], [Qia26], [Dam26]) are credited for their ideas, structures, and prior bounds, and **none** of them is used as an unproved premise: every lemma adapted from them is proved in full here.

### 1.4. Per-statement prior-art comparison

| Statement | Classification | Closest prior work (exact location) and relation |
| --- | --- | --- |
| Theorem 1.1 | generalization/refinement | [Dam26, `proof.md` §1 Theorem] gave qualitative (no explicit $\varepsilon$) strict separation conditional on unrefereed [Hua26], [Nar26]; [Qia26, `proof.md`] gave conditional subpower separation; [Yu26, §1 Theorem, (1)] gave non-strict bounds (strict at each fixed $0 < \beta < \beta_c$). Here: zero unrefereed premises and explicit $\varepsilon_* = 10^{-3\times 10^8}$ (and $10^{-253400023}$). |
| Theorem 1.2 | generalization/refinement | [Dam26, `box.md` (B1)] stated a qualitative subcritical box lemma, sketching the adaptation of [Hua26, §§6–11] in bullet form and relying on [Nar26]. Here: complete proof (without scaling-limit compactness) with explicit $c_{\mathrm{box}} = 10^{-36200000}$ and explicit $\chi_2$ threshold. |
| Theorem 1.3 | new | Replaces the qualitative normal-families / imaginary-periodicity argument of [Dam26, `proof.md` §§3–4] with an explicit $10^{-23} c^7$ bound by combining [Yu26, §§2–5] and the tilted-variance decomposition of [CX26, Prop. 3.1, (3.2), Lemma 3.2]. |
| Lemma 2.1 | independent re-derivation / rigorous certification of known result | Classical random-current switching and GKS I/II; cf. [ADC21, §§3.1–3.2, App. A.2], [Hua26, §2.1], [DCT16, §2.3]. Proved in full (with ghost vertex and wired comparison). |
| Lemma 2.2 | independent re-derivation / rigorous certification of known result | [Hua26, §2.2, (7)–(10)] (extending [ADC21, §3.2, App. A.2]). Proved in full, checking all vertex coincidences explicitly. |
| Lemma 2.3 | independent re-derivation / rigorous certification of known result | Standard pressure existence; $1/6 < \beta_c < 1/2$ and $\chi(\beta) \uparrow \infty$ deduced from [DCT16, Thm. 2.1, §2.1–2.2, Prop. 2.2] without invoking continuity at $\beta_c$. |
| Lemma 2.4 | independent re-derivation / rigorous certification of known result | [LY52], [Asa70], and [JN24, (25), (27)–(30)]. Proved in full via Asano contraction and Euler's sine product (no Hadamard theorem needed). |
| Lemma 2.5 | independent re-derivation / rigorous certification of known result | [CJN26, Lemma 1, (8)] (unrefereed erratum to [CJN23]). Re-proved in full with explicit $u_0 = v_0$ and $l_u \ge 2$ checks. |
| Proposition 2.6 | independent re-derivation / rigorous certification of known result | [CJN23, Thm. 1], corrected in [CJN26, Thm. 1, Prop. 1]. Re-proved in full so it is not an unrefereed premise. |
| Proposition 2.7 | independent re-derivation / rigorous certification of known result | [JN24, Props. 1–3, Thm. 1] (for $\beta < \beta_c$), using [Ott20, Cor. 1.4] and [JN24, Thm. 2] (cf. [Leb72]); adds explicit Pringsheim singularity at $\pm i r(\beta)$, all-$L$ convergence of $Q^{(L)}$, and uniqueness/edge of $\mu_\beta$. |
| Lemma 3.1 | independent re-derivation / rigorous certification of known result | Pointwise bound from [ADC21, Prop. 5.1] (cf. [Shm26, (28)]); bipartite spectral floor as in [Shm26, proof of Thm. 16], with explicit constants $3/4$ and $1/204$. |
| Lemma 3.2 | independent re-derivation / rigorous certification of known result | [FSS76], [FILS78]; corrects the normalization of [ADC21, (5.9)] and passes to $\mathbb{Z}^3$ via [ADC21, Prop. 5.2(3)]. |
| Lemma 3.3 | independent re-derivation / rigorous certification of known result | [ADC21, Prop. 5.3, App. A.3]; proved directly for $\pm 1$ Ising spins retaining the possible $\lambda = 0$ atom $c_0(p_\perp)$ and explicit $m_0 > 0$. |
| Lemma 3.4 | independent re-derivation / rigorous certification of known result | [ADC21, §5.3, (5.20)] (cf. [FILS78]); corrects the argument typo in [ADC21, (5.20)] and gives the explicit $-\frac{1}{2\beta}$ shift via a $T T^* \succeq 0$ diagonal transfer matrix. |
| Proposition 3.5 | generalization/refinement | Explicit Fejér-kernel proof of the sliding-scale infrared bound of [ADC21, Thm. 5.6] (bypassing (5.27)–(5.35)) and spectral lower bound of [Shm26, Lemma 14], with explicit constants $8000$, $32000$, $240$, $150000$, $248$, $612$. |
| Lemma 4.1 | independent re-derivation / rigorous certification of known result | [Hua26, §7, Prop. 7.1, (27)–(28)], using [DSS23, Cor. 1.3]; includes explicit Woodbury formula and zero-extension check. |
| Corollary 4.2 | independent re-derivation / rigorous certification of known result | [Hua26, proof of Cor. 7.2] and [Shm26, Lemma 15]. Re-proved in full with explicit infinite-volume passage. |
| Proposition 4.3 | generalization/refinement | Quantitative version of the cube-boundary prediction step of [Shm26, proof of Thm. 16, (29)–(30)] (with $16R$ in place of $20R$, explicit tent and $C^1$ cutoff, and $C_P = 6 \times 10^{18}$). |
| Corollary 4.4 | new | Quadratic iteration of Proposition 4.3 giving explicit subcritical linear growth ($C_{\mathrm{lin}} = 2 \times 10^{23}$) and $g(32s) \ge 10^{-28} X_s/s^3$ for $X_R \le 10^{-5}\chi$, bypassing [Nar26, §§3–5] and log-convexity (cf. [Dam26, `box.md` §1]). |
| Proposition 5.1 | independent re-derivation / rigorous certification of known result | [Hua26, Prop. 3.1, (11)–(12)]. Re-proved in full, recording the exact expectation $(\sum_\pi R_\pi^2 - L^2)/4$ (matching [Hua26, p. 7]). |
| Proposition 5.2 | independent re-derivation / rigorous certification of known result | [Hua26, Prop. 3.2, (13)]. Re-proved in full, including the leaf trick for coincidences and smearing. |
| Lemma 6.1 | independent re-derivation / rigorous certification of known result | [Hua26, Lemmas 8.1–8.3, (30)–(33)]. Re-proved in full (with all coincidence and deleted-site cases checked). |
| Lemma 6.2 | generalization/refinement | Explicit subcritical quantification of [Hua26, §8.2, (34)–(38), Lemma 8.4], using the block fourth cumulant $\delta_r$ on $\Lambda_{5r}$ directly (bypassing [Hua26, (18)]). |
| Lemma 6.3 | generalization/refinement | Explicit subcritical quantification of [Hua26, Lemma 8.5, (39)] with constant $48000$, using [DSS23, Cor. 1.3]. |
| Proposition 6.4 | generalization/refinement | Explicit subcritical quantification of [Hua26, Prop. 8.6, (40)] via $\tilde{\sigma} = s/m$ cancellation. |
| Lemma 6.5 | independent re-derivation / rigorous certification of known result | [Hua26, §9, (41)–(42)]. Re-proved in full. |
| Proposition 6.6 | generalization/refinement | Refines [Hua26, Lemma 9.1, (43)–(44)] by replacing Grönwall's $e^{Ct}$ and martingale isometry with a dissipative Kolmogorov-forward ODE estimate using $L_s \succeq 0$, yielding an explicit polynomial-in-$t$ bound $10^{156} t^{11} \sqrt{\xi_r}$. |
| Proposition 6.7 | generalization/refinement | Explicit subcritical quantification of [Hua26, Thm. 10.1, (45)–(46)] with explicit four-term error $\mathcal{E}_{10}$. |
| Lemma 7.1 | independent re-derivation / rigorous certification of known result | Classical Stieltjes/complete-Bernstein reciprocal representation (proved directly via interlacing and Helly's theorem), applied to Lemma 3.3 to obtain $c_n(p_\perp) \le 0$ for $\lvert n \rvert \ge 2$. |
| Lemma 7.2 | new | Explicit 1D $\ell^2$ tail bound for $G_\beta^{-1}$ directly from Lemma 7.1 and Proposition 3.5 (constant $13000$). |
| Lemma 7.3 | new | Explicit 5-fold box-convolution test functions $b, d$, $G_\beta^{-1} b$ norm bounds, and anisotropic-box $B_L$ tail bound ($C_{rb} = 10^{17}$). |
| Lemma 7.4 | new | Finite-scale substitute (without scaling-limit compactness) for [Hua26, Lemma 6.2, Cor. 10.2, §11] and [Nar26, Lemma 8], using a fixed-cutoff $h$-pigeonhole, 1-fold smoothing, and Schur's test on $f_+^{\mathrm{in}}$. |
| Proposition 7.5 | generalization/refinement | Explicit subcritical counterpart (without scaling-limit compactness) of [Nar26, Prop. 9] (and [Dam26, `box.md` §2]) via the continuous functional $J_*$ and a 3-step 1D Stieltjes dilation ($D = 2^{48}$, $\alpha = 25/16$, $\delta_* = 10^{-13547760}$, $r_0 = 2^{11300000}$). |
| Proposition 7.6 | generalization/refinement | Explicit subcritical counterpart of [Nar26, §8, proof of Thm. 1] and [Dam26, `box.md` §3], giving $D_4 \ge c_{D4} s^3 X_s^2$ with $c_{D4} = 10^{-54200000}$ and deducing Theorem 1.2. |
| Lemma 8.1 | generalization/refinement | Exact $W_4, W_6$ and positivity from [Yu26, §3] and [Dam26, `kernels.md`], and generating kernel $W_0$ from [Dam26, `kernels.md`]; $\operatorname{sech}^2 * \operatorname{sech}^2$ form as in [CX26, Lemma 3.2]; sharp pointwise ratios $W_4 \ge \frac{1}{5} W_0$, $W_6 \ge \frac{8}{175} W_0$ and shift bound $W_0(x-u) \le e^{2\lvert x \rvert} W_0(u)$ established for stability. |
| Lemma 8.2 | generalization/refinement | $F_4, F_6$ identities and signs from [Yu26, §4] and [Dam26, `kernels.md`]; $K_0(d, x)$ decomposition as in [CX26, Prop. 3.1, (3.2)] (in single-zero form, covering the same $d \in (0, \pi)$ range as $0 < b < 2$ in [CX26] under $d = \pi b / 2$), with explicit new bound $\lvert K_0(d, x) \rvert \le 24(x+5) e^{-2x} K_0(d, 0)$ for all $d \in (0, \pi)$ and $x \ge 1$. |
| Proposition 8.3 | new | Quantitative upper bounds on $M'(x)$ and $M(x)$ for $x \ge 1$ controlled directly by $\delta_4$ or $\delta_6$, passed to infinite volume via [JN24, Thm. 2] at fixed scales $a_4, a_6$. |
| Lemma 8.4 | independent re-derivation / rigorous certification of known result | [Dam26, `proof.md` §4, (4)]. Re-proved in full from Lemma 2.1 and [JN24, Thm. 2]. |

### 1.5. Scope, limitations, and exact-arithmetic verification

Theorem 1.1 establishes both strict critical inequalities of PC-90693 for the nearest-neighbor unit-coupling ferromagnetic Ising model on $\mathbb{Z}^3$ with the explicit constant $\varepsilon_* = 10^{-3 \times 10^8}$ (and $10^{-253400023}$). Several limitations should be noted plainly: (i) the constant $\varepsilon_*$ is extremely small and is not numerically tight (we prioritized short, easily checked estimates over optimizing the exponent; Theorem 1.3 provides the modular bound $10^{-23} c^7$ should $c_{\mathrm{box}}$ be improved); (ii) we do not prove that $\lim_{\beta \uparrow \beta_c} A(\beta)$ or $\lim_{\beta \uparrow \beta_c} B(\beta)$ exists, nor do we compute their values or construct a continuum 3D Ising CFT; (iii) the proof is restricted to $\mathbb{Z}^3$ with isotropic nearest-neighbor couplings (for instance, the four-dimensional analogue of the box lemma, with $R = (-\chi_4/\chi_2^2)^{1/4}$, fails in $d = 4$ due to logarithmic triviality); and (iv) the proof has not been formalized in a proof assistant.

The companion script `verify.py` (pure Python 3 standard library: `fractions.Fraction`, `itertools`, with no floating-point literals, no `float()` calls, and no `assert` statements) checks in exact rational arithmetic all transcendental enclosures, the symbolic polynomial identities for $W_j, G_j, h_j$, the $4096$-entry $\mathbb{F}_2^2$ sign algebra and three multigraph counts, exact finite-graph random-current and Ursell identities, the $C^1$ cutoff and reflection-recurrence checks, every numerical inequality in the constant chain (via exact $(m, e) \mapsto m \cdot 10^e$ arithmetic), and five failing negative controls. It certifies those algebraic, finite-graph, and numerical steps, and does not substitute for reading the analytic and probabilistic proofs below.

---

## 2. Random currents, Lee–Yang zeros, Ursell monotonicity, and the thermodynamic limit

### 2.1. Random-current switching and correlation identities

Let $D = (V_D, E_D)$ be a finite simple graph with nonnegative finite couplings $K = (K_e)_{e \in E_D} \in [0, \infty)^{E_D}$. Define the zero-field partition function $Z_{D, K, 0} := \sum_{\sigma \in \{\pm 1\}^{V_D}} \exp(\sum_{e=\{u,v\}\in E_D} K_e \sigma_u \sigma_v)$, the normalized partition function $\widetilde{Z}_D := 2^{-|V_D|} Z_{D, K, 0}$ (with $\widetilde{Z}_\emptyset := 1$), and expectation $\langle \cdot \rangle_D := \langle \cdot \rangle_{D, K, 0}$. For $A \subset V_D$, put $\sigma_A := \prod_{x \in A} \sigma_x$ ($\sigma_\emptyset := 1$).

A *current* on $D$ is a map $n : E_D \to \mathbb{Z}_{\ge 0}$, with weight $w(n) := \prod_{e \in E_D} K_e^{n_e} / n_e!$ (with $0^0 = 1$). Its *source set* (boundary) is $\partial n := \{x \in V_D : \sum_{e \ni x} n_e \text{ is odd}\}$. When listing vertices as a source specification, we write $A$ for the set of vertices appearing with odd multiplicity in the list, and juxtaposition denotes symmetric difference $\triangle$; in particular $aa = \emptyset$ (also written $0$ in superscripts). Expanding $\exp(K_e \sigma_u \sigma_v) = \sum_{n_e=0}^\infty \frac{K_e^{n_e}}{n_e!} (\sigma_u \sigma_v)^{n_e}$ and averaging over the uniform measure on $\{\pm 1\}^{V_D}$ (the series converges absolutely since $\sum_n w(n) = \exp(\sum_e K_e) < \infty$) yields
$$
\widetilde{Z}_D \langle \sigma_A \rangle_D = \sum_{\partial n = A} w(n) \qquad (A \subset V_D). \tag{2.1}
$$
For $k \ge 1$ source sets $A_1, \dots, A_k \subset V_D$, whenever $\prod_{j=1}^k \langle \sigma_{A_j} \rangle_D > 0$, let $\mathbb{P}_D^{A_1, \dots, A_k}$ (with expectation $\mathbb{E}_D^{A_1, \dots, A_k}$) denote the product law of $k$ independent currents $(n^{(1)}, \dots, n^{(k)})$ where $n^{(j)}$ has probability proportional to $w(n^{(j)}) \mathbf{1}_{\partial n^{(j)} = A_j}$. Any formula of the form $(\prod_j \langle \sigma_{A_j} \rangle_D) \mathbb{E}_D^{A_1, \dots, A_k}[F]$ is understood as the unnormalized sum $\widetilde{Z}_D^{-k} \sum_{\partial n^{(j)} = A_j} (\prod_j w(n^{(j)})) F(n^{(1)}, \dots, n^{(k)})$, which equals $0$ whenever some $\langle \sigma_{A_j} \rangle_D = 0$.

Given a total current $M : E_D \to \mathbb{Z}_{\ge 0}$, form the labelled multigraph $\mathcal{M}$ on $V_D$ having $M_e$ distinguished copies of each edge $e \in E_D$, and set
$$
c_M^{(k)} := \widetilde{Z}_D^{-k} \prod_{e \in E_D} \frac{K_e^{M_e}}{M_e!}. \tag{2.2}
$$
Assigning each labelled edge copy one of $k$ colours produces multiplicities $(n^{(1)}, \dots, n^{(k)})$ with $\sum_{j=1}^k n^{(j)} = M$ in $\prod_e M_e! / \prod_{j=1}^k n_e^{(j)}!$ ways, so for any nonnegative (or bounded) function $F$ of $(n^{(1)}, \dots, n^{(k)})$,
$$
\widetilde{Z}_D^{-k} \sum_{\substack{n^{(1)}, \dots, n^{(k)} \\ \partial n^{(j)} = A_j}} F(n^{(1)}, \dots, n^{(k)}) \prod_{j=1}^k w(n^{(j)}) = \sum_{M : \partial M = A_1 \triangle \cdots \triangle A_k} c_M^{(k)} \sum_{\substack{\text{colourings of } \mathcal{M} \\ \partial n^{(j)} = A_j}} F(n^{(1)}, \dots, n^{(k)}). \tag{2.3}
$$

**Lemma 2.1 (Switching and GKS inequalities).** *Let $D = (V_D, E_D)$ be a finite simple graph with couplings $K_e \ge 0$.*
1. *(Two-colour switching.) Fix a labelled multigraph $\mathcal{M}$ on $V_D$ with $\partial M = C$, and let $A \subset V_D$. A two-colouring $(n^{(1)}, n^{(2)})$ of $\mathcal{M}$ with $\partial n^{(1)} = A$ (hence $\partial n^{(2)} = A \triangle C$) exists if and only if every connected component of $\mathcal{M}$ contains an even number of vertices of $A$. Whenever this holds, the number of such two-colourings equals the number of two-colourings with $\partial n^{(1)} = \emptyset$ and $\partial n^{(2)} = C$.*
2. *(GKS I and II with nonnegative fields.) For any external field $h = (h_v)_{v \in V_D} \in [0, \infty)^{V_D}$ and any $A, B \subset V_D$,*
   $$
   \langle \sigma_A \rangle_{D, K, h} \ge 0, \qquad \langle \sigma_{A \triangle B} \rangle_{D, K, h} \ge \langle \sigma_A \rangle_{D, K, h} \langle \sigma_B \rangle_{D, K, h}.
   $$
   *Consequently, $\langle \sigma_A \rangle_{D, K, h}$ is nondecreasing in every $K_e \ge 0$ and every $h_v \ge 0$, and if $D'$ is a subgraph of $D$ containing $A$ (with $K'_e \le K_e$ and $h'_v \le h_v$), then $\langle \sigma_A \rangle_{D', K', h'} \le \langle \sigma_A \rangle_{D, K, h}$.*
3. *(Wired-boundary comparison.) Let $U \subsetneq V_D$ and let $\langle \cdot \rangle_{U, K}^+$ denote the zero-field expectation on $D$ conditioned on $\sigma_v = +1$ for all $v \in V_D \setminus U$. Then for every $A \subset U$ of even cardinality, $\langle \sigma_A \rangle_{D[U], K, 0} \le \langle \sigma_A \rangle_{D, K, 0} \le \langle \sigma_A \rangle_{U, K}^+$, where $D[U]$ is the induced subgraph on $U$.*

*Proof.* (1) Identify a two-colouring with the subset $F \subset E(\mathcal{M})$ of edges given colour $1$. In any connected component $H$ of $\mathcal{M}$, the sum of degrees of $F \cap E(H)$ is $2|F \cap E(H)|$, so $|(\partial F) \cap V(H)|$ must be even. Conversely, if $|A \cap V(H)|$ is even for every component $H$, pair the vertices of $A \cap V(H)$ and join each pair by a simple path of labelled edges in $H$; the symmetric difference $F_0$ of all these paths satisfies $\partial F_0 = A$. The involution $F \mapsto F \triangle F_0$ is then a bijection between $\{F : \partial F = \emptyset\}$ and $\{F : \partial F = A\}$.

(2) First suppose $h = 0$. Then $\langle \sigma_A \rangle_D \ge 0$ by (2.1). By (2.3) with $k = 2$ and part (1), for every $M$ with $\partial M = A \triangle B$, the count of splits with $(\partial n^{(1)}, \partial n^{(2)}) = (A, B)$ is at most the count with $(\emptyset, A \triangle B)$ (equal if feasible, $0$ otherwise). Multiplying by $c_M^{(2)} \ge 0$ and summing over $M$ gives $\langle \sigma_A \rangle_D \langle \sigma_B \rangle_D \le \langle \sigma_{A \triangle B} \rangle_D$. For general $h \in [0, \infty)^{V_D}$, adjoin a ghost vertex $\star \notin V_D$ to form $D_\star$ with new edges $\{v, \star\}$ of coupling $h_v \ge 0$. Conditioning on $\sigma_\star = +1$ gives $\mathbb{P}_{D, K, h}$, and global spin-flip symmetry $\sigma \mapsto -\sigma$ on $D_\star$ yields $\langle \sigma_A \rangle_{D, K, h} = \langle \sigma_A \sigma_\star^{|A|} \rangle_{D_\star, 0}$. Set $A' := A$ if $|A|$ is even and $A' := A \cup \{\star\}$ if $|A|$ is odd, and define $B'$ analogously. Since $|A| + |B| \equiv |A \triangle B| \pmod 2$, we have $A' \triangle B' = (A \triangle B)'$, so applying the zero-field inequalities to $A'$ and $B'$ gives both claims. Since $\partial_{K_{\{u,v\}}} \langle \sigma_A \rangle_{D, K, h} = \langle \sigma_{A \triangle \{u,v\}} \rangle - \langle \sigma_A \rangle \langle \sigma_{\{u,v\}} \rangle \ge 0$ and $\partial_{h_v} \langle \sigma_A \rangle_{D, K, h} = \langle \sigma_{A \triangle \{v\}} \rangle - \langle \sigma_A \rangle \langle \sigma_v \rangle \ge 0$, monotonicity in $K$ and $h$ follows. For a subgraph $D'$, first adjoin the vertices $V_D \setminus V_{D'}$ as isolated spins with zero incident couplings (leaving $\langle \sigma_A \rangle$ unchanged), then increase couplings and fields to $K$ and $h$.

(3) The lower bound follows from (2). For the upper bound, add (or increase) a coupling $\lambda > 0$ between every pair of distinct vertices in $V_D \setminus U$ to form $D^{(\lambda)}$. By (2), $\langle \sigma_A \rangle_{D, K, 0} \le \langle \sigma_A \rangle_{D^{(\lambda)}, 0}$. As $\lambda \to \infty$, the total probability of configurations not constant on $V_D \setminus U$ is $O(e^{-2\lambda}) \to 0$, while by spin-flip symmetry the two events $\{\sigma|_{V_D \setminus U} \equiv +1\}$ and $\{\sigma|_{V_D \setminus U} \equiv -1\}$ have equal probability and yield the same conditional expectation of $\sigma_A$ (since $|A|$ is even). Thus $\lim_{\lambda \to \infty} \langle \sigma_A \rangle_{D^{(\lambda)}, 0} = \langle \sigma_A \rangle_{U, K}^+$. $\square$

In particular, on $\mathbb{Z}^3$, for $\beta \ge 0$, $h \ge 0$, and any finite $A \subset \mathbb{Z}^3$, $\langle \sigma_A \rangle_{\Lambda, \beta, h}$ is nondecreasing in $\Lambda$ and bounded by $1$, so $\langle \sigma_A \rangle_{\beta, h} := \lim_{n \to \infty} \langle \sigma_A \rangle_{\Lambda_n, \beta, h} = \sup_{\Lambda \supset A} \langle \sigma_A \rangle_{\Lambda, \beta, h}$ exists and is invariant under all lattice translations and (for $h \ge 0$) all coordinate reflections and permutations. Because every cylinder indicator $\mathbf{1}_{\sigma|_F = \eta} = 2^{-|F|} \prod_{x \in F} (1 + \eta_x \sigma_x)$ is a finite linear combination of spin products, this gives weak convergence $\mathbb{P}_{\Lambda_n, \beta, h} \Rightarrow \mathbb{P}_{\beta, h}$ (and similarly $\mathbb{P}_{\beta, h} \Rightarrow \mathbb{P}_\beta^+$ as $h \downarrow 0$ since $\langle \sigma_A \rangle_{\beta, h}$ is nondecreasing in $h \ge 0$). Note also that $G_\beta(x) \le \langle \sigma_0 \sigma_x \rangle_\beta^+$ for all $x \in \mathbb{Z}^3$.

On a finite zero-field graph $D$, write $G_D(i, j) := \langle \sigma_i \sigma_j \rangle_D$ and define the fourth Ursell function and half-negative fourth cumulant
$$
U_{4, D}(i, j, k, l) := \langle \sigma_i \sigma_j \sigma_k \sigma_l \rangle_D - G_D(i, j) G_D(k, l) - G_D(i, k) G_D(j, l) - G_D(i, l) G_D(j, k),
$$
$$
J_D(i, j, k, l) := -\frac{1}{2} U_{4, D}(i, j, k, l). \tag{2.4}
$$
**Zero-extension convention:** Whenever $H$ is an induced subgraph of $D$ (obtained by deleting vertices), we extend $G_H$ and $J_H$ to all of $V_D$ by setting $G_H(i, j) := 0$ if $\{i, j\} \not\subset V_H$ (including $G_H(i, i) = 0$ for $i \notin V_H$) and $J_H(i, j, k, l) := 0$ if $\{i, j, k, l\} \not\subset V_H$. Note that for any $a, z, w \in V_D$, direct substitution of $\sigma_z^2 = 1$ gives $J_D(a, z, z, w) = G_D(a, z) G_D(z, w)$, and under zero extension $J_H(a, z, z, w) = G_H(a, z) G_H(z, w)$ holds for all $a, z, w \in V_D$ as well (both sides vanish if $\{a, z, w\} \not\subset V_H$). We extend $J_D$ (and the infinite-volume limit $J_\beta$) multilinearly to finitely supported real vectors.

For two currents $(n_1, n_2)$ on $D$, connectivity (written $x \leftrightarrow y$) always refers to the graph $(V_D, \{e \in E_D : n_1(e) + n_2(e) > 0\})$. Under $\mathbb{P}_D^{ij, 0}$ (with $i, j \in V_D$), if $i \ne j$ then $i$ and $j$ are the only odd-degree vertices of $n_1 + n_2$, so they lie in the same connected component; denote this component (or the component of $i$ when $i = j$, possibly $\{i\}$) by $C_{ij}$.

**Lemma 2.2 (One-visit, four-mark, expected-loss, and two-visit identities; after [Hua26, §2.2]).** *Let $D = (V_D, E_D)$ be a finite simple graph with couplings $K_e \ge 0$, and write $G = G_D$, $J = J_D$. For all vertices $a, b, i, j, k, l \in V_D$ (with arbitrary coincidences allowed):*
$$
G(i, j)\,\mathbb{P}_D^{ij, 0}(l \in C_{ij}) = G(i, l)\,G(l, j), \tag{2.5}
$$
$$
J(i, j, k, l) = G(i, j)\,G(k, l)\,\mathbb{P}_D^{ij, kl}(i, j, k, l \text{ lie in one component}) \ge 0. \tag{2.6}
$$
*Moreover, under $\mathbb{P}_D^{ab, 0}$, put $C_* := C_{ab}$, $H := D[V_D \setminus C_*]$, and $d := G(i, l) - G_H(i, l)$ (using zero extension). Then*
$$
G(a, b)\,\mathbb{E}_D^{ab, 0}[d] = J(a, b, i, l), \tag{2.7}
$$
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(i, l \in C_*) = G(i, l)\big(G(a, i)G(b, l) + G(a, l)G(b, i)\big) - G(a, b)\,\mathbb{E}_D^{ab, 0}[d^2]. \tag{2.8}
$$

*Proof.* For (2.5), fix a total $M$ with $\partial M = \{i\} \triangle \{j\}$. A split with boundaries $(\{i\}\triangle\{l\}, \{l\}\triangle\{j\})$ is feasible by Lemma 2.1(1) if and only if every component of $\mathcal{M}$ meets $\{i\}\triangle\{l\}$ in an even number of vertices, which holds if and only if $l \in C_{ij}$ (both when $l = i$ and when $l \ne i$, and both when $i = j$ and when $i \ne j$). By Lemma 2.1(1) and (2.3), summing over $M$ gives (2.5).

For (2.6), check coincidences first. If $i = j$, then $J(i, i, k, l) = G(i, k)G(i, l)$, while the right-hand side is $G(k, l)\mathbb{P}_D^{0, kl}(i \in C_{kl}) = G(i, k)G(i, l)$ by (2.5) (and symmetry of the two currents). The case $k = l$ is identical. If $i \ne j$, $k \ne l$, and $\{i, j\} \cap \{k, l\} \ne \emptyset$, say $i = k$ (the other three cases are symmetric), then $J(i, j, i, l) = G(i, j)G(i, l)$, while in every $(ij, il)$ pair we have $j \leftrightarrow i$ in $n_1$ and $i \leftrightarrow l$ in $n_2$, so $i, j, l$ always lie in one component of $n_1 + n_2$ and the right-hand side is $G(i, j)G(i, l)$. Finally, suppose $i, j, k, l$ are distinct, and fix $M$ with $\partial M = \{i, j, k, l\}$. Let $N_0(M)$ be the number of two-colourings of $\mathcal{M}$ with boundary $(\emptyset, \{i, j, k, l\})$. Every component of $\mathcal{M}$ meets $\{i, j, k, l\}$ in $0$, $2$, or $4$ vertices. If all four lie in one component, then all three pairing splits $(ij, kl)$, $(ik, jl)$, $(il, jk)$ are feasible and each has count $N_0(M)$, so $\frac{1}{2}(3 N_0(M) - N_0(M)) = N_0(M)$, which equals the count of $(ij, kl)$ splits with all four connected. Otherwise the four marks split into two pairs in distinct components, so precisely one pairing split is feasible, giving $\frac{1}{2}(N_0(M) - N_0(M)) = 0$, matching the count of $(ij, kl)$ splits with all four connected. Multiplying by $c_M^{(2)}$ and summing over $M$ proves (2.6).

For (2.7) and (2.8), if $G(a, b) = 0$, then $a \ne b$ and no path of positive-coupling edges joins $a$ to $b$, so $a$ and $b$ lie in distinct connected components of $(V_D, \{K_e > 0\})$; then $J(a, b, i, l) = 0$ by (2.6), and $G(i, l) G(a, i) G(b, l) = G(i, l) G(a, l) G(b, i) = 0$, so both sides of (2.7)–(2.8) are $0$. In general, for any $A \subset V_D$ containing $\{a, b\}$, let $T_{ab}(A)$ be the sum of $w(n_1) w(n_2)$ over pairs of currents on $D[A]$ with $\partial n_1 = \{a\} \triangle \{b\}$, $\partial n_2 = \emptyset$, and $(A, \{n_1 + n_2 > 0\})$ connected. On the event $\{C_* = A\}$ in $(ab, 0)$, every edge between $A$ and $V_D \setminus A$ has $n_1(e) = n_2(e) = 0$, so the weights factor as
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(C_* = A) = \frac{T_{ab}(A)\,\widetilde{Z}_{D[V_D \setminus A]}^2}{\widetilde{Z}_D^2}, \tag{2.9}
$$
and conditionally on $C_* = A$, the restriction of $(n_1, n_2)$ to $H = D[V_D \setminus A]$ has law $\mathbb{P}_H^{0, 0}$. Multiplying (2.9) by $G_H(i, l)$ (which vanishes unless $i, l \in V_D \setminus A$) replaces one factor $\widetilde{Z}_H$ by $\widetilde{Z}_H G_H(i, l) = \sum_{\partial n_2' = il} w(n_2')$ on $H$. Summing over all $A \supset \{a, b\}$ with $A \cap \{i, l\} = \emptyset$ yields precisely the unnormalized weight (divided by $\widetilde{Z}_D^2$) of $(ab, il)$ pairs on $D$ in which $C_{ab}$ and $C_{il}$ are disjoint (since $i, l$ lie in one component of $n_2'$ and hence of $n_1 + n_2$ inside $V_D \setminus A$). Thus
$$
G(a, b)\,\mathbb{E}_D^{ab, 0}[G_H(i, l)] = G(a, b)G(i, l) - G(a, b)G(i, l)\,\mathbb{P}_D^{ab, il}(a, b, i, l \text{ in one component}) = G(a, b)G(i, l) - J(a, b, i, l)
$$
by (2.6), which rearranges to (2.7).

For (2.8), applying Lemma 2.1(1) to totals $M$ with $\partial M = \{a\}\triangle\{b\}$ and $A = \{i\}\triangle\{l\}$ (switching between $(ab, 0)$ on $\{i \leftrightarrow l\}$ and $(ab \triangle il, il)$, where $i \leftrightarrow l$ holds automatically; if $i = l$ this is trivial since $G(i, i) = 1$) gives
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(i \leftrightarrow l) = G(i, l)\,\langle \sigma_a \sigma_b \sigma_i \sigma_l \rangle_D.
$$
On the other hand, $\{i \leftrightarrow l\}$ is the disjoint union of $\{i, l \in C_*\}$ and $\{i, l \notin C_*,\, i \leftrightarrow l \text{ in } H\}$. Conditionally on $C_* = A$, if $i, l \in V_H$, then $\mathbb{P}_H^{0, 0}(i \leftrightarrow l) = G_H(i, l)^2$ by (2.5) (with $i = j$ replaced by $i, i$ and $l$); if $\{i, l\} \not\subset V_H$, the event is empty and $G_H(i, l)^2 = 0$ by zero extension. Therefore
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(i, l \in C_*) + G(a, b)\,\mathbb{E}_D^{ab, 0}[G_H(i, l)^2] = G(i, l)\,\langle \sigma_a \sigma_b \sigma_i \sigma_l \rangle_D.
$$
Substitute $G_H(i, l)^2 = G(i, l)^2 - 2 G(i, l) d + d^2$, use (2.7) for $G(a, b)\mathbb{E}_D^{ab,0}[d] = J(a, b, i, l)$, and substitute $\langle \sigma_a \sigma_b \sigma_i \sigma_l \rangle_D = G(a, b)G(i, l) + G(a, i)G(b, l) + G(a, l)G(b, i) - 2 J(a, b, i, l)$. Both $G(a, b)G(i, l)^2$ and $-2 G(i, l) J(a, b, i, l)$ cancel, leaving (2.8). $\square$

### 2.2. Pressure existence, bounds on $\beta_c$, and divergence of $\chi(\beta)$

**Lemma 2.3 (Pressure and critical-point preliminaries).**
1. *For every $\beta \ge 0$ and $h \in \mathbb{R}$, the limit $p(\beta, h) = \lim_{L \to \infty} L^{-3} \log Z_L(\beta, h)$ exists in $[\log 2, \log 2 + 3\beta + |h|]$, equals $\lim_{n \to \infty} p_{\Lambda_n}(\beta, h)$, and equals $\lim_{L \to \infty} L^{-3} \log Z_{\mathbb{T}_L^3}(\beta, h)$, where $\mathbb{T}_L^3 = (\mathbb{Z}/L\mathbb{Z})^3$ ($L \ge 3$) is the periodic torus.*
2. *On $\mathbb{Z}^3$, we have $\frac{1}{6} < \beta_c < \frac{1}{2}$.*
3. *For every $\beta \in (0, \beta_c)$, there exists $c(\beta) > 0$ such that $G_\beta(x) \le e^{-c(\beta)\|x\|_1}$ for all $x \in \mathbb{Z}^3$, and $\chi(\beta) < \infty$. Moreover, $\chi(\beta)$ is nondecreasing in $\beta$ and $\lim_{\beta \uparrow \beta_c} \chi(\beta) = \infty$.*

*Proof.* (1) By spin-flip symmetry $Z_L(\beta, h) = Z_L(\beta, -h)$, so assume $h \ge 0$. Since $|E(Q^{(L)})| = 3 L^2(L-1) \le 3 L^3$, we have $Z_L(\beta, h) \le 2^{L^3} e^{(3\beta + h) L^3}$, giving $p_L(\beta, h) \le \log 2 + 3\beta + h$. On any finite graph with $h \ge 0$, $\partial_{K_e} \log Z = \langle \sigma_u \sigma_v \rangle \ge 0$ by Lemma 2.1(2), so deleting edges does not increase $\log Z$. In particular $Z_L(\beta, h) \ge (2\cosh h)^{L^3} \ge 2^{L^3}$. Fix an integer $m \ge 1$. For any $L \ge m$, write $L = q m + r$ with $q = \lfloor L/m \rfloor$ and $0 \le r < m$, pack $q^3$ pairwise disjoint translates of $Q^{(m)}$ inside $Q^{(L)}$, and delete all edges outside these $q^3$ translates. Each remaining vertex contributes $2\cosh h \ge 2 > 1$, so $Z_L(\beta, h) \ge Z_m(\beta, h)^{q^3}$, i.e., $p_L(\beta, h) \ge (qm/L)^3 p_m(\beta, h)$. Letting $L \to \infty$ gives $\liminf_{L \to \infty} p_L(\beta, h) \ge p_m(\beta, h)$ for every $m \ge 1$, hence $\liminf_{L\to\infty} p_L \ge \sup_{m\ge 1} p_m \ge \limsup_{L\to\infty} p_L$. Since $\Lambda_n$ is a translate of $Q^{(2n+1)}$, $p_{\Lambda_n}(\beta, h) = p_{2n+1}(\beta, h) \to p(\beta, h)$. For $L \ge 3$, $\mathbb{T}_L^3$ has the same vertex set as $Q^{(L)}$ and $3 L^2$ additional wrap-around edges, each contributing $\beta \sigma_x \sigma_y \in [-\beta, \beta]$ to the exponent, so $|\log Z_{\mathbb{T}_L^3}(\beta, h) - \log Z_L(\beta, h)| \le 3\beta L^2$, and dividing by $L^3$ gives the same limit.

(2) For $S = \{0\}$, $\phi_\beta(\{0\}) = 6 \tanh \beta$ (since $0$ has $6$ neighbors in $\mathbb{Z}^3$ and $\langle \sigma_0^2 \rangle = 1$). Because $\frac{d}{dx}(x - \tanh x) = \tanh^2 x > 0$ for $x > 0$, we have $\phi_{1/6}(\{0\}) = 6\tanh(1/6) < 1$. By continuity, $\phi_\beta(\{0\}) < 1$ for some $\beta > 1/6$, so $\beta_c = \tilde{\beta}_c > 1/6$ by [DCT16, Section 2.1]. For the upper bound, identify $\mathbb{Z}^2$ with $\mathbb{Z}^2 \times \{0\} \subset \mathbb{Z}^3$ and let $\Lambda_n^{(2)} = ([-n, n]^2 \times \{0\}) \cap \mathbb{Z}^3 \subset \Lambda_n$. By Lemma 2.1(2), $\langle \sigma_0 \rangle_{\Lambda_n^{(2)}, \beta, h} \le \langle \sigma_0 \rangle_{\Lambda_n, \beta, h}$ for all $h > 0$. Letting $n \to \infty$ and then $h \downarrow 0$ gives $\langle \sigma_0 \rangle_{\mathbb{Z}^2, \beta}^+ \le \langle \sigma_0 \rangle_{\mathbb{Z}^3, \beta}^+$, so $\beta_c \le \beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1 + \sqrt{2})$ by [DCT16, Section 2.2, item 3]. Since $e > 1 + 1 + \frac{1}{2} = \frac{5}{2}$, $(e - 1)^2 > \frac{9}{4} > 2$, so $1 + \sqrt{2} < e$ and $\beta_c < \frac{1}{2}$.

(3) For $\beta \in (0, \beta_c)$, $G_\beta(x) \le \langle \sigma_0 \sigma_x \rangle_\beta^+ \le e^{-c(\beta)\|x\|_1}$ and $\chi(\beta) < \infty$ by [DCT16, Theorem 2.1(2)–(3)] (note $d(0, x) = \|x\|_1$ on $\mathbb{Z}^3$). Monotonicity of $G_\beta(x)$ and $\chi(\beta)$ in $\beta$ follows from Lemma 2.1(2). For each integer $n \ge 1$, $\beta \mapsto \phi_\beta(\Lambda_n)$ is continuous (finite sum of finite-volume expectations). If $\phi_{\beta_c}(\Lambda_n) < 1$, then $\phi_\beta(\Lambda_n) < 1$ for some $\beta > \beta_c = \tilde{\beta}_c$, contradicting the definition of $\tilde{\beta}_c$. Hence $\phi_{\beta_c}(\Lambda_n) \ge 1$. Every $x \in \Lambda_n$ with a neighbor outside $\Lambda_n$ lies in $\Lambda_n \setminus \Lambda_{n-1}$ and has at most $6$ such neighbors; since $\tanh \beta_c < 1$,
$$
1 \le \phi_{\beta_c}(\Lambda_n) \le 6 \sum_{x \in \Lambda_n \setminus \Lambda_{n-1}} \langle \sigma_0 \sigma_x \rangle_{\Lambda_n, \beta_c, 0} \le 6 \sum_{x \in \Lambda_n \setminus \Lambda_{n-1}} G_{\beta_c}(x)
$$
(cf. [DCT16, Proposition 2.2]). Summing over $n \ge 1$ gives $\sum_{x \in \mathbb{Z}^3} G_{\beta_c}(x) = \infty$. For each $x \in \mathbb{Z}^3$, $G_\beta(x) = \sup_{m \ge |x|} \langle \sigma_0 \sigma_x \rangle_{\Lambda_m, \beta, 0}$ is a supremum of continuous nondecreasing functions of $\beta$, hence lower semicontinuous and nondecreasing, so $\lim_{\beta \uparrow \beta_c} G_\beta(x) = G_{\beta_c}(x)$. By monotone convergence, $\lim_{\beta \uparrow \beta_c} \chi(\beta) = \sum_{x \in \mathbb{Z}^3} G_{\beta_c}(x) = \infty$. $\square$

### 2.3. Lee–Yang circle theorem and product factorization

**Lemma 2.4 (Lee–Yang factorization; [LY52], [Asa70]).** *Let $D = (V_D, E_D)$ be a nonempty finite simple graph with couplings $K_e \ge 0$, and write $Z(h) := \sum_{\sigma \in \{\pm 1\}^{V_D}} \exp(\sum_{e=\{u,v\}\in E_D} K_e \sigma_u \sigma_v + h \sum_{v \in V_D} \sigma_v)$ for $h \in \mathbb{C}$. There exists a multiset $\{\theta_1, \dots, \theta_{|V_D|}\} \subset (0, \pi)$, invariant under $\theta \mapsto \pi - \theta$, such that, listing the multiset $\{\theta_m + \ell \pi : 1 \le m \le |V_D|,\, \ell \in \mathbb{Z}_{\ge 0}\}$ in nondecreasing order as $0 < \alpha_1 \le \alpha_2 \le \cdots$, we have $\alpha_1 \le \pi/2$,*
$$
\frac{Z(h)}{Z(0)} = \prod_{j=1}^\infty \left(1 + \frac{h^2}{\alpha_j^2}\right) \qquad (h \in \mathbb{C}), \tag{2.10}
$$
*with uniform convergence on compact subsets of $\mathbb{C}$, and for every integer $k \ge 1$,*
$$
\alpha_1^{-2k} \le \sum_{j=1}^\infty \alpha_j^{-2k} \le 2 |V_D|\,\alpha_1^{-2k}. \tag{2.11}
$$
*In particular, all zeros of $Z$ lie on $i\mathbb{R} \setminus \{0\}$, with positive ordinates $(\alpha_j)_{j \ge 1}$ (counted with multiplicity), and on $\{|h| < \alpha_1\}$ the holomorphic branch of $\log(Z(h)/Z(0))$ vanishing at $0$ satisfies*
$$
\log \frac{Z(h)}{Z(0)} = \sum_{k=1}^\infty \frac{(-1)^{k-1}}{k} \left(\sum_{j=1}^\infty \alpha_j^{-2k}\right) h^{2k}. \tag{2.12}
$$

*Proof.* First recall Asano contraction: if $Q(w_1, w_2) = A + B w_1 + C w_2 + D w_1 w_2$ is nonzero for all $(w_1, w_2) \in \mathbb{D}^2$ (where $\mathbb{D} := \{w \in \mathbb{C} : |w| < 1\}$), then $A + D w \ne 0$ for all $w \in \mathbb{D}$. Indeed, $A = Q(0, 0) \ne 0$; if $D = 0$ the claim is trivial, and if $D \ne 0$ then the quadratic $t \mapsto Q(t, t) = A + (B+C)t + D t^2$ has both roots $t_1, t_2$ outside $\mathbb{D}$, so $|A/D| = |t_1 t_2| \ge 1$ and $A + D w$ cannot vanish in $\mathbb{D}$.

For each edge $e = \{u, v\} \in E_D$, set $c_e := e^{-2 K_e} \in (0, 1]$ and $q_e(w_1, w_2) := 1 + c_e(w_1 + w_2) + w_1 w_2$. If $w_1 \in \mathbb{D}$ and $q_e(w_1, w_2) = 0$, then $c_e + w_1 \ne 0$ (else $c_e = |w_1| < 1$ and $1 + c_e w_1 = 1 - c_e^2 > 0$), so $w_2 = -(1 + c_e w_1)/(c_e + w_1)$ and $|1 + c_e w_1|^2 - |c_e + w_1|^2 = (1 - c_e^2)(1 - |w_1|^2) \ge 0$, giving $|w_2| \ge 1$. Thus $q_e$ never vanishes on $\mathbb{D}^2$. Let $V_{\mathrm{iso}}$ be the set of isolated vertices of $D$, and form the multiaffine polynomial
$$
\widetilde{P} := \left(\prod_{v \in V_{\mathrm{iso}}} (1 + z_v)\right) \prod_{e = \{u, v\} \in E_D} q_e(z_{e, u}, z_{e, v}),
$$
which has no zeros when all variables lie in $\mathbb{D}$. For each $v \in V_D \setminus V_{\mathrm{iso}}$, repeatedly apply Asano contraction (holding all other variables fixed in $\mathbb{D}$) to merge the variables $\{z_{e, v} : e \ni v\}$ into a single variable $z_v$. This retains precisely the monomials in which, for each $v$, either all $z_{e, v}$ appear (putting $v \in S$) or none do (putting $v \notin S$), yielding
$$
P\big((z_v)_{v \in V_D}\big) := \sum_{S \subset V_D} \left(\prod_{v \in S} z_v\right) \prod_{e \in \partial S} e^{-2 K_e} \ne 0 \qquad \forall (z_v) \in \mathbb{D}^{V_D},
$$
where $\partial S$ denotes the set of edges in $E_D$ with one endpoint in $S$ and one in $V_D \setminus S$.

Setting all $z_v = z$ gives a monic polynomial $P_0(z)$ of degree $N_0 := |V_D|$ with real positive coefficients, $P_0(0) = 1$, and no zeros in $\mathbb{D}$. Identifying $S = \{v : \sigma_v = +1\}$ gives $\sigma_u \sigma_v = 1 - 2\mathbf{1}_{\{u,v\} \in \partial S}$ and $\sum_v \sigma_v = 2|S| - N_0$, so $Z(h) = e^{\sum_e K_e - N_0 h} P_0(e^{2h})$. Replacing $S$ by $V_D \setminus S$ gives $z^{N_0} P_0(1/z) = P_0(z)$, so $P_0$ also has no zeros in $\{|z| > 1\}$. Since $P_0(1) > 0$, all $N_0$ roots of $P_0$ lie on $\{|z| = 1\} \setminus \{1\}$, so we may write them (with multiplicity) as $e^{2 i \theta_m}$ with $\theta_m \in (0, \pi)$, $1 \le m \le N_0$. Since $P_0$ has real coefficients and $\overline{e^{2i\theta}} = e^{2i(\pi - \theta)}$, the multiset $\{\theta_m\}$ is invariant under $\theta \mapsto \pi - \theta$. In particular $\alpha_1 = \min_m \theta_m \le \min(\theta_1, \pi - \theta_1) \le \pi/2$.

For every $k \ge 1$, since $\ell \pi \ge 2 \ell \alpha_1 \ge \ell \alpha_1$,
$$
\sum_{j=1}^\infty \alpha_j^{-2k} = \sum_{m=1}^{N_0} \sum_{\ell=0}^\infty (\theta_m + \ell \pi)^{-2k} \le N_0 \alpha_1^{-2k} \sum_{\ell=0}^\infty (1 + \ell)^{-2} \le N_0 \alpha_1^{-2k}\left(1 + \sum_{\ell=1}^\infty \frac{1}{\ell(\ell+1)}\right) = 2 N_0 \alpha_1^{-2k},
$$
proving (2.11) and ensuring that the right-hand side of (2.10) converges uniformly on compact subsets of $\mathbb{C}$ to an entire function $\Pi(h)$ with $\Pi(0) = 1$. Next, $e^{2h} - e^{2i\theta_m} = -2 i e^{h + i\theta_m} \sin(\theta_m + i h)$, so dividing $Z(h)$ by $Z(0)$ cancels $e^{\sum_e K_e}$ and $e^{\pm N_0 h}$ and gives $Z(h)/Z(0) = \prod_{m=1}^{N_0} \frac{\sin(\theta_m + ih)}{\sin \theta_m}$. By Euler's product $\sin w = w \prod_{r=1}^\infty (1 - \frac{w^2}{r^2 \pi^2})$, for each $\theta \in (0, \pi)$ and $h \in \mathbb{C}$,
$$
\frac{\sin(\theta + ih)\sin(\theta - ih)}{\sin^2 \theta} = \left(1 + \frac{h^2}{\theta^2}\right) \prod_{r=1}^\infty \left(1 + \frac{h^2}{(\theta + r\pi)^2}\right)\left(1 + \frac{h^2}{((\pi - \theta) + (r-1)\pi)^2}\right).
$$
Multiplying over $m = 1, \dots, N_0$, using $Z(-h) = Z(h)$ on the left and invariance of $\{\theta_m\}$ under $\theta \mapsto \pi - \theta$ on the right, yields $(Z(h)/Z(0))^2 = \Pi(h)^2$ for all $h \in \mathbb{C}$. Since both $Z(h)/Z(0)$ and $\Pi(h)$ are entire and equal $1$ at $h = 0$, the identity theorem gives $Z(h)/Z(0) = \Pi(h)$ (as $(Z/Z(0) - \Pi)(Z/Z(0) + \Pi) \equiv 0$ and the second factor equals $2$ at $0$). Finally, for $|h| < \alpha_1$, $|h^2/\alpha_j^2| \le (|h|/\alpha_1)^2 < 1$ and $\sum_{j=1}^\infty \sum_{k=1}^\infty \frac{1}{k}(|h|/\alpha_j)^{2k} \le \frac{|h|^2}{1 - |h|^2/\alpha_1^2} \sum_j \alpha_j^{-2} < \infty$, so summing the principal-branch series $\log(1 + h^2/\alpha_j^2) = \sum_{k=1}^\infty \frac{(-1)^{k-1}}{k} (h/\alpha_j)^{2k}$ and applying Fubini gives (2.12). $\square$

### 2.4. Sign and monotonicity of even Ursell functions

To keep the proof completely independent of the unrefereed erratum [CJN26] (which repairs the proof of [CJN23, Theorem 1]), we include its full argument here. For a finite simple graph $D = (V_D, E_D)$ with couplings $K \in [0, \infty)^{E_D}$ and $j_1, \dots, j_k \in V_D$ (not necessarily distinct), define the zero-field Ursell function
$$
u_k^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_k}) := \left.\frac{\partial^k}{\partial h_{j_1} \cdots \partial h_{j_k}} \log Z_{D, K, h}\right|_{h = 0},
$$
where $Z_{D, K, h} := \sum_{\sigma \in \{\pm 1\}^{V_D}} \exp(\sum_{\{u,v\}\in E_D} K_{uv} \sigma_u \sigma_v + \sum_{u \in V_D} h_u \sigma_u)$ (with $Z_{\emptyset, K, h} := 1$). By spin-flip symmetry, $u_{2k-1}^{D, K} = 0$ for all $k \ge 1$. For $x \in \mathbb{R}^{V_D}$ with $\|x\|_1 := \sum_{u \in V_D} |x_u| < \pi/2$, spin-flip symmetry gives
$$
\phi_{D, K}(x) := \left\langle \exp\!\left(i \sum_{u \in V_D} x_u \sigma_u\right) \right\rangle_{D, K, 0} = \left\langle \cos\!\left(\sum_{u \in V_D} x_u \sigma_u\right) \right\rangle_{D, K, 0} \ge \cos \|x\|_1 > 0.
$$
Thus $Z_{D, K, ix} = Z_{D, K, 0} \phi_{D, K}(x) > 0$, so $F_{D, K}(x) := -\ln \phi_{D, K}(x)$ (with $F_{\emptyset, K} := 0$) and, for $e = \{u, v\} \in E_D$, $H_{D, K, e}(x) := \partial_{K_e} F_{D, K}(x)$ are real-analytic on $\{x \in \mathbb{R}^{V_D} : \|x\|_1 < \pi/2\}$. Write $\langle f \rangle_{D, K, ix} := Z_{D, K, ix}^{-1} \sum_\sigma f(\sigma) \exp(\sum K_{uv}\sigma_u\sigma_v + i \sum x_u \sigma_u)$ for the normalized complex-weighted linear functional, and write $\langle X; Y \rangle := \langle XY \rangle - \langle X \rangle \langle Y \rangle$ and $\langle X; Y; Z \rangle := \langle XYZ \rangle - \langle XY \rangle \langle Z \rangle - \langle XZ \rangle \langle Y \rangle - \langle YZ \rangle \langle X \rangle + 2 \langle X \rangle \langle Y \rangle \langle Z \rangle$. Direct differentiation gives
$$
\partial_{x_u} F_{D, K}(x) = -i \langle \sigma_u \rangle_{D, K, ix}, \quad \partial_{x_v}\partial_{x_u} F_{D, K}(x) = \langle \sigma_u; \sigma_v \rangle_{D, K, ix}, \quad \partial_{x_w}\partial_{x_v}\partial_{x_u} F_{D, K}(x) = i \langle \sigma_u; \sigma_v; \sigma_w \rangle_{D, K, ix}, \tag{2.13}
$$
and $H_{D, K, \{u, v\}}(x) = \langle \sigma_u \sigma_v \rangle_{D, K, 0} - \langle \sigma_u \sigma_v \rangle_{D, K, ix}$.

**Lemma 2.5 (Double-spin component expansion; [CJN26, Lemma 1]).** *For any finite simple graph $D = (V_D, E_D)$, $K \in [0, \infty)^{E_D}$, $u_0, v_0 \in V_D$ (not necessarily distinct), and $x \in \mathbb{R}^{V_D}$ with $\|x\|_1 < \pi/2$,*
$$
\langle \sigma_{u_0}; \sigma_{v_0} \rangle_{D, K, ix} = \sum_{\{u_0, v_0\} \subset U \subset V_D} w_U^{u_0 v_0} \exp\!\big(2(F_{D, K}(x) - F_{D[U^c], K}(x))\big), \tag{2.14}
$$
*where $U^c := V_D \setminus U$ (with $F_{D[U^c], K}$ evaluated on $x|_{U^c}$) and*
$$
w_U^{u_0 v_0} := 2^{1 + |U|} \frac{Z_{D[U^c], K, 0}^2}{Z_{D, K, 0}^2} \sum_{\substack{m \in \mathbb{Z}_{\ge 0}^{E(D[U])},\, \partial m = \{u_0\}\triangle\{v_0\} \\ (U, \{e : m_e > 0\}) \text{ connected}}} \prod_{e \in E(D[U])} \frac{(2 K_e)^{m_e}}{m_e!} \ge 0.
$$

*Proof.* On two copies $(\sigma, \tau) \in \{\pm 1\}^{V_D} \times \{\pm 1\}^{V_D}$, the map $s_u := (\sigma_u + \tau_u)/2$, $t_u := (\sigma_u - \tau_u)/2$ is a bijection onto $\Omega^{V_D}$, where $\Omega := \{(1, 0), (-1, 0), (0, 1), (0, -1)\}$. It satisfies $\sigma_u \sigma_v + \tau_u \tau_v = 2(s_u s_v + t_u t_v)$, $\sigma_u + \tau_u = 2 s_u$, and $2 t_{u_0} t_{v_0} = \frac{1}{2}(\sigma_{u_0} - \tau_{u_0})(\sigma_{v_0} - \tau_{v_0})$. Hence
$$
\langle \sigma_{u_0}; \sigma_{v_0} \rangle_{D, K, ix} = \frac{2}{Z_{D, K, ix}^2} \sum_{(s, t) \in \Omega^{V_D}} t_{u_0} t_{v_0} \exp\!\left(2 \sum_{\{u, v\} \in E_D} K_{uv}(s_u s_v + t_u t_v) + 2 i \sum_{u \in V_D} x_u s_u\right).
$$
Put $\tilde{w}(n) := \prod_{e \in E_D} (2 K_e)^{n_e} / n_e!$. Expanding $\exp(2 K_{uv} s_u s_v)$ and $\exp(2 K_{uv} t_u t_v)$ into absolutely convergent Taylor series, the sum over $(s, t)$ becomes (with $0^0 = 1$)
$$
\sum_{n, m \in \mathbb{Z}_{\ge 0}^{E_D}} \tilde{w}(n) \tilde{w}(m) \prod_{u \in V_D} \left(\sum_{(s_u, t_u) \in \Omega} s_u^{k_u} t_u^{l_u} e^{2 i x_u s_u}\right),
$$
where $k_u := \sum_{e \ni u} n_e$ and $l_u := \sum_{e \ni u} m_e + \delta_{u_0, u} + \delta_{v_0, u}$. For integers $k, l \ge 0$, direct evaluation on the four elements of $\Omega$ gives
$$
\sum_{(s, t) \in \Omega} s^k t^l e^{2 i x_u s} = \begin{cases} 0 & \text{if } k \ge 1 \text{ and } l \ge 1, \\ 0 & \text{if } k = 0 \text{ and } l \text{ is odd}, \\ 2 & \text{if } k = 0 \text{ and } l \ge 2 \text{ is even}. \end{cases}
$$
Thus every nonzero term has $l_u$ even for all $u \in V_D$, i.e., $\partial m = \{u_0\} \triangle \{v_0\}$. Let $U \subset V_D$ be the vertex set of the connected component of $u_0$ in $(V_D, \{e \in E_D : m_e > 0\})$; since $\partial m = \{u_0\} \triangle \{v_0\}$, we also have $v_0 \in U$. Moreover, $l_u \ge 2$ for every $u \in U$: if $U = \{u_0\}$, then $u_0 = v_0$ and $l_{u_0} = 2$; if $|U| \ge 2$, connectedness gives $\sum_{e \ni u} m_e \ge 1$ for every $u \in U$, and evenness gives $l_u \ge 2$. Therefore every nonzero term forces $k_u = 0$ for all $u \in U$ (so $n_e = 0$ for every edge touching $U$), and by definition of $U$ we have $m_e = 0$ for every edge between $U$ and $U^c$. Each $u \in U$ contributes a factor $2$ to the vertex product, while summing $(n, m)$ over $\mathbb{Z}_{\ge 0}^{E(D[U^c])}$ and $(s, t)$ over $\Omega^{U^c}$ reconstructs $Z_{D[U^c], K, ix}^2$ (which equals $1$ when $U^c = \emptyset$). Multiplying by $2 / Z_{D, K, ix}^2$ and using
$$
\frac{Z_{D[U^c], K, ix}^2}{Z_{D, K, ix}^2} = \frac{Z_{D[U^c], K, 0}^2}{Z_{D, K, 0}^2} \frac{\phi_{D[U^c], K}(x)^2}{\phi_{D, K}(x)^2} = \frac{Z_{D[U^c], K, 0}^2}{Z_{D, K, 0}^2} \exp\!\big(2(F_{D, K}(x) - F_{D[U^c], K}(x))\big)
$$
yields (2.14). $\square$

**Proposition 2.6 (Sign and monotonicity of even Ursell functions; [CJN23, Thm. 1], [CJN26, Thm. 1]).** *For every finite simple graph $D = (V_D, E_D)$, every $K \in [0, \infty)^{E_D}$, every integer $k \ge 1$, all $j_1, \dots, j_{2k} \in V_D$ (with arbitrary repetitions), and every $e \in E_D$,*
$$
(-1)^{k-1} \frac{\partial u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}})}{\partial K_e} \ge 0 \qquad\text{and}\qquad (-1)^{k-1} u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}}) \ge 0. \tag{2.15}
$$
*In particular, if $D'$ is a subgraph of $D$ containing $\{j_1, \dots, j_{2k}\}$ with $0 \le K'_e \le K_e$, then $(-1)^{k-1} u_{2k}^{D', K'}(\sigma_{j_1}, \dots, \sigma_{j_{2k}}) \le (-1)^{k-1} u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}})$.*

*Proof.* Since $F_{D, K}(x) = -\log Z_{D, K, ix} + \log Z_{D, K, 0}$ and $-i^{2k} = (-1)^{k-1}$, we have
$$
(-1)^{k-1} \partial_{K_e} u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}}) = \left.\partial_{x_{j_1}} \cdots \partial_{x_{j_{2k}}} H_{D, K, e}(x)\right|_{x = 0}.
$$
Say a function $f$ real-analytic near $0 \in \mathbb{R}^{V_D}$ has *property $T_n$* ($n \in \mathbb{Z}_{\ge 0}$) if all partial derivatives of $f$ at $0$ of total order $0 \le r \le n$ are nonnegative. Note that $T_n$ is closed under nonnegative linear combinations, products (by the Leibniz rule), and, if $f(0) = 0$, exponentiation $\exp(f) = \sum_{m=0}^\infty f^m / m!$ (since terms with $m > n$ vanish to order $> n$ at $0$).

We prove by induction on even $n \in \mathbb{Z}_{\ge 0}$ that $H_{D, K, e}$ has property $T_n$ for all finite simple $D$, all $K \in [0, \infty)^{E_D}$, and all $e \in E_D$. For $n = 0$, $H_{D, K, e}(0) = 0 \ge 0$. Now let $n \ge 2$ be even and assume the statement holds for $n - 2$.

*Step 1: $F_{D, K} - F_{D[U^c], K}$ has property $T_{n-2}$ for every $U \subset V_D$.* For $\lambda \in [0, 1]$, define $K^\lambda_e := K_e$ if $e \in E(D[U^c])$ and $K^\lambda_e := \lambda K_e$ if $e \cap U \ne \emptyset$. At $\lambda = 0$, the spins in $U$ are independent and isolated from $U^c$, so $F_{D, K^0}(x) - F_{D[U^c], K}(x) = -\sum_{u \in U} \ln \cos(x_u)$. Integrating $\partial_\lambda F_{D, K^\lambda}(x)$ over $\lambda \in [0, 1]$ gives
$$
F_{D, K}(x) - F_{D[U^c], K}(x) = -\sum_{u \in U} \ln \cos(x_u) + \sum_{e \in E_D : e \cap U \ne \emptyset} K_e \int_0^1 H_{D, K^\lambda, e}(x)\,d\lambda.
$$
By Lemma 2.4 applied to a single spin ($Z(h)/Z(0) = \cosh h$, zeros $a_r = (r + 1/2)\pi$), $-\ln \cos(t) = \sum_{m=1}^\infty \frac{1}{m}(\sum_{r=0}^\infty a_r^{-2m}) t^{2m}$ has all Taylor coefficients nonnegative for $|t| < \pi/2$. Since $(\lambda, x) \mapsto H_{D, K^\lambda, e}(x)$ is smooth on $[0, 1] \times \{\|x\|_1 < \pi/2\}$, we may differentiate under the integral sign and apply the induction hypothesis to conclude Step 1.

*Step 2: $F_{D, K}$ has property $T_n$.* We have $F_{D, K}(0) = 0$ and $\partial_{x_u} F_{D, K}(0) = 0$ by spin-flip symmetry. Every partial derivative of $F_{D, K}$ of order $r \in [2, n]$ is a partial derivative of order $r - 2 \le n - 2$ of $\partial_{x_u}\partial_{x_v} F_{D, K} = \langle \sigma_u; \sigma_v \rangle_{D, K, ix}$ for some $u, v \in V_D$. Since $F_{D, K}(0) - F_{D[U^c], K}(0) = 0$, Lemma 2.5 and Step 1 show that $\langle \sigma_u; \sigma_v \rangle_{D, K, ix}$ has property $T_{n-2}$, proving Step 2.

*Step 3: $H_{D, K, e}$ has property $T_n$.* For any $u_0, v_0, w \in V_D$, differentiate (2.14) with respect to $x_w$ and use (2.13) (noting $\partial_{x_w} F_{D[U^c], K} \equiv 0$ if $w \in U$):
$$
i \langle \sigma_{u_0}; \sigma_{v_0}; \sigma_w \rangle_{D, K, ix} = -2 i \langle \sigma_w \rangle_{D, K, ix} \langle \sigma_{u_0}; \sigma_{v_0} \rangle_{D, K, ix} - 2 \sum_{U \supset \{u_0, v_0\}} w_U^{u_0 v_0} \big(\partial_{x_w} F_{D[U^c], K}(x)\big) e^{2(F_{D, K}(x) - F_{D[U^c], K}(x))}.
$$
Rearranging gives
$$
-i\big[2 \langle \sigma_{u_0}; \sigma_{v_0} \rangle_{D, K, ix} \langle \sigma_w \rangle_{D, K, ix} + \langle \sigma_{u_0}; \sigma_{v_0}; \sigma_w \rangle_{D, K, ix}\big] = 2 \sum_{U \supset \{u_0, v_0\}} w_U^{u_0 v_0} \big(\partial_{x_w} F_{D[U^c], K}(x)\big) e^{2(F_{D, K}(x) - F_{D[U^c], K}(x))}.
$$
By Step 2 applied to $D[U^c]$, $\partial_{x_w} F_{D[U^c], K}$ has property $T_{n-1}$ and vanishes at $x = 0$. Therefore, when differentiating each product on the right-hand side to total order at most $n - 1$ at $x = 0$, every nonzero Leibniz term differentiates the exponential factor to order at most $n - 2$, which is nonnegative by Step 1. Thus the left-hand side has property $T_{n-1}$ for all $u_0, v_0, w \in V_D$.

Now let $e = \{u, v\} \in E_D$ and $w \in V_D$. By the algebraic identity $\langle \sigma_u \sigma_v; \sigma_w \rangle = \langle \sigma_u; \sigma_v; \sigma_w \rangle + \langle \sigma_u; \sigma_w \rangle \langle \sigma_v \rangle + \langle \sigma_v; \sigma_w \rangle \langle \sigma_u \rangle$,
$$
\partial_{x_w} H_{D, K, e}(x) = -i \langle \sigma_u \sigma_v; \sigma_w \rangle_{D, K, ix} = \frac{-i}{2}\big[2 \langle \sigma_u; \sigma_w \rangle \langle \sigma_v \rangle + \langle \sigma_u; \sigma_w; \sigma_v \rangle\big] + \frac{-i}{2}\big[2 \langle \sigma_v; \sigma_w \rangle \langle \sigma_u \rangle + \langle \sigma_v; \sigma_w; \sigma_u \rangle\big],
$$
evaluated at $(D, K, ix)$. Both terms have property $T_{n-1}$ (applying the preceding display to $(u, w, v)$ and $(v, w, u)$). Since $H_{D, K, e}(0) = 0$ and $w \in V_D$ is arbitrary, $H_{D, K, e}$ has property $T_n$. This completes the induction and proves the first inequality in (2.15).

The second inequality in (2.15) follows by integrating from $K = 0$ (where $F_{D, 0}(x) = -\sum_{u \in V_D} \ln \cos(x_u)$ has all Taylor coefficients nonnegative). The subgraph comparison follows by adjoining $V_D \setminus V_{D'}$ as isolated spins (which leaves $u_{2k}$ on $V_{D'}$ unchanged) and integrating $\partial_{K_e}$ upward from $K'$ to $K$. $\square$

### 2.5. Thermodynamic limit of cumulants and the first Lee–Yang zero

For a nonempty finite $\Lambda \subset \mathbb{Z}^3$, write $M_\Lambda := \sum_{v \in \Lambda} \sigma_v$, so that $u_k(M_\Lambda) := \partial_h^k \log Z_\Lambda(\beta, h)|_{h=0} = \sum_{v_1, \dots, v_k \in \Lambda} u_k^{\Lambda, \beta}(\sigma_{v_1}, \dots, \sigma_{v_k})$. For $v_1, \dots, v_k \in \mathbb{Z}^3$, since $u_k^{\Lambda, \beta}(\sigma_{v_1}, \dots, \sigma_{v_k})$ is a fixed polynomial in the spin-product expectations on $\{v_1, \dots, v_k\}$, it converges as $\Lambda \uparrow \mathbb{Z}^3$ to the translation-invariant infinite-volume Ursell function $u_k^\beta(\sigma_{v_1}, \dots, \sigma_{v_k})$, and Proposition 2.6 gives $0 \le (-1)^{k-1} u_{2k}^{\Lambda, \beta} \le (-1)^{k-1} u_{2k}^\beta$ pointwise. Set $b_{2k-1}(\beta) := 0$ and
$$
b_{2k}(\beta) := \sum_{v_1, \dots, v_{2k-1} \in \mathbb{Z}^3} u_{2k}^\beta(\sigma_0, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}}) \qquad (k \ge 1),
$$
where all summands share the sign $(-1)^{k-1}$.

**Proposition 2.7 (Cumulants and the first Lee–Yang zero; after [JN24, Props. 1–3, Thm. 1]).** *Let $\beta \in [0, \beta_c)$.*
1. *For every integer $k \ge 1$, $|b_{2k}(\beta)| < \infty$, $L^{-3} |u_{2k}(M_{Q^{(L)}})| \le |b_{2k}(\beta)|$ for all $L \ge 1$, and*
   $$
   \lim_{L \to \infty} \frac{u_k(M_{Q^{(L)}})}{L^3} = b_k(\beta) = \left.\frac{\partial^k p(\beta, h)}{\partial h^k}\right|_{h = 0}.
   $$
   *In particular, $\chi_2(\beta) = \chi(\beta) \in [1, \infty)$ and $D_4(\beta) = -\chi_4(\beta) = 2 \sum_{x, y, z \in \mathbb{Z}^3} J_\beta(0, x, y, z) \ge 2 \chi_2(\beta)^2 > 0$.*
2. *Whenever $\emptyset \ne \Lambda' \subset \Lambda \subset \mathbb{Z}^3$ are finite, $\alpha_1(\Lambda, \beta) \le \alpha_1(\Lambda', \beta) \le \pi/2$.*
3. *Define $r(\beta) := \big(\limsup_{k \to \infty} (|b_{2k}(\beta)| / (2k)!)^{1/(2k)}\big)^{-1}$. Then $r(\beta) \in (0, \pi/2]$, and as $L \to \infty$ (and $n \to \infty$),*
   $$
   \alpha_1(Q^{(L)}, \beta) \downarrow r(\beta), \qquad \alpha_1(\Lambda_n, \beta) \downarrow r(\beta).
   $$
   *Moreover, $p_L(\beta, h)$ converges uniformly on compact subsets of $\{|h| < r(\beta)\}$ to $p(\beta, 0) + \sum_{k=1}^\infty \frac{b_{2k}(\beta)}{(2k)!} h^{2k}$, which is the unique holomorphic extension of $p(\beta, \cdot)|_{(-r(\beta), r(\beta))}$ to $\{|h| < r(\beta)\}$, and both $\pm i r(\beta)$ are singularities of this extension (so $r(\beta)$ is the radius of the largest open disk about $0$ on which $p(\beta, \cdot)$ is holomorphic).*
4. *The empirical zero measures $\mu_L := L^{-3} \sum_{j=1}^\infty \delta_{\alpha_j(Q^{(L)}, \beta)}$ converge vaguely on $(0, \infty)$ as $L \to \infty$ to a unique Radon measure $\mu_\beta$ on $(0, \infty)$, and $\inf \operatorname{supp}(\mu_\beta) = r(\beta)$. Thus all three definitions of $\theta(\beta)$ coincide and equal $r(\beta) \in (0, \pi/2]$.*

*Proof.* (1) Odd orders vanish by spin-flip symmetry. For even order $2k$, by Proposition 2.6 and translation invariance,
$$
\frac{|u_{2k}(M_{Q^{(L)}})|}{L^3} = \frac{1}{L^3} \sum_{u, v_1, \dots, v_{2k-1} \in Q^{(L)}} |u_{2k}^{Q^{(L)}, \beta}(\sigma_u, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}})| \le \frac{1}{L^3} \sum_{u \in Q^{(L)}} \sum_{v_1, \dots, v_{2k-1} \in \mathbb{Z}^3} |u_{2k}^\beta(\sigma_u, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}})| = |b_{2k}(\beta)|.
$$
Conversely, fix any integer $m \ge 1$. For $L > 2m$, every $u \in \{m, \dots, L - 1 - m\}^3$ satisfies $u + \Lambda_m \subset Q^{(L)}$, so Proposition 2.6 gives
$$
\frac{|u_{2k}(M_{Q^{(L)}})|}{L^3} \ge \left(\frac{L - 2m}{L}\right)^3 \sum_{v_1, \dots, v_{2k-1} \in \Lambda_m} |u_{2k}^{\Lambda_m, \beta}(\sigma_0, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}})|.
$$
Taking $\liminf_{L \to \infty}$ gives $\liminf_{L \to \infty} L^{-3} |u_{2k}(M_{Q^{(L)}})| \ge \sum_{v_1, \dots, v_{2k-1} \in \Lambda_m} |u_{2k}^{\Lambda_m, \beta}(\sigma_0, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}})|$, and letting $m \to \infty$ by monotone convergence yields $|b_{2k}(\beta)| \in [0, \infty]$. Along odd $L = 2n + 1$, $L^{-3} u_{2k}(M_{Q^{(L)}}) = \partial_h^{2k} p_{\Lambda_n}(\beta, 0) \to \partial_h^{2k} p(\beta, 0) \in \mathbb{R}$ by [JN24, Theorem 2] (cf. [Leb72]). Thus $|b_{2k}(\beta)| < \infty$ and $L^{-3} u_{2k}(M_{Q^{(L)}}) \to b_{2k}(\beta) = \partial_h^{2k} p(\beta, 0)$ along all $L \to \infty$. For $k = 1$, $u_2^\beta(\sigma_0, \sigma_x) = G_\beta(x)$, so $\chi_2(\beta) = \chi(\beta) \ge G_\beta(0) = 1$. For $k = 2$, $-u_4^\beta(\sigma_0, \sigma_x, \sigma_y, \sigma_z) = 2 J_\beta(0, x, y, z) \ge 0$; retaining only $z = 0$ and using $J_\beta(0, x, y, 0) = G_\beta(x) G_\beta(y)$ gives $D_4(\beta) \ge 2 \sum_{x, y \in \mathbb{Z}^3} G_\beta(x) G_\beta(y) = 2 \chi_2(\beta)^2 > 0$.

(2) By (2.11) and (2.12), for any nonempty finite $\Lambda \subset \mathbb{Z}^3$, $|u_{2k}(M_\Lambda)| = \frac{(2k)!}{k} \sum_{j=1}^\infty \alpha_j(\Lambda, \beta)^{-2k}$, so
$$
\frac{(2k)!}{k} \alpha_1(\Lambda, \beta)^{-2k} \le |u_{2k}(M_\Lambda)| \le \frac{2 |\Lambda| (2k)!}{k} \alpha_1(\Lambda, \beta)^{-2k}. \tag{2.16}
$$
Taking $(2k)$-th roots and $k \to \infty$ gives $\alpha_1(\Lambda, \beta)^{-1} = \lim_{k \to \infty} (|u_{2k}(M_\Lambda)| / (2k)!)^{1/(2k)}$. If $\Lambda' \subset \Lambda$, Proposition 2.6 gives $|u_{2k}(M_{\Lambda'})| \le |u_{2k}(M_\Lambda)|$ (all summands share the sign $(-1)^{k-1}$ and each increases in modulus), so $\alpha_1(\Lambda, \beta) \le \alpha_1(\Lambda', \beta) \le \pi/2$.

(3) By Lemma 2.3(1), $p(\beta, h)$ agrees with the periodic-torus pressure $\lim_{L\to\infty} L^{-3} \log Z_{\mathbb{T}_L^3}(\beta, h)$. By [Ott20, Corollary 1.4], the periodic-torus pressure is analytic in a neighborhood of $(\beta, 0)$ (note that whether [Ott20, (1)] normalizes the torus $(-N, N]^3$ of side $2N$ by $(2N)^3$ or $N^3$, it equals $p(\beta, h)$ up to a constant factor $1$ or $8$, so analyticity of $p(\beta, \cdot)$ near $h = 0$ holds identically; at $\beta = 0$, $p(0, h) = \log(2\cosh h)$ is directly analytic on $\{|h| < \pi/2\}$). Hence the Taylor series $p(\beta, 0) + \sum_{k=1}^\infty \frac{b_{2k}(\beta)}{(2k)!} h^{2k}$ has strictly positive radius of convergence $r(\beta) > 0$.

By part (1) and (2.16), for every $L \ge 1$,
$$
\alpha_1(Q^{(L)}, \beta)^{-1} = \lim_{k \to \infty} \left(\frac{|u_{2k}(M_{Q^{(L)}})|}{L^3 (2k)!}\right)^{1/(2k)} \le \limsup_{k \to \infty} \left(\frac{|b_{2k}(\beta)|}{(2k)!}\right)^{1/(2k)} = r(\beta)^{-1},
$$
so $\alpha_1(Q^{(L)}, \beta) \ge r(\beta)$ (in particular $r(\beta) \le \alpha_1(Q^{(1)}, \beta) = \pi/2$). Since $Q^{(L)} \subset Q^{(L+1)}$, $\alpha_1(Q^{(L)}, \beta)$ decreases to a limit $\alpha_* \ge r(\beta) > 0$. Conversely, dividing the upper bound in (2.16) (for $\Lambda = Q^{(L)}$) by $L^3$ and letting $L \to \infty$ gives $|b_{2k}(\beta)| / (2k)! \le (2/k) \alpha_*^{-2k}$ for every $k \ge 1$; taking $(2k)$-th roots and $k \to \infty$ gives $r(\beta)^{-1} \le \alpha_*^{-1}$, so $\alpha_* = r(\beta)$. Since $\alpha_1(\Lambda_n, \beta) = \alpha_1(Q^{(2n+1)}, \beta)$, we also have $\alpha_1(\Lambda_n, \beta) \downarrow r(\beta)$.

For every $L \ge 1$, $p_L(\beta, h) := p_L(\beta, 0) + L^{-3} \log(Z_L(\beta, h)/Z_L(\beta, 0))$ is holomorphic on $\{|h| < r(\beta)\}$ with Taylor coefficients $L^{-3} u_{2k}(M_{Q^{(L)}}) / (2k)!$ dominated in modulus by $|b_{2k}(\beta)| / (2k)!$. For any $\rho \in (0, r(\beta))$, $\sum_{k=1}^\infty \frac{|b_{2k}(\beta)|}{(2k)!} \rho^{2k} < \infty$, so $p_L(\beta, h)$ converges uniformly on $\{|h| \le \rho\}$ to $\tilde{p}(h) := p(\beta, 0) + \sum_{k=1}^\infty \frac{b_{2k}(\beta)}{(2k)!} h^{2k}$. On $(-r(\beta), r(\beta))$, $\tilde{p}(h) = p(\beta, h)$ by Lemma 2.3(1). Finally, $q(w) := p(\beta, 0) - \tilde{p}(iw) = \sum_{k=1}^\infty c_k w^{2k}$ has $c_k = |b_{2k}(\beta)|/(2k)! \ge 0$ and radius of convergence $r := r(\beta)$. By Pringsheim's argument, if $q$ extended holomorphically to a neighborhood of $w = r$, then it would be holomorphic on a disk $\{|w - r/2| < r/2 + 2\delta\}$ for some $\delta > 0$; expanding around $r/2$ at $w = r + \delta$ and applying Tonelli's theorem to the nonnegative terms yields $\sum_{k=1}^\infty c_k (r + \delta)^{2k} = \sum_{m=0}^\infty \frac{q^{(m)}(r/2)}{m!} (r/2 + \delta)^m < \infty$, contradicting the definition of $r$. By evenness, both $\pm i r(\beta)$ are singularities of $\tilde{p}$.

(4) Set $M_* := r(\beta)^{-2} < \infty$. Since $\alpha_j(Q^{(L)}, \beta) \ge r(\beta)$, the finite nonnegative Borel measure $\sigma_L := L^{-3} \sum_{j=1}^\infty \alpha_j(Q^{(L)}, \beta)^{-2} \delta_{\alpha_j(Q^{(L)}, \beta)^{-2}}$ is supported on $[0, M_*]$, with moments (for every integer $m \ge 0$)
$$
\int_{[0, M_*]} t^m \, d\sigma_L(t) = \frac{1}{L^3} \sum_{j=1}^\infty \alpha_j(Q^{(L)}, \beta)^{-2(m+1)} = \frac{(m+1)\,|u_{2m+2}(M_{Q^{(L)}})|}{L^3 (2m+2)!} \xrightarrow{L \to \infty} \frac{(m+1)\,|b_{2m+2}(\beta)|}{(2m+2)!}.
$$
In particular $\sigma_L([0, M_*]) \le \chi_2(\beta)/2$ is uniformly bounded. By Helly's selection theorem and the Weierstrass approximation theorem on $[0, M_*]$, $\sigma_L$ converges weakly to a unique finite nonnegative Borel measure $\sigma_\beta$ on $[0, M_*]$ having those limiting moments (note $\sigma_\beta([0, M_*]) = \chi_2(\beta)/2 \ge 1/2 > 0$). Let $\mu_\beta$ be the pushforward of $t^{-1} d\sigma_\beta(t)|_{(0, M_*]}$ under the homeomorphism $t \mapsto t^{-1/2}$ from $(0, M_*]$ onto $[r(\beta), \infty)$, extended by $0$ to $(0, r(\beta))$. For every $\varphi \in C_c((0, \infty))$, the function $t \mapsto t^{-1} \varphi(t^{-1/2})$ (set to $0$ at $t = 0$) is continuous on $[0, M_*]$, so $\int \varphi \, d\mu_L \to \int \varphi \, d\mu_\beta$; uniqueness of the vague limit is immediate from the Riesz representation theorem. Finally, let $t_* := \sup \operatorname{supp}(\sigma_\beta) \in [0, M_*]$. For every $m \ge 1$, $(\int t^m d\sigma_\beta)^{1/m} \le t_* \sigma_\beta([0, M_*])^{1/m}$, while for any $0 < \tau < t_*$, $\sigma_\beta([\tau, M_*]) > 0$ gives $(\int t^m d\sigma_\beta)^{1/m} \ge \tau \sigma_\beta([\tau, M_*])^{1/m}$. Hence, setting $k = m + 1$ and noting $k^{1/(k-1)} \to 1$ and $k/(k-1) \to 1$,
$$
t_* = \lim_{m \to \infty} \left(\int_{[0, M_*]} t^m\,d\sigma_\beta(t)\right)^{1/m} = \limsup_{k \to \infty} k^{1/(k-1)} \left(\frac{|b_{2k}(\beta)|}{(2k)!}\right)^{\frac{1}{k}\cdot\frac{k}{k-1}} = r(\beta)^{-2} > 0.
$$
Since $t \mapsto t^{-1/2}$ is strictly decreasing on $(0, M_*]$, $\inf \operatorname{supp}(\mu_\beta) = t_*^{-1/2} = r(\beta)$. $\square$

---

## 3. Explicit two-point, Fourier, and sliding-scale bounds

Throughout Sections 3–7 we work at a fixed $\beta \in [1/6, \beta_c)$ (which is nonempty since $\beta_c > 1/6$ by Lemma 2.3(2)), and also recall $\beta < \beta_c < 1/2$. By Lemma 2.3(3), $G_\beta \in \ell^1(\mathbb{Z}^3)$ and $G_\beta(x) \le e^{-c(\beta)\|x\|_1}$ with $c(\beta) > 0$.

**Lemma 3.1 (Pointwise bound and uniform spectral floor).** *For every $\beta \in [0, \beta_c)$:*
1. *For every integer $n \ge 1$ and every $x \in \mathbb{Z}^3$ with $|x| \ge n$, $G_\beta(x) \le g(n) \le \frac{3}{4} \frac{X_n}{n^3}$.*
2. *For every $k \in [-\pi, \pi]^3$, $\widehat{G}_\beta(k) \ge \frac{1}{2} \operatorname{sech}^2(6\beta) > \frac{1}{204}$. Moreover, for every finite $F \subset \mathbb{Z}^3$, the matrix $(G_\beta(x, y))_{x, y \in F}$ satisfies $G_{\beta, FF} \succeq \frac{1}{204} I_F$ and is therefore strictly positive definite.*

*Proof.* At $\beta = 0$, $G_0(x) = \delta_{x, 0}$ and $\widehat{G}_0 \equiv 1$, so both claims are immediate; assume $\beta \in (0, \beta_c)$. (1) By [ADC21, Proposition 5.1], $g$ is nonincreasing and $g(\|y\|_1) \le G_\beta(y) \le g(|y|)$ for all $y \in \mathbb{Z}^3$. Thus $G_\beta(x) \le g(|x|) \le g(n)$. Let $B_1(n) := \{y \in \mathbb{Z}^3 : \|y\|_1 \le n\} \subset \Lambda_n$. For each $m \ge 0$, the 2D $\ell_1$-ball $\{(y_1, y_2) \in \mathbb{Z}^2 : |y_1| + |y_2| \le m\}$ has $1 + \sum_{j=1}^m 4j = 2m^2 + 2m + 1$ sites. Summing over $y_3 \in \{-n, \dots, n\}$ (putting $m = n - |y_3|$) gives
$$
|B_1(n)| = (2n^2 + 2n + 1) + 2 \sum_{m=0}^{n-1} (2m^2 + 2m + 1) = \frac{4n^3 + 6n^2 + 8n + 3}{3} > \frac{4}{3} n^3.
$$
Since $G_\beta \ge 0$ and $G_\beta(y) \ge g(\|y\|_1) \ge g(n)$ on $B_1(n)$, we obtain $X_n \ge |B_1(n)| g(n) \ge \frac{4}{3} n^3 g(n)$.

(2) Partition $\Lambda_L$ ($L \ge 1$) into $V_{\mathrm{ev}} := \{x \in \Lambda_L : x_1 + x_2 + x_3 \text{ even}\}$ and $V_{\mathrm{od}} := \Lambda_L \setminus V_{\mathrm{ev}}$. Because $\mathbb{Z}^3$ is bipartite, under $\mathbb{P}_{\Lambda_L, \beta, 0}$ conditioned on $\sigma_{V_{\mathrm{od}}}$, the spins $(\sigma_x)_{x \in V_{\mathrm{ev}}}$ are independent with $\mathbb{E}[\sigma_x \mid \sigma_{V_{\mathrm{od}}}] = \tanh(h_x)$, where $h_x = \beta \sum_{y \in \Lambda_L, y \sim x} \sigma_y \in [-6\beta, 6\beta]$. Hence $\operatorname{Var}(\sigma_x \mid \sigma_{V_{\mathrm{od}}}) = 1 - \tanh^2(h_x) = \operatorname{sech}^2(h_x) \ge \operatorname{sech}^2(6\beta)$. For any $c : \Lambda_L \to \mathbb{C}$, put $S := \sum_{x \in \Lambda_L} c_x \sigma_x$. Using $\mathbb{E}[|S|^2] \ge \mathbb{E}[|S - \mathbb{E}[S \mid \sigma_{V_{\mathrm{od}}}]|^2]$ gives $\mathbb{E}[|S|^2] \ge \operatorname{sech}^2(6\beta) \sum_{x \in V_{\mathrm{ev}}} |c_x|^2$. Swapping $V_{\mathrm{ev}}$ and $V_{\mathrm{od}}$ and averaging gives
$$
\sum_{x, y \in \Lambda_L} c_x \overline{c_y} \langle \sigma_x \sigma_y \rangle_{\Lambda_L, \beta, 0} \ge \frac{1}{2} \operatorname{sech}^2(6\beta) \sum_{x \in \Lambda_L} |c_x|^2.
$$
Since $\beta < \beta_c < 1/2$, we have $6\beta < 3$ and $2\cosh^2(6\beta) < 2\cosh^2(3) < 204$ (verified via exact Taylor enclosure of $e^3$ in `verify.py`). Taking $c$ supported on a fixed finite $F$ and letting $L \to \infty$ gives $G_{\beta, FF} \succeq \frac{1}{204} I_F$. Taking $c_x = |\Lambda_L|^{-1/2} e^{i k \cdot x}$, the left-hand side is $\sum_{z \in \mathbb{Z}^3} e^{i k \cdot z} a_L(z)$ with $a_L(z) := |\Lambda_L|^{-1} \sum_{y \in \Lambda_L \cap (\Lambda_L - z)} \langle \sigma_{y+z} \sigma_y \rangle_{\Lambda_L, \beta, 0}$. We have $0 \le a_L(z) \le G_\beta(z) \in \ell^1(\mathbb{Z}^3)$, and for each fixed $z$ and $m \ge |z|$, $a_L(z) \ge \frac{|\Lambda_{L-m}|}{|\Lambda_L|} \langle \sigma_0 \sigma_z \rangle_{\Lambda_m, \beta, 0}$ for $L > m$, so $a_L(z) \to G_\beta(z)$ as $L \to \infty$. Dominated convergence gives $\widehat{G}_\beta(k) \ge \frac{1}{2}\operatorname{sech}^2(6\beta) > \frac{1}{204}$. $\square$

**Lemma 3.2 (Gaussian domination and infrared bound; [FSS76], [FILS78]).** *For every $\beta \in (0, \beta_c)$ and every $p \in \mathbb{R}^3$,*
$$
E(p)\,\widehat{G}_\beta(p) \le \frac{1}{\beta}. \tag{3.1}
$$

*Proof.* Fix an integer $L \ge 2$ and consider the periodic torus $\mathbb{T}_{2L}^3 = (\mathbb{Z}/2L\mathbb{Z})^3$ (a simple graph since $2L \ge 4$). Let $\vec{E} := \{(x, x + e_j) : x \in \mathbb{T}_{2L}^3,\, j \in \{1, 2, 3\}\}$ be the set of $3(2L)^3$ positively oriented edges. For $h = (h_e)_{e \in \vec{E}} \in \mathbb{R}^{\vec{E}}$, define
$$
\mathcal{Z}(h) := \sum_{\sigma \in \{\pm 1\}^{\mathbb{T}_{2L}^3}} \exp\!\left(-\frac{\beta}{2} \sum_{e = (x, y) \in \vec{E}} (\sigma_x - \sigma_y + h_e)^2\right).
$$
Since $(\sigma_x - \sigma_y)^2 = 2 - 2\sigma_x \sigma_y$, we have $\mathcal{Z}(0) = e^{-3\beta(2L)^3} Z_{\mathbb{T}_{2L}^3}(\beta, 0) > 0$. Because $\mathcal{Z}$ is continuous and $\mathcal{Z}(h) \to 0$ as $\|h\|_\infty \to \infty$ (as $(\sigma_x - \sigma_y + h_e)^2 \ge (|h_e| - 2)^2$ for $|h_e| > 2$), the set $\mathcal{M}$ of global maximizers of $\mathcal{Z}$ is nonempty. Choose $h^* \in \mathcal{M}$ maximizing the number of zero coordinates $|\{e \in \vec{E} : h^*_e = 0\}|$.

Suppose for contradiction that $h^* \ne 0$. By coordinate permutation and translation invariance, we may assume $h^*_{e_0} \ne 0$ for some $e_0 = (x^0, x^0 + e_1)$ with $x^0_1 = 0$, identifying $\mathbb{Z}/2L\mathbb{Z}$ with $\{-L+1, \dots, L\}$. Define the reflection $\vartheta(x_1, x_2, x_3) := (1 - x_1 \bmod 2L, x_2, x_3)$, which maps $V_+ := \{1, \dots, L\} \times (\mathbb{Z}/2L\mathbb{Z})^2$ bijectively onto $V_- := \{-L+1, \dots, 0\} \times (\mathbb{Z}/2L\mathbb{Z})^2$. Partition $\vec{E} = E_+ \sqcup E_- \sqcup E_0$, where $E_\pm$ consists of edges with both endpoints in $V_\pm$, and $E_0$ consists of the $2(2L)^2$ crossing edges (joining $x_1 = 0$ to $x_1 = 1$, and $x_1 = L$ to $x_1 = -L+1$). Note $e_0 \in E_0$, and each $e \in E_0$ joins some $x_+(e) \in V_+$ to $x_-(e) := \vartheta(x_+(e)) \in V_-$, so $\sigma_x - \sigma_y + h_e = \varepsilon_e(\sigma_{x_+(e)} - \sigma_{x_-(e)} + \tilde{h}_e)$ with $\varepsilon_e \in \{\pm 1\}$ and $\tilde{h}_e = \varepsilon_e h_e$.

Using $e^{-\frac{\beta}{2} u^2} = \int_{\mathbb{R}} e^{i \xi u}\,d\gamma(\xi)$ with $d\gamma(\xi) := (2\pi\beta)^{-1/2} e^{-\xi^2/(2\beta)}\,d\xi$ for each $e \in E_0$, we obtain for every $h \in \mathbb{R}^{\vec{E}}$
$$
\mathcal{Z}(h) = \int_{\mathbb{R}^{E_0}} e^{i \sum_{e \in E_0} \xi_e \tilde{h}_e} F_+(\xi)\,\overline{F_-(\xi)}\,d\gamma^{\otimes E_0}(\xi),
$$
where
$$
F_\pm(\xi) := \sum_{\sigma_\pm \in \{\pm 1\}^{V_\pm}} \exp\!\left(-\frac{\beta}{2} \sum_{e = (x, y) \in E_\pm} (\sigma_x - \sigma_y + h_e)^2 + i \sum_{e \in E_0} \xi_e \sigma_{x_\pm(e)}\right).
$$
Define $h^+ \in \mathbb{R}^{\vec{E}}$ by setting $h^+_e := h_e$ for $e \in E_+$, $h^+_e := 0$ for $e \in E_0$, $h^+_{(x, x+e_j)} := h_{(\vartheta x, \vartheta x + e_j)}$ for $(x, x+e_j) \in E_-$ with $j \in \{2, 3\}$, and $h^+_{(x, x+e_1)} := -h_{(\vartheta(x+e_1), \vartheta x)}$ for $(x, x+e_1) \in E_-$ (noting $\vartheta(x+e_1) = \vartheta x - e_1$, so $(\vartheta(x+e_1), \vartheta x) \in E_+$). Re-indexing the second spin sum in $|F_+(\xi)|^2$ via $\sigma_-(y) = \sigma'_+(\vartheta y)$ ($y \in V_-$) and integrating out $\xi$ gives $\int |F_+(\xi)|^2 d\gamma^{\otimes E_0} = \mathcal{Z}(h^+)$, and symmetrically $\int |F_-(\xi)|^2 d\gamma^{\otimes E_0} = \mathcal{Z}(h^-)$ where $h^-$ reflects $E_-$ to $E_+$ and vanishes on $E_0$. By Cauchy–Schwarz, $\mathcal{Z}(h)^2 \le \mathcal{Z}(h^+)\mathcal{Z}(h^-)$.

Applying this to $h = h^*$ forces $(h^*)^+, (h^*)^- \in \mathcal{M}$. If $z_+, z_-, z_0$ count the zero entries of $h^*$ in $E_+, E_-, E_0$, then $z_0 < |E_0|$ (as $h^*_{e_0} \ne 0$), while the zero counts of $(h^*)^+$ and $(h^*)^-$ are $2 z_+ + |E_0|$ and $2 z_- + |E_0|$, summing to $2(z_+ + z_- + |E_0|) > 2(z_+ + z_- + z_0)$. Thus at least one of $(h^*)^\pm \in \mathcal{M}$ has strictly more zero entries than $h^*$, a contradiction. Therefore $\mathcal{Z}(h) \le \mathcal{Z}(0)$ for all $h \in \mathbb{R}^{\vec{E}}$.

Now take any $f : \mathbb{T}_{2L}^3 \to \mathbb{R}$, set $h_{(x, y)} = t(f(x) - f(y))$ ($t \in \mathbb{R}$), and let $Y := \sum_{(x, y) \in \vec{E}} (\sigma_x - \sigma_y)(f(x) - f(y)) = \sum_x \sigma_x (-\Delta f)(x)$ and $Q(f) := \sum_{(x, y) \in \vec{E}} (f(x) - f(y))^2 = \sum_x f(x)(-\Delta f)(x)$. Since $\langle Y \rangle_{\mathbb{T}_{2L}^3, \beta, 0} = 0$, expanding $\mathcal{Z}(t \nabla f)/\mathcal{Z}(0) = e^{-\frac{\beta}{2} t^2 Q(f)} \langle e^{-\beta t Y} \rangle_{\mathbb{T}_{2L}^3, \beta, 0} \le 1$ to order $t^2$ gives $\beta^2 \langle Y^2 \rangle \le \beta Q(f)$, i.e., $\langle Y^2 \rangle \le \beta^{-1} Q(f)$. For $p \in \frac{\pi}{L}\mathbb{Z}^3 \cap [-\pi, \pi]^3$, apply this to $f_1(x) = \cos(p \cdot x)$ and $f_2(x) = \sin(p \cdot x)$ and add; since $(-\Delta)(e^{i p \cdot x}) = E(p) e^{i p \cdot x}$, we obtain
$$
E(p)^2 \left\langle \left|\sum_{x \in \mathbb{T}_{2L}^3} e^{i p \cdot x} \sigma_x\right|^2 \right\rangle_{\mathbb{T}_{2L}^3, \beta, 0} \le \frac{1}{\beta} E(p) (2L)^3.
$$
By translation invariance of $\mathbb{T}_{2L}^3$, dividing by $(2L)^3 E(p)$ (when $E(p) > 0$; $E(p) = 0$ is trivial) yields $E(p) \sum_{x \in (-L, L]^3} e^{i p \cdot x} \langle \sigma_0 \sigma_x \rangle_{\mathbb{T}_{2L}^3, \beta, 0} \le 1/\beta$. For any $p \in \pi \mathbb{Q}^3 \cap [-\pi, \pi]^3$, let $L \to \infty$ along multiples of a common denominator and apply [ADC21, Proposition 5.2(3)] to get (3.1). Continuity and $2\pi$-periodicity of $E$ and $\widehat{G}_\beta$ extend (3.1) to all $p \in \mathbb{R}^3$. $\square$

**Lemma 3.3 (Cartesian spectral representation and coordinate monotonicity; cf. [ADC21, Prop. 5.3, App. A.3]).** *Let $\beta \in (0, \beta_c)$ and put $m_0 := (e^{c(\beta)/2} - e^{-c(\beta)/2})^2 > 0$, where $c(\beta) > 0$ is from Lemma 2.3(3). For every $p_\perp \in [-\pi, \pi]^2$, there exist $c_0(p_\perp) \ge 0$ and a nonnegative Borel measure $\rho_{p_\perp}$ on $[m_0, \infty)$ with $\int_{[m_0, \infty)} m^{-1}\,d\rho_{p_\perp}(m) < \infty$ such that for all $p_1 \in [-\pi, \pi]$,*
$$
\widehat{G}_\beta(p_1, p_\perp) = c_0(p_\perp) + \int_{[m_0, \infty)} \frac{d\rho_{p_\perp}(m)}{E_1(p_1) + m}. \tag{3.2}
$$
*Consequently, in each coordinate $j \in \{1, 2, 3\}$ (with the other two fixed), $\widehat{G}_\beta(p)$ is nonincreasing in $|p_j| \in [0, \pi]$, and $p_j^2 \widehat{G}_\beta(p)$ is nondecreasing in $|p_j| \in [0, \pi]$.*

*Proof.* For integers $\ell \ge 3$ and $M \ge 3$, consider the periodic torus $\mathbb{T}_{M, \ell} := (\mathbb{Z}/M\mathbb{Z}) \times (\mathbb{Z}/\ell\mathbb{Z})^2$ with slice space $\Sigma_\ell := \{\pm 1\}^{(\mathbb{Z}/\ell\mathbb{Z})^2}$. Define the transfer matrix $T_\ell := D_\ell^{1/2} V_\ell D_\ell^{1/2}$ on $\mathbb{C}^{\Sigma_\ell}$, where $D_\ell$ is diagonal with entries $D_\ell(\tau, \tau) := \exp(\beta \sum_{\{x_\perp, y_\perp\}} \tau_{x_\perp} \tau_{y_\perp}) > 0$ (nearest-neighbor edges of $(\mathbb{Z}/\ell\mathbb{Z})^2$) and $V_\ell(\tau, \tau') := \prod_{x_\perp} e^{\beta \tau_{x_\perp} \tau'_{x_\perp}}$. As a tensor power of $\bigl(\begin{smallmatrix} e^\beta & e^{-\beta} \\ e^{-\beta} & e^\beta \end{smallmatrix}\bigr)$, whose eigenvalues are $2\cosh\beta > 0$ and $2\sinh\beta > 0$, $V_\ell$ is strictly positive definite; hence $T_\ell$ is real symmetric, strictly positive definite, and has strictly positive entries. By the Perron–Frobenius theorem, its largest eigenvalue $\lambda_0 > 0$ is simple and all other eigenvalues satisfy $0 < \lambda_j < \lambda_0$.

Fix $p_\perp \in [-\pi, \pi]^2$ and an integer $\ell_0 \ge 1$. For $\ell > 2\ell_0 + 4$ (identifying $[-\ell_0, \ell_0]^2 \subset (\mathbb{Z}/\ell\mathbb{Z})^2$), let $\mathcal{O}$ be the multiplication operator $(\mathcal{O}\psi)(\tau) := (2\ell_0 + 1)^{-1} (\sum_{x_\perp \in [-\ell_0, \ell_0]^2} e^{i p_\perp \cdot x_\perp} \tau_{x_\perp}) \psi(\tau)$. For any integer $n \ge 0$ and $M > n + 2$,
$$
\frac{1}{(2\ell_0 + 1)^2} \sum_{x_\perp, y_\perp \in [-\ell_0, \ell_0]^2} e^{i p_\perp \cdot (x_\perp - y_\perp)} \langle \sigma_{n, x_\perp} \sigma_{0, y_\perp} \rangle_{\mathbb{T}_{M, \ell}, \beta, 0} = \frac{\operatorname{Tr}(T_\ell^{M - n} \mathcal{O}^* T_\ell^n \mathcal{O})}{\operatorname{Tr}(T_\ell^M)}.
$$
Expanding in an orthonormal eigenbasis $(e_j)$ of $T_\ell$ (with $T_\ell e_0 = \lambda_0 e_0$) and letting $M \to \infty$ gives $\sum_j (\lambda_j / \lambda_0)^n |\langle e_j, \mathcal{O} e_0 \rangle|^2 = \int_{[0, 1]} \lambda^n \, d\nu_{\ell, \ell_0}(\lambda)$ for a finite nonnegative Borel measure $\nu_{\ell, \ell_0}$ on $[0, 1]$ (independent of $n$). For $r := \lfloor (\ell - 4)/2 \rfloor$ and $M > 2r + 3$, we have $2(r + 1) + 1 = 2r + 3 < \min(\ell, M)$, so $\Lambda_{r+1}$ embeds without wrap-around edges as an induced subgraph of $\mathbb{T}_{M, \ell}$ containing all $\mathbb{T}_{M, \ell}$-neighbors of $\Lambda_r$; hence Lemma 2.1(3) gives $\langle \sigma_x \sigma_y \rangle_{\Lambda_r, \beta, 0} \le \langle \sigma_x \sigma_y \rangle_{\mathbb{T}_{M, \ell}, \beta, 0} \le \langle \sigma_x \sigma_y \rangle_{\Lambda_r, \beta}^+$ for all $x, y \in \Lambda_r$ (which contains $(n, x_\perp)$ and $(0, y_\perp)$ once $r > \max(\ell_0, n)$). Letting $M \to \infty$ (each individual two-point limit exists by the same Perron–Frobenius eigenbasis expansion of $T_\ell$ applied to the single-spin multiplication operators $\tau \mapsto \tau_{x_\perp}$ and $\tau \mapsto \tau_{y_\perp}$) and then $\ell \to \infty$, [ADC21, Proposition 5.2(2)] implies $\lim_{\ell \to \infty} \lim_{M \to \infty} \langle \sigma_{n, x_\perp} \sigma_{0, y_\perp} \rangle_{\mathbb{T}_{M, \ell}, \beta, 0} = G_\beta(n, x_\perp - y_\perp)$. Since $\nu_{\ell, \ell_0}([0, 1])$ converges (at $n = 0$), Helly's selection theorem yields a finite nonnegative Borel measure $\nu_{\ell_0}$ on $[0, 1]$ such that for all $n \ge 0$,
$$
\int_{[0, 1]} \lambda^n \, d\nu_{\ell_0}(\lambda) = \sum_{z_\perp \in \mathbb{Z}^2} \prod_{j=2}^3 \left(1 - \frac{|z_j|}{2\ell_0 + 1}\right)_+ e^{i p_\perp \cdot z_\perp} G_\beta(n, z_\perp).
$$
As $\ell_0 \to \infty$, dominated convergence (since $G_\beta \in \ell^1$) sends the right-hand side to $a_n(p_\perp) := \sum_{z_\perp \in \mathbb{Z}^2} e^{i p_\perp \cdot z_\perp} G_\beta(n, z_\perp)$, and $\nu_{\ell_0}([0, 1]) \le \chi(\beta)$. Applying Helly's selection theorem again produces a finite nonnegative Borel measure $\nu_{p_\perp}$ on $[0, 1]$ with $a_n(p_\perp) = \int_{[0, 1]} \lambda^n \, d\nu_{p_\perp}(\lambda)$ for all $n \ge 0$ (with $0^0 = 1$).

Put $\lambda_* := e^{-c(\beta)} \in (0, 1)$. By Lemma 2.3(3), $a_n(p_\perp) \le C(\beta) \lambda_*^n$ where $C(\beta) := \sum_{z_\perp \in \mathbb{Z}^2} e^{-c(\beta)\|z_\perp\|_1} < \infty$. For every $\delta > 0$, $(\lambda_* + \delta)^n \nu_{p_\perp}([\lambda_* + \delta, 1]) \le a_n(p_\perp) \le C(\beta) \lambda_*^n$, so letting $n \to \infty$ gives $\operatorname{supp}(\nu_{p_\perp}) \subset [0, \lambda_*]$. Since $a_{-n}(p_\perp) = a_n(p_\perp)$ and $\sum_{n \in \mathbb{Z}} \lambda_*^{|n|} < \infty$, Fubini's theorem yields
$$
\widehat{G}_\beta(p_1, p_\perp) = \sum_{n \in \mathbb{Z}} a_{|n|}(p_\perp) e^{i p_1 n} = \nu_{p_\perp}(\{0\}) + \int_{(0, \lambda_*]} \frac{1 - \lambda^2}{1 - 2\lambda \cos p_1 + \lambda^2}\,d\nu_{p_\perp}(\lambda).
$$
For $\lambda \in (0, \lambda_*]$, dividing numerator and denominator by $\lambda$ gives $\frac{\lambda^{-1} - \lambda}{E_1(p_1) + m(\lambda)}$ where $m(\lambda) := \lambda^{-1} + \lambda - 2 = (\lambda^{-1/2} - \lambda^{1/2})^2 \ge m_0$. Setting $c_0(p_\perp) := \nu_{p_\perp}(\{0\}) \ge 0$ and letting $\rho_{p_\perp}$ be the pushforward of $(\lambda^{-1} - \lambda)\,d\nu_{p_\perp}(\lambda)|_{(0, \lambda_*]}$ under $m(\lambda)$ gives (3.2), and evaluating at $p_1 = 0$ shows $\int_{[m_0, \infty)} m^{-1}\,d\rho_{p_\perp}(m) \le \widehat{G}_\beta(0, p_\perp) \le \chi(\beta) < \infty$.

Since $E_1(p_1) = 4\sin^2(p_1/2)$ is nondecreasing on $[0, \pi]$, (3.2) implies that $\widehat{G}_\beta(p_1, p_\perp)$ is nonincreasing and $E_1(p_1)\widehat{G}_\beta(p_1, p_\perp) = c_0(p_\perp) E_1(p_1) + \int \frac{E_1(p_1)}{E_1(p_1)+m}\,d\rho_{p_\perp}(m)$ is nondecreasing on $[0, \pi]$. Moreover, for $u \in (0, \pi/2]$, $\frac{d}{du}(u/\sin u) = (\sin u - u\cos u)/\sin^2 u > 0$ (since $\frac{d}{du}(\sin u - u\cos u) = u\sin u > 0$), so $p_1^2 / E_1(p_1) = ((p_1/2)/\sin(p_1/2))^2$ is nondecreasing on $(0, \pi]$. Multiplying gives monotonicity of $p_1^2 \widehat{G}_\beta(p_1, p_\perp)$ on $[0, \pi]$ (including $p_1 = 0$). Cubic symmetry and evenness yield the same for all $j \in \{1, 2, 3\}$. $\square$

**Lemma 3.4 (Diagonal Fourier monotonicity; cf. [ADC21, §5.3], [FILS78]).** *For every $\beta \in (0, \beta_c)$ and every $p \in [-\pi, \pi]^3$ with $\|p\|_1 \le \pi/2$,*
$$
\widehat{G}_\beta(p) \ge \widehat{G}_\beta(\|p\|_1, 0, 0) - \frac{1}{2\beta}. \tag{3.3}
$$
*In particular, for $\beta \in [1/6, \beta_c)$, $\widehat{G}_\beta(p) \ge \widehat{G}_\beta(\|p\|_1, 0, 0) - 3$.*

*Proof.* Introduce rotated coordinates $u = x_1 + x_2$, $v = x_1 - x_2$ (so $u \equiv v \pmod 2$). For integers $\ell \ge 6$ and $N > 2\ell$, define the finite simple graph $\Gamma_{2N, \ell}$ with vertex set $\{(u, v, x_3) \in [-\ell, \ell] \times (\mathbb{Z}/2N\mathbb{Z}) \times [-\ell, \ell] : u \equiv v \pmod 2\}$ (well-defined since $2N$ is even) and edges of two types: $\{(u, v, x_3), (u, v, x_3 + 1)\}$ for $-\ell \le x_3 < \ell$, and $\{(u, v, x_3), (u', v + 1, x_3)\}$ (with $v + 1$ mod $2N$) whenever $|u - u'| = 1$. Put $S_{\mathrm{ev}} := \{(u, x_3) \in [-\ell, \ell]^2 : u \text{ even}\}$ and $S_{\mathrm{od}} := \{(u, x_3) \in [-\ell, \ell]^2 : u \text{ odd}\}$, and define the real matrix $T : \mathbb{C}^{\{\pm 1\}^{S_{\mathrm{od}}}} \to \mathbb{C}^{\{\pm 1\}^{S_{\mathrm{ev}}}}$ by
$$
T(\sigma, \tau) := \exp\!\left(\frac{\beta}{2} H_{\mathrm{ev}}(\sigma) + \beta \sum_{\substack{(u, x_3) \in S_{\mathrm{ev}},\, (u', x_3) \in S_{\mathrm{od}} \\ |u - u'| = 1}} \sigma_{u, x_3} \tau_{u', x_3} + \frac{\beta}{2} H_{\mathrm{od}}(\tau)\right),
$$
where $H_{\mathrm{ev}}(\sigma) := \sum_{u \in [-\ell, \ell] \cap 2\mathbb{Z}} \sum_{x_3 = -\ell}^{\ell - 1} \sigma_{u, x_3} \sigma_{u, x_3 + 1}$ and similarly for $H_{\mathrm{od}}(\tau)$. Then $K := T T^*$ is the two-step transfer matrix from slice $v = 2k$ to slice $v = 2k + 2$. It is real symmetric, positive semidefinite (all eigenvalues $\ge 0$), and has strictly positive entries, so by the Perron–Frobenius theorem its top eigenvalue $\lambda_0 > 0$ is simple and all remaining eigenvalues lie in $[0, \lambda_0)$.

Fix $s, p_3 \in \mathbb{R}$ and an integer $\ell_0 \ge 1$. For $\ell > 4\ell_0 + 6$, set $A_{\ell_0} := \{(2a, x_3) : a, x_3 \in [-\ell_0, \ell_0] \cap \mathbb{Z}\} \subset S_{\mathrm{ev}}$ and let $\mathcal{O}$ be multiplication by $(2\ell_0 + 1)^{-1} \sum_{(u, x_3) \in A_{\ell_0}} e^{i(s u + p_3 x_3)} \sigma_{u, x_3}$. For any integer $k \ge 0$ and $N > \max(2\ell, k + 1)$, the correlation $\langle \mathcal{O}(\sigma^{(2k)}) \overline{\mathcal{O}(\sigma^{(0)})} \rangle_{\Gamma_{2N, \ell}, \beta, 0}$ equals $\operatorname{Tr}(K^{N-k} \mathcal{O}^* K^k \mathcal{O}) / \operatorname{Tr}(K^N)$, which converges as $N \to \infty$ to $\sum_j (\lambda_j / \lambda_0)^k |\langle e_j, \mathcal{O} e_0 \rangle|^2 = \int_{[0, 1]} \lambda^k \, d\mu_{\ell, \ell_0}(\lambda)$ (using $K^0 = I$ and $0^0 = 1$).

Set $r(\ell) := \lfloor \ell / 2 \rfloor - 2$. For $x \in \Lambda_{r(\ell) + 1}$, $|x_1 \pm x_2| \le 2(r(\ell) + 1) \le \ell - 2$ and $|x_3| \le \ell - 2$. Since $2N > 4\ell$, the map $\iota(x_1, x_2, x_3) := (x_1 + x_2, (x_1 - x_2) \bmod 2N, x_3)$ embeds $\Lambda_{r(\ell) + 1}$ isomorphically as an induced subgraph of $\Gamma_{2N, \ell}$ (indeed $|v(x) - v(y)| \le 2\ell - 4 < 2N - 1$), and every $\Gamma_{2N, \ell}$-neighbor of a site in $\iota(\Lambda_{r(\ell)})$ lies in $\iota(\Lambda_{r(\ell) + 1})$ (lifting $v$ to $[-\ell + 1, \ell - 1]$, shifting $(u, v)$ by $(\pm 1, \pm 1)$ shifts $(x_1, x_2)$ by $(\pm 1, 0)$ or $(0, \pm 1)$). Hence for any fixed $k \ge 0$ and $(2a, x_3), (2a', x_3') \in A_{\ell_0}$, once $r(\ell) > \ell_0 + k$, Lemma 2.1(3) sandwiches $\langle \sigma_{2a, 2k, x_3} \sigma_{2a', 0, x_3'} \rangle_{\Gamma_{2N, \ell}, \beta, 0}$ between $\langle \sigma_x \sigma_y \rangle_{\Lambda_{r(\ell)}, \beta, 0}$ and $\langle \sigma_x \sigma_y \rangle_{\Lambda_{r(\ell)}, \beta}^+$ where $x = (a + k, a - k, x_3)$ and $y = (a', a', x_3')$. Letting $N \to \infty$ (each individual two-point limit exists by the same Perron–Frobenius eigenbasis expansion of $K$ applied to single-spin multiplication operators, using $K^0 = I$ and $0^0 = 1$), then $\ell \to \infty$ (via [ADC21, Proposition 5.2(2)]), and then $\ell_0 \to \infty$ (via dominated convergence, since $G_\beta \in \ell^1$), two applications of Helly's selection theorem on $[0, 1]$ (exactly as in Lemma 3.3) give a finite nonnegative Borel measure $\mu_{s, p_3}$ on $[0, 1]$ such that for all $k \ge 0$,
$$
c_k(s, p_3) := \sum_{w \in \mathbb{Z},\, z_3 \in \mathbb{Z}} e^{i(2 s w + p_3 z_3)} G_\beta(w + k, w - k, z_3) = \int_{[0, 1]} \lambda^k \, d\mu_{s, p_3}(\lambda).
$$
Since $|w + k| + |w - k| = 2\max(|w|, k) \ge |w| + k$ for $k \ge 0$, Lemma 2.3(3) gives $|c_k(s, p_3)| \le e^{-c(\beta) k} \sum_{w, z_3} e^{-c(\beta)(|w| + |z_3|)}$, so $\operatorname{supp}(\mu_{s, p_3}) \subset [0, e^{-c(\beta)}]$. Moreover $c_{-k}(s, p_3) = c_k(s, p_3)$ by swapping the first two coordinates of $G_\beta$. As $(w, k)$ ranges over $\mathbb{Z}^2$, $(x_1, x_2) = (w + k, w - k)$ ranges bijectively over $\{(x_1, x_2) \in \mathbb{Z}^2 : x_1 + x_2 \text{ even}\}$, with $2sw + 2\delta k = (s + \delta) x_1 + (s - \delta) x_2$. Since $\mathbf{1}_{x_1 + x_2 \text{ even}} = \frac{1}{2}(1 + e^{i\pi(x_1 + x_2)})$, multiplying by $e^{2 i \delta k}$, summing over $k \in \mathbb{Z}$, and applying Fubini gives, for all $\delta \in \mathbb{R}$,
$$
\frac{1}{2}\Big[\widehat{G}_\beta(s + \delta, s - \delta, p_3) + \widehat{G}_\beta(s + \delta + \pi, s - \delta + \pi, p_3)\Big] = \int_{[0, e^{-c(\beta)}]} \frac{1 - \lambda^2}{1 - 2\lambda \cos(2\delta) + \lambda^2}\,d\mu_{s, p_3}(\lambda).
$$
The right-hand side is nonincreasing in $|\delta| \in [0, \pi/2]$. For any $q_1, q_2 \ge 0$ with $q_1 + q_2 \le \pi/2$, set $s = (q_1 + q_2)/2 \in [0, \pi/4]$ and compare $\delta_1 = |q_1 - q_2|/2$ with $\delta_2 = s$ ($0 \le \delta_1 \le \delta_2 \le \pi/4 < \pi/2$). Using symmetry in the first two coordinates and $\widehat{G}_\beta \ge 0$, we obtain
$$
\widehat{G}_\beta(q_1, q_2, p_3) + \widehat{G}_\beta(q_1 + \pi, q_2 + \pi, p_3) \ge \widehat{G}_\beta(q_1 + q_2, 0, p_3).
$$
Since $q_1, q_2 \in [0, \pi/2]$, $\cos(q_j + \pi) = -\cos q_j \le 0$, so $E(q_1 + \pi, q_2 + \pi, p_3) \ge 2(1 + \cos q_1) + 2(1 + \cos q_2) \ge 4$, and Lemma 3.2 gives $\widehat{G}_\beta(q_1 + \pi, q_2 + \pi, p_3) \le \frac{1}{4\beta}$. Thus $\widehat{G}_\beta(q_1, q_2, p_3) \ge \widehat{G}_\beta(q_1 + q_2, 0, p_3) - \frac{1}{4\beta}$. Given $p$ with $\|p\|_1 \le \pi/2$, apply this first to $(|p_1|, |p_2|, |p_3|)$ and then (after swapping coordinates $2$ and $3$) to $(|p_1| + |p_2|, |p_3|, 0)$ to obtain (3.3). For $\beta \ge 1/6$, $\frac{1}{2\beta} \le 3$. $\square$

We will repeatedly use the elementary inequality $\sin u \ge u(1 - u^2/6)$ for all $u \ge 0$ (since $f(u) = \sin u - u + u^3/6$ has $f(0) = f'(0) = f''(0) = 0$ and $f'''(u) = 1 - \cos u \ge 0$), as well as Jordan's inequality $\sin u \ge \frac{2}{\pi} u$ for $u \in [0, \pi/2]$ (by concavity of $\sin$) and $|\sin u| \le |u|$. For an integer $m \ge 1$ and $q \in [-\pi m, \pi m]^3$, define the rescaled spectral density and its reciprocal
$$
w_m(q) := \frac{\widehat{G}_\beta(q/m)}{X_m}, \qquad u_m(q) := \frac{X_m}{\widehat{G}_\beta(q/m)}.
$$

**Proposition 3.5 (Explicit sliding-scale infrared bound and Fourier comparisons; cf. [ADC21, Thm. 5.6], [Shm26, Lemma 14]).** *Let $\beta \in [1/6, \beta_c)$ and set $C_{\mathrm{SS}} := 8000$.*
1. *For every integer $m \ge 1$, $\widehat{G}_\beta(1/m, 1/m, 1/m) \le 64 X_m$ and $A_m := \widehat{G}_\beta(\frac{\pi}{2m}, 0, 0) \le 248 X_m$.*
2. *For all integers $M \ge m \ge 1$, $X_M \le 32 (M/m)^2 A_m \le C_{\mathrm{SS}} (M/m)^2 X_m$. For all reals $t \ge s \ge 1$, $X_t \le 32000 (t/s)^2 X_s$.*
3. *For every integer $m \ge 1$ and every $k \in [-\pi, \pi]^3$ with $|k|_\infty \le 1/m$, we have $\widehat{G}_\beta(k) \ge X_m / 150000$; if in addition $X_m \ge 720$, then $m \ge 2$ and $\widehat{G}_\beta(k) \ge X_m / 240$.*
4. *For every integer $m \ge 1$ with $X_m \ge 720$ and every $q \in [-\pi m, \pi m]^3$, $u_m(q) \le 240 \prod_{i=1}^3 (1 + q_i^2)$ (and $u_m(1, 1, 1) \le 240$).*
5. *For every integer $m \ge 1$ and every $q_2 \in [-\pi m, \pi m] \setminus \{0\}$, $w_m(0, q_2, 0) \le 612 / q_2^2$ if $|q_2| < \pi/2$, and $w_m(0, q_2, 0) \le 248$ if $|q_2| \ge \pi/2$.*

*Proof.* For any integer $m \ge 1$, let $D_m(t) := \frac{1}{m}|\sum_{j=0}^{m-1} e^{ijt}|^2 = \sum_{|n| < m} (1 - |n|/m) e^{int}$ be the Fejér kernel. Then $0 \le D_m(t) \le m$, $\int_{-\pi}^\pi D_m(t)\,\frac{dt}{2\pi} = 1$, $D_m(t) = \frac{\sin^2(mt/2)}{m \sin^2(t/2)} \ge m \big(\frac{\sin(mt/2)}{mt/2}\big)^2$ for $0 < |t| \le \pi$, and (since $G_\beta \in \ell^1$)
$$
\int_{[-\pi, \pi]^3} \widehat{G}_\beta(k) \prod_{i=1}^3 D_m(k_i) \frac{dk}{(2\pi)^3} = \sum_{x \in \mathbb{Z}^3} G_\beta(x) \prod_{i=1}^3 \left(1 - \frac{|x_i|}{m}\right)_+. \tag{3.4}
$$

(1) The right-hand side of (3.4) is at most $X_m$. For $|t| \le 1/m$, $u = m|t|/2 \le 1/2$, so $D_m(t) \ge m(1 - 1/24)^2 > \frac{9}{10} m$, and $\int_{-1/m}^{1/m} D_m(t)\,\frac{dt}{2\pi} \ge \frac{9}{10\pi} > \frac{1}{4}$. Restricting the left-hand side of (3.4) to $[-1/m, 1/m]^3$ and applying Lemma 3.3 yields $X_m \ge 4^{-3} \widehat{G}_\beta(1/m, 1/m, 1/m)$, so $\widehat{G}_\beta(1/m, 1/m, 1/m) \le 64 X_m$. Similarly, for $|t| \le \pi/(6m)$, $u = m|t|/2 \le \pi/12$, so $D_m(t) \ge m(1 - (\pi/12)^2/6)^2 > \frac{97}{100} m$ and $\int_{-\pi/(6m)}^{\pi/(6m)} D_m(t)\,\frac{dt}{2\pi} \ge \frac{1}{6} \cdot \frac{97}{100} > \frac{4}{25}$. Thus $\widehat{G}_\beta(\frac{\pi}{6m}, \frac{\pi}{6m}, \frac{\pi}{6m}) \le (25/4)^3 X_m$. By Lemma 3.4 (as $\frac{3\pi}{6m} = \frac{\pi}{2m} \le \frac{\pi}{2}$) and $X_m \ge 1$, $A_m \le (25/4)^3 X_m + 3 \le ((25/4)^3 + 3) X_m < 248 X_m$.

(2) For any $k \in [-\pi, \pi]^3 \setminus \{0\}$, put $\rho := |k|_\infty \in (0, \pi]$. By Lemma 3.3 and cubic symmetry, $\widehat{G}_\beta(k) \le \widehat{G}_\beta(\rho, 0, 0)$, which is at most $A_m$ if $\rho \ge \frac{\pi}{2m}$, and at most $(\frac{\pi}{2m\rho})^2 A_m$ if $0 < \rho < \frac{\pi}{2m}$ (since $\rho^2 \widehat{G}_\beta(\rho, 0, 0) \le (\frac{\pi}{2m})^2 A_m$). In (3.4) with $2M$ in place of $m$, every $x \in \Lambda_M$ satisfies $1 - |x_i|/(2M) \ge 1/2$, so the right-hand side is at least $X_M / 8$. Split the integral on the left at $|k|_\infty = \frac{\pi}{2M}$ (noting $\frac{\pi}{2M} \le \frac{\pi}{2m}$ since $M \ge m$):
- On $\{|k|_\infty \ge \frac{\pi}{2M}\}$, $\widehat{G}_\beta(k) \le \max(1, (M/m)^2) A_m = (M/m)^2 A_m$; since $\prod_{i=1}^3 D_{2M}(k_i) \frac{dk}{(2\pi)^3}$ is a probability measure, this region contributes at most $(M/m)^2 A_m$.
- On $\{0 < |k|_\infty < \frac{\pi}{2M}\}$, use $D_{2M}(k_i) \le 2M$ and $\int_{|k|_\infty < R} |k|_\infty^{-2}\,dk = 3 \cdot 2 \int_0^R (2t)^2 t^{-2}\,dt = 24 R$ (with $R = \frac{\pi}{2M}$) to bound the contribution by
  $$
  \frac{\pi^2 A_m}{4 m^2} \cdot \frac{8 M^3}{8 \pi^3} \cdot 24 \cdot \frac{\pi}{2M} = 3 \left(\frac{M}{m}\right)^2 A_m.
  $$
Adding gives $X_M / 8 \le 4 (M/m)^2 A_m$, i.e., $X_M \le 32 (M/m)^2 A_m \le 32 \cdot 248 (M/m)^2 X_m \le 8000 (M/m)^2 X_m$. For reals $t \ge s \ge 1$, $\lfloor t \rfloor \le t$ and $\lfloor s \rfloor > s/2$ (as $s < \lfloor s \rfloor + 1 \le 2\lfloor s \rfloor$), so $X_t = X_{\lfloor t \rfloor} \le 8000 (\lfloor t \rfloor / \lfloor s \rfloor)^2 X_{\lfloor s \rfloor} \le 32000 (t/s)^2 X_s$.

(3) Suppose $X_m \ge 720$. Since $X_1 \le |\Lambda_1| = 27 < 720$, we have $m \ge 2$, so $3/m \le 3/2 < \pi/2$ and $\frac{\pi}{2m} < \frac{3}{m}$. For $|k|_\infty \le 1/m$, Lemmas 3.3 and 3.4 and part (2) (with $M = m$, giving $A_m \ge X_m / 32$) yield
$$
\widehat{G}_\beta(k) \ge \widehat{G}_\beta\!\left(\frac{1}{m}, \frac{1}{m}, \frac{1}{m}\right) \ge \widehat{G}_\beta\!\left(\frac{3}{m}, 0, 0\right) - 3 \ge \left(\frac{\pi}{6}\right)^2 A_m - 3 \ge \frac{\pi^2}{1152} X_m - 3 > \frac{X_m}{120} - \frac{X_m}{240} = \frac{X_m}{240}.
$$
If instead $X_m < 720$, Lemma 3.1(2) gives $\widehat{G}_\beta(k) > \frac{1}{204} > \frac{X_m}{720 \cdot 204} > \frac{X_m}{150000}$.

(4) Put $\tilde{q}_i := \min(|q_i|, 1)$. Moving each coordinate from $\tilde{q}_i / m$ to $|q_i| / m$ one at a time, Lemma 3.3 gives a factor $1 \ge (1 + q_i^2)^{-1}$ when $|q_i| \le 1$, and a factor $q_i^{-2} \ge (1 + q_i^2)^{-1}$ when $1 < |q_i| \le \pi m$. Hence $\widehat{G}_\beta(q/m) \ge \widehat{G}_\beta(\tilde{q}/m) \prod_{i=1}^3 (1 + q_i^2)^{-1} \ge \frac{X_m}{240} \prod_{i=1}^3 (1 + q_i^2)^{-1}$ by part (3). Also $u_m(1, 1, 1) \le 240$ directly from part (3).

(5) By cubic symmetry and the bound on $\widehat{G}_\beta(\rho, 0, 0)$ in part (2) with $\rho = |q_2|/m$, $w_m(0, q_2, 0) \le A_m / X_m \le 248$ for $|q_2| \ge \pi/2$, and $w_m(0, q_2, 0) \le \frac{\pi^2}{4 q_2^2} \frac{A_m}{X_m} \le \frac{248 \pi^2}{4 q_2^2} < \frac{612}{q_2^2}$ for $0 < |q_2| < \pi/2$. (All rational/$\pi$ comparisons are verified in `verify.py`.) $\square$

---

## 4. Exact-prediction monotonicity and explicit subcritical growth

### 4.1. Linear prediction matrices and bond monotonicity

Let $D = (V_D, E_D)$ be a finite simple graph with couplings $K_e \ge 0$, let $V$ be a finite set of sites (possibly containing sites outside $V_D$, using the zero-extension convention for $G_D$), and let $S \subset V$ be nonempty. Let $G$ denote the $V \times V$ matrix $(G_D(x, y))_{x, y \in V}$ (zero-extended off $V_0 := V \cap V_D$), and let $E$ be the $V \times V$ diagonal indicator matrix of $S$ ($E_{xx} = \mathbf{1}_{x \in S}$). Fix a scalar $X > 0$ (held independent of $K$).

On $V_0$, $G_{V_0 V_0}$ is strictly positive definite: every $\sigma \in \{\pm 1\}^{V_D}$ has strictly positive probability, and for any nonzero $c \in \mathbb{R}^{V_0}$, flipping a spin with $c_x \ne 0$ shows $\sum_{x \in V_0} c_x \sigma_x$ is not identically zero. In particular, for every $t \ge 0$, $I_V + \frac{t}{X} G E$ is invertible (it is block-diagonal with blocks $G_{V_0 V_0}(G_{V_0 V_0}^{-1} + \frac{t}{X} E_{V_0 V_0})$ on $V_0$ and $I_{V \setminus V_0}$ on $V \setminus V_0$), so we may define
$$
P_t^D := \left(I_V + \frac{t}{X} G E\right)^{-1} G \qquad (t \ge 0). \tag{4.1}
$$
When $V \subset V_D$ (so $G_{SS} \succ 0$), we also define the exact-prediction Schur complement
$$
P_\infty^D := G - G_{\cdot S} G_{SS}^{-1} G_{S \cdot}. \tag{4.2}
$$
(For $G_\beta$ on $\mathbb{Z}^3$ at $\beta < \beta_c$ and a finite nonempty $S \subset \mathbb{Z}^3$, Lemma 3.1(2) gives $G_{\beta, SS} \succ 0$, so we define $P_{t, S}(f, g)$ and $P_{\infty, S}(f, g)$ for finitely supported $f, g$ by the exact same Woodbury and Schur-complement formulas (4.3) and (4.2) below.)

**Lemma 4.1 (Prediction formulas and bond monotonicity; after [Hua26, §7, Prop. 7.1]).** *In the setting above:*
1. *For every $t > 0$, the Woodbury identity holds (including under zero extension off $V_0$):*
   $$
   P_t^D = G - G_{\cdot S}\left(\frac{X}{t} I_S + G_{SS}\right)^{-1} G_{S \cdot}. \tag{4.3}
   $$
   *In particular, $P_t^D$ is symmetric, satisfies $0 \preceq P_t^D \preceq G$, $(I_V + \frac{t}{X} G E)^{-1} = I_V - \frac{t}{X} P_t^D E$, and $P_t^D (I_V + \frac{t}{X} E G) = G$, and for every $f \in \mathbb{R}^V$,*
   $$
   P_t^D(f, f) = \min_{\substack{b \in \mathbb{R}^V \\ \operatorname{supp} b \subset S}} \left[ G(f - b, f - b) + \frac{X}{t} \|b\|_2^2 \right], \tag{4.4}
   $$
   *with unique minimizer $b_t = \frac{t}{X} E P_t^D f$. If $V \subset V_D$, then $P_\infty^D(f, f) = \min_{\operatorname{supp} b \subset S} G(f - b, f - b)$ with unique minimizer $b_\infty$ given on $S$ by $G_{SS}^{-1} G_{S \cdot} f$, and $0 \preceq P_\infty^D \preceq P_t^D \preceq G$. Moreover, $P_t^D(f, f)$ and $P_\infty^D(f, f)$ do not change if $V$ is enlarged while keeping $S \cup \operatorname{supp} f \subset V$.*
2. *Assume $V \subset V_D$ and let $e = \{u, v\} \in E_D$. Write $M_e := \partial_{K_e} G$. For every $f \in \mathbb{R}^V$ and $t > 0$,*
   $$
   \partial_{K_e} P_t^D(f, f) = M_e(W_t, W_t), \qquad W_t := f - \frac{t}{X} E P_t^D f. \tag{4.5}
   $$
   *If in addition $e \cap S \ne \emptyset$, then with $W := f - b_\infty$,*
   $$
   \partial_{K_e} P_\infty^D(f, f) = -2 J_D(u, v, W, W) \le 0. \tag{4.6}
   $$

*Proof.* (1) Since $G_{SS} \succeq 0$ and $X/t > 0$, $\frac{X}{t} I_S + G_{SS} \succ 0$ is invertible. Multiplying the right-hand side of (4.3) on the left by $I_V + \frac{t}{X} G E$ gives
$$
G + \frac{t}{X} G_{\cdot S} G_{S \cdot} - G_{\cdot S}\left(I_S + \frac{t}{X} G_{SS}\right)\left(\frac{X}{t} I_S + G_{SS}\right)^{-1} G_{S \cdot} = G,
$$
proving (4.3). Symmetry of $P_t^D$ is immediate from (4.3), and taking the transpose of $(I_V + \frac{t}{X} G E) P_t^D = G$ gives $P_t^D(I_V + \frac{t}{X} E G) = G$. Also $(I_V + \frac{t}{X} G E)(I_V - \frac{t}{X} P_t^D E) = I_V + \frac{t}{X} G E - \frac{t}{X} G E = I_V$. For (4.4), the quadratic objective $\Phi_t(b) := G(f - b, f - b) + \frac{X}{t}\|b\|_2^2$ is strictly convex on $\{b : \operatorname{supp} b \subset S\}$ with unique critical point satisfying $E G(f - b) = \frac{X}{t} b$. For $b_t = \frac{t}{X} E P_t^D f$, we have $G(f - b_t) = (G - \frac{t}{X} G E P_t^D) f = P_t^D f$, so $E G(f - b_t) = E P_t^D f = \frac{X}{t} b_t$, and $\Phi_t(b_t) = \langle f - b_t, P_t^D f \rangle + \langle b_t, E P_t^D f \rangle = \langle f, P_t^D f \rangle$ (since $E b_t = b_t$). Evaluating $\Phi_t(0) = G(f, f)$ and noting $\Phi_t \ge 0$ gives $0 \preceq P_t^D \preceq G$. When $V \subset V_D$, $G(f - b, f - b)$ is strictly convex on $\{b : \operatorname{supp} b \subset S\}$ with normal equation $(G(f - b))_S = 0$, solved uniquely by $b_\infty$, and $G(f - b_\infty, f - b_\infty) = \langle f, G(f - b_\infty) \rangle = P_\infty^D(f, f) \le \Phi_t(b_t) = P_t^D(f, f)$. Independence of enlarging $V$ is manifest from (4.2) and (4.3).

(2) Both $b_t$ and $b_\infty$ depend smoothly on $K$ (by (4.3) and $G_{SS} \succ 0$) and stay supported in $S$. Differentiating $\Phi_t(b_t)$ gives $\partial_{K_e} P_t^D(f, f) = M_e(W_t, W_t) + 2\langle \frac{X}{t} b_t - E G W_t, \partial_{K_e} b_t \rangle = M_e(W_t, W_t)$, proving (4.5). Likewise, differentiating $G(W, W)$ gives $\partial_{K_e} P_\infty^D(f, f) = M_e(W, W) - 2 \langle G W, \partial_{K_e} b_\infty \rangle = M_e(W, W)$ since $(GW)_S = 0$. For all $x, y \in V$, $M_e(x, y) = \langle \sigma_u \sigma_v \sigma_x \sigma_y \rangle_D - G_D(u, v) G_D(x, y) = G_D(u, x) G_D(v, y) + G_D(u, y) G_D(v, x) - 2 J_D(u, v, x, y)$, so
$$
M_e(W, W) = 2 G_D(u, W) G_D(v, W) - 2 J_D(u, v, W, W).
$$
If $e \cap S \ne \emptyset$, at least one of $G_D(u, W), G_D(v, W)$ vanishes because $(GW)_S = 0$. Finally, for $s \in \mathbb{R}$, set $\varphi(s) := \langle \sigma_u; \sigma_v \rangle_{D, K, sW} = \partial_{h_u}\partial_{h_v} \log Z_{D, K, h}|_{h = sW}$ (extending $W$ by $0$ on $V_D \setminus V$). By [DSS23, Corollary 1.3], $\varphi(s) \le \varphi(0)$ for all $s \in \mathbb{R}$. Hence $0 \ge \varphi''(0) = \sum_{x, y \in V} W_x W_y u_4^{D, K}(\sigma_u, \sigma_v, \sigma_x, \sigma_y) = -2 J_D(u, v, W, W)$, proving (4.6). $\square$

**Corollary 4.2 (Separation inequality; [Hua26, proof of Cor. 7.2], [Shm26, Lemma 15]).** *Let $\beta \in [0, \beta_c)$, let $S \subset \mathbb{Z}^3$ be finite and nonempty, and let $f, h : \mathbb{Z}^3 \to [0, \infty)$ be finitely supported such that every nearest-neighbor path in $\mathbb{Z}^3$ from $\operatorname{supp} f$ to $\operatorname{supp} h$ visits $S$, and $S \cap (\operatorname{supp} f \cup \operatorname{supp} h) = \emptyset$. Then*
$$
2 G_\beta(f, h) \le \sup\left\{ \frac{G_\beta(b, f + h)^2}{G_\beta(b, b)} : b \in \mathbb{R}^{\mathbb{Z}^3} \setminus \{0\},\; \operatorname{supp} b \subset S \right\}. \tag{4.7}
$$

*Proof.* Choose $n$ large enough that $S \cup \operatorname{supp} f \cup \operatorname{supp} h \subset \Lambda_n =: D_1$, and let $D_0$ be obtained from $D_1$ by setting to $0$ the coupling of every edge incident to $S$. Interpolating those couplings linearly from $0$ to $\beta$, Lemma 4.1(2) gives, with $p := f + h$,
$$
P_\infty^{D_1}(p, p) \le P_\infty^{D_0}(p, p) \le G_{D_0}(p, p) = G_{D_0}(f, f) + G_{D_0}(h, h) \le G_{D_1}(f, f) + G_{D_1}(h, h),
$$
where the equality holds because every $x \in \operatorname{supp} f$ and $y \in \operatorname{supp} h$ lie in distinct connected components of the positive-coupling subgraph $(V_{D_0}, \{e \in E(D_1) : K_e > 0\})$ (with $K_e$ denoting the coupling of $e$ in $D_0$, so $G_{D_0}(f, h) = 0$), and the last inequality uses $f, h \ge 0$ and Lemma 2.1(2). Subtracting from $G_{D_1}(p, p) = G_{D_1}(f, f) + G_{D_1}(h, h) + 2 G_{D_1}(f, h)$ and using (4.2) gives
$$
2 G_{D_1}(f, h) \le \langle (G_{D_1} p)_S,\, (G_{D_1, SS})^{-1} (G_{D_1} p)_S \rangle.
$$
Since $S$ and $\operatorname{supp} p$ are finite and $G_{D_1, SS} \to G_{\beta, SS} \succ 0$ (Lemma 3.1(2)), letting $n \to \infty$ gives $2 G_\beta(f, h) \le \langle (G_\beta p)_S, G_{\beta, SS}^{-1} (G_\beta p)_S \rangle$. Writing $b_* := G_{\beta, SS}^{-1}(G_\beta p)_S$ (supported on $S$), if $b_* = 0$ the right-hand side is $0$, and if $b_* \ne 0$ it equals $G_\beta(b_*, p)^2 / G_\beta(b_*, b_*)$, proving (4.7). $\square$

### 4.2. Cube-boundary prediction and explicit subcritical growth

For a dyadic integer $R = 2^K$ ($K \ge 0$), put $d_1 := X_1$, $d_{2^j} := X_{2^j} - X_{2^{j-1}} \ge 0$ for $j \ge 1$, and
$$
\Sigma_R := \sum_{j=0}^K \frac{d_{2^j}}{2^j} \ge X_1 \ge 1.
$$

**Proposition 4.3 (Explicit cube-boundary prediction bound; after [Shm26, proof of Thm. 16]).** *Let $\beta \in [1/6, \beta_c)$ and set $C_P := 6 \times 10^{18}$. For every dyadic integer $R = 2^K$ ($K \ge 0$),*
$$
g(16 R) \le \frac{C_P R^2 g(R)^2}{\Sigma_R}. \tag{4.8}
$$

*Proof.* Define the 1D tent function $q_R(n) := R^{-2}(R - |n|)_+$ for $n \in \mathbb{Z}$. Then $q_R \ge 0$, $\operatorname{supp} q_R = \{|n| \le R - 1\}$, and $\sum_{n \in \mathbb{Z}} q_R(n) = R^{-2}(R + 2\sum_{j=1}^{R-1} j) = 1$. Its shifted differences $q_R(n \pm 1) - q_R(n)$ are supported in $[-R, R]$, take values $\pm R^{-2}$ on $2R$ sites, and have $\ell^1$-norm $2/R$; its second difference $q_R(n+1) + q_R(n-1) - 2 q_R(n)$ equals $R^{-2}$ at $n = \pm R$, $-2 R^{-2}$ at $n = 0$, and $0$ elsewhere, so it is supported in $[-R, R]$ with $\ell^1$-norm $4/R^2$.

Set $f(x) := \prod_{i=1}^3 q_R(x_i)$, $h(x) := f(x - 8 R e_1)$, and $S := \{x \in \mathbb{Z}^3 : |x| = 4R\}$. Then $f, h \ge 0$, $\|f\|_1 = \|h\|_1 = 1$, $\operatorname{supp} f \subset \Lambda_{R-1}$, and $\operatorname{supp} h \subset 8 R e_1 + \Lambda_{R-1} \subset \{x_1 \ge 7R + 1\}$. Since $|x|$ changes by at most $1$ along each edge, $S$ separates $\operatorname{supp} f$ from $\operatorname{supp} h$ and is disjoint from both. For $x \in \operatorname{supp} f$ and $y \in \operatorname{supp} h$, $\|x - y\|_1 \le \|x\|_1 + \|y - 8Re_1\|_1 + 8R \le 6(R - 1) + 8R < 16 R$, so [ADC21, Proposition 5.1] gives $G_\beta(x, y) \ge g(16 R)$ and thus $G_\beta(f, h) \ge g(16 R)$.

Put $\psi := G_\beta * (f + h)$, and fix an integer $s$ with $1 \le s \le R$. Define $\phi_0(u) := (1 - u^2)_+^2$ ($u \in \mathbb{R}$). Then $\phi_0 \in C^1(\mathbb{R})$, $0 \le \phi_0 \le 1$, $\phi_0(0) = 1$, $\phi_0'(0) = \phi_0(\pm 1) = \phi_0'(\pm 1) = 0$. On $(-1, 1)$, $\phi_0'(u) = -4u(1 - u^2)$ satisfies $|\phi_0'(u)|^2 = 8 (2u^2)(1-u^2)(1-u^2) \le 8 (2/3)^3 = 64/27 < 4$ by AM–GM, so $|\phi_0'| \le 2$; and $\phi_0''(u) = 12 u^2 - 4 \in [-4, 8]$, so $\phi_0'$ is $8$-Lipschitz on $\mathbb{R}$. Define even functions $\zeta_s, \gamma_s : \mathbb{R} \to [0, 1]$ by
$$
\zeta_s(t) := \begin{cases} 1, & |t| \le 4R, \\ \phi_0((|t| - 4R)/s), & 4R < |t| < 4R + s, \\ 0, & |t| \ge 4R + s, \end{cases}
\qquad
\gamma_s(t) := \begin{cases} 1, & |t| \le 4R - s, \\ 1 - \phi_0((4R - |t|)/s), & 4R - s < |t| < 4R, \\ 0, & |t| \ge 4R. \end{cases}
$$
Since $4R - s \ge 3R \ge 3 > 0$ and $\phi_0'(0) = \phi_0'(1) = 0$, both $\zeta_s$ and $\gamma_s$ belong to $C^1(\mathbb{R})$, satisfy $0 \le \gamma_s \le \zeta_s \le 1$, have $|\alpha'| \le 2/s$, and have $\alpha'$ $(8/s^2)$-Lipschitz on $\mathbb{R}$ ($\alpha \in \{\zeta_s, \gamma_s\}$). Hence for every $n \in \mathbb{Z}$, $|\alpha(n \pm 1) - \alpha(n)| \le 2/s$ and
$$
|\alpha(n + 1) + \alpha(n - 1) - 2\alpha(n)| = \left|\int_0^1 \big(\alpha'(n + u) - \alpha'(n - u)\big)\,du\right| \le \int_0^1 \frac{8}{s^2} (2u)\,du = \frac{8}{s^2}.
$$
Set $\theta_s(x) := \prod_{i=1}^3 \zeta_s(x_i) - \prod_{i=1}^3 \gamma_s(x_i)$ for $x \in \mathbb{Z}^3$. Then $0 \le \theta_s \le 1$, $\theta_s(x) = 1$ for all $x \in S$ (since $\prod \zeta_s(x_i) = 1$ and at least one $\gamma_s(x_i) = 0$), and $\theta_s(x) = 0$ whenever $|x| \le 4R - s$ or $|x| \ge 4R + s$. Because the two factors in coordinates $j \ne i$ lie in $[0, 1]$ and do not depend on $x_i$, we have $|\theta_s(x \pm e_i) - \theta_s(x)| \le 4/s$ and $|\Delta_i \theta_s(x)| \le 16/s^2$, where $(\Delta_i u)(x) := u(x + e_i) + u(x - e_i) - 2 u(x)$.

Moreover, $(1 - s^2 \Delta)(\theta_s \psi)$ vanishes outside $\mathcal{A}_s := \{x \in \mathbb{Z}^3 : 4R - s \le |x| \le 4R + s\}$. Since $2s + 1 \le 3s$ and $s \le R$,
$$
|\mathcal{A}_s| = (8R + 2s + 1)^3 - (8R - 2s - 1)^3 = 6(8R)^2(2s + 1) + 2(2s + 1)^3 \le (6 \cdot 64 \cdot 3 + 2 \cdot 27) R^2 s = 1206 R^2 s.
$$
For every $x \in \mathcal{A}_s$, we have $3R \le |x| \le 5R$, so $|x - z| \ge 2R \ge R$ for every $z \in \Lambda_R$ and $|x - z| \ge z_1 - x_1 \ge 7R - 5R = 2R \ge R$ for every $z \in 8Re_1 + \Lambda_R$; thus $G_\beta(x - z) \le g(R)$ on both cubes. Moving discrete differences onto $f + h$ (whose first and second differences are supported in $\Lambda_R \cup (8Re_1 + \Lambda_R)$, with $\|f(\cdot \pm e_i) - f\|_1 = 2/R$ and $\|\Delta_i f\|_1 = 4/R^2$, and likewise for $h$) yields, for every $x \in \mathcal{A}_s$,
$$
|\psi(x)| \le 2 g(R), \qquad |\psi(x \pm e_i) - \psi(x)| \le \frac{4}{R} g(R) \le \frac{4}{s} g(R), \qquad |\Delta_i \psi(x)| \le \frac{8}{R^2} g(R) \le \frac{8}{s^2} g(R).
$$
By the exact discrete Leibniz identity
$$
\Delta_i(uv)(x) = (\Delta_i u)(x) v(x) + u(x)(\Delta_i v)(x) + \sum_{\pm} \big(u(x \pm e_i) - u(x)\big)\big(v(x \pm e_i) - v(x)\big),
$$
we get $|\Delta_i(\theta_s \psi)(x)| \le (16 \cdot 2 + 1 \cdot 8 + 2 \cdot 4 \cdot 4) s^{-2} g(R) = 72 s^{-2} g(R)$ for each $i \in \{1, 2, 3\}$, and hence $|(1 - s^2 \Delta)(\theta_s \psi)(x)| \le (2 + 3 \cdot 72) g(R) = 218 g(R)$. Summing squares over $\mathcal{A}_s$ gives
$$
\|(1 - s^2 \Delta)(\theta_s \psi)\|_2^2 \le 1206 \cdot 218^2 R^2 s g(R)^2 < 6 \times 10^7 R^2 s g(R)^2.
$$

Now let $b \ne 0$ be supported on $S$. Since $\theta_s \equiv 1$ on $S$, $G_\beta(b, f + h) = \langle b, \theta_s \psi \rangle_{\ell^2}$. Using Plancherel, $\widehat{(1 - s^2 \Delta)(\theta_s \psi)}(k) = (1 + s^2 E(k))\widehat{\theta_s \psi}(k)$, and Cauchy–Schwarz,
$$
G_\beta(b, f + h)^2 \le 6 \times 10^7 R^2 s g(R)^2 \int_{[-\pi, \pi]^3} |\widehat{b}(k)|^2 (1 + s^2 E(k))^{-2} \frac{dk}{(2\pi)^3}. \tag{4.9}
$$
We claim that for every $k \in [-\pi, \pi]^3$,
$$
\sum_{j=0}^K d_{2^j} (1 + 4^j E(k))^{-2} \le 2 \times 10^{11} \widehat{G}_\beta(k). \tag{4.10}
$$
Indeed:
- If $k = 0$, the left-hand side is $X_R \le \chi(\beta) = \widehat{G}_\beta(0)$.
- If $0 < |k|_\infty \le 1$, set $m := \lfloor 1/|k|_\infty \rfloor \ge 1$, so $\frac{1}{2m} \le \frac{1}{m+1} < |k|_\infty \le \frac{1}{m}$. By Jordan's inequality, $E(k) \ge 4\sin^2(|k|_\infty/2) \ge \frac{4}{\pi^2} |k|_\infty^2 \ge \frac{1}{\pi^2 m^2}$. The terms with $2^j \le m$ telescope to at most $X_m$. For $2^j > m$, Proposition 3.5(2) gives $d_{2^j} \le X_{2^j} \le 8000 (2^j / m)^2 X_m$, while $(1 + 4^j E(k))^{-2} \le \pi^4 m^4 / 2^{4j}$. Letting $j_0$ be the smallest index with $2^{j_0} > m$, we have $\sum_{j \ge j_0} (m/2^j)^2 < \sum_{\ell=0}^\infty 4^{-\ell} = 4/3$. Thus the sum is at most $(1 + \frac{4}{3} \cdot 8000 \pi^4) X_m < 1.1 \times 10^6 X_m \le 1.1 \times 10^6 \cdot 150000\,\widehat{G}_\beta(k) < 2 \times 10^{11} \widehat{G}_\beta(k)$ by Proposition 3.5(3).
- If $|k|_\infty > 1$, then $E(k) \ge \frac{4}{\pi^2} |k|_\infty^2 > \frac{4}{\pi^2}$, so $(1 + 4^j E(k))^{-2} \le \frac{\pi^4}{16 \cdot 2^{4j}}$, and $d_{2^j} \le X_{2^j} \le 8000 \cdot 2^{2j} X_1 \le 8000 \cdot 27 \cdot 2^{2j}$. Summing $2^{-2j}$ gives $4/3$, and using $1 < 204 \widehat{G}_\beta(k)$ (Lemma 3.1(2)) bounds the sum by $8000 \cdot 27 \cdot \frac{\pi^4}{16} \cdot \frac{4}{3} \cdot 204\,\widehat{G}_\beta(k) < 2 \times 10^{11} \widehat{G}_\beta(k)$.

Multiply (4.9) (at $s = 2^j$) by $d_{2^j} / 2^j$, sum over $j = 0, \dots, K$, and apply (4.10) and Plancherel to obtain $\Sigma_R G_\beta(b, f + h)^2 \le 12 \times 10^{18} R^2 g(R)^2 G_\beta(b, b)$. Combining with Corollary 4.2 and $G_\beta(f, h) \ge g(16 R)$ yields (4.8) with $C_P = 6 \times 10^{18}$. $\square$

**Corollary 4.4 (Explicit subcritical growth and two-point floor).** *Let $\beta \in [1/6, \beta_c)$, and set $C_{\mathrm{lin}} := 2 \times 10^{23}$ and $c_A := 10^{-28}$. Let $R$ be a dyadic integer satisfying $X_R \le 10^{-5} \chi(\beta)$. Then:*
1. *$R^2 g(R) > 10^{-23} \Sigma_R$; in particular, $g(R) \ge 10^{-23} X_R / R^3$.*
2. *For every dyadic integer $r$ with $1 \le r \le R$, $X_r / X_R \le 10^{23} r / R$. For every real $r$ with $1 \le r \le R$, $X_r / X_R \le C_{\mathrm{lin}} r / R$. In particular, if $R \ge 720 C_{\mathrm{lin}}$, then $X_R \ge 720$.*
3. *If $s$ is a dyadic integer with $X_{32 s} \le 10^{-5} \chi(\beta)$, then $g(32 s) \ge c_A X_s / s^3$.*

*Proof.* (1) Set $R_k := 16^k R$ (dyadic for all $k \ge 0$) and $u_k := C_P R_k^2 g(R_k) / \Sigma_R$. Since $\Sigma_{R_k} \ge \Sigma_R$, Proposition 4.3 gives
$$
u_{k+1} = \frac{256 C_P R_k^2 g(16 R_k)}{\Sigma_R} \le \frac{256 C_P^2 R_k^4 g(R_k)^2}{\Sigma_R \Sigma_{R_k}} \le 256 u_k^2.
$$
Suppose for contradiction that $u_0 \le 1/4096$, so $256 u_0 \le 1/16$. By induction on $k$, $256 u_k \le (256 u_0)^{2^k}$, hence $u_k \le u_0 (256 u_0)^{2^k - 1} \le u_0 16^{-(2^k - 1)}$. Therefore $R_k^3 g(R_k) = 16^k R \cdot R_k^2 g(R_k) \le R^3 g(R) 16^{k - (2^k - 1)}$. For $k \ge 2$, $2^k \ge 2k$ implies $2^k - 1 - k \ge k - 1$, so $\sum_{k=0}^\infty 16^{k - (2^k - 1)} \le 1 + 1 + \sum_{k=2}^\infty 16^{-(k-1)} = 2 + \frac{1}{15} < 3$. Since every $x \in \Lambda_{16 R_k} \setminus \Lambda_{R_k}$ has $G_\beta(x) \le g(R_k)$ and $|\Lambda_{16 R_k}| = (32 R_k + 1)^3 \le 33^3 R_k^3$, Lemma 3.1(1) gives
$$
\chi(\beta) = X_R + \sum_{k=0}^\infty (X_{16 R_k} - X_{R_k}) \le X_R + 33^3 \sum_{k=0}^\infty R_k^3 g(R_k) \le \left(1 + 33^3 \cdot 3 \cdot \frac{3}{4}\right) X_R < 10^5 X_R,
$$
contradicting $X_R \le 10^{-5} \chi(\beta)$. Thus $u_0 > 1/4096$, and since $4096 C_P < 10^{23}$, $R^2 g(R) > 10^{-23} \Sigma_R$.

(2) For any dyadic $r = 2^m \le R$, $\Sigma_R \ge \sum_{j=0}^m d_{2^j} / 2^j \ge 2^{-m} \sum_{j=0}^m d_{2^j} = X_r / r$. Taking $r = R$ gives $g(R) \ge 10^{-23} X_R / R^3$, completing (1). For general dyadic $r \le R$, combining with Lemma 3.1(1) gives
$$
\frac{X_r}{r} \le \Sigma_R < 10^{23} R^2 g(R) \le \frac{3}{4} \cdot 10^{23} \frac{X_R}{R} < 10^{23} \frac{X_R}{R}.
$$
For real $r \in [1, R]$, let $r'$ be the smallest dyadic integer with $r' \ge r$. Since $R$ is dyadic, $r \le r' \le R$ and $r' < 2r$, so $X_r \le X_{r'} \le \frac{3}{4} \cdot 10^{23} \frac{r'}{R} X_R \le \frac{3}{2} \cdot 10^{23} \frac{r}{R} X_R \le C_{\mathrm{lin}} \frac{r}{R} X_R$. Taking $r = 1$ gives $X_R \ge R X_1 / C_{\mathrm{lin}} \ge R / C_{\mathrm{lin}} \ge 720$ when $R \ge 720 C_{\mathrm{lin}}$.

(3) Applying (1) to the dyadic integer $R = 32 s$ and using $X_{32 s} \ge X_s$ and $32^3 = 32768 < 10^5$ gives $g(32 s) \ge 10^{-23} X_{32 s} / (32 s)^3 \ge 10^{-28} X_s / s^3$. $\square$

---

## 5. Four-current inequality and transport of two arguments

This section reproduces in full the four-current combinatorial inequality and two-site transport bound of [Hua26, Section 3] (recording the exact prefactor $1/4$ in Proposition 5.1).

Fix a finite vertex set $V$ and a labelled multigraph $\mathcal{M}$ on $V$ (with no self-loops; parallel edges are distinguished) whose set of odd-degree vertices consists of four distinct marks $x_1, x_2, x_3, x_4 \in V$. Consider all $4$-colourings of the labelled edges of $\mathcal{M}$ by colours $\{1, 2, 3, 4\}$; write $n^{(c)}$ for the edge-multiplicity current of colour $c$.
- Let $L$ be the number of $4$-colourings with $\partial n^{(1)} = \{x_1, x_2, x_3, x_4\}$ and $\partial n^{(2)} = \partial n^{(3)} = \partial n^{(4)} = \emptyset$.
- There are three pairings $\pi$ of $\{x_1, x_2, x_3, x_4\}$ into two unordered pairs: $12\mid 34$, $13\mid 24$, and $14\mid 23$. For each pairing $\pi = \{P_1, P_2\}$ with $x_1 \in P_1$, let $R_\pi$ be the number of $4$-colourings with $\partial n^{(1)} = P_1$, $\partial n^{(2)} = P_2$, and $\partial n^{(3)} = \partial n^{(4)} = \emptyset$.
- Let $T_\pi$ be the number of those $R_\pi$ colourings in which $x_1, x_2, x_3, x_4$ all lie in a single connected component of $(V, \{e : n^{(1)}_e + n^{(2)}_e > 0\})$.

**Proposition 5.1 (Four-colour pairing inequality; [Hua26, Prop. 3.1]).** *The meeting count $T_\pi$ takes a common value $T$ for all three pairings $\pi$, with $R_\pi \ge T$ and $L = \sum_\pi R_\pi - 2 T$. Moreover,*
$$
L^2 \le \sum_\pi R_\pi^2, \qquad \sum_{\pi < \rho} (R_\pi - T)(R_\rho - T) \le T^2, \tag{5.1}
$$
*where the second sum runs over the three unordered pairs of distinct pairings. In particular, for any two distinct pairings $\pi \ne \pi'$,*
$$
R_\pi R_{\pi'} \le T (R_\pi + R_{\pi'}). \tag{5.2}
$$

*Proof.* First fix the disjoint subsets of labelled edges assigned to colours $3$ and $4$, each having empty boundary, and let $\mathcal{M}'$ be the remaining labelled multigraph (so $\partial \mathcal{M}' = \{x_1, x_2, x_3, x_4\}$). Let $N_0(\mathcal{M}')$ be the number of splits of $\mathcal{M}'$ into colours $1, 2$ with $\partial n^{(1)} = \{x_1, x_2, x_3, x_4\}$ and $\partial n^{(2)} = \emptyset$. By Lemma 2.1(1), if $x_1, x_2, x_3, x_4$ lie in a single component of $\mathcal{M}'$, then all three pairing splits $(P_1, P_2)$ are feasible and each has count $N_0(\mathcal{M}')$; otherwise they split into two pairs in distinct components, so only that single pairing split is feasible (with count $N_0(\mathcal{M}')$) and the other two have count $0$. Summing over all valid choices of colours $3$ and $4$ shows that $T_\pi = T$ is independent of $\pi$, $R_\pi \ge T$, and $\sum_\pi R_\pi = 3 T + (L - T) = L + 2 T$, i.e., $L = \sum_\pi R_\pi - 2 T$.

To prove $L^2 \le \sum_\pi R_\pi^2$, relabel the four colours by $\mathbb{F} := \mathbb{F}_2^2$. For $p = (p_1, p_2) \in \mathbb{F}$, define $q(p) := p_1 p_2 \in \mathbb{F}_2$, $J_0 p := (p_2, p_1) \in \mathbb{F}$, and $u \cdot p := u_1 p_1 + u_2 p_2 \in \mathbb{F}_2$. In $\mathbb{F}_2$, we have $J_0^2 = I$, $q(J_0 p) = q(p)$, $(J_0 u) \cdot p = u \cdot (J_0 p)$, and
$$
q(p + h) = q(p) + q(h) + (J_0 h) \cdot p \qquad (p, h \in \mathbb{F}).
$$
Define the $4 \times 4$ real matrix $O_{i, p} := \frac{1}{2} (-1)^{q(i) + i \cdot p}$ ($i, p \in \mathbb{F}$). Since $\sum_{i \in \mathbb{F}} O_{i, p} O_{i, p'} = \frac{1}{4} \sum_{i \in \mathbb{F}} (-1)^{i \cdot (p + p')} = \delta_{p, p'}$, $O$ is orthogonal (so also $\sum_{p \in \mathbb{F}} O_{i, p} O_{j, p} = \delta_{i, j}$).

At each vertex $x \in V$, take eight independent uniform random signs $s_p(x), t_p(x) \in \{\pm 1\}$ ($p \in \mathbb{F}$), independently across $x \in V$, and define sixteen random variables
$$
\phi_{h, i}(x) := \sum_{p \in \mathbb{F}} O_{i, p}\, s_p(x)\, t_{p + h}(x) = \frac{1}{2} (-1)^{q(i)} \sum_{p \in \mathbb{F}} (-1)^{i \cdot p} s_p(x)\, t_{p + h}(x) \qquad (h, i \in \mathbb{F}).
$$
We verify that at a single vertex (dropping $x$), every monomial $\prod_{r=1}^m \phi_{h_r, i_r}$ ($m \ge 0$) has nonnegative expectation. Every function $\mathbb{F} \to \mathbb{F}_2$ is uniquely written as $p \mapsto a q(p) + u \cdot p + c$ with $(a, u, c) \in \mathbb{F}_2 \times \mathbb{F} \times \mathbb{F}_2$ (indeed $c$ is the value at $(0,0)$, $u_1, u_2$ are fixed by $(1,0), (0,1)$, and $a$ by $(1,1)$). Thus $s_p = (-1)^{a q(p) + u \cdot p + c}$ and $t_p = (-1)^{b q(p) + v \cdot p + d}$ with $(a, u, c, b, v, d)$ independent and uniform. Set $\lambda := u + v \in \mathbb{F}$. Using $q(p + h) = q(p) + q(h) + (J_0 h) \cdot p$,
$$
\phi_{h, i} = \frac{1}{2} (-1)^{q(i) + b q(h) + v \cdot h + c + d} \sum_{p \in \mathbb{F}} (-1)^{(a + b) q(p) + (i + \lambda + b J_0 h) \cdot p}.
$$
- *Case $a = b$:* Here $a + b = 0$ in $\mathbb{F}_2$, so the sum equals $4\,\mathbf{1}_{i = \lambda + b J_0 h}$. When $i = \lambda + b J_0 h$, using $b^2 = b$ gives $q(i) = q(\lambda) + b q(h) + b \lambda \cdot h$, so $b q(h)$ cancels and $\phi_{h, i} = 2 (-1)^{(v + b\lambda)\cdot h + c + d + q(\lambda)}$. Conditionally on $(a, b, \lambda)$ with $a = b$, the pair $(v + b\lambda, c + d + q(\lambda))$ is uniform on $\mathbb{F} \times \mathbb{F}_2$ (as $v$ and $c + d$ are independent and uniform given $a, b, \lambda$). Hence $\prod_{r=1}^m \phi_{h_r, i_r}$ is either identically $0$ (if some $i_r \ne \lambda + b J_0 h_r$) or $2^m (-1)^{(v + b\lambda)\cdot \sum_r h_r + (c + d + q(\lambda))(m \bmod 2)}$, whose conditional expectation is $2^m$ or $0$.
- *Case $a \ne b$:* Here $a + b = 1$. For any $z = (z_1, z_2) \in \mathbb{F}$, $\frac{1}{2}\sum_{p \in \mathbb{F}} (-1)^{p_1 p_2 + z_1 p_1 + z_2 p_2} = \frac{1}{2}[(1 + (-1)^{z_2}) + (-1)^{z_1}(1 - (-1)^{z_2})] = (-1)^{z_1 z_2} = (-1)^{q(z)}$. With $z = i + (\lambda + b J_0 h)$, we have $q(z) = q(i) + q(\lambda) + b q(h) + b \lambda \cdot h + (J_0 \lambda) \cdot i + b (i \cdot h)$, so $q(i)$ and $b q(h)$ cancel and
  $$
  \phi_{h, i} = (-1)^{(J_0 \lambda)\cdot i + (v + b\lambda)\cdot h + (c + d + q(\lambda)) + b (i \cdot h)}.
  $$
  Conditionally on $\{a \ne b\}$, the bit $b$ is uniform (with $a = b + 1$); given $b$, $(u, v) \mapsto (\alpha_1, \alpha_2) := (J_0(u+v), v + b(u+v))$ is a bijection of $\mathbb{F}^2$ (inverse: $\lambda = J_0 \alpha_1$, $v = \alpha_2 + b\lambda$, $u = \lambda + v$); and given $(b, u, v)$, $\gamma := c + d + q(\lambda)$ is uniform on $\mathbb{F}_2$. Thus $(\alpha_1, \alpha_2, \gamma, b)$ is uniform on $\mathbb{F} \times \mathbb{F} \times \mathbb{F}_2 \times \mathbb{F}_2$, so the conditional expectation of $\prod_{r=1}^m \phi_{h_r, i_r}$ is $1$ (if $\sum_r i_r = 0$, $\sum_r h_r = 0$, $m$ is even, and $\sum_r i_r \cdot h_r = 0$ in $\mathbb{F}_2$) and $0$ otherwise.

(All $256 \times 16 = 4096$ entries and both conditional-uniformity statements are also verified exhaustively in `verify.py`.) Hence $\mathbb{E}[\prod_{r=1}^m \phi_{h_r, i_r}] \ge 0$ for every monomial.

Now index the four distinct marks as $(x_i)_{i \in \mathbb{F}}$, and consider
$$
\mathcal{I} := \mathbb{E}\!\left[ \left(\prod_{i \in \mathbb{F}} \phi_{0, i}(x_i)\right) \prod_{e = \{x, y\} \in E(\mathcal{M})} \left(\sum_{h, i \in \mathbb{F}} \phi_{h, i}(x) \phi_{h, i}(y)\right) \right].
$$
Expanding the product over edges and using independence across vertices, every term is a product of single-site monomial expectations in $\phi$, so $\mathcal{I} \ge 0$. On the other hand, by orthogonality of $O$, for each edge $e = \{x, y\}$,
$$
\sum_{h, i \in \mathbb{F}} \phi_{h, i}(x) \phi_{h, i}(y) = \sum_{h, p \in \mathbb{F}} s_p(x) s_p(y) t_{p+h}(x) t_{p+h}(y) = \left(\sum_{p \in \mathbb{F}} s_p(x) s_p(y)\right)\left(\sum_{p' \in \mathbb{F}} t_{p'}(x) t_{p'}(y)\right).
$$
Expanding $\prod_{i \in \mathbb{F}} \phi_{0, i}(x_i) = \sum_{(p_i) \in \mathbb{F}^{\mathbb{F}}} (\prod_{i \in \mathbb{F}} O_{i, p_i}) \prod_{i \in \mathbb{F}} s_{p_i}(x_i) t_{p_i}(x_i)$ and averaging independently over $s$ and $t$, a tuple $(p_i)_{i \in \mathbb{F}}$ assigns each $x_i$ to colour $p_i$ in *both* copies; the $s$-average counts $4$-colourings of $\mathcal{M}$ in which each colour $p \in \mathbb{F}$ has source set $\{x_i : p_i = p\}$, and the $t$-average gives the exact same count. By the handshaking lemma, this count vanishes unless every colour appears an even number of times in $(p_i)_{i \in \mathbb{F}}$. Thus only two patterns survive:
- All four $p_i$ equal a common $p \in \mathbb{F}$: the squared count is $L^2$ (by colour symmetry), and the coefficient is $\sum_{p \in \mathbb{F}} \prod_{i \in \mathbb{F}} O_{i, p} = \frac{1}{16} \sum_{p \in \mathbb{F}} (-1)^{\sum_i q(i) + (\sum_i i)\cdot p} = \frac{4}{16}(-1)^1 = -\frac{1}{4}$ (since $q(1, 1) = 1$, the other three $q(i)$ vanish, and $\sum_{i \in \mathbb{F}} i = (0, 0)$).
- For a pairing $\pi = \{\{i, j\}, \{k, l\}\}$ of $\mathbb{F}$, $p_i = p_j = p$ and $p_k = p_l = p'$ with $p \ne p'$: the squared count is $R_\pi^2$, and by row orthogonality of $O$ the coefficient is
  $$
  \sum_{p \ne p'} O_{i, p} O_{j, p} O_{k, p'} O_{l, p'} = \left(\sum_p O_{i, p} O_{j, p}\right)\left(\sum_{p'} O_{k, p'} O_{l, p'}\right) - \sum_p O_{i, p} O_{j, p} O_{k, p} O_{l, p} = 0 - \left(-\frac{1}{4}\right) = \frac{1}{4}.
  $$
Therefore $0 \le \mathcal{I} = \frac{1}{4}(\sum_\pi R_\pi^2 - L^2)$, proving $L^2 \le \sum_\pi R_\pi^2$.

Writing $R_\pi = T + B_\pi$ with $B_\pi \ge 0$, we have $L = T + \sum_\pi B_\pi$, so
$$
0 \ge L^2 - \sum_\pi R_\pi^2 = \left(T^2 + 2T \sum_\pi B_\pi + \sum_\pi B_\pi^2 + 2 \sum_{\pi < \rho} B_\pi B_\rho\right) - \left(3 T^2 + 2T \sum_\pi B_\pi + \sum_\pi B_\pi^2\right) = 2\left(\sum_{\pi < \rho} B_\pi B_\rho - T^2\right),
$$
giving the second inequality in (5.1). Since $B_\pi \ge 0$, for any $\pi \ne \pi'$ we get $(R_\pi - T)(R_{\pi'} - T) = B_\pi B_{\pi'} \le T^2$, which expands to (5.2). $\square$

**Proposition 5.2 (Two-site transport inequality; [Hua26, Prop. 3.2]).** *Let $(G, J)$ be either $(G_D, J_D)$ on a finite simple zero-field ferromagnetic graph $D = (V_D, E_D)$, or $(G_\beta, J_\beta)$ on $\mathbb{Z}^3$ for any $\beta \ge 0$. Let $A_1, A_2, A_3, A_4$ be nonnegative finitely supported functions on the vertex set, set $a_i(u) := \sum_x A_i(x) G(x, u)$ and $H_{ij}(u, w) := a_i(u) a_j(w) + a_i(w) a_j(u)$. Then for every nonnegative finitely supported kernel $b(u, v)$ (not necessarily symmetric),*
$$
\left(\sum_{u, v} b(u, v)\, a_1(u)\, a_4(v)\, J(A_2, u, A_3, v)\right)^2 \le J(A_1, A_2, A_3, A_4) \sum_{ij \mid kl} \sum_{u, v, w, z} b(u, v)\, b(w, z)\, G(u, w)\, G(v, z)\, H_{ij}(u, w)\, H_{kl}(v, z), \tag{5.3}
$$
*where the outer sum runs only over the two pairings $(i, j, k, l) \in \{(1, 2, 3, 4),\, (1, 3, 2, 4)\}$.*

*Proof.* First work on a finite simple graph $D = (V_D, E_D)$ with $A_r = \mathbf{1}_{\{x_r\}}$ for four distinct vertices $x_1, x_2, x_3, x_4 \in V_D$. Fix a total current $M$ with $\partial M = \{x_1, x_2, x_3, x_4\}$ and its labelled multigraph $\mathcal{M}$. Write $R_0 := R_{12 \mid 34}$, $R_1 := R_{13 \mid 24}$, and $T$ for the counts of Proposition 5.1. For any $u, v \in V_D$ (coincidences among $u, v, x_1, \dots, x_4$ allowed), let $C_{uv}(M)$ count $4$-colourings of $\mathcal{M}$ with source sets $(x_1 u, x_2 u, x_3 v, x_4 v)$ (recall juxtaposition means symmetric difference) such that $u$ and $v$ lie in the same connected component of $n^{(2)} + n^{(3)}$.

Given any such colouring, fix a deterministic simple path (depending only on the set of labelled edges of colours $2$ and $3$ together; empty if $u = v$) joining $u$ to $v$ in that union, and swap colours $2$ and $3$ along it. This is a bijection onto $4$-colourings with source sets $(x_1 u, x_2 v, x_3 u, x_4 v)$ and $u \leftrightarrow v$ in $n^{(2)} + n^{(3)}$ (since $(x_2 \triangle u) \triangle (u \triangle v) = x_2 \triangle v$ and $(x_3 \triangle v) \triangle (u \triangle v) = x_3 \triangle u$). Dropping the condition $u \leftrightarrow v$ and grouping colours as $\{1, 2\}$ and $\{3, 4\}$ before the swap, and as $\{1, 3\}$ and $\{2, 4\}$ after the swap: at fixed labelled-edge totals $\mathcal{M}_1, \mathcal{M}_2$ of the two groups (with $\partial \mathcal{M}_1 = \{x_1, x_2\}$, $\partial \mathcal{M}_2 = \{x_3, x_4\}$ in the first case), Lemma 2.1(1) shows that splitting $\mathcal{M}_1$ into $(x_1 u, x_2 u)$ is feasible if and only if $u$ lies in the component $C_1$ of $x_1, x_2$ in $\mathcal{M}_1$ (including when $u \in \{x_1, x_2\}$), in which case its count equals the count of $(x_1 x_2, \emptyset)$ splits; and similarly for $\mathcal{M}_2$ with $v \in C_2$ (the component of $x_3, x_4$). Re-indexing the two vacuum colours as $3, 4$ and the two source colours as $1, 2$, let $\Omega_0$ (resp. $\Omega_1$) be the set of $R_0$ (resp. $R_1$) colourings of $\mathcal{M}$, and on each $\omega \in \Omega_j$ let $C_1(\omega)$ be the component of $x_1$ in $n^{(1)} + n^{(3)}$, $C_2(\omega)$ the component of $x_4$ in $n^{(2)} + n^{(4)}$, and $Z(\omega) := \sum_{u \in C_1(\omega),\, v \in C_2(\omega)} b(u, v) \ge 0$. Multiplying by $b(u, v) \ge 0$ and summing over $u, v$ yields
$$
S_M := \sum_{u, v \in V_D} b(u, v) C_{uv}(M) \le \sum_{\omega \in \Omega_j} Z(\omega) \qquad (j = 0, 1).
$$
We claim $S_M^2 \le T \sum_{j=0, 1} \sum_{\omega \in \Omega_j} Z(\omega)^2$. If $R_0 = 0$ or $R_1 = 0$, then $S_M = 0$ and the claim holds; if $R_0 > 0$ and $R_1 > 0$, then (5.2) implies $T > 0$ and $\frac{1}{T} \le \frac{1}{R_0} + \frac{1}{R_1}$, while Cauchy–Schwarz gives $S_M^2 / R_j \le \sum_{\omega \in \Omega_j} Z(\omega)^2$ for $j = 0, 1$, so adding yields the claim.

Take square roots, multiply by $c_M^{(4)}$ from (2.2), sum over all $M$ with $\partial M = \{x_1, x_2, x_3, x_4\}$, and apply Cauchy–Schwarz:
$$
\left(\sum_M c_M^{(4)} S_M\right)^2 \le \left(\sum_M c_M^{(4)} T\right) \left(\sum_{j=0, 1} \sum_M c_M^{(4)} \sum_{\omega \in \Omega_j} Z(\omega)^2\right).
$$
By (2.3) and (2.6):
- $\sum_M c_M^{(4)} T = G(x_1, x_2) G(x_3, x_4) \mathbb{P}_D^{x_1 x_2, x_3 x_4}(x_1, x_2, x_3, x_4 \text{ in one component}) \cdot 1 \cdot 1 = J(x_1, x_2, x_3, x_4)$ (colours $3, 4$ sum to $\widetilde{Z}_D^2$).
- In $C_{uv}(M)$, colours $1$ and $4$ are independent with sources $x_1 u$ and $x_4 v$, and in $(n^{(2)}, n^{(3)})$ we already have $x_2 \leftrightarrow u$ and $x_3 \leftrightarrow v$, so $u \leftrightarrow v$ in $n^{(2)} + n^{(3)}$ holds if and only if $x_2, u, x_3, v$ lie in one component. Thus $\sum_M c_M^{(4)} C_{uv}(M) = G(x_1, u) G(x_4, v) J(x_2, u, x_3, v)$.
- For $j = 0$ (pairing $12 \mid 34$), $(n^{(1)}, n^{(3)})$ and $(n^{(2)}, n^{(4)})$ are independent pairs with sources $(x_1 x_2, 0)$ and $(x_3 x_4, 0)$. Expanding $Z(\omega)^2 = \sum_{u, v, w, z} b(u, v) b(w, z) \mathbf{1}_{u, w \in C_1} \mathbf{1}_{v, z \in C_2}$ and applying (2.8) (dropping the subtracted squared loss) to each pair gives
  $$
  \sum_M c_M^{(4)} \sum_{\omega \in \Omega_0} Z(\omega)^2 \le \sum_{u, v, w, z} b(u, v) b(w, z) G(u, w) G(v, z) H_{12}(u, w) H_{34}(v, z),
  $$
  and symmetrically for $j = 1$ with $H_{13}(u, w) H_{24}(v, z)$. This proves (5.3) for distinct $x_1, x_2, x_3, x_4$.

For possibly coincident vertices $x_1, x_2, x_3, x_4 \in V_D$, adjoin four distinct new leaf vertices $y_1, y_2, y_3, y_4 \notin V_D$ with edges $\{y_r, x_r\}$ of coupling $1$ ($r = 1, 2, 3, 4$), keeping $b$ supported on $V_D \times V_D$. Summing out $\sigma_{y_r}$ multiplies every $\sigma_{V_D}$-weight by $2\cosh 1$ (leaving the marginal law on $V_D$ unchanged), and conditionally on $\sigma_{V_D}$ the leaf spins are independent with mean $\tau \sigma_{x_r}$, where $\tau := \tanh 1 > 0$. Hence on the augmented graph $\widetilde{D}$, $G_{\widetilde{D}}(y_r, u) = \tau G_D(x_r, u)$ ($u \in V_D$), $J_{\widetilde{D}}(y_2, u, y_3, v) = \tau^2 J_D(x_2, u, x_3, v)$, and $J_{\widetilde{D}}(y_1, y_2, y_3, y_4) = \tau^4 J_D(x_1, x_2, x_3, x_4)$ (even when some $x_r$ coincide). Applying (5.3) to the distinct vertices $y_1, y_2, y_3, y_4$ produces a factor $\tau^8$ on both sides; dividing by $\tau^8 > 0$ gives (5.3) for arbitrary $(x_1, x_2, x_3, x_4) \in V_D^4$.

For general nonnegative finitely supported $A_1, A_2, A_3, A_4$, write $\mathcal{L}(x) \le \sqrt{J(x) \mathcal{E}(x)}$ for the square root of the pointwise inequality at $x = (x_1, x_2, x_3, x_4)$, multiply by $\alpha(x) := \prod_{r=1}^4 A_r(x_r) \ge 0$, sum over $x$, and apply Cauchy–Schwarz: $(\sum_x \alpha(x) \mathcal{L}(x))^2 \le (\sum_x \alpha(x) J(x))(\sum_x \alpha(x) \mathcal{E}(x))$. Since every term of $\mathcal{L}(x)$ and $\mathcal{E}(x)$ depends on each $x_r$ through a single factor, the sums over $x_1, x_2, x_3, x_4$ factor directly into (5.3). Finally, for $(G_\beta, J_\beta)$ on $\mathbb{Z}^3$, apply (5.3) on $\Lambda_n$ (for $n$ large enough to contain the finite supports of $A_1, \dots, A_4$ and $b$) and let $n \to \infty$. $\square$

---

## 6. Quantitative cut-and-restore comparison

### 6.1. Bond response of $G$ and $J$ and repeated-label cancellation

On a finite simple graph $D = (V_D, E_D)$ with couplings $K \in [0, \infty)^{E_D}$, for an edge $e = \{u_0, v_0\} \in E_D$, write $\sum_{(u, v) \in \vec{e}}$ for the sum over its two orientations $(u_0, v_0)$ and $(v_0, u_0)$. Under $\mathbb{P}_D^{ua, 0}$, let $C := C_{ua}$, $H := D[V_D \setminus C]$, $B := G_H$ (zero-extended to $V_D$), and $D_C := G_D - B$ (note $D_C \ge 0$ entrywise by Lemma 2.1(2), and $D_C(z, z) = \mathbf{1}_{z \in C}$). Write $M_e := \partial_{K_e} G_D$.

**Lemma 6.1 (Bond response, monotonicity, and repeated-label cancellation; [Hua26, Lemmas 8.1–8.3]).** *Let $D = (V_D, E_D)$ be a finite simple graph with $K \in [0, \infty)^{E_D}$, and let $e \in E_D$. Write $G = G_D$ and $J = J_D$. For all $a, z, w, b \in V_D$ (with arbitrary coincidences):*
$$
M_e(a, z) = \sum_{(u, v) \in \vec{e}} G(u, a)\,\mathbb{E}_D^{ua, 0}\big[B(v, z)\big] \ge 0, \tag{6.1}
$$
$$
\partial_{K_e} J(a, z, w, b) = \sum_{(u, v) \in \vec{e}} G(u, a)\,\mathbb{E}_D^{ua, 0}\!\left[ J_H(v, z, w, b) + B(v, z) D_C(w, b) + B(v, w) D_C(b, z) + B(v, b) D_C(z, w) \right] \ge 0, \tag{6.2}
$$
$$
\sum_{(u, v) \in \vec{e}} G(u, a)\,\mathbb{E}_D^{ua, 0}\!\left[ B(v, z) D_C(z, w) + B(v, w)\,\mathbf{1}_{z \in C} \right] = G(a, z)\, M_e(z, w). \tag{6.3}
$$
*Moreover, if $D$ is obtained from a finite subgraph of $\mathbb{Z}^3$ by taking couplings $K_e \in [0, \beta]$ and deleting vertices, then under zero extension $0 \le J_D(x_1, x_2, x_3, x_4) \le J_\beta(x_1, x_2, x_3, x_4)$ for all $x_1, x_2, x_3, x_4 \in \mathbb{Z}^3$.*

*Proof.* For $h' \in \mathbb{R}^{V_D}$, put $\Phi_D(h') := \langle \exp(\sum_{i \in V_D} h'_i \sigma_i) \rangle_{D, K, 0} > 0$, and for an induced subgraph $H = D[V_H]$ put $\Phi_H(h') := \langle \exp(\sum_{i \in V_H} h'_i \sigma_i) \rangle_{H, K, 0} > 0$ (with $\Phi_\emptyset := 1$) and $m_H(v; h') := \partial_{h'_v} \log \Phi_H(h')$ (which is identically $0$ if $v \notin V_H$).

First assume $h' \in [0, \infty)^{V_D}$, and adjoin a ghost vertex $\star \notin V_D$ to form $D_\star$ with couplings $K_{\{i, \star\}} = h'_i$. Summing over $\sigma_\star \in \{\pm 1\}$ gives $\widetilde{Z}_{D_\star} = 2^{-(|V_D|+1)} \cdot 2 Z_{D, K, h'} = \widetilde{Z}_D \Phi_D(h')$, and similarly $\widetilde{Z}_{H_\star} = \widetilde{Z}_H \Phi_H(h')$ for $H_\star := D_\star[V_H \cup \{\star\}]$. With $e = \{u_0, v_0\}$, spin-flip symmetry on $D_\star$ and (2.4) give
$$
\partial_{h'_a} \langle \sigma_{u_0} \sigma_{v_0} \rangle_{D, K, h'} = \langle \sigma_{u_0} \sigma_{v_0} \sigma_a \sigma_\star \rangle_{D_\star} - \langle \sigma_{u_0} \sigma_{v_0} \rangle_{D_\star} \langle \sigma_a \sigma_\star \rangle_{D_\star} = \sum_{(u, v) \in \vec{e}} \big[G_{D_\star}(u, a) G_{D_\star}(v, \star) - J_{D_\star}(u, a, v, \star)\big].
$$
By (2.6), $G_{D_\star}(u, a) G_{D_\star}(v, \star) - J_{D_\star}(u, a, v, \star)$ is $\widetilde{Z}_{D_\star}^{-2}$ times the weight of $(ua, v\star)$ current pairs on $D_\star$ in which $C_{ua}$ is disjoint from $C_{v\star}$ (equivalently, $C_{ua} = A$ for some $A \subset V_D$ with $\{u, a\} \subset A$ and $v \notin A$, since $\star \notin A$ as well). On $\{C_{ua} = A\}$, every edge of $D_\star$ between $A$ and $(V_D \setminus A) \cup \{\star\}$ (including all ghost edges incident to $A$) has count $0$ in both currents. With $H = D[V_D \setminus A]$ and $T_{ua}(A)$ as in (2.9) (independent of $h'$), the exterior on $H_\star$ carries one vacuum current (weight $\widetilde{Z}_{H_\star}$) and one $v\star$-current (weight $\widetilde{Z}_{H_\star} \langle \sigma_v \sigma_\star \rangle_{H_\star} = \widetilde{Z}_H \Phi_H(h') m_H(v; h')$). Using (2.9) and noting $m_H(v; h') = 0$ when $v \in A$, we obtain
$$
\partial_{h'_a} \langle \sigma_{u_0} \sigma_{v_0} \rangle_{D, K, h'} = \sum_{(u, v) \in \vec{e}} G(u, a)\,\mathbb{E}_D^{ua, 0}\!\left[ m_H(v; h') \left(\frac{\Phi_H(h')}{\Phi_D(h')}\right)^2 \right]. \tag{6.4}
$$
Both sides of (6.4) are real-analytic on all of $\mathbb{R}^{V_D}$ (the expectation is a finite sum over $A \subset V_D$, and $\Phi_D > 0$ everywhere) and coincide on $(0, \infty)^{V_D}$, so they coincide on all of $\mathbb{R}^{V_D}$.

At $h' = 0$, $m_H(v; \cdot)$ is odd, with $\partial_{h'_z} m_H(v; 0) = B(v, z)$ and $\partial_{h'_z}\partial_{h'_w}\partial_{h'_b} m_H(v; 0) = -2 J_H(v, z, w, b)$ (both vanish whenever any argument lies in $C$, matching zero extension, since $\Phi_H$ is independent of $h'|_C$). The factor $q_H(h') := (\Phi_H(h')/\Phi_D(h'))^2 = \exp(2\log \Phi_H(h') - 2\log \Phi_D(h'))$ is even with $q_H(0) = 1$ and $\partial_{h'_w}\partial_{h'_b} q_H(0) = 2(B(w, b) - G(w, b)) = -2 D_C(w, b)$ (again valid under zero extension, including $w = b \in C$). Since $\langle \sigma_{u_0} \sigma_{v_0} \rangle_{D, K, h'} = \partial_{K_e} \log Z_{D, K, h'}$, applying $\partial_{h'_z}|_{h'=0}$ to (6.4) gives (6.1), and applying $-\frac{1}{2} \partial_{h'_z}\partial_{h'_w}\partial_{h'_b}|_{h'=0}$ gives (6.2) (using the Leibniz rule on $m_H q_H$ and discarding odd-order derivatives of $q_H$ and even-order derivatives of $m_H$). Nonnegativity follows from Lemma 2.1(2) and (2.6).

For (6.3), substitute $(a, z, z, w)$ for $(a, z, w, b)$ in (6.2). Since $J(a, z, z, w) = G(a, z) G(z, w)$, the left-hand side is $M_e(a, z) G(z, w) + G(a, z) M_e(z, w)$. On the right-hand side, $J_H(v, z, z, w) = B(v, z) B(z, w)$ (also when a vertex lies in $C$), and the three $B D_C$ terms are $2 B(v, z) D_C(z, w) + B(v, w) D_C(z, z)$. Combining $B(v, z) B(z, w) + B(v, z) D_C(z, w) = B(v, z) G(z, w)$ and summing via (6.1) yields $M_e(a, z) G(z, w)$, which cancels against the left-hand side; substituting $D_C(z, z) = \mathbf{1}_{z \in C}$ gives (6.3).

Finally, the bound $0 \le J_D \le J_\beta$ follows from Proposition 2.6 (at $k = 2$, or directly by integrating (6.2)) when $\{x_1, x_2, x_3, x_4\} \subset V_D$, and holds trivially by zero extension and $J_\beta \ge 0$ otherwise. $\square$

### 6.2. Setup of the cube cut and the disconnection measure

Throughout Sections 6.2–6.5, fix $\beta \in [1/6, \beta_c)$ and a dyadic integer $r \ge 128$ satisfying $X_r \le 10^{-5} \chi(\beta)$. Set
$$
X := X_r, \qquad N := r^3, \qquad Q := \Lambda_r, \qquad V := \Lambda_{4r}, \qquad Y := \mathbf{1}_V, \qquad Y_5 := \mathbf{1}_{\Lambda_{5r}}, \qquad C_V := 10^6,
$$
and define the normalized block fourth cumulant
$$
\delta_r := \frac{J_\beta(Y_5, Y_5, Y_5, Y_5)}{(N X)^2} \ge 0. \tag{6.5}
$$
Fix a shell half-width $h' \in [1/4, 1/2]$ and define
$$
S = S_{h'} := \{x \in \mathbb{Z}^3 : (1 - h') r < |x| < (1 + h') r\}.
$$
Observe the elementary volume and row-sum bounds (since $r \ge 128$ and $h' \le 1/2$):
- $|Q| = (2r + 1)^3 \le 27 N$, $S \subset \Lambda_{2r}$ so $|S| \le (4r + 1)^3 \le 125 N$, and $|V| = (8r + 1)^3 \le 729 N$.
- For every $x \in V$, $V - x \subset \Lambda_{8r}$, so by Proposition 3.5(2), $G_\beta(x, Y) \le X_{8r} \le 8000 \cdot 64 X = 512000 X \le C_V X$.
- For every real $\rho \in (0, 1/2]$ with $\rho r \ge 2$: by Corollary 4.4(2), $X_{\rho r} / X \le C_{\mathrm{lin}} \rho$; and for any $x, y \in \mathbb{Z}^3$ with $|x - y| > \rho r$, setting $m := \lfloor \rho r \rfloor + 1$ gives $\rho r < m \le r$ (since $\lfloor \rho r \rfloor \le r/2 \le r - 1$) and $|x - y| \ge m$, so Lemma 3.1(1) yields
  $$
  G_\beta(x, y) \le g(m) \le \frac{3}{4} \frac{X_m}{m^3} \le \frac{3}{4 \rho^3} \frac{X}{N}. \tag{6.6}
  $$

Fix an arbitrary integer $n \ge 5r$ and let $D_1 := \Lambda_n$ (with all couplings equal to $\beta$). Let $E_{\mathrm{cut}} := \{\{u, v\} \in E(D_1) : u \in Q,\, v \in D_1 \setminus Q\}$. Every edge in $E_{\mathrm{cut}}$ joins a site with $|u| = r$ to a site with $|v| = r + 1$; since $(1 - h') r \le \frac{3}{4} r < r$ and $(1 + h') r \ge \frac{5}{4} r > r + 1$ (as $r \ge 128$), **both** endpoints of every $e \in E_{\mathrm{cut}}$ belong to $S \subset V$. For $\lambda \in [0, 1]$, let $D_\lambda$ be the graph on $V_{D_1} = \Lambda_n$ with couplings $K_e(\lambda) := \lambda \beta$ for $e \in E_{\mathrm{cut}}$ and $K_e(\lambda) := \beta$ for $e \in E(D_1) \setminus E_{\mathrm{cut}}$. Write $G_\lambda := G_{D_\lambda}$ (dropping $\lambda$ when clear) and $\Delta_{\mathrm{cut}} := G_1 - G_0 \ge 0$ (so $\Delta_{\mathrm{cut}} \le G_1 \le G_\beta$ entrywise).

Define the nonnegative Borel measure $\nu$ on tuples $(\lambda, e, (u, v), a, z, C, C')$ (with $\lambda \in [0, 1]$, $e \in E_{\mathrm{cut}}$, $(u, v) \in \vec{e}$, $a, z \in V$, and disjoint subsets $C, C' \subset \Lambda_n$) by
$$
\int F \, d\nu := \frac{\beta}{N X} \int_0^1 d\lambda \sum_{e \in E_{\mathrm{cut}}} \sum_{(u, v) \in \vec{e}} \sum_{a, z \in V} G_\lambda(u, a)\,\mathbb{E}_{D_\lambda}^{ua, 0}\!\left[ B(v, z)\,\mathbb{E}_H^{vz, 0}\big[F(\lambda, e, (u, v), a, z, C, C')\big] \right], \tag{6.7}
$$
where $C = C_{ua}$, $H = D_\lambda[\Lambda_n \setminus C]$, $B = G_H$, and $C' = C_{vz}$ is drawn under $\mathbb{P}_H^{vz, 0}$ (the inner term is $0$ when $B(v, z) = 0$, in particular when $\{v, z\} \cap C \ne \emptyset$). By (2.9) applied first on $D_\lambda$ and then on $H$, for any disjoint $A, A' \subset \Lambda_n$ with $\{u, a\} \subset A$ and $\{v, z\} \subset A'$, the weight of $(C, C') = (A, A')$ at fixed $(\lambda, e, (u, v), a, z)$ is
$$
\frac{T_{ua}(A)\,\widetilde{Z}_{D_\lambda[\Lambda_n \setminus A]}^2}{\widetilde{Z}_{D_\lambda}^2} \cdot \frac{T_{vz}(A')\,\widetilde{Z}_{D_\lambda[\Lambda_n \setminus (A \cup A')]}^2}{\widetilde{Z}_{D_\lambda[\Lambda_n \setminus A]}^2} = \frac{T_{ua}(A)\,T_{vz}(A')\,\widetilde{Z}_{D_\lambda[\Lambda_n \setminus (A \cup A')]}^2}{\widetilde{Z}_{D_\lambda}^2}.
$$
Hence $\nu$ is **invariant** under the involution $(u, a, C) \leftrightarrow (v, z, C')$ (which swaps the orientation $(u, v)$ to $(v, u)$ while keeping $\lambda$ and $e$ fixed). Put $D_C := G_\lambda - B$, and for $w \in V$ define
$$
\ell_C(w) := \frac{D_C(w, Y)}{X} \in [0, C_V], \qquad p_C(w) := \frac{B(w, Y)}{X} \in [0, C_V],
$$
as well as the uniform fourth-cumulant quantity
$$
\xi_r := \max_{i \in V} X^{-3} \sum_{l \in V} G_\beta(i, l)\, J_\beta(i, l, Y, Y). \tag{6.8}
$$

**Lemma 6.2 (Properties of $\nu$, bound on $\xi_r$, and product-loss bound; after [Hua26, §8.2, Lemma 8.4]).** *In the setting of Section 6.2:*
1. *For all $a_0, z_0 \in V$, $\nu(a = a_0, z = z_0) = \Delta_{\mathrm{cut}}(a_0, z_0) / (N X)$, $\nu(z = z_0) \le C_V / N$, and $\nu(1) \le 729 C_V$.*
2. *For every deterministic kernel $\kappa_0 : V \times V \to [0, \infty)$ and every $z_0, w \in V$,*
   $$
   \int \sum_{w' \in V} \kappa_0(z, w')\,\ell_C(w')\,d\nu \le \frac{1}{N X^2} \sum_{z', w' \in V} \kappa_0(z', w')\, J_\beta(Y, Y, z', w'), \tag{6.9}
   $$
   $$
   \int \mathbf{1}_{z = z_0}\, D_C(z_0, w)\,d\nu \le \frac{C_V}{N}\,\Delta_{\mathrm{cut}}(z_0, w). \tag{6.10}
   $$
3. *If $\delta_r \le \delta_*$ for some $\delta_* \in (0, 2^{-4}]$ with $\delta_*^{1/4} r \ge 2$, then $\xi_r \le 3 \times 10^{35} \delta_*^{1/4}$.*
4. *We have $\int \ell_C(z)\, p_C(z)\, d\nu \le 1031 C_V^{3/2} \sqrt{\xi_r}$.*

*Proof.* (1) By (6.1), $\beta \sum_{e \in E_{\mathrm{cut}}} \sum_{(u,v)\in\vec{e}} G_\lambda(u, a_0) \mathbb{E}^{ua_0, 0}[B(v, z_0)] = \partial_\lambda G_\lambda(a_0, z_0)$, which integrates over $\lambda \in [0, 1]$ to $\Delta_{\mathrm{cut}}(a_0, z_0)$. Summing over $a_0 \in V$ gives $\nu(z = z_0) \le G_\beta(Y, z_0)/(NX) \le C_V / N$, and summing over $z_0 \in V$ gives $\nu(1) \le |V| C_V / N \le 729 C_V$.

(2) In (6.2), all four terms inside the expectation are nonnegative; retaining only $B(v, z') D_C(w', b)$, summing over $a, b \in V$, multiplying by $\beta \kappa_0(z', w') / (N X^2)$, and integrating over $\lambda \in [0, 1]$ bounds the left-hand side of (6.9) by $\frac{1}{N X^2} \sum_{z', w' \in V} \kappa_0(z', w') [J_{D_1}(Y, z', w', Y) - J_{D_0}(Y, z', w', Y)]$. Since $0 \le J_{D_0}$ and $J_{D_1} \le J_\beta$ (Lemma 6.1), (6.9) follows. Similarly, retaining only $B(v, z_0) D_C(z_0, w)$ in (6.3), using $M_e(z_0, w) \ge 0$ and $\sum_{a \in V} G_\lambda(a, z_0) \le G_\beta(Y, z_0) \le C_V X$, and integrating $\beta \sum_{e \in E_{\mathrm{cut}}} M_e(z_0, w) = \partial_\lambda G_\lambda(z_0, w)$ over $\lambda \in [0, 1]$ gives (6.10).

(3) Fix $i \in V = \Lambda_{4r}$. For every $\tau \in \Lambda_r$, $V + \tau \subset \Lambda_{5r}$, and the map $(\tau, l) \mapsto (i + \tau, l + \tau)$ is injective on $\Lambda_r \times V$. By translation invariance and $J_\beta \ge 0$,
$$
|\Lambda_r| \sum_{l \in V} J_\beta(i, l, Y, Y) = \sum_{\tau \in \Lambda_r} \sum_{l \in V} J_\beta(i + \tau, l + \tau, \mathbf{1}_{V + \tau}, \mathbf{1}_{V + \tau}) \le J_\beta(Y_5, Y_5, Y_5, Y_5) = \delta_r N^2 X^2.
$$
Since $|\Lambda_r| = (2r + 1)^3 > 8 N$, we get $\sum_{l \in V} J_\beta(i, l, Y, Y) \le \frac{1}{8} \delta_r N X^2$. Put $\rho := \delta_*^{1/4} \in (0, 1/2]$, so $\rho r \ge 2$. For $|l - i| \le \rho r$, (2.6) gives $J_\beta(i, l, Y, Y) = \sum_{a, b \in V} J_\beta(i, a, l, b) \le G_\beta(i, Y) G_\beta(l, Y) \le C_V^2 X^2$, so the near sum in (6.8) is at most $C_V^2 X_{\rho r} / X \le C_V^2 C_{\mathrm{lin}} \rho$. For $|l - i| > \rho r$, (6.6) gives $G_\beta(i, l) \le \frac{3}{4 \rho^3} \frac{X}{N}$, so the far sum is at most $\frac{3}{4\rho^3} \cdot \frac{1}{8} \delta_r = \frac{3}{32} \delta_r / \rho^3 < \delta_*^{1/4}$. Hence $\xi_r \le (C_V^2 C_{\mathrm{lin}} + 1) \delta_*^{1/4} < 3 \times 10^{35} \delta_*^{1/4}$.

(4) Fix $(\lambda, e, (u, v), a, C)$ with $B(v, Y) > 0$ (the case $B(v, Y) = 0$ has zero $\nu$-weight), and let $\mathbb{E}_*$ denote expectation over $(z, C')$ where $z \in V$ is chosen with probability $B(v, z)/B(v, Y)$ and $C'$ is drawn from $\mathbb{P}_H^{vz, 0}$. Put $Z := X^{-1} \sum_{w \in C' \cap V} \ell_C(w) \ge 0$. By (2.5) on $H$ (note $B(v, z) = 0$ if $v$ or $z \in C$, and $w \in C'$ implies $w \in V_H$),
$$
\mathbb{E}_*[Z] = \frac{1}{X B(v, Y)} \sum_{w \in V} \ell_C(w) \sum_{z \in V} B(v, z)\,\mathbb{P}_H^{vz, 0}(w \in C') = \frac{1}{X B(v, Y)} \sum_{w \in V} B(v, w)\,\ell_C(w)\,B(w, Y) = \mathbb{E}_*[\ell_C(z)\, p_C(z)].
$$
For the second moment, apply (2.8) on $H$ (dropping the subtracted squared loss) and symmetry of $(w, y)$:
$$
\mathbb{E}_*[Z^2] \le \frac{2}{X^2 B(v, Y)} \sum_{w, y \in V} B(v, w)\,\ell_C(w)\,B(w, y)\,\ell_C(y)\,B(y, Y) \le 2 C_V^2\,\mathbb{E}_*\!\left[\sum_{y \in V} \frac{G_\beta(z, y)}{X}\,\ell_C(y)\right],
$$
using $\ell_C(w) \le C_V$, $B(y, Y)/X \le C_V$, and $B(w, y) \le G_\beta(w, y)$. Integrating over the remaining coordinates of $\nu$ and applying (6.9) with $\kappa_0(z', y) = G_\beta(z', y)/X$ yields
$$
\int Z^2\,d\nu \le \frac{2 C_V^2}{N X^3} \sum_{z', y \in V} G_\beta(z', y)\,J_\beta(Y, Y, z', y) \le 2 C_V^2 \frac{|V|}{N} \xi_r \le 2 \cdot 729 C_V^2 \xi_r.
$$
By Cauchy–Schwarz and part (1), $\int \ell_C(z) p_C(z)\,d\nu = \int Z\,d\nu \le \sqrt{\nu(1) \int Z^2\,d\nu} \le 729\sqrt{2}\, C_V^{3/2} \sqrt{\xi_r} < 1031 C_V^{3/2} \sqrt{\xi_r}$. $\square$

### 6.3. Intact-cube reflection and the endpoint-loss bound

**Lemma 6.3 (Intact-cube reflection bound; after [Hua26, Lemma 8.5]).** *Let $\beta \in [1/6, \beta_c)$, $z \in \mathbb{Z}^3$, and $m \ge 1$ be an integer. For every $w \in \mathbb{Z}^3$ with $|w - z| \le m/2$,*
$$
0 \le G_\beta(z, w) - G_{z + \Lambda_m}(z, w) \le 48000\,\frac{X_m}{m^3}, \tag{6.11}
$$
*where $G_{z + \Lambda_m}$ is the free-boundary two-point function on $z + \Lambda_m$ at coupling $\beta$.*

*Proof.* By translation invariance, assume $z = 0$ and $|w| \le m/2$. The lower bound holds by Lemma 2.1(2). Suppose first that a rectangular box $R_{\mathrm{new}} = R_- \sqcup P \sqcup R_+ \subset \mathbb{Z}^3$ is formed from a box $R_-$ containing $0$ and $w$ by adjoining an adjacent coordinate hyperplane slice $P = \{x \in R_{\mathrm{new}} : x_i = c\}$ and the mirror image $R_+ = \vartheta(R_-)$ under reflection $\vartheta$ across $\{x_i = c\}$. Under $\mathbb{P}_{R_{\mathrm{new}}, \beta, 0}$, conditionally on $\sigma_P$, the spins on $R_-$ and $R_+$ are independent (by the nearest-neighbor property), and the law on $R_-$ is the free-boundary Ising model on $R_-$ with the real (possibly signed) external field $h_x = \beta \sum_{y \in P, y \sim x} \sigma_y$. By [DSS23, Corollary 1.3], $\operatorname{Cov}(\sigma_0, \sigma_w \mid \sigma_P) \le G_{R_-}(0, w)$. By reflection symmetry fixing $\sigma_P$, $\mathbb{E}[\sigma_w \mid \sigma_P] = \mathbb{E}[\sigma_{\vartheta w} \mid \sigma_P]$, so conditional independence gives $\mathbb{E}[\mathbb{E}[\sigma_0 \mid \sigma_P]\mathbb{E}[\sigma_w \mid \sigma_P]] = G_{R_{\mathrm{new}}}(0, \vartheta w) \le G_\beta(\vartheta w)$. Therefore
$$
G_{R_{\mathrm{new}}}(0, w) - G_{R_-}(0, w) \le G_\beta(\vartheta w) \le g(|\vartheta w|).
$$

Define nested integer intervals $I_j = [-a_j, b_j]$ ($j \ge 0$) starting from $a_0 = b_0 = m$ (length $L_j := a_j + b_j + 1$, so $L_0 + 1 = 2m + 2$). For even $j$, reflect across $c_j = b_j + 1$ (so $d_j := b_j + 1$, $a_{j+1} = a_j$, $b_{j+1} = 2 b_j + a_j + 2 = b_j + L_j + 1$); for odd $j$, reflect across $c_j = -(a_j + 1)$ (so $d_j := a_j + 1$, $a_{j+1} = a_j + L_j + 1$, $b_{j+1} = b_j$). Then $L_{j+1} + 1 = 2(L_j + 1)$, so $L_j + 1 = 2^j (2m + 2)$ for all $j \ge 0$. Moreover $d_0 = d_1 = m + 1$, and for $j \ge 2$, $d_j = d_{j-2} + L_{j-2} + 1 = d_{j-2} + 2^{j-2}(2m + 2) \ge (m + 1) + 2^{j-1}(m + 1)$.

In round $j \ge 0$, pass from $I_j^3$ to $I_{j+1}^3$ in three steps, enlarging coordinates $i = 1, 2, 3$ in turn. At each step, the reflected site $\vartheta w$ has $|\vartheta w| \ge |2 c_j - w_i| \ge 2 d_j - m/2$. For $j \in \{0, 1\}$, $2 d_j - m/2 = \frac{3}{2} m + 2 > m$, so $g(|\vartheta w|) \le g(m) \le \frac{3}{4} X_m / m^3$ by Lemma 3.1(1). For $j \ge 2$, $2 d_j - m/2 \ge 2^j(m + 1) + \frac{3}{2} m + 2 > 2^j m$, so Lemma 3.1(1) and Proposition 3.5(2) give $g(|\vartheta w|) \le g(2^j m) \le \frac{3}{4} X_{2^j m} / (2^j m)^3 \le \frac{3}{4} C_{\mathrm{SS}} 2^{-j} X_m / m^3$. Since $a_j, b_j \to \infty$, $I_j^3$ exhausts $\mathbb{Z}^3$, so $G_{I_j^3}(0, w) \uparrow G_\beta(w)$. Summing over all $j \ge 0$ and $i \in \{1, 2, 3\}$ gives
$$
G_\beta(0, w) - G_{\Lambda_m}(0, w) \le 3 \left(\frac{3}{4} + \frac{3}{4} + \frac{3}{4} \cdot 8000 \sum_{j=2}^\infty 2^{-j}\right) \frac{X_m}{m^3} = 3\left(\frac{3}{2} + 3000\right) \frac{X_m}{m^3} < 48000\,\frac{X_m}{m^3}. \quad \square
$$

**Proposition 6.4 (Explicit endpoint-loss bound; after [Hua26, Prop. 8.6]).** *In the setting of Section 6.2, put $\Omega_r := \int \mathbf{1}_{z \in S} \ell_C(z)\,d\nu$. For all $\kappa \in (0, 1/8]$ and $\sigma \in (0, 10^{-11}]$ satisfying $\sigma \kappa r \ge 4$,*
$$
\Omega_r \le 100 C_V^2 \kappa + 3 \times 10^{12} C_V^2 \sigma + \frac{3 \times 10^{12} C_V^{3/2}}{\sigma^2 \kappa^2} \sqrt{\xi_r}. \tag{6.12}
$$

*Proof.* Note $\kappa r \ge 4 / \sigma \ge 4 \times 10^{11} \ge 3$. Set $S_\kappa := \{z \in S : ||z| - r| > \kappa r\}$ and $m := \lfloor \kappa r \rfloor$. Then $m > \kappa r - 1 \ge \frac{2}{3} \kappa r > \frac{1}{2} \kappa r$ and $2m + 1 \le 2\kappa r + \frac{1}{3}\kappa r < 3\kappa r$. Every $z \in S \setminus S_\kappa$ satisfies $r - m \le |z| \le r + m$, so
$$
|S \setminus S_\kappa| \le (2r + 2m + 1)^3 - (2r - 2m - 1)^3 = 6(2r)^2(2m + 1) + 2(2m + 1)^3 \le (72 + 54 \kappa^2) \kappa N \le \left(72 + \frac{54}{64}\right) \kappa N < 100 \kappa N.
$$
Since $\ell_C(z) \le C_V$ and $\nu(z = z_0) \le C_V / N$ (Lemma 6.2(1)), $\int \mathbf{1}_{z \in S \setminus S_\kappa} \ell_C(z)\,d\nu \le 100 C_V^2 \kappa$.

Next, let $z \in S_\kappa$. Since $z \in S \subset \Lambda_{2r}$ and $m \le r/8$, we have $z + \Lambda_m \subset \Lambda_{3r} \subset V \subset \Lambda_n$. If $|z| < r - \kappa r$, every $y \in z + \Lambda_m$ has $|y| \le |z| + m < r$, so $z + \Lambda_m \subset Q$; if $|z| > r + \kappa r$, every $y \in z + \Lambda_m$ has $|y| \ge |z| - m > r$, so $z + \Lambda_m \subset \Lambda_n \setminus Q$. In either case, no edge of $E_{\mathrm{cut}}$ lies in $z + \Lambda_m$, so $D_0$ (and hence every $D_\lambda$) contains $z + \Lambda_m$ with all couplings equal to $\beta$.

Put $s := \lfloor \sigma m \rfloor$ and $\tilde{\sigma} := s / m$. Since $\sigma m > \frac{1}{2} \sigma \kappa r \ge 2$, we have $s > \sigma m - 1 > \frac{1}{2} \sigma m > \frac{1}{4} \sigma \kappa r \ge 1$, so $\tilde{\sigma} \in (\sigma/2, \sigma] \subset (0, 10^{-11}]$ and $s < m/2$. For every $z \in S_\kappa$, $w \in z + \Lambda_s$, and $\lambda \in [0, 1]$, Lemma 2.1(2) and Lemma 6.3 give
$$
0 \le \Delta_{\mathrm{cut}}(z, w) \le G_\beta(z, w) - G_{z + \Lambda_m}(z, w) \le 48000\,\frac{X_m}{m^3}, \qquad G_\lambda(z, w) \ge G_\beta(z, w) - 48000\,\frac{X_m}{m^3}.
$$
Since $|\Lambda_s| = (2s + 1)^3 \le 27 s^3 = 27 \tilde{\sigma}^3 m^3$, summing over $w \in z + \Lambda_s$ gives $\sum_{w \in z + \Lambda_s} \Delta_{\mathrm{cut}}(z, w) \le 27 \cdot 48000 \tilde{\sigma}^3 X_m = 1296000 \tilde{\sigma}^3 X_m$. By Proposition 3.5(2), $X_s \ge \frac{1}{8000} \tilde{\sigma}^2 X_m$. Since $1296000 \tilde{\sigma} \le 1.3 \times 10^6 \cdot 10^{-11} < \frac{1}{16000}$,
$$
\sum_{w \in z + \Lambda_s} G_\lambda(z, w) \ge X_s - 1296000 \tilde{\sigma}^3 X_m \ge \frac{\tilde{\sigma}^2}{16000} X_m.
$$
Write $G_\lambda(z, w) = B(z, w) + D_C(z, w)$, multiply by $\mathbf{1}_{z \in S_\kappa} \ell_C(z) / X$, and integrate against $\nu$. Since $z + \Lambda_s \subset V$, the $B$ sum is at most $X p_C(z)$, so by Lemma 6.2(4), (6.10), $\ell_C(z) \le C_V$, and $|S_\kappa| \le |S| \le 125 N$,
$$
\frac{\tilde{\sigma}^2 X_m}{16000 X} \int \mathbf{1}_{z \in S_\kappa} \ell_C(z)\,d\nu \le \int \ell_C(z) p_C(z)\,d\nu + \frac{C_V}{X} \sum_{z_0 \in S_\kappa} \sum_{w \in z_0 + \Lambda_s} \frac{C_V}{N} \Delta_{\mathrm{cut}}(z_0, w) \le 1031 C_V^{3/2} \sqrt{\xi_r} + 125 \cdot 27 \cdot 48000\, C_V^2 \tilde{\sigma}^3 \frac{X_m}{X}.
$$
Divide by $\frac{\tilde{\sigma}^2 X_m}{16000 X}$. In the second term, $X_m / X$ cancels and $\tilde{\sigma} \le \sigma$, giving $16000 \cdot 125 \cdot 27 \cdot 48000\, C_V^2 \sigma < 3 \times 10^{12} C_V^2 \sigma$. In the first term, Proposition 3.5(2) gives $X_m / X \ge \frac{1}{8000}(m/r)^2$, so $\tilde{\sigma}^2 X_m / X \ge \frac{1}{8000}(s/r)^2 \ge \frac{\sigma^2 \kappa^2}{8000 \cdot 16}$ (as $s > \frac{1}{4}\sigma\kappa r$), yielding $16000 \cdot 8000 \cdot 16 \cdot 1031\, C_V^{3/2} (\sigma\kappa)^{-2} \sqrt{\xi_r} < 3 \times 10^{12} C_V^{3/2} (\sigma\kappa)^{-2} \sqrt{\xi_r}$. Adding the $S \setminus S_\kappa$ term proves (6.12). $\square$

### 6.4. Polynomial-in-$t$ component-erasure approximation

Let $D = (V_D, E_D)$ be any finite simple graph obtained from a finite subgraph of $\mathbb{Z}^3$ by assigning couplings $K_e \in [0, \beta]$ and deleting vertices (with $V_D$ possibly empty or missing part of $V$). Write $B$ for the $V \times V$ compression of $G_D$ (zero-extended off $V_D$). For $U \subset V_D$, write $B_U$ for the $V \times V$ compression of $G_{D[U]}$ (zero-extended off $U$).

**Lemma 6.5 (Static and single-jump erasure identities; [Hua26, §9, (41)–(42)]).**
1. *For any $U \subset V_D$ and $A \subset S$, draw $(n_1, n_2) \sim \mathbb{P}_{D[U]}^{0, 0}$ and let $\mathcal{C}(A) \subset U$ be the union of the connected components of $n_1 + n_2$ intersecting $A \cap U$ (empty if $A \cap U = \emptyset$). Then for all $v, z \in V$,*
   $$
   \mathbb{E}_{D[U]}^{0, 0}\big[B_{U \setminus \mathcal{C}(A)}(v, z)\big] = B_U(v, z)\,\mathbb{P}_{D[U]}^{vz, 0}(C_{vz} \cap A = \emptyset), \tag{6.13}
   $$
   *where both sides are $0$ if $\{v, z\} \not\subset U$.*
2. *For any $U \subset V_D$ and $l \in S$, write $\Delta_l B_U := B_U - B_{U \setminus \mathcal{C}(\{l\})} \ge 0$ (entrywise, with $\Delta_l B_U = 0$ if $l \notin U$). Then for all $i, j \in V$,*
   $$
   \mathbb{E}_{D[U]}^{0, 0}\big[(\Delta_l B_U)(i, j)\big] = B_U(i, l)\, B_U(l, j), \qquad \mathbb{E}_{D[U]}^{0, 0}\big[((\Delta_l B_U) Y)_i^2\big] \le B_U(i, l)\, J_{D[U]}(i, l, Y, Y). \tag{6.14}
   $$

*Proof.* (1) If $\{v, z\} \not\subset U$, both sides vanish by zero extension. Assume $v, z \in U$. For each $W \subset U$ with $A \cap U \subset W$ and $W \cap \{v, z\} = \emptyset$, on the event $\{\mathcal{C}(A) = W\}$ all edges between $W$ and $U \setminus W$ have zero count in both currents, so the weight factors into an interior sum over $(0, 0)$ currents on $D[W]$ (every component meeting $A \cap U$) times $\widetilde{Z}_{D[U \setminus W]}^2$. Multiplying by $B_{U \setminus W}(v, z)$ replaces one factor $\widetilde{Z}_{D[U \setminus W]}$ by $\sum_{\partial n_1' = vz} w(n_1')$ on $D[U \setminus W]$. Summing over all such $W$ (noting $B_{U \setminus W}(v, z) = 0$ if $W \cap \{v, z\} \ne \emptyset$) counts precisely the $(vz, 0)$ pairs on $D[U]$ with $C_{vz} \cap A = \emptyset$, yielding (6.13) (including $v = z$).

(2) Write $A_0 := G_{D[U]}$ (zero-extended) and $\mathbb{E}_l := \mathbb{E}_{D[U]}^{0, 0}$. If $l \notin U$, both sides of both relations in (6.14) are $0$. Assume $l \in U$. For the first relation, if $\{i, j\} \not\subset U$ both sides are $0$; otherwise (6.13) with $A = \{l\}$ and (2.5) give $\mathbb{E}_l[(\Delta_l B_U)(i, j)] = A_0(i, j) \mathbb{P}_{D[U]}^{ij, 0}(l \in C_{ij}) = A_0(i, l) A_0(l, j)$.

For the second relation, if $i \notin U$ both sides are $0$; assume $i \in U$ and put $V_0 := V \cap U$ (note $Y$ restricts to $\mathbf{1}_{V_0}$ since $A_0, J_{D[U]}$ are zero-extended). For each $a, b \in V_0$, under $\mathbb{P}_{D[U]}^{ab, 0}$ put $C_* = C_{ab}$ and $d = A_0(i, l) - G_{D[U \setminus C_*]}(i, l) \in [0, A_0(i, l)]$. Summing (2.7) and (2.8) over $a, b \in V_0$ gives
$$
\sum_{a, b \in V_0} A_0(a, b)\,\mathbb{E}_{D[U]}^{ab, 0}[d] = J_{D[U]}(i, l, Y, Y),
$$
$$
\sum_{a, b \in V_0} A_0(a, b)\,\mathbb{P}_{D[U]}^{ab, 0}(i, l \in C_*) = 2 A_0(i, l)(B_U Y)_i (B_U Y)_l - \sum_{a, b \in V_0} A_0(a, b)\,\mathbb{E}_{D[U]}^{ab, 0}[d^2].
$$
On the other hand, exposing $W = \mathcal{C}(\{l\})$ in $\mathbb{P}_{D[U]}^{0, 0}$ as in part (1) and applying (2.5) on $D[U \setminus W]$ gives, with $B^{(l)} := B_U - \Delta_l B_U = B_{U \setminus W}$,
$$
A_0(a, b)\,\mathbb{P}_{D[U]}^{ab, 0}(i \in C_*,\, l \notin C_*) = \mathbb{E}_l\big[B^{(l)}(a, i) B^{(l)}(i, b)\big] \qquad (a, b \in V_0)
$$
(both sides vanish when $i = l$, since $l \in W$ gives $B^{(l)}(a, l) = 0$). Summing over $a, b \in V_0$ gives $\mathbb{E}_l[(B^{(l)} Y)_i^2]$. Subtracting from $\sum_{a, b \in V_0} A_0(a, b) \mathbb{P}_{D[U]}^{ab, 0}(i \in C_*) = (B_U Y)_i^2$ (by (2.5)) and using $\mathbb{E}_l[((\Delta_l B_U) Y)_i] = A_0(i, l)(B_U Y)_l$ yields
$$
\sum_{a, b \in V_0} A_0(a, b)\,\mathbb{P}_{D[U]}^{ab, 0}(i, l \in C_*) = (B_U Y)_i^2 - \mathbb{E}_l\big[((B_U - \Delta_l B_U) Y)_i^2\big] = 2 A_0(i, l)(B_U Y)_i (B_U Y)_l - \mathbb{E}_l\big[((\Delta_l B_U) Y)_i^2\big].
$$
Equating the two expressions and using $d^2 \le A_0(i, l) d$ yields $\mathbb{E}_l[((\Delta_l B_U) Y)_i^2] = \sum_{a, b \in V_0} A_0(a, b)\mathbb{E}_{D[U]}^{ab, 0}[d^2] \le A_0(i, l) J_{D[U]}(i, l, Y, Y)$. $\square$

For a $V \times V$ matrix $M$, write $\|M\|_{\infty \to \infty} := \max_{i \in V} \sum_{j \in V} |M(i, j)|$ and $|M|$ for its entrywise absolute value. Note also the elementary quadratic bound: if $y, b_0, c_0 \ge 0$ satisfy $y^2 \le b_0 y + c_0$, then $y \le b_0 + \sqrt{c_0}$ (otherwise $y(y - b_0) > (b_0 + \sqrt{c_0})\sqrt{c_0} \ge c_0$).

**Proposition 6.6 (Resolvent bounds and polynomial-in-$t$ erasure; refining [Hua26, Lemma 9.1]).** *In the setting of Section 6.2, let $D = (V_D, E_D)$ be any finite simple graph obtained from a finite subgraph of $\mathbb{Z}^3$ with couplings in $[0, \beta]$ and possibly deleted vertices. Write $B$ for the $V \times V$ compression of $G_D$ (zero-extended), $L_0 := B / X$, and $Q_t := P_t^D / X = (I_V + t L_0 E)^{-1} L_0$. Let $t \ge 1$, set $K_t := 10^{81} t^5$ and $\rho_1 := (4 C_{\mathrm{lin}} t)^{-1} \in (0, 1/2]$, and assume $\rho_1 r \ge 2$. Then:*
1. *$1 + t \|Q_t\|_{\infty \to \infty} \le K_t$.*
2. *For any $\eta_Q \in (0, 1]$, put $\rho_2 := \eta_Q / (C_{\mathrm{lin}} K_t) \in (0, 1/2]$. If $\rho_2 r \ge 2$, there exists an entrywise nonnegative $V \times V$ matrix $R_t$ with $\|R_t\|_{\infty \to \infty} \le \eta_Q$ such that for all $i, l \in V$,*
   $$
   |Q_t(i, l)| \le R_t(i, l) + \frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3 N}. \tag{6.15}
   $$
3. *For every $f \in \mathbb{R}^V$ with $|f| \le Y$ entrywise and every $v \in V$,*
   $$
   \left| \sum_{z \in V} B(v, z) f_z\,\mathbb{E}_D^{vz, 0}\!\left[e^{-t |C_{vz} \cap S| / X}\right] - (P_t^D f)_v \right| \le 10^{156} t^{11} \sqrt{\xi_r}\, B(v, Y). \tag{6.16}
   $$

*Proof.* (1) By Lemma 4.1(1), $Q_t$ is symmetric and $0 \preceq Q_t \preceq L_0$. Since $0 \le L_0(i, j) \le G_\beta(i, j)/X$, Schur's test gives $\|Q_t\|_{2 \to 2} \le \|L_0\|_{2 \to 2} \le \|L_0\|_{\infty \to \infty} \le C_V$. Also $(I_V + t L_0 E) Q_t = L_0$ gives $Q_t = L_0 - t L_0 E Q_t$. For any $\rho \in (0, 1/2]$ with $\rho r \ge 2$, split $L_0 = L_n + L_f$ with $L_n(i, j) := L_0(i, j)\mathbf{1}_{|i - j| \le \rho r}$. Then $\|L_n\|_{\infty \to \infty} \le X_{\rho r} / X \le C_{\mathrm{lin}} \rho$, and by (6.6) every entry of $L_f$ is at most $\frac{3}{4 \rho^3 N}$. Hence for each $i \in V$, row $i$ of $L_f E$ is supported in $S$ ($|S| \le 125 N$) with $\ell^2$-norm at most $\sqrt{125 N}\,\frac{3}{4 \rho^3 N}$. Applying $Q_t$ and Cauchy–Schwarz over $V$ ($|V| \le 729 N$) gives
$$
\|(L_f E Q_t)_{i, \cdot}\|_1 \le \sqrt{729 N}\, \|Q_t\|_{2 \to 2}\, \|(L_f E)_{i, \cdot}\|_2 \le \frac{3}{4}\sqrt{729 \cdot 125}\,\frac{C_V}{\rho^3} < \frac{230 C_V}{\rho^3}.
$$
Take $\rho = \rho_1 = (4 C_{\mathrm{lin}} t)^{-1}$, so $t \|L_n\|_{\infty \to \infty} \le 1/4$ and $\rho_1^{-3} = 64 C_{\mathrm{lin}}^3 t^3$. Then $\|Q_t\|_{\infty \to \infty} \le C_V + \frac{1}{4}\|Q_t\|_{\infty \to \infty} + 230 \cdot 64 C_V C_{\mathrm{lin}}^3 t^4$, whence (as $t \ge 1$, $C_{\mathrm{lin}} \ge 1$)
$$
\|Q_t\|_{\infty \to \infty} \le \frac{4}{3}(1 + 230 \cdot 64) C_V C_{\mathrm{lin}}^3 t^4 < 20000 C_V C_{\mathrm{lin}}^3 t^4.
$$
Therefore $1 + t \|Q_t\|_{\infty \to \infty} \le 40000 C_V C_{\mathrm{lin}}^3 t^5 < 10^{81} t^5 = K_t$.

(2) Apply the same split $L_0 = L_n + L_f$ at $\rho = \rho_2 = \eta_Q / (C_{\mathrm{lin}} K_t)$, and set $R_t := L_n + t L_n E |Q_t| \ge 0$. Then $\|R_t\|_{\infty \to \infty} \le \|L_n\|_{\infty \to \infty}(1 + t \|Q_t\|_{\infty \to \infty}) \le C_{\mathrm{lin}} \rho_2 K_t = \eta_Q$. By symmetry of $Q_t$, the remaining part of $|Q_t(i, l)| \le R_t(i, l) + L_f(i, l) + t (L_f E |Q_t|)(i, l)$ satisfies
$$
L_f(i, l) + t \sum_{j \in S} L_f(i, j) |Q_t(l, j)| \le \frac{3}{4 \rho_2^3 N}\big(1 + t \|Q_t\|_{\infty \to \infty}\big) \le \frac{3 K_t}{4 \rho_2^3 N} < \frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3 N},
$$
proving (6.15).

(3) If $V_D = \emptyset$, then $B = P_t^D = 0$ and (6.16) is trivial; assume $V_D \ne \emptyset$. Attach independent Poisson clocks of rate $1/X$ to each site $l \in S$, independent of $(n_1, n_2) \sim \mathbb{P}_D^{0, 0}$. Let $A_s \subset S$ be the set of sites whose clocks ring in $[0, s]$, and set $U_s := V_D \setminus \mathcal{C}(A_s)$, $B_s := B_{U_s}$, $L_s := B_s / X$. Since $\mathbb{P}(C_{vz} \cap A_t = \emptyset) = e^{-t |C_{vz} \cap S| / X}$, averaging (6.13) (at $U = V_D$) over $A_t$ gives
$$
\mathbb{E}[(B_t f)_v] = \sum_{z \in V} B(v, z) f_z\,\mathbb{E}_D^{vz, 0}\!\left[e^{-t |C_{vz} \cap S| / X}\right].
$$
Let $0 < \tau_1 < \tau_2 < \cdots$ be the arrival times of the superposition Poisson process (rate $|S|/X$) with i.i.d. uniform marks $l_k \in S$. For each $k \ge 0$, writing $W_j := \mathcal{C}(\{l_1, \dots, l_j\}) = V_D \setminus U_{\tau_j}$ ($1 \le j \le k$), for any nested sets $F_1 \subset \cdots \subset F_k \subset V_D$ the event $\{W_1 = F_1, \dots, W_k = F_k\}$ (given $l_1, \dots, l_k$) depends only on the restriction of $(n_1, n_2)$ to $E(D[F_k])$ together with the requirement that every edge between $F_k$ and $V_D \setminus F_k$ has count $0$ in both currents. Hence, conditionally on $(\tau_1, l_1, \dots, \tau_k, l_k, W_1, \dots, W_k)$ (with $U_{\tau_k} = V_D \setminus W_k$), the restriction of $(n_1, n_2)$ to $D[U_{\tau_k}]$ has law $\mathbb{P}_{D[U_{\tau_k}]}^{0, 0}$, independent of $(\tau_m, l_m)_{m > k}$. Thus $(U_s)_{s \ge 0}$ is a time-homogeneous continuous-time Markov chain on the finite state space $2^{V_D}$ with $U_0 = V_D$ and generator
$$
(\mathcal{L}\Phi)(U) := \frac{1}{X} \sum_{l \in S} \mathbb{E}_{D[U]}^{0, 0}\big[\Phi(U \setminus \mathcal{C}(\{l\})) - \Phi(U)\big].
$$
By the Kolmogorov forward equation for this finite-state chain, for every function $\Phi : [0, t] \times 2^{V_D} \to \mathbb{R}$ that is $C^1$ in $s$, $s \mapsto \mathbb{E}[\Phi(s, U_s)]$ is $C^1$ and $\frac{d}{ds}\mathbb{E}[\Phi(s, U_s)] = \mathbb{E}[\partial_s \Phi(s, U_s) + (\mathcal{L}\Phi(s, \cdot))(U_s)]$.

For $s \in [0, t]$, set $b_s := f - (t - s) E Q_t f \in \mathbb{R}^V$ and $e_s(U) := X^{-1} B_U b_s - Q_t f \in \mathbb{R}^V$; abbreviate $e_s := e_s(U_s) = L_s b_s - Q_t f$. Then $e_0 = L_0 f - t L_0 E Q_t f - Q_t f = 0$, $b_t = f$, and $\|b_s\|_\infty \le 1 + (t - s)\|Q_t\|_{\infty \to \infty} \le K_t$ by part (1). At a jump $U \mapsto U \setminus \mathcal{C}(\{l\})$, the increment is $\delta_l e_s(U) = -X^{-1}(\Delta_l B_U) b_s$. By the first identity in (6.14), writing $L_U := B_U / X$,
$$
\partial_s e_s(U) + (\mathcal{L} e_s)(U) = L_U E Q_t f - \frac{1}{X^2} \sum_{l \in S} (B_U)_{\cdot l} (B_U)_{l \cdot} b_s = L_U E Q_t f - L_U E L_U b_s = -L_U E e_s(U). \tag{6.17}
$$
Since $\Delta_l B_U \ge 0$ entrywise and $|b_s| \le K_t Y$, the second inequality in (6.14), Lemma 2.1(2), and Lemma 6.1 give, for every $i \in V$ and $U \subset V_D$,
$$
\frac{1}{X} \sum_{l \in S} \mathbb{E}_{D[U]}^{0, 0}\big[(\delta_l e_s(U))_i^2\big] \le \frac{K_t^2}{X^3} \sum_{l \in S} B_U(i, l)\, J_{D[U]}(i, l, Y, Y) \le \frac{K_t^2}{X^3} \sum_{l \in V} G_\beta(i, l)\, J_\beta(i, l, Y, Y) \le K_t^2 \xi_r.
$$
Using $(x + \delta)^2 - x^2 = 2 x \delta + \delta^2$ and (6.17), the forward equation for $\Phi(s, U) = e_s(U)_i^2$ yields, for every $i \in V$,
$$
\frac{d}{ds} \mathbb{E}[e_s(i)^2] \le -2\,\mathbb{E}\big[e_s(i)(L_s E e_s)(i)\big] + K_t^2 \xi_r. \tag{6.18}
$$
Summing (6.18) over $i \in S$ and using $L_s \succeq 0$ (so $\langle E e_s, L_s E e_s \rangle \ge 0$) gives $\frac{d}{ds}\mathbb{E}[\|E e_s\|_2^2] \le |S| K_t^2 \xi_r$. Integrating from $0$ to $s$ (since $e_0 = 0$) yields
$$
\mathbb{E}[\|E e_s\|_2^2] \le s |S| K_t^2 \xi_r \le t |S| K_t^2 \xi_r \qquad (0 \le s \le t). \tag{6.19}
$$

Now set $\alpha := \max_{0 \le s \le t} \max_{i \in S} (\mathbb{E}[e_s(i)^2])^{1/2} < \infty$ (each $s \mapsto \mathbb{E}[e_s(i)^2]$ is continuous on $[0, t]$). For a fixed $i \in S$, split $L_s = L_{s, n} + L_{s, f}$ at displacement $\rho_1 r$. Using $0 \le L_s(i, j) \le G_\beta(i, j)/X$, (6.6), Cauchy–Schwarz, (6.19), and $|S| \le 125 N$ (so $\frac{3}{4}|S|/N \le \frac{375}{4} < 100$):
$$
\mathbb{E}\big[|e_s(i)|\,|(L_{s, n} E e_s)(i)|\big] \le \sum_{\substack{j \in S \\ |j - i| \le \rho_1 r}} \frac{G_\beta(i, j)}{X}\,\mathbb{E}[|e_s(i) e_s(j)|] \le C_{\mathrm{lin}} \rho_1 \alpha^2 = \frac{\alpha^2}{4 t},
$$
$$
\mathbb{E}\big[|e_s(i)|\,|(L_{s, f} E e_s)(i)|\big] \le \frac{3 \sqrt{|S|}}{4 \rho_1^3 N}\,\mathbb{E}\big[|e_s(i)|\,\|E e_s\|_2\big] \le \frac{3 |S|}{4 N} \frac{\sqrt{t} K_t \sqrt{\xi_r}}{\rho_1^3}\,\alpha \le \frac{100 \sqrt{t} K_t \sqrt{\xi_r}}{\rho_1^3}\,\alpha.
$$
Integrating (6.18) from $0$ to any $s_0 \in [0, t]$ and taking the maximum over $i \in S$ and $s_0 \in [0, t]$ gives
$$
\alpha^2 \le \frac{1}{2} \alpha^2 + \frac{200 t^{3/2} K_t \sqrt{\xi_r}}{\rho_1^3}\,\alpha + t K_t^2 \xi_r \implies \alpha^2 \le \frac{400 t^{3/2} K_t \sqrt{\xi_r}}{\rho_1^3}\,\alpha + 2 t K_t^2 \xi_r.
$$
By the quadratic bound $y^2 \le b_0 y + c_0 \implies y \le b_0 + \sqrt{c_0}$, with $\rho_1^{-3} = 64 C_{\mathrm{lin}}^3 t^3$ and $t \ge 1$,
$$
\alpha \le 400 \cdot 64 C_{\mathrm{lin}}^3 t^{9/2} K_t \sqrt{\xi_r} + \sqrt{2 t}\, K_t \sqrt{\xi_r} \le (400 \cdot 64 + 2) C_{\mathrm{lin}}^3 t^5 K_t \sqrt{\xi_r} \le 30000 C_{\mathrm{lin}}^3 t^5 K_t \sqrt{\xi_r}.
$$
Hence $t \alpha \le 30000 C_{\mathrm{lin}}^3 \cdot 10^{81} t^{11} \sqrt{\xi_r} \le 10^{156} t^{11} \sqrt{\xi_r}$. Finally, for any $v \in V$, integrating $\frac{d}{ds}\mathbb{E}[e_s(v)] = -\mathbb{E}[(L_s E e_s)(v)]$ from $0$ to $t$ and using $0 \le L_s(v, z) \le B(v, z)/X$ and $\mathbb{E}[|e_s(z)|] \le \alpha$ ($z \in S$) gives
$$
|\mathbb{E}[e_t(v)]| \le \int_0^t \sum_{z \in S} \frac{B(v, z)}{X}\,\mathbb{E}[|e_s(z)|]\,ds \le t \alpha\,\frac{B(v, Y)}{X}.
$$
Multiplying by $X$ and recalling $X e_t(v) = (B_t f)_v - (P_t^D f)_v$ yields (6.16). $\square$

### 6.5. Quantitative noisy-prediction comparison across the cut

**Proposition 6.7 (Quantitative cut-and-restore bound; refining [Hua26, Thm. 10.1]).** *In the setting of Section 6.2, let $t \ge 1$ and $\eta_Q \in (0, 1]$, put $K_t := 10^{81} t^5$, $\rho_1 := (4 C_{\mathrm{lin}} t)^{-1}$, $\rho_2 := \eta_Q / (C_{\mathrm{lin}} K_t)$, and assume $\rho_1 r \ge 2$ and $\rho_2 r \ge 2$. Then for every $f \in \mathbb{R}^V$ with $0 \le f \le Y$ entrywise, every $n \ge 5r$, and every $h' \in [1/4, 1/2]$ (with $\Omega_r$ bounded uniformly in $n$ and $h'$ by Proposition 6.4),*
$$
\frac{P_t^{D_0}(f, f) - P_t^{D_1}(f, f)}{N X} \le \mathcal{E}_{10}, \tag{6.20}
$$
*where*
$$
\mathcal{E}_{10} := 2 t K_t^2 \Omega_r + 2 \cdot 729 C_V^2 t^2 K_t^2 \eta_Q + \frac{2 C_{\mathrm{lin}}^3 t^2 K_t^6}{\eta_Q^3}\,\delta_r + 2 \cdot 729 C_V \cdot 10^{156} K_t t^{11} \sqrt{\xi_r}. \tag{6.21}
$$

*Proof.* At each $\lambda \in [0, 1]$, write $G = G_\lambda|_V$, $P_t = P_t^{D_\lambda}$, $Q_t = P_t / X$, and $W_t = f - \frac{t}{X} E P_t f = f - t E Q_t f$ (note $W_t$ depends only on $\lambda$). By (4.5), (6.1), and (6.7),
$$
\frac{P_t^{D_1}(f, f) - P_t^{D_0}(f, f)}{N X} = \int (W_t)_a (W_t)_z \, d\nu.
$$
Put $r_a(C) := f_a e^{-t |C \cap S| / X} \in [0, 1]$ and $r_z(C') := f_z e^{-t |C' \cap S| / X} \in [0, 1]$. Since $\nu$ is invariant under $(u, a, C) \leftrightarrow (v, z, C')$, we have $\int (W_t)_a r_z(C')\,d\nu = \int r_a(C) (W_t)_z\,d\nu$, so
$$
\int \big[(W_t)_a (W_t)_z - r_a(C) r_z(C')\big]\,d\nu = \int \big[(W_t)_a + r_a(C)\big]\big[(W_t)_z - r_z(C')\big]\,d\nu. \tag{6.22}
$$
By Proposition 6.6(1), $\|W_t\|_\infty \le 1 + t \|Q_t\|_{\infty \to \infty} \le K_t$, so $|(W_t)_a + r_a(C)| \le K_t + 1 \le 2 K_t$.

For $H = D_\lambda[\Lambda_n \setminus C]$ (with $B = G_H|_V$, $Q_t^H = P_t^H / X$, $D_C = G - B$), set $W_t^H := f - \frac{t}{X} E P_t^H f$. We claim the resolvent identity
$$
P_t - P_t^H = \left(I_V - \frac{t}{X} P_t^H E\right) D_C \left(I_V - \frac{t}{X} E P_t\right).
$$
Indeed, by Lemma 4.1(1), multiplying the right-hand side on the left by $I_V + \frac{t}{X} B E$ and on the right by $I_V + \frac{t}{X} E G$ gives $D_C$, while multiplying the left-hand side gives $(I_V + \frac{t}{X} B E) G - B (I_V + \frac{t}{X} E G) = G - B = D_C$; invertibility of both outer factors yields the claim. Consequently, $W_t - W_t^H = -\frac{t}{X} E (P_t - P_t^H) f = -t E (I_V - t Q_t^H E) (D_C / X) W_t$. Since $D_C \ge 0$ entrywise and $|W_t| \le K_t Y$, we have $|(D_C W_t)_w| / X \le K_t \ell_C(w)$, so for every $z \in V$,
$$
|(W_t - W_t^H)_z| \le t K_t\,\mathbf{1}_{z \in S}\,\ell_C(z) + t^2 K_t \sum_{w \in V} |Q_t^H(z, w)|\,\ell_C(w).
$$
Split $(W_t)_z - r_z(C') = (W_t - W_t^H)_z + ((W_t^H)_z - r_z(C'))$ in (6.22). For the first piece, apply Proposition 6.6(2) to $Q_t^H$, multiply by $2 K_t$, and integrate against $\nu$:
- The $\mathbf{1}_{z \in S} \ell_C(z)$ term gives $2 t K_t^2 \Omega_r$.
- The $R_t(z, w)$ term satisfies $\sum_{w \in V} R_t(z, w) \ell_C(w) \le \eta_Q C_V$, so integrating against $\nu$ ($\nu(1) \le 729 C_V$) gives at most $2 \cdot 729 C_V^2 t^2 K_t^2 \eta_Q$.
- The constant term $\frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3 N}$ gives, by (6.9) with $\kappa_0 \equiv 1/N$ and $Y \le Y_5$, at most $2 t^2 K_t^2 \cdot \frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3} \cdot \frac{J_\beta(Y, Y, Y, Y)}{N^2 X^2} \le \frac{2 C_{\mathrm{lin}}^3 t^2 K_t^6}{\eta_Q^3} \delta_r$.

For the second piece, hold $(\lambda, e, (u, v), a, C)$ fixed (note $(W_t)_a + r_a(C)$ does not depend on $(z, C')$, and $v \in S \subset V$). By Lemma 4.1(1), $\sum_{z \in V} B(v, z) (W_t^H)_z = (B(I_V - \frac{t}{X} E P_t^H) f)_v = (P_t^H f)_v$ (since $(I_V + \frac{t}{X} B E) P_t^H = B$). Therefore Proposition 6.6(3) applied to $H$ gives
$$
\left| \sum_{z \in V} B(v, z)\,\mathbb{E}_H^{vz, 0}\big[(W_t^H)_z - r_z(C')\big] \right| = \left| (P_t^H f)_v - \sum_{z \in V} B(v, z) f_z\,\mathbb{E}_H^{vz, 0}\!\left[e^{-t |C' \cap S| / X}\right] \right| \le 10^{156} t^{11} \sqrt{\xi_r}\, B(v, Y).
$$
Multiplying by $|(W_t)_a + r_a(C)| \le 2 K_t$ and integrating over $(\lambda, e, (u, v), a, C)$ (using $\frac{\beta}{NX} \int_0^1 d\lambda \sum_e \sum_{(u,v)} \sum_{a \in V} G_\lambda(u, a) \mathbb{E}^{ua, 0}[B(v, Y)] = \nu(1) \le 729 C_V$) contributes at most $2 \cdot 729 C_V \cdot 10^{156} K_t t^{11} \sqrt{\xi_r}$. Hence the absolute value of (6.22) is at most $\mathcal{E}_{10}$. Since $f \ge 0$ implies $\int r_a(C) r_z(C')\,d\nu \ge 0$, (6.20) follows. $\square$

---

## 7. Quantitative locality, slow-growth lemma, and proof of Theorem 1.2

### 7.1. One-dimensional Stieltjes reciprocal and tail bound

**Lemma 7.1 (Stieltjes reciprocal and off-diagonal Fourier coefficients).** *Let $\beta \in (0, \beta_c)$ and $m_0 > 0$ be as in Lemma 3.3. For every $p_\perp \in [-\pi, \pi]^2$, there exist $A(p_\perp) > 0$, $B(p_\perp) \ge 0$, and a nonnegative Borel measure $\gamma_{p_\perp}$ on $[m_0, \infty)$ with $\int_{[m_0, \infty)} \tau^{-1}\,d\gamma_{p_\perp}(\tau) < \infty$ such that for all $k_1 \in [-\pi, \pi]$,*
$$
\frac{1}{\widehat{G}_\beta(k_1, p_\perp)} = A(p_\perp) + B(p_\perp) E_1(k_1) + \int_{[m_0, \infty)} \frac{E_1(k_1)}{E_1(k_1) + \tau}\,d\gamma_{p_\perp}(\tau). \tag{7.1}
$$
*Moreover, for every integer $n$ with $|n| \ge 2$,*
$$
c_n(p_\perp) := \int_{-\pi}^\pi \frac{e^{i n k_1}}{\widehat{G}_\beta(k_1, p_\perp)} \frac{dk_1}{2\pi} = -\int_{[m_0, \infty)} K_\tau(n)\,d\gamma_{p_\perp}(\tau) \le 0, \tag{7.2}
$$
*where for $\tau > 0$,*
$$
K_\tau(n) := \sqrt{\frac{\tau}{\tau + 4}}\,\lambda_\tau^{|n|} > 0, \qquad \lambda_\tau := \frac{2}{2 + \tau + \sqrt{\tau(\tau + 4)}} = e^{-a_\tau} \in (0, 1),
$$
*and $a_\tau > 0$ is the unique positive solution of $2 \sinh(a_\tau / 2) = \sqrt{\tau}$.*

*Proof.* Fix $p_\perp \in [-\pi, \pi]^2$. By Lemma 3.3, $\widehat{G}_\beta(k_1, p_\perp) = F(E_1(k_1))$ where $F(s) := c_0 + \int_{[m_0, \infty)} \frac{d\rho(m)}{s + m}$ for $s \ge 0$, with $c_0 \ge 0$ and $\int m^{-1}\,d\rho(m) < \infty$. By Lemma 3.1(2), $F(0) = \widehat{G}_\beta(0, p_\perp) > 0$. Let $\tilde{\rho}$ be the finite nonnegative Borel measure on $[0, 1/m_0]$ given by $c_0 \delta_0$ plus the pushforward of $m^{-1}\,d\rho(m)$ under $u = 1/m \in (0, 1/m_0]$; then $F(s) = \int_{[0, 1/m_0]} (1 + s u)^{-1}\,d\tilde{\rho}(u)$ and $\tilde{\rho}([0, 1/m_0]) = F(0) > 0$.

For each integer $N_1 \ge 1$, partition $(0, 1/m_0]$ into $I_j := (\frac{j-1}{N_1 m_0}, \frac{j}{N_1 m_0}]$ ($1 \le j \le N_1$), move the mass $\tilde{\rho}(I_j)$ to the right endpoint $u_j := \frac{j}{N_1 m_0}$, and set $c_{0, N_1} := c_0 + 1/N_1 > 0$. Retaining only those $j$ with $\tilde{\rho}(I_j) > 0$ and ordering $m_r = 1/u_j$ in increasing order $m_0 \le m_1 < m_2 < \cdots < m_k$ (with $k \ge 0$ and $w_r := m_r \tilde{\rho}(I_j) > 0$), define
$$
F_{N_1}(z) := c_{0, N_1} + \sum_{r=1}^k \frac{w_r}{z + m_r}.
$$
Since $u \mapsto (1 + su)^{-1}$ is $s$-Lipschitz on $[0, 1/m_0]$ for every $s \ge 0$, $|F_{N_1}(s) - F(s)| \le \frac{1}{N_1} + \frac{s}{N_1 m_0} F(0) \to 0$ as $N_1 \to \infty$.

If $k = 0$, set $\sigma_{N_1} := 0$, so $1/F_{N_1}(s) = 1/F_{N_1}(0) + \int_{[0, 1/m_0]} \frac{s}{1 + sv}\,d\sigma_{N_1}(v)$. If $k \ge 1$, write $F_{N_1}(z) = P(z)/Q(z)$ where $Q(z) = \prod_{r=1}^k (z + m_r)$ and $P$ is a polynomial of degree $k$ with leading coefficient $c_{0, N_1} > 0$. On each interval $(-m_{r+1}, -m_r)$ ($1 \le r \le k - 1$), $F_{N_1}(x) \to +\infty$ as $x \downarrow -m_{r+1}$ and $F_{N_1}(x) \to -\infty$ as $x \uparrow -m_r$; on $(-\infty, -m_k)$, $F_{N_1}(x) \to c_{0, N_1} > 0$ as $x \to -\infty$ and $F_{N_1}(x) \to -\infty$ as $x \uparrow -m_k$. By the intermediate value theorem, $P$ has $k$ distinct (hence simple) real roots $-\tau_k < -m_k < \cdots < -m_2 < -\tau_1 < -m_1 \le -m_0$, which are all roots of $P$. Since $F'_{N_1}(x) = -\sum_{r=1}^k w_r / (x + m_r)^2 < 0$ at each $x = -\tau_r$, partial-fraction decomposition of the strictly proper rational function $1/F_{N_1}(z) - 1/c_{0, N_1}$ gives
$$
\frac{1}{F_{N_1}(z)} = \frac{1}{c_{0, N_1}} - \sum_{r=1}^k \frac{\alpha_r}{z + \tau_r}, \qquad \alpha_r := \frac{-1}{F'_{N_1}(-\tau_r)} > 0.
$$
Subtracting the value at $z = 0$ yields, for all $s \ge 0$,
$$
\frac{1}{F_{N_1}(s)} = \frac{1}{F_{N_1}(0)} + \sum_{r=1}^k \frac{\alpha_r}{\tau_r} \frac{s}{s + \tau_r} = \frac{1}{F_{N_1}(0)} + \int_{[0, 1/m_0]} \frac{s}{1 + s v}\,d\sigma_{N_1}(v),
$$
where $\sigma_{N_1} := \sum_{r=1}^k (\alpha_r / \tau_r^2) \delta_{1/\tau_r}$ is a finite nonnegative Borel measure on $[0, 1/m_0]$. Evaluating at $s = 1$ gives $(1 + 1/m_0)^{-1} \sigma_{N_1}([0, 1/m_0]) \le 1/F_{N_1}(1) \to 1/F(1) < \infty$ (as $F(1) \ge F(0)/(1 + 1/m_0) > 0$). By Helly's selection theorem, a subsequence of $\sigma_{N_1}$ converges weakly to a finite nonnegative Borel measure $\sigma$ on $[0, 1/m_0]$. Since $v \mapsto s/(1 + sv)$ is continuous on $[0, 1/m_0]$, passing to the limit gives $1/F(s) = 1/F(0) + \int_{[0, 1/m_0]} \frac{s}{1 + sv}\,d\sigma(v)$ for all $s \ge 0$. Setting $A(p_\perp) := 1/F(0) > 0$, $B(p_\perp) := \sigma(\{0\}) \ge 0$, and letting $\gamma_{p_\perp}$ be the pushforward of $v^{-1}\,d\sigma(v)|_{(0, 1/m_0]}$ under $\tau = 1/v \in [m_0, \infty)$ gives $\int_{[m_0, \infty)} \tau^{-1}\,d\gamma_{p_\perp}(\tau) = \sigma((0, 1/m_0]) < \infty$ and (7.1) at $s = E_1(k_1)$.

For (7.2), let $|n| \ge 2$. Since $E_1(k_1) = 2 - e^{i k_1} - e^{-i k_1}$, the $A + B E_1(k_1)$ term integrates against $e^{i n k_1}$ to $0$. Because $0 \le \frac{E_1(k_1)}{E_1(k_1) + \tau} \le \frac{4}{\tau} \in L^1(\gamma_{p_\perp})$, Fubini's theorem applies. Writing $\frac{E_1}{E_1 + \tau} = 1 - \frac{\tau}{E_1 + \tau}$ and noting $\int_{-\pi}^\pi e^{i n k_1}\,dk_1 = 0$, check that $\lambda_\tau = e^{-a_\tau}$ satisfies $\lambda_\tau^{-1} + \lambda_\tau - 2 = 4\sinh^2(a_\tau / 2) = \tau$ and $\lambda_\tau^{-1} - \lambda_\tau = 2\sinh a_\tau = 4\sinh(a_\tau/2)\cosh(a_\tau/2) = \sqrt{\tau(\tau + 4)}$ (and solving $\lambda^2 - (2+\tau)\lambda + 1 = 0$ for $\lambda \in (0, 1)$ gives $\lambda_\tau = \frac{2 + \tau - \sqrt{\tau(\tau+4)}}{2} = \frac{2}{2 + \tau + \sqrt{\tau(\tau+4)}}$). Hence $\sum_{m \in \mathbb{Z}} \lambda_\tau^{|m|} e^{-i m k_1} = \frac{\sqrt{\tau(\tau+4)}}{E_1(k_1) + \tau}$ uniformly in $k_1$, so $\int_{-\pi}^\pi \frac{\tau}{E_1(k_1) + \tau} e^{i n k_1}\,\frac{dk_1}{2\pi} = \sqrt{\frac{\tau}{\tau+4}}\,\lambda_\tau^{|n|} = K_\tau(n)$. This yields (7.2). $\square$

**Lemma 7.2 (Explicit 1D tail bound for $G_\beta^{-1}$).** *Let $\beta \in [1/6, \beta_c)$, let $r \ge 128$ be an integer with $X := X_r \ge 720$, and let $T \ge 4$ be real. Let $\phi : \mathbb{Z} \to \mathbb{C}$ satisfy $\operatorname{supp} \phi \subset [-r/2, r/2]$ and $\|\phi\|_1 \le 2$. For any $p_\perp = (q_2 / r, q_3 / r) \in [-\pi, \pi]^2$, put*
$$
h(n) := \int_{-\pi}^\pi \frac{\widehat{\phi}(k_1)}{\widehat{G}_\beta(k_1, p_\perp)} e^{i n k_1} \frac{dk_1}{2\pi} \qquad (n \in \mathbb{Z}).
$$
*Then*
$$
\left(\sum_{|n| > T r} |h(n)|^2\right)^{1/2} \le \frac{13000}{T^{1/2} r^{1/2} X}\,(1 + q_2^2)(1 + q_3^2). \tag{7.3}
$$

*Proof.* We have $h(n) = \sum_{|j| \le r/2} \phi(j) c_{n - j}(p_\perp)$. If $|n| > T r$ and $|j| \le r/2$, then $|n - j| > (T - 1/2) r \ge \frac{7}{8} T r$ (since $T \ge 4$), so $|n - j| \ge m_* := \lfloor \frac{7}{8} T r \rfloor + 1 > \frac{7}{8} T r \ge 448 \ge 2$. Since $c_{-m} = c_m$ and $\gamma_{p_\perp}$ is $\sigma$-finite (as $\int \tau^{-1}\,d\gamma_{p_\perp} < \infty$), the triangle inequality, (7.2), and Minkowski's integral inequality yield
$$
\left(\sum_{|n| > T r} |h(n)|^2\right)^{1/2} \le \|\phi\|_1 \left(2 \sum_{m = m_*}^\infty |c_m(p_\perp)|^2\right)^{1/2} \le 2 \int_{[m_0, \infty)} S(\tau)\,d\gamma_{p_\perp}(\tau),
$$
where $S(\tau) := (2 \sum_{m = m_*}^\infty K_\tau(m)^2)^{1/2}$. Put $s_0 := E_1(1/r) = 4\sin^2(1/(2r))$. Since $\frac{1}{2r} \le \frac{1}{2}$, $\sin(\frac{1}{2r}) \ge \frac{23}{48 r}$, so $s_0 \ge 4(\frac{23}{48})^2 r^{-2} > \frac{1}{2 r^2}$ and $\frac{s_0 + \tau}{s_0} \le 1 + 2 r^2 \tau$. We verify that $(1 + 2 r^2 \tau) S(\tau) \le 13 (T r)^{-1/2}$ for every $\tau > 0$:
- *Case $0 < \tau \le 4$:* Using $1 - \lambda_\tau^2 = \lambda_\tau(\lambda_\tau^{-1} - \lambda_\tau) = \lambda_\tau \sqrt{\tau(\tau + 4)}$, we have
  $$
  S(\tau)^2 = \frac{2 \tau}{\tau + 4} \frac{\lambda_\tau^{2 m_*}}{1 - \lambda_\tau^2} = \frac{2 \sqrt{\tau}}{(\tau + 4)^{3/2}} \lambda_\tau^{2 m_* - 1} \le \frac{\sqrt{\tau}}{4} \lambda_\tau^{2 m_* - 1},
  $$
  so $S(\tau) \le \frac{1}{2} \tau^{1/4} \lambda_\tau^{m_* - 1/2}$. Since $\sinh(a_\tau / 2) = \sqrt{\tau}/2 \le 1 < \sinh(1)$, we have $a_\tau / 2 < 1$, and since $\cosh(1) < 2$, $\frac{\sqrt{\tau}}{2} = \sinh(a_\tau / 2) \le \frac{a_\tau}{2} \cosh(1) < a_\tau$. Also $m_* - \frac{1}{2} > \frac{7}{8} T r - \frac{1}{2} > \frac{1}{2} T r$, so $a_\tau (m_* - \frac{1}{2}) \ge y := \frac{\sqrt{\tau} T r}{4} > 0$. Then $\tau^{1/4} = 2 y^{1/2} (T r)^{-1/2}$ and $r^2 \tau = 16 y^2 / T^2 \le y^2$ (since $T \ge 4$). Using $y^{1/2} e^{-y} \le (1 + y) e^{-y} \le 1$ and $y^{5/2} e^{-y} \le \max(1, y^3 e^{-y}) \le 6$ (as $e^y \ge y^3 / 6$ for $y \ge 1$), we obtain
  $$
  (1 + 2 r^2 \tau) S(\tau) \le (T r)^{-1/2} (1 + 2 y^2) y^{1/2} e^{-y} \le (1 + 12)(T r)^{-1/2} = 13 (T r)^{-1/2}.
  $$
- *Case $\tau > 4$:* Here $\lambda_\tau = \frac{2}{2 + \tau + \sqrt{\tau(\tau+4)}} < \frac{1}{\tau}$ and $K_\tau(m) < \tau^{-m}$, so $S(\tau) \le \sqrt{2}\,\tau^{-m_*} / \sqrt{1 - \tau^{-2}} \le \frac{4\sqrt{2}}{\sqrt{15}} \tau^{-m_*} < 2 \tau^{-m_*}$ (since $32/15 < 4$). Also $1 + 2 r^2 \tau \le 3 r^2 \tau$, so $(1 + 2 r^2 \tau) S(\tau) \le 6 r^2 \tau^{-(m_* - 1)} \le 6 r^2 2^{-2(m_* - 1)}$. Put $n_0 := \lfloor T r \rfloor \ge 512$. Since $m_* - 1 > \frac{7}{8} T r - 1 > \frac{1}{2} T r$ (as $\frac{3}{8} T r \ge 192$), we have $2(m_* - 1) > T r \ge n_0$. Since $r \le T r / 4$ and $T r < n_0 + 1 \le \frac{513}{512} n_0$, we have $r^2 (T r)^{1/2} \le \frac{1}{16} (T r)^{5/2} < n_0^{5/2}$ (as $(513/512)^5 < 16^2$). For $n_0 \ge 512$, $2^{n_0} \ge \binom{n_0}{4} \ge \frac{n_0^4}{24}(\frac{509}{512})^3 > \frac{n_0^4}{30} > 9 n_0^{5/2}$ (as $512^3 > 270^2$). Hence $(1 + 2 r^2 \tau) S(\tau) (T r)^{1/2} < 6 n_0^{5/2} 2^{-n_0} < 1 < 13$.

Finally, by (7.1) at $k_1 = 1/r$ and Proposition 3.5(4),
$$
\int_{[m_0, \infty)} \frac{s_0}{s_0 + \tau}\,d\gamma_{p_\perp}(\tau) \le \frac{1}{\widehat{G}_\beta(1/r, p_\perp)} = \frac{u_r(1, q_2, q_3)}{X} \le \frac{480}{X}(1 + q_2^2)(1 + q_3^2).
$$
Since $2 \cdot 13 \cdot 480 = 12480 < 13000$, (7.3) follows. $\square$

### 7.2. Test functions, norm bounds, and exterior-box tail

Fix $\beta \in [1/6, \beta_c)$ and a dyadic integer $r \ge 128$ with $X := X_r \ge 720$; put $N := r^3$ and $m := r / 32 \in \mathbb{Z}_{\ge 4}$. For any integer $a \ge 1$, let $U_a(n) := (2a + 1)^{-1} \mathbf{1}_{|n| \le a}$ on $\mathbb{Z}$, whose Fourier transform is $\widehat{U}_a(k) = \frac{\sin((2a+1)k/2)}{(2a+1)\sin(k/2)}$ ($\widehat{U}_a(0) = 1$, real, even, $|\widehat{U}_a(k)| \le 1$). Define the 5-fold discrete convolution $\psi := U_m^{*5}$ on $\mathbb{Z}$, and set
$$
b_1 := \psi, \qquad d_1 := \psi(\cdot - 2r), \qquad b_2 := \psi(\cdot + 4m) - \psi(\cdot - 4m),
$$
$$
b := b_1 \otimes b_2 \otimes b_2, \qquad d := d_1 \otimes b_2 \otimes b_2 \qquad \text{on } \mathbb{Z}^3.
$$
Because $\frac{1}{204} < \widehat{G}_\beta(k) \le \chi(\beta) < \infty$ is continuous, real, and even, the convolution operator $G_\beta$ is bounded, self-adjoint, and strictly positive with bounded inverse on $\ell^2(\mathbb{Z}^3)$, and $\langle u, w \rangle_G = \langle u, G_\beta * w \rangle_{\ell^2}$ is an inner product equivalent to $\ell^2(\mathbb{Z}^3)$. Define $v_b := G_\beta^{-1} b$ and $v_d := G_\beta^{-1} d$ in $\ell^2(\mathbb{Z}^3)$, i.e., $v_b(x) = \int_{[-\pi, \pi]^3} \frac{\widehat{b}(k)}{\widehat{G}_\beta(k)} e^{i k \cdot x}\,\frac{dk}{(2\pi)^3}$ (real-valued since $b$ is real and $\widehat{G}_\beta$ is real and even). For an integer $L \ge 4$ and $k \in \mathbb{Z}_{\ge 0}$, define the anisotropic boxes
$$
B_L := ([-Lr, Lr]^2 \times [-L^4 r, L^4 r]) \cap \mathbb{Z}^3, \qquad B_{L, k} := ([-Lr, Lr]^2 \times [-2^{k+1} L^4 r, 2^{k+1} L^4 r]) \cap \mathbb{Z}^3.
$$

**Lemma 7.3 (Test-function estimates and exterior-box tail).** *In the setting above, put $C_{v, \infty} := 10^{17}$, $C_{v, \nabla} := 10^{19}$, $C_{v, 2}^2 := 2 \times 10^{29}$, $C_{v, G} := 10^9$, and $C_{rb} := 10^{17}$. Then:*
1. *$b_1, d_1 \ge 0$, $\|b_1\|_1 = \|d_1\|_1 = 1$, $\|b_2\|_1 \le 2$, $\operatorname{supp} b_1 \subset [-r/4, r/4]$, $\operatorname{supp} d_1 \subset [\frac{7}{4} r, \frac{9}{4} r]$, $\operatorname{supp} b_2 \subset [-\frac{9}{32} r, \frac{9}{32} r] \subset [-r/2, r/2]$, $\operatorname{supp} b \subset \{|x| < r/2\}$, and $\operatorname{supp} d \subset \{x_1 \ge \frac{7}{4} r\}$. For all $x \in \operatorname{supp} b_1$ and $y \in \operatorname{supp} d_1$, $y - x \in [\frac{3}{2} r, \frac{5}{2} r]$.*
2. *We have $\widehat{\psi}(0) = 1$, and for all $q \in [-\pi r, \pi r] \setminus \{0\}$, $|\widehat{\psi}(q/r)| \le \min(1, (51/|q|)^5)$. For all $q \in [-\pi r, \pi r]$, $|\widehat{b}_2(q/r)|^2 w_r(0, q, 0) \le 1000\,|\widehat{\psi}(q/r)|^2$ (with $0$ at $q = 0$). For all $q \in [-1, 1]$, $|\widehat{b}_2(q/r)| \ge |q| / 5$.*
3. *We have $\|v_b\|_\infty \le \frac{C_{v, \infty}}{N X}$, $\max_{1 \le j \le 3} \|v_b(\cdot + e_j) - v_b\|_\infty \le \frac{C_{v, \nabla}}{r N X}$, $\|v_b\|_2^2 \le \frac{C_{v, 2}^2}{N X^2}$, and $\|v_d\|_G = \|v_b\|_G \le \frac{C_{v, G}}{\sqrt{N X}}$.*
4. *For every integer $L \ge 4$ and $k \in \mathbb{Z}_{\ge 0}$, $\max_{x \in B_{L, k}} \sum_{y \in B_{L, k}} G_\beta(x, y) \le 7 \times 10^5 (k + 1) L^3 X$ (in particular, $\max_{x \in B_L} \sum_{y \in B_L} G_\beta(x, y) \le 7 \times 10^5 L^3 X$). Moreover, $r_b := v_b \mathbf{1}_{\mathbb{Z}^3 \setminus B_L}$ satisfies*
   $$
   \|r_b\|_G \le \frac{C_{rb}}{\sqrt{L N X}}. \tag{7.4}
   $$

*Proof.* (1) Since $\operatorname{supp} \psi \subset [-5m, 5m] = [-\frac{5}{32} r, \frac{5}{32} r]$, the support inclusions follow from $\frac{5}{32} < \frac{1}{4}$, $2 - \frac{5}{32} > \frac{7}{4}$, $2 + \frac{5}{32} < \frac{9}{4}$, and $\frac{9}{32} < \frac{1}{2}$; the $\ell^1$ bounds and $y - x \in [\frac{7}{4} r - \frac{1}{4} r, \frac{9}{4} r + \frac{1}{4} r] = [\frac{3}{2} r, \frac{5}{2} r]$ are immediate.

(2) For $0 < |q| \le \pi r$, Jordan's inequality gives $|\sin(q/(2r))| \ge |q|/(\pi r)$, and $2m + 1 > 2m = r/16$, so $|\widehat{U}_m(q/r)| \le \frac{16\pi}{|q|} < \frac{51}{|q|}$; raising to the fifth power gives $|\widehat{\psi}(q/r)| \le \min(1, (51/|q|)^5)$. Since $4m = r/8$, $\widehat{b}_2(q/r) = 2 i \sin(q/8) \widehat{\psi}(q/r)$, so $|\widehat{b}_2(q/r)| \le \min(2, |q|/4) |\widehat{\psi}(q/r)|$ (and $\widehat{b}_2(0) = 0$). By Proposition 3.5(5), $|\widehat{b}_2(q/r)|^2 w_r(0, q, 0) / |\widehat{\psi}(q/r)|^2$ (when $\widehat{\psi} \ne 0$) is at most $\frac{612}{16} < 1000$ for $0 < |q| < \pi/2$ and at most $4 \cdot 248 = 992 < 1000$ for $|q| \ge \pi/2$. For $0 < |q| \le 1$, $u := (2m+1)|q|/(2r) \le \frac{3m}{64 m} = \frac{3}{64} < \frac{1}{20}$, so $\widehat{U}_m(q/r) \ge \frac{\sin u}{u} \ge 1 - \frac{1}{6 \cdot 400} > \frac{99}{100}$ and $\widehat{\psi}(q/r) > (\frac{99}{100})^5 > \frac{9}{10}$; also $|\sin(q/8)| \ge \frac{|q|}{8}(1 - \frac{1}{6 \cdot 64}) > \frac{99}{100}\frac{|q|}{8}$. Hence $|\widehat{b}_2(q/r)| \ge \frac{1}{4} \cdot \frac{99}{100} \cdot \frac{9}{10} |q| > \frac{|q|}{5}$ (and trivially at $q = 0$).

(3) With $B_0 := 51$, integrating $\min(1, (B_0/q)^5)$ and $\min(1, (B_0/q)^{10})$ explicitly on $[0, B_0]$ and $[B_0, \infty)$ gives (checked in `verify.py`)
$$
\int_{-\pi r}^{\pi r} (1 + q^2) |\widehat{\psi}(q/r)| \frac{dq}{2\pi} \le \frac{1}{\pi}\left(B_0 + \frac{B_0^3}{3} + \frac{B_0}{4} + \frac{B_0^3}{2}\right) < 4 \times 10^4 =: I_0,
$$
$$
\int_{-\pi r}^{\pi r} |q|(1 + q^2) |\widehat{\psi}(q/r)| \frac{dq}{2\pi} \le \frac{1}{\pi}\left(\frac{B_0^2}{2} + \frac{B_0^4}{4} + \frac{B_0^2}{3} + B_0^4\right) < 3 \times 10^6 =: I_1,
$$
$$
\int_{-\pi r}^{\pi r} (1 + q^2)^2 |\widehat{\psi}(q/r)|^2 \frac{dq}{2\pi} \le \frac{1}{\pi}\left(B_0 + \frac{2 B_0^3}{3} + \frac{B_0^5}{5} + \frac{B_0}{9} + \frac{2 B_0^3}{7} + \frac{B_0^5}{5}\right) < 5 \times 10^7 =: I_2.
$$
Substituting $k = q/r$ ($dk = N^{-1} dq$), using Proposition 3.5(4) ($u_r(q) \le 240 \prod_{i=1}^3 (1 + q_i^2)$), $|\widehat{b}(q/r)| \le 4 \prod_{i=1}^3 |\widehat{\psi}(q_i/r)|$, $|e^{i q_j / r} - 1| \le |q_j| / r$, and $|\widehat{\psi}|^2 \le |\widehat{\psi}|$ (for $\|v_b\|_G^2 = \int |\widehat{b}(k)|^2 / \widehat{G}_\beta(k)\,\frac{dk}{(2\pi)^3}$):
$$
\|v_b\|_\infty \le \frac{240 \cdot 4 I_0^3}{N X} < \frac{C_{v, \infty}}{N X}, \qquad \|v_b(\cdot + e_j) - v_b\|_\infty \le \frac{240 \cdot 4 I_0^2 I_1}{r N X} < \frac{C_{v, \nabla}}{r N X},
$$
$$
\|v_b\|_2^2 \le \frac{240^2 \cdot 16 I_2^3}{N X^2} < \frac{C_{v, 2}^2}{N X^2}, \qquad \|v_b\|_G^2 \le \frac{240 \cdot 16 I_0^3}{N X} < \frac{C_{v, G}^2}{N X}.
$$
Since $d = b(\cdot - 2r e_1)$, $|\widehat{d}| = |\widehat{b}|$, so $\|v_d\|_G = \|v_b\|_G$.

(4) For $x \in B_{L, k}$, $B_{L, k} - x \subset [-2Lr, 2Lr]^2 \times [-2^{k+2} L^4 r, 2^{k+2} L^4 r]$. The subset $\{|z_3| \le 2 L r\} \subset \Lambda_{2Lr}$ contributes $X_{2Lr} \le 8000 \cdot 4 L^2 X = 32000 L^2 X \le 32000 L^3 X$ by Proposition 3.5(2). For each $z_3$ with $j := |z_3| \in \{2Lr + 1, \dots, 2^{k+2} L^4 r\}$, there are $(4Lr + 1)^2 \le 25 L^2 r^2$ pairs $(z_1, z_2)$, and Lemma 3.1(1) plus Proposition 3.5(2) give $G_\beta(z) \le g(j) \le \frac{3}{4} X_j / j^3 \le \frac{3}{4} \cdot 8000 X / (r^2 j) = \frac{6000 X}{r^2 j}$. Summing over both signs of $z_3$ and using $\sum_{j = 2Lr + 1}^{2^{k+2} L^4 r} j^{-1} \le \int_{2Lr}^{2^{k+2} L^4 r} u^{-1}\,du = (k + 1)\ln 2 + 3 \ln L$, note that $\ln 2 < 1$ and $2L - 1 - 3\ln L > 0$ for all $L \ge 4$ (at $L = 4$, $1 + 3\ln 4 < 8$; derivative $2 - 3/L > 0$), so $(k + 1)\ln 2 + 3\ln L \le (k + 1)(1 + 3\ln L) < 2(k + 1) L$. Hence the second part is at most $2 \cdot 25 \cdot 6000 L^2 X \cdot 2(k + 1) L = 6 \times 10^5 (k + 1) L^3 X$, and the total row sum is at most $(32000 + 6 \times 10^5)(k + 1) L^3 X < 7 \times 10^5 (k + 1) L^3 X$. Since $B_L \subset B_{L, 0}$, the $B_L$ bound is $k = 0$.

For (7.4), decompose $r_b = r_1 + r_2 + r_3$ with $r_1 := v_b \mathbf{1}_{|x_1| > Lr}$, $r_2 := v_b \mathbf{1}_{|x_1| \le Lr,\, |x_2| > Lr}$, and $r_3 := v_b \mathbf{1}_{|x_1| \le Lr,\, |x_2| \le Lr,\, |x_3| > L^4 r}$. Since $\widehat{b}/\widehat{G}_\beta$ is continuous (hence in $L^2([-\pi, \pi]^3)$), Fubini and partial Plancherel apply:
- *Bound on $r_1$:* By Lemma 3.3, $\widehat{G}_\beta(k_1, k_2, k_3) \le \widehat{G}_\beta(0, k_2, 0)$. Applying 1D Plancherel in $x_1$ at fixed $(k_2, k_3) = (q_2/r, q_3/r)$, the $(x_2, x_3)$-Fourier transform of $r_1(x_1, \cdot, \cdot)$ is $\mathbf{1}_{|x_1| > Lr} \widehat{b}_2(k_2)\widehat{b}_2(k_3) h_1(x_1; k_2, k_3)$ where $h_1(x_1; k_2, k_3) := \int_{-\pi}^\pi \frac{\widehat{b}_1(k_1)}{\widehat{G}_\beta(k)} e^{i x_1 k_1}\,\frac{dk_1}{2\pi}$. By Lemma 7.2 ($\phi = b_1$, $T = L$), part (2), and $|\widehat{b}_2(k_3)|^2 \le 4 |\widehat{\psi}(k_3)|^2$,
  $$
  \|r_1\|_G^2 \le \int_{[-\pi r, \pi r]^2} X w_r(0, q_2, 0) |\widehat{b}_2(q_2/r)|^2 |\widehat{b}_2(q_3/r)|^2 \frac{13000^2}{L r X^2}(1 + q_2^2)^2 (1 + q_3^2)^2 \frac{dq_2\,dq_3}{r^2 (2\pi)^2} \le \frac{4000 \cdot 13000^2 I_2^2}{L N X},
  $$
  so $\|r_1\|_G \le \frac{64 \cdot 13000 I_2}{\sqrt{L N X}}$ (as $4000 < 64^2$).
- *Bound on $r_2$:* Using $\widehat{G}_\beta(k) \le \widehat{G}_\beta(0, 0, k_3) = \widehat{G}_\beta(0, k_3, 0)$, apply 2D Plancherel in $(x_1, x_2)$ at fixed $k_3$, drop the restriction $|x_1| \le Lr$ (enlarging the nonnegative sum over $x_1$ to all of $\mathbb{Z}$), and apply 1D Plancherel back in $x_1$. By cubic symmetry, Lemma 7.2 in coordinate $2$ ($\phi = b_2$, $\|b_2\|_1 \le 2$, $T = L$), $|\widehat{b}_1|^2 = |\widehat{\psi}|^2$, and part (2) in $q_3$,
  $$
  \|r_2\|_G^2 \le \frac{1000 \cdot 13000^2 I_2^2}{L N X}, \qquad \|r_2\|_G \le \frac{32 \cdot 13000 I_2}{\sqrt{L N X}} \quad (1000 < 32^2).
  $$
- *Bound on $r_3$:* Put $r_{3, k} := v_b \mathbf{1}_{|x_1| \le Lr,\, |x_2| \le Lr,\, 2^k L^4 r < |x_3| \le 2^{k+1} L^4 r}$ ($k \ge 0$). Since $\sum_{k=0}^K r_{3, k} \to r_3$ in $\ell^2(\mathbb{Z}^3)$ and $\|\cdot\|_G \le \sqrt{\chi(\beta)}\|\cdot\|_2$, we have $\|r_3\|_G \le \sum_{k=0}^\infty \|r_{3, k}\|_G$. Dropping $|x_1|, |x_2| \le Lr$, applying 2D Plancherel in $(x_1, x_2)$, and applying Lemma 7.2 in coordinate $3$ ($\phi = b_2$, $T = 2^k L^4 \ge 4$) with $|\widehat{b}_1|^2 |\widehat{b}_2|^2 \le 4 |\widehat{\psi}|^2 |\widehat{\psi}|^2$ gives $\|r_{3, k}\|_2^2 \le \frac{4 \cdot 13000^2 I_2^2}{2^k L^4 N X^2}$. Since $\operatorname{supp} r_{3, k} \subset B_{L, k}$, Schur's test and the row-sum bound above give
  $$
  \|r_{3, k}\|_G^2 \le 7 \times 10^5 (k + 1) L^3 X\,\|r_{3, k}\|_2^2 \le \frac{7 \times 10^5 \cdot 4 \cdot 13000^2 I_2^2}{L N X}\,(k + 1) 2^{-k}.
  $$
  Using $7 \times 10^5 \cdot 4 < 1700^2$, $\sqrt{k + 1} \le k + 1$, $2^{-1/2} < 3/4$, and $\sum_{k=0}^\infty (k + 1)(3/4)^k = (1 - 3/4)^{-2} = 16$, we get $\|r_3\|_G \le \frac{16 \cdot 1700 \cdot 13000 I_2}{\sqrt{L N X}}$.

Summing the three bounds gives $\|r_b\|_G \le \frac{(64 + 32 + 16 \cdot 1700) \cdot 13000 I_2}{\sqrt{L N X}} < \frac{C_{rb}}{\sqrt{L N X}}$. $\square$

### 7.3. Quantitative near-orthogonality and the explicit slow-growth implication

Fix the following explicit parameter values (every inequality among them is verified in exact arithmetic in `verify.py`):
$$
\begin{aligned}
\alpha &:= \frac{25}{16}, & D &:= 2^{48}, & L_0 &:= 2^{47}, & M &:= 2^{174}, \\
\eta_0 &:= 10^{-405}, & L &:= 10^{864}, & \zeta &:= 10^{-4290}, & \eta &:= 10^{-4340}, \\
t &:= 10^{30380}, & K_t &:= 10^{81} t^5 = 10^{151981}, & \Omega_* &:= 10^{-338670}, & \kappa &:= 10^{-338685}, \\
\sigma &:= 10^{-338695}, & \xi_* &:= 10^{-3386904}, & \eta_Q &:= 10^{-369065}, & \delta_* &:= 10^{-13547760},
\end{aligned}
$$
and $r_0 := 2^{11300000}$. Note that $2^{100} > 10^{30}$ implies $r_0 = (2^{100})^{113000} > 10^{3390000}$, that $\eta = 1/(4 K)$ for the positive integer $K := 25 \times 10^{4338}$, that $\sqrt{\xi_*} = 10^{-1693452}$, and that $\delta_*^{1/4} = 10^{-3386940} \le 1/2$.

**Lemma 7.4 (Quantitative near-orthogonality of $b$ and $G_\beta^{-1} d$).** *Let $\beta \in [1/6, \beta_c)$ and let $r \ge r_0$ be a dyadic integer such that $X_r \le 10^{-5} \chi(\beta)$ and $\delta_r \le \delta_*$ (with $\delta_r$ as in (6.5)). Then, with $b, d$ as in Section 7.2, $N = r^3$, and $X = X_r$,*
$$
\big|\langle b, G_\beta^{-1} d \rangle_{\ell^2}\big| \le \frac{\eta_0}{N X}. \tag{7.5}
$$

*Proof.* Since $r \ge r_0 > 10^{3390000}$, we have $r \ge 128$ and $r \ge 720 C_{\mathrm{lin}}$, so $X \ge 720$ by Corollary 4.4(2). Also $\delta_*^{1/4} r \ge 2$, $\sigma \kappa r \ge 4$, $\eta r \ge 2$, $\rho_1 r \ge 2$, and $\rho_2 r \ge 2$ (where $\rho_1 = (4 C_{\mathrm{lin}} t)^{-1}$ and $\rho_2 = \eta_Q / (C_{\mathrm{lin}} K_t)$).

*Step 1: Bounding $\mathcal{E}_{10}$.* By Lemma 6.2(3), $\xi_r \le 3 \times 10^{35} \delta_*^{1/4} = 3 \times 10^{-3386905} \le \xi_*$. For any $h' \in [1/4, 1/2]$ and any integer $n \ge 5r$, Proposition 6.4 (with $C_V = 10^6$, $C_V^{3/2} = 10^9$) gives
$$
\Omega_r \le 100 C_V^2 \kappa + 3 \times 10^{12} C_V^2 \sigma + \frac{3 \times 10^{12} C_V^{3/2}}{\sigma^2 \kappa^2} \sqrt{\xi_*} \le \Omega_*.
$$
Inserting $\Omega_r \le \Omega_*$, $\delta_r \le \delta_*$, and $\sqrt{\xi_r} \le \sqrt{\xi_*}$ into (6.21), each of the four terms of $\mathcal{E}_{10}$ is at most $\frac{1}{4} \cdot 10^{-4326}$ (checked in `verify.py`), so $\mathcal{E}_{10} \le 10^{-4326}$ uniformly in $h' \in [1/4, 1/2]$ and $n \ge 5r$.

*Step 2: Fixed interior cutoff and shell pigeonholing.* Define $\chi_-(x) := \min(1, \max(0, 4(r - |x|)/r))$ on $\mathbb{Z}^3$, so $\chi_-(x) = 1$ for $|x| \le \frac{3}{4} r$, $\chi_-(x) = 0$ for $|x| \ge r$, and $|\chi_-(x + e_i) - \chi_-(x)| \le 4/r$. Set $f_- := \chi_- v_b$, $f_-^{(1)} := \max(f_-, 0)$, and $f_-^{(2)} := \max(-f_-, 0)$, so $f_- = f_-^{(1)} - f_-^{(2)}$, $\operatorname{supp} f_-^{(j)} \subset Q = \Lambda_r$, and $0 \le f_-^{(j)} \le \frac{C_{v, \infty}}{N X} Y$. Since $u \mapsto \max(\pm u, 0)$ is $1$-Lipschitz, Lemma 7.3(3) gives, for $j \in \{1, 2\}$ and $i \in \{1, 2, 3\}$,
$$
|f_-^{(j)}(x + e_i) - f_-^{(j)}(x)| \le |f_-(x + e_i) - f_-(x)| \le \frac{4 C_{v, \infty} + C_{v, \nabla}}{r N X} < \frac{C_{f, \nabla}}{r N X}, \qquad C_{f, \nabla} := 2 \times 10^{19}.
$$
Since $|Q| \le 27 N$ and $G_\beta(x, \mathbf{1}_Q) \le C_V X$ for $x \in Q$, we have
$$
\|f_-^{(1)}\|_G^2 + \|f_-^{(2)}\|_G^2 \le \frac{2 \cdot 27 C_V C_{v, \infty}^2}{N X} < \frac{C_0}{N X}, \qquad C_0 := 10^{42}.
$$
For $h \in [1/4, 1/2]$, put $\Phi(h) := \sum_{j=1}^2 P_{\infty, S_h}(f_-^{(j)}, f_-^{(j)})$. Because $S_h$ increases with $h$, $\Phi$ is nonincreasing and $0 \le \Phi(h) \le \Phi(1/4) \le C_0 / (N X)$. Setting $h_k := \frac{1}{4} + k \eta$ ($0 \le k \le K$, $h_K = 1/2$), we have $\sum_{k=0}^{K-1} (\Phi(h_k) - \Phi(h_{k+1})) = \Phi(1/4) - \Phi(1/2) \le C_0 / (N X)$, so there exists $k \in \{0, \dots, K - 1\}$ such that, writing $h := h_k$ and $h' := h_{k+1} = h + \eta \in (1/4, 1/2]$,
$$
0 \le \Phi(h) - \Phi(h') \le \frac{C_0}{K N X} = \frac{4 C_0 \eta}{N X}.
$$

*Step 3: One-fold smoothing to bound $(P_{t, S_{h'}} - P_{\infty, S_{h'}})(f_-^{(j)}, f_-^{(j)})$.* Put $a := \lfloor \eta r \rfloor \ge 2$ (so $\frac{1}{2} \eta r < a \le \eta r$) and $\rho_\eta := U_a^{\otimes 3} = |\Lambda_a|^{-1} \mathbf{1}_{\Lambda_a}$. Fix $j \in \{1, 2\}$, write $g_0 := f_-^{(j)}$, and let $w$ (supported in $S_h$) minimize $\|g_0 - w\|_G^2$, so $\|g_0 - w\|_G^2 = P_{\infty, S_h}(g_0, g_0)$ and $\|w\|_G^2 \le \|g_0\|_G^2$ (by $\langle g_0 - w, w \rangle_G = 0$). Set $\tilde{w} := \rho_\eta * w$. For $x \in S_h$ and $y \in \Lambda_a$, $|y| \le \eta r$ implies $(1 - h') r < |x + y| < (1 + h') r$, so $\operatorname{supp} \tilde{w} \subset S_{h'}$.

Since $|\widehat{\rho}_\eta| \le 1$, $\|\rho_\eta * (g_0 - w)\|_G \le \|g_0 - w\|_G$. Also $g_0 - \rho_\eta * g_0$ is supported in $\Lambda_{r + a} \subset \Lambda_{2r}$ ($|\Lambda_{2r}| \le 125 N$, row sum of $G_\beta$ at most $C_V X$), and for every $x \in \mathbb{Z}^3$, $|g_0(x) - (\rho_\eta * g_0)(x)| \le \max_{y \in \Lambda_a} |g_0(x) - g_0(x - y)| \le 3 a \frac{C_{f, \nabla}}{r N X} \le \frac{3 C_{f, \nabla} \eta}{N X}$. Hence
$$
\|g_0 - \rho_\eta * g_0\|_G^2 \le 125 N \cdot C_V X \cdot \frac{9 C_{f, \nabla}^2 \eta^2}{N^2 X^2} < \frac{C_{\mathrm{diff}}^2 \eta^2}{N X}, \qquad C_{\mathrm{diff}} := 10^{24}.
$$
By the triangle inequality $\|g_0 - \tilde{w}\|_G \le \|g_0 - w\|_G + \|g_0 - \rho_\eta * g_0\|_G$, using $\|g_0 - w\|_G \le \sqrt{C_0 / (N X)}$ and $\eta \le 1$,
$$
\|g_0 - \tilde{w}\|_G^2 \le P_{\infty, S_h}(g_0, g_0) + \frac{2 \sqrt{C_0} C_{\mathrm{diff}} + C_{\mathrm{diff}}^2}{N X}\,\eta \le P_{\infty, S_h}(g_0, g_0) + \frac{C_{\mathrm{sm}} \eta}{N X}, \qquad C_{\mathrm{sm}} := 2 \times 10^{48}.
$$
For the $\ell^2$ penalty, since $2a + 1 > 2a > \eta r$, Jordan's inequality gives $|\widehat{U}_a(q_i / r)| \le \frac{\pi}{\eta |q_i|}$ for $0 < |q_i| \le \pi r$, while $|\widehat{U}_a| \le 1$; hence $(1 + q_i^2) |\widehat{U}_a(q_i / r)|^2 \le 1 + \frac{\pi^2}{\eta^2} \le \frac{2\pi^2}{\eta^2} < \frac{20}{\eta^2}$ for all $q_i \in [-\pi r, \pi r]$. By Proposition 3.5(4),
$$
|\widehat{\rho}_\eta(q/r)|^2 \le \frac{20^3}{\eta^6} \prod_{i=1}^3 (1 + q_i^2)^{-1} \le \frac{20^3 \cdot 240}{\eta^6 X}\,\widehat{G}_\beta(q/r) < \frac{2 \times 10^6}{\eta^6 X}\,\widehat{G}_\beta(q/r).
$$
By Plancherel, $\frac{X}{t} \|\tilde{w}\|_2^2 \le \frac{2 \times 10^6}{\eta^6 t} \|w\|_G^2 \le \frac{2 \times 10^6}{\eta^6 t} \|g_0\|_G^2$. Testing $\tilde{w}$ in the variational formula (4.4) applied to the positive definite matrix $G_{\beta, VV}$ (whose proof in Lemma 4.1(1) uses only $G \succeq 0$, giving $P_{t, S_{h'}}(g_0, g_0) \le \|g_0 - \tilde{w}\|_G^2 + \frac{X}{t}\|\tilde{w}\|_2^2$) and summing over $j = 1, 2$ gives, with $C_{\mathrm{pen}} := 2 \times 10^6 C_0 = 2 \times 10^{48}$,
$$
\sum_{j=1}^2 \big(P_{t, S_{h'}}(f_-^{(j)}, f_-^{(j)}) - P_{\infty, S_{h'}}(f_-^{(j)}, f_-^{(j)})\big) \le \frac{(4 C_0 + 2 C_{\mathrm{sm}})\eta + C_{\mathrm{pen}} / (\eta^6 t)}{N X}.
$$

*Step 4: Bounding $|P_{\infty, S_{h'}}(f_-, f_+^{\mathrm{in}})|$ and concluding.* Write $S := S_{h'}$, and decompose $v_b = f_- + f_0 + f_+^{\mathrm{in}} + r_b$ where
$$
f_0 := (1 - \chi_-) v_b \mathbf{1}_S, \qquad f_+^{\mathrm{in}} := v_b \mathbf{1}_{B_L \setminus \{|x| < (1 + h') r\}}, \qquad r_b := v_b \mathbf{1}_{\mathbb{Z}^3 \setminus B_L}.
$$
(Indeed, for $|x| \le (1 - h') r \le \frac{3}{4} r$ we have $\chi_-(x) = 1$; for $x \in S$ we have $\chi_- + (1 - \chi_-) = 1$; for $|x| \ge (1 + h') r > r$ we have $\chi_-(x) = 0$; and $\{|x| < (1 + h') r\} \subset \Lambda_{2r} \subset B_L$.) Note $\operatorname{supp} f_+^{\mathrm{in}} \subset B_L \setminus Q$.

For any integer $n > L^4 r + 5r$, let $D_1 = \Lambda_n$ and $D_0 = D_1 \setminus E_{\mathrm{cut}}$ as in Section 6.2, and consider $A_n := P_\infty^{D_0} - P_\infty^{D_1}$ on $V_1 := B_L \cup V$ (with observation set $S \subset V \subset V_1$). Since every edge of $E_{\mathrm{cut}}$ has both endpoints in $S$, Lemma 4.1(2) implies $A_n \succeq 0$. Because $D_0$ has no edges between $Q$ and $\Lambda_n \setminus Q$, $G_{D_0}$ and hence $P_\infty^{D_0}$ are block-diagonal with respect to $(V_1 \cap Q) \sqcup (V_1 \setminus Q)$, so $P_\infty^{D_0}(f_-, f_+^{\mathrm{in}}) = 0$. By Cauchy–Schwarz for $A_n \succeq 0$,
$$
|P_\infty^{D_1}(f_-, f_+^{\mathrm{in}})| = |A_n(f_-, f_+^{\mathrm{in}})| \le \sqrt{A_n(f_-, f_-)\, A_n(f_+^{\mathrm{in}}, f_+^{\mathrm{in}})}.
$$
Since $0 \le G_{D_0}(x, y) \le G_\beta(x, y)$ entrywise (Lemma 2.1(2)), Schur's test and Lemma 7.3(3)–(4) give (even though $f_+^{\mathrm{in}}$ is signed)
$$
A_n(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le P_\infty^{D_0}(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le G_{D_0}(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le 7 \times 10^5 L^3 X\,\|f_+^{\mathrm{in}}\|_2^2 \le \frac{7 \times 10^5 L^3 C_{v, 2}^2}{N X} =: \frac{a_+}{N X}.
$$
For $f_- = f_-^{(1)} - f_-^{(2)}$, $A_n \succeq 0$ gives $A_n(f_-, f_-) \le 2 \sum_{j=1}^2 A_n(f_-^{(j)}, f_-^{(j)})$. Since $\operatorname{supp} f_-^{(j)} \subset Q \subset V$ and $0 \le \frac{N X}{C_{v, \infty}} f_-^{(j)} \le Y$, Lemma 4.1(1) ($P_\infty^{D_0} \preceq P_t^{D_0}$ and invariance under enlarging $V$ to $V_1$) and Proposition 6.7 give
$$
A_n(f_-^{(j)}, f_-^{(j)}) \le \big(P_t^{D_0} - P_\infty^{D_1}\big)(f_-^{(j)}, f_-^{(j)}) \le \big(P_t^{D_1} - P_\infty^{D_1}\big)(f_-^{(j)}, f_-^{(j)}) + \frac{C_{v, \infty}^2 \mathcal{E}_{10}}{N X}.
$$
Let $n \to \infty$ at fixed $r, S, V_1, t$: by (4.2), (4.3), and $G_{\beta, SS} \succ 0$, $P_\infty^{D_1} \to P_{\infty, S}$ and $P_t^{D_1} \to P_{t, S}$ on $\mathbb{R}^{V_1}$. Combining with Steps 1 and 3 gives
$$
\limsup_{n \to \infty} A_n(f_-, f_-) \le \frac{1}{N X}\left[ 2(4 C_0 + 2 C_{\mathrm{sm}})\eta + \frac{2 C_{\mathrm{pen}}}{\eta^6 t} + 4 C_{v, \infty}^2 \cdot 10^{-4326} \right] \le \frac{\zeta/4 + \zeta/4 + \zeta/2}{N X} = \frac{\zeta}{N X},
$$
and therefore $|P_{\infty, S}(f_-, f_+^{\mathrm{in}})| \le \frac{\sqrt{\zeta a_+}}{N X}$.

Finally, let $\Pi_S$ be the $\langle \cdot, \cdot \rangle_G$-orthogonal projection in $\ell^2(\mathbb{Z}^3)$ onto the finite-dimensional subspace $\{u : \operatorname{supp} u \subset S\}$, and put $\Pi_S^\perp := I - \Pi_S$ (so $\langle \Pi_S^\perp u, \Pi_S^\perp w \rangle_G = P_{\infty, S}(u, w)$ for finitely supported $u, w$). Since $\operatorname{supp} b \subset \{|x| < r/2\}$ is disjoint from $S \cup \operatorname{supp} f_+^{\mathrm{in}}$, we have $\langle v_b, u \rangle_G = \langle b, u \rangle_{\ell^2} = 0$ for all $u$ supported in $S \cup \operatorname{supp} f_+^{\mathrm{in}}$. Thus $\Pi_S v_b = 0$, so (as $\Pi_S^\perp f_0 = 0$)
$$
v_b = \Pi_S^\perp v_b = \Pi_S^\perp f_- + \Pi_S^\perp f_+^{\mathrm{in}} + \Pi_S^\perp r_b,
$$
and $0 = \langle v_b, f_+^{\mathrm{in}} \rangle_G = \langle v_b, \Pi_S^\perp f_+^{\mathrm{in}} \rangle_G = P_{\infty, S}(f_-, f_+^{\mathrm{in}}) + \|\Pi_S^\perp f_+^{\mathrm{in}}\|_G^2 + \langle \Pi_S^\perp r_b, \Pi_S^\perp f_+^{\mathrm{in}} \rangle_G$. Hence $y := \|\Pi_S^\perp f_+^{\mathrm{in}}\|_G$ satisfies $y^2 \le \|r_b\|_G\, y + |P_{\infty, S}(f_-, f_+^{\mathrm{in}})|$, so $y \le \|r_b\|_G + \sqrt{|P_{\infty, S}(f_-, f_+^{\mathrm{in}})|}$. Similarly, $\operatorname{supp} d \subset \{x_1 \ge \frac{7}{4} r\}$ is disjoint from $Q \cup S \subset \{|x| < \frac{3}{2} r\}$, so $\langle \Pi_S^\perp f_-, v_d \rangle_G = \langle f_- - \Pi_S f_-, d \rangle_{\ell^2} = 0$. Therefore
$$
\big|\langle b, G_\beta^{-1} d \rangle_{\ell^2}\big| = |\langle v_b, v_d \rangle_G| = |\langle \Pi_S^\perp f_+^{\mathrm{in}} + \Pi_S^\perp r_b, v_d \rangle_G| \le \|v_d\|_G \left(2 \|r_b\|_G + \sqrt{|P_{\infty, S}(f_-, f_+^{\mathrm{in}})|}\right).
$$
Substituting Lemma 7.3(3)–(4) and $|P_{\infty, S}(f_-, f_+^{\mathrm{in}})| \le \sqrt{\zeta a_+}/(NX)$ gives
$$
\big|\langle b, G_\beta^{-1} d \rangle_{\ell^2}\big| \le \frac{1}{N X}\left(\frac{2 C_{v, G} C_{rb}}{\sqrt{L}} + C_{v, G} (\zeta a_+)^{1/4}\right) \le \frac{\eta_0 / 2 + \eta_0 / 2}{N X} = \frac{\eta_0}{N X},
$$
where the final two inequalities are checked in `verify.py`. $\square$

**Proposition 7.5 (Explicit subcritical slow-growth implication; cf. [Nar26, Prop. 9]).** *Let $\beta \in [1/6, \beta_c)$ and let $r \ge r_0$ be a dyadic integer satisfying $X_{M r} \le 10^{-5} \chi(\beta)$. If $\delta_r \le \delta_*$, then $X_{D r} > D^\alpha X_r$ (with $D = 2^{48}$, $M = 2^{174}$, $\alpha = 25/16$). Equivalently, $X_{D r} \le D^\alpha X_r \implies \delta_r > \delta_*$.*

*Proof.* Assume $\delta_r \le \delta_*$. Since $X_r \le X_{Mr} \le 10^{-5} \chi(\beta)$, Lemma 7.4 applies and $X_{Mr} \ge X_r \ge 720$. Write $X := X_r$, $N := r^3$, and define for $p_\perp \in [-\pi, \pi]^2$
$$
J_*(p_\perp) := -r X \int_{-\pi}^\pi \frac{\widehat{b}_1(k_1)\,\overline{\widehat{d}_1(k_1)}}{\widehat{G}_\beta(k_1, p_\perp)} \frac{dk_1}{2\pi} = r X \sum_{x, y \in \mathbb{Z}} b_1(x) d_1(y)\,\big(-c_{y - x}(p_\perp)\big).
$$
Since $\widehat{G}_\beta > 1/204$ is continuous and invariant under coordinate sign flips, $J_*$ is continuous on $[-\pi, \pi]^2$ and even in each coordinate. For every $p_\perp \in [-\pi, \pi]^2$, let $\tilde{\gamma}_{p_\perp}$ be the pushforward of $X\,d\gamma_{p_\perp}$ (from Lemma 7.1) under $\tau \mapsto \tilde{\tau} := r^2 \tau$, and put $s(q) := r^2 E_1(q/r) = 4 r^2 \sin^2(q/(2r))$, $\tilde{A}(p_\perp) := X A(p_\perp) > 0$, $\tilde{B}(p_\perp) := X B(p_\perp) / r^2 \ge 0$. Then (7.1) reads
$$
u_r(q_1, r p_\perp) = \tilde{A}(p_\perp) + \tilde{B}(p_\perp) s(q_1) + \int_{(0, \infty)} \frac{s(q_1)}{s(q_1) + \tilde{\tau}}\,d\tilde{\gamma}_{p_\perp}(\tilde{\tau}) \qquad (q_1 \in [-\pi r, \pi r]). \tag{7.6}
$$
Set $\tau_0 := s(\frac{1}{2M}) = 4 r^2 \sin^2(\frac{1}{4 M r})$. Since $\frac{1}{4Mr} < 1$, $\sin(\frac{1}{4Mr}) \ge \frac{5}{6} \cdot \frac{1}{4Mr}$, so $\tau_0 \ge \frac{25}{144 M^2} > \frac{1}{8 M^2} > \frac{1}{9 M^2}$ (giving $\sqrt{\tau_0} > \frac{1}{3M}$), and $\tau_0 \le \frac{1}{4 M^2} < 10$. By Lemma 7.3(1), $b_1, d_1 \ge 0$ have sum $1$ and $y - x \in [\frac{3}{2} r, \frac{5}{2} r]$ (so $y - x \ge 2$ and $\lambda_\tau^{y - x} \ge \lambda_\tau^{5r/2}$). By (7.2), $J_*(p_\perp) \ge 0$, and for $\tilde{\tau} \in [\tau_0, 10]$ (so $\tau = \tilde{\tau}/r^2 \le 10/128^2 < 1$), we have $\sqrt{\tau + 4} < \sqrt{5} < 3$, $r \sqrt{\tau / (\tau + 4)} \ge \sqrt{\tau_0} / 3$, and $a_\tau \le 2\sinh(a_\tau / 2) = \sqrt{\tau} \le \sqrt{10} / r$, so $\lambda_\tau^{5r/2} = e^{-5 a_\tau r / 2} \ge e^{-\frac{5}{2}\sqrt{10}} > e^{-8} > \frac{1}{3000}$. Hence, for every $p_\perp \in [-\pi, \pi]^2$,
$$
J_*(p_\perp) \ge \frac{\sqrt{\tau_0}}{9000}\,\tilde{\gamma}_{p_\perp}([\tau_0, 10]) \ge \frac{1}{27000 M}\,\tilde{\gamma}_{p_\perp}([\tau_0, 10]). \tag{7.7}
$$

By Plancherel, substituting $(k_2, k_3) = (q_2/r, q_3/r)$, and applying Lemma 7.4 (noting $r^{-2} (r X)^{-1} = (N X)^{-1}$),
$$
\int_{[-\pi r, \pi r]^2} |\widehat{b}_2(q_2/r)|^2 |\widehat{b}_2(q_3/r)|^2 J_*(q_2/r, q_3/r)\,\frac{dq_2\,dq_3}{(2\pi)^2} = -N X \langle b, G_\beta^{-1} d \rangle_{\ell^2} \le \eta_0.
$$
Restricting to $[-1, 1]^2$, using evenness of the integrand (factor $4 / (4\pi^2) = 1/\pi^2$) and $|\widehat{b}_2(q/r)| \ge q/5$ on $[0, 1]$ (Lemma 7.3(2)), we get
$$
\int_{[0, 1]^2} q_2^2 q_3^2\, J_*(q_2/r, q_3/r)\,dq_2\,dq_3 \le 625 \pi^2 \eta_0 < 6250 \eta_0.
$$
Put $I_{L_0} := [\frac{1}{2 L_0}, \frac{1}{L_0}]$ and $I_M := [\frac{1}{2 M}, \frac{1}{M}]$ (both subsets of $(0, 1]$; note $L_0 < D < M$). For any $A_1, A_2 \in \{L_0, M\}$, on $I_{A_1} \times I_{A_2}$ we have $q_2^2 \ge \frac{1}{4 A_1^2}$, $q_3^2 \ge \frac{1}{4 A_2^2}$, and area $\frac{1}{4 A_1 A_2}$, so the average of $J_*(q_2/r, q_3/r)$ over $I_{A_1} \times I_{A_2}$ is at most $64 A_1^3 A_2^3 \cdot 6250 \eta_0 \le 64 \cdot 6250 M^6 \eta_0$. Averaging the continuous nonnegative sum
$$
J_*(q_2^*/r, q_3^*/r) + J_*(q_1'/r, q_3^*/r) + J_*(q_1'/r, q_2'/r)
$$
uniformly over $(q_2^*, q_3^*, q_1', q_2') \in I_{L_0} \times I_{L_0} \times I_M \times I_M$ yields at most $3 \cdot 64 \cdot 6250 M^6 \eta_0 = 1.2 \times 10^6 M^6 \eta_0$. Therefore there exists $(q_2^*, q_3^*, q_1', q_2') \in I_{L_0} \times I_{L_0} \times I_M \times I_M$ at which all three summands are at most $1.2 \times 10^6 M^6 \eta_0$. By (7.7), at each of the three points $p_\perp \in \{(q_2^*, q_3^*)/r,\, (q_1', q_3^*)/r,\, (q_1', q_2')/r\}$,
$$
\tilde{\gamma}_{p_\perp}([\tau_0, 10]) \le 27000 M \cdot 1.2 \times 10^6 M^6 \eta_0 < 4 \times 10^{10} M^7 \eta_0 =: \Gamma_*.
$$
(Note that measurability of $p_\perp \mapsto \tilde{\gamma}_{p_\perp}([\tau_0, 10])$ is never needed, because averaging is performed solely on the continuous function $J_*$.)

Next, for any $p_\perp \in [-\pi, \pi]^2$, $q' \in I_M$, and $q^* \in I_{L_0}$, write $f(q) := u_r(q, r p_\perp)$ and split (7.6) at $\tau_0$ and $10$:
- For $\tilde{\tau} \in (0, \tau_0)$, since $\tilde{\tau} < \tau_0 \le s(q')$, we have $\frac{s(q')}{s(q') + \tilde{\tau}} > \frac{1}{2}$, so $\frac{s(q^*)}{s(q^*) + \tilde{\tau}} \le 1 < 2 \frac{s(q')}{s(q') + \tilde{\tau}}$. Hence $\tilde{A} + \int_{(0, \tau_0)} \frac{s(q^*)}{s(q^*) + \tilde{\tau}}\,d\tilde{\gamma}_{p_\perp} \le 2 f(q')$.
- For $\tilde{\tau} \in [\tau_0, 10]$, $\frac{s(q^*)}{s(q^*) + \tilde{\tau}} \le 1$, contributing at most $\tilde{\gamma}_{p_\perp}([\tau_0, 10])$.
- For $\tilde{\tau} \in (10, \infty)$, note $s(q^*) \le (q^*)^2 \le L_0^{-2}$ and $\frac{99}{100} < (1 - \frac{1}{24 \cdot 128^2})^2 \le s(1) \le 1$. Since $s(1) + \tilde{\tau} \le 1 + \tilde{\tau} < \frac{11}{10} \tilde{\tau}$, we have $\frac{s(q^*)}{s(q^*) + \tilde{\tau}} \le \frac{s(q^*)}{\tilde{\tau}} \le \frac{11}{10} \frac{s(q^*)}{s(1)} \frac{s(1)}{s(1) + \tilde{\tau}} \le \frac{10}{9} L_0^{-2} \frac{s(1)}{s(1) + \tilde{\tau}} < 2 L_0^{-2} \frac{s(1)}{s(1) + \tilde{\tau}}$, and similarly $\tilde{B} s(q^*) \le \frac{100}{99} L_0^{-2} \tilde{B} s(1) \le 2 L_0^{-2} \tilde{B} s(1)$. Together they contribute at most $2 L_0^{-2} f(1)$.

Thus $f(q^*) \le 2 f(q') + 2 L_0^{-2} f(1) + \tilde{\gamma}_{p_\perp}([\tau_0, 10])$. Set $q_1^* := 1/L_0 \in I_{L_0}$ and $q_3' := 1/(2M) \in I_M$. By Lemma 3.3 and Proposition 3.5(4), $u_r(1, a_2, a_3) \le u_r(1, 1, 1) \le 240$ whenever $a_2, a_3 \in [0, 1]$. Using coordinate-permutation symmetry of $u_r$, apply the 1D inequality successively to coordinate $1$ (fixing $(q_2^*, q_3^*)$), coordinate $2$ (fixing $(q_1', q_3^*)$), and coordinate $3$ (fixing $(q_1', q_2')$):
$$
u_r(q_1^*, q_2^*, q_3^*) \le 8\, u_r(q_1', q_2', q_3') + (1 + 2 + 4)\left(\frac{2 \cdot 240}{L_0^2} + \Gamma_*\right) = 8\, u_r(q_1', q_2', q_3') + \frac{3360}{L_0^2} + 7 \Gamma_*.
$$
By Lemma 3.3, Proposition 3.5(3) (at scale $M r$, since $X_{Mr} \ge 720$), and Corollary 4.4(2) (since $r$ and $Mr$ are dyadic and $X_{Mr} \le 10^{-5} \chi(\beta)$),
$$
u_r(q_1', q_2', q_3') \le u_r\!\left(\frac{1}{M}, \frac{1}{M}, \frac{1}{M}\right) = \frac{X_r}{\widehat{G}_\beta(\frac{1}{Mr}, \frac{1}{Mr}, \frac{1}{Mr})} \le 240\,\frac{X_r}{X_{Mr}} \le \frac{240 \cdot 10^{23}}{M}.
$$
Since $M = 2^{174} \ge 6 \times 10^{23} L_0^2$, we have $8 \cdot 240 \cdot 10^{23} / M \le 320 / L_0^2$. Since $7 \Gamma_* = 2.8 \times 10^{11} M^7 \eta_0 \le 320 / L_0^2$ (checked in `verify.py`), and $3360 + 320 + 320 = 4000$, Lemma 3.3 and $D = 2 L_0$ yield
$$
u_r\!\left(\frac{1}{D}, \frac{1}{D}, \frac{1}{D}\right) = u_r\!\left(\frac{1}{2 L_0}, \frac{1}{2 L_0}, \frac{1}{2 L_0}\right) \le u_r(q_1^*, q_2^*, q_3^*) \le \frac{4000}{L_0^2} = \frac{16000}{D^2}.
$$
Combining with Proposition 3.5(1) at scale $D r$ gives
$$
64 X_{D r} \ge \widehat{G}_\beta\!\left(\frac{1}{D r}, \frac{1}{D r}, \frac{1}{D r}\right) \ge \frac{D^2}{16000} X_r \implies X_{D r} \ge \frac{D^2}{1024000} X_r > D^{25/16} X_r,
$$
because $D^{2 - 25/16} = D^{7/16} = 2^{21} = 2097152 > 1024000$. $\square$

### 7.4. Scale propagation and proof of Theorem 1.2

**Proposition 7.6 (Scale propagation for $D_4$; after [Nar26, §8], [Dam26, `box.md` §3]).** *Let $\beta \in [1/6, \beta_c)$ and let $s = 2^K$ be a dyadic integer satisfying $s \ge r_0$ and $X_{M s} \le 10^{-5} \chi(\beta)$. Then, with $c_{D4} = 10^{-54200000}$,*
$$
D_4(\beta) \ge c_{D4}\, s^3 X_s^2. \tag{7.8}
$$

*Proof.* Put $g_s := X_s / s^3$. Since $M = 2^{174} \ge 64 > 32$, we have $X_{32 s} \le X_{Ms} \le 10^{-5} \chi(\beta)$, so Corollary 4.4(3) gives $g(32 s) \ge c_A g_s$ with $c_A = 10^{-28}$. Also note that for any finite nonempty $\Lambda \subset \mathbb{Z}^3$, Proposition 2.7(1), translation invariance, and $J_\beta \ge 0$ give
$$
J_\beta(\mathbf{1}_\Lambda, \mathbf{1}_\Lambda, \mathbf{1}_\Lambda, \mathbf{1}_\Lambda) = \sum_{x_1 \in \Lambda} \sum_{x_2, x_3, x_4 \in \Lambda} J_\beta(0, x_2 - x_1, x_3 - x_1, x_4 - x_1) \le \frac{|\Lambda|}{2}\, D_4(\beta). \tag{7.9}
$$

Set $s_j := s / D^j$ for $j = 0, 1, \dots, J$, where $J := \max\{j \in \mathbb{Z}_{\ge 0} : s / D^j \ge r_0\}$ (since $s, D, r_0$ are powers of $2$, each $s_j$ is a dyadic integer with $r_0 \le s_j \le s$ and $X_{M s_j} \le X_{Ms} \le 10^{-5} \chi(\beta)$). We consider three exhaustive cases.

*Case 0: $X_{D s} \le D^\alpha X_s$.* By Proposition 7.5 at $r = s$, $\delta_s > \delta_*$. By (7.9) with $\Lambda = \Lambda_{5s}$ ($|\Lambda_{5s}| = (10s + 1)^3 \le 11^3 s^3 = 1331 s^3$),
$$
D_4(\beta) \ge \frac{2}{|\Lambda_{5s}|}\,\delta_s s^6 X_s^2 \ge \frac{2}{1331}\,\delta_*\, s^3 X_s^2 \ge c_{D4}\, s^3 X_s^2.
$$

For Cases 1 and 2, set $A := \mathbf{1}_{\Lambda_s} / |\Lambda_s|$ and $W := 10 s e_1 + \Lambda_s$, so $|W| = |\Lambda_s| = (2s + 1)^3 > 8 s^3$, and (7.9) gives $D_4(\beta) \ge 2 |\Lambda_s|^3 J_\beta(A, A, A, A)$.

*Case 1: $X_{D s} > D^\alpha X_s$, and there exists a smallest $j_* \in \{1, \dots, J\}$ such that $X_{D s_{j_*}} \le D^\alpha X_{s_{j_*}}$.* Put $r := s_{j_*} = s / D^{j_*} \le s / D$ and $g_r := X_r / r^3$. By Proposition 7.5, $\delta_r > \delta_*$. For every $1 \le j \le j_* - 1$, $X_{s_{j-1}} = X_{D s_j} > D^\alpha X_{s_j}$, so by induction $X_{s_j} \le (s_j / s)^\alpha X_s$ for all $0 \le j \le j_* - 1$. Consequently, for every real $t_0 \in [r, s]$, either $t_0 = s$ or $s_{j+1} \le t_0 < s_j$ for some $0 \le j \le j_* - 1$ (so $s_j = D s_{j+1} \le D t_0$), giving
$$
X_{t_0} \le D^\alpha \left(\frac{t_0}{s}\right)^\alpha X_s, \qquad \frac{X_{t_0}^2}{t_0^3} \le D^{2\alpha} \left(\frac{t_0}{s}\right)^{1/8} s^3 g_s^2 \qquad (r \le t_0 \le s), \tag{7.10}
$$
since $2\alpha - 3 = \frac{25}{8} - 3 = \frac{1}{8}$ and $X_s^2 / s^3 = s^3 g_s^2$.

For each $m \in W$, put $U_m := \mathbf{1}_{m + \Lambda_{5r}} / |\Lambda_{5r}|$; note $1000 r^3 < |\Lambda_{5r}| = (10r + 1)^3 \le 11^3 r^3$. Since $r \le s / 2^{48}$, we have $15 r < s$. For any $x \in \Lambda_s$, $m \in W$, and $u \in m + \Lambda_{5r}$, we have $u_1 - x_1 \ge (10 s - s - 5r) - s = 8s - 5r > s$ and $\|u - x\|_1 \le \|x\|_1 + 10 s + \|m - 10 s e_1\|_1 + \|u - m\|_1 \le 3s + 10s + 3s + 15r < 17 s < 32 s$. By [ADC21, Proposition 5.1] and Lemma 3.1(1), $c_A g_s \le g(32 s) \le G_\beta(x, u) \le g(s) \le \frac{3}{4} g_s < g_s$, and averaging over $x \in \Lambda_s$ gives $c_A g_s \le G_\beta(A, u) \le g_s$. Also, for $u \in m + \Lambda_{5r}$, $(m + \Lambda_{5r}) - u \subset \Lambda_{10 r}$, so Proposition 3.5(2) gives $G_\beta(U_m, u) \le X_{10 r} / |\Lambda_{5r}| \le \frac{8000 \cdot 100 X_r}{1000 r^3} = 800 g_r$, and $J_\beta(U_m, U_m, U_m, U_m) = \delta_r r^6 X_r^2 / |\Lambda_{5r}|^4 \ge 11^{-12} \delta_* g_r^2$.

Apply Proposition 5.2 first to $(A, U_m, U_m, A)$ with $b(u, v) = U_m(u) U_m(v)$. The left-hand side of (5.3) is at least $(c_A^2 g_s^2 \cdot 11^{-12} \delta_* g_r^2)^2 = 11^{-24} c_A^4 \delta_*^2 g_s^4 g_r^4$. On the right-hand side, for both pairings $12 \mid 34$ and $13 \mid 24$, $H_{ij}(u, w) \le 2 g_s (800 g_r) = 1600 g_s g_r$ and $H_{kl}(v, z) \le 1600 g_s g_r$ on $\operatorname{supp} U_m$, while $G_\beta(U_m, U_m) \le 800 g_r$, so the diagram sum is at most $2 \cdot 1600^2 \cdot 800^2 g_s^2 g_r^4 < 10^{13} g_s^2 g_r^4$. Since $11^{24} < 10^{25}$ and $g_s, g_r > 0$,
$$
J_\beta(A, U_m, A, U_m) \ge 10^{-38} c_A^4 \delta_*^2 g_s^2 =: c_1 g_s^2 \qquad (m \in W).
$$

Apply Proposition 5.2 a second time to $(A, A, A, A)$ with $b(u, v) = \sum_{m \in W} U_m(u) U_m(v)$. The left-hand side is at least $(|W| c_A^2 g_s^2 \cdot c_1 g_s^2)^2 = |W|^2 c_A^4 c_1^2 g_s^8$. On the right-hand side, $H_{ij}(u, w) \le 2 g_s^2$ and $H_{kl}(v, z) \le 2 g_s^2$ for all $u, v, w, z \in W + \Lambda_{5r}$, so the two pairings give at most $8 g_s^4 \sum_{m, m' \in W} G_\beta(U_m, U_{m'})^2$. Fix $m \in W$:
- *Near centers ($|m' - m| \le 20 r$):* There are at most $(40 r + 1)^3 \le 41^3 r^3$ such $m'$. For $u \in m + \Lambda_{5r}$ and $v \in m' + \Lambda_{5r}$, $|u - v| \le 30 r$, so $G_\beta(U_m, U_{m'}) \le X_{30 r} / |\Lambda_{5r}| \le \frac{8000 \cdot 900 X_r}{1000 r^3} = 7200 g_r$. Using (7.10) at $t_0 = r \le s$, these contribute at most $41^3 \cdot 7200^2 (X_r^2 / r^3) < 4 \times 10^{12} D^{2\alpha} s^3 g_s^2$.
- *Far centers ($20 r < |m' - m| \le 2s$):* Write $s / r = 2^P$ ($P = 48 j_* \ge 48$). Cover $\{20 r < |m' - m| \le 2s\}$ by the sets $\mathcal{S}_k := \{m' \in W : |m' - m| > 20 r \text{ and } 2^k r < |m' - m| \le 2^{k+1} r\}$ for $k = 4, \dots, P$ (since $2^4 = 16 < 20$ and $2^{P+1} r = 2s$). Put $t_k := 2^{k-1} r \in [8r, s/2] \subset [r, s]$. For $m' \in \mathcal{S}_k$, $u \in m + \Lambda_{5r}$, and $v \in m' + \Lambda_{5r}$, $|u - v| \ge |m' - m| - 10 r > \frac{1}{2}|m' - m| > t_k$, so $G_\beta(U_m, U_{m'}) \le g(t_k) \le \frac{3}{4} X_{t_k} / t_k^3$. Since $|\mathcal{S}_k| \le |\Lambda_{4 t_k}| = (8 t_k + 1)^3 \le 729 t_k^3$, (7.10) bounds the $\mathcal{S}_k$ sum by $\frac{729 \cdot 9}{16} (X_{t_k}^2 / t_k^3) < 411 D^{2\alpha} 2^{(k - 1 - P)/8} s^3 g_s^2$. Since $\sum_{\ell=0}^\infty 2^{-\ell/8} = (1 - 2^{-1/8})^{-1} < 13$ (as $(12/13)^8 > 1/2$), summing over $k = 4, \dots, P$ gives at most $411 \cdot 13 D^{2\alpha} s^3 g_s^2 < 6000 D^{2\alpha} s^3 g_s^2$.

Thus $\sum_{m' \in W} G_\beta(U_m, U_{m'})^2 \le 5 \times 10^{12} D^{2\alpha} s^3 g_s^2$. Summing over $m \in W$, dividing, and using $2 |\Lambda_s|^3 |W| / (8 s^3) > 2 \cdot 8^4 s^9 / 8 = 1024 s^9$ and $s^9 g_s^2 = s^3 X_s^2$ gives (with $D^{2\alpha} = 2^{150}$)
$$
D_4(\beta) \ge \frac{1024}{5 \times 10^{12}} \frac{c_A^4 c_1^2}{D^{2\alpha}}\, s^3 X_s^2 > \frac{c_A^4 c_1^2}{10^{12} D^{2\alpha}}\, s^3 X_s^2 \ge c_{D4}\, s^3 X_s^2.
$$

*Case 2: $X_{D s_j} > D^\alpha X_{s_j}$ for all $0 \le j \le J$.* Then $X_{s_j} \le (s_j / s)^\alpha X_s$ for all $0 \le j \le J$, and by maximality of $J$, $r_0 \le s_J < D r_0$. For every real $t_0 \in [1, s]$: if $t_0 \ge s_J$, then $X_{t_0} \le D^\alpha (t_0 / s)^\alpha X_s \le (D r_0)^\alpha (t_0 / s)^\alpha X_s$ as in Case 1; if $1 \le t_0 < s_J$, then $X_{t_0} \le X_{s_J} \le (s_J / s)^\alpha X_s \le (D r_0 / s)^\alpha X_s \le (D r_0)^\alpha (t_0 / s)^\alpha X_s$. Hence $X_{t_0}^2 / t_0^3 \le (D r_0)^{2\alpha} (t_0 / s)^{1/8} s^3 g_s^2$ for all $t_0 \in [1, s]$.

Apply Proposition 5.2 once to $(A, A, A, A)$ with $b(u, v) = \mathbf{1}_W(u) \mathbf{1}_{u = v}$. For every $u \in W$, $c_A g_s \le G_\beta(A, u) \le g_s$ (as in Case 1 with $u = m$) and $J_\beta(A, u, A, u) = G_\beta(A, u)^2 \ge c_A^2 g_s^2$, so the left-hand side of (5.3) is at least $|W|^2 c_A^8 g_s^8$, while the diagram sum on the right is at most $8 g_s^4 \sum_{u, w \in W} G_\beta(u, w)^2$. Fix $u \in W$: the term $w = u$ equals $1 \le X_1^2 \le (D r_0)^{2\alpha} s^3 g_s^2$. Covering $W \setminus \{u\}$ by $\{w \in W : 2^k \le |w - u| \le 2^{k+1}\}$ for $k = 0, 1, \dots, K$ (recall $s = 2^K$, so $t_k := 2^k \in [1, s]$ and $|\Lambda_{2 t_k}| = (4 t_k + 1)^3 \le 125 t_k^3$), shell $k$ contributes at most $\frac{125 \cdot 9}{16} (X_{t_k}^2 / t_k^3) < 71 (D r_0)^{2\alpha} 2^{(k - K)/8} s^3 g_s^2$. Summing gives $\sum_{w \in W} G_\beta(u, w)^2 \le (1 + 71 \cdot 13)(D r_0)^{2\alpha} s^3 g_s^2 < 1000 (D r_0)^{2\alpha} s^3 g_s^2$. Using $2 |\Lambda_s|^3 |W| / (8 s^3) > 1024 s^9$ again (and $(D r_0)^{2\alpha} = 2^{150} \cdot 2^{35312500}$, bounded above via $2^{93} < 10^{28}$ in `verify.py`),
$$
D_4(\beta) \ge \frac{1024}{1000} \frac{c_A^8}{(D r_0)^{2\alpha}}\, s^3 X_s^2 > \frac{c_A^8}{100 (D r_0)^{2\alpha}}\, s^3 X_s^2 \ge c_{D4}\, s^3 X_s^2.
$$
All three final comparisons with $c_{D4} = 10^{-54200000}$ are verified in exact arithmetic in `verify.py`. $\square$

*Proof of Theorem 1.2.* Let $\beta \in [1/6, \beta_c)$ satisfy $\chi := \chi_2(\beta) = \chi(\beta) > (2 r_0 + 1)^3 / \epsilon'$. Since $X_{2^k} \uparrow \chi$ as $k \to \infty$ and $\epsilon' \in (0, 1)$, the smallest dyadic integer $s$ with $X_s \ge \epsilon' \chi$ exists. Since $X_{r_0} \le |\Lambda_{r_0}| = (2 r_0 + 1)^3 < \epsilon' \chi$ and $r_0$ is dyadic, we have $s > r_0$, so $s/2 \ge r_0 \ge 1$ is dyadic and satisfies $X_{s/2} < \epsilon' \chi$. By Proposition 3.5(2),
$$
X_s \le 8000 \cdot 2^2 X_{s/2} = 32000 X_{s/2} < 32000 \epsilon' \chi = \epsilon_0 \chi, \qquad X_{M s} \le 8000 M^2 X_s < 8000 M^2 \epsilon_0 \chi = 10^{-5} \chi.
$$
Therefore Proposition 7.6 applies and gives $D_4(\beta) \ge c_{D4} s^3 X_s^2 \ge c_{D4} (\epsilon')^2 s^3 \chi^2$, so $R := R(\beta) = (D_4(\beta)/\chi^2)^{1/3} \ge \kappa_R s$.

Now let $b \in (0, 1]$ satisfy $b R \ge 1$. If $b R \ge s$, then $X_{bR} \ge X_s \ge \epsilon' \chi \ge c_{\mathrm{box}} \chi \ge c_{\mathrm{box}} b^2 \chi$ (since $c_{\mathrm{box}} \le \epsilon'$ and $b \le 1$). If $1 \le b R < s$, the real-radius bound of Proposition 3.5(2) gives $X_s \le 32000 (s / (bR))^2 X_{bR}$, so
$$
\frac{X_{bR}}{\chi} \ge \frac{b^2 R^2}{32000 s^2}\,\frac{X_s}{\chi} \ge \frac{\kappa_R^2 \epsilon'}{32000}\,b^2 \ge c_{\mathrm{box}}\, b^2,
$$
since $(32000 c_{\mathrm{box}})^3 \le c_{D4}^2 (\epsilon')^7 = (\kappa_R^2 \epsilon')^3$ (verified in `verify.py`). Finally, for any integer $k_0 \ge 1$ with $2^{k_0} \ge r_0$, once $\beta \in [1/6, \beta_c)$ satisfies $\chi(\beta) > (2 \cdot 2^{k_0} + 1)^3 / \epsilon'$ (which also implies $\chi(\beta) > (2 r_0 + 1)^3 / \epsilon'$), we have $X_{2^{k_0}} \le (2 \cdot 2^{k_0} + 1)^3 < \epsilon' \chi(\beta)$ and hence $s > 2^{k_0}$, giving $R(\beta) \ge \kappa_R s > \kappa_R 2^{k_0}$; since $\beta_c > 1/6$ and $\chi(\beta) \to \infty$ as $\beta \uparrow \beta_c$ (Lemma 2.3(2)–(3)), it follows that $\lim_{\beta \uparrow \beta_c} R(\beta) = \infty$. $\square$

---

## 8. Quantitative Lee–Yang kernel stability and proofs of Theorems 1.3 and 1.1

### 8.1. Generating kernel, pointwise domination, and single-zero identities

Set $Q_0(s) := 1$, $Q_4(s) := (2 + s)/6$, and $Q_6(s) := (16 + 16 s + s^2)/120$. For $j \in \{0, 4, 6\}$ and $t \in \mathbb{R}$, define
$$
H_0(t) := \frac{t^2}{4 \sinh^2(\pi t / 2)} \quad (H_0(0) := \pi^{-2}), \qquad H_j(t) := Q_j(-t^2) H_0(t).
$$
Since $H_0(t) = O(t^2 e^{-\pi |t|})$ as $|t| \to \infty$, for every $z \in \mathbb{C}$ with $|\operatorname{Im} z| < \pi$ the integral
$$
W_j(z) := \int_{-\infty}^\infty H_j(t) e^{i z t} \frac{dt}{2\pi} \qquad (j \in \{0, 4, 6\})
$$
converges absolutely and defines an even holomorphic function on $\{|\operatorname{Im} z| < \pi\}$, real on $\mathbb{R}$, satisfying $W_j = Q_j(\partial_z^2) W_0$ (by differentiating under the integral sign).

**Lemma 8.1 (Kernel formulas, shift bound, and domination; cf. [Yu26, §3], [CX26, Lemma 3.2], [Dam26, `kernels.md`]).**
1. *For all $z \in \mathbb{C}$ with $\operatorname{Re} z > 0$ and $|\operatorname{Im} z| < \pi$ (thereby also extending $W_0$ holomorphically to $\{\operatorname{Re} z > 0\}$),*
   $$
   W_0(z) = \frac{4}{\pi^2} \sum_{n=1}^\infty (z n^2 - n) e^{-2 n z}. \tag{8.1}
   $$
   *For all $z$ in $\{|\operatorname{Im} z| < \pi\} \setminus \{0\}$, writing $v := \coth z$,*
   $$
   \begin{aligned}
   \pi^2 W_0(z) &= (v^2 - 1)(z v - 1), \\
   3 \pi^2 W_4(z) &= (v^2 - 1)\big[z(6 v^3 - 3 v) - (6 v^2 - 1)\big], \\
   5 \pi^2 W_6(z) &= (v^2 - 1)\big[z v(15 v^4 - 12 v^2 + 1) - v^2(15 v^2 - 7)\big].
   \end{aligned} \tag{8.2}
   $$
   *In particular, $W_0, W_4, W_6 \in L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})$, and $\int_{\mathbb{R}} W_j(u) e^{-i t u}\,du = H_j(t)$ for all $t \in \mathbb{R}$.*
2. *For all $u \in \mathbb{R}$, $W_0(u) = \frac{1}{4\pi^2} \int_{-\infty}^\infty \operatorname{sech}^2(u - y)\operatorname{sech}^2(y)\,dy > 0$, and for all $x, u \in \mathbb{R}$,*
   $$
   W_0(x - u) \le e^{2 |x|} W_0(u). \tag{8.3}
   $$
3. *For all $x \in \mathbb{R}$, $W_4(x) \ge \frac{1}{5} W_0(x) > 0$ and $W_6(x) \ge \frac{8}{175} W_0(x) > 0$.*

*Proof.* (1) Fix $x > 0$ and an integer $m \ge 1$, and integrate $f(t) := \frac{t^2 e^{i x t}}{8\pi \sinh^2(\pi t / 2)}$ counterclockwise around the rectangle $[-R_1, R_1] \times [0, 2m + 1]$ ($R_1 > 0$). Note $t = 0$ is a removable singularity, and the only poles inside are double poles at $t = 2 i n$ ($1 \le n \le m$). On the vertical sides $t = \pm R_1 + i y$, $|\sinh(\pi t / 2)|^2 = \sinh^2(\pi R_1 / 2) + \sin^2(\pi y / 2) \ge \sinh^2(\pi R_1 / 2)$ and $|e^{ixt}| = e^{-xy} \le 1$, so their integrals vanish as $R_1 \to \infty$. On the top side $t = u + i(2m + 1)$, $\sinh(\pi t / 2) = (-1)^m i \cosh(\pi u / 2)$, so $|f(t)| \le \frac{u^2 + (2m+1)^2}{8\pi \cosh^2(\pi u / 2)} e^{-(2m+1)x}$, whose integral over $u \in \mathbb{R}$ is $O((2m+1)^2 e^{-(2m+1)x}) \to 0$ as $m \to \infty$. At $t = 2 i n + \varepsilon$, $\sinh^2(\pi t / 2) = \sinh^2(\pi \varepsilon / 2) = \frac{\pi^2 \varepsilon^2}{4}(1 + O(\varepsilon^2))$ (no $\varepsilon^3$ term), so
$$
2\pi i \operatorname{Res}_{t = 2 i n} f(t) = 2\pi i \cdot \frac{1}{2\pi^3} \left.\frac{d}{dt}(t^2 e^{i x t})\right|_{t = 2 i n} = \frac{i}{\pi^2}(4 i n - 4 i x n^2) e^{-2 n x} = \frac{4}{\pi^2}(x n^2 - n) e^{-2 n x}.
$$
Letting $R_1 \to \infty$ and then $m \to \infty$ proves (8.1) for real $z = x > 0$. Since the series in (8.1) converges locally uniformly on $\{\operatorname{Re} z > 0\}$, the identity theorem yields (8.1) on $\{\operatorname{Re} z > 0,\, |\operatorname{Im} z| < \pi\}$ (and extends $W_0$ holomorphically to $\{\operatorname{Re} z > 0\}$). With $q := e^{-2z}$ ($|q| < 1$), $\sum_{n \ge 1} n q^n = \frac{q}{(1 - q)^2}$, $\sum_{n \ge 1} n^2 q^n = \frac{q(1 + q)}{(1 - q)^3}$, $\frac{4q}{(1-q)^2} = \sinh^{-2} z = v^2 - 1$, and $\frac{1+q}{1-q} = v$, yielding the first formula in (8.2) on $\{\operatorname{Re} z > 0\}$ and hence on $\{|\operatorname{Im} z| < \pi\} \setminus \{0\}$ by analytic continuation (since $\sinh z$ vanishes in that strip only at $z = 0$). Applying $Q_4(\partial_z^2)$ and $Q_6(\partial_z^2)$ with $\partial_z v = 1 - v^2$ gives the other two formulas in (8.2) (verified in exact polynomial arithmetic over $\mathbb{Q}[z, v]$ in `verify.py`). As $|u| \to \infty$ ($u \in \mathbb{R}$), $v^2 - 1 = \sinh^{-2} u = O(e^{-2|u|})$ and $|v| \to 1$, so $W_j(u) = O((1 + |u|) e^{-2|u|})$; together with continuity at $0$, this gives $W_j \in L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})$, and Fourier inversion gives $\int_{\mathbb{R}} W_j(u) e^{-itu}\,du = H_j(t)$.

(2) For $t \in \mathbb{R} \setminus \{0\}$, integrate $e^{-i t u} \operatorname{sech}^2 u$ around $[-R_1, R_1] \times [0, \pi]$. Since $\cosh^2(u + i\pi) = \cosh^2 u$, $|\cosh(\pm R_1 + i y)|^2 = \sinh^2 R_1 + \cos^2 y \ge \sinh^2 R_1$, and at $u = i\pi/2 + \varepsilon$ we have $\cosh^2 u = -\sinh^2 \varepsilon = -\varepsilon^2(1 + O(\varepsilon^2))$, letting $R_1 \to \infty$ gives
$$
(1 - e^{\pi t}) \int_{-\infty}^\infty \operatorname{sech}^2(u) e^{-i t u}\,du = 2\pi i \left(-\left.\frac{d}{du} e^{-i t u}\right|_{u = i\pi/2}\right) = -2\pi t e^{\pi t / 2},
$$
so $\int_{\mathbb{R}} \operatorname{sech}^2(u) e^{-itu}\,du = \frac{\pi t}{\sinh(\pi t / 2)}$ (also at $t = 0$, where both equal $2$). Hence the Fourier transform of $\frac{1}{4\pi^2}(\operatorname{sech}^2 * \operatorname{sech}^2) \in L^1(\mathbb{R}) \cap C(\mathbb{R})$ is $\frac{1}{4\pi^2} \frac{\pi^2 t^2}{\sinh^2(\pi t/2)} = H_0(t) \in L^1(\mathbb{R})$, and Fourier inversion gives $W_0 = \frac{1}{4\pi^2}(\operatorname{sech}^2 * \operatorname{sech}^2) > 0$. For all $w, x \in \mathbb{R}$, $\cosh(w - x) = \frac{1}{2}(e^{w-x} + e^{-w+x}) \ge e^{-|x|} \cosh w$, so $\operatorname{sech}^2(w - x) \le e^{2|x|} \operatorname{sech}^2(w)$. Putting $w = u - y$ and integrating against $\frac{1}{4\pi^2}\operatorname{sech}^2(y)$ gives $W_0(x - u) = W_0(u - x) \le e^{2|x|} W_0(u)$.

(3) For $x \in \mathbb{R} \setminus \{0\}$, set $s := \tanh x \in (-1, 1) \setminus \{0\}$, so $v = 1/s$, $v^2 - 1 = (1 - s^2)/s^2$, and $x = \operatorname{atanh} s = \sum_{k=0}^\infty \frac{s^{2k+1}}{2k+1}$. Substituting into (8.2) (the terms of degree $1, 3$ in $W_4$ and $1, 3, 5$ in $W_6$ cancel, and the general coefficients are verified as exact polynomials in $m$ in `verify.py`) yields
$$
\pi^2 W_0(x) = (1 - s^2) \sum_{m=0}^\infty \frac{s^{2m}}{2m + 3},
$$
$$
\pi^2 W_4(x) = \frac{1 - s^2}{3 s^5}\big[(6 - 3 s^2) x - 6 s + s^3\big] = (1 - s^2) \sum_{m=0}^\infty \frac{2m + 1}{2m + 5}\,\frac{s^{2m}}{2m + 3},
$$
$$
\pi^2 W_6(x) = \frac{1 - s^2}{5 s^7}\big[(15 - 12 s^2 + s^4) x - 15 s + 7 s^3\big] = (1 - s^2) \sum_{m=0}^\infty \frac{8(2m + 1)(m + 1)}{5(2m + 5)(2m + 7)}\,\frac{s^{2m}}{2m + 3}.
$$
For every integer $m \ge 0$, $5(2m + 1) - (2m + 5) = 8m \ge 0$ and $35(2m + 1)(m + 1) - (2m + 5)(2m + 7) = 66 m^2 + 81 m \ge 0$, so $\frac{2m+1}{2m+5} \ge \frac{1}{5}$ and $\frac{8(2m+1)(m+1)}{5(2m+5)(2m+7)} \ge \frac{8}{175}$. Since $1 - s^2 > 0$ and $s^{2m} \ge 0$, both inequalities hold for $x \ne 0$, and by continuity at $x = 0$ as well (with equality). $\square$

For $y > 0$ and $u \in \mathbb{R}$ ($u \ne 0$ when $y = \pi$), define
$$
K_y(u) := \frac{1}{2} \ln \frac{(u^2 + (y - \pi)^2)(u^2 + (y + \pi)^2)}{(u^2 + y^2)^2},
$$
and set $P_4(y) := \frac{1}{3 y^2} - \frac{1}{y^4}$, $P_6(y) := \frac{1}{y^6} - \frac{4}{5 y^4} + \frac{2}{15 y^2}$.

**Lemma 8.2 (Single-zero identities and remainder bounds; cf. [Yu26, §4], [CX26, Prop. 3.1], [Dam26, `kernels.md`]).**
1. *For every $y \ge 2\pi$ and every $u \in \mathbb{R}$, $|K_y(u)| \le 4\pi^2 / y^2$. For every $y > 0$, $K_y$ is integrable against $W_0(x - \cdot)$, $W_4$, and $W_6$ (for every $x \in \mathbb{R}$).*
2. *For $j \in \{4, 6\}$ and $y > 0$, set $F_j(y) := P_j(y) - \int_{\mathbb{R}} W_j(u)(-K_y(u))\,du$. Then $F_j(y) = 0$ for all $y \ge \pi$, $F_4(y) \ge 0$ for all $y \ge \pi/2$, and $F_6(y) \ge 0$ for all $y > 0$.*
3. *For every $y > 0$ and $x \in \mathbb{R}$,*
   $$
   \frac{2(y^2 - x^2)}{(x^2 + y^2)^2} = 2 \int_{\mathbb{R}} W_0(x - u)(-K_y(u))\,du + \mathbf{1}_{0 < y < \pi}\, K_0(\pi - y, x), \tag{8.4}
   $$
   *where for $d \in (0, \pi)$, $K_0(d, x) := 4\pi \int_0^d \operatorname{Re} W_0(x + i u)\,du$. Moreover, for all $d \in (0, \pi)$ and all $x \ge 1$,*
   $$
   K_0(d, 0) = \frac{2d - \sin(2d)}{\pi \sin^2 d} > \frac{4}{3\pi}\,d > 0, \qquad |K_0(d, x)| \le 24(x + 5) e^{-2x} K_0(d, 0). \tag{8.5}
   $$

*Proof.* (1) Put $\phi(s) := \frac{1}{2}\ln(u^2 + s^2)$ ($s > 0$). Then $\phi''(s) = (u^2 - s^2)/(u^2 + s^2)^2$ satisfies $|\phi''(s)| \le (u^2 + s^2)^{-1} \le s^{-2}$. By Taylor's formula with integral remainder, $K_y(u) = \phi(y + \pi) + \phi(y - \pi) - 2\phi(y) = \int_0^\pi (\pi - t)(\phi''(y + t) + \phi''(y - t))\,dt$. For $y \ge 2\pi$ and $t \in [0, \pi]$, $y \pm t \ge y/2$, so $|K_y(u)| \le \pi^2 \cdot (4/y^2) = 4\pi^2 / y^2$. For $y \in (0, 2\pi) \setminus \{\pi\}$, $K_y$ is continuous and bounded on $\mathbb{R}$ (since $K_y(u) \to 0$ as $|u| \to \infty$); for $y \in [\pi, 3\pi/2]$, $|K_y(u)| \le |\ln|u||\,\mathbf{1}_{0 < |u| \le 1} + C$ for an absolute constant $C$ (as $u^2 \le u^2 + (y - \pi)^2 \le 1 + \pi^2/4$ for $|u| \le 1$, and $\frac{u^2}{u^2 + (3\pi/2)^2} \le \frac{u^2 + (y-\pi)^2}{u^2 + y^2} \le 1 \le \frac{u^2 + (y+\pi)^2}{u^2 + y^2} \le 1 + (5\pi/2)^2$ for $|u| > 1$). Since $W_j \in L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})$ and $\ln|u| \in L^1([-1, 1])$, integrability follows (and dominated convergence applies as $y \downarrow \pi$).

(2)–(3) For any $b_1, b_2 > 0$ and $u \in \mathbb{R}$, integrating $\int_0^\infty e^{-bt} \cos(tu)\,dt = \frac{b}{u^2 + b^2}$ over $b$ from $b_1$ to $b_2$ (Fubini is justified since $e^{-bt} \le e^{-\min(b_1, b_2) t}$) gives $\frac{1}{2}\ln\frac{u^2 + b_2^2}{u^2 + b_1^2} = \int_0^\infty \frac{e^{-b_1 t} - e^{-b_2 t}}{t}\cos(tu)\,dt$. Applying this to $(y, |y - \pi|)$ and $(y, y + \pi)$ for $y \in (0, \infty) \setminus \{\pi\}$ gives
$$
-K_y(u) = \int_0^\infty \Delta_y(t) \cos(tu)\,\frac{dt}{t}, \qquad \Delta_y(t) := e^{-|y - \pi| t} + e^{-(y + \pi) t} - 2 e^{-y t}.
$$
Since $\Delta_y(t)/t$ is bounded near $t = 0$ and $O(e^{-\min(y, |y - \pi|) t})$ as $t \to \infty$, we have $\Delta_y(t)/t \in L^1(0, \infty)$. For $j \in \{0, 4, 6\}$ and $x \in \mathbb{R}$, Fubini and Lemma 8.1(1) ($\int_{\mathbb{R}} W_j(x - u)\cos(tu)\,du = \operatorname{Re}(e^{itx} \int W_j(w) e^{-itw}\,dw) = H_j(t)\cos(tx)$) yield
$$
\int_{\mathbb{R}} W_j(x - u)(-K_y(u))\,du = \int_0^\infty H_j(t)\,\Delta_y(t)\cos(tx)\,\frac{dt}{t}.
$$
Note that $e^{-(y - \pi) t} + e^{-(y + \pi) t} - 2 e^{-y t} = 4 e^{-y t} \sinh^2(\pi t / 2)$, so $H_j(t) \cdot 4 e^{-yt} \sinh^2(\pi t / 2) / t = t Q_j(-t^2) e^{-yt}$ for every $y > 0$. Using $\int_0^\infty t^m e^{-yt}\,dt = m! / y^{m+1}$ gives $\int_0^\infty t Q_j(-t^2) e^{-yt}\,dt = P_j(y)$ for $j \in \{4, 6\}$, and for $j = 0$, $\int_0^\infty t e^{-yt} \cos(tx)\,dt = \operatorname{Re}((y - ix)^{-2}) = \frac{y^2 - x^2}{(x^2 + y^2)^2}$.

If $y > \pi$, then $|y - \pi| = y - \pi$, so $F_j(y) = 0$ ($j = 4, 6$, taking $x = 0$ and using evenness of $W_j$) and (8.4) holds. Letting $y \downarrow \pi$ by dominated convergence (from part (1)) gives both at $y = \pi$.

If $0 < y < \pi$, set $d := \pi - y \in (0, \pi)$, so $e^{-(y-\pi)t} - e^{-|y-\pi|t} = e^{dt} - e^{-dt} = 2\sinh(dt)$. Since $|H_j(t)| \cosh(dt) = O((1 + t^6) e^{-(\pi - d) t}) \in L^1(0, \infty)$, Fubini gives
$$
2 \int_0^\infty H_j(t) \sinh(dt) \cos(tx)\,\frac{dt}{t} = 2 \int_0^d \left(\int_0^\infty H_j(t) \cosh(ut) \cos(tx)\,dt\right) du = 2\pi \int_0^d \operatorname{Re} W_j(x + i u)\,du,
$$
because $H_j$ is even and real, so $\operatorname{Re} W_j(x + iu) = \int_0^\infty H_j(t) \cos(tx) \frac{e^{-ut} + e^{ut}}{2\pi}\,dt$. For $j = 0$, multiplying by $2$ gives (8.4). For $j \in \{4, 6\}$ at $x = 0$, $W_j(iu)$ is real and $F_j(\pi - d) = 2\pi \int_0^d W_j(iu)\,du$.

To evaluate these integrals for $d \in (0, \pi)$, put $b_0 := \cot d$ (smooth on $(0, \pi)$, with $b_0' = -(1 + b_0^2)$ and $\coth(id) = -i b_0$), and define
$$
\begin{aligned}
\pi G_0(d) &:= d(1 + b_0^2) - b_0 = \frac{2d - \sin(2d)}{2\sin^2 d}, \\
\pi G_4(d) &:= b_0(b_0^2 + \tfrac{2}{3}) - d(1 + b_0^2) b_0^2, \\
\pi G_6(d) &:= d(1 + b_0^2) b_0^2(b_0^2 + \tfrac{1}{5}) - b_0^3(b_0^2 + \tfrac{13}{15}).
\end{aligned}
$$
Differentiating in $d$ and substituting $z = id$, $v = -i b_0$ into (8.2) gives $G_j'(d) = 2\pi W_j(id)$ on $(0, \pi)$ for $j \in \{0, 4, 6\}$ (verified in exact polynomial arithmetic over $\mathbb{Q}[d, b_0]$ in `verify.py`).
- For $j = 0$: as $d \downarrow 0$, $0 \le 2d - \sin(2d) \le \frac{(2d)^3}{6}$ and $\sin d \ge \frac{2}{\pi} d$, so $G_0(d) \to 0$. Thus $K_0(d, 0) = 2 G_0(d) = \frac{2d - \sin(2d)}{\pi \sin^2 d}$. Put $h_0(d) := 2d - \sin(2d) - \frac{4}{3} d \sin^2 d$. Then $h_0(0) = 0$ and $h_0'(d) = 4\sin^2 d - \frac{4}{3}\sin^2 d - \frac{8}{3} d \sin d \cos d = \frac{8}{3} \sin d (\sin d - d \cos d) > 0$ on $(0, \pi)$ (since $\sin d > 0$ and $\frac{d}{dd}(\sin d - d\cos d) = d\sin d > 0$). Hence $h_0(d) > 0$, giving the first part of (8.5).
- For $j = 4$ and $d \in (0, \pi/2)$: put $z := \tan d = 1/b_0 > 0$. Then $\pi G_4(d) = (1 + b_0^2) b_0^2 h_4(z)$ where $h_4(z) := \frac{z(3 + 2 z^2)}{3(1 + z^2)} - \arctan z$. We have $h_4(0) = 0$ and $h_4'(z) = \frac{2 z^4}{3(1 + z^2)^2} > 0$ (verified in `verify.py`), so $0 < h_4(z) \le \frac{2}{15} z^5$. Hence $0 < \pi G_4(d) = \frac{1 + z^2}{z^4} h_4(z) \le \frac{2}{15} z(1 + z^2) \to 0$ as $d \downarrow 0$. Thus $F_4(\pi - d) = G_4(d)$ on $(0, \pi)$, with $F_4(\pi - d) > 0$ for $d \in (0, \pi/2)$ and $F_4(\pi/2) = G_4(\pi/2) = 0$ (as $b_0 = 0$).
- For $j = 6$ and $d \in (0, \pi/2)$: with $z = \tan d = 1/b_0 > 0$, $\pi G_6(d) = (1 + b_0^2) b_0^2 (b_0^2 + \frac{1}{5}) h_6(z)$ where $h_6(z) := \arctan z - \frac{z(15 + 13 z^2)}{15 + 18 z^2 + 3 z^4}$ (noting $15 + 18 z^2 + 3 z^4 = 3(1 + z^2)(5 + z^2)$). We have $h_6(0) = 0$ and $h_6'(z) = \frac{48 z^6}{(15 + 18 z^2 + 3 z^4)^2} > 0$ (verified in `verify.py`), so $0 < h_6(z) \le \frac{48}{225 \cdot 7} z^7$. Hence $0 < \pi G_6(d) = \frac{(1 + z^2)(5 + z^2)}{5 z^6} h_6(z) \to 0$ as $d \downarrow 0$, so $F_6(\pi - d) = G_6(d)$ on $(0, \pi)$. Thus $F_6(\pi - d) > 0$ on $(0, \pi/2)$, $F_6(\pi/2) = 0$, and for $d \in (\pi/2, \pi)$ we have $b_0 = \cot d < 0$, so both $d(1 + b_0^2) b_0^2 (b_0^2 + \frac{1}{5}) > 0$ and $-b_0^3(b_0^2 + \frac{13}{15}) > 0$, giving $F_6(\pi - d) > 0$.

Finally, for $x \ge 1$ and $u \in (0, d) \subset (0, \pi)$, apply (8.1) at $z = x + i u$. Since $|z n^2 - n| \le (|z| + 1) n^2 \le (x + \pi + 1) n^2 < (x + 5) n^2$ (as $\pi < 4$) and $e^{-2x} \le e^{-2} < 1/7$,
$$
|W_0(x + i u)| \le \frac{4}{\pi^2}(x + 5) e^{-2x} \sum_{n=1}^\infty n^2 7^{-(n-1)} = \frac{4}{\pi^2}(x + 5) e^{-2x} \frac{1 + 1/7}{(1 - 1/7)^3} < \frac{8}{\pi^2}(x + 5) e^{-2x}.
$$
Integrating over $u \in (0, d)$ and multiplying by $4\pi$ gives $|K_0(d, x)| \le \frac{32}{\pi} d (x + 5) e^{-2x} = 24(x + 5) e^{-2x} \cdot \frac{4}{3\pi} d \le 24(x + 5) e^{-2x} K_0(d, 0)$, completing (8.5). $\square$

### 8.2. Quantitative magnetization bounds and proofs of Theorems 1.3 and 1.1

For $\beta \in [0, \beta_c)$, abbreviate $p(h) := p(\beta, h)$, $\chi := \chi_2(\beta)$, $D_4 := D_4(\beta) = -\chi_4(\beta)$, $\theta := \theta(\beta)$, $A := A(\beta)$, and $B := B(\beta)$. Define the two positive field scales and deficits
$$
a_4 := \frac{2\theta}{\pi}, \qquad \delta_4 := \frac{1}{6} - \frac{2 B}{\pi^2} = \frac{2}{\pi^2}\left(\frac{\pi^2}{12} - B\right), \qquad C_1^{(4)} := 10,
$$
$$
a_6 := \sqrt{\frac{2\chi}{D_4}}, \qquad \delta_6 := \frac{A - 4}{60}, \qquad C_1^{(6)} := \frac{175}{4}.
$$
For any $a > 0$ and $x \in \mathbb{R}$, set $M_a(x) := \frac{p'(a x)}{\chi a}$, so $M_a'(x) = \frac{p''(a x)}{\chi}$.

**Proposition 8.3 (Quantitative stability of the scaled magnetization).** *Let $\beta \in [0, \beta_c)$. Then $\delta_4 \ge 0$ (hence $a_4 \le a_6$ and $\chi a_k^2 \le 2 / R(\beta)^3$ for $k \in \{4, 6\}$) and $\delta_6 \ge 0$. Moreover, for each $k \in \{4, 6\}$ and every real $x \ge 1$,*
$$
M_{a_k}'(x) \le 24(x + 5) e^{-2x} + C_1^{(k)} e^{2x} \delta_k, \qquad 0 \le M_{a_k}(x) \le 12 + \frac{C_1^{(k)}}{2} e^{2x} \delta_k. \tag{8.6}
$$

*Proof.* Fix an integer $n \ge 1$. Within this proof only, abbreviate $V_n := |\Lambda_n|$, $Z_n(h) := Z_{\Lambda_n}(\beta, h)$, $p_n(h) := p_{\Lambda_n}(\beta, h)$ (for the centered cube $\Lambda_n$), $\chi_n := p_n''(0) > 0$, $D_{4, n} := -p_n^{(4)}(0)$, $\chi_{6, n} := p_n^{(6)}(0)$, and let $(\alpha_j)_{j \ge 1}$ be the positive zero ordinates of $Z_n$ from Lemma 2.4. Put $S_m := V_n^{-1} \sum_{j=1}^\infty \alpha_j^{-m}$; by (2.12), $\chi_n = 2 S_2$, $D_{4, n} = 12 S_4$, and $\chi_{6, n} = 240 S_6$.

Fix $k \in \{4, 6\}$, put $a := a_k > 0$ (independent of $n$), and set $y_j := \alpha_j / a$. When $k = 4$, Proposition 2.7(3) gives $\alpha_j \ge \alpha_1(\Lambda_n, \beta) \ge \theta$, so $y_j \ge \pi/2$ for every $j \ge 1$. For $u \in \mathbb{R} \setminus \{0\}$, $Z_n(a(u + i\pi)) \ne 0$ (since all zeros lie on $i\mathbb{R}$), and $|Z_n(a u + i \pi a)| \le Z_n(a u)$ by the triangle inequality (all spin weights at real field $au$ are positive). Hence
$$
g_n(u) := \frac{1}{V_n \chi_n a^2} \ln \frac{Z_n(a u)}{|Z_n(a(u + i\pi))|} \ge 0 \qquad (u \in \mathbb{R} \setminus \{0\}).
$$
From (2.10), $|1 + (u + i\pi)^2 / y_j^2| / (1 + u^2 / y_j^2) = \sqrt{(u^2 + (y_j - \pi)^2)(u^2 + (y_j + \pi)^2)} / (u^2 + y_j^2)$, so taking logarithms gives $\sum_{j=1}^\infty (-K_{y_j}(u)) = V_n \chi_n a^2 g_n(u)$ for every $u \ne 0$. Because only finitely many $j$ have $y_j < 2\pi$ and $\sum_{y_j \ge 2\pi} y_j^{-2} < \infty$, Lemma 8.2(1) and Fubini's theorem justify interchanging $\sum_{j=1}^\infty$ and $\int_{\mathbb{R}}$ against $W_k$ and against $W_0(x - \cdot)$.

Summing Lemma 8.2(2) over $j \ge 1$, dividing by $V_n \chi_n a^2$, and dropping $F_k(y_j) \ge 0$ (valid for all $y_j \ge \pi/2$ when $k = 4$, and all $y_j > 0$ when $k = 6$) yields
$$
0 \le \int_{\mathbb{R}} W_k(u) g_n(u)\,du \le \frac{1}{V_n \chi_n a^2} \sum_{j=1}^\infty P_k(y_j) =: \delta_{k, n},
$$
where
$$
\delta_{4, n} = \frac{S_2 / 3 - a_4^2 S_4}{\chi_n} = \frac{1}{6} - \frac{a_4^2 D_{4, n}}{12 \chi_n}, \qquad \delta_{6, n} = \frac{a_6^4 S_6 - \frac{4}{5} a_6^2 S_4 + \frac{2}{15} S_2}{\chi_n} = \frac{a_6^4 \chi_{6, n}}{240 \chi_n} - \frac{a_6^2 D_{4, n}}{15 \chi_n} + \frac{1}{15}.
$$
By Lemma 8.1(3) and $g_n \ge 0$, $2 \int_{\mathbb{R}} W_0(u) g_n(u)\,du \le C_1^{(k)} \delta_{k, n}$ (since $2 \cdot 5 = 10$ and $2 \cdot \frac{175}{8} = \frac{175}{4}$).

Next, put $M_{a, n}(x) := \frac{p_n'(a x)}{\chi_n a}$. Differentiating $\ln(Z_n(ax)/Z_n(0)) = \sum_{j=1}^\infty \ln(1 + x^2 / y_j^2)$ termwise (uniformly convergent on compact subsets of $\mathbb{R}$ since $\sum_j y_j^{-2} < \infty$) gives
$$
M_{a, n}(x) = \frac{1}{V_n \chi_n a^2} \sum_{j=1}^\infty \frac{2 x}{x^2 + y_j^2}, \qquad M_{a, n}'(x) = \frac{1}{V_n \chi_n a^2} \sum_{j=1}^\infty \frac{2(y_j^2 - x^2)}{(x^2 + y_j^2)^2}.
$$
In particular, $M_{a, n}(x) \ge 0$ for all $x \ge 0$, $M_{a, n}'(0) = 1$, and $M_{a, n}'(t) \le \frac{1}{V_n \chi_n a^2} \sum_j \frac{2}{y_j^2} = 1$ for all $t \in \mathbb{R}$, so $M_{a, n}(1) = \int_0^1 M_{a, n}'(t)\,dt \le 1$. Summing (8.4) over $j \ge 1$ and dividing by $V_n \chi_n a^2$ gives
$$
M_{a, n}'(x) = 2 \int_{\mathbb{R}} W_0(x - u) g_n(u)\,du + \frac{1}{V_n \chi_n a^2} \sum_{j : 0 < y_j < \pi} K_0(\pi - y_j, x).
$$
Evaluating at $x = 0$ and using $W_0 > 0$, $g_n \ge 0$, and $K_0(\pi - y_j, 0) > 0$ shows $\frac{1}{V_n \chi_n a^2} \sum_{0 < y_j < \pi} K_0(\pi - y_j, 0) \le M_{a, n}'(0) = 1$. Therefore, for every $x \ge 1$, (8.3) and (8.5) give
$$
M_{a, n}'(x) \le 2 e^{2x} \int_{\mathbb{R}} W_0(u) g_n(u)\,du + 24(x + 5) e^{-2x} \le 24(x + 5) e^{-2x} + C_1^{(k)} e^{2x} \delta_{k, n}.
$$
Integrating from $1$ to $x$, using $\int_1^\infty 24(t + 5) e^{-2t}\,dt = 24(3 + \frac{1}{4}) e^{-2} = 78 e^{-2}$, $1 + 78 e^{-2} < 12$ (since $78 < 11 e^2$, verified in `verify.py`), and $\int_1^x e^{2t}\,dt \le \frac{1}{2} e^{2x}$, gives $0 \le M_{a, n}(x) \le 12 + \frac{1}{2} C_1^{(k)} e^{2x} \delta_{k, n}$.

Now let $n \to \infty$ at fixed $x \ge 1$ and fixed $a = a_k$. By [JN24, Theorem 2], $\chi_n \to \chi > 0$, $D_{4, n} \to D_4$, $\chi_{6, n} \to \chi_6$, $p_n'(ax) \to p'(ax)$, and $p_n''(ax) \to p''(ax)$. Thus $\delta_{4, n} \to \frac{1}{6} - \frac{4\theta^2 D_4}{12 \pi^2 \chi} = \delta_4$ and $\delta_{6, n} \to \frac{4\chi^2 \chi_6}{240 D_4^2 \chi} - \frac{2}{15} + \frac{1}{15} = \delta_6$. Hence $\delta_4, \delta_6 \ge 0$ and (8.6) holds. Finally, $\delta_4 \ge 0$ reads $\frac{\theta^2 D_4}{6\chi} \le \frac{\pi^2}{12}$, so $a_4^2 = \frac{4\theta^2}{\pi^2} \le \frac{2\chi}{D_4} = a_6^2$, and $\chi a_k^2 \le \frac{2\chi^2}{D_4} = \frac{2}{R(\beta)^3}$. $\square$

**Lemma 8.4 (Real-field susceptibility lower bound; [Dam26, `proof.md` §4, (4)]).** *For every $\beta \in [0, \beta_c)$, every $h > 0$, and every real $r \ge 0$,*
$$
\partial_h^2 p(\beta, h) \ge X_r(\beta) - |\Lambda_r|\,\big(\partial_h p(\beta, h)\big)^2. \tag{8.7}
$$

*Proof.* Put $m := \lfloor r \rfloor$ (so $\Lambda_r = \Lambda_m$ and $X_r = X_m$) and $m_\beta(h) := \langle \sigma_0 \rangle_{\beta, h} = \sup_{k \ge 0} \langle \sigma_0 \rangle_{\Lambda_k, \beta, h}$. For any integer $n \ge 1$ and $x \in \Lambda_n$, $\Lambda_n - x \subset \Lambda_{2n}$, so Lemma 2.1(2) gives $0 \le \langle \sigma_x \rangle_{\Lambda_n, \beta, h} \le m_\beta(h)$. For any fixed $k \ge 0$ and $n > k$, every $x \in \Lambda_{n-k}$ satisfies $x + \Lambda_k \subset \Lambda_n$, so $\frac{|\Lambda_{n-k}|}{|\Lambda_n|} \langle \sigma_0 \rangle_{\Lambda_k, \beta, h} \le \partial_h p_{\Lambda_n}(\beta, h) \le m_\beta(h)$. Letting $n \to \infty$ (via [JN24, Theorem 2]) and then $k \to \infty$ gives $\partial_h p(\beta, h) = m_\beta(h)$.

Next, $\partial_h^2 p_{\Lambda_n}(\beta, h) = |\Lambda_n|^{-1} \sum_{x, y \in \Lambda_n} (\langle \sigma_x \sigma_y \rangle_{\Lambda_n, \beta, h} - \langle \sigma_x \rangle_{\Lambda_n, \beta, h} \langle \sigma_y \rangle_{\Lambda_n, \beta, h})$. Every summand is nonnegative by Lemma 2.1(2) (since $h > 0$). Retaining only pairs with $y - x \in \Lambda_m$ (at most $|\Lambda_n| |\Lambda_m|$ pairs), and using $\langle \sigma_x \sigma_y \rangle_{\Lambda_n, \beta, h} \ge \langle \sigma_x \sigma_y \rangle_{\Lambda_n, \beta, 0}$ and $\langle \sigma_x \rangle_{\Lambda_n, \beta, h} \langle \sigma_y \rangle_{\Lambda_n, \beta, h} \le m_\beta(h)^2$, we obtain for any fixed $k > m$ and all $n > k$:
$$
\partial_h^2 p_{\Lambda_n}(\beta, h) \ge \frac{|\Lambda_{n-k}|}{|\Lambda_n|} \sum_{v \in \Lambda_m} \langle \sigma_0 \sigma_v \rangle_{\Lambda_k, \beta, 0} - |\Lambda_m|\, m_\beta(h)^2.
$$
Letting $n \to \infty$ (by [JN24, Theorem 2]) and then $k \to \infty$ yields (8.7). $\square$

*Proof of Theorem 1.3.* Fix $\beta \in [0, \beta_c)$, $c \in (0, 1]$, and $b := c / 6000 \in (0, 1]$, and assume $b R \ge 100$ and $X_{bR} / \chi \ge c b^2$, where $R := R(\beta)$ and $\chi := \chi_2(\beta)$. Set $\gamma := 10^{-8} c^3 \in (0, 10^{-8}]$ and $x := \frac{2}{3} \ln(288 / \gamma)$. Since $(288 \cdot 10^8)^2 > e^3$, we have $288 / \gamma > e^{3/2}$ and thus $x > 1$.

Fix $k \in \{4, 6\}$ and write $a := a_k$, $C_1 := C_1^{(k)}$. Applying Lemma 8.4 at $h = a x > 0$ and $r = b R$, dividing by $\chi$, and using $\chi a^2 \le 2 / R^3$ (Proposition 8.3) together with $2\lfloor bR \rfloor + 1 \le 2 b R + 1 \le \frac{201}{100} b R$ (as $b R \ge 100$) and $2(201/100)^3 < 17$, we obtain
$$
M_a'(x) \ge \frac{X_{bR}}{\chi} - |\Lambda_{bR}|\,\chi a^2\, M_a(x)^2 \ge c b^2 - \frac{2(2\lfloor bR \rfloor + 1)^3}{R^3}\, M_a(x)^2 \ge c b^2 - 17 b^3 M_a(x)^2.
$$
Suppose for contradiction that $C_1 e^{2x} \delta_k \le \gamma / 2$. Then Proposition 8.3 gives $0 \le M_a(x) \le 12 + \gamma / 4 < 12 + 1/4 < 13$. Since $17 \cdot 13^2 = 2873 < 3000$,
$$
M_a'(x) \ge c b^2 - 3000 b^3 = \left(\frac{1}{6000^2} - \frac{3000}{6000^3}\right) c^3 = \frac{c^3}{72000000} > 10^{-8} c^3 = \gamma.
$$
On the other hand, for all $u \ge 1$ we have $u + 5 < 6 e^{u/2}$ (at $u = 1$, $6 < 6 e^{1/2}$; for $u \ge 1$, $\frac{d}{du}(6 e^{u/2} - u - 5) = 3 e^{u/2} - 1 > 0$). Hence Proposition 8.3 gives
$$
M_a'(x) \le 24(x + 5) e^{-2x} + C_1 e^{2x} \delta_k < 144 e^{-3x/2} + \frac{\gamma}{2} = 144 \cdot \frac{\gamma}{288} + \frac{\gamma}{2} = \gamma,
$$
a contradiction. Therefore $C_1 e^{2x} \delta_k > \gamma / 2$. Since $e^{-2x} = (\gamma / 288)^{4/3}$ and $288 < 343 = 7^3$ implies $288^{4/3} < 7^4 = 2401$,
$$
\delta_k > \frac{\gamma^{7/3}}{2 C_1 \cdot 288^{4/3}} > \frac{10^{-56/3}}{2 C_1 \cdot 2401}\, c^7.
$$
For $k = 6$ ($C_1 = 175/4$, $A - 4 = 60 \delta_6$), $A - 4 > \frac{240}{350 \cdot 2401} 10^{-56/3} c^7 > 10^{-23} c^7$ (since $(\frac{240}{350 \cdot 2401})^3 \cdot 10^{13} > 1$). For $k = 4$ ($C_1 = 10$, $\frac{\pi^2}{12} - B = \frac{\pi^2}{2} \delta_4$), $\frac{\pi^2}{12} - B > \frac{\pi^2}{40 \cdot 2401} 10^{-56/3} c^7 > 10^{-23} c^7$ (since $(\frac{\pi^2}{40 \cdot 2401})^3 \cdot 10^{13} > 1$). Both inequalities are verified in exact arithmetic in `verify.py`. $\square$

*Proof of Theorem 1.1.* Let $c_{\mathrm{box}} = 10^{-36200000} \in (0, 1]$, $b := c_{\mathrm{box}} / 6000$, and let $r_0, \epsilon', \kappa_R$ be as in Theorem 1.2. Let $s_*$ be the smallest dyadic integer satisfying $s_* \ge \max(r_0, 100 / (b \kappa_R))$. By Lemma 2.3(2)–(3), $\beta_c > 1/6$ and $\chi_2(\beta) = \chi(\beta)$ is nondecreasing with $\lim_{\beta \uparrow \beta_c} \chi_2(\beta) = \infty$, so there exists $\beta_0 \in [1/6, \beta_c)$ such that $\chi_2(\beta) > (2 s_* + 1)^3 / \epsilon'$ for all $\beta \in [\beta_0, \beta_c)$. For every such $\beta$, we have $X_{s_*}(\beta) \le (2 s_* + 1)^3 < \epsilon' \chi_2(\beta)$, so the smallest dyadic integer $s$ with $X_s(\beta) \ge \epsilon' \chi_2(\beta)$ satisfies $s > s_* \ge r_0$. By Theorem 1.2, $b R(\beta) \ge b \kappa_R s > b \kappa_R s_* \ge 100 \ge 1$ and $X_{b R(\beta)}(\beta) / \chi_2(\beta) \ge c_{\mathrm{box}} b^2$. Theorem 1.3 therefore yields, for every $\beta \in [\beta_0, \beta_c)$,
$$
A(\beta) - 4 > 10^{-23} c_{\mathrm{box}}^7 = 10^{-253400023} > 10^{-3 \times 10^8} = \varepsilon_*,
$$
$$
\frac{\pi^2}{12} - B(\beta) > 10^{-23} c_{\mathrm{box}}^7 = 10^{-253400023} > 10^{-3 \times 10^8} = \varepsilon_*.
$$
Taking $\liminf_{\beta \uparrow \beta_c}$ and $\limsup_{\beta \uparrow \beta_c}$ respectively completes the proof. $\square$

---

## References

### A. Peer-reviewed published premises (directly opened via cited arXiv PDFs)

- **[ADC21]** Michael Aizenman and Hugo Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and $\lambda\phi_4^4$ models*, Annals of Mathematics **194** (2021), no. 1, 163–235, doi:10.4007/annals.2021.194.1.3. Opened version: `arXiv:1912.07973v4` (17 Jun 2021; arXiv title prints $\phi_4^4$), https://arxiv.org/abs/1912.07973. (Only Propositions 5.1 and 5.2(1)–(3) are used as premises.)
- **[DCT16]** Hugo Duminil-Copin and Vincent Tassion, *A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model*, Communications in Mathematical Physics **343** (2016), no. 2, 725–745, doi:10.1007/s00220-015-2480-z; *Correction*, Communications in Mathematical Physics **359** (2018), no. 2, 821–822, doi:10.1007/s00220-018-3118-8. Opened version: `arXiv:1502.03050v3` (21 Jan 2018), https://arxiv.org/abs/1502.03050.
- **[DSS23]** Jian Ding, Jian Song, and Rongfeng Sun, *A new correlation inequality for Ising models with external fields*, Probability Theory and Related Fields **186** (2023), no. 1–2, 477–492, doi:10.1007/s00440-022-01132-1. Opened version: `arXiv:2107.09243v3` (28 Mar 2022), https://arxiv.org/abs/2107.09243.
- **[JN24]** Jianping Jiang and Charles M. Newman, *Thermodynamic limit of the first Lee-Yang zero*, Communications on Pure and Applied Mathematics **77** (2024), no. 2, 1224–1234 (online 11 Sep 2023), doi:10.1002/cpa.22159. Opened version: `arXiv:2210.03602v2` (19 Oct 2022), https://arxiv.org/abs/2210.03602. (Only Theorem 2 is used as a premise; Propositions 1–3 and Theorem 1 for $\beta < \beta_c$ are re-proved in Proposition 2.7.)
- **[Ott20]** Sébastien Ott, *Weak Mixing and Analyticity of the Pressure in the Ising Model*, Communications in Mathematical Physics **377** (2020), no. 1, 675–696, doi:10.1007/s00220-019-03606-1. Opened version: `arXiv:1905.12928v2` (20 Jun 2019), https://arxiv.org/abs/1905.12928.

### B. Unrefereed preprints and accepted Physics Commons submissions (directly opened; credited only, never used as premises)

- **[CJN26]** Federico Camia, Jianping Jiang, and Charles M. Newman, *Erratum to: Monotonicity of Ursell functions in the Ising model*, `arXiv:2611.09151v1` (6 Nov 2026), https://arxiv.org/abs/2611.09151. (Unrefereed; re-proved in full in Lemma 2.5 and Proposition 2.6.)
- **[CX26]** Xu Cao and Wenxuan Xiao, *Variance and the nearest zero of a Laplace transform*, Zenodo, version 1.0 (13 Dec 2026), doi:10.5281/zenodo.25156008, https://zenodo.org/records/25156008. (Unrefereed; not used as a premise.)
- **[Dam26]** Jacob Damböck, *Strict critical separation of both magnetic ratios*, Physics Commons accepted submission #5929 (PC-90693, Grade B, 2026-12-25), https://github.com/OpenRSI-Foundation/physics-commons/issues/5929; materials at https://github.com/JD-AI-Research-Labs/physics-commons-pc90693/tree/ea807a2b49dbeaccbe9511db464a37ad2c0c9dfd. (Not used as a premise.)
- **[Hua26]** Tzu Chen Huang, *A one-bubble inequality and non-Gaussian limits of the critical three-dimensional Ising model*, `hexagon:2612.01421v1` (12 Dec 2026), https://hexagonmath.org/2612.01421v1. (Unrefereed; all needed parts re-proved in full and quantified in Sections 2, 4, 5, and 6.)
- **[Nar26]** Nihilist Narwhal, *Fourth cumulants at every scale in the critical three-dimensional Ising model*, `hexagon:2612.01832v1` (PDF dated 13 Dec 2026; Hexagon HTML metadata dated 2026/12/14), https://hexagonmath.org/2612.01832v1. (Unrefereed; not used as a premise.)
- **[Qia26]** Qingyun Qian, *Conditional: neither magnetic gap closes at a positive power*, Physics Commons accepted submission #5656 (PC-90693, Grade B, 2026-12-24), https://github.com/OpenRSI-Foundation/physics-commons/issues/5656; materials at https://github.com/QingyunQian/OpenProblemHunter/tree/f9ff152a0fbf4eb06abd7df01ceec096903cc90a/problems/PC-090693-result. (Not used as a premise.)
- **[Shm26]** Yitzchak Shmalo, *Strict power decay of critical Ising correlations in three dimensions*, Zenodo (14 Dec 2026), doi:10.5281/zenodo.25190341 (concept doi:10.5281/zenodo.25184622), https://zenodo.org/records/25190341. (Unrefereed; not used as a premise.)
- **[Yu26]** Huai-Ming Yu, *Sharp bounds on the sixth-order magnetic response and the Lee–Yang edge*, Physics Commons accepted submission #4769 (Grade B, 2026-12-22), https://github.com/OpenRSI-Foundation/physics-commons/issues/4769; proof at https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/Ising3D-Track1-chi6-leeyang/proof.md. (Not used as a premise.)

### C. Classic and companion published works (not directly opened; bibliographic metadata verified via Crossref; not used as standalone premises)

- **[Asa70]** Taro Asano, *Theorems on the Partition Functions of the Heisenberg Ferromagnets*, Journal of the Physical Society of Japan **29** (1970), no. 2, 350–359, doi:10.1143/JPSJ.29.350.
- **[CJN23]** Federico Camia, Jianping Jiang, and Charles M. Newman, *Monotonicity of Ursell Functions in the Ising Model*, Communications in Mathematical Physics **401** (2023), no. 3, 2459–2482, doi:10.1007/s00220-023-04693-x. (See [CJN26] and Proposition 2.6.)
- **[FILS78]** Jürg Fröhlich, Robert Israel, Elliott H. Lieb (recorded as Elliot H. Lieb in Crossref), and Barry Simon, *Phase transitions and reflection positivity. I. General theory and long range lattice models*, Communications in Mathematical Physics **62** (1978), no. 1, 1–34, doi:10.1007/BF01940327.
- **[FSS76]** J. Fröhlich, B. Simon, and T. Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, Communications in Mathematical Physics **50** (1976), no. 1, 79–95, doi:10.1007/BF01608557.
- **[Leb72]** Joel L. Lebowitz, *Bounds on the correlations and analyticity properties of ferromagnetic Ising spin systems*, Communications in Mathematical Physics **28** (1972), no. 4, 313–321, doi:10.1007/BF01645632. (Cited via [JN24, Theorem 2].)
- **[LY52]** T. D. Lee and C. N. Yang, *Statistical Theory of Equations of State and Phase Transitions. II. Lattice Gas and Ising Model*, Physical Review **87** (1952), no. 3, 410–419, doi:10.1103/PhysRev.87.410.
