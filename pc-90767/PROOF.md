# Gaussian Free Field Scaling Limit and Universal Lower Bound $\sigma^2(\beta) \ge 2/\pi$ for the Two-Dimensional Solid-on-Solid Model

## 1. Model, Scope, and Main Results

### 1.1. Model and notation

Let $(\mathbb{Z}^2, E(\mathbb{Z}^2))$ be the two-dimensional square lattice, where $E(\mathbb{Z}^2)$ is the set of unordered nearest-neighbour pairs $xy = \{x, y\}$ with $\|x - y\|_1 = 1$; we write $x \sim y$ when $xy \in E(\mathbb{Z}^2)$, and let $e_1 = (1, 0)$, $e_2 = (0, 1)$. For a finite subset $\Lambda \subset \mathbb{Z}^2$, write $E(\Lambda)$ for the set of edges in $E(\mathbb{Z}^2)$ with at least one endpoint in $\Lambda$, and $E_{\mathrm{int}}(\Lambda)$ for the set of edges with both endpoints in $\Lambda$. For $\beta > 0$, the zero-boundary solid-on-solid (SOS) probability measure $\mu_{\Lambda, \beta}$ on $\{h : \mathbb{Z}^2 \to \mathbb{Z} : h_x = 0 \text{ for all } x \notin \Lambda\}$ is defined by
$$
\mu_{\Lambda, \beta}(h) := \frac{1}{Z_{\Lambda, \beta}} \exp\Bigl(-\beta \sum_{xy \in E(\Lambda)} |h_y - h_x|\Bigr),
\tag{1}
$$
where $Z_{\Lambda, \beta} \in (0, \infty)$ is the normalising constant. For each integer $n \ge 1$, set $Q_n := (-n, n)^2 \cap \mathbb{Z}^2 = \{-(n-1), \dots, n-1\}^2$ and $\mu_{n, \beta} := \mu_{Q_n, \beta}$. (This matches [1, Definitions 1.1–1.2] with $V(a) = \beta |a|$.) As verified directly in Lemma 2.2 below (and in [2]), $n \mapsto \mathrm{Var}_{\mu_{n, \beta}}[h_0]$ is nondecreasing, so $v(\beta) := \lim_{n \to \infty} \mathrm{Var}_{\mu_{n, \beta}}[h_0] \in [0, \infty]$ exists. Set
$$
R := \{\beta > 0 : v(\beta) = \infty\}, \qquad \beta_R := \sup R.
$$

Let $D := (-1, 1)^2$. For a real-valued test function $f \in C_c^\infty(D)$, define
$$
H_n(f) := n^{-2} \sum_{x \in Q_n} f(x/n)\, h_x.
\tag{2}
$$
Let $G_D$ be the Green function of $-\Delta$ in $D$ with zero Dirichlet boundary values, normalised so that $G_D(x, y) = \frac{1}{2\pi}\log\frac{1}{|x - y|} + O(1)$ (i.e., $-\Delta_x G_D(x, y) = \delta_y$), and set
$$
\mathcal{E}_D(f) := \iint_{D \times D} f(x)\, G_D(x, y)\, f(y)\, dx\, dy = \int_D |\nabla u_f(x)|^2\, dx,
\tag{3}
$$
where $u_f \in H_0^1(D)$ is the unique weak solution of $-\Delta u_f = f$ in $D$. (Here $H_0^1(D)$ is the closure of $C_c^\infty(D)$ in $H^1(D)$, and $\mathcal{N}(0, 0)$ denotes the point mass at $0$.)

For a finite connected subset $B \subset \mathbb{Z}^2$ and a chosen root $o \in B$, the free SOS measure $\mu_{B, \beta}^{\mathrm{free}}$ is the probability measure on $\{h \in \mathbb{Z}^B : h_o = 0\}$ with weight proportional to $\exp(-\beta \sum_{xy \in E_{\mathrm{int}}(B)} |h_y - h_x|)$. Changing the root from $o$ to $o'$ via the bijection $h \mapsto h - h_{o'}\mathbf{1}_B$ preserves all edge differences, so the expectation of any functional invariant under $h \mapsto h + c\mathbf{1}_B$ ($c \in \mathbb{Z}$) is independent of $o$. For $m \ge 2$, put $B_m := \{0, \dots, m - 1\}^2$ and define the free-square affine variance
$$
s_m(\beta) := \mathrm{Var}_{\mu_{B_m, \beta}^{\mathrm{free}}}\!\left(\frac{1}{m} \sum_{x_2 = 0}^{m - 1} (h_{m - 1, x_2} - h_{0, x_2})\right).
\tag{4}
$$
Throughout, $(u, v) := \sum_x u_x v_x$ denotes the standard Euclidean (counting-measure) pairing on finite-dimensional real vector spaces, and $|z|$ denotes the Euclidean norm on $\mathbb{R}^2$.

### 1.2. Main results

**Theorem 1.1 (Dirichlet GFF scaling limit and universal lower bound).**
*For every $\beta > 0$, the limit $\sigma^2(\beta) := \lim_{m \to \infty} s_m(\beta)$ exists in $[0, (2\sinh^2(\beta/2))^{-1}]$, and the following hold:*

1. *(Scaling limit, all moments, and Laplace transforms.) For every $\beta > 0$, every $f \in C_c^\infty(D)$, and every $t \in \mathbb{R}$, one has $\mathbb{E}_{\mu_{n, \beta}}[e^{t H_n(f)}] < \infty$ for all sufficiently large $n$ and*
   $$
   \lim_{n \to \infty} \log \mathbb{E}_{\mu_{n, \beta}}\bigl[e^{t H_n(f)}\bigr] = \frac{1}{2} t^2 \sigma^2(\beta)\, \mathcal{E}_D(f).
   \tag{5}
   $$
   *Consequently, under $\mu_{n, \beta}$,*
   $$
   H_n(f) \Longrightarrow \mathcal{N}\bigl(0,\, \sigma^2(\beta)\, \mathcal{E}_D(f)\bigr) \qquad (n \to \infty)
   \tag{6}
   $$
   *in distribution and with convergence of all moments. By linearity and the Cramér–Wold device, for any finitely many $f_1, \dots, f_k \in C_c^\infty(D)$, $(H_n(f_1), \dots, H_n(f_k))$ converges jointly in distribution and in all mixed moments to the centred Gaussian vector with covariance $\sigma^2(\beta)\iint_{D \times D} f_i(x) G_D(x, y) f_j(y)\, dx\, dy$.*

2. *(Roughness criterion and exact forbidden range.) For every $\beta > 0$, $\sigma^2(\beta) > 0$ if and only if $\beta \in R$. Moreover, for every $\beta \in R$,*
   $$
   \frac{2}{\pi} \le \sigma^2(\beta) \le \frac{1}{2\sinh^2(\beta/2)} < \frac{2}{\beta^2}.
   \tag{7}
   $$

3. *(Interval structure and roughening point.) The rough set is the interval $R = (0, \beta_R]$, with*
   $$
   \frac{\log 2}{4} \le \beta_R \le 2\operatorname{arsinh}\!\left(\frac{\sqrt{\pi}}{2}\right).
   \tag{8}
   $$
   *In particular, $\beta_R \in R$, $\sigma^2(\beta_R) \ge 2/\pi$, and $\sigma^2(\beta) = 0$ for all $\beta > \beta_R$.*

**Theorem 1.2 (Regularity, strict monotonicity, and high-temperature asymptotics).**
*The variance multiplier $\sigma^2 : (0, \infty) \to [0, \infty)$ satisfies:*

1. *$\sigma^2$ is nonincreasing and upper semicontinuous, hence left-continuous, on $(0, \infty)$. In particular, $\lim_{\beta \uparrow \beta_R} \sigma^2(\beta) = \sigma^2(\beta_R) \ge 2/\pi$.*

2. *For all $0 < \beta_1 < \beta_2 \le \beta_R$,*
   $$
   \frac{1}{\sigma^2(\beta_2)} - \frac{1}{\sigma^2(\beta_1)} \ge \frac{\beta_2 (\beta_2 - \beta_1)^2}{2\beta_2 - \beta_1} > \frac{(\beta_2 - \beta_1)^2}{2}.
   \tag{9}
   $$
   *In particular, $\sigma^2$ is strictly decreasing on $(0, \beta_R]$, and $\sigma^2(\beta) > 2/\pi$ for every $\beta \in (0, \beta_R)$.*

3. *For every integer $k \ge 1$ and every $\beta > 0$, $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta)$. Consequently, for every $\beta \in (0, \beta_R]$,*
   $$
   \sigma^2(\beta) \ge \left\lfloor \frac{\beta_R}{\beta} \right\rfloor^2 \frac{2}{\pi} > \frac{\beta_R^2}{2\pi \beta^2},
   \tag{10}
   $$
   *and the limit $L_0 := \lim_{\beta \downarrow 0} \beta^2 \sigma^2(\beta)$ exists, equals $\sup_{\beta > 0} \beta^2 \sigma^2(\beta)$, and satisfies*
   $$
   \frac{(\log 2)^2}{8\pi} \le \frac{2}{\pi}\beta_R^2 \le L_0 \le 2.
   \tag{11}
   $$

**Theorem 1.3 (Infinite-volume gradient limit and full-plane GFF scaling limit).**
*Orient each edge of $E(\mathbb{Z}^2)$ by indexing $\nabla h := (h_{x + e_j} - h_x)_{x \in \mathbb{Z}^2,\, j \in \{1, 2\}} \in \mathbb{Z}^{\mathbb{Z}^2 \times \{1, 2\}}$. For every $\beta > 0$ and every sequence of finite sets $(\Lambda_k)_{k \ge 1}$ in $\mathbb{Z}^2$ with $\bigcup_{k \ge 1} \bigcap_{j \ge k} \Lambda_j = \mathbb{Z}^2$, the law of $\nabla h$ under $\mu_{\Lambda_k, \beta}$ converges weakly in the product topology to a unique probability measure $\nu_\beta^{\mathrm{grad}}$, independent of the sequence $(\Lambda_k)$, and invariant under all lattice isometries of $\mathbb{Z}^2$ and under sign reversal $\nabla h \mapsto -\nabla h$. Moreover, for every real-valued $f \in C_c^\infty(\mathbb{R}^2)$ with $\int_{\mathbb{R}^2} f(z)\, dz = 0$, put*
$$
w_{n, f}(x) := \int_{x/n + [-1/(2n), 1/(2n)]^2} f(z)\, dz \qquad (x \in \mathbb{Z}^2),
$$
*so that $\sum_{x \in \mathbb{Z}^2} w_{n, f}(x) = 0$ and $I_n(f) := \sum_{x \in \mathbb{Z}^2} w_{n, f}(x)(h_x - h_0)$ is a well-defined finite linear combination of $\nabla h$ (under $\nu_\beta^{\mathrm{grad}}$, which is supported on curl-free configurations). Then for every $t \in \mathbb{R}$, $\mathbb{E}_{\nu_\beta^{\mathrm{grad}}}[e^{t I_n(f)}] < \infty$ for all sufficiently large $n$ and*
$$
\lim_{n \to \infty} \log \mathbb{E}_{\nu_\beta^{\mathrm{grad}}}\bigl[e^{t I_n(f)}\bigr] = \frac{t^2 \sigma^2(\beta)}{4\pi} \iint_{\mathbb{R}^2 \times \mathbb{R}^2} f(x) \log\frac{1}{|x - y|}\, f(y)\, dx\, dy.
\tag{12}
$$
*In particular, $I_n(f)$ converges in distribution and in all moments to the centred Gaussian with variance $\frac{\sigma^2(\beta)}{2\pi} \iint_{\mathbb{R}^2 \times \mathbb{R}^2} f(x) \log\frac{1}{|x - y|}\, f(y)\, dx\, dy$.*

### 1.3. Scope, what remains open, and logical dependencies

Theorem 1.1 proves **part (a) in full** (hence both Milestone 1 and Milestone 2 of the problem statement, including at $\beta = \beta_R$), together with the **lower-bound half of part (b)**, $\sigma^2(\beta_R) \ge 2/\pi$ (and the sharp forbidden range $(0, 2/\pi)$ throughout $(0, \infty)$, strengthening the non-explicit gap of [1, Theorem 4], alongside an explicit upper bound of the form of [3, Corollary 3.1] at macroscopic scales). Theorem 1.2 also upgrades the high-temperature lower bound of order $\beta^{-c}$ from [6, Theorem 1.1] to the exact asymptotic scaling $\sigma^2(\beta) \sim L_0 \beta^{-2}$ as $\beta \downarrow 0$ (and in fact $k^2$-sublattice scaling applies in every finite volume). Theorem 1.3 establishes the existence of the infinite-volume gradient limit and the GFF-convergence part of [1, Conjecture 3] for the SOS potential.

**What remains open.** The reverse inequality $\sigma^2(\beta_R) \le 2/\pi$—equivalently, openness of $\{\beta > 0 : \sigma^2(\beta) > 2/\pi\}$—is **not** proved here, so part (b) ($\sigma^2(\beta_R) = 2/\pi$, Milestone 3) remains open. Also left open are Milestone 4 (general super-Gaussian potentials), analyticity of $\sigma^2$ on $(0, \beta_R)$, and whether $L_0$ equals the variance multiplier of the continuous SOS model at $\beta = 1$ [7]. (For comparison, the high-temperature discrete Gaussian scaling limit was proved in [4], and the endpoint value $8\pi$ in the discrete Gaussian model is obtained in the unrefereed preprint [5] via a separate multiscale renormalisation-group and local-entry analysis that is not carried out here.)

**Dependencies and method.** The proof is logically self-contained apart from standard theorems of analysis and probability and **one** external result: Lammers and Ott [2, Theorems 2.5 and 2.7], used solely in Section 6 to establish $(0, (\log 2)/4] \subset R$ (hence $R \ne \emptyset$ and the lower bound $\beta_R \ge (\log 2)/4$ in (8) and (11)). In particular, the proof has **no** logical dependence on [1] or on the unrefereed preprint [5].

Methodologically, Sections 3–5 adapt the structural-comparison, free-rectangle saturation, face-ratio, and annular-exploration strategy introduced for the discrete Gaussian model in [5, Sections 2–3.3] to the non-Gaussian SOS potential $V(a) = \beta |a|$. Every lemma is proved from scratch. Four ingredients replace the Gaussian-specific tools of [5]:

1. *Threshold-replica coupling (Section 2).* Using $|u + v| + |u - v| = 2\max(|u|, |v|)$ together with the parallelogram law, two independent copies of any integer-lattice measure with Laplace plus positive-semidefinite quadratic energy decouple into conditionally i.i.d. variables $U = (h_1 + h_2)/2$ and $V = (h_1 - h_2)/2$ given their common parity coset and auxiliary edge thresholds. This yields the minimal log-Hessian of the characteristic function, the MGF lower bound, the fourth-cumulant identity, and monotonicity under multiplication by any finite positive cosine transform (covering added SOS edges, added quadratic forms, pins, and sublattice restrictions).
2. *Bare flow MGF and sub-exponential bounds (Section 2).* Because SOS has only exponential single-edge tails, we compare integer SOS to real-valued SOS via sublattice refinement and show by a rank-one determinant monotonicity that the scale-mixture resistances satisfy $\mathbb{E}[e^X] \le \prod_e (1 - w_e^2/\beta^2)^{-1}$ for every flow $w$ with $\|w\|_\infty < \beta$. Since $\|w\|_\infty \le \|w\|_2$, this yields universal sub-exponential tails and all polynomial moments controlled solely by the flow energy $\|w\|_2^2$. In Section 5, Gaussian-tail steps are replaced by $e^{\eta |S|}$ damping and direct truncation of the rare large-tilt event $\{\varepsilon > \beta/4\}$.
3. *Primal seam-weakening (Section 4).* To avoid Poisson summation on the non-Gaussian interior fields, we expand *only* the seam edges between coarse $m \times m$ squares as Gaussian scale mixtures, dominate each seam's quadratic form from below by a single face-average coupling with random resistance $T_e = m^{-2}\sum_{r=1}^m t_{e, r}$ (whose posterior mean is at most $2/(\beta^2 m)$), and perform Poisson summation solely over the $K - 1$ coarse integer cell shifts. A closely related scale-mixture bound on the increment $\beta_2 - \beta_1$ gives the strict monotonicity (9).
4. *Exact discrete bond splitting (Section 5).* The identity $e^{-\beta|a - b|} = e^{-\beta|a|}e^{-\beta|b|} + (e^{-\beta|a - b|} - e^{-\beta(|a| + |b|)})\mathbf{1}_{\{ab > 0\}}$ replaces the continuous-time Brownian cable system by a purely countable bond augmentation: conditioned on any explored set of open clusters, the unexplored field is literally the zero-boundary SOS model on the complement, with unchanged edge couplings. Nearest-neighbour site reflection also eliminates the sign checks in the folding step of Section 3, and exact discrete cosine and sine eigenbases handle the Neumann and Dirichlet Green-energy limits.

---

## 2. Laplace–Quadratic Lattice Measures and Bare Flow Bounds

### 2.1. Gaussian scale mixture and the replica coupling

For $\beta > 0$, let $\nu_\beta$ be the Borel measure on $(0, \infty)$ with density
$$
\nu_\beta(dt) := \frac{\beta}{\sqrt{2\pi t}}\, e^{-\beta^2 t / 2}\, dt.
$$

**Lemma 2.1 (Gaussian scale mixture and posterior mean).**
*For every $\beta > 0$, $\nu_\beta$ is a probability measure on $(0, \infty)$, and for every $a \in \mathbb{R}$,*
$$
e^{-\beta |a|} = \int_0^\infty e^{-a^2 / (2t)}\, \nu_\beta(dt), \qquad
\int_0^\infty t\, e^{-a^2 / (2t)}\, \nu_\beta(dt) = \left(\frac{1}{\beta^2} + \frac{|a|}{\beta}\right) e^{-\beta |a|}.
\tag{13}
$$

*Proof.* Substituting $u = \beta \sqrt{t}$ gives $\int_0^\infty \nu_\beta(dt) = \sqrt{2/\pi} \int_0^\infty e^{-u^2/2}\, du = 1$. Define $g(a) := \int_0^\infty e^{-a^2/(2t)}\, \nu_\beta(dt)$. Since $0 \le e^{-a^2/(2t)} \le 1$, $g$ is continuous on $\mathbb{R}$ by dominated convergence. By Tonelli's theorem, $\int_{\mathbb{R}} g(a)\, da = \int_0^\infty \sqrt{2\pi t}\, \nu_\beta(dt) = \int_0^\infty \beta e^{-\beta^2 t/2}\, dt = 2/\beta < \infty$. Hence by Fubini's theorem, for every $\xi \in \mathbb{R}$,
$$
\int_{\mathbb{R}} g(a) e^{i\xi a}\, da = \int_0^\infty \sqrt{2\pi t}\, e^{-t\xi^2/2}\, \nu_\beta(dt) = \int_0^\infty \beta e^{-(\beta^2 + \xi^2)t/2}\, dt = \frac{2\beta}{\beta^2 + \xi^2} = \int_{\mathbb{R}} e^{-\beta |a|} e^{i\xi a}\, da.
$$
Since $\xi \mapsto 2\beta/(\beta^2 + \xi^2)$ belongs to $L^1(\mathbb{R})$ and both $g(a)$ and $e^{-\beta |a|}$ are continuous and integrable, Fourier inversion yields the first identity in (13), and also gives
$$
e^{-\beta |a|} = \frac{1}{\pi} \int_{\mathbb{R}} \frac{\beta}{\beta^2 + \xi^2} \cos(\xi a)\, d\xi.
\tag{14}
$$
For the second identity in (13), set $s = \beta^2/2 > 0$ in the first identity to obtain $I(s) := \int_0^\infty t^{-1/2} e^{-a^2/(2t) - st}\, dt = \sqrt{\pi/s}\, e^{-\sqrt{2s}\,|a|}$ for all $s > 0$. On $[s_0, \infty)$ for any $s_0 > 0$, $|\partial_s (t^{-1/2} e^{-a^2/(2t) - st})| \le t^{1/2} e^{-s_0 t} \in L^1(0, \infty)$, so differentiating under the integral sign gives $-I'(s) = (\frac{1}{2s} + \frac{|a|}{\sqrt{2s}}) I(s)$. Evaluating at $s = \beta^2/2$ and multiplying by $\beta/\sqrt{2\pi}$ yields the second identity. $\square$

Let $N \ge 0$, let $L \subset \mathbb{R}^N$ be a lattice (a discrete additive subgroup of $\mathbb{R}^N$), and let $V := \mathrm{span}(L)$ with orthogonal projection $P_V : \mathbb{R}^N \to V$. Given a finite index set $I$, scalars $\beta_e > 0$ and vectors $\alpha_e \in \mathbb{R}^N$ ($e \in I$), and a symmetric positive-semidefinite matrix $Q \in \mathbb{R}^{N \times N}$, consider the weight
$$
p(h) := \exp\Bigl(-\sum_{e \in I} \beta_e |(\alpha_e, h)| - \frac{1}{2}(h, Q h)\Bigr) \qquad (h \in \mathbb{R}^N).
\tag{15}
$$
We say that $(L, p)$ belongs to the *Laplace–quadratic class* $\mathcal{L}$ if it satisfies the coercivity condition
$$
\{v \in V : (\alpha_e, v) = 0 \text{ for all } e \in I \text{ and } Qv = 0\} = \{0\}.
\tag{16}
$$
When $(L, p) \in \mathcal{L}$ and $V \ne \{0\}$, the continuous function $v \mapsto \sum_{e \in I} \beta_e |(\alpha_e, v)| + \sqrt{(v, Qv)}$ attains a strictly positive minimum $c_0 > 0$ on the unit sphere of $V$. For any $x \in \mathbb{R}^N$ and $v \in V$, using $|(\alpha_e, v + x)| \ge |(\alpha_e, v)| - |(\alpha_e, x)|$ and $(v + x, Q(v + x)) \ge \frac{1}{2}(v, Qv) - (x, Qx)$, we obtain $p(v + x) \le C_x e^{-c_1 \|v\|_2}$ for all $v \in V$, where $c_1 := \min(c_0/2, c_0^2/16) > 0$ (indeed, for $\|v\|_2 \ge 1$, either $\sum_e \beta_e |(\alpha_e, v)| \ge c_0 \|v\|_2 / 2$ or $\frac{1}{4}(v, Qv) \ge c_0^2 \|v\|_2^2 / 16 \ge c_0^2 \|v\|_2 / 16$). Because $L$ is a discrete lattice in $V$, the shifted partition function $w(x) := \sum_{h \in L + x} p(h)$ lies in $(0, \infty)$ for every $x \in \mathbb{R}^N$ (trivially also when $V = \{0\}$), and the probability measure $\mu_x(h) := p(h)/w(x)$ on $L + x$ satisfies $\mathbb{E}_{\mu_x}[e^{(c_1/2)\|h\|_2}] < \infty$, hence has finite moments of all orders. Write $\mu := \mu_0$; since $p(-h) = p(h)$ and $-L = L$, $\mu$ is symmetric ($h \stackrel{d}{=} -h$).

We call a function $K : \mathbb{R}^N \to \mathbb{R}$ a *positive cosine transform* if $K(h) = \int_{\mathbb{R}^N} \cos(\xi, h)\, d\kappa(\xi)$ for some finite nonnegative Borel measure $\kappa$ on $\mathbb{R}^N$ with $\kappa(\mathbb{R}^N) = K(0) > 0$. Note that $K$ is even, $|K(h)| \le K(0)$, and the class of positive cosine transforms is closed under finite products: if $K_1, K_2$ correspond to $\kappa_1, \kappa_2$, then $\cos(\xi_1, h)\cos(\xi_2, h) = \frac{1}{2}\cos(\xi_1 + \xi_2, h) + \frac{1}{2}\cos(\xi_1 - \xi_2, h)$ represents $K_1 K_2$ using the average of the pushforwards of $\kappa_1 \otimes \kappa_2$ under $(\xi_1, \xi_2) \mapsto \xi_1 \pm \xi_2$. Basic examples include:
- $e^{-\delta |(\alpha, h)|}$ for $\delta > 0$, $\alpha \in \mathbb{R}^N$, by (14);
- $e^{-\frac{1}{2}(h, B h)}$ for symmetric positive-semidefinite $B \in \mathbb{R}^{N \times N}$, by writing $B = \sum_j b_j b_j^T$ and using $e^{-a^2/2} = \int_{\mathbb{R}} \cos(ua)\, (2\pi)^{-1/2} e^{-u^2/2}\, du$;
- $K_{\alpha, 0}(h) := \int_0^1 \cos(2\pi u (\alpha, h))\, du$, which equals $\mathbf{1}_{\{(\alpha, h) = 0\}}$ whenever $(\alpha, h) \in \mathbb{Z}$;
- $K_{\alpha, m}(h) := \frac{1}{m}\sum_{j=0}^{m-1} \cos(2\pi j (\alpha, h)/m)$ ($m \in \mathbb{Z}_{\ge 1}$), which equals $\mathbf{1}_{\{(\alpha, h) \in m\mathbb{Z}\}}$ whenever $(\alpha, h) \in \mathbb{Z}$.

**Lemma 2.2 (Replica coupling and correlation inequalities).**
*Let $(L, p) \in \mathcal{L}$ and write $\mu = \mu_0$.*

*(a) (Replica coupling.) For every $x \in \mathbb{R}^N$, if $h_1 \sim \mu_x$ and $h_2 \sim \mu_0$ are independent, there exists a coupling with an auxiliary random element $T$ such that, conditionally on $T$, the vectors $U := (h_1 + h_2)/2$ and $V := (h_1 - h_2)/2$ are i.i.d. When $x = 0$, their common conditional law is also symmetric ($U \stackrel{d}{=} -U$ given $T$).*

*(b) (Characteristic function and MGF.) For all $s, t \in \mathbb{R}^N$, $\phi(s) := \mathbb{E}_\mu[e^{i(s, h)}] = \mathbb{E}_\mu[\cos(s, h)]$ satisfies $\phi(s) \in (0, 1]$ and $\phi(s)^2 \phi(t)^2 \le \phi(s + t)\phi(s - t)$. Consequently, $\log \phi \in C^\infty(\mathbb{R}^N)$ satisfies $D^2 \log \phi(s) \ge -\mathrm{Cov}_\mu(h)$ in positive-semidefinite order. In particular:*
- *if $s_0, y \in \mathbb{R}^N$ satisfy $\left.\frac{d}{d\tau}\right|_{\tau=0} \log \phi(s_0 + \tau y) = 0$, then $\phi(s_0 + y) \ge \phi(s_0) \exp(-\frac{1}{2}\mathrm{Var}_\mu((y, h)))$;*
- *for any $s, y \in \mathbb{R}^N$, any $V_y \ge \mathrm{Var}_\mu((y, h))$, and any $\tau \in \mathbb{R}$,*
  $$
  \sqrt{-\log \phi(s + \tau y)} \le \sqrt{-\log \phi(s)} + |\tau| \sqrt{V_y / 2}.
  \tag{17}
  $$
*Moreover, for every $\ell \in \mathbb{R}^N$, setting $M(\ell) := \mathbb{E}_\mu[e^{(\ell, h)}] \in [1, \infty]$, one has*
$$
\log M(\ell) \ge \frac{1}{2}\mathrm{Var}_\mu((\ell, h)).
\tag{18}
$$

*(c) (Positive cosine tilting and size-bias.) Let $K$ be a positive cosine transform that is nonnegative on $L$. Then $\mathbb{E}_\mu[K(h)] > 0$, and the probability measure $\mu^K(h) := K(h)\mu(h)/\mathbb{E}_\mu[K(h)]$ on $L$ satisfies, for all $s, \ell \in \mathbb{R}^N$,*
$$
\mathbb{E}_{\mu^K}[\cos(s, h)] \ge \mathbb{E}_\mu[\cos(s, h)], \qquad
\mathbb{E}_{\mu^K}[e^{(\ell, h)}] \le \mathbb{E}_\mu[e^{(\ell, h)}], \qquad
\mathrm{Var}_{\mu^K}((\ell, h)) \le \mathrm{Var}_\mu((\ell, h)).
\tag{19}
$$
*For any $x \in \mathbb{R}^N$ (without requiring $K \ge 0$ outside $L$, though assuming $K \ge 0$ on $L + x$ when used as a weight),*
$$
\frac{\sum_{h \in L + x} K(h) p(h)}{\sum_{h \in L} K(h) p(h)} \le \frac{w(x)}{w(0)}.
\tag{20}
$$
*Furthermore, for any two real linear forms $X(h) = (\ell_1, h)$ and $Y(h) = (\ell_2, h)$,*
$$
\mathbb{E}_\mu[X^2 |Y|] \ge \mathbb{E}_\mu[X^2]\, \mathbb{E}_\mu[|Y|].
\tag{21}
$$

*(d) (Fourth-cumulant identity.) In the $x = 0$ coupling of (a), put $S := h_1 + h_2 = 2U$ and $D := h_1 - h_2 = 2V$. For real linear forms $X_1, X_2, X_3, X_4$ on $\mathbb{R}^N$, set $C_{ij} := \mathbb{E}_\mu[X_i X_j]$ and $V_{ij} := \mathbb{E}[X_i(S) X_j(S) \mid T]$. Then $\mathbb{E}[V_{ij}] = 2 C_{ij}$ and*
$$
\mathrm{Cov}(V_{ij}, V_{rs}) = 2\bigl(\mathbb{E}_\mu[X_i X_j X_r X_s] - C_{ij} C_{rs} - C_{ir} C_{js} - C_{is} C_{jr}\bigr).
\tag{22}
$$
*In particular, for any two real linear forms $X, Y$, writing $\kappa_4(X) := \mathbb{E}_\mu[X^4] - 3(\mathbb{E}_\mu[X^2])^2$, one has $\mathrm{Var}(V_{XX}) = 2\kappa_4(X) \ge 0$ and $\mathrm{Var}(V_{XY}) = \mathrm{Cov}(V_{XX}, V_{YY}) \le \sqrt{\mathrm{Var}(V_{XX})\, \mathrm{Var}(V_{YY})}$.*

*Proof.* (a) Fix a finite set $\mathcal{D} \subset L$ of coset representatives of $L / 2L$. For $z_1, z_2 \in L$, we have $z_1 + z_2 \equiv z_1 - z_2 \pmod{2L}$; thus $(h_1, h_2) = (z_1 + x, z_2) \mapsto (u, v) = ((h_1 + h_2)/2, (h_1 - h_2)/2)$ is a bijection from $(L + x) \times L$ onto $\bigsqcup_{d \in \mathcal{D}} (L + \frac{d + x}{2}) \times (L + \frac{d + x}{2})$. (Indeed, if $u = k_1 + \frac{d+x}{2}$ and $v = k_2 + \frac{d+x}{2}$ with $k_1, k_2 \in L$, then $h_1 - x = k_1 + k_2 + d \in L$, $h_2 = k_1 - k_2 \in L$, and $(h_1 - x) + h_2 = 2k_1 + d$ uniquely determines $d \in \mathcal{D}$.) For all $a, b \in \mathbb{R}$, $|a + b| + |a - b| = 2\max(|a|, |b|)$, so
$$
e^{-\beta_e(|a + b| + |a - b|)} = \int_0^\infty \mathbf{1}_{\{|a| \le r_e\}} \mathbf{1}_{\{|b| \le r_e\}}\, 2\beta_e e^{-2\beta_e r_e}\, dr_e.
$$
Also $(u + v, Q(u + v)) + (u - v, Q(u - v)) = 2(u, Qu) + 2(v, Qv)$. Let $\rho(dr) := \prod_{e \in I} 2\beta_e e^{-2\beta_e r_e}\, dr_e$ on $\Omega_I := (0, \infty)^I$ (a Dirac mass on a singleton if $I = \emptyset$), and define
$$
q_{d, r, x}(u) := e^{-(u, Qu)} \prod_{e \in I} \mathbf{1}_{\{|(\alpha_e, u)| \le r_e\}}, \qquad z_{d, r}(x) := \sum_{u \in L + (d + x)/2} q_{d, r, x}(u).
$$
Then $p(u + v) p(u - v) = \int_{\Omega_I} q_{d, r, x}(u) q_{d, r, x}(v)\, \rho(dr)$. By Tonelli's theorem, $\sum_{d \in \mathcal{D}} \int_{\Omega_I} z_{d, r}(x)^2\, \rho(dr) = w(x) w(0) \in (0, \infty)$. Thus $\mathbb{P}_T(\{d\} \times dr) := \frac{z_{d, r}(x)^2}{w(x) w(0)}\, \rho(dr)$ is a probability measure supported on $\{0 < z_{d, r}(x) < \infty\}$. Sampling $T = (d, r) \sim \mathbb{P}_T$ and then sampling $U, V$ independently from $q_{d, r, x} / z_{d, r}(x)$ on $L + \frac{d + x}{2}$ gives $(U + V, U - V) \sim \mu_x \otimes \mu_0$. When $x = 0$, $-(L + d/2) = L + d/2$ (as $-(k + d/2) = (-k - d) + d/2$) and $q_{d, r, 0}(-u) = q_{d, r, 0}(u)$, so the conditional law is symmetric.

(b) Symmetry of $\mu$ implies $\phi(s) = \mathbb{E}_\mu[\cos(s, h)] \le 1$. For strict positivity, apply Lemma 2.1 to each $e \in I$ and Fubini's theorem (justified since $\sum_{h \in L} p(h) < \infty$):
$$
w(0)\phi(s) = \int_{\Omega_I} \left(\sum_{h \in L} e^{-\frac{1}{2}(h, A_t h) + i(s, h)}\right) \prod_{e \in I} \nu_{\beta_e}(dt_e), \qquad A_t := Q + \sum_{e \in I} t_e^{-1} \alpha_e \alpha_e^T.
$$
By (16), $A_{t, V} := P_V A_t|_V$ is strictly positive definite on $V$ for every $t \in \Omega_I$. If $V = \{0\}$, the inner sum is $1$. Otherwise, with $s_V := P_V s$ and dual lattice $L^* := \{q \in V : (q, h) \in \mathbb{Z} \text{ for all } h \in L\}$, Poisson summation on $L \subset V$ yields
$$
\sum_{h \in L} e^{-\frac{1}{2}(h, A_{t, V} h) + i(s_V, h)} = \frac{(2\pi)^{\dim V / 2}}{\mathrm{covol}(L)\sqrt{\det A_{t, V}}} \sum_{q \in L^*} e^{-\frac{1}{2}(2\pi q - s_V, A_{t, V}^{-1}(2\pi q - s_V))} > 0.
$$
Integrating over $t$ gives $\phi(s) > 0$.

Next, in the $x = 0$ coupling of (a), set $c_T(\xi) := \mathbb{E}[e^{i(\xi, U)} \mid T] = \mathbb{E}[\cos(\xi, U) \mid T] \in \mathbb{R}$ (by conditional symmetry). Then
$$
\phi(s)\phi(t) = \mathbb{E}\bigl[e^{i(s, U + V) + i(t, U - V)}\bigr] = \mathbb{E}\bigl[e^{i(s + t, U)} e^{i(s - t, V)}\bigr] = \mathbb{E}\bigl[c_T(s + t) c_T(s - t)\bigr].
$$
Taking $t = 0$ gives $\phi(\xi) = \mathbb{E}[c_T(\xi)^2]$. By Cauchy–Schwarz, $\phi(s)^2 \phi(t)^2 \le \phi(s + t)\phi(s - t)$. Since $\mu$ has finite moments of all orders and $\phi > 0$, $\log \phi \in C^\infty(\mathbb{R}^N)$. Taking logarithms with $t = \varepsilon y$, using $\log \phi(0) = 0$ and $\nabla \log \phi(0) = 0$, dividing by $\varepsilon^2$, and letting $\varepsilon \to 0$ gives $(y, D^2 \log \phi(s)\, y) \ge (y, D^2 \log \phi(0)\, y) = -\mathrm{Var}_\mu((y, h))$. Taylor's theorem along $\tau \mapsto \log \phi(s_0 + \tau y)$ immediately gives the first bullet. For (17), set $g(\tau) := -\log \phi(s + \tau y) \ge 0$, so $g''(\tau) \le V_y$. For all $\tau, u \in \mathbb{R}$, $0 \le g(\tau + u) \le g(\tau) + g'(\tau) u + \frac{1}{2} V_y u^2$. If $V_y = 0$, this forces $g' \equiv 0$; if $V_y > 0$, setting $u = -g'(\tau)/V_y$ gives $g'(\tau)^2 \le 2 V_y g(\tau)$. Hence for every $\varepsilon > 0$, $|\frac{d}{d\tau}\sqrt{g(\tau) + \varepsilon}| = \frac{|g'(\tau)|}{2\sqrt{g(\tau) + \varepsilon}} \le \sqrt{V_y / 2}$. Integrating from $0$ to $\tau$ and letting $\varepsilon \downarrow 0$ yields (17).

For (18), symmetry gives $M(\ell) = \mathbb{E}_\mu[\cosh(\ell, h)] \ge 1$, and (18) is trivial if $M(\ell) = \infty$. Assume $M(\ell) < \infty$. Since $|\sinh a \sinh b| \le \cosh a \cosh b = \frac{1}{2}(\cosh(a + b) + \cosh(a - b))$, both $\cosh(\ell, U)\cosh(\ell, V)$ and $\sinh(\ell, U)\sinh(\ell, V)$ are integrable under the $x = 0$ coupling, and $\cosh(\ell, U) \le \cosh(\ell, U)\cosh(\ell, V)$ is integrable. Setting $m_T(\ell) := \mathbb{E}[\cosh(\ell, U) \mid T]$, conditional independence and symmetry give
$$
M(\ell) = \mathbb{E}[\cosh(\ell, U + V)] = \mathbb{E}[m_T(\ell)^2], \qquad
M(\ell/2)^2 = \mathbb{E}[e^{(\ell/2, h_1 + h_2)}] = \mathbb{E}[\cosh(\ell, U)] = \mathbb{E}[m_T(\ell)].
$$
By Cauchy–Schwarz, $M(\ell/2)^4 \le M(\ell)$. Iterating gives $M(\ell) \ge M(\ell / 2^k)^{4^k}$ for all $k \ge 1$. Since $M$ is finite on a neighbourhood of $0$, it is $C^2$ at $0$ with $M(0) = 1$, $\nabla M(0) = 0$, and $M(\ell/2^k) = 1 + \frac{1}{2} 4^{-k} \mathrm{Var}_\mu((\ell, h)) + o(4^{-k})$ as $k \to \infty$. Taking logarithms and letting $k \to \infty$ gives (18).

(c) In the $x = 0$ coupling, use $\mathrm{Cov}_\mu(F, G) = \frac{1}{2}\mathbb{E}[(F(h_1) - F(h_2))(G(h_1) - G(h_2))]$ together with $\cos(a + b) - \cos(a - b) = -2\sin a \sin b$, $\cosh(a + b) - \cosh(a - b) = 2\sinh a \sinh b$, and $(a + b)^2 - (a - b)^2 = 4ab$. For all $\xi, s, \ell \in \mathbb{R}^N$, conditional independence and identical distribution of $U, V$ give
$$
\begin{aligned}
\mathrm{Cov}_\mu(\cos(\xi, h), \cos(s, h)) &= 2\,\mathbb{E}\bigl[(\mathbb{E}[\sin(\xi, U)\sin(s, U) \mid T])^2\bigr] \ge 0, \\
\mathrm{Cov}_\mu(\cos(\xi, h), (\ell, h)^2) &= -4\,\mathbb{E}\bigl[(\mathbb{E}[\sin(\xi, U)(\ell, U) \mid T])^2\bigr] \le 0,
\end{aligned}
$$
and, whenever $M(\ell) < \infty$ (with integrability as in (b)),
$$
\mathrm{Cov}_\mu(\cos(\xi, h), \cosh(\ell, h)) = -2\,\mathbb{E}\bigl[(\mathbb{E}[\sin(\xi, U)\sinh(\ell, U) \mid T])^2\bigr] \le 0.
$$
Likewise, for any $x \in \mathbb{R}^N$, in the coupling of (a) for $\mu_x \otimes \mu_0$,
$$
\mathbb{E}_{\mu_x}[\cos(\xi, h)] - \mathbb{E}_{\mu_0}[\cos(\xi, h)] = \mathbb{E}[\cos(\xi, U + V) - \cos(\xi, U - V)] = -2\,\mathbb{E}\bigl[(\mathbb{E}[\sin(\xi, U) \mid T])^2\bigr] \le 0.
$$
If $K(h) = \int \cos(\xi, h)\, d\kappa(\xi)$ is nonnegative on $L$, then $\mathbb{E}_\mu[K(h)] \ge \mu(0) K(0) > 0$. Integrating the four displayed inequalities against the finite nonnegative measure $\kappa$ via Fubini's theorem yields (19) (using symmetry of $\mu$ and $\mu^K$, and noting the MGF bound is trivial if $M(\ell) = \infty$) and $\mathbb{E}_{\mu_x}[K] \le \mathbb{E}_{\mu_0}[K]$, which multiplies $w(x)/w(0)$ to give (20). Finally, for every $y \in \mathbb{R}$, $|y| = \frac{2}{\pi}\int_0^\infty \frac{1 - \cos(ty)}{t^2}\, dt$ (for $y \ne 0$, substitute $u = t|y|$ and integrate by parts to get $\int_0^\infty \frac{\sin u}{u}\, du = \frac{\pi}{2}$). Since $1 - \cos(tY) \ge 0$ and $\mathbb{E}_\mu[X^2(1 - \cos(tY))] \ge \mathbb{E}_\mu[X^2]\,\mathbb{E}_\mu[1 - \cos(tY)]$ for all $t > 0$, Tonelli's theorem gives (21).

(d) We have $\mathbb{E}[V_{ij}] = \mathbb{E}[X_i(h_1 + h_2) X_j(h_1 + h_2)] = 2 C_{ij}$ since $h_1, h_2$ are i.i.d. and centred. Because $S$ and $D$ are conditionally i.i.d. given $T$, $\mathbb{E}[V_{ij} V_{rs}] = \mathbb{E}[X_i(S) X_j(S) X_r(D) X_s(D)]$. Expanding $(X_i(h_1) + X_i(h_2))(X_j(h_1) + X_j(h_2))(X_r(h_1) - X_r(h_2))(X_s(h_1) - X_s(h_2))$, every term with an odd number of factors from $h_2$ has zero expectation by symmetry, leaving
$$
\mathbb{E}[V_{ij} V_{rs}] = 2\,\mathbb{E}_\mu[X_i X_j X_r X_s] + 2 C_{ij} C_{rs} - 2 C_{ir} C_{js} - 2 C_{is} C_{jr}.
$$
Subtracting $\mathbb{E}[V_{ij}]\mathbb{E}[V_{rs}] = 4 C_{ij} C_{rs}$ proves (22). Setting $(X_1, X_2, X_3, X_4) = (X, X, X, X)$ gives $\mathrm{Var}(V_{XX}) = 2\kappa_4(X) \ge 0$; comparing $(X, Y, X, Y)$ and $(X, X, Y, Y)$ shows both equal $2(\mathbb{E}_\mu[X^2 Y^2] - C_{XX} C_{YY} - 2 C_{XY}^2)$, and Cauchy–Schwarz gives the final bound. $\square$

### 2.2. Cutting, pinning, and single-edge bounds

**Lemma 2.3 (Free-component cutting and single-edge bounds).**
*Let $G = (V_G, E_G)$ be a finite connected graph with edge couplings $\beta_e > 0$ ($e \in E_G$), and let $E_0 \subset E_G$ be a subset of edges whose connected components on $V_G$ are $C_1, \dots, C_r$ (possibly including singletons). Pick a root $o_j \in C_j$ for each $j$. Let $\mu_{\mathrm{cut}} := \bigotimes_{j=1}^r \mu_{C_j}$ be the product of the free SOS laws on $(C_j, E_0|_{C_j})$ pinned at $o_j$ (with $h_{o_j} = 0$ on a singleton), and let $\mu_G$ be the free SOS law on $G$ pinned at $o_1$ (with weight $\prod_{e \in E_G} e^{-\beta_e |\nabla_e h|}$). Let $K_0$ be any positive cosine transform on $\mathbb{R}^{V_G}$ that is nonnegative on $\mathbb{Z}^{V_G}$ (for instance $K_0 \equiv 1$, or a product of indicators $\mathbf{1}_{\{h_x = 0\}}$ for $x \in \partial \subset V_G$), and let $\mu_G^{K_0}$ be the corresponding tilted law.*

*(a) For every $s \in \mathbb{R}^{V_G}$ with $\sum_{x \in C_j} s_x \in 2\pi\mathbb{Z}$ for all $j = 1, \dots, r$, and every $\ell \in \mathbb{R}^{V_G}$ with $\sum_{x \in C_j} \ell_x = 0$ for all $j = 1, \dots, r$,*
$$
\mathbb{E}_{\mu_G^{K_0}}[\cos(s, h)] \ge \mathbb{E}_{\mu_{\mathrm{cut}}}[\cos(s, h)], \qquad
\mathbb{E}_{\mu_G^{K_0}}[e^{(\ell, h)}] \le \mathbb{E}_{\mu_{\mathrm{cut}}}[e^{(\ell, h)}], \qquad
\mathrm{Var}_{\mu_G^{K_0}}((\ell, h)) \le \mathrm{Var}_{\mu_{\mathrm{cut}}}((\ell, h)).
\tag{23}
$$

*(b) (Wrapped-normal ratio.) Let $J \subset \{1, \dots, r\}$, let $l \in \mathbb{Z}$, let $\bar h_j := |C_j|^{-1}\sum_{x \in C_j} h_x$, and for $\tau > 0$ let $g_\tau(u) := \sum_{m \in \mathbb{Z}} (2\pi \tau^2)^{-1/2} e^{-(u + m)^2 / (2\tau^2)}$. For every $y = (y_j)_{j \in J} \in \mathbb{R}^J$,*
$$
\frac{\mathbb{E}_{\mu_G^{K_0}}\bigl[\prod_{j \in J} g_\tau(y_j - l \bar h_j)\bigr]}{\mathbb{E}_{\mu_G^{K_0}}\bigl[\prod_{j \in J} g_\tau(-l \bar h_j)\bigr]}
\le \prod_{j \in J} \frac{\mathbb{E}_{\mu_{C_j}}[g_\tau(y_j - l \bar h_j)]}{\mathbb{E}_{\mu_{C_j}}[g_\tau(-l \bar h_j)]}.
\tag{24}
$$

*(c) (Single-edge bounds.) For every edge $e = xy \in E_G$,*
$$
\mathbb{E}_{\mu_G^{K_0}}[|h_y - h_x|] \le \frac{1}{\sinh \beta_e} < \frac{1}{\beta_e}, \qquad
\mathrm{Var}_{\mu_G^{K_0}}(h_y - h_x) \le \frac{1}{2\sinh^2(\beta_e / 2)} < \frac{2}{\beta_e^2}.
\tag{25}
$$

*Proof.* (a) Work on the lattice $L := \{h \in \mathbb{Z}^{V_G} : h_{o_1} = 0\}$. For $\eta > 0$, define $p_\eta(h) := \exp(-\sum_{e \in E_0} \beta_e |\nabla_e h| - \frac{\eta}{2}\sum_{j=2}^r h_{o_j}^2)$. Since each $C_j$ is connected in $E_0$, $(L, p_\eta) \in \mathcal{L}$. Writing $h|_{C_j} = h_j^0 + k_j \mathbf{1}_{C_j}$ with $h_j^0(o_j) = 0$, $k_1 = 0$, and $k_2, \dots, k_r \in \mathbb{Z}$, the weight $p_\eta$ splits as $\prod_{j=1}^r p_{C_j}(h_j^0) \cdot \prod_{j=2}^r e^{-\eta k_j^2 / 2}$, so $(h_1^0, \dots, h_r^0) \sim \mu_{\mathrm{cut}}$ independently of $(k_2, \dots, k_r)$. Because $\cos(s, h)$ and $(\ell, h)$ do not depend on $(k_2, \dots, k_r)$, their expectations under $\mu_{p_\eta}$ equal those under $\mu_{\mathrm{cut}}$ for every $\eta > 0$. Set $K(h) := K_0(h) \prod_{e \in E_G \setminus E_0} e^{-\beta_e |\nabla_e h|}$, which is a positive cosine transform nonnegative on $L$. Lemma 2.2(c) gives (23) with $\mu_{p_\eta}^K$ in place of $\mu_G^{K_0}$. Since $G$ is connected, $\sum_{h \in L} K(h) \prod_{e \in E_0} e^{-\beta_e |\nabla_e h|} \in (0, \infty)$. As $\eta \downarrow 0$, $e^{-\frac{\eta}{2}\sum_{j=2}^r h_{o_j}^2} \uparrow 1$ pointwise, so letting $\eta \downarrow 0$ via dominated convergence (for $\cos(s, h)$ and the normaliser) and monotone convergence (for $e^{(\ell, h)}$ and $(\ell, h)^2$) gives (23).

(b) On the lattice $\widetilde L := L \times \mathbb{Z}^J \subset \mathbb{R}^{V_G} \times \mathbb{R}^J$, set $\tilde p_\eta(h, m) := p_\eta(h) \exp(-\frac{1}{2\tau^2}\sum_{j \in J} (m_j - l \bar h_j)^2)$ for $\eta > 0$. Then $(\widetilde L, \tilde p_\eta) \in \mathcal{L}$ (if $p_\eta$'s terms vanish then $h = 0$, and then $m = 0$). Apply (20) with the shift $x = (0, y)$ and the positive cosine transform $\widetilde K(h, m) := K(h)$ (note that on $\widetilde L + x$, $h$ still lies in $\mathbb{Z}^{V_G}$, so $\widetilde K \ge 0$). On the right-hand side, shifting $h|_{C_j} = h_j^0 + k_j \mathbf{1}_{C_j}$ replaces $m_j - l\bar h_j$ by $(m_j - l k_j) - l \bar h_j^0$; since $l k_j \in \mathbb{Z}$, summing over $m_j \in \mathbb{Z}$ produces $(2\pi \tau^2)^{1/2} g_\tau(y_j - l \bar h_j^0)$ independently of $k_j$, so the $k$-sums cancel and the right-hand side of (20) equals the right-hand side of (24). On the left-hand side, $0 < g_\tau(u) \le g_\tau(0) < \infty$ (by Poisson summation, $g_\tau(u) = \sum_{k \in \mathbb{Z}} e^{-2\pi^2 \tau^2 k^2} \cos(2\pi k u)$), so both numerator and denominator converge to their finite positive $\eta = 0$ limits as $\eta \downarrow 0$ by monotone convergence, yielding (24).

(c) Apply (a) with $E_0 = \{e\}$, so $C_1 = \{x, y\}$ and the remaining vertices are singletons. Under $\mu_{C_1}$, $\Delta := h_y - h_x$ has probability mass proportional to $q^{|k|}$ ($k \in \mathbb{Z}$, $q := e^{-\beta_e} \in (0, 1)$). Direct geometric summation gives $\sum_{k \in \mathbb{Z}} q^{|k|} = \frac{1 + q}{1 - q}$, $\sum_{k \in \mathbb{Z}} |k| q^{|k|} = \frac{2q}{(1 - q)^2}$, and $\sum_{k \in \mathbb{Z}} k^2 q^{|k|} = \frac{2q(1 + q)}{(1 - q)^3}$, whence
$$
\mathbb{E}_{\mu_{C_1}}[|\Delta|] = \frac{2q}{1 - q^2} = \frac{1}{\sinh \beta_e}, \qquad
\mathrm{Var}_{\mu_{C_1}}(\Delta) = \frac{2q}{(1 - q)^2} = \frac{1}{2\sinh^2(\beta_e / 2)}.
$$
The variance bound in (25) follows directly from (23). For the first moment, (23) gives $\mathbb{E}_{\mu_G^{K_0}}[1 - \cos(t(h_y - h_x))] \le \mathbb{E}_{\mu_{C_1}}[1 - \cos(t\Delta)]$ for every $t > 0$; multiplying by $\frac{2}{\pi t^2}$ and integrating over $(0, \infty)$ by Tonelli's theorem gives (25). Since $\sinh u > u$ for all $u > 0$, the strict inequalities follow. $\square$

### 2.3. Bare flow bounds

Let $G = (V_G, E_G)$ be a finite graph and $\partial \subset V_G$ a nonempty subset such that every connected component of $G$ meets $\partial$. Put $U := V_G \setminus \partial$, and fix an arbitrary orientation $e = (x_e, y_e)$ of each edge $e \in E_G$, writing $\nabla_e h := h_{y_e} - h_{x_e}$. The Dirichlet graph Laplacian $A_U : \mathbb{R}^U \to \mathbb{R}^U$ is defined by $(v, A_U v) = \sum_{e \in E_G} (\nabla_e v)^2$ for $v \in \mathbb{R}^U$ extended by $0$ on $\partial$; it is symmetric and strictly positive definite (if $U \ne \emptyset$). For any $f \in \mathbb{R}^U$, we say $w = (w_e)_{e \in E_G} \in \mathbb{R}^{E_G}$ is a *flow* for $f$ if $(f, v) = \sum_{e \in E_G} w_e \nabla_e v$ for all $v \in \mathbb{R}^{V_G}$ with $v|_\partial = 0$, and write $E_w := \sum_{e \in E_G} w_e^2$. In particular, $w_e := \nabla_e(A_U^{-1} f)$ (with $A_U^{-1} f$ extended by $0$ on $\partial$) is a flow for $f$ with
$$
E_w = (f, A_U^{-1} f) = \sup\left\{\frac{(f, v)^2}{\sum_{e \in E_G} (\nabla_e v)^2} : v \in \mathbb{R}^{V_G},\, v|_\partial = 0,\, v \not\equiv 0\right\}
\tag{26}
$$
(with the convention $0$ if $U = \emptyset$). When $G$ is connected, $\partial = \{o\}$, and $f \in \mathbb{R}^{V_G}$ satisfies $\sum_{x \in V_G} f_x = 0$, let $A_G^+$ be the inverse of the free graph Laplacian $A_G$ on $\{v \in \mathbb{R}^{V_G} : \sum_x v_x = 0\}$; setting $u := A_G^+ f$, the vector $u - u_o \mathbf{1}$ vanishes at $o$ and satisfies $A_U(u - u_o \mathbf{1})|_U = f|_U$, so $(f|_U, A_U^{-1} f|_U) = (f, A_G^+ f)$.

**Lemma 2.4 (Bare flow MGF, variance, tail, and moment bounds).**
*In the setting above, let $\beta > 0$, let $\mu$ be the SOS probability measure on $L := \{h \in \mathbb{Z}^{V_G} : h|_\partial = 0\}$ with weight $\exp(-\beta \sum_{e \in E_G} |\nabla_e h|)$, and let $\mu^K$ be $\mu$ tilted by any positive cosine transform $K$ nonnegative on $L$ (including $K \equiv 1$). Let $w \in \mathbb{R}^{E_G}$, $X := \sum_{e \in E_G} w_e \nabla_e h$, and $E_w := \sum_{e \in E_G} w_e^2$.*

1. *If $\|w\|_\infty < \beta$, then*
   $$
   \mathbb{E}_{\mu^K}[e^X] \le \mathbb{E}_\mu[e^X] \le \prod_{e \in E_G} \frac{1}{1 - w_e^2 / \beta^2}.
   \tag{27}
   $$
   *In particular, if $\|w\|_\infty \le \beta / \sqrt{2}$ (for example, if $\sqrt{E_w} \le \beta / \sqrt{2}$), then $\mathbb{E}_{\mu^K}[e^X] \le \exp(\frac{2}{\beta^2} E_w)$.*

2. *For every $w \in \mathbb{R}^{E_G}$, $\mathrm{Var}_{\mu^K}(X) \le \frac{2}{\beta^2} E_w$. If $E_w > 0$, then for every $z \ge 0$,*
   $$
   \mathbb{P}_{\mu^K}(|X| \ge z) \le 2e \exp\!\left(-\frac{\beta z}{\sqrt{2 E_w}}\right).
   \tag{28}
   $$
   *For every $w \in \mathbb{R}^{E_G}$ and every integer $q \ge 1$,*
   $$
   \mathbb{E}_{\mu^K}[|X|^q] \le 2e\, q! \left(\frac{\sqrt{2 E_w}}{\beta}\right)^q.
   \tag{29}
   $$

*Proof.* Set $d := |U|$. If $d = 0$, then $X = 0$ identically and all claims are trivial. Assume $d \ge 1$, and identify $\mathbb{R}^U$ with $\{\varphi \in \mathbb{R}^{V_G} : \varphi|_\partial = 0\}$.

For (27), the first inequality is (19). Assume $\|w\|_\infty < \beta$. For each integer $m \ge 1$, let $\mu^{(m)}$ be the SOS law on $L$ at inverse temperature $\beta / m$. Conditioning $\mu^{(m)}$ on $mL$ corresponds to tilting by the positive cosine transform $\prod_{x \in U} K_{\delta_x, m}(h)$ (where $\delta_x$ is the coordinate vector at $x$) and yields the law of $mh$ with $h \sim \mu$. Hence (19) gives $\mathbb{E}_\mu[e^X] \le \mathbb{E}_{\mu^{(m)}}[e^{X/m}]$. Define $\psi_w(\varphi) := \exp(-\beta \sum_{e \in E_G} |\nabla_e \varphi| + \sum_{e \in E_G} w_e \nabla_e \varphi)$ for $\varphi \in \mathbb{R}^U$, so that $m^{-d} \sum_{h \in \mathbb{Z}^U} \psi_w(h/m) = \int_{\mathbb{R}^U} \psi_w(\lfloor m\varphi \rfloor / m)\, d\varphi$ (with $\lfloor \cdot \rfloor$ applied coordinatewise on $U$). Since $|\lfloor m\varphi_x \rfloor / m - \varphi_x| \le 1$ on $U$ (and $0$ on $\partial$), we have $|\nabla_e(\lfloor m\varphi \rfloor / m) - \nabla_e \varphi| \le 2$ for every $e \in E_G$, and therefore
$$
\psi_w(\lfloor m\varphi \rfloor / m) \le e^{4\beta |E_G|} \exp\Bigl(-(\beta - \|w\|_\infty) \sum_{e \in E_G} |\nabla_e \varphi|\Bigr).
$$
Since every component of $G$ meets $\partial$, $\varphi \mapsto \sum_{e \in E_G} |\nabla_e \varphi|$ is a norm on $\mathbb{R}^U$, so the right-hand side is in $L^1(\mathbb{R}^U)$ because $\beta - \|w\|_\infty > 0$. By continuity and dominated convergence applied to both $\psi_w$ and $\psi_0$,
$$
\mathbb{E}_\mu[e^X] \le \lim_{m \to \infty} \mathbb{E}_{\mu^{(m)}}[e^{X/m}] = \frac{\int_{\mathbb{R}^U} \psi_w(\varphi)\, d\varphi}{\int_{\mathbb{R}^U} \psi_0(\varphi)\, d\varphi}.
$$

For each $e \in E_G$, let $b_e \in \mathbb{R}^U$ be the vector satisfying $(b_e, \varphi) = \nabla_e \varphi$ on $\mathbb{R}^U$, and put $f := \sum_{e \in E_G} w_e b_e$. For $t = (t_e)_{e \in E_G} \in (0, \infty)^{E_G}$, the matrix $L_t := \sum_{e \in E_G} t_e^{-1} b_e b_e^T$ is symmetric and strictly positive definite on $\mathbb{R}^U$. Applying Lemma 2.1 to each edge and Tonelli's theorem, then performing the Gaussian integral over $\varphi \in \mathbb{R}^U$, gives
$$
\int_{\mathbb{R}^U} \psi_w(\varphi)\, d\varphi = (2\pi)^{d/2} \left(\frac{\beta}{\sqrt{2\pi}}\right)^{|E_G|} \int_{(0, \infty)^{E_G}} e^{\frac{1}{2}(f, L_t^{-1} f)}\, \pi(t)\, dt,
$$
where $\pi(t) := (\det L_t)^{-1/2} \prod_{e \in E_G} t_e^{-1/2} e^{-\beta^2 t_e / 2}$ (note $\int \pi(t)\, dt \in (0, \infty)$ by taking $w = 0$). For every $\varphi \in \mathbb{R}^U$,
$$
(f, \varphi) - \frac{1}{2}(\varphi, L_t \varphi) = \sum_{e \in E_G} \left(w_e \nabla_e \varphi - \frac{(\nabla_e \varphi)^2}{2 t_e}\right) \le \frac{1}{2} \sum_{e \in E_G} w_e^2 t_e;
$$
taking $\varphi = L_t^{-1} f$ gives $\frac{1}{2}(f, L_t^{-1} f) \le \frac{1}{2}\sum_{e \in E_G} w_e^2 t_e$.

Enumerate $E_G = \{e_1, \dots, e_M\}$ and write $w_k := w_{e_k}$, $t_k := t_{e_k}$. Fix $k \in \{1, \dots, M\}$ and $t_{-k} \in (0, \infty)^{M - 1}$, and set $M_0 := \sum_{j \ne k} t_j^{-1} b_{e_j} b_{e_j}^T \ge 0$. For every $\varepsilon > 0$ and $\tau > 0$, the matrix determinant lemma gives
$$
\tau \det(M_0 + \varepsilon I_d + \tau^{-1} b_{e_k} b_{e_k}^T) = \det(M_0 + \varepsilon I_d)\,\tau + \det(M_0 + \varepsilon I_d)\, b_{e_k}^T (M_0 + \varepsilon I_d)^{-1} b_{e_k}.
$$
Letting $\varepsilon \downarrow 0$ (comparing coefficients via $\tau = 1$) shows that $g(\tau) := \tau \det(M_0 + \tau^{-1} b_{e_k} b_{e_k}^T) = a\tau + c$ for all $\tau > 0$, with $a = \det M_0 \ge 0$, $c = g(1) - a \ge 0$, and $g(1) > 0$. Thus $\rho(\tau) := g(\tau)^{-1/2}$ is strictly positive and nonincreasing on $(0, \infty)$, and satisfies $\rho(\tau) \le g(1)^{-1/2} \max(\tau^{-1/2}, 1)$ (since $g(\tau) \ge \tau g(1)$ on $(0, 1]$ and $g(\tau) \ge g(1)$ on $[1, \infty)$). Let $\gamma(d\tau) := \frac{\beta^2}{2} e^{-\beta^2 \tau / 2}\, d\tau$ on $(0, \infty)$. Since $|w_k| < \beta$, the functions $\rho(\tau)$, $\zeta(\tau) := e^{w_k^2 \tau / 2}$, and $\rho(\tau)\zeta(\tau)$ all belong to $L^1(\gamma)$. Because $\rho$ is nonincreasing and $\zeta$ is nondecreasing, $\iint (\rho(\tau) - \rho(\tau'))(\zeta(\tau) - \zeta(\tau'))\, \gamma(d\tau)\gamma(d\tau') \le 0$, so
$$
\int_0^\infty \rho(\tau) e^{w_k^2 \tau / 2}\, \gamma(d\tau) \le \left(\int_0^\infty \rho(\tau)\, \gamma(d\tau)\right)\left(\int_0^\infty e^{w_k^2 \tau / 2}\, \gamma(d\tau)\right) = \frac{1}{1 - w_k^2 / \beta^2} \int_0^\infty \rho(\tau)\, \gamma(d\tau).
$$
Since $\pi(t_k, t_{-k})$ is a positive multiple (depending only on $t_{-k}$) of $\rho(t_k) e^{-\beta^2 t_k / 2}$, multiplying by $\prod_{j=1}^{k-1} e^{w_j^2 t_j / 2}$ and integrating over $t_{-k}$ via Tonelli's theorem gives
$$
\int_{(0, \infty)^M} \Bigl(\prod_{j=1}^k e^{w_j^2 t_j / 2}\Bigr) \pi(t)\, dt \le \frac{1}{1 - w_k^2 / \beta^2} \int_{(0, \infty)^M} \Bigl(\prod_{j=1}^{k-1} e^{w_j^2 t_j / 2}\Bigr) \pi(t)\, dt.
$$
Iterating for $k = M, M - 1, \dots, 1$ and dividing by $\int \pi(t)\, dt$ proves (27). Since $u \mapsto -\log(1 - u)$ is convex on $[0, 1/2]$ with $-\log(1/2) = \log 2 < 1$, we have $-\log(1 - u) \le 2u$ on $[0, 1/2]$, giving $\mathbb{E}_{\mu^K}[e^X] \le \exp(\frac{2}{\beta^2} E_w)$ whenever $\|w\|_\infty \le \beta / \sqrt{2}$.

For part 2, if $E_w = 0$ then $X = 0$ and the variance and moment bounds are trivial. Assume $E_w > 0$. By symmetry of $\mu^K$, for $0 < \varepsilon < \beta / \|w\|_\infty$, $1 + \frac{\varepsilon^2}{2}\mathbb{E}_{\mu^K}[X^2] \le \mathbb{E}_{\mu^K}[\cosh(\varepsilon X)] = \mathbb{E}_{\mu^K}[e^{\varepsilon X}] \le \prod_{e \in E_G} (1 - \varepsilon^2 w_e^2 / \beta^2)^{-1} = 1 + \frac{\varepsilon^2}{\beta^2} E_w + O(\varepsilon^4)$; subtracting $1$, dividing by $\varepsilon^2/2$, and letting $\varepsilon \downarrow 0$ yields $\mathrm{Var}_{\mu^K}(X) \le \frac{2}{\beta^2} E_w$. Next, put $\theta_0 := \beta / \sqrt{2 E_w}$. Since $\theta_0 \|w\|_\infty \le \theta_0 \sqrt{E_w} = \beta / \sqrt{2}$, part 1 gives $\mathbb{E}_{\mu^K}[e^{\theta_0 |X|}] \le \mathbb{E}_{\mu^K}[e^{\theta_0 X}] + \mathbb{E}_{\mu^K}[e^{-\theta_0 X}] \le 2e$. Markov's inequality gives (28), and $(\theta_0 |X|)^q / q! \le e^{\theta_0 |X|}$ gives (29). $\square$

### 2.4. Discrete Neumann estimates and an MGF convergence lemma

**Lemma 2.5 (Discrete Neumann spectrum, Poincaré, and cell/face flow bounds).**
*Let $B = \{p_1, \dots, q_1\} \times \{p_2, \dots, q_2\} \subset \mathbb{Z}^2$ be a discrete rectangle with side lengths $m_i := q_i - p_i + 1 \ge 1$, and let $A_B$ be its free graph Laplacian on $E_{\mathrm{int}}(B)$.*

1. *(Eigenbasis and Poincaré.) For $m \ge 1$, set $\phi_0^{(m)}(j) := m^{-1/2}$ and $\phi_k^{(m)}(j) := \sqrt{2/m}\cos(\frac{\pi k(j + 1/2)}{m})$ for $1 \le k \le m - 1$ ($0 \le j \le m - 1$). Then $\psi_k(x) := \phi_{k_1}^{(m_1)}(x_1 - p_1)\phi_{k_2}^{(m_2)}(x_2 - p_2)$ ($0 \le k_i < m_i$) is an orthonormal eigenbasis of $A_B$ with eigenvalues*
   $$
   \lambda_k = 4\sin^2\!\left(\frac{\pi k_1}{2 m_1}\right) + 4\sin^2\!\left(\frac{\pi k_2}{2 m_2}\right) \ge 4\left(\frac{k_1^2}{m_1^2} + \frac{k_2^2}{m_2^2}\right).
   \tag{30}
   $$
   *Consequently, with $N := \max(m_1, m_2)$, for every $v \in \mathbb{R}^B$ with mean $\bar v := |B|^{-1}\sum_{x \in B} v_x$ and every $f \in \mathbb{R}^B$ with $\sum_{x \in B} f_x = 0$,*
   $$
   \sum_{x \in B} (v_x - \bar v)^2 \le \frac{N^2}{4} (v, A_B v), \qquad
   (f, A_B^+ f) \le \frac{N^2}{4} \sum_{x \in B} f_x^2.
   \tag{31}
   $$

2. *(Cell-average energy.) Suppose $m_1 = m_2 = M \ge 1$, let $u := M^{-2}\mathbf{1}_B$, and let $S \subset B$ be nonempty with $\rho_S := |S|^{-1}\mathbf{1}_S$. Then for every $\ell \in (0, 1/2]$,*
   $$
   (\rho_S - u, A_B^+(\rho_S - u)) \le 10\bigl(1 + \log(1/\ell)\bigr) + \frac{M^2 \ell^2}{4 |S|}.
   \tag{32}
   $$

3. *(Face-to-strip flow.) On $B_m = \{0, \dots, m - 1\}^2$ ($m \ge 1$), let $\rho_{B_m, +1}, \rho_{B_m, -1}, \rho_{B_m, +2}, \rho_{B_m, -2}$ be the uniform probability vectors on the four faces $\{x_1 = m - 1\}$, $\{x_1 = 0\}$, $\{x_2 = m - 1\}$, $\{x_2 = 0\}$, and let $u_m := m^{-2}\mathbf{1}_{B_m}$. For any $1 \le s \le m$, let $\rho^{(s)}$ be the uniform probability vector on the strip $\{m - s, \dots, m - 1\} \times \{0, \dots, m - 1\}$. Then $(\rho_{B_m, +1} - \rho^{(s)}, A_{B_m}^+(\rho_{B_m, +1} - \rho^{(s)})) \le s / m$. In particular (taking $s = m$ and using square symmetry), $(\rho_{B_m, \alpha} - u_m, A_{B_m}^+(\rho_{B_m, \alpha} - u_m)) \le 1$ for every $\alpha \in \{\pm 1, \pm 2\}$.*

*Proof.* (1) For $c(j) := \cos(\frac{\pi k(j + 1/2)}{m})$, the identity $2c(j) - c(j - 1) - c(j + 1) = 2(1 - \cos(\frac{\pi k}{m}))c(j) = 4\sin^2(\frac{\pi k}{2m})c(j)$ holds for all $j \in \mathbb{Z}$, while $c(-1) = c(0)$ and $c(m) = \cos(\pi k + \frac{\pi k}{2m}) = \cos(\pi k - \frac{\pi k}{2m}) = c(m - 1)$ match the one-dimensional Neumann boundary conditions at $j = 0$ and $j = m - 1$. For $1 \le k \le m - 1$, $\sum_{j=0}^{m-1} c(j)^2 = \frac{m}{2} + \frac{1}{2}\operatorname{Re}\sum_{j=0}^{m-1} e^{i\pi k(2j + 1)/m} = \frac{m}{2}$ (since $e^{2\pi i k / m} \ne 1$ and $e^{2\pi i k} = 1$), and the $m$ eigenvalues $4\sin^2(\frac{\pi k}{2m})$ are pairwise distinct, so $\{\phi_k^{(m)}\}_{k=0}^{m-1}$ is an orthonormal eigenbasis in 1D. Taking tensor products gives $\{\psi_k\}$ and $\lambda_k$. Since $\sin \theta \ge \frac{2}{\pi}\theta$ on $[0, \pi/2]$, (30) holds. For $k \ne (0, 0)$, $\lambda_k \ge 4/N^2$, yielding (31) by expanding in $\{\psi_k\}$ (noting $\psi_0 = |B|^{-1/2}\mathbf{1}_B$).

(2) For $k \ne (0, 0)$, $(u, \psi_k) = 0$ and $\|\psi_k\|_\infty \le 2/M$, so $|(\rho_S - u, \psi_k)| = |(\rho_S, \psi_k)| \le 2/M$. Splitting at $|k| \le \ell^{-1}$ and using (30) and Parseval's identity,
$$
(\rho_S - u, A_B^+(\rho_S - u)) \le \sum_{\substack{k \in \mathbb{Z}_{\ge 0}^2 \\ 0 < |k| \le \ell^{-1}}} \frac{1}{k_1^2 + k_2^2} + \frac{M^2 \ell^2}{4} \|\rho_S - u\|_2^2.
$$
Here $\|\rho_S - u\|_2^2 = |S|^{-1} - M^{-2} \le |S|^{-1}$. Grouping the sum by $r := \max(k_1, k_2) \in \{1, \dots, \lfloor \ell^{-1} \rfloor\}$, there are $2r + 1 \le 3r$ pairs with $\max(k_1, k_2) = r$, each with $k_1^2 + k_2^2 \ge r^2$, so the sum is at most $\sum_{r=1}^{\lfloor \ell^{-1} \rfloor} \frac{3}{r} \le 3(1 + \log(1/\ell)) \le 10(1 + \log(1/\ell))$.

(3) For any $v \in \mathbb{R}^{B_m}$, telescoping along each row $x_2 \in \{0, \dots, m - 1\}$ gives
$$
(\rho_{B_m, +1} - \rho^{(s)}, v) = \frac{1}{ms} \sum_{x_2 = 0}^{m - 1} \sum_{i = 1}^{s - 1} (v_{m - 1, x_2} - v_{m - 1 - i, x_2}) = \sum_{x_2 = 0}^{m - 1} \sum_{j = 1}^{s - 1} \frac{s - j}{ms} (v_{m - j, x_2} - v_{m - 1 - j, x_2}).
$$
By Cauchy–Schwarz, the square of this is at most $m \sum_{j=1}^{s-1} (\frac{s - j}{ms})^2 (v, A_{B_m} v) \le \frac{s}{m} (v, A_{B_m} v)$, proving the claim by (26). $\square$

**Lemma 2.6 (MGF convergence and vanishing-energy perturbation).**
*(a) Let $(X_n)_{n \ge 1}$ be real random variables and $v \ge 0$. Suppose that for every $t \in \mathbb{R}$, $\mathbb{E}[e^{t X_n}] < \infty$ for all sufficiently large $n$ and $\lim_{n \to \infty} \log \mathbb{E}[e^{t X_n}] = \frac{1}{2} v t^2$. Then $X_n \Rightarrow \mathcal{N}(0, v)$ and $\mathbb{E}[X_n^q] \to \mathbb{E}[Z^q]$ for every integer $q \ge 1$, where $Z \sim \mathcal{N}(0, v)$.*

*(b) Suppose that for each $n \ge 1$, $Y_n$ and $(X_{j, n})_{j \ge 1}$ are real linear observables under a measure $\mu_n$ satisfying (18) and Lemma 2.4 with a fixed $\beta > 0$, such that: (i) for each $j$ and each $t \in \mathbb{R}$, $\mathbb{E}_{\mu_n}[e^{t X_{j, n}}] < \infty$ for all sufficiently large $n$ and $\lim_{n \to \infty} \log \mathbb{E}_{\mu_n}[e^{t X_{j, n}}] = \frac{1}{2} v_j t^2$, with $v_j \to v \ge 0$ as $j \to \infty$; and (ii) for each $j$ and all sufficiently large $n$, $Y_n - X_{j, n}$ admits a flow of energy $E_{j, n}$ with $\limsup_{n \to \infty} E_{j, n} \le \delta_j^2$ and $\delta_j \to 0$ as $j \to \infty$. Then for every $t \in \mathbb{R}$, $\mathbb{E}_{\mu_n}[e^{t Y_n}] < \infty$ for all sufficiently large $n$ and $\lim_{n \to \infty} \log \mathbb{E}_{\mu_n}[e^{t Y_n}] = \frac{1}{2} v t^2$.*

*Proof.* (a) For every $t > 0$, $\limsup_{n \to \infty} \mathbb{E}[e^{2t |X_n|}] \le \limsup_{n \to \infty} (\mathbb{E}[e^{2t X_n}] + \mathbb{E}[e^{-2t X_n}]) = 2 e^{2 v t^2} < \infty$. Hence $(X_n)$ is tight, and for every $t \in \mathbb{R}$ and $q \ge 1$, the tails of $(e^{t X_n})$ and $(|X_n|^q)$ are uniformly integrable (for $n$ past the finiteness threshold). For any subsequential weak limit $W$ of $(X_n)$, we obtain $\mathbb{E}[e^{t W}] = e^{v t^2 / 2}$ for all $t \in \mathbb{R}$. Since $|e^{z W}| \le e^{R |W|} \in L^1$ on $\{|\operatorname{Re} z| \le R\}$, the function $z \mapsto \mathbb{E}[e^{z W}]$ is continuous (by dominated convergence) and hence entire (by Morera's and Fubini's theorems), and agrees with $e^{v z^2 / 2}$ on $\mathbb{R}$, hence on $\mathbb{C}$ by the identity theorem. Evaluating at $z = i\xi$ gives $\mathbb{E}[e^{i\xi W}] = e^{-v\xi^2/2}$, so $W \sim \mathcal{N}(0, v)$. Thus $X_n \Rightarrow \mathcal{N}(0, v)$, and uniform integrability yields convergence of all moments.

(b) By (a), $\mathrm{Var}_{\mu_n}(X_{j, n}) \to v_j$ for each $j$. By Lemma 2.4, $\limsup_n \mathrm{Var}_{\mu_n}(Y_n - X_{j, n}) \le \frac{2}{\beta^2}\delta_j^2$. Minkowski's inequality gives $\limsup_n |\sqrt{\mathrm{Var}_{\mu_n}(Y_n)} - \sqrt{v}| \le |\sqrt{v_j} - \sqrt{v}| + \frac{\sqrt{2}}{\beta}\delta_j \to 0$ as $j \to \infty$, so $\mathrm{Var}_{\mu_n}(Y_n) \to v$. By (18), $\liminf_n \log \mathbb{E}_{\mu_n}[e^{t Y_n}] \ge \frac{1}{2} v t^2$ for every $t \in \mathbb{R}$. For the upper bound, fix $t \in \mathbb{R}$ and $p > 1$, and put $q := p/(p - 1)$. Choose $j$ large enough that $q |t| \delta_j < \beta / 2$. Then for all sufficiently large $n$, $q |t| \sqrt{E_{j, n}} \le \beta / \sqrt{2}$ and $\mathbb{E}_{\mu_n}[e^{p t X_{j, n}}] < \infty$. Hölder's inequality and Lemma 2.4 give
$$
\log \mathbb{E}_{\mu_n}[e^{t Y_n}] \le \frac{1}{p}\log \mathbb{E}_{\mu_n}[e^{p t X_{j, n}}] + \frac{1}{q}\log \mathbb{E}_{\mu_n}[e^{q t (Y_n - X_{j, n})}] \le \frac{1}{p}\log \mathbb{E}_{\mu_n}[e^{p t X_{j, n}}] + \frac{2 q t^2}{\beta^2} E_{j, n} < \infty.
$$
Taking $\limsup_{n \to \infty}$ yields $\frac{p}{2} v_j t^2 + \frac{2 q t^2}{\beta^2}\delta_j^2$. Letting $j \to \infty$ and then $p \downarrow 1$ gives $\limsup_n \log \mathbb{E}_{\mu_n}[e^{t Y_n}] \le \frac{1}{2} v t^2$. $\square$

---

## 3. Free-Rectangle Saturation and Scaling Limit

Call a sequence of discrete rectangles $B_n = \{p_{1, n}, \dots, q_{1, n}\} \times \{p_{2, n}, \dots, q_{2, n}\}$ *admissible* for a nondegenerate compact rectangle $B = [a_1, b_1] \times [a_2, b_2]$ ($a_1 < b_1$, $a_2 < b_2$) if $p_{i, n}/n \to a_i$ and $q_{i, n}/n \to b_i$ as $n \to \infty$ for $i = 1, 2$. (We write $B_m = \{0, \dots, m - 1\}^2$ specifically for the canonical $m \times m$ square in (4); when indexing an admissible sequence we avoid ambiguity by context, or write $R_n$.) For $B_m$, note that with $g_m(x) := x_1 / m$,
$$
(h, A_{B_m} g_m) = \sum_{x_2 = 0}^{m - 1} \sum_{x_1 = 0}^{m - 2} \frac{1}{m}(h_{x_1 + 1, x_2} - h_{x_1, x_2}) = (h, \rho_{B_m, +1} - \rho_{B_m, -1}),
$$
so $s_m(\beta) = \mathrm{Var}_{\mu_{B_m, \beta}^{\mathrm{free}}}((h, A_{B_m} g_m))$.

**Proposition 3.1 (Existence of $\sigma^2(\beta)$ and affine limits).**
*For every $\beta > 0$, the limit $\sigma^2(\beta) := \lim_{m \to \infty} s_m(\beta)$ exists and satisfies $0 \le \sigma^2(\beta) \le (2\sinh^2(\beta/2))^{-1} < 2/\beta^2$, as well as*
$$
\sqrt{\sigma^2(\beta)} \le \sqrt{s_m(\beta)} + \frac{\sqrt{2}}{\beta \sqrt{m}} \qquad (m \ge 2).
\tag{33}
$$
*The function $\sigma^2$ is nonincreasing, upper semicontinuous (hence left-continuous) on $(0, \infty)$, and satisfies $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta)$ for every integer $k \ge 1$. Moreover, for every nondegenerate rectangle $B$, every admissible sequence $R_n$ for $B$, and every $p = (p_1, p_2) \in \mathbb{R}^2$,*
$$
\lim_{n \to \infty} \mathrm{Var}_{\mu_{R_n, \beta}^{\mathrm{free}}}\bigl((h, A_{R_n}(p \cdot x / n))\bigr) = \sigma^2(\beta)\, |p|^2\, |B|.
\tag{34}
$$

*Proof.* Deleting all vertical edges of $B_m$ leaves $m$ independent horizontal paths of $m - 1$ edges each. On each path, the $m - 1$ edge increments are i.i.d. with variance $(2\sinh^2(\beta/2))^{-1}$ (as computed in Lemma 2.3(c)). By Lemma 2.3(a),
$$
s_m(\beta) \le \frac{1}{m^2} \cdot m(m - 1) \cdot \frac{1}{2\sinh^2(\beta/2)} < \frac{1}{2\sinh^2(\beta/2)} < \frac{2}{\beta^2}.
$$

For $M \ge m \ge 2$, set $q := \lfloor M / m \rfloor \ge 1$ and place the $q^2$ disjoint $m \times m$ squares $C_{i, j} := \{im, \dots, (i + 1)m - 1\} \times \{jm, \dots, (j + 1)m - 1\}$ ($0 \le i, j < q$) inside $B_M$. Write $(h, A_{B_M} g_M) = Y + Z$, where $Y := \sum_{i, j} \frac{m}{M} (h, A_{C_{i, j}} g_m(\cdot - (im, jm)))$ sums over the horizontal edges inside $\bigsqcup C_{i, j}$ and $Z$ sums over the remaining horizontal edges of $B_M$, each with weight $1/M$. The number of remaining horizontal edges is
$$
M(M - 1) - q^2 m(m - 1) \le M^2 - (qm)^2 + q^2 m \le 2mM + \frac{M^2}{m},
$$
since $0 \le M - qm < m$ and $qm \le M$. Thus $Z$ has flow energy at most $\frac{1}{m} + \frac{2m}{M}$, so Lemma 2.4 gives $\mathrm{Var}(Z)^{1/2} \le \frac{\sqrt{2}}{\beta}(\frac{1}{m} + \frac{2m}{M})^{1/2}$. Applying Lemma 2.3(a) with $E_0 := \bigsqcup_{i, j} E_{\mathrm{int}}(C_{i, j})$ gives $\mathrm{Var}(Y) \le q^2 \frac{m^2}{M^2} s_m(\beta) \le s_m(\beta)$. By Minkowski's inequality,
$$
\sqrt{s_M(\beta)} \le \sqrt{s_m(\beta)} + \frac{\sqrt{2}}{\beta}\sqrt{\frac{1}{m} + \frac{2m}{M}}.
$$
Letting $M \to \infty$ gives $\limsup_M \sqrt{s_M(\beta)} \le \sqrt{s_m(\beta)} + \frac{\sqrt{2}}{\beta\sqrt{m}}$; taking $\liminf_{m \to \infty}$ shows that $\sigma^2(\beta) := \lim_{m \to \infty} s_m(\beta)$ exists and satisfies (33).

For $0 < \beta_1 < \beta_2$, tilting $\mu_{B_m, \beta_1}^{\mathrm{free}}$ by $\prod_{e \in E_{\mathrm{int}}(B_m)} e^{-(\beta_2 - \beta_1)|\nabla_e h|}$ gives $s_m(\beta_2) \le s_m(\beta_1)$ by (19), so $\sigma^2$ is nonincreasing. For each fixed $m \ge 2$, $s_m$ is continuous on $(0, \infty)$ by dominated convergence (on $[\beta_0, \infty)$ for any $\beta_0 > 0$). By (33), for any $\beta > 0$, $\limsup_{\beta' \to \beta} \sqrt{\sigma^2(\beta')} \le \sqrt{s_m(\beta)} + \frac{\sqrt{2}}{\beta\sqrt{m}}$; letting $m \to \infty$ proves upper semicontinuity. Together with monotonicity, $\sigma^2(\beta) \le \liminf_{\beta' \uparrow \beta} \sigma^2(\beta') \le \limsup_{\beta' \uparrow \beta} \sigma^2(\beta') \le \sigma^2(\beta)$, giving left-continuity. For any integer $k \ge 1$, conditioning $\mu_{B_m, \beta}^{\mathrm{free}}$ (pinned at $0$) on $k\mathbb{Z}^{B_m}$ gives the law of $kh$ with $h \sim \mu_{B_m, k\beta}^{\mathrm{free}}$, so (19) gives $k^2 s_m(k\beta) \le s_m(\beta)$; letting $m \to \infty$ gives $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta)$.

Finally, on $B_m$, let $X_1 := (h, A_{B_m}(x_1/m))$ and $X_2 := (h, A_{B_m}(x_2/m))$. Reflection $x_1 \mapsto m - 1 - x_1$ sends $(X_1, X_2) \mapsto (-X_1, X_2)$, so $\mathrm{Cov}(X_1, X_2) = 0$; swapping coordinates gives $\mathrm{Var}(X_2) = s_m(\beta)$. Hence $\mathrm{Var}_{B_m}(p_1 X_1 + p_2 X_2) = |p|^2 s_m(\beta)$. Let $R_n$ be admissible for $B$, with side lengths $m_1, m_2$ (so $m_1 m_2 / n^2 \to |B|$), and write $V_n(p) := \mathrm{Var}_{\mu_{R_n, \beta}^{\mathrm{free}}}((h, A_{R_n}(p \cdot x / n)))$. Fix $m \ge 2$ and pack $q_1 q_2$ disjoint $m \times m$ squares into $R_n$, where $q_i := \lfloor m_i / m \rfloor$. The number of omitted horizontal edges is at most $m_1 m_2 - q_1 q_2 m(m - 1) \le m(m_1 + m_2) + m_1 m_2 / m$, and the same holds for vertical edges; since horizontal and vertical weights are $p_1/n$ and $p_2/n$, the omitted flow energy is at most $|p|^2 n^{-2}(m(m_1 + m_2) + m_1 m_2 / m)$. Cutting and Minkowski give
$$
\sqrt{V_n(p)} \le \sqrt{\frac{m_1 m_2}{n^2}\, s_m(\beta)}\, |p| + \frac{\sqrt{2}\,|p|}{\beta}\sqrt{\frac{m(m_1 + m_2)}{n^2} + \frac{m_1 m_2}{m n^2}}.
$$
Letting $n \to \infty$ and then $m \to \infty$ yields $\limsup_n V_n(p) \le \sigma^2(\beta)|p|^2|B|$. Conversely, for fixed $n$ (with $m_1, m_2 \ge 1$) and any integer $r \ge 1$, set $M := r m_1 m_2$ and tile $B_M$ by $M^2 / (m_1 m_2)$ disjoint translates of $R_n$. In $(h, A_{B_M}(p \cdot x / M))$, there are at most $M^2 / m_1$ omitted horizontal edges (weight $p_1/M$) and at most $M^2 / m_2$ omitted vertical edges (weight $p_2/M$), so cutting gives
$$
\sqrt{s_M(\beta)}\, |p| \le \frac{n}{\sqrt{m_1 m_2}}\sqrt{V_n(p)} + \frac{\sqrt{2}\,|p|}{\beta \sqrt{\min(m_1, m_2)}}.
$$
Letting $r \to \infty$ ($M \to \infty$) and then taking $\liminf_{n \to \infty}$ gives $\liminf_n V_n(p) \ge \sigma^2(\beta)|p|^2|B|$, proving (34). $\square$

For a nondegenerate rectangle $B = [a_1, b_1] \times [a_2, b_2]$ with side lengths $L_i := b_i - a_i$, let $L^2_0(B) := \{f \in L^2(B) : \int_B f = 0\}$, and let $\{e_k\}_{k \in \mathbb{Z}_{\ge 0}^2}$ be the orthonormal Neumann cosine basis of $L^2(B)$,
$$
e_k(z) := \frac{c_{k_1} c_{k_2}}{\sqrt{L_1 L_2}} \cos\!\left(\frac{\pi k_1 (z_1 - a_1)}{L_1}\right) \cos\!\left(\frac{\pi k_2 (z_2 - a_2)}{L_2}\right), \qquad c_0 := 1,\; c_r := \sqrt{2}\; (r \ge 1),
$$
with eigenvalues $\mu_k := \pi^2(k_1^2/L_1^2 + k_2^2/L_2^2)$. For $f \in L^2_0(B)$ with $\hat f_k := \int_B f e_k$, define $(-\Delta_{B, N})^{-1} f := \sum_{k \ne (0, 0)} \mu_k^{-1} \hat f_k e_k \in H^1(B)$; it is the unique element $u \in H^1(B)$ with $\int_B u = 0$ satisfying $\int_B \nabla u \cdot \nabla v = \int_B f v$ for all $v \in H^1(B)$ (as the partial sums converge in $H^1(B)$ and each $e_k$ has vanishing normal derivative on $\partial B$), and $\langle f, (-\Delta_{B, N})^{-1} f \rangle_{L^2(B)} = \sum_{k \ne (0, 0)} \hat f_k^2 / \mu_k = \sup\{\frac{(\int_B f v)^2}{\int_B |\nabla v|^2} : v \in H^1(B),\, \int_B v = 0,\, \nabla v \not\equiv 0\}$.

**Theorem 3.2 (Free-rectangle GFF limit).**
*Fix $\beta > 0$, a nondegenerate compact rectangle $B = [a_1, b_1] \times [a_2, b_2]$, and an admissible sequence $R_n$ for $B$.*

1. *For every real-valued function $g$ that is $C^\infty$ on an open neighbourhood of $B$, $\mathbb{E}_{\mu_{R_n, \beta}^{\mathrm{free}}}[e^{(h, A_{R_n} g(\cdot/n))}] < \infty$ for all sufficiently large $n$ and*
   $$
   \lim_{n \to \infty} \log \mathbb{E}_{\mu_{R_n, \beta}^{\mathrm{free}}}\bigl[e^{(h, A_{R_n} g(\cdot/n))}\bigr] = \frac{\sigma^2(\beta)}{2} \int_B |\nabla g(z)|^2\, dz.
   \tag{35}
   $$

2. *Let $f \in L^2_0(B)$ (extended by $0$ outside $B$), and let $f_n \in \mathbb{R}^{R_n}$ satisfy $\sum_{x \in R_n} f_n(x) = 0$ and $\tilde f_n \to f$ in $L^2(\mathbb{R}^2)$, where $\tilde f_n(z) := \sum_{x \in R_n} n^2 f_n(x) \mathbf{1}_{x/n + [0, 1/n)^2}(z)$. Then for every $t \in \mathbb{R}$, $\mathbb{E}_{\mu_{R_n, \beta}^{\mathrm{free}}}[e^{t(h, f_n)}] < \infty$ for all sufficiently large $n$ and*
   $$
   \lim_{n \to \infty} \log \mathbb{E}_{\mu_{R_n, \beta}^{\mathrm{free}}}\bigl[e^{t(h, f_n)}\bigr] = \frac{t^2 \sigma^2(\beta)}{2} \langle f, (-\Delta_{B, N})^{-1} f \rangle_{L^2(B)}.
   \tag{36}
   $$
   *In particular, any finite collection of such observables converges jointly in distribution and in all mixed moments to the centred Gaussian vector with covariance $\sigma^2(\beta)\langle f^{(i)}, (-\Delta_{B, N})^{-1} f^{(j)} \rangle_{L^2(B)}$.*

*Proof.* Write $\sigma^2 := \sigma^2(\beta)$ and $\mathrm{Var}_{R_n}$ for variance under $\mu_{R_n, \beta}^{\mathrm{free}}$. For a rectangle $B$, let $\mathcal{A}(B)$ be the vector space of real-valued functions $g$ defined and Lipschitz on some open neighbourhood $U \supset B$ that are $C^1$ on $U \setminus \Sigma$ for some finite union $\Sigma$ of straight lines in $\mathbb{R}^2$.

*Step 1: Variance upper bound and discrete energy on $\mathcal{A}(B)$.* Let $g \in \mathcal{A}(B)$ have Lipschitz constant $L$ on $U$ and singular line set $\Sigma$. Fix $\delta > 0$ and $r \in (0, \delta/4)$ small enough that $B + [-r, r]^2 \subset U$. Divide $B$ into $N_1 \times N_2$ congruent subrectangles $C_j$ with $N_i := \lceil (b_i - a_i)/r \rceil$ (so each $C_j$ has side lengths in $[r/2, r]$ for $r$ small, and diameter $\le \sqrt{2} r$), and partition $R_n$ correspondingly into disjoint discrete rectangles $C_{j, n}$ admissible for $C_j$. Let $\Sigma_\delta := \{z \in \mathbb{R}^2 : \mathrm{dist}(z, \Sigma) < \delta\}$ (empty if $\Sigma = \emptyset$), and let $\mathcal{J}_{\mathrm{good}}$ be the set of indices $j$ such that $C_j \cap \Sigma_{2\delta} = \emptyset$. On the compact set $K_\delta := (B + [-\delta/2, \delta/2]^2) \setminus \Sigma_\delta$ (taking $\delta$ small so $B + [-\delta/2, \delta/2]^2 \subset U$), $\nabla g$ is uniformly continuous; let $\omega_\delta(\rho) := \sup\{|\nabla g(z) - \nabla g(z')| : z, z' \in K_\delta,\, |z - z'| \le \rho\}$.

For $j \in \mathcal{J}_{\mathrm{good}}$ and $n$ sufficiently large, every edge of $C_{j, n}$ has both scaled endpoints in the convex set $C_j + [-r/4, r/4]^2 \subset K_\delta$ (since $r < \delta/4$, every point of this set lies at distance $> \delta$ from $\Sigma$ and $< 2r$ from the centre $z_j$ of $C_j$). Let $p_j := \nabla g(z_j)$. By the mean value theorem, $|\nabla_e g(\cdot/n) - n^{-1} p_j \cdot (y_e - x_e)| \le n^{-1} \omega_\delta(2r)$ for every $e \in E_{\mathrm{int}}(C_{j, n})$. The remaining edges of $E_{\mathrm{int}}(R_n)$ consist of $O_r(n)$ seam edges between distinct $C_{j, n}$ and the edges inside $C_{j, n}$ for $j \notin \mathcal{J}_{\mathrm{good}}$. Each $C_j$ with $j \notin \mathcal{J}_{\mathrm{good}}$ lies in $B \cap \Sigma_{3\delta}$, whose area is $O_{B, \Sigma}(\delta)$ (since $\Sigma$ is a finite union of lines), so as $n \to \infty$ there are $O_{B, \Sigma}(\delta n^2) + o_r(n^2)$ such edges, each with $|\nabla_e g(\cdot/n)| \le L/n$. Thus the difference between $(h, A_{R_n} g(\cdot/n))$ and $Y_n := \sum_{j \in \mathcal{J}_{\mathrm{good}}} (h, A_{C_{j, n}}(p_j \cdot x / n))$ has flow energy at most $C_{B, \Sigma}(\omega_\delta(2r)^2 + L^2 \delta) + o_n(1)$. By Lemma 2.3(a) and (34),
$$
\limsup_{n \to \infty} \mathrm{Var}_{R_n}(Y_n) \le \sum_{j \in \mathcal{J}_{\mathrm{good}}} \sigma^2 |p_j|^2 |C_j| \le \sigma^2 \int_B |\nabla g|^2 + C_B \sigma^2 L \omega_\delta(2r).
$$
Applying Minkowski's inequality and Lemma 2.4, then sending $n \to \infty$, $r \downarrow 0$, and $\delta \downarrow 0$, we obtain
$$
\limsup_{n \to \infty} \mathrm{Var}_{R_n}\bigl((h, A_{R_n} g(\cdot/n))\bigr) \le \sigma^2 \int_B |\nabla g|^2.
\tag{37}
$$
The same decomposition of $\sum_{e \in E_{\mathrm{int}}(R_n)} (\nabla_e g(\cdot/n))^2$ into $\sum_{j \in \mathcal{J}_{\mathrm{good}}} |p_j|^2 |C_j|$ plus the $O(\omega_\delta(2r) + \delta) + o_n(1)$ errors yields $\lim_{n \to \infty} (g(\cdot/n), A_{R_n} g(\cdot/n)) = \int_B |\nabla g|^2$ for every $g \in \mathcal{A}(B)$.

*Step 2: Saturation properties.* Call $g \in \mathcal{A}(B)$ *saturated on $B$* if $\lim_{n \to \infty} \mathrm{Var}_{R_n}((h, A_{R_n} g(\cdot/n))) = \sigma^2 \int_B |\nabla g|^2$ for every admissible sequence $R_n$ for $B$.
- *Linearity:* If $g_1, \dots, g_k \in \mathcal{A}(B)$ are saturated on $B$ and $R_n$ is admissible for $B$, their covariance matrices $C^{(n)}$ are bounded by (37). Along any subsequence with $C^{(n)} \to C$, let $E_{ij} := \sigma^2 \int_B \nabla g_i \cdot \nabla g_j$. Applying (37) to every linear combination $\sum_i c_i g_i$ gives $E - C \ge 0$, while $(E - C)_{ii} = 0$ for all $i$. Hence $C = E$ (for a symmetric positive-semidefinite matrix $M$ with $M_{ii} = 0$ for all $i$, $0 \le M_{ii} + 2t M_{ij} + t^2 M_{jj} = 2t M_{ij}$ for all $t \in \mathbb{R}$ forces $M_{ij} = 0$). Since the subsequence was arbitrary, $C^{(n)} \to E$, so every linear combination of $g_1, \dots, g_k$ is saturated on $B$.
- *Restriction:* Suppose $B$ lies in the interior of a rectangle $\widetilde B$, $g \in \mathcal{A}(\widetilde B)$, $R_n$ is admissible for $B$, and there exists an admissible sequence $\widetilde R_n$ for $\widetilde B$ with $R_n \subset \widetilde R_n$ (for large $n$) such that $\lim_{n \to \infty} \mathrm{Var}_{\widetilde R_n}((h, A_{\widetilde R_n} g(\cdot/n))) = \sigma^2 \int_{\widetilde B} |\nabla g|^2$. Partition $\widetilde R_n \setminus R_n$ into four disjoint discrete rectangles $S_{1, n}, \dots, S_{4, n}$ (top, bottom, left-middle, right-middle) admissible for the four nondegenerate rectangles $S_1, \dots, S_4$ partitioning $\widetilde B \setminus B$. There are $O(n)$ seam edges, each of weight $O(n^{-1})$, so the seam flow energy is $O(n^{-1}) \to 0$. Cutting, Minkowski, and boundedness of the variances yield $\mathrm{Var}_{\widetilde R_n} \le \mathrm{Var}_{R_n} + \sum_{i=1}^4 \mathrm{Var}_{S_{i, n}} + o(1)$. Subtracting (37) on each $S_i$ gives $\liminf_n \mathrm{Var}_{R_n} \ge \sigma^2 \int_B |\nabla g|^2$; combined with (37) on $B$, $\lim_n \mathrm{Var}_{R_n} = \sigma^2 \int_B |\nabla g|^2$.
- *Gradient-$L^2$ closure:* If $g, g_j \in \mathcal{A}(B)$, each $g_j$ is saturated on $B$, and $\|\nabla(g - g_j)\|_{L^2(B)} \to 0$, then $g - g_j \in \mathcal{A}(B)$, so Step 1, Lemma 2.4, and Minkowski give $\limsup_n |\mathrm{Var}_{R_n}((h, A_{R_n} g(\cdot/n)))^{1/2} - \sigma \|\nabla g\|_{L^2(B)}| \le (\frac{\sqrt{2}}{\beta} + \sigma)\|\nabla(g - g_j)\|_{L^2(B)}$. Letting $j \to \infty$ shows $g$ is saturated on $B$.

*Step 3: Site-reflection folding.* Suppose a finite discrete rectangle $\widetilde R$ admits an involutive graph automorphism $\theta : \widetilde R \to \widetilde R$ partitioning $\widetilde R = \widetilde R_+ \sqcup \ell \sqcup \widetilde R_-$ with $\ell = \{x \in \widetilde R : \theta(x) = x\} \ne \emptyset$, $\theta(\widetilde R_+) = \widetilde R_-$, and *no* edge of $E_{\mathrm{int}}(\widetilde R)$ connecting $\widetilde R_+$ to $\widetilde R_-$. Let $\psi : \widetilde R \to \mathbb{R}$ be odd ($\psi \circ \theta = -\psi$, so $\psi|_\ell = 0$), and put $\psi_+ := \psi \mathbf{1}_{\widetilde R_+}$. Let $E_+$ (resp. $E_-$) be the edges of $E_{\mathrm{int}}(\widetilde R)$ with at least one endpoint in $\widetilde R_+$ (resp. $\widetilde R_-$). Then $E_+ \cap E_- = \emptyset$, $\theta(E_+) = E_-$, and $\nabla_e \psi = 0$ for all edges in $E_{\mathrm{int}}(\ell)$. Setting $X_\pm(h) := \sum_{e \in E_\pm} (\nabla_e \psi)(\nabla_e h)$, we have $(h, A_{\widetilde R} \psi) = X_+(h) + X_-(h)$, $(h, A_{\widetilde R} \psi_+) = X_+(h)$, and $X_-(h) = -X_+(h \circ \theta)$. Pin $\mu_{\widetilde R, \beta}^{\mathrm{free}}$ at a vertex $o \in \ell$. Conditionally on $h|_\ell$, the two fields $h|_{\widetilde R_+}$ and $h|_{\widetilde R_-}$ are independent and $(h \circ \theta)|_{\widetilde R_+}$ has the same conditional law as $h|_{\widetilde R_+}$, because the weight factors over $E_+$, $E_-$, and $E_{\mathrm{int}}(\ell)$ symmetrically. Hence
$$
\mathrm{Cov}(X_+, X_-) = \mathbb{E}[X_+ X_-] = \mathbb{E}\bigl[\mathbb{E}[X_+ \mid h|_\ell]\, \mathbb{E}[X_- \mid h|_\ell]\bigr] = -\mathbb{E}\bigl[(\mathbb{E}[X_+ \mid h|_\ell])^2\bigr] \le 0.
$$
Since $\mathrm{Var}(X_-) = \mathrm{Var}(X_+)$, it follows that $\mathrm{Var}(X_+) \ge \frac{1}{2}\mathrm{Var}(X_+ + X_-)$.

*Axis folds:* Fix $t \in \mathbb{R}$, $B = [a_1, b_1] \times [a_2, b_2]$, and $R_n$ admissible for $B$. Choose $M > \max(|a_1 - t|, |b_1 - t|) + 1$, $c_2 < a_2$, $d_2 > b_2$, and set $r_n := \lfloor n t \rfloor$, $t_n := r_n / n$, $M_n := \lfloor n M \rfloor$, and $\widetilde R_n := \{r_n - M_n, \dots, r_n + M_n\} \times \{\lfloor n c_2 \rfloor, \dots, \lfloor n d_2 \rfloor\}$, which is admissible for $\widetilde B := [t - M, t + M] \times [c_2, d_2]$ (containing $B$ in its interior) and symmetric under $\theta(i, j) = (2r_n - i, j)$ with $\ell = \{i = r_n\}$. Applying the fold to $\psi(i, j) = i/n - t_n$ and using (34) gives $\liminf_n \mathrm{Var}_{\widetilde R_n}((h, A_{\widetilde R_n} \psi_+)) \ge \frac{1}{2}\sigma^2 |\widetilde B| = \sigma^2 \int_{\widetilde B} |\nabla(z_1 - t)_+|^2\, dz$. Since $t_n \le t < t_n + 1/n$, the discrete gradients of $\psi_+(i, j) = (i/n - t_n)_+$ and $(i/n - t)_+$ differ only on the $O(n)$ horizontal edges between $i = r_n$ and $i = r_n + 1$, each by at most $1/n$ (flow energy $O(n^{-1}) \to 0$). By (37) and restriction, $(z_1 - t)_+$ is saturated on $B$, and symmetrically so is $(z_2 - t)_+$. For any $F \in C^2(\mathbb{R})$, piecewise-linear interpolants of $F$ on a uniform mesh of $[a_1 - 1, b_1 + 1]$ are finite linear combinations of $1$, $z_1$, and $(z_1 - t_k)_+$ converging to $F$ in $W^{1, \infty}([a_1, b_1])$. Thus $F(z_1)$ and $F(z_2)$ are saturated on every rectangle $B$.

*Diagonal folds:* Fix $t \in \mathbb{R}$, $F \in C^2(\mathbb{R})$, $B = [a_1, b_1] \times [a_2, b_2]$, and $R_n$ admissible for $B$. Choose $p < \min(a_1, a_2 + t) - 1$ and $q > \max(b_1, b_2 + t) + 1$. Set $r_n := \lfloor n t \rfloor$, $t_n := r_n / n$, $P_n := \lfloor n p \rfloor$, $P'_n := \lfloor n q \rfloor$, and $\widetilde R_n := \{P_n, \dots, P'_n\} \times \{P_n - r_n, \dots, P'_n - r_n\}$, admissible for $\widetilde B := [p, q] \times [p - t, q - t]$ (containing $B$ in its interior). The involution $\theta(i, j) := (j + r_n, i - r_n)$ preserves $\widetilde R_n$ and $E_{\mathrm{int}}(\widetilde R_n)$, fixes $\ell = \{i - j = r_n\} \ni (P_n, P_n - r_n)$, and no nearest-neighbour edge crosses $\ell$ because $|(i' - j') - (i - j)| = 1$ for $(i, j) \sim (i', j')$. Put $g_n(z) := F(z_1) - F(z_2 + t_n)$ and $g_0(z) := F(z_1) - F(z_2 + t)$. Then $g_0$ is saturated on $\widetilde B$, and since $0 \le t - t_n < 1/n$ and $F \in C^2$, $|\nabla_e(g_n - g_0)(\cdot/n)| \le C n^{-2}$ on all $O(n^2)$ edges of $\widetilde R_n$ (flow energy $O(n^{-2}) \to 0$). Since $g_n(\theta(i, j)/n) = -g_n((i, j)/n)$, folding yields $\liminf_n \mathrm{Var}_{\widetilde R_n}((h, A_{\widetilde R_n} f_n(\cdot/n))) \ge \frac{1}{2}\sigma^2 \int_{\widetilde B} |\nabla g_0|^2 = \sigma^2 \int_{\widetilde B} |\nabla f_0|^2$, where $f_n := g_n \mathbf{1}_{\{z_1 > z_2 + t_n\}}$ and $f_0 := g_0 \mathbf{1}_{\{z_1 > z_2 + t\}} \in \mathcal{A}(\widetilde B)$. On edges with both endpoints satisfying $i - j \le r_n$, $f_n = f_0 = 0$; on edges with both satisfying $i - j \ge r_n + 1$, $|\nabla_e(f_n - f_0)(\cdot/n)| \le C n^{-2}$; on the remaining $O(n)$ edges with $\{i - j, i' - j'\} = \{r_n, r_n + 1\}$, $|\nabla_e(f_n - f_0)(\cdot/n)| \le C n^{-1}$ by uniform Lipschitz continuity. Thus the difference flow energy is $O(n^{-1}) \to 0$. By (37) and restriction, $f_0$ is saturated on $B$.

*All smooth $g$:* Given $g$ smooth on a neighbourhood of $B$, multiply by a smooth cutoff equal to $1$ near $B$ so that $g \in C_c^\infty((-K, K)^2)$ for some $K > 0$. Define $F_t(s) := -\int_{-K}^s \partial_1 \partial_2 g(u, u - t)\, du$. Then $F_t \equiv 0$ for $|t| \ge 2K$, $(t, s) \mapsto F_t(s)$ is smooth, and $F_t'(s) = -\partial_1 \partial_2 g(s, s - t)$. Set
$$
\Phi(z_1, z_2) := \int_{-2K}^{2K} \bigl(F_t(z_1) - F_t(z_2 + t)\bigr)\mathbf{1}_{\{z_1 > z_2 + t\}}\, dt = \int_{-\infty}^{z_1 - z_2} \bigl(F_t(z_1) - F_t(z_2 + t)\bigr)\, dt.
$$
Because the integrand vanishes at $t = z_1 - z_2$, $\Phi$ is $C^\infty$ with $\partial_1 \Phi(z) = \int_{-2K}^{2K} F_t'(z_1)\mathbf{1}_{\{t < z_1 - z_2\}}\, dt$, $\partial_2 \Phi(z) = -\int_{-2K}^{2K} F_t'(z_2 + t)\mathbf{1}_{\{t < z_1 - z_2\}}\, dt$, and $\partial_2 \partial_1 \Phi(z) = -F_{z_1 - z_2}'(z_1) = \partial_1 \partial_2 g(z)$. Hence $g(z) - \Phi(z) = u_1(z_1) + u_2(z_2)$ with $u_1(z_1) := (g - \Phi)(z_1, 0)$ and $u_2(z_2) := (g - \Phi)(0, z_2) - (g - \Phi)(0, 0)$ both smooth. For $N \ge 1$ and $t_k := -2K + 4Kk/N$, the Riemann sum $\Phi_N(z) := \frac{4K}{N}\sum_{k=0}^{N-1} (F_{t_k}(z_1) - F_{t_k}(z_2 + t_k))\mathbf{1}_{\{z_1 > z_2 + t_k\}}$ belongs to $\mathcal{A}(B)$ and is saturated on $B$. For $z \in B$ with $z_1 - z_2 \notin \{t_0, \dots, t_N\}$, at most one interval $[t_k, t_{k+1}]$ contains $z_1 - z_2$ (contributing $O(N^{-1})$) and on every other interval $|F_t'(z_1) - F_{t_k}'(z_1)| + |F_t'(z_2 + t) - F_{t_k}'(z_2 + t_k)| = O(N^{-1})$, so $|\nabla(\Phi - \Phi_N)(z)| = O(N^{-1})$ uniformly a.e. on $B$. Thus $\|\nabla(\Phi - \Phi_N)\|_{L^2(B)} \to 0$, so $\Phi$ and hence $g = \Phi + u_1 + u_2$ are saturated on $B$.

*Step 4: Laplace transforms (35).* Let $g$ be smooth on a neighbourhood of $B$ with $M_g := \sup_{B'} |\nabla g| < \infty$ on a compact neighbourhood $B'$ of $B$, and set $X_n := (h, A_{R_n} g(\cdot/n))$. By (18) and saturation, $\liminf_n \log \mathbb{E}[e^{X_n}] \ge \frac{1}{2}\lim_n \mathrm{Var}_{R_n}(X_n) = \frac{\sigma^2}{2}\int_B |\nabla g|^2$. For the upper bound, fix $p > 1$, put $q := p/(p - 1)$, and take $r > 0$ small enough that $4 p (M_g + 1) r \le \beta / \sqrt{2}$. Partition $B$ into $N_1 N_2 \le C_B r^{-2}$ congruent subrectangles $C_j$ of side lengths $\le r$, and partition $R_n$ into disjoint admissible discrete rectangles $C_{j, n}$. Write $X_n = \sum_j X_{j, n} + S_n$, where $X_{j, n} := (h, A_{C_{j, n}} g(\cdot/n))$ and $S_n$ is the sum over the $O_r(n)$ seam edges, whose flow energy $E_{\mathrm{seam}, n}$ is $O_r(n^{-1}) \to 0$. For all sufficiently large $n$, $q \sqrt{E_{\mathrm{seam}, n}} \le \beta / \sqrt{2}$, and each $X_{j, n}$ has flow energy $E_{j, n} \le 4 M_g^2 r^2$, so $2p\sqrt{E_{j, n}} \le \beta / \sqrt{2}$. Using $|e^y - 1 - y - \frac{1}{2}y^2| \le \frac{1}{6}|y|^3 e^{|y|}$, $\mathbb{E}_{C_{j, n}}[X_{j, n}] = 0$, Cauchy–Schwarz, and Lemma 2.4 (giving $\mathbb{E}_{C_{j, n}}[e^{2p|X_{j, n}|}] \le 2e$ and $\mathbb{E}_{C_{j, n}}[|X_{j, n}|^6] \le C_\beta E_{j, n}^3$), we obtain
$$
\log \mathbb{E}_{C_{j, n}}[e^{p X_{j, n}}] \le \mathbb{E}_{C_{j, n}}[e^{p X_{j, n}}] - 1 \le \frac{p^2}{2}\mathrm{Var}_{C_{j, n}}(X_{j, n}) + C_{\beta, p, g}\, r^3.
$$
By Hölder's inequality, Lemma 2.3(a), and Lemma 2.4, for all sufficiently large $n$,
$$
\log \mathbb{E}_{R_n}[e^{X_n}] \le \frac{1}{p}\sum_j \log \mathbb{E}_{C_{j, n}}[e^{p X_{j, n}}] + \frac{2q}{\beta^2} E_{\mathrm{seam}, n} < \infty.
$$
Applying (37) to each $C_j$, we get $\limsup_n \log \mathbb{E}_{R_n}[e^{X_n}] \le \frac{p\sigma^2}{2}\int_B |\nabla g|^2 + C_{\beta, p, g, B}\, r$. Letting $r \downarrow 0$ and then $p \downarrow 1$ proves (35).

*Step 5: Density profiles (36).* Let $m_{i, n} := q_{i, n} - p_{i, n} + 1$, $a_{i, n} := p_{i, n}/n \to a_i$, and $L_{i, n} := m_{i, n}/n \to L_i$. For each $k \in \mathbb{Z}_{\ge 0}^2 \setminus \{(0, 0)\}$, put $g_k := \mu_k^{-1} e_k \in C^\infty(\mathbb{R}^2)$ and, for $n$ large enough that $k_i < m_{i, n}$, define $g_{k, n}(x) := g_k(\Phi_n(x/n))$ on $R_n$, where $\Phi_{n, i}(z_i) := a_i + \frac{L_i}{L_{i, n}}(z_i - a_{i, n} + \frac{1}{2n})$. By Lemma 2.5(1), $g_{k, n}$ is a scalar multiple of $\psi_k$, so $A_{R_n} g_{k, n} = \lambda_{k, n} g_{k, n}$ with $n^2 \lambda_{k, n} = 4n^2\sin^2(\frac{\pi k_1}{2 m_{1, n}}) + 4n^2\sin^2(\frac{\pi k_2}{2 m_{2, n}}) \to \mu_k$. Since $\Phi_n(z) \to z$ in $C^1$ on a neighbourhood of $B$, we have $|\nabla_e(g_{k, n} - g_k(\cdot/n))| = o(n^{-1})$ uniformly on $E_{\mathrm{int}}(R_n)$, so $(g_{k, n} - g_k(\cdot/n), A_{R_n}(g_{k, n} - g_k(\cdot/n))) \to 0$, and the piecewise-constant density $\widetilde{A_{R_n} g_{k, n}}$ converges to $e_k \mathbf{1}_B$ in $L^2(\mathbb{R}^2)$.

For each integer $K \ge 1$, set $g^{(K)} := \sum_{0 < |k| \le K} \hat f_k g_k$, $g_n^{(K)} := \sum_{0 < |k| \le K} \hat f_k g_{k, n}$, and $X_{K, n} := (h, A_{R_n} g^{(K)}(\cdot/n))$. By (35) applied to $t g^{(K)}$, $\log \mathbb{E}_{R_n}[e^{t X_{K, n}}] \to \frac{1}{2} t^2 \sigma^2 \sum_{0 < |k| \le K} \hat f_k^2 / \mu_k$. Write $f_n - A_{R_n} g^{(K)}(\cdot/n) = r_{K, n} + A_{R_n}(g_n^{(K)} - g^{(K)}(\cdot/n))$, where $r_{K, n} := f_n - A_{R_n} g_n^{(K)}$ has sum $0$. By Lemma 2.5(1),
$$
(r_{K, n}, A_{R_n}^+ r_{K, n}) \le \frac{\max(L_{1, n}, L_{2, n})^2}{4} \|\tilde f_n - \widetilde{A_{R_n} g_n^{(K)}}\|_{L^2(\mathbb{R}^2)}^2 \xrightarrow{n \to \infty} \frac{\max(L_1, L_2)^2}{4} \sum_{|k| > K} \hat f_k^2.
$$
Using $(w^{(1)} + w^{(2)})^2 \le 2(w^{(1)})^2 + 2(w^{(2)})^2$ for the sum of the two error flows and letting $K \to \infty$, Lemma 2.6(b) yields (36). Applying (36) and Lemma 2.6(a) to arbitrary real linear combinations gives joint convergence in distribution (Cramér–Wold), and the uniform exponential moment bounds give uniform integrability and hence convergence of all mixed moments. $\square$

**Corollary 3.3 (Strict monotonicity and face-to-volume vanishing).**
*(a) For all $0 < \beta_1 < \beta_2$, putting $\delta := \beta_2 - \beta_1$ and $K := \frac{1}{\delta^2} + \frac{1}{\delta \beta_2} = \frac{2\beta_2 - \beta_1}{\beta_2 \delta^2}$, one has*
$$
\sigma^2(\beta_2) \le \frac{\sigma^2(\beta_1)}{1 + \sigma^2(\beta_1) / K}.
\tag{38}
$$
*(b) If $\sigma^2(\beta) = 0$, then $\lim_{m \to \infty} \mathrm{Var}_{\mu_{B_m, \beta}^{\mathrm{free}}}((h, \rho_{B_m, \alpha} - u_m)) = 0$ for every $\alpha \in \{\pm 1, \pm 2\}$.*

*Proof.* (a) If $\sigma^2(\beta_1) = 0$, then $\sigma^2(\beta_2) = 0$ by monotonicity. Assume $v := \sigma^2(\beta_1) > 0$. On $B_m$ ($m \ge 2$, pinned at $0$), let $E_h$ be the set of $m(m - 1)$ horizontal edges (oriented from left to right) and $E_v$ the vertical edges. Let $\mu'$ be the free SOS law on $B_m$ with coupling $\beta_2$ on $E_h$ and $\beta_1$ on $E_v$, and put $X := \frac{1}{m}\sum_{e \in E_h} \nabla_e h$. By (19), $s_m(\beta_2) \le \mathrm{Var}_{\mu'}(X)$. Expand $e^{-\delta |\nabla_e h|} = \int_0^\infty e^{-(\nabla_e h)^2 / (2 s_e)}\, \nu_\delta(ds_e)$ for each $e \in E_h$ (Lemma 2.1), defining a joint probability measure $\mathbb{P}$ on $(h, s)$ with $h$-marginal $\mu'$. By (13) and Lemma 2.3(c), $\mathbb{E}[s_e] = \frac{1}{\delta^2} + \frac{1}{\delta}\mathbb{E}_{\mu'}[|\nabla_e h|] \le \frac{1}{\delta^2} + \frac{1}{\delta \beta_2} = K$. Setting $S_m := \frac{1}{m^2}\sum_{e \in E_h} s_e > 0$, we have $\mathbb{E}[S_m] \le \frac{m(m - 1)}{m^2} K \le K$.

For each fixed $s \in (0, \infty)^{E_h}$, Cauchy–Schwarz gives $X^2 = (\frac{1}{m}\sum_{e \in E_h} \nabla_e h)^2 \le S_m \sum_{e \in E_h} (\nabla_e h)^2 / s_e$, so $\sum_{e \in E_h} (\nabla_e h)^2 / s_e - X^2 / u$ is a positive-semidefinite quadratic form in $h$ whenever $u \ge S_m$. For $u > 0$, define $V_m(u) := \mathbb{E}_{\beta_1}[X^2 e^{-X^2/(2u)}] / \mathbb{E}_{\beta_1}[e^{-X^2/(2u)}]$, where $\mathbb{E}_{\beta_1}$ denotes expectation under $\mu_{B_m, \beta_1}^{\mathrm{free}}$. Since the conditional law of $h$ given $s$ is symmetric and obtained by tilting the $e^{-X^2/(2u)}$-weighted law (which lies in $\mathcal{L}$) by a Gaussian factor, (19) gives $\mathrm{Var}(X \mid s) \le V_m(u)$ for every $u \ge S_m$, and also $\mathrm{Var}(X \mid s) \le s_m(\beta_1)$.

Put $\varphi(u) := \frac{v u}{u + v}$ for $u \ge 0$; note that $\varphi(0) = 0$, $\varphi$ is strictly increasing and concave ($\varphi''(u) = -2v^2/(u + v)^3 < 0$), and $\lim_{u \to \infty} \varphi(u) = v$. By Theorem 3.2(1) and Lemma 2.6(a), $X \Rightarrow Z \sim \mathcal{N}(0, v)$ under $\mu_{B_m, \beta_1}^{\mathrm{free}}$, so for every fixed $u > 0$ (as $x \mapsto x^2 e^{-x^2/(2u)}$ and $x \mapsto e^{-x^2/(2u)}$ are bounded and continuous), $V_m(u) \to \mathbb{E}[Z^2 e^{-Z^2/(2u)}]/\mathbb{E}[e^{-Z^2/(2u)}] = (v^{-1} + u^{-1})^{-1} = \varphi(u)$. Given $\varepsilon > 0$, choose $0 = u_0 < u_1 < \dots < u_N < \infty$ with $\varphi(u_j) - \varphi(u_{j-1}) \le \varepsilon$ ($1 \le j \le N$) and $v - \varphi(u_N) \le \varepsilon$. For all sufficiently large $m$, $V_m(u_j) \le \varphi(u_j) + \varepsilon$ for all $j$ and $s_m(\beta_1) \le v + \varepsilon$, whence $\mathrm{Var}(X \mid s) \le \varphi(S_m) + 2\varepsilon$ for every $s$ (using $u_j$ when $S_m \in (u_{j-1}, u_j]$ and $s_m(\beta_1)$ when $S_m > u_N$). Since $\mathbb{E}[X \mid s] = 0$, Jensen's inequality gives
$$
s_m(\beta_2) \le \mathbb{E}[\mathrm{Var}(X \mid s)] \le \mathbb{E}[\varphi(S_m)] + 2\varepsilon \le \varphi(\mathbb{E}[S_m]) + 2\varepsilon \le \varphi(K) + 2\varepsilon.
$$
Letting $m \to \infty$ and then $\varepsilon \downarrow 0$ yields (38).

(b) By symmetry take $\alpha = +1$. Fix $r \in (0, 1)$ and let $s := \lfloor r m \rfloor$ (for $m > 2/r$). By Lemmas 2.4 and 2.5(3), $\mathrm{Var}_{B_m}((h, \rho_{B_m, +1} - \rho^{(s)})) \le \frac{2r}{\beta^2}$. Meanwhile $\rho^{(s)} - u_m$ has sum $0$ and its scaled density converges in $L^2(\mathbb{R}^2)$ to $r^{-1}\mathbf{1}_{[1 - r, 1] \times [0, 1]} - \mathbf{1}_{[0, 1]^2}$, so Theorem 3.2(2) and Lemma 2.6(a) at $\sigma^2(\beta) = 0$ give $\mathrm{Var}_{B_m}((h, \rho^{(s)} - u_m)) \to 0$. Letting $m \to \infty$ and then $r \downarrow 0$ proves (b). $\square$

---

## 4. Primal Seam-Weakening, the Forbidden Range, and Localisation at $\sigma^2 = 0$

For any finite connected $B \subset \mathbb{Z}^2$ and any $s \in \mathbb{R}^B$ with $\sum_{x \in B} s_x \in \mathbb{Z}$, define
$$
w_B(s) := \mathbb{E}_{\mu_{B, \beta}^{\mathrm{free}}}\bigl[e^{2\pi i (h, s)}\bigr] = \mathbb{E}_{\mu_{B, \beta}^{\mathrm{free}}}\bigl[\cos(2\pi (h, s))\bigr] \in (0, 1].
\tag{39}
$$
Because $e^{2\pi i (h + c\mathbf{1}_B, s)} = e^{2\pi i (h, s)}$ for all $c \in \mathbb{Z}$, $w_B(s)$ is independent of the choice of pinned root $o \in B$, satisfies $w_B(-s) = w_B(s)$, and is invariant under every graph automorphism of $(B, E_{\mathrm{int}}(B))$. Strict positivity follows from Lemma 2.2(b).

### 4.1. Primal seam-weakening

For an integer $K \ge 2$, write $\mathbb{R}^K_0 := \{Q \in \mathbb{R}^K : \sum_{i=1}^K Q_i = 0\}$, $\mathbb{Z}^K_0 := \mathbb{Z}^K \cap \mathbb{R}^K_0$, and let $\delta^{(i)} \in \mathbb{R}^K$ denote the $i$-th standard basis vector.

**Lemma 4.1 (Primal seam-weakening).**
*Fix $\beta > 0$, $m \ge 1$, and a discrete rectangle $B \subset \mathbb{Z}^2$ partitioned into $K \ge 2$ disjoint translates $B^{(1)}, \dots, B^{(K)}$ of $B_m$ arranged as a grid of adjacent $m \times m$ cells, with connected coarse adjacency graph $\mathcal{G} = (\{1, \dots, K\}, \mathcal{E})$. For each unordered coarse edge $e = \{i, j\} \in \mathcal{E}$, let $\{(x_{e, r}, y_{e, r})\}_{r=1}^m$ be the $m$ nearest-neighbour seam edges between $B^{(i)}$ and $B^{(j)}$ (with $x_{e, r} \in B^{(i)}$, $y_{e, r} \in B^{(j)}$), so that $E_{\mathrm{int}}(B) = \bigsqcup_{i=1}^K E_{\mathrm{int}}(B^{(i)}) \sqcup E_{\mathrm{seam}}$ with $E_{\mathrm{seam}} := \bigsqcup_{e \in \mathcal{E}} \{x_{e, r} y_{e, r} : 1 \le r \le m\}$, and let $\rho_{i, e} \in \mathbb{R}^{B^{(i)}}$ be the uniform probability vector on the $m$ vertices of $B^{(i)}$ incident to seam $e$.*

*Let $F$ be a linear map assigning to each $Q \in \mathbb{R}^K_0$ an antisymmetric family $(F_{i, j}(Q))_{\{i, j\} \in \mathcal{E}}$ ($F_{j, i}(Q) = -F_{i, j}(Q)$) satisfying $\sum_{j : \{i, j\} \in \mathcal{E}} F_{i, j}(Q) = Q_i$ for all $i \in \{1, \dots, K\}$. For $\delta > 0$, define the symmetric strictly positive-definite operator $M_\delta : \mathbb{R}^K_0 \to \mathbb{R}^K_0$ by*
$$
(Q, M_\delta Q) := 4\pi^2 \delta \sum_{\{i, j\} \in \mathcal{E}} F_{i, j}(Q)^2 + \sum_{i = 1}^K Q_i^2,
$$
*and for $Q \in \mathbb{R}^K_0$ set $\tau_i(Q) := \sum_{j : \{i, j\} \in \mathcal{E}} F_{i, j}(Q)\, \rho_{i, \{i, j\}} \in \mathbb{R}^{B^{(i)}}$. Then for every $s \in \mathbb{R}^B$ with $\sum_{x \in B} s_x = \ell \in \mathbb{Z}$, writing $s_i^{\mathrm{ext}} := s|_{B^{(i)}}$ and $\xi_i := \sum_{x \in B^{(i)}} s_x$, we have*
$$
w_B(s) \ge \left(1 - \frac{2 |\mathcal{E}|}{\beta^2 m \delta}\right)_+
\frac{\sum_{n \in \mathbb{Z}^K,\, \sum_i n_i = \ell} e^{-\frac{1}{2}(n - \xi, M_\delta(n - \xi))} \prod_{i = 1}^K w_{B^{(i)}}\bigl(s_i^{\mathrm{ext}} + \tau_i(n - \xi)\bigr)}{\sum_{n \in \mathbb{Z}^K_0} e^{-\frac{1}{2}(n, M_\delta n)} \prod_{i = 1}^K w_{B^{(i)}}\bigl(\tau_i(n)\bigr)}.
\tag{40}
$$

*Proof.* Note first that $\sum_{x \in B^{(i)}} (s_i^{\mathrm{ext}} + \tau_i(n - \xi))_x = \xi_i + (n_i - \xi_i) = n_i \in \mathbb{Z}$ and $\sum_{x \in B^{(i)}} \tau_i(n)_x = n_i \in \mathbb{Z}$, so all factors $w_{B^{(i)}}$ are well-defined and lie in $(0, 1]$; since $(Q, M_\delta Q) \ge \|Q\|_2^2$, both sums converge absolutely and the denominator is at least $1$ (its $n = 0$ term).

Pick a root $o_i \in B^{(i)}$ for each $i$, and work on $L := \{h \in \mathbb{Z}^B : h_{o_1} = 0\}$. Write $p_{\mathrm{int}}(h) := \prod_{i=1}^K \exp(-\beta \sum_{e' \in E_{\mathrm{int}}(B^{(i)})} |\nabla_{e'} h|)$ and $d_{e, r}(h) := h(x_{e, r}) - h(y_{e, r})$ (fixing an ordering $(i, j)$ for each $e \in \mathcal{E}$). Applying Lemma 2.1 to every edge in $E_{\mathrm{seam}}$ defines a joint probability measure $\mathbb{P}$ on $L \times (0, \infty)^{E_{\mathrm{seam}}}$ whose $h$-marginal is $\mu_{B, \beta}^{\mathrm{free}}$ (pinned at $o_1$) and whose conditional law $\mu_t$ of $h$ given $t = (t_{e, r})$ has weight
$$
p_t(h) := p_{\mathrm{int}}(h) \exp\!\left(-\frac{1}{2} \sum_{e \in \mathcal{E}} \sum_{r = 1}^m \frac{d_{e, r}(h)^2}{t_{e, r}}\right).
$$
Since $B$ is connected, $(L, p_t) \in \mathcal{L}$, so $\mathbb{E}_{\mu_t}[\cos(2\pi(h, s))] > 0$ for every $t$ by Lemma 2.2(b). By (13) and Lemma 2.3(c), $\mathbb{E}[t_{e, r}] = \frac{1}{\beta^2} + \frac{1}{\beta}\mathbb{E}_{\mu_{B, \beta}^{\mathrm{free}}}[|d_{e, r}(h)|] < \frac{2}{\beta^2}$. Setting $T_e := \frac{1}{m^2}\sum_{r=1}^m t_{e, r}$ and $\mathcal{G}_\delta := \{T_e \le \delta \text{ for all } e \in \mathcal{E}\}$, Markov's inequality and a union bound give $\mathbb{P}(\mathcal{G}_\delta) \ge (1 - \frac{2|\mathcal{E}|}{\beta^2 m \delta})_+$.

Define the linear map $\Lambda : \mathbb{R}^B \to \mathbb{R}^K_0$ by requiring, for every $Q \in \mathbb{R}^K_0$,
$$
(Q, \Lambda(h)) = \sum_{\{i, j\} \in \mathcal{E}} F_{i, j}(Q)\bigl((h|_{B^{(i)}}, \rho_{i, \{i, j\}}) - (h|_{B^{(j)}}, \rho_{j, \{i, j\}})\bigr) = \sum_{i = 1}^K \bigl(h|_{B^{(i)}}, \tau_i(Q)\bigr),
$$
where the second equality uses $F_{j, i} = -F_{i, j}$ (and shows independence of edge orientation). Put $q_\delta(h) := 4\pi^2 (\Lambda(h), M_\delta^{-1} \Lambda(h))$. Using the variational formula $\frac{1}{2}(y, M_\delta^{-1} y) = \sup_{Q \in \mathbb{R}^K_0} \{(Q, y) - \frac{1}{2}(Q, M_\delta Q)\}$, dropping $-\frac{1}{2}\sum_i Q_i^2 \le 0$, and applying $2\pi a b - 2\pi^2 \delta a^2 \le b^2 / (2\delta)$ on each coarse edge, we obtain for every $h \in \mathbb{R}^B$:
$$
\frac{1}{2} q_\delta(h) \le \sum_{e = \{i, j\} \in \mathcal{E}} \frac{\bigl((h|_{B^{(i)}}, \rho_{i, e}) - (h|_{B^{(j)}}, \rho_{j, e})\bigr)^2}{2\delta}.
$$
For $t \in \mathcal{G}_\delta$, Cauchy–Schwarz gives $((h|_{B^{(i)}}, \rho_{i, e}) - (h|_{B^{(j)}}, \rho_{j, e}))^2 = (\frac{1}{m}\sum_{r=1}^m d_{e, r}(h))^2 \le T_e \sum_{r=1}^m d_{e, r}(h)^2 / t_{e, r} \le \delta \sum_{r=1}^m d_{e, r}(h)^2 / t_{e, r}$. Hence $h \mapsto \sum_{e, r} d_{e, r}(h)^2 / t_{e, r} - q_\delta(h)$ is a positive-semidefinite quadratic form on $\mathbb{R}^B$.

Consider $p_{\mathrm{weak}}(h) := p_{\mathrm{int}}(h) e^{-\frac{1}{2} q_\delta(h)}$ on $L$. To check coercivity (16), if $h \in \mathrm{span}(L)$ vanishes on all interior edge gradients, then $h|_{B^{(i)}} \equiv c_i$ with $c_1 = 0$, so $(Q, \Lambda(h)) = \sum_{i=1}^K c_i Q_i$ for all $Q \in \mathbb{R}^K_0$; if also $q_\delta(h) = 0$, then $\Lambda(h) = 0$ (as $M_\delta > 0$), forcing $c_1 = \dots = c_K = 0$. Thus $(L, p_{\mathrm{weak}}) \in \mathcal{L}$. Letting $\mu_{\mathrm{weak}}$ be its probability measure, (19) gives $\mathbb{E}_{\mu_t}[\cos(2\pi(h, s))] \ge \mathbb{E}_{\mu_{\mathrm{weak}}}[\cos(2\pi(h, s))] = \mathbb{E}_{\mu_{\mathrm{weak}}}[e^{2\pi i (h, s)}]$ for all $t \in \mathcal{G}_\delta$. Since $\mathbb{E}_{\mu_t}[\cos(2\pi(h, s))] > 0$ for all $t$, averaging over $t$ gives $w_B(s) \ge \mathbb{P}(\mathcal{G}_\delta)\, \mathbb{E}_{\mu_{\mathrm{weak}}}[e^{2\pi i (h, s)}]$.

To evaluate $\mathbb{E}_{\mu_{\mathrm{weak}}}[e^{2\pi i (h, s)}]$, parametrise $h \in L$ bijectively as $h|_{B^{(i)}} = h_i^0 + k_i \mathbf{1}_{B^{(i)}}$, where $h_i^0 \in \mathbb{Z}^{B^{(i)}}$ has $h_i^0(o_i) = 0$, $k_1 = 0$, and $k' = (k_2, \dots, k_K) \in \mathbb{Z}^{K - 1}$. Let $P_0 : \mathbb{R}^K \to \mathbb{R}^K_0$ be orthogonal projection, and set $v := \Lambda(h^0) \in \mathbb{R}^K_0$ and $\xi_0 := \xi - \ell \delta^{(1)} \in \mathbb{R}^K_0$. Then $\Lambda(h) = P_0 k + v$, and since $k_1 = 0$, $(h, s) = \sum_{i=1}^K (h_i^0, s_i^{\mathrm{ext}}) + (\xi_0, P_0 k)$. The map $k' \mapsto P_0(0, k')$ is a linear isomorphism $\mathbb{R}^{K - 1} \to \mathbb{R}^K_0$ (if $(0, k') \in \mathbb{R}\mathbf{1}$, then $k' = 0$), so $\Gamma := \{P_0(0, k') : k' \in \mathbb{Z}^{K - 1}\}$ is a full-rank lattice in $\mathbb{R}^K_0$. Its dual lattice in $\mathbb{R}^K_0$ is $\Gamma^* = \mathbb{Z}^K_0$: for $q \in \mathbb{R}^K_0$, $(q, P_0(0, k')) = \sum_{i=2}^K q_i k_i \in \mathbb{Z}$ for all $k' \in \mathbb{Z}^{K - 1}$ iff $q_2, \dots, q_K \in \mathbb{Z}$, which forces $q_1 = -\sum_{i=2}^K q_i \in \mathbb{Z}$. For fixed $h^0$, apply Poisson summation on $\Gamma$ to the Schwartz function $f(x) := \exp(-2\pi^2 (x + v, M_\delta^{-1}(x + v)) + 2\pi i (\xi_0, x))$ on $\mathbb{R}^K_0$. Substituting $y = 2\pi(x + v)$, its Fourier transform at $q \in \mathbb{Z}^K_0$ is
$$
\int_{\mathbb{R}^K_0} f(x) e^{-2\pi i (q, x)}\, dx = \frac{\sqrt{\det M_\delta}}{(2\pi)^{(K - 1)/2}} \exp\!\left(-\frac{1}{2}(q - \xi_0, M_\delta(q - \xi_0)) + 2\pi i (q - \xi_0, v)\right).
$$
Re-indexing via $n := q + \ell \delta^{(1)}$ (so $\sum_i n_i = \ell$ and $q - \xi_0 = n - \xi$), we obtain with $C_{K, \delta} := \frac{\sqrt{\det M_\delta}}{\mathrm{covol}(\Gamma)(2\pi)^{(K - 1)/2}} > 0$:
$$
\sum_{k' \in \mathbb{Z}^{K - 1}} e^{-\frac{1}{2} q_\delta(h) + 2\pi i (h, s)} = C_{K, \delta} \sum_{\substack{n \in \mathbb{Z}^K \\ \sum_i n_i = \ell}} e^{-\frac{1}{2}(n - \xi, M_\delta(n - \xi))} \prod_{i = 1}^K e^{2\pi i (h_i^0, s_i^{\mathrm{ext}} + \tau_i(n - \xi))}.
$$
Since $\sum_n e^{-\frac{1}{2}\|n - \xi\|_2^2} < \infty$ uniformly in $h^0$, Fubini's theorem lets us take the expectation over $h^0 \sim \bigotimes_{i=1}^K \mu_{B^{(i)}, \beta}^{\mathrm{free}}$ term by term. Dividing by the same identity at $s = 0$ ($\ell = 0$, $\xi = 0$) cancels $C_{K, \delta}$ and the product of interior partition functions, proving (40). $\square$

### 4.2. Uniform fractional mean

**Theorem 4.2 (Uniform fractional mean).**
*Suppose $\sigma^2(\beta) > 0$. Then for every $l \in \mathbb{Z} \setminus \{0\}$ and every sequence of zero-sum profiles $t_m \in \mathbb{R}^{B_m}$ with $\sup_m \mathrm{Var}_{\mu_{B_m, \beta}^{\mathrm{free}}}((h, t_m)) < \infty$,*
$$
\lim_{m \to \infty} w_{B_m}(l u_m + t_m) = 0.
\tag{41}
$$
*Consequently, if $Z_m = ((h, f_{m, 1}), \dots, (h, f_{m, d}))$ is a sequence of vectors of zero-sum linear observables on $B_m$ with $\sup_m \mathrm{Var}((h, f_{m, j})) < \infty$ converging in distribution to a random vector $Z$ in $\mathbb{R}^d$, then $((h, u_m) \bmod 1, Z_m) \Rightarrow (U, Z)$ on $(\mathbb{R}/\mathbb{Z}) \times \mathbb{R}^d$, where $U$ is uniform on $\mathbb{R}/\mathbb{Z}$ and independent of $Z$ (and the same holds along any subsequence $m_n \to \infty$).*

*Proof.* Write $\sigma^2 := \sigma^2(\beta) > 0$, $\rho_R := \rho_{B_m, +1}$, $\rho_L := \rho_{B_m, -1}$, $X := (h, \rho_R - \rho_L) = (h, A_{B_m}(x_1/m))$, and $Y := (h, \rho_R - u_m)$. Horizontal reflection $x_1 \mapsto m - 1 - x_1$ sends $X \mapsto -X$ and $(h, \rho_R - u_m) \mapsto (h, \rho_L - u_m)$, so $\mathbb{E}_{B_m}[X(h, \rho_R - u_m)] = -\mathbb{E}_{B_m}[X(h, \rho_L - u_m)]$, giving $\mathrm{Cov}_{B_m}(X, Y) = \frac{1}{2}\mathbb{E}_{B_m}[X^2] = \frac{1}{2} s_m(\beta) \to \frac{1}{2}\sigma^2$. Both $X$ and $Y$ admit flows of energy at most $1$ (for $Y$, by Lemma 2.5(3)), so Lemma 2.4 gives $\sup_{m \ge 2}(\mathbb{E}_{B_m}[X^4] + \mathbb{E}_{B_m}[Y^4]) < \infty$. By Theorem 3.2(1) and Lemma 2.6(a), $X \Rightarrow \mathcal{N}(0, \sigma^2)$ with convergence of all moments, so $\kappa_4(X) \to 0$. Pinning $B_m$ at $0$ and applying Lemma 2.2(d), we obtain $\mathrm{Var}(V_{XX}) = 2\kappa_4(X) \to 0$ and $\mathrm{Var}(V_{XY}) \le \sqrt{\mathrm{Var}(V_{XX})\, \mathrm{Var}(V_{YY})} \to 0$.

Suppose for contradiction that $w_{B_m}(l_0 u_m) \not\to 0$ for some $l_0 \in \mathbb{Z} \setminus \{0\}$. For each $q \in \mathbb{Z}$ and $(t, u) \in \mathbb{R}^2$, put
$$
F_{m, q}(t, u) := w_{B_m}\bigl(q u_m + t(\rho_R - \rho_L) + u(\rho_R - u_m)\bigr) = \mathbb{E}_{B_m}\bigl[e^{i\alpha_{q, t, u}(h)}\bigr] \in (0, 1],
$$
where $\alpha_{q, t, u}(h) := 2\pi(q(h, u_m) + t X + u Y)$. All partial derivatives of $F_{m, q}$ of order at most $3$ are bounded uniformly in $m$ and $(t, u) \in \mathbb{R}^2$ by $(2\pi)^3 \mathbb{E}_{B_m}[(1 + |X| + |Y|)^3] \le C_\beta$. By a diagonal Arzelà–Ascoli extraction, pass to a subsequence of $m \to \infty$ along which $F_{m, q} \to F_q$ in $C^2_{\mathrm{loc}}(\mathbb{R}^2)$ for every $q \in \mathbb{Z}$, with $F_{l_0}(0, 0) > 0$. Set $r_q := F_q(0, q) \in [0, 1]$; note $r_0 = 1$ and $r_{-q} = r_q$ (since $F_{m, -q}(0, -q) = w_{B_m}(-q\rho_R) = w_{B_m}(q\rho_R) = F_{m, q}(0, q)$).

Fix $q \in \mathbb{Z}$. Since $\mathrm{Var}_{B_m}(2\pi(t X + u Y)) \le C_\beta(t^2 + u^2)$, inequality (17) gives $|\sqrt{-\log F_{m, q}(t, u)} - \sqrt{-\log F_{m, q}(0, 0)}| \le C'_\beta(|t| + |u|)$. Thus if $F_q(0, 0) = 0$, then $F_q \equiv 0$ and $r_q = 0$. If instead $F_q(0, 0) > 0$, then $F_q(t, u) > 0$ for all $(t, u) \in \mathbb{R}^2$ (in particular $r_{l_0} > 0$). In the $x = 0$ replica coupling of Lemma 2.2(a) with $S = h_1 + h_2$, $D = h_1 - h_2$, and $\alpha := \alpha_{q, t, u}$, since $F_{m, q}$ is real-valued, we have $2\pi \mathbb{E}[X(h_1) e^{i\alpha(h_1)}] = -i \partial_t F_{m, q}$, $2\pi \mathbb{E}[X(h_2) e^{-i\alpha(h_2)}] = i \partial_t F_{m, q}$, and similarly for $Y$ and $\partial_u$, while $4\pi^2 \mathbb{E}[X(h_1) Y(h_1) e^{i\alpha(h_1)}] = -\partial_t \partial_u F_{m, q}$. Expanding $X(S) Y(S) = (X(h_1) + X(h_2))(Y(h_1) + Y(h_2))$ and using conditional independence of $S, D$ given $T$ yields
$$
F_{m, q}\, \partial_t \partial_u F_{m, q} - (\partial_t F_{m, q})(\partial_u F_{m, q}) = -2\pi^2 \mathbb{E}\bigl[X(S) Y(S) e^{i\alpha(D)}\bigr] = -2\pi^2 \mathbb{E}\bigl[V_{XY}\, \mathbb{E}[e^{i\alpha(D)} \mid T]\bigr].
$$
Since $|\mathbb{E}[e^{i\alpha(D)} \mid T]| \le 1$, $\mathbb{E}[e^{i\alpha(D)}] = F_{m, q}^2$, and $\mathbb{E}[|V_{XY} - 2\mathrm{Cov}_{B_m}(X, Y)|] \le \mathrm{Var}(V_{XY})^{1/2} \to 0$, passing to the limit along the subsequence and dividing by $F_q^2 > 0$ gives $\partial_t \partial_u \log F_q = -4\pi^2 (\frac{1}{2}\sigma^2) = -2\pi^2 \sigma^2$. Replacing $Y$ by $X$ gives $\partial_t^2 \log F_q = -4\pi^2 \sigma^2$. Horizontal reflection preserves $u_m$ and negates $X$, so $F_{m, q}(-t, 0) = F_{m, q}(t, 0)$ and hence $\partial_t \log F_q(0, 0) = 0$. Integrating in $u$ gives $\partial_t \log F_q(0, q) = -2\pi^2 \sigma^2 q$, and integrating in $t$ gives, for every $q \in \mathbb{Z}$ (including when $r_q = 0$) and every $t \in \mathbb{R}$,
$$
F_q(t, q) = r_q \exp\bigl(-2\pi^2 \sigma^2 t^2 - 2\pi^2 \sigma^2 q t\bigr).
\tag{42}
$$

Now apply Lemma 4.1 with $K = 2$ to $B := \{0, \dots, 2m - 1\} \times \{0, \dots, m - 1\} = B^{(1)} \sqcup B^{(2)}$, where $B^{(1)} = B_m$ and $B^{(2)} = B_m + (m, 0)$, single coarse edge $\{1, 2\}$, $F_{1, 2}(Q) := Q_1 = -Q_2$, and $\delta := 1$, so $(Q, M_1 Q) = (4\pi^2 + 2) Q_1^2 =: D_0 Q_1^2$. Choose $s \in \mathbb{R}^B$ with $s_i^{\mathrm{ext}} := \rho_{B^{(i)}, +1} - \rho_{B^{(i)}, -1}$ for $i = 1, 2$ (so $\xi_1 = \xi_2 = 0$, $\ell = 0$). For $n = (q, -q) \in \mathbb{Z}^2_0$, we have $w_{B^{(1)}}(s_1^{\mathrm{ext}} + \tau_1(n)) = w_{B_m}(q\rho_R + \rho_R - \rho_L) = F_{m, q}(1, q)$, and by horizontal reflection ($\rho_L \leftrightarrow \rho_R$) followed by $w_{B_m}(-v) = w_{B_m}(v)$,
$$
w_{B^{(2)}}(s_2^{\mathrm{ext}} + \tau_2(n)) = w_{B_m}(-q\rho_L + \rho_R - \rho_L) = w_{B_m}(-q\rho_R - (\rho_R - \rho_L)) = F_{m, q}(1, q).
$$
Similarly $w_{B^{(1)}}(\tau_1(n)) = w_{B^{(2)}}(\tau_2(n)) = F_{m, q}(0, q)$. Hence (40) gives
$$
w_B(s) \ge \left(1 - \frac{2}{\beta^2 m}\right)_+ \frac{\sum_{q \in \mathbb{Z}} e^{-D_0 q^2 / 2} F_{m, q}(1, q)^2}{\sum_{q \in \mathbb{Z}} e^{-D_0 q^2 / 2} F_{m, q}(0, q)^2}.
$$
On the left-hand side, $(h, s)$ differs from $(h, A_B(x_1/m))$ only on the $m$ seam edges, each of weight $1/m$ (flow energy $1/m \to 0$). By Theorem 3.2(1) on $B$ (admissible for $[0, 2] \times [0, 1]$ at mesh $m^{-1}$), $(h, A_B(x_1/m)) \Rightarrow \mathcal{N}(0, 2\sigma^2)$, and $|e^{2\pi i a} - e^{2\pi i b}| \le 2\pi |a - b|$ with Lemma 2.4 gives $w_B(s) \to e^{-4\pi^2 \sigma^2}$. On the right-hand side, since $0 \le F_{m, q} \le 1$, dominated convergence along the subsequence, (42), and pairing $q$ with $-q$ (using $r_{-q} = r_q$) yield
$$
e^{-4\pi^2 \sigma^2} \ge e^{-4\pi^2 \sigma^2}\, \frac{\sum_{q \in \mathbb{Z}} e^{-D_0 q^2 / 2} r_q^2 \cosh(4\pi^2 \sigma^2 q)}{\sum_{q \in \mathbb{Z}} e^{-D_0 q^2 / 2} r_q^2} > e^{-4\pi^2 \sigma^2},
$$
because $\cosh(4\pi^2 \sigma^2 q) \ge 1$ for all $q$, $r_0 = 1$, and $r_{l_0}^2 (\cosh(4\pi^2 \sigma^2 l_0) - 1) > 0$. This contradiction proves $w_{B_m}(l u_m) \to 0$ for every $l \in \mathbb{Z} \setminus \{0\}$.

For general zero-sum $t_m$ with $\mathrm{Var}_{B_m}((h, t_m)) \le C$, (17) gives $\sqrt{-\log w_{B_m}(l u_m)} \le \sqrt{-\log w_{B_m}(l u_m + t_m)} + \pi \sqrt{2C}$, forcing $w_{B_m}(l u_m + t_m) \to 0$ and proving (41). For the joint convergence, $(\mathbb{R}/\mathbb{Z})$ is compact and $(Z_m)$ is tight, so $((h, u_m) \bmod 1, Z_m)$ is tight on $(\mathbb{R}/\mathbb{Z}) \times \mathbb{R}^d$. For any subsequential limit $(\widetilde U, \widetilde Z)$, every $l \in \mathbb{Z}$, and every $\xi \in \mathbb{R}^d$, we have $\mathbb{E}[e^{2\pi i l \widetilde U + i \xi \cdot \widetilde Z}] = \mathbf{1}_{\{l = 0\}} \mathbb{E}[e^{i \xi \cdot Z}] = \mathbb{E}[e^{2\pi i l U + i \xi \cdot Z}]$ (by $Z_m \Rightarrow Z$ for $l = 0$, and by (41) with $t_m = (2\pi)^{-1}\sum_j \xi_j f_{m, j}$ for $l \ne 0$). For each $l \in \mathbb{Z}$, the finite complex Borel measure $\mu_l(A) := \mathbb{E}[e^{2\pi i l \widetilde U}\mathbf{1}_{\{\widetilde Z \in A\}}]$ on $\mathbb{R}^d$ has Fourier transform $\xi \mapsto \mathbf{1}_{\{l = 0\}}\mathbb{E}[e^{i\xi \cdot Z}]$; splitting into real and imaginary and then positive and negative parts, uniqueness of Fourier transforms of finite Borel measures on $\mathbb{R}^d$ gives $\mu_l(A) = \mathbf{1}_{\{l = 0\}}\mathbb{P}(Z \in A)$ for every Borel $A \subset \mathbb{R}^d$. Hence $\mathbb{E}[f(\widetilde U)\mathbf{1}_{\{\widetilde Z \in A\}}] = \mathbb{E}[f(U)]\,\mathbb{P}(Z \in A)$ for all trigonometric polynomials $f$, and by uniform approximation (Stone–Weierstrass) for all $f \in C(\mathbb{R}/\mathbb{Z})$, so $(\widetilde U, \widetilde Z) \stackrel{d}{=} (U, Z)$. The same argument applies along any subsequence $m_n \to \infty$. $\square$

### 4.3. The face-ratio bound and exact forbidden range

For $m \ge 2$, put $\bar\rho_{B_m} := \frac{1}{4}\sum_{\alpha \in \{\pm 1, \pm 2\}} \rho_{B_m, \alpha}$ and $z_m := w_{B_m}(\bar\rho_{B_m}) \in (0, 1]$.

**Lemma 4.3 (Coarse face-ratio lower bound).**
*Fix $\beta > 0$, and suppose that $\lim_{m \to \infty} w_{B_m}(l u_m) = 0$ for every $l \in \mathbb{Z} \setminus \{0\}$. Then there exists a constant $c_* = c_*(\beta) > 0$, independent of $G$, such that for every integer $G \ge 8$,*
$$
\liminf_{m \to \infty} \frac{z_{Gm}}{z_m} \ge c_*\, G^{2 - \pi \sigma^2(\beta)}.
\tag{43}
$$

*Proof.* First construct a uniform family of divergence-$\delta$ vector fields on $[0, 1]^2$. Fix a smooth radial cutoff $\chi \in C_c^\infty(\{|y| < 1/8\})$ with $\chi \equiv 1$ on $\{|y| \le 1/16\}$. For any $y_0 = (y_{0, 1}, y_{0, 2}) \in [1/4, 3/4]^2$, consider the four reflected points $y^{(1)}, \dots, y^{(4)} = (\pm y_{0, 1}, \pm y_{0, 2})$ in the torus $\mathbb{T}^2 := (\mathbb{R}/2\mathbb{Z})^2$. Each lies at torus distance at least $1/4$ from the lines $\{y_1 \in \mathbb{Z}\}$ and $\{y_2 \in \mathbb{Z}\}$, and their pairwise torus distances are at least $1/2$. On $\mathbb{T}^2 \setminus \{y^{(1)}, \dots, y^{(4)}\}$, define $\psi_0(y) := \sum_{a=1}^4 \chi(y - y^{(a)}) \frac{1}{2\pi}\log|y - y^{(a)}|$ (using the unique representative in $\{|z| < 1/8\}$). Its Laplacian $r(y) := \Delta \psi_0(y)$ extends smoothly by $0$ across the four points, is supported in $\bigcup_{a=1}^4 \{1/16 \le |y - y^{(a)}| \le 1/8\}$, is even in $y_1$ and in $y_2$, and satisfies $\|\Delta^2 r\|_\infty \le C$ with an absolute constant $C$ independent of $y_0$. By the divergence theorem on $\{|z| < 1/8\} \setminus \{|z| \le \varepsilon\}$ ($\varepsilon \in (0, 1/16)$), $\int \Delta(\chi(z)\frac{1}{2\pi}\log|z|)\, dz = -\int_{|z| = \varepsilon} \frac{1}{2\pi\varepsilon}\, ds = -1$, so $\int_{[-1, 1]^2} r(y)\, dy = -4$. Hence $\eta(y) := -r(y) - 1$ satisfies $\int_{[-1, 1]^2} \eta(y)\, dy = 0$.

Put $\hat\eta_k := \frac{1}{4}\int_{[-1, 1]^2} \eta(y) e^{-i\pi k \cdot y}\, dy$ for $k \in \mathbb{Z}^2$. Integrating by parts with $\Delta^2$ gives $|\hat\eta_k| \le \|\Delta^2 r\|_\infty / (\pi^4 |k|^4)$ for $k \ne 0$. Thus $w(y) := -\sum_{k \in \mathbb{Z}^2 \setminus \{0\}} \frac{\hat\eta_k}{\pi^2 |k|^2} e^{i\pi k \cdot y}$ defines a real $C^2(\mathbb{T}^2)$ function (since $\sum_{k \ne 0} |k|^{-4} < \infty$) with $\Delta w = \eta$ and $\|w\|_{C^2(\mathbb{T}^2)} \le C$ uniformly in $y_0$. Evenness of $\eta$ gives $\hat\eta_{(-k_1, k_2)} = \hat\eta_{(k_1, k_2)}$, so $w(-y_1, y_2) = w(y_1, y_2)$ and, by $2$-periodicity, $w(2 - y_1, y_2) = w(y_1, y_2)$; hence $\partial_1 w = 0$ on $y_1 \in \{0, 1\}$, and similarly $\partial_2 w = 0$ on $y_2 \in \{0, 1\}$. On $[0, 1]^2 \setminus \{y_0\}$, set
$$
v(y) := \nabla \psi_0(y) + \nabla w(y) + \frac{1}{2}\Bigl(y - \Bigl(\tfrac{1}{2}, \tfrac{1}{2}\Bigr)\Bigr).
$$
Then $\mathrm{div}\, v = r + \eta + 1 = 0$ on $[0, 1]^2 \setminus \{y_0\}$, and since $\psi_0 \equiv 0$ near $\partial [0, 1]^2$, the outward normal component satisfies $v \cdot \nu = \frac{1}{4}$ on the interior of each of the four sides of $\partial [0, 1]^2$. Moreover, $e(y) := v(y) - \frac{y - y_0}{2\pi |y - y_0|^2}$ extends to a $C^1$ field on $[0, 1]^2$ (on $\{|y - y_0| < 1/16\}$, $\chi(y - y_0) = 1$ cancels the singularity, and the other three terms vanish on $[0, 1]^2$) satisfying $|e(y)| \le C_0$ and $|\partial_a e_b(y)| \le C_0$ ($a, b \in \{1, 2\}$) on $[0, 1]^2$ for an absolute constant $C_0$ independent of $y_0$.

Now fix an integer $G \ge 8$. Partition $B_{Gm}$ into $K := G^2$ cells $B^{(i)} := B_m + (i_1 m, i_2 m)$ indexed by $i = (i_1, i_2) \in \{0, \dots, G - 1\}^2$, corresponding to unit squares $S_i := [i_1, i_1 + 1] \times [i_2, i_2 + 1] \subset [0, G]^2$ with centres $x_i := (i_1 + \frac{1}{2}, i_2 + \frac{1}{2})$. For $s := \bar\rho_{B_{Gm}}$ ($\ell = 1$), each face of $B_{Gm}$ splits into $G$ disjoint $m$-vertex faces, so $s_i^{\mathrm{ext}} = \sum_{\alpha \in \mathcal{A}_{\mathrm{ext}}(i)} \frac{1}{4G} \rho_{B^{(i)}, \alpha}$, where $\mathcal{A}_{\mathrm{ext}}(i) \subset \{\pm 1, \pm 2\}$ is the set of faces of $S_i$ lying in $\partial [0, G]^2$. Thus $\xi_i = |\mathcal{A}_{\mathrm{ext}}(i)| / (4G)$, $\sum_i \xi_i = 1$, and $\|\xi\|_2^2 \le 4G \cdot (2/(4G))^2 = 1/G \le 1$.

Let $\mathcal{I}_0 := \{i_0 \in \{0, \dots, G - 1\}^2 : G/4 \le i_{0, 1}, i_{0, 2} \le 3G/4 - 1\}$. The number of integers in $[G/4, 3G/4 - 1]$ is at least $G/2 - 2 \ge G/4$ (since $G \ge 8$), so $|\mathcal{I}_0| \ge G^2 / 16$. For each $i_0 \in \mathcal{I}_0$, we have $\xi_{i_0} = 0$ and $y_0 := x_{i_0} / G \in [1/4, 3/4]^2$. Set $V(x) := G^{-1} v(x/G) = \frac{x - x_{i_0}}{2\pi |x - x_{i_0}|^2} + E(x)$ on $[0, G]^2 \setminus \{x_{i_0}\}$, where $|E(x)| \le C_0 / G$ and $|\partial_a E_b(x)| \le C_0 / G^2$ ($a, b \in \{1, 2\}$). For each cell $i$ and $\alpha \in \{\pm 1, \pm 2\}$, let $H_{i, \alpha}^{(i_0)} := \int_{\partial_\alpha S_i} V \cdot \nu_{i, \alpha}\, ds$ (outward normal to $S_i$). By the divergence theorem (on $S_i$ for $i \ne i_0$, and on $S_{i_0} \setminus \{|x - x_{i_0}| \le \varepsilon\}$ with $\varepsilon \downarrow 0$ for $i = i_0$), $\sum_\alpha H_{i, \alpha}^{(i_0)} = \mathbf{1}_{\{i = i_0\}}$. On exterior faces $H_{i, \alpha}^{(i_0)} = \frac{1}{4G}$; on shared interior faces $H_{i, \alpha}^{(i_0)} = -H_{j, -\alpha}^{(i_0)}$. Hence the interior fluxes $F^{(i_0)}$ are antisymmetric and satisfy $\sum_{j \sim i} F_{i, j}^{(i_0)} = \mathbf{1}_{\{i = i_0\}} - \xi_i$. The vectors $\{\delta^{(i_0)} - \xi : i_0 \in \mathcal{I}_0\} \subset \mathbb{R}^{G^2}_0$ are linearly independent (evaluating any linear combination at $i_0 \in \mathcal{I}_0$ reads off its coefficient, since $\xi_{i_0} = 0$). Extend them to a basis of $\mathbb{R}^{G^2}_0$, assign any antisymmetric flow along a spanning tree of $\mathcal{G}$ to each remaining basis vector, and extend linearly to obtain a single linear map $F$ as in Lemma 4.1.

For each $i_0 \in \mathcal{I}_0$, $i \in \{0, \dots, G - 1\}^2$, and $j \in \{1, 2\}$, put $D_{i, j} := \frac{1}{2}(H_{i, +j}^{(i_0)} - H_{i, -j}^{(i_0)})$ and $S_{i, j} := H_{i, +j}^{(i_0)} + H_{i, -j}^{(i_0)}$. For $i = i_0$, $|x - x_{i_0}| \ge 1/2$ on $\partial S_{i_0}$, so $|D_{i_0, j}|, |S_{i_0, j}| \le C$. For $i \ne i_0$, put $d_i := |x_i - x_{i_0}| = |i - i_0| \in [1, \sqrt{2} G]$. Every $x \in S_i$ satisfies $|x - x_{i_0}| \ge \max(1/2, d_i - 1/\sqrt{2}) \ge d_i / 4$, so $|\nabla V(x)| \le C(d_i^{-2} + G^{-2})$ on $S_i$. Since $D_{i, 1} = \frac{1}{2}\int_{i_2}^{i_2 + 1}(V_1(i_1 + 1, u) + V_1(i_1, u))\, du$ and $S_{i, 1} = \int_{i_2}^{i_2 + 1}(V_1(i_1 + 1, u) - V_1(i_1, u))\, du$ (and similarly for $j = 2$), the mean value theorem gives $|S_{i, j}| \le C(d_i^{-2} + G^{-2})$ and $|D_{i, j} - V_j(x_i)| \le C(d_i^{-2} + G^{-2})$. Hence $|D_{i, j} - \frac{(x_i - x_{i_0})_j}{2\pi d_i^2}| \le C(d_i^{-2} + G^{-1})$, so
$$
D_{i, 1}^2 + D_{i, 2}^2 \le \frac{1}{4\pi^2 d_i^2} + C\bigl(d_i^{-3} + G^{-1} d_i^{-1} + d_i^{-4} + G^{-2}\bigr).
$$
For $k \in \mathbb{Z}^2$ with $|k| \ge 2$ and $x \in k + [-1/2, 1/2]^2$, we have $|x| \ge |k| - 1/\sqrt{2} > 1$ and $||k|^{-2} - |x|^{-2}| \le C |k|^{-3}$, so $\sum_{2 \le |k| \le \sqrt{2} G} |k|^{-2} \le \int_{1 \le |x| \le 2G} |x|^{-2}\, dx + C = 2\pi \log G + C$. Also $\sum_{1 \le |k| \le \sqrt{2} G} |k|^{-1} \le C G$ and $\sum_{k \ne 0} |k|^{-3} < \infty$. Thus, for an absolute constant $C_1 > 0$ independent of $G$ and $i_0 \in \mathcal{I}_0$,
$$
\sum_{i, j} D_{i, j}^2 \le \frac{1}{2\pi} \log G + C_1, \qquad \sum_{i, j} S_{i, j}^2 \le C_1.
\tag{44}
$$

Choose $\delta = \delta_G > 0$ small enough that $4\pi^2 \delta_G \sum_{e \in \mathcal{E}} F_{i, j}(\delta^{(i_0)} - \xi)^2 \le 1$ for all $i_0 \in \mathcal{I}_0$. Then $(\delta^{(i_0)} - \xi, M_{\delta_G}(\delta^{(i_0)} - \xi)) \le 1 + 1 + \|\xi\|_2^2 \le 3$. Apply Lemma 4.1 with $s = \bar\rho_{B_{Gm}}$ and $\delta = \delta_G$. In the denominator of (40), for every $n \in \mathbb{Z}^{G^2}_0 \setminus \{0\}$ there is some $i$ with $n_i \ne 0$; since $\tau_i(n) - n_i u_{B^{(i)}}$ is a fixed linear combination of $\rho_{B^{(i)}, \alpha} - u_{B^{(i)}}$, its variance is bounded uniformly in $m$ by Lemmas 2.4 and 2.5(3), so (17) and the hypothesis $w_{B_m}(n_i u_m) \to 0$ give $w_{B^{(i)}}(\tau_i(n)) \to 0$ as $m \to \infty$. By dominated convergence (using $0 \le w_{B^{(i)}} \le 1$ and $\sum_n e^{-\frac{1}{2}\|n\|_2^2} < \infty$), the denominator tends to $1$ as $m \to \infty$.

In the numerator of (40), all terms are positive; retain only $n = \delta^{(i_0)}$ for $i_0 \in \mathcal{I}_0$. Fix $i_0 \in \mathcal{I}_0$ and put $n_i := \mathbf{1}_{\{i = i_0\}}$. Then $s_i^{\mathrm{ext}} + \tau_i(n - \xi) = \sum_\alpha H_{i, \alpha}^{(i_0)} \rho_{B^{(i)}, \alpha} = n_i \bar\rho_{B^{(i)}} + Y_i$, where (since $S_{i, 1} + S_{i, 2} = n_i$)
$$
Y_i = D_{i, 1}(\rho_{+1} - \rho_{-1}) + D_{i, 2}(\rho_{+2} - \rho_{-2}) + \frac{S_{i, 1} - S_{i, 2}}{4}(\rho_{+1} + \rho_{-1} - \rho_{+2} - \rho_{-2}),
$$
suppressing the subscript $B^{(i)}$ on $\rho_\alpha$. Under the two coordinate reflections of $B_m$, the three summands have parities $(\text{odd}, \text{even})$, $(\text{even}, \text{odd})$, and $(\text{even}, \text{even})$, so they are pairwise orthogonal in $L^2(\mu_{B_m, \beta}^{\mathrm{free}})$. By Lemmas 2.4 and 2.5(3), $\mathrm{Var}_{B_m}((h, \rho_\alpha - u_m)) \le 2/\beta^2$, so Minkowski gives $\mathrm{Var}_{B_m}((h, \rho_{+1} + \rho_{-1} - \rho_{+2} - \rho_{-2})) \le 32/\beta^2$. Thus
$$
\mathrm{Var}_{B_m}((h, Y_i)) \le s_m(\beta)(D_{i, 1}^2 + D_{i, 2}^2) + \frac{2}{\beta^2}(S_{i, 1} - S_{i, 2})^2 \le s_m(\beta)(D_{i, 1}^2 + D_{i, 2}^2) + \frac{4}{\beta^2}(S_{i, 1}^2 + S_{i, 2}^2).
$$
For $i \ne i_0$, $w_{B_m}(Y_i) \ge \exp(-2\pi^2 \mathrm{Var}_{B_m}((h, Y_i)))$ by Lemma 2.2(b) (since $\tau \mapsto w_{B_m}(\tau Y_i)$ is even, so its derivative at $0$ vanishes). For $i = i_0$, let $\mathcal{R}$ be the $90^\circ$ rotation of $B_m$; it preserves $\bar\rho_{B_m}$ and $w_{B_m}$ and cycles the four faces, so $\sum_{k=0}^3 \mathcal{R}^k Y_{i_0} = 0$ (as the four face coefficients of $Y_{i_0}$ sum to $0$). Hence $4 \left.\frac{d}{d\tau}\right|_{\tau=0} \log w_{B_m}(\bar\rho_{B_m} + \tau Y_{i_0}) = \left.\frac{d}{d\tau}\right|_{\tau=0} \log w_{B_m}(\bar\rho_{B_m} + \tau \sum_{k=0}^3 \mathcal{R}^k Y_{i_0}) = 0$, and Lemma 2.2(b) gives $w_{B_m}(\bar\rho_{B_m} + Y_{i_0}) \ge z_m \exp(-2\pi^2 \mathrm{Var}_{B_m}((h, Y_{i_0})))$. Multiplying over $i$, dividing by $z_m > 0$, summing over $i_0 \in \mathcal{I}_0$, letting $m \to \infty$ (so $1 - \frac{2|\mathcal{E}|}{\beta^2 m \delta_G} \to 1$ and $s_m(\beta) \to \sigma^2(\beta)$), and inserting (44) gives
$$
\liminf_{m \to \infty} \frac{z_{Gm}}{z_m} \ge \frac{G^2}{16}\, e^{-3/2} \exp\!\left(-2\pi^2 \sigma^2(\beta)\Bigl(\frac{1}{2\pi}\log G + C_1\Bigr) - \frac{8\pi^2 C_1}{\beta^2}\right) = c_*(\beta)\, G^{2 - \pi \sigma^2(\beta)},
$$
with $c_*(\beta) := \frac{1}{16}\exp(-\frac{3}{2} - 2\pi^2 C_1 \sigma^2(\beta) - 8\pi^2 C_1 / \beta^2) > 0$. $\square$

**Corollary 4.4 (Exact forbidden range).**
*For every $\beta > 0$, either $\sigma^2(\beta) = 0$ or $\sigma^2(\beta) \ge 2/\pi$.*

*Proof.* Suppose $0 < \sigma^2(\beta) < 2/\pi$. Then Theorem 4.2 supplies the hypothesis of Lemma 4.3, and $2 - \pi \sigma^2(\beta) > 0$. Pick an integer $G \ge 8$ such that $c_*(\beta) G^{2 - \pi \sigma^2(\beta)} \ge 2$. By (43), there exists $m_0 \ge 2$ such that $z_{Gm} \ge \frac{3}{2} z_m$ for all $m \ge m_0$. By induction, $z_{G^k m_0} \ge (3/2)^k z_{m_0}$ for all $k \ge 1$. Since $z_{m_0} > 0$, this contradicts $z_m \le 1$ for large $k$. $\square$

### 4.4. Localisation when $\sigma^2(\beta) = 0$

**Proposition 4.5 (Zero multiplier implies localisation).**
*If $\sigma^2(\beta) = 0$, then $v(\beta) = \sup_{R \ge 1} \mathrm{Var}_{\mu_{R, \beta}}[h_0] < \infty$.*

*Proof.* *Step 1: Arbitrarily large scales with concentrated fractional mean.* We cannot have $w_{B_m}(j u_m) \to 0$ for all $j \in \mathbb{Z} \setminus \{0\}$, as otherwise Lemma 4.3 at $\sigma^2(\beta) = 0$ would yield the same contradiction as in Corollary 4.4. By a diagonal extraction, there exist a subsequence $(m_a)_{a \ge 1}$ with $m_a \to \infty$ and numbers $r_j = r_{-j} \in [0, 1]$ ($j \in \mathbb{Z}$) with $r_0 = 1$ and $r_l > 0$ for some integer $l \ge 1$ such that $w_{B_{m_a}}(j u_{m_a}) \to r_j$ for every $j \in \mathbb{Z}$.

Fix an integer $G \ge 2$, a spanning-tree linear flow map $F$ on the $G \times G$ grid, and $\delta > 0$. Apply Lemma 4.1 to $B_{Gm}$ with $s := l u_{Gm}$ (so $s_i^{\mathrm{ext}} = \frac{l}{G^2} u_{B^{(i)}}$, $\xi_i = l / G^2$, $\ell = l$). For each fixed $n \in \mathbb{Z}^{G^2}$ with $\sum_i n_i = l$, the profile $s_i^{\mathrm{ext}} + \tau_i(n - \xi) - n_i u_{B^{(i)}}$ is a fixed linear combination of $\rho_{B^{(i)}, \alpha} - u_{B^{(i)}}$, so its variance tends to $0$ as $m \to \infty$ by Corollary 3.3(b). Using $|e^{2\pi i x} - e^{2\pi i y}| \le 2\pi |x - y|$ and Cauchy–Schwarz, $w_{B^{(i)}}(s_i^{\mathrm{ext}} + \tau_i(n - \xi)) \to r_{n_i}$ along $m = m_a$, and similarly $w_{B^{(i)}}(\tau_i(n)) \to r_{n_i}$ for $n \in \mathbb{Z}^{G^2}_0$. Letting $a \to \infty$ in (40) by dominated convergence, and then letting $\delta \downarrow 0$ by dominated convergence (using $(Q, M_\delta Q) \ge \|Q\|_2^2$), we obtain, since $\sum_i (n_i - l/G^2)^2 = \sum_i n_i^2 - l^2 / G^2$,
$$
\liminf_{a \to \infty} w_{B_{G m_a}}(l u_{G m_a}) \ge e^{l^2 / (2 G^2)}\, \frac{p^{* G^2}(l)}{p^{* G^2}(0)}, \qquad p(j) := \frac{r_j e^{-j^2 / 2}}{\sum_{k \in \mathbb{Z}} r_k e^{-k^2 / 2}}.
$$
Let $d \ge 1$ be the greatest common divisor of $\{j \in \mathbb{Z} : p(j) > 0\}$, so $d \mid l$, and set $q(k) := p(dk)$ ($k \in \mathbb{Z}$). Then $q$ is an even probability mass function on $\mathbb{Z}$ with $q(0) > 0$, $\gcd(\mathrm{supp}\, q) = 1$, finite moments of all orders, and variance $v_q := \sum_k k^2 q(k) > 0$ (since $q(l/d) > 0$). Its characteristic function $\psi(t) := \sum_{k \in \mathbb{Z}} q(k)\cos(kt)$ satisfies $\psi(t) \ge 2q(0) - 1 > -1$ and, if $\psi(t) = 1$ for $t \in [-\pi, \pi]$, then $kt/(2\pi) \in \mathbb{Z}$ for all $k \in \mathrm{supp}\, q$, forcing $t/(2\pi) \in \mathbb{Z}$ (since $1$ is a finite integer linear combination of elements of $\mathrm{supp}\, q$) and hence $t = 0$. Since $\psi(t) = 1 - \frac{1}{2} v_q t^2 + O(t^4)$ near $0$, choose $\varepsilon \in (0, \pi)$ with $0 \le \psi(t) \le e^{-v_q t^2 / 4}$ on $[-\varepsilon, \varepsilon]$, and put $\rho := \max_{\varepsilon \le |t| \le \pi} |\psi(t)| < 1$. For any $k \in \mathbb{Z}$, Fourier inversion and dominated convergence give
$$
\sqrt{N}\, q^{*N}(k) = \frac{1}{2\pi}\int_{-\varepsilon\sqrt{N}}^{\varepsilon\sqrt{N}} \psi(u/\sqrt{N})^N \cos(ku/\sqrt{N})\, du + O(\sqrt{N}\rho^N) \xrightarrow{N \to \infty} \frac{1}{\sqrt{2\pi v_q}}.
$$
Thus $p^{* G^2}(l) / p^{* G^2}(0) = q^{* G^2}(l/d) / q^{* G^2}(0) \to 1$ as $G \to \infty$. Choosing $G$ arbitrarily large and then $a$ sufficiently large yields a sequence $m'_k \to \infty$ with $w_{B_{m'_k}}(l u_{m'_k}) \to 1$.

*Step 2: Coarse bad-cell bound.* Set $d_0 := 1/10$ and fix $\epsilon_0, \epsilon_1 > 0$ so small that $\eta := 5 \max(\epsilon_0^{1/5}, \epsilon_1^{1/10}) \le 6^{-4}$. For $\tau > 0$, recall $g_\tau(u) = \sum_{k \in \mathbb{Z}} e^{-2\pi^2 \tau^2 k^2}\cos(2\pi k u)$ from Lemma 2.3(b); we have $g_\tau(u) \le 1 + 2\int_0^\infty e^{-2\pi^2 \tau^2 x^2}\, dx = 1 + (\sqrt{2\pi}\tau)^{-1} \le 1 + \tau^{-1}$. For $Z \sim \mathcal{N}(0, \tau^2)$, choose $\tau > 0$ small enough that $\mathbb{P}(|Z| \le d_0/2) \ge 1/2$ and $4(1 + \tau^{-1}) e^{-d_0^2 / (32\tau^2)} \le \epsilon_0 / 2$. Also choose $T > 0$ large enough that $2 e^{-T d_0 / l + 1} \le \epsilon_1$. Now fix a single sufficiently large $m = m'_k \ge 2$ such that:
1. $2(1 + \tau^{-1}) \frac{1 - w_{B_m}(l u_m)}{1 - \cos(\pi d_0 / 2)} \le \epsilon_0 / 2$;
2. on the $2m \times m$ rectangle $B_{2m, m} := \{0, \dots, 2m - 1\} \times \{0, \dots, m - 1\}$ (and by rotation on $m \times 2m$), writing $\bar h_1, \bar h_2$ for the averages on its two $m \times m$ halves, $\mathbb{E}_{\mu_{B_{2m, m}, \beta}^{\mathrm{free}}}[e^{T(\bar h_1 - \bar h_2)}] \le e$ (possible by Theorem 3.2(2) at $\sigma^2(\beta) = 0$).

Given any $R \ge 1$, pick an integer $L \ge 3$ with $(L - 2)m > R$. For $i = (i_1, i_2) \in \Lambda_L := \{-L, \dots, L\}^2$, let $C_i := B_m + (i_1 m, i_2 m)$ (so $0 \in C_0$), and put $\widetilde B := \bigsqcup_{i \in \Lambda_L} C_i$ and $\partial_{\mathrm{bd}} := \bigsqcup_{\|i\|_\infty \in \{L - 1, L\}} C_i$. Then $Q_R \subset \widetilde B \setminus \partial_{\mathrm{bd}}$ (indeed, every $x \in Q_R$ has $|x_j| < R < (L - 2)m$, so $x \in C_i$ with $\|i\|_\infty \le L - 2$). Let $\tilde\mu$ be the SOS law on $\widetilde B$ with $h_x = 0$ for all $x \in \partial_{\mathrm{bd}}$; it equals $\mu_{\widetilde B, \beta}^{\mathrm{free}}$ (pinned at a root $o_1 \in \partial_{\mathrm{bd}}$) tilted by $K_0(h) := \prod_{x \in \partial_{\mathrm{bd}}} K_{\delta_x, 0}(h)$. Since $\mu_{R, \beta}$ is obtained from $\tilde\mu$ by pinning $(\widetilde B \setminus \partial_{\mathrm{bd}}) \setminus Q_R$ to $0$, (19) gives $\mathrm{Var}_{\mu_{R, \beta}}[h_0] \le \mathrm{Var}_{\tilde\mu}[h_0] = \mathbb{E}_{\tilde\mu}[h_0^2]$.

Write $\bar h_i := m^{-2}\sum_{x \in C_i} h_x$. For any nonempty $J \subset \Lambda_L$, let $(Z_i)_{i \in J}$ be i.i.d. $\mathcal{N}(0, \tau^2)$ independent of $h$, and set $A := \{y \in [-1/2, 1/2] : |y| \ge d_0 / 2\}$. The joint density of $(l\bar h_i + Z_i \bmod 1)_{i \in J}$ on $[-1/2, 1/2]^J$ under $\tilde\mu$ is $p_{\tilde\mu}(y) := \mathbb{E}_{\tilde\mu}[\prod_{i \in J} g_\tau(y_i - l\bar h_i)]$, and on a single free cell $C_i$ it is $p_1(y_i) := \mathbb{E}_{B_m}[g_\tau(y_i - l\bar h)]$. Note $p_{\tilde\mu}(0) \le (1 + \tau^{-1})^{|J|}$, while $p_1(0) = \sum_{k \in \mathbb{Z}} e^{-2\pi^2 \tau^2 k^2} w_{B_m}(k l u_m) \ge 1$ (since $w_{B_m} > 0$). Also,
$$
\int_A p_1(y)\, dy \le \mathbb{P}(|Z| \ge d_0 / 4) + \mathbb{P}_{B_m}\bigl(\mathrm{dist}(l\bar h, \mathbb{Z}) \ge d_0 / 4\bigr) \le 2 e^{-d_0^2 / (32\tau^2)} + \frac{1 - w_{B_m}(l u_m)}{1 - \cos(\pi d_0 / 2)},
$$
using $1 - \cos(2\pi x) \ge 1 - \cos(\pi d_0 / 2)$ when $\mathrm{dist}(x, \mathbb{Z}) \ge d_0 / 4$. Applying Lemma 2.3(b) (with $E_0 = \bigsqcup_{i \in \Lambda_L} E_{\mathrm{int}}(C_i)$ and $o_1 \in C_{(L, L)} \subset \partial_{\mathrm{bd}}$) and integrating over $A^J$ yields
$$
2^{-|J|}\, \tilde\mu\bigl(\mathrm{dist}(l\bar h_i, \mathbb{Z}) \ge d_0 \;\forall i \in J\bigr) \le \int_{A^J} p_{\tilde\mu}(y)\, dy \le (1 + \tau^{-1})^{|J|} \left(\int_A p_1(y)\, dy\right)^{|J|},
$$
so $\tilde\mu(\mathrm{dist}(l\bar h_i, \mathbb{Z}) \ge d_0 \;\forall i \in J) \le \epsilon_0^{|J|}$ by our choice of $\tau$ and $m$.

Next, for any $q$ pairwise disjoint pairs of $\ell_1$-adjacent cells $\{i_r, i'_r\} \subset \Lambda_L$ ($1 \le r \le q$), apply Lemma 2.3(a) with $E_0$ consisting of the interior edges of the $q$ disjoint pair rectangles $C_{i_r} \cup C_{i'_r}$ (taking $o_1 \in \partial_{\mathrm{bd}}$ as the root of whichever component contains it). For every sign choice $\sigma \in \{-1, 1\}^q$, $\mathbb{E}_{\tilde\mu}[\exp(T \sum_{r=1}^q \sigma_r (\bar h_{i_r} - \bar h_{i'_r}))] \le e^q$ (using symmetry $\bar h_1 - \bar h_2 \stackrel{d}{=} \bar h_2 - \bar h_1$). Summing Markov's inequality over the $2^q$ sign choices gives $\tilde\mu(|\bar h_{i_r} - \bar h_{i'_r}| > d_0 / l \;\forall r) \le (2 e^{-T d_0 / l + 1})^q \le \epsilon_1^q$.

Call $i \in \Lambda_L$ *good* if $\mathrm{dist}(l\bar h_i, \mathbb{Z}) < d_0$ and $|\bar h_i - \bar h_{i'}| \le d_0 / l$ for every $i' \in \Lambda_L$ with $i' \sim i$; otherwise call $i$ *bad*. For any nonempty $S \subset \Lambda_L$ of size $k$, if every $i \in S$ is bad, choose a map $\chi : S \to \{0, +e_1, -e_1, +e_2, -e_2\}$ recording a violated condition at each $i$. Some value occurs on a subset $S' \subset S$ of size at least $k/5$. If it is $0$, the event has probability at most $\epsilon_0^{k/5}$; if it is $e \in \{\pm e_1, \pm e_2\}$, splitting $S'$ by the parity of $i \cdot e$ yields a subset $S'' \subset S'$ of size at least $k/10$ whose pairs $\{i, i + e\}$ are pairwise disjoint (if $\{i, i + e\} \cap \{j, j + e\} \ne \emptyset$ with $i \ne j$, then $j = i \pm e$ has opposite parity), giving probability at most $\epsilon_1^{k/10}$. A union bound over the $5^k$ maps $\chi$ yields $\tilde\mu(\text{every } i \in S \text{ is bad}) \le \eta^k$.

*Step 3: Peierls contour and uniform variance bound.* Every cell $i$ with $\|i\|_\infty = L$ has $\bar h_i = 0$ and all its $\Lambda_L$-neighbours in $\partial_{\mathrm{bd}}$ (also with average $0$), so it is deterministically good. Let $\mathcal{C}_{\mathrm{ext}}$ be the $\ell_1$-connected component of good cells in $\Lambda_L$ containing $\{\|i\|_\infty = L\}$. For each good cell $i$, let $n_i \in \mathbb{Z}$ be the unique integer with $|l\bar h_i - n_i| < d_0$. If $i \sim i'$ are both good, then $|n_i - n_{i'}| < 3 d_0 = 3/10 < 1$, so $n_i = n_{i'}$. By induction from $\{\|i\|_\infty = L\}$, every $i \in \mathcal{C}_{\mathrm{ext}}$ has $n_i = 0$, hence $|\bar h_i| < d_0 / l < 1$.

Set $D_* := \min\{\|i\|_\infty : i \in \mathcal{C}_{\mathrm{ext}}\} \in \{0, \dots, L\}$. Suppose $D_* \ge t$ for an integer $t \ge 1$. Let $U$ be the $\ell_1$-connected component of $0$ in $\Lambda_L \setminus \mathcal{C}_{\mathrm{ext}}$; then $\{-t + 1, \dots, t - 1\}^2 \subset U \subset \{-L + 1, \dots, L - 1\}^2$. Every $u \in U$ having an $\ell_1$-neighbour $v \notin U$ satisfies $v \in \mathcal{C}_{\mathrm{ext}}$ (as $U$ is a full component of $\Lambda_L \setminus \mathcal{C}_{\mathrm{ext}}$) and is therefore bad. Let $U^c_{\mathrm{ext}}$ be the $\ell_1$-connected component of $\infty$ in $\mathbb{Z}^2 \setminus U$, and put $W := \mathbb{Z}^2 \setminus U^c_{\mathrm{ext}} \subset \{-L + 1, \dots, L - 1\}^2$. Then $W$ is finite and $\ell_1$-connected (any $\ell_1$-component of $W \setminus U$ is finite, so it has an $\ell_1$-neighbour in $U$), and every $u \in W$ with an $\ell_1$-neighbour $v \in W^c$ lies in $U$ (else $u \in U^c_{\mathrm{ext}}$) and is hence bad.

Consider $K_W := \bigcup_{w \in W} (w + [-3/4, 3/4]^2) \subset \mathbb{R}^2$. Inside each unit square $P = [a, a + 1] \times [b, b + 1]$ ($a, b \in \mathbb{Z}$), $\partial K_W \cap P$ depends only on $W \cap \{a, a + 1\} \times \{b, b + 1\}$: it is empty for $0$ or $4$ corners in $W$, a single L-shaped arc for $1$ or $3$ corners, a single straight segment for $2$ adjacent corners, and two disjoint L-shaped arcs (at $(a + 3/4, b + 1/4)$ and $(a + 1/4, b + 3/4)$, or the reflected pair) for $2$ diagonally opposite corners. Each side of $P$ meets $\partial K_W$ in a single point if and only if its two endpoints separate $W$ from $W^c$, corresponding bijectively to the directed dual edge of $(\mathbb{Z} + \frac{1}{2})^2$ crossing that side with $W$ on its left and $W^c$ on its right; each arc of $\partial K_W \cap P$ connects two distinct sides of $P$. Hence $\partial K_W$ is a finite disjoint union of simple closed rectilinear polygons, each tracing a closed non-backtracking walk of distinct directed dual edges. Let $s := \max\{a \in \mathbb{Z} : (a, 0) \in W\} \ge t - 1 \ge 0$. Since no square $(a, b) + [-3/4, 3/4]^2$ with $b \ne 0$ meets $\{y = 0\}$, $(s + 3/4, 0)$ is the rightmost point of $K_W$ on $\{y = 0\}$. Let $\gamma_*$ be the component of $\partial K_W$ through $(s + 3/4, 0)$. The ray $(s + 3/4, \infty) \times \{0\}$ misses $K_W$, so $(s + 3/4 + \varepsilon, 0)$ lies in the unbounded component of $\mathbb{R}^2 \setminus \gamma_*$ and $(s + 3/4 - \varepsilon, 0) \in \mathrm{int}(K_W)$ lies in the bounded component (for small $\varepsilon > 0$). Since $\mathrm{int}(K_W)$ is connected (as $W$ is $\ell_1$-connected) and disjoint from $\gamma_*$, all of $W \supset \{-t + 1, \dots, t - 1\}^2$ lies in the bounded component of $\mathbb{R}^2 \setminus \gamma_*$. Therefore $\gamma_*$ also meets $(-\infty, -(t - 1) - 3/4] \times \{0\}$, $\{0\} \times [t - 1 + 3/4, \infty)$, and $\{0\} \times (-\infty, -(t - 1) - 3/4]$. The corresponding closed non-backtracking directed dual walk $\gamma$ starts with $(s + \frac{1}{2}, -\frac{1}{2}) \to (s + \frac{1}{2}, \frac{1}{2})$, has $x$-span at least $s + t \ge 2t - 1$ and $y$-span at least $2t - 1$, and thus has length $\ell \ge 2(s + t) + 2(2t - 1) \ge 4t$ with $0 \le s < \ell / 2$. Its set $S(\gamma)$ of left-side vertices lies in $\Lambda_L$, consists entirely of bad cells, and satisfies $|S(\gamma)| \ge \ell / 4$ (each vertex has at most $4$ incident directed dual edges with it on the left, and no directed edge repeats). For each $\ell \ge 4t$, there are at most $\ell \cdot 3^{\ell - 1}$ such walks (at most $\ell$ choices of $s \in [0, \ell/2)$, and $3$ non-backtracking choices per remaining step). Since $3 \eta^{1/4} \le 1/2$,
$$
\tilde\mu(D_* \ge t) \le \sum_{\ell = 4t}^\infty \ell\, 3^{\ell - 1} \eta^{\ell / 4} \le \sum_{\ell = 4t}^\infty \ell\, 2^{-\ell} \le 4\, 2^{-2t} \qquad (t \ge 1),
$$
since $\ell 2^{-\ell/2} \le 1$ for all $\ell \ge 4$ (it equals $1$ at $\ell = 4$, and $(\ell + 1)/\ell \le 5/4 < \sqrt{2}$) and $\sum_{\ell = 4t}^\infty 2^{-\ell/2} = 2^{-2t}/(1 - 2^{-1/2}) < 4 \cdot 2^{-2t}$.

Finally, on $\{D_* = t\}$ ($0 \le t \le L$), some $i \in \mathcal{C}_{\mathrm{ext}}$ has $\|i\|_\infty = t$ and $|\bar h_i| < 1$, so $|h_0| \le 1 + M_t$ where $M_t := \max_{\|i\|_\infty = t} |h_0 - \bar h_i|$. For each $i$ with $\|i\|_\infty = t$ and each $x \in C_i$, $\|x\|_1 \le 2(t + 1)m$, so averaging the unit flows along shortest paths in $\widetilde B$ from $x$ to $0$ produces a flow for $\delta_0 - m^{-2}\mathbf{1}_{C_i}$ of energy at most $2(t + 1)m$ (by convexity of $w \mapsto \sum_e w_e^2$). By Lemma 2.4, $\mathbb{E}_{\tilde\mu}[|h_0 - \bar h_i|^4] \le C_\beta (t + 1)^2 m^2$. Since $|\{i : \|i\|_\infty = t\}| \le 8t + 1$, $\mathbb{E}_{\tilde\mu}[(1 + M_t)^4] \le C_{\beta, m} (t + 1)^3$. By Cauchy–Schwarz,
$$
\mathrm{Var}_{\mu_{R, \beta}}[h_0] \le \sum_{t = 0}^L \mathbb{E}_{\tilde\mu}\bigl[(1 + M_t)^2 \mathbf{1}_{\{D_* = t\}}\bigr] \le C_{\beta, m}^{1/2} \left(1 + \sum_{t = 1}^\infty 2 (t + 1)^{3/2}\, 2^{-t}\right) < \infty,
$$
uniformly in $R \ge 1$. $\square$

---

## 5. Discrete Bond Exploration and Vanishing Reach

Throughout this section, fix $\beta > 0$ with $\sigma^2 := \sigma^2(\beta) > 0$, and fix $r_0 \in (0, 1)$. Choose radii $r_0 < r_1 < r_2 < r_3 < r_4 < 1$ with $r_2, r_3 \in 2^{-j_0}\mathbb{Z}$ for some integer $j_0 \ge 2$, and set
$$
\gamma_0 := \frac{1}{4}\min(r_1 - r_0,\, r_2 - r_1,\, r_3 - r_2,\, r_4 - r_3,\, 1 - r_4) \in (0, 1/20).
$$
Put $F := [-2, 2]^2$ (so $|F| = 16$) and $K := [-r_3, r_3]^2 \setminus (-r_2, r_2)^2$ (so $|K| = 4(r_3^2 - r_2^2) > 0$). For each integer $n \ge 1$, set $F_n := \{-2n, \dots, 2n\}^2$ (a translate of $B_{4n + 1}$, with $|F_n| = (4n + 1)^2$) and $u_n := |F_n|^{-1}\mathbf{1}_{F_n}$, and write $S := (h, u_n)$. Note $Q_n \subset F_n$ and $S_0 := F_n \setminus Q_n$ contains every vertex of $\mathbb{Z}^2 \setminus Q_n$ adjacent to $Q_n$.

Throughout, $\ell$ ranges over dyadic numbers $\ell = 2^{-j}$ with $j \ge j_0$ (so $\ell \le 1/4$), and $\ell \downarrow 0$ means $j \to \infty$. Let $\mathcal{P}_\ell$ be the exact tiling of $K$ into $|K|/\ell^2$ congruent closed squares $d = [a_1, a_1 + \ell] \times [a_2, a_2 + \ell]$ with $a_1, a_2 \in \ell\mathbb{Z}$ (each of area $|d| = \ell^2$). For each $d \in \mathcal{P}_\ell$, define the discrete cell $d_n := F_n \cap (n[a_1, a_1 + \ell) \times n[a_2, a_2 + \ell))$. These sets are pairwise disjoint, and for $n \ge 10/\ell$ each side of $d_n$ has length $\lceil n(a_i + \ell)\rceil - \lceil n a_i \rceil \in (\ell n - 1, \ell n + 1)$, so $\frac{1}{2}\ell^2 n^2 \le |d_n| \le 2\ell^2 n^2$. Put $\rho_{d, n} := |d_n|^{-1}\mathbf{1}_{d_n}$ and $h_d := (h, \rho_{d, n})$. For $\lambda > 0$, define the band weight
$$
W_{\ell, \lambda}(h) := \exp\!\left(-\frac{\lambda}{2} \sum_{d \in \mathcal{P}_\ell} |d|\, h_d^2\right).
\tag{45}
$$
Define the $\sigma$-finite unpinned measure $\mathbb{P}_n$ on $\mathbb{Z}^{F_n}$ by
$$
\mathbb{P}_n(\{h\}) := \frac{1}{Z_{F_n, \beta}^{\mathrm{free}}} \exp\Bigl(-\beta \sum_{e \in E_{\mathrm{int}}(F_n)} |\nabla_e h|\Bigr), \qquad
Z_{F_n, \beta}^{\mathrm{free}} := \sum_{\substack{h^0 \in \mathbb{Z}^{F_n} \\ h^0_0 = 0}} \exp\Bigl(-\beta \sum_{e \in E_{\mathrm{int}}(F_n)} |\nabla_e h^0|\Bigr),
$$
so that $\mathbb{P}_n(\Phi) = \mathbb{E}_{\mu_{F_n, \beta}^{\mathrm{free}}}[\sum_{m \in \mathbb{Z}} \Phi(h^0 + m\mathbf{1}_{F_n})]$ for every nonnegative $\Phi$. On $L = \mathbb{Z}^{F_n}$, the weight $h \mapsto \exp(-\beta \sum_{e \in E_{\mathrm{int}}(F_n)} |\nabla_e h|) W_{\ell, \lambda}(h)$ belongs to $\mathcal{L}$ (if all gradients vanish then $h$ is constant on the connected graph $F_n$, and $h_d = 0$ forces $h = 0$). Hence $\mathbb{P}_n(W_{\ell, \lambda}) \in (0, \infty)$, and setting $\widehat W := W_{\ell, \lambda} / \mathbb{P}_n(W_{\ell, \lambda})$, the probability measure $\mathbb{P}_{n, W} := \widehat W \mathbb{P}_n$ satisfies all of Lemma 2.2. Write $\mathbb{E}_{n, W}$ for expectation under $\mathbb{P}_{n, W}$.

### 5.1. Band density and continuum forms

On $H^1(F)$, define for $\lambda > 0$ and $\ell = 2^{-j}$ ($j \ge j_0$) the symmetric bilinear forms
$$
T_{\ell, \lambda}(v, w) := \frac{1}{\sigma^2}\int_F \nabla v \cdot \nabla w + \lambda \sum_{d \in \mathcal{P}_\ell} |d|\, v_d w_d, \qquad
T_\lambda(v, w) := \frac{1}{\sigma^2}\int_F \nabla v \cdot \nabla w + \lambda \int_K v w,
$$
where $v_d := |d|^{-1}\int_d v$. Write $\bar v_F := |F|^{-1}\int_F v$ and $\bar v_K := |K|^{-1}\int_K v$. By Jensen's inequality, $\sum_d |d| v_d^2 \ge |K| \bar v_K^2$. By Cauchy–Schwarz, $\bar v_F^2 \le 2\bar v_K^2 + 2(\bar v_K - \bar v_F)^2 \le 2\bar v_K^2 + 2|K|^{-1}\|v - \bar v_F\|_{L^2(F)}^2$. Combined with the Neumann Poincaré inequality $\|v - \bar v_F\|_{L^2(F)}^2 \le \frac{16}{\pi^2}\|\nabla v\|_{L^2(F)}^2$ on $F$ (from the cosine basis of Section 3), there is a constant $C_{\mathrm{coer}}(\sigma, \lambda, K) < \infty$, independent of $\ell$, such that $\|v\|_{H^1(F)}^2 \le C_{\mathrm{coer}}\, T_{\ell, \lambda}(v, v) \le C_{\mathrm{coer}}\, T_\lambda(v, v)$ for all $v \in H^1(F)$. By the Riesz representation theorem, for each $f \in L^2(F)$ there exist unique $T_{\ell, \lambda}^{-1} f, T_\lambda^{-1} f \in H^1(F)$ such that $T_{\ell, \lambda}(T_{\ell, \lambda}^{-1} f, v) = \int_F f v$ and $T_\lambda(T_\lambda^{-1} f, v) = \int_F f v$ for all $v \in H^1(F)$, and
$$
\langle f, T_{\ell, \lambda}^{-1} f \rangle_{L^2(F)} = \sup_{v \in H^1(F)} \left\{2\int_F f v - T_{\ell, \lambda}(v, v)\right\},
$$
and similarly for $T_\lambda^{-1}$.

**Lemma 5.1 (Band density, Gaussian limit, and form estimates).**
*There exists $\eta_0 = \eta_0(\beta, K) > 0$ (independent of $\lambda, \ell, n$) such that:*

*(a) For every fixed $\lambda > 0$ and $p \in [1, \infty)$,*
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \mathbb{P}_n\bigl(\widehat W^p e^{\eta_0 |S|}\bigr) < \infty.
\tag{46}
$$

*(b) Let $f^{(1)}, \dots, f^{(k)} \in L^2(F)$ (extended by $0$ outside $F$), and for each $i$ let $f_n^{(i)} \in \mathbb{R}^{F_n}$ satisfy $\sum_{x \in F_n} f_n^{(i)}(x) = \int_F f^{(i)} =: \alpha_i$ and $\tilde f_n^{(i)} \to f^{(i)}$ in $L^2(\mathbb{R}^2)$. At each fixed $\lambda > 0$ and $\ell$, as $n \to \infty$, all mixed moments of $((h, f_n^{(1)}), \dots, (h, f_n^{(k)}))$ under $\mathbb{P}_{n, W}$ converge to those of the centred Gaussian vector with covariance $\langle f^{(i)}, T_{\ell, \lambda}^{-1} f^{(j)} \rangle_{L^2(F)}$. In particular, if $g \in C_c^\infty((-r_0, r_0)^2)$ and $X_n := (h, A_{F_n} g(\cdot/n))$, then for every $\lambda > 0$ and every $\ell$,*
$$
\lim_{n \to \infty} \mathbb{E}_{n, W}[X_n^2] = \sigma^2 \int_D |\nabla g|^2, \qquad
\lim_{n \to \infty} \mathbb{E}_{n, W}[X_n^4] = 3\left(\sigma^2 \int_D |\nabla g|^2\right)^2.
\tag{47}
$$

*(c) For every $\lambda > 0$ and $f, f' \in L^2(F)$, $\lim_{\ell \downarrow 0} \langle f, T_{\ell, \lambda}^{-1} f' \rangle_{L^2(F)} = \langle f, T_\lambda^{-1} f' \rangle_{L^2(F)}$, and $\langle f, T_{\ell, \lambda}^{-1} f \rangle_{L^2(F)} \ge \langle f, T_\lambda^{-1} f \rangle_{L^2(F)}$, with both quantities nonincreasing in $\lambda$. If $f$ is supported in $(-r_2, r_2)^2$ and $f'$ is supported in $F \setminus [-r_3, r_3]^2$, then $\lim_{\lambda \to \infty} \langle f, T_\lambda^{-1} f' \rangle_{L^2(F)} = 0$. Finally, for any closed square $A \subset F$ of side $\delta \in (0, \gamma_0 / 4)$ whose centre $x_A$ satisfies $\mathrm{dist}(x_A, K \cup \partial F) \ge 2\gamma_0$, setting $\rho_A := |A|^{-1}\mathbf{1}_A$, one has for all $\lambda > 0$ and all $\ell$,*
$$
\langle \rho_A, T_{\ell, \lambda}^{-1} \rho_A \rangle_{L^2(F)} \ge \langle \rho_A, T_\lambda^{-1} \rho_A \rangle_{L^2(F)} \ge \frac{\sigma^2}{2\pi}\log\frac{\gamma_0}{\delta}.
\tag{48}
$$

*Proof.* Put $u_{K, n} := |K|^{-1}\sum_{d \in \mathcal{P}_\ell} |d| \rho_{d, n}$. For $n \ge 10/\ell$, since the $d_n$ are disjoint and $|d|/|d_n| \le 2 n^{-2}$, we have $0 \le u_{K, n}(x) \le 2/(|K| n^2)$, so $\|u_{K, n} - u_n\|_2^2 \le \|u_{K, n}\|_2^2 \le 2/(|K| n^2)$ (using $\sum u_{K, n} = 1$). Since $4n + 1 \le 5n$, Lemma 2.5(1) gives $(u_{K, n} - u_n, A_{F_n}^+(u_{K, n} - u_n)) \le \frac{25}{2|K|}$. Choose $\eta_0 := \frac{\beta \sqrt{|K|}}{10} > 0$, so that $2\eta_0 \sqrt{25/(2|K|)} = \beta / \sqrt{2}$; then Lemma 2.4 gives $\mathbb{E}_{F_n}^{\mathrm{free}}[e^{2\eta_0 |(h^0, u_{K, n} - u_n)|}] \le 2e$ for all $\ell$ and all $n \ge 10/\ell$.

*Fixed-$(\ell, \lambda)$ lattice limit.* Fix $\lambda > 0$, $\ell$, and $f^{(1)}, \dots, f^{(k)}$ as in (b). For $h^0 \in \mathbb{Z}^{F_n}$ with $h^0_0 = 0$, set $\theta_n := (h^0, u_n) \bmod 1 \in [0, 1)$, $Y_{d, n} := (h^0, \rho_{d, n} - u_n)$ ($d \in \mathcal{P}_\ell$), and $Z_{i, n} := (h^0, f_n^{(i)} - \alpha_i u_n)$ ($1 \le i \le k$). As $m$ ranges over $\mathbb{Z}$, $c := (h^0 + m\mathbf{1}_{F_n}, u_n)$ ranges bijectively over $\theta_n + \mathbb{Z}$, and $(h^0 + m\mathbf{1}_{F_n}, \rho_{d, n}) = c + Y_{d, n}$, $(h^0 + m\mathbf{1}_{F_n}, f_n^{(i)}) = \alpha_i c + Z_{i, n}$. Write $\bar Y_K := |K|^{-1}\sum_d |d| Y_d$ and $R(Y) := \sum_d |d|(Y_d - \bar Y_K)^2 \ge 0$, so $\sum_d |d|(c + Y_d)^2 = |K|(c + \bar Y_K)^2 + R(Y)$. Note $\bar Y_{K, n} = (h^0, u_{K, n} - u_n)$.

For any $q \ge 1$ and any continuous $\Phi : \mathbb{R} \times \mathbb{R}^k \to \mathbb{R}$ satisfying $|\Phi(c, Z)| \le C(1 + |c| + \|Z\|_2)^M e^{\eta_0 |c|}$ (for some $M \ge 0$), define on $(\mathbb{R}/\mathbb{Z}) \times \mathbb{R}^{\mathcal{P}_\ell} \times \mathbb{R}^k$ the $1$-periodic sum
$$
\Psi(\theta, Y, Z) := \sum_{m \in \mathbb{Z}} \exp\!\left(-\frac{q\lambda}{2}\bigl(|K|(\theta + m + \bar Y_K)^2 + R(Y)\bigr)\right) \Phi(\theta + m, Z).
$$
Writing $s = \theta + m + \bar Y_K$ and $|c| \le |s| + |\bar Y_K|$, the series $\sum_{m \in \mathbb{Z}} e^{-\frac{q\lambda |K|}{2} s^2 + \eta_0 |s|}(1 + |s|)^M$ is bounded uniformly in $\theta + \bar Y_K \in \mathbb{R}$ (each half-open unit interval $[k, k + 1)$ contains one term), and converges uniformly on compact sets of $(\theta, Y, Z)$. Thus $\Psi$ is continuous and satisfies $|\Psi(\theta, Y, Z)| \le C'(1 + |\bar Y_K| + \|Z\|_2)^M e^{\eta_0 |\bar Y_K|}$. Since the scaled densities of $\rho_{d, n} - u_n$ and $f_n^{(i)} - \alpha_i u_n$ converge in $L^2(\mathbb{R}^2)$ to $f_d^0 := |d|^{-1}\mathbf{1}_d - |F|^{-1}\mathbf{1}_F$ and $f^{(i), 0} := f^{(i)} - \alpha_i |F|^{-1}\mathbf{1}_F$, their flow energies are bounded uniformly in $n$ (by Lemma 2.5(1)), so all moments of $|\bar Y_{K, n}|$ and $\|Z_n\|_2$ are uniformly bounded by Lemma 2.4. Setting $n_0 := \lceil 10/\ell \rceil$, by Hölder's inequality with exponents $4$ and $4/3$,
$$
\sup_{n \ge n_0} \mathbb{E}_{F_n}^{\mathrm{free}}\bigl[|\Psi(\theta_n, Y_n, Z_n)|^{3/2}\bigr] \le (C')^{3/2} \sup_{n \ge n_0} \bigl(\mathbb{E}[(1 + |\bar Y_{K, n}| + \|Z_n\|_2)^{6M}]\bigr)^{1/4} \bigl(\mathbb{E}[e^{2\eta_0 |\bar Y_{K, n}|}]\bigr)^{3/4} < \infty,
$$
so $(\Psi(\theta_n, Y_n, Z_n))$ is uniformly integrable. By Theorem 3.2(2) and Theorem 4.2 (as $F_n$ is a translate of $B_{4n + 1}$), $(\theta_n, Y_n, Z_n) \Rightarrow (U, Y, Z)$, where $U \sim \mathrm{Unif}([0, 1))$ is independent of the centred Gaussian vector $(Y, Z)$ with covariance given by $G_N := \sigma^2 (-\Delta_{F, N})^{-1}$ on $L^2_0(F)$. Using $\int_0^1 \sum_{m \in \mathbb{Z}} \varphi(\theta + m)\, d\theta = \int_{\mathbb{R}} \varphi(c)\, dc$ (Fubini), we obtain
$$
\lim_{n \to \infty} \mathbb{P}_n\bigl(W_{\ell, \lambda}^q\, \Phi(S, Z_n)\bigr) = \mathbb{E}\!\left[\int_{\mathbb{R}} e^{-\frac{q\lambda}{2}\sum_d |d|(c + Y_d)^2} \Phi(c, Z)\, dc\right].
\tag{49}
$$

*Continuum Gaussian identification.* For any $\mu > 0$, set $\mathcal{Z}_{\ell, \mu} := \mathbb{E}[\int_{\mathbb{R}} e^{-\frac{\mu}{2}\sum_d |d|(c + Y_d)^2}\, dc] \in (0, \infty)$, and let $\mathbb{Q}_{\ell, \mu}$ be the probability measure on $(c, Y, Z)$ with density $\mathcal{Z}_{\ell, \mu}^{-1} e^{-\frac{\mu}{2}\sum_d |d|(c + Y_d)^2}$ relative to $dc \otimes \mathrm{Law}(Y, Z)$. Take any $f = \sum_{i=1}^k t_i f^{(i)} + t_0 |F|^{-1}\mathbf{1}_F \in L^2(F)$, with $\alpha := \int_F f$, $f^0 := f - \alpha |F|^{-1}\mathbf{1}_F$, and corresponding Gaussian variable $\xi_f := \sum_{i=1}^k t_i Z_i$. Let $w := T_{\ell, \mu}^{-1} f \in H^1(F)$, $\bar w := \bar w_F$, and $w_0 := w - \bar w$. Testing $T_{\ell, \mu}(w, \varphi) = \int_F f \varphi$ with $\varphi = 1$ gives $\mu \sum_d |d| w_d = \alpha$; hence for every $\varphi \in H^1(F)$,
$$
\frac{1}{\sigma^2}\int_F \nabla w_0 \cdot \nabla \varphi = \int_F f \varphi - \mu \sum_d |d| w_d \varphi_d = \int_F \Bigl(f^0 - \mu \sum_d |d| w_d f_d^0\Bigr)\varphi,
$$
so $w_0 = G_N(f^0 - \mu \sum_d |d| w_d f_d^0)$. Set $G_w := \xi_f - \mu \sum_d |d| w_d Y_d$. Then $\mathrm{Var}(G_w) = \frac{1}{\sigma^2}\int_F |\nabla w_0|^2$ and $\mathrm{Cov}(G_w, Y_d) = \int_F f_d^0 w_0 = (w_0)_d$ for every $d \in \mathcal{P}_\ell$. Using $w_d = \bar w + (w_0)_d$ and $\mu \sum_d |d| w_d = \alpha$, expanding the square gives
$$
-\frac{\mu}{2}\sum_d |d|(c + Y_d)^2 + \alpha c + \xi_f = -\frac{\mu}{2}\sum_d |d|\bigl(c - \bar w + Y_d - (w_0)_d\bigr)^2 + G_w + \frac{\mu}{2}\sum_d |d| w_d^2.
$$
For any jointly centred Gaussian $(G_w, Y)$ (possibly degenerate), tilting by $e^{G_w - \frac{1}{2}\mathrm{Var}(G_w)}$ shifts the law of $Y$ by $(\mathrm{Cov}(G_w, Y_d))_d = ((w_0)_d)_d$ (as verified immediately by characteristic functions). Shifting also $c' = c - \bar w$ yields
$$
\mathbb{E}_{\mathbb{Q}_{\ell, \mu}}\bigl[e^{\alpha c + \xi_f}\bigr] = \exp\!\left(\frac{1}{2}\mathrm{Var}(G_w) + \frac{\mu}{2}\sum_d |d| w_d^2\right) = \exp\!\left(\frac{1}{2}\langle f, T_{\ell, \mu}^{-1} f \rangle_{L^2(F)}\right).
$$
Thus under $\mathbb{Q}_{\ell, \mu}$, $(c, \alpha_1 c + Z_1, \dots, \alpha_k c + Z_k)$ is centred Gaussian with covariance given by $T_{\ell, \mu}^{-1}$. Applying (49) at $q = 1$ to polynomials and to $\Phi \equiv 1$ gives the first claim of (b). For $g \in C_c^\infty((-r_0, r_0)^2)$, put $f := -\Delta g \in L^2_0(F)$ and $f_n := A_{F_n} g(\cdot/n)$; then $\sum f_n = 0$, and by Taylor's theorem $n^2 f_n(x) = -\Delta g(x/n) + O(n^{-2})$ uniformly (for large $n$), so $\tilde f_n \to f$ in $L^2(\mathbb{R}^2)$. Since $g$ vanishes on $K$ and near $\partial F$, $T_{\ell, \lambda}(\sigma^2 g, \varphi) = \int_F \nabla g \cdot \nabla \varphi = \int_F f \varphi$ for all $\varphi \in H^1(F)$, so $T_{\ell, \lambda}^{-1} f = \sigma^2 g$ and $\langle f, T_{\ell, \lambda}^{-1} f \rangle = \sigma^2 \int_D |\nabla g|^2$, proving (47).

*Proof of (a).* By (49), $\lim_{n \to \infty} \mathbb{P}_n(\widehat W^p e^{\eta_0 |S|}) = \frac{\mathcal{Z}_{\ell, p\lambda}}{\mathcal{Z}_{\ell, \lambda}^p}\, \mathbb{E}_{\mathbb{Q}_{\ell, p\lambda}}[e^{\eta_0 |c|}]$. Under $\mathbb{Q}_{\ell, p\lambda}$, $c$ is centred Gaussian with variance $\langle |F|^{-1}\mathbf{1}_F, T_{\ell, p\lambda}^{-1}(|F|^{-1}\mathbf{1}_F) \rangle \le C_{\mathrm{coer}}(\sigma, \lambda, K)$ uniformly in $\ell$, so $\mathbb{E}_{\mathbb{Q}_{\ell, p\lambda}}[e^{\eta_0 |c|}] \le 2 e^{\eta_0^2 C_{\mathrm{coer}} / 2}$. Integrating out $c$ gives $\mathcal{Z}_{\ell, q\lambda} = \sqrt{\frac{2\pi}{q\lambda |K|}}\, \mathbb{E}[e^{-\frac{q\lambda}{2}\|V_\ell\|_2^2}]$, where $V_{\ell, d} := \sqrt{|d|}(Y_d - \bar Y_K)$. Let $C_\ell$ be the covariance matrix of $V_\ell$, with eigenvalues $\nu_j \ge 0$, and set $t_j := \lambda \nu_j \ge 0$. Then
$$
\frac{\mathcal{Z}_{\ell, p\lambda}}{\mathcal{Z}_{\ell, \lambda}^p} = p^{-1/2}\left(\frac{\lambda |K|}{2\pi}\right)^{(p - 1)/2} \exp\!\left(\frac{1}{2}\sum_j \bigl(p\log(1 + t_j) - \log(1 + p t_j)\bigr)\right).
$$
For $p \ge 1$ and $t \ge 0$, $\frac{d}{dt}(p\log(1 + t) - \log(1 + pt)) = \frac{p(p - 1)t}{(1 + t)(1 + pt)} \le p(p - 1)t$, so $p\log(1 + t) - \log(1 + pt) \le \frac{p(p - 1)}{2} t^2$. Hence the sum is at most $\frac{p(p - 1)}{2}\lambda^2 \mathrm{tr}(C_\ell^2)$. Let $\phi_d := |d|^{-1/2}\mathbf{1}_d$ (orthonormal in $L^2(F)$), and let $Q_\ell : L^2(F) \to L^2_0(F)$ be the orthogonal projection onto $\mathrm{span}\{\phi_d : d \in \mathcal{P}_\ell\} \cap \{\mathbf{1}_K\}^\perp$, so $Q_\ell \phi_d = \sqrt{|d|}(|d|^{-1}\mathbf{1}_d - |K|^{-1}\mathbf{1}_K)$ and $(C_\ell)_{d, d'} = \langle \phi_d, Q_\ell G_N Q_\ell \phi_{d'} \rangle_{L^2(F)}$ (extending $G_N$ by $0$ on constants). Since $Q_\ell$ is an orthogonal projection onto a subspace of $\mathrm{span}\{\phi_d\}$,
$$
\mathrm{tr}(C_\ell^2) = \|Q_\ell G_N Q_\ell\|_{\mathrm{HS}}^2 \le \|G_N\|_{\mathrm{HS}}^2 = \sum_{k \in \mathbb{Z}_{\ge 0}^2 \setminus \{(0, 0)\}} \frac{\sigma^4}{(\pi^2 |k|^2 / 16)^2} < \infty,
$$
independently of $\ell$. This proves (46).

*Proof of (c).* Since $T_{\ell, \lambda} \le T_\lambda$ and both increase with $\lambda$, the variational formula gives $\langle f, T_{\ell, \lambda}^{-1} f \rangle \ge \langle f, T_\lambda^{-1} f \rangle$ and monotonicity in $\lambda$. Let $P_\ell v := \sum_{d \in \mathcal{P}_\ell} v_d \mathbf{1}_d$ (orthogonal projection in $L^2(K)$). By Neumann Poincaré on each $\ell \times \ell$ square $d$, $\|v - P_\ell v\|_{L^2(K)}^2 \le \frac{\ell^2}{\pi^2}\|\nabla v\|_{L^2(K)}^2$. For $v_\ell := T_{\ell, \lambda}^{-1} f$, coercivity gives $\|v_\ell\|_{H^1(F)} \le C_{\mathrm{coer}}\|f\|_{L^2(F)}$, so
$$
0 \le \langle f, T_{\ell, \lambda}^{-1} f \rangle - \langle f, T_\lambda^{-1} f \rangle \le T_\lambda(v_\ell, v_\ell) - T_{\ell, \lambda}(v_\ell, v_\ell) = \lambda \|v_\ell - P_\ell v_\ell\|_{L^2(K)}^2 \le \frac{\lambda \ell^2}{\pi^2} C_{\mathrm{coer}}^2 \|f\|_{L^2(F)}^2 \to 0
$$
as $\ell \downarrow 0$; polarisation gives convergence for $\langle f, T_{\ell, \lambda}^{-1} f' \rangle$.

Next, suppose $f$ is supported in $(-r_2, r_2)^2$ and $f'$ in $F \setminus [-r_3, r_3]^2$. For $\lambda \ge 1$, put $w_\lambda := T_\lambda^{-1} f$. Then $T_\lambda(w_\lambda, w_\lambda) = \langle f, T_\lambda^{-1} f \rangle \le \langle f, T_1^{-1} f \rangle =: C_f$, so $\|w_\lambda\|_{L^2(K)}^2 \le C_f / \lambda$. Fix $\chi \in C^\infty(F)$ with $0 \le \chi \le 1$, $\chi \equiv 0$ on $[-r_2, r_2]^2$, and $\chi \equiv 1$ on $F \setminus (-r_3, r_3)^2$, so $\mathrm{supp}(\nabla \chi) \subset K$. Testing $T_\lambda(w_\lambda, \chi^2 w_\lambda) = \int_F f \chi^2 w_\lambda = 0$ and applying Young's inequality gives
$$
\frac{1}{\sigma^2}\int_F \chi^2 |\nabla w_\lambda|^2 + \lambda \int_K \chi^2 w_\lambda^2 = -\frac{2}{\sigma^2}\int_K \chi w_\lambda \nabla w_\lambda \cdot \nabla \chi \le \frac{1}{2\sigma^2}\int_F \chi^2 |\nabla w_\lambda|^2 + \frac{2\|\nabla \chi\|_\infty^2}{\sigma^2}\int_K w_\lambda^2.
$$
Thus $\int_F \chi^2 |\nabla w_\lambda|^2 \le 4\|\nabla \chi\|_\infty^2 \|w_\lambda\|_{L^2(K)}^2$, whence $\|\nabla(\chi w_\lambda)\|_{L^2(F)}^2 \le 10\|\nabla \chi\|_\infty^2 \|w_\lambda\|_{L^2(K)}^2 \le C \lambda^{-1}$ and $\|\chi w_\lambda\|_{L^2(K)}^2 \le C_f \lambda^{-1}$. Hence $T_1(\chi w_\lambda, \chi w_\lambda) \le C' \lambda^{-1}$, so coercivity of $T_1$ yields $|\langle f, T_\lambda^{-1} f' \rangle| = |\int_F (\chi w_\lambda) f'| \le \|\chi w_\lambda\|_{L^2(F)} \|f'\|_{L^2(F)} \le C'' \lambda^{-1/2} \to 0$ as $\lambda \to \infty$.

Finally, for (48), define the Lipschitz function $v(x) := (\log(\gamma_0 / \max(|x - x_A|, \delta)))_+ \in H^1(F)$. Since $A \subset \{|x - x_A| \le \delta/\sqrt{2}\} \subset \{|x - x_A| \le \delta\}$, we have $\int_F \rho_A v = \log(\gamma_0 / \delta)$. Since $v \equiv 0$ on $K$, $T_\lambda(v, v) = \frac{1}{\sigma^2}\int_\delta^{\gamma_0} r^{-2} (2\pi r)\, dr = \frac{2\pi}{\sigma^2}\log(\gamma_0 / \delta)$. Optimising $t \mapsto 2t \int_F \rho_A v - t^2 T_\lambda(v, v)$ yields $\langle \rho_A, T_\lambda^{-1} \rho_A \rangle \ge (\int_F \rho_A v)^2 / T_\lambda(v, v) = \frac{\sigma^2}{2\pi}\log(\gamma_0 / \delta)$. $\square$

### 5.2. Exact discrete open/closed bond representation

For $a, b \in \mathbb{Z}$, define the nonnegative edge weights
$$
w(a, b, 0) := e^{-\beta |a|} e^{-\beta |b|}, \qquad
w(a, b, 1) := \bigl(e^{-\beta |a - b|} - e^{-\beta(|a| + |b|)}\bigr)\mathbf{1}_{\{ab > 0\}}.
\tag{50}
$$
When $ab \le 0$, $|a - b| = |a| + |b|$, so $w(a, b, 0) + w(a, b, 1) = e^{-\beta |a - b|}$; when $ab > 0$, $|a - b| = ||a| - |b|| < |a| + |b|$, so $w(a, b, 1) > 0$ and again $w(a, b, 0) + w(a, b, 1) = e^{-\beta |a - b|}$. Define the $\sigma$-finite measure $\widetilde{\mathbb{P}}_n$ on the countable space $\mathbb{Z}^{F_n} \times \{0, 1\}^{E_{\mathrm{int}}(F_n)}$ by
$$
\widetilde{\mathbb{P}}_n(h, \omega) := \frac{1}{Z_{F_n, \beta}^{\mathrm{free}}} \prod_{xy \in E_{\mathrm{int}}(F_n)} w(h_x, h_y, \omega_{xy}),
$$
whose $h$-marginal is $\mathbb{P}_n$, and set $\widetilde{\mathbb{P}}_{n, W}(h, \omega) := \widehat W(h)\, \widetilde{\mathbb{P}}_n(h, \omega)$ (with expectation $\widetilde{\mathbb{E}}_{n, W}$).

Call $\xi = (r, \omega) \in \mathbb{Z}_{\ge 0}^{F_n} \times \{0, 1\}^{E_{\mathrm{int}}(F_n)}$ *admissible* if $r_x r_y > 0$ whenever $\omega_{xy} = 1$. For admissible $\xi$, let $\mathcal{C}(\xi)$ be the set of connected components of the graph $(\{x \in F_n : r_x > 0\}, \{e \in E_{\mathrm{int}}(F_n) : \omega_e = 1\})$. For $C \subset F_n$ nonempty, put $\mathrm{diam}_\infty(C) := n^{-1} \max_{x, y \in C} \|x - y\|_\infty$. For $f \in \mathbb{R}^{F_n}$ and $C \in \mathcal{C}(\xi)$, define
$$
M_C(f) := \sum_{x \in C} |h_x|\, f_x, \qquad m_C := M_C(u_n), \qquad Q_s(\xi) := \sum_{C \in \mathcal{C}(\xi)} m_C^2.
$$

For any nonempty $V \subset F_n$, put $U := F_n \setminus V$, and let $E(V, U)$ be the edges of $E_{\mathrm{int}}(F_n)$ with one endpoint in $V$ and one in $U$. Define the probability measure $\widetilde{\mu}_{U, \beta}$ on $\mathbb{Z}^U \times \{0, 1\}^{E_{\mathrm{int}}(U)}$ by
$$
\widetilde{\mu}_{U, \beta}(h_U, \omega_U) := \frac{1}{Z_{U, \beta}^F} \left(\prod_{xy \in E_{\mathrm{int}}(U)} w(h_x, h_y, \omega_{xy})\right)\left(\prod_{\substack{xy \in E(V, U) \\ y \in U}} e^{-\beta |h_y|}\right).
$$
Since $F_n$ is connected and $V \ne \emptyset$, every component of $(F_n, E_{\mathrm{int}}(U) \cup E(V, U))$ meets $V$, so $Z_{U, \beta}^F \in (0, \infty)$ (with the trivial one-point space and $Z_{\emptyset, \beta}^F := 1$ when $U = \emptyset$) and the $h_U$-marginal $\mu_{U, \beta}^F$ is the zero-boundary SOS law on $U$ inside $F_n$ (with $h|_V = 0$; when $U \subset Q_n$, $E_{\mathrm{int}}(U) \cup E(V, U) = E(U)$, so $\mu_{U, \beta}^F = \mu_{U, \beta}$). Also let $\mu_{U, W}$ be the probability measure on $\mathbb{Z}^U$ proportional to $\mu_{U, \beta}^F(h_U) \exp(-\frac{\lambda}{2}\sum_{d \in \mathcal{P}_\ell} |d| (h_d^U)^2)$, where $h_d^U := |d_n|^{-1}\sum_{x \in d_n \cap U} h_x$; note that $\mu_{U, W}$ is precisely $\mathbb{P}_{n, W}$ conditioned on $\{h|_V = 0\}$.

**Lemma 5.2 (Sign symmetry and exact cluster disintegration).**
*(a) Setting $\nu_n(\xi) := 2^{|\mathcal{C}(\xi)|} \widetilde{\mathbb{P}}_n(r, \omega)$ on admissible $\xi = (r, \omega)$ and letting $R_\xi$ be the uniform probability measure on $\{-1, +1\}^{\mathcal{C}(\xi)}$, the map $(\xi, \sigma) \mapsto (h, \omega)$ with $h_x = \sigma_C r_x$ for $x \in C \in \mathcal{C}(\xi)$ and $h_x = 0$ for $r_x = 0$ identifies $\widetilde{\mathbb{P}}_n$ with $\nu_n(d\xi) R_\xi(d\sigma)$. Likewise, under $\widetilde{\mu}_{U, \beta}$, conditionally on $\xi_U = (|h_U|, \omega_U)$, the signs of the open nonzero clusters $\mathcal{C}(\xi_U)$ are i.i.d. uniform on $\{-1, +1\}$.*

*(b) For every nonempty $V \subset F_n$ with $U = F_n \setminus V$, let $\mathcal{A}_{\mathrm{conn}}(V)$ be the set of $(h_V, \omega_V) \in (\mathbb{Z} \setminus \{0\})^V \times \{0, 1\}^{E_{\mathrm{int}}(V)}$ such that $(V, \{e \in E_{\mathrm{int}}(V) : \omega_e = 1\})$ is connected. There exist nonnegative weights $\alpha(V, h_V, \omega_V)$ such that for every nonnegative function $\Phi$,*
$$
\int \sum_{C \in \mathcal{C}(\xi)} \Phi(C, h_C, \omega_{E_{\mathrm{int}}(C)}; h_{F_n \setminus C}, \omega_{E_{\mathrm{int}}(F_n \setminus C)})\, d\widetilde{\mathbb{P}}_n
= \sum_{\emptyset \ne V \subset F_n} \sum_{(h_V, \omega_V) \in \mathcal{A}_{\mathrm{conn}}(V)} \alpha(V, h_V, \omega_V)\, \mathbb{E}_{\widetilde{\mu}_{F_n \setminus V, \beta}}\bigl[\Phi(V, h_V, \omega_V; h_U, \omega_U)\bigr].
\tag{51}
$$

*(c) Define $V_{\mathrm{ext}} := S_0 \cup \bigcup \{C \in \mathcal{C}(\xi) : C \cap S_0 \ne \emptyset\}$. Under $\widetilde{\mathbb{P}}_{n, W}$, conditionally on $(V_{\mathrm{ext}}, h_{V_{\mathrm{ext}}}, \omega_{E_{\mathrm{int}}(V_{\mathrm{ext}})}) = (V, h_V, \omega_V)$ (for any realisation of positive probability), the law of $h_U$ ($U = F_n \setminus V$) is proportional to $\mu_{U, W}(h_U) e^{L(h_U)}$, where*
$$
L(h_U) := -\lambda \sum_{d \in \mathcal{P}_\ell} |d|\, d_*\, h_d^U, \qquad d_* := \frac{1}{|d_n|}\sum_{x \in d_n \cap V} h_x.
\tag{52}
$$
*The same conditional law holds for a fixed $x \in F_n$ on $\{h_x \ne 0\}$, when conditioning $\widetilde{\mathbb{P}}_{n, W}$ on $(C(x), h_{C(x)}, \omega_{E_{\mathrm{int}}(C(x))}) = (V, h_V, \omega_V)$, where $C(x) \in \mathcal{C}(\xi)$ is the cluster containing $x$.*

*Proof.* (a) For a fixed admissible $\xi = (r, \omega)$, $w(h_x, h_y, 0) = e^{-\beta r_x} e^{-\beta r_y}$ does not depend on signs, and $w(h_x, h_y, 1)$ is nonzero iff $\mathrm{sgn}(h_x) = \mathrm{sgn}(h_y)$, in which case it equals $e^{-\beta |r_x - r_y|} - e^{-\beta(r_x + r_y)} = w(r_x, r_y, 1)$. Thus the $2^{|\mathcal{C}(\xi)|}$ sign assignments $\sigma \in \{-1, +1\}^{\mathcal{C}(\xi)}$ are precisely the configurations with $|h| = r$ and positive weight, and all share the weight $\widetilde{\mathbb{P}}_n(r, \omega)$. The same holds for $\widetilde{\mu}_{U, \beta}$ since the boundary factors $e^{-\beta |h_y|}$ depend only on $|h_y|$.

(b) Whenever $\omega_e = 0$ for all $e \in E(V, U)$, the product $\prod_{xy \in E(V, U)} w(h_x, h_y, 0) = (\prod_{x \in V} e^{-\beta |h_x|})(\prod_{y \in U} e^{-\beta |h_y|})$ (counted per edge in $E(V, U)$) splits $\widetilde{\mathbb{P}}_n(h, \omega) = \alpha(V, h_V, \omega_V)\, \widetilde{\mu}_{U, \beta}(h_U, \omega_U)$, where
$$
\alpha(V, h_V, \omega_V) := \frac{Z_{U, \beta}^F}{Z_{F_n, \beta}^{\mathrm{free}}} \left(\prod_{xy \in E_{\mathrm{int}}(V)} w(h_x, h_y, \omega_{xy})\right)\left(\prod_{\substack{xy \in E(V, U) \\ x \in V}} e^{-\beta |h_x|}\right).
$$
For any admissible $(|h|, \omega)$ and nonempty $V \subset F_n$, we have $V \in \mathcal{C}(\xi)$ iff $(h_V, \omega_{E_{\mathrm{int}}(V)}) \in \mathcal{A}_{\mathrm{conn}}(V)$ and $\omega_e = 0$ for all $e \in E(V, U)$. Summing over the countable space by Tonelli's theorem gives (51).

(c) For any fixed $V \supset S_0$, on configurations of positive $\widetilde{\mathbb{P}}_n$-weight, $\{V_{\mathrm{ext}} = V\}$ holds iff every $y \in V \setminus S_0$ has $h_y \ne 0$ and is joined to $S_0$ by an $\omega_{E_{\mathrm{int}}(V)}$-open path, and $\omega_e = 0$ for all $e \in E(V, U)$ (since vertices of $S_0$ with $h_x = 0$ automatically have no incident open edges). The first condition depends only on $(h_V, \omega_{E_{\mathrm{int}}(V)})$. Multiplying the factorisation in (b) by $W_{\ell, \lambda}(h)$, writing $h_d = d_* + h_d^U$ so that $-\frac{\lambda}{2} h_d^2 = -\frac{\lambda}{2} d_*^2 - \frac{\lambda}{2}(h_d^U)^2 - \lambda d_* h_d^U$, and summing out $\omega_U$ gives the stated conditional law (note $\mathbb{E}_{\mu_{U, W}}[e^{L(h_U)}] < \infty$ since $W_{\ell, \lambda}(h) \le 1$). The proof for $C(x)$ is identical, replacing the first condition by $x \in V$ and $(h_V, \omega_V) \in \mathcal{A}_{\mathrm{conn}}(V)$. $\square$

### 5.3. Path anchoring

For nonempty $V \subset F_n$ and $U := F_n \setminus V$, let $A_U$ be the Dirichlet Laplacian on $U$ inside $(F_n, E_{\mathrm{int}}(F_n))$ and write $E_U(f) := (f|_U, A_U^{-1} f|_U)$ (with $E_U(f) = 0$ if $U = \emptyset$), as in (26).

**Lemma 5.3 (Path anchoring).**
*Let $V \subset F_n$ be nonempty and $U := F_n \setminus V$.*

*(a) (Global anchor.) If $V$ contains a nearest-neighbour connected subset $C$ with $\mathrm{diam}_\infty(C) \ge r$ for some $r \in (0, 1]$, then $E_U(u_n) \le 20 / r$, and for any nonempty $S \subset F_n$, $E_U(|S|^{-1}\mathbf{1}_S) \le \frac{20 (4n + 1)^2}{r |S|}$.*

*(b) (Local square anchor.) Let $s \in (0, 1/4]$ and $n \ge 10/s$. Let $A \subset [-1, 1]^2$ be a closed square of side $s$, and let $A_n \subset F_n \cap (nA)$ satisfy $|A_n| \ge \frac{1}{2} s^2 n^2$. Suppose $V \cap A_n \ne \emptyset$ and the nearest-neighbour connected component of $V$ containing some $x_0 \in V \cap A_n$ has $\mathrm{diam}_\infty \ge 4s$. Then for every $v : F_n \to \mathbb{R}$ with $v|_V = 0$, setting $R_A := F_n \cap n(A + [-s, s]^2)$,*
$$
\left(\frac{1}{|A_n|}\sum_{x \in A_n} v_x\right)^2 \le 1024 \sum_{e \in E_{\mathrm{int}}(R_A)} (\nabla_e v)^2.
\tag{53}
$$
*In particular, $E_U(|A_n|^{-1}\mathbf{1}_{A_n}) \le 1024$. Moreover, if $s = \ell \le 1/4$, $\mathcal{D} \subset \mathcal{P}_\ell$ is a set of mass cells each satisfying this hypothesis with $A_n = d_n$, and $(b_d)_{d \in \mathcal{D}}$ are real numbers, then with $C_{\mathrm{anc}} := 16384$,*
$$
E_U\!\left(\sum_{d \in \mathcal{D}} |d|\, b_d\, \rho_{d, n}\right) \le C_{\mathrm{anc}}\, \ell^2 \sum_{d \in \mathcal{D}} |d|\, b_d^2.
\tag{54}
$$

*Proof.* First consider any discrete rectangle $R = I_1 \times I_2 \subset F_n$ with $N_1 := |I_1|$, $N_2 := |I_2|$, $N := \max(N_1, N_2)$, and suppose $V \cap R$ meets at least $k \ge 1$ distinct rows $y \in J \subset I_2$. Let $v : R \to \mathbb{R}$ vanish on $V \cap R$, and put $\mathcal{E}_R(v) := \sum_{e \in E_{\mathrm{int}}(R)} (\nabla_e v)^2$. For each $y \in J$, pick $(x_y, y) \in V \cap R$; for every $x_1 \in I_1$, Cauchy–Schwarz along row $y$ gives $v(x_1, y)^2 = (v(x_1, y) - v(x_y, y))^2 \le N_1 \sum_{e \text{ in row } y} (\nabla_e v)^2$. Summing over $x_1 \in I_1$ and $y \in J$ gives $\sum_{x \in I_1 \times J} v_x^2 \le N_1^2 \mathcal{E}_R(v)$. With $\bar v := |R|^{-1}\sum_{x \in R} v_x$, using $\bar v^2 \le 2 v_x^2 + 2(v_x - \bar v)^2$ summed over $I_1 \times J$ (of size $k N_1$) and Lemma 2.5(1),
$$
k N_1 \bar v^2 \le 2 N_1^2 \mathcal{E}_R(v) + \frac{N^2}{2}\mathcal{E}_R(v) \le 3 N^2 \mathcal{E}_R(v).
$$
Hence $\sum_{x \in R} v_x^2 = N_1 N_2 \bar v^2 + \sum_{x \in R} (v_x - \bar v)^2 \le (\frac{3 N_2}{k} + \frac{1}{4}) N^2 \mathcal{E}_R(v) \le \frac{4 N}{k} N^2 \mathcal{E}_R(v)$ (since $k \le N_2 \le N$). By symmetry, the same bound holds if $V \cap R$ meets at least $k$ distinct columns.

For (a), take $R = F_n$ ($N = 4n + 1 \le 5n$). Since $C$ is nearest-neighbour connected with $\mathrm{diam}_\infty(C) \ge r$, its projection onto a coordinate realising $\mathrm{diam}_\infty(C)$ contains at least $k \ge rn$ consecutive integers. Thus $\sum_{x \in F_n} v_x^2 \le \frac{20}{r} N^2 \mathcal{E}_{F_n}(v)$. For any nonempty $S \subset F_n$, $(|S|^{-1}\sum_{x \in S} v_x)^2 \le |S|^{-1}\sum_{x \in F_n} v_x^2 \le \frac{20 N^2}{r |S|} \mathcal{E}_{F_n}(v)$, giving (a) by (26) (and $S = F_n$ gives $20/r$).

For (b), since $A \subset [-1, 1]^2$ and $s \le 1/4$, we have $A + [-s, s]^2 \subset [-2, 2]^2$, so $R_A$ is a discrete rectangle with side lengths at most $3sn + 1 \le 4sn$ (as $n \ge 10/s$) and $\mathrm{diam}_\infty(R_A) \le 3s$. The connected component of $V$ containing $x_0$ has $\mathrm{diam}_\infty \ge 4s > 3s$, so it contains a vertex outside $R_A$. Follow a nearest-neighbour path in $V$ from $x_0$ to its first vertex $x_2 \notin R_A$, and let $x_1 \in R_A$ be the immediately preceding vertex. Since $x_0/n \in A$ and $x_2/n \notin A + [-s, s]^2$, $\|x_2 - x_0\|_\infty > sn$, so $\|x_1 - x_0\|_\infty > sn - 1 \ge \frac{1}{2} sn$. The path segment from $x_0$ to $x_1$ lies in $V \cap R_A$, so $V \cap R_A$ meets at least $k \ge \frac{1}{2} sn$ distinct rows or columns. With $N \le 4sn$, we have $N / k \le 8$, giving $\sum_{x \in A_n} v_x^2 \le \sum_{x \in R_A} v_x^2 \le 32 (4sn)^2 \mathcal{E}_{R_A}(v) = 512 s^2 n^2 \mathcal{E}_{R_A}(v)$. Dividing by $|A_n| \ge \frac{1}{2} s^2 n^2$ and applying Cauchy–Schwarz yields (53), and (26) gives $E_U(|A_n|^{-1}\mathbf{1}_{A_n}) \le 1024$.

For (54), Cauchy–Schwarz and (53) (with $|d| = \ell^2$) give
$$
\left(\sum_{d \in \mathcal{D}} |d|\, b_d\, (\rho_{d, n}, v)\right)^2 \le \left(\sum_{d \in \mathcal{D}} |d|\, b_d^2\right) \cdot 1024 \ell^2 \sum_{d \in \mathcal{D}} \mathcal{E}_{R_d}(v).
$$
If $x \in R_d$ for $d = [a_1, a_1 + \ell] \times [a_2, a_2 + \ell]$ with $a_i \in \ell\mathbb{Z}$, then $a_i \in [x_i/n - 2\ell, x_i/n + \ell]$, a closed interval of length $3\ell$ containing at most $4$ multiples of $\ell$. Thus each edge of $E_{\mathrm{int}}(F_n)$ belongs to at most $4^2 = 16$ sets $E_{\mathrm{int}}(R_d)$, giving $\sum_{d \in \mathcal{D}} \mathcal{E}_{R_d}(v) \le 16\, \mathcal{E}_{F_n}(v)$ and (54) with $16 \times 1024 = 16384$. $\square$

### 5.4. Finite bins, damped tails, and weighted moments

We record two elementary facts for a finite sum $Y = \sum_j a_j \sigma_j$ of i.i.d. uniform $\sigma_j \in \{-1, +1\}$ with $A := \sum_j a_j^2$: first, $\mathbb{E}[Y^2] = A$ and $\mathbb{E}[Y^4] = \sum_j a_j^4 + 3\sum_{i \ne j} a_i^2 a_j^2 \le 3 A^2$, so Paley–Zygmund gives $\mathbb{P}(|Y| \ge \frac{1}{2}\sqrt{A}) \ge \frac{9}{16} \cdot \frac{1}{3} = \frac{3}{16}$ (trivially also if $A = 0$); second (Khintchine), for $A > 0$, $\mathbb{E}[e^{|Y|/\sqrt{A}}] \le 2 \prod_j \cosh(a_j/\sqrt{A}) \le 2 e^{1/2}$, so $\mathbb{E}[|Y|^{2p}] \le 2 e^{1/2} (2p)!\, A^p$ for every integer $p \ge 1$ (and trivially if $A = 0$).

**Lemma 5.4 (Finite bins and reinsertion).**
*For every $n \ge 1$ and $t \ge 1$:*

1. *$\nu_n(Q_s \le 4 t^2) \le 136 t$.*
2. *For every $f \in \mathbb{R}^{F_n}$ with $\sum_x f_x = 0$ and $E_f := (f, A_{F_n}^+ f) > 0$, and every $z \ge 0$,*
   $$
   \nu_n\!\left(Q_s \le 4 t^2,\; \sum_{C \in \mathcal{C}(\xi)} M_C(f)^2 \ge z^2\right) \le 272 e\, t \exp\!\left(-\frac{\beta z}{2\sqrt{2 E_f}}\right).
   \tag{55}
   $$
3. *For every $f \in \mathbb{R}^{F_n}$, putting $\alpha := \sum_x f_x$, $f^0 := f - \alpha u_n$, and $E_{f^0} := (f^0, A_{F_n}^+ f^0)$, and every integer $p \ge 1$,*
   $$
   \int_{Q_s \le 4 t^2} \left(\sum_{C \in \mathcal{C}(\xi)} M_C(f)^2\right)^p d\nu_n \le C_{p, \beta}\, t \bigl(t |\alpha| + \sqrt{E_{f^0}}\bigr)^{2p}.
   \tag{56}
   $$
4. *For any $r \in (0, 1]$ and any $V \subset F_n$ containing a connected subset of $\mathrm{diam}_\infty \ge r$, put $U := F_n \setminus V$ and $Q_U := \sum_{C' \in \mathcal{C}(\xi_U)} m_{C'}^2$. Then for all $z \ge 0$,*
   $$
   \widetilde{\mu}_{U, \beta}(Q_U \ge z^2) \le \frac{32 e}{3} \exp\!\left(-\frac{\beta \sqrt{r}}{4\sqrt{10}}\, z\right).
   \tag{57}
   $$
   *Moreover, setting $t_0(r, \beta) := \max(1, \frac{5}{\beta \sqrt{r}})$, for every $t \ge t_0(r, \beta)$ and every nonnegative function $I(V, r_V, \omega_V)$,*
   $$
   \int \sum_{\substack{C \in \mathcal{C}(\xi) \\ \mathrm{diam}_\infty(C) \ge r}} I(C, |h_C|, \omega_{E_{\mathrm{int}}(C)})\, \mathbf{1}_{\{m_C \le 2t\}}\, d\nu_n
   \le 2 \int_{Q_s \le 8 t^2} \sum_{\substack{C \in \mathcal{C}(\xi) \\ \mathrm{diam}_\infty(C) \ge r}} I(C, |h_C|, \omega_{E_{\mathrm{int}}(C)})\, \mathbf{1}_{\{m_C \le 2t\}}\, d\nu_n.
   \tag{58}
   $$

*Proof.* Given admissible $\xi$ with $Q_s(\xi) \le 4t^2$, Chebyshev's inequality gives $R_\xi(|S| > 8t) \le Q_s / (64 t^2) \le 1/16$. For any $f \in \mathbb{R}^{F_n}$, Paley–Zygmund gives $R_\xi(|(h, f)| \ge \frac{1}{2}(\sum_C M_C(f)^2)^{1/2}) \ge 3/16$. Hence the intersection of $\{|S| \le 8t\}$ and $\{|(h, f)| \ge \frac{1}{2}(\sum_C M_C(f)^2)^{1/2}\}$ has $R_\xi$-probability at least $1/8$. On each translation orbit $h^0 + \mathbb{Z}\mathbf{1}_{F_n}$, at most $16t + 1 \le 17t$ integers $m$ satisfy $|(h^0, u_n) + m| \le 8t$. Thus:
- $\nu_n(Q_s \le 4t^2) \le 8 \mathbb{P}_n(|S| \le 8t) \le 136 t$, giving (1);
- for mean-zero $f$, $(h, f) = (h^0, f)$ is shift-invariant, so the left-hand side of (55) is at most $8 \mathbb{P}_n(|S| \le 8t,\, |(h, f)| \ge z/2) \le 136 t\, \mu_{F_n, \beta}^{\mathrm{free}}(|(h^0, f)| \ge z/2)$, and (28) gives (55);
- for general $f$, on $\{|S| \le 8t\}$ we have $|(h, f)| \le |(h^0, f^0)| + 8t|\alpha|$, so the left-hand side of (56) is at most $8 \cdot 4^p \int_{|S| \le 8t} |(h, f)|^{2p}\, d\mathbb{P}_n \le 136 t \cdot 4^p\, \mathbb{E}_{F_n}^{\mathrm{free}}[(|(h^0, f^0)| + 8t|\alpha|)^{2p}]$, and (29) gives (56).

For (4), put $S_U := (h_U, u_n|_U)$. If $U = \emptyset$, then $Q_U = 0$ and (57) is trivial (since $32e/3 > 1$). Otherwise, by Lemma 5.3(a), $E_U(u_n) \le 20/r$. By Lemma 5.2(a) and Paley–Zygmund, $\widetilde{\mu}_{U, \beta}(Q_U \ge z^2) \le \frac{16}{3}\mu_{U, \beta}^F(|S_U| \ge z/2)$, and (28) yields (57). Also, by Lemma 2.4, $\mathbb{E}_{\widetilde{\mu}_{U, \beta}}[Q_U] = \mathrm{Var}_{\mu_{U, \beta}^F}(S_U) \le \frac{40}{\beta^2 r}$, so for $t \ge t_0(r, \beta)$, Markov gives $\widetilde{\mu}_{U, \beta}(Q_U > 4t^2) \le \frac{10}{\beta^2 r t^2} \le \frac{2}{5} \le \frac{1}{2}$, hence $\widetilde{\mu}_{U, \beta}(Q_U \le 4t^2) \ge 1/2$. When $V \in \mathcal{C}(\xi)$ and $m_V \le 2t$, we have $Q_s = m_V^2 + Q_U$, so $Q_U \le 4t^2$ implies $Q_s \le 8t^2$. Inserting $1 \le 2\,\widetilde{\mu}_{U, \beta}(Q_U \le 4t^2)$ into (51) yields (58). $\square$

For the remainder of this section, let $\widetilde{\mathbb{P}}_n^{\mathrm{aug}}(d\xi, d\sigma, d\tilde\sigma) := \nu_n(d\xi) R_\xi(d\sigma) R_\xi(d\tilde\sigma)$ adjoin an independent copy $\tilde\sigma$ of fair cluster signs, and write $D_s := \sqrt{1 + \log(1/s)}$ for $s \in (0, 1/2]$. Let $\eta_0$ be as in Lemma 5.1, and put $\mathcal{M}_{n, \ell, \lambda} := \mathbb{P}_n(\widehat W^4 e^{\eta_0 |S|})^{1/4}$.

**Lemma 5.5 (Damped tails and weighted moments).**
*(a) There exist constants $C_{\mathrm{d}}, c_{\mathrm{d}} > 0$ depending only on $\beta$ and $\eta_0$ such that for all $n \ge 10$ and $t \ge 1$,*
$$
\widetilde{\mathbb{P}}_n\bigl(e^{-\eta_0 |S|} \mathbf{1}_{\{t^2 < Q_s \le 4 t^2\}}\bigr) \le C_{\mathrm{d}}\, e^{-c_{\mathrm{d}} t}.
\tag{59}
$$

*(b) For every $n \ge 10$ and every $T \ge 1$, $\widetilde{\mathbb{P}}_{n, W}(Q_s > T^2) \le C_{\beta, \eta_0}\, \mathcal{M}_{n, \ell, \lambda}\, e^{-c_{\mathrm{d}} T / 16}$. Moreover, for every integer $p \ge 1$, if $H(\xi, \sigma, \tilde\sigma)$ satisfies $\widetilde{\mathbb{P}}_n^{\mathrm{aug}}(|H|^{2p} \mathbf{1}_{\{Q_s \le 4 t^2\}}) \le B\, t^{2p + 1} D^{2p}$ for all $t \ge 1$, then*
$$
\int \widehat W(\xi, \sigma)\, |H(\xi, \sigma, \tilde\sigma)|^p\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} \le C_{p, \beta, \eta_0}\, B^{1/2}\, \mathcal{M}_{n, \ell, \lambda}\, D^p.
\tag{60}
$$
*In particular, for any probability vector $f \in \mathbb{R}_{\ge 0}^{F_n}$ with $(f - u_n, A_{F_n}^+(f - u_n)) \le D^2$ ($D \ge 1$), any $\xi$-measurable subset $\mathcal{S}(\xi) \subset \mathcal{C}(\xi)$, and any measurable sign vector $\hat\sigma = \hat\sigma(\xi, \sigma, \tilde\sigma) \in \{\pm 1\}^{\mathcal{C}(\xi)}$ whose conditional law given $\xi$ under $R_\xi \otimes R_\xi$ is $R_\xi$, setting $H_1 := (\sum_{C \in \mathcal{C}(\xi)} M_C(f)^2)^{1/2}$ and $H_2 := \sum_{C \in \mathcal{S}(\xi)} \hat\sigma_C M_C(f)$, we have*
$$
\int \widehat W(\xi, \sigma)\bigl(H_1^p + |H_2|^p\bigr)\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} \le C'_{p, \beta, \eta_0}\, \mathcal{M}_{n, \ell, \lambda}\, D^p.
\tag{61}
$$

*Proof.* (a) For $1 \le t < t_0(1/2, \beta)$, the left-hand side of (59) is at most $\nu_n(Q_s \le 4 t_0^2) \le 136 t_0$. Assume $t \ge t_0(1/2, \beta)$. Let $P_{1, n} := F_n \cap n[-2, -1]^2$ and $P_{2, n} := F_n \cap n[1, 2]^2$, with uniform probability vectors $p_1, p_2$. Since $|P_{j, n}| \ge n^2$ and $4n + 1 \le 5n$, Lemma 2.5(1) gives $E_{p_j - u_n} \le 25/4$. Because $\mathrm{dist}_\infty(P_{1, n}/n, P_{2, n}/n) = 2 > 1/2$, every cluster $C$ with $\mathrm{diam}_\infty(C) < 1/2$ misses $P_{1, n}$ or $P_{2, n}$; if $C \cap P_{j, n} = \emptyset$, then $M_C(p_j - u_n) = -m_C$. Hence if $\sum_{\mathrm{diam}_\infty(C) < 1/2} m_C^2 \ge t^2 / 2$, then $\sum_C M_C(p_j - u_n)^2 \ge t^2 / 4$ for some $j \in \{1, 2\}$. By (55), the contribution of this event to (59) is at most $544 e\, t \exp(-\frac{\beta t}{10\sqrt{2}})$.

On the complementary subset of $\{t^2 < Q_s \le 4t^2\}$, we have $\sum_{\mathrm{diam}_\infty(C) \ge 1/2} m_C^2 > t^2 / 2$, so $1 \le \sum_{C : \mathrm{diam}_\infty(C) \ge 1/2} \frac{2 m_C^2}{t^2} \mathbf{1}_{\{m_C \le 2t\}} \mathbf{1}_{\{Q_s > t^2\}}$. Apply (51) to $e^{-\eta_0 |S|}$ times this sum. For a fixed $V$ with $\mathrm{diam}_\infty(V) \ge 1/2$ and $(h_V, \omega_V) \in \mathcal{A}_{\mathrm{conn}}(V)$ with $m_V \le 2t$, we have $S = \pm m_V + S_U$ and $Q_s = m_V^2 + Q_U$. If $m_V \ge t/2$, then $|S| \ge t/4$ whenever $|S_U| \le t/4$, so by Lemma 5.3(a) ($E_U(u_n) \le 40$) and (28) (with the second term trivially $0$ if $U = \emptyset$),
$$
\mathbb{E}_{\widetilde{\mu}_{U, \beta}}\bigl[e^{-\eta_0 |S|} \mathbf{1}_{\{Q_s > t^2\}}\bigr] \le e^{-\eta_0 t / 4} + \mu_{U, \beta}^F(|S_U| > t/4) \le e^{-\eta_0 t / 4} + 2e \exp\!\left(-\frac{\beta t}{16\sqrt{5}}\right).
$$
If $m_V < t/2$, then $Q_s > t^2$ implies $Q_U \ge \frac{3}{4} t^2$, so (57) (with $r = 1/2$, $z = \frac{\sqrt{3}}{2} t$) bounds the same conditional expectation by $\frac{32 e}{3}\exp(-\frac{\sqrt{3}\,\beta t}{16\sqrt{5}})$. Thus in both cases it is at most $C e^{-2 c_{\mathrm{d}} t}$ for a suitable $c_{\mathrm{d}} > 0$ (also $\le \frac{\beta}{20\sqrt{2}}$). By (58) and Lemma 5.4(1) (with $\sqrt{2} t$),
$$
\int \sum_{\mathrm{diam}_\infty(C) \ge 1/2} \frac{2 m_C^2}{t^2} \mathbf{1}_{\{m_C \le 2t\}}\, d\nu_n \le 2 \int_{Q_s \le 8 t^2} \frac{2 Q_s}{t^2}\, d\nu_n \le 32\, \nu_n(Q_s \le 8 t^2) \le 32 \cdot 136\sqrt{2}\, t.
$$
Absorbing $t$ into $e^{-c_{\mathrm{d}} t}$ proves (59).

(b) Partition by $A_0 := \{Q_s \le 1\}$ (put $t_0 := 1$) and $A_k := \{t_k^2 < Q_s \le 4 t_k^2\}$ with $t_k := 2^{k - 1}$ for $k \ge 1$. On each $A_k$, writing $\widehat W |H|^p \mathbf{1}_{A_k} = (\widehat W e^{\eta_0 |S|/4})(e^{-\eta_0 |S|/4}\mathbf{1}_{A_k})(|H|^p \mathbf{1}_{A_k})$, Hölder's inequality with exponents $(4, 4, 2)$ gives
$$
\int_{A_k} \widehat W |H|^p\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} \le \mathcal{M}_{n, \ell, \lambda}\, \bigl(\widetilde{\mathbb{P}}_n(e^{-\eta_0 |S|}\mathbf{1}_{A_k})\bigr)^{1/4}\, \bigl(\widetilde{\mathbb{P}}_n^{\mathrm{aug}}(|H|^{2p}\mathbf{1}_{A_k})\bigr)^{1/2}.
$$
Using $\widetilde{\mathbb{P}}_n(e^{-\eta_0 |S|}\mathbf{1}_{A_0}) \le \nu_n(Q_s \le 4) \le 136$ and (59) for $k \ge 1$, summing over $k \ge 0$ gives (60) since $\sum_{k=1}^\infty e^{-c_{\mathrm{d}} t_k / 4} t_k^{p + 1/2} < \infty$. Taking $H = 1$ (with $\nu_n(A_k) \le 136 t_k$) and summing over $k \ge 1$ with $2 t_k > T$ (so $t_k > T/2$, hence $e^{-c_{\mathrm{d}} t_k / 4} \le e^{-c_{\mathrm{d}} T / 16} e^{-c_{\mathrm{d}} t_k / 8}$) gives the tail bound on $\widetilde{\mathbb{P}}_{n, W}(Q_s > T^2)$, since $\sum_{k=1}^\infty e^{-c_{\mathrm{d}} t_k / 8} t_k^{1/2} < \infty$. Finally, for $H_1$ and $H_2$, since $t, D \ge 1$, (56) gives $\int_{Q_s \le 4t^2} H_1^{2p}\, d\nu_n \le C_{p, \beta} t(t + D)^{2p} \le 2^{2p} C_{p, \beta} t^{2p + 1} D^{2p}$, and Khintchine gives $\mathbb{E}_{\hat\sigma}[|H_2|^{2p}] \le C_p H_1^{2p}$, so (60) yields (61). $\square$

### 5.5. Asymptotically fair macroscopic signs

For a fixed $r \in (0, 1/4]$, define the resampled sign vector $\sigma'$ on $\widetilde{\mathbb{P}}_n^{\mathrm{aug}}$ by $\sigma'_C := \tilde\sigma_C$ if $\mathrm{diam}_\infty(C) \ge r$ and $\sigma'_C := \sigma_C$ if $\mathrm{diam}_\infty(C) < r$. Note that $(\xi, \sigma, \sigma')$ and $(\xi, \sigma', \sigma)$ have the same measure under $\widetilde{\mathbb{P}}_n^{\mathrm{aug}}$.

**Lemma 5.6 (Asymptotically fair macroscopic signs).**
*Fix $\lambda \ge 1$ and $r \in (0, 1/4]$.*

*(a) One has $\lim_{\ell \downarrow 0} \limsup_{n \to \infty} \int |\widehat W(\xi, \sigma') - \widehat W(\xi, \sigma)|\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} = 0$. Consequently, for any family of observables $G = G_{n, \ell}(\xi, \sigma)$ satisfying $\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \int \widehat W(\xi, \sigma)(G(\xi, \sigma)^2 + G(\xi, \sigma')^2)\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} < \infty$,*
$$
\lim_{\ell \downarrow 0} \limsup_{n \to \infty} \left|\widetilde{\mathbb{E}}_{n, W}[G(\xi, \sigma)] - \int \widehat W(\xi, \sigma)\, G(\xi, \sigma')\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}}\right| = 0.
\tag{62}
$$

*(b) Let $A, A' \subset F$ be closed squares of side $\delta \in (0, 1/4]$, with discrete counterparts $A_n := F_n \cap (nA)$, $A'_n := F_n \cap (nA')$, and uniform probability vectors $\rho_{A, n}, \rho_{A', n}$ (and continuum $\rho_A := |A|^{-1}\mathbf{1}_A$, $\rho_{A'} := |A'|^{-1}\mathbf{1}_{A'}$). Then*
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{\substack{C \in \mathcal{C}(\xi) \\ \mathrm{diam}_\infty(C) \ge r}} M_C(\rho_{A, n}) M_C(\rho_{A', n})\right] \le \langle \rho_A, T_\lambda^{-1} \rho_{A'} \rangle_{L^2(F)},
\tag{63}
$$
*and, setting $Q_A := \sum_{C : \mathrm{diam}_\infty(C) \ge r} M_C(\rho_{A, n})^2$,*
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}[Q_A^2] \le 3 \langle \rho_A, T_1^{-1} \rho_A \rangle_{L^2(F)}^2.
\tag{64}
$$

*Proof.* (a) Put $\mathcal{M}(\xi) := \{C \in \mathcal{C}(\xi) : \mathrm{diam}_\infty(C) \ge r\}$ and $a_{C, C'} := \sum_{d \in \mathcal{P}_\ell} |d|\, M_C(\rho_{d, n}) M_{C'}(\rho_{d, n})$. Since $\sigma_C^2 = (\sigma'_C)^2 = 1$ and $\sigma'_C = \sigma_C$ for $C \notin \mathcal{M}(\xi)$, we have
$$
\Delta := \log W_{\ell, \lambda}(\xi, \sigma') - \log W_{\ell, \lambda}(\xi, \sigma) = -\lambda \sum_{\substack{\{C, C'\} \subset \mathcal{C}(\xi),\, C \ne C' \\ \{C, C'\} \cap \mathcal{M}(\xi) \ne \emptyset}} a_{C, C'} \bigl(\sigma'_C \sigma'_{C'} - \sigma_C \sigma_{C'}\bigr).
$$
For distinct unordered pairs $\{C, C'\} \ne \{C_1, C_2\}$, pick $E$ in their symmetric difference; flipping $(\sigma_E, \tilde\sigma_E) \mapsto (-\sigma_E, -\tilde\sigma_E)$ preserves $R_\xi \otimes R_\xi$ and negates exactly one of the two summands, so the summands are pairwise orthogonal. Each satisfies $\mathbb{E}_{\sigma, \tilde\sigma}[(\sigma'_C \sigma'_{C'} - \sigma_C \sigma_{C'})^2] = 2$ (as at least one of $C, C'$ lies in $\mathcal{M}(\xi)$). Thus $\mathbb{E}_{\sigma, \tilde\sigma}[\Delta^2] \le 2\lambda^2 \sum_{C \in \mathcal{M}(\xi)} \sum_{C' \ne C} a_{C, C'}^2$.

Fix $T \ge t_0(r, \beta)$, take $\ell \le r/4$, and let $n \ge 10/\ell$. By (51), for any $V$ with $\mathrm{diam}_\infty(V) \ge r$ and $U = F_n \setminus V$, Lemma 5.2(a) gives $\mathbb{E}_{\widetilde{\mu}_{U, \beta}}[\sum_{C' \in \mathcal{C}(\xi_U)} a_{V, C'}^2] = \mathrm{Var}_{\mu_{U, \beta}^F}(\sum_{d \in \mathcal{P}_\ell} |d| M_V(\rho_{d, n}) h_d^U)$. Since $M_V(\rho_{d, n}) = 0$ unless $V \cap d_n \ne \emptyset$, Lemmas 2.4 and 5.3(b) bound this by $\frac{2 C_{\mathrm{anc}}}{\beta^2}\ell^2 \sum_{d \in \mathcal{P}_\ell} |d| M_V(\rho_{d, n})^2$. Using $\mathbf{1}_{\{Q_s \le T^2\}} \le \mathbf{1}_{\{m_C \le 2T\}}$, reinserting $Q_s \le 8 T^2$ via (58), and applying (56) (with $p = 1$, $t = \sqrt{2} T$) together with Lemma 2.5(2) (which gives $E_{\rho_{d, n} - u_n} \le 10 D_\ell^2 + \frac{25}{2} \le 23 D_\ell^2$), we obtain
$$
\int_{Q_s \le T^2} \Delta^2\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}} \le \frac{8 C_{\mathrm{anc}} \lambda^2}{\beta^2}\ell^2 \sum_{d \in \mathcal{P}_\ell} |d| \int_{Q_s \le 8 T^2} \sum_C M_C(\rho_{d, n})^2\, d\nu_n \le C_{\beta, K}\, \lambda^2 T^3 \ell^2 D_\ell^2.
$$
For any $\varepsilon > 0$, split $\int |\widehat W(\sigma') - \widehat W(\sigma)|\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}}$ into three regions: on $\{Q_s > T^2\}$, symmetry of $(\sigma, \sigma')$ bounds it by $2\widetilde{\mathbb{P}}_{n, W}(Q_s > T^2)$; on $\{Q_s \le T^2,\, |\Delta| \le \varepsilon\}$, $|e^x - e^y| \le (e^\varepsilon - 1)(e^x + e^y)$ bounds it by $2(e^\varepsilon - 1)$; on $\{Q_s \le T^2,\, |\Delta| > \varepsilon\}$, Cauchy–Schwarz and Markov bound it by $2 \mathbb{P}_n(\widehat W^2)^{1/2} \varepsilon^{-1} (\int_{Q_s \le T^2} \Delta^2)^{1/2}$. Using Lemma 5.1(a) (at $p = 2, 4$) and Lemma 5.5(b), and sending $n \to \infty$, then $\ell \downarrow 0$ (as $\ell D_\ell \to 0$), then $\varepsilon \downarrow 0$, and finally $T \to \infty$, we get the first claim of (a). For (62), symmetry of $(\sigma, \sigma')$ rewrites the difference as $\int (\widehat W(\sigma') - \widehat W(\sigma)) G(\xi, \sigma')\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}}$; splitting at $|G(\xi, \sigma')| \le M$ bounds its modulus by $M \int |\widehat W(\sigma') - \widehat W(\sigma)| + M^{-1}\int \widehat W(\sigma)(G(\xi, \sigma)^2 + G(\xi, \sigma')^2)$. Sending $n \to \infty$, $\ell \downarrow 0$, and then $M \to \infty$ gives (62).

(b) Fix any dyadic $r' = 2^{-j'} \in (0, r]$. Partition $F = [-2, 2]^2$ into $N_{r'} := 16 (r')^{-2}$ squares of side $r'$ (half-open on the right/top, except closed along $z_1 = 2$ and $z_2 = 2$), so their scaled intersections $q_n := F_n \cap (nq)$ partition $F_n$ and satisfy $\frac{1}{2}(r')^2 n^2 \le |q_n| \le 2(r')^2 n^2$ for $n \ge 10/r'$. For $n \ge \max(10/r', 10/\delta)$, we also have $|A_n| \ge \frac{1}{2}\delta^2 n^2$, so $\rho_{A, n}(x) \le \frac{4(r')^2}{\delta^2}\rho_{q, n}(x)$ for $x \in q_n$. Any cluster $C$ with $\mathrm{diam}_\infty(C) < r'$ meets at most $4$ cells $q_n$, so Cauchy–Schwarz gives $M_C(\rho_{A, n})^2 \le \frac{64 (r')^4}{\delta^4}\sum_q M_C(\rho_{q, n})^2$. Summing over $\mathrm{diam}_\infty(C) < r'$ and applying Jensen over the $N_{r'}$ cells $q$ gives, for $Q_{< r'}(A) := \sum_{\mathrm{diam}_\infty(C) < r'} M_C(\rho_{A, n})^2$ and $h_{< r'}(A) := \sum_{\mathrm{diam}_\infty(C) < r'} \sigma_C M_C(\rho_{A, n})$,
$$
Q_{< r'}(A)^4 \le \left(\frac{1024 (r')^2}{\delta^4}\right)^4 \frac{1}{N_{r'}} \sum_q \left(\sum_C M_C(\rho_{q, n})^2\right)^4.
$$
By Khintchine, (56) (with $p = 4$ and $E_{\rho_{q, n} - u_n} \le 23 D_{r'}^2$), and (60) (with $p = 4$), together with Lemma 5.1(a),
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}\bigl[h_{< r'}(A)^4\bigr] \le C_{\lambda, \beta, K, \delta}\, (r' D_{r'})^4 \xrightarrow{r' \downarrow 0} 0,
$$
and the same holds for $A'$.

Write $h_{\ge r'}(A) := (h, \rho_{A, n}) - h_{< r'}(A) = \sum_{\mathrm{diam}_\infty(C) \ge r'} \sigma_C M_C(\rho_{A, n})$, and let $\sigma'$ be the sign resampling at threshold $r'$. By (61) (at $p = 8$, with $E_{\rho_{A, n} - u_n} \le 23 D_\delta^2$) and Lemma 5.1(a), both $G_1 := h_{\ge r'}(A) h_{\ge r'}(A')$ and $G_2 := h_{\ge r'}(A)^4$ satisfy the second-moment hypothesis of (a). Since $\tilde\sigma$ is independent of $(\xi, \sigma)$ and $M_C(\rho_{A, n}), M_C(\rho_{A', n}) \ge 0$,
$$
\widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{\mathrm{diam}_\infty(C) \ge r} M_C(\rho_{A, n}) M_C(\rho_{A', n})\right]
\le \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{\mathrm{diam}_\infty(C) \ge r'} M_C(\rho_{A, n}) M_C(\rho_{A', n})\right]
= \int \widehat W(\sigma)\, G_1(\xi, \sigma')\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}},
$$
and by Jensen in $\tilde\sigma$,
$$
\widetilde{\mathbb{E}}_{n, W}[Q_A^2] \le \widetilde{\mathbb{E}}_{n, W}\!\left[\left(\sum_{\mathrm{diam}_\infty(C) \ge r'} M_C(\rho_{A, n})^2\right)^2\right] \le \int \widehat W(\sigma)\, G_2(\xi, \sigma')\, d\widetilde{\mathbb{P}}_n^{\mathrm{aug}}.
$$
Apply (62) (at threshold $r'$), compare $h_{\ge r'}(A)$ with $(h, \rho_{A, n})$ in $L^2$ and $L^4$ using the vanishing of $h_{< r'}$, and apply Lemma 5.1(b)–(c) (taking $\limsup_{n \to \infty}$, then $\limsup_{\ell \downarrow 0}$, and finally $r' \downarrow 0$, since the left-hand sides do not depend on $r'$). This gives (63) and $\limsup_{\ell \downarrow 0}\limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}[Q_A^2] \le 3\langle \rho_A, T_\lambda^{-1} \rho_A \rangle^2 \le 3\langle \rho_A, T_1^{-1} \rho_A \rangle^2$, proving (64). $\square$

### 5.6. Small-tilt bound and vanishing reach

**Lemma 5.7 (Small-tilt bound).**
*Let $V \subset F_n$ be nonempty, $U := F_n \setminus V$, and put $\mu := \mu_{U, W}$. Let $L = (f_L, h_U)$ and $X = (f_X, h_U)$ be real linear forms on $\mathbb{R}^U$ with $E_U(f_L) \le \varepsilon^2$ and $E_U(f_X) \le E_X$, where $0 \le \varepsilon \le \beta / 4$. Let $\mu_L(h_U) := e^{L(h_U)} \mu(h_U) / \mathbb{E}_\mu[e^L]$. Then*
$$
|\mathbb{E}_{\mu_L}[X]| \le \frac{4\sqrt{2}}{\beta^2}\sqrt{E_X}\, \varepsilon, \qquad
\mathbb{E}_{\mu_L}[X^2] \le \mathbb{E}_\mu[X^2] + \frac{100}{\beta^3} E_X\, \varepsilon.
\tag{65}
$$

*Proof.* By symmetry of $\mu$, $\mathbb{E}_\mu[X] = 0$ and $\mathbb{E}_\mu[e^L] = \mathbb{E}_\mu[\cosh L] \ge 1$. Since $\mu = \mu_{U, W}$ is $\mu_{U, \beta}^F$ tilted by a Gaussian positive cosine transform, Lemma 2.4 applies to $\mu$. The linear form $2L$ has a flow of energy $4 E_U(f_L) \le 4\varepsilon^2$, with $2\varepsilon \le \beta / 2 < \beta / \sqrt{2}$, so $\mathbb{E}_\mu[e^{2L}] \le \exp(8\varepsilon^2 / \beta^2)$. Since $8\varepsilon^2 / \beta^2 \le 1/2$ and $e^u - 1 \le 2u$ on $[0, 1/2]$ (as $e^{1/2} < 2$),
$$
\mathbb{E}_\mu\bigl[(e^L - 1)^2\bigr] = \mathbb{E}_\mu[e^{2L}] - 2\mathbb{E}_\mu[e^L] + 1 \le \mathbb{E}_\mu[e^{2L}] - 1 \le \frac{16}{\beta^2}\varepsilon^2.
$$
By Cauchy–Schwarz and Lemma 2.4, $|\mathbb{E}_{\mu_L}[X]| = |\mathbb{E}_\mu[X(e^L - 1)]| / \mathbb{E}_\mu[e^L] \le \sqrt{2 E_X / \beta^2} \cdot \frac{4}{\beta}\varepsilon$. For the second moment, since $\mathbb{E}_\mu[e^L] \ge 1$,
$$
\mathbb{E}_{\mu_L}[X^2] - \mathbb{E}_\mu[X^2] \le \mathbb{E}_\mu[X^2(e^L - 1)] \le \bigl(\mathbb{E}_\mu[X^4]\bigr)^{1/2} \bigl(\mathbb{E}_\mu[(e^L - 1)^2]\bigr)^{1/2}.
$$
By (29) with $q = 4$, $\mathbb{E}_\mu[X^4] \le 2e \cdot 24 \cdot (2 E_X / \beta^2)^2 = 192 e\, E_X^2 / \beta^4$. Since $\sqrt{192 e} < \sqrt{576} = 24$ (as $e < 3$) and $24 \times 4 = 96 < 100$, (65) follows. $\square$

**Proposition 5.8 (Vanishing reach).**
*In the setting of this section (with $\sigma^2(\beta) > 0$), define $\varepsilon_{\mathrm{ext}} := (C_{\mathrm{anc}} \lambda^2 \ell^2 \sum_{d \in \mathcal{P}_\ell} |d|\, d_*^2)^{1/2}$, where $d_* := |d_n|^{-1}\sum_{x \in d_n \cap V_{\mathrm{ext}}} h_x$. Then for every fixed $\lambda \ge 1$, $\lim_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}[\varepsilon_{\mathrm{ext}}^2] = 0$, and*
$$
\lim_{\lambda \to \infty} \limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{P}}_{n, W}\bigl(V_{\mathrm{ext}} \cap n[-r_0, r_0]^2 \ne \emptyset\bigr) = 0.
\tag{66}
$$

*Proof.* Put $C_0 := 2048 / \beta^2$ and $r := \gamma_0 \in (0, 1/20)$. Fix $\delta \in (0, \gamma_0 / 4)$ small enough that $\frac{\sigma^2}{2\pi}\log(\gamma_0 / \delta) \ge C_0 + 2$. Choose a finite family $\mathcal{B}_{\mathrm{in}}$ of closed $\delta \times \delta$ squares centred on $\partial [-r_1, r_1]^2$ whose union contains $\{z \in \mathbb{R}^2 : |\|z\|_\infty - r_1| \le \delta / 4\}$ (by placing centres along each side of $\partial [-r_1, r_1]^2$ spaced by at most $\delta / 2$, including the corners), and similarly a finite family $\mathcal{B}_{\mathrm{out}}$ of closed $\delta \times \delta$ squares centred on $\partial [-r_4, r_4]^2$ whose union contains $\{z \in \mathbb{R}^2 : |\|z\|_\infty - r_4| \le \delta / 4\}$. For each $A \in \mathcal{B}_{\mathrm{in}} \cup \mathcal{B}_{\mathrm{out}}$, put $A_n := F_n \cap (nA)$, $\rho_{A, n} := |A_n|^{-1}\mathbf{1}_{A_n}$, $\rho_A := |A|^{-1}\mathbf{1}_A$, and $h_A := (h, \rho_{A, n})$.

By definition of $\gamma_0$ and $\delta < \gamma_0 / 4$, each $A \in \mathcal{B}_{\mathrm{in}} \cup \mathcal{B}_{\mathrm{out}}$ has centre at Euclidean (and $\ell_\infty$) distance at least $4\gamma_0$ from $K \cup \partial D$, and lies at $\ell_\infty$-distance at least $3\gamma_0$ from $K$ and from $F \setminus D$; moreover, $\mathrm{dist}_\infty(B, I) \ge 3\gamma_0$ for all $B \in \mathcal{B}_{\mathrm{in}}$ and $I \in \mathcal{B}_{\mathrm{out}}$, with $B \subset (-r_2, r_2)^2$ and $I \subset F \setminus [-r_3, r_3]^2$. For $n \ge 10/\delta$, $|A_n| \ge \frac{1}{2}\delta^2 n^2$, and since a nearest-neighbour step changes $\|x\|_\infty / n$ by at most $1/n < \delta / 4$, every nearest-neighbour path from $S_0$ to $n[-r_0, r_0]^2$ meets $B_n$ for some $B \in \mathcal{B}_{\mathrm{in}}$, and every nearest-neighbour path from $S_0$ to any $B_n$ ($B \in \mathcal{B}_{\mathrm{in}}$) meets $I_n$ for some $I \in \mathcal{B}_{\mathrm{out}}$.

Fix $\lambda \ge 1$, take $\ell \le r / 4$, and let $n \ge \max(10/\ell, 10/\delta)$. For every $A \in \mathcal{B}_{\mathrm{in}} \cup \mathcal{B}_{\mathrm{out}}$, put $v_A := \mathbb{E}_{n, W}[h_A^2]$. By Lemma 5.1(b) and (48), $\lim_{n \to \infty} v_A = \langle \rho_A, T_{\ell, \lambda}^{-1} \rho_A \rangle \ge C_0 + 2$, so $v_A \ge C_0 + 1$ for all sufficiently large $n$ (at fixed $\ell, \lambda$).

Define the tilt-energy quantities: for $V_{\mathrm{ext}}$ (with $d_* = \sum_{C : C \cap S_0 \ne \emptyset} \sigma_C M_C(\rho_{d, n})$, since $K$ is disjoint from $S_0/n$ and every nonzero vertex of $V_{\mathrm{ext}}$ belongs to a cluster meeting $S_0$), recall $\varepsilon_{\mathrm{ext}} = (C_{\mathrm{anc}} \lambda^2 \ell^2 \sum_{d \in \mathcal{P}_\ell} |d| d_*^2)^{1/2}$; for each $C \in \mathcal{C}(\xi)$, set $\varepsilon_C := (C_{\mathrm{anc}} \lambda^2 \ell^2 \sum_{d \in \mathcal{P}_\ell} |d| M_C(\rho_{d, n})^2)^{1/2}$; and set $E_2 := \sum_{C : \mathrm{diam}_\infty(C) \ge r} \varepsilon_C^2$. By Jensen's inequality over the probability weights $|d|/|K|$, (61) (with $E_{\rho_{d, n} - u_n} \le 23 D_\ell^2$), and Lemma 5.1(a),
$$
\limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}[\varepsilon_{\mathrm{ext}}^2] \le C_{\lambda}\, \ell^2 D_\ell^2, \qquad
\limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}[E_2^2] \le C_{\lambda}\, \ell^4 D_\ell^4,
\tag{67}
$$
for all sufficiently small $\ell$ (where $C_\lambda$ depends on $\lambda, \beta, K$ and not on $\ell$). Since $\ell D_\ell \to 0$ as $\ell \downarrow 0$, the first bound in (67) proves the first claim of the proposition.

*Step 1: First variance deficit.* Fix $B \in \mathcal{B}_{\mathrm{in}}$ and write $h_B = e_B + h_B^U$ for $V = V_{\mathrm{ext}}$, $U = F_n \setminus V$, where $e_B := |B_n|^{-1}\sum_{x \in B_n \cap V} h_x = \sum_{C : C \cap S_0 \ne \emptyset} \sigma_C M_C(\rho_{B, n})$ and $h_B^U := |B_n|^{-1}\sum_{x \in B_n \cap U} h_x$. Note that $S_0$ is connected with $\mathrm{diam}_\infty(S_0) = 4 \ge 1$, and every vertex of $V$ is connected in $V$ to $S_0$. Hence Lemma 5.3(a) gives $E_U(\rho_{B, n}) \le \frac{1000}{\delta^2}$, and Lemma 5.3(b) gives $E_U(f_L) \le \varepsilon_{\mathrm{ext}}^2$ (for $L$ in (52), since $d_* = 0$ unless $V \cap d_n \ne \emptyset$). Because $\mu_{U, W}$ is $\mathbb{P}_{n, W}$ conditioned on $\{h|_V = 0\}$, (19) gives $\mathbb{E}_{\mu_{U, W}}[(h_B^U)^2] \le v_B$; if $V \cap B_n \ne \emptyset$, Lemmas 2.4 and 5.3(b) (since $4\delta < \gamma_0 < 4$) give $\mathbb{E}_{\mu_{U, W}}[(h_B^U)^2] \le C_0 \le v_B - 1$. Thus $\mathbb{E}_{\mu_{U, W}}[(h_B^U)^2] \le v_B - \mathbf{1}_{\{V \cap B_n \ne \emptyset\}}$. Conditioning on $\mathcal{F}_{\mathrm{ext}} := (V_{\mathrm{ext}}, h_{V_{\mathrm{ext}}}, \omega_{E_{\mathrm{int}}(V_{\mathrm{ext}})})$ via Lemma 5.2(c), on $\{\varepsilon_{\mathrm{ext}} \le \beta / 4\}$ Lemma 5.7 gives
$$
\widetilde{\mathbb{E}}_{n, W}[h_B^2 \mid \mathcal{F}_{\mathrm{ext}}] = e_B^2 + 2 e_B \mathbb{E}_{\mu_L}[h_B^U] + \mathbb{E}_{\mu_L}[(h_B^U)^2] \le e_B^2 + v_B - \mathbf{1}_{\{V \cap B_n \ne \emptyset\}} + C_{\beta, \delta}\, \varepsilon_{\mathrm{ext}}(1 + |e_B|).
$$
Splitting $v_B = \widetilde{\mathbb{E}}_{n, W}[h_B^2 \mathbf{1}_{\{\varepsilon_{\mathrm{ext}} \le \beta/4\}}] + \widetilde{\mathbb{E}}_{n, W}[h_B^2 \mathbf{1}_{\{\varepsilon_{\mathrm{ext}} > \beta/4\}}]$ and using $v_B \mathbf{1}_{\{\varepsilon_{\mathrm{ext}} \le \beta/4\}} \le v_B$ and $\mathbf{1}_{\{V \cap B_n \ne \emptyset\}} \le \mathbf{1}_{\{V \cap B_n \ne \emptyset,\, \varepsilon_{\mathrm{ext}} \le \beta/4\}} + \mathbf{1}_{\{\varepsilon_{\mathrm{ext}} > \beta/4\}}$, we obtain
$$
\widetilde{\mathbb{P}}_{n, W}(V_{\mathrm{ext}} \cap B_n \ne \emptyset) \le \widetilde{\mathbb{E}}_{n, W}[e_B^2] + C_{\beta, \delta}\, \widetilde{\mathbb{E}}_{n, W}\bigl[\varepsilon_{\mathrm{ext}}(1 + |e_B|)\bigr] + \widetilde{\mathbb{E}}_{n, W}\bigl[(h_B^2 + 1)\mathbf{1}_{\{\varepsilon_{\mathrm{ext}} > \beta/4\}}\bigr].
$$
By Cauchy–Schwarz, $\mathbf{1}_{\{\varepsilon_{\mathrm{ext}} > \beta/4\}} \le \frac{4}{\beta}\varepsilon_{\mathrm{ext}}$, (67), (61) (for $e_B^2$), and Lemma 5.1(b) (for $h_B^4$), the last two terms vanish as $n \to \infty$ and then $\ell \downarrow 0$. Every cluster $C$ meeting both $S_0$ and $B_n$ has $\mathrm{diam}_\infty(C) \ge 3\gamma_0 > r$. Applying Lemma 5.6(a) (at threshold $r$) to $G = e_B^2$ (whose second moments under $\sigma$ and $\sigma'$ are bounded by (61) at $p = 4$) gives
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{P}}_{n, W}(V_{\mathrm{ext}} \cap B_n \ne \emptyset) \le \limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{C : C \cap S_0 \ne \emptyset} M_C(\rho_{B, n})^2\right].
\tag{68}
$$

*Step 2: Second (size-biased) variance deficit.* Fix $B \in \mathcal{B}_{\mathrm{in}}$ and $I \in \mathcal{B}_{\mathrm{out}}$. For each $x \in B_n$, since $\mathbb{P}_{n, W} \in \mathcal{L}$, (21) gives $v_I\, \mathbb{E}_{n, W}[|h_x|] \le \mathbb{E}_{n, W}[|h_x| h_I^2]$ (both finite at fixed $n$). On $\{h_x \ne 0\}$, condition on $\mathcal{F}_x := (C(x), h_{C(x)}, \omega_{E_{\mathrm{int}}(C(x))}) = (V, h_V, \omega_V)$ via Lemma 5.2(c), and write $h_I = e_I + h_I^U$ with $|e_I| = M_V(\rho_{I, n})$ (as $h$ has constant sign on $V$). As in Step 1, $\mathbb{E}_{\mu_{U, W}}[(h_I^U)^2] \le v_I - \mathbf{1}_{\{V \cap I_n \ne \emptyset\}}$ (if $V \cap I_n \ne \emptyset$, then since $x \in V \cap B_n$, $\mathrm{diam}_\infty(V) \ge 3\gamma_0 > 4\delta$, so Lemma 5.3(b) applies). If $V$ meets no $d_n$, then $L \equiv 0$ and $\varepsilon_V = 0$, so $\widetilde{\mathbb{E}}_{n, W}[h_I^2 \mid \mathcal{F}_x] \le M_V(\rho_{I, n})^2 + v_I - \mathbf{1}_{\{V \cap I_n \ne \emptyset\}}$. If $V$ meets some $d_n$, then since $x \in B_n$, $\mathrm{diam}_\infty(V) \ge 3\gamma_0 > r \ge 4\ell$, so Lemma 5.3(a)–(b) gives $E_U(\rho_{I, n}) \le \frac{1000}{r \delta^2}$ and $E_U(f_L) \le \varepsilon_V^2$ (as $|d_*| = M_V(\rho_{d, n})$). Hence on $\{\varepsilon_V \le \beta / 4\}$, Lemma 5.7 yields
$$
\widetilde{\mathbb{E}}_{n, W}[h_I^2 \mid \mathcal{F}_x] \le M_V(\rho_{I, n})^2 + v_I - \mathbf{1}_{\{V \cap I_n \ne \emptyset\}} + C_{\beta, r, \delta}\, \varepsilon_V \bigl(1 + M_V(\rho_{I, n})\bigr),
$$
which also holds when $\varepsilon_V = 0$. Multiplying by $|h_x|$ (which is $\mathcal{F}_x$-measurable and vanishes when $h_x = 0$), splitting on $\{\varepsilon_{C(x)} \le \beta/4\}$ versus $\{\varepsilon_{C(x)} > \beta/4\}$, subtracting the finite quantity $v_I\, \mathbb{E}_{n, W}[|h_x|]$, and averaging over $x \in B_n$ (using $|B_n|^{-1}\sum_{x \in B_n,\, h_x \ne 0} |h_x| \mathbf{1}_{\{C(x) = C\}} = M_C(\rho_{B, n})$ and $\mathbf{1}_{\{\varepsilon_C > \beta/4\}} \le \frac{4}{\beta}\varepsilon_C$), we obtain
$$
\widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{C : C \cap I_n \ne \emptyset} M_C(\rho_{B, n})\right]
\le \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{C \in \mathcal{M}} M_C(\rho_{B, n}) M_C(\rho_{I, n})^2\right]
+ C'_{\beta, r, \delta}\, \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{C \in \mathcal{M}} M_C(\rho_{B, n}) \varepsilon_C \bigl(1 + M_C(\rho_{I, n}) + h_I^2\bigr)\right],
$$
where $\mathcal{M} := \{C \in \mathcal{C}(\xi) : \mathrm{diam}_\infty(C) \ge r\}$ (every $C$ with $M_C(\rho_{B, n}) > 0$ and either $M_C(\rho_{I, n}) > 0$ or $\varepsilon_C > 0$ lies in $\mathcal{M}$). Since $\sup_{C \in \mathcal{M}} M_C(\rho_{I, n}) \le Q_I^{1/2}$ and $\sum_{C \in \mathcal{M}} M_C(\rho_{B, n}) \varepsilon_C \le Q_B^{1/2} E_2^{1/2}$, Hölder's inequality with exponents $(4, 4, 2)$ bounds the last expectation by
$$
\bigl(\widetilde{\mathbb{E}}_{n, W}[Q_B^2]\bigr)^{1/4} \bigl(\widetilde{\mathbb{E}}_{n, W}[E_2^2]\bigr)^{1/4} \bigl(\widetilde{\mathbb{E}}_{n, W}[(1 + Q_I^{1/2} + h_I^2)^2]\bigr)^{1/2},
$$
which vanishes as $n \to \infty$ and then $\ell \downarrow 0$ by (67), (61), and Lemma 5.1(b).

*Step 3: Passing to $\lambda \to \infty$.* For any $M > 0$, using $y^2 \le M y + y^3 / M$ ($y \ge 0$) and $\sum_{C \in \mathcal{M}} M_C(\rho_{B, n}) M_C(\rho_{I, n})^3 \le Q_I \sum_{C \in \mathcal{M}} M_C(\rho_{B, n}) M_C(\rho_{I, n}) \le Q_B^{1/2} Q_I^{3/2}$, Hölder's inequality with exponents $(4, 4/3)$ and Lemma 5.6(b) give
$$
\limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{E}}_{n, W}\!\left[\sum_{C : C \cap I_n \ne \emptyset} M_C(\rho_{B, n})\right]
\le M \langle \rho_B, T_\lambda^{-1} \rho_I \rangle_{L^2(F)} + \frac{C_{B, I}}{M},
$$
where $C_{B, I} := 3 \langle \rho_B, T_1^{-1} \rho_B \rangle^{1/2} \langle \rho_I, T_1^{-1} \rho_I \rangle^{3/2}$ is independent of $\lambda \ge 1$. Letting $\lambda \to \infty$ (using Lemma 5.1(c)) and then $M \to \infty$ shows that this iterated limit is $0$ for every $B \in \mathcal{B}_{\mathrm{in}}$ and $I \in \mathcal{B}_{\mathrm{out}}$.

Next, every cluster $C$ meeting both $S_0$ and $B_n$ lies in $\mathcal{M}$ and meets $I_n$ for some $I \in \mathcal{B}_{\mathrm{out}}$. Using $y^2 \le M y + y^4 / M^2$ ($y \ge 0$) and $\sum_{C \in \mathcal{M}} M_C(\rho_{B, n})^4 \le Q_B^2$, we have
$$
\sum_{C : C \cap S_0 \ne \emptyset} M_C(\rho_{B, n})^2 \le M \sum_{I \in \mathcal{B}_{\mathrm{out}}} \sum_{C : C \cap I_n \ne \emptyset} M_C(\rho_{B, n}) + \frac{1}{M^2} Q_B^2.
$$
Substituting into (68), applying (64), taking $\limsup_{\lambda \to \infty}$, and then letting $M \to \infty$ gives $\lim_{\lambda \to \infty} \limsup_{\ell \downarrow 0} \limsup_{n \to \infty} \widetilde{\mathbb{P}}_{n, W}(V_{\mathrm{ext}} \cap B_n \ne \emptyset) = 0$ for each $B \in \mathcal{B}_{\mathrm{in}}$. A union bound over the finite set $\mathcal{B}_{\mathrm{in}}$ proves (66). $\square$

---

## 6. Proofs of Theorems 1.1, 1.2, and 1.3

### 6.1. Discrete Dirichlet Green-energy convergence

Let $A_{Q_n} : \mathbb{R}^{Q_n} \to \mathbb{R}^{Q_n}$ be the Dirichlet graph Laplacian on $Q_n = \{-(n - 1), \dots, n - 1\}^2$, given by $(A_{Q_n} v)_x = \sum_{y \sim x} (v_x - v_y)$ with $v = 0$ outside $Q_n$.

**Lemma 6.1 (Dirichlet Green-energy limit).**
*For every $n \ge 1$, the smallest eigenvalue of $A_{Q_n}$ is at least $2 / n^2$. For every $f \in C_c^\infty(D)$, setting $f_n(x) := n^{-2} f(x/n)$ on $Q_n$,*
$$
\lim_{n \to \infty} (f_n, A_{Q_n}^{-1} f_n) = \mathcal{E}_D(f).
\tag{69}
$$

*Proof.* For $k = (k_1, k_2) \in \mathbb{Z}_{\ge 1}^2$, set $e_k(z) := \sin(\frac{\pi k_1(z_1 + 1)}{2})\sin(\frac{\pi k_2(z_2 + 1)}{2})$ on $D = (-1, 1)^2$ and $\mu_k := \frac{\pi^2}{4}(k_1^2 + k_2^2)$. Then $\{e_k\}_{k \in \mathbb{Z}_{\ge 1}^2}$ is an orthonormal basis of $L^2(D)$ with $e_k \in H_0^1(D)$ and $-\Delta e_k = \mu_k e_k$. With $\hat f_k := \int_D f e_k$, the series $u_f = \sum_{k \in \mathbb{Z}_{\ge 1}^2} \mu_k^{-1} \hat f_k e_k$ converges in $H_0^1(D)$ and satisfies $\int_D \nabla u_f \cdot \nabla v = \int_D f v$ for all $v \in H_0^1(D)$, so $\mathcal{E}_D(f) = \int_D |\nabla u_f|^2 = \sum_{k \in \mathbb{Z}_{\ge 1}^2} \hat f_k^2 / \mu_k$.

On $Q_n$, for $k \in \{1, \dots, 2n - 1\}^2$, put $\psi_{k, n}(x) := n^{-1} e_k(x/n)$. Since $e_k(x/n) = 0$ when $x_1 = \pm n$ or $x_2 = \pm n$, the 1D identity $2\sin(\frac{\pi r j}{2n}) - \sin(\frac{\pi r(j - 1)}{2n}) - \sin(\frac{\pi r(j + 1)}{2n}) = 4\sin^2(\frac{\pi r}{4n})\sin(\frac{\pi r j}{2n})$ ($j = x_i + n \in \{1, \dots, 2n - 1\}$) shows that $A_{Q_n} \psi_{k, n} = \lambda_{k, n} \psi_{k, n}$ with
$$
\lambda_{k, n} = 4\sin^2\!\left(\frac{\pi k_1}{4n}\right) + 4\sin^2\!\left(\frac{\pi k_2}{4n}\right) \ge \frac{k_1^2 + k_2^2}{n^2} \ge \frac{2}{n^2},
$$
using $\sin \theta \ge \frac{2}{\pi}\theta$ on $[0, \pi/2]$. Moreover, for $1 \le r \le 2n - 1$, $\sum_{j=1}^{2n-1} \sin^2(\frac{\pi r j}{2n}) = \frac{1}{2}\sum_{j=0}^{2n-1}(1 - \cos(\frac{\pi r j}{n})) = n$ (since $e^{i\pi r / n} \ne 1$ and $e^{2\pi i r} = 1$), and the $2n - 1$ 1D eigenvalues are distinct, so $\{\psi_{k, n}\}$ is an orthonormal eigenbasis of $A_{Q_n}$. Setting $\hat f_{k, n} := n (f_n, \psi_{k, n}) = n^{-2}\sum_{x \in Q_n} f(x/n) e_k(x/n)$, we have $(f_n, A_{Q_n}^{-1} f_n) = \sum_{k \in \{1, \dots, 2n - 1\}^2} \hat f_{k, n}^2 / (n^2 \lambda_{k, n})$. For each fixed $k$, $\hat f_{k, n} \to \hat f_k$ (Riemann sum) and $n^2 \lambda_{k, n} \to \mu_k$. For any $K \ge 1$, Parseval gives
$$
\sum_{|k| > K} \frac{\hat f_{k, n}^2}{n^2 \lambda_{k, n}} \le \frac{1}{K^2} \sum_k \hat f_{k, n}^2 = \frac{1}{K^2}\, n^{-2} \sum_{x \in Q_n} f(x/n)^2 \le \frac{4 \|f\|_\infty^2}{K^2}.
$$
Letting $n \to \infty$ and then $K \to \infty$ yields (69). $\square$

### 6.2. Proof of Theorem 1.1

Existence of $\sigma^2(\beta) \in [0, (2\sinh^2(\beta/2))^{-1}]$ and $(2\sinh^2(\beta/2))^{-1} < 2/\beta^2$ follow from Proposition 3.1.

*Proof of (1).* Fix $\beta > 0$ and write $\sigma^2 := \sigma^2(\beta)$. First let $g \in C_c^\infty(D)$, choose $r_0 \in (0, 1)$ with $\mathrm{supp}(g) \subset (-r_0, r_0)^2$, and put $X_n := (h, A_{Q_n} g(\cdot/n))$ (for $n$ large enough that $\mathrm{dist}_\infty(\mathrm{supp}(g), \partial [-r_0, r_0]^2) > 2/n$, so that $\mathrm{supp}(A_{F_n} g(\cdot/n)) \subset n[-r_0, r_0]^2 \subset Q_n$ and $A_{F_n} g(\cdot/n) = A_{Q_n} g(\cdot/n)$). Note that $\mu_{n, \beta}$ is $\mu_{F_n, \beta}^{\mathrm{free}}$ (pinned at a vertex of $S_0 = F_n \setminus Q_n$) conditioned on $\{h|_{S_0} = 0\}$. Hence (19) and Theorem 3.2(1) (since $F_n$ is admissible for $F = [-2, 2]^2$) show that $\mathbb{E}_{\mu_{n, \beta}}[e^{X_n}] < \infty$ for all sufficiently large $n$ and
$$
\limsup_{n \to \infty} \log \mathbb{E}_{\mu_{n, \beta}}[e^{X_n}] \le \lim_{n \to \infty} \log \mathbb{E}_{\mu_{F_n, \beta}^{\mathrm{free}}}[e^{X_n}] = \frac{\sigma^2}{2}\int_D |\nabla g|^2.
\tag{70}
$$
We claim that $\liminf_{n \to \infty} \mathrm{Var}_{\mu_{n, \beta}}(X_n) \ge \sigma^2 \int_D |\nabla g|^2$. If $\sigma^2 = 0$, this is trivial. Assume $\sigma^2 > 0$, and adopt the setup of Section 5 for this $r_0$. For $\lambda \ge 1$, $\ell \le \gamma_0 / 4$, and sufficiently large $n$, let $\mathcal{F}_{\mathrm{ext}} := (V_{\mathrm{ext}}, h_{V_{\mathrm{ext}}}, \omega_{E_{\mathrm{int}}(V_{\mathrm{ext}})})$ and $\mathcal{G}_n := \{V_{\mathrm{ext}} \cap n[-r_0, r_0]^2 = \emptyset \text{ and } \varepsilon_{\mathrm{ext}} \le \beta / 4\}$, with $\varepsilon_{\mathrm{ext}}$ as in Proposition 5.8 (so $\mathcal{G}_n$ is $\mathcal{F}_{\mathrm{ext}}$-measurable). On $\mathcal{G}_n$, putting $U := F_n \setminus V_{\mathrm{ext}} \subset Q_n$, the observable $X_n$ depends only on $h_U$, and $w = \nabla g(\cdot/n)$ is a flow for $A_{F_n} g(\cdot/n)$ in $U$ of energy $(g(\cdot/n), A_{F_n} g(\cdot/n)) \le C_g$, so $E_U(A_{F_n} g(\cdot/n)) \le C_g$. Moreover, dropping the Gaussian band penalty in $\mu_{U, W}$ and then dropping the zero pins on $Q_n \setminus U$ (since $\mu_{U, \beta}^F = \mu_{U, \beta}$ is $\mu_{n, \beta}$ conditioned on $\{h|_{Q_n \setminus U} = 0\}$), (19) gives $\mathbb{E}_{\mu_{U, W}}[X_n^2] \le \mathrm{Var}_{\mu_{U, \beta}}(X_n) \le \mathrm{Var}_{\mu_{n, \beta}}(X_n)$. By Lemmas 5.2(c), 5.3(b) (which gives $E_U(f_L) \le \varepsilon_{\mathrm{ext}}^2$ for $L$ in (52), since $S_0$ is connected with $\mathrm{diam}_\infty(S_0) = 4 \ge 1$ and every vertex of $V_{\mathrm{ext}}$ is connected in $V_{\mathrm{ext}}$ to $S_0$), and 5.7, on $\mathcal{G}_n$ we have $\widetilde{\mathbb{E}}_{n, W}[X_n^2 \mid \mathcal{F}_{\mathrm{ext}}] \le \mathrm{Var}_{\mu_{n, \beta}}(X_n) + C_{\beta, g}\, \varepsilon_{\mathrm{ext}}$. Bounding the complement $\mathcal{G}_n^c$ by Cauchy–Schwarz gives
$$
\mathrm{Var}_{\mu_{n, \beta}}(X_n) \ge \mathbb{E}_{n, W}[X_n^2] - C_{\beta, g}\, \widetilde{\mathbb{E}}_{n, W}[\varepsilon_{\mathrm{ext}}] - \bigl(\mathbb{E}_{n, W}[X_n^4]\bigr)^{1/2} \widetilde{\mathbb{P}}_{n, W}(\mathcal{G}_n^c)^{1/2}.
$$
Note $\widetilde{\mathbb{P}}_{n, W}(\mathcal{G}_n^c) \le \widetilde{\mathbb{P}}_{n, W}(V_{\mathrm{ext}} \cap n[-r_0, r_0]^2 \ne \emptyset) + \frac{16}{\beta^2}\widetilde{\mathbb{E}}_{n, W}[\varepsilon_{\mathrm{ext}}^2]$. Taking $\liminf_{n \to \infty}$ via (47), then sending $\ell \downarrow 0$ (using the first claim of Proposition 5.8 and Cauchy–Schwarz, as the left-hand side is independent of $\ell$ and $\lambda$), and finally sending $\lambda \to \infty$ (using (66)), we obtain $\liminf_{n \to \infty} \mathrm{Var}_{\mu_{n, \beta}}(X_n) \ge \sigma^2 \int_D |\nabla g|^2$. Combining with (18) and (70) gives $\lim_{n \to \infty} \log \mathbb{E}_{\mu_{n, \beta}}[e^{X_n}] = \frac{\sigma^2}{2}\int_D |\nabla g|^2$ for every $g \in C_c^\infty(D)$ (and hence for $t X_n$ by replacing $g$ with $t g$).

Now let $f \in C_c^\infty(D)$, put $f_n(x) := n^{-2} f(x/n)$ on $Q_n$, and let $u_f \in H_0^1(D)$ solve $-\Delta u_f = f$. Choose a sequence $g_j \in C_c^\infty(D)$ with $\delta_j := \|\nabla(u_f - g_j)\|_{L^2(D)} \to 0$, and put $X_{j, n} := (h, A_{Q_n} g_j(\cdot/n))$ and $r_{j, n} := f_n - A_{Q_n} g_j(\cdot/n)$. For each fixed $j$, Lemma 6.1 and Riemann summation give
$$
(r_{j, n}, A_{Q_n}^{-1} r_{j, n}) = (f_n, A_{Q_n}^{-1} f_n) - 2(f_n, g_j(\cdot/n)) + (g_j(\cdot/n), A_{Q_n} g_j(\cdot/n))
\xrightarrow{n \to \infty} \int_D |\nabla u_f|^2 - 2\int_D f g_j + \int_D |\nabla g_j|^2 = \delta_j^2,
$$
since $\int_D f g_j = \int_D \nabla u_f \cdot \nabla g_j$. Since $\sigma^2 \int_D |\nabla g_j|^2 \to \sigma^2 \mathcal{E}_D(f)$, Lemma 2.6(b) yields (5), and Lemma 2.6(a) yields (6) and convergence of all moments. Joint convergence in distribution and in all mixed moments follows by applying (5) to real linear combinations $\sum_i c_i f_i$ (Cramér–Wold) and uniform integrability from the bounded exponential moments.

*Proof of (2).* If $\sigma^2(\beta) = 0$, Proposition 4.5 gives $v(\beta) < \infty$, so $\beta \notin R$. Conversely, suppose $\beta \notin R$, so $C_0 := v(\beta) = \sup_{n \ge 1} \mathrm{Var}_{\mu_{n, \beta}}[h_0] < \infty$. For every $n \ge 1$ and $x \in Q_n$, we have $Q_n \subset x + Q_{2n}$, so $\mu_{n, \beta}$ is $\mu_{x + Q_{2n}, \beta}$ conditioned on $\{h = 0 \text{ on } (x + Q_{2n}) \setminus Q_n\}$. By (19) and translation invariance, $\mathbb{E}_{\mu_{n, \beta}}[h_x^2] \le \mathbb{E}_{\mu_{2n, \beta}}[h_0^2] \le C_0$. For any $f \in C_c^\infty(D)$, Minkowski's inequality gives $\mathrm{Var}_{\mu_{n, \beta}}(H_n(f)) \le C_0 (n^{-2}\sum_{x \in Q_n} |f(x/n)|)^2 \to C_0 \|f\|_{L^1(D)}^2$; by part (1), $\sigma^2(\beta)\mathcal{E}_D(f) \le C_0 \|f\|_{L^1(D)}^2$. Pick $\rho \in C_c^\infty(\{|z| < 1\})$ with $\rho \ge 0$ and $\int \rho = 1$, and set $f_\delta(z) := \delta^{-2}\rho(z/\delta)$ for $\delta \in (0, 1/4)$. Then $\|f_\delta\|_{L^1(D)} = 1$. Testing against the Lipschitz compactly supported function $v_\delta(z) := (\log(\frac{1/2}{\max(|z|, \delta)}))_+ \in H_0^1(D)$ gives $\int_D f_\delta v_\delta = \log(\frac{1}{2\delta})$ and $\int_D |\nabla v_\delta|^2 = 2\pi \log(\frac{1}{2\delta})$, so by Cauchy–Schwarz, $\mathcal{E}_D(f_\delta) = \int_D |\nabla u_{f_\delta}|^2 \ge (\int_D \nabla u_{f_\delta} \cdot \nabla v_\delta)^2 / \int_D |\nabla v_\delta|^2 = \frac{1}{2\pi}\log(\frac{1}{2\delta}) \to \infty$ as $\delta \downarrow 0$. Hence $\sigma^2(\beta) = 0$. Thus $\sigma^2(\beta) > 0 \iff \beta \in R$, and (7) follows from Corollary 4.4 and Proposition 3.1.

*Proof of (3).* We verify the hypotheses of [2, Theorems 2.5 and 2.7] (numbering of arXiv:2101.05139v2): $(\mathbb{Z}^2, \mathbb{Z}^2)$ is a shift-invariant planar graph of maximum degree $m = 4$ ([2, Definition 2.1]); $V_{xy}(z) := |z|$ is convex, symmetric, has $\sum_{z \in \mathbb{Z}} e^{-\beta |z|} < \infty$ for all $\beta > 0$, is Lipschitz ($||z + 1| - |z|| = 1 \le 1$), and is super-Gaussian ($V^{(2)}(0) = 2$ and $V^{(2)}(k) = 0$ for all $k \ge 1$, nonincreasing on $\mathbb{Z}_{\ge 0}$), and $H_\Lambda(\phi) = \sum_{xy \in E(\Lambda)} |\phi_y - \phi_x|$ sums over undirected edges with at least one endpoint in $\Lambda$ ([2, Definition 2.3]); thus $\gamma_{Q_n}(\cdot, 0) = \mu_{n, \beta}$ ([2, Definition 2.4]). By [2, Theorem 2.5], the set $\mathcal{G}_L$ of shift-invariant Gibbs measures is empty for every $0 < \beta \le (\log 2)/4$, and since $\bigcup_{n \ge 1} \bigcap_{k \ge n} Q_k = \mathbb{Z}^2$ and $\mathbb{E}_{\mu_{n, \beta}}[h_0] = 0$, [2, Theorem 2.7] gives $v(\beta) = \lim_{n \to \infty} \mathbb{E}_{\mu_{n, \beta}}[h_0^2] = \infty$. Hence $(0, (\log 2)/4] \subset R$ and $\beta_R \ge (\log 2)/4$.

On the other hand, if $\beta \in R$, then (7) implies $\frac{2}{\pi} \le \frac{1}{2\sinh^2(\beta/2)}$, i.e., $\sinh(\beta/2) \le \sqrt{\pi}/2$, so $\beta \le 2\operatorname{arsinh}(\sqrt{\pi}/2)$. This proves (8). Since $\sigma^2$ is nonincreasing and $R = \{\beta > 0 : \sigma^2(\beta) > 0\}$, we have $(0, \beta_R) \subset R \subset (0, \beta_R]$. For every $\beta \in (0, \beta_R)$, $\sigma^2(\beta) \ge 2/\pi$ by (7); by upper semicontinuity (Proposition 3.1), $\sigma^2(\beta_R) \ge \limsup_{\beta \uparrow \beta_R} \sigma^2(\beta) \ge 2/\pi > 0$. Therefore $\beta_R \in R$ and $R = (0, \beta_R]$. $\square$

### 6.3. Proof of Theorem 1.2

Part (1) follows from Proposition 3.1 and Theorem 1.1(3). For part (2), let $0 < \beta_1 < \beta_2 \le \beta_R$. By Theorem 1.1, $\sigma^2(\beta_1), \sigma^2(\beta_2) > 0$. Taking reciprocals in (38) yields
$$
\frac{1}{\sigma^2(\beta_2)} - \frac{1}{\sigma^2(\beta_1)} \ge \frac{1}{K} = \frac{\beta_2 (\beta_2 - \beta_1)^2}{2\beta_2 - \beta_1} > \frac{(\beta_2 - \beta_1)^2}{2},
$$
since $0 < 2\beta_2 - \beta_1 < 2\beta_2$. In particular $\sigma^2$ is strictly decreasing on $(0, \beta_R]$, and taking $\beta_2 = \beta_R$ gives $\sigma^2(\beta_1) > \sigma^2(\beta_R) \ge 2/\pi$ for all $\beta_1 \in (0, \beta_R)$.

For part (3), $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta)$ ($k \in \mathbb{Z}_{\ge 1}$) is proved in Proposition 3.1. For any $\beta \in (0, \beta_R]$, set $k := \lfloor \beta_R / \beta \rfloor \ge 1$. Then $k\beta \le \beta_R$, so monotonicity and Theorem 1.1(3) give $\sigma^2(\beta) \ge k^2 \sigma^2(k\beta) \ge k^2 \sigma^2(\beta_R) \ge k^2 \frac{2}{\pi}$. Since $\lfloor x \rfloor > x/2$ for every $x \ge 1$ (if $1 \le x < 2$, $\lfloor x \rfloor = 1 > x/2$; if $x \ge 2$, $\lfloor x \rfloor > x - 1 \ge x/2$), (10) follows. Finally, put $L_0 := \sup_{\beta > 0} \beta^2 \sigma^2(\beta)$. By Proposition 3.1, $\beta^2 \sigma^2(\beta) < 2$ for all $\beta > 0$, so $L_0 \le 2$; evaluating at $\beta = \beta_R$ and using (8) gives $L_0 \ge \beta_R^2 \sigma^2(\beta_R) \ge \frac{2}{\pi}\beta_R^2 \ge \frac{(\log 2)^2}{8\pi}$. Fix any $\beta_1 > 0$. For $\beta \in (0, \beta_1)$, put $k := \lfloor \beta_1 / \beta \rfloor \ge 1$, so $k\beta \le \beta_1 < (k + 1)\beta$. Then
$$
\beta^2 \sigma^2(\beta) \ge (k\beta)^2 \sigma^2(k\beta) \ge \left(\frac{k\beta}{\beta_1}\right)^2 \beta_1^2 \sigma^2(\beta_1) \ge \left(\frac{k}{k + 1}\right)^2 \beta_1^2 \sigma^2(\beta_1).
$$
Since $k \to \infty$ as $\beta \downarrow 0$, $\liminf_{\beta \downarrow 0} \beta^2 \sigma^2(\beta) \ge \beta_1^2 \sigma^2(\beta_1)$. Taking the supremum over $\beta_1 > 0$ gives $\lim_{\beta \downarrow 0} \beta^2 \sigma^2(\beta) = L_0$. $\square$

### 6.4. Proof of Theorem 1.3

Fix $\beta > 0$ and write $\sigma^2 := \sigma^2(\beta)$. For any finite $\Lambda_1 \subset \Lambda_2 \subset \mathbb{Z}^2$, $\mu_{\Lambda_1, \beta}$ is $\mu_{\Lambda_2, \beta}$ conditioned on $\{h|_{\Lambda_2 \setminus \Lambda_1} = 0\}$. Hence for any finitely supported real function $\xi : \mathbb{Z}^2 \times \{1, 2\} \to \mathbb{R}$, writing $\langle \xi, \nabla h \rangle := \sum_{x, j} \xi_{x, j}(h_{x + e_j} - h_x)$, Lemma 2.2(b)–(c) implies that $\Lambda \mapsto \mathbb{E}_{\mu_{\Lambda, \beta}}[e^{i\langle \xi, \nabla h \rangle}] = \mathbb{E}_{\mu_{\Lambda, \beta}}[\cos\langle \xi, \nabla h \rangle] \in (0, 1]$ is nonincreasing in $\Lambda$. Put
$$
\phi_\infty(\xi) := \inf_{\Lambda \subset \mathbb{Z}^2 \text{ finite}} \mathbb{E}_{\mu_{\Lambda, \beta}}\bigl[e^{i\langle \xi, \nabla h \rangle}\bigr] \in [0, 1].
$$
For any sequence $(\Lambda_k)$ of finite sets with $\bigcup_{k \ge 1} \bigcap_{j \ge k} \Lambda_j = \mathbb{Z}^2$ and any finite $\Lambda_0 \subset \mathbb{Z}^2$, we have $\Lambda_0 \subset \Lambda_k$ for all sufficiently large $k$, so $\phi_\infty(\xi) \le \liminf_k \mathbb{E}_{\mu_{\Lambda_k, \beta}}[e^{i\langle \xi, \nabla h \rangle}] \le \limsup_k \mathbb{E}_{\mu_{\Lambda_k, \beta}}[e^{i\langle \xi, \nabla h \rangle}] \le \mathbb{E}_{\mu_{\Lambda_0, \beta}}[e^{i\langle \xi, \nabla h \rangle}]$. Taking the infimum over $\Lambda_0$ gives $\lim_{k \to \infty} \mathbb{E}_{\mu_{\Lambda_k, \beta}}[e^{i\langle \xi, \nabla h \rangle}] = \phi_\infty(\xi)$.

By Lemma 2.4, $\mathrm{Var}_{\mu_{\Lambda, \beta}}(\langle \xi, \nabla h \rangle) \le \frac{2}{\beta^2}\sum_{x, j} \xi_{x, j}^2$ for every finite $\Lambda$ (edges outside $E(\Lambda)$ have $\nabla_e h = 0$). Using $0 \le 1 - \cos u \le u^2 / 2$, we get $0 \le 1 - \phi_\infty(\xi) \le \frac{1}{\beta^2}\sum_{x, j} \xi_{x, j}^2$, so $\phi_\infty$ is continuous at $0$ on every finite-coordinate subspace. By Lévy's continuity theorem, for every finite subset $S \subset \mathbb{Z}^2 \times \{1, 2\}$, the law of $(\nabla h)|_S$ under $\mu_{\Lambda_k, \beta}$ converges weakly to a unique probability measure on $\mathbb{Z}^S$ (independent of $(\Lambda_k)$). These marginals are consistent, so Kolmogorov's extension theorem yields a unique probability measure $\nu_\beta^{\mathrm{grad}}$ on $\mathbb{Z}^{\mathbb{Z}^2 \times \{1, 2\}}$ to which the law of $\nabla h$ under $\mu_{\Lambda_k, \beta}$ converges weakly in the product topology. Every lattice isometry $\tau$ of $\mathbb{Z}^2$ maps $\mu_{\Lambda, \beta}$ to $\mu_{\tau(\Lambda), \beta}$ and permutes the collection of finite subsets of $\mathbb{Z}^2$, so the infimum formula gives invariance of $\nu_\beta^{\mathrm{grad}}$ under $\tau$ (acting on oriented increments as $(\tau_* \nabla h)_{x, j} = h_{\tau^{-1}(x + e_j)} - h_{\tau^{-1}(x)}$); sign-reversal invariance follows from $h \stackrel{d}{=} -h$ under each $\mu_{\Lambda, \beta}$. For every unit plaquette, the curl-free relation $(h_{x + e_1} - h_x) + (h_{x + e_1 + e_2} - h_{x + e_1}) - (h_{x + e_1 + e_2} - h_{x + e_2}) - (h_{x + e_2} - h_x) = 0$ is a closed cylinder event of probability $1$ under every $\mu_{\Lambda_k, \beta}$, hence holds $\nu_\beta^{\mathrm{grad}}$-a.s. on all (countably many) plaquettes. Thus $h_x - h_0$ is unambiguously defined by summing along any lattice path from $0$ to $x$, and since $\sum_x w_{n, f}(x) = 0$, $I_n(f) = \sum_x w_{n, f}(x)(h_x - h_0) = (h, w_{n, f})$ under every $\mu_{\Lambda, \beta}$ and is a finite linear combination of $\nabla h$ under $\nu_\beta^{\mathrm{grad}}$.

Now fix $f \in C_c^\infty(\mathbb{R}^2)$ with $\int_{\mathbb{R}^2} f = 0$ and $t \in \mathbb{R}$. If $f \equiv 0$, (12) is trivial; assume $f \not\equiv 0$, and pick $R_0 \ge 1$ with $\mathrm{supp}(f) \subset (-R_0, R_0)^2$. Fix any integer $R \ge 6 R_0$, and for $n \ge 2$ put $\widehat B_{R, n} := \{-Rn, \dots, Rn\}^2$, so $\mathrm{supp}(w_{n, f}) \subset Q_{Rn} \subset \widehat B_{R, n}$. For any integer $k > Rn$, $\mu_{Q_{Rn}, \beta}$ is obtained from $\mu_{Q_k, \beta}$ by pinning $Q_k \setminus Q_{Rn}$ to $0$, while $\mu_{Q_k, \beta}$ is obtained from $\mu_{\{-k, \dots, k\}^2, \beta}^{\mathrm{free}}$ (pinned at a boundary vertex) by pinning its boundary to $0$. By (19) and Lemma 2.3(a) (cutting $\{-k, \dots, k\}^2$ to retain $E_{\mathrm{int}}(\widehat B_{R, n})$, since $\sum_x w_{n, f}(x) = 0$), for every $\theta \in \mathbb{R}$,
$$
\mathbb{E}_{\mu_{Q_{Rn}, \beta}}\bigl[e^{\theta I_n(f)}\bigr] \le \mathbb{E}_{\mu_{Q_k, \beta}}\bigl[e^{\theta I_n(f)}\bigr] \le \mathbb{E}_{\mu_{\widehat B_{R, n}, \beta}^{\mathrm{free}}}\bigl[e^{\theta I_n(f)}\bigr].
\tag{71}
$$
Writing $\|\nabla f\|_\infty := \sup_{z \in \mathbb{R}^2} |\nabla f(z)|$, since $|y - z| \le \frac{3\sqrt{2}}{2n} < \frac{3}{n}$ for $y \in x/n + [-1/(2n), 1/(2n)]^2$ and $z \in x/n + [0, 1/n)^2$, we have $|n^2 w_{n, f}(x) - f(z)| \le 3\|\nabla f\|_\infty / n$, so the scaled density $\tilde w_{n, f}$ converges to $f$ in $L^2(\mathbb{R}^2)$. By Theorem 3.2(2) applied to $\widehat B_{R, n}$ (admissible for $B_R' := [-R, R]^2$) at $\theta = \pm 2t$ and $\theta = t$, for all sufficiently large $n$ the right-hand side of (71) is finite at $\theta = \pm 2t$. Hence $(e^{t I_n(f)})_{k > Rn}$ is uniformly integrable under $\mu_{Q_k, \beta}$, so letting $k \to \infty$ gives $\mathbb{E}_{\nu_\beta^{\mathrm{grad}}}[e^{t I_n(f)}] = \lim_{k \to \infty} \mathbb{E}_{\mu_{Q_k, \beta}}[e^{t I_n(f)}] < \infty$ and
$$
\mathbb{E}_{\mu_{Q_{Rn}, \beta}}\bigl[e^{t I_n(f)}\bigr] \le \mathbb{E}_{\nu_\beta^{\mathrm{grad}}}\bigl[e^{t I_n(f)}\bigr] \le \mathbb{E}_{\mu_{\widehat B_{R, n}, \beta}^{\mathrm{free}}}\bigl[e^{t I_n(f)}\bigr].
$$
On the left-hand side, put $f_R(z) := R^2 f(Rz) \in C_c^\infty(D)$ and $f_{R, n}(x) := (Rn)^{-2} f_R(x/(Rn)) = n^{-2} f(x/n)$. Then $|w_{n, f}(x) - f_{R, n}(x)| \le \|\nabla f\|_\infty n^{-3}$ on $Q_{Rn}$, so Lemma 6.1 (applied to $Q_{Rn}$) gives $(w_{n, f} - f_{R, n}, A_{Q_{Rn}}^{-1}(w_{n, f} - f_{R, n})) \le \frac{(Rn)^2}{2} \cdot (2Rn)^2 \|\nabla f\|_\infty^2 n^{-6} = O_R(n^{-2}) \to 0$. By Theorem 1.1(1) and Lemma 2.4, $\mathrm{Var}_{\mu_{Q_{Rn}, \beta}}(I_n(f)) \to \sigma^2 \mathcal{E}_D(f_R) = \sigma^2 \mathcal{E}_{(-R, R)^2}(f)$ (where $\mathcal{E}_{(-R, R)^2}(f) := \int_{(-R, R)^2} |\nabla u_{f, R}|^2$ for the $H_0^1((-R, R)^2)$ solution of $-\Delta u_{f, R} = f$, since $z \mapsto u_{f, R}(Rz)$ solves $-\Delta \tilde u = f_R$ in $D$). Using (18) on the left and Theorem 3.2(2) on the right, we obtain for every integer $R \ge 6 R_0$:
$$
\frac{\sigma^2 t^2}{2}\, \mathcal{E}_{(-R, R)^2}(f)
\le \liminf_{n \to \infty} \log \mathbb{E}_{\nu_\beta^{\mathrm{grad}}}\bigl[e^{t I_n(f)}\bigr]
\le \limsup_{n \to \infty} \log \mathbb{E}_{\nu_\beta^{\mathrm{grad}}}\bigl[e^{t I_n(f)}\bigr]
\le \frac{\sigma^2 t^2}{2}\, \langle f, (-\Delta_{B_R', N})^{-1} f \rangle_{L^2(B_R')}.
\tag{72}
$$

Finally, set $u(x) := \frac{1}{2\pi}\int_{\mathbb{R}^2} \log\frac{1}{|x - y|}\, f(y)\, dy$. Then $u \in C^\infty(\mathbb{R}^2)$ satisfies $-\Delta u = f$. Because $\int f = 0$ and $\mathrm{supp}(f) \subset (-R_0, R_0)^2$, for $|x| \ge 2\sqrt{2} R_0$ we have $u(x) = -\frac{1}{2\pi}\int f(y)\log\frac{|x - y|}{|x|}\, dy = O(|x|^{-1})$ and $\nabla u(x) = -\frac{1}{2\pi}\int f(y)(\frac{x - y}{|x - y|^2} - \frac{x}{|x|^2})\, dy = O(|x|^{-2})$. Integrating by parts on $\{|x| < \rho\}$ and letting $\rho \to \infty$ gives $E_\infty := \int_{\mathbb{R}^2} |\nabla u|^2 = \int_{\mathbb{R}^2} f u = \frac{1}{2\pi}\iint f(x)\log\frac{1}{|x - y|}\, f(y)\, dx\, dy \in (0, \infty)$ (strictly positive since $-\Delta u = f \not\equiv 0$). Fix $\chi \in C_c^\infty((-1, 1)^2)$ with $0 \le \chi \le 1$ and $\chi \equiv 1$ on $[-1/2, 1/2]^2$, and put $v_R(x) := \chi(x/R) u(x) \in C_c^\infty((-R, R)^2)$. Then $\int f v_R = E_\infty$ and $\|\nabla v_R\|_{L^2} \le \|\nabla u\|_{L^2} + R^{-1}\|u\, \nabla\chi(\cdot/R)\|_{L^2} \le E_\infty^{1/2} + C_f R^{-1}$, so $\mathcal{E}_{(-R, R)^2}(f) \ge E_\infty^2 / \|\nabla v_R\|_{L^2}^2 \to E_\infty$ as $R \to \infty$. On the Neumann side, for any $v \in C^1(B_R')$ with $\int_{B_R'} v = 0$, integration by parts gives $\int_{B_R'} f v = \int_{B_R'} \nabla u \cdot \nabla v - \int_{\partial B_R'} (\partial_\nu u)\, v\, ds$. Rescaling $\tilde v(z) := v(Rz)$ on $[-1, 1]^2$ (so $\int_{[-1, 1]^2} \tilde v = 0$), averaging $\tilde v(1, z_2) = \tilde v(s, z_2) + \int_s^1 \partial_1 \tilde v(r, z_2)\, dr$ over $s \in [-1, 1]$ (and similarly on the other three faces) together with Cauchy–Schwarz and Neumann Poincaré on $[-1, 1]^2$ gives $\int_{\partial [-1, 1]^2} |\tilde v|\, ds \le C \|\nabla \tilde v\|_{L^2([-1, 1]^2)} = C \|\nabla v\|_{L^2(B_R')}$, hence $\int_{\partial B_R'} |v|\, ds \le C R \|\nabla v\|_{L^2(B_R')}$. Since $|\partial_\nu u| \le C_f R^{-2}$ on $\partial B_R'$, we get $|\int_{B_R'} f v| \le (E_\infty^{1/2} + C'_f R^{-1})\|\nabla v\|_{L^2(B_R')}$. By density of $C^1(B_R')$ in $H^1(B_R')$ (e.g., finite Neumann cosine sums), $\langle f, (-\Delta_{B_R', N})^{-1} f \rangle_{L^2(B_R')} \le (E_\infty^{1/2} + C'_f R^{-1})^2 \to E_\infty$ as $R \to \infty$. Letting $R \to \infty$ in (72) proves (12), and Lemma 2.6(a) gives convergence in distribution and in all moments. $\square$

---

## References

1. P. Lammers, *A dichotomy theory for the height functions of the BKT transition*, arXiv:2211.14365v4 (25 July 2026), preprint. (Cited for context and model notation only; not used in the proofs.)
2. P. Lammers and S. Ott, *Delocalisation and absolute-value-FKG in the solid-on-solid model*, arXiv:2101.05139v2 (24 April 2023); published in *Probab. Theory Relat. Fields* 188, 63–87 (2024), doi:10.1007/s00440-023-01202-y. (Definitions 2.1–2.4 and Theorems 2.5 and 2.7 verified against arXiv:2101.05139v2; sole external theorems used, only for $(0, (\log 2)/4] \subset R$.)
3. D. van Engelenburg and M. Lis, *On the duality between height functions and continuous spin models*, arXiv:2303.08596v1 (15 March 2023); published in *Probab. Math. Phys.* 6, 1291–1325 (2025), doi:10.2140/pmp.2025.6.1291. (Cited for context only.)
4. R. Bauerschmidt, J. Park, and P.-F. Rodriguez, *The discrete Gaussian model, I. Renormalisation group flow at high temperature*, arXiv:2202.02286v2 (5 September 2023); published in *Ann. Probab.* 52, 1253–1359 (2024), doi:10.1214/23-AOP1658. (Cited for context only.)
5. OpenAI, *BKT universality for height and planar spin fields*, github.com/openai/math, 24 September 2026, unrefereed preprint. (Cited for methodological attribution of the strategy of Sections 2–3.3; not invoked logically.)
6. S. Ott and F. Schweiger, *Quantitative delocalization for solid-on-solid models at high temperature and arbitrary tilt*, arXiv:2505.16804v2 (4 September 2025), preprint. (Cited for context only.)
7. S. Armstrong and W. Wu, *The scaling limit of the continuous solid-on-solid model*, arXiv:2310.13630v2 (23 October 2023), preprint. (Cited for context only.)
