# Transferable Conformal-Map Resummation Rule for Eight-Site Hubbard Pair Responses (PC-90831)

## 1. Statement of the result and scope

This package provides a positive solution to Physics Commons problem **PC-90831** (`OpenRSI-Foundation/physics-commons` issue #6839): a single Python procedure `train(instances) -> rule` (`rule.py`, matching the `transfer.py` interface) that takes order-10 exact fixed-density interaction series and predicts the uniform d-wave (`d`) and finite-momentum $(0, \pi)$ (`q`) pair responses at $U = 6t$ across both eight-site Hubbard clusters (`rect` and `tilt`), when every continuous parameter calibrated against $U > 0$ response values is learned exclusively from the *other* cluster of `dev.json`.

### Claimed scope

- **Full problem (at $U = 6t$, 20% relative tolerance):** **Claimed and verified.** Passes all thresholds on the official files (`dev.json`: `25/27` `rect -> tilt`, `27/27` `tilt -> rect`; `fresh.json`: `12/12` and `12/12`; `aniso.json`: `11/12` and `12/12`) and clears every acceptance bar on the first try on two brand-new 100%-blind 24-per-cluster `make.py` draws generated *after* `rule.py` was frozen: `24/24` and `24/24` on random ($t_y = 1$, `seed = 2026`, bar $\ge 22/24$), and `22/24` and `23/24` on anisotropic ($t_y \in [0.7, 0.9]$, `seed = 2027`, bar $\ge 20/24$) (Table 3).
- **Further result — 1% multiplicative coefficient noise (100 draws, `score.py` protocol):** **Claimed and verified.** Reaches `87.3%` (`rect -> tilt`) and `98.8%` (`tilt -> rect`) on `dev.json`, `99.7%` and `99.8%` on `fresh.json`, `91.5%` and `99.8%` on `aniso.json`, and clears every 1%-noise acceptance bar on the brand-new blind 24-per-cluster draws: `99.8%` (`23.96/24`) and `98.8%` (`23.71/24`) on random (bar $\ge 22/24 = 91.7\%$), and `91.0%` (`21.84/24`) and `97.2%` (`23.32/24`) on anisotropic (bar $\ge 20/24 = 83.3\%$) (Table 3).
- **Additional diagnostics ($U = 4t$ and unseen $U = 8t$):** At $U = 4t$, achieves `25/27` and `27/27` on `dev.json` and `48/48` (`100%`) across `fresh.json` and `aniso.json`. At unseen $U = 8t$ (`Cluster.exact(8)`), channel `d` alone maintains strong cross-cluster generalization (`46/48` on `fresh` + `aniso`, `24/24` fresh, `22/24` aniso), while channel `q` reaches `12/12` on `fresh rect -> tilt` and `aniso tilt -> rect` but drops to `6/12` on `fresh tilt -> rect` and `7/12` on `aniso rect -> tilt`; thus full transfer at $U = 8t$ is **not** claimed.
- **Further result — 3% tolerance stretch goal:** **Not achieved** (median relative errors at $U = 6t$ are roughly 6%–14%).

### Development and blind-evaluation protocol

To prevent overfitting to held-out data, the rule was developed in two explicitly separated stages:

1. **Stage 1 (strictly on `dev.json`, before reading `fresh.json` or `aniso.json`):** We developed the power-transformed, Parseval-scaled Koebe conformal rule ($s = +1$, $K = 6$, order $N_d = 10$ for `d` and $N_q = 6$ for `q`) solely on `dev.json`, froze that first candidate, and evaluated it blind on `fresh.json` and `aniso.json`. On channel `d`, that first blind test passed **48 of 48** (`12/12` on every split, `99.2%–100.0%` under 1% noise). On channel `q`, it passed `12/12` on both `fresh.json` directions and `12/12` on `aniso.json` `tilt -> rect`, but failed on `aniso.json` `rect -> tilt` (`3/12`) because breaking $C_4$ symmetry ($t_y < 1$) on `tilt` drives $c_2(q)/c_0(q)$ positive (up to $+0.096$), causing order-6 resummations of $\log q$ to overshoot.
2. **Stage 2 (channel `q` redesign, freeze, and 100%-blind 24-per-cluster certification):** Keeping channel `d` **completely unchanged**, we replaced channel `q` with the canonical imaginary-cut endpoint ($s = -1$) and an algebraic decay prefactor $(1 - w)^\alpha$ at integer order $N_q = 2$ (choosing integer orders using the three supplied datasets is explicitly permitted by Condition 1 of PC-90831). We then froze `rule.py` (SHA-256 `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909`) and only *after* freezing generated two brand-new 48-instance datasets (24 random per cluster with `seed = 2026`, and 24 anisotropic per cluster with `seed = 2027`) using the exact `make.py` sampling distribution and evaluated the frozen `rule.py` once without modification.

---

## 2. Mathematical definition of the resummation rule

Both channels are canonical special cases of the two-parameter conformal family studied in PC-90831,

$$\phi_{s, c}(w) = \frac{c w}{(1 - w)(1 - s w)},$$

evaluated at its two pure-integer endpoints $s = +1$ (negative-axis slit plane, Koebe map) and $s = -1$ (symmetric imaginary-axis cuts), summed as pole-free polynomials in $w$ rather than rational Padé approximants.

### 2.1 Channel `d`: power-transformed, Parseval-scaled Koebe map ($s = +1$, $K = 6$, $N_d = 10$)

Given the exact series coefficients $c_0, c_1, \dots, c_{10}$ of $d(U) = \sum_{k=0}^{10} c_k U^k$ (with $c_0 > 0$) and two real calibration parameters $(\gamma, f) \in (-\infty, 0] \times (0, 4]$ learned by `train`:

1. **Normalized generalized inverse susceptibility.** Form the normalized series $a(U) := \sum_{k=0}^{10} a_k U^k$ with $a_k := c_k / c_0$ ($a_0 = 1$), and compute the truncated power-transformed series $g(U) = \sum_{k=0}^{10} g_k U^k$ via

   $$g(U) := \begin{cases} a(U)^\gamma \bmod U^{11}, & \gamma < 0, \\ \log a(U) \bmod U^{11}, & \gamma = 0. \end{cases}$$

   Explicitly, $g_0 = 1$ and $k g_k = \sum_{j=1}^k (j\gamma - (k - j)) a_j g_{k - j}$ for $\gamma < 0$, while $g_0 = 0$ and $m g_m = m a_m - \sum_{k=1}^{m-1} k g_k a_{m - k}$ for $\gamma = 0$. The physical sign restriction $\gamma \le 0$ reflects susceptibility positivity ($\chi_d(U) > 0$) and strong-coupling suppression: raising $d/c_0$ to a negative power turns a decaying susceptibility into a smoothly growing generalized inverse susceptibility, preventing sign flips.

2. **Instance-adaptive $L_2$ Parseval radius ($K = 6$).** Define $R = R_6(g) > 0$ as the unique positive root of

   $$P_6(g; R) := \sum_{k=1}^{6} g_k^2 R^{2k} = 1$$

   (with the degenerate fallback $R = 1$ only if $g_1 = \dots = g_6 = 0$). By Parseval's theorem, $R_6(g)$ is the unique radius at which the truncated polynomial $g_6(U) - g_6(0) = \sum_{k=1}^6 g_k U^k$ has unit root-mean-square variation on the circle $\lvert U \rvert = R$:

   $$\frac{1}{2\pi} \int_0^{2\pi} \lvert g_6(R e^{i\theta}) - g_6(0) \rvert^2 \, d\theta = \sum_{k=1}^{6} g_k^2 R^{2k} = 1.$$

   Unlike ratio tests or Padé pole locations, $R_6(g)$ is an everywhere smooth, strictly positive, pole-free function of $(g_1, \dots, g_6)$ that requires no clustering heuristics and responds smoothly even if individual coefficients (such as $c_1$ on `tilt`) vanish.

3. **Koebe conformal map ($s = +1$) and power inversion ($N_d = 10$).** Set the instance-dependent map scale $c := f R_6(g)$. The bound $f \le 4$ is the pure geometric condition that the Koebe branch point $U = -c/4$ lies on or inside the Parseval disk $\lvert U \rvert \le R_6(g)$. Substitute $U = \phi_{+1, c}(w) = \frac{c w}{(1 - w)^2}$ into $g(U)$ to obtain the mapped series $\tilde{g}(w) = \sum_{k=0}^{10} \tilde{g}_k w^k$ via

   $$\tilde{g}_k = \sum_{j=0}^{k} M^{(+1)}_{k, j} c^j g_j, \qquad M^{(+1)}_{k, j} = \begin{cases} \delta_{k, 0}, & j = 0, \\ \binom{k + j - 1}{2 j - 1}, & 1 \le j \le k. \end{cases}$$

   Evaluate at $w(U) = \frac{\sqrt{1 + 4 U / c} - 1}{\sqrt{1 + 4 U / c} + 1} \in [0, 1)$ (for $U \ge 0$), forming $V(U) := \sum_{k=0}^{10} \tilde{g}_k w(U)^k$, and invert the transformation:

   $$\hat{d}(U) := \begin{cases} c_0 \exp\!\bigl(\frac{1}{\gamma} \log V(U)\bigr) = c_0 V(U)^{1/\gamma}, & \gamma < 0 \text{ and } V(U) > 0, \\ c_0 \exp(V(U)), & \gamma = 0. \end{cases}$$

### 2.2 Channel `q`: imaginary-cut conformal map with algebraic decay prefactor ($s = -1$, $N_q = 2$)

Given the series coefficients $c_0, c_1, c_2$ of $q(U) = \sum_{k=0}^{10} c_k U^k$ and two real calibration parameters $(\alpha, a) \in [0, \infty) \times (0, \infty)$ learned by `train`:

Use the $s = -1$ endpoint $U = \phi_{-1, 2a}(w) = \frac{2 a w}{1 - w^2}$, which maps the open unit disk $\mathbb{D}$ onto $\mathbb{C} \setminus (\pm i [a, \infty))$ with real inverse

$$w(U) = \frac{U}{a + \sqrt{a^2 + U^2}} \in [0, 1) \qquad (U \ge 0).$$

Because $1 - w(U) = a / U + O(a^2 / U^2)$ as $U \to +\infty$, multiplying a polynomial in $w$ by $(1 - w)^\alpha$ ($\alpha \ge 0$) enforces algebraic strong-coupling decay $O(U^{-\alpha})$. Defining $h(w) := (1 - w)^{-\alpha} q(U(w)) / c_0 \bmod w^{N_q + 1}$ at order $N_q = 2$, the resummation estimate is

$$\hat{q}(U) := c_0 (1 - w(U))^\alpha \sum_{k=0}^{2} h_k w(U)^k.$$

As proved in Lemma 4 below, at $N_q = 2$ this collapses to the exact three-term positive-weight linear form

$$\hat{q}(U) = (1 - w)^\alpha \left[ \left(1 + \alpha w + \frac{\alpha(\alpha + 1)}{2} w^2\right) c_0 + 2 a w (1 + \alpha w) c_1 + 4 a^2 w^2 c_2 \right].$$

### 2.3 Deterministic minimax bias-plus-noise calibration (`train`)

Given a single cluster's training instances $\{(c^{(i)}, y^{(i)}(4), y^{(i)}(6))\}_{i=1}^M$, each channel's two parameters $\theta$ ($\theta_d = (\gamma, f)$ on $[-10, 0] \times [0.05, 4]$, $\theta_q = (\alpha, a)$ on $[0, 10] \times [0.05, 100]$) are fitted independently and deterministically by minimizing the worst-case combined log-bias and first-order multiplicative 1%-noise sensitivity ($\sigma := 0.01$, the exact noise level stated in PC-90831) summed over $U = 6$ and $U = 4$:

$$\mathcal{L}(\theta) := \max_{1 \le i \le M} \sqrt{\left(\log \frac{\hat{f}_i(6; \theta)}{y_i(6)}\right)^2 + \bigl(\sigma \kappa_i(6; \theta)\bigr)^2} + \max_{1 \le i \le M} \sqrt{\left(\log \frac{\hat{f}_i(4; \theta)}{y_i(4)}\right)^2 + \bigl(\sigma \kappa_i(4; \theta)\bigr)^2},$$

where $\kappa_i(U; \theta) := \left(\sum_{m} \left(c^{(i)}_m \frac{\partial \log \hat{f}_i(U; \theta)}{\partial c^{(i)}_m}\right)^2\right)^{1/2}$ is the exact analytic first-order multiplicative noise amplification factor (Lemma 5). Non-positive or non-finite predictions receive a barrier penalty strictly larger than all feasible losses.

The minimization uses a deterministic coarse grid (41 $\times$ 32 for `d`; 41 $\times$ 41 for `q`, uniform in $\gamma$ or $\alpha$ and in $\log f$ or $\log a$) followed by deterministic Nelder–Mead refinement (plus an explicit 1D polish along the $\gamma = 0$ boundary for `d`). As verified in Section 4, every learned optimum lies strictly in the interior of the search box and is invariant to grid doubling and tolerance tightening to $< 10^{-3}$.

---

## 3. Analytic properties and proofs

### Lemma 1 (Conformal maps, exact re-expansion matrices, and convergence region)

1. For any $c > 0$, $\phi_{+1, c}(w) = \frac{c w}{(1 - w)^2}$ maps the open unit disk $\mathbb{D} = \{\lvert w \rvert < 1\}$ biholomorphically onto $\mathbb{C} \setminus (-\infty, -c/4]$, with positive real inverse $w(U) = \frac{\sqrt{1 + 4 U / c} - 1}{\sqrt{1 + 4 U / c} + 1} \in [0, 1)$ on $[0, \infty)$. For all integers $k \ge j \ge 1$,

   $$[w^k] \left(\frac{w}{(1 - w)^2}\right)^j = \binom{k + j - 1}{2 j - 1}.$$

2. For any $a > 0$, $\phi_{-1, 2a}(w) = \frac{2 a w}{1 - w^2}$ maps $\mathbb{D}$ biholomorphically onto $\mathbb{C} \setminus (\pm i[a, \infty))$, with positive real inverse $w(U) = \frac{U}{a + \sqrt{a^2 + U^2}} \in [0, 1)$ on $[0, \infty)$ satisfying $1 - w(U) = \frac{a}{U} + O(a^2 / U^2)$ as $U \to +\infty$. For all integers $k \ge j \ge 1$,

   $$[w^k] \left(\frac{2 w}{1 - w^2}\right)^j = \begin{cases} 2^j \binom{\frac{k + j}{2} - 1}{j - 1}, & k \equiv j \pmod{2}, \\ 0, & k \not\equiv j \pmod{2}. \end{cases}$$

3. *(Honest convergence-disk remark for $s = +1$.)* Let $U_b = \rho_b e^{i\theta_b} \in \mathbb{C} \setminus (-\infty, 0]$ ($\rho_b > 0$, $\theta_b \in (-\pi, \pi)$) and $U_0 > 0$. In the small-$c$ limit $c \to 0^+$, the Koebe condition $\lvert w(U_b) \rvert > w(U_0)$ holds if and only if

   $$\frac{2 \rho_b^2}{\rho_b + \operatorname{Re} U_b} > U_0.$$

*Proof.*
1. Write $\frac{\phi_{+1, c}(w)}{c} = \frac{1}{4}\left(\frac{1 + w}{1 - w}\right)^2 - \frac{1}{4}$. The Möbius transformation $z = \frac{1 + w}{1 - w}$ maps $\mathbb{D}$ conformally onto the open right half-plane $\{\operatorname{Re} z > 0\}$, and $z \mapsto z^2$ maps $\{\operatorname{Re} z > 0\}$ conformally onto $\mathbb{C} \setminus (-\infty, 0]$. Scaling by $c/4$ and shifting by $-c/4$ gives the image $\mathbb{C} \setminus (-\infty, -c/4]$. Solving $\left(\frac{1 + w}{1 - w}\right)^2 = 1 + 4 U / c$ on $U \ge 0$ with $\frac{1 + w}{1 - w} = \sqrt{1 + 4 U / c} =: r \ge 1$ gives $w = (r - 1)/(r + 1) \in [0, 1)$. Expanding $(1 - w)^{-2j} = \sum_{m=0}^{\infty} \binom{m + 2 j - 1}{2 j - 1} w^m$ and setting $k = m + j$ yields $[w^k] w^j (1 - w)^{-2j} = \binom{k + j - 1}{2 j - 1}$.
2. For $s = -1$, write $z := \frac{1 + w}{1 - w}$ ($\operatorname{Re} z > 0$ for $w \in \mathbb{D}$), so $w = \frac{z - 1}{z + 1}$ and $\frac{2 w}{1 - w^2} = \frac{1}{2}(z - z^{-1})$. The Joukowsky map $z \mapsto \frac{1}{2}(z - z^{-1})$ is injective on $\{\operatorname{Re} z > 0\}$ (since $z_1 - z_1^{-1} = z_2 - z_2^{-1} \implies (z_1 - z_2)(1 + (z_1 z_2)^{-1}) = 0$, while $\operatorname{Re} z_1, \operatorname{Re} z_2 > 0$ implies $z_1 z_2 \notin (-\infty, 0]$, so $z_1 = z_2$) and maps the boundary $i\mathbb{R}$ onto $\pm i[1, \infty)$ while mapping $(0, \infty)$ onto $(-\infty, \infty)$, hence maps $\{\operatorname{Re} z > 0\}$ conformally onto $\mathbb{C} \setminus (\pm i[1, \infty))$. Solving $U w^2 + 2 a w - U = 0$ for $w \in [0, 1)$ gives $w(U) = (\sqrt{a^2 + U^2} - a)/U = U / (a + \sqrt{a^2 + U^2})$, whence $1 - w(U) = (a + \sqrt{a^2 + U^2} - U)/(a + \sqrt{a^2 + U^2}) = \frac{a}{U} + O(a^2 / U^2)$. Expanding $(1 - w^2)^{-j} = \sum_{m=0}^{\infty} \binom{m + j - 1}{j - 1} w^{2m}$ and setting $k = j + 2 m$ gives the exact re-expansion matrix.
3. With $\zeta := \sqrt{1 + 4 U / c}$ ($\operatorname{Re} \zeta > 0$), $w = (\zeta - 1)/(\zeta + 1)$ satisfies

   $$\frac{1 + \lvert w \rvert^2}{1 - \lvert w \rvert^2} = \frac{\lvert \zeta + 1 \rvert^2 + \lvert \zeta - 1 \rvert^2}{4 \operatorname{Re} \zeta} = \frac{\lvert \zeta \rvert^2 + 1}{2 \operatorname{Re} \zeta}.$$

   Because $x \mapsto (1 + x^2)/(1 - x^2)$ is strictly increasing on $[0, 1)$, $\lvert w(U_b) \rvert > w(U_0)$ is equivalent to $\left(\frac{\lvert \zeta_b \rvert^2 + 1}{2 \operatorname{Re} \zeta_b}\right)^2 > \left(\frac{\zeta_0^2 + 1}{2 \zeta_0}\right)^2$. Using $\lvert \zeta_b \rvert^2 = \sqrt{(1 + 4\rho_b \cos\theta_b / c)^2 + (4\rho_b \sin\theta_b / c)^2} = \frac{4\rho_b}{c} + \cos\theta_b + O(c)$ and $4(\operatorname{Re}\zeta_b)^2 = 2(\lvert \zeta_b \rvert^2 + \operatorname{Re}(\zeta_b^2)) = \frac{8\rho_b(1 + \cos\theta_b)}{c}\bigl(1 + \frac{c}{4\rho_b} + O(c^2)\bigr)$ together with $\left(\frac{\zeta_0^2 + 1}{2\zeta_0}\right)^2 = \frac{(1 + 2 U_0 / c)^2}{1 + 4 U_0 / c} = \frac{U_0}{c} + \frac{3}{4} + O(c)$, we obtain as $c \to 0^+$:

   $$\left(\frac{\lvert \zeta_b \rvert^2 + 1}{2 \operatorname{Re} \zeta_b}\right)^2 - \left(\frac{\zeta_0^2 + 1}{2 \zeta_0}\right)^2 = \frac{1}{c}\left(\frac{2\rho_b^2}{\rho_b + \operatorname{Re} U_b} - U_0\right) + \frac{\cos\theta_b - 1}{4(1 + \cos\theta_b)} + O(c).$$

   Hence if $\frac{2\rho_b^2}{\rho_b + \operatorname{Re} U_b} > U_0$, the difference is $+\infty$ as $c \to 0^+$; if it is strictly less than $U_0$, the difference is $-\infty$; and on the equality boundary $\frac{2\rho_b^2}{\rho_b + \operatorname{Re} U_b} = U_0$, the $O(1)$ term $\frac{\cos\theta_b - 1}{4(1 + \cos\theta_b)}$ is strictly negative for every $\theta_b \in (-\pi, \pi) \setminus \{0\}$ (while for $\theta_b = 0$, $U_b = \rho_b > 0$ already gives $\lvert w(U_b) \rvert = w(U_0)$). Therefore $\lvert w(U_b) \rvert > w(U_0)$ holds for all sufficiently small $c > 0$ if and only if $\frac{2\rho_b^2}{\rho_b + \operatorname{Re} U_b} > U_0$. $\square$

*(Physical implication of part 3.)* For the nearest branch points of $\mu(U)$ reported in `branch.txt` ($U_b = 0.136340 \pm 2.020749 i$ on `rect` and $U_b = -0.146081 \pm 1.031281 i$ on `tilt`), $\frac{2\rho_b^2}{\rho_b + \operatorname{Re} U_b}$ equals $3.80$ (`rect`) and $2.42$ (`tilt`) (or $3.79$ and $2.43$ using the two-decimal rounded values $0.14 \pm 2.02 i$ and $-0.15 \pm 1.03 i$), both strictly below $U_0 = 6$. Thus $U = 6$ lies **outside** the asymptotic convergence disk of any Koebe map for these clusters; our order-10 Koebe rule works as a pole-free, noise-regularized finite-order analytic continuation rather than an asymptotically convergent $N \to \infty$ series at $U = 6$.

### Lemma 2 (Existence, uniqueness, and exact bracketing of the $L_2$ Parseval radius)

Let $K \ge 1$ and $(g_1, \dots, g_K) \in \mathbb{R}^K \setminus \{0\}$. Set $H := \min_{1 \le k \le K,\, g_k \ne 0} \lvert g_k \rvert^{-1/k} > 0$. Then $P_K(g; R) = \sum_{k=1}^K g_k^2 R^{2k} = 1$ has a unique positive root $R_K(g)$, and it satisfies

$$\frac{H}{\sqrt{K}} \le R_K(g) \le H.$$

Moreover, 52 iterations of bisection starting from $[H/\sqrt{K}, H]$ determine $R_K(g)$ to relative error at most $(\sqrt{K} - 1) 2^{-52} < 3.3 \times 10^{-16}$ (for $K = 6$).

*Proof.* On $(0, \infty)$, $P_K(g; R)$ is smooth with $P_K'(g; R) = \sum_{k=1}^K 2 k g_k^2 R^{2k - 1} > 0$, $P_K(g; 0) = 0$, and $\lim_{R \to \infty} P_K(g; R) = +\infty$, giving existence and uniqueness. Choosing $k_0$ with $H = \lvert g_{k_0} \rvert^{-1/k_0}$ gives $P_K(g; H) \ge g_{k_0}^2 H^{2 k_0} = 1$, so $R_K(g) \le H$. At $L := H / \sqrt{K}$, every $k \in \{1, \dots, K\}$ satisfies $g_k^2 H^{2k} \le 1$, hence

$$g_k^2 L^{2k} = \frac{g_k^2 H^{2k}}{K^k} \le \frac{1}{K^k} \le \frac{1}{K} \implies P_K(g; L) \le \sum_{k=1}^K \frac{1}{K} = 1,$$

so $R_K(g) \ge L$. After 52 bisection steps, the bracket width is $(H - L) 2^{-52}$, so the relative error of the midpoint relative to $R_K \ge L$ is at most $\frac{H - L}{2 \cdot 2^{52} L} < (\sqrt{K} - 1) 2^{-52}$. $\square$

### Lemma 3 (Exact amplitude homogeneity and coupling-scale equivariance of Channel `d`)

Fix any $(\gamma, f) \in (-\infty, 0] \times (0, 4]$, $K \ge 1$, and $N_d \ge 1$. For every series $c = (c_0, \dots, c_{N_d})$ with $c_0 > 0$ and either $(c_1, \dots, c_K) \ne 0$ or $c_1 = \dots = c_{N_d} = 0$, every $\alpha > 0$, every $\lambda > 0$, and every $U \ge 0$, let $c^{(\alpha, \lambda)}_k := \alpha \lambda^{-k} c_k$ be the Taylor series of $\alpha d(U / \lambda)$. Then

$$\hat{d}\bigl(c^{(\alpha, \lambda)}; \lambda U\bigr) = \alpha\, \hat{d}(c; U).$$

*Proof.* If $c_1 = \dots = c_{N_d} = 0$, both sides equal $\alpha c_0$ trivially. Otherwise, let $k_0 \in \{1, \dots, K\}$ be the smallest index with $c_{k_0} \ne 0$; then $g_{k_0} = \gamma a_{k_0} \ne 0$ (for $\gamma < 0$) or $g_{k_0} = a_{k_0} \ne 0$ (for $\gamma = 0$), so $(g_1, \dots, g_K) \ne 0$ and Lemma 2 applies. Dividing by $c^{(\alpha, \lambda)}_0 = \alpha c_0$ cancels $\alpha$ identically, giving $a^{(\alpha, \lambda)}_k = \lambda^{-k} a_k$, so the power-transformed series satisfies $g^{(\alpha, \lambda)}(U') = g(U' / \lambda)$ and thus $g^{(\alpha, \lambda)}_k = \lambda^{-k} g_k$ for all $k$. Substituting into $P_K$ gives

$$\sum_{k=1}^K \bigl(g^{(\alpha, \lambda)}_k\bigr)^2 (\lambda R)^{2k} = \sum_{k=1}^K g_k^2 R^{2k} = 1,$$

so by uniqueness (Lemma 2), $R_K(g^{(\alpha, \lambda)}) = \lambda R_K(g)$ and hence $c^{(\alpha, \lambda)}_{\text{map}} = f R_K(g^{(\alpha, \lambda)}) = \lambda c_{\text{map}}$. Consequently:
- the conformal coordinate $w(\lambda U / (\lambda c_{\text{map}})) = w(U / c_{\text{map}})$ is invariant;
- each product $(c^{(\alpha, \lambda)}_{\text{map}})^j g^{(\alpha, \lambda)}_j = (\lambda c_{\text{map}})^j (\lambda^{-j} g_j) = c_{\text{map}}^j g_j$ is invariant, so every $\tilde{g}_k$ and $V(\lambda U) = V(U)$ are invariant;
- multiplying by $c^{(\alpha, \lambda)}_0 = \alpha c_0$ gives $\hat{d}(c^{(\alpha, \lambda)}; \lambda U) = \alpha \hat{d}(c; U)$. $\square$

Lemma 3 explains the primary mechanism behind cross-cluster transfer on `d`: although `tilt` has a singularity scale roughly $1.7\times$–$2.5\times$ smaller than `rect` (median nearest singularity $1.4$ vs $2.4$ in `dev.json`), any uniform rescaling of the $U$-plane is absorbed *exact-analytically* by $R_6(g)$ without changing $(\gamma, f)$ or introducing any cluster-identifying feature.

### Lemma 4 (Closed form, positive weights, and order-2 Taylor matching for Channel `q`)

For $N_q = 2$, $\alpha \ge 0$, $a > 0$, and $U \ge 0$, let $w = w(U) = U / (a + \sqrt{a^2 + U^2})$. Then the Channel `q` estimator equals

$$\hat{q}(U) = W_0(U) c_0 + W_1(U) c_1 + W_2(U) c_2,$$

with strictly positive weights (for $U > 0$)

$$W_0(U) = (1 - w)^\alpha \left(1 + \alpha w + \frac{\alpha(\alpha + 1)}{2} w^2\right), \quad W_1(U) = 2 a w (1 - w)^\alpha (1 + \alpha w), \quad W_2(U) = 4 a^2 w^2 (1 - w)^\alpha.$$

Moreover, $\hat{q}(U) = c_0 + c_1 U + c_2 U^2 + O(U^3)$ as $U \to 0$, and $\hat{q}(U) = O(U^{-\alpha})$ as $U \to +\infty$.

*Proof.* By Lemma 1(2), the leading $3 \times 3$ submatrix of $M^{(-1)}$ is $\operatorname{diag}(1, 2, 4)$, because $U(w) = 2 a w + 2 a w^3 + \dots$ has no $w^2$ term. Hence $q(U(w)) = c_0 + 2 a c_1 w + 4 a^2 c_2 w^2 + O(w^3)$. Multiplying by the binomial expansion $(1 - w)^{-\alpha} = 1 + \alpha w + \frac{\alpha(\alpha + 1)}{2} w^2 + O(w^3)$ gives

$$h_0 = 1, \qquad h_1 = \alpha + 2 a \frac{c_1}{c_0}, \qquad h_2 = \frac{\alpha(\alpha + 1)}{2} + 2 \alpha a \frac{c_1}{c_0} + 4 a^2 \frac{c_2}{c_0}.$$

Collecting coefficients of $c_0, c_1, c_2$ in $c_0 (1 - w)^\alpha (h_0 + h_1 w + h_2 w^2)$ yields $W_0, W_1, W_2$, each strictly positive for $\alpha \ge 0, a > 0, w \in (0, 1)$. By construction, $(1 - w)^\alpha (h_0 + h_1 w + h_2 w^2) = q(U(w))/c_0 + O(w^3)$, and since $w(U) = U/(2 a) + O(U^3)$, we obtain $\hat{q}(U) = c_0 + c_1 U + c_2 U^2 + O(U^3)$. Finally, as $U \to +\infty$, $w(U) \to 1^-$ and $(1 - w(U))^\alpha \sim (a/U)^\alpha$, so $\hat{q}(U) = O(U^{-\alpha})$. $\square$

### Lemma 5 (Exact analytic first-order multiplicative noise sensitivity $\kappa$)

Suppose each input coefficient is perturbed independently as $c_m \mapsto c_m (1 + \sigma \xi_m)$ with $\xi_m \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$. To first order in $\sigma$, the standard deviation of $\log \hat{f}(U)$ equals $\sigma \kappa(c; U)$, where $\kappa := \left(\sum_m \left(c_m \frac{\partial \log \hat{f}}{\partial c_m}\right)^2\right)^{1/2}$.

1. **Channel `d`:** Let $N_{\text{act}} = \max(N_d + 1, K + 1) = 11$, $r := \sqrt{1 + 4 U / c}$, $S_j(w) := \sum_{k=j}^{N_d} M^{(+1)}_{k,j} w^k$, and $h(U) := (\gamma g(U) / a(U)) \bmod U^{N_{\text{act}}}$ for $\gamma < 0$ (or $(1 / a(U)) \bmod U^{N_{\text{act}}}$ for $\gamma = 0$). Then at every valid point ($V > 0$ when $\gamma < 0$),

   $$\frac{\partial V}{\partial c} = \sum_{j=0}^{N_d} g_j \left(j c^{j-1} S_j(w) - c^j S'_j(w) \frac{4 U}{c^2 r (r + 1)^2}\right), \qquad \frac{\partial R_K}{\partial g_k} = -\frac{g_k R_K^{2k}}{\sum_{\ell=1}^K \ell g_\ell^2 R_K^{2\ell - 1}} \quad (1 \le k \le K),$$

   the total derivative is $\frac{d V}{d g_k} = c^k S_k(w) \mathbf{1}_{k \le N_d} + f \frac{\partial V}{\partial c} \frac{\partial R_K}{\partial g_k} \mathbf{1}_{1 \le k \le K}$, the Toeplitz chain rule gives $\frac{\partial V}{\partial a_m} = \sum_{k=m}^{N_{\text{act}}-1} \frac{d V}{d g_k} h_{k - m}$ ($m \ge 1$), and

   $$c_m \frac{\partial \log \hat{d}}{\partial c_m} = \begin{cases} a_m \Lambda \frac{\partial V}{\partial a_m}, & m \ge 1, \\ 1 - \sum_{j=1}^{N_{\text{act}}-1} c_j \frac{\partial \log \hat{d}}{\partial c_j}, & m = 0, \end{cases} \qquad \Lambda := \begin{cases} 1 / (\gamma V), & \gamma < 0, \\ 1, & \gamma = 0. \end{cases}$$

2. **Channel `q`:** At any point with $\hat{q}(U) > 0$, $\kappa_q(c; U) = \frac{1}{\hat{q}(U)} \left(\sum_{j=0}^{N_q} (W_j(U) c_j)^2\right)^{1/2}$.

*Proof.* For part 1, rewrite $V = \sum_{j=0}^{N_d} g_j c^j S_j(w)$. Differentiating $w = (r - 1)/(r + 1)$ and $r = \sqrt{1 + 4 U / c}$ gives $\frac{dw}{dc} = \frac{2}{(r+1)^2} \cdot \left(-\frac{2 U}{c^2 r}\right) = -\frac{4 U}{c^2 r (r + 1)^2}$, yielding $\frac{\partial V}{\partial c}$. Implicit differentiation of $\sum_{\ell=1}^K g_\ell^2 R_K^{2\ell} = 1$ gives $\frac{\partial R_K}{\partial g_k}$. Differentiating the formal power series $g(U) = a(U)^\gamma$ (or $\log a(U)$) with respect to the coefficient $a_m$ ($m \ge 1$) gives $\frac{\partial g(U)}{\partial a_m} = U^m h(U)$, hence $\frac{\partial g_k}{\partial a_m} = h_{k - m}$ for $k \ge m$ and $0$ for $k < m$. Since $\log \hat{d} = \log c_0 + \Phi(a_1, \dots)$ with $\frac{\partial \Phi}{\partial V} = \Lambda$ and $c_m \frac{\partial a_j}{\partial c_m} = a_m \delta_{jm}$ for $m \ge 1$, we get the $m \ge 1$ formula; Euler's homogeneous function theorem applied to Lemma 3 ($\alpha$-homogeneity of degree 1) gives $\sum_{m=0}^{N_{\text{act}}-1} c_m \frac{\partial \log \hat{d}}{\partial c_m} = 1$, yielding the $m = 0$ formula. Part 2 is immediate from linearity of $\hat{q}(U) = \sum_{j=0}^{N_q} W_j(U) c_j$. $\square$

`verify.py` confirms Lemma 5 against independent central finite differences ($h = 10^{-6}$) across all 54 `dev.json` instances at $U \in \{4, 6\}$ for both channels (including $\gamma = 0$) to maximum absolute error $< 10^{-7}$.

---

## 4. Compliance audit for Conditions 1, 2, and 3

### Condition 1 (Origin of every constant in `rule.py`)

Every continuous parameter fitted against $U > 0$ response values — $(\gamma_d, f_d)$ for channel `d` and $(\alpha_q, a_q)$ for channel `q` — is computed solely by `train(instances)` from the single training cluster passed to it. Table 1 audits every literal constant appearing in `rule.py`.

| Symbol / literal in `rule.py` | Value | Role | Justification without $U > 0$ values |
|---|---:|---|---|
| `SCALE_ORDER_D` ($K$) | `6` | Order of Parseval radius $R_6(g)$ | Integer order $\le 10$ (allowed by Condition 1). |
| `ORDER_D` ($N_d$) | `10` | Koebe summation order for `d` | Integer order $\le 10$ (full available series order). |
| `ORDER_Q` ($N_q$) | `2` | Imaginary-cut summation order for `q` | Integer order $\le 10$ (allowed by Condition 1). |
| Conformal endpoints $s$ | $+1, -1$ | Koebe ($s = +1$) and imaginary-cut ($s = -1$) maps | Canonical endpoints of the slit-plane conformal family named in PC-90831 (negative-axis and imaginary-axis cuts). |
| Parseval norm exponent & RHS | `2`, `1` | $L_2$ mean-square variation $\sum_{k=1}^6 g_k^2 R^{2k} = 1$ | Standard Hilbert/Hardy $H^2$ norm exponent (integer $\le 10$); dimensionless unit variation RHS $1$ relative to $g(0) = 1$ (unit log-amplitude at $\gamma = 0$). |
| `SIGMA_NOISE` ($\sigma$) | `0.01` | Relative noise weight in minimax objective | Stated 1% coefficient noise level in PC-90831 (`score.py`). |
| `F_MAX_D` | `4.0` | Upper bound $f \le 4$ on $c = f R_6(g)$ | Pure conformal geometry: Koebe branch point $-c/4$ lies in $\lvert U \rvert \le R_6 \iff f \le 4$ (also matching $\xi = -4 \xi_{s_1} w / (1 - w)^2$ in Šimkovic & Kozik 2019). Strictly non-binding at optimum ($f \approx 2.83, 3.06$). |
| Box bounds `g_lo`, `al_hi` | `-10`, `10` | Numerical search bracket for $\gamma \le 0$ and $\alpha \ge 0$ | Magnitude equals series order $10 \le 10$; strictly non-binding at all optima ($\gamma \in [-3.77, -3.25]$, $\alpha \in [0.35, 0.44]$). |
| Scale bounds `0.05`, `100.0` | `0.05`, `100` | Numerical search bracket for $f \ge 0.05$ and $a \in [0.05, 100]$ | Exact conformal scale range $[0.05, 100]$ specified in PC-90831; strictly non-binding at all optima ($f \approx 2.83, 3.06$; $a \approx 1.05, 1.25$). |
| `52` bisection steps | `52` | Root-finding iterations for $R_6(g)$ | IEEE-754 double-precision accuracy ($2^{-52} \approx 2.22 \times 10^{-16}$, Lemma 2). |
| `_EXP_LIMIT`, `1e-9`, `1e-30`, `5.0`, `500.0`, `100.0` | float guards | Overflow/singularity guards and infeasible-region barriers | Pure floating-point hygiene (`_EXP_LIMIT = 500 < \log(\text{DBL\_MAX})`), never active near the feasible optimum (optimal losses are $0.14$–$0.41$, specifically `0.1370`, `0.1977`, `0.2900`, `0.4073` across the four single-cluster channel fits on `dev.json`, all $\ll 5.0$). |
| Grid counts (`41`, `32`) & Nelder–Mead tolerances (`1e-4`, `1e-5`, `160`, `80`, simplex steps) | optimizer params | Deterministic global-to-local numerical minimization | Standard numerical solver controls; `verify.py` confirms doubling grids to `81 x 64` / `81 x 81` and tightening tolerances to `1e-6`/`1e-7` shifts all fitted parameters by $< 10^{-3}$ and changes zero pass counts. |

### Condition 2 (No cluster fingerprinting)

One identical analytic formula serves every instance regardless of cluster, anisotropy, or whether $c_1 = 0$:
- `rule.py` never inspects `geom`, `tp`, `B`, `n`, `ty`, never branches on $c_1 = 0$ (or any threshold on any coefficient), and never uses any proxy designed to separate `rect` from `tilt`.
- Both $\hat{d}(U)$ and $\hat{q}(U)$ are real-analytic in all series coefficients $c_0, \dots, c_{10}$ on their domains (including across $c_1 = 0$).
- `verify.py` explicitly tests continuity at $c_1 = 0$ by perturbing `coeff["d"][1]` on all 27 `tilt` instances of `dev.json` to $\delta c_1 \in \{\pm 10^{-6}, \pm 0.02, \pm 0.05\} \cdot c_0$: at $\delta c_1 = \pm 10^{-6} c_0$ the maximum relative prediction shift is $8.96 \times 10^{-6}$ (confirming smooth Lipschitz behavior across $c_1 = 0$ with zero jump), at $\delta c_1 = \pm 0.02 c_0$ channel `d` retains `21/27` (`-0.02`, max shift `0.147`) and `22/27` (`+0.02`, max shift `0.236`), and even under large unphysical perturbations $\delta c_1 = \pm 0.05 c_0$ (which shift the linear term $c_1 U$ at $U = 6$ by $\pm 0.30 c_0$), predictions move smoothly (`11/27` and `14/27`).

### Condition 3 (No model inversion)

`rule.py` imports only `math`, `numpy`, and `scipy.optimize` (verified via AST in `verify.py`). It operates purely on the univariate coefficient arrays `coeff["d"]` and `coeff["q"]` (it does not even read `coeff["mu"]` or `coeff["s"]`), performs no parameter inference for $(t', \beta, n, t_y)$, and contains no Hamiltonian, dispersion, or interacting-model solver or lookup.

---

## 5. Calibration and empirical results

### 5.1 Learned parameters on `dev.json`

Training strictly on `dev.json` of one cluster at a time yields closely matching, strictly interior parameters across the two clusters:

| Training cluster | $\gamma_d$ | $f_d$ | $\alpha_q$ | $a_q$ | Channel `q` weights $(W_0, W_1, W_2)$ at $U = 6$ |
|---|---:|---:|---:|---:|---|
| `dev.json` `rect` (27) | `-3.247619` | `2.829859` | `0.442610` | `1.052205` | `(0.7098, 1.0777, 1.3886)` |
| `dev.json` `tilt` (27) | `-3.774073` | `3.055520` | `0.353826` | `1.252472` | `(0.7992, 1.4490, 2.2913)` |

All four parameters shift modestly between `rect` and `tilt`, confirming that the underlying mapping captures cluster-independent response geometry rather than cluster-specific overfitting.

### 5.2 Official datasets (`dev.json`, `fresh.json`, `aniso.json`)

Table 2 compares our rule (`rule.py`) against the strongest baselines from issue #6839 (`transfer.py`, calibrated on one cluster of `dev.json` and tested on the other cluster at $U = 6t$).

| Method | `dev` `r->t` (/27) | `dev` `t->r` (/27) | `fresh` `r->t` (/12) | `fresh` `t->r` (/12) | `aniso` `r->t` (/12) | `aniso` `t->r` (/12) |
|---|---:|---:|---:|---:|---:|---:|
| Padé [3/4] (no cal.) | 4 (4, 26) | 26 (26, 27) | 2 (2, 12) | 12 (12, 12) | 0 (1, 2) | 12 (12, 12) |
| Median near-diag Padé | 9 (9, 23) | 18 (18, 27) | 4 (5, 9) | 10 (11, 11) | 1 (4, 3) | 9 (9, 12) |
| Quadratic [2,3,4] | 12 (12, 26) | 24 (24, 27) | 4 (4, 12) | 10 (11, 11) | 1 (1, 8) | 9 (9, 12) |
| Fitted neg.-cut map ($f$ only) | 0 (0, 10) | 7 (7, 18) | 0 (1, 3) | 2 (2, 7) | 0 (0, 0) | 3 (3, 11) |
| **This work (`rule.py`, clean)** | **25 (25, 25)** | **27 (27, 27)** | **12 (12, 12)** | **12 (12, 12)** | **11 (12, 11)** | **12 (12, 12)** |
| **This work (`rule.py`, 1% noise)** | **87%** | **99%** | **100%** | **100%** | **92%** | **100%** |

Detailed error statistics on the official files (`verify.py` / `transfer.py`, verified exact):

| Split | Direction | $U = 6$ pass (d, q) | $\le 3\%$ | Median err | Worst err | 1% noise (100 draws) | $U = 4$ pass (worst err) |
|---|---|---:|---:|---:|---:|---:|---:|
| `dev.json` | `rect -> tilt` | `25/27` (`25, 25`) | `1` | `0.1389` | `0.2993` | `87.3%` (`87%`) | `25/27` (`0.2704`) |
| `dev.json` | `tilt -> rect` | `27/27` (`27, 27`) | `0` | `0.1011` | `0.1727` | `98.8%` (`99%`) | `27/27` (`0.0760`) |
| `fresh.json` | `rect -> tilt` | `12/12` (`12, 12`) | `0` | `0.1162` | `0.1841` | `99.7%` (`100%`) | `12/12` (`0.1852`) |
| `fresh.json` | `tilt -> rect` | `12/12` (`12, 12`) | `0` | `0.1055` | `0.1501` | `99.8%` (`100%`) | `12/12` (`0.0367`) |
| `aniso.json` | `rect -> tilt` | `11/12` (`12, 11`) | `2` | `0.0884` | `0.2381` | `91.5%` (`92%`) | `12/12` (`0.1535`) |
| `aniso.json` | `tilt -> rect` | `12/12` (`12, 12`) | `0` | `0.0638` | `0.1062` | `99.8%` (`100%`) | `12/12` (`0.0267`) |

### 5.3 Brand-new 100%-blind 24-per-cluster verification (`seed = 2026`, `seed = 2027`)

Following the exact protocol in issue #6839 (`make.py ... random 2026 24` and `make.py ... anisotropic 2027 24`, plus exact $U = 8$ via `Cluster.exact(8)`), we generated 96 brand-new instances **after** `rule.py` was frozen (`blind_rand24.json`, `71,012` B, SHA-256 `f98ac58d5aa1115b51f006cc04c2cdb2080a5745c1ec2cee69834b26c33d5817`; `blind_aniso24.json`, `71,202` B, SHA-256 `6af3ced34d5a6fdae5f3eef97425149001ab970705f1297f1d02ff6505e21281`) and evaluated the frozen rule once without any changes (Table 3).

| Blind dataset (24/cluster) | Direction | Bar | $U = 6$ pass (d, q) | $\le 3\%$ | Median err | Worst err | 1% noise (mean / 24) | $U = 4$ pass (worst err) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `random` (`seed = 2026`, $t_y = 1$) | `rect -> tilt` | $\ge 22/24$ | **`24/24`** (`24, 24`) | `1` | `0.0886` | `0.1707` | **`99.8%`** (`23.96/24`) | `24/24` (`0.1455`) |
| `random` (`seed = 2026`, $t_y = 1$) | `tilt -> rect` | $\ge 22/24$ | **`24/24`** (`24, 24`) | `0` | `0.0987` | `0.1407` | **`98.8%`** (`23.71/24`) | `24/24` (`0.0429`) |
| `anisotropic` (`seed = 2027`) | `rect -> tilt` | $\ge 20/24$ | **`22/24`** (`22, 23`) | `2` | `0.0862` | `0.3457` | **`91.0%`** (`21.84/24`) | `23/24` (`0.2054`) |
| `anisotropic` (`seed = 2027`) | `tilt -> rect` | $\ge 20/24$ | **`23/24`** (`23, 24`) | `0` | `0.0789` | `0.2322` | **`97.2%`** (`23.32/24`) | `24/24` (`0.0512`) |

Every acceptance threshold for both the full problem and the 1% noise bonus is cleared on the first try with margin (`+2`, `+2`, `+2`, `+3` instances clean; `+1.96`, `+1.71`, `+1.84`, `+3.32` instances under 1% noise, from raw 100-draw counts `2396/2400`, `2371/2400`, `2184/2400`, `2332/2400`). Combined across all 96 blind instances at $U = 6$, `93/96` (`96.9%`) count (`d`: `93/96`, `q`: `95/96`). The only three misses across all 96 blind instances occur at strong anisotropy ($t_y \le 0.76$) and low temperature ($\beta \in [6.69, 7.8]$):
- `aniso24 tilt[8]` ($t' = -0.197, \beta = 6.996, n = 0.847, t_y = 0.705$): `err_d = 0.3457`, `err_q = 0.2034`;
- `aniso24 tilt[9]` ($t' = -0.182, \beta = 6.696, n = 0.856, t_y = 0.752$): `err_d = 0.2357`, `err_q = 0.1800`;
- `aniso24 rect[7]` ($t' = -0.155, \beta = 7.786, n = 0.910, t_y = 0.733$): `err_d = 0.2322`, `err_q = 0.0237`.

### 5.4 Extrapolation to unseen $U = 8t$ (`Cluster.exact(8)`)

Evaluating the same `dev.json`-trained rule (calibrated only on $U \in \{4, 6\}$) directly at $U = 8t$ (Table 4):

| Dataset | Direction | $U = 8$ pass (d, q) | Median err | Worst err (`d`, `q`) | 1% noise (both / `d` alone) |
|---|---|---:|---:|---:|---:|
| `fresh.json` (12/cluster) | `rect -> tilt` | `12/12` (`12, 12`) | `0.1292` | `0.1884` (`0.159`, `0.188`) | `99.2%` / `100.0%` |
| `fresh.json` (12/cluster) | `tilt -> rect` | `6/12` (`12, 6`) | `0.1901` | `0.2698` (`0.174`, `0.270`) | `49.2%` / `94.5%` |
| `aniso.json` (12/cluster) | `rect -> tilt` | `6/12` (`10, 7`) | `0.1968` | `0.3292` (`0.241`, `0.329`) | `52.1%` / `80.5%` |
| `aniso.json` (12/cluster) | `tilt -> rect` | `12/12` (`12, 12`) | `0.1232` | `0.1975` (`0.143`, `0.197`) | `93.6%` / `97.1%` |
| `blind_rand24` (`seed = 2026`) | `rect -> tilt` | `23/24` (`23, 24`) | `0.1263` | `0.2238` (`0.224`, `0.146`) | `96.0%` / `96.0%` |
| `blind_rand24` (`seed = 2026`) | `tilt -> rect` | `18/24` (`23, 19`) | `0.1809` | `0.3284` (`0.328`, `0.259`) | `68.1%` / `93.3%` |
| `blind_aniso24` (`seed = 2027`) | `rect -> tilt` | `16/24` (`19, 16`) | `0.1500` | `0.5249` (`0.525`, `0.369`) | `68.2%` / `79.8%` |
| `blind_aniso24` (`seed = 2027`) | `tilt -> rect` | `19/24` (`22, 21`) | `0.1530` | `0.8210` (`0.821`, `0.221`) | `80.2%` / `91.6%` |

Channel `d` alone extrapolates remarkably well to unseen $U = 8t$ (`46/48` across `fresh` + `aniso`, and `87/96 = 90.6%` across the 96 blind instances: `23/24, 23/24, 19/24, 22/24`), whereas channel `q` degrades below threshold on `tilt -> rect` random (`6/12` fresh, `19/24` blind) and `rect -> tilt` anisotropic (`7/12` aniso, `16/24` blind), so we do **not** claim the $U = 8t$ bonus.

### 5.5 Subsample stability

Across 15 random 18-of-27 subsamples of the training cluster on `dev.json` (`default_rng(2026)`):
- **Channel `q`:** achieves `25/27` on `dev rect -> tilt` in all `15/15` trials, `26–27/27` (mean `26.8`) on `dev tilt -> rect`, and `11/12` on `aniso rect -> tilt` in all `15/15` trials (zero variance).
- **Channel `d`:** achieves `27/27` in all `15/15` trials on `dev tilt -> rect`, `9–12/12` (mean `11.47`, median `12`; `11/15` trials at `12/12`) on `aniso rect -> tilt`, and `15–25/27` (mean `22.60`, median `25`; `10/15` trials $\ge 24/27$) on `dev rect -> tilt`. The three lower-tail draws (`15, 15, 17`) reflect the expected sensitivity of an $L_\infty$ minimax objective when extreme corner instances of the 27-point `dev_rect` grid are omitted, whereas calibration under the problem protocol always uses all 27 instances of `dev.json`.

---

## 6. Relation to earlier work and why mapped Padé fails

### Connection to the certified negative result for partial item 3

In our companion certified negative result for partial item 3 of PC-90831, we proved via an interval-arithmetic box cover that **no** fixed-$(s, c)$ Padé approximant $[p/q]$ ($p + q \le 10$, $(s, c) \in [-1, 1] \times [0.05, 100]$) reaches `25/27` on `tilt` channel `d` of `dev.json` (at most `24/27` count, and a floating-point grid scan reaches at most `13/27` on `d` alone). Combined with the linear-rule bounds in `linear.py` and `passcount.py` ($\le 24/27$ on `d` even when trained on *both* clusters simultaneously), this pinpoints three separate obstructions that any transferable rule must overcome:

1. **Cluster-dependent singularity scale (broken by fixed $(s, c)$ and linear rules):** `tilt` and `rect` differ by roughly $1.7\times$–$2.5\times$ in their nearest singularity distance. Computing $R_6(g)$ directly from the power-transformed series $g$ restores exact coupling-scale equivariance (Lemma 3).
2. **Sign-flip instability and spurious Padé poles (broken by raw-$d$ Padé and conformal-Padé):** Direct Padé and conformal-Padé approximants on `d` place spurious real-axis poles near $[0, 6]$ on `tilt`, and linear conformal sums of `d` itself can cross zero. Resumming the negative-power transform $g = (d/c_0)^\gamma$ ($\gamma < 0$) enforces positivity $\hat{d}(U) > 0$ identically and turns rapid decay into smooth monotone growth, while pure polynomial summation in $w$ eliminates Padé poles completely.
3. **Anisotropy-induced sign change in $c_2(q)$ and 1%-noise amplification:** On anisotropic `tilt` ($t_y \in [0.7, 0.9]$), breaking $C_4$ symmetry splits degenerate $(0, \pi)/(\pi, 0)$ levels and drives $c_2(q)/c_0(q)$ positive (up to $+0.096$), causing higher-order $\log q$ and Padé resummations to overshoot. Anchoring the imaginary-cut map ($s = -1$) with the decay prefactor $(1 - w)^\alpha$ at order $N_q = 2$ yields strictly positive, bounded weights $(W_0, W_1, W_2)$ (Lemma 4) with low noise sensitivity $\kappa \approx 0.8$–$1.2$. Meanwhile, embedding the exact first-order sensitivity $\sigma \kappa$ ($\sigma = 0.01$) directly in the minimax training objective suppresses near-Taylor overfitting on both channels.

### Relation to opened Hubbard diagrammatic literature

Three peer-reviewed studies cited in the problem statement were opened and consulted directly:

- **Šimkovic & Kozik, Phys. Rev. B 100, 121102 (2019), `arXiv:1712.10001`:** Computed order-10 irreducible diagrammatic expansions for the 2D Hubbard self-energy and introduced the exact Koebe negative-cut conformal map $\xi = -4\xi_{s_1} w / (1 - w)^2$ (placing the branch cut at the estimated nearest negative-axis singularity $\xi_{s_1}$, corresponding to our geometric boundary $c = 4 R \iff f = 4$) followed by integral approximants. Here we find that for pair susceptibilities on eight-site clusters, integral/differential approximants and conformal-Padé fail cross-cluster transfer on `tilt`, whereas combining the Koebe map with a negative-power transform $(d/c_0)^\gamma$, $L_2$ Parseval self-scaling $R_6(g)$, and noise-regularized polynomial summation succeeds across both clusters.
- **Rossi, Šimkovic & Ferrero, EPL 132, 11001 (2020), `arXiv:2001.09133`:** Developed large-order renormalized perturbation theory via shifted propagators (BCS and DMFT shifts) to push the negative-$U$ superfluid singularity farther from the origin before Padé resummation. Our approach instead operates purely on the fixed bare-starting-point series specified in PC-90831 without modifying the diagrammatic expansion.
- **Šimkovic, Rossi & Ferrero, Phys. Rev. Research 4, 043201 (2022), `arXiv:2110.05863`:** Introduced fixed-density order 8–10 CDet expansions for spin and charge susceptibilities, mapping complex-$U$ poles (one negative-$U$ pole and a complex-conjugate pair at positive $\operatorname{Re} U$) via $[4/5]$ Padé approximants. As noted in PC-90831, none of these three papers benchmarks a transferable resummation rule for pair susceptibilities against exact values at $U \ge 6t$.

(The unrefereed preprint `arXiv:2604.16293` mentioned in the motivation section of issue #6839 was not opened and is not cited here.)

---

## 7. Limitations and open questions

1. **3% accuracy tolerance:** The rule does not approach the 3% stretch bar (median errors at $U = 6t$ are 6%–14%). Achieving 3% uniformly at $U = 6t$ likely requires either higher series orders, multi-channel analytic structure incorporating $\mu(U)$ and $s(U)$ branch points, or renormalized starting points (`arXiv:2001.09133`).
2. **Extrapolation to $U = 8t$:** While channel `d` retains high accuracy at unseen $U = 8t$, channel `q` calibrated on $U \in \{4, 6\}$ drifts outside 20% on a substantial fraction of `fresh tilt -> rect` and `aniso rect -> tilt` instances. Whether an instance-adaptive scale for `q` that remains immune to the $C_4$-breaking $c_2(q) > 0$ instability can simultaneously clear $U = 6t$ anisotropic and $U = 8t$ remains open.
3. **Thermodynamic-limit DiagMC noise profile:** The 1% noise test in PC-90831 applies uniform relative noise across all orders $0, \dots, 10$, whereas stochastic DiagMC errors typically grow with diagram order $k$. Because channel `d` sums through order $10$ (with weights damped by $w(6)^k$) and channel `q` uses only orders $0, 1, 2$, evaluating this rule under realistic order-dependent DiagMC error bars on large lattices is a natural next test.
