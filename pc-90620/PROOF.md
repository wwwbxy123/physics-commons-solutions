# Positive Metric Entropy and the $\log(\pi k)$ Asymptotic for the Chirikov Standard Map at $k \ge 10^{200}$

## 1. Main results and overview

### 1.1. Setup and main statements

Let $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ and $\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$, endowed with the flat Euclidean Riemannian metric and normalized Lebesgue (area) measure $m$. For a real parameter $k > 0$, consider the Chirikov standard map $f_k : \mathbb{T}^2 \to \mathbb{T}^2$ given by

$$
f_k(x, y) = \big(x + y + k \sin(2\pi x),\, y + k \sin(2\pi x)\big) \pmod{\mathbb{Z}^2}. \tag{1}
$$

Throughout this paper, $\log$ denotes the natural logarithm, and we set

$$
K = 2\pi k, \qquad M = K + 4, \qquad \log_M u = \frac{\log u}{\log M} \quad (u > 0). \tag{2}
$$

Under the rescaling $(\theta, I) = (2\pi x, 2\pi y)$ on $(\mathbb{R}/2\pi\mathbb{Z})^2$, the map (1) becomes $(\theta, I) \mapsto (\theta + I + K\sin\theta,\, I + K\sin\theta) \pmod{2\pi\mathbb{Z}^2}$, so $K = 2\pi k$ is the usual stochasticity parameter. The map $f_k$ is a real-analytic (in particular $C^\infty$ and $C^2$) diffeomorphism of $\mathbb{T}^2$ with explicit inverse $(x', y') \mapsto (x' - y',\, y' - k\sin(2\pi(x' - y'))) \pmod{\mathbb{Z}^2}$ and Jacobian determinant $\det Df_k(z) = (1 + K\cos(2\pi x)) \cdot 1 - 1 \cdot K\cos(2\pi x) = 1$, so it preserves $m$.

Denote by $h_m(f_k)$ the Kolmogorov–Sinai entropy of $(f_k, m)$ (in natural logarithms), and write

$$
\lambda_+(z) = \lim_{n \to \infty} \frac{1}{n} \log \|Df_k^n(z)\|
$$

for the top Lyapunov exponent of $f_k$ at $z \in \mathbb{T}^2$, where $\|\cdot\|$ denotes the Euclidean norm on $\mathbb{R}^2$ and the induced operator norm on $2 \times 2$ real matrices. As verified in Proposition 2.2 from [1], the limit $\lambda_+(z)$ exists on a Borel set $\Omega_k \subset \mathbb{T}^2$ with $m(\Omega_k) = 1$ (specifically, the set of regular points of $f_k$ has full $m$-measure, and the set where the limit of the continuous functions $n^{-1}\log\|Df_k^n(z)\|$ exists is Borel and contains it), satisfies $0 \le \lambda_+(z) \le \log M$, and does not depend on the choice of norm on $\mathbb{R}^2$. Whenever we write $m\{z : \lambda_+(z) \in S\}$, we mean $m\{z \in \Omega_k : \lambda_+(z) \in S\}$.

**Theorem 1.1.** *For every real $k \ge 4/\pi$ (equivalently $K \ge 8$), one has $h_m(f_k) \le \log(\pi k) + 1/k$. Moreover, for every real $k \ge k_0 := 10^{200}$,*

$$
\log(\pi k) - 10^{20} k^{-1/2} \log k \le h_m(f_k) \le \log(\pi k) + \frac{1}{k}. \tag{3}
$$

*In particular, for every $k \ge 10^{200}$,*

$$
|h_m(f_k) - \log(\pi k)| < 10^{-77}, \qquad h_m(f_k) < \log M,
$$

*and*

$$
h_m(f_k) > \log M - \log 2 - 10^{-76} > \log M - \frac{7}{10} > 460 > 0. \tag{4}
$$

*Consequently, $h_m(f_k) = \log(\pi k) + O(k^{-1/2}\log k) = \log(K/2) + O(K^{-1/2}\log K)$ as $k \to \infty$.*

**Corollary 1.2.** *For every real $k \ge 10^{200}$:*

1. *For every $c \in [0, 499/500)$,*

$$
m\big\{z : \lambda_+(z) \le c \log M\big\} \le \frac{4 \cdot 10^{19}\, k^{-1/2}}{499/500 - c}. \tag{5}
$$

   *In particular, $m\{z : \lambda_+(z) = 0\} \le 5 \cdot 10^{19}\, k^{-1/2} < 10^{-80}$ and $m\{z : \lambda_+(z) \ge \frac{1}{2}\log M\} \ge 1 - 10^{-80}$.*

2. *For every $c \in (0, 1)$,*

$$
m\big\{z : \lambda_+(z) < c \log M\big\} < \frac{\log 2 + 10^{-76}}{(1 - c)\log M} < \frac{7/10}{(1 - c)\log M}. \tag{6}
$$

**Remark 1.3 (Partial-result status and remaining gap).** Theorem 1.1 is a partial result on PC-90620 (issue #4996). It proves $h_m(f_k) > 0$ for all $k \ge 10^{200}$ together with the explicit asymptotic (3), but it does **not** reach the target threshold $k_0 \le 10^6$ (nor any single named parameter $k \in (0, 10^6]$), and Milestones 1–4 of PC-90620 remain open. At $k = 10^6$, one has $K = 2\pi \cdot 10^6 < 6.3 \cdot 10^6$, $\log M < 16$, and $\log_M 2 > 0.04$, which already exceeds both the bridge defect $\beta_{\mathrm{br}} = 1/50$ and the cancellation defect $\delta_{\mathrm{can}} = 3/1000$ used below. In addition, the cancellation-scarcity tolerances in Section 5 (especially the separation $\lambda_{\mathrm{opp}} = 10^{-83}$ and the generic tolerance $s_{\mathrm{hi}} = 10^{-157}$ against $M^{-9/10}$) and the quadratic multiscale constant $C_{\mathrm{quad}} = 10^{71}$ against $K^{-1/2}$ in Sections 6–7 require $k$ of order roughly $10^{190}$–$10^{200}$ with the present constants. Reaching $k \le 10^6$ would require qualitatively sharper control of both nearly full-rate cancellations and multiscale interactions.

### 1.2. Relation to earlier work

The sole external result used logically in this paper is the published monograph-article of Pesin [1] (specifically, the Oseledets–Millionshchikov regularity theorem, the adjointness characterization of forward regularity, and Pesin's entropy formula for $C^2$ volume-preserving diffeomorphisms of smooth compact Riemannian manifolds). Every other lemma and proposition in Sections 2–7 is proved completely from scratch from standard undergraduate analysis, linear algebra, and measure theory.

All other citations below are for historical context and methodological attribution only; no statement from any unrefereed preprint is invoked as a logical input.

- For the perturbed map, Berger and Turaev [4, Corollary C] proved that for sufficiently large or sufficiently small parameters, the standard map admits arbitrarily $C^\infty$-small area-preserving perturbations of positive metric entropy (we inspected only the `arXiv:1704.02473v2` text of [4], not the journal copy).
- In an unrefereed preprint of September 2026, OpenAI [3] introduced a three-part framework for the unperturbed standard map—exponential scarcity of nearly full-rate cancellations via a cubic relation at matched outward hyperbolic times, a product estimate across fast bridges, and a multiscale analysis of transfer-matrix growth shortfalls using four-point hyperbolicity—obtaining $h_m(f_k) > 0$ for all sufficiently large $k$ with a non-effective threshold via compactness arguments.
- In an unrefereed preprint of November 2026, Slijepčević [2, Theorem 6.2 and Corollary 6.3] replaced the compactness steps of [3] by explicit covering estimates and a fixed-parameter multiscale balance, reporting $\log M - 2^{430} \le h_m(f_k) \le \log M$ and $m\{\lambda_+ < c\log M\} \le 2^{430}/((1-c)\log M)$ for all $k \ge \exp(2^{50000})$. (Note that $2^{50000} > 10^{15051}$, so $\exp(2^{50000})$ is doubly exponential.)

Relative to [2] and [3], our proof retains the overall strategy of combining cancellation scarcity (Section 5), a fast-bridge product estimate (Section 4), and a multiscale bootstrap (Sections 6–7), and adapts the Jacobi-matrix, rescaled-path, cubic-relation, and transverse-level-curve arguments of [2, 3], all reproved in full here with sharpened constants. Three main innovations reduce the threshold from $\exp(2^{50000})$ to $10^{200}$, replace the $2^{430}$ deficit by the vanishing error $10^{20} k^{-1/2}\log k$ around $\log(\pi k)$, and improve the small-exponent area bound from $O(1/\log k)$ to $O(k^{-1/2})$ for $c < 499/500$:

1. **Block-averaged additive clock (Section 3).** In [2], shortfall is measured against the deterministic ceiling $(b - a)$, so even at scale $n = 1$ the mean shortfall is at least $\log_M 2 \asymp 1/\log M$. Closing a quadratic bootstrap $e_N \le C_1 e_{n_0} + C_2 e_N^2$ then forces $\log M \gtrsim C_1 C_2$, producing an exponential threshold $M \ge \exp(C_1 C_2)$, and leaves an $O(1)$ deficit $C_1 \log 2$ in $h_m(f_k)$. Instead, we measure shortfall against an additive functional $W(a, b)$ that sums $\max((1 - \epsilon) m_0,\, \sum \log_M \|A_l\|)$ over blocks of length $m_0 = 2^{14}$ with $\epsilon = 1/500$. A direct $C^1$-curve distortion induction bounds the negative moment of $\prod |\cos(2\pi q_i)|^{-1/4}$ and shows that $e_{n} \le 4 \cdot 10^7 K^{-1/2} + 5n/K$, giving $e_{s_{K_1}} = O(K^{-1/2})$ at $s_{K_1} \asymp K^{1/2}$. The bootstrap condition therefore drops from $\log M \gtrsim C_1 C_2$ to $K^{1/2} \gtrsim C_1 C_2$ (polynomial in the constants), and since $\mathbb{E}[W(0, n)]/n \ge \mathbb{E}[\log_M \|A_0\|] \ge \log_M(\pi k)$, the resulting lower bound hits the exact leading constant $\log(\pi k)$ with an $O(k^{-1/2}\log k)$ remainder.
2. **ODE–Rolle–Lagrange sublevel bound and sharpened cancellation/bridge estimates (Sections 4–5).** In Section 4, separating the first term in the contracted-direction sum improves the prefix-growth exponent from $3c_{\mathrm{pre}} - 2$ to $2c_{\mathrm{pre}} - 1 = 7/10$, allowing $\beta_{\mathrm{br}} = 1/50$ and $B = 16$. In Section 5, a greedy covering lemma on $\mathbb{T}$ with covering factor $1$, a greedy matching of running records with tolerance $11/20$, a refined $D^4 R_j$ exponent $-(1 + 7c_{\mathrm{hyp}} - 5) = -53/20$, and a self-contained ODE–Rolle–Lagrange Remez estimate for solutions of $\prod_{j=1}^r (D^2 + \omega_j^2) F = 0$ (replacing entire-function bounds on large disks) cut the cancellation-scarcity threshold from $\exp(1.1 \cdot 10^{11})$ in [2] to $M \ge 10^{200}$, with $\delta_{\mathrm{can}} = 3/1000$ and $\gamma_{\mathrm{can}} = 1/50$.
3. **Two-sided potential balance without tree approximation (Section 6).** Replacing the finite-tree approximation and slack-profile machinery of [2], we classify each dyadic grid directly using $\delta_H$-hyperbolicity and the straight-stretch lemma into either a nearly constant-speed configuration or a single slow core flanked by two nearly zero-shortfall exteriors. A smooth two-sided potential $q_j(x) = \chi(h(x - s_j, x))\chi(h(x, x + s_j))$, modified by a stationary flux $\tau_j$ active only on middle-speed triples, has zero positive increment on every single-core configuration and is controlled by $J + V$ on middle-speed configurations via an elementary AM–GM identity. Long slow cores entering $[-s_j, s_j]$ force a unit drop in $q$ across $K_1 = 22$ scales, while short slow cores produce cancellations via wing truncation. This yields $C_{\mathrm{bal}} = 5 \cdot 10^{11}$ and $C_{\mathrm{quad}} = 10^{71}$.

### 1.3. Role of computation

The proof is entirely analytic; there is no numerical search, simulation, or floating-point step. The companion script `verify.py` uses only exact integer and rational arithmetic (`fractions.Fraction`), exact symbolic algebra (`sympy`), and certified 512-bit ball arithmetic (`python-flint` `arb`) to check every explicit algebraic identity, finite combinatorial sum, and numerical inequality between the fixed constants of Table 1 and at the threshold $k_0 = 10^{200}$ (checks `S2.1`–`S2.4`, `S3.1`–`S3.3`, `S4.1`–`S4.3`, `S5.1`–`S5.11`, `S6.1`–`S6.3`, and `S7.1`, recorded in `check_output.txt`). In particular, the finite-sum numerical evaluations that are tedious to carry out by hand and are certified by `verify.py` are: the three-piece chord bound for $J_{1/4}$ (`S3.1`), the block-moment and distortion bounds (`S3.2`), the pattern-entropy margin (`S5.1`), the Faà di Bruno quotient and composition sums (`S5.2`, `S5.3`, `S5.8`), the ODE–Rolle–Lagrange constants $\rho$ and $C_{\mathrm{ode}}$ (`S5.6`), the cover-error bounds (`S5.8`–`S5.11`), the exact rational balance constants (`S6.2`, `S6.3`), and the threshold evaluations at $k_0 = 10^{200}$ (`S7.1`). Every inequality is also reduced monotonically in $k$ (or $K$, $M$, $n$) to its boundary value, as verified in the text.

### 1.4. Master table of constants and notation

Table 1 collects all fixed numerical constants used in the proof.

| Section | Constant | Exact value | Role |
| --- | --- | --- | --- |
| 1, 7 | $k_0$, $M_0$ | $10^{200}$, $10^{200}$ | Parameter and scale thresholds |
| 3 | $\epsilon$, $m_0$, $\eta_d$ | $1/500$, $2^{14} = 16384$, $10^{-5}$ | Clock slack, block length, distortion tolerance |
| 3 | $\delta$, $C_{\mathrm{dbl}}$ | $1/1000$, $10^5$ | $\delta_{\mathrm{can}} - \epsilon$, doubling additive constant |
| 4 | $c_{\mathrm{pre}}$, $\alpha_{\mathrm{pre}}$ | $17/20$, $7/10$ | Prefix-growth rate, $2c_{\mathrm{pre}} - 1$ |
| 4 | $\beta_{\mathrm{br}}$, $\kappa_{\mathrm{br}}$, $B$ | $1/50$, $1/16$, $16$ | Bridge defect, window ratio, $1/\kappa_{\mathrm{br}}$ |
| 4 | $\sigma_{\mathrm{br}}$, $C_{\mathrm{br}}$ | $1/100$, $4096$ | Bridge error exponent and prefactor |
| 5 | $c_{\mathrm{hyp}}$, $c_1$, $\delta_{\mathrm{can}}$ | $19/20$, $21/25$, $3/1000$ | Hyperbolic rates, cancellation defect |
| 5 | $\rho_{\mathrm{match}}$, $t_{\min}$ | $11/20$, $1000$ | Matching tolerance, minimum cancellation length |
| 5 | $\eta_{\mathrm{cov}}$, $\eta_E$, $N_{\mathrm{sub}}$, $N_{\mathrm{cov}}$ | $1/10$, $2/25$, $50$, $1000$ | Local cover length, ODE threshold, subintervals, interval cap |
| 5 | $C_{\mathrm{can}}$, $\gamma_{\mathrm{can}}$ | $20$, $1/50$ | Cancellation prefactor and exponential rate |
| 5 | $\zeta_{\mathrm{sl}}$, $B_{\mathrm{sl}}$, $\mu_{\mathrm{sl}}$ | $1/100$, $4 \cdot 10^{14}$, $2 \cdot 10^{-4}$ | Slow-slope pole width, cap, relative band |
| 5 | $w_0$, $d_0$, $r_*$ | $10^{-5}$, $10^{-6}$, $10^{-16}$ | Slow-slope regime cutoffs |
| 5 | $C_{\mathrm{opp}}$, $s_{\mathrm{opp}}$, $\zeta_{\mathrm{opp}}$, $\lambda_{\mathrm{opp}}$ | $10^{65}$, $10^{-66}$, $1/200$, $10^{-83}$ | Opposite-cosine ODE and alignment constants |
| 5 | $C_{\mathrm{gen}}$, $\zeta_{\mathrm{gen}}$, $H_0$ | $10^{73}$, $1/500$, $10^{14}$ | Generic ODE constant, pole width, cubic cap |
| 5 | $s_{\mathrm{lo}}$, $s_{\mathrm{hi}}$ | $10^{-122}$, $10^{-157}$ | Generic sublevel tolerances |
| 6 | $\beta$, $u_0$, $u_1$, $u_2$ | $9/500$, $\beta/8$, $\beta/3$, $5\beta/8$ | $\beta_{\mathrm{br}} - \epsilon$, cutoff thresholds |
| 6 | $M_1$, $R_1$, $k_t$, $K_1$ | $1024$, $4096$, $9$, $22$ | $64B$, $4M_1$, truncation shift, scale lag |
| 6 | $M_2$, $R_2$, $T_{\mathrm{mid}}$ | $2^{32}$, $6 \cdot 2^{32}$, $513$ | $M_1 2^{K_1}$, $6M_2$, $2B^2 + 1$ |
| 6 | $\zeta_1$, $\zeta_2$, $\zeta'$ | $\beta/(256 R_1)$, $\beta/(256 R_2)$, $\beta/(256 T_{\mathrm{mid}})$ | Grid and extension thresholds |
| 6 | $C_{\mathrm{bal}}$, $C_{\mathrm{rem}}$, $C_{\mathrm{quad}}$ | $5 \cdot 10^{11}$, $10^4$, $10^{71}$ | Balance inequality constants |

We write $\mathbb{P}(E) = m(E)$ and $\mathbb{E}[X] = \int_{\mathbb{T}^2} X\,dm$ for measurable subsets $E \subset \mathbb{T}^2$ and integrable functions $X$ on $\mathbb{T}^2$, and $|S|$ for one- or two-dimensional Lebesgue measure on $\mathbb{R}$, $\mathbb{T}$, or $\mathbb{R}^2$ (and for cardinality of a finite set when clear from context; we write $\#S$ when both could occur). We write $\mathbb{N} = \{1, 2, 3, \dots\}$, $(u)_+ = \max(u, 0)$, $(u)_- = \max(-u, 0)$, and $\|\cdot\|_\infty$ for the maximum norm on $\mathbb{R}^d$ and its induced matrix operator norm on $\mathbb{R}^2$ (namely the maximum absolute row sum). For $u = (u_1, u_2)^\top$ and $w = (w_1, w_2)^\top$ in $\mathbb{R}^2$, we write $u \wedge w = u_1 w_2 - u_2 w_1$ and $u \cdot w = u_1 w_1 + u_2 w_2$. The letter $e = \exp(1)$ denotes Euler's number (never subscripted in that role; $e_n$ denotes the mean shortfall and $e_j$ in Lemma 5.10 denotes an elementary symmetric polynomial).

---

## 2. Transfer matrices, entropy, and elementary tools

Throughout this section, $k > 0$ is arbitrary unless a stronger lower bound is stated, so $K = 2\pi k > 0$ and $M = K + 4 > 4$. Define the smooth functions $\phi, v : \mathbb{R} \to \mathbb{R}$ by

$$
\phi(x) = 2x + k\sin(2\pi x), \qquad v(x) = \phi'(x) = 2 + K\cos(2\pi x). \tag{7}
$$

Note that $\phi(x + \ell) = \phi(x) + 2\ell$ for all $\ell \in \mathbb{Z}$, that $v$ is $1$-periodic with $|v(x)| \le K + 2$, and that $|\phi^{(p)}(x)| \le (2\pi)^{p-1} K < (2\pi)^{p-1} M$ for every integer $p \ge 2$ and every $x \in \mathbb{R}$.

Let $\Pi : \mathbb{T}^2 \to \mathbb{T}^2$ be the linear involution $\Pi(x, y) = (x, x - y) \pmod{\mathbb{Z}^2}$, and denote its constant matrix $\begin{pmatrix} 1 & 0 \\ 1 & -1 \end{pmatrix}$ by the same symbol $\Pi$. For each $z \in \mathbb{T}^2$ and any real lift $(q_0, q_{-1}) \in \mathbb{R}^2$ of $\Pi(z)$, define the real orbit lift $(q_i)_{i \in \mathbb{Z}}$ recursively by

$$
q_{i+1} = \phi(q_i) - q_{i-1} \qquad (i \in \mathbb{Z}), \tag{8}
$$

solving forward for $i \ge 0$ and backward as $q_{i-1} = \phi(q_i) - q_{i+1}$ for $i \le -1$. For each $i \in \mathbb{Z}$, put $v_i = v(q_i)$ and

$$
A_i = \begin{pmatrix} v_i & -1 \\ 1 & 0 \end{pmatrix}, \qquad A_i^{-1} = \begin{pmatrix} 0 & 1 \\ -1 & v_i \end{pmatrix}.
$$

Define the transfer matrices $T_{a, b}$ for $a, b \in \mathbb{Z}$ by $T_{a, a} = I$, $T_{a, b} = A_{b-1} \cdots A_a$ for $a < b$, and $T_{a, b} = T_{b, a}^{-1} = A_b^{-1} \cdots A_{a-1}^{-1}$ for $a > b$. Set

$$
g(a, b) = \log_M \|T_{a, b}\|, \qquad (x \mid y)_w = \frac{1}{2}\big(g(x, w) + g(y, w) - g(x, y)\big) \qquad (a, b, x, y, w \in \mathbb{Z}). \tag{9}
$$

**Lemma 2.1.** *The following hold for every $k > 0$:*

1. *$\Pi^2 = I$, $\det \Pi = -1$, and $\Pi$ preserves $m$. The conjugate map $F_k = \Pi \circ f_k \circ \Pi^{-1}$ is given by $F_k(q_0, q_{-1}) = (\phi(q_0) - q_{-1}, q_0) \pmod{\mathbb{Z}^2}$. For any $z \in \mathbb{T}^2$ and any real lift $(q_0, q_{-1})$ of $\Pi(z)$, the sequence (8) satisfies $(q_i, q_{i-1}) \bmod \mathbb{Z}^2 = \Pi(f_k^i(z))$ for all $i \in \mathbb{Z}$. Shifting $(q_0, q_{-1})$ by a vector in $\mathbb{Z}^2$ shifts every $q_i$ by an integer, so $v_i$, $A_i$, $T_{a, b}$, and $g(a, b)$ are well-defined continuous functions of $z \in \mathbb{T}^2$ (and $z \mapsto (q_i, q_{i-1}) \bmod \mathbb{Z}^2$ preserves $m$).*
2. *For every $C \in \mathrm{SL}(2, \mathbb{R})$, $\|C^{-1}\| = \|C\| \ge 1$. For every $i \in \mathbb{Z}$, $A_i \in \mathrm{SL}(2, \mathbb{R})$,*

$$
\|A_i\| = \frac{|v_i| + \sqrt{v_i^2 + 4}}{2}, \qquad \max(1, |v_i|) \le \|A_i\| \le |v_i| + 1 < M,
$$

   *and $\|A_i\|_\infty = \|A_i^{-1}\|_\infty = |v_i| + 1 < M$.*
3. *For all $a, b, c, i \in \mathbb{Z}$, $T_{b, c} T_{a, b} = T_{a, c}$, $T_{a, b} \in \mathrm{SL}(2, \mathbb{R})$, $1 \le \|T_{a, b}\| = \|T_{b, a}\| \le M^{|b - a|}$, $\|T_{a, b}\|_\infty \le M^{|b - a|}$, and $T_{a, b}(f_k^i(z)) = T_{a+i, b+i}(z)$. Moreover, $T_{0, n}(z) = \Pi\, Df_k^n(z)\, \Pi^{-1}$ for all $n \in \mathbb{Z}$, and a real sequence $(u_r)_{r \in \mathbb{Z}}$ satisfies $u_{r+1} = v_r u_r - u_{r-1}$ for all $r \in \mathbb{Z}$ if and only if $(u_b, u_{b-1})^\top = T_{a, b} (u_a, u_{a-1})^\top$ for all $a, b \in \mathbb{Z}$.*
4. *For each $z \in \mathbb{T}^2$, $g$ is a pseudometric on $\mathbb{Z}$ with $0 \le g(a, b) \le |b - a|$, $g(a, b) \circ f_k^i = g(a + i, b + i)$, and $0 \le (x \mid y)_w \le \min(g(x, w), g(y, w))$.*

*Proof.* (1) Direct calculation gives $\Pi^2 = I$ and $\det \Pi = -1$ (check `S2.1`), so $\Pi$ is a linear automorphism of $\mathbb{T}^2$ with $|\det \Pi| = 1$ and preserves $m$. If $(q_0, q_{-1}) = \Pi(x, y) = (x, x - y)$, then $x + y + k\sin(2\pi x) = 2q_0 - q_{-1} + k\sin(2\pi q_0) = \phi(q_0) - q_{-1}$, and subtracting $y + k\sin(2\pi x)$ leaves $x = q_0$; hence $\Pi(f_k(x, y)) = (\phi(q_0) - q_{-1}, q_0) \pmod{\mathbb{Z}^2}$. Since $F_k^{-1}(u, w) = (w, \phi(w) - u) \pmod{\mathbb{Z}^2}$, induction in both directions gives $(q_i, q_{i-1}) \bmod \mathbb{Z}^2 = F_k^i(\Pi(z)) = \Pi(f_k^i(z))$. If $(q_0', q_{-1}') - (q_0, q_{-1}) \in \mathbb{Z}^2$, then $\phi(q_i + \ell) = \phi(q_i) + 2\ell$ and induction show $q_i' - q_i \in \mathbb{Z}$ for all $i$. Since $v$ is continuous and $1$-periodic, $v_i$, $A_i$, $T_{a, b}$, and $g(a, b)$ are independent of the lift and continuous in $z$. Both $\Pi$ and $f_k^i$ preserve $m$, so $\Pi \circ f_k^i$ does as well.

(2) The symmetric positive-definite matrix $C^\top C$ has eigenvalues $\sigma_+^2 \ge \sigma_-^2 > 0$ with $\sigma_+ \sigma_- = |\det C| = 1$, so $\|C\| = \sigma_+ \ge 1$ and $\|C^{-1}\| = \sigma_-^{-1} = \sigma_+ = \|C\|$. For $C = A_i$, $\det A_i = 1$ and $\sigma_+^2 + \sigma_-^2 = \operatorname{tr}(A_i^\top A_i) = v_i^2 + 2$, whence $(\sigma_+ - \sigma_-)^2 = v_i^2$ and $(\sigma_+ + \sigma_-)^2 = v_i^2 + 4$. Since $\sigma_+ \ge \sigma_- > 0$, adding $\sigma_+ - \sigma_- = |v_i|$ and $\sigma_+ + \sigma_- = \sqrt{v_i^2 + 4}$ yields $\|A_i\| = \frac{1}{2}(|v_i| + \sqrt{v_i^2 + 4})$. Because $|v_i| \le \sqrt{v_i^2 + 4} \le |v_i| + 2$ and $|v_i| \le K + 2$, we obtain $\max(1, |v_i|) \le \|A_i\| \le |v_i| + 1 \le K + 3 < M$. The row sums of $|A_i|$ and $|A_i^{-1}|$ are $|v_i| + 1$ and $1$, so $\|A_i\|_\infty = \|A_i^{-1}\|_\infty = |v_i| + 1 < M$.

(3) Write $T_{a, b} = T_{0, b} T_{0, a}^{-1}$ (verified directly from the definition in all six orderings of $0, a, b$); then $T_{b, c} T_{a, b} = T_{0, c} T_{0, a}^{-1} = T_{a, c}$ and $T_{a, b} \in \mathrm{SL}(2, \mathbb{R})$. Submultiplicativity of $\|\cdot\|$ and $\|\cdot\|_\infty$ together with (2) yields the norm bounds. Since $(q_{r+i}, q_{r+i-1})$ lifts $\Pi(f_k^r(f_k^i(z)))$, we have $A_r(f_k^i(z)) = A_{r+i}(z)$ and hence $T_{a, b}(f_k^i(z)) = T_{a+i, b+i}(z)$. Because $DF_k(q_r, q_{r-1}) = A_r$, the chain rule on $F_k^n = \Pi \circ f_k^n \circ \Pi^{-1}$ gives $T_{0, n}(z) = \Pi\, Df_k^n(z)\, \Pi^{-1}$. The recurrence $u_{r+1} = v_r u_r - u_{r-1}$ is equivalent to $(u_{r+1}, u_r)^\top = A_r (u_r, u_{r-1})^\top$, which iterates to $(u_b, u_{b-1})^\top = T_{a, b}(u_a, u_{a-1})^\top$.

(4) Taking $\log_M$ of (3) gives $g(a, a) = 0$, $g(a, b) = g(b, a) \in [0, |b - a|]$, $g(a, c) \le g(a, b) + g(b, c)$, and shift equivariance. The triangle inequality gives $g(x, y) \le g(x, w) + g(y, w)$ and $g(x, y) \ge |g(x, w) - g(y, w)|$, hence $0 \le (x \mid y)_w \le \min(g(x, w), g(y, w))$. $\square$

**Proposition 2.2.** *For every $k > 0$, the limit $\lambda_+(z) = \lim_{n \to \infty} n^{-1} \log \|Df_k^n(z)\|$ exists on a Borel set $\Omega_k \subset \mathbb{T}^2$ with $m(\Omega_k) = 1$, equals $\lim_{n \to \infty} n^{-1} \log \|T_{0, n}(z)\|$ on $\Omega_k$, satisfies $0 \le \lambda_+(z) \le \log M$, and obeys*

$$
h_m(f_k) = \int_{\mathbb{T}^2} \lambda_+(z)\, dm(z) = \lim_{n \to \infty} \frac{\log M}{n}\, \mathbb{E}[g(0, n)] \le \mathbb{E}[\log \|A_0\|]. \tag{10}
$$

*Moreover, for every $K \ge 2$ one has $\int_0^1 \log |2 + K\cos(2\pi q)|\, dq = \log(K/2) = \log(\pi k)$ and $\mathbb{E}[\log \|A_0\|] \ge \log(\pi k)$; and for every $K \ge 8$ (i.e. $k \ge 4/\pi$),*

$$
\mathbb{E}[\log \|A_0\|] \le \log(\pi k) + \frac{6}{K} < \log(\pi k) + \frac{1}{k}. \tag{11}
$$

*Proof.* The torus $\mathbb{T}^2$ is a smooth compact Riemannian manifold, $m$ is its normalized Riemannian volume, and $f_k$ is a $C^2$ diffeomorphism preserving $m$, matching the setting of [1, §1.1] (with natural logarithms for entropy and Lyapunov exponents as fixed in [1, §2.2, p. 64, and §3.2, (3.6)]). By the Oseledets–Millionshchikov theorem [1, Theorem 3.5], $m$-almost every $z \in \mathbb{T}^2$ is regular (in particular forward regular, with irregularity coefficient $\gamma(z) = 0$ in [1, §3.2]).

Fix a regular point $z$, and identify $T_z \mathbb{T}^2$ and $T_z^* \mathbb{T}^2$ with $\mathbb{R}^2$ via the standard orthonormal frame and Euclidean inner product. Let $\chi_1(z) < \dots < \chi_{s(z)}(z)$ ($s(z) \in \{1, 2\}$) be the distinct values of the characteristic exponent $\chi^+(z, u) = \limsup_{n \to \infty} n^{-1} \log \|Df_k^n(z) u\|$ on $\mathbb{R}^2 \setminus \{0\}$, with multiplicities $q_i(z)$ summing to $2$. By [1, Theorem 3.4(1)–(2)], $\mathbb{R}^2 = \bigoplus_{i=1}^{s(z)} E_i(z)$ with $\lim_{n \to \infty} n^{-1} \log \|Df_k^n(z) u\| = \chi_i(z)$ for every nonzero $u \in E_i(z)$. Choose unit vectors $u_1, u_2$ forming a basis of $\mathbb{R}^2$ with $u_1, u_2 \in E_1(z)$ if $s(z) = 1$, and $u_1 \in E_1(z)$, $u_2 \in E_2(z)$ if $s(z) = 2$. For any unit vector $u = \alpha_1 u_1 + \alpha_2 u_2$, Cramer's rule gives $|\alpha_1| = |u \wedge u_2| / |u_1 \wedge u_2| \le |u_1 \wedge u_2|^{-1}$ and likewise $|\alpha_2| \le |u_1 \wedge u_2|^{-1}$, so

$$
\|Df_k^n(z) u_2\| \le \|Df_k^n(z)\| \le |u_1 \wedge u_2|^{-1} \big(\|Df_k^n(z) u_1\| + \|Df_k^n(z) u_2\|\big).
$$

Taking $n^{-1}\log$ and letting $n \to \infty$ shows that $\lambda_+(z) = \lim_{n \to \infty} n^{-1} \log \|Df_k^n(z)\|$ exists and equals $\chi_{s(z)}(z)$. The set $\Omega_k$ of all $z \in \mathbb{T}^2$ for which $\liminf_{n \to \infty} n^{-1}\log\|Df_k^n(z)\| = \limsup_{n \to \infty} n^{-1}\log\|Df_k^n(z)\|$ is finite is Borel (since each $z \mapsto \|Df_k^n(z)\|$ is continuous) and contains all regular points, so $m(\Omega_k) = 1$, and $\lambda_+$ is Borel measurable on $\Omega_k$. (Equivalence of any two norms on $\mathbb{R}^2$ adds $O(1/n)$ to $n^{-1}\log\|Df_k^n(z)\|$, leaving $\lambda_+(z)$ unchanged.) By Lemma 2.1(3), $\|\Pi\|^{-2} \|Df_k^n(z)\| \le \|T_{0, n}(z)\| \le \|\Pi\|^2 \|Df_k^n(z)\|$ (since $\Pi^{-1} = \Pi$), so $\lambda_+(z) = \lim_{n \to \infty} n^{-1}\log\|T_{0, n}(z)\|$ on $\Omega_k$. Because $0 \le n^{-1}\log\|T_{0, n}(z)\| \le \log M$, we have $0 \le \lambda_+(z) \le \log M$, and the bounded convergence theorem gives $\int_{\mathbb{T}^2} \lambda_+\, dm = \lim_{n \to \infty} n^{-1} (\log M)\, \mathbb{E}[g(0, n)]$. Moreover, $g(0, n) \le \sum_{i=0}^{n-1} \log_M \|A_i\|$ and $f_k$-invariance of $m$ give $n^{-1}(\log M)\,\mathbb{E}[g(0, n)] \le \mathbb{E}[\log\|A_0\|]$ (and similarly $\int_{\mathbb{T}^2} \lambda_+\, dm \le \int_{\mathbb{T}^2} \log\|Df_k\|\, dm$).

Next we identify the integrand in Pesin's entropy formula at a regular point $z$. Put $J_0 = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$, which is orthogonal. For any $C = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}(2, \mathbb{R})$, one has $(C^\top)^{-1} = \begin{pmatrix} d & -c \\ -b & a \end{pmatrix} = J_0 C J_0^{-1}$. Since $Df_k^n(z) \in \mathrm{SL}(2, \mathbb{R})$, the adjoint exponent $\chi^{+\prime}$ of the codifferential $((Df_k^n(z))^\top)^{-1}$ [1, §3.2] satisfies $\chi^{+\prime}(z, \varphi) = \chi^+(z, J_0^{-1} \varphi)$ for every $\varphi \in \mathbb{R}^2 \setminus \{0\}$. Because $z$ is forward regular ($\gamma(z) = 0$), the adjointness inequality [1, (3.9)] and [1, Theorem 3.1] yield a basis $(w_1, w_2)$ of $\mathbb{R}^2$ with dual basis $(w_1', w_2')$ such that $\chi^+(z, w_1) + \chi^{+\prime}(z, w_1') = 0$. Since $w_1' \cdot w_2 = 0$ and $w_1' \ne 0$, the vector $w_1'$ is a nonzero scalar multiple of $J_0 w_2$, so $J_0^{-1} w_1'$ is a nonzero scalar multiple of $w_2$ and hence $\chi^{+\prime}(z, w_1') = \chi^+(z, w_2)$. Thus $\chi^+(z, w_1) + \chi^+(z, w_2) = 0$. Let $k(z)$ denote the number of strictly negative values among $\chi_1(z), \dots, \chi_{s(z)}(z)$.

- If $s(z) = 1$, then $\chi^+(z, w_1) = \chi^+(z, w_2) = \chi_1(z)$, so $\chi_1(z) = 0 = \lambda_+(z)$, $k(z) = 0$, and the empty sum $-\sum_{i=1}^{k(z)} q_i(z) \chi_i(z)$ equals $0 = \lambda_+(z)$.
- If $s(z) = 2$, then $\chi_1(z) < \chi_2(z)$, $q_1(z) = q_2(z) = 1$, and $\dim E_1(z) = 1$. From $0 < |u_1 \wedge u_2| = |(Df_k^n(z) u_1) \wedge (Df_k^n(z) u_2)| \le \|Df_k^n(z) u_1\| \|Df_k^n(z) u_2\|$, taking $n^{-1}\log$ gives $\chi_1(z) + \chi_2(z) \ge 0$, whence $\chi_2(z) > 0$. Since $w_1, w_2$ are linearly independent, they cannot both lie in $E_1(z)$, so $\max(\chi^+(z, w_1), \chi^+(z, w_2)) = \chi_2(z)$; since $\chi^+(z, w_1) + \chi^+(z, w_2) = 0 < 2\chi_2(z)$, they cannot both equal $\chi_2(z)$. Therefore $\chi_1(z) + \chi_2(z) = 0$, so $\chi_1(z) = -\chi_2(z) < 0 < \chi_2(z) = \lambda_+(z)$, $k(z) = 1$, and $-q_1(z) \chi_1(z) = \lambda_+(z)$.

By Pesin's entropy formula [1, Theorem 5.1, (5.0)], $h_m(f_k) = -\int_{\mathbb{T}^2} \sum_{i=1}^{k(z)} q_i(z) \chi_i(z)\, dm(z) = \int_{\mathbb{T}^2} \lambda_+(z)\, dm(z)$, proving (10).

Now let $K \ge 2$, and pick $\alpha \in [0, \pi]$ with $\cos\alpha = -2/K$. Then $2 + K\cos(2\pi q) = K(\cos(2\pi q) - \cos\alpha) = -2K \sin(\pi q - \alpha/2)\sin(\pi q + \alpha/2)$ (check `S2.4`). For $q \in (0, 1/2]$, concavity of $\sin$ on $[0, \pi/2]$ gives $2q \le \sin(\pi q) \le 1$, so $0 \le -\log\sin(\pi q) \le -\log(2q)$, and $\int_0^{1/2} (-\log(2q))\, dq = 1/2 < \infty$. By symmetry $q \mapsto 1 - q$, the $1$-periodic function $q \mapsto \log|\sin(\pi q)|$ is integrable on $[0, 1]$ with finite integral $I := \int_0^1 \log|\sin(\pi q)|\, dq$. By $1$-periodicity, $\int_0^1 \log|\sin(\pi q + c)|\, dq = I$ for every $c \in \mathbb{R}$, and substituting $u = 2q$ gives $\int_0^1 \log|\sin(2\pi q)|\, dq = \frac{1}{2}\int_0^2 \log|\sin(\pi u)|\, du = I$. Integrating $\log|\sin(2\pi q)| = \log 2 + \log|\sin(\pi q)| + \log|\sin(\pi q + \pi/2)|$ (valid for $q \notin \frac{1}{2}\mathbb{Z}$) gives $I = \log 2 + 2I$, so $I = -\log 2$. Therefore

$$
\int_0^1 \log |2 + K\cos(2\pi q)|\, dq = \log(2K) + 2I = \log(K/2) = \log(\pi k).
$$

Since $q_0 \bmod 1 = x$ is uniformly distributed on $[0, 1]$ and $\|A_0\| \ge |v(q_0)|$, we obtain $\mathbb{E}[\log\|A_0\|] \ge \log(\pi k)$.

Finally, suppose $K \ge 8$, and put $\Delta(q) = \log(\|A_0(q)\| / |v(q)|) \ge 0$ whenever $v(q) \ne 0$, where $\|A_0(q)\| = \frac{1}{2}(|v(q)| + \sqrt{v(q)^2 + 4})$. If $0 < |v(q)| < 2$, then $\|A_0(q)\| < 1 + \sqrt{2} < 3$, so $\Delta(q) \le \log(3/|v(q)|)$. If $|v(q)| \ge 2$, then using $\sqrt{1 + t} \le 1 + t/2$ and $\log(1 + t) \le t$ for $t \ge 0$,

$$
\Delta(q) = \log \frac{1 + \sqrt{1 + 4/v(q)^2}}{2} \le \log\big(1 + v(q)^{-2}\big) \le v(q)^{-2}.
$$

Whenever $|v(q)| \le K/2$, we have $|\cos(2\pi q)| \le (K/2 + 2)/K \le 3/4$, hence $|\sin(2\pi q)| \ge \sqrt{7}/4 > 1/2$ and $|v'(q)| = 2\pi K |\sin(2\pi q)| \ge \pi K$. Since $v$ is strictly decreasing on $[0, 1/2]$ and $v(1 - q) = v(q)$, substituting $u = v(q)$ on $\{q \in [0, 1/2] : |v(q)| \le K/2\}$ yields

$$
\int_{\{q \in [0, 1] : 0 < |v(q)| < 2\}} \Delta(q)\, dq \le \frac{2}{\pi K} \int_{-2}^2 \log\frac{3}{|u|}\, du = \frac{8}{\pi K}\left(1 + \log\frac{3}{2}\right),
$$

$$
\int_{\{q \in [0, 1] : 2 \le |v(q)| \le K/2\}} \Delta(q)\, dq \le \frac{4}{\pi K} \int_2^{K/2} u^{-2}\, du \le \frac{2}{\pi K}.
$$

On $\{q \in [0, 1] : |v(q)| > K/2\}$, we have $\Delta(q) \le 4/K^2 \le 1/(2K)$ since $K \ge 8$. Adding the three bounds and noting that $\{v = 0\}$ is finite gives

$$
\mathbb{E}[\log\|A_0\|] - \log(\pi k) \le \left(\frac{8}{\pi}\left(1 + \log\frac{3}{2}\right) + \frac{2}{\pi} + \frac{1}{2}\right) \frac{1}{K} < \frac{6}{K} < \frac{1}{k},
$$

since the parenthesized constant is less than $6$ and $6 < 2\pi$ (check `S2.3`). This proves (11). $\square$

**Lemma 2.3 (Pliss counting).** *Let $N \ge 1$, $c \in (0, 1)$, and $\Gamma \ge 0$. Suppose $a_1, \dots, a_N \in \mathbb{R}$ satisfy $a_r \le 1$ for all $1 \le r \le N$ and $\sum_{r=1}^N (1 - a_r) \le \Gamma$.*

1. *The set of indices $i \in \{0, \dots, N - 1\}$ for which $\sum_{r=i+1}^l a_r < c(l - i)$ for some $l \in \{i + 1, \dots, N\}$ has cardinality at most $\Gamma / (1 - c)$.*
2. *The set of indices $j \in \{1, \dots, N\}$ for which $\sum_{r=l+1}^j a_r < c(j - l)$ for some $l \in \{0, \dots, j - 1\}$ has cardinality at most $\Gamma / (1 - c)$.*

*Proof.* For (1), put $S_0 = 0$, $S_j = \sum_{r=1}^j (a_r - c)$, and $R_j = \min_{j \le l \le N} S_l$ for $0 \le j \le N$. Call $i \in \{0, \dots, N - 1\}$ good if $S_l \ge S_i$ for all $i < l \le N$, equivalently $R_i = S_i$. If $i$ is good, then $R_{i+1} - R_i \le S_{i+1} - S_i = a_{i+1} - c \le 1 - c$. If $i$ is not good, then $S_i > R_i = \min(S_i, R_{i+1})$, so $R_{i+1} - R_i = 0$. Letting $N_{\mathrm{good}}$ be the number of good indices,

$$
(1 - c) N_{\mathrm{good}} \ge \sum_{i=0}^{N-1} (R_{i+1} - R_i) = R_N - R_0 \ge S_N - S_0 = (1 - c) N - \sum_{r=1}^N (1 - a_r) \ge (1 - c) N - \Gamma.
$$

Thus $N - N_{\mathrm{good}} \le \Gamma / (1 - c)$. Applying (1) to the reversed sequence $\tilde a_r = a_{N + 1 - r}$ and setting $j = N - i$ yields (2). $\square$

**Lemma 2.4 (Jacobi Dirichlet Green matrix).** *Let $a, b \in \mathbb{Z}$ with $b \ge a + 2$, and let $w_p \in \mathbb{R}$ for $a < p < b$. Let $J$ be the $(b - a - 1) \times (b - a - 1)$ matrix indexed by $a < l, p < b$ with $J_{pp} = w_p$, $J_{lp} = -1$ when $|l - p| = 1$, and $J_{lp} = 0$ otherwise. Let $(t_p)_{p=a}^b$ solve $t_{p+1} = w_p t_p - t_{p-1}$ ($a < p < b$) with $t_a = 0$ and $t_{a+1} = 1$. Then $\det J = t_b$. If $t_b \ne 0$, then there is a unique solution $(U_p)_{p=a}^b$ of the same recurrence with $U_a = 1$ and $U_b = 0$, and $J$ is invertible with*

$$
(J^{-1})_{lp} = t_{\min(l, p)} U_{\max(l, p)} \qquad (a < l, p < b). \tag{12}
$$

*Proof.* We prove $\det J = t_b$ by induction on $d = b - a - 1 \ge 1$. For $d = 1$, $\det J = w_{a+1} = t_{a+2}$. For $d = 2$, $\det J = w_{a+2} w_{a+1} - 1 = w_{a+2} t_{a+2} - t_{a+1} = t_{a+3}$. For $d \ge 3$, cofactor expansion along the last row and then along the last column of the $(b - 1, b - 2)$ minor gives $\det J = w_{b-1} t_{b-1} - t_{b-2} = t_b$.

Assume $t_b \ne 0$. Let $(\tilde t_p)_{p=a}^b$ solve the recurrence with $\tilde t_a = 1$ and $\tilde t_{a+1} = 0$. Any solution $(U_p)$ with $U_a = 1$ agrees with $\tilde t + U_{a+1} t$ at $a$ and $a + 1$, hence everywhere, so $U_b = 0$ holds if and only if $U_{a+1} = -\tilde t_b / t_b$; this gives existence and uniqueness. For $a < p < b$,

$$
U_p t_{p+1} - U_{p+1} t_p = U_p(w_p t_p - t_{p-1}) - (w_p U_p - U_{p-1}) t_p = U_{p-1} t_p - U_p t_{p-1},
$$

so $U_{p-1} t_p - U_p t_{p-1} = U_a t_{a+1} - U_{a+1} t_a = 1$ for all $a + 1 \le p \le b$. Set $G_{lp} = t_{\min(l, p)} U_{\max(l, p)}$ for $a \le l \le b$ and $a < p < b$. Since $G_{ap} = t_a U_p = 0$ and $G_{bp} = t_p U_b = 0$, the product of $J$ with the restriction of $G$ to $a < l, p < b$ has $(l, p)$ entry $-G_{l-1, p} + w_l G_{lp} - G_{l+1, p}$. This equals $U_p(-t_{l-1} + w_l t_l - t_{l+1}) = 0$ for $l < p$, $t_p(-U_{l-1} + w_l U_l - U_{l+1}) = 0$ for $l > p$, and $-t_{p-1} U_p + t_p(w_p U_p - U_{p+1}) = U_{p-1} t_p - U_p t_{p-1} = 1$ for $l = p$. Hence (12) holds. $\square$

**Lemma 2.5 (Gromov hyperbolicity).** *Put $\delta_H = \log_M 2$. For every $z \in \mathbb{T}^2$ and all $x, y, u, w \in \mathbb{Z}$,*

$$
(x \mid u)_w \ge \min\big((x \mid y)_w,\, (y \mid u)_w\big) - \delta_H. \tag{13}
$$

*Proof.* Set $(x_1, x_2, x_3, x_4) = (x, y, u, w)$ and $d_{ab} = \|T_{x_a, x_b}\| \ge 1$. For any $C = \begin{pmatrix} c_1 & c_2 \\ c_3 & c_4 \end{pmatrix} \in \mathrm{SL}(2, \mathbb{R})$ with singular values $\sigma_+ = \|C\|$ and $\sigma_- = \|C\|^{-1}$, writing $\mathrm{i} = \sqrt{-1}$ and $\zeta_0 = (\mathrm{i}, 1)^\top \in \mathbb{C}^2$, we have $\det(C\zeta_0, \zeta_0) = (c_2 + c_3) + \mathrm{i}(c_1 - c_4)$, so

$$
|\det(C\zeta_0, \zeta_0)|^2 = c_1^2 + c_2^2 + c_3^2 + c_4^2 - 2(c_1 c_4 - c_2 c_3) = \sigma_+^2 + \sigma_-^2 - 2 = \big(\|C\| - \|C\|^{-1}\big)^2.
$$

Define $\xi_a = T_{0, x_a}^{-1} \zeta_0 \in \mathbb{C}^2$ for $a \in \{1, 2, 3, 4\}$. Since $\det T_{0, x_b} = 1$ and $T_{0, x_b} T_{0, x_a}^{-1} = T_{x_a, x_b}$, we obtain $|\det(\xi_a, \xi_b)| = |\det(T_{x_a, x_b} \zeta_0, \zeta_0)| = d_{ab} - d_{ab}^{-1}$. The Plücker identity $\det(\xi_1, \xi_3)\det(\xi_2, \xi_4) = \det(\xi_1, \xi_2)\det(\xi_3, \xi_4) + \det(\xi_1, \xi_4)\det(\xi_2, \xi_3)$ holds for all vectors in $\mathbb{C}^2$ by direct expansion (check `S2.2`).

We claim $d_{13} d_{24} \le 4 \max(d_{12} d_{34}, d_{14} d_{23})$. If $d_{13} \le 2$, then $d_{24} \le d_{12} d_{13} d_{34}$ gives $d_{13} d_{24} \le d_{13}^2 d_{12} d_{34} \le 4 d_{12} d_{34}$. If $d_{24} \le 2$, then $d_{13} \le d_{12} d_{24} d_{34}$ gives $d_{13} d_{24} \le 4 d_{12} d_{34}$. If $d_{13} > 2$ and $d_{24} > 2$, then $d_{13} - d_{13}^{-1} > \frac{3}{4} d_{13}$ and $d_{24} - d_{24}^{-1} > \frac{3}{4} d_{24}$, while $|\det(\xi_a, \xi_b)| \le d_{ab}$, so the Plücker identity yields

$$
\frac{9}{16} d_{13} d_{24} \le d_{12} d_{34} + d_{14} d_{23} \le 2 \max(d_{12} d_{34}, d_{14} d_{23}),
$$

and $\frac{32}{9} \le 4$. Taking $\log_M$ gives $g(x, u) + g(y, w) \le \max(g(x, y) + g(u, w),\, g(x, w) + g(y, u)) + 2\delta_H$. Subtracting this from $g(x, w) + g(y, w) + g(u, w)$ and dividing by $2$ yields (13). $\square$

**Lemma 2.6 (Straight-stretch estimate).** *Let $N \ge 1$ and let $x_0, x_1, \dots, x_N \in \mathbb{Z}$. Put $l_t = g(x_t, x_{t+1})$ for $0 \le t < N$ and $\kappa_t = (x_{t-1} \mid x_{t+1})_{x_t}$ for $1 \le t < N$. If $l_t > \kappa_t + \kappa_{t+1} + 2\delta_H$ for every $1 \le t \le N - 2$, then*

$$
g(x_0, x_N) \ge \sum_{t=0}^{N-1} l_t - 2 \sum_{t=1}^{N-1} (\kappa_t + \delta_H). \tag{14}
$$

*Proof.* For $N = 1$ the inequality is an equality. For $N \ge 2$, we prove $(x_0 \mid x_{t+1})_{x_t} \le \kappa_t + \delta_H$ for $1 \le t \le N - 1$ by induction on $t$. For $t = 1$, $(x_0 \mid x_2)_{x_1} = \kappa_1 \le \kappa_1 + \delta_H$. Given the bound at $t - 1$ (with $2 \le t \le N - 1$), the identity $(x_0 \mid x_{t-1})_{x_t} + (x_0 \mid x_t)_{x_{t-1}} = g(x_{t-1}, x_t) = l_{t-1}$ and the hypothesis at $t - 1$ give

$$
(x_0 \mid x_{t-1})_{x_t} \ge l_{t-1} - \kappa_{t-1} - \delta_H > \kappa_t + \delta_H.
$$

By Lemma 2.5, $\kappa_t = (x_{t-1} \mid x_{t+1})_{x_t} \ge \min((x_{t-1} \mid x_0)_{x_t},\, (x_0 \mid x_{t+1})_{x_t}) - \delta_H$. Since the first argument strictly exceeds $\kappa_t + \delta_H$, we must have $(x_0 \mid x_{t+1})_{x_t} \le \kappa_t + \delta_H$. Summing $g(x_0, x_{t+1}) - g(x_0, x_t) = l_t - 2(x_0 \mid x_{t+1})_{x_t} \ge l_t - 2(\kappa_t + \delta_H)$ over $t = 1, \dots, N - 1$ and adding $g(x_0, x_1) = l_0$ gives (14). $\square$

**Lemma 2.7 (Greedy covering on $\mathbb{T}$).** *Write $d_{\mathbb{T}}(x, y) = \min_{\ell \in \mathbb{Z}} |x - y - \ell|$ and $B(\theta, \rho) = \{x \in \mathbb{T} : d_{\mathbb{T}}(x, \theta) < \rho\}$. Let $\mathcal{K} \subset \mathbb{T}$ be compact and let $s : \mathcal{K} \to (0, 1/4)$ be continuous. Then there exists a finite (possibly empty) subset $\{\theta_1, \dots, \theta_q\} \subset \mathcal{K}$ such that the open arcs $B(\theta_\alpha, s(\theta_\alpha)/2)$ ($1 \le \alpha \le q$) are pairwise disjoint, each of measure $s(\theta_\alpha)$, and every $\theta \in \mathcal{K}$ admits some $\alpha \in \{1, \dots, q\}$ with $s(\theta) \le s(\theta_\alpha)$ and $d_{\mathbb{T}}(\theta, \theta_\alpha) < s(\theta_\alpha)$.*

*Proof.* If $\mathcal{K} = \emptyset$, take $q = 0$. Otherwise $s_{\min} := \min_{\mathcal{K}} s > 0$. Set $\mathcal{K}_1 = \mathcal{K}$. Whenever $\mathcal{K}_\alpha$ is nonempty and compact, choose $\theta_\alpha \in \mathcal{K}_\alpha$ attaining $\max_{\mathcal{K}_\alpha} s$, and set

$$
\mathcal{K}_{\alpha+1} = \Big\{\theta \in \mathcal{K}_\alpha : d_{\mathbb{T}}(\theta, \theta_\alpha) \ge \tfrac{1}{2}\big(s(\theta) + s(\theta_\alpha)\big)\Big\},
$$

which is closed in $\mathcal{K}_\alpha$ and hence compact. For $1 \le \alpha < \nu$, we have $\theta_\nu \in \mathcal{K}_{\alpha+1}$, so $d_{\mathbb{T}}(\theta_\nu, \theta_\alpha) \ge \frac{1}{2}(s(\theta_\nu) + s(\theta_\alpha))$, and the triangle inequality implies $B(\theta_\alpha, s(\theta_\alpha)/2) \cap B(\theta_\nu, s(\theta_\nu)/2) = \emptyset$. Because $s(\theta_\alpha)/2 < 1/8 < 1/2$, each arc has measure $s(\theta_\alpha) \ge s_{\min}$, so $\alpha s_{\min} \le 1$; hence the procedure terminates at some $q \le 1/s_{\min}$ with $\mathcal{K}_{q+1} = \emptyset$. For any $\theta \in \mathcal{K}$, let $\alpha \in \{1, \dots, q\}$ be the least index with $\theta \notin \mathcal{K}_{\alpha+1}$. Then $\theta \in \mathcal{K}_\alpha$, so $s(\theta) \le s(\theta_\alpha)$ and $d_{\mathbb{T}}(\theta, \theta_\alpha) < \frac{1}{2}(s(\theta) + s(\theta_\alpha)) \le s(\theta_\alpha)$. $\square$

**Lemma 2.8 (Cosine measure and Faà di Bruno).**

1. *For every $u \in \mathbb{R}$, $|\cos(2\pi u)| \ge 4 \operatorname{dist}(u, \frac{1}{4} + \frac{1}{2}\mathbb{Z})$. For every $t \ge 0$, $|\{q \in [0, 1] : |\cos(2\pi q)| < t\}| \le t$.*
2. *For any $C^\infty$ functions $F : I_1 \to \mathbb{R}$ and $q : I_2 \to I_1$ on open intervals and any integer $p \ge 1$,*

$$
\frac{d^p}{d\xi^p}\big[F(q(\xi))\big] = \sum_{\mathcal{P}} F^{(|\mathcal{P}|)}(q(\xi)) \prod_{\beta \in \mathcal{P}} q^{(|\beta|)}(\xi),
$$

   *where $\mathcal{P}$ runs over all set partitions of $\{1, \dots, p\}$.*

*Proof.* (1) Put $d = \operatorname{dist}(u, \frac{1}{4} + \frac{1}{2}\mathbb{Z}) \in [0, 1/4]$. Then $|\cos(2\pi u)| = \sin(2\pi d) \ge \frac{2}{\pi}(2\pi d) = 4d$ by concavity of $\sin$ on $[0, \pi/2]$. For $t \ge 0$, if $|\cos(2\pi q)| < t$ then $d < t/4$. Since $[0, 1]$ contains the two points $1/4$ and $3/4$ of $\frac{1}{4} + \frac{1}{2}\mathbb{Z}$ (and every $q \in [0, 1]$ is at least as close to $\{1/4, 3/4\}$ as to any other point of $\frac{1}{4} + \frac{1}{2}\mathbb{Z}$), $\{q \in [0, 1] : |\cos(2\pi q)| < t\} \subset (1/4 - t/4, 1/4 + t/4) \cup (3/4 - t/4, 3/4 + t/4)$, which has measure at most $2(t/2) = t$.

(2) For $p = 1$ this is the chain rule. Given the identity for $p$, differentiating each summand by the product and chain rules either differentiates $F^{(|\mathcal{P}|)}(q(\xi))$ (producing the partition of $\{1, \dots, p + 1\}$ obtained by adjoining the singleton $\{p + 1\}$) or differentiates one factor $q^{(|\beta|)}(\xi)$ (producing the partition obtained by inserting $p + 1$ into $\beta$). Every partition of $\{1, \dots, p + 1\}$ arises in this way exactly once. $\square$

---

## 3. The block-averaged clock, short-time bound, and telescoping

Recall from Table 1 that $\epsilon = 1/500$, $m_0 = 2^{14} = 16384$, $\eta_d = 10^{-5}$, $\delta = \delta_{\mathrm{can}} - \epsilon = 1/1000$, and $C_{\mathrm{dbl}} = 10^5$.

**Definition 3.1.** For any integers $a \le b$ with $m_0 \mid (b - a)$ (not necessarily $m_0 \mid a$), define the block-averaged clock $W(a, b)$ and the defect $D(a, b)$ on $\mathbb{T}^2$ by

$$
W(a, b) = \sum_{t=0}^{(b - a)/m_0 - 1} \max\left((1 - \epsilon) m_0,\; \sum_{l = a + t m_0}^{a + (t + 1) m_0 - 1} \log_M \|A_l\|\right), \qquad D(a, b) = W(a, b) - g(a, b), \tag{15}
$$

with $W(a, a) = D(a, a) = 0$. When $a < b$ and $m_0 \mid (b - a)$, define the shortfall $h(a, b) = D(a, b) / (b - a)$, and for $n \in m_0 \mathbb{N}$ put $e_n = \mathbb{E}[h(0, n)]$. For $a \in \mathbb{Z}$ and $s \in m_0 \mathbb{N}$, define the jump and squared-variation observables

$$
J(a, a + 2s) = h(a, a + 2s) - \frac{h(a, a + s) + h(a + s, a + 2s)}{2}, \qquad V(a, a + 2s) = \big(h(a, a + s) - h(a + s, a + 2s)\big)^2. \tag{16}
$$

Finally, for $\delta_0 > 0$, $i \in \mathbb{Z}$, and $n \in \mathbb{N}$, define the cancellation event

$$
\mathrm{Can}_{\delta_0}(i, n) = \big\{z \in \mathbb{T}^2 : g(i - n, i) \ge (1 - \delta_0) n,\; g(i, i + n) \ge (1 - \delta_0) n,\; g(i - n, i + n) \le \delta_0 n\big\}. \tag{17}
$$

**Lemma 3.2.** *Let $k > 0$.*

1. *For all integers $a \le b$ with $m_0 \mid (b - a)$ and all $i \in \mathbb{Z}$, $W(a, b)$ and $D(a, b)$ are continuous on $\mathbb{T}^2$, satisfy $W(a, b) \circ f_k^i = W(a + i, b + i)$ and $D(a, b) \circ f_k^i = D(a + i, b + i)$ (and $h(a, b) \circ f_k^i = h(a + i, b + i)$ if $a < b$), and obey*

$$
\max\left((1 - \epsilon)(b - a),\; \sum_{l=a}^{b-1} \log_M \|A_l\|\right) \le W(a, b) \le b - a, \qquad 0 \le D(a, b) \le b - a.
$$

   *In particular, $h(a, b) \in [0, 1]$ and $g(a, b) \ge (1 - \epsilon - h(a, b))(b - a)$ whenever $a < b$.*
2. *For all integers $a \le b \le c$ with $m_0 \mid (b - a)$ and $m_0 \mid (c - b)$, one has $W(a, c) = W(a, b) + W(b, c)$ and*

$$
D(a, c) = D(a, b) + D(b, c) + 2(a \mid c)_b \ge D(a, b) + D(b, c). \tag{18}
$$

   *Moreover, $D(a, c) \le D(a, b) + 2(c - b)$ and $D(a, c) \le D(b, c) + 2(b - a)$, and*

$$
2(a \mid b)_c \ge 2 W(b, c) - 2 D(a, c), \qquad 2(b \mid c)_a \ge 2 W(a, b) - 2 D(a, c). \tag{19}
$$

3. *For all $a \in \mathbb{Z}$ and $s \in m_0 \mathbb{N}$, $J(a, a + 2s) = (a \mid a + 2s)_{a+s} / s \in [0, 1]$, $V(a, a + 2s) \in [0, 1]$, and $e_{2s} = e_s + \mathbb{E}[J(0, 2s)] = e_s + s^{-1} \mathbb{E}[(0 \mid 2s)_s]$. If $n, N \in m_0 \mathbb{N}$ and $n \mid N$, then $e_n \le e_N$.*

*Proof.* (1) Continuity and shift equivariance follow from Lemma 2.1(1),(3). Each of the $(b - a)/m_0$ blocks in (15) is bounded below by $(1 - \epsilon) m_0$ and by its sum of $\log_M \|A_l\|$, and above by $m_0$ since $\log_M \|A_l\| \le 1$. Because $0 \le g(a, b) \le \sum_{l=a}^{b-1} \log_M \|A_l\| \le W(a, b) \le b - a$, we get $0 \le D(a, b) \le b - a$, $h(a, b) \in [0, 1]$, and $g(a, b) = W(a, b) - D(a, b) \ge (1 - \epsilon - h(a, b))(b - a)$.

(2) Since $m_0 \mid (b - a)$, the block sum for $W(a, c)$ splits into those for $W(a, b)$ and $W(b, c)$. Subtracting $g(a, c) = g(a, b) + g(b, c) - 2(a \mid c)_b$ gives (18), as $(a \mid c)_b \ge 0$. Also $g(a, c) \ge g(a, b) - g(b, c) \ge g(a, b) - (c - b)$ and $W(b, c) \le c - b$, giving $D(a, c) = D(a, b) + W(b, c) + g(a, b) - g(a, c) \le D(a, b) + 2(c - b)$; symmetrically $D(a, c) \le D(b, c) + 2(b - a)$. Finally,

$$
2(a \mid b)_c = g(a, c) + g(b, c) - g(a, b) = 2 W(b, c) - D(a, c) - D(b, c) + D(a, b) \ge 2 W(b, c) - 2 D(a, c),
$$

because $D(b, c) \le D(a, c)$ and $D(a, b) \ge 0$ by (18). The second bound in (19) follows identically from $2(b \mid c)_a = 2 W(a, b) - D(a, c) - D(a, b) + D(b, c)$.

(3) Dividing (18) for $(a, a + s, a + 2s)$ by $2s$ gives $J(a, a + 2s) = (a \mid a + 2s)_{a+s} / s \in [0, 1]$ since $0 \le (a \mid a + 2s)_{a+s} \le g(a, a + s) \le s$. Clearly $V(a, a + 2s) \in [0, 1]$. Taking expectations at $a = 0$ and using $\mathbb{E}[h(s, 2s)] = \mathbb{E}[h(0, s)] = e_s$ gives $e_{2s} = e_s + \mathbb{E}[J(0, 2s)]$. If $N = q n$ with $q \in \mathbb{N}$, iterating (18) gives $D(0, N) \ge \sum_{t=0}^{q-1} D(tn, (t + 1)n)$; taking expectations and dividing by $N$ gives $e_N \ge e_n$. $\square$

**Lemma 3.3 (Negative-moment bound along $C^1$ curves).** *Put $J_{1/4} = \int_0^1 |\cos(2\pi q)|^{-1/4}\, dq$. Then $J_{1/4} < 1236/1000$. Moreover, assume $K \ge 10^{200}$ and put $\tau = 10^3 K^{-1/2}$. For every integer $N \ge 1$ and every $C^1$ function $\gamma : [0, 1] \to \mathbb{R}$ with $|\gamma'(x)| \le 1$ on $[0, 1]$, define $q_{-1}(x) = \gamma(x)$, $q_0(x) = x$, and $q_{i+1}(x) = \phi(q_i(x)) - q_{i-1}(x)$ for $i \ge 0$. Then there exists a Borel set $B_N(\gamma) \subset [0, 1]$ such that:*

1. *$|\cos(2\pi q_i(x))| \ge \tau$ for all $x \in [0, 1] \setminus B_N(\gamma)$ and all $0 \le i < N$;*
2. *$|B_N(\gamma)| \le 2 \tau N (1 + \eta_d)^N$;*
3. *$\displaystyle \int_{[0, 1] \setminus B_N(\gamma)} \prod_{i=0}^{N-1} |\cos(2\pi q_i(x))|^{-1/4}\, dx \le \big((1 + \eta_d)^2 J_{1/4}\big)^N$.*

*Proof.* By four-fold symmetry of $|\cos(2\pi q)|$ and the substitution $\theta = 2\pi(1/4 - q)$ on $[0, 1/4]$, we have $J_{1/4} = \frac{2}{\pi} \int_0^{\pi/2} (\sin\theta)^{-1/4}\, d\theta$. Set $\theta_r = r\pi/6$ and $y_r = \sin\theta_r$ for $r = 0, 1, 2, 3$, so $(y_0, y_1, y_2, y_3) = (0, 1/2, \sqrt{3}/2, 1)$. By concavity of $\sin$ on $[0, \pi/2]$, on each $[\theta_r, \theta_{r+1}]$ we have $\sin\theta \ge y_r + \frac{6(y_{r+1} - y_r)}{\pi}(\theta - \theta_r)$. Substituting $y$ for this affine lower bound gives

$$
J_{1/4} \le \sum_{r=0}^2 \frac{2}{\pi} \cdot \frac{\pi}{6(y_{r+1} - y_r)} \int_{y_r}^{y_{r+1}} y^{-1/4}\, dy = \frac{4}{9} \sum_{r=0}^2 \frac{y_{r+1}^{3/4} - y_r^{3/4}}{y_{r+1} - y_r} < \frac{1236}{1000},
$$

where the final numerical inequality is certified in check `S3.1`.

Now assume $K \ge 10^{200}$, so $\sqrt{K} \ge 10^{100} > 3$ and $\tau = 10^3 K^{-1/2} < 1/2$ (check `S3.2`). Put $G = \{x \in [0, 1] : |\cos(2\pi x)| \ge \tau\}$. With $\alpha_0 = \frac{1}{2\pi}\arcsin\tau \in (0, 1/12)$, the set $G$ is the disjoint union of the three closed intervals $I_1 = [0, \frac{1}{4} - \alpha_0]$, $I_2 = [\frac{1}{4} + \alpha_0, \frac{3}{4} - \alpha_0]$, and $I_3 = [\frac{3}{4} + \alpha_0, 1]$, and $|[0, 1] \setminus G| \le \tau$ by Lemma 2.8(1).

We induct on $N \ge 1$. For $N = 1$, take $B_1(\gamma) = [0, 1] \setminus G$, which is Borel; then (1) holds, $|B_1(\gamma)| \le \tau \le 2\tau(1 + \eta_d)$, and $\int_G |\cos(2\pi x)|^{-1/4}\, dx \le J_{1/4} \le (1 + \eta_d)^2 J_{1/4}$.

Assume the claim holds for $N$, and fix $\gamma$ as above. Put $F(x) = q_1(x) = \phi(x) - \gamma(x) \in C^1([0, 1])$. On $G$, we have

$$
|F'(x)| = |2 + K\cos(2\pi x) - \gamma'(x)| \ge K\tau - 3 = 1000\sqrt{K} - 3 \ge 999\sqrt{K}.
$$

On each $I_r$ ($r = 1, 2, 3$), $F'$ is continuous and nonzero, so $F|_{I_r}$ is strictly monotone and maps $I_r$ onto a closed interval $[y_-, y_+]$. Put $n_- = \lceil y_- \rceil$ and $n_+ = \lfloor y_+ \rfloor$. For each integer $\ell$ with $n_- \le \ell < n_+$, call $S = (F|_{I_r})^{-1}([\ell, \ell + 1])$ a full branch. Let $\mathcal{S}$ be the finite collection of all full branches across $r = 1, 2, 3$ (they are closed subintervals of $G$ with pairwise disjoint interiors, so $\sum_{S \in \mathcal{S}} |S| \le 1$), and put $R = G \setminus \bigcup_{S \in \mathcal{S}} S$ (a Borel set). On each $I_r$, the image $F(I_r \cap R)$ is either $[y_-, y_+]$ (if $n_- \ge n_+$, so $y_+ - y_- < 2$) or $[y_-, n_-) \cup (n_+, y_+]$ (if $n_- < n_+$, of total length $(n_- - y_-) + (y_+ - n_+) < 2$). Since $|F'| \ge 999\sqrt{K}$ on $I_r$, the mean value theorem gives $|I_r \cap R| \le 2/(999\sqrt{K})$, and summing over $r = 1, 2, 3$ yields $|R| \le 6/(999\sqrt{K}) < 1000/\sqrt{K} = \tau$ (check `S3.2`).

Fix a full branch $S \in \mathcal{S}$ with $F(S) = [\ell, \ell + 1]$, and put $V_S = \min_{x \in S} |F'(x)| \ge 999\sqrt{K}$. Then $1 = \int_S |F'(x)|\, dx \ge V_S |S|$, so $|S| \le 1/V_S$. For any $x, x' \in S$, since $|\phi''| \le 2\pi K$ and $|\gamma'| \le 1$,

$$
|F'(x) - F'(x')| \le |\phi'(x) - \phi'(x')| + |\gamma'(x)| + |\gamma'(x')| \le 2\pi K |S| + 2 \le \frac{2\pi K}{V_S} + 2.
$$

Choosing $x'$ with $|F'(x')| = V_S$ and dividing by $V_S$ gives, for all $x \in S$,

$$
\frac{|F'(x)|}{V_S} \le 1 + \frac{2\pi K}{V_S^2} + \frac{2}{V_S} \le 1 + \frac{2\pi}{999^2} + \frac{2}{999\sqrt{K}} \le 1 + \eta_d,
$$

since $K \ge 10^{200}$ (check `S3.2`). Hence $1 = \int_S |F'(x)|\, dx \le (1 + \eta_d) V_S |S|$, so $|F'(x)|^{-1} \le V_S^{-1} \le (1 + \eta_d)|S|$ for all $x \in S$. Likewise, for any $x, x' \in S$,

$$
\frac{|\cos(2\pi x')|}{|\cos(2\pi x)|} \le 1 + \frac{2\pi |S|}{\tau} \le 1 + \frac{2\pi}{999 \cdot 1000} \le 1 + \eta_d,
$$

(check `S3.2`), and raising to the power $1/4$ gives $\max_S |\cos(2\pi \cdot)|^{-1/4} \le (1 + \eta_d) \min_S |\cos(2\pi \cdot)|^{-1/4}$.

Define $\psi_S : [0, 1] \to S$ by $\psi_S(u) = (F|_S)^{-1}(u + \ell)$. By the inverse function theorem, $\psi_S$ is a $C^1$ diffeomorphism onto $S$ with $|\psi_S'(u)| = |F'(\psi_S(u))|^{-1} \le \min(1, (1 + \eta_d)|S|)$ (since $V_S \ge 999\sqrt{K} > 1$). Let $(\tilde q_i(u))_{i \ge -1}$ be the sequence generated from $\tilde q_{-1}(u) = \psi_S(u)$ and $\tilde q_0(u) = u$. For $x = \psi_S(u)$, we have $q_0(x) = \tilde q_{-1}(u)$ and $q_1(x) = \tilde q_0(u) + \ell$, so by Lemma 2.1(1), $q_{i+1}(x) - \tilde q_i(u) \in \mathbb{Z}$ and thus $|\cos(2\pi q_{i+1}(x))| = |\cos(2\pi \tilde q_i(u))|$ for all $i \ge 0$.

Apply the induction hypothesis to $\gamma_S = \psi_S$, and set

$$
B_{N+1}(\gamma) = ([0, 1] \setminus G) \cup R \cup \bigcup_{S \in \mathcal{S}} \psi_S\big(B_N(\psi_S)\big).
$$

Each $\psi_S$ is a homeomorphism onto the closed interval $S$, so $B_{N+1}(\gamma)$ is Borel. If $x \in [0, 1] \setminus B_{N+1}(\gamma)$, then $x \in S$ for some $S \in \mathcal{S}$, so $x \in G$ and $u = F(x) - \ell \notin B_N(\psi_S)$, giving $|\cos(2\pi q_0(x))| \ge \tau$ and $|\cos(2\pi q_{i+1}(x))| \ge \tau$ for $0 \le i < N$; this proves (1). For (2),

$$
|B_{N+1}(\gamma)| \le \tau + \tau + \sum_{S \in \mathcal{S}} \int_{B_N(\psi_S)} |\psi_S'(u)|\, du \le 2\tau + \sum_{S \in \mathcal{S}} (1 + \eta_d)|S| \cdot 2\tau N (1 + \eta_d)^N \le 2\tau(N + 1)(1 + \eta_d)^{N+1}.
$$

For (3), on each $S \in \mathcal{S}$, changing variables $x = \psi_S(u)$ gives

$$
\begin{aligned}
\int_{S \setminus B_{N+1}(\gamma)} \prod_{i=0}^N |\cos(2\pi q_i(x))|^{-1/4}\, dx
&\le \Big(\max_S |\cos(2\pi \cdot)|^{-1/4}\Big) \int_{[0, 1] \setminus B_N(\psi_S)} \prod_{i=0}^{N-1} |\cos(2\pi \tilde q_i(u))|^{-1/4}\, |\psi_S'(u)|\, du \\
&\le (1 + \eta_d)\Big(\min_S |\cos(2\pi \cdot)|^{-1/4}\Big) (1 + \eta_d)|S|\, \big((1 + \eta_d)^2 J_{1/4}\big)^N \\
&\le (1 + \eta_d)^2 \big((1 + \eta_d)^2 J_{1/4}\big)^N \int_S |\cos(2\pi x)|^{-1/4}\, dx.
\end{aligned}
$$

Summing over $S \in \mathcal{S}$ (whose interiors are pairwise disjoint subsets of $[0, 1]$) yields (3) for $N + 1$. $\square$

**Proposition 3.4 (Short-time shortfall bound).** *For every $K \ge 10^{200}$ and every $n \in m_0 \mathbb{N}$,*

$$
e_n \le 4 \cdot 10^7 K^{-1/2} + \frac{5n}{K}. \tag{20}
$$

*In particular, if $n \le \sqrt{K}$, then $e_n \le 5 \cdot 10^7 K^{-1/2}$.*

*Proof.* Note $M = K + 4 > K \ge M_0 = 10^{200}$. Split $D(0, n) = \big(W(0, n) - \sum_{i=0}^{n-1} \log_M \|A_i\|\big) + \big(\sum_{i=0}^{n-1} \log_M \|A_i\| - g(0, n)\big)$.

For the first part, by $f_k$-invariance of $m$ and (15),

$$
\frac{1}{n}\, \mathbb{E}\left[W(0, n) - \sum_{i=0}^{n-1} \log_M \|A_i\|\right] = \frac{1}{m_0}\, \mathbb{E}\left[W(0, m_0) - \sum_{i=0}^{m_0 - 1} \log_M \|A_i\|\right] \le \mathbb{P}(E),
$$

where $E = \big\{z \in \mathbb{T}^2 : \sum_{i=0}^{m_0 - 1} \log_M \|A_i\| < (1 - \epsilon) m_0\big\}$, because $\log_M \|A_i\| \ge 0$ implies $0 \le W(0, m_0) - \sum_{i=0}^{m_0 - 1} \log_M \|A_i\| \le (1 - \epsilon) m_0 \mathbf{1}_E \le m_0 \mathbf{1}_E$. Passing to coordinates $(q_0, q_{-1}) \in [0, 1]^2$ via the area-preserving map $\Pi$, the corresponding subset $\widetilde E \subset [0, 1]^2$ is relatively open (hence Borel). Fix any $q_{-1} \in [0, 1]$ and apply Lemma 3.3 with $N = m_0$ and the constant function $\gamma(x) \equiv q_{-1}$. For $x \in [0, 1] \setminus B_{m_0}(\gamma)$ and $0 \le i < m_0$, we have $|\cos(2\pi q_i(x))| \ge \tau = 10^3 K^{-1/2}$, so

$$
\frac{\|A_i\|}{M} \ge \frac{K|\cos(2\pi q_i(x))| - 2}{K + 4} \ge \left(1 - \frac{2}{1000\sqrt{K}}\right) \frac{K}{K + 4}\, |\cos(2\pi q_i(x))| \ge (1 - \eta_d) |\cos(2\pi q_i(x))|,
$$

because the prefactor increases with $K$ and exceeds $1 - \eta_d$ at $K = 10^{200}$ (check `S3.2`). If $(x, q_{-1}) \in \widetilde E$, then $\sum_{i=0}^{m_0 - 1} \log_M(\|A_i\|/M) < -\epsilon m_0$, equivalently $\prod_{i=0}^{m_0 - 1} (\|A_i\|/M)^{-1/4} > M^{\epsilon m_0 / 4}$. By Markov's inequality and Lemma 3.3,

$$
\begin{aligned}
\big|\{x \in [0, 1] : (x, q_{-1}) \in \widetilde E\}\big|
&\le |B_{m_0}(\gamma)| + M^{-\epsilon m_0 / 4} (1 - \eta_d)^{-m_0 / 4} \big((1 + \eta_d)^2 J_{1/4}\big)^{m_0} \\
&\le 3.9 \cdot 10^7 K^{-1/2} + \left(\frac{1237}{1000}\, M^{-\epsilon/4}\right)^{m_0},
\end{aligned}
$$

since $2 \cdot 10^3 m_0 (1 + \eta_d)^{m_0} < 3.9 \cdot 10^7$ and $(1 + \eta_d)^2 (1236/1000) (1 - \eta_d)^{-1/4} < 1237/1000$ (check `S3.2`). Because $\epsilon m_0 / 4 = 1024/125 > 1/2$ and $K < M$, we have

$$
\left(\frac{1237}{1000}\, M^{-\epsilon/4}\right)^{m_0} K^{1/2} \le \left(\frac{1237}{1000}\right)^{m_0} M^{1/2 - 1024/125} \le \left(\frac{1237}{1000}\right)^{m_0} M_0^{1/2 - 1024/125} < 1
$$

(check `S3.2`). Integrating over $q_{-1} \in [0, 1]$ by Fubini's theorem gives $\mathbb{P}(E) = |\widetilde E| \le (3.9 \cdot 10^7 + 1) K^{-1/2}$.

For the second part, put $G_n = \{z \in \mathbb{T}^2 : |v_i| \ge 3 \text{ for all } 0 \le i < n\}$. If $|v_0| < 3$, then $|\cos(2\pi q_0)| < 5/K$, so Lemma 2.8(1) and a union bound give $\mathbb{P}(G_n^c) \le n \mathbb{P}(|v_0| < 3) \le 5n/K$. On $G_n^c$, $n^{-1}(\sum_{i=0}^{n-1} \log_M \|A_i\| - g(0, n)) \le 1$. On $G_n$, define $t_{-1} = 0$, $t_0 = 1$, and $t_{i+1} = v_i t_i - t_{i-1}$ for $0 \le i < n$. By induction, $|t_i| \ge |t_{i-1}|$ and $|t_{i+1}| \ge |v_i||t_i| - |t_{i-1}| \ge (|v_i| - 1)|t_i| \ge 2|t_i|$ for all $0 \le i < n$. Hence $\|T_{0, n}\| \ge \|T_{0, n}(1, 0)^\top\| \ge |t_n| \ge \prod_{i=0}^{n-1} (|v_i| - 1)$. Since $\|A_i\| \le |v_i| + 1$ and $|v_i| - 1 \ge \frac{2}{3}|v_i|$ for $|v_i| \ge 3$, we have

$$
\log \frac{\|A_i\|}{|v_i| - 1} \le \log\left(1 + \frac{2}{|v_i| - 1}\right) \le \frac{3}{|v_i|}.
$$

Thus on $G_n$, $n^{-1}(\sum_{i=0}^{n-1} \log_M \|A_i\| - g(0, n)) \le \frac{1}{n \log M} \sum_{i=0}^{n-1} \frac{3}{|v_i|} \mathbf{1}_{\{|v_i| \ge 3\}}$. By Lemma 2.8(1),

$$
\mathbb{E}\left[\frac{3}{|v_0|} \mathbf{1}_{\{|v_0| \ge 3\}}\right] \le \frac{3}{\sqrt{K}} + \mathbb{P}\big(3 \le |v_0| < \sqrt{K}\big) \le \frac{3}{\sqrt{K}} + \frac{\sqrt{K} + 2}{K} \le \frac{5}{\sqrt{K}},
$$

since $2 < \sqrt{K}$. Combining both parts and using $3.9 \cdot 10^7 + 1 + 5/\log M_0 < 4 \cdot 10^7$ (check `S3.2`) yields (20). When $n \le \sqrt{K}$, $5n/K \le 5 K^{-1/2}$ and $4 \cdot 10^7 + 5 \le 5 \cdot 10^7$. $\square$

**Lemma 3.5 (Wing truncation and doubling).**

1. *Let $a \le i - t < i < i + t \le b$ be integers such that $m_0$ divides $t$, $i - a$, and $b - i$, and put $D_w = \max(D(a, i), D(i, b))$. Then*

$$
2(i - t \mid i + t)_i \ge \min\big(2(a \mid b)_i,\; 2 W(i - t, i) - 2 D_w,\; 2 W(i, i + t) - 2 D_w\big) - 4\delta_H. \tag{21}
$$

   *If in addition $(a \mid b)_i \ge t$, then $g(i - t, i + t) \le \epsilon t + 2 D_w + 4\delta_H$; and if moreover $2 D_w + 4\delta_H \le \delta t$, then $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(i, t)$.*
2. *Assume $M \ge M_0$ and that $\mathbb{P}(\mathrm{Can}_{\delta_{\mathrm{can}}}(i, t)) \le C_{\mathrm{can}} e^{-\gamma_{\mathrm{can}} t}$ for all $i \in \mathbb{Z}$ and all integers $t \ge t_{\min}$. Then for every $n \in m_0 \mathbb{N}$,*

$$
e_{2n} \le 4001\, e_n + \frac{C_{\mathrm{dbl}}}{n}. \tag{22}
$$

*Proof.* (1) Applying Lemma 2.5 twice at $i$ gives

$$
(i - t \mid i + t)_i \ge \min\big((i - t \mid a)_i,\, (a \mid i + t)_i\big) - \delta_H \ge \min\big((a \mid i - t)_i,\, (a \mid b)_i,\, (i + t \mid b)_i\big) - 2\delta_H.
$$

Multiplying by $2$ and substituting (19) (namely $2(a \mid i - t)_i \ge 2 W(i - t, i) - 2 D(a, i)$ and $2(i + t \mid b)_i \ge 2 W(i, i + t) - 2 D(i, b)$) yields (21). If $(a \mid b)_i \ge t$, then since $W(i - t, i), W(i, i + t) \in [(1 - \epsilon) t, t]$, we have $2(a \mid b)_i \ge 2t \ge 2\min(W(i - t, i), W(i, i + t)) - 2 D_w$, so (21) gives $2(i - t \mid i + t)_i \ge 2\min(W(i - t, i), W(i, i + t)) - 2 D_w - 4\delta_H$. Since $g \le W$,

$$
\begin{aligned}
g(i - t, i + t) &= g(i - t, i) + g(i, i + t) - 2(i - t \mid i + t)_i \\
&\le W(i - t, i) + W(i, i + t) - 2\min\big(W(i - t, i), W(i, i + t)\big) + 2 D_w + 4\delta_H \\
&= |W(i - t, i) - W(i, i + t)| + 2 D_w + 4\delta_H \le \epsilon t + 2 D_w + 4\delta_H.
\end{aligned}
$$

If also $2 D_w + 4\delta_H \le \delta t$, then $g(i - t, i + t) \le (\epsilon + \delta) t = \delta_{\mathrm{can}} t$, while $D(i - t, i) \le D_w \le \delta t$ and $D(i, i + t) \le D_w \le \delta t$ give $g(i - t, i) \ge (1 - \epsilon - \delta) t = (1 - \delta_{\mathrm{can}}) t$ and $g(i, i + t) \ge (1 - \delta_{\mathrm{can}}) t$. Hence $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(i, t)$.

(2) Fix $n \in m_0 \mathbb{N}$ and $z \in \mathbb{T}^2$. Put $P = (0 \mid 2n)_n \in [0, n]$, $t = m_0 \lfloor P / m_0 \rfloor \in \{0, m_0, \dots, n\}$, and $D_w = \max(D(0, n), D(n, 2n)) \le D(0, n) + D(n, 2n)$. Then $t \le P < t + m_0$. If $t < t_{\min}$, then $P < t_{\min} + m_0$. If $t \ge t_{\min}$ and $2 D_w + 4\delta_H > \delta t$, then $P < t + m_0 < \frac{2}{\delta} D_w + \frac{4\delta_H}{\delta} + m_0$. If $t \ge t_{\min}$ and $2 D_w + 4\delta_H \le \delta t$, then $0 \le n - t < n < n + t \le 2n$ and part (1) gives $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(n, t)$, with $P < t + m_0$. In all three cases,

$$
P \le \frac{2}{\delta}\big(D(0, n) + D(n, 2n)\big) + (t_{\min} + m_0) + \frac{4\delta_H}{\delta} + \sum_{r = t_{\min}}^n (r + m_0)\, \mathbf{1}_{\mathrm{Can}_{\delta_{\mathrm{can}}}(n, r)}.
$$

With $q = e^{-\gamma_{\mathrm{can}}} \in (0, 1)$, we have $\sum_{r = t_{\min}}^\infty (r + m_0) q^r = q^{t_{\min}} \big(\frac{t_{\min} + m_0}{1 - q} + \frac{q}{(1 - q)^2}\big)$. Since $\delta_H = \log 2 / \log M \le \log 2 / \log M_0$, check `S3.3` certifies that $(t_{\min} + m_0) + 4\delta_H/\delta + C_{\mathrm{can}} \sum_{r = t_{\min}}^\infty (r + m_0) q^r < C_{\mathrm{dbl}}$ and $1 + 4/\delta = 4001$. Taking expectations, using $\mathbb{E}[D(0, n) + D(n, 2n)] = 2n e_n$, dividing by $n$, and substituting into $e_{2n} = e_n + n^{-1}\mathbb{E}[P]$ yields (22). $\square$

**Lemma 3.6 (Dyadic telescoping of $J$ and $V$).** *Let $s_0 \in m_0 \mathbb{N}$ and $q \in \mathbb{N}$, and put $s_{\max} = 2^q s_0$. Then*

$$
\sum_{j=0}^{q-1} \mathbb{E}\big[J(0, 2^{j+1} s_0) + V(0, 2^{j+1} s_0)\big] \le 9\, e_{s_{\max}}. \tag{23}
$$

*Proof.* For any $s \in m_0 \mathbb{N}$, put $u = h(0, s)$, $w = h(s, 2s)$, $\bar u = (u + w)/2$, and $y = h(0, 2s) = \bar u + J(0, 2s)$. Since $\bar u, y \in [0, 1]$ and $J(0, 2s) \ge 0$, we have $y^2 - \bar u^2 = (y + \bar u) J(0, 2s) \le 2 J(0, 2s)$. Combining this with $\frac{1}{4} V(0, 2s) = \frac{1}{2}(u^2 + w^2) - \bar u^2$ gives $V(0, 2s) \le 2(u^2 + w^2) - 4 y^2 + 8 J(0, 2s)$. Taking expectations and using $\mathbb{E}[w^2] = \mathbb{E}[u^2]$ and $\mathbb{E}[J(0, 2s)] = e_{2s} - e_s$ yields

$$
\mathbb{E}[J(0, 2s) + V(0, 2s)] \le 4\big(\mathbb{E}[h(0, s)^2] - \mathbb{E}[h(0, 2s)^2]\big) + 9(e_{2s} - e_s).
$$

Summing over $s = 2^j s_0$ ($0 \le j < q$) and using $0 \le \mathbb{E}[h(0, s_0)^2] \le \mathbb{E}[h(0, s_0)] = e_{s_0}$ and $\mathbb{E}[h(0, s_{\max})^2] \ge 0$ gives $4 e_{s_0} + 9(e_{s_{\max}} - e_{s_0}) = 9 e_{s_{\max}} - 5 e_{s_0} \le 9 e_{s_{\max}}$. $\square$

---

## 4. The bridge product estimate

Throughout this section we assume $M \ge M_0 = 10^{200}$, and recall $c_{\mathrm{pre}} = 17/20$, $\alpha_{\mathrm{pre}} = 2 c_{\mathrm{pre}} - 1 = 7/10$, $\beta_{\mathrm{br}} = 1/50$, $\kappa_{\mathrm{br}} = 1/16$, $B = 16$, $\sigma_{\mathrm{br}} = 1/100$, and $C_{\mathrm{br}} = 4096$.

For $(x, y) \in \mathbb{R}^2$, write $(q_p(x, y))_{p \in \mathbb{Z}}$ for the real orbit lift defined by (8) with $(q_0(x, y), q_{-1}(x, y)) = (x, y)$, and identify $(x, y)$ with the point $z = \Pi^{-1}((x, y) \bmod \mathbb{Z}^2) \in \mathbb{T}^2$ when evaluating $v_p$, $A_p$, $T_{a, b}$, and $g(a, b)$. Let $(t^+_p)_{p \ge -1}$ solve $t^+_{p+1} = v_p t^+_p - t^+_{p-1}$ ($p \ge 0$) with $t^+_{-1} = 0$ and $t^+_0 = 1$; differentiating (8) with respect to $x$ gives $\partial_x q_p(x, y) = t^+_p(x, y)$ for all $p \ge -1$.

**Definition 4.1.** Let $B_+, B_- \ge 2$ be integers.

1. A point $z \in \mathbb{T}^2$ (or a lift $(x, y) \in \mathbb{R}^2$) has *forward prefix growth of length $B_+$* if $g(0, l) \ge c_{\mathrm{pre}} l$ for all $1 \le l \le B_+$, and is *forward $j$-eligible* (for $j \in \{B_+ - 1, B_+\}$) if in addition $|t^+_j| \ge \frac{1}{2} \|T_{0, B_+}\|$.
2. It has *backward prefix growth of length $B_-$* if $g(-l, 0) \ge c_{\mathrm{pre}} l$ for all $1 \le l \le B_-$, and is *backward $j$-eligible* (for $j \in \{B_- - 1, B_-\}$) if the reversed lift $(y, x)$ is forward $j$-eligible of length $B_-$.
3. For $L \ge 0$, $x_* \in \mathbb{Z}$, and $\rho \ge 0$, a function $\mathcal{O} : \mathbb{T}^2 \to \mathbb{R}$ is an *$L$-Lipschitz shortfall observable supported in $[x_* - \rho, x_* + \rho]$* if there exist finitely many pairs of integers $a'_r < b'_r$ ($1 \le r \le d$, $d \ge 1$) with $m_0 \mid (b'_r - a'_r)$ and $|a'_r - x_*|, |b'_r - x_*| \le \rho$, together with a function $\Psi : [0, 1]^d \to \mathbb{R}$ satisfying $|\Psi(u) - \Psi(w)| \le L \|u - w\|_\infty$ for all $u, w \in [0, 1]^d$, such that $\mathcal{O} = \Psi(h(a'_1, b'_1), \dots, h(a'_d, b'_d))$.

**Lemma 4.2 (Prefix growth and decaying Dirichlet solution).** *Assume $M \ge M_0$ and let $(x, y) \in \mathbb{R}^2$ have forward prefix growth of length $B_+ \ge 2$.*

1. *One has $\max(|t^+_{B_+}|, |t^+_{B_+ - 1}|) \ge \frac{1}{2} \|T_{0, B_+}\|$, so $(x, y)$ is forward $j$-eligible for at least one $j \in \{B_+ - 1, B_+\}$.*
2. *If $(x, y)$ is forward $j$-eligible for $j \in \{B_+ - 1, B_+\}$, then the unique solution $(U_p)_{p=-1}^j$ of $U_{p+1} = v_p U_p - U_{p-1}$ ($0 \le p < j$) with $U_{-1} = 1$ and $U_j = 0$ satisfies*

$$
|U_p| \le 12\, M^{-\alpha_{\mathrm{pre}}(p + 1)} \qquad (0 \le p < j). \tag{24}
$$

*Proof.* Abbreviate $c = c_{\mathrm{pre}}$, $\alpha = \alpha_{\mathrm{pre}} = 2c - 1$, and $D_l = \|T_{0, l}\|$, so $M^{cl} \le D_l \le M^l$ for $1 \le l \le B_+$. For each $1 \le l \le B_+$, the symmetric positive-definite matrix $T_{0, l}^\top T_{0, l}$ has eigenvalues $D_l^{-2}$ and $D_l^2$ (since $\det T_{0, l} = 1$); pick an orthonormal eigenbasis $(s(l), s(l)^\perp)$ with $\|T_{0, l} s(l)\| = D_l^{-1}$ and $\|T_{0, l} s(l)^\perp\| = D_l$. Then $T_{0, l} s(l)$ and $T_{0, l} s(l)^\perp$ are orthogonal, and $|u \cdot s(l)^\perp| = |u \wedge s(l)|$ for every $u \in \mathbb{R}^2$, so

$$
\|T_{0, l} u\|^2 = D_l^{-2} (u \cdot s(l))^2 + D_l^2 (u \wedge s(l))^2.
$$

For $1 \le i < B_+$, applying this to $u = s(i + 1)$ and using $T_{0, i} = A_i^{-1} T_{0, i+1}$ with $\|A_i^{-1}\| \le M$ yields $D_i |s(i + 1) \wedge s(i)| \le \|T_{0, i} s(i + 1)\| \le M \|T_{0, i+1} s(i + 1)\| = M / D_{i+1}$, hence $|s(i + 1) \wedge s(i)| \le M / (D_i D_{i+1})$. For any three unit vectors $\nu_1, \nu_2, \nu_3 \in \mathbb{R}^2$, expanding $\nu_1$ and $\nu_3$ in the orthonormal basis $(\nu_2, \nu_2^\perp)$ (with $\nu_2 \wedge \nu_2^\perp = 1$) gives $\nu_1 \wedge \nu_3 = (\nu_1 \cdot \nu_2)(\nu_2 \wedge \nu_3) + (\nu_1 \wedge \nu_2)(\nu_2 \cdot \nu_3)$, so $|\nu_1 \wedge \nu_3| \le |\nu_1 \wedge \nu_2| + |\nu_2 \wedge \nu_3|$.

Set $s = s(B_+)$. We claim $\|T_{0, l} s\| \le 3 M^{-\alpha l}$ for all $1 \le l \le B_+$. For $l = B_+$, $\|T_{0, B_+} s\| = D_{B_+}^{-1} \le M^{-c B_+} \le M^{-\alpha B_+}$. For $1 \le l < B_+$, summing the wedge inequality and isolating the $i = l$ term (so $D_l$ cancels) yields

$$
D_l |s \wedge s(l)| \le \frac{M}{D_{l+1}} + D_l \sum_{i = l + 1}^{B_+ - 1} \frac{M}{D_i D_{i+1}}.
$$

Since $1 - c > 0$ and $l \ge 1$, the first term is at most $M^{1 - c(l+1)} = M^{(1 - c) - cl} \le M^{(1 - c)l - cl} = M^{-\alpha l}$. Using $D_l \le M^l$ and $D_i \ge M^{ci}$, the second term is at most

$$
M^l \sum_{i = l + 1}^{\infty} M^{1 - c(2i + 1)} = M^{-\alpha l}\, \frac{M^{1 - 3c}}{1 - M^{-2c}} \le M^{-\alpha l},
$$

since $M^{-2c} \le 1/2$ and $M^{1 - 3c} \le 1/2$ for $M \ge M_0$ (check `S4.1`). Therefore $\|T_{0, l} s\| \le D_l^{-1} + D_l |s \wedge s(l)| \le M^{-cl} + 2 M^{-\alpha l} \le 3 M^{-\alpha l}$, establishing the claim.

Write $s = (s_1, s_2)^\top$. Because $T_{0, 1} s = (v_0 s_1 - s_2, s_1)^\top$, we have $|s_1| \le \|T_{0, 1} s\| \le 3 M^{-\alpha}$, and therefore $s_2^2 = 1 - s_1^2 \ge 1 - 9 M^{-2\alpha} \ge 1/2$ (check `S4.1`). Applying the orthogonal decomposition at $l = B_+$ to $(1, 0)^\top$ gives $\|(t^+_{B_+}, t^+_{B_+ - 1})^\top\| = \|T_{0, B_+}(1, 0)^\top\| \ge D_{B_+} |(1, 0)^\top \wedge s| = D_{B_+} |s_2| \ge D_{B_+} / \sqrt{2}$. Hence $\max(|t^+_{B_+}|, |t^+_{B_+ - 1}|) \ge D_{B_+} / 2$, proving (1).

For (2), suppose $|t^+_j| \ge D_{B_+} / 2 > 0$. Since $j \ge B_+ - 1 \ge 1$, Lemma 2.4 with $(a, b) = (-1, j)$ guarantees existence and uniqueness of $(U_p)_{p=-1}^j$. Let $\rho \in \mathbb{R}^2$ be the first row of $T_{0, B_+}$ if $j = B_+$, or the second row if $j = B_+ - 1$, so that $\rho \cdot (u_0, u_{-1})^\top = u_j$ for any linearized solution. Its first entry is $t^+_j$, so $\|\rho\| \ge |t^+_j| \ge D_{B_+} / 2$, while $|\rho \cdot s| \le \|T_{0, B_+} s\| = D_{B_+}^{-1}$. Choose a unit vector $\omega = (\omega_1, \omega_2)^\top$ orthogonal to $\rho$ with $\omega \cdot s \ge 0$, and let $\psi \in [0, \pi/2]$ satisfy $\cos\psi = \omega \cdot s$. Since $\rho / \|\rho\|$ is a unit vector orthogonal to $\omega$, we have $\sin\psi = |\rho \cdot s| / \|\rho\| \le 2 D_{B_+}^{-2}$, whence

$$
\|\omega - s\| = 2 \sin(\psi/2) \le \psi \le \frac{\pi}{2} \sin\psi \le \pi D_{B_+}^{-2} \le \pi M^{-4c},
$$

using $D_{B_+} \ge M^{c B_+} \ge M^{2c}$. Consequently $|\omega_2| \ge |s_2| - \|\omega - s\| \ge 2^{-1/2} - \pi M^{-4c} > 2/3$ (check `S4.1`). The vector $u^{\mathrm{in}} = \omega / \omega_2$ has second entry $1$ and satisfies $\rho \cdot u^{\mathrm{in}} = 0$, so by uniqueness it generates $(U_p)$. For every $0 \le p < j$, we have $1 \le p + 1 \le B_+$, and $U_p$ is the second entry of $T_{0, p+1} u^{\mathrm{in}}$, so

$$
|U_p| \le \frac{\|T_{0, p+1} s\| + \|\omega - s\|\, \|T_{0, p+1}\|}{|\omega_2|} \le \frac{3}{2}\big(3 M^{-\alpha(p+1)} + \pi D_{B_+}^{-2} M^{p+1}\big).
$$

Since $D_{B_+}^{-2} M^{p+1} \le M^{-2c B_+ + p + 1} \le M^{-(2c - 1)(p+1)} = M^{-\alpha(p+1)}$ and $\frac{3}{2}(3 + \pi) < 12$ (check `S4.1`), we obtain (24). $\square$

**Lemma 4.3 (Stable and unstable graph families).** *Assume $M \ge M_0$.*

1. *Let $B_+ \ge 2$ and $j \in \{B_+ - 1, B_+\}$, let $\mathcal{E}_+ \subset \mathbb{R}^2$ be the set of forward $j$-eligible lifts, and put $Q_+(x, y) = q_j(x, y)$. Then $\mathcal{E}_+$ is closed in $\mathbb{R}^2$, and for each $p_0 = (x_0, y_0) \in \mathcal{E}_+$ there is a $C^\infty$ function $\xi_0(p_0, \cdot) : (-4/5, 4/5) \to \mathbb{R}$ with $\xi_0(p_0, 0) = 0$ such that, setting $\gamma_{p_0}(r) = (x_0 + \xi_0(p_0, r),\, y_0 + r)$:*
   - *$(p_0, r) \mapsto \xi_0(p_0, r)$ is continuous on $\mathcal{E}_+ \times (-4/5, 4/5)$;*
   - *$Q_+(\gamma_{p_0}(r)) = Q_+(p_0)$, $\partial_x Q_+(\gamma_{p_0}(r)) \ne 0$, and $|\partial_r \xi_0(p_0, r)| \le 24 M^{-\alpha_{\mathrm{pre}}} < 1/8$ for all $r \in (-4/5, 4/5)$;*
   - *$\frac{1}{2} \le |\partial_x Q_+(\gamma_{p_0}(r))| / |\partial_x Q_+(\gamma_{p_0}(r'))| \le 2$ for all $r, r' \in [-3/4, 3/4]$;*
   - *$\max\big(|q_{B_+}(\gamma_{p_0}(r)) - q_{B_+}(p_0)|,\, |q_{B_+ - 1}(\gamma_{p_0}(r)) - q_{B_+ - 1}(p_0)|\big) \le 20 M^{-\alpha_{\mathrm{pre}}(B_+ - 1)}$ for all $r \in (-4/5, 4/5)$.*
2. *Let $B_- \ge 2$. Every lift $(x_0, y_0) \in \mathbb{R}^2$ with backward prefix growth of length $B_-$ is backward $j$-eligible for some $j \in \{B_- - 1, B_-\}$. For each $j \in \{B_- - 1, B_-\}$, the set $\mathcal{E}_- \subset \mathbb{R}^2$ of backward $j$-eligible lifts is closed, and with $Q_-(x, y) = q_{-1-j}(x, y)$, for each $p_0 = (x_0, y_0) \in \mathcal{E}_-$ there is a $C^\infty$ function $\eta_0(p_0, \cdot) : (-4/5, 4/5) \to \mathbb{R}$ with $\eta_0(p_0, 0) = 0$ such that $\tilde\gamma_{p_0}(r) = (x_0 + r,\, y_0 + \eta_0(p_0, r))$ satisfies: $(p_0, r) \mapsto \eta_0(p_0, r)$ is continuous on $\mathcal{E}_- \times (-4/5, 4/5)$; $Q_-(\tilde\gamma_{p_0}(r)) = Q_-(p_0)$, $\partial_y Q_-(\tilde\gamma_{p_0}(r)) \ne 0$, and $|\partial_r \eta_0(p_0, r)| < 1/8$ on $(-4/5, 4/5)$; $\frac{1}{2} \le |\partial_y Q_-(\tilde\gamma_{p_0}(r))| / |\partial_y Q_-(\tilde\gamma_{p_0}(r'))| \le 2$ for $r, r' \in [-3/4, 3/4]$; and $\max\big(|q_{-B_-}(\tilde\gamma_{p_0}(r)) - q_{-B_-}(p_0)|,\, |q_{-B_- - 1}(\tilde\gamma_{p_0}(r)) - q_{-B_- - 1}(p_0)|\big) \le 20 M^{-\alpha_{\mathrm{pre}}(B_- - 1)}$ on $(-4/5, 4/5)$.*

*Proof.* (1) Write $\alpha = \alpha_{\mathrm{pre}} = 7/10$, so $2\alpha - 1 = 2/5$. Since $g(0, l)$, $t^+_j$, and $\|T_{0, B_+}\|$ are continuous on $\mathbb{R}^2$, $\mathcal{E}_+$ is closed. Fix $p_0 = (x_0, y_0) \in \mathcal{E}_+$, and write $q_p = q_p(p_0)$, $v_p = v(q_p)$, and $t^+_p = t^+_p(p_0)$. Apply Lemma 2.4 on $(a, b) = (-1, j)$ (noting $j \ge 1$ and $t^+_j \ne 0$) to obtain the $j \times j$ Jacobi matrix $J$ indexed by $0 \le l, p < j$, its inverse $G = J^{-1}$ with $G_{lp} = t^+_{\min(l, p)} U_{\max(l, p)}$, and $(U_p)_{p=-1}^j$. Since $(t^+_l, t^+_{l-1})^\top = T_{0, l}(1, 0)^\top$, we have $|t^+_l| \le M^l$ for $l \ge 0$; together with (24),

$$
|G_{lp}| \le 12\, M^{\min(l, p) - \alpha(\max(l, p) + 1)} \qquad (0 \le l, p < j).
$$

Equip $\mathbb{R}^j$ (indexed by $0 \le l < j$) with the norm $\|\xi\|_* = \max_{0 \le l < j} M^{\alpha(l+1)} |\xi_l|$, and denote the induced operator norm also by $\|\cdot\|_*$. Let $\mathcal{B} = \{\xi \in \mathbb{R}^j : \|\xi\|_* \le 20\}$. For any diagonal matrix $\Lambda = \operatorname{diag}(d_0, \dots, d_{j-1})$ satisfying $|d_p| \le 40\pi M^{1 - \alpha(p+1)}$ ($0 \le p < j$) and any $0 \le l < j$,

$$
M^{\alpha(l+1)} \sum_{p=0}^{j-1} |G_{lp}|\, |d_p|\, M^{-\alpha(p+1)} \le 480\pi \sum_{p=0}^{j-1} M^{\alpha(l+1) + \min(l, p) - \alpha(\max(l, p) + 1) + 1 - 2\alpha(p+1)}.
$$

For $0 \le p \le l$, the exponent equals $-(2\alpha - 1)(p + 1)$. For $l < p < j$, it equals $(1 + \alpha)(l + 1) - 3\alpha(p + 1) = -(2\alpha - 1)(l + 1) - 3\alpha(p - l) \le -3\alpha(p - l)$. Summing both geometric series gives

$$
\|G \Lambda\|_* \le 480\pi \left(\frac{M^{-(2\alpha - 1)}}{1 - M^{-(2\alpha - 1)}} + \frac{M^{-3\alpha}}{1 - M^{-3\alpha}}\right) \le \frac{1}{2}, \tag{25}
$$

since the middle expression decreases in $M$ and is at most $1/2$ at $M = M_0$ (check `S4.2`).

For $0 \le p < j$, define $F_p(u) = \phi(q_p + u) - \phi(q_p) - v_p u$, and put $F(\xi) = (F_0(\xi_0), \dots, F_{j-1}(\xi_{j-1}))^\top$. Then $F_p(0) = F_p'(0) = 0$ and $|F_p'(u)| \le 2\pi M |u|$ since $|\phi''| \le 2\pi M$. For $\xi \in \mathcal{B}$, $|F_p'(\xi_p)| \le 40\pi M^{1 - \alpha(p+1)}$. Put $U = (U_0, \dots, U_{j-1})^\top$ (so $\|U\|_* \le 12$ by (24)) and consider $\mathcal{T}_{p_0, r}(\xi) = r U - G F(\xi)$ for $r \in (-4/5, 4/5)$. For any $\xi, \zeta \in \mathcal{B}$, the mean value theorem gives $F_p(\xi_p) - F_p(\zeta_p) = F_p'(\tilde u_p)(\xi_p - \zeta_p)$ with $|\tilde u_p| \le 20 M^{-\alpha(p+1)}$, so (25) implies $\|\mathcal{T}_{p_0, r}(\xi) - \mathcal{T}_{p_0, r}(\zeta)\|_* \le \frac{1}{2} \|\xi - \zeta\|_*$. Because $F(0) = 0$, every $\xi \in \mathcal{B}$ and $r \in (-4/5, 4/5)$ satisfy

$$
\|\mathcal{T}_{p_0, r}(\xi)\|_* \le |r|\, \|U\|_* + \frac{1}{2} \|\xi\|_* \le \frac{4}{5} \cdot 12 + 10 = \frac{98}{5} < 20.
$$

By the Banach fixed-point theorem, $\mathcal{T}_{p_0, r}$ has a unique fixed point $\xi(r) = \xi(p_0, r) \in \mathcal{B}$, and $\|\xi(r)\|_* \le 98/5 < 20$ lies strictly in the interior of $\mathcal{B}$. Clearly $\xi(0) = 0$. Since $G_{l, 0} = t^+_0 U_l = U_l$, the fixed-point equation is equivalent to $J \xi(r) + F(\xi(r)) = r \mathbf{e}_0$ (where $\mathbf{e}_0 = (1, 0, \dots, 0)^\top$). Setting $\xi_{-1}(r) = r$ and $\xi_j(r) = 0$, row $p$ reads $-\xi_{p-1}(r) + \phi(q_p + \xi_p(r)) - \phi(q_p) - \xi_{p+1}(r) = 0$, so $q_p + \xi_p(r)$ solves (8) for $0 \le p < j$. By induction from $(q_0 + \xi_0(r), q_{-1} + r) = \gamma_{p_0}(r)$, we obtain $q_p(\gamma_{p_0}(r)) = q_p + \xi_p(r)$ for all $-1 \le p \le j$; in particular $Q_+(\gamma_{p_0}(r)) = q_j = Q_+(p_0)$.

For continuity in $(p_0, r)$, note that $\det J(p_0) = t^+_j(p_0) \ne 0$ on $\mathcal{E}_+$, so $G(p_0)$, $U(p_0)$, and $F_{p_0}$ depend continuously on $p_0 \in \mathcal{E}_+$. For $(p_0, r), (p_1, r_1) \in \mathcal{E}_+ \times (-4/5, 4/5)$,

$$
\|\xi(p_1, r_1) - \xi(p_0, r)\|_* \le \frac{1}{2} \|\xi(p_1, r_1) - \xi(p_0, r)\|_* + \|\mathcal{T}_{p_1, r_1}(\xi(p_0, r)) - \mathcal{T}_{p_0, r}(\xi(p_0, r))\|_*,
$$

so $\|\xi(p_1, r_1) - \xi(p_0, r)\|_* \le 2 \|\mathcal{T}_{p_1, r_1}(\xi(p_0, r)) - \mathcal{T}_{p_0, r}(\xi(p_0, r))\|_* \to 0$ as $(p_1, r_1) \to (p_0, r)$.

For smoothness in $r$, consider $\Phi(\xi, r) = J\xi + F(\xi) - r \mathbf{e}_0$. At $(\xi(r), r)$, the Jacobian $D_\xi \Phi(\xi(r), r)$ is the Jacobi matrix $J(r) = J + \Lambda(r)$ with diagonal entries $v(q_p + \xi_p(r))$, where $\Lambda(r) = \operatorname{diag}(F_0'(\xi_0(r)), \dots, F_{j-1}'(\xi_{j-1}(r)))$. By (25), $\|G \Lambda(r)\|_* \le 1/2$, so $I + G \Lambda(r)$ is invertible by the Neumann series with $\|(I + G \Lambda(r))^{-1}\|_* \le 2$, and hence $J(r) = J(I + G \Lambda(r))$ is invertible. By the implicit function theorem, near each $r_0 \in (-4/5, 4/5)$ there is a $C^\infty$ local solution $\tilde\xi$ of $\Phi(\tilde\xi(r), r) = 0$ with $\tilde\xi(r_0) = \xi(r_0)$. Because $\|\xi(r_0)\|_* \le 98/5 < 20$, $\tilde\xi(r)$ remains in $\mathcal{B}$ for $r$ near $r_0$ and thus equals $\xi(r)$ by uniqueness. Hence $\xi \in C^\infty((-4/5, 4/5), \mathbb{R}^j)$. Differentiating gives $J(r) \xi'(r) = \mathbf{e}_0$, i.e. $\xi'(r) = (I + G \Lambda(r))^{-1} U$, so $\|\xi'(r)\|_* \le 2 \|U\|_* \le 24$. In particular, $|\xi_p'(r)| \le 24 M^{-\alpha(p+1)}$ for $0 \le p < j$, and $|\xi_0'(r)| \le 24 M^{-\alpha} < 1/8$ (check `S4.2`).

By Lemma 2.4 applied to $J(r)$, we have $\partial_x Q_+(\gamma_{p_0}(r)) = t^+_j(\gamma_{p_0}(r)) = \det J(r) \ne 0$. Moreover, $q_p'(r) := \partial_r q_p(\gamma_{p_0}(r))$ solves the linearized recurrence along $q(\gamma_{p_0}(r))$ with $q_{-1}'(r) = 1$ and $q_j'(r) = 0$, so $(J(r)^{-1})_{pp} = t^+_p(\gamma_{p_0}(r))\, \xi_p'(r)$ for $0 \le p < j$. Only the diagonal entries of $J(r)$ depend on $r$, and the $(p, p)$ cofactor of $J(r)$ equals $(\det J(r))(J(r)^{-1})_{pp}$; since $\det J(r)$ has constant sign on $(-4/5, 4/5)$, $|t^+_p(\gamma_{p_0}(r))| \le M^p$, and $|J_{pp}'(r)| = |\phi''(q_p + \xi_p(r)) \xi_p'(r)| \le 2\pi M \cdot 24 M^{-\alpha(p+1)}$, we get

$$
\left|\frac{d}{dr} \log |\det J(r)|\right| = \left|\sum_{p=0}^{j-1} (J(r)^{-1})_{pp} J_{pp}'(r)\right| \le 1152\pi \sum_{p=0}^{j-1} M^{-(2\alpha - 1)(p+1)} \le \frac{1152\pi M^{-(2\alpha - 1)}}{1 - M^{-(2\alpha - 1)}}.
$$

For $r, r' \in [-3/4, 3/4]$, we have $|r - r'| \le 3/2$, so integrating gives $|\log|\det J(r)| - \log|\det J(r')|| \le \frac{1728\pi M^{-(2\alpha - 1)}}{1 - M^{-(2\alpha - 1)}} \le \log 2$ (check `S4.2`), yielding the distortion ratio in $[1/2, 2]$.

Finally, if $j = B_+$, then $q_{B_+}(\gamma_{p_0}(r)) - q_{B_+} = 0$ and $|q_{B_+ - 1}(\gamma_{p_0}(r)) - q_{B_+ - 1}| = |\xi_{B_+ - 1}(r)| \le 20 M^{-\alpha B_+} \le 20 M^{-\alpha(B_+ - 1)}$. If $j = B_+ - 1$, then $q_{B_+ - 1}(\gamma_{p_0}(r)) = q_{B_+ - 1}$, so (8) gives $q_{B_+}(\gamma_{p_0}(r)) - q_{B_+} = -\xi_{B_+ - 2}(r)$; since $B_+ \ge 2$, we have $0 \le B_+ - 2 < j$ and $|\xi_{B_+ - 2}(r)| \le 20 M^{-\alpha(B_+ - 1)}$.

(2) For any $(x, y) \in \mathbb{R}^2$, put $\tilde q_p = q_{-1-p}(x, y)$. Then $(\tilde q_0, \tilde q_{-1}) = (y, x)$ and $\tilde q_{p+1} = \phi(\tilde q_p) - \tilde q_{p-1}$ for all $p \in \mathbb{Z}$, so $q_p(y, x) = q_{-1-p}(x, y)$. With the orthogonal matrix $R = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ ($R^2 = I$), one checks directly that $R A_{-1-p}(x, y)^{-1} R = A_p(y, x)$, and hence $T_{0, l}(y, x) = R T_{0, -l}(x, y) R$ for all $l \ge 1$. Thus $\|T_{0, l}(y, x)\| = \|T_{0, -l}(x, y)\| = \|T_{-l, 0}(x, y)\|$, so $(x, y)$ has backward prefix growth of length $B_-$ if and only if $(y, x)$ has forward prefix growth of length $B_-$. Applying Lemma 4.2(1) and part (1) to $(y_0, x_0)$ with $\eta_0((x_0, y_0), r) = \xi_0((y_0, x_0), r)$, and noting $Q_-(x, y) = q_j(y, x)$, $\partial_y Q_-(x, y) = (\partial_1 q_j)(y, x)$, and $(q_{B_-}(y, x), q_{B_- - 1}(y, x)) = (q_{-B_- - 1}(x, y), q_{-B_-}(x, y))$, yields every statement of (2). $\square$

**Lemma 4.4 (Transverse level-curve product bound).** *Fix $s_0 \in (0, 1]$, two compact intervals $I_x, I_y \subset \mathbb{R}$ each having length $s_0$, and base points $x_c \in I_x$, $y_c \in I_y$, and set $S = I_x \times I_y$. Given a Borel subset $S' \subset \mathbb{R}^2$, compact subsets $E_+, E_- \subset S$, and $C^1$ maps $Q_+, Q_- : \mathbb{R}^2 \to \mathbb{R}$, assume:*

- *(F) For each $p = (x_p, y_p) \in E_+$, there exist an open interval $J_p \supset I_y$ and a $C^1$ map $X_p : J_p \to \mathbb{R}$ with $X_p(y_p) = x_p$ and $|X_p'| \le 1/2$ such that the graph $\Gamma_p^+ = \{(X_p(y), y) : y \in J_p\}$ lies in $S'$, $Q_+$ is constant and $\partial_x Q_+ \ne 0$ on $\Gamma_p^+$, and $\frac{1}{2} \le |\partial_x Q_+(p')| / |\partial_x Q_+(p'')| \le 2$ for all $p', p'' \in \Gamma_p^+$. Moreover, $p \mapsto X_p(y_c)$ is continuous on $E_+$.*
- *(B) For each $p = (x_p, y_p) \in E_-$, there exist an open interval $J_p' \supset I_x$ and a $C^1$ map $Y_p : J_p' \to \mathbb{R}$ with $Y_p(x_p) = y_p$ and $|Y_p'| \le 1/2$ such that the graph $\Gamma_p^- = \{(x, Y_p(x)) : x \in J_p'\}$ lies in $S'$, $Q_-$ is constant and $\partial_y Q_- \ne 0$ on $\Gamma_p^-$, and $\frac{1}{2} \le |\partial_y Q_-(p')| / |\partial_y Q_-(p'')| \le 2$ for all $p', p'' \in \Gamma_p^-$. Moreover, $p \mapsto Y_p(x_c)$ is continuous on $E_-$.*

*Suppose $\mathcal{W}, \mathcal{H} : \mathbb{R}^2 \to \mathbb{R}$ are continuous functions with $\mathcal{W} \ge 0$, and fix $\zeta \in \mathbb{R}$, $\varepsilon \ge 0$. Suppose either (i) $|\mathcal{H}(p') - \mathcal{H}(p)| \le \varepsilon$ for all $p \in E_+$, $p' \in \Gamma_p^+$ and $\mathcal{W}(p) \le \mathcal{W}(p') + \varepsilon$ for all $p \in E_-$, $p' \in \Gamma_p^-$, or (ii) the same with $\Gamma_p^+$ and $\Gamma_p^-$ swapped (i.e. $|\mathcal{H}(p') - \mathcal{H}(p)| \le \varepsilon$ on $\Gamma_p^-$ for $p \in E_-$ and $\mathcal{W}(p) \le \mathcal{W}(p') + \varepsilon$ on $\Gamma_p^+$ for $p \in E_+$). Then, with respect to two-dimensional Lebesgue measure,*

$$
\int_{E_+ \cap E_- \cap \{\mathcal{H} \ge \zeta\}} \mathcal{W} \le \frac{32}{3 s_0^2} \left(\int_{S'} \mathcal{W} + \varepsilon\right) \big|S' \cap \{\mathcal{H} \ge \zeta - \varepsilon\}\big|. \tag{26}
$$

*Proof.* Case (ii) reduces to case (i) by applying the area-preserving reflection $(x, y) \mapsto (y, x)$, which swaps $I_x$ with $I_y$, $x_c$ with $y_c$, $E_+$ with $E_-$, and (F) with (B). Assume (i).

First observe a uniqueness property for level graphs: if $\Lambda \subset \mathbb{R}$ is an interval, $x_1, x_2 : \Lambda \to \mathbb{R}$ are continuous, $Q_+(x_1(y), y) = Q_+(x_2(y), y) = c_0$ for all $y \in \Lambda$, $\partial_x Q_+(x_1(y), y) \ne 0$ for all $y \in \Lambda$, and $x_1(y_0) = x_2(y_0)$ for some $y_0 \in \Lambda$, then $x_1 \equiv x_2$ on $\Lambda$. Indeed, $\{y \in \Lambda : x_1(y) = x_2(y)\}$ is nonempty, closed in $\Lambda$, and also relatively open by local uniqueness in the implicit function theorem near each $(x_1(y_1), y_1)$ where $x_1(y_1) = x_2(y_1)$. The analogous statement holds for $Q_-$ with the coordinates swapped.

Put $\mathcal{L} = \{X_p(y_c) : p \in E_+ \cap \{\mathcal{H} \ge \zeta\}\}$. As the continuous image of a compact set, $\mathcal{L}$ is compact. If $\mathcal{L} = \emptyset$, then $E_+ \cap E_- \cap \{\mathcal{H} \ge \zeta\} = \emptyset$ and (26) is trivial; assume $\mathcal{L} \ne \emptyset$. If $p, q \in E_+$ satisfy $X_p(y_0) = X_q(y_0)$ for some $y_0 \in J_p \cap J_q$, then $Q_+$ takes the same constant value on $\Gamma_p^+$ and $\Gamma_q^+$, so uniqueness gives $X_p = X_q$ on $J_p \cap J_q \supset I_y$. Hence for each $s \in \mathcal{L}$ we may fix a representative $p_s \in E_+ \cap \{\mathcal{H} \ge \zeta\}$ with $X_{p_s}(y_c) = s$ and define $X(s, y) = X_{p_s}(y)$ for $y \in I_y$, independently of the choice of $p_s$. Moreover, $\Psi(s, y) := (X(s, y), y)$ is injective on $\mathcal{L} \times I_y$ (if $X(s, y) = X(s', y)$, then $X(s, y_c) = X(s', y_c)$, so $s = s'$).

Fix $s_* \in \mathcal{L}$ and choose a compact interval $\Lambda_* \subset J_{p_{s_*}}$ containing $I_y$ in its interior $\Lambda_*^\circ$. By continuity of $\partial_x Q_+$ and compactness, there exists $\rho > 0$ such that $\partial_x Q_+ \ne 0$ on the compact tube $\{(x, y) : y \in \Lambda_*,\, |x - X_{p_{s_*}}(y)| \le \rho\}$. For each $y \in \Lambda_*$, $Q_+(\cdot, y)$ is strictly monotone on $[X_{p_{s_*}}(y) - \rho, X_{p_{s_*}}(y) + \rho]$ and satisfies $Q_+(X_{p_{s_*}}(y), y) = Q_+(s_*, y_c)$, so

$$
\mu := \min_{y \in \Lambda_*} \min_{\sigma \in \{-1, 1\}} \big|Q_+(X_{p_{s_*}}(y) + \sigma \rho/2,\, y) - Q_+(s_*, y_c)\big| > 0.
$$

Pick $\rho' \in (0, \rho]$ such that $|Q_+(s, y_c) - Q_+(s_*, y_c)| < \mu$ whenever $|s - s_*| < \rho'$, and put $U_* = (s_* - \rho', s_* + \rho') \times \Lambda_*^\circ$. For each $(s, y) \in U_*$, the intermediate value theorem yields a point $\hat X(s, y)$ with $|\hat X(s, y) - X_{p_{s_*}}(y)| < \rho/2$ and $Q_+(\hat X(s, y), y) = Q_+(s, y_c)$, and strict monotonicity makes it the unique solution within distance $\rho$ of $X_{p_{s_*}}(y)$. By the implicit function theorem and this uniqueness, $\hat X \in C^1(U_*)$. Since $|s - X_{p_{s_*}}(y_c)| = |s - s_*| < \rho$, we have $\hat X(s, y_c) = s$. For any $s \in \mathcal{L} \cap (s_* - \rho', s_* + \rho')$, level-graph uniqueness on $J_{p_s} \cap \Lambda_*^\circ \supset I_y$ gives $\hat X(s, \cdot) = X_{p_s}$ there, so $\hat X(s, y) = X(s, y)$ on $I_y$. Differentiating $Q_+(\hat X(s, y), y) = Q_+(s, y_c)$ in $s$ yields

$$
\partial_s \hat X(s, y) = \frac{\partial_x Q_+(s, y_c)}{\partial_x Q_+(\hat X(s, y), y)} \ne 0 \qquad \big((s, y) \in U_*\big).
$$

Thus $s \mapsto \hat X(s, y)$ is strictly monotone for each $y \in \Lambda_*^\circ$, so $\hat\Psi(s, y) = (\hat X(s, y), y)$ is injective on $U_*$ with Jacobian determinant $\partial_s \hat X \ne 0$, hence a $C^1$ diffeomorphism onto an open subset of $\mathbb{R}^2$. When $s \in \mathcal{L} \cap (s_* - \rho', s_* + \rho')$ and $y \in I_y$, both $(s, y_c)$ and $(X(s, y), y)$ lie in $\Gamma_{p_s}^+$, so $\frac{1}{2} \le |\partial_s \hat X(s, y)| \le 2$.

Cover the compact set $\mathcal{L}$ by finitely many such open intervals $V_1, \dots, V_N$ (with corresponding maps $\hat\Psi_\nu$ and $\hat X_\nu$). Because $\Psi$ agrees with the continuous map $\hat\Psi_\nu$ on each relatively open set $(\mathcal{L} \cap V_\nu) \times I_y$, $\Psi$ is continuous on $\mathcal{L} \times I_y$. Partition $\mathcal{L}$ into pairwise disjoint Borel sets $L_\nu = (\mathcal{L} \cap V_\nu) \setminus \bigcup_{\mu < \nu} V_\mu$. For any Borel set $G \subset \mathcal{L} \times I_y$, the images $\Psi(G \cap (L_\nu \times I_y)) = \hat\Psi_\nu(G \cap (L_\nu \times I_y))$ are pairwise disjoint Borel sets (by injectivity of $\Psi$ and because each $\hat\Psi_\nu$ is a homeomorphism). By the change-of-variables formula on each piece, for every Borel function $f \ge 0$ on $\mathbb{R}^2$,

$$
\frac{1}{2} \int_G f(\Psi(s, y))\, ds\, dy \le \int_{\Psi(G)} f \le 2 \int_G f(\Psi(s, y))\, ds\, dy. \tag{27}
$$

For every $(s, y) \in \mathcal{L} \times I_y$, the point $\Psi(s, y)$ lies in $\Gamma_{p_s}^+ \subset S'$ and satisfies $\mathcal{H}(\Psi(s, y)) \ge \mathcal{H}(p_s) - \varepsilon \ge \zeta - \varepsilon$. Applying the left inequality of (27) with $G = \mathcal{L} \times I_y$ and $f = 1$ gives $\frac{1}{2} s_0 |\mathcal{L}| \le |S' \cap \{\mathcal{H} \ge \zeta - \varepsilon\}|$, i.e. $|\mathcal{L}| \le \frac{2}{s_0} |S' \cap \{\mathcal{H} \ge \zeta - \varepsilon\}|$.

Next, fix $s \in \mathcal{L}$ and put $K_s = \{y \in I_y : (X(s, y), y) \in E_-\}$, which is compact. We claim that

$$
\int_{K_s} \mathcal{W}(X(s, y), y)\, dy \le \frac{8}{3 s_0} \left(\int_{S'} \mathcal{W} + \varepsilon\right). \tag{28}
$$

If $K_s = \emptyset$, (28) is trivial; assume $K_s \ne \emptyset$. For $y \in K_s$, write $p(y) = (X(s, y), y) \in E_- \subset S$ (so $X(s, y) \in I_x$) and $\Theta_s(u, y) = Y_{p(y)}(u)$ for $u \in I_x$. The map $\Phi_s(u, y) = (u, \Theta_s(u, y))$ maps $I_x \times K_s$ into $S'$ and is injective: if $\Theta_s(u, y) = \Theta_s(u, y')$, then level-graph uniqueness for $Q_-$ gives $Y_{p(y)} = Y_{p(y')}$ on $I_x$, so $|y - y'| = |Y_{p(y)}(X(s, y)) - Y_{p(y)}(X(s, y'))| \le \frac{1}{2} |X(s, y) - X(s, y')| \le \frac{1}{4} |y - y'|$, forcing $y = y'$.

Fix $y_* \in K_s$ and pick a compact interval $\Lambda_0 \subset J_{p(y_*)}'$ containing $I_x$ in its interior $\Lambda_0^\circ$. Choose $\rho_0 > 0$ so that $\partial_y Q_- \ne 0$ on $\{(u, w) : u \in \Lambda_0,\, |w - Y_{p(y_*)}(u)| \le \rho_0\}$, and set

$$
\mu_0 := \min_{u \in \Lambda_0} \min_{\sigma \in \{-1, 1\}} \big|Q_-(u,\, Y_{p(y_*)}(u) + \sigma \rho_0 / 2) - Q_-(p(y_*))\big| > 0.
$$

For $y \in J_{p_s}$, put $\tilde p(y) = (X_{p_s}(y), y)$ and $N(y) = \partial_y Q_-(\tilde p(y)) + \partial_x Q_-(\tilde p(y)) X_{p_s}'(y)$. Whenever $y \in K_s$, differentiating $Q_-(u, Y_{p(y)}(u)) = \text{const}$ at $u = X_{p_s}(y)$ gives $|\partial_x Q_-(p(y))| = |Y_{p(y)}'(X_{p_s}(y))|\, |\partial_y Q_-(p(y))| \le \frac{1}{2} |\partial_y Q_-(p(y))|$; combined with $|X_{p_s}'(y)| \le 1/2$, this yields $|N(y)| \ge \frac{3}{4} |\partial_y Q_-(p(y))| > 0$. Since $X_{p_s}(y_*) \in I_x \subset \Lambda_0^\circ$, $Y_{p(y_*)}(X_{p_s}(y_*)) = y_*$, and $N(y_*) \ne 0$, continuity yields $\rho'' > 0$ such that $(y_* - \rho'', y_* + \rho'') \subset J_{p_s}$ and, for all $|y - y_*| < \rho''$, one has $X_{p_s}(y) \in \Lambda_0^\circ$, $|y - Y_{p(y_*)}(X_{p_s}(y))| < \rho_0$, $|Q_-(\tilde p(y)) - Q_-(p(y_*))| < \mu_0$, and $N(y) \ne 0$. By the same intermediate-value and implicit-function argument as above, there is a $C^1$ map $\hat\Theta$ on $W_* := \Lambda_0^\circ \times (y_* - \rho'', y_* + \rho'')$ such that $\hat\Theta(u, y)$ is the unique solution of $Q_-(u, w) = Q_-(\tilde p(y))$ with $|w - Y_{p(y_*)}(u)| < \rho_0$. Uniqueness gives $\hat\Theta(X_{p_s}(y), y) = y$, and hence for $y \in K_s \cap (y_* - \rho'', y_* + \rho'')$, level-graph uniqueness on $\Lambda_0^\circ \cap J_{p(y)}' \supset I_x$ gives $\hat\Theta(\cdot, y) = Y_{p(y)} = \Theta_s(\cdot, y)$ on $I_x$. Differentiating in $y$ gives $\partial_y \hat\Theta(u, y) = N(y) / \partial_y Q_-(u, \hat\Theta(u, y)) \ne 0$ everywhere on $W_*$, so $(u, y) \mapsto (u, \hat\Theta(u, y))$ is a $C^1$ diffeomorphism of $W_*$ onto an open subset of $\mathbb{R}^2$. For $y \in K_s \cap (y_* - \rho'', y_* + \rho'')$ and $u \in I_x$, the ratio bound in (B) gives $|\partial_y Q_-(u, \Theta_s(u, y))| \le 2 |\partial_y Q_-(p(y))|$, so $|\partial_y \hat\Theta(u, y)| \ge 3/8$.

Covering $K_s$ by finitely many such intervals and partitioning $K_s$ into pairwise disjoint Borel pieces, we see that $\Phi_s$ is continuous on $I_x \times K_s$, $\Phi_s(I_x \times K_s) \subset S'$ is Borel, and change of variables with $\mathcal{W} \ge 0$ gives

$$
\frac{3}{8} \int_{I_x} \int_{K_s} \mathcal{W}(u, \Theta_s(u, y))\, dy\, du \le \int_{\Phi_s(I_x \times K_s)} \mathcal{W} \le \int_{S'} \mathcal{W}.
$$

Since $\mathcal{W}(X(s, y), y) \le \mathcal{W}(u, \Theta_s(u, y)) + \varepsilon$ on $I_x \times K_s$, $|I_x| = s_0$, $|K_s| \le s_0$, and $s_0^2 \le 1 \le 8/3$, integrating yields $s_0 \int_{K_s} \mathcal{W}(X(s, y), y)\, dy \le \frac{8}{3} \int_{S'} \mathcal{W} + \varepsilon s_0^2 \le \frac{8}{3}(\int_{S'} \mathcal{W} + \varepsilon)$, proving (28).

Finally, $G := \{(s, y) \in \mathcal{L} \times I_y : \Psi(s, y) \in E_-\}$ is compact (since $\Psi$ is continuous), and every $p = (x_p, y_p) \in E_+ \cap E_- \cap \{\mathcal{H} \ge \zeta\}$ equals $\Psi(X_p(y_c), y_p) \in \Psi(G)$. By $\mathcal{W} \ge 0$, the right inequality of (27), Tonelli's theorem, (28), and the bound on $|\mathcal{L}|$,

$$
\int_{E_+ \cap E_- \cap \{\mathcal{H} \ge \zeta\}} \mathcal{W} \le \int_{\Psi(G)} \mathcal{W} \le 2 \int_{\mathcal{L}} \int_{K_s} \mathcal{W}(X(s, y), y)\, dy\, ds \le 2 \cdot \frac{2}{s_0} \cdot \frac{8}{3 s_0} \left(\int_{S'} \mathcal{W} + \varepsilon\right) \big|S' \cap \{\mathcal{H} \ge \zeta - \varepsilon\}\big|,
$$

which is (26). $\square$

**Theorem 4.5 (Bridge product estimate).** *Assume $M \ge M_0$. Let $a < b$ be integers with $n := b - a \ge 200$, and let $\zeta > 0$ satisfy $M^{-\sigma_{\mathrm{br}} n} \le \zeta / 2$. Let $\mathcal{W}, \mathcal{H} : \mathbb{T}^2 \to \mathbb{R}$ be $6$-Lipschitz shortfall observables with $\mathcal{W} \ge 0$, such that one is supported in $[a - \kappa_{\mathrm{br}} n, a + \kappa_{\mathrm{br}} n]$ and the other is supported in $[b - \kappa_{\mathrm{br}} n, b + \kappa_{\mathrm{br}} n]$. Then*

$$
\mathbb{E}\Big[\mathcal{W}\, \mathbf{1}_{\{g(a, b) \ge (1 - \beta_{\mathrm{br}}) n\} \cap \{\mathcal{H} \ge \zeta\}}\Big] \le C_{\mathrm{br}} \big(\mathbb{E}[\mathcal{W}] + M^{-\sigma_{\mathrm{br}} n}\big)\, \mathbb{P}(\mathcal{H} \ge \zeta / 2). \tag{29}
$$

*Proof.* Put $I_{\mathrm{mid}} = \{i \in \mathbb{Z} : a + 3n/10 \le i \le a + 7n/10\}$. Then $\# I_{\mathrm{mid}} = \lfloor 7n/10 \rfloor - \lceil 3n/10 \rceil + 1$ satisfies $\frac{2}{5} n - 1 < \# I_{\mathrm{mid}} \le \frac{2}{5} n + 1$. For each $i \in I_{\mathrm{mid}}$, put $B_- = i - a \ge 3n/10 \ge 2$ and $B_+ = b - i \ge 3n/10 \ge 2$ (check `S4.3`), and let $\mathrm{Good}_i$ be the closed event that $f_k^i(z)$ has both forward prefix growth of length $B_+$ together with backward prefix growth of length $B_-$.

Suppose $g(a, b)(z) \ge (1 - \beta_{\mathrm{br}}) n$. Set $a_r = g(a, a + r) - g(a, a + r - 1)$ for $1 \le r \le n$. By Lemma 2.1(4), $a_r \le g(a + r - 1, a + r) \le 1$ and $\sum_{r=1}^n (1 - a_r) = n - g(a, b) \le \beta_{\mathrm{br}} n$. For any $0 \le u < w \le n$, the triangle inequality gives $g(a + u, a + w) \ge g(a, a + w) - g(a, a + u) = \sum_{r=u+1}^w a_r$. Applying both parts of Lemma 2.3 with $c = c_{\mathrm{pre}}$ shows that at most $2 \beta_{\mathrm{br}} n / (1 - c_{\mathrm{pre}}) = 4n/15$ indices $i \in I_{\mathrm{mid}}$ fail to satisfy $z \in \mathrm{Good}_i$. Hence at least $(\frac{2}{5} - \frac{4}{15}) n - 1 \ge n/10$ indices $i \in I_{\mathrm{mid}}$ satisfy $z \in \mathrm{Good}_i$ (since $n \ge 200$; check `S4.3`), so $\mathbf{1}_{\{g(a, b) \ge (1 - \beta_{\mathrm{br}}) n\}} \le \frac{10}{n} \sum_{i \in I_{\mathrm{mid}}} \mathbf{1}_{\mathrm{Good}_i}$.

Fix $i \in I_{\mathrm{mid}}$, and set $\widetilde{\mathcal{W}} = \mathcal{W} \circ f_k^{-i}$ and $\widetilde{\mathcal{H}} = \mathcal{H} \circ f_k^{-i}$. By Lemma 3.2(1), $h(a', b') \circ f_k^{-i} = h(a' - i, b' - i)$, so $\widetilde{\mathcal{W}}$ and $\widetilde{\mathcal{H}}$ are $6$-Lipschitz shortfall observables, one supported in $[-B_- - \kappa_{\mathrm{br}} n, -B_- + \kappa_{\mathrm{br}} n]$ and the other in $[B_+ - \kappa_{\mathrm{br}} n, B_+ + \kappa_{\mathrm{br}} n]$. Pull them back to continuous $\mathbb{Z}^2$-periodic functions on $\mathbb{R}^2$ via $(x, y) \mapsto \Pi^{-1}((x, y) \bmod \mathbb{Z}^2)$ (keeping the same symbols).

We verify the perturbation bound along the curves of Lemma 4.3. Let $x_* \in \{B_+, -B_-\}$, and suppose two real orbit lifts $(q_l)$ and $(q_l')$ satisfy $\max(|q_{x_*} - q_{x_*}'|, |q_{x_* - 1} - q_{x_* - 1}'|) \le \eta_* := 20 M^{\alpha_{\mathrm{pre}} - \frac{3}{10} \alpha_{\mathrm{pre}} n}$ (noting $\min(B_+, B_-) \ge 3n/10$). Since $|\phi'| \le K + 2$, the mean value theorem gives $\|(q_{s+1} - q_{s+1}', q_s - q_s')\|_\infty \le (K + 3) \|(q_s - q_s', q_{s-1} - q_{s-1}')\|_\infty \le M \|(q_s - q_s', q_{s-1} - q_{s-1}')\|_\infty$, and symmetrically in the backward direction. Iterating gives $|q_l - q_l'| \le M^{|l - x_*|} \eta_*$ for all $l \in \mathbb{Z}$. Let $a' < b'$ satisfy $m_0 \mid (b' - a')$ and $|a' - x_*|, |b' - x_*| \le \kappa_{\mathrm{br}} n$; then $1 \le b' - a' \le 2 \kappa_{\mathrm{br}} n$, and every $l \in \{a', \dots, b' - 1\}$ satisfies $|l - x_*| \le \kappa_{\mathrm{br}} n$, so $\|A_l - A_l'\| = |v(q_l) - v(q_l')| \le 2\pi K |q_l - q_l'| \le 2\pi M^{1 + \kappa_{\mathrm{br}} n} \eta_*$. Telescoping $T_{a', b'} - T'_{a', b'} = \sum_{l=a'}^{b'-1} T_{l+1, b'} (A_l - A_l') T'_{a', l}$ gives

$$
\|T_{a', b'} - T'_{a', b'}\| \le (b' - a') M^{b' - a' - 1} \cdot 2\pi M^{1 + \kappa_{\mathrm{br}} n} \eta_* \le (b' - a')\, 2\pi M^{3 \kappa_{\mathrm{br}} n} \eta_*.
$$

Since $\|T_{a', b'}\|, \|T'_{a', b'}\|, \|A_l\|, \|A_l'\| \ge 1$, $|\log u - \log w| \le |u - w|$ for $u, w \ge 1$, and $\log M > 1$ (check `S3.2`), we obtain $|g(a', b') - g'(a', b')| \le (b' - a')\, 2\pi M^{3 \kappa_{\mathrm{br}} n} \eta_*$, and similarly, using $|\max(c_0, u) - \max(c_0, w)| \le |u - w|$ and $1 \le 2 \kappa_{\mathrm{br}} n$,

$$
|W(a', b') - W'(a', b')| \le \sum_{l=a'}^{b'-1} \|A_l - A_l'\| \le (b' - a')\, 2\pi M^{1 + \kappa_{\mathrm{br}} n} \eta_* \le (b' - a')\, 2\pi M^{3 \kappa_{\mathrm{br}} n} \eta_*.
$$

Hence $|h(a', b') - h'(a', b')| \le 4\pi M^{3 \kappa_{\mathrm{br}} n} \eta_*$. For any $6$-Lipschitz shortfall observable $\mathcal{O}$ supported in $[x_* - \kappa_{\mathrm{br}} n, x_* + \kappa_{\mathrm{br}} n]$, putting $\varepsilon := M^{-\sigma_{\mathrm{br}} n}$ and noting $\frac{3}{10} \alpha_{\mathrm{pre}} - 3 \kappa_{\mathrm{br}} - \sigma_{\mathrm{br}} = \frac{1}{80} > 0$, we obtain

$$
|\mathcal{O}(q) - \mathcal{O}(q')| \le 480\pi M^{\alpha_{\mathrm{pre}} - n/80}\, \varepsilon \le 480\pi M_0^{\alpha_{\mathrm{pre}} - 200/80}\, \varepsilon \le \varepsilon,
$$

since $\alpha_{\mathrm{pre}} - 200/80 < 0$, $n \ge 200$, and $M \ge M_0$ (check `S4.3`).

Cover $[0, 1]^2$ by the four closed squares $S_\mu = I_x \times I_y$ ($\mu = 1, 2, 3, 4$) with $I_x, I_y \in \{[0, 1/2], [1/2, 1]\}$, of side $s_0 = 1/2$. For each $S_\mu$, put $S_\mu' = (I_x + [-1/8, 1/8]) \times (I_y + [-1/8, 1/8])$, a closed square of side $3/4 < 1$, and fix any $(x_c, y_c) \in S_\mu$. For each of the four pairs $(j_+, j_-) \in \{B_+ - 1, B_+\} \times \{B_- - 1, B_-\}$, let $E_+ = S_\mu \cap \mathcal{E}_+(j_+)$ and $E_- = S_\mu \cap \mathcal{E}_-(j_-)$, both compact by Lemma 4.3. For $p = (x_p, y_p) \in E_+$, set $J_p = I_y + (-1/8, 1/8)$ and $X_p(y) = x_p + \xi_0(p, y - y_p)$; for $y \in J_p$, $|y - y_p| < 5/8 < 3/4$, and $|X_p(y) - x_p| \le 24 M^{-\alpha_{\mathrm{pre}}} \cdot \frac{3}{4} < 1/8$ (check `S4.2`), so $(X_p(y), y) \in S_\mu'$. Define $J_p' = I_x + (-1/8, 1/8)$ and $Y_p(x) = y_p + \eta_0(p, x - x_p)$ analogously for $p \in E_-$. All hypotheses of Lemma 4.4 hold with $Q_+(x, y) = q_{j_+}(x, y)$ and $Q_-(x, y) = q_{-1 - j_-}(x, y)$. Because $S_\mu'$ has side $3/4 < 1$, the quotient map $\mathbb{R}^2 \to \mathbb{T}^2$ is injective on $S_\mu'$, so $\int_{S_\mu'} \widetilde{\mathcal{W}} \le \mathbb{E}[\mathcal{W}]$ and $|S_\mu' \cap \{\widetilde{\mathcal{H}} \ge \zeta - \varepsilon\}| \le \mathbb{P}(\mathcal{H} \ge \zeta / 2)$ (using $\varepsilon \le \zeta / 2$ and invariance of $m$ under $\Pi$ and $f_k^i$).

By Lemma 4.2(1) and Lemma 4.3(2), the union of $E_+ \cap E_-$ over the four pairs $(j_+, j_-)$ and four squares $S_\mu$ covers every lift in $[0, 1]^2$ of $\Pi(f_k^i(\mathrm{Good}_i))$. Summing (26) over the $4$ pairs and $4$ squares, and then over $i \in I_{\mathrm{mid}}$ with weight $10/n$, yields (29) with prefactor

$$
\frac{10\, \# I_{\mathrm{mid}}}{n} \cdot 4 \cdot 4 \cdot \frac{32}{3 (1/2)^2} \le \left(4 + \frac{10}{n}\right) \cdot \frac{2048}{3} \le 5 \cdot \frac{2048}{3} = \frac{10240}{3} < 4096 = C_{\mathrm{br}}
$$

(check `S4.3`). $\square$

---

## 5. Scarcity of cancellations

Throughout this section we assume $M \ge M_0 = 10^{200}$ (so $K = M - 4 > \frac{3}{4} M$, in fact $3/K < 4/M$ and $1/K < 2/M$; check `S5.2`), and use the Section 5 constants from Table 1. We abbreviate $\gamma := M^{1 - 2 c_{\mathrm{hyp}}} = M^{-9/10}$ in Lemmas 5.5–5.13.

### 5.1. Outward paths, hyperbolic times, and greedy matching

**Definition 5.1.** Fix a center $\iota \in \{0, -1\}$ and a real position $q_\iota \in \mathbb{R}$, and let $\theta \in \mathbb{R}$ vary. Consider the real orbit lift $(q_i)_{i \in \mathbb{Z}}$ determined by (8) from $(q_\iota, q_{\iota - 1}) = (q_\iota, \theta)$ (so $q_{\iota + 1} = \phi(q_\iota) - \theta$). Define the two *outward paths* by $q_j^+ = q_{\iota + j}$ and $q_j^- = q_{\iota - j}$ ($j \ge 0$), with potentials $v_j^\pm = v(q_j^\pm)$. On a given outward path (dropping the superscript $\pm$ when fixed), a sequence $(w_j)_{j \ge 0}$ solves the *path recurrence* if $w_{j+1} = v_j w_j - w_{j-1}$ for all $j \ge 1$. Let $(t_j)_{j \ge 0}$ and $(\tilde t_j)_{j \ge 0}$ be the solutions of the path recurrence with $(t_0, t_1) = (0, 1)$ and $(\tilde t_0, \tilde t_1) = (1, 0)$; whenever $j \ge 1$ and $t_j \ne 0$, put $R_j = -\tilde t_j / t_j$.

A *normalized solution* (at center $\iota$) is a sequence $(u_i)_{i \in \mathbb{Z}}$ solving $u_{i+1} = v(q_i) u_i - u_{i-1}$ for all $i \in \mathbb{Z}$ with $u_\iota = 1$; its outward restrictions are $u_j^\pm = u_{\iota \pm j}$ ($j \ge 0$), so $u_0^\pm = 1$. For $j \ge 1$, define

$$
\tau_j^\pm = \log_M \max(|t_j^\pm|, |t_{j-1}^\pm|), \qquad \upsilon_j^\pm = \log_M \max(|u_j^\pm|, |u_{j-1}^\pm|).
$$

An index $j \ge 2$ is a *hyperbolic time* for $u$ on the $\pm$ path if

$$
\tau_j^\pm - \tau_l^\pm \ge c_{\mathrm{hyp}} (j - l) \quad (1 \le l < j), \qquad \tau_{j+1}^\pm - \tau_j^\pm \ge c_1, \qquad \upsilon_j^\pm - \upsilon_{j+1}^\pm \ge c_1, \qquad \upsilon_{j+1}^\pm - \upsilon_{j+2}^\pm \ge c_1. \tag{30}
$$

A pair $(j_+, j_-)$ of integers $\ge 2$ is *matched* at $\theta$ (for $u$) if $j_+$ is a hyperbolic time for $u$ on the $+$ path, $j_-$ is a hyperbolic time for $u$ on the $-$ path, and $|\tau_{j_+}^+ - \tau_{j_-}^-| \le \rho_{\mathrm{match}}$.

**Lemma 5.2 (Outward-path identities and endpoint-small solutions).**

1. *Fix $\iota \in \{0, -1\}$ and $q_\iota \in \mathbb{R}$. On each outward path, $q_{j+1}^\pm = \phi(q_j^\pm) - q_{j-1}^\pm$ ($j \ge 1$), $\partial_\theta q_j^- = t_j^-$, and $\partial_\theta q_j^+ = -t_j^+$ for all $j \ge 0$. Moreover, $v_j^\pm$, $t_j^\pm$, and $\tilde t_j^\pm$ are $1$-periodic in both $q_\iota$ and $\theta$. For any solution $(w_j)_{j \ge 0}$ of the path recurrence with $w_0 = 1$, one has $w_{j-1} t_j - w_j t_{j-1} = 1$ for all $j \ge 1$. For any normalized solution $u$, both $u^\pm$ solve their path recurrences, $u_1^+ + u_1^- = v(q_\iota)$, every pair $(t_j^\pm, t_{j-1}^\pm)$ and $(u_j^\pm, u_{j-1}^\pm)$ ($j \ge 1$) is nonzero, $\tau_1^\pm = 0$, $\upsilon_1^\pm \ge 0$, and $|\tau_{j+1}^\pm - \tau_j^\pm| \le 1$, $|\upsilon_{j+1}^\pm - \upsilon_j^\pm| \le 1$ for all $j \ge 1$.*
2. *Let $n \ge 1$ and $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(0, n)$. Put $\delta_0 = \delta_{\mathrm{can}}$. Then there exist $\iota \in \{0, -1\}$ and a normalized solution $u$ along the orbit of $z$ with $|u_{-1 - \iota}| \le 1$ (hence $\|(u_0, u_{-1})^\top\| \le \sqrt{2}$) such that, setting $N_+ = n - \iota$ and $N_- = n + \iota + 1$ (so $\{N_+, N_-\} = \{n, n + 1\}$),*

$$
\tau_{N_-}^- \ge (1 - \delta_0) n - \log_M 3, \qquad \tau_{N_+}^+ \ge (1 - 2\delta_0) n - \log_M 3,
$$

   *and the deficits $\Gamma_{\tau, \pm} := (N_\pm - 1) - (\tau_{N_\pm}^\pm - \tau_1^\pm)$ and $\Gamma_{\upsilon, \pm} := (N_\pm - 1) - (\upsilon_1^\pm - \upsilon_{N_\pm}^\pm)$ satisfy*

$$
0 \le \Gamma_{\tau, -},\, \Gamma_{\upsilon, -} \le \delta_0 n + \log_M 3, \qquad 0 \le \Gamma_{\tau, +},\, \Gamma_{\upsilon, +} \le 2\delta_0 n + \log_M 3. \tag{31}
$$

*Proof.* (1) Evaluating (8) at $\iota \pm j$ gives $q_{j+1}^\pm = \phi(q_j^\pm) - q_{j-1}^\pm$, and the same gives the path recurrence for $u^\pm$. Since $q_0^\pm = q_\iota$, $q_1^- = \theta$, and $q_1^+ = \phi(q_\iota) - \theta$, differentiating in $\theta$ shows that $\partial_\theta q_j^-$ and $\partial_\theta q_j^+$ solve the path recurrence with initial pairs $(0, 1)$ and $(0, -1)$, giving $t_j^-$ and $-t_j^+$. Periodicity follows from Lemma 2.1(1). As in the proof of Lemma 2.4, $w_j t_{j+1} - w_{j+1} t_j = w_{j-1} t_j - w_j t_{j-1} = w_0 t_1 - w_1 t_0 = 1$ for all $j \ge 1$. At index $\iota$, $u_{\iota + 1} + u_{\iota - 1} = v(q_\iota) u_\iota = v(q_\iota)$, i.e. $u_1^+ + u_1^- = v(q_\iota)$. The step matrix $B_j = \begin{pmatrix} v_j & -1 \\ 1 & 0 \end{pmatrix}$ is invertible with $\|B_j\|_\infty, \|B_j^{-1}\|_\infty \le M$ by Lemma 2.1(2); since $(t_1, t_0) = (1, 0)$ and $(u_1^\pm, u_0^\pm) = (u_1^\pm, 1)$ are nonzero, every pair at $j \ge 1$ is nonzero, $\tau_1^\pm = 0$, $\upsilon_1^\pm = \log_M \max(|u_1^\pm|, 1) \ge 0$, and the $\ell_\infty$ norm changes by a factor in $[M^{-1}, M]$ per step, giving $|\tau_{j+1}^\pm - \tau_j^\pm| \le 1$ and $|\upsilon_{j+1}^\pm - \upsilon_j^\pm| \le 1$.

(2) Since $T_{0, -n} \in \mathrm{SL}(2, \mathbb{R})$ and $\|T_{0, -n}\| = \|T_{-n, 0}\| \ge M^{(1 - \delta_0) n}$, choose a unit eigenvector $b = (b_0, b_{-1})^\top$ of $T_{0, -n}^\top T_{0, -n}$ for its smaller eigenvalue $\|T_{0, -n}\|^{-2}$, so $\|T_{0, -n} b\| = \|T_{0, -n}\|^{-1} \le M^{-(1 - \delta_0) n}$. Then

$$
\|T_{0, n} b\| = \|T_{-n, n} T_{0, -n} b\| \le \|T_{-n, n}\|\, \|T_{0, -n} b\| \le M^{\delta_0 n} M^{-(1 - \delta_0) n} = M^{-(1 - 2\delta_0) n}.
$$

Pick $\iota \in \{0, -1\}$ with $|b_\iota| = \max(|b_0|, |b_{-1}|) \ge 1/\sqrt{2}$, and let $(u_i)_{i \in \mathbb{Z}}$ be the linearized solution with $(u_0, u_{-1})^\top = b / b_\iota$. Then $u_\iota = 1$ and $|u_{-1 - \iota}| \le 1$. Note that $(u_{N_-}^-, u_{N_- - 1}^-) = (u_{-n-1}, u_{-n})$ and $(u_{N_+}^+, u_{N_+ - 1}^+) = (u_n, u_{n-1})$, so

$$
\max(|u_{N_-}^-|, |u_{N_- - 1}^-|) \le \frac{\|T_{0, -n} b\|}{|b_\iota|} \le \sqrt{2}\, M^{-(1 - \delta_0) n}, \qquad \max(|u_{N_+}^+|, |u_{N_+ - 1}^+|) \le \sqrt{2}\, M^{-(1 - 2\delta_0) n}.
$$

Hence $\upsilon_{N_-}^- \le -(1 - \delta_0) n + \log_M \sqrt{2}$ and $\upsilon_{N_+}^+ \le -(1 - 2\delta_0) n + \log_M \sqrt{2}$. On each path, the Wronskian identity in (1) at $j = N_\pm$ gives $1 = |u_{N_\pm - 1}^\pm t_{N_\pm}^\pm - u_{N_\pm}^\pm t_{N_\pm - 1}^\pm| \le 2 M^{\upsilon_{N_\pm}^\pm + \tau_{N_\pm}^\pm}$, so $\tau_{N_\pm}^\pm \ge -\upsilon_{N_\pm}^\pm - \log_M 2$. Since $2\sqrt{2} < 3$ (check `S5.1`), this gives the two lower bounds on $\tau_{N_\pm}^\pm$. Finally, nonnegativity of $\Gamma_{\tau, \pm}$ and $\Gamma_{\upsilon, \pm}$ follows from the $1$-Lipschitz bounds in (1), and using $N_\pm - 1 \le n$, $\tau_1^\pm = 0$, $\upsilon_1^\pm \ge 0$, and $\sqrt{2} < 3$ yields (31). $\square$

**Lemma 5.3 (Greedy matching of hyperbolic times).** *Assume $M \ge M_0$ and let $n \ge t_{\min} = 1000$. Put $p = \lceil 3n/5 \rceil$.*

1. *For every $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(0, n)$, with $\iota$ and $u$ as in Lemma 5.2(2), there exist strictly increasing sequences $2 \le j_1^+ < \dots < j_p^+ \le n - 1$ and $2 \le j_1^- < \dots < j_p^- \le n - 1$ such that $(j_l^+, j_l^-)$ is matched for $u$ at $\theta = q_{\iota - 1}$ for every $1 \le l \le p$.*
2. *The number of pairs of strictly increasing $p$-tuples in $\{2, \dots, n - 1\}$ is at most $\exp(2n H(3/5))$, where $H(x) = -x \log x - (1 - x) \log(1 - x)$.*

*Proof.* (1) Put $\delta_0 = \delta_{\mathrm{can}}$, $\rho = \rho_{\mathrm{match}} = 11/20$, $A_- = N_- - 2$, and $A_+ = N_+ - 2$ (both in $\{n - 2, n - 1\}$). Write $x_i = \tau_i^-$ ($1 \le i \le N_-$) and $y_j = \tau_j^+$ ($1 \le j \le N_+$). Since $|x_{i+1} - x_i| \le 1$ and $|y_{j+1} - y_j| \le 1$, Lemma 5.2(2) gives $x_{A_-} \ge x_{N_-} - 2 \ge (1 - \delta_0) n - 2 - \log_M 3$ and $y_{A_+} \ge (1 - 2\delta_0) n - 2 - \log_M 3$. Put

$$
T = \min(x_{A_-}, y_{A_+}) - 1 \ge (1 - 2\delta_0) n - 3 - \log_M 3 > 2,
$$

using $n \ge t_{\min}$ and $M \ge M_0$ (check `S5.1`).

Let $1 = a_0 < a_1 < \dots < a_P \le A_-$ be the strict running-record indices of $(x_i)_{i=1}^{A_-}$, i.e. those $i$ with $x_i > x_{i'}$ for all $1 \le i' < i$. Then $0 = x_{a_0} < x_{a_1} < \dots < x_{a_P} = \max_{1 \le i \le A_-} x_i \ge T + 1$. For each $0 \le r < P$, since $x_{a_{r+1} - 1} \le x_{a_r}$, we have $0 < x_{a_{r+1}} - x_{a_r} \le x_{a_{r+1}} - x_{a_{r+1} - 1} \le 1$. Likewise, let $1 = b_0 < b_1 < \dots < b_Q \le A_+$ be the strict running-record indices of $(y_j)_{j=1}^{A_+}$, so $0 = y_{b_0} < y_{b_1} < \dots < y_{b_Q} \ge T + 1$ and $0 < y_{b_{s+1}} - y_{b_s} \le 1$ for $0 \le s < Q$.

Set $\mathcal{R} = \{r \in \{0, \dots, P\} : x_{a_r} \in [1, T]\}$. Because $x_{a_0} = 0 < 1$, $T > 2$, $x_{a_P} \ge T + 1$, and consecutive increments are at most $1$, $\mathcal{R}$ is a nonempty contiguous block $\{r_{\min}, \dots, r_{\max}\}$ with $1 \le r_{\min} \le r_{\max} < P$, $x_{a_{r_{\min}}} \le x_{a_{r_{\min} - 1}} + 1 < 2$, and $x_{a_{r_{\max}}} \ge x_{a_{r_{\max} + 1}} - 1 > T - 1$. Thus $\#\mathcal{R} - 1 \ge x_{a_{r_{\max}}} - x_{a_{r_{\min}}} > T - 3$, i.e. $\#\mathcal{R} > T - 2$. Every $r \in \mathcal{R}$ has $a_r \in \{2, \dots, A_-\}$.

Process $r = r_{\min}, r_{\min} + 1, \dots, r_{\max}$ in increasing order: assign to $r$ the smallest previously unused index $\mu(r) = s \in \{1, \dots, Q\}$ satisfying $|y_{b_s} - x_{a_r}| \le \rho$; if no such $s$ exists, place $r$ in the unmatched set $\mathcal{U}$. If $r < r'$ are both matched, then $\mu(r')$ was unused when $r$ was processed; if $\mu(r') < \mu(r)$, then $x_{a_r} - \rho < x_{a_{r'}} - \rho \le y_{b_{\mu(r')}} < y_{b_{\mu(r)}} \le x_{a_r} + \rho$, contradicting the minimality of $\mu(r)$. Hence $\mu$ is strictly increasing on $\mathcal{R} \setminus \mathcal{U}$, and every $\mu(r)$ satisfies $b_{\mu(r)} \in \{2, \dots, A_+\}$.

We bound $\#\mathcal{U} \le 10 \Gamma_{\tau, -}$. For any $r_0 \in \mathcal{U}$, let $S(r_0) = \{\mu(r) : r \in \mathcal{R} \setminus \mathcal{U},\, r < r_0\}$. Since $y_{b_0} = 0 < 1 - \rho \le x_{a_{r_0}} - \rho$ and $y_{b_Q} \ge T + 1 > T + \rho \ge x_{a_{r_0}} + \rho$, let $s_+ \in \{0, \dots, Q - 1\}$ be the largest index with $y_{b_{s_+}} \le x_{a_{r_0}} + \rho$. Then $y_{b_{s_+ + 1}} > x_{a_{r_0}} + \rho$, so $y_{b_{s_+}} \ge y_{b_{s_+ + 1}} - 1 > x_{a_{r_0}} + \rho - 1 > x_{a_{r_0}} - \rho$ (since $2\rho - 1 = 1/10 > 0$). Thus $s_+ \ge 1$ and $|y_{b_{s_+}} - x_{a_{r_0}}| \le \rho$; because $r_0 \in \mathcal{U}$, we have $s_+ \in S(r_0)$. Let $s_- \in \{1, \dots, s_+\}$ be the smallest index such that $\{s_-, s_- + 1, \dots, s_+\} \subset S(r_0)$, so $s_- - 1 \notin S(r_0)$. Put $\mathcal{M}_0 = \{r \in \mathcal{R} \setminus \mathcal{U} : r < r_0,\, \mu(r) \in \{s_-, \dots, s_+\}\}$ (so $\#\mathcal{M}_0 = s_+ - s_- + 1 \ge 1$) and $p_0 = \min \mathcal{M}_0 < r_0$. We have $y_{b_{s_- - 1}} < x_{a_{p_0}} - \rho$: if $s_- - 1 = 0$, this holds since $y_{b_0} = 0 < 1 - \rho \le x_{a_{p_0}} - \rho$; if $s_- - 1 \ge 1$, then $s_- - 1$ was unused when $p_0$ was processed and satisfies $s_- - 1 < s_- \le \mu(p_0)$, so $y_{b_{s_- - 1}} < y_{b_{\mu(p_0)}} \le x_{a_{p_0}} + \rho$, and minimality of $\mu(p_0)$ forces $y_{b_{s_- - 1}} < x_{a_{p_0}} - \rho$. Consequently,

$$
\#\mathcal{M}_0 + 1 = s_+ - s_- + 2 \ge y_{b_{s_+ + 1}} - y_{b_{s_- - 1}} > x_{a_{r_0}} - x_{a_{p_0}} + 2\rho.
$$

Put $q_0 = \#(\mathcal{U} \cap \{p_0, \dots, r_0\}) \ge 1$. Since $\mathcal{M}_0$ and $\mathcal{U} \cap \{p_0, \dots, r_0\}$ are disjoint subsets of $\{p_0, \dots, r_0\}$, we obtain $r_0 - p_0 + 1 \ge \#\mathcal{M}_0 + q_0 > x_{a_{r_0}} - x_{a_{p_0}} + (2\rho - 1) + q_0$. Using $a_{r_0} - a_{p_0} \ge r_0 - p_0$, $2\rho - 1 = 1/10$, and $q_0 \ge 1$,

$$
\sum_{i = a_{p_0}}^{a_{r_0} - 1} \big(1 - (x_{i+1} - x_i)\big) = (a_{r_0} - a_{p_0}) - (x_{a_{r_0}} - x_{a_{p_0}}) > (q_0 - 1) + \frac{1}{10} \ge \frac{q_0}{10}.
$$

Repeatedly choosing $r_0$ to be the largest remaining element of $\mathcal{U}$ and deleting $\mathcal{U} \cap \{p_0, \dots, r_0\}$ yields intervals $\{p_1, \dots, r_1\}, \{p_2, \dots, r_2\}, \dots$ with $r_{\nu + 1} < p_\nu$ covering $\mathcal{U}$. The index sets $\{a_{p_\nu}, \dots, a_{r_\nu} - 1\}$ are pairwise disjoint subsets of $\{1, \dots, N_- - 1\}$, and every term $1 - (x_{i+1} - x_i)$ is nonnegative, so summing gives $\#\mathcal{U} \le 10 \Gamma_{\tau, -}$.

Next count the non-hyperbolic indices in $\{2, \dots, A_\pm\}$ on each path. Applying Lemma 2.3(2) to $(\tau_{r+1}^\pm - \tau_r^\pm)_{r=1}^{N_\pm - 1}$ shows that at most $\Gamma_{\tau, \pm} / (1 - c_{\mathrm{hyp}})$ indices fail the first inequality in (30). Since $1 - (\tau_{r+1}^\pm - \tau_r^\pm) \ge 0$ and $1 - (\upsilon_r^\pm - \upsilon_{r+1}^\pm) \ge 0$ for all $1 \le r \le N_\pm - 1$, and $j \le A_\pm = N_\pm - 2$ implies $j + 2 \le N_\pm$, at most $\Gamma_{\tau, \pm} / (1 - c_1)$ indices fail $\tau_{j+1}^\pm - \tau_j^\pm \ge c_1$, at most $\Gamma_{\upsilon, \pm} / (1 - c_1)$ fail $\upsilon_j^\pm - \upsilon_{j+1}^\pm \ge c_1$, and at most $\Gamma_{\upsilon, \pm} / (1 - c_1)$ fail $\upsilon_{j+1}^\pm - \upsilon_{j+2}^\pm \ge c_1$. By (31), the total number of non-hyperbolic indices across both paths is at most

$$
(3 \delta_0 n + 2 \log_M 3)\left(\frac{1}{1 - c_{\mathrm{hyp}}} + \frac{3}{1 - c_1}\right).
$$

Because $r \mapsto a_r$ and $r \mapsto b_{\mu(r)}$ are both injective, discarding every $r \in \mathcal{R} \setminus \mathcal{U}$ for which $a_r$ or $b_{\mu(r)}$ is non-hyperbolic leaves strictly more than

$$
(1 - 2\delta_0) n - 5 - \log_M 3 - 10(\delta_0 n + \log_M 3) - (3\delta_0 n + 2\log_M 3)\left(\frac{1}{1 - c_{\mathrm{hyp}}} + \frac{3}{1 - c_1}\right)
$$

matched pairs. Using $\log_M 3 \le \log_{M_0} 3$, check `S5.1` certifies that the coefficient of $n$ is $2461/4000 > 3/5$, the constant subtracted is less than $10$, and $\frac{2461}{4000} n - 10 > \frac{3}{5} n + 1 \ge p$ at $n = t_{\min}$ (hence for all $n \ge t_{\min}$, as $\frac{2461}{4000} - \frac{3}{5} > 0$). Taking the first $p$ surviving pairs $(b_{\mu(r)}, a_r) \in \{2, \dots, n - 1\}^2$ proves (1).

(2) Since $n \ge t_{\min}$, we have $p < \frac{3}{5} n + 1 \le n - 2$ (check `S5.1`), so $x := p/n \in [3/5, 1)$. The number of such pairs is $\binom{n - 2}{p}^2 \le \binom{n}{p}^2$. From $1 = (x + (1 - x))^n \ge \binom{n}{p} x^p (1 - x)^{n - p} = \binom{n}{p} e^{-n H(x)}$ and $H'(u) = \log((1 - u)/u) < 0$ on $(1/2, 1)$, we obtain $\binom{n}{p} \le e^{n H(x)} \le e^{n H(3/5)}$. Squaring gives (2). $\square$

### 5.2. Rescaled paths and the cubic relation

**Lemma 5.4 (Boundary-value expansion).** *Assume $M \ge M_0$. Let $u$ be a normalized solution, fix either outward path (dropping $\pm$), and let $j \ge 2$ be a hyperbolic time for $u$ on that path. Put $L_j = |t_j|$. Then:*

1. *$L_j = M^{\tau_j} > 0$, $|t_l| \le L_j M^{-c_{\mathrm{hyp}}(j - l)}$ for $0 \le l \le j$, and $|t_{j+1}| \ge M^{c_1} L_j > 0$.*
2. *$|u_{j+1}| \le M^{-c_1} |u_j| \le M^{-2 c_1} |u_{j-1}|$ and $|u_{j-1}| \le 2 / L_j$.*
3. *$R_j$ and $R_{j+1}$ are well defined, $v_j - t_{j-1}/t_j = t_{j+1}/t_j \ne 0$, and*

$$
u_1 = R_j + \frac{1}{t_j^2 (v_j - t_{j-1}/t_j)} + \varepsilon_j, \qquad |\varepsilon_j| \le \frac{2 M^{-3 c_1}}{L_j^2}. \tag{32}
$$

*Proof.* (1) For $1 \le l < j$, (30) gives $\max(|t_l|, |t_{l-1}|) = M^{\tau_l} \le M^{\tau_j - c_{\mathrm{hyp}}(j - l)}$. At $l = j - 1$ this gives $|t_{j-1}| < M^{\tau_j}$, forcing $L_j = |t_j| = M^{\tau_j} > 0$. Thus $|t_l| \le L_j M^{-c_{\mathrm{hyp}}(j - l)}$ for $1 \le l < j$, and trivially for $l = 0$ ($t_0 = 0$) and $l = j$. Next, $\max(|t_{j+1}|, |t_j|) = M^{\tau_{j+1}} \ge M^{c_1} L_j > L_j$, so $|t_{j+1}| \ge M^{c_1} L_j$.

(2) From $\upsilon_{j+1} - \upsilon_{j+2} \ge c_1$, we have $\max(|u_{j+1}|, |u_j|) \ge M^{c_1} \max(|u_{j+2}|, |u_{j+1}|) > |u_{j+1}|$ (since $(u_{j+2}, u_{j+1}) \ne (0, 0)$), so $|u_j| = \max(|u_{j+1}|, |u_j|) \ge M^{c_1} |u_{j+1}|$. Similarly, $\upsilon_j - \upsilon_{j+1} \ge c_1$ gives $\max(|u_j|, |u_{j-1}|) \ge M^{c_1} |u_j| > |u_j|$, so $|u_{j-1}| \ge M^{c_1} |u_j|$. By Lemma 5.2(1), $u_{j-1} t_j - u_j t_{j-1} = 1$, whence

$$
|u_{j-1}| L_j \le 1 + |u_j|\, |t_{j-1}| \le 1 + M^{-c_1 - c_{\mathrm{hyp}}} |u_{j-1}| L_j.
$$

Since $M^{-c_1 - c_{\mathrm{hyp}}} < 1/2$ (check `S5.1`), it follows that $|u_{j-1}| \le 2 / L_j$.

(3) Since $t_j, t_{j+1} \ne 0$, both $R_j$ and $R_{j+1}$ exist. The sequence $w = \tilde t + R_j t$ solves the path recurrence with $w_0 = 1$ and $w_j = 0$. Lemma 5.2(1) gives $w_{j-1} t_j = 1$, so $w_{j+1} = v_j w_j - w_{j-1} = -1/t_j$. Since also $w_{j+1} = \tilde t_{j+1} + R_j t_{j+1} = (R_j - R_{j+1}) t_{j+1}$, we obtain $R_{j+1} - R_j = 1/(t_j t_{j+1})$. Because $u_0 = 1$, we have $u = \tilde t + u_1 t$, so $u_{j+1} = (u_1 - R_{j+1}) t_{j+1}$. Setting $\varepsilon_j = u_{j+1} / t_{j+1}$ and noting $t_{j+1} = t_j(v_j - t_{j-1}/t_j)$ gives $u_1 = R_j + (t_j t_{j+1})^{-1} + \varepsilon_j$, with $|\varepsilon_j| \le M^{-2 c_1} (2 / L_j) / (M^{c_1} L_j) = 2 M^{-3 c_1} / L_j^2$. $\square$

**Lemma 5.5 (Derivatives along a rescaled outward path).** *Assume $M \ge M_0$. Fix $\iota \in \{0, -1\}$, $q_\iota, \theta_* \in \mathbb{R}$, an outward path (dropping $\pm$), and an index $j \ge 2$ that is a hyperbolic time at $\theta_*$ for some normalized solution. Put $L_j = |t_j(\theta_*)|$, parametrize $\theta = \theta_* + \xi / L_j$ (writing $q_l(\xi)$, $t_l(\xi)$, and $R_j(\xi)$ below for the values at $\theta_* + \xi / L_j$), write $D = d/d\xi$, and put $\rho_l = M^{-c_{\mathrm{hyp}}(j - l)}$ for $0 \le l \le j$. Then for all $\xi \in [-1, 1]$ and $0 \le l \le j$:*

1. *$|q_l(\xi) - q_l(0)| \le 2 \rho_l$ and $|D q_l(\xi)| \le 2 \rho_l$;*
2. *$|D^p q_l(\xi)| \le 20^p \rho_l^p M^{1 - p c_{\mathrm{hyp}}}$ for $2 \le p \le 5$;*
3. *$\frac{1}{2} L_j \le |t_j(\xi)| \le \frac{3}{2} L_j$, and $|t_l(\xi)| \le 2 L_j \rho_l$ for $0 \le l < j$;*
4. *the quotient $E(\xi) = t_{j-1}(\xi) / t_j(\xi)$ is $C^\infty$ on an open neighborhood of $[-1, 1]$ and satisfies $|E(\xi)| \le 4 M^{-c_{\mathrm{hyp}}}$ and $|D^p E(\xi)| \le M^{-c_{\mathrm{hyp}}}$ for $1 \le p \le 4$ and $\xi \in [-1, 1]$.*

*Proof.* Write $c = c_{\mathrm{hyp}}$ and $\gamma = M^{1 - 2c} = M^{-9/10}$ (decreasing in $M$, with $\gamma \le M_0^{-9/10} < 1/4$). Note first that if a sequence $(w_l)_{l=0}^j$ satisfies $w_0 = w_1 = 0$ and $w_{i+1} = \tilde v_i w_i - w_{i-1} + f_i$ ($1 \le i < j$) with $|\tilde v_i| \le K + 2$, then setting $B_i = \begin{pmatrix} \tilde v_i & -1 \\ 1 & 0 \end{pmatrix}$ ($\|B_i\|_\infty \le M$), induction gives $(w_l, w_{l-1})^\top = \sum_{i=1}^{l-1} B_{l-1} \cdots B_{i+1} (f_i, 0)^\top$, so $|w_l| \le \sum_{i=1}^{l-1} M^{l - 1 - i} |f_i|$ for all $0 \le l \le j$.

Let $\sigma = -1$ on the $+$ path and $\sigma = +1$ on the $-$ path, so $D q_l(\xi) = \sigma t_l(\xi) / L_j$ by Lemma 5.2(1), $q_0(\xi) = q_\iota$, and $q_1(\xi) = q_1(0) + \sigma \xi / L_j$. By Lemma 5.4(1) at $\theta_*$, $|t_l(0)| / L_j \le \rho_l$ for $0 \le l \le j$ and $|t_j(0)| / L_j = 1$.

(1) Fix $\xi \in [-1, 1]$ and put $\Delta_l = q_l(\xi) - q_l(0)$. Then $w_l := \Delta_l - \sigma (\xi / L_j) t_l(0)$ has $w_0 = w_1 = 0$ and satisfies $w_{i+1} = v(q_i(0)) w_i - w_{i-1} + f_i$, where $f_i = \phi(q_i(0) + \Delta_i) - \phi(q_i(0)) - v(q_i(0)) \Delta_i$ satisfies $|f_i| \le \frac{1}{2}(2\pi M) \Delta_i^2 = \pi M \Delta_i^2$ by Taylor's theorem. Hence $|\Delta_l| \le \rho_l + \pi \sum_{i=1}^{l-1} M^{l - i} \Delta_i^2$. We induct on $l$: for $l = 0, 1$ this gives $|\Delta_l| \le \rho_l \le 2\rho_l$; if $|\Delta_i| \le 2\rho_i$ for all $i < l$, then since $\rho_i = \rho_l M^{-c(l - i)}$ and $\rho_l \le 1$,

$$
|\Delta_l| \le \rho_l + 4\pi \rho_l^2 \sum_{i=1}^{l-1} \gamma^{l - i} \le \rho_l + \frac{4\pi \gamma}{1 - \gamma}\, \rho_l \le 2 \rho_l,
$$

because $8\pi \gamma / (1 - \gamma) \le 1$ (check `S5.2`). Next, $\tilde w_l := D q_l(\xi) - \sigma t_l(0) / L_j$ has $\tilde w_0 = \tilde w_1 = 0$ and solves $\tilde w_{i+1} = v(q_i(0)) \tilde w_i - \tilde w_{i-1} + (v(q_i(\xi)) - v(q_i(0))) D q_i(\xi)$. Since $|v(q_i(\xi)) - v(q_i(0))| \le 2\pi M |\Delta_i| \le 4\pi M \rho_i$, induction on $l$ gives $|D q_l(\xi)| \le \rho_l + 8\pi \rho_l^2 \frac{\gamma}{1 - \gamma} \le 2 \rho_l$.

(2) We induct on $p \in \{2, 3, 4, 5\}$. Since $q_0$ is constant and $q_1$ is affine in $\xi$, $D^p q_0 = D^p q_1 = 0$. Applying Lemma 2.8(2) to $q_{i+1} = \phi(q_i) - q_{i-1}$ gives $D^p q_{i+1} = v(q_i) D^p q_i - D^p q_{i-1} + F_{p, i}$, where $F_{p, i}$ sums $\phi^{(|\mathcal{P}|)}(q_i) \prod_{\beta \in \mathcal{P}} D^{|\beta|} q_i$ over all set partitions $\mathcal{P}$ of $\{1, \dots, p\}$ with $|\mathcal{P}| \ge 2$. The partition into $p$ singletons has magnitude at most $(2\pi)^{p-1} M (2\rho_i)^p = 2(4\pi)^{p-1} M \rho_i^p$ by (1). Every other partition $\mathcal{P}$ with $|\mathcal{P}| \ge 2$ has $|\phi^{(|\mathcal{P}|)}(q_i)| \le (2\pi)^{|\mathcal{P}| - 1} M \le (2\pi)^{p-1} M$ and at least one block of size $b \ge 2$; each block of size $b \ge 2$ contributes at most $20^b \rho_i^b M^{1 - bc} \le 20^b \gamma \rho_i^b$ (by the induction hypothesis), and each singleton contributes at most $2\rho_i \le 20 \rho_i$. Since $\gamma < 1$, such a partition contributes at most $20^p \gamma (2\pi)^{p-1} M \rho_i^p \le 20^p \gamma \cdot 2(4\pi)^{p-1} M \rho_i^p$. Check `S5.2` certifies that the number of such partitions times $20^p \gamma$ is less than $1/100$ for each $2 \le p \le 5$, so $|F_{p, i}| \le \frac{101}{100} \cdot 2(4\pi)^{p-1} M \rho_i^p$. Propagating with $\tilde v_i = v(q_i(\xi))$ and using $M^{1 - pc} \le \gamma$ gives

$$
|D^p q_l(\xi)| \le \frac{101}{100} \cdot 2(4\pi)^{p-1} \rho_l^p \sum_{i=1}^{l-1} M^{(1 - pc)(l - i)} \le \frac{101/100}{1 - \gamma} \cdot 2(4\pi)^{p-1} \rho_l^p M^{1 - pc} \le 20^p \rho_l^p M^{1 - pc},
$$

since $\frac{101/100}{1 - \gamma} < 2$ and $2(4\pi)^{p-1} < 20^p / 2$ for $2 \le p \le 5$ (check `S5.2`).

(3) Since $|D q_j(0)| = 1$ and $|D^2 q_j| \le 20^2 \gamma = 400 \gamma < 1/2$ on $[-1, 1]$ (check `S5.2`), we have $|D q_j(\xi) - D q_j(0)| \le 400 \gamma < 1/2$, so $\frac{1}{2} \le |D q_j(\xi)| \le \frac{3}{2}$. Multiplying by $L_j$ and using (1) gives (3).

(4) Put $Y_0 = D q_j$ and $Y_1 = D q_{j-1}$. Since $Y_0$ is $C^\infty$ on $\mathbb{R}$ and $|Y_0| \ge 1/2$ on $[-1, 1]$, $Y_0$ is nonzero on an open interval containing $[-1, 1]$, so $E = Y_1 / Y_0$ is $C^\infty$ there. On $[-1, 1]$, $|Y_1| \le 2 \rho_{j-1} = 2 M^{-c}$, so $|E| \le 4 M^{-c}$. For $1 \le i \le 4$, (2) gives $|D^i Y_0| \le 20^{i+1} M^{1 - (i+1)c} \le 20^{i+1} \gamma$ and $|D^i Y_1| \le 20^{i+1} M^{-c(i+1)} M^{1 - (i+1)c} = 20^{i+1} M^{1 - 2(i+1)c} \le 20^{i+1} \gamma M^{-c}$ (since $2(i + 1) \ge 4 > 3$). Applying Lemma 2.8(2) to $Y_0^{-1}$ with $|(y^{-1})^{(s)}| = s! |y|^{-s-1} \le s! 2^{s+1}$ and $\gamma^s \le \gamma$ gives $|D^i(Y_0^{-1})| \le \gamma \Omega_i$, where $\Omega_i = \sum_{\mathcal{P}} |\mathcal{P}|!\, 2^{|\mathcal{P}| + 1} \prod_{\beta \in \mathcal{P}} 20^{|\beta| + 1}$ summed over all set partitions of $\{1, \dots, i\}$. By the Leibniz rule and $\gamma^2 \le \gamma$, for $1 \le p \le 4$,

$$
|D^p E| \le \gamma M^{-c} C_p, \qquad C_p := 2 \cdot 20^{p+1} + 2 \Omega_p + \sum_{i=1}^{p-1} \binom{p}{i} 20^{p - i + 1} \Omega_i.
$$

Check `S5.2` verifies $\max_{1 \le p \le 4} C_p = 51013152000000 < 10^{14}$ and $10^{14} \gamma < 1$, giving $|D^p E| \le M^{-c}$. $\square$

**Lemma 5.6 (Fourth derivative of $R_j$).** *Under the hypotheses and notation of Lemma 5.5, $R_j(\xi)$ is defined and $C^\infty$ on an open neighborhood of $[-1, 1]$, and*

$$
L_j^2 |D^4 R_j(\xi)| \le 10^9 M^{-53/20} \qquad (\xi \in [-1, 1]). \tag{33}
$$

*Proof.* Write $c = c_{\mathrm{hyp}} = 19/20$. By Lemma 5.5(3), $|t_j(\xi)| \ge L_j / 2 > 0$ on $[-1, 1]$, so $t_j \ne 0$ on an open interval $I_0 \supset [-1, 1]$. For $\xi \in I_0$, let $J(\xi)$ be the $(j - 1) \times (j - 1)$ Jacobi matrix of Lemma 2.4 on $(a, b) = (0, j)$ with diagonal entries $v(q_1(\xi)), \dots, v(q_{j-1}(\xi))$. Then $\det J = t_j \ne 0$, and $G := J^{-1}$ is $C^\infty$ on $I_0$ with entries $G_{ab} = t_{\min(a, b)} U_{\max(a, b)}$ ($1 \le a, b \le j - 1$), where $U = \tilde t + R_j t$ is the unique solution of the path recurrence with $U_0 = 1$ and $U_j = 0$. Since $t_1 = 1$, we have $R_j = U_1 = G_{1, 1}$ and $G_{1, a} = G_{a, 1} = U_a$.

Fix $\xi \in [-1, 1]$ and put $\ell_a = j - a \ge 1$ for $1 \le a \le j - 1$. By Lemma 5.2(1), $U_{j-1} t_j = 1$, so $(U_j, U_{j-1}) = (0, 1/t_j)$ has $\ell_\infty$ norm at most $2 / L_j$. Applying $\ell_a - 1 = j - 1 - a$ inverse step matrices (each of $\ell_\infty$ norm at most $M$) gives $L_j |U_a| \le 2 M^{\ell_a - 1}$. Combined with $|t_a| \le 2 L_j M^{-c \ell_a}$ from Lemma 5.5(3), this yields

$$
|G_{ab}| \le 4 M^{\min(\ell_a, \ell_b) - 1 - c \max(\ell_a, \ell_b)} \qquad (1 \le a, b \le j - 1).
$$

Next, for $1 \le p \le 4$ and $1 \le a \le j - 1$, apply Lemma 2.8(2) to $v(q_a)$, using $|v^{(s)}| = |\phi^{(s+1)}| \le (2\pi)^s M$ ($s \ge 1$). The singleton partition contributes at most $(2\pi)^p M (2 M^{-c \ell_a})^p = (4\pi)^p M^{1 - c p \ell_a}$. Each remaining partition of $\{1, \dots, p\}$ (fewer than $15$, since $\{1, 2, 3, 4\}$ has $15$ partitions) has at least one block of size $b \ge 2$ and contributes at most $(2\pi)^p M \cdot 20^p \gamma M^{-c p \ell_a} \le 20^4 \gamma (4\pi)^p M^{1 - c p \ell_a}$. Since $15 \cdot 20^4 \gamma < 1/100$ (check `S5.3`), we have $|D^p v(q_a)| \le V_p M^{1 - c p \ell_a}$ with $V_p := \frac{101}{100} (4\pi)^p$.

For every integer $q \ge 1$, we have

$$
D^q G = \sum_{s=1}^q \sum_{\substack{p_1 + \dots + p_s = q \\ p_1, \dots, p_s \ge 1}} (-1)^s \frac{q!}{p_1! \cdots p_s!}\, G J^{(p_1)} G \cdots J^{(p_s)} G.
$$

Indeed, for $q = 1$, differentiating $G J = I$ gives $D G = -G J^{(1)} G$; inductively, differentiating a summand either replaces one of the $s + 1$ factors $G$ by $-G J^{(1)} G$ or increments one $p_i$, so the coefficient of $(-1)^s G J^{(r_1)} G \cdots J^{(r_s)} G$ for a composition $(r_1, \dots, r_s)$ of $q + 1$ is $\sum_{i=1}^s \frac{q!\, r_i}{r_1! \cdots r_s!} = \frac{(q + 1)!}{r_1! \cdots r_s!}$ (also checked symbolically at $q = 4$ for a $2 \times 2$ Jacobi matrix in `S5.7`).

Take $q = 4$ and extract the $(1, 1)$ entry. Since each $J^{(p_i)}$ is diagonal with entries $D^{p_i} v(q_a)$, expanding over site tuples $(a_1, \dots, a_s) \in \{1, \dots, j - 1\}^s$ and writing $\ell_i = j - a_i \ge 1$ bounds $L_j^2 |G_{1, a_1} J^{(p_1)}_{a_1 a_1} G_{a_1, a_2} \cdots J^{(p_s)}_{a_s a_s} G_{a_s, 1}|$ by $2 \cdot 2 \cdot 4^{s-1} (\prod_{i=1}^s V_{p_i}) M^H = 4^s (\prod_{i=1}^s V_{p_i}) M^H$, where (counting $-1 - 1 - (s - 1) + s = -1$)

$$
H = -1 + \ell_1 + \ell_s + \sum_{i=1}^{s-1} \big(\min(\ell_i, \ell_{i+1}) - c \max(\ell_i, \ell_{i+1})\big) - c \sum_{i=1}^s p_i \ell_i.
$$

Put $m_* = \min_{1 \le i \le s} \ell_i \ge 1$ and $d_i = \ell_i - m_* \ge 0$, and choose $i_*$ with $d_{i_*} = 0$. Since $\min(\ell_i, \ell_{i+1}) - c \max(\ell_i, \ell_{i+1}) = -|d_i - d_{i+1}| + (1 - c)(m_* + \max(d_i, d_{i+1}))$, we have $\sum_{i=1}^{s-1} |d_i - d_{i+1}| \ge (d_1 - d_{i_*}) + (d_s - d_{i_*}) = d_1 + d_s$ (including when $s = 1$), $s - 1 \le 3$, $\sum_{i=1}^{s-1} \max(d_i, d_{i+1}) \le \sum_{i=1}^{s-1} (d_i + d_{i+1}) \le 2 \sum_{i=1}^s d_i$, and $\sum_{i=1}^s p_i \ell_i = 4 m_* + \sum_{i=1}^s p_i d_i \ge 4 m_* + \sum_{i=1}^s d_i$. Therefore

$$
H \le -1 + \big(2 + 3(1 - c) - 4c\big) m_* + \big(2(1 - c) - c\big) \sum_{i=1}^s d_i = -1 - \frac{33}{20} m_* - \frac{17}{20} \sum_{i=1}^s d_i,
$$

as $7c - 5 = 33/20$ and $3c - 2 = 17/20$ (check `S5.3`). Because $(\ell_1, \dots, \ell_s) \mapsto (m_*, d_1, \dots, d_s) \in \mathbb{N} \times \mathbb{Z}_{\ge 0}^s$ is injective, summing $M^H$ over all $(a_1, \dots, a_s)$ yields at most $M^{-53/20} (1 - M^{-33/20})^{-1} (1 - M^{-17/20})^{-4}$. Also $\prod_{i=1}^s V_{p_i} \le (101/100)^4 (4\pi)^4$, and summing $\frac{4!\, 4^s}{p_1! \cdots p_s!}$ over all compositions of $4$ gives $8676$ (check `S5.3`). Since

$$
\left(\frac{101}{100}\right)^4 (4\pi)^4 \cdot 8676 \cdot \frac{1}{(1 - M_0^{-33/20})(1 - M_0^{-17/20})^4} < 10^9
$$

(check `S5.3`), and the geometric factor decreases in $M$, (33) follows. $\square$

**Definition 5.7.** A *local test* is a tuple $(\iota, q_\iota, \theta_*, j_+, j_-)$ with $\iota \in \{0, -1\}$, $q_\iota, \theta_* \in \mathbb{R}$, and $j_+, j_- \ge 2$ such that $(j_+, j_-)$ is matched at $\theta_*$ for some normalized solution. Put $L_\pm = |t_{j_\pm}^\pm(\theta_*)|$ and $L = \max(L_+, L_-)$. Label the two outward paths as $i = 1, 2$ with selected indices $j_1, j_2$ so that $L_{j_1} = L$ (taking path $1$ to be $+$ if $L_+ = L_-$). For $h \in [-1, 1]$, set $\theta = \theta_* + h / L$, and define on path $i \in \{1, 2\}$:

$$
Q_i(h) = q_{j_i}^{(i)}(\theta), \qquad E_i(h) = \frac{t_{j_i - 1}^{(i)}(\theta)}{t_{j_i}^{(i)}(\theta)}, \qquad \sigma_i(h) = \frac{2 - E_i(h)}{K},
$$

together with $\omega_i = Q_i(0)$, $b_i = Q_i'(0)$, $d_i = Q_i''(0)$, $a_i(h) = \omega_i + b_i h$, $y_i(h) = \cos(2\pi a_i(h))$, the slope ratio $r = |b_2|$, and (wherever the denominator is nonzero)

$$
U_i(h) = \left(\frac{Q_i'(h)}{|b_i|}\right)^2 \big(\cos(2\pi Q_i(h)) + \sigma_i(h)\big), \qquad \Phi_i(h) = \frac{1}{b_i^2 U_i(h)} = \frac{1}{Q_i'(h)^2 \big(\cos(2\pi Q_i(h)) + \sigma_i(h)\big)}.
$$

Define $\Lambda(h) = K L^2 \big(v(q_\iota) - R_{j_1}^{(1)}(\theta) - R_{j_2}^{(2)}(\theta)\big)$ and its cubic Taylor polynomial $P(h) = \sum_{p=0}^3 \frac{\Lambda^{(p)}(0)}{p!} h^p$. The *successful set* $\mathcal{S} \subset [-1, 1]$ consists of all $h \in [-1, 1]$ such that at $\theta = \theta_* + h / L$ there exists a normalized solution for which both $j_+$ and $j_-$ are hyperbolic times on their respective paths.

**Lemma 5.8 (Rescaled phase bounds and cubic relation).** *Assume $M \ge M_0$ and consider any local test. Then $|b_1| = 1$, $r = |b_2| \in [M^{-\rho_{\mathrm{match}}}, 1]$, and $\Lambda$ is $C^\infty$ on an open neighborhood of $[-1, 1]$. For $i \in \{1, 2\}$ and all $h \in [-1, 1]$:*

1. *$|Q_i^{(p)}(h)| \le 20^p |b_i|^p M^{1 - p c_{\mathrm{hyp}}}$ for $2 \le p \le 5$; $|d_i| \le 400 |b_i|^2 \gamma$; $|Q_i'(h)/|b_i| - \operatorname{sgn}(b_i)| \le 400 \gamma$ (so $\frac{1}{2}|b_i| \le |Q_i'(h)| \le \frac{3}{2}|b_i|$); and $|Q_i(h) - a_i(h)| \le 200 \gamma$.*
2. *Writing $\mathcal{R}_i(h) = Q_i(h) - \omega_i - b_i h - \frac{1}{2} d_i h^2$, one has $|\mathcal{R}_i(h)| \le \frac{8000}{6} M^{1 - 3 c_{\mathrm{hyp}}}$ and $|\mathcal{R}_i'(h)| \le 4000 M^{1 - 3 c_{\mathrm{hyp}}}$.*
3. *$|\sigma_i(h) - 2 K^{-1}| \le 4 K^{-1} M^{-c_{\mathrm{hyp}}}$, $|\sigma_i(h)| \le 3 K^{-1} \le 4 M^{-1}$, and $|\sigma_i^{(p)}(h)| \le 2 |b_i|^p M^{-1 - c_{\mathrm{hyp}}}$ for $1 \le p \le 4$.*
4. *$|U_i(h) - y_i(h)| \le 10^4 \gamma$ and $|U_i(h)| \le 2$.*
5. *For every $h \in \mathcal{S}$, both $U_1(h)$ and $U_2(h)$ are nonzero, and*

$$
P(h) = \Phi_1(h) + \Phi_2(h) + \varepsilon(h), \qquad |\varepsilon(h)| \le 10^8 M^{-33/20} + 16 r^{-2} M^{1 - 3 c_1}. \tag{34}
$$

*Proof.* On path $i$, the rescaled variable of Lemma 5.5 is $\xi_i = L_{j_i}(\theta - \theta_*) = (L_{j_i} / L) h$, with $|\xi_i| \le 1$ for $h \in [-1, 1]$. Since $|D_i q_{j_i}^{(i)}(0)| = 1$, we have $|b_i| = L_{j_i} / L$ and $\partial_h = |b_i| D_i$. Thus $|b_1| = 1$, and by Lemma 5.4(1) and the matching condition at $\theta_*$, $r = L_{j_2} / L = M^{-|\tau_{j_+}^+(\theta_*) - \tau_{j_-}^-(\theta_*)|} \in [M^{-\rho_{\mathrm{match}}}, 1]$. Smoothness of $\Lambda$ follows from Lemma 5.6.

(1) Lemma 5.5(2) at $l = j_i$ ($\rho_{j_i} = 1$) gives $|Q_i^{(p)}(h)| = |b_i|^p |D_i^p q_{j_i}^{(i)}(\xi_i)| \le 20^p |b_i|^p M^{1 - p c_{\mathrm{hyp}}}$. Setting $p = 2$ gives $|Q_i''| \le 400 |b_i|^2 \gamma$, hence $|d_i| \le 400 |b_i|^2 \gamma$, $|Q_i'(h) - b_i| \le 400 |b_i|^2 \gamma \le 400 |b_i| \gamma$ (with $400 \gamma < 1/2$), and $|Q_i(h) - a_i(h)| \le \frac{1}{2} \cdot 400 |b_i|^2 \gamma \le 200 \gamma$.

(2) Since $|Q_i'''| \le 20^3 |b_i|^3 M^{1 - 3 c_{\mathrm{hyp}}} \le 8000 M^{1 - 3 c_{\mathrm{hyp}}}$, Taylor's theorem at $0$ gives $|\mathcal{R}_i(h)| \le \frac{|h|^3}{6} \cdot 8000 M^{1 - 3 c_{\mathrm{hyp}}}$ and $|\mathcal{R}_i'(h)| \le \frac{h^2}{2} \cdot 8000 M^{1 - 3 c_{\mathrm{hyp}}} \le 4000 M^{1 - 3 c_{\mathrm{hyp}}}$.

(3) By Lemma 5.5(4), $|E_i| \le 4 M^{-c_{\mathrm{hyp}}} < 1$ and $|E_i^{(p)}| \le |b_i|^p M^{-c_{\mathrm{hyp}}}$ ($1 \le p \le 4$). Since $3/K < 4/M$ and $1/K < 2/M$ (check `S5.2`), we obtain $|\sigma_i - 2/K| = |E_i|/K \le 4 K^{-1} M^{-c_{\mathrm{hyp}}}$, $|\sigma_i| \le 3/K \le 4/M$, and $|\sigma_i^{(p)}| = |E_i^{(p)}|/K \le 2 |b_i|^p M^{-1 - c_{\mathrm{hyp}}}$.

(4) From (1), $|(Q_i'/|b_i|)^2 - 1| \le 400\gamma(2 + 400\gamma) < 900\gamma$ (check `S5.9`), and $|\cos(2\pi Q_i) - \cos(2\pi a_i)| \le 2\pi |Q_i - a_i| \le 400\pi \gamma$. Since $M^{-1} \le M^{-9/10} = \gamma$,

$$
|U_i(h) - y_i(h)| \le 900\gamma \left(1 + \frac{4}{M_0}\right) + 400\pi \gamma + 4\gamma < 10^4 \gamma
$$

(check `S5.9`). Since $10^4 \gamma < \zeta_{\mathrm{sl}} / 2 < 1$ (check `S5.9`) and $|y_i| \le 1$, we also have $|U_i(h)| \le 2$.

(5) Let $h \in \mathcal{S}$ and $\theta = \theta_* + h / L$, with a normalized solution $u$ for which both $j_1$ and $j_2$ are hyperbolic times. By Lemma 5.4(3), on each path $i$, $v(Q_i(h)) - E_i(h) = K(\cos(2\pi Q_i(h)) + \sigma_i(h)) \ne 0$, and since $|t_{j_i}^{(i)}(\theta)| = L |Q_i'(h)| \ge \frac{1}{2} L |b_i| > 0$, we have $U_i(h) \ne 0$ and

$$
u_1^{(i)} = R_{j_i}^{(i)}(\theta) + \frac{1}{K L^2}\, \Phi_i(h) + \varepsilon_{j_i}, \qquad K L^2 |\varepsilon_{j_i}| \le \frac{2 K L^2 M^{-3 c_1}}{L^2 Q_i'(h)^2} \le 8 |b_i|^{-2} M^{1 - 3 c_1}.
$$

Adding over $i = 1, 2$ and using $u_1^{(1)} + u_1^{(2)} = v(q_\iota)$ (Lemma 5.2(1)) gives $\Lambda(h) = \Phi_1(h) + \Phi_2(h) + K L^2 (\varepsilon_{j_1} + \varepsilon_{j_2})$, with $K L^2 |\varepsilon_{j_1} + \varepsilon_{j_2}| \le 8(1 + r^{-2}) M^{1 - 3 c_1} \le 16 r^{-2} M^{1 - 3 c_1}$. By Lemma 5.6 and $L_{j_i} = |b_i| L$,

$$
K L^2 \big|\partial_h^4 R_{j_i}^{(i)}(\theta)\big| = K L^2 |b_i|^4 \big|D_i^4 R_{j_i}^{(i)}(\xi_i)\big| \le K |b_i|^2 \cdot 10^9 M^{-53/20} \le 10^9 M^{-33/20}.
$$

Hence $\sup_{[-1, 1]} |\Lambda^{(4)}| \le 2 \cdot 10^9 M^{-33/20}$, so Taylor's theorem gives $|P(h) - \Lambda(h)| \le \frac{2 \cdot 10^9}{24} M^{-33/20} = \frac{10^9}{12} M^{-33/20} < 10^8 M^{-33/20}$ (check `S5.3`). Setting $\varepsilon(h) = (P(h) - \Lambda(h)) + K L^2(\varepsilon_{j_1} + \varepsilon_{j_2})$ gives (34). $\square$

### 5.3. One-dimensional sublevel and ODE–Rolle–Lagrange bounds

**Lemma 5.9 (Elementary sublevel and interpolation bounds).**

1. *(Pole strips.) Let $\omega \in \mathbb{R}$, $0 < |b| \le 1$, and $0 < \zeta < 1$, and put $a(h) = \omega + b h$. Then $\{h \in [-1, 1] : |\cos(2\pi a(h))| \le \zeta\}$ is a union of at most $5$ pairwise disjoint closed intervals of total length at most $\frac{5\zeta}{2|b|}$.*
2. *(Quantile Lagrange interpolation and cubic coefficients.) Let $I = [u_-, u_+]$ be a compact interval of length $h_0 > 0$, let $E \subset I$ be compact with $\delta_E := |E| > 0$, and let $d \ge 1$ be an integer. Then there exist points $x_0 < x_1 < \dots < x_d$ in $E$ with $x_j - x_i \ge (j - i) \delta_E / d$ for all $0 \le i < j \le d$. For any real polynomial $Q$ of degree at most $d$, any $0 \le \nu \le d$, and any $x \in I$ with $R \ge \max_{0 \le i \le d} |x - x_i|$,*

$$
|Q^{(\nu)}(x)| \le \left(\frac{2 d h_0}{\delta_E}\right)^d \frac{(R / h_0)^{d - \nu}}{(d - \nu)!}\, h_0^{-\nu} \max_{0 \le j \le d} |Q(x_j)|. \tag{35}
$$

   *In particular, when $I = [-1, 1]$, $\sup_{[-1, 1]} |Q| \le (11 / |E|)^d \sup_E |Q|$. Moreover, every cubic $P(h) = a_0 + a_1 h + a_2 h^2 + a_3 h^3$ satisfies $\|P\|_{\mathrm{coeff}} := \max_{0 \le j \le 3} |a_j| \le 4 \sup_{[-1, 1]} |P| \le 24 \sup_{[-1, 1]} |P|$.*
3. *(Derivative sublevel bound.) Given an integer $p \ge 1$, an interval $I \subset \mathbb{R}$, and constants $\lambda, \varepsilon > 0$, suppose $G \in C^p(I)$ obeys $|G^{(p)}(x)| \ge \lambda$ everywhere on $I$. Then $\{x \in I : |G(x)| \le \varepsilon\}$ is a union of at most $p$ pairwise disjoint intervals of total length at most $(2^{p+1} - 2)(\varepsilon / \lambda)^{1/p}$.*

*Proof.* (1) Put $\alpha = \frac{1}{2\pi} \arcsin \zeta \in (0, 1/4)$ and $c_\ell = \frac{1}{4} + \frac{\ell}{2}$ ($\ell \in \mathbb{Z}$). By Lemma 2.8(1), $\zeta = |\cos(2\pi(\frac{1}{4} + \alpha))| \ge 4\alpha$, so $\alpha \le \zeta / 4$. Then $\{u \in \mathbb{R} : |\cos(2\pi u)| \le \zeta\} = \bigcup_{\ell \in \mathbb{Z}} [c_\ell - \alpha, c_\ell + \alpha]$, a union of pairwise disjoint closed intervals (since $2\alpha < 1/2$). The image $a([-1, 1]) = [u_-, u_+]$ has length $2|b| \le 2$. If $[c_\ell - \alpha, c_\ell + \alpha]$ meets $[u_-, u_+]$, then $c_\ell \in [u_- - \alpha, u_+ + \alpha]$, an interval of length $2|b| + 2\alpha < 5/2$. Hence any two such integers $\ell_1 \le \ell_2$ obey $(\ell_2 - \ell_1)/2 < 5/2$, so $\ell_2 - \ell_1 \le 4$; at most $5$ intervals meet $[u_-, u_+]$. Pulling back by $a$ gives at most $5$ pairwise disjoint closed intervals in $[-1, 1]$, each of length at most $2\alpha / |b| \le \zeta / (2|b|)$.

(2) Define $\Phi(x) = |E \cap [u_-, x]|$, which is continuous and nondecreasing with $\Phi(u_-) = 0$ and $\Phi(u_+) = \delta_E > 0$. Set $x_0 = \sup\{x \in I : \Phi(x) = 0\}$ and $x_j = \inf\{x \in I : \Phi(x) \ge j \delta_E / d\}$ for $1 \le j \le d$. By continuity, $\Phi(x_j) = j \delta_E / d$ for all $0 \le j \le d$. For $x_0$ (which satisfies $x_0 < u_+$), every $x \in (x_0, u_+]$ has $|E \cap (x_0, x]| = \Phi(x) > 0$, so $x_0 \in \overline{E} = E$. For $j \ge 1$ (so $x_j > u_-$), every $x \in [u_-, x_j)$ has $|E \cap (x, x_j]| = \Phi(x_j) - \Phi(x) > 0$, so $x_j \in \overline{E} = E$. For $0 \le i < j \le d$, $x_j - x_i \ge |E \cap [x_i, x_j]| = \Phi(x_j) - \Phi(x_i) = (j - i) \Delta$, where $\Delta = \delta_E / d$.

By Lagrange interpolation, $Q(x) = \sum_{j=0}^d Q(x_j) \ell_j(x)$ with $\ell_j(x) = \prod_{i \ne j} (x - x_i) / \prod_{i \ne j} (x_j - x_i)$. We have $\prod_{i \ne j} |x_j - x_i| \ge j! (d - j)! \Delta^d = d! \Delta^d / \binom{d}{j}$. By the product rule, $\frac{d^\nu}{dx^\nu} \prod_{i \ne j} (x - x_i)$ is a sum of $\nu! \binom{d}{\nu} = d! / (d - \nu)!$ products of $d - \nu$ distinct factors $(x - x_i)$, so its magnitude is at most $R^{d - \nu} d! / (d - \nu)!$. Therefore $|\ell_j^{(\nu)}(x)| \le \binom{d}{j} R^{d - \nu} / ((d - \nu)! \Delta^d)$. Summing over $j = 0, \dots, d$ via $\sum_{j=0}^d \binom{d}{j} = 2^d$ and substituting $\Delta = \delta_E / d$ yields (35). For $I = [-1, 1]$ ($h_0 = R = 2$) and $\nu = 0$, using $d! \ge (d/e)^d$ (from $e^d \ge d^d / d!$) and $4e < 11$ (check `S5.5`) gives $\sup_{[-1, 1]} |Q| \le (4e / |E|)^d \sup_E |Q| \le (11 / |E|)^d \sup_E |Q|$. For a cubic $P$ with $M_P = \sup_{[-1, 1]} |P|$, the exact identities (check `S5.5`)

$$
a_0 = P(0), \quad a_2 = \frac{P(1) + P(-1)}{2} - P(0), \quad a_1 = \frac{4}{3}\big(P(\tfrac{1}{2}) - P(-\tfrac{1}{2})\big) - \frac{P(1) - P(-1)}{6},
$$

and $a_3 = \frac{4}{3}\big(\frac{1}{2}(P(1) - P(-1)) - (P(\frac{1}{2}) - P(-\frac{1}{2}))\big)$ give $|a_0| \le M_P$, $|a_2| \le 2 M_P$, $|a_1| \le 3 M_P$, and $|a_3| \le 4 M_P$.

(3) If $I$ contains at most one point, the claim is trivial; assume $I$ is nondegenerate. First note the component count: if $G'$ had $p$ distinct zeros in $I$, then $p - 1$ applications of Rolle's theorem would yield a zero of $G^{(p)}$ in $I$, impossible. Thus $G'$ has $q \le p - 1$ distinct zeros $z_1 < \dots < z_q$ in $I$. Cutting $I$ at $z_1, \dots, z_q$ covers $I$ by at most $p$ subintervals on each of which $G$ is monotone (since $G'$ has constant sign on the interior and $G$ is continuous). Hence $S := \{x \in I : |G(x)| \le \varepsilon\}$ meets each subinterval in a single (possibly empty) interval, so $S$ has at most $p$ connected components, each an interval (pairwise disjoint).

For the measure bound, induct on $p$. When $p = 1$, $S$ is a single interval; if $x, y \in S$, the mean value theorem gives $\lambda |x - y| \le |G(x) - G(y)| \le 2\varepsilon$, so $|S| \le 2\varepsilon / \lambda = (2^2 - 2)(\varepsilon / \lambda)$. For $p \ge 2$, put $\alpha = (\varepsilon / \lambda)^{1/p}$ and $\varepsilon_1 = \lambda \alpha^{p-1} = \varepsilon / \alpha$. By the induction hypothesis applied to $G'$, $S_1 := \{x \in I : |G'(x)| \le \varepsilon_1\}$ is a union of at most $p - 1$ pairwise disjoint intervals with $|S_1| \le (2^p - 2) \alpha$. Removing $q$ intervals from an interval leaves at most $q + 1$ pairwise disjoint intervals (by induction on $q$), so $I \setminus S_1$ has at most $p$ interval components $J$. On each $J$, $|G'| > \varepsilon_1$, so the $p = 1$ case gives $|S \cap J| \le 2\varepsilon / \varepsilon_1 = 2\alpha$. Since $2p \le 2^p$ for all $p \ge 2$, $|S| \le |S_1| + 2p \alpha \le (2^{p+1} - 2) \alpha$. $\square$

**Lemma 5.10 (ODE–Rolle–Lagrange sublevel bound).** *Let $r \ge 1$ be an integer, put $d_* = 2r$, and let $\omega_1, \dots, \omega_r \in \mathbb{R}$ satisfy $|\omega_j| \le W_j$ ($1 \le j \le r$) for a fixed tuple $W = (W_1, \dots, W_r) \in [0, \infty)^r$. For $0 \le j \le r$, let $e_a^{(j)}$ ($0 \le a \le j$) denote the $a$-th elementary symmetric polynomial in $W_1^2, \dots, W_j^2$ (with $e_0^{(j)} = 1$), and write $e_a = e_a^{(r)}$. Given $N_{\mathrm{sub}} \in \mathbb{N}$ and $\eta_E \in (0, 2]$, put $h_0 = 2 / N_{\mathrm{sub}}$, $A = \big(\frac{4(d_* - 1)}{\eta_E}\big)^{d_* - 1}$, and*

$$
\rho(W) = \sum_{j=1}^r e_j \frac{h_0^{2j}}{(2j)!}.
$$

*Assume $\rho(W) < 1$. Define, for $0 \le \nu < d_*$,*

$$
q_\nu = \frac{A\, h_0^{-\nu}}{(d_* - 1 - \nu)!}, \qquad M_* = \frac{1}{1 - \rho(W)} \sum_{j=1}^r e_j q_{d_* - 2j}, \qquad f_\nu = q_\nu\, 2^{-(d_* - 1 - \nu)} + \frac{(h_0 / 2)^{d_* - \nu}}{(d_* - \nu)!}\, M_*,
$$

*and, for $0 \le j < r$, put $g_{j, 0} = \sum_{a=0}^j e_a^{(j)} f_{2j - 2a}$, $g_{j, 1} = \sum_{a=0}^j e_a^{(j)} f_{2j - 2a + 1}$, and*

$$
C_{\mathrm{ode}}(W) = \sum_{j=0}^{r-1} \left(g_{j, 0} \frac{2^{2j}}{(2j)!} + g_{j, 1} \frac{2^{2j + 1}}{(2j + 1)!}\right). \tag{36}
$$

*Let $F \in C^\infty([-1, 1])$ be real-valued and satisfy $\mathcal{L}(D) F = 0$ on $[-1, 1]$, where $D = d/dx$ and $\mathcal{L}(D) = \prod_{j=1}^r (D^2 + \omega_j^2)$. Then for every $s \ge 0$ with $s\, C_{\mathrm{ode}}(W) < \sup_{[-1, 1]} |F|$, the set $E = \{x \in [-1, 1] : |F(x)| \le s\}$ is a union of at most $N_{\mathrm{sub}}(d_* - 1) + 1$ closed intervals of total length strictly less than $\eta_E$.*

*In particular, with $N_{\mathrm{sub}} = 50$ and $\eta_E = 2/25$:*

- *for $W_{\mathrm{opp}} = (0, 0, 2\pi, 2\pi, 2\pi, 4\pi, 4\pi, 4\pi, 4\pi)$ ($r = 9$, $d_* = 18$), $\rho(W_{\mathrm{opp}}) < 3/4$, $C_{\mathrm{ode}}(W_{\mathrm{opp}}) < C_{\mathrm{opp}} = 10^{65}$, and $N_{\mathrm{sub}}(d_* - 1) + 1 = 851$;*
- *for $W_{\mathrm{gen}} = (4\pi, 4\pi, 4\pi, 4\pi, 2\pi, 2\pi, 2\pi, 2\pi, 2\pi, 2\pi)$ ($r = 10$, $d_* = 20$), $\rho(W_{\mathrm{gen}}) < 3/4$, $C_{\mathrm{ode}}(W_{\mathrm{gen}}) < C_{\mathrm{gen}} = 10^{73}$, and $N_{\mathrm{sub}}(d_* - 1) + 1 = 951$.*

*Proof.* Write $\tilde e_a^{(j)}$ and $\tilde e_a = \tilde e_a^{(r)}$ for the elementary symmetric polynomials in $\omega_1^2, \dots, \omega_j^2$ and $\omega_1^2, \dots, \omega_r^2$; since $0 \le \omega_j^2 \le W_j^2$, we have $0 \le \tilde e_a^{(j)} \le e_a^{(j)}$ and $\mathcal{L}(D) = D^{d_*} + \sum_{j=1}^r \tilde e_j D^{d_* - 2j}$.

*Step 1 (Rolle remainder).* Suppose $I \subset \mathbb{R}$ is a compact interval of length $h_0$ and $R \in C^{d_*}(I)$ has at least $d_*$ distinct zeros in $I$. By repeated application of Rolle's theorem, for each $0 \le \nu < d_*$, $R^{(\nu)}$ has at least $d_* - \nu$ distinct zeros $z_1 < \dots < z_{d_* - \nu}$ in $I$. For any $x \in I \setminus \{z_1, \dots, z_{d_* - \nu}\}$, the function

$$
\psi(t) = R^{(\nu)}(t) - R^{(\nu)}(x) \prod_{i=1}^{d_* - \nu} \frac{t - z_i}{x - z_i}
$$

has $d_* - \nu + 1$ distinct zeros in $I$, so $d_* - \nu$ applications of Rolle's theorem give $\xi \in I$ with $\psi^{(d_* - \nu)}(\xi) = 0$, i.e. $R^{(\nu)}(x) = \frac{R^{(d_*)}(\xi)}{(d_* - \nu)!} \prod_{i=1}^{d_* - \nu} (x - z_i)$ (also trivially valid if $x \in \{z_1, \dots, z_{d_* - \nu}\}$). Hence, for all $0 \le \nu < d_*$,

$$
\sup_{x \in I} |R^{(\nu)}(x)| \le \frac{h_0^{d_* - \nu}}{(d_* - \nu)!} \sup_I |R^{(d_*)}|, \qquad |R^{(\nu)}(x_{\mathrm{mid}})| \le \frac{(h_0 / 2)^{d_* - \nu}}{(d_* - \nu)!} \sup_I |R^{(d_*)}|, \tag{37}
$$

where $x_{\mathrm{mid}}$ is the midpoint of $I$.

*Step 2 (Propagation from a point).* Let $\mathcal{G} \in C^\infty([-1, 1])$ satisfy $\mathcal{L}(D) \mathcal{G} = 0$, and fix $x_0 \in [-1, 1]$. Put $\mathcal{G}_0 = \mathcal{G}$ and $\mathcal{G}_j = (D^2 + \omega_j^2) \mathcal{G}_{j-1}$ for $1 \le j \le r$, so $\mathcal{G}_r \equiv 0$ and $\mathcal{G}_j = \sum_{a=0}^j \tilde e_a^{(j)} \mathcal{G}^{(2j - 2a)}$. For $\omega \in \mathbb{R}$, set $S_\omega(u) = \omega^{-1} \sin(\omega u)$ if $\omega \ne 0$ and $S_0(u) = u$; then $S_\omega(0) = 0$, $S_\omega'(u) = \cos(\omega u)$, and $|S_\omega(u)| \le |u|$ for all $u \in \mathbb{R}$. For any $\varphi \in C^2([-1, 1])$ and $x, \tau \in [-1, 1]$,

$$
\frac{d}{d\tau}\big[S_\omega(x - \tau) \varphi'(\tau) + \cos(\omega(x - \tau)) \varphi(\tau)\big] = S_\omega(x - \tau)\big(\varphi''(\tau) + \omega^2 \varphi(\tau)\big).
$$

Integrating from $\tau = x_0$ to $\tau = x$ (for either sign of $x - x_0$) and substituting $\tau = x_0 + \sigma u$ with $t = |x - x_0|$ and $\sigma \in \{-1, 1\}$ ($x = x_0 + \sigma t$) gives

$$
|\varphi(x)| \le |\varphi(x_0)| + |\varphi'(x_0)|\, t + \int_0^t (t - u)\, \big|(\varphi'' + \omega^2 \varphi)(x_0 + \sigma u)\big|\, du.
$$

Using $\int_0^t (t - u) \frac{u^n}{n!}\, du = \frac{t^{n+2}}{(n + 2)!}$ ($n \ge 0$), downward induction on $q = r, r - 1, \dots, 0$ gives, for every $x \in [-1, 1]$ with $t = |x - x_0|$,

$$
|\mathcal{G}_q(x)| \le \sum_{j=q}^{r-1} \left(|\mathcal{G}_j(x_0)| \frac{t^{2(j - q)}}{(2(j - q))!} + |\mathcal{G}_j'(x_0)| \frac{t^{2(j - q) + 1}}{(2(j - q) + 1)!}\right). \tag{38}
$$

*Step 3 (Interval count).* Partition $[-1, 1]$ into $N_{\mathrm{sub}}$ closed subintervals $I_1, \dots, I_{N_{\mathrm{sub}}}$ of length $h_0 = 2 / N_{\mathrm{sub}}$ with pairwise disjoint interiors. If $F$ is constant, then $E$ is $\emptyset$ or $[-1, 1]$ (at most $1$ closed interval). Suppose $F$ is nonconstant, so $F' \not\equiv 0$. Since $\mathcal{L}(D)(F') = (\mathcal{L}(D) F)' = 0$, if $F'$ had $d_*$ distinct zeros in some $I_\mu$, then (37) applied to $R = F'$ would yield

$$
\sup_{I_\mu} |(F')^{(d_*)}| \le \sum_{j=1}^r \tilde e_j \sup_{I_\mu} |(F')^{(d_* - 2j)}| \le \rho(W) \sup_{I_\mu} |(F')^{(d_*)}|.
$$

Since $\rho(W) < 1$, this forces $(F')^{(d_*)} \equiv 0$ on $I_\mu$, hence $(F')^{(\nu)}(x_{\mathrm{mid}}) = 0$ for all $0 \le \nu < d_*$ by (37), and hence $F' \equiv 0$ on $[-1, 1]$ by (38) applied to $\mathcal{G} = F'$ at $q = 0$, a contradiction. Therefore $F'$ has at most $d_* - 1$ distinct zeros in each $I_\mu$, and at most $N_{\mathrm{sub}}(d_* - 1)$ distinct zeros in $[-1, 1]$. Cutting $[-1, 1]$ at these zeros produces at most $N_{\mathrm{sub}}(d_* - 1) + 1$ closed subintervals with pairwise disjoint interiors on each of which $F$ is monotone; intersecting $E$ with each gives at most $N_{\mathrm{sub}}(d_* - 1) + 1$ closed intervals whose lengths sum to $|E|$.

*Step 4 (Measure bound).* Suppose for contradiction that $|E| \ge \eta_E$. Since $\sum_{\mu=1}^{N_{\mathrm{sub}}} |E \cap I_\mu| = |E| \ge \eta_E$, some $I = I_\mu$ (with midpoint $x_0$) satisfies $\delta_I := |E \cap I| \ge \eta_E / N_{\mathrm{sub}} = (\eta_E / 2) h_0$, so $h_0 / \delta_I \le 2 / \eta_E$. Since $E \cap I$ is compact, Lemma 5.9(2) with $d = d_* - 1$ yields $d_*$ distinct points in $E \cap I$. Let $Q$ be the Lagrange interpolating polynomial of $F$ of degree at most $d_* - 1$ at those points, and put $R = F - Q$. Because $|F| \le s$ on $E$, (35) gives $\sup_I |Q^{(\nu)}| \le q_\nu s$ (taking radius parameter $h_0$ in (35)) and $|Q^{(\nu)}(x_0)| \le q_\nu 2^{-(d_* - 1 - \nu)} s$ (taking radius parameter $h_0 / 2$ in (35)) for all $0 \le \nu < d_*$. Since $R$ has $d_*$ distinct zeros in $I$ and $R^{(d_*)} = F^{(d_*)} = -\sum_{j=1}^r \tilde e_j (Q^{(d_* - 2j)} + R^{(d_* - 2j)})$, (37) gives

$$
\sup_I |F^{(d_*)}| \le s \sum_{j=1}^r e_j q_{d_* - 2j} + \rho(W) \sup_I |F^{(d_*)}|,
$$

so $\sup_I |F^{(d_*)}| \le M_* s$. By (37) again, $|F^{(\nu)}(x_0)| \le |Q^{(\nu)}(x_0)| + |R^{(\nu)}(x_0)| \le f_\nu s$ for $0 \le \nu < d_*$. Applying (38) to $\mathcal{G} = F$ at $q = 0$, with $|\mathcal{G}_j(x_0)| \le g_{j, 0} s$, $|\mathcal{G}_j'(x_0)| \le g_{j, 1} s$, and $t = |x - x_0| \le 2$, yields $\sup_{[-1, 1]} |F| \le s\, C_{\mathrm{ode}}(W)$, contradicting the hypothesis.

The two numerical specializations for $W_{\mathrm{opp}}$ and $W_{\mathrm{gen}}$ are certified in check `S5.6`. $\square$

Note also that for every $\omega, \varphi \in \mathbb{R}$, every integer $d \ge 1$, and every $0 \le j < d$, writing $(D^2 + \omega^2)^d = (D + \mathrm{i}\omega)^d (D - \mathrm{i}\omega)^d$ and $(D - \mathrm{i}\omega)^d (h^j e^{\mathrm{i}\omega h}) = e^{\mathrm{i}\omega h} D^d(h^j) = 0$ (and taking real and imaginary parts after multiplying by $e^{\mathrm{i}\varphi}$) gives $(D^2 + \omega^2)^d (h^j \cos(\omega h + \varphi)) = (D^2 + \omega^2)^d (h^j \sin(\omega h + \varphi)) = 0$, including when $\omega = 0$ (also verified symbolically in check `S5.7`).

### 5.4. The three covering regimes and exponential scarcity

**Lemma 5.11 (Slow-slope cover).** *Assume $M \ge M_0$ and consider a local test with $r \le r_* = 10^{-16}$. Then $\mathcal{S}$ can be covered by at most $N_{\mathrm{cov}}$ intervals whose lengths sum to at most $\eta_{\mathrm{cov}}$.*

*Proof.* Put $S(h) = U_2(h) = \bar Y(h)^2 C(h)$, where $\bar Y(h) = Q_2'(h) / r$ and $C(h) = \cos(2\pi Q_2(h)) + \sigma_2(h)$, so $\Phi_2(h) = (r^2 S(h))^{-1}$ whenever $S(h) \ne 0$, and $S$ is $C^\infty$ on an open neighborhood of $[-1, 1]$. By Lemma 5.8(1),(3), on $[-1, 1]$ we have $1 - 400\gamma \le |\bar Y| \le 1 + 400\gamma$, $|\bar Y^{(j)}| = r^{-1} |Q_2^{(j+1)}| \le 20^{j+1} r^j \gamma$ ($1 \le j \le 4$), $|Q_2^{(b)}| \le 20^b r^b \gamma$ ($2 \le b \le 4$), $|C| \le 1 + 4/M$, and $|\sigma_2^{(j)}| \le 2 r^j M^{-1 - c_{\mathrm{hyp}}}$ ($1 \le j \le 4$). Applying Lemma 2.8(2) to $\cos(2\pi Q_2)$ and the Leibniz rule to $\bar Y^2$ and $S = \bar Y^2 C$ (all upper bounds decreasing in $M$), check `S5.8` certifies that for all $h \in [-1, 1]$,

$$
|S(h)| \le 2, \quad |S'(h)| \le 7r, \quad |S''(h)| \le 45 r^2, \quad |S'''(h)| \le 300 r^3, \quad |S^{(4)}(h)| \le 2000 r^4.
$$

Whenever $|S(h)| \le 1/100$, we have $|\cos(2\pi Q_2(h))| \le \frac{1/100}{(1 - 400\gamma)^2} + \frac{4}{M} < \frac{11}{1000}$, so $|\sin(2\pi Q_2(h))| \ge \sqrt{1 - (11/1000)^2}$, and from $S' = -2\pi r \bar Y^3 \sin(2\pi Q_2) + \bar Y^2 \sigma_2' + (\bar Y^2)' C$ check `S5.8` certifies $|S'(h)| \ge 6r$. Moreover, wherever $S(h) \ne 0$, direct differentiation (check `S5.4`) gives

$$
(S^{-1})^{(4)} = \frac{24 (S')^4}{S^5} - \frac{36 (S')^2 S''}{S^4} + \frac{6 (S'')^2 + 8 S' S'''}{S^3} - \frac{S^{(4)}}{S^2}. \tag{39}
$$

Hence, whenever $0 < |S(h)| \le 1/100$, we may write $\Phi_2^{(4)}(h) = \frac{24 S'(h)^4}{r^2 S(h)^5} (1 + \delta_S(h))$ with

$$
|\delta_S(h)| \le \left(\frac{36 \cdot 45}{24 \cdot 6^2} + \frac{6 \cdot 45^2 + 8 \cdot 7 \cdot 300}{24 \cdot 6^4} + \frac{2000}{24 \cdot 6^4}\right) |S(h)| < 3 |S(h)|,
$$

using $|S|^2, |S|^3 \le |S|$ (check `S5.8`).

Put $Z_1 = \{h \in [-1, 1] : |y_1(h)| \le \zeta_{\mathrm{sl}}\}$. By Lemma 5.9(1) (since $|b_1| = 1$), $Z_1$ is a union of at most $5$ pairwise disjoint closed intervals of total length at most $\frac{5}{2} \zeta_{\mathrm{sl}}$. On $\{h \in [-1, 1] \setminus Z_1 : S(h) \ne 0\}$, define $\psi(h) = 1 / y_1(h)$ and $G(h) = \psi(h) + \Phi_2(h) - P(h)$. At every $h \in \mathcal{S} \setminus Z_1$, we have $S(h) \ne 0$, $|y_1(h)| > \zeta_{\mathrm{sl}}$, and $|U_1(h) - y_1(h)| \le 10^4 \gamma < \zeta_{\mathrm{sl}} / 2$ (Lemma 5.8(4) and check `S5.9`), so $|U_1(h)| \ge \zeta_{\mathrm{sl}} / 2$ and $|\Phi_1(h) - \psi(h)| = |U_1 - y_1| / (|U_1| |y_1|) \le 2 \cdot 10^4 \gamma \zeta_{\mathrm{sl}}^{-2}$. By (34) and $r \ge M^{-\rho_{\mathrm{match}}}$ (with $2 \rho_{\mathrm{match}} + 1 - 3 c_1 = -21/50$),

$$
|G(h)| \le |\varepsilon(h)| + |\Phi_1(h) - \psi(h)| \le 10^8 M^{-33/20} + 16 M^{-21/50} + \frac{2 \cdot 10^4 \gamma}{\zeta_{\mathrm{sl}}^2} =: \varepsilon_{\mathrm{sl}}.
$$

Since $\deg P \le 3$ and $b_1^4 = 1$, we have $G^{(4)}(h) = \psi^{(4)}(h) + \Phi_2^{(4)}(h)$ and $\psi^{(4)}(h) = g_0(y_1(h))$, where $g_0(y) = (2\pi)^4 y^{-5} (24 - 20 y^2 + y^4)$ (check `S5.4`). For $0 < |y| \le 1$, we have $5 \le (1 - y^2)(19 - y^2) + 5 = 24 - 20 y^2 + y^4 \le 24$ (check `S5.7`), so for $\zeta_{\mathrm{sl}} \le |y| \le 1$,

$$
7700 < 5 (2\pi)^4 \le |g_0(y)| \le 24 (2\pi)^4 \zeta_{\mathrm{sl}}^{-5} < B_{\mathrm{sl}}
$$

(check `S5.8`). Put $w = |S(0)|$. We construct a set $Z_2 \subset [-1, 1]$ consisting of at most $5$ closed intervals of total length at most $2/100$ such that $S \ne 0$ and $|G^{(4)}| \ge 1/5$ on $[-1, 1] \setminus (Z_1 \cup Z_2)$:

- *Case 1: $w \ge w_0$.* Take $Z_2 = \emptyset$. For all $h \in [-1, 1]$, $|S(h) - S(0)| \le 7r \le 7 r_* < w_0 / 2$, so $w_0 / 2 \le |S(h)| \le 2$. Using $|S|^{-q} \le 2^{5-q} |S|^{-5} \le 32 \cdot 2^{5-q} w_0^{-5}$ ($2 \le q \le 5$) in (39) gives $|\Phi_2^{(4)}(h)| \le 32(24 \cdot 7^4 + 36 \cdot 7^2 \cdot 45 \cdot 2 + (6 \cdot 45^2 + 8 \cdot 7 \cdot 300) \cdot 4 + 2000 \cdot 8) r_*^2 w_0^{-5} < 1000$ (check `S5.8`). Thus $|G^{(4)}| \ge 7700 - 1000 > 1/5$.
- *Case 2: $w < w_0$ and $r > d_0 w$.* For all $h \in [-1, 1]$, $|S(h)| \le w + 7r < w_0 + w_0 / 2 < 2 w_0 < 1/100$ (check `S5.8`), so $6r \le |S'(h)| \le 7r$ everywhere on $[-1, 1]$. Hence $S$ is strictly monotone and $Z_2 := \{h \in [-1, 1] : S(h) = 0\}$ is either empty or a single point (length $0$). Also $|S(h)| \le w + 7r < r / d_0 + 7r < 8r / d_0$ and $|\delta_S(h)| \le 3/100 < 1/2$, so for $h \notin Z_2$,

$$
|\Phi_2^{(4)}(h)| \ge \frac{12 (6r)^4}{r^2 (8r / d_0)^5} = \frac{12 \cdot 6^4}{8^5}\, \frac{d_0^5}{r^3} \ge \frac{12 \cdot 6^4}{8^5}\, \frac{d_0^5}{r_*^3} > 2 B_{\mathrm{sl}}
$$

  (check `S5.8`). Thus $|G^{(4)}| \ge 2 B_{\mathrm{sl}} - B_{\mathrm{sl}} = B_{\mathrm{sl}} > 1/5$ on $[-1, 1] \setminus (Z_1 \cup Z_2)$.
- *Case 3: $w < w_0$ and $r \le d_0 w$.* Then $w \ge r / d_0 > 0$. For all $h \in [-1, 1]$, $|S(h) - S(0)| \le 7r \le 7 d_0 w$, so $|S(h) / S(0) - 1| \le 7 d_0 < 1$ (hence $S$ never vanishes and preserves sign) and $|S(h)| \le (1 + 7 d_0) w < 2 w_0 < 1/100$. Thus $6r \le |S'| \le 7r$, and $|S'(h) - S'(0)| / |S'(0)| \le 45 r^2 / (6r) = \frac{15}{2} r < 8r \le 8 d_0 w < 8 d_0$. Put $C_0 = 24 S'(0)^4 / (r^2 S(0)^5) \ne 0$ and $q(h) = (S'(h)/S'(0))^4 / (S(h)/S(0))^5$. By check `S5.8`,

$$
1 - 70 d_0 < \frac{(1 - 8 d_0)^4}{(1 + 7 d_0)^5} \le q(h) \le \frac{(1 + 8 d_0)^4}{(1 - 7 d_0)^5} < 1 + 70 d_0.
$$

  Since $|\delta_S(h)| \le 3 |S(h)| \le 6 w_0$, we have $|\Phi_2^{(4)}(h) - C_0| = |C_0|\, |q(h) - 1 + q(h) \delta_S(h)| \le |C_0| (70 d_0 + 6(1 + 70 d_0) w_0) \le |C_0|(70 d_0 + 7 w_0) < \mu_{\mathrm{sl}} |C_0|$ (check `S5.8`). If $|C_0| < 1000$, take $Z_2 = \emptyset$; then $|\Phi_2^{(4)}| \le (1 + \mu_{\mathrm{sl}}) 1000 < 2000$ and $|G^{(4)}| \ge 7700 - 2000 > 1/5$.

  Suppose $|C_0| \ge 1000$, and let $Y_2 = \{y \in [-1, -\zeta_{\mathrm{sl}}] \cup [\zeta_{\mathrm{sl}}, 1] : |g_0(y) + C_0| \le 2 \mu_{\mathrm{sl}} |C_0|\}$. If $Y_2 = \emptyset$, take $Z_2 = \emptyset$. Otherwise, since $2 \mu_{\mathrm{sl}} < 1$ and $\operatorname{sgn}(g_0(y)) = \operatorname{sgn}(y)$, every $y \in Y_2$ has the sign of $-C_0$ and satisfies $|g_0(y)| \in [(1 - 2\mu_{\mathrm{sl}})|C_0|,\, (1 + 2\mu_{\mathrm{sl}})|C_0|]$. By check `S5.4`, $g_0'(y) = -(2\pi)^4 y^{-6}(120 - 60 y^2 + y^4) < 0$ and $120 - 60 y^2 + y^4 = 5(24 - 20 y^2 + y^4) + 4 y^2 (10 - y^2) \ge 5(24 - 20 y^2 + y^4)$ for $0 < |y| \le 1$, so $g_0$ is strictly decreasing on $(0, 1]$ and on $[-1, 0)$ with $|g_0'(y) / g_0(y)| \ge 5 / |y| \ge 5$. Hence $Y_2$ is a single closed interval $[y_-, y_+]$ contained in $[\zeta_{\mathrm{sl}}, 1]$ or in $[-1, -\zeta_{\mathrm{sl}}]$, of length

$$
d := y_+ - y_- \le \frac{1}{5} \log \frac{1 + 2\mu_{\mathrm{sl}}}{1 - 2\mu_{\mathrm{sl}}} < \mu_{\mathrm{sl}}
$$

  (check `S5.8`). Put $Z_2 = \{h \in [-1, 1] : y_1(h) \in [y_-, y_+]\}$. Since $a_1([-1, 1]) = [u_-, u_- + 2]$ is covered by the at most $5$ intervals $[\ell/2, (\ell + 1)/2]$ with $\lfloor 2 u_- \rfloor \le \ell \le \lceil 2 u_- \rceil + 3$, and $\cos(2\pi u)$ is strictly monotone on each, $Z_2$ is a union of at most $5$ closed intervals with pairwise disjoint interiors. By $1$-periodicity and evenness of $\cos(2\pi u)$ (and replacing $[y_-, y_+]$ by $[-y_+, -y_-]$ if $y_+ < 0$, so $0 \le y_- \le y_+ \le 1$),

$$
|Z_2| = \frac{2}{\pi} \int_{y_-}^{y_+} \frac{dy}{\sqrt{1 - y^2}} \le \frac{2}{\pi} \int_{y_-}^{y_+} \frac{dy}{\sqrt{1 - y}} = \frac{4}{\pi}\big(\sqrt{1 - y_-} - \sqrt{1 - y_+}\big) \le \frac{4}{\pi} \sqrt{d} \le \frac{4}{\pi} \sqrt{\mu_{\mathrm{sl}}} < \frac{2}{100}
$$

  (check `S5.8`, using $\sqrt{a + d} - \sqrt{a} \le \sqrt{d}$ for $a, d \ge 0$). On $[-1, 1] \setminus (Z_1 \cup Z_2)$, we have $|G^{(4)}(h)| \ge |g_0(y_1(h)) + C_0| - |\Phi_2^{(4)}(h) - C_0| \ge \mu_{\mathrm{sl}} |C_0| \ge 1000 \mu_{\mathrm{sl}} = 1/5$.

In all three cases, $Z_1 \cup Z_2$ is a union of at most $10$ closed intervals, so $[-1, 1] \setminus (Z_1 \cup Z_2)$ is a union of at most $11$ pairwise disjoint intervals, on each of which $G$ is $C^\infty$ and $|G^{(4)}| \ge 1/5$. Applying Lemma 5.9(3) with $p = 4$ ($2^5 - 2 = 30$) on each component covers $\mathcal{S} \setminus (Z_1 \cup Z_2)$ by at most $44$ intervals of total length at most $11 \cdot 30 (5 \varepsilon_{\mathrm{sl}})^{1/4}$. Together with $Z_1$ and $Z_2$, we obtain at most $10 + 44 = 54 \le N_{\mathrm{cov}}$ intervals of total length at most $\frac{5}{2} \zeta_{\mathrm{sl}} + \frac{2}{100} + 330 (5 \varepsilon_{\mathrm{sl}})^{1/4} < \eta_{\mathrm{cov}}$ (since $\varepsilon_{\mathrm{sl}}$ decreases in $M$; check `S5.8`). $\square$

**Lemma 5.12 (Opposite-cosine cover).** *Assume $M \ge M_0$ and consider a local test. Suppose there exist $\kappa \in \{-1, 1\}$ and $j \in \mathbb{Z}$ such that $\max(|\kappa \omega_2 - \omega_1 - j - \frac{1}{2}|,\, |\kappa b_2 - b_1|) \le \lambda_{\mathrm{opp}} = 10^{-83}$. Then $\mathcal{S}$ can be covered by at most $N_{\mathrm{cov}}$ intervals whose lengths sum to at most $\eta_{\mathrm{cov}}$.*

*Proof.* Put $\widetilde Q_2(h) = \kappa Q_2(h) - j - \frac{1}{2}$, so $\cos(2\pi Q_2) = -\cos(2\pi \widetilde Q_2)$ and $(\widetilde Q_2')^2 = (Q_2')^2$. Set $p_0 = \kappa \omega_2 - \omega_1 - j - \frac{1}{2}$, $p_1 = \kappa b_2 - b_1$, $p_2 = \frac{1}{2}(\kappa d_2 - d_1)$, $p(h) = p_0 + p_1 h + p_2 h^2$, and $\mathcal{E}(h) = \kappa \mathcal{R}_2(h) - \mathcal{R}_1(h)$, so $\widetilde Q_2 = Q_1 + p + \mathcal{E}$. Define $\ell = \max(|p_0|, |p_1|, |p_2|, K^{-1}) > 0$. By Lemma 5.8(1) and check `S5.10`, $|p_2| \le 400 \gamma < \lambda_{\mathrm{opp}}$ and $K^{-1} = (M - 4)^{-1} < \lambda_{\mathrm{opp}}$, so $M^{-1} < K^{-1} \le \ell \le \lambda_{\mathrm{opp}}$. Also $r = |\kappa b_2| \ge 1 - |p_1| \ge 1 - \lambda_{\mathrm{opp}} > 1/2$, so $r^{-2} < 4$. On $[-1, 1]$, we have $|p(h)| \le 3\ell$, $|p'(h)| = |p_1 + 2 p_2 h| \le 3\ell$, and by Lemma 5.8(2) and check `S5.10`, $\max(|\mathcal{E}(h)|, |\mathcal{E}'(h)|) \le 8000 M^{1 - 3 c_{\mathrm{hyp}}} \le 8000 M^{2 - 3 c_{\mathrm{hyp}}} \ell \le \ell$.

Write $a = a_1$ and $\zeta = \zeta_{\mathrm{opp}} = 1/200$, and put $Z = \{h \in [-1, 1] : |\cos(2\pi a(h))| \le \zeta\}$ (at most $5$ closed intervals of total length at most $\frac{5}{2}\zeta$ by Lemma 5.9(1)). Define $f(x, y) = y^{-2} / \cos(2\pi x)$ and $\mathcal{B}(x, y) = y^{-2} / \cos^2(2\pi x)$. Fix $h \in \mathcal{S} \setminus Z$, and consider the convex square $D_h = \{(x, y) \in \mathbb{R}^2 : |x - a(h)| \le \zeta / 100,\, |y - b_1| \le \zeta / 100\}$. By Lemma 5.8(1), $\max(|Q_1(h) - a(h)|, |Q_1'(h) - b_1|) \le 400 \gamma$, and since $400 \gamma + 4 \lambda_{\mathrm{opp}} < \zeta / 100$ (check `S5.10`), all four points $(a, b_1)$, $(Q_1, Q_1')$, $(Q_1 + p, Q_1' + p')$, and $(\widetilde Q_2, \widetilde Q_2')$ (evaluated at $h$) lie in $D_h$. On $D_h$, $|\cos(2\pi x)| \ge \zeta - 2\pi \zeta / 100 \ge \zeta / 2$ (since $2\pi / 100 < 1/2$) and $|y| \ge 1 - \zeta / 100 > 1/2$. Computing the partial derivatives of $f$ and $\mathcal{B}$ (verified symbolically and numerically in check `S5.10`) gives, everywhere on $D_h$ (using $\zeta \le 1$),

$$
\sup_{D_h} |f_x| + \sup_{D_h} |f_y| \le (32\pi + 32) \zeta^{-2} < 200 \zeta^{-2}, \qquad \sup_{D_h} |f_{xx}| + 2 \sup_{D_h} |f_{xy}| + \sup_{D_h} |f_{yy}| \le (256\pi^2 + 256\pi + 192) \zeta^{-3} < 4000 \zeta^{-3},
$$

and $\sup_{D_h} |\mathcal{B}| \le 16 \zeta^{-2}$, $\sup_{D_h} |\mathcal{B}_x| + \sup_{D_h} |\mathcal{B}_y| \le (128\pi + 64) \zeta^{-3} < 500 \zeta^{-3}$.

Put $X_1 = \cos(2\pi Q_1(h))$ and $X_2 = \cos(2\pi \widetilde Q_2(h))$. Since $|X_i| \ge \zeta / 2$ and $|\sigma_i| \le 3 K^{-1} \le 3\ell < \zeta / 4$ (Lemma 5.8(3) and check `S5.10`), we have $|X_1 + \sigma_1| \ge \zeta / 4$ and $|X_2 - \sigma_2| \ge \zeta / 4$. Using the exact identities $(X_1 + \sigma_1)^{-1} = X_1^{-1} - \sigma_1 X_1^{-2} + \sigma_1^2 X_1^{-2}(X_1 + \sigma_1)^{-1}$ and $(-X_2 + \sigma_2)^{-1} = -X_2^{-1} - \sigma_2 X_2^{-2} - \sigma_2^2 X_2^{-2}(X_2 - \sigma_2)^{-1}$ (check `S5.4`), we write

$$
\Phi_1(h) + \Phi_2(h) = \big(f(Q_1, Q_1') - f(\widetilde Q_2, \widetilde Q_2')\big) - \sigma_1 \mathcal{B}(Q_1, Q_1') - \sigma_2 \mathcal{B}(\widetilde Q_2, \widetilde Q_2') + E_{\mathrm{rec}},
$$

with $|E_{\mathrm{rec}}| \le 2 \cdot 4 \cdot (3\ell)^2 / ((\zeta/2)^2 (\zeta/4)) = 1152 \ell^2 \zeta^{-3}$. Since $b_1 \in \{-1, 1\}$, we have $f_x(a, b_1) = 2\pi \sin(2\pi a) / \cos^2(2\pi a)$ and $f_y(a, b_1) = -2 b_1 / \cos(2\pi a)$. Splitting $f(Q_1, Q_1') - f(\widetilde Q_2, \widetilde Q_2') + f_x(a, b_1) p + f_y(a, b_1) p'$ into $[f(Q_1 + p, Q_1' + p') - f(\widetilde Q_2, \widetilde Q_2')]$, the second-order Taylor remainder of $f(Q_1 + p, Q_1' + p')$ at $(Q_1, Q_1')$, and $-[(f_x(Q_1, Q_1') - f_x(a, b_1)) p + (f_y(Q_1, Q_1') - f_y(a, b_1)) p']$, the mean value and Taylor theorems on $D_h$ bound this difference by

$$
200 \cdot 8000 M^{1 - 3 c_{\mathrm{hyp}}} \zeta^{-2} + \frac{1}{2} \cdot 4000 (3\ell)^2 \zeta^{-3} + 4000 \cdot 400\gamma \cdot 3\ell \zeta^{-3}.
$$

Likewise, replacing $\sigma_1, \sigma_2$ by $2 K^{-1}$ (using $|\sigma_i - 2 K^{-1}| \le 4 \ell M^{-c_{\mathrm{hyp}}}$) and then $\mathcal{B}(Q_1, Q_1')$ and $\mathcal{B}(\widetilde Q_2, \widetilde Q_2')$ by $\mathcal{B}(a, b_1) = \cos^{-2}(2\pi a)$ incurs error at most

$$
2 \cdot 4 \ell M^{-c_{\mathrm{hyp}}} \cdot 16 \zeta^{-2} + 2 \ell \cdot 500 \zeta^{-3} \big(400\gamma + (400\gamma + 4\ell)\big).
$$

Also, by (34), $r^{-2} < 4$, and $\ell^{-1} < M$, we have $|\varepsilon(h)| / \ell \le 10^8 M^{-13/20} + 64 M^{-13/25}$. Define $\tilde P = P / \ell$, $\tilde p = p / \ell = \tilde p_0 + \tilde p_1 h + \tilde p_2 h^2$, $\beta_0 = (K \ell)^{-1}$, and

$$
F(h) = \tilde P(h) \cos^2(2\pi a(h)) + 2\pi \tilde p(h) \sin(2\pi a(h)) - 2 b_1 \tilde p'(h) \cos(2\pi a(h)) + 4 \beta_0. \tag{40}
$$

Multiplying $P(h) - \Phi_1(h) - \Phi_2(h) = \varepsilon(h)$ by $\ell^{-1} \cos^2(2\pi a(h))$ (with $\cos^2(2\pi a) \le 1$), using $M^{1 - 3 c_{\mathrm{hyp}}} / \ell \le M^{2 - 3 c_{\mathrm{hyp}}}$, $\min(2 c_{\mathrm{hyp}} - 1,\, 3 c_{\mathrm{hyp}} - 2,\, c_{\mathrm{hyp}},\, 7 c_{\mathrm{hyp}} - 6,\, 3 c_1 - 2) = 13/25$, and $\zeta \le 1$, check `S5.10` certifies that for every $h \in \mathcal{S} \setminus Z$,

$$
|F(h)| \le 10^9 \zeta^{-3} \big(\ell + M^{-13/25}\big) \le 10^9 \zeta^{-3} \big(\lambda_{\mathrm{opp}} + M_0^{-13/25}\big) < s_{\mathrm{opp}}.
$$

We next show $u_F := \sup_{[-1, 1]} |F| \ge 1/8$. Since $|b_1| = 1$, the zeros of $\cos(2\pi a(h))$ form a coset of $\frac{1}{2}\mathbb{Z}$; let $x_0$ be the unique zero in $[-1, -1/2)$, and put $x_\nu = x_0 + \nu / 2 \in [-1, 1)$ for $\nu = 0, 1, 2, 3$. Then $\cos(2\pi a(x_\nu)) = 0$ and $\sin(2\pi a(x_\nu)) = \sigma (-1)^\nu$ for a fixed $\sigma \in \{-1, 1\}$, so $F(x_\nu) = 2\pi \sigma (-1)^\nu \tilde p(x_\nu) + 4 \beta_0$. Since $\sum_{\nu=0}^3 (-1)^\nu \binom{3}{\nu} \tilde p(x_\nu) = 0$ (check `S5.7`), we get $32 \beta_0 = \sum_{\nu=0}^3 \binom{3}{\nu} F(x_\nu)$, so $|\beta_0| \le \frac{8}{32} u_F = \frac{1}{4} u_F$. Hence $2\pi |\tilde p(x_\nu)| = |F(x_\nu) - 4 \beta_0| \le 2 u_F$, i.e. $|\tilde p(x_\nu)| \le u_F / \pi$ for $\nu = 0, 1, 2, 3$. From $\tilde p(x_2) - 2 \tilde p(x_1) + \tilde p(x_0) = \frac{1}{2} \tilde p_2$ and $\tilde p(x_2) - \tilde p(x_1) = \frac{1}{2}(\tilde p_1 + \tilde p_2 (2 x_0 + \frac{3}{2}))$ (check `S5.7`), together with $|2 x_0 + \frac{3}{2}| \le 1/2$ and $x_2 \in [0, 1/2)$, we obtain $|\tilde p_2| \le \frac{8}{\pi} u_F$, $|\tilde p_1| \le \frac{4}{\pi} u_F + \frac{1}{2} |\tilde p_2| \le \frac{8}{\pi} u_F$, and $|\tilde p_0| = |\tilde p(x_2) - \tilde p_1 x_2 - \tilde p_2 x_2^2| \le \frac{7}{\pi} u_F$. Since $8/\pi < 8$ (check `S5.10`) and $\max(|\tilde p_0|, |\tilde p_1|, |\tilde p_2|, \beta_0) = 1$, we deduce $u_F \ge 1/8$.

Finally, rewrite $\cos^2(2\pi a) = \frac{1}{2}(1 + \cos(4\pi a))$ in (40). Since $|b_1| = 1$, $\deg \tilde P \le 3$, and $\deg \tilde p \le 2$, the term $\frac{1}{2}\tilde P + 4\beta_0$ is annihilated by $(D^2)^2$, the term $2\pi \tilde p \sin(2\pi a) - 2 b_1 \tilde p' \cos(2\pi a)$ by $(D^2 + (2\pi)^2)^3$, and the term $\frac{1}{2}\tilde P \cos(4\pi a)$ by $(D^2 + (4\pi)^2)^4$. Because constant-coefficient differential operators commute, $F$ is annihilated by the operator of Lemma 5.10 for $W_{\mathrm{opp}}$. Since $s_{\mathrm{opp}} C_{\mathrm{opp}} = 1/10 < 1/8 \le u_F$ (check `S5.6`), Lemma 5.10 covers $\{|F| \le s_{\mathrm{opp}}\}$ by at most $851$ closed intervals of total length less than $\eta_E$. Adding $Z$ gives at most $856 \le N_{\mathrm{cov}}$ intervals of total length at most $\frac{5}{2} \zeta_{\mathrm{opp}} + \eta_E < \eta_{\mathrm{cov}}$ (check `S5.10`). $\square$

**Lemma 5.13 (Generic cover).** *Assume $M \ge M_0$ and consider a local test with $r \in (r_*, 1]$ such that $\max(|\kappa \omega_2 - \omega_1 - j - \frac{1}{2}|,\, |\kappa b_2 - b_1|) > \lambda_{\mathrm{opp}}$ for all $\kappa \in \{-1, 1\}$ and $j \in \mathbb{Z}$. Then $\mathcal{S}$ can be covered by at most $N_{\mathrm{cov}}$ intervals whose lengths sum to at most $\eta_{\mathrm{cov}}$.*

*Proof.* Put $\tilde\zeta_1 = \zeta_{\mathrm{gen}} = 1/500$ and $\tilde\zeta_2 = r \zeta_{\mathrm{gen}} \in (0, 1/500]$, and set $Z_i = \{h \in [-1, 1] : |y_i(h)| \le \tilde\zeta_i\}$ for $i = 1, 2$. By Lemma 5.9(1), each $Z_i$ is a union of at most $5$ closed intervals of total length at most $\frac{5 \tilde\zeta_i}{2 |b_i|} = \frac{5}{2} \zeta_{\mathrm{gen}}$, so $Z_1 \cup Z_2$ uses at most $10$ intervals of total length at most $5 \zeta_{\mathrm{gen}}$.

Define $F(h) = r^2 P(h) y_1(h) y_2(h) - r^2 y_2(h) - y_1(h)$. At any $h \in \mathcal{S} \setminus (Z_1 \cup Z_2)$, Lemma 5.8(4) and check `S5.9` give $|U_i(h) - y_i(h)| \le 10^4 \gamma < \frac{1}{2} r_* \zeta_{\mathrm{gen}} \le \frac{1}{2} \tilde\zeta_i$, so $|U_i(h)| \ge \tilde\zeta_i / 2$, and also $|U_i(h)| \le 2$. By (34), $r^2 P = r^2 U_1^{-1} + U_2^{-1} + r^2 \varepsilon$ with $r^2 |\varepsilon(h)| \le 10^8 M^{-33/20} + 16 M^{1 - 3 c_1} =: \varepsilon_r < 1$ (check `S5.11`), so $r^2 |P(h)| \le 2 \tilde\zeta_1^{-1} + 2 \tilde\zeta_2^{-1} + 1$. Moreover, $r^2 P U_1 U_2 - r^2 U_2 - U_1 = r^2 \varepsilon U_1 U_2$; since $|U_1 U_2 - y_1 y_2| \le |U_1 - y_1|\, |U_2| + |y_1|\, |U_2 - y_2| \le 3 \cdot 10^4 \gamma$ and $|r^2(U_2 - y_2) + (U_1 - y_1)| \le 2 \cdot 10^4 \gamma$, we obtain

$$
|F(h)| \le \big(3 r^2 |P(h)| + 2\big) \cdot 10^4 \gamma + 4 \varepsilon_r. \tag{41}
$$

Also, writing $y_1 y_2 = \frac{1}{2} \cos(2\pi(a_1 + a_2)) + \frac{1}{2} \cos(2\pi(a_1 - a_2))$, the two slopes $|b_1 \pm b_2|$ are $1 + r \le 2$ and $1 - r \le 1$. Thus $F$ is annihilated by $(D^2 + (2\pi(1 + r))^2)^4 (D^2 + (2\pi(1 - r))^2)^4 (D^2 + (2\pi)^2)(D^2 + (2\pi r)^2)$, whose frequency tuple is bounded entrywise by $W_{\mathrm{gen}}$ in Lemma 5.10.

Put $u_F = \sup_{[-1, 1]} |F|$, and let $x_0 \in [-1, -1/2)$ be the unique zero of $y_1$ there, with $x_\nu = x_0 + \nu / 2 \in [-1, 1)$ for $\nu = 0, 1, 2, 3$. Write $d_{\mathrm{odd}}(u) = \operatorname{dist}(u, \frac{1}{4} + \frac{1}{2}\mathbb{Z})$. Since $y_1(x_\nu) = 0$, Lemma 2.8(1) gives $u_F \ge |F(x_\nu)| = r^2 |y_2(x_\nu)| \ge 4 r^2 d_{\mathrm{odd}}(a_2(x_\nu))$ for each $\nu$.

- *Subcase A: $r \in (r_*, 1/2]$.* Here $|a_2(x_1) - a_2(x_0)| = r/2 \in (r_*/2, 1/4]$, so $d_{\mathrm{odd}}(a_2(x_0)) + d_{\mathrm{odd}}(a_2(x_1)) \ge \operatorname{dist}(a_2(x_1) - a_2(x_0), \frac{1}{2}\mathbb{Z}) = r/2$. Hence $\max_{\nu \in \{0, 1\}} d_{\mathrm{odd}}(a_2(x_\nu)) \ge r/4$, giving $u_F \ge 4 r^2 (r/4) = r^3 \ge r_*^3$. On $\mathcal{S} \setminus (Z_1 \cup Z_2)$, $r^2 |P(h)| \le 2 \zeta_{\mathrm{gen}}^{-1} + 2 (r_* \zeta_{\mathrm{gen}})^{-1} + 1$, and (41) gives $|F(h)| < s_{\mathrm{lo}}$ (decreasing in $M$; check `S5.11`). Since $s_{\mathrm{lo}} C_{\mathrm{gen}} < r_*^3 \le u_F$ (check `S5.11`), Lemma 5.10 covers $\{|F| \le s_{\mathrm{lo}}\}$ by at most $951$ closed intervals of total length less than $\eta_E$.
- *Subcase B: $r \in (1/2, 1]$.* On $\mathcal{S} \setminus (Z_1 \cup Z_2)$, $\tilde\zeta_2 > 1/1000$, so $r^2 |P(h)| \le 1000 + 2000 + 1 = 3001$ and $|P(h)| \le 4 \cdot 3001 < 13000$.
  - If $\|P\|_{\mathrm{coeff}} > H_0 = 10^{14}$, then Lemma 5.9(2) gives $\sup_{[-1, 1]} |P| \ge \|P\|_{\mathrm{coeff}} / 24 > H_0 / 24$. Put $E_P = \{h \in [-1, 1] : |P(h)| \le 13000\}$; if $|E_P| > 0$, Lemma 5.9(2) yields $|E_P| \le 11 (24 \cdot 13000 / H_0)^{1/3} < \eta_E$ (check `S5.11`). Since $\deg P \le 3$, either $P$ is constant ($E_P = \emptyset$) or $P'$ has at most $2$ zeros, so $E_P$ is a union of at most $3$ closed intervals of total length $|E_P| < \eta_E$.
  - If $\|P\|_{\mathrm{coeff}} \le H_0$, we claim $u_F \ge \lambda_{\mathrm{opp}} / 4$. Suppose for contradiction that $u_F < \lambda_{\mathrm{opp}} / 4$. Since $4 r^2 > 1$, we have $d_{\mathrm{odd}}(a_2(x_\nu)) < \lambda_{\mathrm{opp}} / 4$ for $\nu = 0, 1, 2$. Choose $\kappa \in \{-1, 1\}$ with $\kappa b_2 = r b_1$. Because $\frac{1}{4} + \frac{1}{2}\mathbb{Z}$ is symmetric under negation and contains $a_1(x_\nu)$, for each $\nu \in \{0, 1, 2\}$ there is an integer $i_\nu$ with $|\kappa a_2(x_\nu) - a_1(x_\nu) - i_\nu / 2| < \lambda_{\mathrm{opp}} / 4$. For $\nu \in \{0, 1\}$, $|(\kappa a_2 - a_1)(x_{\nu+1}) - (\kappa a_2 - a_1)(x_\nu)| = (1 - r)/2 < 1/4$, so $|i_{\nu+1} - i_\nu| / 2 < 1/4 + \lambda_{\mathrm{opp}} / 2 < 1/2$ (as $\lambda_{\mathrm{opp}} < 1/2$), forcing $i_0 = i_1 = i_2 =: i$. Put $\delta(h) = \kappa a_2(h) - a_1(h) - i/2 = \delta_0 + \delta_1 h$, with $\delta_0 = \kappa \omega_2 - \omega_1 - i/2$ and $\delta_1 = \kappa b_2 - b_1$. Since $x_2 - x_0 = 1$ and $x_2 \in [0, 1/2)$, we get $|\delta_1| = |\delta(x_2) - \delta(x_0)| < \lambda_{\mathrm{opp}} / 2 < \lambda_{\mathrm{opp}}$ and $|\delta_0| = |\delta(x_2) - \delta_1 x_2| < \lambda_{\mathrm{opp}} / 4 + \lambda_{\mathrm{opp}} / 4 < \lambda_{\mathrm{opp}}$. If $i = 2j + 1$ is odd, this contradicts the hypothesis of the lemma. Thus $i = 2j$ is even, so $y_2(h) = \cos(2\pi(a_1(h) + \delta(h)))$. At $x_1 \in [-1/2, 0)$, write $\sigma = \sin(2\pi a_1(x_1)) \in \{-1, 1\}$. Then $y_1(x_1) = 0$, $y_1'(x_1) = -2\pi b_1 \sigma$, and $y_2'(x_1) = -2\pi r b_1 \sigma \cos(2\pi \delta(x_1))$. Since $2\pi |\delta(x_1)| < 2\pi \lambda_{\mathrm{opp}} < \pi / 2$ (check `S5.11`), $\cos(2\pi \delta(x_1)) > 0$, so $|r^2 y_2'(x_1) + y_1'(x_1)| = 2\pi(1 + r^3 \cos(2\pi \delta(x_1))) \ge 2\pi$. Also $r^2 |y_2(x_1)| = |F(x_1)| \le u_F < \lambda_{\mathrm{opp}}$ and $|P(x_1)| \le 4 H_0$, so $|r^2 P(x_1) y_1'(x_1) y_2(x_1)| \le 2\pi (4 H_0 \lambda_{\mathrm{opp}}) < 2\pi / 10$ (check `S5.11`). Hence $F'(x_1) = r^2 P(x_1) y_1'(x_1) y_2(x_1) - r^2 y_2'(x_1) - y_1'(x_1)$ satisfies $|F'(x_1)| \ge 2\pi \cdot \frac{9}{10} > 5$ (check `S5.11`). On $[-1, 1]$, $|P| \le 4 H_0$, $|P'| \le 6 H_0$, $|P''| \le 8 H_0$, $|y_\mu| \le 1$, $|y_\mu'| \le 2\pi$, $|y_\mu''| \le 4\pi^2$ ($\mu = 1, 2$), $|(y_1 y_2)'| \le 4\pi$, and $|(y_1 y_2)''| \le 16\pi^2$, giving $\sup_{[-1, 1]} |F''| \le (8 + 48\pi + 64\pi^2 + 8\pi^2) H_0 < 1000 H_0$ (check `S5.11`). Taking $\tau = (1000 H_0)^{-1} \in (0, 1/2)$, so $x_1 + \tau \in [-1, 1]$, Taylor's theorem gives $2 u_F \ge |F(x_1 + \tau) - F(x_1)| \ge 5\tau - \frac{1}{2}(1000 H_0) \tau^2 = \frac{9}{2000 H_0}$, hence $u_F \ge \frac{9}{4000 H_0} > \frac{1}{5000 H_0} > \frac{\lambda_{\mathrm{opp}}}{4}$ (check `S5.11`), a contradiction. Thus $u_F \ge \lambda_{\mathrm{opp}} / 4$. By (41) with $r^2 |P(h)| \le 3001$, we have $|F(h)| < s_{\mathrm{hi}}$ on $\mathcal{S} \setminus (Z_1 \cup Z_2)$, and since $s_{\mathrm{hi}} C_{\mathrm{gen}} < \lambda_{\mathrm{opp}} / 4 \le u_F$ (check `S5.11`), Lemma 5.10 covers $\{|F| \le s_{\mathrm{hi}}\}$ by at most $951$ closed intervals of total length less than $\eta_E$.

In every branch, adding $Z_1$ and $Z_2$ yields at most $951 + 10 = 961 \le N_{\mathrm{cov}}$ intervals of total length at most $5 \zeta_{\mathrm{gen}} + \eta_E < \eta_{\mathrm{cov}}$ (check `S5.11`). $\square$

**Theorem 5.14 (Exponential scarcity of cancellations).** *Assume $M \ge M_0$. For every $i \in \mathbb{Z}$ and every integer $n \ge t_{\min} = 1000$,*

$$
\mathbb{P}\big(\mathrm{Can}_{\delta_{\mathrm{can}}}(i, n)\big) \le C_{\mathrm{can}}\, e^{-\gamma_{\mathrm{can}} n} = 20\, e^{-n / 50}. \tag{42}
$$

*Proof.* By Lemma 2.1(4) and $f_k$-invariance of $m$, $\mathbb{P}(\mathrm{Can}_{\delta_{\mathrm{can}}}(i, n)) = \mathbb{P}(\mathrm{Can}_{\delta_{\mathrm{can}}}(0, n))$, so take $i = 0$. Put $c = c_{\mathrm{hyp}}$ and $p = \lceil 3n/5 \rceil$. Note that Lemmas 5.11, 5.12, and 5.13 are exhaustive: for every local test, its successful set $\mathcal{S} \subset [-1, 1]$ can be covered by at most $N_{\mathrm{cov}}$ intervals whose lengths sum to at most $\eta_{\mathrm{cov}}$.

Fix $\iota \in \{0, -1\}$ and a pattern $\varpi = ((j_1^+, j_1^-), \dots, (j_p^+, j_p^-))$ with $2 \le j_1^\pm < \dots < j_p^\pm \le n - 1$. Let $\widehat{\mathcal{A}}_\varpi \subset \mathbb{T}^2 \times [-1, 1]$ be the set of triples $(q_\iota, \theta, \alpha)$ such that, for the orbit with $(q_\iota, q_{\iota - 1}) = (q_\iota, \theta)$ and the normalized solution $u$ determined by $u_\iota = 1$ and $u_{-1 - \iota} = \alpha$, every pair $(j_l^+, j_l^-)$ ($1 \le l \le p$) is matched for $u$ at $\theta$. By Lemma 5.2(1), all potentials $v(q_r)$ and hence all $\tau_j^\pm$ and $\upsilon_j^\pm$ are well-defined continuous functions on $\mathbb{T}^2 \times [-1, 1]$, and the defining inequalities are non-strict; thus $\widehat{\mathcal{A}}_\varpi$ is compact. Its projection $\mathcal{A}_\varpi \subset \mathbb{T}^2$ is therefore compact, as is each fiber $\mathcal{K}(q_\iota) := \{\theta \in \mathbb{T} : (q_\iota, \theta) \in \mathcal{A}_\varpi\}$.

Fix $q_\iota \in \mathbb{T}$ (with a fixed real lift $\tilde q_\iota \in \mathbb{R}$) and write $\mathcal{K} = \mathcal{K}(q_\iota)$. If $\mathcal{K} = \emptyset$, then $|\mathcal{K}| = 0$. Assume $\mathcal{K} \ne \emptyset$. For $1 \le l \le p$ and $\theta \in \mathcal{K}$, put

$$
s_l(\theta) = \Big(\max\big(|t_{j_l^+}^+(\theta)|,\, |t_{j_l^-}^-(\theta)|\big)\Big)^{-1}, \qquad V_l = \bigcup_{\theta \in \mathcal{K}} B\big(\theta, s_l(\theta) / 2\big).
$$

Each $V_l$ is open in $\mathbb{T}$. For $\theta \in \mathcal{K}$, Lemma 5.4(1) applied at $j_l^\pm \ge 2$ with index $1$ gives $|t_{j_l^\pm}^\pm(\theta)| \ge M^{c(j_l^\pm - 1)} |t_1^\pm| \ge M^c > 4$ (check `S5.1`), so $s_l : \mathcal{K} \to (0, 1/4)$ is continuous. For $1 \le l < p$, since $j_{l+1}^\pm \ge j_l^\pm + 1$, Lemma 5.4(1) at $j_{l+1}^\pm$ gives $|t_{j_l^\pm}^\pm(\theta)| \le M^{-c} |t_{j_{l+1}^\pm}^\pm(\theta)|$, whence $s_{l+1}(\theta) \le M^{-c} s_l(\theta)$.

Fix $1 \le l < p$ and apply Lemma 2.7 to $(\mathcal{K}, s_l)$ to obtain $\theta_1, \dots, \theta_q \in \mathcal{K}$ such that the open arcs $B_\alpha = B(\theta_\alpha, s_\alpha / 2) \subset V_l$ (with $s_\alpha = s_l(\theta_\alpha)$) are pairwise disjoint and have $|B_\alpha| = s_\alpha$. For each $\alpha$, fix a real lift $\tilde\theta_\alpha$ of $\theta_\alpha$. Then $(\iota, \tilde q_\iota, \tilde\theta_\alpha, j_l^+, j_l^-)$ is a local test with $L = s_\alpha^{-1}$, so its successful set $\mathcal{S}_\alpha$ is covered by intervals $I_1, \dots, I_N$ ($N \le N_{\mathrm{cov}}$) with $\sum_{\nu=1}^N |I_\nu| \le \eta_{\mathrm{cov}}$. If $\theta \in \mathcal{K}$ satisfies $s_l(\theta) \le s_\alpha$ and $d_{\mathbb{T}}(\theta, \theta_\alpha) < s_\alpha$, choose a real lift $\tilde\theta$ of $\theta$ with $|\tilde\theta - \tilde\theta_\alpha| < s_\alpha$; then $h = (\tilde\theta - \tilde\theta_\alpha) / s_\alpha \in (-1, 1)$ belongs to $\mathcal{S}_\alpha$ (by $1$-periodicity in $\theta$), and $s_{l+1}(\theta) / 2 \le \frac{1}{2} M^{-c} s_\alpha$. Hence $B(\theta, s_{l+1}(\theta) / 2)$ lies in the projection modulo $1$ of $\bigcup_{\nu=1}^N \big(\tilde\theta_\alpha + s_\alpha (I_\nu + (-\frac{1}{2} M^{-c}, \frac{1}{2} M^{-c}))\big)$, whose measure on $\mathbb{T}$ is at most

$$
s_\alpha \big(\eta_{\mathrm{cov}} + N_{\mathrm{cov}} M^{-c}\big) \le \frac{101}{1000}\, s_\alpha = \frac{101}{1000}\, |B_\alpha|
$$

(check `S5.1`). Summing over $\alpha = 1, \dots, q$ gives $|V_{l+1}| \le \frac{101}{1000} |V_l|$. Since $|V_1| \le 1$ and $\mathcal{K} \subset V_p$, iterating yields

$$
|\mathcal{K}| \le |V_p| \le \left(\frac{101}{1000}\right)^{p - 1} = \frac{1000}{101} \left(\frac{101}{1000}\right)^p \le 10 \exp\left(\frac{3n}{5} \log \frac{101}{1000}\right),
$$

using $1000/101 < 10$ and $p \ge 3n/5$. By Fubini's theorem, $m(\mathcal{A}_\varpi)$ satisfies the same bound.

By Lemma 5.2(2) and Lemma 5.3(1), every $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(0, n)$ satisfies $\Pi(f_k^\iota(z)) \in \mathcal{A}_\varpi$ for some $\iota \in \{0, -1\}$ and some pattern $\varpi$. Since $\Pi \circ f_k^\iota$ preserves $m$ (Lemma 2.1(1)), summing over the $2$ choices of $\iota$ and using Lemma 5.3(2) yields

$$
\mathbb{P}\big(\mathrm{Can}_{\delta_{\mathrm{can}}}(0, n)\big) \le 20 \exp\left(-n \left(-\frac{3}{5} \log \frac{101}{1000} - 2 H(3/5)\right)\right) \le 20\, e^{-n / 50},
$$

since $-\frac{3}{5} \log(101/1000) - 2 H(3/5) > 1/50 = \gamma_{\mathrm{can}}$ (check `S5.1`). $\square$

---

## 6. Two-sided potential balance across scales

Throughout this section we assume $M \ge M_0 = 10^{200}$, and use the Section 6 constants from Table 1: $\beta = \beta_{\mathrm{br}} - \epsilon = 9/500$, $u_0 = \beta / 8$, $u_1 = \beta / 3$, $u_2 = 5\beta / 8$, $B = 16$, $M_1 = 64 B = 1024$, $R_1 = 4 M_1 = 4096$, $k_t = 9$, $K_1 = 22$, $M_2 = M_1 2^{K_1} = 2^{32}$, $R_2 = 6 M_2$, $T_{\mathrm{mid}} = 2 B^2 + 1 = 513$, $\zeta_1 = \beta / (256 R_1)$, $\zeta_2 = \beta / (256 R_2)$, and $\zeta' = \beta / (256 T_{\mathrm{mid}})$. (Orbit coordinates do not appear in this section; the symbol $q_j$ below denotes the two-sided potential at scale $s_j$.)

Observe two preliminaries used repeatedly below. First, whenever $a < b$ satisfy $m_0 \mid (b - a)$ and $h(a, b) \le \beta$, Lemma 3.2(1) gives $g(a, b) \ge (1 - \epsilon - \beta)(b - a) = (1 - \beta_{\mathrm{br}})(b - a)$, so the bridge condition of Theorem 4.5 holds. Second, for any $a \in \mathbb{Z}$ and $s \in m_0 \mathbb{N}$, the nonnegative observable $J(a, a + 2s) + V(a, a + 2s)$ is a $6$-Lipschitz shortfall observable supported in $[a, a + 2s]$: on $[0, 1]^3$, for $(u, w, y)$ and $(u', w', y')$,

$$
\left|\left(y - \frac{u + w}{2}\right) - \left(y' - \frac{u' + w'}{2}\right)\right| + \big|(u - w)^2 - (u' - w')^2\big| \le (2 + 4)\, \|(u, w, y) - (u', w', y')\|_\infty,
$$

since $|(u - w) + (u' - w')| \le 2$ and $|(u - u') - (w - w')| \le 2 \|(u, w, y) - (u', w', y')\|_\infty$. Likewise, the maximum of finitely many shortfalls is $1$-Lipschitz (hence $6$-Lipschitz) in $\ell_\infty$.

**Lemma 6.1 (Grid shape classification).** *Assume $M \ge M_0$. Let $r \in m_0 \mathbb{N}$, $R \in \{R_1, R_2\}$, $x_0 \in \mathbb{Z}$, and $\zeta = \beta / (256 R)$, and put $x_i = x_0 + i r$ for $0 \le i \le R$. Assume $\delta_H / r \le \zeta / 4$, $B r \ge 200$, and $M^{-\sigma_{\mathrm{br}} B r} \le \zeta / 2$. Write $h_{i, \ell} = h(x_i, x_\ell)$ ($0 \le i < \ell \le R$), $h_i = h_{i, i+1}$ ($0 \le i < R$), $J_i = J(x_{i-1}, x_{i+1})$, and $V_i = V(x_{i-1}, x_{i+1})$ ($1 \le i \le R - 1$). Then there exists a Borel event $\mathrm{Exc} \subset \mathbb{T}^2$ satisfying*

$$
\mathbb{P}(\mathrm{Exc}) \le \frac{4 C_{\mathrm{br}} R^2}{\zeta^3}\, e_{2r}\, \Big(\mathbb{E}\big[J(0, 2r) + V(0, 2r)\big] + M^{-\sigma_{\mathrm{br}} B r}\Big) \tag{43}
$$

*such that for every $z \in \mathbb{T}^2 \setminus \mathrm{Exc}$, at least one of the following holds:*

- *(a) (Nearly constant speed or uniformly slow.) Either $h_{i, \ell} \ge \frac{1}{4} - \frac{\beta}{128}$ for all $0 \le i < \ell \le R$, or $h_0 < 1/4$ and $|h_{i, \ell} - h_0| \le \frac{\beta}{128}$ for all $0 \le i < \ell \le R$.*
- *(b) (Single slow core.) There exist grid points $a_*, b_* \in \{x_0, \dots, x_R\}$ with $x_0 \le a_* \le b_* \le x_R$ such that $D(x_0, a_*) \le \beta B r$, $D(b_*, x_R) \le \beta B r$, and*

$$
D(u, w) \ge \frac{15}{16} \beta (w - u) - 3 \beta B r \tag{44}
$$

  *for all grid points $u, w \in \{x_0, \dots, x_R\}$ with $a_* \le u \le w \le b_*$. Moreover, in case (b), for any integer $L \ge 64 B r$ and any $w \in \mathbb{Z}$ such that $w - 2L, w - L, w, w + L \in \{x_0, \dots, x_R\}$, the three inequalities $h(w - 2L, w - L) > u_0 / 2$, $h(w - L, w) < 3\beta / 4$, and $h(w, w + L) > u_0 / 2$ cannot all hold simultaneously.*

*Proof.* Define $Y_0 = h_0$, $Y_R = h_{R-1}$, and $Y_\ell = \max(h_{\ell - 1}, h_\ell, h_{\ell - 1, \ell + 1})$ for $1 \le \ell \le R - 1$. For each $z \in \mathbb{T}^2$, set

$$
\mathcal{P} = \big\{i \in \{1, \dots, R - 1\} : J_i \ge \zeta \text{ or } |h_{i-1} - h_i| \ge \zeta\big\}, \qquad \mathcal{Q} = \big\{\ell \in \{0, \dots, R\} : Y_\ell \ge \zeta\big\}.
$$

Note that $\mathcal{P} \subset \mathcal{Q}$: if $J_i \ge \zeta$, then $h_{i-1, i+1} \ge J_i \ge \zeta$; if $|h_{i-1} - h_i| \ge \zeta$, then $\max(h_{i-1}, h_i) \ge \zeta$ since $h_{i-1}, h_i \ge 0$. Also, since $0 < \zeta < 1$, every $i \in \mathcal{P}$ satisfies $J_i + V_i \ge \zeta^2$. Define the closed (hence Borel) event

$$
\mathrm{Exc} = \bigcup_{\substack{1 \le i \le R - 1,\; 0 \le \ell \le R \\ |\ell - i| \ge B}} \big\{i \in \mathcal{P},\; \ell \in \mathcal{Q},\; h_{\min(i, \ell), \max(i, \ell)} \le \beta\big\}.
$$

For each such pair $(i, \ell)$, the interval between $x_{\min(i, \ell)}$ and $x_{\max(i, \ell)}$ has length $n = |\ell - i| r \ge B r \ge 200$, so $r \le n / B = \kappa_{\mathrm{br}} n$ and $M^{-\sigma_{\mathrm{br}} n} \le M^{-\sigma_{\mathrm{br}} B r} \le \zeta / 2$. Here $\mathcal{W}_i := J_i + V_i$ is supported in $[x_i - r, x_i + r]$ and $Y_\ell$ is supported in $[x_\ell - r, x_\ell + r]$. For $1 \le \ell \le R - 1$, since $h_{\ell - 1, \ell + 1} \ge \frac{1}{2} \max(h_{\ell - 1}, h_\ell)$, the event $\{Y_\ell \ge \zeta / 2\}$ implies $\{h_{\ell - 1, \ell + 1} \ge \zeta / 4\}$, so Markov's inequality gives $\mathbb{P}(Y_\ell \ge \zeta / 2) \le 4 e_{2r} / \zeta$. For $\ell \in \{0, R\}$, $\mathbb{P}(Y_\ell \ge \zeta / 2) \le 2 e_r / \zeta \le 4 e_{2r} / \zeta$ by Lemma 3.2(3). Applying Theorem 4.5 with $\mathbf{1}_{\{i \in \mathcal{P}\}} \le \zeta^{-2} \mathcal{W}_i$ and summing over the fewer than $(R - 1)(R + 1) < R^2$ ordered pairs $(i, \ell)$ (check `S6.3`) yields (43).

Now fix $z \notin \mathrm{Exc}$. We first record a bound on any $\mathcal{P}$-free block: suppose $0 \le u < w \le R$ and $\{u + 1, \dots, w - 1\} \cap \mathcal{P} = \emptyset$. Then $|h_t - h_u| \le (t - u) \zeta < R \zeta = \beta / 256$ for all $u \le t < w$. For any $u \le i < \ell \le w$, superadditivity (18) gives $h_{i, \ell} \ge (\ell - i)^{-1} \sum_{t=i}^{\ell - 1} h_t \ge h_u - R\zeta \ge h_u - \beta / 128$. If in addition $h_t \le 1/2$ for all $u \le t < w$, then $g(x_t, x_{t+1}) \ge (1 - \epsilon - 1/2) r > \frac{2}{5} r$ (check `S6.2`), while for $u < t < w$ we have $\kappa_t := (x_{t-1} \mid x_{t+1})_{x_t} = r J_t < \zeta r$ and $\delta_H \le \frac{1}{4} \zeta r$, and for $u < t < w - 1$ we have $\kappa_t + \kappa_{t+1} + 2\delta_H \le \frac{5}{2} \zeta r < \frac{\beta}{128} r < \frac{2}{5} r < g(x_t, x_{t+1})$. Applying Lemma 2.6 to $x_i, \dots, x_\ell$ and subtracting from $W(x_i, x_\ell) = \sum_{t=i}^{\ell - 1} W(x_t, x_{t+1})$ gives

$$
D(x_i, x_\ell) \le \sum_{t=i}^{\ell - 1} h_t r + \frac{5}{2} \zeta (\ell - i - 1) r, \qquad h_{i, \ell} \le h_u + \left(R + \frac{5}{2}\right) \zeta \le h_u + \frac{\beta}{128} \tag{45}
$$

(check `S6.2`).

If $\mathcal{P} = \emptyset$, apply this to $(u, w) = (0, R)$: if $h_0 \ge 1/4$, then $h_{i, \ell} \ge \frac{1}{4} - \frac{\beta}{128}$ for all $i < \ell$; if $h_0 < 1/4$, then $h_t \le h_0 + \beta / 256 < 1/2$ for all $t$ (check `S6.2`), so $|h_{i, \ell} - h_0| \le \beta / 128$. Thus (a) holds.

Assume now that $\mathcal{P} \ne \emptyset$, and put $a = \min \mathcal{P}$ and $b = \max \mathcal{P}$ ($1 \le a \le b \le R - 1$). On the $\mathcal{P}$-free block $[0, a]$: if $h_0 \ge \frac{31}{32} \beta$, set $i_* = 0$; then $h_t \ge \frac{31}{32} \beta - \frac{\beta}{256} > \frac{15}{16} \beta$ for all $0 \le t < a$ (check `S6.2`), and $D(x_0, x_{i_*}) = 0$. If $h_0 < \frac{31}{32} \beta$, set $i_* = a$; then $h_t < \frac{31}{32} \beta + \frac{\beta}{256} < \beta < 1/2$ for all $0 \le t < a$, and (45) gives $h_{\ell, a} \le h_0 + \frac{\beta}{128} < \beta$ for all $0 \le \ell < a$ (check `S6.2`). Since $a \in \mathcal{P}$ and $z \notin \mathrm{Exc}$, every $\ell \in \{0, \dots, a - B\}$ satisfies $\ell \notin \mathcal{Q}$, hence $h_\ell \le Y_\ell < \zeta$. The remaining indices $t \in \{\max(0, a - B + 1), \dots, a - 1\}$ number at most $B - 1$ and each satisfies $h_t < \beta$. By (45) and $\frac{7}{2} R \zeta < \beta$ (check `S6.2`),

$$
D(x_0, x_a) \le (B - 1) \beta r + a \zeta r + \frac{5}{2} \zeta a r \le (B - 1) \beta r + \frac{7}{2} R \zeta r \le \beta B r.
$$

Symmetrically, on the $\mathcal{P}$-free block $[b, R]$: if $h_b \ge \frac{31}{32} \beta$, set $\ell_* = R$, so $h_t > \frac{15}{16} \beta$ for all $b \le t < R$ and $D(x_{\ell_*}, x_R) = 0$. If $h_b < \frac{31}{32} \beta$, set $\ell_* = b$; then $h_t < \beta < 1/2$ for all $b \le t < R$ and $h_{b, \ell} < \beta$ for all $b < \ell \le R$, so every $\ell \in \{b + B, \dots, R\}$ satisfies $\ell \notin \mathcal{Q}$ and thus $h_{\ell - 1} \le Y_\ell < \zeta$. Hence $h_t < \zeta$ for all $b + B - 1 \le t \le R - 1$, leaving at most $B - 1$ indices in $\{b, \dots, \min(R, b + B - 1) - 1\}$ with $h_t < \beta$, and (45) yields $D(x_b, x_R) \le \beta B r$.

Put $a_* = x_{i_*}$ and $b_* = x_{\ell_*}$. To prove (44), first note that for any two consecutive elements $p < p'$ of $\mathcal{P}$ and any $p \le u \le w \le p'$, one has $D(x_u, x_w) \ge \frac{15}{16} \beta (w - u) r - \beta B r$: if $p' - p < B$, then $w - u < B$ and $D(x_u, x_w) \ge 0$ suffices; if $p' - p \ge B$, then $p \in \mathcal{P}$, $p' \in \mathcal{P} \subset \mathcal{Q}$, and $z \notin \mathrm{Exc}$ force $h_{p, p'} > \beta$, which by (45) forces $h_p \ge \frac{31}{32} \beta$ (otherwise $h_{p, p'} < \beta$), so $h_t > \frac{15}{16} \beta$ for all $p \le t < p'$ and $D(x_u, x_w) \ge \frac{15}{16} \beta (w - u) r$.

Now let $i_* \le i \le \ell \le \ell_*$. Split $[i, \ell]$ at $a$ and $b$ into $[i, \min(\ell, a)]$, $[\max(i, a), \min(\ell, b)]$, and $[\max(i, b), \ell]$ (omitting any degenerate or empty piece). On the first piece (present only when $i_* = 0$ and $i < a$) and the third (present only when $\ell_* = R$ and $\ell > b$), every step has $h_t \ge \frac{15}{16} \beta$. On the middle piece $[u, w]$ (when $a \le u \le w \le b$): if $\{u, \dots, w\} \cap \mathcal{P} = \emptyset$, then $[u, w]$ lies between two consecutive elements of $\mathcal{P}$, giving $D(x_u, x_w) \ge \frac{15}{16} \beta (w - u) r - \beta B r$. Otherwise, put $p_1 = \min(\{u, \dots, w\} \cap \mathcal{P})$ and $p_2 = \max(\{u, \dots, w\} \cap \mathcal{P})$. Each of $[u, p_1]$ and $[p_2, w]$ is either a single point or contained between two consecutive elements of $\mathcal{P}$, so loses at most $\beta B r$ below $\frac{15}{16} \beta$ times its length. For $[p_1, p_2]$, if $p_2 - p_1 \ge B$ then $p_1 \in \mathcal{P}$, $p_2 \in \mathcal{Q}$, and $z \notin \mathrm{Exc}$ give $h_{p_1, p_2} > \beta > \frac{15}{16} \beta$, while if $p_2 - p_1 < B$ (including $p_1 = p_2$) then $D(x_{p_1}, x_{p_2}) \ge 0 \ge \frac{15}{16} \beta (p_2 - p_1) r - \beta B r$. Summing by superadditivity (18) yields (44).

For the final statement of (b), if $w - L \le a_*$, then $h(w - 2L, w - L) \le D(x_0, a_*) / L \le \beta B r / (64 B r) = \beta / 64 < u_0 / 2$ (check `S6.2`). If $b_* \le w$, then similarly $h(w, w + L) \le \beta / 64 < u_0 / 2$. Otherwise $a_* < w - L < w < b_*$, so (44) gives $h(w - L, w) \ge \frac{15}{16} \beta - \frac{3 \beta B r}{64 B r} = (\frac{15}{16} - \frac{3}{64}) \beta > \frac{3}{4} \beta$ (check `S6.2`). $\square$

**Lemma 6.2 (Middle-speed extension).** *Assume $M \ge M_0$. Let $s \in m_0 \mathbb{N}$ be such that $r' := s / B \in m_0 \mathbb{N}$, and assume $\delta_H / r' \le \zeta' / 4$, $B r' \ge 200$, and $M^{-\sigma_{\mathrm{br}} B r'} \le \beta / 128$. Put $y_t = t r'$ for $0 \le t \le T_{\mathrm{mid}}$, $h'_t = h(y_t, y_{t+1})$ ($0 \le t \le 2 B^2$), and $J'_t = J(y_{t-1}, y_{t+1})$, $V'_t = V(y_{t-1}, y_{t+1})$ ($1 \le t \le 2 B^2$). Define the Borel event*

$$
\mathcal{M}_s = \Big\{h'_t \in \Big[\frac{\beta}{32},\, \frac{3\beta}{4}\Big] \text{ for all } 0 \le t < 2B,\;\text{and}\; J'_t \le \frac{\beta}{64} \text{ for all } 1 \le t \le 2B - 1\Big\}.
$$

*Then there exists a Borel subevent $\mathrm{Mid}_{\mathrm{ii}}(s) \subset \mathcal{M}_s$ such that*

$$
\mathbb{P}\big(\mathrm{Mid}_{\mathrm{ii}}(s)\big) \le \frac{256 B^2 C_{\mathrm{br}}}{(\zeta')^2 \beta}\, e_{r'}\, \Big(\mathbb{E}\big[J(0, 2r') + V(0, 2r')\big] + M^{-\sigma_{\mathrm{br}} B r'}\Big), \tag{46}
$$

*and, for every nonnegative $6$-Lipschitz shortfall observable $\mathcal{W}$ supported in $[-2s, 2s]$,*

$$
\mathbb{E}\big[\mathcal{W}\, \mathbf{1}_{\mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)}\big] \le \frac{128 C_{\mathrm{br}}}{\beta}\, e_{r'}\, \big(\mathbb{E}[\mathcal{W}] + M^{-\sigma_{\mathrm{br}} B r'}\big). \tag{47}
$$

*Proof.* Call an index $t \in \{2B, 2B + 1, \dots, 2 B^2\}$ *failing* if $J'_t \ge \zeta'$ or $|h'_{t-1} - h'_t| \ge \zeta'$, and let $\mathrm{Mid}_{\mathrm{ii}}(s)$ be the set of $z \in \mathcal{M}_s$ for which at least one such $t$ fails. For $z \in \mathcal{M}_s$, let $t_* \in \{2B, \dots, 2 B^2\}$ be the least failing index if $z \in \mathrm{Mid}_{\mathrm{ii}}(s)$, and set $t_* = 2 B^2$ otherwise.

For every $u \in \{2B, \dots, t_* - 1\}$, we have $J'_u < \zeta' < \beta / 64$ and $|h'_u - h'_{u-1}| < \zeta'$. Thus for all $u \in \{2B - 1, \dots, t_* - 1\}$, $|h'_u - h'_{2B - 1}| \le T_{\mathrm{mid}} \zeta' = \beta / 256$, so $h'_u \in [\frac{\beta}{32} - \frac{\beta}{256},\, \frac{3\beta}{4} + \frac{\beta}{256}] \subset [\frac{\beta}{64},\, \frac{13}{16}\beta]$ (check `S6.2`). The same inclusion holds for $0 \le u < 2B$, and $J'_u \le \beta / 64$ holds for all $1 \le u \le t_* - 1$. Hence $g(y_u, y_{u+1}) \ge (1 - \epsilon - \frac{13}{16}\beta) r' > \frac{2}{5} r'$, while $\kappa_u := (y_{u-1} \mid y_{u+1})_{y_u} = r' J'_u \le \frac{\beta}{64} r'$ and $\delta_H \le \frac{\zeta'}{4} r'$ give $\kappa_u + \kappa_{u+1} + 2\delta_H \le 2(\frac{\beta}{64} + \frac{\zeta'}{4}) r' < \beta r' < \frac{2}{5} r'$ (check `S6.2`). Lemma 2.6 on $y_0, \dots, y_{t_*}$ therefore yields

$$
h(0, y_{t_*}) \le \frac{13}{16}\beta + 2\left(\frac{\beta}{64} + \frac{\zeta'}{4}\right) < \beta
$$

(check `S6.2`).

For each $t \in \{2B, \dots, 2 B^2\}$, on $\{z \in \mathrm{Mid}_{\mathrm{ii}}(s) : t_* = t\}$ we have $h(0, y_t) \le \beta$, $h'_0 \ge \beta / 32 > \beta / 64$, and $J'_t + V'_t \ge (\zeta')^2$. The bridge $[0, y_t]$ has length $n = t r' \ge 2 B r' \ge B r' \ge 200$, so $r' \le \kappa_{\mathrm{br}} n$ and $M^{-\sigma_{\mathrm{br}} n} \le M^{-\sigma_{\mathrm{br}} B r'} \le \beta / 128$. Applying Theorem 4.5 with threshold $\beta / 64$, $\mathcal{H} = h'_0$ (supported in $[0, r']$), and $\mathcal{W}_t = J'_t + V'_t$ (supported in $[y_t - r', y_t + r']$), and using $\mathbb{P}(h'_0 \ge \beta / 128) \le 128 e_{r'} / \beta$, then summing over the $2 B^2 - 2B + 1 < 2 B^2$ values of $t$ (check `S6.2`), yields (46) (since $2 \cdot 128 = 256$).

On $\mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)$, the index $t = 2 B^2$ also does not fail, so $|h'_{2 B^2} - h'_{2B - 1}| \le (2 B^2 - 2B + 1) \zeta' \le T_{\mathrm{mid}} \zeta' = \beta / 256$ and thus $h'_{2 B^2} = h(2 B s, 2 B s + r') \ge \beta / 64$, while $h(0, 2 B s) \le \beta$. The bridge $[0, 2 B s]$ has length $n = 2 B s = 2 B^2 r' \ge B r' \ge 200$, with $\kappa_{\mathrm{br}} n = 2s > r'$. Applying Theorem 4.5 with threshold $\beta / 64$, $\mathcal{W}$ supported in $[-2s, 2s]$, and $\mathcal{H} = h'_{2 B^2}$ supported in $[2 B s, 2 B s + r']$, and using $\mathbb{P}(h'_{2 B^2} \ge \beta / 128) \le 128 e_{r'} / \beta$, gives (47). $\square$

We now define the smooth cutoff functions $\chi, \rho : [0, \infty) \to \mathbb{R}$. Set

$$
\chi(u) = \begin{cases}
0, & 0 \le u \le u_0, \\
3 t^2 - 2 t^3, & u \in (u_0, u_1),\; t = (u - u_0)/(u_1 - u_0), \\
1, & u \ge u_1,
\end{cases}
$$

and

$$
\rho(u) = \begin{cases}
u, & 0 \le u \le \beta / 2, \\
u - \dfrac{4}{\beta}(u - \beta / 2)^2, & \beta / 2 < u < u_2 = 5\beta / 8, \\
\dfrac{9}{16}\beta, & u \ge u_2.
\end{cases}
$$

Put $L_\chi = \frac{3/2}{u_1 - u_0} = \frac{36}{5\beta}$, $L_{\chi'} = \frac{6}{(u_1 - u_0)^2} = \frac{3456}{25\beta^2}$, and $C_\chi = \max\big(L_\chi,\, \frac{L_{\chi'} + L_\chi^2}{8}\big)$ (check `S6.1`). Note that $\chi \in C^1([0, \infty))$ is nondecreasing with $0 \le \chi \le 1$, $0 \le \chi' \le L_\chi$ (since $6t(1 - t) \le 3/2$ on $[0, 1]$), and $\chi'$ is $L_{\chi'}$-Lipschitz (since $|6(1 - 2t)| \le 6$ on $[0, 1]$ and $\chi'(u_0) = \chi'(u_1) = 0$). Likewise, $\rho \in C^1([0, \infty))$ (matching values and derivatives at $\beta / 2$ and $u_2$; check `S6.1`), with $\rho'$ nonincreasing, $0 \le \rho' \le 1$, and $\rho'$ Lipschitz with constant $8 / \beta$. In particular, $\rho$ is nondecreasing and concave on $[0, \infty)$ with $\rho(0) = 0$ and $\rho(1) = \frac{9}{16}\beta$ (since $u_2 < \beta < 1$), so $\frac{9}{16}\beta u \le \rho(u) \le \min(u, \frac{9}{16}\beta)$ for all $u \in [0, 1]$. Furthermore, for any $f \in C^1([0, \infty))$ whose derivative is $L'$-Lipschitz and any $a, b \ge 0$ with $\bar u = (a + b)/2$, writing $f(a) - f(\bar u) - f'(\bar u)(a - \bar u) = \int_{\bar u}^a (f'(t) - f'(\bar u))\, dt \ge -\frac{L'}{2}(a - \bar u)^2$, doing the same for $b$, and averaging yields

$$
f\left(\frac{a + b}{2}\right) - \frac{f(a) + f(b)}{2} \le \frac{L'}{8} (a - b)^2. \tag{48}
$$

Fix a base scale $n_0 \in M_1 m_0 \mathbb{N}$, and put $s_j = 2^j n_0$ for $j \ge 0$ and $r_{\min} = n_0 / M_1 = s_{K_1} / M_2 \in m_0 \mathbb{N}$. For each $j \ge 0$ and $x \in \mathbb{Z}$, define

$$
q_j(x) = \chi\big(h(x - s_j, x)\big)\, \chi\big(h(x, x + s_j)\big),
$$

$$
A_j(x) = \Big\{h(x - 2 s_j, x - s_j) > \frac{u_0}{2},\;\; \frac{u_0}{2} < h(x - s_j, x) < \frac{3\beta}{4},\;\; h(x, x + s_j) > \frac{u_0}{2}\Big\},
$$

$$
\tau_j(x) = \frac{1}{2}\big(q_j(x) - q_j(x - s_j)\big)\, \mathbf{1}_{A_j(x)}, \qquad \widetilde\Delta_j(x) = q_{j+1}(x) - q_j(x) - \big(\tau_j(x + s_j) - \tau_j(x)\big). \tag{49}
$$

**Lemma 6.3 (Two-sided potential bound).** *Assume $M \ge M_0$, let $n_0 \in M_1 m_0 \mathbb{N}$ satisfy $s_{K_1} = 2^{K_1} n_0 \ge \frac{1}{2} \cdot 10^{100}$, and let $J \ge K_1 + 1$ be an integer. Put $N = s_J$ and*

$$
c_{\mathrm{exc}, 1} = \frac{36 C_{\mathrm{br}} R_1^2}{\zeta_1^3}, \qquad c_{\mathrm{mid}, \mathrm{ii}} = \frac{9 \cdot 256 B^2 C_{\mathrm{br}}}{(\zeta')^2 \beta}, \qquad c_{\mathrm{mid}, \mathrm{i}} = \frac{9 \cdot 128 C_{\mathrm{br}}}{\beta},
$$

$$
c_q = 2 c_{\mathrm{exc}, 1} + 2 c_{\mathrm{mid}, \mathrm{ii}} + 2 C_\chi c_{\mathrm{mid}, \mathrm{i}}.
$$

*Then*

$$
\sum_{\nu = 0}^{J - 2} \mathbb{E}\big[(\widetilde\Delta_\nu(0))_-\big] \le \frac{1}{u_0}\, e_{s_{K_1}} + c_q\, e_N \big(e_N + M^{-\sigma_{\mathrm{br}} B r_{\min}}\big). \tag{50}
$$

*Proof.* Since $r_{\min} = s_{K_1} / M_2 \ge \frac{1}{2} \cdot 10^{100} / M_2$, check `S6.3` certifies that $\delta_H / r_{\min} < \frac{1}{4} \min(\zeta_1, \zeta_2, \zeta')$, $B r_{\min} > 200$, $\sigma_{\mathrm{br}} B r_{\min} > 1$, and $M^{-\sigma_{\mathrm{br}} B r_{\min}} \le M^{-1} \le M_0^{-1} < \min(\frac{1}{2}, \frac{1}{2}\min(\zeta_1, \zeta_2, \beta / 64))$.

Fix $j \in \{0, \dots, J - 2\}$, put $s = s_j$, $r_1 = s / M_1 = 2^j r_{\min} \in m_0 \mathbb{N}$, and $r' = s / B = 64 r_1 \in m_0 \mathbb{N}$. Apply Lemma 6.1 to the grid $[-2s, 2s]$ with $x_0 = -2s$, step $r_1$, and $R = R_1 = 4 M_1$, obtaining the event $\mathrm{Exc}_{1, j}$, and let $\mathrm{Mid}_{\mathrm{ii}}(s)$ be the event of Lemma 6.2. Write $J_L = J(-2s, 0)$, $V_L = V(-2s, 0)$, $J_R = J(0, 2s)$, and $V_R = V(0, 2s)$. We claim that pointwise on $\mathbb{T}^2$,

$$
(\widetilde\Delta_j(0))_+ \le 2\, \mathbf{1}_{\mathrm{Exc}_{1, j}} + 2\, \mathbf{1}_{\mathrm{Mid}_{\mathrm{ii}}(s)} + C_\chi (J_L + V_L + J_R + V_R)\, \mathbf{1}_{\mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)}. \tag{51}
$$

Since $q_{j+1}(0), q_j(0) \in [0, 1]$ and $|\tau_j(0)|, |\tau_j(s)| \le 1/2$, we always have $\widetilde\Delta_j(0) \le 2$, which covers $z \in \mathrm{Exc}_{1, j}$. Assume $z \notin \mathrm{Exc}_{1, j}$.

*Case (a) of Lemma 6.1.* If all grid subintervals satisfy $h \ge \frac{1}{4} - \frac{\beta}{128} > u_2 > u_1$ (check `S6.2`), then $q_j(-s) = q_j(0) = q_j(s) = q_{j+1}(0) = 1$, giving $\tau_j(0) = \tau_j(s) = 0$ and $\widetilde\Delta_j(0) = 0$. Otherwise we are in the second alternative of case (a), with $h_0 < 1/4$ and $|h(I) - h_0| \le \beta / 128$ for all grid subintervals $I \subset [-2s, 2s]$. If $h_0 \ge u_1 + \beta / 128$, all grid subintervals have $h \ge u_1$ and again $\widetilde\Delta_j(0) = 0$. If $h_0 \le u_0 - \beta / 128$, then all grid subintervals have $h \le u_0$, so all four $q$-values vanish and $\widetilde\Delta_j(0) = 0$. In the remaining range $u_0 - \beta / 128 < h_0 < u_1 + \beta / 128 < 1/4$ (check `S6.2`), every grid subinterval $I \subset [-2s, 2s]$ satisfies $h(I) \in (u_0 - \beta / 64,\, u_1 + \beta / 64) \subset (u_0 / 2,\, 3\beta / 4) \subset [\beta / 32,\, 3\beta / 4]$ (check `S6.2`). Since $r' = 64 r_1$, every $y_t = t r'$ ($0 \le t \le 2B$) is a grid point in $[0, 2s]$, and for $1 \le t \le 2B - 1$ we have $J'_t = h(y_{t-1}, y_{t+1}) - \frac{1}{2}(h'_{t-1} + h'_t) \le (h_0 + \beta / 128) - (h_0 - \beta / 128) = \beta / 64$. Thus $z \in \mathcal{M}_s$, and both $A_j(0)$ and $A_j(s)$ hold. If $z \in \mathrm{Mid}_{\mathrm{ii}}(s)$, then $\widetilde\Delta_j(0) \le 2$ suffices. Otherwise $z \in \mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)$. Put $c_1' = \chi(h(-2s, -s))$, $c_2' = \chi(h(-s, 0))$, $c_3' = \chi(h(0, s))$, and $c_4' = \chi(h(s, 2s))$. Because $\mathbf{1}_{A_j(0)} = \mathbf{1}_{A_j(s)} = 1$, we have $q_j(0) + \tau_j(s) - \tau_j(0) = \frac{1}{2}(q_j(-s) + q_j(s)) = \frac{1}{2}(c_1' c_2' + c_3' c_4')$. By (48) and $L_\chi$-Lipschitz continuity of $\chi$,

$$
\chi(h(-2s, 0)) \le \frac{c_1' + c_2'}{2} + L_\chi J_L + \frac{L_{\chi'}}{8} V_L, \qquad \chi(h(0, 2s)) \le \frac{c_3' + c_4'}{2} + L_\chi J_R + \frac{L_{\chi'}}{8} V_R.
$$

Since $\chi(h(0, 2s)) \in [0, 1]$ and $\frac{1}{2}(c_1' + c_2') \in [0, 1]$, it follows that $q_{j+1}(0) - \frac{c_1' + c_2'}{2} \frac{c_3' + c_4'}{2} \le L_\chi(J_L + J_R) + \frac{L_{\chi'}}{8}(V_L + V_R)$. By the algebraic identity (check `S6.1`)

$$
\frac{c_1' + c_2'}{2} \cdot \frac{c_3' + c_4'}{2} - \frac{c_1' c_2' + c_3' c_4'}{2} = \frac{(c_1' - c_2')^2 + (c_3' - c_4')^2}{8} - \frac{1}{2}\left(\frac{c_1' + c_2'}{2} - \frac{c_3' + c_4'}{2}\right)^2 \le \frac{L_\chi^2}{8}(V_L + V_R),
$$

adding the two estimates yields $\widetilde\Delta_j(0) \le L_\chi(J_L + J_R) + \frac{L_{\chi'} + L_\chi^2}{8}(V_L + V_R) \le C_\chi(J_L + V_L + J_R + V_R)$, proving (51) in case (a).

*Case (b) of Lemma 6.1.* Let $[a_*, b_*] \subset [-2s, 2s]$ be the slow core, so $\beta B r_1 = \beta s / 64$. Applying the final statement of Lemma 6.1(b) with $L = s = 64 B r_1$ at $w = 0$ and $w = s$ shows that both $A_j(0)$ and $A_j(s)$ fail, so $\tau_j(0) = \tau_j(s) = 0$ and $\widetilde\Delta_j(0) = q_{j+1}(0) - q_j(0)$. We show $q_{j+1}(0) \le q_j(0)$. If $0 \le a_*$, then $h(-2s, 0) \le D(-2s, a_*) / (2s) \le \beta / 128 < u_0$, so $q_{j+1}(0) = 0 \le q_j(0)$. If $b_* \le 0$, then symmetrically $h(0, 2s) \le \beta / 128 < u_0$ and $q_{j+1}(0) = 0 \le q_j(0)$.

Assume $a_* < 0 < b_*$. We prove $\chi(h(-2s, 0)) \le \chi(h(-s, 0))$. Put $x = \min(s, -a_*) \in (0, s]$, so $-x = \max(-s, a_*)$ is a grid point in $[a_*, 0] \subset [a_*, b_*]$. If $x \ge \frac{7}{16} s$, then (18) and (44) give

$$
h(-s, 0) \ge \frac{D(-x, 0)}{s} \ge \left(\frac{15}{16} \cdot \frac{7}{16} - \frac{3}{64}\right) \beta > u_1
$$

(check `S6.2`), so $\chi(h(-s, 0)) = 1 \ge \chi(h(-2s, 0))$. If instead $x < \frac{7}{16} s$, then $a_* = -x \in (-\frac{7}{16} s, 0)$, so $a_* - (-s) = s - x > \frac{9}{16} s$. By (19),

$$
(-2s \mid -s)_{a_*} \ge W(-s, a_*) - D(-2s, a_*) \ge \left((1 - \epsilon) \frac{9}{16} - \frac{\beta}{64}\right) s > \frac{7}{16} s
$$

(check `S6.2`), whereas $(-2s \mid 0)_{a_*} \le g(a_*, 0) \le x < \frac{7}{16} s$. Lemma 2.5 at $a_*$ gives $(-s \mid 0)_{a_*} \ge \min((-s \mid -2s)_{a_*},\, (-2s \mid 0)_{a_*}) - \delta_H = (-2s \mid 0)_{a_*} - \delta_H$. By (18) and $D(-s, a_*) \ge 0$,

$$
D(-2s, 0) = D(-2s, a_*) + D(a_*, 0) + 2(-2s \mid 0)_{a_*} \le \frac{\beta}{64} s + D(-s, 0) + 2\delta_H.
$$

Dividing by $2s$ and using $\delta_H / s \le \delta_H / r_1 \le \zeta_1 / 4 < \beta / 128$ and $\beta / 128 + \beta / 128 < u_0 / 2$ (check `S6.2`), we obtain $h(-2s, 0) < \frac{1}{2} h(-s, 0) + \frac{u_0}{2} \le \max(u_0, h(-s, 0))$. Since $\chi$ is nondecreasing and vanishes on $[0, u_0]$, this implies $\chi(h(-2s, 0)) \le \chi(h(-s, 0))$. By the exact same argument on $[0, 2s]$ with $y = \min(s, b_*)$ (using the second inequality of (19) on $b_* < s < 2s$ and Lemma 2.5 at $b_*$ for $(s, 2s, 0)$), we have $\chi(h(0, 2s)) \le \chi(h(0, s))$. Multiplying gives $q_{j+1}(0) \le q_j(0)$, so $(\widetilde\Delta_j(0))_+ = 0$, completing the proof of (51).

Now take expectations in (51) and sum over $j = 0, \dots, J - 2$. Apply (43) to $\mathrm{Exc}_{1, j}$, (46) to $\mathrm{Mid}_{\mathrm{ii}}(s_j)$, and (47) separately to $J_L + V_L$ and $J_R + V_R$ (each supported in $[-2s_j, 2s_j]$). For $0 \le j \le J - 2$, each of $2 r_{1, j} = 2 s_j / M_1$, $2 r'_j = 2 s_j / B$, and $2 s_j$ divides $N = s_J$ (with $2 r_{1, J-2} = s_{J-1}/M_1$, $2 r'_{J-2} = s_{J-1}/B$, and $2 s_{J-2} = s_{J-1}$), so Lemma 3.2(3) bounds $e_{2 r_{1, j}}, e_{r'_j} \le e_N$, and Lemma 3.6 bounds each of the three dyadic sums of $\mathbb{E}[J + V]$ by $9 e_N$. Moreover, putting $\alpha_0 = M^{-\sigma_{\mathrm{br}} B r_{\min}} \le 1/2$ and using $r'_j \ge r_{1, j} = 2^j r_{\min}$ and $2^j \ge j + 1$,

$$
\sum_{j=0}^{J-2} M^{-\sigma_{\mathrm{br}} B r'_j} \le \sum_{j=0}^{J-2} M^{-\sigma_{\mathrm{br}} B r_{1, j}} \le \sum_{j=0}^\infty \alpha_0^{j+1} \le 2 \alpha_0 \le 9 \alpha_0. \tag{52}
$$

Hence each factor $\sum_j (\mathbb{E}[J + V] + M^{-\sigma_{\mathrm{br}} B r}) \le 9(e_N + \alpha_0)$, giving $\sum_{j=0}^{J-2} \mathbb{E}[(\widetilde\Delta_j(0))_+] \le c_q e_N (e_N + \alpha_0)$. Finally, by $f_k$-invariance of $m$, $\mathbb{E}[\tau_j(s_j)] = \mathbb{E}[\tau_j(0)]$, so $\mathbb{E}[\widetilde\Delta_j(0)] = \mathbb{E}[q_{j+1}(0)] - \mathbb{E}[q_j(0)]$. Summing over $j = 0, \dots, J - 2$ yields

$$
\sum_{\nu = 0}^{J - 2} \mathbb{E}\big[(\widetilde\Delta_\nu(0))_-\big] = \mathbb{E}[q_0(0)] - \mathbb{E}[q_{J-1}(0)] + \sum_{j=0}^{J-2} \mathbb{E}\big[(\widetilde\Delta_j(0))_+\big].
$$

Since $q_{J-1}(0) \ge 0$ and $q_0(0) \le \mathbf{1}_{\{h(0, s_0) > u_0\}} \le h(0, s_0) / u_0$, we have $\mathbb{E}[q_0(0)] \le e_{s_0} / u_0 \le e_{s_{K_1}} / u_0$ (as $s_0 \mid s_{K_1}$), proving (50). $\square$

**Proposition 6.4 (Balance inequality across scales).** *Assume $M \ge M_0$, let $n_0 \in M_1 m_0 \mathbb{N}$ satisfy $s_{K_1} = 2^{K_1} n_0 \ge \frac{1}{2} \cdot 10^{100}$, and let $J \ge K_1$ be an integer. Put $N = s_J$. Then*

$$
e_N \le C_{\mathrm{bal}}\, e_{s_{K_1}} + \frac{C_{\mathrm{rem}}}{s_{K_1}} + \frac{1}{4}\, e_N + C_{\mathrm{quad}}\, e_N^2. \tag{53}
$$

*Proof.* If $J = K_1$, then $e_N = e_{s_{K_1}} \le C_{\mathrm{bal}} e_{s_{K_1}}$ trivially. Assume $J \ge K_1 + 1$. For each $j \ge K_1 - 1$, write $J_j = J(-s_j, s_j)$, $V_j = V(-s_j, s_j)$, and $T_j = J_j\, \mathbf{1}_{\{h(-s_j, s_j) \le \beta / 4\}} \ge 0$. For $j \in \{K_1, \dots, J - 1\}$, put

$$
G_j = \rho\big(h(-s_j, s_j)\big) - \frac{1}{2}\rho\big(h(-s_j, 0)\big) - \frac{1}{2}\rho\big(h(0, s_j)\big), \qquad H_j = \Big\{h(-s_j, s_j) > \frac{\beta}{8},\; \min\big(h(-s_j, 0), h(0, s_j)\big) < u_2\Big\}.
$$

Because $\rho$ is nondecreasing, concave, and bounded in $[0, \frac{9}{16}\beta]$, and $h(-s_j, s_j) \ge \frac{1}{2}(h(-s_j, 0) + h(0, s_j))$, we have $0 \le G_j \le \frac{9}{16}\beta$. Also, since $\rho$ is $1$-Lipschitz and $\rho'$ is $(8/\beta)$-Lipschitz, (48) and $\beta < 1$ give $G_j \le J_j + \frac{1}{\beta} V_j \le \frac{1}{\beta}(J_j + V_j)$.

*Step 1 (Truncation of small-shortfall jumps).* We claim that for every $j \in \{K_1, \dots, J - 1\}$,

$$
G_j + T_j - T_{j-1} \le \frac{4 \delta_H}{s_j} + 2 G_j\, \mathbf{1}_{H_j}. \tag{54}
$$

- If $h(-s_j, s_j) \le \beta / 8$, then $D(-s_j, s_j) \le \frac{\beta}{4} s_j$. Hence $h(-s_j, 0), h(0, s_j) \le \beta / 4 < \beta / 2$, so $\rho$ is the identity on all three arguments and $G_j = J_j = T_j$. Also $D(-s_{j-1}, s_{j-1}) \le D(-s_j, s_j) \le \frac{\beta}{4} (2 s_{j-1})$, so $h(-s_{j-1}, s_{j-1}) \le \beta / 4$ and $T_{j-1} = J_{j-1}$. Apply Lemma 3.5(1) on $[-s_j, s_j]$ at $i = 0$ with $t = s_{j-1} = s_j / 2$: here $D_w \le D(-s_j, s_j) \le \frac{\beta}{4} s_j$, so $2 W(-t, 0) - 2 D_w$ and $2 W(0, t) - 2 D_w$ are both at least $(1 - \epsilon - \frac{\beta}{2}) s_j > \frac{\beta}{4} s_j \ge 2(-s_j \mid s_j)_0$ (check `S6.2`). Thus $2(-s_{j-1} \mid s_{j-1})_0 \ge 2(-s_j \mid s_j)_0 - 4\delta_H$. Dividing by $2 s_j = 4 s_{j-1}$ gives $T_j \le \frac{1}{2} T_{j-1} + \frac{2\delta_H}{s_j}$, and doubling gives $G_j + T_j - T_{j-1} \le 4\delta_H / s_j$.
- If $\beta / 8 < h(-s_j, s_j) \le \beta / 4$, then $h(-s_j, 0), h(0, s_j) \le 2 h(-s_j, s_j) \le \beta / 2 < u_2$, so $z \in H_j$ and $T_j = J_j = G_j$; since $T_{j-1} \ge 0$, $G_j + T_j - T_{j-1} \le 2 G_j \mathbf{1}_{H_j}$.
- If $h(-s_j, s_j) > \beta / 4$, then $T_j = 0$. If $z \in H_j$, then $G_j - T_{j-1} \le G_j \le 2 G_j \mathbf{1}_{H_j}$; if $z \notin H_j$, then $h(-s_j, 0), h(0, s_j), h(-s_j, s_j) \ge u_2$, so $G_j = 0$ and $G_j - T_{j-1} \le 0$.

This proves (54). Summing (54) over $j = K_1, \dots, J - 1$, using $T_{J-1} \ge 0$ and $\sum_{j=K_1}^{J-1} s_j^{-1} < 2 s_{K_1}^{-1}$, and taking expectations (with $\mathbb{E}[T_{K_1 - 1}] \le \mathbb{E}[J_{K_1 - 1}] = e_{s_{K_1}} - e_{s_{K_1 - 1}} \le e_{s_{K_1}}$ and $\frac{9}{16}\beta e_N \le \mathbb{E}[\rho(h(0, s_J))] = \mathbb{E}[\rho(h(0, s_{K_1}))] + \sum_{j=K_1}^{J-1} \mathbb{E}[G_j] \le e_{s_{K_1}} + \sum_{j=K_1}^{J-1} \mathbb{E}[G_j]$) gives, after dividing by $\frac{9}{16}\beta$,

$$
e_N \le \frac{32}{9\beta}\, e_{s_{K_1}} + \frac{128}{9\beta}\, \frac{\delta_H}{s_{K_1}} + \frac{32}{9\beta} \sum_{j = K_1}^{J - 1} \mathbb{E}\big[G_j\, \mathbf{1}_{H_j}\big]. \tag{55}
$$

*Step 2 (Bounding $G_j \mathbf{1}_{H_j}$).* Fix $j \in \{K_1, \dots, J - 1\}$, and put $s = s_j$, $j_1 = j - K_1 \ge 0$, $s_{j_1} = 2^{-K_1} s$, $r_2 = s / M_2 = s_{j_1} / M_1 = 2^{j - K_1} r_{\min} \in m_0 \mathbb{N}$, $r' = s / B = 64 \cdot 2^{K_1} r_2$, and $t = 2^{-k_t} s = 2^{K_1 - k_t} s_{j_1} \in m_0 \mathbb{N}$. By check `S6.3` (as in Lemma 6.3), Lemma 6.1 applies to $[-3s, 3s]$ with $x_0 = -3s$, step $r_2$, and $R = R_2 = 6 M_2$, yielding $\mathrm{Exc}_{2, j}$, and Lemma 6.2 applies at scale $s$. Define the closed event

$$
F_j = \bigcup_{r_0 \in [-2s, 2s] \cap r_2 \mathbb{Z}} \mathrm{Can}_{\delta_{\mathrm{can}}}(r_0, t).
$$

We claim that pointwise on $\mathbb{T}^2$,

$$
\begin{aligned}
G_j\, \mathbf{1}_{H_j} &\le \frac{9}{16}\beta \big(\mathbf{1}_{\mathrm{Exc}_{2, j}} + \mathbf{1}_{F_j} + \mathbf{1}_{\mathrm{Mid}_{\mathrm{ii}}(s)}\big) + \frac{1}{\beta}(J_j + V_j)\, \mathbf{1}_{\mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)} \\
&\quad + \frac{9}{16}\beta \cdot \frac{1}{M_1} \sum_{y \in [-2s, 2s] \cap r_2 \mathbb{Z}} \sum_{\nu = j - K_1}^{j - 1} (\widetilde\Delta_\nu(y))_-.
\end{aligned} \tag{56}
$$

Let $z \in H_j \setminus \mathrm{Exc}_{2, j}$ (otherwise (56) is immediate from $G_j \le \frac{9}{16}\beta$).

If case (a) of Lemma 6.1 holds, then since $\min(h(-s, 0), h(0, s)) < u_2 < \frac{1}{4} - \frac{\beta}{128}$ (check `S6.2`), we must have $h_0 < 1/4$ and $|h(I) - h_0| \le \beta / 128$ for all grid subintervals $I \subset [-3s, 3s]$. Because $h(-s, s) > \beta / 8$ and $\min(h(-s, 0), h(0, s)) < u_2$, every grid subinterval $I \subset [-3s, 3s]$ satisfies $h(I) \in (\beta / 8 - \beta / 64,\, u_2 + \beta / 64) \subset [\beta / 32,\, 3\beta / 4]$ (check `S6.2`). As $r_2 \mid r'$ and $[0, 2s] \subset [-3s, 3s]$, we also have $J'_u \le \beta / 64$ for $1 \le u \le 2B - 1$, so $z \in \mathcal{M}_s$. Using $G_j \le \frac{9}{16}\beta$ on $\mathrm{Mid}_{\mathrm{ii}}(s)$ and $G_j \le \frac{1}{\beta}(J_j + V_j)$ on $\mathcal{M}_s \setminus \mathrm{Mid}_{\mathrm{ii}}(s)$ gives (56).

Suppose instead that case (b) of Lemma 6.1 holds, with core $[a_*, b_*] \subset [-3s, 3s]$ and length $L := b_* - a_* \ge 0$. If $a_* \ge s$ or $b_* \le -s$, then $h(-s, s) \le \beta B r_2 / (2s) < \beta / 8$ (check `S6.2`), contradicting $z \in H_j$; thus $a_* < s$ and $b_* > -s$. If both $a_* \le -s$ and $b_* \ge s$, then (44) and $r_2 / s < 1 / M_1$ give $h(-s, 0), h(0, s) \ge \frac{15}{16}\beta - \frac{3\beta B r_2}{s} > (\frac{15}{16} - \frac{3}{64})\beta > u_2$ (check `S6.2`), again contradicting $z \in H_j$. Hence either $-s < a_* < s$ or $-s < b_* < s$.

- *Subcase (b1): $L < 3 s_{j_1}$.* Then $-s - 3 s_{j_1} < a_* \le b_* < s + 3 s_{j_1}$. Put $r_0 = a_* + r_2 \lfloor L / (2 r_2) \rfloor \in [a_*, b_*] \cap r_2 \mathbb{Z}$. Since $1 + 3 \cdot 2^{-K_1} < 2$ and $1 + 3 \cdot 2^{-K_1} + 2^{-k_t} < 3$ (check `S6.2`), we have $r_0 \in [-2s, 2s] \cap r_2 \mathbb{Z}$ and $-3s \le r_0 - t < r_0 < r_0 + t \le 3s$. Also $r_0 - a_* \le L / 2$ and $b_* - r_0 \le (L + r_2) / 2$ (as $L / r_2 \in \mathbb{Z}_{\ge 0}$). By Lemma 3.2(2),

$$
D(-3s, r_0) \le D(-3s, a_*) + 2(r_0 - a_*) \le \beta B r_2 + 3 s_{j_1}, \qquad D(r_0, 3s) \le D(b_*, 3s) + 2(b_* - r_0) \le \beta B r_2 + 3 s_{j_1} + r_2.
$$

  Putting $D_w = \max(D(-3s, r_0), D(r_0, 3s))$ and using $4\delta_H \le \zeta_2 r_2 < r_2$ (check `S6.2`), we get

$$
2 D_w + 4\delta_H \le 6 s_{j_1} + (3 + 2\beta B) r_2 < \delta t
$$

  (check `S6.2`). Furthermore, by (18) and $h(-s, s) > \beta / 8$,

$$
2(-3s \mid 3s)_{r_0} = D(-3s, 3s) - D(-3s, r_0) - D(r_0, 3s) \ge \frac{\beta}{4} s - 2 D_w > \frac{\beta}{4} s - \big(6 s_{j_1} + (3 + 2\beta B) r_2\big) > 2t
$$

  (check `S6.2`). Lemma 3.5(1) therefore gives $z \in \mathrm{Can}_{\delta_{\mathrm{can}}}(r_0, t) \subset F_j$, proving (56).

- *Subcase (b2): $L \ge 3 s_{j_1}$.* Suppose first that $-s < a_* < s$, and set $Y_* = [a_* + s_{j_1}, a_* + 2 s_{j_1}] \cap r_2 \mathbb{Z}$. Since $s_{j_1} = M_1 r_2$, we have $\# Y_* = M_1 + 1 > M_1$. For every $y \in Y_*$:
  1. $-2s < -s + s_{j_1} < y < s + 2 s_{j_1} < 2s$ (check `S6.2`), so $y \in [-2s, 2s] \cap r_2 \mathbb{Z}$;
  2. $[y - s_{j_1}, y]$ and $[y, y + s_{j_1}]$ both lie in $[a_*, a_* + 3 s_{j_1}] \subset [a_*, b_*]$, so (44) gives $h(y - s_{j_1}, y), h(y, y + s_{j_1}) \ge (\frac{15}{16} - \frac{3}{64})\beta > \frac{3}{4}\beta > u_1$, whence $q_{j_1}(y) = 1$;
  3. $-3s < -2s < y - s \le a_* + 2 s_{j_1} - s < a_*$ (since $2 \cdot 2^{-K_1} < 1$), so Lemma 3.2(2) gives $h(y - s, y) \le (D(y - s, a_*) + 2(y - a_*)) / s \le (\beta B r_2 + 4 s_{j_1}) / s < u_0$ (check `S6.2`), whence $q_j(y) = 0$;
  4. for every $\nu \in \{j_1, \dots, j - 1\}$, we have $M_1 r_2 = s_{j_1} \le s_\nu \le s / 2$, so $y - 2 s_\nu \ge y - s > -3s$ and $y + 2 s_\nu \le y + s < 2s + 2 s_{j_1} < 3s$ (check `S6.2`). Thus the final statement of Lemma 6.1(b) with $L = s_\nu$ at $w = y$ and $w = y + s_\nu$ shows that $A_\nu(y)$ and $A_\nu(y + s_\nu)$ both fail, so $\tau_\nu(y) = \tau_\nu(y + s_\nu) = 0$ and $\widetilde\Delta_\nu(y) = q_{\nu + 1}(y) - q_\nu(y)$.

  Telescoping yields $1 = q_{j_1}(y) - q_j(y) = \sum_{\nu = j - K_1}^{j - 1} (-\widetilde\Delta_\nu(y)) \le \sum_{\nu = j - K_1}^{j - 1} (\widetilde\Delta_\nu(y))_-$ for every $y \in Y_*$. If instead $-s < b_* < s$, taking $Y_* = [b_* - 2 s_{j_1}, b_* - s_{j_1}] \cap r_2 \mathbb{Z}$ gives the exact same four properties by symmetry (with $b_* < y + s < 3s$, $h(y, y + s) \le (\beta B r_2 + 4 s_{j_1}) / s < u_0$, and $y - 2 s_\nu > -2s - 2 s_{j_1} > -3s$). Summing over $y \in Y_*$, dividing by $M_1 < \# Y_*$, extending to $[-2s, 2s] \cap r_2 \mathbb{Z}$, and using $G_j \le \frac{9}{16}\beta$ gives (56).

*Step 3 (Summing over scales).* Take expectations in (56), sum over $j = K_1, \dots, J - 1$, and insert into (55) (noting $\frac{32}{9\beta} \cdot \frac{9}{16}\beta = 2$).

- For $F_j$: $\#([-2s_j, 2s_j] \cap r_{2, j} \mathbb{Z}) = 4 M_2 + 1 < R_2$ (check `S6.2`), and $t_j = 2^{-k_t} s_j \ge 2^{-k_t} s_{K_1} > t_{\min}$ (check `S6.3`). By Theorem 5.14, $\mathbb{P}(F_j) \le R_2 C_{\mathrm{can}} e^{-\gamma_{\mathrm{can}} t_j}$. Put $y_0 = \gamma_{\mathrm{can}} 2^{-k_t} s_{K_1} > 1 > \log 2$ (check `S6.3`), so $e^{-y_0} < 1/2$ and $e^{-y_0} < 2 / y_0^2$ (since $e^{y_0} > y_0^2 / 2$). Using $2^{j - K_1} \ge j - K_1 + 1$,

$$
2 \sum_{j = K_1}^{J - 1} \mathbb{P}(F_j) \le 2 R_2 C_{\mathrm{can}} \sum_{\mu = 0}^\infty (e^{-y_0})^{\mu + 1} \le 4 R_2 C_{\mathrm{can}} e^{-y_0} \le \frac{8 R_2 C_{\mathrm{can}}}{y_0^2} \le \frac{1}{s_{K_1}},
$$

  since $s_{K_1} \ge \frac{1}{2} \cdot 10^{100}$ (check `S6.3`). Moreover, $\frac{128}{9\beta} \delta_H + 1 < C_{\mathrm{rem}}$ (check `S6.3`, using $\delta_H \le \log 2 / \log M_0$).
- For the potential sum: by $f_k$-invariance of $m$, $\mathbb{E}[(\widetilde\Delta_\nu(y))_-] = \mathbb{E}[(\widetilde\Delta_\nu(0))_-]$, and $(4 M_2 + 1) / M_1 \le 5 \cdot 2^{K_1}$ (check `S6.2`). Each $\nu \in \{0, \dots, J - 2\}$ belongs to $\{j - K_1, \dots, j - 1\}$ for at most $K_1$ values of $j \in \{K_1, \dots, J - 1\}$, so this contribution to (55) is at most $10 K_1 2^{K_1} \sum_{\nu = 0}^{J - 2} \mathbb{E}[(\widetilde\Delta_\nu(0))_-]$, bounded by Lemma 6.3.
- For $\mathrm{Exc}_{2, j}$, $\mathrm{Mid}_{\mathrm{ii}}(s_j)$, and $(J_j + V_j) \mathbf{1}_{\mathcal{M}_{s_j} \setminus \mathrm{Mid}_{\mathrm{ii}}(s_j)}$ (note $J_j + V_j$ is supported in $[-s_j, s_j] \subset [-2s_j, 2s_j]$): since $2 r_{2, J-1} = N / M_2$, $2 r'_{J-1} = N / B$, and $2 s_{J-1} = N$ all divide $N$, Lemmas 3.2(3), 3.6, 6.1, and 6.2 together with (52) (for $r_{2, j} = 2^{j - K_1} r_{\min}$ and $r'_j \ge r_{2, j}$) bound their combined contribution to (55) by $\big(2 c_{\mathrm{exc}, 2} + 2 c_{\mathrm{mid}, \mathrm{ii}} + \frac{32}{9\beta^2} c_{\mathrm{mid}, \mathrm{i}}\big) e_N (e_N + \alpha_0)$, where $c_{\mathrm{exc}, 2} = 36 C_{\mathrm{br}} R_2^2 / \zeta_2^3$ and $\alpha_0 = M^{-\sigma_{\mathrm{br}} B r_{\min}} \le M_0^{-1}$.

Collecting all terms gives

$$
e_N \le c_{\mathrm{bal}}^* \, e_{s_{K_1}} + \frac{C_{\mathrm{rem}}}{s_{K_1}} + c_{\mathrm{quad}}^* \, e_N (e_N + \alpha_0),
$$

where $c_{\mathrm{bal}}^* = \frac{32}{9\beta} + \frac{10 K_1 2^{K_1}}{u_0}$ and $c_{\mathrm{quad}}^* = 2 c_{\mathrm{exc}, 2} + 2 c_{\mathrm{mid}, \mathrm{ii}} + \frac{32}{9\beta^2} c_{\mathrm{mid}, \mathrm{i}} + 10 K_1 2^{K_1} c_q$. Check `S6.3` certifies that $c_{\mathrm{bal}}^* < C_{\mathrm{bal}}$, $c_{\mathrm{quad}}^* < C_{\mathrm{quad}}$, and $C_{\mathrm{quad}} M_0^{-1} < 1/4$, so $c_{\mathrm{quad}}^* \alpha_0 e_N \le \frac{1}{4} e_N$. This proves (53). $\square$

---

## 7. Bootstrap and proofs of Theorem 1.1 and Corollary 1.2

*Proof of Theorem 1.1.* For $k \ge 4/\pi$ ($K \ge 8$), the upper bound $h_m(f_k) \le \log(\pi k) + 1/k$ follows immediately from (10) and (11) in Proposition 2.2.

Now fix any real $k \ge k_0 = 10^{200}$. Then $K = 2\pi k \ge 2\pi k_0 > 6 M_0 > M_0 = 10^{200}$ (check `S7.1`) and $M = K + 4 > K > M_0$. Since $2^{K_1} M_1 m_0 < 10^{100} < \sqrt{K}$ (check `S6.3`), let $q \ge 0$ be the largest integer such that $2^{q + K_1} M_1 m_0 \le \sqrt{K}$, and set $n_0 = 2^q M_1 m_0 \in M_1 m_0 \mathbb{N}$ and $s_j = 2^j n_0$ ($j \ge 0$). By maximality of $q$,

$$
\frac{1}{2} \cdot 10^{100} < \frac{\sqrt{K}}{2} < s_{K_1} \le \sqrt{K},
$$

so $s_{K_1}^{-1} < 2 K^{-1/2}$. By Proposition 3.4, $e_{s_{K_1}} \le 5 \cdot 10^7 K^{-1/2}$.

Put $\theta = 10^{20} K^{-1/2}$. We prove by induction on $J \ge K_1$ that $e_{s_J} \le \theta$. For $J = K_1$, $e_{s_{K_1}} \le 5 \cdot 10^7 K^{-1/2} < \theta$. Assume $e_{s_{J-1}} \le \theta$ for some $J \ge K_1 + 1$. By Theorem 5.14, the hypothesis of Lemma 3.5(2) holds; since $s_{J-1} \ge s_{K_1} > \sqrt{K} / 2$, (22) yields

$$
e_{s_J} \le 4001\, e_{s_{J-1}} + \frac{C_{\mathrm{dbl}}}{s_{J-1}} \le \big(4001 \cdot 10^{20} + 2 C_{\mathrm{dbl}}\big) K^{-1/2} \le 5000\, \theta
$$

(check `S7.1`). Consequently, since $K \ge 2\pi k_0$,

$$
C_{\mathrm{quad}}\, e_{s_J} \le C_{\mathrm{quad}} \cdot 5000 \cdot 10^{20} (2\pi k_0)^{-1/2} < \frac{1}{4}
$$

(check `S7.1`). Applying Proposition 6.4 at $N = s_J$ gives

$$
e_{s_J} \le C_{\mathrm{bal}}\, e_{s_{K_1}} + \frac{C_{\mathrm{rem}}}{s_{K_1}} + \frac{1}{4}\, e_{s_J} + \frac{1}{4}\, e_{s_J}.
$$

Subtracting $\frac{1}{2} e_{s_J}$ and multiplying by $2$ yields

$$
e_{s_J} \le 2 C_{\mathrm{bal}}\, e_{s_{K_1}} + \frac{2 C_{\mathrm{rem}}}{s_{K_1}} \le \big(2 C_{\mathrm{bal}} \cdot 5 \cdot 10^7 + 4 C_{\mathrm{rem}}\big) K^{-1/2} \le 10^{20} K^{-1/2} = \theta
$$

(check `S7.1`), completing the induction.

For every $J \ge K_1$, Lemma 3.2(1) and $f_k$-invariance of $m$ give $s_J^{-1} \mathbb{E}[W(0, s_J)] \ge \mathbb{E}[\log_M \|A_0\|]$, so

$$
\frac{\log M}{s_J}\, \mathbb{E}[g(0, s_J)] = (\log M)\left(\frac{\mathbb{E}[W(0, s_J)]}{s_J} - e_{s_J}\right) \ge \mathbb{E}[\log \|A_0\|] - \theta \log M.
$$

Letting $J \to \infty$ and applying Proposition 2.2 gives $h_m(f_k) \ge \log(\pi k) - 10^{20} K^{-1/2} \log M$. For $k > 1$, the ratio $\frac{\log M}{\log k} = 1 + \frac{\log(2\pi + 4/k)}{\log k}$ is strictly decreasing in $k$ (its numerator is positive and strictly decreasing, while $\log k$ is positive and strictly increasing). Hence for all $k \ge k_0$,

$$
10^{20} K^{-1/2} \log M = \frac{10^{20}}{\sqrt{2\pi}} \frac{\log M}{\log k}\, k^{-1/2} \log k \le \frac{10^{20}}{\sqrt{2\pi}} \frac{\log(2\pi k_0 + 4)}{\log k_0}\, k^{-1/2} \log k \le 10^{20} k^{-1/2} \log k
$$

(check `S7.1`), establishing (3).

Since $\frac{d}{dk}(k^{-1/2} \log k) = k^{-3/2}(1 - \frac{1}{2}\log k) < 0$ for $k > e^2$ and $k_0 > e^2$ (check `S7.1`), we have $10^{20} k^{-1/2} \log k \le 10^{20} k_0^{-1/2} \log k_0 < 10^{-77}$ and $1/k \le 1/k_0 < 10^{-77}$ (check `S7.1`), so $|h_m(f_k) - \log(\pi k)| < 10^{-77}$. Also $1/k \le 1/k_0 < \log 2$ (check `S7.1`), so $h_m(f_k) \le \log(\pi k) + 1/k < \log(2\pi k) < \log M$. Finally, writing $\log M - \log(\pi k) = \log 2 + \log(1 + \frac{2}{\pi k}) \le \log 2 + \log(1 + \frac{2}{\pi k_0})$, check `S7.1` gives $\log(1 + \frac{2}{\pi k_0}) + 10^{-77} < 10^{-76}$, $\log 2 + 10^{-76} < 7/10$, and $\log(2\pi k_0 + 4) - 7/10 > 460$, which yields (4) for all $k \ge k_0$. $\square$

*Proof of Corollary 1.2.* Fix $k \ge k_0 = 10^{200}$, and keep the sequence $(s_J)_{J \ge K_1}$ and $\theta = 10^{20} K^{-1/2}$ from the proof of Theorem 1.1, so $e_{s_J} \le \theta$ for all $J \ge K_1$.

(1) For every $J \ge K_1$ and every $z \in \mathbb{T}^2$, Lemma 3.2(1) gives $W(0, s_J) \ge (1 - \epsilon) s_J$ and $0 \le h(0, s_J) \le 1$, whence $0 \le \big(1 - \epsilon - s_J^{-1} g(0, s_J)\big)_+ \le h(0, s_J) \le 1$. By Proposition 2.2, $s_J^{-1} g(0, s_J) \to \lambda_+(z) / \log M$ on $\Omega_k$ as $J \to \infty$. Since $1 - \epsilon = 499/500$ and $10^{20} / \sqrt{2\pi} < 4 \cdot 10^{19}$ (check `S7.1`), the bounded convergence theorem gives

$$
\int_{\Omega_k} \left(\frac{499}{500} - \frac{\lambda_+(z)}{\log M}\right)_+ dm(z) = \lim_{J \to \infty} \mathbb{E}\Big[\big(1 - \epsilon - s_J^{-1} g(0, s_J)\big)_+\Big] \le \theta \le 4 \cdot 10^{19}\, k^{-1/2}.
$$

For every $c \in [0, 499/500)$, Markov's inequality yields (5). Taking $c = 0$ gives $m\{z : \lambda_+(z) = 0\} \le \frac{4 \cdot 10^{19}}{499/500} k^{-1/2} \le 5 \cdot 10^{19} k^{-1/2} < 10^{-80}$, and taking $c = 1/2$ gives $m\{z : \lambda_+(z) < \frac{1}{2}\log M\} \le m\{z : \lambda_+(z) \le \frac{1}{2}\log M\} \le \frac{4 \cdot 10^{19}}{499/500 - 1/2} k^{-1/2} < 10^{-80}$ (check `S7.1`), so $m\{z : \lambda_+(z) \ge \frac{1}{2}\log M\} \ge 1 - 10^{-80}$.

(2) By Proposition 2.2, $\log M - \lambda_+(z) \ge 0$ on $\Omega_k$ and $\int_{\Omega_k} (\log M - \lambda_+(z))\, dm(z) = \log M - h_m(f_k)$. For every $c \in (0, 1)$, Markov's inequality and (4) give

$$
m\big\{z : \lambda_+(z) < c \log M\big\} \le \frac{\log M - h_m(f_k)}{(1 - c)\log M} < \frac{\log 2 + 10^{-76}}{(1 - c)\log M} < \frac{7/10}{(1 - c)\log M},
$$

proving (6). $\square$

---

## References

1. Ya. B. Pesin, "Characteristic Lyapunov exponents and smooth ergodic theory," *Russian Mathematical Surveys* 32 (1977), no. 4, 55–114, DOI: `10.1070/RM1977v032n04ABEH001639`. (Published; sole logical citation, invoked in Proposition 2.2.)
2. S. Slijepčević, "Positivity of metric entropy of the standard map at large parameters," `arXiv:2611.09361v1` [math.DS], 6 November 2026, https://arxiv.org/abs/2611.09361. (Unrefereed preprint; cited strictly for context and methodological attribution, not invoked logically.)
3. OpenAI, "Positive Metric Entropy for the Standard Map at Large Parameters," OpenAI Math Release preprint, 23 September 2026, https://github.com/openai/math/blob/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026/paper.pdf. (Unrefereed preprint; cited strictly for context and methodological attribution, not invoked logically.)
4. P. Berger and D. Turaev, "On Herman's positive entropy conjecture," *Advances in Mathematics* 349 (2019), 1234–1288, DOI: `10.1016/j.aim.2019.04.002`; preprint `arXiv:1704.02473v2` [math.DS], https://arxiv.org/abs/1704.02473. (Cited strictly for historical context, not invoked logically; only the `arXiv:1704.02473v2` PDF was opened, not the journal copy.)
