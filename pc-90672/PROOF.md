# Poisson Level Statistics of the Quantum Sun Model for All $\alpha \in (0, 1/\sqrt{2})$ (PC-90672)

## 1. Model, Main Results, and Parameters

### 1.1. Model and notation

Fix an integer $n_B \ge 1$ and a deterministic self-adjoint matrix $H_B$ on $(\mathbb{C}^2)^{\otimes n_B}$. For each integer $n \ge n_B$, consider the Hilbert space $\mathcal{H}_n := (\mathbb{C}^2)^{\otimes n}$ equipped with the standard inner product $\langle \cdot, \cdot \rangle$ (conjugate-linear in the first argument and linear in the second). For $1 \le i \le n$, let $Z_i$ and $X_i$ denote the operators on $\mathcal{H}_n$ acting as the Pauli matrices
$$Z = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \qquad X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$
on the $i$-th tensor factor and as the identity on all other factors. Throughout, for $n_B \le m \le n$, we identify an operator $A$ on $\mathcal{H}_m$ with $A \otimes I_{2^{n-m}}$ on $\mathcal{H}_n$ when no confusion can arise; in particular, $H_B$ acts on spins $1, \dots, n_B$ and as the identity on spins $i > n_B$.

Let $(\Omega, \mathcal{F}, \mathbb{P})$ be a probability space carrying mutually independent random variables $\{h_i, g_i : i \ge n_B + 1\}$, each uniformly distributed on $[-1/2, 1/2]$, and write $\mathbb{E}$ for expectation with respect to $\mathbb{P}$. (Since the conclusion below depends only on the marginal law of $(h_i, g_i)_{n_B + 1 \le i \le n}$ for each $n$, taking all variables on a common probability space incurs no loss of generality.) For $m \ge n_B$, set $\mathcal{F}_m := \sigma(h_i, g_i : n_B + 1 \le i \le m)$, with $\mathcal{F}_{n_B} := \{\emptyset, \Omega\}$.

Fix a coupling parameter $\alpha \in (0, 1/\sqrt{2})$. Following De Roeck and Hannani [1, Section 1.2, Eq. (1)] and the problem statement [3], define for each $n \ge n_B$ the self-adjoint matrix
$$H_n := H_B + \sum_{i = n_B + 1}^{n} \bigl(h_i Z_i + \alpha^{i - n_B} g_i X_1 X_i\bigr), \tag{1.1}$$
with the empty sum equal to $0$ so that $H_{n_B} = H_B$. (Because $n_B \ge 1$, site $1$ is distinct from every $i \ge n_B + 1$, so $X_1$ and $X_i$ commute and $X_1 X_i$ is self-adjoint and unitary.)

**Assumption 1** ([1, Assumption 1, Eq. (4)]). Let $E_1^B, \dots, E_{2^{n_B}}^B$ be the eigenvalues of $H_B$ counted with multiplicity. Then
$$\Delta_-^B := \min_{1 \le i \neq j \le 2^{n_B}} |E_i^B - E_j^B| > 0, \qquad \Delta_+^B := \min_{1 \le i, j \le 2^{n_B}} |E_i^B + E_j^B| > 0.$$
(Since $n_B \ge 1$, we have $2^{n_B} \ge 2$, so the first minimum is over a nonempty set; the second minimum includes $i = j$, so $E_i^B \neq 0$ for all $i$.)

For any integer $N \ge 1$, write $[N] := \{1, \dots, N\}$. For a self-adjoint matrix $A$ on $\mathbb{C}^N$, denote its eigenvalues counted with multiplicity and listed in nondecreasing order by $E_1(A) \le E_2(A) \le \dots \le E_N(A)$. By Weyl's inequality, $|E_j(A) - E_j(B)| \le \|A - B\|_{\mathrm{op}}$ for all $j \in [N]$, so each $E_j(H_m)$ is a continuous function of $(h_i, g_i)_{n_B + 1 \le i \le m}$ and hence $\mathcal{F}_m$-measurable. Here $\|M\|_{\mathrm{op}}$ denotes the operator norm (largest singular value) and $\|M\|_2 := (\mathrm{Tr}(M^* M))^{1/2}$ denotes the Hilbert–Schmidt (Frobenius) norm.

Set
$$s := \frac{1}{\sqrt{12}}, \qquad w_n := s \cdot 2^{-n} \sqrt{2\pi n} \qquad (n \ge 1), \tag{1.2}$$
where $s^2 = \int_{-1/2}^{1/2} x^2\,dx = 1/12$ is the variance of $h_i$ [1, Eq. (6)]. For $n > n_B$ and any Borel function $f : \mathbb{R} \to [0, \infty)$, define
$$\xi_n(f) := \sum_{j = 1}^{2^n} f\!\left(\frac{E_j(H_n)}{w_n}\right). \tag{1.3}$$
Let $C_c^+(\mathbb{R})$ denote the set of continuous functions $\varphi : \mathbb{R} \to [0, \infty)$ with compact support.

For $\eta > 0$, denote the Cauchy (Poisson) kernel on $\mathbb{R}$ by
$$P_\eta(x) := \frac{\eta}{\pi (x^2 + \eta^2)},$$
which satisfies $\int_{\mathbb{R}} P_\eta(x)\,dx = 1$ and, for every $\delta > 0$,
$$\int_{|x| > \delta} P_\eta(x)\,dx = \frac{2}{\pi} \int_\delta^\infty \frac{\eta}{x^2 + \eta^2}\,dx \le \frac{2\eta}{\pi} \int_\delta^\infty \frac{dx}{x^2} = \frac{2\eta}{\pi \delta}. \tag{1.4}$$
For $v > 0$, denote the centered Gaussian density of variance $v$ by $\phi_v(x) := (2\pi v)^{-1/2} e^{-x^2 / (2v)}$. For $R > 0$, write $D(0, R) := \{z \in \mathbb{C} : |z| < R\}$ and $\overline{D(0, R)} := \{z \in \mathbb{C} : |z| \le R\}$. For a tuple $h = (h_{m+1}, \dots, h_{m+k})$ and $\sigma = (\sigma_{m+1}, \dots, \sigma_{m+k}) \in \{\pm 1\}^k$, write $\sigma \cdot h := \sum_{i=m+1}^{m+k} \sigma_i h_i$, and for $i \in \{m+1, \dots, m+k\}$ let $\sigma^{\oplus i} \in \{\pm 1\}^k$ denote the tuple obtained from $\sigma$ by replacing $\sigma_i$ with $-\sigma_i$.

### 1.2. Main results

**Theorem 1.1** (Poisson level statistics below the avalanche threshold). *For every $\alpha \in (0, 1/\sqrt{2})$, every integer $n_B \ge 1$, every deterministic self-adjoint matrix $H_B$ on $(\mathbb{C}^2)^{\otimes n_B}$ satisfying Assumption 1, and every $\varphi \in C_c^+(\mathbb{R})$,*
$$\lim_{n \to \infty} \mathbb{E}\bigl[\exp(-\xi_n(\varphi))\bigr] = \exp\!\left(-\int_{\mathbb{R}} \bigl(1 - e^{-\varphi(x)}\bigr)\,dx\right). \tag{1.5}$$

Theorem 1.1 resolves the full Task of PC-90672 in the affirmative and in particular establishes Milestone 1 (the same statement for $\alpha \in (0, 1/2)$). Milestone 2 (tail-spin localization (L) for $\alpha \in (0, 1/\sqrt{2})$) was proved separately in [2] and is neither reproved nor used here. Milestone 3 (failure of (P) or (L) for some $\alpha \in (0, 1)$ and some $H_B$ satisfying Assumption 1), the critical coupling $\alpha = 1/\sqrt{2}$, and the regime $\alpha \in (1/\sqrt{2}, 1)$ remain open.

The central spectral input to Theorem 1.1 is the following $L^1$ dissolution of resonances and anti-resonances at a scale strictly between $\alpha^{2m}$ and $2^{-m}$.

**Theorem 1.2** (Dissolution of resonances and anti-resonances). *Let $\alpha \in (0, 1/\sqrt{2})$, $n_B \ge 1$, and $H_B$ satisfy Assumption 1. Set $\eta_0 := \frac{1}{4}\log_2\!\bigl(\frac{1}{2\alpha^2}\bigr) > 0$ and $\gamma_m := 2^{-(1 + 2\eta_0)m}$. For $m \ge n_B$, define*
$$G_m := \Bigl\{a \in [2^m] : \min_{b \in [2^m] \setminus \{a\}} |E_a(H_m) - E_b(H_m)| > \gamma_m \;\text{ and }\; \min_{b \in [2^m]} |E_a(H_m) + E_b(H_m)| > \frac{\gamma_m}{8}\Bigr\}. \tag{1.6}$$
*Then*
$$\lim_{m \to \infty} \mathbb{E}\!\left[1 - \frac{|G_m|}{2^m}\right] = 0.$$

### 1.3. Parameter hierarchy and order of choices

Fix $\alpha \in (0, 1/\sqrt{2})$, $n_B \ge 1$, and $H_B$ satisfying Assumption 1 for the remainder of Sections 2–5. Since $0 < 2\alpha^2 < 1$, we have $\alpha^2 < 1/2$, hence $\frac{\alpha^2}{1 - \alpha^2} < 1$. Define
$$\eta_0 := \frac{1}{4}\log_2\!\left(\frac{1}{2\alpha^2}\right) > 0, \qquad \kappa_0 := \alpha^{-2 n_B} > 0, \tag{1.7}$$
so that $\alpha^2 = 2^{-(1 + 4\eta_0)}$ and, for all integers $m \ge n_B$ and $k \ge 1$,
$$\sum_{i = m + 1}^{m + k} \alpha^{2(i - n_B)} = \kappa_0 \alpha^{2m} \sum_{r = 1}^{k} \alpha^{2r} < \kappa_0 \alpha^{2m} \frac{\alpha^2}{1 - \alpha^2} < \kappa_0 \alpha^{2m}. \tag{1.8}$$
For every integer $m \ge 1$, define the four scales
$$\eta_m := 2^{-(1 + \frac{7}{2}\eta_0)m}, \quad \delta_m := 2^{-(1 + 3\eta_0)m}, \quad \gamma_m := 2^{-(1 + 2\eta_0)m}, \quad \tilde{\gamma}_m := 2^{-(1 + \eta_0)m}. \tag{1.9}$$
These satisfy $0 < \alpha^{2m} < \eta_m < \delta_m < \gamma_m < \tilde{\gamma}_m < 2^{-m} \le 1/2$, together with the exact identities
$$\begin{aligned}
\frac{\alpha^{2m}}{\eta_m} &= 2^{-\frac{1}{2}\eta_0 m}, & \frac{\eta_m}{\delta_m} &= 2^{-\frac{1}{2}\eta_0 m}, & \frac{\delta_m}{\tilde{\gamma}_m} &= 2^{-2\eta_0 m}, & \frac{\tilde{\gamma}_m}{\gamma_m} &= 2^{\eta_0 m}, \\
2^m \tilde{\gamma}_m &= 2^{-\eta_0 m}, & 2^m \gamma_m &= 2^{-2\eta_0 m}, & \frac{\alpha^{2m}}{\gamma_m} &= 2^{-2\eta_0 m}, & 2^m \alpha^{2m} &= 2^{-4\eta_0 m}.
\end{aligned} \tag{1.10}$$
Moreover, $\delta_{t+1}/\delta_t = 2^{-(1 + 3\eta_0)} < 1/2$, so $\sum_{t = j}^{\infty} \delta_t < 2\delta_j$ for every $j \ge 1$.

Define the analyticity radius and slope constant
$$R_m := \frac{1}{2}\, 2^{\frac{1}{2}\eta_0 m}, \qquad c_0 := \frac{1}{4}\eta_0 \ln 2 > 0. \tag{1.11}$$
Whenever $m \ge 12/\eta_0$, we have $\frac{1}{2}\eta_0 m \ge 6$, so $R_m \ge \frac{1}{2} \cdot 2^6 = 32 \ge 17$, and $\frac{1}{2}\eta_0 m - 1 \ge \frac{1}{4}\eta_0 m$ (since $\frac{1}{4}\eta_0 m \ge 3 \ge 1$), so
$$\ln R_m = \left(\frac{1}{2}\eta_0 m - 1\right)\ln 2 \ge c_0 m. \tag{1.12}$$
Because $\lim_{K \to \infty} (\ln K)/K = 0$, we fix an integer block size $K \ge 3$, depending only on $\alpha$, such that
$$\frac{9 \ln K}{c_0 K} \le \frac{1}{2}. \tag{1.13}$$
Since $K \ge 3$ and $\eta_0 > 0$, we have for every $m \ge 1$,
$$\gamma_{m + K} = 2^{-(1 + 2\eta_0)K} \gamma_m < 2^{-3} \gamma_m = \frac{\gamma_m}{8}. \tag{1.14}$$

For the final decoupling in Section 5, set
$$\varrho := \frac{1}{1 + 3\eta_0} \in (0, 1), \qquad m(n) := \lfloor \varrho n \rfloor, \qquad k(n) := n - m(n). \tag{1.15}$$
Since $\varrho n - 1 < m(n) \le \varrho n$, for every $n \ge 1$ we have $(1 - \varrho)n \le k(n) < (1 - \varrho)n + 1$, hence $n/k(n) \le (1 - \varrho)^{-1}$, $k(n)/n \to 1 - \varrho = \frac{3\eta_0}{1 + 3\eta_0} > 0$, and $m(n)/n \to \varrho$. Furthermore, for every $n \ge 1$ (with $m(n) \ge 1$ in (1.17)),
$$2^n \alpha^{2 m(n)} = 2^{n - (1 + 4\eta_0)m(n)} < 2^{1 + 4\eta_0}\, 2^{-\frac{\eta_0}{1 + 3\eta_0} n}, \tag{1.16}$$
$$\frac{w_n}{\gamma_{m(n)}} = s\sqrt{2\pi n}\, 2^{(1 + 2\eta_0)m(n) - n} \le s\sqrt{2\pi n}\, 2^{-\frac{\eta_0}{1 + 3\eta_0} n}. \tag{1.17}$$

We also record two elementary bounds on $\ln 2$ used below. From $\ln 2 = \ln\frac{1 + 1/3}{1 - 1/3} = 2\sum_{r=0}^\infty \frac{1}{(2r+1) 3^{2r+1}}$,
$$\frac{56}{81} = 2\!\left(\frac{1}{3} + \frac{1}{81}\right) < \ln 2 < \frac{2}{3}\sum_{r=0}^\infty \frac{1}{9^r} = \frac{3}{4}. \tag{1.18}$$

All parameter choices in the proof are strictly acyclic: $\alpha$ determines $\eta_0, c_0, K, \varrho$; $(\alpha, n_B)$ determines $\kappa_0$ and the constant $C_2$ of Lemma 2.3; $(\alpha, n_B, K)$ determines $C_4$ in Lemma 4.2. In Proposition 4.5, a given $\varepsilon \in (0, 1)$ determines $\ell$ and $Q = 2^{\ell+1}$ (hence $C_5$), then $M_0$, then for each residue class $m_0 = M_0 + r$ ($0 \le r < K$) a truncation threshold $L_0$, and we send $m = m_0 + jK \to \infty$ before sending $\varepsilon \downarrow 0$. The proof of Theorem 1.2 follows the same order with $Q = 1$ using Proposition 4.5.

### 1.4. Proof overview

For $\alpha \in [1/2, 1/\sqrt{2})$, the operator norm of the coupling $\alpha^{i - n_B} g_i X_1 X_i$ exceeds the level spacing $2^{-i}$, so Weyl's inequality cannot decouple tail spins or isolate eigenvalues. Instead, because $X_i$ flips spin $i$, the perturbation is strictly off-diagonal in the product eigenbasis of the uncoupled tail Hamiltonian, and the Hilbert–Schmidt norm of the Birman–Schwinger operator $T(z) = (H_0 - z)^{-1/2} V (H_0 - z)^{-1/2}$ is governed by $\alpha^{2i} \sum_{a,b} |\langle a | X_1 | b \rangle|^2 = \alpha^{2i} 2^m$ rather than $\alpha^i$.

1. **Section 2** proves a deterministic resolvent-trace bound $|\mathrm{Tr}(G(z) - G_0(z))| \le \frac{14}{\eta}\|T(z)\|_2^2$ by splitting the singular values of $T(z)$ at $1/2$, with no smallness assumption on $\|T(z)\|_2$. Averaging over the tail fields $h_i$ gives both a pointwise bound (for $k \ge 2$) of order $2^{m+k} \alpha^{2m} \ln^2(1 + k/\eta)$ and a one-step ($k = 1$) Cauchy-smoothed total variation bound, which converts via a self-contained greedy one-dimensional matching into a summable expected fraction of eigenvalues failing to match within $2\delta_j$.
2. **Section 3** proves almost-sure non-degeneracy and non-anti-degeneracy of $H_m$ from Assumption 1 using two explicit nonzero polynomials, and iterates the one-step matching from a fixed scale $\ell$ to show that at any sufficiently large $m_0$, all but an arbitrarily small expected fraction of eigenvalues of $H_{m_0}$ lie in $\gamma_{m_0}$-patches of size at most $Q = 2^{\ell+1}$.
3. **Section 4** adds spins in blocks of fixed length $K$ and writes $g = (g_{m+1}, \dots, g_{m+K}) = t u$ in $\ell^\infty$-polar coordinates, where $t = \|g\|_\infty$ has density $2K(2t)^{K-1}$ on $(0, 1/2]$ independently of $u \in \partial[-1, 1]^K$. On an event depending only on $H_m$ and $h_{m+1}, \dots, h_{m+K}$, the Birman–Schwinger bound keeps $H_{m+K}(t; u) - zI$ invertible on nested rectangular contours around a patch for all complex $|t| < 2 R_m$, with $R_m = \frac{1}{2} 2^{\frac{1}{2}\eta_0 m}$ exponentially large. Thus the Hankel discriminant of the patch eigenvalues (and, for anti-resonant singleton pairs, the sum of the two eigenvalues) is holomorphic on $D(0, 2 R_m)$ and bounded by $1$. A radial Poisson–Jensen estimate shows that $\mathbb{E}_t[\ln(1/|f(t)|)] \le \frac{9\ln K}{\ln R_m}\ln M$, so the expected logarithmic inverse discriminant grows by at most a factor $1 + \frac{9\ln K}{c_0 m}$ per $K$ steps. By (1.13), this accumulates to $O(m^{1/2})$, whereas any remaining non-singleton $\gamma_m$-patch (or anti-resonant pair at scale $\gamma_m/8$) contributes $\Omega(m)$. This yields Theorem 1.2.
4. **Section 5** splits at $m = \lfloor \varrho n \rfloor$, $k = n - m$. By (1.16) and Section 2, dropping the couplings of spins $m+1, \dots, n$ changes $\xi_n(\varphi)$ by $o(1)$ in $L^1$; by Theorem 1.2, restricting to $G_m$ also changes it by $o(1)$ in $L^1$. Bonferroni inequalities reduce (1.5) to factorial moments of fixed order $r$. Typical sign matrices are evaluated by a Fourier-inversion $r$-dimensional local central limit theorem together with a Fourier-inversion proof that the macroscopic density converges to $1$; atypical full-rank sign matrices are bounded by Hoeffding's inequality and an integer-minor density bound; rank-deficient sign matrices either vanish by (1.17) and the definition of $G_m$ (when one row is $\pm$ another) or are suppressed by $(3/4)^k$ because each dependent eigenvalue in $G_m$ is uniquely determined.

The entire proof is analytical and self-contained, using only standard linear algebra, complex analysis, measure theory, and probability. The companion script `verify.py` independently checks the explicit numerical constants, algebraic identities, and exponent relations (Section 6).

---

## 2. Birman–Schwinger Estimates and One-Step Eigenvalue Matching

**Lemma 2.1** (Deterministic Birman–Schwinger invertibility and trace bound). *Let $N \ge 1$ and let $H_0 \in \mathbb{C}^{N \times N}$ be self-adjoint with an orthonormal eigenbasis $\{e_1, \dots, e_N\}$ and eigenvalues $\lambda_1, \dots, \lambda_N \in \mathbb{R}$. For any $z \in \mathbb{C} \setminus \{\lambda_1, \dots, \lambda_N\}$, choose for each $j \in [N]$ a complex number $s_j$ with $s_j^2 = (\lambda_j - z)^{-1}$, and let $S \in \mathbb{C}^{N \times N}$ be the operator satisfying $S e_j = s_j e_j$ for all $j \in [N]$.*

*(a) For any matrix $W \in \mathbb{C}^{N \times N}$,*
$$\|S W S\|_2^2 = \sum_{j, l = 1}^{N} \frac{|\langle e_j, W e_l \rangle|^2}{|\lambda_j - z|\,|\lambda_l - z|}. \tag{2.1}$$
*If $\|S W S\|_2 < 1$, then $H_0 + W - zI$ is invertible.*

*(b) Suppose $V \in \mathbb{C}^{N \times N}$ is self-adjoint with $\langle e_j, V e_j \rangle = 0$ for all $j \in [N]$, and let $H := H_0 + V$. For every $z = E + i\eta$ with $E \in \mathbb{R}$ and $\eta > 0$, set $G_0 := (H_0 - zI)^{-1}$, $G := (H - zI)^{-1}$, and $T := S V S$. Then*
$$\bigl|\mathrm{Tr}(G - G_0)\bigr| \le \frac{14}{\eta}\,\|T\|_2^2. \tag{2.2}$$
*If in addition $\|T\|_2 \le 1/2$, then $|\mathrm{Tr}(G - G_0)| \le \frac{2}{\eta}\|T\|_2^2$.*

*Proof.* Since $s_j \neq 0$ for every $j$, $S$ is invertible, $S^2 = (H_0 - zI)^{-1}$, and $S^* e_j = \overline{s_j} e_j$. Thus $\langle e_j, S W S e_l \rangle = \langle S^* e_j, W S e_l \rangle = s_j s_l \langle e_j, W e_l \rangle$. Since $|s_j|^2 = |\lambda_j - z|^{-1}$, summing the squared moduli over $j, l \in [N]$ yields (2.1). Also $S(H_0 + W - zI)S = I + S W S$. For any $A \in \mathbb{C}^{N \times N}$ and $x \in \mathbb{C}^N$, Cauchy–Schwarz in the basis $\{e_j\}$ gives $\|A x\|^2 \le \|A\|_2^2 \|x\|^2$, so $\|A\|_{\mathrm{op}} \le \|A\|_2$. If $\|S W S\|_2 < 1$, then $\|S W S\|_{\mathrm{op}} < 1$, so $I + S W S$ is invertible (by the Neumann series $\sum_{r=0}^\infty (-S W S)^r$), and hence $H_0 + W - zI = S^{-1}(I + S W S)S^{-1}$ is invertible. This proves (a).

For (b), because $H_0$ and $H$ are self-adjoint and $\eta > 0$, every eigenvalue of $H_0$ and $H$ has distance at least $\eta$ from $z$. Hence $H_0 - zI$ and $H - zI$ are invertible, $\|G_0\|_{\mathrm{op}} \le \eta^{-1}$, $\|G\|_{\mathrm{op}} \le \eta^{-1}$, and $\|S\|_{\mathrm{op}} = \max_j |s_j| \le \eta^{-1/2}$. From $S(H - zI)S = I + T$ it follows that $I + T$ is invertible and $G = S(I + T)^{-1}S$.

Take a singular value decomposition $T = \sum_{l=1}^N \mu_l u_l v_l^*$ with $\mu_l \ge 0$ and orthonormal bases $\{u_l\}, \{v_l\}$ of $\mathbb{C}^N$ (where $(u_l v_l^*) x := \langle v_l, x \rangle u_l$). Split $T = T_1 + T_2$ with
$$T_1 := \sum_{l : \mu_l \le 1/2} \mu_l u_l v_l^*, \qquad T_2 := \sum_{l : \mu_l > 1/2} \mu_l u_l v_l^*.$$
Then $\|T_1\|_{\mathrm{op}} \le 1/2$ and $\|T_1\|_2^2 + \|T_2\|_2^2 = \sum_{l=1}^N \mu_l^2 = \|T\|_2^2$. For every $l$ with $\mu_l > 1/2$, we have $1 < 4\mu_l^2$ and $\mu_l < 2\mu_l^2$, so
$$\mathrm{rank}(T_2) = \#\{l \in [N] : \mu_l > 1/2\} \le 4\|T_2\|_2^2, \qquad \sum_{l : \mu_l > 1/2} \mu_l \le 2\|T_2\|_2^2.$$
Since $\|T_1\|_{\mathrm{op}} \le 1/2$, the Neumann series shows that $I + T_1$ is invertible with $\|(I + T_1)^{-1}\|_{\mathrm{op}} \le (1 - 1/2)^{-1} = 2$. Set $G_1 := S(I + T_1)^{-1}S$; then $\|G_1\|_{\mathrm{op}} \le \|S\|_{\mathrm{op}}^2 \|(I + T_1)^{-1}\|_{\mathrm{op}} \le 2/\eta$.

First, observe that
$$G - G_1 = S\bigl((I + T)^{-1} - (I + T_1)^{-1}\bigr)S = -S(I + T)^{-1} T_2 (I + T_1)^{-1} S,$$
so $\mathrm{rank}(G - G_1) \le \mathrm{rank}(T_2) \le 4\|T_2\|_2^2$, while $\|G - G_1\|_{\mathrm{op}} \le \|G\|_{\mathrm{op}} + \|G_1\|_{\mathrm{op}} \le 3/\eta$. For any matrix $A \in \mathbb{C}^{N \times N}$ with singular value decomposition $A = \sum_{l=1}^{\mathrm{rank}(A)} \nu_l x_l y_l^*$, we have $|\mathrm{Tr}(A)| = |\sum_l \nu_l \langle y_l, x_l \rangle| \le \sum_l \nu_l \le \mathrm{rank}(A)\|A\|_{\mathrm{op}}$. Therefore
$$\bigl|\mathrm{Tr}(G - G_1)\bigr| \le \frac{3}{\eta} \cdot 4\|T_2\|_2^2 = \frac{12}{\eta}\|T_2\|_2^2.$$

Second, from $(I + T_1)^{-1} - I = -T_1 + T_1^2 (I + T_1)^{-1}$ we obtain $G_1 - G_0 = -S T_1 S + S T_1^2 (I + T_1)^{-1} S$. By cyclicity of the trace and $S^2 = G_0$,
$$\mathrm{Tr}(S T S) = \mathrm{Tr}(S^2 V S^2) = \mathrm{Tr}(G_0^2 V) = \sum_{j = 1}^{N} (\lambda_j - z)^{-2} \langle e_j, V e_j \rangle = 0.$$
Hence $\mathrm{Tr}(S T_1 S) = -\mathrm{Tr}(S T_2 S) = -\mathrm{Tr}(G_0 T_2)$, and therefore
$$\bigl|\mathrm{Tr}(S T_1 S)\bigr| = \left|\sum_{l : \mu_l > 1/2} \mu_l \langle v_l, G_0 u_l \rangle\right| \le \|G_0\|_{\mathrm{op}} \sum_{l : \mu_l > 1/2} \mu_l \le \frac{2}{\eta}\|T_2\|_2^2.$$
For the remaining term, set $C := (I + T_1)^{-1} G_0$, so $\|C\|_{\mathrm{op}} \le 2/\eta$. By cyclicity of the trace and Cauchy–Schwarz for the Hilbert–Schmidt inner product,
$$\bigl|\mathrm{Tr}\bigl(S T_1^2 (I + T_1)^{-1} S\bigr)\bigr| = \bigl|\mathrm{Tr}(T_1 \cdot T_1 C)\bigr| \le \|T_1^*\|_2 \|T_1 C\|_2.$$
Since $\|T_1 C\|_2^2 = \mathrm{Tr}(T_1 C C^* T_1^*) = \sum_{j=1}^N \|C^* T_1^* e_j\|^2 \le \|C\|_{\mathrm{op}}^2 \|T_1^*\|_2^2 = \|C\|_{\mathrm{op}}^2 \|T_1\|_2^2$, this is at most $\frac{2}{\eta}\|T_1\|_2^2$. Combining the three bounds gives
$$\bigl|\mathrm{Tr}(G - G_0)\bigr| \le \frac{2}{\eta}\|T_1\|_2^2 + \frac{14}{\eta}\|T_2\|_2^2 \le \frac{14}{\eta}\|T\|_2^2.$$
When $\|T\|_2 \le 1/2$, every $\mu_l \le \|T\|_2 \le 1/2$, so $T_2 = 0$ and the bound reduces to $\frac{2}{\eta}\|T\|_2^2$. $\square$

For integers $m \ge n_B$ and $k \ge 1$, define the partially decoupled Hamiltonian and tail perturbation on $\mathcal{H}_{m+k}$ by
$$H_{m, k}^{(0)} := H_m + \sum_{i = m + 1}^{m + k} h_i Z_i, \qquad V_{m, k} := \sum_{i = m + 1}^{m + k} \alpha^{i - n_B} g_i X_1 X_i, \tag{2.3}$$
so that $H_{m+k} = H_{m, k}^{(0)} + V_{m, k}$. For a fixed realization of $H_m$ with an orthonormal eigenbasis $\{|a\rangle\}_{a=1}^{2^m}$ and eigenvalues $E_a = E_a(H_m)$, and for $\sigma \in \{\pm 1\}^k$, let $|\sigma\rangle \in (\mathbb{C}^2)^{\otimes k}$ be the standard $Z$-basis vector satisfying $Z_i |\sigma\rangle = \sigma_i |\sigma\rangle$ and $X_i |\sigma\rangle = |\sigma^{\oplus i}\rangle$ for $m + 1 \le i \le m + k$. Then $\{|a, \sigma\rangle := |a\rangle \otimes |\sigma\rangle\}$ is an orthonormal eigenbasis of $H_{m, k}^{(0)}$ with eigenvalues $E_a + \sigma \cdot h$, where $h = (h_{m+1}, \dots, h_{m+k})$. Writing $\langle \psi | A | \chi \rangle := \langle \psi, A \chi \rangle$, for any coefficients $\lambda_{m+1}, \dots, \lambda_{m+k} \in \mathbb{C}$ and $W = \sum_{i=m+1}^{m+k} \lambda_i X_1 X_i$, we have
$$\langle a, \sigma | W | b, \tau \rangle = \sum_{i = m + 1}^{m + k} \lambda_i \langle a | X_1 | b \rangle\, \mathbf{1}_{\{\tau = \sigma^{\oplus i}\}}.$$
Because $\sigma^{\oplus i} \neq \sigma$, every diagonal entry $\langle a, \sigma | W | a, \sigma \rangle$ vanishes. Because $\sigma^{\oplus i} \neq \sigma^{\oplus j}$ for $i \neq j$, at most one summand is nonzero for each pair $(\sigma, \tau)$. Thus, for every $z \notin \mathrm{spec}(H_{m, k}^{(0)})$, the operator $S$ of Lemma 2.1 for $H_{m, k}^{(0)}$ satisfies
$$\|S W S\|_2^2 = \sum_{i = m + 1}^{m + k} |\lambda_i|^2 \sum_{\sigma \in \{\pm 1\}^k} \sum_{a, b = 1}^{2^m} \frac{|\langle a | X_1 | b \rangle|^2}{|E_a + \sigma \cdot h - z|\,|E_b + \sigma^{\oplus i} \cdot h - z|}. \tag{2.4}$$
Since $X_1$ is self-adjoint and unitary ($X_1^2 = I$), $|\langle a | X_1 | b \rangle|^2 = |\langle b | X_1 | a \rangle|^2$, and by Parseval's identity,
$$\sum_{b = 1}^{2^m} |\langle a | X_1 | b \rangle|^2 = \|X_1 |a\rangle\|^2 = 1 \quad \forall a \in [2^m], \qquad \sum_{a, b = 1}^{2^m} |\langle a | X_1 | b \rangle|^2 = 2^m. \tag{2.5}$$

For two Borel probability measures $\nu_1, \nu_2$ on $\mathbb{R}$, write $d_{\mathrm{TV}}(\nu_1, \nu_2) := \sup_{B \in \mathcal{B}(\mathbb{R})} |\nu_1(B) - \nu_2(B)|$. If $\nu_1, \nu_2$ have Lebesgue densities $f_1, f_2$, then $\int_{\mathbb{R}} (f_1 - f_2)\,dE = 0$ implies $\int (f_1 - f_2)_+\,dE = \int (f_1 - f_2)_-\,dE = \frac{1}{2}\int |f_1 - f_2|\,dE$, so $d_{\mathrm{TV}}(\nu_1, \nu_2) = \frac{1}{2}\int_{\mathbb{R}} |f_1(E) - f_2(E)|\,dE$.

**Lemma 2.2** (Pointwise and energy-integrated expectations). *Let $m \ge n_B$.*

*(a) For any nonincreasing function $q : [0, \infty) \to [0, \infty)$, any $L > 0$, and any interval $I = [c - L, c + L] \subset \mathbb{R}$,*
$$\int_I q(|x|)\,dx \le 2 \int_0^L q(x)\,dx. \tag{2.6}$$
*In particular, for every $c \in \mathbb{R}$, $L > 0$, and $\eta > 0$,*
$$\int_{-L}^{L} \frac{du}{\sqrt{(u - c)^2 + \eta^2}} \le 2 \ln\!\left(1 + \frac{2L}{\eta}\right). \tag{2.7}$$

*(b) Let $k \ge 2$ and $z = E + i\eta$ with $E \in \mathbb{R}$ and $\eta > 0$. Write $G(z) := (H_{m+k} - zI)^{-1}$ and $G_0(z) := (H_{m, k}^{(0)} - zI)^{-1}$. Then*
$$\mathbb{E}\bigl[\bigl|\mathrm{Tr}(G(z) - G_0(z))\bigr|\bigr] \le \frac{7 \kappa_0}{\eta} \left(\ln\!\left(1 + \frac{k}{\eta}\right)\right)^2 2^{m + k} \alpha^{2m}. \tag{2.8}$$

*(c) For all $x, y \in \mathbb{R}$ with $d := |x - y|$ and all $\eta > 0$,*
$$\int_{\mathbb{R}} \frac{dE}{\sqrt{(E - x)^2 + \eta^2}\sqrt{(E - y)^2 + \eta^2}} \le \frac{12\bigl(1 + \ln(1 + d/\eta)\bigr)}{d + \eta}. \tag{2.9}$$
*Consequently, for $k = 1$, letting $\mu := 2^{-(m+1)} \sum_{j=1}^{2^{m+1}} \delta_{E_j(H_{m+1})}$ and $\mu_0 := 2^{-(m+1)} \sum_{j=1}^{2^{m+1}} \delta_{E_j(H_{m, 1}^{(0)})}$, we have for every $\eta > 0$,*
$$\mathbb{E}\bigl[d_{\mathrm{TV}}(\mu * P_\eta, \mu_0 * P_\eta)\bigr] \le \frac{21}{\pi \eta}\left(\ln\!\left(1 + \frac{1}{\eta}\right) + \frac{1}{2}\left(\ln\!\left(1 + \frac{1}{\eta}\right)\right)^2\right) \alpha^{2(m + 1 - n_B)}. \tag{2.10}$$

*Proof.* For (a), write $I_0 := [-L, L]$. Then $\mathrm{Leb}(I \setminus I_0) = 2L - \mathrm{Leb}(I \cap I_0) = \mathrm{Leb}(I_0 \setminus I)$. Since $q(|x|) \le q(L)$ on $I \setminus I_0$ and $q(|x|) \ge q(L)$ on $I_0 \setminus I$,
$$\int_I q(|x|)\,dx = \int_{I \cap I_0} q(|x|)\,dx + \int_{I \setminus I_0} q(|x|)\,dx \le \int_{I \cap I_0} q(|x|)\,dx + \int_{I_0 \setminus I} q(|x|)\,dx = 2\int_0^L q(x)\,dx.$$
Applying (2.6) to $x = u - c \in [-c - L, -c + L]$ and $q(x) = (x^2 + \eta^2)^{-1/2}$ gives
$$\int_{-L}^{L} \frac{du}{\sqrt{(u - c)^2 + \eta^2}} \le 2\int_0^L \frac{dx}{\sqrt{x^2 + \eta^2}} = 2\ln\!\left(\frac{L}{\eta} + \sqrt{1 + \frac{L^2}{\eta^2}}\right) \le 2\ln\!\left(1 + \frac{2L}{\eta}\right),$$
using $\frac{d}{dx}\ln(x + \sqrt{x^2 + \eta^2}) = (x^2 + \eta^2)^{-1/2}$ and $\sqrt{1 + w^2} \le 1 + w$ for $w = L/\eta \ge 0$.

For (b), $|\mathrm{Tr}(G(z) - G_0(z))|$ is a continuous nonnegative function of $(h_i, g_i)_{n_B+1 \le i \le m+k}$. By Tonelli's theorem, it suffices to fix any realization of $(h_i, g_i)_{n_B+1 \le i \le m}$ and of $(g_i)_{m+1 \le i \le m+k} \in [-1/2, 1/2]^k$ (so $H_m$ is deterministic and we may pick an orthonormal eigenbasis $\{|a\rangle\}$ of $H_m$) and average over $h = (h_{m+1}, \dots, h_{m+k}) \sim \mathrm{Unif}([-1/2, 1/2]^k)$. Fix $i \in \{m+1, \dots, m+k\}$, $\sigma \in \{\pm 1\}^k$, and $a, b \in [2^m]$. Write $Y := \sigma_i h_i$ and $R := \sum_{j \in \{m+1, \dots, m+k\} \setminus \{i\}} \sigma_j h_j$. Then $R$ and $Y$ are independent, $Y \sim \mathrm{Unif}[-1/2, 1/2]$, and since $k \ge 2$ we may pick $j_0 \neq i$ and write $R = \sigma_{j_0} h_{j_0} + R'$ with $R'$ independent of $h_{j_0}$, so $R$ has density $f_R(r) = \mathbb{P}(|r - R'| \le 1/2) \le 1$ supported on $[-(k-1)/2, (k-1)/2]$. Since $(\sigma \cdot h, \sigma^{\oplus i} \cdot h) = (R + Y, R - Y)$ and the inverse map $(u, v) \mapsto (\frac{u+v}{2}, \frac{u-v}{2})$ has Jacobian determinant $-1/2$, the pair $(\sigma \cdot h, \sigma^{\oplus i} \cdot h)$ has joint density bounded by $\frac{1}{2}\mathbf{1}_{[-k/2, k/2]^2}(u, v)$. By (2.7) with $L = k/2$,
$$\begin{aligned}
\mathbb{E}_h\!\left[\frac{1}{|E_a + \sigma \cdot h - z|\,|E_b + \sigma^{\oplus i} \cdot h - z|}\right]
&\le \frac{1}{2} \int_{-k/2}^{k/2} \frac{du}{\sqrt{(u + E_a - E)^2 + \eta^2}} \int_{-k/2}^{k/2} \frac{dv}{\sqrt{(v + E_b - E)^2 + \eta^2}} \\
&\le \frac{1}{2}\left(2\ln\!\left(1 + \frac{k}{\eta}\right)\right)^2 = 2\left(\ln\!\left(1 + \frac{k}{\eta}\right)\right)^2.
\end{aligned}$$
Here $\lambda_i = \alpha^{i - n_B} g_i$ satisfies $\lambda_i^2 \le \frac{1}{4}\alpha^{2(i - n_B)}$. Summing in (2.4) over $a, b \in [2^m]$ using (2.5), over $\sigma \in \{\pm 1\}^k$ ($2^k$ terms), and over $i$ using (1.8) gives
$$\mathbb{E}_h\bigl[\|S V_{m, k} S\|_2^2\bigr] \le \frac{1}{2}\left(\ln\!\left(1 + \frac{k}{\eta}\right)\right)^2 2^{m+k} \sum_{i = m + 1}^{m + k} \alpha^{2(i - n_B)} \le \frac{\kappa_0}{2}\left(\ln\!\left(1 + \frac{k}{\eta}\right)\right)^2 2^{m+k} \alpha^{2m}.$$
Multiplying by $14/\eta$ via Lemma 2.1(b) yields (2.8).

For (c), denote the left-hand side of (2.9) by $\mathcal{I}$. If $d \le 2\eta$, then $d + \eta \le 3\eta$, and Cauchy–Schwarz gives
$$\mathcal{I} \le \int_{\mathbb{R}} \frac{dE}{E^2 + \eta^2} = \frac{\pi}{\eta} \le \frac{3\pi}{d + \eta} \le \frac{12\bigl(1 + \ln(1 + d/\eta)\bigr)}{d + \eta},$$
since $3\pi < 12$. If $d > 2\eta$, translating $E$ by $(x + y)/2$ and using symmetry lets us assume $x = -d/2$ and $y = d/2$. The integrand is then even in $E$, so
$$\mathcal{I} = 2\int_0^d \frac{dE}{\sqrt{(E + d/2)^2 + \eta^2}\sqrt{(E - d/2)^2 + \eta^2}} + 2\int_d^\infty \frac{dE}{\sqrt{(E + d/2)^2 + \eta^2}\sqrt{(E - d/2)^2 + \eta^2}}.$$
On $[0, d]$, we have $\sqrt{(E + d/2)^2 + \eta^2} \ge d/2$, and substituting $u = E - d/2 \in [-d/2, d/2]$ with (2.7) ($L = d/2$, $c = 0$) bounds the first integral (before the factor $2$) by $\frac{2}{d} \cdot 2\ln(1 + d/\eta) = \frac{4}{d}\ln(1 + d/\eta)$. On $[d, \infty)$, we have $E + d/2 > E - d/2 \ge d/2$, so the second integral (before the factor $2$) is at most $\int_d^\infty (E - d/2)^{-2}\,dE = 2/d$. Hence $\mathcal{I} \le \frac{4}{d} + \frac{8}{d}\ln(1 + d/\eta) \le \frac{8}{d}(1 + \ln(1 + d/\eta))$. Since $d > 2\eta$, we have $d + \eta < \frac{3}{2}d$, so $\frac{8}{d} < \frac{12}{d + \eta}$, proving (2.9).

Now take $k = 1$ and $N := 2^{m+1}$. Since $\mathrm{Im}\bigl((E_j - E - i\eta)^{-1}\bigr) = \frac{\eta}{(E - E_j)^2 + \eta^2}$, the density of $\mu * P_\eta$ at $E$ is $\frac{1}{\pi N}\mathrm{Im}\,\mathrm{Tr}\,G(E + i\eta)$, and similarly for $\mu_0 * P_\eta$ with $G_0(E + i\eta)$. Thus
$$d_{\mathrm{TV}}(\mu * P_\eta, \mu_0 * P_\eta) = \frac{1}{2\pi N}\int_{\mathbb{R}} \bigl|\mathrm{Im}\,\mathrm{Tr}\bigl(G(E + i\eta) - G_0(E + i\eta)\bigr)\bigr|\,dE,$$
which is Borel measurable in $(h_i, g_i)_{n_B+1 \le i \le m+1}$ by joint continuity and Tonelli's theorem. Fix $(h_i, g_i)_{n_B+1 \le i \le m}$ and $g_{m+1} \in [-1/2, 1/2]$, and apply Lemma 2.1(b), (2.4), Tonelli's theorem, and (2.9):
$$\int_{\mathbb{R}} \bigl|\mathrm{Im}\,\mathrm{Tr}\bigl(G(E + i\eta) - G_0(E + i\eta)\bigr)\bigr|\,dE \le \frac{14}{\eta} \cdot \frac{\alpha^{2(m+1-n_B)}}{4} \sum_{\sigma \in \{\pm 1\}} \sum_{a, b = 1}^{2^m} |\langle a | X_1 | b \rangle|^2 \frac{12\bigl(1 + \ln(1 + d_{a,b,\sigma}/\eta)\bigr)}{d_{a,b,\sigma} + \eta},$$
where $d_{a,b,\sigma} := |E_a - E_b + 2\sigma h_{m+1}|$. The function $q(w) := \frac{1 + \ln(1 + w)}{1 + w}$ satisfies $q'(w) = \frac{-\ln(1 + w)}{(1 + w)^2} \le 0$ on $[0, \infty)$, so it is nonincreasing. Since $2\sigma h_{m+1} \sim \mathrm{Unif}[-1, 1]$, applying (2.6) with $L = 1$ and substituting $w = u/\eta$ and then $v = \ln(1 + w)$ gives
$$\begin{aligned}
\mathbb{E}_{h_{m+1}}\!\left[\frac{1 + \ln(1 + d_{a,b,\sigma}/\eta)}{d_{a,b,\sigma} + \eta}\right]
&= \frac{1}{2\eta}\int_{E_a - E_b - 1}^{E_a - E_b + 1} q(|u|/\eta)\,du \le \frac{1}{\eta}\int_0^1 q(u/\eta)\,du \\
&= \int_0^{1/\eta} \frac{1 + \ln(1 + w)}{1 + w}\,dw = \ln\!\left(1 + \frac{1}{\eta}\right) + \frac{1}{2}\left(\ln\!\left(1 + \frac{1}{\eta}\right)\right)^2.
\end{aligned}$$
Summing over $\sigma \in \{\pm 1\}$ and $a, b \in [2^m]$ yields $2 \cdot 2^m = N$ by (2.5), canceling $1/N$. Since $\frac{1}{2\pi} \cdot \frac{14}{4} \cdot 12 = \frac{21}{\pi}$, integrating over the remaining variables by Tonelli's theorem gives (2.10). $\square$

**Lemma 2.3** (Cauchy-smoothed total variation and greedy one-dimensional matching).

*(a) Let $\mu, \mu_0$ be Borel probability measures on $\mathbb{R}$, let $A \subset \mathbb{R}$ be finite, and let $\delta, \eta > 0$. For $r > 0$, set $A_r := \{x \in \mathbb{R} : \exists a \in A,\, |x - a| \le r\}$ (with $\emptyset_r := \emptyset$). Then*
$$\mu(A) - \mu_0(A_{2\delta}) \le d_{\mathrm{TV}}(\mu * P_\eta, \mu_0 * P_\eta) + \frac{4\eta}{\pi \delta}. \tag{2.11}$$

*(b) Let $N \ge 1$, let $a_1 \le \dots \le a_N$ and $b_1 \le \dots \le b_N$ be real numbers, and let $\tau > 0$. Define a partial map $\phi : [N] \to [N] \cup \{0\}$ inductively for $i = 1, \dots, N$ by setting $C_i := \{j \in [N] : |a_i - b_j| \le \tau \text{ and } j \notin \{\phi(i') : 1 \le i' < i\}\}$, $\phi(i) := \min C_i$ if $C_i \neq \emptyset$, and $\phi(i) := 0$ otherwise. Let $U := \{i \in [N] : \phi(i) = 0\}$. Then $\phi$ is a Borel-measurable function of $(a_1, \dots, a_N, b_1, \dots, b_N)$, its restriction to $[N] \setminus U$ is injective with $|a_i - b_{\phi(i)}| \le \tau$, and, with $\mu := \frac{1}{N}\sum_{i=1}^N \delta_{a_i}$ and $\mu_0 := \frac{1}{N}\sum_{j=1}^N \delta_{b_j}$, there exists a finite set $A \subset \mathbb{R}$ such that*
$$|U| \le N\bigl(\mu(A) - \mu_0(A_\tau)\bigr). \tag{2.12}$$

*(c) For each $j \ge n_B$, apply (b) with $\tau = 2\delta_j$ to $a_x = E_x(H_{j+1})$ ($x \in [2^{j+1}]$) and the $2^{j+1}$ values $E_a(H_j) + \mu h_{j+1}$ for $(a, \mu) \in [2^j] \times \{-1, +1\}$, ordered lexicographically by $(E_a(H_j) + \mu h_{j+1}, a, \mu)$. Writing $U^{(j)} \subseteq [2^{j+1}]$ for the resulting unmatched set, we have*
$$\mathbb{E}\!\left[\frac{|U^{(j)}|}{2^{j+1}}\right] \le C_2\, j^2\, 2^{-\frac{1}{2}\eta_0 j}, \tag{2.13}$$
*where $C_1 := (2 + \frac{7}{2}\eta_0)\ln 2$ and $C_2 := \frac{21}{\pi}\kappa_0(C_1 + \frac{1}{2}C_1^2) + \frac{4}{\pi}$.*

*Proof.* For (a), if $A = \emptyset$, the left-hand side is $0$ and the right-hand side is nonnegative. Otherwise $A_\delta$ and $A_{2\delta}$ are closed (finite unions of closed intervals). Set $q := \frac{\eta}{\pi \delta}$. For every $x \in A$, $[x - \delta, x + \delta] \subseteq A_\delta$, so (1.4) gives $\int_{A_\delta} P_\eta(y - x)\,dy \ge 1 - 2q$; integrating against $\mu$ yields $(\mu * P_\eta)(A_\delta) \ge (1 - 2q)\mu(A) \ge \mu(A) - 2q$. For every $x \notin A_{2\delta}$ and $y \in A_\delta$, the triangle inequality gives $|y - x| > \delta$, so $\int_{A_\delta} P_\eta(y - x)\,dy \le 2q$ by (1.4); integrating against $\mu_0$ yields $(\mu_0 * P_\eta)(A_\delta) \le \mu_0(A_{2\delta}) + 2q \mu_0(A_{2\delta}^c) \le \mu_0(A_{2\delta}) + 2q$. Subtracting the two inequalities gives
$$\mu(A) - \mu_0(A_{2\delta}) \le (\mu * P_\eta)(A_\delta) - (\mu_0 * P_\eta)(A_\delta) + 4q \le d_{\mathrm{TV}}(\mu * P_\eta, \mu_0 * P_\eta) + \frac{4\eta}{\pi \delta}.$$

For (b), injectivity on $[N] \setminus U$ and $|a_i - b_{\phi(i)}| \le \tau$ follow directly from the definition of $C_i$. For each $i$ and $j$, the set $\{\phi(i) = j\}$ is built inductively as a finite Boolean combination of the closed sets $\{|a_i - b_l| \le \tau\}$ and the sets $\{\phi(i') = l\}$ ($i' < i$), so $\phi$ is Borel measurable.

For $i \in [N]$, set $\mathcal{N}(i) := \{j \in [N] : |a_i - b_j| \le \tau\}$, and for $S \subseteq [N]$ set $\mathcal{N}(S) := \bigcup_{i \in S} \mathcal{N}(i)$. Define $S_0 := U$ and, for $t \ge 0$,
$$S_{t+1} := S_t \cup \bigl\{i' \in [N] \setminus U : \exists i \in S_t \text{ with } \phi(i') \in \mathcal{N}(i) \text{ and } i' < i\bigr\}.$$
We show by induction on $t \ge 0$ that every $j \in \mathcal{N}(S_t)$ equals $\phi(i')$ for some $i' \in S_{t+1} \setminus U$. For $t = 0$, if $i \in U$ and $j \in \mathcal{N}(i)$, then $C_i = \emptyset$ implies $j = \phi(i')$ for some $i' < i$; thus $i' \in S_1 \setminus U$. For $t \ge 1$, take $i \in S_t$ and $j \in \mathcal{N}(i)$. If $i \in S_{t-1}$, the induction hypothesis yields $i' \in S_t \setminus U \subseteq S_{t+1} \setminus U$. If $i \in S_t \setminus S_{t-1}$, then $i \notin U$, and by definition there exists $i_1 \in S_{t-1}$ with $i < i_1$ and $j_0 := \phi(i) \in \mathcal{N}(i_1)$. There are three cases:
- If $j < j_0$, then since $j \in \mathcal{N}(i)$ and $j_0 = \min C_i$, we have $j \notin C_i$, so $j = \phi(i')$ for some $i' < i$, giving $i' \in S_{t+1} \setminus U$.
- If $j = j_0$, then $j = \phi(i)$ with $i \in S_t \setminus U \subseteq S_{t+1} \setminus U$.
- If $j > j_0$, then since $a$ and $b$ are nondecreasing and $i < i_1$, we have $b_j \ge b_{j_0} \ge a_{i_1} - \tau$ (as $j_0 \in \mathcal{N}(i_1)$) and $b_j \le a_i + \tau \le a_{i_1} + \tau$ (as $j \in \mathcal{N}(i)$). Thus $j \in \mathcal{N}(i_1) \subseteq \mathcal{N}(S_{t-1})$, so the induction hypothesis gives $j = \phi(i')$ for some $i' \in S_t \setminus U \subseteq S_{t+1} \setminus U$.

This completes the induction. Since $S_0 \subseteq S_1 \subseteq \dots \subseteq [N]$ and $|[N]| = N$, some $t \in \{0, \dots, N\}$ satisfies $S_{t+1} = S_t$, and once $S_{t+1} = S_t$ the sequence stays constant, so $S_{N+1} = S_N$. Set $S := S_N$. Then $\mathcal{N}(S) \subseteq \phi(S \setminus U)$; conversely $\phi(i') \in \mathcal{N}(i') \subseteq \mathcal{N}(S)$ for every $i' \in S \setminus U$. By injectivity of $\phi$ on $[N] \setminus U$ and $U \subseteq S$, we get $|\mathcal{N}(S)| = |S \setminus U| = |S| - |U|$. Setting $A := \{a_i : i \in S\}$, we have $N\mu(A) = \#\{i \in [N] : a_i \in A\} \ge |S|$ (including when $a$ has ties) and $N\mu_0(A_\tau) = \#\{j \in [N] : b_j \in A_\tau\} = |\mathcal{N}(S)|$, so $|U| = |S| - |\mathcal{N}(S)| \le N(\mu(A) - \mu_0(A_\tau))$.

For (c), the lexicographic order on $(E_a(H_j) + \mu h_{j+1}, a, \mu)$ is strictly total and assigns each pair $(a, \mu)$ a rank determined by finite Boolean combinations of inequalities between continuous functions, so both the sorted list and the resulting assignment of each $x \in [2^{j+1}] \setminus U^{(j)}$ to a pair $(a, \mu)$ are $\mathcal{F}_{j+1}$-measurable. Combining (b) with (a) at $\eta = \eta_j$ and $\delta = \delta_j$ and taking expectations via (2.10), note that $\eta_j < 1$ implies
$$\ln\!\left(1 + \frac{1}{\eta_j}\right) < \ln\!\left(\frac{2}{\eta_j}\right) = \left(1 + \left(1 + \frac{7}{2}\eta_0\right)j\right)\ln 2 \le C_1 j \qquad (j \ge 1),$$
so $\ln(1 + 1/\eta_j) + \frac{1}{2}\ln^2(1 + 1/\eta_j) \le (C_1 + \frac{1}{2}C_1^2) j^2$. Since $\alpha^{2(j+1-n_B)}/\eta_j = \kappa_0 \alpha^2 2^{-\frac{1}{2}\eta_0 j} < \kappa_0 2^{-\frac{1}{2}\eta_0 j}$ and $\eta_j/\delta_j = 2^{-\frac{1}{2}\eta_0 j}$ by (1.10), (2.13) follows. $\square$

---

## 3. Finite-Volume Non-Degeneracy and Bounded Patch Sizes

We first note the Vandermonde–Hankel identity: for any integer $q \ge 1$ and any $\lambda_1, \dots, \lambda_q \in \mathbb{C}$, let $W := (\lambda_l^r)_{0 \le r \le q-1,\, 1 \le l \le q}$ (with $0^0 := 1$). Then $(W W^T)_{r, s} = \sum_{l=1}^q \lambda_l^{r+s}$, so by the Vandermonde determinant formula,
$$\det\!\left(\sum_{l = 1}^{q} \lambda_l^{r + s}\right)_{0 \le r, s \le q - 1} = (\det W)^2 = \prod_{1 \le i < j \le q} (\lambda_j - \lambda_i)^2, \tag{3.1}$$
where the empty product equals $1$ when $q = 1$.

**Lemma 3.1** (Almost-sure non-degeneracy and non-anti-degeneracy; cf. [1, Lemma 46]). *For every $m \ge n_B$, define*
$$\Delta_-(m) := \min_{1 \le i < j \le 2^m} \bigl(E_j(H_m) - E_i(H_m)\bigr), \qquad \Delta_+(m) := \min_{1 \le i, j \le 2^m} \bigl|E_i(H_m) + E_j(H_m)\bigr|,$$
*and $\Omega_m := \{\Delta_-(m) > 0 \text{ and } \Delta_+(m) > 0\} \in \mathcal{F}_m$. Then $\mathbb{P}(\Omega_m) = 1$. Moreover, setting*
$$P_a^{(m)} := \prod_{c \in [2^m] \setminus \{a\}} \frac{H_m - E_c(H_m) I}{E_a(H_m) - E_c(H_m)}, \qquad w_{ab}^{(m)} := \mathrm{Tr}\bigl(P_a^{(m)} X_1 P_b^{(m)} X_1\bigr)$$
*on $\Omega_m$ and $w_{ab}^{(m)} := 0$ on $\Omega_m^c$, each $w_{ab}^{(m)}$ is real-valued, $\mathcal{F}_m$-measurable, and on $\Omega_m$ equals $|\langle a | X_1 | b \rangle|^2$ for any choice of unit eigenvectors $|a\rangle, |b\rangle$ of $H_m$ for $E_a(H_m), E_b(H_m)$.*

*Proof.* For $m = n_B$, $\Delta_-(n_B) = \Delta_-^B > 0$ and $\Delta_+(n_B) = \Delta_+^B > 0$ by Assumption 1, so $\Omega_{n_B} = \Omega$. Suppose $m > n_B$, and put $N := 2^m$, $d := 2(m - n_B)$, and $x = (h_{n_B+1}, \dots, h_m, g_{n_B+1}, \dots, g_m) \in \mathbb{R}^d$. Every matrix entry of $H_m(x)$ is a polynomial of degree at most $1$ in $x$ with complex coefficients. Hence
$$P_-(x) := \det\bigl(\mathrm{Tr}(H_m(x)^{r + s})\bigr)_{0 \le r, s \le N - 1}, \qquad P_+(x) := \det\bigl(I_N \otimes H_m(x) + H_m(x) \otimes I_N\bigr)$$
(with $H_m(x)^0 := I_N$) belong to $\mathbb{C}[x_1, \dots, x_d]$. For any $x \in \mathbb{R}^d$, letting $\{e_i\}_{i=1}^N$ be an orthonormal eigenbasis of $H_m(x)$ with eigenvalues $E_i = E_i(H_m(x))$, we have $\mathrm{Tr}(H_m(x)^r) = \sum_{i=1}^N E_i^r$, so $P_-(x) = \prod_{1 \le i < j \le N} (E_j - E_i)^2$ by (3.1). Also $\{e_i \otimes e_j\}_{i,j=1}^N$ is an orthonormal eigenbasis of $I_N \otimes H_m(x) + H_m(x) \otimes I_N$ with eigenvalues $E_i + E_j$, so $P_+(x) = \prod_{i,j=1}^N (E_i + E_j)$.

At $x = 0$, $H_m(0) = H_B \otimes I_{2^{m - n_B}}$ has eigenvalues $E_a^B$ ($a \in [2^{n_B}]$), each of multiplicity $2^{m - n_B}$. By Assumption 1, $E_a^B + E_b^B \neq 0$ for all $a, b$ (including $a = b$), so $P_+(0) \neq 0$. Next, set $\delta := \min(1/2, \Delta_-^B / 4) > 0$ and let $x_0 \in \mathbb{R}^d$ have $g_i = 0$ and $h_i = \delta 2^{-(i - n_B)}$ for $n_B + 1 \le i \le m$. The eigenvalues of $H_m(x_0)$ are $E_a^B + \sigma \cdot h$ for $(a, \sigma) \in [2^{n_B}] \times \{\pm 1\}^{m - n_B}$, and $|\sigma \cdot h| \le \delta \sum_{r=1}^{m - n_B} 2^{-r} < \delta$. If $a \neq b$, then $|(E_a^B + \sigma \cdot h) - (E_b^B + \tau \cdot h)| > \Delta_-^B - 2\delta \ge \Delta_-^B / 2 > 0$. If $a = b$ and $\sigma \neq \tau$, let $i_0$ be the smallest index with $\sigma_{i_0} \neq \tau_{i_0}$ and write $r_0 := i_0 - n_B$; then
$$|\sigma \cdot h - \tau \cdot h| \ge 2\delta 2^{-r_0} - 2\delta \sum_{r = r_0 + 1}^{m - n_B} 2^{-r} = 2\delta 2^{-(m - n_B)} > 0.$$
Thus all $N$ eigenvalues of $H_m(x_0)$ are distinct, so $P_-(x_0) > 0$.

Any nonzero polynomial $P \in \mathbb{C}[x_1, \dots, x_d]$ vanishes on a subset of $\mathbb{R}^d$ of $d$-dimensional Lebesgue measure $0$: for $d = 1$, $P$ has at most $\deg P$ roots; for $d \ge 2$, writing $P(x', x_d) = \sum_{r=0}^D c_r(x') x_d^r$ with $c_D \neq 0$, the set $\{x' \in \mathbb{R}^{d-1} : c_D(x') = 0\}$ has measure $0$ by induction, and for every $x'$ with $c_D(x') \neq 0$ the slice $\{x_d \in \mathbb{R} : P(x', x_d) = 0\}$ is finite, so Tonelli's theorem gives $\mathrm{Leb}(\{P = 0\}) = 0$. Since $x \sim \mathrm{Unif}([-1/2, 1/2]^d)$ and $\Omega_m^c = \{P_- = 0\} \cup \{P_+ = 0\}$, we conclude $\mathbb{P}(\Omega_m) = 1$.

Finally, on $\Omega_m$, evaluating $P_a^{(m)}$ in an orthonormal eigenbasis $\{|c\rangle\}$ of $H_m$ gives $P_a^{(m)} |c\rangle = \mathbf{1}_{\{c = a\}} |a\rangle$, so $P_a^{(m)}$ is the orthogonal projection onto $\mathbb{C}|a\rangle$ and $\mathrm{Tr}(P_a^{(m)} X_1 P_b^{(m)} X_1) = \langle a | X_1 | b \rangle \langle b | X_1 | a \rangle = |\langle a | X_1 | b \rangle|^2 \in [0, 1]$ (since $X_1$ is self-adjoint). For $m = n_B$, $w_{ab}^{(n_B)}$ is constant; for $m > n_B$, $\Omega_m$ is the preimage of an open set in $\mathbb{R}^d$ on which $P_a^{(m)}$ is continuous in $x$. Hence each $w_{ab}^{(m)}$ is $\mathcal{F}_m$-measurable. $\square$

For $m \ge n_B$, partition $[2^m]$ into **$\gamma_m$-patches**: maximal contiguous subsets $p = \{i_0, i_0 + 1, \dots, i_1\} \subseteq [2^m]$ such that $E_{i+1}(H_m) - E_i(H_m) \le \gamma_m$ for all $i_0 \le i < i_1$. Denote the collection of $\gamma_m$-patches of $H_m$ by $\mathcal{P}_m$. For $p = \{i_0, \dots, i_1\} \in \mathcal{P}_m$, write $E_{\min}(p) := E_{i_0}(H_m)$ and $E_{\max}(p) := E_{i_1}(H_m)$; then $E_{\max}(p) - E_{\min}(p) \le (|p| - 1)\gamma_m$, and if $p, p' \in \mathcal{P}_m$ satisfy $\max p < \min p'$, then $E_{\min}(p') - E_{\max}(p) > \gamma_m$. An index $a \in [2^m]$ is a **$\gamma_m$-singleton** if $\{a\} \in \mathcal{P}_m$, equivalently $\min_{b \neq a} |E_a(H_m) - E_b(H_m)| > \gamma_m$.

**Lemma 3.2** (Bounded patch sizes at a large initial scale). *For every $\varepsilon > 0$, there exists an integer $\ell \ge n_B$ (depending only on $\alpha, n_B, \varepsilon$) such that, setting $Q := 2^{\ell + 1}$, for every integer $m_0 > \ell$ satisfying $\frac{1}{2}\tilde{\gamma}_{m_0} > (2^\ell + 1)\gamma_{m_0}$,*
$$\mathbb{E}\!\left[2^{-m_0} \sum_{p \in \mathcal{P}_{m_0},\, |p| > Q} |p|\right] < 3\varepsilon. \tag{3.2}$$

*Proof.* Since $\sum_{j=1}^\infty (C_2 j^2 2^{-\frac{1}{2}\eta_0 j} + 2^{-\eta_0 j}) < \infty$, choose an integer $\ell \ge \max(n_B, \lceil 2/\eta_0 \rceil)$ such that
$$\sum_{j = \ell}^{\infty} \bigl(C_2 j^2 2^{-\frac{1}{2}\eta_0 j} + 2^{-\eta_0 j}\bigr) < \varepsilon.$$
For every $j \ge \ell$, we have $2\eta_0 j \ge 4$, so by (1.10), $4\sum_{t=j}^\infty \delta_t < 8\delta_j = 8 \cdot 2^{-2\eta_0 j} \tilde{\gamma}_j \le \frac{1}{2}\tilde{\gamma}_j$.

We construct recursively, for $j \ge \ell$, a subset $\widetilde{G}_j \subseteq [2^j]$ and an injective map $\pi_j : \widetilde{G}_j \to [2^\ell] \times \{\pm 1\}^{j - \ell}$ (both $\mathcal{F}_j$-measurable). Set $\widetilde{G}_\ell := [2^\ell]$ and $\pi_\ell(x) := (x, ())$. Given $(\widetilde{G}_j, \pi_j)$, let $\psi_j : [2^{j+1}] \setminus U^{(j)} \to [2^j] \times \{-1, +1\}$ be the injective $\mathcal{F}_{j+1}$-measurable matching of Lemma 2.3(c), so that $|E_x(H_{j+1}) - (E_a(H_j) + \mu h_{j+1})| \le 2\delta_j$ whenever $\psi_j(x) = (a, \mu)$. Call $(a, \mu) \in [2^j] \times \{-1, +1\}$ *resonant at step $j$* if
$$\min_{b \in [2^j]} \bigl|E_a(H_j) - E_b(H_j) + 2\mu h_{j+1}\bigr| \le \tilde{\gamma}_j,$$
and let $\mathrm{Res}_j$ be the set of resonant pairs. Put $x \in \widetilde{G}_{j+1}$ if and only if $x \notin U^{(j)}$ and $\psi_j(x) = (a, \mu)$ satisfies $a \in \widetilde{G}_j$ and $(a, \mu) \notin \mathrm{Res}_j$; in that case, if $\pi_j(a) = (a_0, \sigma)$, set $\pi_{j+1}(x) := (a_0, (\sigma, \mu))$, appending $\mu$ as coordinate $\sigma_{j+1}$. Since $\psi_j$ and $\pi_j$ are injective, $\pi_{j+1}$ is injective.

Let $U_j := [2^j] \setminus \widetilde{G}_j$. Every $x \in U_{j+1}$ either lies in $U^{(j)}$, maps under $\psi_j$ into $U_j \times \{-1, +1\}$, or maps under $\psi_j$ into $\mathrm{Res}_j$. By injectivity of $\psi_j$, $|U_{j+1}| \le 2|U_j| + |U^{(j)}| + |\mathrm{Res}_j|$, so
$$\frac{|U_{j+1}|}{2^{j+1}} \le \frac{|U_j|}{2^j} + \frac{|U^{(j)}|}{2^{j+1}} + \frac{|\mathrm{Res}_j|}{2^{j+1}}.$$
For fixed $H_j$ and fixed $(a, \mu, b)$, since $h_{j+1}$ is independent of $\mathcal{F}_j$ and $2\mu h_{j+1} \sim \mathrm{Unif}[-1, 1]$ (density $1/2$), we have $\mathbb{P}_{h_{j+1}}(|E_a(H_j) - E_b(H_j) + 2\mu h_{j+1}| \le \tilde{\gamma}_j) \le \tilde{\gamma}_j$. A union bound over $b \in [2^j]$ and averaging over the $2^{j+1}$ pairs $(a, \mu)$ gives $\mathbb{E}[|\mathrm{Res}_j|/2^{j+1}] \le 2^j \tilde{\gamma}_j = 2^{-\eta_0 j}$. Since $|U_\ell| = 0$, summing from $j = \ell$ to $m_0 - 1$ and using (2.13) gives $\mathbb{E}[|U_{m_0}|/2^{m_0}] < \varepsilon$ for every $m_0 > \ell$.

Next, let $m_0 > \ell$ and suppose $x, y \in \widetilde{G}_{m_0}$ have labels $\pi_{m_0}(x) = (a_0, \sigma)$ and $\pi_{m_0}(y) = (b_0, \sigma')$ with $\sigma \neq \sigma'$. Let $i_* \in \{\ell + 1, \dots, m_0\}$ be the largest index with $\sigma_{i_*} \neq \sigma'_{i_*}$, and set $j := i_* - 1 \in \{\ell, \dots, m_0 - 1\}$. Let $x_t, y_t \in \widetilde{G}_t$ ($j \le t \le m_0$) be the ancestor sequences satisfying $x_{m_0} = x$, $y_{m_0} = y$, $\psi_t(x_{t+1}) = (x_t, \sigma_{t+1})$, and $\psi_t(y_{t+1}) = (y_t, \sigma'_{t+1})$. Telescoping $|E_{x_{t+1}}(H_{t+1}) - E_{x_t}(H_t) - \sigma_{t+1} h_{t+1}| \le 2\delta_t$ from $t = j$ to $m_0 - 1$ gives
$$\left|E_x(H_{m_0}) - E_{x_j}(H_j) - \sum_{r = i_*}^{m_0} \sigma_r h_r\right| \le 2\sum_{t = j}^{m_0 - 1} \delta_t,$$
and the analogous bound holds for $y$. Because $\sigma_r = \sigma'_r$ for $r > i_*$ and $\sigma'_{i_*} = -\sigma_{i_*}$, the triangle inequality gives
$$\bigl|E_x(H_{m_0}) - E_y(H_{m_0})\bigr| \ge \bigl|E_{x_j}(H_j) - E_{y_j}(H_j) + 2\sigma_{i_*} h_{i_*}\bigr| - 4\sum_{t = j}^{m_0 - 1} \delta_t.$$
Since $x_{j+1} \in \widetilde{G}_{j+1}$, we have $(x_j, \sigma_{i_*}) \notin \mathrm{Res}_j$, so the first term exceeds $\tilde{\gamma}_j$ (including if $y_j = x_j$). Since $4\sum_{t=j}^{m_0-1} \delta_t < \frac{1}{2}\tilde{\gamma}_j$ and $\tilde{\gamma}_j > \tilde{\gamma}_{m_0}$, we obtain $|E_x(H_{m_0}) - E_y(H_{m_0})| > \frac{1}{2}\tilde{\gamma}_{m_0}$.

Now assume $\frac{1}{2}\tilde{\gamma}_{m_0} > (2^\ell + 1)\gamma_{m_0}$, and let $p \in \mathcal{P}_{m_0}$ satisfy $|p| > Q = 2^{\ell+1}$. Put $u := |p \cap U_{m_0}|$, list $p \cap \widetilde{G}_{m_0}$ in increasing order as $x^{(1)} < \dots < x^{(g)}$ (so $|p| = g + u$), and let $r$ be the number of distinct $\sigma$-components among $\pi_{m_0}(x^{(1)}), \dots, \pi_{m_0}(x^{(g)})$. By injectivity of $\pi_{m_0}$, each $\sigma$ occurs at most $2^\ell$ times, so $g \le r \cdot 2^\ell$.
- If $r = 0$, then $g = 0$ and $|p| = u \le 3u$.
- If $r = 1$, then $g \le 2^\ell$; since $g + u = |p| > 2 \cdot 2^\ell$, we have $u > 2^\ell \ge g$, so $|p| < 2u \le 3u$.
- If $r \ge 2$, then there are at least $r - 1$ indices $v \in [g - 1]$ such that $x^{(v)}$ and $x^{(v+1)}$ have distinct $\sigma$-components (otherwise the sequence would consist of at most $r - 1$ constant runs). For each such $v$, set $b_v := x^{(v+1)} - x^{(v)} - 1$; the sets $\{x^{(v)} + 1, \dots, x^{(v+1)} - 1\}$ are pairwise disjoint subsets of $p \cap U_{m_0}$. Because $p$ is a $\gamma_{m_0}$-patch,
  $$(2^\ell + 1)\gamma_{m_0} < \frac{1}{2}\tilde{\gamma}_{m_0} < E_{x^{(v+1)}}(H_{m_0}) - E_{x^{(v)}}(H_{m_0}) \le (b_v + 1)\gamma_{m_0},$$
  so $b_v \ge 2^\ell + 1 > 2^\ell$. Summing over the at least $r - 1$ transitions yields $u \ge (r - 1)2^\ell$. Since $r \le 2(r - 1)$ for $r \ge 2$, we have $g \le 2(r - 1)2^\ell \le 2u$ and hence $|p| = g + u \le 3u$.

Since the patches in $\mathcal{P}_{m_0}$ are pairwise disjoint, $\sum_{p \in \mathcal{P}_{m_0},\, |p| > Q} |p| \le 3|U_{m_0}|$. Dividing by $2^{m_0}$ and taking expectations gives (3.2). $\square$

---

## 4. Dissolution of Resonances and Anti-Resonances

### 4.1. Radial Poisson–Jensen bound

**Lemma 4.1** ($\ell^\infty$-polar decomposition and radial Poisson–Jensen bound).

*(a) Let $K \ge 1$ and $g \sim \mathrm{Unif}([-1/2, 1/2]^K)$. Define $t(g) := \|g\|_\infty = \max_{1 \le i \le K} |g_i| \in [0, 1/2]$, and define $u(g) := g / t(g) \in \partial[-1, 1]^K$ for $g \neq 0$ and $u(0) := (1, 0, \dots, 0) \in \partial[-1, 1]^K$. Then $t$ and $u$ are independent Borel-measurable random variables satisfying $g = t u$ everywhere, and $t$ has density $\rho_K(s) := 2K(2s)^{K-1}$ on $(0, 1/2]$.*

*(b) Let $R \ge 17$, let $K \ge 2$ be an integer, and let $f$ be holomorphic on an open neighborhood of $\overline{D(0, R)}$ with $f(0) = 1$ and $\sup_{|z| \le R} |f(z)| \le M$ (so $M \ge 1$). Then $f$ has only finitely many zeros in $(0, 1/2]$, the function $t \mapsto \ln(1/|f(t)|)$ belongs to $L^1((0, 1/2], \rho_K(t)\,dt)$, and*
$$\int_0^{1/2} \ln\frac{1}{|f(t)|}\,\rho_K(t)\,dt \le \frac{9 \ln K}{\ln R}\,\ln M. \tag{4.1}$$

*Proof.* For (a), $t$ is continuous, $u$ is continuous on $[-1/2, 1/2]^K \setminus \{0\}$ (hence Borel measurable), $g = t u$ holds everywhere, and $\mathbb{P}(g = 0) = 0$. For any $r \in (0, 1/2]$ and any Borel set $B \subseteq \partial[-1, 1]^K$, the set $C(r, B) := \{x \in [-1/2, 1/2]^K \setminus \{0\} : \|x\|_\infty \le r,\, x/\|x\|_\infty \in B\}$ satisfies $C(r, B) = (2r)\, C(1/2, B)$. Since $\mathrm{Leb}([-1/2, 1/2]^K) = 1$, scaling of $K$-dimensional Lebesgue measure gives
$$\mathbb{P}(t \le r,\, u \in B) = \mathrm{Leb}(C(r, B)) = (2r)^K \mathrm{Leb}(C(1/2, B)) = (2r)^K \mathbb{P}(u \in B),$$
and the same holds at $r = 0$ (both sides vanish). Setting $B = \partial[-1, 1]^K$ yields $\mathbb{P}(t \le r) = (2r)^K = \int_0^r \rho_K(s)\,ds$ for all $r \in [0, 1/2]$. Since $\{[0, r] : r \in [0, 1/2]\}$ is a $\pi$-system generating $\mathcal{B}([0, 1/2])$, $t$ and $u$ are independent.

For (b), because $f$ is holomorphic on a connected open neighborhood of $\overline{D(0, R)}$ (take a slightly larger open disk) and $f(0) = 1 \neq 0$, the identity theorem and compactness of $\overline{D(0, R)}$ imply that $f$ has only finitely many zeros in $\overline{D(0, R)}$. In particular, $f$ has finitely many zeros in $(0, 1/2]$, and since $R \ge 17 > 16$, there exists $R_0 \in [16, R)$ such that $f$ has no zeros in $\{z \in \mathbb{C} : R_0 < |z| < R\}$.

Fix any $R' \in (R_0, R)$, and let $z_1, \dots, z_J$ be the zeros of $f$ in $D(0, R')$ listed with multiplicity ($J = 0$ allowed; each $z_j \neq 0$ since $f(0) = 1$). Define
$$F(z) := f(z) \prod_{j = 1}^{J} \frac{(R')^2 - \overline{z_j} z}{R'(z - z_j)}.$$
Removing the singularities at $z_1, \dots, z_J$, we see that $F$ is holomorphic and nonvanishing on an open disk $D(0, R' + \epsilon) \subset D(0, R)$ (chosen with $(R' + \epsilon)|z_j| < (R')^2$ for all $j$), so $\ln|F|$ is harmonic on $D(0, R' + \epsilon)$. On $|z| = R'$, we have $|(R')^2 - \overline{z_j} R' e^{i\theta}| = R'|R' e^{-i\theta} - \overline{z_j}| = R'|R' e^{i\theta} - z_j|$, so $|F(R' e^{i\theta})| = |f(R' e^{i\theta})| \le M$. By the Poisson integral formula, for every $z \in D(0, R')$,
$$\ln|F(z)| = \frac{1}{2\pi}\int_0^{2\pi} K_{R'}(z, \theta) \ln|f(R' e^{i\theta})|\,d\theta, \qquad K_{R'}(z, \theta) := \frac{(R')^2 - |z|^2}{|R' e^{i\theta} - z|^2},$$
where $K_{R'}(z, \theta) > 0$ and $\frac{1}{2\pi}\int_0^{2\pi} K_{R'}(z, \theta)\,d\theta = 1$. Put $v(\theta) := \ln M - \ln|f(R' e^{i\theta})| \ge 0$ (continuous on $[0, 2\pi]$) and $U := \frac{1}{2\pi}\int_0^{2\pi} v(\theta)\,d\theta \ge 0$. Evaluating at $z = 0$ (where $|F(0)| = \prod_{j=1}^J (R'/|z_j|)$) gives Jensen's identity
$$U + \sum_{j = 1}^{J} \ln\frac{R'}{|z_j|} = \ln M. \tag{4.2}$$
For each $j \in [J]$ and $z \in D(0, R') \setminus \{z_j\}$, set $h_j(z) := \ln\left|\frac{(R')^2 - \overline{z_j} z}{R'(z - z_j)}\right|$, so $h_j(0) = \ln(R'/|z_j|) > 0$. For every $t \in (0, 1/2] \setminus \{z_1, \dots, z_J\}$, using $\ln(1/|f(t)|) = -\ln|F(t)| + \sum_{j=1}^J h_j(t)$ and subtracting (4.2) yields
$$\ln\frac{1}{|f(t)|} = \frac{1}{2\pi}\int_0^{2\pi} \bigl(K_{R'}(t, \theta) - 1\bigr) v(\theta)\,d\theta + \sum_{j = 1}^{J} \bigl(h_j(t) - h_j(0)\bigr). \tag{4.3}$$
Note that $h_j(t) - h_j(0) = \ln\bigl|1 - \overline{z_j} t / (R')^2\bigr| + \ln\bigl(|z_j| / |t - z_j|\bigr)$. For $t \in (0, 1/2]$, we have $|\overline{z_j} t|/(R')^2 < \frac{1}{2R'} \le \frac{1}{32}$, the first term in (4.3) is bounded, and $\bigl|\ln|t - z_j|\bigr| \le \ln(R' + 1/2) + \max\bigl(0, \ln(1/|t - \mathrm{Re}\,z_j|)\bigr)$ (for $t \neq \mathrm{Re}\,z_j$), which is integrable against $\rho_K(t)\,dt$ since $0 \le \rho_K(t) \le 2K$ and $\int_{-1}^1 \ln(1/|s|)\,ds = 2$. Hence $\ln(1/|f(t)|) \in L^1((0, 1/2], \rho_K(t)\,dt)$, and we may integrate (4.3) term by term.

*Poisson term.* For $t \in (0, 1/2]$ and $R' \ge 16$,
$$K_{R'}(t, \theta) - 1 \le \frac{(R')^2 - t^2}{(R' - t)^2} - 1 = \frac{2t}{R' - t} \le \frac{1}{R' - 1/2} \le \frac{2}{R'} \le \frac{2}{\ln R'},$$
since $R' - 1/2 \ge R'/2$ and $\ln R' < R'$. As $v(\theta) \ge 0$ and $\int_0^{1/2} \rho_K(t)\,dt = 1$, the first term in (4.3) contributes at most $\frac{2}{\ln R'} U$.

*Zero terms.* Fix $j \in [J]$ and consider three cases.

1. *$\sqrt{R'} \le |z_j| < R'$.* On the open disk $D(0, \sqrt{R'})$, we have $z \neq z_j$ and $|\overline{z_j} z| < (R')^{3/2} < (R')^2$, so $h_j$ is harmonic on $D(0, \sqrt{R'})$. Moreover, $|(R')^2 - \overline{z_j} z|^2 - (R')^2 |z - z_j|^2 = ((R')^2 - |z_j|^2)((R')^2 - |z|^2) > 0$, so $h_j > 0$ on $D(0, \sqrt{R'})$. For $t \in (0, 1/2]$ (note $\sqrt{R'} \ge 4 > 1/2$) and any $\rho \in (t, \sqrt{R'})$, the Poisson integral formula on $D(0, \rho)$ gives $h_j(t) \le \frac{\rho + t}{\rho - t} h_j(0)$ (since $K_\rho(t, \theta) \le \frac{\rho + t}{\rho - t}$ and $h_j > 0$). Letting $\rho \uparrow \sqrt{R'}$ yields
   $$h_j(t) - h_j(0) \le \frac{2t}{\sqrt{R'} - t}\, h_j(0) \le \frac{1}{\sqrt{R'} - 1/2}\, h_j(0) \le \frac{2}{\sqrt{R'}}\, h_j(0).$$
   Since $e^y \ge 1 + y$ applied to $y = \ln(\sqrt{R'}/e)$ gives $\ln \sqrt{R'} \le \sqrt{R'}/e$, we have $\ln R' = 2\ln\sqrt{R'} \le \frac{2}{e}\sqrt{R'} < \sqrt{R'}$. Thus $h_j(t) - h_j(0) \le \frac{2}{\ln R'} h_j(0)$ for all $t \in (0, 1/2]$.

2. *$1 \le |z_j| < \sqrt{R'}$.* Here $h_j(0) = \ln(R'/|z_j|) > \frac{1}{2}\ln R'$. For $t \in (0, 1/2]$, we have $|t - z_j| \ge |z_j| - \frac{1}{2} \ge \frac{1}{2}|z_j|$ and $\ln|1 - \overline{z_j} t / (R')^2| \le \ln(1 + \frac{1}{32}) \le \frac{1}{32}$. Using (1.18),
   $$h_j(t) - h_j(0) \le \frac{1}{32} + \ln 2 < \frac{1}{32} + \frac{3}{4} = \frac{25}{32} < 1 < \frac{2}{\ln R'}\, h_j(0).$$

3. *$0 < |z_j| < 1$.* Here $h_j(0) > \ln R'$. Put $x_j := \mathrm{Re}\,z_j$ and $\delta := \frac{1}{2K} \le \frac{1}{4}$. For every $t \in (0, 1/2] \setminus \{x_j\}$, since $|z_j| < 1$ and $|t - z_j| \ge |t - x_j|$, we have $h_j(t) - h_j(0) \le \frac{1}{32} + \ln\frac{1}{|t - x_j|}$. On $\{t \in (0, 1/2] : |t - x_j| > \delta\}$, we have $\ln\frac{1}{|t - x_j|} \le \ln(2K)$. On $\{t \in (0, 1/2] : 0 < |t - x_j| \le \delta\}$, we have $\ln\frac{1}{|t - x_j|} > 0$ (as $\delta < 1$) and $\rho_K(t) \le 2K$, so
   $$\int_{(0, 1/2] \cap [x_j - \delta, x_j + \delta]} \ln\frac{1}{|t - x_j|}\,\rho_K(t)\,dt \le 2K \int_{-\delta}^{\delta} \ln\frac{1}{|s|}\,ds = 4K \delta\bigl(1 + \ln(1/\delta)\bigr) = 2\bigl(1 + \ln(2K)\bigr).$$
   Adding the contributions gives
   $$\int_0^{1/2} \bigl(h_j(t) - h_j(0)\bigr)\,\rho_K(t)\,dt \le \frac{1}{32} + \ln(2K) + 2 + 2\ln(2K) = \frac{65}{32} + 3\ln 2 + 3\ln K.$$
   By (1.18), $3\ln 2 > \frac{56}{27} > \frac{65}{32}$ (since $56 \cdot 32 = 1792 > 1755 = 65 \cdot 27$). Since $K \ge 2$, $\ln 2 \le \ln K$, so $\frac{65}{32} + 3\ln 2 + 3\ln K < 6\ln 2 + 3\ln K \le 9\ln K < \frac{9\ln K}{\ln R'} h_j(0)$.

Finally, by (1.18), $9\ln K \ge 9\ln 2 > \frac{56}{9} > 2$, so $\frac{2}{\ln R'} < \frac{9\ln K}{\ln R'}$. Combining the Poisson term and all three zero cases with (4.2) gives
$$\int_0^{1/2} \ln\frac{1}{|f(t)|}\,\rho_K(t)\,dt \le \frac{9\ln K}{\ln R'}\left(U + \sum_{j = 1}^{J} h_j(0)\right) = \frac{9\ln K}{\ln R'}\,\ln M.$$
The left-hand side does not depend on $R'$; letting $R' \uparrow R$ yields (4.1). $\square$

### 4.2. Block contour estimate, holomorphic power sums, and harmonic sums

For $m \ge n_B$, $h = (h_{m+1}, \dots, h_{m+K}) \in [-1/2, 1/2]^K$, $u = (u_{m+1}, \dots, u_{m+K}) \in \partial[-1, 1]^K$, and $t \in \mathbb{C}$, define
$$V_u := \sum_{i = m + 1}^{m + K} \alpha^{i - n_B} u_i X_1 X_i, \qquad H_{m + K}(t; u) := H_{m, K}^{(0)} + t V_u. \tag{4.4}$$
When $t = t(g)$ and $u = u(g)$ are the $\ell^\infty$-polar coordinates of $g = (g_{m+1}, \dots, g_{m+K})$ from Lemma 4.1(a), we have $H_{m+K}(t; u) = H_{m+K}$.

**Lemma 4.2** (Unified $K$-spin block contour estimate). *Fix integers $m \ge n_B$ and $Q \ge 1$, and fix a realization of $H_m$ in $\Omega_m$, with eigenvalues $E_1 < \dots < E_{2^m}$ and weights $w_{ab} = w_{ab}^{(m)}$ from Lemma 3.1. Suppose we are given:*
- *a closed interval $J = [J_-, J_+] \subset \mathbb{R}$ of length $|J| = J_+ - J_- \le Q \gamma_m$,*
- *a compact set $\Gamma_0 \subset \{w \in \mathbb{C} : \mathrm{Re}\,w \in J\}$,*
- *a clearance $\rho \in [\gamma_m / 32, \gamma_m]$,*
- *positive numbers $d_0(a)$ ($a \in [2^m]$) satisfying $d_0(a) \le \mathrm{dist}(E_a, \Gamma_0)$ for all $a \in [2^m]$, and*
- *a sign vector $\sigma \in \{\pm 1\}^K$.*

*For $h \in [-1/2, 1/2]^K$, set $d_\sigma(b) := d_0(b)$ and $d_\tau(b) := \mathrm{dist}(E_b + (\tau - \sigma)\cdot h, J)$ for $\tau \in \{\pm 1\}^K \setminus \{\sigma\}$ and $b \in [2^m]$. Define*
$$\mathcal{E}_{\mathrm{gap}} := \bigl\{h \in [-1/2, 1/2]^K : d_\tau(b) \ge \rho \;\; \forall \tau \in \{\pm 1\}^K \setminus \{\sigma\},\; \forall b \in [2^m]\bigr\},$$
*and on $\mathcal{E}_{\mathrm{gap}}$ define*
$$\mathcal{T}(h) := \sum_{i = m + 1}^{m + K} \alpha^{2(i - n_B)} \sum_{\tau \in \{\pm 1\}^K} \sum_{a, b = 1}^{2^m} \frac{w_{ab}}{d_\tau(a)\, d_{\tau^{\oplus i}}(b)}$$
*(with $\mathcal{T}(h) := +\infty$ on $\mathcal{E}_{\mathrm{gap}}^c$). Set $\mathcal{E}_{\mathrm{BS}} := \mathcal{E}_{\mathrm{gap}} \cap \{\mathcal{T}(h) \le 2^{-\eta_0 m}\}$.*

*(a) For every $h \in \mathcal{E}_{\mathrm{BS}}$, every $u \in \partial[-1, 1]^K$, every $z \in \Gamma_0 + \sigma \cdot h$, and every $t \in D(0, 2 R_m)$, the matrix $H_{m+K}(t; u) - zI$ is invertible.*

*(b) If $\sum_{a=1}^{2^m} d_0(a)^{-1} \le 2^{\frac{1}{2}\eta_0 m} / \gamma_m$, then for $h \sim \mathrm{Unif}([-1/2, 1/2]^K)$,*
$$\mathbb{P}_h(\mathcal{E}_{\mathrm{BS}}^c) \le C_5(Q)\, m^2\, 2^{-\frac{1}{2}\eta_0 m}, \tag{4.5}$$
*where $C_3 := \ln 65 + (1 + 2\eta_0)\ln 2$, $C_4 := \kappa_0 (2 C_3 + 2^K C_3^2)$, and $C_5(Q) := C_4 + 2^K(Q + 2)$.*

*Proof.* For (a), let $h \in \mathcal{E}_{\mathrm{BS}}$, $u \in \partial[-1, 1]^K$, $z = w + \sigma \cdot h$ with $w \in \Gamma_0$, and $t \in D(0, 2 R_m)$. For every $b \in [2^m]$, we have $|E_b + \sigma \cdot h - z| = |E_b - w| \ge \mathrm{dist}(E_b, \Gamma_0) \ge d_0(b) = d_\sigma(b) > 0$. For every $\tau \neq \sigma$ and $b \in [2^m]$, since $\mathrm{Re}\,w \in J$,
$$|E_b + \tau \cdot h - z| = |E_b + (\tau - \sigma)\cdot h - w| \ge |E_b + (\tau - \sigma)\cdot h - \mathrm{Re}\,w| \ge d_\tau(b) \ge \rho > 0.$$
Thus $z \notin \mathrm{spec}(H_{m, K}^{(0)})$. Applying (2.4) to $W = t V_u$ (using $|u_i| \le 1$) and recalling $2 R_m = 2^{\frac{1}{2}\eta_0 m}$, we get
$$\|S(t V_u) S\|_2^2 \le |t|^2 \mathcal{T}(h) \le |t|^2 2^{-\eta_0 m} < (2 R_m)^2 2^{-\eta_0 m} = 1.$$
By Lemma 2.1(a), $H_{m+K}(t; u) - zI$ is invertible.

For (b), first bound $\mathbb{P}_h(\mathcal{E}_{\mathrm{gap}}^c)$. Fix $\tau \neq \sigma$ and $b \in [2^m]$, and pick $i$ with $\tau_i \neq \sigma_i$, so $\tau_i - \sigma_i \in \{-2, +2\}$. Conditional on $(h_l)_{l \neq i}$, the variable $E_b + (\tau - \sigma)\cdot h$ is uniform on an interval of length $2$ (density $1/2$). Since $\{x \in \mathbb{R} : \mathrm{dist}(x, J) < \rho\} = (J_- - \rho, J_+ + \rho)$ has length $|J| + 2\rho \le (Q + 2)\gamma_m$, a union bound over the $2^K - 1 < 2^K$ vectors $\tau \neq \sigma$ and $2^m$ indices $b$ gives, by (1.10),
$$\mathbb{P}_h(\mathcal{E}_{\mathrm{gap}}^c) \le 2^K \cdot 2^m \cdot \frac{1}{2}(Q + 2)\gamma_m \le 2^K (Q + 2)\, 2^{-2\eta_0 m}.$$

Next, observe that for any interval $I = [c - L, c + L]$ ($L > 0$), setting $I_+ := I \cap [J_+ + \rho, \infty)$ and $I_- := I \cap (-\infty, J_- - \rho]$, if $I_+ = [u_1, u_2]$ is nonempty then $u_1 - J_+ \ge \rho$ and
$$\int_{I_+} \frac{dx}{\mathrm{dist}(x, J)} = \int_{u_1}^{u_2} \frac{dx}{x - J_+} = \ln\!\left(1 + \frac{u_2 - u_1}{u_1 - J_+}\right) \le \ln\!\left(1 + \frac{|I_+|}{\rho}\right),$$
which also holds when $I_+ = \emptyset$; symmetrically, $\int_{I_-} \mathrm{dist}(x, J)^{-1}\,dx \le \ln(1 + |I_-|/\rho)$. Since $I_+$ and $I_-$ are disjoint subsets of $I$, $|I_+| + |I_-| \le 2L$, so by the AM–GM inequality $(1 + |I_+|/\rho)(1 + |I_-|/\rho) \le (1 + L/\rho)^2$, giving
$$\int_{c - L}^{c + L} \frac{\mathbf{1}_{\{\mathrm{dist}(x, J) \ge \rho\}}}{\mathrm{dist}(x, J)}\,dx \le 2\ln\!\left(1 + \frac{L}{\rho}\right). \tag{4.6}$$

Now fix $i \in \{m+1, \dots, m+K\}$ and split the sum over $\tau \in \{\pm 1\}^K$ in $\mathbb{E}_h[\mathbf{1}_{\mathcal{E}_{\mathrm{gap}}} \mathcal{T}(h)]$ into two cases.

- *Case A: $\tau = \sigma$ or $\tau^{\oplus i} = \sigma$.* Since $w_{ab} = w_{ba}$, the two choices $\tau = \sigma$ and $\tau = \sigma^{\oplus i}$ give equal sums. For $\tau = \sigma$, we have $(\sigma^{\oplus i} - \sigma)\cdot h = -2\sigma_i h_i \sim \mathrm{Unif}[-1, 1]$, so $E_b + (\sigma^{\oplus i} - \sigma)\cdot h$ has density $1/2$ on $[E_b - 1, E_b + 1]$. By (4.6) with $L = 1$, $\mathbb{E}_h[\mathbf{1}_{\{d_{\sigma^{\oplus i}}(b) \ge \rho\}} d_{\sigma^{\oplus i}}(b)^{-1}] \le \ln(1 + 1/\rho)$. Using $\sum_b w_{ab} = 1$ from (2.5) and multiplying by $2$, the Case A contribution for fixed $i$ is at most
  $$2\ln\!\left(1 + \frac{1}{\rho}\right) \sum_{a = 1}^{2^m} \frac{1}{d_0(a)}.$$

- *Case B: $\tau \neq \sigma$ and $\tau^{\oplus i} \neq \sigma$.* Because $\tau$ and $\tau^{\oplus i}$ take opposite signs at $i$, one of them agrees with $\sigma$ at $i$; since neither equals $\sigma$, there exists $j \in \{m+1, \dots, m+K\} \setminus \{i\}$ with $\tau_j \neq \sigma_j$. Fix $a, b \in [2^m]$ and condition on $(h_l)_{l \notin \{i, j\}}$. Then
  $$E_a + (\tau - \sigma)\cdot h = c_1 + \alpha_1 h_i + \beta h_j, \qquad E_b + (\tau^{\oplus i} - \sigma)\cdot h = c_2 + \alpha_2 h_i + \beta h_j,$$
  where $c_1, c_2$ depend only on $E_a, E_b$ and $(h_l)_{l \notin \{i, j\}}$, $\alpha_1 := \tau_i - \sigma_i$, $\alpha_2 := -\tau_i - \sigma_i$, and $\beta := \tau_j - \sigma_j \in \{-2, +2\}$. The linear map $(h_i, h_j) \mapsto (\alpha_1 h_i + \beta h_j, \alpha_2 h_i + \beta h_j)$ has determinant $(\alpha_1 - \alpha_2)\beta = 2\tau_i \beta \in \{-4, +4\}$, and since $|\alpha_1|, |\alpha_2|, |\beta| \le 2$ and $|h_i|, |h_j| \le 1/2$, both coordinates lie in $[-2, 2]$. Hence the conditional joint density is bounded by $\frac{1}{4}\mathbf{1}_{[c_1 - 2, c_1 + 2] \times [c_2 - 2, c_2 + 2]}$. Applying (4.6) with $L = 2$ to each coordinate yields
  $$\mathbb{E}_h\!\left[\frac{\mathbf{1}_{\{d_\tau(a) \ge \rho,\, d_{\tau^{\oplus i}}(b) \ge \rho\}}}{d_\tau(a)\, d_{\tau^{\oplus i}}(b)}\right] \le \frac{1}{4}\left(2\ln\!\left(1 + \frac{2}{\rho}\right)\right)^2 = \left(\ln\!\left(1 + \frac{2}{\rho}\right)\right)^2.$$
  Summing over $a, b \in [2^m]$ via (2.5) and over the $2^K - 2 < 2^K$ Case B vectors $\tau$ gives at most $2^K \cdot 2^m \bigl(\ln(1 + 2/\rho)\bigr)^2$.

Since $\rho \ge \gamma_m / 32$ and $\gamma_m < 1$, we have $1 + 1/\rho \le 1 + 2/\rho \le 1 + 64/\gamma_m < 65/\gamma_m$, so $\ln(1 + 2/\rho) \le \ln 65 + (1 + 2\eta_0)(\ln 2) m \le C_3 m$ for $m \ge 1$. Combining Cases A and B, summing over $i$ via (1.8), and using $\sum_a d_0(a)^{-1} \le 2^{\frac{1}{2}\eta_0 m}/\gamma_m$ together with (1.10) ($\alpha^{2m} \cdot 2^{\frac{1}{2}\eta_0 m}/\gamma_m = 2^{-\frac{3}{2}\eta_0 m}$ and $\alpha^{2m} 2^m = 2^{-4\eta_0 m} \le 2^{-\frac{3}{2}\eta_0 m}$), we obtain
$$\mathbb{E}_h\bigl[\mathbf{1}_{\mathcal{E}_{\mathrm{gap}}} \mathcal{T}(h)\bigr] \le \kappa_0\bigl(2 C_3 m + 2^K C_3^2 m^2\bigr) 2^{-\frac{3}{2}\eta_0 m} \le C_4\, m^2\, 2^{-\frac{3}{2}\eta_0 m}.$$
By Markov's inequality, $\mathbb{P}_h(\mathcal{E}_{\mathrm{gap}} \cap \{\mathcal{T}(h) > 2^{-\eta_0 m}\}) \le 2^{\eta_0 m} \mathbb{E}_h[\mathbf{1}_{\mathcal{E}_{\mathrm{gap}}} \mathcal{T}(h)] \le C_4 m^2 2^{-\frac{1}{2}\eta_0 m}$. Adding $\mathbb{P}_h(\mathcal{E}_{\mathrm{gap}}^c) \le 2^K(Q + 2) 2^{-2\eta_0 m} \le 2^K(Q + 2) m^2 2^{-\frac{1}{2}\eta_0 m}$ gives (4.5). $\square$

In the sequel, we identify a closed rectangle $\mathcal{R} = [x_1, x_2] \times [y_1, y_2]$ ($x_1 < x_2$, $y_1 < y_2$) with $\{w \in \mathbb{C} : x_1 \le \mathrm{Re}\,w \le x_2,\, y_1 \le \mathrm{Im}\,w \le y_2\}$, write $\mathcal{R}^\circ$ for its open interior, and orient $\partial \mathcal{R}$ positively (counterclockwise).

**Lemma 4.3** (Holomorphic eigenvalue power sums and Hankel discriminant). *Let $N \ge 1$, $A_0, B \in \mathbb{C}^{N \times N}$, $R_* > 0$, and let $\mathcal{R} = [x_1, x_2] \times [y_1, y_2]$ be a closed rectangle with $x_1 < x_2$ and $y_1 < y_2$. Put $A(t) := A_0 + t B$, and suppose $A(t) - zI$ is invertible for all $(t, z) \in D(0, R_*) \times \partial \mathcal{R}$. Fix $z_0 \in \mathbb{C}$ and, for each integer $r \ge 0$, define*
$$p_r(t) := -\frac{1}{2\pi i} \oint_{\partial \mathcal{R}} (z - z_0)^r \mathrm{Tr}\bigl((A(t) - zI)^{-1}\bigr)\,dz \qquad (t \in D(0, R_*)).$$
*Then:*
1. *Each $p_r$ is holomorphic on $D(0, R_*)$ and equals $\sum_{l : \lambda_l(t) \in \mathcal{R}^\circ} (\lambda_l(t) - z_0)^r$ (with $0^0 := 1$ and empty sum $0$), where $\lambda_1(t), \dots, \lambda_N(t)$ are the eigenvalues of $A(t)$ counted with algebraic multiplicity.*
2. *The number $q := p_0(t)$ of eigenvalues of $A(t)$ in $\mathcal{R}^\circ$ (counted with algebraic multiplicity) is constant on $D(0, R_*)$, and $A(t)$ has no eigenvalues on $\partial \mathcal{R}$.*
3. *If $q = 1$, then $\lambda(t) := z_0 + p_1(t)$ is holomorphic on $D(0, R_*)$ and equals the unique eigenvalue of $A(t)$ in $\mathcal{R}^\circ$.*
4. *If $q \ge 1$, then $D(t) := \det(p_{r+s}(t))_{0 \le r, s \le q-1}$ is holomorphic on $D(0, R_*)$ and equals $\prod_{1 \le i < j \le q} (\mu_j(t) - \mu_i(t))^2$, where $\mu_1(t), \dots, \mu_q(t)$ are the eigenvalues of $A(t)$ in $\mathcal{R}^\circ$ counted with algebraic multiplicity. If $\mathrm{diam}(\mathcal{R}) \le 1$, then $|D(t)| \le 1$ for all $t \in D(0, R_*)$.*

*Proof.* By Cramer's rule, $(t, z) \mapsto \mathrm{Tr}((A(t) - zI)^{-1})$ is a quotient of polynomials in $(t, z)$ whose denominator $\det(A(t) - zI)$ never vanishes on $D(0, R_*) \times \partial \mathcal{R}$. Hence the integrand is jointly continuous on $D(0, R_*) \times \partial \mathcal{R}$ and holomorphic in $t \in D(0, R_*)$ for each fixed $z \in \partial \mathcal{R}$. Thus $p_r$ is continuous on $D(0, R_*)$, and for every closed triangle $\Delta \subset D(0, R_*)$, Fubini's theorem and Cauchy's theorem give $\oint_{\partial \Delta} p_r(t)\,dt = 0$; by Morera's theorem, $p_r$ is holomorphic on $D(0, R_*)$.

For fixed $t \in D(0, R_*)$, Schur triangularization yields a unitary $U$ such that $U^* A(t) U$ is upper triangular with diagonal entries $\lambda_1(t), \dots, \lambda_N(t)$ (none on $\partial \mathcal{R}$ since $A(t) - zI$ is invertible there). Then $U^*(A(t) - zI)^{-1} U$ is upper triangular with diagonal entries $(\lambda_l(t) - z)^{-1}$, so $-\mathrm{Tr}((A(t) - zI)^{-1}) = \sum_{l=1}^N (z - \lambda_l(t))^{-1}$. By Cauchy's integral formula (for $\lambda_l(t) \in \mathcal{R}^\circ$) and Cauchy's theorem (for $\lambda_l(t) \notin \mathcal{R}$), item 1 follows. Since $p_0$ is continuous and integer-valued on the connected disk $D(0, R_*)$, it is constant, proving item 2. Item 3 follows directly from item 1 with $r = 1$. For item 4, $D(t)$ is a polynomial in $p_0, \dots, p_{2q-2}$, hence holomorphic, and (3.1) applied to $\mu_l(t) - z_0$ gives $D(t) = \prod_{1 \le i < j \le q} (\mu_j(t) - \mu_i(t))^2$. If $\mathrm{diam}(\mathcal{R}) \le 1$, each factor has modulus at most $1$, so $|D(t)| \le 1$. $\square$

For $m \ge n_B$, introduce the following deterministic contour geometries for $H_m$, with $r_1 := \gamma_m / 32$ and $r_2 := \gamma_m / 2$:
- For each patch $p \in \mathcal{P}_m$, set $J_p := [E_{\min}(p) - r_2, E_{\max}(p) + r_2]$,
  $$\mathcal{R}_{p, 0}^{(1)} := [E_{\min}(p) - r_1, E_{\max}(p) + r_1] \times [-r_1, r_1], \qquad \mathcal{R}_{p, 0}^{(2)} := J_p \times [-r_2, r_2],$$
  $\Gamma_{p, 0} := \partial \mathcal{R}_{p, 0}^{(1)} \cup \partial \mathcal{R}_{p, 0}^{(2)}$, and for $a \in [2^m]$,
  $$d_{0, p}(a) := \begin{cases} r_1 & \text{if } a \in p, \\ \mathrm{dist}(E_a(H_m), J_p) & \text{if } a \notin p. \end{cases}$$
  Notice that $\Gamma_{p, 0} \subset \{w : \mathrm{Re}\,w \in J_p\}$ and $|J_p| = E_{\max}(p) - E_{\min}(p) + \gamma_m \le |p|\gamma_m$. If $a \in p$, then $E_a(H_m) \in [E_{\min}(p), E_{\max}(p)]$, so $\mathrm{dist}(E_a(H_m), \Gamma_{p, 0}) = r_1 = d_{0, p}(a)$. If $a \notin p$, then $\mathrm{dist}(E_a(H_m), [E_{\min}(p), E_{\max}(p)]) > \gamma_m$, so $d_{0, p}(a) > \gamma_m/2 > 0$ and $\mathrm{dist}(E_a(H_m), \Gamma_{p, 0}) \ge d_{0, p}(a)$. Moreover, if $|p| \le Q$ ($Q \ge 1$), then $\mathcal{R}_{p, 0}^{(1)}$ has width at most $(Q - 1 + \frac{1}{16})\gamma_m$ and height $\frac{1}{16}\gamma_m$, so
  $$\mathrm{diam}\bigl(\mathcal{R}_{p, 0}^{(1)}\bigr)^2 \le \left(\left(Q - \frac{15}{16}\right)^2 + \left(\frac{1}{16}\right)^2\right)\gamma_m^2 = \left(Q^2 - \frac{15}{8}Q + \frac{226}{256}\right)\gamma_m^2 < Q^2 \gamma_m^2, \tag{4.7}$$
  because $\frac{15}{8}Q \ge \frac{15}{8} > 1 > \frac{226}{256}$. For $\sigma \in \{\pm 1\}^K$, write $\mathcal{R}_{p, \sigma}^{(j)} := \mathcal{R}_{p, 0}^{(j)} + \sigma \cdot h$ ($j = 1, 2$), $I_{p, \sigma}^{(1)} := (E_{\min}(p) + \sigma \cdot h - r_1, E_{\max}(p) + \sigma \cdot h + r_1)$, and $I_{p, \sigma}^{(2)} := J_p + \sigma \cdot h$.
- For each $a \in G_m$ (recall (1.6)), set $J_{-a} := [-E_a(H_m) - \gamma_m/16, -E_a(H_m) + \gamma_m/16]$, $\mathcal{R}_{-a, 0}^{\mathrm{emp}} := J_{-a} \times [-\gamma_m/16, \gamma_m/16]$, $\Gamma_{-a, 0}^{\mathrm{emp}} := \partial \mathcal{R}_{-a, 0}^{\mathrm{emp}}$, and $d_{0, -a}(b) := \mathrm{dist}(E_b(H_m), J_{-a}) = |E_b(H_m) + E_a(H_m)| - \gamma_m/16 > \gamma_m/16$ for all $b \in [2^m]$. Then $|J_{-a}| = \gamma_m/8 \le \gamma_m$ and $d_{0, -a}(b) \le \mathrm{dist}(E_b(H_m), \Gamma_{-a, 0}^{\mathrm{emp}})$.

**Lemma 4.4** (Deterministic harmonic-sum bounds). *Let $m \ge n_B$ and fix any realization of $H_m$.*

*(a) For every $a \in [2^m]$, $\sum_{p \in \mathcal{P}_m} d_{0, p}(a)^{-1} \le \frac{40 m}{\gamma_m}$. Consequently, for any integer $Q \ge 1$, writing $\mathcal{S}_m(Q) := \{p \in \mathcal{P}_m : |p| \le Q\}$ and $\mathcal{S}_m^{\mathrm{good}}(Q) := \{p \in \mathcal{S}_m(Q) : \sum_{a=1}^{2^m} d_{0, p}(a)^{-1} \le 2^{\frac{1}{2}\eta_0 m}/\gamma_m\}$,*
$$\sum_{p \in \mathcal{S}_m(Q) \setminus \mathcal{S}_m^{\mathrm{good}}(Q)} |p| \le 40 Q m\, 2^{-\frac{1}{2}\eta_0 m} \cdot 2^m. \tag{4.8}$$

*(b) For every $b \in [2^m]$, $\sum_{a \in G_m} d_{0, -a}(b)^{-1} \le \frac{40 m}{\gamma_m}$. Consequently, setting $G_m^{\mathrm{ag}} := \{a \in G_m : \sum_{b=1}^{2^m} d_{0, -a}(b)^{-1} \le 2^{\frac{1}{2}\eta_0 m}/\gamma_m\}$,*
$$\bigl|G_m \setminus G_m^{\mathrm{ag}}\bigr| \le 40 m\, 2^{-\frac{1}{2}\eta_0 m} \cdot 2^m. \tag{4.9}$$

*Proof.* Recall $\sum_{r=1}^{2^m} \frac{1}{r} \le 1 + \int_1^{2^m} \frac{dx}{x} = 1 + m\ln 2$, and note by (1.18) that for all $m \ge 1$,
$$32 + 4(1 + m\ln 2) \le (36 + 4\ln 2) m < (36 + 3) m < 40 m.$$

For (a), fix $a \in [2^m]$ and write $E_a = E_a(H_m)$. The unique patch containing $a$ contributes $1/r_1 = 32/\gamma_m$. List the patches in $\mathcal{P}_m$ with $\min p > a$ in increasing order as $p_1, \dots, p_s$ ($s \le 2^m$). Then $E_{\min}(p_1) > E_a + \gamma_m$, and inductively $E_{\min}(p_r) > E_{\max}(p_{r-1}) + \gamma_m \ge E_{\min}(p_{r-1}) + \gamma_m > E_a + r\gamma_m$ for $1 \le r \le s$. Hence $d_{0, p_r}(a) = E_{\min}(p_r) - \frac{\gamma_m}{2} - E_a > (r - \frac{1}{2})\gamma_m \ge \frac{r}{2}\gamma_m$, so $\sum_{r=1}^s d_{0, p_r}(a)^{-1} \le \frac{2}{\gamma_m}\sum_{r=1}^{2^m} \frac{1}{r} \le \frac{2(1 + m\ln 2)}{\gamma_m}$. Symmetrically, the patches with $\max p < a$ contribute at most $\frac{2(1 + m\ln 2)}{\gamma_m}$. Adding gives $\sum_{p \in \mathcal{P}_m} d_{0, p}(a)^{-1} \le \frac{32 + 4(1 + m\ln 2)}{\gamma_m} \le \frac{40 m}{\gamma_m}$. Summing over $a \in [2^m]$ and exchanging the order of summation gives
$$\frac{2^{\frac{1}{2}\eta_0 m}}{\gamma_m}\,\bigl|\mathcal{S}_m(Q) \setminus \mathcal{S}_m^{\mathrm{good}}(Q)\bigr| \le \sum_{p \in \mathcal{S}_m(Q)} \sum_{a = 1}^{2^m} \frac{1}{d_{0, p}(a)} \le 2^m \cdot \frac{40 m}{\gamma_m}.$$
Multiplying by $Q$ (since $|p| \le Q$ for $p \in \mathcal{S}_m(Q)$) yields (4.8).

For (b), fix $b \in [2^m]$ and write $E_b = E_b(H_m)$. Since every $a \in G_m$ is a $\gamma_m$-singleton, the points $\{-E_a(H_m) : a \in G_m\}$ are pairwise separated by more than $\gamma_m$, and each satisfies $|-E_a(H_m) - E_b| > \gamma_m/8$. List those with $-E_a(H_m) > E_b$ in increasing order as $y_1 < \dots < y_s$ ($s \le 2^m$). If $s \ge 1$, then $y_1 - E_b - \gamma_m/16 > \gamma_m/16$, and for $2 \le r \le s$ we have $y_r > y_1 + (r - 1)\gamma_m > E_b + (r - 1 + \frac{1}{8})\gamma_m$, so $y_r - E_b - \gamma_m/16 > (r - 1)\gamma_m$. Thus $\sum_{r=1}^s (y_r - E_b - \gamma_m/16)^{-1} \le \frac{16 + 1 + m\ln 2}{\gamma_m}$. Symmetrically, those with $-E_a(H_m) < E_b$ contribute at most $\frac{16 + 1 + m\ln 2}{\gamma_m}$. Hence $\sum_{a \in G_m} d_{0, -a}(b)^{-1} \le \frac{32 + 2(1 + m\ln 2)}{\gamma_m} \le \frac{40 m}{\gamma_m}$. Summing over $b \in [2^m]$ and applying Markov's inequality yields (4.9). $\square$

We also record two deterministic facts shared by Proposition 4.5 and the proof of Theorem 1.2. First, for $m \ge n_B$ on $\Omega_m$, $p \in \mathcal{P}_m$, and $\sigma \in \{\pm 1\}^K$, let $\mathcal{E}_{\mathrm{BS}}(p, \sigma)$ be the event of Lemma 4.2 applied to $(J_p, \Gamma_{p, 0}, \rho = \gamma_m/4, d_{0, p}, \sigma)$ (with any $Q \ge |p|$; the definition of $\mathcal{E}_{\mathrm{BS}}$ does not depend on $Q$). On $\mathcal{E}_{\mathrm{BS}}(p, \sigma)$:
- At $t = 0$, the eigenvalues $E_b(H_m) + \tau \cdot h$ of $H_{m, K}^{(0)}$ satisfy: for $\tau = \sigma$ and $b \in p$, they lie in $(\mathcal{R}_{p, \sigma}^{(1)})^\circ$; for $\tau = \sigma$ and $b \notin p$, $\mathrm{dist}(E_b(H_m), J_p) > \gamma_m/2$, so they lie outside $\mathcal{R}_{p, \sigma}^{(2)}$; for $\tau \neq \sigma$ and all $b \in [2^m]$, $\mathrm{dist}(E_b(H_m) + (\tau - \sigma)\cdot h, J_p) \ge \gamma_m/4$, so they lie outside $\mathcal{R}_{p, \sigma}^{(2)}$. By Lemmas 4.2(a) and 4.3, for every $u \in \partial[-1, 1]^K$ and every $t \in D(0, 2 R_m)$, $H_{m+K}(t; u)$ has exactly $|p|$ eigenvalues (with algebraic multiplicity) in $(\mathcal{R}_{p, \sigma}^{(1)})^\circ$ and no eigenvalues in $\mathcal{R}_{p, \sigma}^{(2)} \setminus (\mathcal{R}_{p, \sigma}^{(1)})^\circ$.
- In particular, at the self-adjoint matrix $H_{m+K} = H_{m+K}(t(g); u(g))$ (since $t(g) \in [0, 1/2] \subset D(0, 2 R_m)$, as $2 R_m = 2^{\frac{1}{2}\eta_0 m} > 1$), the set $B_{p, \sigma} := \{x \in [2^{m+K}] : E_x(H_{m+K}) \in I_{p, \sigma}^{(1)}\}$ has cardinality $|p|$, and every $y \in [2^{m+K}] \setminus B_{p, \sigma}$ has $E_y(H_{m+K}) \notin I_{p, \sigma}^{(2)}$, so by (1.14),
  $$|E_x(H_{m+K}) - E_y(H_{m+K})| > r_2 - r_1 = \frac{15}{32}\gamma_m > \frac{\gamma_m}{8} > \gamma_{m+K} \qquad \forall x \in B_{p, \sigma},\; y \notin B_{p, \sigma}. \tag{4.10}$$
  Hence $B_{p, \sigma}$ is a union of complete $\gamma_{m+K}$-patches of $H_{m+K}$, denoted $\mathrm{ch}(p, \sigma) \subseteq \mathcal{P}_{m+K}$, with $\sum_{p' \in \mathrm{ch}(p, \sigma)} |p'| = |p|$.
- For any $(p', \sigma') \in \mathcal{P}_m \times \{\pm 1\}^K$ with $(p', \sigma') \neq (p, \sigma)$, we have $I_{p, \sigma}^{(1)} \cap I_{p', \sigma'}^{(1)} = \emptyset$. Indeed, if $\sigma' = \sigma$ and $p' \neq p$, then $[E_{\min}(p), E_{\max}(p)]$ and $[E_{\min}(p'), E_{\max}(p')]$ are separated by more than $\gamma_m > 2 r_1 = \gamma_m/16$. If $\sigma' \neq \sigma$ (including $p' = p$), then on $\mathcal{E}_{\mathrm{gap}}$ every $b \in p'$ satisfies $E_b(H_m) + (\sigma' - \sigma)\cdot h \notin (E_{\min}(p) - \frac{3}{4}\gamma_m, E_{\max}(p) + \frac{3}{4}\gamma_m)$ (since $r_2 + \rho = \frac{3}{4}\gamma_m$). This excluded open interval has length at least $\frac{3}{2}\gamma_m > \gamma_m$, while consecutive eigenvalues in $p'$ differ by at most $\gamma_m$, so $p'$ cannot straddle it: either $E_{\max}(p') + (\sigma' - \sigma)\cdot h \le E_{\min}(p) - \frac{3}{4}\gamma_m$ or $E_{\min}(p') + (\sigma' - \sigma)\cdot h \ge E_{\max}(p) + \frac{3}{4}\gamma_m$. Since $2 r_1 = \frac{1}{16}\gamma_m < \frac{3}{4}\gamma_m$, $I_{p, \sigma}^{(1)}$ and $I_{p', \sigma'}^{(1)}$ are disjoint (separated by at least $\frac{11}{16}\gamma_m$).

Second, for any integer $m_0 \ge \max(K, \lceil 12/\eta_0 \rceil)$, setting $m_j := m_0 + jK$, we have for every integer $J \ge 0$, using $1 + x \le e^x$, (1.12), (1.13), and $K/m_0 \le 1$,
$$\prod_{j = 0}^{J - 1} \left(1 + \frac{9\ln K}{\ln R_{m_j}}\right) \le \exp\!\left(\sum_{j = 0}^{J - 1} \frac{9\ln K}{c_0(m_0 + jK)}\right) \le \exp\!\left(\frac{1}{2}\sum_{j = 0}^{J - 1} \frac{K}{m_0 + jK}\right) \le e^{1/2}\!\left(\frac{m_J}{m_0}\right)^{1/2}, \tag{4.11}$$
because for $J = 0$ the sum is $0 \le 1$, and for $J \ge 1$,
$$\sum_{j = 0}^{J - 1} \frac{K}{m_0 + jK} \le \frac{K}{m_0} + \sum_{j = 1}^{J - 1} \int_{m_0 + (j-1)K}^{m_0 + jK} \frac{dx}{x} \le 1 + \ln\frac{m_0 + (J - 1)K}{m_0} \le 1 + \ln\frac{m_J}{m_0}.$$

### 4.3. Resonance dissolution

For $m \ge n_B$, let $\mathrm{Sing}_m := \{a \in [2^m] : \{a\} \in \mathcal{P}_m\}$ and $S_m := 2^{-m}|\mathrm{Sing}_m|$.

**Proposition 4.5** (Dissolution of resonances). *We have $\lim_{m \to \infty} \mathbb{E}[1 - S_m] = 0$.*

*Proof.* Fix $\varepsilon \in (0, 1)$. Let $\ell \ge n_B$ and $Q := 2^{\ell + 1}$ be given by Lemma 3.2, and write $C_5 := C_5(Q)$ from Lemma 4.2. Choose an integer $M_0 \ge \max(\ell + 1, K, \lceil 12/\eta_0 \rceil)$ such that $\frac{1}{2}\tilde{\gamma}_{M_0} > (2^\ell + 1)\gamma_{M_0}$, $Q \gamma_{M_0} \le 1$, and
$$\sum_{m = M_0}^{\infty} \bigl(40 Q m + C_5 m^2\bigr) 2^{-\frac{1}{2}\eta_0 m} < \varepsilon.$$
Since $\tilde{\gamma}_m/\gamma_m = 2^{\eta_0 m}$ increases and $\gamma_m$ decreases with $m$, we have $\frac{1}{2}\tilde{\gamma}_m > (2^\ell + 1)\gamma_m$, $Q\gamma_m \le 1$, $R_m \ge 17$, and $\ln R_m \ge c_0 m$ for all $m \ge M_0$.

For $m \ge M_0$ and $p \in \mathcal{S}_m(Q)$, set $D_m(p) := \prod_{i, l \in p,\, i < l} (E_l(H_m) - E_i(H_m))^2$ (with $D_m(p) := 1$ if $|p| = 1$). Since $|E_l(H_m) - E_i(H_m)| \le (Q - 1)\gamma_m < 1$, on $\Omega_m$ we have $D_m(p) \in (0, 1]$.

Fix $r \in \{0, 1, \dots, K - 1\}$, set $m_0 := M_0 + r$, and put $m_j := m_0 + jK$ for $j \ge 0$. By Lemma 3.1, $\mathbb{P}(\Omega_{m_0}) = 1$, and on $\Omega_{m_0}$ the random variable $\max_{p \in \mathcal{S}_{m_0}(Q)} \ln(1/D_{m_0}(p))$ (with $\max \emptyset := 0$) is finite. By continuity of probability from below, choose $L_0 \ge 1$ such that
$$\mathcal{E}_0 := \Omega_{m_0} \cap \bigl\{\forall p \in \mathcal{S}_{m_0}(Q),\; \ln(1/D_{m_0}(p)) \le L_0\bigr\} \in \mathcal{F}_{m_0}$$
satisfies $\mathbb{P}(\mathcal{E}_0) \ge 1 - \varepsilon$.

Define a sequence of random patch families $\mathcal{A}_{m_j} \subseteq \mathcal{S}_{m_j}(Q)$ inductively, with $\mathcal{A}_{m_j} = \emptyset$ on $\Omega_{m_j}^c$. At $j = 0$, set $\mathcal{A}_{m_0} := \mathcal{S}_{m_0}(Q)$ on $\mathcal{E}_0$ and $\mathcal{A}_{m_0} := \emptyset$ on $\mathcal{E}_0^c$. Given $\mathcal{A}_m$ at $m = m_j$, put $\mathcal{A}_m^{\mathrm{good}} := \mathcal{A}_m \cap \mathcal{S}_m^{\mathrm{good}}(Q)$, and define on $\Omega_{m+K}$
$$\mathcal{A}_{m + K} := \bigcup_{p \in \mathcal{A}_m^{\mathrm{good}}} \bigcup_{\substack{\sigma \in \{\pm 1\}^K \\ \mathcal{E}_{\mathrm{BS}}(p, \sigma) \text{ holds}}} \mathrm{ch}(p, \sigma),$$
and $\mathcal{A}_{m+K} := \emptyset$ on $\Omega_{m+K}^c$. Each $p' \in \mathrm{ch}(p, \sigma)$ satisfies $|p'| \le |p| \le Q$, so $\mathcal{A}_{m+K} \subseteq \mathcal{S}_{m+K}(Q)$. Because the intervals $I_{p, \sigma}^{(1)}$ are pairwise disjoint over all $(p, \sigma)$ in the union, the families $\mathrm{ch}(p, \sigma)$ are pairwise disjoint. Furthermore, for each fixed contiguous subset $p \subseteq [2^m]$, the events $\{p \in \mathcal{A}_m\}$ and $\{p \in \mathcal{A}_m^{\mathrm{good}}\}$ are Borel-measurable in $\omega_m := (h_i, g_i)_{n_B+1 \le i \le m}$ (by induction, using continuity of $E_a(H_m)$ and Lemma 3.1), $\{p \in \mathcal{A}_m^{\mathrm{good}}\} \cap \mathcal{E}_{\mathrm{BS}}(p, \sigma)$ is Borel-measurable in $(\omega_m, h)$ where $h = (h_{m+1}, \dots, h_{m+K})$, and for each fixed contiguous $p' \subseteq [2^{m+K}]$, $\{p' \in \mathcal{A}_{m+K}\}$ is Borel-measurable in $\omega_{m+K}$.

Set $a_m := 2^{-m}\sum_{p \in \mathcal{A}_m} |p|$. At $m_0$, Lemma 3.2 gives
$$\mathbb{E}[1 - a_{m_0}] \le \mathbb{P}(\mathcal{E}_0^c) + \mathbb{E}\!\left[2^{-m_0}\sum_{p \in \mathcal{P}_{m_0},\, |p| > Q} |p|\right] < \varepsilon + 3\varepsilon = 4\varepsilon.$$
At step $m = m_j \to m + K$, on $\Omega_{m+K}$ we have $\sum_{p' \in \mathcal{A}_{m+K}} |p'| = \sum_{p \in \mathcal{A}_m^{\mathrm{good}}} \sum_{\sigma \in \{\pm 1\}^K} |p|\,\mathbf{1}_{\mathcal{E}_{\mathrm{BS}}(p, \sigma)}$. Since $\mathbb{P}(\Omega_{m+K}^c) = 0$,
$$\mathbb{E}[a_m - a_{m+K}] = \mathbb{E}\!\left[2^{-m}\sum_{p \in \mathcal{A}_m \setminus \mathcal{A}_m^{\mathrm{good}}} |p|\right] + \mathbb{E}\!\left[2^{-(m+K)}\sum_{p \in \mathcal{A}_m^{\mathrm{good}}} |p| \sum_{\sigma \in \{\pm 1\}^K} \mathbf{1}_{\mathcal{E}_{\mathrm{BS}}(p, \sigma)^c}\right].$$
The first term is at most $40 Q m 2^{-\frac{1}{2}\eta_0 m}$ by (4.8). In the second term, integrating over $h$ (independent of $\omega_m$) via Tonelli's theorem and Lemma 4.2(b), and using $\sum_{p \in \mathcal{A}_m^{\mathrm{good}}} |p| \le 2^m$, gives at most $C_5 m^2 2^{-\frac{1}{2}\eta_0 m}$. Summing over $j = 0, \dots, J - 1$ yields, for every $J \ge 0$,
$$\mathbb{E}[1 - a_{m_J}] < 4\varepsilon + \sum_{j = 0}^{J - 1} \bigl(40 Q m_j + C_5 m_j^2\bigr) 2^{-\frac{1}{2}\eta_0 m_j} < 5\varepsilon. \tag{4.12}$$

Next, define the nonnegative, finite, $\mathcal{F}_{m_j}$-measurable random variable
$$W_m := 2^{-m} \sum_{p \in \mathcal{A}_m} |p|\,\ln\frac{1}{D_m(p)} \qquad (m = m_j).$$
At $j = 0$, $W_{m_0} \le L_0$ everywhere, so $\mathbb{E}[W_{m_0}] \le L_0$. For $m = m_j$, write $g = (g_{m+1}, \dots, g_{m+K}) = t u$ via Lemma 4.1(a). Because $g$ is independent of $(\omega_m, h)$ and $t, u$ are independent, $t$ is independent of $(\omega_m, h, u)$ with density $\rho_K$ on $(0, 1/2]$. For each fixed contiguous $p \subseteq [2^m]$ and $\sigma \in \{\pm 1\}^K$, set
$$Z_{p, \sigma}(\omega_m, h, g) := \mathbf{1}_{\Omega_{m+K}}\, \mathbf{1}_{\{p \in \mathcal{A}_m^{\mathrm{good}}\}}\, \mathbf{1}_{\mathcal{E}_{\mathrm{BS}}(p, \sigma)} \sum_{p' \in \mathrm{ch}(p, \sigma)} |p'|\,\ln\frac{1}{D_{m+K}(p')} \ge 0,$$
so that $W_{m+K} = 2^{-(m+K)} \sum_{p, \sigma} Z_{p, \sigma}(\omega_m, h, t u)$ (with $Z_{p, \sigma}$ understood as $0$ whenever any of its three indicators vanishes). Fix $(\omega_m, h, u)$ such that $p \in \mathcal{A}_m^{\mathrm{good}}$ and $\mathcal{E}_{\mathrm{BS}}(p, \sigma)$ holds (otherwise $Z_{p, \sigma} \equiv 0$). Let $D_{p, \sigma}(z)$ be the Hankel discriminant of Lemma 4.3 applied to $H_{m+K}(z; u)$ on $\mathcal{R}_{p, \sigma}^{(1)}$ with $R_* = 2 R_m$ and $z_0 = E_{\min}(p) + \sigma \cdot h$. By (4.7) and $Q\gamma_m \le 1$, we have $\mathrm{diam}(\mathcal{R}_{p, \sigma}^{(1)}) < Q\gamma_m \le 1$, so $D_{p, \sigma}$ is holomorphic on $D(0, 2 R_m) \supset \overline{D(0, R_m)}$ and $|D_{p, \sigma}(z)| \le 1$ for all $z \in D(0, 2 R_m)$. At $z = 0$, the eigenvalues in $(\mathcal{R}_{p, \sigma}^{(1)})^\circ$ are $\{E_b(H_m) + \sigma \cdot h : b \in p\}$, so $D_{p, \sigma}(0) = D_m(p) \in (0, 1]$. For every $s \in (0, 1/2]$ with $D_{p, \sigma}(s) \neq 0$ (evaluating $H_{m+K}$ and its patches at $g = s u$, i.e., $H_{m+K}(s; u)$):
- if $(\omega_m, h, s u) \in \Omega_{m+K}$, then $D_{p, \sigma}(s) = \prod_{x, y \in B_{p, \sigma},\, x < y} (E_y(H_{m+K}) - E_x(H_{m+K}))^2$ is a product of factors in $(0, 1]$, and for each $p' \in \mathrm{ch}(p, \sigma)$, $D_{m+K}(p')$ is a sub-product (equal to $1$ if $|p'| = 1$), so $0 < D_{p, \sigma}(s) \le D_{m+K}(p') \le 1$ and hence $Z_{p, \sigma}(\omega_m, h, s u) \le |p|\ln(1/|D_{p, \sigma}(s)|)$;
- if $(\omega_m, h, s u) \notin \Omega_{m+K}$, then $Z_{p, \sigma}(\omega_m, h, s u) = 0 \le |p|\ln(1/|D_{p, \sigma}(s)|)$ since $|D_{p, \sigma}(s)| \le 1$.

Applying Lemma 4.1(b) to $f(z) := D_{p, \sigma}(z) / D_m(p)$ with $R = R_m \ge 17$, $K \ge 3$, and $M := 1/D_m(p) \ge 1$ (noting that $D_{p, \sigma}$ has only finitely many zeros in $(0, 1/2]$) gives
$$\int_0^{1/2} Z_{p, \sigma}(\omega_m, h, s u)\,\rho_K(s)\,ds \le |p|\left(\ln\frac{1}{D_m(p)} + \int_0^{1/2} \ln\frac{1}{|f(s)|}\,\rho_K(s)\,ds\right) \le |p|\left(1 + \frac{9\ln K}{\ln R_m}\right)\ln\frac{1}{D_m(p)}.$$
Since $\ln(1/D_m(p)) \ge 0$, dropping the indicators of $\mathcal{E}_{\mathrm{BS}}(p, \sigma)$ and $\mathcal{S}_m^{\mathrm{good}}(Q)$, integrating over $(\omega_m, h, u)$ by Tonelli's theorem, summing over $p$ and $\sigma \in \{\pm 1\}^K$, and dividing by $2^{m+K}$ yields
$$\mathbb{E}[W_{m+K}] \le \left(1 + \frac{9\ln K}{\ln R_m}\right)\mathbb{E}[W_m].$$
Iterating from $j = 0$ to $J - 1$ and applying (4.11) gives $\mathbb{E}[W_{m_J}] \le L_0 e^{1/2} (m_J / m_0)^{1/2}$.

For any $p \in \mathcal{A}_{m_J}$ with $|p| \ge 2$, putting $i_0 := \min p$, we have $0 < E_{i_0 + 1}(H_{m_J}) - E_{i_0}(H_{m_J}) \le \gamma_{m_J}$ while all other factors in $D_{m_J}(p)$ lie in $(0, 1]$, so $D_{m_J}(p) \le \gamma_{m_J}^2$ and $\ln(1/D_{m_J}(p)) \ge 2\ln(1/\gamma_{m_J}) = 2(1 + 2\eta_0)(\ln 2) m_J > 2(\ln 2) m_J$. Every index in $[2^{m_J}] \setminus \mathrm{Sing}_{m_J}$ either lies outside $\bigcup_{p \in \mathcal{A}_{m_J}} p$ or lies in some $p \in \mathcal{A}_{m_J}$ with $|p| \ge 2$. Therefore, using (4.12),
$$\mathbb{E}[1 - S_{m_J}] \le \mathbb{E}[1 - a_{m_J}] + \frac{\mathbb{E}[W_{m_J}]}{2(\ln 2) m_J} \le 5\varepsilon + \frac{L_0 e^{1/2}}{2(\ln 2)\sqrt{m_0 m_J}}.$$
Letting $J \to \infty$ gives $\limsup_{J \to \infty} \mathbb{E}[1 - S_{M_0 + r + JK}] \le 5\varepsilon$ for each $r \in \{0, 1, \dots, K - 1\}$. Since every $m \ge M_0$ lies in one of these $K$ arithmetic progressions, $\limsup_{m \to \infty} \mathbb{E}[1 - S_m] \le 5\varepsilon$. As $\varepsilon \in (0, 1)$ is arbitrary and $1 - S_m \ge 0$, $\lim_{m \to \infty} \mathbb{E}[1 - S_m] = 0$. $\square$

### 4.4. Anti-resonance dissolution (proof of Theorem 1.2)

*Proof of Theorem 1.2.* For $m \ge n_B$, recall $G_m = \{a \in \mathrm{Sing}_m : \min_{b \in [2^m]} |E_a(H_m) + E_b(H_m)| > \gamma_m/8\}$, and define
$$\mathrm{Pair}_m := \bigl\{a \in \mathrm{Sing}_m : \exists b \in \mathrm{Sing}_m \text{ with } |E_a(H_m) + E_b(H_m)| \le \gamma_m / 8\bigr\}.$$
Then $G_m \cap \mathrm{Pair}_m = \emptyset$. For each $a \in \mathrm{Pair}_m$, if $b \in \mathrm{Sing}_m$ satisfies $|E_a(H_m) + E_b(H_m)| \le \gamma_m/8$, then every $b' \in [2^m] \setminus \{b\}$ satisfies $|E_a(H_m) + E_{b'}(H_m)| \ge |E_b(H_m) - E_{b'}(H_m)| - |E_a(H_m) + E_b(H_m)| > \gamma_m - \gamma_m/8 = \frac{7}{8}\gamma_m > \gamma_m/8$. Hence the partner $b =: \tau_m(a) \in \mathrm{Sing}_m$ is unique (possibly $\tau_m(a) = a$), and by symmetry $\tau_m(a) \in \mathrm{Pair}_m$ with $\tau_m(\tau_m(a)) = a$; in particular, $\tau_m : \mathrm{Pair}_m \to \mathrm{Pair}_m$ is injective. Moreover, let $N_m := [2^m] \setminus \mathrm{Sing}_m$. Every $a \in \mathrm{Sing}_m \setminus (G_m \cup \mathrm{Pair}_m)$ satisfies $|E_a(H_m) + E_b(H_m)| \le \gamma_m/8$ for some $b \in N_m$. For each $b \in N_m$, at most one $a \in \mathrm{Sing}_m$ can satisfy this, since two distinct $a_1, a_2 \in \mathrm{Sing}_m$ would give $|E_{a_1}(H_m) - E_{a_2}(H_m)| \le \gamma_m/4 < \gamma_m$. Thus
$$\bigl|[2^m] \setminus (G_m \cup \mathrm{Pair}_m)\bigr| \le 2|N_m| = 2 \cdot 2^m (1 - S_m). \tag{4.13}$$

Fix $\varepsilon \in (0, 1)$, and set $C_5' := C_5(1)$ from Lemma 4.2. By Proposition 4.5, choose an integer $M_0 \ge \max(n_B + 1, K, \lceil 12/\eta_0 \rceil)$ such that $\mathbb{E}[1 - S_m] < \varepsilon$ for all $m \ge M_0$ and
$$\sum_{m = M_0}^{\infty} \bigl(120 m + 2 C_5' m^2\bigr) 2^{-\frac{1}{2}\eta_0 m} < \varepsilon.$$
Fix $r \in \{0, 1, \dots, K - 1\}$, set $m_0 := M_0 + r$, and put $m_j := m_0 + jK$ for $j \ge 0$. Since $\mathbb{P}(\Omega_{m_0}) = 1$ and $\Delta_+(m_0) > 0$ on $\Omega_{m_0}$, choose $L_0^+ \ge 1$ such that
$$\mathcal{E}_0^+ := \Omega_{m_0} \cap \Bigl\{\forall a \in \mathrm{Pair}_{m_0},\; \ln\frac{1}{|E_a(H_{m_0}) + E_{\tau_{m_0}(a)}(H_{m_0})|} \le L_0^+\Bigr\} \in \mathcal{F}_{m_0}$$
satisfies $\mathbb{P}(\mathcal{E}_0^+) \ge 1 - \varepsilon$.

We define inductively disjoint subsets $F_{m_j}^{\mathrm{al}} \subseteq G_{m_j}$ and $P_{m_j}^{\mathrm{al}} \subseteq \mathrm{Pair}_{m_j}$, both empty on $\Omega_{m_j}^c$. At $j = 0$, set $F_{m_0}^{\mathrm{al}} := G_{m_0}$ and $P_{m_0}^{\mathrm{al}} := \mathrm{Pair}_{m_0}$ on $\mathcal{E}_0^+$, and both empty on $(\mathcal{E}_0^+)^c$. Given $(F_m^{\mathrm{al}}, P_m^{\mathrm{al}})$ at $m = m_j$, let $B_m^{(1)} := \{a \in \mathrm{Sing}_m : \{a\} \notin \mathcal{S}_m^{\mathrm{good}}(1)\}$ and $B_m^{(2)} := G_m \setminus G_m^{\mathrm{ag}}$, and set
$$F_m^{\mathrm{good}} := F_m^{\mathrm{al}} \setminus \bigl(B_m^{(1)} \cup B_m^{(2)}\bigr), \qquad P_m^{\mathrm{good}} := \bigl\{a \in P_m^{\mathrm{al}} : a \notin B_m^{(1)} \text{ and } \tau_m(a) \notin B_m^{(1)}\bigr\}.$$
Since $F_m^{\mathrm{al}} \cap P_m^{\mathrm{al}} = \emptyset$ and $\tau_m$ is injective, Lemma 4.4 (with $Q = 1$) gives
$$\bigl|F_m^{\mathrm{al}} \setminus F_m^{\mathrm{good}}\bigr| + \bigl|P_m^{\mathrm{al}} \setminus P_m^{\mathrm{good}}\bigr| \le 2|B_m^{(1)}| + |B_m^{(2)}| \le 120 m\, 2^{-\frac{1}{2}\eta_0 m} \cdot 2^m. \tag{4.14}$$

For each $a \in F_m^{\mathrm{good}}$ and $\sigma \in \{\pm 1\}^K$, let $\mathcal{E}_{\mathrm{BS}}^{\mathrm{emp}}(-a, -\sigma)$ be the event of Lemma 4.2 (with $Q = 1$) applied to $(J_{-a}, \Gamma_{-a, 0}^{\mathrm{emp}}, \rho = \gamma_m/16, d_{0, -a}, -\sigma)$, and set $\mathcal{G}(a, \sigma) := \mathcal{E}_{\mathrm{BS}}(\{a\}, \sigma) \cap \mathcal{E}_{\mathrm{BS}}^{\mathrm{emp}}(-a, -\sigma)$. For each $a \in P_m^{\mathrm{good}}$ and $\sigma \in \{\pm 1\}^K$, set $\mathcal{G}(a, \sigma) := \mathcal{E}_{\mathrm{BS}}(\{a\}, \sigma) \cap \mathcal{E}_{\mathrm{BS}}(\{\tau_m(a)\}, -\sigma)$. In both cases, Lemma 4.2(b) (with $Q = 1$) and a union bound give $\mathbb{P}_h(\mathcal{G}(a, \sigma)^c) \le 2 C_5' m^2 2^{-\frac{1}{2}\eta_0 m}$.

Whenever $a \in F_m^{\mathrm{good}} \cup P_m^{\mathrm{good}}$ and $\mathcal{G}(a, \sigma)$ holds, $\mathcal{E}_{\mathrm{BS}}(\{a\}, \sigma)$ holds, so by (4.10) there is a unique index $\chi(a, \sigma) \in [2^{m+K}]$ with $E_{\chi(a, \sigma)}(H_{m+K}) \in I_{\{a\}, \sigma}^{(1)}$, and $\chi(a, \sigma) \in \mathrm{Sing}_{m+K}$. Moreover, by the disjointness of $I_{\{a\}, \sigma}^{(1)}$ established in Section 4.2, the map $(a, \sigma) \mapsto \chi(a, \sigma)$ is injective over all $(a, \sigma) \in (F_m^{\mathrm{good}} \cup P_m^{\mathrm{good}}) \times \{\pm 1\}^K$ for which $\mathcal{G}(a, \sigma)$ holds. Check the two cases at $H_{m+K} = H_{m+K}(t; u)$ (where $g = t u$):

- *Free case ($a \in F_m^{\mathrm{good}}$).* Consider $\mathcal{R}_{-a, -\sigma}^{\mathrm{emp}} := \mathcal{R}_{-a, 0}^{\mathrm{emp}} - \sigma \cdot h$. For $H_{m+K}(0; u) = H_{m, K}^{(0)}$, every eigenvalue $E_c(H_m) + \tau \cdot h$ lies outside $\mathcal{R}_{-a, -\sigma}^{\mathrm{emp}}$: for $\tau = -\sigma$ because $|E_c(H_m) + E_a(H_m)| > \gamma_m/8 > \gamma_m/16$, and for $\tau \neq -\sigma$ because $\mathrm{dist}(E_c(H_m) + (\tau + \sigma)\cdot h, J_{-a}) \ge \gamma_m/16$ on $\mathcal{E}_{\mathrm{gap}}$. By Lemmas 4.2(a) and 4.3, $H_{m+K}$ has no eigenvalue in $\mathcal{R}_{-a, -\sigma}^{\mathrm{emp}}$, so $|E_y(H_{m+K}) + E_a(H_m) + \sigma \cdot h| > \gamma_m/16$ for every $y \in [2^{m+K}]$. Since $x := \chi(a, \sigma)$ satisfies $|E_x(H_{m+K}) - (E_a(H_m) + \sigma \cdot h)| < \gamma_m/32$, (1.14) gives
  $$|E_x(H_{m+K}) + E_y(H_{m+K})| > \frac{\gamma_m}{16} - \frac{\gamma_m}{32} = \frac{\gamma_m}{32} > \frac{\gamma_m}{64} > \frac{\gamma_{m+K}}{8} \qquad \forall y \in [2^{m+K}].$$
  Hence $\chi(a, \sigma) \in G_{m+K}$.

- *Paired case ($a \in P_m^{\mathrm{good}}$, $b := \tau_m(a)$).* For any fixed $u \in \partial[-1, 1]^K$, Lemmas 4.2(a) and 4.3 yield holomorphic functions $\lambda_{a, \sigma}, \lambda_{b, -\sigma}$ on $D(0, 2 R_m)$ giving the unique eigenvalues of $H_{m+K}(z; u)$ in $(\mathcal{R}_{\{a\}, \sigma}^{(1)})^\circ$ and $(\mathcal{R}_{\{b\}, -\sigma}^{(1)})^\circ$, respectively. (Because $-\sigma \neq \sigma$, the intervals $I_{\{a\}, \sigma}^{(1)}$ and $I_{\{b\}, -\sigma}^{(1)}$ are disjoint even when $b = a$.) Set $\Psi_{a, \sigma}(z) := \lambda_{a, \sigma}(z) + \lambda_{b, -\sigma}(z)$. Then $\Psi_{a, \sigma}$ is holomorphic on $D(0, 2 R_m)$, $\Psi_{a, \sigma}(0) = (E_a(H_m) + \sigma \cdot h) + (E_b(H_m) - \sigma \cdot h) = E_a(H_m) + E_b(H_m) \neq 0$ (since the realization lies in $\Omega_m$), and since each square $\mathcal{R}_{\{c\}, \pm\sigma}^{(1)}$ has half-side $\gamma_m/32$ (so distance from center to any point is at most $\frac{\sqrt{2}}{32}\gamma_m$) and $\gamma_m < 1$,
  $$|\Psi_{a, \sigma}(z)| \le |E_a(H_m) + E_b(H_m)| + \frac{\sqrt{2}}{32}\gamma_m + \frac{\sqrt{2}}{32}\gamma_m \le \left(\frac{1}{8} + \frac{\sqrt{2}}{16}\right)\gamma_m < \frac{\gamma_m}{4} < 1 \qquad \forall z \in D(0, 2 R_m).$$
  At $z = t \in [0, 1/2]$, let $x := \chi(a, \sigma) \in \mathrm{Sing}_{m+K}$ and let $y_0 \in \mathrm{Sing}_{m+K}$ be the unique index with $E_{y_0}(H_{m+K}) = \lambda_{b, -\sigma}(t) \in I_{\{b\}, -\sigma}^{(1)}$ (so $y_0 \neq x$). For every $y \in [2^{m+K}] \setminus \{y_0\}$, we have $E_y(H_{m+K}) \notin I_{\{b\}, -\sigma}^{(2)}$, so $|E_y(H_{m+K}) - (E_b(H_m) - \sigma \cdot h)| > \gamma_m/2$. Writing $E_x + E_y = (E_y - E_b + \sigma \cdot h) + (E_a + E_b) + (E_x - E_a - \sigma \cdot h)$ and using (1.14),
  $$|E_x(H_{m+K}) + E_y(H_{m+K})| > \left(\frac{1}{2} - \frac{1}{8} - \frac{1}{32}\right)\gamma_m = \frac{11}{32}\gamma_m > \frac{\gamma_m}{64} > \frac{\gamma_{m+K}}{8}.$$
  Consequently, if $|\Psi_{a, \sigma}(t)| > \gamma_{m+K}/8$, then $x \in G_{m+K}$; if $|\Psi_{a, \sigma}(t)| \le \gamma_{m+K}/8$, then $x \in \mathrm{Pair}_{m+K}$ with $\tau_{m+K}(x) = y_0$ and $|E_x(H_{m+K}) + E_{\tau_{m+K}(x)}(H_{m+K})| = |\Psi_{a, \sigma}(t)|$.

On $\Omega_{m+K}$, define $A_{m+K}^+ := \{\chi(a, \sigma) : a \in F_m^{\mathrm{good}} \cup P_m^{\mathrm{good}},\, \sigma \in \{\pm 1\}^K,\, \mathcal{G}(a, \sigma) \text{ holds}\}$, $F_{m+K}^{\mathrm{al}} := A_{m+K}^+ \cap G_{m+K}$, and $P_{m+K}^{\mathrm{al}} := A_{m+K}^+ \cap \mathrm{Pair}_{m+K}$ (by the two cases above, $A_{m+K}^+ \subseteq G_{m+K} \cup \mathrm{Pair}_{m+K}$, so $|F_{m+K}^{\mathrm{al}}| + |P_{m+K}^{\mathrm{al}}| = |A_{m+K}^+|$); on $\Omega_{m+K}^c$, set both to $\emptyset$. As in Proposition 4.5, membership in $F_m^{\mathrm{al}}, P_m^{\mathrm{al}}$ is Borel-measurable in $\omega_m$ and $\mathcal{G}(a, \sigma)$ is Borel-measurable in $(\omega_m, h)$. Put $a_m^+ := 2^{-m}(|F_m^{\mathrm{al}}| + |P_m^{\mathrm{al}}|)$. By (4.13), $\mathbb{E}[1 - a_{m_0}^+] \le \mathbb{P}((\mathcal{E}_0^+)^c) + 2\mathbb{E}[1 - S_{m_0}] < 3\varepsilon$. By injectivity of $\chi$, $\mathbb{P}(\Omega_{m+K}^c) = 0$, (4.14), and $\mathbb{P}_h(\mathcal{G}(a, \sigma)^c) \le 2 C_5' m^2 2^{-\frac{1}{2}\eta_0 m}$, we have $\mathbb{E}[a_m^+ - a_{m+K}^+] \le (120 m + 2 C_5' m^2) 2^{-\frac{1}{2}\eta_0 m}$, so for all $J \ge 0$,
$$\mathbb{E}[1 - a_{m_J}^+] < 3\varepsilon + \varepsilon = 4\varepsilon.$$

Define the nonnegative, finite, $\mathcal{F}_{m_j}$-measurable random variable
$$W_m^+ := 2^{-m} \sum_{a \in P_m^{\mathrm{al}}} \ln\frac{1}{|E_a(H_m) + E_{\tau_m(a)}(H_m)|} \qquad (m = m_j),$$
noting that $0 < |E_a(H_m) + E_{\tau_m(a)}(H_m)| \le \gamma_m/8 < 1$ on $\Omega_m$, and $W_{m_0}^+ \le L_0^+$. Because every free $(a, \sigma)$ maps into $G_{m+K}$, we have $W_{m+K}^+ = 2^{-(m+K)} \sum_{a \in [2^m]} \sum_{\sigma \in \{\pm 1\}^K} Z_{a, \sigma}^+(\omega_m, h, t u)$, where
$$Z_{a, \sigma}^+(\omega_m, h, g) := \mathbf{1}_{\Omega_{m+K}}\, \mathbf{1}_{\{a \in P_m^{\mathrm{good}}\}}\, \mathbf{1}_{\mathcal{G}(a, \sigma)}\, \mathbf{1}_{\{\chi(a, \sigma) \in \mathrm{Pair}_{m+K}\}}\, \ln\frac{1}{|E_{\chi(a, \sigma)}(H_{m+K}) + E_{\tau_{m+K}(\chi(a, \sigma))}(H_{m+K})|} \ge 0.$$
For fixed $(\omega_m, h, u)$ with $a \in P_m^{\mathrm{good}}$ ($b = \tau_m(a)$) and $\mathcal{G}(a, \sigma)$ holding (with $Z_{a, \sigma}^+$ understood as $0$ whenever any of its four indicators vanishes), and for every $s \in (0, 1/2]$ with $\Psi_{a, \sigma}(s) \neq 0$, since $|\Psi_{a, \sigma}(s)| < 1$ implies $\ln(1/|\Psi_{a, \sigma}(s)|) > 0$, we have $Z_{a, \sigma}^+(\omega_m, h, s u) \le \ln(1/|\Psi_{a, \sigma}(s)|)$ (including when $\chi(a, \sigma) \in G_{m+K}$ or $(\omega_m, h, s u) \notin \Omega_{m+K}$). Applying Lemma 4.1(b) to $f(z) := \Psi_{a, \sigma}(z) / (E_a(H_m) + E_b(H_m))$ with $R = R_m \ge 17$ and $M := 1/|E_a(H_m) + E_b(H_m)| > 1$ gives
$$\int_0^{1/2} Z_{a, \sigma}^+(\omega_m, h, s u)\,\rho_K(s)\,ds \le \left(1 + \frac{9\ln K}{\ln R_m}\right) \ln\frac{1}{|E_a(H_m) + E_b(H_m)|}.$$
By Tonelli's theorem, $\mathbb{E}[W_{m+K}^+] \le \bigl(1 + \frac{9\ln K}{\ln R_m}\bigr)\mathbb{E}[W_m^+]$, and iterating via (4.11) gives $\mathbb{E}[W_{m_J}^+] \le L_0^+ e^{1/2} (m_J / m_0)^{1/2}$.

Every $a \in P_{m_J}^{\mathrm{al}}$ satisfies $\ln(1/|E_a(H_{m_J}) + E_{\tau_{m_J}(a)}(H_{m_J})|) \ge \ln(8/\gamma_{m_J}) > \ln(1/\gamma_{m_J}) > (\ln 2) m_J$. Since $F_{m_J}^{\mathrm{al}} \subseteq G_{m_J}$, we have $1 - 2^{-m_J}|G_{m_J}| \le (1 - a_{m_J}^+) + 2^{-m_J}|P_{m_J}^{\mathrm{al}}|$, and hence
$$\mathbb{E}\!\left[1 - \frac{|G_{m_J}|}{2^{m_J}}\right] \le 4\varepsilon + \frac{L_0^+ e^{1/2}}{(\ln 2)\sqrt{m_0 m_J}}.$$
Letting $J \to \infty$ gives $\limsup_{J \to \infty} \mathbb{E}[1 - 2^{-m_J}|G_{m_J}|] \le 4\varepsilon$ for each $r \in \{0, 1, \dots, K - 1\}$, hence $\limsup_{m \to \infty} \mathbb{E}[1 - 2^{-m}|G_m|] \le 4\varepsilon$. Letting $\varepsilon \downarrow 0$ completes the proof. $\square$

---

## 5. Proof of the Poisson Limit (Theorem 1.1)

Throughout this section, let $m = m(n) = \lfloor \varrho n \rfloor$ and $k = k(n) = n - m$ be as in (1.15), and write $h = (h_{m+1}, \dots, h_n)$ whenever $m > n_B$ and $k \ge 2$ (which holds for all $n \ge \max(\lceil (n_B + 1)/\varrho \rceil, \lceil 2/(1 - \varrho) \rceil)$).

### 5.1. Local central limit theorem for typical sign matrices

**Lemma 5.1** (Characteristic function bounds and local central limit theorem). *Let $\psi(t) := \mathbb{E}[e^{i t h_{n_B+1}}] = \frac{\sin(t/2)}{t/2}$ for $t \neq 0$, with $\psi(0) := 1$.*

*(a) For $|t| \le 2$, we have $\psi(t) \ge 5/6$, $\psi(t) \le e^{-t^2/30}$, and $|\ln \psi(t) + t^2/24| \le t^4/960$. For $|t| \ge 2$, we have $|\psi(t)| \le \min(9/10, 2/|t|)$. Consequently, for every $\delta \in (0, 1]$ and $|t| \ge \delta$, $|\psi(t)| \le e^{-\delta^2/30}$.*

*(b) For every integer $k \ge 2$, every $\sigma \in \{\pm 1\}^k$, and $h \sim \mathrm{Unif}([-1/2, 1/2]^k)$, the random variable $\sigma \cdot h$ has a bounded continuous density $f_k$ (independent of $\sigma$) satisfying $\|f_k\|_\infty \le 8/\sqrt{k}$.*

*(c) Fix an integer $r \ge 1$. There exists a constant $\widetilde{C}_r < \infty$ depending only on $r$ such that for every integer $k \ge 2^{4(r+1)}$ and every matrix $\Sigma \in \{\pm 1\}^{r \times k}$ whose column counts $m_\tau(\Sigma) := \#\{l \in [k] : c_l = \tau\}$ (where $c_1, \dots, c_k \in \{\pm 1\}^r$ are the columns of $\Sigma$) satisfy $|m_\tau(\Sigma) - k 2^{-r}| \le k^{3/4}$ for all $\tau \in \{\pm 1\}^r$, we have $\mathrm{rank}(\Sigma) = r$, and $\Sigma h$ has a bounded continuous density $f_\Sigma$ on $\mathbb{R}^r$ satisfying*
$$\sup_{y \in \mathbb{R}^r} \left|f_\Sigma(y) - \prod_{j = 1}^{r} \phi_{s^2 k}(y_j)\right| \le \widetilde{C}_r\, k^{-r/2 - 1/4}. \tag{5.1}$$

*Proof.* For (a), write $x := t/2$. If $|t| \le 2$, then $|x| \le 1$, and in the alternating series $\psi(t) = \sum_{j=0}^\infty (-1)^j \frac{x^{2j}}{(2j+1)!}$ the ratio of consecutive magnitudes is $\frac{x^2}{(2j+2)(2j+3)} \le \frac{1}{6} < 1$, so
$$1 - \frac{x^2}{6} \le \psi(t) \le 1 - \frac{x^2}{6} + \frac{x^4}{120}.$$
Hence $\psi(t) \ge 5/6$. Also $\frac{x^2}{6} - \frac{x^4}{120} \ge \frac{19}{120} x^2 = \frac{19}{480} t^2 \ge \frac{1}{30} t^2$ (as $19 > 16$), so $\psi(t) \le 1 - t^2/30 \le e^{-t^2/30}$. Setting $y := 1 - \psi(t)$, we have $0 \le \frac{x^2}{6} - y \le \frac{x^4}{120} = \frac{t^4}{1920} \le \frac{t^4}{960}$ and $0 \le y \le \frac{x^2}{6} \le \frac{1}{6}$, so
$$0 \le -\ln(1 - y) - y = \sum_{j = 2}^{\infty} \frac{y^j}{j} \le \frac{y^2}{2(1 - y)} \le \frac{3}{5} y^2 \le \frac{3}{5} \cdot \frac{x^4}{36} = \frac{x^4}{60} = \frac{t^4}{960}.$$
Since $\ln \psi(t) + \frac{t^2}{24} = (\frac{x^2}{6} - y) - (-\ln(1 - y) - y)$ is the difference of two numbers in $[0, t^4/960]$, we obtain $|\ln \psi(t) + t^2/24| \le t^4/960$.

If $|t| \ge 2$, then $|\psi(t)| = |\sin x|/|x| \le 1/|x| = 2/|t|$. For $1 \le u \le \pi/2$, the function $u\cos u - \sin u$ vanishes at $0$ and has derivative $-u\sin u \le 0$ on $[0, \pi/2]$, so $\frac{d}{du}(\frac{\sin u}{u}) = \frac{u\cos u - \sin u}{u^2} \le 0$; hence for $2 \le |t| \le \pi$, $0 < \psi(t) \le \psi(2) \le 1 - \frac{1}{6} + \frac{1}{120} = \frac{101}{120} < \frac{9}{10}$. For $|t| > \pi$, $|\psi(t)| < 2/\pi < 2/3 < 9/10$ (since $\pi > 3$). Thus $|\psi(t)| \le \min(9/10, 2/|t|)$ for $|t| \ge 2$. Finally, for $\delta \in (0, 1]$, we have $e^{-\delta^2/30} \ge e^{-1/30} \ge 1 - \frac{1}{30} = \frac{29}{30} > \frac{9}{10}$, so $|\psi(t)| \le e^{-\delta^2/30}$ for all $|t| \ge \delta$.

For (b), since $\psi$ is even, $\mathbb{E}[e^{i t (\sigma \cdot h)}] = \psi(t)^k$. For $k \ge 2$, using (a) and $\int_{|t| \ge 2} 4 t^{-2}\,dt = 4$,
$$\frac{1}{2\pi}\int_{\mathbb{R}} |\psi(t)|^k\,dt \le \frac{1}{2\pi}\int_{\mathbb{R}} e^{-k t^2 / 30}\,dt + \frac{1}{2\pi}\left(\frac{9}{10}\right)^{k - 2} \int_{|t| \ge 2} \frac{4}{t^2}\,dt = \frac{\sqrt{30}}{2\sqrt{\pi}\sqrt{k}} + \frac{2}{\pi}\left(\frac{9}{10}\right)^{k - 2}.$$
By Bernoulli's inequality, $(10/9)^{k-2} = (1 + 1/9)^{k-2} \ge 1 + (k - 2)/9 = (k + 7)/9 > k/9 > \sqrt{k}/9$ for $k \ge 2$. Since $\pi > 3$, we have $\frac{\sqrt{30}}{2\sqrt{\pi}} < \frac{6}{3} = 2$ and $\frac{18}{\pi} < 6$. Hence $\psi^k \in L^1(\mathbb{R})$, and by Fourier inversion $\sigma \cdot h$ has the bounded continuous density $f_k(x) = \frac{1}{2\pi}\int_{\mathbb{R}} e^{-itx} \psi(t)^k\,dt$ with $\|f_k\|_\infty \le 8/\sqrt{k}$.

For (c), write $m_\tau := m_\tau(\Sigma)$. Since $k \ge 2^{4(r+1)}$, we have $k^{1/4} \ge 2^{r+1}$, so $k^{3/4} \le \frac{1}{2} k 2^{-r}$ and therefore $m_\tau \ge m_* := \lceil k 2^{-r-1} \rceil \ge 2^{3(r+1)} \ge 64 \ge 4$ for every $\tau \in \{\pm 1\}^r$. In particular, $m_* - 2 \ge \frac{1}{2} m_* \ge k 2^{-r-2}$. Also, since $2^r = (1 + 1)^r > r$, we have $k^{7/16} \ge 2^{\frac{7}{4}(r+1)} > 2^r > r \ge \sqrt{r}$, so $\sqrt{r}\, k^{-7/16} < 1$ and $r^2 k^{-7/8} < 1$.

Define $\tau^{(1)} := (1, 1, \dots, 1) \in \{\pm 1\}^r$, and for $2 \le j \le r$ let $\tau^{(j)} \in \{\pm 1\}^r$ have $-1$ in coordinate $j$ and $+1$ in all other coordinates. Let $A \in \{\pm 1\}^{r \times r}$ be the matrix with rows $\tau^{(1)}, \dots, \tau^{(r)}$. Subtracting row $1$ from rows $2, \dots, r$ yields an upper-triangular matrix with diagonal $(1, -2, \dots, -2)$, so $\det A = (-2)^{r-1}$ and $|\det A| = 2^{r-1} \ge 1$. Since $m_{\tau^{(j)}} \ge 1$ for every $j \in [r]$, the columns of $\Sigma$ include $\tau^{(1)}, \dots, \tau^{(r)}$, so $\mathrm{rank}(\Sigma) = r$. Moreover, if $v = A\xi$, then $\xi_j = (v_1 - v_j)/2$ gives $|\xi_j| \le \|v\|_\infty$ for $2 \le j \le r$, and $\xi_1 = v_1 - \sum_{j=2}^r \xi_j$ gives $|\xi_1| \le r \|v\|_\infty$. Thus $\|\xi\|_\infty \le r \|v\|_\infty$ and $\|\xi\|_2 \le \sqrt{r}\,\|\xi\|_\infty \le r^{3/2} \|A\xi\|_\infty$.

The characteristic function of $\Sigma h$ is
$$\widehat{f}_\Sigma(\xi) := \mathbb{E}[e^{i \xi \cdot \Sigma h}] = \prod_{l = 1}^{k} \psi(\xi \cdot c_l) = \prod_{\tau \in \{\pm 1\}^r} \psi(\xi \cdot \tau)^{m_\tau} \qquad (\xi \in \mathbb{R}^r).$$
Since $|\psi| \le 1$ and $\tau^{(1)}, \dots, \tau^{(r)}$ are pairwise distinct, writing $v = A\xi$ gives $|\widehat{f}_\Sigma(\xi)| \le \prod_{j=1}^r |\psi(v_j)|^{m_*}$. Note that $\int_{\mathbb{R}} |\psi(u)|^2\,du \le \int_{-2}^2 1\,du + \int_{|u| \ge 2} 4 u^{-2}\,du = 8$. Substituting $v = A\xi$ ($d\xi = |\det A|^{-1} dv \le dv$) gives $\int_{\mathbb{R}^r} |\widehat{f}_\Sigma(\xi)|\,d\xi \le 8^r < \infty$, so by Fourier inversion $\Sigma h$ has the bounded continuous density $f_\Sigma(y) = (2\pi)^{-r} \int_{\mathbb{R}^r} e^{-i \xi \cdot y} \widehat{f}_\Sigma(\xi)\,d\xi$. Since $s^2 = 1/12$, we also have $\prod_{j=1}^r \phi_{s^2 k}(y_j) = (2\pi)^{-r} \int_{\mathbb{R}^r} e^{-i \xi \cdot y} e^{-k \|\xi\|_2^2 / 24}\,d\xi$, so
$$\sup_{y \in \mathbb{R}^r} \left|f_\Sigma(y) - \prod_{j = 1}^{r} \phi_{s^2 k}(y_j)\right| \le (2\pi)^{-r} \int_{\mathbb{R}^r} \bigl|\widehat{f}_\Sigma(\xi) - e^{-k \|\xi\|_2^2 / 24}\bigr|\,d\xi.$$

*Outer region ($\|\xi\|_2 > k^{-7/16}$).* Here $\|v\|_\infty \ge \delta_k := r^{-3/2} k^{-7/16} \in (0, 1]$, so some $j_0 \in [r]$ satisfies $|v_{j_0}| \ge \delta_k$. By (a), $|\psi(v_{j_0})|^{m_* - 2} \le e^{-(m_* - 2)\delta_k^2 / 30} \le e^{-\beta_r k^{1/8}}$ with $\beta_r := \frac{2^{-r-2}}{30 r^3} > 0$. Bounding the remaining factors by $\prod_{j=1}^r |\psi(v_j)|^2$ and substituting $v = A\xi$ yields
$$\int_{\|\xi\|_2 > k^{-7/16}} |\widehat{f}_\Sigma(\xi)|\,d\xi \le 8^r e^{-\beta_r k^{1/8}} \le 8^r (4r + 2)!\, \beta_r^{-(4r + 2)} k^{-r/2 - 1/4},$$
using $e^x \ge x^p / p!$ with $p = 4r + 2$ (so $p/8 = r/2 + 1/4$). For the Gaussian tail, using $e^{-k \|\xi\|_2^2 / 48} \le e^{-k^{1/8}/48} \le 2 \cdot 48^2 k^{-1/4} = 4608 k^{-1/4}$ (from $e^x \ge x^2/2$),
$$\int_{\|\xi\|_2 > k^{-7/16}} e^{-k \|\xi\|_2^2 / 24}\,d\xi \le 4608 k^{-1/4} \int_{\mathbb{R}^r} e^{-k \|\xi\|_2^2 / 48}\,d\xi = 4608 (48\pi)^{r/2} k^{-r/2 - 1/4}.$$

*Inner region ($\|\xi\|_2 \le k^{-7/16}$).* For every $\tau \in \{\pm 1\}^r$, $|\xi \cdot \tau| \le \sqrt{r}\,\|\xi\|_2 \le \sqrt{r}\, k^{-7/16} < 1 < 2$, so $\psi(\xi \cdot \tau) > 0$. Since $\sum_{\tau \in \{\pm 1\}^r} \tau_a \tau_b = 2^r \mathbf{1}_{\{a = b\}}$, we have $\sum_{\tau \in \{\pm 1\}^r} (\xi \cdot \tau)^2 = 2^r \|\xi\|_2^2$. Therefore $\widehat{f}_\Sigma(\xi) = \exp(-k\|\xi\|_2^2/24 + \mathcal{E}(\xi))$, where
$$\mathcal{E}(\xi) := \sum_{\tau \in \{\pm 1\}^r} m_\tau \left(\ln \psi(\xi \cdot \tau) + \frac{(\xi \cdot \tau)^2}{24}\right) - \sum_{\tau \in \{\pm 1\}^r} (m_\tau - k 2^{-r}) \frac{(\xi \cdot \tau)^2}{24}.$$
By (a), $\sum_\tau m_\tau = k$, $|\xi \cdot \tau| \le \sqrt{r}\,\|\xi\|_2$, and $|m_\tau - k 2^{-r}| \le k^{3/4}$,
$$|\mathcal{E}(\xi)| \le \frac{k r^2 \|\xi\|_2^4}{960} + \frac{2^r k^{3/4} \|\xi\|_2^2}{24}.$$
Since $r^2 \|\xi\|_2^2 \le r^2 k^{-7/8} < 1$ and $2^r k^{3/4} \le k/2$, we have $|\mathcal{E}(\xi)| \le (\frac{1}{960} + \frac{1}{48}) k \|\xi\|_2^2 \le \frac{1}{32} k \|\xi\|_2^2$ (as $\frac{1}{960} + \frac{1}{48} = \frac{21}{960} < \frac{30}{960} = \frac{1}{32}$). Using $|e^w - 1| \le |w| e^{|w|}$ and $\frac{1}{24} - \frac{1}{32} = \frac{1}{96}$, then substituting $\zeta = \sqrt{k}\,\xi$,
$$\int_{\|\xi\|_2 \le k^{-7/16}} \bigl|\widehat{f}_\Sigma(\xi) - e^{-k \|\xi\|_2^2 / 24}\bigr|\,d\xi \le k^{-r/2} \int_{\mathbb{R}^r} \left(\frac{r^2 \|\zeta\|_2^4}{960 k} + \frac{2^r \|\zeta\|_2^2}{24 k^{1/4}}\right) e^{-\|\zeta\|_2^2 / 96}\,d\zeta.$$
For $x = \|\zeta\|_2^2 / 96 \ge 0$, $e^{x/2} \ge 1 + x/2 + x^2/8$ implies $x e^{-x/2} \le 2$ and $x^2 e^{-x/2} \le 8$, so $\|\zeta\|_2^2 e^{-\|\zeta\|_2^2/96} \le 192 e^{-\|\zeta\|_2^2/192}$ and $\|\zeta\|_2^4 e^{-\|\zeta\|_2^2/96} \le 8 \cdot 96^2 e^{-\|\zeta\|_2^2/192} = 73728 e^{-\|\zeta\|_2^2/192}$. Since $k^{-1} \le k^{-1/4}$ and $\int_{\mathbb{R}^r} e^{-\|\zeta\|_2^2/192}\,d\zeta = (192\pi)^{r/2}$, the inner integral is at most $(\frac{384}{5} r^2 + 8 \cdot 2^r)(192\pi)^{r/2} k^{-r/2 - 1/4}$. Combining the inner and outer bounds yields (5.1) with
$$\widetilde{C}_r := (2\pi)^{-r}\left[8^r (4r + 2)!\, \beta_r^{-(4r + 2)} + 4608 (48\pi)^{r/2} + \left(\frac{384}{5} r^2 + 8 \cdot 2^r\right)(192\pi)^{r/2}\right]. \qquad \square$$

### 5.2. Reduction to the decoupled good point process

For $n$ with $m > n_B$ and $k \ge 2$, and any Borel function $f : \mathbb{R} \to [0, \infty)$, define
$$\xi_n^{(0)}(f) := \sum_{a = 1}^{2^m} \sum_{\sigma \in \{\pm 1\}^k} f\!\left(\frac{E_a(H_m) + \sigma \cdot h}{w_n}\right), \qquad \xi_n^{\mathrm{good}}(f) := \sum_{a \in G_m} \sum_{\sigma \in \{\pm 1\}^k} f\!\left(\frac{E_a(H_m) + \sigma \cdot h}{w_n}\right).$$
Note that $\{E_a(H_m) + \sigma \cdot h : a \in [2^m],\, \sigma \in \{\pm 1\}^k\}$ are the eigenvalues of $H_{m, k}^{(0)}$ counted with multiplicity.

**Lemma 5.2** (Reduction to $\xi_n^{\mathrm{good}}$). *For every $\varphi \in C_c^+(\mathbb{R})$,*
$$\lim_{n \to \infty} \mathbb{E}\bigl[\bigl|\xi_n(\varphi) - \xi_n^{\mathrm{good}}(\varphi)\bigr|\bigr] = 0,$$
*and consequently $\lim_{n \to \infty} \bigl|\mathbb{E}[e^{-\xi_n(\varphi)}] - \mathbb{E}[e^{-\xi_n^{\mathrm{good}}(\varphi)}]\bigr| = 0$.*

*Proof.* Choose $R \ge 1$ such that $\mathrm{supp}(\varphi) \subseteq [-R, R]$ (which also covers $\varphi \equiv 0$). For $\eta > 0$, set $\varphi_\eta(t) := \int_{-R}^R \varphi(x) P_\eta(t - x)\,dx \ge 0$. First, we claim that for all $t \in \mathbb{R}$,
$$|\varphi(t) - \varphi_\eta(t)| \le \varepsilon(\eta)\, P_1(t), \qquad \varepsilon(\eta) := \pi\bigl((R + 1)^2 + 1\bigr)\|\varphi - \varphi_\eta\|_\infty + 2(R + 1)^2 \|\varphi\|_1 \eta. \tag{5.2}$$
Indeed, if $|t| \le R + 1$, then $P_1(t) \ge \bigl(\pi((R + 1)^2 + 1)\bigr)^{-1}$, giving (5.2). If $|t| > R + 1$, then $\varphi(t) = 0$, and for every $x \in [-R, R]$ we have $|t - x| \ge |t| - R > 1$. Thus $\frac{|t|}{|t| - R} = 1 + \frac{R}{|t| - R} < R + 1$ and $\frac{1}{|t| - R} < 1 < R + 1$, so $t^2 + 1 < 2(R + 1)^2 (|t| - R)^2$, which gives
$$P_\eta(t - x) = \frac{\eta}{\pi((t - x)^2 + \eta^2)} \le \frac{\eta}{\pi(|t| - R)^2} \le 2(R + 1)^2 \eta\, P_1(t).$$
Integrating against $\varphi(x) \ge 0$ yields (5.2). Moreover, $\lim_{\eta \downarrow 0} \|\varphi - \varphi_\eta\|_\infty = 0$: since $\varphi$ is uniformly continuous and bounded, for any $\delta' > 0$ we may pick $\delta > 0$ such that $|y| \le \delta$ implies $|\varphi(t) - \varphi(t - y)| \le \delta'$ for all $t \in \mathbb{R}$, and then (1.4) gives $|\varphi(t) - \varphi_\eta(t)| \le \delta' + 2\|\varphi\|_\infty \cdot \frac{2\eta}{\pi \delta}$. Hence $\lim_{\eta \downarrow 0} \varepsilon(\eta) = 0$.

Next, write $G_n(z) := (H_n - zI)^{-1}$ and $G_n^{(0)}(z) := (H_{m, k}^{(0)} - zI)^{-1}$. For every $x \in \mathbb{R}$ and $\eta > 0$,
$$\sum_{j = 1}^{2^n} P_\eta\!\left(\frac{E_j(H_n)}{w_n} - x\right) = \frac{w_n}{\pi} \sum_{j = 1}^{2^n} \frac{\eta w_n}{(E_j(H_n) - x w_n)^2 + (\eta w_n)^2} = \frac{w_n}{\pi}\,\mathrm{Im}\,\mathrm{Tr}\,G_n\bigl((x + i\eta) w_n\bigr),$$
and the same identity holds for $\xi_n^{(0)}$ with $G_n^{(0)}$. By Lemma 2.2(b) at $z = (x + i\eta) w_n$,
$$\mathbb{E}\!\left[\frac{w_n}{\pi}\bigl|\mathrm{Im}\,\mathrm{Tr}\bigl(G_n((x + i\eta) w_n) - G_n^{(0)}((x + i\eta) w_n)\bigr)\bigr|\right] \le \frac{7 \kappa_0}{\pi \eta}\left(\ln\!\left(1 + \frac{k}{\eta w_n}\right)\right)^2 2^n \alpha^{2m}.$$
Since $s\sqrt{2\pi} = \sqrt{\pi/6} > 1/2$ (as $\pi > 3$), $k \le n$, and $\sqrt{n} \le n < 2^n$, we have $1 + \frac{k}{\eta w_n} \le 1 + \frac{2\sqrt{n}\, 2^n}{\eta} \le (1 + \frac{2}{\eta}) 2^{2n}$, so $\ln(1 + \frac{k}{\eta w_n}) \le \ln(1 + \frac{2}{\eta}) + 2(\ln 2) n$. Combined with (1.16), the right-hand side above tends to $0$ as $n \to \infty$ for every fixed $\eta > 0$, uniformly in $x \in \mathbb{R}$. Integrating against $\varphi(x)$ over $[-R, R]$ by Tonelli's theorem gives $\lim_{n \to \infty} \mathbb{E}[|\xi_n(\varphi_\eta) - \xi_n^{(0)}(\varphi_\eta)|] = 0$ for every fixed $\eta > 0$, and taking $x = 0$, $\eta = 1$ gives $\lim_{n \to \infty} \mathbb{E}[|\xi_n(P_1) - \xi_n^{(0)}(P_1)|] = 0$.

For any Borel $f \in L^1(\mathbb{R})$ with $f \ge 0$, any $a \in [2^m]$, and any $\sigma \in \{\pm 1\}^k$, since $h$ is independent of $\mathcal{F}_m$, Lemma 5.1(b) gives
$$\mathbb{E}_h\!\left[f\!\left(\frac{E_a(H_m) + \sigma \cdot h}{w_n}\right)\right] = \int_{\mathbb{R}} f\!\left(\frac{E_a(H_m) + y}{w_n}\right) f_k(y)\,dy \le w_n \|f_k\|_\infty \|f\|_1 \le \frac{8 w_n}{\sqrt{k}}\,\|f\|_1.$$
Since $2^n w_n = s\sqrt{2\pi n}$ and $n/k \le (1 - \varrho)^{-1}$, setting $K_0 := \frac{8 s \sqrt{2\pi}}{\sqrt{1 - \varrho}}$ yields $\mathbb{E}[\xi_n^{(0)}(P_1)] \le K_0$ (as $\|P_1\|_1 = 1$). By (5.2) and the triangle inequality,
$$\mathbb{E}\bigl[|\xi_n(\varphi) - \xi_n^{(0)}(\varphi)|\bigr] \le \mathbb{E}\bigl[|\xi_n(\varphi_\eta) - \xi_n^{(0)}(\varphi_\eta)|\bigr] + \varepsilon(\eta)\bigl(2\mathbb{E}[\xi_n^{(0)}(P_1)] + \mathbb{E}[|\xi_n(P_1) - \xi_n^{(0)}(P_1)|]\bigr).$$
Taking $\limsup_{n \to \infty}$ gives at most $2 K_0 \varepsilon(\eta)$; letting $\eta \downarrow 0$ yields $\lim_{n \to \infty} \mathbb{E}[|\xi_n(\varphi) - \xi_n^{(0)}(\varphi)|] = 0$.

Similarly, since $G_m$ is $\mathcal{F}_m$-measurable and $\varphi \ge 0$, integrating over $h$ first gives
$$\mathbb{E}\bigl[|\xi_n^{(0)}(\varphi) - \xi_n^{\mathrm{good}}(\varphi)|\bigr] \le \mathbb{E}[2^m - |G_m|] \cdot 2^k \cdot \frac{8 w_n}{\sqrt{k}}\,\|\varphi\|_1 \le K_0 \|\varphi\|_1\, \mathbb{E}\!\left[1 - \frac{|G_m|}{2^m}\right] \xrightarrow{n \to \infty} 0$$
by Theorem 1.2 (since $m(n) \to \infty$). The first claim follows by the triangle inequality, and the second follows from $|e^{-x} - e^{-y}| \le |x - y|$ for all $x, y \ge 0$. $\square$

### 5.3. Convergence of the macroscopic density

Note that for every $v > 0$ and $x \in \mathbb{R}$, we have $0 < \phi_v(x) \le (2\pi v)^{-1/2}$, and writing $u := |x|/\sqrt{v}$ (using $e^{u^2 - 1} \ge u^2$, so $u e^{-u^2/2} \le e^{-1/2}$),
$$|\phi_v'(x)| = \frac{|x|}{v\sqrt{2\pi v}}\, e^{-x^2 / (2v)} \le \frac{1}{\sqrt{2\pi e}\, v} \le \frac{1}{v}. \tag{5.3}$$

**Lemma 5.3** (Macroscopic density). *For $n$ with $m > n_B$ and $k \ge 2$, define*
$$Z_n := s\sqrt{2\pi n} \cdot 2^{-m} \sum_{a \in G_m} \phi_{s^2 k}\bigl(E_a(H_m)\bigr).$$
*Then $\lim_{n \to \infty} \mathbb{E}[Z_n^r] = 1$ for every integer $r \ge 1$.*

*Proof.* Set $B := (1 - \varrho)^{-1/2} > 1$. Since $0 \le s\sqrt{2\pi n}\,\phi_{s^2 k}(x) \le \sqrt{n/k} \le B$, we have $0 \le Z_n \le B$. Define
$$\widetilde{Z}_n := s\sqrt{2\pi n} \cdot 2^{-m} \sum_{a = 1}^{2^m} \phi_{s^2 k}\bigl(E_a(H_m)\bigr), \qquad Z_n^{\mathrm{free}} := s\sqrt{2\pi n} \cdot 2^{-m} \sum_{a = 1}^{2^m} \phi_{s^2 k}\bigl(E_a(H_m^{\mathrm{free}})\bigr),$$
where $H_m^{\mathrm{free}} := \sum_{i = n_B + 1}^m h_i Z_i$ on $\mathcal{H}_m$. Then $0 \le \widetilde{Z}_n - Z_n \le B(1 - 2^{-m}|G_m|)$, so $\mathbb{E}[|\widetilde{Z}_n - Z_n|] \to 0$ by Theorem 1.2. Next,
$$\|H_m - H_m^{\mathrm{free}}\|_{\mathrm{op}} \le \|H_B\|_{\mathrm{op}} + \sum_{i = n_B + 1}^{m} \alpha^{i - n_B} |g_i|\,\|X_1 X_i\|_{\mathrm{op}} \le \|H_B\|_{\mathrm{op}} + \frac{\alpha}{2(1 - \alpha)} =: K_B.$$
By Weyl's inequality, $|E_a(H_m) - E_a(H_m^{\mathrm{free}})| \le K_B$ for all $a \in [2^m]$. By the mean value theorem and (5.3),
$$|\widetilde{Z}_n - Z_n^{\mathrm{free}}| \le s\sqrt{2\pi n} \cdot \frac{K_B}{s^2 k} \le \frac{\sqrt{2\pi}\, K_B}{s(1 - \varrho)\sqrt{n}} \xrightarrow{n \to \infty} 0.$$

The eigenvalues of $H_m^{\mathrm{free}}$ are $\sum_{i=n_B+1}^m \tau_i h_i$ for $\tau \in \{\pm 1\}^{m - n_B}$, each with multiplicity $2^{n_B}$. Substituting $\xi = t / (s\sqrt{n})$ into $\phi_{s^2 k}(x) = \frac{1}{2\pi}\int_{\mathbb{R}} e^{-i\xi x} e^{-s^2 k \xi^2 / 2}\,d\xi$ gives $s\sqrt{2\pi n}\,\phi_{s^2 k}(x) = \frac{1}{\sqrt{2\pi}}\int_{\mathbb{R}} e^{-i t x / (s\sqrt{n})} e^{-\frac{k}{2n} t^2}\,dt$. Averaging over $\tau \in \{\pm 1\}^{m - n_B}$ yields
$$Z_n^{\mathrm{free}} = \frac{1}{\sqrt{2\pi}} \int_{\mathbb{R}} e^{-\frac{k}{2n} t^2} \prod_{i = n_B + 1}^{m} \cos\!\left(\frac{t h_i}{s\sqrt{n}}\right) dt. \tag{5.4}$$
For $|x| \le 1/2$, the alternating series $\cos x = \sum_{j=0}^\infty (-1)^j \frac{x^{2j}}{(2j)!}$ (consecutive magnitude ratio $\frac{x^2}{(2j+1)(2j+2)} \le \frac{1}{8} < 1$) gives $1 - \frac{x^2}{2} \le \cos x \le 1 - \frac{x^2}{2} + \frac{x^4}{24}$. Putting $y := 1 - \cos x \in [0, 1/8]$, we have $0 \le \frac{x^2}{2} - y \le \frac{x^4}{24} \le \frac{x^4}{4}$ and $0 \le -\ln(1 - y) - y \le \frac{y^2}{2(1 - y)} \le \frac{4}{7} y^2 \le \frac{x^4}{7} \le \frac{x^4}{4}$, so $|\ln \cos x + x^2/2| \le x^4/4$.

Since $\{h_i^2 : i \ge n_B + 1\}$ are i.i.d. in $[0, 1/4]$ with mean $s^2$, the strong law of large numbers yields an event $\Omega_{\mathrm{LLN}}$ of probability $1$ on which $\frac{1}{m - n_B}\sum_{i=n_B+1}^m h_i^2 \to s^2$ as $n \to \infty$, and therefore $\frac{1}{s^2 n}\sum_{i=n_B+1}^m h_i^2 \to \varrho$ (since $(m - n_B)/n \to \varrho$). Fix $\omega \in \Omega_{\mathrm{LLN}}$ and $t \in \mathbb{R}$. For all $n$ with $\frac{|t|}{2 s \sqrt{n}} \le \frac{1}{2}$, each $x_i := \frac{t h_i}{s\sqrt{n}}$ satisfies $|x_i| \le 1/2$ and
$$\left|\sum_{i = n_B + 1}^{m} \ln \cos x_i + \frac{t^2}{2 s^2 n}\sum_{i = n_B + 1}^{m} h_i^2\right| \le \frac{1}{4}\sum_{i = n_B + 1}^{m} \frac{t^4 h_i^4}{s^4 n^2} \le \frac{m t^4}{64 s^4 n^2} \le \frac{t^4}{64 s^4 n} \xrightarrow{n \to \infty} 0.$$
Thus $\prod_{i=n_B+1}^m \cos x_i \to e^{-\varrho t^2 / 2}$, and since $k/n \to 1 - \varrho$, the integrand in (5.4) converges pointwise to $e^{-t^2/2}$. Because $|\cos| \le 1$ and $k/n \ge 1 - \varrho$, the integrand is dominated by $e^{-(1 - \varrho) t^2 / 2} \in L^1(\mathbb{R})$, so the dominated convergence theorem gives $Z_n^{\mathrm{free}} \to \frac{1}{\sqrt{2\pi}}\int_{\mathbb{R}} e^{-t^2/2}\,dt = 1$ on $\Omega_{\mathrm{LLN}}$. Since $0 \le Z_n^{\mathrm{free}} \le B$, dominated convergence gives $\mathbb{E}[|Z_n^{\mathrm{free}} - 1|] \to 0$, and hence $\mathbb{E}[|Z_n - 1|] \to 0$. For every $r \ge 1$, $|Z_n^r - 1| \le r B^{r-1} |Z_n - 1|$ (since $Z_n, 1 \in [0, B]$), so $\mathbb{E}[Z_n^r] \to 1$. $\square$

### 5.4. Auxiliary combinatorial and probabilistic bounds

**Lemma 5.4** (Auxiliary combinatorial and probabilistic bounds).

*(a) (Bonferroni inequalities.) Let $M \ge 0$ be an integer and $u_1, \dots, u_M \in [0, 1]$. Set $S_0 := 1$, $S_r := \sum_{1 \le j_1 < \dots < j_r \le M} u_{j_1} \cdots u_{j_r}$ for $1 \le r \le M$, and $S_r := 0$ for $r > M$. Then for every integer $L \ge 1$,*
$$\sum_{r = 0}^{2L - 1} (-1)^r S_r \le \prod_{j = 1}^{M} (1 - u_j) \le \sum_{r = 0}^{2L} (-1)^r S_r. \tag{5.5}$$

*(b) (Atypical sign matrices.) For integers $r, k \ge 1$, let $\mathcal{C}_1 := \{\Sigma \in \{\pm 1\}^{r \times k} : |m_\tau(\Sigma) - k 2^{-r}| \le k^{3/4} \;\forall \tau \in \{\pm 1\}^r\}$. Then*
$$2^{-rk}\,\bigl|\{\pm 1\}^{r \times k} \setminus \mathcal{C}_1\bigr| \le 2^{r + 1} e^{-2 k^{1/2}}. \tag{5.6}$$

*(c) (Invertible-minor bound.) Let $1 \le d \le k$, let $M \in \{\pm 1\}^{d \times k}$ satisfy $\mathrm{rank}(M) = d$, and let $h \sim \mathrm{Unif}([-1/2, 1/2]^k)$. Then for every $y_0 \in \mathbb{R}^d$ and $a > 0$,*
$$\mathbb{P}_h\bigl(M h \in y_0 + [-a, a]^d\bigr) \le (2a)^d. \tag{5.7}$$

*(d) (Column-count bound.) Let $d \ge 2$ and let $v = (v_1, \dots, v_d) \in \mathbb{R}^d$ have at least two nonzero coordinates. Then*
$$\#\bigl\{\epsilon \in \{\pm 1\}^d : v \cdot \epsilon \in \{-1, +1\}\bigr\} \le \frac{3}{4} \cdot 2^d. \tag{5.8}$$

*Proof.* For (a), adopt the convention $\binom{n}{r} := 0$ for $r > n$ and $\binom{n}{0} := 1$ for $n \ge 0$. For every integer $N \ge 1$ and $q \ge 0$, induction on $q$ using Pascal's identity $\binom{N}{q} = \binom{N-1}{q} + \binom{N-1}{q-1}$ gives $\sum_{r=0}^q (-1)^r \binom{N}{r} = (-1)^q \binom{N-1}{q}$, which is $\le 0$ for odd $q$ and $\ge 0$ for even $q$. For $N = 0$, the sum equals $1$ for all $q \ge 0$. Hence $\sum_{r=0}^{2L-1} (-1)^r \binom{N}{r} \le \mathbf{1}_{\{N = 0\}} \le \sum_{r=0}^{2L} (-1)^r \binom{N}{r}$ for all $N \ge 0$. Letting $\zeta_1, \dots, \zeta_M$ be independent $\mathrm{Bernoulli}(u_j)$ variables and $N := \sum_{j=1}^M \zeta_j$ (so $N = 0$ if $M = 0$), we have $\mathbb{E}[\mathbf{1}_{\{N = 0\}}] = \prod_{j=1}^M (1 - u_j)$ and $\mathbb{E}[\binom{N}{r}] = S_r$; taking expectations yields (5.5).

For (b), draw $\Sigma$ uniformly from $\{\pm 1\}^{r \times k}$, so its columns are i.i.d. uniform on $\{\pm 1\}^r$. For fixed $\tau \in \{\pm 1\}^r$, $m_\tau(\Sigma)$ is a sum of $k$ i.i.d. $\mathrm{Bernoulli}(p)$ variables with $p := 2^{-r} \in (0, 1)$. For $X \sim \mathrm{Bernoulli}(p)$ and $\lambda \in \mathbb{R}$, set $\psi_p(\lambda) := \ln \mathbb{E}[e^{\lambda(X - p)}] = -\lambda p + \ln(1 - p + p e^\lambda)$. Then $\psi_p(0) = 0$, $\psi_p'(\lambda) = -p + q(\lambda)$ with $q(\lambda) := \frac{p e^\lambda}{1 - p + p e^\lambda} \in (0, 1)$ (so $\psi_p'(0) = 0$), and $\psi_p''(\lambda) = q(\lambda)(1 - q(\lambda)) \le 1/4$. By Taylor's theorem, $\psi_p(\lambda) \le \lambda^2 / 8$ for all $\lambda \in \mathbb{R}$. Applying Markov's inequality with $\lambda = \pm 4 k^{-1/4}$ gives $\mathbb{P}(\pm(m_\tau(\Sigma) - kp) > k^{3/4}) \le e^{-4 k^{1/2} + k(16 k^{-1/2})/8} = e^{-2 k^{1/2}}$. A union bound over both signs and all $2^r$ vectors $\tau \in \{\pm 1\}^r$ yields (5.6).

For (c), choose $d$ linearly independent columns $J \subseteq [k]$ of $M$, forming an invertible matrix $B \in \{\pm 1\}^{d \times d}$. Since $B$ has integer entries and $\det B \neq 0$, we have $|\det B| \ge 1$. Conditional on $(h_l)_{l \notin J}$, the vector $M h = B h_J + c$ has Lebesgue density $|\det B|^{-1} \le 1$ on $B([-1/2, 1/2]^d) + c$ and $0$ elsewhere, so the conditional probability of hitting $y_0 + [-a, a]^d$ is at most $(2a)^d$. Integrating over $(h_l)_{l \notin J}$ gives (5.7).

For (d), pick distinct $i_1, i_2 \in [d]$ with $v_{i_1} \neq 0$ and $v_{i_2} \neq 0$. Fix the remaining $d - 2$ coordinates of $\epsilon$ and put $c := \sum_{i \notin \{i_1, i_2\}} v_i \epsilon_i$. As $(\epsilon_{i_1}, \epsilon_{i_2})$ ranges over $\{\pm 1\}^2$, the quantity $v_{i_1} \epsilon_{i_1} + v_{i_2} \epsilon_{i_2}$ takes (among its values) the three strictly ordered numbers
$$-(|v_{i_1}| + |v_{i_2}|) < \bigl||v_{i_1}| - |v_{i_2}|\bigr| < |v_{i_1}| + |v_{i_2}|$$
(since $\bigl||v_{i_1}| - |v_{i_2}|\bigr| \ge 0$ and $(|v_{i_1}| + |v_{i_2}|) - \bigl||v_{i_1}| - |v_{i_2}|\bigr| = 2\min(|v_{i_1}|, |v_{i_2}|) > 0$). Because $\{-1 - c, 1 - c\}$ has only two elements, at least one of the four pairs $(\epsilon_{i_1}, \epsilon_{i_2}) \in \{\pm 1\}^2$ fails to satisfy $v_{i_1} \epsilon_{i_1} + v_{i_2} \epsilon_{i_2} \in \{-1 - c, 1 - c\}$. Thus at most $3$ of the $4$ pairs succeed; summing over the $2^{d-2}$ choices of the remaining coordinates gives at most $3 \cdot 2^{d-2} = \frac{3}{4} \cdot 2^d$. $\square$

### 5.5. Proof of Theorem 1.1

*Proof of Theorem 1.1.* Fix $\varphi \in C_c^+(\mathbb{R})$ and choose $R \ge 1$ with $\mathrm{supp}(\varphi) \subseteq [-R, R]$. Set $u(x) := 1 - e^{-\varphi(x)}$, so $u$ is continuous, $0 \le u \le \mathbf{1}_{[-R, R]}$, and $\Lambda := \int_{\mathbb{R}} u(x)\,dx = \int_{-R}^R u(x)\,dx \in [0, 2R]$. By Lemma 5.2, it suffices to prove $\lim_{n \to \infty} \mathbb{E}[e^{-\xi_n^{\mathrm{good}}(\varphi)}] = e^{-\Lambda}$.

For each $n$ with $m > n_B$ and $k \ge 2$, write
$$\exp\bigl(-\xi_n^{\mathrm{good}}(\varphi)\bigr) = \prod_{(a, \sigma) \in G_m \times \{\pm 1\}^k} \left(1 - u\!\left(\frac{E_a(H_m) + \sigma \cdot h}{w_n}\right)\right).$$
For each integer $r \ge 1$, define the $r$-th factorial moment
$$M_{n, r} := \sum_{\Sigma \in \{\pm 1\}^{r \times k}} \sum_{(a_1, \dots, a_r) \in \mathcal{A}_m(\Sigma)} \prod_{j = 1}^{r} u\!\left(\frac{E_{a_j}(H_m) + \sigma_j \cdot h}{w_n}\right),$$
where $\sigma_1, \dots, \sigma_r \in \{\pm 1\}^k$ are the rows of $\Sigma$, and $\mathcal{A}_m(\Sigma)$ is the set of tuples $(a_1, \dots, a_r) \in G_m^r$ such that the $r$ pairs $(a_1, \sigma_1), \dots, (a_r, \sigma_r)$ are pairwise distinct. Applying Lemma 5.4(a) to the $|G_m| 2^k$ values $u((E_a(H_m) + \sigma \cdot h)/w_n)$ (so $S_0 = 1$ and $S_r = M_{n, r} / r!$) and taking expectations gives, for every integer $L \ge 1$,
$$1 + \sum_{r = 1}^{2L - 1} \frac{(-1)^r}{r!}\,\mathbb{E}[M_{n, r}] \le \mathbb{E}\bigl[e^{-\xi_n^{\mathrm{good}}(\varphi)}\bigr] \le 1 + \sum_{r = 1}^{2L} \frac{(-1)^r}{r!}\,\mathbb{E}[M_{n, r}]. \tag{5.9}$$
(Note that $M_{n, r}$ is a finite sum of bounded random variables, so $\mathbb{E}[M_{n, r}] < \infty$.) We show that $\lim_{n \to \infty} \mathbb{E}[M_{n, r}] = \Lambda^r$ for every fixed integer $r \ge 1$.

Fix $r \ge 1$. By (1.17), $w_n / \gamma_m \to 0$ as $n \to \infty$, so for all sufficiently large $n$ we have $m > n_B$, $k \ge 2^{4(r+1)}$, and
$$2(1 + r \cdot r!) R w_n < \frac{\gamma_m}{8}. \tag{5.10}$$
Partition $\{\pm 1\}^{r \times k} = \mathcal{C}_1 \sqcup \mathcal{C}_2 \sqcup \mathcal{C}_3$, where $\mathcal{C}_1$ is the set of typical matrices from Lemma 5.4(b) (every $\Sigma \in \mathcal{C}_1$ has $\mathrm{rank}(\Sigma) = r$ by Lemma 5.1(c)), $\mathcal{C}_2 := \{\Sigma \notin \mathcal{C}_1 : \mathrm{rank}(\Sigma) = r\}$, and $\mathcal{C}_3 := \{\Sigma : \mathrm{rank}(\Sigma) \le r - 1\}$. Split $M_{n, r} = M_{n, r}^{(1)} + M_{n, r}^{(2)} + M_{n, r}^{(3)}$ accordingly. For a fixed realization of $H_m$ (writing $E_a := E_a(H_m)$), $\Sigma \in \{\pm 1\}^{r \times k}$, and $\mathbf{a} = (a_1, \dots, a_r) \in G_m^r$, denote
$$I(\Sigma; \mathbf{a}) := \mathbb{E}_h\!\left[\prod_{j = 1}^{r} u\!\left(\frac{E_{a_j} + \sigma_j \cdot h}{w_n}\right)\right].$$
Since $h$ is independent of $\mathcal{F}_m$, we have $\mathbb{E}[M_{n, r}^{(l)}] = \mathbb{E}\bigl[\sum_{\Sigma \in \mathcal{C}_l} \sum_{\mathbf{a} \in \mathcal{A}_m(\Sigma)} I(\Sigma; \mathbf{a})\bigr]$ for $l = 1, 2, 3$.

*Class 1 (typical matrices).* For $\Sigma \in \mathcal{C}_1$, $\mathrm{rank}(\Sigma) = r$ implies that $\sigma_1, \dots, \sigma_r$ are pairwise distinct, so $\mathcal{A}_m(\Sigma) = G_m^r$. Substituting $y_j = w_n x_j - E_{a_j}$ gives
$$I(\Sigma; \mathbf{a}) = w_n^r \int_{[-R, R]^r} \left(\prod_{j = 1}^{r} u(x_j)\right) f_\Sigma(w_n x_1 - E_{a_1}, \dots, w_n x_r - E_{a_r})\,dx.$$
For every $x \in [-R, R]^r$, Lemma 5.1(c) gives $\bigl|f_\Sigma(w_n x - (E_{a_1}, \dots, E_{a_r})) - \prod_{j=1}^r \phi_{s^2 k}(w_n x_j - E_{a_j})\bigr| \le \widetilde{C}_r k^{-r/2 - 1/4}$. Moreover, since $\phi_{s^2 k}$ is even, $0 \le \phi_{s^2 k} \le (2\pi s^2 k)^{-1/2}$, and $|\phi_{s^2 k}(w_n x_j - E_{a_j}) - \phi_{s^2 k}(-E_{a_j})| \le R w_n / (s^2 k)$ by (5.3), telescoping the product gives
$$\left|\prod_{j = 1}^{r} \phi_{s^2 k}(w_n x_j - E_{a_j}) - \prod_{j = 1}^{r} \phi_{s^2 k}(E_{a_j})\right| \le r (2\pi s^2)^{-(r-1)/2} s^{-2} R w_n\, k^{-r/2 - 1/2} =: \widetilde{C}_r' R w_n\, k^{-r/2 - 1/2}.$$
Integrating against $w_n^r \prod_{j=1}^r u(x_j)$ (whose integral is $w_n^r \Lambda^r$) and summing over $\mathbf{a} \in G_m^r$ ($|G_m|^r \le 2^{rm}$) and $\Sigma \in \mathcal{C}_1$ ($|\mathcal{C}_1| \le 2^{rk}$), while noting that $(2^n w_n)^r = (s\sqrt{2\pi n})^r$ and $w_n^r 2^{rk} \bigl(\sum_{a \in G_m} \phi_{s^2 k}(E_a)\bigr)^r = Z_n^r$, we obtain
$$\left|\sum_{\Sigma \in \mathcal{C}_1} \sum_{\mathbf{a} \in G_m^r} I(\Sigma; \mathbf{a}) - \frac{|\mathcal{C}_1|}{2^{rk}}\,\Lambda^r Z_n^r\right| \le \left(\frac{s\sqrt{2\pi}}{\sqrt{1 - \varrho}}\right)^r \Lambda^r \bigl(\widetilde{C}_r k^{-1/4} + \widetilde{C}_r' R w_n k^{-1/2}\bigr).$$
The right-hand side tends to $0$ as $n \to \infty$ (since $k \to \infty$ and $w_n \to 0$). By Lemma 5.4(b), $1 - 2^{r+1} e^{-2 k^{1/2}} \le |\mathcal{C}_1|/2^{rk} \le 1$, so $|\mathcal{C}_1|/2^{rk} \to 1$. By Lemma 5.3, $\mathbb{E}[Z_n^r] \to 1$. Therefore $\lim_{n \to \infty} \mathbb{E}[M_{n, r}^{(1)}] = \Lambda^r$.

*Class 2 (atypical full-rank matrices).* Since $0 \le u \le \mathbf{1}_{[-R, R]}$, Lemma 5.4(c) gives $I(\Sigma; \mathbf{a}) \le (2 R w_n)^r$ for every $\Sigma \in \mathcal{C}_2$ and $\mathbf{a} \in G_m^r$. Using $|\mathcal{A}_m(\Sigma)| \le 2^{rm}$, $|\mathcal{C}_2| \le 2^{rk} \cdot 2^{r+1} e^{-2 k^{1/2}}$ from Lemma 5.4(b), and $2^n w_n = s\sqrt{2\pi n}$,
$$0 \le \mathbb{E}[M_{n, r}^{(2)}] \le 2^{r + 1} \bigl(2 R s \sqrt{2\pi n}\bigr)^r e^{-2 k^{1/2}} \xrightarrow{n \to \infty} 0,$$
since $k \ge (1 - \varrho) n$.

*Class 3 (rank-deficient matrices).* Every row of $\Sigma \in \{\pm 1\}^{r \times k}$ is nonzero, so $\mathrm{rank}(\Sigma) \ge 1$. (In particular, $\mathcal{C}_3 = \emptyset$ when $r = 1$.) Assume $r \ge 2$ and let $\Sigma \in \mathcal{C}_3$ have rank $d \in \{1, \dots, r - 1\}$. Choose a subset $F \subseteq [r]$ of size $d$ such that the rows $\{\sigma_i : i \in F\}$ are linearly independent, set $D := [r] \setminus F$ (nonempty), and let $\Sigma_F \in \{\pm 1\}^{d \times k}$ be the submatrix of rows indexed by $F$. Then there is a unique matrix $V = (v_{j, i})_{j \in D,\, i \in F} \in \mathbb{R}^{D \times F}$ such that $\sigma_j = \sum_{i \in F} v_{j, i} \sigma_i$ for every $j \in D$. Choose $d$ linearly independent columns $J \subseteq [k]$ of $\Sigma_F$, forming an invertible matrix $B \in \{\pm 1\}^{d \times d}$, and let $W \in \{\pm 1\}^{(r - d) \times d}$ be the restriction of the rows in $D$ to the columns $J$. Then $V B = W$, so $V = W B^{-1}$ (ordering $F$ and $D$ increasingly). Hence, for fixed $F$, $V$ belongs to the set $\mathcal{V}_F := \{W B^{-1} : B \in \{\pm 1\}^{d \times d} \text{ invertible},\, W \in \{\pm 1\}^{(r-d) \times d}\}$, which has cardinality at most $2^{d^2} \cdot 2^{(r - d)d} = 2^{rd} \le 2^{r^2}$. Moreover, by Cramer's rule applied to $B^T v_j = w_j$ (where $v_j^T$ and $w_j^T$ are the rows of $V$ and $W$ corresponding to $j$), each entry $v_{j, i}$ equals $\det(B_{j, i}) / \det(B)$, where $B_{j, i} \in \{\pm 1\}^{d \times d}$ is obtained by replacing the row of $B$ corresponding to $i$ by the row of $W$ corresponding to $j$. Since $|\det B| \ge 1$ and $|\det B_{j, i}| \le d!$, we have $|v_{j, i}| \le d!$ for all $j \in D$ and $i \in F$.

Whenever $\mathbf{a} \in \mathcal{A}_m(\Sigma)$ and $h \in [-1/2, 1/2]^k$ satisfy $|E_{a_l} + \sigma_l \cdot h| \le R w_n$ for all $l \in [r]$, for every $j \in D$ the relation $\sigma_j \cdot h = \sum_{i \in F} v_{j, i} (\sigma_i \cdot h)$ and (5.10) yield
$$\left|E_{a_j} - \sum_{i \in F} v_{j, i} E_{a_i}\right| = \left|(E_{a_j} + \sigma_j \cdot h) - \sum_{i \in F} v_{j, i} (E_{a_i} + \sigma_i \cdot h)\right| \le (1 + d \cdot d!) R w_n < \frac{\gamma_m}{16}. \tag{5.11}$$
Since every $\sigma_j$ is nonzero, every row $v_j = (v_{j, i})_{i \in F}$ has at least one nonzero entry.
- Suppose some $j \in D$ has exactly one nonzero entry in $v_j$, say $v_{j, i_0} \neq 0$. Comparing the first coordinates of $\sigma_j = v_{j, i_0} \sigma_{i_0}$ gives $v_{j, i_0} \in \{+1, -1\}$. If $v_{j, i_0} = +1$, then $\sigma_j = \sigma_{i_0}$, so $\mathbf{a} \in \mathcal{A}_m(\Sigma)$ forces $a_j \neq a_{i_0}$, and (5.11) gives $|E_{a_j} - E_{a_{i_0}}| < \gamma_m / 16 < \gamma_m$, contradicting $a_j \in G_m$. If $v_{j, i_0} = -1$, then (5.11) gives $|E_{a_j} + E_{a_{i_0}}| < \gamma_m / 16 < \gamma_m / 8$, again contradicting $a_j \in G_m$ (including if $a_j = a_{i_0}$). Thus $I(\Sigma; \mathbf{a}) = 0$ for all $\mathbf{a} \in \mathcal{A}_m(\Sigma)$. (This eliminates all matrices with $d = 1$.)
- Otherwise, every row $v_j$ ($j \in D$) has at least two nonzero entries, so $d \ge 2$. Let $\mathcal{V}_F^* \subseteq \mathcal{V}_F$ be the set of such matrices $V$. For fixed $F$ and $V \in \mathcal{V}_F^*$, pick $j_0 \in D$. Any $\Sigma$ with $\sigma_j = \sum_{i \in F} v_{j, i} \sigma_i$ ($j \in D$) is uniquely determined by $\Sigma_F$, and every column $\epsilon \in \{\pm 1\}^F$ of $\Sigma_F$ must satisfy $v_{j_0} \cdot \epsilon \in \{-1, +1\}$. By Lemma 5.4(d), there are at most $(\frac{3}{4} \cdot 2^d)^k$ such matrices $\Sigma$ with $\mathrm{rank}(\Sigma_F) = d$. For each such $\Sigma$ and each fixed $(a_i)_{i \in F} \in G_m^F$ (at most $2^{dm}$ choices), for every $j \in D$ there is at most one $a_j \in G_m$ satisfying (5.11), because two distinct $a_j, a_j' \in G_m$ would satisfy $|E_{a_j} - E_{a_j'}| < \gamma_m / 8 < \gamma_m$. Hence at most one completion $\mathbf{a} \in \mathcal{A}_m(\Sigma)$ of $(a_i)_{i \in F}$ has $I(\Sigma; \mathbf{a}) > 0$, and for it (bounding $u \le 1$ for $j \in D$ and $u \le \mathbf{1}_{[-R, R]}$ for $i \in F$) Lemma 5.4(c) applied to $\Sigma_F$ gives $I(\Sigma; \mathbf{a}) \le (2 R w_n)^d$.

Since $I(\Sigma; \mathbf{a}) \ge 0$ and $2^{dm} (\frac{3}{4} \cdot 2^d)^k (2 R w_n)^d = (2 R s \sqrt{2\pi n})^d (3/4)^k$, summing over $d \in \{2, \dots, r - 1\}$, $F \subseteq [r]$ with $|F| = d$, and $V \in \mathcal{V}_F^*$ yields
$$0 \le \mathbb{E}[M_{n, r}^{(3)}] \le \sum_{d = 2}^{r - 1} \binom{r}{d} 2^{r^2} \bigl(2 R s \sqrt{2\pi n}\bigr)^d \left(\frac{3}{4}\right)^k \xrightarrow{n \to \infty} 0,$$
since $k \ge (1 - \varrho) n$ (with the empty sum equal to $0$ for $r = 2$).

Combining the three classes gives $\lim_{n \to \infty} \mathbb{E}[M_{n, r}] = \Lambda^r$ for every $r \ge 1$. Substituting into (5.9), we obtain for every integer $L \ge 1$,
$$1 + \sum_{r = 1}^{2L - 1} \frac{(-\Lambda)^r}{r!} \le \liminf_{n \to \infty} \mathbb{E}\bigl[e^{-\xi_n^{\mathrm{good}}(\varphi)}\bigr] \le \limsup_{n \to \infty} \mathbb{E}\bigl[e^{-\xi_n^{\mathrm{good}}(\varphi)}\bigr] \le 1 + \sum_{r = 1}^{2L} \frac{(-\Lambda)^r}{r!}.$$
Letting $L \to \infty$ gives $\lim_{n \to \infty} \mathbb{E}[e^{-\xi_n^{\mathrm{good}}(\varphi)}] = e^{-\Lambda}$, completing the proof of Theorem 1.1. $\square$

---

## 6. Role of the Verification Script

The proof in Sections 1–5 is purely analytical and does not rely on any computer-assisted step. The companion script `verify.py` serves as an independent, rigorous check of the explicit numerical constants, symbolic algebraic identities, and exponent relations appearing in the proof, using only exact rational arithmetic (`fractions.Fraction`), exact symbolic algebra (`sympy` and `python-flint` `fmpz_mpoly`), and certified ball arithmetic (`python-flint` `arb`/`acb`), with no floating-point computations:

1. **Numerical constants and contour clearances:** (1.2) ($s^2 = 1/12$), (1.18) ($56/81 < \ln 2 < 3/4$), Lemma 2.2 ($3\pi < 12$, $\frac{1}{2} \cdot \frac{14}{4} \cdot 12 = 21$, $14/2 = 7$), Lemma 4.1 ($2/e < 1$, $\frac{1}{32} + \ln 2 < \frac{25}{32} < 1$, $\frac{65}{32} < \frac{56}{27} < 3\ln 2$, $2 < \frac{56}{9} < 9\ln 2$, $(\frac{65}{32} + 3\ln 2)/\ln 2 + 3 < 9$), Lemma 4.4 ($36 + 4\ln 2 < 39 < 40$), all contour clearances ($\frac{15}{32} > \frac{1}{8}$, $\frac{3}{2} > 1$, $\frac{3}{4} - \frac{1}{16} = \frac{11}{16} > 0$, $\frac{1}{16} - \frac{1}{32} = \frac{1}{32} > \frac{1}{64}$, $\frac{1}{2} - \frac{1}{8} - \frac{1}{32} = \frac{11}{32} > \frac{1}{64}$, $\frac{1}{8} + \frac{\sqrt{2}}{16} < \frac{1}{4} < 1$, and (4.7) for all $Q \ge 1$), Lemma 5.1 ($\frac{19}{480} > \frac{1}{30}$, $\frac{101}{120} < \frac{9}{10}$, $\frac{2}{\pi} < \frac{2}{3} < \frac{9}{10}$, $e^{-1/30} > \frac{29}{30} > \frac{9}{10}$, $\frac{\sqrt{30}}{2\sqrt{\pi}} < 2$, $\frac{18}{\pi} < 6$, $\frac{1}{960} + \frac{1}{48} = \frac{21}{960} < \frac{1}{32}$, $\frac{1}{24} - \frac{1}{32} = \frac{1}{96}$, $2 \cdot 48^2 = 4608$, $8 \cdot 96^2 = 73728$, $\frac{73728}{960} = \frac{384}{5}$, $\frac{192}{24} = 8$, plus certified `arb` mean-value subdivision checks of the even functions $\psi(t)$ on $[1/8, 2]$ and $[2, 16/5] \supset [2, \pi]$ and $\ln \cos x$ on $[1/32, 1/2]$, together with factored Taylor-remainder `arb` enclosures on $[0, 1/8]$ and $[0, 1/32]$ covering $[-2, 2]$ and $[-1/2, 1/2]$), Lemma 5.2 ($\sqrt{\pi/6} > 1/2$), and (5.3) ($(2\pi e)^{-1/2} < 1$).
2. **Symbolic identities and exponents:** all eight exponent identities in (1.10), the split exponents in (1.16)–(1.17) for symbolic $\eta_0 > 0$, the derivative $\frac{d}{dw}\frac{1 + \ln(1+w)}{1+w} = \frac{-\ln(1+w)}{(1+w)^2}$ and its antiderivative, the Blaschke identity $|(R')^2 - \overline{z_j} z|^2 - (R')^2 |z - z_j|^2 = ((R')^2 - |z_j|^2)((R')^2 - |z|^2)$, the Vandermonde–Hankel identity (3.1) for $q = 1, \dots, 5$, the determinant $\det A = (-2)^{r-1}$ and $\|A^{-1}\|_\infty \le r$ in Lemma 5.1(c) for $r = 1, \dots, 8$, the Bernoulli cumulant second derivative $\psi_p''(\lambda) = q(1 - q)$, and the Bonferroni binomial identity for $1 \le N \le 20$ and $0 \le q \le 25$.
3. **Exhaustive finite checks and exact-ball sanity checks:** all Case B $2 \times 2$ minors in Lemma 4.2 ($|\det| = 4$ and image in $[-2, 2]^2$), all admissible vectors $v^T = w^T B^{-1}$ with invertible $B \in \{\pm 1\}^{d \times d}$ and $w \in \{\pm 1\}^d$ for $d = 2, 3$ (confirming $|v_i| \le d!$ and the $3/4$ bound (5.8) whenever $v$ has at least two nonzero entries, with equality $6/8$ attained at $d = 3$), exact evaluation of $P_-(x_0) > 0$ and $P_+(0) \neq 0$ on sample real and complex baths, exact verification of the unitary symmetries in Section 7, certified `acb` checks of Lemma 2.1(b) on exact small self-adjoint matrices (covering both $\|T\|_2 \le 1/2$ and $\|T\|_2 > 1/2$), and certified `arb` checks of Lemma 4.1(b) on the extremal-type family $f(z) = (1 - 2z)^N$ (where $\int_0^{1/2} \ln(1/|f(t)|)\,\rho_K(t)\,dt = N H_K$ and $\sup_{|z| \le R} |f(z)| = (1 + 2R)^N$).

---

## 7. Relation to Earlier Work and Scope

**Comparison with De Roeck and Hannani [1].** In [1], De Roeck and Hannani introduced the rigorous study of (1.1) and proved uniform Fock-space localization for $0 \le \alpha < 1/8$ (Theorem 1), Poisson level statistics (1.5) for $0 \le \alpha \le \alpha_0$ with a non-explicit $\alpha_0 < 1/2$ (Theorem 2, Eq. (8)), and almost-sure vanishing of the fraction of eigenvalues in non-singleton resonant patches (Theorem 3) and anti-resonant pairs (Theorem 16) for sufficiently small $\alpha$. Our proof adopts the same high-level strategy of [1]—and the decoupling-at-$m$ idea also sketched for $\alpha < 1/2$ in [3]—namely, proving finite-volume non-degeneracy (our Lemma 3.1 gives a short polynomial proof of [1, Lemma 46]), dissolving resonant patches and anti-resonances at scale $m$, and computing factorial moments of a partially decoupled model with $k = n - m$ free tail spins.

Three differences allow our argument to reach the entire interval $\alpha \in (0, 1/\sqrt{2})$ and remain self-contained:
1. *Birman–Schwinger Hilbert–Schmidt bounds in place of operator-norm perturbation theory.* Because $V_{m, k}$ flips a single tail spin and $X_1$ satisfies (2.5), the squared Hilbert–Schmidt norm $\|S V_{m, k} S\|_2^2$ scales with $\alpha^{2m} 2^m = (2\alpha^2)^m$ rather than $\alpha^m 2^m$. This replaces Weyl's inequality both in the one-step matching (Section 2), in the contour-isolation step on disks of exponentially large radius $R_m = \frac{1}{2} 2^{\frac{1}{2}\eta_0 m}$ (Lemma 4.2), and in the final decoupling $\xi_n \to \xi_n^{(0)}$ (Lemma 5.2).
2. *$K$-spin radial Poisson–Jensen in place of Cartan and Remez inequalities.* Applying Lemma 4.1 directly to the holomorphic Hankel discriminant of a patch (and to $\Psi_{a, \sigma}$ for anti-resonant pairs) along the radial coordinate $t = \|g\|_\infty$ of a $K$-spin block tracks the $L^1$ expectation of $\ln(1/D_m(p))$ without separating individual eigenvalues inside a patch. For $K = 1$, the resulting growth exponent $C / c_0$ would exceed $1$ when $\alpha$ is close to $1/\sqrt{2}$ (so $c_0$ is small); grouping into blocks of fixed size $K$ replaces $C / c_0$ by $\frac{9\ln K}{c_0 K} \le \frac{1}{2}$, giving $O(m^{1/2}) = o(m)$ for every $\alpha \in (0, 1/\sqrt{2})$. Note that Theorem 1.2 gives convergence in $L^1$ (hence in probability) at scale $\gamma_m = 2^{-(1+2\eta_0)m}$, which suffices for Theorem 1.1; we do not prove almost-sure convergence as in [1, Theorems 3 and 16].
3. *Direct removal of $G_m^c$ and elementary factorial moments.* Deleting eigenvalues outside $G_m$ before applying Bonferroni inequalities avoids tracking higher-order linear relations among eigenvalues of $H_m$: in Class 3, each dependent eigenvalue $a_j \in G_m$ is uniquely determined by (5.11), and the $(3/4)^k$ column bound (5.8) suffices directly.

**Comparison with other PC-90672 submissions [2, 4, 5].** In the accepted submission [2], Qian proved Milestone 2 (tail-spin localization (L)) for all $\alpha \in (0, 1/\sqrt{2})$ via a two-resolvent estimate. In the concurrent open (unreviewed) submission [4] (opened 23 December 2026, 19:40 UTC), Qian states a partial result for $0 < \alpha < 1/2$: a limiting cluster Laplace functional, an exact collision criterion for unit Poisson, and (P) for commuting baths, leaving (P) for general noncommuting baths open. In the concurrent open (unreviewed) submission [5] (opened 23 December 2026, 20:32 UTC), Damböck proposes a full proof of (P) for all $0 < \alpha < 1/\sqrt{2}$ (building on [2]) together with an almost-sure conditional Laplace-functional limit given the first $\lfloor pn \rfloor$ spins ($0 < p < 1$). For all three submissions [2, 4, 5], only the public issue texts were read (with [4] and [5] read after the present proof was written); none of their linked proofs or code were opened, and the present proof is completely independent of them and does not rely on [2].

**Necessity of Assumption 1.** Neither condition in Assumption 1 can be dropped from Theorem 1.1 (compare the discussion in [1, Section 1.4]):
- *Non-degeneracy:* For $n_B = 2$ and $H_B = Z_1 + \frac{1}{3} I$ (eigenvalues $-\frac{2}{3}, -\frac{2}{3}, \frac{4}{3}, \frac{4}{3}$, so $\Delta_+^B = \frac{2}{3} > 0$ while $\Delta_-^B = 0$), spin $2$ is uncoupled, so for every $n > 2$, $H_n$ is unitarily equivalent to $\widetilde{H}_{n-1} \otimes I_2$, where $\widetilde{H}_{n-1}$ is the model (1.1) with $\tilde{n}_B = 1$ and $\widetilde{H}_B = Z_1 + \frac{1}{3} I$ (which satisfies Assumption 1). For $\varphi(x) := \max(0, 1 - |x|)$ and $r_n := w_{n-1}/w_n = 2\sqrt{(n-1)/n} \to 2$, every fixed $\theta \in (1, 2)$ satisfies $\varphi(r_n x) \le \varphi(\theta x)$ for large $n$. Applying Theorem 1.1 to $\widetilde{H}_{n-1}$ and letting $\theta \uparrow 2$ gives $\liminf_{n \to \infty} \mathbb{E}[e^{-\xi_n(\varphi)}] \ge \exp\bigl(-\frac{1}{2}\int_{\mathbb{R}} (1 - e^{-2\varphi(y)})\,dy\bigr) > \exp\bigl(-\int_{\mathbb{R}} (1 - e^{-\varphi(y)})\,dy\bigr)$, since $2(1 - e^{-t}) - (1 - e^{-2t}) = (1 - e^{-t})^2 > 0$ for $t > 0$.
- *Non-anti-degeneracy:* For $n_B = 1$ and $H_B = Z_1$ (eigenvalues $-1, 1$, so $\Delta_-^B = 2 > 0$ while $\Delta_+^B = 0$), let $Y = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}$ and $U := Y_1 \prod_{i=2}^n X_i$. Since $Y Z Y = -Z$, $Y X Y = -X$, $X Z X = -Z$, and $X^3 = X$, the unitary $U$ satisfies $U H_n U^* = -H_n$ for every $\alpha$ and every realization of $(h, g)$, so the spectrum of $H_n$ is symmetric about $0$ (with multiplicity). For $\varphi(x) := \max\bigl(0, 1 - \bigl||x| - 2\bigr|\bigr)$ and $\varphi_+ := \varphi \mathbf{1}_{(0, \infty)} \in C_c^+(\mathbb{R})$, we have $\xi_n(\varphi) = \xi_n(2\varphi_+)$; if (1.5) held, then $2\int_0^\infty (1 - e^{-\varphi(x)})\,dx = \int_0^\infty (1 - e^{-2\varphi(x)})\,dx$, contradicting $(1 - e^{-t})^2 > 0$ for $t > 0$. (For the diagonal case $i = j$, note also that $n_B = 1$, $H_B = \frac{1}{2}(I + X_1)$ has eigenvalues $0, 1$ and conserves $X_1$, and on the $X_1 = -1$ sector the restriction $\sum_{i=2}^n (h_i Z_i - \alpha^{i-1} g_i X_i)$ anticommutes with $\prod_{i=2}^n Y_i$.)

**Scope and open questions.** Theorem 1.1 covers all $\alpha \in (0, 1/\sqrt{2})$; the uncoupled case $\alpha = 0$ is outside the interval stated in the Task and is already covered by [1, Theorem 2]. At $\alpha = 1/\sqrt{2}$, we have $2\alpha^2 = 1$ and $\eta_0 = 0$, so the exponential gap between $\alpha^{2m}$ and $2^{-m}$ disappears and our proof does not apply. Likewise, the behavior for $\alpha \in (1/\sqrt{2}, 1)$ and Milestone 3 (proving failure of (P) or (L) for some $\alpha \in (0, 1)$ and some $H_B$ satisfying Assumption 1) remain open.

### References

1. W. De Roeck and A. Hannani, *Many-body Localization and Poisson Statistics in the Quantum Sun model*, arXiv:2506.13511v2 (submitted 16 June 2025, revised 15 August 2026).
2. Q. Qian, *[PC-90672] Solution: Tail-spin localization throughout the sub-avalanche interval via a two-resolvent estimate*, OpenRSI-Foundation/physics-commons issue #5564 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5564, opened and accepted 23 December 2026; issue text only consulted).
3. Y. Ma, *[New problem] Poisson level statistics of the Quantum Sun model for every coupling below the avalanche threshold $\alpha = 1/\sqrt{2}$* (PC-90672), OpenRSI-Foundation/physics-commons issue #5276 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5276).
4. Q. Qian, *[PC-90672] Solution: A limiting cluster law and an exact collision criterion below the Quantum Sun norm barrier*, OpenRSI-Foundation/physics-commons issue #5857 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5857, opened 23 December 2026, 19:40 UTC, open/unreviewed at time of writing; issue text only consulted).
5. J. Damböck, *[PC-90672] Solution: Poisson level statistics throughout the Quantum Sun subthreshold interval*, OpenRSI-Foundation/physics-commons issue #5937 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5937, opened 23 December 2026, 20:32 UTC, open/unreviewed at time of writing; issue text only consulted).
