# An Explicit Finite-Dimensional Quantum Channel with No Finite Coherent-Information Saturation (PC-6348)

## 1. Problem Statement, Construction, and Main Result

We answer Physics Commons problem PC-6348 (and Question 2 of Bhattacharyya, Mehta, and Zhao [1]) in the affirmative: there exists a fixed memoryless completely positive trace-preserving (CPTP) map $\Phi$ between finite-dimensional complex Hilbert spaces such that $q_n(\Phi) < Q(\Phi)$ for every positive integer $n$. In fact, we construct an explicit family of such channels for every integer $d \ge 5$, including a $6$-to-$12$ channel of Kraus rank $6$ whose Stinespring isometry, canonical Kraus operators, and Choi matrix all have exact real rational entries. The proof is self-contained and uses no external results other than basic finite-dimensional linear algebra and single-variable calculus (not even strong subadditivity of von Neumann entropy is needed for Theorem 1 or Corollary 2).

### 1.1. Notation and conventions

All Hilbert spaces below are nonzero and finite-dimensional over $\mathbb{C}$ (except where we note in Lemma 1(g) that an arbitrary Stinespring environment space $\mathcal{H}_{E'}$ yields the same coherent information). Inner products $\langle \cdot | \cdot \rangle$ are conjugate-linear in the first argument and linear in the second. For a finite-dimensional Hilbert space $\mathcal{H}$, let $\mathcal{L}(\mathcal{H})$ denote the algebra of linear operators on $\mathcal{H}$, let $I_{\mathcal{H}}$ (or $I$) denote the identity operator, let $X^\dagger$ denote the adjoint, and let $\|X\|_{\mathrm{op}} := \sup_{\||\psi\rangle\| = 1} \|X|\psi\rangle\|$ denote the operator norm. We write $X \succeq 0$ (resp. $X \succ 0$) if $X$ is Hermitian and positive semidefinite (resp. positive definite), and $X \succeq Y$ if $X - Y \succeq 0$. For $X \succeq 0$, $\operatorname{supp}(X) := (\ker X)^\perp = \operatorname{Im}(X)$, and $\lambda_{\min}(X), \lambda_{\max}(X)$ denote its smallest and largest eigenvalues. The set of density matrices is
$$\mathcal{D}(\mathcal{H}) := \{\rho \in \mathcal{L}(\mathcal{H}) : \rho \succeq 0,\; \operatorname{Tr}\rho = 1\}.$$

Define $\eta : [0, \infty) \to \mathbb{R}$ by $\eta(x) := -x \log_2 x$ for $x > 0$ and $\eta(0) := 0$, where $\log_2 x = (\ln x)/(\ln 2)$. For any $M \succeq 0$ with eigenvalues $\lambda_1, \dots, \lambda_N$ (counted with multiplicity), set $\widetilde{S}(M) := \sum_{j=1}^N \eta(\lambda_j)$. For $\rho \in \mathcal{D}(\mathcal{H})$, the von Neumann entropy in bits is $S(\rho) := \widetilde{S}(\rho)$. For a finite probability vector $p = (p_i)$, write $H(p) := \sum_i \eta(p_i)$, and for $x \in [0, 1]$, write $h_2(x) := \eta(x) + \eta(1 - x)$. For a positive integer $n$, set $[n] := \{1, \dots, n\}$, and set $[0] := \emptyset$. We adopt the empty-tensor-product convention $\mathcal{H}^{\otimes \emptyset} = \mathcal{H}^{\otimes 0} := \mathbb{C}$, $X^{\otimes \emptyset} = X^{\otimes 0} := 1$, and $\mathcal{M}^{\otimes 0} := \operatorname{id}_{\mathbb{C}}$ for linear maps $\mathcal{M}$ (with $\operatorname{Tr}_\emptyset := \operatorname{id}$ and $\operatorname{Tr}_{[k]} := \operatorname{Tr}$).

Given a CPTP map $\Phi : \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ with a Stinespring isometry $V : \mathcal{H}_A \to \mathcal{H}_B \otimes \mathcal{H}_E$ (so $V^\dagger V = I_{\mathcal{H}_A}$ and $\Phi(X) = \operatorname{Tr}_E(V X V^\dagger)$), its complementary channel is $\Phi^c : \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_E)$, $\Phi^c(X) := \operatorname{Tr}_B(V X V^\dagger)$. For each integer $n \ge 1$ and $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$, the $n$-use coherent information is
$$I_c(\Phi^{\otimes n}, \rho) := S\bigl(\Phi^{\otimes n}(\rho)\bigr) - S\bigl((\Phi^c)^{\otimes n}(\rho)\bigr),$$
the normalized maximum $n$-use coherent information is
$$q_n(\Phi) := \frac{1}{n} \max_{\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})} I_c(\Phi^{\otimes n}, \rho),$$
and the unassisted quantum capacity is $Q(\Phi) := \sup_{n \ge 1} q_n(\Phi)$ (which equals $\lim_{n \to \infty} q_n(\Phi)$ and is independent of the choice of Stinespring dilation; see Lemma 1(g)).

### 1.2. The channel family $\Phi_{d, \delta, r}$

Let $d \ge 2$ be an integer and let $\delta, r \in (0, 1)$. Define three finite-dimensional Hilbert spaces with fixed orthonormal bases:
- Input space $\mathcal{H}_A = \mathcal{H}_0 \oplus \mathcal{H}_1 \cong \mathbb{C}^{d+1}$, with orthonormal basis $\{|0\rangle, \dots, |d-1\rangle, |{*}\rangle\}$, where $\mathcal{H}_0 := \operatorname{span}\{|0\rangle, \dots, |d-1\rangle\}$ ($\dim \mathcal{H}_0 = d$) and $\mathcal{H}_1 := \mathbb{C}|{*}\rangle$ ($\dim \mathcal{H}_1 = 1$).
- Environment space $\mathcal{H}_E \cong \mathbb{C}^{d+1}$, with orthonormal basis $\{|0\rangle_E, \dots, |d-1\rangle_E, |e\rangle_E\}$.
- Output space $\mathcal{H}_B = \mathcal{B}_0 \oplus \mathcal{B}_1 \cong \mathbb{C}^{2d+2}$, with orthonormal basis $\{|e_B\rangle, |b_0\rangle, \dots, |b_{d-1}\rangle, |c_0\rangle, \dots, |c_{d-1}\rangle, |c_e\rangle\}$, where $\mathcal{B}_0 := \operatorname{span}\{|e_B\rangle, |b_0\rangle, \dots, |b_{d-1}\rangle\}$ and $\mathcal{B}_1 := \operatorname{span}\{|c_0\rangle, \dots, |c_{d-1}\rangle, |c_e\rangle\}$.

Set
$$r_0 := 1 - r, \qquad r_1 = \dots = r_{d-1} = r_e := \frac{r}{d},$$
so that all $d + 1$ weights are strictly positive and $\sum_{j=0}^{d-1} r_j + r_e = (1 - r) + d \cdot (r/d) = 1$. Define the linear map $V : \mathcal{H}_A \to \mathcal{H}_B \otimes \mathcal{H}_E$ on the orthonormal basis of $\mathcal{H}_A$ by
$$V|j\rangle := \sqrt{1 - \delta}\, |e_B\rangle \otimes |j\rangle_E + \sqrt{\delta}\, |b_j\rangle \otimes |e\rangle_E \qquad (j \in \{0, \dots, d-1\}), \tag{1}$$
$$V|{*}\rangle := \sum_{j=0}^{d-1} \sqrt{r_j}\, |c_j\rangle \otimes |j\rangle_E + \sqrt{r_e}\, |c_e\rangle \otimes |e\rangle_E, \tag{2}$$
and define $\Phi_{d, \delta, r}(X) := \operatorname{Tr}_E(V X V^\dagger)$ and $\Phi_{d, \delta, r}^c(X) := \operatorname{Tr}_B(V X V^\dagger)$.

Conceptually, $\Phi_{d, \delta, r}$ is a shared-environment direct sum of the $d$-dimensional quantum erasure channel of erasure probability $1 - \delta$ (acting on $\mathcal{H}_0$ with output in $\mathcal{B}_0$) and a single orthogonal input state $|{*}\rangle$ mapped to a pure state on $\mathcal{B}_1 \otimes \mathcal{H}_E$ whose environment marginal $\sigma_* = \operatorname{diag}(r_0, r_1, \dots, r_{d-1}, r_e)$ is strictly positive definite and close to $|0\rangle\langle 0|_E$ when $r$ is small.

### 1.3. Main results

For each $n \ge 1$ and $s = (s_1, \dots, s_n) \in \{0, 1\}^n$, let $\mathcal{H}_s := \bigotimes_{i=1}^n \mathcal{H}_{s_i} \subseteq \mathcal{H}_A^{\otimes n}$ and let $P_s$ be the orthogonal projector onto $\mathcal{H}_s$. We call $\rho \in \mathcal{L}(\mathcal{H}_A^{\otimes n})$ *sector-diagonal* if $\rho = \sum_{s \in \{0,1\}^n} P_s \rho P_s$.

**Theorem 1.** *Let $d \ge 5$ be an integer and let $\delta, r \in (0, 1)$ satisfy*
$$\max(\delta, r) + 2\delta \log_2 d \le \frac{1}{10000}, \tag{3}$$
$$\gamma := \frac{1 - \delta + \delta d^2}{d(1 - \delta)^2} \le \frac{10}{49}. \tag{4}$$
*Then $\Phi := \Phi_{d, \delta, r} : \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ is a CPTP map of input dimension $d + 1$, output dimension $2d + 2$, and Kraus rank $d + 1$ with the following properties:*
1. *For every integer $n \ge 360$ and every global maximizer $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ of $I_c(\Phi^{\otimes n}, \cdot)$, the state $\rho$ is sector-diagonal and strictly positive definite on $\mathcal{H}_A^{\otimes n}$, and there exists an integer $m_0 \ge 2$ such that for every integer $m \ge m_0$, $\rho^{\otimes m}$ is not a local maximizer of $I_c(\Phi^{\otimes mn}, \cdot)$ on $\mathcal{D}(\mathcal{H}_A^{\otimes mn})$; in particular, $q_n(\Phi) < q_{mn}(\Phi)$.*
2. *For every integer $n \ge 1$, there exists an integer $M \ge 2$ such that $q_n(\Phi) < q_{Mn}(\Phi)$, and consequently*
   $$q_n(\Phi) < Q(\Phi) \qquad \text{for every integer } n \ge 1.$$
3. *The capacity satisfies $1 - \max(\delta, r) \le q_1(\Phi) < Q(\Phi) \le 1 + 2\delta \log_2 d$.*

(For every fixed $d \ge 5$, as $\delta, r \to 0^+$ the left-hand side of (3) tends to $0$ and $\gamma \to 1/d \le 1/5 < 10/49$, so (3)–(4) hold on a nonempty open subset of $(0, 1)^2$. In fact $Q(\Phi) \le 1$ if one also invokes strong subadditivity; see Remark 2.)

**Corollary 2 (Explicit $6$-to-$12$ rational channel).** *Set $d := 5$,*
$$\delta := \left(\frac{2000}{1000001}\right)^2 = \frac{4000000}{1000002000001}, \qquad r := 5\left(\frac{400}{200001}\right)^2 = \frac{800000}{40000400001},$$
*so that $\sqrt{\delta} = \frac{2000}{1000001}$, $\sqrt{1 - \delta} = \frac{999999}{1000001}$, $\sqrt{r_0} = \frac{199999}{200001}$, and $\sqrt{r_1} = \dots = \sqrt{r_4} = \sqrt{r_e} = \frac{400}{200001}$. Then $\Phi := \Phi_{5, \delta, r} : \mathcal{L}(\mathbb{C}^6) \to \mathcal{L}(\mathbb{C}^{12})$ (with $\dim \mathcal{H}_E = 6$ and Kraus rank $6$) has all entries of its Stinespring isometry $V$, its six Kraus operators $K_0, \dots, K_4, K_e$ (from Lemma 2(1)), and its $72 \times 72$ Choi matrix in $\mathbb{Q}$, satisfies $q_n(\Phi) < Q(\Phi)$ for every integer $n \ge 1$, and obeys*
$$\frac{49999}{50000} < 1 - r \le q_1(\Phi) < Q(\Phi) \le 1 + 2\delta \log_2 5 < 1 + \frac{3}{125000}.$$

### 1.4. Proof idea

For any $n \ge 1$ and any global maximizer $\rho$ of $I_c(\Phi^{\otimes n}, \cdot)$:
1. Because $\mathcal{B}_0 \perp \mathcal{B}_1$, pinching $\rho$ onto the sectors $\mathcal{H}_s$ leaves $\rho_E = (\Phi^c)^{\otimes n}(\rho)$ unchanged and strictly increases $S(\rho_B)$ unless $\rho$ is already sector-diagonal (Lemma 3(1)).
2. Because $|{*}\rangle^{\otimes n}$ lands in an orthogonal receiver sector while producing the strictly positive definite environment state $\sigma_*^{\otimes n}$, an $\eta(t) = t \log_2(1/t)$ singularity forces $p_{1^n} > 0$, hence $\rho_E \succ 0$ (Lemma 3(2)). Once $\rho_E \succ 0$, mixing in any pure state in $\ker \rho \cap \mathcal{H}_s$ costs only $O(t)$ in $S(\rho_E)$ but gains $\delta^{k(s)} t \log_2(1/t)$ in $S(\rho_B)$ on the all-unerased receiver block, forcing $\rho \succ 0$ and $\rho_B \succ 0$ (Lemma 3(3)).
3. The trial state $\frac{1}{2}|0\rangle\langle 0| + \frac{1}{2}|{*}\rangle\langle{*}|$ gives $q_n(\Phi) \ge q_1(\Phi) \ge 1 - \max(\delta, r) \approx 1$. Comparing with the upper bound $H(p) + 2\delta n \log_2 d - \sum_s p_s S(\rho_s)$ forces $H(p) \approx n$ and $\sum_s p_s S(\rho_s) \approx 0$, yielding a sector $s$ with $k = k(s) \ge \frac{9}{20} n$, $p_s > \frac{1}{20} 2^{-n}$, and a top eigenvector $|v_0\rangle$ of $\rho_s$ of eigenvalue $\lambda_0 \ge 2^{-n/100}$ (Lemma 4).
4. On that sector, we choose a non-Hermitian rank-one perturbation $Z = |v_0\rangle\langle w| \otimes |{*}\rangle\langle{*}|^{\otimes (n-k)}$ with $|w\rangle \perp |v_0\rangle$. For each surviving subset $T \subseteq [k]$, the Schmidt decomposition of $|v_0\rangle$ and a Schur complement bound the receiver right-logarithmic-derivative (RLD) contribution by $\lambda_0^{-1} \langle w | \Omega_T | w \rangle$ where $\operatorname{Tr}\Omega_T \le d^{2|T|}$. Averaging over $|w\rangle \in |v_0\rangle^\perp$ gives a unit vector $|w\rangle$ with $\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B) \le (p_s \lambda_0)^{-1} ((1 - \delta + \delta d^2)/d)^k$ (Lemma 6). Crucially, this depends on $\lambda_0$, not on the tiny eigenvalue $\lambda_{\min}(\rho_s)$.
5. Because $\rho \succ 0$, we may perturb $\rho^{\otimes m}$ in the four Hermitian directions $\pm(Z^{\otimes m} + (Z^\dagger)^{\otimes m})$ and $\pm(i Z^{\otimes m} - i (Z^\dagger)^{\otimes m})$. At second order, the receiver Bogoliubov–Kubo–Mori (BKM) curvature is at most $(1 + m \ln \kappa_B) (\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B))^m$, whereas the environment BKM curvature is at least $2 (1 - \delta)^{2km}$ by a Cauchy–Schwarz (SLD) bound (Lemma 5). For $d \ge 5$ and $n \ge 360$, the ratio of the two exponential bases exceeds $2$; although $\ln \kappa_B$ is large enough to prevent a gain at $m = 1$, the factor $1 + m \ln \kappa_B$ grows only linearly in $m$ while $2^m$ grows exponentially, so $q_{mn}(\Phi) > q_n(\Phi)$ for all $m \ge \max(2, \lceil \ln \kappa_B \rceil)$. Superadditivity ($q_n \le q_{360 n}$) then covers all $n \ge 1$.

---

## 2. Elementary Entropy Preliminaries

**Lemma 1.** *Let $\mathcal{H}, \mathcal{H}_X, \mathcal{H}_Y$ be finite-dimensional Hilbert spaces.*
- *(a) (Basic identities.) For $M \succeq 0$ and $c > 0$, $\widetilde{S}(cM) = c\widetilde{S}(M) - (c \log_2 c)\operatorname{Tr} M$. If $0 \preceq M \preceq I$, then $\widetilde{S}(M) \ge 0$. If $M_1, M_2 \succeq 0$ satisfy $M_1 M_2 = 0$, then $\widetilde{S}(M_1 + M_2) = \widetilde{S}(M_1) + \widetilde{S}(M_2)$. Consequently, if $p = (p_i)_{i=1}^L$ is a probability vector and $\rho_i \in \mathcal{D}(\mathcal{H})$ satisfy $\rho_i \rho_j = 0$ whenever $i \ne j$ and $p_i p_j > 0$, then $S(\sum_i p_i \rho_i) = H(p) + \sum_{i : p_i > 0} p_i S(\rho_i)$. For $\rho_X \in \mathcal{D}(\mathcal{H}_X)$ and $\rho_Y \in \mathcal{D}(\mathcal{H}_Y)$, $S(\rho_X \otimes \rho_Y) = S(\rho_X) + S(\rho_Y)$.*
- *(b) (Concavity.) For $A, B \succeq 0$ and $t \in [0, 1]$, $\widetilde{S}((1 - t)A + tB) \ge (1 - t)\widetilde{S}(A) + t\widetilde{S}(B)$. In particular, for any probability vector $(p_i)_{i=1}^L$ and $\rho_i \in \mathcal{D}(\mathcal{H})$, $S(\sum_{i=1}^L p_i \rho_i) \ge \sum_{i=1}^L p_i S(\rho_i)$.*
- *(c) (Klein's inequality.) Let $\rho, \sigma \in \mathcal{D}(\mathcal{H})$ with $\operatorname{supp}(\rho) \subseteq \operatorname{supp}(\sigma)$, and let $\log_2 \sigma$ act as the functional calculus of $\log_2$ on $\operatorname{supp}(\sigma)$ and as $0$ on $\ker(\sigma)$. Then $S(\rho) \le -\operatorname{Tr}(\rho \log_2 \sigma)$, with equality if and only if $\rho = \sigma$.*
- *(d) (Pinching.) Let $\{Q_\alpha\}_{\alpha=1}^L$ be orthogonal projectors on $\mathcal{H}$ with $Q_\alpha Q_\beta = 0$ for $\alpha \ne \beta$ and $\sum_{\alpha=1}^L Q_\alpha = I_{\mathcal{H}}$. For any $\omega \in \mathcal{D}(\mathcal{H})$, set $\widetilde{\omega} := \sum_{\alpha=1}^L Q_\alpha \omega Q_\alpha \in \mathcal{D}(\mathcal{H})$. Then $S(\omega) \le S(\widetilde{\omega})$, with equality if and only if $\omega = \widetilde{\omega}$.*
- *(e) (Subadditivity, dimension, and largest eigenvalue.) For $\rho_{XY} \in \mathcal{D}(\mathcal{H}_X \otimes \mathcal{H}_Y)$ with marginals $\rho_X = \operatorname{Tr}_Y \rho_{XY}$ and $\rho_Y = \operatorname{Tr}_X \rho_{XY}$, we have $S(\rho_{XY}) \le S(\rho_X) + S(\rho_Y)$. For every $\rho \in \mathcal{D}(\mathcal{H})$, $0 \le S(\rho) \le \log_2 \dim \mathcal{H}$ and $\lambda_{\max}(\rho) \ge 2^{-S(\rho)}$.*
- *(f) (Scalar entropy bounds.) We have $\frac{1}{2} < \ln 2 < 1$. Moreover:*
  1. *For all $q \in [0, 1]$, $1 - h_2(q) \ge 2(q - \frac{1}{2})^2$.*
  2. *For all $a, b \ge 0$, $\eta(\frac{a+b}{2}) - \frac{1}{2}(\eta(a) + \eta(b)) \le \frac{1}{2}|a - b|$.*
  3. *For all $x \in [0, 1)$, $\eta(1 - x) \le 2x$.*
- *(g) (Well-definedness, Stinespring independence, and superadditivity.) For any CPTP map $\Phi : \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ and every $n \ge 1$, the value $I_c(\Phi^{\otimes n}, \rho)$ is independent of the choice of Stinespring dilation of $\Phi$, the maximum defining $q_n(\Phi)$ is attained, and $0 \le q_n(\Phi) \le \log_2 \dim \mathcal{H}_B$. For all integers $n, m \ge 1$, $(n + m) q_{n+m}(\Phi) \ge n q_n(\Phi) + m q_m(\Phi)$, so $q_{mn}(\Phi) \ge q_n(\Phi)$, and $Q(\Phi) = \sup_{n \ge 1} q_n(\Phi) = \lim_{n \to \infty} q_n(\Phi) < \infty$.*

*Proof.*
(a) For $x \ge 0$ and $c > 0$, $\eta(cx) = c\eta(x) - (c \log_2 c) x$ (including $x = 0$); summing over the eigenvalues of $M$ yields the scaling identity. If $0 \preceq M \preceq I$, every eigenvalue lies in $[0, 1]$, where $\eta \ge 0$. If $M_1, M_2 \succeq 0$ and $M_1 M_2 = 0$, then $M_2 M_1 = (M_1 M_2)^\dagger = 0$, so $M_1$ and $M_2$ admit a common orthonormal eigenbasis in which at least one of the two eigenvalues vanishes on each basis vector; since $\eta(0) = 0$, $\widetilde{S}(M_1 + M_2) = \widetilde{S}(M_1) + \widetilde{S}(M_2)$. Applying this by induction to the nonzero terms $p_i \rho_i$ and using the scaling identity (with $\operatorname{Tr}\rho_i = 1$) gives $S(\sum_i p_i \rho_i) = \sum_{i : p_i > 0} (p_i S(\rho_i) + \eta(p_i)) = H(p) + \sum_{i : p_i > 0} p_i S(\rho_i)$. For $\rho_X \otimes \rho_Y$, if $\rho_X$ has eigenvalues $(a_j)$ and $\rho_Y$ has eigenvalues $(b_k)$, then $\sum_{j, k} \eta(a_j b_k) = \sum_{j : a_j > 0} \sum_{k : b_k > 0} (a_j \eta(b_k) + b_k \eta(a_j)) = S(\rho_Y) + S(\rho_X)$.

(b) The function $\eta$ is continuous on $[0, \infty)$ and satisfies $\eta''(x) = -1/(x \ln 2) < 0$ for $x > 0$, hence is concave on $[0, \infty)$. For any $M \succeq 0$ with spectral decomposition $M = \sum_k \mu_k |v_k\rangle\langle v_k|$ and any unit vector $|u\rangle$, Jensen's inequality gives $\eta(\langle u | M | u \rangle) = \eta(\sum_k |\langle u | v_k \rangle|^2 \mu_k) \ge \sum_k |\langle u | v_k \rangle|^2 \eta(\mu_k) = \langle u | \eta(M) | u \rangle$. Let $\{|u_j\rangle\}$ be an orthonormal eigenbasis of $C := (1 - t)A + tB$. Then
$$\widetilde{S}(C) = \sum_j \eta\bigl((1 - t)\langle u_j | A | u_j \rangle + t \langle u_j | B | u_j \rangle\bigr) \ge (1 - t)\sum_j \langle u_j | \eta(A) | u_j \rangle + t \sum_j \langle u_j | \eta(B) | u_j \rangle = (1 - t)\widetilde{S}(A) + t\widetilde{S}(B).$$
The $L$-term bound follows by induction on $L$.

(c) Write $\rho = \sum_j a_j |u_j\rangle\langle u_j|$ and $\sigma = \sum_k b_k |v_k\rangle\langle v_k|$, where $\{|u_j\rangle\}$ and $\{|v_k\rangle\}$ are orthonormal bases of $\operatorname{supp}(\rho)$ and $\operatorname{supp}(\sigma)$ and all $a_j, b_k > 0$. Set $w_{jk} := |\langle u_j | v_k \rangle|^2 \ge 0$. Since each $|u_j\rangle \in \operatorname{supp}(\sigma)$, we have $\sum_k w_{jk} = 1$ for every $j$; by Bessel's inequality, $\sum_j w_{jk} \le 1$ for every $k$. Using $\ln x \le x - 1$ for all $x > 0$ (with equality iff $x = 1$),
$$\begin{aligned}
(\ln 2)\bigl(S(\rho) + \operatorname{Tr}(\rho \log_2 \sigma)\bigr)
&= \sum_{j, k} a_j w_{jk} \ln\!\left(\frac{b_k}{a_j}\right)
\le \sum_{j, k} a_j w_{jk} \left(\frac{b_k}{a_j} - 1\right) \\
&= \sum_k b_k \sum_j w_{jk} - \sum_j a_j \le \sum_k b_k - 1 = 0.
\end{aligned}$$
Dividing by $\ln 2 > 0$ gives $S(\rho) \le -\operatorname{Tr}(\rho \log_2 \sigma)$. If equality holds, then $\sum_j w_{jk} = 1$ for all $k$ (so each $|v_k\rangle \in \operatorname{supp}(\rho)$, giving $\operatorname{supp}(\sigma) = \operatorname{supp}(\rho)$) and $b_k = a_j$ whenever $w_{jk} > 0$. Hence for every $j$, $\sigma |u_j\rangle = \sum_k b_k \langle v_k | u_j \rangle |v_k\rangle = a_j \sum_k \langle v_k | u_j \rangle |v_k\rangle = a_j |u_j\rangle = \rho |u_j\rangle$, and both vanish on $\operatorname{supp}(\rho)^\perp$, so $\rho = \sigma$. The converse is immediate.

(d) Clearly $\widetilde{\omega} \succeq 0$ and $\operatorname{Tr}\widetilde{\omega} = \sum_\alpha \operatorname{Tr}(Q_\alpha \omega) = \operatorname{Tr}\omega = 1$. If $|x\rangle \in \ker \widetilde{\omega}$, then $0 = \langle x | \widetilde{\omega} | x \rangle = \sum_\alpha \|\omega^{1/2} Q_\alpha |x\rangle\|^2$, so $\omega^{1/2} Q_\alpha |x\rangle = 0$ for each $\alpha$; summing over $\alpha$ gives $\omega^{1/2}|x\rangle = 0$, hence $|x\rangle \in \ker \omega$. Thus $\operatorname{supp}(\omega) \subseteq \operatorname{supp}(\widetilde{\omega})$. Since each $Q_\alpha$ commutes with $\widetilde{\omega}$, it commutes with $\log_2 \widetilde{\omega}$, so $\operatorname{Tr}(\omega \log_2 \widetilde{\omega}) = \sum_\alpha \operatorname{Tr}(Q_\alpha \omega Q_\alpha \log_2 \widetilde{\omega}) = \operatorname{Tr}(\widetilde{\omega} \log_2 \widetilde{\omega}) = -S(\widetilde{\omega})$. Part (c) yields $S(\omega) \le S(\widetilde{\omega})$, with equality iff $\omega = \widetilde{\omega}$.

(e) Let $\Pi_X$ and $\Pi_Y$ project onto $\operatorname{supp}(\rho_X)$ and $\operatorname{supp}(\rho_Y)$. Then $\operatorname{Tr}(\rho_{XY}((I - \Pi_X) \otimes I_Y)) = \operatorname{Tr}(\rho_X(I - \Pi_X)) = 0$ and $\operatorname{Tr}(\rho_{XY}(I_X \otimes (I - \Pi_Y))) = 0$. Since $I - \Pi_X \otimes \Pi_Y \preceq (I - \Pi_X) \otimes I_Y + I_X \otimes (I - \Pi_Y)$, we get $\operatorname{Tr}(\rho_{XY}(I - \Pi_X \otimes \Pi_Y)) = 0$, so $\operatorname{supp}(\rho_{XY}) \subseteq \operatorname{supp}(\rho_X) \otimes \operatorname{supp}(\rho_Y) = \operatorname{supp}(\rho_X \otimes \rho_Y)$, and hence $\rho_{XY} = (\Pi_X \otimes \Pi_Y)\rho_{XY}(\Pi_X \otimes \Pi_Y)$. Because $\log_2 \rho_X$ vanishes on $\ker \rho_X$ and $\log_2 \rho_Y$ vanishes on $\ker \rho_Y$, we have $\log_2(\rho_X \otimes \rho_Y) = (\log_2 \rho_X) \otimes \Pi_Y + \Pi_X \otimes (\log_2 \rho_Y)$ on all of $\mathcal{H}_X \otimes \mathcal{H}_Y$. Using $\rho_{XY}(I_X \otimes \Pi_Y) = \rho_{XY}$ and $\rho_{XY}(\Pi_X \otimes I_Y) = \rho_{XY}$, we get $\operatorname{Tr}(\rho_{XY}((\log_2 \rho_X) \otimes \Pi_Y)) = \operatorname{Tr}(\rho_{XY}((\log_2 \rho_X) \otimes I_Y)) = \operatorname{Tr}(\rho_X \log_2 \rho_X)$ and similarly $\operatorname{Tr}(\rho_{XY}(\Pi_X \otimes (\log_2 \rho_Y))) = \operatorname{Tr}(\rho_Y \log_2 \rho_Y)$. Thus $-\operatorname{Tr}(\rho_{XY} \log_2(\rho_X \otimes \rho_Y)) = S(\rho_X) + S(\rho_Y)$, and (c) yields $S(\rho_{XY}) \le S(\rho_X) + S(\rho_Y)$. For $\rho \in \mathcal{D}(\mathcal{H})$, $0 \preceq \rho \preceq I$ gives $S(\rho) \ge 0$, and (c) with $\sigma = I / \dim \mathcal{H}$ gives $S(\rho) \le \log_2 \dim \mathcal{H}$. Finally, writing the positive eigenvalues of $\rho$ as $(a_j)$, we have $a_j \le \lambda_{\max}(\rho)$ and thus $S(\rho) = \sum_j a_j \log_2(1/a_j) \ge \log_2(1/\lambda_{\max}(\rho))$, i.e., $\lambda_{\max}(\rho) \ge 2^{-S(\rho)}$.

(f) Since $\frac{1}{2} < \frac{1}{u} < 1$ on $(1, 2)$, integrating over $[1, 2]$ gives $\frac{1}{2} < \ln 2 < 1$.
1. Set $\varphi(q) := 1 - h_2(q) - 2(q - \frac{1}{2})^2$. It is continuous on $[0, 1]$, satisfies $\varphi(\frac{1}{2}) = \varphi'(\frac{1}{2}) = 0$, and for $q \in (0, 1)$ obeys $\varphi''(q) = \frac{1}{q(1-q)\ln 2} - 4 \ge \frac{4}{\ln 2} - 4 > 0$ because $q(1 - q) = \frac{1}{4} - (q - \frac{1}{2})^2 \le \frac{1}{4}$ and $\ln 2 < 1$. Hence $\varphi(q) \ge 0$ for all $q \in (0, 1)$, and by continuity for all $q \in [0, 1]$.
2. By symmetry assume $0 \le a \le b$. If $a = b$, both sides are $0$. If $a = 0 < b$, then $\eta(b/2) - \frac{1}{2}\eta(b) = \frac{b}{2} = \frac{1}{2}|a - b|$. If $0 < a < b$, put $s := a + b$ and $t := a/s \in (0, \frac{1}{2})$. Using $\eta(cx) = c\eta(x) - (c\log_2 c)x$,
   $$\eta\!\left(\frac{s}{2}\right) - \frac{\eta(st) + \eta(s(1-t))}{2} = \frac{s}{2}(1 - \log_2 s) - \frac{s}{2}\bigl(h_2(t) - \log_2 s\bigr) = \frac{s}{2}\bigl(1 - h_2(t)\bigr).$$
   Since $h_2$ is concave on $[0, \frac{1}{2}]$ with $h_2(0) = 0$ and $h_2(\frac{1}{2}) = 1$, we have $h_2(t) = h_2((1 - 2t)\cdot 0 + 2t \cdot \frac{1}{2}) \ge 2t$, so $\frac{s}{2}(1 - h_2(t)) \le \frac{s}{2}(1 - 2t) = \frac{b - a}{2}$.
3. For $x \in [0, 1)$, applying $\ln u \le u - 1$ to $u = (1 - x)^{-1}$ gives $-(1 - x)\ln(1 - x) \le x$. Dividing by $\ln 2 > \frac{1}{2}$ yields $\eta(1 - x) \le x / \ln 2 \le 2x$.

(g) Let $V' : \mathcal{H}_A \to \mathcal{H}_B \otimes \mathcal{H}_{E'}$ be any Stinespring isometry of $\Phi$ (with $\mathcal{H}_{E'}$ any complex Hilbert space), and write $(\Phi')^c(X) = \operatorname{Tr}_B(V' X (V')^\dagger)$. Given $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ with spectral decomposition $\rho = \sum_j a_j |u_j\rangle\langle u_j|$, let $|\psi\rangle := \sum_j \sqrt{a_j}\, |j\rangle_R \otimes |u_j\rangle \in \mathcal{H}_R \otimes \mathcal{H}_A^{\otimes n}$ be a purification ($\dim \mathcal{H}_R = \dim \mathcal{H}_A^{\otimes n}$). Then $|\Psi\rangle := (I_R \otimes (V')^{\otimes n})|\psi\rangle$ is a unit vector in $(\mathcal{H}_R \otimes \mathcal{H}_B^{\otimes n}) \otimes \mathcal{H}_{E'}^{\otimes n}$ (under the canonical reordering of tensor factors). Because $\mathcal{H}_R \otimes \mathcal{H}_B^{\otimes n}$ is finite-dimensional, $|\Psi\rangle$ lies in $(\mathcal{H}_R \otimes \mathcal{H}_B^{\otimes n}) \otimes \mathcal{E}_0$ for a finite-dimensional subspace $\mathcal{E}_0 \subseteq \mathcal{H}_{E'}^{\otimes n}$, and by the Schmidt decomposition (singular value decomposition) its two reduced density matrices $\operatorname{Tr}_{(E')^n}|\Psi\rangle\langle\Psi| = (\operatorname{id}_R \otimes \Phi^{\otimes n})(|\psi\rangle\langle\psi|)$ and $\operatorname{Tr}_{R B^n}|\Psi\rangle\langle\Psi| = ((\Phi')^c)^{\otimes n}(\rho)$ have the exact same nonzero eigenvalues with multiplicity. Thus $S(((\Phi')^c)^{\otimes n}(\rho)) = S((\operatorname{id}_R \otimes \Phi^{\otimes n})(|\psi\rangle\langle\psi|))$, which does not depend on the choice of Stinespring dilation $V'$.

Fix a Stinespring isometry $V : \mathcal{H}_A \to \mathcal{H}_B \otimes \mathcal{H}_E$ with $\mathcal{H}_E$ finite-dimensional (obtained from any $V'$ by restricting $\mathcal{H}_{E'}$ to the finite-dimensional span of $\{(\langle b|_B \otimes I_{E'}) V' |a\rangle\}$ over bases of $\mathcal{H}_A$ and $\mathcal{H}_B$). Since $\mathcal{D}(\mathcal{H}_A^{\otimes n})$ is nonempty, closed, and bounded in the finite-dimensional space $\mathcal{L}(\mathcal{H}_A^{\otimes n})$, it is compact. Ordered eigenvalues of Hermitian matrices are continuous (by the Courant–Fischer min-max theorem, $|\lambda_j(A) - \lambda_j(B)| \le \|A - B\|_{\mathrm{op}}$), and $\eta$ is continuous on $[0, 1]$, so $\rho \mapsto I_c(\Phi^{\otimes n}, \rho)$ is continuous and attains its maximum. For any pure input $|\phi\rangle\langle\phi|$, $\Phi^{\otimes n}(|\phi\rangle\langle\phi|)$ and $(\Phi^c)^{\otimes n}(|\phi\rangle\langle\phi|)$ are the two marginals of the pure state $V^{\otimes n}|\phi\rangle$, so $I_c(\Phi^{\otimes n}, |\phi\rangle\langle\phi|) = 0$, giving $q_n(\Phi) \ge 0$. By (e), $I_c(\Phi^{\otimes n}, \rho) \le S(\Phi^{\otimes n}(\rho)) \le n \log_2 \dim \mathcal{H}_B$, so $q_n(\Phi) \le \log_2 \dim \mathcal{H}_B$ and $Q(\Phi) < \infty$.

Let $a_n := n q_n(\Phi) \ge 0$. For maximizers $\rho_n \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ and $\rho_m \in \mathcal{D}(\mathcal{H}_A^{\otimes m})$, part (a) gives $a_{n+m} \ge I_c(\Phi^{\otimes (n+m)}, \rho_n \otimes \rho_m) = a_n + a_m$. By induction, $a_{mn} \ge m a_n$, so $q_{mn}(\Phi) \ge q_n(\Phi)$. Finally, fix any $k \ge 1$; for every $n \ge k$, write $n = tk + s$ with $t = \lfloor n/k \rfloor \ge 1$ and $0 \le s < k$. Then $a_n \ge t a_k$ (since $a_s \ge 0$ for $s \ge 1$), so $q_n(\Phi) \ge \frac{tk}{n} q_k(\Phi) \to q_k(\Phi)$ as $n \to \infty$. Thus $\liminf_{n \to \infty} q_n(\Phi) \ge q_k(\Phi)$ for all $k \ge 1$, giving $\liminf_{n \to \infty} q_n(\Phi) \ge Q(\Phi) \ge \limsup_{n \to \infty} q_n(\Phi)$, so $\lim_{n \to \infty} q_n(\Phi) = Q(\Phi)$. $\square$

---

## 3. Action of $\Phi_{d, \delta, r}$ and Its Tensor Powers

Let $d \ge 2$ and $\delta, r \in (0, 1)$, and write $\Phi := \Phi_{d, \delta, r}$. Let $P_0, P_1$ be the orthogonal projectors of $\mathcal{H}_A$ onto $\mathcal{H}_0, \mathcal{H}_1$, and let $Q_0, Q_1$ be the orthogonal projectors of $\mathcal{H}_B$ onto $\mathcal{B}_0, \mathcal{B}_1$. Define the isometries $J : \mathcal{H}_0 \to \mathcal{B}_0$ by $J|j\rangle := |b_j\rangle$ and $J_E : \mathcal{H}_0 \to \mathcal{H}_E$ by $J_E|j\rangle := |j\rangle_E$ for $j \in \{0, \dots, d-1\}$, and define the density matrices
$$\sigma_{B_1} := \sum_{j=0}^{d-1} r_j |c_j\rangle\langle c_j| + r_e |c_e\rangle\langle c_e| \in \mathcal{D}(\mathcal{B}_1), \qquad \sigma_* := \sum_{j=0}^{d-1} r_j |j\rangle\langle j|_E + r_e |e\rangle\langle e|_E \in \mathcal{D}(\mathcal{H}_E).$$
Note that $\sigma_{B_1} \succ 0$ on $\mathcal{B}_1$, $\sigma_* \succ 0$ on $\mathcal{H}_E$ with $\lambda_{\min}(\sigma_*) = \min(1 - r, r/d) > 0$, and $S(\sigma_{B_1}) = S(\sigma_*)$ because both have the same eigenvalues $(r_0, r_1, \dots, r_{d-1}, r_e)$.

**Lemma 2.** *For every integer $d \ge 2$ and all $\delta, r \in (0, 1)$:*
1. *$V$ is an isometry ($V^\dagger V = I_{\mathcal{H}_A}$), so $\Phi$ and $\Phi^c$ are CPTP. The $d + 1$ Kraus operators $K_\alpha := (I_B \otimes \langle \alpha|_E) V$ ($\alpha \in \{0, \dots, d-1, e\}$) are*
   $$K_j = \sqrt{1 - \delta}\, |e_B\rangle\langle j| + \sqrt{r_j}\, |c_j\rangle\langle{*}| \quad (0 \le j \le d-1), \qquad K_e = \sqrt{\delta}\sum_{j=0}^{d-1} |b_j\rangle\langle j| + \sqrt{r_e}\, |c_e\rangle\langle{*}|.$$
   *They are nonzero and pairwise Hilbert–Schmidt orthogonal, so $\Phi$ has Kraus rank $d + 1$ (equivalently, its Choi matrix $J_\Phi := \sum_{a, a'} |a\rangle\langle a'| \otimes \Phi(|a\rangle\langle a'|) \in \mathcal{L}(\mathcal{H}_A \otimes \mathcal{H}_B)$ has rank $d + 1$).*
2. *We have $(Q_0 \otimes I_E) V = V P_0$ and $(Q_1 \otimes I_E) V = V P_1$. On the four blocks of $\mathcal{H}_A = \mathcal{H}_0 \oplus \mathcal{H}_1$, for every $X \in \mathcal{L}(\mathcal{H}_0)$ (embedded in $\mathcal{L}(\mathcal{H}_A)$ as $P_0 X P_0$) and every $j \in \{0, \dots, d-1\}$:*
   $$\Phi(X) = (1 - \delta)(\operatorname{Tr} X)\, |e_B\rangle\langle e_B| + \delta\, J X J^\dagger, \qquad \Phi^c(X) = (1 - \delta)\, J_E X J_E^\dagger + \delta(\operatorname{Tr} X)\, |e\rangle\langle e|_E, \tag{5}$$
   $$\Phi(|{*}\rangle\langle{*}|) = \sigma_{B_1}, \qquad \Phi^c(|{*}\rangle\langle{*}|) = \sigma_*,$$
   $$\Phi(|j\rangle\langle{*}|) = \sqrt{(1 - \delta) r_j}\, |e_B\rangle\langle c_j| + \sqrt{\delta r_e}\, |b_j\rangle\langle c_e|, \qquad \Phi^c(|j\rangle\langle{*}|) = 0,$$
   *with $\Phi(|{*}\rangle\langle j|) = \Phi(|j\rangle\langle{*}|)^\dagger$ and $\Phi^c(|{*}\rangle\langle j|) = 0$. Moreover, $\Phi$ is injective on $\mathcal{L}(\mathcal{H}_A)$, and hence $\Phi^{\otimes n}$ is injective on $\mathcal{L}(\mathcal{H}_A^{\otimes n})$ for every $n \ge 1$.*
3. *For every integer $k \ge 0$ and every $X \in \mathcal{L}(\mathcal{H}_0^{\otimes k})$, setting $q_T := \delta^{|T|}(1 - \delta)^{k - |T|}$ for $T \subseteq [k]$,*
   $$\Phi^{\otimes k}(X) = \sum_{T \subseteq [k]} q_T\, \mathcal{M}_T^B(X), \qquad (\Phi^c)^{\otimes k}(X) = \sum_{T \subseteq [k]} q_T\, \mathcal{M}_T^E(X), \tag{6}$$
   *where, under the canonical factor-ordering unitary placing coordinates in $T$ before those in $T^c := [k] \setminus T$,*
   $$\mathcal{M}_T^B(X) \cong \bigl(J^{\otimes |T|} \operatorname{Tr}_{T^c}(X) (J^\dagger)^{\otimes |T|}\bigr) \otimes |e_B\rangle\langle e_B|^{\otimes (k - |T|)},$$
   $$\mathcal{M}_T^E(X) \cong |e\rangle\langle e|_E^{\otimes |T|} \otimes \bigl(J_E^{\otimes (k - |T|)} \operatorname{Tr}_T(X) (J_E^\dagger)^{\otimes (k - |T|)}\bigr).$$
   *The subspaces $\mathcal{B}_{0, T} := \bigotimes_{i=1}^k \mathcal{W}_{T, i}$ (with $\mathcal{W}_{T, i} = \operatorname{Im} J$ if $i \in T$ and $\mathbb{C}|e_B\rangle$ if $i \notin T$) are pairwise orthogonal with $\bigoplus_{T \subseteq [k]} \mathcal{B}_{0, T} = \mathcal{B}_0^{\otimes k}$, and $\mathcal{M}_T^B(X)$ maps $\mathcal{B}_{0, T}$ into itself and vanishes on $\mathcal{B}_{0, T}^\perp$. Likewise, the subspaces $\mathcal{E}_T := \bigotimes_{i=1}^k \mathcal{V}_{T, i}$ (with $\mathcal{V}_{T, i} = \mathbb{C}|e\rangle_E$ if $i \in T$ and $\operatorname{Im} J_E$ if $i \notin T$) are pairwise orthogonal with $\bigoplus_{T \subseteq [k]} \mathcal{E}_T = \mathcal{H}_E^{\otimes k}$, and $\mathcal{M}_T^E(X)$ maps $\mathcal{E}_T$ into itself and vanishes on $\mathcal{E}_T^\perp$.*

*Proof.*
1. From (1)–(2) and orthonormality of the bases of $\mathcal{H}_B$ and $\mathcal{H}_E$, for $j, \ell \in \{0, \dots, d-1\}$ we have $\langle j | V^\dagger V | \ell \rangle = (1 - \delta)\delta_{j\ell} + \delta \delta_{j\ell} = \delta_{j\ell}$, $\langle {*} | V^\dagger V | {*} \rangle = \sum_{j=0}^{d-1} r_j + r_e = 1$, and $\langle j | V^\dagger V | {*} \rangle = 0$ because $V|j\rangle \in \mathcal{B}_0 \otimes \mathcal{H}_E$ while $V|{*}\rangle \in \mathcal{B}_1 \otimes \mathcal{H}_E$ and $\mathcal{B}_0 \perp \mathcal{B}_1$. Thus $V^\dagger V = I_{\mathcal{H}_A}$, so $\Phi(X) = \sum_\alpha K_\alpha X K_\alpha^\dagger$ is completely positive and trace-preserving (as $\sum_\alpha K_\alpha^\dagger K_\alpha = V^\dagger V = I_{\mathcal{H}_A}$), and similarly $\Phi^c$ is CPTP with Kraus operators $(\langle b|_B \otimes I_E) V$. The formulas for $K_j$ and $K_e$ follow directly from applying $I_B \otimes \langle \alpha|_E$ to (1)–(2). Direct computation gives $\operatorname{Tr}(K_j^\dagger K_\ell) = (1 - \delta + r_j)\delta_{j\ell}$, $\operatorname{Tr}(K_j^\dagger K_e) = 0$, and $\operatorname{Tr}(K_e^\dagger K_e) = d\delta + r_e$, all diagonal entries being strictly positive. Setting $|k_\alpha\rangle := \sum_a |a\rangle \otimes K_\alpha |a\rangle$ (summed over the orthonormal basis of $\mathcal{H}_A$), we have $J_\Phi = \sum_\alpha |k_\alpha\rangle\langle k_\alpha|$ and $\langle k_\alpha | k_\beta \rangle = \operatorname{Tr}(K_\alpha^\dagger K_\beta)$, so the $d + 1$ vectors $|k_\alpha\rangle$ are nonzero and pairwise orthogonal, yielding $\operatorname{rank}(J_\Phi) = d + 1$. Since any Kraus representation $\Phi(X) = \sum_{m=1}^s M_m X M_m^\dagger$ similarly expresses $J_\Phi$ as a sum of $s$ operators of rank at most $1$, we have $s \ge d + 1$, so $\Phi$ has Kraus rank $d + 1$.

2. The relations $(Q_0 \otimes I_E) V = V P_0$ and $(Q_1 \otimes I_E) V = V P_1$ hold because $V(\mathcal{H}_0) \subseteq \mathcal{B}_0 \otimes \mathcal{H}_E$ and $V(\mathcal{H}_1) \subseteq \mathcal{B}_1 \otimes \mathcal{H}_E$. For $j, \ell \in \{0, \dots, d-1\}$, since $|e\rangle_E \perp |j\rangle_E$ and $|e_B\rangle \perp |b_j\rangle$,
   $$\Phi(|j\rangle\langle \ell|) = \sum_\alpha K_\alpha |j\rangle\langle \ell| K_\alpha^\dagger = (1 - \delta)\delta_{j\ell}\, |e_B\rangle\langle e_B| + \delta\, |b_j\rangle\langle b_\ell|,$$
   $$\Phi^c(|j\rangle\langle \ell|) = \operatorname{Tr}_B(V |j\rangle\langle \ell| V^\dagger) = (1 - \delta)\, |j\rangle\langle \ell|_E + \delta \delta_{j\ell}\, |e\rangle\langle e|_E;$$
   linearity gives (5). The formulas for $\Phi(|{*}\rangle\langle{*}|)$, $\Phi^c(|{*}\rangle\langle{*}|)$, and $\Phi(|j\rangle\langle{*}|)$ follow directly from (1)–(2), and $\Phi^c(|j\rangle\langle{*}|) = 0$ because $\mathcal{B}_0 \perp \mathcal{B}_1$. Hermiticity preservation gives the $|{*}\rangle\langle j|$ formulas. For injectivity, let $Y \in \mathcal{L}(\mathcal{H}_A)$ satisfy $\Phi(Y) = 0$. Reading off the matrix entries of $\Phi(Y)$ gives:
   - $\langle b_j | \Phi(Y) | b_\ell \rangle = \delta \langle j | Y | \ell \rangle$ for $0 \le j, \ell \le d-1$,
   - $\langle c_0 | \Phi(Y) | c_0 \rangle = r_0 \langle {*} | Y | {*} \rangle$,
   - $\langle b_j | \Phi(Y) | c_e \rangle = \sqrt{\delta r_e}\, \langle j | Y | {*} \rangle$ and $\langle c_e | \Phi(Y) | b_j \rangle = \sqrt{\delta r_e}\, \langle {*} | Y | j \rangle$ for $0 \le j \le d-1$.
   Since $\delta, r_0, r_e > 0$, every matrix entry of $Y$ vanishes, so $\Phi$ is injective. The tensor product of injective linear maps is injective (if $L \circ \Phi = \operatorname{id}$, then $L^{\otimes n} \circ \Phi^{\otimes n} = \operatorname{id}$), so $\Phi^{\otimes n}$ is injective.

3. For $k = 0$, both sides of (6) equal $X \in \mathbb{C}$ (with $T = \emptyset$, $q_\emptyset = 1$). For $k \ge 1$, write $\Phi|_{\mathcal{L}(\mathcal{H}_0)} = (1 - \delta)\mathcal{F}_0 + \delta \mathcal{F}_1$ with $\mathcal{F}_0(Y) = (\operatorname{Tr} Y)|e_B\rangle\langle e_B|$ and $\mathcal{F}_1(Y) = J Y J^\dagger$, and $\Phi^c|_{\mathcal{L}(\mathcal{H}_0)} = (1 - \delta)\mathcal{G}_0 + \delta \mathcal{G}_1$ with $\mathcal{G}_0(Y) = J_E Y J_E^\dagger$ and $\mathcal{G}_1(Y) = (\operatorname{Tr} Y)|e\rangle\langle e|_E$. Expanding $(\,(1-\delta)\mathcal{F}_0 + \delta \mathcal{F}_1\,)^{\otimes k}$ and $(\,(1-\delta)\mathcal{G}_0 + \delta \mathcal{G}_1\,)^{\otimes k}$ over all subsets $T \subseteq [k]$ indexing the factors where the $\delta$-branch is chosen yields (6) on elementary tensors $X = Y_1 \otimes \dots \otimes Y_k$, and hence on all $X \in \mathcal{L}(\mathcal{H}_0^{\otimes k})$ by linearity. The orthogonal direct-sum decompositions follow from $\mathcal{B}_0 = \mathbb{C}|e_B\rangle \oplus \operatorname{Im} J$ and $\mathcal{H}_E = \operatorname{Im} J_E \oplus \mathbb{C}|e\rangle_E$. $\square$

For each $n \ge 1$ and $s = (s_1, \dots, s_n) \in \{0, 1\}^n$, set
$$S_0(s) := \{i \in [n] : s_i = 0\}, \qquad S_1(s) := \{i \in [n] : s_i = 1\}, \qquad k(s) := |S_0(s)|,$$
and let $\mathcal{B}_s := \bigotimes_{i=1}^n \mathcal{B}_{s_i} \subseteq \mathcal{H}_B^{\otimes n}$ with orthogonal projector $Q_s := \bigotimes_{i=1}^n Q_{s_i}$. Then $\mathcal{H}_A^{\otimes n} = \bigoplus_{s \in \{0,1\}^n} \mathcal{H}_s$ and $\mathcal{H}_B^{\otimes n} = \bigoplus_{s \in \{0,1\}^n} \mathcal{B}_s$. Note that $\mathcal{H}_s$ is canonically identified (by reordering the $n$ tensor factors so that $S_0(s)$ precedes $S_1(s)$ in increasing order) with $\mathcal{H}_0^{\otimes k(s)} \otimes (\mathbb{C}|{*}\rangle)^{\otimes (n - k(s))} \cong \mathcal{H}_0^{\otimes k(s)}$; we denote the corresponding factor-permutation unitaries on $\mathcal{H}_A^{\otimes n}$, $\mathcal{H}_B^{\otimes n}$, and $\mathcal{H}_E^{\otimes n}$ by $\Pi_s^A, \Pi_s^B, \Pi_s^E$, which satisfy
$$\Pi_s^B \Phi^{\otimes n}(X) (\Pi_s^B)^\dagger = \Phi^{\otimes n}\bigl(\Pi_s^A X (\Pi_s^A)^\dagger\bigr), \qquad \Pi_s^E (\Phi^c)^{\otimes n}(X) (\Pi_s^E)^\dagger = (\Phi^c)^{\otimes n}\bigl(\Pi_s^A X (\Pi_s^A)^\dagger\bigr).$$
In particular, for any sector-diagonal $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$, setting $p_s := \operatorname{Tr}(P_s \rho)$, we may write
$$\Pi_s^A (P_s \rho P_s) (\Pi_s^A)^\dagger = \tau_s \otimes |{*}\rangle\langle{*}|^{\otimes (n - k(s))}$$
for a unique $\tau_s \succeq 0$ in $\mathcal{L}(\mathcal{H}_0^{\otimes k(s)})$ with $\operatorname{Tr}\tau_s = p_s$; whenever $p_s > 0$, we set $\rho_s := \tau_s / p_s \in \mathcal{D}(\mathcal{H}_0^{\otimes k(s)})$.

---

## 4. Sector-Diagonality and Strict Positivity of Every Global Maximizer

**Lemma 3.** *Let $d \ge 2$, $\delta, r \in (0, 1)$, and $n \ge 1$, and write $\Phi := \Phi_{d, \delta, r}$. Let $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ be any global maximizer of $I_c(\Phi^{\otimes n}, \cdot)$, and set $\rho_B := \Phi^{\otimes n}(\rho)$ and $\rho_E := (\Phi^c)^{\otimes n}(\rho)$. Then:*
1. *$\rho$ is sector-diagonal: $\rho = \sum_{s \in \{0,1\}^n} P_s \rho P_s$.*
2. *$p_{1^n} > 0$ (where $1^n := (1, \dots, 1)$), and $\rho_E \succ 0$ on $\mathcal{H}_E^{\otimes n}$.*
3. *$\rho \succ 0$ on $\mathcal{H}_A^{\otimes n}$ (so $p_s > 0$ and $\rho_s \succ 0$ on $\mathcal{H}_0^{\otimes k(s)}$ for every $s \in \{0, 1\}^n$), and $\rho_B \succ 0$ on $\mathcal{H}_B^{\otimes n}$.*

*Proof.*
1. Set $\widetilde{\rho} := \sum_{s \in \{0,1\}^n} P_s \rho P_s \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$. Under the canonical identification $(\mathcal{H}_B \otimes \mathcal{H}_E)^{\otimes n} \cong \mathcal{H}_B^{\otimes n} \otimes \mathcal{H}_E^{\otimes n}$, Lemma 2(2) implies $(Q_s \otimes I_{E^n}) V^{\otimes n} = V^{\otimes n} P_s$ for every $s \in \{0, 1\}^n$. Hence, for all $s, s' \in \{0, 1\}^n$,
   $$Q_s \Phi^{\otimes n}(\rho) Q_{s'} = \operatorname{Tr}_{E^n}\bigl((Q_s \otimes I_{E^n}) V^{\otimes n} \rho (V^{\otimes n})^\dagger (Q_{s'} \otimes I_{E^n})\bigr) = \Phi^{\otimes n}(P_s \rho P_{s'}),$$
   so $\Phi^{\otimes n}(\widetilde{\rho}) = \sum_s Q_s \rho_B Q_s$. Moreover, since $\sum_s Q_s = I_{B^n}$ and $Q_s^2 = Q_s$, cyclicity of the partial trace over $\mathcal{H}_B^{\otimes n}$ gives
   $$\begin{aligned}
   (\Phi^c)^{\otimes n}(\rho)
   &= \sum_{s \in \{0,1\}^n} \operatorname{Tr}_{B^n}\bigl((Q_s \otimes I_{E^n}) V^{\otimes n} \rho (V^{\otimes n})^\dagger (Q_s \otimes I_{E^n})\bigr) \\
   &= \sum_{s \in \{0,1\}^n} \operatorname{Tr}_{B^n}\bigl(V^{\otimes n} P_s \rho P_s (V^{\otimes n})^\dagger\bigr) = (\Phi^c)^{\otimes n}(\widetilde{\rho}).
   \end{aligned}$$
   By Lemma 1(d), $S(\Phi^{\otimes n}(\widetilde{\rho})) \ge S(\rho_B)$, and therefore $I_c(\Phi^{\otimes n}, \widetilde{\rho}) \ge I_c(\Phi^{\otimes n}, \rho)$. Since $\rho$ is a global maximizer, equality holds, so $S(\Phi^{\otimes n}(\widetilde{\rho})) = S(\rho_B)$. By the equality case of Lemma 1(d), $\Phi^{\otimes n}(\widetilde{\rho}) = \rho_B = \Phi^{\otimes n}(\rho)$. Injectivity of $\Phi^{\otimes n}$ (Lemma 2(2)) gives $\rho = \widetilde{\rho}$.

2. Suppose for contradiction that $p_{1^n} = 0$. Set $|\psi_*\rangle := |{*}\rangle^{\otimes n}$, and for $t \in (0, \frac{1}{2})$ consider $\rho(t) := (1 - t)\rho + t |\psi_*\rangle\langle\psi_*| \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$. By part 1, $\rho_B = \sum_{s \ne 1^n} \Phi^{\otimes n}(P_s \rho P_s)$ is supported on $\mathcal{B}_{1^n}^\perp$, whereas $\Phi^{\otimes n}(|\psi_*\rangle\langle\psi_*|) = \sigma_{B_1}^{\otimes n}$ is supported on $\mathcal{B}_{1^n}$. Thus $\rho_B \sigma_{B_1}^{\otimes n} = 0$, and Lemma 1(a) gives
   $$S\bigl(\Phi^{\otimes n}(\rho(t))\bigr) = h_2(t) + (1 - t) S(\rho_B) + t S(\sigma_{B_1}^{\otimes n}) \ge (1 - t) S(\rho_B) + t \log_2(1/t),$$
   since $\eta(1 - t) > 0$ and $S(\sigma_{B_1}^{\otimes n}) \ge 0$.

   On the environment, $\rho_E(t) := (\Phi^c)^{\otimes n}(\rho(t)) = (1 - t)\rho_E + t \omega_E$, where $\omega_E := \sigma_*^{\otimes n} \succeq \alpha_E I_{E^n}$ with $\alpha_E := \min(1 - r, r/d)^n \in (0, 1)$. Let $\Pi_E$ be the orthogonal projector onto $\operatorname{supp}(\rho_E)$, let $\Pi_E^\perp := I_{E^n} - \Pi_E$, and let $\nu_0 \in (0, 1]$ be the smallest positive eigenvalue of $\rho_E$. Since $\operatorname{Tr}\rho_E = 1$, we have $\operatorname{rank}(\Pi_E) \ge 1$, so $\operatorname{Tr}(\Pi_E \omega_E) \ge \alpha_E \operatorname{Tr}(\Pi_E) \ge \alpha_E$, and hence
   $$\beta := \operatorname{Tr}(\Pi_E^\perp \omega_E) = 1 - \operatorname{Tr}(\Pi_E \omega_E) \in [0, 1 - \alpha_E].$$
   Notice that $-\log_2 \rho_E \preceq \log_2(1/\nu_0)\, \Pi_E$ on $\mathcal{H}_E^{\otimes n}$, with $\log_2(1/\nu_0) \ge 0$. We claim that
   $$S(\rho_E(t)) \le (1 - t) S(\rho_E) + \beta t \log_2(1/t) + t\bigl(\log_2(1/\nu_0) + n \log_2(d + 1) + 3\bigr). \tag{7}$$
   If $\beta = 0$, then $\Pi_E^\perp \omega_E \Pi_E^\perp = 0$, so $\operatorname{supp}(\omega_E) \subseteq \operatorname{supp}(\rho_E)$ and $\operatorname{supp}(\rho_E(t)) \subseteq \operatorname{supp}(\rho_E)$; Lemma 1(c) gives $S(\rho_E(t)) \le -\operatorname{Tr}(\rho_E(t) \log_2 \rho_E) = (1 - t) S(\rho_E) - t \operatorname{Tr}(\omega_E \log_2 \rho_E) \le (1 - t) S(\rho_E) + t \log_2(1/\nu_0)$, proving (7). If $\beta > 0$, then $1 - t\beta > \frac{1}{2} > 0$; define $\sigma_1 := (1 - t\beta)^{-1} \Pi_E \rho_E(t) \Pi_E \in \mathcal{D}(\mathcal{H}_E^{\otimes n})$ and $\sigma_2 := \beta^{-1} \Pi_E^\perp \omega_E \Pi_E^\perp \in \mathcal{D}(\mathcal{H}_E^{\otimes n})$. Since $\Pi_E^\perp \rho_E \Pi_E^\perp = 0$, pinching $\rho_E(t)$ with $\{\Pi_E, \Pi_E^\perp\}$ gives $(1 - t\beta)\sigma_1 + t\beta \sigma_2$, so Lemma 1(d) and (a) yield
   $$S(\rho_E(t)) \le h_2(t\beta) + (1 - t\beta) S(\sigma_1) + t\beta S(\sigma_2).$$
   Because $\operatorname{supp}(\sigma_1) \subseteq \operatorname{supp}(\rho_E)$, Lemma 1(c) gives
   $$(1 - t\beta) S(\sigma_1) \le -\operatorname{Tr}\bigl(\Pi_E \rho_E(t) \Pi_E \log_2 \rho_E\bigr) = (1 - t) S(\rho_E) - t \operatorname{Tr}(\Pi_E \omega_E \Pi_E \log_2 \rho_E) \le (1 - t) S(\rho_E) + t \log_2(1/\nu_0),$$
   as $\operatorname{Tr}(\Pi_E \omega_E \Pi_E) = 1 - \beta \le 1$. By Lemma 1(e), $S(\sigma_2) \le \log_2 \dim \mathcal{H}_E^{\otimes n} = n \log_2(d + 1)$, and $\eta(\beta) \le h_2(\beta) \le \log_2 2 = 1$. By Lemma 1(f)(3), $\eta(1 - t\beta) \le 2t\beta \le 2t$, so $h_2(t\beta) = \beta t \log_2(1/t) + t\eta(\beta) + \eta(1 - t\beta) \le \beta t \log_2(1/t) + 3t$. Combining these gives (7).

   Subtracting (7) from the lower bound on $S(\Phi^{\otimes n}(\rho(t)))$ and using $1 - \beta \ge \alpha_E$ (and $\log_2(1/t) > 0$), we obtain
   $$I_c\bigl(\Phi^{\otimes n}, \rho(t)\bigr) - I_c(\Phi^{\otimes n}, \rho) \ge \alpha_E t \log_2(1/t) - C t,$$
   where $C := I_c(\Phi^{\otimes n}, \rho) + \log_2(1/\nu_0) + n \log_2(d + 1) + 3 \ge 3$ (since $I_c(\Phi^{\otimes n}, \rho) = n q_n(\Phi) \ge 0$ by Lemma 1(g)). Choosing $t := 2^{-(C/\alpha_E + 1)} \in (0, \frac{1}{2})$ gives $I_c(\Phi^{\otimes n}, \rho(t)) - I_c(\Phi^{\otimes n}, \rho) \ge \alpha_E t > 0$, contradicting the optimality of $\rho$. Therefore $p_{1^n} > 0$. Since $\rho \succeq P_{1^n} \rho P_{1^n} = p_{1^n} |\psi_*\rangle\langle\psi_*|$ (by part 1) and $(\Phi^c)^{\otimes n}$ is positive, $\rho_E \succeq p_{1^n} \sigma_*^{\otimes n} \succeq p_{1^n} \alpha_E I_{E^n} \succ 0$.

3. Suppose for contradiction that $\rho$ is not strictly positive definite on $\mathcal{H}_A^{\otimes n}$. Because $\rho = \sum_s P_s \rho P_s$ is block-diagonal with respect to $\mathcal{H}_A^{\otimes n} = \bigoplus_s \mathcal{H}_s$, there exist $s \in \{0, 1\}^n$ and a unit vector $|\psi\rangle \in \mathcal{H}_s$ such that $\rho |\psi\rangle = 0$. Since $p_{1^n} > 0$, we have $s \ne 1^n$, so $k := k(s) \ge 1$. Write $\Pi_s^A |\psi\rangle = |\phi\rangle \otimes |{*}\rangle^{\otimes (n-k)}$ with $|\phi\rangle \in \mathcal{H}_0^{\otimes k}$ and $\||\phi\rangle\| = 1$; then $\tau_s |\phi\rangle = 0$.

   Let $\Pi$ be the orthogonal projector onto the subspace $(\Pi_s^B)^\dagger \bigl(\mathcal{B}_{0, [k]} \otimes \mathcal{B}_1^{\otimes (n-k)}\bigr) \subseteq \mathcal{B}_s$, where $\mathcal{B}_{0, [k]} = (\operatorname{Im} J)^{\otimes k}$ is the $T = [k]$ (all-unerased) summand of Lemma 2(3). By part 1 and Lemma 2(3), both $\rho_B$ and $\omega_B := \Phi^{\otimes n}(|\psi\rangle\langle\psi|)$ commute with $\Pi$ (they are block-diagonal with respect to $\{\Pi, I_{B^n} - \Pi\}$). Put $A_1 := \Pi \rho_B \Pi$, $A_2 := (I_{B^n} - \Pi)\rho_B(I_{B^n} - \Pi)$, $B_1 := \Pi \omega_B \Pi$, and $B_2 := (I_{B^n} - \Pi)\omega_B(I_{B^n} - \Pi)$. By Lemma 2(2)–(3),
   $$\Pi_s^B A_1 (\Pi_s^B)^\dagger = \delta^k \bigl(J^{\otimes k} \tau_s (J^\dagger)^{\otimes k}\bigr) \otimes \sigma_{B_1}^{\otimes (n-k)}, \qquad \Pi_s^B B_1 (\Pi_s^B)^\dagger = \delta^k \bigl(J^{\otimes k} |\phi\rangle\langle\phi| (J^\dagger)^{\otimes k}\bigr) \otimes \sigma_{B_1}^{\otimes (n-k)}.$$
   Since $(J^\dagger)^{\otimes k} J^{\otimes k} = I_{\mathcal{H}_0^{\otimes k}}$ and $\tau_s |\phi\rangle = 0$, we have $A_1 B_1 = 0$. Also $\operatorname{Tr}(B_1) = \delta^k$, and $0 \preceq B_1, B_2 \preceq \omega_B \preceq I_{B^n}$, so $\widetilde{S}(B_1), \widetilde{S}(B_2) \ge 0$.

   For $t \in (0, \frac{1}{2})$, set $\rho(t) := (1 - t)\rho + t |\psi\rangle\langle\psi| \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$. The three positive semidefinite operators $(1 - t)A_1$, $t B_1$, and $(1 - t)A_2 + t B_2$ have pairwise zero products and sum to $\Phi^{\otimes n}(\rho(t))$. By Lemma 1(a) and (b),
   $$\begin{aligned}
   S\bigl(\Phi^{\otimes n}(\rho(t))\bigr)
   &= \widetilde{S}\bigl((1 - t)A_1\bigr) + \widetilde{S}(t B_1) + \widetilde{S}\bigl((1 - t)A_2 + t B_2\bigr) \\
   &\ge (1 - t)\widetilde{S}(A_1) + t \widetilde{S}(B_1) + \delta^k t \log_2(1/t) + (1 - t)\widetilde{S}(A_2) + t \widetilde{S}(B_2) \\
   &\ge (1 - t) S(\rho_B) + \delta^k t \log_2(1/t),
   \end{aligned}$$
   using $\eta(1 - t)\operatorname{Tr}(A_1) \ge 0$ and $\widetilde{S}(A_1) + \widetilde{S}(A_2) = S(\rho_B)$. On the environment, let $\nu_{\min} := \lambda_{\min}(\rho_E) > 0$ (by part 2); since $\dim \mathcal{H}_E^{\otimes n} = (d + 1)^n \ge 3$, we have $\nu_{\min} \le \frac{1}{3} < 1$. By Lemma 1(c),
   $$S\bigl((\Phi^c)^{\otimes n}(\rho(t))\bigr) \le -\operatorname{Tr}\bigl((\Phi^c)^{\otimes n}(\rho(t)) \log_2 \rho_E\bigr) \le (1 - t) S(\rho_E) + t \log_2(1/\nu_{\min}).$$
   Setting $C' := I_c(\Phi^{\otimes n}, \rho) + \log_2(1/\nu_{\min}) > 1$, we obtain $I_c(\Phi^{\otimes n}, \rho(t)) - I_c(\Phi^{\otimes n}, \rho) \ge \delta^k t \log_2(1/t) - C' t$. Choosing $t := 2^{-(\delta^{-k} C' + 1)} \in (0, \frac{1}{2})$ yields $I_c(\Phi^{\otimes n}, \rho(t)) - I_c(\Phi^{\otimes n}, \rho) \ge \delta^k t > 0$, contradicting optimality. Hence $\rho \succ 0$ on $\mathcal{H}_A^{\otimes n}$, so $p_s > 0$ and $\rho_s \succ 0$ on $\mathcal{H}_0^{\otimes k(s)}$ for every $s \in \{0, 1\}^n$.

   Finally, for every $s \in \{0, 1\}^n$ (with $k = k(s)$) and every $T \subseteq [k]$, $\rho_s \succeq \lambda_{\min}(\rho_s) I$ implies $\rho_{s, T} := \operatorname{Tr}_{T^c}(\rho_s) \succeq d^{k - |T|} \lambda_{\min}(\rho_s) I \succ 0$ on $\mathcal{H}_0^{\otimes |T|}$. Since $p_s > 0$, $q_T = \delta^{|T|}(1 - \delta)^{k - |T|} > 0$, and $\sigma_{B_1} \succ 0$ on $\mathcal{B}_1$, Lemma 2(3) shows that $\rho_B$ is block-diagonal with respect to, and restricts to a strictly positive definite operator on, each orthogonal summand $(\Pi_s^B)^\dagger(\mathcal{B}_{0, T} \otimes \mathcal{B}_1^{\otimes (n-k)})$. Because these summands form an orthogonal direct sum equal to $\mathcal{H}_B^{\otimes n}$, we conclude that $\rho_B \succ 0$. $\square$

---

## 5. Capacity Bounds and Existence of a Good Sector

**Lemma 4.** *Let $d \ge 2$ and $\delta, r \in (0, 1)$, and write $\Phi := \Phi_{d, \delta, r}$.*
1. *For $\rho_1 := \frac{1}{2}|0\rangle\langle 0| + \frac{1}{2}|{*}\rangle\langle{*}| \in \mathcal{D}(\mathcal{H}_A)$, we have $q_1(\Phi) \ge I_c(\Phi, \rho_1) \ge 1 - \max(\delta, r)$.*
2. *For every integer $n \ge 1$ and every sector-diagonal $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ with sector weights $p = (p_s)_{s \in \{0,1\}^n}$ and conditional states $\rho_s \in \mathcal{D}(\mathcal{H}_0^{\otimes k(s)})$ (for $p_s > 0$),*
   $$I_c(\Phi^{\otimes n}, \rho) \le H(p) + 2\delta n \log_2 d - \sum_{s : p_s > 0} p_s S(\rho_s). \tag{8}$$
   *In particular, $q_n(\Phi) \le 1 + 2\delta \log_2 d$ for all $n \ge 1$, and $Q(\Phi) \le 1 + 2\delta \log_2 d$.*
3. *Assume additionally that (3) holds. Then for every integer $n \ge 1$ and every global maximizer $\rho$ of $I_c(\Phi^{\otimes n}, \cdot)$, there exists a sector $s \in \{0, 1\}^n$ such that*
   $$k(s) \ge \frac{9}{20} n, \qquad p_s > \frac{1}{20}\, 2^{-n}, \qquad \lambda_{\max}(\rho_s) \ge 2^{-n/100}.$$

*Proof.*
1. Index the basis of $\mathcal{H}_E$ by $\alpha \in \{0, \dots, d-1, e\}$, and define the probability vectors $u, v$ by $u_0 := 1 - \delta$, $u_1 = \dots = u_{d-1} := 0$, $u_e := \delta$, and $v_\alpha := r_\alpha$. By Lemma 2(2), $\Phi(|0\rangle\langle 0|) = (1 - \delta)|e_B\rangle\langle e_B| + \delta |b_0\rangle\langle b_0|$ (supported on $\mathcal{B}_0$, entropy $H(u)$) and $\Phi(|{*}\rangle\langle{*}|) = \sigma_{B_1}$ (supported on $\mathcal{B}_1$, entropy $H(v)$). By Lemma 1(a), $S(\Phi(\rho_1)) = 1 + \frac{1}{2} H(u) + \frac{1}{2} H(v)$. Meanwhile, $\Phi^c(\rho_1) = \sum_\alpha \frac{u_\alpha + v_\alpha}{2} |\alpha\rangle\langle \alpha|_E$, so $S(\Phi^c(\rho_1)) = \sum_\alpha \eta(\frac{u_\alpha + v_\alpha}{2})$. Applying Lemma 1(f)(2) term by term and using $|a - b| = a + b - 2\min(a, b)$,
   $$\begin{aligned}
   1 - I_c(\Phi, \rho_1)
   &= \sum_\alpha \left[\eta\!\left(\frac{u_\alpha + v_\alpha}{2}\right) - \frac{\eta(u_\alpha) + \eta(v_\alpha)}{2}\right] \\
   &\le \frac{1}{2} \sum_\alpha |u_\alpha - v_\alpha|
   = 1 - \sum_\alpha \min(u_\alpha, v_\alpha)
   \le 1 - \min(u_0, v_0) = \max(\delta, r).
   \end{aligned}$$
   Thus $q_1(\Phi) \ge I_c(\Phi, \rho_1) \ge 1 - \max(\delta, r)$.

2. For each $s \in \{0, 1\}^n$ with $p_s > 0$, put $\widehat{\rho}_s := p_s^{-1} P_s \rho P_s \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ and $k := k(s)$. The states $\Phi^{\otimes n}(\widehat{\rho}_s)$ lie on the pairwise orthogonal subspaces $\mathcal{B}_s$, so Lemma 1(a) gives $S(\Phi^{\otimes n}(\rho)) = H(p) + \sum_{s : p_s > 0} p_s S(\Phi^{\otimes n}(\widehat{\rho}_s))$. By Lemma 1(b), $S((\Phi^c)^{\otimes n}(\rho)) \ge \sum_{s : p_s > 0} p_s S((\Phi^c)^{\otimes n}(\widehat{\rho}_s))$. Hence
   $$I_c(\Phi^{\otimes n}, \rho) \le H(p) + \sum_{s : p_s > 0} p_s I_c(\Phi^{\otimes n}, \widehat{\rho}_s).$$
   Fix $s$ with $p_s > 0$ and $k = k(s)$. By unitary invariance of $S$ under $\Pi_s^B, \Pi_s^E$, Lemma 1(a), and $S(\sigma_{B_1}) = S(\sigma_*)$,
   $$I_c(\Phi^{\otimes n}, \widehat{\rho}_s) = \bigl[S(\Phi^{\otimes k}(\rho_s)) + (n - k) S(\sigma_{B_1})\bigr] - \bigl[S((\Phi^c)^{\otimes k}(\rho_s)) + (n - k) S(\sigma_*)\bigr] = S(\Phi^{\otimes k}(\rho_s)) - S((\Phi^c)^{\otimes k}(\rho_s)).$$
   By Lemma 2(3) and Lemma 1(a), writing $q = (q_T)_{T \subseteq [k]}$, $\rho_{s, T} := \operatorname{Tr}_{T^c}(\rho_s)$, and $\rho_{s, T^c} := \operatorname{Tr}_T(\rho_s)$, we have
   $$S(\Phi^{\otimes k}(\rho_s)) = H(q) + \sum_{T \subseteq [k]} q_T S(\rho_{s, T}), \qquad S((\Phi^c)^{\otimes k}(\rho_s)) = H(q) + \sum_{T \subseteq [k]} q_T S(\rho_{s, T^c}).$$
   For every $T \subseteq [k]$, Lemma 1(e) gives $S(\rho_{s, T}) \le \log_2(d^{|T|}) = |T| \log_2 d$ and $S(\rho_s) \le S(\rho_{s, T}) + S(\rho_{s, T^c})$, whence $S(\rho_{s, T}) - S(\rho_{s, T^c}) \le 2 S(\rho_{s, T}) - S(\rho_s) \le 2 |T| \log_2 d - S(\rho_s)$. (For $k = 0$, $T = \emptyset$ and both sides are $0$.) Since $\sum_{T \subseteq [k]} q_T = 1$ and $\sum_{T \subseteq [k]} q_T |T| = \sum_{i=1}^k \delta = \delta k \le \delta n$, we obtain
   $$I_c(\Phi^{\otimes n}, \widehat{\rho}_s) \le 2\delta k \log_2 d - S(\rho_s) \le 2\delta n \log_2 d - S(\rho_s).$$
   Averaging against $p_s$ gives (8). Since $H(p) \le \log_2(2^n) = n$ and $S(\rho_s) \ge 0$, and every global maximizer is sector-diagonal by Lemma 3(1), we get $q_n(\Phi) \le 1 + 2\delta \log_2 d$ for all $n \ge 1$, hence $Q(\Phi) \le 1 + 2\delta \log_2 d$.

3. By Lemma 3, $\rho$ is sector-diagonal and $p_s > 0$ for all $s \in \{0, 1\}^n$. Combining Lemma 1(g), part 1, (8), and (3),
   $$H(p) - \sum_{s \in \{0,1\}^n} p_s S(\rho_s) \ge I_c(\Phi^{\otimes n}, \rho) - 2\delta n \log_2 d \ge n\bigl(1 - \max(\delta, r) - 2\delta \log_2 d\bigr) \ge \left(1 - \frac{1}{10000}\right) n.$$
   Because $S(\rho_s) \ge 0$ and $H(p) \le n$, this implies both
   $$H(p) \ge \left(1 - \frac{1}{10000}\right) n \qquad \text{and} \qquad \sum_{s \in \{0,1\}^n} p_s S(\rho_s) \le \frac{n}{10000}.$$
   For each $i \in [n]$, set $\pi_i := \sum_{s : s_i = 0} p_s \in [0, 1]$, and put $\bar{\pi} := \frac{1}{n} \sum_{i=1}^n \pi_i = \frac{1}{n} \sum_s p_s k(s)$. Applying Lemma 1(e) repeatedly to the diagonal density matrix $\sum_s p_s |s\rangle\langle s| \in \mathcal{D}((\mathbb{C}^2)^{\otimes n})$ (whose $i$-th marginal is $\pi_i |0\rangle\langle 0| + (1 - \pi_i)|1\rangle\langle 1|$) and then Jensen's inequality to the concave function $h_2$, we obtain
   $$\left(1 - \frac{1}{10000}\right) n \le H(p) \le \sum_{i=1}^n h_2(\pi_i) \le n h_2(\bar{\pi}).$$
   By Lemma 1(f)(1), $2(\bar{\pi} - \frac{1}{2})^2 \le 1 - h_2(\bar{\pi}) \le \frac{1}{10000} < \frac{2}{10000} = 2(\frac{1}{100})^2$, so $|\bar{\pi} - \frac{1}{2}| < \frac{1}{100}$ and thus $\bar{\pi} > \frac{49}{100}$. Consequently, $\sum_s p_s (n - k(s)) = (1 - \bar{\pi}) n < \frac{51}{100} n$.

   Set $G_1 := \{s \in \{0, 1\}^n : k(s) \ge \frac{9}{20} n\}$ and $G_2 := \{s \in \{0, 1\}^n : S(\rho_s) \le \frac{n}{100}\}$. Since $n - k(s) \ge 0$ and $S(\rho_s) \ge 0$, Markov's inequality gives
   $$\sum_{s \notin G_1} p_s = \sum_{s : n - k(s) > 11n/20} p_s \le \frac{\sum_s p_s (n - k(s))}{11n/20} < \frac{51/100}{11/20} = \frac{51}{55},$$
   $$\sum_{s \notin G_2} p_s = \sum_{s : S(\rho_s) > n/100} p_s \le \frac{\sum_s p_s S(\rho_s)}{n/100} \le \frac{1/10000}{1/100} = \frac{1}{100}.$$
   Therefore, for $G := G_1 \cap G_2$,
   $$\sum_{s \in G} p_s \ge 1 - \sum_{s \notin G_1} p_s - \sum_{s \notin G_2} p_s > 1 - \frac{51}{55} - \frac{1}{100} = \frac{69}{1100} > \frac{1}{20}.$$
   In particular $G$ is nonempty, and since $|G| \le 2^n$, there exists $s \in G$ with $p_s \ge |G|^{-1} \sum_{s' \in G} p_{s'} > \frac{1}{20} 2^{-n}$. For this $s$, $k(s) \ge \frac{9}{20} n$ and $S(\rho_s) \le \frac{n}{100}$, so $\lambda_{\max}(\rho_s) \ge 2^{-S(\rho_s)} \ge 2^{-n/100}$ by Lemma 1(e). $\square$

---

## 6. Second-Order Entropy Expansion and BKM Curvature Bounds

For $x, y > 0$, define the symmetric kernel
$$c_{\mathrm{BKM}}(x, y) := \begin{cases} \dfrac{\ln x - \ln y}{x - y}, & x \ne y, \\[6pt] \dfrac{1}{x}, & x = y. \end{cases}$$
Observe that for all $x, y > 0$,
$$\int_0^\infty \frac{du}{(x + u)(y + u)} = c_{\mathrm{BKM}}(x, y): \tag{9}$$
for $x = y$, $\int_0^R (x + u)^{-2}\, du = \frac{1}{x} - \frac{1}{x + R} \to \frac{1}{x}$; for $x \ne y$, $\frac{1}{(x+u)(y+u)} = \frac{1}{x-y}(\frac{1}{y+u} - \frac{1}{x+u})$, so $\int_0^R \frac{du}{(x+u)(y+u)} = \frac{1}{x-y}(\ln\frac{y+R}{x+R} + \ln\frac{x}{y}) \to \frac{\ln x - \ln y}{x - y}$ as $R \to \infty$.

Given a finite-dimensional Hilbert space $\mathcal{K}$, an operator $\sigma \in \mathcal{L}(\mathcal{K})$ with $\sigma \succ 0$ and spectral decomposition $\sigma = \sum_j \mu_j |u_j\rangle\langle u_j|$, and any $Y \in \mathcal{L}(\mathcal{K})$, define
$$J_{\mathrm{BKM}}(Y \mid \sigma) := \sum_{j, \ell} |\langle u_j | Y | u_\ell \rangle|^2 \, c_{\mathrm{BKM}}(\mu_j, \mu_\ell).$$
By (9), $J_{\mathrm{BKM}}(Y \mid \sigma) = \int_0^\infty \operatorname{Tr}\bigl(Y^\dagger (\sigma + uI)^{-1} Y (\sigma + uI)^{-1}\bigr)\, du$, so $J_{\mathrm{BKM}}(Y \mid \sigma)$ is independent of the choice of orthonormal eigenbasis of $\sigma$.

**Lemma 5.** *Let $\mathcal{K}$ be a finite-dimensional Hilbert space and let $\sigma \in \mathcal{L}(\mathcal{K})$ satisfy $\sigma \succ 0$.*
- *(a) (Symmetric second difference.) Assume $\sigma \in \mathcal{D}(\mathcal{K})$ and put $\mu := \lambda_{\min}(\sigma) > 0$. For any Hermitian $X \in \mathcal{L}(\mathcal{K})$ with $\operatorname{Tr} X = 0$ and any $t \in \mathbb{R}$ with $|t|\|X\|_{\mathrm{op}} \le \mu / 2$, we have $\sigma \pm tX \in \mathcal{D}(\mathcal{K})$ and*
  $$\left| S(\sigma + tX) + S(\sigma - tX) - 2 S(\sigma) + \frac{t^2}{\ln 2} J_{\mathrm{BKM}}(X \mid \sigma) \right| \le \frac{4\, (\dim \mathcal{K})\, \|X\|_{\mathrm{op}}^4}{3 \mu^3 \ln 2}\, t^4.$$
- *(b) (Phase averaging.) For any $Y \in \mathcal{L}(\mathcal{K})$, setting $X_1 := Y + Y^\dagger$ and $X_2 := iY - iY^\dagger$, we have*
  $$J_{\mathrm{BKM}}(X_1 \mid \sigma) + J_{\mathrm{BKM}}(X_2 \mid \sigma) = 4 J_{\mathrm{BKM}}(Y \mid \sigma).$$
- *(c) (RLD upper bound on tensor powers.) Set $\kappa := \lambda_{\max}(\sigma) / \lambda_{\min}(\sigma) \ge 1$. For any $Z \in \mathcal{L}(\mathcal{K})$ and any integer $m \ge 1$,*
  $$J_{\mathrm{BKM}}(Z^{\otimes m} \mid \sigma^{\otimes m}) \le (1 + m \ln \kappa) \bigl(\operatorname{Tr}(Z^\dagger \sigma^{-1} Z)\bigr)^m.$$
- *(d) (SLD lower bound.) For any $Y \in \mathcal{L}(\mathcal{K})$ and any nonzero $W \in \mathcal{L}(\mathcal{K})$,*
  $$J_{\mathrm{BKM}}(Y \mid \sigma) \ge \frac{2\, |\operatorname{Tr}(W^\dagger Y)|^2}{\operatorname{Tr}\bigl(\sigma (W W^\dagger + W^\dagger W)\bigr)}.$$

*Proof.*
(a) Since $\pm tX \succeq -|t|\|X\|_{\mathrm{op}} I \succeq -(\mu/2) I$, the operators $A_\pm := \sigma \pm tX$ satisfy $A_\pm \succeq (\mu/2) I \succ 0$ and $\operatorname{Tr} A_\pm = 1$, so $A_\pm \in \mathcal{D}(\mathcal{K})$. For any $A \succ 0$, evaluating on each eigenvalue $a > 0$ gives $\int_0^R (\frac{1}{1+u} - \frac{1}{a+u})\, du = \ln\frac{1+R}{a+R} + \ln a \to \ln a$ as $R \to \infty$, so $\ln A = \lim_{R \to \infty} \int_0^R (\frac{1}{1+u} I - (A + uI)^{-1})\, du$. Using $A(A + uI)^{-1} = I - u(A + uI)^{-1}$, we obtain
$$g(A) := -\operatorname{Tr}(A \ln A) = \lim_{R \to \infty} \int_0^R \operatorname{Tr}\!\left(-\frac{1}{1+u} A + I - u(A + uI)^{-1}\right) du.$$
In $g(A_+) + g(A_-) - 2g(\sigma)$, the terms $-\frac{1}{1+u} A$ and $I$ cancel identically on $[0, R]$ because $A_+ + A_- = 2\sigma$. Writing $R_u := (\sigma + uI)^{-1}$ and $R_\pm := (A_\pm + uI)^{-1} = (\sigma + uI \pm tX)^{-1}$, we get
$$g(A_+) + g(A_-) - 2g(\sigma) = -\lim_{R \to \infty} \int_0^R u \operatorname{Tr}(R_+ + R_- - 2 R_u)\, du.$$
Multiplying on the right by $\sigma + uI \pm tX$ (and using $R_u(\sigma + uI \pm tX) = I \pm t R_u X$) verifies the telescoping identity
$$R_\pm = R_u \mp t R_u X R_u + t^2 (R_u X)^2 R_u \mp t^3 (R_u X)^3 R_u + t^4 (R_u X)^4 R_\pm.$$
Adding the $+$ and $-$ equations cancels the odd powers of $t$:
$$R_+ + R_- - 2 R_u = 2 t^2 R_u X R_u X R_u + t^4 (R_u X)^4 (R_+ + R_-).$$
For the quadratic term, let $\sigma = \sum_j \mu_j |u_j\rangle\langle u_j|$ and $X_{j\ell} := \langle u_j | X | u_\ell \rangle$. Since $X$ is Hermitian, $X_{\ell j} = \overline{X_{j\ell}}$, so $X_{j\ell} X_{\ell j} = |X_{j\ell}|^2 = |X_{\ell j}|^2$. By cyclicity of the trace and symmetrization in $(j, \ell)$,
$$\begin{aligned}
2 \operatorname{Tr}(R_u X R_u X R_u)
&= 2 \operatorname{Tr}(R_u^2 X R_u X)
= 2 \sum_{j, \ell} \frac{|X_{j\ell}|^2}{(\mu_j + u)^2 (\mu_\ell + u)} \\
&= \sum_{j, \ell} |X_{j\ell}|^2 \left(\frac{1}{(\mu_j + u)^2 (\mu_\ell + u)} + \frac{1}{(\mu_j + u)(\mu_\ell + u)^2}\right)
= \sum_{j, \ell} |X_{j\ell}|^2 \left(-\frac{d}{du} \frac{1}{(\mu_j + u)(\mu_\ell + u)}\right).
\end{aligned}$$
Integrating by parts on $[0, R]$ and using (9),
$$\int_0^R u \left(-\frac{d}{du} \frac{1}{(x + u)(y + u)}\right) du = -\frac{R}{(x + R)(y + R)} + \int_0^R \frac{du}{(x + u)(y + u)} \xrightarrow{R \to \infty} c_{\mathrm{BKM}}(x, y).$$
Hence $\lim_{R \to \infty} \int_0^R 2 u \operatorname{Tr}(R_u X R_u X R_u)\, du = J_{\mathrm{BKM}}(X \mid \sigma)$, and therefore $g(A_+) + g(A_-) - 2g(\sigma) + t^2 J_{\mathrm{BKM}}(X \mid \sigma) = -t^4 \lim_{R \to \infty} \int_0^R u \operatorname{Tr}((R_u X)^4 (R_+ + R_-))\, du$. For the remainder, for every $u \ge 0$ we have $\|R_u\|_{\mathrm{op}} \le (\mu + u)^{-1}$ and $\|R_\pm\|_{\mathrm{op}} \le (\mu/2 + u)^{-1} \le 2(\mu + u)^{-1}$ (since $\mu + 2u \ge \mu + u$), so $\|(R_u X)^4 (R_+ + R_-)\|_{\mathrm{op}} \le 4 \|X\|_{\mathrm{op}}^4 (\mu + u)^{-5}$. Using $|\operatorname{Tr} M| \le (\dim \mathcal{K}) \|M\|_{\mathrm{op}}$ and $u \le \mu + u$,
$$\int_0^R u \bigl|\operatorname{Tr}\bigl((R_u X)^4 (R_+ + R_-)\bigr)\bigr|\, du \le 4 (\dim \mathcal{K}) \|X\|_{\mathrm{op}}^4 \int_0^\infty (\mu + u)^{-4}\, du = \frac{4 (\dim \mathcal{K}) \|X\|_{\mathrm{op}}^4}{3 \mu^3}$$
for all $R > 0$. Letting $R \to \infty$ and dividing by $\ln 2$ (as $S(A) = g(A)/\ln 2$) yields (a).

(b) In an orthonormal eigenbasis $\{|u_j\rangle\}$ of $\sigma$, put $Y_{j\ell} := \langle u_j | Y | u_\ell \rangle$, so $\langle u_j | Y^\dagger | u_\ell \rangle = \overline{Y_{\ell j}}$. By the parallelogram law $|z + w|^2 + |i(z - w)|^2 = 2|z|^2 + 2|w|^2$ and symmetry $c_{\mathrm{BKM}}(\mu_j, \mu_\ell) = c_{\mathrm{BKM}}(\mu_\ell, \mu_j)$,
$$J_{\mathrm{BKM}}(X_1 \mid \sigma) + J_{\mathrm{BKM}}(X_2 \mid \sigma) = \sum_{j, \ell} \bigl(2|Y_{j\ell}|^2 + 2|Y_{\ell j}|^2\bigr) c_{\mathrm{BKM}}(\mu_j, \mu_\ell) = 4 J_{\mathrm{BKM}}(Y \mid \sigma).$$

(c) We first check that for all $x, y > 0$ and any $K \ge \max(1, x/y)$,
$$c_{\mathrm{BKM}}(x, y) \le \frac{1 + \ln K}{x}. \tag{10}$$
If $x = y$, then $c_{\mathrm{BKM}}(x, x) = \frac{1}{x} \le \frac{1 + \ln K}{x}$. If $x < y$, set $u := y/x > 1$; since $\ln u < u - 1$, $c_{\mathrm{BKM}}(x, y) = \frac{\ln u}{x(u - 1)} < \frac{1}{x} \le \frac{1 + \ln K}{x}$. If $x > y$, set $v := x/y \in (1, K]$; since $\ln v < v - 1$, we have $v \ln v < (v - 1)(1 + \ln v)$, so $c_{\mathrm{BKM}}(x, y) = \frac{v \ln v}{x(v - 1)} < \frac{1 + \ln v}{x} \le \frac{1 + \ln K}{x}$. This proves (10).

Now let $\sigma = \sum_j \mu_j |u_j\rangle\langle u_j|$. The product vectors $|u_{\mathbf{j}}\rangle := |u_{j_1}\rangle \otimes \dots \otimes |u_{j_m}\rangle$ form an orthonormal eigenbasis of $\sigma^{\otimes m}$ with eigenvalues $\mu_{\mathbf{j}} := \prod_{a=1}^m \mu_{j_a} \in [\lambda_{\min}(\sigma)^m, \lambda_{\max}(\sigma)^m]$, so $\mu_{\mathbf{j}} / \mu_{\boldsymbol{\ell}} \le \kappa^m$ for all $\mathbf{j}, \boldsymbol{\ell}$. Applying (10) with $K = \kappa^m$,
$$\begin{aligned}
J_{\mathrm{BKM}}(Z^{\otimes m} \mid \sigma^{\otimes m})
&\le (1 + m \ln \kappa) \sum_{\mathbf{j}, \boldsymbol{\ell}} \frac{|\langle u_{\mathbf{j}} | Z^{\otimes m} | u_{\boldsymbol{\ell}} \rangle|^2}{\mu_{\mathbf{j}}} \\
&= (1 + m \ln \kappa) \left(\sum_{j, \ell} \frac{|\langle u_j | Z | u_\ell \rangle|^2}{\mu_j}\right)^m
= (1 + m \ln \kappa) \bigl(\operatorname{Tr}(Z^\dagger \sigma^{-1} Z)\bigr)^m,
\end{aligned}$$
since $\sum_{j, \ell} \mu_j^{-1} \langle u_\ell | Z^\dagger | u_j \rangle \langle u_j | Z | u_\ell \rangle = \operatorname{Tr}(Z^\dagger \sigma^{-1} Z)$.

(d) First, $c_{\mathrm{BKM}}(x, y) \ge \frac{2}{x + y}$ for all $x, y > 0$: equality holds if $x = y$, and if $x \ne y$ we may assume $x > y$ by symmetry and set $z := \frac{1}{2}\ln(x/y) > 0$, so $x/y = e^{2z}$ and
$$\frac{c_{\mathrm{BKM}}(x, y)}{2/(x + y)} = \frac{2z}{e^{2z} - 1} \cdot \frac{e^{2z} + 1}{2} = \frac{z}{\tanh z} > 1,$$
because $\psi(z) := z - \tanh z$ satisfies $\psi(0) = 0$ and $\psi'(z) = \tanh^2 z > 0$ for $z > 0$.

In an orthonormal eigenbasis $\{|u_j\rangle\}$ of $\sigma$ with eigenvalues $\mu_j > 0$, put $Y_{j\ell} := \langle u_j | Y | u_\ell \rangle$ and $W_{j\ell} := \langle u_j | W | u_\ell \rangle$. Then $\operatorname{Tr}(W^\dagger Y) = \sum_{j, \ell} \overline{W_{j\ell}} Y_{j\ell}$, and by the Cauchy–Schwarz inequality,
$$|\operatorname{Tr}(W^\dagger Y)|^2 \le \left(\sum_{j, \ell} |W_{j\ell}|^2 (\mu_j + \mu_\ell)\right) \left(\sum_{j, \ell} \frac{|Y_{j\ell}|^2}{\mu_j + \mu_\ell}\right).$$
The first factor equals
$$\sum_j \mu_j \langle u_j | W W^\dagger | u_j \rangle + \sum_\ell \mu_\ell \langle u_\ell | W^\dagger W | u_\ell \rangle = \operatorname{Tr}\bigl(\sigma (W W^\dagger + W^\dagger W)\bigr),$$
which is at least $2 \lambda_{\min}(\sigma) \operatorname{Tr}(W^\dagger W) > 0$ since $W \ne 0$. The second factor is at most $\frac{1}{2} J_{\mathrm{BKM}}(Y \mid \sigma)$ since $\frac{2}{\mu_j + \mu_\ell} \le c_{\mathrm{BKM}}(\mu_j, \mu_\ell)$. Rearranging gives (d). $\square$

---

## 7. Schmidt-Rank RLD Bound for the Erasure Channel

**Lemma 6.** *Let $d \ge 2$ and $k \ge 1$ be integers, and let $\delta \in (0, 1)$ satisfy $1 - \delta + \delta d^2 \le d$. Let $\tau \in \mathcal{D}(\mathcal{H}_0^{\otimes k})$ satisfy $\tau \succ 0$, and let $|v_0\rangle \in \mathcal{H}_0^{\otimes k}$ be a unit vector and $\lambda_0 > 0$ a scalar such that $\tau \succeq \lambda_0 |v_0\rangle\langle v_0|$. Then there exists a unit vector $|w\rangle \in \mathcal{H}_0^{\otimes k}$ with $\langle v_0 | w \rangle = 0$ such that*
$$\sum_{T \subseteq [k]} q_T \operatorname{Tr}\!\bigl(A_T^\dagger \tau_T^{-1} A_T\bigr) \le \frac{1}{\lambda_0} \left(\frac{1 - \delta + \delta d^2}{d}\right)^k, \tag{11}$$
*where $q_T := \delta^{|T|}(1 - \delta)^{k - |T|}$, $\tau_T := \operatorname{Tr}_{T^c}(\tau) \succ 0$, and $A_T := \operatorname{Tr}_{T^c}(|v_0\rangle\langle w|)$ for each $T \subseteq [k]$ (with $T^c := [k] \setminus T$).*

*Proof.*
For each $T \subseteq [k]$, let $U_T : \mathcal{H}_0^{\otimes k} \to \mathcal{H}_0^{\otimes |T|} \otimes \mathcal{H}_0^{\otimes (k - |T|)}$ be the canonical factor-permutation unitary placing the coordinates of $T$ before those of $T^c$ (with $U_\emptyset = U_{[k]} = I$ under the convention $\mathcal{H}_0^{\otimes 0} = \mathbb{C}$). Write a Schmidt decomposition of $U_T |v_0\rangle$:
$$U_T |v_0\rangle = \sum_{a=1}^{r_T} \sqrt{\mu_a}\, |e_a\rangle \otimes |f_a\rangle,$$
where $\mu_a > 0$, $\{|e_a\rangle\}_{a=1}^{r_T} \subset \mathcal{H}_0^{\otimes |T|}$ and $\{|f_a\rangle\}_{a=1}^{r_T} \subset \mathcal{H}_0^{\otimes (k - |T|)}$ are orthonormal sets, and
$$1 \le r_T \le \min\bigl(d^{|T|}, d^{k - |T|}\bigr) \le d^{|T|}.$$
(For $T = \emptyset$, $r_\emptyset = 1$, $\mu_1 = 1$, $|e_1\rangle = 1$, $|f_1\rangle = |v_0\rangle$; for $T = [k]$, $r_{[k]} = 1$, $\mu_1 = 1$, $|e_1\rangle = |v_0\rangle$, $|f_1\rangle = 1$.) Define the orthogonal projector $P_{T^c} := \sum_{a=1}^{r_T} |f_a\rangle\langle f_a|$ on $\mathcal{H}_0^{\otimes (k - |T|)}$ and set
$$\Omega_T := U_T^\dagger \bigl(I_{\mathcal{H}_0^{\otimes |T|}} \otimes P_{T^c}\bigr) U_T \in \mathcal{L}(\mathcal{H}_0^{\otimes k}).$$
Then $\Omega_T$ is an orthogonal projector satisfying $\Omega_T |v_0\rangle = |v_0\rangle$ (since $P_{T^c}|f_a\rangle = |f_a\rangle$ for each $a$) and
$$\operatorname{Tr}(\Omega_T) = d^{|T|} r_T \le d^{2|T|}.$$

Now let $|w\rangle \in \mathcal{H}_0^{\otimes k}$ be any vector, and for $1 \le a \le r_T$ put $|w_a\rangle := (I_{\mathcal{H}_0^{\otimes |T|}} \otimes \langle f_a|) U_T |w\rangle \in \mathcal{H}_0^{\otimes |T|}$. Extending $\{|f_a\rangle\}_{a=1}^{r_T}$ to an orthonormal basis of $\mathcal{H}_0^{\otimes (k - |T|)}$ gives
$$A_T = \operatorname{Tr}_{T^c}(|v_0\rangle\langle w|) = \sum_{a=1}^{r_T} \sqrt{\mu_a}\, |e_a\rangle\langle w_a|, \qquad \operatorname{Tr}_{T^c}(|v_0\rangle\langle v_0|) = \sum_{a=1}^{r_T} \mu_a\, |e_a\rangle\langle e_a|.$$
Set $C_T := \lambda_0^{-1} \sum_{a=1}^{r_T} |w_a\rangle\langle w_a| \in \mathcal{L}(\mathcal{H}_0^{\otimes |T|})$. Because $\tau \succeq \lambda_0 |v_0\rangle\langle v_0|$ and partial trace is positive, $\tau_T \succeq \lambda_0 \sum_{a=1}^{r_T} \mu_a |e_a\rangle\langle e_a|$ (and $\tau_T \succ 0$ since $\tau \succ 0$). Therefore, on $\mathcal{H}_0^{\otimes |T|} \oplus \mathcal{H}_0^{\otimes |T|}$, the block matrix
$$H_T := \begin{pmatrix} \tau_T & A_T \\ A_T^\dagger & C_T \end{pmatrix}$$
satisfies
$$H_T \succeq \sum_{a=1}^{r_T} \begin{pmatrix} \lambda_0 \mu_a |e_a\rangle\langle e_a| & \sqrt{\mu_a}\, |e_a\rangle\langle w_a| \\ \sqrt{\mu_a}\, |w_a\rangle\langle e_a| & \lambda_0^{-1} |w_a\rangle\langle w_a| \end{pmatrix} = \sum_{a=1}^{r_T} |z_a\rangle\langle z_a| \succeq 0,$$
where $|z_a\rangle := \bigl(\sqrt{\lambda_0 \mu_a}\, |e_a\rangle\bigr) \oplus \bigl(\lambda_0^{-1/2} |w_a\rangle\bigr)$. Letting $L_T := \begin{pmatrix} -\tau_T^{-1} A_T \\ I \end{pmatrix}$, we obtain the Schur-complement inequality
$$0 \preceq L_T^\dagger H_T L_T = C_T - A_T^\dagger \tau_T^{-1} A_T.$$
Taking the trace gives
$$\operatorname{Tr}\!\bigl(A_T^\dagger \tau_T^{-1} A_T\bigr) \le \operatorname{Tr}(C_T) = \frac{1}{\lambda_0} \sum_{a=1}^{r_T} \langle w_a | w_a \rangle = \frac{1}{\lambda_0} \langle w | \Omega_T | w \rangle. \tag{12}$$

Define the Hermitian operator $\Omega := \sum_{T \subseteq [k]} q_T \Omega_T \succeq 0$ on $\mathcal{H}_0^{\otimes k}$. Since $\sum_{T \subseteq [k]} q_T = 1$, we have $\Omega |v_0\rangle = |v_0\rangle$, so $\langle v_0 | \Omega | v_0 \rangle = 1$. Moreover, by the binomial theorem,
$$\operatorname{Tr}(\Omega) = \sum_{T \subseteq [k]} q_T \operatorname{Tr}(\Omega_T) \le \sum_{t=0}^k \binom{k}{t} \delta^t (1 - \delta)^{k - t} d^{2t} = (1 - \delta + \delta d^2)^k.$$
Let $\mathcal{W} := |v_0\rangle^\perp \subset \mathcal{H}_0^{\otimes k}$, which has dimension $d^k - 1 \ge d - 1 \ge 1$, and pick any orthonormal basis $\{|w^{(1)}\rangle, \dots, |w^{(d^k - 1)}\rangle\}$ of $\mathcal{W}$. Then
$$\sum_{j=1}^{d^k - 1} \langle w^{(j)} | \Omega | w^{(j)} \rangle = \operatorname{Tr}(\Omega) - \langle v_0 | \Omega | v_0 \rangle \le (1 - \delta + \delta d^2)^k - 1.$$
Hence some basis vector $|w\rangle := |w^{(j)}\rangle \in \mathcal{W}$ (which has $\||w\rangle\| = 1$ and $\langle v_0 | w \rangle = 0$) satisfies
$$\langle w | \Omega | w \rangle \le \frac{(1 - \delta + \delta d^2)^k - 1}{d^k - 1} \le \left(\frac{1 - \delta + \delta d^2}{d}\right)^k,$$
where the last inequality uses $\frac{A - 1}{B - 1} \le \frac{A}{B}$ for $A := (1 - \delta + \delta d^2)^k$ and $B := d^k > 1$, valid because $B(A - 1) - A(B - 1) = A - B \le 0$ by the hypothesis $1 - \delta + \delta d^2 \le d$. Multiplying (12) by $q_T$ and summing over $T \subseteq [k]$ yields (11). $\square$

---

## 8. Proof of Theorem 1 and Corollary 2

*Proof of Theorem 1.*
By Lemma 2(1), $\Phi$ is a CPTP map of input dimension $d + 1$, output dimension $2d + 2$, and Kraus rank $d + 1$. Note that (4) implies
$$\frac{1 - \delta + \delta d^2}{d} = \gamma (1 - \delta)^2 < \gamma \le \frac{10}{49} < 1,$$
so $1 - \delta + \delta d^2 < d$.

**Part 1.** Fix an integer $n \ge 360$ and let $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes n})$ be any global maximizer of $I_c(\Phi^{\otimes n}, \cdot)$. Set $\rho_B := \Phi^{\otimes n}(\rho)$ and $\rho_E := (\Phi^c)^{\otimes n}(\rho)$. By Lemma 3, $\rho$ is sector-diagonal, $\rho \succ 0$ on $\mathcal{H}_A^{\otimes n}$, $\rho_B \succ 0$ on $\mathcal{H}_B^{\otimes n}$, and $\rho_E \succ 0$ on $\mathcal{H}_E^{\otimes n}$.

By Lemma 4(3), there exists a sector $s \in \{0, 1\}^n$ such that $k := k(s) \ge \frac{9}{20} n \ge 162 \ge 1$, $p_s > \frac{1}{20} 2^{-n}$, and $\lambda_0 := \lambda_{\max}(\rho_s) \ge 2^{-n/100}$. Because conjugating $\rho$ by the factor-permutation unitary $\Pi_s^A$ is an isometry of $\mathcal{D}(\mathcal{H}_A^{\otimes n})$ that preserves $I_c(\Phi^{\otimes n}, \cdot)$ (and conjugating by $(\Pi_s^A)^{\otimes m}$ is an isometry of $\mathcal{D}(\mathcal{H}_A^{\otimes mn})$ preserving $I_c(\Phi^{\otimes mn}, \cdot)$ and local optimality of $\rho^{\otimes m}$), we may assume without loss of generality that $s = (0, \dots, 0, 1, \dots, 1)$, so $S_0(s) = [k]$, $S_1(s) = \{k+1, \dots, n\}$ (empty if $k = n$), and $P_s \rho P_s = p_s \rho_s \otimes |{*}\rangle\langle{*}|^{\otimes (n-k)}$.

Choose a unit eigenvector $|v_0\rangle \in \mathcal{H}_0^{\otimes k}$ of $\rho_s$ with eigenvalue $\lambda_0$; since $\rho_s \succ 0$, we have $\rho_s \succeq \lambda_0 |v_0\rangle\langle v_0|$. Apply Lemma 6 to $\tau = \rho_s$ to obtain a unit vector $|w\rangle \in \mathcal{H}_0^{\otimes k}$ with $\langle v_0 | w \rangle = 0$ satisfying (11). Define
$$Z := |v_0\rangle\langle w| \otimes |{*}\rangle\langle{*}|^{\otimes (n-k)} \in \mathcal{L}(\mathcal{H}_A^{\otimes n}), \qquad Z_B := \Phi^{\otimes n}(Z), \qquad Z_E := (\Phi^c)^{\otimes n}(Z).$$
Then $\operatorname{Tr} Z = \langle w | v_0 \rangle = 0$ (hence $\operatorname{Tr} Z_B = \operatorname{Tr} Z_E = 0$) and $\|Z\|_{\mathrm{op}} = 1$.

*Receiver BKM upper bound.* Because $\rho_B$ is block-diagonal across the orthogonal decomposition $\mathcal{H}_B^{\otimes n} = \bigoplus_{s'} \mathcal{B}_{s'}$ and $Z_B$ vanishes outside the $\mathcal{B}_s$-block (since $P_s Z P_s = Z$, so $Q_{s'} Z_B Q_{s''} = \Phi^{\otimes n}(P_{s'} Z P_{s''}) = 0$ unless $s' = s'' = s$), only the $\mathcal{B}_s$-block contributes to $\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B)$. By Lemma 2(2)–(3), on $\mathcal{B}_s = \bigoplus_{T \subseteq [k]} \bigl(\mathcal{B}_{0, T} \otimes \mathcal{B}_1^{\otimes (n-k)}\bigr)$ both $\rho_B$ and $Z_B$ are block-diagonal; on the summand indexed by $T \subseteq [k]$, $\rho_B$ restricts to $p_s q_T \mathcal{M}_T^B(\rho_s) \otimes \sigma_{B_1}^{\otimes (n-k)}$ and $Z_B$ restricts to $q_T \mathcal{M}_T^B(|v_0\rangle\langle w|) \otimes \sigma_{B_1}^{\otimes (n-k)}$. Since $J^{\otimes |T|}$ is unitary onto $\operatorname{Im}(J)^{\otimes |T|}$ and $\operatorname{Tr}(\sigma_{B_1} \sigma_{B_1}^{-1} \sigma_{B_1}) = \operatorname{Tr}(\sigma_{B_1}) = 1$,
$$\begin{aligned}
\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B)
&= \sum_{T \subseteq [k]} \frac{q_T^2}{p_s q_T} \operatorname{Tr}\!\bigl(A_T^\dagger \rho_{s, T}^{-1} A_T\bigr) \cdot \bigl(\operatorname{Tr}\sigma_{B_1}\bigr)^{n-k} \\
&= \frac{1}{p_s} \sum_{T \subseteq [k]} q_T \operatorname{Tr}\!\bigl(A_T^\dagger \rho_{s, T}^{-1} A_T\bigr)
\le \frac{1}{p_s \lambda_0} \left(\frac{1 - \delta + \delta d^2}{d}\right)^k =: u_B,
\end{aligned}$$
where the inequality is (11). Let $\mu_B := \lambda_{\min}(\rho_B) > 0$ and $\kappa_B := \lambda_{\max}(\rho_B) / \mu_B \ge 1$. Since $0 \le \operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B) \le u_B$, Lemma 5(c) gives, for every integer $m \ge 1$,
$$J_{\mathrm{BKM}}(Z_B^{\otimes m} \mid \rho_B^{\otimes m}) \le (1 + m \ln \kappa_B)\, u_B^m. \tag{13}$$

*Environment BKM lower bound.* Put $|\widetilde{v}_0\rangle := J_E^{\otimes k} |v_0\rangle$ and $|\widetilde{w}\rangle := J_E^{\otimes k} |w\rangle$ in $\mathcal{E}_\emptyset = (\operatorname{Im} J_E)^{\otimes k} \subseteq \mathcal{H}_E^{\otimes k}$; these are orthonormal because $J_E$ is an isometry and $\langle v_0 | w \rangle = 0$. Define
$$W_1 := |\widetilde{v}_0\rangle\langle \widetilde{w}| \otimes I_{\mathcal{H}_E}^{\otimes (n-k)} \in \mathcal{L}(\mathcal{H}_E^{\otimes n}).$$
By Lemma 2(2)–(3), $Z_E = \bigl(\sum_{T \subseteq [k]} q_T \mathcal{M}_T^E(|v_0\rangle\langle w|)\bigr) \otimes \sigma_*^{\otimes (n-k)}$. For every nonempty $T \subseteq [k]$, $\mathcal{M}_T^E(|v_0\rangle\langle w|)$ maps into $\mathcal{E}_T \perp \mathcal{E}_\emptyset$, so $\langle \widetilde{v}_0 | \mathcal{M}_T^E(|v_0\rangle\langle w|) | \widetilde{w} \rangle = 0$. For $T = \emptyset$, $q_\emptyset = (1 - \delta)^k$ and $\mathcal{M}_\emptyset^E(|v_0\rangle\langle w|) = |\widetilde{v}_0\rangle\langle \widetilde{w}|$. Hence
$$\operatorname{Tr}(W_1^\dagger Z_E) = (1 - \delta)^k \langle \widetilde{v}_0 | \widetilde{v}_0 \rangle \langle \widetilde{w} | \widetilde{w} \rangle \cdot (\operatorname{Tr}\sigma_*)^{n-k} = (1 - \delta)^k.$$
(In particular, $Z_E \ne 0$, so $\|Z_E\|_{\mathrm{op}} > 0$.) For any integer $m \ge 1$, set $W := W_1^{\otimes m} \ne 0$. Then $\operatorname{Tr}(W^\dagger Z_E^{\otimes m}) = (\operatorname{Tr}(W_1^\dagger Z_E))^m = (1 - \delta)^{km}$. Furthermore, $W_1 W_1^\dagger = |\widetilde{v}_0\rangle\langle \widetilde{v}_0| \otimes I_{\mathcal{H}_E}^{\otimes (n-k)}$ and $W_1^\dagger W_1 = |\widetilde{w}\rangle\langle \widetilde{w}| \otimes I_{\mathcal{H}_E}^{\otimes (n-k)}$ are orthogonal projectors with $(W_1 W_1^\dagger)(W_1^\dagger W_1) = 0$. Therefore $W W^\dagger = (W_1 W_1^\dagger)^{\otimes m}$ and $W^\dagger W = (W_1^\dagger W_1)^{\otimes m}$ are mutually orthogonal projectors, so $W W^\dagger + W^\dagger W \preceq I$ and
$$0 < \operatorname{Tr}\bigl(\rho_E^{\otimes m}(W W^\dagger + W^\dagger W)\bigr) \le \operatorname{Tr}(\rho_E^{\otimes m}) = 1.$$
Setting $u_E := (1 - \delta)^{2k} > 0$, Lemma 5(d) gives, for every integer $m \ge 1$,
$$J_{\mathrm{BKM}}(Z_E^{\otimes m} \mid \rho_E^{\otimes m}) \ge 2\, (1 - \delta)^{2km} = 2\, u_E^m. \tag{14}$$

*Comparison of bases and choice of $m$.* Observe the exact integer computation $49^2 = 2401$, $49^3 = 117649$, $49^4 = 5764801$, and
$$49^7 = 117649 \times 5764801 = 678223072849 > 655360000000 = 2^{16} \cdot 10^7,$$
so $\frac{10}{49} < 2^{-16/7}$. Using $0 < \gamma \le \frac{10}{49} < 1$, $k \ge \frac{9}{20} n$, $p_s > \frac{1}{20} 2^{-n}$, and $\lambda_0 \ge 2^{-n/100}$, we get
$$\frac{u_B}{u_E} = \frac{\gamma^k}{p_s \lambda_0} < 20 \cdot 2^{101 n / 100} \left(\frac{10}{49}\right)^{9n/20} < 20 \cdot 2^{(101/100 - 36/35) n} = 20 \cdot 2^{-13n/700} < 20 \cdot 2^{-n/60},$$
since $\frac{16}{7} \cdot \frac{9}{20} = \frac{36}{35}$, $\frac{36}{35} - \frac{101}{100} = \frac{13}{700}$, and $13 \cdot 60 = 780 > 700$. Because $n \ge 360$,
$$\frac{u_B}{u_E} < 20 \cdot 2^{-6} = \frac{5}{16} < \frac{1}{2},$$
so $u_B < \frac{1}{2} u_E$.

Set $m_0 := \max(2, \lceil \ln \kappa_B \rceil)$, and let $m \ge m_0$ be any integer. By the binomial theorem, $2^m = (1 + 1)^m \ge 1 + m + \frac{m(m-1)}{2}$, so
$$2 \cdot 2^m \ge m^2 + m + 2 \ge m \ln \kappa_B + m + 2 > 1 + m \ln \kappa_B.$$
Combining this with (13), (14), and $u_B < \frac{1}{2} u_E$ yields
$$J_{\mathrm{BKM}}(Z_B^{\otimes m} \mid \rho_B^{\otimes m}) \le (1 + m \ln \kappa_B)\, u_B^m < (1 + m \ln \kappa_B)\, 2^{-m} u_E^m < 2\, u_E^m \le J_{\mathrm{BKM}}(Z_E^{\otimes m} \mid \rho_E^{\otimes m}).$$

*Strict improvement near $\rho^{\otimes m}$.* Put $Y := Z^{\otimes m}$, $X_1 := Y + Y^\dagger$, and $X_2 := iY - iY^\dagger$. Both $X_1$ and $X_2$ are Hermitian and traceless (since $\operatorname{Tr} Y = (\operatorname{Tr} Z)^m = 0$), with $\|X_a\|_{\mathrm{op}} \le 2 \|Z\|_{\mathrm{op}}^m = 2$. Because $\Phi^{\otimes n}$ and $(\Phi^c)^{\otimes n}$ are linear, trace-preserving, and Hermiticity-preserving, $X_{a, B} := \Phi^{\otimes mn}(X_a)$ and $X_{a, E} := (\Phi^c)^{\otimes mn}(X_a)$ are Hermitian and traceless, equal to $Z_B^{\otimes m} + (Z_B^{\otimes m})^\dagger$ (resp. $i Z_B^{\otimes m} - i(Z_B^{\otimes m})^\dagger$) for $a = 1$ (resp. $a = 2$) and analogously for $E$, and satisfy $\|X_{a, B}\|_{\mathrm{op}} \le 2 \|Z_B\|_{\mathrm{op}}^m$ and $\|X_{a, E}\|_{\mathrm{op}} \le 2 \|Z_E\|_{\mathrm{op}}^m$ (using $\|M^{\otimes m}\|_{\mathrm{op}} = \|M\|_{\mathrm{op}}^m$).

Let $\mu_A := \lambda_{\min}(\rho) > 0$ and $\mu_E := \lambda_{\min}(\rho_E) > 0$, so $\lambda_{\min}(\rho^{\otimes m}) = \mu_A^m$, $\lambda_{\min}(\rho_B^{\otimes m}) = \mu_B^m$, and $\lambda_{\min}(\rho_E^{\otimes m}) = \mu_E^m$. Define
$$t_0 := \frac{1}{4} \min\!\left(\mu_A^m,\; \frac{\mu_B^m}{\|Z_B\|_{\mathrm{op}}^m + 1},\; \frac{\mu_E^m}{\|Z_E\|_{\mathrm{op}}^m + 1}\right) > 0.$$
For every $t \in [-t_0, t_0]$ and $a \in \{1, 2\}$, we have $\rho^{\otimes m} + t X_a \succeq \frac{1}{2} \mu_A^m I \succ 0$ and $\operatorname{Tr}(\rho^{\otimes m} + t X_a) = 1$, so $\rho^{\otimes m} + t X_a \in \mathcal{D}(\mathcal{H}_A^{\otimes mn})$; moreover $|t|\|X_{a, B}\|_{\mathrm{op}} \le \frac{1}{2} \mu_B^m$ and $|t|\|X_{a, E}\|_{\mathrm{op}} \le \frac{1}{2} \mu_E^m$. Set $f_a(t) := I_c(\Phi^{\otimes mn}, \rho^{\otimes m} + t X_a)$, and note that $f_a(0) = m I_c(\Phi^{\otimes n}, \rho) = mn q_n(\Phi)$ by Lemma 1(a). Applying Lemma 5(a) to both $\rho_B^{\otimes m} \pm t X_{a, B}$ and $\rho_E^{\otimes m} \pm t X_{a, E}$ for $a \in \{1, 2\}$, subtracting, summing over $a \in \{1, 2\}$, and invoking Lemma 5(b), we obtain
$$\sum_{a \in \{1, 2\}} \Bigl[\bigl(f_a(t) - f_a(0)\bigr) + \bigl(f_a(-t) - f_a(0)\bigr)\Bigr] \ge \Delta t^2 - C_4 t^4,$$
where
$$\Delta := \frac{4}{\ln 2}\Bigl(J_{\mathrm{BKM}}(Z_E^{\otimes m} \mid \rho_E^{\otimes m}) - J_{\mathrm{BKM}}(Z_B^{\otimes m} \mid \rho_B^{\otimes m})\Bigr) > 0,$$
$$C_4 := \frac{8}{3 \ln 2}\left(\frac{(2d + 2)^{mn} (2\|Z_B\|_{\mathrm{op}}^m)^4}{\mu_B^{3m}} + \frac{(d + 1)^{mn} (2\|Z_E\|_{\mathrm{op}}^m)^4}{\mu_E^{3m}}\right) > 0.$$
Therefore, for every $t \in \bigl(0, \min(t_0, \sqrt{\Delta / C_4})\bigr)$, we have $\Delta t^2 - C_4 t^4 = t^2(\Delta - C_4 t^2) > 0$, so at least one of the four density matrices $\rho^{\otimes m} \pm t X_1, \rho^{\otimes m} \pm t X_2$ satisfies $I_c(\Phi^{\otimes mn}, \cdot) > mn q_n(\Phi)$. Since $\|t X_a\|_{\mathrm{op}} \le 2t$ can be made arbitrarily small (and all norms on $\mathcal{L}(\mathcal{H}_A^{\otimes mn})$ are equivalent), $\rho^{\otimes m}$ is not a local maximizer of $I_c(\Phi^{\otimes mn}, \cdot)$ on $\mathcal{D}(\mathcal{H}_A^{\otimes mn})$. Dividing by $mn$ gives $q_{mn}(\Phi) > q_n(\Phi)$.

**Part 2.** Let $n \ge 1$ be any integer, and set $N := 360 n \ge 360$. By Lemma 1(g), $q_n(\Phi) \le q_N(\Phi)$, and $I_c(\Phi^{\otimes N}, \cdot)$ attains its maximum at some $\rho \in \mathcal{D}(\mathcal{H}_A^{\otimes N})$. By Part 1 applied to $N$, there exists an integer $m \ge 2$ such that $q_N(\Phi) < q_{mN}(\Phi) = q_{360 m n}(\Phi)$. Setting $M := 360 m \ge 2$, we obtain
$$q_n(\Phi) \le q_N(\Phi) < q_{Mn}(\Phi) \le \sup_{\ell \ge 1} q_\ell(\Phi) = Q(\Phi).$$

**Part 3.** Lemma 4(1), Part 2 (at $n = 1$), and Lemma 4(2) yield $1 - \max(\delta, r) \le q_1(\Phi) < Q(\Phi) \le 1 + 2\delta \log_2 d$. $\square$

*Proof of Corollary 2.*
We verify the exact integer identities
$$999999^2 + 2000^2 = (10^6 - 1)^2 + 4 \cdot 10^6 = (10^6 + 1)^2 = 1000001^2 = 1000002000001,$$
$$199999^2 + 5 \cdot 400^2 = (2 \cdot 10^5 - 1)^2 + 8 \cdot 10^5 = (2 \cdot 10^5 + 1)^2 = 200001^2 = 40000400001.$$
Hence $\delta, r \in (0, 1)$, $1 - \delta = (999999/1000001)^2$, $r_0 = 1 - r = (199999/200001)^2$, and $r_1 = \dots = r_4 = r_e = r/5 = (400/200001)^2$. Thus every matrix entry of $V$ in (1)–(2) lies in $\mathbb{Q}$, and therefore so do all entries of the six Kraus operators $K_\alpha = (I_B \otimes \langle \alpha|_E) V$ and of the $72 \times 72$ Choi matrix $J_\Phi = \sum_\alpha |k_\alpha\rangle\langle k_\alpha|$.

Since $1000002000001 > 10^{12}$ and $40000400001 > 4 \cdot 10^{10}$, we have
$$\delta < \frac{4 \cdot 10^6}{10^{12}} = \frac{4}{10^6}, \qquad r < \frac{8 \cdot 10^5}{4 \cdot 10^{10}} = \frac{2}{10^5}.$$
Also $5 < 8 = 2^3$ implies $\log_2 5 < 3$, so
$$\max(\delta, r) + 2\delta \log_2 5 < \frac{2}{10^5} + 6 \cdot \frac{4}{10^6} = \frac{44}{10^6} < \frac{1}{10000},$$
confirming (3). Next, $1 - \delta + 25\delta = 1 + 24\delta < 1 + \frac{96}{10^6} < \frac{10001}{10000}$ and $(1 - \delta)^2 > 1 - 2\delta > 1 - \frac{8}{10^6} > \frac{9999}{10000}$, so
$$\gamma = \frac{1 + 24\delta}{5(1 - \delta)^2} < \frac{10001}{5 \cdot 9999} = \frac{10001}{49995} < \frac{10}{49},$$
because $49 \cdot 10001 = 490049 < 499950 = 10 \cdot 49995$; this confirms (4). Applying Theorem 1 gives $q_n(\Phi) < Q(\Phi)$ for all $n \ge 1$. Finally, $\max(\delta, r) = r$ (as $r > \frac{8 \cdot 10^5}{5 \cdot 10^{10}} = \frac{16}{10^6} > \delta$), $1 - r > 1 - \frac{2}{10^5} = \frac{49999}{50000}$, and $2\delta \log_2 5 < 6\delta < \frac{24}{10^6} = \frac{3}{125000}$. $\square$

---

## 9. Remarks, Boundary Cases, and Relation to Prior Work

**Remark 1 (Role of the hypotheses and consistency checks).**
- *At $\delta = 0$:* Lemma 3(3) breaks down because $\delta^k = 0$, so the all-unerased receiver block disappears and a maximizer can place pure (rank-one) states on $\mathcal{H}_0^{\otimes k}$, leaving no positive-semidefinite room for $\rho^{\otimes m} \pm t X_a$.
- *At $r = 0$:* Lemma 3(2) breaks down because $\sigma_* = |0\rangle\langle 0|_E$ is rank one, so $\rho_E$ need not be full rank; adding a small weight on $|1\rangle\langle 1|$ then produces a $(1 - \delta) t \log_2(1/t)$ penalty in $S(\rho_E)$ that outweighs the $\delta t \log_2(1/t)$ gain in $S(\rho_B)$ when $\delta < \frac{1}{2}$.
- *At $\delta \in [\frac{1}{2}, 1)$ (degradable regime of $\Phi|_{\mathcal{L}(\mathcal{H}_0)}$):* Condition (4) is violated because $\gamma > \delta d \ge d/2 \ge 1 > \frac{10}{49}$ (and indeed $1 - \delta + \delta d^2 > d$ whenever $\delta > \frac{1}{d+1}$); at $\delta = 1$, the parameter lies outside $(0, 1)$ and $u_E = (1 - \delta)^{2k} = 0$.
- *At $m = 1$:* Since $\rho$ maximizes $I_c(\Phi^{\otimes n}, \cdot)$, one necessarily has $J_{\mathrm{BKM}}(Z_E \mid \rho_E) \le J_{\mathrm{BKM}}(Z_B \mid \rho_B)$. There is no contradiction with $u_B < \frac{1}{2} u_E$ because the factor $1 + \ln \kappa_B$ in (13) is large (at $n = 1$, for a diagonal state assigning weights $a$ to $|0\rangle$ and $c$ to $|1\rangle$ with environment weights $e_0, e_1$, stationarity gives $\delta \ln(a/c) = (1 - \delta)\ln(e_0/e_1)$, so $\ln \kappa_B$ scales as $\delta^{-1} \ln(e_0/e_1)$). Passing to $m$ copies turns $\ln \kappa_B$ into $m \ln \kappa_B$ (linear) while multiplying $u_E / u_B$ to $(u_E / u_B)^m > 2^m$ (exponential).
- *Non-Hermitian $Z$ versus Hermitian perturbations:* The proof uses a non-Hermitian $Z = |v_0\rangle\langle w| \otimes |{*}\rangle\langle{*}|^{\otimes (n-k)}$ so that the RLD form $\operatorname{Tr}(Z_B^\dagger \rho_B^{-1} Z_B)$ in Lemma 5(c) involves only $\lambda_0 = \lambda_{\max}(\rho_s)$ and absorbs $\lambda_{\min}(\rho_B)$ solely into $\ln \kappa_B$. By contrast, for a Hermitian perturbation $X = Z + Z^\dagger$, the geometric Fisher form $\operatorname{Tr}(X_B \rho_B^{-1/2} X_B \rho_B^{-1/2})$ governing $\rho^{\otimes m} + t X^{\otimes m}$ (studied in [4, Theorem 1 and Eq. (6)]) receives a contribution $\frac{2\delta^k}{p_s \sqrt{\lambda_0}} \langle w | \rho_s^{-1/2} | w \rangle \ge \frac{2\delta^k}{p_s \sqrt{\lambda_0 \langle w | \rho_s | w \rangle}}$ from the all-unerased block alone and therefore diverges as $\langle w | \rho_s | w \rangle \to 0$.
- *Illustrative numerical check (not used in the proof):* The accompanying script `verify.py` verifies all exact rational and integer claims of Theorem 1 and Corollary 2, and also certifies that for $\Phi_{5, \delta, r}$ of Corollary 2, $I_c(\Phi, \rho_1) \in [0.999992000033, 0.999992000034]$, and that for the small family member $\Phi_{2, 1/5, 3/5}$ at the rational diagonal anchor $\rho_0 = \operatorname{diag}(234321/500000, 529/200000, 528713/1000000)$ (chosen near the single-copy maximizer, though not certified to be the exact global maximizer) with $Z = |0\rangle\langle 1|$, one has $J_{\mathrm{BKM}}(Z_E \mid \rho_E) < J_{\mathrm{BKM}}(Z_B \mid \rho_B)$ at $m = 1$ yet $J_{\mathrm{BKM}}(Z_B^{\otimes 2} \mid \rho_B^{\otimes 2}) < J_{\mathrm{BKM}}(Z_E^{\otimes 2} \mid \rho_E^{\otimes 2})$ at $m = 2$, yielding a strictly positive two-copy gain $I_c(\Phi^{\otimes 2}, \rho_0^{\otimes 2} + t(Z^{\otimes 2} + (Z^\dagger)^{\otimes 2})) - 2 I_c(\Phi, \rho_0) \in [0.0000005165, 0.0000005166]$ (hence $> 5 \times 10^{-7}$) at $t = 1/2000$.
- *Logarithm base and dyadic subsequence:* Changing the logarithm base from $2$ to any $b > 1$ rescales every $q_n(\Phi)$ and $Q(\Phi)$ by the positive constant $\log_b 2$, preserving $q_n(\Phi) < Q(\Phi)$. In particular, the dyadic sequence $Q_{\mathrm{reg}}^{(k)}(\Phi) = q_{2^k}(\Phi)$ of [1, Section 1.3] also satisfies $Q_{\mathrm{reg}}^{(k)}(\Phi) < Q(\Phi)$ for every integer $k \ge 0$.

**Remark 2 (Sharper upper bound $Q(\Phi) \le 1$, not used in Theorem 1).** For any $\delta \in (0, \frac{1}{2}]$, the restriction $\mathcal{E} := \Phi|_{\mathcal{L}(\mathcal{H}_0)}$ is anti-degradable: the CPTP map $\mathcal{A} : \mathcal{L}(\mathcal{H}_E) \to \mathcal{L}(\mathcal{B}_0)$ defined by
$$\mathcal{A}(Y) := \frac{\delta}{1 - \delta}\, J (J_E^\dagger Y J_E) J^\dagger + \left(\frac{1 - 2\delta}{1 - \delta} \operatorname{Tr}(J_E^\dagger Y J_E) + \langle e|_E Y |e\rangle_E\right) |e_B\rangle\langle e_B|$$
satisfies $\mathcal{A} \circ \mathcal{E}^c = \mathcal{E}$ (where $\mathcal{E}^c := \Phi^c|_{\mathcal{L}(\mathcal{H}_0)}$). For any $k \ge 1$ and $\rho_s \in \mathcal{D}(\mathcal{H}_0^{\otimes k})$ with purification $|\psi\rangle_{RA}$, let $|\Psi\rangle_{RBE}$ be the Stinespring output of $\mathcal{E}^{\otimes k}$ and let $W_A : E \to B' F$ be a Stinespring isometry of $\mathcal{A}^{\otimes k}$. Then the marginal on $RB'$ equals that on $RB$, and invoking the standard strong subadditivity inequality $S(RB'F) + S(B') \le S(RB') + S(B'F)$ gives $S(RE) + S(B) \le S(RB) + S(E)$; by purity of $|\Psi\rangle_{RBE}$ ($S(RE) = S(B)$ and $S(RB) = S(E)$), this yields $2 S(B) \le 2 S(E)$, i.e., $I_c(\mathcal{E}^{\otimes k}, \rho_s) \le 0$ (and for $k = 0$, $I_c(\Phi^{\otimes n}, \widehat{\rho}_{1^n}) = 0$). Substituting into the proof of Lemma 4(2) gives $I_c(\Phi^{\otimes n}, \rho) \le H(p) \le n$, hence $Q(\Phi) \le 1$. (Theorem 1 and Corollary 2 do not invoke strong subadditivity.)

**Remark 3 (Scope and open questions).** Theorem 1 and Corollary 2 completely settle the existence of a fixed finite-dimensional CPTP map with $q_n(\Phi) < Q(\Phi)$ for all $n \ge 1$. They do *not* determine: (i) the exact value of $Q(\Phi)$ (only the bracket above); (ii) an explicit quantitative lower bound on $Q(\Phi) - q_n(\Phi)$ as a function of $n$ (because $\kappa_B$ and $\mu_A$ depend on the $n$-use maximizer $\rho$, the gap may be very small, and in Corollary 2 one already has $Q(\Phi) - q_1(\Phi) < 4.4 \times 10^{-5}$, or $< 8 \times 10^{-6}$ using Remark 2 and the certified $I_c(\Phi, \rho_1)$ bound); (iii) whether $q_n(\Phi) < q_{n+1}(\Phi)$ holds for every $n$; (iv) the smallest possible input/output dimensions for non-attainment (for example, whether $\Phi_{d, \delta, r}$ with $d \in \{2, 3, 4\}$ or a qubit-to-qubit channel such as the depolarizing channel satisfies $q_n < Q$ for all $n$); or (v) whether $Q(\Phi)$ is uncomputable for a fixed channel.

**Remark 4 (Relation to prior work).** Cubitt, Elkouss, Matthews, Ozols, Pérez-García, and Strelchuk [2] proved that for every $n \ge 1$ there exists a finite-dimensional channel $\Phi_n$ (depending on $n$) with $q_n(\Phi_n) = 0 < Q(\Phi_n)$. Bhattacharyya, Mehta, and Zhao [1, Question 2] asked whether the quantifiers can be reversed to obtain a single fixed finite-dimensional channel $\Phi$ with $q_n(\Phi) < Q(\Phi)$ for all $n \ge 1$. Iyer, Ghosal, Ahmed, Meiburg, and Smith [3, Theorem 6.1 and Proposition 6.11] proved (using perturbative RLD and SLD quantum Fisher information methods) that the symmetric-side-channel-assisted capacity $Q_{ss}$ is not attained in finite side-channel dimension for full-Kraus-rank channels with $Q_{ss} > 0$, and deduced a countably infinite-dimensional channel whose unassisted quantum capacity is not attained at any finite $n$, while noting in [3, Sections 6.4 and 7] that the finite-dimensional question remained open. For *classical* capacity, Das [5, Theorem 3] obtained non-attainment at every finite Holevo block for the incoherent direct sum $\mathcal{N} \oplus \operatorname{id}_1$ whenever $C(\mathcal{N}) > \chi(\mathcal{N})$; that argument does not apply directly to coherent information because an incoherent direct sum leaks the sector flag to the environment and cancels $H(p)$. For *quantum* capacity, Das [4, Theorem 1] studied local stability of $\tau_A^{\otimes n}$ under Hermitian perturbations via the geometric Fisher metric, without constructing a channel with $q_n < Q$ for all $n$. None of the results in [1]–[5] are invoked in the proof of Theorem 1 or Corollary 2.

---

## References

1. A. Bhattacharyya, A. Mehta, and Y. Zhao, *On the undecidability of quantum channel capacities*, arXiv:2601.22471v3 (2026; submitted 30 Jan 2026, revised 30 Mar 2026; 2026 IEEE 67th Annual Symposium on Foundations of Computer Science (FOCS)). https://arxiv.org/abs/2601.22471v3
2. T. Cubitt, D. Elkouss, W. Matthews, M. Ozols, D. Pérez-García, and S. Strelchuk, *Unbounded number of channel uses may be required to detect quantum capacity*, Nature Communications **6**, 6739 (2015), DOI: 10.1038/ncomms7739; preprint arXiv:1408.5115v1 (2014). https://arxiv.org/abs/1408.5115
3. S. Iyer, S. Ghosal, R. G. Ahmed, A. Meiburg, and G. Smith, *Symmetric-Side Channels, Fisher Informations and Dimensionality*, arXiv:2612.21041v1 (13 Dec 2026). https://arxiv.org/abs/2612.21041
4. S. Das, *Single-letter quantum capacity and the limits of local analysis*, arXiv:2612.25093v1 (15 Dec 2026). https://arxiv.org/abs/2612.25093
5. S. Das, *Classical capacity of quantum channels: Optimal signals and regularization*, arXiv:2612.29236v1 (17 Dec 2026). https://arxiv.org/abs/2612.29236
