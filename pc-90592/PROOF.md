# A rigorous upper bound on the topological entropy of the classical Hénon map

## 1. Statement of results

Consider the classical Hénon map $H : \mathbb{R}^2 \to \mathbb{R}^2$ at parameters $a = 7/5$ and $b = 3/10$,
$$
H(x, y) = (1 - a x^2 + y,\; b x),
$$
and Hénon's closed trapping quadrilateral $S_H = \operatorname{conv}\{A, B, C, D\}$ [1, eq. (14)], with clockwise vertices
$$
A = \left(-\frac{133}{100},\, \frac{42}{100}\right), \quad
B = \left(\frac{132}{100},\, \frac{133}{1000}\right), \quad
C = \left(\frac{1245}{1000},\, -\frac{14}{100}\right), \quad
D = \left(-\frac{106}{100},\, -\frac{1}{2}\right).
$$
Let $\Lambda_H = \bigcap_{n \ge 0} H^n(S_H)$ be its maximal invariant set. Define the invertible linear map $\Psi(x, y) = (a x, a y / b)$ and the conjugate map $F : \mathbb{R}^2 \to \mathbb{R}^2$,
$$
F(x, y) = \left(\frac{7}{5} + \frac{3}{10} y - x^2,\; x\right).
$$
Set $S = \Psi(S_H)$ and $\Lambda = \bigcap_{n \ge 0} F^n(S) = \Psi(\Lambda_H)$. In counterclockwise order $(v_0, v_1, v_2, v_3) = (\Psi(A), \Psi(D), \Psi(C), \Psi(B))$, the vertices of $S$ are
$$
v_0 = \left(-\frac{931}{500},\, \frac{49}{25}\right), \quad
v_1 = \left(-\frac{371}{250},\, -\frac{7}{3}\right), \quad
v_2 = \left(\frac{1743}{1000},\, -\frac{49}{75}\right), \quad
v_3 = \left(\frac{231}{125},\, \frac{931}{1500}\right).
$$
Also define the sets of points with bounded full real orbits,
$$
K_{\mathbb{R}} = \left\{p \in \mathbb{R}^2 : \sup_{n \in \mathbb{Z}} \|F^n(p)\|_2 < \infty\right\}, \qquad
K_{\mathbb{R}, H} = \left\{p \in \mathbb{R}^2 : \sup_{n \in \mathbb{Z}} \|H^n(p)\|_2 < \infty\right\}.
$$

Throughout, $\|\cdot\|_2$ denotes the Euclidean norm on $\mathbb{R}^2$ (and the induced operator norm on $2 \times 2$ matrices), $u \times v = u_1 v_2 - u_2 v_1$ for $u, v \in \mathbb{R}^2$, and all logarithms are natural. For a continuous map $f : X \to X$ on a nonempty compact set $X \subset \mathbb{R}^2$, an integer $n \ge 1$, and $\varepsilon > 0$, put $d_n^f(p, q) = \max_{0 \le k < n} \|f^k(p) - f^k(q)\|_2$ (writing $d_n$ when $f = F$). A subset $E \subset X$ is $(n, \varepsilon)$-separated if $d_n^f(p, q) \ge \varepsilon$ for all distinct $p, q \in E$, and a subset $Z \subset X$ is $(n, \varepsilon)$-spanning if for every $p \in X$ there exists $z \in Z$ with $d_n^f(p, z) < \varepsilon$. Let $s(n, \varepsilon; X, f)$ be the largest cardinality of an $(n, \varepsilon)$-separated subset of $X$ and $r(n, \varepsilon; X, f)$ the smallest cardinality of an $(n, \varepsilon)$-spanning subset of $X$ (both finite by compactness of $X$, and satisfying $r(n, \varepsilon; X, f) \le s(n, \varepsilon; X, f) \le r(n, \varepsilon/2; X, f)$: a maximal $(n, \varepsilon)$-separated set is $(n, \varepsilon)$-spanning, and no open $d_n^f$-ball of radius $\varepsilon/2$ contains two $(n, \varepsilon)$-separated points). The topological entropy is
$$
h_{\mathrm{top}}(f|_X) = \lim_{\varepsilon \downarrow 0} h(\varepsilon; X, f), \qquad
h(\varepsilon; X, f) = \limsup_{n \to \infty} \frac{1}{n} \log s(n, \varepsilon; X, f),
$$
where the limit exists because $h(\varepsilon; X, f)$ is nonincreasing in $\varepsilon$. (Using strict inequality $d_n^f(p, q) > \varepsilon$ for separated sets or closed balls for spanning sets yields the same limit as $\varepsilon \downarrow 0$, since it lies between the values at $2\varepsilon$ and $\varepsilon$.) We omit $f$ from the notation when $f = F$.

**Theorem 1.1.** *For the classical Hénon map at $a = 7/5$, $b = 3/10$,*
$$
h_{\mathrm{top}}(H|_{\Lambda_H}) = h_{\mathrm{top}}(F|_\Lambda) \le U := \frac{117}{250} = 0.468.
$$

**Corollary 1.2.** *The set $K_{\mathbb{R}}$ equals $\bigcap_{n \in \mathbb{Z}} F^{-n}([-2, 2]^2)$ and is compact and nonempty. The unique point $p \in K_{\mathbb{R}}$ satisfying $F^n(p) \notin \operatorname{int}(S)$ for all $n \in \mathbb{Z}$ is the fixed point $q^- = (x^-, x^-)$ with $x^- = (-7 - \sqrt{609})/20$. Moreover,*
$$
h_{\mathrm{top}}(H|_{K_{\mathbb{R}, H}}) = h_{\mathrm{top}}(F|_{K_{\mathbb{R}}}) = h_{\mathrm{top}}(F|_S) = h_{\mathrm{top}}(F|_\Lambda) \le \frac{117}{250}.
$$

*Remark 1.3.* As shown in the upheld challenge [7], $K_{\mathbb{R}} \setminus \Lambda$ is strictly larger than $\{q^-\}$ because the unstable manifold of $q^-$ enters $\operatorname{int}(S)$, producing bounded full orbits whose backward iterates leave $S$ and converge to $q^-$. Corollary 1.2 does not assert $K_{\mathbb{R}} \setminus \Lambda = \{q^-\}$; it proves and uses only that $q^-$ is the unique bounded full orbit avoiding $\operatorname{int}(S)$ at every integer time.

*Remark 1.4.* The rational bound $U = \frac{117}{250}$ satisfies all four milestones of PC-90592 ($U < 0.6542$, $U \le 0.55$, $U \le 0.50$, and $U \le 0.4747$), and improves on the previously accepted bound $653941/1000000$ [6]. Combined with the lower bound $h_{\mathrm{top}} > 0.46469$ of Newhouse, Berz, Grote, and Makino (2008) as quoted in [2, §7.2.1] (not reproved here), it gives a gap $U - 46469/100000 = \frac{331}{100000} = 0.00331 \le 1/100$.

*Overview of the proof.* No external theorems from smooth ergodic theory or dynamical systems are invoked: the proof uses only calculus, the two-dimensional inverse function theorem, compactness, and the fact that a nonzero real univariate polynomial has finitely many roots, together with a finite computer-assisted verification in exact integer/rational arithmetic and IEEE-754 binary64 directed-rounding interval arithmetic.

1. Section 2 verifies the conjugacy, $F(S) \subset \operatorname{int}(S) \cap [-931/500, 231/125]^2$, and a forward-invariant dyadic box cover $\mathcal{U} \subset [-2, 2]^2$ containing $F^{N_0}(S)$.
2. Section 3 reduces $h_{\mathrm{top}}(F|_\Lambda) \le U$ to a uniform exponential bound $\operatorname{len}(F^n(\sigma)) \le C e^{U n}$ on the Euclidean lengths of iterates of closed line segments $\sigma \subset S$, using a deterministic sequential choice of translated coordinate grids (adapting the grid-cut argument of [6, §4] without probability, Sard's theorem, or the Banach indicatrix).
3. Sections 4 and 5 prove $\operatorname{len}(F^n(\sigma)) \le C e^{U n}$ via a finite two-state $C^2$ curve system $(\mathcal{Y}, \mathcal{G})$ on $\mathcal{U}$. Slow or bent $C^2$ curves $\beta : I \to \mathcal{U}$ ($|I| \le 1$, $\|\beta'\|_2, \|\beta''\|_2 \le \varepsilon_Y$) carry an affine weight $V_N(i) + V_L(i) |I|$ and are advanced by $F^{m_Y}$ ($m_Y = 6$). Because $\sup_{p \in \mathcal{U}} \|DF^{m_Y}(p)\|_2$ satisfies $\frac{1}{2 m_Y} \log \sup_{p \in \mathcal{U}} \|DF^{m_Y}(p)\|_2 < 0.39 < U$, $C^2$ regularity alone makes the slow-to-slow rescaling factor $\lambda_i \approx \sqrt{L_1 + L_2 \varepsilon_Y}$ strictly subcritical relative to $e^{m_Y U}$; the affine weight avoids any multiplicative ceiling constant. A two-threshold hysteresis splits $F^{m_Y} \circ \beta$ into slow pieces and fast excursions. On each fast excursion, the exact Jacobian determinant $\det DF = -b$ and the exact curvature recurrence $w_{t+1} = -b w_t + 2 (x_t')^3$ confine both the tangent direction and the curvature, placing the excursion into thin-strip graph cells $\mathcal{G}_C$ with two curvature tiers ($K_1 = 16$ and $K_0 = 4 / \varepsilon_Y$). Each $\mathcal{G}_C$ is advanced by a stopping-time iterate $F^k$ using a forward projective tangent and normalized curvature recurrence; the small fraction of subintervals near tangencies are pushed forward by a chosen $t \in \{0, \dots, t_{\mathrm{drop}}\}$ and returned to $\mathcal{Y}$. A strictly positive weight vector $(V_N, V_L, V_G)$ satisfying the discounted Collatz–Wielandt inequalities closes a strong induction on $n$.
4. Section 6 proves Corollary 1.2 by exact $1/64$-grid pruning of $[-2, 2]^2 \setminus \operatorname{int}(S)$, a difference-recurrence uniqueness estimate, and an elementary compactness argument on separated and spanning sets.
5. Section 7 documents how the computation enters and lists the certified quantities; Section 8 discusses relation to earlier work.

---

## 2. Conjugacy, strict trapping, and the forward-invariant cover

**Lemma 2.1 (Conjugacy and diffeomorphism).** *The map $\Psi(x, y) = (a x, a y / b)$ is an invertible linear map with $\det \Psi = 98/15$, satisfies $\Psi \circ H = F \circ \Psi$, and maps $(A, D, C, B)$ to $(v_0, v_1, v_2, v_3)$. The map $F$ is a polynomial diffeomorphism of $\mathbb{R}^2$ with inverse $F^{-1}(X, Y) = (Y, (X - a + Y^2)/b)$ and constant Jacobian determinant $\det DF(x, y) = -b = -3/10$. For every nonempty compact $H$-forward-invariant set $X \subset \mathbb{R}^2$, $h_{\mathrm{top}}(H|_X) = h_{\mathrm{top}}(F|_{\Psi(X)})$.*

*Proof.* We have $\det \Psi = a^2 / b = (49/25)/(3/10) = 98/15 \ne 0$, and for all $(x, y) \in \mathbb{R}^2$,
$$
\Psi(H(x, y)) = (a - a^2 x^2 + a y,\; a x) = \left(a + b \cdot \frac{a y}{b} - (a x)^2,\; a x\right) = F(\Psi(x, y)).
$$
Direct rational multiplication gives $\Psi(A) = v_0$, $\Psi(D) = v_1$, $\Psi(C) = v_2$, $\Psi(B) = v_3$ (also checked in `crosscheck.py`). Putting $G(X, Y) = (Y, (X - a + Y^2)/b)$, we have $G(F(x, y)) = (x, (a + b y - x^2 - a + x^2)/b) = (x, y)$ and $F(G(X, Y)) = (a + (X - a + Y^2) - Y^2, Y) = (X, Y)$. Since $F$ and $G$ are polynomials, $F$ is a $C^\infty$ diffeomorphism of $\mathbb{R}^2$, and
$$
DF(x, y) = \begin{pmatrix} -2x & b \\ 1 & 0 \end{pmatrix}, \qquad \det DF(x, y) = -b = -\frac{3}{10}.
$$
Finally, let $L = \max(\|\Psi\|_2, \|\Psi^{-1}\|_2) \ge 1$. Since $F^k \circ \Psi = \Psi \circ H^k$, we have $L^{-1} d_n^H(p, q) \le d_n^F(\Psi(p), \Psi(q)) \le L d_n^H(p, q)$ for all $p, q \in X$ and $n \ge 1$. Thus $s(n, L \varepsilon; \Psi(X), F) \le s(n, \varepsilon; X, H) \le s(n, \varepsilon / L; \Psi(X), F)$. Taking $\frac{1}{n} \log$, $\limsup_{n \to \infty}$, and $\varepsilon \downarrow 0$ yields $h_{\mathrm{top}}(H|_X) = h_{\mathrm{top}}(F|_{\Psi(X)})$. $\square$

For each $e \in \{0, 1, 2, 3\}$ (indices modulo $4$), define the affine edge functional
$$
\ell_e(X, Y) = (v_{e+1, x} - v_{e, x})(Y - v_{e, y}) - (v_{e+1, y} - v_{e, y})(X - v_{e, x}).
$$

**Lemma 2.2 (Strict trapping, bounding box, and fixed points).** *The quadrilateral $S$ is strictly convex in counterclockwise order, with $S = \{p \in \mathbb{R}^2 : \ell_e(p) \ge 0 \text{ for all } e\}$, $\operatorname{int}(S) = \{p \in \mathbb{R}^2 : \ell_e(p) > 0 \text{ for all } e\}$, and*
$$
S \subset \left[-\frac{931}{500},\, \frac{231}{125}\right] \times \left[-\frac{7}{3},\, \frac{49}{25}\right] \subset (-2, 2) \times (-3, 3).
$$
*Moreover, $\min_{0 \le e \le 3} \min_{p \in S} \ell_e(F(p)) = 102552517 / 57057812500 > 0$, so*
$$
F(S) \subset \operatorname{int}(S) \cap \left[-\frac{931}{500},\, \frac{231}{125}\right]^2 \subset (-2, 2)^2.
$$
*The fixed points of $F$ are $q^\pm = (x^\pm, x^\pm)$ with $x^\pm = (-7 \pm \sqrt{609})/20$. They satisfy $x^- \in (-51/32, -101/64)$, $q^- \notin S$, $x^+ \in (1810/2048, 1811/2048)$, and $q^+ \in \operatorname{int}(S)$. In particular, $\Lambda$ is a nonempty compact subset of $\operatorname{int}(S) \cap [-2, 2]^2$ and $\Lambda \subset K_{\mathbb{R}}$.*

*Proof.* Exact rational evaluation (`crosscheck.py`, `check_elementary_exact`, and independently in interval arithmetic in `verify_henon.cpp`, `check_trapping_iv`) verifies $\ell_e(v_e) = \ell_e(v_{e+1}) = 0$ and $\ell_e(v_k) > 0$ for $k \notin \{e, e+1\}$, as well as $\min_k v_{k, x} = -931/500 > -2$, $\max_k v_{k, x} = 231/125 < 2$, $\min_k v_{k, y} = -7/3 > -3$, and $\max_k v_{k, y} = 49/25 < 3$. Hence $S = \operatorname{conv}\{v_0, v_1, v_2, v_3\}$ coincides with the intersection of the four closed half-planes $\{\ell_e \ge 0\}$ (setting $\bar{v} = \frac{1}{4}\sum_k v_k$, each of the four oriented angles from $v_e - \bar{v}$ to $v_{e+1} - \bar{v}$ lies in $(0, \pi)$ because $(v_e - \bar{v}) \times (v_{e+1} - \bar{v}) = (v_e - \bar{v}) \times (v_{e+1} - v_e) = \ell_e(\bar{v}) > 0$, so their sum lies in $(0, 4\pi)$ and hence equals $2\pi$; thus for any $p$ with $\ell_e(p) \ge 0$ for all $e$, the ray from $\bar{v}$ through $p$ lies in some sector spanned by $v_e - \bar{v}, v_{e+1} - \bar{v}$ and cannot pass beyond $[v_e, v_{e+1}]$ since $\ell_e(p) \ge 0$), with $\operatorname{int}(S) = \{\ell_e > 0 \text{ for all } e\}$ and $\partial S = \bigcup_{e=0}^3 [v_e, v_{e+1}]$, and the bounding box holds by convexity.

For each $e$, $\nabla \ell_e = (-(v_{e+1, y} - v_{e, y}), v_{e+1, x} - v_{e, x}) \ne 0$, and $\nabla(\ell_e \circ F)(p) = DF(p)^T \nabla \ell_e \ne 0$ for every $p \in \mathbb{R}^2$ because $\det DF(p) = -b \ne 0$. Therefore $\ell_e \circ F$ has no interior critical point and attains its minimum on the compact set $S$ on $\partial S = \bigcup_{k=0}^3 [v_k, v_{k+1}]$. Parametrizing $[v_k, v_{k+1}]$ by $p(t) = v_k + t(v_{k+1} - v_k)$ for $t \in [0, 1]$, the function $q_{e, k}(t) = \ell_e(F(p(t))) = c_0 + c_1 t + c_2 t^2$ is a quadratic polynomial with rational coefficients, whose exact minimum on $[0, 1]$ is $\min(q_{e, k}(0), q_{e, k}(1))$ unless $c_2 > 0$ and $t_* = -c_1 / (2 c_2) \in (0, 1)$, in which case it is $q_{e, k}(t_*)$. Exact rational evaluation of all 16 quadratics gives minimum $102552517 / 57057812500 > 0$, attained at $(e, k) = (2, 3)$. Thus $F(S) \subset \operatorname{int}(S)$. For any $(x, y) \in S$, writing $(X, Y) = F(x, y)$, we have $(X, Y) \in S$ so $X \in [-931/500, 231/125]$, and $Y = x \in [-931/500, 231/125]$.

A point $(x, y)$ satisfies $F(x, y) = (x, y)$ iff $y = x$ and $x^2 + \frac{7}{10} x - \frac{7}{5} = 0$, i.e., $(20 x + 7)^2 = 49 + 560 = 609$, giving $x^\pm = (-7 \pm \sqrt{609})/20$. Since $393^2 = 154449 < 155904 = 609 \cdot 256 < 158404 = 398^2$, we have $393/16 < \sqrt{609} < 398/16$, equivalently $-51/32 < x^- < -101/64$. On edge $e = 0$, both coefficients $-(v_{1, y} - v_{0, y}) = 322/75$ and $v_{1, x} - v_{0, x} = 189/500$ are positive, and $\ell_0(-101/64, -101/64) < 0$ (checked in `crosscheck.py`), so $\ell_0(q^-) < 0$ and $q^- \notin S$. Similarly, $(20 \cdot \frac{1810}{2048} + 7)^2 < 609 < (20 \cdot \frac{1811}{2048} + 7)^2$ gives $x^+ \in (1810/2048, 1811/2048)$, and all four $\ell_e$ are strictly positive on the four corners of $[1810/2048, 1811/2048]^2$, so $q^+ \in \operatorname{int}(S)$. Since $F(q^+) = q^+$, $q^+ \in F^n(S)$ for all $n \ge 0$, so $q^+ \in \Lambda$. Because $F^{n+1}(S) \subset F^n(S)$ are compact and $F(S) \subset \operatorname{int}(S) \cap [-2, 2]^2$, $\Lambda$ is compact and lies in $\operatorname{int}(S) \cap [-2, 2]^2$; since $F$ is bijective, $F(\Lambda) = \bigcap_{n \ge 0} F^{n+1}(S) = \Lambda$. For every $p \in \Lambda$ and $n \ge 0$, $F^n(p) \in S$ (as $F(S) \subset S$) and $F^{-n}(p) \in S$ (as $p \in F^n(S)$), so $\Lambda \subset K_{\mathbb{R}}$. $\square$

For an integer level $L \ge 0$, put $h_L = 2^{-L}$, $G_L = 2^{L+2}$, $I_i^{(L)} = [-2 + i h_L, -2 + (i+1) h_L]$ for $0 \le i < G_L$, and $B_{i, j}^{(L)} = I_i^{(L)} \times I_j^{(L)}$, so $[-2, 2]^2 = \bigcup_{0 \le i, j < G_L} B_{i, j}^{(L)}$.

**Lemma 2.3 (Forward-invariant dyadic cover).** *At level $L_Y = 11$ ($h_Y = 2^{-11}$, $G_Y = 8192$), the verified set $\mathcal{B}$ of $N_Y = 200662$ distinct dyadic boxes $B_0, \dots, B_{N_Y - 1}$ in $[-2, 2]^2$ and its union $\mathcal{U} = \bigcup_{i=0}^{N_Y - 1} B_i$ satisfy*
$$
F^{N_0}(S) \subset \mathcal{U} \subset [-2, 2]^2, \qquad F(\mathcal{U}) \subset \mathcal{U} \cap (-2, 2)^2,
$$
*with $N_0 = 67$.*

*Proof.* For any level $L$ with $N = 2^L$ and any $(x, y) \in B_{i, j}^{(L)}$, put $u_0 = i - 2N$, $u_1 = u_0 + 1$, $v_0 = j - 2N$, $v_1 = v_0 + 1$, so $N x \in [u_0, u_1]$ and $N y \in [v_0, v_1]$. Because $u_0, u_1$ are consecutive integers, $0$ is never strictly inside $(u_0, u_1)$, so $(N x)^2 \in [s_0, s_1]$ where $(s_0, s_1) = (u_0^2, u_1^2)$ if $u_0 \ge 0$ and $(u_1^2, u_0^2)$ if $u_0 < 0$. Multiplying $x' = \frac{7}{5} + \frac{3}{10} y - x^2$ by $10 N^2$ gives
$$
L_{i, j} := 14 N^2 + 3 N v_0 - 10 s_1 \le 10 N^2 x' \le 14 N^2 + 3 N v_1 - 10 s_0 =: R_{i, j}.
$$
An interval $I_k^{(L)}$ corresponds to $10 N^2 x' \in [10 N (k - 2N), 10 N (k - 2N + 1)]$, so $[L_{i, j}, R_{i, j}]$ meets $10 N^2 I_k^{(L)}$ iff
$$
k_0 := 2N - 1 + \left\lfloor \frac{L_{i, j} + 10 N - 1}{10 N} \right\rfloor \le k \le 2N + \left\lfloor \frac{R_{i, j}}{10 N} \right\rfloor =: k_1.
$$
Note that if $0 \le k_0$ and $k_1 < G_L$, then $L_{i, j} > -20 N^2$ and $R_{i, j} < 20 N^2$, so $x' \in (-2, 2)$ and $x' \in \bigcup_{k=k_0}^{k_1} I_k^{(L)}$. (Indeed, $k_0 \ge 0$ means $\lceil L_{i, j} / (10 N) \rceil \ge 1 - 2N$, i.e., $L_{i, j} > -20 N^2$; and $k_1 \le 4N - 1$ means $R_{i, j} < 20 N^2$.) Since the second coordinate of $F(x, y)$ is $x \in I_i^{(L)}$, we have $F(B_{i, j}^{(L)}) \cap [-2, 2]^2 \subset \bigcup_{k = \max(0, k_0)}^{\min(G_L - 1, k_1)} B_{k, i}^{(L)}$. Furthermore, if a box $B_{k, i}^{(L)}$ satisfies $\max_{B_{k, i}^{(L)}} \ell_e < 0$ for some $e \in \{0, 1, 2, 3\}$ (evaluated at the maximizing corner since $\ell_e$ is affine), then $B_{k, i}^{(L)} \cap S = \emptyset$.

Define the initial family $\mathcal{C}_1$ at $L = 7$ as all boxes $B_{i, j}^{(7)}$ with $\max_{B_{i, j}^{(7)}} \ell_e \ge 0$ for all $e$. By Lemma 2.2, $F(S) \subset S \cap [-2, 2]^2 \subset \bigcup \mathcal{C}_1$, and by induction $F^n(S) \subset S \cap [-2, 2]^2$ for every $n \ge 1$. Whenever a family $\mathcal{C}_n$ at level $L$ covers $F^n(S)$, replacing each box by its four dyadic children at level $L + 1$ preserves the union, and applying the one-step image operator above clipped to $[0, G_L - 1]$ and to boxes with $\max \ell_e \ge 0$ for all $e$ produces a family $\mathcal{C}_{n+1}$ covering $F^{n+1}(S) \cap S \cap [-2, 2]^2 = F^{n+1}(S)$. Running $20$ steps at $L = 7$, $10$ steps at each intermediate level $L = 8, \dots, L_Y - 1$, and $16$ steps at $L = L_Y$ yields $\mathcal{C}_{N_0}$ covering $F^{N_0}(S)$ with $N_0 = 1 + 20 + 10(L_Y - 8) + 16 = 67$. The verifier constructs $\mathcal{B}$ in directed-rounding interval arithmetic (and `crosscheck.py` independently verifies in exact integer arithmetic) that $\mathcal{C}_{N_0} \subset \mathcal{B}$, and that for every $B_{i, j}^{(L_Y)} \in \mathcal{B}$, $0 \le k_0$, $k_1 < G_Y$, and $B_{k, i}^{(L_Y)} \in \mathcal{B}$ for all $k_0 \le k \le k_1$. Hence $F^{N_0}(S) \subset \mathcal{U}$ and $F(\mathcal{U}) \subset \mathcal{U} \subset [-2, 2]^2$. In addition, `crosscheck.py` verifies $0 < i < G_Y - 1$ for every $B_{i, j}^{(L_Y)} \in \mathcal{B}$, so both $x' \in (-2, 2)$ and $x \in I_i^{(L_Y)} \subset (-2, 2)$, giving $F(\mathcal{U}) \subset \mathcal{U} \cap (-2, 2)^2$. $\square$

---

## 3. From segment-length growth to topological entropy

For a $C^1$ curve $\gamma : [t_0, t_1] \to \mathbb{R}^2$, write $\operatorname{len}(\gamma) = \int_{t_0}^{t_1} \|\gamma'(t)\|_2\, dt$. For a closed line segment $\sigma = [p, q] \subset S$ (possibly degenerate, $p = q$), write $\operatorname{len}(F^n(\sigma)) = \operatorname{len}(F^n \circ \gamma_\sigma)$ where $\gamma_\sigma(t) = p + t(q - p)$, $t \in [0, 1]$.

**Lemma 3.1 (Removing an open smooth arc).** *Let $\Omega \subset \mathbb{R}^2$ be an open set with $c < \infty$ connected components. Let $\eta : [0, 1] \to \mathbb{R}^2$ be an injective $C^2$ map with $\eta'(t) \ne 0$ for all $t \in (0, 1)$, $\eta(0), \eta(1) \notin \Omega$, and $A := \eta((0, 1)) \subset \Omega$. Then $\Omega \setminus A$ is open and has at most $c + 1$ connected components.*

*Proof.* Since $\eta([0, 1])$ is compact and $\eta(0), \eta(1) \notin \Omega$, we have $A = \eta([0, 1]) \cap \Omega$, so $A$ is closed in $\Omega$ and $\Omega \setminus A$ is open. Define the $C^1$ unit normal $\nu(s) = (-\eta_2'(s), \eta_1'(s)) / \|\eta'(s)\|_2$ and the $C^1$ map $\Phi : (0, 1) \times \mathbb{R} \to \mathbb{R}^2$, $\Phi(s, w) = \eta(s) + w \nu(s)$. For every $t \in (0, 1)$, $\det D\Phi(t, 0) = \eta'(t) \times \nu(t) = \|\eta'(t)\|_2 > 0$. By the inverse function theorem and openness of $\Omega$, there exist $\delta_t, \rho_t > 0$ such that $I_t = (t - \delta_t, t + \delta_t) \subset (0, 1)$ and $\Phi$ maps $I_t \times (-\rho_t, \rho_t)$ diffeomorphically onto an open subset of $\Omega$. The set $K_t = \eta([0, 1] \setminus I_t)$ is compact and does not contain $\eta(t)$ by injectivity of $\eta$. By continuity of $\Phi$ at $(t, 0)$, choose $0 < \delta'_t \le \delta_t$ and $0 < \rho'_t \le \rho_t$ so that, putting $I'_t = (t - \delta'_t, t + \delta'_t)$ and $W_t = \Phi(I'_t \times (-\rho'_t, \rho'_t))$, we have $W_t \cap K_t = \emptyset$. If $p = \Phi(s, w) \in W_t \cap A$ with $(s, w) \in I'_t \times (-\rho'_t, \rho'_t)$, then $p = \eta(s')$ for some $s' \in [0, 1]$; since $p \notin K_t$, we have $s' \in I_t$, so $\Phi(s, w) = \Phi(s', 0)$ in $I_t \times (-\rho_t, \rho_t)$, forcing $s' = s$ and $w = 0$ by injectivity of $\Phi$. Thus $W_t \cap A = \eta(I'_t)$.

Set $W_t^+ = \Phi(I'_t \times (0, \rho'_t))$ and $W_t^- = \Phi(I'_t \times (-\rho'_t, 0))$. Each is connected and contained in $\Omega \setminus A$, and $W_t \setminus A = W_t^+ \cup W_t^-$. Put $U^\pm = \bigcup_{t \in (0, 1)} W_t^\pm$. Whenever $t' \in I'_t$, picking $0 < w < \min(\rho'_t, \rho'_{t'})$ gives $\Phi(t', \pm w) \in W_t^\pm \cap W_{t'}^\pm$, so $W_t^\pm$ and $W_{t'}^\pm$ lie in the same connected component of $U^\pm$. Hence the map sending $t \in (0, 1)$ to the connected component of $U^+$ containing $W_t^+$ is locally constant on the connected interval $(0, 1)$, so $U^+$ is connected; likewise $U^-$ is connected.

Because $A$ is connected, it lies in a single connected component $\Omega_0$ of $\Omega$; the other $c - 1$ components of $\Omega$ are disjoint from $A$ and remain connected components of $\Omega \setminus A$. Also $U^+ \cup U^- \subset \Omega_0 \setminus A$ because each $W_t$ is connected and meets $A$. Let $x \in \Omega_0 \setminus A$. Since $\Omega_0$ is open and connected in $\mathbb{R}^2$, it is path-connected; pick a continuous path $\gamma : [0, 1] \to \Omega_0$ with $\gamma(0) = x$ and $\gamma(1) = \eta(1/2)$. Because $\gamma^{-1}(A)$ is closed in $[0, 1]$, contains $1$, and excludes $0$, $\tau := \min \gamma^{-1}(A)$ lies in $(0, 1]$ and $\gamma(\tau) = \eta(t)$ for some $t \in (0, 1)$. Since $W_t$ is an open neighborhood of $\eta(t)$, there exists $u \in [0, \tau)$ with $\gamma(u) \in W_t \setminus A \subset U^+ \cup U^-$. Then $\gamma([0, u]) \subset \Omega_0 \setminus A$ connects $x$ to $U^+$ or $U^-$. Therefore $\Omega_0 \setminus A$ has at most two connected components, and $\Omega \setminus A$ has at most $c + 1$. $\square$

**Lemma 3.2 (Polynomial level-set count).** *Let $f : [0, 1] \to \mathbb{R}$ be a polynomial. There exist a finite set $Z_f \subset \mathbb{R}$ and a nonnegative function $g_f : \mathbb{R} \to \mathbb{R}$ which is a finite sum of indicator functions of bounded open intervals such that:*
1. *for every $y \in \mathbb{R} \setminus Z_f$, the set $f^{-1}(y)$ is a finite subset of $(0, 1)$, $f'(t) \ne 0$ for all $t \in f^{-1}(y)$, and $\# f^{-1}(y) = g_f(y)$ (in particular $g_f(y) = 0$ if $f$ is constant);*
2. *for every $d > 0$ and integer $M \ge 0$,*
   $$
   \frac{1}{d} \int_0^d \sum_{m = -M}^{M} g_f(\theta + m d)\, d\theta \le \frac{1}{d} \int_0^1 |f'(t)|\, dt.
   $$

*Proof.* If $f$ is constant, take $Z_f = \{f(0)\}$ and $g_f \equiv 0$. Otherwise $f'$ is a nonzero polynomial, so it has finitely many roots in $(0, 1)$; list them together with the endpoints as $0 = t_0 < t_1 < \dots < t_q = 1$. Set $Z_f = \{f(t_0), \dots, f(t_q)\}$. On each $(t_{j-1}, t_j)$, $f'$ has constant strict sign, so $f$ is strictly monotone and maps $(t_{j-1}, t_j)$ bijectively onto the bounded open interval $J_j$ with endpoints $f(t_{j-1})$ and $f(t_j)$, of length $|J_j| = |f(t_j) - f(t_{j-1})| = \int_{t_{j-1}}^{t_j} |f'(t)|\, dt$. Setting $g_f = \sum_{j=1}^q \mathbf{1}_{J_j}$ gives (1). For (2), substituting $y = \theta + m d$ yields
$$
\int_0^d \sum_{m = -M}^{M} g_f(\theta + m d)\, d\theta
= \int_{-M d}^{(M + 1) d} g_f(y)\, dy
= \sum_{j=1}^q \big|J_j \cap (-M d, (M + 1) d)\big|
\le \sum_{j=1}^q |J_j|
= \int_0^1 |f'(t)|\, dt. \quad \square
$$

**Proposition 3.3 (Grid-cut entropy bound).** *Suppose there exist $C > 0$ and $U \ge 0$ such that $\operatorname{len}(F^n(\sigma)) \le C e^{U n}$ for every closed line segment $\sigma \subset S$ and every integer $n \ge 0$. Then for every $d > 0$, every integer $n \ge 1$, and every finite $(n, 2d)$-separated subset $E \subset \operatorname{int}(S)$, setting $M_d = \lceil 3 / d \rceil + 1$,*
$$
\# E \le 1 + \frac{2n}{d}\big(4 + 2n(2 M_d + 1)\big) C e^{U n}.
$$
*Consequently, $h_{\mathrm{top}}(F|_\Lambda) \le U$.*

*Proof.* Write $\pi_0(x, y) = x$ and $\pi_1(x, y) = y$. Index the $2n$ pairs $(k_r, \Pi_r)$ for $r = 1, \dots, 2n$ by $k_{2k+1} = k_{2k+2} = k$, $\Pi_{2k+1} = \pi_0$, $\Pi_{2k+2} = \pi_1$ ($k = 0, \dots, n - 1$), so $k_s \le k_r$ whenever $s < r$. Put $\mathcal{M} = \{-M_d, \dots, M_d\}$ and $B_* = \frac{1}{d}(4 + 2n(2 M_d + 1)) C e^{U n}$. Note that for any $\theta \in [0, d)$ and $m \in \mathbb{Z} \setminus \mathcal{M}$, either $m \ge M_d + 1$ so $\theta + m d > 3$, or $m \le -M_d - 1$ so $\theta + m d < -M_d d < -3$; hence $(\theta + d \mathbb{Z}) \cap [-3, 3] \subset \{\theta + m d : m \in \mathcal{M}\}$.

We choose $\theta_1, \dots, \theta_{2n} \in [0, d)$ inductively. Let $\Omega_0 = \operatorname{int}(S)$ (convex and nonempty, so $c_0 = 1$ connected component) and $P_0 = \{v_0, v_1, v_2, v_3\} \cup E$. Suppose for some $r \in \{1, \dots, 2n\}$ we have chosen $\theta_1, \dots, \theta_{r-1}$ such that, setting $L_{s, m} = F^{-k_s}(\{\Pi_s = \theta_s + m d\})$ for $s < r$ and $m \in \mathcal{M}$:
- $\Omega_{r-1} = \operatorname{int}(S) \setminus \bigcup_{s < r,\, m \in \mathcal{M}} L_{s, m}$ is open, contains $E$, and has $c_{r-1} \le 1 + (r - 1) B_*$ connected components;
- $P_{r-1}$ is a finite subset of $S$ containing $P_0$, all points of $L_{s, m} \cap \partial S$ ($s < r$), and all points of $L_{s, m} \cap L_{s', m'} \cap S$ ($s < s' < r$).

For each $s < r$ and $m' \in \mathcal{M}$, the set $\sigma_{s, m'} = \{\Pi_s = \theta_s + m' d\} \cap S$ is either empty or a closed line segment in $S$ (by convexity of $S$). Let $\mathcal{F}_r$ be the indexed family consisting of: (i) the four polynomials $f_e(t) = \Pi_r(F^{k_r}(v_e + t(v_{e+1} - v_e)))$ ($e = 0, 1, 2, 3$), and (ii) for each $s < r$ and $m' \in \mathcal{M}$ with $\sigma_{s, m'} \ne \emptyset$, the polynomial $f_{s, m'}(t) = \Pi_r(F^{k_r - k_s}(\gamma_{\sigma_{s, m'}}(t)))$. Apply Lemma 3.2 to each $f \in \mathcal{F}_r$ to obtain $(Z_f, g_f)$. Let $Y_r = (\Pi_r \circ F^{k_r})(P_{r-1}) \cup \bigcup_{f \in \mathcal{F}_r} Z_f$ (finite), and let $Z_r = \{\theta \in [0, d) : \exists m \in \mathcal{M},\, \theta + m d \in Y_r\}$ (finite). Define the step function
$$
G_r(\theta) = \sum_{f \in \mathcal{F}_r} \sum_{m \in \mathcal{M}} g_f(\theta + m d), \qquad \theta \in [0, d).
$$
Since $|\Pi_r(w)| \le \|w\|_2$ and $0 \le k_r - k_s \le k_r \le n - 1 < n$, Lemma 3.2(2) and the length hypothesis give
$$
\frac{1}{d} \int_0^d G_r(\theta)\, d\theta
\le \frac{1}{d} \left(\sum_{e=0}^3 \operatorname{len}(F^{k_r}([v_e, v_{e+1}])) + \sum_{\substack{s < r,\, m' \in \mathcal{M} \\ \sigma_{s, m'} \ne \emptyset}} \operatorname{len}(F^{k_r - k_s}(\sigma_{s, m'}))\right)
\le B_*,
$$
because there are at most $(r - 1)(2 M_d + 1) \le 2n(2 M_d + 1)$ pairs $(s, m')$. Since $G_r$ is a step function taking finitely many values and $Z_r$ is finite, $[0, d) \setminus Z_r$ is nonempty, and if $G_r(\theta) > B_*$ held for every $\theta \in [0, d) \setminus Z_r$, then $m_* := \min_{\theta \in [0, d) \setminus Z_r} G_r(\theta) > B_*$ would give $\frac{1}{d} \int_0^d G_r(\theta)\, d\theta \ge m_* > B_*$, a contradiction. Choose $\theta_r \in [0, d) \setminus Z_r$ with $G_r(\theta_r) \le B_*$.

For each $m \in \mathcal{M}$, put $y_m = \theta_r + m d \notin Y_r$ and $L_{r, m} = F^{-k_r}(\{\Pi_r = y_m\})$. The lines $\{L_{r, m}\}_{m \in \mathcal{M}}$ are pairwise disjoint, closed in $\mathbb{R}^2$, and disjoint from $P_{r-1}$ (hence from $E$ and the four vertices of $S$). Parametrize $L_{r, m}$ by the smooth embedding $\psi : \mathbb{R} \to \mathbb{R}^2$, $\psi(u) = F^{-k_r}(y_m, u)$ if $\Pi_r = \pi_0$ and $\psi(u) = F^{-k_r}(u, y_m)$ if $\Pi_r = \pi_1$. Since $F^{k_r}$ is a homeomorphism, $\psi^{-1}(S)$ is compact. By Lemma 3.2(1), $L_{r, m}$ meets each edge $[v_e, v_{e+1}]$ in $g_{f_e}(y_m)$ interior points. At each such point $p = \psi(u) = v_e + t(v_{e+1} - v_e)$, we have $d(\Pi_r \circ F^{k_r})_p(v_{e+1} - v_e) = f_e'(t) \ne 0$ whereas $d(\Pi_r \circ F^{k_r})_p(\psi'(u)) = 0$ and $\psi'(u) \ne 0$, so $\psi'(u)$ and $v_{e+1} - v_e$ are linearly independent. Since $\nabla \ell_e \ne 0$ and $\nabla \ell_e \cdot (v_{e+1} - v_e) = 0$, it follows that $\frac{d}{du} \ell_e(\psi(u)) = \nabla \ell_e \cdot \psi'(u) \ne 0$, while $\ell_{e'}(p) > 0$ for all $e' \ne e$. Hence $\psi$ crosses strictly between $\mathbb{R}^2 \setminus S$ and $\operatorname{int}(S)$ at every point of $\psi^{-1}(\partial S)$. Because $\psi(u) \notin S$ for $|u|$ large and each component of $\mathbb{R} \setminus \psi^{-1}(\partial S)$ lies wholly in $\psi^{-1}(\operatorname{int}(S))$ or wholly in $\psi^{-1}(\mathbb{R}^2 \setminus S)$, the set $\psi^{-1}(\partial S)$ has even cardinality $2 a_m = \sum_{e=0}^3 g_{f_e}(y_m)$, say $u_1 < u_2 < \dots < u_{2 a_m}$, and $\psi^{-1}(\operatorname{int}(S)) = \bigsqcup_{j=1}^{a_m} (u_{2j-1}, u_{2j})$.

For each $s < r$ and $m' \in \mathcal{M}$, since $F^{k_s}(S) \subset S$, any point $p \in L_{s, m'} \cap L_{r, m} \cap S$ satisfies $F^{k_s}(p) \in \sigma_{s, m'}$ and $\Pi_r(F^{k_r - k_s}(F^{k_s}(p))) = y_m$. By injectivity of $F^{k_s}$ and Lemma 3.2(1), $L_{s, m'} \cap L_{r, m} \cap S$ is finite of size at most $g_{f_{s, m'}}(y_m)$ (and empty if $\sigma_{s, m'} = \emptyset$). Since $L_{r, m}$ misses $P_{r-1}$, all such points lie in $\operatorname{int}(S)$, and the total number $q_m$ of points of $L_{r, m} \cap \operatorname{int}(S) \cap \bigcup_{s < r, m'} L_{s, m'}$ satisfies $q_m \le \sum_{s < r, m'} g_{f_{s, m'}}(y_m)$. Removing the $q_m$ corresponding parameter values from $\bigsqcup_{j=1}^{a_m} (u_{2j-1}, u_{2j})$ partitions $L_{r, m} \cap \Omega_{r-1}$ into $a_m + q_m$ pairwise disjoint open smooth arcs, each extending to an injective $C^\infty$ map on a closed interval with both endpoints outside $\Omega_{r-1}$ (either on $\partial S$ or on an earlier $L_{s, m'}$). Removing these arcs one by one across all $m \in \mathcal{M}$ (using that the $L_{r, m}$ are pairwise disjoint) and applying Lemma 3.1 to each gives
$$
c_r \le c_{r-1} + \sum_{m \in \mathcal{M}} (a_m + q_m)
\le c_{r-1} + \sum_{m \in \mathcal{M}} (2 a_m + q_m)
\le c_{r-1} + G_r(\theta_r)
\le c_{r-1} + B_*.
$$
Adding the finitely many new boundary and pairwise intersection points to $P_{r-1}$ gives $P_r$ and completes the induction.

After step $2n$, $\Omega_{2n}$ contains $E$ and has at most $1 + 2n B_*$ connected components. If $p, q \in E$ lie in the same connected component $W$ of $\Omega_{2n}$, then for each $k \in \{0, \dots, n - 1\}$ and $j \in \{0, 1\}$, we have $F^k(W) \subset S \subset [-3, 3]^2$ (Lemma 2.2), so $\pi_j(F^k(W))$ is a connected subset of $[-3, 3]$ disjoint from $\theta_{2k+1+j} + d \mathbb{Z}$. Hence $|\pi_j(F^k(p)) - \pi_j(F^k(q))| < d$ for $j = 0, 1$, so $\|F^k(p) - F^k(q)\|_2 < \sqrt{2}\, d < 2d$, forcing $p = q$. Thus $\# E \le 1 + 2n B_*$. Since $\Lambda \subset \operatorname{int}(S)$ (Lemma 2.2), this bounds $s(n, 2d; \Lambda)$; taking $\frac{1}{n} \log$ and $\limsup_{n \to \infty}$ yields $h(2d; \Lambda) \le U$ for every $d > 0$, and letting $d \downarrow 0$ gives $h_{\mathrm{top}}(F|_\Lambda) \le U$. $\square$

---

## 4. Exact curvature, projective tangent, and determinant bounds

For a $C^2$ curve $\gamma : I \to \mathbb{R}^2$ and $t \in I$ with $\gamma'(t) \ne 0$, define its unsigned curvature $\kappa_\gamma(t) = |\gamma'(t) \times \gamma''(t)| / \|\gamma'(t)\|_2^3$.

**Lemma 4.1 (Curvature invariance and exact recurrence).**
1. *If $\phi : J \to I$ is a $C^2$ diffeomorphism between compact intervals and $\gamma'(t) \ne 0$ on $I$, then $\kappa_{\gamma \circ \phi}(s) = \kappa_\gamma(\phi(s))$ for all $s \in J$.*
2. *For any $C^2$ curve $\gamma : I \to \mathbb{R}^2$, put $\gamma_t = (x_t, y_t) = F^t \circ \gamma$ and $w_t = \gamma_t' \times \gamma_t'' = x_t' y_t'' - y_t' x_t''$. Then for every $t \ge 0$,*
   $$
   w_{t+1} = -b w_t + 2 (x_t')^3,
   $$
   *and for every $m \ge 0$, $w_m = (-b)^m w_0 + 2 \sum_{t=0}^{m-1} (-b)^{m-1-t} (x_t')^3$.*

*Proof.* For (1), $(\gamma \circ \phi)' = \phi' (\gamma' \circ \phi)$ and $(\gamma \circ \phi)'' = (\phi')^2 (\gamma'' \circ \phi) + \phi'' (\gamma' \circ \phi)$. Since $\gamma' \times \gamma' = 0$, both $|(\gamma \circ \phi)' \times (\gamma \circ \phi)''|$ and $\|(\gamma \circ \phi)'\|_2^3$ multiply by $|\phi'|^3 > 0$.

For (2), differentiating $x_{t+1} = a + b y_t - x_t^2$ and $y_{t+1} = x_t$ gives $x_{t+1}' = -2 x_t x_t' + b y_t'$, $y_{t+1}' = x_t'$, $x_{t+1}'' = -2 x_t x_t'' - 2 (x_t')^2 + b y_t''$, and $y_{t+1}'' = x_t''$. Thus
$$
w_{t+1} = (-2 x_t x_t' + b y_t') x_t'' - x_t' (-2 x_t x_t'' - 2 (x_t')^2 + b y_t'')
= b(y_t' x_t'' - x_t' y_t'') + 2 (x_t')^3 = -b w_t + 2 (x_t')^3.
$$
The formula for $w_m$ follows immediately by induction on $m$. $\square$

Next we record the rigorous 2D set and 2-jet enclosures used in `verify_henon.cpp`. A *rotated-remainder affine set* $\mathcal{A} = (c_x, c_y, a_1, b_1, a_2, b_2, u_x, u_y, r_u, r_v)$ with $r_u, r_v \ge 0$ represents
$$
\llbracket \mathcal{A} \rrbracket = \left\{ (c_x, c_y) + q_1 (a_1, b_1) + q_2 (a_2, b_2) + q_3 r_u (u_x, u_y) + q_4 r_v (-u_y, u_x) : q_1, q_2, q_3, q_4 \in [-1, 1] \right\}.
$$

**Lemma 4.2 (Affine-set step, clipped intercept, and 2-jet bounds).**
1. *For every $(x, y) \in \llbracket \mathcal{A} \rrbracket$ and $w_x, w_y \in \mathbb{R}$, $|w_x (x - c_x) + w_y (y - c_y)| \le |w_x a_1 + w_y b_1| + |w_x a_2 + w_y b_2| + r_u |w_x u_x + w_y u_y| + r_v |-w_x u_y + w_y u_x|$. In particular $|x - c_x| \le e_x$ (taking $(w_x, w_y) = (1, 0)$) and $|y - c_y| \le e_y$ (taking $(0, 1)$).*
2. *Given any $\tilde{c}_x, \tilde{a}_1, \tilde{a}_2 \in \mathbb{R}$ and any nonzero $\tilde{u} = (\tilde{u}_x, \tilde{u}_y)$ with $\tilde{u}^\perp = (-\tilde{u}_y, \tilde{u}_x)$ and $\|\tilde{u}\|_2^2 \ge \nu > 0$, let $g_j = b b_j - 2 c_x a_j$ ($j = 1, 2$), $h_1 = (b u_y - 2 c_x u_x, u_x)$, $h_2 = (b u_x + 2 c_x u_y, -u_y)$, and let $e_{rx} \ge \sup_{\xi \in [0, e_x^2]} |a + b c_y - c_x^2 - \xi - \tilde{c}_x| + |g_1 - \tilde{a}_1| + |g_2 - \tilde{a}_2|$. Put*
   $$
   \tilde{r}_u \ge \frac{e_{rx} |\tilde{u}_x| + r_u |h_1 \cdot \tilde{u}| + r_v |h_2 \cdot \tilde{u}|}{\nu}, \qquad
   \tilde{r}_v \ge \frac{e_{rx} |\tilde{u}_y| + r_u |h_1 \cdot \tilde{u}^\perp| + r_v |h_2 \cdot \tilde{u}^\perp|}{\nu}.
   $$
   *Then $F(\llbracket \mathcal{A} \rrbracket) \subset \llbracket (\tilde{c}_x, c_x, \tilde{a}_1, a_1, \tilde{a}_2, a_2, \tilde{u}_x, \tilde{u}_y, \tilde{r}_u, \tilde{r}_v) \rrbracket$.*
3. *For any reals $u, v, c_u, c_v, u_m, m_c, m_\ell$,*
   $$
   v - m_c (u - u_m) = c_v - m_\ell (c_u - u_m) + \big((v - c_v) - m_\ell (u - c_u)\big) + (m_\ell - m_c)(u - u_m).
   $$
4. *For $g = F^m = (g_0, g_1)$ and $p \in \mathbb{R}^2$, put $J^{(0)} = I_2$ and $H^{(0, 0)} = H^{(0, 1)} = 0$. With $x_t = (F^t)_0(p)$, the Jacobian $J^{(t)} = DF^t(p)$ and component Hessians $H^{(t, k)} = D^2 (F^t)_k(p)$ satisfy $J^{(t+1)}_{0, \alpha} = -2 x_t J^{(t)}_{0, \alpha} + b J^{(t)}_{1, \alpha}$, $J^{(t+1)}_{1, \alpha} = J^{(t)}_{0, \alpha}$, $H^{(t+1, 0)}_{\alpha \beta} = -2 x_t H^{(t, 0)}_{\alpha \beta} + b H^{(t, 1)}_{\alpha \beta} - 2 J^{(t)}_{0, \alpha} J^{(t)}_{0, \beta}$, and $H^{(t+1, 1)}_{\alpha \beta} = H^{(t, 0)}_{\alpha \beta}$. Moreover, for all $v \in \mathbb{R}^2$,*
   $$
   \|Dg(p) v\|_2 \le \|J^{(m)}\|_F \|v\|_2, \qquad
   \|D^2 g(p)(v, v)\|_2 \le \left(\sum_{k=0}^1 \big((H^{(m, k)}_{00})^2 + 2 (H^{(m, k)}_{01})^2 + (H^{(m, k)}_{11})^2\big)\right)^{1/2} \|v\|_2^2.
   $$

*Proof.* Part (1) is the triangle inequality since $|q_j| \le 1$. For (2), write $x = c_x + \Delta x$ and $y = c_y + \Delta y$ with $\Delta x^2 \in [0, e_x^2]$. Expanding $a + b(c_y + \Delta y) - (c_x + \Delta x)^2$ gives
$$
F(x, y) = (\tilde{c}_x, c_x) + q_1 (\tilde{a}_1, a_1) + q_2 (\tilde{a}_2, a_2) + z,
$$
where $z = (\eta_x, 0) + q_3 r_u h_1 + q_4 r_v h_2$ and $|\eta_x| \le e_{rx}$. Every $z \in \mathbb{R}^2$ satisfies the exact identity $z = \frac{z \cdot \tilde{u}}{\|\tilde{u}\|_2^2} \tilde{u} + \frac{z \cdot \tilde{u}^\perp}{\|\tilde{u}\|_2^2} \tilde{u}^\perp$; by the triangle inequality and $\|\tilde{u}\|_2^2 \ge \nu$, the two coefficients have magnitudes at most $\tilde{r}_u$ and $\tilde{r}_v$. Part (3) is immediate on expanding. For (4), the recurrences follow by differentiating $(F^{t+1})_0 = a + b (F^t)_1 - (F^t)_0^2$ and $(F^{t+1})_1 = (F^t)_0$ once and twice. For any $2 \times 2$ matrix $M$, $\|M v\|_2 \le \|M\|_F \|v\|_2$ by Cauchy–Schwarz, and for symmetric $H^{(m, k)}$, $|v^T H^{(m, k)} v| \le \|v\|_2 \|H^{(m, k)} v\|_2 \le \|H^{(m, k)}\|_F \|v\|_2^2$; squaring and summing over $k = 0, 1$ yields the second bound. $\square$

For a compact interval $I = [\underline{s}, \overline{s}]$, write $\operatorname{mag}(I) = \max(|\underline{s}|, |\overline{s}|)$ and $\operatorname{mig}(I) = \min_{s \in I} |s|$.

**Lemma 4.3 (Projective tangent and normalized curvature step).** *Let $v \in \mathbb{R}^2 \setminus \{0\}$ and $w \in \mathbb{R}$ be written as $v = \sigma \rho u$ with $\sigma \in \{+1, -1\}$, $\rho \ge \underline{\rho} > 0$, $u = (1, s)$ if $\mathrm{ax} = 0$ and $u = (s, 1)$ if $\mathrm{ax} = 1$, where $s \in S_0 = [\underline{s}, \overline{s}]$, and $|w| / \rho^3 \le \tilde{w}$. Let $x \in X_0$, $y \in \mathbb{R}$, $C_0 = -2 X_0$, $v' = DF(x, y) v$, and $w' = -b w + 2 v_1^3$.*
- *If $\mathrm{ax} = 0$, put $G_0 = C_0 + b S_0$ and $g = -2x + b s \in G_0$.*
  - *If $\operatorname{mig}(G_0) \ge 1$: $v' = \sigma' \rho' (1, s')$ with $\sigma' = \sigma \operatorname{sgn}(G_0)$, $\rho' = \rho |g| \ge \rho \operatorname{mig}(G_0)$, $s' = 1/g \in 1/G_0$, and $|w'| / (\rho')^3 \le (b \tilde{w} + 2) / \operatorname{mig}(G_0)^3$.*
  - *Otherwise: $v' = \sigma \rho (s', 1)$ with $s' = g \in G_0$, $\rho' = \rho$, and $|w'| / (\rho')^3 \le b \tilde{w} + 2$.*
- *If $\mathrm{ax} = 1$, put $G_0 = C_0 S_0 + b$ and $g = -2x s + b \in G_0$.*
  - *If $\operatorname{mig}(G_0) > 0$: $v' = \sigma' \rho' (1, s')$ with $\sigma' = \sigma \operatorname{sgn}(G_0)$, $\rho' = \rho |g| \ge \rho \operatorname{mig}(G_0)$, $s' = s / g \in \operatorname{hull}(\underline{s} / (C_0 \underline{s} + b),\, \overline{s} / (C_0 \overline{s} + b))$, and $|w'| / (\rho')^3 \le (b \tilde{w} + 2 \operatorname{mag}(S_0)^3) / \operatorname{mig}(G_0)^3$.*
  - *If $\operatorname{mig}(S_0) > 0$: $v' = \sigma' \rho' (s', 1)$ with $\sigma' = \sigma \operatorname{sgn}(S_0)$, $\rho' = \rho |s| \ge \rho \operatorname{mig}(S_0)$, $s' = -2x + b/s \in C_0 + b / S_0$, and $|w'| / (\rho')^3 \le (b \tilde{w} + 2 \operatorname{mag}(S_0)^3) / \operatorname{mig}(S_0)^3$.*

*In any state $(\mathrm{ax}, \sigma, S_0, \underline{\rho}, \tilde{w})$, setting $\underline{u} = \sqrt{1 + \operatorname{mig}(S_0)^2}$, we have $\|v\|_2 \ge \underline{\rho}\, \underline{u}$ and $|w| / \|v\|_2^3 \le \tilde{w} / \underline{u}^3$. If $0 \notin S_0$, switching $\mathrm{ax}$ to $1 - \mathrm{ax}$ replaces $(\sigma, s)$ by $(\sigma \operatorname{sgn}(S_0), 1/s)$ and $\rho$ by $\rho |s| > 0$.*

*Proof.* When $\mathrm{ax} = 0$, $v' = \sigma \rho (g, 1)$ and $|v_1| = \rho$; when $\mathrm{ax} = 1$, $v' = \sigma \rho (g, s)$ and $|v_1| = \rho |s| \le \rho \operatorname{mag}(S_0)$. In each branch, writing $\rho' = \rho \phi$ with $\phi \ge \underline{\phi} > 0$ gives $|w'| / (\rho')^3 \le (b |w| + 2 |v_1|^3) / (\rho^3 \phi^3) \le (b \tilde{w} + 2 (|v_1|/\rho)^3) / \underline{\phi}^3$. In the $\mathrm{ax} = 1$, $\operatorname{mig}(G_0) > 0$ branch, for fixed $c = -2x \in C_0$, the denominator $c \xi + b$ lies in $G_0$ and hence never vanishes on $[\underline{s}, \overline{s}]$; the derivative $\frac{d}{d\xi}\left(\frac{\xi}{c \xi + b}\right) = \frac{b}{(c \xi + b)^2} > 0$ shows $\xi \mapsto \xi / (c \xi + b)$ is strictly increasing on $[\underline{s}, \overline{s}]$, so $s / (c s + b)$ lies between $\underline{s} / (c \underline{s} + b)$ and $\overline{s} / (c \overline{s} + b)$. Finally, $\|v\|_2 = \rho \sqrt{1 + s^2} \ge \rho \underline{u}$, giving both $\|v\|_2 \ge \underline{\rho}\, \underline{u}$ and $|w| / \|v\|_2^3 = (|w|/\rho^3) / (1 + s^2)^{3/2} \le \tilde{w} / \underline{u}^3$. The axis-flip identity follows from $\sigma \rho (1, s) = (\sigma \operatorname{sgn} s)(\rho |s|)(1/s, 1)$ and symmetrically for $(s, 1)$. $\square$

**Lemma 4.4 (Determinant fast-cone and fast-piece curvature bounds).** *Fix $m \ge 1$, $p \in \mathbb{R}^2$, a nonzero vector $u_0 \in \mathbb{R}^2$, and $v_{\min} > 0$. Put $e_t = DF^t(p) u_0$ for $0 \le t \le m$ (each nonzero since $\det DF^t(p) = (-b)^t \ne 0$). Let $v_0 \in \mathbb{R}^2$ satisfy $\|v_0\|_2 \le 1$, put $v_t = DF^t(p) v_0$, and assume $\|v_m\|_2 \ge v_{\min}$.*
1. *(Fast cone.) Write $e_m = c (1, s)$ (if $\mathrm{ax} = 0$) or $e_m = c (s, 1)$ (if $\mathrm{ax} = 1$) with $c \ne 0$ and $s \in [\underline{s}, \overline{s}]$. Suppose $s_a \ge \frac{b^m \|u_0\|_2}{\|e_m\|_2 v_{\min}}$ satisfies $s_a < 1$, put $\tau_{\max} \ge s_a / \sqrt{1 - s_a^2}$, and assume $\max(|\underline{s}|, |\overline{s}|) \tau_{\max} < 1$. Then $v_{m, 1} \ne 0$ (if $\mathrm{ax} = 0$) or $v_{m, 2} \ne 0$ (if $\mathrm{ax} = 1$), and the corresponding ratio $q = v_{m, 2}/v_{m, 1}$ (if $\mathrm{ax} = 0$) or $q = v_{m, 1}/v_{m, 2}$ (if $\mathrm{ax} = 1$) satisfies*
   $$
   \frac{\underline{s} - \tau_{\max}}{1 + \underline{s}\, \tau_{\max}} \le q \le \frac{\overline{s} + \tau_{\max}}{1 - \overline{s}\, \tau_{\max}}.
   $$
2. *(Fast-piece curvature.) For each $0 \le t \le m - 1$,*
   $$
   \frac{|v_{t, 1}|}{\|v_m\|_2} \le \min\!\left(
     \frac{\|DF^t(p)\|_2}{v_{\min}},\;
     \frac{|e_{t, 1}|}{\|e_m\|_2} + \frac{b^t \|u_0\|_2}{v_{\min}} \left(\frac{\|DF^{m-t}(F^t(p))\|_2}{\|e_m\|_2} + \frac{1}{\|e_t\|_2}\right)
   \right),
   $$
   *and for $t = m - 1$ also $|v_{m-1, 1}| / \|v_m\|_2 \le 1$. Consequently, if $\beta : I \to \mathbb{R}^2$ is $C^2$ with $\beta(t_0) = p$, $\|\beta'(t_0)\|_2 \le \varepsilon_Y$, $\|\beta''(t_0)\|_2 \le \varepsilon_Y$, and $\eta = F^m \circ \beta$ satisfies $\|\eta'(t_0)\|_2 \ge v_{\min} \varepsilon_Y$, and if $r_t \ge |v_{t, 1}| / \|v_m\|_2$ (for $v_0 = \beta'(t_0) / \varepsilon_Y$), then*
   $$
   \kappa_\eta(t_0) \le \frac{b^m}{v_{\min}^3 \varepsilon_Y} + 2 \sum_{t=0}^{m-1} b^{m-1-t} r_t^3.
   $$

*Proof.* For any $2 \times 2$ matrix $A$, $(A u_0) \times (A v_0) = (\det A)(u_0 \times v_0)$. Hence for every $0 \le t \le m$,
$$
|e_t \times v_t| = b^t |u_0 \times v_0| \le b^t \|u_0\|_2 \|v_0\|_2 \le b^t \|u_0\|_2.
$$
For (1), set $\hat{e} = (1, s)$ and $\hat{e}^\perp = (-s, 1)$ when $\mathrm{ax} = 0$, or $\hat{e} = (s, 1)$ and $\hat{e}^\perp = (1, -s)$ when $\mathrm{ax} = 1$. In both cases $\hat{e} \cdot \hat{e}^\perp = 0$ and $\|\hat{e}\|_2 = \|\hat{e}^\perp\|_2 = \sqrt{1 + s^2}$, so $v_m = \alpha \hat{e} + \gamma \hat{e}^\perp$ for unique $\alpha, \gamma \in \mathbb{R}$, with $\|v_m\|_2 = \sqrt{\alpha^2 + \gamma^2}\, \|\hat{e}\|_2$ and $|\hat{e} \times v_m| = |\gamma|\, \|\hat{e}\|_2^2$. Since $e_m = c \hat{e}$,
$$
\frac{|\gamma|}{\sqrt{\alpha^2 + \gamma^2}} = \frac{|e_m \times v_m|}{\|e_m\|_2 \|v_m\|_2} \le \frac{b^m \|u_0\|_2}{\|e_m\|_2 v_{\min}} \le s_a < 1.
$$
Thus $\alpha \ne 0$ and $\tau := \gamma / \alpha$ satisfies $|\tau| \le s_a / \sqrt{1 - s_a^2} \le \tau_{\max}$. For $\mathrm{ax} = 0$, $v_m = \alpha (1 - s \tau, s + \tau)$; for $\mathrm{ax} = 1$, $v_m = \alpha (s + \tau, 1 - s \tau)$. Since $|s \tau| \le \max(|\underline{s}|, |\overline{s}|) \tau_{\max} < 1$, we have $1 - s \tau > 0$ and $q = \psi(s, \tau) := (s + \tau) / (1 - s \tau)$. On $[\underline{s}, \overline{s}] \times [-\tau_{\max}, \tau_{\max}]$, $\partial_s \psi = (1 + \tau^2) / (1 - s \tau)^2 > 0$ and $\partial_\tau \psi = (1 + s^2) / (1 - s \tau)^2 > 0$, so $\psi(\underline{s}, -\tau_{\max}) \le q \le \psi(\overline{s}, \tau_{\max})$.

For (2), the first term in the minimum follows from $|v_{t, 1}| \le \|v_t\|_2 \le \|DF^t(p)\|_2 \|v_0\|_2 \le \|DF^t(p)\|_2$ and $\|v_m\|_2 \ge v_{\min}$ (with $\|DF^0(p)\|_2 = 1$). For the second term, decompose $v_t = \alpha_t e_t + z_t$ with $z_t \perp e_t$, so $\|z_t\|_2 = |e_t \times v_t| / \|e_t\|_2 \le b^t \|u_0\|_2 / \|e_t\|_2$. Applying $B_t := DF^{m-t}(F^t(p))$ gives $v_m = \alpha_t e_m + B_t z_t$, so $|\alpha_t| \|e_m\|_2 \le \|v_m\|_2 + \|B_t\|_2 \|z_t\|_2$. Using $|e_{t, 1}| \le \|e_t\|_2$ and $|v_{t, 1}| \le |\alpha_t| |e_{t, 1}| + \|z_t\|_2$,
$$
\frac{|v_{t, 1}|}{\|v_m\|_2}
\le \frac{|e_{t, 1}|}{\|e_m\|_2} + \frac{\|B_t\|_2}{\|e_m\|_2} \frac{|e_{t, 1}| \|z_t\|_2}{\|v_m\|_2} + \frac{\|z_t\|_2}{\|v_m\|_2}
\le \frac{|e_{t, 1}|}{\|e_m\|_2} + \frac{b^t \|u_0\|_2}{v_{\min}} \left(\frac{\|B_t\|_2}{\|e_m\|_2} + \frac{1}{\|e_t\|_2}\right).
$$
For $t = m - 1$, $v_{m, 2} = v_{m-1, 1}$, so $|v_{m-1, 1}| \le \|v_m\|_2$. Finally, for $\eta = F^m \circ \beta$ at $t_0$, we have $(F^t \circ \beta)'(t_0) = \varepsilon_Y v_t$, $|w_0| = |\beta'(t_0) \times \beta''(t_0)| \le \|\beta'(t_0)\|_2 \|\beta''(t_0)\|_2 \le \varepsilon_Y^2$, and $\|\eta'(t_0)\|_2 = \varepsilon_Y \|v_m\|_2 \ge v_{\min} \varepsilon_Y$. Applying Lemma 4.1(2) and dividing by $\varepsilon_Y^3 \|v_m\|_2^3$ yields
$$
\kappa_\eta(t_0) \le \frac{b^m \varepsilon_Y^2 + 2 \varepsilon_Y^3 \sum_{t=0}^{m-1} b^{m-1-t} |v_{t, 1}|^3}{\varepsilon_Y^3 \|v_m\|_2^3}
\le \frac{b^m}{v_{\min}^3 \varepsilon_Y} + 2 \sum_{t=0}^{m-1} b^{m-1-t} r_t^3. \quad \square
$$

*(Note on `eval_sub_cone`: when $e_t = \sigma_t \rho_t u_t$ is tracked by Lemma 4.3 with $\rho_{j+1} \ge \rho_j \underline{\phi}_j$, we have $\rho_t / \rho_m \le (\prod_{j=t}^{m-1} \underline{\phi}_j)^{-1}$, so $|e_{t, 1}| / \|e_m\|_2 \le \operatorname{mag}(u_{t, 1}) / (\underline{u}_m \prod_{j=t}^{m-1} \underline{\phi}_j)$. Also $B_t$ satisfies $B_m = I_2$ and $B_t = B_{t+1} DF(F^t(p))$, and $\|B_t\|_2 \le \|B_t\|_F$.)*

---

## 5. The two-state $(Y, G)$ curve system and strong induction

Fix integer parameters $L_Y, L_H, L_d, L_\varepsilon, t_{\mathrm{drop}} \ge 0$ and $m_Y, k_{\min}, k_{\max}, K_1 \ge 1$ (with $k_{\min} \le k_{\max}$), and set (writing $H$ for the column width in this section, as the Hénon map does not appear here)
$$
h_Y = 2^{-L_Y}, \quad H = 2^{-L_H}, \quad G_H = 2^{L_H + 2}, \quad
\delta = 2^{-L_d}, \quad M_s = 2^{L_d + 1}, \quad h_y = \delta H = 2^{-(L_H + L_d)},
$$
$$
\varepsilon_Y = 2^{-L_\varepsilon}, \quad c_- = \frac{1}{2}, \quad
K_0 = \frac{1}{c_-^2 \varepsilon_Y} = \frac{4}{\varepsilon_Y} = 2^{L_\varepsilon + 2},
$$
with $1 \le K_1 \le K_0$. For each $i_x \in \{0, \dots, G_H - 1\}$, write $J_{i_x} = I_{i_x}^{(L_H)} = [u_a(i_x), u_b(i_x)]$ and $u_m(i_x) = u_a(i_x) + H/2$. For each $i_c \in \{0, \dots, M_s\}$, write $m_c(i_c) = -1 + i_c \delta$.

**Definition 5.1 (Admissible $Y$-curves and $G$-curves).**
- For each $i \in \{0, \dots, N_Y - 1\}$, a curve $\beta \in \mathcal{Y}_i$ is a $C^2$ map $\beta : I \to \mathcal{U}$ on a nondegenerate compact interval $I = [t_a, t_b]$ with $0 < |I| := t_b - t_a \le 1$, $\beta((t_a + t_b)/2) \in B_i$, and $\|\beta'(t)\|_2 \le \varepsilon_Y$, $\|\beta''(t)\|_2 \le \varepsilon_Y$ for all $t \in I$. Note that for every $t \in I$, $\|\beta(t) - \beta((t_a + t_b)/2)\|_2 \le \varepsilon_Y |I| / 2 \le \varepsilon_Y / 2$, so $\beta(I) \subset B_i^+ \cap \mathcal{U}$, where $B_i^+ = B_i + [-\varepsilon_Y/2, \varepsilon_Y/2]^2$ is the closed square of half-side $r_Y = (h_Y + \varepsilon_Y)/2$ concentric with $B_i$.
- A *$G$-cell* is a tuple $C = (\tau, \mathrm{ax}, i_x, i_c, i_b)$ with $\tau \in \{0, 1\}$, $\mathrm{ax} \in \{0, 1\}$, $0 \le i_x < G_H$, $0 \le i_c \le M_s$, and $i_b \in \mathbb{Z}$. A curve $\alpha \in \mathcal{G}_C$ is a $C^2$ graph over a nondegenerate compact subinterval $J \subset J_{i_x}$, namely $\alpha(u) = (u, f(u))$ if $\mathrm{ax} = 0$ and $\alpha(u) = (f(u), u)$ if $\mathrm{ax} = 1$, where $f \in C^2(J, \mathbb{R})$ satisfies, for all $u \in J$:
  1. $\alpha(u) \in \mathcal{U}$;
  2. $f'(u) \in [m_c(i_c) - \delta,\, m_c(i_c) + \delta]$;
  3. $r(u) := f(u) - m_c(i_c)(u - u_m(i_x)) \in [i_b h_y - h_y,\, i_b h_y + h_y]$;
  4. $\kappa_\alpha(u) \le K_\tau$ (where $K_\tau = K_1$ if $\tau = 1$ and $K_0$ if $\tau = 0$).

**Lemma 5.2 (Midpoint-anchor intercept assignment).** *Let $J = [u_1, u_2] \subset J_{i_x}$ be a nonempty compact interval and let $f \in C^2(J, \mathbb{R})$ satisfy $f'(u) \in [m_c(i_c) - \delta, m_c(i_c) + \delta]$ and $r(u) := f(u) - m_c(i_c)(u - u_m(i_x)) \in [\underline{r}, \overline{r}]$ for all $u \in J$.*
1. *If $[\underline{r}, \overline{r}] \subset [b_m h_y - h_y, b_m h_y + h_y]$ for an integer $b_m$, then $r(J) \subset [b_m h_y - h_y, b_m h_y + h_y]$.*
2. *If integers $b_0 \le b_1$ satisfy $(b_0 - \frac{1}{2}) h_y \le \underline{r}$ and $\overline{r} \le (b_1 + \frac{1}{2}) h_y$, then there exists $i_b \in \{b_0, \dots, b_1\}$ such that $r(J) \subset [i_b h_y - h_y, i_b h_y + h_y]$.*

*Proof.* Part (1) is immediate. For (2), let $u_* = (u_1 + u_2)/2 \in J$. Since $r(u_*) \in [(b_0 - \frac{1}{2}) h_y, (b_1 + \frac{1}{2}) h_y] = \bigcup_{i_b = b_0}^{b_1} [(i_b - \frac{1}{2}) h_y, (i_b + \frac{1}{2}) h_y]$, there exists $i_b \in \{b_0, \dots, b_1\}$ with $|r(u_*) - i_b h_y| \le h_y / 2$. For every $u \in J$, $|u - u_*| \le (u_2 - u_1)/2 \le H/2$ and $|r'| = |f' - m_c(i_c)| \le \delta$, so by the mean value theorem $|r(u) - r(u_*)| \le \delta H / 2 = h_y / 2$. By the triangle inequality, $|r(u) - i_b h_y| \le h_y$. $\square$

We also note the *rescaling-and-splitting rule* for $Y$-curves: if $\gamma : [a_0, b_0] \to \mathcal{U}$ ($a_0 < b_0$) is $C^2$ and $\mu > 0$ satisfies $\|\gamma'\|_2 \le \mu \varepsilon_Y$ and $\|\gamma''\|_2 \le \mu^2 \varepsilon_Y$ on $[a_0, b_0]$, put $L_I = \mu (b_0 - a_0)$ and $K = \lfloor L_I \rfloor + 1 \ge 1$. Splitting $[0, L_I]$ into $K$ equal closed subintervals $I_1, \dots, I_K$ of length $L_I / K < 1$ and setting $\beta_r(\tau) = \gamma(a_0 + \tau / \mu)$ on $I_r$, each $\beta_r$ satisfies $\|\beta_r'\|_2 \le \varepsilon_Y$, $\|\beta_r''\|_2 \le \varepsilon_Y$, $\beta_r(I_r) \subset \gamma([a_0, b_0]) \subset \mathcal{U}$, $\sum_{r=1}^K |I_r| = L_I$, and for every $q \ge 0$, $\operatorname{len}(F^q \circ \gamma) = \sum_{r=1}^K \operatorname{len}(F^q \circ \beta_r)$ (by the affine substitution $t = a_0 + \tau / \mu$). Moreover, $K \le 1 + L_I$, and if $L_I \le \overline{L}$ then $K \le \lfloor \overline{L} \rfloor + 1$.

**Lemma 5.3 (Two-threshold $C^2$ hysteresis and $Y$-node decomposition).** *Let $\mathcal{C}$ be a finite set of $G$-cells, let $V_N, V_L : \{0, \dots, N_Y - 1\} \to (0, \infty)$ and $V_G : \mathcal{C} \to (0, \infty)$, and let $q \ge 0$ and $A > 0$ be such that*
$$
\operatorname{len}(F^q \circ \tilde{\beta}) \le A \big(V_N(j) + V_L(j) |\tilde{I}|\big) \quad (\forall j,\, \tilde{\beta} \in \mathcal{Y}_j), \qquad
\operatorname{len}(F^q \circ \alpha) \le A V_G(C) \quad (\forall C \in \mathcal{C},\, \alpha \in \mathcal{G}_C).
$$
*Fix $i \in \{0, \dots, N_Y - 1\}$, and suppose $L_1, L_2 \ge 0$ and $\lambda \ge 1$ satisfy $\|DF^{m_Y}(p)\|_2 \le L_1$, $\|D^2 F^{m_Y}(p)(v, v)\|_2 \le L_2 \|v\|_2^2$ for all $p \in B_i^+$ and $v \in \mathbb{R}^2$, and $\lambda^2 \ge L_1 + L_2 \varepsilon_Y$. Let $T_i \subset \{0, \dots, N_Y - 1\}$ be nonempty and contain every $j$ such that $B_j$ meets $F^{m_Y}(B_i^+ \cap \mathcal{U})$, and set $\overline{V}_N = \max_{j \in T_i} V_N(j)$, $\overline{V}_L = \max_{j \in T_i} V_L(j)$. Let $\beta : I \to \mathcal{U}$ lie in $\mathcal{Y}_i$ and put $\eta = F^{m_Y} \circ \beta$.*
1. *(All-slow bound.) For any $\tilde{\lambda} \ge \max(\lambda, L_1)$,*
   $$
   \operatorname{len}(F^q \circ \eta) \le A \Big(\overline{V}_N + \tilde{\lambda}(\overline{V}_N + \overline{V}_L) |I|\Big).
   $$
2. *(Hysteresis bound.) Suppose there exist $B \ge 0$ and $C_{\mathrm{fast}} \ge 0$ such that for every nondegenerate compact subinterval $K \subset I$ on which $\|\eta'(t)\|_2 \ge c_- \lambda \varepsilon_Y$ everywhere, $\operatorname{len}(F^q \circ \eta|_K) \le A (B + C_{\mathrm{fast}} |K|)$. Then*
   $$
   \operatorname{len}(F^q \circ \eta) \le A \left[\max(\overline{V}_N, B) + \max\!\left(\lambda(\overline{V}_N + \overline{V}_L),\; \frac{\lambda}{1 - c_-} \max\!\left(\frac{\overline{V}_N + B}{2},\, B\right) + C_{\mathrm{fast}}\right) |I|\right].
   $$
3. *(Column-threshold fast-piece bound.) Suppose $g_{\mathrm{ax}} \in \{0, 1\}$ is such that on every nondegenerate compact subinterval $K \subset I$ with $\|\eta'\|_2 \ge c_- \lambda \varepsilon_Y$, the coordinate $u(t) = \pi_{g_{\mathrm{ax}}}(\eta(t))$ satisfies $u'(t) \ne 0$ for all $t \in K$. Suppose further that for each column $c \in \{0, \dots, G_H - 1\}$ there is a number $v_c \ge 0$ (with $v_c = 0$ for $c$ outside a finite set $\mathcal{K}_i$ containing every column $c$ whose interval $J_c$ meets $\pi_{g_{\mathrm{ax}}}(F^{m_Y}(B_i^+ \cap \mathcal{U}))$) such that whenever $K_c := \{t \in K : u(t) \in J_c\}$ is nondegenerate, $\operatorname{len}(F^q \circ \eta|_{K_c}) \le A v_c$. Then for every $V_b \ge 0$, setting $S_G = \sum_{c \in \mathcal{K}_i} v_c$, the hypothesis of (2) holds with*
   $$
   B = \min\!\left(S_G,\; 2 V_b + \sum_{c \in \mathcal{K}_i} \max(v_c - V_b, 0)\right), \qquad
   C_{\mathrm{fast}} = \frac{L_1 \varepsilon_Y}{H} V_b.
   $$
   *(In particular, $V_b = 0$ gives $B = S_G$, $C_{\mathrm{fast}} = 0$.) Moreover, on every such $K$, $\kappa_\eta(t) \le K_0$ for all $t \in K$.*

*Proof.* By Lemma 2.3 and Definition 5.1, $\eta(I) \subset F^{m_Y}(B_i^+ \cap \mathcal{U}) \subset \mathcal{U}$, so every point of $\eta(I)$ belongs to $B_j$ for some $j \in T_i$. By the chain rule, for all $t \in I$,
$$
\|\eta'(t)\|_2 \le L_1 \varepsilon_Y, \qquad
\|\eta''(t)\|_2 \le L_1 \|\beta''(t)\|_2 + L_2 \|\beta'(t)\|_2^2 \le (L_1 + L_2 \varepsilon_Y) \varepsilon_Y \le \lambda^2 \varepsilon_Y.
$$
For (1), since $\|\eta'\|_2 \le \tilde{\lambda} \varepsilon_Y$ and $\|\eta''\|_2 \le \tilde{\lambda}^2 \varepsilon_Y$, the rescaling-and-splitting rule with $\mu = \tilde{\lambda}$ gives $K \le 1 + \tilde{\lambda} |I|$ curves in $\bigcup_{j \in T_i} \mathcal{Y}_j$ of total parameter length $\tilde{\lambda} |I|$, so $\operatorname{len}(F^q \circ \eta) \le A (K \overline{V}_N + \tilde{\lambda} |I| \overline{V}_L) \le A (\overline{V}_N + \tilde{\lambda}(\overline{V}_N + \overline{V}_L) |I|)$.

For (2), write $I = [t_a, t_b]$ with $t_a < t_b$. Put $v_- = c_- \lambda \varepsilon_Y$ and $v_+ = \lambda \varepsilon_Y$. For all $s, t \in I$,
$$
\big|\|\eta'(t)\|_2 - \|\eta'(s)\|_2\big| \le \|\eta'(t) - \eta'(s)\|_2 = \left\|\int_s^t \eta''(\tau)\, d\tau\right\|_2 \le \lambda^2 \varepsilon_Y |t - s|.
$$
Let $O = \{t \in I : \|\eta'(t)\|_2 > v_-\}$ (relatively open in $I$), and let $\mathcal{J}$ be the set of connected components $J$ of $O$ satisfying $\sup_{t \in J} \|\eta'(t)\|_2 > v_+$.

*Case 1: $\mathcal{J} = \{I\}$.* Then $\|\eta'\|_2 > v_-$ on $I$, so $\operatorname{len}(F^q \circ \eta) \le A(B + C_{\mathrm{fast}} |I|)$, which is at most the claimed right-hand side since $\overline{V}_N, B \ge 0$.

*Case 2: $\mathcal{J} \ne \{I\}$.* Each $J \in \mathcal{J}$ is a relatively open proper subinterval of $I$ containing some $t_* \in J$ with $\|\eta'(t_*)\|_2 > v_+$. Any endpoint $e$ of $J$ not lying in $J$ belongs to $I \setminus O$, so $\|\eta'(e)\|_2 = v_-$ by continuity, and the Lipschitz estimate gives $|t_* - e| \ge (v_+ - v_-) / (\lambda^2 \varepsilon_Y) = (1 - c_-) / \lambda$. Thus:
- if $J = (s_1, s_2)$ contains neither $t_a$ nor $t_b$ (an *interior* component), $|J| = (t_* - s_1) + (s_2 - t_*) \ge 2(1 - c_-)/\lambda$;
- if $J = [t_a, s_2)$ or $J = (s_1, t_b]$ (a *boundary* component), $|J| \ge (1 - c_-)/\lambda$.

Since the intervals in $\mathcal{J}$ are pairwise disjoint inside $I$, $\mathcal{J}$ is finite. Let $q_{\mathrm{int}}$ and $q_{\mathrm{bd}} \in \{0, 1, 2\}$ be the numbers of interior and boundary components, and put $L_F = \sum_{J \in \mathcal{J}} |J|$. Then $2 q_{\mathrm{int}} + q_{\mathrm{bd}} \le \frac{\lambda}{1 - c_-} L_F$. Removing the $q_{\mathrm{bd}}$ boundary components from $I$ leaves a nonempty compact interval $[a', b']$ (since $J \ne I$ for each $J \in \mathcal{J}$ and the boundary components are disjoint), and removing the $q_{\mathrm{int}}$ pairwise disjoint open interior components from $[a', b']$ leaves $p = q_{\mathrm{int}} + 1$ pairwise disjoint compact intervals $S_1, \dots, S_p$ (possibly singletons), with $L_S := \sum_{r=1}^p |S_r| = |I| - L_F$. Every $t \in S_r$ satisfies $\|\eta'(t)\|_2 \le v_+ = \lambda \varepsilon_Y$ (if $t \notin O$, $\|\eta'(t)\|_2 \le v_- < v_+$; if $t \in O$, its component in $O$ is not in $\mathcal{J}$). For each $S_r$, if $|S_r| = 0$ then $\operatorname{len}(F^q \circ \eta|_{S_r}) = 0 \le A \overline{V}_N$; if $|S_r| > 0$, applying the rescaling-and-splitting rule with $\mu = \lambda$ gives $\operatorname{len}(F^q \circ \eta|_{S_r}) \le A(\overline{V}_N + \lambda(\overline{V}_N + \overline{V}_L) |S_r|)$. For each $J \in \mathcal{J}$, its closure $\overline{J}$ is nondegenerate with $\|\eta'\|_2 \ge v_-$ everywhere by continuity, so $\operatorname{len}(F^q \circ \eta|_{\overline{J}}) \le A(B + C_{\mathrm{fast}} |J|)$. Since the closures $\overline{J}$ and the intervals $S_r$ cover $I$ with pairwise disjoint interiors,
$$
\frac{1}{A} \operatorname{len}(F^q \circ \eta)
\le \overline{V}_N + \lambda(\overline{V}_N + \overline{V}_L) L_S + q_{\mathrm{int}}(\overline{V}_N + B) + q_{\mathrm{bd}} B + C_{\mathrm{fast}} L_F.
$$
Using $q_{\mathrm{int}}(\overline{V}_N + B) + q_{\mathrm{bd}} B \le (2 q_{\mathrm{int}} + q_{\mathrm{bd}}) \max\!\big(\frac{\overline{V}_N + B}{2}, B\big) \le \frac{\lambda}{1 - c_-} \max\!\big(\frac{\overline{V}_N + B}{2}, B\big) L_F$ and $L_S + L_F = |I|$ yields (2).

For (3), on $K$ we have $\kappa_\eta(t) \le \|\eta''(t)\|_2 / \|\eta'(t)\|_2^2 \le (\lambda^2 \varepsilon_Y) / (c_-^2 \lambda^2 \varepsilon_Y^2) = K_0$. Since $u'$ is continuous and nowhere zero on $K$, $u$ is strictly monotone and maps $K$ diffeomorphically onto a compact interval $[u_1, u_2] \subset [-2, 2]$ (as $\eta(K) \subset \mathcal{U} \subset [-2, 2]^2$) with $0 < u_2 - u_1 = \int_K |u'(t)|\, dt \le L_1 \varepsilon_Y |K|$. Let $\mathcal{S} \subset \mathcal{K}_i$ be the set of columns $c$ for which $K_c = u^{-1}(J_c)$ is nondegenerate, i.e., $[u_1, u_2] \cap J_c$ has positive length. Writing $c_0 = \min \mathcal{S}$ and $c_1 = \max \mathcal{S}$, we have $u_1 < u_b(c_0)$ and $u_2 > u_a(c_1)$, so $u_2 - u_1 > (c_1 - c_0 - 1) H$, whence $\# \mathcal{S} \le c_1 - c_0 + 1 < 2 + (u_2 - u_1)/H \le 2 + \frac{L_1 \varepsilon_Y}{H} |K|$. The intervals $\{K_c : c \in \mathcal{S}\}$ cover $K$ with pairwise disjoint interiors, so $\frac{1}{A} \operatorname{len}(F^q \circ \eta|_K) \le \sum_{c \in \mathcal{S}} v_c$. This sum is at most $S_G \le S_G + C_{\mathrm{fast}} |K|$, and using $v_c \le V_b + \max(v_c - V_b, 0)$ it is also at most
$$
(\# \mathcal{S}) V_b + \sum_{c \in \mathcal{S}} \max(v_c - V_b, 0)
\le 2 V_b + \sum_{c \in \mathcal{K}_i} \max(v_c - V_b, 0) + \frac{L_1 \varepsilon_Y}{H} V_b |K|. \quad \square
$$

*Verification of the $Y$-node column costs $v_c$ in `verify_henon.cpp`.* For each $i$, let $(c_x, c_y)$ be the center of $B_i$, pick any vector $v_1 = (v_{1, x}, v_{1, y})$ with $\|v_1\|_2^2 \ge \nu > 0$, put $v_2 = (-v_{1, y}, v_{1, x})$, and set $r_1 \ge r_Y (|v_{1, x}| + |v_{1, y}|) / \nu$. Every $d \in [-r_Y, r_Y]^2$ equals $\xi_1 v_1 + \xi_2 v_2$ with $|\xi_1|, |\xi_2| \le r_1$ (by the orthogonal decomposition of Lemma 4.2(2)). Thus any family of affine sets $Q_s$ enclosing the strips $\{(c_x, c_y) + \xi_1 v_1 + \xi_2 v_2 : \xi_1 \in [a_s, b_s],\, \xi_2 \in [-r_1, r_1]\}$ whose intervals $[a_s, b_s]$ cover $[-r_1, r_1]$ covers $B_i^+$. Strips whose axis-aligned hull is disjoint from $\mathcal{U}$ cannot contain any point of $\beta(I) \subset \mathcal{U}$ and are discarded. On a non-all-slow node, Lemma 4.4(1)–(2) is applied to each retained strip $Q_s$ with $v_{\min} \le c_- \lambda$, and the global-axis selection checks $|\eta'_{1-g_{\mathrm{ax}}} / \eta'_{g_{\mathrm{ax}}}| \le 4$ on every retained $Q_s$ (requiring the slope interval to exclude $0$ whenever inverting from axis $1 - g_{\mathrm{ax}}$), so $\eta'_{g_{\mathrm{ax}}}(t) \ne 0$ for all $t \in K$. For each column $c$ and any subinterval $[u_1, u_2] \subset J_c$ treated by `emit_sub`, let $K' = \{t \in K : u(t) \in [u_1, u_2]\}$ (a compact interval, since $u$ is strictly monotone) and let $\mathcal{H}$ be the retained strips whose image $g_{\mathrm{ax}}$-hull meets $[u_1, u_2]$. Every $t \in K'$ has $\beta(t) \in Q_s$ for some $s \in \mathcal{H}$.
- *Direct branch:* If the slope hull $M_{\mathcal{H}}$ lies in $[m_c(i_c) - \delta, m_c(i_c) + \delta]$, then reparametrizing $\eta|_{K'}$ by $u$ (a $C^2$ diffeomorphism when $K'$ is nondegenerate) yields a $C^2$ graph over $u(K') \subset J_c$ with curvature at most $\max_{s \in \mathcal{H}} \kappa_s \le K_\tau$ (by Lemmas 4.1(1), 4.4(2), and 5.3(3)), and intercept in the hull of `r_in_col` over $s \in \mathcal{H}$ (Lemma 4.2(3)). By Lemma 5.2, it belongs to $\mathcal{G}_{(\tau, g_{\mathrm{ax}}, c, i_c, i_b)}$ for some $i_b \in [b_0, b_1]$, costing at most $A \max_{b_0 \le i_b \le b_1} V_G(\tau, g_{\mathrm{ax}}, c, i_c, i_b)$.
- *Cross-axis branch:* If $0 \notin M_{\mathcal{H}}$ and $1 / M_{\mathcal{H}} \subset [m_c(i_c') - \delta, m_c(i_c') + \delta]$, then the other coordinate $v(t) = \pi_{1 - g_{\mathrm{ax}}}(\eta(t))$ also has $v'(t) \ne 0$ on $K'$, hence is strictly monotone on $K'$. Slicing $K'$ by the columns $J_{c'}$ of axis $1 - g_{\mathrm{ax}}$ and applying the direct-branch argument to each $c'$ bounds $\operatorname{len}(F^q \circ \eta|_{K'})$ by the sum of the resulting group maxima.
- *Bisection branch:* Splitting $[u_1, u_2]$ at its midpoint $u_{\mathrm{mid}}$ splits $K'$ into two compact subintervals with disjoint interiors, summing their bounds. All group maxima emitted for a single column $c$ (across cross-axis and bisection branches) are summed upward into a single column cost $v_c$ (marked by `tag = 1` on the first group of column $c$ and `tag = 0` on subsequent groups).
- *Fallback:* If no global axis $g_{\mathrm{ax}}$ exists or `emit_sub` fails on any column, the node is marked all-slow with $\lambda$ replaced by $\max(\lambda, L_1)$, falling under Lemma 5.3(1). (In the certified run, this fallback occurs 0 times.)

**Lemma 5.4 ($G$-node decomposition and delayed $F^t$ drop).** *Let $C = (\tau, \mathrm{ax}, i_x, i_c, i_b)$ be a $G$-cell, put $m_c = m_c(i_c)$, $r_b = i_b h_y$, $u_m = u_m(i_x)$, $\overline{v}_0 \ge \sqrt{1 + \max(|m_c - \delta|, |m_c + \delta|)^2}$, and $A_0 \ge K_\tau \overline{v}_0^3$. Let $\alpha : J \to \mathcal{U}$ lie in $\mathcal{G}_C$.*
1. *(Leaf enclosure.) For every subinterval $[s_0, s_1] \subset J_{i_x}$ with $s_m \in [s_0, s_1]$ and $s_h \ge \max(s_m - s_0, s_1 - s_m)$, every $u \in J \cap [s_0, s_1]$ satisfies $u = s_m + q_1 s_h$ and $f(u) = r_b + m_c(s_m - u_m) + q_1 (m_c s_h) + q_2 h_y$ for some $q_1, q_2 \in [-1, 1]$, as well as $\|\alpha'(u)\|_2 \le \overline{v}_0$ and $|f''(u)| = |\alpha'(u) \times \alpha''(u)| \le A_0$. If the resulting affine set $Q$ is disjoint from $\mathcal{U}$, then $J \cap [s_0, s_1] = \emptyset$.*
2. *(Good-run column packing.) Let $[s_0^{(0)}, s_1^{(0)}], \dots, [s_0^{(r-1)}, s_1^{(r-1)}]$ be contiguous subintervals ($s_0^{(j)} = s_1^{(j-1)}$) of $J_{i_x}$ with union $R$. Suppose that for a fixed $k \ge 1$, $o \in \{0, 1\}$, and $\sigma \in \{+1, -1\}$, on each leaf $j$ and every $u \in J \cap [s_0^{(j)}, s_1^{(j)}]$, the curve $\eta = F^k \circ \alpha$ satisfies $\eta(u) \in \llbracket \mathcal{A}_j \rrbracket$, $\sigma \pi_o(\eta'(u)) > 0$, $\pi_{1-o}(\eta'(u)) / \pi_o(\eta'(u)) \in M_j$, and $\kappa_\eta(u) \le \kappa_j \le K_0$. For each column $c \in \{0, \dots, G_H - 1\}$, let $j_1 < j_2 < \dots < j_p$ be an increasing list of indices containing every $j$ whose $\pi_o(\llbracket \mathcal{A}_j \rrbracket)$ meets $J_c$, and partition this ordered list into contiguous blocks $G_1, \dots, G_d$. For each block $G_\ell$, let $G_\ell' = \{j \in G_\ell : \pi_o(\llbracket \mathcal{A}_j \rrbracket) \cap J_c \ne \emptyset\}$; suppose that whenever $G_\ell' \ne \emptyset$, we have $\bigcup_{j \in G_\ell'} M_j \subset [m_c(i_{c, \ell}) - \delta, m_c(i_{c, \ell}) + \delta]$, $\max_{j \in G_\ell'} \kappa_j \le K_{\tau_\ell}$, and $[b_{0, \ell}, b_{1, \ell}]$ satisfies Lemma 5.2 for the hull of $v - m_c(i_{c, \ell})(u' - u_m(c))$ over $\bigcup_{j \in G_\ell'} (\llbracket \mathcal{A}_j \rrbracket \cap \{\pi_o \in J_c\})$. Then for every $q \ge 0$, $\operatorname{len}(F^q \circ \eta|_{J \cap R})$ is bounded above by the sum, over all $c$ and all blocks $G_\ell$ with $G_\ell' \ne \emptyset$ (and nondegenerate curve piece), of $\operatorname{len}(F^q \circ \tilde{\alpha}_{c, \ell})$ for some $\tilde{\alpha}_{c, \ell} \in \mathcal{G}_{(\tau_\ell, o, c, i_{c, \ell}, i_b)}$ with $i_b \in [b_{0, \ell}, b_{1, \ell}]$.*
3. *(Bad-run conversion at $t = 0$.) Let $R = [b_{u, 0}, b_{u, 1}] \subset J_{i_x}$ have $J_R := J \cap R$ nondegenerate. Put $\mu_0 \ge \max(\varepsilon_Y^{-1}, \sqrt{K_\tau / \varepsilon_Y})$ and $\overline{L}_0 \ge \overline{v}_0 (b_{u, 1} - b_{u, 0}) \mu_0$. Then $\alpha|_{J_R}$ decomposes (preserving $\operatorname{len}(F^q \circ \cdot)$ for all $q \ge 0$) into at most $\lfloor \overline{L}_0 \rfloor + 1$ curves in $\mathcal{Y}$ of total parameter length at most $\overline{L}_0$, each with midpoint in $\alpha(J_R) \subset \mathcal{U}$.*
4. *(Delayed $F^t$ drop, $t \ge 1$.) For $u \in J_R$, put $q_m = f'(u) - m_c \in [-\delta, \delta]$ and $q_a = f''(u) \in [-A_0, A_0]$. Set $(e_0, f_0) = ((1, m_c), (0, 1))$ if $\mathrm{ax} = 0$ and $((m_c, 1), (1, 0))$ if $\mathrm{ax} = 1$, and $c_0 = (0, 0)$. Define recursively, with $x_s = \pi_0(F^s(\alpha(u)))$ and $v_s = e_s + q_m f_s$,*
   $$
   e_{s+1} = (-2 x_s e_{s, 1} + b e_{s, 2},\; e_{s, 1}), \quad
   f_{s+1} = (-2 x_s f_{s, 1} + b f_{s, 2},\; f_{s, 1}), \quad
   c_{s+1} = (-2 x_s c_{s, 1} + b c_{s, 2} - 2 v_{s, 1}^2,\; c_{s, 1}).
   $$
   *Then $(F^s \circ \alpha)'(u) = e_s + q_m f_s$ and $(F^s \circ \alpha)''(u) = q_a f_s + c_s$ for all $s \ge 0$. If $M_1 \ge \sup_{u \in J_R} \|(F^t \circ \alpha)'(u)\|_2$, $M_2 \ge \sup_{u \in J_R} \|(F^t \circ \alpha)''(u)\|_2$, $\mu_t \ge \max(1, M_1 / \varepsilon_Y, \sqrt{M_2 / \varepsilon_Y})$, and $\overline{L}_t \ge \mu_t (b_{u, 1} - b_{u, 0})$, then $(F^t \circ \alpha)|_{J_R}$ decomposes (preserving $\operatorname{len}(F^q \circ \cdot)$ for all $q \ge 0$) into at most $\lfloor \overline{L}_t \rfloor + 1$ curves in $\mathcal{Y}$ of total parameter length at most $\overline{L}_t$, each with midpoint in $F^t(\alpha(J_R)) \subset \mathcal{U}$.*

*Proof.* For (1), $f(u) = m_c(u - u_m) + r(u)$ with $r(u) = r_b + q_2 h_y$, $q_2 \in [-1, 1]$, and $u - u_m = (s_m - u_m) + q_1 s_h$. Also $\|\alpha'(u)\|_2 = \sqrt{1 + f'(u)^2} \le \overline{v}_0$ and $|\alpha'(u) \times \alpha''(u)| = |f''(u)| = \kappa_\alpha(u) \|\alpha'(u)\|_2^3 \le K_\tau \overline{v}_0^3 \le A_0$. Since $\alpha(J) \subset \mathcal{U}$, $\llbracket Q \rrbracket \cap \mathcal{U} = \emptyset$ implies $J \cap [s_0, s_1] = \emptyset$.

For (2), if $J_R := J \cap R$ has at most one point, the length is $0$. Otherwise $J_R$ is a compact interval on which $u'(u) := \pi_o(\eta(u))$ is $C^2$ with $\sigma \frac{du'}{du} > 0$ everywhere, so $u'$ is strictly monotone and maps $J_R$ into $[-2, 2]$ (as $\eta(J_R) \subset \mathcal{U} \subset [-2, 2]^2$). Thus for each column $c$, $J_c' := \{u \in J_R : u'(u) \in J_c\}$ is a (possibly empty) compact interval, and the nondegenerate $J_c'$ cover $J_R$ with pairwise disjoint interiors. For each block $G_\ell = \{j_a, \dots, j_b\}$, set $W_\ell = [s_0^{(j_a)}, s_1^{(j_b)}]$ and $J_{c, \ell}' = J_c' \cap W_\ell$. Every $u \in J_c'$ belongs to some leaf $j$ with $\pi_o(\llbracket \mathcal{A}_j \rrbracket) \cap J_c \ne \emptyset$, hence to some $j \in \{j_1, \dots, j_p\}$; therefore the compact intervals $J_{c, 1}', \dots, J_{c, d}'$ cover $J_c'$ and have pairwise disjoint interiors (since $j_b < j_{b+1}$ implies $s_1^{(j_b)} \le s_0^{(j_{b+1})}$). Moreover, every $u \in J_{c, \ell}'$ lies in some leaf $j$ with $j_a \le j \le j_b$ and $\eta(u) \in \llbracket \mathcal{A}_j \rrbracket \cap \{\pi_o \in J_c\}$, so necessarily $j \in G_\ell'$ (note that if $u$ is a shared endpoint of two leaves, at least one has $j_a \le j \le j_b$ and its image enclosure $\llbracket \mathcal{A}_j \rrbracket$ contains $\eta(u)$, so that leaf meets $J_c$ and lies in $G_\ell'$; in particular $J_{c, \ell}' = \emptyset$ whenever $G_\ell' = \emptyset$). Whenever $J_{c, \ell}'$ is nondegenerate, reparametrizing $\eta|_{J_{c, \ell}'}$ by the $C^2$ diffeomorphism $u'$ produces a $C^2$ graph $\tilde{\alpha}_{c, \ell}$ over $u'(J_{c, \ell}') \subset J_c$ with $\operatorname{len}(F^q \circ \tilde{\alpha}_{c, \ell}) = \operatorname{len}(F^q \circ \eta|_{J_{c, \ell}'})$, slope in $\bigcup_{j \in G_\ell'} M_j \subset [m_c(i_{c, \ell}) - \delta, m_c(i_{c, \ell}) + \delta]$, curvature at most $K_{\tau_\ell}$ (Lemma 4.1(1)), and intercept in $[i_b h_y - h_y, i_b h_y + h_y]$ for some $i_b \in [b_{0, \ell}, b_{1, \ell}]$ (Lemma 5.2). (If $J_{c, \ell}'$ has at most one point, its length contribution is $0$.)

For (3), write $J_R = [u_1, u_2]$ and let $S(u) = \int_{u_1}^u \sqrt{1 + f'(\xi)^2}\, d\xi$ for $u \in J_R$. Since $f \in C^2(J_R)$ and $S'(u) \ge 1$, $S$ is a $C^2$ diffeomorphism from $J_R$ onto $[0, \ell]$, where $\ell = S(u_2) \le \overline{v}_0 (b_{u, 1} - b_{u, 0})$. The unit-speed curve $\gamma = \alpha \circ S^{-1} : [0, \ell] \to \mathcal{U}$ is $C^2$ with $\|\gamma'(s)\|_2 = 1$; differentiating $\gamma' \cdot \gamma' = 1$ gives $\gamma' \cdot \gamma'' = 0$, so $\|\gamma''(s)\|_2 = |\gamma'(s) \times \gamma''(s)| = \kappa_\gamma(s) \le K_\tau$ (Lemma 4.1(1)). Since $\mu_0 \varepsilon_Y \ge 1$ and $\mu_0^2 \varepsilon_Y \ge K_\tau$, applying the rescaling-and-splitting rule to $\gamma$ with $\mu = \mu_0$ gives $L_I = \mu_0 \ell \le \overline{L}_0$ and at most $\lfloor \overline{L}_0 \rfloor + 1$ curves in $\mathcal{Y}$ with midpoints in $\gamma([0, \ell]) = \alpha(J_R)$.

For (4), the base case $s = 0$ is $\alpha'(u) = e_0 + q_m f_0$ and $\alpha''(u) = q_a f_0$. Assuming the identities at step $s$, differentiating $F^{s+1} \circ \alpha = F \circ (F^s \circ \alpha)$ gives $(F^{s+1} \circ \alpha)'(u) = DF(F^s(\alpha(u)))(e_s + q_m f_s) = e_{s+1} + q_m f_{s+1}$ and
$$
(F^{s+1} \circ \alpha)''(u) = DF(F^s(\alpha(u)))(q_a f_s + c_s) + (-2 v_{s, 1}^2, 0) = q_a f_{s+1} + c_{s+1}.
$$
Since $F^t(\alpha(J_R)) \subset \mathcal{U}$ (Lemma 2.3), $M_1 \le \mu_t \varepsilon_Y$, and $M_2 \le \mu_t^2 \varepsilon_Y$, the rescaling-and-splitting rule applied to $(F^t \circ \alpha)|_{J_R}$ with $\mu = \mu_t$ yields $L_I = \mu_t |J_R| \le \overline{L}_t$ and the stated decomposition. $\square$

**Proposition 5.5 (Discounted Collatz–Wielandt induction).** *Let $U > 0$, let $\mathcal{C}$ be a finite set of $G$-cells closed under all $Y$-node and $G$-node transitions constructed as in Lemmas 5.3 and 5.4, and let $V_N, V_L : \{0, \dots, N_Y - 1\} \to (0, \infty)$ and $V_G : \mathcal{C} \to (0, \infty)$ be strictly positive finite weights. Put $K_* = \max(m_Y, k_{\max}, t_{\mathrm{drop}})$, and let $\overline{d}_Y \ge e^{-m_Y U}$, $\overline{d}_0 = 1$, and $\overline{d}_k \ge e^{-k U}$ for $1 \le k \le \max(k_{\max}, t_{\mathrm{drop}})$. Suppose that:*
- *(CW-$Y$): for every $i \in \{0, \dots, N_Y - 1\}$, either (all-slow, modes 0 and 1) with $\tilde{\lambda}_i = \max(\lambda_i, L_{1, i})$,*
  $$
  \overline{d}_Y \overline{V}_N < V_N(i) \quad \text{and} \quad \overline{d}_Y \tilde{\lambda}_i (\overline{V}_N + \overline{V}_L) < V_L(i),
  $$
  *or (hysteresis, modes 2 and 3) for some $V_b \ge 0$ (with $B, C_{\mathrm{fast}}$ as in Lemma 5.3(3)),*
  $$
  \overline{d}_Y \max(\overline{V}_N, B) < V_N(i) \quad \text{and} \quad
  \overline{d}_Y \max\!\left(\lambda_i(\overline{V}_N + \overline{V}_L),\; \frac{\lambda_i}{1 - c_-} \max\!\left(\frac{\overline{V}_N + B}{2},\, B\right) + C_{\mathrm{fast}}\right) < V_L(i);
  $$
- *(CW-$G$): for every $C \in \mathcal{C}$, with $J_{i_x}$ partitioned into discarded leaves (disjoint from $\mathcal{U}$), contiguous good runs producing column-block groups $(k_g, \mathcal{S}_g)$ ($1 \le k_g \le k_{\max}$, $\mathcal{S}_g \subset \mathcal{C}$), and contiguous bad runs $(t_r, \overline{N}_r, \overline{L}_r, T_r)$ ($0 \le t_r \le t_{\mathrm{drop}}$, $\overline{N}_r \ge \lfloor \overline{L}_r \rfloor + 1$, $T_r$ containing every $j$ whose $B_j$ meets $F^{t_r}$ of the run's leaf enclosures, discarding runs with $T_r = \emptyset$),*
  $$
  \sum_g \overline{d}_{k_g} \max_{C' \in \mathcal{S}_g} V_G(C')
  + \sum_r \overline{d}_{t_r} \left(\overline{N}_r \max_{j \in T_r} V_N(j) + \overline{L}_r \max_{j \in T_r} V_L(j)\right)
  < V_G(C).
  $$

*Then there exists a constant $C_{\mathrm{seg}} > 0$ such that $\operatorname{len}(F^n(\sigma)) \le C_{\mathrm{seg}} e^{U n}$ for every closed line segment $\sigma \subset S$ and every integer $n \ge 0$.*

*Proof.* Put $V_{\min} = \min\!\big(\min_i V_N(i),\, \min_{C \in \mathcal{C}} V_G(C)\big) > 0$ (finite minimum of positive numbers), $D_* = \max_{0 \le n < K_*} \sup_{p \in \mathcal{U}} \|DF^n(p)\|_2 < \infty$, and $L_{\mathrm{init}} = \max\!\big(\varepsilon_Y,\, \sqrt{1 + (1 + \delta)^2}\, H\big)$. Set $C_0 = \max(1, D_* L_{\mathrm{init}} / V_{\min})$. We prove by strong induction on $n \ge 0$ that:
$$
\begin{aligned}
\text{(a}_n\text{)}\quad & \operatorname{len}(F^n \circ \beta) \le C_0 e^{U n} \big(V_N(i) + V_L(i) |I|\big) && \forall i \in \{0, \dots, N_Y - 1\},\; \forall \beta \in \mathcal{Y}_i, \\
\text{(b}_n\text{)}\quad & \operatorname{len}(F^n \circ \alpha) \le C_0 e^{U n} V_G(C) && \forall C \in \mathcal{C},\; \forall \alpha \in \mathcal{G}_C.
\end{aligned}
$$
For $0 \le n < K_*$, every $\beta \in \mathcal{Y}_i$ has $\operatorname{len}(\beta) \le \varepsilon_Y \le L_{\mathrm{init}}$ and every $\alpha \in \mathcal{G}_C$ has $\operatorname{len}(\alpha) \le \sqrt{1 + (1 + \delta)^2}\, H \le L_{\mathrm{init}}$, so $\operatorname{len}(F^n \circ \beta)$ and $\operatorname{len}(F^n \circ \alpha)$ are at most $D_* L_{\mathrm{init}} \le C_0 V_{\min} \le C_0 e^{U n} V_{\min}$ (since $U > 0$ and $V_L(i) |I| \ge 0$).

Now let $n \ge K_*$ and assume (a$_q$) and (b$_q$) hold for all $0 \le q < n$. We prove (a$_n$) *first*. Since $1 \le m_Y \le K_* \le n$, we have $0 \le n - m_Y < n$, so (a$_{n - m_Y}$) and (b$_{n - m_Y}$) hold with $A = C_0 e^{U(n - m_Y)} \le C_0 e^{U n} \overline{d}_Y$. Applying Lemma 5.3 (part (1) in modes 0–1, parts (2)–(3) in modes 2–3) and (CW-$Y$) gives (a$_n$) for every $i$ and every $\beta \in \mathcal{Y}_i$.

With (a$_n$) now established, we prove (b$_n$). Fix $C \in \mathcal{C}$ and $\alpha \in \mathcal{G}_C$. By Lemma 5.4(1), discarded leaves miss $J$, so $\operatorname{len}(F^n \circ \alpha)$ is the sum of $\operatorname{len}(F^n \circ \alpha|_{J \cap R})$ over the contiguous good runs and bad runs. On each good run of step $k \in [1, k_{\max}]$, we have $0 \le n - k < n$; applying Lemma 5.4(2) and (b$_{n - k}$) with $e^{U(n - k)} \le e^{U n} \overline{d}_k$ bounds its contribution by $C_0 e^{U n} \sum \overline{d}_k \max_{C' \in \mathcal{S}_g} V_G(C')$. On each bad run with drop step $t_r \in [0, t_{\mathrm{drop}}]$, if $T_r = \emptyset$ then $F^{t_r}(\alpha(J \cap R)) \subset \mathcal{U}$ must be empty so $J \cap R = \emptyset$ (contribution $0$); otherwise $0 \le n - t_r \le n$, so (a$_{n - t_r}$) is already established (including $t_r = 0$, since (a$_n$) was proved above). Applying Lemma 5.4(3) (for $t_r = 0$) or Lemma 5.4(4) (for $t_r \ge 1$) and (a$_{n - t_r}$) with $e^{U(n - t_r)} \le e^{U n} \overline{d}_{t_r}$ bounds its contribution by $C_0 e^{U n} \overline{d}_{t_r} (\overline{N}_r \max_{j \in T_r} V_N(j) + \overline{L}_r \max_{j \in T_r} V_L(j))$. Summing and applying (CW-$G$) gives (b$_n$). This closes the induction.

Finally, let $\sigma = [p, q] \subset S$ be any closed line segment, of length $\ell = \|q - p\|_2 \le \operatorname{diam}(S) \le 6\sqrt{2}$ (since $S \subset [-3, 3]^2$). For $0 \le n < N_0$, $\operatorname{len}(F^n(\sigma)) \le \operatorname{diam}(S) \max_{0 \le k < N_0} \sup_{S} \|DF^k\|_2 =: C_1$. For $n \ge N_0$, if $\ell = 0$ then $\operatorname{len}(F^n(\sigma)) = 0$; otherwise parametrize $\sigma$ at unit speed $\gamma_0(s) = p + s (q - p)/\ell$ on $[0, \ell]$ (so $\|\gamma_0'\|_2 = 1$, $\gamma_0'' = 0$) and put $\gamma = F^{N_0} \circ \gamma_0$. By Lemma 2.3, $\gamma([0, \ell]) \subset F^{N_0}(S) \subset \mathcal{U}$. Let $M_1 = \sup_{S} \|DF^{N_0}\|_2 < \infty$ and $M_2 = \sup_{x \in S,\, \|v\|_2 = 1} \|D^2 F^{N_0}(x)(v, v)\|_2 < \infty$, and put $\mu = \max(1, M_1 / \varepsilon_Y, \sqrt{M_2 / \varepsilon_Y})$. Then $\|\gamma'\|_2 \le \mu \varepsilon_Y$ and $\|\gamma''\|_2 \le \mu^2 \varepsilon_Y$. The rescaling-and-splitting rule decomposes $\gamma$ into $K \le 1 + \mu \operatorname{diam}(S)$ curves in $\bigcup_i \mathcal{Y}_i$ of total parameter length $\mu \ell \le \mu \operatorname{diam}(S)$. Applying (a$_{n - N_0}$) yields
$$
\operatorname{len}(F^n(\sigma)) = \operatorname{len}(F^{n - N_0} \circ \gamma)
\le C_0 e^{U(n - N_0)} \Big((1 + \mu \operatorname{diam}(S)) \max_i V_N(i) + \mu \operatorname{diam}(S) \max_i V_L(i)\Big)
\le C_2 e^{U n},
$$
where $C_2 := C_0 \big((1 + \mu \operatorname{diam}(S)) \max_i V_N(i) + \mu \operatorname{diam}(S) \max_i V_L(i)\big) > 0$ (using $e^{-U N_0} \le 1$). Taking $C_{\mathrm{seg}} = \max(C_1, C_2)$ completes the proof. $\square$

*Proof of Theorem 1.1.* Section 7 certifies the hypotheses of Proposition 5.5 for $U = \frac{117}{250}$ (with maximum ratio $\rho_{\mathrm{hi}} \le 0.996451846640 < 1$). Proposition 5.5 supplies $C_{\mathrm{seg}} > 0$ with $\operatorname{len}(F^n(\sigma)) \le C_{\mathrm{seg}} e^{U n}$ for all closed segments $\sigma \subset S$ and all $n \ge 0$. Proposition 3.3 then gives $h_{\mathrm{top}}(F|_\Lambda) \le U$, and Lemma 2.1 gives $h_{\mathrm{top}}(H|_{\Lambda_H}) = h_{\mathrm{top}}(F|_\Lambda)$. $\square$

---

## 6. Extension to all bounded real orbits

**Lemma 6.1 (Compactness of $K_{\mathbb{R}}$).** *We have $K_{\mathbb{R}} = \bigcap_{n \in \mathbb{Z}} F^{-n}([-2, 2]^2)$. In particular, $K_{\mathbb{R}}$ is compact and nonempty, with $\Lambda \subset K_{\mathbb{R}}$ and $F(K_{\mathbb{R}}) = K_{\mathbb{R}}$.*

*Proof.* Clearly $\bigcap_{n \in \mathbb{Z}} F^{-n}([-2, 2]^2) \subset K_{\mathbb{R}}$. Conversely, let $p \in K_{\mathbb{R}}$ and write $F^n(p) = (x_n, x_{n-1})$ for $n \in \mathbb{Z}$ (since $F(x, y)_2 = x$), so $x_{n+1} = \frac{7}{5} + \frac{3}{10} x_{n-1} - x_n^2$. Put $M = \sup_{n \in \mathbb{Z}} |x_n| < \infty$. For every $n \in \mathbb{Z}$,
$$
x_n^2 = \frac{7}{5} + \frac{3}{10} x_{n-1} - x_{n+1} \le \frac{7}{5} + \frac{3}{10} M + M = \frac{13}{10} M + \frac{7}{5}.
$$
Taking the supremum over $n \in \mathbb{Z}$ gives $M^2 - \frac{13}{10} M - \frac{7}{5} = (M - 2)(M + \frac{7}{10}) \le 0$. Since $M \ge 0$, $M + \frac{7}{10} > 0$, so $M \le 2$, and thus $F^n(p) \in [-2, 2]^2$ for all $n \in \mathbb{Z}$. As an intersection of closed subsets of the compact set $[-2, 2]^2$, $K_{\mathbb{R}}$ is compact; it is nonempty and contains $\Lambda$ by Lemma 2.2, and $F(K_{\mathbb{R}}) = K_{\mathbb{R}}$ by definition. $\square$

**Lemma 6.2 (Unique bounded full orbit avoiding $\operatorname{int}(S)$).** *Setting $E_\infty = \bigcap_{n \in \mathbb{Z}} F^{-n}([-2, 2]^2 \setminus \operatorname{int}(S))$, we have $E_\infty = \{q^-\}$.*

*Proof.* By Lemma 2.2, $q^- \in (-51/32, -101/64)^2 \subset [-2, 2]^2$, $q^- \notin S$, and $F(q^-) = q^-$, so $q^- \in E_\infty$. Conversely, let $p \in E_\infty$ and write $F^n(p) = (x_n, x_{n-1}) \in [-2, 2]^2 \setminus \operatorname{int}(S)$ for all $n \in \mathbb{Z}$. Work on the dyadic grid at level $L = 6$ ($N = 64$, $G_6 = 256$, $h_6 = 1/64$). For each $n \in \mathbb{Z}$, choose one index $i_n \in \{0, \dots, 255\}$ such that $x_n \in I_{i_n}^{(6)}$. Then for every $n \in \mathbb{Z}$, $(x_n, x_{n-1}) \in B_{i_n, i_{n-1}}^{(6)}$, so $B_{i_n, i_{n-1}}^{(6)} \not\subset \operatorname{int}(S)$.

Let $\mathcal{A}_0$ be the set of all pairs $(i, j) \in \{0, \dots, 255\}^2$ for which $\min_{B_{i, j}^{(6)}} \ell_e \le 0$ for at least one $e \in \{0, 1, 2, 3\}$ (evaluated at the minimizing corner). Then $(i_n, i_{n-1}) \in \mathcal{A}_0$ for all $n \in \mathbb{Z}$. Put a directed edge $(i, j) \to (k, i)$ whenever $k \in [\max(0, k_0), \min(255, k_1)]$ under the exact integer rule of Lemma 2.3 at $N = 64$ (where $14 N^2 = 57344$, $3 N = 192$, $10 N = 640$). Since $x_{n+1} \in I_{i_{n+1}}^{(6)}$, there is a directed edge $(i_n, i_{n-1}) \to (i_{n+1}, i_n)$ for every $n \in \mathbb{Z}$. Inductively defining $\mathcal{A}_{m+1}$ as the set of vertices in $\mathcal{A}_m$ having both an outgoing edge to $\mathcal{A}_m$ and an incoming edge from $\mathcal{A}_m$, every $(i_n, i_{n-1})$ belongs to $\mathcal{A}_m$ for all $m \ge 0$. Exact integer computation (`crosscheck.py`, `check_exterior_exact`) starts with $|\mathcal{A}_0| = 26822$ and reaches the fixed point $\mathcal{A}_8 = \mathcal{A}_7 = \{(26, 26), (27, 26), (27, 27)\}$ in 8 iterations. Every surviving pair has $i \le 27$, so $x_n \le -2 + 28/64 = -25/16$ for all $n \in \mathbb{Z}$.

Also $x^- < -101/64 < -25/16$, so $-(x_n + x^-) \ge 25/8$ for all $n \in \mathbb{Z}$. Put $\delta_n = x_n - x^-$ and $D = \sup_{n \in \mathbb{Z}} |\delta_n| \le 4$. Subtracting $x^- = \frac{7}{5} + \frac{3}{10} x^- - (x^-)^2$ from $x_{n+1} = \frac{7}{5} + \frac{3}{10} x_{n-1} - x_n^2$ gives $\delta_{n+1} = \frac{3}{10} \delta_{n-1} - (x_n + x^-) \delta_n$, hence
$$
\frac{25}{8} |\delta_n| \le |x_n + x^-|\, |\delta_n| = \left|\frac{3}{10} \delta_{n-1} - \delta_{n+1}\right| \le \frac{13}{10} D.
$$
Taking the supremum over $n \in \mathbb{Z}$ yields $\frac{25}{8} D \le \frac{13}{10} D$. Since $\frac{25}{8} > \frac{13}{10}$ and $D \ge 0$, we obtain $D = 0$, so $p = (x_0, x_{-1}) = q^-$. $\square$

*Proof of Corollary 1.2.* The first two assertions are Lemmas 6.1 and 6.2. Since $\Lambda \subset S$ and $\Lambda \subset K_{\mathbb{R}}$, we have $h_{\mathrm{top}}(F|_\Lambda) \le h_{\mathrm{top}}(F|_S)$ and $h_{\mathrm{top}}(F|_\Lambda) \le h_{\mathrm{top}}(F|_{K_{\mathbb{R}}})$.

*Step 1: $h_{\mathrm{top}}(F|_S) \le h_{\mathrm{top}}(F|_\Lambda)$.* Fix $\varepsilon > 0$ and an integer $L \ge 1$. By uniform continuity of $F^0, \dots, F^{L-1}$ on the compact set $S$, choose $\eta > 0$ such that $x, y \in S$ and $\|x - y\|_2 < \eta$ imply $d_L(x, y) < \varepsilon / 4$. Let $W = \{x \in \mathbb{R}^2 : \operatorname{dist}(x, \Lambda) < \eta\}$ (open). The compact sets $F^R(S) \setminus W$ ($R \ge 1$) are decreasing and have intersection $\Lambda \setminus W = \emptyset$, so by compactness there exists $R \ge 1$ with $F^R(S) \subset W$. Choose an $(R, \varepsilon/2)$-spanning set $Z_R$ of $S$ of size $r(R, \varepsilon/2; S)$ and an $(L, \varepsilon/4)$-spanning set $Z_L$ of $\Lambda$ of size $r(L, \varepsilon/4; \Lambda)$. For any $n > R$, put $q = \lceil (n - R) / L \rceil$. To each $p \in S$, assign $z_0 \in Z_R$ with $d_R(p, z_0) < \varepsilon/2$, and for each $j \in \{0, \dots, q - 1\}$, since $F^{R + jL}(p) \in F^R(S) \subset W$, pick $y_j \in \Lambda$ with $\|F^{R + jL}(p) - y_j\|_2 < \eta$ and $w_j \in Z_L$ with $d_L(y_j, w_j) < \varepsilon/4$, so $d_L(F^{R + jL}(p), w_j) < \varepsilon/2$. If two points $p, p' \in S$ receive the same tuple $(z_0, w_0, \dots, w_{q-1})$, then $\|F^t(p) - F^t(p')\|_2 < \varepsilon$ for all $0 \le t < R + q L$, hence $d_n(p, p') < \varepsilon$. Thus
$$
s(n, \varepsilon; S) \le r(R, \varepsilon/2; S) \cdot r(L, \varepsilon/4; \Lambda)^q \le r(R, \varepsilon/2; S) \cdot s(L, \varepsilon/4; \Lambda)^q.
$$
Taking $\frac{1}{n} \log$ and $\limsup_{n \to \infty}$ (as $q / n \to 1/L$) gives $h(\varepsilon; S) \le \frac{1}{L} \log s(L, \varepsilon/4; \Lambda)$. Taking $\limsup_{L \to \infty}$ yields $h(\varepsilon; S) \le h(\varepsilon/4; \Lambda) \le h_{\mathrm{top}}(F|_\Lambda)$, and letting $\varepsilon \downarrow 0$ gives $h_{\mathrm{top}}(F|_S) \le h_{\mathrm{top}}(F|_\Lambda)$.

*Step 2: $h_{\mathrm{top}}(F|_{K_{\mathbb{R}}}) \le h_{\mathrm{top}}(F|_S)$.* Fix $\varepsilon > 0$. The compact sets $E_M = \bigcap_{j = -M}^{M} F^{-j}([-2, 2]^2 \setminus \operatorname{int}(S))$ ($M \ge 1$) are decreasing with intersection $E_\infty = \{q^-\}$ (Lemma 6.2). By compactness, there exists $M \ge 1$ such that $E_M \subset B(q^-, \varepsilon/3) := \{x \in \mathbb{R}^2 : \|x - q^-\|_2 < \varepsilon/3\}$. Let $Z_M$ be an $(M, \varepsilon/2)$-spanning set of $K_{\mathbb{R}}$ of size $C_M = r(M, \varepsilon/2; K_{\mathbb{R}})$. For each $p \in K_{\mathbb{R}}$, because $F(S) \subset \operatorname{int}(S)$ (Lemma 2.2), the set $T(p) = \{t \in \mathbb{Z} : F^t(p) \in \operatorname{int}(S)\}$ is upward-closed; put $t_0(p) = \inf T(p) \in \{-\infty\} \cup \mathbb{Z} \cup \{+\infty\}$. Whenever $t \in \mathbb{Z}$ satisfies $t < t_0(p) - M$, every $j \in [-M, M]$ gives $t + j < t_0(p)$, so $F^{t+j}(p) \in [-2, 2]^2 \setminus \operatorname{int}(S)$ and hence $F^t(p) \in E_M \subset B(q^-, \varepsilon/3)$.

Let $n \ge 1$ and let $E \subset K_{\mathbb{R}}$ be $(n, \varepsilon)$-separated.
- $E_{\le 0} := \{p \in E : t_0(p) \le 0\} \subset \operatorname{int}(S) \subset S$, so $\# E_{\le 0} \le s(n, \varepsilon; S)$.
- $E_{\ge n + M} := \{p \in E : t_0(p) \ge n + M\}$: for all $p \in E_{\ge n + M}$ and $0 \le t < n$, $t < t_0(p) - M$, so $F^t(p) \in B(q^-, \varepsilon/3)$; any two such points satisfy $d_n < 2\varepsilon/3 < \varepsilon$, so $\# E_{\ge n + M} \le 1$.
- For each $t_0 \in \{1, \dots, n + M - 1\}$, put $E_{t_0} = \{p \in E : t_0(p) = t_0\}$. Since $F(K_{\mathbb{R}}) = K_{\mathbb{R}}$, $F^{t_0 - M}(p) \in K_{\mathbb{R}}$; assign each $p \in E_{t_0}$ to some $z \in Z_M$ with $d_M(F^{t_0 - M}(p), z) < \varepsilon/2$. Two points $p, p' \in E_{t_0}$ assigned to the same $z$ satisfy $\|F^t(p) - F^t(p')\|_2 < 2\varepsilon/3 < \varepsilon$ for $0 \le t < t_0 - M$ and $\|F^t(p) - F^t(p')\|_2 < \varepsilon$ for $\max(0, t_0 - M) \le t < \min(n, t_0)$. If $t_0 \ge n$, this forces $p = p'$, so $\# E_{t_0} \le C_M$. If $1 \le t_0 < n$, then $F^{t_0}$ maps the fiber injectively to an $(n - t_0, \varepsilon)$-separated subset of $S$, so $\# E_{t_0} \le C_M s(n - t_0, \varepsilon; S) \le C_M s(n, \varepsilon; S)$ (as $d_{n - t_0} \le d_n$).

Summing and using $s(n, \varepsilon; S) \ge 1$ gives $s(n, \varepsilon; K_{\mathbb{R}}) \le (2 + (n + M) C_M) s(n, \varepsilon; S)$. Taking $\frac{1}{n} \log$, $\limsup_{n \to \infty}$, and $\varepsilon \downarrow 0$ yields $h_{\mathrm{top}}(F|_{K_{\mathbb{R}}}) \le h_{\mathrm{top}}(F|_S)$. Finally, $K_{\mathbb{R}, H} = \Psi^{-1}(K_{\mathbb{R}})$ since $\Psi$ is a linear isomorphism conjugating $H$ to $F$, so Lemma 2.1 and Theorem 1.1 yield all stated equalities and the bound $\le \frac{117}{250}$. $\square$

---

## 7. How the computation enters

The verification package consists of four source files (`iv.hpp`, `verify_henon.cpp`, `crosscheck.py`, `verify.py`) and requires no external data or precomputed certificate files. Running `python3 -I -B -O verify.py --threads 2` compiles `verify_henon.cpp` from source, executes it from scratch, and runs all mandatory exact checks and (when `python-flint` and `mpmath` are available) optional high-precision cross-checks.

### 7.1. Arithmetic and soundness boundaries

- **Exact-arithmetic checks (`crosscheck.py`, Python standard library only).** Lemmas 2.1, 2.2, and 6.2 are verified in exact `fractions.Fraction` and Python arbitrary-precision integer arithmetic. After `verify_henon` produces `cert.txt` and `state.bin`, `crosscheck.py` verifies in exact arithmetic: all `cert.txt` bounds and invariants, $\overline{d}_Y \ge e^{-m_Y U}$ and $\overline{d}_k \ge e^{-k U}$ (via $\overline{d}_k \cdot S(k U) \ge 1$ where $S(x) \le e^x$ is a 128-bit downward-rounded Taylor lower sum with repeated squaring), `log_lam_over_m` $\ge \ln(\max \lambda)/m_Y$, $\lambda_i^2 \ge L_{1, i} + L_{2, i} \varepsilon_Y$ for all $N_Y$ $Y$-nodes (with exact integer scaling of `as_integer_ratio()`), strict positivity/finiteness of all weights, uniqueness and range of all $G$-keys, $0 < i < G_Y - 1$ for every box of $\mathcal{B}$, $F(\mathcal{U}) \subset \mathcal{U} \cap (-2, 2)^2$, and a full exact-integer replay of $F^{N_0}(S) \subset \mathcal{U}$ from $L = 7$ to $L_Y$ (Lemma 2.3).
- **Directed-rounding interval arithmetic (`iv.hpp`, `verify_henon.cpp`).** Compiled with `-O3 -std=c++17 -pthread -frounding-math -ffp-contract=off -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror`. All certified steps run under persistent `FE_UPWARD`, using `-((-a) + (-b))` and analogues with opaque inline-assembly register barriers (`opaque`) to prevent constant folding, reassociation, or sign-cancellation. Rounding-mode transitions (`set_round_up`, `set_round_nearest`, `assert_round_up`) are marked `noinline` and enforced at `main` entry (via `self_test()`) and before/after every worker task in `ThreadPool`. Every floating-point literal in `iv.hpp` and `verify_henon.cpp` is an exact binary64 dyadic value, and all CLI numeric parameters are parsed strictly as ASCII integers (no `strtod`/`atof`). Square roots (`sqrt_dn`, `sqrt_up`) are verified directly by `mul_up`/`mul_dn` with `nextafter`; `iv_log_point` uses exact `frexp` and a $K = 22$ `atanh` series; `iv_exp_point` uses certified $\ln 2$ reduction, a $K = 18$ Taylor series, and `ldexp` with a subnormal guard; `floor_i64` avoids `libm` `floor`. `verify.py` audits `nm -u` (when `nm` is present) to confirm no `log`, `exp`, `pow`, `fma`, `sin`/`cos`/`tan`/`atan`/`atan2`, `hypot`, `round`/`lround`/`llround`, `floor`, `ceil`, or `strtod`/`strtof`/`strtold`/`atof` symbols are linked. NaN/infinity-rejecting `fmax_checked` and `fmin_checked` are used for rigorous bounds, and `grid_pt` checks exact dyadic equality (`lo == hi`).
- **Separation of heuristics from certification.** The following quantities are purely heuristic and never trusted for soundness: `mid_jac`, `sym2_top_eig`, `approx_unit`, the subdivision counts `ns` and `nl`, the target step `k_C`, the delayed-drop selection weights `disc_h`, the `nth_element` candidate threshold `vb`, and the entire Step 4 damped power iteration (run in `FE_TONEAREST`). In Step 2, strip coverage of $[-r_1, r_1]$ is checked explicitly (`a <= prev_b`, `prev_b >= r1`) and $\|v_1\|_2^2$ is bounded below in `FE_UPWARD`. In Step 3, exact tiling of $[u_a, u_b]$ is checked via `covered_u`. In Step 5, every single inequality (CW-$Y$) and (CW-$G$) is checked strictly in `FE_UPWARD` (summing $\max(v_c - V_b, 0)$ over all columns without trusting `nth_element`), and `cert.txt`/`state.bin` are written only if every inequality passes and `rho_hi < 1`.
- **Determinism.** Steps 2 and 3 process fixed-size batches (`4096` and `2048`) and merge in strict index order on the main thread; Steps 4 and 5 reduce only by `max` (with smallest-index tie-breaking). Thus outputs and `cert.txt`/`state.bin` are bit-identical across `--threads` counts.

### 7.2. Certified parameters and output summary

All decimal bounds in the tables below are rounded outward from the exact IEEE-754 binary64 hexadecimal values in `cert.txt` (upper bounds rounded up, lower bounds rounded down); exact hexadecimal values are shown alongside, and the full run output is recorded in `check_output.txt`.

| Parameter | Value |
| --- | --- |
| Target $U$ | `117/250` (`0.468`) |
| $L_Y$, $h_Y$, $G_Y$ | `11`, $2^{-11}$, `8192` |
| $L_H$, $H$, $G_H$ | `10`, $2^{-10}$, `4096` |
| $L_d$, $\delta$, $M_s$ | `6`, $2^{-6}$, `128` |
| $h_y = \delta H$ | $2^{-16}$ |
| $L_\varepsilon$, $\varepsilon_Y$, $c_-$ | `10`, $2^{-10}$, `1/2` |
| $K_1$, $K_0$ | `16`, `4096` |
| $m_Y$, $[k_{\min}, k_{\max}]$, $k_{\mathrm{fb,min}}$ | `6`, `[4, 18]`, `4` |
| $t_{\mathrm{drop}}$, `min_du_shift`, `ugen_fac` | `12`, `9` ($2^{-19}$), `2` |
| Heuristic guides (`L_stop`, `lam_cap`, `rsp_fac`) | `1/2`, `10/1`, `1/4` |

| Certified quantity | Exact / hex value | Outward-rounded decimal |
| --- | --- | --- |
| Trapping min $\ell_e(F(p))$ (exact) | `102552517/57057812500` at `(2, 3)` | $\ge 0.001797344000$ |
| Trapping min (C++ IV `trap_min_lo`) | `0x1.d729b6d03fp-10` | $\ge 0.001797344000$ |
| Cover $N_0$, `close_iters`, $N_Y$, $\#\mathcal{C}_{N_0}$ | `67`, `0`, `200662`, `200662` | exact |
| Exterior $1/64$ pruning | `26822 -> 3` boxes in `8` iters, `max x <= -25/16` | exact (`-1.5625`) |
| $Y$ counts (`slow`, `fb`, `cross`, `split`) | `44166`, `0`, `9724`, `11` | exact |
| $Y$ groups (`y_cols`, `yt1`, `yt0`, `yg_refs`) | `7007256`, `7007245`, `11`, `7007256` | exact |
| Seed $G$-cells (`seed_NG`, `seed_t0`) | `162884`, `3` | exact |
| $\max_i L_{1, i}$ | `0x1.9a9bc4661d658p+6` | $\le 102.652117$ |
| $\max_i L_{2, i}$ | `0x1.c0325e0edf9bbp+13` | $\le 14342.296$ |
| $\max_i \lambda_i$ | `0x1.4c1ff8cfb281ap+3` | $\le 10.378903$ |
| $(\log \max_i \lambda_i) / m_Y$ upper bound | `0x1.8f52564a52eecp-2` | $\le 0.389963$ |
| $G$ counts ($N_G$, `t0`, `empty`, `g_bad`, `bad_runs`) | `460915`, `2533`, `0`, `2072`, `2075` | exact |
| $G$ groups (`g_cols`, `gg_refs`) | `107157234`, `121731096` | exact |
| $G$ runs (`runs`, `k_fb`, `ic_split`, `oax_split`) | `642728`, `3943316`, `744281`, `54153` | exact |
| CW-$Y$ modes (`slow`, `dyn`, `SG`, `Vb`), iters | `44166`, `0`, `0`, `156496`, `21` | exact |
| $\overline{d}_Y$ (upper bound on $e^{-m_Y U}$) | `0x1.ee2fca7a8df03p-5` | $\le 0.060325522868$ |
| $V_N$ range `[min, max]` | `[0x1.251d013380effp-19, 0x1.63568c0e7c08fp-5]` | $[2.183864 \times 10^{-6},\, 4.337623 \times 10^{-2}]$ |
| $V_L$ range `[min, max]` | `[0x1.1229e5353b11cp-11, 0x1p+0]` | $[5.229256 \times 10^{-4},\, 1.000000 \times 10^{0}]$ |
| $V_G$ range `[min, max]` | `[0x1.52b9dd21e0e7fp-21, 0x1.569f076dfbd0dp-3]` | $[6.309263 \times 10^{-7},\, 1.672956 \times 10^{-1}]$ |
| $\rho_{\mathrm{hi}, Y_N}$ (at index `66340`) | `0x1.fe2ddba7bd70cp-1` | $\le 0.996443618991$ |
| $\rho_{\mathrm{hi}, Y_L}$ (at index `60565`) | `0x1.fe2eefbab62bdp-1` | $\le 0.996451846640$ |
| $\rho_{\mathrm{hi}, G}$ (at index `129107`) | `0x1.fe2e296fe6087p-1` | $\le 0.996445937071$ |
| $\rho_{\mathrm{hi}}$ (overall, `fails = 0`) | `0x1.fe2eefbab62bdp-1` | $\le 0.996451846640 < 1$ |
| Slack $1 - \rho_{\mathrm{hi}}$ | exact from `cert.txt` | $\ge 0.003548153360$ |

In the certified run, `verify.py --threads 2` completed in `514.92` s. The 128-bit `arb` endpoint-pair cross-check passed on `16` $Y$-nodes and `19` $G$-nodes (each verified strictly `< 1` in 128-bit `arb`; `check_output.txt` prints the nearest-rounded 12-decimal max ratios `0.996451846640` and `0.996445937070`), and the 50-digit `mpmath` spot check passed on `22` $Y$-nodes (`374` fast curves) and `21` $G$-nodes (max relative residual `1.814e-51`).

### 7.3. Optional cross-checks and scope of independent verification

When `python-flint` and `mpmath` are installed, `crosscheck.py` also independently recomputes from scratch (using `yboxes`, `gkeys`, `VN`, `VL`, `VG` together with the choice parameters `lam`, `mode`, `vb`, and `k_C` from `state.bin`, plus `gblen` to pick extra bad-run samples, re-verifying `lam`, checking the recomputed `L1`/`L2` against `state.bin`, and recomputing every enclosure and transition without reading the C++ transition graph) the transitions and Collatz–Wielandt inequalities of 16 representative $Y$-nodes and 19 representative $G$-nodes (including the tightest nodes, $q^+$, each active $Y$-mode, cross-axis, split, tier-0, bad-run, fallback-$k$, and `ic`-split nodes, plus evenly spaced samples; in the certified run, only $Y$-modes 0 and 3 and delayed bad runs with $t \ge 1$ occur, with no $t = 0$ bad run or empty $G$-cell) in 128-bit `flint.arb` endpoint-pair interval arithmetic, and runs 50-digit `mpmath` direct-differentiation spot checks of $F^{m_Y}$ jets and the curvature recurrence $w_t$. Within the release package, the full transition-graph construction and Collatz–Wielandt verification over all $200{,}662$ $Y$-nodes and $460{,}915$ $G$-nodes are executed by `verify_henon.cpp`, whereas `crosscheck.py` checks `cert.txt`, `state.bin`, all $\lambda_i$ inequalities, and the full cover $\mathcal{U}$ in exact arithmetic and recomputes only the sampled nodes in `arb`.

---

## 8. Relation to earlier work

Hénon [1] introduced the map $H$ at $a = 1.4$, $b = 0.3$ and the trapping quadrilateral $S_H$ (eq. (14)). In the open-problem list [2, §7.2.1], Ishii reports that Newhouse, Berz, Grote, and Makino (2008) rigorously proved $h_{\mathrm{top}} > 0.46469$ for the classical Hénon parameter (believed close to optimal), that Bedford, Lyubich, and Smillie (1993) proved $h_{\mathrm{top}} < \log 2$ iff the complex Julia set is not contained in $\mathbb{R}^2$, and that no algorithm then gave rigorous non-trivial upper bounds, posing Question 29 (to construct an algorithm computing a rigorous upper bound for the topological entropy of a real Hénon map) and noting that Yomdin's (1991) formula in its stated form was far from sharp. (The problem listing [8] also cites the general degree-2 bound $h_{\mathrm{top}} \le \log 2$ of Newhouse (1988), finite-partition entropy of Froyland, Junge, and Ochs (2001), and non-rigorous numerical estimates $0.4651$ and $0.46493$; those primary papers were not opened and are not used in our proof.)

Anikushin and Romanov [3] developed an adapted-metric optimization method for uniform upper estimates of Lyapunov exponents and topological entropy (applied to Hénon). Shmalo [4] gave a non-refereed computer-assisted proof of $h_{\mathrm{top}}(H|_{\Lambda_H}) < 0.66$ by bounding derivative growth in a varying metric in integer arithmetic; as noted in [4], any pure uniform-Lyapunov bound cannot go below the unstable exponent $\log(x^+ + \sqrt{(x^+)^2 + b}) \approx 0.65427$ of $q^+ \in \Lambda$. He [5] gave a non-refereed in-principle computability theorem yielding converging certified upper and lower bounds for smooth surface diffeomorphisms and upper bounds for real quadratic Hénon maps, explicitly claiming no numerical value or practical running time for the classical parameter.

For PC-90592, Titov [6] broke the Lyapunov barrier, proving $h_{\mathrm{top}}(F|_\Lambda) < 653941/1000000$ by combining a weighted three-step derivative bound, a local $C^2$ two-endpoint chart estimate near $q^+$, Hölder interpolation, and a translated-grid cut-counting reduction from segment lengths to separated sets. Li [7] identified the false pointwise wording in the original problem statement regarding bounded full orbits outside $\Lambda$ (see Remark 1.3), and the problem listing [8] and [7] noted the $1/64$-grid exterior pruning and difference-recurrence idea for isolating $q^-$.

What comes from earlier work and what is new here: the trapping region $S_H$ is from [1]; the idea of reducing $h_{\mathrm{top}}$ to segment-length growth by pulling back translated coordinate grids follows [6, §4] (made deterministic and purely polynomial here in Proposition 3.3, with the explicit arc-removal proof of Lemma 3.1); the $1/64$-grid exterior pruning and difference recurrence for $q^-$ follow the strategy recorded in [8] and [7] (carried out here in exact integer arithmetic, combined with the elementary compactness proof of Corollary 1.2 without invoking the variational principle). The curve-length bound itself (Sections 4–5 and `verify_henon.cpp`) is new: the affine-weighted $C^2$ two-threshold hysteresis decomposition on $Y$-boxes, the exact-determinant fast-cone and fast-piece curvature bounds (Lemma 4.4), the thin-strip midpoint-anchored $G$-cells with two curvature tiers and clipped intercepts, the forward projective tangent with normalized curvature (Lemma 4.3), the factored delayed $F^t$ drop, and the resulting certified bound $U = \frac{117}{250}$.

## References

1. M. Hénon, *A two-dimensional mapping with a strange attractor*, Commun. Math. Phys. **50** (1976), 69–77. (Full PDF opened; eq. (14) on p. 76 inspected.)
2. P. Berger, E. Bedford, F. Bianchi, X. Buff, S. Crovisier, T.-C. Dinh, R. Dujardin, C. Favre, T. Firsova, P. Ingram, Y. Ishii, L. Palmisano, E. Pujals, J. Raissy, S. Štimac, and G. Vigny, *Hénon maps: a list of open problems*, arXiv:2312.03907v1 (2023), §7.2.1 (by Y. Ishii), Question 29. (arXiv TeX source and bibliography opened; the cited primary papers of Newhouse–Berz–Grote–Makino (2008), Bedford–Lyubich–Smillie (1993), and Yomdin (1991) were not opened, and no theorem from them is used in our proof.)
3. M. Anikushin and A. Romanov, *Robust upper estimates for topological entropy via nonlinear constrained optimization over adapted metrics*, arXiv:2503.11150v1 (2025). (arXiv abstract and metadata opened only.)
4. Y. Shmalo, *A rigorous upper bound for the topological entropy of the Hénon attractor*, Zenodo preprint, 11 December 2026, doi:10.5281/zenodo.25089522; updated record, 13 December 2026, doi:10.5281/zenodo.25157681. (Non-refereed; Zenodo abstracts and metadata opened only.)
5. Z. He, *Certified entropy approximation for smooth surface dynamics*, Zenodo preprint, 13 December 2026, doi:10.5281/zenodo.25143854 (version doi:10.5281/zenodo.25143855). (Non-refereed; DataCite abstract and metadata opened only.)
6. D. Titov, *An entropy bound for the classical Hénon trapping domain using weighted arc lengths*, Physics Commons solution for PC-90592, https://github.com/OpenRSI-Foundation/physics-commons/issues/5087 (submitted 22 December 2026, accepted 23 December 2026). (Full proof text and issue metadata opened.)
7. R. Li, *[Challenge] PC-90592: The bounded-full-orbit statement outside Lambda is false*, Physics Commons, https://github.com/OpenRSI-Foundation/physics-commons/issues/5151 (opened 22 December 2026, upheld 23 December 2026). (Full issue and maintainer decision opened.)
8. Physics Commons problem listing PC-90592, https://github.com/OpenRSI-Foundation/physics-commons/issues/4164. (Problem statement opened; background references cited therein to Newhouse (1988), Froyland–Junge–Ochs (2001), D'Alessandro et al., and Galias (2019) were not opened.)
