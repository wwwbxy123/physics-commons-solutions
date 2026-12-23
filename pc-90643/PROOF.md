# A rigorous lower bound $p_c \ge 1/98 > 1/100$ for Toom's North-East-Centre rule (PC-90643)

## 1. Model and main result

Consider space-time $\mathbb{Z}^2 \times \mathbb{Z}$ and let $p \in [0, 1]$. Let $(e(i, j, t))_{(i, j, t) \in \mathbb{Z}^2 \times \mathbb{Z}}$ be independent Bernoulli random variables on a probability space $(\Omega, \mathcal{G}, \mathbb{P})$ with $\mathbb{P}(e(i, j, t) = 1) = p$ and $\mathbb{P}(e(i, j, t) = 0) = 1 - p$. A *trajectory* (for a given realization of $e$) is a map $x : \mathbb{Z}^2 \times \mathbb{Z} \to \{0, 1\}$ satisfying, for every $(i, j, t) \in \mathbb{Z}^2 \times \mathbb{Z}$,
$$
x(i, j, t) = \begin{cases}
0 & \text{if } e(i, j, t) = 1, \\
\operatorname{round}\!\bigl([x(i, j, t-1) + x(i+1, j, t-1) + x(i, j+1, t-1)] / 3\bigr) & \text{if } e(i, j, t) = 0,
\end{cases}
$$
where $\operatorname{round}$ rounds $1/3$ down to $0$ and $2/3$ up to $1$. For $a, b, c \in \{0, 1\}$, we have $\operatorname{round}((a+b+c)/3) = \mathbf{1}_{\{a+b+c \ge 2\}}$, which is nondecreasing in $(a, b, c)$ and equals $0$ if and only if at least two of $a, b, c$ equal $0$. This is the North-East-Centre (NEC) form of Toom's rule with independent one-sided errors.

For each integer $T \ge 1$, define $X^{p, -T} : \mathbb{Z}^2 \times \mathbb{Z} \to \{0, 1\}$ by setting $X^{p, -T}(i, j, t) = 1$ for all $t \le -T$, and recursively applying the update rule above for $t = -T+1, -T+2, \dots$.

**Lemma 1 (Maximal trajectory and monotonicity).**
1. For every realization of $e$ and every integer $T \ge 1$, $X^{p, -(T+1)} \le X^{p, -T}$ pointwise on $\mathbb{Z}^2 \times \mathbb{Z}$. The pointwise limit $X^p(i, j, t) := \lim_{T \to \infty} X^{p, -T}(i, j, t)$ exists in $\{0, 1\}$, is a trajectory, and is the unique trajectory satisfying $x \le X^p$ pointwise for every trajectory $x$.
2. The variable $X^p(0, 0, 0)$ is measurable, and with $\rho(p) := \mathbb{P}(X^p(0, 0, 0) = 1)$ we have
   $$
   1 - \rho(p) = \mathbb{P}(X^p(0, 0, 0) = 0) = \lim_{T \to \infty} \mathbb{P}(X^{p, -T}(0, 0, 0) = 0).
   $$
   Moreover, $\mathbb{P}(X^p(i, j, t) = 1) = \rho(p)$ for every $(i, j, t) \in \mathbb{Z}^2 \times \mathbb{Z}$.
3. The function $p \mapsto \rho(p)$ is nonincreasing on $[0, 1]$.

*Proof.*
1. Fix a realization of $e$ and $T \ge 1$. For $t \le -T$, $X^{p, -(T+1)}(i, j, t) \le 1 = X^{p, -T}(i, j, t)$. For $t > -T$, both configurations obey the same update rule with the same $e(i, j, t)$; since $(a, b, c) \mapsto (1 - e(i, j, t))\mathbf{1}_{\{a+b+c \ge 2\}}$ is nondecreasing in $(a, b, c)$, induction on $t \ge -T + 1$ gives $X^{p, -(T+1)}(i, j, t) \le X^{p, -T}(i, j, t)$ for all $(i, j) \in \mathbb{Z}^2$. A nonincreasing sequence in $\{0, 1\}$ is eventually constant, so $X^p(i, j, t) = \lim_{T \to \infty} X^{p, -T}(i, j, t) \in \{0, 1\}$ exists. Given $(i, j, t)$, pick $T \ge 1$ large enough that $t > -T$ and $X^{p, -T}$ already equals $X^p$ at the four sites $(i, j, t)$, $(i, j, t-1)$, $(i+1, j, t-1)$, and $(i, j+1, t-1)$; the update equation for $X^{p, -T}$ at $(i, j, t)$ then gives the update equation for $X^p$ at $(i, j, t)$. If $x$ is any trajectory, then for every $T \ge 1$ we have $x \le 1 = X^{p, -T}$ for $t \le -T$, and induction on $t > -T$ gives $x \le X^{p, -T}$ everywhere; letting $T \to \infty$ gives $x \le X^p$. If $Y$ is another trajectory dominating every trajectory, then $X^p \le Y \le X^p$, proving uniqueness.
2. By induction on $t \in \{-T, \dots, 0\}$, $X^{p, -T}(0, 0, 0)$ is a deterministic function of the finitely many variables $e(i, j, t)$ with $-T < t \le 0$, $i, j \ge 0$, and $i + j \le -t$, hence is measurable. By part 1, the events $\{X^{p, -T}(0, 0, 0) = 0\}$ are nondecreasing in $T$ with union $\{X^p(0, 0, 0) = 0\}$, so $\{X^p(0, 0, 0) = 0\}$ is measurable and continuity of probability from below yields the stated limit. For any $(i_0, j_0, t_0) \in \mathbb{Z}^2 \times \mathbb{Z}$ and any $T > \max(0, -t_0)$, translation invariance of the update rule and of the i.i.d. law of $e$ gives $\mathbb{P}(X^{p, -T}(i_0, j_0, t_0) = 1) = \mathbb{P}(X^{p, -(T + t_0)}(0, 0, 0) = 1)$; letting $T \to \infty$ gives $\mathbb{P}(X^p(i_0, j_0, t_0) = 1) = \rho(p)$.
3. Let $(U(i, j, t))_{(i, j, t) \in \mathbb{Z}^2 \times \mathbb{Z}}$ be i.i.d. uniform random variables on $[0, 1]$, and for each $p \in [0, 1]$ set $e^p(i, j, t) := \mathbf{1}_{\{U(i, j, t) < p\}}$, which is i.i.d. Bernoulli($p$). (At $p = 1$, $\mathbb{P}(U(i, j, t) < 1) = 1$.) If $0 \le p_1 \le p_2 \le 1$, then $e^{p_1} \le e^{p_2}$ pointwise. Because $(a, b, c, \varepsilon) \mapsto (1 - \varepsilon)\mathbf{1}_{\{a+b+c \ge 2\}}$ is nondecreasing in $(a, b, c)$ and nonincreasing in $\varepsilon \in \{0, 1\}$, induction on $t > -T$ yields $X^{p_1, -T} \ge X^{p_2, -T}$ pointwise for every $T \ge 1$. Since $\mathbb{P}(X^{p, -T}(0, 0, 0) = 1)$ depends only on the product Bernoulli($p$) law, letting $T \to \infty$ gives $X^{p_1}(0, 0, 0) \ge X^{p_2}(0, 0, 0)$ and hence $\rho(p_1) \ge \rho(p_2)$. $\square$

Define the critical noise parameter
$$
p_c := \sup \{ p \in [0, 1] : \rho(p) > 0 \}.
$$

**Theorem 1.** For the NEC form of Toom's rule with independent one-sided Bernoulli($p$) errors:
1. For every $p \in [0, 1/100]$,
   $$
   \rho(p) \ge \frac{989608881}{1000000000} = 0.989608881 > 0.9896.
   $$
2. For every $p \in [0, 1/98]$,
   $$
   \rho(p) \ge \frac{197883829551}{200000000000} = 0.989419147755 > 0.9894.
   $$
3. Consequently, $\rho(1/100) > 0$, $\rho(1/98) > 0$, and $p_c \ge 1/98 > 1/100$.

*Overview of the proof.* The proof is self-contained and uses no external theorems. In Section 2 we pass to symmetric $\mathbb{Z}^3$ coordinates, introduce finite *excuse-DAGs* whose non-sinks are allowed to contain errors (making cluster events increasing), and prove the van den Berg–Kesten (BK) inequality on finite boxes. In Section 3 we slice a weakly connected excuse-DAG by height into a connected *cause graph* and prove two deterministic graph lemmas (a first-fork shortest path lemma and a first-fork three-terminal Steiner tree lemma) that keep each pole's second excuse usable without breaking disjointness, up to an explicit directed 3-cycle case. In Sections 4–6 we track an integer *span* functional along a lazy-stepping three-pole spine (recording only net ordinary displacements between a pole's own splits, recovering the first ordinary displacements of poles 2 and 3 uniquely from their difference, and merging the pre-split walk of pole 1 without resetting), eliminate the three-pole variable, and combine BK with $S_3$ and translation symmetry to obtain a closed monotone recursion for the one-pole probability $F_1^{(N)}$ and the positive-span two-pole profile $g^{(N)}$. In Section 7 we define truncated one-dimensional span majorants $(a, r)$ on $[-M, M]$ with an $\ell^1$ remainder $r$ and prove a supersolution principle with rigorous infinite-series tails and upward-rounded dyadic arithmetic. In Section 8 we certify two explicit rational supersolutions (12 rationals for $p = 1/100$, and 34 rationals for $p = 1/98$) using `verify.py` and deduce Theorem 1.

---

## 2. Symmetric coordinates, excuse-DAGs, and the BK inequality

Let $e_1 = (1, 0, 0)$, $e_2 = (0, 1, 0)$, $e_3 = (0, 0, 1)$ be the standard basis of $\mathbb{Z}^3$. For $x = (x_1, x_2, x_3) \in \mathbb{Z}^3$, write $h(x) := x_1 + x_2 + x_3$ for its *height*, and for $h_0 \in \mathbb{Z}$ write $H_{h_0} := \{x \in \mathbb{Z}^3 : h(x) = h_0\}$. In particular $H_0 = \{w \in \mathbb{Z}^3 : w_1 + w_2 + w_3 = 0\}$. Set
$$
\mathcal{F} := \{e_a - e_b : a, b \in \{1, 2, 3\},\; a \neq b\} \subset H_0 \setminus \{0\},
$$
so $|\mathcal{F}| = 6$. For each *colour* $s \in \{1, 2, 3\}$ and each integer $\ell \ge 0$, define the set of *ordinary displacements*
$$
\mathcal{O}_s(\ell) := \{d \in \mathbb{Z}_{\ge 0}^3 : d_s = 0,\; h(d) = \ell\}.
$$
Writing $\{b, c\} = \{1, 2, 3\} \setminus \{s\}$, the map $d \mapsto d_b$ is a bijection from $\mathcal{O}_s(\ell)$ onto $\{0, 1, \dots, \ell\}$ (with $d_c = \ell - d_b$), so $|\mathcal{O}_s(\ell)| = \ell + 1$ for every $\ell \ge 0$. Note also that $\mathcal{O}_s(\ell_1) + \mathcal{O}_s(\ell_2) \subset \mathcal{O}_s(\ell_1 + \ell_2)$ and $\mathcal{O}_s(1) = \{e_a : a \neq s\}$.

For each $s \in \{1, 2, 3\}$, define
$$
\mathcal{D}_s := \{e_b - e_a : a \in \{1, 2, 3\} \setminus \{s\},\; b \in \{1, 2, 3\} \setminus \{a\}\} \subset \mathcal{F}.
$$
If $\{c_1, c_2\} = \{1, 2, 3\} \setminus \{s\}$, then $\mathcal{D}_s = \{e_s - e_{c_1}, e_{c_2} - e_{c_1}, e_s - e_{c_2}, e_{c_1} - e_{c_2}\}$, so $|\mathcal{D}_s| = 4$.

Define $\psi : \mathbb{Z}^3 \to \mathbb{Z}^2 \times \mathbb{Z}$ by $\psi(x_1, x_2, x_3) := (x_1, x_2, -x_1 - x_2 - x_3)$. This is a bijection with inverse $\psi^{-1}(i, j, t) = (i, j, -i - j - t)$, satisfying $\psi(0, 0, 0) = (0, 0, 0)$, and if $\psi(x) = (i, j, t)$ then $h(x) = -t$ and
$$
\psi(x + e_1) = (i + 1, j, t - 1), \qquad \psi(x + e_2) = (i, j + 1, t - 1), \qquad \psi(x + e_3) = (i, j, t - 1).
$$
Set $\tilde e(x) := e(\psi(x))$ for $x \in \mathbb{Z}^3$, and $\mathcal{E} := \{x \in \mathbb{Z}^3 : \tilde e(x) = 1\}$. Since $\psi$ is a bijection, $(\tilde e(x))_{x \in \mathbb{Z}^3}$ are i.i.d. Bernoulli($p$).

**Definition (Excuse-DAG and cluster events).** An *excuse-DAG* is a finite directed graph $G = (V(G), \vec E(G))$ with $V(G) \subset \mathbb{Z}^3$ such that every vertex $v \in V(G)$ has out-degree either $0$ or $2$, and if $v$ has out-degree $2$ then its set of out-neighbours has the form
$$
\operatorname{Exc}_G(v) = \{v + e_a, v + e_b\} \subset V(G) \qquad \text{for some } a, b \in \{1, 2, 3\} \text{ with } a \neq b.
$$
Because $h(u) = h(v) + 1$ for every directed edge $(v, u) \in \vec E(G)$, $G$ has no directed cycles. Let $\operatorname{Sink}(G) := \{v \in V(G) : \deg^+_G(v) = 0\}$ denote its set of sinks. A *weak component* of $G$ is a connected component of the underlying undirected graph of $G$ (viewed as an induced sub-DAG); because a weak component has no edges leaving it in $G$, it is itself an excuse-DAG whose sinks are precisely its vertices in $\operatorname{Sink}(G)$.

For each integer $L \ge 1$, set $\Lambda_L := [-L, L]^3 \cap \mathbb{Z}^3$. For any integer $h_0 \in \mathbb{Z}$, any finite nonempty set $S \subset H_{h_0}$, any integer $N \ge 0$, and any integer $L \ge 1$, let $E_{N, L}(S)$ be the event that there exists an excuse-DAG $G$ such that:
- $V(G) \subset \Lambda_L \cap \{x \in \mathbb{Z}^3 : h_0 \le h(x) \le h_0 + N\}$,
- $S \subset V(G)$ and $S$ is contained in a single weak component of $G$,
- $\operatorname{Sink}(G) \subset \mathcal{E}$.

(Non-sinks of $G$ are *not* required to lie outside $\mathcal{E}$.) Define $E_N(S) := \bigcup_{L = 1}^\infty E_{N, L}(S)$; since every finite subset of $\mathbb{Z}^3$ lies in $\Lambda_L$ for sufficiently large $L$, $E_N(S)$ is the event that such a finite excuse-DAG exists without the restriction $V(G) \subset \Lambda_L$.

For a finite set $\Lambda$, call an event $A \subset \{0, 1\}^\Lambda$ *increasing* if $\omega \in A$ and $\omega \le \omega'$ coordinatewise imply $\omega' \in A$. Say that $A$ *depends only on* $I \subset \Lambda$ if $\omega|_I = \omega'|_I$ implies $(\omega \in A \iff \omega' \in A)$. We identify events depending only on $(\tilde e(x))_{x \in \Lambda_L}$ with subsets of $\{0, 1\}^{\Lambda_L}$.

**Lemma 2 (Basic properties of cluster events).** Fix $p \in [0, 1]$.
1. For every $h_0 \in \mathbb{Z}$, finite nonempty $S \subset H_{h_0}$, $N \ge 0$, and $L \ge 1$, the event $E_{N, L}(S)$ is measurable, increasing on $\{0, 1\}^{\Lambda_L}$, and depends only on $\Lambda_L \cap \{x : h_0 \le h(x) \le h_0 + N\}$. Moreover $E_{N, L}(S) \subset E_{N, L+1}(S)$, so $E_N(S)$ is measurable and $\mathbb{P}(E_N(S)) = \lim_{L \to \infty} \mathbb{P}(E_{N, L}(S))$. If $0 \le N' \le N$, then $E_{N'}(S) \subset E_N(S)$.
2. For $N = 0$, $E_0(\{x\}) = \{\tilde e(x) = 1\}$ for every $x \in \mathbb{Z}^3$, and $E_0(S) = \emptyset$ whenever $|S| \ge 2$.
3. For every integer $T \ge 1$, $\{X^{p, -T}(0, 0, 0) = 0\} \subset E_{T - 1}(\{0\})$.
4. For every $z_0 \in \mathbb{Z}^3$ and every coordinate permutation $\sigma \in S_3$ (acting by $\sigma(x_1, x_2, x_3) = (x_{\sigma(1)}, x_{\sigma(2)}, x_{\sigma(3)})$), $\mathbb{P}(E_N(S + z_0)) = \mathbb{P}(E_N(S))$ and $\mathbb{P}(E_N(\sigma(S))) = \mathbb{P}(E_N(S))$.

*Proof.*
1. Because $\Lambda_L$ is finite, there are only finitely many excuse-DAGs $G$ with $V(G) \subset \Lambda_L \cap \{h_0 \le h \le h_0 + N\}$ containing $S$ in one weak component. Thus $E_{N, L}(S)$ is a finite union of events $\{\operatorname{Sink}(G) \subset \mathcal{E}\}$. Each such event is measurable, increasing, and depends only on $\operatorname{Sink}(G) \subset \Lambda_L \cap \{h_0 \le h \le h_0 + N\}$, so the same holds for their union. The inclusions $E_{N, L}(S) \subset E_{N, L+1}(S)$ and $E_{N'}(S) \subset E_N(S)$ are immediate from $\Lambda_L \subset \Lambda_{L+1}$ and $N' \le N$, and $\mathbb{P}(E_N(S)) = \lim_{L \to \infty} \mathbb{P}(E_{N, L}(S))$ follows from continuity of probability from below.
2. Any excuse-DAG with $V(G) \subset H_{h_0}$ has no edges because every edge increases $h$ by $1$. Hence every vertex is an isolated sink, so every weak component is a singleton. Thus $E_0(S) = \emptyset$ for $|S| \ge 2$, while $E_0(\{x\})$ holds if and only if $x \in \mathcal{E}$ (take $V(G) = \{x\}$).
3. Define $\tilde X(x) := X^{p, -T}(\psi(x))$. Then $\tilde X(x) = 1$ whenever $h(x) \ge T$, and for $h(x) \le T - 1$ we have $\tilde X(x) = 0$ if and only if $\tilde e(x) = 1$ or at least two of $\tilde X(x + e_1), \tilde X(x + e_2), \tilde X(x + e_3)$ equal $0$. Suppose $X^{p, -T}(0, 0, 0) = 0$, so $\tilde X(0) = 0$. Set
   $$
   V := \{x \in \mathbb{Z}_{\ge 0}^3 : h(x) \le T - 1,\; \tilde X(x) = 0\}.
   $$
   Then $V$ is finite (contained in $\{0, \dots, T-1\}^3$), $0 \in V$, and $V \subset \{0 \le h \le T - 1\}$. For each $v \in V$: if $\tilde e(v) = 1$, assign $v$ out-degree $0$; if $\tilde e(v) = 0$, at least two elements of $\{v + e_1, v + e_2, v + e_3\}$ satisfy $\tilde X = 0$. Since $\tilde X = 1$ on $\{h \ge T\}$, these elements must satisfy $h \le T - 1$, and they lie in $\mathbb{Z}_{\ge 0}^3$, so they belong to $V$; pick the lexicographically first two as $\operatorname{Exc}_G(v)$. Then $G$ is an excuse-DAG with $\operatorname{Sink}(G) \subset \mathcal{E}$ and $\{0\}$ contained in a single weak component, witnessing $E_{T-1}(\{0\})$.
4. Translating $V(G)$ by $z_0$ shifts $h$ by $h(z_0)$ and preserves the differences $e_1, e_2, e_3$, while applying $\sigma \in S_3$ preserves $h$ and permutes $\{e_1, e_2, e_3\}$. Since the i.i.d. law of $\tilde e$ is invariant under all bijections of $\mathbb{Z}^3$, both equalities follow. $\square$

For each integer $N \ge 0$, define
$$
F_1^{(N)} := \mathbb{P}(E_N(\{0\})), \qquad F_2^{(N)}(w) := \mathbb{P}(E_N(\{0, w\})) \quad (w \in H_0 \setminus \{0\}), \qquad f_{\mathrm{adj}}^{(N)} := F_2^{(N)}(e_1 - e_2),
$$
and set $\overline{F}_2^{(N)}(0) := F_1^{(N)}$ and $\overline{F}_2^{(N)}(w) := F_2^{(N)}(w)$ for $w \in H_0 \setminus \{0\}$. By Lemma 2(4), for every $x \in \mathbb{Z}^3$ and $\delta \in H_0$ we have $\mathbb{P}(E_N(\{x, x + \delta\})) = \overline{F}_2^{(N)}(\delta)$; for every $w \in H_0 \setminus \{0\}$ we have $F_2^{(N)}(-w) = \mathbb{P}(E_N(\{w, 0\})) = F_2^{(N)}(w)$ (translating by $+w$) and $F_2^{(N)}(\sigma(w)) = F_2^{(N)}(w)$ for all $\sigma \in S_3$; and in particular $F_2^{(N)}(\phi) = f_{\mathrm{adj}}^{(N)}$ for all $\phi \in \mathcal{F}$. By Lemma 2(1)–(2), $F_1^{(0)} = p$, $F_2^{(0)} \equiv 0$, and $F_1^{(N)}, F_2^{(N)}(w), f_{\mathrm{adj}}^{(N)}$ are all nondecreasing in $N$.

**Definition (Disjoint occurrence).** Let $\Lambda$ be a finite set and let $A_1, \dots, A_k \subset \{0, 1\}^\Lambda$ ($k \ge 1$) be increasing events. Write $\mathbf{1}_W \in \{0, 1\}^\Lambda$ for the indicator of $W \subset \Lambda$, and $S(\omega) := \{x \in \Lambda : \omega_x = 1\}$. Define $A_1 \circ \dots \circ A_k$ to be the set of $\omega \in \{0, 1\}^\Lambda$ for which there exist pairwise disjoint subsets $W_1, \dots, W_k \subset S(\omega)$ with $\mathbf{1}_{W_j} \in A_j$ for each $j = 1, \dots, k$. (Note that if $G_1, \dots, G_k$ are excuse-DAGs with pairwise disjoint vertex sets in $\Lambda_L$ and $\operatorname{Sink}(G_j) \subset \mathcal{E}$ witnessing $E_{N_j, L}(S_j)$, then $W_j := \operatorname{Sink}(G_j) \subset V(G_j)$ are pairwise disjoint subsets of $S(\tilde e|_{\Lambda_L})$ with $\mathbf{1}_{W_j} \in E_{N_j, L}(S_j)$, so $E_{N_1, L}(S_1) \circ \dots \circ E_{N_k, L}(S_k)$ occurs.)

For completeness we include the standard coordinate-splitting proof of the van den Berg–Kesten (BK) inequality for increasing events.

**Lemma 3 (BK inequality).** Let $\Lambda$ be a finite set equipped with a product probability measure $\mathbb{P} = \bigotimes_{x \in \Lambda} \operatorname{Bernoulli}(p_x)$ with $p_x \in [0, 1]$. Let $A_1, \dots, A_k \subset \{0, 1\}^\Lambda$ ($k \ge 1$) be increasing events.
1. $A_1 \circ \dots \circ A_k$ is increasing. If every $A_j$ depends only on $I \subset \Lambda$, then $A_1 \circ \dots \circ A_k$ depends only on $I$.
2. $\mathbb{P}(A_1 \circ \dots \circ A_k) \le \prod_{j=1}^k \mathbb{P}(A_j)$.

*Proof.*
1. If $\omega \le \omega'$, then $S(\omega) \subset S(\omega')$, so the same witnesses $W_1, \dots, W_k$ work for $\omega'$. If each $A_j$ depends only on $I$ and $W_j \subset S(\omega)$ satisfies $\mathbf{1}_{W_j} \in A_j$, then $\mathbf{1}_{W_j \cap I}$ agrees with $\mathbf{1}_{W_j}$ on $I$, so $\mathbf{1}_{W_j \cap I} \in A_j$; thus witnesses may be chosen inside $S(\omega) \cap I$, which depends only on $\omega|_I$.
2. First take $k = 2$, and prove by induction on $m = |I \cap J|$ (simultaneously over all finite $\Lambda$ and product Bernoulli measures $\mathbb{P}$) that if $A, B \subset \{0, 1\}^\Lambda$ are increasing and depend only on $I, J \subset \Lambda$ respectively, then $\mathbb{P}(A \circ B) \le \mathbb{P}(A)\mathbb{P}(B)$. (Taking $I = J = \Lambda$ gives the general $k = 2$ case.)

   If $m = 0$, then $A$ and $B$ are independent. Moreover, if $\omega \in A \circ B$ with witnesses $W_1, W_2 \subset S(\omega)$, then $\omega \ge \mathbf{1}_{W_1} \in A$ and $\omega \ge \mathbf{1}_{W_2} \in B$, so $A \circ B \subset A \cap B$ and $\mathbb{P}(A \circ B) \le \mathbb{P}(A \cap B) = \mathbb{P}(A)\mathbb{P}(B)$.

   Suppose $m \ge 1$ and choose $i \in I \cap J$; set $\theta := p_i \in [0, 1]$ and $\Lambda_0 := \Lambda \setminus \{i\}$. Let $i', i''$ be two distinct elements not in $\Lambda_0$, set $\Lambda' := \Lambda_0 \cup \{i', i''\}$, and let $\mathbb{P}'$ be the product Bernoulli measure on $\{0, 1\}^{\Lambda'}$ with the same parameters $p_x$ on $\Lambda_0$ and $p'_{i'} = p'_{i''} = \theta$. Write $(\eta, b) \in \{0, 1\}^\Lambda$ and $(\eta, b', b'') \in \{0, 1\}^{\Lambda'}$ for $\eta \in \{0, 1\}^{\Lambda_0}$ and $b, b', b'' \in \{0, 1\}$. For $b \in \{0, 1\}$, set $A_b := \{\eta \in \{0, 1\}^{\Lambda_0} : (\eta, b) \in A\}$ and $B_b := \{\eta \in \{0, 1\}^{\Lambda_0} : (\eta, b) \in B\}$. Since $A, B$ are increasing, $A_0, A_1, B_0, B_1$ are increasing on $\{0, 1\}^{\Lambda_0}$ with $A_0 \subset A_1$ and $B_0 \subset B_1$. Define
   $$
   A' := \{(\eta, b', b'') : \eta \in A_{b'}\}, \qquad B'' := \{(\eta, b', b'') : \eta \in B_{b''}\}.
   $$
   Then $A', B''$ are increasing on $\{0, 1\}^{\Lambda'}$, $\mathbb{P}'(A') = \mathbb{P}(A)$, $\mathbb{P}'(B'') = \mathbb{P}(B)$, $A'$ depends only on $I' := (I \setminus \{i\}) \cup \{i'\}$, $B''$ depends only on $J'' := (J \setminus \{i\}) \cup \{i''\}$, and $|I' \cap J''| = m - 1$.

   Fix $\eta \in \{0, 1\}^{\Lambda_0}$. We verify three slice identities (with $\circ$ on the right-hand sides taken in $\{0, 1\}^{\Lambda_0}$):
   - $(\eta, 0) \in A \circ B \iff \eta \in A_0 \circ B_0$, because $S(\eta, 0) = S(\eta) \subset \Lambda_0$ and $(\mathbf{1}_W, 0)$ is the indicator of $W$ in $\Lambda$.
   - $(\eta, 1) \in A \circ B \iff \eta \in (A_1 \circ B_0) \cup (A_0 \circ B_1)$. Indeed, if $W_1, W_2 \subset S(\eta) \cup \{i\}$ are disjoint witnesses for $A, B$, then $i$ lies in at most one of them: if $i \notin W_2$, then $W_1 \setminus \{i\}$ and $W_2$ are disjoint in $S(\eta)$, $(\mathbf{1}_{W_1 \setminus \{i\}}, 1) \ge \mathbf{1}_{W_1} \in A$ gives $\mathbf{1}_{W_1 \setminus \{i\}} \in A_1$, and $(\mathbf{1}_{W_2}, 0) = \mathbf{1}_{W_2} \in B$ gives $\mathbf{1}_{W_2} \in B_0$; symmetrically, if $i \notin W_1$, then $\eta \in A_0 \circ B_1$. Conversely, if $W_1, W_2 \subset S(\eta)$ are disjoint with $\mathbf{1}_{W_1} \in A_1$ and $\mathbf{1}_{W_2} \in B_0$, then $W_1 \cup \{i\}$ and $W_2$ are disjoint in $S(\eta, 1)$ witnessing $A$ and $B$; the case $\eta \in A_0 \circ B_1$ is symmetric.
   - For all $b', b'' \in \{0, 1\}$, $(\eta, b', b'') \in A' \circ B'' \iff \eta \in A_{b'} \circ B_{b''}$. Indeed, since $A'$ depends only on $I' \subset \Lambda_0 \cup \{i'\}$ and $B''$ only on $J'' \subset \Lambda_0 \cup \{i''\}$, witnesses $W_1, W_2 \subset S(\eta, b', b'')$ may be replaced by $W_1 \cap (\Lambda_0 \cup \{i'\})$ and $W_2 \cap (\Lambda_0 \cup \{i''\})$; then $W_1 \cap \Lambda_0$ and $W_2 \cap \Lambda_0$ are disjoint in $S(\eta)$ witnessing $A_{b'}$ and $B_{b''}$ (by monotonicity if $b' = 1$ and $i' \notin W_1$, or $b'' = 1$ and $i'' \notin W_2$). Conversely, disjoint $U_1, U_2 \subset S(\eta)$ witnessing $A_{b'}, B_{b''}$ extend to disjoint $U_1 \cup (\{i'\} \text{ if } b'=1)$ and $U_2 \cup (\{i''\} \text{ if } b''=1)$ in $S(\eta, b', b'')$ witnessing $A', B''$.

   Set $u := \mathbf{1}_{A_0 \circ B_0}(\eta)$, $x := \mathbf{1}_{A_1 \circ B_0}(\eta)$, $y := \mathbf{1}_{A_0 \circ B_1}(\eta)$, and $w := \mathbf{1}_{A_1 \circ B_1}(\eta)$. Because $A_0 \subset A_1$ and $B_0 \subset B_1$, these four numbers in $\{0, 1\}$ satisfy $u \le x \le w$ and $u \le y \le w$. In particular $u = u^2 \le xy$ and $\mathbf{1}_{(A_1 \circ B_0) \cup (A_0 \circ B_1)}(\eta) = \max(x, y) = x + y - xy \le w$. Conditioning on $\eta$ and expanding $1 - \theta = (1-\theta)^2 + \theta(1-\theta)$ and $\theta = \theta(1-\theta) + \theta^2$:
   $$
   \begin{aligned}
   \mathbb{P}'(A' \circ B'' \mid \eta) - \mathbb{P}(A \circ B \mid \eta)
   &= \bigl[(1-\theta)^2 u + \theta(1-\theta)(x + y) + \theta^2 w\bigr] - \bigl[(1-\theta) u + \theta(x + y - xy)\bigr] \\
   &= \theta(1-\theta)(xy - u) + \theta^2\bigl(w - \max(x, y)\bigr) \ge 0.
   \end{aligned}
   $$
   Averaging over $\eta$ (with respect to the common marginal on $\{0, 1\}^{\Lambda_0}$) and applying the induction hypothesis to $(A', B'')$ yields $\mathbb{P}(A \circ B) \le \mathbb{P}'(A' \circ B'') \le \mathbb{P}'(A')\mathbb{P}'(B'') = \mathbb{P}(A)\mathbb{P}(B)$.

   Finally, for general $k \ge 1$, when $k = 1$ the set of $\omega$ admitting $W_1 \subset S(\omega)$ with $\mathbf{1}_{W_1} \in A_1$ equals $A_1$ (take $W_1 = S(\omega)$, and conversely $\omega \ge \mathbf{1}_{W_1}$), so $\mathbb{P}(A_1) \le \mathbb{P}(A_1)$ holds trivially. For $k \ge 2$, if $W_1, \dots, W_k \subset S(\omega)$ are pairwise disjoint with $\mathbf{1}_{W_j} \in A_j$, then $W := W_1 \cup \dots \cup W_{k-1}$ and $W_k$ are disjoint subsets of $S(\omega)$ with $\mathbf{1}_W \in A_1 \circ \dots \circ A_{k-1}$, so $A_1 \circ \dots \circ A_k \subset (A_1 \circ \dots \circ A_{k-1}) \circ A_k$. Since $A_1 \circ \dots \circ A_{k-1}$ is increasing by part 1, the $k = 2$ bound and induction on $k$ yield $\mathbb{P}(A_1 \circ \dots \circ A_k) \le \prod_{j=1}^k \mathbb{P}(A_j)$. $\square$

---

## 3. Height slicing, cause graphs, and first-fork trees

**Lemma 4 (Slicing and cause graph).** Let $K$ be a weakly connected excuse-DAG with $V(K) \subset \{x \in \mathbb{Z}^3 : h_0 \le h(x) \le h_0 + N\}$ ($N \ge 0$), $V(K) \cap H_{h_0} \neq \emptyset$, and $|V(K)| \ge 2$.
1. Every $v \in V(K) \cap H_{h_0}$ has in-degree $0$ and out-degree $2$ in $K$. Consequently $N \ge 1$ and $V(K) \cap \{h \ge h_0 + 1\} \neq \emptyset$.
2. Let $K_{\ge h_0 + 1}$ be the sub-DAG of $K$ induced by $V(K) \cap \{h \ge h_0 + 1\}$, and let $C_1, \dots, C_m$ ($m \ge 1$) be its weak components. Their vertex sets are pairwise disjoint subsets of $V(K) \cap \{h_0 + 1 \le h \le h_0 + N\}$, and each $C_i$ is a weakly connected excuse-DAG with $\operatorname{Sink}(C_i) = \operatorname{Sink}(K) \cap V(C_i)$.
3. Define the *cause graph* $H_K$ to be the finite simple undirected graph with vertex set $\{C_1, \dots, C_m\}$ in which two distinct components $C_i, C_j$ are adjacent if and only if there exists $q \in V(K) \cap H_{h_0}$ with $\operatorname{Exc}_K(q) = \{x, y\}$, $x \in V(C_i)$, and $y \in V(C_j)$. (We call such an ordered pair $(x, y)$ a *fork* from $C_i$ to $C_j$; note $x, y \in H_{h_0 + 1}$ and $y - x \in \mathcal{F}$.) Then $H_K$ is connected.

*Proof.*
1. Every directed edge $(u, w)$ of $K$ satisfies $h(w) = h(u) + 1 \ge h_0 + 1$, so every $v \in V(K) \cap H_{h_0}$ has in-degree $0$. If $v$ also had out-degree $0$, then $\{v\}$ would be a weak component of $K$, contradicting weak connectivity and $|V(K)| \ge 2$. Thus $\deg^+_K(v) = 2$. Picking any $v \in V(K) \cap H_{h_0}$, its two out-neighbours lie in $V(K) \cap H_{h_0 + 1}$, so $h_0 + 1 \le h_0 + N$, i.e. $N \ge 1$, and $V(K) \cap \{h \ge h_0 + 1\} \neq \emptyset$.
2. Because every edge increases $h$ by $1$, $V(K) \cap \{h \ge h_0 + 1\}$ is closed under outgoing edges of $K$, and hence each weak component $C_i$ of $K_{\ge h_0 + 1}$ is also closed under outgoing edges of $K$. Thus every $v \in V(C_i)$ has the exact same out-neighbours in $C_i$ as in $K$, so $C_i$ is an excuse-DAG and $\operatorname{Sink}(C_i) = \operatorname{Sink}(K) \cap V(C_i)$.
3. Given $C_i, C_j$, pick $u \in V(C_i)$ and $w \in V(C_j)$. Since $K$ is weakly connected, there is an undirected walk $(z_0, z_1, \dots, z_r)$ in $K$ with $z_0 = u$ and $z_r = w$. Since $h(u), h(w) \ge h_0 + 1$, any index $\ell$ with $h(z_\ell) = h_0$ satisfies $0 < \ell < r$; because $z_\ell$ has in-degree $0$, both $z_{\ell-1}$ and $z_{\ell+1}$ lie in $\operatorname{Exc}_K(z_\ell) \subset H_{h_0 + 1}$. Hence no two consecutive vertices of the walk lie in $H_{h_0}$. Let $C(z)$ denote the component of $z$ in $K_{\ge h_0 + 1}$ for $h(z) \ge h_0 + 1$. Any edge of the walk between two vertices of height $\ge h_0 + 1$ stays inside one component $C_a$; and at each $z_\ell \in H_{h_0}$, either $C(z_{\ell-1}) = C(z_{\ell+1})$, or $z_{\ell-1}$ and $z_{\ell+1}$ are the two distinct elements of $\operatorname{Exc}_K(z_\ell)$ so $\{C(z_{\ell-1}), C(z_{\ell+1})\} \in E(H_K)$. Restricting the walk to vertices of height $\ge h_0 + 1$, applying $C(\cdot)$, and deleting consecutive duplicates gives a walk from $C_i$ to $C_j$ in $H_K$. $\square$

For a finite simple graph $H$, we say a pair $(A, B) \in V(H)^2$ is *admissible* for a datum $((x, y), \tau)$ (where $x, y \in V(H)$ satisfy $x = y$ or $\{x, y\} \in E(H)$, and $\tau \in \{1, 2\}$) if $(A, B) = (x, y)$ when $\tau = 1$, and $(A, B) \in \{(x, y), (y, x)\}$ when $\tau = 2$. Set $S := \{x\}$ if $\tau = 1$ and $S := \{x, y\}$ if $\tau = 2$.

**Lemma 5 (First-fork shortest path).** Let $H$ be a finite connected simple graph, let $Z \subset V(H)$ be nonempty, and let $((x, y), \tau)$ be a datum as above with $S \cap Z = \emptyset$. Then there exist an admissible pair $(A, B)$ and a simple path $R = (C_0, C_1, \dots, C_k)$ in $H$ of length $k \ge 1$ with $C_0 = A$ and $V(R) \cap Z = \{C_k\}$ such that one of the following holds:
- (a) $\tau = 1$, $B \neq A$, and $C_1 = B$;
- (b) $B = A$;
- (c) $B \notin V(R) \cup Z$.

*Proof.* If $\tau = 1$ and $y \in Z$, then $y \neq x$ (since $x \in S$ and $S \cap Z = \emptyset$), so $\{x, y\} \in E(H)$; taking $(A, B) = (x, y)$ and $R = (x, y)$ ($k = 1$) gives $V(R) \cap Z = \{y\}$ and (a).

Otherwise, since $H$ is connected and $S, Z$ are nonempty, let $R = (C_0, C_1, \dots, C_k)$ be a shortest path in $H$ from $S$ to $Z$. Because $S \cap Z = \emptyset$, $k \ge 1$; by minimality of $k$, $R$ is simple and $V(R) \cap Z = \{C_k\}$. Set $(A, B) := (x, y)$ if $C_0 = x$, and $(A, B) := (y, x)$ if $C_0 = y \neq x$ (which occurs only when $\tau = 2$). Then $(A, B)$ is admissible with $A = C_0$. If $B = A$, then (b) holds. Assume $B \neq A$, so $\{A, B\} \in E(H)$.
- If $\tau = 2$, then $B \in S$, so $B \notin Z$. Also $B \neq C_j$ for all $1 \le j \le k$, since otherwise $(C_j, \dots, C_k)$ would be a path from $S$ to $Z$ of length $k - j < k$. As $B \neq C_0$, we get $B \notin V(R) \cup Z$, giving (c).
- If $\tau = 1$, then $B = y \notin Z$ (as the first case did not occur). If $B = C_j$ for some $2 \le j \le k$, then $(C_0, C_j, C_{j+1}, \dots, C_k)$ is a walk from $S$ to $Z$ of length $1 + (k - j) \le k - 1 < k$, contradicting minimality. Hence either $B = C_1$, giving (a), or $B \notin V(R) \cup Z$, giving (c). $\square$

Next, let $U$ be a finite tree and let $A_1, A_2, A_3 \in V(U)$ (not necessarily distinct). Let $P_{12}$ be the unique simple path in $U$ from $A_1$ to $A_2$, and let $C_*$ be the first vertex of $P_{12}$ encountered along the unique simple path in $U$ from $A_3$ to $A_1$. For each $s \in \{1, 2, 3\}$, let $P_s = (C_{s, 0}, C_{s, 1}, \dots, C_{s, k_s})$ be the unique simple path in $U$ from $A_s = C_{s, 0}$ to $C_* = C_{s, k_s}$ ($k_s \ge 0$). Then $P_1$ and $P_2$ are the two subpaths of $P_{12}$ meeting only at $C_*$, and $P_3$ meets $P_{12}$ only at $C_*$. Hence $V(P_s) \cap V(P_{s'}) = \{C_*\}$ and $E(P_s) \cap E(P_{s'}) = \emptyset$ for all $s \neq s'$. (Thus $C_*$ is the unique vertex in $V(P_{12}) \cap V(P_{23}) \cap V(P_{13})$, the *median* of $(A_1, A_2, A_3)$ in $U$, independent of the ordering of the three indices.) We say $U$ is *leaf-minimal* for $\{A_1, A_2, A_3\}$ if every vertex of degree at most $1$ in $U$ lies in $\{A_1, A_2, A_3\}$. Equivalently, $U = P_1 \cup P_2 \cup P_3$: indeed, if $V(U) \supsetneq V(P_1 \cup P_2 \cup P_3)$, a vertex of $V(U)$ at maximum distance in $U$ from $P_1 \cup P_2 \cup P_3$ has degree $1$ and lies outside $\{A_1, A_2, A_3\}$; conversely, in $P_1 \cup P_2 \cup P_3$ every internal vertex of a $P_s$ has degree $2$, and if $\deg(C_*) \le 1$ then at most one $k_s \ge 1$, so $C_* = A_r$ for at least two indices $r$. In a leaf-minimal tree $U$, $|E(U)| = k_1 + k_2 + k_3$, and whenever $k_s \ge 1$ we have $A_s \notin V(P_{s'})$ for $s' \neq s$, so $A_s$ has degree $1$ in $U$ (with unique neighbour $C_{s, 1}$) and $A_s \neq A_{s'}$ for all $s' \neq s$.

**Lemma 6 (First-fork Steiner tree).** Let $H$ be a finite connected simple graph. For each $s \in \{1, 2, 3\}$, let $((x_s, y_s), \tau_s)$ be a datum in $H$ (so $x_s = y_s$ or $\{x_s, y_s\} \in E(H)$, and $\tau_s \in \{1, 2\}$), with $S_s = \{x_s\}$ if $\tau_s = 1$ and $S_s = \{x_s, y_s\}$ if $\tau_s = 2$. Then at least one of the following holds:
- *(3-cycle)* $\tau_1 = \tau_2 = \tau_3 = 1$, the vertices $x_1, x_2, x_3$ are pairwise distinct, and either $(y_1, y_2, y_3) = (x_2, x_3, x_1)$ or $(y_1, y_2, y_3) = (x_3, x_1, x_2)$.
- *(Normal)* There exist admissible pairs $(A_s, B_s)$ for $s = 1, 2, 3$ and a subtree $U$ of $H$ containing $\{A_1, A_2, A_3\}$ that is leaf-minimal for $\{A_1, A_2, A_3\}$, with median $C_*$ and branches $P_s = (C_{s, 0}, \dots, C_{s, k_s})$ from $A_s$ to $C_*$, such that:
  1. For every $s \in \{1, 2, 3\}$ with $k_s \ge 1$, one of (a) $\tau_s = 1$, $B_s \neq A_s$, and $C_{s, 1} = B_s$; (b) $B_s = A_s$; or (c) $B_s \notin V(U)$ holds.
  2. The vertices $B_s$, as $s$ ranges over all $s \in \{1, 2, 3\}$ with $k_s \ge 1$ in case (c), are pairwise distinct.

*Proof.* Assume that *(3-cycle)* does not hold. Because $H$ is finite and connected, the set of pairs $((A_1, A_2, A_3), U)$ with $A_s \in S_s$ and $U$ a subtree of $H$ containing $\{A_1, A_2, A_3\}$ is nonempty (take a spanning tree of $H$). Choose one minimizing $|E(U)|$, and for each $s$ choose the partner $B_s$ so that $(A_s, B_s)$ is admissible. Any minimum-edge choice is leaf-minimal (otherwise deleting a degree-$1$ vertex outside $\{A_1, A_2, A_3\}$ reduces $|E(U)|$). If $|E(U)| = 0$, then $k_1 = k_2 = k_3 = 0$ and *(Normal)* holds vacuously. Assume $|E(U)| \ge 1$.

Call a pole $s$ *unhappy* in a leaf-minimal pair $((A_1, A_2, A_3), U)$ if $k_s \ge 1$ and none of (a), (b), (c) holds, i.e., $k_s \ge 1$, $B_s \in V(U) \setminus \{A_s\}$, and it is not the case that $\tau_s = 1$ and $B_s = C_{s, 1}$.

*Claim.* In any minimum-edge pair $((A_1, A_2, A_3), U)$, every unhappy pole $s$ satisfies $\tau_s = 1$, $k_s = 1$ (so $C_{s, 1} = C_*$), and $B_s \in V(U) \setminus \{A_s, C_*\}$. Moreover, if $\{r_2, r_3\} = \{1, 2, 3\} \setminus \{s\}$ and $k_{r_2} = 0$, then $k_{r_3} \ge 1$ and $B_s = C_{r_3, k_{r_3} - 1}$ (the neighbour of $C_*$ on $P_{r_3}$).

*Proof of Claim.* Let $s$ be unhappy. Since $k_s \ge 1$, $A_s$ is a degree-$1$ leaf of $U$ with $A_s \notin \{A_r : r \neq s\}$. If $\tau_s = 2$, then $B_s \in S_s \cap (V(U) \setminus \{A_s\})$, so replacing $A_s$ by $B_s$ and $U$ by $U - A_s$ gives a valid subtree with $|E(U)| - 1$ edges, contradicting minimality. Hence $\tau_s = 1$, $B_s \in V(U) \setminus \{A_s, C_{s, 1}\}$, and $\{A_s, B_s\} \in E(H)$.

Suppose for contradiction that $k_s \ge 2$. If $B_s \in V(P_s)$, then $B_s = C_{s, j}$ with $2 \le j \le k_s$; removing the vertices $C_{s, 1}, \dots, C_{s, j-1}$ and the $j$ edges of $P_s$ between $A_s$ and $C_{s, j}$ leaves a tree on $V(U) \setminus \{C_{s, 0}, \dots, C_{s, j-1}\}$ (containing $C_{s, j}$ and $\{A_r : r \neq s\}$) plus the isolated vertex $A_s$, and adding $\{A_s, C_{s, j}\}$ yields a subtree containing $\{A_1, A_2, A_3\}$ with $|E(U)| - j + 1 \le |E(U)| - 1$ edges, a contradiction. If $B_s \notin V(P_s)$, removing $C_{s, 1}, \dots, C_{s, k_s - 1}$ and all $k_s$ edges of $P_s$ leaves the tree $P_{r_2} \cup P_{r_3}$ (containing $B_s, A_{r_2}, A_{r_3}$) plus isolated $A_s$, and adding $\{A_s, B_s\}$ gives a subtree with $|E(U)| - k_s + 1 \le |E(U)| - 1$ edges, a contradiction. Thus $k_s = 1$, $C_{s, 1} = C_*$, and $B_s \in V(U) \setminus \{A_s, C_*\}$.

Now suppose $k_{r_2} = 0$, so $A_{r_2} = C_*$. If $k_{r_3} = 0$ as well, then $V(U) = \{A_s, C_*\}$, contradicting $B_s \in V(U) \setminus \{A_s, C_*\}$. Thus $k_{r_3} \ge 1$ and $B_s = C_{r_3, j}$ for some $0 \le j \le k_{r_3} - 1$. If $j \le k_{r_3} - 2$, then the simple path $(A_{r_2}, A_s, C_{r_3, j}, C_{r_3, j-1}, \dots, C_{r_3, 0})$ in $H$ contains $\{A_1, A_2, A_3\}$ (since $C_{r_3, 0} = A_{r_3}$ and $\{A_{r_2}, A_s\}, \{A_s, C_{r_3, j}\} \in E(H)$) and has $2 + j \le k_{r_3} < k_{r_3} + 1 = |E(U)|$ edges, contradicting minimality. Hence $j = k_{r_3} - 1$. This proves the Claim.

*Step 1 (Eliminating unhappy poles).* If no pole is unhappy in $((A_1, A_2, A_3), U)$, proceed to Step 2. Otherwise, pick an unhappy pole; by symmetry of the indices $\{1, 2, 3\}$ (which preserves the *(3-cycle)* condition, as the two cyclic permutations are precisely the fixed-point-free permutations of $\{1, 2, 3\}$), we may relabel so that pole $1$ is unhappy. By the Claim, $\tau_1 = 1$, $k_1 = 1$, and $B_1 \in V(U) \setminus \{A_1, C_*\}$. Note that we cannot have $k_2 = k_3 = 0$.

- *Case A: $k_2 \ge 1$ and $k_3 \ge 1$.* Relabelling $2$ and $3$ if necessary, $B_1 \in V(P_3) \setminus \{C_*\}$, say $B_1 = C_{3, j}$ with $0 \le j \le k_3 - 1$. Since $A_1$ is a leaf of $U$ with sole edge $\{A_1, C_*\}$, $U - A_1 = P_2 \cup P_3$ is a tree containing $B_1, A_2, A_3$; hence $U' := (U - \{A_1, C_*\}) + \{A_1, B_1\}$ is a subtree of $H$ with $V(U') = V(U)$ and $|E(U')| = |E(U)|$, so $((A_1, A_2, A_3), U')$ is still minimum-edge (and leaf-minimal). Since $P_2 \cup P_3$ is the path in $U'$ from $A_2$ to $A_3$ and $A_1$ attaches directly to $B_1 \in V(P_3)$, the median of $U'$ is $C'_* = B_1$, with branches $P'_1 = (A_1, B_1)$ ($k'_1 = 1$), $P'_2$ from $A_2$ through $C_*$ to $B_1$ ($k'_2 = k_2 + (k_3 - j) \ge 2$), and $P'_3 = (C_{3, 0}, \dots, C_{3, j})$ ($k'_3 = j$). Pole $1$ satisfies (a) in $U'$ (since $\tau_1 = 1$ and $C'_{1, 1} = B_1$). Pole $2$ is not unhappy in $U'$ by the Claim applied to $U'$ (since $k'_2 \ge 2$). For pole $3$, if $j = 0$ then $k'_3 = 0$; if $j \ge 1$, then $k_3 \ge j + 1 \ge 2$, so pole $3$ was not unhappy in $U$ by the Claim, and since $V(U') = V(U)$ and $C'_{3, 1} = C_{3, 1}$, pole $3$ is not unhappy in $U'$.

- *Case B: exactly one of $k_2, k_3$ is $0$, and the other is at least $2$.* Relabelling, assume $k_2 = 0$ (so $A_2 = C_*$) and $k_3 \ge 2$. By the Claim, $B_1 = q_3 := C_{3, k_3 - 1}$. Note $U$ is the simple path $(A_1, A_2, q_3, C_{3, k_3 - 2}, \dots, A_3)$ of length $k_3 + 1$, and $\{A_1, q_3\} \in E(H)$.
  - *Subcase B1: $B_2 \neq A_1$.* Set $U' := (U - \{A_1, A_2\}) + \{A_1, q_3\}$. As in Case A, $U'$ is a minimum-edge subtree with $V(U') = V(U)$ and median $C'_* = q_3$, with $P'_1 = (A_1, q_3)$, $P'_2 = (A_2, q_3)$, and $P'_3 = (C_{3, 0}, \dots, q_3)$ ($k'_3 = k_3 - 1 \ge 1$). Pole $1$ satisfies (a). Since $k_3 \ge 2$, pole $3$ was not unhappy in $U$, and $V(U') = V(U)$ with $C'_{3, 1} = C_{3, 1}$, so pole $3$ is not unhappy in $U'$. Suppose for contradiction that pole $2$ is unhappy in $U'$. By the Claim applied to $U'$, $\tau_2 = 1$ and $B_2 \in V(U') \setminus \{A_2, q_3\}$ with $\{A_2, B_2\} \in E(H)$. Since $B_2 \neq A_1$, we have $B_2 = C_{3, j}$ for some $0 \le j \le k_3 - 2$. Then the simple path $(A_1, A_2, C_{3, j}, C_{3, j-1}, \dots, A_3)$ in $H$ contains $\{A_1, A_2, A_3\}$ and has $2 + j \le k_3 < k_3 + 1 = |E(U)|$ edges, contradicting minimality. Hence no pole is unhappy in $U'$.
  - *Subcase B2: $B_2 = A_1$.* We must have $\tau_2 = 1$: if $\tau_2 = 2$, then $A_1 = B_2 \in S_2$, and the simple path $(A_1, q_3, C_{3, k_3 - 2}, \dots, A_3)$ contains $\{A_1, B_2, A_3\}$ and has $k_3 < |E(U)|$ edges, contradicting minimality. Set $U' := (U - \{A_2, q_3\}) + \{A_1, q_3\}$, which is the simple path $(A_2, A_1, q_3, C_{3, k_3 - 2}, \dots, A_3)$ of length $k_3 + 1 = |E(U)|$, hence minimum-edge with median $C'_* = A_1$. Then $k'_1 = 0$, $P'_2 = (A_2, A_1)$ satisfies (a) (as $\tau_2 = 1$ and $B_2 = A_1$), and $k'_3 = k_3 \ge 2$ so pole $3$ is not unhappy by the Claim applied to $U'$.

- *Case C: exactly one of $k_2, k_3$ is $0$, and the other is $1$.* Relabelling, assume $k_2 = 0$ and $k_3 = 1$. Then $A_1, A_2, A_3$ are pairwise distinct, $V(U) = \{A_1, A_2, A_3\}$, $|E(U)| = 2$, $B_1 = A_3$, and $\{A_1, A_2\}, \{A_2, A_3\}, \{A_1, A_3\} \in E(H)$ (a triangle). Observe that for every $r \in \{1, 2, 3\}$, if $B_r \in \{A_1, A_2, A_3\} \setminus \{A_r\}$, then $\tau_r = 1$: otherwise $B_r \in S_r$, and replacing $A_r$ by $B_r$ leaves two vertices of the triangle, spanned by a single edge ($1 < 2 = |E(U)|$).
  - If $B_2 \neq A_1$, let $U'$ be the path $(A_2, A_3, A_1)$ (median $A_3$). Then $k'_3 = 0$; pole $1$ satisfies (a) ($B_1 = A_3$, $\tau_1 = 1$); and $B_2 \neq A_1$ implies $B_2 = A_2$ (b), $B_2 \notin V(U')$ (c), or $B_2 = A_3$ (whence $\tau_2 = 1$, giving (a)).
  - If $B_2 = A_1$ and $B_3 \neq A_2$, then $\tau_2 = 1$; let $U'$ be the path $(A_2, A_1, A_3)$ (median $A_1$). Then $k'_1 = 0$; pole $2$ satisfies (a); and $B_3 \neq A_2$ implies $B_3 = A_3$ (b), $B_3 \notin V(U')$ (c), or $B_3 = A_1$ (whence $\tau_3 = 1$, giving (a)).
  - If $B_2 = A_1$ and $B_3 = A_2$, then $\tau_1 = \tau_2 = \tau_3 = 1$, so $A_r = x_r$ and $B_r = y_r$ for $r = 1, 2, 3$, with $x_1, x_2, x_3$ pairwise distinct and $(y_1, y_2, y_3) = (x_3, x_1, x_2)$, contradicting the assumption that *(3-cycle)* does not hold.

Replacing $U$ by $U'$, we now have admissible pairs $(A_s, B_s)$ and a leaf-minimal subtree $U$ satisfying condition 1 of *(Normal)*.

*Step 2 (Eliminating case-(c) collisions).* (This step no longer preserves minimum edge count, only leaf-minimality.) If condition 2 already holds, we are done. Otherwise there exist distinct $s_1, s_2 \in \{1, 2, 3\}$ with $k_{s_1}, k_{s_2} \ge 1$ and $B_{s_1} = B_{s_2} =: X \notin V(U)$. Let $s_3$ be the remaining index. Since $k_{s_1}, k_{s_2} \ge 1$, we have $A_{s_1} \neq A_{s_2}$; since $A_{s_1}, A_{s_2} \in V(U)$ and $X \notin V(U)$, the three vertices $A_{s_1}, X, A_{s_2}$ are pairwise distinct, and $\{A_{s_1}, X\}, \{X, A_{s_2}\} \in E(H)$.

- *Subcase 2.1: $\tau_{s_1} = \tau_{s_2} = 2$.* Set $(A'_{s_1}, B'_{s_1}) := (X, A_{s_1})$ and $(A'_{s_2}, B'_{s_2}) := (X, A_{s_2})$, both admissible. If $X \in S_{s_3}$, pick an admissible $(A'_{s_3}, B'_{s_3})$ with $A'_{s_3} = X$ and set $U' := (\{X\}, \emptyset)$; then $k'_1 = k'_2 = k'_3 = 0$. If $X \notin S_{s_3}$, apply Lemma 5 to $((x_{s_3}, y_{s_3}), \tau_{s_3})$ and $Z := \{X\}$ to obtain an admissible $(A'_{s_3}, B'_{s_3})$ and a simple path $R$ of length $k \ge 1$ from $A'_{s_3}$ to $X$. Set $U' := R$. Its median is $X$, with $k'_{s_1} = k'_{s_2} = 0$ and $P'_{s_3} = R$, so $U'$ is leaf-minimal; Lemma 5 gives condition 1 for $s_3$ (since $V(U') = V(R) \cup Z$), and condition 2 holds vacuously because at most one pole has $k'_s \ge 1$.

- *Subcase 2.2: at least one of $\tau_{s_1}, \tau_{s_2}$ equals $1$.* Swapping $s_1$ and $s_2$ if needed, assume $\tau_{s_2} = 1$. Set $Z := \{A_{s_1}, X, A_{s_2}\}$ and keep $(A'_{s_2}, B'_{s_2}) := (A_{s_2}, X)$. If $S_{s_3} \cap Z \neq \emptyset$, choose an admissible $(A'_{s_3}, B'_{s_3})$ with $A'_{s_3} \in Z$, and let $R := (A'_{s_3})$ ($k = 0$) and $z_* := A'_{s_3}$. If $S_{s_3} \cap Z = \emptyset$, apply Lemma 5 to $((x_{s_3}, y_{s_3}), \tau_{s_3})$ and $Z$ to obtain an admissible $(A'_{s_3}, B'_{s_3})$ and a simple path $R = (C_0, \dots, C_k)$ ($k \ge 1$) with $C_0 = A'_{s_3}$ and $V(R) \cap Z = \{C_k\}$, and set $z_* := C_k \in Z$.
  - *Subcase 2.2a: $\tau_{s_1} = 1$ or $z_* = A_{s_1}$.* Keep $(A'_{s_1}, B'_{s_1}) := (A_{s_1}, X)$ and let $U' := Q \cup R$, where $Q$ is the $2$-edge simple path $(A_{s_1}, X, A_{s_2})$. Because $V(R) \cap V(Q) = V(R) \cap Z = \{z_*\}$, $U'$ is a tree with $V(U') = V(R) \cup Z$, median $C'_* = z_*$, branch $P'_{s_3} = R$, and branches $P'_{s_1}, P'_{s_2}$ the subpaths of $Q$ from $A_{s_1}, A_{s_2}$ to $z_*$; hence $U' = P'_1 \cup P'_2 \cup P'_3$ is leaf-minimal. If $k'_{s_1} \ge 1$, then $z_* \neq A_{s_1}$, so $\tau_{s_1} = 1$ and $C'_{s_1, 1} = X = B'_{s_1}$ (case (a)). If $k'_{s_2} \ge 1$, then $\tau_{s_2} = 1$ and $C'_{s_2, 1} = X = B'_{s_2}$ (case (a)). If $k'_{s_3} \ge 1$, Lemma 5 ensures $s_3$ satisfies (a), (b), or (c) with respect to $V(R) \cup Z = V(U')$. Thus at most one pole ($s_3$) is in case (c), so condition 2 holds.
  - *Subcase 2.2b: $\tau_{s_1} = 2$ and $z_* \in \{X, A_{s_2}\}$.* Set $(A'_{s_1}, B'_{s_1}) := (X, A_{s_1})$ (admissible since $\tau_{s_1} = 2$) and let $U' := Q' \cup R$, where $Q'$ is the $1$-edge path $(X, A_{s_2})$. Since $V(Q') \subset Z$ and $z_* \in V(Q')$, we have $V(R) \cap V(Q') = \{z_*\}$, so $U'$ is a tree with $V(U') = V(R) \cup \{X, A_{s_2}\} \subset V(R) \cup Z$, median $C'_* = z_*$, branch $P'_{s_3} = R$, and $P'_{s_1}, P'_{s_2}$ the subpaths of $Q'$ to $z_*$; hence $U'$ is leaf-minimal. Note that $A_{s_1} \in Z \setminus \{X, A_{s_2}\}$, so $A_{s_1} \neq z_*$, whence $A_{s_1} \notin V(R)$ and therefore $A_{s_1} \notin V(U')$. If $k'_{s_1} \ge 1$ (i.e. $z_* = A_{s_2}$), then $B'_{s_1} = A_{s_1} \notin V(U')$ (case (c)). If $k'_{s_2} \ge 1$ (i.e. $z_* = X$), then $\tau_{s_2} = 1$ and $C'_{s_2, 1} = X = B'_{s_2}$ (case (a)). If $k'_{s_3} \ge 1$, Lemma 5 gives (a), (b), or $B'_{s_3} \notin V(R) \cup Z$; in the third case $B'_{s_3} \notin V(U')$ (case (c)) and, since $A_{s_1} \in Z$, $B'_{s_3} \neq A_{s_1} = B'_{s_1}$. Hence the only possible case-(c) poles are $s_1$ and $s_3$, and their $B'$-vertices are distinct.

Thus *(Normal)* holds in every case. $\square$

---

## 4. Span-weighted sequences, branch codes, and pole trajectories

### 4.1. Integer span and sequence conventions

For three sites $x_1, x_2, x_3 \in H_{h_0}$ at a common height $h_0$, define their *span*
$$
\operatorname{Span}(x_1, x_2, x_3) := h_0 - x_{1, 1} - x_{2, 2} - x_{3, 3} \in \mathbb{Z},
$$
where $x_{s, a}$ denotes the $a$-th coordinate of $x_s$. Directly from $h_0 = y_1 + y_2 + y_3$ for $y \in H_{h_0}$:
- $\operatorname{Span}(x, x, x) = 0$;
- $\operatorname{Span}(x, y, y) = y_1 - x_1$, $\operatorname{Span}(y, x, y) = y_2 - x_2$, and $\operatorname{Span}(y, y, x) = y_3 - x_3$;
- if $v_3 = v_2 + e_2 - e_3$ and $d = v_{2, 1} - v_{1, 1}$, then $v_{3, 3} = v_{2, 3} - 1$, so
  $$
  \operatorname{Span}(v_1, v_2, v_3) = (v_{2, 1} + v_{2, 2} + v_{2, 3}) - v_{1, 1} - v_{2, 2} - (v_{2, 3} - 1) = d + 1;
  $$
- if $v_1, v_2, v_3 \in H_{h_0}$ and $w_1, w_2, w_3 \in H_{h_0 + T}$, then
  $$
  (w_1 - v_1)_1 + (w_2 - v_2)_2 + (w_3 - v_3)_3 + \operatorname{Span}(w_1, w_2, w_3) = T + \operatorname{Span}(v_1, v_2, v_3).
  $$

Throughout Sections 4–6, fix a parameter $q \in (0, 1)$ and set $z := q^3 \in (0, 1)$. All sequences $f : \mathbb{Z} \to [0, \infty]$ are nonnegative; we write $\|f\|_1 := \sum_{m \in \mathbb{Z}} f(m) \in [0, \infty]$, $\delta_k(m) := \mathbf{1}_{\{m = k\}}$, and $(f * g)(m) := \sum_{j \in \mathbb{Z}} f(j) g(m - j)$ (with $0 \cdot \infty := 0$). By Tonelli's theorem for nonnegative series, convolution is commutative, associative, distributes over arbitrary countable sums, and satisfies $\|f * g\|_1 = \|f\|_1 \|g\|_1$. Write $f^{*0} := \delta_0$ and $f^{*k} := f^{*(k-1)} * f$ for $k \ge 1$. For $c \in \mathbb{Z}$, write $(\mathcal{S}_c f)(m) := f(m - c)$ for the shift operator (so $\mathcal{S}_c f = \delta_c * f$), and for $m_0 \in \mathbb{Z}$, write $(\mathcal{R}_{\ge m_0} f)(m) := f(m)\mathbf{1}_{\{m \ge m_0\}}$.

### 4.2. Symmetrization of the two-pole sequence

For each integer $N \ge 0$ and $s \in \{1, 2, 3\}$, consider $m \mapsto z^{-m} \sum_{w \in H_0 \setminus \{0\},\, w_s = m} F_2^{(N)}(w) \in [0, \infty]$. By $S_3$-invariance of $F_2^{(N)}$ (Lemma 2(4)), this sequence is independent of $s$; denote it by $A_2^{(N)}$. Define its positive-index part $g^{(N)} := \mathcal{R}_{\ge 1} A_2^{(N)}$, so $g^{(N)}(m) = A_2^{(N)}(m)$ for $m \ge 1$ and $g^{(N)}(m) = 0$ for $m \le 0$.

**Lemma 7 (Two-pole symmetrization).** For every $N \ge 0$ and every $z \in (0, 1)$:
1. $A_2^{(N)}(m) = g^{(N)}(m)$ and $A_2^{(N)}(-m) = z^{2m} g^{(N)}(m)$ for all $m \ge 1$.
2. $A_2^{(N)}(0) \le \sum_{m = 1}^\infty z^m g^{(N)}(m)$.
3. $z^{-1} f_{\mathrm{adj}}^{(N)} \le \frac{1}{2} g^{(N)}(1)$, equivalently $f_{\mathrm{adj}}^{(N)} \le \frac{z}{2} g^{(N)}(1)$.

*Proof.*
1. For $m \ge 1$, substituting $u = -w$ and using $F_2^{(N)}(-u) = F_2^{(N)}(u)$ gives
   $$
   A_2^{(N)}(-m) = z^m \sum_{w \in H_0 \setminus \{0\},\, w_1 = -m} F_2^{(N)}(w) = z^m \sum_{u \in H_0 \setminus \{0\},\, u_1 = m} F_2^{(N)}(u) = z^{2m} g^{(N)}(m).
   $$
2. Every $w \in H_0 \setminus \{0\}$ with $w_1 = 0$ has the form $(0, m, -m)$ or $(0, -m, m)$ for a unique integer $m \ge 1$. By $S_3$-invariance (swapping coordinates $1, 2$ and $1, 3$ respectively), $F_2^{(N)}(0, m, -m) = F_2^{(N)}(m, 0, -m)$ and $F_2^{(N)}(0, -m, m) = F_2^{(N)}(m, -m, 0)$. Since $m \ge 1$, $(m, 0, -m)$ and $(m, -m, 0)$ are two distinct elements of $H_0 \setminus \{0\}$ with first coordinate $m$, so
   $$
   F_2^{(N)}(0, m, -m) + F_2^{(N)}(0, -m, m) \le \sum_{u \in H_0 \setminus \{0\},\, u_1 = m} F_2^{(N)}(u) = z^m g^{(N)}(m).
   $$
   Summing over $m \ge 1$ gives part 2.
3. Taking $m = 1$ in the displayed inequality above, $(1, 0, -1)$ and $(1, -1, 0)$ both belong to $\mathcal{F}$, so $2 f_{\mathrm{adj}}^{(N)} \le z g^{(N)}(1)$. $\square$

### 4.3. Branch codes

Let $K$ be a weakly connected excuse-DAG as in Lemma 4 (in $\{h_0 \le h \le h_0 + N\}$, $|V(K)| \ge 2$), with cause graph $H_K$ at height $h_1 := h_0 + 1$. For a vertex $v' \in V(K) \cap H_{h_0}$ and a colour $s \in \{1, 2, 3\}$, define its *colour-$s$ excuse datum* $(\tau, x, y)$ as follows:
- if $v' + e_s \in \operatorname{Exc}_K(v')$, set $\tau := 1$, let $x := v' + e_a$ be the other element of $\operatorname{Exc}_K(v')$ (so $a \neq s$), and set $y := v' + e_s$;
- if $v' + e_s \notin \operatorname{Exc}_K(v')$, set $\tau := 2$ and let $x, y$ be the two elements of $\operatorname{Exc}_K(v')$ in lexicographic order (so $\{x, y\} = \{v' + e_b, v' + e_c\}$ with $\{b, c\} = \{1, 2, 3\} \setminus \{s\}$).

Writing $C(u) \in V(H_K)$ for the weak component of $K_{\ge h_1}$ containing $u \in V(K) \cap H_{h_1}$, we have either $C(x) = C(y)$ or $\{C(x), C(y)\} \in E(H_K)$ (witnessed by the fork $(x, y)$). Given any admissible pair $(A, B)$ for $((C(x), C(y)), \tau)$, define the corresponding ordered site pair $(u, w)$ by $(u, w) := (x, y)$ if $A = C(x)$, and $(u, w) := (y, x)$ if $A = C(y) \neq C(x)$ (only possible when $\tau = 2$). Note that in all cases $u \in V(A) \cap H_{h_1}$, $w \in V(B) \cap H_{h_1}$, $u \neq w$ (even when $A = B$), $u - v' \in \mathcal{O}_s(1)$ (so $u_s = v'_s$), and $w - u \in \mathcal{D}_s$.

Now fix $s \in \{1, 2, 3\}$ and define three disjoint countable sets of *branch codes* of colour $s$:
- $\mathcal{B}_s^{\mathrm{C}} := \{(\mathrm{C}, a) : a \in \{1, 2, 3\} \setminus \{s\}\}$.
- $\mathcal{B}_s^{\mathrm{Dr}} := \{(\mathrm{Dr}, a, ((\delta_1, \phi_2), \dots, (\delta_{k-1}, \phi_k))) : k \ge 2,\; a \in \{1, 2, 3\} \setminus \{s\},\; \delta_j \in H_0,\; \phi_{j+1} \in \mathcal{F}\}$.
- $\mathcal{B}_s^{\mathrm{Drp}} := \{(\mathrm{Drp}, \eta, \phi_1, ((\delta_1, \phi_2), \dots, (\delta_{k-1}, \phi_k))) : k \ge 1,\; \eta \in \mathcal{H}_s,\; \phi_1 \in \mathcal{F},\; \delta_j \in H_0,\; \phi_{j+1} \in \mathcal{F}\}$, where the *head* set is
  $$
  \mathcal{H}_s := \{(\mathrm{2p}, \delta_0) : \delta_0 \in H_0 \setminus \{0\}\} \sqcup \{(\mathrm{b}, \xi) : \xi \in \mathcal{D}_s\} \sqcup \{(\mathrm{c}, \xi) : \xi \in \mathcal{D}_s\}.
  $$
Set $\mathcal{B}_s^r := \mathcal{B}_s^{\mathrm{C}} \sqcup \mathcal{B}_s^{\mathrm{Dr}}$ and $\mathcal{B}_s := \mathcal{B}_s^r \sqcup \mathcal{B}_s^{\mathrm{Drp}}$.

For each $\beta \in \mathcal{B}_s$, define its *displacement* $\Delta(\beta) \in \mathbb{Z}^3$, its *span* $\sigma_s(\beta) := (\Delta(\beta))_s \in \mathbb{Z}$, its *weight* $\operatorname{wt}^{(N_0)}(\beta) \in [0, 1]$ (at any horizon $N_0 \ge 0$), and—given an *anchor* $\alpha \in \mathbb{Z}^3$ with $h(\alpha) = h_1 - 1$ if $\beta \in \mathcal{B}_s^r$ and $h(\alpha) = h_1$ if $\beta \in \mathcal{B}_s^{\mathrm{Drp}}$—its finite list of *pole sets* $\mathcal{P}_s(\alpha, \beta)$ (each a nonempty subset of $H_{h_1}$ of size $1$ or $2$):
1. $\beta = (\mathrm{C}, a)$: $\Delta(\beta) := e_s$ ($h = 1$, $\sigma_s = 1$), $\mathcal{P}_s(\alpha, \beta) := (\{\alpha + e_a\})$, $\operatorname{wt}^{(N_0)}(\beta) := F_1^{(N_0)}$.
2. $\beta = (\mathrm{Dr}, a, ((\delta_j, \phi_{j+1}))_{j=1}^{k-1})$: set $x_1 := \alpha + e_s$, and recursively $y_j := x_j + \delta_j$, $x_{j+1} := y_j + \phi_{j+1}$ for $1 \le j \le k - 1$. Then $\Delta(\beta) := e_s + \sum_{j=1}^{k-1}(\delta_j + \phi_{j+1})$ (so $x_k = \alpha + \Delta(\beta)$, $h(\Delta(\beta)) = 1$, $\sigma_s(\beta) = 1 + \sum_{j=1}^{k-1}(\delta_{j, s} + \phi_{j+1, s})$),
   $$
   \mathcal{P}_s(\alpha, \beta) := (\{\alpha + e_a\}, \{x_1, y_1\}, \dots, \{x_{k-1}, y_{k-1}\}), \qquad \operatorname{wt}^{(N_0)}(\beta) := F_1^{(N_0)} \prod_{j=1}^{k-1} \overline{F}_2^{(N_0)}(\delta_j).
   $$
3. $\beta = (\mathrm{Drp}, \eta, \phi_1, ((\delta_j, \phi_{j+1}))_{j=1}^{k-1})$:
   - if $\eta = (\mathrm{2p}, \delta_0)$, set $y_0 := \alpha + \delta_0$, head pole-set list $(\{\alpha, y_0\})$, head weight $F_2^{(N_0)}(\delta_0)$;
   - if $\eta = (\mathrm{b}, \xi)$, set $\delta_0 := 0$, $y_0 := \alpha$, head pole-set list $(\{\alpha, \alpha + \xi\})$, head weight $f_{\mathrm{adj}}^{(N_0)}$;
   - if $\eta = (\mathrm{c}, \xi)$, set $\delta_0 := 0$, $y_0 := \alpha$, head pole-set list $(\{\alpha\}, \{\alpha + \xi\})$, head weight $(F_1^{(N_0)})^2$.

   Then set $x_1 := y_0 + \phi_1$, and $y_j := x_j + \delta_j$, $x_{j+1} := y_j + \phi_{j+1}$ for $1 \le j \le k - 1$. Define $\Delta(\beta) := \delta_0 + \phi_1 + \sum_{j=1}^{k-1}(\delta_j + \phi_{j+1})$ (so $x_k = \alpha + \Delta(\beta)$, $h(\Delta(\beta)) = 0$, $\sigma_s(\beta) = \delta_{0, s} + \phi_{1, s} + \sum_{j=1}^{k-1}(\delta_{j, s} + \phi_{j+1, s})$), let $\mathcal{P}_s(\alpha, \beta)$ be the head pole-set list followed by $\{x_1, y_1\}, \dots, \{x_{k-1}, y_{k-1}\}$, and let $\operatorname{wt}^{(N_0)}(\beta)$ be the head weight times $\prod_{j=1}^{k-1} \overline{F}_2^{(N_0)}(\delta_j)$.

Notice that for every $\beta \in \mathcal{B}_s$, every anchor $\alpha$, and every $N_0 \ge 0$, $\prod_{S \in \mathcal{P}_s(\alpha, \beta)} \mathbb{P}(E_{N_0}(S)) = \operatorname{wt}^{(N_0)}(\beta)$ (since $\xi \in \mathcal{D}_s \subset \mathcal{F}$ implies $\mathbb{P}(E_{N_0}(\{\alpha, \alpha + \xi\})) = f_{\mathrm{adj}}^{(N_0)}$).

**Definition (Derived sequences at horizon $N_0$).** Given any $N_0 \ge 0$, write $F_1 = F_1^{(N_0)}$, $A_2 = A_2^{(N_0)}$, $f_{\mathrm{adj}} = f_{\mathrm{adj}}^{(N_0)}$ (suppressing the superscript $(N_0)$ when fixed), and define on $\mathbb{Z}$ (with values in $[0, \infty]$):
$$
\begin{aligned}
\Phi &:= \frac{2}{z}\delta_1 + 2\delta_0 + 2z\delta_{-1}, &
B_2 &:= F_1 \delta_0 + A_2, &
U &:= \Phi * B_2, &
G &:= \sum_{j = 0}^\infty U^{*j}, \\
W_{\mathrm{C}} &:= \frac{2 F_1}{z}\delta_1, &
W_{\mathrm{Dr}} &:= W_{\mathrm{C}} * (U * G), &
W_r &:= W_{\mathrm{C}} + W_{\mathrm{Dr}}, \\
J_0 &:= A_2 + (4 f_{\mathrm{adj}} + 4 F_1^2)\delta_0, &
W_{\mathrm{rp}} &:= J_0 * \Phi * G, &
W_{\mathrm{D}} &:= W_{\mathrm{Dr}} + W_{\mathrm{rp}}.
\end{aligned}
$$
When we need to display the horizon we write $B_2^{(N_0)}, U^{(N_0)}, W_{\mathrm{C}}^{(N_0)}$, etc.; every one of these sequences is pointwise nondecreasing in $N_0$.

**Lemma 8 (Branch encoding and generating sequences).**
1. *(Encoding.)* Let $K$ be as in Lemma 4 with $h_1 = h_0 + 1$, let $v' \in V(K) \cap H_{h_0}$ have colour-$s$ excuse datum $(\tau, x, y)$, let $(A, B)$ be admissible for $((C(x), C(y)), \tau)$ with corresponding site pair $(u, w)$, let $V_{\mathrm{forb}} \subset V(H_K)$, and let $R = (C_0, C_1, \dots, C_k)$ ($k \ge 1$) be a simple path in $H_K$ with $C_0 = A$ and $V(R) \subset V_{\mathrm{forb}}$ satisfying (a) $\tau = 1, B \neq A, C_1 = B$, or (b) $B = A$, or (c) $B \notin V_{\mathrm{forb}}$. Then there exist a branch code $\beta \in \mathcal{B}_s$ and a site $x_k \in V(C_k) \cap H_{h_1}$ such that, setting $\alpha := v'$ if $\beta \in \mathcal{B}_s^r$ and $\alpha := u$ if $\beta \in \mathcal{B}_s^{\mathrm{Drp}}$:
   - $x_k = \alpha + \Delta(\beta)$ and $\sigma_s(\beta) = (x_k - v')_s$;
   - the pole sets in $\mathcal{P}_s(\alpha, \beta)$ are contained in pairwise distinct components from $\{C_0, \dots, C_{k-1}\}$ (together with $B$ if and only if case (c) holds and $\beta$ has head $(\mathrm{c}, w - u)$).
2. *(Generating sequences.)* For every $s \in \{1, 2, 3\}$, every $N_0 \ge 0$, every $m \in \mathbb{Z}$, and each $\star \in \{\mathrm{C}, \mathrm{Dr}, \mathrm{Drp}\}$,
   $$
   \sum_{\beta \in \mathcal{B}_s^\star,\; \sigma_s(\beta) = m} z^{-m} \operatorname{wt}^{(N_0)}(\beta) = W_\star^{(N_0)}(m),
   $$
   where $W_{\mathrm{Drp}}^{(N_0)} := W_{\mathrm{rp}}^{(N_0)}$. (In particular, the right-hand side is independent of $s$.)

*Proof.*
1. For each $j \in \{0, \dots, k - 1\}$, since $\{C_j, C_{j+1}\} \in E(H_K)$, pick a fork $(y_j, x_{j+1})$ from $C_j$ to $C_{j+1}$ (so $y_j \in V(C_j) \cap H_{h_1}$, $x_{j+1} \in V(C_{j+1}) \cap H_{h_1}$, and $\phi_{j+1} := x_{j+1} - y_j \in \mathcal{F}$).
   - In case (a), replace $(y_0, x_1)$ by the designated fork $(u, w)$ (since $u = v' + e_a \in V(C_0)$ with $a \neq s$ and $w = v' + e_s \in V(B) = V(C_1)$). For $1 \le j \le k - 1$, set $\delta_j := y_j - x_j \in H_0$. If $k = 1$, set $\beta := (\mathrm{C}, a)$; if $k \ge 2$, set $\beta := (\mathrm{Dr}, a, ((\delta_j, \phi_{j+1}))_{j=1}^{k-1})$. With $\alpha = v'$, $x_k = v' + \Delta(\beta)$, $\sigma_s(\beta) = (x_k - v')_s$, and the $k$ pole sets $\{u\}, \{x_1, y_1\}, \dots, \{x_{k-1}, y_{k-1}\}$ lie in $C_0, C_1, \dots, C_{k-1}$, which are pairwise distinct because $R$ is simple.
   - In case (b) or (c), set $\delta_0 := y_0 - u \in H_0$ and $\delta_j := y_j - x_j \in H_0$ for $1 \le j \le k - 1$. If $\delta_0 \neq 0$, set $\eta := (\mathrm{2p}, \delta_0)$ (pole set $\{u, y_0\} \subset V(C_0)$). If $\delta_0 = 0$ and $B = C_0$ (case (b)), set $\eta := (\mathrm{b}, w - u)$ (since $w - u \in \mathcal{D}_s$ and $\{u, w\} \subset V(C_0)$). If $\delta_0 = 0$ and $B \notin V_{\mathrm{forb}}$ (case (c)), set $\eta := (\mathrm{c}, w - u)$ (pole sets $\{u\} \subset V(C_0)$ and $\{w\} \subset V(B)$). Set $\beta := (\mathrm{Drp}, \eta, \phi_1, ((\delta_j, \phi_{j+1}))_{j=1}^{k-1})$. With $\alpha = u$, $x_k = u + \Delta(\beta)$, and since $u_s = v'_s$, $\sigma_s(\beta) = (x_k - u)_s = (x_k - v')_s$. Since $R$ is simple and $B \notin V_{\mathrm{forb}} \supset V(R)$ in case (c), the witnessing components $C_0, \dots, C_{k-1}$ (and $B$, when $\eta = (\mathrm{c}, w - u)$) are pairwise distinct.
2. Let $\{b, c\} = \{1, 2, 3\} \setminus \{s\}$. In $\mathcal{F}$, the elements with $\phi_s = 1$ are $e_s - e_b, e_s - e_c$; with $\phi_s = 0$ are $e_b - e_c, e_c - e_b$; with $\phi_s = -1$ are $e_b - e_s, e_c - e_s$. Thus $\sum_{\phi \in \mathcal{F},\, \phi_s = m} z^{-m} = \Phi(m)$. Similarly $\sum_{\delta \in H_0,\, \delta_s = m} z^{-m} \overline{F}_2(\delta) = F_1 \delta_0(m) + A_2(m) = B_2(m)$ (using $S_3$-invariance of $A_2$). Hence by Tonelli's theorem, summing $z^{-(\delta_s + \phi_s)} \overline{F}_2(\delta)$ over $(\delta, \phi) \in H_0 \times \mathcal{F}$ with $\delta_s + \phi_s = m$ yields $(B_2 * \Phi)(m) = U(m)$, and summing over $j$-tuples yields $U^{*j}(m)$. For $\mathcal{B}_s^{\mathrm{C}}$, there are $2$ choices of $a \neq s$, each with $\sigma_s = 1$ and weight $F_1$, giving $(2 F_1 / z)\delta_1 = W_{\mathrm{C}}$. For $\mathcal{B}_s^{\mathrm{Dr}}$, summing over $j = k - 1 \ge 1$ gives $W_{\mathrm{C}} * \sum_{j=1}^\infty U^{*j} = W_{\mathrm{C}} * (U * G) = W_{\mathrm{Dr}}$. For $\mathcal{B}_s^{\mathrm{Drp}}$, since $|\mathcal{D}_s| = 4$, the head $\eta \in \mathcal{H}_s$ contributes $A_2 + 4 f_{\mathrm{adj}} \delta_0 + 4 F_1^2 \delta_0 = J_0$, $\phi_1$ contributes $\Phi$, and the $(k-1)$-tuple ($k - 1 \ge 0$) contributes $\sum_{j=0}^\infty U^{*j} = G$, giving $J_0 * \Phi * G = W_{\mathrm{rp}}$. $\square$

### 4.4. Pole trajectories and scalar tail bounds

Fix $s \in \{1, 2, 3\}$ and an integer $n \ge 0$. A *pole trajectory* $\gamma \in \mathcal{T}_s(n)$ is a tuple
$$
\gamma = \bigl(\nu;\; (r_1, d_1, \beta_1), \dots, (r_\nu, d_\nu, \beta_\nu);\; d_{\mathrm{fin}}\bigr)
$$
where $\nu \ge 0$ is an integer; $r_1, \dots, r_\nu \ge 1$ are integers with $\sum_{i=1}^\nu r_i \le n$; $r_{\mathrm{fin}} := n - \sum_{i=1}^\nu r_i \ge 0$; each $\beta_i \in \mathcal{B}_s$; each $d_i \in \mathcal{O}_s(\ell_i)$ where $\ell_i := r_i - 1$ if $\beta_i \in \mathcal{B}_s^r$ and $\ell_i := r_i$ if $\beta_i \in \mathcal{B}_s^{\mathrm{Drp}}$; and $d_{\mathrm{fin}} \in \mathcal{O}_s(r_{\mathrm{fin}})$.

Define its *class* $\chi(\gamma) \in \{0, \mathrm{C}, \mathrm{D}\}$ by: $\chi(\gamma) = 0$ if $\nu = 0$; $\chi(\gamma) = \mathrm{C}$ if $\nu \ge 1$ and $\beta_i \in \mathcal{B}_s^{\mathrm{C}}$ for all $1 \le i \le \nu$; and $\chi(\gamma) = \mathrm{D}$ otherwise (i.e. at least one $\beta_i \in \mathcal{B}_s^{\mathrm{Dr}} \cup \mathcal{B}_s^{\mathrm{Drp}}$). Define its *first ordinary length* $L(\gamma)$ and *first ordinary displacement* $d_{\mathrm{first}}(\gamma) \in \mathcal{O}_s(L(\gamma))$ by $(L(\gamma), d_{\mathrm{first}}(\gamma)) := (n, d_{\mathrm{fin}})$ if $\nu = 0$, and $(\ell_1, d_1)$ if $\nu \ge 1$. Define
$$
\Delta(\gamma) := \sum_{i=1}^\nu \bigl(d_i + \Delta(\beta_i)\bigr) + d_{\mathrm{fin}}, \qquad R(\gamma) := \Delta(\gamma) - d_{\mathrm{first}}(\gamma), \qquad \sigma_s(\gamma) := \sum_{i=1}^\nu \sigma_s(\beta_i), \qquad \operatorname{wt}^{(N_0)}(\gamma) := \prod_{i=1}^\nu \operatorname{wt}^{(N_0)}(\beta_i)
$$
(empty sum $0$, empty product $1$). Since $h(d_i + \Delta(\beta_i)) = \ell_i + h(\Delta(\beta_i)) = r_i$ for both $\beta_i \in \mathcal{B}_s^r$ and $\beta_i \in \mathcal{B}_s^{\mathrm{Drp}}$, we have $h(\Delta(\gamma)) = n$; and since every $d_i$ and $d_{\mathrm{fin}}$ has $s$-coordinate $0$, we have $(\Delta(\gamma))_s = \sigma_s(\gamma)$.

Let $\widetilde{\mathcal{T}}_s(n)$ be the set of *reduced* pole trajectories $\tilde\gamma$ obtained from $\gamma \in \mathcal{T}_s(n)$ by omitting $d_{\mathrm{first}}(\gamma)$ (retaining $\nu$, all $r_i$ and $\beta_i$, $d_2, \dots, d_\nu$, and $d_{\mathrm{fin}}$ when $\nu \ge 1$). Note that $\chi(\tilde\gamma)$, $L(\tilde\gamma)$, $R(\tilde\gamma)$, $\sigma_s(\tilde\gamma)$, and $\operatorname{wt}^{(N_0)}(\tilde\gamma)$ depend only on $\tilde\gamma$, and $\mathcal{T}_s(n)$ is in bijection with $\{(\tilde\gamma, d) : \tilde\gamma \in \widetilde{\mathcal{T}}_s(n),\; d \in \mathcal{O}_s(L(\tilde\gamma))\}$. More generally, for any integer $t \ge 0$, define the set of *$t$-extended* pole trajectories
$$
\mathcal{T}_s^{(t)}(n) := \{(\tilde\gamma, d) : \tilde\gamma \in \widetilde{\mathcal{T}}_s(n),\; d \in \mathcal{O}_s(t + L(\tilde\gamma))\},
$$
so $\mathcal{T}_s^{(0)}(n)$ identifies with $\mathcal{T}_s(n)$. For $\hat\gamma = (\tilde\gamma, d) \in \mathcal{T}_s^{(t)}(n)$, set $\Delta(\hat\gamma) := d + R(\tilde\gamma)$ (so $h(\Delta(\hat\gamma)) = t + n$ and $(\Delta(\hat\gamma))_s = \sigma_s(\tilde\gamma)$), $\chi(\hat\gamma) := \chi(\tilde\gamma)$, $\sigma_s(\hat\gamma) := \sigma_s(\tilde\gamma)$, and $\operatorname{wt}^{(N_0)}(\hat\gamma) := \operatorname{wt}^{(N_0)}(\tilde\gamma)$.

Given $h_0 \in \mathbb{Z}$, a starting point $v_{\mathrm{pre}} \in H_{h_0 - t}$, and $\hat\gamma = (\tilde\gamma, d) \in \mathcal{T}_s^{(t)}(n)$, *decoding* $\hat\gamma$ from $v_{\mathrm{pre}}$ defines: if $\nu = 0$, the empty list of events and endpoint $v_{\mathrm{pre}} + d \in H_{h_0 + n}$; if $\nu \ge 1$, set $t_i := r_1 + \dots + r_i \in \{1, \dots, n\}$, $\alpha_1 := v_{\mathrm{pre}} + d \in H_{h_0 + \ell_1}$, $z_1 := \alpha_1 + \Delta(\beta_1) \in H_{h_0 + t_1}$, and recursively for $i = 2, \dots, \nu$, $\alpha_i := z_{i-1} + d_i \in H_{h_0 + t_{i-1} + \ell_i}$ and $z_i := \alpha_i + \Delta(\beta_i) \in H_{h_0 + t_i}$, with endpoint $z_\nu + d_{\mathrm{fin}} = v_{\mathrm{pre}} + \Delta(\hat\gamma) \in H_{h_0 + n}$, and the list of (pole-set, step) pairs $\mathcal{E}_s(v_{\mathrm{pre}}, \hat\gamma) := \bigl((S, t_i) : 1 \le i \le \nu,\; S \in \mathcal{P}_s(\alpha_i, \beta_i)\bigr)$ (note each $S \subset H_{h_0 + t_i}$). Crucially, if $\gamma = (\tilde\gamma, d_{\mathrm{first}}) \in \mathcal{T}_s(n)$ is decoded from $v_1 = v_{\mathrm{pre}} + d_{\mathrm{pre}}$ with $d_{\mathrm{pre}} \in \mathcal{O}_s(t)$, then $\hat\gamma := (\tilde\gamma, d_{\mathrm{pre}} + d_{\mathrm{first}}) \in \mathcal{T}_s^{(t)}(n)$ decoded from $v_{\mathrm{pre}}$ satisfies $v_{\mathrm{pre}} + (d_{\mathrm{pre}} + d_{\mathrm{first}}) = v_1 + d_{\mathrm{first}}$, hence produces the exact same endpoint and the exact same list $\mathcal{E}_s(v_{\mathrm{pre}}, \hat\gamma) = \mathcal{E}_s(v_1, \gamma)$.

For a fixed horizon $N_0 \ge 0$, $\chi \in \{0, \mathrm{C}, \mathrm{D}\}$, $n \ge 0$, and $t \ge 0$, define the generating sequences (independent of $s$ by Lemma 8(2) and $|\mathcal{O}_s(\ell)| = \ell + 1$, as verified in Lemma 9):
$$
\begin{aligned}
P_\chi^{(t)}[n](m) &:= \sum_{\substack{\hat\gamma \in \mathcal{T}_s^{(t)}(n) \\ \chi(\hat\gamma) = \chi,\; \sigma_s(\hat\gamma) = m}} q^n z^{-m} \operatorname{wt}^{(N_0)}(\hat\gamma), &
\tilde P_\chi[n](m) &:= \sum_{\substack{\tilde\gamma \in \widetilde{\mathcal{T}}_s(n) \\ \chi(\tilde\gamma) = \chi,\; \sigma_s(\tilde\gamma) = m}} q^n z^{-m} \operatorname{wt}^{(N_0)}(\tilde\gamma).
\end{aligned}
$$
Write $P_\chi[n] := P_\chi^{(0)}[n]$, $P[n] := P_0[n] + P_{\mathrm{C}}[n] + P_{\mathrm{D}}[n]$, $\tilde P[n] := \tilde P_0[n] + \tilde P_{\mathrm{C}}[n] + \tilde P_{\mathrm{D}}[n]$, and $P^{(t)}[n] := \sum_\chi P_\chi^{(t)}[n]$.

**Lemma 9 (Pole-trajectory properties, recurrences, and tail bounds).** Fix $N_0 \ge 0$ and suppress the superscript $(N_0)$ on the derived sequences of Section 4.3.
1. *(Coordinate monotonicity.)* For any $\hat\gamma \in \mathcal{T}_s^{(t)}(n)$: if $\chi(\hat\gamma) = 0$, then $\Delta(\hat\gamma) \in \mathbb{Z}_{\ge 0}^3$ and $(\Delta(\hat\gamma))_s = 0$; if $\chi(\hat\gamma) = \mathrm{C}$, then $\Delta(\hat\gamma) \in \mathbb{Z}_{\ge 0}^3$ and $(\Delta(\hat\gamma))_s \ge 1$.
2. *(Extension identity.)* For all $t \ge 0$, $n \ge 0$, and $\chi \in \{0, \mathrm{C}, \mathrm{D}\}$, $P_\chi^{(t)}[n] = P_\chi[n] + t \tilde P_\chi[n]$, and hence $P^{(t)}[n] = P[n] + t \tilde P[n]$.
3. *(Positive recurrences.)* For any family $(X[j])_{j \ge 0}$ of nonnegative sequences, define $S_1(X)[0] = S_r(X)[0] = 0$ and, for $n \ge 1$,
   $$
   S_1(X)[n] := q\bigl(X[n-1] + S_1(X)[n-1]\bigr), \qquad S_r(X)[n] := S_1(X)[n] + q\, S_r(X)[n-1].
   $$
   Then $S_1(X)[n] = \sum_{r=1}^n q^r X[n-r]$ and $S_r(X)[n] = \sum_{r=1}^n r q^r X[n-r]$. Moreover, $P_0[0] = \tilde P_0[0] = \delta_0$, $P_{\mathrm{C}}[0] = P_{\mathrm{D}}[0] = \tilde P_{\mathrm{C}}[0] = \tilde P_{\mathrm{D}}[0] = 0$, and for every $n \ge 1$ (writing $P_{0\mathrm{C}} := P_0 + P_{\mathrm{C}}$):
   $$
   \begin{aligned}
   P_0[n] &= (n + 1) q^n \delta_0, &
   \tilde P_0[n] &= q^n \delta_0, \\
   P_{\mathrm{C}}[n] &= \frac{2 F_1}{z}\, \mathcal{S}_1\bigl(S_r(P_{0\mathrm{C}})[n]\bigr), &
   \tilde P_{\mathrm{C}}[n] &= \frac{2 F_1}{z}\, \mathcal{S}_1\bigl(S_1(P_{0\mathrm{C}})[n]\bigr), \\
   P_{\mathrm{D}}[n] &= \frac{2 F_1}{z}\, \mathcal{S}_1\bigl(S_r(P_{\mathrm{D}})[n]\bigr) + W_{\mathrm{Dr}} * S_r(P)[n] + W_{\mathrm{rp}} * \bigl(S_r(P)[n] + S_1(P)[n]\bigr), \\
   \tilde P_{\mathrm{D}}[n] &= \frac{2 F_1}{z}\, \mathcal{S}_1\bigl(S_1(P_{\mathrm{D}})[n]\bigr) + W_{\mathrm{D}} * S_1(P)[n].
   \end{aligned}
   $$
   In particular, $P_\chi[n]$ and $\tilde P_\chi[n]$ are independent of $s$ and pointwise nondecreasing in $N_0$.
4. *(Scalar norms and monotonicity.)* Set $\mu_r := \|W_r\|_1$, $\mu_{\mathrm{rp}} := \|W_{\mathrm{rp}}\|_1$, $\pi_n := \|P[n]\|_1$, and $\tilde\pi_n := \|\tilde P[n]\|_1$. Then $\pi_0 = \tilde\pi_0 = 1$, and for all $n \ge 1$,
   $$
   \pi_n = (n + 1) q^n + \sum_{r=1}^n q^r \bigl(r \mu_r + (r + 1) \mu_{\mathrm{rp}}\bigr) \pi_{n - r}, \qquad
   \tilde\pi_n = q^n + \sum_{r=1}^n q^r (\mu_r + \mu_{\mathrm{rp}}) \pi_{n - r}.
   $$
   Consequently, $\tilde\pi_n \le \pi_n$ for all $n \ge 0$, and $q \pi_{n-1} \le \pi_n$ and $q \tilde\pi_{n-1} \le \tilde\pi_n$ for all $n \ge 1$.
5. *(Exponential tail bound.)* Suppose $\mu_r \le \bar\mu_r < \infty$ and $\mu_{\mathrm{rp}} \le \bar\mu_{\mathrm{rp}} < \infty$. Let $\lambda \in (q, 1)$, set $y := q / \lambda \in (0, 1)$, and suppose
   $$
   \bar\Delta_\lambda := (1 - y)^2 - \bar\mu_r y - \bar\mu_{\mathrm{rp}} y(2 - y) > 0.
   $$
   Define $\bar\Pi_\lambda := 1 / \bar\Delta_\lambda$ and $\bar{\tilde\Pi}_\lambda := \bigl(1 + (\bar\mu_r + \bar\mu_{\mathrm{rp}}) y \bar\Pi_\lambda\bigr) / (1 - y)$. Then for every $n \ge 0$, $\pi_n \le \bar\Pi_\lambda \lambda^n$ and $\tilde\pi_n \le \bar{\tilde\Pi}_\lambda \lambda^n$. In particular, for every integer $T_1 \ge 0$,
   $$
   \sum_{T = T_1 + 1}^\infty \pi_T \tilde\pi_T^2 \le \bar\Pi_\lambda \bar{\tilde\Pi}_\lambda^2 \frac{\lambda^{3(T_1 + 1)}}{1 - \lambda^3}.
   $$

*Proof.*
1. Every ordinary displacement lies in $\mathbb{Z}_{\ge 0}^3$ with $s$-coordinate $0$, and every $\beta \in \mathcal{B}_s^{\mathrm{C}}$ has $\Delta(\beta) = e_s \in \mathbb{Z}_{\ge 0}^3$ with $s$-coordinate $1$. Summing gives both claims.
2. For each $\tilde\gamma \in \widetilde{\mathcal{T}}_s(n)$, there are $|\mathcal{O}_s(t + L(\tilde\gamma))| = (L(\tilde\gamma) + 1) + t = |\mathcal{O}_s(L(\tilde\gamma))| + t$ choices of $d$, none of which affects $\chi$, $\sigma_s$, or $\operatorname{wt}^{(N_0)}$. Summing over $\tilde\gamma$ yields $P_\chi^{(t)}[n] = P_\chi[n] + t \tilde P_\chi[n]$.
3. The formulas for $S_1(X)[n]$ and $S_r(X)[n]$ hold at $n = 0$ (empty sums). Inductively, for $n \ge 1$,
   $$
   S_1(X)[n] = q X[n-1] + \sum_{r=1}^{n-1} q^{r+1} X[n-1-r] = \sum_{r'=1}^n q^{r'} X[n - r'],
   $$
   $$
   S_r(X)[n] = \sum_{r'=1}^n q^{r'} X[n - r'] + \sum_{r=1}^{n-1} r q^{r+1} X[n-1-r] = \sum_{r'=1}^n q^{r'} X[n - r'] + \sum_{r'=2}^n (r' - 1) q^{r'} X[n - r'] = \sum_{r'=1}^n r' q^{r'} X[n - r'].
   $$
   Hence $S_r(X)[n] + S_1(X)[n] = \sum_{r=1}^n (r + 1) q^r X[n - r]$.

   For $n = 0$, the unique trajectory has $\nu = 0$ and $d_{\mathrm{fin}} = 0$, giving the initial values. For $n \ge 1$, trajectories with $\nu = 0$ give $|\mathcal{O}_s(n)| q^n \delta_0 = (n+1) q^n \delta_0$ in $P_0[n]$ and $q^n \delta_0$ in $\tilde P_0[n]$. Every trajectory in $\mathcal{T}_s(n)$ (resp. $\widetilde{\mathcal{T}}_s(n)$) with $\nu \ge 1$ decomposes uniquely into its first split time $r = r_1 \in \{1, \dots, n\}$, its first branch $\beta_1 \in \mathcal{B}_s$, its first ordinary displacement $d_1 \in \mathcal{O}_s(\ell_1)$ (resp. omitted, factor $1$), and a full suffix trajectory $\gamma' \in \mathcal{T}_s(n - r)$, with $q^n = q^r q^{n-r}$, $\sigma_s(\gamma) = \sigma_s(\beta_1) + \sigma_s(\gamma')$, and $\operatorname{wt}(\gamma) = \operatorname{wt}(\beta_1)\operatorname{wt}(\gamma')$. We have $|\mathcal{O}_s(\ell_1)| = r$ if $\beta_1 \in \mathcal{B}_s^r$ and $r + 1$ if $\beta_1 \in \mathcal{B}_s^{\mathrm{Drp}}$. Moreover, $\chi(\gamma) = \mathrm{C}$ iff $\beta_1 \in \mathcal{B}_s^{\mathrm{C}}$ and $\chi(\gamma') \in \{0, \mathrm{C}\}$; and $\chi(\gamma) = \mathrm{D}$ iff either ($\beta_1 \in \mathcal{B}_s^{\mathrm{C}}$ and $\chi(\gamma') = \mathrm{D}$), or $\beta_1 \in \mathcal{B}_s^{\mathrm{Dr}}$ (any $\gamma'$), or $\beta_1 \in \mathcal{B}_s^{\mathrm{Drp}}$ (any $\gamma'$). Applying Lemma 8(2), Tonelli's theorem, $W_{\mathrm{C}} * Y = (2 F_1 / z)\mathcal{S}_1 Y$, and $W_{\mathrm{Dr}} + W_{\mathrm{rp}} = W_{\mathrm{D}}$ yields all six equations. Independence of $s$ and monotonicity in $N_0$ follow by induction on $n$.
4. Summing the three equations for $P_0[n], P_{\mathrm{C}}[n], P_{\mathrm{D}}[n]$ (using $S_r(P_{0\mathrm{C}}) + S_r(P_{\mathrm{D}}) = S_r(P)$ and $W_{\mathrm{C}} + W_{\mathrm{Dr}} = W_r$) and likewise for $\tilde P[n]$ (using $W_{\mathrm{C}} + W_{\mathrm{D}} = W_r + W_{\mathrm{rp}}$), then taking $\|\cdot\|_1$, gives the two scalar recurrences. Since $1 \le n + 1$ and $1 \le r \le r + 1$ for $r \ge 1$, $\tilde\pi_n \le \pi_n$ holds term by term. For $n \ge 1$, substituting $r' = r + 1$ gives
   $$
   q \pi_{n-1} = n q^n + \sum_{r'=2}^n q^{r'} \bigl((r'-1)\mu_r + r' \mu_{\mathrm{rp}}\bigr)\pi_{n - r'} \le \pi_n, \qquad
   q \tilde\pi_{n-1} = q^n + \sum_{r'=2}^n q^{r'} (\mu_r + \mu_{\mathrm{rp}})\pi_{n - r'} \le \tilde\pi_n,
   $$
   since all omitted or increased terms are nonnegative.
5. Since $\mu_r, \mu_{\mathrm{rp}} < \infty$, induction on $n$ shows $\pi_n, \tilde\pi_n < \infty$ for all $n \ge 0$. For any integer $R \ge 0$, the finite partial sum $\Pi_R := \sum_{n=0}^R \pi_n \lambda^{-n}$ is finite and nonnegative. Recall for $y \in (0, 1)$ the convergent series $\sum_{n=0}^\infty y^n = (1-y)^{-1}$, $\sum_{n=0}^\infty (n+1) y^n = (1-y)^{-2}$, $\sum_{r=1}^\infty r y^r = y(1-y)^{-2}$, and $\sum_{r=1}^\infty (r+1) y^r = (1-y)^{-2} - 1 = y(2-y)(1-y)^{-2}$. Multiplying the recurrence for $\pi_n$ by $\lambda^{-n}$, summing over $0 \le n \le R$ (with $\pi_0 = 1$), and writing $j = n - r$ (so $q^r \lambda^{-n} = y^r \lambda^{-j}$):
   $$
   \begin{aligned}
   \Pi_R &= \sum_{n=0}^R (n+1) y^n + \sum_{j=0}^{R-1} \pi_j \lambda^{-j} \sum_{r=1}^{R-j} \bigl(r \mu_r + (r+1)\mu_{\mathrm{rp}}\bigr) y^r \\
   &\le \frac{1}{(1-y)^2} + \Pi_R \frac{\bar\mu_r y + \bar\mu_{\mathrm{rp}} y(2 - y)}{(1-y)^2},
   \end{aligned}
   $$
   since $y > 0$ and $2 - y > 0$. Multiplying by $(1 - y)^2 > 0$ and subtracting the finite quantity $\Pi_R(\bar\mu_r y + \bar\mu_{\mathrm{rp}} y(2 - y))$ gives $\bar\Delta_\lambda \Pi_R \le 1$, so $\Pi_R \le \bar\Pi_\lambda$ for every $R \ge 0$. Since $\pi_n \ge 0$, $\pi_n \lambda^{-n} \le \Pi_n \le \bar\Pi_\lambda$, i.e. $\pi_n \le \bar\Pi_\lambda \lambda^n$. Similarly, for $\tilde\Pi_R := \sum_{n=0}^R \tilde\pi_n \lambda^{-n}$,
   $$
   \tilde\Pi_R \le \sum_{n=0}^\infty y^n + (\bar\mu_r + \bar\mu_{\mathrm{rp}}) \Pi_R \sum_{r=1}^\infty y^r \le \frac{1 + (\bar\mu_r + \bar\mu_{\mathrm{rp}}) y \bar\Pi_\lambda}{1 - y} = \bar{\tilde\Pi}_\lambda,
   $$
   so $\tilde\pi_n \le \bar{\tilde\Pi}_\lambda \lambda^n$ for all $n \ge 0$. Since $0 < \lambda^3 < 1$, summing $\pi_T \tilde\pi_T^2 \le \bar\Pi_\lambda \bar{\tilde\Pi}_\lambda^2 \lambda^{3T}$ over $T \ge T_1 + 1$ gives the final inequality. $\square$

**Lemma 10 (Unique recovery of $(d_2, d_3)$).** Let $L_2, L_3 \ge 0$ be integers and let $D \in \mathbb{Z}^3$. There is at most one pair $(d_2, d_3) \in \mathcal{O}_2(L_2) \times \mathcal{O}_3(L_3)$ such that $d_3 - d_2 = D$.

*Proof.* If $(d_2, d_3) \in \mathcal{O}_2(L_2) \times \mathcal{O}_3(L_3)$ satisfies $d_3 - d_2 = D$, then $d_{2, 2} = 0$ forces $d_{3, 2} = D_2$, $d_3 \in \mathcal{O}_3(L_3)$ forces $d_{3, 3} = 0$ and $d_{3, 1} = L_3 - d_{3, 2} - d_{3, 3} = L_3 - D_2$, and then $d_2 = d_3 - D$. Thus both $d_3$ and $d_2$ are uniquely determined by $(L_3, D)$. $\square$

---

## 5. The three-pole spine bound

For any $h_0 \in \mathbb{Z}$, fix $v_2 \in H_{h_0}$ and set $v_3 := v_2 + e_2 - e_3 \in H_{h_0}$. For integers $N' \ge 1$, $t \ge 0$, and $d \in \mathbb{Z}$, define (in $[0, \infty]$):
$$
Q^{(N')}(d) := z^{-(d+1)} \sum_{\substack{v_1 \in H_{h_0} \setminus \{v_2, v_3\} \\ (v_2 - v_1)_1 = d}} \mathbb{P}\bigl(E_{N'}(\{v_1, v_2, v_3\})\bigr),
$$
and, for $d \ge 1$ and $t \ge 1$,
$$
Q^{(N'), (t)}(d) := z^{-(d+1)} \sum_{\substack{v_{\mathrm{pre}} \in H_{h_0 - t} \\ (v_2 - v_{\mathrm{pre}})_1 = d}} \mathbb{P}\!\left(\bigcup_{d_{\mathrm{pre}} \in \mathcal{O}_1(t)} E_{N'}(\{v_{\mathrm{pre}} + d_{\mathrm{pre}}, v_2, v_3\})\right).
$$
(By translation invariance of the i.i.d. law of $\tilde e$, as in Lemma 2(4), both quantities are independent of $h_0$ and $v_2$. Note that for $d \ge 1$ and $d_{\mathrm{pre}} \in \mathcal{O}_1(t)$, $(v_{\mathrm{pre}} + d_{\mathrm{pre}})_1 = v_{\mathrm{pre}, 1} = v_{2, 1} - d < v_{2, 1} = v_{3, 1}$, so $v_{\mathrm{pre}} + d_{\mathrm{pre}} \notin \{v_2, v_3\}$.)

For any horizon $N_0 \ge 0$, using the sequences of Section 4 at horizon $N_0$ (suppressing $(N_0)$), define
$$
F_e := \frac{1}{z}\delta_1 + \delta_0, \qquad T_{3\mathrm{c}} := 2\, W_{\mathrm{C}} * B_2 * F_e * B_2,
$$
and for each integer $T \ge 1$:
$$
\begin{aligned}
f_{23}[T] &:= \tilde P_{\mathrm{C}}[T] * \tilde P_{\mathrm{C}}[T] + 2\bigl(\tilde P_0[T] + \tilde P_{\mathrm{C}}[T]\bigr) * \tilde P_{\mathrm{D}}[T] + \tilde P_{\mathrm{D}}[T] * \tilde P_{\mathrm{D}}[T], \\
c_{3, P}[T] &:= \begin{cases} 0 & \text{if } T = 1, \\ q^2\, P[T-1] * \tilde P[T-1] * \tilde P[T] * T_{3\mathrm{c}} & \text{if } T \ge 2, \end{cases} \\
c_{3, \tilde P}[T] &:= \begin{cases} 0 & \text{if } T = 1, \\ q^2\, \tilde P[T-1] * \tilde P[T-1] * \tilde P[T] * T_{3\mathrm{c}} & \text{if } T \ge 2, \end{cases} \\
\Theta_{\mathrm{gen}}[T] &:= P[T] * f_{23}[T] * B_2 + 2\, P[T] * \tilde P[T] * \tilde P[T] * A_2 + c_{3, P}[T].
\end{aligned}
$$
For $X \in \{P, \tilde P\}$ (with $X_\chi[T]$ denoting $P_\chi[T]$ or $\tilde P_\chi[T]$ and $X_{\mathrm{CD}}[T] := X_{\mathrm{C}}[T] + X_{\mathrm{D}}[T]$), also define
$$
\begin{aligned}
k_{123, X}[T] &:= X_{\mathrm{CD}}[T] * f_{23}[T] + X_0[T] * \tilde P_{\mathrm{D}}[T] * \tilde P_{\mathrm{D}}[T], \\
k_{12, X}[T] &:= X_{\mathrm{CD}}[T] * \tilde P[T] * \tilde P[T] + X_0[T] * \tilde P_{\mathrm{D}}[T] * \tilde P[T], \\
\Theta_{+, X}[T] &:= F_1\, k_{123, X}[T] + X[T] * f_{23}[T] * A_2 + 2\, k_{12, X}[T] * A_2 + c_{3, X}[T].
\end{aligned}
$$
Finally set (with superscript $(N_0)$ restored when needed)
$$
\mathcal{Q}_{\mathrm{gen}}^{(N_0)} := \sum_{T = 1}^\infty \mathcal{S}_{-(T+1)} \Theta_{\mathrm{gen}}[T], \qquad
\mathcal{Q}_{+, X}^{(N_0)} := \sum_{T = 1}^\infty \mathcal{R}_{\ge 1} \mathcal{S}_{-(T+1)} \Theta_{+, X}[T] \quad (X \in \{P, \tilde P\}).
$$

**Lemma 11 (Three-pole spine bound).** Let $N' \ge 1$ and $N_0 \ge N' - 1$ be integers.
1. For every $d \in \mathbb{Z}$, $Q^{(N')}(d) \le \mathcal{Q}_{\mathrm{gen}}^{(N_0)}(d)$.
2. For every $t \ge 1$ and every $d \ge 1$, $Q^{(N'), (t)}(d) \le \mathcal{Q}_{+, P}^{(N_0)}(d) + t\, \mathcal{Q}_{+, \tilde P}^{(N_0)}(d)$.
3. At horizon $N_0$, for every $T \ge 1$ and each $\Theta \in \{\Theta_{\mathrm{gen}}[T], \Theta_{+, P}[T], \Theta_{+, \tilde P}[T]\}$,
   $$
   \|\Theta\|_1 \le \pi_T \tilde\pi_T^2 \bigl(F_1 + 3 \|A_2\|_1 + \|T_{3\mathrm{c}}\|_1\bigr).
   $$

*Proof.* We treat parts 1 and 2 together by setting $t = 0$ in part 1 (so $v_{\mathrm{pre}} = v_1 \in H_{h_0} \setminus \{v_2, v_3\}$ and $\mathcal{O}_1(0) = \{0\}$) and $t \ge 1$, $d \ge 1$ in part 2 (so $v_{\mathrm{pre}} \in H_{h_0 - t}$ with $(v_2 - v_{\mathrm{pre}})_1 = d$).

*Step 1: Spine decomposition of a witness.* Fix $L \ge 1$, $v_{\mathrm{pre}}$, and $d_{\mathrm{pre}} \in \mathcal{O}_1(t)$, and set $v_1 := v_{\mathrm{pre}} + d_{\mathrm{pre}} \in H_{h_0} \setminus \{v_2, v_3\}$. Note that $v_1, v_2, v_3$ are pairwise distinct and $(v_2 - v_1)_1 = (v_2 - v_{\mathrm{pre}})_1 = d$, so $\operatorname{Span}(v_1, v_2, v_3) = d + 1$. Suppose $E_{N', L}(\{v_1, v_2, v_3\})$ occurs, and let $K^{(0)}$ be the weak component containing $\{v_1, v_2, v_3\}$ of a witnessing excuse-DAG in $\Lambda_L \cap \{h_0 \le h \le h_0 + N'\}$. Set $v_s^{(0)} := v_s$, $t_{\mathrm{last}, s} := 0$, and $z_{\mathrm{last}, s} := v_s$ for $s \in \{1, 2, 3\}$, and initialize an empty list of segments for each pole $s$.

Inductively, suppose at step $n - 1 \ge 0$ we have a weakly connected excuse-DAG $K^{(n-1)}$ with $V(K^{(n-1)}) \subset \Lambda_L \cap \{h_0 + n - 1 \le h \le h_0 + N'\}$ and $\operatorname{Sink}(K^{(n-1)}) \subset \mathcal{E}$, and three pairwise distinct poles $v_1^{(n-1)}, v_2^{(n-1)}, v_3^{(n-1)} \in V(K^{(n-1)}) \cap H_{h_0 + n - 1}$, such that for each $s$, $v_s^{(n-1)} - z_{\mathrm{last}, s} \in \mathcal{O}_s(n - 1 - t_{\mathrm{last}, s})$. Since $|V(K^{(n-1)})| \ge 3 \ge 2$, Lemma 4 applies to $K^{(n-1)}$ (with remaining horizon $N' - (n - 1)$): in particular $n \le N'$, every $v_s^{(n-1)}$ is a non-sink, and the cause graph $H^{(n)} := H_{K^{(n-1)}}$ at height $h_0 + n$ is connected.

For each $s \in \{1, 2, 3\}$, let $(\tau_s, x_s, y_s)$ be the colour-$s$ excuse datum of $v_s^{(n-1)}$ in $K^{(n-1)}$, and apply Lemma 6 to $H^{(n)}$ and $((C(x_s), C(y_s)), \tau_s)_{s=1}^3$.

- *3-cycle termination:* Suppose *(3-cycle)* holds. We terminate at $T := n \in \{1, \dots, N'\}$. First observe that $T \ge 2$: if $n = 1$, then $v_3^{(0)} = v_2^{(0)} + e_2 - e_3$ and $\tau_2 = \tau_3 = 1$ give $y_2 = v_2 + e_2 = v_3 + e_3 = y_3$, so $C(y_2) = C(y_3)$, contradicting that $(C(y_1), C(y_2), C(y_3))$ is a permutation of three distinct vertices $A_s := C(x_s)$. Write $v'_s := v_s^{(T-1)}$, $u_s := x_s = v'_s + e_{a_s}$ ($a_s \neq s$), and $w_s := y_s = v'_s + e_s$, so $u_s \in V(A_s) \cap H_{h_0 + T}$ and $w_s \in V(C(y_s)) \cap H_{h_0 + T}$.
  - *Orientation $\mathrm{o} = 0$:* $(C(y_1), C(y_2), C(y_3)) = (A_2, A_3, A_1)$. Set $(s_{\mathrm{mid}}, s_{\mathrm{end}}) := (2, 3)$.
  - *Orientation $\mathrm{o} = 1$:* $(C(y_1), C(y_2), C(y_3)) = (A_3, A_1, A_2)$. Set $(s_{\mathrm{mid}}, s_{\mathrm{end}}) := (3, 2)$.

  In both orientations, $u_1 \in V(A_1)$, $\{w_1, u_{s_{\mathrm{mid}}}\} \subset V(A_{s_{\mathrm{mid}}})$, and $\{u_{s_{\mathrm{end}}}, w_{s_{\mathrm{mid}}}\} \subset V(A_{s_{\mathrm{end}}})$, where $A_1, A_2, A_3$ are pairwise distinct weak components of $K^{(T-1)}_{\ge h_0 + T}$. Close pole $1$'s trajectory at $v'_1$ (final displacement $v'_1 - z_{\mathrm{last}, 1} \in \mathcal{O}_1(T - 1 - t_{\mathrm{last}, 1})$) to get $\gamma_1 \in \mathcal{T}_1(T - 1)$, and prepend $d_{\mathrm{pre}}$ to obtain $\hat\gamma_1 \in \mathcal{T}_1^{(t)}(T - 1)$. Close pole $s_{\mathrm{mid}}$ at $v'_{s_{\mathrm{mid}}}$ to get $\gamma_{s_{\mathrm{mid}}} \in \mathcal{T}_{s_{\mathrm{mid}}}(T - 1)$, and close pole $s_{\mathrm{end}}$ at $u_{s_{\mathrm{end}}}$ (since $u_{s_{\mathrm{end}}} - v'_{s_{\mathrm{end}}} \in \mathcal{O}_{s_{\mathrm{end}}}(1)$, we have $u_{s_{\mathrm{end}}} - z_{\mathrm{last}, s_{\mathrm{end}}} \in \mathcal{O}_{s_{\mathrm{end}}}(T - t_{\mathrm{last}, s_{\mathrm{end}}})$) to get $\gamma_{s_{\mathrm{end}}} \in \mathcal{T}_{s_{\mathrm{end}}}(T)$. Let $\tilde\gamma_2, \tilde\gamma_3$ be the reductions of $\gamma_2, \gamma_3$. Set $\delta_* := u_{s_{\mathrm{mid}}} - w_1 \in H_0$ and $\delta_{\mathrm{end}} := w_{s_{\mathrm{mid}}} - u_{s_{\mathrm{end}}} \in H_0$. Record the *3-cycle code*
  $$
  \kappa := \bigl(\mathrm{3c}, T, \mathrm{o}, \hat\gamma_1, \tilde\gamma_2, \tilde\gamma_3, a_1, a_{s_{\mathrm{mid}}}, \delta_*, \delta_{\mathrm{end}}\bigr),
  $$
  and emit the three terminal components $A_1, A_{s_{\mathrm{mid}}}, A_{s_{\mathrm{end}}}$ (witnessing $\{u_1\}$, $\{w_1, u_{s_{\mathrm{mid}}}\}$, $\{u_{s_{\mathrm{end}}}, w_{s_{\mathrm{mid}}}\}$ at height $h_0 + T$, horizon $N' - T \ge 0$).

- *Normal step:* Suppose *(Normal)* holds, yielding admissible $(A_s, B_s)$ (with site pairs $(u_s, w_s)$ as in Section 4.3), a leaf-minimal subtree $U_n$ of $H^{(n)}$ with median $C_*^{(n)}$, and branches $P_s$ of length $k_s \ge 0$ from $A_s$ to $C_*^{(n)}$. For each $s \in \{1, 2, 3\}$:
  - if $k_s = 0$, set $v_s^{(n)} := u_s \in V(C_*^{(n)}) \cap H_{h_0 + n}$ (note $v_s^{(n)} - z_{\mathrm{last}, s} \in \mathcal{O}_s(n - t_{\mathrm{last}, s})$ since $u_s - v_s^{(n-1)} \in \mathcal{O}_s(1)$);
  - if $k_s \ge 1$, apply Lemma 8(1) to $v_s^{(n-1)}$, $(u_s, w_s)$, $P_s$, and $V_{\mathrm{forb}} := V(U_n)$ to get $\beta_s \in \mathcal{B}_s$, anchor $\alpha_s$, and endpoint $v_s^{(n)} := x_{s, k_s} = \alpha_s + \Delta(\beta_s) \in V(C_*^{(n)}) \cap H_{h_0 + n}$. Set $r := n - t_{\mathrm{last}, s} \ge 1$ and $d_{\mathrm{ord}} := \alpha_s - z_{\mathrm{last}, s}$; then $d_{\mathrm{ord}} \in \mathcal{O}_s(r - 1)$ if $\beta_s \in \mathcal{B}_s^r$ ($\alpha_s = v_s^{(n-1)}$) and $d_{\mathrm{ord}} \in \mathcal{O}_s(r)$ if $\beta_s \in \mathcal{B}_s^{\mathrm{Drp}}$ ($\alpha_s = u_s$). Append $(r, d_{\mathrm{ord}}, \beta_s)$ to pole $s$'s segment list, emit the witnessing components of $\mathcal{P}_s(\alpha_s, \beta_s)$, and update $t_{\mathrm{last}, s} := n$, $z_{\mathrm{last}, s} := v_s^{(n)}$.

  Set $K^{(n)} := C_*^{(n)}$. Check disjointness at step $n$: the sets $V(P_s) \setminus \{C_*^{(n)}\}$ ($s = 1, 2, 3$) and $\{C_*^{(n)}\}$ are pairwise disjoint subsets of $V(U_n)$, and by Lemma 6(2) the case-(c) components $B_s$ (for $k_s \ge 1$ in case (c)) lie in $V(H^{(n)}) \setminus V(U_n)$ and are pairwise distinct. Hence all components emitted at step $n$ are pairwise distinct weak components of $K^{(n-1)}_{\ge h_0 + n}$, and all are distinct from $K^{(n)}$.

  If $|\{v_1^{(n)}, v_2^{(n)}, v_3^{(n)}\}| = 3$, continue to step $n + 1$ (note this forces $n \le N' - 1$, because at $n = N'$ every component of $K^{(N'-1)}_{\ge h_0 + N'}$ lies in $H_{h_0 + N'}$ and is a singleton; hence the loop must terminate at some $T \in \{1, \dots, N'\}$). If $|\{v_1^{(n)}, v_2^{(n)}, v_3^{(n)}\}| < 3$, terminate at $T := n$ and set $\bar w_s := v_s^{(T)}$. Close each pole $s$ with $d_{\mathrm{fin}, s} := \bar w_s - z_{\mathrm{last}, s} \in \mathcal{O}_s(T - t_{\mathrm{last}, s})$ to obtain $\gamma_s \in \mathcal{T}_s(T)$; prepend $d_{\mathrm{pre}}$ to $\gamma_1$ to get $\hat\gamma_1 \in \mathcal{T}_1^{(t)}(T)$, and let $\tilde\gamma_2, \tilde\gamma_3$ be the reductions of $\gamma_2, \gamma_3$. Classify $(\bar w_1, \bar w_2, \bar w_3)$ into one of four mutually exclusive terminal types $(\mathrm{tp}, \delta)$:
  1. $\bar w_1 = \bar w_2 = \bar w_3$: $\mathrm{tp} = 123$, $\delta = 0$;
  2. $\bar w_2 = \bar w_3 \neq \bar w_1$: $\mathrm{tp} = 23$, $\delta = \bar w_2 - \bar w_1 \in H_0 \setminus \{0\}$;
  3. $\bar w_1 = \bar w_3 \neq \bar w_2$: $\mathrm{tp} = 13$, $\delta = \bar w_1 - \bar w_2 \in H_0 \setminus \{0\}$;
  4. $\bar w_1 = \bar w_2 \neq \bar w_3$: $\mathrm{tp} = 12$, $\delta = \bar w_1 - \bar w_3 \in H_0 \setminus \{0\}$.

  Record the *normal code* $\kappa := (\mathrm{nm}, T, \mathrm{tp}, \hat\gamma_1, \tilde\gamma_2, \tilde\gamma_3, \delta)$, and emit the terminal component $K^{(T)}$ (witnessing $\{\bar w_1, \bar w_2, \bar w_3\}$ at height $h_0 + T$, horizon $N' - T \ge 0$).

*Step 2: Global disjointness and horizons.* Every component emitted at step $n_2$ (including terminal components at $n_2 = T$) is a subset of $V(K^{(n_2 - 1)})$. For $1 \le n_1 < n_2 \le T$, $V(K^{(n_2 - 1)}) \subset V(K^{(n_1)})$, which is disjoint from every component emitted at step $n_1$. Combined with within-step disjointness (and distinctness of $A_1, A_2, A_3$ in a 3-cycle), *all* emitted components across the entire spine are pairwise vertex-disjoint excuse-DAGs in $\Lambda_L$ with sinks in $\mathcal{E}$. Every component emitted at step $n \in \{1, \dots, T\}$ lies in $\{h_0 + n \le h \le h_0 + N'\}$, so its horizon is $N' - n \in \{0, \dots, N' - 1\} \subset \{0, \dots, N_0\}$.

*Step 3: Span identities and forbidden class triples.*
- *Normal code:* Let $m_1 := \sigma_1(\hat\gamma_1) = (\bar w_1 - v_1)_1$, $m_2 := \sigma_2(\tilde\gamma_2) = (\bar w_2 - v_2)_2$, $m_3 := \sigma_3(\tilde\gamma_3) = (\bar w_3 - v_3)_3$, and $m_{\mathrm{term}} := \operatorname{Span}(\bar w_1, \bar w_2, \bar w_3)$, which equals $0, \delta_1, \delta_2, \delta_3$ for $\mathrm{tp} = 123, 23, 13, 12$ respectively (Section 4.1). By the telescoping identity of Section 4.1,
  $$
  \sigma(\kappa) := m_1 + m_2 + m_3 + m_{\mathrm{term}} = T + \operatorname{Span}(v_1, v_2, v_3) = T + d + 1.
  $$
  Let $(\chi_1, \chi_2, \chi_3) := (\chi(\hat\gamma_1), \chi(\tilde\gamma_2), \chi(\tilde\gamma_3))$. Recall $v_{3, 2} = v_{2, 2} + 1$ and $v_{2, 3} = v_{3, 3} + 1$. By Lemma 9(1):
  - If $\bar w_2 = \bar w_3$ (i.e. $\mathrm{tp} \in \{123, 23\}$): we cannot have $\chi_2 = 0$ and $\chi_3 \in \{0, \mathrm{C}\}$ (else $\bar w_{2, 2} = v_{2, 2} < v_{3, 2} \le \bar w_{3, 2}$), nor $\chi_3 = 0$ and $\chi_2 \in \{0, \mathrm{C}\}$ (else $\bar w_{3, 3} = v_{3, 3} < v_{2, 3} \le \bar w_{2, 3}$). Thus $(\chi_2, \chi_3) \in \mathcal{C}_{23} := \{(\mathrm{C}, \mathrm{C}), (0, \mathrm{D}), (\mathrm{C}, \mathrm{D}), (\mathrm{D}, 0), (\mathrm{D}, \mathrm{C}), (\mathrm{D}, \mathrm{D})\}$.
  - If $d \ge 1$ (so $v_{\mathrm{pre}, 1} = v_{1, 1} < v_{2, 1} = v_{3, 1}$): whenever $\bar w_1 = \bar w_s$ ($s \in \{2, 3\}$), we cannot have $\chi_1 = 0$ and $\chi_s \in \{0, \mathrm{C}\}$ (else $\bar w_{1, 1} = v_{\mathrm{pre}, 1} < v_{s, 1} \le \bar w_{s, 1}$). Thus for $\mathrm{tp} = 12$ (resp. $\mathrm{tp} = 13$), either $\chi_1 \in \{\mathrm{C}, \mathrm{D}\}$ or ($\chi_1 = 0$ and $\chi_2 = \mathrm{D}$, resp. $\chi_3 = \mathrm{D}$); and for $\mathrm{tp} = 123$, either ($\chi_1 \in \{\mathrm{C}, \mathrm{D}\}$ and $(\chi_2, \chi_3) \in \mathcal{C}_{23}$) or ($\chi_1 = 0$ and $\chi_2 = \chi_3 = \mathrm{D}$).

- *3-cycle code:* Write $(b, c) := (s_{\mathrm{mid}}, s_{\mathrm{end}})$, so $\{b, c\} = \{2, 3\}$. Set $m_1 := \sigma_1(\hat\gamma_1) = (v'_1 - v_1)_1$, $m_b := \sigma_b(\tilde\gamma_b) = (v'_b - v_b)_b$, and $m_c := \sigma_c(\tilde\gamma_c) = (u_c - v_c)_c$. Using $w_1 = v'_1 + e_1$, $u_b = v'_b + e_{a_b}$ with $a_b \neq b$ (so $u_{b, b} = v'_{b, b}$), and $w_b = v'_b + e_b$ (so $w_{b, c} = v'_{b, c}$):
  $$
  \begin{aligned}
  m_1 + 1 + \delta_{*, 1} &= (v'_{1, 1} - v_{1, 1}) + 1 + (u_{b, 1} - v'_{1, 1} - 1) = u_{b, 1} - v_{1, 1}, \\
  m_b &= v'_{b, b} - v_{b, b} = u_{b, b} - v_{b, b}, \\
  m_c + \delta_{\mathrm{end}, c} + \mathbf{1}_{\{a_b = c\}} &= (u_{c, c} - v_{c, c}) + (v'_{b, c} - u_{c, c}) + (e_{a_b})_c = u_{b, c} - v_{c, c}.
  \end{aligned}
  $$
  Adding the three equations (as $\{1, b, c\} = \{1, 2, 3\}$ and $h(u_b) = h_0 + T$) gives
  $$
  \sigma(\kappa) := m_1 + 1 + m_2 + m_3 + \delta_{*, 1} + \mathbf{1}_{\{a_b = c\}} + \delta_{\mathrm{end}, c} = (h_0 + T) - (v_{1, 1} + v_{2, 2} + v_{3, 3}) = T + d + 1.
  $$

*Step 4: Unique reconstruction from a code.* Let $\mathcal{K}^{(t)}$ be the countable set of all syntactically valid normal codes (with $1 \le T \le N'$ and the class restrictions of Step 3 for general $d$ when $t = 0$, or for $d \ge 1$ when $t \ge 1$) and 3-cycle codes (with $2 \le T \le N'$). Given fixed $v_2, v_3$ and any $\kappa \in \mathcal{K}^{(t)}$, we define a *partial* deterministic decoder returning a unique $v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) \in H_{h_0 - t}$ and a unique finite list of (pole-set, step) pairs:
- For a normal code $\kappa = (\mathrm{nm}, T, \mathrm{tp}, \hat\gamma_1, \tilde\gamma_2, \tilde\gamma_3, \delta)$, the pair $(\mathrm{tp}, \delta)$ determines $(\Delta_{32}, \Delta_{12}) := (\bar w_3 - \bar w_2, \bar w_1 - \bar w_2)$, namely $(0, 0)$, $(0, -\delta)$, $(\delta, \delta)$, $(-\delta, 0)$ for $\mathrm{tp} = 123, 23, 13, 12$ respectively. Set $D := \Delta_{32} - (v_3 - v_2) - (R(\tilde\gamma_3) - R(\tilde\gamma_2))$. By Lemma 10, there is at most one $(d_2, d_3) \in \mathcal{O}_2(L(\tilde\gamma_2)) \times \mathcal{O}_3(L(\tilde\gamma_3))$ with $d_3 - d_2 = D$. If none exists, call $\kappa$ *infeasible*; otherwise call $\kappa$ *feasible*, set $\gamma_2 := (\tilde\gamma_2, d_2)$, $\gamma_3 := (\tilde\gamma_3, d_3)$, $\bar w_2 := v_2 + \Delta(\gamma_2)$, $\bar w_3 := v_3 + \Delta(\gamma_3)$, $\bar w_1 := \bar w_2 + \Delta_{12}$, and $v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) := \bar w_1 - \Delta(\hat\gamma_1) \in H_{h_0 - t}$, and let $\mathcal{A}_L(\kappa)$ be the disjoint occurrence (in $\{0, 1\}^{\Lambda_L}$) of $E_{N' - n, L}(S)$ over all $(S, n)$ in $\mathcal{E}_1(v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa), \hat\gamma_1)$, $\mathcal{E}_2(v_2, \gamma_2)$, $\mathcal{E}_3(v_3, \gamma_3)$, together with $E_{N' - T, L}(\{\bar w_1, \bar w_2, \bar w_3\})$. Define $\operatorname{wt}^{(N_0)}(\kappa) := \operatorname{wt}^{(N_0)}(\hat\gamma_1)\operatorname{wt}^{(N_0)}(\tilde\gamma_2)\operatorname{wt}^{(N_0)}(\tilde\gamma_3)\overline{F}_2^{(N_0)}(\delta)$.
- For a 3-cycle code $\kappa = (\mathrm{3c}, T, \mathrm{o}, \hat\gamma_1, \tilde\gamma_2, \tilde\gamma_3, a_1, a_b, \delta_*, \delta_{\mathrm{end}})$, observe that in Step 1: when $\mathrm{o} = 0$ ($b=2, c=3$), $w_2 - u_3 = \delta_{\mathrm{end}}$ with $w_2 = v_2 + d_2 + R(\tilde\gamma_2) + e_2$ and $u_3 = v_3 + d_3 + R(\tilde\gamma_3)$, so $d_3 - d_2 = (v_2 - v_3) + (R(\tilde\gamma_2) - R(\tilde\gamma_3)) + e_2 - \delta_{\mathrm{end}} =: D$; when $\mathrm{o} = 1$ ($b=3, c=2$), $w_3 - u_2 = \delta_{\mathrm{end}}$ with $w_3 = v_3 + d_3 + R(\tilde\gamma_3) + e_3$ and $u_2 = v_2 + d_2 + R(\tilde\gamma_2)$, so $d_3 - d_2 = (v_2 - v_3) + (R(\tilde\gamma_2) - R(\tilde\gamma_3)) - e_3 + \delta_{\mathrm{end}} =: D$. By Lemma 10, at most one $(d_2, d_3) \in \mathcal{O}_2(L(\tilde\gamma_2)) \times \mathcal{O}_3(L(\tilde\gamma_3))$ satisfies $d_3 - d_2 = D$. If it exists, call $\kappa$ *feasible*, set $\gamma_2 := (\tilde\gamma_2, d_2)$, $\gamma_3 := (\tilde\gamma_3, d_3)$, $v'_b := v_b + \Delta(\gamma_b)$, $u_b := v'_b + e_{a_b}$, $w_b := v'_b + e_b$, $u_c := w_b - \delta_{\mathrm{end}}$, $w_1 := u_b - \delta_*$, $v'_1 := w_1 - e_1$, $u_1 := v'_1 + e_{a_1}$, and $v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) := v'_1 - \Delta(\hat\gamma_1) \in H_{h_0 - t}$. Let $\mathcal{A}_L(\kappa)$ be the disjoint occurrence of $E_{N' - n, L}(S)$ over all $(S, n)$ in $\mathcal{E}_1(v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa), \hat\gamma_1)$, $\mathcal{E}_2(v_2, \gamma_2)$, $\mathcal{E}_3(v_3, \gamma_3)$, together with $E_{N' - T, L}(\{u_1\})$, $E_{N' - T, L}(\{w_1, u_b\})$, and $E_{N' - T, L}(\{u_c, w_b\})$. Define $\operatorname{wt}^{(N_0)}(\kappa) := \operatorname{wt}^{(N_0)}(\hat\gamma_1)\operatorname{wt}^{(N_0)}(\tilde\gamma_2)\operatorname{wt}^{(N_0)}(\tilde\gamma_3) F_1^{(N_0)} \overline{F}_2^{(N_0)}(\delta_*) \overline{F}_2^{(N_0)}(\delta_{\mathrm{end}})$.

By Steps 1–3 and the decoding invariance $\mathcal{E}_1(v_{\mathrm{pre}}, \hat\gamma_1) = \mathcal{E}_1(v_1, \gamma_1)$ from Section 4.4, every code $\kappa$ produced from a witness of $E_{N', L}(\{v_{\mathrm{pre}} + d_{\mathrm{pre}}, v_2, v_3\})$ is feasible, satisfies $v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) = v_{\mathrm{pre}}$ and $\sigma(\kappa) = T(\kappa) + d + 1$, and satisfies $\mathcal{A}_L(\kappa)$.

*Step 5: BK, $L \to \infty$, and summation.* Let $\mathcal{K}_{\mathrm{feas}}^{(t)}(d)$ be the set of feasible $\kappa \in \mathcal{K}^{(t)}$ with $\sigma(\kappa) = T(\kappa) + d + 1$. For each fixed $v_{\mathrm{pre}}$ (with $(v_2 - v_{\mathrm{pre}})_1 = d$) and each $L \ge 1$,
$$
\bigcup_{d_{\mathrm{pre}} \in \mathcal{O}_1(t)} E_{N', L}(\{v_{\mathrm{pre}} + d_{\mathrm{pre}}, v_2, v_3\}) \subset \bigcup_{\substack{\kappa \in \mathcal{K}_{\mathrm{feas}}^{(t)}(d) \\ v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) = v_{\mathrm{pre}}}} \mathcal{A}_L(\kappa).
$$
By countable subadditivity, Lemma 3(2) on $\{0, 1\}^{\Lambda_L}$ (every $E_{N'-n, L}(S)$ is increasing by Lemma 2(1)), and the inclusions $E_{N'-n, L}(S) \subset E_{N'-n}(S) \subset E_{N_0}(S)$ (since $0 \le N' - n \le N' - 1 \le N_0$),
$$
\mathbb{P}\!\left(\bigcup_{d_{\mathrm{pre}} \in \mathcal{O}_1(t)} E_{N', L}(\{v_{\mathrm{pre}} + d_{\mathrm{pre}}, v_2, v_3\})\right) \le \sum_{\substack{\kappa \in \mathcal{K}_{\mathrm{feas}}^{(t)}(d) \\ v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) = v_{\mathrm{pre}}}} \operatorname{wt}^{(N_0)}(\kappa).
$$
The right-hand side is independent of $L$. Since $\mathcal{O}_1(t)$ is finite and $E_{N', L}$ increases to $E_{N'}$ as $L \to \infty$, the left-hand side increases to $\mathbb{P}\bigl(\bigcup_{d_{\mathrm{pre}} \in \mathcal{O}_1(t)} E_{N'}(\{v_{\mathrm{pre}} + d_{\mathrm{pre}}, v_2, v_3\})\bigr)$. Now sum over all $v_{\mathrm{pre}}$ (in $H_{h_0} \setminus \{v_2, v_3\}$ if $t = 0$, or $H_{h_0 - t}$ if $t \ge 1$) with $(v_2 - v_{\mathrm{pre}})_1 = d$. Because $v_{\mathrm{pre}}^{\mathrm{rec}}$ is single-valued, the index sets $\{\kappa \in \mathcal{K}_{\mathrm{feas}}^{(t)}(d) : v_{\mathrm{pre}}^{\mathrm{rec}}(\kappa) = v_{\mathrm{pre}}\}$ are pairwise disjoint. Dropping the feasibility constraint and multiplying by $z^{-(d+1)} = q^{3T} z^{-(T + d + 1)}$ (since $z = q^3$):
$$
z^{-(d+1)} \sum_{v_{\mathrm{pre}}} \mathbb{P}(\cdots) \le \sum_{T = 1}^{N'} \sum_{\substack{\kappa \in \mathcal{K}^{(t)},\; T(\kappa) = T \\ \sigma(\kappa) = T + d + 1}} q^{3T} z^{-\sigma(\kappa)} \operatorname{wt}^{(N_0)}(\kappa).
$$
Evaluate the inner sum at a fixed $T$ using Tonelli's theorem and $S_3$-invariance of $A_2$ and $B_2$:
- For normal codes, $q^{3T} = q^T \cdot q^T \cdot q^T$. Summing over $(\chi_2, \chi_3) \in \mathcal{C}_{23}$ gives $f_{23}[T]$. Summing $z^{-m_{\mathrm{term}}} \overline{F}_2(\delta)$ gives $F_1 \delta_0$ for $\mathrm{tp} = 123$, and $A_2$ for each of $\mathrm{tp} = 23, 13, 12$ (since $m_{\mathrm{term}} = \delta_1, \delta_2, \delta_3$ respectively). When $t = 0$, $\mathrm{tp} \in \{123, 23\}$ combine to $P[T] * f_{23}[T] * B_2$, and $\mathrm{tp} \in \{13, 12\}$ give $2 P[T] * \tilde P[T] * \tilde P[T] * A_2$. When $t \ge 1$ (so $d \ge 1$), the class restrictions give $F_1 k_{123, P^{(t)}}[T] + P^{(t)}[T] * f_{23}[T] * A_2 + 2 k_{12, P^{(t)}}[T] * A_2$ (using commutativity of convolution to identify $\mathrm{tp} = 13$ and $\mathrm{tp} = 12$).
- For 3-cycle codes ($T \ge 2$), $q^{3T} = q^2 \cdot q^{T-1} \cdot q^{T-1} \cdot q^T$. For each orientation $\mathrm{o} \in \{0, 1\}$, $a_1 \in \{2, 3\}$ with $z^{-1} F_1$ gives $W_{\mathrm{C}}$; $\delta_* \in H_0$ gives $B_2$; $a_b \in \{1, c\}$ gives $z^{-0}\delta_0 + z^{-1}\delta_1 = F_e$; $\delta_{\mathrm{end}} \in H_0$ (indexed by $\delta_{\mathrm{end}, c}$) gives $B_2$; and $(\hat\gamma_1, \tilde\gamma_b, \tilde\gamma_c)$ gives $P^{(t)}[T-1] * \tilde P[T-1] * \tilde P[T]$. Summing over both orientations $\mathrm{o} \in \{0, 1\}$ yields $q^2 P^{(t)}[T-1] * \tilde P[T-1] * \tilde P[T] * T_{3\mathrm{c}}$.

Evaluating at $T + d + 1$ is $(\mathcal{S}_{-(T+1)} \cdot)(d)$. Extending the sum from $1 \le T \le N'$ to $T \ge 1$ (all terms nonnegative) proves part 1. For part 2, substituting $P_\chi^{(t)} = P_\chi + t \tilde P_\chi$ (Lemma 9(2)) and using linearity in pole 1's sequence gives $\Theta_{+, P}[T] + t \Theta_{+, \tilde P}[T]$; since $d \ge 1$, applying $\mathcal{R}_{\ge 1}$ leaves the value at $d$ unchanged and proves part 2.

*Step 6: Proof of part 3.* Note $f_{23}[T] \le \tilde P[T] * \tilde P[T]$ pointwise (it is a subsum of $(\tilde P_0 + \tilde P_{\mathrm{C}} + \tilde P_{\mathrm{D}})^{*2}$), and similarly $k_{123, X}[T] \le X[T] * \tilde P[T] * \tilde P[T]$ and $k_{12, X}[T] \le X[T] * \tilde P[T] * \tilde P[T]$ pointwise for $X \in \{P, \tilde P\}$. Also $\|B_2\|_1 = F_1 + \|A_2\|_1$. By Lemma 9(4), for $T \ge 2$, $q^2 \pi_{T-1} \tilde\pi_{T-1} \tilde\pi_T = (q\pi_{T-1})(q\tilde\pi_{T-1})\tilde\pi_T \le \pi_T \tilde\pi_T^2$, and $q^2 \tilde\pi_{T-1}^2 \tilde\pi_T \le \tilde\pi_T^3 \le \pi_T \tilde\pi_T^2$; and for all $T \ge 1$, $\|X[T]\|_1 \tilde\pi_T^2 \le \pi_T \tilde\pi_T^2$ (since $\tilde\pi_T \le \pi_T$). Taking $\|\cdot\|_1$ of $\Theta_{\mathrm{gen}}[T]$, $\Theta_{+, P}[T]$, and $\Theta_{+, \tilde P}[T]$ gives part 3. $\square$

---

## 6. One-pole and two-pole recursions

**Lemma 12 (One-pole bound).** For every integer $N \ge 1$,
$$
F_1^{(N)} \le p + (1 - p)\Bigl(3\bigl(F_1^{(N-1)}\bigr)^2 + 3 f_{\mathrm{adj}}^{(N-1)}\Bigr).
$$

*Proof.* Fix $L \ge 1$ and define the event on $\{0, 1\}^{\Lambda_L}$
$$
\mathcal{M}_L := \bigcup_{1 \le a < b \le 3} \Bigl(E_{N-1, L}(\{e_a, e_b\}) \cup \bigl(E_{N-1, L}(\{e_a\}) \circ E_{N-1, L}(\{e_b\})\bigr)\Bigr).
$$
Suppose $E_{N, L}(\{0\})$ occurs, witnessed by an excuse-DAG $G$ with $V(G) \subset \Lambda_L \cap \{0 \le h \le N\}$ and $\operatorname{Sink}(G) \subset \mathcal{E}$. If $\tilde e(0) = 0$, then $0 \notin \operatorname{Sink}(G)$, so $\operatorname{Exc}_G(0) = \{e_a, e_b\}$ for some $1 \le a < b \le 3$. Let $K$ be the weak component of $G$ containing $0$; then $|V(K)| \ge 3$, so by Lemma 4(2) the weak components of $K_{\ge 1}$ are pairwise vertex-disjoint excuse-DAGs in $\Lambda_L \cap \{1 \le h \le N\}$ with sinks in $\mathcal{E}$. If $e_a$ and $e_b$ lie in the same weak component of $K_{\ge 1}$, then $E_{N-1, L}(\{e_a, e_b\})$ occurs; if they lie in distinct weak components, then $E_{N-1, L}(\{e_a\}) \circ E_{N-1, L}(\{e_b\})$ occurs. Therefore
$$
E_{N, L}(\{0\}) \subset \{\tilde e(0) = 1\} \cup \bigl(\{\tilde e(0) = 0\} \cap \mathcal{M}_L\bigr).
$$
By Lemma 2(1) and Lemma 3(1), $\mathcal{M}_L$ depends only on $\Lambda_L \cap \{1 \le h \le N\}$, which does not contain $0$ (since $h(0) = 0$). Hence $\mathcal{M}_L$ is independent of $\{\tilde e(0) = 0\}$, and
$$
\mathbb{P}(E_{N, L}(\{0\})) \le p + (1 - p)\mathbb{P}(\mathcal{M}_L).
$$
There are $3$ pairs $1 \le a < b \le 3$, and for each pair $e_b - e_a \in \mathcal{F}$. By the union bound, Lemma 3(2), $E_{N-1, L} \subset E_{N-1}$, and Lemma 2(4), $\mathbb{P}(\mathcal{M}_L) \le 3 f_{\mathrm{adj}}^{(N-1)} + 3 (F_1^{(N-1)})^2$. Since $1 - p \ge 0$, substituting and letting $L \to \infty$ (Lemma 2(1)) yields the lemma. $\square$

**Lemma 13 (Two-pole bound).** Let $N \ge 1$ be an integer, and let all sequences on the right-hand side below be evaluated at horizon $N_0 := N - 1$ (suppressing the superscript $(N-1)$). Set
$$
\begin{aligned}
\mathcal{Q}_{\mathrm{full}} &:= \mathcal{Q}_{\mathrm{gen}} + \frac{2 f_{\mathrm{adj}}}{z}\,\delta_0, \\
U_{2\mathrm{a}, r} &:= W_r * B_2, &
U_{2\mathrm{a}, \mathrm{rp}} &:= W_{\mathrm{rp}} * B_2, \\
U_{2\mathrm{b}, r} &:= W_r * \mathcal{Q}_{\mathrm{full}} + \frac{2 F_1}{z}\, (W_r * B_2), &
U_{2\mathrm{b}, \mathrm{rp}} &:= W_{\mathrm{rp}} * \mathcal{Q}_{\mathrm{full}} + \frac{2 F_1}{z}\, (A_2 + W_{\mathrm{rp}} * B_2).
\end{aligned}
$$
Then, pointwise on $\mathbb{Z}$,
$$
\begin{aligned}
g^{(N)} \le \sum_{t = 1}^\infty \Bigl[
&\mathcal{R}_{\ge 1} \mathcal{S}_{-t}\bigl(t z^t U_{2\mathrm{a}, r} + (t + 1) z^t U_{2\mathrm{a}, \mathrm{rp}}\bigr) \\
&+ \mathcal{R}_{\ge 1} \mathcal{S}_{-(t - 1)}\bigl(t z^t U_{2\mathrm{b}, r} + (t + 1) z^t U_{2\mathrm{b}, \mathrm{rp}}\bigr) \\
&+ \mathcal{R}_{\ge 1} \mathcal{S}_{-(t - 1)}\bigl(z^t \mathcal{Q}_{+, P} + t z^t \mathcal{Q}_{+, \tilde P}\bigr)
\Bigr].
\end{aligned}
$$

*Proof.* For $k \le 0$, both sides equal $0$. Fix an integer $k \ge 1$. By translation invariance, $F_2^{(N)}(w) = \mathbb{P}(E_N(\{-w, 0\}))$, so substituting $v_1 = -w$ gives
$$
g^{(N)}(k) = z^{-k} \sum_{v_1 \in H_0,\; -v_{1, 1} = k} \mathbb{P}(E_N(\{v_1, 0\})).
$$
For each integer $t \ge 1$, write $u_2(t) := (t - 1) e_1 + e_3 \in H_t$ and $u_3(t) := (t - 1) e_1 + e_2 \in H_t$; note $u_3(t) - u_2(t) = e_2 - e_3$ and $u_2(t)_1 = u_3(t)_1 = t - 1$.

*Step 1: Decomposition of a witness.* Fix $v_1 \in H_0$ with $-v_{1, 1} = k$ and fix $L \ge 1$. Suppose $E_{N, L}(\{v_1, 0\})$ occurs, and let $K^{(0)}$ be the weak component containing $\{v_1, 0\}$ of a witnessing excuse-DAG in $\Lambda_L \cap \{0 \le h \le N\}$. Set $c_1^{(0)} := v_1$ and $c_2^{(0)} := 0$.

Inductively, suppose for some $j \ge 0$ we have a weakly connected excuse-DAG $K^{(j)}$ in $\Lambda_L \cap \{j \le h \le N\}$ with $\operatorname{Sink}(K^{(j)}) \subset \mathcal{E}$ containing $c_1^{(j)}, c_2^{(j)} \in H_j$ with $c_2^{(j)} = j e_1$ and $c_1^{(j)} - v_1 \in \mathcal{O}_1(j)$. Then $(c_2^{(j)} - c_1^{(j)})_1 = j - v_{1, 1} = k + j \ge 1$, so $c_1^{(j)} \neq c_2^{(j)}$ and $|V(K^{(j)})| \ge 2$. By Lemma 4, $t := j + 1 \le N$, both $c_1^{(j)}$ and $c_2^{(j)}$ are non-sinks, and the cause graph $H^{(t)} := H_{K^{(j)}}$ at height $t$ is connected. Let $(\tau_1, x_1, y_1)$ be the colour-$1$ excuse datum of $c_1^{(j)}$, and set $S_1 := \{C(x_1)\}$ if $\tau_1 = 1$ and $S_1 := \{C(x_1), C(y_1)\}$ if $\tau_1 = 2$.

- *Branch 2a ($c_2^{(j)} + e_1 \in \operatorname{Exc}_{K^{(j)}}(c_2^{(j)})$):* Let $u_2 := c_2^{(j)} + e_1 = t e_1$ and $K_2 := C(u_2)$.
  - If $K_2 \in S_1$, choose $u_1 := x_1$ if $C(x_1) = K_2$ and $u_1 := y_1$ otherwise (so $u_1 - c_1^{(j)} \in \mathcal{O}_1(1)$ and $u_1 - v_1 \in \mathcal{O}_1(t)$). Set $c_1^{(t)} := u_1$, $c_2^{(t)} := u_2$, $K^{(t)} := K_2$, and continue to $j + 1$. (Since $t \le N$ is forced whenever we enter step $j$, the loop must stop at some $t \in \{1, \dots, N\}$.)
  - *Case 2a ($K_2 \notin S_1$):* Stop at $t$. Apply Lemma 5 to $H^{(t)}$, $((C(x_1), C(y_1)), \tau_1)$, and $Z := \{K_2\}$ to obtain an admissible $(A_1, B_1)$ (site pair $(u_1, w_1)$) and a simple path $R$ of length $\ge 1$ from $A_1$ to $K_2$. Apply Lemma 8(1) with $V_{\mathrm{forb}} := V(R)$ to get $\beta \in \mathcal{B}_1$, anchor $\alpha$, and $x_{\mathrm{end}} = \alpha + \Delta(\beta) \in V(K_2) \cap H_t$. Set $d_{\mathrm{ord}} := \alpha - v_1$ (in $\mathcal{O}_1(t - 1)$ if $\beta \in \mathcal{B}_1^r$, or $\mathcal{O}_1(t)$ if $\beta \in \mathcal{B}_1^{\mathrm{Drp}}$) and $\delta := t e_1 - x_{\mathrm{end}} \in H_0$. Then $v_1 = t e_1 - \delta - \Delta(\beta) - d_{\mathrm{ord}}$, $\sigma_1(\beta) + \delta_1 = (x_{\mathrm{end}} - c_1^{(j)})_1 + (t e_1 - x_{\mathrm{end}})_1 = k + t$, and the components witnessing $\mathcal{P}_1(\alpha, \beta)$ together with $K_2$ (witnessing $\{x_{\mathrm{end}}, t e_1\}$) are pairwise distinct weak components of $K^{(j)}_{\ge t}$ (horizon $N - t \le N - 1$).

- *Branch 2b ($c_2^{(j)} + e_1 \notin \operatorname{Exc}_{K^{(j)}}(c_2^{(j)})$):* Then $\operatorname{Exc}_{K^{(j)}}(c_2^{(j)}) = \{u_2(t), u_3(t)\}$. Stop at $t$, and set $K_2 := C(u_2(t))$, $K_3 := C(u_3(t))$.
  - *Case 2b-i ($K_2 = K_3$ and $K_2 \in S_1$):* Because $u_2(t) \neq u_3(t)$ both lie in $K_2$, $|V(K_2)| \ge 2$, so Lemma 4(1) forces $N - t \ge 1$ (i.e. $t \le N - 1$). Choose $u_1 := x_1$ if $C(x_1) = K_2$ and $u_1 := y_1$ otherwise; then $d_{\mathrm{pre}} := u_1 - v_1 \in \mathcal{O}_1(t)$, and $K_2$ witnesses $E_{N - t, L}(\{v_1 + d_{\mathrm{pre}}, u_2(t), u_3(t)\})$.
  - *Case 2b-ii ($K_2 = K_3$ and $K_2 \notin S_1$):* Again $u_2(t) \neq u_3(t)$ in $K_2$ forces $t \le N - 1$. Apply Lemma 5 with $Z := \{K_2\}$ and Lemma 8(1) with $V_{\mathrm{forb}} := V(R)$ to get $\beta \in \mathcal{B}_1$, anchor $\alpha$, $x_{\mathrm{end}} = \alpha + \Delta(\beta) \in V(K_2) \cap H_t$, and $d_{\mathrm{ord}} := \alpha - v_1$ (in $\mathcal{O}_1(t - 1)$ if $\beta \in \mathcal{B}_1^r$, or $\mathcal{O}_1(t)$ if $\beta \in \mathcal{B}_1^{\mathrm{Drp}}$). Then $v_1 = x_{\mathrm{end}} - \Delta(\beta) - d_{\mathrm{ord}}$, $\sigma_1(\beta) + (u_2(t) - x_{\mathrm{end}})_1 = (t - 1) - v_{1, 1} = k + t - 1$, and the components witnessing $\mathcal{P}_1(\alpha, \beta)$ together with $K_2$ (witnessing $\{x_{\mathrm{end}}, u_2(t), u_3(t)\}$) are pairwise distinct weak components of $K^{(j)}_{\ge t}$.
  - *Case 2b-iii ($K_2 \neq K_3$):* Set $Z := \{K_2, K_3\}$.
    - *Subcase 2b-iii(0) ($S_1 \cap Z \neq \emptyset$):* Choose $u_1 \in \{x_1, y_1\}$ with $C(u_1) \in Z$ (taking $u_1 = x_1$ if $\tau_1 = 1$), and let $\iota \in \{2, 3\}$ be the index with $C(u_1) = K_\iota$, with $\iota' := 5 - \iota$. Set $d_{\mathrm{ord}} := u_1 - v_1 \in \mathcal{O}_1(t)$ and $\delta := u_\iota(t) - u_1 \in H_0$. Then $\delta_1 = (t - 1) - v_{1, 1} = k + t - 1 \ge 1$, so $\delta \in H_0 \setminus \{0\}$; $v_1 = u_\iota(t) - \delta - d_{\mathrm{ord}}$; and $K_\iota, K_{\iota'}$ are distinct components witnessing $\{u_1, u_\iota(t)\}$ and $\{u_{\iota'}(t)\}$ at horizon $N - t \le N - 1$.
    - *Subcase 2b-iii(+) ($S_1 \cap Z = \emptyset$):* Apply Lemma 5 with $Z = \{K_2, K_3\}$ to get a simple path $R = (C_0, \dots, C_\ell)$ ($\ell \ge 1$) with $V(R) \cap Z = \{C_\ell\}$, and let $\iota \in \{2, 3\}$ satisfy $C_\ell = K_\iota$, $\iota' := 5 - \iota$. Apply Lemma 8(1) with $V_{\mathrm{forb}} := V(R) \cup Z$ to get $\beta \in \mathcal{B}_1$, anchor $\alpha$, $x_{\mathrm{end}} = \alpha + \Delta(\beta) \in V(K_\iota) \cap H_t$, and $d_{\mathrm{ord}} := \alpha - v_1$ (in $\mathcal{O}_1(t - 1)$ if $\beta \in \mathcal{B}_1^r$, or $\mathcal{O}_1(t)$ if $\beta \in \mathcal{B}_1^{\mathrm{Drp}}$). Set $\delta := u_\iota(t) - x_{\mathrm{end}} \in H_0$. Then $v_1 = u_\iota(t) - \delta - \Delta(\beta) - d_{\mathrm{ord}}$ and $\sigma_1(\beta) + \delta_1 = (t - 1) - v_{1, 1} = k + t - 1$. Because $V(R) \cap Z = \{K_\iota\}$ and any case-(c) component $B_1$ lies outside $V(R) \cup Z$, the components witnessing $\mathcal{P}_1(\alpha, \beta)$, $K_\iota$ (witnessing $\{x_{\mathrm{end}}, u_\iota(t)\}$), and $K_{\iota'}$ (witnessing $\{u_{\iota'}(t)\}$) are pairwise distinct weak components of $K^{(j)}_{\ge t}$.

*Step 2: BK, $L \to \infty$, and summation over $v_1$.* For each $\beta \in \mathcal{B}_1$ and $t \ge 1$, write $\mathcal{O}_1(t; \beta) := \mathcal{O}_1(t - 1)$ if $\beta \in \mathcal{B}_1^r$ (size $t$) and $\mathcal{O}_1(t)$ if $\beta \in \mathcal{B}_1^{\mathrm{Drp}}$ (size $t + 1$). Note that in each of Cases 2a, 2b-ii, 2b-iii(0), and 2b-iii(+), the recorded tuple—namely $(\beta, d_{\mathrm{ord}}, \delta)$, $(\beta, d_{\mathrm{ord}}, x_{\mathrm{end}})$, $(\iota, d_{\mathrm{ord}}, \delta)$, and $(\iota, \beta, d_{\mathrm{ord}}, \delta)$ respectively—comes from a countable set, uniquely determines the anchor $\alpha$ and every emitted pole set at height $t$, and uniquely determines $v_1 \in H_0$ via the displayed formula.

For fixed $v_1$ (with $-v_{1, 1} = k$) and fixed $L \ge 1$, apply countable subadditivity over $t$ and the five cases, apply Lemma 3(2) on $\{0, 1\}^{\Lambda_L}$ to each disjoint-occurrence event, and bound $E_{N-t, L} \subset E_{N-t} \subset E_{N-1}$ (keeping $E_{N-t, L} \subset E_{N-t}$ for the three-pole events in Cases 2b-i and 2b-ii, and keeping the finite union over $d_{\mathrm{pre}} \in \mathcal{O}_1(t)$ inside $\mathbb{P}(\cdot)$ in Case 2b-i). The resulting upper bound on $\mathbb{P}(E_{N, L}(\{v_1, 0\}))$ does not depend on $L$, so letting $L \to \infty$ gives the same bound on $\mathbb{P}(E_N(\{v_1, 0\}))$.

Now multiply by $z^{-k}$ and sum over all $v_1 \in H_0$ with $-v_{1, 1} = k$, interchanging sums by Tonelli's theorem. Because each recorded tuple determines a unique $v_1$, each tuple appears at most once in the sum over $v_1$. Evaluating the five contributions at each $t$ (using Lemma 8(2) and writing $F_1, A_2, B_2, f_{\mathrm{adj}}, W_r, W_{\mathrm{rp}}$ at horizon $N_0 = N - 1$):
- *Case 2a ($1 \le t \le N$):* With $\sigma_1(\beta) + \delta_1 = k + t$, write $z^{-k} = z^t z^{-\sigma_1(\beta)} z^{-\delta_1}$. Summing over $d_{\mathrm{ord}} \in \mathcal{O}_1(t; \beta)$, $\beta \in \mathcal{B}_1$, and $\delta \in H_0$ gives $t z^t (W_r * B_2)(k + t) + (t + 1) z^t (W_{\mathrm{rp}} * B_2)(k + t)$.
- *Case 2b-i ($1 \le t \le N - 1$):* Set $d := k + t - 1 \ge 1$, so $(u_2(t) - v_1)_1 = d$ and $z^{-k} = z^t z^{-(d + 1)}$. Since $N - t \ge 1$ and $N_0 = N - 1 \ge (N - t) - 1$, Lemma 11(2) (applied with $h_0 = t$ and $v_2 = u_2(t)$) bounds the sum by $z^t Q^{(N-t), (t)}(d) \le z^t \mathcal{Q}_{+, P}(k + t - 1) + t z^t \mathcal{Q}_{+, \tilde P}(k + t - 1)$.
- *Case 2b-ii ($1 \le t \le N - 1$):* Set $d_x := (u_2(t) - x_{\mathrm{end}})_1$, so $\sigma_1(\beta) + d_x = k + t - 1$ and $z^{-k} = z^t z^{-\sigma_1(\beta)} z^{-(d_x + 1)}$. For each $d_x \in \mathbb{Z}$, split the sum over $x_{\mathrm{end}} \in H_t$ with $(u_2(t) - x_{\mathrm{end}})_1 = d_x$ into $x_{\mathrm{end}} \in \{u_2(t), u_3(t)\}$ (two points, both with $d_x = 0$, each giving $\mathbb{P}(E_{N-t}(\{u_2(t), u_3(t)\})) = f_{\mathrm{adj}}^{(N-t)} \le f_{\mathrm{adj}}$) and $x_{\mathrm{end}} \notin \{u_2(t), u_3(t)\}$ (giving $Q^{(N-t)}(d_x) \le \mathcal{Q}_{\mathrm{gen}}(d_x)$ by Lemma 11(1), as $N_0 \ge N - t - 1$):
  $$
  z^{-(d_x + 1)} \sum_{\substack{x_{\mathrm{end}} \in H_t \\ (u_2(t) - x_{\mathrm{end}})_1 = d_x}} \mathbb{P}\bigl(E_{N-t}(\{x_{\mathrm{end}}, u_2(t), u_3(t)\})\bigr) \le \mathcal{Q}_{\mathrm{gen}}(d_x) + \frac{2 f_{\mathrm{adj}}}{z}\,\delta_0(d_x) = \mathcal{Q}_{\mathrm{full}}(d_x).
  $$
  Summing over $d_{\mathrm{ord}}$, $\beta$, and $d_x = k + t - 1 - \sigma_1(\beta)$ gives $t z^t (W_r * \mathcal{Q}_{\mathrm{full}})(k + t - 1) + (t + 1) z^t (W_{\mathrm{rp}} * \mathcal{Q}_{\mathrm{full}})(k + t - 1)$.
- *Case 2b-iii(0) ($1 \le t \le N$):* With $\delta \in H_0 \setminus \{0\}$ and $\delta_1 = k + t - 1$, write $z^{-k} F_1 F_2(\delta) = z^t (F_1 / z) (z^{-\delta_1} F_2(\delta))$. Summing over $\iota \in \{2, 3\}$ ($2$ choices), $d_{\mathrm{ord}} \in \mathcal{O}_1(t)$ ($t + 1$ choices), and $\delta$ gives $(t + 1) z^t (2 F_1 / z) A_2(k + t - 1)$.
- *Case 2b-iii(+) ($1 \le t \le N$):* With $\sigma_1(\beta) + \delta_1 = k + t - 1$, write $z^{-k} F_1 = z^t (F_1 / z) z^{-\sigma_1(\beta)} z^{-\delta_1}$. Summing over $\iota \in \{2, 3\}$ ($2$ choices), $d_{\mathrm{ord}} \in \mathcal{O}_1(t; \beta)$, $\beta$, and $\delta \in H_0$ gives $t z^t (2 F_1 / z)(W_r * B_2)(k + t - 1) + (t + 1) z^t (2 F_1 / z)(W_{\mathrm{rp}} * B_2)(k + t - 1)$.

Combining Cases 2b-ii and 2b-iii into $U_{2\mathrm{b}, r}$ and $U_{2\mathrm{b}, \mathrm{rp}}$ and extending the nonnegative sums over $t$ to all $t \ge 1$ yields the stated bound at every $k \ge 1$. $\square$

---

## 7. Truncated span majorants and the supersolution principle

Fix an integer window half-width $M \ge 1$. A *span majorant* is a pair $\mathbf{x} = (a, r)$ where $a : \mathbb{Z} \to [0, \infty)$ is supported on $\{-M, \dots, M\}$ (i.e. $a(m) = 0$ for $|m| > M$) and $r \in [0, \infty)$. Write $\operatorname{tot}(\mathbf{x}) := \sum_{m = -M}^M a(m) + r$. For a sequence $f : \mathbb{Z} \to [0, \infty]$, write $f \preceq (a, r)$ if there exists a sequence $\varrho : \mathbb{Z} \to [0, \infty)$ such that
$$
f(m) \le a(m) + \varrho(m) \quad \text{for all } m \in \mathbb{Z}, \qquad \text{and} \qquad \sum_{m \in \mathbb{Z}} \varrho(m) \le r.
$$
(In particular, $f \preceq (a, r)$ implies $f(m) < \infty$ for all $m$ and $\|f\|_1 \le \operatorname{tot}(a, r) < \infty$.) Write $(a, r) \le (a', r')$ if $a(m) \le a'(m)$ for all $m \in \{-M, \dots, M\}$ and $r \le r'$.

**Lemma 14 (Closure properties of span majorants).** Let $f, g : \mathbb{Z} \to [0, \infty]$ and let $\mathbf{x} = (a, r)$, $\mathbf{y} = (b, s)$ be span majorants on $[-M, M]$.
1. *(Monotonicity and norm.)* If $f \le g$ pointwise, $g \preceq \mathbf{x}$, and $\mathbf{x} \le \mathbf{x}'$, then $f \preceq \mathbf{x}'$ and $\|f\|_1 \le \operatorname{tot}(\mathbf{x})$. Also, if $\|f\|_1 \le \bar r < \infty$, then $f \preceq (0, \bar r)$.
2. *(Addition and countable sums.)* If $f_i \preceq (a_i, r_i)$ for $i \in I$ ($I$ countable) with $\sum_i a_i(m) < \infty$ and $\sum_i r_i < \infty$, then $\sum_i f_i \preceq (\sum_i a_i, \sum_i r_i)$.
3. *(Scaling.)* If $f \preceq (a, r)$ and $0 \le c \le \bar c < \infty$, then $c f \preceq (\bar c a, \bar c r)$.
4. *(Shift.)* If $f \preceq (a, r)$ and $c \in \mathbb{Z}$, then $\mathcal{S}_c f \preceq (a', r')$, where $a'(m) := a(m - c)\mathbf{1}_{\{|m| \le M\}}$ and $r' := r + \sum_{|m'| \le M,\, |m' + c| > M} a(m')$.
5. *(Restriction and shifted restriction.)* If $f \preceq (a, r)$ and $m_0 \in \mathbb{Z}$, then $\mathcal{R}_{\ge m_0} f \preceq (\mathcal{R}_{\ge m_0} a, r)$. For any $c, m_0 \in \mathbb{Z}$, $\mathcal{R}_{\ge m_0} \mathcal{S}_c f = \mathcal{S}_c \mathcal{R}_{\ge m_0 - c} f$. Moreover, if $c \le -M$, then $\mathcal{R}_{\ge 1} \mathcal{S}_c f \preceq (0, r)$.
6. *(Convolution.)* If $f \preceq (a, r)$ and $g \preceq (b, s)$, then $f * g \preceq (a', r')$, where $a'(m) := (a * b)(m)\mathbf{1}_{\{|m| \le M\}}$ and
   $$
   r' := \sum_{|m| > M} (a * b)(m) + \Bigl(\sum_{|m| \le M} a(m)\Bigr) s + r \Bigl(\sum_{|m| \le M} b(m)\Bigr) + r s.
   $$
7. *(Geometric series.)* Suppose $f \preceq \mathbf{x}$ with $\bar u := \operatorname{tot}(\mathbf{x}) < 1$. Let $K \ge 1$ be an integer, and suppose $f^{*k} \preceq \mathbf{x}_k$ for $0 \le k \le K$ (with $\mathbf{x}_0 = (\delta_0, 0)$). Then
   $$
   \sum_{k = 0}^\infty f^{*k} \preceq \sum_{k = 0}^K \mathbf{x}_k + \left(0,\; \frac{\operatorname{tot}(\mathbf{x}_K)\, \bar u}{1 - \bar u}\right).
   $$
8. *(Symmetrization.)* Let $z \in (0, 1)$, let $g^{(N_0)} \preceq (a, r)$ with $a(m) = 0$ for $m \le 0$. Then $z^{-1} f_{\mathrm{adj}}^{(N_0)} \le (a(1) + r)/2$, and $A_2^{(N_0)} \preceq (a^{\mathrm{sym}}, (1 + z^2) r)$, where for $1 \le m \le M$,
   $$
   a^{\mathrm{sym}}(m) := a(m), \qquad a^{\mathrm{sym}}(-m) := z^{2m} a(m), \qquad a^{\mathrm{sym}}(0) := z r + \sum_{k = 1}^M z^k a(k).
   $$
9. *(Geometric-series tail sums.)* For any $z \in (0, 1)$ and integer $m_0 \ge 1$,
   $$
   s_1(m_0) := \sum_{t = m_0}^\infty z^t = \frac{z^{m_0}}{1 - z}, \qquad
   s_r(m_0) := \sum_{t = m_0}^\infty t z^t = \frac{z^{m_0}\bigl(m_0 - (m_0 - 1) z\bigr)}{(1 - z)^2}, \qquad
   \sum_{t = m_0}^\infty (t + 1) z^t = s_r(m_0) + s_1(m_0).
   $$

*Proof.*
1. Use the same remainder $\varrho$ witnessing $g \preceq \mathbf{x}$: $f \le g \le a + \varrho \le a' + \varrho$ and $\sum \varrho \le r \le r'$; summing $f \le a + \varrho$ gives $\|f\|_1 \le \operatorname{tot}(\mathbf{x})$. For the second assertion take $\varrho = f$.
2. Let $\varrho_i$ witness $f_i \preceq (a_i, r_i)$; set $\varrho := \sum_i \varrho_i$. By Tonelli, $\sum_m \varrho(m) = \sum_i \sum_m \varrho_i(m) \le \sum_i r_i < \infty$ (so $\varrho(m) < \infty$ for all $m$).
3. $c f \le \bar c f \le \bar c a + \bar c \varrho$ with $\sum \bar c \varrho \le \bar c r$.
4. $f(m - c) \le a(m - c)\mathbf{1}_{\{|m| \le M\}} + \bigl(a(m - c)\mathbf{1}_{\{|m| > M\}} + \varrho(m - c)\bigr)$. Substituting $m' = m - c$ gives $\sum_m a(m - c)\mathbf{1}_{\{|m| > M\}} = \sum_{|m'| \le M,\, |m' + c| > M} a(m')$ and $\sum_m \varrho(m - c) = \sum_{m'} \varrho(m') \le r$.
5. $f(m)\mathbf{1}_{\{m \ge m_0\}} \le a(m)\mathbf{1}_{\{m \ge m_0\}} + \varrho(m)\mathbf{1}_{\{m \ge m_0\}}$, and $\sum \varrho \mathbf{1}_{\{\cdot \ge m_0\}} \le r$. Next, $f(m - c)\mathbf{1}_{\{m \ge m_0\}} = f(m - c)\mathbf{1}_{\{m - c \ge m_0 - c\}}$. If $c \le -M$, then $1 - c \ge M + 1$, so $\mathcal{R}_{\ge 1 - c} a = 0$ (as $a$ is supported on $[-M, M]$); shifting $(0, r)$ gives $(0, r)$.
6. Let $\varrho_f, \varrho_g$ witness $f \preceq \mathbf{x}, g \preceq \mathbf{y}$. Then $f * g \le a * b + a * \varrho_g + \varrho_f * b + \varrho_f * \varrho_g = a' + \varrho'$, where $\varrho' := (a * b)\mathbf{1}_{\{|\cdot| > M\}} + a * \varrho_g + \varrho_f * b + \varrho_f * \varrho_g \ge 0$. By $\|\cdot\|_1$-multiplicativity of convolution (Tonelli), $\|\varrho'\|_1 \le r'$.
7. By part 1, $\|f\|_1 \le \bar u < 1$ and $\|f^{*K}\|_1 \le \operatorname{tot}(\mathbf{x}_K)$. For $k > K$, $\|f^{*k}\|_1 = \|f^{*K}\|_1 \|f\|_1^{k - K}$, so by Tonelli,
   $$
   \Bigl\|\sum_{k = K + 1}^\infty f^{*k}\Bigr\|_1 = \sum_{k = K + 1}^\infty \|f^{*K}\|_1 \|f\|_1^{k - K} = \frac{\|f^{*K}\|_1 \|f\|_1}{1 - \|f\|_1} \le \frac{\operatorname{tot}(\mathbf{x}_K)\, \bar u}{1 - \bar u},
   $$
   since $u \mapsto u / (1 - u)$ is increasing on $[0, 1)$. Apply parts 1 and 2.
8. Let $\varrho$ witness $g^{(N_0)} \preceq (a, r)$. Since $g^{(N_0)}(m) = 0$ for $m \le 0$, we may replace $\varrho$ by $\mathcal{R}_{\ge 1} \varrho$ and still have $\sum_{k=1}^\infty \varrho(k) \le r$. By Lemma 7(3), $z^{-1} f_{\mathrm{adj}}^{(N_0)} \le \frac{1}{2} g^{(N_0)}(1) \le \frac{1}{2}(a(1) + \varrho(1)) \le \frac{1}{2}(a(1) + r)$ (note $M \ge 1$). By Lemma 7(1)–(2) and $0 < z < 1$ (so $z^k \le z$ and $z^{2k} \le z^2$ for all $k \ge 1$):
   - for $k \ge 1$, $A_2^{(N_0)}(k) \le a(k) + \varrho(k)$ and $A_2^{(N_0)}(-k) = z^{2k} g^{(N_0)}(k) \le z^{2k} a(k) + z^{2k} \varrho(k)$;
   - for $m = 0$, $A_2^{(N_0)}(0) \le \sum_{k=1}^M z^k a(k) + \sum_{k=1}^\infty z^k \varrho(k) \le \sum_{k=1}^M z^k a(k) + z r = a^{\mathrm{sym}}(0)$.

   Setting $\varrho^{\mathrm{sym}}(k) := \varrho(k)$ and $\varrho^{\mathrm{sym}}(-k) := z^{2k} \varrho(k)$ for $k \ge 1$, and $\varrho^{\mathrm{sym}}(0) := 0$, gives $\sum_{m \in \mathbb{Z}} \varrho^{\mathrm{sym}}(m) = \sum_{k=1}^\infty (1 + z^{2k})\varrho(k) \le (1 + z^2) r$.
9. Since $z \in (0, 1)$, all three series converge absolutely; $s_1(m_0) = z^{m_0}/(1-z)$ is the geometric series, and $(1 - z) s_r(m_0) = m_0 z^{m_0} + \sum_{t = m_0 + 1}^\infty z^t = m_0 z^{m_0} + z^{m_0 + 1}/(1 - z) = z^{m_0}(m_0 - (m_0 - 1)z)/(1 - z)$. Dividing by $1 - z$ gives $s_r(m_0)$, and adding $s_1(m_0)$ gives the third identity. $\square$

### Upward-rounded dyadic arithmetic and the verification algorithm

Fix an integer precision $B \ge 32$ and write $\mathbb{D}_B := \{k / 2^B : k \in \mathbb{Z}_{\ge 0}\}$. For any nonnegative rational $u / v$ ($u \in \mathbb{Z}_{\ge 0}, v \in \mathbb{Z}_{> 0}$), define
$$
\operatorname{up}_B(u / v) := \frac{\lfloor (u \cdot 2^B + v - 1) / v \rfloor}{2^B} = \frac{\lceil u \cdot 2^B / v \rceil}{2^B} \in \mathbb{D}_B,
$$
so $u / v \le \operatorname{up}_B(u / v)$. For $x = k_1 / 2^B, y = k_2 / 2^B \in \mathbb{D}_B$, addition $x + y = (k_1 + k_2)/2^B$ is exact, and $\operatorname{mul}_B(x, y) := \lfloor (k_1 k_2 + 2^B - 1) / 2^B \rfloor / 2^B = \lceil k_1 k_2 / 2^B \rceil / 2^B \in \mathbb{D}_B$ satisfies $x y \le \operatorname{mul}_B(x, y)$. Likewise, for any sum of products $S = \sum_\ell k_{1, \ell} k_{2, \ell} \in \mathbb{Z}_{\ge 0}$, $\lceil S / 2^B \rceil / 2^B \ge S / 2^{2B}$. By Lemma 14(1), replacing the exact outputs of Lemma 14(2)–(8) by componentwise upward-rounded dyadic rationals in $\mathbb{D}_B$ (and computing every expression with subtraction or division—namely $1 - \bar u$, $\bar\Delta_\lambda$, $1 - y$, $1 - \lambda^3$, $1 - z$, and the final slack comparisons—in exact rational arithmetic) preserves the majorization relation $\preceq$.

**Proposition 15 (Supersolution principle).** Let $p, q, \lambda \in \mathbb{Q}$ satisfy $0 < p < 1$ and $0 < q < \lambda < 1$; set $z := q^3$ and $y := q / \lambda$. Let $M \ge 1$, $1 \le T_0 \le T_1$, $K_{\mathrm{geom}} \ge 1$, and $B \ge 32$ be integers. Let $A_1^* \in \mathbb{Q}$, $a^*_1, \dots, a^*_M \in \mathbb{Q}_{\ge 0}$, and $r^* \in \mathbb{Q}_{\ge 0}$ satisfy $p \le A_1^* < 1$. Extend $a^*$ to $\mathbb{Z}$ by $a^*(m) := a^*_m$ for $1 \le m \le M$ and $a^*(m) := 0$ otherwise. Perform the following computation (using $\mathbb{D}_B$-valued span majorants on $[-M, M]$ with exact addition, exact shift/restriction, upward-rounded scaling $\odot$, and upward-rounded convolution $\circledast$ from Lemma 14(6), matching `verify.py` step by step):
1. Set $\bar q := \operatorname{up}_B(q)$, $\overline{q^2} := \operatorname{up}_B(q^2)$, $\bar A_1 := \operatorname{up}_B(A_1^*)$, $\bar f_{\mathrm{a}} := (a^*_1 + r^*)/2 \in \mathbb{Q}$, $\bar f_{\mathrm{adj}} := z \bar f_{\mathrm{a}} \in \mathbb{Q}$, and let $\widehat A_2$ be the componentwise $\operatorname{up}_B$ of the exact symmetrized majorant of $(a^*, r^*)$ from Lemma 14(8).
2. Let $\widehat\Phi := (\operatorname{up}_B(2/z)\delta_1 + \operatorname{up}_B(2)\delta_0 + \operatorname{up}_B(2z)\delta_{-1}, 0)$, $\widehat B_2 := \widehat A_2 + (\bar A_1 \delta_0, 0)$, and $\widehat U := \widehat\Phi \circledast \widehat B_2$. Check in exact $\mathbb{Q}$ that $\bar u := \operatorname{tot}(\widehat U) < 1$. Set $\widehat U_0 := (\delta_0, 0)$, $\widehat U_k := \widehat U_{k-1} \circledast \widehat U$ ($1 \le k \le K_{\mathrm{geom}}$), and $\widehat G := \sum_{k=0}^{K_{\mathrm{geom}}} \widehat U_k + \bigl(0, \operatorname{up}_B(\operatorname{tot}(\widehat U_{K_{\mathrm{geom}}}) \bar u / (1 - \bar u))\bigr)$. Set $\bar w_{\mathrm{c}} := \operatorname{up}_B(2 A_1^* / z)$, $\widehat W_{\mathrm{C}} := (\bar w_{\mathrm{c}} \delta_1, 0)$, $\widehat W_{\mathrm{Dr}} := \widehat W_{\mathrm{C}} \circledast (\widehat U \circledast \widehat G)$, $\widehat W_r := \widehat W_{\mathrm{C}} + \widehat W_{\mathrm{Dr}}$, $\widehat J_0 := \widehat A_2 + (\operatorname{up}_B(4 \bar f_{\mathrm{adj}} + 4 (A_1^*)^2)\delta_0, 0)$, $\widehat W_{\mathrm{rp}} := (\widehat J_0 \circledast \widehat\Phi) \circledast \widehat G$, and $\widehat W_{\mathrm{D}} := \widehat W_{\mathrm{Dr}} + \widehat W_{\mathrm{rp}}$.
3. Set $\bar\mu_r := \operatorname{tot}(\widehat W_r)$ and $\bar\mu_{\mathrm{rp}} := \operatorname{tot}(\widehat W_{\mathrm{rp}})$. Check in exact $\mathbb{Q}$ that $\bar\Delta_\lambda := (1 - y)^2 - \bar\mu_r y - \bar\mu_{\mathrm{rp}} y(2 - y) > 0$, and compute exact $\bar\Pi_\lambda := 1 / \bar\Delta_\lambda$ and $\bar{\tilde\Pi}_\lambda := (1 + (\bar\mu_r + \bar\mu_{\mathrm{rp}}) y \bar\Pi_\lambda)/(1 - y)$. Compute $\bar\pi_0 = \bar{\tilde\pi}_0 = 1$, $\bar s_1[0] = \bar s_r[0] = 0$, and for $1 \le n \le T_1$: $\bar s_1[n] := \operatorname{mul}_B(\bar q, \bar\pi_{n-1} + \bar s_1[n-1])$, $\bar s_r[n] := \bar s_1[n] + \operatorname{mul}_B(\bar q, \bar s_r[n-1])$, $\bar\pi_n := \operatorname{up}_B((n+1)q^n) + \operatorname{mul}_B(\bar\mu_r, \bar s_r[n]) + \operatorname{mul}_B(\bar\mu_{\mathrm{rp}}, \bar s_r[n] + \bar s_1[n])$, $\bar{\tilde\pi}_n := \operatorname{up}_B(q^n) + \operatorname{mul}_B(\bar\mu_r + \bar\mu_{\mathrm{rp}}, \bar s_1[n])$. Set
   $$
   \bar K_{\mathrm{tail}} := \sum_{T = T_0 + 1}^{T_1} \operatorname{mul}_B\bigl(\bar\pi_T, \operatorname{mul}_B(\bar{\tilde\pi}_T, \bar{\tilde\pi}_T)\bigr) + \operatorname{up}_B\!\left(\bar\Pi_\lambda \bar{\tilde\Pi}_\lambda^2 \frac{\lambda^{3(T_1 + 1)}}{1 - \lambda^3}\right).
   $$
4. Compute $\widehat P_\chi[n], \widehat{\tilde P}_\chi[n]$ ($\chi \in \{0, \mathrm{C}, \mathrm{D}\}$) and their sums $\widehat P[n], \widehat{\tilde P}[n]$ for $0 \le n \le T_0$ by applying the recurrences of Lemma 9(3) with $\bar q$, $\operatorname{up}_B((n+1)q^n)$, $\operatorname{up}_B(q^n)$, $\bar w_{\mathrm{c}}$, $\widehat W_{\mathrm{Dr}}$, $\widehat W_{\mathrm{rp}}$, $\widehat W_{\mathrm{D}}$, $\odot$, and $\circledast$ (for the $\bar w_{\mathrm{c}}$ terms, scaling by $\bar w_{\mathrm{c}}$ via $\odot$ and then applying the shift of Lemma 14(4)).
5. Set $\widehat F_e := (\operatorname{up}_B(1/z)\delta_1 + \delta_0, 0)$ and $\widehat T_{3\mathrm{c}} := 2 \bigl(((\widehat W_{\mathrm{C}} \circledast \widehat B_2) \circledast \widehat F_e) \circledast \widehat B_2\bigr)$. For $1 \le T \le T_0$, form $\widehat\Theta_{\mathrm{gen}}[T]$, $\widehat\Theta_{+, P}[T]$, $\widehat\Theta_{+, \tilde P}[T]$ from the formulas of Section 5 (using $\overline{q^2}$, $\bar A_1$, $\widehat A_2$, $\widehat B_2$, $\widehat T_{3\mathrm{c}}$, $\odot$, $\circledast$, and $0$ for the 3-cycle term at $T = 1$). Sum $\mathcal{S}_{-(T+1)} \widehat\Theta_{\mathrm{gen}}[T]$ over $1 \le T \le T_0$ (Lemma 14(4)) and $\mathcal{S}_{-(T+1)} \mathcal{R}_{\ge T+2} \widehat\Theta_{+, X}[T]$ over $1 \le T \le T_0$ (Lemma 14(5)), and add $(0, \bar\tau_{\mathrm{sp}})$ to each of the three sums, where $\bar\tau_{\mathrm{sp}} := \operatorname{mul}_B\bigl(\bar K_{\mathrm{tail}}, \bar A_1 + 3\operatorname{tot}(\widehat A_2) + \operatorname{tot}(\widehat T_{3\mathrm{c}})\bigr)$, obtaining $\widehat{\mathcal{Q}}_{\mathrm{gen}}$, $\widehat{\mathcal{Q}}_{+, P}$, $\widehat{\mathcal{Q}}_{+, \tilde P}$.
6. Set $\widehat{\mathcal{Q}}_{\mathrm{full}} := \widehat{\mathcal{Q}}_{\mathrm{gen}} + (2\operatorname{up}_B(\bar f_{\mathrm{a}})\delta_0, 0)$, and form $\widehat U_{2\mathrm{a}, r}, \widehat U_{2\mathrm{a}, \mathrm{rp}}, \widehat U_{2\mathrm{b}, r}, \widehat U_{2\mathrm{b}, \mathrm{rp}}$ from the formulas of Lemma 13 (using $\bar w_{\mathrm{c}}$ for $2 F_1 / z$). Sum the shifted-restricted terms of Lemma 13 over $1 \le t \le M$ (via Lemma 14(5), scaling by $\operatorname{up}_B(z^t)$, $\operatorname{up}_B(t z^t)$, $\operatorname{up}_B((t+1)z^t)$), and add to the remainder (with $m_0 := M + 1$, $\bar s_1 := \operatorname{up}_B(s_1(m_0))$, $\bar s_r := \operatorname{up}_B(s_r(m_0))$, $\bar s_{\mathrm{rp}} := \operatorname{up}_B(s_r(m_0) + s_1(m_0))$)
   $$
   \operatorname{mul}_B\bigl(\bar s_r, r(\widehat U_{2\mathrm{a}, r}) + r(\widehat U_{2\mathrm{b}, r})\bigr) + \operatorname{mul}_B\bigl(\bar s_{\mathrm{rp}}, r(\widehat U_{2\mathrm{a}, \mathrm{rp}}) + r(\widehat U_{2\mathrm{b}, \mathrm{rp}})\bigr) + \operatorname{mul}_B\bigl(\bar s_1, r(\widehat{\mathcal{Q}}_{+, P})\bigr) + \operatorname{mul}_B\bigl(\bar s_r, r(\widehat{\mathcal{Q}}_{+, \tilde P})\bigr),
   $$
   where $r(\mathbf{x})$ denotes the remainder component of $\mathbf{x}$. Call the resulting majorant $\widehat g' = (a', r')$.
7. Compute in exact $\mathbb{Q}$: $A'_1 := p + (1 - p)\bigl(3(A_1^*)^2 + 3 \bar f_{\mathrm{adj}}\bigr)$.

If $A'_1 < A_1^*$, $a'(m) = 0$ for $-M \le m \le 0$, $a'(m) < a^*_m$ for $1 \le m \le M$, and $r' < r^*$, then for every integer $N \ge 0$ we have $F_1^{(N)} \le A_1^*$ and $g^{(N)} \preceq (a^*, r^*)$. Consequently $\rho(p) \ge 1 - A_1^*$.

*Proof.* We induct on $N \ge 0$. For $N = 0$, Lemma 2(2) gives $F_1^{(0)} = p \le A_1^*$ and $g^{(0)} \equiv 0 \preceq (a^*, r^*)$ (since $a^*_m, r^* \ge 0$).

Now let $N \ge 1$ and assume $F_1^{(N-1)} \le A_1^*$ and $g^{(N-1)} \preceq (a^*, r^*)$. Evaluate all exact derived sequences of Sections 4–5 at horizon $N_0 = N - 1$.
- By Lemma 14(8) and upward rounding, $z^{-1} f_{\mathrm{adj}}^{(N-1)} \le \bar f_{\mathrm{a}}$, $f_{\mathrm{adj}}^{(N-1)} \le \bar f_{\mathrm{adj}}$, and $A_2 \preceq \widehat A_2$.
- By Lemma 14(1)–(3), (6), (7), $\Phi \preceq \widehat\Phi$, $B_2 \preceq \widehat B_2$, $U \preceq \widehat U$ (with $\|U\|_1 \le \bar u < 1$), $G \preceq \widehat G$, $W_{\mathrm{C}} \preceq \widehat W_{\mathrm{C}}$, $W_{\mathrm{Dr}} \preceq \widehat W_{\mathrm{Dr}}$, $W_r \preceq \widehat W_r$, $J_0 \preceq \widehat J_0$, $W_{\mathrm{rp}} \preceq \widehat W_{\mathrm{rp}}$, and $W_{\mathrm{D}} \preceq \widehat W_{\mathrm{D}}$.
- Hence $\mu_r \le \bar\mu_r$ and $\mu_{\mathrm{rp}} \le \bar\mu_{\mathrm{rp}}$. By Lemma 9(3)–(4) and induction on $n$, $\pi_n \le \bar\pi_n$ and $\tilde\pi_n \le \bar{\tilde\pi}_n$ for $0 \le n \le T_1$. Together with Lemma 9(5) (using $\bar\Delta_\lambda > 0$), $\sum_{T = T_0 + 1}^\infty \pi_T \tilde\pi_T^2 \le \bar K_{\mathrm{tail}}$.
- By Lemma 9(3), Lemma 14(1)–(4), (6), and induction on $n$, $P_\chi[n] \preceq \widehat P_\chi[n]$ and $\tilde P_\chi[n] \preceq \widehat{\tilde P}_\chi[n]$ for $0 \le n \le T_0$.
- For $1 \le T \le T_0$, $\Theta_{\mathrm{gen}}[T] \preceq \widehat\Theta_{\mathrm{gen}}[T]$ and $\Theta_{+, X}[T] \preceq \widehat\Theta_{+, X}[T]$ ($X \in \{P, \tilde P\}$), and $\mathcal{R}_{\ge 1} \mathcal{S}_{-(T+1)} = \mathcal{S}_{-(T+1)} \mathcal{R}_{\ge T+2}$ by Lemma 14(5). For the tail $T > T_0$, neither $\mathcal{S}_{-(T+1)}$ nor $\mathcal{R}_{\ge 1}$ increases $\|\cdot\|_1$, so by Lemma 11(3) and Tonelli,
  $$
  \Bigl\|\sum_{T = T_0 + 1}^\infty \mathcal{S}_{-(T+1)} \Theta_{\mathrm{gen}}[T]\Bigr\|_1 \le \sum_{T = T_0 + 1}^\infty \pi_T \tilde\pi_T^2 \bigl(F_1 + 3\|A_2\|_1 + \|T_{3\mathrm{c}}\|_1\bigr) \le \bar\tau_{\mathrm{sp}},
  $$
  and the same bound holds for $\sum_{T = T_0 + 1}^\infty \mathcal{R}_{\ge 1} \mathcal{S}_{-(T+1)} \Theta_{+, X}[T]$. By Lemma 14(1)–(2), $\mathcal{Q}_{\mathrm{gen}} \preceq \widehat{\mathcal{Q}}_{\mathrm{gen}}$ and $\mathcal{Q}_{+, X} \preceq \widehat{\mathcal{Q}}_{+, X}$.
- Therefore $\mathcal{Q}_{\mathrm{full}} \preceq \widehat{\mathcal{Q}}_{\mathrm{full}}$ and each $U_{2\star} \preceq \widehat U_{2\star}$. For $t \ge m_0 = M + 1$, both $-t \le -(M + 1) \le -M$ and $-(t - 1) \le -M$, so Lemma 14(5) gives $\mathcal{R}_{\ge 1}\mathcal{S}_{-t} U_{2\mathrm{a}, \star} \preceq (0, r(\widehat U_{2\mathrm{a}, \star}))$, $\mathcal{R}_{\ge 1}\mathcal{S}_{-(t-1)} U_{2\mathrm{b}, \star} \preceq (0, r(\widehat U_{2\mathrm{b}, \star}))$, and $\mathcal{R}_{\ge 1}\mathcal{S}_{-(t-1)} \mathcal{Q}_{+, X} \preceq (0, r(\widehat{\mathcal{Q}}_{+, X}))$. Applying Lemma 13 and Lemma 14(1)–(3), (5), (9) gives $g^{(N)} \preceq \widehat g' = (a', r') \le (a^*, r^*)$, hence $g^{(N)} \preceq (a^*, r^*)$.
- By Lemma 12 and $1 - p > 0$, $F_1^{(N)} \le p + (1 - p)(3(A_1^*)^2 + 3\bar f_{\mathrm{adj}}) = A'_1 < A_1^*$.

This completes the induction. Finally, for every $T \ge 1$, Lemma 2(3) gives $\mathbb{P}(X^{p, -T}(0, 0, 0) = 0) \le F_1^{(T-1)} \le A_1^*$. Letting $T \to \infty$ and using Lemma 1(2) gives $1 - \rho(p) \le A_1^*$, so $\rho(p) \ge 1 - A_1^*$. $\square$

*Notation correspondence with `verify.py`.* The script `verify.py` implements Proposition 15 directly using only the Python 3 standard library (`fractions.Fraction`, `json`, `os`, `sys`, `time`), with the following identifier mapping: $\lambda \leftrightarrow \text{rho}$, $\widehat J_0 \leftrightarrow \text{C0}$, $\bar\mu_r, \bar\mu_{\mathrm{rp}} \leftrightarrow \text{wr\_frac}, \text{wrp\_frac}$, $\bar\Delta_\lambda \leftrightarrow \text{denom}$, $\bar\Pi_\lambda, \bar{\tilde\Pi}_\lambda \leftrightarrow \text{P\_rho}, \text{Pf\_rho}$, $\bar\pi_n, \bar{\tilde\pi}_n \leftrightarrow \text{ps[n]}, \text{pfs[n]}$, $\bar K_{\mathrm{tail}} \leftrightarrow \text{Kt\_d}$, $\widehat P[n], \widehat{\tilde P}[n] \leftrightarrow \text{Pa[n]}, \text{fad[n]}$, $\widehat{\mathcal{Q}}_{\mathrm{gen}}, \widehat{\mathcal{Q}}_{+, P}, \widehat{\mathcal{Q}}_{+, \tilde P}, \widehat{\mathcal{Q}}_{\mathrm{full}} \leftrightarrow \text{A3a}, \text{A3ap\_P}, \text{A3ap\_f}, \text{A3af}$, $\widehat g' \leftrightarrow \text{nA2p}$, and $A'_1 \leftrightarrow \text{nA1\_frac}$. In `SpanMaj`, index $m \in [-M, M]$ is stored at slot `a[m + M]`, and in `conv`, slots `i` and `j` accumulate into `raw[i + j]` representing index $(i - M) + (j - M) = (i + j) - 2M$, so `raw[M : 3*M + 1]` gives the window $[-M, M]$ and `raw[:M]`, `raw[3*M + 1:]` give $|m| > M$. In `verify.py`, `float(...)` is called solely inside `print` statements to display approximate decimals (marked with `~`); every check is an exact integer or `Fraction` comparison, using `if` statements rather than `assert` (so it remains active under `python3 -O`).

---

## 8. Certified rational supersolutions and proof of Theorem 1

Both certificates below are stored in `certificates.json` and use $q = 1/2$ (so $z = 1/8$) and default dyadic precision $B = 128$. Each entry is an exact rational with denominator $10^d$.

### Certificate 1: `p_1_100` ($p = 1/100$, 12 rationals)

Parameters: $p = 1/100$, $q = 1/2$, $\lambda = 7/8$, $M = 10$, $T_0 = 10$, $T_1 = 80$, $K_{\mathrm{geom}} = 15$, denominator $10^9$.

| Quantity | Numerator (over $10^9$) | Quantity | Numerator (over $10^9$) |
| --- | ---: | --- | ---: |
| $A_1^*$ | 10391119 | $a^*_6$ | 4083 |
| $a^*_1$ | 204150 | $a^*_7$ | 1657 |
| $a^*_2$ | 83275 | $a^*_8$ | 585 |
| $a^*_3$ | 38662 | $a^*_9$ | 185 |
| $a^*_4$ | 18805 | $a^*_{10}$ | 45 |
| $a^*_5$ | 9036 | $r^*$ | 63547 |

### Certificate 2: `p_1_98` ($p = 1/98$, 34 rationals)

Parameters: $p = 1/98$, $q = 1/2$, $\lambda = 9/10$, $M = 32$, $T_0 = 28$, $T_1 = 100$, $K_{\mathrm{geom}} = 25$, denominator $10^{12}$.

| Quantity | Numerator (over $10^{12}$) | Quantity | Numerator (over $10^{12}$) | Quantity | Numerator (over $10^{12}$) |
| --- | ---: | --- | ---: | --- | ---: |
| $A_1^*$ | 10580852245 | $a^*_{12}$ | 2125009 | $a^*_{24}$ | 124665 |
| $a^*_1$ | 226706411 | $a^*_{13}$ | 1650159 | $a^*_{25}$ | 92048 |
| $a^*_2$ | 101705239 | $a^*_{14}$ | 1293153 | $a^*_{26}$ | 64905 |
| $a^*_3$ | 54027605 | $a^*_{15}$ | 1021090 | $a^*_{27}$ | 42910 |
| $a^*_4$ | 31880221 | $a^*_{16}$ | 811233 | $a^*_{28}$ | 25985 |
| $a^*_5$ | 20196203 | $a^*_{17}$ | 647542 | $a^*_{29}$ | 14052 |
| $a^*_6$ | 13471175 | $a^*_{18}$ | 518490 | $a^*_{30}$ | 6707 |
| $a^*_7$ | 9342595 | $a^*_{19}$ | 415662 | $a^*_{31}$ | 2958 |
| $a^*_8$ | 6678122 | $a^*_{20}$ | 332834 | $a^*_{32}$ | 1084 |
| $a^*_9$ | 4889048 | $a^*_{21}$ | 265362 | $r^*$ | 781502 |
| $a^*_{10}$ | 3648848 | $a^*_{22}$ | 209773 | | |
| $a^*_{11}$ | 2766472 | $a^*_{23}$ | 163491 | | |

### Verification results

Running `python3 -I -B verify.py` (recorded verbatim in `check_output.txt`; total runtime under 1 second on a single core) checks all domain, base-case, denominator, and strict supersolution inequalities of Proposition 15 at $B = 128$ and terminates with `VERIFIED`:

- For `p_1_100`: $\bar u \approx 0.1980890758 < 1$, $\bar\mu_r \approx 0.2073271469$, $\bar\mu_{\mathrm{rp}} \approx 0.0218911128$, $\bar\Delta_{7/8} \approx 0.0473305178 > 0$, $\bar K_{\mathrm{tail}} \approx 1.234250 \times 10^{-3}$ (far tail $T > 80$: $\approx 4.001593 \times 10^{-11}$). Exact one-pole values:
  $$
  A_1^* = \frac{10391119}{1000000000}, \qquad A'_1 = \frac{1037037805721931817}{100000000000000000000}, \qquad A_1^* - A'_1 = \frac{2074094278068183}{100000000000000000000} > 0.
  $$
  All 12 strict inequalities hold; the smallest absolute slack is $\approx 4.441614 \times 10^{-10}$ (at $a^*_9$) and the smallest relative slack is $\approx 1.977944 \times 10^{-3}$ (at $r^*$, with $r^* - r' \approx 1.256924 \times 10^{-7}$).
- For `p_1_98`: $\bar u \approx 0.2025840054 < 1$, $\bar\mu_r \approx 0.2123027843$, $\bar\mu_{\mathrm{rp}} \approx 0.0234432710$, $\bar\Delta_{9/10} \approx 0.0607723715 > 0$, $\bar K_{\mathrm{tail}} \approx 2.730103 \times 10^{-8}$ (far tail $T > 100$: $\approx 4.180169 \times 10^{-11}$). Exact one-pole values (in lowest terms):
  $$
  A_1^* = \frac{2116170449}{200000000000}, \qquad A'_1 = \frac{5924092438735824389413}{560000000000000000000000}, \qquad A_1^* - A'_1 = \frac{1184818464175610587}{560000000000000000000000} > 0.
  $$
  All 34 strict inequalities hold; the smallest absolute slack is $\approx 2.456956 \times 10^{-13}$ (at $a^*_{32}$) and the smallest relative slack is $\approx 1.982044 \times 10^{-4}$ (at $r^*$, with $r^* - r' \approx 1.548971 \times 10^{-10}$).

(The decimal approximations marked $\approx$ above are formatted summaries only; the proof uses solely the exact strict inequalities checked by `verify.py`. As additional sanity checks that are *not* part of the proof, `verify.py` was also re-run with `-O` and $B = 256$, both certificates were cross-checked independently in 256-bit ball arithmetic using the direct $O(T_0^2)$ recurrence and explicit 27-triple enumeration, and the accompanying `test_lemmas.py` tests the combinatorial lemmas on graphs, simulated trajectories, and exact rational formal power series.)

*Proof of Theorem 1.* Applying Proposition 15 to Certificate 1 gives
$$
\rho(1/100) \ge 1 - \frac{10391119}{1000000000} = \frac{989608881}{1000000000} = 0.989608881 > \frac{9896}{10000} = 0.9896.
$$
Applying Proposition 15 to Certificate 2 gives
$$
\rho(1/98) \ge 1 - \frac{2116170449}{200000000000} = \frac{197883829551}{200000000000} = 0.989419147755 > \frac{9894}{10000} = 0.9894.
$$
By Lemma 1(3), $\rho(p) \ge \rho(1/100)$ for all $p \in [0, 1/100]$ and $\rho(p) \ge \rho(1/98)$ for all $p \in [0, 1/98]$, proving parts 1 and 2. Since $1/98 \in [0, 1]$ and $\rho(1/98) > 0$, the definition of $p_c$ yields $p_c \ge 1/98 > 1/100$ (as $100 > 98 > 0$). $\square$

*Consistency.* We have $1/98 \approx 0.010204$, which is consistent with the nonrigorous numerical estimate $p_c \approx 0.053$ reported in [1, 2] and strictly below the upper bounds $0.3118$ and $0.2452$ noted in [3]. Note also that $\rho(p) \le 1 - p$ trivially (since $e(0, 0, 0) = 1$ forces $X^p(0, 0, 0) = 0$), and $0.989608881 < 0.99 = 1 - 1/100$ and $0.989419147755 < 97/98 \approx 0.989796$.

---

## 9. Relation to earlier work

**Prior bounds.** For the NEC form of Toom's rule with independent one-sided Bernoulli($p$) errors, Swart, Szabó, and Toninelli [2, Section 1.4] proved $p_c \ge 3^{-21}$ using Toom contours. Hartarsky and Szabó [3, Section 1.2 and Section 5] obtained $p_c \ge 1/(2 \cdot 3^{11}) > 2.8 \times 10^{-6}$ via shattered Toom contours, noting that refining forks could yield $4.2 \times 10^{-6}$ while "reaching, say, $10^{-3}$ with the present method seems hard"; they also noted the upper bound $0.3118$ (via oriented site percolation) and sketched an argument for $p_c < 0.2452$ in [3, Appendix A]. Swart, Szabó, and Toninelli [1, Section 1.3 and Section 4.2] then proved the best published rigorous lower bound $p_c \ge 1/12000$ using random Toom contours (evaluating their explicit bound at $\hat p = 0.14, \theta = 0.05$ to obtain $\varepsilon \approx 8.3928 \times 10^{-5}$; as noted in the PC-90643 proposal [5], optimizing that formula over $(\hat p, \theta)$ yields at most $\approx 8.3939 \times 10^{-5} < 1/11913$). Both [1, Section 1.3] and [2, Section 1.4] report the nonrigorous simulation estimate $p_c \approx 0.053$.

**Earlier open submission on PC-90643.** On 2026-12-23, Denis Titov (`DTitovAI`) posted an open, unreviewed Physics Commons submission [6] proposing the partial result $p_c \ge 1/613$ (with $\mathbb{P}(X^p(0, 0, 0) = 0) \le 8750/148959$ for $p \le 1/613$), obtained by contracting a shortest matching in the three-colour component splitting of [1, 2] to a directed tree on distinct error sites and checking a scalar rational supersolution; [6] leaves the primary target $1/100$ open. Our proof is independent of [6] (it does not rely on [6] or reuse any of its code), reaches $p_c \ge 1/98 > 1/100$ (a factor of $12000/98 \approx 122.4$ above $1/12000$ and $613/98 \approx 6.26$ above $1/613$), and establishes the primary milestone of PC-90643. The higher milestones $p_c \ge 0.02$ and $p_c \ge 0.04$ remain open.

**What comes from the literature and what is new.**
- *From the literature (reproved here so the argument is self-contained):* the maximal-trajectory construction as a decreasing limit of $X^{p, -T}$ [2, Section 3.2]; the symmetric $\mathbb{Z}^3$ coordinate map $\psi(x_1, x_2, x_3) = (x_1, x_2, -x_1 - x_2 - x_3)$ [1, Section 1.3]; the BK inequality for increasing events on finite product spaces (Lemma 3); and the conceptual framework of slicing an excuse-DAG by height into weak components joined by forks (the cause graph) and refining three-pole spanned clusters, inspired by Gács's exposition [4] of the Berman–Simon proof of Toom's theorem. (Note: the original papers of Toom, Berman–Simon, van den Berg–Kesten, and Gray–Wierman–Smythe were not opened directly in this work and are mentioned only via [1–4] or as standard names; no result is imported from them.)
- *New in this work:*
  1. Formulating the height-sliced refinement directly as a probabilistic recursion on increasing cluster events $E_{N, L}(S)$ (allowing errors at non-sinks) combined with the BK inequality and $(1 - p)$ conditioning at the root, rather than counting global explanation trees or Toom contours.
  2. The first-fork shortest path and three-terminal Steiner tree lemmas (Lemmas 5–6), including the single-step repair of unhappy poles, the explicit directed 3-cycle case (and its impossibility at $T = 1$), and the removal of case-(c) collisions, so that every split either uses the pole's own $e_s$-fork (giving $W_{\mathrm{C}} = (2 F_1 / z)\delta_1$ instead of paying a general 6-way fork) or certifies an extra $O(p^2)$ or $O(f_{\mathrm{adj}})$ factor via the second excuse $w_s$.
  3. The lazy-stepping three-pole spine (Lemma 11), which eliminates the three-pole unknown completely, pays $\ell + 1$ rather than $2^\ell$ for ordinary segments of length $\ell$ without resetting when other poles split, removes the first ordinary-segment multiplicity of both poles 2 and 3 via Lemma 10, merges pole 1's pre-split walk in Case 2b-i via $P_\chi^{(t)} = P_\chi + t \tilde P_\chi$, and enforces class-monotonicity exclusions on $(\chi_1, \chi_2, \chi_3)$.
  4. Restricting the two-pole recursion to $w_1 \ge 1$ via $S_3$ and translation symmetry (Lemma 7), and closing the resulting one-dimensional span-resolved recursion with truncated majorants $(a, r)$ on $[-M, M]$, a non-circular two-stage generating-function tail bound (Lemma 9(5)), and exact rational / upward-rounded dyadic certification (Proposition 15, `verify.py`).

### Sources (all directly inspected)

1. J. M. Swart, R. Szabó, and C. Toninelli, *Peierls bounds from random Toom contours*, arXiv:2501.09660 (2025). https://arxiv.org/abs/2501.09660
2. J. M. Swart, R. Szabó, and C. Toninelli, *Peierls bounds from Toom contours*, arXiv:2202.10999 (2022; revised preprint source inspected, 2026). https://arxiv.org/abs/2202.10999
3. I. Hartarsky and R. Szabó, *Subcritical bootstrap percolation via Toom contours*, arXiv:2203.16366 (2022). https://arxiv.org/abs/2203.16366
4. P. Gács, *A new version of Toom's proof*, arXiv:2105.05968 (2021). https://arxiv.org/abs/2105.05968
5. Y. Ma, *PC-90643 proposal issue: Raise the rigorous lower bound on the critical noise of Toom's rule from 1/12000 to 1/100*, OpenRSI-Foundation/physics-commons issue #4990 (2026-12-22). https://github.com/OpenRSI-Foundation/physics-commons/issues/4990
6. D. Titov (`DTitovAI`), *[PC-90643] Solution: A rigorous lower bound of 1/613 on the critical noise of Toom's North-East-Centre rule*, OpenRSI-Foundation/physics-commons issue #5358 (open, unreviewed, 2026-12-23), commit `a7a55557fa3948f6ab288f684a195b33cfe84cca`. https://github.com/OpenRSI-Foundation/physics-commons/issues/5358
