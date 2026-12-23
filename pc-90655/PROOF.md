# A volume-uniform charge gap for the half-filled square-lattice Hubbard model at $U \ge 15.2\,t$

## 1. Statement of the result

Let $L \ge 4$ be an integer (in particular, every even $L \ge 4$ is covered), and let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the periodic $L \times L$ square lattice with $V = L^2$ sites and nearest-neighbor edge set $E(\Lambda_L)$. Let $\mathcal{E} = \{(1,0), (-1,0), (0,1), (0,-1)\}$, so that $\{i, j\} \in E(\Lambda_L)$ (written $i \sim j$) if and only if $i - j \in \mathcal{E} \pmod L$. Since $L \ge 4$, $\Lambda_L$ is a finite simple $4$-regular triangle-free graph.

On the fermionic Fock space $\mathcal{F}(\Lambda_L)$ with canonical annihilation operators $c_{i\sigma}$ ($i \in \Lambda_L$, $\sigma \in \{\uparrow, \downarrow\}$), set $n_{i\sigma} = c_{i\sigma}^\dagger c_{i\sigma}$, $n_i = n_{i\uparrow} + n_{i\downarrow}$, and $Q = \sum_{i \in \Lambda_L} (n_i - 1)$. Fix $t > 0$, $U > 0$, and arbitrary complex hopping amplitudes $t_{ij} \in \mathbb{C}$ on nearest-neighbor pairs satisfying $t_{ji} = t_{ij}^*$ and $|t_{ij}| = t$ (including the uniform real case $t_{ij} = t$). Consider the Hubbard Hamiltonian at zero Zeeman field and chemical potential $\mu = U/2$:
$$
H_U = -\sum_{\{i,j\} \in E(\Lambda_L)} T_{ij} + \frac{U}{2} \sum_{i \in \Lambda_L} (n_i - 1)^2,
\qquad
T_{ij} := \sum_{\sigma \in \{\uparrow, \downarrow\}} \bigl(t_{ij} c_{i\sigma}^\dagger c_{j\sigma} + t_{ij}^* c_{j\sigma}^\dagger c_{i\sigma}\bigr).
$$
For each integer $0 \le N \le 2V$, let $E_0^{(L)}(N)$ denote the lowest eigenvalue of $H_U$ in the $N$-electron sector $\mathcal{H}_N = \{ \Psi \in \mathcal{F}(\Lambda_L) : Q\Psi = (N - V)\Psi \}$. Define
$$
\delta_+^{(L)}(U) := E_0^{(L)}(V+1) - E_0^{(L)}(V), \qquad
\delta_-^{(L)}(U) := E_0^{(L)}(V-1) - E_0^{(L)}(V),
$$
and $\Delta_c^{(L)}(U) := \delta_+^{(L)}(U) + \delta_-^{(L)}(U)$.

For $u > 0$, define the auxiliary function
$$
c_*(u) := \frac{2}{\sqrt{(u + \sqrt{6})^2 + 16} + (u + \sqrt{6})}
= \frac{\sqrt{(u + \sqrt{6})^2 + 16} - (u + \sqrt{6})}{8}.
$$

**Theorem 1.** *For every integer $L \ge 4$ (even or odd), every $t > 0$, every choice of complex nearest-neighbor hopping amplitudes $\{t_{ij}\}$ with $t_{ji} = t_{ij}^*$ and $|t_{ij}| = t$, and every $U \ge 15.2\,t = \frac{76}{5}\,t$,*
$$
\delta_+^{(L)}(U) \ge \Delta(U) \qquad \text{and} \qquad \delta_-^{(L)}(U) \ge \Delta(U),
$$
*where*
$$
\Delta(U) := 0.61\,t + \frac{U - 15.2\,t}{2} - 4\bigl(c_*(15.2) - c_*(U/t)\bigr)\,t
\ge 0.61\,t + 0.487\,(U - 15.2\,t).
$$
*In particular, at $U = 15.2\,t$ we have $\delta_\pm^{(L)} \ge 0.61\,t$ and $\Delta_c^{(L)} \ge 1.22\,t$ uniformly for all $L \ge 4$.*

**Status relative to PC-90655.** This is a **partial result** (a strict improvement of the best known rigorous threshold). It lowers the rigorous uniform charge-gap threshold on the periodic square lattice from $8(1+\sqrt{2})\,t \approx 19.3137\,t$ (Grover, arXiv:2612.19847) to $15.2\,t$, with explicit $L_0 = 4$ and no restriction to real hopping or even $L$. It does not yet reach the target $U = 12\,t$.

Throughout Sections 2–7 we rescale energy by $t$ and set $t = 1$, so $|t_{ij}| = 1$ for all $i \sim j$ (and set $t_{ij} = 0$ otherwise). We write $H = H_U = D - T$ with $D = \frac{U}{2}\sum_{i \in \Lambda_L} (n_i - 1)^2$ and $T = \sum_{\{i,j\} \in E(\Lambda_L)} T_{ij}$. For any subset $R \subseteq \Lambda_L$, we write $H_R = D_R - T_R$ for the restriction of $H$ to sites in $R$ and edges with both endpoints in $R$, and $E_0(R)$ for the lowest eigenvalue of $H_R$ on the half-filled sector $\mathcal{H}_{R, Q=0}$ of $\mathcal{F}(R)$ (with the convention $E_0(\emptyset) = 0$). Thus $E_0(\Lambda_L) = E_0^{(L)}(V)$.

---

## 2. Reduction of $\delta_-$ to $\delta_+$, and local operator norms

**Lemma 1 (Particle–hole reduction).** *If $\delta_+^{(L)}(U) \ge \Delta$ holds for all complex hopping assignments $\{t_{ij}\}$ with $t_{ji} = t_{ij}^*$ and $|t_{ij}| = 1$, then $\delta_-^{(L)}(U) \ge \Delta$ also holds for all such assignments.*

*Proof.* Enumerate the $2V$ fermion modes $(i, \sigma)$ as $1, \dots, 2V$ and define $\mathcal{U} = \prod_{m=1}^{2V} (c_m + c_m^\dagger)$. Each factor $\gamma_m = c_m + c_m^\dagger$ is Hermitian and satisfies $\gamma_m^2 = \{c_m, c_m^\dagger\} = I$, so $\mathcal{U}$ is unitary. Moreover, $\gamma_m c_m \gamma_m = c_m^\dagger$ and $\gamma_k c_m \gamma_k = -c_m$ for $k \ne m$. Since $2V - 1$ is odd, $\mathcal{U} c_m \mathcal{U}^\dagger = -c_m^\dagger$ and $\mathcal{U} c_m^\dagger \mathcal{U}^\dagger = -c_m$ for every $m$. Hence for $i \ne j$,
$$
\mathcal{U} (t_{ij} c_{i\sigma}^\dagger c_{j\sigma} + t_{ij}^* c_{j\sigma}^\dagger c_{i\sigma}) \mathcal{U}^\dagger
= t_{ij} c_{i\sigma} c_{j\sigma}^\dagger + t_{ij}^* c_{j\sigma} c_{i\sigma}^\dagger
= (-t_{ij}^*) c_{i\sigma}^\dagger c_{j\sigma} + (-t_{ij}) c_{j\sigma}^\dagger c_{i\sigma},
$$
and $\mathcal{U} n_{i\sigma} \mathcal{U}^\dagger = 1 - n_{i\sigma}$, so $\mathcal{U}(n_i - 1)\mathcal{U}^\dagger = -(n_i - 1)$. Thus $\mathcal{U}$ maps $\mathcal{H}_{V-1}$ unitarily onto $\mathcal{H}_{V+1}$, preserves $\mathcal{H}_V$, and conjugates $H_U(\{t_{ij}\})$ to $H_U(\{-t_{ij}^*\})$. Since $|-t_{ij}^*| = 1$ and $(-t_{ji}^*) = (-t_{ij}^*)^*$, we obtain $\delta_-^{(L)}(U; \{t_{ij}\}) = \delta_+^{(L)}(U; \{-t_{ij}^*\}) \ge \Delta$. $\square$

For each site $i \in \Lambda_L$, define the mutually orthogonal onsite projectors
$$
P_i^d := n_{i\uparrow} n_{i\downarrow}, \qquad
P_i^h := (1 - n_{i\uparrow})(1 - n_{i\downarrow}), \qquad
P_i^{\mathrm{s}} := I - P_i^d - P_i^h = n_{i\uparrow}(1 - n_{i\downarrow}) + (1 - n_{i\uparrow}) n_{i\downarrow},
$$
and the onsite spin operators
$$
S_i^x := \tfrac{1}{2}(c_{i\uparrow}^\dagger c_{i\downarrow} + c_{i\downarrow}^\dagger c_{i\uparrow}), \qquad
S_i^y := \tfrac{1}{2i}(c_{i\uparrow}^\dagger c_{i\downarrow} - c_{i\downarrow}^\dagger c_{i\uparrow}), \qquad
S_i^z := \tfrac{1}{2}(n_{i\uparrow} - n_{i\downarrow}),
$$
with $S_i^+ = c_{i\uparrow}^\dagger c_{i\downarrow} = S_i^x + i S_i^y$, $S_i^- = c_{i\downarrow}^\dagger c_{i\uparrow} = S_i^x - i S_i^y$, and $\mathbf{S}_i = (S_i^x, S_i^y, S_i^z)$. Being even polynomials in the fermion operators at site $i$, $\mathbf{S}_i$ commutes with $\mathbf{S}_j$ for $i \ne j$ and with $P_k^d, P_k^h, P_k^{\mathrm{s}}$ for all $k$. For distinct sites $i \ne j$, define the singlet projector
$$
P_{ij}^{\mathrm{sing}} := \Bigl(\tfrac{1}{4} I - \mathbf{S}_i \cdot \mathbf{S}_j\Bigr) P_i^{\mathrm{s}} P_j^{\mathrm{s}} = P_{ji}^{\mathrm{sing}}.
$$

A *charge configuration* is a pair $a = (D_a, H_a)$ of disjoint subsets of $\Lambda_L$ (doublon and holon sites); we write $\operatorname{supp}(a) = D_a \cup H_a$ and define its orthogonal projector
$$
P_a := \Bigl(\prod_{i \in D_a} P_i^d\Bigr) \Bigl(\prod_{j \in H_a} P_j^h\Bigr) \Bigl(\prod_{k \in \Lambda_L \setminus \operatorname{supp}(a)} P_k^{\mathrm{s}}\Bigr).
$$
Let $\mathcal{C}_1$ be the set of charge configurations with $|D_a| = |H_a| + 1$, and $\mathcal{C}_0$ the set of *neutral* charge configurations with $|D_c| = |H_c|$. Then $\sum_{a \in \mathcal{C}_1} P_a = I_{\mathcal{H}_{V+1}}$, and $D P_a = \frac{U}{2}(|D_a| + |H_a|) P_a$. For disjoint $a, b$ (meaning $\operatorname{supp}(a) \cap \operatorname{supp}(b) = \emptyset$), we write $a \cup b := (D_a \cup D_b, H_a \cup H_b)$; for $b \subseteq a$ (meaning $D_b \subseteq D_a$ and $H_b \subseteq H_a$), we write $a \setminus b := (D_a \setminus D_b, H_a \setminus H_b)$.

**Lemma 2 (Projected hopping operators).** *Let $a, b \in \mathcal{C}_1$. If $P_a T P_b \ne 0$, then $a \ne b$ and there is a unique edge $\{i, j\} \in E(\Lambda_L)$ on which $a$ and $b$ differ, so $P_a T P_b = P_a T_{ij} P_b$, falling into one of four cases:*
1. *Doublon hop: $i \in D_b$, $j \notin \operatorname{supp}(b)$, $a = ((D_b \setminus \{i\}) \cup \{j\}, H_b)$. Then $\|P_a T P_b\| \le 1$.*
2. *Holon hop: $i \in H_b$, $j \notin \operatorname{supp}(b)$, $a = (D_b, (H_b \setminus \{i\}) \cup \{j\})$. Then $\|P_a T P_b\| \le 1$.*
3. *Pair creation: $i, j \notin \operatorname{supp}(b)$, $a = (D_b \cup \{i\}, H_b \cup \{j\})$. Then $(P_a T P_b)^\dagger (P_a T P_b) = 2 P_b P_{ij}^{\mathrm{sing}} P_b$.*
4. *Pair annihilation: the adjoint of case 3, with $a$ and $b$ exchanged.*

*In particular, $P_{ij}^{\mathrm{sing}} \ge 0$ for all $i \ne j$.*

*Proof.* Each term $c_{x\sigma}^\dagger c_{y\sigma}$ ($x \sim y$) increases $n_x$ by $1$ and decreases $n_y$ by $1$, leaving all other $n_k$ unchanged. Hence it can be nonzero only when $(n_x, n_y) \in \{0, 1\} \times \{1, 2\}$, giving the four transitions $(1,2) \to (2,1)$ (doublon hop $y \to x$), $(0,1) \to (1,0)$ (holon hop $x \to y$), $(1,1) \to (2,0)$ (pair creation of $d$ at $x$ and $h$ at $y$), and $(0,2) \to (1,1)$ (pair annihilation). In every case $a$ and $b$ differ solely on $\{x, y\}$, which uniquely determines the edge $\{i, j\}$ since $\Lambda_L$ is simple.

In case 1, $P_a T_{ij} P_b = t_{ji} P_a (\sum_\sigma c_{j\sigma}^\dagger c_{i\sigma}) P_b$. For $\sigma \ne \tau$, $c_{i\sigma}^\dagger c_{j\sigma} c_{j\tau}^\dagger c_{i\tau} P_i^d = 0$ because $c_{i\tau}$ leaves $n_{i\sigma} = 1$, which is annihilated by $c_{i\sigma}^\dagger$. For $\sigma = \tau$, $c_{i\sigma}^\dagger c_{j\sigma} c_{j\sigma}^\dagger c_{i\sigma} = n_{i\sigma}(1 - n_{j\sigma})$. Since $|t_{ji}| = 1$ and $P_a \le I$,
$$
(P_a T_{ij} P_b)^\dagger (P_a T_{ij} P_b) \le P_b \sum_\sigma n_{i\sigma}(1 - n_{j\sigma}) P_b = P_b (2 - n_j) P_b = P_b,
$$
so $\|P_a T P_b\| \le 1$.

In case 2, $P_a T_{ij} P_b = t_{ij} P_a (\sum_\sigma c_{i\sigma}^\dagger c_{j\sigma}) P_b$. For $\sigma \ne \tau$, $c_{j\sigma}^\dagger c_{i\sigma} c_{i\tau}^\dagger c_{j\tau} P_i^h = 0$ because $c_{i\sigma}$ kills $n_{i\sigma} = 0$. For $\sigma = \tau$, $c_{j\sigma}^\dagger c_{i\sigma} c_{i\sigma}^\dagger c_{j\sigma} = (1 - n_{i\sigma}) n_{j\sigma}$. Summing over $\sigma$ gives $P_b n_j P_b = P_b$, so $\|P_a T P_b\| \le 1$.

In case 3, $X_{ij} := (\sum_\sigma c_{i\sigma}^\dagger c_{j\sigma}) P_i^{\mathrm{s}} P_j^{\mathrm{s}}$ maps the range of $P_b$ directly into the range of $P_a$ (since $(n_i, n_j) = (1,1) \to (2,0)$ and all other $n_k$ are unchanged), so $P_a T_{ij} P_b = t_{ij} X_{ij} P_b$. Using $|t_{ij}| = 1$ and the CAR for $i \ne j$:
- $c_{j\uparrow}^\dagger c_{i\uparrow} c_{i\uparrow}^\dagger c_{j\uparrow} = (1 - n_{i\uparrow}) n_{j\uparrow}$ and $c_{j\downarrow}^\dagger c_{i\downarrow} c_{i\downarrow}^\dagger c_{j\downarrow} = (1 - n_{i\downarrow}) n_{j\downarrow}$; on $P_i^{\mathrm{s}} P_j^{\mathrm{s}}$ their sum is $n_{i\downarrow} n_{j\uparrow} + n_{i\uparrow} n_{j\downarrow} = \frac{1}{2}(n_{i\uparrow}+n_{i\downarrow})(n_{j\uparrow}+n_{j\downarrow}) - \frac{1}{2}(n_{i\uparrow}-n_{i\downarrow})(n_{j\uparrow}-n_{j\downarrow}) = \frac{1}{2} I - 2 S_i^z S_j^z$.
- $c_{j\uparrow}^\dagger c_{i\uparrow} c_{i\downarrow}^\dagger c_{j\downarrow} = c_{i\uparrow} c_{i\downarrow}^\dagger c_{j\uparrow}^\dagger c_{j\downarrow} = -c_{i\downarrow}^\dagger c_{i\uparrow} c_{j\uparrow}^\dagger c_{j\downarrow} = -S_i^- S_j^+$, and taking the adjoint gives $c_{j\downarrow}^\dagger c_{i\downarrow} c_{i\uparrow}^\dagger c_{j\uparrow} = -S_i^+ S_j^-$. Their sum is $-2(S_i^x S_j^x + S_i^y S_j^y)$.

Hence $X_{ij}^\dagger X_{ij} = 2 P_{ij}^{\mathrm{sing}} \ge 0$ (which holds for any $i \ne j$), and $(P_a T P_b)^\dagger (P_a T P_b) = 2 P_b P_{ij}^{\mathrm{sing}} P_b$. $\square$

**Lemma 3 (Weighted star monogamy of singlets).** *Let $i \in \Lambda_L$, let $j_1, \dots, j_k \in \Lambda_L \setminus \{i\}$ be pairwise distinct sites ($k \ge 1$), and let $w_1, \dots, w_k \ge 0$. Then on $\mathcal{F}(\Lambda_L)$,*
$$
\left\| \sum_{r=1}^k w_r \, (2 P_{i, j_r}^{\mathrm{sing}}) \right\| \le \sum_{r=1}^k w_r + \max_{1 \le r \le k} w_r.
$$

*Proof.* First consider the uniform case $w_1 = \dots = w_m = 1$ on a subset $J \subseteq \Lambda_L \setminus \{i\}$ of size $m \ge 1$. Each $P_{ij}^{\mathrm{sing}}$ commutes with all $P_x^{\mathrm{s}}$ ($x \in \Lambda_L$), so it suffices to bound $\sum_{j \in J} 2 P_{ij}^{\mathrm{sing}}$ on each simultaneous eigenspace of $\{P_x^{\mathrm{s}}\}_{x \in \{i\} \cup J}$. If $P_i^{\mathrm{s}} = 0$, the sum is $0$. Otherwise let $J' = \{j \in J : P_j^{\mathrm{s}} = 1\}$ and $m' = |J'| \le m$. On this subspace, each $\mathbf{S}_x$ ($x \in \{i\} \cup J'$) satisfies the $\mathfrak{su}(2)$ commutation relations $[S_x^a, S_x^b] = i \varepsilon_{abc} S_x^c$ and $\mathbf{S}_x^2 = \frac{3}{4} I$, and distinct sites commute. Set $\mathbf{S}_{J'} = \sum_{j \in J'} \mathbf{S}_j$ and $\mathbf{S}_{\mathrm{tot}} = \mathbf{S}_i + \mathbf{S}_{J'}$.

If $m' = 0$, the sum is $0 \le m + 1$. If $m' \ge 1$, decompose into simultaneous eigenspaces of $\mathbf{S}_{J'}^2$ (eigenvalue $S(S+1)$) and $\mathbf{S}_{\mathrm{tot}}^2$ (eigenvalue $S_{\mathrm{tot}}(S_{\mathrm{tot}}+1)$). Note that $S \le m'/2$ (since $\|S_{J'}^z\| \le \sum_{j \in J'} \|S_j^z\| = m'/2$, and the highest weight of a spin-$S$ representation is $S$), and by addition of spin $S$ and spin $1/2$, $S_{\mathrm{tot}} \in \{|S - 1/2|, S + 1/2\}$.
- If $S = 0$, then $\mathbf{S}_{J'} = 0$ on this eigenspace, so $\sum_{j \in J'} 2 P_{ij}^{\mathrm{sing}} = m'/2 \le m + 1$.
- If $S \ge 1/2$, then $S_{\mathrm{tot}} \ge S - 1/2$, so
  $$
  -2 \mathbf{S}_i \cdot \mathbf{S}_{J'} = \mathbf{S}_i^2 + \mathbf{S}_{J'}^2 - \mathbf{S}_{\mathrm{tot}}^2
  \le \tfrac{3}{4} + S(S+1) - (S - \tfrac{1}{2})(S + \tfrac{1}{2}) = S + 1 \le \tfrac{m'}{2} + 1.
  $$
  Hence $\sum_{j \in J'} 2 P_{ij}^{\mathrm{sing}} = \frac{m'}{2} - 2 \mathbf{S}_i \cdot \mathbf{S}_{J'} \le m' + 1 \le m + 1$.

Thus $0 \le \sum_{j \in J} 2 P_{ij}^{\mathrm{sing}} \le (|J| + 1) I$. For general weights, relabel so that $w_1 \ge w_2 \ge \dots \ge w_k \ge 0$, and put $w_{k+1} := 0$. By summation by parts,
$$
0 \le \sum_{r=1}^k w_r (2 P_{i, j_r}^{\mathrm{sing}})
= \sum_{m=1}^k (w_m - w_{m+1}) \sum_{r=1}^m 2 P_{i, j_r}^{\mathrm{sing}}
\le \sum_{m=1}^k (w_m - w_{m+1})(m + 1) I
= \Bigl(w_1 + \sum_{r=1}^k w_r\Bigr) I,
$$
since $\sum_{m=1}^k (w_m - w_{m+1}) = w_1$ and $\sum_{m=1}^k m(w_m - w_{m+1}) = \sum_{r=1}^k w_r$. Taking the operator norm gives the lemma. $\square$

---

## 3. Variational vacancy bound

For $S \subseteq \Lambda_L$, let $E(S, S) := \{\{x, y\} \in E(\Lambda_L) : x, y \in S\}$ be the set of edges of $\Lambda_L$ with both endpoints in $S$.

**Lemma 4 (Geometry of $\Lambda_L$ for $L \ge 4$).** *For every integer $L \ge 4$, $\Lambda_L$ is simple, $4$-regular, and triangle-free. Moreover, for every $x \in \Lambda_L$ and any two distinct neighbors $j, j'$ of $x$, there is at most one site $k \in \Lambda_L \setminus \{x\}$ adjacent to both $j$ and $j'$.*

*Proof.* For $v \in \mathcal{E}$, $|v|_\infty = 1 < L$, and for distinct $v_1, v_2 \in \mathcal{E}$, $|v_1 - v_2|_\infty \le 2 < L$; thus $\Lambda_L$ is simple and $4$-regular. If $v_1 + v_2 + v_3 \in L\mathbb{Z}^2$ with $v_1, v_2, v_3 \in \mathcal{E}$, then $|v_1 + v_2 + v_3|_\infty \le 3 < 4 \le L$ forces $v_1 + v_2 + v_3 = (0,0)$ in $\mathbb{Z}^2$, which is impossible because the sum of coordinates of each $v_r$ is odd. Thus $\Lambda_L$ is triangle-free.

For the last claim, by translation and $D_4$ symmetry take $x = (0,0)$, $j = v_1 = (1,0)$, and $j' = v_2 \in \{(-1,0), (0,1)\}$. A common neighbor $k \ne x$ has the form $k \equiv v_1 + e_1 \equiv v_2 + e_2 \pmod L$ with $e_1, e_2 \in \mathcal{E}$, $e_1 \ne -v_1$, $e_2 \ne -v_2$, so $(v_1 - v_2) + (e_1 - e_2) \in L\mathbb{Z}^2$.
- If $v_2 = (0,1)$, then $|(1,-1) + e_1 - e_2|_\infty \le 3 < L$, so $e_1 - e_2 = (-1, 1)$. The only solutions in $\mathcal{E}^2$ are $((-1,0), (0,-1))$ (excluded since $e_1 = -v_1$) and $((0,1), (1,0))$, giving the unique site $k = (1,1)$.
- If $v_2 = (-1,0)$, then $(2,0) + e_1 - e_2 \in L\mathbb{Z}^2$ has first coordinate in $[0, 4]$ and second coordinate in $[-2, 2]$. The value $(0,0)$ forces $e_1 = (-1,0) = -v_1$ (excluded). Since $L \ge 4$, the only other possible element of $L\mathbb{Z}^2$ is $(4,0)$ (when $L = 4$), which forces $e_1 = (1,0), e_2 = (-1,0)$ and gives the unique site $k = (2,0)$. $\square$

**Lemma 5 (Vacancy energy lower bound).** *Let $L \ge 4$ and $U > 0$. For every subset $S \subseteq \Lambda_L$,*
$$
E_0(\Lambda_L \setminus S) - E_0(\Lambda_L) \ge c_*(U)\bigl(4|S| - |E(S, S)|\bigr).
$$

*Proof.* We first prove that for any $R \subsetneq \Lambda_L$ and any $x \in \Lambda_L \setminus R$, setting $N_R(x) := \{j \in R : j \sim x\}$ and $d := |N_R(x)| \in \{0, 1, 2, 3, 4\}$,
$$
E_0(R) - E_0(R \cup \{x\}) \ge c_*(U)\, d.
$$
Let $|\phi\rangle \in \mathcal{F}(R \cup \{x\})$ be a normalized vector with $n_{x\uparrow}|\phi\rangle = n_{x\downarrow}|\phi\rangle = 0$ representing a ground state of $H_R$ in $\mathcal{H}_{R, Q=0}$, so $H_R |\phi\rangle = E_0(R)|\phi\rangle$ and $\sum_{j \in R}(n_j - 1)|\phi\rangle = 0$ (if $R = \emptyset$, $|\phi\rangle$ is the Fock vacuum and $E_0(\emptyset) = 0$). For $\sigma \in \{\uparrow, \downarrow\}$, set $|\phi_\sigma\rangle := c_{x\sigma}^\dagger |\phi\rangle \in \mathcal{H}_{R \cup \{x\}, Q=0}$; then $\|\phi_\sigma\| = 1$. If $d = 0$, then $H_{R \cup \{x\}} |\phi_\uparrow\rangle = E_0(R)|\phi_\uparrow\rangle$, so $E_0(R \cup \{x\}) \le E_0(R)$ and the claim holds.

Assume now $1 \le d \le 4$. Write $H_{R \cup \{x\}} = H_R + D_x - V_x$, where $D_x = \frac{U}{2}(n_x - 1)^2$ and
$$
V_x := \sum_{j \in N_R(x)} T_{xj} = \sum_{\tau \in \{\uparrow, \downarrow\}} \bigl(c_{x\tau}^\dagger b_\tau + b_\tau^\dagger c_{x\tau}\bigr),
\qquad
b_\tau := \sum_{j \in N_R(x)} t_{xj} c_{j\tau}.
$$
Let $\bar\sigma$ denote the spin opposite to $\sigma$. Since $c_{x\sigma}|\phi\rangle = c_{x\bar\sigma}|\phi\rangle = 0$ and $b_\tau$ anticommutes with $c_{x\sigma}^\dagger$, we have
$$
V_x |\phi_\sigma\rangle = -c_{x\bar\sigma}^\dagger c_{x\sigma}^\dagger b_{\bar\sigma}|\phi\rangle + b_\sigma^\dagger |\phi\rangle.
$$
The two terms lie in the $n_x = 2$ and $n_x = 0$ sectors, respectively, while $|\phi_\sigma\rangle$ lies in $n_x = 1$. Thus they are mutually orthogonal and orthogonal to $|\phi_\sigma\rangle$, $D_x |\phi_\sigma\rangle = 0$, $D_x V_x |\phi_\sigma\rangle = \frac{U}{2} V_x |\phi_\sigma\rangle$, and $\langle \phi_\sigma | V_x^3 | \phi_\sigma \rangle = 0$ (since $V_x$ changes $n_x$ by $\pm 1$, so $V_x^2 |\phi_\sigma\rangle$ has $n_x = 1$). Also
$$
\|V_x \phi_\sigma\|^2 = \|b_{\bar\sigma}\phi\|^2 + \|b_\sigma^\dagger \phi\|^2 = \langle \phi | (b_{\bar\sigma}^\dagger b_{\bar\sigma} + b_\sigma b_\sigma^\dagger) | \phi \rangle.
$$
Averaging over $\sigma \in \{\uparrow, \downarrow\}$ and using $\{b_\tau, b_\tau^\dagger\} = \sum_{j \in N_R(x)} |t_{xj}|^2 I = d I$ gives
$$
\frac{1}{2} \sum_\sigma \|V_x \phi_\sigma\|^2 = \frac{1}{2} \sum_\tau \langle \phi | \{b_\tau, b_\tau^\dagger\} | \phi \rangle = d.
$$

Next, since $H_R$ is even and supported on $R$, it commutes with $c_{x\uparrow}^\dagger, c_{x\downarrow}^\dagger$ and preserves $n_x$. Using $H_R|\phi\rangle = E_0(R)|\phi\rangle$ and the fact that $H_R - E_0(R)$ is Hermitian,
$$
\langle \phi_\sigma | V_x (H_R - E_0(R)) V_x | \phi_\sigma \rangle
= \langle b_{\bar\sigma}\phi | (H_R - E_0(R)) | b_{\bar\sigma}\phi \rangle + \langle b_\sigma^\dagger \phi | (H_R - E_0(R)) | b_\sigma^\dagger \phi \rangle
= \operatorname{Re} \langle \phi | \bigl(b_{\bar\sigma}^\dagger [H_R, b_{\bar\sigma}] + b_\sigma [H_R, b_\sigma^\dagger]\bigr) | \phi \rangle.
$$
Averaging over $\sigma$ yields
$$
\frac{1}{2} \sum_\sigma \langle \phi_\sigma | V_x (H_R - E_0(R)) V_x | \phi_\sigma \rangle
= \frac{1}{2} \sum_\tau \operatorname{Re} \langle \phi | \bigl(b_\tau^\dagger [D_R - T_R, b_\tau] + b_\tau [D_R - T_R, b_\tau^\dagger]\bigr) | \phi \rangle.
$$
We bound the $D_R$ and $-T_R$ contributions separately for each $\tau$:

1. *Onsite term $D_R$.* Since $(n_j - 1)^2 = n_{j\tau}(2n_{j\bar\tau} - 1) + (1 - n_{j\bar\tau})^2$, we have $[(n_j - 1)^2, c_{j\tau}] = (1 - 2n_{j\bar\tau}) c_{j\tau}$ and $[(n_j - 1)^2, c_{j\tau}^\dagger] = (2n_{j\bar\tau} - 1) c_{j\tau}^\dagger$. Decompose $b_\tau = b_+ + b_-$ with
   $$
   b_+ := \sum_{j \in N_R(x)} t_{xj}(1 - n_{j\bar\tau}) c_{j\tau}, \qquad
   b_- := \sum_{j \in N_R(x)} t_{xj} n_{j\bar\tau} c_{j\tau}.
   $$
   Then $[D_R, b_\tau] = \frac{U}{2}(b_+ - b_-)$ and $[D_R, b_\tau^\dagger] = \frac{U}{2}(b_-^\dagger - b_+^\dagger)$. Since $b_-^\dagger b_+ - b_+^\dagger b_-$ and $b_+ b_-^\dagger - b_- b_+^\dagger$ are anti-Hermitian, their expectation values are purely imaginary. Therefore
   $$
   \operatorname{Re}\langle \phi | \bigl(b_\tau^\dagger [D_R, b_\tau] + b_\tau [D_R, b_\tau^\dagger]\bigr) | \phi \rangle
   = \frac{U}{2} \langle \phi | (b_+^\dagger b_+ - b_-^\dagger b_- + b_- b_-^\dagger - b_+ b_+^\dagger) | \phi \rangle
   \le \frac{U}{2} \langle \phi | (\{b_+, b_+^\dagger\} + \{b_-, b_-^\dagger\}) | \phi \rangle,
   $$
   using $-b_-^\dagger b_- \le b_-^\dagger b_-$ and $-b_+ b_+^\dagger \le b_+ b_+^\dagger$. Because $n_{j\bar\tau}$ commutes with $c_{k\tau}$ and $c_{k\tau}^\dagger$ for all $j, k$, we have $\{b_+, b_+^\dagger\} = \sum_{j \in N_R(x)} |t_{xj}|^2 (1 - n_{j\bar\tau})$ and $\{b_-, b_-^\dagger\} = \sum_{j \in N_R(x)} |t_{xj}|^2 n_{j\bar\tau}$, whose sum is $d I$. Thus the $D_R$ contribution is at most $\frac{U}{2} d$.

2. *Hopping term $-T_R$.* Write $T_R = \sum_{j, k \in R} t_{jk} \sum_{\tau'} c_{j\tau'}^\dagger c_{k\tau'}$. Since $[-T_R, c_{j\tau}] = \sum_{k \in R} t_{jk} c_{k\tau}$, we have $[-T_R, b_\tau] = \tilde b_\tau := \sum_{k \in R} w_k c_{k\tau}$ with $w_k := \sum_{j \in N_R(x)} t_{xj} t_{jk}$, and $[-T_R, b_\tau^\dagger] = -([-T_R, b_\tau])^\dagger = -\tilde b_\tau^\dagger$. By Lemma 4, $\Lambda_L$ is triangle-free, so $t_{jk} = 0$ whenever $j, k \in N_R(x)$; hence $w_j = 0$ for all $j \in N_R(x)$, and $\{b_\tau, \tilde b_\tau^\dagger\} = \sum_{j \in N_R(x)} t_{xj} w_j^* I = 0$. Therefore
   $$
   b_\tau^\dagger [-T_R, b_\tau] + b_\tau [-T_R, b_\tau^\dagger] = b_\tau^\dagger \tilde b_\tau - b_\tau \tilde b_\tau^\dagger = b_\tau^\dagger \tilde b_\tau + \tilde b_\tau^\dagger b_\tau.
   $$
   If $\|w\|_2 := (\sum_{k \in R} |w_k|^2)^{1/2} = 0$, this vanishes. Otherwise $a_1 := b_\tau / \sqrt{d}$ and $a_2 := \tilde b_\tau / \|w\|_2$ satisfy $\{a_p, a_q^\dagger\} = \delta_{pq} I$ and $\{a_p, a_q\} = 0$. Setting $a_\pm = (a_1 \pm a_2)/\sqrt{2}$, we have $a_1^\dagger a_2 + a_2^\dagger a_1 = a_+^\dagger a_+ - a_-^\dagger a_- \le I$, so $b_\tau^\dagger \tilde b_\tau + \tilde b_\tau^\dagger b_\tau \le \sqrt{d}\,\|w\|_2 I$. Furthermore,
   $$
   \|w\|_2^2 \le \sum_{k \in R} \Bigl(\sum_{j \in N_R(x)} |t_{xj} t_{jk}|\Bigr)^2
   = \sum_{j, j' \in N_R(x)} |N_R(j) \cap N_R(j')|
   \le 3 d + d(d - 1) = d(d + 2) \le 6 d,
   $$
   since $|N_R(j)| \le 3$ (as $x \in N(j) \setminus R$) and $|N_R(j) \cap N_R(j')| \le 1$ for $j \ne j'$ by Lemma 4, and $d \le 4$. Thus $\sqrt{d}\,\|w\|_2 \le \sqrt{6}\, d$.

Now let $\alpha \in \mathbb{R}$ and put $|\psi_\sigma\rangle := (I + \alpha V_x)|\phi_\sigma\rangle \in \mathcal{H}_{R \cup \{x\}, Q=0}$. Using $(H_{R \cup \{x\}} - E_0(R))|\phi_\sigma\rangle = -V_x|\phi_\sigma\rangle$, we have
$$
\frac{1}{2} \sum_\sigma \|\psi_\sigma\|^2 = 1 + d \alpha^2, \qquad
\frac{1}{2} \sum_\sigma \langle \psi_\sigma | (H_{R \cup \{x\}} - E_0(R)) | \psi_\sigma \rangle
\le -2 d \alpha + d A \alpha^2,
$$
where $A := U + \sqrt{6}$ (combining $\frac{U}{2} d$ from $D_x$, $\frac{U}{2} d$ from $D_R$, and $\sqrt{6}\, d$ from $-T_R$). Since $\langle \psi_\sigma | H_{R \cup \{x\}} | \psi_\sigma \rangle \ge E_0(R \cup \{x\}) \|\psi_\sigma\|^2$ for each $\sigma$, averaging over $\sigma$ gives
$$
E_0(R \cup \{x\}) - E_0(R) \le \frac{-2 d \alpha + d A \alpha^2}{1 + d \alpha^2}.
$$
Choose $\alpha := \frac{2}{A + \sqrt{A^2 + 4d}} > 0$. Then $d \alpha^2 + A \alpha = \frac{4d + 2A(A + \sqrt{A^2+4d})}{(A + \sqrt{A^2+4d})^2} = 1$, so $-2 d \alpha + d A \alpha^2 = -d\alpha(2 - A\alpha) = -d\alpha(1 + d\alpha^2)$. Hence, since $d \le 4$,
$$
E_0(R) - E_0(R \cup \{x\}) \ge d \alpha = \frac{2d}{A + \sqrt{A^2 + 4d}} \ge \frac{2d}{A + \sqrt{A^2 + 16}} = c_*(U)\, d.
$$

Finally, list $S = \{x_1, \dots, x_m\}$ ($m = |S|$), set $R_0 = \Lambda_L \setminus S$ and $R_r = R_{r-1} \cup \{x_r\}$, and let $d_r = |N_{R_{r-1}}(x_r)|$. Telescoping gives $E_0(\Lambda_L \setminus S) - E_0(\Lambda_L) \ge c_*(U) \sum_{r=1}^m d_r$. Every edge between $S$ and $\Lambda_L \setminus S$ is counted once in $\sum_r d_r$, and every edge $\{x_p, x_q\} \in E(S, S)$ with $p < q$ is counted once (in $d_q$). Since $\Lambda_L$ is $4$-regular, $4|S| = |E(S, \Lambda_L \setminus S)| + 2|E(S, S)|$, so $\sum_{r=1}^m d_r = 4|S| - |E(S, S)|$. $\square$

---

## 4. Double-matching IMS localization

Let $g: \Lambda_L \times \Lambda_L \to [0, \infty)$ be any symmetric function satisfying $g(x, x) = 0$ and $g(x, y) > 0$ for all $x \ne y$. (In Section 6 we will take $g(x, y) = h_L(x - y)$.)

- For $c = (D_c, H_c) \in \mathcal{C}_0$, let $\mathcal{M}_0(c)$ be the set of all bijections $M: H_c \to D_c$, and set
  $$
  w(M) := \prod_{h \in H_c} g(M(h), h), \qquad Z_0(c) := \sum_{M \in \mathcal{M}_0(c)} w(M) > 0
  $$
  (with the empty product equal to $1$, so $Z_0(\emptyset, \emptyset) = 1$).
- For $a = (D_a, H_a) \in \mathcal{C}_1$, let $\mathcal{M}(a)$ be the set of all injections $M: H_a \to D_a$. Each $M \in \mathcal{M}(a)$ leaves a unique doublon $x_*(M) \in D_a \setminus M(H_a)$ unmatched. Set
  $$
  w(M) := \prod_{h \in H_a} g(M(h), h), \qquad Z(a) := \sum_{M \in \mathcal{M}(a)} w(M) > 0.
  $$
- An *alternating path* is a tuple $\pi = (z_0, z_1, \dots, z_{2k})$ ($k = k(\pi) \ge 0$) of $2k + 1$ pairwise distinct sites of $\Lambda_L$. We associate to $\pi$ the charge configuration $S(\pi) := (V_d(\pi), V_h(\pi)) \in \mathcal{C}_1$ where $V_d(\pi) = \{z_0, z_2, \dots, z_{2k}\}$ and $V_h(\pi) = \{z_1, z_3, \dots, z_{2k-1}\}$, the vertex set $V(\pi) := \{z_0, \dots, z_{2k}\}$ (so $|V(\pi)| = 2k + 1$), the reversed path $\bar\pi := (z_{2k}, z_{2k-1}, \dots, z_0)$ (note $S(\bar\pi) = S(\pi)$), and the weight
  $$
  w(\pi) := \prod_{r=1}^{2k} g(z_{r-1}, z_r) > 0
  $$
  (with $w((z_0)) = 1$). Note $w(\bar\pi) = w(\pi)$ by symmetry of $g$. Let $\Pi$ be the (finite) set of all alternating paths in $\Lambda_L$. For $a \in \mathcal{C}_1$, write $\pi \subseteq a$ to mean $S(\pi) \subseteq a$, and $a \setminus \pi := a \setminus S(\pi) \in \mathcal{C}_0$. For a subset $\Omega \subseteq \Lambda_L$, write $\pi \subseteq \Omega$ to mean $V(\pi) \subseteq \Omega$.

Given $a \in \mathcal{C}_1$ and $(M_1, M_2) \in \mathcal{M}(a) \times \mathcal{M}(a)$, construct $\pi(M_1, M_2)$ starting at $z_0 := x_*(M_1)$: given $z_{2s} \in D_a$, if $z_{2s} = x_*(M_2)$ stop with $k = s$; otherwise set $z_{2s+1} := M_2^{-1}(z_{2s}) \in H_a$ and $z_{2s+2} := M_1(z_{2s+1}) \in D_a$. No vertex can repeat: at a putative first repeat, $z_{2s+1} = z_{2r+1}$ ($r < s$) would give $z_{2s} = M_2(z_{2s+1}) = z_{2r}$, $z_{2s+2} = z_{2r+2}$ ($r < s$) would give $z_{2s+1} = M_1^{-1}(z_{2s+2}) = z_{2r+1}$, and $z_{2s+2} = z_0$ is impossible since $z_0 \notin M_1(H_a)$. Since $D_a$ is finite, the procedure terminates at $z_{2k} = x_*(M_2)$ and yields $\pi = \pi(M_1, M_2) \subseteq a$.

**Lemma 6 (Double-matching identities).** *For every $a \in \mathcal{C}_1$:*
1. *(Partition of unity.)*
   $$
   Z(a)^2 = \sum_{\pi \subseteq a} w(\pi) Z_0(a \setminus \pi)^2.
   $$
   *Define $f_\pi(a) := \sqrt{w(\pi)}\, Z_0(a \setminus \pi) / Z(a)$ if $\pi \subseteq a$, and $f_\pi(a) := 0$ otherwise; then $\sum_{\pi \in \Pi} f_\pi(a)^2 = 1$. For $a, b \in \mathcal{C}_1$, set $\omega(a, b) := 1 - \sum_{\pi \in \Pi} f_\pi(a) f_\pi(b) = \omega(b, a)$.*
2. *(Pair creation/annihilation.) If $b \in \mathcal{C}_1$, $i, j \notin \operatorname{supp}(b)$ are distinct, and $a = (D_b \cup \{i\}, H_b \cup \{j\})$, then*
   $$
   Z(a) Z(b)\, \omega(a, b) = \sum_{\pi \subseteq a} \sum_{s=1}^{k(\pi)} \mathbf{1}_{\{z_{2s} = i,\, z_{2s-1} = j\}} \frac{w(\pi)}{g(i, j)} Z_0(a \setminus \pi)^2.
   $$
3. *(Doublon hop.) If $i \in D_a$, $j \notin \operatorname{supp}(a)$, and $a' = ((D_a \setminus \{i\}) \cup \{j\}, H_a)$, then*
   $$
   Z(a) Z(a')\, \omega(a, a') = \sum_{\pi \subseteq a} \sum_{s=0}^{k(\pi)} \mathbf{1}_{\{z_{2s} = i\}} \, w(\pi) \, \rho_d(\pi, s, j) \, Z_0(a \setminus \pi)^2,
   $$
   *where $\rho_d(\pi, s, j) := g(j, z_{2s+1}) / g(z_{2s}, z_{2s+1})$ for $s < k(\pi)$ and $\rho_d(\pi, k(\pi), j) := 1$.*
4. *(Holon hop.) If $i \in H_a$, $j \notin \operatorname{supp}(a)$, and $a' = (D_a, (H_a \setminus \{i\}) \cup \{j\})$, then*
   $$
   Z(a) Z(a')\, \omega(a, a') = \sum_{\pi \subseteq a} \sum_{s=1}^{k(\pi)} \mathbf{1}_{\{z_{2s-1} = i\}} \, w(\pi) \, \frac{g(z_{2s-2}, j)}{g(z_{2s-2}, z_{2s-1})} \, Z_0(a \setminus \pi)^2.
   $$

*Proof.* For any fixed $\pi = (z_0, \dots, z_{2k}) \subseteq a$, a pair $(M_1, M_2) \in \mathcal{M}(a)^2$ satisfies $\pi(M_1, M_2) = \pi$ if and only if $M_1(z_{2s-1}) = z_{2s}$ and $M_2(z_{2s-1}) = z_{2s-2}$ for all $1 \le s \le k$, while the restrictions $M_1', M_2'$ of $M_1, M_2$ to $H_a \setminus V_h(\pi)$ belong to $\mathcal{M}_0(a \setminus \pi)$ (which automatically forces $x_*(M_1) = z_0$ and $x_*(M_2) = z_{2k}$). For such a pair, $w(M_1) w(M_2) = w(\pi) w(M_1') w(M_2')$. Summing over $\pi \subseteq a$ and $(M_1', M_2') \in \mathcal{M}_0(a \setminus \pi)^2$ proves (1).

For (2), extending $M \in \mathcal{M}(b)$ by $M(j) = i$ gives a bijection onto $\{M_1 \in \mathcal{M}(a) : M_1(j) = i\}$ multiplying weights by $g(i, j)$; the same holds between $\mathcal{M}_0(b \setminus \pi)$ and $\{M_1' \in \mathcal{M}_0(a \setminus \pi) : M_1'(j) = i\}$ for every $\pi \subseteq b$ (i.e., $\pi \subseteq a$ with $i, j \notin V(\pi)$). Hence
$$
g(i, j) Z(a) Z(b) = \sum_{\substack{M_1, M_2 \in \mathcal{M}(a) \\ M_1(j) = i}} w(M_1) w(M_2),
$$
while
$$
g(i, j) Z(a) Z(b) \sum_{\pi \in \Pi} f_\pi(a) f_\pi(b)
= \sum_{\pi \subseteq b} w(\pi) \bigl(g(i, j) Z_0(b \setminus \pi)\bigr) Z_0(a \setminus \pi)
= \sum_{\substack{M_1, M_2 \in \mathcal{M}(a) \\ M_1(j) = i,\; i, j \notin V(\pi(M_1, M_2))}} w(M_1) w(M_2).
$$
Subtracting leaves the pairs $(M_1, M_2)$ with $M_1(j) = i$ and $\{i, j\} \cap V(\pi(M_1, M_2)) \ne \emptyset$. When $M_1(j) = i$, we have $i \ne x_*(M_1) = z_0$, so $i \in V(\pi) \iff j \in V(\pi) \iff \exists! s \in \{1, \dots, k(\pi)\}$ with $z_{2s-1} = j$ and $z_{2s} = i$. Conversely, if $\pi$ has $z_{2s-1} = j$ and $z_{2s} = i$, every $(M_1, M_2)$ with $\pi(M_1, M_2) = \pi$ automatically satisfies $M_1(j) = i$, and summing $w(M_1) w(M_2)$ over them yields $w(\pi) Z_0(a \setminus \pi)^2$. Dividing by $g(i, j) > 0$ proves (2).

For (3), define the bijection $\tau: D_a \to D_{a'}$ sending $i \mapsto j$ and fixing $D_a \setminus \{i\}$. Then $M_2 \mapsto \tilde M_2 := \tau \circ M_2$ is a bijection $\mathcal{M}(a) \to \mathcal{M}(a')$, so $Z(a) Z(a') = \sum_{M_1, M_2 \in \mathcal{M}(a)} w(M_1) w(\tilde M_2)$. Similarly, for every $\pi \subseteq a$ with $i \notin V(\pi)$ (precisely the paths with both $\pi \subseteq a$ and $\pi \subseteq a'$), $\tau$ gives a bijection $\mathcal{M}_0(a \setminus \pi) \to \mathcal{M}_0(a' \setminus \pi)$, so summing $w(M_1) w(\tilde M_2)$ over $\pi(M_1, M_2) = \pi$ gives $w(\pi) Z_0(a \setminus \pi) Z_0(a' \setminus \pi)$. Subtracting leaves the pairs $(M_1, M_2) \in \mathcal{M}(a)^2$ with $i \in V_d(\pi(M_1, M_2))$. For a fixed $\pi = (z_0, \dots, z_{2k}) \subseteq a$ with $z_{2s} = i$ (unique $s$), and any $(M_1, M_2)$ with $\pi(M_1, M_2) = \pi$, we have $w(\tilde M_2) = \rho_d(\pi, s, j) w(M_2)$ (since $i = x_*(M_2)$ if $s = k$, and $M_2(z_{2s+1}) = i$ if $s < k$). Summing over $(M_1', M_2') \in \mathcal{M}_0(a \setminus \pi)^2$ gives $w(\pi) \rho_d(\pi, s, j) Z_0(a \setminus \pi)^2$, proving (3).

For (4), define the bijection $\sigma: H_a \to H_{a'}$ sending $i \mapsto j$ and fixing $H_a \setminus \{i\}$. Then $M_2 \mapsto \tilde M_2 := M_2 \circ \sigma^{-1}$ is a bijection $\mathcal{M}(a) \to \mathcal{M}(a')$. Repeating the argument of (3), subtracting $\sum_{\pi \subseteq a, i \notin V(\pi)} w(\pi) Z_0(a \setminus \pi) Z_0(a' \setminus \pi)$ from $Z(a) Z(a')$ leaves all $(M_1, M_2) \in \mathcal{M}(a)^2$ with $i \in V_h(\pi(M_1, M_2))$. For $\pi$ with $z_{2s-1} = i$, we have $M_2(i) = z_{2s-2}$, so $w(\tilde M_2) = \frac{g(z_{2s-2}, j)}{g(z_{2s-2}, i)} w(M_2)$. Summing over $(M_1', M_2') \in \mathcal{M}_0(a \setminus \pi)^2$ proves (4). $\square$

For each $\pi \in \Pi$, define the Hermitian operator $F_\pi := \sum_{a \in \mathcal{C}_1} f_\pi(a) P_a$ on $\mathcal{H}_{V+1}$. By Lemma 6(1), $\sum_{\pi \in \Pi} F_\pi^2 = I_{\mathcal{H}_{V+1}}$. Also $F_\pi$ commutes with $D$, and $F_\pi = P_\pi F_\pi$ where $P_\pi := (\prod_{x \in V_d(\pi)} P_x^d)(\prod_{y \in V_h(\pi)} P_y^h)$.

**Lemma 7 (IMS localization and background factorization).** *Let $\Psi \in \mathcal{H}_{V+1}$. For each $a \in \mathcal{C}_1$, set $\Phi_a := Z(a)^{-1} P_a \Psi$. For each $c \in \mathcal{C}_0$, put $\Lambda_c := \Lambda_L \setminus \operatorname{supp}(c)$, and for $\pi \subseteq \Lambda_c$ write $\xi^{(c)}_\pi := \Phi_{c \cup S(\pi)}$ (note that $\xi^{(c)}_\pi$ depends on $\pi$ only through $S(\pi)$, so $\xi^{(c)}_{\bar\pi} = \xi^{(c)}_\pi$). Then*
$$
\|\Psi\|^2 = \sum_{c \in \mathcal{C}_0} Z_0(c)^2 \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi^{(c)}_\pi\|^2,
$$
*and, setting $v(S) := E_0(\Lambda_L \setminus S) - E_0(\Lambda_L)$,*
$$
\langle \Psi | (H - E_0(\Lambda_L)) | \Psi \rangle \ge \sum_{c \in \mathcal{C}_0} Z_0(c)^2 \, \mathcal{Q}_c(\xi^{(c)}),
$$
*where*
$$
\mathcal{Q}_c(\xi) := \sum_{\pi \subseteq \Lambda_c} w(\pi) \Bigl(\frac{U}{2}|V(\pi)| + v(V(\pi))\Bigr) \|\xi_\pi\|^2
- \mathcal{T}_{0,d}^{(c)}(\xi) - \mathcal{T}_{0,h}^{(c)}(\xi) - \mathcal{T}_\pm^{(c)}(\xi),
$$
*with (writing $\pi = (z_0, \dots, z_{2k})$ and $\pi_{m \leftarrow j}$ for $\pi$ with $z_m$ replaced by $j$, and $\pi_{\setminus s}$ for $\pi$ with $z_{2s-1}, z_{2s}$ deleted):*
\begin{align*}
\mathcal{T}_{0,d}^{(c)}(\xi) &:= \sum_{\pi \subseteq \Lambda_c} \sum_{s=0}^{k(\pi)} \sum_{\substack{j \in \Lambda_c \setminus V(\pi) \\ j \sim z_{2s}}} w(\pi)\, \rho_d(\pi, s, j) \, \langle \xi_{\pi_{2s \leftarrow j}} | T_{j, z_{2s}} | \xi_\pi \rangle, \\
\mathcal{T}_{0,h}^{(c)}(\xi) &:= \sum_{\pi \subseteq \Lambda_c} \sum_{s=1}^{k(\pi)} \sum_{\substack{j \in \Lambda_c \setminus V(\pi) \\ j \sim z_{2s-1}}} w(\pi)\, \frac{g(z_{2s-2}, j)}{g(z_{2s-2}, z_{2s-1})} \, \langle \xi_{\pi_{2s-1 \leftarrow j}} | T_{j, z_{2s-1}} | \xi_\pi \rangle, \\
\mathcal{T}_\pm^{(c)}(\xi) &:= 2 \operatorname{Re} \sum_{\pi \subseteq \Lambda_c} \sum_{s=1}^{k(\pi)} \mathbf{1}_{\{z_{2s} \sim z_{2s-1}\}} \frac{w(\pi)}{g(z_{2s}, z_{2s-1})} \langle \xi_\pi | T_{z_{2s}, z_{2s-1}} | \xi_{\pi_{\setminus s}} \rangle.
\end{align*}

*Proof.* First, $\|\Psi\|^2 = \sum_{a \in \mathcal{C}_1} Z(a)^2 \|\Phi_a\|^2 = \sum_{a \in \mathcal{C}_1} \sum_{\pi \subseteq a} w(\pi) Z_0(a \setminus \pi)^2 \|\Phi_a\|^2$ by Lemma 6(1). The change of variables $(a, \pi) \leftrightarrow (c, \pi)$ with $c = a \setminus \pi \in \mathcal{C}_0$ and $\pi \subseteq \Lambda_c$ (so $a = c \cup S(\pi)$) is a bijection, giving the norm identity.

Second, for any $\pi \in \Pi$, $P_\pi$ fixes $n_x = 2$ on $V_d(\pi)$ and $n_y = 0$ on $V_h(\pi)$. Every $T_{ij}$ with $\{i, j\} \cap V(\pi) \ne \emptyset$ changes $n_i$ and $n_j$ by $\pm 1$, so $P_\pi T_{ij} P_\pi = 0$. Therefore
$$
P_\pi H P_\pi = P_\pi \Bigl(\frac{U}{2}|V(\pi)| + H_{\Lambda_L \setminus V(\pi)}\Bigr) P_\pi.
$$
On $P_\pi \mathcal{H}_{V+1}$, since $\sum_{x \in V(\pi)} (n_x - 1) = |V_d(\pi)| - |V_h(\pi)| = 1$, we have $\sum_{x \in \Lambda_L \setminus V(\pi)} (n_x - 1) = 0$. Writing $R = \Lambda_L \setminus V(\pi)$, the map $|\chi\rangle \mapsto (\prod_{x \in V_d(\pi)} c_{x\uparrow}^\dagger c_{x\downarrow}^\dagger)|\chi\rangle$ (for $|\chi\rangle$ with $n_x = 0$ on $V(\pi)$ and $Q_R = 0$) is a unitary from $\mathcal{H}_{R, Q=0}$ onto $P_\pi \mathcal{H}_{V+1}$ that commutes with $H_R$ (since $H_R$ is even and supported on $R$). Hence $P_\pi H_R P_\pi \ge E_0(R) P_\pi = (E_0(\Lambda_L) + v(V(\pi))) P_\pi$ on $\mathcal{H}_{V+1}$. Using $F_\pi = P_\pi F_\pi$ and $\sum_\pi F_\pi^2 = I_{\mathcal{H}_{V+1}}$,
$$
\sum_{\pi \in \Pi} \langle \Psi | F_\pi H F_\pi | \Psi \rangle
\ge E_0(\Lambda_L) \|\Psi\|^2 + \sum_{\pi \in \Pi} \Bigl(\frac{U}{2}|V(\pi)| + v(V(\pi))\Bigr) \|F_\pi \Psi\|^2.
$$
Since $\|F_\pi \Psi\|^2 = \sum_{a \supseteq \pi} w(\pi) Z_0(a \setminus \pi)^2 \|\Phi_a\|^2$, re-indexing by $c = a \setminus \pi$ gives the diagonal term of $\sum_c Z_0(c)^2 \mathcal{Q}_c(\xi^{(c)})$.

Third, because $F_\pi$ commutes with $D$ and $\sum_\pi F_\pi^2 = I_{\mathcal{H}_{V+1}}$,
$$
\langle \Psi | H | \Psi \rangle - \sum_{\pi \in \Pi} \langle \Psi | F_\pi H F_\pi | \Psi \rangle
= -\langle \Psi | T | \Psi \rangle + \sum_{\pi \in \Pi} \langle \Psi | F_\pi T F_\pi | \Psi \rangle
= -\sum_{a, b \in \mathcal{C}_1} Z(a) Z(b)\, \omega(a, b) \langle \Phi_a | T | \Phi_b \rangle.
$$
By Lemma 2, the nonzero terms partition into doublon hops, holon hops, pair creations, and pair annihilations (the latter two being complex conjugates of each other since $\omega(a, b) = \omega(b, a)$ and $T$ is Hermitian). Substituting Lemma 6(2)–(4) and re-indexing by $c = a \setminus \pi$ (noting that in each case $j \notin \operatorname{supp}(a) \iff j \in \Lambda_c \setminus V(\pi)$, and that $c \cup S(\pi_{m \leftarrow j}) = a'$ and $c \cup S(\pi_{\setminus s}) = b$) gives $-\sum_c Z_0(c)^2 (\mathcal{T}_{0,d}^{(c)} + \mathcal{T}_{0,h}^{(c)} + \mathcal{T}_\pm^{(c)})(\xi^{(c)})$. (Note that $\mathcal{T}_{0,d}^{(c)}(\xi)$ and $\mathcal{T}_{0,h}^{(c)}(\xi)$ are real: the involutions in Step 1 of Lemma 8 below pair each summand with its complex conjugate while keeping $c$ fixed.) $\square$

---

## 5. Reduction to a discrete Riccati inequality on $\Lambda_L$

Now suppose $h_L: \Lambda_L \to [0, \infty)$ is $D_4$-symmetric (invariant under coordinate sign flips and coordinate swap), with $h_L(0) = 0$ and $h_L(u) > 0$ for all $u \in \Lambda_L \setminus \{0\}$. Set $g(x, y) := h_L(x - y)$ and $h_{L,1} := h_L(v)$ (independent of $v \in \mathcal{E}$ by $D_4$ symmetry). Write $(K_L h_L)(u) := \sum_{v \in \mathcal{E}} h_L(u - v)$ and $K_L(u) := \mathbf{1}_{\{u \in \mathcal{E}\}}$.

Fix a constant $c_0 \in (0, 1)$ such that
$$
h_L(a - v) \ge c_0\, h_L(a) \qquad \text{for all } v \in \mathcal{E} \text{ and all } a \in \Lambda_L \setminus \{0, v\}. \tag{1}
$$
For $v \in \mathcal{E}$ and $a \in \Lambda_L \setminus \{0, v\}$, define
$$
s_L(a, v) := \bigl(1 + \mathbf{1}_{\{a - v \in \mathcal{E}\}}\bigr) \frac{h_L(a - v)}{h_L(a)} - c_0 \ge 0,
$$
and put
$$
f_{v, L}(a) := \frac{h_L(a)}{\sqrt{1 + 2 h_{L,1} s_L(a, v)}}, \qquad
t_{v, L}(a) := \frac{h_L(a)}{1 + h_{L,1}\bigl(s_L(a, v) + 1 - c_0\bigr)},
$$
extending both by $f_{v, L}(a) = t_{v, L}(a) := 0$ for $a \in \{0, v\}$. Note that $s_L(-a, -v) = s_L(a, v)$ because $h_L$ is even and $-\mathcal{E} = \mathcal{E}$. Define
$$
M_L(u) := \left\| \sum_{b \in \Lambda_L} \sum_{v \in \mathcal{E}} f_{v, L}(u - b + v) f_{v, L}(b)\, (2 P_{b, b-v}^{\mathrm{sing}}) \right\| \quad (u \in \Lambda_L \setminus \{0\}),
$$
$$
S_L := \left\| \sum_{a \in \Lambda_L} \sum_{v \in \mathcal{E}} t_{v, L}(a)\, (2 P_{-a+v, -a}^{\mathrm{sing}}) \right\|.
$$

**Lemma 8 (Riccati sufficient condition on $\Lambda_L$).** *Let $L \ge 4$, $U > 0$, and $c_0 \in [c_*(U), 1)$. Suppose $h_L$ as above satisfies (1) and, with $U_{\mathrm{tot}} := U + 8 c_*(U)$,*
$$
2(K_L h_L)(u) + K_L(u) + M_L(u) \le U_{\mathrm{tot}}\, h_L(u) \qquad \text{for all } u \in \Lambda_L \setminus \{0\}. \tag{2}
$$
*Then $\delta_+^{(L)}(U) \ge \frac{1}{2} U_{\mathrm{tot}} - 4 - S_L$.*

*Proof.* Fix any $\Psi \in \mathcal{H}_{V+1}$ and any $c \in \mathcal{C}_0$, and abbreviate $\xi = \xi^{(c)}$. By Lemma 7, it suffices to show $\mathcal{Q}_c(\xi) \ge (\frac{1}{2} U_{\mathrm{tot}} - 4 - S_L) \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2$.

*Step 1: Bounding $\mathcal{T}_{0,d}^{(c)}$ and $\mathcal{T}_{0,h}^{(c)}$.* For any $\pi = (z_0, \dots, z_{2k}) \subseteq \Lambda_c$, $0 \le s \le k$, and $j \in \Lambda_c \setminus V(\pi)$ with $j \sim z_{2s}$, let $\pi' = \pi_{2s \leftarrow j}$. By Lemma 2(1) and AM–GM, $|\langle \xi_{\pi'} | T_{j, z_{2s}} | \xi_\pi \rangle| \le \frac{1}{2}(\|\xi_\pi\|^2 + \|\xi_{\pi'}\|^2)$. Observe that the map $(\pi, s, j) \mapsto (\tilde\pi, \tilde s, \tilde j) := (\overline{\pi'}, k - s, z_{2s})$ is an involution on the index set of $\mathcal{T}_{0,d}^{(c)}$ that preserves the positive coefficient $w(\pi) \rho_d(\pi, s, j)$: writing $h_L(x - z_{-1}) := 1$ and $h_L(x - z_{2k+1}) := 1$, both coefficients equal $h_L(z_{2s} - z_{2s-1}) h_L(j - z_{2s+1}) \prod_{r \notin \{2s, 2s+1\}} h_L(z_r - z_{r-1})$ (using evenness of $h_L$). Since $\|\xi_{\tilde\pi}\|^2 = \|\xi_{\pi'}\|^2$, the $\frac{1}{2}\|\xi_{\pi'}\|^2$ sum equals the $\frac{1}{2}\|\xi_\pi\|^2$ sum, giving
$$
\bigl|\mathcal{T}_{0,d}^{(c)}(\xi)\bigr| \le \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \sum_{s=0}^{k(\pi)} \sum_{\substack{j \in \Lambda_c \setminus V(\pi) \\ j \sim z_{2s}}} \rho_d(\pi, s, j).
$$
By the exact same involution $(\pi, s, j) \mapsto (\overline{\pi_{2s-1 \leftarrow j}}, k + 1 - s, z_{2s-1})$ (both coefficients equal $h_L(z_{2s-2} - j) h_L(z_{2s-1} - z_{2s}) \prod_{r \notin \{2s-1, 2s\}} h_L(z_r - z_{r-1})$) and Lemma 2(2),
$$
\bigl|\mathcal{T}_{0,h}^{(c)}(\xi)\bigr| \le \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \sum_{s=1}^{k(\pi)} \sum_{\substack{j \in \Lambda_c \setminus V(\pi) \\ j \sim z_{2s-1}}} \frac{h_L(z_{2s-2} - j)}{h_L(z_{2s-2} - z_{2s-1})}.
$$
Enlarge the sum over $j \in \Lambda_c \setminus V(\pi)$ to $j \in \Lambda_L \setminus V(\pi)$ (all summands are nonnegative), and average the resulting coefficient of $w(\pi)\|\xi_\pi\|^2$ between $\pi$ and $\bar\pi$ (using $w(\bar\pi) = w(\pi)$ and $\xi_{\bar\pi} = \xi_\pi$). For $\pi = (z_0, \dots, z_{2k})$, $0 \le m \le 2k$, and $j \sim z_m$, define
$$
\alpha_-(m, j) := \begin{cases} 1, & m = 0, \\ \dfrac{h_L(j - z_{m-1})}{h_L(z_m - z_{m-1})}, & m \ge 1, \end{cases}
\qquad
\alpha_+(m, j) := \begin{cases} 1, & m = 2k, \\ \dfrac{h_L(j - z_{m+1})}{h_L(z_m - z_{m+1})}, & m \le 2k - 1. \end{cases}
$$
In $\pi$, each even $m = 2s$ contributes $\alpha_+(m, j)$ and each odd $m = 2s - 1$ contributes $\alpha_-(m, j)$. Under reversal $\pi \mapsto \bar\pi$, $z_m$ becomes $\bar z_{2k-m}$ (same parity), so $\alpha_+$ and $\alpha_-$ swap roles. Hence after averaging over $\pi$ and $\bar\pi$, every $m \in \{0, \dots, 2k\}$ contributes $\frac{1}{2}(\alpha_-(m, j) + \alpha_+(m, j))$ for each $j \in N(z_m) \setminus V(\pi)$. Writing $\sum_{j \in N(z_m) \setminus V(\pi)} = \sum_{j \in N(z_m)} - \sum_{n : z_n \sim z_m}$ and using $4$-regularity and evenness of $h_L$, we obtain
$$
\bigl|\mathcal{T}_{0,d}^{(c)}(\xi)\bigr| + \bigl|\mathcal{T}_{0,h}^{(c)}(\xi)\bigr|
\le \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \left[ 4 + \sum_{r=1}^{2k} \frac{(K_L h_L)(z_r - z_{r-1})}{h_L(z_r - z_{r-1})} - B(\pi) \right],
$$
where
$$
B(\pi) := \sum_{\substack{0 \le m < n \le 2k \\ z_m \sim z_n}} \frac{1}{2}\bigl(\alpha_-(m, z_n) + \alpha_+(m, z_n) + \alpha_-(n, z_m) + \alpha_+(n, z_m)\bigr).
$$

*Step 2: Blocked hops versus the vacancy edge penalty.* Since $c_*(U) \le c_0$, Lemma 5 yields
$$
v(V(\pi)) \ge c_*(U)\bigl(4(2k+1) - |E(V(\pi), V(\pi))|\bigr) \ge 4 c_*(U)(2k+1) - c_0 |E(V(\pi), V(\pi))|.
$$
Because $z_0, \dots, z_{2k}$ are distinct, the edges of $E(V(\pi), V(\pi))$ are in bijection with pairs $0 \le m < n \le 2k$ satisfying $z_m \sim z_n$. Let $\beta(m, n)$ be the summand of $B(\pi)$ for such a pair, and note that by (1) and $c_0 < 1$, we have $\alpha_-(m, j) \ge c_0$ whenever $m = 0$ or $j \ne z_{m-1}$, and $\alpha_+(m, j) \ge c_0$ whenever $m = 2k$ or $j \ne z_{m+1}$. For each $r \in \{1, \dots, 2k\}$ with $v_r := z_r - z_{r-1} \in \mathcal{E}$, set
$$
s_-(r) := \begin{cases} 1 - c_0, & r = 1, \\ s_L(z_{r-2} - z_{r-1}, v_r), & r \ge 2, \end{cases}
\qquad
s_+(r) := \begin{cases} 1 - c_0, & r = 2k, \\ s_L(z_r - z_{r+1}, v_r), & r \le 2k - 1. \end{cases}
$$
(Note that $z_{r-2} - z_{r-1} \notin \{0, v_r\}$ because $z_{r-2} \notin \{z_{r-1}, z_r\}$, and $z_r - z_{r+1} \notin \{0, v_r\}$ because $z_{r+1} \notin \{z_r, z_{r-1}\}$.) We claim that
$$
B(\pi) - c_0 |E(V(\pi), V(\pi))| \ge \frac{1}{2} \sum_{r=1}^{2k} \mathbf{1}_{\{v_r \in \mathcal{E}\}} \bigl(s_-(r) + s_+(r)\bigr). \tag{3}
$$
To verify (3), inspect $\beta(m, n) - c_0$ according to $n - m$:
- *$n - m = 1$:* write $m = r - 1, n = r$ (so $v_r \in \mathcal{E}$). Since $\alpha_+(r-1, z_r) = \alpha_-(r, z_{r-1}) = 0$ (as $h_L(0) = 0$),
  $$
  \beta(r-1, r) - c_0 = \frac{1}{2}\bigl(\alpha_-(r-1, z_r) - c_0\bigr) + \frac{1}{2}\bigl(\alpha_+(r, z_{r-1}) - c_0\bigr).
  $$
  For $r \ge 2$, $\alpha_-(r-1, z_r) = \frac{h_L(z_r - z_{r-2})}{h_L(z_{r-1} - z_{r-2})} = \frac{h_L(a - v_r)}{h_L(a)}$ with $a = z_{r-2} - z_{r-1}$ (using evenness of $h_L$); for $r = 1$, $\alpha_-(0, z_1) = 1$. For $r \le 2k-1$, $\alpha_+(r, z_{r-1}) = \frac{h_L(z_{r-1} - z_{r+1})}{h_L(z_r - z_{r+1})} = \frac{h_L(b - v_r)}{h_L(b)}$ with $b = z_r - z_{r+1}$; for $r = 2k$, $\alpha_+(2k, z_{2k-1}) = 1$.
- *$n - m = 2$:* write $m = q - 1, n = q + 1$ ($1 \le q \le 2k - 1$), so $z_{q-1} \sim z_{q+1}$. Since all vertices of $\pi$ are distinct, all four terms in $\beta(q-1, q+1)$ are at least $c_0$. Because $\Lambda_L$ is triangle-free (Lemma 4), $v_q = z_q - z_{q-1}$ and $v_{q+1} = z_{q+1} - z_q$ cannot both lie in $\mathcal{E}$.
  - If $v_{q+1} \in \mathcal{E}$ (so $v_q \notin \mathcal{E}$): the three terms other than $\alpha_+(q-1, z_{q+1})$ contribute at least $\frac{3}{2} c_0 > c_0$, leaving
    $$
    \beta(q-1, q+1) - c_0 \ge \frac{1}{2} \alpha_+(q-1, z_{q+1}) = \frac{1}{2} \frac{h_L(z_{q+1} - z_q)}{h_L(z_{q-1} - z_q)} = \frac{1}{2} \frac{h_L(a - v_{q+1})}{h_L(a)}
    $$
    for $a = z_{q-1} - z_q$, since both $v_{q+1}$ and $a - v_{q+1} = z_{q-1} - z_{q+1}$ lie in $\mathcal{E}$ and hence have $h_L$-value $h_{L,1}$. This supplies the $\mathbf{1}_{\{a - v_{q+1} \in \mathcal{E}\}}$ term of $\frac{1}{2} s_-(q+1)$.
  - If $v_q \in \mathcal{E}$ (so $v_{q+1} \notin \mathcal{E}$): symmetrically, keeping $\alpha_-(q+1, z_{q-1})$ and bounding the other three terms by $\frac{3}{2} c_0 > c_0$ gives
    $$
    \beta(q-1, q+1) - c_0 \ge \frac{1}{2} \frac{h_L(z_{q-1} - z_q)}{h_L(z_{q+1} - z_q)} = \frac{1}{2} \frac{h_L(b - v_q)}{h_L(b)}
    $$
    for $b = z_q - z_{q+1}$ (since $b - v_q = z_{q-1} - z_{q+1} \in \mathcal{E}$). This supplies the $\mathbf{1}_{\{b - v_q \in \mathcal{E}\}}$ term of $\frac{1}{2} s_+(q)$.
  - If neither $v_q$ nor $v_{q+1}$ lies in $\mathcal{E}$: $\beta(q-1, q+1) - c_0 \ge 2 c_0 - c_0 > 0$.
- *$n - m \ge 3$:* all four terms in $\beta(m, n)$ are at least $c_0$, so $\beta(m, n) - c_0 \ge c_0 > 0$.

Summing over all $0 \le m < n \le 2k$ with $z_m \sim z_n$ establishes (3). (Notice every $\mathbf{1}_{\{a - v_r \in \mathcal{E}\}}$ in $s_-(r)$ corresponds to $q = r - 1$ with $v_r \in \mathcal{E}$ and $z_{r-2} \sim z_r$, and every $\mathbf{1}_{\{b - v_r \in \mathcal{E}\}}$ in $s_+(r)$ corresponds to $q = r$ with $v_r \in \mathcal{E}$ and $z_{r-1} \sim z_{r+1}$; these are disjoint because $v_q$ and $v_{q+1}$ cannot both lie in $\mathcal{E}$ when $z_{q-1} \sim z_{q+1}$.)

*Step 3: Bounding $\mathcal{T}_\pm^{(c)}$.* For each $\pi = (z_0, \dots, z_{2k}) \subseteq \Lambda_c$ and each $s \in \{1, \dots, k\}$ with $v_{2s} = z_{2s} - z_{2s-1} \in \mathcal{E}$, set $\kappa(\pi, s) := 1 + h_{L,1}(s_-(2s) + s_+(2s)) \ge 1$. Write $i = z_{2s}$, $j = z_{2s-1}$, $a = c \cup S(\pi)$, and $b = c \cup S(\pi_{\setminus s})$. By Cauchy–Schwarz, AM–GM, and Lemma 2(3),
\begin{align*}
2 \operatorname{Re} \frac{w(\pi)}{h_{L,1}} \langle \xi_\pi | P_a T_{ij} P_b | \xi_{\pi_{\setminus s}} \rangle
&\le w(\pi) \frac{\kappa(\pi, s)}{h_{L,1}} \|\xi_\pi\|^2
+ \frac{w(\pi)}{h_{L,1} \kappa(\pi, s)} \|P_a T_{ij} P_b \xi_{\pi_{\setminus s}}\|^2 \\
&= w(\pi) \frac{\kappa(\pi, s)}{h_{L,1}} \|\xi_\pi\|^2
+ \frac{w(\pi)}{h_{L,1} \kappa(\pi, s)} \langle \xi_{\pi_{\setminus s}} | 2 P_{ij}^{\mathrm{sing}} | \xi_{\pi_{\setminus s}} \rangle.
\end{align*}
For the first (annihilation) sum, average over $\pi$ and $\bar\pi$. Under reversal $\pi \mapsto \bar\pi$, the even-indexed edge $(\bar z_{2s-1}, \bar z_{2s}) = (z_{2k+1-2s}, z_{2k-2s})$ is the odd-indexed edge $r = 2k + 1 - 2s$ of $\pi$ traversed backwards (displacement $-v_r$), and since $s_L(-u, -v) = s_L(u, v)$, we have $\kappa(\bar\pi, s) = 1 + h_{L,1}(s_+(r) + s_-(r))$. Therefore the annihilation sum equals
$$
\sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \cdot \frac{1}{2} \sum_{r=1}^{2k} \mathbf{1}_{\{v_r \in \mathcal{E}\}} \left(\frac{1}{h_{L,1}} + s_-(r) + s_+(r)\right).
$$
Notice that $\frac{1}{2} \sum_{r=1}^{2k} \mathbf{1}_{\{v_r \in \mathcal{E}\}} (s_-(r) + s_+(r))$ cancels the right-hand side of (3) identically, and $\mathbf{1}_{\{v_r \in \mathcal{E}\}} / h_{L,1} = K_L(v_r) / h_L(v_r)$.

For the second (creation) sum, re-index by $\pi' = \pi_{\setminus s} = (z'_0, \dots, z'_{2k'})$ ($k' = k - 1 \ge 0$), $s \in \{1, \dots, k' + 1\}$, and $(j, i) \in (\Lambda_c \setminus V(\pi'))^2$ with $v := i - j \in \mathcal{E}$ (inserting $j, i$ immediately after $z'_{2s-2}$ uniquely recovers $\pi$):
- For $1 \le s \le k'$: put $x = z'_{2s-2}$, $y = z'_{2s-1}$, $u = x - y \ne 0$, $a' = x - j$, and $b' = i - y$ (so $a' = u - b' + v$). Since $i, j \notin V(\pi') \supseteq \{x, y\}$, we have $a', b' \notin \{0, v\}$. Also $\frac{w(\pi)}{h_{L,1}} = w(\pi') \frac{h_L(a') h_L(b')}{h_L(u)}$ and $\kappa(\pi, s) = 1 + h_{L,1}(s_L(a', v) + s_L(b', v))$. Using the elementary inequality $(1 + p + q)^2 - (1 + 2p)(1 + 2q) = (p - q)^2 \ge 0$ for $p, q \ge 0$, we get
  $$
  \frac{h_L(a') h_L(b')}{\kappa(\pi, s)} \le \frac{h_L(a')}{\sqrt{1 + 2 h_{L,1} s_L(a', v)}} \frac{h_L(b')}{\sqrt{1 + 2 h_{L,1} s_L(b', v)}} = f_{v, L}(a') f_{v, L}(b').
  $$
  Because $2 P_{ij}^{\mathrm{sing}} \ge 0$ (Lemma 2) and $f_{v, L} \ge 0$, extending the sum from $i, j \in \Lambda_c \setminus V(\pi')$ to all $b' = i - y \in \Lambda_L$ and $v \in \mathcal{E}$ (and using translation invariance of the operator norm to shift $y$ to $0$) bounds the sum over $(j, i)$ by $w(\pi') \frac{M_L(u)}{h_L(u)} \|\xi_{\pi'}\|^2$.
- For $s = k' + 1$: put $x = z'_{2k'}$ and $a' = x - j$ (so $j = x - a'$, $i = x - a' + v$, and $a' \notin \{0, v\}$ since $i, j \ne x$). Then $\frac{w(\pi)}{h_{L,1} \kappa(\pi, k'+1)} = w(\pi') t_{v, L}(a')$. Extending the sum to all $a' \in \Lambda_L$ and $v \in \mathcal{E}$ and translating $x$ to $0$ bounds this sum by $w(\pi') S_L \|\xi_{\pi'}\|^2$.

Note that $M_L(-u) = M_L(u)$ (by the lattice inversion $b \mapsto -b, v \mapsto -v$ and $f_{-v, L}(-a) = f_{v, L}(a)$). Averaging the creation bound over $\pi'$ and $\bar\pi'$ (which sends the odd-indexed edges of $\bar\pi'$ to the even-indexed edges of $\pi'$) gives
$$
\sum_{\pi' \subseteq \Lambda_c} w(\pi') \|\xi_{\pi'}\|^2 \left[ S_L + \frac{1}{2} \sum_{r=1}^{2k'} \frac{M_L(z'_r - z'_{r-1})}{h_L(z'_r - z'_{r-1})} \right].
$$

*Step 4: Combining.* Note that $\frac{U}{2}(2k+1) + 4 c_*(U)(2k+1) = \frac{1}{2} U_{\mathrm{tot}} + \sum_{r=1}^{2k} \frac{1}{2} U_{\mathrm{tot}}$. Combining Steps 1–3 gives
$$
\mathcal{Q}_c(\xi) \ge \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \left[ \Bigl(\frac{U_{\mathrm{tot}}}{2} - 4 - S_L\Bigr) + \sum_{r=1}^{2k(\pi)} \frac{U_{\mathrm{tot}} h_L(v_r) - 2(K_L h_L)(v_r) - K_L(v_r) - M_L(v_r)}{2 h_L(v_r)} \right].
$$
By (2), every term in the sum over $r$ is nonnegative. Thus $\mathcal{Q}_c(\xi) \ge (\frac{1}{2} U_{\mathrm{tot}} - 4 - S_L) \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2$. Summing over $c \in \mathcal{C}_0$ with weights $Z_0(c)^2$ and applying Lemma 7 completes the proof. $\square$

---

## 6. Lifting from $\Lambda_L$ to $\mathbb{Z}^2$ and the explicit tail ansatz

We now construct $h_L$ for every $L \ge 4$ simultaneously by periodizing a single $D_4$-symmetric function $h \in \ell^1(\mathbb{Z}^2)$ of the form $h = h_0 + \varepsilon \psi$.

**Lemma 9 (Subadditivity of perspective functions).** *Let $A > 0$, $B > 0$, and $p > 0$. Define $\Phi: [0, \infty)^2 \to [0, \infty)$ by $\Phi(0, y) := 0$ and $\Phi(x, y) := x (A + B y / x)^{-p}$ for $x > 0$. Then for any finite or countably infinite nonnegative sequences $(x_n), (y_n)$ with $X = \sum_n x_n < \infty$ and $Y = \sum_n y_n < \infty$,*
$$
\Phi(X, Y) \le \sum_n \Phi(x_n, y_n).
$$

*Proof.* If $X = 0$, both sides are $0$. For a finite sum with $X > 0$, let $I = \{n : x_n > 0\}$ and $\lambda_n = x_n / X$, so $\sum_{n \in I} \lambda_n = 1$. The function $\varphi(s) := (A + B s)^{-p}$ on $[0, \infty)$ satisfies $\varphi'(s) = -p B (A + B s)^{-p-1} < 0$ and $\varphi''(s) = p(p+1) B^2 (A + B s)^{-p-2} > 0$, so it is decreasing and convex. Since $Y \ge \sum_{n \in I} y_n$, Jensen's inequality gives
$$
\Phi(X, Y) = X \varphi(Y / X) \le X \varphi\!\left(\sum_{n \in I} \lambda_n \frac{y_n}{x_n}\right) \le X \sum_{n \in I} \lambda_n \varphi(y_n / x_n) = \sum_n \Phi(x_n, y_n).
$$
For a countably infinite sum with $X > 0$, apply the finite inequality to the partial sums $X_N, Y_N$ (for $N$ large enough that $X_N > 0$) and let $N \to \infty$ using the continuity of $\Phi$ on $(0, \infty) \times [0, \infty)$ and nonnegativity of $\Phi(x_n, y_n)$. $\square$

**Lemma 10 (Properties of the polynomial tail).** *Fix an integer $R_0 \ge 1$ and define $\tilde\psi(u) := (1 + |u|_2^2 / R_0^2)^{-2}$ for $u \in \mathbb{R}^2$, where $|u|_2 = \sqrt{u_x^2 + u_y^2}$. For $\alpha \ge 0$, set $\mu(\alpha) := \frac{1}{2}(\alpha + \sqrt{\alpha^2 + 4}) \ge 1$, and for $a \in \mathbb{R}^2$ set $\Lambda(a) := \mu(|a|_2 / R_0)^4$. Put $\Lambda_1 := \mu(1/R_0)^4$, $\rho_\psi := \Lambda_1^{-1}$, and $B_1 := \pi R_0^2\, \mu\bigl(1/(\sqrt{2} R_0)\bigr)^4$. Then:*
1. *For all $u, a \in \mathbb{R}^2$, $\tilde\psi(u - a) \le \Lambda(a) \tilde\psi(u)$. In particular, for all $a \in \mathbb{Z}^2$ and $v \in \mathcal{E}$, $\tilde\psi(a - v) \ge \rho_\psi \tilde\psi(a)$.*
2. *$\sum_{u \in \mathbb{Z}^2} \tilde\psi(u) \le B_1$.*
3. *For all $u \in \mathbb{Z}^2$, $\sum_{a \in \mathbb{Z}^2} \tilde\psi(a) \tilde\psi(u - a) \le 32 B_1 \tilde\psi(u)$.*

*Proof.* (1) Set $x = |u - a|_2 / R_0 \ge 0$ and $\alpha = |a|_2 / R_0 \ge 0$, and write $\mu = \mu(\alpha)$. Since $\mu^2 - \alpha \mu - 1 = 0$, we have $\mu^2 - 1 = \alpha \mu$ and $\mu^2 - 1 - \alpha^2 = \alpha(\mu - \alpha) = \alpha \mu^{-1}$. Hence
$$
\mu^2(1 + x^2) - \bigl(1 + (x + \alpha)^2\bigr) = \alpha(\mu x^2 - 2x + \mu^{-1}) = \alpha\bigl(\mu^{1/2} x - \mu^{-1/2}\bigr)^2 \ge 0.
$$
By the triangle inequality $|u|_2 / R_0 \le x + \alpha$, so $(1 + |u|_2^2/R_0^2) / (1 + |u - a|_2^2/R_0^2) \le \mu^2$. Squaring gives $\tilde\psi(u - a) \le \mu^4 \tilde\psi(u) = \Lambda(a) \tilde\psi(u)$. Applying this to $u = a - v$ and shift $-v$ ($|v|_2 = 1$) gives $\tilde\psi(a) \le \Lambda_1 \tilde\psi(a - v)$, i.e., $\tilde\psi(a - v) \ge \rho_\psi \tilde\psi(a)$.

(2) For each $m \in \mathbb{Z}^2$ and each $y \in Q_m := m + [-\frac{1}{2}, \frac{1}{2}]^2$, we have $|y - m|_2 \le 1/\sqrt{2}$, so (1) gives $\tilde\psi(m) \le \mu(1/(\sqrt{2} R_0))^4 \tilde\psi(y)$. Integrating over $Q_m$ (area $1$) and summing over $m \in \mathbb{Z}^2$ yields
$$
\sum_{m \in \mathbb{Z}^2} \tilde\psi(m) \le \mu\!\left(\frac{1}{\sqrt{2} R_0}\right)^4 \int_{\mathbb{R}^2} \frac{dy}{(1 + |y|_2^2 / R_0^2)^2}
= \mu\!\left(\frac{1}{\sqrt{2} R_0}\right)^4 \cdot 2\pi \int_0^\infty \frac{r\, dr}{(1 + r^2/R_0^2)^2} = B_1,
$$
using the substitution $s = r^2 / R_0^2$ ($\int_0^\infty (1+s)^{-2}\, ds = 1$).

(3) For any $u, a \in \mathbb{Z}^2$, $|a|_2 + |u - a|_2 \ge |u|_2$, so either $|a|_2 \ge |u|_2/2$ or $|u - a|_2 \ge |u|_2/2$. Whenever $|z|_2 \ge |u|_2/2$, $1 + |z|_2^2/R_0^2 \ge 1 + |u|_2^2/(4 R_0^2) \ge \frac{1}{4}(1 + |u|_2^2/R_0^2)$, so $\tilde\psi(z) \le 16 \tilde\psi(u)$. Hence $\tilde\psi(a)\tilde\psi(u - a) \le 16 \tilde\psi(u)(\tilde\psi(a) + \tilde\psi(u - a))$. Summing over $a \in \mathbb{Z}^2$ and applying (2) gives (3). $\square$

Now fix $U_0 > 0$, integers $R \ge 4$ and $R_0 \ge 1$, a real $\varepsilon > 0$, and a $D_4$-symmetric function $h_0: \mathbb{Z}^2 \to [0, \infty)$ with $h_0(0) = 0$ and $h_0(u) = 0$ for all $|u|_\infty > R$. Define $\psi(u) := \tilde\psi(u)$ for $u \ne 0$ and $\psi(0) := 0$, and set
$$
h := h_0 + \varepsilon \psi \in \ell^1(\mathbb{Z}^2), \qquad h_1 := h(1, 0), \qquad c_0 := c_*(U_0), \qquad U_{\mathrm{tot}, 0} := U_0 + 8 c_0.
$$
Assume $c_0 < 1$ and $A_\phi := 1 - 2 h_1 c_0 > 0$, and put $A_\psi := 1 + h_1(1 - 2 c_0) = A_\phi + h_1 > 0$. For $m \in \{1, 2\}$, define the functions $\Phi_m, \Psi_m: [0, \infty)^2 \to [0, \infty)$ (vanishing at $x = 0$) by
$$
\Phi_m(x, y) := \frac{x}{\sqrt{A_\phi + 2 m h_1 y / x}}, \qquad
\Psi_m(x, y) := \frac{x}{A_\psi + m h_1 y / x} \qquad (x > 0).
$$
For $v \in \mathcal{E}$ and $a \in \mathbb{Z}^2$, set $m(a, v) := 2$ if $|a - v|_1 = 1$ and $m(a, v) := 1$ otherwise. Define $f_v(a) := \Phi_{m(a,v)}(h(a), h(a - v))$ and $f_v^{(0)}(a) := \Phi_{m(a,v)}(h_0(a), h_0(a - v))$ for $a \notin \{0, v\}$, and $0$ for $a \in \{0, v\}$; define $t_v(a)$ and $t_v^{(0)}(a)$ analogously using $\Psi_{m(a,v)}$. Note that $f_v^{(0)}$ and $t_v^{(0)}$ vanish for $|a|_\infty > R$.

Partition $\mathbb{Z}^2 \setminus \{0\}$ into four $\ell^1$-shells: $\Sigma_s := \{x \in \mathbb{Z}^2 : |x|_1 = s + 1\}$ for $s \in \{0, 1, 2\}$, and $\Sigma_3 := \{x \in \mathbb{Z}^2 : |x|_1 \ge 4\}$. For $r \ge 1$, put $f_{v, \ge r}^{(0)}(a) := \mathbf{1}_{\{|a|_1 \ge r\}} f_v^{(0)}(a)$. Define the $D_4$-symmetric function $M_0: \mathbb{Z}^2 \to [0, \infty)$ by
\begin{align*}
M_0(u) &:= \sum_{v \in \mathcal{E}} \sum_{b \in \mathbb{Z}^2} f_v^{(0)}(u - b + v) f_v^{(0)}(b)
+ \sum_{s \in \{0, 1\}} \sum_{r \in \{s+1, s+2\}} \sum_{b \in \Sigma_s} \max_{v \in \mathcal{E}} \Bigl[ f_v^{(0)}(b) f_{v, \ge r}^{(0)}(u - b + v) \Bigr] \\
&\quad + \sum_{(s, r) \in \{(2,3), (2,4), (3,4)\}} \sum_{b \in \Sigma_s} \Bigl(\max_{v \in \mathcal{E}} f_v^{(0)}(b)\Bigr) \Bigl(\max_{v \in \mathcal{E}} f_{v, \ge r}^{(0)}(u - b + v)\Bigr).
\end{align*}
Because $f_v^{(0)}(x) = 0$ for $|x|_\infty > R$, every nonzero term in $M_0(u)$ satisfies $|b|_\infty \le R$ and $|u - b + v|_\infty \le R$ for some $v \in \mathcal{E}$, hence $|u|_\infty \le 2R + 1$. Thus $M_0(u) = 0$ for all $|u|_\infty > 2R + 1$. Moreover, since $h_0$ is $D_4$-symmetric, $f_{\tau v}^{(0)}(\tau a) = f_v^{(0)}(a)$ for every $\tau \in D_4$, and since $\Sigma_s$ and $|\cdot|_1$ are $D_4$-invariant, $M_0(\tau u) = M_0(u)$.

Finally, define the tail constants
\begin{gather*}
\gamma_\psi := (A_\phi + 2 h_1 \rho_\psi)^{-1/2}, \qquad
\gamma'_\psi := (A_\psi + h_1 \rho_\psi)^{-1}, \\
S_{f_0, \Lambda} := \sum_{a \in \mathbb{Z}^2} \Bigl(\sum_{v \in \mathcal{E}} f_v^{(0)}(a) + \max_{v \in \mathcal{E}} f_v^{(0)}(a)\Bigr) \Lambda(a), \qquad
S_{t_0} := \sum_{a \in \mathbb{Z}^2} \Bigl(\sum_{v \in \mathcal{E}} t_v^{(0)}(a) + \max_{v \in \mathcal{E}} t_v^{(0)}(a)\Bigr), \\
C_{\mathrm{lin}} := 8 \Lambda_1 + 2 \gamma_\psi \Lambda_1 S_{f_0, \Lambda}, \qquad
C_{\mathrm{quad}} := 160 \gamma_\psi^2 \Lambda_1 B_1, \qquad
\eta := U_{\mathrm{tot}, 0} - C_{\mathrm{lin}} - \varepsilon C_{\mathrm{quad}}.
\end{gather*}

**Lemma 11 (Finite-box certification and periodization).** *Suppose that:*
- *(i) $0 < c_0 < 1$, $(U_0 + \sqrt{6})^2 > 8$, $h_1 > 0$, $A_\phi > 0$, and $\rho_\psi \ge c_0$;*
- *(ii) for all $a = (a_x, a_y) \in \mathbb{Z}^2$ with $0 \le a_y \le a_x \le R$, $a \ne (0,0)$, and all $v \in \mathcal{E}$ with $a \ne v$, we have $h(a - v) \ge c_0 h(a)$;*
- *(iii) $\eta > 0$;*
- *(iv) for all $u = (u_x, u_y) \in \mathbb{Z}^2$ with $0 \le u_y \le u_x \le 2R + 1$ and $u \ne (0,0)$,*
  $$
  2(K h_0)(u) + K(u) + M_0(u) \le U_{\mathrm{tot}, 0}\, h_0(u) + \eta \varepsilon \tilde\psi(u),
  $$
  *where $(K h_0)(u) = \sum_{v \in \mathcal{E}} h_0(u - v)$ and $K(u) = \mathbf{1}_{\{u \in \mathcal{E}\}}$.*

*Set $\Delta_0 := \frac{1}{2} U_{\mathrm{tot}, 0} - 4 - (S_{t_0} + 5 \varepsilon \gamma'_\psi B_1)$. Then for every integer $L \ge 4$ and every $U \ge U_0$,*
$$
\delta_+^{(L)}(U) \ge \Delta_0 + \frac{U - U_0}{2} - 4\bigl(c_*(U_0) - c_*(U)\bigr) \ge \Delta_0 + \left(\frac{1}{2} - \frac{4}{(U_0 + \sqrt{6})^2}\right)(U - U_0).
$$

*Proof.* *Step 1: Pointwise bounds on $\mathbb{Z}^2$.* First, $h(a - v) \ge c_0 h(a)$ holds for all $v \in \mathcal{E}$ and all $a \in \mathbb{Z}^2 \setminus \{0, v\}$: for $|a|_\infty \le R$ this follows from (ii) and $D_4$ symmetry of $h$; for $|a|_\infty \ge R + 1$, $h_0(a) = 0$ and $a - v \ne 0$, so $h(a - v) \ge \varepsilon \tilde\psi(a - v) \ge \rho_\psi \varepsilon \tilde\psi(a) = \rho_\psi h(a) \ge c_0 h(a)$ by Lemma 10(1) and (i).

Second, for every $v \in \mathcal{E}$ and $a \in \mathbb{Z}^2$,
$$
f_v(a) \le f_v^{(0)}(a) + \varepsilon \gamma_\psi \tilde\psi(a), \qquad
t_v(a) \le t_v^{(0)}(a) + \varepsilon \gamma'_\psi \tilde\psi(a). \tag{4}
$$
For $a \in \{0, v\}$ the left-hand sides vanish. For $a \notin \{0, v\}$, Lemma 9 (with $p = 1/2$ and $p = 1$) and positive homogeneity of degree $1$ give $f_v(a) \le f_v^{(0)}(a) + \varepsilon \Phi_{m(a,v)}(\psi(a), \psi(a-v))$, and since $\Phi_2 \le \Phi_1$ and $\psi(a-v)/\psi(a) = \tilde\psi(a-v)/\tilde\psi(a) \ge \rho_\psi$, we have $\Phi_{m(a,v)}(\psi(a), \psi(a-v)) \le \gamma_\psi \tilde\psi(a)$; the bound for $t_v$ is identical. In particular, $f_v, t_v \in \ell^1(\mathbb{Z}^2)$ by Lemma 10(2).

Third, fix any integer $L \ge 4$ and any $u \in \mathbb{Z}^2 \setminus \{0\}$, and write $[x] := x \bmod L \in \Lambda_L$. Consider
$$
\mathcal{N}_L(u) := \left\| \sum_{b \in \mathbb{Z}^2} \sum_{v \in \mathcal{E}} f_v(u - b + v) f_v(b)\, (2 P_{[b], [b-v]}^{\mathrm{sing}}) \right\|.
$$
Since $2 P_{[b], [b-v]}^{\mathrm{sing}} \ge 0$, substituting (4) gives a larger operator in Loewner order, hence a larger operator norm. Expanding the product into four nonnegative terms $(0,0), (0,\psi), (\psi, 0), (\psi, \psi)$ and applying the triangle inequality (all series converge absolutely in operator norm since $f_v^{(0)}, \tilde\psi \in \ell^1(\mathbb{Z}^2)$ and $\|2 P^{\mathrm{sing}}\| \le 2$):
- *Term $(0,0)$:* For each $(b, v)$ with $a := u - b + v$, if $f_v^{(0)}(a) f_v^{(0)}(b) > 0$ then $a, b \in \mathbb{Z}^2 \setminus \{0\}$ lie in unique shells $\Sigma_{s(a)}, \Sigma_{s(b)}$. Partition into $s(b) \le s(a)$ (i.e., $b \in \Sigma_s$, $|a|_1 \ge s + 1$, for $s \in \{0,1,2,3\}$) and $s(a) < s(b)$ (i.e., $a \in \Sigma_s$, $|b|_1 \ge s + 2$, for $s \in \{0,1,2\}$).
  - For $s(b) \le s(a)$: fix $b \in \Sigma_s$. Since $L \ge 4$, the four sites $\{[b - v] : v \in \mathcal{E}\}$ are pairwise distinct and distinct from $[b]$. Lemma 3 gives norm at most $\sum_v f_v^{(0)}(b) f_{v, \ge s+1}^{(0)}(u - b + v) + \max_v [f_v^{(0)}(b) f_{v, \ge s+1}^{(0)}(u - b + v)]$.
  - For $s(a) < s(b)$: change variables to $a = u - b + v$ (so $b = u - a + v$ and $b - v = u - a$). Fix $a \in \Sigma_s$; the four sites $\{[u - a + v] : v \in \mathcal{E}\}$ are pairwise distinct and distinct from $[u - a]$. Since $P_{[b], [b-v]}^{\mathrm{sing}} = P_{[u-a], [u-a+v]}^{\mathrm{sing}}$, Lemma 3 gives norm at most $\sum_v f_v^{(0)}(a) f_{v, \ge s+2}^{(0)}(u - a + v) + \max_v [f_v^{(0)}(a) f_{v, \ge s+2}^{(0)}(u - a + v)]$.

  Summing over all $s$, the `sum` parts recombine into $\sum_{v, b} f_v^{(0)}(u - b + v) f_v^{(0)}(b)$, and bounding $\max_v (p_v q_v) \le (\max_v p_v)(\max_v q_v)$ for $s \in \{2, 3\}$ shows that the $(0,0)$ term is at most $M_0(u)$.
- *Term $(0, \psi)$:* Change variables to $a = u - b + v$ (so $b = u - a + v$), fix $a \in \mathbb{Z}^2$, and apply Lemma 3 to the star centered at $[u - a]$:
  $$
  \varepsilon \gamma_\psi \sum_{a \in \mathbb{Z}^2} \left( \sum_{v \in \mathcal{E}} f_v^{(0)}(a) \tilde\psi(u - a + v) + \max_{v \in \mathcal{E}} f_v^{(0)}(a) \tilde\psi(u - a + v) \right)
  \le \varepsilon \gamma_\psi \Lambda_1 S_{f_0, \Lambda}\, \tilde\psi(u),
  $$
  using $\tilde\psi(u - a + v) \le \Lambda_1 \tilde\psi(u - a) \le \Lambda_1 \Lambda(a) \tilde\psi(u)$ from Lemma 10(1).
- *Term $(\psi, 0)$:* Fix $b \in \mathbb{Z}^2$ and apply Lemma 3 to the star centered at $[b]$; by the same estimate, this is also at most $\varepsilon \gamma_\psi \Lambda_1 S_{f_0, \Lambda}\, \tilde\psi(u)$.
- *Term $(\psi, \psi)$:* Fix $b \in \mathbb{Z}^2$ and apply Lemma 3 at $[b]$; since $\tilde\psi(u - b + v) \le \Lambda_1 \tilde\psi(u - b)$ for all $v \in \mathcal{E}$, the `sum + max` over the $4$ directions is at most $5 \Lambda_1 \tilde\psi(u - b)$. Summing over $b$ and applying Lemma 10(3) gives at most $5 \varepsilon^2 \gamma_\psi^2 \Lambda_1 \cdot 32 B_1 \tilde\psi(u) = \varepsilon^2 C_{\mathrm{quad}} \tilde\psi(u)$.

Also $2(K h)(u) = 2(K h_0)(u) + 2\varepsilon (K \psi)(u) \le 2(K h_0)(u) + 8 \varepsilon \Lambda_1 \tilde\psi(u)$ since $\psi \le \tilde\psi$. Hence for every $u \in \mathbb{Z}^2 \setminus \{0\}$,
$$
2(K h)(u) + K(u) + \mathcal{N}_L(u) \le 2(K h_0)(u) + K(u) + M_0(u) + \varepsilon (C_{\mathrm{lin}} + \varepsilon C_{\mathrm{quad}}) \tilde\psi(u).
$$
For $0 < |u|_\infty \le 2R + 1$, hypothesis (iv) and $D_4$ symmetry give $2(K h_0)(u) + K(u) + M_0(u) \le U_{\mathrm{tot}, 0} h_0(u) + \eta \varepsilon \tilde\psi(u)$. For $|u|_\infty > 2R + 1$, we have $h_0(u) = (K h_0)(u) = K(u) = M_0(u) = 0$ (since $R + 1 \le 2R + 1$), so the same inequality holds by (iii) ($\eta > 0$). Since $\eta + C_{\mathrm{lin}} + \varepsilon C_{\mathrm{quad}} = U_{\mathrm{tot}, 0}$ and $h(u) = h_0(u) + \varepsilon \tilde\psi(u)$, we conclude that
$$
2(K h)(u) + K(u) + \mathcal{N}_L(u) \le U_{\mathrm{tot}, 0}\, h(u) \qquad \text{for all } u \in \mathbb{Z}^2 \setminus \{0\}. \tag{5}
$$

*Step 2: Periodization to $\Lambda_L$.* Define $h_L: \Lambda_L \to [0, \infty)$ by $h_L(0) := 0$ and, for $u \in \Lambda_L \setminus \{0\}$ with any lift $\tilde u \in \mathbb{Z}^2 \setminus L\mathbb{Z}^2$,
$$
h_L(u) := \sum_{n \in \mathbb{Z}^2} h(\tilde u + n L) \in (0, \infty).
$$
Since $h$ is $D_4$-symmetric and $L\mathbb{Z}^2$ is $D_4$-invariant, $h_L$ is $D_4$-symmetric, and $h_{L,1} = h_L([1,0]) \ge h(1,0) = h_1$. For any $v \in \mathcal{E}$ and $a \in \Lambda_L \setminus \{0, [v]\}$ with lift $\tilde a$, every $n \in \mathbb{Z}^2$ satisfies $\tilde a + n L \notin \{0, v\}$, so $h(\tilde a + n L - v) \ge c_0 h(\tilde a + n L)$; summing over $n$ proves (1).

Next we show that for every $v \in \mathcal{E}$ and every $a \in \Lambda_L$ with lift $\tilde a \in \mathbb{Z}^2$,
$$
f_{v, L}(a) \le \sum_{n \in \mathbb{Z}^2} f_v(\tilde a + n L), \qquad
t_{v, L}(a) \le \sum_{n \in \mathbb{Z}^2} t_v(\tilde a + n L). \tag{6}
$$
If $a \in \{0, [v]\}$, the left-hand sides are $0$. Suppose $a \notin \{0, [v]\}$, and put $m_L := 2$ if $a - [v] \in [\mathcal{E}]$ and $m_L := 1$ otherwise. By (1), $s_L(a, v) = m_L h_L(a - [v])/h_L(a) - c_0 \ge 0$ and $1 - c_0 > 0$. Since $h_{L,1} \ge h_1$, replacing $h_{L,1}$ by $h_1$ only increases $f_{v, L}(a)$ and $t_{v, L}(a)$, giving $f_{v, L}(a) \le \Phi_{m_L}(h_L(a), h_L(a - [v]))$. By Lemma 9,
$$
f_{v, L}(a) \le \sum_{n \in \mathbb{Z}^2} \Phi_{m_L}\bigl(h(\tilde a + n L), h(\tilde a + n L - v)\bigr).
$$
For every $n \in \mathbb{Z}^2$, we have $m(\tilde a + n L, v) \le m_L$: if $m_L = 2$ this is trivial, while if $m_L = 1$ then $\tilde a + n L - v \notin \mathcal{E}$ (otherwise reducing modulo $L$ would give $a - [v] \in [\mathcal{E}]$). Since $\Phi_2 \le \Phi_1$, each summand is at most $f_v(\tilde a + n L)$. The proof for $t_{v, L}$ is identical (using $\Psi_2 \le \Psi_1$).

Now let $u \in \Lambda_L \setminus \{0\}$ with lift $\tilde u \in \mathbb{Z}^2 \setminus L\mathbb{Z}^2$, and let $F_L = \{0, \dots, L-1\}^2$. Using (6) and $2 P^{\mathrm{sing}} \ge 0$,
$$
M_L(u) \le \left\| \sum_{b \in F_L} \sum_{v \in \mathcal{E}} \sum_{n_1, n_2 \in \mathbb{Z}^2} f_v(\tilde u - b + v + n_1 L) f_v(b + n_2 L)\, (2 P_{[b], [b-v]}^{\mathrm{sing}}) \right\|.
$$
Setting $\tilde b = b + n_2 L$ (a bijection $F_L \times \mathbb{Z}^2 \to \mathbb{Z}^2$) and $q = n_1 + n_2 \in \mathbb{Z}^2$ (so $\tilde u - b + v + n_1 L = (\tilde u + q L) - \tilde b + v$ and $[\tilde b] = [b]$), absolute convergence in operator norm and the triangle inequality give $M_L(u) \le \sum_{q \in \mathbb{Z}^2} \mathcal{N}_L(\tilde u + q L)$. Also $(K_L h_L)(u) = \sum_{v \in \mathcal{E}} h_L(u - [v]) \le \sum_{q \in \mathbb{Z}^2} (K h)(\tilde u + q L)$ (since $h_L(0) = 0 \le \sum_{q \in \mathbb{Z}^2} h(q L)$) and $K_L(u) = \sum_{q \in \mathbb{Z}^2} K(\tilde u + q L)$ (since $L \ge 4$, at most one $q$ satisfies $\tilde u + q L \in \mathcal{E}$). Summing (5) over $\tilde u + q L$ ($q \in \mathbb{Z}^2$, all nonzero) gives
$$
2(K_L h_L)(u) + K_L(u) + M_L(u) \le U_{\mathrm{tot}, 0}\, h_L(u). \tag{7}
$$
Likewise, by (6), Lemma 3 (at $[-a']$ for each $a' \in \mathbb{Z}^2$), (4), and Lemma 10(2),
$$
S_L \le \left\| \sum_{a' \in \mathbb{Z}^2} \sum_{v \in \mathcal{E}} t_v(a')\, (2 P_{[-a'+v], [-a']}^{\mathrm{sing}}) \right\|
\le \sum_{a' \in \mathbb{Z}^2} \Bigl(\sum_{v \in \mathcal{E}} t_v(a') + \max_{v \in \mathcal{E}} t_v(a')\Bigr)
\le S_{t_0} + 5 \varepsilon \gamma'_\psi B_1. \tag{8}
$$

*Step 3: Monotonicity in $U \ge U_0$.* Writing $A(U) = U + \sqrt{6}$, differentiate $c_*(U) = \frac{1}{8}(\sqrt{A^2 + 16} - A)$:
$$
c_*'(U) = \frac{1}{8}\left(\frac{A}{\sqrt{A^2 + 16}} - 1\right) = -\frac{2}{\sqrt{A^2 + 16}\bigl(\sqrt{A^2 + 16} + A\bigr)}.
$$
Since $\sqrt{A^2 + 16} > A > 0$, we have $-\frac{1}{A(U)^2} < c_*'(U) < 0$. Hence for all $U \ge U_0$, $c_*(U) \le c_*(U_0) = c_0$, and
$$
\frac{d}{dU}\bigl(U + 8 c_*(U)\bigr) > 1 - \frac{8}{(U_0 + \sqrt{6})^2} > 0
$$
by (i). Therefore $U_{\mathrm{tot}}(U) := U + 8 c_*(U) \ge U_{\mathrm{tot}, 0}$, so (7) implies (2) for every $U \ge U_0$ (with the same $h_L$ and $c_0$). Applying Lemma 8 together with (8) yields
$$
\delta_+^{(L)}(U) \ge \frac{U_{\mathrm{tot}}(U)}{2} - 4 - S_L \ge \Delta_0 + \frac{U - U_0}{2} - 4\bigl(c_*(U_0) - c_*(U)\bigr).
$$
Integrating $\frac{d}{dU}(\frac{U}{2} + 4 c_*(U)) > \frac{1}{2} - \frac{4}{(U_0 + \sqrt{6})^2}$ from $U_0$ to $U$ gives the final inequality. $\square$

---

## 7. Certified computation and proof of Theorem 1

The file `certificate.json` stores the parameters
$$
U_0 = \frac{76}{5} = 15.2, \qquad R = 100, \qquad R_0 = 200, \qquad \varepsilon = 10^{-8}, \qquad \text{scale\_bits} = 64,
$$
and the nonnegative integers $H_0(x, y)$ for $0 \le y \le x \le 100$ (with $H_0(0,0) = 0$), defining the exact dyadic-rational $D_4$-symmetric function $h_0(x, y) := 2^{-64} H_0(\max(|x|, |y|), \min(|x|, |y|))$ for $|(x, y)|_\infty \le 100$ and $h_0(x, y) := 0$ otherwise. (How $H_0$ was found is irrelevant to the proof; it was obtained by floating-point fixed-point iteration on a $256 \times 256$ torus, truncated to $|u|_\infty \le 100$ and rounded to multiples of $2^{-64}$.)

The program `verify.py` checks hypotheses (i)–(iv) of Lemma 11 and the lower bounds $\Delta_0 \ge \frac{61}{100}$ and $\frac{1}{2} - \frac{4}{(U_0 + \sqrt{6})^2} \ge \frac{487}{1000}$ using exclusively exact integer arithmetic (Python `int` and `flint.fmpz_poly`) and certified 192-bit ball arithmetic (`flint.arb`, from `python-flint`), with no IEEE-754 floating-point arithmetic in any verification step:

1. All scalar quantities ($c_0$, $U_{\mathrm{tot}, 0}$, $\Lambda_1$, $\rho_\psi$, $B_1$, $h_1$, $A_\phi$, $A_\psi$, $\gamma_\psi$, $\gamma'_\psi$, $S_{f_0, \Lambda}$, $S_{t_0}$, $C_{\mathrm{lin}}$, $C_{\mathrm{quad}}$, $\eta$, $\Delta_0$) are enclosed in `arb` balls, and every inequality is tested with `arb`'s rigorous comparison operators (which return `True` only if the inequality holds for all points in the operand balls).
2. Hypothesis (ii) is checked directly on all $\frac{101 \cdot 102}{2} - 1 = 5150$ nonzero octant sites and all $v \in \mathcal{E}$ with $a \ne v$, giving $\min h(a - v)/h(a) > 0.1950 > 0.05595 > c_0$.
3. For each $a \in [-R, R]^2$ and $v \in \mathcal{E}$, `verify.py` computes an exact integer $F_v(a) \ge 0$ rigorously satisfying $F_v(a) \ge 2^{64} f_v^{(0)}(a)$ (with $F_v(0) = F_v(v) = 0$ and $D_4$-equivariance verified).
4. Replacing $f_v^{(0)}$ by $2^{-64} F_v$ produces an exact integer upper bound $2^{-128} M_0^{\mathrm{int}}(u) \ge M_0(u)$ on the octant $0 \le u_y \le u_x \le 201$. The two-dimensional convolutions ($F_v * F_v$ for $v \in \mathcal{E}$, and the three shell convolutions for $(s, r) \in \{(2,3), (2,4), (3,4)\}$) are evaluated with zero rounding error via Kronecker substitution into univariate integer polynomials (`flint.fmpz_poly`) with row stride $W_{y,1} + W_{y,2} - 1$ (so distinct rows cannot overlap). The inner-shell terms $s \in \{0, 1\}$ ($|\Sigma_0| = 4$, $|\Sigma_1| = 8$) are summed directly in exact integer arithmetic.
5. Hypothesis (iv) is verified in `arb` at all $\frac{202 \cdot 203}{2} - 1 = 20{,}502$ nonzero octant sites (covering all $403^2 - 1 = 162{,}408$ nonzero sites of $[-201, 201]^2$ by $D_4$ symmetry).

The recorded output in `check_output.txt` certifies:
- $c_0 = c_*(15.2) \in [0.0559494164194226 \pm 1.52 \times 10^{-17}]$, $U_{\mathrm{tot}, 0} \in [15.6475953313554 \pm 1.91 \times 10^{-14}]$;
- $C_{\mathrm{lin}} \in [14.8013248924358 \pm 1.68 \times 10^{-14}]$, $\varepsilon C_{\mathrm{quad}} \in [0.179531716661895 \pm 1.16 \times 10^{-16}]$, $\eta \in [0.666738722257703 \pm 2.13 \times 10^{-16}] > 0$;
- minimum slack in (iv) across all $20{,}502$ octant sites is $> 7.31 \times 10^{-10}$ (and at least $0.831\, \eta \varepsilon \tilde\psi(u)$ everywhere, attained at $u = (101, 0)$);
- $\Delta_0 \in [0.613077457156085 \pm 1.93 \times 10^{-16}] \ge \frac{61}{100}$;
- $\frac{1}{2} - \frac{4}{(15.2 + \sqrt{6})^2} \in [0.487159093523 \pm 3.44 \times 10^{-13}] \ge \frac{487}{1000}$.

By Lemma 11, $\delta_+^{(L)}(U) \ge \Delta(U)$ holds for all $L \ge 4$, all $U \ge 15.2$, and all complex hopping assignments with $|t_{ij}| = 1$. By Lemma 1, the same bound holds for $\delta_-^{(L)}(U)$. Restoring the energy unit $t > 0$ yields Theorem 1. $\square$

---

## 8. Relation to earlier work

- **Grover, arXiv:2612.19847 (2026)**, *"Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs"*, proves (Eq. (2) and Appendix A.1) that at $B = 0$ and $\mu = U/2$ on any finite graph, if $U/2 > (1 + \sqrt{2}) W$ where $W = \|K\|_{\mathrm{op}}$ ($K_{ij} = |t_{ij}|$), then $E_0(V + q) - E_0(V) \ge \Delta |q|$ with $\Delta = \sqrt{(U/2 - W)^2 - 2 W^2}$. On $\Lambda_L$ ($L \ge 3$) with $|t_{ij}| = t$, $W = 4t$, giving the threshold $U > 8(1 + \sqrt{2})\,t \approx 19.3137\,t$. Grover's proof expands the grand-canonical expectation $\langle |Q| \rangle_\mu$ in continuous-time doublon–holon curves, bounds each curve's weight via an adaptive trace Hölder inequality and Peierls' inequality $Z_{\Lambda \setminus S} \le Z_\Lambda$, bounds the projected hopping norms by $t$ (continuation) and $\sqrt{2}\,t$ (pair creation/annihilation), and relaxes self-avoidance to sum a $2 \times 2$ transfer matrix before taking $\beta \to \infty$.

- **What is new here.** Everything in Sections 2–7 is proved from scratch without using the continuous-time path integral or trace Hölder inequality (only the model convention of Eq. (1) of arXiv:2612.19847 and the elementary comparison of $H_{\Lambda \setminus S}$ with $H_\Lambda$ are shared). Specifically:
  1. *Double-matching IMS localization (Lemmas 6–7):* a purely zero-temperature operator partition of unity $F_\pi$ on $\mathcal{H}_{V+1}$ indexed by the unique alternating path $\pi$ of two independent weighted matchings of holons into doublons. The neutral background $c = a \setminus \pi$ factors out with weight $Z_0(c)^2$, and the localization error reduces to a discrete Riccati inequality for the pair kernel $h$. (If one drops the onsite exclusion $h(0) = 0$, the vertex exclusions $i, j \notin \{x, y\}$, singlet monogamy, blocked-hop savings, and the vacancy bound, the Fourier-space Riccati equation $U \hat h = 2 \epsilon \hat h + \epsilon + 2 \epsilon \hat h^2$ recovers Grover's exact formula $\Delta = \sqrt{(U/2 - W)^2 - 2 W^2}$ for $q = \pm 1$.)
  2. *Hard-core and short-range path exclusions (Lemma 8):* enforcing $h(0) = 0$, $i, j \notin \{x, y\}$, and transferring the blocked-hop savings of path-distance-$1$ and path-distance-$2$ adjacencies along $\pi$ into the Cauchy–Schwarz parameter $\kappa(\pi, s)$.
  3. *Weighted star monogamy of singlets (Lemma 3 and Lemma 11):* because the zero-temperature bound keeps the operator $2 P_{ij}^{\mathrm{sing}}$ inside the expectation value $\langle \xi_{\pi'} | \cdot | \xi_{\pi'} \rangle$ rather than taking the norm $\sqrt{2}$ edge by edge, summing over the four edges of a star replaces the factor $2$ per edge by $5/4$ (for uniform weights), via a two-sided four-shell decomposition.
  4. *Variational vacancy bound (Lemma 5):* a zero-temperature trial state $(I + \alpha V_x) c_{x\sigma}^\dagger |\phi\rangle$ averaged over $\sigma$ strictly improves $E_0(\Lambda_L \setminus S) \ge E_0(\Lambda_L)$ to $E_0(\Lambda_L \setminus S) - E_0(\Lambda_L) \ge c_*(U)(4|S| - |E(S, S)|)$, whose edge penalty is absorbed by blocked hops.
  5. *Certified $\mathbb{Z}^2$ supersolution and periodization (Lemmas 9–11):* a finite-box dyadic-rational core plus a polynomial tail $\varepsilon (1 + |u|_2^2/R_0^2)^{-2}$, verified in exact integer and `arb` ball arithmetic and periodized to all $L \ge 4$ via subadditivity of perspective functions.

  Note that Grover's theorem also covers $|q| \ge 2$, arbitrary graphs, nonzero Zeeman field, and finite-temperature bounds, whereas Theorem 1 addresses $q = \pm 1$ on $\Lambda_L$ ($L \ge 4$) at $B = 0$ and lowers the threshold from $19.3137\,t$ to $15.2\,t$ (and improves the gap bound at $U = 20\,t$ from $2\,t$ to at least $2.947\,t$).
