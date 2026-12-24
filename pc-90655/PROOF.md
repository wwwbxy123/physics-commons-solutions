# A volume-uniform charge gap for the half-filled square-lattice Hubbard model at $U \ge 12\,t$

## 1. Statement of the result

Let $L \ge 6$ be an even integer, and let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the periodic $L \times L$ square lattice with $V = L^2$ sites and nearest-neighbor edge set $E(\Lambda_L)$. Set $\mathcal{E} := \{(1,0), (-1,0), (0,1), (0,-1)\}$, so that $\{i, j\} \in E(\Lambda_L)$ (written $i \sim j$) if and only if $i - j \in \mathcal{E} \pmod L$. Because $L \ge 6$ is even, $\Lambda_L$ is a finite simple $4$-regular bipartite graph with well-defined sublattice parity $(-1)^{i_1 + i_2}$ for $i = (i_1, i_2) \in \Lambda_L$.

On the fermionic Fock space $\mathcal{F}(\Lambda_L)$ with canonical annihilation operators $c_{i\sigma}$ ($i \in \Lambda_L$, $\sigma \in \{\uparrow, \downarrow\}$), set $n_{i\sigma} := c_{i\sigma}^\dagger c_{i\sigma}$, $n_i := n_{i\uparrow} + n_{i\downarrow}$, and $Q := \sum_{i \in \Lambda_L} (n_i - 1)$. Fix $t > 0$ and $U > 0$, and consider the Hubbard Hamiltonian with uniform real nearest-neighbor hopping $t_{ij} = t$, zero Zeeman field ($B = 0$), and chemical potential $\mu = U/2$:
$$
H_U := -t \sum_{\{i,j\} \in E(\Lambda_L)} T_{ij} + \frac{U}{2} \sum_{i \in \Lambda_L} (n_i - 1)^2,
\qquad
T_{ij} := \sum_{\sigma \in \{\uparrow, \downarrow\}} \bigl(c_{i\sigma}^\dagger c_{j\sigma} + c_{j\sigma}^\dagger c_{i\sigma}\bigr).
$$
For each integer $0 \le N \le 2V$, let $E_0^{(L)}(N)$ denote the lowest eigenvalue of $H_U$ in the $N$-electron sector $\mathcal{H}_N := \{\Psi \in \mathcal{F}(\Lambda_L) : Q\Psi = (N - V)\Psi\}$. Define
$$
\delta_+^{(L)}(U) := E_0^{(L)}(V+1) - E_0^{(L)}(V), \qquad
\delta_-^{(L)}(U) := E_0^{(L)}(V-1) - E_0^{(L)}(V),
$$
and $\Delta_c^{(L)}(U) := \delta_+^{(L)}(U) + \delta_-^{(L)}(U)$. No assumption is made on a spin gap, ground-state uniqueness, or any spin background.

For $u > 0$, define
$$
A(u) := u + \frac{5}{u}, \qquad
c_*(u) := \frac{2}{A(u) + \sqrt{A(u)^2 + 16}} = \frac{\sqrt{A(u)^2 + 16} - A(u)}{8}.
$$

**Theorem 1.** *Set $L_0 := 10000$. For every even integer $L \ge L_0$, every $t > 0$, and every $U \ge 12\,t$,*
$$
\delta_+^{(L)}(U) = \delta_-^{(L)}(U) \ge \Delta(U),
$$
*where*
$$
\Delta(U) := 0.23\,t + \frac{U - 12\,t}{2} - 4\bigl(c_*(12) - c_*(U/t)\bigr)\,t
\ge 0.23\,t + 0.474\,(U - 12\,t).
$$
*In particular, at $U = 12\,t$ we have $\delta_+^{(L)}(12\,t) = \delta_-^{(L)}(12\,t) \ge 0.23\,t$ and $\Delta_c^{(L)}(12\,t) \ge 0.46\,t$ uniformly for all even $L \ge L_0$.*

**Status relative to PC-90655.** Theorem 1 satisfies the full success condition of PC-90655 (Milestone 1: $\delta_+^{(L)} \ge 0.1\,t$ and $\delta_-^{(L)} \ge 0.1\,t$ at $U = 12\,t$ for every even $L \ge L_0$ with an explicit $L_0$, for uniform real nearest-neighbor hopping $t_{ij} = t > 0$), giving $\delta_\pm^{(L)}(12\,t) \ge 0.23\,t$ and $\Delta_c^{(L)}(12\,t) \ge 0.46\,t$ for all even $L \ge 10000$ (and extending to all $U \ge 12\,t$). Milestones 2–4 ($\delta_\pm^{(L)} \ge 0.5\,t$ at $U = 12\,t$, and $\delta_\pm^{(L)} \ge 0.1\,t$ at $U = 10\,t$ and $U = 8\,t$) remain open, and even sizes $4 \le L < 10000$, odd $L$, complex hopping phases, $|q| \ge 2$, $B \ne 0$, and general finite simple $4$-regular graphs are outside Theorem 1.

Throughout Sections 2–8 we rescale energy by $t$ and set $t = 1$. We write $H_U = D - T$ with $D := \frac{U}{2}\sum_{i \in \Lambda_L} (n_i - 1)^2$ and $T := \sum_{\{i,j\} \in E(\Lambda_L)} T_{ij}$. For any subset $R \subseteq \Lambda_L$, let $H_R = D_R - T_R$ be the restriction of $H_U$ to sites in $R$ and edges with both endpoints in $R$, and let $E_0(R)$ be the lowest eigenvalue of $H_R$ on the half-filled sector $\mathcal{H}_{R, Q=0}$ of $\mathcal{F}(R)$ (with $E_0(\emptyset) := 0$), so $E_0(\Lambda_L) = E_0^{(L)}(V)$. For $x = (x_1, x_2) \in \mathbb{Z}^2$, write $|x|_1 := |x_1| + |x_2|$, $|x|_\infty := \max(|x_1|, |x_2|)$, and $|x|_2 := \sqrt{x_1^2 + x_2^2}$.

---

## 2. Particle–hole symmetry and local operator norms

**Lemma 1 (Bipartite particle–hole symmetry).** *For any finite subset $\Omega \subseteq \mathbb{Z}^2$ (or $\Omega = \Lambda_L$ with $L$ even) carrying a bipartite parity $\epsilon_i := (-1)^{i_1 + i_2} \in \{\pm 1\}$ such that $\epsilon_i \epsilon_j = -1$ whenever $i \sim j$, there exists a unitary operator $\mathcal{W}_\Omega$ on $\mathcal{F}(\Omega)$ satisfying*
$$
\mathcal{W}_\Omega c_{i\sigma} \mathcal{W}_\Omega^\dagger = \epsilon_i c_{i\sigma}^\dagger, \qquad
\mathcal{W}_\Omega (n_i - 1) \mathcal{W}_\Omega^\dagger = -(n_i - 1), \qquad
\mathcal{W}_\Omega T_{ij} \mathcal{W}_\Omega^\dagger = T_{ij} \quad (i \sim j).
$$
*In particular, on $\Lambda_L$ ($L$ even), $\mathcal{W}_{\Lambda_L}$ commutes with $H_U$, preserves $\mathcal{H}_V$, and maps $\mathcal{H}_{V-1}$ onto $\mathcal{H}_{V+1}$, so $\delta_-^{(L)}(U) = \delta_+^{(L)}(U)$.*

*Proof.* Enumerate the $2|\Omega|$ modes $(i, \sigma)$ as $1, \dots, 2|\Omega|$ and set $\mathcal{U} := \prod_{m=1}^{2|\Omega|} (c_m + c_m^\dagger)$. Each $\gamma_m = c_m + c_m^\dagger$ is Hermitian with $\gamma_m^2 = I$, satisfies $\gamma_m c_m \gamma_m = c_m^\dagger$, and anticommutes with $c_k$ for $k \ne m$. Since $2|\Omega| - 1$ is odd, $\mathcal{U} c_m \mathcal{U}^\dagger = -c_m^\dagger$. Define the unitary gauge operator $\mathcal{G} := \prod_{i \in \Omega : \epsilon_i = +1} (-1)^{n_i}$, which satisfies $\mathcal{G} c_{i\sigma}^\dagger \mathcal{G}^\dagger = -\epsilon_i c_{i\sigma}^\dagger$. Setting $\mathcal{W}_\Omega := \mathcal{G}\mathcal{U}$ gives $\mathcal{W}_\Omega c_{i\sigma} \mathcal{W}_\Omega^\dagger = \epsilon_i c_{i\sigma}^\dagger$ and $\mathcal{W}_\Omega c_{i\sigma}^\dagger \mathcal{W}_\Omega^\dagger = \epsilon_i c_{i\sigma}$. Thus $\mathcal{W}_\Omega n_{i\sigma} \mathcal{W}_\Omega^\dagger = c_{i\sigma} c_{i\sigma}^\dagger = 1 - n_{i\sigma}$, giving $\mathcal{W}_\Omega (n_i - 1) \mathcal{W}_\Omega^\dagger = -(n_i - 1)$. For $i \sim j$, since $\epsilon_i \epsilon_j = -1$ and $i \ne j$,
$$
\mathcal{W}_\Omega (c_{i\sigma}^\dagger c_{j\sigma} + c_{j\sigma}^\dagger c_{i\sigma}) \mathcal{W}_\Omega^\dagger
= -(c_{i\sigma} c_{j\sigma}^\dagger + c_{j\sigma} c_{i\sigma}^\dagger)
= c_{j\sigma}^\dagger c_{i\sigma} + c_{i\sigma}^\dagger c_{j\sigma},
$$
so $\mathcal{W}_\Omega T_{ij} \mathcal{W}_\Omega^\dagger = T_{ij}$. On $\Lambda_L$, $\mathcal{W}_{\Lambda_L} H_U \mathcal{W}_{\Lambda_L}^\dagger = H_U$ and $\mathcal{W}_{\Lambda_L} Q \mathcal{W}_{\Lambda_L}^\dagger = -Q$, whence $E_0^{(L)}(V-1) = E_0^{(L)}(V+1)$. $\square$

For each site $i$, define the mutually orthogonal onsite projectors
$$
P_i^d := n_{i\uparrow} n_{i\downarrow}, \qquad
P_i^h := (1 - n_{i\uparrow})(1 - n_{i\downarrow}), \qquad
P_i^{\mathrm{s}} := I - P_i^d - P_i^h = n_{i\uparrow}(1 - n_{i\downarrow}) + (1 - n_{i\uparrow}) n_{i\downarrow},
$$
and the onsite spin operators $S_i^x := \frac{1}{2}(c_{i\uparrow}^\dagger c_{i\downarrow} + c_{i\downarrow}^\dagger c_{i\uparrow})$, $S_i^y := \frac{1}{2i}(c_{i\uparrow}^\dagger c_{i\downarrow} - c_{i\downarrow}^\dagger c_{i\uparrow})$, $S_i^z := \frac{1}{2}(n_{i\uparrow} - n_{i\downarrow})$, with $S_i^+ = c_{i\uparrow}^\dagger c_{i\downarrow}$, $S_i^- = c_{i\downarrow}^\dagger c_{i\uparrow}$, and $\mathbf{S}_i = (S_i^x, S_i^y, S_i^z)$. Being even polynomials in the operators at site $i$, $\mathbf{S}_i$ commutes with $\mathbf{S}_j$ for $i \ne j$ and with $P_k^d, P_k^h, P_k^{\mathrm{s}}$ for all $k$. For $i \ne j$, define the singlet projector
$$
P_{ij}^{\mathrm{sing}} := \Bigl(\tfrac{1}{4} I - \mathbf{S}_i \cdot \mathbf{S}_j\Bigr) P_i^{\mathrm{s}} P_j^{\mathrm{s}} = P_{ji}^{\mathrm{sing}}.
$$
On any finite site set $\Omega$, a *charge configuration* is a pair $a = (D_a, H_a)$ of disjoint subsets of $\Omega$ (doublon and holon sites), with $\operatorname{supp}(a) := D_a \cup H_a$ and orthogonal projector
$$
P_a^\Omega := \Bigl(\prod_{i \in D_a} P_i^d\Bigr)\Bigl(\prod_{j \in H_a} P_j^h\Bigr)\Bigl(\prod_{k \in \Omega \setminus \operatorname{supp}(a)} P_k^{\mathrm{s}}\Bigr).
$$
When $\Omega = \Lambda_L$ we write $P_a := P_a^{\Lambda_L}$. Let $\mathcal{C}_q(\Omega)$ be the set of charge configurations on $\Omega$ with $|D_a| - |H_a| = q$, and abbreviate $\mathcal{C}_q := \mathcal{C}_q(\Lambda_L)$. Note that $\mathcal{W}_\Omega P_{(D_a, H_a)}^\Omega \mathcal{W}_\Omega^\dagger = P_{(H_a, D_a)}^\Omega$. For disjoint $a, b$ ($\operatorname{supp}(a) \cap \operatorname{supp}(b) = \emptyset$), put $a \cup b := (D_a \cup D_b, H_a \cup H_b)$; for $b \subseteq a$ ($D_b \subseteq D_a$, $H_b \subseteq H_a$), put $a \setminus b := (D_a \setminus D_b, H_a \setminus H_b)$.

**Lemma 2 (Projected hopping operators).** *Let $\Omega$ be a finite simple graph with hopping $T_\Omega = \sum_{\{i,j\} \in E(\Omega)} T_{ij}$, and let $a, b \in \mathcal{C}_q(\Omega)$. If $P_a^\Omega T_\Omega P_b^\Omega \ne 0$, then $a \ne b$ and there is a unique edge $\{i, j\} \in E(\Omega)$ on which $a$ and $b$ differ, so $P_a^\Omega T_\Omega P_b^\Omega = P_a^\Omega T_{ij} P_b^\Omega$, falling into one of four cases:*
1. *Doublon hop: $i \in D_b$, $j \notin \operatorname{supp}(b)$, $a = ((D_b \setminus \{i\}) \cup \{j\}, H_b)$. Then $\|P_a^\Omega T_{ij} P_b^\Omega\| \le 1$.*
2. *Holon hop: $i \in H_b$, $j \notin \operatorname{supp}(b)$, $a = (D_b, (H_b \setminus \{i\}) \cup \{j\})$. Then $\|P_a^\Omega T_{ij} P_b^\Omega\| \le 1$.*
3. *Pair creation: $i, j \notin \operatorname{supp}(b)$, $a = (D_b \cup \{i\}, H_b \cup \{j\})$. Then $(P_a^\Omega T_{ij} P_b^\Omega)^\dagger (P_a^\Omega T_{ij} P_b^\Omega) = 2 P_b^\Omega P_{ij}^{\mathrm{sing}} P_b^\Omega$, and $\|P_a^\Omega T_{ij} P_b^\Omega\| \le \sqrt{2}$.*
4. *Pair annihilation: the adjoint of case 3, with $a$ and $b$ exchanged.*

*Moreover, $0 \le P_{ij}^{\mathrm{sing}} \le I$ for all $i \ne j$.*

*Proof.* Each $c_{x\sigma}^\dagger c_{y\sigma}$ ($x \sim y$) shifts $(n_x, n_y) \mapsto (n_x + 1, n_y - 1)$ and fixes all other $n_k$, so it is nonzero only on $(n_x, n_y) \in \{0, 1\} \times \{1, 2\}$, giving the four cases; simplicity of $\Omega$ fixes $\{i, j\}$ uniquely. In case 1, $P_a^\Omega T_{ij} P_b^\Omega = P_a^\Omega (\sum_\sigma c_{j\sigma}^\dagger c_{i\sigma}) P_b^\Omega$; for $\sigma \ne \tau$, $c_{i\sigma}^\dagger c_{j\sigma} c_{j\tau}^\dagger c_{i\tau} P_i^d = 0$, while for $\sigma = \tau$ we get $n_{i\sigma}(1 - n_{j\sigma})$, so $(P_a^\Omega T_{ij} P_b^\Omega)^\dagger (P_a^\Omega T_{ij} P_b^\Omega) \le P_b^\Omega (2 - n_j) P_b^\Omega = P_b^\Omega$. In case 2, $P_a^\Omega T_{ij} P_b^\Omega = P_a^\Omega (\sum_\sigma c_{i\sigma}^\dagger c_{j\sigma}) P_b^\Omega$; cross-spin terms kill $P_i^h$, and same-spin terms sum to $(1 - n_{i\sigma}) n_{j\sigma}$, giving $P_b^\Omega n_j P_b^\Omega = P_b^\Omega$. In case 3, $X_{ij} := (\sum_\sigma c_{i\sigma}^\dagger c_{j\sigma}) P_i^{\mathrm{s}} P_j^{\mathrm{s}}$ maps the range of $P_b^\Omega$ into that of $P_a^\Omega$. On $P_i^{\mathrm{s}} P_j^{\mathrm{s}}$, the same-spin terms of $X_{ij}^\dagger X_{ij}$ sum to $(1 - n_{i\uparrow}) n_{j\uparrow} + (1 - n_{i\downarrow}) n_{j\downarrow} = n_{i\downarrow} n_{j\uparrow} + n_{i\uparrow} n_{j\downarrow} = \frac{1}{2} I - 2 S_i^z S_j^z$, and the cross-spin terms are $c_{j\uparrow}^\dagger c_{i\uparrow} c_{i\downarrow}^\dagger c_{j\downarrow} + \mathrm{h.c.} = -S_i^- S_j^+ - S_i^+ S_j^- = -2(S_i^x S_j^x + S_i^y S_j^y)$. Hence $X_{ij}^\dagger X_{ij} = 2 P_{ij}^{\mathrm{sing}} \ge 0$. Also on $P_i^{\mathrm{s}} P_j^{\mathrm{s}}$, $(\mathbf{S}_i + \mathbf{S}_j)^2 = \frac{3}{2} I + 2 \mathbf{S}_i \cdot \mathbf{S}_j \ge 0$, so $P_{ij}^{\mathrm{sing}} = (I - \frac{1}{2}(\mathbf{S}_i + \mathbf{S}_j)^2) P_i^{\mathrm{s}} P_j^{\mathrm{s}} \le I$, whence $\|P_a^\Omega T_{ij} P_b^\Omega\| \le \sqrt{2}$. $\square$

---

## 3. Variational one-site and dimer vacancy bounds

For $S \subseteq \Lambda_L$, let $E(S, S) := \{\{x, y\} \in E(\Lambda_L) : x, y \in S\}$ and let $\nu(S)$ be the maximum size of a matching (set of pairwise vertex-disjoint edges) in $E(S, S)$. For $R \subseteq \Lambda_L$ and $x \in \Lambda_L \setminus R$, write $N_R(x) := \{j \in R : j \sim x\}$ and define $w_{x, R}(k) := |\{j \in N_R(x) : k \sim j\}|$ for $k \in R$.

**Lemma 3 (Local geometry of $\Lambda_L$ for even $L \ge 6$).** *Let $L \ge 6$ be even and $R \subseteq \Lambda_L$.*
1. *For every $x \in \Lambda_L \setminus R$, $N_R(x)$ is an independent set, $w_{x, R}(k) = 0$ for all $k \in N_R(x)$, and with $d := |N_R(x)| \in \{0, 1, 2, 3, 4\}$,*
   $$
   \|w_{x, R}\|_2^2 := \sum_{k \in R} w_{x, R}(k)^2 \le W_d, \qquad (W_0, W_1, W_2, W_3, W_4) := (0, 3, 8, 13, 20).
   $$
   *In particular, $\|w_{x, R}\|_2^2 \le 5 d$ for all $0 \le d \le 4$.*
2. *For every adjacent pair $a \sim b$ in $\Lambda_L \setminus R$, the sets $N_a := N_R(a)$ and $N_b := N_R(b)$ are disjoint with $d_a := |N_a| \le 3$ and $d_b := |N_b| \le 3$, and $e_R := |E(N_a, N_b)|$ satisfies $0 \le e_R \le \min(2, d_a, d_b)$.*

*Proof.* Since $L$ is even, $\Lambda_L$ is bipartite, so $N_R(x)$ is independent (hence $w_{x, R} = 0$ on $N_R(x)$), and for $a \sim b$, $N_a$ and $N_b$ lie in opposite sublattices (hence are disjoint), with $d_a, d_b \le 3$ since $b \notin R$ and $a \notin R$.

For (1), take $x = (0, 0)$ by translation invariance. We have $\|w_{x, R}\|_2^2 = \sum_{j, j' \in N_R(x)} |N_R(j) \cap N_R(j')|$. For $j = j'$, $|N_R(j)| \le 3$ because $x \notin R$. For distinct $j, j' \in \mathcal{E}$, a common neighbor $k \in \Lambda_L \setminus \{x\}$ satisfies $j + e_1 \equiv j' + e_2 \pmod L$ with $e_1, e_2 \in \mathcal{E}$, $e_1 \ne -j$, $e_2 \ne -j'$. Since $|(j - j') + (e_1 - e_2)|_\infty \le 4 < 6 \le L$, equality holds in $\mathbb{Z}^2$: $j + e_1 = j' + e_2$. If $j' = -j$ (opposite pair), this forces $e_1 = -j$ (excluded), so $|N_R(j) \cap N_R(j')| = 0$. If $j \perp j'$ (orthogonal pair), the unique solution other than $(0,0)$ is $k = j + j'$, so $|N_R(j) \cap N_R(j')| \le 1$. Thus $\|w_{x, R}\|_2^2 \le 3d + 2 p$, where $p$ is the number of unordered orthogonal pairs in $N_R(x) \subseteq \mathcal{E}$. For $d = 0, 1, 2, 3, 4$, the maximum of $p$ is $0, 0, 1, 2, 4$ (as the orthogonality graph on $\mathcal{E}$ is a $4$-cycle), giving $3d + 2p \le 0, 3, 8, 13, 20$, each at most $5d$.

For (2), by translation and $D_4$ symmetry take $a = (0, 0)$ and $b = (1, 0)$, so $N_a \subseteq \{(0,1), (0,-1), (-1,0)\}$ and $N_b \subseteq \{(1,1), (1,-1), (2,0)\}$. For any $j \in N_a$ and $k \in N_b$, $|k - j|_\infty \le 3$, and $j \sim k$ requires $k - j - e \in L\mathbb{Z}^2$ for some $e \in \mathcal{E}$; since $|k - j - e|_\infty \le 4 < L$, this means $|k - j|_1 = 1$ in $\mathbb{Z}^2$. The only such pairs are $\{(0,1), (1,1)\}$ and $\{(0,-1), (1,-1)\}$, which form a matching of size $2$. Hence $e_R \le \min(2, d_a, d_b)$. $\square$

The following commutator inequality retains the negative onsite slack from $D_R$ to absorb both the hopping commutator and an arbitrary auxiliary fermion operator supported outside $N_R(x)$.

**Lemma 4 (Onsite-slack commutator bound).** *Let $L \ge 6$ be even, $U > 0$, $R \subseteq \Lambda_L$, and $x \in \Lambda_L \setminus R$. Set $N := N_R(x)$, $d := |N|$, and for $\tau \in \{\uparrow, \downarrow\}$ put $b_\tau := \sum_{j \in N} c_{j\tau}$ and $\tilde b_\tau := \sum_{k \in R} w_{x, R}(k) c_{k\tau}$. Let $q_\tau = \sum_{k \in R \setminus N} \gamma_k c_{k\tau}$ ($\gamma_k \in \mathbb{R}$) be any linear combination of annihilation operators on $R \setminus N$, and set $u_\tau := \tilde b_\tau + q_\tau$. Then for every normalized vector $|\phi\rangle \in \mathcal{F}(R)$ with $H_R |\phi\rangle = E_R |\phi\rangle$ and each $\tau \in \{\uparrow, \downarrow\}$,*
$$
\langle b_\tau \phi | (H_R - E_R) | b_\tau \phi \rangle
+ \langle b_\tau^\dagger \phi | (H_R - E_R) | b_\tau^\dagger \phi \rangle
+ \langle \phi | (b_\tau^\dagger q_\tau + q_\tau^\dagger b_\tau) | \phi \rangle
\le \frac{U}{2} d + \frac{1}{U} \sum_{k \in R \setminus N} \bigl(w_{x, R}(k) + \gamma_k\bigr)^2.
$$

*Proof.* Write $\bar\tau$ for the spin opposite to $\tau$. Since $H_R |\phi\rangle = E_R |\phi\rangle$ and $H_R - E_R$ is Hermitian, the first two terms equal $\operatorname{Re}\langle \phi | (b_\tau^\dagger [H_R, b_\tau] + b_\tau [H_R, b_\tau^\dagger]) | \phi \rangle$. Split $b_\tau = b_+ + b_-$ with
$$
b_+ := \sum_{j \in N} (1 - n_{j\bar\tau}) c_{j\tau}, \qquad
b_- := \sum_{j \in N} n_{j\bar\tau} c_{j\tau}.
$$
Since $(n_j - 1)^2 = n_{j\tau}(2 n_{j\bar\tau} - 1) + (1 - n_{j\bar\tau})^2$, we have $[D_R, b_\tau] = \frac{U}{2}(b_+ - b_-)$ and $[D_R, b_\tau^\dagger] = \frac{U}{2}(b_-^\dagger - b_+^\dagger)$. Because $b_-^\dagger b_+ - b_+^\dagger b_-$ and $b_+ b_-^\dagger - b_- b_+^\dagger$ are anti-Hermitian, and $\{b_+, b_+^\dagger\} + \{b_-, b_-^\dagger\} = \sum_{j \in N} ((1 - n_{j\bar\tau}) + n_{j\bar\tau}) = d I$,
\begin{align*}
\operatorname{Re}\langle \phi | (b_\tau^\dagger [D_R, b_\tau] + b_\tau [D_R, b_\tau^\dagger]) | \phi \rangle
&= \frac{U}{2} \langle \phi | (b_+^\dagger b_+ - b_-^\dagger b_- + b_- b_-^\dagger - b_+ b_+^\dagger) | \phi \rangle \\
&= \frac{U}{2} \langle \phi | (\{b_+, b_+^\dagger\} + \{b_-, b_-^\dagger\} - 2 b_-^\dagger b_- - 2 b_+ b_+^\dagger) | \phi \rangle \\
&= \frac{U}{2} d - U\bigl(\|b_- \phi\|^2 + \|b_+^\dagger \phi\|^2\bigr).
\end{align*}
For the hopping part, $[-T_R, c_{j\tau}] = \sum_{k \in R : k \sim j} c_{k\tau}$, so $[-T_R, b_\tau] = \tilde b_\tau$ and $[-T_R, b_\tau^\dagger] = -\tilde b_\tau^\dagger$. By Lemma 3(1), $w_{x, R}$ vanishes on $N$, so both $\tilde b_\tau$ and $u_\tau$ are supported on $R \setminus N$. Hence $\{b_\tau, \tilde b_\tau^\dagger\} = 0$ and $\{b_+, u_\tau^\dagger\} = \{b_+^\dagger, u_\tau\} = 0$ (since $n_{j\bar\tau}$ commutes with $u_\tau, u_\tau^\dagger$ and $c_{j\tau}$ anticommutes with $c_{k\tau}^\dagger$ for $j \in N$, $k \in R \setminus N$). Therefore
$$
b_\tau^\dagger [-T_R, b_\tau] + b_\tau [-T_R, b_\tau^\dagger] + b_\tau^\dagger q_\tau + q_\tau^\dagger b_\tau
= b_\tau^\dagger u_\tau + u_\tau^\dagger b_\tau
= (b_-^\dagger u_\tau + u_\tau^\dagger b_-) - (u_\tau b_+^\dagger + b_+ u_\tau^\dagger).
$$
Taking the expectation in $|\phi\rangle$ and applying Cauchy–Schwarz and AM–GM ($2 xy \le U x^2 + U^{-1} y^2$) gives
\begin{align*}
\langle \phi | (b_\tau^\dagger u_\tau + u_\tau^\dagger b_\tau) | \phi \rangle
&\le 2 \|b_- \phi\|\,\|u_\tau \phi\| + 2 \|b_+^\dagger \phi\|\,\|u_\tau^\dagger \phi\| \\
&\le U\bigl(\|b_- \phi\|^2 + \|b_+^\dagger \phi\|^2\bigr) + \frac{1}{U}\bigl(\|u_\tau \phi\|^2 + \|u_\tau^\dagger \phi\|^2\bigr).
\end{align*}
The $U(\|b_- \phi\|^2 + \|b_+^\dagger \phi\|^2)$ terms cancel, and $\|u_\tau \phi\|^2 + \|u_\tau^\dagger \phi\|^2 = \langle \phi | \{u_\tau, u_\tau^\dagger\} | \phi \rangle = \sum_{k \in R \setminus N} (w_{x, R}(k) + \gamma_k)^2$. $\square$

**Lemma 5 (One-site and dimer vacancy bounds).** *Let $L \ge 6$ be even and $U > 0$.*
1. *(One-site insertion.) For every $R \subsetneq \Lambda_L$ and $x \in \Lambda_L \setminus R$ with $d := |N_R(x)|$,*
   $$
   E_0(R) - E_0(R \cup \{x\}) \ge c_*(U)\, d.
   $$
2. *(Dimer insertion.) Let $v_{\mathrm{dim}} \ge 0$, $\theta, \varphi \in \mathbb{R}$, and $\alpha > 0$. Put $e_g := U \sin^2\theta - 2\sin(2\theta)$, $c_- := \cos(\theta - \varphi)$, $s_+ := \sin(\theta + \varphi)$, and $s_{2\varphi} := \sin(2\varphi)$. Suppose that for all integers $0 \le d_b \le d_a \le 3$ and $0 \le e_R \le \min(2, d_a, d_b)$, setting $d := d_a + d_b$ and $E := c_*(U)(d + 1) + v_{\mathrm{dim}}$, we have $e_g + E < 0$ when $d = 0$, and when $d \ge 1$,*
   $$
   (e_g + E) - 2\alpha d c_- + \alpha^2 \bigl((U + E - s_{2\varphi}) d + q_{\mathrm{cs}} - 2 s_{2\varphi} e_R\bigr) < 0,
   $$
   *where $q_{\mathrm{cs}} := (W_{d_a} + W_{d_b})/U$ if $d_b = 0$, and if $d_b \ge 1$,*
   $$
   c_X := \frac{2 s_+}{\alpha} + 1 - \Bigl(\frac{U}{2} + E\Bigr) s_{2\varphi}, \qquad
   c_a := \frac{2 c_X d_a}{d}, \qquad c_b := \frac{2 c_X d_b}{d},
   $$
   $$
   q_{\mathrm{cs}} := \frac{W_{d_a} + W_{d_b} + 4 c_X e_R + c_a^2 d_b + c_b^2 d_a}{U}.
   $$
   *Then for every $R \subseteq \Lambda_L$ and every adjacent pair $a \sim b$ in $\Lambda_L \setminus R$,*
   $$
   E_0(R) - E_0(R \cup \{a, b\}) \ge c_*(U)\bigl(|N_R(a)| + |N_R(b)| + 1\bigr) + v_{\mathrm{dim}}.
   $$
3. *(Subset vacancy bound and path matching.) Under the hypothesis of (2) (or trivially with $v_{\mathrm{dim}} = 0$), for every $S \subseteq \Lambda_L$,*
   $$
   E_0(\Lambda_L \setminus S) - E_0(\Lambda_L) \ge c_*(U)\bigl(4|S| - |E(S, S)|\bigr) + v_{\mathrm{dim}}\, \nu(S).
   $$
   *Moreover, for any tuple $\pi = (z_0, \dots, z_{2k})$ of $2k + 1$ pairwise distinct sites of $\Lambda_L$, defining $E_{\mathrm{path}}(\pi) := \{r \in \{1, \dots, 2k\} : z_{r-1} \sim z_r\}$ and*
   $$
   f_{\mathrm{match}}(\pi) := \sum_{r \in E_{\mathrm{path}}(\pi)} \begin{cases} 1, & r - 1 \notin E_{\mathrm{path}}(\pi) \text{ and } r + 1 \notin E_{\mathrm{path}}(\pi), \\ \tfrac{1}{2}, & \text{otherwise}, \end{cases}
   $$
   *we have $0 \le f_{\mathrm{match}}(\pi) \le \nu(V(\pi)) \le k$.*

*Proof.* (1) Let $|\phi\rangle \in \mathcal{F}(R \cup \{x\})$ be a normalized ground state of $H_R$ in $\mathcal{H}_{R, Q=0}$ with $n_{x\uparrow}|\phi\rangle = n_{x\downarrow}|\phi\rangle = 0$, and put $|\phi_\sigma\rangle := c_{x\sigma}^\dagger |\phi\rangle \in \mathcal{H}_{R \cup \{x\}, Q=0}$. If $d = 0$, $H_{R \cup \{x\}}|\phi_\uparrow\rangle = E_0(R)|\phi_\uparrow\rangle$, so $E_0(R \cup \{x\}) \le E_0(R)$. For $1 \le d \le 4$, write $H_{R \cup \{x\}} = H_R + D_x - V_x$ with $V_x = \sum_\tau (c_{x\tau}^\dagger b_\tau + b_\tau^\dagger c_{x\tau})$ and $b_\tau = \sum_{j \in N_R(x)} c_{j\tau}$. Then $V_x |\phi_\sigma\rangle = -c_{x\bar\sigma}^\dagger c_{x\sigma}^\dagger b_{\bar\sigma}|\phi\rangle + b_\sigma^\dagger |\phi\rangle$ has orthogonal components in $n_x = 2$ and $n_x = 0$, while $|\phi_\sigma\rangle$ has $n_x = 1$. Hence $D_x |\phi_\sigma\rangle = 0$, $D_x V_x |\phi_\sigma\rangle = \frac{U}{2} V_x |\phi_\sigma\rangle$, $\langle \phi_\sigma | V_x^3 | \phi_\sigma \rangle = 0$, and $\frac{1}{2}\sum_\sigma \|V_x \phi_\sigma\|^2 = \frac{1}{2}\sum_\tau \langle \phi | \{b_\tau, b_\tau^\dagger\} | \phi \rangle = d$. Applying Lemma 4 with $q_\tau = 0$ and Lemma 3(1) ($\|w_{x, R}\|_2^2 \le 5d$) yields
$$
\frac{1}{2}\sum_\sigma \langle \phi_\sigma | V_x (H_R - E_0(R)) V_x | \phi_\sigma \rangle
\le \frac{1}{2}\sum_\tau \Bigl(\frac{U}{2} d + \frac{5d}{U}\Bigr) = \Bigl(\frac{U}{2} + \frac{5}{U}\Bigr) d.
$$
For $|\psi_\sigma\rangle := (I + \beta V_x)|\phi_\sigma\rangle$ with $\beta := \frac{2}{A(U) + \sqrt{A(U)^2 + 4d}} > 0$ (so $d\beta^2 + A(U)\beta = 1$), averaging $\langle \psi_\sigma | (H_{R \cup \{x\}} - E_0(R)) | \psi_\sigma \rangle \ge (E_0(R \cup \{x\}) - E_0(R))\|\psi_\sigma\|^2$ over $\sigma$ gives
$$
E_0(R \cup \{x\}) - E_0(R) \le \frac{-2 d \beta + d A(U) \beta^2}{1 + d\beta^2} = -d\beta \le -c_*(U)\, d,
$$
since $d \le 4$.

(2) By swapping $a$ and $b$ if needed, assume $0 \le d_b \le d_a \le 3$, where $N_a = N_R(a)$, $N_b = N_R(b)$, $d_a = |N_a|$, $d_b = |N_b|$, $d = d_a + d_b$, and $e_R = |E(N_a, N_b)| \le \min(2, d_a, d_b)$ by Lemma 3(2). Let $|\phi\rangle \in \mathcal{F}(R \cup \{a, b\})$ be a normalized ground state of $H_R$ in $\mathcal{H}_{R, Q=0}$ with $n_a|\phi\rangle = n_b|\phi\rangle = 0$. Define the even two-site creation operators
$$
\mathcal{S}^\dagger := \frac{1}{\sqrt{2}}\bigl(c_{a\uparrow}^\dagger c_{b\downarrow}^\dagger - c_{a\downarrow}^\dagger c_{b\uparrow}^\dagger\bigr), \qquad
\mathcal{D}^\dagger := \frac{1}{\sqrt{2}}\bigl(c_{a\uparrow}^\dagger c_{a\downarrow}^\dagger + c_{b\uparrow}^\dagger c_{b\downarrow}^\dagger\bigr),
$$
and on the two-site Fock space $\mathcal{F}(\{a, b\})$ put $|s\rangle := \mathcal{S}^\dagger |0\rangle$, $|dh\rangle := \mathcal{D}^\dagger |0\rangle$, $|g\rangle := \cos\theta\,|s\rangle + \sin\theta\,|dh\rangle$, and $|\chi\rangle := \cos\varphi\,|s\rangle + \sin\varphi\,|dh\rangle$. Direct CAR evaluation in the orthonormal basis $\{|s\rangle, |dh\rangle\}$ (also checked exhaustively as $67$ exact-integer identities in `verify.py`) yields:
- $D_{ab}|s\rangle = 0$, $D_{ab}|dh\rangle = U|dh\rangle$, $(-T_{ab})|s\rangle = -2|dh\rangle$, $(-T_{ab})|dh\rangle = -2|s\rangle$, so $\langle g | H_{ab} | g \rangle = U\sin^2\theta - 2\sin(2\theta) = e_g$;
- for each $\tau \in \{\uparrow, \downarrow\}$ and $(p, q) \in \{(a, b), (b, a)\}$,
  $$
  \langle g | c_{p\tau}^\dagger c_{p\tau} | \chi \rangle = \langle g | c_{p\tau} c_{p\tau}^\dagger | \chi \rangle = \tfrac{1}{2}\cos(\theta - \varphi), \qquad
  \langle g | c_{p\tau}^\dagger c_{q\tau} | \chi \rangle = -\langle g | c_{p\tau} c_{q\tau}^\dagger | \chi \rangle = \tfrac{1}{2}\sin(\theta + \varphi);
  $$
- on the $n_a + n_b \in \{1, 3\}$ subspace, $(n_a - 1)^2 + (n_b - 1)^2 = 1$ identically (so $D_{ab} = \frac{U}{2}$), and
  $$
  \langle \chi | c_{p\tau}^\dagger (-T_{ab}) c_{p\tau} | \chi \rangle = \langle \chi | c_{p\tau} (-T_{ab}) c_{p\tau}^\dagger | \chi \rangle = -\tfrac{1}{2} s_{2\varphi}, \qquad
  \langle \chi | c_{p\tau}^\dagger (-T_{ab}) c_{q\tau} | \chi \rangle = -\langle \chi | c_{p\tau} (-T_{ab}) c_{q\tau}^\dagger | \chi \rangle = -\tfrac{1}{2};
  $$
- all corresponding matrix elements with $\tau \ne \tau'$ vanish by $S_{ab}^z$ conservation (and those pairing $c_{p\tau}$ with $c_{q\tau'}$ or $c_{p\tau}^\dagger$ with $c_{q\tau'}^\dagger$ vanish by $n_a + n_b$ conservation).

Put $|g, \phi\rangle := (\cos\theta\,\mathcal{S}^\dagger + \sin\theta\,\mathcal{D}^\dagger)|\phi\rangle$ and $|\chi, \phi\rangle := (\cos\varphi\,\mathcal{S}^\dagger + \sin\varphi\,\mathcal{D}^\dagger)|\phi\rangle$, both normalized in $\mathcal{H}_{R \cup \{a,b\}, Q=0}$. Because any even operator $O_{ab}$ on $\{a, b\}$ commutes with any even operator $O_R$ on $R$ and $\mathcal{S}^\dagger, \mathcal{D}^\dagger$ are even, $\langle g, \phi | O_{ab} O_R | \chi, \phi \rangle = \langle g | O_{ab} | \chi \rangle \langle \phi | O_R | \phi \rangle$ (and likewise with $\chi$ on both sides). Write $H_{R \cup \{a,b\}} = H_R + H_{ab} - V_{ab}$ with $V_{ab} := V_a + V_b$, $V_p := \sum_\tau (c_{p\tau}^\dagger b_{p\tau} + b_{p\tau}^\dagger c_{p\tau})$, and $b_{p\tau} := \sum_{j \in N_p} c_{j\tau}$. Consider the trial state $|\psi\rangle := |g, \phi\rangle + \alpha V_{ab} |\chi, \phi\rangle \in \mathcal{H}_{R \cup \{a,b\}, Q=0}$. Since $|g, \phi\rangle$ has $n_a + n_b = 2$ and $V_{ab}|\chi, \phi\rangle$ has $n_a + n_b \in \{1, 3\}$, they are orthogonal, so $\|\psi\|^2 \ge \|g, \phi\|^2 = 1 > 0$, and with $\widetilde H := H_{R \cup \{a,b\}} - E_0(R) + E$,
$$
\langle \psi | \widetilde H | \psi \rangle = (e_g + E) - 2\alpha \operatorname{Re}\langle g, \phi | V_{ab}^2 | \chi, \phi \rangle
+ \alpha^2 \langle \chi, \phi | V_{ab} (H_{ab} + E + H_R - E_0(R)) V_{ab} | \chi, \phi \rangle.
$$
If $d = 0$, then $V_{ab} = 0$ and $\langle \psi | \widetilde H | \psi \rangle = e_g + E < 0$. Assume $d \ge 1$, and set $X := \sum_\tau \langle \phi | (b_{a\tau}^\dagger b_{b\tau} + b_{b\tau}^\dagger b_{a\tau}) | \phi \rangle \in \mathbb{R}$ (note $X = 0$ when $d_b = 0$). For any even $O_{ab}$ preserving $n_a + n_b$ and $S_{ab}^z$ and any even $O_R$ on $R$, moving even pairs past single operators gives $(c_{p\tau}^\dagger b_{p\tau}) O_{ab} O_R (b_{q\tau}^\dagger c_{q\tau}) = (c_{p\tau}^\dagger O_{ab} c_{q\tau})(b_{p\tau} O_R b_{q\tau}^\dagger)$ and $(b_{p\tau}^\dagger c_{p\tau}) O_{ab} O_R (c_{q\tau}^\dagger b_{q\tau}) = (c_{p\tau} O_{ab} c_{q\tau}^\dagger)(b_{p\tau}^\dagger O_R b_{q\tau})$. Using $\{b_{p\tau}, b_{p\tau}^\dagger\} = d_p I$ and $b_{p\tau} b_{q\tau}^\dagger = -b_{q\tau}^\dagger b_{p\tau}$ for $p \ne q$ (as $N_a \cap N_b = \emptyset$):
- With $O_{ab} = I$, $O_R = I$: $\langle g, \phi | V_{ab}^2 | \chi, \phi \rangle = d c_- - s_+ X$.
- With $O_{ab} = H_{ab} + E$, $O_R = I$ (and $\theta$ replaced by $\varphi$ on the left):
  $$
  \langle \chi, \phi | V_{ab}(H_{ab} + E) V_{ab} | \chi, \phi \rangle = \Bigl(\frac{U}{2} + E - s_{2\varphi}\Bigr) d + \Bigl(1 - \Bigl(\frac{U}{2} + E\Bigr) s_{2\varphi}\Bigr) X.
  $$
- With $O_{ab} = I$, $O_R = H_R - E_0(R)$, cross terms $(p, q) \in \{(a, b), (b, a)\}$: using $H_R|\phi\rangle = E_0(R)|\phi\rangle$, we have $\langle \phi | (b_{a\tau}(H_R - E_0(R)) b_{b\tau}^\dagger - b_{b\tau}^\dagger (H_R - E_0(R)) b_{a\tau}) | \phi \rangle = \langle \phi | \{b_{a\tau}, [H_R, b_{b\tau}^\dagger]\} | \phi \rangle$. Since $[D_R, b_{b\tau}^\dagger]$ is supported on $N_b$ (disjoint from $N_a$), $\{b_{a\tau}, [D_R, b_{b\tau}^\dagger]\} = 0$; and $\{b_{a\tau}, [-T_R, b_{b\tau}^\dagger]\} = -\{b_{a\tau}, \tilde b_{b\tau}^\dagger\} = -e_R I$. The same holds with $a \leftrightarrow b$, so summing over both pairs and both spins and multiplying by $\frac{1}{2} s_{2\varphi}$ gives $-2 s_{2\varphi} e_R$.
- With $O_{ab} = I$, $O_R = H_R - E_0(R)$, diagonal terms $p \in \{a, b\}$, combined with $c_X X$: if $d_b = 0$, $X = 0$ and Lemma 4 ($q_\tau = 0$) with Lemma 3(1) gives at most $\frac{U}{2} d + (W_{d_a} + W_{d_b})/U$. If $d_b \ge 1$, note $c_a + c_b = 2 c_X$, so $c_X X = \frac{1}{2}\sum_\tau \langle \phi | [c_a(b_{a\tau}^\dagger b_{b\tau} + b_{b\tau}^\dagger b_{a\tau}) + c_b(b_{b\tau}^\dagger b_{a\tau} + b_{a\tau}^\dagger b_{b\tau})] | \phi \rangle$. Applying Lemma 4 to $x = a$ with $q_\tau = c_a b_{b\tau}$ (supported on $N_b \subseteq R \setminus N_a$) and to $x = b$ with $q_\tau = c_b b_{a\tau}$ (supported on $N_a \subseteq R \setminus N_b$), noting $\sum_{k \in N_b} w_{a, R}(k) = \sum_{j \in N_a} w_{b, R}(j) = e_R$, and averaging over $\tau \in \{\uparrow, \downarrow\}$ yields
  $$
  \sum_{p \in \{a, b\}} \langle \chi, \phi | V_p (H_R - E_0(R)) V_p | \chi, \phi \rangle + c_X X
  \le \frac{U}{2} d + \frac{\|w_{a, R}\|_2^2 + \|w_{b, R}\|_2^2 + 2(c_a + c_b) e_R + c_a^2 d_b + c_b^2 d_a}{U}
  \le \frac{U}{2} d + q_{\mathrm{cs}}.
  $$

Summing all contributions gives $\langle \psi | \widetilde H | \psi \rangle < 0$ by hypothesis. Since $\|\psi\|^2 > 0$, $E_0(R \cup \{a, b\}) \le E_0(R) - E$.

(3) Choose a maximum matching $M = \{\{a_1, b_1\}, \dots, \{a_\nu, b_\nu\}\} \subseteq E(S, S)$ with $\nu = \nu(S)$, and list the remaining vertices of $S$ as $x_1, \dots, x_r$ ($r = |S| - 2\nu$). Starting from $R^{(0)} = \Lambda_L \setminus S$, insert the pairs $\{a_1, b_1\}, \dots, \{a_\nu, b_\nu\}$ one at a time using (2), then insert $x_1, \dots, x_r$ one at a time using (1). At each step, the number of newly added edges of $\Lambda_L$ with both endpoints in the grown set is $|N_R(a_j)| + |N_R(b_j)| + 1$ (for a dimer) or $|N_R(x_j)|$ (for a single site). Telescoping counts every edge of $E(\Lambda_L)$ incident to $S$ once: $|E(S, \Lambda_L \setminus S)| + |E(S, S)| = 4|S| - |E(S, S)|$ by $4$-regularity, while collecting $\nu$ copies of $v_{\mathrm{dim}}$.

Finally, the subgraph $(V(\pi), \{\{z_{r-1}, z_r\} : r \in E_{\mathrm{path}}(\pi)\})$ is a disjoint union of isolated vertices and simple paths of edge-lengths $m_1, \dots, m_t \ge 1$ (since $z_0, \dots, z_{2k}$ are distinct). A path of $m = 1$ edge contributes $1 = \lceil 1/2 \rceil$ to $f_{\mathrm{match}}(\pi)$ and has a matching of size $1$; a path of $m \ge 2$ edges contributes $m/2 \le \lceil m/2 \rceil$ and has a matching of size $\lceil m/2 \rceil$ (taking every second edge). Summing over components gives $f_{\mathrm{match}}(\pi) \le \nu(V(\pi))$, and since $2\nu(V(\pi)) \le |V(\pi)| = 2k + 1$ with $\nu(V(\pi)) \in \mathbb{Z}$, we have $\nu(V(\pi)) \le k$. $\square$

---

## 4. Double-matching IMS localization and reversal symmetrization

Let $g: \Lambda_L \times \Lambda_L \to [0, \infty)$ be any symmetric function with $g(x, x) = 0$ and $g(x, y) > 0$ for all $x \ne y$. Introduce a formal endpoint symbol $* \notin \Lambda_L$ and extend $g$ by $g(*, x) = g(x, *) := 1$ for all $x \in \Lambda_L$ (and $g(*, *) := 1$).

- For $c = (D_c, H_c) \in \mathcal{C}_0$, let $\mathcal{M}_0(c)$ be the set of bijections $M: H_c \to D_c$; set $w(M) := \prod_{h \in H_c} g(M(h), h)$ and $Z_0(c) := \sum_{M \in \mathcal{M}_0(c)} w(M) > 0$ (empty product $1$).
- For $a = (D_a, H_a) \in \mathcal{C}_1$, let $\mathcal{M}(a)$ be the set of injections $M: H_a \to D_a$, each leaving a unique unmatched doublon $x_*(M) \in D_a \setminus M(H_a)$; set $w(M) := \prod_{h \in H_a} g(M(h), h)$ and $Z(a) := \sum_{M \in \mathcal{M}(a)} w(M) > 0$.
- An *alternating path* is a tuple $\pi = (z_0, z_1, \dots, z_{2k})$ ($k = k(\pi) \ge 0$) of $2k + 1$ pairwise distinct sites of $\Lambda_L$, with extended tuple $\hat\pi := (z_{-1}, z_0, \dots, z_{2k}, z_{2k+1})$ where $z_{-1} = z_{2k+1} := *$. Put $V_d(\pi) := \{z_0, z_2, \dots, z_{2k}\}$, $V_h(\pi) := \{z_1, z_3, \dots, z_{2k-1}\}$, $S(\pi) := (V_d(\pi), V_h(\pi)) \in \mathcal{C}_1$, $V(\pi) := \{z_0, \dots, z_{2k}\}$, $\bar\pi := (z_{2k}, \dots, z_0)$ (so $S(\bar\pi) = S(\pi)$), and $w(\pi) := \prod_{r=1}^{2k} g(z_{r-1}, z_r) = \prod_{r=0}^{2k+1} g(z_{r-1}, z_r) > 0$ (so $w(\bar\pi) = w(\pi)$). Let $\Pi$ be the set of all alternating paths in $\Lambda_L$. Write $\pi \subseteq a$ for $S(\pi) \subseteq a$, $a \setminus \pi := a \setminus S(\pi) \in \mathcal{C}_0$, and $\pi \subseteq \Omega$ for $V(\pi) \subseteq \Omega$.

Given $a \in \mathcal{C}_1$ and $(M_1, M_2) \in \mathcal{M}(a)^2$, define $\pi(M_1, M_2)$ by setting $z_0 := x_*(M_1)$ and, given $z_{2s} \in D_a$, stopping with $k = s$ if $z_{2s} = x_*(M_2)$, else setting $z_{2s+1} := M_2^{-1}(z_{2s})$ and $z_{2s+2} := M_1(z_{2s+1})$. Injectivity of $M_1, M_2$ and $z_0 \notin M_1(H_a)$ prevent any repeated vertex, so finiteness of $D_a$ ensures termination at $z_{2k} = x_*(M_2)$ with $\pi(M_1, M_2) \subseteq a$.

**Lemma 6 (Double-matching identities).** *For every $a \in \mathcal{C}_1$:*
1. *$Z(a)^2 = \sum_{\pi \subseteq a} w(\pi) Z_0(a \setminus \pi)^2$. Set $f_\pi(a) := \sqrt{w(\pi)}\, Z_0(a \setminus \pi) / Z(a)$ if $\pi \subseteq a$ and $0$ otherwise, so $\sum_{\pi \in \Pi} f_\pi(a)^2 = 1$, and put $\omega(a, b) := 1 - \sum_{\pi \in \Pi} f_\pi(a) f_\pi(b) = \omega(b, a)$.*
2. *If $b \in \mathcal{C}_1$, $i, j \notin \operatorname{supp}(b)$ are distinct, and $a = (D_b \cup \{i\}, H_b \cup \{j\})$, then*
   $$
   Z(a) Z(b)\, \omega(a, b) = \frac{1}{2} \sum_{\pi \subseteq a} \sum_{r=1}^{2k(\pi)} \mathbf{1}_{\{\{z_{r-1}, z_r\} = \{i, j\}\}} \frac{w(\pi)}{g(i, j)} Z_0(a \setminus \pi)^2.
   $$
3. *If $u \in \operatorname{supp}(a)$, $j \notin \operatorname{supp}(a)$, and $a'$ is obtained from $a$ by replacing $u$ with $j$ (in $D_a$ if $u \in D_a$, in $H_a$ if $u \in H_a$), then*
   $$
   Z(a) Z(a')\, \omega(a, a') = \sum_{\pi \subseteq a} \sum_{m=0}^{2k(\pi)} \mathbf{1}_{\{z_m = u\}} \, \kappa(\pi, m, j) \, Z_0(a \setminus \pi)^2,
   $$
   *where, writing $w_{\setminus m}(\pi) := w(\pi) / \bigl(g(z_{m-1}, z_m) g(z_m, z_{m+1})\bigr)$,*
   $$
   \kappa(\pi, m, j) := \frac{1}{2} w_{\setminus m}(\pi) \bigl(g(z_{m-1}, z_m) g(j, z_{m+1}) + g(z_{m-1}, j) g(z_m, z_{m+1})\bigr).
   $$

*Proof.* For fixed $\pi = (z_0, \dots, z_{2k}) \subseteq a$, we have $\pi(M_1, M_2) = \pi$ iff $M_1(z_{2s-1}) = z_{2s}$ and $M_2(z_{2s-1}) = z_{2s-2}$ for all $1 \le s \le k$ and the restrictions $M_1', M_2'$ to $H_a \setminus V_h(\pi)$ lie in $\mathcal{M}_0(a \setminus \pi)$; then $w(M_1) w(M_2) = w(\pi) w(M_1') w(M_2')$. Summing gives (1).

For (2), extending $M \in \mathcal{M}(b)$ by $M(j) = i$ bijects onto $\{M_1 \in \mathcal{M}(a) : M_1(j) = i\}$ multiplying weights by $g(i, j)$, and similarly for $\mathcal{M}_0(b \setminus \pi)$ when $\pi \subseteq b$. Subtracting $g(i, j) Z(a) Z(b) \sum_{\pi \subseteq b} f_\pi(a) f_\pi(b)$ from $g(i, j) Z(a) Z(b)$ leaves all $(M_1, M_2) \in \mathcal{M}(a)^2$ with $M_1(j) = i$ and $\{i, j\} \cap V(\pi(M_1, M_2)) \ne \emptyset$. Since $M_1(j) = i$ implies $i \ne z_0$, this holds iff $\pi = \pi(M_1, M_2)$ has $z_{2s-1} = j, z_{2s} = i$ for a unique $s \in \{1, \dots, k(\pi)\}$, yielding $\sum_{\pi \subseteq a} \sum_{s=1}^{k(\pi)} \mathbf{1}_{\{z_{2s-1}=j, z_{2s}=i\}} \frac{w(\pi)}{g(i, j)} Z_0(a \setminus \pi)^2$. Averaging this expression with its image under the involution $\pi \mapsto \bar\pi$ (which preserves $S(\pi)$, $w(\pi)$, and $a \setminus \pi$, and maps even-indexed edges $(z_{2s-1}, z_{2s}) = (j, i)$ of $\bar\pi$ to odd-indexed edges $(z_{2t-2}, z_{2t-1}) = (i, j)$ of $\pi$; note $i \in D_a$ and $j \in H_a$ fixes which endpoint is even-indexed) gives (2).

For (3), if $u \in D_a$, let $\tau: D_a \to D_{a'}$ send $u \mapsto j$ and fix $D_a \setminus \{u\}$; then $M_2 \mapsto \tilde M_2 := \tau \circ M_2$ bijects $\mathcal{M}(a) \to \mathcal{M}(a')$ (and $\mathcal{M}_0(a \setminus \pi) \to \mathcal{M}_0(a' \setminus \pi)$ whenever $u \notin V(\pi)$). Subtracting leaves $(M_1, M_2) \in \mathcal{M}(a)^2$ with $u = z_{2s} \in V_d(\pi)$, for which $w(\tilde M_2) / w(M_2) = g(j, z_{2s+1}) / g(z_{2s}, z_{2s+1})$ (including $s = k$ since $g(\cdot, *) = 1$), giving $\sum_{\pi \subseteq a} \sum_{s=0}^{k(\pi)} \mathbf{1}_{\{z_{2s}=u\}} w_{\setminus 2s}(\pi) g(z_{2s-1}, u) g(j, z_{2s+1}) Z_0(a \setminus \pi)^2$. If $u \in H_a$, replacing $M_2$ by $M_2 \circ \sigma^{-1}$ where $\sigma: H_a \to H_{a'}$ sends $u \mapsto j$ leaves $u = z_{2s-1} \in V_h(\pi)$ with weight $w_{\setminus (2s-1)}(\pi) g(z_{2s-2}, j) g(u, z_{2s})$. In both cases, averaging over $\pi \mapsto \bar\pi$ (using only symmetry of $g$, which swaps the two factors $g(z_{m-1}, u) g(j, z_{m+1})$ and $g(z_{m-1}, j) g(u, z_{m+1})$) produces $\kappa(\pi, m, j)$. $\square$

**Lemma 7 (IMS localization and background factorization).** *For any symmetric $g$ as above and any $\Psi \in \mathcal{H}_{V+1}$, put $\Phi_a := Z(a)^{-1} P_a \Psi$ ($a \in \mathcal{C}_1$). For each $c \in \mathcal{C}_0$, set $\Lambda_c := \Lambda_L \setminus \operatorname{supp}(c)$ and $\xi_S^{(c)} := \Phi_{c \cup S}$ for $S \in \mathcal{C}_1(\Lambda_c)$, writing $\xi_\pi^{(c)} := \xi_{S(\pi)}^{(c)}$ for $\pi \subseteq \Lambda_c$. Then*
$$
\|\Psi\|^2 = \sum_{c \in \mathcal{C}_0} Z_0(c)^2 \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi^{(c)}\|^2,
\qquad
\langle \Psi | (H_U - E_0(\Lambda_L)) | \Psi \rangle \ge \sum_{c \in \mathcal{C}_0} Z_0(c)^2 \, \mathcal{Q}_c(\xi^{(c)}),
$$
*where, with $v_U(S) := E_0(\Lambda_L \setminus S) - E_0(\Lambda_L)$, $\pi_{m \leftarrow j}$ denoting $\pi$ with $z_m$ replaced by $j$, and $\pi_{\setminus r}$ denoting $\pi$ with $(z_{r-1}, z_r)$ deleted,*
\begin{align*}
\mathcal{Q}_c(\xi) &:= \sum_{\pi \subseteq \Lambda_c} w(\pi) \Bigl(\frac{U}{2}|V(\pi)| + v_U(V(\pi))\Bigr) \|\xi_\pi\|^2 \\
&\quad - \sum_{\pi \subseteq \Lambda_c} \sum_{m=0}^{2k(\pi)} \sum_{\substack{j \in \Lambda_c \setminus V(\pi) \\ j \sim z_m}} \kappa(\pi, m, j)\, \langle \xi_{\pi_{m \leftarrow j}} | T_{z_m, j} | \xi_\pi \rangle \\
&\quad - \operatorname{Re} \sum_{\pi \subseteq \Lambda_c} \sum_{r=1}^{2k(\pi)} \mathbf{1}_{\{z_{r-1} \sim z_r\}} \frac{w(\pi)}{g(z_{r-1}, z_r)} \langle \xi_\pi | T_{z_{r-1}, z_r} | \xi_{\pi_{\setminus r}} \rangle.
\end{align*}
*In particular, the hop sum is real for any symmetric $g$, since the involution $(\pi, m, j) \mapsto (\pi_{m \leftarrow j}, m, z_m)$ satisfies $\kappa(\pi_{m \leftarrow j}, m, z_m) = \kappa(\pi, m, j)$ and conjugates $\langle \xi_{\pi_{m \leftarrow j}} | T_{z_m, j} | \xi_\pi \rangle$.*

*Proof.* Set $F_\pi := \sum_{a \in \mathcal{C}_1} f_\pi(a) P_a$; then $\sum_{\pi \in \Pi} F_\pi^2 = I_{\mathcal{H}_{V+1}}$, $[F_\pi, D] = 0$, and $F_\pi = P_\pi F_\pi$ where $P_\pi := (\prod_{x \in V_d(\pi)} P_x^d)(\prod_{y \in V_h(\pi)} P_y^h)$. The bijection $(a, \pi) \leftrightarrow (c, \pi)$ with $c = a \setminus \pi \in \mathcal{C}_0$ and $\pi \subseteq \Lambda_c$ gives the norm identity from Lemma 6(1). Since $P_\pi T_{ij} P_\pi = 0$ whenever $\{i, j\} \cap V(\pi) \ne \emptyset$, we have $P_\pi H_U P_\pi = P_\pi (\frac{U}{2}|V(\pi)| + H_{\Lambda_L \setminus V(\pi)}) P_\pi$. The map $|\chi\rangle \mapsto (\prod_{x \in V_d(\pi)} c_{x\uparrow}^\dagger c_{x\downarrow}^\dagger)|\chi\rangle$ is a unitary from $\mathcal{H}_{\Lambda_L \setminus V(\pi), Q=0}$ onto $P_\pi \mathcal{H}_{V+1}$ intertwining $H_{\Lambda_L \setminus V(\pi)}$, so $P_\pi H_{\Lambda_L \setminus V(\pi)} P_\pi \ge (E_0(\Lambda_L) + v_U(V(\pi))) P_\pi$ on $\mathcal{H}_{V+1}$. Finally, $\langle \Psi | H_U | \Psi \rangle - \sum_\pi \langle \Psi | F_\pi H_U F_\pi | \Psi \rangle = -\sum_{a, b \in \mathcal{C}_1} Z(a) Z(b) \omega(a, b) \langle \Phi_a | T | \Phi_b \rangle$. Partitioning by Lemma 2 (pair creation and annihilation combine into $2\operatorname{Re}$, and $2 \cdot \frac{1}{2} = 1$), substituting Lemma 6(2)–(3), and re-indexing by $c = a \setminus \pi$ yields the stated formula. $\square$

---

## 5. The $3 \times 3$ subpath decomposition and zero-sum redistribution

Throughout Sections 5–7, let $L \ge 20$ be even, and let $h_L: \Lambda_L \to [0, \infty)$ be $D_4$-symmetric with $h_L(0) = 0$ and $h_L(u) > 0$ for all $u \in \Lambda_L \setminus \{0\}$. Set $g(x, y) := h_L(x - y)$ (extended by $g(*, x) = g(x, *) = g(*, *) = 1$), $h_{L,1} := h_L(1, 0)$, $(K_L h_L)(u) := \sum_{e \in \mathcal{E}} h_L(u - e)$, and $K_L(u) := \mathbf{1}_{\{u \in \mathcal{E}\}}$. Fix constants $c_0 := c_*(12) > 0$ and $v_0 \ge 0$.

### 5.1. Reference box, neighborhoods, and symmetry orbits

Let $C_0 := \{0, 1, 2\}^2 \subset \mathbb{Z}^2$ (sites indexed $u = 3 r + c \in \{0, \dots, 8\}$ for $(r, c) \in C_0$, center $(1, 1)$ at index $4$), with its $12$ nearest-neighbor edges $E(C_0)$. Define the near neighborhood and its exterior shell
$$
E_3 := [-3, 5]^2 \;\; (|E_3| = 81), \qquad
\mathcal{N}_3 := E_3 \setminus C_0 \;\; (|\mathcal{N}_3| = 72).
$$
For each origin $o \in \Lambda_L$, let $C_o := \{[o + u] : u \in C_0\} \subset \Lambda_L$, where $[x] := x \bmod L$. Because $L \ge 20$, the map $z \mapsto [o + z]$ is injective on $[-9, 10]^2 \supset E_3$, and every $z \in \Lambda_L$ with torus $\ell^\infty$-distance $d_\infty(z, C_o) \le 3$ has a unique lift in $E_3$ (moreover, for any $u \in C_0$ and $z \in \Lambda_L$, $d_\infty(z, [o + u]) \le 3$ iff the unique lift $\tilde z$ lies in $E_3$ with $|\tilde z - u|_\infty \le 3$, and for any $z_1, z_2$ in a set of torus $\ell^\infty$-diameter $\le 2$ containing a site of $C_o$, their lifts lie in $[-2, 4]^2 \subset E_3$ and torus distances coincide with $\mathbb{Z}^2$ distances).

Let $D_4$ be the $8$-element dihedral group of symmetries of $C_0$ centered at $(1, 1)$: $(1 + a, 1 + b) \mapsto (1 + s_x a', 1 + s_y b')$ with $s_x, s_y \in \{\pm 1\}$ and $(a', b') \in \{(a, b), (b, a)\}$. For $z \in \mathbb{Z}^2$, write $d_\infty(z, C_0) := \min_{u \in C_0} |z - u|_\infty$; note $d_\infty(z, C_0) \ge 4 \iff |z - (1, 1)|_\infty \ge 5 \iff z \notin E_3$. The $D_4$ orbits used to parameterize the certificate are:
- $C_0$ splits into $3$ orbits: corners ($4$), edge-midpoints ($4$), center ($1$), indexed by `U_ORB` $\in \{0, 1, 2\}$.
- $\mathcal{N}_3$ splits into $12$ orbits (total $72$), with representatives $(-1,0), (-1,1), (-1,-1), (-2,0), (-2,1), (-2,-1), (-2,-2), (-3,0), (-3,1), (-3,-1), (-3,-2), (-3,-3)$ and multiplicities $m_0, \dots, m_{11}$.
- $\mathcal{N}_3 \times C_0$ splits into $n_{\mathrm{pen}} = 90$ $D_4$-orbits (indexed by `pmap[p][u]`; `pen` and `pq` are $D_4$-invariant functions on $\mathcal{N}_3 \times C_0$).
- $C_0 \times C_0$ splits into $n_\lambda = 15$ $D_4$-orbits (`lam`, $D_4$-invariant $\lambda(u, j) \in \mathbb{R}$) and $n_\mu = 11$ $(D_4 \times \text{swap})$-orbits (`mu`, $D_4$-invariant and symmetric $\mu(j, i) = \mu(i, j) \ge 0$).
- $\{(x, y) \in \mathcal{N}_3^2 : x \ne y\}$ ($72 \cdot 71 = 5112$ ordered pairs) splits into $348$ $(D_4 \times \text{swap})$-orbits (`p_nn`, $D_4$-invariant and symmetric $p_{\mathrm{nn}}(x, y) = p_{\mathrm{nn}}(y, x)$).
- Nonzero internal displacements $u - u'$ ($u, u' \in C_0$) split into $5$ $D_4$-orbits with canonical $(\max, \min)$ keys $K_{\mathrm{in}} = ((1,0), (1,1), (2,0), (2,1), (2,2))$ and box-containment counts $M_2 = (6, 4, 3, 2, 1)$ (`pin` $\in \mathbb{R}^5$).

The certificate also specifies $D_4$-invariant parameters `pqs` $\in [0, \infty)^{12}$ (on $\mathcal{N}_3$), `lam_s` $\in \mathbb{R}^3$ (on $C_0$), `mu_s` $\in [0, \infty)^3$ (on $C_0$), and redistribution parameters $\eta \in \mathbb{R}^{88}$, $\mathrm{ds} \in \mathbb{R}^9$, $z_a \in \mathbb{R}^{36}$, $z_b \in \mathbb{R}^{26}$, $z_l \in \mathbb{R}^{24}$ satisfying
$$
\eta_7 = \eta_{13} = 0, \qquad \eta_8 = \eta_9, \qquad \eta_{14} = \eta_{53}, \qquad \mathrm{ds}_6 = 0,
$$
and the sign constraints $\mathrm{pqs} \ge 0$, $\mu \ge 0$, $\mu_s \ge 0$ (while $\mathrm{pen}$, $\mathrm{pq}$, $p_{\mathrm{nn}}$, $\mathrm{pin}$, $\lambda$, $\lambda_s$, $\eta$, $\mathrm{ds}$, $z_a$, $z_b$, $z_l$ may take either sign).

### 5.2. Greedy box-growth partitions of unity

For any finite nonempty set $S \subset \mathbb{Z}^2$ with coordinate range $[r_0, r_1] \times [c_0, c_1]$, write $m_{33}(S) := (3 - (r_1 - r_0))(3 - (c_1 - c_0))$ if $r_1 - r_0 < 3$ and $c_1 - c_0 < 3$, and $0$ otherwise; this is the exact number of $3 \times 3$ boxes $C = o + C_0$ containing $S$. Fix the exact rational leaf weights (with `is_beta` $\in \{\mathrm{true}, \mathrm{false}\}$):
$$
(w_{\mathrm{in}}^{\beta}, w_{\mathrm{bd}}^{\beta}) := \Bigl(\frac{28}{100}, \frac{11}{100}\Bigr), \quad
(w_{\mathrm{in}}^{\alpha}, w_{\mathrm{bd}}^{\alpha}) := \Bigl(\frac{1}{4}, \frac{1}{8}\Bigr), \quad
(w_{\mathrm{col,in}}, w_{\mathrm{col,bd}}) := \Bigl(\frac{56}{100}, \frac{22}{100}\Bigr), \quad
(w_{\mathrm{dg},0}, w_{\mathrm{dg},1}, w_{\mathrm{dg},2}) := \Bigl(\frac{36}{100}, \frac{1}{4}, \frac{14}{100}\Bigr).
$$
Given a nearest-neighbor pair $s_0 \sim s_1$, a tuple length $\mathrm{sz} \ge 2$, a set $S \supseteq \{s_0, s_1\}$ with $m := m_{33}(S) \ge 1$ (and third element $s_2$ when $\mathrm{sz} = 3$), and a box $C$ with center $c_C$, define $\mathrm{leaf}(S, \mathrm{sz}; C) := 0$ if $S \not\subseteq C$, and for $S \subseteq C$:
- if $\mathrm{sz} = 2$ (so $S = \{s_0, s_1\}$, $m = 6$): $w_{\mathrm{in}}$ if $c_C \in \{s_0, s_1\}$ ($2$ boxes), else $w_{\mathrm{bd}}$ ($4$ boxes); sums are $2 \cdot \frac{28}{100} + 4 \cdot \frac{11}{100} = 1$ and $2 \cdot \frac{1}{4} + 4 \cdot \frac{1}{8} = 1$;
- if $\mathrm{sz} = 3$ and $m = 3$ (so $\{r_1 - r_0, c_1 - c_0\} = \{2, 0\}$, forcing $s_2 \notin \{s_0, s_1\}$ and $S$ to be three consecutive collinear sites): $w_{\mathrm{col,in}}$ if $c_C \in S$ ($1$ box, centered at the middle site), else $w_{\mathrm{col,bd}}$ ($2$ boxes); sum $\frac{56}{100} + 2 \cdot \frac{22}{100} = 1$;
- if $\mathrm{sz} = 3$ and $m = 4$ (so $r_1 - r_0 = c_1 - c_0 = 1$, forcing $s_2 \notin \{s_0, s_1\}$ and $S$ to be an L-tromino in a $2 \times 2$ square with unique corner $j_* \in S$ adjacent to both other sites): $w_{\mathrm{dg},0}$ if $c_C = j_*$ ($1$ box), $w_{\mathrm{dg},1}$ if $c_C \in S \setminus \{j_*\}$ ($2$ boxes), else $w_{\mathrm{dg},2}$ ($1$ box, centered at the fourth vertex of the $2 \times 2$ square); sum $\frac{36}{100} + 2 \cdot \frac{1}{4} + \frac{14}{100} = 1$;
- in all remaining cases (including $\mathrm{sz} = 3$ with $m \in \{1, 2\}$, or $\mathrm{sz} = 3$ with $s_2 \in \{s_0, s_1\}$ and $m = 6$, and all $\mathrm{sz} \ge 4$): $1/m$ ($m$ boxes); sum $1$.

For an extended path $\hat\pi = (z_{-1}, z_0, \dots, z_{2k+1})$, an adjacent seed pair $s_0 \sim s_1$, starting indices $(l_0, r_0)$ (either `is_beta` = true with $\{s_0, s_1\} = \{z_{r-1}, z_r\}$ and $(l_0, r_0) = (r - 2, r + 1)$, or `is_beta` = false with $s_0 = z_m$, $s_1 = j \sim z_m$, $j \notin \{z_{m-1}, z_{m+1}\}$, and $(l_0, r_0) = (m - 1, m + 1)$), and a mode $b \in \{0, 2, 3, 7, 9\}$, define the global greedy weight $G_b(\hat\pi, s_0, s_1, l_0, r_0; C)$ as follows. Initialize $S := \{s_0, s_1\}$, $\mathrm{sz} := 2$, $l := l_0$, $r := r_0$. At each step, call $z_l$ *eligible* ($\mathrm{cl}$) if $z_l \ne *$, $m_{33}(S \cup \{z_l\}) > 0$, and the mode predicate holds:
- $b = 0$: always; $\quad b = 3$: $l = l_0$; $\quad b = 2$: $l = l_0$ or $z_l \sim z_{l+1}$;
- $b = 7$: $l \ge l_0 - 1$ or $z_l \sim z_{l+1}$; $\quad b = 9$: $l = l_0$ or ($l = l_0 - 1$ and $z_l \sim z_{l+1}$).

Define eligibility $\mathrm{cr}$ of $z_r$ symmetrically (replacing $l_0 - 1$ by $r_0 + 1$ and $z_{l+1}$ by $z_{r-1}$). If neither is eligible, return $\mathrm{leaf}(S, \mathrm{sz}; C)$. If only $\mathrm{cl}$ holds, update $(S, \mathrm{sz}, l) \leftarrow (S \cup \{z_l\}, \mathrm{sz} + 1, l - 1)$ (recording $s_2 := z_l$ if $\mathrm{sz}$ was $2$); symmetrically if only $\mathrm{cr}$ holds. If both hold, set $d_l := \min(d_1(z_l, s_0), d_1(z_l, s_1))$ when `is_beta` = false and $l = l_0$, else $d_1(z_l, z_{l+1})$, and define $d_r$ symmetrically. If $d_l < d_r$, advance $l$; if $d_r < d_l$, advance $r$; if $d_l = d_r$ and $m_{33}(S \cup \{z_l, z_r\}) > 0$, update $(S, \mathrm{sz}, l, r) \leftarrow (S \cup \{z_l, z_r\}, \mathrm{sz} + 2, l - 1, r + 1)$; otherwise return $\frac{1}{2}\mathrm{leaf}(S \cup \{z_l\}, \mathrm{sz} + 1; C) + \frac{1}{2}\mathrm{leaf}(S \cup \{z_r\}, \mathrm{sz} + 1; C)$.

**Lemma 8 (Properties of $G_b$).** *For every $L \ge 20$ and every $b \in \{0, 2, 3, 7, 9\}$:*
1. *(Partition of unity.) $G_b \ge 0$, $G_b(\cdot; C) = 0$ unless $\{s_0, s_1\} \subseteq C$, and $\sum_{o \in \Lambda_L} G_b(\hat\pi, s_0, s_1, l_0, r_0; C_o) = 1$.*
2. *(Symmetries.) $G_b$ is translation- and $D_4$-invariant, invariant under path reversal $\pi \mapsto \bar\pi$, and when `is_beta` = false and $j \notin V(\pi)$, invariant under replacing $(\pi, z_m, j)$ by $(\pi_{m \leftarrow j}, j, z_m)$.*
3. *(Subpath locality, $3 \times 3$ shortcut, and $d_\infty \ge 4$ independence.) Fix a box $C = C_o$ with $\{s_0, s_1\} \subseteq C$, and let $\sigma = (z_{i_0+1}, \dots, z_{i_1-1})$ be the maximal contiguous subpath of $\pi$ in $C$ containing $s_0$ (and $s_1$ if `is_beta` = true), with $x = z_{i_0} \notin C$ and $y = z_{i_1} \notin C$. Then $G_b(\hat\pi, \dots; C)$ equals `grow_fn` evaluated on the truncated sequence $\mathrm{er} = (x, \sigma, y)$ (in $C$-coordinates), returning $0$ immediately upon inserting a site outside $C$ and returning $1$ immediately once $S$ spans $[0, 2] \times [0, 2]$. Moreover, if $x \ne *$ and $d_\infty(x, C) \ge 4$ (resp. $y$), replacing $x$ (resp. $y$) by the sentinel `NONE` leaves the result unchanged.*
4. *(Spanning-path separability.) In (3), suppose $\sigma$ has length $\ell \ge 1$ and $V(\sigma)$ spans $[0, 2] \times [0, 2]$ (i.e., meets rows $0, 2$ and columns $0, 2$). Then `grow_fn` on $(x, \sigma, y)$ depends on at most one of $x$ and $y$; which one (if any) is determined solely by $(\sigma, s_0, s_1, l_0, r_0)$. In particular, if $l_0 = i_0$ it is independent of $y$, and if $r_0 = i_1$ it is independent of $x$.*

*Proof.* (1) The loop terminates because $r - l$ strictly increases at each step and is bounded by $2k + 3$ (and all sites in $S$ stay within $\ell^\infty$-distance $2$ of $\{s_0, s_1\}$, so $L \ge 20$ makes bounding boxes unambiguous in $\mathbb{Z}^2$). The evolution of $(S, \mathrm{sz}, l, r)$ does not depend on $C$, and the output is either $\mathrm{leaf}(S', \mathrm{sz}'; C)$ or the average of two such terms, each nonnegative, supported on $\{C : S' \subseteq C\} \subseteq \{C : \{s_0, s_1\} \subseteq C\}$, and summing to $1$ over $o \in \Lambda_L$. (Note that $\mathrm{sz}$ tracks the step count even if `is_beta` = false and a blocked site $j \in V(\pi)$ is encountered again as $z_l$ or $z_r$; as noted above, $\mathrm{leaf}$ still sums to $1$.)

(2) All predicates and $\mathrm{leaf}$ depend only on $D_4$-invariant distances and bounding boxes, and treat left and right symmetrically. For `is_beta` = false, $z_m$ is never read when $l = l_0 = m - 1$ or $r = r_0 = m + 1$ (since $l = l_0$ satisfies every mode predicate directly and $d_l, d_r$ use $\min(d_1(\cdot, s_0), d_1(\cdot, s_1))$), and for $l < l_0$ (resp. $r > r_0$) we have $l + 1 \le m - 1$ (resp. $r - 1 \ge m + 1$); hence swapping $z_m \leftrightarrow j$ leaves the execution unchanged.

(3) Since $S$ is monotone increasing, once a site outside $C$ is added to $S$ no subsequent terminal set lies in $C$, so returning $0$ immediately is exact; thus $l$ never passes below $i_0$ and $r$ never passes above $i_1$ (the tie-split branch returns immediately without advancing $l$ or $r$). Once $S$ spans $[0, 2] \times [0, 2]$, $C$ is the unique $3 \times 3$ box containing $S$ ($m_{33}(S) = 1$); every eligible $z_l$ or $z_r$ must lie in $C$ (so no tie-split can occur and $m_{33}$ remains $1$), and every terminal output is $1/1 = 1$. Finally, if $d_\infty(x, C) \ge 4$, then $m_{33}(S \cup \{x\}) = 0$ for every $S \subseteq C$, so $x$ is never eligible, identical to `NONE`.

(4) At any iteration of `grow_fn` (with the spanning shortcut checked before reading $\mathrm{er}[l]$ or $\mathrm{er}[r]$), the set $S$ contains $\{z_{l+1}, \dots, z_{r-1}\}$. Hence if simultaneously $l = i_0$ and $r = i_1$, then $S \supseteq V(\sigma)$ spans $[0, 2] \times [0, 2]$ and `grow_fn` returns $1$ without reading either $\mathrm{er}[i_0]$ or $\mathrm{er}[i_1]$. While $l > i_0$ and $r < i_1$, neither boundary is read, so the first iteration at which $l = i_0$ or $r = i_1$ (if any) is fixed solely by $(\sigma, s_0, s_1, l_0, r_0)$. If $l = i_0$ is reached first (with $r < i_1$), then $l$ stays at $i_0$ until termination (since adding $x \notin C$ returns $0$), and $r$ cannot be read at $i_1$ because reaching $(i_0, i_1)$ triggers the spanning return $1$ first; thus $y$ is never read. The case where $r = i_1$ is reached first is symmetric. $\square$

### 5.3. Elementary zero-sum box weights and the complete channel specification

We use a small catalog of $D_4$-invariant, box-indexed weights (written in $C$-coordinates, where $c_C = (1, 1)$ and $\mathrm{hc}(a, b) := \mathbf{1}_{\{c_C \in \{a, b\}\}}$; below we write $|v| = (p, q)$ as shorthand for $(\max(|v_1|, |v_2|), \min(|v_1|, |v_2|)) = (p, q)$):
- For an adjacent pair $a \sim b$ ($6$ boxes contain $\{a, b\}$): $w_0^\beta(a, b) := \mathrm{leaf}_\beta(\{a, b\}, 2; C)$ (sum $1$), $w_0^\alpha(a, b) := \mathrm{leaf}_\alpha(\{a, b\}, 2; C)$ (sum $1$), $w_{\mathrm{ib}}(a, b) := \frac{1}{2}$ if $\mathrm{hc}(a, b)$ else $-\frac{1}{4}$ (sum $2 \cdot \frac{1}{2} - 4 \cdot \frac{1}{4} = 0$), and for the oriented pair $(a, b)$, $s_{\mathrm{fb}}(a, b) := +1$ if $2b - a \in C$ else $-1$ (note $s_{\mathrm{fb}}(b, a) = -s_{\mathrm{fb}}(a, b)$ because $\{a, b\}$ lies in $\{0, 1\}$ or $\{1, 2\}$ along its axis). The $3$ boxes with $2b - a \in C$ (and the $3$ with $2a - b \in C$) each contain $1$ box with $\mathrm{hc}(a, b) = 1$ and $2$ with $\mathrm{hc}(a, b) = 0$; hence putting $w_c(a, b) := w_{\mathrm{col,in}}$ if $\mathrm{hc}(a, b)$ else $w_{\mathrm{col,bd}}$, we have $\sum_{C \supseteq \{a, b\}} s_{\mathrm{fb}}(a, b) w_c(a, b) = 1 - 1 = 0$ and $\sum_{C \supseteq \{a, b\}} s_{\mathrm{fb}}(a, b) / 3 = 0$.
- For a collinear triple $(z, a, b)$ ($z \sim a \sim b$, $|z - b| = (2, 0)$): of the $6$ boxes containing $\{a, b\}$, $3$ contain $z$ ($1$ with $a = c_C$, $2$ without) and $3$ exclude $z$ ($1$ with $\mathrm{hc}(a, b) = 1$, $2$ without). Thus $w_{\mathrm{out,col}} := \mathbf{1}_{z \notin C} w_c(a, b)$, $\mathbf{1}_{z \notin C}/3$, and $\mathbf{1}_{z \in C}/3$ each sum to $1$; $\mathbf{1}_{z \in C}(1 \text{ if } a = c_C \text{ else } -\frac{1}{2})$ and $\mathbf{1}_{z \notin C}(1 \text{ if } \mathrm{hc}(a, b) \text{ else } -\frac{1}{2})$ each sum to $0$.
- For a dogleg triple $(z, a, b)$ ($z \sim a \sim b$, $|z - b| = (1, 1)$): of the $6$ boxes containing $\{a, b\}$, $4$ contain $z$ ($1$ with $a = c_C$, $2$ with $c_C \in \{z, b\}$, $1$ with $c_C \notin \{z, a, b\}$) and $2$ exclude $z$. Thus $\mathbf{1}_{z \notin C}/2$ and $\mathbf{1}_{z \in C}/4$ sum to $1$; and on $z \in C$, the weights $(1, -\frac{1}{2}, 0)$, $(0, \frac{1}{2}, -1)$, and $(\frac{3}{4}, -\frac{1}{4}, -\frac{1}{4})$ (for $c_C = a$, $c_C \in \{z, b\}$, and $c_C \notin \{z, a, b\}$, respectively) each sum to $0$.
- For $a \sim b$ and $z$ with $0 < m_3 := m_{33}(\{z, a, b\}) < 6$: $\mathbf{1}_{z \notin C} / (6 - m_3)$ sums to $1$ over $C \supseteq \{a, b\}$.
- For $x \sim u$ (summed over the $9$ boxes $C \ni u$): $3$ boxes exclude $x$ ($1$ with $u$ an edge-midpoint, $2$ with $u$ a corner), so $\rho_{\mathrm{out}}(x, u) := \mathbf{1}_{x \notin C}(w_{\mathrm{col,in}} \text{ if } u_1 = 1 \text{ or } u_2 = 1 \text{ else } w_{\mathrm{col,bd}})$ and $\mathbf{1}_{x \notin C}/3$ each sum to $1$.
- For $u \in \Lambda_L$ and $y \in \Lambda_L \cup \{*\}$, define `lend_cls`$(u, y)$: $10$ if $y = *$; otherwise let $(\mathrm{mx}, \mathrm{mn}) := (\max, \min)(|y_1 - u_1|, |y_2 - u_2|)$ (torus displacement) and set $\mathrm{cls} = -1$ for $(0,0), (1,0)$; $3$ for $(1,1)$; $0, 1, 2$ for $(2,0), (2,1), (2,2)$; $4, 5, 6$ for $(3,0), (3,1), \{(3,2), (3,3)\}$; and $8$ for all $\mathrm{mx} \ge 4$. (Note $\mathrm{cls} \in \{7, 9\}$ never occurs.) For $\mathrm{cls} \in \{0, \dots, 6\}$, put $t := u + \mathrm{clamp}_2(y - u)$ (clamping each coordinate to $[-2, 2]$); then $t - u$ has $(\mathrm{mx}, \mathrm{mn}) \in \{(2,0), (2,1), (2,2), (1,1)\}$, and $\rho_{\mathrm{lend}}(u, y; C) := \mathbf{1}_{t \in C}$ times ($w_{\mathrm{col,in}}$ if $(u+t)/2 = c_C$ else $w_{\mathrm{col,bd}}$) for $(2,0)$, $\frac{1}{2}$ for $(2,1)$, $1$ for $(2,2)$, and $\frac{1}{4}$ for $(1,1)$; for $\mathrm{cls} \in \{8, 10\}$ (with $x \sim u$), put $\rho_{\mathrm{lend}} := \rho_{\mathrm{out}}(x, u)$. In every case $\sum_{C \ni u} \rho_{\mathrm{lend}} = 1$.
- For $x \sim u$, $v := u - x$, $w := u + v$: the $6$ boxes containing $\{u, w\}$ split into $3$ with $x \in C$ ($\mathrm{sgn} = -1$, $1$ with $u = c_C$ and $2$ without) and $3$ with $x \notin C$ ($\mathrm{sgn} = +1$, $1$ with $u_1 = 1$ or $u_2 = 1$ and $2$ without); hence $\mathrm{sgn} \cdot w_{\mathrm{mid}}$ (where $w_{\mathrm{mid}} = w_{\mathrm{col,in}}$ on the middle box, $w_{\mathrm{col,bd}}$ otherwise) and $\mathrm{sgn}/3$ each sum to $0$ over $C \supseteq \{u, w\}$. For each $s_p \in \{\pm 1\}$ and $w_p := w + s_p(v_2, -v_1)$, the $4$ boxes containing $\{u, w, w_p\}$ split into $2$ with $x \in C$ ($w_{tp} := -\frac{1}{2}$ each) and $2$ with $x \notin C$ ($1$ middle with $w_{tp} := 0$, $1$ corner with $w_{tp} := +1$); sum $-\frac{1}{2} - \frac{1}{2} + 0 + 1 = 0$.
- For $u \in \Lambda_L$ ($9$ boxes $C \ni u$: $1$ center, $4$ edge-midpoints, $4$ corners): $v_{\mathrm{cor}} := (1 \text{ corner}, 0 \text{ edge}, -4 \text{ center})$ and $v_{\mathrm{edg}} := (0 \text{ corner}, 1 \text{ edge}, -4 \text{ center})$ each sum to $0$.

Now fix a box $C_0$, endpoint descriptors $x, y \in \mathcal{N}_3 \cup \{*, \mathrm{far}\}$ (with $x \ne y$ when $x, y \in \mathcal{N}_3$, where $\mathrm{far}$ is encoded as `(127, 1)` and $*$ as `(127, 0)`), positive vectors $p, q \in (0, \infty)^9$, exit-penalty vectors $\mathrm{ex}, \mathrm{ey} \in \mathbb{R}^9$, and a scalar $r_0 \in \mathbb{R}$. For sector $q_s \in \{0, 1\}$ (excluding $(q_s, x, y) = (0, *, *)$), a subpath $\sigma = (u_0, \dots, u_{\ell-1})$ of $\ell \ge 1$ distinct sites of $C_0$ with $\ell \equiv q_s \pmod 2$ defines the charge configuration $\tau(\sigma) = (D_\sigma, H_\sigma) \in \mathcal{C}_{q_s}(C_0)$ by putting $u_m \in D_\sigma$ iff $m$ is even (for $q_s = 1$) or $m$ is odd (for $q_s = 0$), and has weights
$$
w_{\mathrm{int}}(\sigma) := \prod_{r=1}^{\ell-1} h_L(u_r - u_{r-1}), \qquad
w_\sigma := p_{u_0} q_{u_{\ell-1}} w_{\mathrm{int}}(\sigma), \qquad
k_h := \frac{w_\sigma}{2 h_{L,1}}.
$$
Set $\mathrm{er} := (x, u_0, \dots, u_{\ell-1}, y)$, and initialize $D_{\mathrm{ann}}(\tau) := 0$ (except $D_{\mathrm{ann}}(\emptyset, \emptyset) := \frac{1}{2} r_0$ when $q_s = 0$), $C_{\mathrm{hop}}(\{\tau, \tau'\}, e) := 0$, $C_{\mathrm{cv}}(\{\tau, \tau'\}, e) := 0$, and $C_{\mathrm{tp}}(\tau, e) := 0$. For each such $\sigma$, `build_box` in `verify_box.cpp` adds the following five contributions (writing $\tilde g_L(s) := p_s$ and $\tilde g_R(s) := q_s$ for boundary legs, and $h_L(s - s')$ for internal legs):

**Part 0 (Exit penalties).** Add $\frac{1}{2} w_{\mathrm{int}}(\sigma) (\mathrm{ex}_{u_0} q_{u_{\ell-1}} + p_{u_0} \mathrm{ey}_{u_{\ell-1}})$ to $D_{\mathrm{ann}}(\tau(\sigma))$.

**Part 1 (Internal edges: `pin`, base $\beta_C$, $z_b[0..25]$, $\eta_{32,33}$, $z_l[12,13]$).** For each $1 \le r \le \ell - 1$, let $a = u_{r-1}$, $b = u_r$, $z_l = \mathrm{er}[r-1]$, $z_r = \mathrm{er}[r+2]$, and let $i_k \in \{0, \dots, 4\}$ be the $K_{\mathrm{in}}$-index of $b - a$. Add $\frac{1}{2} w_\sigma \mathrm{pin}_{i_k} / (h_L(b - a) M_2[i_k])$ to $D_{\mathrm{ann}}$.
- If $i_k = 1$ ($(1,1)$, $4$ boxes): add $\frac{w_\sigma}{2 h_L(1,1)} s (\eta_{32} + z_l[12]\mathbf{1}_{z_l \sim a \text{ or } z_r \sim b})$ where $s = +\frac{1}{2}$ if $c_C \in \{a, b\}$ ($2$ boxes) else $-\frac{1}{2}$ ($2$ boxes; sum $0$).
- If $i_k = 2$ ($(2,0)$, $3$ boxes): add $\frac{w_\sigma}{2 h_L(2,0)} s (\eta_{33} + z_l[13]\mathbf{1}_{z_l \sim a \text{ or } z_r \sim b})$ where $s = 1$ if $(a+b)/2 = c_C$ ($1$ box) else $-\frac{1}{2}$ ($2$ boxes; sum $0$).
- If $i_k = 0$ ($a \sim b$): set $d_l := d_1(z_l, a)$ ($99$ if $z_l \in \{*, \mathrm{far}\}$), $d_r := d_1(z_r, b)$, $l_1 := (d_l = 1)$, $r_1 := (d_r = 1)$, $a_- := \tilde g(z_l, b)/\tilde g(z_l, a)$, $a_+ := \tilde g(a, z_r)/\tilde g(b, z_r)$, $v_{\mathrm{add}} := v_0$ if $\neg l_1 \wedge \neg r_1$ else $\frac{1}{2} v_0$, and $d_a^{\mathrm{u}} := k_h + w_\sigma(\frac{1}{2}(a_- + a_+) - c_0 + v_{\mathrm{add}})$. Put $m_4 := m_{33}(\{z_l, a, b, z_r\})$ ($0$ if either is $*, \mathrm{far}$), $m_l := m_{33}(\{z_l, a, b\})$, $m_r := m_{33}(\{z_r, a, b\})$, and base weight $\beta_r := \mathbf{1}_{z_l, z_r \in C}/m_4$ if $m_4 > 0$, $w_0^\beta$ if $m_4 = m_l = m_r = 0$, and $G_3^\beta$ otherwise (so $\sum_{C \supseteq \{a, b\}} \beta_r = 1$). Form $w_b = \beta_r + \sum \Delta w_b$ and $w_{bk} = \sum \Delta w_{bk}$ from Table 1, then add $w_b d_a^{\mathrm{u}} + w_{bk} k_h$ to $D_{\mathrm{ann}}(\tau(\sigma))$ and $(w_b + w_{bk}) k_h$ to $C_{\mathrm{tp}}(\tau(\sigma), \{a, b\})$. (Because $w_{bk}$ multiplies $k_h$ rather than $d_a^{\mathrm{u}}$, every term remains bilinear in $(p, q)$.)

| Index $z_b$ | Condition (with $l_c := l_1 \wedge |z_l-b|=(2,0)$, $r_c := r_1 \wedge |z_r-a|=(2,0)$) | Target | Zero-sum weight over $C \supseteq \{a, b\}$ |
|---|---|---|---|
| $8$; $24$ | $m_4 > 0$; also $l_1 \wedge r_1$ | $w_b$ | $w_0^\beta - \beta_r$ |
| $10$ | $m_4 = m_l = m_r = 0$ | $w_b$ | $w_{\mathrm{ib}}(a, b)$ |
| $25$ | $m_4 = m_l = m_r = 0$ | $w_{bk}$ | $(a_+ - a_-) s_{\mathrm{fb}}(a, b) w_c(a, b)$ |
| $4$; $17$ | $m_4 = 0$, $(l_c \vee r_c)$, $l_1 \wedge r_1$ | $w_b$ | $w_0^\beta - G_3^\beta$; $w_{\mathrm{ib}}(a, b)$ |
| $3$; $16$ | $m_4 = 0$, $(l_c \vee r_c)$, $l_1 \ne r_1$, $d_{\mathrm{oth}} = 2$ | $w_b$ | $w_0^\beta - G_3^\beta$; $w_{\mathrm{out,col}} - G_3^\beta$ |
| $1, 2, 14$ | $m_4 = 0$, $(l_c \vee r_c)$, $l_1 \ne r_1$, $d_{\mathrm{oth}} \ne 2$ | $w_b$ | $w_0^\beta - G_3^\beta$, $w_{\mathrm{out,col}} - G_3^\beta$, $\mathbf{1}_{z \notin C}/3 - G_3^\beta$ |
| $15$ | same as $1, 2, 14$ ($\mathrm{rat} := a_+$ if $l_1$ else $a_-$) | $w_{bk}$ | $\mathrm{rat} \cdot (w_{\mathrm{out,col}} - G_3^\beta)$ |
| $11$; $18$ | $m_4 = 0$, $(l_c \vee r_c)$, $l_1 \ne r_1$, $(l_1 \wedge m_r=0) \vee (r_1 \wedge m_l=0)$ ($18$: $d_{\mathrm{oth}} \ge 3$) | $w_b$; $w_{bk}$ | $\mathbf{1}_{z \in C}(1 \text{ if } j_* = c_C \text{ else } -\frac{1}{2})$ ($18$: $\times \mathrm{rat}$) |
| $0$ | $m_4 = 0$, $(l_1 \vee r_1)$, $\neg(l_c \vee r_c)$ | $w_b$ | $w_0^\beta - G_3^\beta$ |
| $19$; $20$ | same as $0$, and $(l_1 \wedge m_r=0) \vee (r_1 \wedge m_l=0)$ | $w_b$; $w_{bk}$ | $\mathbf{1}_{z \notin C}/2 - G_3^\beta$ ($20$: $\times \mathrm{rat}$) |
| $12$; $13$ | same as $19$, $z \in C$ (dogleg $(z, j_*, i_*)$) | $w_b$ | $(1, -\frac{1}{2}, 0)$; $(0, \frac{1}{2}, -1)$ |
| $9$; $21$ | $m_4 = 0$, $l_1 \vee r_1$ | $w_b$ | $G_2^\beta - G_3^\beta$; $G_0^\beta - G_3^\beta$ |
| $5, 6$; $22, 23$ | $m_4 = 0$, $\neg(l_1 \vee r_1)$, $\mathrm{md} = 2$ ($5,22$: has $(1,1)$; $6,23$: else) | $w_b$ | $w_0^\beta - G_3^\beta$; $G_2^\beta - G_3^\beta$ |
| $7$ | $m_4 = 0$, $\neg(l_1 \vee r_1)$, $\max(m_l, m_r) > 0$, $\mathrm{md} \ne 2$ | $w_b$ | $w_0^\beta - G_3^\beta$ |

Here $z := z_l$ and $j_* := a$ if $l_1$, else $z_r$ and $b$; $d_{\mathrm{oth}} := d_r$ if $l_1$ else $d_l$; $\mathrm{md} := \min(d_l \text{ if } m_l > 0 \text{ else } 99,\, d_r \text{ if } m_r > 0 \text{ else } 99)$; and "has $(1,1)$" means $(m_l > 0 \wedge |z_l - a| = (1,1)) \vee (m_r > 0 \wedge |z_r - b| = (1,1))$. (In $19, 20$, $l_1 \implies m_l = 4 > 0$, so the two disjuncts are mutually exclusive.)

**Part 2 (Hops and blocked hops: base $G_7^\alpha$ and $z_a[0..35]$).** For each $0 \le m \le \ell - 1$, let $u = u_m$, $z_l = \mathrm{er}[m]$, $z_r = \mathrm{er}[m+2]$, and $w_r := w_\sigma / (\tilde g(z_l, u)\tilde g(u, z_r))$. For each $j \in C_0$ with $j \sim u$ and $j \notin \{z_l, z_r\}$, put $\alpha_{m, j} := G_7^\alpha(\mathrm{er}, u, j, m, m+2; C_0) \ge 0$, $c_1 := \frac{1}{2} w_r \tilde g(z_l, u) \tilde g(j, z_r)$, $c_2 := \frac{1}{2} w_r \tilde g(z_l, j) \tilde g(u, z_r)$, and $w'_\sigma := w_r \tilde g(z_l, j) \tilde g(j, z_r)$. Set
$$
\mathrm{cv}_w := \begin{cases} \frac{1}{2} c_0 w_\sigma \, \alpha_{m, j}, & j \in V(\sigma), \\ \frac{1}{2} c_0 (w_\sigma + w'_\sigma) \, \alpha_{m, j}, & j \notin V(\sigma), \end{cases}
$$
and $\mathrm{val} := (c_1 + c_2)\alpha_{m, j} - \mathrm{cv}_w + \Delta_a$, where $\Delta_a$ is summed from Table 2 (crucially, $\mathrm{cv}_w$ is pinned to $\alpha_{m, j} \ge 0$, not modified by $z_a$). Count $n_{11}, n_{20}$ among $z \in \{z_l, z_r\} \setminus \{*, \mathrm{far}\}$ with $\{d_1(z, u), d_1(z, j)\} = \{1, 2\}$ according to whether the farther vertex of $\{u, j\}$ is at $(1, 1)$ or $(2, 0)$ from $z$. Whenever a unique distinguished neighbor $z \in \{z_l, z_r\}$ is selected, let $n_* \in \{u, j\}$ be the unique vertex strictly closer to $z$ in $d_1$ (unique since $u \sim j$ implies $d_1(z, u) \equiv d_1(z, j) + 1 \pmod 2$), let $c_{\mathrm{near}}$ be whichever of $c_1, c_2$ pairs $z$ with $n_*$, and let $c_{\mathrm{far}}$ be the other; both are invariant under $u \leftrightarrow j$ and $z_l \leftrightarrow z_r$. Write $m_l := m_{33}(\{z_l, u, j\})$, $m_r := m_{33}(\{z_r, u, j\})$, $d_l := \min(d_1(z_l, u), d_1(z_l, j))$, $d_r := \min(d_1(z_r, u), d_1(z_r, j))$, and $\mathrm{md} := \min(d_l \text{ if } m_l > 0 \text{ else } 99,\, d_r \text{ if } m_r > 0 \text{ else } 99)$.

| Index $z_a$ | Condition | Factor | Zero-sum weight over $C \supseteq \{u, j\}$ |
|---|---|---|---|
| $0, 1, 2, 20, 34$ | $n_{11} = 1, n_{20} = 0$ | $c_{\mathrm{near}}$ | $\mathbf{1}_{z \notin C}/2, w_0^\alpha, G_3^\alpha, \mathbf{1}_{z \in C}/4, G_9^\alpha$ (each $- G_7^\alpha$) |
| $21$ | $n_{11} = 1, n_{20} = 0$ | $c_{\mathrm{near}}$ | $\mathbf{1}_{z \in C}(\frac{3}{4} \text{ if } n_* = c_C \text{ else } -\frac{1}{4})$ |
| $3, 4, 22$; $23$ | $n_{11} = 1, n_{20} = 0$ | $c_{\mathrm{far}}$ | $\mathbf{1}_{z \notin C}/2, w_0^\alpha, \mathbf{1}_{z \in C}/4$ (each $- G_7^\alpha$); $w_{\mathrm{ib}}(u, j)$ |
| $5, 6, 7, 19, 35$ | $n_{11} = 0, n_{20} = 1$ | $c_{\mathrm{near}}$ | $w_{\mathrm{out,col}}, w_0^\alpha, G_3^\alpha, \mathbf{1}_{z \in C}/3, G_9^\alpha$ (each $- G_7^\alpha$) |
| $25$ | $n_{11} = 0, n_{20} = 1$ | $c_{\mathrm{near}}$ | $\mathbf{1}_{z \in C}(1 \text{ if } n_* = c_C \text{ else } -\frac{1}{2})$ |
| $8, 9, 24$ | $n_{11} = 0, n_{20} = 1$ | $c_{\mathrm{far}}$ | $w_{\mathrm{out,col}}, \mathbf{1}_{z \notin C}/3, w_0^\alpha$ (each $- G_7^\alpha$) |
| $26$ | $n_{11}+n_{20}=1$, $m_{33}(\{z_l,u,j,z_r\}) > 0$ | $c_1 + c_2$ | $w_0^\alpha - G_7^\alpha$ |
| $27$ | $n_{11}+n_{20}=1$, $m_{33}(\{z_l,u,j,z_r\}) = 0$, $d_{\mathrm{oth}} = 2$ | $c_{\mathrm{near}}$ | $w_0^\alpha - G_7^\alpha$ |
| $10$ | $n_{11}+n_{20}=2$, or ($n_{11}+n_{20}=0$, $\mathrm{md}=2$, $l_2 \wedge r_2$) | $c_1 + c_2$ | $w_0^\alpha - G_7^\alpha$ |
| $28$; $29$ | $n_{11}+n_{20}=2$: $n_{20}=2$; $n_{20} < 2$ | $c_1 + c_2$ | $w_{\mathrm{ib}}(u, j)$; $w_0^\alpha - G_7^\alpha$ |
| $18$ | $n_{11}+n_{20}=0$, $m_l = m_r = 0$ | $c_1 + c_2$ | $w_{\mathrm{ib}}(u, j)$ |
| $11, 13$; $30, 31$ | $n_{11}+n_{20}=0$, $\mathrm{md}=2$, $l_2 \ne r_2$ ($11,30$: $|z-n_*|=(1,1)$; $13,31$: else) | $c_{\mathrm{near}}$ | $w_0^\alpha - G_7^\alpha$; $G_3^\alpha - G_7^\alpha$ |
| $12, 14$ | same as $11, 13$ | $c_{\mathrm{far}}$ | $w_0^\alpha - G_7^\alpha$ |
| $32$; $15$ | $n_{11}+n_{20}=0$, $\mathrm{md}=2$, $l_2 \ne r_2$ ($15$: $0 < m_3 < 6$) | $c_{\mathrm{far}}$ | $w_{\mathrm{ib}}(u, j)$; $\mathbf{1}_{z \notin C}/(6 - m_3) - G_7^\alpha$ |
| $16$ | $n_{11}+n_{20}=0$, $\max(m_l, m_r) > 0$, $\mathrm{md} \ne 2$ | $c_1 + c_2$ | $w_0^\alpha - G_7^\alpha$ |
| $17$; $33$ | same as $16$, $(m_l > 0) \ne (m_r > 0)$ ($33$: $0 < m_3 < 6$) | $c_{\mathrm{far}}$ | $w_0^\alpha - G_7^\alpha$; $\mathbf{1}_{z \notin C}/(6 - m_3) - G_7^\alpha$ |

Here $l_2 := (m_l > 0 \wedge d_l = 2)$, $r_2 := (m_r > 0 \wedge d_r = 2)$, $m_3 := m_{33}(\{z, u, j\})$, and in $z_a[27]$, $d_{\mathrm{oth}} := \min(d_1(z_{\mathrm{oth}}, u), d_1(z_{\mathrm{oth}}, j))$ for the other neighbor $z_{\mathrm{oth}}$ of $\{z_l, z_r\}$ ($99$ if $z_{\mathrm{oth}} \in \{*, \mathrm{far}\}$). If $j \in V(\sigma)$, add $\mathrm{val}$ to $D_{\mathrm{ann}}(\tau(\sigma))$. If $j \notin V(\sigma)$, add $\frac{1}{2}\mathrm{val}$ to $C_{\mathrm{hop}}(\{\tau(\sigma), \tau(\sigma_{m \leftarrow j})\}, \{u, j\})$ and $\frac{1}{2}\mathrm{cv}_w$ to $C_{\mathrm{cv}}(\{\tau(\sigma), \tau(\sigma_{m \leftarrow j})\}, \{u, j\})$ (equivalently, by $u \leftrightarrow j$ symmetry, add $\mathrm{val}$ and $\mathrm{cv}_w$ once when $u < j$).

**Part 3 (Short-range edge shifts: $\mathrm{ds}[0..8]$).** For each $0 \le m \le \ell - 1$ ($u = u_m$) and each of the two oriented choices $(z, o) \in \{(z_r, z_l), (z_l, z_r)\}$ with $z \notin \{*, \mathrm{far}\}$ and $z - u$ of type $k \in \{0, 1, 2\}$ corresponding to $K_{\mathrm{ds}} = ((1,1), (2,0), (2,1))$: let $J(u, z) := \{j \sim u : d_1(j, z) = d_1(u, z) - 1\}$ with weights $f(j) = \frac{1}{2}$ ($k = 0$, $|J| = 2$), $f(j) = 1$ ($k = 1$, $|J| = 1$), and $f(j) = h_L(j - z)/(h_L(1,1) + h_L(2,0))$ ($k = 2$, $|J| = 2$, one $(1,1)$ and one $(2,0)$), so $\sum_{j \in J(u, z)} f(j) = 1$. Set
$$
w_t := \sum_{j \in J(u, z) \cap C_0} f(j) \cdot \begin{cases} \beta_{\{o, u\}}, & j = o, \\ \alpha_{m, j}, & j \ne o, \end{cases}
\qquad
b_t := \mathbf{1}_{o \in C_0}\, \beta_{\{o, u\}} \quad (\text{when } o \sim u).
$$
Then $\sum_{C \ni u} w_t = 1$ and (when $o \sim u$) $\sum_{C \ni u} b_t = 1$. Add $\frac{w_\sigma}{4 \tilde g(u, z)} \bigl[\mathrm{ds}_k w_t + \mathbf{1}_{o \sim u}(\mathrm{ds}_{3+k} + \mathrm{ds}_{6+k}\mathbf{1}_{m_{33}(\{o,u,z\})=0})(b_t - w_t)\bigr]$ to $D_{\mathrm{ann}}(\tau(\sigma))$. (Note $\mathrm{ds}_6 = 0$, and summing both endpoints of an edge $\{u, z\}$ gives $\frac{1}{2} \mathrm{ds}_k w(\pi) / h_L(z - u)$.)

**Part 4 (Zero-sum diagonal lending: $\eta[0..87]$ and $z_l[0..23]$).** For each $0 \le m \le \ell - 1$ ($u = u_m$, $z_l = \mathrm{er}[m]$, $z_r = \mathrm{er}[m+2]$):
- *(4a) Adjacent-pair lending (`add_pair`).* For each side $(x', y', z_o)$ with $x' \sim u$ — namely $(z_l, z_r, \mathrm{er}[m-1])$ when $z_l \sim u$ and $(z_r, z_l, \mathrm{er}[m+3])$ when $z_r \sim u$ (note $z_o$ is only read when $x' \in C_0$, so $m \ge 1$ resp. $m \le \ell - 2$) — put $\beta_{x'u} := \mathbf{1}_{x' \in C_0} \beta_{\{x', u\}}$, $\mathrm{cls} := \mathrm{lend\_cls}(u, y')$, $y_1 := (y' \sim u)$, $y_{\mathrm{col}} := y_1 \wedge |x' - y'| = (2,0)$, $y_{\mathrm{dg}} := y_1 \wedge |x' - y'| = (1,1)$, $v := u - x'$, $w := u + v$, $d_{1y} := d_1(u, y')$, $d_{1o} := d_1(x', z_o)$, $d_{\infty y} := |y' - u|_\infty$, $d_{\infty o} := |z_o - x'|_\infty$ ($99$ for $*, \mathrm{far}$), and add $k_h$ times the entries of Table 3 to $D_{\mathrm{ann}}(\tau(\sigma))$. (Note $\eta_7 = \eta_{13} = 0$ and $\eta_9 = \eta_8, \eta_{53} = \eta_{14}$ are unused because $\mathrm{cls} \notin \{7, 9\}$.)

| Index | Condition | Zero-sum weight over $C \ni u$ (or $C \supseteq \{x', u\}$ when $x' \in C_0$) |
|---|---|---|
| $\eta_c$ ($c \in \{0..6, 8, 10\}$) | $\mathrm{cls} = c$ | $\rho_{\mathrm{lend}} - \beta_{x'u}$ |
| $\eta_{11}$; $\eta_{12}$; $\eta_{44}$ | $\mathrm{cls} \in \{0,1,2\}$; $\{4,5,6\}$; $\{3\}$ | $\rho_{\mathrm{out}}(x', u) - \beta_{x'u}$ |
| $\eta_{14}$; $\eta_{54}$ | $\mathrm{cls} = 8$; $\mathrm{cls} = 10$ | $\mathbf{1}_{x' \notin C}/3 - \beta_{x'u}$ |
| $\eta_{20}$; $\eta_{61}$; $\eta_{62}$ | $\mathrm{cls} = 0$, $y' - u = 2v$ | $\rho_{\mathrm{lend}} - \beta_{x'u}$; $\mathbf{1}_{y' \in C}/3 - \beta_{x'u}$; $\mathbf{1}_{x' \in C} s_{\mathrm{fb}}(x', u) w_c(x', u)$ |
| $\eta_{45}$ | $\mathrm{cls} = 0$, $y' - u \ne 2v$ | $\rho_{\mathrm{lend}} - \beta_{x'u}$ |
| $\eta_{64}, \eta_{65}, \eta_{66}, \eta_{67}$ | $\mathrm{cls} \in \{1, 2\}$, $m_{33}(\{x',u,y'\}) = 0$ ($64,65$) / $>0$ ($66,67$) | $\rho_{\mathrm{lend}} - \beta_{x'u}$ |
| $\eta_{21}$; $\eta_{68}$ | $\mathrm{cls} = 4$ ($21$: $y' - u = 3v$) | $\rho_{\mathrm{lend}} - \beta_{x'u}$; $\mathbf{1}_{t \in C}/3 - \beta_{x'u}$ ($t = u + \mathrm{clamp}_2(y'-u)$) |
| $\eta_{69}, \eta_{70}$ | $\mathrm{cls} = 5, 6$, $m_{33}(\{x', u, t\}) = 0$ | $\rho_{\mathrm{lend}} - \beta_{x'u}$ |
| $\eta_{48}, \eta_{49}$; $\eta_{50}$ | $\mathrm{cls} = 8$, $w \in C_0$ | $\frac{\tilde g(w, y')}{\tilde g(u, y')} \mathrm{sgn} \cdot (w_{\mathrm{mid}}, \frac{1}{3})$; $\sum_{s_p=\pm 1} \mathbf{1}_{w_p \in C} w_{tp} \frac{\tilde g(w_p, y')}{\tilde g(u, y')}$ |
| $\eta_{51}, z_l[9]$; $z_l[10]$ | $\mathrm{cls} \in \{4, 5, 6\}$, $w \in C_0$ | same as $\eta_{48}, \eta_{49}$; $\eta_{50}$ |
| $\eta_{52}$; $z_l[11]$ | $\mathrm{cls} \in \{0, 1, 2\}$; $\mathrm{cls} = 10$ ($w \in C_0$) | $\frac{\tilde g(w, y')}{\tilde g(u, y')} \mathrm{sgn} \cdot w_{\mathrm{mid}}$; $\mathrm{sgn} \cdot w_{\mathrm{mid}}$ |
| $\eta_{15}$; $z_l[17]$; $z_l[18]$ | $y_1$; $y_{\mathrm{col}}$; $y_{\mathrm{col}}$ | $\rho_{\mathrm{out}}(x', u) - \beta_{x'u}$; $\rho_{\mathrm{out}}(x', u) - \beta_{x'u}$; $\mathbf{1}_{x' \notin C}/3 - \beta_{x'u}$ |
| $\eta_{16..19, 23, 59, 60, 80}$ | $x' \in C_0$: $y_1$ ($16$); $\mathrm{cls}=3$ ($17$); $\mathrm{cls}\in\{0,1,2\}$ ($18$); $\mathrm{cls}=0$ ($23$); $\mathrm{cls}\ge 4$ ($19$), plus $d_{\infty o} \ge 3, =1, =2$ ($59,60,80$) | $\frac{1}{6} - \beta_{x'u}$ |
| $\eta_{72..74, 79, 85..87}$ | $x' \in C_0$: $m_{33}(\{z_o,x',u,y'\})>0$ ($72$), with $d_{1y}=d_{1o}=1$ ($73$) or $\{d_{1y},d_{1o}\}=\{1,2\}$ ($74$); $d_{\infty y}, d_{\infty o} \le 2$ ($79$); $d_{1y}=1, d_{1o}=2$ ($85$); $d_{1y}=2, d_{\infty o}\ge 3$ ($86$); $y_{\mathrm{dg}}, d_{1o}=1$ ($87$) | $\frac{1}{6} - \beta_{x'u}$ |
| $\eta_{63}$; $\eta_{25, 26, 27}$ | $x' \in C_0$, $\mathrm{cls} \in \{0..3\}$ ($25$: $3$; $26$: $0$; $27$: $1,2$; $0 < m_3 := m_{33}(\{x',u,y'\}) < 6$) | $w_{\mathrm{ib}}(x', u)$; $\mathbf{1}_{y' \notin C}/(6 - m_3) - \beta_{x'u}$ |
| $\eta_{22, 46, 56..58, 81..84}$ | $x' \in C_0$, $y_{\mathrm{col}}$: all ($22$); $d_{\infty o}\ge 2$ ($46$); $d_{\infty o}=2, 3$ ($56,57$); $z_o=*$ ($58$); $z_o - x' = -3v, -2v$ ($81,82$); $d_{1o}=1$ ($83$); $d_{1o}=2$ with $z_o - x' \ne -2v$ ($84$) | $\mathbf{1}_{y' \notin C} w_c(x', u) - \beta_{x'u}$ |
| $\eta_{47}$ | $x' \in C_0$, $y_{\mathrm{col}}$ | $\mathbf{1}_{y' \notin C}/3 - \beta_{x'u}$ |
| $\eta_{55}, z_l[7]$; $z_l[6]$ | $x' \in C_0$, $y_{\mathrm{col}}$, $d_{\infty o} \ge 2$ ($z_l[7]$: $d_{\infty o} \in \{2, 3\}$) | $\frac{\tilde g(u, z_o)}{\tilde g(x', z_o)} (\mathbf{1}_{y' \notin C} w_c(x', u) - \beta_{x'u})$; $\frac{\tilde g(u, z_o)}{\tilde g(x', z_o)} (\mathbf{1}_{y' \notin C}/3 - \beta_{x'u})$ |
| $z_l[14]$; $z_l[19]$ | $x' \in C_0$, $y_{\mathrm{col}}$: $y' \in C_0$; $y' \notin C_0$ | $1$ if $u = c_C$ else $-\frac{1}{2}$; $1$ if $\mathrm{hc}(x', u)$ else $-\frac{1}{2}$ |
| $\eta_{24}, \eta_{71}$; $z_l[8]$ | $x' \in C_0$, $y_{\mathrm{dg}}$ ($71, z_l[8]$: $d_{\infty o} \ge 2$) | $\mathbf{1}_{y' \notin C}/2 - \beta_{x'u}$ ($z_l[8]$: $\times \frac{\tilde g(u, z_o)}{\tilde g(x', z_o)}$) |
| $z_l[15]$ | $x' \in C_0$, $y_{\mathrm{dg}}$, $y' \in C_0$ | $(1, -\frac{1}{2}, 0)$ on dogleg $(x', u, y')$ |
| $z_l[0, 1]$; $z_l[4]$; $z_l[5]$ | $x' \in C_0$: $\mathrm{cls} \ge 8$; $\mathrm{cls} \in \{4,5,6\}$; $\mathrm{cls} \in \{1,2,3\}$ | $s_{\mathrm{fb}}(x', u) \cdot (\frac{1}{3}, w_c)$; $s_{\mathrm{fb}} w_c$; $s_{\mathrm{fb}} w_c$ |
| $z_l[2, 3, 16]$ | $x' \in C_0$, $\mathrm{cls} \ge 4$ | $\frac{\tilde g(x', y')}{\tilde g(u, y')} \cdot (s_{\mathrm{fb}} w_c,\, s_{\mathrm{fb}}/3,\, w_{\mathrm{ib}}(x', u))$ |

- *(4b) Distance-$2$ lending (`add_d2`, $\eta_{36..43}$).* For each side $(x', y') \in \{(z_l, z_r), (z_r, z_l)\}$ with $d_1(x', u) = 2$ and $\mathrm{cls} = \mathrm{lend\_cls}(u, y') \ge 0$, set $\mathrm{off} := 36$, $\mathrm{src} := \mathbf{1}_{x' \in C}/4$, $r_{\mathrm{out}} := \mathbf{1}_{x' \notin C}/5$ if $|x' - u| = (1, 1)$ ($4$ of $9$ boxes contain $x'$, $5$ exclude it), and $\mathrm{off} := 40$, $\mathrm{src} := \mathbf{1}_{x' \in C}/3$, $r_{\mathrm{out}} := \mathbf{1}_{x' \notin C}/6$ if $|x' - u| = (2, 0)$ ($3$ contain, $6$ exclude). Add $\frac{w_\sigma}{2 h_L(x' - u)}$ times: $\eta_{\mathrm{off}}(\rho_{\mathrm{lend}} - \mathrm{src})$ for $\mathrm{cls} \in \{0,1,2\}$; $\eta_{\mathrm{off}+1}(\rho' - \mathrm{src})$ for $\mathrm{cls} = 3$ (where for $(1,1)$, $\rho' := \mathbf{1}_{x', y' \in C}/m_3$ when $m_3 = m_{33}(\{x', u, y'\}) > 0$ and skipped when $m_3 = 0$; for $(2,0)$, $\rho' := \rho_{\mathrm{lend}}$); $\eta_{\mathrm{off}+2}(\rho_{\mathrm{lend}} - \mathrm{src})$ for $\mathrm{cls} \in \{4,5,6\}$; and $\eta_{\mathrm{off}+3}(r_{\mathrm{out}} - \mathrm{src})$ for $\mathrm{cls} \ge 8$.
- *(4c) Onsite and directional lending ($\eta_{28..31, 34, 35, 75..78}$, $z_l[20..23]$).* Writing $d_{1l}, d_{1r}$ and $d_{\infty l}, d_{\infty r}$ for the $\ell^1$ and $\ell^\infty$ distances from $u$ to $z_l, z_r$ ($99$ for $*, \mathrm{far}$), add $w_\sigma (c_c v_{\mathrm{cor}} + c_e v_{\mathrm{edg}})$ where $(c_c, c_e)$ sums $(\eta_{30}, \eta_{31})$ always, $(\eta_{34}, \eta_{35})$ if $d_{\infty l}, d_{\infty r} \ge 2$, $(\eta_{28}, \eta_{29})$ if $d_{\infty l}, d_{\infty r} \ge 3$, $(\eta_{75}, \eta_{76})$ if $d_{1l}, d_{1r} \ge 2$, and $(\eta_{77}, \eta_{78})$ if $d_{1l} = d_{1r} = 1$. For each $j \in C_0$ with $j \sim u$: if $j \ne z_r$, add $w_\sigma \frac{\tilde g(j, z_r)}{\tilde g(u, z_r)} [(z_l[20] + z_l[22]\mathbf{1}_{d_{1l}=1}) w_{\mathrm{ib}}(u, j) + (z_l[21] + z_l[23]\mathbf{1}_{d_{1l}=1}) s_{\mathrm{fb}}(u, j)/3]$; and symmetrically with $z_l \leftrightarrow z_r$ if $j \ne z_l$.

### 5.4. Box operators, endpoint assignment, and the global decomposition

Given $(D_{\mathrm{ann}}, C_{\mathrm{hop}}, C_{\mathrm{cv}}, C_{\mathrm{tp}})$ and any hopping array $H_{\mathrm{hop}} \in \{C_{\mathrm{hop}}, C_{\mathrm{hop}} + C_{\mathrm{cv}}\}$, define the Hermitian operator on $\mathcal{F}_{q_s}(C_0) := \bigoplus_{\tau \in \mathcal{C}_{q_s}(C_0)} P_\tau^{C_0} \mathcal{F}(C_0)$:
\begin{align*}
\mathcal{O}(D_{\mathrm{ann}}, H_{\mathrm{hop}}, C_{\mathrm{tp}})
&:= \sum_{\tau \in \mathcal{C}_{q_s}(C_0)} D_{\mathrm{ann}}(\tau) P_\tau^{C_0}
+ \sum_{\{\tau, \tau'\}, e} H_{\mathrm{hop}}(\{\tau, \tau'\}, e)\bigl(P_\tau^{C_0} + P_{\tau'}^{C_0} - P_\tau^{C_0} T_e P_{\tau'}^{C_0} - P_{\tau'}^{C_0} T_e P_\tau^{C_0}\bigr) \\
&\quad - \sum_{\tau, e} C_{\mathrm{tp}}(\tau, e)\bigl(P_\tau^{C_0} T_e P_{\tau_{\setminus e}}^{C_0} + P_{\tau_{\setminus e}}^{C_0} T_e P_\tau^{C_0}\bigr),
\end{align*}
where the second sum runs over unordered hop-connected pairs $\{\tau, \tau'\}$ on $e \in E(C_0)$ and the third over $\tau \in \mathcal{C}_{q_s}(C_0)$ and $e \in E(C_0)$ having one doublon and one holon in $\tau$ (with $\tau_{\setminus e}$ removing both). Write $Q'_{q_s} := \mathcal{O}(D_{\mathrm{ann}}, C_{\mathrm{hop}}, C_{\mathrm{tp}})$ and $Q^0_{q_s} := \mathcal{O}(D_{\mathrm{ann}}, C_{\mathrm{hop}} + C_{\mathrm{cv}}, C_{\mathrm{tp}})$.

For an actual endpoint $z \in (\Lambda_L \setminus C_o) \cup \{*\}$ of a box $C_o$, assign its descriptor $\hat z$, vector $p(z) \in (0, \infty)^9$, and exit vector $\mathrm{ex}(z) \in \mathbb{R}^9$:
- if $z = *$: $\hat z := *$, $p_u := 1$, $\mathrm{ex}_u := \lambda_s(u)$;
- if $z \in [o + \mathcal{N}_3]$ with unique lift $\tilde z \in \mathcal{N}_3$: $\hat z := \tilde z$, $p_u := h_L([o + \tilde z - (o + u)]) = h_L([\tilde z - u])$, $\mathrm{ex}_u := \mathrm{pen}(\tilde z, u)$;
- otherwise ($d_\infty(z, C_o) \ge 4$): $\hat z := \mathrm{far}$, $p_u := h_L(z - [o + u])$, $\mathrm{ex}_u := \sum_{j \in C_0} \lambda(u, j) p_j$.

For $q_s = 0$ and $(\hat x, p), (\hat y, q)$ (not both $*$), define
$$
r_0(\hat x, p; \hat y, q) := \begin{cases}
p_{\mathrm{nn}}(\hat x, \hat y), & \hat x, \hat y \in \mathcal{N}_3, \\
\mathrm{pqs}(\hat x) \;\; (\text{resp. } \mathrm{pqs}(\hat y)), & \hat x \in \mathcal{N}_3,\, \hat y = * \;\; (\text{resp. } \hat y \in \mathcal{N}_3,\, \hat x = *), \\
\sum_{u \in C_0} \mathrm{pq}(\hat x, u) q_u \;\; (\text{resp. } \sum_{u \in C_0} \mathrm{pq}(\hat y, u) p_u), & \hat x \in \mathcal{N}_3,\, \hat y = \mathrm{far} \;\; (\text{resp. } \hat y \in \mathcal{N}_3,\, \hat x = \mathrm{far}), \\
\sum_{j \in C_0} \mu_s(j) p_j \;\; (\text{resp. } \sum_{j \in C_0} \mu_s(j) q_j), & \hat x = \mathrm{far},\, \hat y = * \;\; (\text{resp. } \hat y = \mathrm{far},\, \hat x = *), \\
\sum_{j, i \in C_0} \mu(j, i) p_j q_i, & \hat x = \hat y = \mathrm{far}.
\end{cases}
$$

Define the $D_4$-symmetric Riccati kernels on $\mathbb{Z}^2$ (for any $D_4$-symmetric $f \in \ell^1(\mathbb{Z}^2)$ with $f(0) = 0$):
\begin{align*}
b_m(v) &:= \mathbf{1}_{v \in \mathcal{E}} + \sum_{k=0}^2 \mathrm{ds}_k \mathbf{1}_{v \in D_4 K_{\mathrm{ds}, k}} + \sum_{k=0}^4 \mathrm{pin}_k \mathbf{1}_{v \in D_4 K_{\mathrm{in}, k}} + 2 \sum_{\substack{p \in \mathcal{N}_3,\, u \in C_0 \\ p - u = v}} \mathrm{pen}(p, u) + \sum_{\substack{x, y \in \mathcal{N}_3,\, x \ne y \\ y - x = v}} p_{\mathrm{nn}}(x, y), \\
M_{\mathrm{lin}}(v; f) &:= 2 \sum_{p \in \mathcal{N}_3} \sum_{u \in C_0} \mathrm{pq}(p, u) \mathbf{1}_{p + v \notin E_3} f(u - p - v)
+ 2 \sum_{u, j \in C_0} \lambda(u, j) \mathbf{1}_{u - v \notin E_3} f(j - u + v), \\
M_\mu(v; f) &:= \sum_{j, i \in C_0} \mu(j, i) \sum_{x \in \mathbb{Z}^2} \mathbf{1}_{x \notin E_3} \mathbf{1}_{x + v \notin E_3} f(x - j) f(x + v - i).
\end{align*}
Note $b_m(0) = 0$ and $\operatorname{supp}(b_m) \subseteq [-8, 8]^2$. On $\Lambda_L$, define $b_{m, L}(v)$, $M_{\mathrm{lin}, L}(v; h_L)$, and $M_{\mu, L}(v; h_L)$ by the same formulas with coordinates in $\Lambda_L$ and $E_3$ replaced by $[E_3]$, and define
$$
S_L := \sum_{p \in \mathcal{N}_3} \mathrm{pqs}(p) + \sum_{u \in C_0} \lambda_s(u) + \sum_{j \in C_0} \mu_s(j) \sum_{x \in \Lambda_L \setminus [E_3]} h_L(x - [j]).
$$

For each $b \in C_0$, call a box pair $(Q^0_{q_s}, Q'_{q_s})$ *admissible* if
$$
Q^0_{q_s} \ge 0 \qquad \text{and (unless } \hat x = \hat y = *\text{)} \qquad P_b^{\mathrm{s}} Q'_{q_s} P_b^{\mathrm{s}} \ge 0 \quad \text{for all } b \in C_0. \tag{A}
$$
Observe that since $C_{\mathrm{cv}} \ge 0$ and $\|P_\tau^{C_0} T_e P_{\tau'}^{C_0}\| \le 1$ (Lemma 2), we have $P_\tau^{C_0} + P_{\tau'}^{C_0} - P_\tau^{C_0} T_e P_{\tau'}^{C_0} - P_{\tau'}^{C_0} T_e P_\tau^{C_0} \ge 0$, hence $Q^0_{q_s} \ge Q'_{q_s}$. Therefore the single inequality $Q'_{q_s} \ge 0$ implies (A) immediately.

**Lemma 9 (Global $3 \times 3$ subpath decomposition and two-case $B$-reduction).** *Let $L \ge 20$ be even, and suppose that for every $q_s \in \{0, 1\}$ and every pair of actual endpoints $x, y \in (\Lambda_L \setminus C_0) \cup \{*\}$ (with $x \ne y$ if $x, y \ne *$, and $(q_s, x, y) \ne (0, *, *)$), the box pair $(Q^0_{q_s}, Q'_{q_s})$ at $(\hat x, p(x), \mathrm{ex}(x); \hat y, p(y), \mathrm{ex}(y); r_0)$ satisfies (A). Suppose also that with $U_{\mathrm{tot}, 0} := 12 + 8 c_0$,*
$$
2(K_L h_L)(v) + b_{m, L}(v) + M_{\mathrm{lin}, L}(v; h_L) + M_{\mu, L}(v; h_L) \le U_{\mathrm{tot}, 0}\, h_L(v) \qquad \forall v \in \Lambda_L \setminus \{0\}. \tag{R}
$$
*Then for every $U \ge 12$ such that Lemma 5(3) holds with $v_{\mathrm{dim}} = v_{\mathrm{need}}(U) := \max\bigl(0,\, v_0 - (U_{\mathrm{tot}}(U) - U_{\mathrm{tot}, 0})\bigr)$ (where $U_{\mathrm{tot}}(U) := U + 8 c_*(U) \ge U_{\mathrm{tot}, 0}$ and $c_*(U) \le c_0$), we have*
$$
\delta_+^{(L)}(U) \ge \frac{1}{2} U_{\mathrm{tot}}(U) - 4 - S_L.
$$

*Proof.* Fix $\Psi \in \mathcal{H}_{V+1}$ and $c \in \mathcal{C}_0$, and write $\xi = \xi^{(c)}$. For every $\pi = (z_0, \dots, z_{2k}) \subseteq \Lambda_c$, Lemma 5(3), $c_*(U) \le c_0$, $v_{\mathrm{need}}(U) \ge 0$, $0 \le f_{\mathrm{match}}(\pi) \le \nu(V(\pi)) \le k$, and $U_{\mathrm{tot}}(U) - U_{\mathrm{tot}, 0} \ge v_0 - v_{\mathrm{need}}(U) \ge 0$ give
\begin{align*}
\frac{U}{2}(2k+1) + v_U(V(\pi))
&\ge \frac{1}{2} U_{\mathrm{tot}}(U) + k U_{\mathrm{tot}}(U) - c_0 |E(V(\pi), V(\pi))| + v_{\mathrm{need}}(U) f_{\mathrm{match}}(\pi) \\
&\ge \frac{1}{2} U_{\mathrm{tot}}(U) + k U_{\mathrm{tot}, 0} - c_0 |E(V(\pi), V(\pi))| + v_0 f_{\mathrm{match}}(\pi).
\end{align*}
Applying (R) to each of the $2k$ edge displacements $e_r := z_r - z_{r-1} \ne 0$ (multiplied by $\frac{1}{2 h_L(e_r)}$) yields $\mathcal{Q}_c(\xi) - (\frac{1}{2} U_{\mathrm{tot}}(U) - 4 - S_L) \sum_{\pi \subseteq \Lambda_c} w(\pi) \|\xi_\pi\|^2 \ge \mathcal{R}_c(\xi)$, where
$$
\mathcal{R}_c(\xi) := \sum_{\pi \subseteq \Lambda_c} w(\pi) \Bigl[4 + S_L + \sum_{r=1}^{2k} \frac{2(K_L h_L)(e_r) + b_{m,L}(e_r) + M_{\mathrm{lin},L}(e_r; h_L) + M_{\mu,L}(e_r; h_L)}{2 h_L(e_r)} - c_0 |E(V(\pi), V(\pi))| + v_0 f_{\mathrm{match}}(\pi)\Bigr] \|\xi_\pi\|^2 - \mathcal{T}_0 - \mathcal{T}_\pm,
$$
with $\mathcal{T}_0, \mathcal{T}_\pm$ the hop and pair sums of Lemma 7.

*Step 1: Exact partition of $\mathcal{R}_c(\xi)$ over boxes and subpaths.* For each $o \in \Lambda_L$ and $\pi \subseteq \Lambda_c$, let $-1 = i_0 < i_1 < \dots < i_s = 2k + 1$ be all indices with $z_i \notin C_o$. Each slot $t \in \{0, \dots, s - 1\}$ splits $\hat\pi$ into an *exterior context* $\gamma = ((z_{-1}, \dots, z_{i_t}), (z_{i_{t+1}}, \dots, z_{2k+1}))$ (with endpoints $x = z_{i_t}, y = z_{i_{t+1}} \notin C_o$, $x \ne y$ if both lie in $\Lambda_L$) and a *subpath* $\sigma = (z_{i_t+1}, \dots, z_{i_{t+1}-1})$ of length $\ell = i_{t+1} - i_t - 1 \ge 0$ in $C_o \setminus B(\gamma)$, where $B(\gamma) := B_p(\gamma) \sqcup B_c$, $B_p(\gamma) := V(\gamma) \cap C_o$, and $B_c := \operatorname{supp}(c) \cap C_o$. (If $x = y = *$, then $s = 1$, $\ell = 2k + 1$ is odd, and $B_p(\gamma) = \emptyset$.) Put $w_{\mathrm{out}}(\gamma) := (\prod_{r=0}^{i_t} g(z_{r-1}, z_r))(\prod_{r=i_{t+1}+1}^{2k+1} g(z_{r-1}, z_r)) > 0$, so $w(\pi) = w_{\mathrm{out}}(\gamma) w_\sigma$ for $\ell \ge 1$ and $w_{\mathrm{out}}(\gamma) = w(\pi) / g(x, y)$ for $\ell = 0$.

For each $(o, \gamma)$, define the exact restricted box operator $Q_{C_o, \gamma}^{\mathrm{ex}}$ on $\mathcal{F}(C_o \setminus B(\gamma))$ by running Parts 0–4 over all subpaths $\sigma$ in $C_o \setminus B(\gamma)$ of the parity fixed by $\gamma$, keeping $C_{\mathrm{hop}} + C_{\mathrm{cv}}$ on unblocked hops $j \in C_o \setminus (B(\gamma) \cup V(\sigma))$, adding $(c_1 + c_2)\alpha_{m, j} + \Delta_a$ to the diagonal when $j \in B_c$, and adding $(c_1 + c_2)\alpha_{m, j} + \Delta_a - \frac{1}{2} c_0 w_\sigma \alpha_{m, j}$ to the diagonal when $j \in B_p(\gamma)$. Because $L \ge 20$, every predicate in Parts 1–4 reads only distances $\le 3$ from a site of $C_o$ (or $z = *$), so replacing any endpoint with $d_\infty(\cdot, C_o) \ge 4$ by $\mathrm{far}$ reproduces the exact global predicate on $\hat\pi$ (and `grow_fn` reproduces $G_b$ by Lemma 8(3)). Moreover, every ratio $\tilde g(s, z')/\tilde g(s', z')$ in Parts 1–4 equals $g(s, z')/g(s', z')$, independent of $o$. Summing over $o \in \Lambda_L$ and all slots $t$ of $\pi$:
- By $4$-regularity and evenness of $h_L$, $\sum_{m=0}^{2k} \sum_{j \sim z_m} \kappa(\pi, m, j) = w(\pi)\bigl(4 + \sum_{r=1}^{2k} (K_L h_L)(e_r)/h_L(e_r)\bigr)$. Terms with $j \in \{z_{m-1}, z_{m+1}\}$ pair up on each $r \in E_{\mathrm{path}}(\pi)$ to $\frac{1}{2} w(\pi)(a_- + a_+)$ (since $h_L(0) = 0$) and are recovered by $\sum_o w_b = 1$ in Part 1, together with $\frac{1}{2} w(\pi) K_L(e_r)/h_L(e_r)$, $-c_0 |E_{\mathrm{path}}(\pi)|$, and $v_0 f_{\mathrm{match}}(\pi)$ (while $\sum_o w_{bk} = 0$). Terms with $j \notin \{z_{m-1}, z_{m+1}\}$ (whether $j \in V(\sigma)$, $j \in B_p$, $j \in B_c$, or $j \in \Lambda_c \setminus V(\pi)$) are recovered by $\sum_o \alpha_{m, j} = 1$ and $\sum_o \Delta_a = 0$ in Part 2; each non-path edge $\{z_m, z_n\} \in E(V(\pi), V(\pi))$ ($|m - n| \ge 2$) receives $-\frac{1}{2} c_0 w(\pi)$ from $(m, z_n)$ and $-\frac{1}{2} c_0 w(\pi)$ from $(n, z_m)$, summing to $-c_0 w(\pi)$.
- Off-diagonally, every unblocked hop $(z_m \to j)$ ($j \in \Lambda_c \setminus V(\pi)$) preserves $\gamma$ for each of the $6$ boxes $C_o \supseteq \{z_m, j\}$ and sums to $\kappa(\pi, m, j)$ (since $\sum_o \alpha_{m, j} = 1$ and $\sum_o \Delta_a = 0$); every pair deletion $(z_{r-1}, z_r)$ ($r \in E_{\mathrm{path}}(\pi)$) preserves $\gamma$ for each $C_o \supseteq \{z_{r-1}, z_r\}$ (including $\ell = 2 \to 0$) and sums to $\frac{1}{2} w(\pi)/h_{L,1}$ (since $\sum_o (w_b + w_{bk}) = 1$).
- All zero-sum channels in Parts 1, 3, and 4 sum to $0$ over $o \in \Lambda_L$ by Section 5.3; `pin` sums to $\frac{1}{2} \mathrm{pin}_{i_k} w(\pi)/h_L(e_r)$ and $\mathrm{ds}_{0,1,2}$ sums (from both endpoints) to $\frac{1}{2} \mathrm{ds}_k w(\pi)/h_L(e_r)$.
- For each internal edge $(z_{r-1}, z_r)$ with $v = z_r - z_{r-1} \ne 0$: boxes with $z_{r-1} \notin C_o, z_r \in C_o$ and boxes with $z_{r-1} \in C_o, z_r \notin C_o$ each contribute $\frac{1}{2} \mathrm{pen}$ (when the outside site is in $[o + \mathcal{N}_3]$) or $\frac{1}{2} \sum_j \lambda(u, j) h_L(\cdot)$ (when outside $[o + E_3]$), combining by $D_4$ symmetry and evenness of $h_L$ to the `pen` term of $\frac{1}{2} b_{m,L}(v)$ and the $\lambda$ term of $\frac{1}{2} M_{\mathrm{lin},L}(v; h_L)$. Boxes with both $z_{r-1}, z_r \notin C_o$ give an $\ell = 0$ slot contributing $\frac{1}{2} r_0 / h_L(v)$, summing over $o$ to the $p_{\mathrm{nn}}$ term of $\frac{1}{2} b_{m,L}(v)$, the $\mathrm{pq}$ term of $\frac{1}{2} M_{\mathrm{lin},L}(v; h_L)$ (two symmetric terms $\hat x \in \mathcal{N}_3$ and $\hat y \in \mathcal{N}_3$), and $\frac{1}{2} M_{\mu, L}(v; h_L)$.
- For each of the two boundary edges $(*, z_0)$ and $(z_{2k}, *)$ (including $k = 0$, where $z_0 = z_{2k}$): boxes with the endpoint in $C_o$ give $\frac{1}{2}\sum_{u \in C_0} \lambda_s(u)$, boxes with it in $[o + \mathcal{N}_3]$ give $\frac{1}{2}\sum_{p \in \mathcal{N}_3} \mathrm{pqs}(p)$, and boxes with it outside $[o + E_3]$ give $\frac{1}{2}\sum_{j \in C_0} \mu_s(j) \sum_{x \notin [E_3]} h_L(x - [j])$. Adding both ends gives $S_L$.

Hence, setting $\Phi_{c, \gamma} := \sum_{\tau \in \mathcal{C}_q(C_o \setminus B(\gamma))} \xi_{S(\gamma) \cup \tau}$ (pairwise orthogonal summands, where $q \in \{-1, 0, +1\}$ is the subpath charge fixed by $\gamma$), we obtain
$$
\mathcal{R}_c(\xi) = \sum_{o \in \Lambda_L} \sum_\gamma w_{\mathrm{out}}(\gamma)\, \langle \Phi_{c, \gamma} | Q_{C_o, \gamma}^{\mathrm{ex}} | \Phi_{c, \gamma} \rangle.
$$

*Step 2: Parity, graded tensor product, and two-case $B$-reduction.* Fix $(o, \gamma)$, translate $C_o$ to $C_0$, and write $B = B_p \sqcup B_c \subseteq C_0$. Because $Q_{C_o, \gamma}^{\mathrm{ex}}$ is an even polynomial in the fermion operators of $C_0 \setminus B$ (built solely from $P_\tau^{C_0 \setminus B}$ and $T_e$ for $e \subseteq C_0 \setminus B$), ordering the modes of $C_0 \setminus B$ before all remaining modes of $\Lambda_L$ identifies it with $Q_{C_0, \gamma}^{\mathrm{ex}} \otimes I$, so it suffices to prove $Q_{C_0, \gamma}^{\mathrm{ex}} \ge 0$ on $\mathcal{F}(C_0 \setminus B)$. If the first index $i_t + 1$ of $\sigma$ is odd with $\ell$ odd ($q = -1$, $h$-first) or even with $\ell$ even ($q = 0$, $d$-first), conjugating by $\mathcal{W}_{C_0 \setminus B}$ (Lemma 1) exchanges $D_\tau \leftrightarrow H_\tau$ and fixes every $T_e$, reducing to the canonical sector $q_s = \ell \bmod 2 \in \{0, 1\}$ ($d$-first for $q_s = 1$, $h$-first for $q_s = 0$).

Put $P_B^{\mathrm{s}} := \prod_{b \in B} P_b^{\mathrm{s}}$ on $\mathcal{F}(C_0)$. Again ordering the modes of $C_0 \setminus B$ before those of $B$, on the range of $P_B^{\mathrm{s}}$ every operator $P_\tau^{C_0}$ ($\operatorname{supp}(\tau) \subseteq C_0 \setminus B$) equals $P_\tau^{C_0 \setminus B} \otimes P_B^{\mathrm{s}}$, and every $T_e$ touching $B$ is annihilated by $P_B^{\mathrm{s}} (\cdot) P_B^{\mathrm{s}}$, while every diagonal term from a hop $u \to j$ ($u \in \operatorname{supp}(\tau)$, $j \in B$) is retained (since $j$ is a singlon in $\tau$). Comparing $Q_{C_0, \gamma}^{\mathrm{ex}} \otimes P_B^{\mathrm{s}}$ with $P_B^{\mathrm{s}} Q^0_{q_s} P_B^{\mathrm{s}}$ and $P_B^{\mathrm{s}} Q'_{q_s} P_B^{\mathrm{s}}$:
- *Case 1 ($B_p = \emptyset$, so $B = B_c$):* every $j \in B$ lies in $B_c$, so $Q_{C_0, \gamma}^{\mathrm{ex}} \otimes P_B^{\mathrm{s}} = P_B^{\mathrm{s}} Q^0_{q_s} P_B^{\mathrm{s}} \ge 0$ by (A).
- *Case 2 ($B_p \ne \emptyset$, which implies $(\hat x, \hat y) \ne (*, *)$):* pick any $b \in B_p$. On $P_B^{\mathrm{s}}$, the difference $Q_{C_0, \gamma}^{\mathrm{ex}} \otimes P_B^{\mathrm{s}} - P_B^{\mathrm{s}} Q'_{q_s} P_B^{\mathrm{s}}$ is a sum of: (i) $C_{\mathrm{cv}}(\{\tau, \tau'\}, e)(P_\tau^{C_0} + P_{\tau'}^{C_0} - P_\tau^{C_0} T_e P_{\tau'}^{C_0} - P_{\tau'}^{C_0} T_e P_\tau^{C_0}) \ge 0$ for hops $e \subseteq C_0 \setminus B$ (by Lemma 2 and $C_{\mathrm{cv}} \ge 0$); (ii) $\frac{1}{2} c_0 (w_\sigma + w'_\sigma) \alpha_{m, j} P_\tau^{C_0} \ge 0$ for hops $u \to j \in B_c$; and (iii) $\frac{1}{2} c_0 w'_\sigma \alpha_{m, j} P_\tau^{C_0} \ge 0$ for hops $u \to j \in B_p$. Hence
  $$
  Q_{C_0, \gamma}^{\mathrm{ex}} \otimes P_B^{\mathrm{s}} \ge P_B^{\mathrm{s}} Q'_{q_s} P_B^{\mathrm{s}} = P_B^{\mathrm{s}} \bigl(P_b^{\mathrm{s}} Q'_{q_s} P_b^{\mathrm{s}}\bigr) P_B^{\mathrm{s}} \ge 0
  $$
  by (A).

Since $P_B^{\mathrm{s}} \ne 0$, both cases give $Q_{C_0, \gamma}^{\mathrm{ex}} \ge 0$. Thus $\mathcal{R}_c(\xi) \ge 0$, and Lemma 7 finishes the proof. $\square$

---

## 6. Symmetry reductions, polytope cone, spanning-path cache, and box PSD certification

### 6.1. Bilinearity, polytope reduction, and $D_4 \times \text{swap}$ orbits

**Lemma 10 (Linearity in far endpoints and symmetries).** *Fix $h_L$ (hence $h_{\mathrm{in}} := (h_L(k))_{k \in K_{\mathrm{in}}}$) and $q_s \in \{0, 1\}$.*
1. *For fixed $(\hat x, \hat y)$, every entry of $D_{\mathrm{ann}}, C_{\mathrm{hop}}, C_{\mathrm{cv}}, C_{\mathrm{tp}}$ is homogeneous linear in $p \in (0, \infty)^9$ whenever $\hat x = \mathrm{far}$ (with $\mathrm{ex}_u = \sum_j \lambda(u, j) p_j$), and homogeneous linear in $q \in (0, \infty)^9$ whenever $\hat y = \mathrm{far}$ (with $\mathrm{ey}_u = \sum_j \lambda(u, j) q_j$).*
2. *For every $\varrho \in D_4$ (acting on $p \in \mathbb{R}^9$ by $(\varrho p)_{\varrho(u)} := p_u$, and fixing $*, \mathrm{far}$), $Q^0_{q_s}$ and $Q'_{q_s}$ at $(\varrho \hat x, \varrho p; \varrho \hat y, \varrho q)$ are unitarily equivalent to those at $(\hat x, p; \hat y, q)$ via the site-permutation unitary $U_\varrho$ (which maps $P_b^{\mathrm{s}}$ to $P_{\varrho(b)}^{\mathrm{s}}$). Under endpoint swap $(\hat x, p) \leftrightarrow (\hat y, q)$, $Q^0_1, Q'_1$ are invariant, while $Q^0_0, Q'_0$ are conjugated by $\mathcal{W}_{C_0}$ (which fixes every $P_b^{\mathrm{s}}$). Hence admissibility (A) is invariant under $D_4$ and endpoint swap.*
3. *Let $\mathcal{V} \subset (0, \infty)^9$ be a finite $D_4$-closed set of vectors. Suppose that for every $z \in \Lambda_L$ with $d_\infty(z, C_0) \ge 4$, the vector $p(z) = (h_L(z - [u]))_{u \in C_0}$ lies in the convex cone $\operatorname{cone}(\mathcal{V}) := \{\sum_{v \in \mathcal{V}} \theta_v v : \theta_v \ge 0\}$. If (A) holds for one representative of every $(D_4 \times \text{swap})$-orbit of $\{(x, y) \in \mathcal{N}_3^2 : x \ne y\}$ and $\mathcal{V} \times \mathcal{V}$, every $D_4$-orbit of $\mathcal{N}_3 \times \mathcal{V}$, $\mathcal{N}_3 \times \{*\}$, and $\mathcal{V} \times \{*\}$ (for $q_s \in \{0, 1\}$), and for $(*, *)$ ($q_s = 1$), then (A) holds for all actual endpoint pairs in Lemma 9.*

*Proof.* (1) Inspect Parts 0–4 when $\hat x = \mathrm{far}$: $r_0$ is manifestly linear in $p$; Part 0 gives $\frac{1}{2} w_{\mathrm{int}}(\mathrm{ex}_{u_0} q_{u_{\ell-1}} + p_{u_0} \mathrm{ey}_{u_{\ell-1}})$, linear in $p$; in Parts 1, 2, and 4, $w_\sigma$ contains a single factor $p_{u_0}$, and whenever a factor $p_{u_0}^{-1}$ appears ($a_-$ at $r = 1$, $w_r$ at $m = 0$, $\tilde g(w, x)/\tilde g(u_0, x)$, $\tilde g(u_1, x)/\tilde g(u_0, x)$, $\tilde g(x', x)/\tilde g(u_0, x)$, $\tilde g(j, x)/\tilde g(u_0, x)$), it is multiplied by a single factor $p_s$ ($s \in C_0$) and never by another $p$-ratio (in particular $w_{bk}$ multiplies $k_h$, not $d_a^{\mathrm{u}}$); and in Part 3, the factor $p_{u_0}^{-1}$ is never triggered because $z = x = \mathrm{far}$ is skipped. Linearity in $q$ when $\hat y = \mathrm{far}$ is identical.

(2) Every predicate, weight, and parameter in Section 5 is $D_4$-invariant, and $U_\varrho c_{u\sigma} U_\varrho^\dagger = c_{\varrho(u)\sigma}$ fixes the form of $T_e$ and maps $P_\tau^{C_0}$ to $P_{\varrho(\tau)}^{C_0}$. Reversing $\sigma = (u_0, \dots, u_{\ell-1}) \mapsto (u_{\ell-1}, \dots, u_0)$ preserves $w_{\mathrm{int}}(\sigma)$, swaps $x \leftrightarrow y$ and $p \leftrightarrow q$, leaves every term of Parts 0–4 invariant (in $z_b[25]$, both $a_+ - a_-$ and $s_{\mathrm{fb}}(a, b)$ flip sign; in Part 2, $c_{\mathrm{near}}, c_{\mathrm{far}}$ are preserved; in Parts 3–4, both sides are summed symmetrically), preserves $(D_\sigma, H_\sigma)$ for odd $\ell$, and swaps $D_\sigma \leftrightarrow H_\sigma$ for even $\ell$ (matching $\mathcal{W}_{C_0}$).

(3) By (2), (A) holds for all pairs with far endpoints drawn from $\mathcal{V}$. Writing $p(z) = \sum_{v \in \mathcal{V}} \theta_v v$ ($\theta_v \ge 0$), by (1) both $Q^0_{q_s}$ and $P_b^{\mathrm{s}} Q'_{q_s} P_b^{\mathrm{s}}$ are nonnegative linear combinations of their values at the vertices of $\mathcal{V}$ (and similarly for two far endpoints), hence positive semidefinite. (Note that vertices certified via $Q'_{q_s} \ge 0$ and vertices certified via the two-case check both satisfy (A), so they combine freely.) $\square$

### 6.2. Spanning-path separability (`SpanCache`)

**Lemma 11 (Exactness of `SpanCache`).** *Let $\Sigma_{\mathrm{sp}}$ be the set of subpaths $\sigma = (u_0, \dots, u_{\ell-1})$ of $C_0$ with $\ell \ge 5$, $\ell \equiv q_s \pmod 2$, and $V(\sigma)$ spanning $[0, 2] \times [0, 2]$. Using the symmetrized hop rule ($\frac{1}{2}\mathrm{val}$ and $\frac{1}{2}\mathrm{cv}_w$ on both $u < j$ and $u > j$) for all $\ell \ge 5$ (both spanning and non-spanning), let $F(\sigma; \hat x, p; \hat y, q)$ be the vector of Parts 1–4 contributions of $\sigma$ to $(D_{\mathrm{ann}}, C_{\mathrm{hop}}, C_{\mathrm{tp}}, C_{\mathrm{cv}})$ (with $\mathrm{ex} = \mathrm{ey} = 0$). Then with $a := u_0$, $b := u_{\ell-1}$, and $\mathbf{1} := (1, \dots, 1) \in \mathbb{R}^9$,*
$$
F(\sigma; \hat x, p; \hat y, q) = p_a q_b F_0(\sigma) + q_b F_L(\sigma; \hat x, p) + p_a F_R(\sigma; \hat y, q)
$$
*for functions $F_0, F_L, F_R$ independent of the omitted endpoint. Consequently, setting $B_{a, b} := \sum_{\sigma \in \Sigma_{\mathrm{sp}} : u_0 = a, u_{\ell-1} = b} F(\sigma; \mathrm{far}, \mathbf{1}; \mathrm{far}, \mathbf{1})$, $L_b(\hat x, p) := \sum_{\sigma \in \Sigma_{\mathrm{sp}} : u_{\ell-1} = b} F(\sigma; \hat x, p; \mathrm{far}, \mathbf{1})$, $\Delta L_b(\hat x, p) := L_b(\hat x, p) - \sum_{a \ne b} p_a B_{a, b}$, and $\mathrm{PH}$ equal to the identity ($q_s = 1$) or the $D \leftrightarrow H$ slot permutation ($q_s = 0$), we have*
$$
\sum_{\sigma \in \Sigma_{\mathrm{sp}}} F(\sigma; \hat x, p; \hat y, q)
= \sum_{a \ne b} p_a q_b B_{a, b} + \sum_b q_b \Delta L_b(\hat x, p) + \sum_a p_a \mathrm{PH}\bigl(\Delta L_a(\hat y, q)\bigr).
$$
*Moreover, for $\hat x = \mathrm{far}$, $\Delta L_b(\mathrm{far}, p) = \sum_{k=0}^8 p_k \Delta E_{k, b}$ where $\Delta E_{k, b} := L_b(\mathrm{far}, \mathbf{1} + e_k) - L_b(\mathrm{far}, \mathbf{1}) - B_{k, b}$ (with $B_{b, b} := 0$, including $k = b$), and $\Delta L$ is $D_4$-equivariant.*

*Proof.* Since $\ell \ge 5$, the boundary indices in $\mathrm{er}$ are $0$ and $\ell + 1 \ge 6$. Expanding sums and differences of `grow_fn` values, Parts 1–4 are a sum of elementary terms, each equal to $w_\sigma = p_a q_b w_{\mathrm{int}}(\sigma)$ times a local predicate, at most one boundary factor (a ratio $p_s / p_a$ or $q_s / q_b$, or $p_a^{-1}$ / $q_b^{-1}$ in Part 3 when $\hat x$ or $\hat y$ lies in $\mathcal{N}_3$), and at most one `grow_fn` value:
- Every non-`grow_fn` predicate or ratio touches at most $4$ consecutive entries of $\mathrm{er}$ (span $\le 3 < \ell + 1$), so it never touches both $0$ and $\ell + 1$.
- Whenever a term depends on $p$ other than through $p_a$ (or directly reads $\mathrm{er}[0]$), it comes from $r = 1$ (Part 1), $m = 0$ (Parts 2, 3, 4), or `add_pair` at $m = 1$ with $x' = u_0$ (Part 4a); in every such case its `grow_fn` call (if any) is $\beta_1$ or $\alpha_{0, j}$, which starts at $l_0 = 0$ and is therefore independent of $\mathrm{er}[\ell + 1]$ by Lemma 8(4), and its local indices lie in $\{0, 1, 2, 3\}$ (not touching $\ell + 1 \ge 6$). Thus the term has the form $q_b (\text{function of } \sigma, \hat x, p)$.
- Symmetrically, every term touching $q$ beyond $q_b$ or directly reading $\mathrm{er}[\ell + 1]$ uses only indices in $\{\ell - 2, \ell - 1, \ell, \ell + 1\}$ ($\ell - 2 \ge 3 > 0$) and `grow_fn` calls starting at $r_0 = \ell + 1$, so it has the form $p_a (\text{function of } \sigma, \hat y, q)$.
- Every remaining term ($2 \le r \le \ell - 2$, $1 \le m \le \ell - 2$ without reading $\mathrm{er}[0]$ or $\mathrm{er}[\ell+1]$) is $p_a q_b$ times a function of $\sigma$ and at most one `grow_fn` call; by Lemma 8(4), that call depends on at most one of $\hat x, \hat y$ (determined by $\sigma$ alone), placing it into $F_0$, $F_L$, or $F_R$.

Now evaluate $F(\sigma; \hat x, p; \mathrm{far}, \mathbf{1}) - p_a F(\sigma; \mathrm{far}, \mathbf{1}; \mathrm{far}, \mathbf{1}) = F_L(\sigma; \hat x, p) - p_a F_L(\sigma; \mathrm{far}, \mathbf{1})$ and symmetrically for the right side; multiplying by $q_b$ and $p_a$ and adding $p_a q_b F(\sigma; \mathrm{far}, \mathbf{1}; \mathrm{far}, \mathbf{1})$ cancels $F_L(\cdot; \mathrm{far}, \mathbf{1})$ and $F_R(\cdot; \mathrm{far}, \mathbf{1})$ identically and yields $F(\sigma; \hat x, p; \hat y, q)$. Summing over $\sigma \in \Sigma_{\mathrm{sp}}$ and using path reversal $F(\bar\sigma; \mathrm{far}, \mathbf{1}; \hat y, q) = \mathrm{PH}(F(\sigma; \hat y, q; \mathrm{far}, \mathbf{1}))$ (valid because $\mathrm{sym\_hop}$ assigns $\frac{1}{2}$ to both $u < j$ and $u > j$, which also handles hops crossing between spanning and non-spanning $\ell \in \{5, 6\}$ paths cleanly) gives the displayed identity. For $\hat x = \mathrm{far}$, $L_b(\mathrm{far}, p)$ is linear in $p$ by Lemma 10(1), so $L_b(\mathrm{far}, e_k) = L_b(\mathrm{far}, \mathbf{1} + e_k) - L_b(\mathrm{far}, \mathbf{1})$ (keeping $k = b$ covers blocked hops $u_0 \to u_{\ell-1}$). Adding Part 0 via $W_{a, b}(\tau) := \sum_{\sigma \in \Sigma_{\mathrm{sp}} : u_0=a, u_{\ell-1}=b, \tau(\sigma)=\tau} w_{\mathrm{int}}(\sigma)$ and the non-spanning paths yields the exact box arrays, and evaluating the identity in interval arithmetic produces a rigorous enclosure. $\square$

### 6.3. Spin-sector reduction, Barta folding, and certified Schur complement

Let $\Omega = C_0$ ($n_s = 9$, $b = \text{none}$) or $\Omega = C_0 \setminus \{b\}$ ($n_s = 8$, for certifying $P_b^{\mathrm{s}} Q'_{q_s} P_b^{\mathrm{s}} = Q_b^{(8)} \otimes P_b^{\mathrm{s}} \ge 0$, where $Q_b^{(8)}$ retains all $12$ edges of $C_0$ on the diagonal of each $\tau \in \mathcal{C}_{q_s}(\Omega)$ and drops off-diagonal hops/pairs touching $b$). On $\mathcal{F}_{q_s}(\Omega)$, the total electron number is $N = n_s + q_s$.

**Lemma 12 (Spin-sector and spin-flip reduction).** *Any operator $Q$ of the form $\mathcal{O}$ on $\mathcal{F}_{q_s}(\Omega)$ (and any truncation to $|\operatorname{supp}(\tau)| \le r_{\max}$) commutes with the total spin $\mathbf{S}_\Omega = \sum_{u \in \Omega} \mathbf{S}_u$. Hence $Q > 0$ on $\mathcal{F}_{q_s}(\Omega)$ (resp. on $|\operatorname{supp}(\tau)| \le r_{\max}$) iff $Q > 0$ on the single $(N_\uparrow, N_\downarrow)$-sector with $N_\uparrow = \lceil N / 2 \rceil$ and $N_\downarrow = \lfloor N / 2 \rfloor$ (namely $(5, 5)$ for $(n_s, q_s) = (9, 1)$; $(5, 4)$ for $(9, 0)$ and $(8, 1)$; $(4, 4)$ for $(8, 0)$). Moreover, when $N_\uparrow = N_\downarrow$ and $r_{\max} < n_s$, in the occupation basis $|s_\uparrow, s_\downarrow\rangle := (\prod_{u \in s_\uparrow} c_{u\uparrow}^\dagger)(\prod_{v \in s_\downarrow} c_{v\downarrow}^\dagger)|0\rangle$ (ordered by increasing site index), every state has $s_\uparrow \ne s_\downarrow$, and the unitary involution $\mathcal{J}|s_\uparrow, s_\downarrow\rangle := |s_\downarrow, s_\uparrow\rangle$ commutes with $Q$, decomposing the sector orthogonally into the two parity blocks $\frac{1}{\sqrt{2}}(|s_\uparrow, s_\downarrow\rangle \pm |s_\downarrow, s_\uparrow\rangle)$ indexed by $s_\uparrow < s_\downarrow$.*

*Proof.* Each $P_u^d, P_u^h, P_u^{\mathrm{s}}$ and each $T_{uv}$ commutes with $S_\Omega^+, S_\Omega^-, S_\Omega^z$ (direct CAR check), so $Q$ preserves every $\mathrm{SU}(2)$ multiplet of spin $S$. Every spin-$S$ multiplet with $2S \equiv N \pmod 2$ contains a nonzero vector of weight $S_\Omega^z = 0$ ($N$ even) or $S_\Omega^z = +\frac{1}{2}$ ($N$ odd), i.e., $(N_\uparrow, N_\downarrow) = (\lceil N/2 \rceil, \lfloor N/2 \rfloor)$; by Schur's lemma (or applying $S_\Omega^\pm$), every eigenvalue of $Q$ appears in this sector. For the second claim, $s_\uparrow = s_\downarrow$ implies every site of $\Omega$ is either a doublon or a holon, so $|\operatorname{supp}(\tau)| = n_s > r_{\max}$. In the stated basis, $c_{x\uparrow}^\dagger c_{y\uparrow}$ and $c_{x\downarrow}^\dagger c_{y\downarrow}$ act with the same Jordan–Wigner sign $(-1)^{|s \cap (\min(x,y), \max(x,y))|}$ (since $c_{x\downarrow}^\dagger c_{y\downarrow}$ is even and commutes past $\prod_{u \in s_\uparrow} c_{u\uparrow}^\dagger$), and swapping $s_\uparrow \leftrightarrow s_\downarrow$ preserves $(D, H) = (s_\uparrow \cap s_\downarrow, \Omega \setminus (s_\uparrow \cup s_\downarrow))$. Thus $[\mathcal{J}, Q] = 0$, and for $s_\uparrow < s_\downarrow$, a single hop maps $(s_\uparrow, s_\downarrow)$ to $(s'_\uparrow, s'_\downarrow) \ne (s_\downarrow, s_\uparrow)$ (since $s_\uparrow$ and $s_\downarrow$ differ in at least $2$ sites, and changing one of them cannot swap both), and no two distinct hops from $(s_\uparrow, s_\downarrow)$ collide after folding (since $(t_\uparrow, s_\downarrow) = (t_\downarrow, s_\uparrow)$ would force $s_\uparrow = s_\downarrow$, and $(t_\uparrow, s_\downarrow) = (s_\downarrow, t'_\uparrow)$ would force $t_\uparrow = s_\downarrow$, excluded by $r_{\max} < n_s$), giving symmetric matrix elements with sign $\pm 1$ whenever $s'_\uparrow > s'_\downarrow$. $\square$

**Lemma 13 (Block Barta, singlet-norm layer folding, and certified Schur complement).**
1. *(Block Barta.) Let $M$ be a Hermitian operator on $\bigoplus_{i=1}^m \mathcal{K}_i$ with $M_{ii} \ge d_i I_{\mathcal{K}_i}$ and $\|M_{ij}\| \le a_{ij} = a_{ji}$ ($a_{ij} \ge 0$, $i \ne j$). If $v_1, \dots, v_m > 0$ satisfy $\tilde d_i := d_i - v_i^{-1} \sum_{j \ne i} a_{ij} v_j > 0$ for all $i$, then $M \ge \bigoplus_{i=1}^m \tilde d_i I_{\mathcal{K}_i}$.*
2. *(Singlet-norm bound.) For a singlon subset $S \subseteq C_0$ of size $n \ge 0$ and weights $w_e \ge 0$ on edges $e \subseteq S$, we have $0 \le \sum_e w_e P_e^{\mathrm{sing}} \le (\sum_e w_e) I$. Moreover, if $\lambda > 0$ and on the $S_z$-sector of $(\mathbb{C}^2)^{\otimes n}$ with $k = \lfloor (n+1)/2 \rfloor$ up-spins, the matrix with diagonal $\lambda - \sum_{e=\{a,b\}: s_a \ne s_b} \frac{1}{2} w_e$ and off-diagonal magnitudes $\frac{1}{2} w_e$ (between $s$ and $s$ with $a, b$ flipped when $s_a \ne s_b$) satisfies (1), then $\sum_e w_e P_e^{\mathrm{sing}} \le \lambda I$.*
3. *(Layer folding.) Let $Q$ act on $\mathcal{F}_{q_s}(\Omega)$ with charge layers $\mathcal{L}_r := \{\tau \in \mathcal{C}_{q_s}(\Omega) : |\operatorname{supp}(\tau)| = r\}$. Suppose on layer $r$, $Q_{rr} \ge \bigoplus_{\tau \in \mathcal{L}_r} (d_{\mathrm{keep}}(\tau) + d_{\mathrm{use}}(\tau)) P_\tau^\Omega$ with $d_{\mathrm{keep}}(\tau) \ge 0$ and $d_{\mathrm{use}}(\tau) > 0$. For each $\tau \in \mathcal{L}_r$, let $E_-(\tau)$ be the set of edges $e$ connecting $\tau$ to a target subset $\mathcal{S} \subseteq \mathcal{L}_{r-2}$ via pair annihilation, and put $t_\tau := \sum_{e \in E_-(\tau)} |C_{\mathrm{tp}}(\tau, e)|$. For each $\tau' \in \mathcal{S}$ and $e \subseteq \Omega \setminus \operatorname{supp}(\tau')$, put $w_{\tau', e} := \sum_{\tau \in \mathcal{L}_r : \tau_{\setminus e} = \tau'} 2 |C_{\mathrm{tp}}(\tau, e)| t_\tau / d_{\mathrm{use}}(\tau)$ (taking $0$ when $t_\tau = 0$), and let $p_{\tau'} \ge \|\sum_e w_{\tau', e} P_e^{\mathrm{sing}}\|$. Then on $\mathcal{L}_r \oplus \mathcal{S}$,*
   $$
   Q_{rr} + Q_{r, \mathcal{S}} + Q_{\mathcal{S}, r} \ge \bigoplus_{\tau \in \mathcal{L}_r} d_{\mathrm{keep}}(\tau) P_\tau^\Omega - \bigoplus_{\tau' \in \mathcal{S}} p_{\tau'} P_{\tau'}^\Omega.
   $$
4. *(Certified Schur complement and Cholesky–Gershgorin.) Let $Q = \begin{pmatrix} Q_{00} & T^\top \\ T & Q_{11} \end{pmatrix}$ be real symmetric with $Q_{11} \ge D_1 := \operatorname{diag}(d_1) > 0$ ($Q_{00}$ of size $n_0 \times n_0$, $Q_{11}$ of size $n_1 \times n_1$). Let $S_0 = \operatorname{diag}(s_0)$ with $s_{0, j} > 0$, set $T_s := T S_0$, let $Y \in \mathbb{R}^{n_1 \times n_0}$ be arbitrary, and put $R := Q_{11} Y - T_s$ and $M_Y := \frac{1}{2}(Y^\top T_s + T_s^\top Y)$. Let $r_2 \ge \|D_1^{-1/2} R\|_F^2$, $r_n \ge \sqrt{r_2}$, $y_n \ge \|D_1^{1/2} Y\|_F$, and $\mu_Y \ge \max\bigl(0, \max_i (M_{Y, ii} + \sum_{j \ne i} |M_{Y, ij}|)\bigr)$. Put $y_{\mathrm{eff}} := \min(y_n, \sqrt{\mu_Y} + r_n)$ and $\mathrm{err} := y_{\mathrm{eff}} r_n + r_2$. If $A := S_0 Q_{00} S_0 - M_Y - \mathrm{err}\, I_{n_0}$ admits a real matrix $L \in \mathbb{R}^{n_0 \times n_0}$ such that $E := A - L L^\top$ satisfies $\min_i (E_{ii} - \sum_{j \ne i} |E_{ij}|) \ge \gamma > 0$, then $A \ge \gamma I_{n_0}$ and $Q > 0$.*

*Proof.* (1) For $x = (x_i)$, $\sum_{i \ne j} |\langle x_i, M_{ij} x_j \rangle| \le \sum_{i < j} 2 a_{ij} \|x_i\| \|x_j\| \le \sum_{i < j} a_{ij} (\frac{v_j}{v_i}\|x_i\|^2 + \frac{v_i}{v_j}\|x_j\|^2) = \sum_i (v_i^{-1} \sum_{j \ne i} a_{ij} v_j) \|x_i\|^2$.

(2) The first bound follows from $0 \le P_e^{\mathrm{sing}} \le I$ (Lemma 2). Since $P_{ab}^{\mathrm{sing}} = \frac{1}{4} - S_a^z S_b^z - \frac{1}{2}(S_a^+ S_b^- + S_a^- S_b^+)$ is $\mathrm{SU}(2)$-invariant and acts on the standard $S^z$-basis of $(\mathbb{C}^2)^{\otimes n}$ with diagonal $\frac{1}{2}$ and off-diagonal $-\frac{1}{2}$ when $s_a \ne s_b$ (and $0$ when $s_a = s_b$), every eigenvalue occurs in the sector $k = \lfloor (n+1)/2 \rfloor$ ($S^z = 0$ for $n$ even, $+\frac{1}{2}$ for $n$ odd), where (1) gives $\lambda I - \sum_e w_e P_e^{\mathrm{sing}} > 0$.

(3) For each $\tau \in \mathcal{L}_r$ with $t_\tau > 0$ and each $e \in E_-(\tau)$ with $c_e := |C_{\mathrm{tp}}(\tau, e)| > 0$, put $\tau' = \tau_{\setminus e}$ and $\delta_e := d_{\mathrm{use}}(\tau) c_e / t_\tau > 0$ (so $\sum_e \delta_e = d_{\mathrm{use}}(\tau)$). By Cauchy–Schwarz, AM–GM, and Lemma 2(3),
$$
2 |C_{\mathrm{tp}}(\tau, e) \langle x_\tau | P_\tau^\Omega T_e P_{\tau'}^\Omega | x_{\tau'} \rangle|
\le \delta_e \|x_\tau\|^2 + \frac{c_e^2}{\delta_e} \|P_\tau^\Omega T_e P_{\tau'}^\Omega x_{\tau'}\|^2
= \delta_e \|x_\tau\|^2 + \frac{2 c_e t_\tau}{d_{\mathrm{use}}(\tau)} \langle x_{\tau'} | P_e^{\mathrm{sing}} | x_{\tau'} \rangle.
$$
Summing over $\tau$ and $e$ (noting that for each $(\tau', e)$ the two orientations of $(d, h)$ on $e$ add into $w_{\tau', e}$) and bounding $\sum_e w_{\tau', e} P_e^{\mathrm{sing}} \le p_{\tau'} I$ yields (3).

(4) Substituting $T_s = Q_{11} Y - R$ gives $T_s^\top Q_{11}^{-1} T_s = Y^\top Q_{11} Y - Y^\top R - R^\top Y + R^\top Q_{11}^{-1} R$ and $M_Y = Y^\top Q_{11} Y - \frac{1}{2}(Y^\top R + R^\top Y)$, so $T_s^\top Q_{11}^{-1} T_s - M_Y = -\frac{1}{2}(Y^\top R + R^\top Y) + R^\top Q_{11}^{-1} R$. Since $Q_{11} \ge D_1 > 0$ implies $Q_{11}^{-1} \le D_1^{-1}$, for any $x \in \mathbb{R}^{n_0}$ with $\|x\|_2 = 1$, letting $a := \|D_1^{1/2} Y x\|_2$ and noting $\|D_1^{-1/2} R x\|_2 \le \|D_1^{-1/2} R\|_F \le r_n$ (and $\|D_1^{-1/2} R x\|_2^2 \le r_2$), we have
$$
x^\top (T_s^\top Q_{11}^{-1} T_s - M_Y) x = -(Y x)^\top (R x) + (R x)^\top Q_{11}^{-1} (R x) \le a r_n + r_2.
$$
Also $a \le \|D_1^{1/2} Y\|_F \le y_n$, and by Gershgorin's theorem $x^\top M_Y x \le \mu_Y$, so $a^2 \le x^\top Y^\top Q_{11} Y x = x^\top M_Y x + (Y x)^\top (R x) \le \mu_Y + a r_n$. If $a > \sqrt{\mu_Y} + r_n$, then $a(a - r_n) > (\sqrt{\mu_Y} + r_n)\sqrt{\mu_Y} \ge \mu_Y$, a contradiction; hence $a \le y_{\mathrm{eff}}$. Thus $S_0 (Q_{00} - T^\top Q_{11}^{-1} T) S_0 \ge A$. By Gershgorin's theorem on the symmetric matrix $E = A - L L^\top$, $E \ge \gamma I_{n_0}$, so $A = L L^\top + E \ge \gamma I_{n_0} > 0$. Since $S_0$ is invertible and $Q_{11} > 0$, the Schur complement identity implies $Q > 0$. $\square$

In `verify_box.cpp`, for $q_s = 1$ layers $9 \to 7 \to 5$ are folded with $d_{\mathrm{keep}} = 0$ (giving $r_{\max} = 5$; on the $8$-site blocks $C_0 \setminus \{b\}$, layer $9$ is empty and an optional further fold $5 \to 3$ with $r_{\max} = 3$ is tried first before $r_{\max} = 5$); for $q_s = 0$ layer $8 \to 6$ is folded, and then either $6 \to 4$ ($r_{\max} = 4$; on $C_0 \setminus \{b\}$, an optional further fold $4 \to 2$ with $r_{\max} = 2$ is tried first) or $r_{\max} = 6$ is kept directly. (Strictly, if $Q_{rr} \ge d_{\mathrm{use}} > 0$ and the folded operator on $r \le r_{\max}$ is strictly positive, then $Q \ge 0$ on all layers.) The certificate's `box_hints` array (entries in $\{0, 1, 2, 3\}$) is an untrusted ordering hint that selects only whether to attempt the two-case check (A) before single-shot $Q'_{q_s} \ge 0$ (bit $0$) and $r_{\max} = 6$ before $r_{\max} = 4$ for $q_s = 0$ (bit $1$); every accepted box satisfies a complete certified branch. Inside `certify_fock`, for $r_{\max} \in \{q_s + 4, q_s + 6\}$, $Q_{11} \ge D_1 > 0$ is certified by placing $\mathcal{L}_{q_s}$ (plus up to $40$ promoted $\mathcal{L}_{q_s+2}$ configurations) in $Q_{00}$, splitting each upper layer's Barta bound as $d_{\mathrm{keep}} = \frac{1}{64}\tilde d$ and $d_{\mathrm{use}} = \frac{63}{64}\tilde d$ (rounded down, so $d_{\mathrm{keep}} + d_{\mathrm{use}} \le \tilde d$) in Lemma 13(3) (with $\mathcal{S}$ the unpromoted configurations of the layer below; for $r_{\max} = q_s + 6$, layer $q_s + 6$ folds onto $q_s + 4$, then $q_s + 4$ onto unpromoted $q_s + 2$), and applying Lemma 13(1) to the remaining $\mathcal{L}_{q_s+2}$ block; for $r_{\max} = q_s + 2$ (and as a fallback otherwise), joint Lemma 13(1) is applied on all of $Q_{11}$ (promoting up to $48$ configurations into $Q_{00}$) using $\|P_\tau T_e P_{\tau'}\| \le \sqrt{2}$ on pair-creation blocks. (Because $Q_{11}$ and $D_1 = \bigoplus_\tau d_1(\tau) P_\tau^\Omega$ are defined on charge-configuration blocks, restricting $Q_{11} - D_1 \ge 0$ from $\mathcal{F}_{q_s}(\Omega)$ to the $(N_\uparrow, N_\downarrow)$-sector and, when applicable, to each $\mathcal{J} = \pm 1$ parity block preserves $Q_{11} \ge D_1 > 0$.)

---

## 7. Lifting to $\mathbb{Z}^2$, periodization, and monotonicity in $U$

**Lemma 14 (Polynomial tail).** *Fix an integer $R_0 \ge 1$ and set $\tilde\psi(u) := (1 + |u|_2^2 / R_0^2)^{-2}$ ($u \in \mathbb{R}^2$). For $\alpha \ge 0$, put $\mu_{\mathrm{t}}(\alpha) := \frac{1}{2}(\alpha + \sqrt{\alpha^2 + 4}) \ge 1$, $\Lambda(a) := \mu_{\mathrm{t}}(|a|_2 / R_0)^4$, $\Lambda_1 := \mu_{\mathrm{t}}(1/R_0)^4$, $\Lambda_{\sqrt{2}} := \mu_{\mathrm{t}}(\sqrt{2}/R_0)^4$, and $B_1 := \pi R_0^2 \mu_{\mathrm{t}}(1/(\sqrt{2} R_0))^4$. Then:*
1. *$\tilde\psi(u - a) \le \Lambda(a) \tilde\psi(u)$ for all $u, a \in \mathbb{R}^2$.*
2. *$\sum_{u \in \mathbb{Z}^2} \tilde\psi(u) \le B_1$.*
3. *$\sum_{a \in \mathbb{Z}^2} \tilde\psi(a) \tilde\psi(u - a) \le 32 B_1 \tilde\psi(u)$ for all $u \in \mathbb{Z}^2$.*
4. *For every integer $L \ge L_0 > 5$ and every $u \in \mathbb{Z}^2$ with $|u|_\infty \le 5$,*
   $$
   \sum_{k \in \mathbb{Z}^2 \setminus \{0\}} \tilde\psi(u + k L) \le 12 \left(\frac{R_0}{L_0 - 5}\right)^4.
   $$

*Proof.* (1) Put $x = |u - a|_2 / R_0$, $\alpha = |a|_2 / R_0$, $\mu_{\mathrm{t}} = \mu_{\mathrm{t}}(\alpha)$. Since $\mu_{\mathrm{t}}^2 - \alpha \mu_{\mathrm{t}} - 1 = 0$, $\mu_{\mathrm{t}}^2(1 + x^2) - (1 + (x + \alpha)^2) = \alpha(\mu_{\mathrm{t}}^{1/2} x - \mu_{\mathrm{t}}^{-1/2})^2 \ge 0$. By $|u|_2 / R_0 \le x + \alpha$, squaring yields (1).

(2) For $y \in m + [-\frac{1}{2}, \frac{1}{2}]^2$, $|y - m|_2 \le 1/\sqrt{2}$, so $\tilde\psi(m) \le \mu_{\mathrm{t}}(1/(\sqrt{2} R_0))^4 \tilde\psi(y)$. Integrating and summing over $m \in \mathbb{Z}^2$ gives $B_1$ since $\int_{\mathbb{R}^2} (1 + |y|_2^2/R_0^2)^{-2}\, dy = \pi R_0^2$.

(3) Either $|a|_2 \ge |u|_2/2$ or $|u - a|_2 \ge |u|_2/2$; if $|z|_2 \ge |u|_2/2$ then $1 + |z|_2^2/R_0^2 \ge \frac{1}{4}(1 + |u|_2^2/R_0^2)$, so $\tilde\psi(z) \le 16 \tilde\psi(u)$. Hence $\tilde\psi(a)\tilde\psi(u - a) \le 16 \tilde\psi(u)(\tilde\psi(a) + \tilde\psi(u - a))$; summing and using (2) gives (3).

(4) For $k \in \mathbb{Z}^2 \setminus \{0\}$ with $m := |k|_\infty \ge 1$, we have $|u + k L|_2 \ge |u + k L|_\infty \ge m L - 5 \ge m(L_0 - 5)$, so $\tilde\psi(u + k L) \le (R_0 / |u + k L|_2)^4 \le (R_0 / (L_0 - 5))^4 m^{-4}$. The shell $|k|_\infty = m$ contains $(2m+1)^2 - (2m-1)^2 = 8m$ points, and $\sum_{m=1}^\infty 8 m^{-3} \le 8\bigl(1 + \int_1^\infty s^{-3}\, ds\bigr) = 12$. $\square$

**Lemma 15 (Exact $81$-point exclusion identity).** *For any even $f \in \ell^1(\mathbb{Z}^2)$ and any $v \in \mathbb{Z}^2$, writing $(f * f)(w) := \sum_{a \in \mathbb{Z}^2} f(a) f(w - a)$,*
$$
M_\mu(v; f) = \sum_{d \in [-2, 2]^2} w_d (f * f)(v + d) - 2 \sum_{t \in [-5, 5]^2} \alpha_t f(v - t) + \sum_{\substack{c, c' \in E_3 \\ c' - c = v}} \sum_{j, i \in C_0} \mu(j, i) f(c - j) f(c' - i),
$$
*where $w_d := \sum_{j, i \in C_0 : i - j = d} \mu(j, i)$ and $\alpha_t := \sum_{j, i \in C_0,\, c \in E_3 : i - c = t} \mu(j, i) f(c - j)$.*

*Proof.* Expand $\mathbf{1}_{x \notin E_3} \mathbf{1}_{x + v \notin E_3} = 1 - \mathbf{1}_{x \in E_3} - \mathbf{1}_{x + v \in E_3} + \mathbf{1}_{x \in E_3, x + v \in E_3}$. For the first term, putting $a = j - x$ and using evenness of $f$ gives $\sum_x f(x - j) f(x + v - i) = (f * f)(v - (i - j)) = (f * f)(v + (j - i))$; swapping $i \leftrightarrow j$ (since $\mu(j, i) = \mu(i, j)$) gives $\sum_d w_d (f * f)(v + d)$. For $-\mathbf{1}_{x \in E_3}$, writing $c = x$ gives $-\sum_{j, i, c} \mu(j, i) f(c - j) f(v - (i - c)) = -\sum_t \alpha_t f(v - t)$ (with $i - c \in [-5, 5]^2$). For $-\mathbf{1}_{x + v \in E_3}$, writing $c = x + v$, swapping $i \leftrightarrow j$, and using $f(c - v - i) = f(v - (c - i))$ together with $\alpha_{-t} = \alpha_t$ (since $C_0, E_3, \mu$ are invariant under inversion $(r, c) \mapsto (2 - r, 2 - c)$ and $f$ is even) yields the same sum $-\sum_t \alpha_t f(v - t)$. The fourth term sets $c = x$, $c' = x + v$ (supported on $[-8, 8]^2$). $\square$

Now fix integers $R \ge 6$, $R_0 \ge 10$, an even integer $L_0 \ge \max(20, R + 10)$, a real $\varepsilon > 0$, and a $D_4$-symmetric $h_0: \mathbb{Z}^2 \to [0, \infty)$ with $h_0(0) = 0$ and $h_0(u) = 0$ for $|u|_\infty > R$. Set $\psi(u) := \tilde\psi(u)$ for $u \ne 0$, $\psi(0) := 0$, $h := h_0 + \varepsilon \psi \in \ell^1(\mathbb{Z}^2)$, and $\delta_{L_0} := 12 \varepsilon (R_0 / (L_0 - 5))^4$. Define
$$
q(s) := \sum_{\substack{p \in \mathcal{N}_3,\, u \in C_0 \\ u - p = s}} \mathrm{pq}(p, u) + \sum_{\substack{u, j \in C_0 \\ u - j = s}} \lambda(u, j), \qquad
S_{\mathrm{out}, j} := \sum_{x \in \mathbb{Z}^2 \setminus E_3} h_0(x - j), \qquad
S_{\mathrm{out}, j}^\Lambda := \sum_{x \in \mathbb{Z}^2 \setminus E_3} h_0(x - j) \Lambda(x - j),
$$
and, for $v \in \mathbb{Z}^2 \setminus \{0\}$ (with $q_{\mathrm{neg}}(0) := 0$, noting $\operatorname{supp}(q_{\mathrm{neg}}) \subseteq [-8, 8]^2$),
$$
q_{\mathrm{neg}}(v) := 2 \sum_{p \in \mathcal{N}_3} \sum_{u \in C_0} \max\bigl(0, -\mathrm{pq}(p, u)\bigr)\, \mathbf{1}_{p + v \in E_3}
+ 2 \sum_{u, j \in C_0} \max\bigl(0, -\lambda(u, j)\bigr)\, \mathbf{1}_{u - v \in E_3},
$$
\begin{gather*}
C_{\mathrm{lin}} := 8 \Lambda_1 + \sum_{s \in [-5, 5]^2} 2 \max\bigl(q(s)\Lambda(s),\, q(s)\Lambda(s)^{-1}\bigr) + 2 \sum_{j, i \in C_0} \mu(j, i) \Lambda(i - j) S_{\mathrm{out}, j}^\Lambda, \\
C_{\mathrm{quad}} := 32 B_1 \sum_{j, i \in C_0} \mu(j, i) \Lambda(i - j), \qquad
\eta_{\mathrm{tail}} := U_{\mathrm{tot}, 0} - C_{\mathrm{lin}} - \varepsilon C_{\mathrm{quad}}, \\
S_{\mathrm{ub}} := \sum_{p \in \mathcal{N}_3} \mathrm{pqs}(p) + \sum_{u \in C_0} \lambda_s(u) + \sum_{j \in C_0} \mu_s(j) (S_{\mathrm{out}, j} + \varepsilon B_1), \qquad
\Delta_0 := \frac{1}{2} U_{\mathrm{tot}, 0} - 4 - S_{\mathrm{ub}}.
\end{gather*}

**Lemma 16 (Finite certification, periodization, and $U$-monotonicity).** *Let $\mathcal{V} = \mathcal{V}_{\mathrm{seed}} \sqcup \{\mathbf{1} \pm \delta e_u : u \in C_0 \setminus \{4\}\} \subset (0, \infty)^9$ ($0 < \delta < 1$) be $D_4$-closed with $v_4 = 1$ for all $v \in \mathcal{V}$. Suppose:*
1. *$\eta_{\mathrm{tail}} > 0$, and for every $u = (u_x, u_y)$ with $0 \le u_y \le u_x \le 2R + 2$ and $u \ne (0, 0)$,*
   $$
   2(K h_0)(u) + b_m(u) + M_{\mathrm{lin}}(u; h_0) + M_\mu(u; h_0) + (\varepsilon + \delta_{L_0})\, q_{\mathrm{neg}}(u) < U_{\mathrm{tot}, 0}\, h_0(u) + \eta_{\mathrm{tail}} \varepsilon \tilde\psi(u).
   $$
2. *$8(\Lambda_{\sqrt{2}} - 1) < \delta$, and for every $(d_x, d_y)$ with $5 \le d_x \le R + 1$ and $0 \le d_y \le d_x$, putting $z := (1 + d_x, 1 + d_y)$ and $\hat p_u := h(z - u) / h(z - (1, 1))$, there exist weights $w_v \ge 0$ ($v \in \mathcal{V}_{\mathrm{seed}}$) with $t := 1 - \sum_v w_v \ge 0$ such that*
   $$
   \sum_{u \in C_0 \setminus \{4\}} \Bigl|\hat p_u - \sum_{v \in \mathcal{V}_{\mathrm{seed}}} w_v v_u - t\Bigr| < \delta t.
   $$
3. *For every choice of $D_4$-symmetric values $\tilde h(u) \in [h(u), h(u) + \delta_{L_0}]$ ($0 < |u|_\infty \le 5$), every orbit representative listed in Lemma 10(3) (with $h_{\mathrm{in}}$ and near-endpoint vectors $p(\tilde z)$ formed from $\tilde h$) satisfies (A).*
4. *Setting $s_2 := 1 - 8 / A(12)^2 > 0$, Lemma 5(2) holds at $U = 12$ with $v_{\mathrm{dim}} = v_0$, and for every $U \in [12, 12.2]$ with $v_0 - s_2(U - 12) > 0$ it holds with some $v_{\mathrm{dim}} \ge v_0 - s_2(U - 12)$, and $0.2\, s_2 \ge v_0$.*

*Then for every even integer $L \ge L_0$ and every $U \ge 12$,*
$$
\delta_+^{(L)}(U) = \delta_-^{(L)}(U) \ge \Delta_0 + \frac{U - 12}{2} - 4\bigl(c_*(12) - c_*(U)\bigr) \ge \Delta_0 + \Bigl(\frac{1}{2} - \frac{4}{A(12)^2}\Bigr)(U - 12).
$$

*Proof.* *Step 1: Riccati inequality on $\mathbb{Z}^2$.* Using $0 \le \psi \le \tilde\psi$ and Lemma 14(1), $2(K\psi)(v) \le 8 \Lambda_1 \tilde\psi(v)$. By evenness of $f$, every summand of $M_{\mathrm{lin}}(v; f)$ has the form $c\, \mathbf{1}_{x(v) \notin E_3} f(v - s)$, with either $(c, x(v), s) = (2\,\mathrm{pq}(p, u),\, p + v,\, u - p)$ ($p \in \mathcal{N}_3$, $u \in C_0$) or $(2\,\lambda(u, j),\, u - v,\, u - j)$ ($u, j \in C_0$); in both cases $s \in [-5, 5]^2$, $v = s$ implies $x(v) \in C_0 \subset E_3$, and $x(v) \in E_3$ implies $|v|_\infty \le 8$ and $|v - s|_\infty \le 5$ (since $v - s = x(v) - u$ or $j - x(v)$). Hence $\mathbf{1}_{x(v) \notin E_3} \psi(v - s) = \tilde\psi(v - s) - \mathbf{1}_{x(v) \in E_3} \tilde\psi(v - s)$ holds identically (including at $v = s$). Grouping the $\tilde\psi(v - s)$ terms by $s$ gives $\sum_{s \in [-5, 5]^2} 2 q(s) \tilde\psi(v - s)$. Applying Lemma 14(1) in both directions gives $\Lambda(s)^{-1}\tilde\psi(v) \le \tilde\psi(v - s) \le \Lambda(s)\tilde\psi(v)$, and since $0 \le \tilde\psi \le 1$, each subtracted term satisfies $-c\,\mathbf{1}_{x(v) \in E_3}\tilde\psi(v - s) \le \max(0, -c)\,\mathbf{1}_{x(v) \in E_3}$; summing yields, for every $v \in \mathbb{Z}^2 \setminus \{0\}$,
$$
M_{\mathrm{lin}}(v; \psi) \le \sum_{s \in [-5, 5]^2} 2 \max\bigl(q(s)\Lambda(s),\, q(s)\Lambda(s)^{-1}\bigr) \tilde\psi(v) + q_{\mathrm{neg}}(v).
$$
Expanding $M_\mu(v; h_0 + \varepsilon \psi)$ and using $\mu \ge 0$ and Lemma 14(1),(3), in the $(h_0, \psi)$ cross term putting $w = x - j$ gives $\tilde\psi(x + v - i) = \tilde\psi(v - (i - j) + w) \le \Lambda(i - j) \Lambda(w) \tilde\psi(v)$ (summing over $x \notin E_3$ to $\varepsilon \sum_{j, i} \mu(j, i) \Lambda(i - j) S_{\mathrm{out}, j}^\Lambda \tilde\psi(v)$), and in the $(\psi, h_0)$ cross term putting $y = x + v$ and $w = y - i$ gives $\tilde\psi(y - v - j) = \tilde\psi(v + (j - i) - w) \le \Lambda(i - j) \Lambda(w) \tilde\psi(v)$ (yielding the same bound after swapping $i \leftrightarrow j$ using $\mu(j, i) = \mu(i, j)$), so the two cross terms together are at most $2 \varepsilon \sum_{j, i} \mu(j, i) \Lambda(i - j) S_{\mathrm{out}, j}^\Lambda \tilde\psi(v)$, and the $\varepsilon^2$ term is at most $\varepsilon^2 \sum_{j, i} \mu(j, i) (\tilde\psi * \tilde\psi)(v - (i - j)) \le \varepsilon^2 C_{\mathrm{quad}} \tilde\psi(v)$. Since $R \ge 6$, all of $h_0, K h_0, b_m, q_{\mathrm{neg}}, M_{\mathrm{lin}}(\cdot; h_0), M_\mu(\cdot; h_0)$ are $D_4$-symmetric and vanish for $|v|_\infty > 2R + 2$ (as $\max(R+1, 8, R+5, 2R+2) = 2R+2$). By (1), for every $v \in \mathbb{Z}^2 \setminus \{0\}$,
$$
2(K h)(v) + b_m(v) + M_{\mathrm{lin}}(v; h) + M_\mu(v; h) + \delta_{L_0}\, q_{\mathrm{neg}}(v) \le U_{\mathrm{tot}, 0}\, h(v). \tag{Z}
$$

*Step 2: Periodization to $\Lambda_L$.* Fix even $L \ge L_0$, and define $h_L(0) := 0$ and $h_L(v) := \sum_{n \in \mathbb{Z}^2} h(\tilde v + n L) \in (0, \infty)$ for $v \in \Lambda_L \setminus \{0\}$ (lift $\tilde v \in \mathbb{Z}^2 \setminus L\mathbb{Z}^2$). Then $h_L$ is $D_4$-symmetric, and for every $u \in \mathbb{Z}^2$ with $|u|_\infty \le 5$ (including $u = 0$) and every $k \in \mathbb{Z}^2 \setminus \{0\}$, $|u + k L|_\infty \ge L_0 - 5 \ge R + 5 > R$, so $h_0(u + k L) = 0$; Lemma 14(4) therefore gives $\sum_{k \ne 0} h(u + k L) \le \delta_{L_0}$, and in particular $h_L([u]) \in [h(u), h(u) + \delta_{L_0}]$ for $0 < |u|_\infty \le 5$. Since $\operatorname{supp}(b_m) \subseteq [-8, 8]^2$ and $L \ge 20 > 16$, $b_{m, L}(v) = \sum_{n \in \mathbb{Z}^2} b_m(\tilde v + n L)$ holds with equality (regardless of the signs of $\mathrm{pen}, p_{\mathrm{nn}}, \mathrm{pin}, \mathrm{ds}$). For each summand $(c, x, s)$ of $M_{\mathrm{lin}}$ as in Step 1 (so $x(\tilde v + n L) = x(\tilde v) \pm n L$): if $[x(\tilde v)] \notin [E_3]$, then $x(\tilde v + n L) \notin E_3$ and hence $\tilde v + n L \ne s$ for all $n \in \mathbb{Z}^2$, so $[\tilde v - s] \ne [0]$ and $c\,\mathbf{1}_{[x(\tilde v)] \notin [E_3]} h_L([\tilde v - s]) = \sum_n c\,\mathbf{1}_{x(\tilde v + n L) \notin E_3} h(\tilde v + n L - s)$ holds with equality for any sign of $c$; if $[x(\tilde v)] \in [E_3]$, then since $E_3 = [-3, 5]^2$ has $\ell^\infty$-diameter $8 < L$, there is a unique $n_0 \in \mathbb{Z}^2$ with $x(\tilde v + n_0 L) \in E_3$, and putting $v' := \tilde v + n_0 L \ne 0$ gives $|v' - s|_\infty \le 5$, so
$$
0 - \sum_{n \in \mathbb{Z}^2} c\,\mathbf{1}_{x(\tilde v + n L) \notin E_3} h(\tilde v + n L - s)
= -c \sum_{k \in \mathbb{Z}^2 \setminus \{0\}} h\bigl((v' - s) + k L\bigr)
\le \max(0, -c)\, \delta_{L_0}
= \sum_{n \in \mathbb{Z}^2} \max(0, -c)\,\mathbf{1}_{x(\tilde v + n L) \in E_3}\, \delta_{L_0}.
$$
Summing over all terms yields $M_{\mathrm{lin}, L}(v; h_L) \le \sum_n \bigl(M_{\mathrm{lin}}(\tilde v + n L; h) + \delta_{L_0}\, q_{\mathrm{neg}}(\tilde v + n L)\bigr)$. Using $h_L([a]) \le \sum_n h(a + n L)$ (since $h_L(0) = 0$), $\mathbf{1}_{[x] \notin [E_3]} \le \mathbf{1}_{x \notin E_3}$, and $\mu \ge 0$, we also have $(K_L h_L)(v) \le \sum_n (K h)(\tilde v + n L)$ and (setting $\tilde x = x + n_1 L$ and $q = n_2 - n_1$ for $x \in \{0, \dots, L-1\}^2$) $M_{\mu, L}(v; h_L) \le \sum_q M_\mu(\tilde v + q L; h)$. Summing (Z) over $\tilde v + n L$ ($n \in \mathbb{Z}^2$, all nonzero) establishes (R). Similarly, since $\mu_s \ge 0$ and $\mathbf{1}_{[x] \notin [E_3]} \le \mathbf{1}_{x \notin E_3}$, $S_L \le S_{\mathrm{ub}}$ by Lemma 14(2) (while the $\mathrm{pqs}$ and $\lambda_s$ sums are exact).

*Step 3: Polytope cone containment.* For any $z \in \mathbb{Z}^2$ with $d_\infty(z, C_0) \ge 4$ (i.e., $|z - (1, 1)|_\infty \ge 5$), we claim $\hat p(z) := (h(z - u)/h(z - (1,1)))_{u \in C_0} \in \operatorname{conv}(\mathcal{V})$. By $D_4$-symmetry of $h$ and $D_4$-closure of $\mathcal{V}$, assume $z = (1 + d_x, 1 + d_y)$ with $0 \le d_y \le d_x$ and $d_x \ge 5$. If $d_x \le R + 1$, let $r_u := \hat p_u - \sum_v w_v v_u - t$ ($u \ne 4$) and $\rho := \sum_{u \ne 4} |r_u| / \delta < t$ (so $t > 0$); then
$$
\hat p(z) = \sum_{v \in \mathcal{V}_{\mathrm{seed}}} w_v v + \sum_{u \ne 4 : r_u \ne 0} \frac{|r_u|}{\delta} \bigl(\mathbf{1} + \operatorname{sgn}(r_u) \delta e_u\bigr) + \frac{t - \rho}{2}\bigl((\mathbf{1} + \delta e_0) + (\mathbf{1} - \delta e_0)\bigr) \in \operatorname{conv}(\mathcal{V}),
$$
with nonnegative coefficients summing to $(1 - t) + \rho + (t - \rho) = 1$ (and coordinate $4$ equal to $1$). If $d_x \ge R + 2$, then $|z - u|_\infty \ge R + 1 > R$ for all $u \in C_0$, so $h(z - u) = \varepsilon \tilde\psi(z - u)$. Since $|u - (1, 1)|_2 \le \sqrt{2}$, Lemma 14(1) gives $\Lambda_{\sqrt{2}}^{-1} \le \hat p_u \le \Lambda_{\sqrt{2}}$, and since $1 - \Lambda_{\sqrt{2}}^{-1} \le \Lambda_{\sqrt{2}} - 1$, $\sum_{u \ne 4} |\hat p_u - 1| \le 8(\Lambda_{\sqrt{2}} - 1) < \delta$, so the same formula with $w_v = 0, t = 1$ gives $\hat p(z) \in \operatorname{conv}(\mathcal{V})$. Now for any $z \in \Lambda_L$ with $d_\infty(z, C_0) \ge 4$ (lift $\tilde z \in \mathbb{Z}^2$), every $n \in \mathbb{Z}^2$ satisfies $d_\infty(\tilde z + n L, C_0) \ge 4$ (else reducing mod $L$ contradicts $d_\infty(z, C_0) \ge 4$). Hence $(h(\tilde z + n L - u))_{u \in C_0} \in \operatorname{cone}(\mathcal{V})$ for every $n$; since $\operatorname{cone}(\mathcal{V})$ is a closed convex cone in $\mathbb{R}^9$ (finitely generated) and the series converges absolutely, $p(z) = \sum_{n \in \mathbb{Z}^2} (h(\tilde z + n L - u))_{u \in C_0} \in \operatorname{cone}(\mathcal{V})$. Combined with (3) and Lemma 10(3), all actual box pairs satisfy (A).

*Step 4: Monotonicity in $U \ge 12$.* For $U \ge 12$, $A'(U) = 1 - 5/U^2 \in (0, 1)$, so $A(U) \ge A(12) > 0$, and
$$
c_*'(U) = -\frac{2 A'(U)}{\sqrt{A(U)^2 + 16}\bigl(\sqrt{A(U)^2 + 16} + A(U)\bigr)} \in \Bigl(-\frac{1}{A(12)^2},\, 0\Bigr).
$$
Hence $c_*(U) \le c_0$ and $U_{\mathrm{tot}}'(U) = 1 + 8 c_*'(U) > s_2 > 0$, so $U_{\mathrm{tot}}(U) - U_{\mathrm{tot}, 0} \ge s_2(U - 12)$. Thus $v_{\mathrm{need}}(U) \le \max(0, v_0 - s_2(U - 12))$, which equals $0$ for $U \ge 12.2$ by (4), so Lemma 5(3) holds with $v_{\mathrm{dim}} = v_{\mathrm{need}}(U)$ for all $U \ge 12$. Applying Lemma 9, $S_L \le S_{\mathrm{ub}}$, and Lemma 1 yields the result. $\square$

---

## 8. Certified computation and proof of Theorem 1

The hypotheses (1)–(4) of Lemma 16 are verified by the standalone program `verify.py` (together with `verify_box.cpp`, `iv.hpp`, and `schur_cert.hpp`) acting on `certificate.json` (806,442 bytes, schema `PC-90655-v2`). The recorded output is saved in `check_output.txt`.

### 8.1. Certificate format and analytic verification (`verify.py`)

`certificate.json` is a canonical ASCII JSON file with an exact required key set; `load_strict_json` (together with `type(v) is int` checks on every integer field) rejects floating-point literals, `NaN`/`Infinity`, booleans, duplicate keys, leading zeros, `-0`, and any integer outside $[-(2^{53}-1),\, 2^{53}-1]$. All rational model and redistribution parameters (`eta`, `ds`, `pen`, `pq`, `pqs`, `p_nn`, `pin`, `lam`, `lam_s`, `mu`, `mu_s`, `za`, `zb`, `zl`) are stored as exact integers over `z_den` $= 2^{30} = 1073741824$, with the $d_\infty \ge 4$ constraints $\eta_7 = \eta_{13} = 0$, $\eta_8 = \eta_9$, $\eta_{14} = \eta_{53}$, $\mathrm{ds}_6 = 0$ and sign constraints $\mathrm{pqs} \ge 0$, $\mu \ge 0$, $\mu_s \ge 0$ enforced directly. The dyadic core $h_0(x, y) = H_0(\max(|x|,|y|), \min(|x|,|y|)) \cdot 2^{-55}$ is stored as $34{,}191$ nonnegative integers on the octant $0 \le y \le x \le R = 260$ with $H_0(0, 0) = 0$. The remaining exact parameters are $U_0 = 12/1$, $L_0 = 10000$ (even, $\ge \max(20, R + 10) = 270$), $R_0 = 1000$, $\varepsilon = 1/10000000000$, $v_0 = 151/1000$, $(\theta, \varphi, \alpha) = (135/1000,\, -110/1000,\, 68/1000)$, `poly_denom` $= 10000$, `poly_delta` $= 1500$ ($\delta = 1500/10000 = 0.15$), `poly_w_den` $= 1000000$, `gap_claim` $= 23/100$, and `slope_claim` $= 474/1000$.

`verify.py` uses only exact integer arithmetic (Python `int` and `flint.fmpz_poly`) and certified ball arithmetic (`flint.arb` with `ctx.threads = 1` and working precision `192` bits), with zero IEEE-754 floating-point operations and zero `assert` statements (so all checks remain active under `python3 -O`). It performs the following checks:

1. *Vacancy and dimer monotonicity (Lemma 16(4)).* Verifies all `67` exact-integer two-site Fock-space identities used in Lemma 5(2) (including orthonormality, $D_{ab}$, $-T_{ab}$, and vanishing spin-off-diagonal blocks), encloses $c_*(12)$, $U_{\mathrm{tot}, 0} = 12 + 8 c_*(12)$, and $\frac{1}{2} - 4/A(12)^2 \ge 474/1000$, verifies Lemma 5(2) at $U = 12$ with $v_{\mathrm{dim}} = v_0$ across all $0 \le d_b \le d_a \le 3$ and $0 \le e_R \le \min(2, d_a, d_b)$, partitions $[12, 12.2]$ into `200` uniform subintervals $I_k = [12 + k/1000,\, 12 + (k+1)/1000]$ and verifies Lemma 5(2) on the ball hull of $I_k$ with $v_{\mathrm{dim}} = v_0 - s_2 (k/1000)$ whenever $v_0 - s_2 (k/1000) \le 0$ is not certified (for any $U \in I_k$ with $v_0 - s_2(U - 12) > 0$, the exact value $v_0 - s_2(k/1000)$ is strictly positive and at least $v_0 - s_2(U - 12)$), and checks $0.2\, s_2 \ge v_0$.
2. *Tail constants and Riccati inequality (Lemma 16(1)).* Runs a $4 \times 4$ self-test of `conv2d_self_exact`, then computes the exact 2D self-convolution $H_0 * H_0$ on $[-2R, 2R]^2$ via Kronecker substitution in `flint.fmpz_poly` (width $4R + 1 = 1041$). Builds the exact integer tables for $b_m$, $q$, the $E_3$-excluded linear sum, $q_{\mathrm{neg}}$, $w_d$, $\alpha_t$, and the fourth term of Lemma 15, and checks their $D_4$-symmetry and $\ell^\infty$-support radii ($8, 5, 8, 8, 2, 5, 8$). Encloses $\Lambda_1$, $B_1$, $\delta_{L_0}$, $C_{\mathrm{lin}}$, $\varepsilon C_{\mathrm{quad}}$, and $\eta_{\mathrm{tail}} > 0$. Evaluates $M_\mu(u; h_0)$ via Lemma 15 (checking exact-integer nonnegativity at every site) and certifies strict positivity of the slack $\mathrm{sl}(u) := U_{\mathrm{tot}, 0} h_0(u) + \eta_{\mathrm{tail}} \varepsilon \tilde\psi(u) - \bigl(2(K h_0)(u) + b_m(u) + M_{\mathrm{lin}}(u; h_0) + M_\mu(u; h_0) + (\varepsilon + \delta_{L_0}) q_{\mathrm{neg}}(u)\bigr)$ at all `137025` octant sites $0 \le u_y \le u_x \le 522$, $u \ne (0, 0)$, also recording `min_rel` $:= \min_u \mathrm{sl}(u) / (\eta_{\mathrm{tail}} \varepsilon \tilde\psi(u))$.
3. *Gap bound.* Encloses $S_{\mathrm{ub}}$ and $\Delta_0 = \frac{1}{2} U_{\mathrm{tot}, 0} - 4 - S_{\mathrm{ub}}$ and checks $\Delta_0 \ge 23/100$.
4. *Polytope containment (Lemma 16(2)).* Verifies that $\mathcal{V}$ consists of $K_v = 72$ distinct strictly positive rational vectors in $\mathbb{R}^9$ with $v_4 = 1$ (`56` seed vertices plus the exact $16$ cross-polytope vertices $\mathbf{1} \pm \delta e_u$, $u \ne 4$), is $D_4$-closed, satisfies `tail_l1` $:= 8(\Lambda_{\sqrt{2}} - 1) < \delta$, and satisfies the strict $\ell^1$ inequality of Lemma 16(2) at all `34438` octant points $5 \le d_x \le 261$, $0 \le d_y \le d_x$ using the stored sparse nonnegative integer weights (14,613 nonempty entries with strictly increasing indices and sum $\le 10^6$; 19,825 empty entries corresponding to $t = 1$).
5. *Orbit enumeration and interval encoding.* Enumerates the canonical orbits of Lemma 10(3) and verifies exact multiplicity sums: $348$ near–near ($72 \cdot 71 = 5112$ ordered pairs), $666$ near–far ($72 \cdot 72 = 5184$), $361$ far–far ($72 \cdot 72 = 5184$), $12$ near–$*$ ($72$), and $12$ far–$*$ ($72$), each for $q_s \in \{0, 1\}$, plus $1$ orbit $(*, *)$ for $q_s = 1$, giving $2 \cdot 1399 + 1 = 2799$ box orbits (`Q1` $= 1400$, `Q0` $= 1399$). For each $0 < |u|_\infty \le 5$, forms the $D_4$-symmetric ball hull enclosing $[h(u), h(u) + \delta_{L_0}]$ and encodes $c_*(12)$, $v_0$, $h_{\mathrm{in}}$, and each box's $(p, q, \mathrm{ex}, \mathrm{ey}, r_0)$ as outward-rounded exact `int53` pairs $(\mathrm{lo}, \mathrm{hi})$ with a dyadic shift $s \in [0, 180]$ satisfying $\mathrm{lo} \le x \cdot 2^s \le \mathrm{hi}$ in `arb`.

### 8.2. Directed-rounding box PSD verification (`verify_box.cpp`, `iv.hpp`, `schur_cert.hpp`)

`verify.py` compiles `verify_box.cpp` into a temporary directory (making zero writes inside the package directory) with
```text
g++ -O2 -std=c++17 -Wall -Wextra -Werror -frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2 -fno-tree-vectorize
```
The C++ sources include no `<cmath>`, `<math.h>`, `<cassert>`, or `strtod`/`atof`, use only exact dyadic floating-point literals, and never switch away from `FE_UPWARD`. `main()` performs no floating-point operations and calls the out-of-line `iv::init_upward()` (which sets `FE_UPWARD`, clears floating-point exceptions, and checks directed-rounding arithmetic and `sqrt_up_checked`, including the subnormal $2^{-1074}$) before entering the out-of-line worker. Lower bounds are computed via negation under `FE_UPWARD` (e.g., `add_dn(a, b) = -((-a) + (-b))`, `mul_dn(a, b) = -((-a) * b)`), rational constants pass through `volatile double` to prevent compile-time round-to-nearest folding, `sqrt_up_checked` computes a library-free Heron upper bound verified by `mul_dn(r, r) >= x`, and `iv::check_fenv_clean()` verifies `FE_UPWARD` and the absence of `FE_INVALID`, `FE_OVERFLOW`, and `FE_DIVBYZERO` after every box and at exit. Before launching workers, `verify.py` executes `verify_box --selftest` (checking the $1/3$ enclosure and positive/negative dense-SPD, Schur-SPD, and Barta tests). Each worker parses strictly canonical `int53` tokens (rejecting any trailing non-whitespace bytes), scales $(\mathrm{lo}, \mathrm{hi})$ by the exact normal binary64 value $2^{-s}$ with `mul_dn`/`mul_up`, and outputs exact 16-hex-digit IEEE-754 binary64 bit patterns, which `verify.py` decodes to exact `arb` values (rejecting `NaN`/`Infinity`, malformed lines, and missing or duplicate box IDs).

For each box orbit, `verify_box.cpp` assembles rigorous interval enclosures of $(D_{\mathrm{ann}}, C_{\mathrm{hop}}, C_{\mathrm{tp}}, C_{\mathrm{cv}})$ using `SpanCache` (Lemma 11; checking bit-exact equality of rotated canonical near-endpoint vectors before reuse, with fallback to direct traversal), applies the spin-sector and spin-flip reductions (Lemma 12; verifying exact structural and sign symmetry of every sorted CSR Fock template), and runs Barta layer folding and `certify_fock` (Lemma 13) with the exact dyadic split `KEEP_FRAC` $= 1/64$ (`0x1p-6`) and `USE_FRAC` $= 63/64$ (`0x3fp-6`), both rounded down via `mul_dn`. The untrusted `box_hints` array (counts `385`, `1274`, `0`, `1140` for values $0, 1, 2, 3$) chooses only the order in which valid branches are attempted; every accepted box finishes either a complete single-shot $Q'_{q_s} \ge 0$ check or a complete two-case check (A).

Inside `schur_cert.hpp`, each off-diagonal interval $[\mathrm{lo}, \mathrm{hi}]$ of $Q_{11}$ is enclosed as a midpoint–radius pair $(m, r)$ with $r = \max(\mathrm{sub\_up}(\mathrm{hi}, m),\, \mathrm{sub\_up}(m, \mathrm{lo})) \ge 0$, so $|w - m| \le r$ for all $w \in [\mathrm{lo}, \mathrm{hi}]$. An untrusted batched scalar Jacobi-PCG produces a finite matrix $Y \in \mathbb{R}^{n_1 \times n_0}$ (with optional within-block warm-starting across the adaptive residual-tolerance ladder; no state is carried across boxes). For each entry $(i, j)$, starting from $a_0 := Q_{11, ii} Y_{ij} - T_{s, ij}$, `FE_UPWARD` accumulates $h \ge a_0.\mathrm{hi} + \sum_{k \ne i} m_{ik} Y_{kj}$, $l \ge -a_0.\mathrm{lo} + \sum_{k \ne i} (-m_{ik}) Y_{kj}$, and $\mathrm{rad} \ge \sum_{k \ne i} r_{ik} |Y_{kj}|$, checks finiteness and $-l \le h$, $\mathrm{rad} \ge 0$, and sets $|R_{ij}| \le \mathrm{add\_up}(\max(|h|, |l|), \mathrm{rad})$. From this, `r_2`, `r_n`, `y_n`, $M_Y$, $\mu_Y$, $y_{\mathrm{eff}}$, and `err` are enclosed in `FE_UPWARD` as in Lemma 13(4), `err` $\cdot I_{n_0}$ is subtracted from $S_0 Q_{00} S_0 - M_Y$ to form $A$, and `certify_dense_spd` computes an untrusted Cholesky factor $L$ of $\mathrm{mid}(A) - \tau I_{n_0}$ ($\tau \in \{2^{-8}, 2^{-10}, \dots, 2^{-26}\}$) and certifies $\min_i (E_{ii} - \sum_{j \ne i} |E_{ij}|) \ge \gamma > 0$ for $E = A - L L^\top$ in `FE_UPWARD`. Note that `err` is subtracted individually inside each block *before* certifying $A \ge \gamma I_{n_0}$: hence `max_err` below reflects the largest `err` over all accepted blocks (dominated by the $8$-site $P_b^{\mathrm{s}}$ blocks, which terminate at the coarse initial squared PCG residual tolerance `pcg_rtol2` $= 2^{-20}$ whenever their margin already exceeds `err`), while `min_marg` is the smallest post-subtraction Gershgorin margin $\gamma > 0$ at the first passing tolerance tier and shift $\tau$. Likewise, `min_brat` is the smallest downward-rounded ratio $\tilde d_\tau / d_\tau$ over outer folded-layer configurations with $t_\tau > 0$ (while `certify_barta` enforces $\tilde d_\tau > 0$ on every configuration, including $t_\tau = 0$).

### 8.3. Certified numerical outputs and proof of Theorem 1

The following values are reproduced verbatim from `check_output.txt` (run on x86-64 Linux with Python 3.13.18, `python-flint` 0.9.0, and GCC 15.2.0 via `python -W error -I -B -O verify.py --jobs 2` in a clean environment; exit code `0`, empty stderr, wall time `4408.121 s` [analytic `27.430 s`, boxes `4380.691 s`], user `8317.15 s`, sys `58.20 s`, peak per-process RSS `366788` KiB $\approx 358.2$ MiB):

| Quantity | Certified value in `check_output.txt` |
|---|---|
| Parameters | `U0 = 12/1`, `L0 = 10000`, `R = 260`, `R0 = 1000`, `scale_bits = 55`, `eps = 1/10000000000`, `v_dim = 151/1000`, `prec = 192 bits` |
| $c_*(12)$ | `[0.0785492658781233 +/- 4.63e-17]` |
| $U_{\mathrm{tot}}(12)$ | `[12.6283941270250 +/- 1.33e-14]` |
| Dimer identities / margin at $U = 12$ | `67` exact; $\ge$ `[0.0008981527962 +/- 4.90e-14]` |
| Dimer monotonicity (`200` sub, $[12, 12.2]$) | $\ge$ `[0.0009 +/- 5.12e-5]` |
| $h_1 = h(1, 0)$ | `[0.0880794807939072 +/- 4.71e-17]` |
| $\|h_0\|_1$ | `[0.798129947087894 +/- 2.46e-16]` |
| $\Lambda_1$ | `[1.00200200125050 +/- 1.10e-16]` |
| $B_1$ | `[3146038.67950940 +/- 1.13e-9]` |
| $\delta_{L_0}$ ($L \ge L_0$) | `[1.20240300300e-13 +/- 2.63e-25]` |
| $C_{\mathrm{lin}}$ | `[12.3508643467557 +/- 2.75e-14]` |
| $\varepsilon C_{\mathrm{quad}}$ | `[0.0430484677674 +/- 1.79e-14]` |
| $\eta_{\mathrm{tail}}$ | `[0.234481312501877 +/- 8.14e-17]` |
| $\max_v q_{\mathrm{neg}}(v)$ | `[4.70057056844 +/- 2.35e-12]` |
| Riccati octant ($0 < |u|_\infty \le 522$) | `137025` sites; `min_slack` = `[9.823568079e-12 +/- 3.21e-22]` at `(522, 522)`; `min_rel` = `[0.7982157954 +/- 3.37e-11]` at `(261, 0)` |
| Polytope ($K_v = 72 = 56 + 16$, $\delta = 1500/10000$) | `34438` octant pts; `tail_l1` = `[0.02265944530 +/- 1.76e-12]`; `min_slack` = `[0.004060349990 +/- 4.86e-13]` |
| $S_{\mathrm{ub}}$ | `[2.08360358410644 +/- 1.81e-15]` |
| $\Delta_0$ | `[0.230593479406055 +/- 1.86e-16]` (claimed $\ge 23/100$: `True`) |
| Slope lower bound $\frac{1}{2} - 4/A(12)^2$ | `[0.474055222738 +/- 2.86e-13]` (claimed $\ge 474/1000$: `True`) |
| C++ selftest | `SELFTEST OK 3fd5555555555555 3fd5555555555556 3f6ffffffffffc80 0000000000000000` |
| Boxes certified | `2799` (`Q1=1400`, `Q0=1399`, `B_split=2414`, single-shot `385`, `Q0_r6=1140`) |
| `min_marg` (box ID) | `[3.814255015e-6 +/- 3.91e-16]` (`id=1292`) |
| `max_err` / `min_brat` | `[0.01754433790 +/- 3.78e-12]` / `[0.01246352263 +/- 3.67e-12]` |
| `max_n0` / `total_pcg_it` | `896` / `57751738` |

*Proof of Theorem 1.* The `VERIFIED` execution of `verify.py` establishes hypotheses (1)–(4) of Lemma 16 for $L_0 = 10000$, together with $\Delta_0 \ge 23/100 = 0.23$ and $\frac{1}{2} - 4/A(12)^2 \ge 474/1000 = 0.474$. Hence, at $t = 1$, for every even integer $L \ge 10000$ and every $u \ge 12$,
$$
\delta_+^{(L)}(u) = \delta_-^{(L)}(u)
\ge 0.23 + \frac{u - 12}{2} - 4\bigl(c_*(12) - c_*(u)\bigr)
\ge 0.23 + 0.474\,(u - 12).
$$
For general $t > 0$ and $U \ge 12\,t$, factoring out $t$ from $H_U$ sets $u = U/t \ge 12$ and multiplies all eigenvalues by $t$, giving $\delta_+^{(L)}(U) = \delta_-^{(L)}(U) \ge \Delta(U) \ge 0.23\,t + 0.474\,(U - 12\,t)$. Setting $U = 12\,t$ gives $\delta_+^{(L)}(12\,t) = \delta_-^{(L)}(12\,t) \ge 0.23\,t$ and $\Delta_c^{(L)}(12\,t) = \delta_+^{(L)}(12\,t) + \delta_-^{(L)}(12\,t) \ge 0.46\,t$. (As a scope note, $L < 10000$, odd $L$, complex hopping phases, $|q| \ge 2$, and $B \ne 0$ are outside Theorem 1; as a consistency check, $0.23\,t$ is well below the finite-cluster pilot values quoted in #5003, which are not used here.) $\square$

---

## 9. Relation to earlier work

- **Grover, arXiv:2612.19847 (2026)**, *"Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs"*, proves (Eq. (2) and Appendix A.1) that at $B = 0$ and $\mu = U/2$ on any finite graph, if $U/2 > (1 + \sqrt{2}) W$ where $W = \|K\|_{\mathrm{op}}$ ($K_{ij} = |t_{ij}|$), then $E_0(V + q) - E_0(V) \ge \Delta |q|$ with $\Delta = \sqrt{(U/2 - W)^2 - 2 W^2}$. On $\Lambda_L$ ($L \ge 3$) with $|t_{ij}| = t$, $W = 4t$, giving the threshold $U > 8(1 + \sqrt{2})\,t \approx 19.3137\,t$, using a continuous-time doublon–holon curve expansion, an adaptive trace Hölder inequality, and Peierls' inequality $Z_{\Lambda \setminus S} \le Z_\Lambda$.
- **PC-90655 proposal (#5003) and earlier partial solutions (#5421, #5875)** in `OpenRSI-Foundation/physics-commons`: issue #5003 states the problem and records that uniform real hopping $t_{ij} = t > 0$ and every even $L \ge L_0$ with an explicit $L_0$ suffices for full success. Issue #5421 (accepted, AI-checked) introduced the zero-temperature double-matching IMS localization, a one-site vacancy bound with $A(u) = u + \sqrt{6}$, and weighted star monogamy of singlets to prove $\delta_\pm^{(L)}(U) \ge 0.61\,t + 0.487\,(U - 15.2\,t)$ for all $U \ge 15.2\,t$, all integers $L \ge 4$, and all complex hoppings $|t_{ij}| = t$. Issue #5875 (Jacob Damböck, `misterjac`, opened 2026-12-23, status open / awaiting review; only the issue text was read, and it is not relied upon here) builds on #5421 and reports a partial bound $E_0^{(L)}(L^2 + q) - E_0^{(L)}(L^2) \ge |q|\,[0.41\,t + 0.48\,(U - 14.7\,t)]$ for all $U \ge 14.7\,t$, all $L \ge 4$, all complex hoppings $|t_{ij}| = t$, and all integers $|q| \le L^2$, leaving the $U = 12\,t$ target and all four milestones open.
- **What is new here.** Everything in Sections 2–8 is proved from scratch in this document. Relative to #5421, reaching $U = 12\,t$ combines four new ingredients: (1) retaining the negative onsite slack $-U(\|b_- \phi\|^2 + \|b_+^\dagger \phi\|^2)$ in Lemma 4 to sharpen the one-site vacancy denominator from $U + \sqrt{6}$ to $U + 5/U$ (for even $L \ge 6$) and to prove the two-site dimer vacancy bound (Lemma 5(2)–(3), $v_0 = 0.151$ at $U = 12$) by absorbing the boundary cross term $c_X X$ into the same slack; (2) replacing edge-by-edge Cauchy–Schwarz and star monogamy with an exact $3 \times 3$ subpath decomposition (Lemma 9) keeping full fermionic $T_0$–$T_\pm$ coherence, Pauli blocking, and spin–charge competition inside every $3 \times 3$ box, together with greedy partitions of unity (Lemma 8), zero-sum diagonal/hopping/pair-creation redistributions, and the two-case $B$-reduction; (3) reducing infinitely many far-endpoint pairs to a finite $D_4$-closed rational polytope cone in $\mathbb{R}^9$ (Lemmas 10 and 16) with an exact $81$-point exclusion identity for $M_\mu$ (Lemma 15) and an explicit $\delta_{L_0}$ periodization enclosure; and (4) certifying every $3 \times 3$ box orbit in directed-rounding `FE_UPWARD` interval arithmetic via spanning-path separability (Lemma 11), spin-sector/spin-flip reduction (Lemma 12), singlet-norm-assisted block Barta layer folding, and a residual-certified Schur complement with Cholesky–Gershgorin (Lemma 13). Note that Grover's theorem covers $|q| \ge 2$, arbitrary graphs, nonzero Zeeman field, and finite temperature, and #5421 covers all $L \ge 4$ and arbitrary complex $|t_{ij}| = t$ for $U \ge 15.2\,t$ (and #5875 reports all $L \ge 4$, complex $|t_{ij}| = t$, and all $|q| \le L^2$ for $U \ge 14.7\,t$), whereas Theorem 1 addresses $q = \pm 1$ on $\Lambda_L$ for even $L \ge L_0$, uniform real hopping $t_{ij} = t$, and $B = 0$ at $U \ge 12\,t$.
