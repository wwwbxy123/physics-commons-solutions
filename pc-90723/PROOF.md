# Partial Results on PC-90723: Strict Quantitative Improvement of Gaussian Domination, Canting Susceptibility Lower Bound, and Rotor Tower Upper Bound for the 2D Spin-1/2 Square-Lattice Heisenberg Antiferromagnet

## Status and Scope

This document presents **partial results** toward PC-90723 (the two-dimensional spin-$1/2$ square-lattice Heisenberg antiferromagnet, Anderson's tower of states, and zero-temperature transverse susceptibility). It does **not** prove or disprove the main Task, Milestone 1 (exact Casimir ratios), or Milestone 2 (existence of the limit defining $\chi_\perp$). It establishes three rigorous theorems:

1. **Theorem 1 and Corollary 1.1 (unconditional):** A strict quantitative improvement of the zero-temperature Dyson–Lieb–Simon (DLS) Gaussian-domination bound for **all** $h \in \mathbb{R}$ and **all** even $L \ge 4$, replacing the constant $1/16$ by $1/16 - 10^{-6} = 62499/1000000$ (in fact $1/16 - 119 \times 10^{-8}$). This implies the unconditional upper bound $\limsup_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 \le 1/8 - 2 \times 10^{-6} = 62499/500000$ and the unconditional finite-volume excitation lower bound $L^2(E_S(L) - E_0(L)) \ge \frac{250000}{62499} S^2$ for all even $L \ge 4$ and all $S \in \{0, 1, \dots, L^2/2\}$ (strictly exceeding $(4 + 6.4 \times 10^{-5}) S^2$ for all $S \ge 1$).
2. **Theorem 2 (unconditional inequality; conditional positivity):** A tightened canting lower bound replacing the elementary factor $1/4$ in $\liminf_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 \ge (m^*)^2/4$ by $1/\gamma = (\sqrt{13}-1)/6 \in (0.43425, 0.43426)$ (where $\gamma = (1+\sqrt{13})/2$), a factor-of-$2(\sqrt{13}-1)/3 \in (1.7370, 1.7371)$ improvement, proved both directly from the finite-volume staggered magnetization $m^* = \limsup_{L \to \infty,\, L \text{ even}} m_s(L)$ and from any state of energy density $e_0(0)$ with staggered magnetization $m_{\mathrm{sb}}$. The inequality itself is unconditional; strict positivity is conditional on $m^* > 0$ (or $m_{\mathrm{sb}} > 0$).
3. **Theorem 3 (conditional on Néel long-range order):** An explicit asymptotic upper bound on $L^2(E_S(L) - E_0(L))$ for every fixed integer $S \ge 1$, assuming $m_* = \liminf_{L \to \infty,\, L \text{ even}} m_s(L) > 0$, with leading $S^2$ coefficient $\gamma/(2 m_*^2)$ (equivalently $\gamma/m_*^2$ in $2L^2(E_S - E_0)/(S(S+1))$), namely
   $$\limsup_{L \to \infty,\, L \text{ even}} L^2\bigl(E_S(L) - E_0(L)\bigr) \le \frac{1}{m_*^2}\left[4|e_0(0)| + \frac{1+\sqrt{13}}{4}\bigl(S(S+1) - 2\bigr)\right],$$
   and $\limsup_{L \to \infty,\, L \text{ even}} L^2(E_S(L) - E_0(L)) \le \frac{1+\sqrt{13}}{4 m^2} S(S+1)$ under the additional radial-concentration hypothesis $\lim_{L \to \infty} \langle \Phi_0, (\mathbf{n}_L^2 - m^2)^2 \Phi_0 \rangle = 0$ with $m > 0$. By an unconditional $2 \times 2$ plaquette variational bound $e_0(L) \le -197/338$, one has $\frac{1+\sqrt{13}}{2} < \frac{394}{169} \le 4|e_0(0)|$, so the general bound is strictly smaller than $\frac{2|e_0(0)|}{m_*^2} S(S+1)$ for every $S \ge 2$, and the radially concentrated bound strictly improves $\frac{4|e_0(0)|}{m^2}$ even at $S = 1$.

No proof here relies on any unrefereed claim of Néel long-range order. Numerical consequences of plugging unrefereed 2026 lower bounds into Theorem 2 are separated into a conditional remark with their unrefereed status stated explicitly.

All numerical inequalities and finite-matrix algebraic checks referenced by the proofs are certified in exact integer and rational arithmetic (`fractions.Fraction` and exact `math` integer functions, with no floating-point numbers, no complex literals, and no `assert` statements) by `verify.py`.

---

## 1. Model, Notation, and Preliminaries

Let $L \ge 4$ be an even integer, and let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the periodic square lattice with $V = L^2$ vertices and undirected nearest-neighbor edge set $E = E(\Lambda_L)$, $|E| = 2V$. Because $L \ge 4$ is even, $\Lambda_L$ is a simple (no loops, no parallel edges), $4$-regular, connected, bipartite graph with bipartition $\Lambda_L = A \sqcup B$,
$$A = \{(x_1, x_2) \in \Lambda_L : x_1 + x_2 \equiv 0 \pmod 2\}, \qquad B = \{(x_1, x_2) \in \Lambda_L : x_1 + x_2 \equiv 1 \pmod 2\},$$
with $|A| = |B| = V/2$. Write $\eta_i = +1$ for $i \in A$ and $\eta_i = -1$ for $i \in B$. Orient every edge $e \in E$ from its unique endpoint $x(e) \in A$ to its unique endpoint $y(e) \in B$, writing $e = (x, y)$. For $i \in \Lambda_L$, let $N(i) \subset \Lambda_L$ be its $4$ nearest neighbors, $N[i] = \{i\} \cup N(i)$, and $E_i \subset E$ the $4$ edges incident to $i$. For $Y \subset \Lambda_L$, write $N[Y] = \bigcup_{i \in Y} N[i]$, $E_{\mathrm{int}}(Y) = \{e \in E : e \subset Y\}$ (edges with both endpoints in $Y$), and $E(Y) = \{e \in E : e \cap Y \ne \emptyset\}$ (edges with at least one endpoint in $Y$).

The Hilbert space is $\mathcal{H} = \bigotimes_{i \in \Lambda_L} \mathbb{C}^2$, equipped with the standard inner product $\langle \xi, \zeta \rangle$ (conjugate-linear in the first slot, linear in the second) and operator norm $\|\cdot\|$ (spectral norm). At each site $i \in \Lambda_L$, let $\mathbf{S}_i = (S_i^1, S_i^2, S_i^3) = \frac{1}{2}(\sigma_i^1, \sigma_i^2, \sigma_i^3)$ be the spin-$1/2$ operators acting on the $i$-th factor in the standard $S^3$-basis $\{|\uparrow\rangle, |\downarrow\rangle\}$ (we identify indices $1,2,3$ with $x,y,z$). They satisfy $(S_i^a)^\dagger = S_i^a$, $\|S_i^a\| = 1/2$, $[S_i^a, S_j^b] = i \delta_{ij} \sum_{c=1}^3 \varepsilon_{abc} S_i^c$, and the entrywise spin-reversal identity
$$\sigma_2 \overline{S^a} \sigma_2 = -S^a \qquad (a \in \{1, 2, 3\}), \tag{1.1}$$
where $\overline{X}$ denotes the entrywise complex conjugate in the standard basis and $\sigma_2^2 = I_2$.

Set $h_e = \mathbf{S}_x \cdot \mathbf{S}_y = \sum_{a=1}^3 S_x^a S_y^a$ for $e = (x, y) \in E$. Since $(\mathbf{S}_x + \mathbf{S}_y)^2$ has eigenvalues $0$ (singlet) and $2$ (triplet), $h_e = \frac{1}{2}(\mathbf{S}_x + \mathbf{S}_y)^2 - \frac{3}{4} I$ has spectrum $\{-3/4, 1/4\}$ and $\|h_e\| = 3/4$. Define
$$H_L = \sum_{e \in E} h_e, \qquad \mathbf{S}_{\mathrm{tot}} = \sum_{i \in \Lambda_L} \mathbf{S}_i, \qquad M = S_{\mathrm{tot}}^3, \qquad \mathbf{O}_L = \sum_{i \in \Lambda_L} \eta_i \mathbf{S}_i, \qquad \mathbf{n}_L = \frac{1}{V} \mathbf{O}_L.$$
We also write $\mathbf{S}_A = \sum_{x \in A} \mathbf{S}_x$ and $\mathbf{S}_B = \sum_{y \in B} \mathbf{S}_y$, so $\mathbf{S}_{\mathrm{tot}} = \mathbf{S}_A + \mathbf{S}_B$ and $\mathbf{O}_L = \mathbf{S}_A - \mathbf{S}_B$.

For $S \in \{0, 1, \dots, V/2\}$, let $E_S(L)$ be the lowest eigenvalue of $H_L$ on the eigenspace $\mathbf{S}_{\mathrm{tot}}^2 = S(S+1)$, and put $e_0(L) = E_0(L)/V$. For $h \in \mathbb{R}$, set
$$E(L, h) = \min \operatorname{spec}(H_L - h M), \qquad e_0(h) = \lim_{L \to \infty,\, L \text{ even}} \frac{E(L, h)}{L^2},$$
where existence of the limit $e_0(h)$ for all $h \in \mathbb{R}$ is standard (as recorded in the PC-90723 problem statement). By the Lieb–Mattis theorem (also recorded in the problem statement and in Tasaki [2, Section 3.2]), the ground state $\Phi_0 = \Phi_{0, L}$ of $H_L$ is a unique unit singlet ($\mathbf{S}_{\mathrm{tot}} \Phi_0 = 0$, unique up to phase), and $E_0(L) = E(L, 0)$. Define
$$R_L = \mathbf{n}_L \cdot \mathbf{n}_L = \sum_{a=1}^3 n_{L, a}^2, \qquad m_s(L)^2 = \langle \Phi_0, R_L \Phi_0 \rangle,$$
$$m_* = \liminf_{L \to \infty,\, L \text{ even}} m_s(L), \qquad m^* = \limsup_{L \to \infty,\, L \text{ even}} m_s(L).$$

We note the elementary uniform operator bound on $R_L$: since $[\mathbf{S}_A, \mathbf{S}_B] = 0$, $\mathbf{O}_L^2 + \mathbf{S}_{\mathrm{tot}}^2 = 2\mathbf{S}_A^2 + 2\mathbf{S}_B^2$. Because $\mathbf{S}_A$ and $\mathbf{S}_B$ are each sums of $V/2$ spin-$1/2$ operators, their maximum total spin is $V/4$, so $\mathbf{S}_A^2, \mathbf{S}_B^2 \le \frac{V}{4}(\frac{V}{4} + 1) I$. Since $\mathbf{S}_{\mathrm{tot}}^2 \ge 0$, dividing by $V^2$ gives
$$0 \le R_L \le \left(\frac{1}{4} + \frac{1}{V}\right) I \qquad \text{(in particular, } 0 \le R_L \le \frac{5}{16} I \le I \text{ for all even } L \ge 4\text{)}, \tag{1.2}$$
and hence $0 \le m_* \le m^* \le 1/2$.

Note that the proof of Theorem 1 bounds $E(L, h)$ directly relative to $E(L, 0) = \min \operatorname{spec}(H_L)$ using only $E(L, -h) = E(L, h)$ (from the unitary rotation $e^{i \pi S_{\mathrm{tot}}^1}$, which preserves $H_L$ and maps $M \mapsto -M$). Identifying $E_0(L) = E(L, 0)$ in (2.1) and Corollary 1.1(2) uses the Lieb–Mattis theorem, while the remaining step in Corollary 1.1(2) uses only $\mathrm{SU}(2)$ invariance of $H_L$ (every spin-$S$ multiplet of $\mathbf{S}_{\mathrm{tot}}$ with eigenvalue $E_S(L)$ contains a highest-weight unit vector $v$ with $M v = S v$).

---

## 2. Statements of Main Results

**Theorem 1 (Strict improvement of zero-temperature Gaussian domination; unconditional).** *Set $\varepsilon_0 = 10^{-6}$ (more sharply, $\varepsilon_1 = 119 \times 10^{-8}$). For every even integer $L \ge 4$ and every $h \in \mathbb{R}$,*
$$E(L, h) \ge E_0(L) - \left(\frac{1}{16} - \varepsilon_1\right) L^2 h^2 \ge E_0(L) - \frac{62499}{1000000} L^2 h^2, \tag{2.1}$$
*with strict inequality whenever $h \ne 0$.*

**Corollary 1.1 (Unconditional susceptibility upper bound and tower lower bound).**
1. *For every $h \in \mathbb{R}$, $e_0(0) - e_0(h) \le \left(\frac{1}{16} - \varepsilon_1\right) h^2 \le \frac{62499}{1000000} h^2$. In particular,*
   $$\limsup_{h \downarrow 0} \frac{2\bigl(e_0(0) - e_0(h)\bigr)}{h^2} \le \frac{1}{8} - 2\varepsilon_0 = \frac{62499}{500000} = 0.124998$$
   *(more sharply, $\le \frac{1}{8} - 2\varepsilon_1 = 0.12499762$).*
2. *For every even integer $L \ge 4$ and every unit vector $v \in \mathcal{H}$,*
   $$\langle v, H_L v \rangle - E_0(L) \ge \frac{250000}{62499} \frac{\langle v, M v \rangle^2}{L^2}. \tag{2.2}$$
   *In particular, for every $S \in \{0, 1, \dots, L^2/2\}$,*
   $$L^2\bigl(E_S(L) - E_0(L)\bigr) \ge \frac{250000}{62499} S^2 = \left(4 + \frac{4}{62499}\right) S^2,$$
   *which is strictly greater than $(4 + 6.4 \times 10^{-5}) S^2$ for every $S \ge 1$.*

*Proof of Corollary 1.1 from Theorem 1.* Part 1 follows by dividing (2.1) by $L^2$ and sending $L \to \infty$ along even integers. For Part 2, put $c = \frac{1}{16} - \varepsilon_0 = \frac{62499}{1000000} > 0$. By (2.1), for any unit vector $v \in \mathcal{H}$ and any $h \in \mathbb{R}$, $\langle v, H_L v \rangle - h \langle v, M v \rangle \ge E_0(L) - c L^2 h^2$. Choosing $h = \langle v, M v \rangle / (2 c L^2)$ yields $\langle v, H_L v \rangle - E_0(L) \ge \langle v, M v \rangle^2 / (4 c L^2)$, and $\frac{1}{4c} = \frac{250000}{62499} = 4 + \frac{4}{62499} > 4 + \frac{4}{62500} = 4 + 6.4 \times 10^{-5}$ (checked in `verify.py`). Since $H_L$ commutes with $\mathbf{S}_{\mathrm{tot}}$, any $\mathbf{S}_{\mathrm{tot}}^2 = S(S+1)$ eigenspace with eigenvalue $E_S(L)$ contains a unit vector $v$ with $M v = S v$, giving the final bound. $\square$

For Theorems 2 and 3, define the constant
$$\gamma := \frac{1 + \sqrt{13}}{2} \in (2.3027756377,\; 2.3027756378), \qquad \frac{1}{\gamma} = \frac{\sqrt{13} - 1}{6} \in (0.4342585459,\; 0.4342585460). \tag{2.3}$$

**Theorem 2 (Improved canting susceptibility lower bound).**
1. *(Unconditional inequality in terms of finite-volume LRO.) For every $h \in \mathbb{R}$ with $|h| \le 1 + \sqrt{13} = 2\gamma$,*
   $$e_0(0) - e_0(h) \ge \frac{\sqrt{13} - 1}{12} (m^*)^2 h^2. \tag{2.4}$$
   *Consequently,*
   $$\liminf_{h \downarrow 0} \frac{2\bigl(e_0(0) - e_0(h)\bigr)}{h^2} \ge \frac{\sqrt{13} - 1}{6} (m^*)^2. \tag{2.5}$$
2. *(Infinite-volume symmetry-breaking form.) Let $\omega$ be a state on the quasi-local spin-$1/2$ algebra over $\mathbb{Z}^2$ for which there exists a sequence of even integers $L_k \to \infty$ such that, on the open boxes $B_L = \{0, \dots, L-1\}^2$ with open-boundary Heisenberg Hamiltonian $H_{B_L}^{\mathrm{open}}$ and staggered spin $\mathbf{O}_{B_L} = \sum_{x \in B_L} (-1)^{x_1+x_2} \mathbf{S}_x$,*
   $$\limsup_{k \to \infty} \frac{1}{L_k^2} \omega\bigl(H_{B_{L_k}}^{\mathrm{open}}\bigr) \le e_0(0) \qquad \text{and} \qquad \liminf_{k \to \infty} \frac{1}{L_k^2} \bigl|\omega(\mathbf{O}_{B_{L_k}})\bigr| \ge m_{\mathrm{sb}} \ge 0$$
   *(in particular, this holds for any periodic infinite-volume ground state of energy density $e_0(0)$ and staggered magnetization in the same direction, i.e., $\omega((-1)^{x_1+x_2} \mathbf{S}_x) = m_{\mathrm{sb}} \mathbf{u}$ for a single unit vector $\mathbf{u} \in \mathbb{S}^2$). Then (2.4) and (2.5) hold with $m^*$ replaced by $m_{\mathrm{sb}}$.*
3. *Remark:* The same proof yields (2.5) with $1/\gamma$ replaced by $1/\min(\gamma, 2|e_0(0)| + 1)$.

Since $\frac{1}{\gamma} / \frac{1}{4} = \frac{2(\sqrt{13}-1)}{3} \in (1.7370, 1.7371)$, Theorem 2 improves the constant $1/4$ in the problem statement by more than $73.7\%$. Strict positivity of the right-hand side holds conditionally on $m^* > 0$ (or $m_{\mathrm{sb}} > 0$).

**Theorem 3 (Improved 2D rotor tower upper bound; conditional on LRO).** *Unconditionally, for every even integer $L \ge 4$,*
$$-\frac{3}{4} \le e_0(L) \le -\frac{197}{338}, \qquad \text{and hence} \qquad \frac{3}{4} \ge |e_0(0)| \ge \frac{197}{338}, \qquad 4|e_0(0)| \ge \frac{394}{169} > \frac{1 + \sqrt{13}}{2} = \gamma. \tag{2.6}$$
1. *Suppose $m_* = \liminf_{L \to \infty,\, L \text{ even}} m_s(L) > 0$. Then for every fixed integer $S \ge 1$,*
   $$\limsup_{L \to \infty,\, L \text{ even}} m_s(L)^2 L^2\bigl(E_S(L) - E_0(L)\bigr) \le 4|e_0(0)| + \frac{1 + \sqrt{13}}{4}\bigl(S(S+1) - 2\bigr), \tag{2.7}$$
   *and hence*
   $$\limsup_{L \to \infty,\, L \text{ even}} L^2\bigl(E_S(L) - E_0(L)\bigr) \le \frac{1}{m_*^2}\left[4|e_0(0)| + \frac{1 + \sqrt{13}}{4}\bigl(S(S+1) - 2\bigr)\right]. \tag{2.8}$$
   *In particular, by (2.6), the right-hand side of (2.8) is strictly smaller than $\frac{2|e_0(0)|}{m_*^2} S(S+1)$ for every $S \ge 2$, and is at most $\frac{1}{m_*^2}\left[3 + \frac{1+\sqrt{13}}{4}(S(S+1)-2)\right]$ for every $S \ge 1$. (More generally, without assuming $m_* > 0$, (2.7) holds along any sequence of even $L_k \to \infty$ with $\liminf_{k \to \infty} m_s(L_k) > 0$.)*
2. *Suppose in addition that there exists $m > 0$ such that $\mathbf{n}_L^2 \to m^2$ in probability in $\Phi_0$, equivalently $\lim_{L \to \infty,\, L \text{ even}} \langle \Phi_0, (R_L - m^2)^2 \Phi_0 \rangle = 0$. Then for every fixed integer $S \ge 1$,*
   $$\limsup_{L \to \infty,\, L \text{ even}} L^2\bigl(E_S(L) - E_0(L)\bigr) \le \frac{1 + \sqrt{13}}{4 m^2} S(S+1), \tag{2.9}$$
   *equivalently $\limsup_{L \to \infty,\, L \text{ even}} \frac{2 L^2(E_S(L) - E_0(L))}{S(S+1)} \le \frac{1+\sqrt{13}}{2 m^2}$, which by (2.6) is strictly smaller than $\frac{4|e_0(0)|}{m^2}$ even at $S = 1$.*

---

## 3. Proof of Theorem 1

### 3.1. Overview of the strategy

In a fixed imaginary-time slab of width $\delta > 0$ divided into $N$ discrete bins, we represent the transfer matrix as a bipartite tensor network with symmetrized single-site spin tensors on $A$ and $B$ linked by operators $U_e$ on a finite-dimensional $N$-bin link space $\mathcal{F}_N = (\mathbb{C}^4)^{\otimes N}$. Taking $U_e = I$ reproduces $e^{-\delta H_L}$ as $N \to \infty$, while a single-bin Weyl rotation $W_N$ reproduces $e^{-\delta b^2 V / 16} e^{\delta(-H_L + b M)}$. Reflection positivity across bond-bisecting planes shows that $\|K_N(\mathbf{U})\| \le \|K_N(\mathbf{I})\|$ for *arbitrary* contractions $U_e$ on $\mathcal{F}_N$ (Lemma 1).

At $t = 0$, the choice $U_e = W_N$ yields the standard DLS bound $E_0(L) - E(L, b) \le V b^2/16$. To beat $1/16$ for $h = b + t$ ($t = \alpha h$, $b = (1-\alpha) h$), we perturb $W_N$ to a unitary $U_N(t) = e^{t G_N} W_N$, where $G_N = G_{2,N} + G_{3,N}$ is skew-Hermitian. The bilinear generator $G_{2,N}$ inserts antisymmetric time-ordered pairs $S_i^1(r) S_i^2(s) - S_i^2(r) S_i^1(s)$ whose equal-time commutator $[S_i^1, S_i^2] = i S_i^3$ generates the extra Zeeman term $\delta t M$ at order $t$ without changing the vacuum amplitude $\ell_N(0)$ at order $t$. Integrating by parts from $r$ down to $s$ produces an $O(\delta^2)$ two-site cross-product term; the three-mark generator $G_{3,N}$ cancels this term **identically** on every subset $X \subset \Lambda_L$, leaving only an $O(t b \delta^2)$ error. A non-commutative operator polymer expansion, bounded via a Stinespring/Cauchy–Schwarz site-tensor estimate and multi-variable polydisc Cauchy–Möbius estimates, gives $\|S_{\Lambda_L}(t)^{-1}\| \le \exp(O(V(t^2 + t b \delta^2)))$. For $\delta \ll 1$ and $t = \alpha h$ with $\alpha \ll \delta$, the linear gain $b^2/16 = h^2(1/16 - \alpha/8 + \alpha^2/16)$ strictly exceeds the $O(t^2/\delta + t b \delta)$ cost.

### 3.2. Discrete-time link space and reflection positivity

Fix even $L \ge 4$, $\delta > 0$, and an integer $N \ge 2$. Let $\mathbb{C}^4$ have standard orthonormal basis $\{|0\rangle, |1\rangle, |2\rangle, |3\rangle\}$ and matrix units $E_{pq} = |p\rangle\langle q|$. Define the $N$-bin link Hilbert space
$$\mathcal{F}_N := (\mathbb{C}^4)^{\otimes N},$$
with standard orthonormal basis $\{|w\rangle = |w_0\rangle \otimes \cdots \otimes |w_{N-1}\rangle : w = (w_0, \dots, w_{N-1}) \in \{0, 1, 2, 3\}^N\}$ and vacuum vector $|\mathbf{0}\rangle := |0, \dots, 0\rangle$. For $w \in \{0,1,2,3\}^N$, let $|w| := |\{r \in \{0, \dots, N-1\} : w_r \ne 0\}|$ be the number of nonempty marks, and decompose $\mathcal{F}_N = \bigoplus_{k=0}^N \mathcal{F}_{N, k}$ into orthogonal sectors $\mathcal{F}_{N, k} := \operatorname{span}\{|w\rangle : |w| = k\}$, with orthogonal projections $\Pi_k : \mathcal{F}_N \to \mathcal{F}_{N, k}$.

Write $n_i^p := \eta_i S_i^p$ ($p \in \{1, 2, 3\}$) for the staggered single-site spin, so $H_L = -\sum_{e=(x,y) \in E} \sum_{p=1}^3 n_x^p n_y^p$. For a vector of complex site weights $z = (z_i)_{i \in \Lambda_L} \in \mathbb{C}^{\Lambda_L}$, define the $2 \times 2$ matrices
$$X_i^{(0)}(z_i) := I_2, \qquad X_i^{(p)}(z_i) := z_i \sqrt{\frac{\delta}{N}}\, n_i^p \qquad (p \in \{1, 2, 3\}).$$
For $i \in \Lambda_L$ and a single-bin $4$-tuple $\mathbf{p} = (p_e)_{e \in E_i} \in \{0, 1, 2, 3\}^{E_i}$, define the symmetrized single-bin matrix
$$\Sigma_i(\mathbf{p}; z_i) := \frac{1}{24} \sum_{\pi} X_i^{(p_{\pi(1)})}(z_i) X_i^{(p_{\pi(2)})}(z_i) X_i^{(p_{\pi(3)})}(z_i) X_i^{(p_{\pi(4)})}(z_i),$$
summed over all $24$ bijections $\pi : \{1, 2, 3, 4\} \to E_i$. For a $4$-tuple of link histories $\mathbf{w}_i = (w^{(e)})_{e \in E_i} \in (\{0, 1, 2, 3\}^N)^{E_i}$, writing $\mathbf{w}_{i, r} := (w_r^{(e)})_{e \in E_i}$, define the time-ordered site tensor (later bins on the left)
$$T_i(\mathbf{w}_i; z_i) := \Sigma_i(\mathbf{w}_{i, N-1}; z_i) \Sigma_i(\mathbf{w}_{i, N-2}; z_i) \cdots \Sigma_i(\mathbf{w}_{i, 0}; z_i) \in \operatorname{End}(\mathbb{C}^2).$$
Observe four immediate properties:
1. *(Zero weight)* $T_i(\mathbf{w}_i; 0) = I_2 \prod_{e \in E_i} \delta_{w^{(e)}, \mathbf{0}}$.
2. *(Hermiticity at $z_i = 1$)* Each $\Sigma_i(\mathbf{p}; 1)$ is Hermitian, so $T_i(\mathbf{w}_i; 1)^\dagger = T_i(\tau(\mathbf{w}_i); 1)$, where $\tau(w) := (w_{N-1}, \dots, w_0)$ acts componentwise on $\mathbf{w}_i$.
3. *(Edge-permutation and spin-reversal covariance at $z = \mathbf{1}$)* $\Sigma_i(\mathbf{p}; 1)$ depends only on the multiset of marks $\{p_e : e \in E_i\}$. Because $M \mapsto \sigma_2 \overline{M} \sigma_2$ is a conjugate-linear algebra automorphism of $\operatorname{End}(\mathbb{C}^2)$ and $\sigma_2 \overline{n_i^p} \sigma_2 = -n_i^p$ by (1.1), whenever $j \in \Lambda_L$ satisfies $\eta_j = -\eta_i$ and $\phi : E_i \to E_j$ is a bijection,
   $$\sigma_2 \overline{T_i(\mathbf{w}_i; 1)} \sigma_2 = T_j(\phi_* \mathbf{w}_i; 1), \qquad (\phi_* \mathbf{w}_i)_{\phi(e)} := w^{(e)}. \tag{3.1}$$
4. *(Norm bound)* Since $\|X_i^{(p)}(z_i)\| = \frac{|z_i|}{2}\sqrt{\delta/N}$ for $p \in \{1, 2, 3\}$ and $1$ for $p = 0$, the triangle inequality gives
   $$\|T_i(\mathbf{w}_i; z_i)\| \le \prod_{e \in E_i} \left(\frac{|z_i|}{2} \sqrt{\frac{\delta}{N}}\right)^{|w^{(e)}|}. \tag{3.2}$$

Given a family $\mathbf{U} = (U_e)_{e \in E}$ of operators $U_e \in \operatorname{End}(\mathcal{F}_N)$ with matrix entries $U_e(w, w') = \langle w | U_e | w' \rangle$, define the slab operator on $\mathcal{H} = \mathcal{H}_A \otimes \mathcal{H}_B$ ($\mathcal{H}_A = \bigotimes_{x \in A} \mathbb{C}^2$, $\mathcal{H}_B = \bigotimes_{y \in B} \mathbb{C}^2$) by
$$K_N(\mathbf{U}; z) := \sum_{\substack{(w_e)_{e \in E} \\ (w'_e)_{e \in E}}} \left(\prod_{e \in E} U_e(w_e, w'_e)\right) \left(\bigotimes_{x \in A} T_x(\mathbf{w}_x; z_x)\right) \otimes \left(\bigotimes_{y \in B} T_y(\mathbf{w}'_y; z_y)\right),$$
where $\mathbf{w}_x = (w_e)_{e \in E_x}$ and $\mathbf{w}'_y = (w'_e)_{e \in E_y}$. Abbreviate $K_N(\mathbf{U}) := K_N(\mathbf{U}; \mathbf{1})$ (where $\mathbf{1}$ is the all-ones vector) and $\mathbf{I} = (I_{\mathcal{F}_N})_{e \in E}$.

**Lemma 1 (Reflection-positivity contraction bound).** *For every family $\mathbf{U} = (U_e)_{e \in E}$ of contractions ($\|U_e\| \le 1$ for all $e \in E$),*
$$\|K_N(\mathbf{U})\| \le \|K_N(\mathbf{I})\|. \tag{3.3}$$

*Proof.* Let $\mathcal{R} \in \operatorname{End}(\mathcal{F}_N)$ be the real-orthogonal time-reversal involution $\mathcal{R}|w\rangle = |\tau(w)\rangle$. By property 2 and relabeling $w_e \mapsto \tau(w_e)$, $w'_e \mapsto \tau(w'_e)$, we have $K_N(\mathbf{U})^\dagger = K_N(\mathbf{U}^\sharp)$, where $U_e^\sharp := \mathcal{R} \overline{U_e} \mathcal{R}$ satisfies $\|U_e^\sharp\| = \|\overline{U_e}\| = \|U_e\| \le 1$. (In particular, $K_N(\mathbf{I})$ is Hermitian.)

Fix any integer $m \ge 1$ and set $\mathcal{G} := \mathcal{F}_N^{\otimes 2m}$, with orthonormal basis $|W\rangle = |w^{(1)}, \dots, w^{(2m)}\rangle$. For $i \in \Lambda_L$ and $\mathbf{W}_i = (W_e)_{e \in E_i}$, define
$$C_i(\mathbf{W}_i) := \operatorname{Tr}_{\mathbb{C}^2}\!\bigl(T_i(\mathbf{w}_i^{(2m)}; 1) T_i(\mathbf{w}_i^{(2m-1)}; 1) \cdots T_i(\mathbf{w}_i^{(1)}; 1)\bigr) \in \mathbb{C},$$
and for any family $\mathbf{V} = (V_e)_{e \in E}$ with $V_e \in \operatorname{End}(\mathcal{G})$, define
$$Z(\mathbf{V}) := \sum_{(W_e), (W'_e)} \left(\prod_{e \in E} V_e(W_e, W'_e)\right) \left(\prod_{x \in A} C_x(\mathbf{W}_x)\right) \left(\prod_{y \in B} C_y(\mathbf{W}'_y)\right).$$
Taking $V_e^{(0)} := (U_e \otimes U_e^\sharp)^{\otimes m}$ gives $\|V_e^{(0)}\| = \|U_e\|^{2m} \le 1$ and, by $\operatorname{Tr}(\bigotimes_i M_i) = \prod_i \operatorname{Tr}(M_i)$, $Z(\mathbf{V}^{(0)}) = \operatorname{Tr}_{\mathcal{H}}[(K_N(\mathbf{U})^\dagger K_N(\mathbf{U}))^m]$. Likewise $Z(\mathbf{I}_{\mathcal{G}}) = \operatorname{Tr}_{\mathcal{H}}[K_N(\mathbf{I})^{2m}] \ge 0$.

Let $\theta : \Lambda_L \to \Lambda_L$ be a bond-bisecting reflection on the torus: either $\theta(x_1, x_2) = (2a + 1 - x_1 \bmod L, x_2)$ or $\theta(x_1, x_2) = (x_1, 2a + 1 - x_2 \bmod L)$ for some $a \in \mathbb{Z}/L\mathbb{Z}$. Since $L \ge 4$ is even, $\theta$ is a fixed-point-free graph automorphism swapping $A$ and $B$ ($\eta_{\theta(i)} = -\eta_i$). In the vertical case, setting $\Lambda_+ = \{(x_1, x_2) : x_1 \in \{a+1, \dots, a + L/2\} \bmod L\}$ and $\Lambda_- = \theta(\Lambda_+)$ partitions $\Lambda_L = \Lambda_+ \sqcup \Lambda_-$ (analogously in the horizontal case). The edge set partitions as $E = E_+ \sqcup E_- \sqcup E_0$, where $E_\pm = E_{\mathrm{int}}(\Lambda_\pm)$ satisfy $\theta(E_+) = E_-$ with orientation reversal ($\theta(x, y) = (\theta(y), \theta(x))$ since $\theta(y) \in A, \theta(x) \in B$), and every $e \in E_0$ joins a site $i_+(e) \in \Lambda_+$ to $i_-(e) = \theta(i_+(e)) \in \Lambda_-$ (so $\theta(e) = e$). Every edge of $E$ lies in $E_0$ for some such $\theta$.

By (3.1), $\sigma_2^2 = I_2$, and cyclicity of trace, $\overline{C_i(\mathbf{W}_i)} = C_{\theta(i)}(\theta_* \mathbf{W}_i)$ for every $i \in \Lambda_L$. Put $\mathcal{G}_0 := \bigotimes_{e \in E_0} \mathcal{G}$. For a tuple $\mathbf{u} = (u_e)_{e \in E_0}$ of basis states of $\mathcal{G}$, define $f_+(\mathbf{u}; \mathbf{V}_+)$ to be the sum over $(W_e, W'_e)_{e \in E_+}$ of $(\prod_{e \in E_+} V_e(W_e, W'_e)) (\prod_{i \in \Lambda_+} C_i(\mathbf{W}_i))$ with the leg at $i_+(e)$ fixed to $u_e$ for each $e \in E_0$, and define $f_-(\mathbf{u}; \mathbf{V}_-)$ analogously on $\Lambda_-, E_-$. For $e \in E_0$, set $\widetilde{V}_e := V_e$ if $i_+(e) \in A$ and $\widetilde{V}_e := V_e^{\mathsf{T}}$ if $i_+(e) \in B$ (so $\|\widetilde{V}_e\| = \|V_e\|$). Then
$$Z(\mathbf{V}) = \left\langle \overline{f_+(\cdot; \mathbf{V}_+)},\; \left(\bigotimes_{e \in E_0} \widetilde{V}_e\right) f_-(\cdot; \mathbf{V}_-) \right\rangle_{\mathcal{G}_0}.$$
Taking complex conjugates in $f_+(\mathbf{u}; \mathbf{V}_+)$ and substituting $\widehat{W}_{\theta(e)} = W'_e$, $\widehat{W}'_{\theta(e)} = W_e$ for $e \in E_+$ gives $\overline{V_e(W_e, W'_e)} = V_e^\dagger(\widehat{W}_{\theta(e)}, \widehat{W}'_{\theta(e)})$ and hence $\overline{f_+(\mathbf{u}; \mathbf{V}_+)} = f_-(\mathbf{u}; \mathbf{V}_+^{\mathrm{ref}})$, where $(\mathbf{V}_+^{\mathrm{ref}})_{\theta(e)} := V_e^\dagger$ for $e \in E_+$. Therefore $\|\overline{f_+(\cdot; \mathbf{V}_+)}\|_{\mathcal{G}_0}^2 = Z(\mathbf{V}^{(+)})$, where $\mathbf{V}^{(+)}$ equals $V_e$ on $E_+$, $I_{\mathcal{G}}$ on $E_0$, and $V_{\theta(e)}^\dagger$ on $E_-$. Symmetrically, $\|f_-(\cdot; \mathbf{V}_-)\|_{\mathcal{G}_0}^2 = Z(\mathbf{V}^{(-)})$, where $\mathbf{V}^{(-)}$ equals $V_{\theta(e)}^\dagger$ on $E_+$, $I_{\mathcal{G}}$ on $E_0$, and $V_e$ on $E_-$. Whenever all $V_e$ are contractions, Cauchy–Schwarz yields
$$|Z(\mathbf{V})| \le Z(\mathbf{V}^{(+)})^{1/2} Z(\mathbf{V}^{(-)})^{1/2}. \tag{3.4}$$

Now let $\mathcal{S} := \{I_{\mathcal{G}}\} \cup \{V_e^{(0)}, (V_e^{(0)})^\dagger : e \in E\}$, a finite set of contractions closed under taking adjoints, and set $M_* := \max_{\mathbf{V} \in \mathcal{S}^E} |Z(\mathbf{V})|$. If $M_* = 0$, then $Z(\mathbf{V}^{(0)}) = 0 \le Z(\mathbf{I}_{\mathcal{G}})$ immediately. If $M_* > 0$, choose $\mathbf{V}^* \in \mathcal{S}^E$ attaining $|Z(\mathbf{V}^*)| = M_*$ with minimal defect count $d(\mathbf{V}^*) := |\{e \in E : V_e^* \ne I_{\mathcal{G}}\}|$. If $d(\mathbf{V}^*) \ge 1$, pick $e_*$ with $V_{e_*}^* \ne I_{\mathcal{G}}$ and a reflection $\theta$ with $e_* \in E_0$. Then $\mathbf{V}^{*(+)}, \mathbf{V}^{*(-)} \in \mathcal{S}^E$, and (3.4) forces $Z(\mathbf{V}^{*(+)}) = Z(\mathbf{V}^{*(-)}) = M_*$. Since $V^\dagger = I_{\mathcal{G}} \iff V = I_{\mathcal{G}}$, writing $d_\pm, d_0$ for the defect counts of $\mathbf{V}^*$ in $E_\pm, E_0$ gives $d(\mathbf{V}^{*(+)}) + d(\mathbf{V}^{*(-)}) = 2(d_+ + d_-) = 2(d(\mathbf{V}^*) - d_0) < 2 d(\mathbf{V}^*)$ (as $d_0 \ge 1$), contradicting minimality. Hence $\mathbf{V}^* = \mathbf{I}_{\mathcal{G}}$, so
$$\|K_N(\mathbf{U})\|^{2m} \le Z(\mathbf{V}^{(0)}) \le Z(\mathbf{I}_{\mathcal{G}}) = \operatorname{Tr}_{\mathcal{H}}\!\bigl[K_N(\mathbf{I})^{2m}\bigr] \le 2^V \|K_N(\mathbf{I})\|^{2m}.$$
Taking $(2m)$-th roots and letting $m \to \infty$ proves (3.3). $\square$

### 3.3. Choice of link unitaries and sector bounds

Fix the rational parameters (certified in `verify.py`):
$$\delta = \frac{1}{4000}, \qquad R = 27, \qquad h_{\max} = 5, \qquad \alpha = \frac{1}{50000}, \qquad t_{\max} = \alpha h_{\max} = \frac{1}{10000}, \qquad \eta_{\mathrm{cap}} = \frac{1}{100000}.$$
Until Section 3.8, fix $h \in (0, h_{\max}]$ and set $t := \alpha h \in (0, t_{\max}]$, $b := (1 - \alpha) h \in (0, h_{\max})$, and $\beta := b \sqrt{\delta}/4 > 0$. For each integer $N \ge 2$, put $\theta_N := \beta / \sqrt{N}$. Note that
$$\frac{\beta^2}{2} = \frac{b^2 \delta}{32} < \frac{h_{\max}^2 \delta}{32} = \frac{1}{5120},$$
so $0 < \theta_N < 1/\sqrt{2560} < 1/50 < \pi/2$ for all $N \ge 2$. Define the single-bin orthogonal Weyl matrix and its $N$-bin tensor product:
$$w_N := \exp\!\bigl(\theta_N (E_{30} - E_{03})\bigr) = \cos\theta_N (E_{00} + E_{33}) + \sin\theta_N (E_{30} - E_{03}) + E_{11} + E_{22}, \qquad W_N := w_N^{\otimes N}.$$
Writing $X^{(r)}$ for a $4 \times 4$ operator $X$ placed on bin $r \in \{0, \dots, N-1\}$ (and $I_4$ on all other bins), define
$$A_{2, N} := \frac{1}{N} \sum_{0 \le s < r < N} \bigl(E_{10}^{(r)} E_{20}^{(s)} - E_{20}^{(r)} E_{10}^{(s)}\bigr), \qquad A_{3, N} := \frac{1}{\sqrt{N}} \sum_{0 \le s < r < N} \left(1 - \frac{r}{N}\right) \sum_{j=1}^2 L_j^{(r)} E_{j0}^{(s)},$$
where $L_j := E_{j3} - E_{3j}$ ($j \in \{1, 2\}$), and define the skew-Hermitian generators and unitary link operator
$$G_{2, N} := -\frac{i}{2}(A_{2, N} + A_{2, N}^\dagger), \qquad G_{3, N} := 2\sqrt{\delta}\,(A_{3, N} - A_{3, N}^\dagger), \qquad G_N := G_{2, N} + G_{3, N}, \qquad U_N(t) := e^{t G_N} W_N.$$
Clearly $G_N^\dagger = -G_N$, so $U_N(t)$ is unitary. Decompose $G_N = \sum_{d \in \{-2, -1, 1, 2\}} G_{N, d}$ according to the mark-count shift $d$:
$$G_{N, +2} = -\frac{i}{2} A_{2, N}, \qquad G_{N, -2} = -\frac{i}{2} A_{2, N}^\dagger, \qquad G_{N, +1} = 2\sqrt{\delta}\, A_{3, N}, \qquad G_{N, -1} = -2\sqrt{\delta}\, A_{3, N}^\dagger,$$
so that $G_{N, d}$ maps $\mathcal{F}_{N, k}$ into $\mathcal{F}_{N, k+d}$ (taking $\mathcal{F}_{N, q} := \{0\}$ if $q \notin \{0, \dots, N\}$). Define the $N$-independent nonnegative numbers
$$g_{+2}(k)^2 := \frac{1}{4}\left\lfloor \frac{(k+2)^2}{4} \right\rfloor, \qquad g_{-2}(k)^2 := \frac{1}{4}\left\lfloor \frac{k^2}{4} \right\rfloor,$$
$$g_{+1}(k)^2 := \frac{16}{27} \delta\, k^2 (k+1), \qquad g_{-1}(k)^2 := \begin{cases} \frac{16}{27} \delta\, (k-1)^2 k & (k \ge 2), \\ 0 & (k \in \{0, 1\}). \end{cases}$$

**Lemma 2 (Uniform sector norm bounds).** *For every $N \ge 2$, every $k \in \{0, \dots, N\}$, and every $d \in \{-2, -1, 1, 2\}$,*
$$\bigl\|G_{N, d}\big|_{\mathcal{F}_{N, k}}\bigr\| \le g_d(k). \tag{3.5}$$

*Proof.* *(i) Shift $d = \pm 2$.* If $k + 2 > N$, $A_{2, N}|_{\mathcal{F}_{N, k}} = 0$. Otherwise let $\psi = \sum_{|w'|=k} \psi(w') |w'\rangle \in \mathcal{F}_{N, k}$. For $|w| = k+2$, let $P_2(w) := \{(s, r) : 0 \le s < r < N,\; \{w_s, w_r\} = \{1, 2\}\}$. If $w$ contains $n_1$ marks equal to $1$ and $n_2$ equal to $2$, then $n_1 + n_2 \le k + 2$, so $|P_2(w)| = n_1 n_2 \le \lfloor (k+2)^2 / 4 \rfloor$. Letting $w^{\setminus \{s,r\}}$ replace $w_s, w_r$ by $0$ and $\sigma(2,1) = 1$, $\sigma(1,2) = -1$, we have $\langle w | A_{2, N} \psi \rangle = \frac{1}{N} \sum_{(s,r) \in P_2(w)} \sigma(w_s, w_r) \psi(w^{\setminus \{s,r\}})$. By Cauchy–Schwarz,
$$|\langle w | A_{2, N} \psi \rangle|^2 \le \frac{\lfloor (k+2)^2/4 \rfloor}{N^2} \sum_{(s,r) \in P_2(w)} |\psi(w^{\setminus \{s,r\}})|^2.$$
Summing over $|w| = k + 2$, each $w'$ with $|w'| = k$ arises from choosing two empty bins $s < r$ ($\binom{N-k}{2}$ choices) and $(w_s, w_r) \in \{(1, 2), (2, 1)\}$ ($2$ choices). Since $2\binom{N-k}{2} \le N^2$, we obtain $\|A_{2, N} \psi\|^2 \le \lfloor (k+2)^2/4 \rfloor \|\psi\|^2$, proving (3.5) for $d = +2$. Taking adjoints gives $\|A_{2, N}^\dagger|_{\mathcal{F}_{N, k}}\| = \|A_{2, N}|_{\mathcal{F}_{N, k-2}}\|$ for $k \ge 2$ (and $0$ for $k < 2$, where $g_{-2}(k) = 0$), proving (3.5) for $d = -2$.

*(ii) Shift $d = \pm 1$.* Because $L_j |0\rangle = 0$, $A_{3, N}$ annihilates $\mathcal{F}_{N, 0}$ (and $\mathcal{F}_{N, N}$). Assume $1 \le k \le N - 1$ and $\psi \in \mathcal{F}_{N, k}$. For $|w| = k + 1$, let $P_3(w) := \{(s, r) : 0 \le s < r < N,\; w_s \in \{1, 2\},\; w_r \in \{w_s, 3\}\}$; then $|P_3(w)| \le \binom{k+1}{2} = \frac{k(k+1)}{2}$. Each $(s, r) \in P_3(w)$ selects $j = w_s$ and a unique preimage $w^{(s,r)} \in \mathcal{F}_{N, k}$ with $w_s^{(s,r)} = 0$ and $w_r^{(s,r)} = 3$ (if $w_r = j$, sign $+1$) or $w_r^{(s,r)} = j$ (if $w_r = 3$, sign $-1$). By Cauchy–Schwarz,
$$|\langle w | A_{3, N} \psi \rangle|^2 \le \frac{k(k+1)}{2 N} \sum_{(s,r) \in P_3(w)} \left(1 - \frac{r}{N}\right)^2 |\psi(w^{(s,r)})|^2.$$
Summing over $|w| = k + 1$, each $w'$ with $|w'| = k$ is paired with one of its $k$ nonempty bins $r$, an empty bin $s \in \{0, \dots, r-1\}$ (at most $r$ choices), and $j \in \{1, 2\}$ ($2$ choices if $w'_r = 3$, $1$ choice $j = w'_r$ if $w'_r \in \{1, 2\}$). Putting $u = r/N \in [0, 1)$ gives
$$\frac{r}{N}\left(1 - \frac{r}{N}\right)^2 = u(1-u)^2 = \frac{4}{27} - \frac{1}{27}(3u - 1)^2(4 - 3u) \le \frac{4}{27}.$$
Hence $\|A_{3, N} \psi\|^2 \le \frac{k(k+1)}{2} \cdot k \cdot 2 \cdot \frac{4}{27} \|\psi\|^2 = \frac{4}{27} k^2 (k+1) \|\psi\|^2$. Multiplying by $4\delta$ gives (3.5) for $d = +1$, and taking adjoints gives $d = -1$ (noting $A_{3, N}^\dagger|_{\mathcal{F}_{N, 1}} = (A_{3, N}|_{\mathcal{F}_{N, 0}})^\dagger = 0$). $\square$

*(Script check: `check_discrete_link_algebra` in `verify.py` independently verifies these sector bounds for $N = 2, 3$ by exact rational $LDL^{\mathsf{T}}$ positivity checks, together with the identity for $u(1-u)^2$.)*

### 3.4. Vacuum amplitude and link-operator remainders

Define $\ell_N(t) := \langle \mathbf{0} | U_N(t) | \mathbf{0} \rangle = \langle \mathbf{0} | e^{t G_N} W_N | \mathbf{0} \rangle$, so $\ell_N(0) = (\cos\theta_N)^N$.

For any skew-Hermitian $G$ on a finite-dimensional Hilbert space, any vector $\phi$, any $t \in \mathbb{R}$, and any integer $p \ge 1$, Taylor's theorem with integral remainder applied to $s \mapsto e^{s t G} \phi$ (using $\|e^{s t G}\| = 1$) gives
$$\left\|\left(e^{t G} - \sum_{j=0}^{p-1} \frac{t^j}{j!} G^j\right) \phi\right\| \le \frac{|t|^p}{p!} \|G^p \phi\|. \tag{3.6}$$

**Lemma 3 (Vacuum amplitude and normalized link remainders).** *Set $\ell_{0,\min} := 4999/5000$. There are explicit rationals $c_\ell, u_{\mathrm{norm}}, c_{\mathrm{inv}} > 0$ certified in `verify.py` ($c_\ell < 0.1251$, $u_{\mathrm{norm}} \in [1, 1.0003)$) such that for all $N \ge 2$ and all $t \in [0, t_{\max}]$:*
1. $\ell_N(0) > \ell_{0,\min}$ *and* $\lim_{N \to \infty} \ell_N(0) = e^{-\beta^2/2} = e^{-b^2 \delta / 32}$.
2. $\langle \mathbf{0} | G_N W_N | \mathbf{0} \rangle = 0$ *and* $\langle \mathbf{0} | G_N^2 W_N | \mathbf{0} \rangle = -\frac{\ell_N(0)}{4}(1 - \frac{1}{N})$.
3. $\left|\frac{\ell_N(t)}{\ell_N(0)} - 1\right| \le c_\ell t^2 < \frac{1}{1000}$, *hence* $|\ell_N(t)| \ge \ell_N(0)(1 - c_\ell t^2) \ge u_{\mathrm{norm}}^{-1} > 0.99$, *and* $\left|\frac{1}{\ell_N(t)} - \frac{1}{\ell_N(0)}\right| \le c_{\mathrm{inv}} t^2$.
4. *Define the normalized link operators*
   $$\widetilde{U}_N(t) := \frac{U_N(t)}{\ell_N(t)}, \qquad \widetilde{W}_N := \frac{W_N}{\ell_N(0)} = \widetilde{w}_N^{\otimes N}, \qquad \widetilde{U}_N^{(1)} := \frac{G_N W_N}{\ell_N(0)} = G_N \widetilde{W}_N,$$
   *where $\widetilde{w}_N := (\sec\theta_N) w_N$, and the remainders $D_N(t) := \widetilde{U}_N(t) - \widetilde{W}_N$ and $R_N(t) := \widetilde{U}_N(t) - \widetilde{W}_N - t \widetilde{U}_N^{(1)}$. Then $\langle \mathbf{0} | \widetilde{U}_N(t) | \mathbf{0} \rangle = \langle \mathbf{0} | \widetilde{W}_N | \mathbf{0} \rangle = 1$, $\langle \mathbf{0} | \widetilde{U}_N^{(1)} | \mathbf{0} \rangle = 0$, $\|\widetilde{U}_N(t)\| \le u_{\mathrm{norm}}$, $\|\widetilde{W}_N\| \le \ell_{0,\min}^{-1} \le u_{\mathrm{norm}}$, and for any finite-dimensional Hilbert space $\mathcal{K}$ and any $\phi \in \mathcal{F}_N \otimes \mathcal{K}$,*
   $$\bigl\|(\widetilde{U}_N^{(1)\dagger} \otimes I_{\mathcal{K}}) \phi\bigr\| \le \ell_{0,\min}^{-1} \bigl\|(G_N \otimes I_{\mathcal{K}}) \phi\bigr\|, \tag{3.7}$$
   $$\bigl\|(D_N(t)^\dagger \otimes I_{\mathcal{K}}) \phi\bigr\| \le t \Bigl(u_{\mathrm{norm}} \bigl\|(G_N \otimes I_{\mathcal{K}}) \phi\bigr\| + c_{\mathrm{inv}} t_{\max} \|\phi\|\Bigr), \tag{3.8}$$
   $$\bigl\|(R_N(t)^\dagger \otimes I_{\mathcal{K}}) \phi\bigr\| \le t^2 \left[\frac{1}{2} u_{\mathrm{norm}} \bigl\|(G_N^2 \otimes I_{\mathcal{K}}) \phi\bigr\| + c_{\mathrm{inv}} \Bigl(\|\phi\| + t_{\max} \bigl\|(G_N \otimes I_{\mathcal{K}}) \phi\bigr\|\Bigr)\right]. \tag{3.9}$$

*Proof.* (1) Since $\cos\theta \ge 1 - \theta^2/2$ and $0 < \theta_N^2/2 = \beta^2/(2N) < 1/5120 < 1$, Bernoulli's inequality yields $\ell_N(0) \ge (1 - \beta^2/(2N))^N \ge 1 - \beta^2/2 > 5119/5120 > 4999/5000 = \ell_{0,\min}$. Also $N \ln\cos(\beta/\sqrt{N}) = N(-\frac{\beta^2}{2N} + O(N^{-2})) \to -\beta^2/2$.

(2) By Lemma 2, $G_N |\mathbf{0}\rangle = G_{N, +2} |\mathbf{0}\rangle = -\frac{i}{2} A_{2, N} |\mathbf{0}\rangle$ is supported exclusively on basis states with mark counts $(n_1, n_2, n_3) = (1, 1, 0)$, and has $\|G_N |\mathbf{0}\rangle\|^2 = \frac{1}{4 N^2} \cdot 2\binom{N}{2} = \frac{1}{4}(1 - \frac{1}{N})$. Meanwhile $W_N |\mathbf{0}\rangle = (\cos\theta_N |0\rangle + \sin\theta_N |3\rangle)^{\otimes N}$ is supported on states with $n_1 = n_2 = 0$, and its $n_3 = 0$ component is $\ell_N(0) |\mathbf{0}\rangle$. Since $G_N^\dagger = -G_N$, we get $\langle \mathbf{0} | G_N W_N | \mathbf{0} \rangle = -\langle G_N \mathbf{0}, W_N \mathbf{0} \rangle = 0$ and $\langle \mathbf{0} | G_N^2 W_N | \mathbf{0} \rangle = -\langle G_N \mathbf{0}, G_N W_N \mathbf{0} \rangle$. Now $G_{N, -2}$ and $G_{N, -1}$ annihilate $W_N |\mathbf{0}\rangle$ (no $1$ or $2$ marks); $G_{N, +1} W_N |\mathbf{0}\rangle$ produces only states with $(n_1, n_2) \in \{(2, 0), (0, 2)\}$, orthogonal to $(1, 1, 0)$; and $G_{N, +2}$ increases $(n_1, n_2)$ by $(1, 1)$ while preserving $n_3$, so only the $n_3 = 0$ piece $\ell_N(0) |\mathbf{0}\rangle$ overlaps $G_N |\mathbf{0}\rangle$. Thus $\langle \mathbf{0} | G_N^2 W_N | \mathbf{0} \rangle = -\ell_N(0) \|G_{N, +2} |\mathbf{0}\rangle\|^2 = -\frac{\ell_N(0)}{4}(1 - \frac{1}{N})$. (Independently verified for $N = 2, 3$ in `verify.py`.)

(3) Write $G_N^2 |\mathbf{0}\rangle = \sum_{d \in \{-2,-1,1,2\}} v_{2+d}$ with $v_{2+d} = G_{N, d} G_{N, +2} |\mathbf{0}\rangle \in \mathcal{F}_{N, 2+d}$. By Lemma 2, $\|v_{2+d}\| \le \frac{1}{2} g_d(2)$. Because the sectors $k \in \{0, 1, 3, 4\}$ are orthogonal, $\|G_N^2 |\mathbf{0}\rangle\| \le \bigl(\frac{1}{4}\sum_d g_d(2)^2\bigr)^{1/2} =: m_{2, 0}$. Applying $G_N = \sum_{d_1} G_{N, d_1}$ once more and using orthogonality of the output sectors $\mathcal{F}_{N, q}$ ($0 \le q \le 6$) gives $\|G_N^3 |\mathbf{0}\rangle\| \le g_{3, 0}$ with $g_{3, 0} \le 0.9812758646$ certified in `verify.py`. Applying (3.6) with $G = -G_N$, $\phi = |\mathbf{0}\rangle$, $p = 3$ to $\ell_N(t) = \langle e^{-t G_N} \mathbf{0}, W_N \mathbf{0} \rangle$ (using $\|W_N \mathbf{0}\| = 1$) and combining with (2) yields
$$\left|\frac{\ell_N(t)}{\ell_N(0)} - 1\right| \le \frac{t^2}{8}\left(1 - \frac{1}{N}\right) + \frac{t^3 g_{3, 0}}{6 \ell_N(0)} \le \left(\frac{1}{8} + \frac{t_{\max} g_{3, 0}}{6 \ell_{0, \min}}\right) t^2 \le c_\ell t^2.$$
Then $|\ell_N(t)| \ge \ell_N(0)(1 - c_\ell t^2) \ge \ell_{0, \min}(1 - c_\ell t_{\max}^2) =: \ell_{t, \min} \ge u_{\mathrm{norm}}^{-1}$ (so $u_{\mathrm{norm}} \ge \ell_{0,\min}^{-1} > 1$), and $|\ell_N(t)^{-1} - \ell_N(0)^{-1}| = |\ell_N(t)|^{-1} |1 - \ell_N(t)/\ell_N(0)| \le u_{\mathrm{norm}} c_\ell t^2 \le c_{\mathrm{inv}} t^2$.

(4) The vacuum elements and operator norms follow immediately from unitarity of $U_N(t), W_N$ and (2)–(3). Writing
$$D_N(t) = \frac{1}{\ell_N(t)}(e^{t G_N} - I) W_N + \left(\frac{1}{\ell_N(t)} - \frac{1}{\ell_N(0)}\right) W_N,$$
$$R_N(t) = \frac{1}{\ell_N(t)}(e^{t G_N} - I - t G_N) W_N + \left(\frac{1}{\ell_N(t)} - \frac{1}{\ell_N(0)}\right)(I + t G_N) W_N,$$
taking adjoints (using $G_N^\dagger = -G_N$ so $W_N^\dagger$ lands on the left and drops out of the norm as a unitary), and applying (3.6) with $G = -G_N \otimes I_{\mathcal{K}}$ and $p = 1, 2$ gives (3.7)–(3.9). $\square$

Note that for two distinct edges $e_1 \ne e_2$ in a tensor product $\mathcal{F}_{N, e_1} \otimes \mathcal{F}_{N, e_2} \otimes \mathcal{K}$, applying (3.8) first on $e_1$, commuting $G_{N, e_1}$ past $D_{N, e_2}(t)^\dagger$, and applying (3.8) on $e_2$ yields
$$\|D_{N, e_1}(t)^\dagger D_{N, e_2}(t)^\dagger \phi\| \le t^2 \Bigl(u_{\mathrm{norm}}^2 \|G_{N, e_1} G_{N, e_2} \phi\| + u_{\mathrm{norm}} c_{\mathrm{inv}} t_{\max} (\|G_{N, e_1} \phi\| + \|G_{N, e_2} \phi\|) + c_{\mathrm{inv}}^2 t_{\max}^2 \|\phi\|\Bigr). \tag{3.10}$$

### 3.5. Stinespring/Cauchy–Schwarz operator-norm bound

For any $z \in \mathbb{C}^{\Lambda_L}$, define the normalized slab operator and its $t$-derivative at $t = 0$:
$$K_N(t; z) := K_N(\widetilde{\mathbf{U}}_N(t); z), \qquad K_{N, 0}(z) := K_N(\widetilde{\mathbf{W}}_N; z), \qquad K_{N, 1}(z) := \sum_{e \in E} K_N\bigl(\widetilde{U}_N^{(1)}\text{ on }e,\; \widetilde{W}_N\text{ on }E \setminus \{e\};\, z\bigr).$$
(By $\ell_N'(0) = 0$, $K_{N, 1}(z) = \partial_t K_N(t; z)|_{t=0}$.)

**Lemma 4 (Site-tensor norm and quadratic remainder bounds).** *Set $\lambda := \frac{3}{4} \delta R^2 = \frac{2187}{16000}$, and define*
$$h_d(k) := \sum_{\substack{d_1, d_2 \in \{-2,-1,1,2\} \\ d_1 + d_2 = d,\; k+d_2 \ge 0,\; k+d \ge 0}} g_{d_1}(k + d_2) g_{d_2}(k) \qquad (d \in \{-4, \dots, 4\},\; k \ge 0).$$
*Let $M_1, M_2$ be the certified rational upper bounds in `verify.py` ($M_1 < 0.62$, $M_2 < 1.2$) satisfying*
$$M_1 \ge \max\!\left\{\frac{1}{2},\; \sum_{d \in \{-2,-1,1,2\}} \sqrt{\sum_{k=0}^\infty g_d(k)^2 e^{-\lambda} \frac{\lambda^k}{k!}}\right\}, \qquad M_2 \ge \max\!\left\{m_{2, 0},\; \sum_{d=-4}^4 \sqrt{\sum_{k=0}^\infty h_d(k)^2 e^{-\lambda} \frac{\lambda^k}{k!}}\right\},$$
*and put $d_1 \ge u_{\mathrm{norm}} M_1 + c_{\mathrm{inv}} t_{\max}$, $r_2 \ge \frac{1}{2} u_{\mathrm{norm}} M_2 + c_{\mathrm{inv}}(1 + t_{\max} M_1)$, and $u_1 \ge M_1 / \ell_{0, \min}$ (all certified in `verify.py`). Then for every nonempty $Y \subset \Lambda_L$ with $m = |Y|$ and $q = |E(Y)|$, every $z \in \mathbb{C}^{\Lambda_L}$ with $z_i = 0$ for $i \notin Y$ and $|z_i| \le R$ for $i \in Y$, every $N \ge 2$, and every $t \in [0, t_{\max}]$,*
$$\|K_{N, 1}(z)\| \le e^{\frac{3}{2} \delta R^2 m}\, q u_{\mathrm{norm}}^{q-1} u_1, \tag{3.11}$$
$$\bigl\|K_N(t; z) - K_{N, 0}(z) - t K_{N, 1}(z)\bigr\| \le t^2 e^{\frac{3}{2} \delta R^2 m} \left(q u_{\mathrm{norm}}^{q-1} r_2 + \frac{q(q-1)}{2} u_{\mathrm{norm}}^{q-2} d_1^2\right). \tag{3.12}$$

*Proof.* First, the Poisson tails in $M_1, M_2$ are certified in `verify.py` as follows: for all $k \ge 0$, $g_{\pm 2}(k)^2 \le \frac{1}{16}(k+2)^2 \le \frac{1}{16}(k+2)^3$, and since $\frac{16}{27} \delta = \frac{1}{6750} \le \frac{1}{16}$, $g_{\pm 1}(k)^2 \le \frac{1}{16}(k+2)^3$ as well. Hence $g_d(k) \le \frac{1}{4}(k+2)^{3/2}$, and because at most $4$ pairs $(d_1, d_2)$ sum to a given $d$ with $d_2 \le 2$, $h_d(k) \le 4 \cdot \frac{1}{4}(k+4)^{3/2} \cdot \frac{1}{4}(k+2)^{3/2} \le \frac{1}{4}(k+4)^3$. Thus both $g_d(k)^2$ and $h_d(k)^2$ are bounded by $\frac{1}{16}(k+4)^6$ for all $k \ge 0$. For $k \ge K_0 = 12$, the ratio of consecutive terms of $a_k = (k+4)^6 \lambda^k / k!$ is $(\frac{k+5}{k+4})^6 \frac{\lambda}{k+1} \le (\frac{17}{16})^6 \frac{\lambda}{13} \le \frac{1}{2}$ (verified in `verify.py`), so $\sum_{k=K_0}^\infty \frac{1}{16} a_k \le \frac{1}{8} a_{K_0}$.

Next, let $Y_A = Y \cap A$, $Y_B = Y \cap B$ ($|Y_A| + |Y_B| = m$), and $\mathcal{F}_{E(Y)} := \bigotimes_{e \in E(Y)} \mathcal{F}_N$. For any $\mathbf{V} = (V_e)_{e \in E}$ with $V_e(\mathbf{0}, \mathbf{0}) = 1$ for all $e \notin E(Y)$, property 1 of Section 3.2 pins $w_e = w'_e = \mathbf{0}$ for $e \notin E(Y)$, so for any two vectors $\xi, \zeta \in \mathcal{H}$,
$$\langle \xi, K_N(\mathbf{V}; z) \zeta \rangle = \left\langle \Phi_A(\xi),\; \left(\bigotimes_{e \in E(Y)} V_e \otimes I_{\mathcal{H}}\right) \Phi_B(\zeta) \right\rangle_{\mathcal{F}_{E(Y)} \otimes \mathcal{H}},$$
where (setting $T_A(\mathbf{w}) = \bigotimes_{x \in A} T_x(\mathbf{w}_x; z_x)$ and $T_B(\mathbf{w}') = \bigotimes_{y \in B} T_y(\mathbf{w}'_y; z_y)$, with $w_e = w'_e = \mathbf{0}$ for $e \notin E(Y)$)
$$\Phi_A(\xi) := \sum_{\mathbf{w}} |\mathbf{w}\rangle \otimes (T_A(\mathbf{w})^\dagger \otimes I_B) \xi, \qquad \Phi_B(\zeta) := \sum_{\mathbf{w}'} |\mathbf{w}'\rangle \otimes (I_A \otimes T_B(\mathbf{w}')) \zeta.$$
(Here we factored $T_A \otimes T_B = (T_A \otimes I_B)(I_A \otimes T_B)$.)

For a multi-index $\mathbf{k} = (k_e)_{e \in E(Y)} \in \{0, \dots, N\}^{E(Y)}$, let $\Pi_{\mathbf{k}} = \bigotimes_{e \in E(Y)} \Pi_{k_e}$. Because the edge sets $(E_x)_{x \in A}$ are pairwise disjoint,
$$\|(\Pi_{\mathbf{k}} \otimes I_{\mathcal{H}}) \Phi_A(\xi)\|^2 = \left\langle \xi,\; \left(\bigotimes_{x \in A} Q_x(\mathbf{k}_x) \otimes I_B\right) \xi \right\rangle, \qquad Q_x(\mathbf{k}_x) := \sum_{\mathbf{w}_x : |w_e| = k_e} T_x(\mathbf{w}_x; z_x) T_x(\mathbf{w}_x; z_x)^\dagger.$$
For $x \notin Y_A$, $Q_x(\mathbf{k}_x) = I_2 \prod_{e \in E_x} \delta_{k_e, 0}$. For $x \in Y_A$, there are $\binom{N}{k_e} 3^{k_e} \le (3N)^{k_e}/k_e!$ histories $w_e$ with $|w_e| = k_e$, so (3.2) gives
$$\|Q_x(\mathbf{k}_x)\| \le \prod_{e \in E_x} \frac{(3N)^{k_e}}{k_e!} \left(\frac{R^2 \delta}{4 N}\right)^{k_e} = \prod_{e \in E_x} \frac{\lambda^{k_e}}{k_e!}.$$
Exactly $4 |Y_A|$ edges in $E(Y)$ satisfy $x(e) \in Y_A$. Putting $p_e(k) := e^{-\lambda} \lambda^k / k!$ if $x(e) \in Y_A$ and $p_e(k) := \delta_{k, 0}$ if $x(e) \notin Y_A$ (a probability distribution on $\mathbb{Z}_{\ge 0}$ in both cases), and $C_A := e^{2 \lambda |Y_A|} \|\xi\| = e^{\frac{3}{2} \delta R^2 |Y_A|} \|\xi\|$, we obtain
$$\|(\Pi_{\mathbf{k}} \otimes I_{\mathcal{H}}) \Phi_A(\xi)\|^2 \le C_A^2 \prod_{e \in E(Y)} p_e(k_e). \tag{3.13}$$
Summing over $\mathbf{k}$ gives $\|\Phi_A(\xi)\| \le C_A$, and identically on $B$ (using $T_y^\dagger T_y$) gives $\|\Phi_B(\zeta)\| \le e^{\frac{3}{2} \delta R^2 |Y_B|} \|\zeta\|$.

Now fix $e \in E(Y)$. For each $d \in \{-2, -1, 1, 2\}$, the vectors $(G_{N, e, d} \Pi_{e, k} \otimes I) \Phi_A(\xi)$ ($k = 0, \dots, N$) are pairwise orthogonal. By Lemma 2 and (3.13) (summing out all $k_{e'}$ for $e' \ne e$, using $\sum_{k=0}^N p_{e'}(k) \le 1$),
$$\|(G_{N, e, d} \otimes I) \Phi_A(\xi)\|^2 \le C_A^2 \sum_{k=0}^N g_d(k)^2 p_e(k).$$
Summing square roots over $d$ gives $\|(G_{N, e} \otimes I) \Phi_A(\xi)\| \le M_1 C_A$ (for $x(e) \notin Y_A$, the sum reduces to $g_{+2}(0) = 1/2 \le M_1$). By the same argument applied to $G_{N, e}^2 = \sum_{d=-4}^4 H_{N, e, d}$ with $H_{N, e, d} = \sum_{d_1 + d_2 = d} G_{N, e, d_1} G_{N, e, d_2}$ (and $\|G_N^2 |\mathbf{0}\rangle\| \le m_{2, 0} \le M_2$ when $x(e) \notin Y_A$), we get $\|(G_{N, e}^2 \otimes I) \Phi_A(\xi)\| \le M_2 C_A$. For two distinct edges $e_1 \ne e_2$ in $E(Y)$ and fixed $(d_1, d_2)$, orthogonality across $(k_1, k_2)$ and (3.13) give
$$\|(G_{N, e_1, d_1} G_{N, e_2, d_2} \otimes I) \Phi_A(\xi)\|^2 \le C_A^2 \left(\sum_{k_1=0}^N g_{d_1}(k_1)^2 p_{e_1}(k_1)\right) \left(\sum_{k_2=0}^N g_{d_2}(k_2)^2 p_{e_2}(k_2)\right),$$
and summing square roots over $(d_1, d_2)$ yields $\|(G_{N, e_1} G_{N, e_2} \otimes I) \Phi_A(\xi)\| \le M_1^2 C_A$ (even when $e_1$ and $e_2$ share an endpoint in $Y_A$, because (3.13) factors over edges).

Combining these bounds with (3.7)–(3.10) and moving $U_e^{(1)\dagger}$, $R_e^\dagger$, or $D_{e_1}^\dagger D_{e_2}^\dagger$ onto $\Phi_A(\xi)$ while keeping the remaining $\widetilde{U}_N(t)$ and $\widetilde{W}_N$ factors (each of norm $\le u_{\mathrm{norm}}$) on $\Phi_B(\zeta)$, Cauchy–Schwarz gives:
- one $\widetilde{U}_N^{(1)}$ and $q - 1$ factors of $\widetilde{W}_N$: norm $\le e^{\frac{3}{2} \delta R^2 m} u_{\mathrm{norm}}^{q-1} u_1$;
- one $R_N(t)$ and $q - 1$ factors of $\widetilde{W}_N$: norm $\le t^2 e^{\frac{3}{2} \delta R^2 m} u_{\mathrm{norm}}^{q-1} r_2$;
- two $D_N(t)$'s and $q - 2$ factors of $\widetilde{U}_N(t)$ or $\widetilde{W}_N$: norm $\le t^2 e^{\frac{3}{2} \delta R^2 m} u_{\mathrm{norm}}^{q-2} d_1^2$.

Note that $q \ge 4$ since $m \ge 1$. For $K_{N, 1}(z)$, edges $e \notin E(Y)$ contribute $0$ because $\widetilde{U}_N^{(1)}(\mathbf{0}, \mathbf{0}) = 0$, leaving $q$ terms and proving (3.11). For (3.12), order $E(Y) = \{e_1, \dots, e_q\}$ and apply the second-order telescoping identity for commuting tensor-factor operators (writing $U_j = \widetilde{U}_N(t)$, $W_j = \widetilde{W}_N$, $D_j = U_j - W_j = t U_j^{(1)} + R_j$):
$$\prod_{j=1}^q U_j - \prod_{j=1}^q W_j - t \sum_{j=1}^q U_j^{(1)} \prod_{c \ne j} W_c = \sum_{j=1}^q R_j \prod_{c \ne j} W_c + \sum_{1 \le i < j \le q} D_i D_j \left(\prod_{a < i} U_a\right)\left(\prod_{c > i,\, c \ne j} W_c\right).$$
Summing the $q$ single-edge and $\binom{q}{2}$ two-edge bounds yields (3.12). $\square$

### 3.6. Continuum limit ($N \to \infty$) and exact linear cancellation

For $z \in \mathbb{C}^{\Lambda_L}$, set
$$H(z) := \sum_{e=(x,y) \in E} z_x z_y \mathbf{S}_x \cdot \mathbf{S}_y, \qquad M(z) := \sum_{i \in \Lambda_L} z_i S_i^3, \qquad B(z) := -H(z) + b M(z).$$
For $X \subset \Lambda_L$, let $\mathbf{1}_X \in \{0, 1\}^{\Lambda_L}$ be its indicator vector, and abbreviate $H_X = H(\mathbf{1}_X)$, $M_X = M(\mathbf{1}_X)$, $B_X = B(\mathbf{1}_X)$. Notice $[M_X, H_X] = 0$, hence $[M_X, B_X] = 0$.

For operators $B, O_1, O_2 \in \operatorname{End}(\mathcal{H})$ and a continuous weight $f : [0, 1] \to \mathbb{R}$, set
$$\mathcal{I}_B(O_1, O_2; f) := \int_0^1 dr \int_0^r ds\, f(r)\, e^{(1-r)\delta B} O_1 e^{(r-s)\delta B} O_2 e^{s \delta B}, \qquad \mathcal{J}_B(O_1, O_2) := \mathcal{I}_B(O_1, O_2; 1 - r) e^{-\delta B}.$$

**Lemma 5 (Continuum limit and exact linear cancellation).** *Keep $L, \delta, b$ fixed (with $b \in [0, h_{\max}]$).*
1. *Uniformly on the closed polydisc $D_{R+1} := \{z \in \mathbb{C}^{\Lambda_L} : |z_i| \le R + 1\}$,*
   $$\lim_{N \to \infty} K_{N, 0}(z) = e^{\delta B(z)} \qquad \text{and} \qquad \lim_{N \to \infty} \|K_N(\mathbf{I})\| = e^{-\delta E_0(L)}. \tag{3.14}$$
   *In particular, there exists $N_0 = N_0(L, b)$ such that for all $N \ge N_0$ and all $z \in D_{R+1}$, $K_{N, 0}(z)$ is invertible, $z \mapsto K_{N, 0}(z)^{-1}$ is holomorphic on the open polydisc $\{|z_i| < R + 1\}$, and $\lim_{N \to \infty} \sup_{z \in D_{R+1}} \|K_{N, 0}(z)^{-1} - e^{-\delta B(z)}\| = 0$.*
2. *For every $X \subset \Lambda_L$, as $N \to \infty$, $S_{N, 1}(\mathbf{1}_X) := K_{N, 1}(\mathbf{1}_X) K_{N, 0}(\mathbf{1}_X)^{-1} - \delta M_X$ converges to*
   $$S_1(X) := -b \delta^2 \sum_{j=1}^2 \left[ 2 \sum_{y \in X \cap B} \mathcal{J}_{B_X}(S_y^j, S_y^j) + \frac{1}{2} \sum_{e=(x,y) \in E_{\mathrm{int}}(X)} \mathcal{J}_{B_X}(S_x^j, S_y^j) \right]. \tag{3.15}$$

*Proof.* Because $T_i(\mathbf{w}_i; z_i)$ is an ordered product over bins $r = N-1, \dots, 0$, whenever $V_e = \bigotimes_{r=0}^{N-1} v_{e, r}$ is a product over bins we have $K_N(\mathbf{V}; z) = \mathcal{B}_N(\mathbf{v}_{N-1}; z) \cdots \mathcal{B}_N(\mathbf{v}_0; z)$, where
$$\mathcal{B}_N(\mathbf{v}; z) := \sum_{(\mathbf{p}, \mathbf{p}')} \left(\prod_{e \in E} v_e(p_e, p'_e)\right) \left(\bigotimes_{x \in A} \Sigma_x(\mathbf{p}_x; z_x)\right) \otimes \left(\bigotimes_{y \in B} \Sigma_y(\mathbf{p}'_y; z_y)\right).$$

*(1)* Set $P_N(z) := \mathcal{B}_N(\widetilde{\mathbf{w}}_N; z)$, so $K_{N, 0}(z) = P_N(z)^N$. Recall
$$\widetilde{w}_N = E_{00} + \tan\theta_N (E_{30} - E_{03}) + \sec\theta_N (E_{11} + E_{22}) + E_{33},$$
with $\theta_N = \beta/\sqrt{N} \in [0, 1/50)$, $\tan\theta_N = \frac{\beta}{\sqrt{N}} + O(N^{-3/2})$, and $\sec\theta_N = 1 + O(N^{-1})$. For $z \in D_{R+1}$, each active edge $(p_e, p'_e) \ne (0, 0)$ (five nonzero entries of $\widetilde{w}_N$) carries a factor $|\widetilde{w}_N(p_e, p'_e)| \|X_x^{(p_e)}(z_x)\| \|X_y^{(p'_e)}(z_y)\| \le C_1 / N$ for a constant $C_1$ independent of $N$ and $z$. Summing over $s \ge 2$ active edges contributes at most $\sum_{s=2}^{|E|} \binom{|E|}{s} (5 C_1 / N)^s = O_L(N^{-2})$. For $s = 1$ (a single active edge $e = (x, y)$), $\Sigma_x = X_x^{(p_e)}(z_x)$ and $\Sigma_y = X_y^{(p'_e)}(z_y)$, giving
- from $(3, 0)$: $\tan\theta_N \cdot z_x \sqrt{\delta/N}\, n_x^3 = \frac{\delta b}{4 N} z_x S_x^3 + O(N^{-2})$ (since $\beta\sqrt{\delta} = b\delta/4$);
- from $(0, 3)$: $-\tan\theta_N \cdot z_y \sqrt{\delta/N}\, n_y^3 = +\frac{\delta b}{4 N} z_y S_y^3 + O(N^{-2})$ (since $n_y^3 = -S_y^3$);
- from $(p, p)$, $p \in \{1, 2, 3\}$: $(1 + O(N^{-1})) \frac{\delta}{N} z_x z_y n_x^p n_y^p = -\frac{\delta}{N} z_x z_y S_x^p S_y^p + O(N^{-2})$.

Since each site belongs to $4$ edges, summing over $e \in E$ yields $P_N(z) = I + \frac{\delta}{N} B(z) + O_L(N^{-2}) = e^{\frac{\delta}{N} B(z)} + O_L(N^{-2})$ uniformly on $D_{R+1}$. Both $\|P_N(z)\|$ and $\|e^{\frac{\delta}{N} B(z)}\|$ are bounded by $e^{C_2(L)/N}$, so telescoping $P_N(z)^k - e^{\frac{k}{N} \delta B(z)}$ gives
$$\sup_{0 \le k \le N} \sup_{z \in D_{R+1}} \bigl\|P_N(z)^k - e^{\frac{k}{N} \delta B(z)}\bigr\| = O_L(N^{-1}). \tag{3.16}$$
Taking $k = N$ gives $K_{N, 0}(z) \to e^{\delta B(z)}$ uniformly on $D_{R+1}$; repeating at $b = 0, z = \mathbf{1}$ gives $K_N(\mathbf{I}) \to e^{-\delta H_L}$, whose norm is $e^{-\delta E_0(L)}$ (since $H_L$ is Hermitian). Because $e^{\delta B(z)}$ is entire with inverse $e^{-\delta B(z)}$ uniformly bounded on the compact set $D_{R+1}$, for all large $N$ we have $\sup_{z \in D_{R+1}} \|I - e^{-\delta B(z)} K_{N, 0}(z)\| \le 1/2$, whence $K_{N, 0}(z)$ is invertible on $D_{R+1}$, its inverse is holomorphic on $\{|z_i| < R + 1\}$, and $K_{N, 0}(z)^{-1} = (I - (I - e^{-\delta B(z)} K_{N, 0}(z)))^{-1} e^{-\delta B(z)} \to e^{-\delta B(z)}$ uniformly on $D_{R+1}$.

*(2)* Fix $X \subset \Lambda_L$ and set $z = \mathbf{1}_X$ (and $P_N := P_N(\mathbf{1}_X)$). For an edge $e = (x, y) \in E$ and a $4 \times 4$ matrix $C$, write $\mathcal{B}_{N, e}(C)$ for $\mathcal{B}_N(\mathbf{v}; \mathbf{1}_X)$ with $v_e = C$ and $v_{e'} = \widetilde{w}_N$ ($e' \ne e$). Separating terms with $s' = 0$ active edges in $E \setminus \{e\}$ from those with $s' \ge 1$ (which gain a factor $O_L(N^{-1})$), and using the exact $4 \times 4$ matrix identities (for $j \in \{1, 2\}$, verified in `verify.py`)
$$E_{j0} \widetilde{w}_N = E_{j0} - \tan\theta_N E_{j3}, \qquad E_{0j} \widetilde{w}_N = \sec\theta_N E_{0j}, \qquad L_j \widetilde{w}_N = \tan\theta_N E_{j0} + E_{j3} - \sec\theta_N E_{3j},$$
we obtain (setting $n_{X, i}^p := \mathbf{1}_{i \in X} n_i^p$)
$$\mathcal{B}_{N, e}(E_{j0} \widetilde{w}_N) = \sqrt{\frac{\delta}{N}}\, n_{X, x}^j + O_L(N^{-3/2}), \qquad \mathcal{B}_{N, e}(E_{0j} \widetilde{w}_N) = \sqrt{\frac{\delta}{N}}\, n_{X, y}^j + O_L(N^{-3/2}),$$
$$\mathcal{B}_{N, e}(L_j \widetilde{w}_N) = \frac{\delta}{N}\left(n_{X, x}^j n_{X, y}^3 - n_{X, x}^3 n_{X, y}^j + \frac{b}{4} n_{X, x}^j\right) + O_L(N^{-2}).$$
Note that $A_{2, N}^\dagger = \frac{1}{N} \sum_{0 \le s < r < N} (E_{01}^{(r)} E_{02}^{(s)} - E_{02}^{(r)} E_{01}^{(s)})$ and, since $L_j^\dagger = -L_j$,
$$A_{3, N} - A_{3, N}^\dagger = \frac{1}{\sqrt{N}} \sum_{0 \le s < r < N} \left(1 - \frac{r}{N}\right) \sum_{j=1}^2 L_j^{(r)} \bigl(E_{j0}^{(s)} + E_{0j}^{(s)}\bigr).$$
For any two-bin insertion $C_1^{(r)} C_2^{(s)} \widetilde{W}_N$ ($0 \le s < r < N$) on edge $e$, the contraction equals $P_N^{N-1-r} \mathcal{B}_{N, e}(C_1 \widetilde{w}_N) P_N^{r-1-s} \mathcal{B}_{N, e}(C_2 \widetilde{w}_N) P_N^s$. Multiplying by the prefactors ($-\frac{i}{2N}$ for $G_{2, N}$ and $2\sqrt{\delta/N}$ for $G_{3, N}$), each pair $(s, r)$ contributes $\frac{1}{N^2} \Phi(s/N, r/N) + O_L(N^{-3})$ by (3.16), where $\Phi$ is smooth (hence Lipschitz) on the triangle $\Delta = \{(u, v) : 0 \le u \le v \le 1\}$. Because the squares $[s/N, (s+1)/N] \times [r/N, (r+1)/N]$ ($0 \le s < r < N$) lie inside $\Delta$ with complement of area $1/(2N)$, the Riemann sum converges at rate $O_L(N^{-1})$ to $\iint_\Delta \Phi(u, v)\, du\, dv$.

Summing over $e = (x, y) \in E$, since $n_{X, i}^1 n_{X, i}^2 = \mathbf{1}_{i \in X} S_i^1 S_i^2$ and every site $i \in X$ has $4$ incident edges ($4 \cdot (-\frac{i}{2}) = -2i$), the $G_{2, N}$ part of $K_{N, 1}(\mathbf{1}_X)$ converges to
$$K_1^{(2)}(X) := -2i \delta \sum_{i \in X} \sum_{a, j = 1}^2 \varepsilon_{3 a j}\, \mathcal{I}_{B_X}(S_i^a, S_i^j; 1),$$
and the $G_{3, N}$ part converges to
$$K_1^{(3)}(X) := 2 \delta^2 \sum_{e=(x,y) \in E} \sum_{j=1}^2 \mathcal{I}_{B_X}\!\left(n_{X, x}^j n_{X, y}^3 - n_{X, x}^3 n_{X, y}^j + \frac{b}{4} n_{X, x}^j,\; n_{X, x}^j + n_{X, y}^j;\; 1 - r\right).$$

In $K_1^{(2)}(X)$, integrate by parts in $r \in [s, 1]$ using $\frac{d}{dr}(-(1-r)) = 1$ and
$$\frac{d}{dr}\bigl(e^{(1-r)\delta B_X} S_i^a e^{(r-s)\delta B_X}\bigr) = \delta\, e^{(1-r)\delta B_X} [H_X - b M_X, S_i^a] e^{(r-s)\delta B_X}:$$
the boundary term at $r = s$ is
$$-2i \delta \sum_{i \in X} \int_0^1 (1 - s)\, e^{(1-s)\delta B_X} [S_i^1, S_i^2] e^{s \delta B_X}\, ds = 2 \delta \int_0^1 (1 - s)\, e^{(1-s)\delta B_X} M_X e^{s \delta B_X}\, ds = \delta M_X e^{\delta B_X},$$
using $[S_i^1, S_i^2] = i S_i^3$ and $[M_X, B_X] = 0$. For the remaining integral, compute
$$[H_X, S_i^a] = i \sum_{k \in N(i) \cap X} \sum_{p, q = 1}^3 \varepsilon_{a p q} S_i^p S_k^q, \qquad [-b M_X, S_i^a] = -i b \sum_{c=1}^3 \varepsilon_{3 a c} S_i^c,$$
and apply $\sum_{a=1}^3 \varepsilon_{3 a j} \varepsilon_{a p q} = \delta_{jp} \delta_{3q} - \delta_{3p} \delta_{jq}$ and $\sum_{a=1}^2 \varepsilon_{3 a j} \varepsilon_{3 a c} = \delta_{jc}$ (for $j \in \{1, 2\}$, checked in `verify.py`). Grouping pairs $(i, k)$ by edges $e = (x, y) \in E_{\mathrm{int}}(X)$ (with $S_y^j S_x^3 - S_y^3 S_x^j = -(S_x^j S_y^3 - S_x^3 S_y^j)$) gives
$$K_1^{(2)}(X) - \delta M_X e^{\delta B_X} = 2\delta^2 \sum_{e=(x,y) \in E_{\mathrm{int}}(X)} \sum_{j=1}^2 \mathcal{I}_{B_X}(S_x^j S_y^3 - S_x^3 S_y^j,\; S_x^j - S_y^j;\; 1 - r) - 2 b \delta^2 \sum_{i \in X} \sum_{j=1}^2 \mathcal{I}_{B_X}(S_i^j, S_i^j;\; 1 - r).$$
In $K_1^{(3)}(X)$, since $n_x = S_x$ and $n_y = -S_y$, the term without $b$ contributes only for $e = (x, y) \in E_{\mathrm{int}}(X)$, where $n_x^j n_y^3 - n_x^3 n_y^j = -(S_x^j S_y^3 - S_x^3 S_y^j)$ and $n_x^j + n_y^j = S_x^j - S_y^j$; this **cancels** the first sum in $K_1^{(2)}(X) - \delta M_X e^{\delta B_X}$ identically. The remaining $\frac{b}{4}$ term in $K_1^{(3)}(X)$ is
$$\frac{b \delta^2}{2} \sum_{e=(x,y) \in E} \mathbf{1}_{x \in X} \sum_{j=1}^2 \mathcal{I}_{B_X}(S_x^j,\; S_x^j - \mathbf{1}_{y \in X} S_y^j;\; 1 - r) = 2 b \delta^2 \sum_{x \in X \cap A} \sum_{j=1}^2 \mathcal{I}_{B_X}(S_x^j, S_x^j;\; 1 - r) - \frac{b \delta^2}{2} \sum_{e=(x,y) \in E_{\mathrm{int}}(X)} \sum_{j=1}^2 \mathcal{I}_{B_X}(S_x^j, S_y^j;\; 1 - r),$$
because each $x \in X \cap A$ belongs to $4$ edges in $E$. The $X \cap A$ sum cancels the $i \in X \cap A$ terms of $-2 b \delta^2 \sum_{i \in X}$. Multiplying $K_1^{(2)}(X) + K_1^{(3)}(X) - \delta M_X e^{\delta B_X}$ on the right by $e^{-\delta B_X}$ and using Part 1 yields (3.15). $\square$

### 3.7. Polydisc Cauchy–Möbius estimate and polymer activity bounds

**Lemma 6 (Polydisc Cauchy–Möbius bound).** *Let $Y$ be a finite set of size $m \ge 1$, and let $f : \{z \in \mathbb{C}^Y : |z_i| < R'\} \to \operatorname{End}(\mathcal{H})$ be holomorphic with $R' > R > 1$. Then*
$$\left\|\sum_{X \subset Y} (-1)^{|Y| - |X|} f(\mathbf{1}_X)\right\| \le \frac{1}{(R - 1)^m} \sup_{|z_i| = R\, \forall i \in Y} \|f(z)\|. \tag{3.17}$$

*Proof.* Apply the $m$-variable Cauchy integral formula on the distinguished boundary $\mathbb{T}_R^Y = \{z \in \mathbb{C}^Y : |z_i| = R\}$ to each $f(\mathbf{1}_X)$ and factor the alternating sum:
$$\sum_{X \subset Y} (-1)^{|Y| - |X|} f(\mathbf{1}_X) = \frac{1}{(2\pi i)^m} \oint_{\mathbb{T}_R^Y} f(z) \prod_{i \in Y} \left(\frac{1}{z_i - 1} - \frac{1}{z_i}\right) dz_i = \frac{1}{(2\pi i)^m} \oint_{\mathbb{T}_R^Y} f(z) \prod_{i \in Y} \frac{dz_i}{z_i (z_i - 1)}.$$
For $|z_i| = R$, we have $|z_i| = R$, $|z_i - 1| \ge R - 1$, and $\frac{1}{2\pi} \oint_{|z_i|=R} \frac{|dz_i|}{R(R-1)} = \frac{1}{R-1}$. Taking norms inside the integral gives (3.17). $\square$

For $N \ge N_0$ and $z$ in the open polydisc $\{|z_i| < R + 1\}$, define the holomorphic operator-valued functions
$$S_N(t; z) := K_N(t; z) K_{N, 0}(z)^{-1} e^{-\delta t M(z)}, \qquad S_{N, 1}(z) := K_{N, 1}(z) K_{N, 0}(z)^{-1} - \delta M(z),$$
$$Q_N(t; z) := S_N(t; z) - I - t S_{N, 1}(z).$$
Write $S_{N, X}(t) := S_N(t; \mathbf{1}_X)$ for $X \subset \Lambda_L$ (note $S_{N, \emptyset}(t) = I$), and define its Möbius transform
$$F_{N, Y}(t) := \sum_{X \subset Y} (-1)^{|Y| - |X|} S_{N, X}(t) \qquad (Y \subset \Lambda_L).$$

Let $\mathcal{P}$ be the set of all nonempty connected subsets (polymers) of $\Lambda_L$. For any $Y \in \mathcal{P}$ of size $m = |Y| \ge 1$:
- $|E_{\mathrm{int}}(Y)| \ge m - 1$ (by connectivity), so $q = |E(Y)| = 4m - |E_{\mathrm{int}}(Y)| \le 3m + 1 =: e_{\mathrm{tot}}(m)$;
- $|E_{\mathrm{int}}(Y)| \le |Y \cap A| |Y \cap B| \le \lfloor m^2 / 4 \rfloor$ (since $\Lambda_L$ is simple and bipartite) and $2|E_{\mathrm{int}}(Y)| \le 4m$ (by $4$-regularity), so $|E_{\mathrm{int}}(Y)| \le \min(\lfloor m^2/4 \rfloor, 2m) =: e_{\mathrm{int}}(m)$.

Define the numbers $q_m$ and $\ell_m$ ($m \ge 1$) exactly as in `verify.py`:
- For $q_m$: set $T_m := e^{\frac{3}{2} \delta R^2 m}$, $B_m := e^{\delta(\frac{3}{4} R^2 e_{\mathrm{int}}(m) + \frac{1}{2} h_{\max} R m)}$, $\mu_m := \frac{1}{2} \delta R m$, $E_m := e^{t_{\max} \mu_m}$,
  $$K_m^{\mathrm{rem}} := T_m \left(e_{\mathrm{tot}} u_{\mathrm{norm}}^{e_{\mathrm{tot}}-1} r_2 + \frac{e_{\mathrm{tot}}(e_{\mathrm{tot}}-1)}{2} u_{\mathrm{norm}}^{e_{\mathrm{tot}}-2} d_1^2\right), \qquad K_m^{(1)} := T_m e_{\mathrm{tot}} u_{\mathrm{norm}}^{e_{\mathrm{tot}}-1} u_1,$$
  $$q_m := \frac{K_m^{\mathrm{rem}} B_m E_m + K_m^{(1)} B_m \mu_m E_m + \frac{1}{2} \mu_m^2 E_m}{(R - 1)^m},$$
  with $e_{\mathrm{tot}} = 3m + 1$.
- For $\ell_m$: set
  $$\ell_1 := \frac{1}{6} e^{\delta h_{\max}}, \qquad \ell_2 := \frac{5}{24} e^{\delta(\frac{3}{2} + 2 h_{\max})} + \frac{1}{6} e^{\delta h_{\max}},$$
  $$\ell_m := \frac{\frac{1}{6}\bigl(m R + \frac{1}{4} e_{\mathrm{int}}(m) R^2\bigr) e^{\frac{3}{2} \delta R^2 e_{\mathrm{int}}(m) + 2 \delta h_{\max}}}{(R - 1)^m} \qquad (m \ge 3).$$

**Lemma 7 (Polymer activity bounds).** *For every $Y \in \mathcal{P}$ of size $m = |Y| \ge 1$,*
$$\limsup_{N \to \infty} \|F_{N, Y}(t)\| \le t^2 q_m + t b \delta^2 \ell_m. \tag{3.18}$$

*Proof.* Since $m \ge 1$, $\sum_{X \subset Y} (-1)^{m - |X|} I = 0$, so
$$F_{N, Y}(t) = \sum_{X \subset Y} (-1)^{m - |X|} Q_N(t; \mathbf{1}_X) + t \sum_{X \subset Y} (-1)^{m - |X|} S_{N, 1}(\mathbf{1}_X).$$

For the first sum, verify the exact algebraic identity (by expanding the right-hand side)
$$Q_N(t; z) = \bigl(K_N(t; z) - K_{N, 0}(z) - t K_{N, 1}(z)\bigr) K_{N, 0}(z)^{-1} e^{-\delta t M(z)} + t K_{N, 1}(z) K_{N, 0}(z)^{-1} \bigl(e^{-\delta t M(z)} - I\bigr) + \bigl(e^{-\delta t M(z)} - I + \delta t M(z)\bigr).$$
Restrict $z$ to $\mathbb{C}^Y$ (setting $z_i = 0$ for $i \notin Y$) with $|z_i| = R$ for all $i \in Y$. Since $u_{\mathrm{norm}} \ge 1$ and $|E(Y)| \le e_{\mathrm{tot}}$, Lemma 4 gives $\|K_N(t; z) - K_{N, 0}(z) - t K_{N, 1}(z)\| \le t^2 K_m^{\mathrm{rem}}$ and $\|K_{N, 1}(z)\| \le K_m^{(1)}$. Using $\|h_e\| = 3/4$ and $\|S_i^3\| = 1/2$, we have $\|\delta M(z)\| \le \mu_m$, so $\|e^{-\delta t M(z)}\| \le E_m$, $\|e^{-\delta t M(z)} - I\| \le t \mu_m E_m$, and $\|e^{-\delta t M(z)} - I + \delta t M(z)\| \le \frac{1}{2} t^2 \mu_m^2 E_m$ (as $\frac{1}{j!} \le \frac{1}{2(j-2)!}$ for $j \ge 2$). Moreover $\|e^{-\delta B(z)}\| \le e^{\delta(\|H(z)\| + b \|M(z)\|)} \le B_m$. Setting $\delta_N := \sup_{z \in D_{R+1}} \|K_{N, 0}(z)^{-1} - e^{-\delta B(z)}\|$, Lemma 6 gives
$$\left\|\sum_{X \subset Y} (-1)^{m - |X|} Q_N(t; \mathbf{1}_X)\right\| \le t^2 \left(q_m + \delta_N \frac{K_m^{\mathrm{rem}} E_m + K_m^{(1)} \mu_m E_m}{(R - 1)^m}\right).$$
Since $\delta_N \to 0$ by Lemma 5(1), the $\limsup$ as $N \to \infty$ is at most $t^2 q_m$.

For the second sum, by Lemma 5(2) it converges as $N \to \infty$ to $t F_Y^{(1)}$, where $F_Y^{(1)} := \sum_{X \subset Y} (-1)^{m - |X|} S_1(X)$. Recall $\int_0^1 dr \int_0^r ds\, (1 - r) = \int_0^1 r(1-r)\, dr = 1/6$. For any $z \in \mathbb{C}^Y$, define $H_Y(z) = \sum_{e=(x,y) \in E_{\mathrm{int}}(Y)} z_x z_y h_e$ and
$$\mathcal{L}_Y(z) := -b \delta^2 \sum_{j=1}^2 \left[ 2 \sum_{y \in Y \cap B} z_y \mathcal{J}_{-H_Y(z) + b M_Y}(S_y^j, S_y^j) + \frac{1}{2} \sum_{e=(x,y) \in E_{\mathrm{int}}(Y)} z_x z_y \mathcal{J}_{-H_Y(z) + b M_Y}(S_x^j, S_y^j) \right].$$
For any $X \subset Y$, write $M_Y = M_X + M_{Y \setminus X}$; because $H_X$ and the spin insertions on $X$ commute with $M_{Y \setminus X}$ and $(1 - r) + (r - s) - (1 - s) = 0$, the $M_{Y \setminus X}$ factors cancel in $\mathcal{J}$, so $\mathcal{L}_Y(\mathbf{1}_X) = S_1(X)$. Furthermore, for any $z \in \mathbb{C}^Y$, $[H_Y(z), M_Y] = 0$, so for $O_1 = S_u^j$, $O_2 = S_v^j$ ($u, v \in Y$) and $0 \le s \le r \le 1$,
$$e^{(1-r)\delta(-H_Y(z)+b M_Y)} S_u^j e^{(r-s)\delta(-H_Y(z)+b M_Y)} S_v^j e^{-(1-s)\delta(-H_Y(z)+b M_Y)}$$
$$= e^{-(1-r)\delta H_Y(z)} \bigl(e^{(1-r)\delta b S_u^3} S_u^j e^{-(1-r)\delta b S_u^3}\bigr) e^{-(r-s)\delta H_Y(z)} \bigl(e^{(1-s)\delta b S_v^3} S_v^j e^{-(1-s)\delta b S_v^3}\bigr) e^{(1-s)\delta H_Y(z)}.$$
Since $(1-r) + (r-s) + (1-s) = 2(1-s) \le 2$ and $\|e^{\pm \tau \delta b S_u^3}\| \le e^{\tau \delta b / 2}$ ($\tau \in [0, 1]$), this integrand has norm at most $\frac{1}{4} e^{2\delta \|H_Y(z)\| + 2 \delta b}$. Integrating over $0 \le s \le r \le 1$ (factor $1/6$) and summing over $j \in \{1, 2\}$ (factor $2$, giving $2 \cdot \frac{1}{4} = \frac{1}{2}$):
- If $m = 1$, $Y = \{v\}$: if $v \in A$ then $F_Y^{(1)} = S_1(\{v\}) = 0$; if $v \in B$ then $H_{\{v\}} = 0$ and the three exponentials in $\mathcal{J}_{b S_v^3}(S_v^j, S_v^j)$ have total exponent norm $\le ((1-r) + (r-s) + (1-s)) \delta b \|S_v^3\| = (1-s)\delta b \le \delta h_{\max}$, so $\|F_Y^{(1)}\| \le b \delta^2 \cdot \frac{1}{6} e^{\delta h_{\max}} = b \delta^2 \ell_1$.
- If $m = 2$, $Y = \{x, y\}$ with $e = (x, y) \in E$ ($x \in A, y \in B$, $|E_{\mathrm{int}}(Y)| = 1$ since $\Lambda_L$ is simple): $S_1(\emptyset) = S_1(\{x\}) = 0$, so $F_Y^{(1)} = S_1(\{x, y\}) - S_1(\{y\})$. Evaluating the bound on $\mathcal{L}_Y(\mathbf{1}_Y)$ gives $\|S_1(\{x, y\})\| \le b \delta^2 \cdot \frac{1}{6}(1 + \frac{1}{4}) e^{\frac{3}{2}\delta + 2\delta h_{\max}}$, and $\|S_1(\{y\})\| \le b \delta^2 \ell_1$, giving $\|F_Y^{(1)}\| \le b \delta^2 \ell_2$.
- If $m \ge 3$: $\mathcal{L}_Y(z)$ is entire on $\mathbb{C}^Y$, and for $|z_i| = R$ we have $2\delta \|H_Y(z)\| \le \frac{3}{2} \delta R^2 e_{\mathrm{int}}(m)$ and $|Y \cap B| \le m$, so $\|\mathcal{L}_Y(z)\| \le b \delta^2 \cdot \frac{1}{6}(m R + \frac{1}{4} e_{\mathrm{int}}(m) R^2) e^{\frac{3}{2}\delta R^2 e_{\mathrm{int}}(m) + 2\delta h_{\max}}$. Lemma 6 gives $\|F_Y^{(1)}\| \le b \delta^2 \ell_m$. $\square$

### 3.8. Lattice-animal counts, non-commutative ratio induction, and completion of Theorem 1

**Lemma 8 (Rooted connected subsets on $\Lambda_L$).** *For every even $L \ge 4$, every $v \in \Lambda_L$, and every integer $m \ge 1$, the number $a_m(L)$ of subsets $P \in \mathcal{P}$ with $v \in P$ and $|P| = m$ satisfies:*
1. $a_m(L) \le m A_m$, *where $A_m$ is the number of translation classes (fixed polyominoes) of connected $m$-element subsets of $\mathbb{Z}^2$; for $1 \le m \le 10$,*
   $$(A_1, \dots, A_{10}) = (1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446).$$
2. *For all $m \ge 1$, $a_m(L) \le \frac{3}{4}\left(\frac{27}{4}\right)^m$.*

*Proof.* By translation invariance take $v = (0, 0)$. Let $\pi : \mathbb{Z}^2 \to \Lambda_L$ be reduction modulo $L$. For each $P \in \mathcal{P}$ with $(0, 0) \in P$ and $|P| = m$, pick a spanning tree $T$ of the induced subgraph on $P$ rooted at $(0, 0)$. Since $L \ge 4$, the four step directions $\{\pm e_1, \pm e_2\}$ in $\Lambda_L$ are distinct; lifting each root-to-$u$ path in $T$ into $\mathbb{Z}^2$ starting at $(0, 0)$ yields a vertex $\tilde u \in \mathbb{Z}^2$ with $\pi(\tilde u) = u$. The set $\widetilde{P} = \{\tilde u : u \in P\}$ has size $m$ (as $\pi(\tilde u) = u$), contains $(0, 0)$, is connected in $\mathbb{Z}^2$, and determines $P = \pi(\widetilde{P})$ uniquely. Every fixed polyomino $Q$ of size $m$ has a unique translate with lexicographically smallest $(y, x)$ at $(0, 0)$, and exactly $m$ distinct translates $Q - q$ ($q \in Q$) containing $(0, 0)$. Thus $a_m(L) \le m A_m$. The values $A_1, \dots, A_{10}$ are computed in `verify.py` by two independent exact algorithms (leaf-addition growth from $A_{m-1}$—valid because every spanning tree of an $m$-site connected set with $m \ge 2$ has a leaf—and Redelmeier's algorithm), which agree.

For (2), encode the lifted rooted spanning tree $\widetilde{T}$ in $\mathbb{Z}^2$: the root $(0, 0)$ has $4$ labeled outgoing directions $\{\pm e_1, \pm e_2\}$, and every non-root node entered along direction $d$ has $3$ remaining outgoing directions $\{\pm e_1, \pm e_2\} \setminus \{-d\}$ in a fixed order. Thus $\widetilde{T}$ maps injectively to a $4$-tuple of (possibly empty) rooted plane $3$-ary trees with $m - 1$ nodes in total. Let $t_n$ be the number of $3$-ary trees on $n$ nodes ($t_0 = 1$, $t_n = \sum_{n_1+n_2+n_3=n-1} t_{n_1} t_{n_2} t_{n_3}$ for $n \ge 1$), and put $S_M := \sum_{n=0}^M t_n (4/27)^n$. By induction on $M$, $S_0 = 1 \le 3/2$ and $S_M \le 1 + \frac{4}{27} S_{M-1}^3 \le 1 + \frac{4}{27} \cdot \frac{27}{8} = \frac{3}{2}$. Therefore $(4/27)^{m-1} a_m(L) \le S_{m-1}^4 \le (3/2)^4 = 81/16$, so $a_m(L) \le \frac{81}{16} (\frac{27}{4})^{m-1} = \frac{3}{4} (\frac{27}{4})^m$. $\square$

**Lemma 9 (Operator polymer inversion).** *Suppose $(S_X)_{X \subset \Lambda_L}$ is a family of operators in $\operatorname{End}(\mathcal{H})$ with $S_\emptyset = I$ such that each $S_X$ acts as the identity on $\Lambda_L \setminus X$ and $S_{X_1 \sqcup X_2} = S_{X_1} S_{X_2}$ whenever no edge joins $X_1$ to $X_2$. Put $F_Y := \sum_{X \subset Y} (-1)^{|Y| - |X|} S_X$. If $\eta \in [0, 1)$ satisfies*
$$\sum_{\substack{P \in \mathcal{P} \\ v \in P}} \|F_P\| (1 - \eta)^{-(3|P| + 1)} \le \eta \qquad \text{for every } v \in \Lambda_L, \tag{3.19}$$
*then every $S_X$ is invertible and $\|S_{\Lambda_L}^{-1}\| \le (1 - \eta)^{-V}$.*

*Proof.* By Möbius inversion, $S_X = \sum_{Y \subset X} F_Y$ for all $X \subset \Lambda_L$, with $F_\emptyset = I$. If $Y = Y_1 \sqcup Y_2$ has no edge between $Y_1$ and $Y_2$, then every $X \subset Y$ splits as $X_1 \sqcup X_2$ with $S_X = S_{X_1} S_{X_2}$, so $F_Y = F_{Y_1} F_{Y_2}$. By induction on connected components, $F_Y = \prod_{P \in \mathrm{comp}(Y)} F_P$, and the factors commute because their supports are disjoint.

For any nonempty $X \subset \Lambda_L$ and $v \in X$, splitting $Y \subset X$ according to whether $v \in Y$ (and if so, letting $P \in \mathcal{P}$ be the connected component of $Y$ containing $v$, so $Y \setminus P \subset X \setminus N[P]$) gives
$$S_X = S_{X \setminus \{v\}} + \sum_{\substack{P \in \mathcal{P} \\ v \in P \subset X}} F_P S_{X \setminus N[P]}. \tag{3.20}$$
For any $P \in \mathcal{P}$ with $v \in P$ and $|P| = m$, connectivity gives $|E_{\mathrm{int}}(P)| \ge m - 1$, so the number of boundary edges $|E(P) \setminus E_{\mathrm{int}}(P)| = 4m - 2|E_{\mathrm{int}}(P)| \le 2m + 2$. Hence $|N[P]| \le m + (2m + 2) = 3m + 2$, and because $v \in P$, $|N[P] \setminus \{v\}| \le 3m + 1$.

We prove by induction on $k \in \{0, \dots, V\}$ that for every $X \subset \Lambda_L$ with $|X| \le k$, $S_X$ is invertible and $\|S_{X \setminus \{u\}} S_X^{-1}\| \le (1 - \eta)^{-1}$ for every $u \in X$. The base case $k = 0$ is trivial ($S_\emptyset = I$). Given the claim for $k - 1$, take $|X| = k$, pick $v \in X$, and set $X' := X \setminus \{v\}$. For each $P \in \mathcal{P}$ with $v \in P \subset X$, enumerate $X' \setminus (X \setminus N[P]) = \{u_1, \dots, u_r\}$, where $r \le |N[P] \setminus \{v\}| \le 3|P| + 1$. Setting $W_0 = X \setminus N[P]$ and $W_j = W_{j-1} \cup \{u_j\}$ (so $W_r = X'$ and $|W_j| \le k - 1$), we telescope
$$S_{X \setminus N[P]} S_{X'}^{-1} = \prod_{j=1}^r \bigl(S_{W_{j-1}} S_{W_j}^{-1}\bigr) \implies \bigl\|S_{X \setminus N[P]} S_{X'}^{-1}\bigr\| \le (1 - \eta)^{-r} \le (1 - \eta)^{-(3|P| + 1)}.$$
Multiplying (3.20) on the right by $S_{X'}^{-1}$ yields $S_X S_{X'}^{-1} = I + \Delta_{X, v}$ with $\|\Delta_{X, v}\| \le \eta < 1$ by (3.19). By the Neumann series, $I + \Delta_{X, v}$ is invertible with $\|(I + \Delta_{X, v})^{-1}\| \le (1 - \eta)^{-1}$, so $S_X = (I + \Delta_{X, v}) S_{X'}$ is invertible and $\|S_{X'} S_X^{-1}\| = \|(I + \Delta_{X, v})^{-1}\| \le (1 - \eta)^{-1}$. Since $v \in X$ was arbitrary, the induction closes. Telescoping $\emptyset = X_0 \subset X_1 \subset \cdots \subset X_V = \Lambda_L$ ($|X_j| = j$) gives $S_{\Lambda_L}^{-1} = \prod_{j=1}^V (S_{X_{j-1}} S_{X_j}^{-1})$, hence $\|S_{\Lambda_L}^{-1}\| \le (1 - \eta)^{-V}$. $\square$

*Proof of Theorem 1.* First consider $h = 0$: (2.1) is an equality. Next consider $h \in (0, h_{\max}]$ ($h_{\max} = 5$), with $t = \alpha h \in (0, t_{\max}]$ and $b = (1 - \alpha) h \in (0, h_{\max})$.

We verify that the operator family $(S_{N, X}(t))_{X \subset \Lambda_L}$ satisfies the hypotheses of Lemma 9 for all $N \ge N_0$:
- By property 1 of Section 3.2 and $\widetilde{U}_N(t)(\mathbf{0}, \mathbf{0}) = \widetilde{W}_N(\mathbf{0}, \mathbf{0}) = 1$, $K_N(t; \mathbf{1}_X)$ acts as the identity on $\Lambda_L \setminus X$. If $X = X_1 \sqcup X_2$ has no edge between $X_1$ and $X_2$, then $E(X_1) \cap E(X_2) = \emptyset$, and any site $i \notin X$ imposes $\delta_{w_e, \mathbf{0}}$ independently on each incident edge $e \in E_i$, so $K_N(t; \mathbf{1}_X) = K_N(t; \mathbf{1}_{X_1}) K_N(t; \mathbf{1}_{X_2})$. The same holds for $K_{N, 0}(\mathbf{1}_X)$ (hence for $K_{N, 0}(\mathbf{1}_X)^{-1}$) and for $e^{-\delta t M_X}$. Because operators supported on disjoint sets $X_1, X_2$ commute, $S_{N, X_1 \sqcup X_2}(t) = S_{N, X_1}(t) S_{N, X_2}(t)$.

In `verify.py` (`check_theorem1_constants`), the two infinite series
$$C_Q := \sum_{m=1}^{10} m A_m q_m (1 - \eta_{\mathrm{cap}})^{-(3m+1)} + \frac{3}{4(1 - \eta_{\mathrm{cap}})} \sum_{m=11}^\infty (a_0 + a_1 m + a_2 m^2) \rho_Q^m,$$
$$C_L := \sum_{m=1}^{10} m A_m \ell_m (1 - \eta_{\mathrm{cap}})^{-(3m+1)} + \frac{e^{2\delta h_{\max}}(R + \frac{1}{2} R^2)}{8(1 - \eta_{\mathrm{cap}})} \sum_{m=11}^\infty m \rho_L^m$$
are upper-bounded in exact rational arithmetic. For $m \ge 11$, using $e_{\mathrm{int}}(m) \le 2m$, $e_{\mathrm{tot}}(m) = 3m + 1$, $T_m B_m E_m \le \exp(\delta(3 R^2 + \frac{1}{2}(h_{\max} + t_{\max}) R) m)$, $E_m \le T_m B_m E_m u_{\mathrm{norm}}^{3m}$ (as $T_m, B_m, u_{\mathrm{norm}} \ge 1$), and $u_{\mathrm{norm}}^{3m-1} \le u_{\mathrm{norm}}^{3m}$, we have $q_m \le (a_0 + a_1 m + a_2 m^2) u_{\mathrm{norm}}^{3m} \exp(\delta(3 R^2 + \frac{1}{2}(h_{\max} + t_{\max}) R) m) / (R - 1)^m$, where
$$\rho_Q := \frac{27 u_{\mathrm{norm}}^3 \exp\!\bigl(\delta(3 R^2 + \frac{1}{2}(h_{\max} + t_{\max}) R)\bigr)}{4 (R - 1) (1 - \eta_{\mathrm{cap}})^3} < \frac{1}{2}, \qquad \rho_L := \frac{27 \exp(3 \delta R^2)}{4 (R - 1) (1 - \eta_{\mathrm{cap}})^3} < \frac{1}{2},$$
$$a_0 = r_2, \qquad a_1 = 3 r_2 + \frac{3}{2} d_1^2 + \frac{1}{2} \delta R u_1, \qquad a_2 = \frac{9}{2} d_1^2 + \frac{3}{2} \delta R u_1 + \frac{1}{8}(\delta R)^2,$$
and the closed-form tails $\sum_{m \ge m_0} m^p \rho^m$ ($p \in \{0, 1, 2\}$, $0 \le \rho < 1$) are evaluated exactly. By Lemma 8, for every even $L \ge 4$ and $v \in \Lambda_L$,
$$\sum_{m=1}^V a_m(L) q_m (1 - \eta_{\mathrm{cap}})^{-(3m+1)} \le c_Q, \qquad \sum_{m=1}^V a_m(L) \ell_m (1 - \eta_{\mathrm{cap}})^{-(3m+1)} \le c_L,$$
with certified bounds $c_Q < 0.57$ (more precisely $c_Q \le 0.5596911923$) and $c_L < 2.1$ ($c_L \le 2.0826312736$).

For $N \ge N_0$, set
$$\eta_N := \max_{v \in \Lambda_L} \sum_{\substack{P \in \mathcal{P} \\ v \in P}} \|F_{N, P}(t)\| (1 - \eta_{\mathrm{cap}})^{-(3|P| + 1)}.$$
Because $\Lambda_L$ and $\mathcal{P}$ are finite, Lemma 7 gives
$$\limsup_{N \to \infty} \eta_N \le c_Q t^2 + c_L t b \delta^2 =: \eta(h) \le c_Q t_{\max}^2 + c_L t_{\max} h_{\max} \delta^2 =: \eta_{\max}.$$
In `verify.py`, $\eta_{\max} < 10^{-8} < 10^{-5} = \eta_{\mathrm{cap}}$ (in fact $\eta_{\max} \le 5.662 \times 10^{-9}$). Hence there exists $N_1 \ge N_0$ such that $\eta_N \le \eta_{\mathrm{cap}} < 1$ for all $N \ge N_1$. For every $N \ge N_1$, $(1 - \eta_N)^{-(3|P|+1)} \le (1 - \eta_{\mathrm{cap}})^{-(3|P|+1)}$, so (3.19) holds with $\eta = \eta_N$, and Lemma 9 gives $\|S_{N, \Lambda_L}(t)^{-1}\| \le (1 - \eta_N)^{-V}$.

From $S_{N, \Lambda_L}(t) = K_N(t; \mathbf{1}) K_{N, 0}(\mathbf{1})^{-1} e^{-\delta t M}$ and $K_N(t; \mathbf{1}) = \ell_N(t)^{-2V} K_N(\mathbf{U}_N(t))$, we get
$$e^{\delta t M} K_{N, 0}(\mathbf{1}) = \ell_N(t)^{-2V} S_{N, \Lambda_L}(t)^{-1} K_N(\mathbf{U}_N(t)).$$
Taking operator norms and applying Lemma 1 and Lemma 3(3) yields
$$\bigl\|e^{\delta t M} K_{N, 0}(\mathbf{1})\bigr\| \le \ell_N(0)^{-2V} (1 - c_\ell t^2)^{-2V} (1 - \eta_N)^{-V} \|K_N(\mathbf{I})\|.$$
Let $N \to \infty$ at fixed $L$ and $h$. By Lemma 3(1) and Lemma 5(1), using $[M, H_L] = 0$ so $e^{\delta t M} e^{\delta(-H_L + b M)} = e^{\delta(-H_L + (b+t) M)} = e^{\delta(-H_L + h M)}$,
$$e^{-\delta E(L, h)} = \bigl\|e^{\delta(-H_L + h M)}\bigr\| \le e^{V b^2 \delta / 16} (1 - c_\ell t^2)^{-2V} (1 - \eta(h))^{-V} e^{-\delta E_0(L)}.$$
Taking $\frac{1}{\delta} \ln$ of both sides and applying $-\ln(1 - x) = \int_0^x \frac{ds}{1-s} \le \frac{x}{1-x}$ (for $x \in [0, 1)$) with $c_\ell t^2 \le c_\ell t_{\max}^2 < 1$ and $\eta(h) \le \eta_{\mathrm{cap}} < 1$, we obtain
$$\frac{E_0(L) - E(L, h)}{V} \le \frac{b^2}{16} + \frac{2 c_\ell t^2}{\delta(1 - c_\ell t_{\max}^2)} + \frac{c_Q t^2 + c_L t b \delta^2}{\delta(1 - \eta_{\mathrm{cap}})}.$$
Substituting $t = \alpha h$ and $b = (1 - \alpha) h$ (so $b^2/16 = (\frac{1}{16} - \frac{\alpha}{8} + \frac{\alpha^2}{16}) h^2$) gives $\frac{E_0(L) - E(L, h)}{V} \le (\frac{1}{16} - \varepsilon_{\mathrm{lb}}) h^2$, where
$$\varepsilon_{\mathrm{lb}} := \frac{\alpha}{8} - \frac{\alpha^2}{16} - \frac{2 c_\ell \alpha^2}{\delta(1 - c_\ell t_{\max}^2)} - \frac{c_Q \alpha^2}{\delta(1 - \eta_{\mathrm{cap}})} - \frac{c_L \alpha(1 - \alpha) \delta}{1 - \eta_{\mathrm{cap}}}.$$
In `verify.py`, exact rational arithmetic certifies $\varepsilon_{\mathrm{lb}} \ge 0.000001193994 > 119 \times 10^{-8} > 10^{-6}$ (indeed, even substituting the rounded upper bounds $c_\ell = 0.1251$, $c_Q = 0.57$, $c_L = 2.1$ yields $> 1.17 \times 10^{-6} > 10^{-6}$). This proves (2.1) (strictly) for all $h \in (0, 5]$.

For $h > 5$, specialize (2.1) at $h = 4 \in (0, 5]$ to get $E(L, 4) > E_0(L) - V$. Since $\|M\| \le V/2$ and $h - 4 > 0$,
$$H_L - h M = (H_L - 4 M) - (h - 4) M \ge \left(E(L, 4) - \frac{h - 4}{2} V\right) I > \left(E_0(L) - V\left(\frac{h}{2} - 1\right)\right) I.$$
For every $h > 5$, the identity $\frac{3}{50} h^2 - (\frac{h}{2} - 1) = \frac{(h - 5)(3h - 10)}{50} > 0$ and $\frac{1}{16} - \frac{3}{50} = \frac{1}{400} > \varepsilon_1$ give $E_0(L) - E(L, h) < \frac{3}{50} V h^2 < (\frac{1}{16} - \varepsilon_1) V h^2$.

Finally, for $h < 0$, (2.1) follows from $E(L, h) = E(L, -h)$. $\square$

---

## 4. Five-Site Star Bound, Plaquette Energy Bound, and Proof of Theorem 2

### 4.1. Five-site star operator and $2 \times 2$ plaquette bound

For any site $i \in \Lambda_L$, let $\mathbf{J}_i := \sum_{k \in N(i)} \mathbf{S}_k$ be the total spin of its four distinct neighbors. For any unit vector $\mathbf{u} \in \mathbb{S}^2 \subset \mathbb{R}^3$, define the Hermitian $5$-site operator supported on $N[i]$:
$$W_i(\mathbf{u}) := -(\mathbf{S}_i \cdot \mathbf{J}_i) - (\mathbf{u} \cdot \mathbf{S}_i)(\mathbf{u} \cdot \mathbf{J}_i).$$

**Lemma 10 (Five-site star spectrum and plaquette energy bound).**
1. *For every even $L \ge 4$, every $i \in \Lambda_L$, and every $\mathbf{u} \in \mathbb{S}^2$,*
   $$-2 I \le W_i(\mathbf{u}) \le \gamma I \quad \left(\gamma = \frac{1 + \sqrt{13}}{2}\right), \qquad -\frac{3}{2} I \le \mathbf{S}_i \cdot \mathbf{J}_i \le I. \tag{4.1}$$
   *In particular, $-\frac{3}{4} \le e_0(L)$.*
2. *For every even $L \ge 4$, $e_0(L) \le -\frac{197}{338}$, and hence (2.6) holds.*

*Proof.* *(1)* By a global $\mathrm{SU}(2)$ rotation carrying $\mathbf{u}$ to $\mathbf{e}_3$, $W_i(\mathbf{u})$ is unitarily equivalent to $W := W_i(\mathbf{e}_3) = -2 S_0^3 J^3 - \frac{1}{2}(S_0^+ J^- + S_0^- J^+)$ acting on $\mathbb{C}^2 \otimes (\mathbb{C}^2)^{\otimes 4}$ (writing $S_0^\pm = S_0^1 \pm i S_0^2$, $J^\pm = J^1 \pm i J^2$). Decompose $(\mathbb{C}^2)^{\otimes 4}$ into irreducible $\mathrm{SU}(2)$ representations of spin $j \in \{0, 1, 2\}$ with standard orthonormal bases $\{|j, k\rangle : k = -j, \dots, j\}$.

For $\mathbf{S}_0 \cdot \mathbf{J} = \frac{1}{2}((\mathbf{S}_0 + \mathbf{J})^2 - \frac{3}{4} - j(j+1))$: on $j = 0$ it equals $0$; on $j \in \{1, 2\}$ it has eigenvalues $j/2$ (coupled spin $j + 1/2$) and $-(j+1)/2$ (coupled spin $j - 1/2$), so its spectrum is $\{-3/2, -1, 0, 1/2, 1\}$. Since $H_L = \sum_{x \in A} \mathbf{S}_x \cdot \mathbf{J}_x$ and $|A| = V/2$, this gives $H_L \ge -\frac{3}{4} V I$.

For $W$, which preserves each spin-$j$ summand and commutes with $S_0^3 + J^3$:
- On $j = 0$, $W = 0$.
- On $j \in \{1, 2\}$, the one-dimensional sectors $|\uparrow\rangle |j, j\rangle$ and $|\downarrow\rangle |j, -j\rangle$ have eigenvalue $-j \in \{-1, -2\}$.
- For $j \in \{1, 2\}$ and $k \in \{-j, \dots, j - 1\}$, on the two-dimensional sector spanned by $|\uparrow\rangle |j, k\rangle$ and $|\downarrow\rangle |j, k + 1\rangle$, $W$ has matrix
  $$\begin{pmatrix} -k & -c_{j, k} \\ -c_{j, k} & k + 1 \end{pmatrix}, \qquad c_{j, k} := \frac{1}{2}\sqrt{j(j+1) - k(k+1)},$$
  with trace $1$ and eigenvalues $\frac{1}{2}\bigl(1 \pm \sqrt{(2k+1)^2 + j(j+1) - k(k+1)}\bigr) = \frac{1}{2}\bigl(1 \pm \sqrt{3k(k+1) + 1 + j(j+1)}\bigr)$. Checking all six pairs gives discriminants $3$ ($j=1, k \in \{-1, 0\}$), $7$ ($j=2, k \in \{-1, 0\}$), and $13$ ($j=2, k \in \{-2, 1\}$). Since $13 < 16$, $(1 - \sqrt{13})/2 > -3/2 > -2$, so the smallest eigenvalue is $-2$ and the largest is $\gamma = (1 + \sqrt{13})/2$. *(Independently verified in `verify.py` via exact rational annihilating polynomials of the full $32 \times 32$ matrices $W$ and $\mathbf{S}_0 \cdot \mathbf{J}$.)*

*(2)* Because $L \ge 4$ is even, partition $\Lambda_L$ into $V/4$ disjoint $2 \times 2$ plaquettes $P_{r, s} = \{2r, 2r+1\} \times \{2s, 2s+1\}$ ($0 \le r, s < L/2$). Label each plaquette's two $A$-sites by $0 = (2r, 2s)$, $1 = (2r+1, 2s+1)$ and its two $B$-sites by $2 = (2r+1, 2s)$, $3 = (2r, 2s+1)$. Since $L/2 \ge 2$, the $4$ internal bonds are $(0, 2), (0, 3), (1, 2), (1, 3)$, giving $V$ intra-plaquette bonds in total, while the remaining $V$ inter-plaquette bonds each join an $A$-site of one plaquette to a $B$-site of a distinct plaquette. Place on each plaquette the unit vector $\hat\phi = \phi / \sqrt{117}$, where (writing $|s_0 s_1 s_2 s_3\rangle$ with $1 = \uparrow, 0 = \downarrow$)
$$\phi := 10 |1100\rangle - 2\bigl(|1010\rangle + |1001\rangle + |0110\rangle + |0101\rangle\bigr) + |0011\rangle.$$
Direct exact calculation (certified in `verify.py`) yields $\|\phi\|^2 = 117$, intra-plaquette energy $\langle \hat\phi, H_P \hat\phi \rangle = -189/117 = -21/13$, $\langle \hat\phi, S_i^3 \hat\phi \rangle = 11/26$ for $i \in \{0, 1\}$, $\langle \hat\phi, S_i^3 \hat\phi \rangle = -11/26$ for $i \in \{2, 3\}$, and $\langle \hat\phi, S_i^1 \hat\phi \rangle = \langle \hat\phi, S_i^2 \hat\phi \rangle = 0$ for all $i$ (as $\phi$ lies in $S_P^3 = 0$). On the product state $\bigotimes_{r, s} \hat\phi$, the energy per site is
$$\frac{1}{4}\left(-\frac{21}{13}\right) + \left(\frac{11}{26}\right)\left(-\frac{11}{26}\right) = -\frac{273 + 121}{676} = -\frac{197}{338}.$$
Hence $e_0(L) \le -197/338$, and $4|e_0(0)| \ge 394/169 > (1 + \sqrt{13})/2$ because $2 \cdot 394 - 169 = 619 > 0$ and $619^2 = 383161 > 371293 = 13 \cdot 169^2$ (checked in `verify.py`). $\square$

### 4.2. Asymptotic commutativity of $\mathbf{n}_L$ and canting proof of Theorem 2

For $a, b \in \{1, 2, 3\}$, abbreviate $n_a = n_{L, a} = O_L^a / V$. Since $\eta_i^2 = 1$,
$$[n_a, n_b] = \frac{i}{V^2} \sum_{c=1}^3 \varepsilon_{abc} S_{\mathrm{tot}}^c, \qquad \|[n_a, n_b]\| \le \frac{1}{2 V}, \qquad \|n_a\| \le \frac{1}{2}. \tag{4.2}$$
For any polynomial $P(\mathbf{x}) = \sum_\beta c_\beta x_1^{\beta_1} x_2^{\beta_2} x_3^{\beta_3} \in \mathbb{C}[x_1, x_2, x_3]$, define its canonically ordered quantization $\mathcal{Q}(P) := \sum_\beta c_\beta n_1^{\beta_1} n_2^{\beta_2} n_3^{\beta_3}$. Any two non-commutative words $n_{a_1} \cdots n_{a_k}$ and $n_{b_1} \cdots n_{b_k}$ with the same multiset of indices differ by at most $\binom{k}{2}$ adjacent transpositions, so by (4.2) their difference has operator norm at most $\binom{k}{2} 2^{-(k-1)} V^{-1}$. In particular, any non-commutative polynomial in $n_1, n_2, n_3$ of degree at most $d$ with commutative symbol $P$ satisfies $\| \cdot - \mathcal{Q}(P) \| = O_d(V^{-1})$ (explicitly bounded in terms of $d$ and the sum of absolute values of its coefficients, independent of $L$).

*Proof of Theorem 2.* For any angle $\alpha \in \mathbb{R}$, define the staggered $y$-rotation unitary $V_\alpha := \exp(i \alpha O_L^2) = \prod_{i \in \Lambda_L} \exp(i \alpha \eta_i S_i^2)$. Because $e^{-i \theta S^2} S^1 e^{i \theta S^2} = \cos\theta\, S^1 - \sin\theta\, S^3$, $e^{-i \theta S^2} S^3 e^{i \theta S^2} = \cos\theta\, S^3 + \sin\theta\, S^1$, and $e^{-i \theta S^2} S^2 e^{i \theta S^2} = S^2$, every bond $e = (x, y) \in E$ ($x \in A, y \in B$) obeys
$$V_\alpha^\dagger (S_x^1 S_y^1 + S_x^3 S_y^3) V_\alpha = (1 - 2\sin^2\alpha)(S_x^1 S_y^1 + S_x^3 S_y^3) + \sin(2\alpha)(S_x^1 S_y^3 - S_x^3 S_y^1),$$
$$V_\alpha^\dagger S_x^2 S_y^2 V_\alpha = S_x^2 S_y^2, \qquad V_\alpha^\dagger (S_x^3 + S_y^3) V_\alpha = \cos\alpha (S_x^3 + S_y^3) + \sin\alpha (S_x^1 - S_y^1)$$
(verified in `verify.py` at $\cos\alpha = 3/5, \sin\alpha = 4/5$). Hence
$$V_\alpha^\dagger H_L V_\alpha - H_L = -2 \sin^2\alpha \sum_{e=(x,y) \in E} (S_x^1 S_y^1 + S_x^3 S_y^3) + \sin(2\alpha) \sum_{e=(x,y) \in E} (S_x^1 S_y^3 - S_x^3 S_y^1), \tag{4.3}$$
$$V_\alpha^\dagger M V_\alpha = \cos\alpha\, M + \sin\alpha\, O_L^1. \tag{4.4}$$
Let $\rho$ be *any* density matrix on $\mathcal{H}$ invariant under conjugation by $U_x(\pi/2) := e^{i \frac{\pi}{2} S_{\mathrm{tot}}^1}$ (which maps $(S^1, S^2, S^3) \mapsto (S^1, S^3, -S^2)$). Then $U_x(\pi)$-invariance yields $\operatorname{Tr}(\rho M) = 0$ and $\operatorname{Tr}(\rho (S_x^1 S_y^3 - S_x^3 S_y^1)) = 0$, while $U_x(\pi/2)$-invariance yields $\operatorname{Tr}(\rho S_x^3 S_y^3) = \frac{1}{2} \operatorname{Tr}(\rho (S_x^2 S_y^2 + S_x^3 S_y^3))$. Therefore (4.3) and Lemma 10(1) give
$$\operatorname{Tr}(V_\alpha \rho V_\alpha^\dagger H_L) - \operatorname{Tr}(\rho H_L) = \sin^2\alpha \sum_{e=(x,y) \in E} \operatorname{Tr}\!\bigl(\rho (-h_e - S_x^1 S_y^1)\bigr) = \sin^2\alpha \sum_{x \in A} \operatorname{Tr}\!\bigl(\rho W_x(\mathbf{e}_1)\bigr) \le \frac{\gamma}{2} V \sin^2\alpha, \tag{4.5}$$
and $\operatorname{Tr}(V_\alpha \rho V_\alpha^\dagger M) = \sin\alpha \operatorname{Tr}(\rho O_L^1)$. (Also, using $-S_x^1 S_y^1 \le \frac{1}{4} I$ on each of the $2V$ bonds yields the alternative upper bound $(-\operatorname{Tr}(\rho H_L) + \frac{V}{2}) \sin^2\alpha$, giving Remark 3.) Thus, for every $h \in \mathbb{R}$ and $\alpha \in \mathbb{R}$,
$$\frac{E(L, h)}{V} \le \frac{\operatorname{Tr}(\rho H_L)}{V} + \frac{\gamma}{2} \sin^2\alpha - h \frac{\operatorname{Tr}(\rho O_L^1)}{V} \sin\alpha. \tag{4.6}$$

*(1)* By evenness of $e_0$, take $h \in [0, 2\gamma]$. If $m^* = 0$, testing $\Phi_0$ (with $M \Phi_0 = 0$) gives $e_0(0) - e_0(h) \ge 0$, which is (2.4). Assume $m^* > 0$ and pick a sequence of even integers $L_k \to \infty$ with $m_s(L_k) \to m^*$.

Because $\Phi_0$ is a singlet, $\langle \Phi_0, n_1^{2q} \Phi_0 \rangle = \langle \Phi_0, (\mathbf{u} \cdot \mathbf{n}_L)^{2q} \Phi_0 \rangle$ for every $\mathbf{u} \in \mathbb{S}^2$ and every integer $q \ge 0$. Averaging over normalized surface measure $d\sigma(\mathbf{u})$ on $\mathbb{S}^2$, since $\int_{\mathbb{S}^2} (\mathbf{u} \cdot \mathbf{x})^{2q}\, d\sigma(\mathbf{u}) = \frac{1}{2q+1} |\mathbf{x}|^{2q}$ as polynomials on $\mathbb{R}^3$, asymptotic commutativity gives $\langle \Phi_0, n_1^{2q} \Phi_0 \rangle = \frac{1}{2q+1} \langle \Phi_0, R_L^q \Phi_0 \rangle + O_q(V^{-1})$. Fix an integer $p \ge 1$. Since $R_L \ge 0$ is self-adjoint, Jensen's and Hölder's inequalities give $\langle R_L^p \rangle \ge \langle R_L \rangle^p = m_s(L)^{2p}$ and $\langle R_L^{p+1} \rangle \ge \langle R_L^p \rangle^{(p+1)/p} \ge \langle R_L^p \rangle \langle R_L \rangle$. Along $L_k$, therefore, $\liminf_{k \to \infty} \langle \Phi_0, n_1^{2p} \Phi_0 \rangle \ge (m^*)^{2p}/(2p+1) > 0$, so for all sufficiently large $k$, $\rho_{k, p} := \langle \Phi_0, n_1^{2p+2} \Phi_0 \rangle / \langle \Phi_0, n_1^{2p} \Phi_0 \rangle > 0$ is well-defined and satisfies
$$\liminf_{k \to \infty} \rho_{k, p} \ge \frac{2p + 1}{2p + 3} (m^*)^2.$$

For such $k$, define the self-adjoint operator $A_p := n_1^p (I + n_1 / \sqrt{\rho_{k, p}})$ and unit vector $\Psi_p := A_p \Phi_0 / \|A_p \Phi_0\|$. Since $e^{i \pi M}$ preserves $\Phi_0$ and sends $n_1 \mapsto -n_1$, all odd moments $\langle \Phi_0, n_1^{2q+1} \Phi_0 \rangle$ vanish. Thus $\|A_p \Phi_0\|^2 = 2 \langle \Phi_0, n_1^{2p} \Phi_0 \rangle$ and $\langle \Psi_p, n_1 \Psi_p \rangle = \sqrt{\rho_{k, p}}$. Moreover $\|[H_{L_k}, n_1]\| \le V_k^{-1} \sum_{e=(x,y)} \|[h_e, S_x^1 - S_y^1]\| \le 3$, so $\|[H_{L_k}, A_p]\| = O_{p, m^*}(1)$, $\|A_p\| = O_{p, m^*}(1)$, and
$$0 \le \frac{\langle \Psi_p, H_{L_k} \Psi_p \rangle - E_0(L_k)}{V_k} = \frac{\langle A_p \Phi_0, [H_{L_k}, A_p] \Phi_0 \rangle}{2 V_k \langle \Phi_0, n_1^{2p} \Phi_0 \rangle} = O_{p, m^*}(V_k^{-1}) \to 0.$$
Because $[S_{\mathrm{tot}}^1, A_p] = 0$ and $S_{\mathrm{tot}}^1 \Phi_0 = 0$, the pure state $\rho = |\Psi_p\rangle\langle\Psi_p|$ is invariant under $U_x(\pi/2)$. Applying (4.6) with $\alpha \in [0, \pi/2]$ (so $\sin\alpha \ge 0$), sending $k \to \infty$, and then sending $p \to \infty$ gives
$$e_0(0) - e_0(h) \ge h m^* \sin\alpha - \frac{\gamma}{2} \sin^2\alpha \qquad \forall \alpha \in [0, \pi/2].$$
Since $0 \le m^* \le 1/2$ by (1.2) and $0 \le h \le 2\gamma$, we have $h m^* / \gamma \in [0, 1]$; setting $\sin\alpha = h m^* / \gamma$ gives $e_0(0) - e_0(h) \ge \frac{(m^*)^2}{2\gamma} h^2 = \frac{\sqrt{13}-1}{12} (m^*)^2 h^2$, proving (2.4) and (2.5).

*(2)* Again take $h \in [0, 2\gamma]$. Note $m_{\mathrm{sb}} \le 1/2$ because $|\omega(\mathbf{O}_{B_L})| = \sup_{\mathbf{u} \in \mathbb{S}^2} \omega(\mathbf{u} \cdot \mathbf{O}_{B_L}) \le L^2/2$. For each $k$, let $\rho_k$ be the density matrix of $\omega|_{B_{L_k}}$ on $\mathcal{H}_{\Lambda_{L_k}}$ (identifying $B_{L_k}$ with $\Lambda_{L_k}$). Apply a global $\mathrm{SU}(2)$ rotation to $\rho_k$ so that $\operatorname{Tr}(\rho_k \mathbf{O}_{L_k}) = (|\omega(\mathbf{O}_{B_{L_k}})|, 0, 0)$ (leaving $\operatorname{Tr}(\rho_k H_{B_{L_k}}^{\mathrm{open}})$ unchanged), and average over the four-element group: $\bar\rho_k := \frac{1}{4} \sum_{r=0}^3 U_x(r \pi/2) \rho_k U_x(r \pi/2)^\dagger$. Then $\bar\rho_k$ is a $U_x(\pi/2)$-invariant density matrix with $\operatorname{Tr}(\bar\rho_k O_{L_k}^1) = |\omega(\mathbf{O}_{B_{L_k}})|$ and, since $H_{L_k}$ differs from $H_{B_{L_k}}^{\mathrm{open}}$ by $2 L_k$ boundary bonds of norm $3/4$, $\operatorname{Tr}(\bar\rho_k H_{L_k}) \le \omega(H_{B_{L_k}}^{\mathrm{open}}) + \frac{3}{2} L_k$. Applying (4.6) with $\sin\alpha = h m_{\mathrm{sb}} / \gamma \in [0, 1]$ and letting $k \to \infty$ gives (2.4) and (2.5) with $m_{\mathrm{sb}}$ in place of $m^*$. $\square$

---

## 5. Proof of Theorem 3

### 5.1. Double-commutator expansion and $\mathrm{SO}(3)$ averaging

Fix an integer $S \ge 1$ and a real polynomial $p \in \mathbb{R}[u]$ of degree $d$. Set $n_\pm := n_1 \pm i n_2$ and define
$$\widehat{F} := \frac{1}{2}\bigl(n_+^S p(R_L) + p(R_L) n_+^S\bigr), \qquad F(\mathbf{x}) := (x_1 + i x_2)^S p(|\mathbf{x}|^2).$$
Because $[S_{\mathrm{tot}}^3, n_+] = n_+$, $[S_{\mathrm{tot}}^+, n_+] = 0$, $[S_{\mathrm{tot}}^a, R_L] = 0$ for all $a \in \{1, 2, 3\}$, and $\mathbf{S}_{\mathrm{tot}} \Phi_0 = 0$, the vector $\widehat{F} \Phi_0$ satisfies $S_{\mathrm{tot}}^3 \widehat{F} \Phi_0 = S \widehat{F} \Phi_0$ and $S_{\mathrm{tot}}^+ \widehat{F} \Phi_0 = 0$, hence $\mathbf{S}_{\mathrm{tot}}^2 \widehat{F} \Phi_0 = S(S+1) \widehat{F} \Phi_0$. Furthermore, $\widehat{F}^\dagger = \frac{1}{2}(p(R_L) n_-^S + n_-^S p(R_L)) = U_x(\pi)^\dagger \widehat{F} U_x(\pi)$ (since $p$ is real and $U_x(\pi)$ swaps $n_+ \leftrightarrow n_-$ while fixing $R_L$). Writing $H' := H_L - E_0(L)$, since $U_x(\pi)$ preserves $H'$ and $\Phi_0$ and $H' \Phi_0 = 0$,
$$\langle \widehat{F} \Phi_0, H' \widehat{F} \Phi_0 \rangle = \frac{1}{2}\bigl(\langle \Phi_0, \widehat{F}^\dagger H' \widehat{F} \Phi_0 \rangle + \langle \Phi_0, \widehat{F} H' \widehat{F}^\dagger \Phi_0 \rangle\bigr) = \frac{1}{2} \langle \Phi_0, [\widehat{F}^\dagger, [H_L, \widehat{F}]] \Phi_0 \rangle. \tag{5.1}$$

Define the $3 \times 3$ Hermitian operator matrix $D_{ab} := V [n_a, [H_L, n_b]] = V^{-1} \sum_{e=(x,y) \in E} [S_x^a - S_y^a, [h_e, S_x^b - S_y^b]]$. On each bond $e = (x, y)$, using $[h_e, S_x^b - S_y^b] = 2i \sum_{p, q} \varepsilon_{bpq} S_x^p S_y^q$ and $\sum_p \varepsilon_{bpq} \varepsilon_{apc} = \delta_{ba}\delta_{qc} - \delta_{bc}\delta_{qa}$ yields (verified in `verify.py` for all $9$ pairs $(a, b)$)
$$[S_x^a - S_y^a, [h_e, S_x^b - S_y^b]] = -4 \delta_{ab} h_e + 2(S_x^a S_y^b + S_x^b S_y^a). \tag{5.2}$$
Hence $D_{ab} = D_{ba}$, $\sum_{a=1}^3 D_{aa} = -\frac{8}{V} H_L$, $\|D_{ab}\| \le 8$, and $\|[D_{ab}, n_c]\| \le 16/V$ (as only the $2$ sites of $e$ fail to commute with $e$'s summand, and each summand has norm $\le 4$). Also define
$$K_L := \frac{1}{2} \sum_{c, d = 1}^3 (R_L \delta_{cd} - n_c n_d) D_{cd} = \frac{2}{V} \sum_{x \in A} \sum_{c, d = 1}^3 \frac{n_c n_d + n_d n_c}{2} M_x^{cd}, \tag{5.3}$$
where $M_x^{cd} := -\delta_{cd}(\mathbf{S}_x \cdot \mathbf{J}_x) - \frac{1}{2}(S_x^c J_x^d + S_x^d J_x^c)$ (obtained by substituting (5.2) into $K_L$: $\frac{1}{2}(-4)(3R_L - R_L) h_e + 2 R_L h_e = -2 R_L h_e$, and symmetrizing $n_c n_d$ against $S_x^c S_y^d + S_x^d S_y^c$, then grouping $e = (x, y)$ by $x \in A$). By (1.2) and $\|D_{cd}\| \le 8$, $\|K_L\| \le \frac{1}{2} \cdot 9 \cdot 2 \cdot 8 = 72$ for all even $L \ge 4$.

Set $\kappa_S := \frac{1}{2} \int_{-1}^1 (1 - t^2)^S\, dt > 0$, and define the real polynomials $\psi_1, \psi_2 \in \mathbb{R}[u]$ by
$$\psi_1(u) := u^{S-1}\bigl(S p(u) + 2 u p'(u)\bigr)^2, \qquad \psi_2(u) := \begin{cases} -4 p(u) p'(u) - 4 u p'(u)^2 & (S = 1), \\ u^{S-2}\left[\frac{S(S+1)}{2} p(u)^2 - \bigl(S p(u) + 2 u p'(u)\bigr)^2\right] & (S \ge 2). \end{cases}$$

**Lemma 11 (Asymptotic Dirichlet identity).** *With $S \ge 1$ and $p \in \mathbb{R}[u]$ fixed, as $L \to \infty$ (even),*
$$\|\widehat{F} \Phi_0\|^2 = \kappa_S \langle \Phi_0, R_L^S p(R_L)^2 \Phi_0 \rangle + O_{S, p}(V^{-1}), \tag{5.4}$$
$$V \langle \widehat{F} \Phi_0, (H_L - E_0(L)) \widehat{F} \Phi_0 \rangle = \kappa_S \Bigl(4|e_0(L)| \langle \Phi_0, \psi_1(R_L) \Phi_0 \rangle + \operatorname{Re} \langle \Phi_0, \psi_2(R_L) K_L \Phi_0 \rangle\Bigr) + O_{S, p}(V^{-1}). \tag{5.5}$$

*Proof.* Equation (5.4) follows from $\mathrm{SU}(2)$ invariance of $\Phi_0$: expanding $\widehat{F}^\dagger \widehat{F}$ into canonical order gives $\langle \Phi_0, \mathcal{Q}(|F|^2) \Phi_0 \rangle + O_{S, p}(V^{-1})$; averaging over normalized Haar measure $d\mu(Q)$ on $\mathrm{SO}(3)$ replaces $|F(\mathbf{x})|^2$ by $\int_{\mathrm{SO}(3)} |F(Q \mathbf{x})|^2 d\mu(Q) = |\mathbf{x}|^{2S} p(|\mathbf{x}|^2)^2 \int_{\mathbb{S}^2} (u_1^2 + u_2^2)^S d\sigma(\mathbf{u}) = \kappa_S |\mathbf{x}|^{2S} p(|\mathbf{x}|^2)^2$, and re-expanding back to $R_L^S p(R_L)^2$ adds $O_{S, p}(V^{-1})$.

For (5.5), expand $\widehat{F}^\dagger$ and $\widehat{F}$ into linear combinations of words $A = n_{a_1} \cdots n_{a_r}$ and $B = n_{b_1} \cdots n_{b_s}$ ($r, s \le S + 2d$). By the Leibniz rule,
$$[A, [H_L, B]] = \sum_{i=1}^r \sum_{j=1}^s A_{<i} \Bigl( [n_{a_i}, B_{<j}] [H_L, n_{b_j}] B_{>j} + B_{<j} [n_{a_i}, [H_L, n_{b_j}]] B_{>j} + B_{<j} [H_L, n_{b_j}] [n_{a_i}, B_{>j}] \Bigr) A_{>i}.$$
In the first and third terms, $[n_a, n_b] = \frac{i}{V^2} \sum_c \varepsilon_{abc} S_{\mathrm{tot}}^c$. Whenever $S_{\mathrm{tot}}^c$ stands to the left of a product $X$ of at most $r + s$ factors drawn from $\{n_e\}$ and at most one factor $[H_L, n_e]$, since $S_{\mathrm{tot}}^c \Phi_0 = 0$, we have $S_{\mathrm{tot}}^c X \Phi_0 = [S_{\mathrm{tot}}^c, X] \Phi_0$. Because $\|[S_{\mathrm{tot}}^c, n_e]\| \le 1/2$ and $[S_{\mathrm{tot}}^c, [H_L, n_e]] = [H_L, [S_{\mathrm{tot}}^c, n_e]]$ has norm $\le 3$ (by Jacobi's identity and $[S_{\mathrm{tot}}^c, H_L] = 0$), the Leibniz rule gives $\|S_{\mathrm{tot}}^c X \Phi_0\| = O_{r, s}(1)$. Dividing by $V^2$ and multiplying by $V$ shows that the first and third terms contribute $O_{r, s}(V^{-1})$ to $V \langle \Phi_0, [A, [H_L, B]] \Phi_0 \rangle$.

In the middle term, $V [n_{a_i}, [H_L, n_{b_j}]] = D_{a_i b_j}$. Moving $D_{a_i b_j}$ to the right (cost $O_{r, s}(V^{-1})$ via $\|[D_{ab}, n_c]\| \le 16/V$) and sorting the remaining $n$-factors into canonical order (cost $O_{r, s}(V^{-1})$ via (4.2) and $\|D_{ab}\| \le 8$) gives, upon summing over the words of $\widehat{F}^\dagger$ and $\widehat{F}$ in (5.1),
$$V \langle \widehat{F} \Phi_0, H' \widehat{F} \Phi_0 \rangle = \frac{1}{2} \sum_{a, b = 1}^3 \langle \Phi_0, \mathcal{Q}(\overline{\partial_a F}\, \partial_b F) D_{ab} \Phi_0 \rangle + O_{S, p}(V^{-1}).$$
Conjugating inside $\langle \Phi_0, \cdot\, \Phi_0 \rangle$ by a global $\mathrm{SU}(2)$ rotation corresponding to $Q \in \mathrm{SO}(3)$ (so $n_a \mapsto (Q \mathbf{n})_a$ and $D_{ab} \mapsto \sum_{c, d} Q_{ac} Q_{bd} D_{cd}$), re-sorting $\mathcal{Q}(\overline{\partial_a F}\, \partial_b F)(Q \mathbf{n}) = \mathcal{Q}((\overline{\partial_a F}\, \partial_b F) \circ Q) + O_{S, p}(V^{-1})$ uniformly in $Q$, applying the chain rule $\sum_a (\partial_a F)(Q \mathbf{x}) Q_{ac} = \partial_c (F \circ Q)(\mathbf{x})$, and integrating over $Q \in \mathrm{SO}(3)$ replaces $\mathcal{Q}(\overline{\partial_a F}\, \partial_b F)$ by $\mathcal{Q}(T_{cd})$, where
$$T_{cd}(\mathbf{x}) := \int_{\mathrm{SO}(3)} \overline{\partial_c (F \circ Q)(\mathbf{x})}\, \partial_d (F \circ Q)(\mathbf{x})\, d\mu(Q).$$

To evaluate the polynomial $T_{cd}(\mathbf{x})$, fix $\mathbf{x} \ne 0$, write $r = |\mathbf{x}|$, $u = r^2$, $\hat{\mathbf{x}} = \mathbf{x}/r$, and $g(r) := r^S p(r^2)$. Right-invariance of $d\mu$ implies $T(Q_0 \mathbf{x}) = Q_0 T(\mathbf{x}) Q_0^{\mathsf{T}}$ for all $Q_0 \in \mathrm{SO}(3)$, and left-invariance under $Q \mapsto \operatorname{diag}(1, -1, -1) Q \in \mathrm{SO}(3)$ (which conjugates $F$) implies $T_{cd}(\mathbf{x})$ is real, hence symmetric. Therefore $T_{cd}(\mathbf{x}) = \alpha_T(r) \hat x_c \hat x_d + \beta_T(r)(\delta_{cd} - \hat x_c \hat x_d)$. Since $\hat{\mathbf{x}} \cdot \nabla (F \circ Q)(\mathbf{x}) = g'(r) ((Q \hat{\mathbf{x}})_1 + i (Q \hat{\mathbf{x}})_2)^S$, we get $\alpha_T(r) = \kappa_S g'(r)^2$. For the trace $\alpha_T(r) + 2 \beta_T(r) = \int_{\mathbb{S}^2} |(\nabla F)(r \mathbf{v})|^2 d\sigma(\mathbf{v})$, writing $y_+ = y_1 + i y_2$ and $\rho^2 = y_1^2 + y_2^2$ gives
$$|\nabla F(\mathbf{y})|^2 = 2 S^2 \rho^{2S-2} p(u)^2 + 4 S \rho^{2S} p(u) p'(u) + 4 r^2 \rho^{2S} p'(u)^2.$$
Integrating by parts gives $\int_{-1}^1 (1 - t^2)^S dt = 2S \int_{-1}^1 t^2 (1 - t^2)^{S-1} dt = 2S \int_{-1}^1 ((1-t^2)^{S-1} - (1-t^2)^S) dt$, so $(2S + 1) \kappa_S = 2S \kappa_{S-1}$ and thus $2 S^2 \kappa_{S-1} = (S^2 + S(S+1)) \kappa_S$. Substituting $g'(r) = r^{S-1}(S p(u) + 2 u p'(u))$ yields $\alpha_T(r) + 2\beta_T(r) = \kappa_S [g'(r)^2 + S(S+1) g(r)^2 / r^2]$, hence $\beta_T(r) = \frac{1}{2} \kappa_S S(S+1) g(r)^2 / r^2$. Rewriting $T_{cd}$ as
$$\frac{1}{\kappa_S} T_{cd}(\mathbf{x}) = g'(r)^2 \delta_{cd} + \left(\frac{S(S+1)}{2} \frac{g(r)^2}{r^2} - g'(r)^2\right) \left(\delta_{cd} - \frac{x_c x_d}{r^2}\right) = \psi_1(|\mathbf{x}|^2) \delta_{cd} + \psi_2(|\mathbf{x}|^2)(|\mathbf{x}|^2 \delta_{cd} - x_c x_d),$$
both sides are polynomials agreeing on $\mathbb{R}^3 \setminus \{0\}$, hence identical on $\mathbb{R}^3$. Re-ordering $\mathcal{Q}(\frac{1}{\kappa_S} T_{cd})$ back into $\psi_1(R_L) \delta_{cd} + \psi_2(R_L)(R_L \delta_{cd} - n_c n_d)$ (cost $O_{S, p}(V^{-1})$), using $\frac{1}{2} \sum_c D_{cc} \Phi_0 = -\frac{4}{V} H_L \Phi_0 = 4|e_0(L)| \Phi_0$ (as $e_0(L) < 0$ by Lemma 10(2)) and (5.3), and taking real parts yields (5.5). $\square$

### 5.2. Spin-$K$ coherent-state identity and completion of Theorem 3

**Lemma 12 (Coherent-state bound on $K_L$).** *For every even $L \ge 4$ and every singlet vector $\chi \in \mathcal{H}$ ($\mathbf{S}_{\mathrm{tot}} \chi = 0$),*
$$-2 \langle \chi, R_L \chi \rangle - \frac{110}{V} \|\chi\|^2 \le \operatorname{Re} \langle \chi, K_L \chi \rangle \le \gamma \langle \chi, R_L \chi \rangle + \frac{110}{V} \|\chi\|^2. \tag{5.6}$$

*Proof.* First consider an irreducible spin-$K$ representation $\mathcal{V}_K$ ($2K \in \mathbb{Z}_{\ge 0}$) with spin operators $\mathbf{K} = (K^1, K^2, K^3)$ and orthonormal $K^3$-eigenbasis $\{|K, m\rangle : m = -K, \dots, K\}$. For $\mathbf{u} = (\sin\theta \cos\phi, \sin\theta \sin\phi, \cos\theta) \in \mathbb{S}^2$, the unit coherent state
$$|\mathbf{u}\rangle := \sum_{p=0}^{2K} \sqrt{\binom{2K}{p}} \left(\cos\frac{\theta}{2}\right)^p \left(\sin\frac{\theta}{2}\, e^{i\phi}\right)^{2K - p} |K, p - K\rangle$$
is the $2K$-fold tensor power of $\cos\frac{\theta}{2} |\uparrow\rangle + \sin\frac{\theta}{2} e^{i\phi} |\downarrow\rangle$ in the symmetric subspace $\operatorname{Sym}^{2K}(\mathbb{C}^2) \cong \mathcal{V}_K$, hence spans the unique $+K$ eigenspace of $\mathbf{u} \cdot \mathbf{K}$. Let $P_K(\mathbf{u}) := |\mathbf{u}\rangle\langle\mathbf{u}|$. Integrating over $d\sigma(\mathbf{u}) = \frac{1}{4\pi} \sin\theta\, d\theta\, d\phi$, the $\phi$-integral kills off-diagonal terms in the $K^3$-basis, and substituting $t = \cos^2(\theta/2) \in [0, 1]$ (so $\cos\theta = 2t - 1$) with the Beta integral $\int_0^1 t^a (1 - t)^b dt = \frac{a! b!}{(a+b+1)!}$ yields $(2K+1) \int_{\mathbb{S}^2} P_K(\mathbf{u})\, d\sigma(\mathbf{u}) = I_{\mathcal{V}_K}$ and, for $p = K + m$, $q = 2K - p$,
$$\langle K, m | (2K+1) \int_{\mathbb{S}^2} u_3^2 P_K(\mathbf{u})\, d\sigma(\mathbf{u}) | K, m \rangle = (2K+1) \binom{2K}{p} \int_0^1 (4t^2 - 4t + 1) t^p (1 - t)^q\, dt$$
$$= \frac{4(p+1)(p+2) - 4(p+1)(2K+3) + (2K+2)(2K+3)}{2(K+1)(2K+3)} = \frac{4(m^2 - (K+1)^2) + 2(K+1)(2K+3)}{2(K+1)(2K+3)} = \frac{2 m^2 + K + 1}{(K+1)(2K+3)}$$
(checked in `verify.py` for $2K = 0, \dots, 12$). Thus $(K^3)^2 = \frac{(K+1)(2K+3)(2K+1)}{2} \int_{\mathbb{S}^2} u_3^2 P_K(\mathbf{u})\, d\sigma(\mathbf{u}) - \frac{K+1}{2} I_{\mathcal{V}_K}$. Rotating $\mathbf{e}_3$ to any $\mathbf{v} \in \mathbb{S}^2$ (using $\mathrm{SU}(2)$ covariance of $P_K(\mathbf{u})$ and rotation invariance of $d\sigma$), scaling to $\mathbf{v} \in \mathbb{R}^3$, and polarizing gives
$$\frac{K^c K^d + K^d K^c}{2} = \frac{(K+1)(2K+3)(2K+1)}{2} \int_{\mathbb{S}^2} u_c u_d P_K(\mathbf{u})\, d\sigma(\mathbf{u}) - \frac{K+1}{2} \delta_{cd} I_{\mathcal{V}_K}. \tag{5.7}$$

Now fix $x \in A$. Because $N[x] = \{x\} \cup N(x)$ meets $A$ only at $x$, the operator $\mathbf{K}_x := \mathbf{S}_A - \mathbf{S}_x = \sum_{z \in A \setminus \{x\}} \mathbf{S}_z$ acts on $\mathcal{H}_{A \setminus \{x\}}$, disjoint from the support $N[x]$ of $M_x^{cd}$. Note $\sum_{c, d} u_c u_d M_x^{cd} = W_x(\mathbf{u})$ and $\sum_c M_x^{cc} = -4 \mathbf{S}_x \cdot \mathbf{J}_x$. Decompose $\mathcal{H}_{A \setminus \{x\}} = \bigoplus_\alpha \mathcal{V}_{K_\alpha}$ into $\mathrm{SU}(2)$ irreps (each with $0 \le K_\alpha \le V/4$). On each summand $\mathcal{V}_K \otimes \mathcal{H}_{N[x]}$, applying (5.7) together with $P_K(\mathbf{u}) \ge 0$, Lemma 10(1) ($-2 I \le W_x(\mathbf{u}) \le \gamma I$ and $\|\mathbf{S}_x \cdot \mathbf{J}_x\| \le 3/2$), $\frac{(K+1)(2K+3)}{2} = K(K+1) + \frac{3}{2}(K+1)$, and $\gamma < 5/2$ gives
$$-2 K(K+1) I - 6(K+1) I \le \sum_{c, d = 1}^3 \frac{K^c K^d + K^d K^c}{2} \otimes M_x^{cd} \le \gamma K(K+1) I + 7(K+1) I.$$
Since $7(K + 1) \le 7(\frac{V}{4} + 1) \le 3 V$ for $V \ge 16$, summing over $\alpha$ and multiplying by $4/V^2$ yields the operator inequality on $\mathcal{H}$:
$$-2 \cdot \frac{4}{V^2} \mathbf{K}_x^2 - \frac{12}{V} I \le \frac{4}{V^2} \sum_{c, d = 1}^3 \frac{K_x^c K_x^d + K_x^d K_x^c}{2} M_x^{cd} \le \gamma \cdot \frac{4}{V^2} \mathbf{K}_x^2 + \frac{12}{V} I. \tag{5.8}$$

Finally, let $\chi \in \mathcal{H}$ satisfy $\mathbf{S}_{\mathrm{tot}} \chi = 0$. Since $n_c = \frac{2}{V} S_A^c - \frac{1}{V} S_{\mathrm{tot}}^c$, we have $n_d \chi = \frac{2}{V} S_A^d \chi$ and
$$n_c n_d \chi = \frac{4}{V^2} S_A^c S_A^d \chi - \frac{2}{V^2} [S_{\mathrm{tot}}^c, S_A^d] \chi.$$
Because $\|[S_{\mathrm{tot}}^c, S_A^d]\| \le V/4$, $\|K_x^c\| \le V/4$, and $\|S_x^c\| = 1/2$, we get $\|(n_c n_d - \frac{4}{V^2} S_A^c S_A^d) \chi\| \le \frac{1}{2V} \|\chi\|$ and $\|\frac{4}{V^2}(S_A^c S_A^d - K_x^c K_x^d)\| \le \frac{1}{V} + \frac{1}{V^2} \le \frac{2}{V}$, so $\|( \frac{n_c n_d + n_d n_c}{2} - \frac{4}{V^2} \frac{K_x^c K_x^d + K_x^d K_x^c}{2} ) \chi\| \le \frac{3}{V} \|\chi\|$ (and summing $c = d$ gives $\|(R_L - \frac{4}{V^2} \mathbf{K}_x^2) \chi\| \le \frac{9}{V} \|\chi\|$). Since $\|M_x^{cd}\| \le \frac{3}{2} + \frac{1}{2} \cdot 2 = \frac{5}{2}$, substituting into (5.3) (letting the Hermitian operator $\frac{n_c n_d + n_d n_c}{2}$ act on the bra $\chi$) and applying (5.8) (averaged over the $V/2$ sites $x \in A$, with $12 + 9 \cdot 3 \cdot \frac{5}{2} + 9 \gamma < 12 + 68 + 23 = 103 < 110$) proves (5.6). $\square$

*Proof of Theorem 3.* Equation (2.6) is Lemma 10. Let $L_k \to \infty$ be any sequence of even integers with $\liminf_{k \to \infty} m_s(L_k) > 0$, and fix an integer $S \ge 1$. For each $L$, let $\nu_L$ be the spectral probability measure of the self-adjoint operator $R_L$ in $\Phi_0$, so $\langle \Phi_0, \phi(R_L) \Phi_0 \rangle = \int_{[0, 1]} \phi(u)\, d\nu_L(u)$ for every $\phi \in C([0, 1])$. By (1.2), $\operatorname{supp}(\nu_L) \subset [0, \frac{1}{4} + \frac{1}{V}] \subset [0, 1]$. Passing to a subsequence attaining $\limsup_{k \to \infty} m_s(L_k)^2 L_k^2 (E_S(L_k) - E_0(L_k))$ and then to a further subsequence (still denoted $L_k$), by compactness of $[0, 1]$ we may assume $\nu_{L_k} \Rightarrow \nu$ weakly for some Borel probability measure $\nu$ supported on $[0, 1/4]$, with $m^2 := \int_{[0, 1/4]} u\, d\nu(u) = \lim_{k \to \infty} m_s(L_k)^2 > 0$.

Fix any real polynomial $p \in \mathbb{R}[u]$ such that $\int_{[0, 1/4]} u^S p(u)^2\, d\nu(u) > 0$, and let $\psi_1, \psi_2$ be as in Lemma 11. Write $\psi_2 = \psi_2^+ - \psi_2^-$ with $\psi_2^\pm(u) = \max(\pm \psi_2(u), 0) \ge 0$. For any $\tau \in (0, 1]$, by Weierstrass approximation choose real polynomials $q_+, q_-$ with $\sup_{u \in [0, 1]} |q_\pm(u) - \sqrt{\psi_2^\pm(u)}| \le \tau$, so $\sup_{u \in [0, 1]} |q_\pm(u)^2 - \psi_2^\pm(u)| \le \omega(\tau) \to 0$ as $\tau \downarrow 0$. Since $\|[R_L, n_c]\| \le 3/(2V)$ and $\|[R_L, D_{cd}]\| \le 48/V$, we have $\|[R_L, K_L]\| = O(V^{-1})$ and hence $\|[q_\pm(R_L), K_L]\| = O_{q_\pm}(V^{-1})$. Because $\chi_\pm := q_\pm(R_L) \Phi_0$ are singlets of bounded norm ($\le \|q_\pm\|_{\infty, [0, 1]}$) and $\|K_L\| \le 72$, Lemma 12 yields
$$\operatorname{Re} \langle \Phi_0, \psi_2(R_{L_k}) K_{L_k} \Phi_0 \rangle \le 144 \omega(\tau) + \operatorname{Re} \langle \chi_+, K_{L_k} \chi_+ \rangle - \operatorname{Re} \langle \chi_-, K_{L_k} \chi_- \rangle + O_{q_+, q_-}(V_k^{-1})$$
$$\le (144 + \gamma + 2) \omega(\tau) + \int_{[0, 1]} \bigl(\gamma u \psi_2^+(u) + 2 u \psi_2^-(u)\bigr) d\nu_{L_k}(u) + O_{q_+, q_-}(V_k^{-1}).$$
For all sufficiently large $k$, $L_k^2 \ge 2S$ and $\|\widehat{F} \Phi_0\|^2 > 0$ by (5.4), so $L_k^2(E_S(L_k) - E_0(L_k)) \le V_k \langle \widehat{F} \Phi_0, (H_{L_k} - E_0(L_k)) \widehat{F} \Phi_0 \rangle / \|\widehat{F} \Phi_0\|^2$. Applying Lemma 11, taking $\limsup_{k \to \infty}$ (using $\nu_{L_k} \Rightarrow \nu$, $\operatorname{supp}(\nu) \subset [0, 1/4]$, and $|e_0(L_k)| \to |e_0(0)|$), and then letting $\tau \downarrow 0$ yields
$$\Lambda_S := \limsup_{k \to \infty} L_k^2\bigl(E_S(L_k) - E_0(L_k)\bigr) \le \frac{\int_{[0, 1/4]} \bigl[4|e_0(0)| \psi_1(u) + \gamma \phi_2^+(u) + 2 \phi_2^-(u)\bigr] d\nu(u)}{\int_{[0, 1/4]} u^S p(u)^2\, d\nu(u)}, \tag{5.9}$$
where $\phi_2(u) := u \psi_2(u) = u^{S-1}\bigl[\frac{S(S+1)}{2} p(u)^2 - (S p(u) + 2 u p'(u))^2\bigr]$.

For any $f \in C^1([0, 1/4])$ with $\int_{[0, 1/4]} u^S f(u)^2\, d\nu(u) > 0$, approximating $f'$ uniformly on $[0, 1/4]$ by polynomials $r_n$ and setting $p_n(u) := f(0) + \int_0^u r_n(s)\, ds$ yields polynomials with $p_n \to f$ and $p_n' \to f'$ uniformly on $[0, 1/4]$. Since $x \mapsto x^\pm$ are $1$-Lipschitz, (5.9) holds with $f$ in place of $p$.

*(1)* If $S = 1$, take $p(u) \equiv 1$ in (5.9): then $\psi_1(u) = 1$, $\phi_2(u) = 0$, and the denominator is $\int u\, d\nu(u) = m^2$, giving $\Lambda_1 \le 4|e_0(0)| / m^2$. If $S \ge 2$, take $f_\epsilon(u) := (u + \epsilon^2)^{-(S-1)/2} \in C^1([0, 1/4])$ for $\epsilon > 0$. Since $S f_\epsilon(u) + 2 u f_\epsilon'(u) = \frac{u + S \epsilon^2}{u + \epsilon^2} f_\epsilon(u)$, we have
$$u^S f_\epsilon(u)^2 = u \left(\frac{u}{u + \epsilon^2}\right)^{S-1}, \qquad \psi_{1, \epsilon}(u) = \left(\frac{u}{u + \epsilon^2}\right)^{S-1} \left(\frac{u + S \epsilon^2}{u + \epsilon^2}\right)^2,$$
$$\phi_{2, \epsilon}(u) = \left(\frac{u}{u + \epsilon^2}\right)^{S-1} \left[\frac{S(S+1)}{2} - \left(\frac{u + S \epsilon^2}{u + \epsilon^2}\right)^2\right].$$
On $[0, 1/4]$, $0 \le \frac{u}{u+\epsilon^2} \le 1$ and $1 \le \frac{u + S\epsilon^2}{u + \epsilon^2} \le S$, so all three expressions are uniformly bounded independently of $\epsilon > 0$. As $\epsilon \downarrow 0$, they vanish at $u = 0$ (as $S - 1 \ge 1$) and converge for every $u \in (0, 1/4]$ to $u$, $1$, and $\frac{S(S+1) - 2}{2} > 0$, respectively. By dominated convergence,
$$m^2 \Lambda_S \le \nu\bigl((0, 1/4]\bigr) \left[4|e_0(0)| + \frac{\gamma}{2}\bigl(S(S+1) - 2\bigr)\right] \le 4|e_0(0)| + \frac{1 + \sqrt{13}}{4}\bigl(S(S+1) - 2\bigr).$$
This proves (2.7) along any sequence with $\liminf m_s(L_k) > 0$, and hence over all even $L \to \infty$ (together with (2.8)) whenever $m_* > 0$.

*(2)* If $\langle \Phi_0, (R_L - m^2)^2 \Phi_0 \rangle \to 0$ with $m > 0$, then for every subsequence $L_k$ as above, $\int (u - m^2)^2 d\nu(u) = 0$, so $\nu = \delta_{m^2}$. Substituting the linear polynomial $p(u) := 1 - \frac{S}{2 m^2}(u - m^2)$ directly into (5.9) gives $p(m^2) = 1$, $S p(m^2) + 2 m^2 p'(m^2) = 0$, $\psi_1(m^2) = 0$, $\phi_2^+(m^2) = \frac{S(S+1)}{2} m^{2(S-1)}$, and $\phi_2^-(m^2) = 0$. Thus $\Lambda_S \le \frac{\gamma}{2 m^2} S(S+1) = \frac{1 + \sqrt{13}}{4 m^2} S(S+1)$, proving (2.9). $\square$

---

## 6. How the Computation Enters

The standalone script `verify.py` (standard library only: `fractions.Fraction`, `math`, `sys`; zero floating-point or complex literals; zero `assert` statements; all failures raise `CheckFailure` and print `NOT VERIFIED`) executes four deterministic blocks:

1. **Exact fixed polyomino counts and 3-ary tree tail (`check_polyominoes`):** Computes $A_1, \dots, A_{10}$ by both leaf-addition enumeration and Redelmeier's algorithm, checks they agree with $(1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446)$, and verifies the fixed-point arithmetic $1 + \frac{4}{27}(3/2)^3 = 3/2$ and $(81/16)/(27/4) = 3/4$ for Lemma 8.
2. **Theorem 1 constants (`check_theorem1_constants`):** Using outward-rounded rational enclosures (`sqrt_up`, `sqrt_dn`, `exp_up`, `exp_dn`, `round_up` at precision $10^{-24}$), certifies for $(\delta, R, h_{\max}, \alpha, t_{\max}, \eta_{\mathrm{cap}}) = (1/4000, 27, 5, 1/50000, 1/10000, 1/100000)$ the bounds $g_{3, 0} \le 0.9812758646$, $c_\ell \le 0.1250163579 < 0.1251$, $u_{\mathrm{norm}} \le 1.0002000413 < 1.0003$, $M_1 \le 0.5914377096 < 0.62$, $M_2 \le 0.9439708171 < 1.2$, $\rho_Q \le 0.4564397219 < 1/2$, $c_Q \le 0.5596911923 < 0.57$, $\rho_L \le 0.4485325464 < 1/2$, $c_L \le 2.0826312736 < 2.1$, $\eta_{\max} \le 5.662 \times 10^{-9} < 10^{-8} < 10^{-5}$, and $\varepsilon_{\mathrm{lb}} \ge 0.000001193994 > 119 \times 10^{-8} > 10^{-6}$, together with the `geom_poly` identities, the large-field check $1/16 - 3/50 = 1/400 > 10^{-6}$, and the Corollary 1.1 fractions $62499/500000$, $62499/1000000$, and $250000/62499 > 4 + 6.4 \times 10^{-5}$.
3. **Discrete-time link algebra (`check_discrete_link_algebra`):** Performs exact $\mathbb{Q}[i]$ checks of the single-bin identities in Lemma 5(2) (at $\cos\theta = 4/5, \sin\theta = 3/5$), the vacuum identities $\langle \mathbf{0} | G_N W_N | \mathbf{0} \rangle = 0$ and $\langle \mathbf{0} | G_N^2 W_N | \mathbf{0} \rangle = -\frac{1}{4}(1 - 1/N) \ell_N(0)$ for $N = 2, 3$, and the sector norm bounds of Lemma 2 for $N = 2, 3$ via exact rational $LDL^{\mathsf{T}}$ positivity checks.
4. **Spin algebra, star/plaquette matrices, and enclosures (`check_spin_and_theorems23`):** Verifies (1.1), the spin-$1/2$ and Levi-Civita identities, the spectrum of $h_e$, (5.2), the canting identities (4.3)–(4.4) at $\cos\alpha = 3/5, \sin\alpha = 4/5$, the exact annihilating polynomials of the $32 \times 32$ symmetric matrices $W$ and $\mathbf{S}_0 \cdot \mathbf{J}$ (and non-vanishing without the $W^2 - W - 3I$ and $H_{\mathrm{star}} + \frac{3}{2} I$ factors), the $16$-dimensional $2 \times 2$ plaquette computation ($e_0(L) \le -197/338$, $394/169 > \gamma$), the Beta-integral identity in Lemma 12 for $2K = 0, \dots, 12$, the decimal enclosures (2.3) and ratio $2(\sqrt{13}-1)/3 \in (1.7370, 1.7371)$, the $8 \times 8$ spectrum of $\mathbf{S}_0 \cdot (\mathbf{S}_1 + \mathbf{S}_2)$ and Tasaki constants below, and the conditional numerical bounds in Section 7.

---

## 7. Relation to Earlier Work and Conditional Remarks

1. **Lower bound (Theorem 1 and Corollary 1.1).** The standard Dyson–Lieb–Simon Gaussian-domination bound (stated in the PC-90723 problem description [1], citing Dyson–Lieb–Simon 1978 and Misaki [5, Proposition 8.1]) gives $E(L, h) \ge E_0(L) - L^2 h^2/16$, $\limsup_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 \le 1/8$, and $L^2(E_S(L) - E_0(L)) \ge 4 S^2$. Theorem 1 strictly improves all three bounds unconditionally. The improvement ($1/8$ to $0.124998$, and $4$ to $\approx 4.000064$) is numerically tiny compared with the quantum Monte Carlo values reported in the problem description citing Sandvik [4] ($\chi_\perp = 0.065690(5)$, $1/\chi_\perp \approx 15.223$), because the link-unitary perturbation operates at a small slab width $\delta = 1/4000$.
2. **Susceptibility lower bound (Theorem 2).** The PC-90723 problem statement [1] proves $\liminf_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 \ge (m^*)^2/4$ for a periodic infinite-volume ground state with staggered magnetization $m^*$ by averaging over $\{0, \pi\}$ rotations about the $x$-axis and bounding $|S_x^1 S_y^1 + S_x^3 S_y^3| \le 1/2$ bondwise. Theorem 2 averages over the four-element group $\{0, \pi/2, \pi, 3\pi/2\}$ and uses the $5$-site star operator $W_x(\mathbf{e}_1) \le \gamma I$, replacing $1/4$ by $(\sqrt{13}-1)/6 \in (0.43425, 0.43426)$, and also constructs the $U_x(\pi/2)$-symmetric trial state directly from the finite-volume singlet $\Phi_0$ (eliminating the need to pass to an infinite-volume symmetry-broken state first).
   - *Conditional numerical remark (relying on unrefereed 2026 preprints; proofs and certificates not verified here):* Chadha et al. [3, Eqs. (25)–(26), p. 6; unrefereed] claim certified bounds $e_0(0) \le -0.668047$ and $m_x^2 \ge 7.63 \times 10^{-4}$ for sufficiently large periodic square lattices. By $\mathrm{SU}(2)$ invariance, $m_s(L)^2 = 3 m_{\Lambda, x}^2$, giving $(m^*)^2 \ge m_*^2 \ge 2.289 \times 10^{-3}$; plugged into Theorem 2(1), this yields $\liminf_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 > 9.94 \times 10^{-4}$ (certified $\ge 0.00099401$ in `verify.py`, vs. $0.00057225$ with factor $1/4$). Also $2(0.668047) + 1 = 2.336094 > \gamma$, so $\gamma$ is strictly tighter than $2|e_0(0)| + 1$. Misaki [5, abstract; unrefereed] claims an $\mathbb{S}^2$ sphere of degenerate infinite-volume Néel ground states of squared radius $r_N^2 \ge 81/10000$; plugged into Theorem 2(2) with $m_{\mathrm{sb}} = 9/100$, this yields $\liminf_{h \downarrow 0} 2(e_0(0) - e_0(h))/h^2 > 3.517 \times 10^{-3}$ (certified $\ge 0.00351749$, vs. $2.025 \times 10^{-3}$ with factor $1/4$).
3. **Tower upper bound (Theorem 3).** Tasaki [2, Theorem 3.1 and Corollary 3.2, Section 3.3, pp. 12–13; proof in Section 4.4, Eqs. (4.61)–(4.62), p. 25], extending Koma and Tasaki (1994), proves uniformly for $|M| \le C_1 L$ (under LRO with $M_L = 0$) that $E_{|M|}(L) - E_0(L) \le A M^2/V + B M^4/V^2 \le C_2 M^2/V$, where $A = 12 \zeta^2 o_0^2 h_0 / q_0$. For the 2D spin-$1/2$ Heisenberg model, $o_0 = \|S_x^\pm\| = 1$ and $q_0 = m_*^2/3$; with the minimal L-shaped translation-invariant local term $\hat h_x = \mathbf{S}_x \cdot (\mathbf{S}_{x+e_1} + \mathbf{S}_{x+e_2})$ ($\zeta = 3$, $h_0 = \|\hat h_x\| = 1$, verified in `verify.py`), $A = 324 / m_*^2$ (and with the $5$-site star $\hat h_x = \frac{1}{2} \mathbf{S}_x \cdot \mathbf{J}_x$, $\zeta = 5$, $h_0 = 3/4$, $A = 675 / m_*^2$). Theorem 3 trades uniformity in $|M| \le C_1 L$ for fixed $S \ge 1$ as $L \to \infty$, reducing the leading $S^2$ coefficient from $324/m_*^2$ (and from the $S = 1$ double-commutator scale $2|e_0(0)|/m_*^2$) to $(1 + \sqrt{13})/(4 m_*^2) \approx 1.1514 / m_*^2$. At the non-rigorous QMC values $e_0 = -0.669441857(7)$ and $m_s = 0.307447(2)$ from Sandvik [4, abstract], $4|e_0|/m_s^2 \approx 28.33$ while $\gamma/m_s^2 \approx 24.36$ (and $m_s^2/\gamma \approx 0.0410$ vs. $m_s^2/4 \approx 0.0236$, against $\chi_\perp = 0.065690(5)$ quoted in [1]).

---

## References (only sources directly opened)

1. PC-90723 problem statement, OpenRSI Foundation Physics Commons issue #5715, https://github.com/OpenRSI-Foundation/physics-commons/issues/5715 (checked 2026-12-24 UTC). *(Standard results such as the Lieb–Mattis theorem (1962), existence of $e_0(h)$, and the baseline DLS bound are taken from this problem statement; the cited papers by Dyson–Lieb–Simon 1978, Lieb–Mattis 1962, and Koma–Tasaki 1994 were not directly opened.)*
2. H. Tasaki, "Long-range order, 'tower' of states, and symmetry breaking in lattice quantum systems", *J. Stat. Phys.* **174**, 735–761 (2019), revised version arXiv:1807.05847v6 (https://arxiv.org/abs/1807.05847). Read: abstract, Sections 3.1–3.3 (pp. 10–13, Theorem 3.1 and Corollary 3.2), and Section 4.4 (pp. 22–25, Eqs. (4.46)–(4.63)).
3. N. Chadha, T. Wang, P. A. Nosov, M. G. Scheer, and E. Khalaf, "Establishing Néel order in the square-lattice antiferromagnetic Heisenberg model: a bootstrap proof", **unrefereed preprint**, arXiv:2611.03241v1, 2 November 2026 (https://arxiv.org/abs/2611.03241). Read: abstract, introduction, model setup (pp. 1–2), and Eqs. (25)–(26) (p. 6). Proofs and certificates not checked; not used in any theorem proof.
4. A. W. Sandvik, "High-precision ground state parameters of the two-dimensional spin-1/2 Heisenberg model on the square lattice", *J. Stat. Mech.* (2026) 043101, doi:10.1088/1742-5468/ae4f80, arXiv:2601.20189 (https://arxiv.org/abs/2601.20189). Read: arXiv abstract page only (QMC values of $e_0$ and $m_s$; the value $\chi_\perp = 0.065690(5)$ is quoted via [1]).
5. K. Misaki, "Ground-state phases, optical Drude weight, and the zero-magnetization plateau in the square-lattice spin-1/2 XXZ model", **unrefereed preprint**, hexagon:2612.06186v1, 22 December 2026 (https://hexagonmath.org/abs/2612.06186v1). Read: abstract page only. Proofs not checked; not used in any theorem proof.
