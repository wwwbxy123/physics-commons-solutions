# Positive twist stiffness, bounded transverse susceptibility, and a one-sided $T^4$ free-energy bound for the 3D quantum Heisenberg antiferromagnet

## 1. Model, results, and scope

We consider the three-dimensional quantum Heisenberg antiferromagnet as formulated in Physics Commons [PC-90738, issue #5735](https://github.com/OpenRSI-Foundation/physics-commons/issues/5735) [1]. For an even integer $L \ge 4$, let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$ be the periodic simple cubic lattice with $N = L^3$ sites and standard unit vectors $e_1, e_2, e_3$. Fix a spin $S \in \{\frac12, 1, \frac32, 2, \dots\}$, and let $\mathcal{H} = \bigotimes_{x \in \Lambda_L} \mathbb{C}^{2S+1}$ carry the spin-$S$ operators $\mathbf{S}_x = (S_x^1, S_x^2, S_x^3)$, which are self-adjoint and satisfy $[S_x^a, S_y^b] = i\delta_{xy}\sum_{c=1}^3 \varepsilon_{abc} S_x^c$ and $\sum_{a=1}^3 (S_x^a)^2 = S(S+1)I$ (with $J = \hbar = k_B = 1$ and lattice spacing $1$). Throughout, inner products $\langle \cdot, \cdot \rangle$ are conjugate-linear in the first argument and linear in the second, and $\|\cdot\|$ on operators denotes the operator norm (so $\|S_x^a\| = S$).

For $\theta, h \in \mathbb{R}$, define
$$
H_L(\theta, h) = \sum_{x \in \Lambda_L} \Bigl[\cos\theta\,(S_x^1 S_{x+e_1}^1 + S_x^2 S_{x+e_1}^2) + \sin\theta\,(S_x^1 S_{x+e_1}^2 - S_x^2 S_{x+e_1}^1) + S_x^3 S_{x+e_1}^3\Bigr] + \sum_{x \in \Lambda_L}\sum_{j=2,3} \mathbf{S}_x \cdot \mathbf{S}_{x+e_j} - h \sum_{x \in \Lambda_L} S_x^3.
$$
Because $L \ge 4$, $\Lambda_L$ is a simple graph with $3N$ undirected nearest-neighbour bonds, canonically oriented as $\mathcal{E} = \{(x, x+e_j) : x \in \Lambda_L,\, j \in \{1,2,3\}\}$. Write $H_\theta = H_L(\theta, 0)$, $H_0 = H_L(0, 0)$, $E_L(\theta, h) = \min\operatorname{spec} H_L(\theta, h)$, and $E_\theta = E_L(\theta, 0)$. Following [1], we take as given the existence of the thermodynamic limits (along even $L \to \infty$)
$$
e_0(S, h) = \lim_{L \to \infty,\; L\text{ even}} \frac{E_L(0, h)}{L^3}, \qquad
f(S, \beta) = -\lim_{L \to \infty,\; L\text{ even}} \frac{1}{\beta L^3} \ln \operatorname{Tr} e^{-\beta H_L(0, 0)} \quad (\beta > 0).
$$
As proved in Lemma 5 below (the Lieb–Mattis singlet property), $E_0$ is a simple eigenvalue of $H_0$, so $\theta \mapsto E_\theta$ is real-analytic and even in a neighbourhood of $\theta = 0$ at each fixed even $L \ge 4$. Define the finite-volume spin stiffness (with the second derivative taken at **fixed** $L$) and the finite-field susceptibility quotient (with $L \to \infty$ taken at **fixed** $h > 0$) by
$$
\rho_L(S) = \frac{3}{2N}\left.\frac{\partial^2 E_L(\theta, 0)}{\partial \theta^2}\right|_{\theta = 0} = \frac{3 E_0''}{2N}, \qquad
X_S(h) = \frac{2\bigl(e_0(S, 0) - e_0(S, h)\bigr)}{h^2} \quad (h > 0).
$$
For $k = (k_1, k_2, k_3) \in [-\pi, \pi]^3$, put $\gamma(k) = \frac13 \sum_{j=1}^3 \cos k_j$ and define
$$
J_+ = \int_{\{k \in [-\pi,\pi]^3 : 0 < \gamma(k) < 1\}} \gamma(k)\sqrt{\frac{1 + \gamma(k)}{1 - \gamma(k)}}\,\frac{dk}{(2\pi)^3},
\qquad
R_S = S\Bigl(S - \frac{7}{15}\Bigr).
$$
(Note that $\gamma(k) = 1$ on $[-\pi,\pi]^3$ only at $k = 0$, and Lemma 4 shows $J_+ < \frac{19}{50} < \infty$.) All limits, $\liminf$, and $\limsup$ as $L \to \infty$ below are taken along even integers $L \ge 4$.

**Theorem 1.** *For every $S \in \{\frac12, 1, \frac32, 2, \dots\}$, let $|e_0| = -e_0(S, 0)$ and $\widetilde R_S = \frac{|e_0|}{3} - J_+\sqrt{\frac{|e_0|}{2}}$. Then $3S^2 \le |e_0| \le 3S^2 + \frac{S}{2}$, $\widetilde R_S > R_S > 0$, and*
$$
0 < S\Bigl(S - \frac{7}{15}\Bigr) < \widetilde R_S \le \liminf_{L \to \infty} \rho_L(S) \le \limsup_{L \to \infty} \rho_L(S) \le \frac{|e_0|}{3} \le S^2 + \frac{S}{6}, \tag{1}
$$
$$
0 < \frac{S - 7/15}{12(S+1)} < \frac{\widetilde R_S}{12 S(S+1)} \le \liminf_{h \downarrow 0} X_S(h) \le \limsup_{h \downarrow 0} X_S(h) \le \frac{1}{12}. \tag{2}
$$
*In fact, $X_S(h) \le \frac{1}{12}$ for all $h > 0$, and $X_S(h) \ge \frac{\widetilde R_S}{12 S(S+1)}$ for all $0 < h \le \frac{12 S(S+1)}{\sqrt{\widetilde R_S}}$.*

For instance, at $S = \frac12$ the explicit lower bounds are $\frac{1}{60}$ and $\frac{1}{540}$; at $S = 1$ they are $\frac{8}{15}$ and $\frac{1}{45}$. As $S \to \infty$, both the lower and upper limits of $\rho_L(S)$ are $S^2 + O(S)$ and those of $X_S(h)$ are $\frac{1}{12} + O(1/S)$, matching the classical values $S^2$ and $\frac{1}{12}$ to leading order.

**Theorem 2.** *For every $S \in \{\frac12, 1, \frac32, 2, \dots\}$ and every $\beta > 0$ satisfying $\beta S \ge 1$,*
$$
f(S, \beta) - e_0(S, 0) \le -\frac{10^{-36}}{\beta^4 S^3}. \tag{3}
$$

The constant $10^{-36}$ is not optimized; it is chosen so that every intermediate numerical step is explicit and elementary.

**Scope.** Theorems 1 and 2 are **partial results** toward Milestones 1, 2, 3, and 5(a) of PC-90738 (note that the Task asks about $S \ge 1$, while $S = \frac12$ is part of Milestone 5(a)). They do **not** establish any complete milestone or resolve the Task (neither (Yes) nor (No)):
- We do not prove that the limits $\rho_s(S) = \lim_{L\to\infty} \rho_L(S)$ or $\chi_\perp(S) = \lim_{h\downarrow 0} X_S(h)$ exist.
- We do not prove a matching lower bound $f(S, \beta) - e_0(S, 0) \ge -A_2 \beta^{-4}$.
- We do not prove the asymptotic coefficient $-\pi^2/(45 c(S)^3)$ (or $-\pi^2/(45(2\sqrt{3})^3)$ as $S \to \infty$).
- The upper bound $\limsup_{L\to\infty} \rho_L(S) \le |e_0|/3$ is the elementary bound already recorded in [1]; only its refinement $|e_0|/3 \le S^2 + S/6$ (from the star bound on $E_0$) is added here.

**How the computation enters.** Aside from the existence of $e_0(S, h)$ and $f(S, \beta)$ given in [1], the proof is completely self-contained. The companion script `verify.py` (Part A) verifies in exact integer and rational arithmetic (Python standard library only, no floating point) the 100-term rational sum giving $J_+ < \frac{19}{50}$ in Lemma 4, the polynomial identities supporting it, and every explicit rational inequality in Theorem 1 and Theorem 2. Part B of `verify.py` performs supplementary exact checks in $\mathbb{Q}$ and $\mathbb{Q}[i]$ of the algebraic identities on small finite systems; those are consistency checks only and are not premises of the proof.

**Outline of the argument.** Lemma 3 extends quantum Gaussian domination via reflection positivity to simultaneous orthogonal link rotations $R_{xy} \in O(3)$ and real link shifts $v_{xy} \in \mathbb{R}^3$. At fixed $L$, the Marshall ground-state transform expresses $E_0''$ as a Dirichlet energy and produces a phase-only trial vector $\psi(\theta)$ with $\langle \psi(\theta), (H_\theta - E_0)\psi(\theta)\rangle \le \frac12 \theta^2 E_0''$ for *all* real $\theta$ (Lemma 5), preserving the expectation of the longitudinal Hamiltonian $H_z$ (so the Néel vector cannot flop onto the 3-axis). Setting $\theta = N^{-3/4}$ gives energy excess $\delta = O_S(N^{-1/2}) \to 0$, $\theta L \to 0$, and $N\theta \to \infty$. Smoothing $\psi(\theta)$ to $\phi = e^{-H}\psi(\theta)/\|e^{-H}\psi(\theta)\|$ and combining a state-dependent infrared inequality with a $\gamma$-symmetric double-commutator identity and the transverse-energy sum rule shows that the two macroscopic transverse staggered modes retain total second moment at least $\frac23 \widetilde R_S N - o(N)$ for all $S \ge \frac12$ (Lemma 6). Two-component Gaussian localization (Section 4) turns the twisted zero-mode Gaussian domination bound into a second-moment lower bound on $\delta$, proving (1) without interchanging the $\theta \to 0$ and $L \to \infty$ limits. Section 5 proves (2) by applying Lemma 3 to the checkerboard mode for the upper bound, and by canting a polynomial-polarized state $n_1^p(1 + n_1/\sqrt{r_L})\Omega$ for the lower bound. Section 6 proves (3) by applying independent random binary rotations of amplitude $t = (\sqrt{S}\ell)^{-1}$ on disjoint cubes of side $\ell \asymp \beta S$ and lower-bounding the von Neumann entropy of the resulting pure-state mixture by the mutual information of commuting local quadratic observables, using a self-contained proof of the projective Holevo bound (Lemma 8).

---

## 2. Twisted Gaussian domination and lattice sums

Since $L$ is even, the sublattice sign $\epsilon_x = (-1)^{x_1+x_2+x_3} \in \{-1, +1\}$ is well-defined on $\Lambda_L$ and satisfies $\epsilon_x \epsilon_y = -1$ for every nearest-neighbour pair $\{x, y\}$. Set $M_x^a = \epsilon_x S_x^a$ and $M_x = (M_x^1, M_x^2, M_x^3)^{\mathsf T}$, so $\mathbf{S}_x \cdot \mathbf{S}_y = -M_x \cdot M_y$ on every bond.

Given an assignment of a real orthogonal matrix $R_e \in O(3)$ to each oriented bond $e = (x, y) \in \mathcal{E}$, define the self-adjoint operator
$$
H_R = -\sum_{(x,y) \in \mathcal{E}} M_x \cdot R_{xy} M_y,
$$
and the real linear operator $D_R : (\mathbb{R}^3)^{\Lambda_L} \to (\mathbb{R}^3)^{\mathcal{E}}$ by $(D_R w)_{xy} = w_x - R_{xy} w_y$. Equip both spaces with their standard Euclidean inner products, so $\|v\|^2 = \sum_{e \in \mathcal{E}} |v_e|^2$, the adjoint $D_R^*$ is given by
$$
(D_R^* v)_x = \sum_{j=1}^3 \bigl(v_{x, x+e_j} - R_{x-e_j, x}^{\mathsf T} v_{x-e_j, x}\bigr),
$$
and $K_R = D_R^* D_R$ is real symmetric and positive semidefinite. Write $K_R^+$ for the Moore–Penrose pseudoinverse of $K_R$ (the inverse of $K_R|_{\operatorname{ran} K_R}$ on $\operatorname{ran} K_R$, and $0$ on $\ker K_R = (\operatorname{ran} K_R)^\perp$). Note that $H_I = H_0$, and $H_\theta = H_R$ when $R_{x, x+e_j} = I_3$ for $j = 2, 3$ and
$$
R_{x, x+e_1} = R_\theta := \begin{pmatrix} \cos\theta & \sin\theta & 0 \\ -\sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{pmatrix} \in SO(3),
$$
because $-M_x \cdot R_\theta M_{x+e_1} = \cos\theta\,(S_x^1 S_{x+e_1}^1 + S_x^2 S_{x+e_1}^2) + \sin\theta\,(S_x^1 S_{x+e_1}^2 - S_x^2 S_{x+e_1}^1) + S_x^3 S_{x+e_1}^3$.

**Lemma 3 (Twisted and shifted Gaussian domination).** *For every even $L \ge 4$, every $S \in \{\frac12, 1, \frac32, \dots\}$, every $R = (R_e)_{e \in \mathcal{E}} \in O(3)^{\mathcal{E}}$, and every $v = (v_e)_{e \in \mathcal{E}} \in (\mathbb{R}^3)^{\mathcal{E}}$, we have the operator inequality on $\mathcal{H}$:*
$$
H_R - E_0 I \;\ge\; \sum_{(x,y) \in \mathcal{E}} v_{xy} \cdot (M_x - R_{xy} M_y) - \frac12 \|v\|^2 I. \tag{4}
$$
*In particular, $H_R \ge E_0 I$. Moreover, for every $g \in \operatorname{ran} K_R$,*
$$
H_R - E_0 I \;\ge\; \sum_{x \in \Lambda_L} g_x \cdot M_x - \frac12 \langle g, K_R^+ g \rangle I. \tag{5}
$$

*Proof.* For an oriented bond $(x, y)$ with $x \ne y$ and a label $(R, v) \in O(3) \times \mathbb{R}^3$, define the self-adjoint bond operator
$$
W_{xy}(R, v) = M_x \cdot R M_y + v \cdot (M_x - R M_y) - \frac12 |v|^2 I.
$$
Define the reversal map $\iota(R, v) = (R^{\mathsf T}, -R^{\mathsf T} v)$ on $O(3) \times \mathbb{R}^3$. Because $R R^{\mathsf T} = R^{\mathsf T} R = I_3$, $\iota$ is an involution ($\iota(\iota(R, v)) = (R, v)$) fixing $(I_3, 0)$, and since $M_x^a$ commutes with $M_y^b$ for $x \ne y$,
$$
W_{yx}(R^{\mathsf T}, -R^{\mathsf T} v) = M_y \cdot R^{\mathsf T} M_x - (R^{\mathsf T} v) \cdot (M_y - R^{\mathsf T} M_x) - \frac12 |R^{\mathsf T} v|^2 I = W_{xy}(R, v).
$$
For any assignment $(R, v) \in (O(3) \times \mathbb{R}^3)^{\mathcal{E}}$ and any fixed $\beta > 0$, put $W(R, v) = \sum_{e \in \mathcal{E}} W_e(R_e, v_e)$ and $Z(R, v) = \operatorname{Tr} e^{\beta W(R, v)} > 0$.

Fix a coordinate direction $j \in \{1, 2, 3\}$ and an integer $a \in \{0, \dots, L-1\}$. Partition $\Lambda_L = \Lambda_+ \sqcup \Lambda_-$ by setting
$$
\Lambda_+ = \{x \in \Lambda_L : (x_j - a - 1) \bmod L \in \{0, 1, \dots, L/2 - 1\}\}, \qquad \Lambda_- = \Lambda_L \setminus \Lambda_+,
$$
and define the involution $\vartheta : \Lambda_L \to \Lambda_L$ by $\vartheta(x)_j \equiv 2a + 1 - x_j \pmod L$ and $\vartheta(x)_i = x_i$ for $i \ne j$. If $x_j \equiv a + 1 + r \pmod L$ with $0 \le r \le L/2 - 1$, then $\vartheta(x)_j \equiv a + 1 + (L - 1 - r) \pmod L$ with $L/2 \le L - 1 - r \le L - 1$, so $\vartheta$ maps $\Lambda_+$ bijectively onto $\Lambda_-$. Since $L$ is even, $\vartheta(x)_j - x_j \equiv 2a + 1 - 2x_j \equiv 1 \pmod 2$, so $\epsilon_{\vartheta(x)} = -\epsilon_x$. The bonds joining $\Lambda_+$ to $\Lambda_-$ are precisely the $2L^2$ bonds $\{x, \vartheta(x)\}$ with $x \in \partial\Lambda_+ := \{x \in \Lambda_+ : x_j \equiv a + 1 \text{ or } a + L/2 \pmod L\}$. Because $L \ge 4$, $L/2 - 1 \ge 1$, so these two residues are distinct and the crossing bonds are pairwise vertex-disjoint. Note that the bond $\{x, x+e_j\}$ with $x_j \equiv a \pmod L$ is one of the crossing bonds.

Write $\mathcal{H} = \mathcal{H}_+ \otimes \mathcal{H}_-$ with $\mathcal{H}_\pm = \bigotimes_{x \in \Lambda_\pm} \mathbb{C}^{2S+1}$. Let $W_+$ (resp. $W_-$) be the sum of $W_e(R_e, v_e)$ over all $e \in \mathcal{E}$ with both endpoints in $\Lambda_+$ (resp. $\Lambda_-$), acting on $\mathcal{H}_+$ (resp. $\mathcal{H}_-$). For each $x \in \partial\Lambda_+$, orient the crossing bond from $x \in \Lambda_+$ to $y = \vartheta(x) \in \Lambda_-$, and let $(\widetilde R_x, \widetilde v_x)$ be its label in that orientation (equal to $(R_{xy}, v_{xy})$ if $(x, y) \in \mathcal{E}$, and $\iota(R_{yx}, v_{yx})$ if $(y, x) \in \mathcal{E}$). Then $W(R, v) = W_+ \otimes I_- + I_+ \otimes W_- + \sum_{x \in \partial\Lambda_+} W_{x, \vartheta(x)}(\widetilde R_x, \widetilde v_x)$.

For $\delta > 0$ and $(R', v') \in O(3) \times \mathbb{R}^3$, let
$$
G_{v'} = \begin{pmatrix} 0 & -(v')^{\mathsf T} \\ v' & 0 \end{pmatrix} \in \mathbb{R}^{4 \times 4}, \qquad
O_{R', v'}(\delta) = \exp(\sqrt{\delta}\, G_{v'}) \begin{pmatrix} 1 & 0 \\ 0 & R' \end{pmatrix} \in O(4),
$$
where orthogonality holds because $G_{v'}^{\mathsf T} = -G_{v'}$ and $R' \in O(3)$. Since $G_{v'}$ is block off-diagonal, even powers of $G_{v'}$ are block diagonal and odd powers are block off-diagonal; in particular, $G_{v'}^2 = \operatorname{diag}(-|v'|^2, -v'(v')^{\mathsf T})$, so as $\delta \downarrow 0$,
$$
\exp(\sqrt{\delta}\, G_{v'}) = \begin{pmatrix} 1 - \frac12 \delta |v'|^2 + O(\delta^2) & -\sqrt{\delta}\,(v')^{\mathsf T} + O(\delta^{3/2}) \\ \sqrt{\delta}\, v' + O(\delta^{3/2}) & I_3 + O(\delta) \end{pmatrix}.
$$
For each site $z \in \Lambda_L$, set $A_{z, 0} = I$ and $A_{z, c} = \sqrt{\delta}\, M_z^c$ for $c \in \{1, 2, 3\}$. For each $x \in \partial\Lambda_+$ and $y = \vartheta(x)$, put
$$
F_x(\delta) = \sum_{\alpha, \gamma = 0}^3 \bigl(O_{\widetilde R_x, \widetilde v_x}(\delta)\bigr)_{\alpha\gamma}\, A_{x, \alpha} A_{y, \gamma}.
$$
Multiplying out the four blocks gives $F_x(\delta) = I + \delta W_{xy}(\widetilde R_x, \widetilde v_x) + O(\delta^2)$ in operator norm (the $O(\delta^{3/2})$ off-diagonal remainders multiply a factor of $\sqrt{\delta}$ from $A_{x, c}$ or $A_{y, c}$, and the $O(\delta)$ lower-right remainder multiplies two factors of $\sqrt{\delta}$). Since the crossing bonds are pairwise vertex-disjoint, the operators $F_x(\delta)$ ($x \in \partial\Lambda_+$) pairwise commute.

For each integer $m \ge 1$, put $\delta = \beta / m$ and $T_m = (e^{\delta W_+} \otimes e^{\delta W_-}) \prod_{x \in \partial\Lambda_+} F_x(\delta)$. Because $L, S, \beta, R, v$ are fixed and $\mathcal{H}$ is finite-dimensional, $T_m = I + \frac{\beta}{m} W(R, v) + O(m^{-2})$ and $S_m := e^{(\beta/m) W(R, v)} = I + \frac{\beta}{m} W(R, v) + O(m^{-2})$. Hence there exist constants $C_1, C_2 \ge 0$ (independent of $m$) such that $\|T_m\|, \|S_m\| \le e^{C_1/m}$ and $\|T_m - S_m\| \le C_2 m^{-2}$ for all $m \ge 1$. Telescoping gives
$$
\|T_m^m - e^{\beta W(R, v)}\| = \left\|\sum_{r=0}^{m-1} T_m^r (T_m - S_m) S_m^{m-1-r}\right\| \le m e^{C_1} C_2 m^{-2} \xrightarrow{m \to \infty} 0,
$$
so $\operatorname{Tr}(T_m^m) \to Z(R, v)$.

Expanding every factor $F_x(\delta)$ in $T_m^m$ over multi-indices $\boldsymbol{\alpha} = (\alpha_{t, x})$ and $\boldsymbol{\gamma} = (\gamma_{t, x})$ in $\mathcal{I}_m := \{0, 1, 2, 3\}^{\{1, \dots, m\} \times \partial\Lambda_+}$ and factoring the trace over $\mathcal{H}_+ \otimes \mathcal{H}_-$ (keeping the ordered product $t = 1, \dots, m$ from left to right; for fixed $t$, the operators $A_{x, \alpha_{t,x}}$ act on distinct sites and commute), we obtain
$$
\operatorname{Tr}(T_m^m) = \sum_{\boldsymbol{\alpha}, \boldsymbol{\gamma} \in \mathcal{I}_m} c_+(\boldsymbol{\alpha})\, \mathcal{O}_{\boldsymbol{\alpha}, \boldsymbol{\gamma}}\, c_-(\boldsymbol{\gamma}),
$$
where $\mathcal{O} = \bigotimes_{t=1}^m \bigotimes_{x \in \partial\Lambda_+} O_{\widetilde R_x, \widetilde v_x}(\delta)$ and
$$
c_+(\boldsymbol{\alpha}) = \operatorname{Tr}_{\mathcal{H}_+}\!\left(\prod_{t=1}^m \Bigl[e^{\delta W_+} \prod_{x \in \partial\Lambda_+} A_{x, \alpha_{t, x}}\Bigr]\right), \qquad
c_-(\boldsymbol{\gamma}) = \operatorname{Tr}_{\mathcal{H}_-}\!\left(\prod_{t=1}^m \Bigl[e^{\delta W_-} \prod_{x \in \partial\Lambda_+} A_{\vartheta(x), \gamma_{t, x}}\Bigr]\right).
$$
Being a tensor product of real orthogonal matrices, $\mathcal{O}$ is unitary on $\mathbb{C}^{\mathcal{I}_m}$. By Cauchy–Schwarz,
$$
|\operatorname{Tr}(T_m^m)| = |\langle \overline{c_+}, \mathcal{O} c_- \rangle| \le \|\overline{c_+}\|_2 \|\mathcal{O} c_-\|_2 = \|c_+\|_2 \|c_-\|_2.
$$

To identify $\|c_+\|_2^2$, work in the standard $S^3$ orthonormal eigenbasis $\{|\mu\rangle : \mu = -S, -S+1, \dots, S\}$ of $\mathbb{C}^{2S+1}$ in which $(S^1 \pm i S^2)|\mu\rangle = \sqrt{S(S+1) - \mu(\mu \pm 1)}\,|\mu \pm 1\rangle$, so $S^1, S^3$ have real entries and $S^2$ has purely imaginary entries. Let $K$ be entrywise complex conjugation in this basis and set $\Theta_0 = e^{-i\pi S^2} K$. Then $\Theta_0$ is an antiunitary bijection on $\mathbb{C}^{2S+1}$ satisfying $\Theta_0 S^c \Theta_0^{-1} = -S^c$ for $c = 1, 2, 3$ (since $K$ negates only $S^2$, and $e^{-i\pi S^2}$ negates $S^1$ and $S^3$ while fixing $S^2$; we do not require $\Theta_0^2 = I$). Define an antiunitary bijection $\Theta : \mathcal{H}_+ \to \mathcal{H}_-$ by sending each product basis vector $\bigotimes_{x \in \Lambda_+} |\mu_x\rangle$ to $\bigotimes_{y \in \Lambda_-} \Theta_0 |\mu_{\vartheta(y)}\rangle$ and extending antilinearly (the images form an orthonormal basis of $\mathcal{H}_-$). For any linear operator $X$ on $\mathcal{H}_+$, $\Theta X \Theta^{-1}$ is linear on $\mathcal{H}_-$, conjugation preserves operator products in the same order and conjugates scalars, and for any orthonormal basis $\{f_r\}$ of $\mathcal{H}_+$,
$$
\operatorname{Tr}_{\mathcal{H}_-}(\Theta X \Theta^{-1}) = \sum_r \langle \Theta f_r, \Theta(X f_r)\rangle = \sum_r \overline{\langle f_r, X f_r\rangle} = \overline{\operatorname{Tr}_{\mathcal{H}_+}(X)}.
$$
For every $x \in \Lambda_+$ and $c \in \{1, 2, 3\}$, since $\epsilon_{\vartheta(x)} = -\epsilon_x$,
$$
\Theta M_x^c \Theta^{-1} = \epsilon_x (-S_{\vartheta(x)}^c) = \epsilon_{\vartheta(x)} S_{\vartheta(x)}^c = M_{\vartheta(x)}^c.
$$
Because $\delta > 0$ and all entries of $R_e, v_e$ are real, $\Theta A_{x, \alpha} \Theta^{-1} = A_{\vartheta(x), \alpha}$ for $\alpha \in \{0, 1, 2, 3\}$, and $\Theta e^{\delta W_+} \Theta^{-1} = e^{\delta \Theta W_+ \Theta^{-1}}$, where $\Theta W_+ \Theta^{-1}$ is the sum over internal bonds $(x, y)$ of $\Lambda_+$ of $W_{\vartheta(x), \vartheta(y)}(R_{xy}, v_{xy})$. Let $(R^{(+)}, v^{(+)})$ be the assignment on $\mathcal{E}$ that agrees with $(R, v)$ on bonds internal to $\Lambda_+$, equals $(I_3, 0)$ on all crossing bonds, and on each internal bond $e' = (u, w) \in \mathcal{E}$ of $\Lambda_-$ equals $(R_{\vartheta(u), \vartheta(w)}, v_{\vartheta(u), \vartheta(w)})$ if $e'$ is parallel to $e_i$ ($i \ne j$) and $\iota(R_{\vartheta(w), \vartheta(u)}, v_{\vartheta(w), \vartheta(u)})$ if $e'$ is parallel to $e_j$ (since $\vartheta$ reverses the $+e_j$ orientation). Because $O_{I_3, 0}(\delta) = I_4$, we have
$$
\|c_+\|_2^2 = \sum_{\boldsymbol{\alpha} \in \mathcal{I}_m} c_+(\boldsymbol{\alpha})\, \overline{c_+(\boldsymbol{\alpha})} = \operatorname{Tr}\bigl((T_m^{(+)})^m\bigr) \xrightarrow{m \to \infty} Z(R^{(+)}, v^{(+)}),
$$
where $T_m^{(+)}$ is the Trotter operator for $(R^{(+)}, v^{(+)})$. Applying the same argument with $\Theta^{-1} : \mathcal{H}_- \to \mathcal{H}_+$ yields $\|c_-\|_2^2 \to Z(R^{(-)}, v^{(-)})$ for the analogously reflected assignment $(R^{(-)}, v^{(-)})$. Letting $m \to \infty$ gives the reflection inequality
$$
Z(R, v) \le \sqrt{Z(R^{(+)}, v^{(+)})\, Z(R^{(-)}, v^{(-)})}.
$$

Now start from a given assignment $(R^0, v^0)$ and let $\mathcal{S} = \{(I_3, 0)\} \cup \{(R_e^0, v_e^0), \iota(R_e^0, v_e^0) : e \in \mathcal{E}\}$. Then $\mathcal{S}$ is finite, contains $(I_3, 0)$, and is closed under $\iota$, so $\mathcal{S}^{\mathcal{E}}$ is finite and closed under forming $(R^{(\pm)}, v^{(\pm)})$. Let $Z_* = \max_{\mathcal{S}^{\mathcal{E}}} Z > 0$, and among all maximizers in $\mathcal{S}^{\mathcal{E}}$ choose $(R, v)$ minimizing the number $q$ of bonds $e \in \mathcal{E}$ with $(R_e, v_e) \ne (I_3, 0)$. If $q \ge 1$, pick a bond $e_* = (x, x+e_j)$ with $(R_{e_*}, v_{e_*}) \ne (I_3, 0)$ and apply the reflection above with direction $j$ and $a = x_j \bmod L$, so that $e_*$ is a crossing bond. Let $q_+, q_-, q_C$ be the numbers of nontrivial bonds of $(R, v)$ internal to $\Lambda_+$, internal to $\Lambda_-$, and crossing, respectively; then $q = q_+ + q_- + q_C$ and $q_C \ge 1$. Since $Z_* = Z(R, v) \le \sqrt{Z(R^{(+)}, v^{(+)}) Z(R^{(-)}, v^{(-)})} \le Z_*$ and $Z_* > 0$, both $(R^{(+)}, v^{(+)})$ and $(R^{(-)}, v^{(-)})$ attain $Z_*$. Because $\iota$ is a bijection fixing $(I_3, 0)$, their numbers of nontrivial bonds are $2q_+$ and $2q_-$, whose average is $q_+ + q_- = q - q_C < q$; hence $\min(2q_+, 2q_-) < q$, contradicting minimality. Therefore $q = 0$, and so $Z(R^0, v^0) \le Z_* = Z(I_3, 0)$ for every $\beta > 0$.

For any self-adjoint operator $Y$ on $\mathcal{H}$ with largest eigenvalue $\lambda_{\max}(Y)$, we have $e^{\beta \lambda_{\max}(Y)} \le \operatorname{Tr} e^{\beta Y} \le (\dim \mathcal{H}) e^{\beta \lambda_{\max}(Y)}$, so $\beta^{-1} \ln \operatorname{Tr} e^{\beta Y} \to \lambda_{\max}(Y)$ as $\beta \to \infty$. Applying this to $Z(R^0, v^0) \le Z(I_3, 0)$ yields $\lambda_{\max}(W(R^0, v^0)) \le \lambda_{\max}(-H_0) = -E_0$, i.e. $W(R^0, v^0) \le -E_0 I$, which rearranges to (4). Setting $v = 0$ gives $H_R \ge E_0 I$. Finally, for $g \in \operatorname{ran} K_R$, set $v = D_R K_R^+ g$: then $D_R^* v = K_R K_R^+ g = g$, so $\sum_{(x,y) \in \mathcal{E}} v_{xy} \cdot (M_x - R_{xy} M_y) = \sum_x (D_R^* v)_x \cdot M_x = \sum_x g_x \cdot M_x$, and $\|v\|^2 = \langle K_R^+ g, K_R K_R^+ g \rangle = \langle g, K_R^+ g \rangle$ (as $K_R^+$ is symmetric), giving (5). $\square$

Next we record the elementary lattice-Fourier bounds used in Sections 3 and 6. Represent the dual torus as
$$
\Lambda_L^* = \Bigl\{\frac{2\pi}{L} m : m \in \{-L/2 + 1, \dots, L/2\}^3\Bigr\} \subset (-\pi, \pi]^3,
$$
and put $\lambda(k) = 2\sum_{j=1}^3 (1 - \cos k_j) = 6(1 - \gamma(k))$.

**Lemma 4 (Fourier shell bounds and upper bound on $J_+$).** *We have $3 < \pi < \frac{22}{7}$, and $\lambda(k) \ge \frac{4|k|^2}{\pi^2}$ for all $k \in [-\pi, \pi]^3$ (where $|k|$ is the Euclidean norm). For every even $L \ge 4$ and every $r > 0$,*
$$
\frac{1}{N} \sum_{k \in \Lambda_L^* :\, 0 < |k| \le r} \frac{1}{\lambda(k)} \le \frac{13 r}{16\pi}, \qquad
\frac{1}{N} \sum_{k \in \Lambda_L^* :\, 0 < |k| \le r} \frac{1}{\sqrt{\lambda(k)}} \le \frac{13 r^2}{8\pi^2}. \tag{6}
$$
*Moreover, $J_+ < \frac{19}{50}$.*

*Proof.* First, the polynomial identity $x^4(1-x)^4 = (1+x^2)(x^6 - 4x^5 + 5x^4 - 4x^2 + 4) - 4$ gives
$$
\frac{22}{7} - \pi = \int_0^1 \frac{x^4(1-x)^4}{1+x^2}\,dx.
$$
Since $0 < x(1-x) \le \frac14$ and $1 + x^2 \ge 1$ on $(0, 1)$, the integral lies strictly between $0$ and $4^{-4} = \frac{1}{256} < \frac{1}{7}$, so $3 < \pi < \frac{22}{7}$.

For $|t| \le \pi$, concavity of $\sin$ on $[0, \pi/2]$ gives $|\sin(t/2)| \ge |t|/\pi$, hence $2(1 - \cos t) = 4\sin^2(t/2) \ge 4t^2/\pi^2$. Summing over $j = 1, 2, 3$ gives $\lambda(k) \ge 4|k|^2/\pi^2$.

For $k = \frac{2\pi}{L} m \in \Lambda_L^*$ with $0 < |k| \le r$, put $j = \|m\|_\infty \in \{1, \dots, L/2\}$. Then $r \ge |k| \ge \frac{2\pi j}{L}$, so $1 \le j \le j_{\max} := \lfloor rL/(2\pi) \rfloor$, and $\lambda(k) \ge \frac{4}{\pi^2}\bigl(\frac{2\pi j}{L}\bigr)^2 = \frac{16 j^2}{L^2}$. The number of $m \in \mathbb{Z}^3$ with $\|m\|_\infty = j$ is $(2j+1)^3 - (2j-1)^3 = 24 j^2 + 2 \le 26 j^2$. Hence
$$
\frac{1}{N}\sum_{0 < |k| \le r} \frac{1}{\lambda(k)} \le \frac{1}{L^3} \sum_{j=1}^{j_{\max}} 26 j^2 \cdot \frac{L^2}{16 j^2} = \frac{13 j_{\max}}{8L} \le \frac{13 r}{16\pi},
$$
and, using $j_{\max}(j_{\max} + 1) \le 2 j_{\max}^2$ (valid for every integer $j_{\max} \ge 0$),
$$
\frac{1}{N}\sum_{0 < |k| \le r} \frac{1}{\sqrt{\lambda(k)}} \le \frac{1}{L^3} \sum_{j=1}^{j_{\max}} 26 j^2 \cdot \frac{L}{4j} = \frac{13 j_{\max}(j_{\max}+1)}{4 L^2} \le \frac{13 j_{\max}^2}{2 L^2} \le \frac{13 r^2}{8\pi^2}.
$$
This proves (6).

To bound $J_+$, write $d\mu(k) = dk/(2\pi)^3$ on the torus $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ (identified with $[-\pi, \pi]^3$). Note that in $\mathbb{T}^3$, $|\gamma(k)| = 1$ only at the two points $(0,0,0)$ and $(\pi,\pi,\pi)$, a set of measure zero. On $\{0 < \gamma < 1\}$, $\gamma\sqrt{(1+\gamma)/(1-\gamma)} = (|\gamma| + \gamma^2)/\sqrt{1 - \gamma^2}$. Since the measure-preserving shift $k \mapsto k + (\pi, \pi, \pi)$ sends $\gamma \mapsto -\gamma$ (exchanging $\{\gamma > 0\}$ and $\{\gamma < 0\}$) and the integrand vanishes on $\{\gamma = 0\}$,
$$
J_+ = \frac12 \int_{\mathbb{T}^3} \frac{|\gamma| + \gamma^2}{\sqrt{1 - \gamma^2}}\,d\mu.
$$
For $t \in [0, 1)$, $(1 - t)^{-1/2} = \sum_{n=0}^\infty c_n t^n$ with $c_n = (-1)^n \binom{-1/2}{n} = 4^{-n}\binom{2n}{n} > 0$. Setting $\mu_{2n} = \int_{\mathbb{T}^3} \gamma^{2n}\,d\mu$, monotone convergence gives
$$
J_+ = \frac12 \sum_{n=0}^\infty c_n \left(\int_{\mathbb{T}^3} |\gamma|^{2n+1}\,d\mu + \mu_{2n+2}\right).
$$
We compute $\mu_{2n}$ exactly. Expanding $\gamma^{2n} = 3^{-2n} \sum_{p+q+r=2n} \frac{(2n)!}{p!q!r!} \cos^p k_1 \cos^q k_2 \cos^r k_3$ and using that $\int_{-\pi}^\pi \cos^p t\,\frac{dt}{2\pi}$ vanishes for odd $p$ and equals $2^{-2a}\binom{2a}{a}$ for $p = 2a$ (from $\cos t = (e^{it} + e^{-it})/2$), we obtain
$$
\mu_{2n} = \frac{(2n)!}{6^{2n}} \sum_{\substack{a,b,c \ge 0 \\ a+b+c = n}} \frac{1}{(a!\,b!\,c!)^2}
= \frac{1}{6^{2n}} \binom{2n}{n} \sum_{a=0}^n \binom{n}{a}^2 \sum_{b=0}^{n-a} \binom{n-a}{b}^2
= \frac{1}{6^{2n}} \binom{2n}{n} \sum_{a=0}^n \binom{n}{a}^2 \binom{2(n-a)}{n-a},
$$
where the last step is Vandermonde's identity (comparing coefficients of $z^{n-a}$ in $(1+z)^{n-a}(1+z)^{n-a} = (1+z)^{2(n-a)}$).

For the tail, let $n \ge 1$ and represent $\mathbb{T}^3$ by $[-\pi, \pi]^3$. On $\{\gamma > 0\}$, $0 < \gamma = 1 - \lambda/6 \le e^{-\lambda/6}$, so $\gamma^{2n} \le e^{-n\lambda/3} \le e^{-4n|k|^2/(3\pi^2)}$. By the symmetry $\gamma \mapsto -\gamma$,
$$
\mu_{2n} = 2 \int_{\{\gamma > 0\}} \gamma^{2n}\,d\mu
\le 2 \left(\int_{-\infty}^{\infty} e^{-4n t^2/(3\pi^2)}\,\frac{dt}{2\pi}\right)^3
= 2 \left(\frac{\sqrt{3\pi}}{4\sqrt{n}}\right)^3 = \frac{(3\pi)^{3/2}}{32}\,n^{-3/2} < n^{-3/2},
$$
since $27\pi^3 < 27(22/7)^3 = 287496/343 < 351232/343 = 1024 = 32^2$. Also $c_n \le (3n+1)^{-1/2}$ for all $n \ge 0$ by induction: $c_0 = 1$, and $c_{n+1} = \frac{2n+1}{2n+2} c_n$ with $(3n+1)(2n+2)^2 - (3n+4)(2n+1)^2 = n \ge 0$. For $n \ge 1$, this implies $c_n < (3n)^{-1/2} < \frac{7}{12} n^{-1/2}$ (since $3 \cdot 7^2 = 147 > 144 = 12^2$). Because $|\gamma|^{2n+1} + \gamma^{2n+2} \le 2\gamma^{2n}$, the tail for $n \ge 100$ satisfies
$$
\frac12 \sum_{n=100}^\infty c_n \left(\int_{\mathbb{T}^3} |\gamma|^{2n+1}\,d\mu + \mu_{2n+2}\right)
\le \sum_{n=100}^\infty c_n \mu_{2n}
< \frac{7}{12} \sum_{n=100}^\infty \frac{1}{n^2}
< \frac{7}{12} \sum_{n=100}^\infty \frac{1}{n(n-1)} = \frac{7}{12 \cdot 99} = \frac{7}{1188}.
$$

For $0 \le n \le 99$, we use the two exact polynomial identities, valid for all $x \in [0, 1]$:
$$
\frac{5 + 54 x^2 - 27 x^4}{32} - x = \frac{(1-x)(3x-1)^2(3x+5)}{32} \ge 0, \qquad
\frac{2 + 11 x^2 - 4 x^4}{9} - x = \frac{(1-x)(2x-1)^2(x+2)}{9} \ge 0.
$$
Setting $x = |\gamma(k)| \in [0, 1]$, multiplying the second inequality by $\gamma(k)^{2n} \ge 0$ for $1 \le n \le 99$, and integrating gives $\int_{\mathbb{T}^3} |\gamma|^{2n+1}\,d\mu \le m_n$, where
$$
m_0 = \frac{5\mu_0 + 54\mu_2 - 27\mu_4}{32} = \frac{97}{256}, \qquad
m_n = \frac{2\mu_{2n} + 11\mu_{2n+2} - 4\mu_{2n+4}}{9} \quad (1 \le n \le 99).
$$
Thus $J_+ < S_{100} + \frac{7}{1188}$, where $S_{100} = \frac12 \sum_{n=0}^{99} c_n (m_n + \mu_{2n+2})$. Exact rational arithmetic in `verify.py` (Part A) verifies $S_{100} \in [0.3721789005, 0.3721789006]$, $\frac{7}{1188} \in [0.0058922558, 0.0058922559]$, and $S_{100} + \frac{7}{1188} \in [0.3780711563, 0.3780711564]$, so $S_{100} + \frac{7}{1188} < \frac{19}{50}$ (see `check_output.txt`). $\square$

---

## 3. Ground state, phase-only trial states, and transverse order

Write $S_{\mathrm{tot}}^a = \sum_{x \in \Lambda_L} S_x^a$ ($a = 1, 2, 3$), $\mathbf{S}_{\mathrm{tot}}^2 = \sum_{a=1}^3 (S_{\mathrm{tot}}^a)^2$, and $\mathcal{H}_0 = \ker S_{\mathrm{tot}}^3$. Also split $H_0 = H_{0,\perp} + H_z$ with
$$
H_{0,\perp} = \sum_{(x,y) \in \mathcal{E}} (S_x^1 S_y^1 + S_x^2 S_y^2), \qquad
H_z = \sum_{(x,y) \in \mathcal{E}} S_x^3 S_y^3.
$$
Work in the standard $S^3$ product orthonormal basis $\{|m\rangle : m = (m_x)_{x \in \Lambda_L} \in \{-S, -S+1, \dots, S\}^{\Lambda_L}\}$ of $\mathcal{H}$ (with the same raising/lowering phase convention as in Lemma 3). Since $L$ is even, $N = L^3$ is even, so $NS \in \mathbb{Z}$ and every $m$ satisfies $\sum_x m_x \in \mathbb{Z}$; in particular $\mathcal{H}_0 \ne \{0\}$.

**Lemma 5 (Unique singlet, energy bounds, and phase-only trial state).** *For every even $L \ge 4$ and every $S \in \{\frac12, 1, \frac32, \dots\}$:*
1. *$E_0$ is a simple eigenvalue of $H_0$ on $\mathcal{H}$, and its normalized eigenvector $\Omega$ is a singlet ($S_{\mathrm{tot}}^a \Omega = 0$ for $a = 1, 2, 3$). In particular, $\theta \mapsto E_\theta$ is real-analytic and even near $\theta = 0$.*
2. *We have*
   $$
   -3S^2 - \frac{S}{2} \le \frac{E_0}{N} \le -3S^2, \qquad \frac{E_0''}{N} \le -\frac{2 E_0}{9N}, \qquad \rho_L(S) \le -\frac{E_0}{3N} \le S^2 + \frac{S}{6}. \tag{7}
   $$
3. *For every $\theta \in \mathbb{R}$, there exists a normalized vector $\psi(\theta) \in \mathcal{H}_0$ such that $\langle \psi(\theta), D \psi(\theta) \rangle = \langle \Omega, D \Omega \rangle$ for every operator $D$ diagonal in the $S^3$ product basis (in particular $\langle \psi(\theta), H_z \psi(\theta)\rangle = E_0/3$), and*
   $$
   0 \le \langle \psi(\theta), (H_\theta - E_0 I)\psi(\theta) \rangle \le \frac12 \theta^2 E_0''. \tag{8}
   $$

*Proof.* Set $S_x^\pm = S_x^1 \pm i S_x^2$. On each bond $(x, y) = (x, x+e_1)$,
$$
\cos\theta\,(S_x^1 S_y^1 + S_x^2 S_y^2) + \sin\theta\,(S_x^1 S_y^2 - S_x^2 S_y^1) = \frac12 \bigl(e^{i\theta} S_x^+ S_y^- + e^{-i\theta} S_x^- S_y^+\bigr),
$$
and the same holds with $\theta = 0$ for $e_2, e_3$. Define the diagonal Marshall unitary $U_M = \exp\bigl(i\pi \sum_{x : \epsilon_x = -1} (S_x^3 + S)\bigr)$ (whose diagonal entries are $\pm 1$ since $m_x + S \in \mathbb{Z}$). Because each bond connects sites of opposite $\epsilon$, $U_M S_x^\pm S_y^\mp U_M^{-1} = -S_x^\pm S_y^\mp$ and $U_M S_x^3 U_M^{-1} = S_x^3$. Put $\widetilde H_\theta = U_M H_\theta U_M^{-1}$. Since $[H_\theta, S_{\mathrm{tot}}^3] = 0$, $\mathcal{H}_0$ is invariant under $\widetilde H_\theta$.

Index the $S^3$ product basis of $\mathcal{H}_0$ by $i, j$. The diagonal entries $V_i = (\widetilde H_\theta)_{ii} = \sum_{(x,y)\in\mathcal{E}} m_x(i) m_y(i)$ are real and independent of $\theta$. Since $\Lambda_L$ is a simple graph ($L \ge 4$), two distinct basis states $i, j$ are joined by at most one bond, namely when $m_x(i) = m_x(j) + 1$, $m_y(i) = m_y(j) - 1$ for a unique adjacent pair $\{x, y\}$, and $m_z(i) = m_z(j)$ elsewhere. Thus $(\widetilde H_\theta)_{ij} = -w_{ij} e^{i\theta d_{ij}}$ for $i \ne j$, where $w_{ij} = w_{ji} \ge 0$, $w_{ij} > 0$ precisely on such exchange pairs, and $d_{ij} = -d_{ji} \in \{-1, 0, 1\}$ ($d_{ij} = +1$ if $y = x + e_1$, $-1$ if $x = y + e_1$, and $0$ otherwise; $y = x+e_1$ and $x = y+e_1$ cannot both hold since $L \ge 4$).

The exchange graph on $\mathcal{H}_0$ (edges $\{i, j\}$ with $w_{ij} > 0$) is connected. Indeed, write $n_x = m_x + S \in \{0, 1, \dots, 2S\}$, so $\sum_x n_x = NS$. Replace each site $x \in \Lambda_L$ by $2S$ slots and connect every slot at $x$ to every slot at $y$ whenever $\{x, y\}$ is a bond of $\Lambda_L$. This slot graph is connected, so transpositions along its edges generate the full symmetric group on the $2NS$ slots and hence connect any two subsets of size $NS$. Projecting a subset of slots to the per-site occupation counts $(n_x)$ sends each edge transposition either to the same configuration or to an adjacent configuration in the exchange graph.

Choose $C > \max_i V_i$. Then $C I - \widetilde H_0|_{\mathcal{H}_0}$ is a real symmetric, nonnegative, irreducible matrix, so by the Perron–Frobenius theorem its largest eigenvalue is simple and admits a normalized eigenvector $\widetilde\Omega \in \mathcal{H}_0$ with $\widetilde\Omega_i > 0$ for all $i$. Thus $\Omega = U_M^{-1}\widetilde\Omega$ is the unique (up to phase) ground state of $H_0|_{\mathcal{H}_0}$, with eigenvalue $E_0'$. To verify $S_{\mathrm{tot}}^a \Omega = 0$, compare with $H_{\mathrm{LM}} = \mathbf{S}_A \cdot \mathbf{S}_B = \frac12(\mathbf{S}_{\mathrm{tot}}^2 - \mathbf{S}_A^2 - \mathbf{S}_B^2)$, where $A = \{x : \epsilon_x = +1\}$, $B = \{x : \epsilon_x = -1\}$, $\mathbf{S}_A = \sum_{x \in A} \mathbf{S}_x$, $\mathbf{S}_B = \sum_{x \in B} \mathbf{S}_x$. In the Marshall basis, $U_M H_{\mathrm{LM}} U_M^{-1}|_{\mathcal{H}_0}$ also has nonpositive off-diagonal entries, and its nonzero off-diagonal graph contains the exchange graph of $\Lambda_L$, so it is connected; hence its lowest eigenvalue on $\mathcal{H}_0$ has a normalized eigenvector $\widetilde\Omega_{\mathrm{LM}}$ with strictly positive entries. Since $|A| = |B| = N/2$, the maximum spin of $\mathbf{S}_A$ and of $\mathbf{S}_B$ is $J_{\max} = NS/2$ (attained on $\bigotimes_{x \in A} |S\rangle$ and $\bigotimes_{y \in B} |S\rangle$). By angular-momentum addition, coupling two spin-$J_{\max}$ subspaces yields a total-spin-$0$ vector (necessarily in $\mathcal{H}_0$) of $H_{\mathrm{LM}}$-eigenvalue $-J_{\max}(J_{\max}+1)$, whereas every subspace with total spin $J > 0$ has eigenvalue $\frac12[J(J+1) - J_A(J_A+1) - J_B(J_B+1)] > -J_{\max}(J_{\max}+1)$. Therefore $\mathbf{S}_{\mathrm{tot}}^2 (U_M^{-1}\widetilde\Omega_{\mathrm{LM}}) = 0$. Because $H_0$ commutes with $\mathbf{S}_{\mathrm{tot}}^2$ and $S_{\mathrm{tot}}^3$ and $\Omega$ is nondegenerate in $\mathcal{H}_0$, $\Omega$ is an eigenvector of $\mathbf{S}_{\mathrm{tot}}^2$; since $\langle \Omega, U_M^{-1}\widetilde\Omega_{\mathrm{LM}}\rangle = \sum_i \widetilde\Omega_i (\widetilde\Omega_{\mathrm{LM}})_i > 0$, we must have $\mathbf{S}_{\mathrm{tot}}^2 \Omega = 0$, hence $\sum_{a=1}^3 \|S_{\mathrm{tot}}^a \Omega\|^2 = 0$ and $S_{\mathrm{tot}}^a \Omega = 0$. Finally, every eigenspace of $H_0$ on $\mathcal{H}$ is $SU(2)$-invariant and decomposes into irreducible representations of $\mathbf{S}_{\mathrm{tot}}$; since all eigenvalues of $S_{\mathrm{tot}}^3$ are integers, every such irreducible representation has integer spin $J \ge 0$ and therefore contains a nonzero vector in $\mathcal{H}_0$. Thus $E_0 = E_0'$, and $\ker(H_0 - E_0 I)$ can contain only the single one-dimensional ($J = 0$) representation spanned by $\Omega$. Since $\theta \mapsto H_\theta$ is a real-analytic family of Hermitian matrices, the simple lowest eigenvalue $E_\theta$ is real-analytic near $\theta = 0$; since $\overline{\widetilde H_\theta} = \widetilde H_{-\theta}$ (entrywise complex conjugation) has the same real spectrum as $\widetilde H_\theta$, $E_{-\theta} = E_\theta$ for all $\theta \in \mathbb{R}$. This proves part 1.

For part 2, put $\mathbf{J}_x = \sum_{y \sim x} \mathbf{S}_y$ for each $x \in \Lambda_L$ (the sum over the $6$ distinct neighbours of $x$). Then $\mathbf{S}_x$ commutes with $\mathbf{J}_x$, and every irreducible spin-$j$ subspace of $\mathbf{J}_x$ satisfies $0 \le j \le 6S$. By angular-momentum addition, on the coupling of $\mathbf{S}_x$ with a spin-$j$ subspace of $\mathbf{J}_x$,
$$
\mathbf{S}_x \cdot \mathbf{J}_x = \frac12\bigl[(\mathbf{S}_x + \mathbf{J}_x)^2 - S(S+1) - j(j+1)\bigr] \ge \frac12\bigl[|j-S|(|j-S|+1) - S(S+1) - j(j+1)\bigr].
$$
If $j \ge S$, the right-hand side is $-S(j+1) \ge -S(6S+1)$; if $0 \le j < S$, it is $-j(S+1) \ge -S(S+1) \ge -S(6S+1)$. Summing over $x \in \Lambda_L$ counts each bond twice, so $2 H_0 = \sum_x \mathbf{S}_x \cdot \mathbf{J}_x \ge -N(6S^2 + S) I$, giving $E_0/N \ge -3S^2 - S/2$. Testing $H_0$ on the alternating product vector $\bigotimes_{x \in \Lambda_L} |\epsilon_x S\rangle$ (where $\langle S_x^1 S_y^1 + S_x^2 S_y^2\rangle = 0$ and $\langle S_x^3 S_y^3\rangle = -S^2$ on each of the $3N$ bonds) gives $E_0/N \le -3S^2$. Next, $H_0$ commutes with global $SU(2)$ spin rotations, lattice translations, and permutations of the three coordinate axes; since $\Omega$ is unique up to phase, $\langle \Omega, S_x^a S_{x+e_j}^a \Omega\rangle$ is independent of $x \in \Lambda_L$, $j \in \{1,2,3\}$, and $a \in \{1,2,3\}$, so it equals $E_0/(9N)$ (in particular $\langle \Omega, H_z \Omega\rangle = E_0/3$). Since $E_\theta \le \langle \Omega, H_\theta \Omega\rangle$ for all $\theta$ with equality at $\theta = 0$, the smooth function $\theta \mapsto \langle \Omega, H_\theta \Omega\rangle - E_\theta$ has a local minimum at $0$, so
$$
E_0'' \le \left.\frac{d^2}{d\theta^2}\langle \Omega, H_\theta \Omega\rangle\right|_{\theta=0} = -\sum_{x \in \Lambda_L} \langle \Omega, (S_x^1 S_{x+e_1}^1 + S_x^2 S_{x+e_1}^2)\Omega\rangle = -\frac{2}{9} E_0.
$$
Multiplying by $\frac{3}{2N}$ yields $\rho_L(S) \le -\frac{E_0}{3N} \le S^2 + \frac{S}{6}$, proving (7).

For part 3, the eigenvector equation $(\widetilde H_0 \widetilde\Omega)_i = E_0 \widetilde\Omega_i$ reads $(V_i - E_0)\widetilde\Omega_i = \sum_{j \ne i} w_{ij} \widetilde\Omega_j$. Hence for any vector $v \in \mathcal{H}_0$ written as $v_i = \widetilde\Omega_i b_i$ (possible since $\widetilde\Omega_i > 0$),
$$
\langle v, (\widetilde H_\theta - E_0 I) v \rangle
= \sum_i \sum_{j \ne i} w_{ij} \widetilde\Omega_i \widetilde\Omega_j \bigl(|b_i|^2 - \bar b_i b_j e^{i\theta d_{ij}}\bigr)
= \sum_{i < j} w_{ij} \widetilde\Omega_i \widetilde\Omega_j \bigl|b_i - e^{i\theta d_{ij}} b_j\bigr|^2, \tag{9}
$$
where we paired $(i, j)$ with $(j, i)$ using $w_{ij} = w_{ji}$ and $d_{ji} = -d_{ij}$. For $|\theta|$ sufficiently small, $E_\theta$ stays strictly below $\min\operatorname{spec} \widetilde H_\theta|_{\mathcal{H}_0^\perp}$ (since $E_0$ is simple on $\mathcal{H}$ and $\widetilde\Omega \in \mathcal{H}_0$), and the Riesz spectral projection $P_\theta$ of $\widetilde H_\theta$ onto $\ker(\widetilde H_\theta - E_\theta I) \subset \mathcal{H}_0$ is real-analytic in $\theta$ with $P_0 \widetilde\Omega = \widetilde\Omega$. Hence $\widetilde\Phi(\theta) = P_\theta \widetilde\Omega / \|P_\theta \widetilde\Omega\| \in \mathcal{H}_0$ is a real-analytic normalized ground eigenvector of $\widetilde H_\theta$ near $\theta = 0$ with $\langle \widetilde\Omega, \widetilde\Phi(\theta)\rangle = \|P_\theta \widetilde\Omega\| > 0$. Since $\overline{\widetilde H_\theta} = \widetilde H_{-\theta}$, $E_{-\theta} = E_\theta$, and $\widetilde\Omega$ is real, $\overline{\widetilde\Phi(\theta)}$ is also a normalized eigenvector of $\widetilde H_{-\theta}$ with eigenvalue $E_{-\theta}$ and positive inner product with $\widetilde\Omega$; by simplicity, $\widetilde\Phi(-\theta) = \overline{\widetilde\Phi(\theta)}$. Differentiating at $\theta = 0$ gives $-\widetilde\Phi'(0) = \overline{\widetilde\Phi'(0)}$, so $\widetilde\Phi'(0)$ is purely imaginary. Write $\widetilde\Phi(\theta)_i = \widetilde\Omega_i b_i(\theta)$ with $b_i(0) = 1$ and $b_i'(0) = i u_i$ for real numbers $u_i$. Then $b_i(\theta) - e^{i\theta d_{ij}} b_j(\theta) = i\theta(u_i - u_j - d_{ij}) + O(\theta^2)$, so substituting $v = \widetilde\Phi(\theta)$ into (9) gives
$$
E_\theta - E_0 = \theta^2 \sum_{i < j} w_{ij} \widetilde\Omega_i \widetilde\Omega_j (u_i - u_j - d_{ij})^2 + O(\theta^3).
$$
Since $E_\theta$ is even and smooth near $0$, comparing $\theta^2$ coefficients gives $\frac12 E_0'' = \sum_{i < j} w_{ij} \widetilde\Omega_i \widetilde\Omega_j (u_i - u_j - d_{ij})^2$.

Now, for *any* $\theta \in \mathbb{R}$, define $\widetilde\psi(\theta) \in \mathcal{H}_0$ by $\widetilde\psi(\theta)_i = e^{i\theta u_i} \widetilde\Omega_i$ and set $\psi(\theta) = U_M^{-1}\widetilde\psi(\theta) \in \mathcal{H}_0$. Since $U_M$ is diagonal and unitary, $|\psi(\theta)_i|^2 = |\widetilde\psi(\theta)_i|^2 = \widetilde\Omega_i^2 = |\Omega_i|^2$ for every basis state $i$, so $\|\psi(\theta)\| = 1$ and $\langle \psi(\theta), D\psi(\theta)\rangle = \langle \Omega, D\Omega\rangle$ for every operator $D$ diagonal in the $S^3$ product basis. Finally, substituting $b_i = e^{i\theta u_i}$ into (9) and using $|e^{i\theta u_i} - e^{i\theta(d_{ij}+u_j)}|^2 = 4\sin^2\bigl(\frac{\theta}{2}(u_i - u_j - d_{ij})\bigr) \le \theta^2(u_i - u_j - d_{ij})^2$ gives (8). $\square$

We next construct a real orthonormal eigenbasis $\{u_\nu\}_{\nu=0}^{N-1}$ of the scalar lattice Laplacian $(-\Delta u)(x) = \sum_{y \sim x} (u(x) - u(y))$ on $\mathbb{R}^{\Lambda_L}$. Partition $\Lambda_L^*$ into orbits of $k \mapsto -k \pmod{2\pi}$:
- For each of the $8$ self-inverse momenta ($2k \equiv 0 \pmod{2\pi}$), include $u_k(x) = N^{-1/2} \cos(k \cdot x)$ (note $\cos(k \cdot x) = e^{ik\cdot x} \in \{-1, +1\}$); label $k = 0$ as $\nu = 0$, so $u_0(x) = N^{-1/2}$.
- For each two-element orbit $\{k, -k\}$ ($2k \not\equiv 0 \pmod{2\pi}$), pick one representative $k$ and include $u_{k,+}(x) = \sqrt{2/N}\cos(k \cdot x)$ and $u_{k,-}(x) = \sqrt{2/N}\sin(k \cdot x)$.

Using $\sum_{x \in \Lambda_L} e^{iq \cdot x} = N \mathbf{1}_{q \equiv 0 \pmod{2\pi}}$, these $N$ real vectors are orthonormal and satisfy $(-\Delta u_\nu) = \lambda_\nu u_\nu$ with $\lambda_\nu = \lambda(k) = 6(1 - \gamma_\nu)$, $\gamma_\nu = \gamma(k)$, matching the multiset $\{\lambda(k) : k \in \Lambda_L^*\}$. In particular $\lambda_0 = 0$, $\gamma_0 = 1$, and $\lambda_\nu > 0$, $\gamma_\nu < 1$ for all $\nu \ne 0$. For $a \in \{1, 2, 3\}$ and $0 \le \nu \le N-1$, define the self-adjoint operator $B_{\nu a} = \sum_{x \in \Lambda_L} u_\nu(x) M_x^a$.

**Lemma 6 (State-dependent infrared bound and transverse order).**
1. *Let $H, B$ be self-adjoint operators on $\mathcal{H}$ with $H \ge 0$, let $\lambda > 0$, and suppose $H \ge t B - \frac{t^2}{2\lambda} I$ for all $t \in \mathbb{R}$. Then for every normalized vector $\phi \in \mathcal{H}$, setting $\delta' = \langle \phi, H\phi\rangle$, $b = \|B\phi\|^2$, and $\kappa = \langle B\phi, H B\phi\rangle$,*
   $$
   \sqrt{2\lambda}\, b \le \sqrt{\kappa} + \sqrt{\delta' b}. \tag{10}
   $$
2. *For every bond $(x, y) \in \mathcal{E}$, every $a \in \{1, 2, 3\}$, and all $u_x, u_y \in \mathbb{R}$,*
   $$
   [u_x M_x^a + u_y M_y^a, [\mathbf{S}_x \cdot \mathbf{S}_y, u_x M_x^a + u_y M_y^a]] = -(u_x + u_y)^2 \sum_{b \in \{1,2,3\} \setminus \{a\}} S_x^b S_y^b. \tag{11}
   $$
3. *Fix $S \in \{\frac12, 1, \frac32, \dots\}$. For each even $L \ge 4$, let $\theta_L \in \mathbb{R}$ and let $\psi_L \in \mathcal{H}$ be a normalized vector with $\langle \psi_L, H_z \psi_L\rangle = E_0/3$. Put $\delta_L = \langle \psi_L, (H_{\theta_L} - E_0 I)\psi_L\rangle$. If $\theta_L L \to 0$ and $\delta_L \to 0$ as $L \to \infty$, then*
   $$
   \liminf_{L \to \infty} \frac{1}{N}\bigl(\|B_{01}\psi_L\|^2 + \|B_{02}\psi_L\|^2\bigr) \ge \frac23 \widetilde R_S > \frac23 R_S > 0. \tag{12}
   $$

*Proof.* **Part 1.** For any $\varepsilon > 0$ and $t \in \mathbb{R}$, evaluate $H \ge \pm t B - \frac{t^2}{2\lambda} I$ on $\phi_\pm = \phi \pm \varepsilon B\phi$ and average the two inequalities. The cross terms $\pm 2\varepsilon \operatorname{Re}\langle \phi, HB\phi\rangle$, $\pm t\langle \phi, B\phi\rangle$, $\pm t\varepsilon^2 \langle B\phi, B^2\phi\rangle$, and $\pm 2\varepsilon \langle \phi, B\phi\rangle$ cancel, leaving
$$
\delta' + \varepsilon^2 \kappa \ge 2\varepsilon t b - \frac{t^2}{2\lambda}(1 + \varepsilon^2 b).
$$
Setting $t = 2\lambda \varepsilon b / (1 + \varepsilon^2 b)$ yields $\delta' + \varepsilon^2 \kappa \ge 2\lambda \varepsilon^2 b^2 / (1 + \varepsilon^2 b)$. Multiplying by $(1 + \varepsilon^2 b)/\varepsilon^2$ gives
$$
2\lambda b^2 \le \kappa + \delta' b + \frac{\delta'}{\varepsilon^2} + \varepsilon^2 \kappa b.
$$
Note $\delta', b, \kappa \ge 0$ since $H \ge 0$. If $\delta' > 0$ and $\kappa b > 0$, choosing $\varepsilon^2 = \sqrt{\delta'/(\kappa b)}$ gives $2\lambda b^2 \le (\sqrt{\kappa} + \sqrt{\delta' b})^2$. If $\delta' = 0$, let $\varepsilon \downarrow 0$; if $\kappa b = 0$, let $\varepsilon \to \infty$. Taking square roots proves (10).

**Part 2.** By cyclic symmetry of $(1, 2, 3)$, take $a = 1$. Let $h_{xy} = \mathbf{S}_x \cdot \mathbf{S}_y$; since $S_x^1 S_y^1$ commutes with $S_x^1$ and $S_y^1$, only $S_x^2 S_y^2 + S_x^3 S_y^3$ contributes. Using $[S^2, S^1] = -i S^3$, $[S^3, S^1] = i S^2$, $[S^1, S^3] = -i S^2$, $[S^1, S^2] = i S^3$:
$$
[S_x^1, [h_{xy}, S_x^1]] = [S_x^1, -i S_x^3 S_y^2 + i S_x^2 S_y^3] = -(S_x^2 S_y^2 + S_x^3 S_y^3),
$$
and symmetrically $[S_y^1, [h_{xy}, S_y^1]] = -(S_x^2 S_y^2 + S_x^3 S_y^3)$, while
$$
[S_x^1, [h_{xy}, S_y^1]] = [S_x^1, -i S_x^2 S_y^3 + i S_x^3 S_y^2] = S_x^3 S_y^3 + S_x^2 S_y^2,
$$
and symmetrically $[S_y^1, [h_{xy}, S_x^1]] = S_x^2 S_y^2 + S_x^3 S_y^3$. Since $\epsilon_x^2 = \epsilon_y^2 = 1$ and $\epsilon_x \epsilon_y = -1$, expanding by bilinearity yields $-(u_x^2 + u_y^2 + 2 u_x u_y)(S_x^2 S_y^2 + S_x^3 S_y^3)$, which is (11).

**Part 3.** First we record two exact operator identities. Since $\{u_\nu\}$ is an orthonormal basis of $\mathbb{R}^{\Lambda_L}$, $\sum_\nu u_\nu(x) u_\nu(y) = \delta_{xy}$, so
$$
P := \sum_{\nu=0}^{N-1}\sum_{a=1}^2 B_{\nu a}^2 = \sum_{x \in \Lambda_L}\bigl((S_x^1)^2 + (S_x^2)^2\bigr) = \sum_{x \in \Lambda_L}\bigl(S(S+1)I - (S_x^3)^2\bigr) \le N S(S+1) I.
$$
Also $\sum_{z \sim x} u_\nu(z) = 6\gamma_\nu u_\nu(x)$, so $\sum_\nu 6\gamma_\nu u_\nu(x) u_\nu(y) = \sum_{z \sim x} \delta_{zy} = \mathbf{1}_{x \sim y}$. Because each undirected bond is counted twice in $\sum_{x \sim y}$ and $M_x^a M_y^a = -S_x^a S_y^a$ for $x \sim y$,
$$
\sum_{\nu=0}^{N-1}\sum_{a=1}^2 \gamma_\nu B_{\nu a}^2 = \frac{1}{6}\sum_{x \sim y} (M_x^1 M_y^1 + M_x^2 M_y^2) = -\frac{1}{3} H_{0,\perp}. \tag{13}
$$
Second, let $W : [-1, 1] \to \mathbb{R}$ be any function, and fix $x \in \Lambda_L$ and $j \in \{1, 2, 3\}$. For a self-inverse $k \in \Lambda_L^*$, $\cos(k \cdot x) \in \{\pm 1\}$ and $\cos k_j \in \{\pm 1\}$, so $(u_k(x) + u_k(x+e_j))^2 = N^{-1}(1 + \cos k_j)^2 = 2N^{-1}(1 + \cos k_j)$. For a two-element orbit $\{k, -k\}$,
$$
(u_{k,+}(x) + u_{k,+}(x+e_j))^2 + (u_{k,-}(x) + u_{k,-}(x+e_j))^2 = \frac{2}{N}|e^{ik\cdot x} + e^{ik\cdot(x+e_j)}|^2 = \frac{2}{N} \cdot 2(1 + \cos k_j),
$$
and both $k$ and $-k$ have the same $\gamma(k)$ and $\cos k_j$. Summing over all orbits gives $\sum_\nu W(\gamma_\nu)(u_\nu(x) + u_\nu(x+e_j))^2 = \frac{2}{N}\sum_{k \in \Lambda_L^*} W(\gamma(k))(1 + \cos k_j)$. Since $\gamma(k)$ and $\Lambda_L^*$ (modulo $2\pi$) are invariant under permuting $(k_1, k_2, k_3)$, $\sum_k W(\gamma(k))\cos k_j$ is independent of $j$ and therefore equals $\sum_k W(\gamma(k))\gamma(k)$. Summing (11) over $a \in \{1, 2\}$ gives $-(u_\nu(x) + u_\nu(y))^2(S_x^1 S_y^1 + S_x^2 S_y^2 + 2 S_x^3 S_y^3)$ on each bond $(x, y) \in \mathcal{E}$; multiplying by $\frac12 W(\gamma_\nu)$ and summing over $\nu$ and $(x, y) \in \mathcal{E}$ yields
$$
\frac12 \sum_{\nu=0}^{N-1}\sum_{a=1}^2 W(\gamma_\nu)\,[B_{\nu a}, [H_0, B_{\nu a}]] = \left(\frac{1}{N}\sum_{k \in \Lambda_L^*} W(\gamma(k))(1 + \gamma(k))\right)(-H_0 - H_z). \tag{14}
$$

Next we compare the twisted Laplacian $K_R$ (for $\theta = \theta_L$) with $K_I$ on the mean-zero subspace $\mathcal{V}_0 = \{w \in (\mathbb{R}^3)^{\Lambda_L} : \sum_x w_x = 0\}$. Because the link matrices of $H_\theta$ are translation-invariant, $K_R$ commutes with lattice translations, so it preserves the constant subspace $\mathcal{V}_0^\perp$ and (by symmetry) also $\mathcal{V}_0$. Since $(I_3 - R_\theta)^{\mathsf T}(I_3 - R_\theta) = \operatorname{diag}(4\sin^2(\theta/2), 4\sin^2(\theta/2), 0)$, we have $\|I_3 - R_\theta\| = 2|\sin(\theta/2)| \le |\theta|$. For any $w \in \mathcal{V}_0$, $(D_R w - D_I w)_{x, x+e_1} = (I_3 - R_\theta) w_{x+e_1}$ and $(D_R w - D_I w)_{x, x+e_j} = 0$ for $j = 2, 3$, so $\|D_R w - D_I w\| \le |\theta|\,\|w\|$. The smallest eigenvalue of $K_I|_{\mathcal{V}_0}$ is $\min_{k \in \Lambda_L^* \setminus \{0\}} \lambda(k) = 2(1 - \cos(2\pi/L)) = 4\sin^2(\pi/L)$, so $\|D_I w\| \ge 2\sin(\pi/L)\|w\|$. By the triangle inequality, $\|D_R w\| \ge (1 - \eta_L)\|D_I w\|$ with $\eta_L = |\theta_L| / (2\sin(\pi/L)) \le |\theta_L| L / 4 \to 0$ (using $\sin(\pi/L) \ge 2/L$ for $L \ge 4$). Henceforth take $L$ large enough that $|\theta_L| \le 1$, $\eta_L < 1$, and $\delta_L \le \frac14$. Then $K_R|_{\mathcal{V}_0} \ge (1 - \eta_L)^2 K_I|_{\mathcal{V}_0} > 0$, so $\mathcal{V}_0 \subset \operatorname{ran} K_R$ and $K_R^+|_{\mathcal{V}_0} = (K_R|_{\mathcal{V}_0})^{-1}$. For positive definite matrices $A \ge B > 0$, $B^{-1/2} A B^{-1/2} \ge I$ implies $B^{1/2} A^{-1} B^{1/2} \le I$, i.e. $A^{-1} \le B^{-1}$; hence $K_R^+|_{\mathcal{V}_0} \le (1 - \eta_L)^{-2} (K_I|_{\mathcal{V}_0})^{-1}$. Taking $g = t u_\nu e_a \in \mathcal{V}_0$ ($\nu \ne 0$, $a \in \{1, 2\}$, $t \in \mathbb{R}$, where $e_a$ denotes the $a$-th standard basis vector of $\mathbb{R}^3$) in (5) gives, with $H := H_{\theta_L} - E_0 I \ge 0$,
$$
H \ge t B_{\nu a} - \frac{t^2}{2(1 - \eta_L)^2 \lambda_\nu} I \qquad \text{for all } t \in \mathbb{R}. \tag{15}
$$

Now smooth $\psi = \psi_L$ by setting $\phi = e^{-H}\psi / \|e^{-H}\psi\|$. Using $e^{-2x} \ge 1 - 2x$, $(1 - e^{-x})^2 \le \min(1, x)^2 \le x$, and $x e^{-2x} \le \frac{1}{2e} < \frac14$ (since $e^{2x} = e \cdot e^{2x-1} \ge 2ex$ and $e > 2$) for all $x \ge 0$ on the spectral decomposition of $H \ge 0$, we obtain:
- $\|e^{-H}\psi\|^2 = \langle \psi, e^{-2H}\psi\rangle \ge 1 - 2\delta_L \ge \frac12$;
- $\|(I - e^{-H})\psi\|^2 = \langle \psi, (I - e^{-H})^2\psi\rangle \le \delta_L$, so (using $\|e^{-H}\psi\| \le \|\psi\| = 1$ since $H \ge 0$) $\|\phi - \psi\| \le \|\phi - e^{-H}\psi\| + \|e^{-H}\psi - \psi\| = (1 - \|e^{-H}\psi\|) + \|(I - e^{-H})\psi\| \le 2\|(I - e^{-H})\psi\| \le 2\sqrt{\delta_L}$;
- $\delta' := \langle \phi, H\phi\rangle = \langle \psi, H e^{-2H}\psi\rangle / \|e^{-H}\psi\|^2 \le \delta_L / (1 - 2\delta_L) \le 2\delta_L \to 0$;
- $\|H\phi\|^2 = \langle \psi, H^2 e^{-2H}\psi\rangle / \|e^{-H}\psi\|^2 \le \frac{\delta_L/4}{1/2} = \frac{\delta_L}{2}$, so $\|H\phi\| \le \sqrt{\delta_L/2} \to 0$.

For any operator $T$, $|\langle \phi, T\phi\rangle - \langle \psi, T\psi\rangle| = |\langle \phi - \psi, T\phi\rangle + \langle \psi, T(\phi - \psi)\rangle| \le 2\|T\|\,\|\phi - \psi\|$. Since $\|H_z\| \le 3NS^2$ and $\langle \psi, H_z\psi\rangle = E_0/3$, we get $N^{-1}\langle \phi, H_z\phi\rangle = E_0/(3N) + O_S(\sqrt{\delta_L})$. Moreover, $H_{\theta_L} - H_0 = \sum_{x \in \Lambda_L} \Delta h_x$, where $\Delta h_x = (\cos\theta_L - 1)(S_x^1 S_{x+e_1}^1 + S_x^2 S_{x+e_1}^2) + \sin\theta_L\,(S_x^1 S_{x+e_1}^2 - S_x^2 S_{x+e_1}^1)$ satisfies $\|\Delta h_x\| \le 2(1 - \cos\theta_L + |\sin\theta_L|)S^2 \le 2(\frac12\theta_L^2 + |\theta_L|)S^2 \le 3|\theta_L|S^2$ (as $|\theta_L| \le 1$). Thus $\|H_{\theta_L} - H_0\| \le 3N|\theta_L|S^2$, and since $\langle \phi, H_{\theta_L}\phi\rangle = E_0 + \delta'$, we have $N^{-1}\langle \phi, H_0\phi\rangle = E_0/N + O_S(|\theta_L| + \delta_L/N)$. Because $E_0/N \to -|e_0|$,
$$
\frac{1}{N}\langle \phi, (-H_{0,\perp})\phi\rangle = \frac{1}{N}\langle \phi, (H_z - H_0)\phi\rangle \to \frac{2}{3}|e_0|, \qquad
\frac{1}{N}\langle \phi, (-H_0 - H_z)\phi\rangle \to \frac{4}{3}|e_0|. \tag{16}
$$

Set $b_{\nu a} = \|B_{\nu a}\phi\|^2$ and $\kappa_{\nu a} = \langle B_{\nu a}\phi, H B_{\nu a}\phi\rangle \ge 0$. For any function $W : [-1, 1] \to [0, W_{\max}]$, put $Q_W = \sum_{\nu, a=1,2} W(\gamma_\nu) B_{\nu a}^2$; then $0 \le Q_W \le W_{\max} P \le W_{\max} N S(S+1) I$. Using the identity $B H B = \frac12(B^2 H + H B^2) + \frac12[B, [H, B]]$ for self-adjoint $B, H$, and $[H, B] = [H_0, B] + [H_{\theta_L} - H_0, B]$, we obtain
$$
\frac{1}{N}\sum_{\nu=0}^{N-1}\sum_{a=1}^2 W(\gamma_\nu)\kappa_{\nu a}
= \frac{1}{N}\operatorname{Re}\langle \phi, Q_W H \phi\rangle
+ \frac{1}{2N}\sum_{\nu, a} W(\gamma_\nu)\langle \phi, [B_{\nu a}, [H_0, B_{\nu a}]]\phi\rangle
+ \frac{1}{2N}\sum_{\nu, a} W(\gamma_\nu)\langle \phi, [B_{\nu a}, [H_{\theta_L} - H_0, B_{\nu a}]]\phi\rangle.
$$
The first term has modulus at most $N^{-1}\|Q_W\|\,\|H\phi\| \le W_{\max} S(S+1)\sqrt{\delta_L/2}$. For the third term, on each $x \in \Lambda_L$, only $u_\nu(x) M_x^a + u_\nu(x+e_1) M_{x+e_1}^a$ fails to commute with $\Delta h_x$, so using $\|[X, [Y, X]]\| \le 4\|X\|^2\|Y\|$ and $(|u_\nu(x)| + |u_\nu(x+e_1)|)^2 \le 2(u_\nu(x)^2 + u_\nu(x+e_1)^2)$,
$$
\|[B_{\nu a}, [H_{\theta_L} - H_0, B_{\nu a}]]\| \le \sum_{x \in \Lambda_L} 4 \cdot 2(u_\nu(x)^2 + u_\nu(x+e_1)^2) S^2 \cdot 3|\theta_L|S^2 = 48|\theta_L|S^4.
$$
Summing over the $2N$ pairs $(\nu, a)$ bounds the third term in modulus by $48 W_{\max} |\theta_L| S^4$. Combining with (14),
$$
\frac{1}{N}\sum_{\nu=0}^{N-1}\sum_{a=1}^2 W(\gamma_\nu)\kappa_{\nu a}
\le \left(\frac{1}{N}\sum_{k \in \Lambda_L^*} W(\gamma(k))(1 + \gamma(k))\right)\frac{\langle \phi, (-H_0 - H_z)\phi\rangle}{N} + W_{\max}\bigl(S(S+1)\sqrt{\delta_L/2} + 48|\theta_L|S^4\bigr). \tag{17}
$$
In particular, taking $W \equiv 1$ (and noting $\sum_k \gamma(k) = 0$) with (16) gives $\limsup_{L\to\infty} N^{-1}\sum_{\nu, a} \kappa_{\nu a} \le \frac43 |e_0|$.

Fix $\varepsilon \in (0, 1)$ and define $W_\varepsilon(\gamma) = \gamma / \sqrt{1 - \gamma^2}$ for $0 < \gamma \le 1 - \varepsilon$, and $W_\varepsilon(\gamma) = 0$ otherwise. Since $1 - \gamma^2 = (1-\gamma)(1+\gamma) \ge \varepsilon$ on $(0, 1-\varepsilon]$, we have $0 \le W_\varepsilon \le \varepsilon^{-1/2}$. Put
$$
J_{+, L, \varepsilon} = \frac{1}{N}\sum_{k \in \Lambda_L^*} W_\varepsilon(\gamma(k))(1 + \gamma(k)) = \frac{1}{N}\sum_{k \in \Lambda_L^* :\, 0 < \gamma(k) \le 1-\varepsilon} \gamma(k)\sqrt{\frac{1 + \gamma(k)}{1 - \gamma(k)}}.
$$
Define $f_\varepsilon : \mathbb{T}^3 \to [0, \sqrt{2/\varepsilon}]$ by $f_\varepsilon(k) = \min\bigl(\gamma_+(k)\sqrt{(1+\gamma_+(k))/(1-\gamma_+(k))},\, \sqrt{2/\varepsilon}\bigr)$ for $k \ne 0$ (where $\gamma_+ = \max(0, \gamma)$) and $f_\varepsilon(0) = \sqrt{2/\varepsilon}$. Then $f_\varepsilon$ is continuous on the compact torus $\mathbb{T}^3$ (it equals $\sqrt{2/\varepsilon}$ in a neighbourhood of $0$ and vanishes when $\gamma \le 0$), and satisfies $W_\varepsilon(\gamma(k))(1+\gamma(k)) \le f_\varepsilon(k)$ for all $k \in \mathbb{T}^3$. By Riemann-sum convergence of continuous functions on $\mathbb{T}^3$,
$$
\limsup_{L \to \infty} J_{+, L, \varepsilon} \le \lim_{L \to \infty} \frac{1}{N}\sum_{k \in \Lambda_L^*} f_\varepsilon(k) = \int_{\mathbb{T}^3} f_\varepsilon(k)\,\frac{dk}{(2\pi)^3} \le J_+.
$$

From (13), since $\gamma_0 = 1$ and $\gamma_\nu b_{\nu a} \le 0$ whenever $\gamma_\nu \le 0$,
$$
\frac{b_{01} + b_{02}}{N} \ge \frac{\langle \phi, (-H_{0,\perp})\phi\rangle}{3N} - \frac{1}{N}\sum_{\substack{0 < \gamma_\nu \le 1-\varepsilon \\ a \in \{1, 2\}}} \gamma_\nu b_{\nu a} - \frac{1}{N}\sum_{\substack{1-\varepsilon < \gamma_\nu < 1 \\ a \in \{1, 2\}}} \gamma_\nu b_{\nu a}. \tag{18}
$$
Apply (10) with (15) to every $\nu \ne 0$: $b_{\nu a} \le \frac{\sqrt{\kappa_{\nu a}} + \sqrt{\delta' b_{\nu a}}}{\sqrt{2}(1-\eta_L)\sqrt{\lambda_\nu}}$. On $0 < \gamma_\nu \le 1 - \varepsilon$, note $\frac{\gamma_\nu^2}{W_\varepsilon(\gamma_\nu)\lambda_\nu} = \frac{\gamma_\nu^2 \sqrt{1-\gamma_\nu^2}}{6\gamma_\nu(1-\gamma_\nu)} = \frac16 \gamma_\nu\sqrt{\frac{1+\gamma_\nu}{1-\gamma_\nu}}$ and $\lambda_\nu \ge 6\varepsilon$. By Cauchy–Schwarz over $(\nu, a)$ (the factor $\sqrt{2}$ from $a \in \{1, 2\}$ cancels $\sqrt{2}$ in the denominator),
$$
\frac{1}{N}\sum_{\substack{0 < \gamma_\nu \le 1-\varepsilon \\ a \in \{1, 2\}}} \gamma_\nu b_{\nu a}
\le \frac{1}{1-\eta_L}\left[\left(\frac{1}{6} J_{+, L, \varepsilon}\right)^{1/2}\left(\frac{1}{N}\sum_{\nu, a} W_\varepsilon(\gamma_\nu)\kappa_{\nu a}\right)^{1/2} + \left(\frac{\delta'}{6\varepsilon} \cdot \frac{1}{N}\sum_{\nu, a} b_{\nu a}\right)^{1/2}\right].
$$
Since $N^{-1}\sum_{\nu, a} b_{\nu a} = N^{-1}\langle \phi, P\phi\rangle \le S(S+1)$, $\delta' \to 0$, $\eta_L \to 0$, and $\langle \phi, (-H_0 - H_z)\phi\rangle / N \to \frac43 |e_0| > 0$, using (17) with $W = W_\varepsilon$ gives
$$
\limsup_{L \to \infty} \frac{1}{N}\sum_{\substack{0 < \gamma_\nu \le 1-\varepsilon \\ a \in \{1, 2\}}} \gamma_\nu b_{\nu a}
\le \left(\frac{1}{6} J_+\right)^{1/2}\left(\frac{4}{3}|e_0| J_+\right)^{1/2} = \frac{\sqrt{2|e_0|}}{3}\, J_+.
$$
On the cap $1 - \varepsilon < \gamma_\nu < 1$, we have $0 < \gamma_\nu < 1$ and $0 < \lambda_\nu = 6(1 - \gamma_\nu) < 6\varepsilon$, so by Lemma 4 the corresponding momentum $k \in \Lambda_L^*$ satisfies $0 < |k| \le r_\varepsilon := \frac{\pi}{2}\sqrt{6\varepsilon}$. By (10), Cauchy–Schwarz, and (6),
$$
\frac{1}{N}\sum_{\substack{1-\varepsilon < \gamma_\nu < 1 \\ a \in \{1, 2\}}} \gamma_\nu b_{\nu a}
\le \frac{1}{1-\eta_L}\left(\frac{13 r_\varepsilon}{16\pi}\right)^{1/2}\left[\left(\frac{1}{N}\sum_{\nu, a} \kappa_{\nu a}\right)^{1/2} + \bigl(\delta' S(S+1)\bigr)^{1/2}\right],
$$
whose $\limsup$ as $L \to \infty$ is at most $\bigl(\frac{13\sqrt{6\varepsilon}}{32} \cdot \frac43 |e_0|\bigr)^{1/2}$. Substituting these two bounds and (16) into (18), taking $\liminf_{L\to\infty}$, and then sending $\varepsilon \downarrow 0$ yields
$$
\liminf_{L \to \infty} \frac{b_{01} + b_{02}}{N} \ge \frac{2}{9}|e_0| - \frac{\sqrt{2|e_0|}}{3}\,J_+ = \frac{2}{3}\widetilde R_S.
$$
Since $\|B_{0a}^2\| \le N S^2$, we have $N^{-1}\bigl|\|B_{0a}\psi\|^2 - \|B_{0a}\phi\|^2\bigr| \le 2 S^2 \|\phi - \psi\| \le 4 S^2 \sqrt{\delta_L} \to 0$ for $a = 1, 2$, so the same lower bound holds for $\psi_L$.

Finally, put $y = \sqrt{|e_0|}$ and $y_0 = \sqrt{3}\,S$. By (7), $3S^2 \le |e_0| \le 3S^2 + S/2$, so $y \ge y_0$. By Lemma 4, $J_+ < \frac{19}{50}$. Since $S \ge \frac12$, we have $\frac{2y_0}{3} = \frac{2S}{\sqrt{3}} \ge \frac{1}{\sqrt{3}} > \frac{19}{50\sqrt{2}} > \frac{J_+}{\sqrt{2}}$ (as $2 \cdot 50^2 = 5000 > 1083 = 3 \cdot 19^2$). Hence
$$
\widetilde R_S - \left(\frac{y_0^2}{3} - \frac{J_+}{\sqrt{2}}\,y_0\right) = (y - y_0)\left(\frac{y + y_0}{3} - \frac{J_+}{\sqrt{2}}\right) \ge 0.
$$
Moreover, $\frac{3}{2}\bigl(\frac{19}{50}\bigr)^2 = \frac{1083}{5000} < \frac{49}{225} = \bigl(\frac{7}{15}\bigr)^2$ (as $1083 \cdot 225 = 243675 < 245000 = 49 \cdot 5000$), so $\sqrt{3/2}\,J_+ < \frac{7}{15}$. Therefore $\widetilde R_S \ge S^2 - \sqrt{3/2}\,J_+ S > S(S - \frac{7}{15}) = R_S \ge \frac{1}{15} S^2 > 0$ for all $S \ge \frac12$. This completes (12). $\square$

---

## 4. Localizing the transverse order: proof of (1)

Fix $S \in \{\frac12, 1, \frac32, \dots\}$. For each even $L \ge 4$, set $\theta = \theta_L = N^{-3/4} = L^{-9/4} \in (0, 1)$ (since $N \ge 64$) and let $\psi = \psi(\theta)$ be the trial vector from Lemma 5(3), with $H = H_\theta - E_0 I \ge 0$ and $\delta = \langle \psi, H\psi\rangle$. By (7) and (8),
$$
0 \le \delta \le \frac12 \theta^2 E_0'' \le \frac{1}{9} N \theta^2 \Bigl(3S^2 + \frac{S}{2}\Bigr) = O_S(N^{-1/2}) \to 0,
$$
and $\theta L = L^{-5/4} \to 0$, while $N\theta = N^{1/4} \to \infty$.

Let $B = B_{01} = N^{-1/2}\sum_x M_x^1$ and $C = B_{02} = N^{-1/2}\sum_x M_x^2$. For a constant field $w_x = c \in \mathbb{R}^3$, $(D_R w)_{x, x+e_1} = (I_3 - R_\theta) c$ and $(D_R w)_{x, x+e_j} = 0$ for $j = 2, 3$, so
$$
(K_R w)_x = (I_3 - R_\theta) c - R_\theta^{\mathsf T}(I_3 - R_\theta) c = (2I_3 - R_\theta - R_\theta^{\mathsf T}) c = \operatorname{diag}(\lambda, \lambda, 0)\, c,
$$
where $\lambda = 2(1 - \cos\theta) > 0$ (since $0 < \theta < 1 < 2\pi$). Thus for all $s_1, s_2 \in \mathbb{R}$, the field $g_x = \lambda N^{-1/2}(s_1 e_1 + s_2 e_2)$ satisfies $K_R g = \lambda g$, so $g \in \operatorname{ran} K_R$ and $K_R^+ g = \lambda^{-1} g$. Applying (5) and completing the square yields, for all $s_1, s_2 \in \mathbb{R}$,
$$
H \ge \lambda(s_1 B + s_2 C) - \frac12 \lambda(s_1^2 + s_2^2) I = \frac12 \lambda\bigl[B^2 + C^2 - (B - s_1 I)^2 - (C - s_2 I)^2\bigr]. \tag{19}
$$

For $w > 0$, define $g_w(t) = (2\pi w^2)^{-1/4} e^{-t^2/(4w^2)}$. Then $\int_{\mathbb{R}} g_w(t - s)^2\,ds = 1$ and $\int_{\mathbb{R}} (t - s)^2 g_w(t - s)^2\,ds = w^2$, so for any self-adjoint operator $A$ on $\mathcal{H}$, $\int_{\mathbb{R}} g_w(A - sI)^2\,ds = I$ and $\int_{\mathbb{R}} (A - sI)^2 g_w(A - sI)^2\,ds = w^2 I$. Define $\mathcal{G}_A(T) = \int_{\mathbb{R}} g_w(A - sI) T g_w(A - sI)\,ds$ for any linear operator $T$ on $\mathcal{H}$. In an orthonormal eigenbasis $\{|r\rangle\}$ of $A$ with eigenvalues $a_r$, using $(a_r - s)^2 + (a_{r'} - s)^2 = 2\bigl(s - \frac{a_r+a_{r'}}{2}\bigr)^2 + \frac12(a_r - a_{r'})^2$,
$$
\langle r, \mathcal{G}_A(T) r'\rangle = \langle r, T r'\rangle\, e^{-(a_r - a_{r'})^2/(8w^2)} = \int_{\mathbb{R}} \langle r, e^{itA} T e^{-itA} r'\rangle\, d\nu_w(t),
$$
where $\nu_w$ is the centred Gaussian probability measure on $\mathbb{R}$ of variance $\frac{1}{4w^2}$ (since $\int e^{it\Delta}\,d\nu_w(t) = e^{-\Delta^2/(8w^2)}$). Hence $\mathcal{G}_A(T) = \int_{\mathbb{R}} e^{itA} T e^{-itA}\,d\nu_w(t)$. In particular, $\mathcal{G}_A$ is a contraction in operator norm ($\|\mathcal{G}_A(T)\| \le \|T\|$). Applying Taylor's theorem with integral remainder to $F(t) = e^{itA} T e^{-itA}$ (with $F'(0) = i[A, T]$ and $F''(\tau) = -e^{i\tau A}[A, [A, T]]e^{-i\tau A}$), integrating against $\nu_w$, and using $\int t\,d\nu_w(t) = 0$ and $\int t^2\,d\nu_w(t) = \frac{1}{4w^2}$ gives
$$
\|\mathcal{G}_A(T) - T\| \le \frac12 \|[A, [A, T]]\| \int_{\mathbb{R}} t^2\,d\nu_w(t) = \frac{\|[A, [A, T]]\|}{8w^2}.
$$
Furthermore, writing $g_w(x) = \int_{\mathbb{R}} \hat g_w(t) e^{itx}\,\frac{dt}{2\pi}$ with $\hat g_w(t) = (8\pi w^2)^{1/4} e^{-w^2 t^2}$, we have for any operator $D$ and vector $\xi \in \mathcal{H}$ that $[D, g_w(A - sI)]\xi = \int_{\mathbb{R}} e^{-its} \hat g_w(t) [D, e^{itA}]\xi\,\frac{dt}{2\pi}$. Since $e^{-itA}[D, e^{itA}] = -i \int_0^t e^{-i\tau A}[A, D]e^{i\tau A}\,d\tau$, we have $\|[D, e^{itA}]\| \le |t|\,\|[D, A]\|$. Applying Plancherel's theorem coordinatewise in an orthonormal basis of $\mathcal{H}$ and noting $|\hat g_w(t)|^2/(2\pi) = \sqrt{2w^2/\pi}\,e^{-2w^2 t^2}$ is the density of $\nu_w$, we get
$$
\int_{\mathbb{R}} \|[D, g_w(A - sI)]\xi\|^2\,ds = \int_{\mathbb{R}} \|[D, e^{itA}]\xi\|^2\,d\nu_w(t) \le \frac{\|[D, A]\|^2}{4w^2}\,\|\xi\|^2.
$$

We apply these estimates to $A \in \{B, C\}$. Write $H_\theta = \sum_{e \in \mathcal{E}} h_e$; each of the $3N$ bond operators satisfies $\|h_e\| \le (2|\cos\theta| + 2|\sin\theta| + 1)S^2 \le 5S^2$. For $e = (x, y)$, only $N^{-1/2}(M_x^a + M_y^a)$ (of norm at most $2S N^{-1/2}$) fails to commute with $h_e$, so $\|[A, [A, h_e]]\| \le 4(2S N^{-1/2})^2 (5S^2) = 80 S^4 / N$, and summing over $3N$ bonds gives $\|[A, [A, H]]\| \le 240 S^4$. Next, put $Z = N^{-1}\sum_x S_x^3$, so $\|Z\| \le S$, $\|B\| \le S\sqrt{N}$, $\|C\| \le S\sqrt{N}$, and
$$
[B, C] = \frac{1}{N}\sum_{x \in \Lambda_L} \epsilon_x^2 [S_x^1, S_x^2] = i Z, \qquad
[C, Z] = \frac{i}{N} B, \qquad
[B, Z] = -\frac{i}{N} C.
$$
Thus $\|[B, C]\| \le S$, and $[C, B^2] = -i(ZB + BZ)$ gives
$$
[C, [C, B^2]] = -i\bigl([C, Z]B + Z[C, B] + [C, B]Z + B[C, Z]\bigr) = \frac{2}{N} B^2 - 2 Z^2,
$$
so $\|[C, [C, B^2]]\| \le 4S^2$. Similarly $[B, C^2] = i(ZC + CZ)$ gives $[B, [B, C^2]] = \frac{2}{N} C^2 - 2 Z^2$, so $\|[B, [B, C^2]]\| \le 4S^2$.

Set $\xi_{s_1, s_2} = g_w(C - s_2 I) g_w(B - s_1 I)\psi$. Since $\|g_w(A - sI)\| \le (2\pi w^2)^{-1/4} e^{-\max(0, |s| - \|A\|)^2/(4w^2)}$, all expectations below are integrable over $(s_1, s_2) \in \mathbb{R}^2$ and Fubini's theorem applies. Integrating the expectation of (19) in $\xi_{s_1, s_2}$ over $s_2$ and then $s_1$:
- By contractivity of $\mathcal{G}_B$, $\|\mathcal{G}_B(\mathcal{G}_C(H)) - H\| \le \|\mathcal{G}_C(H) - H\| + \|\mathcal{G}_B(H) - H\| \le \frac{240 S^4 + 240 S^4}{8w^2} = \frac{60 S^4}{w^2}$, so $\iint \langle \xi_{s_1, s_2}, H\xi_{s_1, s_2}\rangle\,ds_2\,ds_1 = \langle \psi, \mathcal{G}_B(\mathcal{G}_C(H))\psi\rangle \le \delta + \frac{60 S^4}{w^2}$.
- Since $\mathcal{G}_B(B^2) = B^2$ and $\mathcal{G}_C(C^2) = C^2$, $\|\mathcal{G}_B(\mathcal{G}_C(B^2 + C^2)) - (B^2 + C^2)\| \le \|\mathcal{G}_C(B^2) - B^2\| + \|\mathcal{G}_B(C^2) - C^2\| \le \frac{4S^2 + 4S^2}{8w^2} = \frac{S^2}{w^2}$, so $\iint \langle \xi_{s_1, s_2}, (B^2 + C^2)\xi_{s_1, s_2}\rangle\,ds_2\,ds_1 \ge \|B\psi\|^2 + \|C\psi\|^2 - \frac{S^2}{w^2}$.
- $\iint \|(C - s_2 I)\xi_{s_1, s_2}\|^2\,ds_2\,ds_1 = w^2 \int \|g_w(B - s_1 I)\psi\|^2\,ds_1 = w^2$.
- Writing $(B - s_1 I)\xi_{s_1, s_2} = g_w(C - s_2 I)(B - s_1 I)g_w(B - s_1 I)\psi + [B, g_w(C - s_2 I)]g_w(B - s_1 I)\psi$ and using $\|x + y\|^2 \le 2\|x\|^2 + 2\|y\|^2$, integrating first over $s_2$ (with $\int g_w(C - s_2 I)^2\,ds_2 = I$ and the Plancherel bound) and then over $s_1$ gives
  $$
  \iint \|(B - s_1 I)\xi_{s_1, s_2}\|^2\,ds_2\,ds_1 \le 2w^2 + 2 \cdot \frac{S^2}{4w^2} = 2w^2 + \frac{S^2}{2w^2}.
  $$

Combining these four estimates in (19) (using $\lambda > 0$) gives
$$
\frac12 \theta^2 E_0'' + \frac{60 S^4}{w^2} \ge \delta + \frac{60 S^4}{w^2} \ge \frac12 \lambda\left(\|B\psi\|^2 + \|C\psi\|^2 - 3w^2 - \frac{3S^2}{2w^2}\right).
$$
Choose $w^2 = 1/\theta$ and divide by $\frac12 N \theta^2$:
$$
\frac{E_0''}{N} + \frac{120 S^4}{N\theta} \ge \frac{2(1 - \cos\theta)}{\theta^2}\left(\frac{\|B\psi\|^2 + \|C\psi\|^2}{N} - \frac{3}{N\theta} - \frac{3 S^2 \theta}{2N}\right).
$$
As $L \to \infty$, $\theta \to 0$, $2(1-\cos\theta)/\theta^2 \to 1$, $(N\theta)^{-1} = N^{-1/4} \to 0$, and $\theta/N = N^{-7/4} \to 0$. Taking $\liminf_{L\to\infty}$, applying Lemma 6(3), and multiplying by $\frac32$ yields $\liminf_{L\to\infty} \rho_L(S) \ge \widetilde R_S > R_S > 0$. Together with (7) (whose limit gives $\limsup_{L\to\infty} \rho_L(S) \le |e_0|/3 \le S^2 + S/6$), this proves (1). $\square$

---

## 5. Uniform magnetic response: proof of (2)

Fix $S \in \{\frac12, 1, \frac32, \dots\}$ and $h > 0$.

**Upper bound.** In Lemma 3, take $R = I$ and $g_x = h \epsilon_x e_3$. Since $\epsilon_y = -\epsilon_x$ for each of the $6$ neighbours $y$ of $x$, $(K_I g)_x = \sum_{y \sim x}(g_x - g_y) = 12 g_x$. Hence $g \in \operatorname{ran} K_I$ and $K_I^+ g = \frac{1}{12} g$. Because $\sum_x g_x \cdot M_x = h \sum_x \epsilon_x^2 S_x^3 = h \sum_x S_x^3$ and $\frac12 \langle g, K_I^+ g\rangle = \frac{N h^2}{24}$, (5) gives $H_L(0, h) = H_0 - h\sum_x S_x^3 \ge (E_0 - \frac{N h^2}{24})I$. Taking the minimum eigenvalue, dividing by $N$, and letting $L \to \infty$ gives $e_0(S, 0) - e_0(S, h) \le h^2/24$, i.e. $X_S(h) \le \frac{1}{12}$ for all $h > 0$.

**Lower bound.** Put $n_a = N^{-1}\sum_{x \in \Lambda_L} M_x^a = N^{-1/2} B_{0a}$ ($a = 1, 2, 3$) and $\mathbf{n}^2 = n_1^2 + n_2^2 + n_3^2$. Applying Lemma 6(3) with $\theta_L = 0$ and $\psi_L = \Omega$ ($\delta_L = 0$) gives $\liminf_{L\to\infty} \langle \Omega, (n_1^2 + n_2^2)\Omega\rangle \ge \frac23 \widetilde R_S$. Since $\Omega$ is a singlet, $\langle \Omega, n_1^2 \Omega\rangle = \langle \Omega, n_2^2 \Omega\rangle = \langle \Omega, n_3^2 \Omega\rangle$, so
$$
\liminf_{L \to \infty} \langle \Omega, n_1^2 \Omega\rangle \ge \frac13 \widetilde R_S, \qquad
\liminf_{L \to \infty} \langle \Omega, \mathbf{n}^2 \Omega\rangle \ge \widetilde R_S. \tag{20}
$$

Fix an integer $p \ge 1$. For any unit vector $\omega = (\cos\vartheta, \sin\vartheta\cos\varphi, \sin\vartheta\sin\varphi) \in S^2$, the unitary $U_\omega = e^{-i\varphi S_{\mathrm{tot}}^1} e^{-i\vartheta S_{\mathrm{tot}}^3}$ satisfies $U_\omega \Omega = \Omega$ (as $S_{\mathrm{tot}}^a \Omega = 0$) and $U_\omega n_1 U_\omega^{-1} = \omega \cdot \mathbf{n}$ (since $e^{-i\vartheta S_x^3} S_x^1 e^{i\vartheta S_x^3} = \cos\vartheta\,S_x^1 + \sin\vartheta\,S_x^2$ and $e^{-i\varphi S_x^1} S_x^2 e^{i\varphi S_x^1} = \cos\varphi\,S_x^2 + \sin\varphi\,S_x^3$). Averaging $\langle \Omega, n_1^{2p}\Omega\rangle = \langle \Omega, (\omega \cdot \mathbf{n})^{2p}\Omega\rangle$ against the normalized surface measure $\sigma$ on $S^2$ yields
$$
\langle \Omega, n_1^{2p}\Omega\rangle = \sum_{a_1, \dots, a_{2p} \in \{1,2,3\}} \left(\int_{S^2} \omega_{a_1}\cdots \omega_{a_{2p}}\,d\sigma(\omega)\right) \langle \Omega, n_{a_1}\cdots n_{a_{2p}}\Omega\rangle.
$$
For commuting real variables $y = (y_1, y_2, y_3) \in \mathbb{R}^3$, orthogonal invariance of $\sigma$ gives $\int_{S^2} (\omega \cdot y)^{2p}\,d\sigma(\omega) = |y|^{2p} \cdot \frac12 \int_{-1}^1 t^{2p}\,dt = \frac{1}{2p+1}(y_1^2 + y_2^2 + y_3^2)^p$, so the two polynomials have identical coefficients of every sorted monomial $y_1^{q_1} y_2^{q_2} y_3^{q_3}$. Now $\|n_a\| \le S$ and $[n_a, n_b] = i N^{-2}\sum_x \sum_c \varepsilon_{abc} S_x^c$ obeys $\|[n_a, n_b]\| \le S/N$. Sorting any product of $2p$ operators from $\{n_1, n_2, n_3\}$ into the order $n_1^{q_1} n_2^{q_2} n_3^{q_3}$ uses at most $\binom{2p}{2}$ adjacent swaps, each changing the operator in norm by at most $S^{2p-2} (S/N) = S^{2p-1}/N$. Sorting both $\int_{S^2} (\omega \cdot \mathbf{n})^{2p}\,d\sigma(\omega)$ (at most $3^{2p}$ terms, each with $|\int \omega_{a_1}\cdots \omega_{a_{2p}}\,d\sigma| \le 1$) and $\frac{1}{2p+1}(\mathbf{n}^2)^p$ ($3^p$ terms) therefore gives
$$
\langle \Omega, n_1^{2p}\Omega\rangle = \frac{\langle \Omega, (\mathbf{n}^2)^p \Omega\rangle}{2p + 1} + O_{p, S}(N^{-1}) \ge \frac{\langle \Omega, \mathbf{n}^2 \Omega\rangle^p}{2p + 1} + O_{p, S}(N^{-1}),
$$
where the inequality is Jensen's inequality for the convex function $x \mapsto x^p$ on $[0, \infty)$ applied to the spectral probability measure of $\mathbf{n}^2 \ge 0$ in $\Omega$. By (20), $\liminf_{L\to\infty} \langle \Omega, n_1^{2p}\Omega\rangle \ge \widetilde R_S^p / (2p+1) > 0$.

For all sufficiently large even $L$, $\langle \Omega, n_1^{2p}\Omega\rangle > 0$; define $r_L = \langle \Omega, n_1^{2p+2}\Omega\rangle / \langle \Omega, n_1^{2p}\Omega\rangle$. Applying Jensen's inequality to the convex function $x \mapsto x^{(p+1)/p}$ on $[0, \infty)$ for the spectral measure of $n_1^{2p} \ge 0$ in $\Omega$ gives $\langle \Omega, n_1^{2p+2}\Omega\rangle \ge \langle \Omega, n_1^{2p}\Omega\rangle^{1 + 1/p}$, so $r_L \ge \langle \Omega, n_1^{2p}\Omega\rangle^{1/p}$ and hence
$$
\liminf_{L \to \infty} r_L \ge \frac{\widetilde R_S}{(2p+1)^{1/p}} > 0.
$$
For $U_3 = e^{-i\pi S_{\mathrm{tot}}^3}$, we have $U_3 \Omega = \Omega$ and $U_3 n_1 U_3^{-1} = -n_1$, so $\langle \Omega, n_1^{2q+1}\Omega\rangle = 0$ for every integer $q \ge 0$. Set $Q = n_1^p (I + n_1/\sqrt{r_L})$ (self-adjoint) and $\tilde\zeta = Q\Omega$. Then
$$
\|\tilde\zeta\|^2 = \langle \Omega, n_1^{2p}\Omega\rangle + \frac{\langle \Omega, n_1^{2p+2}\Omega\rangle}{r_L} = 2\langle \Omega, n_1^{2p}\Omega\rangle > 0,
$$
and the normalized vector $\zeta = \tilde\zeta / \|\tilde\zeta\|$ satisfies
$$
\langle \zeta, n_1 \zeta\rangle = \frac{(2/\sqrt{r_L})\langle \Omega, n_1^{2p+2}\Omega\rangle}{2\langle \Omega, n_1^{2p}\Omega\rangle} = \sqrt{r_L}.
$$
Since $(H_0 - E_0 I)\Omega = 0$, $\langle \tilde\zeta, (H_0 - E_0 I)\tilde\zeta\rangle = \frac12 \langle \Omega, [Q, [H_0, Q]]\Omega\rangle$. By (11) with $u_x = u_y = N^{-1}$, for each bond $e = (x, y) \in \mathcal{E}$ we have $\|[n_1, [\mathbf{S}_x \cdot \mathbf{S}_y, n_1]]\| \le 4 N^{-2} (2 S^2) = 8 S^2 N^{-2}$, so summing over $3N$ bonds gives $\|[n_1, [H_0, n_1]]\| \le 24 S^2 N^{-1}$. By the Leibniz rule (as powers of $n_1$ commute with $n_1$), for any integers $j, k \ge 1$,
$$
[n_1^j, [H_0, n_1^k]] = \sum_{s=0}^{k-1}\sum_{q=0}^{j-1} n_1^{s+q} [n_1, [H_0, n_1]] n_1^{j+k-2-s-q},
$$
which has norm at most $24 j k S^{j+k} N^{-1}$. Since $r_L$ and $\|\tilde\zeta\|^2$ are bounded away from $0$ as $L \to \infty$, we get $\langle \zeta, (H_0 - E_0 I)\zeta\rangle = O_{p, S}(N^{-1})$.

Now fix $\alpha \in [0, \pi/2]$ and cant $\zeta$ by the staggered unitary $V(\alpha) = \exp\bigl(i\alpha \sum_{x \in \Lambda_L} \epsilon_x S_x^2\bigr)$, putting $\zeta_\alpha = V(\alpha)\zeta$. Using $-i[S^2, S^3] = S^1$ and $-i[S^2, S^1] = -S^3$, we have
$$
V(\alpha)^{-1} S_x^1 V(\alpha) = \cos\alpha\,S_x^1 - \epsilon_x \sin\alpha\,S_x^3, \quad
V(\alpha)^{-1} S_x^2 V(\alpha) = S_x^2, \quad
V(\alpha)^{-1} S_x^3 V(\alpha) = \cos\alpha\,S_x^3 + \sin\alpha\,M_x^1.
$$
For every bond $(x, y) \in \mathcal{E}$, since $\epsilon_y = -\epsilon_x$, direct expansion gives
$$
V(\alpha)^{-1}(\mathbf{S}_x \cdot \mathbf{S}_y)V(\alpha) - \mathbf{S}_x \cdot \mathbf{S}_y = (\cos 2\alpha - 1)(S_x^1 S_y^1 + S_x^3 S_y^3) + \sin 2\alpha\,\epsilon_x (S_x^1 S_y^3 - S_x^3 S_y^1).
$$
Let $U_1 = e^{-i\pi S_{\mathrm{tot}}^1}$. Then $U_1 \Omega = \Omega$ and $U_1 n_1 U_1^{-1} = n_1$, so $U_1 \zeta = \zeta$. Because $U_1 S_x^1 U_1^{-1} = S_x^1$ and $U_1 S_x^3 U_1^{-1} = -S_x^3$, both $\langle \zeta, S_x^3 \zeta\rangle = 0$ and $\langle \zeta, (S_x^1 S_y^3 - S_x^3 S_y^1)\zeta\rangle = 0$. Moreover, by Cauchy–Schwarz and AM–GM,
$$
|\langle \zeta, (S_x^1 S_y^1 + S_x^3 S_y^3)\zeta\rangle|
\le \|S_x^1\zeta\|\,\|S_y^1\zeta\| + \|S_x^3\zeta\|\,\|S_y^3\zeta\|
\le \frac12 \bigl\langle \zeta, \bigl((S_x^1)^2 + (S_x^3)^2 + (S_y^1)^2 + (S_y^3)^2\bigr)\zeta\bigr\rangle
\le S(S+1),
$$
since $(S_z^1)^2 + (S_z^3)^2 = S(S+1)I - (S_z^2)^2 \le S(S+1)I$. As $\cos 2\alpha - 1 = -2\sin^2\alpha$ and $|\mathcal{E}| = 3N$,
$$
\frac{E_L(0, h) - E_0}{N} \le \frac{\langle \zeta_\alpha, H_L(0, h)\zeta_\alpha\rangle - E_0}{N} \le O_{p, S}(N^{-2}) + 6 S(S+1)\sin^2\alpha - h\sin\alpha\,\sqrt{r_L}.
$$
Taking $\limsup_{L\to\infty}$ (using $h\sin\alpha \ge 0$) gives $e_0(S, h) - e_0(S, 0) \le 6 S(S+1)\sin^2\alpha - h\sin\alpha\sqrt{\widetilde R_S / (2p+1)^{1/p}}$. Letting $p \to \infty$ (since $(2p+1)^{1/p} \to 1$) gives
$$
e_0(S, h) - e_0(S, 0) \le 6 S(S+1)\sin^2\alpha - h\sin\alpha\sqrt{\widetilde R_S}.
$$
For every $0 < h \le 12 S(S+1)/\sqrt{\widetilde R_S}$, choose $\alpha \in (0, \pi/2]$ with $\sin\alpha = \frac{h\sqrt{\widetilde R_S}}{12 S(S+1)}$ to obtain $e_0(S, h) - e_0(S, 0) \le -\frac{h^2 \widetilde R_S}{24 S(S+1)}$, i.e. $X_S(h) \ge \frac{\widetilde R_S}{12 S(S+1)} > \frac{R_S}{12 S(S+1)} = \frac{S - 7/15}{12(S+1)} > 0$. This proves (2) and completes Theorem 1. $\square$

---

## 6. Entropy from local rotations: proof of Theorem 2

We first prove a uniform zero-temperature variance estimate for local averages of $M_x^a$ in the singlet $\Omega$, and then give a self-contained proof of the projective Holevo bound and Gibbs variational principle.

**Lemma 7 (Local variance bound).** *Let $S \in \{\frac12, 1, \frac32, \dots\}$, let $L \ge 4$ be even, let $\ell \ge 1$ be an integer, and let $a \in \{1, 2, 3\}$. For any $g : \Lambda_L \to \mathbb{R}$ supported on at most $\ell^3$ sites with $|g_x| \le \ell^{-3}$ for all $x$, write $M^a(g) = \sum_{x \in \Lambda_L} g_x M_x^a$ and $\bar g = \sum_{x \in \Lambda_L} g_x$. Then*
$$
\|(M^a(g) - \bar g n_a)\Omega\|^2 \le \frac{4S}{\ell^2}. \tag{21}
$$
*If $g' : \Lambda_L \to \mathbb{R}$ obeys the same assumptions, then $\bigl|\langle \Omega, M^a(g) M^a(g')\Omega\rangle - \bar g \bar g' \langle \Omega, n_a^2\Omega\rangle\bigr| \le \frac{4S}{\ell^2}$.*

*Proof.* For $k \in \Lambda_L^*$, define $\hat M_k^a = N^{-1/2}\sum_x e^{-ik\cdot x} M_x^a$ and $\hat g_k = N^{-1/2}\sum_x e^{ik\cdot x} g_x$. Then $M^a(g) = \sum_{k \in \Lambda_L^*} \hat g_k \hat M_k^a$ and $\hat g_0 \hat M_0^a = \bar g n_a$. For any $z \in \Lambda_L$, the lattice-translation unitary $T_z$ commutes with $H_0$, so $T_z \Omega = e^{i\alpha_z}\Omega$ by simplicity of $E_0$, and $T_z M_x^a T_z^{-1} = \epsilon_x S_{x+z}^a = \epsilon_z M_{x+z}^a$. Since $\epsilon_z^2 = 1$, $\langle \Omega, M_{x+z}^a M_{y+z}^a \Omega\rangle = \langle \Omega, M_x^a M_y^a \Omega\rangle$ depends only on $x - y$. Consequently, $\langle \hat M_k^a \Omega, \hat M_{k'}^a \Omega\rangle = 0$ whenever $k \ne k'$, so
$$
\|(M^a(g) - \bar g n_a)\Omega\|^2 = \sum_{k \in \Lambda_L^* \setminus \{0\}} |\hat g_k|^2 \|\hat M_k^a \Omega\|^2.
$$

Fix $k \in \Lambda_L^* \setminus \{0\}$ and write $c_k(x) = N^{-1/2}\cos(k\cdot x)$, $s_k(x) = N^{-1/2}\sin(k\cdot x)$, so $\hat M_k^a = M^a(c_k) - i M^a(s_k)$ and $\|c_k\|_2^2 + \|s_k\|_2^2 = 1$. Because $M^a(c_k)$ and $M^a(s_k)$ are commuting self-adjoint operators, $\langle M^a(c_k)\Omega, M^a(s_k)\Omega\rangle$ is real, hence $\|\hat M_k^a \Omega\|^2 = \|M^a(c_k)\Omega\|^2 + \|M^a(s_k)\Omega\|^2$. For any real unit eigenvector $u$ of $-\Delta$ with eigenvalue $\lambda(k) > 0$, (5) with $R = I$ and $\tilde g_x = t u(x) e_a$ (which satisfies $K_I \tilde g = \lambda(k)\tilde g$, so $\tilde g \in \operatorname{ran} K_I$ and $K_I^+ \tilde g = \lambda(k)^{-1}\tilde g$) gives $H_0 - E_0 I \ge t M^a(u) - \frac{t^2}{2\lambda(k)} I$ for all $t \in \mathbb{R}$. Since $(H_0 - E_0 I)\Omega = 0$, (11), the symmetry $\langle \Omega, -S_x^b S_y^b \Omega\rangle = -E_0/(9N)$, and (7) (noting $3S^2 + S/2 \le 4S^2$ for $S \ge \frac12$) yield
$$
\langle M^a(u)\Omega, (H_0 - E_0 I) M^a(u)\Omega\rangle
= \frac12 \sum_{(x,y) \in \mathcal{E}} (u_x + u_y)^2 \Bigl(-\frac{2 E_0}{9N}\Bigr)
\le \frac12 \cdot \frac{8}{9} S^2 \sum_{(x,y) \in \mathcal{E}} 2(u_x^2 + u_y^2)
= \frac{16}{3} S^2,
$$
because each site belongs to $6$ bonds and $\sum_x u_x^2 = 1$. Applying (10) with $\delta' = 0$ gives $\|M^a(u)\Omega\|^2 \le \sqrt{\frac{8}{3\lambda(k)}}\,S \le \frac{2S}{\sqrt{\lambda(k)}}$ (as $\frac83 < 4$). Applying this to $c_k/\|c_k\|_2$ and $s_k/\|s_k\|_2$ (whenever nonzero) gives $\|\hat M_k^a \Omega\|^2 \le (\|c_k\|_2^2 + \|s_k\|_2^2)\frac{2S}{\sqrt{\lambda(k)}} = \frac{2S}{\sqrt{\lambda(k)}}$.

Now split the sum over $k \ne 0$ at $|k| = 1/\ell$. By hypothesis, $|\hat g_k| \le N^{-1/2}\sum_x |g_x| \le N^{-1/2}$ and, by Parseval, $\sum_k |\hat g_k|^2 = \sum_x g_x^2 \le \ell^3 \cdot \ell^{-6} = \ell^{-3}$. For $|k| > 1/\ell$, Lemma 4 gives $\lambda(k)^{-1/2} \le \frac{\pi}{2|k|} < \frac{\pi}{2}\ell$. Together with (6) at $r = 1/\ell$ and $3 < \pi < \frac{22}{7}$,
$$
\|(M^a(g) - \bar g n_a)\Omega\|^2
\le 2S \cdot \frac{1}{N}\sum_{0 < |k| \le 1/\ell} \frac{1}{\sqrt{\lambda(k)}} + 2S \cdot \frac{\pi\ell}{2} \sum_{|k| > 1/\ell} |\hat g_k|^2
\le \left(\frac{13}{4\pi^2} + \pi\right)\frac{S}{\ell^2}
< \left(\frac{13}{36} + \frac{22}{7}\right)\frac{S}{\ell^2} = \frac{883}{252}\,\frac{S}{\ell^2} < \frac{4S}{\ell^2}.
$$
This proves (21). For the second claim, since $(M^a(g) - \bar g n_a)\Omega$ and $(M^a(g') - \bar g' n_a)\Omega$ are both orthogonal to $n_a \Omega = N^{-1/2}\hat M_0^a \Omega$ and $M^a(g)$ is self-adjoint,
$$
\langle \Omega, M^a(g) M^a(g')\Omega\rangle - \bar g \bar g' \langle \Omega, n_a^2\Omega\rangle = \langle (M^a(g) - \bar g n_a)\Omega, (M^a(g') - \bar g' n_a)\Omega\rangle,
$$
whose modulus is at most $4S/\ell^2$ by Cauchy–Schwarz and (21). $\square$

For a density matrix $\Gamma$ on a finite-dimensional Hilbert space $\mathcal{K}$ of dimension $M$, write $S_{\mathrm{vN}}(\Gamma) = -\operatorname{Tr}(\Gamma \ln \Gamma)$ (in nats, with $0\ln 0 = 0$). For finite-valued random variables $U, V$, write $H(U) = -\sum_u \mathbb{P}(U=u)\ln\mathbb{P}(U=u)$, $H(U \mid V) = \sum_{v : \mathbb{P}(V=v)>0} \mathbb{P}(V=v) H(U \mid V=v)$, and $I(U; V) = H(U) - H(U \mid V) = H(V) - H(V \mid U)$.

**Lemma 8 (Projective Holevo bound and Gibbs variational principle).** *Let $\mathcal{K}$ be a Hilbert space of finite dimension $M \ge 1$.*
1. *Let $\{|\psi_\varepsilon\rangle\}_{\varepsilon \in \Sigma}$ be a finite family of unit vectors in $\mathcal{K}$ with probability weights $\pi_\varepsilon \ge 0$ ($\sum_\varepsilon \pi_\varepsilon = 1$), and put $\Gamma = \sum_{\varepsilon \in \Sigma} \pi_\varepsilon |\psi_\varepsilon\rangle\langle\psi_\varepsilon|$. Let $\{P_d\}_{d \in \mathcal{D}}$ be a finite family of nonzero mutually orthogonal projections on $\mathcal{K}$ with $\sum_{d \in \mathcal{D}} P_d = I$. Define a random pair $(E, O) \in \Sigma \times \mathcal{D}$ by $\mathbb{P}(E = \varepsilon, O = d) = \pi_\varepsilon \langle \psi_\varepsilon, P_d \psi_\varepsilon\rangle$. Then $I(E; O) \le S_{\mathrm{vN}}(\Gamma)$.*
2. *For any self-adjoint operator $H_0$ on $\mathcal{K}$, any $\beta > 0$, and any density matrix $\Gamma$ on $\mathcal{K}$, $-\frac{1}{\beta}\ln\operatorname{Tr} e^{-\beta H_0} \le \operatorname{Tr}(\Gamma H_0) - \frac{1}{\beta} S_{\mathrm{vN}}(\Gamma)$.*

*Proof.* **Part 1.** Put $r_d = \operatorname{Tr} P_d \ge 1$, let $\mathcal{A} = \operatorname{span}\{P_d : d \in \mathcal{D}\} \subset \mathcal{L}(\mathcal{K})$ (a commutative $*$-subalgebra containing $I$), and define $\Pi(X) = \sum_{d \in \mathcal{D}} \frac{\operatorname{Tr}(P_d X)}{r_d} P_d$. For all $X \in \mathcal{L}(\mathcal{K})$ and $Z = \sum_d z_d P_d \in \mathcal{A}$, $\operatorname{Tr}(\Pi(X) Z) = \sum_d z_d \operatorname{Tr}(P_d X) = \operatorname{Tr}(X Z)$. Equip $\mathcal{L}(\mathcal{K})$ (and $\mathcal{A}$) with the Hilbert–Schmidt inner product $\langle X, Y\rangle_{\mathrm{HS}} = \operatorname{Tr}(X^* Y)$.

Let $\rho, \sigma \in \mathcal{L}(\mathcal{K})$ be strictly positive density matrices, with $p_d = \operatorname{Tr}(P_d \rho) > 0$ and $q_d = \operatorname{Tr}(P_d \sigma) > 0$, so $\Pi(\rho), \Pi(\sigma) \in \mathcal{A}$ are strictly positive. Define $\Delta(X) = \sigma X \rho^{-1}$ on $\mathcal{L}(\mathcal{K})$ and $\Delta_{\Pi}(Y) = \Pi(\sigma) Y \Pi(\rho)^{-1}$ on $\mathcal{A}$. In eigenbases of $\sigma$ (eigenvalues $\sigma_i$) and $\rho$ (eigenvalues $\rho_j$), $\Delta(|u_i\rangle\langle v_j|) = (\sigma_i/\rho_j)|u_i\rangle\langle v_j|$, so $\Delta$ is strictly positive self-adjoint and $(-\ln\Delta)(X) = -(\ln\sigma)X + X(\ln\rho)$. Hence $\langle \rho^{1/2}, (-\ln\Delta)\rho^{1/2}\rangle_{\mathrm{HS}} = \operatorname{Tr}(\rho(\ln\rho - \ln\sigma))$. Likewise $\Delta_{\Pi}$ is strictly positive self-adjoint on $\mathcal{A}$ with $\Delta_{\Pi}(P_d) = (q_d/p_d) P_d$, and $\langle \Pi(\rho)^{1/2}, (-\ln\Delta_{\Pi})\Pi(\rho)^{1/2}\rangle_{\mathrm{HS}} = \sum_d r_d \frac{p_d}{r_d}\ln\frac{p_d}{q_d} = \sum_d p_d \ln\frac{p_d}{q_d}$.

Define $V : \mathcal{A} \to \mathcal{L}(\mathcal{K})$ by $V(Y) = Y \Pi(\rho)^{-1/2} \rho^{1/2}$. For $Y_1, Y_2 \in \mathcal{A}$, since $\Pi(\rho)^{-1/2} Y_1^* Y_2 \Pi(\rho)^{-1/2} \in \mathcal{A}$ and $Y_2 \Pi(\rho)^{-1} Y_1^* \in \mathcal{A}$ and $\mathcal{A}$ is commutative, cyclicity of the trace gives
$$
\langle V Y_1, V Y_2\rangle_{\mathrm{HS}} = \operatorname{Tr}\bigl(\rho\,\Pi(\rho)^{-1/2} Y_1^* Y_2 \Pi(\rho)^{-1/2}\bigr) = \operatorname{Tr}\bigl(\Pi(\rho)\,\Pi(\rho)^{-1/2} Y_1^* Y_2 \Pi(\rho)^{-1/2}\bigr) = \langle Y_1, Y_2\rangle_{\mathrm{HS}},
$$
$$
\langle V Y_1, \Delta V Y_2\rangle_{\mathrm{HS}} = \operatorname{Tr}\bigl(\sigma\, Y_2 \Pi(\rho)^{-1} Y_1^*\bigr) = \operatorname{Tr}\bigl(\Pi(\sigma)\, Y_2 \Pi(\rho)^{-1} Y_1^*\bigr) = \langle Y_1, \Delta_{\Pi} Y_2\rangle_{\mathrm{HS}}.
$$
Thus $V^* V = I_{\mathcal{A}}$ and $V^* \Delta V = \Delta_{\Pi}$. For any strictly positive operator $A$ on $\mathcal{L}(\mathcal{K})$, $V^* A V$ is strictly positive (since $V$ is an isometry), and for any $z \in \mathcal{A}$, setting $w = (V^* A V)^{-1} z$ in $0 \le \|A^{1/2} V w - A^{-1/2} V z\|_{\mathrm{HS}}^2 = \langle w, V^* A V w\rangle_{\mathrm{HS}} - 2\operatorname{Re}\langle w, z\rangle_{\mathrm{HS}} + \langle z, V^* A^{-1} V z\rangle_{\mathrm{HS}}$ shows $(V^* A V)^{-1} \le V^* A^{-1} V$. Applying this to $A = \Delta + s I$ ($s > 0$), subtracting $(1+s)^{-1} I_{\mathcal{A}} = V^* (1+s)^{-1} I V$, and integrating over $s \in (0, \infty)$ using $-\ln x = \int_0^\infty \bigl(\frac{1}{x+s} - \frac{1}{1+s}\bigr)\,ds$ (valid for all $x > 0$, applied to the finite spectral decompositions of $\Delta_{\Pi}$ and $\Delta$) yields $-\ln \Delta_{\Pi} \le V^*(-\ln\Delta)V$. Evaluating on $Y = \Pi(\rho)^{1/2}$ (so $V Y = \rho^{1/2}$) gives $\sum_d p_d \ln(p_d/q_d) \le \operatorname{Tr}(\rho(\ln\rho - \ln\sigma))$.

Now, for $\eta \in (0, 1)$, set $\rho_\varepsilon^{(\eta)} = (1-\eta)|\psi_\varepsilon\rangle\langle\psi_\varepsilon| + \frac{\eta}{M} I > 0$ and $\Gamma^{(\eta)} = \sum_\varepsilon \pi_\varepsilon \rho_\varepsilon^{(\eta)} = (1-\eta)\Gamma + \frac{\eta}{M} I > 0$, with $p_{d|\varepsilon}^{(\eta)} = \operatorname{Tr}(P_d \rho_\varepsilon^{(\eta)})$ and $q_d^{(\eta)} = \operatorname{Tr}(P_d \Gamma^{(\eta)}) = \sum_\varepsilon \pi_\varepsilon p_{d|\varepsilon}^{(\eta)}$. Averaging the inequality for $(\rho_\varepsilon^{(\eta)}, \Gamma^{(\eta)})$ against $\pi_\varepsilon$ gives
$$
\sum_{d \in \mathcal{D}} \bigl(-q_d^{(\eta)}\ln q_d^{(\eta)}\bigr) - \sum_{\varepsilon \in \Sigma} \pi_\varepsilon \sum_{d \in \mathcal{D}} \bigl(-p_{d|\varepsilon}^{(\eta)}\ln p_{d|\varepsilon}^{(\eta)}\bigr)
\le S_{\mathrm{vN}}(\Gamma^{(\eta)}) - \sum_{\varepsilon \in \Sigma} \pi_\varepsilon S_{\mathrm{vN}}(\rho_\varepsilon^{(\eta)}).
$$
Letting $\eta \downarrow 0$ by continuity of $x \mapsto -x\ln x$ on $[0, 1]$ (since the eigenvalues of $\Gamma^{(\eta)}$ and $\rho_\varepsilon^{(\eta)}$ are affine in $\eta$, and $S_{\mathrm{vN}}(|\psi_\varepsilon\rangle\langle\psi_\varepsilon|) = 0$) gives $H(O) - H(O \mid E) \le S_{\mathrm{vN}}(\Gamma)$.

**Part 2.** Put $Z_\beta = \operatorname{Tr} e^{-\beta H_0}$ and $\rho_\beta = e^{-\beta H_0}/Z_\beta$. Write spectral decompositions $\Gamma = \sum_r \lambda_r |u_r\rangle\langle u_r|$ ($\lambda_r \ge 0$, $\sum_r \lambda_r = 1$) and $\rho_\beta = \sum_s \mu_s |v_s\rangle\langle v_s|$ ($\mu_s > 0$). For each $r$ with $\lambda_r > 0$, using $\ln t \le t - 1$ for $t > 0$ and $\sum_s |\langle u_r, v_s\rangle|^2 = 1$,
$$
\langle u_r, (\ln\rho_\beta) u_r\rangle - \ln\lambda_r = \sum_s |\langle u_r, v_s\rangle|^2 \ln\frac{\mu_s}{\lambda_r} \le \sum_s |\langle u_r, v_s\rangle|^2 \left(\frac{\mu_s}{\lambda_r} - 1\right) = \frac{\langle u_r, \rho_\beta u_r\rangle}{\lambda_r} - 1.
$$
Multiplying by $\lambda_r$ and summing over $r$ with $\lambda_r > 0$ gives $\operatorname{Tr}(\Gamma \ln\rho_\beta) + S_{\mathrm{vN}}(\Gamma) \le \sum_{r : \lambda_r > 0} \langle u_r, \rho_\beta u_r\rangle - 1 \le \operatorname{Tr}\rho_\beta - 1 = 0$. Since $\ln\rho_\beta = -\beta H_0 - (\ln Z_\beta) I$, dividing by $\beta$ yields the claim. $\square$

*Proof of Theorem 2.* Fix $S \in \{\frac12, 1, \frac32, \dots\}$ and an integer $\ell \ge \ell_0 := 120$. Consider even side lengths $L = 2 m \ell$ ($m \ge 1$), and partition $\Lambda_L$ into $K = (L/\ell)^3 = N/\ell^3$ disjoint cubes $Q_1, \dots, Q_K$ of side $\ell$. On each cube $Q_i$, in local coordinates $y = (y_1, y_2, y_3) \in \{1, \dots, \ell\}^3$ (identifying $Q_i$ with $x^{(i)} + \{1, \dots, \ell\}^3$), define
$$
u_i(x) = \sin\!\left(\frac{2\pi y_1}{\ell + 1}\right)\sin\!\left(\frac{\pi y_2}{\ell + 1}\right)\sin\!\left(\frac{\pi y_3}{\ell + 1}\right).
$$
Then $|u_i(x)| \le 1$, and $u_i$ is odd under the reflection $y_1 \mapsto \ell + 1 - y_1$. For $q \in \{1, 2\}$, since $\ell + 1 \ge 121 > q$, we have $e^{2\pi i q/(\ell+1)} \ne 1$ and $(e^{2\pi i q/(\ell+1)})^{\ell+1} = 1$, so
$$
\sum_{r=1}^\ell \sin^2\!\left(\frac{q\pi r}{\ell + 1}\right) = \sum_{r=0}^\ell \frac{1 - \cos\bigl(\frac{2\pi q r}{\ell+1}\bigr)}{2} = \frac{\ell + 1}{2}.
$$
Hence $\ell^{-3}\sum_{x \in Q_i} u_i(x)^2 = \bigl(\frac{\ell+1}{2\ell}\bigr)^3 > \frac18$.

Put $t = \frac{1}{\sqrt{S}\,\ell}$. Since $S \ge \frac12$ and $\ell \ge 120$, $t^2 \le \frac{2}{120^2} < \frac{1}{16}$, so $0 < t < \frac14$. For each sign vector $\varepsilon = (\varepsilon_1, \dots, \varepsilon_K) \in \{-1, +1\}^K$, define $\varphi_\varepsilon(x) = \varepsilon_i t u_i(x)$ for $x \in Q_i$, set $U_\varepsilon = \exp\bigl(-i\sum_{x \in \Lambda_L} \varphi_\varepsilon(x) S_x^3\bigr)$ and $\psi_\varepsilon = U_\varepsilon \Omega$, and form the equal mixture $\Gamma = 2^{-K}\sum_{\varepsilon \in \{-1,+1\}^K} |\psi_\varepsilon\rangle\langle\psi_\varepsilon|$.

Using $i[S^3, S^1] = -S^2$ and $i[S^3, S^2] = S^1$, we have for every $x \in \Lambda_L$:
$$
U_\varepsilon^{-1} S_x^1 U_\varepsilon = \cos\varphi_\varepsilon(x)\,S_x^1 - \sin\varphi_\varepsilon(x)\,S_x^2, \quad
U_\varepsilon^{-1} S_x^2 U_\varepsilon = \cos\varphi_\varepsilon(x)\,S_x^2 + \sin\varphi_\varepsilon(x)\,S_x^1, \quad
U_\varepsilon^{-1} S_x^3 U_\varepsilon = S_x^3.
$$
Thus on each bond $(x, y) \in \mathcal{E}$, with $\Delta_{xy} = \varphi_\varepsilon(x) - \varphi_\varepsilon(y)$,
$$
U_\varepsilon^{-1}(\mathbf{S}_x \cdot \mathbf{S}_y) U_\varepsilon - \mathbf{S}_x \cdot \mathbf{S}_y = (\cos\Delta_{xy} - 1)(S_x^1 S_y^1 + S_x^2 S_y^2) + \sin\Delta_{xy}\,(S_x^1 S_y^2 - S_x^2 S_y^1).
$$
Under $U_1 = e^{-i\pi S_{\mathrm{tot}}^1}$, $U_1 \Omega = \Omega$ and $S_x^1 S_y^2 - S_x^2 S_y^1$ changes sign, so its expectation in $\Omega$ vanishes. Also $1 - \cos\Delta_{xy} \le \frac12 \Delta_{xy}^2$ and $\langle \Omega, -(S_x^1 S_y^1 + S_x^2 S_y^2)\Omega\rangle = -\frac{2E_0}{9N} \le \frac89 S^2$ (by (7) and $S \ge \frac12$). Assign each bond $(x, x+e_j) \in \mathcal{E}$ to the cube $Q_i$ containing $x$. Using $|\sin\alpha - \sin\alpha'| \le |\alpha - \alpha'|$, $|\sin(q\pi\ell/(\ell+1))| = \sin(q\pi/(\ell+1))$ for $q \in \{1, 2\}$, and $|\sin\alpha| \le |\alpha|$:
- For $j = 1$: the $\ell^2(\ell - 1)$ internal bonds ($1 \le y_1 \le \ell - 1$) satisfy $|\Delta_{x, x+e_1}| \le \frac{2\pi t}{\ell+1}$, and the $\ell^2$ boundary bonds ($y_1 = \ell$, so $x+e_1$ has first local coordinate $1$ in the adjacent cube) satisfy $|\Delta_{x, x+e_1}| \le t(|u_i(x)| + |u_{i'}(x+e_1)|) \le \frac{4\pi t}{\ell+1}$.
- For each $j \in \{2, 3\}$: the $\ell^2(\ell - 1)$ internal bonds satisfy $|\Delta_{x, x+e_j}| \le \frac{\pi t}{\ell+1}$, and the $\ell^2$ boundary bonds satisfy $|\Delta_{x, x+e_j}| \le \frac{2\pi t}{\ell+1}$.

Summing over all $K$ cubes, and using $\ell \ge 120$ and $\pi^2 < (22/7)^2 = 484/49 < 10$,
$$
\sum_{(x,y) \in \mathcal{E}} \Delta_{xy}^2
\le K \frac{\pi^2 t^2 \ell^2}{(\ell+1)^2}\bigl[4(\ell-1) + 16 + 2(\ell-1) + 8\bigr]
\le K \pi^2 t^2 \ell \Bigl(6 + \frac{18}{\ell}\Bigr)
< K \cdot 10 \cdot \frac{25}{4}\, t^2 \ell,
$$
since $6 + \frac{18}{120} = \frac{123}{20} < \frac{25}{4}$. Because $S^2 t^2 \ell = S/\ell$ and $\frac12 \cdot \frac89 \cdot 10 \cdot \frac{25}{4} = \frac{250}{9} < 30$, every $\varepsilon$ satisfies $\langle \psi_\varepsilon, (H_0 - E_0 I)\psi_\varepsilon\rangle \le 30 K S / \ell$, and hence
$$
\operatorname{Tr}\bigl(\Gamma(H_0 - E_0 I)\bigr) \le \frac{30 K S}{\ell}. \tag{22}
$$

To bound $S_{\mathrm{vN}}(\Gamma)$ from below, define on each cube $Q_i$ the self-adjoint operators
$$
X^{(i)} = \frac{1}{\ell^3}\sum_{x \in Q_i} u_i(x) M_x^2, \qquad
Y^{(i)} = \frac{1}{\ell^3}\sum_{x \in Q_i} M_x^1, \qquad
\widehat D^{(i)} = \frac12\bigl(X^{(i)} Y^{(i)} + Y^{(i)} X^{(i)}\bigr).
$$
Since $Q_1, \dots, Q_K$ are pairwise disjoint, $\widehat D^{(i)}$ acts only on $\mathcal{H}_{Q_i} = \bigotimes_{x \in Q_i} \mathbb{C}^{2S+1}$. Let $\widehat D^{(i)} = \sum_{d_i \in \operatorname{spec}\widehat D^{(i)}} d_i P_{d_i}^{(i)}$ be its spectral decomposition on $\mathcal{H}_{Q_i}$, and form the nonzero mutually orthogonal joint spectral projections $P_d = \bigotimes_{i=1}^K P_{d_i}^{(i)}$ for $d = (d_1, \dots, d_K) \in \prod_{i=1}^K \operatorname{spec}\widehat D^{(i)}$. Let $(E, O)$ with $E = (E_1, \dots, E_K)$ and $O = (O_1, \dots, O_K)$ be the random pair from Lemma 8(1) with uniform weights $\pi_\varepsilon = 2^{-K}$. Thus $E_1, \dots, E_K$ are independent uniform random signs in $\{-1, +1\}$, and summing out $d_j$ ($j \ne i$) gives $\mathbb{P}(O_i = d_i \mid E = \varepsilon) = \langle \psi_\varepsilon, (P_{d_i}^{(i)} \otimes I_{\Lambda_L \setminus Q_i})\psi_\varepsilon\rangle$, so $\mathbb{E}[O_i \mid E = \varepsilon] = \langle \psi_\varepsilon, \widehat D^{(i)}\psi_\varepsilon\rangle$ and $\mathbb{E}[O_i^2 \mid E = \varepsilon] = \|\widehat D^{(i)}\psi_\varepsilon\|^2$.

Fix $i \in \{1, \dots, K\}$. Because $U_\varepsilon$ is a product of single-site unitaries and $\varepsilon_i \in \{-1, +1\}$, we have $U_\varepsilon^{-1} X^{(i)} U_\varepsilon = X_0 + \varepsilon_i X_1$ and $U_\varepsilon^{-1} Y^{(i)} U_\varepsilon = Y_0 - \varepsilon_i Y_1$, where (with weights supported on $Q_i$)
$$
\begin{aligned}
X_0 &= M^2(g_{X_0}), & g_{X_0}(x) &= \ell^{-3} u_i(x)\cos(t u_i(x)), &
X_1 &= t M^1(g_{X_1}), & g_{X_1}(x) &= \ell^{-3} u_i(x)\frac{\sin(t u_i(x))}{t}, \\
Y_0 &= M^1(g_{Y_0}), & g_{Y_0}(x) &= \ell^{-3} \cos(t u_i(x)), &
Y_1 &= t M^2(g_{Y_1}), & g_{Y_1}(x) &= \ell^{-3} \frac{\sin(t u_i(x))}{t}.
\end{aligned}
$$
Since $|u_i| \le 1$ and $|\sin s| \le |s|$, all four weight functions $g_{X_0}, g_{X_1}, g_{Y_0}, g_{Y_1}$ are bounded in modulus by $\ell^{-3}$ and supported on $Q_i$ ($|Q_i| = \ell^3$). Since $u_i$ is odd under $y_1 \mapsto \ell + 1 - y_1$ and $s \mapsto s\cos(ts)$, $s \mapsto \sin(ts)$ are odd, $\bar g_{X_0} = \bar g_{Y_1} = 0$. For $|s| \le t < \frac14$, we have $\cos s \ge 1 - \frac{s^2}{2} \ge \frac{31}{32}$ and $s\sin s \ge s^2(1 - \frac{s^2}{6}) \ge \frac{95}{96} s^2$ (since $\frac{d}{ds}(\sin s - s + s^3/6) = \cos s - 1 + s^2/2 \ge 0$ for $s \ge 0$). Therefore
$$
\bar g_{X_1} \ge \frac{95}{96} \cdot \frac{1}{\ell^3}\sum_{x \in Q_i} u_i(x)^2 > \frac{95}{768}, \qquad
\bar g_{Y_0} \ge \frac{31}{32}, \qquad
\bar g_{X_1} \bar g_{Y_0} > \frac{2945}{24576} > \frac{1}{9}.
$$
Using $\mathbb{E}[O_i \mid E = \varepsilon] = \operatorname{Re}\langle \Omega, (X_0 + \varepsilon_i X_1)(Y_0 - \varepsilon_i Y_1)\Omega\rangle$, $\varepsilon_i^2 = 1$, and $\mathbb{E}[E_i] = 0$,
$$
\mathbb{E}[E_i O_i] = \operatorname{Re}\langle \Omega, X_1 Y_0 \Omega\rangle - \operatorname{Re}\langle \Omega, X_0 Y_1 \Omega\rangle
= t\bigl(\langle \Omega, M^1(g_{X_1}) M^1(g_{Y_0})\Omega\rangle - \langle \Omega, M^2(g_{X_0}) M^2(g_{Y_1})\Omega\rangle\bigr),
$$
since the two operators in each product commute and are self-adjoint. By (20) and $\widetilde R_S > R_S \ge \frac{1}{15} S^2$, we have $\liminf_{L\to\infty} \langle \Omega, n_1^2 \Omega\rangle \ge \frac{1}{45} S^2 > \frac{1}{50} S^2$. Thus for all sufficiently large $m$ (depending on $S$ and $\ell$), $\langle \Omega, n_1^2 \Omega\rangle \ge \frac{1}{50} S^2$. Applying Lemma 7 to both correlations (and using $S \le 2S^2$ for $S \ge \frac12$, plus $\ell \ge 120$ so $\frac{16}{\ell^2} \le \frac{16}{14400} = \frac{1}{900}$) gives
$$
\mathbb{E}[E_i O_i] \ge t\left(\frac{1}{9} \cdot \frac{1}{50} S^2 - \frac{4S}{\ell^2} - \frac{4S}{\ell^2}\right) \ge t S^2 \left(\frac{1}{450} - \frac{16}{\ell^2}\right) \ge \frac{1}{900}\, t S^2.
$$

For the second moment, write $\widetilde X = U_\varepsilon^{-1} X^{(i)} U_\varepsilon$ and $\widetilde Y = U_\varepsilon^{-1} Y^{(i)} U_\varepsilon$, so $U_\varepsilon^{-1} \widehat D^{(i)} U_\varepsilon = \widetilde Y \widetilde X + \frac12[\widetilde X, \widetilde Y]$. We have $\|\widetilde Y\| = \|Y^{(i)}\| \le S$, $\|[\widetilde X, \widetilde Y]\| = \|[X^{(i)}, Y^{(i)}]\| = \ell^{-6}\bigl\|\sum_{x \in Q_i} u_i(x)(-i S_x^3)\bigr\| \le S \ell^{-3}$, $\|X_0 \Omega\| \le 2\sqrt{S}/\ell$ by (21) (as $\bar g_{X_0} = 0$), and $\|X_1 \Omega\| \le \|X_1\| \le t S$. Since $t S^2 = S^{3/2}/\ell$ and $\sqrt{S}\,\ell^2 \ge 120^2/\sqrt{2} > 1$,
$$
\|\widehat D^{(i)}\psi_\varepsilon\| \le S\left(\frac{2\sqrt{S}}{\ell} + t S\right) + \frac{S}{2\ell^3} = \left(3 + \frac{1}{2\sqrt{S}\,\ell^2}\right) t S^2 \le \frac{7}{2}\, t S^2.
$$
Squaring and averaging over $\varepsilon$ gives $0 < \mathbb{E}[O_i^2] \le \frac{49}{4} t^2 S^4$ (positivity follows from $\mathbb{E}[E_i O_i] > 0$).

For each $d_i$ with $\mathbb{P}(O_i = d_i) > 0$, set $\mu(d_i) = \mathbb{E}[E_i \mid O_i = d_i] \in [-1, 1]$, so $\mathbb{P}(E_i = \pm 1 \mid O_i = d_i) = \frac{1 \pm \mu(d_i)}{2}$. The function $\Phi(s) = \frac{1+s}{2}\ln(1+s) + \frac{1-s}{2}\ln(1-s)$ (continuous on $[-1, 1]$ with $0\ln 0 = 0$) satisfies $\Phi(0) = \Phi'(0) = 0$ and $\Phi''(s) = (1 - s^2)^{-1} \ge 1$ on $(-1, 1)$, hence $\Phi(s) \ge \frac12 s^2$ for all $s \in [-1, 1]$. Since $\ln 2 - H(E_i \mid O_i = d_i) = \Phi(\mu(d_i))$, taking expectations and applying Cauchy–Schwarz to $\mathbb{E}[E_i O_i] = \mathbb{E}[\mu(O_i) O_i]$ gives
$$
I(E_i; O_i) = \mathbb{E}[\Phi(\mu(O_i))] \ge \frac12 \mathbb{E}[\mu(O_i)^2] \ge \frac{(\mathbb{E}[E_i O_i])^2}{2\,\mathbb{E}[O_i^2]} \ge \frac{(1/900)^2}{2 \cdot (49/4)} = \frac{1}{19845000} > 5 \times 10^{-8} =: c_3.
$$
Because $E_1, \dots, E_K$ are independent, $H(E) = \sum_{i=1}^K H(E_i)$. By the chain rule for Shannon entropy and the fact that conditioning reduces entropy (by concavity of $x \mapsto -x\ln x$ and Jensen's inequality, $H(E_i \mid O, E_1, \dots, E_{i-1}) \le H(E_i \mid O_i)$, regardless of correlations among $O_1, \dots, O_K$),
$$
I(E; O) = H(E) - \sum_{i=1}^K H(E_i \mid O, E_1, \dots, E_{i-1}) \ge \sum_{i=1}^K \bigl(H(E_i) - H(E_i \mid O_i)\bigr) = \sum_{i=1}^K I(E_i; O_i) \ge K c_3.
$$
By Lemma 8(1), $S_{\mathrm{vN}}(\Gamma) \ge K c_3$.

For any $\beta > 0$, combining Lemma 8(2) with (22) and $K/N = \ell^{-3}$ gives, for all sufficiently large $m$,
$$
-\frac{1}{\beta N}\ln\operatorname{Tr} e^{-\beta H_0} - \frac{E_0}{N} \le \frac{1}{\ell^3}\left(\frac{30 S}{\ell} - \frac{c_3}{\beta}\right).
$$
Letting $m \to \infty$ (along the even subsequence $L = 2m\ell$) yields $f(S, \beta) - e_0(S, 0) \le \ell^{-3}\bigl(\frac{30 S}{\ell} - \frac{c_3}{\beta}\bigr)$ for every integer $\ell \ge 120$.

Finally, assume $\beta S \ge 1$, put $A = \frac{60}{c_3} = 12 \times 10^8$, and choose $\ell = \lceil A \beta S \rceil$. Then $\ell \ge A \beta S \ge 12 \times 10^8 \ge 120$, so $\frac{30 S}{\ell} \le \frac{30}{A\beta} = \frac{c_3}{2\beta}$, and also $\ell < A\beta S + 1 \le 2 A \beta S$. Therefore
$$
f(S, \beta) - e_0(S, 0) \le -\frac{c_3}{2\beta \ell^3} \le -\frac{c_3}{16 A^3 \beta^4 S^3} < -\frac{10^{-36}}{\beta^4 S^3},
$$
where the final rational inequality $\frac{5 \times 10^{-8}}{16 (12 \times 10^8)^3} = \frac{1}{55296 \times 10^{31}} > 10^{-36}$ (since $55296 < 10^5$) is checked directly (and in `verify.py`, Part A). $\square$

---

## 7. Relation to earlier work

The model, normalization, and milestones are those of Physics Commons PC-90738 [1]. The $T^4$ low-temperature pressure law $P = \frac{\pi^2}{45} T^4 [1 + O(T^4 \ln T)]$ (in units $\hbar = c = k_B = 1$) comes from the effective-Lagrangian expansion reviewed by Hofmann [2, p. 4, Eq. (6)]. The twist-field definition of $\rho_s$ and the rotational-averaging factor $3/2$ follow Sandvik [3, Section 3.5.1, Eq. (83), and p. 159]. For the three-dimensional quantum Heisenberg *ferromagnet*, the exact low-temperature free-energy asymptotics (Bloch's $T^{5/2}$ law, uniformly for $\beta S \ge S^\alpha$) were proved for all $S \ge \frac12$ by Correggi, Giuliani, and Seiringer [4, Theorem 2.1], using the explicit fully polarized ground state and the Holstein–Primakoff representation. In the antiferromagnet, the ground state is not explicit, and [1] notes that no proof of $\liminf_L L^{-3}\partial_\theta^2 E_L(0, 0) > 0$, of positivity/existence of $\rho_s$ or $\chi_\perp$, or of any of the milestones was found.

Several classical ideas from mathematical physics are used here and proved from scratch (their original papers were not opened during this work and no theorem is imported from them): the Marshall sign transformation and the Lieb–Mattis singlet argument (Lemma 5(1)); Anderson's star lower bound on the antiferromagnetic ground-state energy (Lemma 5(2)); quantum reflection positivity and Gaussian domination in the style of Dyson, Lieb, and Simon (Lemma 3, at $R = I$); the ground-state transverse-energy sum rule in the style of Kennedy, Lieb, and Shastry, which reaches $S = \frac12$ on $\mathbb{Z}^3$ (Lemma 6(3)); constructing low-energy symmetry-breaking superpositions of order $O(1/N)$ above the finite-volume singlet (in the spirit of Koma and Tasaki; Section 5); and Holevo's bound proved via Petz's relative-modular-operator argument (Lemma 8(1)).

The specific contributions of this note are:
1. Incorporating arbitrary orthogonal link rotations $R_e \in O(3)$ and shifts $v_e \in \mathbb{R}^3$ simultaneously in Gaussian domination via the $4 \times 4$ orthogonal Trotter factor $O_{R, v}(\delta)$ (Lemma 3).
2. Extending the exact fixed-$L$ curvature $E_0''$ to a finite twist $\theta = N^{-3/4}$ via the Marshall phase-only trial vector $\psi(\theta)$ (Lemma 5(3)), which preserves $\langle H_z \rangle$ and avoids the spin flop of the true twisted ground state onto the 3-axis, together with the $e^{-H}$ smoothing, the state-dependent infrared inequality (10), the $\gamma$-symmetric double-commutator identity (14), and the two-component Gaussian localization of $(B_{01}, B_{02})$ (Section 4). This yields $\liminf_{L\to\infty} \rho_L(S) \ge \widetilde R_S > S(S - \frac{7}{15}) > 0$ for all $S \ge \frac12$, matching the classical $S^2$ to leading order, with $J_+ < \frac{19}{50}$ certified purely by exact even moments and two quartic majorants (Lemma 4).
3. Combining the checkerboard case of Lemma 3 with staggered canting of the explicit polynomial-polarized vector $n_1^p(I + n_1/\sqrt{r_L})\Omega$ to obtain the two-sided bounds (2) on $X_S(h)$ for all $S \ge \frac12$, asymptotically sharp at $\frac{1}{12}$ as $S \to \infty$.
4. Proving the one-sided $T^4 / S^3$ free-energy upper bound (3) uniformly for all $S \ge \frac12$ and $\beta S \ge 1$ via independent local binary spin rotations on cubes of side $\ell \asymp \beta S$ and commuting quadratic readout observables analyzed with Lemma 7 and Lemma 8.

### References

1. Physics Commons, *PC-90738: Goldstone-boson thermodynamics as a theorem: the $T^4$ free-energy law of the three-dimensional quantum Heisenberg antiferromagnet*, [issue #5735](https://github.com/OpenRSI-Foundation/physics-commons/issues/5735).
2. C. P. Hofmann, *Antiferromagnets at Low Temperatures*, AIP Conf. Proc. 1361, 257–261 (2011), [arXiv:1101.2919v1](https://arxiv.org/abs/1101.2919v1), p. 4, Eq. (6).
3. A. W. Sandvik, *Computational Studies of Quantum Spin Systems*, AIP Conf. Proc. 1297, 135–338 (2010), [arXiv:1101.3281v1](https://arxiv.org/abs/1101.3281v1), Section 3.5.1 (Eq. (83)) and p. 159.
4. M. Correggi, A. Giuliani, and R. Seiringer, *Validity of the spin-wave approximation for the free energy of the Heisenberg ferromagnet*, Commun. Math. Phys. 339, 279–307 (2015), [arXiv:1312.7873v2](https://arxiv.org/abs/1312.7873v2), Section 2, Theorem 2.1.
