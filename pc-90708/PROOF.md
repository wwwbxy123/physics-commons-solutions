# Rigorous Entanglement, Symmetry-Breaking, and Spectral-Gap Bounds for the Two-Dimensional Spin-1/2 XY Model (PC-90708)

## 1. Setup, main results, and scope

### 1.1. Model and notation

Throughout, let $L \in 4\mathbb{N} = \{4, 8, 12, \dots\}$ and $N = L^2$. Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the square torus with nearest-neighbour edge set $E(\Lambda_L)$ ($|E(\Lambda_L)| = 2L^2$; since $L \ge 4$, the graph is simple with no parallel edges or self-loops). Write $\mathcal{H}_L = (\mathbb{C}^2)^{\otimes \Lambda_L}$ and $S^a_i = \sigma^a_i / 2$ ($a \in \{x, y, z\}$), where $\sigma^x, \sigma^y, \sigma^z$ are the Pauli matrices acting on site $i \in \Lambda_L$, and $S^\pm_i = S^x_i \pm i S^y_i$. For each bond $e = \{i, j\} \in E(\Lambda_L)$, define

$$
w_e = S^x_i S^x_j + S^y_i S^y_j = \frac{1}{2}\bigl(S^+_i S^-_j + S^-_i S^+_j\bigr), \qquad h_e = -w_e,
\tag{1}
$$

and define the spin-1/2 XY Hamiltonian, its $x$-field deformation, and its partition function by

$$
H_L = \sum_{e \in E(\Lambda_L)} h_e, \qquad H_L(h) = H_L - h S^x_{\mathrm{tot}}, \qquad Z_L(\beta, h) = \operatorname{Tr}\bigl(e^{-\beta H_L(h)}\bigr),
\tag{2}
$$

for $\beta \ge 0$ and $h \in \mathbb{C}$, where $S^a_R = \sum_{i \in R} S^a_i$ for $R \subseteq \Lambda_L$ and $S^a_{\mathrm{tot}} = S^a_{\Lambda_L}$. Write $Z_L(\beta) = Z_L(\beta, 0)$. For $h \in \mathbb{R}$, let $E_0(L, h) \le E_1(L, h) \le \cdots$ be the eigenvalues of $H_L(h)$ counted with multiplicity, put $E_0(L) = E_0(L, 0)$, and define the excess free-energy density

$$
\phi_L(\beta, h) = \frac{1}{N}\ln Z_L(\beta, h) + \frac{\beta}{N} E_0(L, h) = \frac{1}{N}\ln \operatorname{Tr}\bigl(e^{-\beta(H_L(h) - E_0(L, h))}\bigr), \qquad \phi_L(\beta) = \phi_L(\beta, 0).
\tag{3}
$$

Note that $0 \le \phi_L(\beta, h) \le \ln 2$ for all $\beta \ge 0$ and $h \in \mathbb{R}$, and $\beta \mapsto \phi_L(\beta, h)$ is nonincreasing.

Let $\mathcal{H}_{L, m} = \{\psi \in \mathcal{H}_L : S^z_{\mathrm{tot}}\psi = m\psi\}$ for $m \in \{-N/2, \dots, N/2\}$, let $E_0(L; m) = \min \operatorname{spec}(H_L|_{\mathcal{H}_{L, m}})$, and let $Z_{L, m}(\beta) = \operatorname{Tr}_{\mathcal{H}_{L, m}}(e^{-\beta H_L})$. As noted in the problem statement, $H_L$ preserves $\mathcal{H}_{L, 0}$ and is irreducible with nonpositive off-diagonal entries in the $S^z$ product basis of $\mathcal{H}_{L, 0}$, so by the Perron--Frobenius theorem $E_0(L; 0)$ is a simple eigenvalue of $H_L|_{\mathcal{H}_{L, 0}}$ with a unique normalized eigenvector $\Omega_L \in \mathcal{H}_{L, 0}$ having strictly positive coefficients in that basis. Write $\langle O \rangle = \langle \Omega_L | O | \Omega_L \rangle$ for ground-state expectations and $\langle O \rangle_\beta = Z_L(\beta)^{-1} \operatorname{Tr}(O e^{-\beta H_L})$ for thermal expectations.

Partition $\Lambda_L$ into the two equal cylinders

$$
A_L = \{0, 1, \dots, L/2 - 1\} \times \mathbb{Z}/L\mathbb{Z}, \qquad B_L = \Lambda_L \setminus A_L,
\tag{4}
$$

so $|A_L| = |B_L| = L^2/2$ is even, and the boundary $\partial A_L = \{0, L/2 - 1\} \times \mathbb{Z}/L\mathbb{Z}$ has $|\partial A_L| = 2L$. Set $\rho_L = \operatorname{Tr}_{B_L} |\Omega_L\rangle\langle\Omega_L|$ and

$$
S_L = S(\rho_L) = -\operatorname{Tr}(\rho_L \ln \rho_L), \qquad S_n(\rho_L) = \frac{1}{1 - n}\ln\operatorname{Tr}(\rho_L^n) \ \ (n \in (0, \infty) \setminus \{1\}), \qquad S_\infty(\rho_L) = -\ln\|\rho_L\|_\infty,
\tag{5}
$$

with natural logarithms and $0 \ln 0 = 0$. All logarithms are natural. Operator norms are denoted $\|\cdot\|_\infty$, Hilbert--Schmidt norms $\|\cdot\|_F$, and trace norms $\|\cdot\|_1$. For density matrices $\rho, \sigma$ on a finite-dimensional Hilbert space, the quantum relative entropy is $D(\rho \| \sigma) = \operatorname{Tr}(\rho(\ln\rho - \ln\sigma))$ when $\operatorname{supp}(\rho) \subseteq \operatorname{supp}(\sigma)$ and $+\infty$ otherwise; for probability distributions $p, r$ on a finite set, $D_{\mathrm{KL}}(p \| r) = \sum_a p_a \ln(p_a / r_a)$ and $H_{\mathrm{Sh}}(p) = -\sum_a p_a \ln p_a$. For $p, r \in (0, 1)$, we write $D_{\mathrm{KL}}(p \| r) = p\ln(p/r) + (1-p)\ln((1-p)/(1-r))$ for the binary divergence.

Since $|A_L|$ is even, the spectrum of $S^z_{A_L}$ is $\{-|A_L|/2, \dots, |A_L|/2\} \subset \mathbb{Z}$. Let $\Pi_q$ be the orthogonal projection onto $\{S^z_{A_L} = q\}$, let $p_q = \langle \Omega_L | \Pi_q \otimes I_{B_L} | \Omega_L \rangle = \operatorname{Tr}(\Pi_q \rho_L)$, and let

$$
\mathcal{G}(\sigma) = \int_0^{2\pi} e^{-i\theta S^z_{A_L}} \sigma e^{i\theta S^z_{A_L}}\,\frac{d\theta}{2\pi} = \sum_{q = -|A_L|/2}^{|A_L|/2} \Pi_q \sigma \Pi_q
\tag{6}
$$

be the $U(1)$-symmetrizing (pinching) channel on $\mathcal{H}_{A_L}$. Because $S^z_{\mathrm{tot}}\Omega_L = 0$, $\rho_L$ commutes with $S^z_{A_L}$ and decomposes orthogonally as $\rho_L = \sum_{q : p_q > 0} p_q \rho_{L, q}$ with $\rho_{L, q} = p_q^{-1}\Pi_q \rho_L \Pi_q$, giving the standard decomposition

$$
S_L = H_{\mathrm{Sh}}(S^z_{A_L}) + S_{\mathrm{conf}}(\rho_L), \qquad H_{\mathrm{Sh}}(S^z_{A_L}) = -\sum_{q : p_q > 0} p_q \ln p_q, \qquad S_{\mathrm{conf}}(\rho_L) = \sum_{q : p_q > 0} p_q S(\rho_{L, q}),
\tag{7}
$$

into number entropy $H_{\mathrm{Sh}}(S^z_{A_L})$ and configurational entropy $S_{\mathrm{conf}}(\rho_L)$. For a state $\sigma$ on $\mathcal{H}_{A_L}$, its $U(1)$ entanglement asymmetry is $\Delta S_A(\sigma) = S(\mathcal{G}(\sigma)) - S(\sigma) = D(\sigma \| \mathcal{G}(\sigma))$.

### 1.2. Main theorems

Every proof below is self-contained, using only standard theorems of linear algebra and complex analysis (Perron--Frobenius, Lie--Trotter, Golden--Thompson, Bauer--Fike, Hadamard factorization for entire functions of order strictly less than $1$, Hurwitz, Montel/Vitali, Schwarz's lemma, and the Hadamard three-lines theorem) together with the certified interval-arithmetic checks in `verify.py`.

**Theorem 1 (Unique global ground state and positive Schmidt matrix).**
*For every even integer $L \ge 4$ (in particular every $L \in 4\mathbb{N}$):*

1. *For every $m \in \{-L^2/2, \dots, L^2/2\} \setminus \{0\}$, $E_0(L; m) > E_0(L; 0)$. Thus $\Omega_L$ is the unique global ground state of $H_L$ on all of $\mathcal{H}_L$, with $E_0(L) = E_0(L; 0)$, and $|\Omega_L\rangle\langle\Omega_L| = \lim_{\beta \to \infty} e^{-\beta H_L}/Z_L(\beta)$. Moreover, $\Omega_L$ is invariant under all graph automorphisms of $\Lambda_L$ (translations and $D_4$ symmetries) and satisfies $P_x \Omega_L = \Omega_L$, where $P_x = \prod_{i \in \Lambda_L} \sigma^x_i$.*
2. *For every $\beta > 0$ and every $m \in \{-L^2/2, \dots, L^2/2\}$, $Z_{L, m}(\beta) \le Z_{L, 0}(\beta)$.*
3. *Under the reflection $r(x, y) = (L - 1 - x, y)$ identifying $\mathcal{H}_{B_L} \cong \mathcal{H}_{A_L}$ and the unitary $U_B = \prod_{j \in B_L} \sigma^x_j$, the coefficient matrix $M_0$ of $(I_{A_L} \otimes U_B)\Omega_L$ in the $S^z$ product basis is real symmetric, positive semidefinite, entrywise strictly positive on each $S^z_{A_L}$-diagonal block, and satisfies $M_0 = \rho_L^{1/2}$.*

By Theorem 1(1) and $U(1)$ symmetry $e^{-i(\pi/2) S^z_{\mathrm{tot}}} S^x_i e^{i(\pi/2) S^z_{\mathrm{tot}}} = S^y_i$, the nearest-neighbour expectations $w_L = \langle w_e \rangle = -E_0(L)/(2L^2)$, $w_y = \langle S^x_i S^x_j \rangle = \langle S^y_i S^y_j \rangle = w_L/2$, and $w_z = \langle S^z_i S^z_j \rangle$ do not depend on the choice of bond $e = \{i, j\} \in E(\Lambda_L)$.

Let $\mathcal{H}_{A_L} = \bigoplus_{j = 0}^{|A_L|/2} \bigoplus_{\alpha = 1}^{d_j} \mathcal{V}_{j, \alpha}$ be the decomposition into irreducible representations of the subsystem $SU(2)$ generated by $(S^x_{A_L}, S^y_{A_L}, S^z_{A_L})$, with standard orthonormal basis $\{|j, \alpha, m\rangle : -j \le m \le j\}$ satisfying $S^\pm_{A_L}|j, \alpha, m\rangle = \sqrt{j(j+1) - m(m\pm 1)}\,|j, \alpha, m\pm 1\rangle$, and decompose $\mathcal{H}_{B_L}$ analogously. For $\theta \in \mathbb{R}$, define the positive semidefinite canonical phase operator on $\mathcal{H}_{B_L}$ by

$$
F_B(\theta) = \sum_{j = 0}^{|B_L|/2} \sum_{\alpha = 1}^{d_j} |j, \alpha; \theta\rangle\langle j, \alpha; \theta|, \qquad |j, \alpha; \theta\rangle = \sum_{m = -j}^{j} e^{-i m \theta} |j, \alpha, m\rangle,
\tag{8}
$$

which is independent of the choice of multiplicity basis, and set $\rho_{A_L, \theta} = \operatorname{Tr}_{B_L}((I_{A_L} \otimes F_B(\theta))|\Omega_L\rangle\langle\Omega_L|)$. Also let $J_A$ (resp. $J_B$) denote the operator acting as $j$ on each $\mathcal{V}_{j, \alpha}$ in $\mathcal{H}_{A_L}$ (resp. $\mathcal{H}_{B_L}$), and let $\tilde J_{\mathrm{tot}} = (\vec S_{\mathrm{tot}}^2)^{1/2}$ and $|S^+_{\mathrm{tot}}| = (S^-_{\mathrm{tot}} S^+_{\mathrm{tot}})^{1/2}$.

**Theorem 2 (Exact coefficient 1/2 for number entropy and entanglement asymmetry, charge fluctuations, and Rényi lower bound).**
*For every $L \in 4\mathbb{N}$:*

1. *(Out-of-plane negativity and explicit long-range order.) For all distinct $i, j \in \Lambda_L$, $\langle S^z_i S^z_j \rangle \le 0$; in particular $-1/16 \le w_z \le 0$. Setting $s_L = L^{-4} \langle (S^x_{\mathrm{tot}})^2 \rangle$ and $m_2(L) = L^{-2}\langle (S^x_{\mathrm{tot}})^2 + (S^y_{\mathrm{tot}})^2 \rangle^{1/2} = \sqrt{2 s_L}$, one has $s_L > 1/50$ for all $L \in 4\mathbb{N}$, $s_L > 1/32$ for all $L \ge 1600$, and $\liminf_{L \to \infty} m_2(L) \ge 0.26$.*
2. *(Half-cylinder charge variance and total-spin small-ball bound.) The charge variance satisfies*
   $$
   \frac{1}{30000}\, L \ln L \;\le\; \operatorname{Var}_{\Omega_L}(S^z_{A_L}) \;\le\; 424\, L (\ln L)^2.
   \tag{9}
   $$
   *For all $L \ge 1600$ and all $\delta \ge L^{-1/2}$, $\mathbb{P}_{\Omega_L}(J_A < \delta L^2) \le 21\, \delta^{1/60}$.*
3. *(Number entropy, entanglement asymmetry, and Rényi lower bound.) For every $\theta \in \mathbb{R}$, $\rho_{A_L, \theta} = e^{-i\theta S^z_{A_L}} \rho_{A_L, 0} e^{i\theta S^z_{A_L}}$ is a density matrix on $\mathcal{H}_{A_L}$ satisfying $\mathcal{G}(\rho_{A_L, 0}) = \rho_L$, $\operatorname{Tr}(h_e \rho_{A_L, 0}) = -w_L$ for every bond $e$ contained in $A_L$, and*
   $$
   \Bigl|\frac{1}{|A_L|}\operatorname{Tr}(S^x_{A_L} \rho_{A_L, 0}) - \frac{1}{L^2}\langle |S^+_{\mathrm{tot}}| \rangle\Bigr| \;\le\; \sqrt{2}\, L^{-1/4} + 2 L^{-1/2} + 2 L^{-1},
   \tag{10}
   $$
   *with $m_1 := \liminf_{L \to \infty} L^{-2}\langle |S^+_{\mathrm{tot}}| \rangle \ge 0.26 / \sqrt{2} > 0.18$. Moreover, for every $L \in 4\mathbb{N}$, setting $\Delta S_L = S(\rho_L) - S(\rho_{A_L, 0}) = D(\rho_{A_L, 0} \| \rho_L)$,*
   $$
   \frac{1}{2}\ln L - 121 \ln\ln L - 23 \;\le\; \Delta S_L \;\le\; \sup_{\sigma :\, \mathcal{G}(\sigma) = \rho_L} D(\sigma \| \rho_L) \;\le\; H_{\mathrm{Sh}}(S^z_{A_L}) \;\le\; \frac{1}{2}\ln L + \ln\ln L + 5.
   \tag{11}
   $$
   *Consequently, along $L \in 4\mathbb{N}$,*
   $$
   \lim_{L \to \infty} \frac{\Delta S_L}{\ln L} \;=\; \lim_{L \to \infty} \frac{H_{\mathrm{Sh}}(S^z_{A_L})}{\ln L} \;=\; \lim_{L \to \infty} \frac{2\Delta S_L - \Delta S_{2L}}{\ln L} \;=\; \lim_{L \to \infty} \frac{2 H_{\mathrm{Sh}}(S^z_{A_L}) - H_{\mathrm{Sh}}(S^z_{A_{2L}})}{\ln L} \;=\; \frac{1}{2}.
   \tag{12}
   $$
   *In particular, the PC-90708 Task holds if and only if $2 S(\rho_{A_L, 0}) - S(\rho_{A_{2L}, 0}) = o(\ln L)$, equivalently if and only if $2 S_{\mathrm{conf}}(\rho_L) - S_{\mathrm{conf}}(\rho_{2L}) = o(\ln L)$. Finally, for every $n \in (0, \infty]$ and every $L \in 4\mathbb{N}$,*
   $$
   S_n(\rho_L) \;\ge\; S_\infty(\rho_L) \;\ge\; -\ln\max_q p_q \;\ge\; \frac{1}{300}\ln L - 5.
   \tag{13}
   $$

**Theorem 3 (Unconditional two-sided bounds on $S_L$).**
*For every $L \in 4\mathbb{N}$, the ground-state energy density satisfies $E_0(L)/L^2 \le -543/1000 = -0.543$ (equivalently $w_L \ge 543/2000 = 0.2715$), and the half-cylinder von Neumann entropy satisfies*

$$
0.0074\, L \;\le\; 2L\, D_{\mathrm{KL}}\bigl(2 w_L \,\|\, 1/2\bigr) \;\le\; S_L \;\le\; 0.061\, L^2 + 0.78\, L.
\tag{14}
$$

*In particular, $S_n(\rho_L) \ge S_L \ge 0.0074\, L$ for all $n \in (0, 1]$, and the upper bound in (14) strictly improves on the trivial bound $(L^2/2)\ln 2 \approx 0.34657\, L^2$ for every $L \in 4\mathbb{N}$ (at $L = 4$, $0.061 + 0.78/4 = 0.256 < \frac{1}{2}\ln 2$).*

**Theorem 4 (Inhomogeneous-$\beta$ reduction, sharp Lee--Yang gap, pinned-field area law, and zero-field reduction).**
*For every $L \in 4\mathbb{N}$:*

1. *(Inhomogeneous-$(\beta, h)$ chessboard bound and zero-field reduction.) For any $\beta_0, \dots, \beta_{L-1} \ge 0$ and $h_0, \dots, h_{L-1} \in \mathbb{R}$, setting $K(\boldsymbol{\beta}, \mathbf{h}) = \sum_{x=0}^{L-1} \beta_x (H_{\mathrm{col}, x} - h_x S^x_{\mathrm{col}, x}) + \sum_{x=0}^{L-1} \sqrt{\beta_x \beta_{x+1}}\, H_{x, x+1}$ (with column-internal Hamiltonian $H_{\mathrm{col}, x}$, column spin $S^x_{\mathrm{col}, x}$, inter-column Hamiltonian $H_{x, x+1}$, and $\beta_L = \beta_0$), one has*
   $$
   \operatorname{Tr}\bigl(e^{-K(\boldsymbol{\beta}, \mathbf{h})}\bigr) \;\le\; \prod_{x=0}^{L-1} Z_L(\beta_x, h_x)^{1/L}.
   \tag{15}
   $$
   *Taking $\beta_x = 0$ on $B_L$, $h_x = 0$, and $\beta_{-1} = \beta_{L/2} = 0$,*
   $$
   S_L \;\le\; \frac{L w_L}{2} \sum_{x=-1}^{L/2 - 1} \bigl(\sqrt{\beta_{x+1}} - \sqrt{\beta_x}\bigr)^2 + L \sum_{x=0}^{L/2 - 1} \phi_L(\beta_x).
   \tag{16}
   $$
   *Consequently, if there exist constants $C, \gamma > 0$ such that $\phi_L(\beta) \le C \beta^{-\gamma}$ uniformly over $L \in 4\mathbb{N}$ on the indicated interval, then: for $\gamma > 1$ and $\beta \in [1, L]$, $S_L \le C' L$ (an area law); for $\gamma = 1$ and $\beta \in [1, L]$, $S_L \le C' L \ln L$; and for $\gamma \in (0, 1)$ and $\beta \in [1, L^{2/(1+\gamma)}]$, $S_L \le C' L^{2/(1+\gamma)}$ (with $C'$ depending only on $C, \gamma$). If $\lim_{\beta \to \infty} \limsup_{L \to \infty} \phi_L(\beta) = 0$, then $S_L = o(L^2)$.*
2. *(Companion result for $h > 0$: sharp gap and strict area law.) For every $s > 0$ and $\beta > 0$ with $\beta s \ge 1$,*
   $$
   \phi_L(\beta, s) \;\le\; e\bigl((\beta s)^2 + 4\beta s + 5\bigr) e^{-\beta s}.
   \tag{17}
   $$
   *Hence $E_1(L, s) - E_0(L, s) \ge s$ for every $s > 0$ (so $H_L(s)$ has a unique normalized ground state $\Omega_L(s)$), and the half-cylinder reduced state $\rho_L(h) = \operatorname{Tr}_{B_L}|\Omega_L(h)\rangle\langle\Omega_L(h)|$ obeys the strict area law*
   $$
   S\bigl(\rho_L(h)\bigr) \;\le\; 7\, h^{-1/2} L \qquad \text{for all } h > 0 \text{ and all } L \in 4\mathbb{N}.
   \tag{18}
   $$
3. *(Zero-field reduction to equality of magnetizations.) Define $m_L(\infty, s) = -N^{-1} \partial_s E_0(L, s)$ for $s > 0$ (which exists and is nondecreasing in $s$) and $m_* = \lim_{s \to 0^+} \limsup_{L \to \infty} m_L(\infty, s) \in [0, 1/2]$. For any $\beta_0, \dots, \beta_{L/2-1} > 0$ and $u_0, \dots, u_{L/2-1} \ge 1$, with $\beta_{-1} = \beta_{L/2} = 0$, $h_x = u_x / \beta_x$, and $m_{A, L}(x) = L^{-1}\operatorname{Tr}(S^x_{\mathrm{col}, x} \rho_{A_L, 0})$,*
   $$
   S(\rho_{A_L, 0}) \;\le\; \frac{L w_L}{2}\sum_{x=-1}^{L/2-1}\bigl(\sqrt{\beta_{x+1}} - \sqrt{\beta_x}\bigr)^2 + L \sum_{x=0}^{L/2-1} \Bigl[u_x\bigl(m_L(\infty, h_x) - m_{A, L}(x)\bigr) + e(u_x^2 + 4 u_x + 5)e^{-u_x}\Bigr].
   \tag{19}
   $$
   *In particular, for every $u \ge 1$,*
   $$
   \limsup_{L \to \infty} \frac{S_L}{L^2} \;\le\; \frac{1}{2}\Bigl[u(m_* - m_1) + e(u^2 + 4u + 5)e^{-u}\Bigr],
   \tag{20}
   $$
   *so $m_1 \le m_*$, and $m_1 = m_*$ implies $S_L = o(L^2)$. Furthermore, $\phi_L(\beta) = \int_0^\infty (m_L(\infty, u/\beta) - m_L(\beta, u/\beta))\, du$ for every $\beta > 0$, where $m_L(\beta, s) = N^{-1} Z_L(\beta, s)^{-1}\operatorname{Tr}(S^x_{\mathrm{tot}} e^{-\beta H_L(s)})$.*

### 1.3. Explicit scope and what remains open

This document presents a **partial result** toward PC-90708. **Milestones 1, 2, 3 (the Task), and 4 of PC-90708 all remain open:**

- Theorem 3 proves $0.0074\, L \le S_L \le 0.061\, L^2 + 0.78\, L$, improving on the previously noted trivial bound $0 \le S_L \le \frac{\ln 2}{2} L^2$, but does not prove Milestone 1 ($\limsup_L S_L/L < \infty$) or even $S_L = o(L^2)$ at $h = 0$.
- Theorem 2(3) establishes the exact coefficient $1/2$ for the number entropy $H_{\mathrm{Sh}}(S^z_{A_L})$ and for the entanglement asymmetry $\Delta S_L = S(\rho_L) - S(\rho_{A_L, 0})$ of the zero-field state $\Omega_L$, not for $S_L$ itself; controlling the configurational-entropy combination $2 S_{\mathrm{conf}}(\rho_L) - S_{\mathrm{conf}}(\rho_{2L})$ (or $2 S(\rho_{A_L, 0}) - S(\rho_{A_{2L}, 0})$) to $o(\ln L)$ remains open, so Milestones 2, 3, and 4 remain open.
- Theorem 4(2) is a **companion result** for a strictly positive pinning field $h > 0$. As explicitly noted in the PC-90708 specification, a bound on $S(\rho_L(h))$ for $h > 0$ does not answer Milestone 1 at $h = 0$ (and because $h^{-1/2}$ diverges as $h \to 0^+$, it also does not evaluate the reversed limit $\lim_{h \to 0} \lim_{L \to \infty} S_n$).

---

## 2. Proof of Theorem 1

*Proof.* Let $L \ge 4$ be even and keep the partition $\Lambda_L = A_L \sqcup B_L$ of (4). The reflection $r(x, y) = (L - 1 - x, y)$ is an involutive graph automorphism swapping $A_L$ and $B_L$. Because $L \ge 4$, $0 \ne L/2 - 1 \pmod L$, so the bonds crossing between $A_L$ and $B_L$ are precisely the $2L$ distinct edges $\{i, r(i)\}$ for $i \in \partial A_L$.

Identify $\mathcal{H}_{B_L}$ with $\mathcal{H}_{A_L}$ via $r$, and conjugate by $I_{A_L} \otimes U_B$, where $U_B = \prod_{j \in B_L} \sigma^x_j$. Since $\sigma^x S^x \sigma^x = S^x$, $\sigma^x S^y \sigma^x = -S^y$, $\sigma^x S^z \sigma^x = -S^z$, and $\sigma^x S^\pm \sigma^x = S^\mp$, the transformed Hamiltonian $\tilde H_L = (I_{A_L} \otimes U_B) H_L (I_{A_L} \otimes U_B)$ and total $z$-spin on $\mathcal{H}_{A_L} \otimes \mathcal{H}_{A_L}$ are

$$
\tilde H_L = H_{A_L} \otimes I + I \otimes H_{A_L} - \frac{1}{2}\sum_{i \in \partial A_L} \bigl(S^+_i \otimes S^+_i + S^-_i \otimes S^-_i\bigr), \qquad (I_{A_L} \otimes U_B) S^z_{\mathrm{tot}} (I_{A_L} \otimes U_B) = S^z_{A_L} \otimes I - I \otimes S^z_{A_L},
\tag{21}
$$

where $H_{A_L} = \sum_{e \subset A_L} h_e$. Note that in the real orthonormal $S^z$ product basis $\{|\alpha\rangle\}$ of $\mathcal{H}_{A_L}$, the matrices $H_{A_L}, S^z_{A_L}, S^+_i, S^-_i$ are real and satisfy $H_{A_L}^T = H_{A_L}$, $(S^z_{A_L})^T = S^z_{A_L}$, and $(S^+_i)^T = S^-_i$.

Identify any vector $|\tilde\Psi\rangle = \sum_{\alpha, \beta} M_{\alpha\beta} |\alpha\rangle \otimes |\beta\rangle \in \mathcal{H}_{A_L} \otimes \mathcal{H}_{A_L}$ with its coefficient matrix $M$. Then $\langle \tilde\Phi | \tilde\Psi \rangle = \operatorname{Tr}(N^\dagger M)$ and $(X \otimes Y)|\tilde\Psi\rangle$ corresponds to $X M Y^T$. A normalized vector $|\Psi\rangle \in \mathcal{H}_{L, m}$ maps to a matrix $M$ with $\operatorname{Tr}(M^\dagger M) = 1$ and $S^z_{A_L} M - M S^z_{A_L} = m M$. Taking adjoints gives $M^\dagger S^z_{A_L} - S^z_{A_L} M^\dagger = m M^\dagger$, so both $M M^\dagger$ and $M^\dagger M$ commute with $S^z_{A_L}$. Hence their positive semidefinite square roots $Q = (M M^\dagger)^{1/2}$ and $P = (M^\dagger M)^{1/2}$ also commute with $S^z_{A_L}$ and therefore correspond to normalized vectors $|\tilde\Psi_Q\rangle, |\tilde\Psi_P\rangle$ in the $m = 0$ subspace.

Write a singular value decomposition $M = \sum_a s_a |u_a\rangle\langle v_a|$ with $s_a \ge 0$ and orthonormal bases $\{|u_a\rangle\}, \{|v_a\rangle\}$ of $\mathcal{H}_{A_L}$, so $Q = \sum_a s_a |u_a\rangle\langle u_a|$ and $P = \sum_a s_a |v_a\rangle\langle v_a|$. By (21),

$$
\langle \tilde\Psi | \tilde H_L | \tilde\Psi \rangle = \operatorname{Tr}(M M^\dagger H_{A_L}) + \operatorname{Tr}(M^\dagger M H_{A_L}) - \frac{1}{2}\sum_{i \in \partial A_L} \bigl[\operatorname{Tr}(M^\dagger S^+_i M S^-_i) + \operatorname{Tr}(M^\dagger S^-_i M S^+_i)\bigr].
\tag{22}
$$

The first two terms equal $\operatorname{Tr}(Q^2 H_{A_L}) + \operatorname{Tr}(P^2 H_{A_L}) = \frac{1}{2}\bigl(\langle \tilde\Psi_Q | (H_{A_L}\otimes I + I\otimes H_{A_L}) | \tilde\Psi_Q \rangle + \langle \tilde\Psi_P | (H_{A_L}\otimes I + I\otimes H_{A_L}) | \tilde\Psi_P \rangle\bigr)$. Since $\operatorname{Tr}(M^\dagger S^-_i M S^+_i) = \overline{\operatorname{Tr}(M^\dagger S^+_i M S^-_i)}$, for either $X \in \{S^+_i, S^-_i\}$ we estimate

$$
\operatorname{Re}\operatorname{Tr}(M^\dagger X M X^\dagger) = \sum_{a, b} s_a s_b \operatorname{Re}\bigl(\langle u_a | X | u_b \rangle \langle v_b | X^\dagger | v_a \rangle\bigr) \le \frac{1}{2}\sum_{a, b} s_a s_b \bigl(|\langle u_a | X | u_b \rangle|^2 + |\langle v_a | X | v_b \rangle|^2\bigr) = \frac{1}{2}\bigl(\operatorname{Tr}(Q X Q X^\dagger) + \operatorname{Tr}(P X P X^\dagger)\bigr).
$$

Substituting into (22) yields

$$
\langle \Psi | H_L | \Psi \rangle \;\ge\; \frac{1}{2}\bigl(\langle \tilde\Psi_Q | \tilde H_L | \tilde\Psi_Q \rangle + \langle \tilde\Psi_P | \tilde H_L | \tilde\Psi_P \rangle\bigr) \;\ge\; E_0(L; 0).
\tag{23}
$$

Thus $E_0(L; m) \ge E_0(L; 0)$ for all $m$.

Let $M_0$ be the coefficient matrix of $(I_{A_L} \otimes U_B)\Omega_L$. Because $U_B$ flips every spin on $B_L$, the entry $(M_0)_{\alpha\beta} = \langle \alpha, U_B\beta | \Omega_L \rangle$ is strictly positive whenever $\alpha$ and $\beta$ have the same total $S^z_{A_L}$, and $0$ otherwise. In particular, letting $|\!\uparrow_A\rangle$ be the all-up basis state on $A_L$, $(M_0)_{\uparrow_A, \uparrow_A} = \langle \uparrow_A, \downarrow_B | \Omega_L \rangle > 0$.

For part 1, suppose $m > 0$ and a unit vector $|\Psi\rangle \in \mathcal{H}_{L, m}$ achieves $\langle \Psi | H_L | \Psi \rangle = E_0(L; 0)$. Then equality holds throughout (23), so $\langle \tilde\Psi_P | \tilde H_L | \tilde\Psi_P \rangle = E_0(L; 0)$. By simplicity of $E_0(L; 0)$ in $\mathcal{H}_{L, 0}$, $P = c M_0$ for some $c \in \mathbb{C}$ with $|c| = 1$. Evaluating the $(\uparrow_A, \uparrow_A)$ entry gives $0 \le \langle \uparrow_A | P | \uparrow_A \rangle = c (M_0)_{\uparrow_A, \uparrow_A}$, forcing $c = 1$ and $P = M_0$. However, $S^z_{A_L}(M|\!\uparrow_A\rangle) = (M S^z_{A_L} + m M)|\!\uparrow_A\rangle = (|A_L|/2 + m) M|\!\uparrow_A\rangle$; since $m > 0$ and the maximum eigenvalue of $S^z_{A_L}$ is $|A_L|/2$, this forces $M|\!\uparrow_A\rangle = 0$, hence $P^2|\!\uparrow_A\rangle = M^\dagger M|\!\uparrow_A\rangle = 0$ and $\langle \uparrow_A | P | \uparrow_A \rangle = 0$, contradicting $(M_0)_{\uparrow_A, \uparrow_A} > 0$. Thus $E_0(L; m) > E_0(L; 0)$ for all $m > 0$. For $m < 0$, the unitary $P_x = \prod_{i \in \Lambda_L} \sigma^x_i$ commutes with $H_L$ and maps $\mathcal{H}_{L, m}$ onto $\mathcal{H}_{L, -m}$, so $E_0(L; m) = E_0(L; -m) > E_0(L; 0)$. Therefore $\Omega_L$ is the unique global ground state of $H_L$, so $e^{-\beta H_L}/Z_L(\beta) \to |\Omega_L\rangle\langle\Omega_L|$ as $\beta \to \infty$. Every graph automorphism $g$ of $\Lambda_L$, as well as $P_x$, commutes with $H_L$, preserves $\mathcal{H}_{L, 0}$, and permutes the $S^z$ product basis of $\mathcal{H}_{L, 0}$; hence $g\Omega_L$ and $P_x\Omega_L$ are also normalized strictly positive ground states in $\mathcal{H}_{L, 0}$, so $g\Omega_L = \Omega_L$ and $P_x\Omega_L = \Omega_L$.

For part 3, take $m = 0$ and $M = M_0$. Equality holds in (23), so $Q = c_1 M_0$ and $P = c_2 M_0$ with $|c_1| = |c_2| = 1$. Evaluating at $(\uparrow_A, \uparrow_A)$ forces $c_1 = c_2 = 1$, so $M_0 = Q = P$ is real symmetric and positive semidefinite. Since $U_B$ acts only on $B_L$, $\rho_L = \operatorname{Tr}_{B_L}((I_{A_L} \otimes U_B)|\Omega_L\rangle\langle\Omega_L|(I_{A_L} \otimes U_B)) = M_0 M_0^\dagger = M_0^2$, so $M_0 = \rho_L^{1/2}$.

For part 2, fix $\beta > 0$ and $\theta \in \mathbb{R}$. Put $K_A = H_{A_L} - i(\theta/\beta) S^z_{A_L}$, whose entrywise complex conjugate is $\overline{K_A} = H_{A_L} + i(\theta/\beta) S^z_{A_L}$. By (21) and the Lie--Trotter product formula,

$$
\operatorname{Tr}\bigl(e^{-\beta H_L + i\theta S^z_{\mathrm{tot}}}\bigr) = \lim_{n \to \infty} \operatorname{Tr}\Biggl[\Bigl(\bigl(e^{-\frac{\beta}{n} K_A} \otimes e^{-\frac{\beta}{n} \overline{K_A}}\bigr) \prod_{i \in \partial A_L}\Bigl(I \otimes I + \frac{\beta}{2n}(S^+_i \otimes S^+_i + S^-_i \otimes S^-_i)\Bigr)\Bigr)^n\Biggr].
$$

Because $S^\pm_i$ are real and $\beta/(2n) > 0$, expanding the $n$-th power produces a finite sum of terms of the form $c_\alpha (F_\alpha \otimes \overline{F_\alpha})$ with $c_\alpha > 0$, and $\operatorname{Tr}(F_\alpha \otimes \overline{F_\alpha}) = |\operatorname{Tr} F_\alpha|^2 \ge 0$. Thus $\operatorname{Tr}(e^{-\beta H_L + i\theta S^z_{\mathrm{tot}}}) \ge 0$ for all $\theta \in \mathbb{R}$, and Fourier inversion gives $Z_{L, m}(\beta) = \int_0^{2\pi} e^{-i m \theta} \operatorname{Tr}(e^{-\beta H_L + i\theta S^z_{\mathrm{tot}}})\,\frac{d\theta}{2\pi} \le \int_0^{2\pi} \operatorname{Tr}(e^{-\beta H_L + i\theta S^z_{\mathrm{tot}}})\,\frac{d\theta}{2\pi} = Z_{L, 0}(\beta)$. $\square$

---

## 3. Reflection positivity, chessboard, monotonicity, and Gaussian domination

In this section we establish the three reflection-positivity inequalities used throughout the rest of the paper.

**Lemma 3.1 (Inhomogeneous-$(\beta, h)$ chessboard inequality).**
*For every even $L \ge 4$, all $\beta_0, \dots, \beta_{L-1} \ge 0$, and all $h_0, \dots, h_{L-1} \in \mathbb{R}$, inequality (15) holds.*

*Proof.* Set $p_x = (\beta_x, h_x) \in [0, \infty) \times \mathbb{R}$ and $F(p_0, \dots, p_{L-1}) = \operatorname{Tr}(e^{-K(\boldsymbol{\beta}, \mathbf{h})}) > 0$. Notice $F(p, \dots, p) = Z_L(\beta, h)$ for $p = (\beta, h)$. Consider first the cut separating $A_L$ (columns $0, \dots, L/2 - 1$) from $B_L$ (columns $L/2, \dots, L - 1$). Reflect via $r(x, y) = (L - 1 - x, y)$ and conjugate by $I_{A_L} \otimes U_B$ with $U_B = \prod_{j \in B_L} \sigma^x_j$. Since $\sigma^x S^x \sigma^x = S^x$, the transformed operator is $\tilde K = K_A \otimes I + I \otimes K_B - \frac{1}{2}\sum_{y=0}^{L-1}\bigl[\sqrt{\beta_0 \beta_{L-1}}(S^+_{0,y} \otimes S^+_{0,y} + S^-_{0,y} \otimes S^-_{0,y}) + \sqrt{\beta_{L/2-1}\beta_{L/2}}(S^+_{L/2-1,y}\otimes S^+_{L/2-1,y} + S^-_{L/2-1,y}\otimes S^-_{L/2-1,y})\bigr]$, where $K_A$ is the restriction of $K$ to columns $0, \dots, L/2 - 1$ (with parameters $p_0, \dots, p_{L/2-1}$) and $K_B$ is the same operator built from the reflected parameters $(p_{L-1}, p_{L-2}, \dots, p_{L/2})$. Both $K_A$ and $K_B$ are real in the $S^z$ basis. Writing $\sqrt{\beta_0 \beta_{L-1}}\, S^\pm_{0,y} \otimes S^\pm_{0,y} = (\beta_0^{1/4} S^\pm_{0,y}) \otimes (\beta_{L-1}^{1/4} S^\pm_{0,y})$ (and likewise at $L/2 - 1, L/2$), Lie--Trotter gives

$$
\operatorname{Tr}(e^{-\tilde K}) = \lim_{n \to \infty} \sum_\nu \operatorname{Tr}\bigl(C_\nu^{(n)}(p_0, \dots, p_{L/2-1})\bigr)\operatorname{Tr}\bigl(C_\nu^{(n)}(p_{L-1}, \dots, p_{L/2})\bigr),
$$

where each $C_\nu^{(n)}$ is a real matrix depending only on its $L/2$ listed parameters. By Cauchy--Schwarz over $\nu$ and taking $n \to \infty$,

$$
F(p_0, \dots, p_{L-1}) \;\le\; F(p^L)^{1/2} F(p^R)^{1/2},
\tag{24}
$$

where $p^L = (p_0, \dots, p_{L/2-1}, p_{L/2-1}, \dots, p_0)$ and $p^R = (p_{L/2}, \dots, p_{L-1}, p_{L-1}, \dots, p_{L/2})$. By horizontal translation invariance, the analogous inequality holds for every cut between columns $(k - 1, k)$ and $(k + L/2 - 1, k + L/2)$ modulo $L$.

Define the normalized functional $\Phi(q_0, \dots, q_{L-1}) = F(q_0, \dots, q_{L-1}) / \prod_{x=0}^{L-1} F(q_x, \dots, q_x)^{1/L}$. It is invariant under cyclic shifts and reversals, satisfies $\Phi(a, \dots, a) = 1$, and obeys $\Phi(q) \le \Phi(q^L)^{1/2}\Phi(q^R)^{1/2}$ across every bond-bisecting cut (as $q^L$ repeats each entry of $q|_A$ twice and $q^R$ repeats each entry of $q|_B$ twice). Let $S = \{p_0, \dots, p_{L-1}\}$ (finite, $|S| \le L$), and let $M = \max_{q \in S^L} \Phi(q)$. Among all maximizers $q \in S^L$ with $\Phi(q) = M$, pick one containing a longest cyclically contiguous run of identical entries, of length $\ell \in \{1, \dots, L\}$, and shift cyclically so $q_0 = \dots = q_{\ell - 1} = a$. If $\ell \le L/2$, apply the cut with left half $\{0, \dots, L/2 - 1\}$ if $\ell = L/2$, or with left half $\{\ell - L/2, \dots, \ell - 1\}$ (mod $L$) containing $\{0, \dots, \ell - 1\}$; the reflected tuple $q^L \in S^L$ satisfies $M = \Phi(q) \le \Phi(q^L)^{1/2}\Phi(q^R)^{1/2} \le M$, so $\Phi(q^L) = M$, and $q^L$ has a contiguous run of $2\ell > \ell$ copies of $a$, a contradiction. If $L/2 < \ell < L$, apply the cut with left half $\{0, \dots, L/2 - 1\}$; then $q^L = (a, \dots, a)$ is a maximizer with run length $L > \ell$, again a contradiction. Hence $\ell = L$, so $M = \Phi(a, \dots, a) = 1$, proving (15). $\square$

**Lemma 3.2 (Row transfer matrix and partition-function monotonicity).**
*For every even $L_x \ge 4$, even $L_y \ge 4$, and $\beta \ge 0$, let $Z_{L_x, L_y}(\beta) = \operatorname{Tr}(e^{-\beta H_{L_x, L_y}})$ be the zero-field XY partition function on $(\mathbb{Z}/L_x\mathbb{Z}) \times (\mathbb{Z}/L_y\mathbb{Z})$. Then $Z_{L_x, L_y}(\beta)^{1/L_y} \le Z_{L_x, 4}(\beta)^{1/4}$. In particular, for every even $L \ge 4$,*

$$
Z_L(\beta)^{1/L^2} \;\le\; Z_4(\beta)^{1/16}.
\tag{25}
$$

*Proof.* Conjugate $H_{L_x, L_y}$ by $\prod_{x \in \mathbb{Z}/L_x\mathbb{Z}} \prod_{q=0}^{L_y/2 - 1} \sigma^x_{x, 2q+1}$ (flipping every odd row). Each intra-row Hamiltonian $H_{\mathrm{row}, y} = \sum_x h_{\{(x,y), (x+1,y)\}}$ is unchanged, while each vertical bond becomes $-\frac{1}{2}(S^+_{x,y} S^+_{x, y+1} + S^-_{x,y} S^-_{x, y+1})$. For an integer $N_t \ge 1$, put $\eta = \beta / N_t$, and on a single row $\mathcal{H}_{\mathrm{row}} = (\mathbb{C}^2)^{\otimes L_x}$ define the real matrices

$$
A_{x, 0} = I, \qquad A_{x, 1} = \sqrt{\frac{\eta}{2}}\, S^+_x, \qquad A_{x, 2} = \sqrt{\frac{\eta}{2}}\, S^-_x.
\tag{26}
$$

Let $\mathcal{V} = (\mathbb{R}^3)^{\otimes (\mathbb{Z}/L_x\mathbb{Z} \times \{1, \dots, N_t\})}$ with standard orthonormal basis indexed by $\mathbf{a} = (a_{x, t}) \in \{0, 1, 2\}^{L_x \times N_t}$. Define the real square matrix $T$ on $\mathcal{V}$ by

$$
T_{\mathbf{a}, \mathbf{b}} = \operatorname{Tr}_{\mathcal{H}_{\mathrm{row}}}\Biggl[\prod_{t = N_t}^{1}\Biggl(e^{-\frac{\eta}{2} H_{\mathrm{row}}} \Bigl(\prod_{x=0}^{L_x - 1} A_{x, a_{x, t}}\Bigr)\Bigl(\prod_{x=0}^{L_x - 1} A_{x, b_{x, t}}\Bigr) e^{-\frac{\eta}{2} H_{\mathrm{row}}}\Biggr)\Biggr],
\tag{27}
$$

where $\prod_{t = N_t}^{1} X_t = X_{N_t} X_{N_t - 1} \cdots X_1$. Setting $K = L_y / 2$, consider $\operatorname{Tr}((T T^T)^K) = \sum_{\mathbf{a}^{(0)}, \dots, \mathbf{a}^{(L_y - 1)}} \prod_{q=0}^{K-1} T_{\mathbf{a}^{(2q)}, \mathbf{a}^{(2q+1)}} T_{\mathbf{a}^{(2q+2)}, \mathbf{a}^{(2q+1)}}$ (with $\mathbf{a}^{(L_y)} = \mathbf{a}^{(0)}$). For each $q$, the layer $\mathbf{a}^{(2q+1)}$ occupies the second slot (acting earlier in each bin $t$) on both row $2q$ and row $2q+1$, while $\mathbf{a}^{(2q)}$ occupies the first slot (acting later in each bin $t$) on both row $2q-1$ and row $2q$. Since $\sum_{a=0}^2 A_{x,y,a} A_{x,y+1,a} = I + \frac{\eta}{2}(S^+_{x,y} S^+_{x,y+1} + S^-_{x,y} S^-_{x,y+1}) = e^{-\eta \tilde h_{\{(x,y),(x,y+1)\}}} + O(\eta^2)$ and distinct bonds in the same vertical layer commute, Lie--Trotter gives $Z_{L_x, L_y}(\beta) = \lim_{N_t \to \infty} \operatorname{Tr}((T T^T)^K)$.

Because $T$ is real, $P = T T^T$ is real symmetric and positive semidefinite, with eigenvalues $d_j \ge 0$. For $L_y \ge 4$, $K = L_y / 2 \ge 2$, so by monotonicity of $\ell^p$ norms,

$$
\operatorname{Tr}(P^K)^{1/K} = \Bigl(\sum_j d_j^K\Bigr)^{1/K} \le \Bigl(\sum_j d_j^2\Bigr)^{1/2} = \operatorname{Tr}(P^2)^{1/2}.
$$

Taking square roots and sending $N_t \to \infty$ gives $Z_{L_x, L_y}(\beta)^{1/L_y} \le Z_{L_x, 4}(\beta)^{1/4}$. Applying this first to $(L, L) \to (L, 4)$ and then (by swapping the two coordinates) to $(L, 4) \to (4, 4)$ gives $Z_L(\beta)^{1/L^2} \le Z_{L, 4}(\beta)^{1/(4L)} \le Z_4(\beta)^{1/16}$. $\square$

**Lemma 3.3 (Gaussian domination for $S^x$).**
*Fix $L \in 4\mathbb{N}$, orient each bond $e = (i \to j) \in E(\Lambda_L)$ arbitrarily, and for $\mathbf{h} = (h_e)_{e \in E(\Lambda_L)} \in \mathbb{R}^{E(\Lambda_L)}$ define*

$$
H_L(\mathbf{h}) = H_L - \sum_{e = (i \to j) \in E(\Lambda_L)} \Bigl(h_e (S^x_i - S^x_j) - \frac{1}{2} h_e^2\Bigr), \qquad Z_L(\beta; \mathbf{h}) = \operatorname{Tr}\bigl(e^{-\beta H_L(\mathbf{h})}\bigr).
$$

*Then $Z_L(\beta; \mathbf{h}) \le Z_L(\beta; \mathbf{0})$ for all $\beta \ge 0$ and all $\mathbf{h} \in \mathbb{R}^{E(\Lambda_L)}$.*

*Proof.* Partition $E(\Lambda_L)$ into the four edge-disjoint perfect matchings $E_1, E_2$ (horizontal bonds with left endpoint of even, resp. odd, $x$-coordinate) and $E_3, E_4$ (vertical bonds with bottom endpoint of even, resp. odd, $y$-coordinate). For an integer $N_b \ge 1$, put $\eta = \beta / N_b$, and for each site $i$ put $C_{i, 0} = I$, $C_{i, 1} = \sqrt{\eta}\, S^x_i$, $C_{i, 2} = \sqrt{\eta}\, S^y_i$. For each oriented bond $e = (i \to j)$ and $h \in \mathbb{R}$, set $\theta = \sqrt{\eta}\, h$ and

$$
R(h) = \begin{pmatrix} \cos\theta & -\sin\theta & 0 \\ \sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{pmatrix} \in SO(3), \qquad \widetilde W_e(h) = \sum_{a, b = 0}^{2} R(h)_{ab}\, C_{i, a} C_{j, b}.
$$

Expanding $\widetilde W_e(h)$ gives $\cos\theta\, I + \sqrt{\eta}\sin\theta\,(S^x_i - S^x_j) + \eta\cos\theta\, S^x_i S^x_j + \eta S^y_i S^y_j = I + \eta\bigl[S^x_i S^x_j + S^y_i S^y_j + h(S^x_i - S^x_j) - \frac{1}{2} h^2\bigr] + O(\eta^2)$, and reversing the orientation $(i \to j) \mapsto (j \to i)$ while replacing $h$ by $-h$ leaves $\widetilde W_e(h)$ unchanged because $R(-h) = R(h)^T$. Setting $Z_{N_b}(\mathbf{h}) = \operatorname{Tr}\bigl(\bigl(\prod_{r=1}^4 \prod_{e \in E_r} \widetilde W_e(h_e)\bigr)^{N_b}\bigr)$, Lie--Trotter yields $\lim_{N_b \to \infty} Z_{N_b}(\mathbf{h}) = Z_L(\beta; \mathbf{h})$.

Take any bond-bisecting vertical cut between columns $(x, x+1)$ and $(x + L/2, x + L/2 + 1)$, splitting $\Lambda_L = A \sqcup B$ with reflection $r_x(u, y) = (2x + 1 - u, y)$. Because $L \in 4\mathbb{N}$, $L/2$ is even, so $x$ and $x + L/2$ have the same parity; hence the cut-edge set $C$ (of size $2L$) is contained entirely inside $E_1$ (if $x$ is even) or $E_2$ (if $x$ is odd), and $r_x$ preserves each of $E_1, E_2, E_3, E_4$ while swapping its $A$- and $B$-subsets. Identify $\mathcal{H}_B \cong \mathcal{H}_A$ via $r_x$ and conjugate by $I_A \otimes U_B$ with $U_B = \prod_{j \in B} \sigma^x_j$. Since $\sigma^x S^x \sigma^x = S^x$ and $\sigma^x S^y \sigma^x = -S^y = \overline{S^y}$ in the $S^z$ basis, we have $U_B C_{r_x(i), b} U_B = \overline{C_{i, b}}$ for $b = 0, 1, 2$. Orienting every cut bond $e \in C$ from $A$ to $B$ (flipping the sign of $h_e$ if needed) and expanding over all cut-bond indices $\mathbf{a} = (a_{e, t}), \mathbf{b} = (b_{e, t}) \in \{0, 1, 2\}^{C \times \{1, \dots, N_b\}}$, we obtain

$$
Z_{N_b}(\mathbf{h}) = \sum_{\mathbf{a}, \mathbf{b}} \Biggl(\prod_{e \in C} \prod_{t=1}^{N_b} R(h_e)_{a_{e,t}, b_{e,t}}\Biggr) \operatorname{Tr}\bigl(X_A(\mathbf{a})\bigr)\,\overline{\operatorname{Tr}\bigl(X_B(\mathbf{b})\bigr)},
$$

where $X_A(\mathbf{a})$ depends only on $(h_e)_{e \subset A}$ and $X_B(\mathbf{b})$ is the same function of the $r_x$-reflected parameters of $(h_e)_{e \subset B}$ (with a sign change on reflected horizontal bonds). Since $R_{\mathrm{tot}} = \bigotimes_{e, t} R(h_e)$ is orthogonal (hence unitary on $(\mathbb{C}^3)^{\otimes 2L N_b}$), Cauchy--Schwarz gives $|Z_{N_b}(\mathbf{h})| \le \|\operatorname{Tr} X_A\|_2 \|\operatorname{Tr} X_B\|_2$. Replacing $R_{\mathrm{tot}}$ by the identity sets $h_e = 0$ on $C$, so $\|\operatorname{Tr} X_A\|_2^2 = Z_{N_b}(\mathbf{h}^L)$ and $\|\operatorname{Tr} X_B\|_2^2 = Z_{N_b}(\mathbf{h}^R)$, where $\mathbf{h}^L$ vanishes on $C$ and copies $\mathbf{h}|_A$ onto $B$ by reflection, and $\mathbf{h}^R$ vanishes on $C$ and copies $\mathbf{h}|_B$ onto $A$ by reflection. Sending $N_b \to \infty$ gives $Z_L(\beta; \mathbf{h}) \le Z_L(\beta; \mathbf{h}^L)^{1/2} Z_L(\beta; \mathbf{h}^R)^{1/2}$. The same holds for every bond-bisecting horizontal cut.

Finally, fix $\mathbf{h}$ and let $S = \{0\} \cup \{\pm h_e : e \in E(\Lambda_L)\}$. Among all maximizers $\mathbf{g} \in S^{E(\Lambda_L)}$ of $Z_L(\beta; \mathbf{g})$, choose one with the smallest number $k$ of bonds having $g_e \ne 0$. If $k \ge 1$, pick a bond $e_0$ with $g_{e_0} \ne 0$ and apply the bond-bisecting cut passing through $e_0$. Letting $k_L, k_R$ be the numbers of nonzero bonds in $A, B$ and $c \ge 1$ the number in $C$, both $\mathbf{g}^L$ and $\mathbf{g}^R$ belong to $S^{E(\Lambda_L)}$ and are maximizers (since $Z_L(\beta; \mathbf{g}) > 0$), while $2 k_L + 2 k_R = 2(k - c) < 2k$, so $\min(2 k_L, 2 k_R) < k$, contradicting minimality of $k$. Thus $k = 0$ and $Z_L(\beta; \mathbf{h}) \le Z_L(\beta; \mathbf{0})$. $\square$

---

## 4. Variational energy, the $4 \times 4$ torus, and proof of Theorem 3

We first prove the variational energy bound and $Z_4(57/20)$ enclosure, then deduce both sides of (14).

### 4.1. Ground-state energy density bound (Check 1 and Check 2)

**Lemma 4.1.** *For every $L \in 4\mathbb{N}$, $E_0(L)/L^2 \le -543/1000$, i.e., $w_L \ge 543/2000$.*

*Proof.* Define the single-site unitary $W_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ i & -i \end{pmatrix}$. Direct $2 \times 2$ multiplication gives $W_1 \sigma^x W_1^\dagger = \sigma^z$, $W_1 \sigma^y W_1^\dagger = \sigma^x$, and $W_1 \sigma^z W_1^\dagger = \sigma^y$. Conjugating $H_L$ by $W_1^{\otimes \Lambda_L}$ therefore transforms each bond term to

$$
\hat h_e = -\frac{1}{4}\bigl(\sigma^z_i \sigma^z_j + \sigma^x_i \sigma^x_j\bigr).
\tag{28}
$$

*Case 1: even $L \ge 6$ (in particular all $L \in 4\mathbb{N}$ with $L \ge 8$).* Tile $\Lambda_L$ into even $2 \times 2$ plaquettes $P_{a, b} = \{2a, 2a+1\} \times \{2b, 2b+1\}$ and into odd $2 \times 2$ plaquettes $P'_{a, b} = \{2a-1, 2a\} \times \{2b-1, 2b\}$ for $(a, b) \in (\mathbb{Z}/(L/2)\mathbb{Z})^2$, ordering the four local sites of each $2 \times 2$ plaquette as $0 = (0, 0)$, $1 = (1, 0)$, $2 = (0, 1)$, $3 = (1, 1)$ (most-significant bit first: $s = 8 s_0 + 4 s_1 + 2 s_2 + s_3 \in \{0, \dots, 15\}$).

In `verify.py` (Check 1), from the exact rational parameters

$$
(c_1, c_2, c_3; k_{01}, k_{02}, k_{03}, k_{12}, k_{13}, k_{23}; t_0, t_1, t_2) = \frac{1}{10000}(1734, 302, 211; 890, 142, 3, 30, 1280, -340; 1012, -992, 3),
$$

with $c_0 = 1$, we define an exact normalized vector $|\phi\rangle \in \mathbb{R}^{16}$ and an exact real orthogonal matrix $U \in O(16)$ as follows:

- Let $\{b_0, b_1, b_2, b_3\}$ be the normalized basis of the four-dimensional $D_4$-invariant ($A_1$) even-parity subspace: $b_0 = |0\rangle$, $b_1 = \frac{1}{2}(|3\rangle + |12\rangle + |5\rangle + |10\rangle)$, $b_2 = \frac{1}{\sqrt{2}}(|6\rangle + |9\rangle)$, $b_3 = |15\rangle$, and set $|\phi\rangle = (\sum_{r=0}^3 c_r^2)^{-1/2} \sum_{r=0}^3 c_r b_r$.
- Let $K$ be the $4 \times 4$ real skew-symmetric matrix with strictly upper-triangular entries $k_{ij}$, and let $R = (I_4 + K)^{-1}(I_4 - K)$. Because $K^T = -K$, $I_4 + K$ is invertible (its eigenvalues have real part $1$) and $R \in O(4)$ exactly.
- Let $(v^{(r)}_1, v^{(r)}_2)$ ($r = 0, 1, 2, 3$) be the four orthonormal pairs in the eight-dimensional odd-parity subspace corresponding to $A_1$, $B_2$, and the two partners of the two-dimensional $E$ representation (explicitly listed in `check_variational_circuit`, where exact integer orthogonality of all $12$ unnormalized vectors is verified), with parameters $(t_0, t_1, t_2, t_2)$. Setting $U = I_{16} + B(R - I_4)B^T + \sum_{r=0}^3 \bigl[\bigl(\frac{1 - t_r^2}{1 + t_r^2} - 1\bigr)(v^{(r)}_1 (v^{(r)}_1)^T + v^{(r)}_2 (v^{(r)}_2)^T) + \frac{2 t_r}{1 + t_r^2}(v^{(r)}_2 (v^{(r)}_1)^T - v^{(r)}_1 (v^{(r)}_2)^T)\bigr]$ (where $B = [b_0, b_1, b_2, b_3]$) gives an exact orthogonal matrix $U \in O(16)$ (since $R \in O(4)$ and each $2 \times 2$ block is a planar rotation by Weierstrass parameterization), acting as $I$ on the complementary four-dimensional subspace.

Define the normalized trial state $|\Psi\rangle = \bigl(\bigotimes_{a, b} U_{P'_{a, b}}\bigr)\bigl(\bigotimes_{a, b} |\phi\rangle_{P_{a, b}}\bigr) \in \mathcal{H}_L$. Because the algebraic formulas above define an exact unit vector $|\phi\rangle$ and an exact unitary $U$, the interval-arithmetic enclosures in Check 1 contain the true entries of $|\phi\rangle$ and $U$ (and Check 1 additionally verifies $\|\phi\|^2 = 1$, $U^T U = I_{16}$, and invariance of $|\phi\rangle$ and $U$ under all four $D_4$ generators within radius $10^{-20}$). By the explicit $D_4$ invariance of $|\phi\rangle$, all four single-site reduced density matrices of $|\phi\rangle\langle\phi|$ equal a single $2 \times 2$ matrix $r_1$, and all four edge reduced density matrices equal a single $4 \times 4$ matrix $r_2$ (also verified directly in Check 1).

Partition $E(\Lambda_L)$ into two classes:

1. *Internal odd-plaquette bonds:* each of the $L^2/4$ odd plaquettes contains $4$ bonds ($L^2$ bonds in total). The $4$ sites of $P'_{0, 0} = \{(-1,-1), (0,-1), (-1,0), (0,0)\}$ belong to $P_{-1,-1}, P_{0,-1}, P_{-1,0}, P_{0,0}$, which are pairwise distinct since $L/2 \ge 3$. Thus every internal bond has energy $e_{\mathrm{in}} = \operatorname{Tr}(U r_1^{\otimes 4} U^T \hat h_e)$.
2. *Inter-plaquette bonds:* each pair of adjacent odd plaquettes is joined by $2$ bonds, giving $2 \cdot 2 \cdot (L^2/4) = L^2$ bonds in total. For the horizontal pair $P'_{0, 0}$ and $P'_{1, 0}$, their $8$ sites are $\{-1, 0, 1, 2\} \times \{-1, 0\}$, touching the $6$ even plaquettes $P_{a, b}$ with $a \in \{-1, 0, 1\}$ and $b \in \{-1, 0\}$. Since $L/2 \ge 3$, $\{-1, 0, 1\}$ are pairwise distinct modulo $L/2$, so all $6$ even plaquettes are pairwise distinct. Two edges couple the two odd plaquettes through $|\phi\rangle$: $(P'_{0,0}:1, P'_{1,0}:0) = ((0,-1),(1,-1))$ is edge $(2, 3)$ of $P_{0,-1}$, and $(P'_{0,0}:3, P'_{1,0}:2) = ((0,0),(1,0))$ is edge $(0, 1)$ of $P_{0,0}$, each contributing $r_2$, while the remaining $4$ sites lie in $4$ distinct even plaquettes and each contribute $r_1$. The vertical pair is symmetric. Tracing out the $4$ single-site factors $r_1$ against $U^T \sigma^\alpha U$ leaves a $4 \times 4$ matrix on each odd plaquette, contracted against $r_2 \otimes r_2$ to give $e_{\mathrm{out}}$.

By Theorem 1(1), $\Omega_L$ is the global ground state, so $E_0(L)/L^2 \le \langle \Psi | W_1^{\otimes \Lambda_L} H_L (W_1^\dagger)^{\otimes \Lambda_L} | \Psi \rangle / L^2 = e_{\mathrm{in}} + e_{\mathrm{out}}$. Check 1 certifies $e_{\mathrm{in}} + e_{\mathrm{out}} < -543/1000$ (evaluating all four internal bonds and all four inter-plaquette orientations).

*Case 2: $L = 4$.* The Gray-code map $\varphi(x, y) = \mathrm{gray}(x) + 4\,\mathrm{gray}(y)$ with $\mathrm{gray} = (0, 1, 3, 2)$ is a graph isomorphism from $\Lambda_4 = (\mathbb{Z}/4\mathbb{Z})^2$ onto the $4$-dimensional hypercube $Q_4 = \{0, 1\}^4$ (32 edges), verified explicitly in Check 2. The translation group $G_0 = (\mathbb{Z}/2\mathbb{Z})^4$ acts on $Q_4$ by bitwise XOR and commutes with $H_4$ and with the up-spin count $m \in \{0, \dots, 16\}$. For each $(m, k)$ with $k \in \{0, \dots, 15\}$ (character $\chi_k(g) = (-1)^{k \cdot g}$), let $\{r_i\}$ be representatives of the $G_0$-orbits of Hamming weight $m$ whose stabilizer $S_i$ satisfies $\chi_k|_{S_i} \equiv 1$, and put $s_i = |S_i|$. The vectors $|r_i, k\rangle = \frac{1}{4\sqrt{s_i}}\sum_{g \in G_0} \chi_k(g) U_g |r_i\rangle$ form an orthonormal basis of the $(m, k)$ sector (since $\frac{1}{16 s_i} \sum_{g, h} \chi_k(g)\chi_k(h)\mathbf{1}_{g^{-1}h \in S_i} = 1$), and $H_4$ has exact matrix elements

$$
\langle r_j, k | H_4 | r_i, k \rangle = -\frac{1}{2}\sqrt{\frac{s_j}{s_i}} \sum_{\substack{s' \sim r_i \\ \mathrm{rep}(s') = r_j}} \chi_k\bigl(g(s')\bigr),
\tag{29}
$$

where $s' = U_{g(s')} r_j$ ranges over single-bond spin-exchange neighbours of $r_i$. In the $(m = 8, k = 0)$ sector, the three pairwise commuting involutions $\tau_{01}$ (swap bits $0, 1$ of $Q_4$), $\tau_{23}$ (swap bits $2, 3$ of $Q_4$), and $P_x$ (global spin flip) act as signed permutations preserving stabilizer sizes and commuting with $H_{8, 0}$. Check 2 verifies their commutation in exact integer arithmetic, forms the exact $(m = 8, k = 0, +, +, +)$ block $H_b$ using orthonormal orbit projections, produces an exact zero-radius nonzero trial vector $v \in \mathbb{R}^{d_b}$ (`is_exact()` verified on every entry), and certifies $\frac{1}{16}\frac{v^T H_b v}{v^T v} < -543/1000$ (in fact $< -0.5624$). Hence $E_0(4)/16 < -543/1000$. $\square$

### 4.2. Proof of Theorem 3

**Lemma 4.2 (Multiplicativity of the boundary transfer map).**
*For $\lambda \ge 0$, let $w_1 = S^x \otimes S^x + S^y \otimes S^y$ on $\mathbb{C}^2 \otimes \mathbb{C}^2$, and define $\Phi_\lambda : \mathbb{C}^{2 \times 2} \to \mathbb{C}^{2 \times 2}$ by $\Phi_\lambda(X) = \operatorname{Tr}_B\bigl((I \otimes X^T) e^{\lambda w_1}\bigr)$. Then $\Phi_\lambda$ is completely positive, and for every integer $r \ge 1$ and all density matrices $\tau_A, \tau_B$ on $(\mathbb{C}^2)^{\otimes r}$,*

$$
\operatorname{Tr}\bigl((\tau_A \otimes \tau_B) (e^{\lambda w_1})^{\otimes r}\bigr) \;\le\; \Bigl(\frac{1 + e^{\lambda/2}}{2}\Bigr)^r.
\tag{30}
$$

*Proof.* Because $\sigma^x \otimes \sigma^x$ and $\sigma^y \otimes \sigma^y$ commute, square to $I \otimes I$, and satisfy $(\sigma^x \otimes \sigma^x)(\sigma^y \otimes \sigma^y) = -\sigma^z \otimes \sigma^z$, multiplying $e^{\frac{\lambda}{4}\sigma^x \otimes \sigma^x}$ and $e^{\frac{\lambda}{4}\sigma^y \otimes \sigma^y}$ yields

$$
e^{\lambda w_1} = \frac{\cosh(\lambda/2) + 1}{2}\, I \otimes I + \frac{\sinh(\lambda/2)}{2}\bigl(\sigma^x \otimes \sigma^x + \sigma^y \otimes \sigma^y\bigr) - \frac{\cosh(\lambda/2) - 1}{2}\, \sigma^z \otimes \sigma^z.
$$

Using $(\sigma^x)^T = \sigma^x$, $(\sigma^y)^T = -\sigma^y$, $(\sigma^z)^T = \sigma^z$, and the elementary $2 \times 2$ identities $\operatorname{Tr}(X) I + \operatorname{Tr}(X\sigma^z)\sigma^z = X + \sigma^z X \sigma^z$, $\operatorname{Tr}(X) I - \operatorname{Tr}(X\sigma^z)\sigma^z = \sigma^x X \sigma^x + \sigma^y X \sigma^y$, and $\operatorname{Tr}(X\sigma^x)\sigma^x - \operatorname{Tr}(X\sigma^y)\sigma^y = \sigma^x X \sigma^x - \sigma^y X \sigma^y$, we get

$$
\Phi_\lambda(X) = \frac{1}{2} X + \frac{e^{\lambda/2}}{2}\, \sigma^x X \sigma^x + \frac{e^{-\lambda/2}}{2}\, \sigma^y X \sigma^y + \frac{1}{2}\, \sigma^z X \sigma^z,
$$

which is manifestly completely positive. Put $q = e^{\lambda/2} \ge 1$. We claim that for any completely positive map $\Omega : \mathbb{C}^{d \times d} \to \mathbb{C}^{d \times d}$ with $M = \sup\{\|\Omega(Y)\|_\infty : Y \ge 0,\; \operatorname{Tr} Y = 1\} < \infty$, any positive semidefinite block matrix $R = \begin{pmatrix} A & B \\ B^\dagger & D \end{pmatrix}$ in the eigenbasis $\{|+\rangle, |-\rangle\}$ of $\sigma^x$, and any unit vector $|\psi\rangle = \binom{u}{v} \in \mathbb{C}^{2d}$,

$$
\langle \psi | (\Phi_\lambda \otimes \Omega)(R) | \psi \rangle \;\le\; \frac{q + 1}{2}\, M \operatorname{Tr} R.
$$

In the $\{|+\rangle, |-\rangle\}$ basis, $\Phi_\lambda\begin{pmatrix} a & b \\ c & d \end{pmatrix} = \frac{1}{2}\begin{pmatrix} (q+1)a + (1+q^{-1})d & (1-q)b + (1-q^{-1})c \\ (1-q)c + (1-q^{-1})b & (1+q^{-1})a + (q+1)d \end{pmatrix}$. Set $\alpha = \langle u | \Omega(A) | u \rangle$, $\delta = \langle u | \Omega(D) | u \rangle$, $\alpha' = \langle v | \Omega(A) | v \rangle$, $\delta' = \langle v | \Omega(D) | v \rangle$, $\beta = \langle u | \Omega(B) | v \rangle$, and $\gamma = \langle u | \Omega(B^\dagger) | v \rangle$. Because $\Omega$ is completely positive, $\begin{pmatrix} \Omega(A) & \Omega(B) \\ \Omega(B^\dagger) & \Omega(D) \end{pmatrix} \ge 0$, so $|\beta| \le \sqrt{\alpha \delta'}$ and $|\gamma| = |\langle v | \Omega(B) | u \rangle| \le \sqrt{\alpha' \delta}$. Since $q \ge 1$, the coefficients $q - 1$ and $1 - q^{-1}$ are nonnegative, so

$$
\langle \psi | (\Phi_\lambda \otimes \Omega)(R) | \psi \rangle \;\le\; \frac{q+1}{2}(\alpha + \delta') + \frac{1+q^{-1}}{2}(\delta + \alpha') + (q - 1)\sqrt{\alpha \delta'} + (1 - q^{-1})\sqrt{\alpha' \delta}.
$$

Since every coefficient is nonnegative, substituting $\alpha \le M \|u\|^2 \operatorname{Tr} A$, $\delta \le M \|u\|^2 \operatorname{Tr} D$, $\alpha' \le M \|v\|^2 \operatorname{Tr} A$, and $\delta' \le M \|v\|^2 \operatorname{Tr} D$ gives

$$
\frac{1}{M}\langle \psi | (\Phi_\lambda \otimes \Omega)(R) | \psi \rangle \;\le\; \frac{1 + q^{-1}}{2}(\|u\|^2 + \|v\|^2)(\operatorname{Tr} A + \operatorname{Tr} D) + \frac{q - q^{-1}}{2}\bigl(\|u\|\sqrt{\operatorname{Tr} A} + \|v\|\sqrt{\operatorname{Tr} D}\bigr)^2 \;\le\; \frac{q + 1}{2}\operatorname{Tr} R,
$$

by Cauchy--Schwarz and $\|u\|^2 + \|v\|^2 = 1$. By induction on $r$ (starting from $\Omega = \mathrm{id}_{\mathbb{C}}$), $\|\Phi_\lambda^{\otimes r}(Y)\|_\infty \le (\frac{1 + q}{2})^r \operatorname{Tr} Y$ for all $Y \ge 0$. Applying this to $Y = \tau_B^T \ge 0$ ($\operatorname{Tr} Y = 1$) gives $\operatorname{Tr}((\tau_A \otimes \tau_B)(e^{\lambda w_1})^{\otimes r}) = \operatorname{Tr}(\tau_A \Phi_\lambda^{\otimes r}(\tau_B^T)) \le (\frac{1+q}{2})^r$. $\square$

*Proof of Theorem 3.* The bound $E_0(L)/L^2 \le -543/1000$ ($w_L \ge 543/2000$) is Lemma 4.1.

*Lower bound.* Let $|\Omega_L\rangle = \sum_{a : \lambda_a > 0} \sqrt{\lambda_a}\, |u_a\rangle_{A_L} \otimes |v_a\rangle_{B_L}$ be a Schmidt decomposition across $(A_L, B_L)$, so $S_L = -\sum_{a : \lambda_a > 0} \lambda_a \ln \lambda_a$. For $\epsilon \in (0, 1)$, put $\sigma_\epsilon = (1 - \epsilon)\sum_{a : \lambda_a > 0} \lambda_a |u_a\rangle\langle u_a| \otimes |v_a\rangle\langle v_a| + \epsilon 2^{-N} I_L$, which is strictly positive and a convex combination of product states. Let $W_\partial = \sum_{i \in \partial A_L} w_{\{i, r(i)\}}$ (the $2L$ pairwise disjoint cut bonds). Since $D(|\Omega_L\rangle\langle\Omega_L| \| \tau) \ge 0$ for the Gibbs state $\tau = e^{\ln \sigma_\epsilon + \lambda W_\partial} / \operatorname{Tr}(e^{\ln \sigma_\epsilon + \lambda W_\partial})$ and every $\lambda \ge 0$,

$$
-\langle \Omega_L | \ln \sigma_\epsilon | \Omega_L \rangle \;\ge\; \lambda \langle \Omega_L | W_\partial | \Omega_L \rangle - \ln \operatorname{Tr}\bigl(e^{\ln \sigma_\epsilon + \lambda W_\partial}\bigr).
$$

By the Golden--Thompson inequality, $\operatorname{Tr}(e^{\ln \sigma_\epsilon + \lambda W_\partial}) \le \operatorname{Tr}(\sigma_\epsilon e^{\lambda W_\partial})$. For any product state $|u\rangle\langle u| \otimes |v\rangle\langle v|$, tracing out $\Lambda_L \setminus (\partial A_L \cup r(\partial A_L))$ yields a product density matrix $\tau_A \otimes \tau_B$ on $(\mathbb{C}^2)^{\otimes 2L} \otimes (\mathbb{C}^2)^{\otimes 2L}$, so Lemma 4.2 with $r = 2L$ gives $\langle u, v | e^{\lambda W_\partial} | u, v \rangle \le (\frac{1 + e^{\lambda/2}}{2})^{2L}$, and by convexity $\operatorname{Tr}(\sigma_\epsilon e^{\lambda W_\partial}) \le (\frac{1 + e^{\lambda/2}}{2})^{2L}$. Meanwhile $\langle \Omega_L | W_\partial | \Omega_L \rangle = 2L w_L$, and because the $|u_a\rangle \otimes |v_a\rangle$ are orthonormal eigenvectors of $\sigma_\epsilon$, $-\langle \Omega_L | \ln \sigma_\epsilon | \Omega_L \rangle = -\sum_{a : \lambda_a > 0} \lambda_a \ln((1 - \epsilon)\lambda_a + \epsilon 2^{-N}) \to S_L$ as $\epsilon \to 0^+$. Hence, for every $\lambda \ge 0$,

$$
S_L \;\ge\; 2L\Bigl(\lambda w_L - \ln\frac{1 + e^{\lambda/2}}{2}\Bigr).
$$

Note $w_L \le \|w_e\|_\infty = 1/2$ and $2 w_L \ge 543/1000 > 1/2$. If $w_L < 1/2$, set $p = 2 w_L$ and $\lambda = 2\ln\frac{p}{1 - p} > 0$, giving $e^{\lambda/2} = \frac{p}{1 - p}$, $\frac{1 + e^{\lambda/2}}{2} = \frac{1}{2(1 - p)}$, and $\lambda w_L - \ln\frac{1 + e^{\lambda/2}}{2} = p\ln(2p) + (1 - p)\ln(2(1 - p)) = D_{\mathrm{KL}}(2 w_L \| 1/2)$; if $w_L = 1/2$, sending $\lambda \to \infty$ gives $2L\ln 2 = 2L D_{\mathrm{KL}}(1 \| 1/2)$. Because $\frac{d}{dp} D_{\mathrm{KL}}(p \| 1/2) = \ln\frac{p}{1 - p} > 0$ on $(1/2, 1)$ and $2 w_L \ge 543/1000$, we obtain $S_L \ge 2L D_{\mathrm{KL}}(543/1000 \| 1/2)$. Check 1 certifies $2 D_{\mathrm{KL}}(543/1000 \| 1/2) > 74/10000 = 0.0074$. For $n \in (0, 1)$, $S_n(\rho_L) \ge S_L$ by monotonicity of Rényi entropy (Jensen's inequality on $\ln$: $\frac{1}{1-n}\ln\sum_a \lambda_a^n = \frac{1}{1-n}\ln\sum_a \lambda_a \lambda_a^{n-1} \ge -\sum_a \lambda_a \ln \lambda_a = S_L$).

*Upper bound.* Fix $\beta = 57/20$. By nonnegativity of $D(\rho_L \| e^{-\beta H_{A_L}} / \operatorname{Tr}_{A_L} e^{-\beta H_{A_L}})$,

$$
S_L \;\le\; \beta \operatorname{Tr}(\rho_L H_{A_L}) + \ln \operatorname{Tr}_{A_L}\bigl(e^{-\beta H_{A_L}}\bigr).
$$

The cylinder $A_L$ contains $L/2$ columns of $L$ vertical bonds and $L/2 - 1$ columns of $L$ horizontal bonds, for $L(L - 1)$ bonds in total, so $\operatorname{Tr}(\rho_L H_{A_L}) = -L(L - 1) w_L \le -L(L - 1) w_{\mathrm{lo}}$ with $w_{\mathrm{lo}} = 543/2000$. Applying Lemma 3.1 with $\beta_x = \beta$ on $A_L$, $\beta_x = 0$ on $B_L$, and $h_x \equiv 0$ gives $2^{L^2/2}\operatorname{Tr}_{A_L}(e^{-\beta H_{A_L}}) \le Z_L(\beta)^{1/2} (2^{L^2})^{1/2}$, so $\operatorname{Tr}_{A_L}(e^{-\beta H_{A_L}}) \le Z_L(\beta)^{1/2}$. By Lemma 3.2, $\ln \operatorname{Tr}_{A_L}(e^{-\beta H_{A_L}}) \le \frac{L^2}{32}\ln Z_4(\beta)$. Thus

$$
S_L \;\le\; \Bigl(\frac{\ln Z_4(\beta)}{32} - \beta w_{\mathrm{lo}}\Bigr) L^2 + (\beta w_{\mathrm{lo}}) L.
$$

To enclose $Z_4(57/20)$, Check 2 decomposes all $65536$ states of $\mathcal{H}_4$ using the $Q_4$ isomorphism of Lemma 4.1: first by Hamming weight $m$ (using $P_x$ symmetry to pair $m$ with $16 - m$ for $m \le 7$, weight $2$, and $m = 8$, weight $1$) and $G_0 = (\mathbb{Z}/2\mathbb{Z})^4$ character $k$ (using $S_4$ bit permutations of $Q_4$ to collapse the $16$ characters into five orbits represented by $k \in \{0, 1, 3, 7, 15\}$ of sizes $1, 4, 6, 4, 1$, since each $\pi \in S_4$ commutes with $H_4$ and maps $|r_i, k\rangle$ to character $\pi(k)$), then splitting each block $H_{m, k}$ by the commuting subgroup of involutions from $\{\tau_{01}, \tau_{23}\}$ fixing $k$ (plus $P_x$ when $m = 8$). Check 2 certifies every automorphism, involution, stabilizer preservation, exact integer commutation with $H_{m, k}$, orbit orthogonality, total dimension $\sum \mathrm{mult}_b \cdot d_b = 65536$, and the exact trace check $\operatorname{Tr}(H_4^2) = 32 \cdot \operatorname{Tr}(h_e^2) = 32 \cdot \frac{1}{2} \cdot 2^{14} = 262144$. For each real symmetric block $H_b$, it computes $\operatorname{Tr}(e^{-\beta H_b}) = \|e^{-(\beta/2) H_b}\|_F^2$ in interval arithmetic, certifying $\frac{\ln Z_4(57/20)}{32} - \frac{57}{20}\cdot\frac{543}{2000} < 61/1000$, $\frac{57}{20}\cdot\frac{543}{2000} = 30951/40000 < 78/100$, and $61/1000 + 78/400 < \frac{1}{2}\ln 2$. $\square$

---

## 5. Pauli-cone negativity, explicit long-range order, and charge-variance lower bound

**Lemma 5.1 (Pauli-cone positivity and Theorem 2(1), first half).**
*On any finite set of sites $\Lambda$, let $H = -\sum_{C \subseteq \Lambda} (J^x_C X_C + J^z_C Z_C)$ with $J^x_C, J^z_C \ge 0$, where $X_C = \prod_{i \in C} \sigma^x_i$ and $Z_C = \prod_{i \in C} \sigma^z_i$. Then for all $\beta \ge 0$ and all $A, B \subseteq \Lambda$, $\operatorname{Tr}(X_A Z_B e^{-\beta H}) \ge 0$. Consequently, for every $L \in 4\mathbb{N}$,*

$$
\langle S^z_i S^z_j \rangle \le 0 \quad (i \ne j), \qquad -\frac{1}{16} \le w_z \le 0, \qquad \operatorname{Var}_{\Omega_L}(S^z_{A_L}) \le \frac{L^2}{8}, \qquad \|S^z_k \Omega_L\|^2 \le \frac{L^2}{2} \quad (k \in \Lambda_L^*),
\tag{31}
$$

*where $\Lambda_L^* = \frac{2\pi}{L}(\mathbb{Z}/L\mathbb{Z})^2$ and $S^a_k = \sum_{j \in \Lambda_L} e^{-i k \cdot j} S^a_j$.*

*Proof.* Let $\mathcal{C} = \{\sum_{A, B \subseteq \Lambda} c_{A, B} X_A Z_B : c_{A, B} \ge 0\}$. For any $C \subseteq \Lambda$ and $a \ge 0$, since $e^{a X_C} = \cosh(a) I + \sinh(a) X_C$ and $X_C$ commutes with $X_A Z_B$ when $|C \cap B|$ is even and anticommutes when $|C \cap B|$ is odd,

$$
e^{a X_C} (X_A Z_B) e^{a X_C} = \begin{cases} X_A Z_B, & |C \cap B| \text{ odd}, \\ \cosh(2a)\, X_A Z_B + \sinh(2a)\, X_{A \triangle C} Z_B, & |C \cap B| \text{ even}, \end{cases}
$$

which lies in $\mathcal{C}$. Symmetrically, since $X_A Z_B Z_D = X_A Z_{B \triangle D}$,

$$
e^{a Z_D} (X_A Z_B) e^{a Z_D} = \begin{cases} X_A Z_B, & |D \cap A| \text{ odd}, \\ \cosh(2a)\, X_A Z_B + \sinh(2a)\, X_A Z_{B \triangle D}, & |D \cap A| \text{ even}, \end{cases}
$$

which also lies in $\mathcal{C}$. Note that $e^{a X_C}$ and $e^{a Z_D}$ are real symmetric in the $Z$-basis. Enumerating the terms of $-H$ as $T_1, \dots, T_r$, set $M_k = \prod_{q=1}^r e^{\frac{\beta}{4k} T_q}$ and $W_k = (M_k M_k^T)^k$ for integers $k \ge 1$. Because $W_k$ is a finite product of factors of the form $e^{a T_q}$ ($a \ge 0$), starting from $I \in \mathcal{C}$ and applying the conjugation rules iteratively shows $(M_k M_k^T)^{2k} = W_k I W_k^T \in \mathcal{C}$. By Lie--Trotter, $e^{-\beta H} = \lim_{k \to \infty} (M_k M_k^T)^{2k}$ lies in the closed cone $\mathcal{C}$, so $e^{-\beta H} = \sum_{A', B'} c_{A', B'} X_{A'} Z_{B'}$ with $c_{A', B'} \ge 0$. For any $A, B \subseteq \Lambda$, $\operatorname{Tr}(X_A Z_B X_{A'} Z_{B'}) = (-1)^{|B \cap A'|}\operatorname{Tr}(X_{A \triangle A'} Z_{B \triangle B'}) = 2^{|\Lambda|} (-1)^{|A \cap B|} \delta_{A, A'}\delta_{B, B'}$. When $|A \cap B|$ is even, this gives $\operatorname{Tr}(X_A Z_B e^{-\beta H}) = 2^{|\Lambda|} c_{A, B} \ge 0$. When $|A \cap B|$ is odd, $X_A Z_B$ is real and skew-Hermitian while $e^{-\beta H}$ is real symmetric, so $\operatorname{Tr}(X_A Z_B e^{-\beta H}) = 0$. Thus $\operatorname{Tr}(X_A Z_B e^{-\beta H}) \ge 0$ for all $A, B \subseteq \Lambda$.

Conjugating $H_L$ by $W_1^{\otimes \Lambda_L}$ as in (28) puts it in the form $-\sum_{e \in E(\Lambda_L)} \frac{1}{4}(X_e + Z_e)$ and sends $S^z_i \mapsto \sigma^y_i / 2$. For distinct $i, j \in \Lambda_L$, take $A = B = \{i, j\}$ ($|A \cap B| = 2$): since $\sigma^x \sigma^z = -i \sigma^y$, $X_{\{i,j\}} Z_{\{i,j\}} = (-i \sigma^y_i)(-i \sigma^y_j) = -\sigma^y_i \sigma^y_j$, so $\operatorname{Tr}(S^z_i S^z_j e^{-\beta H_L}) = -\frac{1}{4}\operatorname{Tr}(X_{\{i,j\}} Z_{\{i,j\}} e^{-\beta \hat H_L}) \le 0$. Dividing by $Z_L(\beta)$ and sending $\beta \to \infty$ via Theorem 1(1) gives $\langle S^z_i S^z_j \rangle \le 0$.

Now since $S^z_{\mathrm{tot}}\Omega_L = 0$ and $(S^z_0)^2 = I/4$, $\sum_{j \ne 0} \langle S^z_0 S^z_j \rangle = -1/4$. Because every summand is $\le 0$ and $0$ has four nearest neighbours each contributing $w_z$, $4 w_z \ge -1/4$, so $-1/16 \le w_z \le 0$. Similarly, $\operatorname{Var}_{\Omega_L}(S^z_{A_L}) = \sum_{i \in A_L} \frac{1}{4} + \sum_{i \ne j \in A_L} \langle S^z_i S^z_j \rangle \le |A_L|/4 = L^2/8$ (as $\langle S^z_{A_L} \rangle = 0$ by $P_x$ symmetry), and by translation invariance $\|S^z_k \Omega_L\|^2 = L^2 \sum_{r \in \Lambda_L} e^{-i k \cdot r} \langle S^z_0 S^z_r \rangle \le L^2 \bigl(\frac{1}{4} + \sum_{r \ne 0} (-\langle S^z_0 S^z_r \rangle)\bigr) = L^2 / 2$. $\square$

**Lemma 5.2 (Infrared bound, explicit long-range order, and half-system $S^x$ fluctuation).**
*For every $L \in 4\mathbb{N}$ and every $k = (k_x, k_y) \in \Lambda_L^* \setminus \{0\}$, put $\gamma_k = \frac{1}{2}(\cos k_x + \cos k_y) < 1$. Then*

$$
\frac{1}{L^2} \langle S^x_{-k} S^x_k \rangle \;\le\; \frac{1}{2}\sqrt{\frac{w_y - \gamma_k w_z}{1 - \gamma_k}}.
\tag{32}
$$

*Consequently, $s_L > 1/50$ for all $L \in 4\mathbb{N}$, $s_L > 1/32$ for all $L \ge 1600$, $\liminf_{L \to \infty} m_2(L) \ge 0.26$, and*

$$
\|(S^x_{A_L} - S^x_{B_L})\Omega_L\|^2 \;\le\; \frac{9\sqrt{5}}{64}\, L^3 \;<\; \frac{1}{2}\, L^3, \qquad \|(S^+_{A_L} - S^+_{B_L})\Omega_L\| \;\le\; L^{3/2}.
\tag{33}
$$

*Proof.* Fix $k \in \Lambda_L^* \setminus \{0\}$ and any real-valued function $v : \Lambda_L \to \mathbb{R}$ satisfying $(-\Delta v)_i := \sum_{j \sim i} (v_i - v_j) = 4(1 - \gamma_k) v_i$ (namely $v_i = \cos(k \cdot i)$ or $v_i = \sin(k \cdot i)$). Put $S^x(v) = \sum_i v_i S^x_i$ and apply Lemma 3.3 with $h_e = \epsilon(v_i - v_j)$ for $e = (i \to j)$. Since $\sum_e (v_i - v_j)(S^x_i - S^x_j) = 4(1 - \gamma_k) S^x(v)$ and $\sum_e (v_i - v_j)^2 = 4(1 - \gamma_k) \sum_i v_i^2$, we have $\ln Z_L(\beta; \epsilon \nabla v) \le \ln Z_L(\beta; 0)$ for all $\epsilon \in \mathbb{R}$. Because $P_z = \prod_i \sigma^z_i$ commutes with $H_L$ and flips $S^x_i \mapsto -S^x_i$, $\langle S^x(v) \rangle_\beta = 0$. Expanding $\frac{d^2}{d\epsilon^2}\big|_{\epsilon = 0} \ln \operatorname{Tr}(e^{-\beta(H_L - \epsilon B)}) = \beta^2 \int_0^1 \langle e^{s\beta H_L} B e^{-s\beta H_L} B \rangle_\beta\, ds$ in an orthonormal eigenbasis $\{|n\rangle\}$ of $H_L$ ($E_n = E_0 + \varepsilon_n$, $|0\rangle = \Omega_L$) yields $\beta \cdot 16(1 - \gamma_k)^2 (S^x(v), S^x(v))_\beta \le \beta \cdot 4(1 - \gamma_k) \sum_i v_i^2$, where $(B, B)_\beta = Z_L(\beta)^{-1}\sum_{a, b} \frac{e^{-\beta E_a} - e^{-\beta E_b}}{E_b - E_a} |\langle a | B | b \rangle|^2$. Dividing by $16\beta(1 - \gamma_k)^2$ and sending $\beta \to \infty$ (via Theorem 1(1), noting $\langle 0 | S^x(v) | 0 \rangle = 0$) gives

$$
2\sum_{n \ge 1} \frac{|\langle n | S^x(v) | \Omega_L \rangle|^2}{\varepsilon_n} \;\le\; \frac{\sum_i v_i^2}{4(1 - \gamma_k)}.
$$

Adding the inequalities for $v_i = \cos(k \cdot i)$ and $v_i = \sin(k \cdot i)$ (using $\cos^2 + \sin^2 = 1$, $S^x(\cos) \pm i S^x(\sin) = S^x_{\mp k}$, and spatial inversion $j \mapsto -j$ which identifies the spectral weights of $S^x_k$ and $S^x_{-k}$) gives $\sum_{n \ge 1} |\langle n | S^x_k | \Omega_L \rangle|^2 / \varepsilon_n \le \frac{L^2}{8(1 - \gamma_k)}$.

For the double commutator, using $[S^x, S^y] = i S^z$ and $[S^x, S^z] = -i S^y$, on each bond $e = \{i, j\}$ with $A_e = e^{-i k \cdot i} S^x_i + e^{-i k \cdot j} S^x_j$ we compute $[h_e, A_e] = i e^{-i k \cdot i} S^z_i S^y_j + i e^{-i k \cdot j} S^y_i S^z_j$ and $[A_e^\dagger, [h_e, A_e]] = 2 S^y_i S^y_j - 2\cos(k \cdot (j - i)) S^z_i S^z_j$. Summing over all $2L^2$ bonds and taking expectations gives

$$
2\sum_{n \ge 1} \varepsilon_n |\langle n | S^x_k | \Omega_L \rangle|^2 = \langle [S^x_{-k}, [H_L, S^x_k]] \rangle = 4 L^2 (w_y - \gamma_k w_z).
$$

Since $\langle S^x_{-k} S^x_k \rangle = \sum_{n \ge 1} |\langle n | S^x_k | \Omega_L \rangle|^2$, Cauchy--Schwarz yields $\langle S^x_{-k} S^x_k \rangle \le \sqrt{2 L^2 (w_y - \gamma_k w_z) \cdot \frac{L^2}{8(1 - \gamma_k)}} = \frac{L^2}{2}\sqrt{\frac{w_y - \gamma_k w_z}{1 - \gamma_k}}$, proving (32).

Next, by Fourier inversion on $\Lambda_L$ and translation/$D_4$ symmetry (since $(S^x_0)^2 = I/4$),

$$
\frac{1}{16} + \frac{3}{4} w_y = \frac{1}{L^4}\sum_{k \in \Lambda_L^*} \frac{1 + 3\gamma_k}{4} \langle S^x_{-k} S^x_k \rangle = s_L + \frac{1}{L^4}\sum_{k \in \Lambda_L^* \setminus \{0\}} \frac{1 + 3\gamma_k}{4} \langle S^x_{-k} S^x_k \rangle.
$$

Using $\langle S^x_{-k} S^x_k \rangle \ge 0$, (32), and $-1/16 \le w_z \le 0$ (so $-\gamma_k w_z \le \max(\gamma_k, 0)/16$), we get $s_L \ge h_L(w_y) := \frac{1}{16} + \frac{3}{4} w_y - I_{2, L}(w_y)$, where $I_{2, L}(w) = L^{-2}\sum_{k \in \Lambda_L^* \setminus \{0\}} F_2(\gamma_k; w)$ and

$$
F_2(g; w) = \frac{1}{8}\max(1 + 3g, 0)\sqrt{\frac{w + \max(g, 0)/16}{1 - g}} \qquad (g \in [-1, 1),\; w > 0).
\tag{34}
$$

Each term $F_2(g; w)$ is of the form $c\sqrt{w + b}$ with $c, b \ge 0$, so $w \mapsto I_{2, L}(w)$ is concave on $(0, \infty)$ with $I'_{2, L}(w) \le \frac{I_{2, L}(w)}{2w}$. Hence, setting $w_{\mathrm{lo}} = 543/4000$ (so $w_y = w_L/2 \ge w_{\mathrm{lo}}$ by Lemma 4.1), whenever $I_{2, L}(w_{\mathrm{lo}}) < \frac{3}{2} w_{\mathrm{lo}}$ we have $h'_L(w) = \frac{3}{4} - I'_{2, L}(w) \ge \frac{3}{4} - I'_{2, L}(w_{\mathrm{lo}}) > 0$ for all $w \ge w_{\mathrm{lo}}$, and therefore $s_L \ge h_L(w_{\mathrm{lo}})$.

Note that $g \mapsto F_2(g; w_{\mathrm{lo}})$ is nondecreasing on $[-1, 1)$, so $(x, y) \mapsto F_2(\gamma(x, y); w_{\mathrm{lo}})$ is nonincreasing in $x$ and in $y$ on $[0, \pi]^2$. Writing $\Lambda_L^* = \{\frac{2\pi}{L}(a, b) : a, b \in \{-L/2 + 1, \dots, L/2\}\}$, the non-axis modes ($a \ne 0$ and $b \ne 0$) fold by reflection onto $1 \le a, b \le L/2$ with multiplicity at most $4$ each; bounding each value by the average of $F_2$ over $[\frac{2\pi(a-1)}{L}, \frac{2\pi a}{L}] \times [\frac{2\pi(b-1)}{L}, \frac{2\pi b}{L}]$ bounds the total non-axis contribution by $I_2(w_{\mathrm{lo}}) = \pi^{-2}\int_{[0, \pi]^2} F_2(\gamma(x, y); w_{\mathrm{lo}})\, dx\, dy$. For the axis modes $(2\pi a/L, 0)$ and $(0, 2\pi a/L)$ ($1 \le a \le L/2$, combined multiplicity at most $4$ per $a$), we have $1 - \gamma = \sin^2(\pi a/L) \ge (2a/L)^2$, $\frac{1}{8}\max(1+3\gamma, 0) \le \frac{1}{2}$, and $\sqrt{w_{\mathrm{lo}} + \max(\gamma, 0)/16} \le \sqrt{w_{\mathrm{lo}} + 1/16}$, so the axis contribution is at most

$$
\frac{1}{L^2}\sum_{a=1}^{L/2} 4 \cdot \frac{\sqrt{w_{\mathrm{lo}} + 1/16}}{2(2a/L)} = \frac{\sqrt{w_{\mathrm{lo}} + 1/16}}{L}\sum_{a=1}^{L/2} \frac{1}{a} \le \frac{\sqrt{w_{\mathrm{lo}} + 1/16}\,(1 + \ln(L/2))}{L} =: \mathrm{ax}(L),
$$

which is strictly decreasing in $L$ for $L > 2$ (as $\frac{d}{dL}\frac{1 + \ln(L/2)}{L} = -\frac{\ln(L/2)}{L^2} < 0$).

To bound $I_2(w_{\mathrm{lo}})$ above, partition $[0, \pi]$ by $x_j = \pi (j/M)^2$ ($j = 0, \dots, M$, $M = 320$), with normalized widths $(x_{j+1} - x_j)/\pi = (2j + 1)/M^2$. On every cell $[x_a, x_{a+1}] \times [x_b, x_{b+1}]$ with $(a, b) \ne (0, 0)$, monotonicity gives $F_2(\gamma(x, y); w_{\mathrm{lo}}) \le F_2(\gamma(x_a, x_b); w_{\mathrm{lo}})$ (evaluated via $1 - \gamma(x, y) = \sin^2(x/2) + \sin^2(y/2)$ to avoid cancellation). On the corner cell $[0, x_1]^2 \subset \{r \le \sqrt{2}\, x_1, \theta \in [0, \pi/2]\}$, $1 - \gamma(x, y) = \sin^2(x/2) + \sin^2(y/2) \ge (x^2 + y^2)/\pi^2 = r^2/\pi^2$, so $\pi^{-2}\int_{[0, x_1]^2} F_2 \le \frac{\sqrt{w_{\mathrm{lo}} + 1/16}}{2\pi}\int_0^{\pi/2}\int_0^{\sqrt{2} x_1} dr\, d\theta = \frac{\sqrt{2}\,\pi}{4 M^2}\sqrt{w_{\mathrm{lo}} + 1/16}$. Check 3 certifies the resulting upper bound $I_2(w_{\mathrm{lo}}) \le I_{2, \mathrm{ub}} < 0.1304$, hence $\frac{1}{16} + \frac{3}{4} w_{\mathrm{lo}} - I_{2, \mathrm{ub}} > 0.034$ and $\liminf_{L \to \infty} m_2(L) = \sqrt{2\liminf s_L} > 0.26$; it also certifies $I_{2, \mathrm{ub}} + \mathrm{ax}(200) < \frac{3}{2} w_{\mathrm{lo}}$, $h_L(w_{\mathrm{lo}}) > 1/50$ for all $L \ge 200$, $h_L(w_{\mathrm{lo}}) > 1/32$ for all $L \ge 1600$, and directly evaluates $I_{2, L}(w_{\mathrm{lo}})$ for every $L \in \{4, 8, \dots, 196\}$ to certify $I_{2, L}(w_{\mathrm{lo}}) < \frac{3}{2} w_{\mathrm{lo}}$ and $s_L \ge h_L(w_{\mathrm{lo}}) > 1/50$. This proves all of Theorem 2(1).

Finally, let $\epsilon_x = +1$ for $0 \le x \le L/2 - 1$ and $\epsilon_x = -1$ for $L/2 \le x \le L - 1$. Its discrete Fourier coefficients $\hat\epsilon_m = \sum_{x=0}^{L-1} \epsilon_x e^{-i k_m x}$ ($k_m = 2\pi m/L$, $m \in \{0, \dots, L - 1\}$) vanish for even $m$, and for odd $m$ equal $\frac{4}{1 - e^{-i k_m}}$, so $|\hat\epsilon_m| = \frac{2}{\sin(\pi m/L)}$. Hence $S^a_{A_L} - S^a_{B_L} = \frac{1}{L}\sum_{m \text{ odd}} \hat\epsilon_m S^a_{(-k_m, 0)}$, and by translation invariance the summands applied to $\Omega_L$ are pairwise orthogonal, giving

$$
\|(S^a_{A_L} - S^a_{B_L})\Omega_L\|^2 = \frac{4}{L^2}\sum_{\substack{1 \le m \le L-1 \\ m \text{ odd}}} \frac{\|S^a_{(k_m, 0)}\Omega_L\|^2}{\sin^2(\pi m/L)} \qquad (a \in \{x, y, z\}).
\tag{35}
$$

For $a = x$, (32) with $w_y = w_L/2 \le 1/4$ and $-w_z \le 1/16$ gives $\|S^x_{(k_m, 0)}\Omega_L\|^2 \le \frac{L^2\sqrt{5}}{8\sin(\pi m/L)}$. Pairing $m = 2j + 1$ with $L - (2j + 1)$ for $j = 0, \dots, L/4 - 1$ (valid since $L \in 4\mathbb{N}$) and using $\sin(\pi(2j+1)/L) \ge 2(2j+1)/L$,

$$
\|(S^x_{A_L} - S^x_{B_L})\Omega_L\|^2 \le \sqrt{5}\sum_{j=0}^{L/4-1} \frac{1}{\sin^3(\pi(2j+1)/L)} \le \frac{\sqrt{5}\, L^3}{8}\sum_{j=0}^\infty \frac{1}{(2j+1)^3} \le \frac{9\sqrt{5}}{64}\, L^3 < \frac{1}{2}\, L^3,
$$

since $\sum_{j=2}^\infty (2j+1)^{-3} \le \int_3^\infty t^{-3}\,\frac{dt}{2} = 1/36$ and $1 + 1/27 + 1/36 < 9/8$ (Check 4). Because $S^+_{A_L} - S^+_{B_L} = (S^x_{A_L} - S^x_{B_L}) + i(S^y_{A_L} - S^y_{B_L})$ and $[S^x_{A_L} - S^x_{B_L}, S^y_{A_L} - S^y_{B_L}] = i S^z_{\mathrm{tot}}$ annihilates $\Omega_L$, $U(1)$ symmetry gives $\|(S^+_{A_L} - S^+_{B_L})\Omega_L\|^2 = 2\|(S^x_{A_L} - S^x_{B_L})\Omega_L\|^2 < L^3$, yielding (33). $\square$

**Lemma 5.3 (Lower bound on the charge variance).**
*For every $L \in 4\mathbb{N}$ and every $m \in \{1, \dots, L - 1\}$ with $k = (2\pi m/L, 0)$, $\|S^z_k \Omega_L\|^2 \ge \frac{1}{4000} L^2 \sin(\pi m/L)$. Consequently, $\operatorname{Var}_{\Omega_L}(S^z_{A_L}) \ge \frac{1}{30000} L \ln L$.*

*Proof.* Define $O_k = S^x_{-k} S^y_0 - S^y_{-k} S^x_0$. Using $[S^z_k, S^x_q] = i S^y_{k+q}$ and $[S^z_k, S^y_q] = -i S^x_{k+q}$, we get $[S^z_k, O_k] = i\bigl((S^x_0)^2 + (S^y_0)^2 - S^x_{-k} S^x_k - S^y_{-k} S^y_k\bigr)$. By $U(1)$ symmetry, (32) with $w_y \le 1/4$ and $-w_z \le 1/16$, and $\sin(\pi m/L) \ge \sin(\pi/L) \ge 2/L$,

$$
\bigl|\langle [S^z_k, O_k] \rangle\bigr| \ge 2 s_L L^4 - \frac{\sqrt{5}\, L^2}{4\sin(\pi m/L)} \ge \Bigl(2 s_L - \frac{\sqrt{5}}{8L}\Bigr) L^4 \ge \frac{1}{50} L^4,
$$

where the last inequality is certified in Check 3 for $L \in \{4, 8, 12\}$ and follows for $L \ge 16$ from $s_L > 1/50$ and $\frac{1}{25} - \frac{\sqrt{5}}{128} > \frac{1}{50}$ (Check 4).

On the other hand, since $\|S^z_{-k}\Omega_L\| = \|S^z_k \Omega_L\|$ (by inversion symmetry), $|\langle [S^z_k, O_k] \rangle| \le \|S^z_k \Omega_L\|\bigl(\|O_k \Omega_L\| + \|O_k^\dagger \Omega_L\|\bigr)$. Because $O_k^\dagger = S^y_0 S^x_k - S^x_0 S^y_k$ and $\|S^a_0\|_\infty = L^2/2$, $U(1)$ symmetry gives $\|O_k^\dagger \Omega_L\| \le L^2 \|S^x_k \Omega_L\| \le (\sqrt{5}/8)^{1/2} L^3 / \sqrt{\sin(\pi m/L)}$. Rewriting $O_k = S^y_0 S^x_{-k} - S^x_0 S^y_{-k} + 2i S^z_{-k}$ and using $\|S^z_{-k}\Omega_L\| \le L/\sqrt{2}$ (Lemma 5.1) with $L \ge 4$ gives $2\|S^z_{-k}\Omega_L\| \le \sqrt{2}\, L \le \frac{\sqrt{2}}{16} L^3 / \sqrt{\sin(\pi m/L)}$. Thus $\|O_k \Omega_L\| + \|O_k^\dagger \Omega_L\| \le \bigl(2(\sqrt{5}/8)^{1/2} + \sqrt{2}/16\bigr) L^3 / \sqrt{\sin(\pi m/L)} \le \frac{5}{4} L^3 / \sqrt{\sin(\pi m/L)}$ (Check 4), so $\|S^z_k \Omega_L\|^2 \ge (2/125)^2 L^2 \sin(\pi m/L) \ge \frac{1}{4000} L^2 \sin(\pi m/L)$ (Check 4).

Since $S^z_{A_L}\Omega_L = \frac{1}{2}(S^z_{A_L} - S^z_{B_L})\Omega_L$, substituting into (35) with $a = z$ and using $\sin(\pi(2j+1)/L) \le \pi(2j+1)/L$ gives

$$
\operatorname{Var}_{\Omega_L}(S^z_{A_L}) \ge \frac{1}{2000}\sum_{j=0}^{L/4-1} \frac{1}{\sin(\pi(2j+1)/L)} \ge \frac{L}{2000\pi}\int_0^{L/4} \frac{dt}{2t + 1} = \frac{L}{4000\pi}\ln\Bigl(\frac{L}{2} + 1\Bigr) \ge \frac{1}{8000\pi}\, L \ln L \ge \frac{1}{30000}\, L \ln L,
$$

using $(L/2 + 1)^2 > L$ and $\frac{1}{8000\pi} > \frac{1}{30000}$ (Check 4). $\square$

---

## 6. Two-mark link-operator bound and charge-variance upper bound

To prove the upper bound in (9) and the upper bound on $H_{\mathrm{Sh}}(S^z_{A_L})$ in (11) without any $J_z S^z_i S^z_j$ coupling or polymer expansion, we build an antisymmetric two-mark perturbation on the row transfer matrix of Lemma 3.2 weighted by a shifted-Legendre reproducing kernel.

**Lemma 6.1 (Skew-symmetric link perturbation, shifted-Legendre kernel, and imaginary-time locality).**

1. *Let $P$ be any real symmetric positive semidefinite matrix and $G$ any real skew-symmetric matrix ($G^T = -G$) of the same dimension. For every integer $K \ge 1$,*
   $$
   \sum_{r = 0}^{K - 1} \operatorname{Tr}\bigl(P^r G P^{K - r} G\bigr) \;\le\; 0.
   \tag{36}
   $$
2. *Fix $\delta > 0$ and an integer $p \ge 1$, and define $K_p(u) = \frac{1}{\delta}\sum_{j = 0}^{p - 1} (2j + 1)(-1)^j P_j(2u/\delta - 1)$ for $u \in [0, \delta]$, where $P_j$ is the $j$-th Legendre polynomial ($\int_{-1}^1 P_j P_k = \frac{2}{2j+1}\delta_{jk}$, $P_j(-1) = (-1)^j$). Then $\int_0^\delta K_p(u)\, du = 1$, $\int_0^\delta u^m K_p(u)\, du = 0$ for all $1 \le m \le p - 1$, $\int_0^\delta K_p(u)^2\, du = p^2 / \delta$, and $\int_0^\delta |K_p(u)|\, du \le p$.*
3. *Fix $L \in 4\mathbb{N}$, write $\operatorname{ad}_{H_L}(X) = [H_L, X]$ and $S^\alpha_i(\tau) = e^{\tau H_L} S^\alpha_i e^{-\tau H_L}$ ($\alpha \in \{+, -\}$). For every integer $m \ge 0$, every $i, j \in \Lambda_L$ at graph distance $d = \mathrm{dist}(i, j)$, and all $\tau, \tau_a, \tau_b \in [-1/8, 1/8]$,*
   $$
   \frac{1}{m!}\bigl\|\operatorname{ad}_{H_L}^m(S^\alpha_i)\bigr\|_\infty \;\le\; 4^m, \qquad \|S^\alpha_i(\tau)\|_\infty \;\le\; 2, \qquad \bigl\|[S^\gamma_j(\tau_a), S^\alpha_i(\tau_b)]\bigr\|_\infty \;\le\; 4(d + 2) 2^{-d},
   \tag{37}
   $$
   *and $\sum_{j \in \Lambda_L} 4(\mathrm{dist}(i, j) + 2) 2^{-\mathrm{dist}(i, j)} \le 168$. Moreover, setting $\delta = 1/16$ and*
   $$
   \tilde q_i = \frac{1}{2}\int_0^\delta K_p(u)\, e^{\frac{u}{2} H_L}\bigl(S^+_i e^{-u H_L} S^-_i - S^-_i e^{-u H_L} S^+_i\bigr) e^{\frac{u}{2} H_L}\, du,
   \tag{38}
   $$
   *each $\tilde q_i$ is Hermitian, satisfies $P_x \tilde q_i P_x = -\tilde q_i$, and obeys $\|\tilde q_i - S^z_i\|_\infty \le 2 p(p + 1) 8^{-p}$.*

*Proof.*
(1) Choose a real orthogonal matrix $O$ with $O^T P O = \operatorname{diag}(d_1, \dots, d_n)$ ($d_i \ge 0$), and put $A = O^T G O$, so $A_{ij} = -A_{ji} \in \mathbb{R}$. Then $\sum_{r=0}^{K-1} \operatorname{Tr}(P^r G P^{K-r} G) = \sum_{r=0}^{K-1} \sum_{i, j = 1}^n d_i^r A_{ij} d_j^{K-r} A_{ji} = -\sum_{r=0}^{K-1} \sum_{i, j = 1}^n d_i^r d_j^{K-r} A_{ij}^2 \le 0$.

(2) For any polynomial $q$ of degree at most $p - 1$, put $s = 2u/\delta - 1$ ($du = \frac{\delta}{2}\, ds$) and expand $\hat q(s) = q(\delta(s + 1)/2) = \sum_{j=0}^{p-1} c_j P_j(s)$ with $c_j = \frac{2j+1}{2}\int_{-1}^1 \hat q(s) P_j(s)\, ds$. Then $\int_0^\delta K_p(u) q(u)\, du = \sum_{j=0}^{p-1} c_j (-1)^j = \hat q(-1) = q(0)$, proving the moment identities. By orthogonality, $\int_0^\delta K_p(u)^2\, du = \frac{1}{2\delta}\sum_{j=0}^{p-1} (2j+1)^2 \frac{2}{2j+1} = \frac{p^2}{\delta}$, and Cauchy--Schwarz gives $\int_0^\delta |K_p(u)|\, du \le \sqrt{\delta}\,\|K_p\|_2 = p$.

(3) We prove by induction on $m$ that $\operatorname{ad}_{H_L}^m(S^\alpha_i)$ is a sum of operators $X_\nu$, each supported on a set $R_\nu$ containing $i$ with $|R_\nu| \le m + 1$ and contained in the graph ball $B(i, m)$, such that $\sum_\nu \|X_\nu\|_\infty \le 4^m m!$. For $m = 0$, $R = \{i\}$ and $\|S^\alpha_i\|_\infty = 1$. Given the statement for $m$, each $R_\nu$ meets at most $4|R_\nu| \le 4(m + 1)$ bonds of $E(\Lambda_L)$ (since $\Lambda_L$ is $4$-regular); for each such bond $e$, $\|[h_e, X_\nu]\|_\infty \le 2\|h_e\|_\infty \|X_\nu\|_\infty = \|X_\nu\|_\infty$, and $[h_e, X_\nu]$ is supported on $R_\nu \cup e \subseteq B(i, m + 1)$ of size at most $m + 2$. Summing gives $\le 4(m + 1) \cdot 4^m m! = 4^{m+1}(m + 1)!$, proving the first inequality in (37).

Since $S^\alpha_i(\tau) = \sum_{m=0}^\infty \frac{\tau^m}{m!}\operatorname{ad}_{H_L}^m(S^\alpha_i)$, for $|\tau| \le 1/8$ we have $4|\tau| \le 1/2$, so $\|S^\alpha_i(\tau)\|_\infty \le \sum_{m=0}^\infty 2^{-m} = 2$. In $[S^\gamma_j(\tau_a), S^\alpha_i(\tau_b)] = \sum_{m, n \ge 0} \frac{\tau_a^m \tau_b^n}{m!\, n!}[\operatorname{ad}_{H_L}^m(S^\gamma_j), \operatorname{ad}_{H_L}^n(S^\alpha_i)]$, every term with $m + n < d = \mathrm{dist}(i, j)$ vanishes because $B(j, m) \cap B(i, n) = \emptyset$. Thus $\|[S^\gamma_j(\tau_a), S^\alpha_i(\tau_b)]\|_\infty \le 2\sum_{k=d}^\infty \sum_{m=0}^k (4|\tau_a|)^m (4|\tau_b|)^{k-m} \le 2\sum_{k=d}^\infty (k + 1) 2^{-k} = 4(d + 2) 2^{-d}$, since $\sum_{r=0}^\infty (d + 1 + r) 2^{-r} = 2(d + 1) + 2 = 2(d + 2)$. On $\Lambda_L$, there is $1$ site at distance $0$ and at most $4d$ sites at distance $d \ge 1$, so $\sum_j 4(d + 2) 2^{-d} \le 4\bigl(2 + 4\sum_{d=1}^\infty (d^2 + 2d) 2^{-d}\bigr) = 4(2 + 4(6 + 4)) = 168$.

In (38), $(e^{\frac{u}{2} H_L} S^+_i e^{-u H_L} S^-_i e^{\frac{u}{2} H_L})^\dagger = e^{\frac{u}{2} H_L} S^+_i e^{-u H_L} S^-_i e^{\frac{u}{2} H_L}$ and $K_p$ is real, so $\tilde q_i$ is Hermitian; since $P_x$ commutes with $H_L$ and swaps $S^+_i \leftrightarrow S^-_i$, $P_x \tilde q_i P_x = -\tilde q_i$. Expand $\frac{1}{2}(S^+_i(u/2) S^-_i(-u/2) - S^-_i(u/2) S^+_i(-u/2)) = \sum_{k=0}^\infty u^k C_{i, k}$. At $k = 0$, $C_{i, 0} = \frac{1}{2}(S^+_i S^-_i - S^-_i S^+_i) = S^z_i$. For $k \ge 1$, by (37), $\|C_{i, k}\|_\infty \le \sum_{m=0}^k 2^{-k} 4^m 4^{k-m} = (k + 1) 2^k$. By part 2, $\int_0^\delta K_p(u) u^k\, du$ equals $1$ for $k = 0$ and $0$ for $1 \le k \le p - 1$. With $\delta = 1/16$, $\delta \cdot 2 = 1/8$, so

$$
\|\tilde q_i - S^z_i\|_\infty \le \|K_p\|_1 \sum_{k=p}^\infty (k + 1) 8^{-k} \le p \cdot 8^{-p} \sum_{r=0}^\infty (p + 1 + r) 8^{-r} = p \cdot 8^{-p}\Bigl(\frac{8}{7}(p + 1) + \frac{8}{49}\Bigr) \le 2 p(p + 1) 8^{-p}. \qquad \square
$$

**Lemma 6.2 (Smoothed $S^z$ susceptibility and upper bound on charge variance).**
*Fix $L \in 4\mathbb{N}$, $\delta = 1/16$, an integer $p \ge 1$, and real weights $\sigma_0, \dots, \sigma_{L-1} \in \mathbb{R}$. Put $\widetilde M = \sum_{x, y \in \mathbb{Z}/L\mathbb{Z}} \sigma_x \tilde q_{x, y}$. Letting $\{|n\rangle\}$ be an orthonormal eigenbasis of $H_L$ with $E_n = E_0 + \varepsilon_n$ ($|0\rangle = \Omega_L$),*

$$
\sum_{n \ge 1} \frac{|\langle n | \widetilde M | \Omega_L \rangle|^2}{\varepsilon_n} \;\le\; 336\, p^2 L \sum_{x = 0}^{L - 1} \sigma_x^2.
\tag{39}
$$

*Consequently, for every $L \in 4\mathbb{N}$ and every $m \in \{1, \dots, L - 1\}$ with $k_m = 2\pi m/L$,*

$$
\|S^z_{(k_m, 0)} \Omega_L\|^2 \;\le\; 424\, L^2 (\ln L) \sin(\pi m/L), \qquad \operatorname{Var}_{\Omega_L}(S^z_{A_L}) \;\le\; 424\, L (\ln L)^2, \qquad H_{\mathrm{Sh}}(S^z_{A_L}) \;\le\; \frac{1}{2}\ln L + \ln\ln L + 5.
\tag{40}
$$

*Proof.* Set $K = L/2$ and choose an integer $M_s \ge 1$, putting $\beta = 2 M_s \delta$. For an integer $N_b \ge 1$, put $\eta = \delta / N_b$ and $N_t = 2 M_s N_b = \beta / \eta$. Use the odd-row-flipped row transfer matrix $T$ of Lemma 3.2 (equations (26)--(27)) with $L_x = L_y = L$, and put $P = T^T T$ on $\mathcal{V} = (\mathbb{R}^3)^{\otimes (\mathbb{Z}/L\mathbb{Z} \times \{1, \dots, N_t\})}$. Writing $Z_{N_b} = \operatorname{Tr}(P^K) = \sum_{\mathbf{b}, \mathbf{a}} \prod_{q=0}^{K-1} T_{\mathbf{a}^{(q)}, \mathbf{b}^{(q)}} T_{\mathbf{a}^{(q)}, \mathbf{b}^{(q+1)}}$, the factor $T_{\mathbf{a}^{(q)}, \mathbf{b}^{(q)}}$ represents odd row $y = 2q + 1$ and $T_{\mathbf{a}^{(q)}, \mathbf{b}^{(q+1)}}$ represents even row $y = 2q + 2$, so the index $\mathbf{b}^{(q)}$ lies on the vertical bond layer between even row $2q$ (first slot of a matrix inserted before $P^{(q)}$) and odd row $2q + 1$ (second slot).

On each single-link factor $\mathbb{R}^3$ with standard basis $|0\rangle, |1\rangle, |2\rangle$, let $c^\dagger_{x, t, a} = |a\rangle\langle 0|_{x, t}$ and $c_{x, t, a} = |0\rangle\langle a|_{x, t}$ ($a \in \{1, 2\}$). Define the centered discrete time-pair domain

$$
D_{N_b} = \bigl\{(s, r) \in \mathbb{Z}^2 : 1 \le s < r \le 2 N_b,\; r - s \le N_b,\; N_b \le s + r \le 3 N_b\bigr\},
$$

and for $x \in \mathbb{Z}/L\mathbb{Z}$ and $m \in \{0, \dots, M_s - 1\}$ define

$$
B^\dagger_{x, m} = \sum_{(s, r) \in D_{N_b}} \eta\, K_p\bigl((r - s)\eta\bigr)\bigl(c^\dagger_{x, 2m N_b + r, 1} c^\dagger_{x, 2m N_b + s, 2} - c^\dagger_{x, 2m N_b + r, 2} c^\dagger_{x, 2m N_b + s, 1}\bigr), \qquad B_{x, m} = (B^\dagger_{x, m})^T.
$$

Set $G = \sum_{x=0}^{L-1} \sigma_x \sum_{m=0}^{M_s - 1} (B^\dagger_{x, m} - B_{x, m})$, which is real skew-symmetric on $\mathcal{V}$. By Lemma 6.1(1),

$$
\sum_{q_1 = 0}^{K - 1} \sum_{q_2 = 0}^{K - 1} \mathcal{W}_{q_1, q_2} := K \sum_{r = 0}^{K - 1} \operatorname{Tr}\bigl(P^r G P^{K - r} G\bigr) \;\le\; 0,
$$

where $\mathcal{W}_{q_1, q_2}$ inserts $G$ on layer $q_1$ and $G$ on layer $q_2$ (and $G^2$ on layer $q_1$ when $q_1 = q_2$).

Consider the action of a single operator $B^\dagger_{x, m} - B_{x, m}$ on layer $q$ (connecting even row $2q$ to odd row $2q + 1$). Each term $c^\dagger_{x, t_2, 1} c^\dagger_{x, t_1, 2}$ fixes row index $(1, 2)$ and column index $(0, 0)$, so it replaces the link sum at $(x, t_2)$ and $(x, t_1)$ by $A_{x, 2q, 1} = \sqrt{\eta/2}\, S^+_{x, 2q}$ at bin $t_2$ and $A_{x, 2q, 2} = \sqrt{\eta/2}\, S^-_{x, 2q}$ at bin $t_1$ (with $t_2 > t_1$, so $t_2$ stands to the left of $t_1$ in (27)), leaving $I$ on row $2q + 1$. Each term $-c_{x, t_2, 1} c_{x, t_1, 2}$ inserts $-\frac{\eta}{2} S^+_{x, 2q+1}$ (at $t_2$) and $S^-_{x, 2q+1}$ (at $t_1$) on the $\sigma^x$-flipped odd row $2q + 1$, leaving $I$ on row $2q$. Undoing the $\sigma^x$ flip on odd rows exchanges $S^+ \leftrightarrow S^-$ and changes the overall sign back to $+$, so $-B_{x, m}$ inserts the exact same unflipped operator $\frac{\eta^2}{2} K_p((r - s)\eta)(S^+_{x, 2q+1} S^-_{x, 2q+1} - S^-_{x, 2q+1} S^+_{x, 2q+1})$ on row $2q + 1$.

Now send $N_b \to \infty$ at fixed $L, M_s, \delta, p$ (hence fixed matrix dimension $2^{L^2}$ and uniformly bounded polynomial $|K_p|$ on $[0, \delta]$). Letting $S_{N_b} = e^{-\frac{\eta}{2} H_{\mathrm{hor}}} \bigl(\prod_{\text{even } q, x} (I - \eta \tilde h_{\{(x,2q),(x,2q+1)\}})\bigr) \bigl(\prod_{\text{odd } q, x} (I - \eta \tilde h)\bigr) e^{-\frac{\eta}{2} H_{\mathrm{hor}}}$ be the single-bin full-lattice operator, we have $\|S_{N_b} - e^{-\eta \tilde H_L}\|_\infty = O(\eta^2)$, so by telescoping $\|S_{N_b}^k - e^{-k\eta \tilde H_L}\|_\infty = O(k \eta^2) = O(\eta)$ uniformly over $0 \le k \le N_t$. Modifying $O(1)$ bins replaces $I - \eta \tilde h_e$ by $I$ (or a local spin operator of norm $\le 1$) with an $O(\eta)$ error per modified bin. On the continuous diamond $D = \{(\tau_1, \tau_2) \in [0, 2\delta]^2 : 0 < \tau_2 - \tau_1 \le \delta,\; \delta \le \tau_1 + \tau_2 \le 3\delta\}$, changing variables to $t_c = (\tau_1 + \tau_2)/2 \in [\delta/2, 3\delta/2]$ and $u = \tau_2 - \tau_1 \in (0, \delta]$ (Jacobian $1$, mapping $[\delta/2, 3\delta/2] \times (0, \delta]$ onto $D$) gives

$$
\iint_D K_p(\tau_2 - \tau_1)\,\frac{1}{2}\bigl(S^+_i(\tau_2) S^-_i(\tau_1) - S^-_i(\tau_2) S^+_i(\tau_1)\bigr)\, d\tau_1\, d\tau_2 = \int_{\delta/2}^{3\delta/2} e^{t H_L} \tilde q_i e^{-t H_L}\, dt.
$$

Classify every pair of terms in $\sum_{q_1, q_2} \mathcal{W}_{q_1, q_2}$ by collisions on the same tensor factor $(q, x, t)$ of $\mathcal{V}$ (only possible when $q_1 = q_2$, $x_1 = x_2$, and $m_1 = m_2$, since distinct $m$ use disjoint time bins $\{2m N_b + 1, \dots, (2m + 2)N_b\}$):

1. *Zero collisions* (all $q_1 \ne q_2$; all $x_1 \ne x_2$ or $m_1 \ne m_2$; and $q_1 = q_2, x_1 = x_2, m_1 = m_2$ with $\{s, r\} \cap \{s', r'\} = \emptyset$). Each of the four bins contributes $\sqrt{\eta/2}$ (total $\eta^2/4$), combining with $\eta^2 K_p K_p$ into a four-dimensional Riemann sum with weight $\eta^4$. (Missing equal-time diagonals have $O(N_b^3)$ points and contribute $O(\eta) \to 0$.) Let $I_m = [(2m + 1/2)\delta, (2m + 3/2)\delta]$, $D_m = D + (2m\delta, 2m\delta)$, and $\widetilde M(t) = e^{t H_L} \widetilde M e^{-t H_L}$. For $m_1 \ne m_2$, the intervals $[2m_1\delta, (2m_1 + 2)\delta]$ and $[2m_2\delta, (2m_2 + 2)\delta]$ are disjoint, so the limit is $Z_L(\beta)\int_{I_{m_1}}\int_{I_{m_2}} \langle \mathcal{T}_{\mathrm{grp}}[\widetilde M(t_1)\widetilde M(t_2)] \rangle_\beta\, dt_1\, dt_2$, where $\mathcal{T}_{\mathrm{grp}}[\widetilde M(t_1)\widetilde M(t_2)]$ puts the larger time on the left. For $m_1 = m_2 = m$, by time-translation invariance of the trace, the limit equals $Z_L(\beta) J_{\mathrm{same}}$ (independent of $m$), where
   $$
   J_{\mathrm{same}} = \sum_{i, j \in \Lambda_L} \sigma_{x_i}\sigma_{x_j} \iint_D d\tau_1 d\tau_2 \iint_D d\tau'_1 d\tau'_2\, K_p(\tau_2 - \tau_1) K_p(\tau'_2 - \tau'_1)\,\frac{1}{4}\sum_{\alpha, \gamma \in \{+, -\}} \alpha\gamma\,\bigl\langle \mathcal{T}\bigl[S^\alpha_i(\tau_2) S^{-\alpha}_i(\tau_1) S^\gamma_j(\tau'_2) S^{-\gamma}_j(\tau'_1)\bigr]\bigr\rangle_\beta,
   $$
   with $\mathcal{T}$ ordering the four operators from largest time (left) to smallest time (right).
2. *Collisions in $B^\dagger B^\dagger$ and $B B$:* these vanish identically because $(c^\dagger_{x, t, a})(c^\dagger_{x, t, a'}) = 0$.
3. *Collisions in $-B^\dagger B$:* at a shared slot $t$, $c^\dagger_{x, t, a} c_{x, t, a'} = |a\rangle\langle a'|_{x, t}$ inserts $\sqrt{\eta/2}$ on row $2q$ and $\sqrt{\eta/2}$ on row $2q + 1$, giving an extra factor $O(\eta)$. Single collisions ($O(N_b^3)$ triples) carry weight $O(\eta^2 \cdot \eta \cdot \eta) = O(\eta^4)$, summing to $O(\eta) \to 0$; full collisions ($O(N_b^2)$ pairs) carry weight $O(\eta^2 \cdot \eta^2) = O(\eta^4)$, summing to $O(\eta^2) \to 0$.
4. *Full collision in $-B_{x, m} B^\dagger_{x, m}$* ($r = r'$ and $s = s'$): since $c_{t, a} c^\dagger_{t, a'} = \delta_{a, a'} |0\rangle\langle 0|_t$, $(c_{r, 1} c_{s, 2} - c_{r, 2} c_{s, 1})(c^\dagger_{r, 1} c^\dagger_{s, 2} - c^\dagger_{r, 2} c^\dagger_{s, 1}) = 2 |0\rangle\langle 0|_r |0\rangle\langle 0|_s$. Multiplying by $-\eta^2 K_p((r - s)\eta)^2$ and summing over $(s, r) \in D_{N_b}$ gives the limit $-2 Z_L(\beta) \iint_D K_p(\tau_2 - \tau_1)^2\, d\tau_1\, d\tau_2 = -2\delta \|K_p\|_2^2 Z_L(\beta) = -2 p^2 Z_L(\beta)$ by Lemma 6.1(2).
5. *Single collisions in $-B_{x, m} B^\dagger_{x, m}$:* there are four disjoint cases: $r = r'$ ($s \ne s'$), $s = s'$ ($r \ne r'$), $r = s'$ ($s < r = s' < r'$), and $s = r'$ ($s' < s = r' < r$). In each case the shared slot gives $|0\rangle\langle 0|$ (inserting $I$ on both rows) and the remaining two slots produce a sum of two terms of the form $\pm |a\rangle\langle 0|$ and $|0\rangle\langle a|$ ($a = 1, 2$), each weighted by $\eta^2 K_p K_p \cdot (\sqrt{\eta/2})^2 = \frac{1}{2}\eta^3 K_p K_p$. Passing to $N_b \to \infty$, each term yields an expectation $\langle \mathcal{T}[X(\tau_a) Y(\tau_b)] \rangle_\beta$ with $\|X\|_\infty = \|Y\|_\infty = 1$ and $0 \le \tau_a, \tau_b \le 2\delta$. By Hölder's inequality for Schatten norms, for any $0 \le \Delta = |\tau_a - \tau_b| < \beta$, $|\operatorname{Tr}(e^{-(\beta - \Delta) H_L} X e^{-\Delta H_L} Y)| \le \|e^{-(\beta - \Delta) H_L}\|_{\beta/(\beta - \Delta)} \|X\|_\infty \|e^{-\Delta H_L}\|_{\beta/\Delta} \|Y\|_\infty = Z_L(\beta)$. Adding the two $a \in \{1, 2\}$ terms cancels the factor $1/2$, so for example the $r = r'$ case has modulus at most $Z_L(\beta) \iiint_{(\tau_1, \tau_2) \in D,\, (\tau'_1, \tau_2) \in D} |K_p(\tau_2 - \tau_1)|\, |K_p(\tau_2 - \tau'_1)|\, d\tau_1\, d\tau'_1\, d\tau_2$. Setting $u = \tau_2 - \tau_1 \in (0, \delta]$ and $u' = \tau_2 - \tau'_1 \in (0, \delta]$, the condition $\tau_1 + \tau_2 = 2\tau_2 - u \in [\delta, 3\delta]$ restricts $\tau_2$ to an interval of length $\delta$, so this integral is at most $\delta \|K_p\|_1^2 \le \delta p^2$. All four cases give the same bound, contributing at most $4\delta p^2 Z_L(\beta)$ in total.

Summing the collision bounds (4) and (5) over all $K = L/2$ layers, $M_s$ slabs, and $x \in \mathbb{Z}/L\mathbb{Z}$ (with weight $\sigma_x^2$), and dividing by $Z_L(\beta) > 0$, gives

$$
\sum_{\substack{m_1, m_2 = 0 \\ m_1 \ne m_2}}^{M_s - 1} \int_{I_{m_1}} \int_{I_{m_2}} \bigl\langle \mathcal{T}_{\mathrm{grp}}[\widetilde M(t_1)\widetilde M(t_2)] \bigr\rangle_\beta\, dt_1\, dt_2 + M_s J_{\mathrm{same}} \;\le\; \frac{L}{2} M_s (2 + 4\delta) p^2 \sum_x \sigma_x^2 = \frac{9}{8}\, p^2 M_s L \sum_x \sigma_x^2.
$$

Next, compare $J_{\mathrm{same}}$ with $J_{\mathrm{grp}} = \int_{I_0}\int_{I_0} \langle \mathcal{T}_{\mathrm{grp}}[\widetilde M(t_1)\widetilde M(t_2)] \rangle_\beta\, dt_1\, dt_2$. Write $t_1 = (\tau_1 + \tau_2)/2$ and $t_2 = (\tau'_1 + \tau'_2)/2$. When $t_1 \ge t_2$, we have $\tau_2 > \tau'_1$ (since $\tau_1 < \tau_2$ and $\tau'_1 < \tau'_2$), so only three orderings occur: (i) $\tau'_1 < \tau'_2 \le \tau_1 < \tau_2$, where $\mathcal{T}$ coincides with $S^\alpha_i(\tau_2) S^{-\alpha}_i(\tau_1) S^\gamma_j(\tau'_2) S^{-\gamma}_j(\tau'_1)$ (difference $0$); (ii) $\tau'_1 \le \tau_1 < \tau'_2 \le \tau_2$, where the difference is $S^\alpha_i(\tau_2)[S^\gamma_j(\tau'_2), S^{-\alpha}_i(\tau_1)] S^{-\gamma}_j(\tau'_1)$; and (iii) $\tau_1 < \tau'_1 < \tau'_2 < \tau_2$, where the difference is $S^\alpha_i(\tau_2)\bigl([S^\gamma_j(\tau'_2), S^{-\alpha}_i(\tau_1)] S^{-\gamma}_j(\tau'_1) + S^\gamma_j(\tau'_2)[S^{-\gamma}_j(\tau'_1), S^{-\alpha}_i(\tau_1)]\bigr)$. Because all four times lie in $[0, 2\delta] = [0, 1/8]$, $|\langle O \rangle_\beta| \le \|O\|_\infty$, and Lemma 6.1(3) gives $\|S(\tau)\|_\infty \le 2$ and $\|[S(\tau_a), S(\tau_b)]\|_\infty \le 4(d + 2) 2^{-d}$, the difference has operator norm at most $8 \cdot 4(\mathrm{dist}(i, j) + 2) 2^{-\mathrm{dist}(i, j)}$ in all cases (and symmetrically for $t_2 > t_1$). Using $|\sigma_{x_i}\sigma_{x_j}| \le \frac{1}{2}(\sigma_{x_i}^2 + \sigma_{x_j}^2)$, $\sum_j 4(\mathrm{dist}(i, j) + 2) 2^{-\mathrm{dist}(i, j)} \le 168$, $8 \cdot 168 = 1344$, and $\iint_D |K_p(\tau_2 - \tau_1)|\, d\tau_1\, d\tau_2 = \delta \|K_p\|_1 \le \delta p = p/16$, we obtain

$$
|J_{\mathrm{same}} - J_{\mathrm{grp}}| \;\le\; \frac{1344}{256}\, p^2 L \sum_x \sigma_x^2.
$$

Since $\frac{9}{8} + \frac{1344}{256} = 6.375 < 7$ (Check 4),

$$
\sum_{m_1, m_2 = 0}^{M_s - 1} \int_{I_{m_1}} \int_{I_{m_2}} \bigl\langle \mathcal{T}_{\mathrm{grp}}[\widetilde M(t_1)\widetilde M(t_2)] \bigr\rangle_\beta\, dt_1\, dt_2 \;\le\; 7\, p^2 M_s L \sum_x \sigma_x^2.
$$

Expand the left-hand side in the eigenbasis $\{|n\rangle\}$ of $H_L$. Since $\widetilde M$ is Hermitian, for $t_1 \ge t_2$ we have $\langle \widetilde M(t_1)\widetilde M(t_2) \rangle_\beta = \frac{1}{Z_L(\beta) e^{\beta E_0}} \sum_{a, b \ge 0} e^{-(\beta - (t_1 - t_2))\varepsilon_a} e^{-(t_1 - t_2)\varepsilon_b} |\langle a | \widetilde M | b \rangle|^2 \ge 0$. Note $\langle 0 | \widetilde M | 0 \rangle = 0$ because $P_x \Omega_L = \Omega_L$ and $P_x \widetilde M P_x = -\widetilde M$. Dropping the nonnegative terms with $a \ge 1$, dividing by $M_s$, and sending $M_s \to \infty$ (with $Z_L(\beta) e^{\beta E_0} \to 1$ by Theorem 1(1), and the sum over $b = n \ge 1$ finite), each $n \ge 1$ gets the coefficient $\frac{\delta}{\varepsilon_n}\bigl(f_{\mathrm{diag}}(x_n) + f_{\mathrm{off}}(x_n)\bigr)$ with $x_n = \delta \varepsilon_n > 0$: from the $M_s$ diagonal slabs ($m_1 = m_2$),

$$
\int_0^\delta \int_0^\delta e^{-\varepsilon_n |t_1 - t_2|}\, dt_1\, dt_2 = \frac{2}{\varepsilon_n}\Bigl(\delta - \frac{1 - e^{-x_n}}{\varepsilon_n}\Bigr) = \frac{\delta}{\varepsilon_n}\, f_{\mathrm{diag}}(x_n), \qquad f_{\mathrm{diag}}(x) = 2\Bigl(1 - \frac{1 - e^{-x}}{x}\Bigr),
$$

and from the off-diagonal slabs ($r = |m_1 - m_2| \in \{1, \dots, M_s - 1\}$, $2(M_s - r)$ pairs each),

$$
\lim_{M_s \to \infty} \sum_{r=1}^{M_s - 1} \frac{2(M_s - r)}{M_s} e^{-2r x_n} \frac{(1 - e^{-x_n})(e^{x_n} - 1)}{\varepsilon_n^2} = \frac{2}{\varepsilon_n^2}\cdot \frac{e^{-x_n}(1 - e^{-x_n})^2}{1 - e^{-2x_n}} = \frac{\delta}{\varepsilon_n}\, f_{\mathrm{off}}(x_n), \qquad f_{\mathrm{off}}(x) = \frac{2}{e^x + 1}\cdot \frac{1 - e^{-x}}{x}.
$$

Both $f_{\mathrm{diag}}(x)$ and $f_{\mathrm{off}}(x)$ are positive on $(0, \infty)$. Because $\frac{1 - e^{-x}}{x} = \int_0^1 e^{-sx}\, ds$ is strictly decreasing on $(0, \infty)$, $f_{\mathrm{off}}$ is strictly decreasing and $f_{\mathrm{diag}}$ is strictly increasing. For $x \in (0, 1]$, $f_{\mathrm{off}}(x) \ge f_{\mathrm{off}}(1) = \frac{2(e - 1)}{e(e + 1)} > 1/3$; for $x > 1$, $f_{\mathrm{diag}}(x) \ge f_{\mathrm{diag}}(1) = 2/e > 1/3$ (Check 4). Thus $\frac{\delta}{3}\sum_{n \ge 1} |\langle n | \widetilde M | \Omega_L \rangle|^2 / \varepsilon_n \le 7 p^2 L \sum_x \sigma_x^2$. Multiplying by $3/\delta = 48$ ($7 \cdot 48 = 336$) gives (39).

To deduce (40), fix $L \in 4\mathbb{N}$ and set $p = \lceil 3\ln L \rceil$. Since $\ln 4 > 1$ (Check 4) and $3\ln 4 > 4$, we have $5 \le p < 4\ln L$. For all $p \ge 5$, $2 p(p + 1) 2^{-p} \le 15/8 < 2$ (as $\frac{(p+1)(p+2)}{2 p(p+1)} = \frac{p+2}{2p} < 1$), and $4^{-p} \le L^{-6\ln 2} \le L^{-4}$ since $6\ln 2 > 4$ (Check 4). Hence $\|\tilde q_i - S^z_i\|_\infty \le 2 L^{-4}$ by Lemma 6.1(3). For any weights with $|\sigma_x| \le 1$, putting $M = \sum_{x, y} \sigma_x S^z_{x, y}$ gives $\|\widetilde M - M\|_\infty \le 2 L^{-2}$. Since $\|H_L\|_\infty \le 2L^2 \cdot \frac{1}{2} = L^2$, we have $\|(H_L - E_0)^{1/2}\|_\infty \le \sqrt{2}\, L$, so $\|(H_L - E_0)^{1/2}(\widetilde M - M)\Omega_L\| \le 2\sqrt{2}\, L^{-1} < 1$ (Check 4). On each bond $e = \{i, j\}$, $[S^z_i + S^z_j, h_e] = 0$ and $[S^z_i, [h_e, S^z_i]] = w_e$, so summing over bonds gives $2\|(H_L - E_0)^{1/2} M \Omega_L\|^2 = \langle [M, [H_L, M]] \rangle = L w_L \sum_{x=0}^{L-1} (\sigma_{x+1} - \sigma_x)^2 \le \frac{L}{2}\sum_{x=0}^{L-1} (\sigma_{x+1} - \sigma_x)^2$.

Now fix $m \in \{1, \dots, L - 1\}$, $k_m = 2\pi m/L$, and note $L \sin(\pi m/L) \ge 2$. First suppose $m \ne L/2$, and take $M_c$ with $\sigma_x = \cos(k_m x)$ and $M_s$ with $\sigma_x = \sin(k_m x)$, so $\sum_x \sigma_x^2 = L/2$ and $\sum_x (\sigma_{x+1} - \sigma_x)^2 = 2L\sin^2(\pi m/L)$. Then $\|(H_L - E_0)^{1/2} M_c \Omega_L\| \le \frac{1}{\sqrt{2}} L\sin(\pi m/L)$, so $\|(H_L - E_0)^{1/2} \widetilde M_c \Omega_L\| \le (\frac{1}{\sqrt{2}} + \frac{1}{2}) L\sin(\pi m/L) < 2 L\sin(\pi m/L)$ (Check 4). By (39) and $\sqrt{168} < 13$, Cauchy--Schwarz yields (since $\langle 0 | \widetilde M_c | 0 \rangle = 0$)

$$
\|\widetilde M_c \Omega_L\|^2 \;\le\; \bigl(13 p L\bigr)\bigl(2 L \sin(\pi m/L)\bigr) \;=\; 26 p L^2 \sin(\pi m/L) \;\le\; 104\, L^2 (\ln L) \sin(\pi m/L).
$$

Hence $\|M_c \Omega_L\|^2 \le 2\|\widetilde M_c \Omega_L\|^2 + 2(2 L^{-2})^2 \le 212\, L^2 (\ln L)\sin(\pi m/L)$ (since $8 L^{-4} \le 1/32 < 4 L^2 (\ln L)\sin(\pi m/L)$). The identical bound holds for $M_s$. Because $M_c, M_s, \Omega_L$ are real in the $S^z$ basis, $\langle M_c \Omega_L, M_s \Omega_L \rangle \in \mathbb{R}$, so $\|S^z_{(k_m, 0)}\Omega_L\|^2 = \|(M_c - i M_s)\Omega_L\|^2 = \|M_c \Omega_L\|^2 + \|M_s \Omega_L\|^2 \le 424\, L^2 (\ln L)\sin(\pi m/L)$. If $m = L/2$, then $M_s = 0$, $\sigma_x = (-1)^x$, $\sum_x \sigma_x^2 = L$, $\sum_x (\sigma_{x+1} - \sigma_x)^2 = 4L$, $\|(H_L - E_0)^{1/2} M_c \Omega_L\| \le L$, so $\|(H_L - E_0)^{1/2}\widetilde M_c \Omega_L\| \le L + 1 \le 2L$, and $\sqrt{336} < 19$ ($19^2 = 361 > 336$, Check 4), giving $\|\widetilde M_c \Omega_L\|^2 \le 38 p L^2 \le 152\, L^2 \ln L$ and $\|M_c \Omega_L\|^2 \le 304\, L^2 \ln L + 8 L^{-4} \le 424\, L^2 (\ln L)\sin(\pi/2)$.

Substituting into (35) with $a = z$ and $S^z_{A_L}\Omega_L = \frac{1}{2}(S^z_{A_L} - S^z_{B_L})\Omega_L$, pairing $2j + 1$ with $L - (2j + 1)$, and using $\sin(\pi(2j+1)/L) \ge 2(2j+1)/L$ gives

$$
\operatorname{Var}_{\Omega_L}(S^z_{A_L}) \le 848 (\ln L) \sum_{j=0}^{L/4-1} \frac{1}{\sin(\pi(2j+1)/L)} \le 424\, L (\ln L)\sum_{j=0}^{L/4-1} \frac{1}{2j + 1} \le 424\, L (\ln L)\Bigl(1 + \frac{1}{2}\ln\frac{L}{2}\Bigr) \le 424\, L (\ln L)^2,
$$

using $1 + \frac{1}{2}\ln(L/2) = (1 - \frac{1}{2}\ln 2) + \frac{1}{2}\ln L \le \ln L$ for $L \ge 4$ (Check 4: $1 - \frac{1}{2}\ln 2 < \frac{1}{2}\ln 4$). Finally, let $X = S^z_{A_L}$ (integer-valued, $\mathbb{E}[X] = 0$) and let $U \sim \mathrm{Unif}[-1/2, 1/2]$ be independent of $X$; then $Y = X + U$ has density $f(y) = p_{\lfloor y + 1/2 \rfloor}$ with differential entropy $-\int f\ln f = H_{\mathrm{Sh}}(S^z_{A_L})$ and variance $\sigma^2 = \operatorname{Var}_{\Omega_L}(S^z_{A_L}) + 1/12 \le 451\, L (\ln L)^2$. Nonnegativity of $\int f \ln(f / g_{\sigma^2})$ against the centered Gaussian density $g_{\sigma^2}$ gives $H_{\mathrm{Sh}}(S^z_{A_L}) \le \frac{1}{2}\ln(2\pi e \sigma^2) \le \frac{1}{2}\ln L + \ln\ln L + \frac{1}{2}\ln(902\pi e) \le \frac{1}{2}\ln L + \ln\ln L + 5$ (Check 4). $\square$

---

## 7. Lee--Yang zero-freeness, sharp spectral gap, and proof of Theorem 4(1)--(2)

**Lemma 7.1 (Lee--Yang zero-freeness, full and single-slice).**
*Let $\mathbb{H}_+ = \{z \in \mathbb{C} : \operatorname{Re} z > 0\}$ and $\mathbb{D} = \{z \in \mathbb{C} : |z| < 1\}$. For every $L \in 4\mathbb{N}$, every $\beta > 0$, and every nonempty $S \subseteq \Lambda_L$,*

$$
Z_L(\beta, h) \ne 0 \quad (h \in \mathbb{H}_+), \qquad \text{and} \qquad \bigl\langle \Omega_L \big| e^{x S^x_S} \big| \Omega_L \bigr\rangle \ne 0 \quad (x \in \mathbb{H}_+).
\tag{41}
$$

*Proof.* Rotate by $W_1^{\otimes \Lambda_L}$ as in (28), sending $S^x_i \mapsto \sigma^z_i / 2$ and each bond term $h_e \mapsto -\frac{1}{4}(\sigma^z_i \sigma^z_j + \sigma^x_i \sigma^x_j)$. For $\tau > 0$, in the $\sigma^z$ basis $\{|00\rangle, |01\rangle, |10\rangle, |11\rangle\}$ (where $\sigma^z |s\rangle = (-1)^s |s\rangle$), the two-site gate $G_e(\tau) = e^{\frac{\tau}{4}(\sigma^z_1 \sigma^z_2 + \sigma^x_1 \sigma^x_2)}$ has block entries $\begin{pmatrix} a & c \\ c & a \end{pmatrix}$ on $\{|00\rangle, |11\rangle\}$ and $\begin{pmatrix} b & d \\ d & b \end{pmatrix}$ on $\{|01\rangle, |10\rangle\}$, where $a = \frac{e^{\tau/2} + 1}{2}$, $b = \frac{1 + e^{-\tau/2}}{2}$, $c = \frac{e^{\tau/2} - 1}{2}$, $d = \frac{1 - e^{-\tau/2}}{2}$. Note $b, c, d > 0$ and $b + c + d = a$. Its multilinear polynomial is

$$
P(x_1, x_2, x_3, x_4) = \sum_{s_1, s_2, t_1, t_2 \in \{0, 1\}} \langle s_1 s_2 | G_e(\tau) | t_1 t_2 \rangle\, x_1^{s_1} x_2^{s_2} x_3^{t_1} x_4^{t_2} = U(x_2, x_3, x_4) + x_1 V(x_2, x_3, x_4),
$$

with $U = a + b x_2 x_4 + c x_3 x_4 + d x_2 x_3$ and $V = a x_2 x_3 x_4 + b x_3 + c x_2 + d x_4$. For any $\epsilon > 0$, define $U_\epsilon, V_\epsilon$ by replacing $a$ with $a + \epsilon$. On $\overline{\mathbb{D}}^3$, $|U_\epsilon| \ge a + \epsilon - (b + c + d) = \epsilon > 0$; on the torus $\mathbb{T}^3 = \{|x_j| = 1\}$, $V_\epsilon(x_2, x_3, x_4) = x_2 x_3 x_4 \overline{U_\epsilon(x_2, x_3, x_4)}$, so $|V_\epsilon / U_\epsilon| = 1$. Applying the one-variable maximum modulus principle successively in $x_2, x_3, x_4$ gives $|V_\epsilon| \le |U_\epsilon|$ on $\overline{\mathbb{D}}^3$. Letting $\epsilon \to 0^+$ yields $|V| \le |U|$ on $\overline{\mathbb{D}}^3$. For $(x_1, x_2, x_3, x_4) \in \mathbb{D}^4$, $|U| > a - (b + c + d) = 0$, hence $|P| \ge |U| - |x_1|\,|V| \ge (1 - |x_1|)|U| > 0$.

Next, observe the Asano contraction: if a polynomial $Q(u, v, \mathbf{w})$ (multilinear in $u, v$) is nonvanishing on $\mathbb{D}^{2 + k}$, then fixing $\mathbf{w} \in \mathbb{D}^k$ and writing $Q(u, v, \mathbf{w}) = \alpha + \beta u + \gamma v + \delta u v$, we have $\alpha = Q(0, 0, \mathbf{w}) \ne 0$ and $q(\zeta) = Q(\zeta, \zeta, \mathbf{w}) = \alpha + (\beta + \gamma)\zeta + \delta\zeta^2 \ne 0$ on $\mathbb{D}$. If $\delta = 0$, then $\alpha + \delta z = \alpha \ne 0$; if $\delta \ne 0$, the two roots $\zeta_1, \zeta_2$ of $q$ satisfy $|\zeta_1|, |\zeta_2| \ge 1$, so $|\alpha/\delta| = |\zeta_1 \zeta_2| \ge 1$, giving $\alpha + \delta z \ne 0$ for all $z \in \mathbb{D}$.

Take the four edge-disjoint perfect matchings $E_1, E_2, E_3, E_4$ of Lemma 3.3 and an integer $M \ge 1$. For complex variables $\mathbf{z} = (z_{i, \ell}) \in \mathbb{D}^{\Lambda_L \times \{0, \dots, 4M - 1\}}$, define the diagonal operators $D_\ell(\mathbf{z}) = \bigotimes_{i \in \Lambda_L} \operatorname{diag}(1, z_{i, \ell})$ and the Trotter trace

$$
\mathcal{Z}_M(\mathbf{z}) = \operatorname{Tr}\Biggl[\prod_{m = 0}^{M - 1} \prod_{r = 1}^{4} \Bigl(D_{4m + r - 1}(\mathbf{z}) \prod_{e \in E_r} G_e(\beta / M)\Bigr)\Biggr].
$$

Because every site $i$ belongs to exactly one edge in each matching $E_r$, expanding the trace writes $\mathcal{Z}_M(\mathbf{z})$ as the result of applying $4 M N$ Asano contractions to the product of $2 M N$ polynomials $P$ (one per gate, in $8 M N$ distinct variables), each nonvanishing on $\mathbb{D}^4$. Hence $\mathcal{Z}_M(\mathbf{z}) \ne 0$ for all $\mathbf{z} \in \mathbb{D}^{4 M N}$.

Since $e^{h \sigma^z / 2} = e^{h/2}\operatorname{diag}(1, e^{-h})$, setting $z_{i, \ell} = e^{-\beta h / (4M)} \in \mathbb{D}$ for $h \in \mathbb{H}_+$ shows that $e^{\beta h N / 2} \mathcal{Z}_M(\mathbf{z}) \ne 0$ on $\mathbb{H}_+$. As $M \to \infty$, this converges locally uniformly on $\mathbb{C}$ to $Z_L(\beta, h)$ by Lie--Trotter; since $Z_L(\beta, 1) > 0$, Hurwitz's theorem gives $Z_L(\beta, h) \ne 0$ on $\mathbb{H}_+$. For the second claim in (41), fix $\eta > 0$ and $x \in \mathbb{H}_+$, and set $z_{i, 0} = e^{-x - \beta\eta/(4M)} \in \mathbb{D}$ for $i \in S$ and $z_{i, \ell} = e^{-\beta\eta/(4M)} \in \mathbb{D}$ for all other $(i, \ell)$. Sending $M \to \infty$ (Lie--Trotter + Hurwitz, positive at $x = 1$) shows $\operatorname{Tr}(e^{x S^x_S} e^{-\beta H_L(\eta)}) \ne 0$ on $\mathbb{H}_+$. Sending $\eta \to 0^+$ (locally uniform + Hurwitz, positive at $x = 1$) gives $\operatorname{Tr}(e^{x S^x_S} e^{-\beta H_L}) \ne 0$ on $\mathbb{H}_+$. Dividing by $Z_L(\beta)$ and sending $\beta \to \infty$ (using Theorem 1(1), locally uniform on $\mathbb{C}$ + Hurwitz, positive at $x = 1$) yields $\langle \Omega_L | e^{x S^x_S} | \Omega_L \rangle \ne 0$ on $\mathbb{H}_+$. $\square$

*Proof of Theorem 4(1).* Inequality (15) is Lemma 3.1. Taking $\beta_x = 0$ on $B_L$ and $h_x \equiv 0$, we have $\operatorname{Tr}(e^{-K}) = 2^{L^2/2}\operatorname{Tr}_{A_L}(e^{-K_A})$ and $\prod_{x=0}^{L-1} Z_L(\beta_x)^{1/L} = 2^{L^2/2}\prod_{x=0}^{L/2-1} Z_L(\beta_x)^{1/L}$, so canceling $2^{L^2/2}$ gives $\operatorname{Tr}_{A_L}(e^{-K_A}) \le \prod_{x=0}^{L/2-1} Z_L(\beta_x)^{1/L}$. By Gibbs's variational inequality $D(\rho_L \| e^{-K_A}/\operatorname{Tr}_{A_L} e^{-K_A}) \ge 0$, translation/$D_4$ symmetry ($\langle H_{\mathrm{col}, x} \rangle = \langle H_{x, x+1} \rangle = -L w_L$), and $E_0(L)/L = -2L w_L$,

$$
S_L \le \operatorname{Tr}(\rho_L K_A) + \frac{1}{L}\sum_{x=0}^{L/2-1} \ln Z_L(\beta_x) = L w_L\Biggl(\sum_{x=0}^{L/2-1} \beta_x - \sum_{x=0}^{L/2-2}\sqrt{\beta_x \beta_{x+1}}\Biggr) + L\sum_{x=0}^{L/2-1} \phi_L(\beta_x),
$$

which equals (16) upon expanding $\frac{1}{2}\sum_{x=-1}^{L/2-1} (\sqrt{\beta_{x+1}} - \sqrt{\beta_x})^2 = \sum_{x=0}^{L/2-1} \beta_x - \sum_{x=0}^{L/2-2}\sqrt{\beta_x \beta_{x+1}}$ (with $\beta_{-1} = \beta_{L/2} = 0$).

Choose a symmetric profile $\beta_x = \beta(\min(x + 1, L/2 - x))$ for $x \in \{0, \dots, L/2 - 1\}$ with $\beta(0) = 0$. Since each distance $d \in \{1, \dots, L/4\}$ appears twice, $\beta_{L/4 - 1} = \beta_{L/4}$, and $w_L \le 1/2$, (16) becomes $S_L \le L\bigl[\frac{1}{2}\sum_{d=1}^{L/4}(\sqrt{\beta(d)} - \sqrt{\beta(d-1)})^2 + 2\sum_{d=1}^{L/4} \phi_L(\beta(d))\bigr]$. If $\phi_L(\beta) \le C\beta^{-\gamma}$ on $[1, L]$ with $\gamma > 1$, put $\beta(d) = d^{(1 + 1/\gamma)/2} \in [1, L]$: by the mean value theorem, $\sqrt{\beta(d)} - \sqrt{\beta(d-1)} \le d^{(1/\gamma - 3)/4}$ for $d \ge 2$ (summable square since $1/\gamma - 3 < -2$) and $d^{-(\gamma + 1)/2}$ is summable since $\gamma + 1 > 2$, giving $S_L \le C' L$. If $\gamma = 1$ on $[1, L]$, put $\beta(d) = d$: $(\sqrt{d} - \sqrt{d-1})^2 \le 1/d$ and $\phi_L(d) \le C/d$, giving $S_L \le C' L \ln L$. If $\gamma \in (0, 1)$ on $[1, L^{2/(1+\gamma)}]$, then $\phi_L(\beta) \le \max(C, \ln 2)\,\beta^{-\gamma}$ on all of $(0, L^{2/(1+\gamma)}]$ (as $\phi_L(\beta) \le \ln 2$); putting $\theta = \frac{1 + \gamma}{2\gamma} > 1$ (so $\gamma\theta = \frac{1 + \gamma}{2} < 1$) and $\beta(d) = L^{\frac{2}{1+\gamma} - \theta} d^\theta \in (0, L^{2/(1+\gamma)}]$, we obtain $\sum_{d=1}^{L/4} (d^{\theta/2} - (d-1)^{\theta/2})^2 \le \frac{\theta^2}{4}\sum_{d=1}^{L/4} d^{\theta - 2} = O(L^{\theta - 1})$ and $\sum_{d=1}^{L/4} d^{-\gamma\theta} = O(L^{1 - \gamma\theta})$, so both terms in brackets are $O(L^{\frac{1 - \gamma}{1 + \gamma}})$ and $S_L \le C' L^{\frac{2}{1 + \gamma}}$. Finally, if $\lim_{\beta \to \infty}\limsup_L \phi_L(\beta) = 0$, taking constant $\beta(d) = \beta$ gives $\limsup_L S_L / L^2 \le \frac{1}{2}\limsup_L \phi_L(\beta) \to 0$. $\square$

*Proof of Theorem 4(2).* Fix $L \in 4\mathbb{N}$ ($N = L^2$) and $\beta > 0$. By Lemma 7.1, $Z_L(\beta, h)$ has no zeros in $\mathbb{H}_+$. Since $P_z H_L(h) P_z = H_L(-h)$, $Z_L(\beta, h)$ is an even entire function of $h$ with $Z_L(\beta, 0) > 0$ and $|Z_L(\beta, h)| \le 2^N e^{\beta(\|H_L\|_\infty + N|h|/2)}$, so all its zeros are purely imaginary, $\pm i y_j$ ($y_j > 0$), and $g(w) = Z_L(\beta, \sqrt{w})$ is entire of order at most $1/2$ with zeros $-y_j^2$. By Hadamard factorization (genus $0$), $Z_L(\beta, h) = Z_L(\beta, 0)\prod_j (1 + h^2 / y_j^2)$ with $\sum_j y_j^{-2} < \infty$. Hence $m_L(\beta, h) = \frac{1}{\beta N}\frac{\partial_h Z_L(\beta, h)}{Z_L(\beta, h)} = \frac{1}{\beta N}\sum_j \bigl(\frac{1}{h + i y_j} + \frac{1}{h - i y_j}\bigr)$ is holomorphic on $\mathbb{H}_+$ and satisfies $\operatorname{Re} m_L(\beta, h) > 0$ for all $h \in \mathbb{H}_+$ (and $0 < m_L(\beta, \epsilon) \le 1/2$ for all $\epsilon > 0$).

For any $\epsilon > 0$ and $h = x + i v \in \mathbb{H}_+$, composing $m_L(\beta, \cdot) : \mathbb{H}_+ \to \mathbb{H}_+$ with the Cayley maps $h \mapsto \frac{h - \epsilon}{h + \epsilon}$ and $z \mapsto \frac{z - m_L(\beta, \epsilon)}{z + m_L(\beta, \epsilon)}$ and applying Schwarz's lemma gives $\bigl|\frac{m_L(\beta, h) - m_L(\beta, \epsilon)}{m_L(\beta, h) + m_L(\beta, \epsilon)}\bigr| \le r := \bigl|\frac{h - \epsilon}{h + \epsilon}\bigr| < 1$. Therefore $|m_L(\beta, h)| \le m_L(\beta, \epsilon)\frac{1 + r}{1 - r} \le m_L(\beta, \epsilon)\frac{2(1 + r^2)}{1 - r^2} \le \frac{x^2 + v^2 + \epsilon^2}{2\epsilon x}$.

Next, write $H_L(h) = -h S^x_{\mathrm{tot}} + H_L$ with $-h S^x_{\mathrm{tot}}$ normal (eigenvalues $-h m$, $m \in \{-N/2, \dots, N/2\}$, with $-h N/2$ simple) and $\|H_L\|_\infty \le N$. For $\operatorname{Re} h > 2N + 1$ and $t \in [0, 1]$, Bauer--Fike places every eigenvalue of $-h S^x_{\mathrm{tot}} + t H_L$ within distance $N$ of $\{-h m\}$, so the circle $\Gamma = \{\lambda \in \mathbb{C} : |\lambda + h N/2| = N + 1/2\}$ avoids the spectrum of $-h S^x_{\mathrm{tot}} + t H_L$ (as $|h| > 2N + 1$). By continuity of the Riesz projection $P_0(h) = \frac{1}{2\pi i}\oint_\Gamma (\lambda - H_L(h))^{-1}\, d\lambda$, $P_0(h)$ has rank $1$ and encloses a unique simple holomorphic eigenvalue $\lambda_0(h)$ on $\{\operatorname{Re} h > 2N + 1\}$, while every other eigenvalue $\lambda_j(h)$ ($j = 1, \dots, 2^N - 1$, with algebraic multiplicity) satisfies $\operatorname{Re}(\lambda_j(h) - \lambda_0(h)) \ge \operatorname{Re} h - 2N$. Thus $Z_L(\beta, h) = e^{-\beta \lambda_0(h)}(1 + R(\beta, h))$, where $R(\beta, h) = e^{\beta\lambda_0(h)}\operatorname{Tr}((I - P_0(h))e^{-\beta H_L(h)}) = \sum_{j=1}^{2^N - 1} e^{-\beta(\lambda_j(h) - \lambda_0(h))}$ is holomorphic on $\{\operatorname{Re} h > 2N + 1\}$. Whenever $h_0 > 2N + 2$ satisfies $2^N e^{-\beta(h_0 - 1 - 2N)} \le 1/2$, we have $|R(\beta, z)| \le 2^N e^{-\beta(h_0 - 1 - 2N)} \le 1/2$ on the closed disk $\overline{D}(h_0 + iv, 1)$ for every $v \in \mathbb{R}$, so Cauchy's integral formula gives $|\partial_h R(\beta, h_0 + iv)| \le 2^N e^{-\beta(h_0 - 1 - 2N)}$ and hence $|m_L(\beta, h_0 + iv) + \frac{1}{N}\lambda'_0(h_0 + iv)| = \frac{1}{\beta N}\bigl|\frac{\partial_h R}{1 + R}\bigr| \le \frac{2^{N+1}}{\beta N} e^{-\beta(h_0 - 1 - 2N)}$.

By the Schwarz--Pick bound with $\epsilon = 1$, $\{m_L(\beta, \cdot)\}_{\beta \ge 1}$ is locally uniformly bounded on $\mathbb{H}_+$, hence normal by Montel's theorem; since it converges to $-\frac{1}{N}\lambda'_0$ on $\{\operatorname{Re} h > 2N + 2\}$, Vitali's theorem implies that $m_L(\beta, \cdot)$ converges locally uniformly on all of $\mathbb{H}_+$ to a holomorphic function $m_L(\infty, \cdot)$ satisfying the same bound $|m_L(\infty, x + iv)| \le \frac{x^2 + v^2 + \epsilon^2}{2\epsilon x}$ for all $\epsilon > 0$, and agreeing with $-\frac{1}{N}\lambda'_0$ on $\{\operatorname{Re} h > 2N + 1\}$. For any $0 < a < b$, $-\frac{1}{N}(E_0(L, b) - E_0(L, a)) = \lim_{\beta \to \infty}\int_a^b m_L(\beta, s)\, ds = \int_a^b m_L(\infty, s)\, ds$, so $E_0(L, \cdot)$ is real-analytic on $(0, \infty)$ with $-\frac{1}{N}\partial_s E_0(L, s) = m_L(\infty, s)$ (and since $E_0(L, s) = \inf_{\|\psi\|=1} \langle \psi | H_L(s) | \psi \rangle$ is concave in $s$, $m_L(\infty, s)$ is nondecreasing on $(0, \infty)$).

Fix $\beta > 0$, $s \ge 1/\beta$, and $\epsilon \in (0, s)$. Consider $F(h) = \frac{\epsilon^2 (m_L(\beta, h) - m_L(\infty, h))}{(h + \epsilon)^2}$ on the strip $\{\epsilon \le \operatorname{Re} h \le h_0\}$ (with $h_0 > \max(s, 2N + 2)$ sufficiently large). Throughout the strip, $|F(x + iv)| \le \frac{\epsilon(x^2 + v^2 + \epsilon^2)}{x((x + \epsilon)^2 + v^2)} \le 1$, and on $\operatorname{Re} h = \epsilon$, $|F(\epsilon + iv)| \le 1$; on $\operatorname{Re} h = h_0$, $|F(h_0 + iv)| \le \frac{\epsilon^2}{(h_0 + \epsilon)^2}\frac{2^{N+1}}{\beta N} e^{-\beta(h_0 - 1 - 2N)}$. Applying the Hadamard three-lines theorem with interpolation weight $\theta = \frac{s - \epsilon}{h_0 - \epsilon}$ and sending $h_0 \to \infty$ (so $\theta \to 0$ and $\theta h_0 \to s - \epsilon$) yields $|F(s)| \le e^{-\beta(s - \epsilon)}$, i.e., $|m_L(\beta, s) - m_L(\infty, s)| \le \frac{(s + \epsilon)^2}{\epsilon^2} e^{-\beta(s - \epsilon)}$. Taking $\epsilon \to (1/\beta)^-$ (valid when $s = 1/\beta$ as well) gives

$$
\bigl|m_L(\beta, s) - m_L(\infty, s)\bigr| \;\le\; e(\beta s + 1)^2 e^{-\beta s} \qquad (\beta s \ge 1).
\tag{42}
$$

For $u > 0$, $\partial_u \phi_L(\beta, u) = \beta(m_L(\beta, u) - m_L(\infty, u))$, and $\phi_L(\beta, u) = \frac{1}{N}\ln(1 + R(\beta, u)) \to 0$ as $u \to \infty$. Integrating from $s$ to $\infty$ gives, for $\beta s \ge 1$,

$$
\phi_L(\beta, s) = \beta \int_s^\infty \bigl(m_L(\infty, u) - m_L(\beta, u)\bigr)\, du \le e \int_{\beta s}^\infty (t + 1)^2 e^{-t}\, dt = e\bigl((\beta s)^2 + 4\beta s + 5\bigr) e^{-\beta s},
$$

proving (17). If $E_1(L, s) - E_0(L, s) = \Delta < s$ for some $s > 0$, then for large $\beta \ge 1/s$, $\frac{1}{2N} e^{-\beta\Delta} \le \frac{1}{N}\ln(1 + e^{-\beta\Delta}) \le \phi_L(\beta, s) \le e((\beta s)^2 + 4\beta s + 5) e^{-\beta s}$, impossible as $\beta \to \infty$. Hence $E_1(L, s) - E_0(L, s) \ge s > 0$, so $H_L(s)$ has a unique normalized ground state $\Omega_L(s)$, invariant under all translations and $D_4$ symmetries.

To prove (18), fix $h > 0$. By symmetry of $\Omega_L(h)$, $w_L(h) = \langle \Omega_L(h) | w_e | \Omega_L(h) \rangle \le 1/2$ is independent of $e$, and $E_0(L, h) = -2L^2 w_L(h) - h L^2 m_L(\infty, h)$ (since $\langle \Omega_L(h) | S^x_{\mathrm{tot}} | \Omega_L(h) \rangle = -\partial_h E_0(L, h) = L^2 m_L(\infty, h)$ by the Hellmann--Feynman theorem for the simple eigenvalue $E_0(L, h)$). Repeating the proof of (16) with $h_x = h$ on $A_L$, $\beta_x = \beta(\min(x + 1, L/2 - x))$, and $\beta(0) = 0$ yields $S(\rho_L(h)) \le L\bigl[\frac{1}{2}\sum_{d=1}^{L/4}(\sqrt{\beta(d)} - \sqrt{\beta(d-1)})^2 + 2\sum_{d=1}^{L/4} \phi_L(\beta(d), h)\bigr]$. Set $g(u) = e(u^2 + 4u + 5) e^{-u}$ and $\mathrm{tail} = g(9) = 122 e^{-8}$. For all $u \ge 9$, $\frac{g'(u)}{g(u)} = \frac{2u + 4}{u^2 + 4u + 5} - 1 \le \frac{22}{122} - 1 < -\frac{3}{4}$ (since $\frac{d}{du}\frac{2u+4}{u^2+4u+5} = \frac{-2u^2 - 8u - 6}{(u^2+4u+5)^2} < 0$), so $g(u + t) \le g(u) e^{-3t/4}$ for all $u \ge 9$ and $t \ge 0$.

- *Case 1: $0 < h \le 1$.* Put $R = \lceil 2/\sqrt{h} \rceil \ge 2$ (so $R - 1 < 2/\sqrt{h}$ and $R + 1 \le 4/\sqrt{h}$). Define $\sqrt{\beta(d)} = \frac{d}{R}\sqrt{9/h}$ for $1 \le d \le R$ and $\beta(R + k) = \frac{9 + 3\ln(1 + k/R)}{h}$ for $k \ge 1$. For $d = 1, \dots, R$, $(\sqrt{\beta(d)} - \sqrt{\beta(d-1)})^2 = \frac{9}{h R^2}$ (sum $\frac{9}{h R}$); for $k \ge 1$, $\sqrt{9 + 3\ln(1 + k/R)} - \sqrt{9 + 3\ln(1 + (k-1)/R)} \le \frac{3\ln(1 + 1/(R + k - 1))}{2\sqrt{9}} \le \frac{1}{2(R + k - 1)}$, whose square sums over $k \ge 1$ to at most $\frac{1}{4}(\frac{1}{R^2} + \frac{1}{R}) \le \frac{1}{2R}$. Thus the first bracketed term is at most $\frac{1}{2h}(\frac{9}{R} + \frac{1}{2R}) = \frac{19}{4 h R} \le \frac{19}{8} h^{-1/2}$. For the second term, if $L/4 \le R$, it is at most $2 R \ln 2 \le 6(\ln 2 + \mathrm{tail}) h^{-1/2}$ (since $R < 3/\sqrt{h}$). If $L/4 > R$, then $d \in \{1, \dots, R - 1\}$ contributes at most $2(R - 1)\ln 2$, while $d = R + k$ ($k \ge 0$) satisfies $h\beta(R + k) = 9 + 3\ln(1 + k/R) \ge 9$, so $\phi_L(\beta(R + k), h) \le \mathrm{tail}\,(1 + k/R)^{-9/4} \le \mathrm{tail}\,(1 + k/R)^{-2}$, summing to at most $\mathrm{tail}\,(1 + \int_0^\infty (1 + x/R)^{-2}\, dx) = (R + 1)\,\mathrm{tail}$. Because $\mathrm{tail} < \ln 2$ (Check 4), $2(R - 1)\ln 2 + 2(R + 1)\,\mathrm{tail} \le 4(\ln 2 + \mathrm{tail}) h^{-1/2} + 4\,\mathrm{tail} \le 6(\ln 2 + \mathrm{tail}) h^{-1/2}$. Hence $S(\rho_L(h)) \le (\frac{19}{8} + 6(\ln 2 + \mathrm{tail})) h^{-1/2} L < 7\, h^{-1/2} L$ (Check 4).
- *Case 2: $h > 1$.* Put $s = \sqrt{h} > 1$ and $\beta(d) = \frac{9 + 3\ln d}{s}$ for $d \ge 1$. The first term is at most $\frac{1}{2s}\bigl(9 + \frac{1}{4}\sum_{m=1}^\infty m^{-2}\bigr) \le \frac{19}{4} h^{-1/2}$. For each $d \ge 1$, $h\beta(d) = 9s + 3s\ln d \ge 9$, so $\phi_L(\beta(d), h) \le g(9s) d^{-9s/4} \le g(9s) d^{-2}$. On $[1, \infty)$, $\frac{d}{ds}\ln(s g(9s)) = \frac{1}{s} + \frac{162 s + 36}{81 s^2 + 36 s + 5} - 9 < 1 + 2 - 9 = -6 < 0$, so $g(9s) \le \mathrm{tail}/s = \mathrm{tail}\, h^{-1/2}$. Thus the second term is at most $2\,\mathrm{tail}\, h^{-1/2}\sum_{d=1}^\infty d^{-2} \le 4\,\mathrm{tail}\, h^{-1/2}$, giving $S(\rho_L(h)) \le (\frac{19}{4} + 4\,\mathrm{tail}) h^{-1/2} L < 7\, h^{-1/2} L$ (Check 4). $\square$

---

## 8. Small-ball bound, canonical phase POVM, and proofs of Theorem 2(2)--(3) and Theorem 4(3)

### 8.1. Quantitative small-ball bound on $J_A$

**Lemma 8.1 (Bessel approximation and small-ball bound).**
*For every $L \in 4\mathbb{N}$, set $|A| = L^2/2$, $R_{A, L} = (\vec S_{A_L}^2)^{1/2} / |A|$, $\mu_{A, L}$ the spectral probability measure of $R_{A, L}$ in $\rho_L$, and $F_{A, L}(z) = \langle \Omega_L | e^{z S^x_{A_L} / |A|} | \Omega_L \rangle$. Then:*

1. *For every irreducible spin-$j$ representation ($j \in \{0, 1, \dots, |A|/2\}$), every $m \in \{-j, \dots, j\}$, and every $y \in \mathbb{R}$, with $r_j = \sqrt{j(j+1)}/|A|$ and $J_0(u) = \int_0^{2\pi} e^{i u \cos\theta}\,\frac{d\theta}{2\pi}$,*
   $$
   \bigl|\langle j, m | e^{i y S^x / |A|} | j, m \rangle - J_0(y r_j)\bigr| \;\le\; \frac{|y|(|m| + 1) + y^2/2}{|A|}.
   \tag{43}
   $$
   *Consequently, $|E_L(y)| \le \frac{2|y|}{L} + \frac{y^2}{L^2}$, where $E_L(y) = F_{A, L}(iy) - \int_0^1 J_0(y r)\, d\mu_{A, L}(r)$.*
2. *For all $L \ge 1600$ and all $\delta \in [L^{-1/2}, 1]$,*
   $$
   g(\delta) := \mu_{A, L}([0, \delta]) \;\le\; 20\, \delta^{1/60},
   \tag{44}
   $$
   *and $\mathbb{P}_{\Omega_L}(J_A < \delta L^2) \le 21\, \delta^{1/60}$ for all $\delta \ge L^{-1/2}$.*

*Proof.*
(1) Embed $\mathcal{V}_j = \operatorname{span}\{|j, m\rangle : -j \le m \le j\}$ isometrically into $L^2(S^1, \frac{d\theta}{2\pi})$ via $U_j |j, m\rangle = e^{i m \theta}$. Put $\tilde r_j = \sqrt{j(j+1)}$, $\alpha_{j, n} = \sqrt{j(j+1) - n(n+1)}$ for $-j \le n \le j$ (note $\alpha_{j, j} = 0$), and $r_j = \tilde r_j / |A| \le \sqrt{(|A|/2)(|A|/2 + 1)}/|A| \le 1$ (since $|A| \ge 8$). Define two bounded self-adjoint operators on $L^2(S^1)$: $H_0 = r_j \cos\theta$ (multiplication) and $H_1 = U_j (S^x / |A|) U_j^{-1}$ on $U_j(\mathcal{V}_j)$, extended by $0$ on $U_j(\mathcal{V}_j)^\perp$. Setting $d_n = \alpha_{j, n} - \tilde r_j$ for $-j \le n \le j$ and $d_n = -\tilde r_j$ for $|n| > j$, and letting $D e^{i n \theta} = d_n e^{i n \theta}$, direct evaluation on every $e^{i n \theta}$ ($n \in \mathbb{Z}$) gives $H_1 - H_0 = \frac{1}{2|A|}(e^{i\theta} D + D e^{-i\theta})$. Since $n(n+1) \ge 0$ for every integer $n$, for $-j \le n \le j$ we have $|d_n| = \tilde r_j - \sqrt{\tilde r_j^2 - n(n+1)} \le \sqrt{n(n+1)} \le |n| + 1/2$, while for $|n| > j$ we have $|d_n| = \sqrt{j(j+1)} < j + 1/2 \le |n| - 1/2$. Letting $N_{\mathrm{op}} = -i \partial_\theta$ ($N_{\mathrm{op}} e^{i n \theta} = n e^{i n \theta}$), both $\|D\psi\|$ and $\|D e^{-i\theta}\psi\|$ are bounded by $\|( |N_{\mathrm{op}}| + 1)\psi\|$ (since $|d_{n-1}| \le |n - 1| + 1/2 \le |n| + 3/2$ and $\frac{1}{2}((|n| + 1/2) + (|n| + 3/2)) = |n| + 1$), so $\|(H_1 - H_0)\psi\|_{L^2} \le |A|^{-1}(\|N_{\mathrm{op}}\psi\|_{L^2} + \|\psi\|_{L^2})$.

Since $\langle e^{i m \theta}, e^{i y H_0} e^{i m \theta} \rangle = J_0(y r_j)$ and $\langle e^{i m \theta}, e^{i y H_1} e^{i m \theta} \rangle = \langle j, m | e^{i y S^x / |A|} | j, m \rangle$, Duhamel's formula gives

$$
\bigl|\langle e^{i m \theta}, (e^{i y H_1} - e^{i y H_0}) e^{i m \theta} \rangle\bigr| \le |y|\int_0^1 \bigl\|(H_1 - H_0) e^{i y t r_j \cos\theta + i m \theta}\bigr\|_{L^2}\, dt.
$$

Because $N_{\mathrm{op}}(e^{i y t r_j \cos\theta + i m \theta}) = (m - y t r_j \sin\theta) e^{i y t r_j \cos\theta + i m \theta}$ has $L^2$-norm at most $|m| + |y| t$, integrating over $t \in [0, 1]$ yields (43).

Since $e^{i y S^x_{A_L} / |A|}$ preserves each $\mathcal{V}_{j, \alpha}$ and $\rho_L$ commutes with $S^z_{A_L}$ (so $\langle j, \alpha, m | \rho_L | j, \alpha, m' \rangle = 0$ for $m \ne m'$), $F_{A, L}(iy) = \sum_{j, \alpha, m} \langle j, \alpha, m | \rho_L | j, \alpha, m \rangle \langle j, m | e^{i y S^x / |A|} | j, m \rangle$. Averaging (43) and using $\mathbb{E}[|S^z_{A_L}|] \le \operatorname{Var}_{\Omega_L}(S^z_{A_L})^{1/2} \le L / (2\sqrt{2})$ (Lemma 5.1) gives $|E_L(y)| \le \frac{|y|(L/(2\sqrt{2}) + 1) + y^2/2}{L^2/2} \le \frac{2|y|}{L} + \frac{y^2}{L^2}$ (since $\frac{1}{\sqrt{2}} + \frac{2}{L} \le \frac{1}{\sqrt{2}} + \frac{1}{2} < 2$, Check 4).

(2) First observe the two elementary Bessel bounds: for $u \in [0, 1]$, $J_0(u) = \int_0^{2\pi} \cos(u\cos\theta)\,\frac{d\theta}{2\pi} \ge 1 - \frac{u^2}{2}\int_0^{2\pi}\cos^2\theta\,\frac{d\theta}{2\pi} = 1 - \frac{u^2}{4} \ge \frac{3}{4}$. For $u > 0$, $|J_0(u)| \le 3 u^{-1/2}$: if $u \le 1$ this is immediate from $|J_0(u)| \le 1$; if $u > 1$, put $\eta = u^{-1/2} \in (0, 1) \subset (0, \pi/2)$ and split $J_0(u) = \frac{2}{\pi}\operatorname{Re}\int_0^{\pi/2} e^{i u \cos\theta}\, d\theta$ at $\eta$. The interval $[0, \eta]$ has modulus at most $\eta = u^{-1/2}$, and integrating by parts on $[\eta, \pi/2]$ via $e^{i u \cos\theta} = \frac{i}{u\sin\theta}\frac{d}{d\theta}(e^{i u \cos\theta})$ gives (since $1/\sin\theta$ is decreasing) $|\int_\eta^{\pi/2} e^{i u \cos\theta}\, d\theta| \le \frac{1}{u}(1 + \frac{1}{\sin\eta}) + \frac{1}{u}(\frac{1}{\sin\eta} - 1) = \frac{2}{u\sin\eta} \le \frac{\pi}{u\eta} = \pi u^{-1/2}$, so $|J_0(u)| \le (2 + 2/\pi) u^{-1/2} < 3 u^{-1/2}$ (since $2/\pi < 1$, Check 4).

Now fix $L \ge 1600$. By Lemma 7.1 (with $S = A_L$, scaling $x$ by $1/|A|$), $P_z$ symmetry (making $F_{A, L}$ even), and $|F_{A, L}(z)| \le e^{|z|/2}$ (as $\|S^x_{A_L}\|_\infty = |A|/2$), Hadamard factorization of the order-$\le 1/2$ entire function $F_{A, L}(\sqrt{w})$ gives $F_{A, L}(z) = \prod_{j = 1}^\infty (1 + z^2 / y_j^2)$ with $0 < y_1 \le y_2 \le \cdots$. Let $N(t) = \#\{j : y_j \le t\}$. For every $r > 0$, $2^{N(r)} \le F_{A, L}(r) \le e^{r/2}$, so $N(r) \le \frac{r}{2\ln 2}$, and Stieltjes integration by parts gives $\ln F_{A, L}(x) = \int_0^\infty \frac{2 x^2}{t(t^2 + x^2)} N(t)\, dt$ for all $x > 0$. By Theorem 2(1) ($s_L > 1/32$), symmetry between $A_L$ and $B_L$, and $(S^x_{\mathrm{tot}})^2 \le 2((S^x_{A_L})^2 + (S^x_{B_L})^2)$, we have $\mathbb{E}[(S^x_{A_L}/|A|)^2] \ge \frac{1}{4|A|^2}\langle (S^x_{\mathrm{tot}})^2 \rangle = s_L > 1/32$. Since $|S^x_{A_L}/|A|| \le 1/2$, $\frac{1}{32} < \frac{1}{64} + \frac{1}{4}\mathbb{P}(|S^x_{A_L}/|A|| \ge 1/8)$, so by $P_z$ symmetry $\mathbb{P}(S^x_{A_L}/|A| \ge 1/8) \ge 1/32$ and $F_{A, L}(x) \ge \frac{1}{32} e^{x/8}$ for all $x > 0$.

Put $C_0 = 2^{16}$. We claim every interval $[Y, C_0 Y]$ with $Y \ge 1$ contains at least one zero $y_* = y_j$. Otherwise $N(t) \le \frac{Y}{2\ln 2}$ for all $t \in [Y, C_0 Y]$; setting $x = 256 Y = \sqrt{C_0}\, Y$ and splitting the integral at $Y$ and $C_0 Y$ yields

$$
\frac{1}{8} - \frac{\ln 32}{256} \le \frac{\ln F_{A, L}(x)}{x} \le \frac{1}{x}\Bigl(\int_0^Y \frac{dt}{\ln 2} + \int_Y^{C_0 Y} \frac{Y\, dt}{(\ln 2) t} + \int_{C_0 Y}^\infty \frac{x^2\, dt}{(\ln 2) t^2}\Bigr) = \frac{2 + 16\ln 2}{256\ln 2},
$$

contradicting Check 4 ($\frac{2 + 16\ln 2}{256\ln 2} < \frac{1}{8} - \frac{\ln 32}{256}$).

Set $K_0 = 20$, $\alpha = 1/60$, and $M_0 = 2^{30}$. For all $\delta \ge 2^{-16}$, $K_0 \delta^\alpha \ge 20 \cdot 2^{-16/60} > 1 \ge g(\delta)$ (Check 4). Assume inductively (downward on $k \ge 0$) that $g(\delta') \le K_0 (\delta')^\alpha$ for all $\delta' \ge 2^{-16 - k}$, and take $\delta \in [\max(L^{-1/2}, 2^{-17 - k}), 2^{-16 - k}]$. Set $Y = (C_0 \delta)^{-1} \ge 1$ and pick a zero $y_* \in [Y, C_0 Y] = [2^{-16}/\delta, 1/\delta]$. Then $y_* \delta \le 1$ and $y_* \le L^{1/2}$, so $|E_L(y_*)| \le 2 L^{-1/2} + L^{-1} \le 3 L^{-1/2} \le 3\delta$. Splitting $0 = \int_0^1 J_0(y_* r)\, d\mu_{A, L}(r) + E_L(y_*)$ into $[0, \delta]$, $(\delta, M_0 \delta]$, and $(2^n M_0 \delta, 2^{n+1} M_0 \delta]$ ($n \ge 0$, where $y_* r \ge 2^{n + 14}$ so $|J_0(y_* r)| \le 3 \cdot 2^{-7} 2^{-n/2}$), and applying the induction hypothesis (extending $g(\delta') = 1$ for $\delta' > 1$, where $1 < K_0 (\delta')^\alpha$ still holds),

$$
\frac{3}{4} g(\delta) \le \bigl(g(M_0 \delta) - g(\delta)\bigr) + \sum_{n=0}^\infty \frac{3}{2^7} 2^{-n/2} K_0 (2^{n+1} M_0 \delta)^\alpha + 3\delta.
$$

Adding $g(\delta)$ to both sides and using $3\delta = \frac{3}{20} K_0 \delta \le \frac{3}{20} K_0 \delta^\alpha$ gives

$$
\frac{7}{4} g(\delta) \le K_0 \delta^\alpha \Biggl[M_0^\alpha\Bigl(1 + \frac{3}{2^7}\frac{2^\alpha}{1 - 2^{\alpha - 1/2}}\Bigr) + \frac{3}{20}\Biggr] < \frac{7}{4} K_0 \delta^\alpha,
$$

by Check 4. Thus $g(\delta) \le 20 \delta^{1/60}$, proving (44) (and completing Theorem 2(2), since if $J_A < \delta L^2$ with $\delta \ge L^{-1/2}$, then $R_{A, L} = \frac{\sqrt{J_A(J_A + 1)}}{L^2/2} \le \frac{2(J_A + 1)}{L^2} < 2\delta + 2 L^{-2} \le 3\delta$, and if $3\delta \le 1$ then $\mathbb{P}(J_A < \delta L^2) \le g(3\delta) \le 20 \cdot 3^{1/60} \delta^{1/60} < 21 \delta^{1/60}$ by Check 4, while if $3\delta > 1$ then $21 \delta^{1/60} > 21 \cdot 3^{-1/60} > 1$). $\square$

### 8.2. POVM data-processing inequality and proofs of Theorem 2(3) and Theorem 4(3)

**Lemma 8.2 (POVM data-processing inequality).**
*Let $\rho, \sigma$ be density matrices on a finite-dimensional Hilbert space $\mathcal{H}$ with $\operatorname{supp}(\rho) \subseteq \operatorname{supp}(\sigma)$, and let $\{E_a\}_{a = 0}^{K - 1}$ be a POVM on $\mathcal{H}$ ($E_a \ge 0$, $\sum_{a=0}^{K-1} E_a = I$). Put $p_a = \operatorname{Tr}(E_a \rho)$ and $r_a = \operatorname{Tr}(E_a \sigma)$, and assume $r_a > 0$ for all $a$. Then*

$$
D(\rho \| \sigma) \;\ge\; D_{\mathrm{KL}}(p \| r).
\tag{45}
$$

*Proof.* Restricting $\rho, \sigma$, and each $E_a$ to $\operatorname{supp}(\sigma)$ leaves all quantities unchanged and makes $\sigma$ invertible. Replacing $\rho$ by $\rho_\epsilon = (1 - \epsilon)\rho + \epsilon \sigma$ ($\epsilon \in (0, 1)$) makes $\rho_\epsilon$ invertible and every $p_{\epsilon, a} \ge \epsilon r_a > 0$, while $D(\rho_\epsilon \| \sigma) \to D(\rho \| \sigma)$ and $D_{\mathrm{KL}}(p_\epsilon \| r) \to D_{\mathrm{KL}}(p \| r)$ as $\epsilon \to 0^+$ by continuity of $t \ln t$ on $[0, \infty)$. Thus we may assume $\rho > 0$ and $p_a > 0$ for all $a$.

Equip $\mathcal{K} = \operatorname{End}(\mathcal{H})$ with the Hilbert--Schmidt inner product $\langle X, Y \rangle = \operatorname{Tr}(X^\dagger Y)$, and define the positive definite superoperator $\Delta(X) = \sigma X \rho^{-1}$. Since left multiplication by $\sigma$ and right multiplication by $\rho^{-1}$ commute, $(-\ln\Delta)(X) = X(\ln\rho) - (\ln\sigma) X$, so $\langle \rho^{1/2}, (-\ln\Delta)\rho^{1/2} \rangle = D(\rho \| \sigma)$. Define $V : \mathbb{C}^K \to \mathcal{K}$ by $V c = (\sum_a c_a p_a^{-1/2} E_a)\rho^{1/2}$. For any scalars $w_a \in \mathbb{C}$ and vectors $u, v \in \mathcal{H}$, Cauchy--Schwarz gives $|\langle u, \sum_a w_a E_a v \rangle|^2 \le (\sum_a \|E_a^{1/2} u\|^2)(\sum_a |w_a|^2 \|E_a^{1/2} v\|^2) = \|u\|^2 \langle v, (\sum_a |w_a|^2 E_a) v \rangle$, so $(\sum_a w_a E_a)^\dagger (\sum_a w_a E_a) \le \sum_a |w_a|^2 E_a$. Taking traces against $\rho$ and against $\sigma$ yields $V^\dagger V \le I_K$ and $V^\dagger \Delta V \le D_{r/p} := \operatorname{diag}(r_a / p_a)$.

Let $c_0 = (\sqrt{p_a})_{a=0}^{K-1} \in \mathbb{C}^K$. Then $\|c_0\|^2 = 1$ and $V c_0 = (\sum_a E_a)\rho^{1/2} = \rho^{1/2}$, so $\|V c_0\|^2 = 1$; since $I_K - V^\dagger V \ge 0$, this forces $V^\dagger V c_0 = c_0$. For every $s > 0$, $\begin{pmatrix} \Delta + s I & I \\ I & (\Delta + s I)^{-1} \end{pmatrix} \ge 0$, so conjugating by $\operatorname{diag}(V^\dagger, V^\dagger)$ and setting $y = (D_{r/p} + s I_K)^{-1} c_0$ gives

$$
0 \;\le\; \langle y, V^\dagger(\Delta + s I) V y \rangle - 2\operatorname{Re}\langle y, V^\dagger V c_0 \rangle + \langle c_0, V^\dagger(\Delta + s I)^{-1} V c_0 \rangle,
$$

whence $\langle \rho^{1/2}, (\Delta + s I)^{-1} \rho^{1/2} \rangle \ge 2\langle y, c_0 \rangle - \langle y, (D_{r/p} + s I_K) y \rangle = \langle c_0, (D_{r/p} + s I_K)^{-1} c_0 \rangle = \sum_a \frac{p_a}{r_a / p_a + s}$. Subtracting $\frac{1}{1 + s} = \sum_a \frac{p_a}{1 + s}$ and integrating over $s \in (0, \infty)$ (using $\int_0^\infty (\frac{1}{t + s} - \frac{1}{1 + s})\, ds = -\ln t$ for $t > 0$) yields $D(\rho \| \sigma) \ge \sum_a p_a (-\ln(r_a / p_a)) = D_{\mathrm{KL}}(p \| r)$. $\square$

*Proof of Theorem 2(3).* Fix $L \in 4\mathbb{N}$, put $K = L^2 > L^2/2 + 1 = |B_L| + 1$, and set $\theta_k = 2\pi k/K$ ($k \in \{0, \dots, K - 1\}$). Define $E_{B, k} = \frac{1}{K} F_B(\theta_k) \ge 0$ (and analogously $E_{A, k} = \frac{1}{K} F_A(\theta_k)$ on $\mathcal{H}_{A_L}$), using (8). For $-j \le m, m' \le j \le |B_L|/2$, we have $|m - m'| \le |B_L| < K$ and $|1 - (m - m')| \le |B_L| + 1 < K$, so summing over $k$ gives

$$
\sum_{k=0}^{K-1} E_{B, k} = I_{B_L}, \qquad \sum_{k=0}^{K-1} e^{i\theta_k} E_{B, k} = V_B := \sum_{j, \alpha}\sum_{m = -j}^{j - 1} |j, \alpha, m + 1\rangle\langle j, \alpha, m|,
$$

and identically on $A_L$. Thus $\{E_{A, k}\}$ and $\{E_{B, k}\}$ are POVMs commuting with $J_A$ and $J_B$, respectively, with $\|V_A\|_\infty = \|V_B\|_\infty = 1$ and $V_B^\dagger S^+_{B_L} = |S^+_{B_L}|$.

Since $e^{i\theta S^z_{B_L}} |j, \alpha; 0\rangle = |j, \alpha; -\theta\rangle$, we have $F_B(\theta) = e^{-i\theta S^z_{B_L}} F_B(0) e^{i\theta S^z_{B_L}}$. Using $e^{i\theta S^z_{B_L}}\Omega_L = e^{-i\theta S^z_{A_L}}\Omega_L$, we get $\rho_{A_L, \theta} = e^{-i\theta S^z_{A_L}} \rho_{A_L, 0} e^{i\theta S^z_{A_L}} \ge 0$ for all $\theta \in \mathbb{R}$. Averaging over $\theta \in [0, 2\pi)$ (equivalently over $k = 0, \dots, K - 1$) gives $\mathcal{G}(\rho_{A_L, 0}) = \operatorname{Tr}_{B_L}((I_{A_L} \otimes I_{B_L})|\Omega_L\rangle\langle\Omega_L|) = \rho_L$, so $\operatorname{Tr}(\rho_{A_L, 0}) = 1$ and $\operatorname{supp}(\rho_{A_L, 0}) \subseteq \operatorname{supp}(\rho_L)$. For every bond $e \subset A_L$, $[h_e, S^z_{A_L}] = 0$, so $\operatorname{Tr}(h_e \rho_{A_L, 0}) = \operatorname{Tr}(h_e \mathcal{G}(\rho_{A_L, 0})) = \operatorname{Tr}(h_e \rho_L) = -w_L$.

Next, for $S^+_{A_L}$, inserting $e^{i\theta S^z_{\mathrm{tot}}}\Omega_L = \Omega_L$ and averaging over $\theta \in [0, 2\pi)$ gives $\operatorname{Tr}(S^+_{A_L} \rho_{A_L, 0}) = \langle \Omega_L | S^+_{A_L} \otimes F_B(0) | \Omega_L \rangle = \langle \Omega_L | S^+_{A_L} \otimes V_B^\dagger | \Omega_L \rangle = \langle \Omega_L | |S^+_{B_L}| | \Omega_L \rangle + \langle \Omega_L | V_B^\dagger (S^+_{A_L} - S^+_{B_L}) | \Omega_L \rangle$ (since $S^+_{A_L}$ commutes with $V_B^\dagger$). By (33), $|\langle \Omega_L | V_B^\dagger (S^+_{A_L} - S^+_{B_L}) | \Omega_L \rangle| \le L^{3/2}$, so dividing by $|A_L| = |B_L| = L^2/2$ and taking real parts yields $\bigl|\frac{1}{|A_L|}\operatorname{Tr}(S^x_{A_L}\rho_{A_L, 0}) - \frac{1}{|B_L|}\langle |S^+_{B_L}| \rangle\bigr| \le 2 L^{-1/2}$. Putting $\tilde J_B = (\vec S_{B_L}^2)^{1/2}$, on $|j, \alpha, m\rangle$ we have $|\tilde J_B - |S^+_{B_L}|| = \sqrt{j(j+1)} - \sqrt{j(j+1) - m(m+1)} \le |m| + 1$, so $\frac{1}{|B_L|}\langle |\tilde J_B - |S^+_{B_L}|| \rangle \le \frac{L/(2\sqrt{2}) + 1}{L^2/2} \le 2 L^{-1}$. Moreover, $\vec S_{\mathrm{tot}}^2 - 4\vec S_{B_L}^2 = \sum_{a \in \{x, y, z\}} (S^a_{A_L} + 3 S^a_{B_L})(S^a_{A_L} - S^a_{B_L})$; since $\|S^a_{A_L} + 3 S^a_{B_L}\|_\infty \le L^2$, using (33) and $\|(S^z_{A_L} - S^z_{B_L})\Omega_L\| = 2\|S^z_{A_L}\Omega_L\| \le L/\sqrt{2}$ gives $\|(\tilde J_{\mathrm{tot}}^2 - 4\tilde J_B^2)\Omega_L\| \le L^2(\sqrt{2}\, L^{3/2} + \frac{1}{\sqrt{2}} L) \le 2 L^{7/2}$. Because $\tilde J_{\mathrm{tot}}$ and $\tilde J_B$ commute (as $\vec S_{B_L}^2$ is globally $SU(2)$-invariant) and are positive semidefinite, $\langle (\tilde J_{\mathrm{tot}} - 2\tilde J_B)^4 \rangle \le \langle (\tilde J_{\mathrm{tot}}^2 - 4\tilde J_B^2)^2 \rangle \le 4 L^7$, so $\langle |\tilde J_{\mathrm{tot}} - 2\tilde J_B| \rangle \le \sqrt{2}\, L^{7/4}$. Since $S^z_{\mathrm{tot}}\Omega_L = 0$, $S^-_{\mathrm{tot}} S^+_{\mathrm{tot}} = \vec S_{\mathrm{tot}}^2 - (S^z_{\mathrm{tot}})^2 - S^z_{\mathrm{tot}}$ coincides with $\tilde J_{\mathrm{tot}}^2$ on $\Omega_L$, so $|S^+_{\mathrm{tot}}|\Omega_L = \tilde J_{\mathrm{tot}}\Omega_L$. Combining the three estimates proves (10).

To bound $m_1$, apply Lemma 7.1 with $S = \Lambda_L$: $F_{\Lambda_L}(x) = \langle \Omega_L | e^{x S^x_{\mathrm{tot}}} | \Omega_L \rangle = \prod_j (1 + x^2 / y_j^2)$, so expanding $\ln F_{\Lambda_L}(x) = \sum_j (x^2 / y_j^2 - \frac{1}{2} x^4 / y_j^4 + \cdots)$ gives nonpositive fourth cumulant $\langle (S^x_{\mathrm{tot}})^4 \rangle \le 3 \langle (S^x_{\mathrm{tot}})^2 \rangle^2$. On any total-spin-$j$ state with $m = 0$ ($S^z_{\mathrm{tot}} = 0$), writing $r_2 = j(j+1)$, we have $\langle j, 0 | (S^x)^2 | j, 0 \rangle = r_2 / 2$ and, expanding $(S^+ + S^-)^4 / 16$ (six balanced words: $a = \langle 0 | S^+ S^- | 0 \rangle = \langle 0 | S^- S^+ | 0 \rangle = r_2$, giving $(2 r_2(r_2 - 2) + 4 r_2^2)/16$), $\langle j, 0 | (S^x)^4 | j, 0 \rangle = \frac{1}{8}(3 r_2^2 - 2 r_2)$. Averaging over $\Omega_L$ gives $\frac{3}{8}\langle \tilde J_{\mathrm{tot}}^4 \rangle - \frac{1}{4}\langle \tilde J_{\mathrm{tot}}^2 \rangle \le \frac{3}{4}\langle \tilde J_{\mathrm{tot}}^2 \rangle^2$, i.e., $\langle \tilde J_{\mathrm{tot}}^4 \rangle \le 2\langle \tilde J_{\mathrm{tot}}^2 \rangle^2 + \frac{2}{3}\langle \tilde J_{\mathrm{tot}}^2 \rangle$. By Hölder's inequality ($\tilde J^2 = \tilde J^{2/3}(\tilde J^4)^{1/3}$), $\langle \tilde J_{\mathrm{tot}} \rangle \ge \langle \tilde J_{\mathrm{tot}}^2 \rangle^{3/2} / \langle \tilde J_{\mathrm{tot}}^4 \rangle^{1/2}$. Since $\langle \tilde J_{\mathrm{tot}}^2 \rangle = L^4 m_2(L)^2$, dividing by $L^2$ and sending $L \to \infty$ gives $m_1 \ge (\liminf m_2(L))/\sqrt{2} \ge 0.26/\sqrt{2} > 0.18$ (Check 4).

Now consider the joint measurement outcomes $(J_A, J_B, \Theta_A, \Theta_B)$ under the commuting POVM $\{E_{A, a} \otimes E_{B, b}\}$ on $\Omega_L$. Put $q_d = \operatorname{Tr}(E_{A, d} \rho_{A_L, 0})$ ($d \in \mathbb{Z}/K\mathbb{Z}$). Then $\mathbb{P}(\Theta_A = \theta_a, \Theta_B = \theta_b) = \frac{1}{K}\operatorname{Tr}(E_{A, a} e^{-i\theta_b S^z_{A_L}}\rho_{A_L, 0} e^{i\theta_b S^z_{A_L}}) = \frac{1}{K} q_{a - b}$ (with index modulo $K$), so $\Delta := (a - b) \bmod K$ has law $q$, while $\operatorname{Tr}(E_{A, d} \rho_L) = \operatorname{Tr}(E_{A, d} \mathcal{G}(\rho_{A_L, 0})) = \frac{1}{K}$. Fix $\delta \in (0, 1/4]$ and put $\Pi_\delta = \mathbf{1}_{J_A \ge \delta L^2} \otimes \mathbf{1}_{J_B \ge \delta L^2}$. Since $2(1 - \cos(\theta_a - \theta_b)) = 2\operatorname{Re}(1 - e^{i(\theta_a - \theta_b)})$ and $V_A, V_B$ commute,

$$
\mathbb{E}\bigl[\mathbf{1}_{J_A, J_B \ge \delta L^2}\, 2(1 - \cos(\Theta_A - \Theta_B))\bigr] = \bigl\|(V_A - V_B)\Pi_\delta \Omega_L\bigr\|^2 + \bigl\langle \Omega_L \big| \Pi_\delta\bigl((I - V_A^\dagger V_A) + (I - V_B^\dagger V_B)\bigr) \big| \Omega_L \bigr\rangle.
$$

Note $I - V_A^\dagger V_A = \sum_{j, \alpha} |j, \alpha, j\rangle\langle j, \alpha, j|$, so $\langle \Pi_\delta(I - V_A^\dagger V_A) \rangle \le \mathbb{P}(|S^z_{A_L}| \ge \delta L^2) \le \frac{\operatorname{Var}(S^z_{A_L})}{\delta^2 L^4} \le \frac{1}{8\delta^2 L^2}$ (and similarly for $B$). Set $X_A = \mathbf{1}_{J_A \ge \delta L^2} J_A^{-1} S^+_{A_L}$ and $X_B = \mathbf{1}_{J_B \ge \delta L^2} J_B^{-1} S^+_{B_L}$ (note $J_A \ge 1$ on the support of $\mathbf{1}_{J_A \ge \delta L^2}$ since $J_A \in \mathbb{Z}_{\ge 0}$ and $\delta L^2 > 0$). On $|j, \alpha, m\rangle$ with $j \ge \max(1, \delta L^2)$, $\|(V_A - X_A)|j, \alpha, m\rangle\| = \bigl|1 - j^{-1}\sqrt{j(j+1) - m(m+1)}\bigr| \le \frac{\sqrt{j} + |m| + 1}{j}$ for $m < j$ (and $0$ for $m = j$); since the image vectors $|j, \alpha, m + 1\rangle$ are pairwise orthonormal, $\|(V_A - X_A)\Pi_\delta \Omega_L\| \le \frac{1}{\delta^{1/2} L} + \frac{1}{2\sqrt{2}\,\delta L} + \frac{1}{\delta L^2}$ (and identically for $B$). Next, writing $(X_A - X_B)\Pi_\delta = \Pi_\delta J_A^{-1}(S^+_{A_L} - S^+_{B_L}) + \Pi_\delta (J_B^{-1} S^+_{B_L}) \frac{\vec S_{B_L}^2 - \vec S_{A_L}^2}{J_A(J_A + J_B + 1)}$ and using $\|J_B^{-1} S^+_{B_L}\|_\infty \le \sqrt{2}$ (for $j \ge 1$), $\|(S^+_{A_L} - S^+_{B_L})\Omega_L\| \le L^{3/2}$, and $\|(\vec S_{B_L}^2 - \vec S_{A_L}^2)\Omega_L\| = \|\sum_{a \in \{x, y\}} S^a_{\mathrm{tot}}(S^a_{B_L} - S^a_{A_L})\Omega_L\| \le \frac{L^2}{2}\cdot \sqrt{2}\, L^{3/2} = \frac{1}{\sqrt{2}} L^{7/2}$ (the $a = z$ term vanishes since $S^z_{\mathrm{tot}}\Omega_L = 0$), we get $\|(X_A - X_B)\Pi_\delta \Omega_L\| \le \frac{1}{\delta L^{1/2}} + \frac{1}{2\delta^2 L^{1/2}} \le \frac{3}{4}\delta^{-2} L^{-1/2}$ (as $\delta \le 1/4$). Since $\delta \le 1/4$ and $L \ge 4$, $2\|(V_A - X_A)\Pi_\delta \Omega_L\| \le \bigl(\frac{3}{16} + \frac{1}{8\sqrt{2}}\bigr)\delta^{-2} L^{-1/2}$ and $\frac{1}{4\delta^2 L^2} \le \frac{1}{256}\delta^{-4} L^{-1}$. Because $(\frac{3}{4} + \frac{3}{16} + \frac{1}{8\sqrt{2}})^2 + \frac{1}{256} < 2$ (Check 4),

$$
\mathbb{E}\bigl[\mathbf{1}_{J_A, J_B \ge \delta L^2}\, 2(1 - \cos(\Theta_A - \Theta_B))\bigr] \;\le\; \frac{2}{\delta^4 L}, \qquad \mathbb{P}\bigl(|\Theta_A - \Theta_B|_{\mathbb{T}} > R L^{-1/2}\bigr) \;\le\; 2\mathbb{P}(J_A < \delta L^2) + \frac{5}{\delta^4 R^2},
\tag{46}
$$

for all $R > 0$, using $2(1 - \cos\theta) = 4\sin^2(\theta/2) \ge \frac{4}{\pi^2}\theta^2$ on $[-\pi, \pi]$, Markov's inequality, $\pi^2/2 < 5$ (Check 4), and $A_L \leftrightarrow B_L$ symmetry.

We now prove (11). For any density matrix $\sigma$ with $\mathcal{G}(\sigma) = \rho_L$, let $|\Phi\rangle_{AE}$ purify $\sigma$, set $|\Phi_q\rangle = p_q^{-1/2}(\Pi_q \otimes I_E)|\Phi\rangle$ for $p_q > 0$, and put $\omega_{E | q} = \operatorname{Tr}_{A_L} |\Phi_q\rangle\langle\Phi_q|$ and $\omega_E = \sum_q p_q \omega_{E | q} = \operatorname{Tr}_{A_L} |\Phi\rangle\langle\Phi|$. Because $|\Phi\rangle$ and $|\Phi_q\rangle$ are pure, $S(\sigma) = S(\omega_E)$ and $S(\rho_{L, q}) = S(\operatorname{Tr}_E |\Phi_q\rangle\langle\Phi_q|) = S(\omega_{E | q})$. By concavity of von Neumann entropy (from $\sum_q p_q D(\omega_{E | q} \| \omega_E) \ge 0$), $S(\sigma) \ge \sum_q p_q S(\rho_{L, q}) = S_{\mathrm{conf}}(\rho_L)$, so by (7), $D(\sigma \| \rho_L) = S(\rho_L) - S(\sigma) \le H_{\mathrm{Sh}}(S^z_{A_L})$ (here $\operatorname{Tr}(\sigma \ln \rho_L) = \operatorname{Tr}(\mathcal{G}(\sigma)\ln\rho_L) = \operatorname{Tr}(\rho_L \ln \rho_L)$ since $\rho_L$ commutes with every $\Pi_q$). Together with (40), this yields the three upper inequalities in (11).

For the lower inequality in (11), if $4 \le L < e^{1000}$, then $t = \ln L \in [\ln 4, 1000]$; since $t \mapsto t/2 - 121\ln t$ is convex and strictly negative at both $t = \ln 4$ and $t = 1000$ (Check 4), the left-hand side of (11) is negative, while $\Delta S_L = D(\rho_{A_L, 0} \| \rho_L) \ge 0$. Suppose now $L \ge e^{1000}$ (so $L > 1600$, Check 4). Apply Lemma 8.2 to $\rho_{A_L, 0}$, $\rho_L$, and $\{E_{A, d}\}_{d=0}^{K-1}$: $\Delta S_L \ge D_{\mathrm{KL}}(q \| u_K) = \ln K - H_{\mathrm{Sh}}(q) = 2\ln L - H_{\mathrm{Sh}}(q)$. Set $\delta = (\ln L)^{-60}$ and $R = (\ln L)^{121}$. Since $1000 > 120\ln 1000$ (Check 4) and $\frac{d}{dt}(t - 120\ln t) > 0$ for $t \ge 1000$, we have $\delta \ge L^{-1/2}$ and $\delta < 1/4$. Put $M = \lfloor \frac{K R}{2\pi L^{1/2}} \rfloor = \lfloor \frac{R L^{3/2}}{2\pi} \rfloor$, $E = \{d \in \mathbb{Z}/K\mathbb{Z} : |d| \le M\}$, and $\eta = \mathbb{P}(\Delta \notin E)$. By (46) and Lemma 8.1(2), $\eta \le 42 \delta^{1/60} + \frac{5}{\delta^4 R^2} = \frac{42}{\ln L} + \frac{5}{(\ln L)^2} \le \frac{43}{\ln L}$. Note $2M + 1 \le (\frac{1}{\pi} + \frac{1}{8}) R L^{3/2} \le R L^{3/2}$ (Check 4). If $|E| = K$, then $\eta = 0$ and $H_{\mathrm{Sh}}(q) \le \ln K \le \ln(2M + 1) \le \ln(R L^{3/2})$. If $|E| < K$, then $|E| = 2M + 1 > \frac{R L^{3/2}}{\pi}$, so $\frac{K}{|E|} < \frac{\pi L^{1/2}}{R} < L^{1/2}$ (as $R \ge 1000^{121} > \pi$); splitting $H_{\mathrm{Sh}}(q)$ across $E$ and $E^c$ gives

$$
H_{\mathrm{Sh}}(q) \le h_2(\eta) + (1 - \eta)\ln|E| + \eta\ln(K - |E|) \le \ln 2 + \ln|E| + \eta\ln\frac{K}{|E|} \le \ln 2 + \frac{3}{2}\ln L + \ln R + \frac{\eta}{2}\ln L,
$$

where $h_2(\eta) = -\eta\ln\eta - (1 - \eta)\ln(1 - \eta) \le \ln 2$. Subtracting from $2\ln L$ and using $\frac{\eta}{2}\ln L + \ln 2 \le \frac{43}{2} + \ln 2 < 23$ (Check 4) gives $\Delta S_L \ge \frac{1}{2}\ln L - 121\ln\ln L - 23$, proving (11). Dividing by $\ln L$ and forming $2 f(L) - f(2L)$ (using $2(\frac{1}{2}\ln L) - \frac{1}{2}\ln(2L) = \frac{1}{2}\ln L - \frac{1}{2}\ln 2$ and $\ln\ln(2L) = O(\ln\ln L) = o(\ln L)$) yields (12), and the equivalence for the Task follows from $S_L = \Delta S_L + S(\rho_{A_L, 0}) = H_{\mathrm{Sh}}(S^z_{A_L}) + S_{\mathrm{conf}}(\rho_L)$.

Finally, we prove (13). For every $n \in (0, \infty]$, $S_n(\rho_L) \ge S_\infty(\rho_L) = -\ln\|\rho_L\|_\infty$ (for $n > 1$, $\operatorname{Tr}\rho_L^n \le \|\rho_L\|_\infty^{n-1}$; for $n = 1$, $-\sum \lambda_a \ln\lambda_a \ge -\ln\|\rho_L\|_\infty$; for $n \in (0, 1)$, $\operatorname{Tr}\rho_L^n \ge \|\rho_L\|_\infty^{n-1}$). Because $\rho_L = \bigoplus_q p_q \rho_{L, q}$, $\|\rho_L\|_\infty = \max_q (p_q \|\rho_{L, q}\|_\infty) \le \max_q p_q$, giving $S_\infty(\rho_L) \ge -\ln\max_q p_q$. For $4 \le L < 1600$, $\frac{1}{300}\ln L - 5 < 0$ (Check 4), so (13) is trivial. For $L \ge 1600$, since the eigenvalues of $S^z_{A_L}$ lie in $\{-|A_L|/2, \dots, |A_L|/2\}$ (size $|A_L| + 1 < K$), discrete Fourier inversion gives, for every $q$,

$$
p_q = \frac{1}{K}\sum_{k=0}^{K-1} e^{-i q \theta_k} \langle \Omega_L | e^{i\theta_k S^z_{A_L}} | \Omega_L \rangle \le \frac{1}{K}\sum_{k=0}^{K-1} \bigl|\langle \Omega_L | e^{i\theta_k S^z_{A_L}} | \Omega_L \rangle\bigr|.
$$

Inserting $I = \sum_{a, b = 0}^{K - 1} E_{A, a} \otimes E_{B, b}$ and applying Cauchy--Schwarz (using $e^{-i\theta_k S^z_{A_L}} E_{A, a} e^{i\theta_k S^z_{A_L}} = E_{A, a + k}$) yields

$$
\bigl|\langle \Omega_L | e^{i\theta_k S^z_{A_L}} | \Omega_L \rangle\bigr| \le \sum_{a, b = 0}^{K - 1} \sqrt{\langle E_{A, a} \otimes E_{B, b} \rangle \langle E_{A, a + k} \otimes E_{B, b} \rangle} = \sum_{d = 0}^{K - 1} \sqrt{q_d q_{d + k}}.
$$

Summing over $k$ gives $p_q \le \frac{1}{K}\bigl(\sum_{d=0}^{K-1} \sqrt{q_d}\bigr)^2$. With $\delta = L^{-1/5}$ (note $\delta \ge L^{-1/2}$ and $\delta < 1/4$ since $4^5 < 1600$, Check 4), $R = L^{9/20}$, $M = \lfloor \frac{R L^{3/2}}{2\pi} \rfloor$, and $E = \{|d| \le M\}$, Cauchy--Schwarz on $E$ and $E^c$ yields $(\sum_d \sqrt{q_d})^2 \le 2|E| + 2 K \eta \le 2 R L^{3/2} + 2 K \eta$, so $p_q \le 2 R L^{-1/2} + 2\eta$. Here $\eta \le 42 L^{-1/300} + 5 L^{-1/10} \le 47 L^{-1/300}$ and $2 R L^{-1/2} = 2 L^{-1/20} \le 2 L^{-1/300}$, so $p_q \le 96 L^{-1/300} < e^5 L^{-1/300}$ (Check 4), proving (13). $\square$

*Proof of Theorem 4(3).* Existence and monotonicity of $m_L(\infty, s) = -N^{-1}\partial_s E_0(L, s)$ on $(0, \infty)$ were proved in Theorem 4(2); hence $s \mapsto \limsup_L m_L(\infty, s)$ is nondecreasing and bounded in $[0, 1/2]$, so $m_* = \lim_{s \to 0^+}\limsup_L m_L(\infty, s) \in [0, 1/2]$ exists. By Theorem 2(3), $\operatorname{Tr}(H_{\mathrm{col}, x}\rho_{A_L, 0}) = \operatorname{Tr}(H_{x, x+1}\rho_{A_L, 0}) = -L w_L$. Apply Lemma 3.1 with $(\beta_x, h_x = u_x/\beta_x)$ on $A_L$ ($u_x \ge 1$) and $(0, 0)$ on $B_L$, and apply Gibbs's inequality to $\rho_{A_L, 0}$ and $e^{-K_A}/\operatorname{Tr}_{A_L} e^{-K_A}$:

$$
S(\rho_{A_L, 0}) \le \operatorname{Tr}(\rho_{A_L, 0} K_A) + \frac{1}{L}\sum_{x=0}^{L/2-1} \ln Z_L(\beta_x, h_x).
$$

For each $x$, $\frac{1}{L}\ln Z_L(\beta_x, h_x) = L\phi_L(\beta_x, h_x) - \frac{\beta_x}{L} E_0(L, h_x)$, and by monotonicity of $m_L(\infty, s)$ and continuity of $E_0(L, s)$ at $s = 0$, $-E_0(L, h_x) = -E_0(L, 0) + L^2 \int_0^{h_x} m_L(\infty, s)\, ds \le 2L^2 w_L + L^2 h_x m_L(\infty, h_x)$. Substituting this, $\beta_x h_x = u_x$, and (17) (since $\beta_x h_x = u_x \ge 1$) yields (19).

Choosing uniform $\beta_x = \beta > 0$ and $u_x = u \ge 1$ ($h_x = u/\beta$) in (19) and adding $S_L - S(\rho_{A_L, 0}) \le \frac{1}{2}\ln L + \ln\ln L + 5$ gives

$$
S_L \le \beta L w_L + \frac{L^2}{2}\Bigl[u\Bigl(m_L(\infty, u/\beta) - \frac{1}{|A_L|}\operatorname{Tr}(S^x_{A_L}\rho_{A_L, 0})\Bigr) + e(u^2 + 4u + 5) e^{-u}\Bigr] + \frac{1}{2}\ln L + \ln\ln L + 5.
$$

Dividing by $L^2$, taking $\limsup_{L \to \infty}$ at fixed $\beta, u$ (using (10), which implies $\liminf_L |A_L|^{-1}\operatorname{Tr}(S^x_{A_L}\rho_{A_L, 0}) = m_1$), and then sending $\beta \to \infty$ gives (20). Since $S_L \ge 0$, dividing (20) by $u$ and sending $u \to \infty$ yields $m_1 \le m_*$; if $m_1 = m_*$, sending $u \to \infty$ in (20) gives $\limsup_L S_L / L^2 = 0$. Finally, for any $\beta > 0$ and $\epsilon > 0$, $\phi_L(\beta, \epsilon) = \beta \int_\epsilon^\infty (m_L(\infty, s) - m_L(\beta, s))\, ds$. Since $|m_L(\infty, s) - m_L(\beta, s)| \le 1$ and $\phi_L(\beta, \cdot)$ is continuous at $0$, letting $\epsilon \to 0^+$ and substituting $s = u/\beta$ gives $\phi_L(\beta) = \int_0^\infty (m_L(\infty, u/\beta) - m_L(\beta, u/\beta))\, du$. $\square$

---

## 9. How the computation enters

The standalone script `verify.py` uses only the Python standard library (`argparse`, `fractions`, `itertools`, `sys`) and `python-flint` (`arb`, `arb_mat`, `ctx`), with `ctx.threads = 1`, zero `assert` statements, and zero floating-point arithmetic. Every division acts on `Fraction` or `arb` (or exact integer floor division `//`), and every required inequality passes through `require(cond, msg)` (which demands `cond is True`, so indeterminate overlapping `arb` balls are rejected with `NOT VERIFIED` and exit status `1`). Running `verify.py` with Python `3.13.18` and `python-flint` `0.9.0` at default precision `--prec 128` produces `check_output.txt` (`VERIFIED`, exit status `0`, empty stderr, 3 min 34.56 s wall time, 254,632 KB peak RSS on one core), performing four checks:

1. **Check 1 (`check_variational_circuit`, Lemma 4.1 Case 1 and Theorem 3 lower bound):** verifies exact integer orthogonality of the 12 unnormalized $2 \times 2$-plaquette basis vectors; builds the exact-formula unit vector $|\phi\rangle$ and orthogonal Cayley gate $U$ from the 12 rational parameters with denominator $10000$; checks $\|\phi\|^2 = 1$, $U^T U = I_{16}$, $D_4$ invariance of $|\phi\rangle$ and $U$, and equality of all four single-site RDMs and all four edge RDMs to radius $< 10^{-20}$; evaluates all four internal odd-plaquette bonds and all four inter-plaquette orientations, certifying
   $$
   e_{\mathrm{in}} = [-0.271483737282868992 \pm 3.28 \times 10^{-19}], \qquad e_{\mathrm{out}} = [-0.271541441085216931 \pm 4.60 \times 10^{-19}],
   $$
   $$
   e_{\mathrm{in}} + e_{\mathrm{out}} = [-0.543025178368085924 \pm 2.13 \times 10^{-19}] < -\frac{543}{1000},
   $$
   and $2 D_{\mathrm{KL}}(543/1000 \,\|\, 1/2) = [0.00740514388117349571 \pm 1.53 \times 10^{-21}] > 74/10000$.
2. **Check 2 (`check_torus_4x4`, Lemma 4.1 Case 2 and Theorem 3 upper bound):** verifies the Gray-code bijection and all 32 edges of $\Lambda_4 \cong Q_4$, the $S_4$ character orbits of $G_0 = (\mathbb{Z}/2\mathbb{Z})^4$, every graph automorphism, signed involution, stabilizer-size preservation, exact integer commutation with $H_{m, k}$, orbit orthogonality, symmetry of every reduced block $H_b$, total dimension $65536$ across $132$ blocks (maximum dimension $395$), and $\operatorname{Tr}(H_4^2) = [262144.000000000000 \pm 3 \times 10^{-17}]$ (exact $262144$). On the $(m = 8, k = 0, +, +, +)$ block, it produces an exact zero-radius nonzero vector (`is_exact()` verified on every entry) with Rayleigh quotient $[-8.99978144250221896 \pm 3.66 \times 10^{-18}]$, i.e., $[-0.562486340156388685 \pm 2.29 \times 10^{-19}] < -543/1000$ per site. At $\beta = 57/20$, it encloses $\operatorname{Tr}(e^{-\beta H_b}) = \|e^{-(\beta/2) H_b}\|_F^2$ to certify $\ln Z_4(57/20) = [26.7127511529486148 \pm 3.46 \times 10^{-17}]$,
   $$
   c_{\mathrm{quad}} = [0.0609984735296442136 \pm 2.07 \times 10^{-20}] < \frac{61}{1000}, \qquad c_{\mathrm{lin}} = [0.773775000000000000 \pm 3 \times 10^{-23}] < \frac{78}{100},
   $$
   and $61/1000 + 78/400 < \frac{1}{2}\ln 2 = [0.346573590279972655 \pm 2.92 \times 10^{-19}]$.
3. **Check 3 (`check_kls_lro`, Lemma 5.2 and Lemma 5.3):** evaluates the graded-grid upper bound ($M = 320$) on $I_2(543/4000)$ using $1 - \gamma(x, y) = \sin^2(x/2) + \sin^2(y/2)$ plus the polar corner bound $[4.82960397791395824 \times 10^{-6} \pm 2.84 \times 10^{-24}]$, certifying $I_{2, \mathrm{ub}} = [0.130305151554512554 \pm 1.83 \times 10^{-19}] < 1304/10000$, $s_\infty \ge [0.0340073484454874462 \pm 1.75 \times 10^{-20}] > 34/1000$, $\liminf m_2(L) \ge [0.260796274687685852 \pm 2.38 \times 10^{-19}] > 26/100$, $I_{2, \mathrm{ub}} + \mathrm{ax}(200) < \frac{3}{2} w_{\mathrm{lo}}$, $s_{200} \ge [0.0215287616060716465 \pm 2.29 \times 10^{-20}] > 1/50$, and $s_{1600} \ge [0.0318688519416120454 \pm 4.03 \times 10^{-20}] > 1/32$. It also sums $I_{2, L}(543/4000)$ directly for every $L \in \{4, 8, \dots, 196\}$, certifying $I_{2, L}(w_{\mathrm{lo}}) < \frac{3}{2} w_{\mathrm{lo}}$, $\min_{L \in \{4,\dots,196\}} s_L \ge [0.0371078738619295081 \pm 1.29 \times 10^{-20}] > 1/50$ (attained at $L = 196$), and $2 s_L - \sqrt{5}/(8L) > 1/50$ for $L = 4$ ($\ge 0.1339$), $L = 8$ ($\ge 0.1054$), and $L = 12$ ($\ge 0.0938$).
4. **Check 4 (`check_scalar_constants`):** certifies all 39 elementary scalar inequalities used in Theorems 2 and 4 (including $\frac{1}{2}\ln(902\pi e) = [4.47467220295601192 \pm 4.26 \times 10^{-18}] < 5$, the Lee--Yang zero-gap inequality $[0.0737710550069450266 \pm 2.01 \times 10^{-20}] < [0.111461969129688568 \pm 1.76 \times 10^{-19}]$, the small-ball induction factor $[1.68199884204930834 \pm 4.59 \times 10^{-18}] < 7/4$, and the pinned-field area-law constants $c_{\le 1} = [6.77944172698431052 \pm 2.53 \times 10^{-18}] < 7$ and $c_{> 1} = [4.91370576241642578 \pm 2.66 \times 10^{-18}] < 7$).

---

## 10. Relation to earlier work and sources

### 10.1. Relation to the opened literature

- **Metlitski and Grover [2]** derived the logarithmic correction $b \ln L$ with $b = (N - 1)/2$ (Eq. (1.5)) in the $O(N)$ nonlinear sigma model for a smooth cylinder cut on an $L \times L$ torus (Fig. 1), and emphasized the non-commuting limits $\lim_{L \to \infty}\lim_{h \to 0} S_n$ (Eq. (3.87)) versus $\lim_{h \to 0}\lim_{L \to \infty} S_n$ (Eq. (3.88)). The PC-90708 statement [1] asks for Eq. (1.5) in the order (3.87) for the square-lattice spin-1/2 XY model ($N = 2, d = 2, b = 1/2$), noting that the only known rigorous bound was $0 \le S_L \le \frac{\ln 2}{2} L^2$ and that the authors knew of no proof that $\Omega_L$ is the global ground state of $H_L$ for all $L$. Theorem 1 resolves the global ground-state question; Theorem 3 gives explicit unconditional two-sided bounds strictly improving the trivial upper bound at every $L \in 4\mathbb{N}$; and Theorems 2 and 4 address the symmetry-restoration contribution, pinned-field companion regime, and thermodynamic/magnetization reductions, while leaving Milestones 1--4 open.
- **Benini, García-Valdecasas, and Vitouladitis [3]** computed the entanglement asymmetry $\Delta S_A$ of a subsystem in continuum effective field theories of Goldstone modes, obtaining $b \log(\mu R)$ with $b = \mathcal{N}_{G/H}(d - 2)/2$ in $d$ spacetime dimensions (equal to $1/2$ for $U(1)$ in $d = 3$). Theorem 2(3) establishes a fully rigorous finite-volume lattice counterpart directly in the exact ground state $\Omega_L$ of $H_L$ (with no UV cutoff $\mu$, no effective-field-theory approximation, and explicit error bounds): both $\Delta S_L = D(\rho_{A_L, 0} \| \rho_L)$ and $H_{\mathrm{Sh}}(S^z_{A_L})$ scale as $\frac{1}{2}\ln L + O(\ln\ln L)$, and the same coefficient $1/2$ emerges in $(2\Delta S_L - \Delta S_{2L})/\ln L$. As noted in [1] and Section 1.3, this isolates the symmetry-restoration term rather than bounding $S_L$ itself.
- **Brandão and Cramer [4]** proved (Proposition 1) that for a translationally invariant nearest-neighbour Hamiltonian in $d$ dimensions and a cubic region of side $l$, low-temperature specific heat $c(T) \le k(\Delta/T)^\gamma e^{-\Delta/T}$ yields $S(\rho_R) \le C_0 l^{d-1}\log l$ (leaving removal of $\log l$ as an open question), while $c(T) \le k(T/\Delta)^\gamma$ yields $S(\rho_R) \le C_0 l^{d - 1 + 1/(\gamma + 1)}$. For a unique ground state, $c(T) \le k T^\gamma$ implies $\phi_L(\beta) \le (k/\gamma)\beta^{-\gamma}$. Exploiting reflection positivity and a spatially varying inverse temperature $\beta_x$ on the cylinder cut, Theorem 4(1) yields a strict area law $O(L)$ whenever $\phi_L(\beta) \le C \beta^{-\gamma}$ with $\gamma > 1$ (including the exponential regime of Theorem 4(2), removing the $\log L$ factor for $h > 0$), $O(L\ln L)$ for $\gamma = 1$, and $O(L^{2/(1+\gamma)}) = O(L^{1 + (1-\gamma)/(1+\gamma)})$ for $\gamma \in (0, 1)$ (strictly smaller exponent than $1 + 1/(\gamma + 1)$).
- **Rayudu and Takahashi [5]** defined the class of two-body Lee--Yang qubit Hamiltonians $H = \sum_{ij}(-w^z_{ij} Z_i Z_j + w^x_{ij} X_i X_j + w^y_{ij} Y_i Y_j + w^{xy}_{ij} X_i Y_j + w^{yx}_{ij} Y_i X_j)$ with a field term $-h \sum_i Z_i$ (which includes $W_1^{\otimes \Lambda_L} H_L (W_1^\dagger)^{\otimes \Lambda_L}$ with $w^z = 1/4, w^x = -1/4, w^y = 0$ and $h_{\mathrm{RT}} = s/2$), and proved (Theorem `thm:spectral_gap`) that the ground state is nondegenerate with gap $E_1 - E_0 \ge h_{\mathrm{RT}} / 4$ ($= s/8$ in our units), using the full multivariate Trotterized Lee--Yang theorem and stating in Section 1 that they did not know whether the continuum univariate Lee--Yang theorem suffices to prove the spectral gap. For $H_L(s)$, our Hadamard three-lines proof in Theorem 4(2) uses only the continuum univariate zero-freeness of $Z_L(\beta, h)$ on $\mathbb{H}_+$ and gives the sharp gap $E_1(L, s) - E_0(L, s) \ge s$ ($= 2 h_{\mathrm{RT}}$, attained by uncoupled spins) together with the uniform excess free-energy bound (17) and the strict area law $7 h^{-1/2} L$.
- **Benassi, Lees, and Ueltschi [6, 7] and Fröhlich and Ueltschi [8]** proved Griffiths--Ginibre correlation inequalities for products of $S^x$ and $S^y$ operators in the spin-1/2 quantum XY model [6, Theorem 1 and Corollary 2; 7] and the dominance bound $|\langle S^y_0 S^y_x \rangle| \le \langle S^x_0 S^x_x \rangle$ [8, Section 4]. None of these directly gives $\langle S^z_i S^z_j \rangle \le 0$ for $i \ne j$, which we prove in Lemma 5.1 by invariance of the nonnegative cone spanned by $\{X_A Z_B\}$ under rotated symmetric Trotter steps.

*Note on classical methods.* Several standard tools invoked conceptually in the proof have classical origins (spin-reflection positivity and SVD sector comparison, chessboard estimates, infrared bounds and long-range order in the 2D quantum XY model, Asano contractions and Lee--Yang zeros for quantum spin systems, Araki's imaginary-time locality bound, and Petz's proof of monotonicity of relative entropy). Those classical original papers were not opened during this work and are therefore not listed as references; instead, every argument depending on them is proved completely from scratch in Sections 2--8. The main new ingredients specific to this work are: the resolution of global ground-state uniqueness for $H_L$ (Theorem 1), the Pauli-cone proof of $\langle S^z_i S^z_j \rangle \le 0$ (Lemma 5.1), the skew-symmetric two-mark link-operator bound with a shifted-Legendre kernel giving $\operatorname{Var}_{\Omega_L}(S^z_{A_L}) \le 424 L(\ln L)^2$ without a $J_z$ term (Section 6), the combination of the inhomogeneous-$(\beta, h)$ chessboard inequality with univariate Lee--Yang and Hadamard three-lines giving the sharp gap $s$ and strict area law $7 h^{-1/2} L$ (Theorem 4), the quantitative small-ball bound on $J_A$ from single-slice Lee--Yang zero-freeness and Bessel approximation (Lemma 8.1) paired with the canonical phase POVM to prove the two-sided $\frac{1}{2}\ln L$ bound and the Rényi lower bound (Theorem 2(3)), and the certified $Q_4$ / two-layer circuit two-sided bounds on $S_L$ (Theorem 3).

### 10.2. Sources (all opened and checked directly)

1. Physics Commons issue #5712 (PC-90708), *The Goldstone logarithm in entanglement: prove the Metlitski--Grover coefficient 1/2 for the two-dimensional spin-1/2 XY model*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/5712`. Read in full (including issue comments).
2. M. A. Metlitski and T. Grover, *Entanglement entropy of systems with spontaneously broken continuous symmetry*, arXiv:1112.5166v2 (2015). Read in the arXiv source: abstract, Section I (Eq. (1.5) and Fig. 1), and Section III (Eqs. (3.87)--(3.88)).
3. F. Benini, E. García-Valdecasas, and S. Vitouladitis, *Higher-form entanglement asymmetry. Part I. The limits of symmetry breaking*, J. High Energy Phys. 05 (2026) 202, doi:10.1007/JHEP05(2026)202, arXiv:2512.15898v2. Read in the arXiv source: Section 1 (definition of entanglement asymmetry and the Metlitski--Grover coefficient discussion) and Section 3 (around the Goldstone asymmetry scaling).
4. F. G. S. L. Brandão and M. Cramer, *Entanglement area law from specific heat capacity*, Phys. Rev. B 92, 115134 (2015), doi:10.1103/PhysRevB.92.115134, arXiv:1409.5946v3. Read in the arXiv source: main text, Proposition 1, and discussion of removing the logarithmic factor.
5. C. Rayudu and J. Takahashi, *Spectral gap of Lee-Yang Hamiltonians*, arXiv:2607.10765v1 (2026). Read in the arXiv source: Section 1 (introduction), definition of Lee--Yang Hamiltonians, and statement of the spectral-gap theorem (`thm:spectral_gap`).
6. C. Benassi, B. Lees, and D. Ueltschi, *Correlation inequalities for the quantum XY model*, J. Stat. Phys. 164, 1157--1166 (2016), doi:10.1007/s10955-016-1580-2, arXiv:1510.03215v3. Read in the arXiv source: abstract, Theorem 1, Corollary 2, and Sections 1--3.
7. C. Benassi, B. Lees, and D. Ueltschi, *Correlation inequalities for classical and quantum XY models*, Springer INdAM Series 18, pp. 15--31 (2017), doi:10.1007/978-3-319-58904-6_2, arXiv:1611.06019v1. Read in the arXiv source: definitions and main theorem statements for the spin-1/2 quantum XY model.
8. J. Fröhlich and D. Ueltschi, *Some properties of correlations of quantum lattice systems in thermal equilibrium*, J. Math. Phys. 56, 053302 (2015), doi:10.1063/1.4921305, arXiv:1412.2534v2. Read in the arXiv source: Section 4 (quantum correlation inequalities).
