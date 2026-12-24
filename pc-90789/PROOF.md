# Exact $O(S)$ Ground-State Energy, Rigorous $\psi_2$ Zero-Point Selection, and Mesoscopic Quantum Order by Disorder in the Pyrochlore XY Antiferromagnet

## 1. Model, notation, and main results

### 1.1. Lattice, local frames, and Hamiltonian

We work with the pyrochlore XY antiferromagnet defined in problem PC-90789 (issue `#5808`), following Zhitomirsky, Gvozdikova, Holdsworth, and Moessner [1, Eq. (3)] and Savary, Ross, Gaulin, Ruff, and Balents [2, Eq. (6)]. Lengths are measured in units of the conventional cubic cell. Let
$$
F = \Bigl\{\tfrac{1}{2}(m_1, m_2, m_3) : (m_1, m_2, m_3) \in \mathbb{Z}^3,\; m_1 + m_2 + m_3 \text{ even}\Bigr\}
\tag{1}
$$
be the face-centred cubic (FCC) Bravais lattice, with primitive vectors
$$
\mathbf{a}_1 = \bigl(0, \tfrac{1}{2}, \tfrac{1}{2}\bigr), \qquad
\mathbf{a}_2 = \bigl(\tfrac{1}{2}, 0, \tfrac{1}{2}\bigr), \qquad
\mathbf{a}_3 = \bigl(\tfrac{1}{2}, \tfrac{1}{2}, 0\bigr),
\tag{2}
$$
and set $\mathbf{a}_0 = (0, 0, 0)$. The four tetrahedral basis vectors are
$$
\mathbf{b}_0 = \bigl(\tfrac{1}{4}, \tfrac{1}{4}, \tfrac{1}{4}\bigr), \qquad
\mathbf{b}_1 = \bigl(\tfrac{1}{4}, 0, 0\bigr), \qquad
\mathbf{b}_2 = \bigl(0, \tfrac{1}{4}, 0\bigr), \qquad
\mathbf{b}_3 = \bigl(0, 0, \tfrac{1}{4}\bigr).
\tag{3}
$$
For an integer $L \ge 2$, let $F_L = F / (L \mathbb{Z}^3)$ (so $|F_L| = 4 L^3$). The periodic pyrochlore lattice is $\mathcal{P}_L = \{(\mathbf{R}, n) \equiv \mathbf{R} + \mathbf{b}_n \pmod{L\mathbb{Z}^3} : \mathbf{R} \in F_L,\; n \in \{0, 1, 2, 3\}\}$, which has $N_S = 16 L^3$ sites. We write $n_i \in \{0, 1, 2, 3\}$ for the sublattice index of site $i \in \mathcal{P}_L$. Two sites $i, j \in \mathcal{P}_L$ are nearest neighbours, written $\langle i, j \rangle$ (each unordered pair counted once), if their toroidal distance is $\sqrt{2}/4$; each site has six nearest neighbours, two on each of the other three sublattices, and $\hat{\mathbf{r}}_{ij}$ denotes the unit vector pointing from $j$ to $i$ along the shortest connecting displacement.

The local right-handed orthonormal frames $(\hat{\mathbf{x}}_n, \hat{\mathbf{y}}_n, \hat{\mathbf{z}}_n)$ ($n \in \{0, 1, 2, 3\}$) are
$$
\begin{aligned}
\hat{\mathbf{z}}_0 &= \tfrac{1}{\sqrt{3}}(1,1,1), & \hat{\mathbf{z}}_1 &= \tfrac{1}{\sqrt{3}}(1,-1,-1), & \hat{\mathbf{z}}_2 &= \tfrac{1}{\sqrt{3}}(-1,1,-1), & \hat{\mathbf{z}}_3 &= \tfrac{1}{\sqrt{3}}(-1,-1,1), \\
\hat{\mathbf{x}}_0 &= \tfrac{1}{\sqrt{6}}(-2,1,1), & \hat{\mathbf{x}}_1 &= \tfrac{1}{\sqrt{6}}(-2,-1,-1), & \hat{\mathbf{x}}_2 &= \tfrac{1}{\sqrt{6}}(2,1,-1), & \hat{\mathbf{x}}_3 &= \tfrac{1}{\sqrt{6}}(2,-1,1), \\
\hat{\mathbf{y}}_0 &= \tfrac{1}{\sqrt{2}}(0,-1,1), & \hat{\mathbf{y}}_1 &= \tfrac{1}{\sqrt{2}}(0,1,-1), & \hat{\mathbf{y}}_2 &= \tfrac{1}{\sqrt{2}}(0,-1,-1), & \hat{\mathbf{y}}_3 &= \tfrac{1}{\sqrt{2}}(0,1,1),
\end{aligned}
\tag{4}
$$
satisfying $\hat{\mathbf{x}}_n \times \hat{\mathbf{y}}_n = \hat{\mathbf{z}}_n$ and $\mathbf{b}_n = \tfrac{1}{8}(1, 1, 1) + \tfrac{\sqrt{3}}{8}\hat{\mathbf{z}}_n$.

Fix a spin quantum number $S \in \tfrac{1}{2}\mathbb{N} = \{\tfrac{1}{2}, 1, \tfrac{3}{2}, \dots\}$ and coupling $j_a > 0$. On the Hilbert space $\mathcal{H}_L = (\mathbb{C}^{2S+1})^{\otimes N_S}$, let $S_i^x, S_i^y, S_i^z$ denote the spin-$S$ operators at site $i$ in the local frame of sublattice $n_i$, with $S_i^\pm = S_i^x \pm i S_i^y$ and $\mathbf{S}_i^\perp = S_i^x \hat{\mathbf{x}}_{n_i} + S_i^y \hat{\mathbf{y}}_{n_i}$. The Hamiltonian is
$$
H_L^{(S)}(j_a) = \sum_{\langle i, j \rangle} \Bigl[\mathbf{S}_i^\perp \cdot \mathbf{S}_j^\perp + j_a (\mathbf{S}_i^\perp \cdot \hat{\mathbf{r}}_{ij})(\mathbf{S}_j^\perp \cdot \hat{\mathbf{r}}_{ij})\Bigr].
\tag{5}
$$
As verified algebraically in Lemma 1 below (and certified in exact $\mathbb{Q}(\sqrt{3})$ arithmetic by `verify.py`, Step A1), $H_L^{(S)}(j_a)$ coincides identically with the Savary et al. form [2, Eq. (6)] at $J_{zz} = J_{z\pm} = 0$:
$$
H_L^{(S)}(j_a) = \sum_{\langle i, j \rangle} \Bigl[-J_\pm\bigl(S_i^+ S_j^- + S_i^- S_j^+\bigr) + J_{\pm\pm}\bigl(\gamma_{ij} S_i^+ S_j^+ + \bar{\gamma}_{ij} S_i^- S_j^-\bigr)\Bigr],
\tag{6}
$$
where $J_\pm = \frac{2+j_a}{12}$, $J_{\pm\pm} = \frac{4-j_a}{12}$, and $\gamma_{ij}$ depends only on the sublattice pair $\{n_i, n_j\}$: $\gamma = 1$ on $\{0, 1\}$ and $\{2, 3\}$, $\gamma = \omega = e^{2\pi i/3}$ on $\{0, 2\}$ and $\{1, 3\}$, and $\gamma = \omega^2$ on $\{0, 3\}$ and $\{1, 2\}$.

Let $E_0(L, S; j_a) = \min \operatorname{spec} H_L^{(S)}(j_a)$ be the ground-state energy on $\mathcal{P}_L$. A ground state of $H_L^{(S)}(j_a)$ is a state $\omega_{L, S}$ on $\mathcal{B}(\mathcal{H}_L)$ satisfying $\omega_{L, S}(H_L^{(S)}(j_a)) = E_0(L, S; j_a)$.

### 1.2. Classical ground states, harmonic zero-point energy, and order parameters

For every $j_a > 0$, the classical ground states (obtained by replacing $\mathbf{S}_i$ with vectors in $\mathbb{R}^3$ of length $S$) form the one-parameter circle
$$
\mathbf{S}_i(\phi) = S\bigl(\cos\phi\,\hat{\mathbf{x}}_{n_i} + \sin\phi\,\hat{\mathbf{y}}_{n_i}\bigr), \qquad \phi \in [0, 2\pi),
\tag{7}
$$
with classical ground-state energy per spin $S^2 e_{\mathrm{cl}}(j_a)$, where
$$
e_{\mathrm{cl}}(j_a) = -\frac{2 + j_a}{2}.
\tag{8}
$$
The six angles $\phi \in \frac{\pi}{3}\mathbb{Z}$ are the non-coplanar $\psi_2$ states, and the six angles $\phi \in \frac{\pi}{6} + \frac{\pi}{3}\mathbb{Z}$ are the coplanar $\psi_3$ states.

Set $\alpha = \alpha(j_a) := \frac{4 - j_a}{2 + j_a} = \frac{J_{\pm\pm}}{J_\pm}$; as $j_a$ ranges over $(0, 1]$, $\alpha$ ranges over $[1, 2)$. For $\mathbf{p} = (p_1, p_2, p_3) \in [0, \pi]^3$ and $\phi \in \mathbb{R}$, define the bond weights
$$
w_r(\alpha, \phi) = 1 + \alpha \cos\Bigl(2\phi + \frac{2\pi r}{3}\Bigr) \qquad (r = 0, 1, 2),
\tag{9}
$$
and the $4 \times 4$ real symmetric matrix $\widetilde{B}(\mathbf{p}; \alpha, \phi) = I_4 - Y(\mathbf{p}; \alpha, \phi)$, where $Y_{nn} = 0$ and for $n \ne m$,
$$
Y_{nm}(\mathbf{p}; \alpha, \phi) = \frac{1}{3} w_{nm}(\alpha, \phi) \cos(u_{nm}(\mathbf{p})),
\tag{10}
$$
with $w_{01} = w_{23} = w_0$, $w_{02} = w_{13} = w_1$, $w_{03} = w_{12} = w_2$, and
$$
\begin{aligned}
u_{01} &= \tfrac{p_2 + p_3}{2}, & u_{23} &= \tfrac{p_2 - p_3}{2}, &
u_{02} &= \tfrac{p_3 + p_1}{2}, & u_{13} &= \tfrac{p_3 - p_1}{2}, &
u_{03} &= \tfrac{p_1 + p_2}{2}, & u_{12} &= \tfrac{p_1 - p_2}{2}.
\end{aligned}
\tag{11}
$$
In Section 3 we show that $\widetilde{B}(\mathbf{p}; \alpha, \phi)$ is positive semidefinite for all $j_a > 0$ ($\alpha \in (-1, 2)$) and strictly positive definite for almost every $\mathbf{p} \in [0, \pi]^3$, and that the four harmonic magnon energies of Zhitomirsky et al. [1, Eqs. (5)--(7)] about $\mathbf{S}_i(\phi)$ are $\varepsilon_{\mathbf{p}}^{(n)}(\phi) = (2 + j_a) S \sqrt{\lambda_n(\widetilde{B}(\mathbf{p}; \alpha, \phi))}$ ($n = 1, 2, 3, 4$), where $\lambda_n(\widetilde{B})$ are the eigenvalues of $\widetilde{B}$. The harmonic zero-point energy per spin [1, Eq. (8)] in units of $S$ is therefore
$$
\Delta E(\phi; j_a) = e_{\mathrm{cl}}(j_a) + \frac{1}{8}\sum_{n=1}^{4} \Bigl\langle \frac{\varepsilon_{\mathbf{p}}^{(n)}(\phi)}{S}\Bigr\rangle_{\mathrm{BZ}} = \frac{2 + j_a}{2}\bigl(F(\alpha(j_a), \phi) - 1\bigr),
\tag{12}
$$
where
$$
F(\alpha, \phi) := \frac{1}{4}\int_{[0, \pi]^3} \operatorname{Tr}\!\bigl(\widetilde{B}(\mathbf{p}; \alpha, \phi)^{1/2}\bigr)\,\frac{d^3 p}{\pi^3}.
\tag{13}
$$
We also write $g(\phi; j_a) := \Delta E(\phi; j_a) - e_{\mathrm{cl}}(j_a) = |e_{\mathrm{cl}}(j_a)| F(\alpha(j_a), \phi) > 0$.

For any finite subset $\Lambda \subset \mathcal{P}_L$, define the averaged raising operator and six-fold order parameter
$$
\Phi_\Lambda = \frac{1}{|\Lambda|}\sum_{i \in \Lambda} S_i^+, \qquad \mathcal{O}_\Lambda = \frac{1}{2}\Bigl(\Phi_\Lambda^6 + (\Phi_\Lambda^\dagger)^6\Bigr).
\tag{14}
$$
Taking $\Lambda = \mathcal{P}_L$ recovers $\Phi_L$ and $\mathcal{O}_L$ from the problem statement. For an integer side length $\ell \ge 1$ and $\mathbf{R}_0 \in F_L$, let
$$
B_\ell(\mathbf{R}_0) := \bigl\{(\mathbf{R}, n) \in \mathcal{P}_L : \mathbf{R} - \mathbf{R}_0 \in F \cap [0, \ell)^3 \pmod{L\mathbb{Z}^3},\; n \in \{0, 1, 2, 3\}\bigr\}
\tag{15}
$$
be the cubic box of $16 \ell^3$ spins translated by $\mathbf{R}_0$ (well-defined and embedded without wraparound whenever $L \ge \ell + 1$).

### 1.3. Main results and scope

**Theorem 1 (Exact $O(S)$ ground-state energy for all $j_a > 0$).**
*For every $j_a > 0$ and every $S \in \tfrac{1}{2}\mathbb{N}$, the thermodynamic ground-state energy density*
$$
e_0(S; j_a) := \lim_{L \to \infty} \frac{E_0(L, S; j_a)}{N_S}
\tag{16}
$$
*exists. Moreover, for every $j_a > 0$,*
$$
\lim_{S \to \infty} \frac{1}{S}\bigl(e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)\bigr) = \min_{\phi \in [0, 2\pi)} \Delta E(\phi; j_a).
\tag{17}
$$
*More precisely, the lower bound holds with the explicit quantitative rate*
$$
\frac{1}{S}\bigl(e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)\bigr) \ge \min_{\phi \in [0, 2\pi)} \Delta E(\phi; j_a) - C_{\mathrm{lb}}(j_a) S^{-1/10}
\tag{18}
$$
*for a finite constant $C_{\mathrm{lb}}(j_a)$ and all $S \ge S_1(j_a)$.*

**Theorem 2 (Rigorous $\psi_2$ selection in the harmonic zero-point energy for all $j_a \in (0, 1]$).**
*For every $j_a \in (0, 1]$ (equivalently $\alpha \in [1, 2)$), the function $\phi \mapsto \Delta E(\phi; j_a)$ is even, $\frac{\pi}{3}$-periodic, smooth on $\mathbb{R}$, strictly increasing on $[0, \frac{\pi}{6}]$, and attains its unique global minimum modulo $\frac{\pi}{3}$ at the $\psi_2$ angles $\phi \in \frac{\pi}{3}\mathbb{Z}$. Moreover, for all $j_a \in (0, 1]$ and all $\phi \in \mathbb{R}$,*
$$
\Delta E(\phi; j_a) - \Delta E(0; j_a) \ge \frac{2 + j_a}{2} \cdot \frac{1}{50000}\sin^2(3\phi) > \frac{1}{50000}\sin^2(3\phi).
\tag{19}
$$

**Corollary 1 (Complete solution of Milestone 2 of PC-90789).**
*Combining Theorems 1 and 2 yields, for every $j_a \in (0, 1]$,*
$$
\lim_{S \to \infty} \frac{1}{S}\Bigl[\lim_{L \to \infty} \frac{E_0(L, S; j_a)}{N_S} - S^2 e_{\mathrm{cl}}(j_a)\Bigr] = \min_{\phi \in [0, 2\pi)} \Delta E(\phi; j_a) = \Delta E(0; j_a).
\tag{20}
$$
*In particular, both $\liminf_{L\to\infty}$ and $\limsup_{L\to\infty}$ coincide and equal $e_0(S; j_a)$.*

**Theorem 3 (Thermodynamic-limit local and mesoscopic quantum order by disorder).**
*Fix any $j_a \in (0, 1]$ and any choice of ground states $\omega_{L, S}$ of $H_L^{(S)}(j_a)$ ($L \ge 2$). Let $1 \le \ell'(S) \le \lfloor S^{1/5}\rfloor$ be any integer box scale (either fixed independently of $S$ or growing with $S$ up to $\lfloor S^{1/5}\rfloor$). Then:*
1. *(Mesoscopic six-fold $\psi_2$ selection)*
$$
\lim_{S \to \infty} \liminf_{L \to \infty} \frac{1}{|F_L|}\sum_{\mathbf{R}_0 \in F_L} \frac{\omega_{L, S}\bigl(\mathcal{O}_{B_{\ell'(S)}(\mathbf{R}_0)}\bigr)}{S^6} = 1.
\tag{21}
$$
2. *(Single-tetrahedron and single-site $\psi_2$ selection)* Writing $\mathcal{T}_L$ for the set of $8 L^3$ elementary tetrahedra of $\mathcal{P}_L$,
$$
\lim_{S \to \infty} \liminf_{L \to \infty} \frac{1}{|\mathcal{T}_L|}\sum_{t \in \mathcal{T}_L} \frac{\omega_{L, S}(\mathcal{O}_t)}{S^6} = 1, \qquad
\lim_{S \to \infty} \liminf_{L \to \infty} \frac{1}{N_S}\sum_{i \in \mathcal{P}_L} \frac{\omega_{L, S}\bigl((S_i^+)^6 + (S_i^-)^6\bigr)}{2 S^6} = 1.
\tag{22}
$$
3. *(Mesoscopic in-plane spin alignment)* For every displacement sequence $(\mathbf{d}(S), n, m)$ with $\mathbf{d}(S) \in F$, $\|\mathbf{d}(S)\|_\infty < \ell'(S)$, and $n, m \in \{0, 1, 2, 3\}$,
$$
\lim_{S \to \infty} \liminf_{L \to \infty} \frac{1}{|F_L|}\sum_{\mathbf{R} \in F_L} \frac{\omega_{L, S}\bigl(S_{\mathbf{R}, n}^x S_{\mathbf{R}+\mathbf{d}(S), m}^x + S_{\mathbf{R}, n}^y S_{\mathbf{R}+\mathbf{d}(S), m}^y\bigr)}{S^2} = 1.
\tag{23}
$$

**Scope and open status of Milestones 1 and 3.** This document establishes a **partial result** on PC-90789: it gives a complete, unconditional proof of **Milestone 2** (Theorems 1 and 2, Corollary 1) together with a strong thermodynamic-limit mesoscopic order-by-disorder theorem (Theorem 3) showing that in every infinite-volume ground state at large $S$, almost every box of side up to $\sim S^{1/5}$ is locked to one of the six $\psi_2$ orientations with order parameter approaching $+1$. **Milestone 1** (macroscopic long-range order $\liminf_{L\to\infty}\omega_{L,S}(\Phi_L^\dagger \Phi_L)/S^2 \ge c_0(j_a) > 0$) and **Milestone 3** (the full Task, $\liminf_{L\to\infty}\omega_{L,S}(\mathcal{O}_L)/S^6 \ge c(j_a) > 0$) remain **open**.

Two structural obstructions explain why energy-density methods alone do not reach Milestones 1 and 3. First, we checked standard reflection planes of the pyrochlore lattice and found no reflection-positive representation for $j_a \in (0, 1]$: planes cutting bonds between tetrahedra produce an indefinite inter-half coupling matrix (eigenvalues $\approx -1.01, +0.25, +1.01, +1.42$ at $j_a = \frac{1}{2}$), while mirror planes cutting through two sites of a tetrahedron violate quantum reflection positivity even on a single $S = \frac{1}{2}$ tetrahedron because the on-plane operators $S_i^x, S_i^y$ do not commute; moreover the complex bond phases $\gamma_{ij} \in \{1, \omega, \omega^2\}$ prevent a real-positive stoquastic path-integral representation. Second, a planar domain wall interpolating between two distinct $\psi_2$ wells ($\phi = 0$ and $\phi = \frac{\pi}{3}$) over thickness $W$ incurs a gradient energy of order $S^2 L^2 / W$ and a zero-point barrier cost of order $S L^2 W$, whose optimum at $W \sim S^{1/2}$ has total energy $O(S^{3/2} L^2) = o(L^3)$ as $L \to \infty$ at fixed $S$. Thus any proof of global long-range order at fixed large $S$ as $L \to \infty$ requires a Peierls-contour or quantum Pirogov--Sinai argument capable of controlling sub-extensive surface tension across a continuous accidental degeneracy without reflection positivity.

**Role of the computer verifier (`verify.py`).** Every analytical step in Sections 2--5 and 7 is purely pen-and-paper. The computer verification script `verify.py` (using only Python's standard library and `python-flint`'s certified arbitrary-precision ball arithmetic `flint.arb`, with no floating-point literals, no complex literals, and no `assert` statements) certifies four finite computational premises used in Lemma 1 and Section 6 (Part A):
- **Step A1:** exact $\mathbb{Q}(\sqrt{3})$ verification of the local frames (4), the operator equivalence between (5) and (6), and the exact orthogonal eigenbasis of $Q(j_a)$ (Lemma 1);
- **Step A2:** exact multivariate Laurent-polynomial identities over $\mathbb{Z}$ for $\det(s I_4 - 3 Y)$, the rank-2 Gram matrix factorizations (92) at the three vertices and across $\{w_0 + w_1 + w_2 = 3\}$, and the $(u, v)$ symmetric-function identities (Lemma 6);
- **Step A3:** exact 192-bit `flint.arb` 2D Chebyshev reconstruction of the degree-38 moment polynomials $S_{38}, \mu_{38}, \mu_{37}$ via exact $K = 10$ 3D Chebyshev quadrature (cross-checked at an off-grid rational point against $K = 12$);
- **Step A4:** certified interval-arithmetic subdivision on all of $\alpha \in [1, 2]$, $\phi \in [0, \frac{\pi}{6}]$ (Corner 1D boundary, Zones A, B, C, and auxiliary rational bounds, 339 interval leaves) proving Theorem 2.

Part B of `verify.py` performs supplementary consistency checks (exact $16 \times 16$ $S = \frac{1}{2}$ single-tetrahedron SOS bound, exact truncated Holstein--Primakoff algebra for $S \in \{\frac{1}{2}, 1, \frac{3}{2}, 2\}$, and certified enclosures of $\Delta E(0; j_a)$ and $\Delta E(\frac{\pi}{6}; j_a)$ at $j_a \in \{\frac{1}{2}, 1\}$) that are not logical premises of the proof.

---

## 2. Single-tetrahedron decomposition, box averaging, and discrete Poincaré inequality

### 2.1. Exact tetrahedral positive-semidefinite decomposition

For each $\mathbf{R} \in F_L$, define the up-tetrahedron and down-tetrahedron
$$
t_{\mathrm{up}}(\mathbf{R}) := \bigl\{(\mathbf{R}, n) : n \in \{0, 1, 2, 3\}\bigr\}, \qquad
t_{\mathrm{dn}}(\mathbf{R}) := \bigl\{(\mathbf{R} + \mathbf{a}_n, n) : n \in \{0, 1, 2, 3\}\bigr\},
\tag{24}
$$
and let $\mathcal{T}_L = \{t_{\mathrm{up}}(\mathbf{R}) : \mathbf{R} \in F_L\} \sqcup \{t_{\mathrm{dn}}(\mathbf{R}) : \mathbf{R} \in F_L\}$ ($|\mathcal{T}_L| = 8 L^3$). On any $t_{\mathrm{dn}}(\mathbf{R})$, the site positions $\mathbf{R} + \mathbf{a}_n + \mathbf{b}_n = \mathbf{R} + (\tfrac{3}{8}, \tfrac{3}{8}, \tfrac{3}{8}) - \tfrac{\sqrt{3}}{8}\hat{\mathbf{z}}_n$ satisfy $\mathbf{r}_{t_{\mathrm{dn}}, n} - \mathbf{r}_{t_{\mathrm{dn}}, m} = -(\mathbf{b}_n - \mathbf{b}_m)$, so every bond unit vector $\hat{\mathbf{r}}_{ij}$ on a down-tetrahedron is the exact negative of the corresponding bond unit vector on an up-tetrahedron. Every nearest-neighbour bond $\langle i, j \rangle$ of $\mathcal{P}_L$ lies in a unique tetrahedron $t \in \mathcal{T}_L$, and every site $(\mathbf{R}, n) \in \mathcal{P}_L$ belongs to exactly two tetrahedra, namely $t_{\mathrm{up}}(\mathbf{R})$ and $t_{\mathrm{dn}}(\mathbf{R} - \mathbf{a}_n)$.

For any tetrahedron $t \in \mathcal{T}_L$, write $t = \{i_{t,0}, i_{t,1}, i_{t,2}, i_{t,3}\}$ ordered by sublattice $n \in \{0, 1, 2, 3\}$, and define the eight-component column vector of self-adjoint spin operators
$$
v_t := \bigl(S_{i_{t,0}}^x, S_{i_{t,0}}^y, S_{i_{t,1}}^x, S_{i_{t,1}}^y, S_{i_{t,2}}^x, S_{i_{t,2}}^y, S_{i_{t,3}}^x, S_{i_{t,3}}^y\bigr)^T.
\tag{25}
$$
Because $(\mathbf{S}_i^\perp \cdot \hat{\mathbf{r}}_{ij})(\mathbf{S}_j^\perp \cdot \hat{\mathbf{r}}_{ij})$ is even in $\hat{\mathbf{r}}_{ij}$, the Hamiltonian splits as $H_L^{(S)}(j_a) = \sum_{t \in \mathcal{T}_L} H_t(j_a)$ with $H_t(j_a) = \frac{1}{2} v_t^T Q(j_a) v_t$ for a single $8 \times 8$ real symmetric matrix $Q(j_a) = Q_0 + j_a Q_1$ whose $2 \times 2$ diagonal blocks vanish and whose off-diagonal $(n, m)$ block ($n \ne m$) has entries
$$
(Q_0)_{2n+a, 2m+c} = \hat{\mathbf{e}}_{n, a} \cdot \hat{\mathbf{e}}_{m, c}, \qquad
(Q_1)_{2n+a, 2m+c} = (\hat{\mathbf{e}}_{n, a} \cdot \hat{\mathbf{r}}_{nm})(\hat{\mathbf{e}}_{m, c} \cdot \hat{\mathbf{r}}_{nm}),
\tag{26}
$$
where $\hat{\mathbf{e}}_{n, 0} = \hat{\mathbf{x}}_n$, $\hat{\mathbf{e}}_{n, 1} = \hat{\mathbf{y}}_n$, and $\hat{\mathbf{r}}_{nm} = (\mathbf{b}_n - \mathbf{b}_m)/\|\mathbf{b}_n - \mathbf{b}_m\|$.

**Lemma 1 (Exact tetrahedral spectrum and translate-averaged box inequality).**
1. *The operators (5) and (6) are identical for all $j_a \in \mathbb{R}$.*
2. *For every $j_a \in \mathbb{R}$, the $8 \times 8$ real symmetric matrix $Q(j_a)$ has exact eigenvalues:*
   - *$e_{\mathrm{cl}}(j_a) = -\frac{2 + j_a}{2}$ with multiplicity $2$, spanned by $u_x = (1, 0, 1, 0, 1, 0, 1, 0)^T$ and $u_y = (0, 1, 0, 1, 0, 1, 0, 1)^T$;*
   - *$\frac{j_a - 2}{2}$ with multiplicity $3$;*
   - *$\frac{10 - j_a}{6}$ with multiplicity $3$.*
3. *For every $j_a > 0$, setting $M(j_a) := Q(j_a) - e_{\mathrm{cl}}(j_a) I_8 \ge 0$, the eigenvalues of $M(j_a)$ are $0$ (multiplicity $2$), $j_a$ (multiplicity $3$), and $\frac{8 + j_a}{3}$ (multiplicity $3$). Its spectral gap above zero is $\lambda_{\mathrm{gap}}(j_a) := \min(j_a, \frac{8+j_a}{3}) > 0$ (equal to $j_a$ for $j_a \in (0, 4]$), and $\|M(j_a)\|_{\mathrm{op}} = \max(j_a, \frac{8+j_a}{3})$. Moreover, $H_L^{(S)}(j_a)$ admits the exact operator identity*
$$
H_L^{(S)}(j_a) = N_S e_{\mathrm{cl}}(j_a) S(S + 1) I + H_L^{\mathrm{pos}}(j_a),
\tag{27}
$$
*where*
$$
H_L^{\mathrm{pos}}(j_a) := |e_{\mathrm{cl}}(j_a)| \sum_{i \in \mathcal{P}_L} (S_i^z)^2 + \sum_{t \in \mathcal{T}_L} \frac{1}{2} v_t^T M(j_a) v_t \;\ge\; 0.
\tag{28}
$$
4. *For every integer $\ell \ge 1$ and every $L \ge \ell + 1$, define the open-box positive Hamiltonian on $B_\ell(\mathbf{R}_0)$ by*
$$
H_{B_\ell(\mathbf{R}_0)}^{\mathrm{pos}}(j_a) := |e_{\mathrm{cl}}(j_a)| \sum_{i \in B_\ell(\mathbf{R}_0)} (S_i^z)^2 + \sum_{\substack{t \in \mathcal{T}_L \\ t \subset B_\ell(\mathbf{R}_0)}} \frac{1}{2} v_t^T M(j_a) v_t \;\ge\; 0.
\tag{29}
$$
*Then the following exact operator inequality holds on $\mathcal{H}_L$:*
$$
\frac{1}{4 \ell^3} \sum_{\mathbf{R}_0 \in F_L} H_{B_\ell(\mathbf{R}_0)}^{\mathrm{pos}}(j_a) \;\le\; H_L^{\mathrm{pos}}(j_a).
\tag{30}
$$

*Proof.* Parts 1 and 2 follow by direct computation in the field $\mathbb{Q}(\sqrt{3})$: multiplying $\hat{\mathbf{x}}_n$ by $\sqrt{6}$, $\hat{\mathbf{y}}_n$ by $\sqrt{2}$, and $\hat{\mathbf{r}}_{nm}$ by $\sqrt{2}$ yields integer vectors whose inner products match the Savary blocks $-2 J_\pm I_2 + 2 J_{\pm\pm} \begin{pmatrix} \operatorname{Re}\gamma_{nm} & -\operatorname{Im}\gamma_{nm} \\ -\operatorname{Im}\gamma_{nm} & -\operatorname{Re}\gamma_{nm} \end{pmatrix}$ identically, and an explicit orthogonal eigenbasis in $\mathbb{Q}(\sqrt{3})^8$ diagonalizes $Q_0$ and $Q_1$ simultaneously with the stated eigenvalues. Both identities are certified in exact rational $\mathbb{Q}(\sqrt{3})$ arithmetic by `verify.py` (Step A1).

For Part 3, for any real symmetric positive-semidefinite matrix $N = R^T R \ge 0$ ($R \in \mathbb{R}^{k \times 8}$), the operator quadratic form $v_t^T N v_t = \sum_{\alpha=1}^k \bigl(\sum_{r=1}^8 R_{\alpha r} (v_t)_r\bigr)^2 \ge 0$ is positive semidefinite even though $S_i^x$ and $S_i^y$ do not commute on the same site, because each $\sum_r R_{\alpha r}(v_t)_r$ is self-adjoint. Applying this to $M(j_a) \ge 0$ shows $\frac{1}{2} v_t^T M(j_a) v_t \ge 0$. Furthermore, because $(S_i^x)^2 + (S_i^y)^2 = S(S+1) I - (S_i^z)^2$ and every site $i \in \mathcal{P}_L$ lies in exactly two tetrahedra,
$$
\sum_{t \in \mathcal{T}_L} \frac{1}{2} v_t^T \bigl(-e_{\mathrm{cl}} I_8\bigr) v_t = |e_{\mathrm{cl}}| \sum_{i \in \mathcal{P}_L} \bigl((S_i^x)^2 + (S_i^y)^2\bigr) = N_S |e_{\mathrm{cl}}| S(S+1) I - |e_{\mathrm{cl}}| \sum_{i \in \mathcal{P}_L} (S_i^z)^2,
\tag{31}
$$
which rearranges to (27)--(28).

For Part 4, fix $\ell \ge 1$ and $L \ge \ell + 1$. Each site $i \in \mathcal{P}_L$ lies in exactly $|F \cap [0, \ell)^3| = 4 \ell^3$ translated boxes $B_\ell(\mathbf{R}_0)$ ($\mathbf{R}_0 \in F_L$). Each up-tetrahedron $t_{\mathrm{up}}(\mathbf{R})$ lies inside $B_\ell(\mathbf{R}_0)$ iff $\mathbf{R} - \mathbf{R}_0 \in F \cap [0, \ell)^3$ (exactly $4\ell^3$ translates), while each down-tetrahedron $t_{\mathrm{dn}}(\mathbf{R})$ lies inside $B_\ell(\mathbf{R}_0)$ iff $\mathbf{R} - \mathbf{R}_0 \in F \cap [0, \ell - \frac{1}{2})^3$ (strictly fewer than $4\ell^3$ translates). Since every tetrahedral term $\frac{1}{2} v_t^T M(j_a) v_t$ is positive semidefinite, summing (29) over $\mathbf{R}_0 \in F_L$ and dividing by $4\ell^3$ gives (30). $\square$

### 2.2. Discrete Poincaré inequality and commuting-sublattice order parameter

Fix an integer $\ell \ge 3$, and set $B_\ell := B_\ell(\mathbf{0}) \subset \mathcal{P}_L$ ($L \ge \ell + 1$). Define the interior sub-box
$$
B_{\mathrm{int}} := \bigl\{(\mathbf{R}, n) \in B_\ell : \mathbf{R} \in F \cap [1, \ell - 1)^3,\; n \in \{0, 1, 2, 3\}\bigr\},
\tag{32}
$$
which has $|B_{\mathrm{int}}| = 16(\ell - 2)^3 \ge 16$ sites. Partition $B_{\mathrm{int}} = B_1 \sqcup B_2$ into two disjoint sublattice halves of equal size $|B_1| = |B_2| = \frac{1}{2}|B_{\mathrm{int}}|$, where $B_1$ carries sublattices $n \in \{0, 1\}$ and $B_2$ carries sublattices $n \in \{2, 3\}$. Define the normalized interior magnetizations and commuting order-parameter pair
$$
\bar{m}_{\mathrm{int}}^a := \frac{1}{|B_{\mathrm{int}}| S} \sum_{i \in B_{\mathrm{int}}} S_i^a \quad (a \in \{x, y\}), \qquad
U := \frac{1}{|B_1| S} \sum_{i \in B_1} S_i^x, \qquad
V := \frac{1}{|B_2| S} \sum_{i \in B_2} S_i^y.
\tag{33}
$$
Because $B_1 \cap B_2 = \emptyset$, the self-adjoint operators $U$ and $V$ commute strictly: $[U, V] = 0$, and $\|U\|_{\mathrm{op}} \le 1$, $\|V\|_{\mathrm{op}} \le 1$.

**Lemma 2 (Discrete Poincaré inequality, sublattice closeness, and radial lower bound).**
*Let $j_a > 0$, $\ell \ge 3$, and $L \ge \ell + 1$. There exist universal numerical constants $C_P, C_0 > 0$ (independent of $j_a, S, \ell, L$) such that on $B_\ell$:*
1. *(Discrete Poincaré inequality)*
$$
\sum_{i \in B_{\mathrm{int}}} \Bigl((S_i^x - S \bar{m}_{\mathrm{int}}^x)^2 + (S_i^y - S \bar{m}_{\mathrm{int}}^y)^2\Bigr) \;\le\; \frac{C_P \ell^2}{\lambda_{\mathrm{gap}}(j_a)} \sum_{t \subset B_\ell} \frac{1}{2} v_t^T M(j_a) v_t.
\tag{34}
$$
2. *(Commuting-sublattice closeness)*
$$
(U - \bar{m}_{\mathrm{int}}^x)^2 + (V - \bar{m}_{\mathrm{int}}^y)^2 \;\le\; \frac{C_0}{\lambda_{\mathrm{gap}}(j_a) |B_{\mathrm{int}}| S^2} H_{B_\ell}^{\mathrm{pos}}(j_a).
\tag{35}
$$
3. *(Radial lower bound)* *For every $\varepsilon_0 > 0$,*
$$
I - (U^2 + V^2) \;\le\; \varepsilon_0 I + \frac{C_4(j_a)(\ell^2 + \varepsilon_0^{-1})}{|B_{\mathrm{int}}| S^2} H_{B_\ell}^{\mathrm{pos}}(j_a),
\tag{36}
$$
*where $C_4(j_a) := \frac{C_P + 2 C_0}{\lambda_{\mathrm{gap}}(j_a)} + \frac{1}{|e_{\mathrm{cl}}(j_a)|}$.*

*Proof.* On any single tetrahedron $t \subset B_\ell$, let $P_{(\ker M)^\perp} = I_8 - \frac{1}{4}(u_x u_x^T + u_y u_y^T)$ be the orthogonal projection onto $(\ker M(j_a))^\perp$. Since $M(j_a) - \lambda_{\mathrm{gap}}(j_a) P_{(\ker M)^\perp} \ge 0$ as a real symmetric matrix, the same real-factorization remark as in Lemma 1 yields the exact operator inequality
$$
\frac{1}{2} v_t^T M(j_a) v_t \;\ge\; \frac{\lambda_{\mathrm{gap}}(j_a)}{2} \sum_{n=0}^3 \Bigl((S_{i_{t,n}}^x - \bar{S}_t^x)^2 + (S_{i_{t,n}}^y - \bar{S}_t^y)^2\Bigr) = \frac{\lambda_{\mathrm{gap}}(j_a)}{8} \sum_{\{i, j\} \subset t} \Bigl((S_i^x - S_j^x)^2 + (S_i^y - S_j^y)^2\Bigr),
\tag{37}
$$
where $\bar{S}_t^a = \frac{1}{4}\sum_{n=0}^3 S_{i_{t,n}}^a$ and the last equality uses only that $S_i^a$ and $S_j^a$ commute for distinct sites $i \ne j$.

For Part 1, note that for fixed $a \in \{x, y\}$, all operators $\{S_i^a\}_{i \in B_\ell}$ commute mutually, so $\sum_{i \in B_{\mathrm{int}}} (S_i^a - S \bar{m}_{\mathrm{int}}^a)^2 = \frac{1}{2|B_{\mathrm{int}}|}\sum_{i, j \in B_{\mathrm{int}}} (S_i^a - S_j^a)^2$. Let $F_{\mathrm{int}} = F \cap [1, \ell - 1)^3$, write $\mathbf{R} = \frac{1}{2}(u_1, u_2, u_3)$ with $u_\nu \in I := \{2, \dots, 2\ell - 3\}$ ($|I| = M_0 := 2(\ell - 2) \ge 2$) and $u_1 + u_2 + u_3$ even, so $|F_{\mathrm{int}}| = M_0^3 / 2$. Any nearest-neighbour FCC step in $F_{\mathrm{int}}$ (changing two coordinates of $\mathbf{u}$ by $\pm 1$ and holding the third fixed) connects two sites inside a down-tetrahedron $t_{\mathrm{dn}}(\mathbf{R}_*)$ with $\mathbf{R}_* \in [\frac{1}{2}, \ell - 1)^3 \subset [0, \ell - \frac{1}{2})^3$, hence $t_{\mathrm{dn}}(\mathbf{R}_*) \subset B_\ell$; within each cell $\mathbf{R}$, all four sublattices are linked directly inside $t_{\mathrm{up}}(\mathbf{R}) \subset B_\ell$. For every ordered pair $(\mathbf{u}, \mathbf{u}') \in F_{\mathrm{int}}^2$, route a canonical path in $F_{\mathrm{int}}$ in three axis phases: (i) step $u_1$ monotonically to $u_1'$ while toggling $u_2$ by $\pm 1$ within $I$; (ii) step the resulting $u_2$ monotonically to $u_2'$ while toggling $u_3$ by $\pm 1$ within $I$; (iii) step the resulting $u_3$ to $u_3'$ in even increments of $\pm 2$ using pairs of FCC steps $(0, \pm 1, \pm 1)$ and $(0, \mp 1, \pm 1)$ inside $I$. Each path has at most $3 M_0$ FCC steps (at most $6 M_0 + 2 \le 14 \ell$ pyrochlore nearest-neighbour bonds), and every pyrochlore bond in $B_\ell$ is traversed by at most $C_1' M_0^4$ ordered pairs $(i, j) \in B_{\mathrm{int}}^2$ (since fixing an edge fixes one coordinate and restricts another to at most $3$ values, leaving four free coordinates in $I$ and $16$ sublattice choices). Applying Cauchy--Schwarz along each path, dividing by $2 |B_{\mathrm{int}}| = 4 M_0^3$, and summing (37) over $t \subset B_\ell$ yields (34) with a universal constant $C_P$ (explicitly $C_P \le 10^4$).

For Part 2, observe that $U - \bar{m}_{\mathrm{int}}^x = \frac{1}{|B_{\mathrm{int}}| S} \sum_{\mathbf{R} \in F_{\mathrm{int}}} \bigl(S_{\mathbf{R}, 0}^x + S_{\mathbf{R}, 1}^x - S_{\mathbf{R}, 2}^x - S_{\mathbf{R}, 3}^x\bigr)$. By operator Cauchy--Schwarz (for commuting summands) and $(a_0 + a_1 - a_2 - a_3)^2 \le 4 \sum_{n=0}^3 (a_n - \bar{a})^2$,
$$
(U - \bar{m}_{\mathrm{int}}^x)^2 \;\le\; \frac{1}{|B_{\mathrm{int}}| S^2} \sum_{\mathbf{R} \in F_{\mathrm{int}}} \sum_{n=0}^3 \bigl(S_{\mathbf{R}, n}^x - \bar{S}_{t_{\mathrm{up}}(\mathbf{R})}^x\bigr)^2,
\tag{38}
$$
and the analogous inequality holds for $(V - \bar{m}_{\mathrm{int}}^y)^2$ with $S^y$. Adding the two and applying (37) to the up-tetrahedra $t_{\mathrm{up}}(\mathbf{R}) \subset B_\ell$ yields (35) with $C_0 = 2$.

For Part 3, first average the exact Casimir identity $(S_i^x)^2 + (S_i^y)^2 + (S_i^z)^2 = S(S+1) I \ge S^2 I$ over $i \in B_{\mathrm{int}}$, using $\frac{1}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}} (S_i^a)^2 = S^2 (\bar{m}_{\mathrm{int}}^a)^2 + \frac{1}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}} (S_i^a - S \bar{m}_{\mathrm{int}}^a)^2$ ($a \in \{x, y\}$):
$$
I - \bigl((\bar{m}_{\mathrm{int}}^x)^2 + (\bar{m}_{\mathrm{int}}^y)^2\bigr) \;\le\; \frac{1}{|B_{\mathrm{int}}| S^2} \sum_{i \in B_{\mathrm{int}}} \Bigl((S_i^z)^2 + (S_i^x - S \bar{m}_{\mathrm{int}}^x)^2 + (S_i^y - S \bar{m}_{\mathrm{int}}^y)^2\Bigr).
\tag{39}
$$
Next, for any two self-adjoint operators $A, B$ and any $\varepsilon_0 > 0$, $(A - B)^2 \ge 0$ and $(\sqrt{\varepsilon_0} B - \varepsilon_0^{-1/2}(A - B))^2 \ge 0$ give $A^2 \le (1 + \varepsilon_0) B^2 + (1 + \varepsilon_0^{-1})(A - B)^2$. Applying this to $(A, B) = (\bar{m}_{\mathrm{int}}^x, U)$ and $(\bar{m}_{\mathrm{int}}^y, V)$, and using $U^2 + V^2 \le I + I = 2 I$ (in fact $U^2 + V^2$ can be bounded simply using $B^2 \le I$ on each component, giving $\varepsilon_0 (U^2 + V^2) \le 2\varepsilon_0 I$; replacing $\varepsilon_0$ by $\varepsilon_0/2$ absorbs the factor of $2$), we obtain
$$
(\bar{m}_{\mathrm{int}}^x)^2 + (\bar{m}_{\mathrm{int}}^y)^2 \;\le\; (U^2 + V^2) + \varepsilon_0 I + \bigl(1 + 2\varepsilon_0^{-1}\bigr)\bigl((U - \bar{m}_{\mathrm{int}}^x)^2 + (V - \bar{m}_{\mathrm{int}}^y)^2\bigr).
\tag{40}
$$
Combining (39), (40), (34), (35), and $|e_{\mathrm{cl}}| \sum_{i \in B_{\mathrm{int}}} (S_i^z)^2 \le H_{B_\ell}^{\mathrm{pos}}$ yields (36). $\square$

---

## 3. Exact HP-free linear spin-wave sum-of-squares lower bound on open boxes

To bound $H_{B_\ell}^{\mathrm{pos}}(j_a)$ from below without invoking any Holstein--Primakoff truncation, we use an exact non-commutative sum-of-squares identity driven solely by the exact $\mathrm{SU}(2)$ commutators $[S_i^z, S_i^x] = i S_i^y$ and $[S_i^z, S_i^y] = -i S_i^x$.

**Lemma 3 (HP-free spin-wave sum-of-squares lower bound on open boxes).**
*Fix $j_a > 0$, $\ell \ge 3$, and $L \ge \ell + 1$. For every angle $\phi \in \mathbb{R}$, define the rotated in-plane spin operators*
$$
S_i^\parallel(\phi) := \cos\phi\, S_i^x + \sin\phi\, S_i^y, \qquad
S_i^\perp(\phi) := -\sin\phi\, S_i^x + \cos\phi\, S_i^y.
\tag{41}
$$
*Then on the open box $B_\ell = B_\ell(\mathbf{0})$ with interior $B_{\mathrm{int}}$ given by (32), the exact operator inequality*
$$
H_{B_\ell}^{\mathrm{pos}}(j_a) \;\ge\; \sum_{i \in B_{\mathrm{int}}} \Bigl(g(\phi; j_a) S_i^\parallel(\phi) + g'(\phi; j_a) S_i^\perp(\phi)\Bigr) - 192 |e_{\mathrm{cl}}(j_a)| \ell^2 S I
\tag{42}
$$
*holds for every $\phi \in \mathbb{R}$ and every $S \in \tfrac{1}{2}\mathbb{N}$, where $g(\phi; j_a) = \Delta E(\phi; j_a) - e_{\mathrm{cl}}(j_a) = |e_{\mathrm{cl}}(j_a)| F(\alpha(j_a), \phi)$ and $g'(\phi; j_a) = \frac{\partial}{\partial \phi} g(\phi; j_a)$.*

*Proof.* **Step 1: Non-commutative operator SOS identity.** Let $\{Z_i\}_{i \in I}$ and $\{Y_a\}_{a \in A}$ be finite families of self-adjoint operators on a Hilbert space $\mathcal{H}$, and let $K = (K_{i; a})$ be a real $|I| \times |A|$ matrix with operator norm $\|K\|_{\mathrm{op}} \le 1$. Then $I_{|A|} - K^T K$ is real symmetric and positive semidefinite, so $I_{|A|} - K^T K = R^T R$ for some real matrix $R$. Expanding the sum of nonnegative operators
$$
\sum_{i \in I} \Bigl(Z_i - i \sum_{a \in A} K_{i; a} Y_a\Bigr)^\dagger \Bigl(Z_i - i \sum_{a \in A} K_{i; a} Y_a\Bigr) + \sum_{s} \Bigl(\sum_{a \in A} R_{s; a} Y_a\Bigr)^2 \;\ge\; 0
\tag{43}
$$
uses only that $K_{i; a}, R_{s; a} \in \mathbb{R}$ and $Z_i = Z_i^\dagger, Y_a = Y_a^\dagger$ (with no commutativity assumption among the $Y_a$); since $i(Y_a Z_i - Z_i Y_a) = -i [Z_i, Y_a]$, (43) yields the exact operator inequality
$$
\sum_{i \in I} Z_i^2 + \sum_{a \in A} Y_a^2 \;\ge\; \sum_{i \in I} \sum_{a \in A} K_{i; a} \bigl(i [Z_i, Y_a]\bigr).
\tag{44}
$$

**Step 2: Bloch polar factor and contraction kernel.** By Lemma 1, $M(j_a) \ge 0$ has rank $6$, so there exists a real matrix $W = [W_0 \mid W_1 \mid W_2 \mid W_3] \in \mathbb{R}^{6 \times 8}$ ($W_n \in \mathbb{R}^{6 \times 2}$) such that $W^T W = M(j_a)$. Setting $Z_i := \sqrt{|e_{\mathrm{cl}}|} S_i^z$ ($i \in B_\ell$) and $Y_{t, \alpha} := \frac{1}{\sqrt{2}} (W v_t)_\alpha$ ($t \subset B_\ell$, $\alpha \in \{1, \dots, 6\}$), we have $H_{B_\ell}^{\mathrm{pos}}(j_a) = \sum_{i \in B_\ell} Z_i^2 + \sum_{t \subset B_\ell, \alpha} Y_{t, \alpha}^2$.

Index the infinite FCC lattice $F$ by primitive coordinates $\mathbf{m} = (m_1, m_2, m_3) \in \mathbb{Z}^3$ via $\mathbf{R}(\mathbf{m}) = \sum_{\nu=1}^3 m_\nu \mathbf{a}_\nu$, and let $\mathbf{e}_0 = \mathbf{0}$ and $\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$ be the standard basis of $\mathbb{Z}^3$. On the infinite lattice, $t_{\mathrm{up}}(\mathbf{m})$ contains $(\mathbf{m}, n)$ and $t_{\mathrm{dn}}(\mathbf{m})$ contains $(\mathbf{m} + \mathbf{e}_n, n)$ for $n \in \{0, 1, 2, 3\}$. Thus the linear map sending spin vectors $(v(\mathbf{m}))_{\mathbf{m} \in \mathbb{Z}^3}$ to tetrahedral mode vectors $(Y_{\mathrm{up}}(\mathbf{m}), Y_{\mathrm{dn}}(\mathbf{m}))_{\mathbf{m} \in \mathbb{Z}^3}$ has Bloch symbol $\mathcal{W}(\mathbf{q}) \in \mathbb{C}^{12 \times 8}$ on $\mathbb{T}^3 = [-\pi, \pi]^3$ given by
$$
\mathcal{W}(\mathbf{q}) := \frac{1}{\sqrt{2}} \begin{pmatrix} W \\ W D(\mathbf{q}) \end{pmatrix}, \qquad D(\mathbf{q}) := \operatorname{diag}\bigl(I_2, e^{i q_1} I_2, e^{i q_2} I_2, e^{i q_3} I_2\bigr),
\tag{45}
$$
with $q_0 := 0$. Setting $A(\mathbf{q}) := \mathcal{W}(\mathbf{q})^\dagger \mathcal{W}(\mathbf{q}) = \frac{1}{2}\bigl(M(j_a) + D(\mathbf{q})^\dagger M(j_a) D(\mathbf{q})\bigr)$, its diagonal $2 \times 2$ blocks are $|e_{\mathrm{cl}}| I_2$ and its off-diagonal $(n, m)$ $2 \times 2$ blocks are $Q_{nm}(j_a) e^{i(q_m - q_n)/2} \cos\bigl(\frac{q_m - q_n}{2}\bigr)$.

Define the $8 \times 4$ real isometries $P_\parallel(\phi) := I_4 \otimes \begin{pmatrix} \cos\phi \\ \sin\phi \end{pmatrix}$ and $P_\perp(\phi) := I_4 \otimes \begin{pmatrix} -\sin\phi \\ \cos\phi \end{pmatrix}$, and form the $4 \times 4$ Hermitian positive-semidefinite matrix $B_\perp(\mathbf{q}; \phi) := P_\perp(\phi)^T A(\mathbf{q}) P_\perp(\phi)$ and the cross matrix $C_{\perp\parallel}(\mathbf{q}; \phi) := P_\perp(\phi)^T A(\mathbf{q}) P_\parallel(\phi)$. Using the Savary block form from Lemma 1, for $n \ne m$ with $\gamma_{nm} = e^{i \theta_{nm}}$ ($\theta_{nm} \in \{0, \frac{2\pi}{3}, \frac{4\pi}{3}\}$),
$$
\begin{pmatrix} -\sin\phi & \cos\phi \end{pmatrix} Q_{nm}(j_a) \begin{pmatrix} -\sin\phi \\ \cos\phi \end{pmatrix} = -2 J_\pm - 2 J_{\pm\pm} \cos(2\phi + \theta_{nm}) = -\frac{|e_{\mathrm{cl}}(j_a)|}{3} w_{nm}(\alpha(j_a), \phi).
\tag{46}
$$
Under the 2-to-1 covering map $\mathbf{p} \mapsto \mathbf{q} = (p_2 + p_3, p_3 + p_1, p_1 + p_2)$ on $(\mathbb{R}/2\pi\mathbb{Z})^3$, we have $\cos\bigl(\frac{q_m - q_n}{2}\bigr) = \cos(u_{nm}(\mathbf{p}))$ for all $n \ne m$, so with the diagonal unitary $U(\mathbf{q}) := \operatorname{diag}(1, e^{i q_1/2}, e^{i q_2/2}, e^{i q_3/2})$,
$$
B_\perp(\mathbf{q}; \phi) = |e_{\mathrm{cl}}(j_a)| \, U(\mathbf{q})^\dagger \widetilde{B}(\mathbf{p}; \alpha(j_a), \phi) U(\mathbf{q}).
\tag{47}
$$
In particular, $\widetilde{B}(\mathbf{p}; \alpha(j_a), \phi) \ge 0$ for all $j_a > 0$, $\phi \in \mathbb{R}$, and $\mathbf{p} \in \mathbb{R}^3$. Because $\det \widetilde{B}(\mathbf{p}; \alpha, \phi)$ is a real trigonometric polynomial in $\mathbf{p}$ that equals $1$ at $\mathbf{p} = (\frac{\pi}{2}, \frac{\pi}{2}, \frac{\pi}{2})$ (where all $\cos u_{nm} = 0$ and $\widetilde{B} = I_4$), its zero set $\{\det B_\perp(\mathbf{q}; \phi) = 0\} \subset \mathbb{T}^3$ has Lebesgue measure zero.

For almost every $\mathbf{q} \in \mathbb{T}^3$, $B_\perp(\mathbf{q}; \phi) > 0$, and we define the $4 \times 12$ Bloch polar factor
$$
\mathcal{K}_\phi(\mathbf{q}) := B_\perp(\mathbf{q}; \phi)^{-1/2} P_\perp(\phi)^T \mathcal{W}(\mathbf{q})^\dagger.
\tag{48}
$$
At every $\mathbf{q}$ with $B_\perp(\mathbf{q}; \phi) > 0$,
$$
\mathcal{K}_\phi(\mathbf{q}) \mathcal{K}_\phi(\mathbf{q})^\dagger = B_\perp(\mathbf{q}; \phi)^{-1/2} \bigl(P_\perp(\phi)^T \mathcal{W}(\mathbf{q})^\dagger \mathcal{W}(\mathbf{q}) P_\perp(\phi)\bigr) B_\perp(\mathbf{q}; \phi)^{-1/2} = I_4,
\tag{49}
$$
so $\|\mathcal{K}_\phi(\mathbf{q})\|_{\mathrm{op}} = 1$ almost everywhere. Hence $\mathcal{K}_\phi \in L^\infty(\mathbb{T}^3; \mathbb{C}^{4 \times 12})$ defines a bounded translation-invariant contraction $T_\phi : \ell^2(\mathbb{Z}^3; \mathbb{C}^{12}) \to \ell^2(\mathbb{Z}^3; \mathbb{C}^4)$ of operator norm $\|T_\phi\|_{\mathrm{op}} = 1$, with real-space kernel $\widehat{\mathcal{K}}_\phi(\mathbf{m}) = \int_{\mathbb{T}^3} e^{i \mathbf{q} \cdot \mathbf{m}} \mathcal{K}_\phi(\mathbf{q}) \frac{d^3 q}{(2\pi)^3}$. Because $W$ and $P_\perp(\phi)$ are real and $D(-\mathbf{q}) = \overline{D(\mathbf{q})}$, we have $\mathcal{W}(-\mathbf{q}) = \overline{\mathcal{W}(\mathbf{q})}$, $B_\perp(-\mathbf{q}; \phi)^{-1/2} = \overline{B_\perp(\mathbf{q}; \phi)^{-1/2}}$, and $\mathcal{K}_\phi(-\mathbf{q}) = \overline{\mathcal{K}_\phi(\mathbf{q})}$ a.e.; consequently every matrix $\widehat{\mathcal{K}}_\phi(\mathbf{m}) \in \mathbb{R}^{4 \times 12}$ is strictly real.

**Step 3: Compression to $B_\ell$ and exact evaluation of interior and boundary commutators.** Let $K_{B_\ell}$ be the finite real submatrix of $T_\phi$ obtained by restricting rows to sites $i = (\mathbf{m}, n) \in B_\ell$ and columns to tetrahedral modes $(t, \alpha)$ with $t \subset B_\ell$. Since compressing a contraction to coordinate subspaces does not increase operator norm, $\|K_{B_\ell}\|_{\mathrm{op}} \le \|T_\phi\|_{\mathrm{op}} = 1$, and (44) yields
$$
H_{B_\ell}^{\mathrm{pos}}(j_a) \;\ge\; \sum_{i \in B_\ell} \sum_{t \subset B_\ell} \sum_{\alpha=1}^{6} (K_{B_\ell})_{i; (t, \alpha)} \bigl(i [Z_i, Y_{t, \alpha}]\bigr).
\tag{50}
$$
For any site $i = (\mathbf{m}, n) \in B_\ell$, $Z_i = \sqrt{|e_{\mathrm{cl}}|} S_i^z$ commutes with every $Y_{t, \alpha}$ except for the two tetrahedra containing $i$, namely $t_{\mathrm{up}}(\mathbf{m})$ and $t_{\mathrm{dn}}(\mathbf{m} - \mathbf{e}_n)$. Using $i [S_i^z, S_i^\perp(\phi)] = S_i^\parallel(\phi)$ and $i [S_i^z, S_i^\parallel(\phi)] = -S_i^\perp(\phi)$, we expand $W_n (S_i^x, S_i^y)^T = W_n P_\parallel(\phi)_n S_i^\parallel(\phi) + W_n P_\perp(\phi)_n S_i^\perp(\phi)$.

If $i = (\mathbf{m}, n) \in B_{\mathrm{int}}$, then $\mathbf{R}(\mathbf{m}) \in F \cap [1, \ell - 1)^3$, so both $t_{\mathrm{up}}(\mathbf{m})$ and $t_{\mathrm{dn}}(\mathbf{m} - \mathbf{e}_n)$ lie completely inside $B_\ell$. The sum over $t \subset B_\ell$ in (50) therefore has no omitted terms at $i$ and equals
$$
\sqrt{|e_{\mathrm{cl}}|} \Bigl[\Bigl(\bigl(\widehat{\mathcal{K}}_{\phi, \mathrm{up}}(\mathbf{0})\bigr)_{n, \cdot} \tfrac{W_n}{\sqrt{2}} + \bigl(\widehat{\mathcal{K}}_{\phi, \mathrm{dn}}(\mathbf{e}_n)\bigr)_{n, \cdot} \tfrac{W_n}{\sqrt{2}}\Bigr) \bigl(P_\perp(\phi)_n S_i^\parallel(\phi) - P_\parallel(\phi)_n S_i^\perp(\phi)\bigr)\Bigr] = c_n^\parallel(\phi) S_i^\parallel(\phi) + c_n^\perp(\phi) S_i^\perp(\phi),
\tag{51}
$$
where $c_n^\parallel(\phi)$ and $-c_n^\perp(\phi)$ are the $(n, n)$ diagonal entries of the real $4 \times 4$ matrices
$$
\sqrt{|e_{\mathrm{cl}}|} \int_{\mathbb{T}^3} \mathcal{K}_\phi(\mathbf{q}) \mathcal{W}(\mathbf{q}) P_\perp(\phi) \frac{d^3 q}{(2\pi)^3} = \sqrt{|e_{\mathrm{cl}}|} \int_{\mathbb{T}^3} B_\perp(\mathbf{q}; \phi)^{1/2} \frac{d^3 q}{(2\pi)^3}
\tag{52}
$$
and $\sqrt{|e_{\mathrm{cl}}|} \int_{\mathbb{T}^3} \mathcal{K}_\phi(\mathbf{q}) \mathcal{W}(\mathbf{q}) P_\parallel(\phi) \frac{d^3 q}{(2\pi)^3} = \sqrt{|e_{\mathrm{cl}}|} \int_{\mathbb{T}^3} B_\perp(\mathbf{q}; \phi)^{-1/2} C_{\perp\parallel}(\mathbf{q}; \phi) \frac{d^3 q}{(2\pi)^3}$, respectively. Note that the integrand in the second matrix lies in $L^\infty(\mathbb{T}^3)$ because $\|\mathcal{K}_\phi(\mathbf{q})\|_{\mathrm{op}} = 1$ a.e. and $\|\mathcal{W}(\mathbf{q}) P_\parallel(\phi)\|_{\mathrm{op}} \le \sqrt{\|M(j_a)\|_{\mathrm{op}}}$.

By (47), conjugating by the diagonal unitary $U(\mathbf{q})$ leaves every diagonal entry $(n, n)$ invariant, expressing both integrands directly in terms of $\mathbf{p}$. The Klein four-group $V_4 = \{\mathrm{id}, (01)(23), (02)(13), (03)(12)\}$ leaves $\gamma_{nm}$ invariant and acts transitively on $\{0, 1, 2, 3\}$ while corresponding to the volume-preserving coordinate sign flips $(p_1, p_2, p_3) \mapsto (-p_1, p_2, p_3)$, $(p_1, -p_2, p_3)$, $(p_1, p_2, -p_3)$ on $[-\pi, \pi]^3$. Hence $c_n^\parallel(\phi)$ and $c_n^\perp(\phi)$ are independent of $n \in \{0, 1, 2, 3\}$ and equal one quarter of the respective traces:
$$
c_n^\parallel(\phi) = \frac{|e_{\mathrm{cl}}|}{4} \int_{[0, \pi]^3} \operatorname{Tr}\!\bigl(\widetilde{B}(\mathbf{p}; \alpha, \phi)^{1/2}\bigr)\frac{d^3 p}{\pi^3} = g(\phi; j_a).
\tag{53}
$$
Moreover, since $\operatorname{Tr}(B_\perp(\mathbf{q}; \phi)^{1/2}) = \|\mathcal{W}(\mathbf{q}) P_\perp(\phi)\|_{S_1}$ (Schatten $1$-norm), the reverse triangle inequality gives
$$
\Bigl|\operatorname{Tr}\bigl(B_\perp(\mathbf{q}; \phi + h)^{1/2}\bigr) - \operatorname{Tr}\bigl(B_\perp(\mathbf{q}; \phi)^{1/2}\bigr)\Bigr| \;\le\; \bigl\|\mathcal{W}(\mathbf{q})\bigl(P_\perp(\phi + h) - P_\perp(\phi)\bigr)\bigr\|_{S_1} \;\le\; 4 \sqrt{\|M(j_a)\|_{\mathrm{op}}}\, |h|
\tag{54}
$$
for all $\mathbf{q} \in \mathbb{T}^3$ and $h \in \mathbb{R}$. On the full-measure set $\{B_\perp(\mathbf{q}; \phi) > 0\}$, differentiating $B_\perp(\mathbf{q}; \phi)$ via $\frac{d}{d\phi} P_\perp(\phi) = -P_\parallel(\phi)$ gives $\frac{d}{d\phi} B_\perp = -(C_{\perp\parallel} + C_{\perp\parallel}^\dagger)$, so $\frac{d}{d\phi}\operatorname{Tr}(B_\perp^{1/2}) = -\operatorname{Re}\operatorname{Tr}(B_\perp^{-1/2} C_{\perp\parallel})$. By (54) and dominated convergence,
$$
c_n^\perp(\phi) = -\frac{\sqrt{|e_{\mathrm{cl}}|}}{4} \int_{\mathbb{T}^3} \operatorname{Re}\operatorname{Tr}\bigl(B_\perp(\mathbf{q}; \phi)^{-1/2} C_{\perp\parallel}(\mathbf{q}; \phi)\bigr)\frac{d^3 q}{(2\pi)^3} = g'(\phi; j_a).
\tag{55}
$$

Finally, for each boundary site $i = (\mathbf{m}, n) \in B_\ell \setminus B_{\mathrm{int}}$, at most two tetrahedra $t \subset B_\ell$ contain $i$. For each such tetrahedron $t$, the vector $k_\alpha := (K_{B_\ell})_{i; (t, \alpha)}$ ($\alpha = 1, \dots, 6$) satisfies $\sum_{\alpha=1}^6 k_\alpha^2 \le \|K_{B_\ell}\|_{\mathrm{op}}^2 \le 1$, and $\sum_{\alpha=1}^6 (W_{\alpha, 2n}^2 + W_{\alpha, 2n+1}^2) = M_{2n, 2n} + M_{2n+1, 2n+1} = 2 |e_{\mathrm{cl}}|$. By Cauchy--Schwarz and $\|a S_i^x + b S_i^y\|_{\mathrm{op}} = \sqrt{a^2 + b^2}\, S$, each tetrahedron contributes operator norm at most $\sqrt{|e_{\mathrm{cl}}|/2}\cdot \sqrt{2|e_{\mathrm{cl}}|} S = |e_{\mathrm{cl}}| S$, so each boundary site contributes at most $2 |e_{\mathrm{cl}}| S$. Since $|B_\ell \setminus B_{\mathrm{int}}| = 16(\ell^3 - (\ell - 2)^3) \le 96 \ell^2$, the boundary error has operator norm at most $192 |e_{\mathrm{cl}}| \ell^2 S$, proving (42). $\square$

---

## 4. Commuting-sublattice IMS localization and master box-energy lower bound

Lemma 3 gives a family of linear lower bounds parametrized by a single angle $\phi$. In a general quantum state, different regions or quantum superpositions on $B_\ell$ may point in different angles $\phi$ or be locally disordered. To apply Lemma 3 sector by sector without any semiclassical approximation, we localize in the joint spectrum of the strictly commuting operators $(U, V)$ of (33) via the Ismagilov--Morgan--Sigal (IMS) formula.

**Lemma 4 (Master box-energy lower bound).**
*Fix $j_a > 0$, and let $g_{\min}(j_a) := \min_{\phi \in [0, 2\pi)} g(\phi; j_a) = \min_\phi \Delta E(\phi; j_a) - e_{\mathrm{cl}}(j_a)$. There exist constants $S_1(j_a) \ge 16^5$, $c_0(j_a) > 0$, and $C_{\mathrm{lb}}(j_a) > 0$ such that for every $S \ge S_1(j_a)$ and every integer $\ell$ with $\lfloor S^{1/5} \rfloor \le \ell \le 3\lfloor S^{1/5} \rfloor$, setting $\eta := \ell^{-1/2} \le \frac{1}{4}$, $K := \lceil 2\pi \ell^{1/2} \rceil$, $\delta := \frac{2\pi}{K} \le \ell^{-1/2}$, and $\phi_k := \frac{2\pi(k - 1)}{K}$ ($k = 1, \dots, K$), there exist smooth functions $\chi_0, \chi_1, \dots, \chi_K \in C_c^\infty(\mathbb{R}^2)$ satisfying:*
1. *$\chi_0(u, v)^2 + \sum_{k=1}^K \chi_k(u, v)^2 = 1$ on $\{u^2 + v^2 \le 2\}$;*
2. *$\operatorname{supp}(\chi_0) \subset \{u^2 + v^2 \le 1 - \eta\}$, and for each $k \in \{1, \dots, K\}$, $\operatorname{supp}(\chi_k) \subset \{1 - 2\eta \le u^2 + v^2 \le 3,\; |\arg(u, v) - \phi_k| \le \frac{3}{4}\delta \pmod{2\pi}\}$;*
3. *for every $L \ge \ell + 1$, every translate $\mathbf{R}_0 \in F_L$ (writing $\chi_{k, \mathbf{R}_0} := \chi_k(U_{\mathbf{R}_0}, V_{\mathbf{R}_0})$ on $B_\ell(\mathbf{R}_0)$), and every state $\omega$ on $\mathcal{B}(\mathcal{H}_L)$,*
$$
\frac{\omega\bigl(H_{B_\ell(\mathbf{R}_0)}^{\mathrm{pos}}(j_a)\bigr)}{|B_\ell| S} \;\ge\; g_{\min}(j_a) + \frac{1}{2}\sum_{k=1}^K \bigl(g(\phi_k; j_a) - g_{\min}(j_a)\bigr)\omega(\chi_{k, \mathbf{R}_0}^2) + c_0(j_a) S^{1/2} \omega(\chi_{0, \mathbf{R}_0}^2) - C_{\mathrm{lb}}(j_a) S^{-1/10}.
\tag{56}
$$

*Proof.* By translation invariance on $\mathcal{P}_L$, it suffices to treat $\mathbf{R}_0 = \mathbf{0}$ and pure unit vectors $\psi \in \mathcal{H}_L$ (the general mixed-state statement follows by convex combinations).

**Step 1: Construction of the smooth partition of unity.** Fix $\varphi \in C^\infty(\mathbb{R}, [0, 1])$ with $\varphi(t) = 0$ for $t \le 0$ and $\varphi(t) = 1$ for $t \ge 1$, and set $\rho_0(t) := \cos(\frac{\pi}{2}\varphi(t))$, $\rho_1(t) := \sin(\frac{\pi}{2}\varphi(t))$; then $\rho_0, \rho_1 \in C^\infty(\mathbb{R}, [0, 1])$ satisfy $\rho_0(t)^2 + \rho_1(t)^2 = 1$ identically, with $\rho_0 = 0$ on $[1, \infty)$ and $\rho_1 = 0$ on $(-\infty, 0]$. Fix $\zeta \in C_c^\infty(\mathbb{R}, [0, 1])$ with $\zeta(t) = 1$ for $t \le 2$ and $\zeta(t) = 0$ for $t \ge 3$. Fix $\psi_{\mathrm{ang}} \in C_c^\infty((-\frac{3}{4}, \frac{3}{4}), [0, 1])$ with $\psi_{\mathrm{ang}} > 0$ on $[-\frac{1}{2}, \frac{1}{2}]$, let $\Sigma(\theta) := \sum_{k=1}^K \psi_{\mathrm{ang}}\bigl(\frac{\theta - \phi_k}{\delta}\bigr)^2$ (periodized modulo $2\pi$, so $\Sigma(\theta) \ge \min_{[-1/2, 1/2]}\psi_{\mathrm{ang}}^2 > 0$), and define $a_k(\theta) := \psi_{\mathrm{ang}}\bigl(\frac{\theta - \phi_k}{\delta}\bigr)/\sqrt{\Sigma(\theta)} \in C^\infty(S^1)$. Then $\sum_{k=1}^K a_k(\theta)^2 = 1$, $\operatorname{supp}(a_k) \subset [\phi_k - \frac{3}{4}\delta, \phi_k + \frac{3}{4}\delta]$, and $\|\partial_\theta^m a_k\|_{L^\infty} \le C_m \delta^{-m}$ for every $m \ge 0$. Set $r^2 = u^2 + v^2$ and define
$$
\chi_0(u, v) := \rho_0\Bigl(\frac{r^2 - (1 - 2\eta)}{\eta}\Bigr)\zeta(r^2), \qquad
\chi_k(u, v) := \rho_1\Bigl(\frac{r^2 - (1 - 2\eta)}{\eta}\Bigr)\zeta(r^2) a_k(\arg(u, v)) \quad (1 \le k \le K).
\tag{57}
$$
Because $\eta \le \frac{1}{4}$, $1 - 2\eta \ge \frac{1}{2} > 0$, so every $\chi_k$ ($k \ge 1$) vanishes in a neighbourhood of the origin and lies in $C_c^\infty(\mathbb{R}^2)$. Properties 1 and 2 hold directly. Since $[U, V] = 0$ and $U^2 + V^2 \le 2 I$, functional calculus gives self-adjoint operators $\chi_k := \chi_k(U, V)$ satisfying $\sum_{k=0}^K \chi_k^2 = I$.

**Step 2: Exact IMS double-commutator bound (cancellation of $S^2$).** Expanding $[\chi_k, [H_{B_\ell}^{\mathrm{pos}}, \chi_k]] = 2 \chi_k H_{B_\ell}^{\mathrm{pos}} \chi_k - \chi_k^2 H_{B_\ell}^{\mathrm{pos}} - H_{B_\ell}^{\mathrm{pos}} \chi_k^2$ and summing over $k = 0, \dots, K$ yields the exact IMS identity
$$
H_{B_\ell}^{\mathrm{pos}} = \sum_{k=0}^K \chi_k H_{B_\ell}^{\mathrm{pos}} \chi_k - \frac{1}{2}\sum_{k=0}^K \bigl[\chi_k, [H_{B_\ell}^{\mathrm{pos}}, \chi_k]\bigr].
\tag{58}
$$
By Fourier inversion in $\mathbb{R}^2$, $\chi_k(U, V) = \iint_{\mathbb{R}^2} \hat{\chi}_k(p, q) W(p, q)\,dp\,dq$, where $\hat{\chi}_k(p, q) = \frac{1}{(2\pi)^2}\iint_{\mathbb{R}^2} e^{-i(pu + qv)}\chi_k(u, v)\,du\,dv$ and
$$
W(p, q) := e^{i(pU + qV)} = \prod_{j \in B_1} e^{i \frac{p}{|B_1| S} S_j^x} \prod_{j \in B_2} e^{i \frac{q}{|B_2| S} S_j^y}
\tag{59}
$$
is a tensor product of single-site $\mathrm{SU}(2)$ spin rotations of angles $\theta_j(p, q) \in \{0, \frac{p}{|B_1|S}, \frac{q}{|B_2|S}\}$ (note $|B_1| = |B_2| = \frac{1}{2}|B_{\mathrm{int}}|$). Because $W_1 := W(p_1, q_1)$ and $W_2 := W(p_2, q_2)$ commute, for any operator $A$,
$$
[W_1, [A, W_2]] = -W_1 W_2 \, \Delta_{W_1}\bigl(\Delta_{W_2}(A)\bigr), \qquad \Delta_W(X) := W^\dagger X W - X.
\tag{60}
$$
For any two-spin (or single-spin, $i = j$) monomial $A = S_i^a S_j^b$ ($a, b \in \{x, y, z\}$), define $f(t_1, t_2) := W(t_1 p_1 + t_2 p_2, t_1 q_1 + t_2 q_2)^\dagger (S_i^a S_j^b) W(t_1 p_1 + t_2 p_2, t_1 q_1 + t_2 q_2) = (\mathbf{e}_a(t_1, t_2) \cdot \mathbf{S}_i)(\mathbf{e}_b(t_1, t_2) \cdot \mathbf{S}_j)$, where $\mathbf{e}_a(t_1, t_2) \in \mathbb{R}^3$ is a unit vector rotating around a fixed axis at angular velocity $\theta_i(p_r, q_r)$ in $t_r$ ($|\theta_i(p_r, q_r)| \le \frac{|p_r| + |q_r|}{|B_1| S}$). By the fundamental theorem of calculus, $\Delta_{W_1}(\Delta_{W_2}(A)) = \int_0^1 \int_0^1 \partial_{t_1}\partial_{t_2} f(t_1, t_2)\,dt_1\,dt_2$. Differentiating the product of two rotating unit vectors yields four terms, each bounded in operator norm by $S^2 \cdot \frac{|p_1|+|q_1|}{|B_1| S} \cdot \frac{|p_2|+|q_2|}{|B_1| S}$; the factors of $S^2$ cancel identically, giving
$$
\bigl\|[W(p_1, q_1), [S_i^a S_j^b, W(p_2, q_2)]]\bigr\|_{\mathrm{op}} \;\le\; \frac{4(|p_1| + |q_1|)(|p_2| + |q_2|)}{|B_1|^2}.
\tag{61}
$$
Since $H_{B_\ell}^{\mathrm{pos}}$ consists of $16\ell^3$ single-site terms $|e_{\mathrm{cl}}|(S_i^z)^2$ and at most $8\ell^3$ tetrahedral quadratic forms $\frac{1}{2} v_t^T M(j_a) v_t$ (each a sum of $64$ monomials $S_i^a S_j^b$ with $\sum_{r,s}|M_{rs}| \le 20 \|M(j_a)\|_{\mathrm{op}}$), summing (61) gives
$$
\bigl\|[W(p_1, q_1), [H_{B_\ell}^{\mathrm{pos}}, W(p_2, q_2)]]\bigr\|_{\mathrm{op}} \;\le\; \frac{C_{\mathrm{loc}}(j_a) \ell^3}{|B_1|^2} (|p_1| + |q_1|)(|p_2| + |q_2|),
\tag{62}
$$
with $C_{\mathrm{loc}}(j_a) := 64 |e_{\mathrm{cl}}(j_a)| + 320 \|M(j_a)\|_{\mathrm{op}}$. Integrating (62) against $|\hat{\chi}_k(p_1, q_1)| |\hat{\chi}_k(p_2, q_2)|$ gives
$$
\Bigl\|\frac{1}{2}\sum_{k=0}^K \bigl[\chi_k, [H_{B_\ell}^{\mathrm{pos}}, \chi_k]\bigr]\Bigr\|_{\mathrm{op}} \;\le\; \frac{C_{\mathrm{loc}}(j_a) \ell^3}{2 |B_1|^2} \sum_{k=0}^K I_k^2, \qquad I_k := \iint_{\mathbb{R}^2} (|p| + |q|) |\hat{\chi}_k(p, q)|\,dp\,dq.
\tag{63}
$$
Integrating by parts twice with $(1 - \Delta)^2$ yields $|\hat{\chi}_k(p, q)| \le \frac{1}{(2\pi)^2}(1 + p^2 + q^2)^{-2}\|(1 - \Delta)^2 \chi_k\|_{L^1(\mathbb{R}^2)}$. Since $J := \iint_{\mathbb{R}^2} (|p| + |q|)(1 + p^2 + q^2)^{-2}\,dp\,dq < \infty$, we obtain $I_k \le \frac{J}{(2\pi)^2} \|(1 - \Delta)^2 \chi_k\|_{L^1(\mathbb{R}^2)}$. For $k = 0$, $\chi_0$ varies only on the annulus $r^2 \in [1 - 2\eta, 1 - \eta]$ of area $\pi\eta$ with fourth derivatives $O(\eta^{-4})$, so $I_0 \le C_{\mathrm{f}} \eta^{-3}$. For $k \ge 1$, on the radial transition strip $r^2 \in [1 - 2\eta, 1 - \eta]$ (area $O(\eta\delta)$), derivatives up to order $4$ are $O(\eta^{-4} + \delta^{-4})$, while on $r^2 \in [1 - \eta, 3]$ (area $O(\delta)$), they are $O(\delta^{-4})$; hence $I_k \le C_{\mathrm{f}} (\eta \delta (\eta^{-4} + \delta^{-4}) + \delta^{-3}) \le 13 C_{\mathrm{f}} \ell^{3/2}$ (using $\eta = \ell^{-1/2}$, $\frac{1}{2}\ell^{-1/2} \le \delta \le \ell^{-1/2}$, and $\ell \ge 16$). Therefore $\sum_{k=0}^K I_k^2 \le C_{\mathrm{f}}' \ell^{7/2}$. Because $|B_1| = 8(\ell - 2)^3 \ge 4\ell^3$ for $\ell \ge 16$, (63) gives
$$
\Bigl\|\frac{1}{2}\sum_{k=0}^K \bigl[\chi_k, [H_{B_\ell}^{\mathrm{pos}}, \chi_k]\bigr]\Bigr\|_{\mathrm{op}} \;\le\; C_{\mathrm{ims}}(j_a) \ell^{1/2} \;\le\; 6 C_{\mathrm{ims}}(j_a) |B_{\mathrm{int}}| S \cdot S^{-3/2},
\tag{64}
$$
since $|B_{\mathrm{int}}| \ge 8\ell^3$ and $\ell^{1/2}/(\ell^3 S) = \ell^{-5/2} S^{-1} \le 6 S^{-3/2}$.

**Step 3: Disordered sector $k = 0$.** Set $\psi_k := \chi_k \psi$, so $\sum_{k=0}^K \|\psi_k\|^2 = 1$. On $\operatorname{supp}(\chi_0)$, $u^2 + v^2 \le 1 - \eta$, hence $\langle \psi_0, (I - U^2 - V^2)\psi_0\rangle \ge \eta \|\psi_0\|^2$. Applying Lemma 2(3) with $\varepsilon_0 = \frac{\eta}{2}$ gives
$$
\frac{\eta}{2} \|\psi_0\|^2 \;\le\; \frac{C_4(j_a)(\ell^2 + 2\eta^{-1})}{|B_{\mathrm{int}}| S^2} \langle \psi_0, H_{B_\ell}^{\mathrm{pos}} \psi_0 \rangle.
\tag{65}
$$
Since $\ell^2 + 2\eta^{-1} = \ell^2 + 2\ell^{1/2} \le 3\ell^2$ and $\eta / \ell^2 = \ell^{-5/2} \ge (3 S^{1/5})^{-5/2} \ge \frac{1}{16} S^{-1/2}$, rearranging (65) yields
$$
\langle \psi_0, H_{B_\ell}^{\mathrm{pos}} \psi_0 \rangle \;\ge\; \frac{1}{96 C_4(j_a)} |B_{\mathrm{int}}| S^{3/2} \|\psi_0\|^2.
\tag{66}
$$
For $S \ge S_1(j_a)$ large enough that $\frac{1}{192 C_4(j_a)} S^{1/2} \ge g_{\min}(j_a)$, this gives $\langle \psi_0, H_{B_\ell}^{\mathrm{pos}} \psi_0 \rangle \ge |B_{\mathrm{int}}| S \bigl(g_{\min}(j_a) + 2 c_0(j_a) S^{1/2}\bigr) \|\psi_0\|^2$ with $c_0(j_a) := \frac{1}{384 C_4(j_a)} > 0$.

**Step 4: Ordered sectors $k = 1, \dots, K$.** Fix $k \in \{1, \dots, K\}$ and apply Lemma 3 at $\phi = \phi_k$ in the state $\psi_k$:
$$
\langle \psi_k, H_{B_\ell}^{\mathrm{pos}} \psi_k \rangle \;\ge\; |B_{\mathrm{int}}| S \Bigl\langle \psi_k, \bigl(g(\phi_k)\bar{m}_{\mathrm{int}}^\parallel(\phi_k) + g'(\phi_k)\bar{m}_{\mathrm{int}}^\perp(\phi_k)\bigr)\psi_k \Bigr\rangle - 192 |e_{\mathrm{cl}}| \ell^2 S \|\psi_k\|^2,
\tag{67}
$$
where $\bar{m}_{\mathrm{int}}^\parallel(\phi) := \cos\phi\, \bar{m}_{\mathrm{int}}^x + \sin\phi\, \bar{m}_{\mathrm{int}}^y$ and $\bar{m}_{\mathrm{int}}^\perp(\phi) := -\sin\phi\, \bar{m}_{\mathrm{int}}^x + \cos\phi\, \bar{m}_{\mathrm{int}}^y$. Replace $(\bar{m}_{\mathrm{int}}^x, \bar{m}_{\mathrm{int}}^y)$ by $(U, V)$ plus the remainder $D_k := |B_{\mathrm{int}}| S\bigl[a_k^\parallel(\bar{m}_{\mathrm{int}}^x - U) + a_k^\perp(\bar{m}_{\mathrm{int}}^y - V)\bigr]$, where $a_k^\parallel = g(\phi_k)\cos\phi_k - g'(\phi_k)\sin\phi_k$ and $a_k^\perp = g(\phi_k)\sin\phi_k + g'(\phi_k)\cos\phi_k$ satisfy $(a_k^\parallel)^2 + (a_k^\perp)^2 = g(\phi_k)^2 + g'(\phi_k)^2 \le M_g(j_a)^2$ (with $M_g(j_a) := \sup_\phi \sqrt{g(\phi)^2 + g'(\phi)^2} < \infty$ by (54)).

On $\operatorname{supp}(\chi_k) \cap \{u^2 + v^2 \le 2\}$, we have $r = \sqrt{u^2 + v^2} \in [\sqrt{1 - 2\eta}, \sqrt{2}]$ (hence $r \ge 1 - 2\eta$) and $|\theta - \phi_k| \le \frac{3}{4}\delta$, so
$$
\cos\phi_k\, u + \sin\phi_k\, v = r \cos(\theta - \phi_k) \ge (1 - 2\eta)\bigl(1 - \tfrac{9}{32}\delta^2\bigr) \ge 1 - 2\eta - \delta^2, \qquad
|-\sin\phi_k\, u + \cos\phi_k\, v| = r |\sin(\theta - \phi_k)| \le 2\delta.
\tag{68}
$$
Thus the $(U, V)$ main term in (67) is bounded below by $|B_{\mathrm{int}}| S \bigl(g(\phi_k) - M_g(j_a)(2\eta + \delta^2 + 2\delta)\bigr)\|\psi_k\|^2$. For the remainder $D_k$, applying Cauchy--Schwarz, Lemma 2(2), and Young's inequality with $\tau := S^{-1/2} \in (0, 1)$ gives
$$
\begin{aligned}
|\langle \psi_k, D_k \psi_k \rangle|
&\le |B_{\mathrm{int}}| S M_g(j_a) \|\psi_k\| \Bigl\langle \psi_k, \bigl((U - \bar{m}_{\mathrm{int}}^x)^2 + (V - \bar{m}_{\mathrm{int}}^y)^2\bigr)\psi_k \Bigr\rangle^{1/2} \\
&\le M_g(j_a) \sqrt{\frac{C_0 |B_{\mathrm{int}}|}{\lambda_{\mathrm{gap}}(j_a)}} \|\psi_k\| \langle \psi_k, H_{B_\ell}^{\mathrm{pos}} \psi_k \rangle^{1/2}
\le \frac{\tau}{2}\langle \psi_k, H_{B_\ell}^{\mathrm{pos}} \psi_k \rangle + \frac{C_0 M_g(j_a)^2}{2 \tau \lambda_{\mathrm{gap}}(j_a)} |B_{\mathrm{int}}| \|\psi_k\|^2.
\end{aligned}
\tag{69}
$$
Substituting (68) and (69) into (67) and dividing by $1 + \frac{\tau}{2}$ (using $(1 + \frac{\tau}{2})^{-1} \ge 1 - \frac{\tau}{2}$ and $\ell^2 / |B_{\mathrm{int}}| \le \frac{1}{8\ell}$) gives
$$
\langle \psi_k, H_{B_\ell}^{\mathrm{pos}} \psi_k \rangle \;\ge\; |B_{\mathrm{int}}| S \Bigl(g(\phi_k) - C_5(j_a)\bigl(\eta + \delta + \tau + \tau^{-1} S^{-1} + \ell^{-1}\bigr)\Bigr) \|\psi_k\|^2.
\tag{70}
$$
With $\ell \ge \lfloor S^{1/5}\rfloor \ge 16$, $\eta = \ell^{-1/2}$, $\delta \le \ell^{-1/2}$, and $\tau = S^{-1/2}$, we have $\eta + \delta + \tau + \tau^{-1} S^{-1} + \ell^{-1} \le 7 S^{-1/10}$.

**Step 5: Synthesis.** Summing (66) and (70) over $k = 0, \dots, K$ and subtracting the IMS commutator bound (64) inside (58) yields
$$
\frac{\langle \psi, H_{B_\ell}^{\mathrm{pos}} \psi \rangle}{|B_{\mathrm{int}}| S} \;\ge\; g_{\min}(j_a) + \sum_{k=1}^K \bigl(g(\phi_k; j_a) - g_{\min}(j_a)\bigr)\|\psi_k\|^2 + 2 c_0(j_a) S^{1/2} \|\psi_0\|^2 - C_6(j_a) S^{-1/10}.
\tag{71}
$$
Finally, since $\frac{|B_{\mathrm{int}}|}{|B_\ell|} = (1 - \frac{2}{\ell})^3 \in [\frac{1}{2}, 1]$ and $1 - \frac{|B_{\mathrm{int}}|}{|B_\ell|} \le \frac{6}{\ell} \le 12 S^{-1/5} \le 12 S^{-1/10}$ for $\ell \ge 16$, multiplying (71) by $|B_{\mathrm{int}}| / |B_\ell|$ produces (56). $\square$

---

## 5. Thermodynamic limit, truncated Holstein--Primakoff upper bound, and proof of Theorem 1

### 5.1. Existence of the thermodynamic ground-state energy density

Fix $j_a > 0$ and $S \in \tfrac{1}{2}\mathbb{N}$. For any positive integers $L_1, L_2, L_3 \ge 1$, define the open rectangular box $B(L_1, L_2, L_3) := \{(\mathbf{R}, n) : \mathbf{R} \in F \cap ([0, L_1) \times [0, L_2) \times [0, L_3)),\; n \in \{0, 1, 2, 3\}\}$ ($16 L_1 L_2 L_3$ sites) and the open-box positive Hamiltonian
$$
H_{B(L_1, L_2, L_3)}^{\mathrm{pos}} := |e_{\mathrm{cl}}(j_a)| \sum_{i \in B(L_1, L_2, L_3)} (S_i^z)^2 + \sum_{t \subset B(L_1, L_2, L_3)} \frac{1}{2} v_t^T M(j_a) v_t \;\ge\; 0,
\tag{72}
$$
with ground-state energy $a(L_1, L_2, L_3) := \min \operatorname{spec} H_{B(L_1, L_2, L_3)}^{\mathrm{pos}} \ge 0$. Because every term $\frac{1}{2} v_t^T M(j_a) v_t$ is positive semidefinite, splitting a box along any coordinate drops only nonnegative interface tetrahedra, so $a(L_1, L_2, L_3)$ is superadditive in each argument separately:
$$
a(L_1 + L_1', L_2, L_3) \ge a(L_1, L_2, L_3) + a(L_1', L_2, L_3),
\tag{73}
$$
and symmetrically in $L_2$ and $L_3$. Moreover, $\|H_{B(L_1, L_2, L_3)}^{\mathrm{pos}}\|_{\mathrm{op}} \le C_{\max}(j_a) S^2 \cdot 16 L_1 L_2 L_3$, so $s := \sup_{m_1, m_2, m_3 \ge 1} \frac{a(m_1, m_2, m_3)}{16 m_1 m_2 m_3} < \infty$. For any $\varepsilon > 0$, choose $(m_1, m_2, m_3)$ with $\frac{a(m_1, m_2, m_3)}{16 m_1 m_2 m_3} \ge s - \varepsilon$. For any $L \ge \max(m_1, m_2, m_3)$, writing $L = q_\nu m_\nu + r_\nu$ ($0 \le r_\nu < m_\nu$) and packing $q_1 q_2 q_3$ disjoint translates of $B(m_1, m_2, m_3)$ inside $B(L, L, L)$ yields by (73)
$$
\frac{a(L, L, L)}{16 L^3} \;\ge\; \frac{q_1 m_1}{L} \frac{q_2 m_2}{L} \frac{q_3 m_3}{L} (s - \varepsilon) \;\xrightarrow{L \to \infty}\; s - \varepsilon.
\tag{74}
$$
Hence $e_{\mathrm{pos}}(S; j_a) := \lim_{L \to \infty} \frac{a(L, L, L)}{16 L^3} = s$ exists. Comparing $H_L^{\mathrm{pos}}$ on $\mathcal{P}_L$ with $H_{B(L, L, L)}^{\mathrm{pos}}$, they differ only by the down-tetrahedra $t_{\mathrm{dn}}(\mathbf{R})$ with $\mathbf{R} \in F \cap ([0, L)^3 \setminus [0, L - \tfrac{1}{2})^3)$ (at most $6 L^2$ tetrahedra, each of norm at most $C_t(j_a) S^2$). Therefore $0 \le H_L^{\mathrm{pos}} - H_{B(L, L, L)}^{\mathrm{pos}} \le 6 C_t(j_a) L^2 S^2 I$, so $\bigl|\frac{\min\operatorname{spec} H_L^{\mathrm{pos}}}{16 L^3} - \frac{a(L, L, L)}{16 L^3}\bigr| \le \frac{3 C_t(j_a) S^2}{8 L} \to 0$. By (27), the thermodynamic limit (16) exists and equals
$$
e_0(S; j_a) = \lim_{L \to \infty} \frac{E_0(L, S; j_a)}{N_S} = e_{\mathrm{cl}}(j_a) S(S + 1) + e_{\mathrm{pos}}(S; j_a).
\tag{75}
$$

### 5.2. Rigorous truncated Holstein--Primakoff Bogoliubov upper bound

**Lemma 5 (Harmonic spin-wave upper bound).**
*For every $j_a > 0$ and every angle $\phi_* \in \mathbb{R}$,*
$$
\limsup_{S \to \infty} \frac{e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)}{S} \;\le\; \Delta E(\phi_*; j_a).
\tag{76}
$$

*Proof.* Fix $j_a > 0$, $\phi_* \in \mathbb{R}$, and a mass parameter $\mu \in (0, 1]$. Rotate the spin frame at every site to $(S_i^\parallel, S_i^\perp, S_i^z)$ via (41) at $\phi = \phi_*$, satisfying $[S_i^\perp, S_i^z] = i S_i^\parallel$, $[S_i^z, S_i^\parallel] = i S_i^\perp$, and $[S_i^\parallel, S_i^\perp] = i S_i^z$. On a single-site bosonic Fock space $\mathcal{F}_1 = \ell^2(\mathbb{Z}_{\ge 0})$ with $[a, a^\dagger] = 1$, $n = a^\dagger a$, quadratures $q = \frac{a + a^\dagger}{\sqrt{2}}$, $p = \frac{a - a^\dagger}{i\sqrt{2}}$, and projection $P_S := \mathbf{1}_{n \le 2S}$ onto $\mathbb{C}^{2S+1} = \operatorname{span}\{|0\rangle, \dots, |2S\rangle\}$, define the truncated Holstein--Primakoff operators on $\mathcal{F}_1$ by
$$
\widetilde{S}^\parallel := S - n, \qquad
\widetilde{S}^\perp := \sqrt{\frac{S}{2}}\bigl(f_S(n) a + a^\dagger f_S(n)\bigr), \qquad
\widetilde{S}^z := \frac{1}{i}\sqrt{\frac{S}{2}}\bigl(f_S(n) a - a^\dagger f_S(n)\bigr),
\tag{77}
$$
where $f_S(n) := \sqrt{\max(0, 1 - \frac{n}{2S})}$. Because $f_S(2S) = 0$, both $f_S(n) a$ and $a^\dagger f_S(n)$ annihilate transitions between $\{n \le 2S\}$ and $\{n \ge 2S + 1\}$, so $\widetilde{S}^\parallel, \widetilde{S}^\perp, \widetilde{S}^z$ all commute strictly with $P_S$ on $\mathcal{F}_1$. On $\operatorname{Ran}(P_S)$, direct evaluation on $|k\rangle$ ($0 \le k \le 2S$) gives $[f_S(n) a, a^\dagger f_S(n)]|k\rangle = \frac{S - k}{S}|k\rangle$, so $(\widetilde{S}^\parallel, \widetilde{S}^\perp, \widetilde{S}^z)|_{\operatorname{Ran}(P_S)}$ is an exact representation of the spin-$S$ $\mathrm{SU}(2)$ algebra (also cross-checked explicitly for $S \in \{\frac{1}{2}, 1, \frac{3}{2}, 2\}$ in `verify.py`, Step B2). Moreover, under the bosonic parity $\Pi_1 = (-1)^n$, $\widetilde{S}^\parallel$ is even while $\widetilde{S}^\perp$ and $\widetilde{S}^z$ are odd.

For an integer side length $\ell \ge 2$, let $\mathcal{F}_\ell := \mathcal{F}_1^{\otimes N_\ell}$ ($N_\ell = 16\ell^3$) be the Fock space on $\mathcal{P}_\ell$, with projection $P_{S, \ell} := \prod_{i \in \mathcal{P}_\ell} \mathbf{1}_{n_i \le 2S}$ and complement $Q_{S, \ell} := I - P_{S, \ell}$. Let $F_\ell^* = (\frac{2\pi}{\ell}\mathbb{Z}^3) / F^*$ ($|F_\ell^*| = 4\ell^3$) be the dual group of $F_\ell = F/(\ell\mathbb{Z}^3)$, and for $\mathbf{k} \in F_\ell^*$ write $\mathbf{q}(\mathbf{k}) = (\mathbf{k} \cdot \mathbf{a}_1, \mathbf{k} \cdot \mathbf{a}_2, \mathbf{k} \cdot \mathbf{a}_3)$. Consider the mass-regularized periodic quadratic Hamiltonian on $\mathcal{F}_\ell$:
$$
H_{\ell, \mu}^{\mathrm{quad}} := \sum_{i \in \mathcal{P}_\ell} |e_{\mathrm{cl}}| p_i^2 + \sum_{\mathbf{k} \in F_\ell^*} \hat{\mathbf{q}}(\mathbf{k})^\dagger \bigl(B_\perp(\mathbf{q}(\mathbf{k}); \phi_*) + \mu |e_{\mathrm{cl}}| I_4\bigr) \hat{\mathbf{q}}(\mathbf{k}),
\tag{78}
$$
where $\hat{q}_n(\mathbf{k}) = (4\ell^3)^{-1/2} \sum_{\mathbf{R} \in F_\ell} e^{-i \mathbf{k}\cdot\mathbf{R}} q_{\mathbf{R}, n}$. Since $\mu |e_{\mathrm{cl}}| I_4 \le B_\perp(\mathbf{q}; \phi_*) + \mu |e_{\mathrm{cl}}| I_4 \le (\|M(j_a)\|_{\mathrm{op}} + \mu |e_{\mathrm{cl}}|) I_4$, $H_{\ell, \mu}^{\mathrm{quad}}$ has a unique normalized Gaussian Bogoliubov vacuum $|\Omega_{\ell, \mu}\rangle \in \mathcal{F}_\ell$ that is centered ($\langle q_i \rangle = \langle p_i \rangle = 0$), parity-even ($\Pi_\ell |\Omega_{\ell, \mu}\rangle = +|\Omega_{\ell, \mu}\rangle$, where $\Pi_\ell = (-1)^{\sum_i n_i}$), with zero $qp$-covariance and uniformly bounded single-site variances
$$
\sigma_q^2 := \langle q_i^2 \rangle_{\Omega_{\ell, \mu}} \le \frac{1}{2}\mu^{-1/2}, \qquad
\sigma_p^2 := \langle p_i^2 \rangle_{\Omega_{\ell, \mu}} \le \frac{1}{2}\sqrt{\frac{\|M(j_a)\|_{\mathrm{op}}}{|e_{\mathrm{cl}}|} + \mu},
\tag{79}
$$
and exact energy density
$$
\frac{1}{N_\ell}\langle \Omega_{\ell, \mu} | H_{\ell, \mu}^{\mathrm{quad}} | \Omega_{\ell, \mu} \rangle = \frac{\sqrt{|e_{\mathrm{cl}}|}}{4 |F_\ell^*|} \sum_{\mathbf{k} \in F_\ell^*} \operatorname{Tr}\!\Bigl(\bigl(B_\perp(\mathbf{q}(\mathbf{k}); \phi_*) + \mu |e_{\mathrm{cl}}| I_4\bigr)^{1/2}\Bigr) =: g_\ell(\phi_*; j_a, \mu).
\tag{80}
$$
Because $|\Omega_{\ell, \mu}\rangle$ is a centered Gaussian (quasi-free) bosonic state with $a_i = \frac{q_i + i p_i}{\sqrt{2}}$, $a_i^\dagger = \frac{q_i - i p_i}{\sqrt{2}}$, $[q_i, p_i] = i$, and $\langle q_i p_i + p_i q_i \rangle_{\Omega_{\ell, \mu}} = 0$, its single-site two-point contractions are $\langle a_i^\dagger a_i \rangle = \frac{1}{2}(\sigma_q^2 + \sigma_p^2 - 1)$, $\langle a_i a_i^\dagger \rangle = \frac{1}{2}(\sigma_q^2 + \sigma_p^2 + 1)$, and $\langle a_i^2 \rangle = \langle (a_i^\dagger)^2 \rangle = \frac{1}{2}(\sigma_q^2 - \sigma_p^2)$, each having magnitude at most $\frac{1}{2}(\sigma_q^2 + \sigma_p^2 + 1)$. Applying quantum Wick's theorem directly to $\langle \Omega_{\ell, \mu} | (a_i^\dagger a_i)^k | \Omega_{\ell, \mu} \rangle$ (summing over all $(2k - 1)!!$ pair contractions of the $2k$ operators) gives the $\ell$-independent moment bounds
$$
\langle n_i^k \rangle_{\Omega_{\ell, \mu}} \;\le\; (2k - 1)!!\Bigl(\frac{\sigma_q^2 + \sigma_p^2 + 1}{2}\Bigr)^k \;\le\; M_k(j_a, \mu) < \infty \qquad (k = 1, 2, 3, 4).
\tag{81}
$$
In particular, by the union bound and Markov's inequality,
$$
\|Q_{S, \ell} |\Omega_{\ell, \mu}\rangle\|^2 \;\le\; \sum_{i \in \mathcal{P}_\ell} \mathbb{P}_{\Omega_{\ell, \mu}}(n_i > 2S) \;\le\; \frac{N_\ell M_4(j_a, \mu)}{(2S)^4} = \frac{\ell^3 M_4(j_a, \mu)}{S^4}.
\tag{82}
$$

Choose $\ell = \ell_u(S) := \lfloor S^{1/4} \rfloor$ (for $S$ large enough that $\ell \ge 2$ and $\ell^3 M_4(j_a, \mu)/S^4 \le \frac{1}{2}$), so $|\Psi_{\ell, S}\rangle := P_{S, \ell}|\Omega_{\ell, \mu}\rangle / \|P_{S, \ell}|\Omega_{\ell, \mu}\rangle\| \in \mathcal{H}_{\mathcal{P}_\ell}$ is a well-defined normalized spin-$S$ state satisfying $\Pi_\ell |\Psi_{\ell, S}\rangle = +|\Psi_{\ell, S}\rangle$. For every integer $m \ge 1$, set $L = m\ell$, tile $\mathcal{P}_L$ by $m^3$ disjoint translates of $B_\ell$, and form the tensor-product trial state $|\Psi_{L, S}\rangle := \bigotimes_{b=1}^{m^3} |\Psi_{\ell, S}^{(b)}\rangle \in \mathcal{H}_L$.

**Step 1: Boundary comparison between $H_L^{(S)}$ and $\sum_{b=1}^{m^3} H_{\mathcal{P}_\ell}^{(b)}$.** In the rotated frame at $\phi_*$, every bond term $H_{ij}$ expands as $c_{\parallel\parallel, ij} S_i^\parallel S_j^\parallel + c_{\perp\perp, ij} S_i^\perp S_j^\perp + c_{\parallel\perp, ij}(S_i^\parallel S_j^\perp + S_i^\perp S_j^\parallel)$. By parity $\Pi_b |\Psi_{\ell, S}^{(b)}\rangle = +|\Psi_{\ell, S}^{(b)}\rangle$, every $\parallel\perp$ term has zero expectation in $|\Psi_{L, S}\rangle$, whether $i, j$ lie in the same box or distinct boxes. Using $(\widetilde{S}_i^\perp)^2 = \frac{S}{2}(A_i + A_i^\dagger)^2 \le S(A_i^\dagger A_i + A_i A_i^\dagger) \le S(2 n_i + 1)$ (exact on $\mathcal{F}_1$ since $0 \le f_S(n) \le 1$) together with (81) and $\|P_{S, \ell}\Omega\|^2 \ge \frac{1}{2}$, we have $\langle n_i \rangle_{\Psi_{\ell, S}} \le 2 M_1(j_a, \mu)$, $\langle n_i n_j \rangle_{\Psi_{\ell, S}} \le 2 M_2(j_a, \mu)$, and $|\langle S_i^\perp S_j^\perp \rangle_{\Psi_{L, S}}| \le S(4 M_1(j_a, \mu) + 1)$. Hence on every boundary down-tetrahedron $t$ (whether bridging adjacent boxes in $H_L^{(S)}$ or wrapping periodically in $H_{\mathcal{P}_\ell}^{(b)}$), $\langle S_i^\parallel S_j^\parallel \rangle_{\Psi_{L, S}} = S^2 + O_{j_a, \mu}(S)$ and $\sum_{\{i, j\} \subset t} c_{\parallel\parallel, ij} = 2 e_{\mathrm{cl}}(j_a)$, so $\langle \Psi_{L, S} | H_t | \Psi_{L, S} \rangle = 2 e_{\mathrm{cl}}(j_a) S^2 + O_{j_a, \mu}(S)$. The $O(S^2)$ classical energy cancels identically across the at most $6 m^3 \ell^2$ boundary down-tetrahedra, giving
$$
\frac{E_0(m\ell, S; j_a)}{N_{m\ell}} \;\le\; \frac{\langle \Psi_{L, S} | H_{m\ell}^{(S)} | \Psi_{L, S} \rangle}{N_{m\ell}} \;\le\; \frac{\langle \Psi_{\ell, S} | H_{\mathcal{P}_\ell}^{(S)} | \Psi_{\ell, S} \rangle}{N_\ell} + \frac{C_{\mathrm{bd}}(j_a, \mu) S}{\ell}.
\tag{83}
$$

**Step 2: Evaluation on $\mathcal{P}_\ell$ via Fock-space extension.** Let $\widetilde{H}_{\mathcal{P}_\ell}$ be the extension of $H_{\mathcal{P}_\ell}^{(S)}$ to $\mathcal{F}_\ell$ via (77), and set $\Delta \widetilde{H}_{\mathcal{P}_\ell} := \widetilde{H}_{\mathcal{P}_\ell} - N_\ell e_{\mathrm{cl}}(j_a) S^2 I$. Because $[P_{S, \ell}, \Delta \widetilde{H}_{\mathcal{P}_\ell}] = 0$,
$$
\langle \Psi_{\ell, S} | \bigl(H_{\mathcal{P}_\ell}^{(S)} - N_\ell e_{\mathrm{cl}} S^2 I\bigr) | \Psi_{\ell, S} \rangle = \frac{\langle \Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | \Omega_{\ell, \mu} \rangle - \langle Q_{S, \ell}\Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | Q_{S, \ell}\Omega_{\ell, \mu} \rangle}{1 - \|Q_{S, \ell}\Omega_{\ell, \mu}\|^2}.
\tag{84}
$$
For each bond $\langle i, j \rangle$, writing $\Delta \widetilde{H}_{ij} = c_{\parallel\parallel, ij}(-S(n_i + n_j) + n_i n_j) + c_{\perp\perp, ij}\widetilde{S}_i^\perp \widetilde{S}_j^\perp + c_{\parallel\perp, ij}(\widetilde{S}_i^\parallel \widetilde{S}_j^\perp + \widetilde{S}_i^\perp \widetilde{S}_j^\parallel)$, the operator bound $(\widetilde{S}_i^\perp)^2 \le S(2 n_i + 1)$ and (81) imply $\|\Delta \widetilde{H}_{ij} |\Omega_{\ell, \mu}\rangle\| \le C_1(j_a, \mu) S^{3/2}$. Since $[Q_{S, \ell}, \Delta \widetilde{H}_{ij}] = 0$, Cauchy--Schwarz and (82) yield
$$
\frac{1}{N_\ell}\bigl|\langle Q_{S, \ell}\Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | Q_{S, \ell}\Omega_{\ell, \mu} \rangle\bigr| \;\le\; 3 \|Q_{S, \ell}\Omega_{\ell, \mu}\| \max_{\langle i, j \rangle} \|\Delta \widetilde{H}_{ij} \Omega_{\ell, \mu}\| \;\le\; C_2(j_a, \mu) \ell^{3/2} S^{-1/2}.
\tag{85}
$$

For the main term $\langle \Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | \Omega_{\ell, \mu} \rangle$, parity eliminates all $\parallel\perp$ terms. Since each site $i$ belongs to two tetrahedra and $\sum_{j \sim i} c_{\parallel\parallel, ij} = 2 e_{\mathrm{cl}}(j_a) = -2 |e_{\mathrm{cl}}(j_a)|$,
$$
\sum_{\langle i, j \rangle} c_{\parallel\parallel, ij} \bigl(-S(n_i + n_j)\bigr) = 2 |e_{\mathrm{cl}}| S \sum_{i \in \mathcal{P}_\ell} \frac{q_i^2 + p_i^2 - 1}{2} = N_\ell e_{\mathrm{cl}} S + S \sum_{i \in \mathcal{P}_\ell} |e_{\mathrm{cl}}| (q_i^2 + p_i^2).
\tag{86}
$$
Write $\widetilde{S}_i^\perp = \sqrt{S} q_i + \delta_i$, where $\delta_i := \sqrt{\frac{S}{2}}\bigl((f_S(n_i) - 1) a_i + a_i^\dagger (f_S(n_i) - 1)\bigr)$. Because $0 \le 1 - \sqrt{\max(0, 1 - t)} \le t$ for all $t \ge 0$, we have $0 \le 1 - f_S(n_i) \le \frac{n_i}{2S}$ on all of $\mathcal{F}_1$, whence $\|\delta_i |\Omega_{\ell, \mu}\rangle\| \le C_3(j_a, \mu) S^{-1/2}$ by (81). Therefore $|\langle \widetilde{S}_i^\perp \widetilde{S}_j^\perp \rangle_{\Omega_{\ell, \mu}} - S \langle q_i q_j \rangle_{\Omega_{\ell, \mu}}| \le C_4(j_a, \mu)$ uniformly in $S \ge 1$ and $\ell$. Substituting this and (86) into $\langle \Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | \Omega_{\ell, \mu} \rangle$, and using $\sum_i |e_{\mathrm{cl}}| q_i^2 + \sum_{\langle i, j \rangle} c_{\perp\perp, ij} q_i q_j = \sum_{\mathbf{k} \in F_\ell^*} \hat{\mathbf{q}}(\mathbf{k})^\dagger B_\perp(\mathbf{q}(\mathbf{k}); \phi_*) \hat{\mathbf{q}}(\mathbf{k}) \le \sum_{\mathbf{k} \in F_\ell^*} \hat{\mathbf{q}}(\mathbf{k})^\dagger (B_\perp(\mathbf{q}(\mathbf{k}); \phi_*) + \mu |e_{\mathrm{cl}}| I_4)\hat{\mathbf{q}}(\mathbf{k})$, we obtain
$$
\frac{1}{N_\ell}\langle \Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | \Omega_{\ell, \mu} \rangle \;\le\; S\bigl(e_{\mathrm{cl}}(j_a) + g_\ell(\phi_*; j_a, \mu)\bigr) + C_5(j_a, \mu).
\tag{87}
$$
Combining (82)--(85) and (87) (noting $|\langle \Omega_{\ell, \mu} | \Delta \widetilde{H}_{\mathcal{P}_\ell} | \Omega_{\ell, \mu}\rangle| / N_\ell \le C_5'(j_a, \mu) S$, so dividing by $1 - \|Q_{S, \ell}\Omega_{\ell, \mu}\|^2$ in (84) adds at most $2 C_5'(j_a, \mu) S \|Q_{S, \ell}\Omega_{\ell, \mu}\|^2 = O_{j_a, \mu}(\ell^3 S^{-3})$) with $\ell = \lfloor S^{1/4} \rfloor$ and letting $m \to \infty$ (using (75)) gives
$$
\frac{e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)}{S} \;\le\; e_{\mathrm{cl}}(j_a) + g_{\lfloor S^{1/4}\rfloor}(\phi_*; j_a, \mu) + C_6(j_a, \mu) S^{-1/4}.
\tag{88}
$$
Because $\mathbf{k} \mapsto \operatorname{Tr}((B_\perp(\mathbf{q}(\mathbf{k}); \phi_*) + \mu |e_{\mathrm{cl}}| I_4)^{1/2})$ is continuous and $F^*$-periodic for $\mu > 0$, its Riemann sum $g_\ell(\phi_*; j_a, \mu)$ converges as $\ell \to \infty$ to $g(\phi_*; j_a, \mu) := \frac{|e_{\mathrm{cl}}|}{4}\int_{[0, \pi]^3}\operatorname{Tr}((\widetilde{B}(\mathbf{p}; \alpha, \phi_*) + \mu I_4)^{1/2})\frac{d^3 p}{\pi^3}$. Taking $\limsup_{S \to \infty}$ in (88) and then using $0 \le (\widetilde{B} + \mu I_4)^{1/2} - \widetilde{B}^{1/2} \le \sqrt{\mu} I_4$ yields
$$
\limsup_{S \to \infty} \frac{e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)}{S} \;\le\; e_{\mathrm{cl}}(j_a) + g(\phi_*; j_a) + |e_{\mathrm{cl}}(j_a)|\sqrt{\mu} = \Delta E(\phi_*; j_a) + |e_{\mathrm{cl}}(j_a)|\sqrt{\mu}.
\tag{89}
$$
Letting $\mu \downarrow 0$ completes the proof of (76). $\square$

### 5.3. Proof of Theorem 1

Existence of $e_0(S; j_a)$ was established in (75). For the quantitative lower bound (18), fix $j_a > 0$ and $S \ge S_1(j_a)$ as in Lemma 4, let $\ell = \lfloor S^{1/5} \rfloor$, and take any $L \ge \ell + 1$ and any ground state $\omega_{L, S}$ of $H_L^{(S)}(j_a)$. Averaging (56) over $\mathbf{R}_0 \in F_L$ (dropping the two nonnegative excess terms) and applying Lemma 1(4) gives
$$
\frac{E_0(L, S; j_a) - N_S S^2 e_{\mathrm{cl}}(j_a)}{N_S S} = e_{\mathrm{cl}}(j_a) + \frac{\omega_{L, S}(H_L^{\mathrm{pos}}(j_a))}{N_S S} \;\ge\; e_{\mathrm{cl}}(j_a) + \frac{1}{|F_L|}\sum_{\mathbf{R}_0 \in F_L} \frac{\omega_{L, S}(H_{B_\ell(\mathbf{R}_0)}^{\mathrm{pos}}(j_a))}{|B_\ell| S} \;\ge\; \min_\phi \Delta E(\phi; j_a) - C_{\mathrm{lb}}(j_a) S^{-1/10}.
\tag{90}
$$
Taking $L \to \infty$ gives (18), and in particular $\liminf_{S \to \infty} \frac{e_0(S; j_a) - S^2 e_{\mathrm{cl}}(j_a)}{S} \ge \min_\phi \Delta E(\phi; j_a)$. Choosing $\phi_*$ to be a minimizer of $\Delta E(\cdot; j_a)$ in Lemma 5 gives the matching upper bound (76), proving (17) and Theorem 1. $\square$

---

## 6. Rigorous proof of $\psi_2$ selection in $\Delta E(\phi; j_a)$ for all $j_a \in (0, 1]$

For $j_a \in (0, 1]$, $\alpha = \alpha(j_a) = \frac{4 - j_a}{2 + j_a}$ ranges over $[1, 2)$, and $\Delta E(\phi; j_a) = \frac{2 + j_a}{2}(F(\alpha, \phi) - 1)$ with $F(\alpha, \phi)$ given by (13). Because permuting $(w_0, w_1, w_2)$ permutes the three sublattices $\{1, 2, 3\}$ together with $(p_1, p_2, p_3)$ without changing the Brillouin-zone integral (13), $F(\alpha, \phi)$ is a symmetric function of $(w_0, w_1, w_2)$. Since shifting $\phi \mapsto \phi + \frac{\pi}{3}$ cyclically permutes $(w_0, w_1, w_2)$ and reflecting $\phi \mapsto -\phi$ swaps $w_1 \leftrightarrow w_2$, the function $\phi \mapsto F(\alpha, \phi)$ is even and $\frac{\pi}{3}$-periodic (hence also symmetric about $\phi = \frac{\pi}{6}$). It therefore suffices to analyze $(\alpha, \phi) \in [1, 2) \times [0, \frac{\pi}{6}]$.

### 6.1. Exact characteristic polynomial, rank-2 Gram factorization, and spectral bounds

Define the closed triangle $\Delta_{\mathrm{big}}$ and hexagon $\Delta_0$ in the plane $w_0 + w_1 + w_2 = 3$:
$$
\Delta_{\mathrm{big}} := \bigl\{(w_0, w_1, w_2) \in \mathbb{R}^3 : w_0 + w_1 + w_2 = 3,\; w_0, w_1, w_2 \le 3\bigr\}, \qquad
\Delta_0 := \bigl\{w \in \Delta_{\mathrm{big}} : w_0, w_1, w_2 \ge -1\bigr\}.
\tag{91}
$$
For every $\alpha \in [1, 2)$ and $\phi \in \mathbb{R}$, we have $w_r(\alpha, \phi) \in [1 - \alpha, 1 + \alpha] \subset (-1, 3)$, so $w(\alpha, \phi)$ lies strictly in the interior $\operatorname{int}(\Delta_0) \subset \operatorname{int}(\Delta_{\mathrm{big}})$.

**Lemma 6 (Rank-2 Gram factorization, spectral enclosure, and exact characteristic polynomial).**
1. *(Rank-2 Gram factorization on $\Delta_{\mathrm{big}}$)* *For $\mathbf{p} = (p_1, p_2, p_3) \in \mathbb{R}^3$, set $\theta_0 = 0$, $\theta_1 = \frac{p_2 + p_3}{2}$, $\theta_2 = \frac{p_3 + p_1}{2}$, $\theta_3 = \frac{p_1 + p_2}{2}$, and define the three $4 \times 2$ real matrices $V_r(\mathbf{p})$ ($r = 0, 1, 2$) with rows $(V_r)_{n, \cdot} := \sigma_{r, n}(\cos\theta_n, \sin\theta_n)$ using sign vectors $\sigma_0 = (+1, +1, -1, -1)$, $\sigma_1 = (+1, -1, +1, -1)$, and $\sigma_2 = (+1, -1, -1, +1)$. Then for every $w \in \mathbb{R}^3$ with $w_0 + w_1 + w_2 = 3$,*
$$
\widetilde{B}(\mathbf{p}; w) = \sum_{r=0}^{2} \frac{3 - w_r}{6} V_r(\mathbf{p}) V_r(\mathbf{p})^T.
\tag{92}
$$
*In particular, $\widetilde{B}(\mathbf{p}; w) \ge 0$ for every $w \in \Delta_{\mathrm{big}}$ and every $\mathbf{p} \in \mathbb{R}^3$.*
2. *(Uniform upper bound on $\Delta_0$)* *For every $w \in \Delta_0$ and every $\mathbf{p} \in \mathbb{R}^3$, $0 \le \widetilde{B}(\mathbf{p}; w) \le \frac{8}{3} I_4$. Equivalently, $Z(\mathbf{p}; w) := I_4 - \frac{3}{8}\widetilde{B}(\mathbf{p}; w)$ satisfies $0 \le Z(\mathbf{p}; w) \le I_4$.*
3. *(Exact $4 \times 4$ characteristic polynomial in $(X, Y, Z) = (\cos p_1, \cos p_2, \cos p_3)$)* *For all $\mathbf{p} \in \mathbb{R}^3$ and $w \in \mathbb{R}^3$,*
$$
\det\bigl(s I_4 - 3 Y(\mathbf{p}; w)\bigr) = s^4 + c_2 s^2 + c_1 s + c_0,
\tag{93}
$$
*where, setting $(X, Y, Z) := (\cos p_1, \cos p_2, \cos p_3)$,*
$$
\begin{aligned}
c_2 &= -\bigl(w_0^2(1 + YZ) + w_1^2(1 + ZX) + w_2^2(1 + XY)\bigr), \\
c_1 &= -2 w_0 w_1 w_2 (1 + XY + YZ + ZX), \\
c_0 &= A_0^2 + B_0^2 + D_0^2 - 2(A_0 B_0 + B_0 D_0 + D_0 A_0),
\end{aligned}
\tag{94}
$$
*with $A_0 = \frac{1}{2} w_0^2(Y + Z)$, $B_0 = \frac{1}{2} w_1^2(Z + X)$, $D_0 = \frac{1}{2} w_2^2(X + Y)$. Consequently, $\det(z I_4 - Z(\mathbf{p}; w)) = z^4 + b_3 z^3 + b_2 z^2 + b_1 z + b_0$ with*
$$
b_3 = -\frac{5}{2}, \qquad
b_2 = \frac{9600 + 64 c_2}{4096}, \qquad
b_1 = \frac{-4000 - 80 c_2 + 8 c_1}{4096}, \qquad
b_0 = \frac{625 + 25 c_2 - 5 c_1 + c_0}{4096}.
\tag{95}
$$

*Proof.* For Part 1, $\Delta_{\mathrm{big}}$ is the convex hull of the three vertices $W_0 = (-3, 3, 3)$, $W_1 = (3, -3, 3)$, $W_2 = (3, 3, -3)$, with barycentric coordinates $\frac{3 - w_r}{6}$ summing to $1$. Directly from the definitions of $\theta_n$ and (11), the six pairwise angle differences are $\theta_1 - \theta_0 = u_{01}$, $\theta_2 - \theta_0 = u_{02}$, $\theta_3 - \theta_0 = u_{03}$, $\theta_2 - \theta_1 = u_{12}$, $\theta_3 - \theta_1 = -u_{13}$, and $\theta_3 - \theta_2 = u_{23}$, so $(V_r V_r^T)_{nm} = \sigma_{r, n}\sigma_{r, m}\cos(\theta_n - \theta_m) = \sigma_{r, n}\sigma_{r, m}\cos(u_{nm}(\mathbf{p}))$ matches $\widetilde{B}(\mathbf{p}; W_r)$ identically at each vertex $W_r$. Both the three vertex identities and the affine expansion (92) across $\{w_0 + w_1 + w_2 = 3\}$ are certified entry-by-entry as exact multivariate Laurent-polynomial identities over $\mathbb{Z}$ in `verify.py` (Step A2).

For Part 2, if $w \in \Delta_0$, then $w_0 + w_1 + w_2 = 3$ and $w_r \in [-1, 3]$, so at most one coordinate $w_r$ can be negative (otherwise the remaining coordinate would exceed $3$). Therefore $|w_0| + |w_1| + |w_2| = 3 - 2\min(0, w_0, w_1, w_2) \le 5$. By Gershgorin's circle theorem applied to $Y(\mathbf{p}; w)$ (whose every row has off-diagonal entries $\frac{1}{3} w_r \cos u_{nm}$ with $r$ running over $\{0, 1, 2\}$), $\|Y(\mathbf{p}; w)\|_{\mathrm{op}} \le \frac{1}{3}(|w_0| + |w_1| + |w_2|) \le \frac{5}{3}$, giving $\widetilde{B} = I_4 - Y \le \frac{8}{3} I_4$.

For Part 3, (93)--(94) is certified identically in the $7$-variable Laurent polynomial ring $\mathbb{Z}[z_1^{\pm 1}, z_2^{\pm 1}, z_3^{\pm 1}, w_0, w_1, w_2, s]$ (where $z_\nu = e^{i p_\nu/2}$) by `verify.py` (Step A2). Since $Z = I_4 - \frac{3}{8}(I_4 - Y) = \frac{5}{8} I_4 + \frac{1}{8}(3 Y)$, substituting $s = 8 z - 5$ into (93) and dividing by $8^4 = 4096$ yields (95). $\square$

### 6.2. Concavity in $(u, v)$ and analytic elimination of the singular corner

Near $(\alpha, \phi) = (2, 0)$ (where $w_0 \to 3$), the moment series in $Z$ converges slowly because an additional line of soft modes approaches zero. We eliminate the entire singular corner $0 < u \le u_0 := \frac{1}{10}$ analytically using the joint concavity of $\mathcal{F}$ on $\Delta_{\mathrm{big}}$ and a one-dimensional certification along the non-singular boundary segment $u = u_0$.

Introduce the linear coordinates $(u, v)$ on $\{w_0 + w_1 + w_2 = 3\}$:
$$
u := \frac{w_1 + w_2}{2} = 1 - \frac{\alpha}{2}\cos(2\phi), \qquad
v := \frac{w_2 - w_1}{2} = \frac{\sqrt{3}}{2}\alpha\sin(2\phi),
\tag{96}
$$
so that $w_0 = 3 - 2u$, $w_1 = u - v$, $w_2 = u + v$, and $\Delta_{\mathrm{big}} = \{u \ge 0,\; |v| \le 3 - u\}$. Writing $\mathcal{F}(u, v) := \frac{1}{4}\int_{[0, \pi]^3}\operatorname{Tr}(\widetilde{B}(\mathbf{p}; u, v)^{1/2})\,\frac{d^3 p}{\pi^3}$, we have $\mathcal{F}(u, -v) = \mathcal{F}(u, v)$ and $F(\alpha, \phi) = \mathcal{F}(u(\alpha, \phi), v(\alpha, \phi))$. Setting $x = \alpha^2$, $c = \cos(6\phi)$, and $y = \alpha^3 c$, the symmetric functions of $(w_0, w_1, w_2)$ satisfy the exact polynomial identities (certified in `verify.py`, Step A2):
$$
x = 4(1 - u)^2 + \frac{4}{3} v^2, \qquad y = 8(1 - u)^3 - 8(1 - u) v^2, \qquad c = \frac{y}{x^{3/2}}.
\tag{97}
$$

**Lemma 7 (Concavity bound and singular corner elimination).**
1. *The function $\mathcal{F}$ is smooth and jointly concave on $\operatorname{int}(\Delta_{\mathrm{big}})$, and for all $(u, s) \in \operatorname{int}(\Delta_{\mathrm{big}})$,*
$$
0 \;\le\; -\frac{\partial^2 \mathcal{F}}{\partial v^2}(u, s) \;\le\; \frac{1}{4(3 - u - |s|)^2}.
\tag{98}
$$
2. *Set $u_0 := \frac{1}{10}$ and $v_{\max} := \frac{76}{100}$. For every $(\alpha, \phi) \in [1, 2) \times (0, \frac{\pi}{6}]$ satisfying $0 < u(\alpha, \phi) \le u_0$, we have $0 < v(\alpha, \phi) < v_{\max}$, the horizontal segment $[(u, v), (u_0, v)]$ lies in $\operatorname{int}(\Delta_0)$, and*
$$
\frac{\partial F}{\partial \phi}(\alpha, \phi) \;\ge\; \alpha\sin(2\phi)\left[\frac{\partial \mathcal{F}}{\partial u}(u_0, v) - \frac{3}{4(3 - u_0)(3 - u_0 - v)}\right].
\tag{99}
$$

*Proof.* By (92), $\widetilde{B}(\mathbf{p}; u, v) = \frac{2u}{6} V_0 V_0^T + \frac{3 - u + v}{6} V_1 V_1^T + \frac{3 - u - v}{6} V_2 V_2^T$, so $B_u := \partial_u \widetilde{B} = \frac{1}{3} V_0 V_0^T - \frac{1}{6} V_1 V_1^T - \frac{1}{6} V_2 V_2^T$ and $B_v := \partial_v \widetilde{B} = \frac{1}{6} V_1 V_1^T - \frac{1}{6} V_2 V_2^T$. Because every term $V_r V_r^T$ is positive semidefinite, on $\operatorname{int}(\Delta_{\mathrm{big}})$ we have the exact operator inequalities
$$
-\frac{1}{3 - u - |v|} \widetilde{B} \;\le\; B_u \;\le\; \frac{1}{u} \widetilde{B}, \qquad
-\frac{1}{3 - u - |v|} \widetilde{B} \;\le\; B_v \;\le\; \frac{1}{3 - u - |v|} \widetilde{B}.
\tag{100}
$$
For any $\varepsilon > 0$, define $B_\varepsilon := \widetilde{B} + \varepsilon I_4 > 0$ and $\mathcal{F}_\varepsilon(u, v) := \frac{1}{4}\int_{[0,\pi]^3}\operatorname{Tr}(B_\varepsilon^{1/2})\,\frac{d^3 p}{\pi^3}$. Using the integral representation $B_\varepsilon^{1/2} = \frac{1}{\pi}\int_0^\infty t^{-1/2} B_\varepsilon (B_\varepsilon + t I_4)^{-1}\,dt$, differentiating twice along any affine direction $B' = \xi_u B_u + \xi_v B_v$ ($B'' = 0$) gives
$$
-\frac{d^2}{dt^2}\operatorname{Tr}(B_\varepsilon^{1/2}) = \frac{2}{\pi}\int_0^\infty s_0^{1/2} \operatorname{Tr}\!\Bigl((B_\varepsilon + s_0 I_4)^{-1} B' (B_\varepsilon + s_0 I_4)^{-1} B' (B_\varepsilon + s_0 I_4)^{-1}\Bigr)\,ds_0 \;\ge\; 0,
\tag{101}
$$
proving joint concavity of $\mathcal{F}_\varepsilon$. Setting $T_\varepsilon := B_\varepsilon^{-1/2} B' B_\varepsilon^{-1/2}$ (so $\|T_\varepsilon\|_{\mathrm{op}} \le \gamma$ whenever $-\gamma \widetilde{B} \le B' \le \gamma \widetilde{B}$) and evaluating the elementary integral $\frac{2}{\pi}\int_0^\infty s_0^{1/2}(\lambda_i + s_0)^{-2}(\lambda_j + s_0)^{-1}\,ds_0 = \lambda_i^{-1/2}(\sqrt{\lambda_i} + \sqrt{\lambda_j})^{-2}$ in the eigenbasis $\{\lambda_i\}$ of $B_\varepsilon$ yields, after symmetrizing $i \leftrightarrow j$,
$$
-\frac{d^2}{dt^2}\operatorname{Tr}(B_\varepsilon^{1/2}) = \frac{1}{2}\sum_{i, j=1}^{4} \frac{\sqrt{\lambda_i \lambda_j}}{\sqrt{\lambda_i} + \sqrt{\lambda_j}} |(T_\varepsilon)_{ij}|^2 \;\le\; \frac{1}{8}\sum_{i, j=1}^{4} (\sqrt{\lambda_i} + \sqrt{\lambda_j}) |(T_\varepsilon)_{ij}|^2 = \frac{1}{4}\operatorname{Tr}(B_\varepsilon^{1/2} T_\varepsilon^2) \;\le\; \frac{1}{4}\|T_\varepsilon\|_{\mathrm{op}}^2 \operatorname{Tr}(B_\varepsilon^{1/2}),
\tag{102}
$$
where we used $4\sqrt{\lambda_i \lambda_j} \le (\sqrt{\lambda_i} + \sqrt{\lambda_j})^2$. Because (100) bounds $\|T_\varepsilon\|_{\mathrm{op}}$ uniformly in $\mathbf{p}$ and $\varepsilon > 0$ on every compact subset of $\operatorname{int}(\Delta_{\mathrm{big}})$ (and similarly for all higher derivatives via the resolvent expansion), dominated convergence as $\varepsilon \downarrow 0$ shows $\mathcal{F} \in C^\infty(\operatorname{int}(\Delta_{\mathrm{big}}))$ is jointly concave and satisfies
$$
0 \;\le\; -\frac{\partial^2 \mathcal{F}}{\partial v^2}(u, s) \;\le\; \frac{1}{4(3 - u - |s|)^2} \mathcal{F}(u, s) \;\le\; \frac{1}{4(3 - u - |s|)^2},
\tag{103}
$$
where the final inequality uses Jensen's inequality $\frac{1}{4}\operatorname{Tr}(\widetilde{B}^{1/2}) \le \bigl(\frac{1}{4}\operatorname{Tr}(\widetilde{B})\bigr)^{1/2} = 1$. This proves Part 1.

For Part 2, if $(\alpha, \phi) \in [1, 2) \times (0, \frac{\pi}{6}]$ satisfies $0 < u \le u_0 = \frac{1}{10}$, then $v > 0$ and (97) gives $\frac{4}{3} v^2 = \alpha^2 - 4(1 - u)^2 < 4 - 4(1 - u)^2 = 4 u(2 - u) \le 4 u_0(2 - u_0)$, so $v^2 < 3 u_0(2 - u_0) = \frac{57}{100} < \bigl(\frac{76}{100}\bigr)^2 = v_{\max}^2$. Along the horizontal segment $\{(t, v) : u \le t \le u_0\}$, we have $w_0 = 3 - 2t \in [\frac{28}{10}, 3)$, $w_1 = t - v \in (-\frac{76}{100}, \frac{1}{10})$, and $w_2 = t + v \in (0, \frac{86}{100})$, so the entire segment lies inside $\operatorname{int}(\Delta_0)$. By concavity of $t \mapsto \mathcal{F}(t, v)$, $\partial_u \mathcal{F}(u, v) \ge \partial_u \mathcal{F}(u_0, v)$. Meanwhile, since $\partial_v \mathcal{F}(u, 0) = 0$ by evenness in $v$, integrating (98) from $s = 0$ to $s = v$ gives
$$
0 \;\le\; -\frac{\partial \mathcal{F}}{\partial v}(u, v) = \int_0^v \Bigl(-\frac{\partial^2 \mathcal{F}}{\partial v^2}(u, s)\Bigr)\,ds \;\le\; \frac{1}{4}\int_0^v \frac{ds}{(3 - u - s)^2} = \frac{v}{4(3 - u)(3 - u - v)}.
\tag{104}
$$
By the chain rule on (96), $\partial_\phi u = \alpha\sin(2\phi)$ and $\partial_\phi v = \sqrt{3}\alpha\cos(2\phi) = \frac{3(1 - u)}{v}\alpha\sin(2\phi)$ (using $\alpha\cos(2\phi) = 2(1 - u)$). Combining this with $\partial_u \mathcal{F}(u, v) \ge \partial_u \mathcal{F}(u_0, v)$, (104), $1 - u < 1$, and $(3 - u)(3 - u - v) \ge (3 - u_0)(3 - u_0 - v)$ yields (99). $\square$

### 6.3. Exact $M = 38$, $K = 10$ Chebyshev moment series and telescoping tail bounds

For every $w \in \operatorname{int}(\Delta_0)$, Lemma 6 gives $0 \le Z(\mathbf{p}; w) \le I_4$ and $\widetilde{B}(\mathbf{p}; w) = \frac{8}{3}(I_4 - Z(\mathbf{p}; w))$. Define the binomial coefficients
$$
a_m := \frac{1}{2^{2m - 1} m}\binom{2m - 2}{m - 1} \quad (m \ge 1), \qquad
c_k := \frac{1}{4^k}\binom{2k}{k} \quad (k \ge 0),
\tag{105}
$$
and the spectral moments $\mu_m(w) := \frac{1}{4}\int_{[0, \pi]^3}\operatorname{Tr}(Z(\mathbf{p}; w)^m)\,\frac{d^3 p}{\pi^3}$ ($m \ge 0$). Note the exact identities $a_m = c_{m - 1} - c_m$ and $m a_m = \frac{1}{2} c_{m - 1}$ for all $m \ge 1$ (certified for $m \le 38$ in `verify.py`, Step A3); in particular, since $c_k$ is decreasing in $k$, $m a_m \le \frac{1}{2} c_M$ for all $m \ge M + 1$. Because $\sqrt{1 - z} = 1 - \sum_{m=1}^\infty a_m z^m$ for all $z \in [0, 1]$, monotone convergence gives, for any truncation order $M \ge 1$,
$$
F(\alpha, \phi) = \sqrt{\frac{8}{3}} - S_M(\alpha, \phi) - R_M(\alpha, \phi), \qquad
S_M := \sqrt{\frac{8}{3}}\sum_{m=1}^{M} a_m \mu_m, \qquad
R_M := \sqrt{\frac{8}{3}}\sum_{m = M + 1}^{\infty} a_m \mu_m.
\tag{106}
$$
Because $\det \widetilde{B}(\mathbf{p}; w) > 0$ for a.e. $\mathbf{p} \in [0, \pi]^3$, every eigenvalue of $Z(\mathbf{p}; w)$ lies in $[0, 1)$ a.e., so $Z(\mathbf{p}; w)^m \to 0$ a.e. and $\lim_{m \to \infty} \mu_m(w) = 0$ by dominated convergence.

**Lemma 8 (Exact Chebyshev reconstruction and telescoping derivative tail bounds).**
1. *(Exact quadrature and 2D Chebyshev reconstruction for $M = 38$)* *For every $1 \le m \le 38$, $\operatorname{Tr}(Z(\mathbf{p}; w)^m)$ is a polynomial in $(X, Y, Z) = (\cos p_1, \cos p_2, \cos p_3)$ of degree at most $\lfloor m/2 \rfloor \le 19$ in each variable separately. Consequently, the $3$D $K = 10$ Gauss--Chebyshev quadrature (exact on polynomials of degree $\le 2K - 1 = 19$ in each variable) evaluates $\mu_1, \dots, \mu_{38}$ identically. Moreover, $S_{38}, \mu_{38}, \mu_{37}$ have the exact finite Chebyshev expansion*
$$
P(\alpha, \phi) = \sum_{j = 0}^{12} \alpha^{j \bmod 2} h_j(\alpha^2) T_j\bigl(\cos(6\phi)\bigr), \qquad \deg_{\alpha^2}(h_j) \le 19,
\tag{107}
$$
*so $20 \times 13 = 260$-node 2D Chebyshev interpolation reconstructs $S_{38}, \mu_{38}, \mu_{37}$ identically.*
2. *(First-derivative tail lower bound)* *Let $\partial$ be any directional derivative in $w \in \operatorname{int}(\Delta_0)$ satisfying $\partial \widetilde{B}(\mathbf{p}; w) \ge -\gamma \widetilde{B}(\mathbf{p}; w)$ for some scalar $\gamma > 0$ independent of $\mathbf{p}$. Then*
$$
\partial(-R_M) \;\ge\; -\sqrt{\frac{2}{3}} \, \gamma \, c_M \, \mu_M.
\tag{108}
$$
3. *(Second $\phi$-derivative tail bounds)* *At any $(\alpha, \phi)$ with $w(\alpha, \phi) \in \operatorname{int}(\Delta_0)$, set $d_0 := \min_{r \in \{0, 1, 2\}}(3 - w_r) > 0$ and $\gamma_\phi := \max_{r \in \{0, 1, 2\}} \frac{2\alpha|\sin(2\phi + 2\pi r/3)|}{3 - w_r}$. Then*
$$
\partial_\phi^2(-R_M) \;\le\; 2\sqrt{\frac{8}{3}}\,\Bigl(\frac{2}{d_0} - 1\Bigr)_+ c_M \, \mu_M,
\tag{109}
$$
*and*
$$
\partial_\phi^2(-R_M) \;\ge\; -\sqrt{\frac{8}{3}}\Bigl[2 c_M \mu_M + \gamma_\phi^2 c_M \bigl(M(\mu_{M - 1} - \mu_M) + 2 \mu_M\bigr)\Bigr].
\tag{110}
$$

*Proof.* For Part 1, by (94)--(95), the coefficients $(b_3, b_2, b_1, b_0)$ of $\det(z I_4 - Z)$ have weights $(1, 2, 3, 4)$ in Newton's identities for $\operatorname{Tr}(Z^m)$ and individual degrees $(0, 1, 1, 2)$ in each of $X, Y, Z$ separately; hence $\deg_X(\operatorname{Tr}(Z^m)) \le \lfloor m/2 \rfloor \le 19$ for $m \le 38$, so $K = 10$ Gauss--Chebyshev quadrature integrates $\mu_m$ identically (using $(X, Y, Z) \mapsto (-X, -Y, -Z)$ symmetry to halve the $10^3$ grid to $500$ nodes). Likewise, $(b_3, b_2, b_1, b_0)$ have degrees $(0, 2, 3, 4)$ in $(w_0, w_1, w_2)$, so each $S_3$-symmetric moment $\mu_m$ ($m \le 38$) is a polynomial in $(e_2, e_3) = (3 - \frac{3}{4}\alpha^2,\, 1 - \frac{3}{4}\alpha^2 + \frac{1}{4}\alpha^3 c)$ of weighted degree at most $m$. Expanding $e_3^q$ in Chebyshev polynomials $T_j(c)$ ($c = \cos(6\phi)$) yields $j \le \lfloor 38/3 \rfloor = 12$, parity $\alpha^{j \bmod 2}$, and degree in $\alpha^2$ at most $\lfloor 38/2 \rfloor = 19$, giving (107).

For Parts 2 and 3, to justify term-by-term differentiation cleanly despite the zero modes of $\widetilde{B}$, replace $Z$ by $Z_\varepsilon := (1 - \varepsilon) Z$ for $\varepsilon \in (0, 1)$ (so $I_4 - Z_\varepsilon = \varepsilon I_4 + (1 - \varepsilon)\frac{3}{8}\widetilde{B} \ge \varepsilon I_4 > 0$). The power series $\sqrt{\frac{8}{3}}(1 - \sum_{m=1}^\infty a_m (1 - \varepsilon)^m \mu_m)$ converges uniformly with all derivatives on compact subsets of $\operatorname{int}(\Delta_0)$ to $\frac{1}{4}\int \operatorname{Tr}((\frac{8}{3}\varepsilon I_4 + (1 - \varepsilon)\widetilde{B})^{1/2})\,\frac{d^3 p}{\pi^3}$, whose first and second derivatives converge to those of $\mathcal{F}$ as $\varepsilon \downarrow 0$ by the uniform resolvent domination in Lemma 7(1). Thus it suffices to bound the tail sums for $Z_\varepsilon$ uniformly in $\varepsilon \in (0, 1)$ (which simply inserts $(1 - \varepsilon)^m \le 1$) and let $\varepsilon \downarrow 0$; we write the algebra directly at $\varepsilon = 0$ (all steps remain identical with $(1 - \varepsilon)^m$).

For Part 2, since $\partial Z = -\frac{3}{8} \partial \widetilde{B}$ and $\partial \widetilde{B} \ge -\gamma \widetilde{B} = -\frac{8}{3}\gamma(I_4 - Z)$, we have $-\partial Z = \frac{3}{8}\partial \widetilde{B} \ge -\gamma(I_4 - Z)$. Using $Z^{m-1} \ge 0$, $m a_m \le \frac{1}{2} c_M$, and $\sum_{m=M+1}^\infty (\mu_{m-1} - \mu_m) = \mu_M$,
$$
\partial(-R_M) = \sqrt{\frac{8}{3}}\sum_{m=M+1}^{\infty} (m a_m)\cdot \frac{1}{4}\int_{[0,\pi]^3}\operatorname{Tr}\bigl(Z^{m-1}(-\partial Z)\bigr)\,\frac{d^3 p}{\pi^3} \;\ge\; -\sqrt{\frac{8}{3}}\,\gamma \cdot \frac{1}{2} c_M \sum_{m=M+1}^{\infty}(\mu_{m-1} - \mu_m) = -\sqrt{\frac{2}{3}}\,\gamma\, c_M \mu_M.
\tag{111}
$$

For Part 3, differentiating $\operatorname{Tr}(Z^m)$ twice with respect to $\phi$ yields
$$
\partial_\phi^2(-R_M) = -\sqrt{\frac{8}{3}}\sum_{m=M+1}^{\infty} (m a_m)\cdot \frac{1}{4}\int_{[0,\pi]^3}\Bigl[\operatorname{Tr}\bigl(Z^{m-1} Z_{\phi\phi}\bigr) + \sum_{j=0}^{m-2}\operatorname{Tr}\bigl(Z^j Z_\phi Z^{m-2-j} Z_\phi\bigr)\Bigr]\frac{d^3 p}{\pi^3}.
\tag{112}
$$
From (9) and (92), $\partial_\phi^2 w_r = -4(w_r - 1)$, so $B_{\phi\phi} = 4\sum_{r=0}^2 \frac{w_r - 1}{6} V_r V_r^T = 4(B_0 - \widetilde{B})$, where $B_0 := \frac{1}{3}\sum_{r=0}^2 V_r V_r^T \ge 0$; hence $-Z_{\phi\phi} = \frac{3}{8} B_{\phi\phi} = \frac{3}{2}(B_0 - \widetilde{B})$. For the upper bound (109), each quadratic term $\operatorname{Tr}(Z^j Z_\phi Z^{m-2-j} Z_\phi) = \|Z^{j/2} Z_\phi Z^{(m-2-j)/2}\|_F^2 \ge 0$ enters (112) with a minus sign and can be dropped. Since $\widetilde{B} \ge \frac{d_0}{6}\sum_r V_r V_r^T = \frac{d_0}{2} B_0$, we have $B_0 - \widetilde{B} \le (\frac{2}{d_0} - 1)_+ \widetilde{B} = \frac{8}{3}(\frac{2}{d_0} - 1)_+(I_4 - Z)$, so $-Z_{\phi\phi} \le 4(\frac{2}{d_0} - 1)_+(I_4 - Z)$. Substituting into (112) and telescoping with $m a_m \le \frac{1}{2} c_M$ gives (109).

For the lower bound (110), $B_0 \ge 0$ gives $-Z_{\phi\phi} \ge -\frac{3}{2}\widetilde{B} = -4(I_4 - Z)$, whose contribution to (112) is at least $-\sqrt{\frac{8}{3}} \cdot 4 \cdot \frac{1}{2} c_M \mu_M = -2\sqrt{\frac{8}{3}} c_M \mu_M$. For the quadratic term in (112), note that $B_\phi = \sum_{r=0}^2 \frac{2\alpha\sin(2\phi + 2\pi r/3)}{6} V_r V_r^T$ satisfies $-\gamma_\phi \widetilde{B} \le B_\phi \le \gamma_\phi \widetilde{B}$, so $B_\phi = \widetilde{B}^{1/2} T \widetilde{B}^{1/2}$ with $\|T\|_{\mathrm{op}} \le \gamma_\phi$, and therefore $Z_\phi = -\frac{3}{8} B_\phi = -(I_4 - Z)^{1/2} T (I_4 - Z)^{1/2}$. In the eigenbasis of $Z$ with eigenvalues $x_a \in [0, 1]$,
$$
Q_m := \sum_{j=0}^{m-2}\operatorname{Tr}\bigl(Z^j Z_\phi Z^{m-2-j} Z_\phi\bigr) = \sum_{a, b=1}^{4} |T_{ab}|^2 (1 - x_a)(1 - x_b)\sum_{j=0}^{m-2} x_a^j x_b^{m-2-j}.
\tag{113}
$$
For any $0 \le y \le x \le 1$, writing $1 - y = (1 - x) + (x - y)$ gives
$$
(1 - x)(1 - y)\sum_{j=0}^{m-2} x^j y^{m-2-j} = (1 - x)^2 \sum_{j=0}^{m-2} x^j y^{m-2-j} + (1 - x)(x^{m-1} - y^{m-1}) \;\le\; (m - 1) x^{m-2}(1 - x)^2 + x^{m-1}(1 - x) =: f_m(x).
\tag{114}
$$
Hence for all $x_a, x_b \in [0, 1]$, the factor in (113) is at most $f_m(x_a) + f_m(x_b)$. Summing against $|T_{ab}|^2$ and using $\sum_b |T_{ab}|^2 = (T^2)_{aa} \le \gamma_\phi^2$ yields $Q_m \le 2 \gamma_\phi^2 \operatorname{Tr}(f_m(Z))$. Since for every $x \in [0, 1)$
$$
\sum_{m=M+1}^{\infty} f_m(x) = (1 - x)^2 \frac{d}{dx}\Bigl(\frac{x^M}{1 - x}\Bigr) + \sum_{m=M+1}^{\infty} x^{m-1}(1 - x) = M x^{M-1}(1 - x) + 2 x^M,
\tag{115}
$$
multiplying $2 \gamma_\phi^2 \operatorname{Tr}(f_m(Z))$ by $m a_m \le \frac{1}{2} c_M$, summing over $m \ge M + 1$, and integrating over $\mathbf{p}$ yields $-\sqrt{\frac{8}{3}}\gamma_\phi^2 c_M(M(\mu_{M-1} - \mu_M) + 2 \mu_M)$, proving (110). (Under the $Z_\varepsilon = (1 - \varepsilon) Z$ regularization, $I_4 - Z_\varepsilon = \varepsilon I_4 + (1 - \varepsilon)\frac{3}{8}\widetilde{B} \ge (1 - \varepsilon)\frac{3}{8}\widetilde{B}$ preserves $\|T_\varepsilon\|_{\mathrm{op}} \le \gamma_\phi$ uniformly in $\varepsilon \in (0, 1)$, and the summed tail $M x_\varepsilon^{M-1}(1 - x_\varepsilon) + 2 x_\varepsilon^M \le M + 2$ passes to $M(\mu_{M-1} - \mu_M) + 2\mu_M$ as $\varepsilon \downarrow 0$ by dominated convergence.) $\square$

### 6.4. Proof of Theorem 2 and Corollary 1

Set $M = 38$, $K = 10$, $u_0 = \frac{1}{10}$, $v_{\max} = \frac{76}{100}$, $p_1 = \frac{7}{100}$, and $p_2 = \frac{42}{100}$. In `verify.py` (Steps A3--A4), the exact 192-bit `flint.arb` enclosures of the polynomial coefficients of $S_{38}, \mu_{38}, \mu_{37}$ are reconstructed via Lemma 8(1) and cross-checked at an off-grid rational point against $K = 12$ to within $10^{-30}$. Combining Lemmas 7 and 8, `verify.py` (Step A4) certifies the following four inequalities across all $(\alpha, \phi) \in [1, 2] \times [0, \frac{\pi}{6}]$ using 339 interval subdivisions (note that while Theorem 2 requires only $\alpha \in [1, 2)$ where $w(\alpha, \phi) \in \operatorname{int}(\Delta_0)$, evaluating the interval checks on the closed rectangle $[1, 2] \times [0, \frac{\pi}{6}]$ is sound because Lemma 6(2) holds on closed $\Delta_0$ and every evaluated box outside the corner $u < u_0$ satisfies $3 - w_r > 0$ strictly):

1. **Corner 1D boundary ($u = u_0 = \frac{1}{10}$, $v \in [0, v_{\max}]$, 21 leaves):** For every $v \in [0, \frac{76}{100}]$, $(u_0, v) \in \operatorname{int}(\Delta_0)$ (since $u_0 - v_{\max} = -\frac{66}{100} > -1$ and $u_0 + v_{\max} = \frac{86}{100} < 3$), and $B_u \ge -\frac{1}{3 - u_0 - v} \widetilde{B}$ by (100). Applying (108) certifies
$$
\frac{\partial \mathcal{F}}{\partial u}(u_0, v) - \frac{3}{4(3 - u_0)(3 - u_0 - v)} \;>\; \frac{1}{50} \qquad \forall v \in [0, v_{\max}].
\tag{116}
$$
By Lemma 7(2) and $\alpha \ge 1$, every point $(\alpha, \phi) \in [1, 2) \times (0, \frac{\pi}{6}]$ in the corner $0 < u(\alpha, \phi) \le u_0$ obeys $\partial_\phi F(\alpha, \phi) > \frac{1}{50}\sin(2\phi)$. Moreover, $u(\alpha, p_2) \ge 1 - \cos(2 p_2) > u_0$ (certified in Step A4), so the corner lies strictly inside $\phi < p_2$.

2. **Zone A ($\phi \in [0, p_1]$ outside the corner, 212 leaves):** Applying (110) certifies $\partial_\phi^2 F(\alpha, \phi) > \frac{1}{100}$ on every $(\alpha, \phi) \in [1, 2] \times [0, p_1]$ with $u(\alpha, \phi) \ge u_0$.

3. **Zone B ($\phi \in [p_1, p_2]$ outside the corner, 84 leaves):** On $[0, \frac{\pi}{6}]$, $\sin(2\phi) \ge 0$ and $\sin(2\phi + \frac{2\pi}{3}) \ge 0$, while $\sin(2\phi + \frac{4\pi}{3}) = -\sin(2\phi + \frac{\pi}{3}) < 0$, so $B_\phi \ge -\frac{2\alpha\sin(2\phi + \pi/3)}{3 - w_2} \widetilde{B}$. Applying (108) certifies $\partial_\phi F(\alpha, \phi) > \frac{1}{1000}$ on every $(\alpha, \phi) \in [1, 2] \times [p_1, p_2]$ with $u(\alpha, \phi) \ge u_0$.

4. **Zone C ($\phi \in [p_2, \frac{\pi}{6}]$, 22 leaves):** Applying (109) certifies $\partial_\phi^2 F(\alpha, \phi) < -\frac{1}{100}$ on all of $[1, 2] \times [p_2, \frac{\pi}{6}]$.

We now synthesize these four regions for any fixed $\alpha \in [1, 2)$ (i.e. $j_a \in (0, 1]$). Because $u(\alpha, \phi) = 1 - \frac{\alpha}{2}\cos(2\phi)$ is strictly increasing in $\phi \in [0, \frac{\pi}{6}]$, the corner $\{\phi \in [0, \frac{\pi}{6}] : u(\alpha, \phi) \le u_0\}$ is either empty (if $1 - \frac{\alpha}{2} > u_0$) or a closed interval $[0, \phi_*(\alpha)]$ with $\phi_*(\alpha) < p_2$.
- On $[0, p_1]$, $\cos(2\phi) \ge \cos(2 p_1) > \frac{3}{4}$ (Step A4), so $\sin(2\phi) \ge \frac{3}{2}\phi$. Inside the corner, $\partial_\phi F(\alpha, \phi) > \frac{1}{50}\sin(2\phi) \ge \frac{3}{100}\phi > \frac{1}{100}\phi$. If the corner is empty, $\partial_\phi F(\alpha, 0) = 0$ and Zone A give $\partial_\phi F(\alpha, \phi) = \int_0^\phi \partial_\phi^2 F(\alpha, s)\,ds > \frac{1}{100}\phi$. If $0 \le \phi_*(\alpha) < p_1$, then for $\phi \in [\phi_*(\alpha), p_1]$ integrating Zone A from $\phi_*(\alpha)$ gives $\partial_\phi F(\alpha, \phi) > \frac{3}{100}\phi_*(\alpha) + \frac{1}{100}(\phi - \phi_*(\alpha)) \ge \frac{1}{100}\phi$. Thus $\partial_\phi F(\alpha, \phi) > \frac{1}{100}\phi > 0$ for all $\phi \in (0, p_1]$.
- On $[p_1, p_2]$, either $\phi \le \phi_*(\alpha)$ (so $\partial_\phi F(\alpha, \phi) > \frac{1}{50}\sin(2 p_1) \ge \frac{3}{100} p_1 = \frac{21}{10000} > \frac{1}{1000}$) or $\phi > \phi_*(\alpha)$ (Zone B, $\partial_\phi F(\alpha, \phi) > \frac{1}{1000}$); hence $\partial_\phi F(\alpha, \phi) > \frac{1}{1000} > 0$ on $[p_1, p_2]$.
- On $[p_2, \frac{\pi}{6})$, symmetry about $\frac{\pi}{6}$ gives $\partial_\phi F(\alpha, \frac{\pi}{6}) = 0$, and integrating Zone C backwards gives $\partial_\phi F(\alpha, \phi) = -\int_\phi^{\pi/6} \partial_\phi^2 F(\alpha, s)\,ds > \frac{1}{100}(\frac{\pi}{6} - \phi) > 0$.

Therefore $\partial_\phi F(\alpha, \phi) > 0$ for every $\phi \in (0, \frac{\pi}{6})$, so $F(\alpha, \cdot)$ is strictly increasing on $[0, \frac{\pi}{6}]$. Finally, for $\phi \in [0, p_1]$, integrating $\partial_\phi F(\alpha, t) \ge \frac{1}{100} t$ and using $|\sin(3\phi)| \le 3\phi$ gives
$$
F(\alpha, \phi) - F(\alpha, 0) \;\ge\; \frac{1}{200}\phi^2 \;\ge\; \frac{1}{1800}\sin^2(3\phi) \;>\; \frac{1}{50000}\sin^2(3\phi),
\tag{117}
$$
while for $\phi \in [p_1, \frac{\pi}{6}]$, monotonicity and $\sin^2(3\phi) \le 1$ give $F(\alpha, \phi) - F(\alpha, 0) \ge F(\alpha, p_1) - F(\alpha, 0) \ge \frac{p_1^2}{200} = \frac{49}{2000000} > \frac{1}{50000}\sin^2(3\phi)$. By evenness and $\frac{\pi}{3}$-periodicity, this holds for all $\phi \in \mathbb{R}$. Multiplying by $\frac{2 + j_a}{2} > 1$ yields (19), proving Theorem 2. Corollary 1 follows immediately by combining Theorems 1 and 2. $\square$

---

## 7. Proof of Theorem 3 (mesoscopic quantum order by disorder)

Fix $j_a \in (0, 1]$, and let $\omega_{L, S}$ be any choice of ground states of $H_L^{(S)}(j_a)$ ($L \ge 2$). For $S \ge S_1(j_a)$, set $\ell_0 := \lfloor S^{1/5} \rfloor \ge 16$ and $\ell := 2\ell_0 + 2 \in [\lfloor S^{1/5}\rfloor, 3\lfloor S^{1/5}\rfloor]$; then the interior sub-box $B_{\mathrm{int}}$ of $B_\ell(\mathbf{0})$ has side length $2\ell_0$ and $|B_{\mathrm{int}}| = 128 \ell_0^3$. For any observable $A$ supported on $B_\ell(\mathbf{0})$ (with translates $A_{\mathbf{R}_0}$), write $\overline{\omega}_{L, S}(A) := \frac{1}{|F_L|}\sum_{\mathbf{R}_0 \in F_L} \omega_{L, S}(A_{\mathbf{R}_0})$.

**Step 1: Concentration of the commuting pair $(U, V)$ on the six $\psi_2$ angles.** By Lemma 1(4), Lemma 4, and Theorem 2 ($g_{\min}(j_a) = g(0; j_a)$ and $g(\phi_k; j_a) - g(0; j_a) \ge \kappa_0 \sin^2(3\phi_k)$ with $\kappa_0 := \frac{1}{50000}$), for every $L \ge \ell + 1$,
$$
\frac{\omega_{L, S}(H_L^{\mathrm{pos}})}{N_S S} \;\ge\; \overline{\omega}_{L, S}\!\Bigl(\frac{H_{B_\ell}^{\mathrm{pos}}}{|B_\ell| S}\Bigr) \;\ge\; g(0; j_a) + \frac{\kappa_0}{2}\overline{\omega}_{L, S}\!\Bigl(\sum_{k=1}^K \sin^2(3\phi_k)\chi_k^2\Bigr) + c_0(j_a) S^{1/2}\overline{\omega}_{L, S}(\chi_0^2) - C_{\mathrm{lb}}(j_a) S^{-1/10}.
\tag{118}
$$
By Theorems 1 and 2, $\lim_{L \to \infty} \frac{\omega_{L, S}(H_L^{\mathrm{pos}})}{N_S S} = g(0; j_a) + \varepsilon_S$ with $\varepsilon_S \to 0$ as $S \to \infty$. Setting $\delta_S := \varepsilon_S + C_{\mathrm{lb}}(j_a) S^{-1/10} \to 0$, taking $\limsup_{L \to \infty}$ in (118) gives
$$
\limsup_{L \to \infty}\overline{\omega}_{L, S}\!\Bigl(\frac{H_{B_\ell}^{\mathrm{pos}}}{|B_\ell| S}\Bigr) \le g(0; j_a) + \varepsilon_S, \qquad
\limsup_{L \to \infty}\overline{\omega}_{L, S}(\chi_0^2) \le \frac{\delta_S}{c_0(j_a) S^{1/2}}, \qquad
\limsup_{L \to \infty}\overline{\omega}_{L, S}\!\Bigl(\sum_{k=1}^K \sin^2(3\phi_k)\chi_k^2\Bigr) \le \frac{2\delta_S}{\kappa_0}.
\tag{119}
$$

Next, we bound $\overline{\omega}_{L, S}(|U^2 + V^2 - I|)$. By operator convexity of $A \mapsto A^2$ on commuting site averages,
$$
(\bar{m}_{\mathrm{int}}^x)^2 + (\bar{m}_{\mathrm{int}}^y)^2 \;\le\; \frac{1}{|B_{\mathrm{int}}| S^2}\sum_{i \in B_{\mathrm{int}}}\bigl((S_i^x)^2 + (S_i^y)^2\bigr) \;\le\; \Bigl(1 + \frac{1}{S}\Bigr) I.
\tag{120}
$$
Applying the same operator inequality as (40) in the reverse direction with $\varepsilon_1 = S^{-1/2}$ and invoking Lemma 2(2) yields
$$
U^2 + V^2 - I \;\le\; \Bigl(\frac{1}{S} + S^{-1/2}\Bigr) I + \frac{(1 + 2 S^{1/2}) C_0}{\lambda_{\mathrm{gap}}(j_a)|B_{\mathrm{int}}| S^2} H_{B_\ell}^{\mathrm{pos}}.
\tag{121}
$$
Because $[U, V] = 0$ and $0 \le U^2 + V^2 \le 2 I$, the scalar identity $|r^2 - 1| = (r^2 - 1) + 2(1 - r^2)_+$ together with the pointwise bound $(1 - r^2)_+ \le \chi_0(u, v)^2 + 2\eta$ on $\{r^2 \le 2\}$ (since $\chi_0 = 1$ for $r^2 \le 1 - 2\eta$) gives the exact operator inequality
$$
0 \;\le\; |U^2 + V^2 - I| \;\le\; (U^2 + V^2 - I) + 2\chi_0(U, V)^2 + 4\eta I.
\tag{122}
$$
Taking $\overline{\omega}_{L, S}$ of (121)--(122) and using (119) shows $\lim_{S \to \infty}\limsup_{L \to \infty}\overline{\omega}_{L, S}(|U^2 + V^2 - I|) = 0$ (and hence also $\overline{\omega}_{L, S}(U^2 + V^2) \to 1$).

Set $W := U + i V$. On $\{u^2 + v^2 \le 2\}$, writing $u + iv = r e^{i\theta}$ ($r \le \sqrt{2}$), we have $|1 - \operatorname{Re}((u + iv)^6)| \le |1 - r^6| + r^6(1 - \cos(6\theta)) \le 7 |r^2 - 1| + 16\sin^2(3\theta)$. On $\operatorname{supp}(\chi_k)$ ($k \ge 1$), $|\theta - \phi_k| \le \frac{3}{4}\delta$ implies $\sin^2(3\theta) \le 2\sin^2(3\phi_k) + 11\delta^2$, while $\sin^2(3\theta) \le 1$ on $\operatorname{supp}(\chi_0)$. Multiplying by $\chi_0^2 + \sum_{k=1}^K \chi_k^2 = 1$ gives
$$
\bigl|I - \operatorname{Re}(W^6)\bigr| \;\le\; 7 |U^2 + V^2 - I| + 16\chi_0^2 + 32\sum_{k=1}^K \sin^2(3\phi_k)\chi_k^2 + 176\delta^2 I,
\tag{123}
$$
and therefore, by (119) and (122),
$$
\lim_{S \to \infty}\limsup_{L \to \infty}\overline{\omega}_{L, S}\bigl(|I - \operatorname{Re}(W^6)|\bigr) = 0, \qquad
\lim_{S \to \infty}\liminf_{L \to \infty}\overline{\omega}_{L, S}\bigl(\operatorname{Re}(W^6)\bigr) = 1.
\tag{124}
$$

**Step 2: Local spin locking to $(U, V)$ across $B_{\mathrm{int}}$.** For every site $i \in B_{\mathrm{int}}$, set $m_i := \frac{1}{S} S_i^+ = \frac{1}{S}(S_i^x + i S_i^y)$. Since $\bigl\|\bigl[\frac{S_i^x}{S} - U,\, \frac{S_i^y}{S} - V\bigr]\bigr\|_{\mathrm{op}} \le \frac{1}{S} + \frac{1}{|B_1| S} + \frac{1}{|B_2| S} \le \frac{3}{S}$, we have
$$
(m_i - W)^\dagger (m_i - W) \;\le\; \Bigl(\frac{S_i^x}{S} - U\Bigr)^2 + \Bigl(\frac{S_i^y}{S} - V\Bigr)^2 + \frac{3}{S} I.
\tag{125}
$$
Averaging over $i \in B_{\mathrm{int}}$ and applying $(a - b)^2 \le 2(a - c)^2 + 2(c - b)^2$ together with Lemma 2(1)--(2) gives
$$
\frac{1}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}}\Bigl[\Bigl(\frac{S_i^x}{S} - U\Bigr)^2 + \Bigl(\frac{S_i^y}{S} - V\Bigr)^2\Bigr] \;\le\; \frac{2(C_P \ell^2 + C_0)}{\lambda_{\mathrm{gap}}(j_a)|B_{\mathrm{int}}| S^2} H_{B_\ell}^{\mathrm{pos}}.
\tag{126}
$$
By (119) and $\ell^2 / S \le 10 S^{-3/5}$,
$$
\limsup_{L \to \infty}\frac{1}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}}\overline{\omega}_{L, S}\bigl((m_i - W)^\dagger(m_i - W)\bigr) \;\le\; C_7(j_a) S^{-3/5} \;\xrightarrow{S \to \infty}\; 0.
\tag{127}
$$

**Step 3: Proof of (21), (22), and (23).** For any non-empty subset $\Lambda \subset B_{\mathrm{int}}$, set $M_\Lambda := \frac{1}{S}\Phi_\Lambda = \frac{1}{|\Lambda|}\sum_{i \in \Lambda} m_i$. Then $\|M_\Lambda\|_{\mathrm{op}} \le 2$, $\|W\|_{\mathrm{op}} \le \sqrt{2} < 2$, and $\|[m_i, W]\|_{\mathrm{op}} \le \frac{2}{|B_1| S}$, so $\|[M_\Lambda, W^q]\|_{\mathrm{op}} \le q 2^q / (|B_1| S)$ for $q \le 5$. Telescoping $M_\Lambda^6 - W^6 = \sum_{p=0}^5 \bigl(M_\Lambda^p W^{5-p}(M_\Lambda - W) + M_\Lambda^p [M_\Lambda, W^{5-p}]\bigr)$ and applying Cauchy--Schwarz together with operator convexity $(M_\Lambda - W)^\dagger(M_\Lambda - W) \le \frac{1}{|\Lambda|}\sum_{i \in \Lambda}(m_i - W)^\dagger(m_i - W)$ gives, in every state $\omega$,
$$
\Bigl|\omega\Bigl(\frac{\mathcal{O}_\Lambda}{S^6} - \operatorname{Re}(W^6)\Bigr)\Bigr| \;\le\; \bigl|\omega(M_\Lambda^6 - W^6)\bigr| \;\le\; 192 \left(\frac{1}{|\Lambda|}\sum_{i \in \Lambda}\omega\bigl((m_i - W)^\dagger(m_i - W)\bigr)\right)^{1/2} + \frac{1600}{|B_1| S}.
\tag{128}
$$

- *Proof of (21):* Fix any $1 \le \ell'(S) \le \ell_0$, and let $T := \{\mathbf{s} \in F : \mathbf{s} + [0, \ell')^3 \subset [1, 1 + 2\ell_0)^3\}$. Since $2\ell_0 - \ell' \ge \ell_0$, we have $|T| \ge 4\ell_0^3$. Every site $i \in B_{\mathrm{int}}$ belongs to at most $4(\ell')^3$ boxes $B_{\ell'}(\mathbf{s})$ ($\mathbf{s} \in T$), so the multiplicity weight of each $i \in B_{\mathrm{int}}$ in $\frac{1}{|T|}\sum_{\mathbf{s} \in T}\frac{1}{|B_{\ell'}|}\sum_{i \in B_{\ell'}(\mathbf{s})}$ is at most $\frac{4(\ell')^3}{4\ell_0^3 \cdot 16(\ell')^3} = \frac{8}{|B_{\mathrm{int}}|}$. By translation invariance of the $\mathbf{R}_0 \in F_L$ average on $\mathcal{P}_L$, averaging (128) over $\mathbf{s} \in T$ and $\mathbf{R}_0 \in F_L$ and applying Jensen's inequality gives
$$
\Bigl|\frac{1}{|F_L|}\sum_{\mathbf{R}_0 \in F_L}\frac{\omega_{L, S}(\mathcal{O}_{B_{\ell'}(\mathbf{R}_0)})}{S^6} - \overline{\omega}_{L, S}\bigl(\operatorname{Re}(W^6)\bigr)\Bigr| \;\le\; 192\left(\frac{8}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}}\overline{\omega}_{L, S}\bigl((m_i - W)^\dagger(m_i - W)\bigr)\right)^{1/2} + \frac{1600}{|B_1| S}.
\tag{129}
$$
Combining (124), (127), and (129) proves (21) (note $\mathcal{O}_{B_{\ell'}} / S^6 \le (1 + \frac{1}{2S})^6$, so the $\limsup$ is at most $1$ as well).

- *Proof of (22):* Taking $\Lambda = \{i\}$ and averaging (128) over $i \in B_{\mathrm{int}}$ and $\mathbf{R}_0 \in F_L$ yields the single-site limit in (22). For tetrahedra, all $4(2\ell_0)^3$ up-tetrahedra $t_{\mathrm{up}}(\mathbf{R})$ with $\mathbf{R} \in F_{\mathrm{int}}$ lie inside $B_{\mathrm{int}}$ (covering every site once), and at least $4(2\ell_0 - 1)^3 \ge \frac{1}{2}|F_{\mathrm{int}}|$ down-tetrahedra $t_{\mathrm{dn}}(\mathbf{R})$ lie inside $B_{\mathrm{int}}$ (covering every site at most once, weight $\le \frac{2}{|B_{\mathrm{int}}|}$); averaging (128) over each family and combining with (124) and (127) yields the single-tetrahedron limit in (22).

- *Proof of (23):* Fix any $\mathbf{d} = \mathbf{d}(S) \in F$ with $\|\mathbf{d}\|_\infty < \ell'(S) \le \ell_0$ and $n, m \in \{0, 1, 2, 3\}$. The set $P(\mathbf{d}) := \{\mathbf{R} \in F_{\mathrm{int}} : \mathbf{R} + \mathbf{d} \in F_{\mathrm{int}}\}$ contains a cube of side at least $2\ell_0 - \|\mathbf{d}\|_\infty > \ell_0$, so $|P(\mathbf{d})| \ge 4\ell_0^3 = \frac{1}{32}|B_{\mathrm{int}}|$. For $i = (\mathbf{R}, n)$ and $j = (\mathbf{R} + \mathbf{d}, m)$, writing $\frac{S_i^x S_j^x + S_i^y S_j^y}{S^2} - (U^2 + V^2) = (\frac{S_i^x}{S} - U)\frac{S_j^x}{S} + U(\frac{S_j^x}{S} - U) + (\frac{S_i^y}{S} - V)\frac{S_j^y}{S} + V(\frac{S_j^y}{S} - V)$ and applying Cauchy--Schwarz with $\|S_j^a/S\|_{\mathrm{op}}, \|U\|_{\mathrm{op}}, \|V\|_{\mathrm{op}} \le 1$, averaging over $\mathbf{R} \in P(\mathbf{d})$ and $\mathbf{R}_0 \in F_L$ (each site in $B_{\mathrm{int}}$ appears at most once as $i$ and once as $j$) gives
$$
\Bigl|\frac{1}{|F_L|}\sum_{\mathbf{R} \in F_L}\frac{\omega_{L, S}(S_{\mathbf{R}, n}^x S_{\mathbf{R}+\mathbf{d}, m}^x + S_{\mathbf{R}, n}^y S_{\mathbf{R}+\mathbf{d}, m}^y)}{S^2} - \overline{\omega}_{L, S}(U^2 + V^2)\Bigr| \;\le\; 4\left(\frac{32}{|B_{\mathrm{int}}|}\sum_{i \in B_{\mathrm{int}}}\overline{\omega}_{L, S}\Bigl(\Bigl(\frac{S_i^x}{S} - U\Bigr)^2 + \Bigl(\frac{S_i^y}{S} - V\Bigr)^2\Bigr)\right)^{1/2}.
\tag{130}
$$
By (122) and (126)--(127), the right-hand side vanishes as $L \to \infty$ followed by $S \to \infty$ while $\overline{\omega}_{L, S}(U^2 + V^2) \to 1$, proving (23) and completing Theorem 3. $\square$

---

## 8. Relation to earlier work and references

The model and its linear spin-wave zero-point energy $\Delta E(\phi; j_a)$ were formulated by Zhitomirsky, Gvozdikova, Holdsworth, and Moessner [1] and Savary, Ross, Gaulin, Ruff, and Balents [2]; the scaling of the pseudo-Goldstone gap at higher order in $1/S$ was analyzed in [2, 6]. Rigorous results on order by disorder in quantum spin systems have previously been established at positive temperature under reflection positivity (Biskup, Chayes, and Starr [3]), for discrete classical degeneracies under small quantum perturbations (Kotecký and Ueltschi [4]), and in the fixed-volume semiclassical limit $S \to \infty$ for Toeplitz operators (Deleporte [5]). The present work proves the exact thermodynamic-limit $O(S)$ ground-state energy (Theorem 1), certifies $\psi_2$ selection in the harmonic zero-point energy for every $j_a \in (0, 1]$ with an explicit quantitative gap (Theorem 2), and deduces thermodynamic-limit local and mesoscopic $\psi_2$ selection up to box scale $\ell'(S) \asymp S^{1/5}$ without reflection positivity (Theorem 3), while leaving macroscopic long-range order (Milestones 1 and 3) open.

### References

1. M. E. Zhitomirsky, M. V. Gvozdikova, P. C. W. Holdsworth, and R. Moessner, "Quantum order by disorder and accidental soft mode in $\mathrm{Er}_2\mathrm{Ti}_2\mathrm{O}_7$", *Phys. Rev. Lett.* **109**, 077204 (2012), `arXiv:1204.0595v2`.
2. L. Savary, K. A. Ross, B. D. Gaulin, J. P. C. Ruff, and L. Balents, "Order by quantum disorder in $\mathrm{Er}_2\mathrm{Ti}_2\mathrm{O}_7$", *Phys. Rev. Lett.* **109**, 167201 (2012), `arXiv:1204.1320v1`.
3. M. Biskup, L. Chayes, and S. Starr, "Quantum spin systems at positive temperature", *Commun. Math. Phys.* **269**, 611--657 (2007), `arXiv:math-ph/0509017v2`.
4. R. Kotecký and D. Ueltschi, "Effective interactions due to quantum fluctuations", *Commun. Math. Phys.* **206**, 289--335 (1999), `arXiv:cond-mat/9804047`.
5. A. Deleporte, "Low-energy spectrum of Toeplitz operators with a miniwell", *Commun. Math. Phys.* **378**, 1587--1647 (2020), `arXiv:1610.05902v3`.
6. J. G. Rau, P. A. McClarty, and R. Moessner, "Pseudo-Goldstone gaps and order-by-quantum disorder in frustrated magnets", *Phys. Rev. Lett.* **121**, 237201 (2018), `arXiv:1805.00947v2`.
7. Problem PC-90789 (issue `#5808`), "Quantum order by disorder in the pyrochlore XY antiferromagnet ($\mathrm{Er}_2\mathrm{Ti}_2\mathrm{O}_7$): prove that zero-point fluctuations select the $\psi_2$ states at large spin".
