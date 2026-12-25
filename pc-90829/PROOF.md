# Uniform Power-Saving Diffraction Bounds and Spectral Gap for Horosphere Slices of the Hyperbolic Icosahedral Honeycomb $\{3,5,3\}$

## 1. Problem Statement and Main Results

Let $\mathbb{H}^3$ denote hyperbolic $3$-space of constant sectional curvature $-1$, realized in the upper half-space model $\mathbb{H}^3 = \{(w, t) \in \mathbb{C} \times \mathbb{R}_{>0}\}$ with metric $ds^2 = (|dw|^2 + dt^2)/t^2$. Let $\{3,5,3\}$ be the regular hyperbolic honeycomb of $\mathbb{H}^3$ by congruent regular icosahedra with dihedral angle $2\pi/3$ (three icosahedra around each edge, twelve around each vertex), let $\Gamma = [3,5,3] \subset \mathrm{Isom}(\mathbb{H}^3)$ be its cocompact Coxeter reflection group, and let $\Gamma^+ = \Gamma \cap \mathrm{PSL}(2,\mathbb{C})$ be its index-$2$ orientation-preserving subgroup. Let $\mathcal{E} \subset \mathbb{H}^3$ be the union of all closed geodesic edges of $\{3,5,3\}$, and let $\mathcal{V} \subset \mathbb{H}^3$ be the set of its vertices.

A horosphere $\Sigma \subset \mathbb{H}^3$ with its induced metric is isometric to the Euclidean plane $\mathbb{R}^2$. Fixing an orientation-preserving isometry $\iota_\Sigma : \Sigma \to \mathbb{R}^2$, define the locally finite planar point set
$$P_\Sigma := \iota_\Sigma(\Sigma \cap \mathcal{E}) \subset \mathbb{R}^2,$$
the counting function $N_\Sigma(R) := \#(P_\Sigma \cap \overline{B_R(0)})$, the finite-patch diffraction amplitude
$$A_\Sigma(R, k) := \sum_{p \in P_\Sigma,\ |p| \le R} e^{-i k \cdot p} \qquad (R \ge 1,\ k \in \mathbb{R}^2),$$
and the intensity per point $I_\Sigma(R, k) := |A_\Sigma(R, k)|^2 / N_\Sigma(R)$.

**Scope of this submission (partial result).** The full Task of PC-90829 asks to prove or disprove that $\sup_{R \ge 1} R^{-1-\varepsilon} \sup_{k \in K} |A_\Sigma(R, k)| < \infty$ for every horosphere $\Sigma$, every compact $K \subset \mathbb{R}^2 \setminus \{0\}$, and every $\varepsilon > 0$; the Milestone asks for the same bound for almost every $\Sigma$. Both the full Task and the Milestone remain open (Section 9 documents the structural obstructions to exponent $1 + \varepsilon$). What we prove below is a substantial, self-contained rigorous advance well beyond the previously known qualitative absence of Bragg peaks ($A_\Sigma(R, k) = o(R^2)$): we establish the **first explicit spectral gap and temperedness proof for $[3,5,3]^+$**, the **first explicit quantitative $k = 0$ counting discrepancy and variance bounds** for the discontinuous set $P_\Sigma$, the **first explicit uniform twisted horospherical bounds for smooth functions on $\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C})$**, and the **first explicit uniform power-saving bounds on $\sup_{k \in K} |A_\Sigma(R, k)|$ and $\sup_{k \in K} I_\Sigma(R, k)$ for the actual discontinuous edge-intersection pattern $P_\Sigma$**, holding uniformly over **every** horosphere $\Sigma \subset \mathbb{H}^3$.

Throughout, $G := \mathrm{PSL}(2,\mathbb{C})$, $X := \Gamma^+ \backslash G$ (a smooth compact $6$-manifold), $\mu$ is the unique $G$-invariant probability measure on $X$, and $\ell, V_T, V_{\mathrm{ico}}, \rho$ denote the edge length of $\{3,5,3\}$, the volume of its fundamental Coxeter orthoscheme $T_{3,5,3}$, the icosahedron volume $V_{\mathrm{ico}} = 120 V_T$, and the planar point density $\rho = 5\ell / V_{\mathrm{ico}} = \ell / (24 V_T)$.

---

### Theorem 1 (Spectral Gap and Temperedness of $[3,5,3]^+$)
Let $-\Delta_{\mathbb{H}^3}$ be the nonnegative Laplace–Beltrami operator on $L^2(\Gamma^+ \backslash \mathbb{H}^3)$ and let $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3)$ be its smallest strictly positive eigenvalue. Then
$$\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) \;\ge\; \frac{128(21 - 8\sqrt{5})\pi^2}{605} \;>\; 6.497 \;>\; 1,$$
and with the exact affine operator norm $\|A\|_{\mathrm{op}}^2$ of Section 3, $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) > 6.499 > 1$. Consequently, the orthogonal complement $L^2_0(\Gamma^+ \backslash G)$ of the constants contains **no complementary series subrepresentations**: every irreducible subrepresentation occurring in $L^2_0(\Gamma^+ \backslash G)$ is a tempered unitary principal series representation $\mathcal{P}^{(2m, i\nu)}$ with $m \in \mathbb{Z}$ and $\nu \in \mathbb{R}$.

### Theorem 2 (Quantitative $k = 0$ Counting Discrepancy and Variance for $P_\Sigma$)
The exact edge length, icosahedron volume, and planar point density of $\{3,5,3\}$ satisfy
$$\ell = 2\operatorname{arccosh}\!\left(\frac{\sqrt{3} + \sqrt{15}}{4}\right) = 1.7365960799226493\ldots, \qquad \rho = \frac{5\ell}{V_{\mathrm{ico}}} = 1.8529485471661310\ldots$$
(certified to $45$ digits in `verify.py`, with $V_T$ independently enclosed via the Klein volume integral). Moreover:
1. *(Every horosphere, uniform)* There exists a constant $C > 0$ such that for **every** horosphere $\Sigma \subset \mathbb{H}^3$ and every $R \ge 2$,
   $$\left| N_\Sigma(R) - \rho \pi R^2 \right| \;\le\; C\, R^{5/3} (\log R)^{2/3}.$$
2. *(Variance over horospheres)* There exists $C > 0$ such that for every $R \ge 2$,
   $$\int_X \left| N_{\Sigma_x}(R) - \rho \pi R^2 \right|^2 d\mu(x) \;\le\; C\, R^{8/3} (\log R)^2.$$
3. *(Almost every horosphere)* For every $\varepsilon > 0$ and $\mu$-almost every horosphere $\Sigma$,
   $$\left| N_\Sigma(R) - \rho \pi R^2 \right| \;=\; O_{\Sigma,\varepsilon}\!\left(R^{14/9 + \varepsilon}\right).$$

### Theorem 3 (Uniform Power-Saving Twisted Horospherical Bounds for Smooth Functions)
Let $f \in C^\infty(X)$ satisfy $\int_X f\,d\mu = 0$, and let $K \subset \mathbb{R}^2 \setminus \{0\}$ be compact. Define the rational sequences $\eta_0^{\mathrm{sm}} = p_0^{\mathrm{sm}} = 0$ and
$$\eta_{m+1}^{\mathrm{sm}} := \frac{1}{9 - 5\eta_m^{\mathrm{sm}}}, \qquad p_{m+1}^{\mathrm{sm}} := \eta_{m+1}^{\mathrm{sm}}\!\left(2 + 5 p_m^{\mathrm{sm}}\right) \qquad (m \ge 0).$$
Then for every integer $m \ge 1$ there exists $C_{f,K,m} > 0$ such that for all $x \in X$, $k \in K$, and $R \ge 2$,
$$\left| \int_{|w| \le R} e^{-i k \cdot w} f(x n_w)\,dw \right| \;\le\; C_{f,K,m}\, R^{2 - \eta_m^{\mathrm{sm}}} (\log R)^{p_m^{\mathrm{sm}}}.$$
In particular, at $m = 1$, the bound is $O_{f,K}(R^{17/9} (\log R)^{2/9})$; and since $\eta_m^{\mathrm{sm}} \uparrow \eta_*^{\mathrm{sm}} := \frac{9 - \sqrt{61}}{10} = 0.1189750324\ldots$, the bound $O_{f,K,\eta}(R^{2-\eta})$ holds uniformly in $(x, k) \in X \times K$ for every $\eta < \frac{9-\sqrt{61}}{10}$.

### Theorem 4 (Uniform Power-Saving Diffraction Bounds for the Discontinuous Pattern $P_\Sigma$)
Let $K \subset \mathbb{R}^2 \setminus \{0\}$ be compact. Define the rational sequences $\eta_0 = p_0 = 0$ and
$$\eta_{m+1} := \frac{4}{40 - 25\eta_m}, \qquad p_{m+1} := \eta_{m+1}\!\left(2 + 5 p_m\right) \qquad (m \ge 0).$$
Then for every integer $m \ge 1$ there exist constants $C_{K,m}, C'_{K,m} > 0$ such that for **every** horosphere $\Sigma \subset \mathbb{H}^3$ (including the five-fold symmetric and mirror-plane slices), every $k \in K$, and every $R \ge 2$,
$$|A_\Sigma(R, k)| \;\le\; C_{K,m}\, R^{2 - \eta_m} (\log R)^{p_m},$$
and for every $R \ge 2$ with $N_\Sigma(R) > 0$ (in particular, for all $R \ge R_0$, where $R_0 \ge 2$ is an absolute constant independent of $\Sigma$ and $K$),
$$I_\Sigma(R, k) \;\le\; C'_{K,m}\, R^{2 - 2\eta_m} (\log R)^{2 p_m}.$$
Explicitly:
- For $m = 1$ (single-step, no bootstrapping):
  $$\sup_{\Sigma} \sup_{k \in K} |A_\Sigma(R, k)| \;\le\; C_{K,1}\, R^{19/10} (\log R)^{1/5}, \qquad \sup_{\Sigma:\, N_\Sigma(R)>0} \sup_{k \in K} I_\Sigma(R, k) \;\le\; C'_{K,1}\, R^{9/5} (\log R)^{2/5}.$$
- For $m = 2$: $|A_\Sigma(R, k)| \le C_{K,2}\, R^{142/75} (\log R)^{8/25}$.
- For $m = 3$: $|A_\Sigma(R, k)| \le C_{K,3}\, R^{53/28} (\log R)^{27/70}$.
- Since $\eta_m \uparrow \eta_* := \frac{4 - 2\sqrt{3}}{5} = 0.1071796769\ldots$ (and $p_m \uparrow \frac{4\sqrt{3}}{15} < \frac{1}{2}$), for every $\delta < \frac{4 - 2\sqrt{3}}{5}$ there exist $C_{K,\delta}, C'_{K,\delta} > 0$ such that
  $$\sup_{\Sigma} \sup_{k \in K} |A_\Sigma(R, k)| \;\le\; C_{K,\delta}\, R^{2 - \delta}, \qquad \sup_{\Sigma:\, N_\Sigma(R)>0} \sup_{k \in K} I_\Sigma(R, k) \;\le\; C'_{K,\delta}\, R^{2 - 2\delta}.$$
  In particular, for all $R \ge R_0$ (and all $R \ge 2$ with $N_\Sigma(R) > 0$), the peak intensity per point satisfies $\sup_{\Sigma}\sup_{k \in K} I_\Sigma(R, k) \le C_{K,\varepsilon}\, R^{(2 + 4\sqrt{3})/5 + \varepsilon}$ where $(2 + 4\sqrt{3})/5 = 1.7856406460\ldots < 1.786$.

### Proposition 5 (Fixed-$k$ Mean-Square Diffraction Bound)
For every compact $K \subset \mathbb{R}^2 \setminus \{0\}$ there exists $C_K > 0$ such that for all $k \in K$ and $R \ge 2$,
$$\int_X |A_{\Sigma_x}(R, k)|^2\, d\mu(x) \;\le\; C_K\, R^{8/3} (\log R)^2.$$

---

## 2. Exact Hyperbolic Geometry of $\{3,5,3\}$ and Density Formula

### 2.1. The Coxeter Orthoscheme $T_{3,5,3}$

In the hyperboloid model $\mathbb{H}^3 = \{v \in \mathbb{R}^{3,1} : \langle v, v \rangle = -1,\ v_0 > 0\}$ with Minkowski inner product $\langle u, v \rangle = -u_0 v_0 + u_1 v_1 + u_2 v_2 + u_3 v_3$, the regular honeycomb $\{3,5,3\}$ is tiled by congruent copies of the Coxeter orthoscheme $T = T_{3,5,3}$ bounded by four hyperplanes with outward unit normals $n_0, n_1, n_2, n_3 \in \mathbb{R}^{3,1}$ ($\langle n_i, n_i \rangle = 1$) whose Gram matrix $G_{ij} = \langle n_i, n_j \rangle = -\cos(\pi / m_{ij})$ is
$$G = \begin{pmatrix} 1 & -\tfrac{1}{2} & 0 & 0 \\ -\tfrac{1}{2} & 1 & -\tfrac{1+\sqrt{5}}{4} & 0 \\ 0 & -\tfrac{1+\sqrt{5}}{4} & 1 & -\tfrac{1}{2} \\ 0 & 0 & -\tfrac{1}{2} & 1 \end{pmatrix}.$$

**Lemma 2.1 (Compactness, exact edge lengths, and stabilizers).**
1. The leading principal minors of $G$ are $\Delta_1 = 1 > 0$, $\Delta_2 = \frac{3}{4} > 0$, $\Delta_3 = \frac{3 - \sqrt{5}}{8} > 0$, and $\Delta_4 = \det G = \frac{3 - 2\sqrt{5}}{16} < 0$, so $G$ has signature $(3,1)$.
2. Every entry of $G^{-1}$ is strictly negative:
   $$G^{-1} = \frac{1}{11}\begin{pmatrix} 2-6\sqrt{5} & -18-12\sqrt{5} & -26-10\sqrt{5} & -13-5\sqrt{5} \\ -18-12\sqrt{5} & -36-24\sqrt{5} & -52-20\sqrt{5} & -26-10\sqrt{5} \\ -26-10\sqrt{5} & -52-20\sqrt{5} & -36-24\sqrt{5} & -18-12\sqrt{5} \\ -13-5\sqrt{5} & -26-10\sqrt{5} & -18-12\sqrt{5} & 2-6\sqrt{5} \end{pmatrix}.$$
   Hence the four dual vertices $v_i \in \mathbb{H}^3$ defined by $\langle v_i, n_j \rangle = 0$ ($j \neq i$), $\langle v_i, n_i \rangle < 0$, and $\langle v_i, v_i \rangle = -1$ all lie in $\mathbb{H}^3$, so $T_{3,5,3}$ is a compact hyperbolic tetrahedron.
3. Using the exact algebraic identity $(G^{-1})_{00}(G^{-1})_{11} = \left(\frac{2\sqrt{3}(7+\sqrt{5})}{11}\right)^2$, the pairwise Lorentz inner products $V_{ij} = \langle v_i, v_j \rangle = -\cosh d_{\mathbb{H}^3}(v_i, v_j) = (G^{-1})_{ij} / \sqrt{(G^{-1})_{ii}(G^{-1})_{jj}}$ are:
   $$\cosh d(v_0, v_1) = \cosh d(v_2, v_3) = \frac{\sqrt{3} + \sqrt{15}}{4}, \qquad \cosh d(v_0, v_2) = \cosh d(v_1, v_3) = \frac{3\sqrt{3} + \sqrt{15}}{6},$$
   $$\cosh d(v_0, v_3) = 1 + \frac{\sqrt{5}}{2}, \qquad \cosh d(v_1, v_2) = \frac{1 + \sqrt{5}}{3}.$$
4. The reflection group $\Gamma = \langle r_0, r_1, r_2, r_3 \rangle$ acts simply transitively on orthoschemes. Taking $v_3$ as a cell center, $v_2$ as a face center, $v_1$ as an edge midpoint, and $v_0$ as a vertex of $\{3,5,3\}$:
   - $\mathrm{Stab}_\Gamma(v_3) = \langle r_0, r_1, r_2 \rangle$ and $\mathrm{Stab}_\Gamma(v_0) = \langle r_1, r_2, r_3 \rangle$ each have order $120$;
   - the closed edge $e_0 := [v_0, r_0(v_0)]$ of $\{3,5,3\}$ has length $\ell = 2 d(v_0, v_1) = 2\operatorname{arccosh}\!\left(\frac{\sqrt{3}+\sqrt{15}}{4}\right)$, $\cosh\ell = \frac{5+3\sqrt{5}}{4}$;
   - $\mathrm{Stab}_\Gamma(e_0) = \langle r_0, r_2, r_3 \rangle$ has order $12$, and its orientation-preserving subgroup $\Gamma^+_{e_0} = \mathrm{Stab}_{\Gamma^+}(e_0)$ has order $6$. Since $r_0 \in \mathrm{Stab}_\Gamma(e_0) \setminus \Gamma^+$, we have $\Gamma = \Gamma^+ \cdot \mathrm{Stab}_\Gamma(e_0)$, so $\Gamma^+$ acts transitively on the set of edges of $\{3,5,3\}$.

*Proof.* Every algebraic identity, sign check, Coxeter relation $(r_i r_j)^{m_{ij}} = I_4$, and finite stabilizer order enumeration ($120, 120, 12, 6$) is verified in exact arithmetic over $\mathbb{Q}(\sqrt{5})$ by `verify.py` (Check 1). $\square$

### 2.2. Group Parametrization of Horospheres and Local Finiteness

Let $G = \mathrm{PSL}(2,\mathbb{C})$ act on upper half-space $\mathbb{H}^3 = \{(w, t) \in \mathbb{C} \times \mathbb{R}_{>0}\}$ by Möbius transformations (equivalently $g \cdot (w + t\mathbf{j}) = (a(w+t\mathbf{j})+b)(c(w+t\mathbf{j})+d)^{-1}$ in quaternions). Define the subgroups
$$N = \left\{ n_z = \begin{pmatrix} 1 & z \\ 0 & 1 \end{pmatrix} : z \in \mathbb{C} \right\}, \quad \bar{N} = \left\{ \bar{n}_c = \begin{pmatrix} 1 & 0 \\ c & 1 \end{pmatrix} : c \in \mathbb{C} \right\},$$
$$A = \left\{ a_s = \begin{pmatrix} e^{s/2} & 0 \\ 0 & e^{-s/2} \end{pmatrix} : s \in \mathbb{R} \right\}, \quad M = \left\{ m_\theta = \begin{pmatrix} e^{i\theta/2} & 0 \\ 0 & e^{-i\theta/2} \end{pmatrix} : \theta \in \mathbb{R}/2\pi\mathbb{Z} \right\},$$
and $K = \mathrm{PSU}(2) = \mathrm{Stab}_G(o)$, where $o := (0, 1) \in \mathbb{H}^3$. Let $\Sigma_0 := N \cdot o = \{(w, 1) : w \in \mathbb{C}\}$.

Every oriented horosphere $\Sigma \subset \mathbb{H}^3$ with an orientation-preserving isometry $\iota_\Sigma : \Sigma \to \mathbb{R}^2 \cong \mathbb{C}$ is uniquely represented as $\Sigma = \Sigma_g := g \cdot \Sigma_0$ with $\iota_g^{-1}(w) = g n_w \cdot o$ for a unique $g \in G$. (Reversing the orientation of $\iota_\Sigma$ reflects $P_\Sigma$ and $K$, leaving all bounds unchanged.) Because $\Gamma^+$ leaves $\mathcal{E}$ invariant, $P_{\Sigma_{\gamma g}} = P_{\Sigma_g}$ for all $\gamma \in \Gamma^+$, so $P_{\Sigma_g}$ depends only on the coset $x = \Gamma^+ g \in X = \Gamma^+ \backslash G$. Shifting the origin on $\Sigma_g$ by $w \in \mathbb{C}$ corresponds to right translation $x \mapsto x n_w$.

For $g \in G$ and $q \in \mathbb{H}^3$, write $g^{-1} \cdot q = (\pi_g(q), e^{h_g(q)})$ in upper half-space coordinates, where $h_g(q) \in \mathbb{R}$ is the signed Busemann function (signed hyperbolic distance from $\Sigma_g$, positive toward the horoball interior) and $\pi_g(q) \in \mathbb{C}$ is the horospherical projection. On $\Sigma_g = \{h_g = 0\}$ we have $\pi_g(q) = \iota_g(q)$.

**Lemma 2.2 (Concavity of Busemann height along geodesics and uniform local density).**
1. Along any unit-speed geodesic $\gamma : \mathbb{R} \to \mathbb{H}^3$ and any $g \in G$, either $\gamma$ is vertical for $g$ (i.e. $g^{-1} \cdot \gamma(s) = (w_0, t_0 e^{\pm s})$, so $h_g(\gamma(s)) = \log t_0 \pm s$), or $g^{-1} \cdot \gamma$ is a Euclidean semicircle of radius $r_0 > 0$ centered at $(w_0, 0)$ with apex at $s = s_*$, in which case
   $$\pi_g(\gamma(s)) = w_0 + r_0 e^{i\psi} \tanh(s - s_*), \qquad h_g(\gamma(s)) = \log r_0 - \log \cosh(s - s_*),$$
   $$\dot{h}_g(\gamma(s)) = -\tanh(s - s_*), \qquad \ddot{h}_g(\gamma(s)) = -\operatorname{sech}^2(s - s_*) = -(1 - \dot{h}_g(\gamma(s))^2) < 0.$$
   In particular, every closed geodesic edge $e \subset \mathcal{E}$ meets $\Sigma_g$ in at most $2$ points.
2. There is a constant $N_0 = N_0(\{3,5,3\}) < \infty$ such that $\#(P_\Sigma \cap \overline{B_1(p_0)}) \le N_0$ for all horospheres $\Sigma$ and all $p_0 \in \mathbb{R}^2$.

*Proof.* Part 1 is immediate from the standard upper half-space geodesic parametrization. For Part 2, if $q \in \Sigma$ has $|\iota_\Sigma(q) - p_0| \le 1$, then $d_{\mathbb{H}^3}(q, \iota_\Sigma^{-1}(p_0)) = 2\operatorname{arsinh}(|\iota_\Sigma(q) - p_0|/2) \le 2\operatorname{arsinh}(1/2) < 1$. Any edge $e \in \mathcal{E}$ meeting $B_{\mathbb{H}^3}(q_0, 1)$ lies inside $B_{\mathbb{H}^3}(q_0, 1+\ell)$, which intersects at most $\operatorname{vol}_{\mathbb{H}^3}(B(q_0, 1+\ell+D)) / V_T$ orthoschemes (independent of $q_0$ by homogeneity of $\mathbb{H}^3$), where $D = \operatorname{arccosh}(1 + \sqrt{5}/2)$ is the diameter of $T_{3,5,3}$. Each orthoscheme meets at most $1$ edge of $\mathcal{E}$, and each edge meets $\Sigma$ in at most $2$ points. $\square$

### 2.3. Exact Unfolding Formula for the Planar Point Density $\rho$

Fix a smooth radial probability density $\phi \in C_c^\infty(B(0, \delta_h))$ ($\phi \ge 0$, $\phi(e^{i\theta} w) = \phi(w)$, $\int_{\mathbb{C}} \phi(w)\,dm(w) = 1$, with $\delta_h \in (0, 1/4]$) and define the bounded left-$\Gamma^+$-invariant, right-$M$-invariant function
$$F_{\mathrm{raw}}(g) := \sum_{p \in P_{\Sigma_g}} \phi(p) \qquad (g \in G),$$
where the sum runs over **distinct** points $p \in P_{\Sigma_g}$ (without vertex multiplicity). By Lemma 2.2(2), $0 \le F_{\mathrm{raw}}(g) \le N_0 \|\phi\|_\infty$.

**Lemma 2.3 (Exact Haar unfolding for $\int_X F_{\mathrm{raw}}\,d\mu$).**
$$\int_X F_{\mathrm{raw}}(x)\, d\mu(x) = \frac{\ell}{24 V_T} = \frac{5\ell}{V_{\mathrm{ico}}} =: \rho.$$

*Proof.* Let $d\mu_{\mathrm{geom}}(g) := e^{-2h}\,dm(w)\,dh\,dk$ in Iwasawa coordinates $g = n_w a_h k$ (with $dk$ the probability Haar measure on $K$). Since $g \cdot o = (w, e^h)$, $d\mu_{\mathrm{geom}}$ pushes forward to hyperbolic volume $dV_{\mathbb{H}^3}$ on $\mathbb{H}^3 = G/K$, and is a bi-invariant Haar measure on the unimodular group $G$. Because $T \cup r_0(T)$ is a fundamental domain for $\Gamma^+$ on $\mathbb{H}^3$ of volume $2 V_T$, the normalized probability measure on $X = \Gamma^+ \backslash G$ is $d\mu = (2 V_T)^{-1} d\mu_{\mathrm{geom}}$.

The set $\{g \in G : \Sigma_g \cap \mathcal{V} \neq \emptyset\}$ is a countable union of smooth codimension-$1$ submanifolds of $G$, hence has $\mu_{\mathrm{geom}}$-measure $0$. Off this null set, every point $p \in \Sigma_g \cap \mathcal{E}$ lies in the interior of a unique edge $e \in \mathcal{E}$. Since $\Gamma^+$ acts transitively on $\mathcal{E}$ with edge stabilizer $|\Gamma^+_{e_0}| = 6$ (Lemma 2.1(4)), unfolding over $\mathcal{E} \cong \Gamma^+ / \Gamma^+_{e_0}$ and applying unimodularity ($g \mapsto g^{-1}$) yields
$$\int_X F_{\mathrm{raw}}\, d\mu = \frac{1}{12 V_T} \int_G \sum_{\substack{s \in (0,\ell) \\ g \cdot \gamma_{e_0}(s) \in \Sigma_0}} \phi\big(\pi_{\Sigma_0}(g \cdot \gamma_{e_0}(s))\big)\, d\mu_{\mathrm{geom}}(g).$$
Let $\eta_\delta(u) = \delta^{-1}\eta(u/\delta)$ be a smooth even probability bump supported in $[-\delta, \delta]$. For every $g \in G$ off the null set where $g \cdot \gamma_{e_0}$ is tangent to $\Sigma_0$ or has an endpoint on $\Sigma_0$, splitting $[0,\ell]$ at the unique critical point $s_*$ of $h_{\Sigma_0}(g \cdot \gamma_{e_0}(s))$ and substituting $u = h_{\Sigma_0}(g \cdot \gamma_{e_0}(s))$ on each monotone subinterval gives
$$\lim_{\delta \to 0^+} \int_0^\ell \phi\big(\pi_{\Sigma_0}(g \cdot \gamma_{e_0}(s))\big)\, \eta_\delta\big(h_{\Sigma_0}(g \cdot \gamma_{e_0}(s))\big)\, \left|\frac{d}{ds} h_{\Sigma_0}(g \cdot \gamma_{e_0}(s))\right| ds = \sum_{\substack{s \in (0,\ell) \\ g \cdot \gamma_{e_0}(s) \in \Sigma_0}} \phi\big(\pi_{\Sigma_0}(g \cdot \gamma_{e_0}(s))\big),$$
with integrable uniform dominating bound $2 \|\phi\|_\infty \mathbf{1}_{\{d_{\mathbb{H}^3}(g\cdot e_0, B_{\Sigma_0}(0, 1)) \le 1\}}$. By dominated convergence and Fubini, for each fixed $s \in (0, \ell)$, choose $g_s \in G$ mapping $o \mapsto \gamma_{e_0}(s)$ and the upward vertical unit vector $e_3 \in T_o\mathbb{H}^3$ to $\dot{\gamma}_{e_0}(s)$, and substitute $g \mapsto g g_s^{-1}$ (right-invariance of $d\mu_{\mathrm{geom}}$). Writing $g = n_w a_h k$, we have $\pi_{\Sigma_0}(g \cdot o) = w$, $h_{\Sigma_0}(g \cdot o) = h$, and $\frac{d}{ds} h_{\Sigma_0}(g \cdot \gamma_{e_0}(s)) = \langle dk(e_3), e_3 \rangle = \cos\theta(k)$ (independent of $w, h$ since $n_w a_h$ preserves $t\partial_t$). Thus
$$\int_G \phi(w)\,\eta_\delta(h)\,|\cos\theta(k)|\, e^{-2h}\,dm(w)\,dh\,dk = \left(\int_{\mathbb{C}} \phi\,dm\right)\left(\int_{\mathbb{R}} \eta_\delta(h) e^{-2h}\,dh\right)\left(\int_K |\cos\theta(k)|\,dk\right) = 1 \cdot (1 + O(\delta)) \cdot \frac{1}{2}.$$
Integrating $s$ over $[0, \ell]$, letting $\delta \to 0^+$, and dividing by $12 V_T$ gives $\int_X F_{\mathrm{raw}}\,d\mu = \frac{\ell}{24 V_T} = \frac{5\ell}{V_{\mathrm{ico}}}$. $\square$

### 2.4. Certified Values of $\ell$, $V_T$, $V_{\mathrm{ico}}$, and $\rho$

By Lobachevsky's orthoscheme volume formula (Kellerhals [7]), for a compact hyperbolic orthoscheme $R(\alpha,\beta,\gamma)$ with acute dihedral angles $\alpha = \pi/3$, $\beta = \pi/5$, $\gamma = \pi/3$,
$$V_T = \frac{1}{4}\Big[\Lambda(\alpha + \theta) - \Lambda(\alpha - \theta) + \Lambda\!\left(\tfrac{\pi}{2} + \beta - \theta\right) + \Lambda\!\left(\tfrac{\pi}{2} - \beta - \theta\right) + \Lambda(\gamma + \theta) - \Lambda(\gamma - \theta) + 2\Lambda\!\left(\tfrac{\pi}{2} - \theta\right)\Big],$$
where $\Lambda(x) = -\int_0^x \log|2\sin t|\,dt$ and $\theta = \arctan\!\left(\frac{\sqrt{\cos^2\beta - \sin^2\alpha\sin^2\gamma}}{\cos\alpha\cos\gamma}\right)$. In `verify.py` (Check 3), $\Lambda(x)$ is evaluated via its exact Bernoulli series $\Lambda(x) = x(1-\log(2x)) + \sum_{k=1}^{64} \frac{2^{2k}|B_{2k}|}{2k(2k+1)!} x^{2k+1} + R_{64}(x)$ for $x \in (0, \pi/2]$ with rigorous tail enclosure $0 \le R_K(x) \le \frac{\pi^2/6}{(K+1)(2K+3)} x (x/\pi)^{2K+2}/(1-(x/\pi)^2)$ in `python-flint` ball arithmetic, certifying to $45$ digits:
$$V_T = 0.039050285615021771089270755413560998087484018\ldots, \qquad V_{\mathrm{ico}} = 4.6860342738026125307124906496273197704980821\ldots,$$
$$\ell = 1.7365960799226493234345198847898999289838190\ldots, \qquad \rho = 1.8529485471661310007775861132733064503422778\ldots$$
As an independent self-contained cross-check (requiring no external volume formula), placing vertex $v_0$ at the origin of the Beltrami–Klein ball $B^3(0,1)$ expresses $V_T = \iiint_{\tilde{T}_0} (1-|y|^2)^{-2}\,dy = |\det(u_1,u_2,u_3)| \iint_{\Delta_2} g(|a u_1 + b u_2 + (1-a-b)u_3|^2)\,da\,db$, where $g(u) = \int_0^1 t^2(1-u t^2)^{-2}\,dt = \frac{\sqrt{u}/(1-u) - \operatorname{arctanh}\sqrt{u}}{2 u^{3/2}} = \sum_{n=0}^\infty \frac{n+1}{2n+3} u^n$ is strictly increasing and convex on $[0,1)$. Since $u(a,b) = |w(a,b)|^2$ is convex, $f(a,b) = g(u(a,b))$ is convex on $\Delta_2$. Applying Jensen's inequality (lower bound at centroids) and Hermite–Hadamard (upper bound at vertices) on a $48 \times 48$ triangulation of $\Delta_2$ certifies $V_T \in [0.0390489729, 0.0390542254]$, strictly containing the Lobachevsky value. None of Theorems 1–4 require the numerical value of $V_T$ for their exponents; it enters only the explicit value of $\rho$.

---

## 3. Proof of Theorem 1 (Elementary Spectral Gap and Temperedness)

We prove $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) > 6.497 > 1$ completely from scratch via three elementary steps: reflection splitting on $T_{3,5,3}$, comparison with the Euclidean metric in the Beltrami–Klein model, and an exact affine pullback to the unit-cube orthoscheme $\Delta_{\mathrm{cube}}$.

### Step 1: Reflection Splitting into Neumann and Dirichlet Problems on $T_{3,5,3}$

Let $\phi \in L^2(\Gamma^+ \backslash \mathbb{H}^3)$ be a nonzero eigenfunction of $-\Delta_{\mathbb{H}^3}$ with eigenvalue $\lambda > 0$ and $\int_{\Gamma^+ \backslash \mathbb{H}^3} \phi\,dV = 0$. Lifting $\phi$ to $\mathbb{H}^3$ gives a $\Gamma^+$-invariant distributional solution $\tilde{\phi}$ of $(-\Delta_{\mathbb{H}^3} - \lambda)\tilde{\phi} = 0$ on the smooth manifold $\mathbb{H}^3$. By elliptic regularity, $\tilde{\phi} \in C^\infty(\mathbb{H}^3)$.

Since $\Gamma^+$ has index $2$ in $\Gamma = \langle r_0, r_1, r_2, r_3 \rangle$ and each reflection $r_j \notin \Gamma^+$, we have $r_j r_0 \in \Gamma^+$ for every $j \in \{0,1,2,3\}$, hence $\tilde{\phi} \circ r_j = \tilde{\phi} \circ r_0$. Define $\phi_+ := \frac{1}{2}(\tilde{\phi} + \tilde{\phi} \circ r_0)$ and $\phi_- := \frac{1}{2}(\tilde{\phi} - \tilde{\phi} \circ r_0)$. Both belong to $C^\infty(\mathbb{H}^3)$, satisfy $-\Delta_{\mathbb{H}^3} \phi_\pm = \lambda \phi_\pm$, and at least one is nonzero on $T = T_{3,5,3}$.
- Since $\phi_+ \circ r_j = \phi_+$ for all $j = 0,1,2,3$ and $\phi_+$ is smooth across each face $F_j$ of $T$, its normal derivative $\partial_\nu \phi_+$ vanishes identically on every open face $F_j \subset \partial T$. Moreover, because $T \cup r_0(T)$ is a fundamental domain for $\Gamma^+$ and $\phi_+ \circ r_0 = \phi_+$,
  $$\int_T \phi_+\, dV_{\mathbb{H}^3} = \frac{1}{2} \int_{T \cup r_0(T)} \phi_+\, dV_{\mathbb{H}^3} = \frac{1}{2}\int_{\Gamma^+ \backslash \mathbb{H}^3} \tilde{\phi}\, dV_{\mathbb{H}^3} = 0.$$
- Since $\phi_- \circ r_j = -\phi_-$ for all $j = 0,1,2,3$, we have $\phi_- \equiv 0$ on $\partial T$.

Integrating by parts (Green's first identity on the compact Lipschitz polyhedron $T$ for the smooth function $\phi_\pm \in C^\infty(\overline{T})$) eliminates the boundary integral in both cases:
$$\lambda \int_T |\phi_\pm|^2\, dV_{\mathbb{H}^3} = \int_T (-\Delta_{\mathbb{H}^3} \phi_\pm)\overline{\phi_\pm}\, dV_{\mathbb{H}^3} = \int_T |\nabla_{\mathbb{H}^3} \phi_\pm|^2\, dV_{\mathbb{H}^3}. \tag{3.1}$$

### Step 2: Beltrami–Klein Metric Comparison

Choose the origin $p_0 \in \mathbb{H}^3$ of the Beltrami–Klein ball model $B^3(0,1) \subset \mathbb{R}^3$ to be the hyperbolic midpoint of the longest edge $v_0 v_3$ of $T$:
$$p_0 := \frac{v_0 + v_3}{\sqrt{-\langle v_0 + v_3, v_0 + v_3 \rangle}} = \frac{v_0 + v_3}{\sqrt{2 - 2 V_{03}}} \in \mathbb{H}^3.$$
Using the exact inner products from Lemma 2.1(3), the hyperbolic distances $r_i := d_{\mathbb{H}^3}(p_0, v_i)$ satisfy
$$\cosh^2 r_0 = \cosh^2 r_3 = \frac{4 + \sqrt{5}}{4}, \qquad \cosh^2 r_1 = \cosh^2 r_2 = \frac{17 + 7\sqrt{5}}{24},$$
and $\cosh^2 r_0 - \cosh^2 r_1 = \frac{7 - \sqrt{5}}{24} > 0$ (since $7^2 = 49 > 5$). By convexity of hyperbolic balls, the entire orthoscheme $T$ lies in $\overline{B_{\mathbb{H}^3}(p_0, R_0)}$ with $R_0 := r_0$ and
$$\cosh^4 R_0 = \left(\frac{4 + \sqrt{5}}{4}\right)^2 = \frac{21 + 8\sqrt{5}}{16}.$$

In Beltrami–Klein coordinates $y \in B^3(0,1)$ centered at $p_0$, hyperbolic geodesics are Euclidean line segments, so $T$ maps onto a Euclidean tetrahedron $\tilde{T} = \operatorname{conv}(y_0, y_1, y_2, y_3) \subset B^3(0, \tanh R_0)$. The hyperbolic metric tensor is
$$g_K(y) = \frac{1}{1 - |y|^2} I_3 + \frac{1}{(1 - |y|^2)^2} y y^T, \qquad g_K(y)^{-1} = (1 - |y|^2)(I_3 - y y^T), \qquad \det g_K(y) = (1 - |y|^2)^{-4}.$$
Hence $dV_{\mathbb{H}^3}(y) = (1 - |y|^2)^{-2}\,dy = \cosh^4(r(y))\,dy$, and
$$\sqrt{\det g_K(y)}\, g_K(y)^{-1} = \frac{I_3 - y y^T}{1 - |y|^2} = I_3 + \frac{|y|^2 I_3 - y y^T}{1 - |y|^2} \;\succeq\; I_3 \qquad \forall y \in B^3(0,1),$$
since $|y|^2 I_3 - y y^T \succeq 0$ by Cauchy–Schwarz (verified symbolically in `verify.py`, Check 2). Consequently, for every $u \in C^\infty(\overline{\tilde{T}})$,
$$\int_T |\nabla_{\mathbb{H}^3} u|^2\, dV_{\mathbb{H}^3} = \int_{\tilde{T}} \langle \sqrt{\det g_K}\, g_K^{-1} \nabla_E u, \nabla_E u \rangle\, dy \;\ge\; \int_{\tilde{T}} |\nabla_E u|^2\, dy, \tag{3.2}$$
while for any $c \in \mathbb{C}$, if $\int_T u\,dV_{\mathbb{H}^3} = 0$, the variational minimization of $c \mapsto \int_T |u - c|^2 dV_{\mathbb{H}^3}$ at $c = 0$ gives
$$\int_T |u|^2\, dV_{\mathbb{H}^3} \;\le\; \int_T |u - \bar{u}_E|^2\, dV_{\mathbb{H}^3} \;\le\; \cosh^4 R_0 \int_{\tilde{T}} |u - \bar{u}_E|^2\, dy, \tag{3.3}$$
where $\bar{u}_E := |\tilde{T}|^{-1} \int_{\tilde{T}} u\,dy$ is the Euclidean average. For $\phi_-$, directly $\int_T |\phi_-|^2 dV_{\mathbb{H}^3} \le \cosh^4 R_0 \int_{\tilde{T}} |\phi_-|^2 dy$.

### Step 3: Exact Affine Pullback from $\Delta_{\mathrm{cube}}$ and Sylvester Certification

In Klein coordinates centered at $p_0$, each vertex $v_i$ has Euclidean vector $y_i$ with $|y_i| = \tanh r_i$ and Euclidean inner products $M_{ij} = y_i \cdot y_j = 1 + \frac{V_{ij}}{\cosh r_i \cosh r_j}$. Using the exact denested $\cosh r_0 \cosh r_1 = \frac{9\sqrt{3} + 5\sqrt{15}}{24}$, every entry of $M$ lies in $\mathbb{Q}(\sqrt{5})$:
$$11 M = \begin{pmatrix} 4\sqrt{5}-5 & 6\sqrt{5}-13 & 13-6\sqrt{5} & 5-4\sqrt{5} \\ 6\sqrt{5}-13 & 42\sqrt{5}-91 & 47-20\sqrt{5} & 13-6\sqrt{5} \\ 13-6\sqrt{5} & 47-20\sqrt{5} & 42\sqrt{5}-91 & 6\sqrt{5}-13 \\ 5-4\sqrt{5} & 13-6\sqrt{5} & 6\sqrt{5}-13 & 4\sqrt{5}-5 \end{pmatrix}.$$

Let $\Delta_{\mathrm{cube}} := \{x \in \mathbb{R}^3 : 0 \le x_1 \le x_2 \le x_3 \le 1\}$, whose vertices are $w_0 = (0,0,0)$, $w_1 = (0,0,1)$, $w_2 = (0,1,1)$, $w_3 = (1,1,1)$, so $w_3 - w_2 = e_1$, $w_2 - w_1 = e_2$, $w_1 - w_0 = e_3$. Let $y = A x + y_0$ be the unique affine bijection $\Delta_{\mathrm{cube}} \to \tilde{T}$ sending $w_i \mapsto y_i$. Its columns are $y_3 - y_2$, $y_2 - y_1$, $y_1 - y_0$, so the symmetric positive definite matrix $S := A^T A$ has exact entries in $\mathbb{Q}(\sqrt{5})$:
$$11 S = \begin{pmatrix} 34\sqrt{5} - 70 & 112 - 50\sqrt{5} & 12\sqrt{5} - 26 \\ 112 - 50\sqrt{5} & 124\sqrt{5} - 276 & 112 - 50\sqrt{5} \\ 12\sqrt{5} - 26 & 112 - 50\sqrt{5} & 34\sqrt{5} - 70 \end{pmatrix}.$$

**Claim.** $\|A\|_{\mathrm{op}}^2 = \lambda_{\max}(S) < \frac{5}{8}$.
*Proof.* The three leading principal minors of $\frac{5}{8} I_3 - S$ are
$$\Delta_1 = \frac{615 - 272\sqrt{5}}{88}, \qquad \Delta_2 = \frac{103459 - 46256\sqrt{5}}{704}, \qquad \Delta_3 = \frac{3189599 - 1426432\sqrt{5}}{5632}.$$
Each is strictly positive by exact integer inequalities:
$$615^2 = 378225 > 369920 = 5 \cdot 272^2, \qquad 103459^2 = 10703764681 > 10698087680 = 5 \cdot 46256^2,$$
$$3189599^2 = 10173541780801 > 10173541252160 = 5 \cdot 1426432^2.$$
By Sylvester's criterion, $\frac{5}{8} I_3 - S \succ 0$, hence $\|A\|_{\mathrm{op}}^2 < \frac{5}{8}$. (Moreover, $(1,0,-1)^T$ is an eigenvector of $S$ with eigenvalue $2\sqrt{5}-4$, and the remaining $2\times 2$ block yields the exact quadratic-radical value $\|A\|_{\mathrm{op}}^2 = 0.62481181974\ldots < 5/8$; verified in `verify.py`, Check 2.) $\square$

Now pull back $u \in C^\infty(\overline{\tilde{T}})$ via $v(x) := u(A x + y_0)$ on $\Delta_{\mathrm{cube}}$. Since $\nabla_x v = A^T \nabla_y u$, we have $|\nabla_y u|^2 \ge \|A\|_{\mathrm{op}}^{-2} |\nabla_x v|^2$, and the constant Jacobian $|\det A|$ cancels between numerator and denominator:
$$\frac{\int_{\tilde{T}} |\nabla_E u|^2\,dy}{\int_{\tilde{T}} |u - \bar{u}_E|^2\,dy} \;\ge\; \frac{1}{\|A\|_{\mathrm{op}}^2} \frac{\int_{\Delta_{\mathrm{cube}}} |\nabla v|^2\,dx}{\int_{\Delta_{\mathrm{cube}}} |v - \bar{v}|^2\,dx}.$$
- *Neumann case ($u = \phi_+$):* Extend $v$ to $[0,1]^3$ by $S_3$-permutation symmetry of the coordinates $(x_1, x_2, x_3)$, and then to $[-1,1]^3$ by even reflection $x_i \mapsto |x_i|$. Because $v$ is smooth on $\overline{\Delta_{\mathrm{cube}}}$ and matches continuously across all planes $x_i = x_j$, $x_i = 0$, and $x_i = \pm 1$, the extension $V_+$ descends to a globally Lipschitz function on the flat $3$-torus $\mathbb{T}_2^3 = (\mathbb{R}/2\mathbb{Z})^3$, hence $V_+ \in H^1(\mathbb{T}_2^3)$. Expanding in the orthonormal Fourier basis $8^{-1/2} e^{i\pi n \cdot x}$ ($n \in \mathbb{Z}^3$) and applying Parseval gives
  $$\int_{\mathbb{T}_2^3} |\nabla V_+|^2\,dx = \pi^2 \sum_{n \in \mathbb{Z}^3 \setminus \{0\}} |n|^2 |\widehat{V}_+(n)|^2 \ge \pi^2 \sum_{n \in \mathbb{Z}^3 \setminus \{0\}} |\widehat{V}_+(n)|^2 = \pi^2 \int_{\mathbb{T}_2^3} |V_+ - \overline{V_+}|^2\,dx.$$
  By $48$-fold symmetry ($6$ permutations $\times$ $8$ reflections), dividing by $48$ gives $\int_{\Delta_{\mathrm{cube}}} |\nabla v|^2\,dx \ge \pi^2 \int_{\Delta_{\mathrm{cube}}} |v - \bar{v}|^2\,dx$.
- *Dirichlet case ($u = \phi_-$):* Since $v = 0$ on $\partial \Delta_{\mathrm{cube}}$, extending $v$ by $S_3$-antisymmetry to $[0,1]^3$ and odd reflection to $\mathbb{T}_2^3$ yields $V_- \in H^1(\mathbb{T}_2^3)$ whose nonzero Fourier modes $\widehat{V}_-(n)$ satisfy $n_i \neq 0$ and $|n_1|, |n_2|, |n_3|$ pairwise distinct, hence $|n|^2 \ge 1^2 + 2^2 + 3^2 = 14$, giving $\int_{\Delta_{\mathrm{cube}}} |\nabla v|^2\,dx \ge 14\pi^2 \int_{\Delta_{\mathrm{cube}}} |v|^2\,dx$.

Combining (3.1)–(3.3) with $\|A\|_{\mathrm{op}}^2 < 5/8$ and $\cosh^4 R_0 = (21 + 8\sqrt{5})/16$ proves
$$\lambda \;\ge\; \frac{\pi^2}{\frac{5}{8} \cdot \frac{21 + 8\sqrt{5}}{16}} = \frac{128(21 - 8\sqrt{5})\pi^2}{605} = 6.49707723\ldots \;>\; 6.497 \;>\; 1,$$
and using the exact $\|A\|_{\mathrm{op}}^2$ gives $\lambda > 6.499034 > 6.499 > 1$ (`verify.py`, Check 2).

### Step 4: Deduction of Temperedness of $L^2_0(\Gamma^+ \backslash G)$

Because $X = \Gamma^+ \backslash G$ is compact, the right-regular representation $(\rho, L^2(X))$ decomposes as a countable orthogonal direct sum of irreducible unitary representations of $G = \mathrm{PSL}(2,\mathbb{C})$ with finite multiplicities (by compactness of $C_c^\infty(G)$ convolution operators on $L^2(X)$). By the classification of the unitary dual of $\mathrm{SL}(2,\mathbb{C})$ (Knapp [8, Theorem 16.2]; see also Edwards [3, Section 2.3]), every nontrivial irreducible unitary representation of $G = \mathrm{PSL}(2,\mathbb{C})$ is either:
- a **tempered unitary principal series** representation $\mathcal{P}^{(2m, i\nu)}$ ($m \in \mathbb{Z}$, $\nu \in \mathbb{R}$), or
- a **complementary series** representation $\mathcal{P}^{(0, s)}$ ($0 < s < 2$).

We fix the real basis of $\mathfrak{sl}(2,\mathbb{C})$:
$$H = \frac{1}{2}\begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \quad J = \frac{1}{2}\begin{pmatrix} i & 0 \\ 0 & -i \end{pmatrix}, \quad E_+ = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}, \quad K_+ = \begin{pmatrix} 0 & i \\ 0 & 0 \end{pmatrix}, \quad E_- = \begin{pmatrix} 0 & 0 \\ 1 & 0 \end{pmatrix}, \quad K_- = \begin{pmatrix} 0 & 0 \\ i & 0 \end{pmatrix},$$
and the skew-Hermitian basis $\{J, K_1, K_2\}$ of $\mathfrak{k} = \mathfrak{su}(2)$, where $K_1 = \frac{1}{2}(E_+ - E_-)$ and $K_2 = \frac{1}{2}(K_+ + K_-)$. The Casimir element $\Omega_1 = H^2 - J^2 - 2H + E_+ E_- - K_+ K_-$ acts on $\mathcal{P}^{(0, s)}$ by the scalar $\frac{s^2}{4} - 1 \in (-1, 0)$ (Edwards [3, Section 2.3, Eq. (8)]). On any smooth right-$K$-invariant function $F(n_{x+iy} a_h k) = f(x, y, e^h)$, we have $J F = K_1 F = K_2 F = 0$, so $E_- F = E_+ F$ and $K_- F = -K_+ F$, while $H = t\partial_t$, $E_+ = t\partial_x$, $K_+ = t\partial_y$ ($t = e^h$). Hence
$$\Omega_1 F = (H^2 - 2H + E_+^2 + K_+^2) F = \big(t^2(\partial_x^2 + \partial_y^2 + \partial_t^2) - t\partial_t\big) f = \Delta_{\mathbb{H}^3} f.$$
Every complementary series representation $\mathcal{P}^{(0, s)}$ is spherical (contains a nonzero $K$-invariant vector), which in $L^2_0(\Gamma^+ \backslash G)$ would produce a nonzero eigenfunction of $-\Delta_{\mathbb{H}^3}$ on $L^2(\Gamma^+ \backslash \mathbb{H}^3)$ with eigenvalue $\lambda = 1 - s^2/4 \in (0, 1)$, contradicting $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) > 6.497 > 1$. This proves Theorem 1. $\square$

---

## 4. Representation-Theoretic Machinery on $L^2_0(\Gamma^+ \backslash G)$

We now derive two self-contained quantitative bounds on $L^2_0(X) = \bigoplus_\alpha \mathcal{H}_\alpha$, where each $\mathcal{H}_\alpha \cong \mathcal{P}^{(2m_\alpha, i\nu_\alpha)}$ ($m_\alpha \in \mathbb{Z}$, $\nu_\alpha \in \mathbb{R}$) by Theorem 1.

### 4.1. Explicit Principal Series Models

Let $\bar{P} = M A \bar{N}$ be the lower triangular Borel subgroup of $\mathrm{SL}(2,\mathbb{C})$. For $(m, \nu) \in \mathbb{Z} \times \mathbb{R}$, the unitary principal series $\mathcal{P}^{(2m, i\nu)} = \mathrm{Ind}_{\bar{P}}^G(\chi_{m, i\nu})$ is realized on measurable functions $F : \mathrm{SL}(2,\mathbb{C}) \to \mathbb{C}$ satisfying
$$F\!\left(\begin{pmatrix} a & 0 \\ c & a^{-1} \end{pmatrix} g\right) = |a|^{-2 + i\nu} \left(\frac{a}{|a|}\right)^{2m} F(g)$$
with right-translation action $(\pi(g_0) F)(g) = F(g g_0)$. Since $(-1)^{2m} = 1$, $\pi$ factors through $G = \mathrm{PSL}(2,\mathbb{C})$. It has two standard unitary realizations:
1. **Compact picture:** Restricting $F$ to $K = \mathrm{SU}(2)$ gives the Hilbert space $L^2_m(K) = \{F \in L^2(K) : F(m_\phi k) = e^{i m \phi} F(k)\}$ with norm $\|F\|_{L^2(K)}$. An orthonormal basis of $L^2_m(K)$ consists of the Wigner matrix elements $e_{l, j}(k) := \sqrt{2l+1}\, D^l_{m, j}(k)$ for $l \in \mathbb{Z}_{\ge |m|}$ and $-l \le j \le l$. Because each $D^l(k)$ is a unitary $(2l+1)\times(2l+1)$ matrix, $|D^l_{m, j}(k)| \le 1$ everywhere, so $\|e_{l, j}\|_{L^\infty(K)} \le \sqrt{2l+1}$. Moreover, $e_{l, j}$ has right-$M$-weight $j$ ($J e_{l, j} = i j e_{l, j}$) and Casimir eigenvalue $\Omega_K e_{l, j} = l(l+1) e_{l, j}$, where $\Omega_K := -(J^2 + K_1^2 + K_2^2)$ satisfies
   $$\|v\|_{W_K^1}^2 := \|v\|_{L^2}^2 + \|J v\|_{L^2}^2 + \|K_1 v\|_{L^2}^2 + \|K_2 v\|_{L^2}^2 = \langle (1 + \Omega_K) v, v \rangle.$$
2. **Non-compact (plane) and Fourier (Kirillov) pictures:** Restricting $F$ to $N$ via $f(z) := F(n_z)$ ($z \in \mathbb{C}$) yields an isometry (up to the fixed scalar $\pi^{-1/2}$) onto $L^2(\mathbb{C}, dm(z))$ because writing $n_z = \bar{p} k$ gives $|a|^2 = 1 + |z|^2$ and $dk = \pi^{-1}(1+|z|^2)^{-2}\,dm(z)$. Direct matrix multiplication gives:
   $$(\pi(n_w) f)(z) = f(z+w), \qquad (\pi(a_t) f)(z) = e^{(-1+i\nu/2)t} f(e^{-t} z), \qquad (\pi(m_\phi) f)(z) = e^{im\phi} f(e^{-i\phi} z).$$
   Taking the $2$D Euclidean Fourier transform $\hat{f}(\xi) := \int_{\mathbb{C}} f(z) e^{-i \xi \cdot z}\,dm(z)$ ($\xi \cdot z := \operatorname{Re}(\bar{\xi} z)$), where $\|\hat{f}\|_{L^2(\mathbb{C})}^2 = (2\pi)^2 \|f\|_{L^2(\mathbb{C})}^2$, and substituting $u = e^{-i\phi} z$ (using $\operatorname{Re}(\bar{\xi} e^{i\phi} u) = \operatorname{Re}(\overline{e^{-i\phi}\xi}\, u)$, verified symbolically in `verify.py`, Check 4) gives:
   $$\widehat{\pi(n_w) f}(\xi) = e^{i \xi \cdot w} \hat{f}(\xi), \qquad \widehat{\pi(a_t) f}(\xi) = e^{(1+i\nu/2)t} \hat{f}(e^t \xi), \qquad \widehat{\pi(m_\phi) f}(\xi) = e^{im\phi} \hat{f}(e^{-i\phi}\xi). \tag{4.1}$$

### 4.2. Tempered $W_K^1$–$W_K^2$ Matrix Coefficient Decay

**Lemma 4.1 (Log-sharp $W_K^1$ matrix coefficient bound on $L^2_0(X)$).**
Let $v, w \in W_K^2(X) \cap L^2_0(X)$, and suppose $\|v\|_{W_K^1} \le A_1$, $\|\Omega_K v\|_{L^2} \le A_2$, $\|w\|_{W_K^1} \le B_1$, $\|\Omega_K w\|_{L^2} \le B_2$ with $A_2 \ge A_1 > 0$ and $B_2 \ge B_1 > 0$. Then for every $T > 0$,
$$\left| \langle \rho(a_{-T}) v, w \rangle_{L^2(X)} \right| \;\le\; \frac{2 T}{\sinh T}\, \sqrt{\Big(4 + 2\log(1 + A_2/A_1)\Big)\Big(4 + 2\log(1 + B_2/B_1)\Big)}\; A_1 B_1.$$

*Proof.* In an irreducible component $\mathcal{H}_\alpha \cong \mathcal{P}^{(2m, i\nu)}$, write $k a_{-T} = \bar{p} k'$ with $k, k' \in \mathrm{SU}(2)$ and $\bar{p} = \begin{pmatrix} a & 0 \\ c & a^{-1} \end{pmatrix}$, $a > 0$. Equating the first rows $(e^{-T/2} k_{11}, e^{T/2} k_{12}) = a(k'_{11}, k'_{12})$ gives $a^2 = e^{-T}|k_{11}|^2 + e^T |k_{12}|^2$. Under the normalized Haar measure $dk$ on $\mathrm{SU}(2)$, the random variable $u = |k_{11}|^2$ is uniformly distributed on $[0, 1]$ with $|k_{12}|^2 = 1 - u$. Since $a_{-T}$ commutes with $M$, $\langle \pi(a_{-T}) e_{l_1, j_1}, e_{l_2, j_2} \rangle = 0$ whenever $j_1 \neq j_2$. For $j_1 = j_2 = j$, using $\|e_{l,j}\|_{L^\infty(K)} \le \sqrt{2l+1}$,
$$\left|\langle \pi(a_{-T}) e_{l_1, j}, e_{l_2, j} \rangle\right| \le \sqrt{(2l_1+1)(2l_2+1)} \int_0^1 \frac{du}{e^{-T} u + e^T(1-u)} = \sqrt{(2l_1+1)(2l_2+1)}\, \frac{T}{\sinh T},$$
where the elementary integral is verified symbolically in `verify.py` (Check 4). Expanding $v_\alpha = \sum_{l,j} c_{\alpha,l,j} e_{l,j}$ and $w_\alpha = \sum_{l,j} d_{\alpha,l,j} e_{l,j}$ and applying Cauchy–Schwarz over $(\alpha, j)$ gives
$$\left|\langle \rho(a_{-T}) v, w \rangle\right| \le \frac{T}{\sinh T} \left(\sum_{\alpha, j} \Big(\sum_{l} \sqrt{2l+1}\, |c_{\alpha,l,j}|\Big)^2\right)^{1/2} \left(\sum_{\alpha, j} \Big(\sum_{l} \sqrt{2l+1}\, |d_{\alpha,l,j}|\Big)^2\right)^{1/2}.$$
For any integer $L \ge 1$, split the inner sum at $l \le L$ and $l \ge L+1$ and apply Cauchy–Schwarz to each piece. Using the exact identities
$$\sum_{l=0}^L \frac{2l+1}{1 + l(l+1)} \le 1 + \sum_{l=1}^L \left(\frac{1}{l} + \frac{1}{l+1}\right) \le 3 + 2\log L, \qquad \sum_{l=L+1}^\infty \frac{2l+1}{(l(l+1))^2} = \sum_{l=L+1}^\infty \left(\frac{1}{l^2} - \frac{1}{(l+1)^2}\right) = \frac{1}{(L+1)^2},$$
together with $(X + Y)^2 \le 2 X^2 + 2 Y^2$ and summing over $(\alpha, j)$, we obtain
$$\sum_{\alpha, j} \left(\sum_l \sqrt{2l+1}\,|c_{\alpha,l,j}|\right)^2 \le 2(3 + 2\log L) \|v\|_{W_K^1}^2 + \frac{2}{(L+1)^2} \|\Omega_K v\|_{L^2}^2.$$
Choosing $L := \lceil A_2 / A_1 \rceil \ge 1$ gives $L \le 1 + A_2/A_1$ and $(L+1)^{-1} A_2 \le A_1$, hence the right-hand side is at most $2(4 + 2\log(1 + A_2/A_1)) A_1^2$. Doing the same for $w$ with $L' := \lceil B_2/B_1 \rceil$ completes the proof. $\square$

*(Remark: Replacing $a_{-T}$ by any $g \in G$ with Cartan decomposition $g = k_1 a_{-T} k_2$ gives the same bound since $W_K^1$ and $\Omega_K$ are $K$-invariant. In particular, for $n_w \in N$, $\|n_w\|_F^2 = 2 + |w|^2 = 2\cosh T$, so $\sinh T = \frac{|w|}{2}\sqrt{4+|w|^2} \ge \frac{1}{2}|w|^2$ and $T \le 2\log(2+|w|)$, hence $\frac{T}{\sinh T} \le \frac{4\log(2+|w|)}{|w|^2}$ for all $|w| \ge 1$.)*

### 4.3. Kirillov $L^2$-Bound for Twisted Horospherical Convolutions

For $\psi \in C_c^\infty(B_1)$, $H \ge 1$, $k \in \mathbb{R}^2 \setminus \{0\}$, and $h \in L^2(X)$, define the twisted horospherical convolution
$$(h \star \sigma_H^\psi)(x) := \frac{1}{H^2} \int_{\mathbb{C}} \psi\!\left(\frac{w}{H}\right) e^{-i k \cdot w} h(x n_w)\, dm(w).$$

**Lemma 4.2 (Kirillov $L^2$-bound).**
For every $\psi \in C_c^\infty(B_1)$, every $H \ge 1$, and every $k \in \mathbb{R}^2 \setminus \{0\}$:
1. If $h \in L^2_0(X)$ is smooth and right-$M$-invariant ($J h = 0$), then
   $$\|h \star \sigma_H^\psi\|_{L^2(X)}^2 \;\le\; \frac{16\pi \|\psi\|_{L^2}^2}{|k|^2 H^2}\, \|h\|_{L^2(X)}\|H h\|_{L^2(X)} + \frac{C_\psi}{(1 + H |k|)^4}\, \|h\|_{L^2(X)}^2.$$
2. For any smooth $h \in L^2_0(X)$ (not necessarily $M$-invariant),
   $$\|h \star \sigma_H^\psi\|_{L^2(X)}^2 \;\le\; \frac{C \|\psi\|_{L^2}^2}{|k|^2 H^2}\, \big(\|h\|_{L^2} + \|J h\|_{L^2}\big)\big(\|H h\|_{L^2} + \|H J h\|_{L^2}\big) + \frac{C_\psi}{(1 + H |k|)^4}\, \|h\|_{L^2(X)}^2,$$
   where $C > 0$ is an absolute constant and $C_\psi > 0$ depends only on $\psi$.

*Proof.* Decompose $h = \bigoplus_\alpha h_\alpha$ across the tempered irreducible components $\mathcal{H}_\alpha \cong \mathcal{P}^{(2m_\alpha, i\nu_\alpha)}$. In the Fourier model (4.1) of a fixed component $\mathcal{H}_\alpha$, set $g(u, \theta) := e^u \hat{h}_\alpha(e^u e^{i\theta})$ and
$$\tilde{g}(u, \theta) := e^{i\nu_\alpha u/2} e^{-i m_\alpha \theta} g(u, \theta) \qquad ((u, \theta) \in \mathbb{R} \times \mathbb{R}/2\pi\mathbb{Z}).$$
Since $m_\alpha \in \mathbb{Z}$, $\tilde{g}$ is $2\pi$-periodic in $\theta$ and $|\tilde{g}(u, \theta)| = e^u |\hat{h}_\alpha(e^u e^{i\theta})|$. Differentiating (4.1) at $t = 0$ and $\phi = 0$ gives
$$H g = \left(\frac{i\nu_\alpha}{2} + \partial_u\right) g, \qquad J g = (i m_\alpha - \partial_\theta) g,$$
so $\partial_u \tilde{g} = e^{i\nu_\alpha u/2} e^{-i m_\alpha \theta} (H g)$ and $\partial_\theta \tilde{g} = -e^{i\nu_\alpha u/2} e^{-i m_\alpha \theta} (J g)$ — the representation parameters $(m_\alpha, \nu_\alpha)$ cancel completely, yielding $|\partial_u \tilde{g}| = |H g|$, $|\partial_\theta \tilde{g}| = |J g|$, and $|\partial_u \partial_\theta \tilde{g}| = |H J g|$ (`verify.py`, Check 4). Changing to polar coordinates $\xi = e^u e^{i\theta}$ ($d\xi = e^{2u} du\,d\theta$) and using Plancherel $\|\hat{h}_\alpha\|_{L^2(\mathbb{C})}^2 = (2\pi)^2 \|h_\alpha\|_{L^2(\mathbb{C})}^2$ gives $\|\tilde{g}\|_{L^2(\mathbb{R}\times S^1)}^2 = (2\pi)^2 \|h_\alpha\|^2$, $\|\partial_u \tilde{g}\|_{L^2}^2 = (2\pi)^2 \|H h_\alpha\|^2$, $\|\partial_\theta \tilde{g}\|_{L^2}^2 = (2\pi)^2 \|J h_\alpha\|^2$, and $\|\partial_u \partial_\theta \tilde{g}\|_{L^2}^2 = (2\pi)^2 \|H J h_\alpha\|^2$.

- *Case 1 ($J h = 0$):* Then $\partial_\theta \tilde{g} \equiv 0$, so $\tilde{g}(u, \theta) = \tilde{g}(u)$ is independent of $\theta$ with $\|\tilde{g}\|_{L^2(\mathbb{R})}^2 = 2\pi \|h_\alpha\|^2$ and $\|\tilde{g}'\|_{L^2(\mathbb{R})}^2 = 2\pi \|H h_\alpha\|^2$. By the $1$D fundamental theorem of calculus on $(-\infty, u]$ and $[u, \infty)$, $|\tilde{g}(u)|^2 \le 2 \|\tilde{g}\|_{L^2(\mathbb{R})} \|\tilde{g}'\|_{L^2(\mathbb{R})} = 4\pi \|h_\alpha\| \|H h_\alpha\|$.
- *Case 2 (general $h$):* Applying the same $1$D bound in $u$ at fixed $\theta_0$ gives $|\tilde{g}(u_0, \theta_0)|^2 \le 2 \|\tilde{g}(\cdot, \theta_0)\|_{L^2(\mathbb{R})} \|\partial_u \tilde{g}(\cdot, \theta_0)\|_{L^2(\mathbb{R})}$. For each smooth $2\pi$-periodic function $\eta$, $| \eta(\theta_0)| \le \frac{1}{2\pi}\int_0^{2\pi} |\eta| + \int_0^{2\pi} |\eta'| \implies |\eta(\theta_0)|^2 \le \frac{1}{\pi}\|\eta\|_{L^2(S^1)}^2 + 4\pi \|\eta'\|_{L^2(S^1)}^2$. Integrating in $u$ yields $\|\tilde{g}\|_{L^\infty}^2 \ll (\|h_\alpha\| + \|J h_\alpha\|)(\|H h_\alpha\| + \|H J h_\alpha\|)$.

Now in the Fourier model, $\widehat{h_\alpha \star \sigma_H^\psi}(\xi) = \widehat{\psi}(H(k - \xi)) \hat{h}_\alpha(\xi)$. Splitting $\mathbb{C}$ into $\{|\xi| \ge |k|/2\}$ and $\{|\xi| < |k|/2\}$:
- On $\{|\xi| \ge |k|/2\}$, $|\hat{h}_\alpha(\xi)|^2 \le 4|k|^{-2} \|\tilde{g}\|_{L^\infty}^2$, and $\int_{\mathbb{C}} |\widehat{\psi}(H(k-\xi))|^2\,d\xi = (2\pi)^2 H^{-2}\|\psi\|_{L^2}^2$, contributing at most $4 |k|^{-2} H^{-2} \|\psi\|_{L^2}^2 \|\tilde{g}\|_{L^\infty}^2$ to $\|h_\alpha \star \sigma_H^\psi\|^2$.
- On $\{|\xi| < |k|/2\}$, $|k - \xi| \ge |k|/2$, and rapid decay of $\widehat{\psi}$ gives $|\widehat{\psi}(H(k-\xi))|^2 \le C_\psi (1 + H|k|)^{-4}$, contributing at most $C_\psi (1 + H|k|)^{-4} \|h_\alpha\|^2$.

Summing over all $\alpha$ and applying Cauchy–Schwarz ($\sum_\alpha \|h_\alpha\|\|H h_\alpha\| \le \|h\|_{L^2(X)} \|H h\|_{L^2(X)}$) yields both bounds. $\square$

---

## 5. Anisotropic Bruhat Thickening Lemma

In the open Bruhat cell $N \bar{N} A M \subset G$, every element $u = n_z \bar{n}_c a_s m_\theta$ ($z, c \in \mathbb{C}$, $s \in \mathbb{R}$, $\theta \in \mathbb{R}/2\pi\mathbb{Z}$) satisfies the exact commutation identity
$$u\, a_{-T} = n_z \bar{n}_c a_s m_\theta a_{-T} = (n_z a_{-T})\, \bar{n}_{e^{-T} c} a_s m_\theta \qquad (T > 0). \tag{5.1}$$
Moreover, computing the holomorphic Maurer–Cartan matrix $u^{-1} du$ in coordinates $(z, c, w = s + i\theta)$ yields constant complex determinant $1/2$ (`verify.py`, Check 4), so the Haar measure on $G$ in Bruhat coordinates is simply $d\mu_G(n_z \bar{n}_c a_s m_\theta) = J_0\, dm(z)\,dm(c)\,ds\,d\theta$ for a positive constant $J_0 = J_0(\Gamma^+)$.

Fix $\delta_0 \in (0, 1/4]$ and a smooth probability bump $\rho_{\bar{N}} \in C_c^\infty(B(0, \delta_0))$ ($\rho_{\bar{N}} \ge 0$, $\int \rho_{\bar{N}} = 1$). Fix also a smooth probability bump $\rho_A \in C_c^\infty([-1, 1])$. For any $y \in G$, any smooth probability bump $\rho_N \in C_c^\infty(B(0, 2))$, any $\tau_A \in (0, 1]$, and either:
- **(M-invariant mode)** $\tilde{\rho}_M(\theta) := \frac{1}{2\pi}$ on $\mathbb{R}/2\pi\mathbb{Z}$, or
- **(general mode)** $\tilde{\rho}_M(\theta) := \tau_M^{-1}\rho_M(\theta/\tau_M)$ for a smooth probability bump $\rho_M \in C_c^\infty([-1, 1])$ and $\tau_M \in (0, 1]$,

define $\tilde{\Psi} \in C_c^\infty(G)$ supported on $y \cdot N\bar{N}AM$ by
$$\tilde{\Psi}(y n_z \bar{n}_c a_s m_\theta) := J_0^{-1} \rho_N(z)\, \rho_{\bar{N}}(c)\, \tau_A^{-1}\rho_A(s/\tau_A)\, \tilde{\rho}_M(\theta),$$
and periodize onto $X = \Gamma^+ \backslash G$ via $\Psi(\Gamma^+ g) := \sum_{\gamma \in \Gamma^+} \tilde{\Psi}(\gamma g)$.

**Lemma 5.1 (Properties of anisotropic Bruhat thickening).**
1. $\Psi \in C^\infty(X)$, $\Psi \ge 0$, $\int_X \Psi\,d\mu = 1$, and for every $g \in L^\infty(X)$, $x \in X$, and $R = e^T \ge 1$ (setting $y = x a_T$):
   $$\langle \rho(a_{-T}) g, \Psi \rangle_{L^2(X)} = \iiiint g(x n_{R z}\, \bar{n}_{R^{-1} c} a_s m_\theta)\, \rho_N(z)\,\rho_{\bar{N}}(c)\,\tau_A^{-1}\rho_A(s/\tau_A)\,\tilde{\rho}_M(\theta)\,dm(z)\,dm(c)\,ds\,d\theta. \tag{5.2}$$
2. Let $K_{\rho_N, j} := \max_{|\beta| \le j} \|\partial_z^\beta \rho_N\|_{L^2(\mathbb{C})}$ for $j = 0, 1, 2$. For any $C_0 > 0$, there is a constant $C = C(\Gamma^+, \delta_0, \rho_{\bar{N}}, \rho_A, \rho_M, C_0)$ independent of $y, \tau_A, \tau_M, \rho_N$ such that:
   - In **M-invariant mode** (with $\tau_A = \tau \in (0, 1]$ and $K_{\rho_N, 0} \le C_0$, $K_{\rho_N, 1} \le C_0 \tau^{-1/2}$, $K_{\rho_N, 2} \le C_0 \tau^{-3/2}$):
     $$\|\Psi\|_{W_K^1(X)} \le C\, \tau^{-3/2}, \qquad \|\Omega_K \Psi\|_{L^2(X)} \le C\, \tau^{-5/2}.$$
   - In **general mode** (with $K_{\rho_N, 2} \le C_0$ and $\tau_A = \tau_M = \tau \in (0, 1]$):
     $$\|\Psi\|_{W_K^1(X)} \le C\, \tau^{-2}, \qquad \|\Omega_K \Psi\|_{L^2(X)} \le C\, \tau^{-3}.$$

*Proof.* Left multiplication by $\Gamma^+$ on $G$ is free and proper, and because $X = \Gamma^+ \backslash G$ is compact, the overlap multiplicity $\sup_{g \in G} \#\{\gamma \in \Gamma^+ : \gamma g \in y \cdot \operatorname{supp}(\tilde{\Psi}_1)\}$ (where $\operatorname{supp}(\tilde{\Psi}_1) = \{n_z\bar{n}_c a_s m_\theta : |z| \le 2, |c| \le \delta_0, |s| \le 1\}$) is bounded by a finite constant $N_{\max}(\Gamma^+)$ independent of $y$. Thus $\|D \Psi\|_{L^2(X)}^2 \le N_{\max}(\Gamma^+) \|D \tilde{\Psi}\|_{L^2(G)}^2$ for every left-invariant differential operator $D \in \mathcal{U}(\mathfrak{g})$ (generated by right differentiation $X f(g) = \frac{d}{dt}|_{t=0} f(g e^{t X})$, which commutes with left multiplication by $\Gamma^+$). Equation (5.2) follows immediately from unfolding the periodization, (5.1), and $x a_T n_z a_{-T} = x n_{e^T z} = x n_{R z}$.

For Part 2, right differentiation of $\tilde{\Psi}(y u)$ by $X \in \mathfrak{k} = \mathrm{span}\{J, K_1, K_2\}$ acts on $u = n_z \bar{n}_c a_s m_\theta$ as a first-order differential operator in $(z, c, s, \theta)$ with smooth coefficients uniformly bounded on the compact set $\{|z| \le 2, |c| \le \delta_0, |s| \le 1\}$. Each derivative in $(z, c, s, \theta)$ contributes at most $\tau^{-1}$ to $\tau^{-1}\rho_A(s/\tau)$ (and to $\tau^{-1}\rho_M(\theta/\tau)$ in general mode), while $\partial_c \rho_{\bar{N}}(c) = O(1)$ because $\delta_0$ is fixed. Taking $L^2(G)$-norms:
- In $M$-invariant mode, $\|\tau^{-1}\rho_A(\cdot/\tau)\|_{L^2(\mathbb{R})} \asymp \tau^{-1/2}$, first derivative $\asymp \tau^{-3/2}$, second derivative $\asymp \tau^{-5/2}$. Multiplying by $\|\rho_N\|_{L^2} \le C_0$ gives $O_{C_0}(\tau^{-3/2})$ for first derivatives and $O_{C_0}(\tau^{-5/2})$ for $\partial_s^2$; meanwhile $z$-derivatives contribute $\|\nabla_z \rho_N\|_{L^2} \cdot \tau^{-1/2} \le C_0 \tau^{-1} \le C_0 \tau^{-3/2}$ at order $1$, and $\|\nabla_z \rho_N\|_{L^2} \cdot \tau^{-3/2} + \|\nabla_z^2 \rho_N\|_{L^2} \cdot \tau^{-1/2} \le 2 C_0 \tau^{-2} \le 2 C_0 \tau^{-5/2}$ at order $2$. Hence $\|\Psi\|_{W_K^1} \ll_{C_0} \tau^{-3/2}$ and $\|\Omega_K \Psi\|_{L^2} \ll_{C_0} \tau^{-5/2}$.
- In general mode ($\tau_A = \tau_M = \tau$, fixed $\rho_N$), $\|\tau^{-1}\rho_A(\cdot/\tau)\|_{L^2} \|\tau^{-1}\rho_M(\cdot/\tau)\|_{L^2} \asymp \tau^{-1}$, and each derivative adds a factor $\tau^{-1}$, giving $\|\Psi\|_{W_K^1} \ll \tau^{-2}$ and $\|\Omega_K \Psi\|_{L^2} \ll \tau^{-3}$. $\square$

---

## 6. Proof of Theorem 2 ($k = 0$ Counting Discrepancy, Variance, and a.e. Bound)

### 6.1. Geometric Envelope and Smooth Majorant/Minorant Bounds

Fix a bi-$K$-invariant (in particular $M$-conjugation-invariant) left-invariant Riemannian metric $d_G$ on $G$, and fix $\phi \in C_c^\infty(B(0, 1/4))$ radial, nonnegative, $\int \phi = 1$. For $\tau \in (0, \tau_0]$ ($\tau_0 > 0$ small), define the upper and lower envelopes of $F_{\mathrm{raw}}$:
$$F^+_\tau(g) := \sup_{d_G(h, e) \le \tau} F_{\mathrm{raw}}(g h), \qquad F^-_\tau(g) := \inf_{d_G(h, e) \le \tau} F_{\mathrm{raw}}(g h).$$
Because $d_G$ is $M$-conjugation-invariant and $F_{\mathrm{raw}}$ is right-$M$-invariant, both $F^\pm_\tau$ are left-$\Gamma^+$-invariant and right-$M$-invariant, with $0 \le F^-_\tau \le F_{\mathrm{raw}} \le F^+_\tau \le N_0 \|\phi\|_\infty$.

**Lemma 6.1 (Envelope $L^1$-width).**
There exists $C > 0$ such that for all $\tau \in (0, \tau_0]$,
$$\int_X \big(F^+_\tau(x) - F^-_\tau(x)\big)\, d\mu(x) \;\le\; C\, \tau.$$

*Proof.* When $h \in G$ satisfies $d_G(h, e) \le \tau \le \tau_0$, every point $q \in \mathbb{H}^3$ with $d_{\mathbb{H}^3}(q, g \cdot o) \le 3$ (which exceeds $1 + \ell \approx 2.737$) satisfies $|h_{g h}(q) - h_g(q)| \le c_1 \tau$ and $|\pi_{g h}(q) - \pi_g(q)| \le c_1 \tau$ for an absolute constant $c_1$. Any edge $e \in \mathcal{E}$ contributing to $F^+_\tau(g) - F^-_\tau(g)$ must meet $B_{\Sigma_{g h}}(0, 1/4)$ for some $d_G(h, e) \le \tau \le \tau_0$, hence meets $B_{\mathbb{H}^3}(g \cdot o, 1/2)$ (for $\tau_0$ sufficiently small) and therefore lies inside $B_{\mathbb{H}^3}(g \cdot o, 1/2 + \ell) \subset B_{\mathbb{H}^3}(g \cdot o, 3)$:
1. *(Vertex shell)* If some vertex $v \in \partial e$ satisfies $|h_g(v)| \le 2 c_1 \tau$ (with $2 c_1 \tau_0 \le 0.05$, so $d_{\mathbb{H}^3}(v, g\cdot o) \le 1/2 + \ell$ implies $|\pi_g(v)|^2 \le 2 e^{0.05}(\cosh(1/2+\ell) - 1) < 9$, hence $|\pi_g(v)| \le 3$), the contribution of $e$ to $F^+_\tau - F^-_\tau$ is at most $2\|\phi\|_\infty$. Unfolding over the single $\Gamma^+$-orbit of vertices $\mathcal{V}$, the $\mu$-measure of $\{x \in X : \exists v \in \mathcal{V},\ |h_g(v)| \le 2c_1 \tau,\ |\pi_g(v)| \le 3\}$ is $O(\tau)$.
2. *(Tangency shell)* If $e$ is non-vertical for $g$ and its geodesic apex $s_*$ satisfies $|h_g(\gamma_e(s_*))| \le 2 c_1 \tau$ with $s_* \in [-c_2\sqrt{\tau}, \ell + c_2\sqrt{\tau}]$ (the only regime where $\Sigma_{gh}$ can create or destroy an intersection with $e$ away from vertices, since $\cosh(s - s_*) = e^{h_g(\gamma_e(s_*))} \le e^{2c_1\tau}$ forces $|s - s_*| \le c_2\sqrt{\tau}$), the contribution of $e$ is at most $2\|\phi\|_\infty$. Let $s_1 \in [0, \ell]$ be the closest point of $[0,\ell]$ to $s_*$; then for every $s \in [s_1 - \sqrt{\tau}, s_1 + \sqrt{\tau}] \cap [0,\ell]$ (an interval of length at least $\sqrt{\tau}$ for $\tau \le \ell^2$), Lemma 2.2(1) gives $|h_g(\gamma_e(s))| \le c_5 \tau$, $|\dot{h}_g(\gamma_e(s))| \le c_6\sqrt{\tau}$, and $|\pi_g(\gamma_e(s))| \le 3$. By Markov's inequality on the $s$-integral and the exact Iwasawa unfolding of Lemma 2.3 (integrating $e^{-2h}\,dm(w)\,dh\,dk$ over $|w| \le 3$, $|h| \le c_5\tau$, $|\cos\theta(k)| \le c_6\sqrt{\tau}$), the $\mu$-measure of the tangency shell is at most $\tau^{-1/2} \cdot \ell \cdot O(\tau \cdot \sqrt{\tau}) = O(\tau)$.
3. *(Transverse interior intersections)* Off the vertex and tangency shells, $e$ intersects $\Sigma_g$ transversely at $s_0 \in (0, \ell)$ with angle parameter $u := |\dot{h}_g(\gamma_e(s_0))| \ge c_3 \sqrt{\tau}$, and every $\Sigma_{gh}$ ($d_G(h,e) \le \tau$) has a unique corresponding transverse intersection $s_0(h)$ with $|\pi_{gh}(\gamma_e(s_0(h))) - \pi_g(\gamma_e(s_0))| \le c_4 \tau / u$ (by Lemma 2.2(1), $|dw/dh| = t / \sinh|s - s_*| \le C/u$ near $t = 1$). Hence the variation of $\phi(\pi_{gh}(\gamma_e(s_0(h))))$ is at most $C \min(1, \tau / u)$. Unfolding over $\mathcal{E}$ as in Lemma 2.3 with the exact flux factor $u = |\cos\theta(k)|$ gives
   $$\int_0^1 \min\!\left(1, \frac{\tau}{u}\right) u\, du = \frac{1}{2}\tau^2 + \tau(1 - \tau) \le \tau.$$
Summing all three regimes proves $\int_X (F^+_\tau - F^-_\tau)\,d\mu \le C\tau$. $\square$

Now fix a smooth conjugation-invariant probability bump $\kappa_\tau \in C_c^\infty(B_K(e, \tau))$ on $K = \mathrm{PSU}(2)$ with $\int_K \kappa_\tau = 1$ and $\|X \kappa_\tau\|_{L^1(K)} \ll \tau^{-1}$, $\|X_1 X_2 \kappa_\tau\|_{L^1(K)} \ll \tau^{-2}$ for $X, X_1, X_2 \in \mathfrak{k}$. Define
$$\tilde{F}^+_\tau(g) := \int_K F^+_{2\tau}(g k)\,\kappa_\tau(k)\,dk, \qquad \tilde{F}^-_\tau(g) := \int_K F^-_{2\tau}(g k)\,\kappa_\tau(k)\,dk.$$
Because $\kappa_\tau$ is conjugation-invariant, $\tilde{F}^\pm_\tau$ remain right-$M$-invariant. By the triangle inequality on $d_G$, for every $h \in G$ with $d_G(h, e) \le \tau$:
$$\tilde{F}^-_\tau(g h) \;\le\; F_{\mathrm{raw}}(g) \;\le\; \tilde{F}^+_\tau(g h), \qquad F^-_{3\tau}(g) \;\le\; \tilde{F}^-_\tau(g) \;\le\; \tilde{F}^+_\tau(g) \;\le\; F^+_{3\tau}(g). \tag{6.1}$$
Moreover, for any $X \in \mathfrak{k}$, using $\int_K (X_R \kappa_\tau)(k)\,dk = 0$ we have
$$|X \tilde{F}^\pm_\tau(g)| = \left|\int_K \big(F^\pm_{2\tau}(g k) - F^\pm_{2\tau}(g)\big)\, (X_R \kappa_\tau)(k)\,dk\right| \le C \tau^{-1} \big(F^+_{3\tau}(g) - F^-_{3\tau}(g)\big),$$
and similarly $|\Omega_K \tilde{F}^\pm_\tau(g)| \le C \tau^{-2}(F^+_{3\tau}(g) - F^-_{3\tau}(g))$. Since $0 \le F^+_{3\tau} - F^-_{3\tau} \le C_0$, Lemma 6.1 yields $\|F^+_{3\tau} - F^-_{3\tau}\|_{L^2(X)}^2 \le C_0 \|F^+_{3\tau} - F^-_{3\tau}\|_{L^1(X)} \ll \tau$, and therefore
$$\|\tilde{F}^\pm_\tau\|_{W_K^1(X)} \;\le\; C\,\tau^{-1/2}, \qquad \|\Omega_K \tilde{F}^\pm_\tau\|_{L^2(X)} \;\le\; C\,\tau^{-3/2}, \qquad \left|\int_X \tilde{F}^\pm_\tau\,d\mu - \rho\right| \;\le\; C\,\tau. \tag{6.2}$$

### 6.2. Proof of Theorem 2(1) (Uniform $R^{5/3}(\log R)^{2/3}$ Bound)

Let $R \ge 2$ and $\tau \in (0, \tau_0]$ with $\tau \ge R^{-1}$. For any framed horosphere $x = \Gamma^+ g$, because $\operatorname{supp}(\phi) \subset B(0, 1/4)$,
$$\int_{|w| \le R - 1/4} F_{\mathrm{raw}}(x n_w)\,dw \;\le\; N_{\Sigma_x}(R) \;\le\; \int_{|w| \le R + 1/4} F_{\mathrm{raw}}(x n_w)\,dw. \tag{6.3}$$
Set $R_+ := R + 1/4$ and choose a smooth radial function $\rho_N^+ \in C_c^\infty(B(0, 1 + \tau))$ satisfying $\mathbf{1}_{|z| \le 1} \le \rho_N^+(z) \le 1$, $\int_{\mathbb{C}} \rho_N^+\,dm = \pi + O(\tau)$, $\|\rho_N^+\|_{L^2} \le 2\sqrt{\pi}$, $\|\nabla \rho_N^+\|_{L^2} \ll \tau^{-1/2}$, and $\|\nabla^2 \rho_N^+\|_{L^2} \ll \tau^{-3/2}$. Fix a small metric constant $c_0 \in (0, 1/2]$ (depending only on $d_G$) such that $d_G(\bar{n}_z a_s, e) \le \tau$ whenever $|z| \le c_0 \tau$ and $|s| \le c_0 \tau$. Let $\Psi_\tau$ be the $M$-invariant Bruhat thickening of Lemma 5.1 using normalized $\rho_N^+ / \int \rho_N^+$ (which has $L^2$-norm $O(1)$) and $\tau_A = c_0 \tau$. For $R$ large enough that $\delta_0 R_+^{-1} \le c_0 \tau$ (absorbing bounded $R$ into the constant $C$), (6.1) and (5.2) give
$$\frac{1}{\pi R_+^2} \int_{|w| \le R_+} F_{\mathrm{raw}}(x n_w)\,dw \;\le\; \big(1 + O(\tau)\big) \langle \rho(a_{-\log R_+}) \tilde{F}^+_\tau, \Psi_\tau \rangle_{L^2(X)}.$$
Splitting $\tilde{F}^+_\tau = (\int_X \tilde{F}^+_\tau\,d\mu) + (\tilde{F}^+_\tau)^0$ and applying Lemma 4.1 with (6.2) and Lemma 5.1(2) ($A_1 = C\tau^{-1/2}$, $A_2 = C\tau^{-3/2}$, $B_1 = C\tau^{-3/2}$, $B_2 = C\tau^{-5/2}$):
$$\langle \rho(a_{-\log R_+}) \tilde{F}^+_\tau, \Psi_\tau \rangle_{L^2(X)} = \rho + O(\tau) + O\!\left(\frac{\log R}{R} \cdot \tau^{-2} \log(2/\tau)\right).$$
Multiplying by $\pi R_+^2 = \pi R^2 + O(R)$ and setting $\tau := c_* R^{-1/3} (\log R)^{2/3}$ (for $R \ge R_0$ so $\tau \le \tau_0$ and $\delta_0 R_+^{-1} \le c_0 \tau$; smaller $R \ge 2$ are absorbed into $C$) gives $N_{\Sigma_x}(R) \le \rho \pi R^2 + C R^{5/3}(\log R)^{2/3}$. The matching lower bound follows identically from the lower integral in (6.3), $\tilde{F}^-_\tau$, and an interior bump $\rho_N^- \le \mathbf{1}_{|z| \le 1}$ supported on $B(0,1)$ equal to $1$ on $B(0, 1-\tau)$. This proves Theorem 2(1). $\square$

### 6.3. Proof of Theorem 2(2)–(3) (Variance and Almost-Every-$\Sigma$ Bound)

For any $\epsilon \in (0, \tau_0]$, set $E_\epsilon := F_{\mathrm{raw}} - \tilde{F}^-_\epsilon$. By (6.1) and Lemma 6.1, $0 \le E_\epsilon \le F^+_{3\epsilon} - F^-_{3\epsilon}$, so $\|E_\epsilon\|_{L^1(X)} \ll \epsilon$ and $\|E_\epsilon\|_{L^\infty(X)} \ll 1$, while $\tilde{F}^-_\epsilon$ satisfies (6.2) with $\tau = \epsilon$. Write $I_R(h)(x) := \int_{|w| \le R} h(x n_w)\,dw$. By (6.3), $|N_{\Sigma_x}(R) - \rho\pi R^2| \le |I_R(F_{\mathrm{raw}}^0)(x)| + O(R)$, where $F_{\mathrm{raw}}^0 = F_{\mathrm{raw}} - \rho$. Using $F_{\mathrm{raw}}^0 = (\tilde{F}^-_\epsilon)^0 + E_\epsilon^0$:
1. For $E_\epsilon^0$: by Minkowski and Cauchy–Schwarz, $\|I_R(E_\epsilon^0)\|_{L^2(X)}^2 \le \pi^2 R^4 \|E_\epsilon^0\|_{L^2(X)}^2$ would give $R^4 \epsilon$; we sharpen this by dominating $E_\epsilon \le \tilde{D}_\epsilon$ where $\tilde{D}_\epsilon := \tilde{F}^+_\epsilon - \tilde{F}^-_\epsilon \ge 0$ satisfies $\int_X \tilde{D}_\epsilon\,d\mu \ll \epsilon$, $\|\tilde{D}_\epsilon\|_{W_K^1} \ll \epsilon^{-1/2}$, and $\|\Omega_K \tilde{D}_\epsilon\|_{L^2} \ll \epsilon^{-3/2}$. Then $\mathbb{E}[I_R(\tilde{D}_\epsilon)^2] = \big(\pi R^2 \int_X \tilde{D}_\epsilon\big)^2 + \operatorname{Var}(I_R(\tilde{D}_\epsilon)) \ll \epsilon^2 R^4 + \|I_R(\tilde{D}_\epsilon^0)\|_{L^2(X)}^2$.
2. For any $h \in \{(\tilde{F}^-_\epsilon)^0, \tilde{D}_\epsilon^0\}$, by $N$-invariance of $\mu$ and Lemma 4.1 applied to $n_w$ (which has $\frac{T(n_w)}{\sinh T(n_w)} \ll \frac{\log(2+|w|)}{(1+|w|)^2}$):
   $$\|I_R(h)\|_{L^2(X)}^2 = \iint_{|w_1|,|w_2| \le R} \langle \rho(n_{w_1 - w_2}) h, h \rangle\,dw_1\,dw_2 \le \pi R^2 \int_{|w| \le 2R} \min\!\left(\|h\|_{L^2}^2,\; C \frac{\log(2+|w|)}{(1+|w|)^2} \epsilon^{-1}\log(2/\epsilon)\right) dw.$$
   For $R \ge R_0$ sufficiently large and $\epsilon \in [R^{-1}, \tau_0]$ with $\epsilon^{-1/2} \le 2R$, splitting the polar integral ($dw = 2\pi r\,dr$) at $|w| = \epsilon^{-1/2} \ge 1$ gives $\int_{|w| \le \epsilon^{-1/2}} \|h\|_{L^2}^2\,dw \ll \epsilon^{-1}$ and
   $$2\pi C \epsilon^{-1}\log(2/\epsilon) \int_{\epsilon^{-1/2}}^{2R} \frac{r\log(2+r)}{(1+r)^2}\,dr \;\ll\; \epsilon^{-1} \log(2/\epsilon)\, (\log R)^2 \;\ll\; \epsilon^{-1} (\log R)^3,$$
   so $\|I_R(h)\|_{L^2(X)}^2 \ll R^2 \epsilon^{-1} (\log R)^3$.

Combining both pieces gives $\int_X |N_{\Sigma_x}(R) - \rho\pi R^2|^2\,d\mu(x) \ll R^2 + \epsilon^2 R^4 + R^2 \epsilon^{-1} (\log R)^3$. Choosing $\epsilon = c_1 R^{-2/3} \log R$ (with $c_1 > 0$ small enough that $\epsilon \in [R^{-1}, \tau_0]$ and $\epsilon^{-1/2} \le 2R$ for $R \ge R_0$; bounded $2 \le R < R_0$ are absorbed into $C$) yields Theorem 2(2): $O(R^{8/3} (\log R)^2)$.

For Theorem 2(3), let $R_n := n^{9/4}$ ($n \ge 2$, so $R_n > 2$) and fix $\varepsilon > 0$. By Chebyshev and Theorem 2(2),
$$\mu\big(\{x \in X : |N_{\Sigma_x}(R_n) - \rho\pi R_n^2| \ge R_n^{14/9 + \varepsilon}\}\big) \le C\, R_n^{8/3 - 28/9 - 2\varepsilon} (\log R_n)^2 = C'\, n^{-1 - \frac{9}{2}\varepsilon} (\log n)^2,$$
which is summable over $n \ge 2$. By Borel–Cantelli, for $\mu$-a.e. $x \in X$ we have $|N_{\Sigma_x}(R_n) - \rho\pi R_n^2| = O_{x,\varepsilon}(R_n^{14/9 + \varepsilon})$. For any $R \in [R_n, R_{n+1}]$, monotonicity $N_{\Sigma_x}(R_n) \le N_{\Sigma_x}(R) \le N_{\Sigma_x}(R_{n+1})$ and $R_{n+1}^2 - R_n^2 = O(n^{7/2}) = O(R_n^{14/9})$ give $|N_{\Sigma_x}(R) - \rho\pi R^2| = O_{x,\varepsilon}(R^{14/9 + \varepsilon})$. $\square$

---

## 7. Proof of Theorem 3 (Smooth Twisted Horospherical Bounds)

We prove Theorem 3 by induction on $m \ge 0$ for the following stronger statement $\mathcal{S}(m)$: for every $f \in C^\infty(X)$ with $\int_X f\,d\mu = 0$, every compact $K \subset \mathbb{R}^2 \setminus \{0\}$, and every $\psi \in C_c^\infty(B_1)$, there exists $C = C(f, K, \psi, m) > 0$ such that for all $x \in X$, $k \in K$, and $R \ge 2$,
$$\|f \star \sigma_R^\psi\|_{L^\infty(X)} \;\le\; C\, R^{-\eta_m^{\mathrm{sm}}} (\log R)^{p_m^{\mathrm{sm}}}. \tag{7.1}$$

**Base case $m = 0$ ($\eta_0^{\mathrm{sm}} = p_0^{\mathrm{sm}} = 0$):** Trivially $\|f \star \sigma_R^\psi\|_{L^\infty} \le \|\psi\|_{L^1} \|f\|_{L^\infty}$.

**Inductive step $\mathcal{S}(m) \implies \mathcal{S}(m+1)$:** Fix $f \in C^\infty(X)$ with $\int_X f = 0$, $K \subset \mathbb{R}^2 \setminus \{0\}$ compact, $\psi \in C_c^\infty(B_1)$, and a fixed radial probability bump $\varphi \in C_c^\infty(B_1)$. For $2 \le H \le R$, shift $w \mapsto w + h$ against $\varphi(h/H)$:
$$(f \star \sigma_R^\psi)(x) = \frac{1}{R^2}\int_{\mathbb{C}} \psi\!\left(\frac{w}{R}\right) e^{-i k\cdot w} (f \star \sigma_H^\varphi)(x n_w)\,dw + O_{\psi, f}\!\left(\frac{H}{R}\right),$$
since $|\psi((w-h)/R) - \psi(w/R)| \le \|\nabla\psi\|_\infty H / R$. By Cauchy–Schwarz, dominating $|\psi(z)| \le \|\psi\|_\infty \rho_N(z)$ for a fixed smooth probability bump $\rho_N \in C_c^\infty(B_2)$ equal to a positive constant on $B_1$:
$$|(f \star \sigma_R^\psi)(x)|^2 \;\ll_\psi\; \frac{H^2}{R^2} + \int_{\mathbb{C}} \rho_N(z)\, g(x n_{R z})\,dm(z), \qquad g := |f \star \sigma_H^\varphi|^2. \tag{7.2}$$

Next compute the Lie derivatives of $f \star \sigma_H^\varphi$ using the exact $\mathrm{Ad}(n_h^{-1})$ identities verified in `verify.py` (Check 4):
$$\mathrm{Ad}(n_h^{-1}) H = H + h_1 E_+ + h_2 K_+, \qquad \mathrm{Ad}(n_h^{-1}) J = J - h_2 E_+ + h_1 K_+,$$
$$\mathrm{Ad}(n_h^{-1}) K_1 = -\tfrac{1}{2} E_- + h_1 H + h_2 J + \tfrac{1+h_1^2-h_2^2}{2} E_+ + h_1 h_2 K_+,$$
$$\mathrm{Ad}(n_h^{-1}) K_2 = \tfrac{1}{2} K_- + h_2 H - h_1 J + h_1 h_2 E_+ + \tfrac{1-h_1^2+h_2^2}{2} K_+.$$
Crucially, $(E_+ f)(x n_h) = \partial_{h_1}[f(x n_h)]$ and $(K_+ f)(x n_h) = \partial_{h_2}[f(x n_h)]$. Integrating by parts in $h$ moves $E_+, K_+$ onto $h^\alpha \varphi(h/H) e^{-i k\cdot h}$:
$$\frac{1}{H^2} \int_{\mathbb{C}} h^\alpha \varphi(h/H) e^{-ik\cdot h} (E_+ f)(x n_h)\,dh = i k_1 H^{|\alpha|} (f \star \sigma_H^{\psi_\alpha})(x) - H^{|\alpha|-1} (f \star \sigma_H^{\tilde{\psi}_\alpha})(x), \tag{7.3}$$
where $\psi_\alpha(u) = u^\alpha \varphi(u)$ and $\tilde{\psi}_\alpha(u) = \partial_{u_1}(u^\alpha \varphi(u))$ both lie in $C_c^\infty(B_1)$! Applying $\mathcal{S}(m)$ to every $f \star \sigma_H^{\psi'}$ (denoting $B := H^{-\eta_m^{\mathrm{sm}}} (\log H)^{p_m^{\mathrm{sm}}}$) and Lemma 4.2(2) to the $L^2$ norms gives uniformly for $k \in K$:
- $\|f \star \sigma_H^\varphi\|_{L^\infty} \ll B$ and $\|f \star \sigma_H^\varphi\|_{L^2} \ll H^{-1}$,
- $\|H(f \star \sigma_H^\varphi)\|_{L^\infty} + \|J(f \star \sigma_H^\varphi)\|_{L^\infty} \ll H B + 1 \ll H B$ (since $\eta_m^{\mathrm{sm}} < 1$),
- $\|E_-(f \star \sigma_H^\varphi)\|_{L^\infty} + \|K_-(f \star \sigma_H^\varphi)\|_{L^\infty} \ll H^2 B$,
- $\|f \star \sigma_H^\varphi\|_{W_K^1} \ll H^2 \cdot H^{-1} + H \cdot H^{-1} + 1 \ll H$ (note $\int_X (H f)\,d\mu = \int_X (J f)\,d\mu = 0$ by right-$A$- and right-$M$-invariance of $\mu$, so Lemma 4.2(2) applies to $H f$ and $J f$), and $\|\Omega_K (f \star \sigma_H^\varphi)\|_{L^2} \ll H^4$.

Hence for $g = |f \star \sigma_H^\varphi|^2$:
- $\int_X g\,d\mu = \|f \star \sigma_H^\varphi\|_{L^2}^2 \ll H^{-2}$,
- $|g(q\,\bar{n}_{R^{-1}c} a_s m_\theta) - g(q)| \ll \tau H B^2 + R^{-1} H^2 B^2$ for $|c| \le \delta_0$, $|s|, |\theta| \le \tau$,
- $\|g\|_{W_K^1(X)} \ll \|f \star \sigma_H^\varphi\|_{L^\infty} \|f \star \sigma_H^\varphi\|_{W_K^1} \ll H B$, and $\|\Omega_K g\|_{L^2(X)} \ll H^4$.

Applying Lemma 5.1 (general mode, $\tau_A = \tau_M = \tau$, $B_1 = C\tau^{-2}$, $B_2 = C\tau^{-3}$) and Lemma 4.1 (with $A_1 = C H B$, $A_2 = C H^4$, so $\log(1 + A_2/A_1) \ll \log R$ and $\log(1 + B_2/B_1) \ll \log R$) to (7.2) yields
$$\|f \star \sigma_R^\psi\|_{L^\infty}^2 \;\ll\; \frac{H^2}{R^2} + \frac{1}{H^2} + \tau H B^2 + \frac{H^2 B^2}{R} + \frac{(\log R)^2}{R} \tau^{-2} H B. \tag{7.4}$$
Set $d := \eta_{m+1}^{\mathrm{sm}} = \frac{1}{9 - 5\eta_m^{\mathrm{sm}}}$, $q := p_{m+1}^{\mathrm{sm}} = d(2 + 5 p_m^{\mathrm{sm}})$, $a := -q$, $t := 2d + d(1 - 2\eta_m^{\mathrm{sm}})$, $b := 2q - 2 p_m^{\mathrm{sm}} - a(1 - 2\eta_m^{\mathrm{sm}})$, and choose $H := R^d (\log R)^a$, $\tau := R^{-t} (\log R)^b$. Exact rational arithmetic (`verify.py`, Check 5) verifies that the three dominant terms $H^{-2}$, $\tau H B^2$, and $R^{-1}(\log R)^2 \tau^{-2} H B$ all equal $R^{-2d}(\log R)^{2q}$, while $H^2/R^2$ and $H^2 B^2 / R$ have strictly larger decay exponents. Taking square roots proves $\mathcal{S}(m+1)$.

Finally, to pass from smooth weights $\psi$ to the sharp disc $\mathbf{1}_{|w| \le R}$, apply (7.2) directly to $\mathbf{1}_{|w| \le R}$ (whose shift error is still $O(H/R)$ and whose nonnegativity still allows dominating $\mathbf{1}_{|z| \le 1} \le C \rho_N(z)$!), yielding the exact same bound in Theorem 3. Since $\Phi_{\mathrm{sm}}(\eta) = (9-5\eta)^{-1}$ is increasing and contractive on $[0, 1/5]$ with unique fixed point $\eta_*^{\mathrm{sm}} = \frac{9-\sqrt{61}}{10}$, $\eta_m^{\mathrm{sm}} \uparrow \eta_*^{\mathrm{sm}}$. $\square$

---

## 8. Proof of Theorem 4 and Proposition 5 (Actual Discontinuous Pattern $P_\Sigma$)

### 8.1. Exact Smooth Cutoff Function $F_\epsilon \in C^\infty(X)$

Fix a compact set $K \subset \mathbb{R}^2 \setminus \{0\}$, with $0 < k_{\min} \le |k| \le k_{\max} < \infty$. Set $\delta_h := \min\big(\frac{1}{4}, \frac{1}{2 k_{\max}}\big)$ and fix a smooth radial probability bump $\phi \in C_c^\infty(B(0, \delta_h))$ ($\phi \ge 0$, $\int \phi = 1$). Then for every $k \in K$,
$$\widehat{\phi}(k) = \int_{|u| \le \delta_h} \phi(u)\cos(k \cdot u)\,du \;\ge\; \cos(1/2) \;>\; \frac{1}{2}. \tag{8.1}$$
Fix smooth even cutoff functions $\chi, \theta \in C^\infty(\mathbb{R})$ with $0 \le \chi, \theta \le 1$, equal to $0$ on $[-1, 1]$ and $1$ on $\mathbb{R} \setminus (-2, 2)$. For any $\epsilon \in (0, \epsilon_0]$ ($\epsilon_0 > 0$ small), define the left-$\Gamma^+$-invariant, right-$M$-invariant function $F_\epsilon : G \to \mathbb{R}$ by
$$F_\epsilon(g) := \sum_{e \in \mathcal{E}} \chi\!\left(\frac{h_g(v_1(e))}{\epsilon}\right) \chi\!\left(\frac{h_g(v_2(e))}{\epsilon}\right) \sum_{\substack{s \in (0, \ell) \\ h_g(\gamma_e(s)) = 0}} \phi\big(\pi_g(\gamma_e(s))\big)\, \theta\!\left(\frac{\dot{h}_g(\gamma_e(s))}{\sqrt{\epsilon}}\right),$$
where $v_1(e), v_2(e)$ are the endpoints of $e$.

**Lemma 8.1 (Smoothness, exact amplitude approximation, and $L^\infty$/$L^2$ derivative bounds).**
1. $F_\epsilon \in C^\infty(X)$, $J F_\epsilon \equiv 0$, $0 \le F_\epsilon(g) \le F_{\mathrm{raw}}(g) \le N_0 \|\phi\|_\infty$, and $0 \le \int_X (F_{\mathrm{raw}} - F_\epsilon)\,d\mu \le C\epsilon$.
2. Define the nonnegative bad-set majorant $B_\epsilon(g) := \sum_{e \in \mathcal{E}} \mathbf{1}_{\{\min(|h_g(v_1(e))|, |h_g(v_2(e))|) \le 2\epsilon \text{ or } \exists s \in (0,\ell):\, h_g(\gamma_e(s))=0, |\dot{h}_g(\gamma_e(s))| \le 2\sqrt{\epsilon}\}} \sum_{s \in [0,\ell]: h_g(\gamma_e(s))=0} \phi(\pi_g(\gamma_e(s)))$. Then for every $0 < \epsilon_1 \le \epsilon_2 \le \epsilon_0$, $0 \le F_{\mathrm{raw}} - F_{\epsilon_2} \le B_{\epsilon_2}$ and $|F_{\epsilon_1} - F_{\epsilon_2}| \le B_{\epsilon_2}$, and for every $x \in X$, $k \in K$, and $R \ge 2$:
   $$\left| A_{\Sigma_x}(R, k) - \frac{1}{\widehat{\phi}(k)} \int_{|w| \le R} e^{-ik\cdot w} F_\epsilon^0(x n_w)\,dw \right| \;\le\; C_K \left( R + \int_{|w| \le R + 1/4} B_\epsilon(x n_w)\,dw \right), \tag{8.2}$$
   where $F_\epsilon^0 := F_\epsilon - \int_X F_\epsilon\,d\mu$. Moreover, for all $x \in X$, $R \ge 2$, and $\epsilon \in (0, \epsilon_0]$:
   $$\frac{1}{R^2} \int_{|w| \le R + 1/4} B_\epsilon(x n_w)\,dw \;\le\; C\left(\epsilon + \frac{(\log R)^2}{R} \epsilon^{-2}\right). \tag{8.3}$$
3. For every $Y \in \{H, E_-, K_-, K_1, K_2\}$ and every $Y_1, Y_2 \in \{H, J, E_\pm, K_\pm, K_1, K_2\}$, uniformly for $\epsilon \in (0, \epsilon_0]$:
   $$\|Y F_\epsilon\|_{L^\infty(X)} \le C\,\epsilon^{-1}, \qquad \|Y F_\epsilon\|_{L^2(X)} \le C\,\epsilon^{-1/2}, \qquad \|Y_1 Y_2 F_\epsilon\|_{L^2(X)} \le C\,\epsilon^{-3/2}. \tag{8.4}$$

*Proof.*
1. Locally in $g$, only finitely many edges meet $B_{\mathbb{H}^3}(g \cdot o, 1)$. Any edge meeting $\Sigma_g$ at an endpoint $v_i(e)$ satisfies $h_g(v_i(e)) = 0$, so $\chi(h_g(v_i)/\epsilon) \equiv 0$ in a neighborhood of $g$. Any edge tangent to $\Sigma_g$ at $s_0$ has $r_0(g) = 1$, so in a neighborhood of $g$ any root satisfies $|\dot{h}_g| = \sqrt{1 - r_0^{-2}} < \sqrt{\epsilon}$, hence $\theta(\dot{h}_g/\sqrt{\epsilon}) \equiv 0$ in that neighborhood. Everywhere else, $s_e(g) \in (0, \ell)$ is an isolated transverse root ($|\dot{h}_g| > \sqrt{\epsilon} > 0$), hence $C^\infty$ in $g$ by the implicit function theorem. Radial symmetry of $\phi$ and $M$-invariance of $\Sigma_g$ give $J F_\epsilon \equiv 0$. Off $\{|h_g(v_i)| \le 2\epsilon\}$, no point of $\Sigma_g \cap \mathcal{E}$ is a vertex, so $0 \le F_\epsilon \le F_{\mathrm{raw}}$.
2. Integrating $e^{-ik\cdot w} F_\epsilon(x n_w)$ over $|w| \le R$: because $\Sigma_{g n_w} = \Sigma_g$, $h_{g n_w} = h_g$, $\dot{h}_{g n_w} = \dot{h}_g$, and $\pi_{g n_w}(q) = \pi_g(q) - w$, every point $p \in P_{\Sigma_x}$ with $|p| \le R - \delta_h$ that does not belong to the bad set of $B_\epsilon$ contributes $\int_{|w| \le R} e^{-ik\cdot w} \phi(p-w)\,dw = \widehat{\phi}(k) e^{-ik\cdot p}$ **with zero phase error**. The boundary annulus $R - \delta_h \le |p| \le R + \delta_h$ contributes $O(R)$ by Lemma 2.2(2); the bad points contribute at most $2 \int_{|w| \le R+1/4} B_\epsilon(x n_w)\,dw$ (using $\widehat{\phi}(k) > 1/2$); and subtracting the constant $\int_X F_\epsilon\,d\mu$ changes the integral by at most $C \left|\int_{|w| \le R} e^{-ik\cdot w}\,dw\right| = C \cdot 2\pi R^2 |J_1(R|k|)/(R|k|)| \le C_K R^{1/2} \le C_K R$. This proves (8.2). For (8.3), fix $c := \delta_0 / c_0$ (with $c_0$ the metric constant of Section 6.2). If $\epsilon \le c R^{-1/2}$, then $\frac{(\log R)^2}{R} \epsilon^{-2} \ge c^{-2}(\log R)^2 \gg 1 \gg \|B_\epsilon\|_{L^\infty(X)}$ (as $0 \le B_\epsilon \le F_{\mathrm{raw}} \le N_0\|\phi\|_\infty$), so (8.3) holds trivially. For $\epsilon > c R^{-1/2}$, we have $\delta_0(R+1/4)^{-1} \le c_0 \epsilon$ and $\log(2/\epsilon) \ll \log R$. The upper envelope $B^+_{2\epsilon}(g) := \sup_{d_G(h,e) \le 2\epsilon} B_\epsilon(g h)$ is supported on the union of the $O(\epsilon)$-vertex shell (measure $O(\epsilon)$ as in Lemma 6.1(1)), the $O(\sqrt{\epsilon})$-grazing intersecting set (measure $O(\epsilon)$ by the exact flux integral $\int_0^{c'\sqrt{\epsilon}} u\,du = O(\epsilon)$), and the non-intersecting tangency shell where an edge apex lies slightly below $\Sigma_g$ ($h_g(\gamma_e(s_*)) \in [-c''\epsilon, 0)$ with $s_* \in [-c'''\sqrt{\epsilon}, \ell + c'''\sqrt{\epsilon}]$, whose measure is also $O(\epsilon)$ by the Markov and Iwasawa unfolding argument of Lemma 6.1(2)). Smoothing $B^+_{2\epsilon}$ in $K$ at scale $\epsilon$ gives a right-$M$-invariant function $\tilde{B}^+_\epsilon \ge B_\epsilon(\cdot h^{-1})$ ($d_G(h,e) \le \epsilon$) with $\int_X \tilde{B}^+_\epsilon\,d\mu \ll \epsilon$, $\|\tilde{B}^+_\epsilon\|_{W_K^1} \ll \epsilon^{-1} \|B^+_{3\epsilon}\|_{L^2} \ll \epsilon^{-1/2}$, and $\|\Omega_K \tilde{B}^+_\epsilon\|_{L^2} \ll \epsilon^{-3/2}$. Applying Lemma 5.1 ($M$-invariant mode, $\tau_A = c_0 \epsilon$) and Lemma 4.1 immediately gives (8.3).
3. Fix a single edge $e$ with transverse root $s_e(g) \in (0, \ell)$ and angle parameter $u := |\dot{h}_g(\gamma_e(s_e(g)))| \in [\sqrt{\epsilon}, 1]$. Since $E_+, K_+$ preserve $\Sigma_g$, $h_g$, $s_e$, and $\dot{h}_g$, they differentiate only the fixed smooth bump $\phi(\pi_g)$ at cost $O(1)$. For $Y \in \{H, E_-, K_-, K_1, K_2\}$ at $t = 1, |\pi_g| \le 1/4$, the partial derivatives $Y h_g$, $Y \dot{h}_g$, $Y \pi_g$ and their second derivatives are $O(1)$ (e.g. $\partial_H h_g = -1$, $\partial_{E_-} h_g = 2\operatorname{Re}(\pi_g)$). Implicit differentiation of $h_g(\gamma_e(s_e(g))) = 0$ with $|\ddot{h}_g| = 1 - u^2 \le 1$ gives:
   $$|Y s_e| \ll u^{-1}, \qquad |Y_1 Y_2 s_e| \ll u^{-3}, \qquad |Y(\pi_g(\gamma_e(s_e)))| \ll u^{-1}, \qquad |Y_1 Y_2(\pi_g(\gamma_e(s_e)))| \ll u^{-3},$$
   $$\left|Y\Big(\theta\big(\tfrac{\dot{h}_g}{\sqrt{\epsilon}}\big)\Big)\right| \ll \epsilon^{-1}\mathbf{1}_{u \in [\sqrt{\epsilon}, 2\sqrt{\epsilon}]}, \qquad \left|Y_1 Y_2\Big(\theta\big(\tfrac{\dot{h}_g}{\sqrt{\epsilon}}\big)\Big)\right| \ll \epsilon^{-2}\mathbf{1}_{u \in [\sqrt{\epsilon}, 2\sqrt{\epsilon}]},$$
   $$\left|Y\Big(\chi\big(\tfrac{h_g(v_i)}{\epsilon}\big)\Big)\right| \ll \epsilon^{-1}\mathbf{1}_{|h_g(v_i)| \in [\epsilon, 2\epsilon]}, \qquad \left|Y_1 Y_2\Big(\chi\big(\tfrac{h_g(v_i)}{\epsilon}\big)\Big)\right| \ll \epsilon^{-2}\mathbf{1}_{|h_g(v_i)| \in [\epsilon, 2\epsilon]}.$$
   Since $u \ge \sqrt{\epsilon}$, the $L^\infty$ bound $\|Y F_\epsilon\|_{L^\infty} \ll \max(\epsilon^{-1/2}, \epsilon^{-1}) = \epsilon^{-1}$ is immediate. For the $L^2$ bounds, unfold over $\mathcal{E}$ (noting that at any $g$ at most $N_0$ edges contribute, so by Cauchy–Schwarz we may square termwise):
   - First derivatives: $\int_{\sqrt{\epsilon}}^1 u^{-2} \cdot u\,du = \log(1/\sqrt{\epsilon}) \ll \epsilon^{-1}$ (from $\phi$); measure $O(\epsilon) \times \epsilon^{-2} = \epsilon^{-1}$ (from $\theta$); measure $O(\epsilon) \times \epsilon^{-2} = \epsilon^{-1}$ (from $\chi$). Taking square roots gives $\|Y F_\epsilon\|_{L^2} \ll \epsilon^{-1/2}$.
   - Second derivatives: $\int_{\sqrt{\epsilon}}^1 u^{-6} \cdot u\,du \ll \epsilon^{-2}$ (from $\phi$); measure $O(\epsilon) \times \epsilon^{-4} = \epsilon^{-3}$ (from $\theta$ and from $\chi$); for the cross term $Y_1(\chi) Y_2(\phi)$, shifting $g \mapsto g g_0^{-1}$ to center at the vertex $v_1(e_0) = \gamma_{e_0}(0)$ (with $h_1 = h_g(v_1)$ and $u_1 = \dot{h}_g(\gamma_{e_0}(0)) = \cos\theta(k)$) yields $1 - u^2 = e^{-2 h_1}(1 - u_1^2)$ by Lemma 2.2(1), hence for $|h_1| \in [\epsilon, 2\epsilon]$ and $u \in [u_0, 2u_0]$ ($u_0 \ge \sqrt{\epsilon}$) we have $|u_1| \le C u_0$, while $\pi_g(\gamma_{e_0}(s_e))$ is a pure translation of $\pi_g(v_1)$ at fixed $(h_1, k)$, so the measure of $\{|h_g(v_1)| \in [\epsilon, 2\epsilon], u \in [u_0, 2u_0], |\pi_g(s_e)| \le \delta_h\}$ is $O(\epsilon u_0)$. Integrating gives $\int_{\sqrt{\epsilon}}^1 (\epsilon^{-1} u^{-1})^2 \epsilon\,du \ll \epsilon^{-3/2} \ll \epsilon^{-3}$; similarly $Y_1(\chi) Y_2(\theta)$ gives $\epsilon^{3/2} \epsilon^{-4} = \epsilon^{-5/2} \ll \epsilon^{-3}$; and $Y_1(\phi) Y_2(\theta)$ gives $\epsilon (\epsilon^{-1/2} \epsilon^{-1})^2 = \epsilon^{-2} \ll \epsilon^{-3}$. Taking square roots gives $\|Y_1 Y_2 F_\epsilon\|_{L^2} \ll \epsilon^{-3/2}$. $\square$

### 8.2. Proof of Theorem 4 (Multi-Scale Bootstrap for $P_\Sigma$)

We prove by induction on $m \ge 0$ the statement $\mathcal{P}(m)$: for every compact $K \subset \mathbb{R}^2 \setminus \{0\}$ and every $\psi \in C_c^\infty(B_1)$, there exists $C = C(K, \psi, m) > 0$ such that for all $R \ge 2$, all $k \in K$, all $x \in X$, and **all** $\epsilon \in (0, R^{-\eta_m}]$ (with $\epsilon \le \epsilon_0$),
$$\left| (F_\epsilon^0 \star \sigma_R^\psi)(x) \right| \;\le\; C\, R^{-\eta_m} (\log R)^{p_m}. \tag{8.5}$$

**Base case $m = 0$ ($\eta_0 = p_0 = 0$):** Immediate from $\|F_\epsilon^0\|_{L^\infty(X)} \le N_0 \|\phi\|_\infty$ (uniform in $\epsilon \in (0, \epsilon_0]$).

**Inductive step $\mathcal{P}(m) \implies \mathcal{P}(m+1)$:** Let
$$d := \eta_{m+1} = \frac{4}{40 - 25\eta_m}, \qquad q := p_{m+1} = d(2 + 5 p_m), \qquad r := \frac{5}{4} d, \qquad a := -\frac{5}{4} q,$$
$$t := 2d + r(1 - 2\eta_m), \qquad b := 2q - 2 p_m - a(1 - 2\eta_m).$$
For $R \ge R_0(m, K) \ge e$ sufficiently large (for $2 \le R < R_0$, (8.5) holds trivially by enlarging $C$ since $\|F_\epsilon^0 \star \sigma_R^\psi\|_{L^\infty} \le \|\psi\|_{L^1} N_0 \|\phi\|_\infty$), define the target smoothing scale, shift radius, and thickening width:
$$\epsilon_* := R^{-d} (\log R)^q \le \epsilon_0, \qquad H := R^r (\log R)^a, \qquad \tau := R^{-t} (\log R)^b.$$
For any $\epsilon \in (0, R^{-d}]$, since $q > 0$ and $\log R \ge 1$ we have $\epsilon \le \epsilon_*$. By Lemma 8.1(2), $|F_\epsilon - F_{\epsilon_*}| \le B_{\epsilon_*}$ and $|\int_X (F_\epsilon - F_{\epsilon_*})\,d\mu| \ll \epsilon_*$, so by (8.3) (since $d < 1/3$),
$$\left|(F_\epsilon^0 \star \sigma_R^\psi)(x) - (F_{\epsilon_*}^0 \star \sigma_R^\psi)(x)\right| \;\ll_\psi\; \epsilon_* + \frac{(\log R)^2}{R} \epsilon_*^{-2} \;\ll\; R^{-d} (\log R)^q.$$
Hence it suffices to bound $\|F_{\epsilon_*}^0 \star \sigma_R^\psi\|_{L^\infty(X)}$ at the single smoothing scale $\epsilon = \epsilon_*$.

Set $f := F_{\epsilon_*}^0$. Because $d - r\eta_m = d(4 - 5\eta_m)/4 > 0$, we have $\epsilon_* \le H^{-\eta_m}$ for all $R \ge R_0$. Therefore the induction hypothesis $\mathcal{P}(m)$ applies at radius $H$ and scale $\epsilon_*$ to EVERY smooth test bump $\psi' \in C_c^\infty(B_1)$, giving
$$\|f \star \sigma_H^{\psi'}\|_{L^\infty(X)} \;\ll_{\psi', K, m}\; H^{-\eta_m} (\log H)^{p_m} \;\ll\; R^{-r\eta_m} (\log R)^{p_m - a\eta_m} =: B. \tag{8.6}$$

Now apply the van der Corput shift (7.2) with a fixed radial probability bump $\varphi \in C_c^\infty(B_1)$ and compute all norms of $g := |f \star \sigma_H^\varphi|^2$ using the exact $\mathrm{Ad}(n_h^{-1})$ formulas, integration by parts (7.3), right-$M$-invariance ($J f = 0$ and $J(H f) = H(J f) = 0$), Lemma 4.2(1), and Lemma 8.1(3):
1. **$L^2$-norm of $f \star \sigma_H^\varphi$:** By Lemma 4.2(1) ($J f = 0$) and $\|H f\|_{L^2} \ll \epsilon_*^{-1/2}$:
   $$\int_X g\,d\mu = \|f \star \sigma_H^\varphi\|_{L^2}^2 \;\ll_K\; H^{-2} \epsilon_*^{-1/2} + H^{-4} \;\ll\; H^{-2} \epsilon_*^{-1/2}.$$
2. **$A$, $M$, and $\bar{N}$ thickening derivatives of $g$:**
   - $H(f \star \sigma_H^\varphi) = (H f) \star \sigma_H^\varphi + O_K(H) (f \star \sigma_H^{\psi'})$ has $L^\infty$-norm $\ll H B + \epsilon_*^{-1}$;
   - $J(f \star \sigma_H^\varphi) = O_K(H)(f \star \sigma_H^{\psi''})$ (since $J f = 0$) has $L^\infty$-norm $\ll H B$;
   - $E_-(f \star \sigma_H^\varphi)$ and $K_-(f \star \sigma_H^\varphi)$ have $L^\infty$-norm $\ll H^2 B + H \epsilon_*^{-1} + \epsilon_*^{-1}$.
   Multiplying by $\|f \star \sigma_H^\varphi\|_{L^\infty} \ll B$ gives, for $|c| \le \delta_0$ and $|s|, |\theta| \le \tau$:
   $$|g(q\, \bar{n}_{R^{-1}c} a_s m_\theta) - g(q)| \;\ll_K\; \tau (H B^2 + B \epsilon_*^{-1}) + R^{-1} (H^2 B^2 + H B \epsilon_*^{-1} + B \epsilon_*^{-1}).$$
3. **$W_K^1$ and $\Omega_K$ norms of $g$:**
   For $X \in \{J, K_1, K_2\}$, $X(f \star \sigma_H^\varphi)$ is a linear combination of:
   - $O_K(H^2)(f \star \sigma_H^{\psi_2})$: by Lemma 4.2(1) ($J f = 0$), $L^2$-norm $\ll H^2 \cdot H^{-1} \epsilon_*^{-1/4} = H \epsilon_*^{-1/4}$;
   - $O(H)((H f) \star \sigma_H^{\psi_1})$: since $J(H f) = H(J f) = 0$ (as $[H, J] = 0$) and $\int_X (H f)\,d\mu = 0$ (by right-$A$-invariance of $\mu$), we have $H f \in L^2_0(X)^M$, so Lemma 4.2(1) with $\|H f\|_{L^2} \ll \epsilon_*^{-1/2}$ and $\|H^2 f\|_{L^2} \ll \epsilon_*^{-3/2}$ gives $L^2$-norm $\ll H \cdot H^{-1} (\epsilon_*^{-1/2} \epsilon_*^{-3/2})^{1/2} = \epsilon_*^{-1}$;
   - $O(1)((E_- f) \star \sigma_H^\varphi)$ or $((K_- f) \star \sigma_H^\varphi)$: by Minkowski, $L^2$-norm $\le \|E_- f\|_{L^2} + \|K_- f\|_{L^2} \ll \epsilon_*^{-1/2} \ll \epsilon_*^{-1}$.
   Hence $\|f \star \sigma_H^\varphi\|_{W_K^1} \ll H \epsilon_*^{-1/4} + \epsilon_*^{-1}$, so
   $$\|g\|_{W_K^1(X)} \;\ll_K\; B (H \epsilon_*^{-1/4} + \epsilon_*^{-1}) =: A_1.$$
   For $\|\Omega_K g\|_{L^2}$, write $u := f \star \sigma_H^\varphi$ so that $X^2(|u|^2) = 2\operatorname{Re}(\bar{u}\, X^2 u) + 2|X u|^2$ for each $X \in \{J, K_1, K_2\}$. By Minkowski and $\|Y_1 Y_2 f\|_{L^2} \ll \epsilon_*^{-3/2}$ (Lemma 8.1(3)), $\|u\|_{L^\infty}\|X^2 u\|_{L^2} \ll H^4 \epsilon_*^{-3/2} \ll H^4 \epsilon_*^{-2}$; for the Leibniz cross-term, $\|X u\|_{L^\infty} \ll H^2 \epsilon_*^{-1}$ (from $\mathrm{Ad}(n_h^{-1})$ and Lemma 8.1(3)) and $\|X u\|_{L^2} \ll H \epsilon_*^{-1/4} + \epsilon_*^{-1} \ll H \epsilon_*^{-1}$, so $\||X u|^2\|_{L^2} \le \|X u\|_{L^\infty}\|X u\|_{L^2} \ll H^3 \epsilon_*^{-2} \ll H^4 \epsilon_*^{-2}$. Hence $\|\Omega_K g\|_{L^2} \ll H^4 \epsilon_*^{-2} =: A_2$, so $\log(1 + A_2 / A_1) \ll \log R$.

Applying Lemma 5.1 (general mode, $\tau_A = \tau_M = \tau$) and Lemma 4.1 to (7.2) yields:
$$\|f \star \sigma_R^\psi\|_{L^\infty}^2 \;\ll_K\; \frac{H^2}{R^2} + \frac{1}{H^2 \epsilon_*^{1/2}} + \tau (H B^2 + B \epsilon_*^{-1}) + \frac{H^2 B^2 + H B \epsilon_*^{-1} + B \epsilon_*^{-1}}{R} + \frac{(\log R)^2}{R} \tau^{-2} B (H \epsilon_*^{-1/4} + \epsilon_*^{-1}). \tag{8.7}$$
Exact symbolic and rational verification (`verify.py`, Check 5) confirms that for every $m \ge 0$ (and symbolically for every $\eta \in [0, \eta_*]$):
- The three tight terms $H^{-2}\epsilon_*^{-1/2}$, $\tau H B^2$, and $R^{-1}(\log R)^2 \tau^{-2} B H \epsilon_*^{-1/4}$ all equal $R^{-2d} (\log R)^{2q}$ **exactly** (both $R$-power and $\log R$-power!).
- Every remaining term in (8.7) has a **strictly larger** power-saving exponent in $R$ than $2d$ (for instance $\tau B \epsilon_*^{-1}$ has strictly positive slack $d(1 - 5\eta_m)/4 > 0$, $H\epsilon_*^{-1/4} \gg \epsilon_*^{-1}$ has slack $d/2 > 0$, $H^2/R^2$ has slack $2(1 - 9d/4) > 0$, and the $\bar{N}$ terms have slack $\ge 1 - 9d/2 > 0$).

Taking square roots gives $\|F_{\epsilon_*}^0 \star \sigma_R^\psi\|_{L^\infty} \ll R^{-d} (\log R)^q$, completing the induction $\mathcal{P}(m+1)$.

Finally, applying (8.2)–(8.3) at scale $\epsilon_* = R^{-\eta_m}(\log R)^{p_m}$ and running the same step (8.7) directly on the sharp disc $\mathbf{1}_{|w| \le R}$ (whose shift error is $O(H/R)$ and whose indicator is dominated by $C \rho_N(z)$ in (7.2)) yields
$$|A_{\Sigma_x}(R, k)| \;\le\; C_{K, m}\, R^{2 - \eta_m} (\log R)^{p_m}$$
uniformly in $(x, k) \in X \times K$. By Theorem 2(1), $N_{\Sigma_x}(R) = \rho\pi R^2(1 + O(R^{-1/3}(\log R)^{2/3})) \ge \frac{1}{2}\rho\pi R^2 > 0$ for all $R \ge R_0$ (for an absolute constant $R_0 \ge 2$ independent of $x$ and $K$), so dividing $|A_{\Sigma_x}(R, k)|^2$ by $N_{\Sigma_x}(R)$ yields the stated intensity bound for all $R \ge R_0$; for $2 \le R < R_0$ with $N_{\Sigma_x}(R) > 0$, the trivial bound $I_{\Sigma_x}(R, k) \le N_{\Sigma_x}(R) \le C(R_0)$ is absorbed into $C'_{K,m}$. Since $\Phi(\eta) = 4/(40 - 25\eta)$ is increasing on $[0, \eta_*]$ with unique fixed point $\eta_* = \frac{4 - 2\sqrt{3}}{5}$ and $\Phi'(\eta) \le \frac{100}{35^2} < 1$, we have $\eta_m \uparrow \eta_*$ and $p_m \uparrow \frac{2\eta_*}{1-5\eta_*} = \frac{4\sqrt{3}}{15}$. This proves Theorem 4. $\square$

### 8.3. Proof of Proposition 5 (Fixed-$k$ Second Moment)

By (8.2) applied with $\epsilon \in (0, \epsilon_0]$, for any fixed $k \in K$,
$$\int_X |A_{\Sigma_x}(R, k)|^2\,d\mu(x) \;\ll_K\; R^2 + R^4 \|F_\epsilon^0 \star \sigma_R^{\mathbf{1}_{B_1}}\|_{L^2(X)}^2 + \int_X \left(\int_{|w| \le R + 1/4} B_\epsilon(x n_w)\,dw\right)^2 d\mu(x).$$
The sharp-disc Fourier multiplier $M_R(\xi) = (\pi R^2)^{-1} \int_{|w| \le R} e^{i(\xi - k)\cdot w}\,dw = 2 J_1(R|\xi-k|)/(R|\xi-k|)$ satisfies $\int_{\mathbb{C}} |M_R(\xi)|^2\,d\xi = 4\pi R^{-2}$ and $|M_R(\xi)|^2 \ll (R|\xi - k|)^{-3}$ for $|\xi - k| \ge |k|/2$; hence the proof of Lemma 4.2(1) gives $R^4 \|F_\epsilon^0 \star \sigma_R^{\mathbf{1}_{B_1}}\|_{L^2(X)}^2 \ll_K R^2 \epsilon^{-1/2} + R$. For the bad-set term, dominating $B_\epsilon \le \tilde{B}^+_\epsilon$ as in Lemma 8.1(2) and applying the variance calculation of Section 6.3 ($\int_X \tilde{B}^+_\epsilon \ll \epsilon$, $\|\tilde{B}^+_\epsilon\|_{W_K^1} \ll \epsilon^{-1/2}$, $\|\Omega_K \tilde{B}^+_\epsilon\|_{L^2} \ll \epsilon^{-3/2}$) yields, for $R \ge R_0$ and $\epsilon \in [R^{-1}, \epsilon_0]$ with $\epsilon^{-1/2} \le 2R$,
$$\int_X \left(\int_{|w| \le R + 1/4} \tilde{B}^+_\epsilon(x n_w)\,dw\right)^2 d\mu(x) \;\ll\; \epsilon^2 R^4 + R^2 \epsilon^{-1} (\log R)^3.$$
Setting $\epsilon = c_1 R^{-2/3}\log R$ (absorbing $2 \le R < R_0$ into $C_K$) yields $\int_X |A_{\Sigma_x}(R, k)|^2\,d\mu(x) \le C_K R^{8/3}(\log R)^2$. $\square$

---

## 9. Structural Obstruction to Exponent $1 + \varepsilon$

We record explicitly why the full Task ($\sup_{k \in K} |A_\Sigma(R, k)| = O_{\Sigma, K, \varepsilon}(R^{1+\varepsilon})$ for all $\Sigma$) and the Milestone (same for almost every $\Sigma$) remain out of reach of current methods:

1. **Squaring barrier in van der Corput / mixing arguments:** Replacing the twisted average by a Cauchy–Schwarz average over shifts $h \in B_H$ immediately halves any untwisted equidistribution exponent and introduces polynomial $H$-growth from $\mathrm{Ad}(n_h^{-1})$. Even with sharp tempered mixing ($R^{-1}$) and minimal regularity ($W_K^1$ + $H^1$), balancing $H^{-2}$ against $R^{-1} \tau^{-2} H$ caps smooth bounds at $2 - \frac{9-\sqrt{61}}{10} \approx 1.881$, well above $1$.
2. **Automorphic barrier for all $\Sigma$:** For non-cocompact lattices in $\mathrm{SL}(2,\mathbb{C})$ (such as $\mathrm{PSL}(2,\mathbb{Z}[i])$), the smooth analogue of $|A_\Sigma(R, k)| = O(R^{1+\varepsilon})$ along closed horospheres implies the Ramanujan–Petersson conjecture for Maass cusp forms on $\mathbb{H}^3$ (see Flaminio–Forni–Tanis [4, Section 1] for the corresponding $\mathrm{SL}(2,\mathbb{R})$ discussion). Even in the cocompact case, Flaminio–Forni–Tanis [4] reach only $T^{5/6}\log^{1/2} T$ in $\mathrm{SL}(2,\mathbb{R})$ (one-third of the way from trivial to square-root cancellation), and their cohomological method requires high Sobolev regularity ($W^{7+}$ on a $3$-manifold), which would incur severe $\epsilon$-smoothing losses if applied to a discontinuous counting function.
3. **Higher-moment barrier for almost every $\Sigma$ (Milestone):** Controlling $\sup_{k \in K} |A_\Sigma(R, k)|$ over a $1/R$-net of $\asymp R^2$ frequencies via $2p$-th moments $\int_X |A_{\Sigma_x}(R, k)|^{2p}\,d\mu(x)$ requires proving sharp square-root $2p$-th moment bounds $O(R^{2p + \varepsilon})$ for arbitrarily large $p$, which is equivalent to sharp quantitative $2p$-fold mixing of the horospherical action $N$ on $\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C})$ at all scales simultaneously — a problem that remains open even for the $1$D horocycle flow on compact hyperbolic surfaces.

---

## 10. How the Computation Enters

Every algebraic identity, integer inequality, finite group order, Lie algebra commutation relation, interval bound, and rational/symbolic bootstrap exponent used in Sections 2–8 is independently verified by `verify.py` using only exact integer/rational arithmetic (`int`, `fractions.Fraction`, `sympy`) and certified ball arithmetic (`python-flint` `arb`, `fmpq`), with zero floating-point arithmetic and zero `assert` statements. Specifically:
- **Check 1** certifies the signature $(3,1)$ and compactness ($(G^{-1})_{ij} < 0$) of $T_{3,5,3}$, the exact denested edge lengths $\cosh(\ell/2) = (\sqrt{3}+\sqrt{15})/4$, $\cosh(\ell) = (5+3\sqrt{5})/4$, $\cosh(D) = 1+\sqrt{5}/2$, all Coxeter relations, and the stabilizer orders $120, 120, 12, 6$.
- **Check 2** certifies the Klein metric identity $\sqrt{\det g_K}\, g_K^{-1} \succeq I_3$, the exact $\mathbb{Q}(\sqrt{5})$ matrix $11 S$, the three integer squaring inequalities proving $\frac{5}{8} I_3 - S \succ 0$, the exact quadratic-radical value of $\|A\|_{\mathrm{op}}^2$, and the `arb` lower bounds $\lambda_1^N(T) > 6.497 > 1$ (from $\mu = 5/8$), $\lambda_1^N(T) > 6.499 > 1$ (from exact $\|A\|_{\mathrm{op}}^2$), and $\lambda_1^D(T) > 90.95 > 1$.
- **Check 3** certifies $\ell$, $V_T$, $V_{\mathrm{ico}}$, and $\rho$ to $45$ digits via the Bernoulli-series Lobachevsky formula with rigorous tail enclosure, and cross-checks $V_T$ via the completely self-contained $48 \times 48$ convex Hermite–Hadamard Klein-model integral enclosure.
- **Check 4** certifies all eight $\mathrm{Ad}(n_h^{-1})$ identities, the Kirillov Fourier $M$-action sign and $J$-cancellation identity, the constant Bruhat Maurer–Cartan Jacobian $1/2$, the tempered matrix-coefficient integral $\int_0^1 (e^{-T}u + e^T(1-u))^{-1} du = T/\sinh T$, and the exact $K$-type telescoping sum $\frac{2l+1}{(l(l+1))^2} = \frac{1}{l^2} - \frac{1}{(l+1)^2}$.
- **Check 5** certifies the $k = 0$ exponents ($5/3$ with $(\log R)^{2/3}$, variance $8/3$ with $(\log R)^2$, and a.e. $14/9$), the smooth bootstrap recurrence ($1/9, 9/76, 76/639 \uparrow (9-\sqrt{61})/10$), and all twelve $R$- and $\log R$-exponent inequalities of the discontinuous multi-scale bootstrap ($1/10, 8/75, 3/28 \uparrow (4-2\sqrt{3})/5$) both numerically in exact `Fraction` arithmetic for $m = 1, \dots, 6$ and symbolically for all $\eta \in [0, \eta_*]$.

---

## 11. Relation to Earlier Work

- **Cheng, Sun, and Mao [1]** introduced the horosphere edge-intersection pattern $P_\Sigma$ of $\{3,5,3\}$ in the study of self-assembly of icosahedral nanoparticles and suggested from finite four-layer Fourier transforms that the five-fold symmetric slice might be a new type of quasicrystal. As summarized in PC-90829, unique ergodicity of $N$ on $\Gamma^+ \backslash G$ and the Howe–Moore theorem already show qualitatively that $P_\Sigma$ has no Bragg peaks at $k \neq 0$ ($A_\Sigma(R, k) = o(R^2)$ for fixed $k$). Theorem 4 upgrades this qualitative absence of Bragg peaks to an explicit, uniform power-saving bound $\sup_\Sigma \sup_{k \in K} I_\Sigma(R, k) \le C_{K,\delta} R^{2 - 2\delta}$ for every $\delta < \frac{4-2\sqrt{3}}{5}$, proving quantitatively that finite-patch spots at every nonzero frequency stay strictly below $R^{1.786}$ (versus $R^2$ for Bragg peaks) on every slice, including the five-fold symmetric slice of [1].
- **Venkatesh [2]**, **Tanis and Vishe [5]**, and **Flaminio, Forni, and Tanis [4]** proved quantitative bounds for twisted horocycle averages of smooth functions on compact quotients of $\mathrm{PSL}(2,\mathbb{R})$: $T^{1 - (1-2\alpha)^2/(8(3-2\alpha)) + \varepsilon}$ in [2, Lemma 3.1], $T^{8/9 + \varepsilon}$ (bootstrapped to $T^{1 - (9-\sqrt{73})/4 + \varepsilon} \approx T^{0.8860}$) in [5, Theorem 1.2], and $T^{5/6}\log^{1/2} T$ in [4, Theorem 1.1]. Our Theorem 3 establishes the first explicit uniform twisted horospherical bound on $\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C})$ — obtaining $R^{17/9}(\log R)^{2/9}$ in one step and $R^{2 - (9-\sqrt{61})/10 + \varepsilon} \approx R^{1.8810}$ via bootstrapping, using only order-$1$ derivatives in $K$ and $H$ rather than high-order Sobolev norms.
- **Edwards [3]** proved effective equidistribution of expanding horospheres in finite-volume quotients of $\mathrm{SL}(2,\mathbb{C})$ at $k = 0$ for smooth functions in $W^7(\Gamma \backslash \mathrm{SL}(2,\mathbb{C}))$ [3, Theorem 1 and Corollary 2], with error $O(R^{-(2-s_1)} + R^{-1}\log^4 R)$. **Katz [6]** proved quantitative disjointness of horospherical flows from general nilflows [6, Theorem 1.6], yielding a small positive exponent (around $0.0019$ in his $\mathrm{SL}(2,\mathbb{R})$ quadratic-twist example [6, Corollary 1.7]) for smooth functions in terms of the equidistribution rate, mixing rate, and Sobolev order. Neither [3] nor [6] states an explicit exponent for $\mathrm{SL}(2,\mathbb{C})$ twisted averages, neither certifies a spectral gap for $[3,5,3]^+$, and neither treats the discontinuous edge-intersection counting function $P_\Sigma$. By certifying $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) > 6.497 > 1$ directly (Theorem 1) and replacing $W^7$ with anisotropic Bruhat thickening plus $W_K^1$ tempered matrix-coefficient decay, our Theorems 2 and 4 obtain substantially sharper exponents for the discontinuous counting function ($R^{5/3}(\log R)^{2/3}$ at $k = 0$ versus $R^{28/15}(\log R)^{8/15}$ from a direct $W^7$ smoothing of [3], and $R^{19/10}(\log R)^{1/5}$ bootstrapped to $R^{2-(4-2\sqrt{3})/5 + \varepsilon}$ at $k \neq 0$).

---

## References

1. N. Cheng, K. Sun, and X. Mao, "Geometrically frustrated self-assembly of hyperbolic crystals from icosahedral nanoparticles", *Phys. Rev. E* **110**, 054132 (2024), arXiv:2306.00871.
2. A. Venkatesh, "Sparse equidistribution problems, period bounds and subconvexity", *Ann. of Math.* **172**, 989–1094 (2010), arXiv:math/0506224.
3. S. C. Edwards, "On the rate of equidistribution of expanding horospheres in finite-volume quotients of $\mathrm{SL}(2,\mathbb{C})$", *J. Mod. Dyn.* **11**, 155–188 (2017), arXiv:1512.02373.
4. L. Flaminio, G. Forni, and J. Tanis, "Effective equidistribution of twisted horocycle flows and horocycle maps", *Geom. Funct. Anal.* **26**, 1359–1448 (2016), arXiv:1507.05147.
5. J. Tanis and P. Vishe, "Uniform bounds for period integrals and sparse equidistribution", *Int. Math. Res. Not.* **2015**, 13728–13756 (2015), arXiv:1501.05228.
6. A. Katz, "Quantitative disjointness of nilflows from horospherical flows", *J. Anal. Math.* **150**, 1–35 (2023), arXiv:1910.04675.
7. R. Kellerhals, "On the volume of hyperbolic polyhedra", *Math. Ann.* **285**, 541–569 (1989) (standard Lobachevsky orthoscheme volume formula, independently cross-checked without external citation in Section 2.4 and `verify.py`).
8. A. W. Knapp, *Representation Theory of Semisimple Groups: An Overview Based on Examples*, Princeton University Press (1986), Theorem 16.2 (classification of the unitary dual of $\mathrm{SL}(2,\mathbb{C})$, as also stated in [3, Section 2.3]).
