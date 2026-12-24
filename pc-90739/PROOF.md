# PC-90739: Existence of the Solid Phase and Dual-Field Delocalization in the Two-Dimensional Vector Coulomb Gas of Dislocations

## Scope and Main Results

This document establishes **Milestone 1** (Part 1 of the Task) for the exact lattice-regularized two-dimensional vector Coulomb gas of edge dislocations defined in PC-90739, together with quantitative low-temperature rigidity and full Fröhlich–Spencer delocalization of the dual stress field. Specifically, we prove that the melting inverse temperature satisfies $\beta_m(E_c) < \infty$ for **every** $K > 0$ and **every** core energy $E_c > 0$ (strengthening the $E_c > E_0(K)$ quantifier of Milestone 1 to $E_0(K) = 0$), with an explicit certified threshold $\beta_0(K, E_c, \varepsilon)$ and exponential convergence $K_R^-(\beta), K_R^+(\beta) \to K$ as $\beta \to \infty$.

**What remains open.** We do **not** prove Milestone 2 ($\liminf_{\beta \downarrow \beta_m(E_c)} \beta K_R^-(\beta) \ge 16\pi$), Part 2 of the Task / Milestone 3 ($\lim_{\beta \downarrow \beta_m(E_c)} \beta K_R^\pm(\beta) = 16\pi$), or Milestone 4 (the small-fugacity limit $\lim_{E_c \to \infty} K \beta_m(E_c) = 16\pi$, the exponent $\bar\nu$, or the small-$E_c$ first-order regime).

---

## 1. Model and Statements of Theorems

### 1.1. The Vector Coulomb Gas on the Triangular Torus

Let $\mathbb{T} = \mathbb{Z} e_1 + \mathbb{Z} e_2 \subset \mathbb{R}^2$ be the unit triangular lattice with basis $e_1 = (1, 0)$ and $e_2 = (\tfrac{1}{2}, \tfrac{\sqrt{3}}{2})$, and set
$$b_1 = e_1 = (1, 0), \qquad b_2 = e_2 = \left(\frac{1}{2}, \frac{\sqrt{3}}{2}\right), \qquad b_3 = e_1 - e_2 = \left(\frac{1}{2}, -\frac{\sqrt{3}}{2}\right).$$
The set of six unit Burgers vectors is $\mathcal{B}_0 = \{\pm b_1, \pm b_2, \pm b_3\}$. For an integer $L \ge 2$, let $\Lambda_L = \mathbb{T} / L\mathbb{T}$ be the periodic triangular torus of $L^2$ sites and area $|\Lambda_L| = \frac{\sqrt{3}}{2} L^2$. Let $\mathbb{T}^* = \mathbb{Z} g_1 + \mathbb{Z} g_2$ be the dual lattice with
$$g_1 = 2\pi\left(1, -\frac{1}{\sqrt{3}}\right), \qquad g_2 = 2\pi\left(0, \frac{2}{\sqrt{3}}\right),$$
satisfying $e_i \cdot g_j = 2\pi \delta_{ij}$, and let $\Lambda_L^* = \{(m g_1 + n g_2)/L : m, n \in \mathbb{Z}/L\mathbb{Z}\}$ be the dual modes of $\Lambda_L$.

The neutral configuration space is
$$\Omega_L = \left\{b : \Lambda_L \to \mathcal{B}_0 \cup \{0\} \;:\; \sum_{r \in \Lambda_L} b(r) = 0\right\}.$$
For any vector-valued function $f : \Lambda_L \to \mathbb{R}^2$, define its Fourier transform $\hat f(k) = \sum_{r \in \Lambda_L} f(r) e^{-i k \cdot r}$ for $k \in \Lambda_L^*$, and the real inner product $\langle f, g \rangle = \sum_{r \in \Lambda_L} f(r) \cdot g(r)$. For $k \in \Lambda_L^* \setminus \{0\}$, let $R_k \subset \mathbb{R}^2 \setminus \{0\}$ denote the set of representatives of $k \pmod{\mathbb{T}^*}$ of minimal Euclidean length, and define the $2 \times 2$ real symmetric positive semidefinite matrix
$$M(k) = \frac{1}{|R_k|} \sum_{q \in R_k} \frac{P^T(q)}{|q|^2}, \qquad P^T_{ij}(q) = \delta_{ij} - \frac{q_i q_j}{|q|^2}.$$
Fix Young modulus $K > 0$, core energy $E_c > 0$, and inverse temperature $\beta > 0$. The Hamiltonian on $\Omega_L$ is
$$H_L(b) = \frac{K}{2 |\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} \hat b(k)^* M(k) \hat b(k) + E_c \sum_{r \in \Lambda_L} |b(r)|^2.$$
Writing $N(b) = \sum_{r \in \Lambda_L} |b(r)|^2 = |\operatorname{supp}(b)|$ and $z = e^{-\beta E_c}$, the Gibbs expectation $\langle \cdot \rangle_L$ has partition function $Z_L = \sum_{b \in \Omega_L} e^{-\beta H_L(b)}$.

For any mode $k \in \Lambda_L^* \setminus \{0\}$ with a single minimal representative ($|R_k| = 1$, identified with its unique representative $k$ in the interior of the hexagonal Brillouin zone $\mathrm{BZ}$), let $t_k = k^\perp / |k|$ where $v^\perp = (-v_2, v_1)$, and define the transverse dielectric response
$$\chi_L(k) = \frac{\beta K}{|k|^2} \frac{1}{|\Lambda_L|} \bigl\langle |t_k \cdot \hat b(k)|^2 \bigr\rangle_L.$$
For $0 < |k_0| < 1$ (note that every such $k_0$ lies strictly inside $\mathrm{BZ}$, whose inradius is $2\pi/\sqrt{3} > 3.62$), let
$$\chi^+(k_0) = \lim_{\eta \downarrow 0} \limsup_{L \to \infty} \sup_{k \in \Lambda_L^*,\, |k - k_0| < \eta} \chi_L(k), \qquad \chi^-(k_0) = \lim_{\eta \downarrow 0} \liminf_{L \to \infty} \inf_{k \in \Lambda_L^*,\, |k - k_0| < \eta} \chi_L(k),$$
and define the lower and upper renormalized Young moduli and melting point by
$$K_R^-(\beta) = K\Bigl(1 - \limsup_{k_0 \to 0} \chi^+(k_0)\Bigr) \;\le\; K_R^+(\beta) = K\Bigl(1 - \liminf_{k_0 \to 0} \chi^-(k_0)\Bigr) \;\le\; K,$$
$$\beta_m(E_c) = \inf\bigl\{\beta > 0 : K_R^-(\beta') > 0 \text{ for every } \beta' > \beta\bigr\} \in [0, \infty].$$

### 1.2. Dual Stress-Field Representation

Define the real-space matrix covariance on $\Lambda_L$:
$$G_L(r - r') = \frac{\beta K}{|\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} e^{i k \cdot (r - r')} M(k),$$
which acts as a symmetric positive semidefinite operator $(G_L f)(r) = \sum_{r' \in \Lambda_L} G_L(r - r') f(r')$ with Fourier symbol $\widehat{G_L}(k) = \frac{\beta K L^2}{|\Lambda_L|} M(k) = \frac{2\beta K}{\sqrt{3}} M(k)$ for $k \ne 0$ and $\widehat{G_L}(0) = 0$. Let $\phi : \Lambda_L \to \mathbb{R}^2$ be the centered Gaussian field with $\hat\phi(0) = 0$ and covariance $\mathbb{E}[\phi(r)\phi(r')^T] = G_L(r - r')$ (equivalently $\mathbb{E}[\hat\phi(k)\hat\phi(k)^*] = \frac{\beta K L^4}{|\Lambda_L|} M(k)$). For $v \in \mathbb{R}^2$, define the single-site dual weight
$$W_z(v) = 1 + z \sum_{b \in \mathcal{B}_0} e^{i b \cdot v} = 1 + 2 z \sum_{j=1}^3 \cos(b_j \cdot v).$$
Since $2\sum_{j=1}^3 \cos(b_j \cdot v) + 3 = |1 + e^{i b_1 \cdot v} + e^{i b_2 \cdot v}|^2 \ge 0$, we have $W_z(v) \ge 1 - 3z > 0$ whenever $z < 1/3$. For $z < 1/3$, the dual probability measure on $\phi$ with density proportional to
$$F_z(\phi) = \frac{1}{|\mathbb{R}^2/\mathbb{T}^*|} \int_{\mathbb{R}^2/\mathbb{T}^*} \prod_{r \in \Lambda_L} W_z\bigl(\phi(r) + \theta\bigr) \, d\theta > 0$$
is denoted $\langle \cdot \rangle_{\mathrm{dual}, L}$.

### 1.3. Main Theorems

Set the explicit certified universal constants
$$\delta_0 = \frac{1}{500}, \qquad B_* = 16\,000\,000, \qquad C_0 = 15\,500.$$
For any $K > 0$ and $E_c > 0$, define
$$\kappa(K, E_c) = \min\left(1,\; \frac{\sqrt{3} E_c}{2 \delta_0 K}\right) \in (0, 1], \qquad E_c' = E_c - \frac{\kappa(K, E_c) \delta_0 K}{\sqrt{3}} \ge \frac{E_c}{2} > 0,$$
and for any $\varepsilon \in (0, 1)$, define
$$\beta_0(K, E_c, \varepsilon) = \max\left(\frac{B_*}{\kappa(K, E_c) K},\;\; \frac{1}{E_c'} \max\left(C_0 + 1,\;\; 2 C_0 + \ln\left(\frac{16 \sqrt{3}}{e \varepsilon} \frac{K}{E_c'}\right)\right)\right) < \infty.$$

**Theorem 1 (Solid phase — Milestone 1 for all $E_c > 0$, with quantitative rigidity).**
*Let $K > 0$ and $E_c > 0$. For every $\beta > 0$ satisfying $\kappa(K, E_c) \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$, define*
$$\eta(\beta) = 16 \sqrt{3}\, \beta K \, e^{-2(\beta E_c' - C_0)}.$$
*Then for every integer $L \ge 2$ and every mode $k \in \Lambda_L^* \setminus \{0\}$ with $|R_k| = 1$,*
$$0 \;\le\; \chi_L(k) \;\le\; \eta(\beta).$$
*In particular, for every $\varepsilon \in (0, 1)$ and every $\beta > \beta_0(K, E_c, \varepsilon)$, we have $\eta(\beta) < \varepsilon$ and*
$$K(1 - \varepsilon) \;\le\; K\bigl(1 - \eta(\beta)\bigr) \;\le\; K_R^-(\beta) \;\le\; K_R^+(\beta) \;\le\; K.$$
*Consequently, for every $K > 0$ and every $E_c > 0$:*
1. $\beta_m(E_c) \le \beta_0(K, E_c, 1/2) < \infty$ *(resolving Milestone 1 / Part 1 of the Task with $E_0(K) = 0$);*
2. $\lim_{\beta \to \infty} K_R^-(\beta) = \lim_{\beta \to \infty} K_R^+(\beta) = K$ *(exponentially fast in $\beta$).*

**Theorem 2 (Dual-field delocalization — Vector Fröhlich–Spencer Theorem).**
*Let $K > 0$, $E_c > 0$, and suppose $\beta > 0$ satisfies $\kappa(K, E_c) \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$ (which automatically implies $z = e^{-\beta E_c} < e^{-C_0} < 1/3$, so $\langle \cdot \rangle_{\mathrm{dual}, L}$ is a positive probability measure). Then for every integer $L \ge 2$ and every vector field $f : \Lambda_L \to \mathbb{R}^2$ with $\sum_{r \in \Lambda_L} f(r) = 0$,*
$$\exp\left(\frac{1 - \eta(\beta)}{2} \langle f, G_L f \rangle\right) \;\le\; \left\langle e^{\langle \phi, f \rangle} \right\rangle_{\mathrm{dual}, L} \;\le\; \exp\left(\frac{1}{2} \langle f, G_L f \rangle\right),$$
*and consequently*
$$\bigl(1 - \eta(\beta)\bigr) \langle f, G_L f \rangle \;\le\; \left\langle \langle \phi, f \rangle^2 \right\rangle_{\mathrm{dual}, L} \;\le\; \langle f, G_L f \rangle.$$
*In particular, whenever $\beta > \beta_0(K, E_c, \varepsilon)$, the dual field $\phi$ is delocalized uniformly in $L$ with variance matching the bare covariance $G_L$ within factor $1 - \varepsilon$.*

---

## 2. Exact Parseval Core-Energy Shift and Lattice Biharmonic Splitting

A key structural obstacle to adapting scalar Fröhlich–Spencer methods to the PC-90739 model is that $M(k)$ is rank-$1$ inside the Brillouin zone and discontinuous on $\partial\mathrm{BZ}$, so its pseudoinverse is non-local in real space. We resolve this exactly—with zero modification to the Gibbs measure—by absorbing a small constant diagonal shift $\delta I_2$ into the core energy $E_c$ and splitting the resulting strictly positive definite covariance into a local lattice biharmonic part plus a positive semidefinite remainder.

### Lemma 2.1 (Exact Parseval core-energy shift).
*For every $L \ge 2$, every $\delta \in \mathbb{R}$, and every $b \in \Omega_L$, setting $M_\delta(k) = M(k) + \delta I_2$ and $E_c' = E_c - \frac{\delta K}{\sqrt{3}}$,*
$$H_L(b) = \frac{K}{2 |\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} \hat b(k)^* M_\delta(k) \hat b(k) + E_c' \sum_{r \in \Lambda_L} |b(r)|^2.$$

*Proof.* By discrete Parseval's identity on $\Lambda_L$, $\sum_{k \in \Lambda_L^*} |\hat b(k)|^2 = L^2 \sum_{r \in \Lambda_L} |b(r)|^2$. Since $b \in \Omega_L$ is neutral, $\hat b(0) = \sum_{r \in \Lambda_L} b(r) = 0$. Using $|\Lambda_L| = \frac{\sqrt{3}}{2} L^2$,
$$\frac{K}{2 |\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} \hat b(k)^* (\delta I_2) \hat b(k) = \frac{\delta K L^2}{2 |\Lambda_L|} \sum_{r \in \Lambda_L} |b(r)|^2 = \frac{\delta K}{\sqrt{3}} \sum_{r \in \Lambda_L} |b(r)|^2,$$
which cancels the shift $E_c' - E_c = -\frac{\delta K}{\sqrt{3}}$ identically on $\Omega_L$. $\square$

### Lemma 2.2 (Local triangular-lattice Laplacian, discrete curl, and $D_6$ identities).
*Define the range-$1$ triangular-lattice Laplacian $\Delta_d$ and discrete curl $\nabla_d^\perp$ on scalar fields $\psi : \Lambda_L \to \mathbb{R}$ by*
$$(\Delta_d \psi)(r) = \frac{2}{3} \sum_{b \in \mathcal{B}_0} \bigl(\psi(r + b) - \psi(r)\bigr), \qquad (\nabla_d^\perp \psi)(r) = \frac{1}{3} \sum_{b \in \mathcal{B}_0} \psi(r + b)\, b^\perp.$$
*Then:*
1. *The Fourier symbols are $\widehat{(-\Delta_d \psi)}(k) = \lambda_d(k) \hat\psi(k)$ and $\widehat{(\nabla_d^\perp \psi)}(k) = i D^\perp(k) \hat\psi(k)$, where*
$$\lambda_d(k) = \frac{4}{3} \sum_{j=1}^3 \bigl(1 - \cos(k \cdot b_j)\bigr), \qquad D(k) = \frac{2}{3} \sum_{j=1}^3 \sin(k \cdot b_j)\, b_j.$$
2. *For every $k \in \mathbb{R}^2$, writing $t_j = k \cdot b_j$ and $s_j = k^\perp \cdot b_j$ ($j = 1, 2, 3$),*
$$\sum_{j=1}^3 t_j^2 = \frac{3}{2} |k|^2, \qquad \sum_{j=1}^3 t_j^4 = \frac{9}{8} |k|^4, \qquad \sum_{j=1}^3 t_j s_j = 0, \qquad \sum_{j=1}^3 t_j^3 s_j = 0.$$
3. *For every affine function $u(r) = c_0 + w \cdot r$ ($c_0 \in \mathbb{R}$, $w \in \mathbb{R}^2$) on a neighborhood $\{r\} \cup \{r + b : b \in \mathcal{B}_0\}$,*
$$(\Delta_d u)(r) = 0, \qquad (\nabla_d^\perp u)(r) = w^\perp.$$
4. *For every $k \in \mathbb{R}^2$, $|k|^2 - \frac{1}{16} |k|^4 \le \lambda_d(k) \le |k|^2$, and $\lambda_d(k) = 0$ if and only if $k \in \mathbb{T}^*$.*

*Proof.*
(1) Since $e^{i k \cdot b} + e^{-i k \cdot b} = 2\cos(k \cdot b)$ and $e^{i k \cdot b} - e^{-i k \cdot b} = 2i\sin(k \cdot b)$, summing over $\mathcal{B}_0 = \{\pm b_1, \pm b_2, \pm b_3\}$ yields $\widehat{(-\Delta_d \psi)}(k) = \lambda_d(k) \hat\psi(k)$ and $\widehat{(\nabla_d^\perp \psi)}(k) = \frac{1}{3} \sum_{j=1}^3 2i \sin(k \cdot b_j) b_j^\perp \hat\psi(k) = i D^\perp(k) \hat\psi(k)$.

(2) Substituting $t_1 = k_1$, $t_2 = \frac{1}{2} k_1 + \frac{\sqrt{3}}{2} k_2$, $t_3 = \frac{1}{2} k_1 - \frac{\sqrt{3}}{2} k_2$ and $s_1 = -k_2$, $s_2 = \frac{\sqrt{3}}{2} k_1 - \frac{1}{2} k_2$, $s_3 = -\frac{\sqrt{3}}{2} k_1 - \frac{1}{2} k_2$, direct polynomial expansion gives all four identities (verified in exact rational arithmetic in `verify.py`, Check 1).

(3) Since $\sum_{b \in \mathcal{B}_0} b = 0$, $(\Delta_d u)(r) = \frac{2}{3} \sum_{b \in \mathcal{B}_0} (w \cdot b) = 0$. Similarly, $\frac{1}{3} \sum_{b \in \mathcal{B}_0} b^\perp = 0$ and $\frac{2}{3} \sum_{j=1}^3 b_j b_j^T = I_2$ (from $\sum t_j^2 = \frac{3}{2}|k|^2$), whence
$$(\nabla_d^\perp u)(r) = \frac{1}{3} \sum_{b \in \mathcal{B}_0} (w \cdot b)\, b^\perp = \left(\frac{2}{3} \sum_{j=1}^3 b_j b_j^T w\right)^\perp = w^\perp.$$

(4) For every $t \in \mathbb{R}$, Taylor's theorem gives $\frac{t^2}{2} - \frac{t^4}{24} \le 1 - \cos t \le \frac{t^2}{2}$. Summing over $j = 1, 2, 3$ and applying (2) yields $|k|^2 - \frac{1}{16}|k|^4 \le \lambda_d(k) \le |k|^2$. Finally, $\lambda_d(k) = 0 \iff k \cdot b_j \in 2\pi\mathbb{Z}$ for $j = 1, 2, 3 \iff k \cdot e_1, k \cdot e_2 \in 2\pi\mathbb{Z} \iff k \in \mathbb{T}^*$. $\square$

### Lemma 2.3 (Certified Brillouin-zone matrix inequalities).
*For $k \in \mathbb{R}^2 \setminus \mathbb{T}^*$, define the rank-$1$ real symmetric positive semidefinite matrix*
$$M_{\mathrm{loc}}(k) = \frac{D^\perp(k) D^\perp(k)^T}{\lambda_d(k)^2}.$$
*Then for every $L \ge 2$ and every $k \in \Lambda_L^* \setminus \{0\}$, with $\delta_0 = \frac{1}{500}$:*
1. $0 \preceq M(k) \preceq \lambda_d(k)^{-1} I_2$;
2. $0 \preceq M_{\mathrm{loc}}(k) \preceq M(k) + \delta_0 I_2$.

*Proof.*
(1) For each minimal representative $q \in R_k$, $P^T(q) \preceq I_2$ and $0 < \lambda_d(q) = \lambda_d(k) \le |q|^2$ by Lemma 2.2(4). Hence $\frac{P^T(q)}{|q|^2} \preceq \frac{1}{\lambda_d(k)} I_2$. Averaging over $q \in R_k$ yields $M(k) \preceq \lambda_d(k)^{-1} I_2$.

(2) Since $M_{\mathrm{loc}}(k)$ is $\mathbb{T}^*$-periodic, $M_{\mathrm{loc}}(q) = M_{\mathrm{loc}}(k)$ for every $q \in R_k$. Because $M(k) = |R_k|^{-1} \sum_{q \in R_k} P^T(q)/|q|^2$, it suffices to prove
$$M_{\mathrm{loc}}(q) \;\preceq\; \frac{P^T(q)}{|q|^2} + \delta_0 I_2 \qquad \text{for every } q \in \mathrm{BZ} \setminus \{0\},$$
where $\mathrm{BZ} = \{q \in \mathbb{R}^2 : |q| \le |q + g|\ \forall g \in \mathbb{T}^*\}$ is the closed hexagonal Brillouin zone. Both sides are $D_6$-equivariant under the $12$-element dihedral symmetry group of $\mathcal{B}_0$ (generated by reflection $(q_1, q_2) \mapsto (-q_1, q_2)$ and $\pi/3$-rotation), whose $12$ images of the right triangle
$$\Delta_{\mathrm{fund}} = \left\{(q_1, q_2) \in \mathbb{R}^2 \;:\; 0 \le q_2 \le \frac{2\pi}{\sqrt{3}},\;\; 0 \le q_1 \le \frac{q_2}{\sqrt{3}}\right\}$$
cover $\mathrm{BZ}$. Parameterizing $\Delta_{\mathrm{fund}}$ by $q_2 = \frac{2\pi}{\sqrt{3}} u$, $q_1 = \frac{2\pi}{3} u v$ with $(u, v) \in [0, 1]^2$, we need only certify the inequality on $(u, v) \in (0, 1] \times [0, 1]$.

For any symmetric positive definite $A \succ 0$ and vector $v \in \mathbb{R}^2$, $v v^T \preceq A \iff v^T A^{-1} v \le 1$ (conjugating by $A^{-1/2}$). Taking $A = \left(|q|^{-2} + \delta_0\right) t_q t_q^T + \delta_0 \hat q \hat q^T$ and $v = D^\perp(q)/\lambda_d(q)$, and using $D^\perp(q) \cdot t_q = (D(q) \cdot q)/|q|$ and $D^\perp(q) \cdot \hat q = -(D(q) \cdot q^\perp)/|q|$, the matrix inequality is equivalent to
$$\Gamma(q) := \lambda_d(q)^2 - \frac{(D(q) \cdot q)^2}{1 + \delta_0 |q|^2} - \frac{(D(q) \cdot q^\perp)^2}{\delta_0 |q|^2} \;\ge\; 0.$$

*Region I ($0 < u \le \frac{1}{4}$).* Every $q \in \Delta_{\mathrm{fund}}$ with $0 < u \le \frac{1}{4}$ satisfies $|q| \le \frac{4\pi}{3} \cdot \frac{1}{4} = \frac{\pi}{3} < \frac{21}{20} =: r_{\max}$. Since $|t_j| \le |q| < \sqrt{6}$, we have $t_j \sin t_j \ge 0$ and $t_j \sin t_j \le t_j^2 - \frac{1}{6} t_j^4 + \frac{1}{120} t_j^6$ for all $t_j \in \mathbb{R}$. Using Lemma 2.2(2) and $\sum_{j=1}^3 t_j^6 \le |q|^2 \sum_{j=1}^3 t_j^4 = \frac{9}{8} |q|^6$,
$$0 \;\le\; D(q) \cdot q = \frac{2}{3} \sum_{j=1}^3 t_j \sin t_j \;\le\; |q|^2 - \frac{1}{8} |q|^4 + \frac{1}{160} |q|^6.$$
Similarly, by Lemma 2.2(2) the $t_j$ and $t_j^3$ terms vanish in $D(q) \cdot q^\perp = \frac{2}{3} \sum_{j=1}^3 (\sin t_j - t_j + \frac{1}{6} t_j^3) s_j$. Using $|\sin t - t + \frac{1}{6} t^3| \le \frac{|t|^5}{120}$ and $|t_j s_j| \le \frac{1}{2}(t_j^2 + s_j^2) = \frac{1}{2} |q|^2$,
$$|D(q) \cdot q^\perp| \;\le\; \frac{1}{180} \sum_{j=1}^3 t_j^4 |t_j s_j| \;\le\; \frac{|q|^2}{360} \cdot \frac{9}{8} |q|^4 = \frac{1}{320} |q|^6.$$
Combining this with $\lambda_d(q) \ge |q|^2 - \frac{1}{16} |q|^4 > 0$ (so $\lambda_d(q)^2 \ge |q|^4(1 - \frac{1}{8}|q|^2 + \frac{1}{256}|q|^4)$) and $(1 + \delta_0 |q|^2)^{-1} \le 1$, expanding $(1 - \frac{1}{8}|q|^2 + \frac{1}{160}|q|^4)^2$ and dropping the negative term $-\frac{1}{640}|q|^{10}$ gives, for every $0 < |q| \le r_{\max}$,
$$\frac{\Gamma(q)}{|q|^6} \;\ge\; \frac{1}{8} - \frac{31}{1280} |q|^2 - \frac{5}{1024} |q|^4 - \frac{1}{25600} |q|^6 \;\ge\; \frac{151\,242\,983\,879}{1\,638\,400\,000\,000} > \frac{9}{100} > 0,$$
verified in exact rational arithmetic in `verify.py` (Check 2).

*Region II ($\frac{1}{4} \le u \le 1$, $0 \le v \le 1$).* On this compact rectangle away from $q = 0$, $\Gamma(q(u, v)) > \frac{9}{10000} > 0$ is certified rigorously in `verify.py` (Check 2) via adaptive centered-form first-order ball arithmetic (`flint.arb`) over $1{,}417$ exact-rational sub-boxes partitioning $[\frac{1}{4}, 1] \times [0, 1]$ (exact area $\frac{3}{4}$, maximum depth $7$). $\square$

### Lemma 2.4 (Exact dual Gaussian splitting and generating function).
*Fix $K, E_c, \beta > 0$, set $\kappa = \kappa(K, E_c) = \min(1, \frac{\sqrt{3} E_c}{2\delta_0 K})$, $\delta = \kappa \delta_0$, $E_c' = E_c - \frac{\delta K}{\sqrt{3}}$, and $z' = e^{-\beta E_c'}$. Define the positive semidefinite matrix $M_{\mathrm{rem}}(k) = M_\delta(k) - \kappa M_{\mathrm{loc}}(k) \succeq 0$ ($k \in \Lambda_L^* \setminus \{0\}$). Let $\psi : \Lambda_L \to \mathbb{R}$ and $\phi_{\mathrm{rem}} : \Lambda_L \to \mathbb{R}^2$ be independent centered Gaussian fields such that:*
- *$\psi$ takes values in $\mathcal{H}_0 = \{\psi : \Lambda_L \to \mathbb{R} : \sum_{r \in \Lambda_L} \psi(r) = 0\}$ with density proportional to*
$$\exp\left(-\frac{\sqrt{3}}{4 \kappa \beta K} \sum_{r \in \Lambda_L} \bigl((\Delta_d \psi)(r)\bigr)^2\right) d\psi,$$
  *so that $\mathbb{E}[|\hat\psi(k)|^2] = \frac{\kappa \beta K L^4}{|\Lambda_L| \lambda_d(k)^2}$ for $k \in \Lambda_L^* \setminus \{0\}$, and $\phi_{\mathrm{loc}} := \nabla_d^\perp \psi$ has covariance $\mathbb{E}[\hat\phi_{\mathrm{loc}}(k)\hat\phi_{\mathrm{loc}}(k)^*] = \frac{\kappa \beta K L^4}{|\Lambda_L|} M_{\mathrm{loc}}(k)$.*
- *$\phi_{\mathrm{rem}}$ has $\hat\phi_{\mathrm{rem}}(0) = 0$ and covariance $\mathbb{E}[\hat\phi_{\mathrm{rem}}(k)\hat\phi_{\mathrm{rem}}(k)^*] = \frac{\beta K L^4}{|\Lambda_L|} M_{\mathrm{rem}}(k)$.*

*Then for every real vector field $\sigma : \Lambda_L \to \mathbb{R}^2$,*
$$Z_L(\sigma) := \sum_{b \in \Omega_L} e^{-\beta H_L(b)} e^{i \langle b, \sigma \rangle} = Z_L(0) \bigl\langle \cos(\langle b, \sigma \rangle) \bigr\rangle_L$$
*satisfies the exact dual identity*
$$Z_L(\sigma) = \mathbb{E}_{\psi, \phi_{\mathrm{rem}}} \left[ \frac{1}{|\mathbb{R}^2/\mathbb{T}^*|} \int_{\mathbb{R}^2/\mathbb{T}^*} \prod_{r \in \Lambda_L} W_{z'}\bigl((\nabla_d^\perp \psi)(r) + \phi_{\mathrm{rem}}(r) + \theta + \sigma(r)\bigr) \, d\theta \right].$$
*Moreover, for every $f : \Lambda_L \to \mathbb{R}^2$ with $\sum_{r \in \Lambda_L} f(r) = 0$ (and $z < 1/3$ so $\langle \cdot \rangle_{\mathrm{dual}, L}$ is a probability measure),*
$$\left\langle e^{\langle \phi, f \rangle} \right\rangle_{\mathrm{dual}, L} = \exp\left(\frac{1}{2} \langle f, G_L f \rangle\right) \frac{Z_L(G_L f)}{Z_L(0)}.$$

*Proof.* By Lemma 2.3(2) and $\kappa \in (0, 1]$, $\kappa M_{\mathrm{loc}}(k) \preceq \kappa M(k) + \kappa \delta_0 I_2 \preceq M(k) + \delta I_2 = M_\delta(k)$, so $M_{\mathrm{rem}}(k) \succeq 0$. For $\psi \in \mathcal{H}_0$, Parseval's identity and $|\Lambda_L| = \frac{\sqrt{3}}{2} L^2$ give
$$\frac{\sqrt{3}}{4 \kappa \beta K} \sum_{r \in \Lambda_L} \bigl((\Delta_d \psi)(r)\bigr)^2 = \frac{|\Lambda_L|}{2 \kappa \beta K L^4} \sum_{k \in \Lambda_L^* \setminus \{0\}} \lambda_d(k)^2 |\hat\psi(k)|^2,$$
confirming $\mathbb{E}[|\hat\psi(k)|^2] = \frac{\kappa \beta K L^4}{|\Lambda_L| \lambda_d(k)^2}$ and $\mathbb{E}[\hat\phi_{\mathrm{loc}}(k)\hat\phi_{\mathrm{loc}}(k)^*] = \frac{\kappa \beta K L^4}{|\Lambda_L|} M_{\mathrm{loc}}(k)$. Hence $\phi_\delta = \nabla_d^\perp \psi + \phi_{\mathrm{rem}}$ is centered Gaussian with covariance $\mathbb{E}[\hat\phi_\delta(k)\hat\phi_\delta(k)^*] = \frac{\beta K L^4}{|\Lambda_L|} M_\delta(k)$, so for any $b : \Lambda_L \to \mathcal{B}_0 \cup \{0\}$,
$$\mathbb{E}\bigl[e^{i \langle b, \phi_\delta \rangle}\bigr] = \exp\left(-\frac{\beta K}{2 |\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} \hat b(k)^* M_\delta(k) \hat b(k)\right).$$
Expanding $\prod_{r \in \Lambda_L} W_{z'}(\phi_\delta(r) + \theta + \sigma(r))$ into a sum over $b : \Lambda_L \to \mathcal{B}_0 \cup \{0\}$, the zero-mode integral satisfies $|\mathbb{R}^2/\mathbb{T}^*|^{-1} \int_{\mathbb{R}^2/\mathbb{T}^*} e^{i \theta \cdot \sum_r b(r)} \, d\theta = \mathbf{1}_{\sum_r b(r) = 0}$ because $\sum_r b(r) \in \mathbb{T}$ and $\mathbb{T}^*$ is the dual lattice ($e_i \cdot g_j = 2\pi\delta_{ij}$). Applying Lemma 2.1 recovers $Z_L(\sigma) = \sum_{b \in \Omega_L} e^{-\beta H_L(b)} e^{i \langle b, \sigma \rangle}$. Since $\Omega_L = -\Omega_L$ and $H_L(-b) = H_L(b)$, the imaginary part vanishes, giving $Z_L(\sigma) = Z_L(0) \langle \cos(\langle b, \sigma \rangle) \rangle_L$.

Finally, for the unshifted dual field $\phi$ (with covariance $G_L$) and any zero-sum $f : \Lambda_L \to \mathbb{R}^2$, the vector $\sigma = G_L f$ lies in $\operatorname{Range}(G_L)$. Completing the square and applying the real translation $\phi \mapsto \phi + G_L f$ inside $\operatorname{Range}(G_L)$ yields
$$\mathbb{E}_\phi\bigl[e^{\langle \phi, f \rangle} F_z(\phi)\bigr] = e^{\frac{1}{2} \langle f, G_L f \rangle} \mathbb{E}_\phi\bigl[F_z(\phi + G_L f)\bigr] = e^{\frac{1}{2} \langle f, G_L f \rangle} Z_L(G_L f).$$
Dividing by $\mathbb{E}_\phi[F_z(\phi)] = Z_L(0)$ completes the proof. $\square$

---

## 3. Metric Equivalence and Multiscale Square-Covering Geometry on $\Lambda_L$

Identify each site $r \in \Lambda_L = \mathbb{T} / L\mathbb{T}$ with its lattice coordinates $(m, n) \in (\mathbb{Z}/L\mathbb{Z})^2$ via $r = m e_1 + n e_2$. For $a \in \mathbb{Z}/L\mathbb{Z}$, write $\|a\|_L = \min_{q \in \mathbb{Z}} |a + q L|$. Define the coordinate $\ell_\infty$ distance and Euclidean torus distance on $\Lambda_L$ by
$$d_\infty(r_1, r_2) = \max\bigl(\|m_1 - m_2\|_L,\, \|n_1 - n_2\|_L\bigr), \qquad d_2(r_1, r_2) = \min_{w \in L\mathbb{T}} |r_1 - r_2 + w|_2.$$
For sets $A, B \subseteq \Lambda_L$, set $d_\infty(A, B) = \min_{x \in A, y \in B} d_\infty(x, y)$ and $\operatorname{diam}_\infty(A) = \max_{x, y \in A} d_\infty(x, y)$.

### Lemma 3.1 (Bilipschitz metric equivalence and charge gap).
1. *For every $L \ge 2$ and all $r_1, r_2 \in \Lambda_L$,*
$$\frac{\sqrt{3}}{2} d_\infty(r_1, r_2) \;\le\; d_2(r_1, r_2) \;\le\; \sqrt{3}\, d_\infty(r_1, r_2).$$
2. *Every triangular-lattice nearest-neighbor step $b \in \mathcal{B}_0$ satisfies $d_\infty(r, r + b) = 1$ and $d_2(r, r + b) = 1$ (for $L \ge 3$; for $L = 2$, $d_\infty = 1$).*
3. *For every nonzero $Q \in \mathbb{T} \setminus \{0\}$, $|Q|_2 \ge 1$.*

*Proof.*
(1) For any $(a, b) \in \mathbb{Z}^2$, $|a e_1 + b e_2|_2^2 = a^2 + a b + b^2 = \frac{3}{4} a^2 + (b + \frac{1}{2} a)^2 = \frac{3}{4} b^2 + (a + \frac{1}{2} b)^2$, so $\frac{3}{4} \max(a^2, b^2) \le |a e_1 + b e_2|_2^2 \le 3 \max(a^2, b^2)$. Choosing representatives of $r_1 - r_2$ with $|m| = \|m_1 - m_2\|_L$ and $|n| = \|n_1 - n_2\|_L$ gives $d_2(r_1, r_2) \le |m e_1 + n e_2|_2 \le \sqrt{3}\, d_\infty(r_1, r_2)$. Conversely, for every $(p, q) \in \mathbb{Z}^2$, $\max(|m + pL|, |n + qL|) \ge d_\infty(r_1, r_2)$, so $|(m + pL)e_1 + (n + qL)e_2|_2 \ge \frac{\sqrt{3}}{2} d_\infty(r_1, r_2)$. Taking the minimum over $(p, q) \in \mathbb{Z}^2$ yields the lower bound.

(2) In $(m, n)$-coordinates, $\mathcal{B}_0 = \{\pm(1, 0), \pm(0, 1), \pm(1, -1)\}$, each having $\max(|m|, |n|) = 1$.

(3) If $Q = a e_1 + b e_2$ with $(a, b) \in \mathbb{Z}^2 \setminus \{(0, 0)\}$, then $|Q|_2^2 = a^2 + a b + b^2 = \frac{1}{2}(a^2 + b^2 + (a+b)^2) \in \mathbb{Z}_{\ge 1}$, hence $|Q|_2 \ge 1$. $\square$

### 3.1. Vector Charge Densities, Ensembles, and Nested Square Covers

A **charge density** is a non-identically-zero function $\rho : \Lambda_L \to \mathcal{B}_0 \cup \{0\}$. Its support is $\operatorname{supp}(\rho) = \{r \in \Lambda_L : \rho(r) \ne 0\}$, its size is $\|\rho\|_1 = \sum_{r \in \Lambda_L} |\rho(r)|_2 = |\operatorname{supp}(\rho)|$, its total charge is $Q(\rho) = \sum_{r \in \Lambda_L} \rho(r) \in \mathbb{T}$, and its coordinate diameter is $d(\rho) = \operatorname{diam}_\infty(\operatorname{supp}(\rho))$. We call $\rho$ **neutral** if $Q(\rho) = 0$ and **non-neutral** otherwise. Every neutral density has $\|\rho\|_1 \ge 2$ and $d(\rho) \ge 1$. For each $\rho$, fix a deterministic center $c(\rho) \in \operatorname{supp}(\rho)$ and define
$$D(\rho) = \{x \in \Lambda_L : d_\infty(x, c(\rho)) < 2 d(\rho)\}, \quad D^+(\rho) = \{x \in \Lambda_L : d_\infty(x, c(\rho)) \le 2 d(\rho) + 1\},$$
$$D^{++}(\rho) = \{x \in \Lambda_L : d_\infty(x, c(\rho)) \le 2 d(\rho) + 2\}.$$
An **ensemble** $\mathcal{E}$ is a finite (possibly empty) set of charge densities with pairwise disjoint supports.

Fix the explicit multiscale parameters (certified in `verify.py`, Check 4):
$$\alpha = \frac{3}{2}, \qquad M = 2^{18} = 262\,144, \qquad b = 23, \qquad k_* = 10.$$
For an integer $k \ge 0$, a **$2^k \times 2^k$ square** in $\Lambda_L$ is a set of the form $s = \{(a + i \bmod L,\, b' + j \bmod L) : 0 \le i, j < 2^k\}$ for some $(a, b') \in (\mathbb{Z}/L\mathbb{Z})^2$ (if $2^k \ge L$, then $s = \Lambda_L$). Note that $\operatorname{diam}_\infty(s) \le 2^k - 1$.

### Lemma 3.2 (Inductive nested minimal covers).
*For every density $\rho$, there exists a sequence of minimal $2^k \times 2^k$ covers $S_k(\rho)$ of $\operatorname{supp}(\rho)$ ($k \ge 0$) such that, defining*
$$S_k^{\mathrm{sep}}(\rho) = \begin{cases} \emptyset & \text{if } |S_k(\rho)| = 1, \\ \bigl\{s \in S_k(\rho) : d_\infty(s', s) \ge 2 M 2^{\alpha(k+1)} \ \forall s' \in S_k(\rho) \setminus \{s\}\bigr\} & \text{if } |S_k(\rho)| \ge 2, \end{cases}$$
*whenever $k \ge 1$ and $s \in S_k^{\mathrm{sep}}(\rho)$ has anchor $(a, b')$, the concentric doubled $2^{k+1} \times 2^{k+1}$ square $2s$ with anchor $(a - 2^{k-1}, b' - 2^{k-1}) \pmod L$ belongs to $S_{k+1}(\rho)$ and has the exact same continuous center $c_{2s} = c_s$.*

*Proof.* Construct $S_k(\rho)$ inductively for $k = 0, 1, 2, \dots$. Given a minimal cover $S_k(\rho)$ ($k \ge 1$), let $S_{k+1}^{(0)}$ be any minimal $2^{k+1} \times 2^{k+1}$ cover of $\operatorname{supp}(\rho)$. For every $s \in S_k^{\mathrm{sep}}(\rho)$, since $S_k(\rho)$ is minimal, $s \cap \operatorname{supp}(\rho) \ne \emptyset$, and every site in $\operatorname{supp}(\rho) \setminus s$ lies at $d_\infty$-distance $\ge 2 M 2^{\alpha(k+1)} > 2^{k+1}$ from $s$. Consequently, no $2^{k+1} \times 2^{k+1}$ square can intersect both $s \cap \operatorname{supp}(\rho)$ and $\operatorname{supp}(\rho) \setminus s$. Because $s \cap \operatorname{supp}(\rho)$ is already covered by $2s$, minimality of $S_{k+1}^{(0)}$ forces $S_{k+1}^{(0)}$ to contain exactly one square $s'$ intersecting $s \cap \operatorname{supp}(\rho)$, and $s'$ covers no other points of $\operatorname{supp}(\rho)$. Replacing $s'$ by $2s$ for every $s \in S_k^{\mathrm{sep}}(\rho)$ preserves cardinality and produces a minimal cover $S_{k+1}(\rho)$. Since $2^{k-1} \in \mathbb{Z}$ for $k \ge 1$, the continuous coordinate center of $2s$ is $(a - 2^{k-1} + \frac{2^{k+1}-1}{2}, b' - 2^{k-1} + \frac{2^{k+1}-1}{2}) = (a + \frac{2^k - 1}{2}, b' + \frac{2^k - 1}{2}) = c_s$. $\square$

Set $A_k(\rho) = |S_k(\rho)|$ for $k \ge 0$, $A_{-1}(\rho) = A_0(\rho) = \|\rho\|_1$, and for $d(\rho) \ge 1$ define
$$n(\rho) = \bigl\lceil \log_2\bigl(M\, d(\rho)^\alpha\bigr) \bigr\rceil, \qquad A(\rho) = \sum_{k=0}^{n(\rho)} A_k(\rho).$$

### Proposition 3.3 (Square-covering entropy bound).
*With $\alpha = \frac{3}{2}$, $M = 2^{18}$, $b = 23$, $k_* = 10$, $D_{1,1} = 36$, and $D_{1,0} = 535$, every density $\rho$ with $d(\rho) \ge 1$ satisfies*
$$\log_2\bigl(d(\rho) + 1\bigr) \;\le\; A(\rho) \;\le\; D_{1,0} \|\rho\|_1 + D_{1,1} \sum_{k = k_*}^\infty |S_k^{\mathrm{sep}}(\rho)|.$$

*Proof.* For the lower bound, $A_k(\rho) \ge 1$ for every $k$, so $A(\rho) \ge n(\rho) + 1 \ge \log_2(M d(\rho)^{3/2}) + 1 > \log_2(d(\rho) + 1)$.

For the upper bound, define $\gamma(k) = \lfloor \alpha^{-1}(k - b) \rfloor = \lfloor \frac{2}{3}(k - 23) \rfloor$ for integers $k \ge b$. We first prove the recursion
$$A_k(\rho) \;\le\; \frac{1}{2} A_{\gamma(k)}(\rho) + |S_{\gamma(k)}^{\mathrm{sep}}(\rho)| \qquad \text{whenever } k \ge b \text{ and } A_{\gamma(k)}(\rho) \ge 2. \tag{3.1}$$
Indeed, if $2^k \ge L$ then $A_k(\rho) = 1 \le \frac{1}{2} \cdot 2 \le \frac{1}{2} A_{\gamma(k)}(\rho)$. Assume $2^k < L$. Set $S_{\gamma(k)}^{(2)}(\rho) = S_{\gamma(k)}(\rho) \setminus S_{\gamma(k)}^{\mathrm{sep}}(\rho)$, and form the simple graph $G$ on vertex set $S_{\gamma(k)}^{(2)}(\rho)$ where $s_1 \sim s_2$ if $d_\infty(s_1, s_2) < 2 M 2^{\alpha(\gamma(k)+1)}$. Since $A_{\gamma(k)}(\rho) \ge 2$, $G$ has no isolated vertices.

*Claim 3.4.* Every finite simple graph $G$ with no isolated vertices can be covered by at most $\lfloor |V(G)|/2 \rfloor$ connected subsets of size $2$ or $3$.
*(Proof of Claim 3.4: Reduce to a spanning forest of $G$ with no isolated vertices; since $\sum_i \lfloor n_i/2 \rfloor \le \lfloor (\sum_i n_i)/2 \rfloor$, it suffices to treat a single connected tree $T$ on $n \ge 2$ vertices by induction on $n$. For $n \in \{2, 3\}$, take $V(T)$ itself ($1 = \lfloor n/2 \rfloor$ set). For $n \ge 4$, root $T$ arbitrarily and let $v_1$ be a vertex of maximum depth, with parent $v_2$. Case 1: $v_2$ has a second child $v_3 \ne v_1$ (also a leaf by maximality of depth); since $n \ge 4$, $v_2$ has another neighbor outside $\{v_1, v_3\}$. Take the connected $3$-vertex set $\{v_1, v_2, v_3\}$ and delete the two leaves $\{v_1, v_3\}$; the remaining tree $T' = T \setminus \{v_1, v_3\}$ is connected with $n - 2 \ge 2$ vertices, so induction yields $1 + \lfloor (n-2)/2 \rfloor = \lfloor n/2 \rfloor$ covering sets. Case 2: $v_1$ is the unique child of $v_2$; since $n \ge 4$, $v_2$ has a parent $v_3$ which has another neighbor outside $\{v_2\}$. Take the connected $2$-vertex set $\{v_1, v_2\}$ and delete $\{v_1, v_2\}$; the remaining tree $T' = T \setminus \{v_1, v_2\}$ is connected with $n - 2 \ge 2$ vertices, again yielding $1 + \lfloor (n-2)/2 \rfloor = \lfloor n/2 \rfloor$ covering sets.)*

For any connected triple $\{s_1, s_2, s_3\}$ (or pair $\{s_1, s_2\}$) in $G$ with $s_2$ adjacent to $s_1$ and $s_3$, pick $x_0 \in s_2$. Every $x \in s_1 \cup s_2 \cup s_3$ satisfies
$$d_\infty(x, x_0) \;\le\; 2 \cdot 2^{\gamma(k)} + 2 M 2^{\alpha(\gamma(k)+1)} \;\le\; \bigl(2 + 2 M 2^\alpha\bigr) 2^{k - b} \;<\; \frac{1}{4} \cdot 2^k \;<\; 2^{k-1} - 1,$$
using $\alpha \gamma(k) \le k - b$ and $(2 + 2^{19} \cdot 2^{3/2})/2^{23} < 1/4$ (certified in `verify.py`, Check 4). Thus $s_1 \cup s_2 \cup s_3$ lies inside the $2^k \times 2^k$ square $\{x : d_\infty(x, x_0) \le 2^{k-1} - 1\}$ without wrapping around the torus (since $2^{k-1} < L/2$). Covering $S_{\gamma(k)}^{(2)}(\rho)$ by at most $\frac{1}{2} |S_{\gamma(k)}^{(2)}(\rho)|$ such squares and each $s \in S_{\gamma(k)}^{\mathrm{sep}}(\rho)$ by one $2^k \times 2^k$ square establishes (3.1).

Next, check that $A_{\gamma(k)}(\rho) \ge 2$ for every $b \le k \le n(\rho)$: since $n(\rho) < 18 + 1 + \frac{3}{2}\log_2 d(\rho)$ and $b = 23$,
$$\gamma(k) \;\le\; \frac{2}{3}(k - 23) \;<\; \log_2 d(\rho) - \frac{8}{3} \;<\; \log_2 d(\rho) - 1,$$
so $2^{\gamma(k)} < \frac{1}{2} d(\rho)$ and a single $2^{\gamma(k)} \times 2^{\gamma(k)}$ square cannot cover $\operatorname{supp}(\rho)$.

For each $k \in \{0, \dots, n(\rho)\}$, let $\ell(k) \ge 0$ be the largest integer such that $\gamma^{\ell(k)-1}(k) \ge b$ (with $\ell(k) = 0$ if $k < b$). Iterating (3.1) $\ell(k)$ times yields
$$A_k(\rho) \;\le\; 2^{-\ell(k)} A_{\gamma^{\ell(k)}(k)}(\rho) + \sum_{m=0}^{\ell(k)-1} 2^{-m} \bigl|S_{\gamma^{m+1}(k)}^{\mathrm{sep}}(\rho)\bigr| \;\le\; 2^{-\ell(k)} \|\rho\|_1 + \sum_{m=0}^{\ell(k)-1} 2^{-m} \bigl|S_{\gamma^{m+1}(k)}^{\mathrm{sep}}(\rho)\bigr|.$$
Since $\alpha^{-1}(x - b) - 1 < \gamma(x) \le \alpha^{-1}(x - b)$, induction on $r \ge 1$ gives
$$\alpha^{-r} k - (b + \alpha) \sum_{j=1}^r \alpha^{-j} \;\le\; \gamma^r(k) \;\le\; \alpha^{-r} k - b \sum_{j=1}^r \alpha^{-j}. \tag{3.2}$$
Set $k_0 = \frac{\alpha(b + 1)}{\alpha - 1} = 72$. Since $b + \frac{b+\alpha}{\alpha-1} = \frac{\alpha(b+1)}{\alpha-1} = k_0$, whenever $k \ge k_0$ and $r \ge 0$ satisfies $\alpha^{-r} k \ge k_0$, (3.2) implies $\gamma^r(k) \ge b$, whence $\ell(k) \ge \lfloor \frac{\log_2(k/k_0)}{\log_2 \alpha} \rfloor + 1 > \frac{\log_2(k/k_0)}{\log_2 \alpha}$. Writing $p = (\log_2 \alpha)^{-1} > 1$, integral comparison yields
$$\sum_{k=0}^{n(\rho)} 2^{-\ell(k)} \;\le\; k_0 + \sum_{k = k_0}^\infty \left(\frac{k_0}{k}\right)^p \;\le\; k_0 + 1 + \frac{k_0}{p - 1}.$$
For the separated-square sum, let $N_{r, j} = \{k \ge 0 : \gamma^r(k) = j\}$. If $k_-, k_+ \in N_{r, j}$, subtracting the two sides of (3.2) gives $\alpha^{-r}(k_+ - k_-) \le \alpha \sum_{i=1}^r \alpha^{-i} < \frac{\alpha}{\alpha - 1}$, so $|N_{r, j}| \le \alpha^r \frac{\alpha}{\alpha - 1} + 1 \le \alpha^r \frac{2\alpha}{\alpha - 1}$. Summing over $k$ and exchanging sums gives
$$\sum_{k=0}^{n(\rho)} \sum_{m=0}^{\ell(k)-1} 2^{-m} \bigl|S_{\gamma^{m+1}(k)}^{\mathrm{sep}}(\rho)\bigr| \;\le\; \sum_{j=0}^\infty \left(\sum_{m=0}^\infty 2^{-m} |N_{m+1, j}|\right) |S_j^{\mathrm{sep}}(\rho)| \;\le\; D_{1,1} \sum_{j=0}^\infty |S_j^{\mathrm{sep}}(\rho)|,$$
where $D_{1,1} = \frac{2 \alpha^2}{\alpha - 1} \sum_{m=0}^\infty (\alpha/2)^m = \frac{4 \alpha^2}{(\alpha - 1)(2 - \alpha)} = 36$. Finally, for $0 \le j < k_* = 10$ we have $|S_j^{\mathrm{sep}}(\rho)| \le A_j(\rho) \le \|\rho\|_1$, so splitting at $j = k_*$ gives
$$A(\rho) \;\le\; \left(k_0 + 1 + \frac{k_0}{p - 1} + k_* D_{1,1}\right) \|\rho\|_1 + D_{1,1} \sum_{j = k_*}^\infty |S_j^{\mathrm{sep}}(\rho)|.$$
In `verify.py` (Check 4), $k_0 + 1 + \frac{k_0}{p-1} + k_* D_{1,1} < 535 = D_{1,0}$ is certified in `arb`. $\square$

---

## 4. Vector Combinatorial Multiscale Expansion

A density $\rho'$ is **compatible** with an ensemble $\mathcal{E}$ if $\rho' = \sum_{\rho \in \mathcal{E}} \varepsilon(\rho', \rho) \rho$ with $\varepsilon(\rho', \rho) \in \{-1, 0, 1\}$ (unique by disjointness of supports in $\mathcal{E}$). We write $\mathcal{E}_1 \to \mathcal{E}_2$ if every density in $\mathcal{E}_2$ is compatible with $\mathcal{E}_1$, and $\rho_1 \subset \rho_2$ if $\operatorname{supp}(\rho_1) \subseteq \operatorname{supp}(\rho_2)$ and $\rho_1 = \rho_2$ on $\operatorname{supp}(\rho_1)$. Because $\mathcal{B}_0 = -\mathcal{B}_0$ and supports remain disjoint, every density compatible with an ensemble of $\mathcal{B}_0$-valued densities is again $\mathcal{B}_0$-valued. For an integer $k \ge -1$, an ensemble $\mathcal{E}$ is a **$k$-ensemble** if $d_\infty(\rho_1, \rho_2) > 2^k$ for all distinct $\rho_1, \rho_2 \in \mathcal{E}$.

### Lemma 4.1 (One-scale convex splitting into $k$-ensembles).
*Let $k \ge 0$ and let $\mathcal{E}$ be a $(k-1)$-ensemble with real coefficients $(K(\rho))_{\rho \in \mathcal{E}}$. There exist a finite family $\mathcal{F}'$ of $k$-ensembles with $\mathcal{E} \to \mathcal{E}'$, positive weights $(c_{\mathcal{E}'})_{\mathcal{E}' \in \mathcal{F}'}$ summing to $1$, and real coefficients $(K'(\rho))_{\rho \in \mathcal{E}'}$ such that for every vector field $\Psi : \Lambda_L \to \mathbb{R}^2$,*
$$\prod_{\rho \in \mathcal{E}} \bigl(1 + K(\rho) \cos\langle \Psi, \rho \rangle\bigr) = \sum_{\mathcal{E}' \in \mathcal{F}'} c_{\mathcal{E}'} \prod_{\rho \in \mathcal{E}'} \bigl(1 + K'(\rho) \cos\langle \Psi, \rho \rangle\bigr), \tag{4.1}$$
*and for every $\mathcal{E}' \in \mathcal{F}'$ and every $\rho \in \mathcal{E}'$:*
1. *(Connectivity) For every partition $\rho = \rho_A + \rho_B$ into two nonzero densities with disjoint supports that are each compatible with $\mathcal{E}$, one has $d_\infty(\rho_A, \rho_B) \le 2^k$.*
2. *(Coefficient bound)*
$$|K'(\rho)| \;\le\; 3^{25 A_{k-1}(\rho)} \prod_{\rho' \in \mathcal{E}} |K(\rho')|^{|\varepsilon(\rho, \rho')|}.$$

*Proof.* Repeatedly apply the exact trigonometric convex-combination identity (verified in `verify.py`, Check 6)
$$\begin{aligned}
(1 + K_1 \cos\theta_1)(1 + K_2 \cos\theta_2) &= \frac{1}{3}(1 + 3 K_1 \cos\theta_1) + \frac{1}{3}(1 + 3 K_2 \cos\theta_2) \\
&\quad + \frac{1}{6}\bigl(1 + 3 K_1 K_2 \cos(\theta_1 - \theta_2)\bigr) + \frac{1}{6}\bigl(1 + 3 K_1 K_2 \cos(\theta_1 + \theta_2)\bigr)
\end{aligned} \tag{4.2}$$
to any pair of distinct densities $\rho_1, \rho_2$ in an intermediate ensemble $\mathcal{I}$ satisfying $d_\infty(\rho_1, \rho_2) \le 2^k$, expanding the product into four branches. Each step strictly reduces the number of densities in $\mathcal{I}$, so the procedure terminates in a finite family $\mathcal{F}'$ of $k$-ensembles satisfying (4.1) with $c_{\mathcal{E}'} > 0$, $\sum c_{\mathcal{E}'} = 1$, and $\mathcal{E} \to \mathcal{E}'$.

For (1), two densities in $\mathcal{I}$ are merged into $\rho_1 \pm \rho_2$ only when $d_\infty(\rho_1, \rho_2) \le 2^k$. By induction on the sequence of merges forming $\rho$, the graph on the constituents $\{\rho' \in \mathcal{E} : \varepsilon(\rho, \rho') \ne 0\}$ with edges $\{d_\infty \le 2^k\}$ is connected, so any bipartition $\rho = \rho_A + \rho_B$ compatible with $\mathcal{E}$ crosses at least one edge of length $\le 2^k$, giving $d_\infty(\rho_A, \rho_B) \le 2^k$.

For (2), track a fixed $\rho \in \mathcal{E}'$ backwards along its branch. At an application of (4.2) to $\{\rho_1, \rho_2\} \subset \mathcal{I}$ with $d_\infty(\rho_1, \rho_2) \le 2^k$, there are four cases:
- (i) $\operatorname{supp}(\rho_1) \subseteq \operatorname{supp}(\rho)$ and $\operatorname{supp}(\rho_2) \cap \operatorname{supp}(\rho) = \emptyset$: only the branch eliminating $\rho_2$ remains compatible with $\rho$, multiplying the coefficient by $3$. Since $d_\infty(\rho_1, \rho_2) \le 2^k$, at least one constituent $\rho' \in \mathcal{E}$ of $\rho_2$ satisfies $\rho' \cap \rho = \emptyset$ and $d_\infty(\rho, \rho') \le 2^k$; eliminating $\rho_2$ removes all its constituents permanently from the branch, so this happens at most $|\{\rho' \in \mathcal{E} : \rho' \cap \rho = \emptyset,\, d_\infty(\rho, \rho') \le 2^k\}|$ times.
- (ii) Symmetric to (i) with $\rho_1, \rho_2$ interchanged.
- (iii) $\operatorname{supp}(\rho_1), \operatorname{supp}(\rho_2) \subseteq \operatorname{supp}(\rho)$: only a merge branch $\rho_1 \pm \rho_2$ remains compatible with $\rho$, multiplying the coefficient by $3$ and reducing the number of constituents of $\rho$ by $1$; this occurs exactly $|\{\rho' \in \mathcal{E} : \varepsilon(\rho, \rho') \ne 0\}| - 1$ times.
- (iv) Both disjoint from $\rho$: no effect on the coefficient of $\rho$.

Combining all cases gives $|K'(\rho)| \le 3^{n_{\mathcal{E}}(\rho)} \prod_{\rho' \in \mathcal{E}} |K(\rho')|^{|\varepsilon(\rho, \rho')|}$, where $n_{\mathcal{E}}(\rho) = |\{\rho' \in \mathcal{E} : d_\infty(\rho, \rho') \le 2^k\}|$. It remains to prove $n_{\mathcal{E}}(\rho) \le 25 A_{k-1}(\rho)$:
- For $k = 0$: $\mathcal{E}$ is a $(-1)$-ensemble (disjoint supports), and for each $x \in \operatorname{supp}(\rho)$ the $d_\infty$-ball $\{y : d_\infty(x, y) \le 1\}$ has at most $9$ sites, so $n_{\mathcal{E}}(\rho) \le 9 |\operatorname{supp}(\rho)| = 9 A_{-1}(\rho) \le 25 A_{-1}(\rho)$.
- For $k \ge 1$: if $2^{k-1} \ge \lfloor L/2 \rfloor$, then $|\mathcal{E}| \le 1$ and $n_{\mathcal{E}}(\rho) \le 1 \le 25 A_{k-1}(\rho)$. Otherwise, cover $\operatorname{supp}(\rho)$ by $A_{k-1}(\rho)$ squares of side $2^{k-1}$. For each such square $s$, the neighborhood $\{x \in \Lambda_L : d_\infty(x, s) \le 2^k\}$ is contained in the union of $5 \times 5 = 25$ squares of side $2^{k-1}$. Every $2^{k-1} \times 2^{k-1}$ square has $d_\infty$-diameter $2^{k-1} - 1 < 2^{k-1}$, whereas distinct densities in the $(k-1)$-ensemble $\mathcal{E}$ have $d_\infty$-distance $> 2^{k-1}$; hence each $2^{k-1} \times 2^{k-1}$ square intersects **at most one** density in $\mathcal{E}$. Therefore $n_{\mathcal{E}}(\rho) \le 25 A_{k-1}(\rho)$. $\square$

### Theorem 4.2 (Multiscale vector ensemble expansion).
*Set $D_2 = 25 \ln 3$. For every $L \ge 2$ and $z' > 0$, there exist a finite collection $\mathcal{F}$ of ensembles of $\mathcal{B}_0$-valued densities, positive weights $(c_{\mathcal{N}})_{\mathcal{N} \in \mathcal{F}}$ summing to $1$, and real coefficients $(K(\rho))_{\rho \in \mathcal{N}}$ such that for every vector field $\Psi : \Lambda_L \to \mathbb{R}^2$,*
$$\prod_{r \in \Lambda_L} W_{z'}\bigl(\Psi(r)\bigr) = \sum_{\mathcal{N} \in \mathcal{F}} c_{\mathcal{N}} \prod_{\rho \in \mathcal{N}} \bigl(1 + K(\rho) \cos\langle \Psi, \rho \rangle\bigr), \tag{4.3}$$
*and every $\mathcal{N} \in \mathcal{F}$ satisfies:*
- *(a) $\mathcal{N}$ contains at most one non-neutral density.*
- *(b) Every two distinct densities $\rho_1, \rho_2 \in \mathcal{N}$ satisfy $d_\infty(\rho_1, \rho_2) \ge M (\min(d(\rho_1), d(\rho_2)))^\alpha$; if $\rho_c \in \mathcal{N}$ is non-neutral and $\rho \in \mathcal{N} \setminus \{\rho_c\}$, then $d_\infty(\rho, \rho_c) \ge M d(\rho)^\alpha$.*
- *(c) For every neutral $\rho \in \mathcal{N}$ and every decomposition $\rho = \rho_1 + \rho_2$ into two nonzero densities with disjoint supports, if $d_\infty(\rho_1, \rho_2) \ge 2 M (\min(d(\rho_1), d(\rho_2)))^\alpha$, then both $\rho_1$ and $\rho_2$ are non-neutral.*
- *(d) Every neutral $\rho \in \mathcal{N}$ satisfies*
$$|K(\rho)| \;\le\; e^{D_2 A(\rho)} \bigl(6 e^{D_2} z'\bigr)^{\|\rho\|_1}.$$
- *(e) For every $k \ge 1$ and every pair of distinct neutral densities $\rho_1, \rho_2 \in \mathcal{N}$ with $d(\rho_1), d(\rho_2) \in [2^k - 1, 2^{k+1} - 2]$, one has $D(\rho_1) \cap D(\rho_2) = \emptyset$.*

*Proof.* First expand the single-site weight exactly as a uniform convex combination:
$$W_{z'}(v) = 1 + 2 z' \sum_{j=1}^3 \cos(b_j \cdot v) = \frac{1}{3} \sum_{j=1}^3 \bigl(1 + 6 z' \cos(b_j \cdot v)\bigr).$$
Taking the product over $r \in \Lambda_L$ gives $\prod_{r \in \Lambda_L} W_{z'}(\Psi(r)) = 3^{-L^2} \sum_{\mathbf{q} \in \{b_1, b_2, b_3\}^{\Lambda_L}} \prod_{r \in \Lambda_L} (1 + 6 z' \cos(\mathbf{q}(r) \cdot \Psi(r)))$. Fix $\mathbf{q}$ and set $\mathcal{Q}_{-1} = \{\mathbf{q}(r)\delta_r : r \in \Lambda_L\}$ (a $(-1)$-ensemble with $K(\rho) = 6 z'$) and $\mathcal{G}_{-1} = \emptyset$.

Inductively for $k = 0, 1, 2, \dots$: given $(\mathcal{Q}_{k-1}, \mathcal{G}_{k-1})$ where $\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$ is a $(k-1)$-ensemble and $\mathcal{G}_{k-1}$ consists of neutral densities, if $|\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}| \le 1$ set $\mathcal{Q}_k = \mathcal{Q}_{k-1}$ and $\mathcal{G}_k = \mathcal{G}_{k-1}$. Otherwise apply Lemma 4.1 to $\mathcal{E} = \mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$ to split its product into a convex combination of $k$-ensembles $\mathcal{E}'$, and for each branch set $\mathcal{Q}_k = \mathcal{E}' \cup \mathcal{G}_{k-1}$. Then initialize $\mathcal{G}_k = \mathcal{G}_{k-1}$ and iterate over all neutral $\rho \in \mathcal{Q}_k \setminus \mathcal{G}_{k-1}$ in ascending order of $d(\rho)$, adjoining $\rho$ to $\mathcal{G}_k$ if
$$d_\infty(\rho', \rho) \ge M (\min(d(\rho'), d(\rho)))^\alpha \quad \forall \rho' \in \mathcal{Q}_k \text{ neutral}, \qquad d_\infty(\rho', \rho) \ge M d(\rho)^\alpha \quad \forall \rho' \in \mathcal{Q}_k \setminus \mathcal{G}_k.$$
Since $\Lambda_L$ is finite, once $2^k \ge \lfloor L/2 \rfloor$ every branch has $|\mathcal{Q}_k \setminus \mathcal{G}_k| \le 1$, so the process terminates in a finite collection $\mathcal{F}$ satisfying (4.3), (a), and (b).

*Claim:* If $k \ge 0$ and $\rho \in \mathcal{Q}_k$ is neutral with $M d(\rho)^\alpha \le 2^k$, then $\rho \in \mathcal{G}_k$.
*(Proof: If $\rho \notin \mathcal{G}_{k-1}$, then every $\rho' \in \mathcal{Q}_k \setminus \mathcal{G}_{k-1}$ distinct from $\rho$ satisfies $d_\infty(\rho, \rho') > 2^k \ge M d(\rho)^\alpha \ge M(\min(d(\rho'), d(\rho)))^\alpha$, while every $\rho' \in \mathcal{G}_{k-1}$ already satisfied the separation inequality against all of $\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$ and hence against its descendant $\rho$. Thus $\rho$ is adjoined to $\mathcal{G}_k$.)*

For (c), let $\rho = \rho_1 + \rho_2$ with $d(\rho_1) \le d(\rho_2)$ and $d_\infty(\rho_1, \rho_2) \ge 2 M d(\rho_1)^\alpha =: R$. If $d(\rho_1) = 0$, then $|\operatorname{supp}(\rho_1)| = 1$ so $|Q(\rho_1)|_2 = 1 \ne 0$, and since $Q(\rho_1) + Q(\rho_2) = 0$ both $\rho_1, \rho_2$ are non-neutral. Assume $d(\rho_1) \ge 1$. Let $k \ge 0$ be minimal such that $\mathcal{Q}_k$ contains a density $\rho^*$ whose support intersects both $\operatorname{supp}(\rho_1)$ and $\operatorname{supp}(\rho_2)$. Since frozen densities in $\mathcal{G}_{k-1}$ never merge at stage $\ge k$, $\rho^*$ is formed at stage $k$ from $\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$, and by minimality of $k$, the restrictions $\rho_A = \rho^*|_{\operatorname{supp}(\rho_1)}$ and $\rho_B = \rho^*|_{\operatorname{supp}(\rho_2)}$ are nonzero and compatible with $\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$. By Lemma 4.1(1), $R \le d_\infty(\rho_1, \rho_2) \le d_\infty(\rho_A, \rho_B) \le 2^k$. Pick any constituent $\rho_\mu \in \mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$ of $\rho_A$. Since $\rho_\mu \subset \rho_1$, $d(\rho_\mu) \le d(\rho_1)$ and $M d(\rho_\mu)^\alpha \le M d(\rho_1)^\alpha = R/2 \le 2^{k-1}$. By the Claim, since $\rho_\mu \notin \mathcal{G}_{k-1}$, $\rho_\mu$ is non-neutral. Moreover, every constituent of $\rho_1$ in $\mathcal{Q}_{k-1}$ belongs to the $(k-1)$-ensemble $\mathcal{Q}_{k-1} \setminus \mathcal{G}_{k-1}$ (which has pairwise distance $> 2^{k-1} > d(\rho_1)$), so $\rho_\mu$ is the unique constituent of $\rho_1$, i.e. $\rho_1 = \pm \rho_\mu$ is non-neutral, and hence $\rho_2$ is also non-neutral.

For (d), let $\rho \in \mathcal{N}$ be neutral and recall $n(\rho) = \lceil \log_2(M d(\rho)^\alpha) \rceil$. Because $\mathcal{Q}_{n(\rho)} \setminus \mathcal{G}_{n(\rho)}$ is an $n(\rho)$-ensemble (pairwise distance $> 2^{n(\rho)} > d(\rho)$), $\rho$ cannot have two distinct constituents in $\mathcal{Q}_{n(\rho)} \setminus \mathcal{G}_{n(\rho)}$; hence $\pm \rho \in \mathcal{Q}_{n(\rho)}$, and by the Claim $\pm \rho \in \mathcal{G}_{n(\rho)}$. Let $m \in \{0, \dots, n(\rho)\}$ be minimal with $\pm \rho \in \mathcal{G}_m$. Applying Lemma 4.1(2) at scale $m$ expresses $|K(\rho)| \le 3^{25 A_{m-1}(\rho)} \prod_\gamma |K(\rho_\gamma)|$ for constituents $\rho_\gamma \in \mathcal{Q}_{m-1} \setminus \mathcal{G}_{m-1}$. Iterating down to stage $0$ produces constituents $\rho_\delta$ at each stage $j \in \{0, \dots, m-1\}$ belonging to a $(j-1)$-ensemble. Because every $2^{j-1} \times 2^{j-1}$ square in a minimal cover $S_{j-1}(\rho)$ has $d_\infty$-diameter $2^{j-1} - 1 < 2^{j-1}$, it intersects **at most one** density $\rho_\delta$ from a $(j-1)$-ensemble (and for $j = 0$, $A_{-1} = \|\cdot\|_1$ is additive over disjoint supports). Hence $\sum_\delta A_{j-1}(\rho_\delta) \le A_{j-1}(\rho)$ at every stage $j \in \{0, \dots, m\}$. Therefore
$$|K(\rho)| \;\le\; 3^{25 \sum_{j=0}^m A_{j-1}(\rho)} (6 z')^{\|\rho\|_1} \;\le\; 3^{25 (A(\rho) + \|\rho\|_1)} (6 z')^{\|\rho\|_1} = e^{D_2 A(\rho)} (6 e^{D_2} z')^{\|\rho\|_1}.$$

For (e), if $d(\rho_1), d(\rho_2) \in [2^k - 1, 2^{k+1} - 2]$ ($k \ge 1$) with $d := \min(d(\rho_1), d(\rho_2)) \ge 1$, then $\max(d(\rho_1), d(\rho_2)) \le 2 d$. Every $x \in D(\rho_1)$ satisfies $d_\infty(x, c(\rho_1)) < 4d$, and every $y \in D(\rho_2)$ satisfies $d_\infty(y, c(\rho_2)) < 4d$. If $D(\rho_1) \cap D(\rho_2) \ne \emptyset$, then $d_\infty(\rho_1, \rho_2) \le d_\infty(c(\rho_1), c(\rho_2)) < 8d$, contradicting (b) since $M d^\alpha \ge M d > 8 d$. $\square$

---

## 5. Biharmonic Spin-Wave Construction via Decreasing-Radius $C^2$ Affine Flattening

Fix an ensemble $\mathcal{N} \in \mathcal{F}$ from Theorem 4.2, let $\mathcal{N}_0 = \{\rho \in \mathcal{N} : Q(\rho) = 0\}$ be its neutral sub-ensemble, and fix $\rho^* \in \mathcal{N}_0$. Set
$$\mathcal{N}_0(\rho^*) = \bigl\{\rho' \in \mathcal{N}_0 : d(\rho') \le 2 d(\rho^*),\; \rho' \ne \rho^*\bigr\}.$$
We construct a scalar biharmonic spin wave $u_{\rho^*} : \Lambda_L \to \mathbb{R}$ whose discrete curl $\nabla_d^\perp u_{\rho^*}$ extracts positive self-energy from every separated square $s \in S_k^{\mathrm{sep}}(\rho^*)$ ($k \ge k_* = 10$), while $u_{\rho^*}$ is **affine** on every smaller disk $D^{++}(\rho')$ ($\rho' \in \mathcal{N}_0(\rho^*)$) so that both $\Delta_d u_{\rho^*} = 0$ and $\nabla_d^\perp u_{\rho^*} = \text{const}$ on $D^+(\rho')$.

### Lemma 5.1 (Quintic Hermite spline, discrete Laplacian bound, and annulus Hessian).
*Let $p : \mathbb{R} \to [0, 1]$ be the $C^2(\mathbb{R})$ quintic Hermite cutoff defined by $p(t) = 1$ for $t \le 0$, $p(t) = 0$ for $t \ge 1$, and $p(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5$ for $t \in [0, 1]$. Then:*
1. *$p(0) = 1$, $p(1) = 0$, $p'(0) = p'(1) = p''(0) = p''(1) = 0$, $\sup |p'| = \frac{15}{8}$, and $\sup |p''| = \frac{10}{\sqrt{3}} < 6$.*
2. *For any $u \in C^2(\mathbb{R}^2)$ and any $r \in \mathbb{R}^2$,*
$$\bigl|(\Delta_d u)(r)\bigr| \;\le\; 2 \sup_{|y - r|_2 \le 1} \|D^2 u(y)\|_{\mathrm{op}}.$$
3. *(Ball-flattening amplification) Let $B = B_2(c, r) \subset \mathbb{R}^2$ ($r > 0$), $\chi(x) = p\bigl(\frac{|x - c|_2 - r}{r}\bigr) \in C^2(\mathbb{R}^2)$, $u \in C^2(\mathbb{R}^2)$, $p_0 \in 2B = B_2(c, 2r)$, and $T(x) = u(p_0) + \nabla u(p_0) \cdot (x - p_0)$. Then $\tilde u = u + \chi(T - u) \in C^2(\mathbb{R}^2)$ satisfies $\tilde u = T$ on $B$, $\tilde u = u$ outside $2B$, and*
$$\sup_{x \in 2B} \|D^2 \tilde u(x)\|_{\mathrm{op}} \;\le\; 64 \sup_{x \in 2B} \|D^2 u(x)\|_{\mathrm{op}}.$$
4. *(Unperturbed annulus profile) For any $c_s \in \mathbb{R}^2$, $W > 0$, unit vector $v \in \mathbb{S}^1$, and radii $R_1 = \frac{3}{2} W$, $R_2 = \frac{5}{2} W$, define*
$$b_s(x) = \bigl((x - c_s) \cdot (-v^\perp)\bigr)\, p\left(\frac{|x - c_s|_2 - R_1}{W}\right).$$
   *Then $b_s \in C^2(\mathbb{R}^2)$, $b_s(x) = (x - c_s) \cdot (-v^\perp)$ on $B_2(c_s, R_1)$, $b_s(x) = 0$ outside $B_2(c_s, R_2)$, and*
$$H_0 := \sup_{x \in \mathbb{R}^2} \|D^2 b_s(x)\|_{\mathrm{op}} \;\le\; \frac{12}{W}.$$

*Proof.*
(1) Directly, $p'(t) = -30 t^2(1-t)^2$ vanishes at $0, 1$ and attains its maximum magnitude $30/16 = 15/8$ at $t = 1/2$; $p''(t) = -60 t(1-t)(1-2t)$ vanishes at $0, 1$ and its critical points satisfy $1 - 6t + 6t^2 = 0$, i.e. $(2t-1)^2 = 1/3$ and $t(1-t) = 1/6$, where $(p''(t))^2 = 3600 / 108 = 100/3 < 36$ (`verify.py`, Check 3).

(2) For each $j \in \{1, 2, 3\}$, setting $h(t) = u(r + t b_j)$, integration by parts gives
$$u(r + b_j) + u(r - b_j) - 2 u(r) = \int_{-1}^1 (1 - |t|)\, h''(t)\, dt = \int_{-1}^1 (1 - |t|)\, b_j^T D^2 u(r + t b_j) b_j \, dt.$$
Since $|b_j|_2 = 1$ and $\int_{-1}^1 (1 - |t|)\, dt = 1$, $|u(r + b_j) + u(r - b_j) - 2 u(r)| \le \sup_{|y - r|_2 \le 1} \|D^2 u(y)\|_{\mathrm{op}}$. Summing over $j = 1, 2, 3$ and multiplying by $\frac{2}{3}$ gives (2).

(3) Write $g = T - u$ and $H = \sup_{2B} \|D^2 u\|_{\mathrm{op}}$. Since $2B$ is convex and $|x - p_0|_2 \le 4r$ for all $x \in 2B$, Taylor's theorem gives $|g(x)| \le \frac{1}{2}(4r)^2 H = 8 r^2 H$, $|\nabla g(x)|_2 \le 4 r H$, and $\|D^2 g(x)\|_{\mathrm{op}} = \|D^2 u(x)\|_{\mathrm{op}} \le H$. For $\rho = |x - c|_2 \in [r, 2r]$, $|\nabla \chi(x)|_2 = |p'((\rho-r)/r)|/r \le \frac{15}{8 r}$ and $D^2 \chi(x) = \frac{p''}{r^2} \hat e_\rho \hat e_\rho^T + \frac{p'}{r\rho}(I_2 - \hat e_\rho \hat e_\rho^T)$ has orthogonal eigenspaces, so $\|D^2 \chi(x)\|_{\mathrm{op}} \le \frac{1}{r^2} \max(\|p''\|_\infty, \|p'\|_\infty) \le \frac{6}{r^2}$. From $D^2 \tilde u = (1 - \chi) D^2 u + (\nabla \chi)(\nabla g)^T + (\nabla g)(\nabla \chi)^T + g D^2 \chi$ and $0 \le 1 - \chi \le 1$,
$$\|D^2 \tilde u(x)\|_{\mathrm{op}} \;\le\; \left(1 + 2 \cdot \frac{15}{8} \cdot 4 + 8 \cdot 6\right) H = 64 H.$$

(4) In polar coordinates $(\rho, \theta)$ around $c_s$ with $(x - c_s)\cdot(-v^\perp) = \rho\sin\theta$ and $t = (\rho - R_1)/W \in [0, 1]$, we have $D^2 b_s(x) = \frac{1}{W} A(t, \theta)$ in the orthonormal frame $(\hat e_\rho, \hat e_\theta)$, where
$$A(t, \theta) = \begin{pmatrix} a(t)\sin\theta & b(t)\cos\theta \\ b(t)\cos\theta & b(t)\sin\theta \end{pmatrix}, \qquad a(t) = 2 p'(t) + \left(\frac{3}{2} + t\right) p''(t), \quad b(t) = p'(t).$$
With $s = \sin^2\theta \in [0, 1]$, the spectral norm of $A(t, \theta)$ is $f(s) = \frac{1}{2}|a+b|\sqrt{s} + \sqrt{(\frac{1}{4}(a-b)^2 - b^2) s + b^2}$. If $|a - b| \ge 2|b|$, $f(s)$ is non-decreasing on $[0, 1]$, so $f(s) \le f(1) = \max(|a|, |b|)$. If $|a - b| < 2|b|$, then $|a| < 3|b|$ and $f(s) \le \frac{1}{2}|a+b| + |b| \le 3|b| \le \frac{45}{8} < 12$. Hence $\sup_{t, \theta} \|A(t, \theta)\|_{\mathrm{op}} \le \max(\frac{45}{8}, \sup_{t \in [0, 1]} |a(t)|) < 12$, where $\sup_{t \in [0, 1]} |a(t)| < 12$ is certified over $173$ `arb` subintervals in `verify.py` (Check 3). $\square$

### Lemma 5.2 (Geometric separation and non-wrapping bounds).
*Fix $k \ge k_* = 10$ and $s \in S_k^{\mathrm{sep}}(\rho^*)$, with $W = 2^k$, $R_1 = \frac{3}{2} W$, $R_2 = \frac{5}{2} W$. For each $\rho' \in \mathcal{N}_0(\rho^*)$, set $r(\rho') = 2\sqrt{3}\, d(\rho') + 4$ and $B(\rho') = B_2(c(\rho'), r(\rho'))$. Then:*
1. *$L \ge 4 M 2^{\alpha(k+1)}$, and the Euclidean disk $B_2(c_s, 3 W)$ lifts isometrically to $\mathbb{R}^2$ without wrapping around $\Lambda_L$.*
2. *Every $\rho' \in \mathcal{N}_0(\rho^*)$ satisfies $D^{++}(\rho') \subset B(\rho')$, $r(\rho') \le 8 d(\rho')$, and $2 r(\rho') + 2 \le \frac{7}{3} r(\rho')$.*
3. *For every $\rho' \in \mathcal{N}_0(\rho^*)$ whose doubled ball $2 B(\rho')$ intersects $B_2(c_s, R_2)$,*
$$d(\rho')^{3/2} \;<\; \frac{18}{M} W, \qquad 4 r(\rho') \;<\; \frac{1}{100}(R_2 - R_1), \qquad 2 B(\rho') \subset B_2(c_s, 3 W).$$
4. *For any two distinct $\rho_i, \rho_j \in \mathcal{N}_0(\rho^*)$ with $d(\rho_i) \le d(\rho_j)$ whose doubled balls satisfy $2 B(\rho_i) \cap 2 B(\rho_j) \ne \emptyset$,*
$$r(\rho_j) \;>\; \frac{M}{3} d(\rho_i)^{3/2} \;>\; 10\,000\, r(\rho_i).$$
5. *For every $\ell \ge 0$, setting $\rho_\ell = \frac{M}{3} 2^{3\ell/2}$, the disks $B_2(c(\rho'), \rho_\ell)$ are pairwise disjoint over all $\rho' \in \mathcal{N}_0(\rho^*)$ with $2^\ell \le d(\rho') < 2^{\ell+1}$.*

*Proof.*
(1) Since $s \in S_k^{\mathrm{sep}}(\rho^*)$, $|S_k(\rho^*)| \ge 2$, so there exist two sites in $\Lambda_L$ at $d_\infty$-distance $\ge 2 M 2^{\alpha(k+1)}$. Because $\max_{x, y \in \Lambda_L} d_\infty(x, y) = \lfloor L/2 \rfloor$, we have $L \ge 4 M 2^{\alpha(k+1)}$. Every point in $B_2(c_s, 3W)$ has $d_\infty$-distance from $c_s$ at most $\frac{2}{\sqrt{3}} \cdot 3 W < L/4$ (`verify.py`, Check 4), so the quotient map $\mathbb{R}^2 \to \mathbb{R}^2 / L\mathbb{T}$ is an isometry on $B_2(c_s, 3W)$.

(2) By Lemma 3.1(1), every $x \in D^{++}(\rho')$ satisfies $d_2(x, c(\rho')) \le \sqrt{3}(2 d(\rho') + 2) < 2\sqrt{3} d(\rho') + 4 = r(\rho')$. Since $d(\rho') \ge 1$, $r(\rho') \le (2\sqrt{3} + 4) d(\rho') < 8 d(\rho')$ and $r(\rho')/3 \ge (2\sqrt{3}+4)/3 > 2$, so $2 r(\rho') + 2 \le \frac{7}{3} r(\rho')$ (`verify.py`, Check 4).

(3) Pick $y \in s \cap \operatorname{supp}(\rho^*)$. Since $y \in s$, $d_2(y, c_s) \le \sqrt{3} \cdot 2^{k-1} < R_1 < R_2$. Because $2 B(\rho')$ intersects $B_2(c_s, R_2)$, $d_2(c(\rho'), c_s) \le R_2 + 2 r(\rho')$, so $d_2(\rho', \rho^*) \le d_2(c(\rho'), y) < 2 R_2 + 2 r(\rho') = 5 W + 2 r(\rho')$. By Lemma 3.1(1) and (2),
$$d_\infty(\rho', \rho^*) \;\le\; \frac{2}{\sqrt{3}}\bigl(5 W + 2 r(\rho')\bigr) \;<\; 6 W + 19 d(\rho').$$
On the other hand, since $d(\rho') \le 2 d(\rho^*)$, Theorem 4.2(b) gives $d_\infty(\rho', \rho^*) \ge M (d(\rho')/2)^{3/2} = \frac{M}{2\sqrt{2}} d(\rho')^{3/2}$. Subtracting $19 d(\rho') \le 19 d(\rho')^{3/2}$ and using $\frac{M}{2\sqrt{2}} - 19 > \frac{M}{3}$ (`verify.py`, Check 4) yields $d(\rho')^{3/2} < \frac{18}{M} W$. Hence $4 r(\rho') \le 32 d(\rho') < 32 (18/M)^{2/3} W^{-1/3} W < \frac{1}{100} W$ (as $W \ge 1024$; `verify.py`, Check 4), and $2 B(\rho') \subset B_2(c_s, R_2 + 4 r(\rho')) \subset B_2(c_s, 3 W)$.

(4) Pick $x_i \in \operatorname{supp}(\rho_i)$ and $x_j \in \operatorname{supp}(\rho_j)$ realizing $d_2(\rho_i, \rho_j)$. By Theorem 4.2(b) and Lemma 3.1(1),
$$d_2(c(\rho_i), c(\rho_j)) \;\ge\; d_2(\rho_i, \rho_j) - \sqrt{3} d(\rho_i) - \sqrt{3} d(\rho_j) \;\ge\; \frac{\sqrt{3}}{2} M d(\rho_i)^{3/2} - \sqrt{3} d(\rho_i) - \sqrt{3} d(\rho_j).$$
Since $2 B(\rho_i) \cap 2 B(\rho_j) \ne \emptyset$, $d_2(c(\rho_i), c(\rho_j)) \le 2 r(\rho_i) + 2 r(\rho_j)$. Using $\sqrt{3} d(\rho_j) \le \frac{1}{2} r(\rho_j)$ and $2 r(\rho_i) + \sqrt{3} d(\rho_i) = 5\sqrt{3} d(\rho_i) + 8 < 17 d(\rho_i)^{3/2}$, we obtain
$$\frac{5}{2} r(\rho_j) \;\ge\; \left(\frac{\sqrt{3}}{2} M - 17\right) d(\rho_i)^{3/2} \;>\; \frac{5}{6} M d(\rho_i)^{3/2},$$
whence $r(\rho_j) > \frac{M}{3} d(\rho_i)^{3/2} > \frac{M}{24} r(\rho_i) > 10\,000\, r(\rho_i)$ (`verify.py`, Check 4).

(5) For distinct $\rho_1, \rho_2$ with $2^\ell \le d(\rho_1), d(\rho_2) < 2^{\ell+1}$, the same triangle inequality gives
$$d_2(c(\rho_1), c(\rho_2)) \;\ge\; \frac{\sqrt{3}}{2} M 2^{3\ell/2} - 2\sqrt{3} \cdot 2^{\ell+1} \;\ge\; \left(\frac{\sqrt{3}}{2} M - 4\sqrt{3}\right) 2^{3\ell/2} \;>\; \frac{2}{3} M 2^{3\ell/2} = 2 \rho_\ell,$$
certified in `verify.py` (Check 4). $\square$

### Proposition 5.3 (Single separated-square biharmonic spin wave).
*Set $C_{\mathrm{biharm}} = 8\,650$ and $D_3 = \frac{1}{\sqrt{3}\, C_{\mathrm{biharm}}}$. For every $k \ge k_* = 10$ and every $s \in S_k^{\mathrm{sep}}(\rho^*)$, there exists $u_{s, \rho^*} : \Lambda_L \to \mathbb{R}$ such that:*
1. *$\operatorname{supp}(u_{s, \rho^*}) \subset \{x \in \Lambda_L : d_2(x, c_s) < R_2\}$ and $\operatorname{supp}(\Delta_d u_{s, \rho^*}) \subset \{x \in \Lambda_L : R_1 - 1 < d_2(x, c_s) < R_2 + 1\}$.*
2. *$u_{s, \rho^*}$ is affine on $\{x \in \Lambda_L : d_2(x, c_s) \le R_1\}$ with $(\nabla_d^\perp u_{s, \rho^*})(r) = \gamma v$ for every $r \in s$, where $v = Q(s \cap \rho^*)/|Q(s \cap \rho^*)|_2$ and $\gamma = \frac{2 \kappa \beta K}{\sqrt{3} C_{\mathrm{biharm}}}$.*
3. *For every $\rho' \in \mathcal{N}_0(\rho^*)$, $u_{s, \rho^*}$ is affine on $D^{++}(\rho')$.*
4. *The discrete biharmonic energy satisfies*
$$\langle \nabla_d^\perp u_{s, \rho^*}, \rho^* \rangle - \frac{\sqrt{3}}{4 \kappa \beta K} \sum_{r \in \Lambda_L} \bigl((\Delta_d u_{s, \rho^*})(r)\bigr)^2 \;\ge\; D_3\, \kappa \beta K.$$

*Proof.* Work in the isometric Euclidean lift of $B_2(c_s, 3 W)$ to $\mathbb{R}^2$ (Lemma 5.2(1)). Set $B_0^{\mathrm{in}} = \{x \in \mathbb{R}^2 : |x - c_s|_2 \le R_1\}$ and $B_0^{\mathrm{out}} = \{x \in \mathbb{R}^2 : |x - c_s|_2 \ge R_2\}$, and let $u^{(0)} = b_s \in C^2(\mathbb{R}^2)$ from Lemma 5.1(4). Let $\mathcal{I} = \{1, \dots, N\}$ enumerate all $\rho_i \in \mathcal{N}_0(\rho^*)$ whose doubled ball $2 B_i = 2 B(\rho_i)$ intersects the open annulus $A_s = \{R_1 < |x - c_s|_2 < R_2\}$, ordered with non-increasing radii $r_1 \ge r_2 \ge \dots \ge r_N$. Write $\mathcal{F}_i = \{B_0^{\mathrm{in}}, B_0^{\mathrm{out}}, B_1, \dots, B_i\}$ for $0 \le i \le N$.

We construct $u^{(1)}, \dots, u^{(N)} \in C^2(\mathbb{R}^2)$ inductively so that the following invariant holds at every step $i \in \{0, \dots, N\}$:
- **(I1)** $u^{(i)} = b_s$ on $B_0^{\mathrm{in}}$ and $u^{(i)} = 0$ on $B_0^{\mathrm{out}}$;
- **(I2)** for every $S \in \mathcal{F}_i$, $u^{(i)}|_S$ is affine;
- **(I3)** for every $m \in \{1, \dots, i\}$, $u^{(m)} = u^{(m-1)}$ on every $S \in \mathcal{F}_{m-1}$, and if $\mathcal{H}_m := \{S \in \mathcal{F}_{m-1} : S \cap 2 B_m \ne \emptyset\}$ is nonempty, then $u^{(m)}|_{B_m}$ equals the common affine function of $u^{(m-1)}$ on $\bigcup_{S \in \mathcal{H}_m} S$.

At $i = 0$, (I1)–(I3) hold trivially. For the step $i - 1 \to i$ ($1 \le i \le N$), consider $\mathcal{H}_i = \{S \in \mathcal{F}_{i-1} : S \cap 2 B_i \ne \emptyset\}$.

*Claim (Unique affine agreement on $\mathcal{H}_i$).* If $S_1, S_2 \in \mathcal{H}_i$ are distinct, then $u^{(i-1)}$ agrees with the same affine function on $S_1 \cup S_2$.
*(Proof: Since $\operatorname{diam}_2(2 B_i) = 4 r_i < \frac{1}{100}(R_2 - R_1)$ by Lemma 5.2(3), $\{S_1, S_2\} \ne \{B_0^{\mathrm{in}}, B_0^{\mathrm{out}}\}$. Thus at least one of $S_1, S_2$ is a ball $B_j$ ($1 \le j < i$). Without loss of generality, let $S_2 = B_{j_2}$ have the larger index (treating $B_0^{\mathrm{in}}, B_0^{\mathrm{out}}$ as index $0$), so $S_1 \in \mathcal{F}_{j_2 - 1}$. Pick $x \in S_1 \cap 2 B_i$ and $y \in B_{j_2} \cap 2 B_i$; then $|x - y|_2 \le 4 r_i$. Because $2 B_i \cap B_{j_2} \ne \emptyset$ and $j_2 < i$ ($d_i \le d_{j_2}$), Lemma 5.2(4) gives $r_{j_2} > 10\,000\, r_i > 4 r_i$, so $|x - c_{j_2}|_2 \le |x - y|_2 + |y - c_{j_2}|_2 \le 4 r_i + r_{j_2} < 2 r_{j_2}$. Hence $x \in S_1 \cap 2 B_{j_2}$, i.e. $S_1 \in \mathcal{H}_{j_2}$. By (I3) at step $j_2$, $u^{(j_2)}|_{B_{j_2}} = u^{(j_2)}|_{S_1}$ (the same affine function), and by (I3) at steps $j_2 + 1, \dots, i - 1$ neither $B_{j_2}$ nor $S_1$ is modified thereafter. Hence $u^{(i-1)}|_{B_{j_2}} = u^{(i-1)}|_{S_1}$.)*

Now choose $p_i \in 2 B_i$ as follows: if $\mathcal{H}_i = \emptyset$, set $p_i = c_i$; if $\mathcal{H}_i \ne \emptyset$, pick any $p_i \in (\bigcup_{S \in \mathcal{H}_i} S) \cap 2 B_i$. Define $T_i(x) = u^{(i-1)}(p_i) + \nabla u^{(i-1)}(p_i) \cdot (x - p_i)$ and
$$u^{(i)}(x) = u^{(i-1)}(x) + \chi_i(x)\bigl(T_i(x) - u^{(i-1)}(x)\bigr), \qquad \chi_i(x) = p\left(\frac{|x - c_i|_2 - r_i}{r_i}\right).$$
Since $u^{(i-1)} \in C^2(\mathbb{R}^2)$ and each $S \in \mathcal{H}_i$ is the closure of its interior, continuity of $\nabla u^{(i-1)}$ implies that $T_i$ equals the unique affine function of $u^{(i-1)}$ on $\bigcup_{S \in \mathcal{H}_i} S$. Therefore, for every $S \in \mathcal{F}_{i-1}$ and every $x \in S$: either $x \notin 2 B_i$ (so $\chi_i(x) = 0$) or $S \in \mathcal{H}_i$ (so $T_i(x) - u^{(i-1)}(x) = 0$). In both cases $u^{(i)}(x) = u^{(i-1)}(x)$, preserving (I1), (I2) on $\mathcal{F}_{i-1}$, and (I3). On $B_i$, $\chi_i \equiv 1$, so $u^{(i)}|_{B_i} = T_i$ is affine, establishing (I2) at step $i$.

Define $u_{s, \rho^*}(r) = \gamma\, u^{(N)}(r)$ on $B_2(c_s, R_2) \cap \Lambda_L$ and $0$ elsewhere. Properties (1) and (2) follow from (I1), Lemma 2.2(3), and the fact that every $r \in s$ has $d_2(r, c_s) \le \frac{\sqrt{3}}{2} W < R_1 - 2$ (`verify.py`, Check 4), so $\{r\} \cup \{r + b : b \in \mathcal{B}_0\} \subset B_0^{\mathrm{in}}$. Property (3) holds because every $\rho' \in \mathcal{N}_0(\rho^*)$ has $D^{++}(\rho') \subset B(\rho')$ (Lemma 5.2(2)), and either $\rho' \in \mathcal{I}$ (so $u^{(N)}$ is affine on $B(\rho')$ by (I2)) or $2 B(\rho') \cap A_s = \emptyset$ (so $B(\rho') \subset B_0^{\mathrm{in}}$ or $B(\rho') \subset B_0^{\mathrm{out}}$, where $u^{(N)}$ is affine by (I1)).

Now bound the discrete biharmonic energy of $u^{(N)}$. For each $i \in \mathcal{I}$, define its **nesting depth** $\mathrm{depth}(i) \ge 0$ recursively by $\mathrm{depth}(i) = 0$ if $2 B_i \cap 2 B_j = \emptyset$ for all $j < i$, and $\mathrm{depth}(i) = 1 + \max\{\mathrm{depth}(j) : j < i,\; 2 B_i \cap 2 B_j \ne \emptyset\}$ otherwise. We verify by induction on $i$ that
$$\sup_{x \in 2 B_i} \|D^2 u^{(i)}(x)\|_{\mathrm{op}} \;\le\; 64^{\mathrm{depth}(i) + 1} H_0, \qquad H_0 \le \frac{12}{W}. \tag{5.1}$$
Indeed, for any $x \in 2 B_i$, either $x \notin \bigcup_{j < i} 2 B_j$ (so $D^2 u^{(i-1)}(x) = D^2 b_s(x)$ has norm $\le H_0 \le 64^{\mathrm{depth}(i)} H_0$), or letting $j_x = \max\{j < i : x \in 2 B_j\}$, we have $2 B_i \cap 2 B_{j_x} \ne \emptyset$ (hence $\mathrm{depth}(j_x) \le \mathrm{depth}(i) - 1$) and $D^2 u^{(i-1)}(x) = D^2 u^{(j_x)}(x)$ (since $\chi_m = \nabla \chi_m = D^2 \chi_m = 0$ outside $\operatorname{int}(2 B_m)$ for every $j_x < m < i$), so $\|D^2 u^{(i-1)}(x)\|_{\mathrm{op}} \le 64^{\mathrm{depth}(j_x)+1} H_0 \le 64^{\mathrm{depth}(i)} H_0$ by induction; Lemma 5.1(3) then gives (5.1).
For any point $y \in \mathbb{R}^2$, if $y \notin \bigcup_{i \in \mathcal{I}} 2 B_i$, then $\|D^2 u^{(N)}(y)\|_{\mathrm{op}} = \|D^2 b_s(y)\|_{\mathrm{op}} \le H_0 \mathbf{1}_{R_1 \le |y - c_s|_2 \le R_2}$; otherwise, letting $i_y = \max\{i \in \mathcal{I} : y \in 2 B_i\}$, we have $D^2 u^{(N)}(y) = D^2 u^{(i_y)}(y)$ (because $\chi_j = \nabla \chi_j = D^2 \chi_j = 0$ outside the interior of $2 B_j$ for all $j > i_y$), so $\|D^2 u^{(N)}(y)\|_{\mathrm{op}} \le 64^{\mathrm{depth}(i_y)+1} H_0$. Applying Lemma 5.1(2) at every $r \in \Lambda_L$ gives the pointwise bound
$$\bigl|(\Delta_d u^{(N)})(r)\bigr|^2 \;\le\; 4 H_0^2\, \mathbf{1}_{R_1 - 1 \le |r - c_s|_2 \le R_2 + 1} + \sum_{i \in \mathcal{I}} 4 \cdot 64^{2(\mathrm{depth}(i) + 1)} H_0^2\, \mathbf{1}_{r \in B_2(c_i, 2 r_i + 1)}. \tag{5.2}$$

We count lattice sites using Voronoi hexagons: every site $r \in \mathbb{T}$ has a Voronoi hexagon of area $\frac{\sqrt{3}}{2}$ and circumradius $\frac{1}{\sqrt{3}} < 1$. Thus:
- Every site in $\{R_1 - 1 \le |r - c_s|_2 \le R_2 + 1\}$ has its Voronoi hexagon inside $\{R_1 - 2 \le |x - c_s|_2 \le R_2 + 2\}$ of area $\pi((R_2+2)^2 - (R_1-2)^2) = \pi(4 W^2 + 16 W) \le \frac{257}{64}\pi W^2$ (since $W \ge 1024$), giving at most $\frac{257\pi}{32\sqrt{3}} W^2$ sites.
- Every site in $B_2(c_i, 2 r_i + 1)$ has its Voronoi hexagon inside $B_2(c_i, 2 r_i + 2)$, giving at most $\frac{2\pi}{\sqrt{3}} (2 r_i + 2)^2 \le \frac{2\pi}{\sqrt{3}} \cdot \frac{49}{9} r_i^2$ sites (by Lemma 5.2(2)).

Now bound $\sum_{\mathrm{depth}(i) = d} r_i^2$ by packing at dyadic scales $2^\ell \le d(\rho_i) < 2^{\ell+1}$ ($\ell \ge 0$), where $r_i \le 8 d(\rho_i) < 16 \cdot 2^\ell$ and the disks $B_2(c_i, \rho_\ell)$ ($\rho_\ell = \frac{M}{3} 2^{3\ell/2}$) are pairwise disjoint (Lemma 5.2(5)):
- *Depth $0$:* For every $i \in \mathcal{I}$, Lemma 5.2(3) gives $c_i \in B_2(c_s, 3 W)$ and $\rho_\ell \le \frac{M}{3} d(\rho_i)^{3/2} < 6 W$, so $B_2(c_i, \rho_\ell) \subset B_2(c_s, 9 W)$. Area comparison yields at most $(9 W / \rho_\ell)^2 = \frac{729 W^2}{M^2 2^{3\ell}}$ such indices at scale $\ell$. Hence
$$\sum_{\mathrm{depth}(i) = 0} r_i^2 \;\le\; \sum_{\ell=0}^\infty \frac{729 W^2}{M^2 2^{3\ell}} (16 \cdot 2^\ell)^2 = \frac{729 \cdot 256 \cdot 2}{M^2} W^2 = \frac{373\,248}{M^2} W^2.$$
- *Depth $d \ge 1$:* Each $i$ of depth $d$ has a parent $j(i) < i$ of depth $d - 1$ with $2 B_i \cap 2 B_{j(i)} \ne \emptyset$. By Lemma 5.2(4), $r_{j(i)} > \frac{M}{3} d(\rho_i)^{3/2} \ge \rho_\ell$ and $c_i \in B_2(c_{j(i)}, 2 r_{j(i)} + 2 r_i) \subset B_2(c_{j(i)}, 3 r_{j(i)})$, so $B_2(c_i, \rho_\ell) \subset B_2(c_{j(i)}, 4 r_{j(i)})$. Area comparison gives at most $(4 r_{j(i)} / \rho_\ell)^2 = \frac{144 r_{j(i)}^2}{M^2 2^{3\ell}}$ children of $j$ at scale $\ell$, so
$$\sum_{i : j(i) = j} r_i^2 \;\le\; \sum_{\ell=0}^\infty \frac{144 r_j^2}{M^2 2^{3\ell}} (16 \cdot 2^\ell)^2 = \frac{73\,728}{M^2} r_j^2.$$

Summing (5.2) over $r \in \Lambda_L$ and using the geometric ratio $q = \frac{73\,728 \cdot 64^2}{M^2} = \frac{9}{2048} < \frac{1}{200}$ gives
$$\sum_{r \in \Lambda_L} \bigl((\Delta_d u^{(N)})(r)\bigr)^2 \;\le\; 4 \cdot 12^2 \left(\frac{257 \pi}{32 \sqrt{3}} + \frac{2\pi}{\sqrt{3}} \cdot \frac{49}{9} \cdot \frac{373\,248 \cdot 64^2}{M^2 (1 - q)}\right) \;<\; 8\,650 = C_{\mathrm{biharm}},$$
certified in `verify.py` (Check 4).

Finally, by Theorem 4.2(c) and the definition of $S_k^{\mathrm{sep}}(\rho^*)$, $s \cap \rho^*$ is non-neutral, so $|Q(s \cap \rho^*)|_2 \ge 1$ (Lemma 3.1(3)). Every site $y \in \operatorname{supp}(\rho^*) \setminus s$ has $d_\infty(y, s) \ge 2 M 2^{\alpha(k+1)}$, so $d_2(y, c_s) > R_2 + 2$ and $(\nabla_d^\perp u_{s, \rho^*})(y) = 0$. Therefore $\langle \nabla_d^\perp u_{s, \rho^*}, \rho^* \rangle = \gamma v \cdot Q(s \cap \rho^*) = \gamma |Q(s \cap \rho^*)|_2 \ge \gamma$. Substituting $\gamma = \frac{2 \kappa \beta K}{\sqrt{3} C_{\mathrm{biharm}}}$ gives
$$\langle \nabla_d^\perp u_{s, \rho^*}, \rho^* \rangle - \frac{\sqrt{3}}{4 \kappa \beta K} \sum_{r \in \Lambda_L} \bigl((\Delta_d u_{s, \rho^*})(r)\bigr)^2 \;\ge\; \gamma - \frac{\sqrt{3} C_{\mathrm{biharm}}}{4 \kappa \beta K} \gamma^2 = \frac{\kappa \beta K}{\sqrt{3} C_{\mathrm{biharm}}} = D_3\, \kappa \beta K. \quad \square$$

### Proposition 5.4 (Composite biharmonic spin waves and orthogonality).
*For every $\rho^* \in \mathcal{N}_0$, define*
$$u_{\rho^*} = \sum_{k = k_*}^\infty \sum_{s \in S_k^{\mathrm{sep}}(\rho^*)} u_{s, \rho^*}.$$
*Then:*
1. *$\operatorname{supp}(u_{\rho^*}) \subset D(\rho^*)$ and $\operatorname{supp}(\Delta_d u_{\rho^*}), \operatorname{supp}(\nabla_d^\perp u_{\rho^*}) \subset D^+(\rho^*)$.*
2. *For every $\rho' \in \mathcal{N}_0(\rho^*)$, $u_{\rho^*}$ is affine on $D^{++}(\rho')$.*
3. *For every pair of distinct densities $\rho_1, \rho_2 \in \mathcal{N}_0$,*
$$\langle \nabla_d^\perp u_{\rho_1}, \rho_2 \rangle = 0, \qquad \langle \Delta_d u_{\rho_1}, \Delta_d u_{\rho_2} \rangle = 0.$$
4. *For every $\rho^* \in \mathcal{N}_0$,*
$$E(u_{\rho^*}, \rho^*) := \langle \nabla_d^\perp u_{\rho^*}, \rho^* \rangle - \frac{\sqrt{3}}{4 \kappa \beta K} \sum_{r \in \Lambda_L} \bigl((\Delta_d u_{\rho^*})(r)\bigr)^2 \;\ge\; D_3\, \kappa \beta K \sum_{k = k_*}^\infty |S_k^{\mathrm{sep}}(\rho^*)|.$$

*Proof.*
(1) For any $s \in S_k^{\mathrm{sep}}(\rho^*)$ ($k \ge k_*$), $d(\rho^*) \ge 2 M 2^{\alpha(k+1)}$. Every $x \in B_2(c_s, R_2 + 1)$ satisfies $d_\infty(x, c_s) \le \frac{2}{\sqrt{3}}(\frac{5}{2} 2^k + 1)$, and picking any $y \in s \cap \operatorname{supp}(\rho^*)$ gives $d_\infty(x, c(\rho^*)) \le d(\rho^*) + 2^{k-1} + \frac{2}{\sqrt{3}}(\frac{5}{2} 2^k + 1) < 2 d(\rho^*)$ (`verify.py`, Check 4). Thus $\operatorname{supp}(u_{s, \rho^*}) \subset D(\rho^*)$, and by range-$1$ locality $\operatorname{supp}(\Delta_d u_{\rho^*}), \operatorname{supp}(\nabla_d^\perp u_{\rho^*}) \subset D^+(\rho^*)$.

(2) Immediate from Proposition 5.3(3) since a finite sum of affine functions on $D^{++}(\rho')$ is affine.

(3) Without loss of generality assume $d(\rho_2) \le d(\rho_1)$, so $\rho_2 \in \mathcal{N}_0(\rho_1)$. By (2) and Lemma 2.2(3), on $D^+(\rho_2)$ we have $\Delta_d u_{\rho_1} \equiv 0$ and $\nabla_d^\perp u_{\rho_1} \equiv w$ (a constant vector). Since $\operatorname{supp}(\rho_2) \subset D^+(\rho_2)$ and $\operatorname{supp}(\Delta_d u_{\rho_2}) \subset D^+(\rho_2)$, it follows that $\langle \nabla_d^\perp u_{\rho_1}, \rho_2 \rangle = w \cdot Q(\rho_2) = 0$ and $\langle \Delta_d u_{\rho_1}, \Delta_d u_{\rho_2} \rangle = 0$. Finally, for $\langle \nabla_d^\perp u_{\rho_2}, \rho_1 \rangle$, Theorem 4.2(b) gives $d_\infty(\rho_1, \rho_2) \ge M d(\rho_2)^\alpha > 2 d(\rho_2) + 1$, so $D^+(\rho_2) \cap \operatorname{supp}(\rho_1) = \emptyset$, hence $\langle \nabla_d^\perp u_{\rho_2}, \rho_1 \rangle = 0$.

(4) It suffices to show that for any two distinct pairs $(k_1, s_1) \ne (k_2, s_2)$ with $s_i \in S_{k_i}^{\mathrm{sep}}(\rho^*)$ and $k_1 \le k_2$, the sets $\operatorname{supp}(\Delta_d u_{s_1, \rho^*})$ and $\operatorname{supp}(\Delta_d u_{s_2, \rho^*})$ are disjoint; the quadratic form $\sum_r (\Delta_d u_{\rho^*}(r))^2$ then splits additively and Proposition 5.3(4) yields (4). There are three exhaustive cases (using that $s_2$ cannot intersect a nonempty proper subset of $s_1 \cap \operatorname{supp}(\rho^*)$ without violating $s_2 \in S_{k_2}^{\mathrm{sep}}(\rho^*)$):
- *Case 1:* $s_2 \cap (s_1 \cap \operatorname{supp}(\rho^*)) = \emptyset$. Since $s_2 \in S_{k_2}^{\mathrm{sep}}(\rho^*)$, every site in $s_1 \cap \operatorname{supp}(\rho^*)$ lies at $d_\infty$-distance $\ge 2 M 2^{\alpha(k_2 + 1)}$ from $s_2$, whence $d_2(c_{s_2}, c_{s_1}) \ge \frac{\sqrt{3}}{2}(2 M 2^{\alpha(k_2 + 1)} - 2^{k_1}) > R_2(k_2) + R_2(k_1) + 2$ (`verify.py`, Check 4). Thus the outer disks are disjoint.
- *Case 2:* $k_1 < k_2$, $s_2$ covers $s_1 \cap \operatorname{supp}(\rho^*)$, and $s_2 \cap (\operatorname{supp}(\rho^*) \setminus s_1) = \emptyset$. For every $\ell \in \{k_1, \dots, k_2 - 1\}$ and every other square $s' \in S_\ell(\rho^*) \setminus \{2^{\ell - k_1} s_1\}$ (which by minimality contains some $y \in \operatorname{supp}(\rho^*) \setminus s_1$), picking $z \in s_1 \cap \operatorname{supp}(\rho^*) \subset s_2$ gives $d_\infty(2^{\ell - k_1} s_1, s') \ge d_\infty(z, y) - 2 \cdot 2^\ell \ge d_\infty(s_2, y) - 2 \cdot 2^\ell \ge 2 M 2^{\alpha(k_2+1)} - 2 \cdot 2^\ell \ge 2 M 2^{\alpha(\ell + 1)}$ (`verify.py`, Check 4). By induction on $\ell$ and Lemma 3.2, $2^{\ell - k_1} s_1 \in S_\ell^{\mathrm{sep}}(\rho^*)$ for all $\ell < k_2$, and $s_2 = 2^{k_2 - k_1} s_1$ has the exact same center $c_{s_2} = c_{s_1}$. Since $k_2 \ge k_1 + 1$, $R_2(k_1) + 1 = \frac{5}{2} 2^{k_1} + 1 < 3 \cdot 2^{k_1} - 1 \le R_1(k_2) - 1$, so $\operatorname{supp}(\Delta_d u_{s_1, \rho^*})$ lies strictly inside $\{|x - c_{s_2}|_2 < R_1(k_2) - 1\}$ where $\Delta_d u_{s_2, \rho^*} \equiv 0$.
- *Case 3:* $k_1 < k_2$, $s_2$ contains some $x \in s_1 \cap \operatorname{supp}(\rho^*)$ and also some $y \in \operatorname{supp}(\rho^*) \setminus s_1$. Since $x, y \in s_2$, $2^{k_2} > d_\infty(x, y) \ge 2 M 2^{\alpha(k_1 + 1)}$. For every $z \in \operatorname{supp}(\Delta_d u_{s_1, \rho^*}) \subset B_2(c_{s_1}, R_2(k_1) + 1)$, we have $|z - x|_2 \le R_2(k_1) + 1 + \frac{\sqrt{3}}{2} 2^{k_1} < 4 \cdot 2^{k_1}$ and $|x - c_{s_2}|_2 \le \frac{\sqrt{3}}{2} 2^{k_2}$, so
$$|z - c_{s_2}|_2 \;<\; \left(\frac{\sqrt{3}}{2} + \frac{4}{2 M 2^\alpha}\right) 2^{k_2} \;<\; \frac{3}{2} 2^{k_2} - 2 \;<\; R_1(k_2) - 1$$
(`verify.py`, Check 4). Again $\operatorname{supp}(\Delta_d u_{s_1, \rho^*})$ lies strictly inside $\{|x - c_{s_2}|_2 < R_1(k_2) - 1\}$ where $\Delta_d u_{s_2, \rho^*} \equiv 0$. $\square$

---

## 6. Zero-Mode Elimination, Biharmonic Complex Translation, and Reweighted Measure

### Lemma 6.1 (Zero-mode elimination of the non-neutral density).
*Let $\mathcal{N} \in \mathcal{F}$ and $\mathcal{N}_0 = \{\rho \in \mathcal{N} : Q(\rho) = 0\}$. For every $\Phi : \Lambda_L \to \mathbb{R}^2$,*
$$\frac{1}{|\mathbb{R}^2/\mathbb{T}^*|} \int_{\mathbb{R}^2/\mathbb{T}^*} \prod_{\rho \in \mathcal{N}} \bigl(1 + K(\rho) \cos\langle \Phi + \theta, \rho \rangle\bigr)\, d\theta = \prod_{\rho \in \mathcal{N}_0} \bigl(1 + K(\rho) \cos\langle \Phi, \rho \rangle\bigr).$$

*Proof.* For every neutral $\rho \in \mathcal{N}_0$, $\langle \theta, \rho \rangle = \theta \cdot Q(\rho) = 0$, so the neutral factors are independent of $\theta$. By Theorem 4.2(a), $\mathcal{N} \setminus \mathcal{N}_0$ contains at most one density $\rho_c$, which has $Q(\rho_c) \in \mathbb{T} \setminus \{0\}$. Since $\theta \mapsto e^{i \theta \cdot Q(\rho_c)}$ is a nontrivial character on the compact torus $\mathbb{R}^2/\mathbb{T}^*$, its integral vanishes, whence $\int_{\mathbb{R}^2/\mathbb{T}^*} \cos(\langle \Phi, \rho_c \rangle + \theta \cdot Q(\rho_c))\, d\theta = 0$. $\square$

### Lemma 6.2 (Biharmonic complex translation identity).
*Let $\psi \in \mathcal{H}_0$ be the centered Gaussian scalar field of Lemma 2.4, with $A = \frac{\sqrt{3}}{2 \kappa \beta K}$. For every vector field $\tau : \Lambda_L \to \mathbb{R}^2$ and every scalar function $u : \Lambda_L \to \mathbb{R}$,*
$$\mathbb{E}_\psi\Bigl[e^{i \langle \nabla_d^\perp \psi, \tau \rangle}\Bigr] = e^{-E(u, \tau)}\, \mathbb{E}_\psi\Bigl[e^{i \langle \psi,\, (\nabla_d^\perp)^T \tau - A \Delta_d^2 u \rangle}\Bigr],$$
*where $E(u, \tau) = \langle \nabla_d^\perp u, \tau \rangle - \frac{A}{2} \sum_{r \in \Lambda_L} ((\Delta_d u)(r))^2$.*

*Proof.* Set $\tilde u = u - L^{-2} \sum_{r \in \Lambda_L} u(r) \in \mathcal{H}_0$ and $f = (\nabla_d^\perp)^T \tau$. Because constants lie in $\ker(\nabla_d^\perp) \cap \ker(\Delta_d)$, we have $\nabla_d^\perp \tilde u = \nabla_d^\perp u$ and $\Delta_d \tilde u = \Delta_d u$, and $\langle \nabla_d^\perp \psi, \tau \rangle = \langle \psi, f \rangle$. Since $\Delta_d$ is symmetric and strictly negative definite on $\mathcal{H}_0$, the integrand $\exp(-\frac{A}{2} \langle \psi, \Delta_d^2 \psi \rangle + i \langle \psi, f \rangle)$ is entire in $\psi \in \mathcal{H}_0 \otimes \mathbb{C}$ and decays as $\exp(-c |\operatorname{Re}\psi|^2)$ uniformly on bounded strips $|\operatorname{Im}\psi| \le \|\tilde u\|_2$. Shifting the integration contour $\psi \mapsto \psi + i \tilde u$ in $\mathcal{H}_0 \otimes \mathbb{C}$ by Cauchy's theorem gives
$$-\frac{A}{2}\langle \psi + i \tilde u, \Delta_d^2(\psi + i \tilde u) \rangle + i \langle \psi + i \tilde u, f \rangle = -\frac{A}{2}\langle \psi, \Delta_d^2 \psi \rangle + i \langle \psi, f - A \Delta_d^2 \tilde u \rangle - \langle \tilde u, f \rangle + \frac{A}{2}\langle \tilde u, \Delta_d^2 \tilde u \rangle.$$
Since $\langle \tilde u, f \rangle = \langle \nabla_d^\perp u, \tau \rangle$ and $\langle \tilde u, \Delta_d^2 \tilde u \rangle = \sum_r ((\Delta_d u)(r))^2$, the identity follows. $\square$

### Theorem 6.3 (Vector Fröhlich–Spencer neutral-ensemble representation).
*Assume $\kappa \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$. Then for every $L \ge 2$ and every real vector field $\sigma : \Lambda_L \to \mathbb{R}^2$,*
$$Z_L(\sigma) = \sum_{\mathcal{N} \in \mathcal{F}} c_{\mathcal{N}} Z_{\mathcal{N}}(\sigma), \qquad Z_{\mathcal{N}}(\sigma) := \mathbb{E}_{\psi, \phi_{\mathrm{rem}}}\left[\prod_{\rho \in \mathcal{N}_0} \Bigl(1 + z(\beta, \rho, \mathcal{N}) \cos\bigl(X_\rho(\psi, \phi_{\mathrm{rem}}) + \langle \sigma, \rho \rangle\bigr)\Bigr)\right], \tag{6.1}$$
*where $X_\rho(\psi, \phi_{\mathrm{rem}}) = \langle \psi, (\nabla_d^\perp)^T \rho - A \Delta_d^2 u_\rho \rangle + \langle \phi_{\mathrm{rem}}, \rho \rangle$ is strictly linear (hence odd) in $(\psi, \phi_{\mathrm{rem}})$, and every $\rho \in \mathcal{N}_0$ satisfies*
$$|z(\beta, \rho, \mathcal{N})| \;\le\; \bigl(d(\rho) + 1\bigr)^{-2} \exp\bigl(-(\beta E_c' - C_0) \|\rho\|_1\bigr) \;<\; \frac{1}{8}. \tag{6.2}$$

*Proof.* Substitute Theorem 4.2 into Lemma 2.4 (with $\Psi = \nabla_d^\perp \psi + \phi_{\mathrm{rem}} + \theta + \sigma$) and apply Lemma 6.1 to eliminate $\theta$ and any non-neutral density. For each fixed $\mathcal{N} \in \mathcal{F}$ and each fixed realization of $\phi_{\mathrm{rem}}$, expand the product of cosines over $\mathcal{N}_0$:
$$\begin{aligned}
&\mathbb{E}_\psi\left[\prod_{\rho \in \mathcal{N}_0} \bigl(1 + K(\rho)\cos(\langle \nabla_d^\perp \psi, \rho \rangle + \langle \phi_{\mathrm{rem}} + \sigma, \rho \rangle)\bigr)\right] \\
&\quad = \sum_{n : \mathcal{N}_0 \to \{-1, 0, 1\}} \left(\prod_{\rho \in \mathcal{N}_0} \left(\frac{K(\rho)}{2}\right)^{|n(\rho)|} e^{i n(\rho) \langle \phi_{\mathrm{rem}} + \sigma, \rho \rangle}\right) \mathbb{E}_\psi\left[e^{i \langle \nabla_d^\perp \psi, \tau_n \rangle}\right],
\end{aligned}$$
where $\tau_n = \sum_{\rho \in \mathcal{N}_0} n(\rho) \rho$. Apply Lemma 6.2 to each term with $u_n = \sum_{\rho \in \mathcal{N}_0} n(\rho) u_\rho$, where $u_\rho$ is given by Proposition 5.4. By the orthogonality identities Proposition 5.4(3), all cross terms vanish:
$$E(u_n, \tau_n) = \sum_{\rho, \rho' \in \mathcal{N}_0} n(\rho) n(\rho') \left(\langle \nabla_d^\perp u_\rho, \rho' \rangle - \frac{A}{2}\langle \Delta_d u_\rho, \Delta_d u_{\rho'} \rangle\right) = \sum_{\rho \in \mathcal{N}_0} |n(\rho)|\, E(u_\rho, \rho).$$
Moreover, $(\nabla_d^\perp)^T \tau_n - A \Delta_d^2 u_n = \sum_{\rho \in \mathcal{N}_0} n(\rho)\bigl((\nabla_d^\perp)^T \rho - A \Delta_d^2 u_\rho\bigr)$. Resumming over $n : \mathcal{N}_0 \to \{-1, 0, 1\}$ and taking $\mathbb{E}_{\phi_{\mathrm{rem}}}[\cdot]$ yields (6.1) with $z(\beta, \rho, \mathcal{N}) = K(\rho) e^{-E(u_\rho, \rho)}$.

To prove (6.2), combine Theorem 4.2(d), Proposition 5.4(4), and Proposition 3.3 with $\lambda_d = 2\ln 2$: writing $D_2 A(\rho) = (D_2 + \lambda_d) A(\rho) - \lambda_d A(\rho)$,
$$\begin{aligned}
\ln |z(\beta, \rho, \mathcal{N})| &\le -\lambda_d \log_2(d(\rho) + 1) + \Bigl((D_2 + \lambda_d) D_{1,0} + D_2 + \ln 6 - \beta E_c'\Bigr)\|\rho\|_1 \\
&\quad + \Bigl((D_2 + \lambda_d) D_{1,1} - D_3 \kappa \beta K\Bigr) \sum_{k = k_*}^\infty |S_k^{\mathrm{sep}}(\rho)|.
\end{aligned}$$
In `verify.py` (Check 4), we certify $(D_2 + 2\ln 2) D_{1,1} / D_3 < 16\,000\,000 = B_*$ and $(D_2 + 2\ln 2) D_{1,0} + D_2 + \ln 6 < 15\,500 = C_0$. Thus when $\kappa \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$, the separated-square coefficient is $\le 0$, giving $|z(\beta, \rho, \mathcal{N})| \le (d(\rho)+1)^{-2} e^{-(\beta E_c' - C_0)\|\rho\|_1}$. Since every neutral $\rho$ has $d(\rho) \ge 1$ and $\|\rho\|_1 \ge 2$, $|z(\beta, \rho, \mathcal{N})| \le \frac{1}{4} e^{-2} < \frac{1}{8}$ (`verify.py`, Check 4). $\square$

---

## 7. Proofs of Theorems 1 and 2

### Lemma 7.1 (Pointwise cosine-shift bound).
*For all $x, y \in \mathbb{R}$ and all $z \in \mathbb{R}$ with $|z| \le \frac{1}{8}$,*
$$1 + z \cos(x + y) \;\ge\; (1 + z \cos x) \exp\left(-\frac{z \sin x \sin y}{1 + z \cos x} - |z| y^2\right).$$

*Proof.* Write $1 + z \cos(x + y) = (1 + z \cos x)(1 + t)$ with $t = \frac{z(\cos(x+y) - \cos x)}{1 + z \cos x} = \frac{z(\cos x(\cos y - 1) - \sin x \sin y)}{1 + z \cos x}$. Since $|\cos(x+y) - \cos x| \le 2$ and $|z| \le 1/8$, $|t| \le \frac{2|z|}{1-|z|} \le \frac{2}{7} < \frac{1}{2}$. On $[-\frac{1}{2}, \frac{1}{2}]$, $g(t) = \ln(1+t) - t + t^2$ satisfies $g(0) = 0$ and $g'(t) = \frac{t(1+2t)}{1+t}$ has the same sign as $t$, so $\ln(1+t) \ge t - t^2$. Using $0 \le 1 - \cos y \le \frac{1}{2} y^2$ and $|\cos(x+y) - \cos x| \le |y|$ (by the mean value theorem),
$$\ln(1 + t) \;\ge\; -\frac{z \sin x \sin y}{1 + z \cos x} - \left(\frac{|z|}{2(1 - |z|)} + \frac{z^2}{(1 - |z|)^2}\right) y^2 \;\ge\; -\frac{z \sin x \sin y}{1 + z \cos x} - \frac{36}{49} |z| y^2,$$
and $\frac{36}{49} < 1$ (`verify.py`, Check 4). $\square$

### Lemma 7.2 (Gradient bound for neutral densities and $G_L$).
1. *For every neutral density $\rho$ and every vector field $\sigma : \Lambda_L \to \mathbb{R}^2$,*
$$|\langle \sigma, \rho \rangle|^2 \;\le\; 2 d(\rho)\, \|\rho\|_1^2 \sum_{\substack{\{j, \ell\} \subset D(\rho) \\ j \sim \ell}} |\sigma(j) - \sigma(\ell)|_2^2,$$
   *where $j \sim \ell$ denotes unordered nearest-neighbor edges of the triangular lattice $\Lambda_L$ ($j - \ell \in \mathcal{B}_0$).*
2. *For every zero-sum vector field $f : \Lambda_L \to \mathbb{R}^2$, setting $\sigma = G_L f$,*
$$\sum_{\{j, \ell\},\, j \sim \ell} |\sigma(j) - \sigma(\ell)|_2^2 \;\le\; \sqrt{3}\, \beta K\, \langle f, G_L f \rangle.$$

*Proof.*
(1) Since $Q(\rho) = 0$, $\langle \sigma, \rho \rangle = \sum_{r \in \operatorname{supp}(\rho)} \rho(r) \cdot (\sigma(r) - \sigma(c(\rho)))$. For each $r \in \operatorname{supp}(\rho)$, write $r - c(\rho) = \Delta m \, e_1 + \Delta n \, e_2$ with $|\Delta m|, |\Delta n| \le d(\rho)$. The coordinate lattice path $P_r$ taking $|\Delta m|$ unit steps along $\pm e_1$ followed by $|\Delta n|$ unit steps along $\pm e_2$ has at most $2 d(\rho)$ edges and every vertex $x \in P_r$ satisfies $d_\infty(x, c(\rho)) \le d(\rho) < 2 d(\rho)$, so $P_r \subset D(\rho)$. By Cauchy–Schwarz along $P_r$ and then over $r \in \operatorname{supp}(\rho)$ (using $|\rho(r)|_2 = 1$),
$$|\langle \sigma, \rho \rangle|^2 \;\le\; \|\rho\|_1 \sum_{r \in \operatorname{supp}(\rho)} |\sigma(r) - \sigma(c(\rho))|_2^2 \;\le\; 2 d(\rho)\, \|\rho\|_1^2 \sum_{\{j, \ell\} \subset D(\rho),\, j \sim \ell} |\sigma(j) - \sigma(\ell)|_2^2.$$

(2) Each unordered nearest-neighbor edge $\{j, \ell\}$ of $\Lambda_L$ appears at least twice in $\sum_{r \in \Lambda_L} \sum_{b \in \mathcal{B}_0}$ (exactly twice for $L \ge 3$ and four times for $L = 2$). Using Lemma 2.2(1) and symmetrizing $r \mapsto r + b$,
$$\sum_{\{j, \ell\},\, j \sim \ell} |\sigma(j) - \sigma(\ell)|_2^2 \;\le\; \frac{1}{2} \sum_{r \in \Lambda_L} \sum_{b \in \mathcal{B}_0} |\sigma(r + b) - \sigma(r)|_2^2 = \frac{3}{2} \langle \sigma, (-\Delta_d) \sigma \rangle = \frac{3}{2 L^2} \sum_{k \in \Lambda_L^* \setminus \{0\}} \lambda_d(k) |\hat\sigma(k)|^2.$$
Substitute $\hat\sigma(k) = \frac{\beta K L^2}{|\Lambda_L|} M(k) \hat f(k)$. By Lemma 2.3(1), $0 \preceq M(k) \preceq \lambda_d(k)^{-1} I_2$, which implies $\lambda_d(k) M(k)^2 \preceq M(k)$ for every $k \in \Lambda_L^* \setminus \{0\}$. Using $\frac{3}{2} \frac{L^2}{|\Lambda_L|} = \sqrt{3}$,
$$\sum_{\{j, \ell\},\, j \sim \ell} |\sigma(j) - \sigma(\ell)|_2^2 \;\le\; \frac{3}{2} \frac{\beta K L^2}{|\Lambda_L|} \cdot \frac{\beta K}{|\Lambda_L|} \sum_{k \in \Lambda_L^* \setminus \{0\}} \hat f(k)^* M(k) \hat f(k) = \sqrt{3}\, \beta K\, \langle f, G_L f \rangle. \quad \square$$

### Proof of Theorem 2.
Assume $\kappa \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$. Note that $E_c \ge E_c'$, so $z = e^{-\beta E_c} < e^{-C_0} < 1/3$ (`verify.py`, Check 4), ensuring that $\langle \cdot \rangle_{\mathrm{dual}, L}$ is a positive probability measure. Let $f : \Lambda_L \to \mathbb{R}^2$ satisfy $\sum_{r \in \Lambda_L} f(r) = 0$ and set $\sigma = G_L f$.

*Upper bound:* By Lemma 2.4, $\langle e^{\langle \phi, f \rangle} \rangle_{\mathrm{dual}, L} = e^{\frac{1}{2}\langle f, G_L f \rangle} \langle \cos(\langle b, \sigma \rangle) \rangle_L \le e^{\frac{1}{2}\langle f, G_L f \rangle}$.

*Lower bound:* By Theorem 6.3, $Z_L(\sigma) = \sum_{\mathcal{N} \in \mathcal{F}} c_{\mathcal{N}} Z_{\mathcal{N}}(\sigma)$ with $c_{\mathcal{N}} > 0$ and $|z(\beta, \rho, \mathcal{N})| < 1/8$. Fix $\mathcal{N} \in \mathcal{F}$. Since $1 + z(\beta, \rho, \mathcal{N}) \cos X_\rho > 7/8 > 0$, the measure
$$d\mathbb{P}_{\mathcal{N}}(\psi, \phi_{\mathrm{rem}}) = Z_{\mathcal{N}}(0)^{-1} \prod_{\rho \in \mathcal{N}_0} \bigl(1 + z(\beta, \rho, \mathcal{N}) \cos X_\rho(\psi, \phi_{\mathrm{rem}})\bigr)\, d\mathbb{P}_{\psi, \phi_{\mathrm{rem}}}$$
is a probability measure invariant under the joint reflection $(\psi, \phi_{\mathrm{rem}}) \mapsto (-\psi, -\phi_{\mathrm{rem}})$. Applying Lemma 7.1 to each factor in $Z_{\mathcal{N}}(\sigma)$ yields
$$\frac{Z_{\mathcal{N}}(\sigma)}{Z_{\mathcal{N}}(0)} \;\ge\; \exp\left(-\sum_{\rho \in \mathcal{N}_0} |z(\beta, \rho, \mathcal{N})|\, \langle \sigma, \rho \rangle^2\right) \int e^{S(\mathcal{N}, \psi, \phi_{\mathrm{rem}})}\, d\mathbb{P}_{\mathcal{N}}(\psi, \phi_{\mathrm{rem}}),$$
where $S(\mathcal{N}, \psi, \phi_{\mathrm{rem}}) = -\sum_{\rho \in \mathcal{N}_0} \frac{z(\beta, \rho, \mathcal{N}) \sin X_\rho \sin \langle \sigma, \rho \rangle}{1 + z(\beta, \rho, \mathcal{N}) \cos X_\rho}$ is odd under $(\psi, \phi_{\mathrm{rem}}) \mapsto (-\psi, -\phi_{\mathrm{rem}})$. By Jensen's inequality and parity, $\int e^S \, d\mathbb{P}_{\mathcal{N}} \ge \exp(\int S \, d\mathbb{P}_{\mathcal{N}}) = 1$.

Now partition $\mathcal{N}_0$ into dyadic diameter shells $\mathcal{N}_{0, k} = \{\rho \in \mathcal{N}_0 : 2^k - 1 \le d(\rho) \le 2^{k+1} - 2\}$ ($k \ge 1$). By Theorem 4.2(e), the sets $D(\rho)$ for $\rho \in \mathcal{N}_{0, k}$ are pairwise disjoint. Applying Lemma 7.2(1) and Theorem 6.3 (with $s = \beta E_c' - C_0 \ge 1$), for every $\rho \in \mathcal{N}_{0, k}$ with $n = \|\rho\|_1 \ge 2$ we have $d(\rho)(d(\rho)+1)^{-2} \le (d(\rho)+1)^{-1} \le 2^{-k}$ and $n^2 e^{-s n} \le 4 e^{-2s}$ (since $\frac{(n+1)^2 e^{-s(n+1)}}{n^2 e^{-sn}} \le \frac{9}{4 e} < 1$ for $n \ge 2$, certified in `verify.py`, Check 4). Therefore
$$\begin{aligned}
\sum_{\rho \in \mathcal{N}_0} |z(\beta, \rho, \mathcal{N})|\, \langle \sigma, \rho \rangle^2 &\le \sum_{k=1}^\infty \left(2 \cdot 2^{-k} \cdot 4 e^{-2s}\right) \sum_{\rho \in \mathcal{N}_{0, k}} \sum_{\{j, \ell\} \subset D(\rho)} |\sigma(j) - \sigma(\ell)|_2^2 \\
&\le 8 e^{-2s} \left(\sum_{k=1}^\infty 2^{-k}\right) \sum_{\{j, \ell\},\, j \sim \ell} |\sigma(j) - \sigma(\ell)|_2^2 \\
&\le 8 \sqrt{3}\, \beta K\, e^{-2(\beta E_c' - C_0)} \langle f, G_L f \rangle = \frac{\eta(\beta)}{2} \langle f, G_L f \rangle,
\end{aligned}$$
using Lemma 7.2(2) in the last line. Since the lower bound $Z_{\mathcal{N}}(\sigma)/Z_{\mathcal{N}}(0) \ge \exp(-\frac{\eta(\beta)}{2} \langle f, G_L f \rangle)$ is uniform in $\mathcal{N} \in \mathcal{F}$, summing over $\mathcal{N}$ with positive weights $c_{\mathcal{N}}$ gives
$$\frac{Z_L(G_L f)}{Z_L(0)} \;\ge\; \exp\left(-\frac{\eta(\beta)}{2} \langle f, G_L f \rangle\right),$$
and substituting into Lemma 2.4 yields the exponential inequalities of Theorem 2. Finally, replacing $f$ by $\lambda f$, subtracting $1$, dividing by $\lambda^2 / 2$, and letting $\lambda \downarrow 0$ (using $\langle \phi \rangle_{\mathrm{dual}, L} = 0$ by parity) yields the variance inequalities $(1 - \eta(\beta)) \langle f, G_L f \rangle \le \langle \langle \phi, f \rangle^2 \rangle_{\mathrm{dual}, L} \le \langle f, G_L f \rangle$. $\square$

### Proof of Theorem 1.
Let $\kappa \beta K \ge B_*$ and $\beta E_c' \ge C_0 + 1$, let $L \ge 2$, and let $k \in \Lambda_L^* \setminus \{0\}$ satisfy $|R_k| = 1$. First note that $2k \notin \mathbb{T}^*$: if $2k \in \mathbb{T}^*$, then for the unique minimal representative $q \in R_k$, $-q \ne q$ would also represent $k \pmod{\mathbb{T}^*}$ with $|-q| = |q|$, contradicting $|R_k| = 1$.

Consider the real zero-sum test field $f_\lambda(r) = \lambda \cos(k \cdot r)\, t_k$ ($\lambda > 0$). Because $2k \notin \mathbb{T}^*$, $\sum_{r \in \Lambda_L} \cos^2(k \cdot r) = L^2 / 2$, so $\hat f_\lambda(k) = \hat f_\lambda(-k) = \frac{\lambda L^2}{2} t_k$ and $\hat f_\lambda(q) = 0$ for $q \notin \{k, -k\}$. Since $|R_k| = 1$, $M(k) t_k = |k|^{-2} t_k$, whence
$$(G_L f_\lambda)(r) = \frac{\beta K L^2}{|\Lambda_L| |k|^2} f_\lambda(r), \qquad \langle f_\lambda, G_L f_\lambda \rangle = \frac{\lambda^2 \beta K L^4}{2 |\Lambda_L| |k|^2}.$$
On the other hand, $\langle b, G_L f_\lambda \rangle = \frac{\lambda \beta K L^2}{|\Lambda_L| |k|^2} \operatorname{Re}(t_k \cdot \hat b(k))$. By translation invariance of the Gibbs measure on $\Lambda_L$ (translating $b$ multiplies $\hat b(k)$ by $e^{-i k \cdot r_0}$, so $\langle (t_k \cdot \hat b(k))^2 \rangle_L = 0$ because $2k \notin \mathbb{T}^*$), we have $\langle (\operatorname{Re}(t_k \cdot \hat b(k)))^2 \rangle_L = \frac{1}{2} \langle |t_k \cdot \hat b(k)|^2 \rangle_L$, and therefore
$$\bigl\langle \langle b, G_L f_\lambda \rangle^2 \bigr\rangle_L = \frac{\lambda^2 (\beta K)^2 L^4}{2 |\Lambda_L|^2 |k|^4} \bigl\langle |t_k \cdot \hat b(k)|^2 \bigr\rangle_L = \langle f_\lambda, G_L f_\lambda \rangle \, \chi_L(k).$$
By Lemma 2.4 and the lower bound proved in Theorem 2,
$$1 - \frac{1}{2} \langle f_\lambda, G_L f_\lambda \rangle \, \chi_L(k) + O(\lambda^4) = \bigl\langle \cos(\langle b, G_L f_\lambda \rangle) \bigr\rangle_L = \frac{Z_L(G_L f_\lambda)}{Z_L(0)} \;\ge\; \exp\left(-\frac{\eta(\beta)}{2} \langle f_\lambda, G_L f_\lambda \rangle\right) = 1 - \frac{\eta(\beta)}{2} \langle f_\lambda, G_L f_\lambda \rangle + O(\lambda^4).$$
Comparing the $O(\lambda^2)$ coefficients as $\lambda \downarrow 0$ gives $0 \le \chi_L(k) \le \eta(\beta)$ for every $L \ge 2$ and every mode $k$ with $|R_k| = 1$.

Now take the limit $L \to \infty$ first, then $k_0 \to 0$: for every $0 < |k_0| < 1$ and every $0 < \eta' < \frac{2\pi}{\sqrt{3}} - 1$, every mode $k \in \Lambda_L^*$ with $|k - k_0| < \eta'$ lies strictly inside $\mathrm{BZ}$ and therefore has $|R_k| = 1$, so $\chi_L(k) \le \eta(\beta)$. Taking $\sup_{|k - k_0| < \eta'}$, $\limsup_{L \to \infty}$, $\lim_{\eta' \downarrow 0}$, and finally $\limsup_{k_0 \to 0}$ yields $\limsup_{k_0 \to 0} \chi^+(k_0) \le \eta(\beta)$, hence
$$K\bigl(1 - \eta(\beta)\bigr) \;\le\; K_R^-(\beta) \;\le\; K_R^+(\beta) \;\le\; K.$$

Finally, let $\varepsilon \in (0, 1)$ and $\beta > \beta_0(K, E_c, \varepsilon)$. Write $t = \beta E_c'$. Since $t e^{-t} \le e^{-1}$ for all $t > 0$,
$$\eta(\beta) = 16 \sqrt{3} \frac{K}{E_c'} \, t e^{-t} \, e^{2 C_0 - t} \;\le\; \frac{16 \sqrt{3}}{e} \frac{K}{E_c'} e^{2 C_0 - t} \;<\; \varepsilon,$$
because $t > 2 C_0 + \ln\bigl(\frac{16\sqrt{3}}{e \varepsilon} \frac{K}{E_c'}\bigr)$. Thus $K_R^-(\beta) \ge K(1 - \varepsilon)$ for all $\beta > \beta_0(K, E_c, \varepsilon)$. Setting $\varepsilon = 1/2$ gives $K_R^-(\beta) \ge K/2 > 0$ for all $\beta > \beta_0(K, E_c, 1/2)$, so $\beta_m(E_c) \le \beta_0(K, E_c, 1/2) < \infty$. Sending $\varepsilon \downarrow 0$ yields $\lim_{\beta \to \infty} K_R^-(\beta) = \lim_{\beta \to \infty} K_R^+(\beta) = K$. $\square$

---

## 8. Computational Certification

The standalone script `verify.py` (using only Python `fractions`, `sys`, and `python-flint` ball arithmetic `flint.arb`, with zero floating-point operations and zero `assert` statements) deterministically verifies every computed statement used in this proof:
1. **Check 1:** Exact rational verification of the four $D_6$ trigonometric tensor identities of Lemma 2.2(2) and the discrete-curl affine identity of Lemma 2.2(3).
2. **Check 2:** Exact rational verification of the analytical Taylor bound on Region I ($0 < |q| \le 21/20$, certifying $\Gamma(q)/|q|^6 > 9/100$) and centered-form `arb` subdivision over $1{,}417$ exact-rational boxes partitioning Region II ($[\frac{1}{4}, 1] \times [0, 1]$, certifying $\Gamma(q) > 9/10000$) for Lemma 2.3(2) with $\delta_0 = 1/500$.
3. **Check 3:** Exact rational verification of the quintic Hermite spline derivative bounds ($\|p'\|_\infty = 15/8$, $\|p''\|_\infty^2 = 100/3 < 36$), ball-flattening amplification ($64$), and $173$-interval `arb` certification of the annulus Hessian bound $\|D^2 b_s\|_{\mathrm{op}} \le 12/W$ (Lemma 5.1).
4. **Check 4:** Exact rational and `arb` verification of every covering, separation, nesting, packing, Voronoi-count, and threshold inequality in Propositions 3.3, 5.3, 5.4, Theorem 6.3, Lemma 7.1, and Theorems 1–2 ($M = 2^{18}$, $\alpha = 3/2$, $b = 23$, $k_* = 10$, $k_0 = 72$, $D_{1,1} = 36$, $D_{1,0} \le 535$, $q = 9/2048 < 1/200$, $C_{\mathrm{biharm}} \le 8\,650$, $B_* \le 16\,000\,000$, $C_0 \le 15\,500$, $\frac{1}{4e^2} < \frac{1}{8}$, $\frac{9}{4e} < 1$, $e^{-C_0} < \frac{1}{3}$).
5. **Check 5:** Independent exact `arb` verification of the Parseval core-energy shift (Lemma 2.1) across all $175$ neutral configurations of $\Lambda_2$, and direct positive-definiteness checks of $M_{\mathrm{rem}}(k)$ and $\lambda_d(k)^{-1} I_2 - M(k)$ on all nonzero modes of $\Lambda_2$ and $\Lambda_3$ (confirming the $6$ interior and $2$ boundary $K$-point modes of $\Lambda_3$).
6. **Check 6:** Exact rational verification of the four-term convex trigonometric splitting identity (4.2) in Lemma 4.1.

---

## 9. Relation to Earlier Work

- **Scalar Fröhlich–Spencer method [KP17]:** Our multiscale combinatorial expansion (Section 4), square-covering entropy bound (Section 3), zero-mode elimination (Lemma 6.1), and cosine-shift Jensen step (Section 7) adapt the finite-volume exposition of the Fröhlich–Spencer method by Kharash and Peled [KP17] from the scalar integer-valued discrete Gaussian free field to vector-valued Burgers charges in $\mathcal{B}_0$. Key simplifications and new ingredients required for the vector dislocation gas are: (i) the exact Parseval core-energy shift and positive-semidefinite lattice biharmonic splitting $M_\delta(k) = \kappa M_{\mathrm{loc}}(k) + M_{\mathrm{rem}}(k)$ (Section 2), which decouples the non-local Brillouin-zone discontinuity into an independent Gaussian field $\phi_{\mathrm{rem}}$ that preserves joint reflection parity; (ii) the decreasing-radius $C^2$ quintic-Hermite affine-flattening construction for biharmonic spin waves (Section 5), which achieves zero perturbation of previously flattened disks and geometric area contraction across nesting depths for all $\alpha > 1$; and (iii) using the core-energy factor $(z')^{\|\rho\|_1}$ directly instead of a site-level initial spin wave (which cannot control curl-free neutral motifs such as the $6$-site radial starburst $\rho(b) = b$, $b \in \mathcal{B}_0$).
- **Vector Coulomb gas and 2D melting [CLD08]:** Carpentier and Le Doussal [CLD08, Sections 1–2] formulate the vector Coulomb gas of triangular-lattice dislocations with the elastic kernel $P^T(q)/|q|^2$ and derive one-loop renormalization group equations, emphasizing that the angular interaction spoils the conformal invariance of the logarithmic scalar Coulomb gas. Our proof of Milestone 1 shows that conformal invariance is not needed to establish the low-temperature solid phase.
- **Sharp scalar BKT threshold [Fal13]:** For the scalar 2D lattice Coulomb gas, Falco [Fal13] (building on finite-range Brydges–Yau renormalization group methods) controls the dipole phase and the BKT transition line at small activity down to $\beta_{\mathrm{scalar}} = 8\pi$, while noting [Fal13, Section 2, Remark 1] that proving exponential decay below the transition line remains open in general. Extending finite-range multiscale RG to the vector biharmonic kernel to reach $\limsup_{E_c \to \infty} K \beta_m(E_c) \le 16\pi$ and resolving the universal jump (Milestones 2–3) are natural next steps.

### Sources (all opened and verified directly)

- **[CLD08]** D. Carpentier and P. Le Doussal, "Electromagnetic Coulomb gas with vector charges and 'elastic' potentials: renormalization group equations", *Nucl. Phys. B* 795, 491–518 (2008), arXiv:0707.2667v1.
- **[Fal13]** P. Falco, "Critical exponents of the two dimensional Coulomb gas at the Berezinskii–Kosterlitz–Thouless transition", arXiv:1311.2237v2 (2013).
- **[KP17]** V. Kharash and R. Peled, "The Fröhlich–Spencer proof of the Berezinskii–Kosterlitz–Thouless transition", arXiv:1711.04720v1 (2017).
