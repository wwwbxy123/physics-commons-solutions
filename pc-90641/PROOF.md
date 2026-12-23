# Stability of Relativistic Matter with Magnetic Fields for $\alpha \le 1/9$ (PC-90641)

## 1. Statement of the main result

Consider $N$ electrons with $q = 2$ spin states and $K$ fixed nuclei at pairwise distinct positions $R_1, \dots, R_K \in \mathbb{R}^3$ with charges $Z_1, \dots, Z_K > 0$, in an external magnetic vector potential $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$. In units $\hbar = c = 1$, with $p_j = -i\nabla_{x_j}$ and fine-structure constant $\alpha > 0$, the massless pseudo-relativistic Hamiltonian is
$$H_{N,K} = \sum_{j=1}^N |p_j + A(x_j)| + \alpha V_{N,K},$$
where
$$V_{N,K}(x_1, \dots, x_N; R_1, \dots, R_K) = \sum_{1 \le i < j \le N} \frac{1}{|x_i - x_j|} - \sum_{j=1}^N \sum_{k=1}^K \frac{Z_k}{|x_j - R_k|} + \sum_{1 \le k < l \le K} \frac{Z_k Z_l}{|R_k - R_l|},$$
acting on the antisymmetric $N$-particle Hilbert space $\mathcal{H}_N := \bigwedge^N L^2(\mathbb{R}^3; \mathbb{C}^2)$ (with the standard convention that empty sums vanish, and $\mathcal{H}_0 = \mathbb{C}$). As in [1, Sec. 2], the operator $T := |p + A| := ((p+A)^2)^{1/2}$ is defined via the spectral theorem from the closed magnetic Schrödinger form (see External Input (A) below), $T_N := \sum_{j=1}^N T_j$ denotes the corresponding $N$-particle kinetic energy on $\mathcal{H}_N$ with form domain $\mathcal{Q}(T_N)$ and quadratic form $t_{A,N}[\Psi] := \sum_{j=1}^N \|T_j^{1/2}\Psi\|^2$, and $H_{N,K}$ is understood as the quadratic form
$$h_{N,K}[\Psi] := t_{A,N}[\Psi] + \alpha \int V_{N,K}\,|\Psi|^2, \qquad \Psi \in \mathcal{Q}(T_N),$$
where every term of $V_{N,K}$ is integrable against $|\Psi|^2$ (summed over spins) by Lemma 4.1 below.

Following the statement of PC-90641 (proposal issue #5082 [6]), let $\alpha_c$ be the supremum of all $\alpha > 0$ such that $H_{N,K} \ge 0$ for all $N, K$, all pairwise distinct $R_1, \dots, R_K \in \mathbb{R}^3$, all $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$, and all $Z_1, \dots, Z_K > 0$ satisfying $\alpha Z_k \le 2/\pi$ for every $k$ (including equality).

**Theorem 1.** *Let $q = 2$ and let $0 < \alpha \le 1/9$. Then for all integers $N, K \ge 0$, all pairwise distinct $R_1, \dots, R_K \in \mathbb{R}^3$, all real charges $Z_1, \dots, Z_K > 0$ with $\alpha Z_k \le 2/\pi$ for all $1 \le k \le K$, and all vector potentials $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$, one has*
$$h_{N,K}[\Psi] \ge 0 \qquad \text{for all } \Psi \in \mathcal{Q}(T_N).$$
*(Hence any self-adjoint realization obtained as the Friedrichs extension / form closure of $h_{N,K}$ from $\mathcal{Q}(T_N)$ or from a form core of $T_N$ is also nonnegative.) In particular,*
$$\alpha_c \ge \frac{1}{9} > \frac{1}{10}.$$

This resolves the main task (Milestone 1, $\alpha_c \ge 1/10$) of PC-90641, improving the previous lower bound $\alpha_c \ge 1/133$ of Frank, Lieb, and Seiringer [1, Theorem 2.1] (and, taking $A = 0$, also the non-magnetic lower bound $1/94$ of Lieb and Yau, 1988, as quoted in [1, Sec. 1]). Milestones 2 ($\alpha_c \ge 1/4$), 3 ($\alpha_c \le 1$), and 4 (factor-of-2 determination) are not addressed here; see Section 9 for the concurrent open submission #5359 [7] addressing Milestone 3 and restricted $(N, K)$ cases.

**Corollary 1.** *Let $q = 2$, let $N, K \ge 0$ be integers, let $R_1, \dots, R_K \in \mathbb{R}^3$ be pairwise distinct, let $Z_1, \dots, Z_K > 0$, and let $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$.*
1. *(Massive case.) For every $m \ge 0$ and every $0 < \alpha \le 1/9$ with $\alpha Z_k \le 2/\pi$ for all $k$, the massive Hamiltonian $H_{N,K}^{(m)} := \sum_{j=1}^N \bigl(\sqrt{(p_j + A(x_j))^2 + m^2} - m\bigr) + \alpha V_{N,K}$ satisfies $H_{N,K}^{(m)} \ge -mN$ as a quadratic form on $\mathcal{Q}(T_N)$ (which coincides with the form domain of $\sum_{j=1}^N \sqrt{(p_j+A(x_j))^2+m^2}$).*
2. *(One-body lower bound on $V_{N,K}$, cf. [1, Corollary 2.2].) Setting $M_Z := \max\bigl(\{9\} \cup \{\pi Z_k / 2 : 1 \le k \le K\}\bigr)$, one has, as quadratic forms on $\mathcal{Q}(T_N)$,*
   $$V_{N,K} \ge -M_Z \sum_{j=1}^N |p_j + A(x_j)|.$$

*Remark.* Theorem 1 also implies the same bound for $q = 1$ (spinless fermions), since $\bigwedge^N L^2(\mathbb{R}^3; \mathbb{C})$ embeds isometrically into $\bigwedge^N L^2(\mathbb{R}^3; \mathbb{C}^2)$ by placing all particles in the first spin component.

### 1.1. Notation and conventions

- Inner products $\langle u, v \rangle = \int \overline{u}\,v$ are conjugate-linear in the first argument and linear in the second.
- $B_r(x) := \{y \in \mathbb{R}^3 : |y - x| < r\}$, $B_r := B_r(0)$, $|B_r| = \frac{4\pi}{3} r^3$, $S^2 := \partial B_1$, and $\sigma_{\partial B_r(x)}$ denotes two-dimensional surface measure on $\partial B_r(x)$ (written $d\omega$ on $S^2$).
- For $t \in \mathbb{R}$, $t_+ := \max\{t, 0\}$. For a set $E$, $\mathbf{1}_E$ is its indicator function and $E^c := \mathbb{R}^3 \setminus E$.
- $W^{1,\infty}_c(\mathbb{R}^3)$ denotes the space of compactly supported complex-valued Lipschitz functions on $\mathbb{R}^3$ (equivalently, compactly supported functions in $W^{1,\infty}(\mathbb{R}^3)$).
- For finite signed Borel measures $\mu, \nu$ on $\mathbb{R}^3$ with $\iint |x-y|^{-1}\,d|\mu|(x)\,d|\nu|(y) < \infty$, we define
  $$D(\mu, \nu) := \frac{1}{2} \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{d\mu(x)\,d\nu(y)}{|x - y|}.$$
  For nonnegative Borel measures we use the same formula in $[0, \infty]$ (with $|0|^{-1} := +\infty$). Functions in $L^1(\mathbb{R}^3)$ are identified with their measures $f(x)\,dx$.
- The complementary error function is $\operatorname{erfc}(z) := \frac{2}{\sqrt{\pi}} \int_z^\infty e^{-w^2}\,dw$.
- The semiclassical relativistic kinetic and dual Lieb–Thirring constants in $\mathbb{R}^3$ (for $q = 1$) are $K_{\mathrm{cl}} := \frac{3}{4}(6\pi^2)^{1/3}$ and $L_{\mathrm{cl}} := \frac{27}{256 K_{\mathrm{cl}}^3} = \frac{1}{24\pi^2}$.

### 1.2. External inputs

Aside from standard results of real analysis, measure theory, functional analysis, and classical potential theory (spectral theorem, Carathéodory extension, monotone class theorem, Radon–Nikodym theorem, Lebesgue differentiation theorem, Minkowski's integral inequality, the free heat kernel $(4\pi\tau)^{-3/2} e^{-|x-y|^2/(4\tau)}$, the divergence theorem on bounded Lipschitz domains, $-\Delta(f * |\cdot|^{-1}) = 4\pi f$ for $f \in C_c^\infty(\mathbb{R}^3)$, and the Poisson integral formula for a ball in $\mathbb{R}^3$), the proof uses only two standard facts about the nonrelativistic magnetic Schrödinger operator $(p+A)^2$ for $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$:

- **(A) Closed form and form core.** The quadratic form $u \mapsto \|(-i\nabla + A)u\|_{L^2(\mathbb{R}^3)}^2$ on $\{u \in L^2(\mathbb{R}^3) : (-i\nabla + A)u \in L^2(\mathbb{R}^3; \mathbb{C}^3)\}$ (with $(-i\nabla + A)u$ taken in the sense of distributions; note $Au \in L^1_{\mathrm{loc}}$) is closed and nonnegative, and $C_c^\infty(\mathbb{R}^3)$ is a form core. It defines a nonnegative self-adjoint operator $H_A = (p+A)^2$ on $L^2(\mathbb{R}^3)$. (Kato 1978, Simon 1979, Leinfelder–Simader 1981; stated in [2, Sec. V] and [3, proof of Lemma C.1].)
- **(B) Nonrelativistic diamagnetic inequality.** For every $\tau > 0$ and every $u \in L^2(\mathbb{R}^3)$,
  $$\bigl|(e^{-\tau H_A} u)(x)\bigr| \le (e^{-\tau p^2} |u|)(x) \qquad \text{for a.e. } x \in \mathbb{R}^3.$$
  (Simon 1979, 2005; stated in [1, Sec. 2] and [2, Eq. (5.3)].)

Every other inequality used in the proof—including the relativistic diamagnetic inequality, the existence and pointwise bound of the finite-$t$ heat kernel $k_A$, the ground-state representation, Kato's inequality, the Barta bound on a ball, the magnetic relativistic kinetic Lieb–Thirring inequality, the hybrid Lieb–Oxford inequality, the exact Voronoi electrostatic identity, the inner-ball balayage bound, the magnetic IMS localization, and the Voronoi-ray bound—is proved in full below.

### 1.3. Outline of the proof

After establishing magnetic preliminaries (Section 2), Kato's inequality and a Barta lower bound on a ball (Section 3), and the reduction to normalized $\Psi$ in the algebraic exterior power $\mathcal{D}_N$ with $N \ge 1$, $K \ge 2$, and equal critical charges $Z_k = z = 2/(\pi\alpha)$ (Section 4), the gain from $1/133$ to $1/9$ comes from combining five ingredients:

1. **Magnetic relativistic FHJN inequality (Section 5).** Adapting the low-momentum averaging method of Frank, Hundertmark, Jex, and Nam [4, Sec. 4 and Sec. 6] with a cutoff $f(t) = (1 - r_0 e^{-c/(2t^2)})_+$ whose complement $1 - f$ is bounded by a Gaussian in $1/t$, we majorize $(1 - g(E/T))^2$ by a positive mixture of heat operators $e^{-\tau H_A}$ and apply (B). This gives $K_{\mathrm{mag}} \ge 2.383845$ ($K_{\mathrm{mag}}/K_{\mathrm{cl}} \ge 0.815454$), whose dual constant $L_0 \le 0.00778556$ replaces Daubechies's $0.0258$ used in [1].
2. **Hybrid Lieb–Oxford, exact Voronoi electrostatics, and inner-ball balayage (Section 6).** Electrons inside $B_{r_s D_k}(R_k)$ (where $D_k = \frac{1}{2}\min_{l \neq k}|R_k - R_l|$) are smeared into uniform balls of deterministic radius $\tau(D_k - |x - R_k|)$ compactly inside $B_k := B_{D_k}(R_k)$, while electrons outside are smeared at the local density scale $(t_{\mathrm{LO}} \tilde\rho(x)^{1/3})^{-1}$ using the elementary uniform-ball version of [5, Remark 3] (avoiding any uncertified numerical Lieb–Oxford constant). Keeping the full Voronoi electrostatic energy $\frac{z^2}{8\pi} \sum_k S_k$ with $S_k = \int_{\Gamma_k^c} |x - R_k|^{-4}\,dx$ and extracting the inner-ball Dirichlet self-energy $\frac{5}{8 D_k} Q_k^2$ via Poisson-kernel balayage absorbs the smeared $\bar\sigma_k^{4/3}$ error into a linear potential and provides a small screening potential.
3. **Barta bound with sign-changing $W_b$ and potential shifting (Sections 3 and 8).** Around each nucleus we localize with $\chi_1 = \cos\psi$, $\chi_0 = \sin\psi$ supported on $B_{b D_k}(R_k)$ ($b = 24/25$). Instead of bounding sums of negative eigenvalues of the magnetic operator on $B_{b D_k}(R_k)$ (which cost the factor $6(e/4)^3$ in [1]), we apply the single-function diamagnetic inequality and a Barta bound $t_0[u] \ge \int (\frac{2}{\pi|x|} + W_b(|x|))|u|^2$ with a positive polynomial $w$ on $[0, 1)$, and shift any remaining potential onto the $\chi_0$ part as $V_{\mathrm{out}}$. Allowing $W_b$ to become negative near $r = b$ (where $\chi_1^2$ is very small) raises $W_b$ in the interior, so $V_{\mathrm{out}} = 0$ on $(0, r_{\mathrm{zero}})$ and the entire inner operator is nonnegative with no eigenvalue-sum penalty.
4. **Finite-$t$ iterated magnetic IMS localization on Voronoi cells (Section 7).** The localization kernel around $R_k$ is split into $B_k \times B_k$ (Schur), $B_{b D_k}(R_k) \times (\Gamma_k \setminus B_k)$ (Schur), and $B_{b D_k}(R_k) \times \Gamma_k^c$ (Hilbert–Schmidt). Because the Voronoi cells $\Gamma_k$ are pairwise disjoint, the Schur potentials from different nuclei never overlap.
5. **Voronoi-ray matching (Section 7).** On each ray from $R_k$, the Hilbert–Schmidt error $\omega_{\mathrm{pt}}$ on $\Gamma_k^c$ is paired directly against the electrostatic gain $G |y - R_k|^{-4}$ and the saved exterior Lieb–Thirring integral $L_{\mathrm{ext}} V_{\mathrm{ext}}^4$ on $\Gamma_k^c$, reducing the worst-case geometry over all $K \ge 2$ and all nuclear configurations to a one-dimensional suffix minimum of a piecewise-linear function.

All remaining one-dimensional and two-dimensional inequalities at $\alpha_0 = 1/9$ are certified in `verify.py` using exact rational arithmetic and 128-bit `arb` ball arithmetic (Section 8).

---

## 2. Magnetic preliminaries

Fix $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$. Let $H_A = (p+A)^2$ be as in External Input (A), and let $T := |p+A| := H_A^{1/2}$, with form domain $\mathcal{Q}(T) := \mathrm{dom}(T^{1/2}) = \mathrm{dom}(H_A^{1/4})$, quadratic form $t_A[u] := \|T^{1/2} u\|_2^2$, and form norm $\|u\|_{\mathcal{Q}(T)} := (\|u\|_2^2 + t_A[u])^{1/2}$. When $A = 0$, we write $H_0 = p^2 = -\Delta$, $|p| = H_0^{1/2}$, and $t_0[u] := \||p|^{1/2} u\|_2^2$.

**Lemma 2.1 (Form core and Lipschitz functions).**
1. *$C_c^\infty(\mathbb{R}^3)$ is a form core for $T$ (that is, dense in $\mathcal{Q}(T)$ with respect to $\|\cdot\|_{\mathcal{Q}(T)}$).*
2. *$W^{1,\infty}_c(\mathbb{R}^3) \subset \mathcal{Q}(H_A) \subset \mathcal{Q}(T)$.*

*Proof.* (1) For every $\lambda \ge 0$, $\lambda \le \frac{1}{2}(1 + \lambda^2)$. By the spectral theorem, $\mathcal{Q}(H_A) = \mathrm{dom}(H_A^{1/2}) \subset \mathcal{Q}(T)$ and
$$\|w\|_{\mathcal{Q}(T)}^2 = \|w\|_2^2 + \|T^{1/2} w\|_2^2 \le \frac{3}{2}\|w\|_2^2 + \frac{1}{2}\|H_A^{1/2} w\|_2^2 \qquad \forall w \in \mathcal{Q}(H_A).$$
Given $u \in \mathcal{Q}(T)$ and $R > 0$, let $u_R := \mathbf{1}_{[0, R]}(H_A) u \in \mathcal{Q}(H_A)$. By the spectral theorem and dominated convergence, $\|u - u_R\|_{\mathcal{Q}(T)}^2 = \int_{(R,\infty)} (1 + \mu^{1/2})\,d\mu_u^{H_A}(\mu) \to 0$ as $R \to \infty$. By External Input (A), each $u_R$ is approximated by elements of $C_c^\infty(\mathbb{R}^3)$ in the $\mathcal{Q}(H_A)$ norm, and hence in $\|\cdot\|_{\mathcal{Q}(T)}$ by the inequality above.

(2) Let $u \in W^{1,\infty}_c(\mathbb{R}^3)$ with $\mathrm{supp}\,u \subset B_R$. Choose a standard nonnegative mollifier $\eta \in C_c^\infty(B_1)$ with $\int \eta = 1$, and set $\eta_\varepsilon(x) := \varepsilon^{-3}\eta(x/\varepsilon)$ and $u_\varepsilon := u * \eta_\varepsilon \in C_c^\infty(B_{R+1})$ for $\varepsilon \in (0, 1)$. Since $u$ is continuous with compact support, $u_\varepsilon \to u$ uniformly on $\mathbb{R}^3$ and in $L^2(\mathbb{R}^3)$ as $\varepsilon \downarrow 0$. Since the weak gradient $\nabla u$ lies in $L^\infty_c(\mathbb{R}^3; \mathbb{C}^3) \subset L^2(\mathbb{R}^3; \mathbb{C}^3)$, $\nabla u_\varepsilon = (\nabla u) * \eta_\varepsilon \to \nabla u$ in $L^2$. Since $A \in L^2(B_{R+1}; \mathbb{R}^3)$,
$$\|A(u_\varepsilon - u)\|_2 \le \|A\|_{L^2(B_{R+1})} \|u_\varepsilon - u\|_\infty \to 0.$$
Therefore $(-i\nabla + A) u_\varepsilon \to (-i\nabla + A) u$ in $L^2(\mathbb{R}^3; \mathbb{C}^3)$, so $(u_\varepsilon)$ is Cauchy in $\mathcal{Q}(H_A)$ and converges to $u$ in $L^2$. Because the form of $H_A$ is closed, $u \in \mathcal{Q}(H_A) \subset \mathcal{Q}(T)$. $\square$

**Lemma 2.2 (Subordination, relativistic diamagnetic inequality, and heat kernel).**
1. *For every $a \in \mathbb{R}$, $e^{-|a|} = \int_0^\infty e^{-s - a^2/(4s)} \frac{ds}{\sqrt{\pi s}}$.*
2. *For every $t > 0$ and $u \in L^2(\mathbb{R}^3)$, $|(e^{-tT} u)(x)| \le (e^{-t|p|}|u|)(x)$ for a.e. $x \in \mathbb{R}^3$.*
3. *For every $t > 0$ and $f \in L^2(\mathbb{R}^3)$, $(e^{-t|p|} f)(x) = \int_{\mathbb{R}^3} k_0(x, y, t) f(y)\,dy$ for a.e. $x \in \mathbb{R}^3$, where*
   $$k_0(x, y, t) := \frac{t}{\pi^2 (|x - y|^2 + t^2)^2}, \qquad \int_{\mathbb{R}^3} k_0(x, y, t)\,dy = 1.$$
4. *For every $u \in \mathcal{Q}(T)$, $t_A[u] = \lim_{t \downarrow 0} \frac{1}{t}\bigl(\|u\|_2^2 - \langle u, e^{-tT} u \rangle\bigr)$, $|u| \in \mathcal{Q}(|p|)$, and $t_0[|u|] \le t_A[u]$. Moreover, for every $w \in \mathcal{Q}(|p|)$,*
   $$t_0[w] = \frac{1}{2\pi^2} \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{|w(x) - w(y)|^2}{|x - y|^4}\,dx\,dy.$$
5. *For every $t > 0$, there exists a Borel measurable function $k_A(\cdot, \cdot, t) : \mathbb{R}^3 \times \mathbb{R}^3 \to \mathbb{C}$ such that $|k_A(x, y, t)| \le k_0(x, y, t)$ and $k_A(y, x, t) = \overline{k_A(x, y, t)}$ for a.e. $(x, y) \in \mathbb{R}^3 \times \mathbb{R}^3$, and*
   $$\langle v, e^{-tT} u \rangle = \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \overline{v(x)}\, k_A(x, y, t)\, u(y)\,dx\,dy \qquad \forall u, v \in L^2(\mathbb{R}^3).$$
6. *$\ker T = \{0\}$.*

*Proof.* (1) Substituting $s = u^2$ ($u > 0$) transforms the integral into $\frac{2}{\sqrt{\pi}} \int_0^\infty e^{-u^2 - a^2/(4u^2)}\,du$. For $a = 0$ this equals $1$. For $a \neq 0$, write $b = |a| > 0$ and $u^2 + b^2/(4u^2) = b + (u - b/(2u))^2$. Under $v = b/(2u)$,
$$J := \int_0^\infty e^{-(u - b/(2u))^2}\,du = \int_0^\infty e^{-(v - b/(2v))^2} \frac{b}{2v^2}\,dv.$$
Averaging the two expressions and substituting $w = u - b/(2u)$ (strictly increasing from $-\infty$ to $+\infty$ on $(0, \infty)$, with $dw = (1 + b/(2u^2))\,du$) yields $J = \frac{1}{2}\int_{-\infty}^\infty e^{-w^2}\,dw = \frac{\sqrt{\pi}}{2}$, so $\frac{2 e^{-b}}{\sqrt{\pi}} J = e^{-b}$.

(2) Let $t > 0$ and $u, v \in L^2(\mathbb{R}^3)$, and let $\mu_{v,u}$ be the complex spectral measure of $T$ for $(v, u)$, whose total variation satisfies $|\mu_{v,u}|([0, \infty)) \le \|v\|_2 \|u\|_2$. Since $e^{-t^2\lambda^2/(4s)} \le 1$ and $\int_0^\infty e^{-s} \frac{ds}{\sqrt{\pi s}} = 1$, Fubini's theorem and (1) (with $a = t\lambda$) give
$$\langle v, e^{-tT} u \rangle = \int_0^\infty e^{-s} \langle v, e^{-\frac{t^2}{4s} H_A} u \rangle \frac{ds}{\sqrt{\pi s}}.$$
Applying External Input (B) and then the same identity with $A = 0$ gives
$$|\langle v, e^{-tT} u \rangle| \le \int_0^\infty e^{-s} \langle |v|, e^{-\frac{t^2}{4s} p^2} |u| \rangle \frac{ds}{\sqrt{\pi s}} = \langle |v|, e^{-t|p|} |u| \rangle.$$
For any bounded measurable set $E \subset \mathbb{R}^3$, set $v(x) := \mathbf{1}_E(x) \operatorname{sgn}((e^{-tT} u)(x)) \in L^2(\mathbb{R}^3)$, where $\operatorname{sgn}(z) = z/|z|$ for $z \neq 0$ and $\operatorname{sgn}(0) = 0$. Then $\int_E |e^{-tT} u| \le \int_E e^{-t|p|}|u|$. Since $E$ is arbitrary, $|e^{-tT} u| \le e^{-t|p|}|u|$ a.e.

(3) For nonnegative $f, g \in L^2(\mathbb{R}^3)$, inserting the free heat kernel $(4\pi\tau)^{-3/2} e^{-|x-y|^2/(4\tau)}$ with $\tau = t^2/(4s)$ into the subordination identity from (2) (at $A = 0$) and applying Tonelli's theorem gives
$$\langle g, e^{-t|p|} f \rangle = \iint_{\mathbb{R}^3 \times \mathbb{R}^3} g(x) f(y) \left(\frac{1}{\pi^2 t^3} \int_0^\infty s\, e^{-s(1 + |x-y|^2/t^2)}\,ds\right) dx\,dy.$$
Since $\int_0^\infty s e^{-cs}\,ds = c^{-2}$ for $c > 0$, the inner factor equals $k_0(x, y, t)$. Moreover,
$$\int_{\mathbb{R}^3} k_0(x, y, t)\,dy = \frac{4\pi t}{\pi^2} \int_0^\infty \frac{r^2\,dr}{(r^2 + t^2)^2} = \frac{4}{\pi} \int_0^{\pi/2} \sin^2\theta\,d\theta = 1$$
(via $r = t\tan\theta$). By symmetry and Cauchy–Schwarz, $\iint |g(x)| k_0(x, y, t) |f(y)|\,dx\,dy \le \|g\|_2 \|f\|_2$ for all $f, g \in L^2(\mathbb{R}^3)$ (since $2|g(x)||f(y)| \le c|g(x)|^2 + c^{-1}|f(y)|^2$, optimizing over $c > 0$). Splitting general $f, g \in L^2$ into positive and negative parts of real and imaginary parts gives the claimed representation.

(4) For every $\lambda \ge 0$, $t \mapsto (1 - e^{-t\lambda})/t = \int_0^\lambda e^{-t\mu}\,d\mu$ increases monotonically to $\lambda$ as $t \downarrow 0$. By the spectral theorem and monotone convergence, for any $u \in L^2(\mathbb{R}^3)$,
$$\lim_{t \downarrow 0} \frac{1}{t}\bigl(\|u\|_2^2 - \langle u, e^{-tT} u \rangle\bigr) = \int_{[0, \infty)} \lambda\,d\mu_u^T(\lambda) \in [0, \infty],$$
which is finite if and only if $u \in \mathcal{Q}(T)$, in which case it equals $t_A[u]$. The same holds for $A = 0$. For $u \in \mathcal{Q}(T)$, (2) implies $\langle u, e^{-tT} u \rangle \le |\langle u, e^{-tT} u \rangle| \le \langle |u|, e^{-t|p|}|u| \rangle$, while $\||u|\|_2 = \|u\|_2$, so
$$\frac{1}{t}\bigl(\||u|\|_2^2 - \langle |u|, e^{-t|p|}|u| \rangle\bigr) \le \frac{1}{t}\bigl(\|u\|_2^2 - \langle u, e^{-tT} u \rangle\bigr) \le t_A[u].$$
Letting $t \downarrow 0$ yields $|u| \in \mathcal{Q}(|p|)$ and $t_0[|u|] \le t_A[u]$. Next, for $w \in \mathcal{Q}(|p|)$ and $t > 0$, using (3), symmetry of $k_0$, and $\int k_0(x, y, t)\,dy = 1$ (with Fubini justified since $k_0(x, y, t)(|w(x)|^2 + |w(y)|^2 + 2|w(x)||w(y)|) \in L^1(\mathbb{R}^6)$),
$$\frac{1}{t}\bigl(\|w\|_2^2 - \langle w, e^{-t|p|} w \rangle\bigr) = \frac{1}{2t} \iint_{\mathbb{R}^3 \times \mathbb{R}^3} k_0(x, y, t) |w(x) - w(y)|^2\,dx\,dy.$$
Since $t^{-1} k_0(x, y, t) = \pi^{-2}(|x-y|^2 + t^2)^{-2}$ increases monotonically to $\pi^{-2}|x-y|^{-4}$ as $t \downarrow 0$ for all $x \neq y$, monotone convergence gives the formula for $t_0[w]$.

(5) Fix $t > 0$ and an integer $R \ge 1$, and set $Q_R := [-R, R]^3$. Let $\mathcal{A}_R$ be the algebra of finite disjoint unions of Borel rectangles $E \times F \subset Q_R \times Q_R$, and let $d\nu(x, y) := k_0(x, y, t)\,dx\,dy$, a finite Borel measure on $Q_R \times Q_R$ (since $k_0 \le \pi^{-2} t^{-3}$). Define $\mu(E \times F) := \langle \mathbf{1}_E, e^{-tT} \mathbf{1}_F \rangle$. By passing to a common finite grid refinement and using sesquilinearity of $(v, u) \mapsto \langle v, e^{-tT} u \rangle$, $\mu$ extends unambiguously to a finitely additive complex set function on $\mathcal{A}_R$. By (2) and (3), for any $U = \bigsqcup_{m=1}^n (E_m \times F_m) \in \mathcal{A}_R$,
$$|\mu(U)| \le \sum_{m=1}^n |\mu(E_m \times F_m)| \le \sum_{m=1}^n \nu(E_m \times F_m) = \nu(U).$$
Hence the four set functions $\lambda_\pm^{\mathrm{re}} := \nu \pm \operatorname{Re}\mu$ and $\lambda_\pm^{\mathrm{im}} := \nu \pm \operatorname{Im}\mu$ are nonnegative, finitely additive on $\mathcal{A}_R$, and bounded above by $2\nu$. If $U = \bigsqcup_{j=1}^\infty U_j$ with $U, U_j \in \mathcal{A}_R$, then $0 \le \lambda_\pm^{\mathrm{re}}(U) - \sum_{j=1}^n \lambda_\pm^{\mathrm{re}}(U_j) \le 2\nu\bigl(U \setminus \bigsqcup_{j=1}^n U_j\bigr) \to 0$ as $n \to \infty$ by countable additivity of the finite measure $\nu$; the same holds for $\lambda_\pm^{\mathrm{im}}$. By Carathéodory's extension theorem, they extend uniquely to finite Borel measures on $\sigma(\mathcal{A}_R) = \mathcal{B}(Q_R \times Q_R)$. Setting $\mu := \frac{1}{2}(\lambda_+^{\mathrm{re}} - \lambda_-^{\mathrm{re}}) + \frac{i}{2}(\lambda_+^{\mathrm{im}} - \lambda_-^{\mathrm{im}})$ gives a finite complex Borel measure extending $\mu|_{\mathcal{A}_R}$. The collection $\{B \in \mathcal{B}(Q_R \times Q_R) : |\mu(B)| \le \nu(B)\}$ contains $\mathcal{A}_R$ and is closed under increasing and decreasing countable limits (by continuity of finite complex and positive measures), so it equals $\mathcal{B}(Q_R \times Q_R)$ by the monotone class theorem.

In particular $\mu \ll \nu \ll dx\,dy$ on $Q_R \times Q_R$. By the Radon–Nikodym theorem, $d\mu(x, y) = k_A^{(R)}(x, y)\,dx\,dy$ for a Borel function $k_A^{(R)} \in L^1(Q_R \times Q_R)$. For any $\theta \in \mathbb{R}$ and $\varepsilon > 0$, letting $B := \{(x, y) \in Q_R \times Q_R : \operatorname{Re}(e^{-i\theta} k_A^{(R)}(x, y)) > k_0(x, y, t) + \varepsilon\}$, we have
$$\int_B (k_0 + \varepsilon) \le \operatorname{Re}(e^{-i\theta}\mu(B)) \le |\mu(B)| \le \nu(B) = \int_B k_0,$$
so $|B| = 0$. Varying $\theta$ over a countable dense subset of $[0, 2\pi)$ and $\varepsilon = 1/n$ gives $|k_A^{(R)}| \le k_0$ a.e. on $Q_R \times Q_R$. For $R_1 < R_2$, the measures $k_A^{(R_1)}\,dx\,dy$ and $k_A^{(R_2)}\,dx\,dy$ agree on $\mathcal{A}_{R_1}$, hence on $\mathcal{B}(Q_{R_1} \times Q_{R_1})$ by the monotone class theorem, so $k_A^{(R_1)} = k_A^{(R_2)}$ a.e. on $Q_{R_1} \times Q_{R_1}$. Defining $k_A(x, y, t) := k_A^{(R)}(x, y)$ on $(Q_R \times Q_R) \setminus (Q_{R-1} \times Q_{R-1})$ (with $Q_0 := \emptyset$) produces a Borel function on $\mathbb{R}^3 \times \mathbb{R}^3$ with $|k_A| \le k_0$ a.e. Since $e^{-tT}$ is self-adjoint, $\iint_{E \times F} k_A(y, x, t)\,dx\,dy = \langle \mathbf{1}_F, e^{-tT} \mathbf{1}_E \rangle = \overline{\langle \mathbf{1}_E, e^{-tT} \mathbf{1}_F \rangle} = \iint_{E \times F} \overline{k_A(x, y, t)}\,dx\,dy$ for all Borel rectangles in $Q_R \times Q_R$; by the monotone class theorem, $k_A(y, x, t) = \overline{k_A(x, y, t)}$ a.e. on $Q_R \times Q_R$ for every $R$, hence a.e. on $\mathbb{R}^6$. Finally, $\langle v, e^{-tT} u \rangle = \iint \overline{v(x)} k_A(x, y, t) u(y)\,dx\,dy$ holds for all compactly supported Borel simple functions $u, v$ by sesquilinearity, and extends to all $u, v \in L^2(\mathbb{R}^3)$ by density because both sides are bounded in modulus by $\|v\|_2 \|u\|_2$ (using $\|e^{-tT}\| \le 1$ and the $k_0$ bound from (3)).

(6) If $u \in \ker T$, then $u \in \ker H_A$, so $e^{-\tau H_A} u = u$ for all $\tau > 0$. By External Input (B) and Cauchy–Schwarz, for each integer $\tau \ge 1$ and a.e. $x \in \mathbb{R}^3$,
$$|u(x)| \le (4\pi\tau)^{-3/2} \int_{\mathbb{R}^3} e^{-|x-y|^2/(4\tau)} |u(y)|\,dy \le (4\pi\tau)^{-3/2} (2\pi\tau)^{3/4} \|u\|_2 = (8\pi\tau)^{-3/4} \|u\|_2.$$
Letting $\tau \to \infty$ gives $u = 0$ a.e. $\square$

---

## 3. Ground-state representation, Kato's inequality, and Barta's inequality

**Lemma 3.1 (Angular integrals).** *For every $x \in \mathbb{R}^3$ with $r := |x| \ge 0$ and every $s > 0$ with $s \neq r$,*
$$\int_{S^2} \frac{d\omega}{|x - s\omega|^4} = \frac{4\pi}{(r^2 - s^2)^2}, \qquad \int_{S^2} \frac{d\omega}{|x - s\omega|^8} = \frac{4\pi}{3}\,\frac{3r^4 + 10 r^2 s^2 + 3 s^4}{(r^2 - s^2)^6}.$$

*Proof.* For $r = 0$ both sides equal $4\pi s^{-4}$ and $4\pi s^{-8}$, respectively. For $r > 0$, by rotational invariance take $x = (0, 0, r)$ and substitute $t = \omega_3 \in [-1, 1]$:
$$\int_{S^2} \frac{d\omega}{|x - s\omega|^4} = 2\pi \int_{-1}^1 \frac{dt}{(r^2 + s^2 - 2rst)^2} = \frac{\pi}{rs}\left(\frac{1}{(r-s)^2} - \frac{1}{(r+s)^2}\right) = \frac{4\pi}{(r^2 - s^2)^2},$$
and, using $(r+s)^6 - (r-s)^6 = 4rs(3r^4 + 10r^2 s^2 + 3s^4)$,
$$\int_{S^2} \frac{d\omega}{|x - s\omega|^8} = 2\pi \int_{-1}^1 \frac{dt}{(r^2 + s^2 - 2rst)^4} = \frac{\pi}{3rs}\left(\frac{1}{(r-s)^6} - \frac{1}{(r+s)^6}\right) = \frac{4\pi}{3}\,\frac{3r^4 + 10 r^2 s^2 + 3 s^4}{(r^2 - s^2)^6}. \quad \square$$

We repeatedly use the elementary identity, valid for all $\alpha, \beta \in \mathbb{R}$ and $a, b \in \mathbb{C}$,
$$|\alpha a - \beta b|^2 = \alpha\beta |a - b|^2 + (\alpha - \beta)(\alpha |a|^2 - \beta |b|^2), \tag{3.1}$$
verified by expanding both sides to $\alpha^2 |a|^2 + \beta^2 |b|^2 - 2\alpha\beta \operatorname{Re}(\overline{a} b)$.

**Lemma 3.2 (Ground-state representation and magnetic Kato inequality; cf. [3, Prop. 4.1]).**
1. *For every $u \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$, setting $v(x) := |x| u(x)$,*
   $$t_0[u] - \frac{2}{\pi} \int_{\mathbb{R}^3} \frac{|u(x)|^2}{|x|}\,dx = \frac{1}{2\pi^2} \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{|v(x) - v(y)|^2}{|x - y|^4}\,\frac{dx}{|x|}\,\frac{dy}{|y|}.$$
2. *For every $u \in \mathcal{Q}(T)$ and every $y \in \mathbb{R}^3$,*
   $$\frac{2}{\pi} \int_{\mathbb{R}^3} \frac{|u(x)|^2}{|x - y|}\,dx \le t_0[|u|] \le t_A[u].$$

*Proof.* (1) Choose $0 < r_0 < R_0 < \infty$ with $\mathrm{supp}\,u \subset \{r_0 \le |x| \le R_0\}$. For $0 < \delta < r_0 / 2$, set $D_\delta := \{(x, y) \in (\mathbb{R}^3 \setminus \{0\})^2 : ||x| - |y|| > \delta\}$. On $D_\delta$, apply (3.1) with $\alpha = |x|^{-1}$, $\beta = |y|^{-1}$, $a = v(x)$, $b = v(y)$:
$$|u(x) - u(y)|^2 = \frac{|v(x) - v(y)|^2}{|x|\,|y|} + \left(\frac{1}{|x|} - \frac{1}{|y|}\right)\bigl(|x|\,|u(x)|^2 - |y|\,|u(y)|^2\bigr).$$
For $s = |x| \in [r_0, R_0]$, Lemma 3.1 gives
$$\int_{y \neq 0,\,||y|-s|>\delta} \frac{|s^{-1} - |y|^{-1}|\,s}{|x - y|^4}\,dy = 4\pi \int_{t > 0,\,|t-s|>\delta} \frac{t}{|t - s|(t + s)^2}\,dt,$$
which is uniformly bounded in $s \in [r_0, R_0]$ for fixed $\delta > 0$ (the integrand is $O(t)$ near $0$, bounded by $t/(\delta(t+r_0)^2)$, and $O(t^{-2})$ as $t \to \infty$). Since $|u|^2 \in L^1$, the term $|x|\,|u(x)|^2 (|x|^{-1} - |y|^{-1}) |x-y|^{-4}$ lies in $L^1(D_\delta)$, and by symmetry of $D_\delta$ so does $-|y|\,|u(y)|^2 (|x|^{-1} - |y|^{-1}) |x-y|^{-4}$, with the same integral. Since $|u(x) - u(y)|^2 |x-y|^{-4} \in L^1(\mathbb{R}^6)$ (by Lemma 2.2(4)), the term $|v(x)-v(y)|^2 (|x||y||x-y|^4)^{-1}$ is also in $L^1(D_\delta)$. Integrating over $D_\delta$ against $(2\pi^2 |x-y|^4)^{-1}$ and using Fubini and Lemma 3.1 yields
$$\frac{1}{2\pi^2} \iint_{D_\delta} \frac{|u(x) - u(y)|^2}{|x - y|^4}\,dx\,dy = \frac{1}{2\pi^2} \iint_{D_\delta} \frac{|v(x) - v(y)|^2}{|x - y|^4}\,\frac{dx}{|x|}\,\frac{dy}{|y|} + \int_{\mathbb{R}^3} |u(x)|^2 \kappa_\delta(|x|)\,dx,$$
where, for $s \in [r_0, R_0]$,
$$\kappa_\delta(s) := \frac{4}{\pi} \int_{t > 0,\,|t-s|>\delta} \frac{t}{(t - s)(t + s)^2}\,dt.$$
Using the partial-fraction identity
$$\frac{t}{(t - s)(t + s)^2} = \frac{1}{4s}\,\frac{1}{t - s} - \frac{1}{4s}\,\frac{1}{t + s} + \frac{1}{2}\,\frac{1}{(t + s)^2}, \tag{3.2}$$
integrating over $(0, s - \delta) \cup (s + \delta, R)$ for $R > s + \delta$, and letting $R \to \infty$ gives
$$\begin{aligned}
\int_{(0, s-\delta) \cup (s+\delta, R)} \frac{t\,dt}{(t-s)(t+s)^2}
&= \frac{1}{4s}\ln\frac{R - s}{s} - \frac{1}{4s}\left(\ln\frac{2s - \delta}{s} + \ln\frac{R + s}{2s + \delta}\right) \\
&\quad + \frac{1}{2s} - \frac{1}{2(2s - \delta)} + \frac{1}{2(2s + \delta)} - \frac{1}{2(R + s)} \\
&\xrightarrow{R \to \infty} \frac{1}{2s} + \frac{1}{4s}\ln\frac{2s + \delta}{2s - \delta} - \frac{\delta}{4s^2 - \delta^2}.
\end{aligned}$$
Thus $\kappa_\delta(s) \to \frac{2}{\pi s}$ uniformly on $[r_0, R_0]$ as $\delta \downarrow 0$. Since $\mathbb{R}^6 \setminus \bigcup_{\delta > 0} D_\delta = \{(x, y) : x = 0 \text{ or } y = 0 \text{ or } |x| = |y|\}$ has Lebesgue measure zero, letting $\delta \downarrow 0$ and applying monotone convergence to the two double integrals together with Lemma 2.2(4) yields (1).

(2) First observe that $C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ is dense in $\mathcal{Q}(|p|)$. Indeed, $C_c^\infty(\mathbb{R}^3)$ is dense in $\mathcal{Q}(|p|)$ by Lemma 2.1(1). Fix $\zeta \in C^\infty(\mathbb{R}^3)$ with $0 \le \zeta \le 1$, $\zeta = 0$ on $B_1$, and $\zeta = 1$ on $B_2^c$. For any $\phi \in C_c^\infty(\mathbb{R}^3)$ and $\varepsilon > 0$, set $\phi_\varepsilon(x) := \zeta(x/\varepsilon)\phi(x) \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$. Then $\|\phi - \phi_\varepsilon\|_2 \le \|\phi\|_\infty |B_{2\varepsilon}|^{1/2} = O(\varepsilon^{3/2})$ and
$$\|\nabla(\phi - \phi_\varepsilon)\|_2 \le \|\nabla\phi\|_{L^2(B_{2\varepsilon})} + \varepsilon^{-1}\|\nabla\zeta\|_\infty \|\phi\|_\infty |B_{2\varepsilon}|^{1/2} = O(\varepsilon^{1/2}) \to 0$$
as $\varepsilon \downarrow 0$, so $\phi_\varepsilon \to \phi$ in $H^1(\mathbb{R}^3) = \mathcal{Q}(H_0)$ and hence in $\mathcal{Q}(|p|)$.

Now let $u \in \mathcal{Q}(T)$ and $y \in \mathbb{R}^3$. By Lemma 2.2(4), $|u| \in \mathcal{Q}(|p|)$ and $t_0[|u|] \le t_A[u]$. Setting $w(x) := |u(x + y)|$, since $k_0(x, x', t)$ depends only on $x - x'$, the monotone-limit characterization in the proof of Lemma 2.2(4) together with Lemma 2.2(3) gives $w \in \mathcal{Q}(|p|)$ and $t_0[w] = t_0[|u|]$. Choose $w_n \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ with $\|w_n - w\|_{\mathcal{Q}(|p|)} \to 0$; passing to a subsequence, $w_n \to w$ a.e. By (1), $\frac{2}{\pi}\int |w_n(x)|^2 |x|^{-1}\,dx \le t_0[w_n]$. Fatou's lemma yields $\frac{2}{\pi}\int |w(x)|^2 |x|^{-1}\,dx \le \lim_{n\to\infty} t_0[w_n] = t_0[w] = t_0[|u|] \le t_A[u]$. $\square$

**Lemma 3.3 (Barta inequality on a ball with polynomial trial function).** *Let $e_0 > 0$ and let $P(s)$ be a real polynomial satisfying $P(s) \ge 0$ for all $s \in [0, 1]$. Define $\tilde w(s) := (1 - s)^2 P(s) = \sum_{k=0}^d c_k s^k$, and set $w(s) := e_0 + \tilde w(s)$ for $s \in [0, 1)$ and $w(s) := 0$ for $s \ge 1$.*
1. *For every $s \in (0, 1)$, the principal-value limit*
   $$(\mathcal{L}w)(s) := \frac{4s}{\pi} \lim_{\delta \downarrow 0} \int_{t > 0,\,|t - s| > \delta} \frac{(w(s) - w(t))\,t}{(s^2 - t^2)^2}\,dt$$
   *exists, and the convergence is uniform on every compact subinterval $[r_0, R_0] \subset (0, 1)$. Moreover,*
   $$\pi (\mathcal{L}w)(s) = \frac{2 e_0 s}{1 - s^2} + \frac{2 s (1 - s) P(s)}{1 + s} + 4 \sum_{k=0}^d c_k \bigl(s P_k(s)\bigr),$$
   *where $Q_k(s) := \mathrm{P.V.}\int_0^1 \frac{t^{k+1}}{s^2 - t^2}\,dt$ and $P_k(s) := \mathrm{P.V.}\int_0^1 \frac{(s^k - t^k) t}{(s^2 - t^2)^2}\,dt$ satisfy*
   $$\begin{aligned}
   Q_0(s) &= \ln s - \tfrac{1}{2}\ln(1 - s) - \tfrac{1}{2}\ln(1 + s), &
   Q_1(s) &= -1 + \tfrac{s}{2}\ln(1 + s) - \tfrac{s}{2}\ln(1 - s), \\
   Q_k(s) &= s^2 Q_{k-2}(s) - \tfrac{1}{k} \quad (k \ge 2), &
   s P_0(s) &= 0, \\
   s P_1(s) &= \tfrac{1}{4}\ln(1 + s) - \tfrac{1}{4}\ln(1 - s) - \tfrac{1}{2(1 + s)}, &
   s P_k(s) &= s^2 \bigl(s P_{k-2}(s)\bigr) + s Q_{k-2}(s) \quad (k \ge 2).
   \end{aligned}$$
   *Consequently, there exist real polynomials $A_{1m}, A_{1p}, A_s, R_{\mathrm{tot}}$ (with rational coefficients whenever $P \in \mathbb{Q}[s]$) such that $(1 - s) A_{1m}(s) = -\tilde w'(s)$, $A_{1p}(s) = \tilde w'(-s)$, $s A_s(s) = 2 \tilde w_{\mathrm{even}}'(s)$ (where $\tilde w_{\mathrm{even}}(s) := \sum_{k \text{ even}} c_k s^k$), and for all $s \in (0, 1)$,*
   $$\pi (\mathcal{L}w)(s) = \frac{2 e_0 s}{1 - s^2} + A_{1m}(s)(1 - s)\ln(1 - s) + A_{1p}(s)\ln(1 + s) + A_s(s)\, s\ln s + \frac{R_{\mathrm{tot}}(s)}{1 + s}. \tag{3.3}$$
   *In particular, $W_w(s) := (\mathcal{L}w)(s) / w(s)$ is continuous and bounded below on $(0, 1)$.*
2. *Let $b > 0$, $D > 0$, and $R \in \mathbb{R}^3$, and set $W_b(r) := b^{-1} W_w(r/b)$ for $r \in (0, b)$. For every (not necessarily radial, complex-valued) $f \in W^{1,\infty}_c(\mathbb{R}^3)$ with $\mathrm{supp}\,f \subset \overline{B_{bD}(R)}$, one has $W_b(|\cdot - R|/D)|f|^2 \in L^1(B_{bD}(R))$ and*
   $$t_A[f] \ge \int_{B_{bD}(R)} \left(\frac{2}{\pi |x - R|} + \frac{1}{D} W_b\!\left(\frac{|x - R|}{D}\right)\right) |f(x)|^2\,dx.$$

*Proof.* (1) Fix $[r_0, R_0] \subset (0, 1)$, let $\delta_0 := \frac{1}{2}\min\{r_0, 1 - R_0\} > 0$, and take $0 < \delta < \delta_0$. On $[0, 1)$, $w(s) - w(t) = \tilde w(s) - \tilde w(t)$, so $F(s, t) := \frac{\tilde w(s) - \tilde w(t)}{s - t} \frac{t}{(s + t)^2}$ extends to a $C^\infty$ function on $[r_0, R_0] \times [r_0/2, 1]$ (since $(\tilde w(s) - \tilde w(t))/(s - t)$ is a polynomial). Pairing $t = s - \tau$ and $t = s + \tau$ for $\tau \in (\delta, \delta_0)$ gives
$$\int_{\delta < |t - s| < \delta_0} \frac{(w(s) - w(t))\,t}{(s^2 - t^2)^2}\,dt = \int_\delta^{\delta_0} \frac{F(s, s - \tau) - F(s, s + \tau)}{\tau}\,d\tau.$$
By the mean value theorem, the integrand is bounded in modulus by $2\|\partial_t F\|_{L^\infty([r_0, R_0] \times [r_0/2, 1])}$ uniformly in $s \in [r_0, R_0]$ and $\tau \in (0, \delta_0)$. Since the remaining parts $(0, s - \delta_0)$, $(s + \delta_0, 1)$, and $(1, \infty)$ do not depend on $\delta$ and are integrable, the truncated integrals $(\mathcal{L}_\delta w)(s)$ converge uniformly on $[r_0, R_0]$ as $\delta \downarrow 0$.

For $t > 1$, $w(t) = 0$ and
$$\frac{4s}{\pi} w(s) \int_1^\infty \frac{t\,dt}{(t^2 - s^2)^2} = \frac{4s}{\pi} w(s) \cdot \frac{1}{2(1 - s^2)} = \frac{1}{\pi}\left(\frac{2 e_0 s}{1 - s^2} + \frac{2s(1 - s) P(s)}{1 + s}\right).$$
For $t \in (0, 1)$, expanding $w(s) - w(t) = \sum_{k=0}^d c_k (s^k - t^k)$ gives $\frac{4}{\pi}\sum_{k=0}^d c_k s P_k(s)$. Let us evaluate the base cases (with $\mathrm{P.V.}\int_0^1 := \lim_{\delta\downarrow 0} \int_{(0, s-\delta)\cup(s+\delta, 1)}$):
- Using $\frac{d}{dt}\bigl(-\frac{1}{2}\ln|s^2 - t^2|\bigr) = \frac{t}{s^2 - t^2}$,
  $$Q_0(s) = \lim_{\delta\downarrow 0}\left(\frac{1}{2}\ln(s^2) - \frac{1}{2}\ln(1 - s^2) + \frac{1}{2}\ln\frac{\delta(2s + \delta)}{\delta(2s - \delta)}\right) = \ln s - \frac{1}{2}\ln(1 - s) - \frac{1}{2}\ln(1 + s).$$
- Using $\frac{t^2}{s^2 - t^2} = -1 + \frac{s}{2}\bigl(\frac{1}{s - t} + \frac{1}{s + t}\bigr)$ and $\mathrm{P.V.}\int_0^1 \frac{dt}{s - t} = \ln\frac{s}{1 - s}$, $\int_0^1 \frac{dt}{s + t} = \ln\frac{1 + s}{s}$, we get $Q_1(s) = -1 + \frac{s}{2}\ln(1 + s) - \frac{s}{2}\ln(1 - s)$.
- For $k \ge 2$, $\frac{t^{k+1}}{s^2 - t^2} = s^2 \frac{t^{k-1}}{s^2 - t^2} - t^{k-1}$, giving $Q_k(s) = s^2 Q_{k-2}(s) - \frac{1}{k}$.
- Clearly $P_0(s) = 0$. For $P_1(s)$, $\frac{(s - t)t}{(s^2 - t^2)^2} = -\frac{t}{(t - s)(t + s)^2}$; integrating the negative of (3.2) over $(0, 1)$ gives
  $$P_1(s) = \frac{1}{4s}\left(\ln\frac{s}{1 - s} + \ln\frac{1 + s}{s}\right) + \left[\frac{1}{2(s + t)}\right]_0^1 = \frac{1}{4s}\ln\frac{1 + s}{1 - s} - \frac{1}{2s(1 + s)},$$
  so $s P_1(s) = \frac{1}{4}\ln(1 + s) - \frac{1}{4}\ln(1 - s) - \frac{1}{2(1 + s)}$.
- For $k \ge 2$, $s^k - t^k = s^2(s^{k-2} - t^{k-2}) + (s^2 - t^2) t^{k-2}$, so $\frac{(s^k - t^k)t}{(s^2 - t^2)^2} = s^2 \frac{(s^{k-2} - t^{k-2})t}{(s^2 - t^2)^2} + \frac{t^{k-1}}{s^2 - t^2}$, giving $s P_k(s) = s^2(s P_{k-2}(s)) + s Q_{k-2}(s)$.

By induction on $k \ge 0$, $Q_k(s) = -\frac{1}{2} s^k \ln(1 - s) + \frac{1}{2}(-1)^{k+1} s^k \ln(1 + s) + \mathbf{1}_{k\text{ even}} s^k \ln s + q_k(s)$ for a polynomial $q_k \in \mathbb{Q}[s]$, and
$$4 s P_k(s) = -k s^{k-1}\ln(1 - s) + k(-s)^{k-1}\ln(1 + s) + \mathbf{1}_{k\text{ even}}\, 2k s^{k-1}\ln s + \frac{p_k(s)}{1 + s}$$
for a polynomial $p_k \in \mathbb{Q}[s]$ (for $k = 0, 1$ this holds by inspection; for $k \ge 2$, $s^2(-(k-2)s^{k-3}) + 4s(-\frac{1}{2}s^{k-2}) = -k s^{k-1}$, $s^2(k-2)(-s)^{k-3} + 4s \cdot \frac{1}{2}(-1)^{k-1} s^{k-2} = k(-s)^{k-1}$, and for even $k$, $s^2(2(k-2)s^{k-3}) + 4s \cdot s^{k-2} = 2k s^{k-1}$, while $p_k(s) = s^2 p_{k-2}(s) + 4s(1+s) q_{k-2}(s)$). Summing against $c_k$ gives the logarithmic coefficients $-\tilde w'(s)$, $\tilde w'(-s)$, and $2\tilde w_{\mathrm{even}}'(s)$, and $R_{\mathrm{tot}}(s) := \sum_{k=0}^d c_k p_k(s) + 2s(1-s)P(s)$. Since $\tilde w(s) = (1-s)^2 P(s)$, we have $\tilde w'(1) = 0$, so $(1 - s)$ divides $-\tilde w'(s)$ in $\mathbb{R}[s]$ (and in $\mathbb{Q}[s]$ if $P \in \mathbb{Q}[s]$). Since $\tilde w_{\mathrm{even}}$ contains only even powers of $s$, $\tilde w_{\mathrm{even}}'(0) = 0$, so $s$ divides $2\tilde w_{\mathrm{even}}'(s)$. This gives (3.3).

With $0 \ln 0 := 0$, the last four terms of (3.3) extend continuously to $[0, 1]$, hence are bounded on $(0, 1)$ by some constant $C \ge 0$. Since $\frac{2 e_0 s}{1 - s^2} \ge 0$ and $w(s) \ge e_0 > 0$ on $(0, 1)$, $W_w$ is continuous on $(0, 1)$ and satisfies $W_w(s) \ge -C/(\pi e_0) =: -M_W$.

(2) First let $u \in C_c^\infty(B_1 \setminus \{0\})$, with $\mathrm{supp}\,u \subset \{r_0 \le |x| \le R_0\} \subset B_1 \setminus \{0\}$. Set $v(x) := |x| u(x)$, and define $\eta(x) := v(x)/w(|x|)$ for $x \in B_1$ and $\eta(x) := 0$ for $x \notin B_1$. Then $v(x) = w(|x|)\eta(x)$ for all $x \in \mathbb{R}^3$. On $D_\delta$ ($0 < \delta < \frac{1}{2}\min\{r_0, 1 - R_0\}$), apply (3.1) with $\alpha = w(|x|) \ge 0$, $\beta = w(|y|) \ge 0$, $a = \eta(x)$, $b = \eta(y)$, and drop $w(|x|)w(|y|)|\eta(x) - \eta(y)|^2 \ge 0$:
$$|v(x) - v(y)|^2 \ge \bigl(w(|x|) - w(|y|)\bigr)\bigl(w(|x|)|\eta(x)|^2 - w(|y|)|\eta(y)|^2\bigr).$$
Since $w$ is bounded on $[0, \infty)$, $\eta$ is supported in $\{r_0 \le |x| \le R_0\}$ and bounded, and $\int_{t>0, |t-s|>\delta} \frac{t}{(s^2-t^2)^2}\,dt$ is uniformly bounded for $s \in [r_0, R_0]$, both terms on the right (divided by $|x|\,|y|\,|x-y|^4$) belong to $L^1(D_\delta)$ and have equal integrals by symmetry of $D_\delta$. Note that for $x \in B_1 \setminus \{0\}$, $w(|x|)|\eta(x)|^2 |x|^{-1} = |x|\,|u(x)|^2 / w(|x|)$. Integrating over $D_\delta$ against $(2\pi^2 |x|\,|y|\,|x-y|^4)^{-1}$ and using Lemma 3.1 gives
$$t_0[u] - \frac{2}{\pi}\int_{B_1} \frac{|u(x)|^2}{|x|}\,dx \ge \frac{1}{2\pi^2}\iint_{D_\delta} \frac{|v(x) - v(y)|^2}{|x - y|^4}\,\frac{dx}{|x|}\,\frac{dy}{|y|} \ge \int_{B_1} \frac{(\mathcal{L}_\delta w)(|x|)}{w(|x|)}\,|u(x)|^2\,dx,$$
where the first inequality is Lemma 3.2(1). Letting $\delta \downarrow 0$ and using uniform convergence of $\mathcal{L}_\delta w \to \mathcal{L}w$ on $[r_0, R_0]$ and $w \ge e_0 > 0$ gives
$$t_0[u] - \frac{2}{\pi}\int_{B_1} \frac{|u(x)|^2}{|x|}\,dx \ge \int_{B_1} W_w(|x|)\,|u(x)|^2\,dx. \tag{3.4}$$

Next let $u \in W^{1,\infty}_c(\mathbb{R}^3)$ with $\mathrm{supp}\,u \subset \overline{B_1}$. Then $u \in H^1(\mathbb{R}^3)$. For $\theta > 1$, $u_\theta(x) := u(\theta x)$ has support in $\overline{B_{1/\theta}} \subset B_1$, and $u_\theta \to u$ in $H^1(\mathbb{R}^3)$ as $\theta \downarrow 1$ (by strong continuity of dilation on $L^2(\mathbb{R}^3)$ applied to $u$ and $\nabla u$). For fixed $\theta > 1$ and $0 < \varepsilon < \frac{1}{2}(1 - 1/\theta)$, mollification $u_\theta * \eta_\varepsilon \in C_c^\infty(B_1)$ converges to $u_\theta$ in $H^1(\mathbb{R}^3)$ as $\varepsilon \downarrow 0$. Multiplying by the origin cutoff $\zeta(\cdot/\delta)$ from the proof of Lemma 3.2(2) approximates $u_\theta * \eta_\varepsilon$ in $H^1(\mathbb{R}^3)$ by elements of $C_c^\infty(B_1 \setminus \{0\})$. Hence there exists a sequence $u_n \in C_c^\infty(B_1 \setminus \{0\})$ with $u_n \to u$ in $H^1(\mathbb{R}^3)$, therefore in $\mathcal{Q}(|p|)$ (by the proof of Lemma 2.1(1)), and, after passing to a subsequence, $u_n \to u$ a.e. By Lemma 3.2(2), $\||\cdot|^{-1/2}(u_n - u)\|_2^2 \le \frac{\pi}{2} t_0[u_n - u] \to 0$, so $\int_{B_1} |u_n|^2 |x|^{-1}\,dx \to \int_{B_1} |u|^2 |x|^{-1}\,dx$. Since $W_w + M_W \ge 0$ on $(0, 1)$, applying Fatou's lemma and (3.4) (noting $|\{0\}| = 0$) gives
$$\begin{aligned}
\int_{B_1} (W_w(|x|) + M_W)|u(x)|^2\,dx
&\le \liminf_{n\to\infty} \int_{B_1} (W_w(|x|) + M_W)|u_n(x)|^2\,dx \\
&\le \lim_{n\to\infty} \left(t_0[u_n] - \frac{2}{\pi}\int_{B_1} \frac{|u_n(x)|^2}{|x|}\,dx + M_W \|u_n\|_2^2\right) \\
&= t_0[u] - \frac{2}{\pi}\int_{B_1} \frac{|u(x)|^2}{|x|}\,dx + M_W \|u\|_2^2 < \infty.
\end{aligned}$$
Thus $W_w |u|^2 \in L^1(B_1)$, and subtracting $M_W \|u\|_2^2$ extends (3.4) to $u$.

Finally, let $f \in W^{1,\infty}_c(\mathbb{R}^3)$ with $\mathrm{supp}\,f \subset \overline{B_{bD}(R)}$, and set $L := bD$ and $u(y) := |f(R + Ly)|$. Since $||f(x)| - |f(x')|| \le |f(x) - f(x')|$, we have $u \in W^{1,\infty}_c(\mathbb{R}^3)$ with $\mathrm{supp}\,u \subset \overline{B_1}$. By Lemma 2.1(2) and Lemma 2.2(4), $f \in \mathcal{Q}(T)$ and $t_A[f] \ge t_0[|f|]$. Changing variables $x = R + Ly$ in Lemma 2.2(4) gives $t_0[|f|] = L^2 t_0[u]$, while $\int_{B_L(R)} |x-R|^{-1}|f(x)|^2\,dx = L^2 \int_{B_1} |y|^{-1}|u(y)|^2\,dy$ and $\int_{B_L(R)} L^{-1} W_w(|x-R|/L)|f(x)|^2\,dx = L^2 \int_{B_1} W_w(|y|)|u(y)|^2\,dy$. Applying (3.4) to $u$ and noting $L^{-1} W_w(|x-R|/L) = D^{-1} W_b(|x-R|/D)$ completes the proof. $\square$

---

## 4. Many-body form core, one-body density matrix, and reductions

Let $q \ge 1$ be an integer (we specialize to $q = 2$ in Section 8), $\mathcal{H}_1 := L^2(\mathbb{R}^3; \mathbb{C}^q)$, and $\mathcal{D}_1 := C_c^\infty(\mathbb{R}^3; \mathbb{C}^q)$. The operator $T = |p+A|$ acts on $\mathcal{H}_1$ componentwise in spin (still denoted $T$). For $N \ge 1$, let $T_j$ act as $T$ on the $j$-th tensor factor of $\mathcal{H}_1^{\otimes N}$ and as the identity on the others. On $\mathcal{H}_N = \bigwedge^N \mathcal{H}_1$, $T_N = \sum_{j=1}^N T_j$ has form domain $\mathcal{Q}(T_N) = \mathcal{H}_N \cap \bigcap_{j=1}^N \mathrm{dom}(T_j^{1/2})$, with Hilbert norm $\|\Psi\|_{\mathcal{Q}} := (\|\Psi\|^2 + \sum_{j=1}^N \|T_j^{1/2}\Psi\|^2)^{1/2}$. Let $\mathcal{D}_N := \bigwedge^N_{\mathrm{alg}} \mathcal{D}_1$ be the subspace of finite linear combinations of antisymmetrized elementary tensors of elements of $\mathcal{D}_1$.

**Lemma 4.1 (Many-body form core and continuity of $V_{N,K}$).** *For every $N \ge 1$, $\mathcal{D}_N$ is dense in $(\mathcal{Q}(T_N), \|\cdot\|_{\mathcal{Q}})$. Moreover, for every $\Psi \in \mathcal{Q}(T_N)$, every $1 \le i \le N$, and every $R \in \mathbb{R}^3$ (and, for the second inequality, every $1 \le i < j \le N$),*
$$\sum_{\sigma_1, \dots, \sigma_N = 1}^q \int_{(\mathbb{R}^3)^N} \frac{|\Psi|^2}{|x_i - R|}\,dx_1\cdots dx_N \le \frac{\pi}{2}\|T_i^{1/2}\Psi\|^2, \qquad \sum_{\sigma_1, \dots, \sigma_N = 1}^q \int_{(\mathbb{R}^3)^N} \frac{|\Psi|^2}{|x_i - x_j|}\,dx_1\cdots dx_N \le \frac{\pi}{2}\|T_i^{1/2}\Psi\|^2.$$
*Consequently, for every $K \ge 0$, distinct $R_1, \dots, R_K$, and $Z_1, \dots, Z_K \ge 0$, the quadratic form $h_{N,K}$ is finite and continuous on $(\mathcal{Q}(T_N), \|\cdot\|_{\mathcal{Q}})$.*

*Proof.* Extend $\|\cdot\|_{\mathcal{Q}}$ by the same formula to $\widetilde{\mathcal{Q}} := \bigcap_{j=1}^N \mathrm{dom}(T_j^{1/2}) \subset \mathcal{H}_1^{\otimes N}$. Let $\Psi \in \mathcal{Q}(T_N)$. For $M > 0$, set $P_M := \mathbf{1}_{[0, M]}(T)$ on $\mathcal{H}_1$ and $\Pi_M := P_M^{\otimes N}$ on $\mathcal{H}_1^{\otimes N}$. Since $P_M \to I$ strongly as $M \to \infty$, $\Pi_M \to I$ strongly, and $\Pi_M$ commutes with each $T_j^{1/2}$ and with all particle permutations. Thus $\Psi_M := \Pi_M \Psi \in \mathcal{H}_N \cap (\mathrm{Ran}\,P_M)^{\otimes N}$ satisfies $\|\Psi_M - \Psi\|_{\mathcal{Q}} \to 0$ as $M \to \infty$.

Fix $M > 0$. Since $\Psi_M \in (\mathrm{Ran}\,P_M)^{\otimes N}$, there exist finite linear combinations $\Phi_n$ of elementary tensors $\phi_1 \otimes \cdots \otimes \phi_N$ with $\phi_j \in \mathrm{Ran}\,P_M$ such that $\|\Phi_n - \Psi_M\| \to 0$. On $(\mathrm{Ran}\,P_M)^{\otimes N}$, $\|T_j^{1/2}\Phi\| \le M^{1/2}\|\Phi\|$, so $\|\Phi_n - \Psi_M\|_{\mathcal{Q}} \le (1 + NM)^{1/2}\|\Phi_n - \Psi_M\| \to 0$. Next, by Lemma 2.1(1) applied to each spin component, $\mathcal{D}_1$ is dense in $\mathcal{Q}(T) \subset \mathcal{H}_1$. Approximating each $\phi_l \in \mathrm{Ran}\,P_M \subset \mathcal{Q}(T)$ by $f_l \in \mathcal{D}_1$ in $\|\cdot\|_{\mathcal{Q}(T)}$ and telescoping
$$\phi_1 \otimes \cdots \otimes \phi_N - f_1 \otimes \cdots \otimes f_N = \sum_{l=1}^N f_1 \otimes \cdots \otimes f_{l-1} \otimes (\phi_l - f_l) \otimes \phi_{l+1} \otimes \cdots \otimes \phi_N,$$
we approximate each $\Phi_n$ in $\|\cdot\|_{\mathcal{Q}}$ by elements of $\mathcal{D}_1^{\otimes_{\mathrm{alg}} N}$ (using $\|a_1 \otimes \cdots \otimes a_N\|_{\mathcal{Q}} \le \sqrt{N+1}\prod_{l=1}^N \|a_l\|_{\mathcal{Q}(T)}$). Finally, the orthogonal antisymmetrization projection $\mathcal{A}_N = \frac{1}{N!}\sum_{\pi \in S_N} \operatorname{sgn}(\pi) U_\pi$ maps $\mathcal{D}_1^{\otimes_{\mathrm{alg}} N}$ onto $\mathcal{D}_N$, fixes $\Psi_M$, and satisfies $\|U_\pi \Phi\|_{\mathcal{Q}} = \|\Phi\|_{\mathcal{Q}}$ for every $\pi \in S_N$, hence $\|\mathcal{A}_N \Phi\|_{\mathcal{Q}} \le \|\Phi\|_{\mathcal{Q}}$. Thus $\mathcal{D}_N$ is dense in $(\mathcal{Q}(T_N), \|\cdot\|_{\mathcal{Q}})$.

For $\Phi \in \mathcal{D}_N$, holding all variables and spins except $x_i$ fixed gives a function in $C_c^\infty(\mathbb{R}^3) \subset \mathcal{Q}(T)$. Applying Lemma 3.2(2) in $x_i$ (with $y = R$ or $y = x_j$) and integrating/summing over the remaining variables yields both Coulomb inequalities for $\Phi$ (since $\|T_i^{1/2}\Phi\|^2$ equals the integral/sum of $t_A[\Phi(\cdots, \cdot, \cdots)]$ over the remaining variables, as checked by expanding $\Phi$ in an orthonormal basis of the finite-dimensional span of its $i$-th-slot orbitals). For general $\Psi \in \mathcal{Q}(T_N)$, choose $\Phi_n \in \mathcal{D}_N$ with $\|\Phi_n - \Psi\|_{\mathcal{Q}} \to 0$, pass to an a.e. convergent subsequence, and apply Fatou's lemma to obtain both inequalities for $\Psi$. For each $W \in \{|x_i - R_k|^{-1}, |x_i - x_j|^{-1}\}$, this says $\|W^{1/2}\Phi\| \le \sqrt{\pi/2}\,\|\Phi\|_{\mathcal{Q}}$ on $\mathcal{Q}(T_N)$, so $\bigl|\|W^{1/2}\Phi_n\| - \|W^{1/2}\Psi\|\bigr| \le \|W^{1/2}(\Phi_n - \Psi)\| \to 0$. Hence $h_{N,K}$ is finite and continuous on $(\mathcal{Q}(T_N), \|\cdot\|_{\mathcal{Q}})$. $\square$

**Lemma 4.2 (Spin-summed one-body density matrix).** *Let $N \ge 1$ and let $\Psi \in \mathcal{D}_N$ with $\|\Psi\| = 1$. Define the operator $\gamma$ on $L^2(\mathbb{R}^3)$ with integral kernel*
$$\gamma(x, y) := N \sum_{\sigma_1, \dots, \sigma_N = 1}^q \int_{(\mathbb{R}^3)^{N-1}} \Psi(x, \sigma_1; X')\,\overline{\Psi(y, \sigma_1; X')}\,dx_2\cdots dx_N,$$
*where $X' = (x_2, \sigma_2; \dots; x_N, \sigma_N)$ (for $N = 1$, there is no integral over $x_2, \dots, x_N$). Then $\gamma$ is self-adjoint, finite-rank, satisfies $0 \le \gamma \le q$, and admits a spectral decomposition $\gamma = \sum_{m=1}^r \lambda_m |u_m\rangle\langle u_m|$ with $r < \infty$, $\lambda_m > 0$, $\{u_m\}_{m=1}^r$ orthonormal in $L^2(\mathbb{R}^3)$, and $u_m \in C_c^\infty(\mathbb{R}^3)$. Moreover, setting $\rho(x) := \gamma(x, x) = \sum_{m=1}^r \lambda_m |u_m(x)|^2 \in C_c^\infty(\mathbb{R}^3)$, we have $\rho \ge 0$, $\int_{\mathbb{R}^3} \rho = N$, and*
$$t_{A,N}[\Psi] = \sum_{m=1}^r \lambda_m t_A[u_m].$$

*Proof.* Let $S \subset C_c^\infty(\mathbb{R}^3)$ be the finite-dimensional span of all scalar spin components of all one-particle orbitals occurring in a representation of $\Psi \in \mathcal{D}_N$. Clearly $\gamma$ is self-adjoint, $\mathrm{Ran}(\gamma) \subset S$, and for any $f \in L^2(\mathbb{R}^3)$,
$$\langle f, \gamma f \rangle = N \sum_{\sigma_1, \dots, \sigma_N = 1}^q \int_{(\mathbb{R}^3)^{N-1}} \left|\int_{\mathbb{R}^3} \overline{f(x)}\,\Psi(x, \sigma_1; X')\,dx\right|^2 dx_2\cdots dx_N \ge 0.$$
Hence $\gamma$ has finite-rank spectral decomposition $\gamma = \sum_{m=1}^r \lambda_m |u_m\rangle\langle u_m|$ with $\lambda_m > 0$ and $u_m = \lambda_m^{-1}\gamma u_m \in S \subset C_c^\infty(\mathbb{R}^3)$. Since both $\gamma(x, y)$ and $\sum_{m=1}^r \lambda_m u_m(x)\overline{u_m(y)}$ are continuous on $\mathbb{R}^6$ and represent the same operator, they agree everywhere; setting $y = x$ gives $\rho(x) = \sum_{m=1}^r \lambda_m |u_m(x)|^2 \in C_c^\infty(\mathbb{R}^3)$ and $\int \rho = N \|\Psi\|^2 = N$.

To prove $\gamma \le q$, let $f \in L^2(\mathbb{R}^3)$ with $\|f\|_2 = 1$. For each $\sigma \in \{1, \dots, q\}$, let $e_\sigma \in \mathcal{H}_1$ be the unit vector with $f$ in spin component $\sigma$ and $0$ elsewhere, let $P_\sigma^{(j)}$ be the orthogonal projection $|e_\sigma\rangle\langle e_\sigma|$ acting on the $j$-th factor, and set $Q_\sigma := \sum_{j=1}^N P_\sigma^{(j)}$. For $i \neq j$, let $U_{ij}$ swap the $i$-th and $j$-th coordinates (position and spin). Then $U_{ij} P_\sigma^{(i)} P_\sigma^{(j)} = P_\sigma^{(i)} P_\sigma^{(j)}$ (since $e_\sigma \otimes e_\sigma$ is symmetric), while $U_{ij} P_\sigma^{(i)} P_\sigma^{(j)} \Psi = P_\sigma^{(i)} P_\sigma^{(j)} U_{ij} \Psi = -P_\sigma^{(i)} P_\sigma^{(j)} \Psi$ by antisymmetry of $\Psi$. Hence $P_\sigma^{(i)} P_\sigma^{(j)} \Psi = 0$ for all $i \neq j$. Therefore
$$\|Q_\sigma \Psi\|^2 = \sum_{j=1}^N \|P_\sigma^{(j)} \Psi\|^2 + \sum_{i \neq j} \langle \Psi, P_\sigma^{(i)} P_\sigma^{(j)} \Psi \rangle = \langle \Psi, Q_\sigma \Psi \rangle \le \|\Psi\|\,\|Q_\sigma \Psi\| = \|Q_\sigma \Psi\|,$$
so $\|Q_\sigma \Psi\| \le 1$ and $\langle \Psi, Q_\sigma \Psi \rangle \le 1$. By antisymmetry of $\Psi$, $\langle \Psi, Q_\sigma \Psi \rangle = N \langle \Psi, P_\sigma^{(1)} \Psi \rangle$. Summing over $\sigma = 1, \dots, q$ gives $\langle f, \gamma f \rangle = \sum_{\sigma=1}^q N \langle \Psi, P_\sigma^{(1)} \Psi \rangle \le q$.

Finally, extend $\{u_1, \dots, u_r\}$ to an orthonormal basis $\{u_1, \dots, u_d\}$ of $S$ (setting $\lambda_a := 0$ for $r < a \le d$), and write $\Psi(x_1, \sigma_1; X') = \sum_{a=1}^d u_a(x_1) \Theta_a(\sigma_1; X')$. Then $N \langle \Theta_b, \Theta_a \rangle = \langle u_a, \gamma u_b \rangle = \lambda_a \delta_{ab}$. By antisymmetry,
$$t_{A,N}[\Psi] = N \|T_1^{1/2}\Psi\|^2 = N \sum_{a, b = 1}^d \langle T^{1/2} u_b, T^{1/2} u_a \rangle \langle \Theta_b, \Theta_a \rangle = \sum_{m=1}^r \lambda_m t_A[u_m]. \quad \square$$

**Lemma 4.3 (Reduction to $N \ge 1$, $K \ge 2$, equal critical charges, and $\Psi \in \mathcal{D}_N$).** *Fix $\alpha > 0$ and set $z := 2/(\pi\alpha)$. Suppose that $h_{N,K}[\Psi] \ge 0$ holds whenever $N \ge 1$, $K \ge 2$, $R_1, \dots, R_K \in \mathbb{R}^3$ are pairwise distinct, $Z_1 = \dots = Z_K = z$, and $\Psi \in \mathcal{D}_N$ satisfies $\|\Psi\| = 1$. Then $h_{N,K}[\Psi] \ge 0$ holds for all integers $N, K \ge 0$, all pairwise distinct $R_1, \dots, R_K$, all $Z_1, \dots, Z_K \in [0, z]$, and all $\Psi \in \mathcal{Q}(T_N)$.*

*Proof.* If $N = 0$, $V_{0,K} = \sum_{k<l} Z_k Z_l |R_k - R_l|^{-1} \ge 0$. Assume $N \ge 1$. By Lemma 4.1 (density of $\mathcal{D}_N$ and continuity of $h_{N,K}$) and homogeneity, it suffices to consider $\Psi \in \mathcal{D}_N$ with $\|\Psi\| = 1$. With $\Psi$ and $R_1, \dots, R_K$ fixed, $(Z_1, \dots, Z_K) \mapsto h_{N,K}[\Psi]$ is affine in each variable $Z_k \in [0, z]$ separately (since $V_{N,K}$ contains no $Z_k^2$ term). Therefore its minimum on $[0, z]^K$ is attained at a vertex in $\{0, z\}^K$. Dropping all indices $k$ with $Z_k = 0$ leaves $K' \in \{0, \dots, K\}$ pairwise distinct nuclei, each of charge $z$. If $K' = 0$, then $h_{N,0}[\Psi] = t_{A,N}[\Psi] + \alpha \sum_{i<j} \int |x_i - x_j|^{-1} |\Psi|^2 \ge 0$. If $K' = 1$ (say at $R_1$), dropping the nonnegative electron-electron repulsion and using Lemma 4.2 and Lemma 3.2(2) (with $\alpha z = 2/\pi$) gives
$$h_{N,1}[\Psi] \ge \sum_{m=1}^r \lambda_m \left(t_A[u_m] - \frac{2}{\pi}\int_{\mathbb{R}^3} \frac{|u_m(x)|^2}{|x - R_1|}\,dx\right) \ge 0.$$
If $K' \ge 2$, the hypothesis applies directly. $\square$

---

## 5. A magnetic relativistic kinetic Lieb–Thirring inequality

We adapt the low-momentum averaging method of Frank, Hundertmark, Jex, and Nam [4, Sec. 4 and Sec. 6] to $T = |p + A|$ by choosing a cutoff $f$ whose complement $1 - f$ is bounded by a Gaussian in $1/t$, so that $(1 - g(E/T))^2$ is dominated by a positive mixture of nonrelativistic magnetic heat operators $e^{-\tau H_A}$.

**Theorem 5.1 (Magnetic relativistic kinetic Lieb–Thirring inequality).** *Let $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$, $q > 0$, and $r_0 > 1$. Set $u_0 := \sqrt{2 \ln r_0}$,*
$$I(r_0) := r_0 \sqrt{2\pi}\,\operatorname{erfc}\!\left(\frac{u_0}{\sqrt{2}}\right) - r_0^2 \sqrt{\pi}\,\operatorname{erfc}(u_0),$$
$$J_\varphi := -\frac{20}{21} + \frac{2557}{4620}\sqrt{2} + \frac{9}{44}\ln(1 + \sqrt{2}), \qquad B := \frac{r_0^2 I(r_0)^3}{(2\pi)^{3/2}}\,J_\varphi,$$
*and*
$$K_{\mathrm{mag}} := \frac{9}{16 \cdot (52/35)}\,(16 B)^{-1/3} = \frac{315}{832}\,(16 B)^{-1/3}.$$
*Then $I(r_0) > 0$, $J_\varphi > 0$, and for every finite-rank operator $\gamma_0 = \sum_{j=1}^r \mu_j |v_j\rangle\langle v_j|$ on $L^2(\mathbb{R}^3)$ with $\mu_j > 0$, $v_j \in \mathcal{Q}(T)$ (not assumed orthonormal), and $0 \le \gamma_0 \le q$, setting $\rho_0(x) := \sum_{j=1}^r \mu_j |v_j(x)|^2$, one has*
$$\sum_{j=1}^r \mu_j t_A[v_j] \ge K_q \int_{\mathbb{R}^3} \rho_0(x)^{4/3}\,dx, \qquad K_q := K_{\mathrm{mag}}\, q^{-1/3}.$$

*Remark.* At $r_0 = 561/500$ and $q = 2$, `verify.py` certifies $K_{\mathrm{mag}} \ge 2.3838453655$, $K_{\mathrm{mag}}/K_{\mathrm{cl}} \ge 0.8154546589$ (dual ratio $L_0 / L_{\mathrm{cl}} = (K_{\mathrm{cl}}/K_{\mathrm{mag}})^3 \le 1.8441682679$), and $K_2 \ge 1.8920593205$. (Compare the non-magnetic bound $K_{3,1/2}/K_{\mathrm{cl}} \ge 0.826$ in [4, Theorem 2] and Daubechies's $0.558$ as quoted there.)

*Proof.* Replacing $\gamma_0$ by $\tilde\gamma := q^{-1}\gamma_0 = \sum_{j=1}^r \tilde\mu_j |v_j\rangle\langle v_j|$ ($\tilde\mu_j := \mu_j / q$), we have $0 \le \tilde\gamma \le 1$ and $\rho_{\tilde\gamma} := \sum_{j=1}^r \tilde\mu_j |v_j|^2 = q^{-1}\rho_0$. Since $q \cdot q^{-4/3} = q^{-1/3}$, it suffices to prove the case $q = 1$ for $\tilde\gamma$.

*Step 1 (The cutoff $f$ and its $L^2$ norm).* Define $f_1(t) := (1 - r_0 e^{-1/(2t^2)})_+$ for $t > 0$. Since $r_0 > 1$, $f_1(t) > 0$ if and only if $0 < t < 1/u_0$. Substituting $u = 1/t$ and integrating by parts (using $1 - r_0 e^{-u_0^2/2} = 0$ and $\lim_{u\to\infty} u^{-1}(1 - r_0 e^{-u^2/2})^2 = 0$),
$$\begin{aligned}
\int_0^\infty f_1(t)^2\,dt
&= \int_{u_0}^\infty \bigl(1 - r_0 e^{-u^2/2}\bigr)^2 \frac{du}{u^2}
= \int_{u_0}^\infty \frac{1}{u} \cdot 2\bigl(1 - r_0 e^{-u^2/2}\bigr) r_0 u e^{-u^2/2}\,du \\
&= 2 r_0 \int_{u_0}^\infty e^{-u^2/2}\,du - 2 r_0^2 \int_{u_0}^\infty e^{-u^2}\,du \\
&= r_0 \sqrt{2\pi}\,\operatorname{erfc}\!\left(\frac{u_0}{\sqrt{2}}\right) - r_0^2 \sqrt{\pi}\,\operatorname{erfc}(u_0) = I(r_0).
\end{aligned}$$
Since $f_1 > 0$ on $(0, 1/u_0)$, we have $I(r_0) > 0$. Set $c := I(r_0)^{-2} > 0$ and $f(t) := f_1(t/\sqrt{c}) = (1 - r_0 e^{-c/(2t^2)})_+$ for $t > 0$. Then $f$ is continuous on $(0, \infty)$, $0 \le f(t) \le 1$, $\int_0^\infty f(t)^2\,dt = \sqrt{c}\,I(r_0) = 1$, and for all $t > 0$,
$$0 \le 1 - f(t) \le r_0 e^{-c/(2t^2)} \tag{5.1}$$
(equality when $r_0 e^{-c/(2t^2)} \le 1$, and $1 - f(t) = 1 < r_0 e^{-c/(2t^2)}$ otherwise). Moreover, for every $\lambda > 0$, $\int_0^\infty f(s/\lambda)^2\,ds = \lambda \int_0^\infty f(t)^2\,dt = \lambda$.

*Step 2 (Kinetic representation and measurable representative).* By Lemma 2.2(6), $\ker T = \{0\}$, so every spectral measure of $T$ assigns mass $0$ to $\{0\}$. For each $s > 0$, $f(s/T)$ is therefore a well-defined bounded self-adjoint operator on $L^2(\mathbb{R}^3)$ with $\|f(s/T)\| \le 1$ (setting the symbol to $0$ at $\lambda = 0$). For each $j \in \{1, \dots, r\}$, the spectral theorem and Tonelli's theorem give
$$t_A[v_j] = \int_{(0, \infty)} \lambda\,d\mu_{v_j}^T(\lambda) = \int_0^\infty \int_{(0, \infty)} f(s/\lambda)^2\,d\mu_{v_j}^T(\lambda)\,ds = \int_0^\infty \|f(s/T) v_j\|_2^2\,ds.$$
Because $f$ is continuous and bounded on $(0, \infty)$, dominated convergence against $d\mu_{v_j}^T$ shows that $s \mapsto f(s/T) v_j$ is continuous from $(0, \infty)$ into $L^2(\mathbb{R}^3)$. Choosing a Borel representative of $f(k 2^{-n}/T) v_j$ for each integer $n, k \ge 1$, the step functions $w_j^{(n)}(s, x) := (f(2^{-n}\lceil 2^n s \rceil / T) v_j)(x)$ are jointly Borel measurable on $(0, \infty) \times \mathbb{R}^3$. For every integer $R \ge 1$, $\int_0^R \|w_j^{(n)}(s, \cdot) - f(s/T) v_j\|_2^2\,ds \to 0$ as $n \to \infty$ by dominated convergence (the integrand is bounded by $4\|v_j\|_2^2$). Hence $(w_j^{(n)})$ is Cauchy in $L^2((0, R) \times \mathbb{R}^3)$ for every $R \ge 1$. Extracting a diagonal subsequence converging a.e. on $(0, \infty) \times \mathbb{R}^3$ (and setting the limit to $0$ where it fails to exist), we obtain a jointly measurable function $w_j : (0, \infty) \times \mathbb{R}^3 \to \mathbb{C}$ such that $w_j(s, \cdot) = f(s/T) v_j$ in $L^2(\mathbb{R}^3)$ for a.e. $s > 0$. By Tonelli's theorem,
$$F(x) := \int_0^\infty \sum_{j=1}^r \tilde\mu_j |w_j(s, x)|^2\,ds$$
is measurable, nonnegative, belongs to $L^1(\mathbb{R}^3)$, and satisfies $\int_{\mathbb{R}^3} F(x)\,dx = \sum_{j=1}^r \tilde\mu_j t_A[v_j]$.

*Step 3 (Low-momentum averaging).* Define $\varphi(\sigma) := 2(1 - \sigma)^2(1 + 2\sigma) = 2 - 6\sigma^2 + 4\sigma^3$ for $\sigma \in (0, 1)$, and $\varphi(\sigma) := 0$ otherwise. Then $\varphi \ge 0$, $\int_0^1 \varphi(\sigma)\,d\sigma = 2 - 2 + 1 = 1$, and
$$\|\varphi\|_2^2 = \int_0^1 (4 - 24\sigma^2 + 16\sigma^3 + 36\sigma^4 - 48\sigma^5 + 16\sigma^6)\,d\sigma = 4 - 8 + 4 + \frac{36}{5} - 8 + \frac{16}{7} = \frac{52}{35}.$$
For $t > 0$, set $g(t) := \int_0^1 \varphi(\sigma) f(\sigma t)\,d\sigma \in [0, 1]$. Fix $E > 0$ and $\psi \in L^1(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)$. Writing $\psi = g(E/T)\psi + (1 - g(E/T))\psi$ and using the triangle inequality and $\|\tilde\gamma^{1/2}\| \le 1$ (since $0 \le \tilde\gamma \le 1$),
$$\langle \psi, \tilde\gamma \psi \rangle^{1/2} = \|\tilde\gamma^{1/2}\psi\|_2 \le \|\tilde\gamma^{1/2} g(E/T)\psi\|_2 + \|(1 - g(E/T))\psi\|_2. \tag{5.2}$$

For the first term on the right of (5.2), since $g(E/T)$ is self-adjoint,
$$\|\tilde\gamma^{1/2} g(E/T)\psi\|_2^2 = \langle g(E/T)\psi, \tilde\gamma g(E/T)\psi \rangle = \sum_{j=1}^r \tilde\mu_j |\langle \psi, g(E/T) v_j \rangle|^2.$$
By the spectral theorem and Fubini's theorem (as $\varphi \in L^1(0, 1)$, $0 \le f \le 1$, and $|\mu_{\psi, v_j}^T| < \infty$), substituting $s = \sigma E$,
$$\langle \psi, g(E/T) v_j \rangle = \int_0^1 \varphi(\sigma) \langle \psi, f(\sigma E / T) v_j \rangle\,d\sigma = \frac{1}{E}\int_0^E \varphi(s/E) \langle \psi, f(s/T) v_j \rangle\,ds.$$
By Cauchy–Schwarz in $s$ and $\int_0^E \varphi(s/E)^2\,ds = E \|\varphi\|_2^2$,
$$|\langle \psi, g(E/T) v_j \rangle|^2 \le \frac{\|\varphi\|_2^2}{E} \int_0^\infty |\langle \psi, w_j(s, \cdot) \rangle|^2\,ds. \tag{5.3}$$

For the second term on the right of (5.2), using $\int_0^1 \varphi = 1$ and (5.1), for every $\lambda > 0$,
$$0 \le 1 - g(E/\lambda) = \int_0^1 \varphi(\sigma)\bigl(1 - f(\sigma E/\lambda)\bigr)\,d\sigma \le r_0 \int_0^1 \varphi(\sigma) e^{-\frac{c\lambda^2}{2 E^2 \sigma^2}}\,d\sigma.$$
Squaring gives $(1 - g(E/\lambda))^2 \le r_0^2 \iint_{(0,1)^2} \varphi(\sigma)\varphi(\sigma') e^{-\tau(\sigma,\sigma')\lambda^2}\,d\sigma\,d\sigma'$, where $\tau(\sigma, \sigma') := \frac{c}{2 E^2}(\sigma^{-2} + \sigma'^{-2}) > 0$. Integrating against the nonnegative spectral measure $d\mu_\psi^T(\lambda)$ (supported on $(0, \infty)$), applying Tonelli's theorem, and noting $T^2 = H_A$, we obtain
$$\|(1 - g(E/T))\psi\|_2^2 \le r_0^2 \iint_{(0,1)^2} \varphi(\sigma)\varphi(\sigma') \langle \psi, e^{-\tau(\sigma,\sigma') H_A} \psi \rangle\,d\sigma\,d\sigma'.$$
By External Input (B) and the pointwise bound $(4\pi\tau)^{-3/2} e^{-|x-y|^2/(4\tau)} \le (4\pi\tau)^{-3/2}$,
$$\langle \psi, e^{-\tau H_A} \psi \rangle \le \langle |\psi|, e^{-\tau p^2} |\psi| \rangle \le (4\pi\tau)^{-3/2} \|\psi\|_1^2.$$
Since $(4\pi\tau(\sigma, \sigma'))^{-3/2} = (2\pi c)^{-3/2} E^3 (\sigma^{-2} + \sigma'^{-2})^{-3/2} = (2\pi)^{-3/2} I(r_0)^3 E^3 (\sigma^{-2} + \sigma'^{-2})^{-3/2}$, it follows that
$$\|(1 - g(E/T))\psi\|_2^2 \le \frac{r_0^2 I(r_0)^3}{(2\pi)^{3/2}} \widetilde J_\varphi\, E^3 \|\psi\|_1^2, \qquad \widetilde J_\varphi := \iint_{(0,1)^2} \varphi(\sigma)\varphi(\sigma') (\sigma^{-2} + \sigma'^{-2})^{-3/2}\,d\sigma\,d\sigma'. \tag{5.4}$$

*Step 4 (Exact evaluation of $\widetilde J_\varphi = J_\varphi$).* Clearly $\widetilde J_\varphi > 0$ since $\varphi > 0$ on $(0, 1)$. By symmetry of the integrand, $\widetilde J_\varphi = 2 \int_0^1 d\sigma \int_0^\sigma d\sigma' (\cdots)$. Substituting $\sigma' = u\sigma$ ($u \in (0, 1)$, $d\sigma' = \sigma\,du$) gives $(\sigma^{-2} + u^{-2}\sigma^{-2})^{-3/2}\sigma = \sigma^4 u^3 (1 + u^2)^{-3/2}$. Using $\varphi(\sigma) = 2 - 6\sigma^2 + 4\sigma^3$, we compute $\int_0^1 \sigma^4 \varphi(\sigma)\,d\sigma = \frac{2}{5} - \frac{6}{7} + \frac{1}{2} = \frac{3}{70}$, $\int_0^1 \sigma^6 \varphi(\sigma)\,d\sigma = \frac{2}{7} - \frac{2}{3} + \frac{2}{5} = \frac{2}{105}$, and $\int_0^1 \sigma^7 \varphi(\sigma)\,d\sigma = \frac{1}{4} - \frac{3}{5} + \frac{4}{11} = \frac{3}{220}$, so
$$\int_0^1 \sigma^4 \varphi(\sigma)\varphi(u\sigma)\,d\sigma = \frac{3}{35} - \frac{4}{35} u^2 + \frac{3}{55} u^3.$$
Direct differentiation (also verified in exact rational arithmetic in `verify.py`) yields the antiderivatives
$$\begin{aligned}
\frac{d}{du}\left[\frac{u^2 + 2}{\sqrt{1 + u^2}}\right] &= \frac{u^3}{(1 + u^2)^{3/2}}, \\
\frac{d}{du}\left[\frac{u^4 - 4u^2 - 8}{3\sqrt{1 + u^2}}\right] &= \frac{u^5}{(1 + u^2)^{3/2}}, \\
\frac{d}{du}\left[\frac{2u^5 - 5u^3 - 15u}{8\sqrt{1 + u^2}} + \frac{15}{8}\ln\bigl(u + \sqrt{1 + u^2}\bigr)\right] &= \frac{u^6}{(1 + u^2)^{3/2}}.
\end{aligned}$$
Evaluating from $u = 0$ to $u = 1$ gives $\frac{3}{2}\sqrt{2} - 2$, $-\frac{11}{6}\sqrt{2} + \frac{8}{3}$, and $-\frac{9}{8}\sqrt{2} + \frac{15}{8}\ln(1 + \sqrt{2})$, respectively. Hence
$$\begin{aligned}
\widetilde J_\varphi &= \frac{6}{35}\left(\frac{3}{2}\sqrt{2} - 2\right) - \frac{8}{35}\left(-\frac{11}{6}\sqrt{2} + \frac{8}{3}\right) + \frac{6}{55}\left(-\frac{9}{8}\sqrt{2} + \frac{15}{8}\ln(1 + \sqrt{2})\right) \\
&= -\frac{20}{21} + \frac{2557}{4620}\sqrt{2} + \frac{9}{44}\ln(1 + \sqrt{2}) = J_\varphi > 0.
\end{aligned}$$

*Step 5 (Pointwise limit and optimization over $E$).* For $x \in \mathbb{R}^3$ and $\delta > 0$, take $\psi = \psi_{x,\delta} := |B_\delta(x)|^{-1}\mathbf{1}_{B_\delta(x)} \in L^1 \cap L^2$, so $\|\psi_{x,\delta}\|_1 = 1$. By Cauchy–Schwarz, $|\langle \psi_{x,\delta}, w_j(s, \cdot) \rangle|^2 \le |B_\delta(x)|^{-1}\int_{B_\delta(x)} |w_j(s, y)|^2\,dy$. Inserting this into (5.3), multiplying by $\tilde\mu_j$, summing over $j$, and applying Tonelli's theorem gives
$$\|\tilde\gamma^{1/2} g(E/T)\psi_{x,\delta}\|_2^2 \le \frac{\|\varphi\|_2^2}{E} \cdot \frac{1}{|B_\delta(x)|}\int_{B_\delta(x)} F(y)\,dy.$$
Let $\Omega_0 \subset \mathbb{R}^3$ be the set of points $x$ that are simultaneously Lebesgue points of $F \in L^1(\mathbb{R}^3)$ and of each $v_1, \dots, v_r \in L^2(\mathbb{R}^3) \subset L^1_{\mathrm{loc}}(\mathbb{R}^3)$ (with $F(x) < \infty$). By the Lebesgue differentiation theorem, $|\mathbb{R}^3 \setminus \Omega_0| = 0$, and $\Omega_0$ does not depend on $E$. For every $x \in \Omega_0$, as $\delta \downarrow 0$, $\langle \psi_{x,\delta}, \tilde\gamma \psi_{x,\delta} \rangle = \sum_{j=1}^r \tilde\mu_j \bigl||B_\delta(x)|^{-1}\int_{B_\delta(x)} v_j(y)\,dy\bigr|^2 \to \rho_{\tilde\gamma}(x)$ and $|B_\delta(x)|^{-1}\int_{B_\delta(x)} F(y)\,dy \to F(x)$. Thus (5.2)–(5.4) yield, for every $x \in \Omega_0$ and every $E > 0$,
$$\rho_{\tilde\gamma}(x)^{1/2} \le E^{-1/2}\|\varphi\|_2 F(x)^{1/2} + B^{1/2} E^{3/2}.$$
If $\rho_{\tilde\gamma}(x) > 0$, choosing $E := (\rho_{\tilde\gamma}(x)/(16 B))^{1/3} > 0$ gives $B^{1/2} E^{3/2} = \frac{1}{4}\rho_{\tilde\gamma}(x)^{1/2}$, so $\frac{3}{4}\rho_{\tilde\gamma}(x)^{1/2} \le E^{-1/2}\|\varphi\|_2 F(x)^{1/2}$; squaring gives
$$F(x) \ge \frac{9}{16 \|\varphi\|_2^2}\, E\, \rho_{\tilde\gamma}(x) = K_{\mathrm{mag}}\, \rho_{\tilde\gamma}(x)^{4/3}.$$
The same inequality holds trivially when $\rho_{\tilde\gamma}(x) = 0$. Integrating over $x \in \mathbb{R}^3$ finishes the proof. $\square$

---

## 6. Electrostatics, hybrid Lieb–Oxford, and inner-ball balayage

Throughout Sections 6–8, let $K \ge 2$ and let $R_1, \dots, R_K \in \mathbb{R}^3$ be pairwise distinct. For each $k \in \{1, \dots, K\}$, define
$$D_k := \frac{1}{2}\min_{l \neq k} |R_k - R_l| > 0, \qquad B_k := B_{D_k}(R_k), \qquad \Gamma_k := \{x \in \mathbb{R}^3 : |x - R_k| < |x - R_l| \ \forall l \neq k\}.$$
(Note that [1, Sec. 5] contains a typographical omission of the factor $1/2$ in the definition of $D_k$; the definition above matches [2].) The open Voronoi cells $\Gamma_1, \dots, \Gamma_K$ are pairwise disjoint and convex, and $B_k \subset \Gamma_k$ (if $|x - R_k| < D_k$ and $l \neq k$, then $|x - R_l| \ge |R_k - R_l| - |x - R_k| > 2D_k - D_k = D_k > |x - R_k|$). In particular, the open balls $B_1, \dots, B_K$ are pairwise disjoint, so $\overline{B_l} \cap B_k = \emptyset$ for $l \neq k$. Moreover, $\mathbb{R}^3 \setminus \bigsqcup_{k=1}^K \Gamma_k$ is contained in the union of the $\binom{K}{2}$ perpendicular bisector planes $H_{kl} := \{x \in \mathbb{R}^3 : |x - R_k| = |x - R_l|\}$ ($k < l$), hence has Lebesgue measure zero.

**Lemma 6.1 (Newton's theorem and positivity of $D$).**
1. *For $r > 0$ and $x \in \mathbb{R}^3$, $\frac{1}{4\pi r^2}\int_{\partial B_r} |x - y|^{-1}\,d\sigma_{\partial B_r}(y) = \min\{|x|^{-1}, r^{-1}\}$.*
2. *For the uniform probability density $\mathcal{B}_R(x_0; y) := |B_R|^{-1}\mathbf{1}_{B_R(x_0)}(y)$ ($R > 0$, $x_0 \in \mathbb{R}^3$), its Coulomb potential $V_{\mathcal{B}_R(x_0)}(x) := \int |x - y|^{-1}\mathcal{B}_R(x_0; y)\,dy$ equals $R^{-1}\bigl(\frac{3}{2} - \frac{|x - x_0|^2}{2 R^2}\bigr)$ for $|x - x_0| \le R$ and $|x - x_0|^{-1}$ for $|x - x_0| \ge R$. Moreover, $D(\mathcal{B}_R(x_0), \mathcal{B}_R(x_0)) = \frac{3}{5R}$.*
3. *If $\nu_1, \nu_2$ are Borel probability measures that are radially symmetric about $x_1, x_2 \in \mathbb{R}^3$, respectively, then $2 D(\nu_1, \nu_2) \le |x_1 - x_2|^{-1}$ (with $|0|^{-1} = +\infty$).*
4. *Let $\mu, \nu$ be finite signed Borel measures on $\mathbb{R}^3$ whose total-variation potentials are bounded everywhere on $\mathbb{R}^3$, i.e., $\sup_{x \in \mathbb{R}^3} (|\mu| * |\cdot|^{-1})(x) < \infty$ and $\sup_{x \in \mathbb{R}^3} (|\nu| * |\cdot|^{-1})(x) < \infty$ (or, for $D(\mu, \mu) \ge 0$ alone, $D(|\mu|, |\mu|) < \infty$). Then $D(\mu, \mu) \ge 0$ and $D(\mu, \nu)^2 \le D(\mu, \mu) D(\nu, \nu)$.*
5. *If $f \in C_c^\infty(\mathbb{R}^3)$ is real-valued and $u_f := f * |\cdot|^{-1}$, then $u_f \in C^\infty(\mathbb{R}^3)$, $-\Delta u_f = 4\pi f$, $|u_f(x)| = O(|x|^{-1})$ and $|\nabla u_f(x)| = O(|x|^{-2})$ as $|x| \to \infty$, and $D(f, f) = \frac{1}{8\pi}\int_{\mathbb{R}^3} |\nabla u_f|^2\,dx$.*

*Proof.* (1) For $x = 0$ both sides equal $r^{-1}$. For $\rho = |x| > 0$, rotating $x$ to $(0, 0, \rho)$ gives
$$\frac{1}{2}\int_{-1}^1 \frac{dt}{\sqrt{\rho^2 + r^2 - 2\rho r t}} = \frac{(\rho + r) - |\rho - r|}{2\rho r} = \frac{\min\{\rho, r\}}{\rho r} = \min\{\rho^{-1}, r^{-1}\}.$$

(2) By translation and scaling, take $x_0 = 0, R = 1$, and $\rho = |x|$. By (1) and Tonelli, $V_{\mathcal{B}_1}(x) = 3\int_0^1 r^2 \min\{\rho^{-1}, r^{-1}\}\,dr$, which equals $\rho^{-1}$ for $\rho \ge 1$ and $3\bigl(\frac{\rho^2}{3} + \frac{1 - \rho^2}{2}\bigr) = \frac{3}{2} - \frac{\rho^2}{2}$ for $\rho \le 1$. Then $D(\mathcal{B}_1, \mathcal{B}_1) = \frac{1}{2} \cdot 3\int_0^1 \rho^2(\frac{3}{2} - \frac{\rho^2}{2})\,d\rho = \frac{3}{2}(\frac{1}{2} - \frac{1}{10}) = \frac{3}{5}$, and scaling gives $\frac{3}{5R}$.

(3) If $\nu_1$ is radially symmetric about $x_1$, averaging over $SO(3)$ (with normalized Haar measure) and applying (1) (and noting $\min\{|z|^{-1}, r^{-1}\} \le |z|^{-1}$, also valid at $r = 0$) gives $\int |y - z|^{-1}\,d\nu_1(y) \le |x_1 - z|^{-1}$ for all $z \in \mathbb{R}^3$. Integrating against $d\nu_2(z)$ and applying the same bound to $\nu_2$ gives $2 D(\nu_1, \nu_2) \le |x_1 - x_2|^{-1}$.

(4) Suppose $D(|\mu|, |\mu|) < \infty$ (which holds whenever $S_\mu := \sup_{x \in \mathbb{R}^3} (|\mu| * |\cdot|^{-1})(x) < \infty$, since $2D(|\mu|, |\mu|) \le S_\mu |\mu|(\mathbb{R}^3) < \infty$). For every $z \in \mathbb{R}^3 \setminus \{0\}$, substituting $u = \sqrt{s}|z|$ gives $|z|^{-1} = \pi^{-1/2}\int_0^\infty e^{-s|z|^2} s^{-1/2}\,ds$, and for each $s > 0$, $e^{-s|z|^2} = (4\pi s)^{-3/2}\int_{\mathbb{R}^3} e^{-|\xi|^2/(4s) + i\xi\cdot z}\,d\xi$. Note $(|\mu|\otimes|\mu|)(\{x = y\}) = 0$ since $D(|\mu|, |\mu|) < \infty$. Since $\int_0^\infty s^{-1/2} \iint e^{-s|x-y|^2}\,d|\mu|(x)\,d|\mu|(y)\,ds = 2\sqrt{\pi}\,D(|\mu|, |\mu|) < \infty$ and $|\mu|(\mathbb{R}^3) < \infty$, two applications of Fubini's theorem give
$$D(\mu, \mu) = \frac{1}{2\sqrt{\pi}}\int_0^\infty s^{-1/2}(4\pi s)^{-3/2}\left(\int_{\mathbb{R}^3} e^{-|\xi|^2/(4s)} \left|\int_{\mathbb{R}^3} e^{i\xi\cdot x}\,d\mu(x)\right|^2 d\xi\right) ds \ge 0.$$
When $\sup_{\mathbb{R}^3}(|\mu| * |\cdot|^{-1}) < \infty$ and $\sup_{\mathbb{R}^3}(|\nu| * |\cdot|^{-1}) < \infty$, the same holds for $\mu - \lambda\nu$ for every $\lambda \in \mathbb{R}$ (and $\iint |x-y|^{-1}\,d|\mu|(x)\,d|\nu|(y) < \infty$), so $0 \le D(\mu - \lambda\nu, \mu - \lambda\nu) = D(\mu, \mu) - 2\lambda D(\mu, \nu) + \lambda^2 D(\nu, \nu)$, whose discriminant gives $D(\mu, \nu)^2 \le D(\mu, \mu) D(\nu, \nu)$.

(5) Writing $u_f(x) = \int f(x - y)|y|^{-1}\,dy$ gives $u_f \in C^\infty(\mathbb{R}^3)$ and $-\Delta u_f = 4\pi f$. For $|x|$ larger than twice the radius of a ball containing $\mathrm{supp}\,f$, differentiating $u_f(x) = \int f(y)|x - y|^{-1}\,dy$ under the integral sign yields $|u_f(x)| = O(|x|^{-1})$ and $|\nabla u_f(x)| = O(|x|^{-2})$. Integrating by parts on $B_R$ (containing $\mathrm{supp}\,f$) gives $D(f, f) = -\frac{1}{8\pi}\int_{B_R} u_f \Delta u_f = \frac{1}{8\pi}\int_{B_R} |\nabla u_f|^2 - \frac{1}{8\pi}\int_{\partial B_R} u_f \partial_r u_f\,d\sigma$; the boundary term is $O(R^{-1}) \to 0$ as $R \to \infty$. $\square$

**Lemma 6.2 (Hybrid Lieb–Oxford inequality; adapting [5, Sec. 2 and Remark 3]).** *Fix $r_s \in (0, 1)$, $\tau \in (0, 1)$, and $t_{\mathrm{LO}} > 0$. Set $\Omega_{\mathrm{in}} := \bigsqcup_{k=1}^K B_{r_s D_k}(R_k)$ and $\Omega_{\mathrm{out}} := \mathbb{R}^3 \setminus \Omega_{\mathrm{in}}$. For $x \in B_{r_s D_k}(R_k)$, define $\rho_x := \tau(D_k - |x - R_k|)$ and $\sigma_x(y) := \mathcal{B}_{\rho_x}(x; y)$. Let $N \ge 1$, let $\Psi \in \mathcal{D}_N$ with $\|\Psi\| = 1$, and let $\rho \in C_c^\infty(\mathbb{R}^3)$ be its one-particle density from Lemma 4.2. Define*
$$\bar\sigma_k(y) := \int_{B_{r_s D_k}(R_k)} \rho(x)\,\sigma_x(y)\,dx, \qquad \bar\sigma := \sum_{k=1}^K \bar\sigma_k, \qquad \rho_{\mathrm{out}} := \rho\,\mathbf{1}_{\Omega_{\mathrm{out}}}, \qquad \tilde\rho := \rho_{\mathrm{out}} + \bar\sigma.$$
*Then each $\bar\sigma_k$ is nonnegative, bounded, Borel measurable, and supported in $\overline{B_{\kappa D_k}(R_k)} \subset B_k$ where $\kappa := \tau + (1 - \tau) r_s < 1$; in particular $\tilde\rho \in L^\infty_c(\mathbb{R}^3)$. Moreover, setting*
$$I_0 := \frac{\pi(59 - 25\sqrt{5})}{5}, \qquad C_D := \frac{3}{5}\,t_{\mathrm{LO}}, \qquad C_I := \frac{I_0}{t_{\mathrm{LO}}^2},$$
*we have*
$$\sum_{\sigma_1, \dots, \sigma_N = 1}^q \int_{(\mathbb{R}^3)^N} \sum_{1 \le i < j \le N} \frac{|\Psi|^2}{|x_i - x_j|}\,dx_1\cdots dx_N \ge D(\tilde\rho, \tilde\rho) - \sum_{k=1}^K \int_{B_{r_s D_k}(R_k)} \frac{3}{5\rho_x}\,\rho(x)\,dx - C_D \int_{\mathbb{R}^3} \rho_{\mathrm{out}}\,\tilde\rho^{1/3}\,dx - C_I \int_{\mathbb{R}^3} \tilde\rho^{4/3}\,dx.$$

*Proof.* For $x \in B_{r_s D_k}(R_k)$, we have $\rho_x \ge \tau(1 - r_s) D_k > 0$, and for every $y \in \overline{B_{\rho_x}(x)}$,
$$|y - R_k| \le |x - R_k| + \tau(D_k - |x - R_k|) = \tau D_k + (1 - \tau)|x - R_k| \le \kappa D_k < D_k.$$
Since $(x, y) \mapsto \sigma_x(y)$ is Borel measurable (as $x \mapsto \rho_x$ is continuous) and bounded by $|B_{\tau(1-r_s)D_k}|^{-1}$, $\bar\sigma_k$ is nonnegative, Borel measurable, bounded by $N |B_{\tau(1-r_s)D_k}|^{-1}$, and vanishes outside $\overline{B_{\kappa D_k}(R_k)}$. Thus $\tilde\rho \in L^\infty_c(\mathbb{R}^3)$, so $\sup_{x \in \mathbb{R}^3}(\tilde\rho * |\cdot|^{-1})(x) < \infty$ (for any $f \in L^\infty_c$ and every $x \in \mathbb{R}^3$, $\int |f(y)||x-y|^{-1}\,dy \le \|f\|_\infty \int_{B_1} |z|^{-1}\,dz + \|f\|_1 < \infty$).

Let $d\mathbb{P}(x_1, \dots, x_N) := \sum_{\sigma_1,\dots,\sigma_N} |\Psi(x_1,\sigma_1;\dots;x_N,\sigma_N)|^2\,dx_1\cdots dx_N$. This is a symmetric Borel probability measure on $(\mathbb{R}^3)^N$ whose one-particle marginal is $N^{-1}\rho(x)\,dx$. Let $\mathcal{G} \subset (\mathbb{R}^3)^N$ be the set of tuples $(x_1, \dots, x_N)$ with pairwise distinct entries such that $\tilde\rho(x_j) > 0$ whenever $x_j \in \Omega_{\mathrm{out}}$. Since $\{x_i = x_j\}$ has Lebesgue measure zero and $\mathbb{P}(x_j \in \Omega_{\mathrm{out}}, \tilde\rho(x_j) = 0) \le N^{-1}\int_{\Omega_{\mathrm{out}} \cap \{\rho = 0\}} \rho(x)\,dx = 0$ (as $\tilde\rho \ge \rho_{\mathrm{out}}$), we have $\mathbb{P}(\mathcal{G}) = 1$.

For every $x \in \mathbb{R}^3$ with $\tilde\rho(x) > 0$, define $r(x) := (t_{\mathrm{LO}}\tilde\rho(x)^{1/3})^{-1} \in (0, \infty)$ and $\mu_x(y) := \mathcal{B}_{r(x)}(x; y)$. Given $(x_1, \dots, x_N) \in \mathcal{G}$, set $\nu_{x_j} := \sigma_{x_j}$ if $x_j \in \Omega_{\mathrm{in}}$ and $\nu_{x_j} := \mu_{x_j}$ if $x_j \in \Omega_{\mathrm{out}}$. Each $\nu_{x_j}$ lies in $L^\infty_c(\mathbb{R}^3)$, so Lemma 6.1(3) and (4) (applied to $\sum_{j=1}^N \nu_{x_j} - \tilde\rho$) give
$$\begin{aligned}
\sum_{1 \le i < j \le N} \frac{1}{|x_i - x_j|}
&\ge 2\sum_{1 \le i < j \le N} D(\nu_{x_i}, \nu_{x_j})
= D\!\left(\sum_{j=1}^N \nu_{x_j}, \sum_{j=1}^N \nu_{x_j}\right) - \sum_{j=1}^N D(\nu_{x_j}, \nu_{x_j}) \\
&\ge -D(\tilde\rho, \tilde\rho) + 2\sum_{j=1}^N D(\nu_{x_j}, \tilde\rho) - \sum_{j=1}^N D(\nu_{x_j}, \nu_{x_j}).
\end{aligned}$$
By Lemma 6.1(2), $D(\sigma_x, \sigma_x) = \frac{3}{5\rho_x}$ on $\Omega_{\mathrm{in}}$ (bounded) and $D(\mu_x, \mu_x) = \frac{3}{5 r(x)} = C_D \tilde\rho(x)^{1/3}$ on $\Omega_{\mathrm{out}} \cap \{\tilde\rho > 0\}$ (bounded since $\tilde\rho \in L^\infty_c$). Also $0 \le 2 D(\nu_x, \tilde\rho) \le \sup_{\mathbb{R}^3}(\tilde\rho * |\cdot|^{-1}) < \infty$, and $x \mapsto 2 D(\nu_x, \tilde\rho)$ is Borel measurable (by Tonelli, since $x \mapsto r(x)$ is Borel on $\{\tilde\rho > 0\}$). Integrating against $\mathbb{P}$ and using symmetry of $\mathbb{P}$ and $\int_{\Omega_{\mathrm{in}}} \rho(x) \cdot 2 D(\sigma_x, \tilde\rho)\,dx = 2 D(\bar\sigma, \tilde\rho)$ (Tonelli), we obtain
$$\begin{aligned}
\mathbb{E}\!\left[\sum_{i < j} \frac{1}{|x_i - x_j|}\right]
&\ge -D(\tilde\rho, \tilde\rho) + 2 D(\bar\sigma, \tilde\rho) + \int_{\Omega_{\mathrm{out}} \cap \{\tilde\rho > 0\}} \rho_{\mathrm{out}}(x) \cdot 2 D(\mu_x, \tilde\rho)\,dx \\
&\quad - \sum_{k=1}^K \int_{B_{r_s D_k}(R_k)} \frac{3}{5\rho_x}\,\rho(x)\,dx - C_D \int_{\mathbb{R}^3} \rho_{\mathrm{out}}\,\tilde\rho^{1/3}\,dx.
\end{aligned}$$
Since $2 D(\tilde\rho, \tilde\rho) = 2 D(\bar\sigma, \tilde\rho) + 2 D(\rho_{\mathrm{out}}, \tilde\rho)$ and $\rho_{\mathrm{out}} = 0$ where $\tilde\rho = 0$, the first three terms equal $D(\tilde\rho, \tilde\rho) - \mathcal{R}$, where
$$\mathcal{R} := \int_{\Omega_{\mathrm{out}} \cap \{\tilde\rho > 0\}} \int_{\mathbb{R}^3} \rho_{\mathrm{out}}(x)\,\tilde\rho(y)\left(\frac{1}{|x - y|} - V_{\mu_x}(y)\right) dy\,dx.$$
By Lemma 6.1(2), $|x - y|^{-1} - V_{\mu_x}(y) \ge 0$ for all $x \neq y$. Since $0 \le \rho_{\mathrm{out}} \le \tilde\rho$ everywhere,
$$\mathcal{R} \le \iint_{\{\tilde\rho(x) > 0,\,\tilde\rho(y) > 0,\,x \neq y\}} \tilde\rho(x)\,\tilde\rho(y)\left(\frac{1}{|x - y|} - V_{\mu_x}(y)\right) dy\,dx.$$
For $x \neq y$, set $a := t_{\mathrm{LO}}\tilde\rho(x)^{1/3}|x - y|$ and $b := t_{\mathrm{LO}}\tilde\rho(y)^{1/3}|x - y|$. By Lemma 6.1(2), when $a > 0$, $V_{\mu_x}(y) = |x - y|^{-1} a V_{\mathcal{B}_1}(a e_1)$, so the integrand equals $t_{\mathrm{LO}}^{-6} |x - y|^{-7} b^3 \chi(a)$, where
$$\chi(a) := \begin{cases} a^3\bigl(1 - \frac{3}{2} a + \frac{1}{2} a^3\bigr), & 0 \le a \le 1, \\ 0, & a > 1. \end{cases}$$
On $(0, 1)$, $\chi'(a) = 3a^2(1 - 2a + a^3) = 3a^2(1 - a)(1 - a - a^2)$, which is positive on $(0, a_*)$ and negative on $(a_*, 1)$ where $a_* := \frac{\sqrt{5} - 1}{2} \in (0, 1)$ satisfies $a_*^2 = 1 - a_*$. Therefore $\zeta(a) := \chi(\min\{a, a_*\})$ is nonnegative, continuous, and nondecreasing on $[0, \infty)$, and satisfies $\chi(a) \le \zeta(a)$ for all $a \ge 0$. For all $a, b \ge 0$, $(a^3 - b^3)(\zeta(a) - \zeta(b)) \ge 0$, so
$$b^3 \chi(a) + a^3 \chi(b) \le b^3 \zeta(a) + a^3 \zeta(b) \le a^3 \zeta(a) + b^3 \zeta(b).$$
Symmetrizing the double integral in $(x, y)$ and applying Tonelli's theorem (with the substitution $z = t_{\mathrm{LO}}\tilde\rho(x)^{1/3}(y - x)$ for each fixed $x$ with $\tilde\rho(x) > 0$) gives
$$\begin{aligned}
\mathcal{R} &\le \frac{1}{2 t_{\mathrm{LO}}^6} \iint_{x \neq y} \frac{b^3\chi(a) + a^3\chi(b)}{|x - y|^7}\,dx\,dy
\le \frac{1}{t_{\mathrm{LO}}^6} \int_{\{\tilde\rho > 0\}} \left(\int_{y \neq x} \frac{a^3 \zeta(a)}{|x - y|^7}\,dy\right) dx \\
&= \frac{1}{t_{\mathrm{LO}}^2}\left(\int_{\mathbb{R}^3} \frac{\zeta(|z|)}{|z|^4}\,dz\right) \int_{\mathbb{R}^3} \tilde\rho(x)^{4/3}\,dx.
\end{aligned}$$
Finally, in spherical coordinates,
$$\begin{aligned}
\int_{\mathbb{R}^3} \frac{\zeta(|z|)}{|z|^4}\,dz
&= 4\pi \left(\int_0^{a_*} \left(a - \frac{3}{2}a^2 + \frac{1}{2}a^4\right) da + \chi(a_*)\int_{a_*}^\infty \frac{da}{a^2}\right) \\
&= 4\pi \left(\frac{3}{2} a_*^2 - 2 a_*^3 + \frac{3}{5} a_*^5\right).
\end{aligned}$$
Using $a_*^2 = 1 - a_*$, we get $a_*^3 = 2a_* - 1$, $a_*^4 = 2 - 3a_*$, and $a_*^5 = 5a_* - 3$, so $\frac{3}{2}a_*^2 - 2a_*^3 + \frac{3}{5}a_*^5 = \frac{17}{10} - \frac{5}{2}a_* = \frac{59 - 25\sqrt{5}}{20}$, and multiplying by $4\pi$ gives $I_0$. $\square$

Next, for $z > 0$, define $U := z^2 \sum_{1 \le k < l \le K} |R_k - R_l|^{-1}$, $g_k(x) := z |x - R_k|^{-1}$, $W(x) := \sum_{l=1}^K g_l(x)$, $\Phi_k(x) := \sum_{l \neq k} g_l(x)$, and
$$\Phi(x) := \begin{cases} W(x) - z \bigl(\min_{1 \le k \le K} |x - R_k|\bigr)^{-1}, & x \notin \{R_1, \dots, R_K\}, \\ \Phi_k(R_k), & x = R_k. \end{cases}$$
Also set
$$S_k := \int_{\Gamma_k^c} \frac{dx}{|x - R_k|^4} \in (0, \infty), \qquad k = 1, \dots, K$$
(finite because $B_k \subset \Gamma_k$, so $S_k \le \int_{B_k^c} |x - R_k|^{-4}\,dx = 4\pi / D_k$).

**Lemma 6.3 (Exact Voronoi electrostatic identity and lower bound).** *The function $\Phi$ is continuous on $\mathbb{R}^3$, equals $\Phi_k$ on $\overline{\Gamma_k}$ for each $k$, and satisfies*
$$U - \frac{1}{8\pi}\sum_{k=1}^K \int_{\Gamma_k} |\nabla \Phi_k(x)|^2\,dx = \frac{z^2}{8\pi}\sum_{k=1}^K S_k. \tag{6.1}$$
*Moreover, for every finite nonnegative compactly supported Borel measure $\eta'$ on $\mathbb{R}^3$ with $D(\eta', \eta') < \infty$,*
$$D(\eta', \eta') - \int_{\mathbb{R}^3} \Phi\,d\eta' + U \ge \frac{z^2}{8\pi}\sum_{k=1}^K S_k. \tag{6.2}$$

*Proof.* For $x \in \overline{\Gamma_k}$, $\min_j |x - R_j| = |x - R_k|$, so $\Phi(x) = \Phi_k(x)$; moreover, for every $l \neq k$, $|x - R_l| \ge \frac{1}{2}|R_k - R_l| \ge D_k > 0$ (since $|R_k - R_l| \le |x - R_k| + |x - R_l| \le 2|x - R_l|$). Hence $\Phi_k$ is $C^\infty$ and harmonic on an open neighborhood of $\overline{\Gamma_k}$. Since $\{\overline{\Gamma_k}\}_{k=1}^K$ is a finite closed cover of $\mathbb{R}^3$, $\Phi$ is continuous on $\mathbb{R}^3$. For $|x| > 2\max_j |R_j|$, $|\Phi_k(x)|, |W(x)|, |g_k(x)| = O(|x|^{-1})$ and $|\nabla \Phi_k(x)|, |\nabla W(x)|, |\nabla g_k(x)| = O(|x|^{-2})$, so $\nabla \Phi_k \in L^2(\Gamma_k)$.

Fix $R > 2\max_j (|R_j| + D_j) + 1$ and $0 < \varepsilon < \frac{1}{2}\min_j D_j$. Let $\Omega_{R,\varepsilon} := B_R \setminus \bigcup_{j=1}^K \overline{B_\varepsilon(R_j)}$ and $\Omega_{k,R,\varepsilon} := \Gamma_k \cap \Omega_{R,\varepsilon} = (\Gamma_k \cap B_R) \setminus \overline{B_\varepsilon(R_k)}$ (since $\overline{B_\varepsilon(R_j)} \subset B_j \subset \Gamma_j$ is disjoint from $\Gamma_k$ for $j \neq k$). Each $\Gamma_k \cap B_R$ is a bounded open convex set containing $B_k$, hence a bounded Lipschitz domain, and $\overline{B_\varepsilon(R_k)} \subset B_k$, so $\Omega_{k,R,\varepsilon}$ is a bounded Lipschitz domain with $\partial\Omega_{k,R,\varepsilon} = \partial(\Gamma_k \cap B_R) \sqcup \partial B_\varepsilon(R_k)$.

Set $F_{kl} := \overline{\Gamma_k} \cap \overline{\Gamma_l} \subset H_{kl}$ for $k \neq l$. Every point of $\partial(\Gamma_k \cap B_R)$ belongs to $(\overline{\Gamma_k} \cap \partial B_R) \cup \bigcup_{l \neq k} (F_{kl} \cap B_R)$. For distinct $l, m \neq k$, $H_{kl} \neq H_{km}$ (reflecting $R_k$ across $H_{kl}$ gives $R_l \neq R_m$), so $H_{kl} \cap H_{km}$ is empty or a line (two-dimensional surface measure zero); likewise $H_{kl} \cap \partial B_R$ is contained in a circle (surface measure zero). At every point of $(F_{kl} \cap B_R) \setminus \bigcup_{m \notin \{k, l\}} H_{km}$, we have $|x - R_k| = |x - R_l| < |x - R_m|$ for all $m \notin \{k, l\}$, so the outward unit normal to $\Gamma_k \cap B_R$ is $n_{kl} := (R_l - R_k)/|R_l - R_k| = -n_{lk}$ (since $\Gamma_k$ satisfies $2x \cdot (R_l - R_k) < |R_l|^2 - |R_k|^2$).

We compute $I_{R,\varepsilon} := \int_{\Omega_{R,\varepsilon}} |\nabla W|^2\,dx - \sum_{k=1}^K \int_{\Omega_{k,R,\varepsilon}} |\nabla g_k|^2\,dx$ in two ways.

*First way.* Expanding $|\nabla W|^2 = \sum_k |\nabla g_k|^2 + 2\sum_{k < l} \nabla g_k \cdot \nabla g_l$ gives
$$I_{R,\varepsilon} = \sum_{k=1}^K \int_{\Omega_{R,\varepsilon} \setminus \Gamma_k} |\nabla g_k|^2\,dx + 2\sum_{1 \le k < l \le K} \int_{\Omega_{R,\varepsilon}} \nabla g_k \cdot \nabla g_l\,dx.$$
For $k \neq l$, $\Delta g_k = 0$ on $\Omega_{R,\varepsilon}$, so $\nabla g_k \cdot \nabla g_l = \operatorname{div}(g_l \nabla g_k)$. By the divergence theorem, with $n_j(x) = -(x - R_j)/\varepsilon$ the outward normal to $\Omega_{R,\varepsilon}$ on $\partial B_\varepsilon(R_j)$,
$$\int_{\Omega_{R,\varepsilon}} \nabla g_k \cdot \nabla g_l\,dx = \int_{\partial B_R} g_l \frac{\partial g_k}{\partial r}\,d\sigma + \sum_{j=1}^K \int_{\partial B_\varepsilon(R_j)} g_l (\nabla g_k \cdot n_j)\,d\sigma.$$
The $\partial B_R$ integral is $O(R^{-1})$ (independent of $\varepsilon$). For $j = k$, $\nabla g_k \cdot n_k = z/\varepsilon^2$, so Lemma 6.1(1) (as $|R_k - R_l| > \varepsilon$) yields $\frac{z}{\varepsilon^2} \cdot 4\pi \varepsilon^2 \frac{z}{|R_k - R_l|} = \frac{4\pi z^2}{|R_k - R_l|}$. For $j = l$, $|g_l| = z/\varepsilon$ and $|\nabla g_k| \le z/D_l^2$ on $\partial B_\varepsilon(R_l)$, giving $O(\varepsilon)$. For $j \notin \{k, l\}$, $|g_l|\,|\nabla g_k| \le z^2/D_j^3$, giving $O(\varepsilon^2)$. Summing over $k < l$ gives
$$I_{R,\varepsilon} = \sum_{k=1}^K \int_{\Omega_{R,\varepsilon} \setminus \Gamma_k} \frac{z^2}{|x - R_k|^4}\,dx + 8\pi U + O(\varepsilon) + O(R^{-1}).$$

*Second way.* Since $\Omega_{R,\varepsilon} = \bigsqcup_{k=1}^K \Omega_{k,R,\varepsilon}$ up to a null set and $g_k = W - \Phi_k$, we have $|\nabla W|^2 - |\nabla g_k|^2 = 2\nabla \Phi_k \cdot \nabla W - |\nabla \Phi_k|^2$ on $\Omega_{k,R,\varepsilon}$. Because $\Delta W = 0$ on $\Omega_{k,R,\varepsilon}$, $\nabla \Phi_k \cdot \nabla W = \operatorname{div}(\Phi_k \nabla W)$, and the divergence theorem gives
$$\sum_{k=1}^K \int_{\Omega_{k,R,\varepsilon}} \nabla \Phi_k \cdot \nabla W\,dx = \sum_{k=1}^K \int_{\partial(\Gamma_k \cap B_R)} \Phi_k (\nabla W \cdot n_k)\,d\sigma + \sum_{k=1}^K \int_{\partial B_\varepsilon(R_k)} \Phi_k \bigl(\nabla(g_k + \Phi_k) \cdot n_k\bigr)\,d\sigma.$$
On each shared face $F_{kl} \cap B_R$, $\Phi_k = \Phi_l$, $\nabla W$ is smooth, and $n_{kl} = -n_{lk}$, so all interior face integrals cancel in pairs. The $\Gamma_k \cap \partial B_R$ integrals are $O(R^{-1})$ (independent of $\varepsilon$). On $\partial B_\varepsilon(R_k)$, $\Phi_k (\nabla \Phi_k \cdot n_k)$ is bounded, contributing $O(\varepsilon^2)$, while $\nabla g_k \cdot n_k = z/\varepsilon^2$ and Lemma 6.1(1) gives $\int_{\partial B_\varepsilon(R_k)} \Phi_k \frac{z}{\varepsilon^2}\,d\sigma = 4\pi z \Phi_k(R_k)$. Since $\sum_{k=1}^K 4\pi z \Phi_k(R_k) = 8\pi U$, we get
$$I_{R,\varepsilon} = 16\pi U - \sum_{k=1}^K \int_{\Omega_{k,R,\varepsilon}} |\nabla \Phi_k|^2\,dx + O(\varepsilon^2) + O(R^{-1}).$$
Equating the two expressions for $I_{R,\varepsilon}$, letting $\varepsilon \downarrow 0$ at fixed $R$ (by monotone convergence), and then letting $R \to \infty$ (by monotone convergence), we obtain $z^2 \sum_k S_k + 8\pi U = 16\pi U - \sum_k \int_{\Gamma_k} |\nabla \Phi_k|^2\,dx$. Dividing by $8\pi$ gives (6.1).

To prove (6.2), let $\chi \in C_c^\infty(B_1)$ be a nonnegative radial function with $\int \chi = 1$, set $\chi_\varepsilon(x) := \varepsilon^{-3}\chi(x/\varepsilon)$, and let $f_\varepsilon := \eta' * \chi_\varepsilon \in C_c^\infty(\mathbb{R}^3)$ (real-valued, nonnegative). Since $\chi_\varepsilon(\cdot - x)$ is a radial probability density centered at $x$ and $\eta' \ge 0$, Tonelli's theorem and Lemma 6.1(3) give
$$D(f_\varepsilon, f_\varepsilon) = \frac{1}{2}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} 2 D\bigl(\chi_\varepsilon(\cdot - x), \chi_\varepsilon(\cdot - y)\bigr)\,d\eta'(x)\,d\eta'(y) \le D(\eta', \eta').$$
Let $u_\varepsilon := f_\varepsilon * |\cdot|^{-1}$. By Lemma 6.1(5) and the divergence theorem on each $\Gamma_k \cap B_R$ (with $R$ large enough that $\mathrm{supp}\,f_\varepsilon \subset B_R$),
$$\int_{\mathbb{R}^3} \Phi f_\varepsilon\,dx = -\frac{1}{4\pi}\sum_{k=1}^K \int_{\Gamma_k \cap B_R} \Phi_k \Delta u_\varepsilon\,dx = \frac{1}{4\pi}\sum_{k=1}^K \int_{\Gamma_k \cap B_R} \nabla \Phi_k \cdot \nabla u_\varepsilon\,dx - \frac{1}{4\pi}\sum_{k=1}^K \int_{\partial(\Gamma_k \cap B_R)} \Phi_k (\nabla u_\varepsilon \cdot n_k)\,d\sigma.$$
Again the shared-face integrals cancel since $\Phi_k = \Phi_l$ and $u_\varepsilon \in C^\infty$, and the $\partial B_R$ integrals are $O(R^{-1}) \to 0$. Letting $R \to \infty$ (as $\nabla \Phi_k, \nabla u_\varepsilon \in L^2$) and using $D(f_\varepsilon, f_\varepsilon) = \frac{1}{8\pi}\int |\nabla u_\varepsilon|^2$ gives
$$D(\eta', \eta') - \int_{\mathbb{R}^3} \Phi f_\varepsilon\,dx + \frac{1}{8\pi}\sum_{k=1}^K \int_{\Gamma_k} |\nabla \Phi_k|^2\,dx \ge \frac{1}{8\pi}\sum_{k=1}^K \int_{\Gamma_k} |\nabla u_\varepsilon - \nabla \Phi_k|^2\,dx \ge 0.$$
Since $\Phi$ is continuous and $\mathrm{supp}\,\eta'$ is compact, $\Phi * \chi_\varepsilon \to \Phi$ uniformly on $\mathrm{supp}\,\eta'$ as $\varepsilon \downarrow 0$, so $\int \Phi f_\varepsilon\,dx = \int (\Phi * \chi_\varepsilon)\,d\eta' \to \int \Phi\,d\eta'$. Letting $\varepsilon \downarrow 0$ and combining with (6.1) yields (6.2). $\square$

**Lemma 6.4 (Inner-ball balayage and Green's-function bound).** *Let $\tilde\rho \in L^\infty_c(\mathbb{R}^3)$ be nonnegative. For each $k = 1, \dots, K$, set $Q_k := \int_{B_k} \bigl(1 - |y - R_k|^2 / D_k^2\bigr)\tilde\rho(y)\,dy$. Then*
$$D(\tilde\rho, \tilde\rho) - \int_{\mathbb{R}^3} \Phi \tilde\rho\,dx + U \ge \frac{z^2}{8\pi}\sum_{k=1}^K S_k + \sum_{k=1}^K \frac{5}{8 D_k}\, Q_k^2.$$

*Proof.* Fix $\delta \in (0, 1/2)$. For each $k$, set $g_{k,\delta} := \tilde\rho\,\mathbf{1}_{B_{(1-\delta)D_k}(R_k)} \in L^\infty_c(B_k)$ and define the nonnegative Borel measure $\zeta_{k,\delta}$ on $\partial B_k$ by
$$d\zeta_{k,\delta}(w) := \left(\int_{B_k} P_k(y, w)\, g_{k,\delta}(y)\,dy\right) d\sigma_{\partial B_k}(w), \qquad P_k(y, w) := \frac{D_k^2 - |y - R_k|^2}{4\pi D_k |y - w|^3}.$$
Since $|y - w| \ge \delta D_k$ on $\mathrm{supp}\,g_{k,\delta} \times \partial B_k$, the density of $\zeta_{k,\delta}$ with respect to $\sigma_{\partial B_k}$ is bounded (and nonnegative). By Lemma 6.1(1), $(\sigma_{\partial B_k} * |\cdot|^{-1})(x) \le 4\pi D_k$ for every $x \in \mathbb{R}^3$, so $\zeta_{k,\delta}$ is a finite nonnegative Borel measure whose Coulomb potential is bounded everywhere on $\mathbb{R}^3$.

For every $y \in B_k$, consider $h_y(x) := \int_{\partial B_k} P_k(y, w) |x - w|^{-1}\,d\sigma_{\partial B_k}(w)$:
- If $x \in \mathbb{R}^3 \setminus \overline{B_k}$, then $y \mapsto |x - y|^{-1}$ is harmonic in $B_k$ and continuous on $\overline{B_k}$, so the Poisson integral formula gives $h_y(x) = |x - y|^{-1}$.
- If $x \in \partial B_k$, put $x_n := R_k + t_n(x - R_k)$ with $t_n = 1 + 1/n > 1$. Writing $\hat x = (x - R_k)/D_k, \hat w = (w - R_k)/D_k \in S^2$, we have $|t_n \hat x - \hat w|^2 = (t_n - 1)^2 + t_n |\hat x - \hat w|^2 \ge |\hat x - \hat w|^2$, so $|x_n - w|^{-1} \le |x - w|^{-1} \in L^1(\partial B_k, d\sigma_{\partial B_k})$. Since $P_k(y, \cdot)$ is bounded on $\partial B_k$, dominated convergence gives $h_y(x) = \lim_{n\to\infty} h_y(x_n) = |x - y|^{-1}$.
- If $x = R_k$, then $h_y(R_k) = D_k^{-1} \int_{\partial B_k} P_k(y, w)\,d\sigma_{\partial B_k}(w) = D_k^{-1} < |R_k - y|^{-1}$.
- If $x \in B_k \setminus \{R_k\}$, set $r := |x - R_k| \in (0, D_k)$ and $x^* := R_k + (D_k^2 / r^2)(x - R_k) \in \mathbb{R}^3 \setminus \overline{B_k}$. For $w \in \partial B_k$, expanding the squares gives $|x^* - w|^2 = (D_k^2 / r^2)|x - w|^2$, so $h_y(x) = (D_k / r) h_y(x^*) = (D_k / r)|x^* - y|^{-1}$. Moreover,
  $$\frac{r^2}{D_k^2}|x^* - y|^2 - |x - y|^2 = D_k^2 + \frac{r^2 |y - R_k|^2}{D_k^2} - r^2 - |y - R_k|^2 = \frac{(D_k^2 - r^2)(D_k^2 - |y - R_k|^2)}{D_k^2} > 0,$$
  so $h_y(x) \le |x - y|^{-1}$ (with $|0|^{-1} = +\infty$).

Set $\delta_k := g_{k,\delta} - \zeta_{k,\delta}$ and $u_k(x) := (\delta_k * |\cdot|^{-1})(x)$. Since $\sup_{\mathbb{R}^3}(|\delta_k| * |\cdot|^{-1}) < \infty$, Tonelli's theorem gives $u_k(x) = \int_{B_k} g_{k,\delta}(y)(|x - y|^{-1} - h_y(x))\,dy$, hence $u_k(x) = 0$ for all $x \in B_k^c$ (including $\partial B_k$) and $u_k(x) \ge 0$ for all $x \in B_k$. Furthermore, since $\overline{B_k} \subset \overline{\Gamma_k}$ and $R_l \notin \overline{B_k}$ for $l \neq k$,
$$\int_{\mathbb{R}^3} \Phi\,d\delta_k = z \sum_{l \neq k} \int_{\mathbb{R}^3} |R_l - x|^{-1}\,d\delta_k(x) = z \sum_{l \neq k} u_k(R_l) = 0.$$

Now define $\eta' := \tilde\rho - \sum_{k=1}^K \delta_k = \tilde\rho\,\mathbf{1}_{\mathbb{R}^3 \setminus \bigcup_k B_{(1-\delta)D_k}(R_k)} + \sum_{k=1}^K \zeta_{k,\delta}$. Then $\eta'$ is a finite nonnegative compactly supported Borel measure with bounded Coulomb potential (hence $D(\eta', \eta') < \infty$). For $k \neq l$, $\mathrm{supp}\,\delta_l \subset \overline{B_l} \subset B_k^c$, so $D(\delta_k, \delta_l) = \frac{1}{2}\int u_k\,d\delta_l = 0$. Since $u_k \ge 0$ on $\mathbb{R}^3$ and $\eta' \ge 0$, $D(\eta', \delta_k) = \frac{1}{2}\int u_k\,d\eta' \ge 0$. Thus
$$D(\tilde\rho, \tilde\rho) = D(\eta', \eta') + 2\sum_{k=1}^K D(\eta', \delta_k) + \sum_{k=1}^K D(\delta_k, \delta_k) \ge D(\eta', \eta') + \sum_{k=1}^K D(\delta_k, \delta_k),$$
and $\int \Phi \tilde\rho\,dx = \int \Phi\,d\eta'$.

To bound $D(\delta_k, \delta_k)$ from below, introduce the finite signed Borel measure
$$dm_k(y) := \frac{1}{4\pi D_k^2}\,\mathbf{1}_{B_k}(y)\,dy - \frac{1}{12\pi D_k}\,d\sigma_{\partial B_k}(y).$$
Both its positive and negative parts have total mass $D_k / 3$ and bounded Coulomb potentials. By Lemma 6.1(1)–(2), for $r = |x - R_k|$, the potential $v_k(x) := (m_k * |\cdot|^{-1})(x)$ equals $\frac{1}{3}\bigl(\frac{3}{2} - \frac{r^2}{2 D_k^2}\bigr) - \frac{1}{3} = \frac{1}{6}(1 - r^2/D_k^2)$ for $r \le D_k$, and $\frac{D_k}{3r} - \frac{D_k}{3r} = 0$ for $r \ge D_k$; that is, $v_k(x) = \frac{1}{6}(1 - |x - R_k|^2/D_k^2)_+$. Since $v_k = 0$ on $\partial B_k$,
$$D(m_k, m_k) = \frac{1}{2}\int v_k\,dm_k = \frac{1}{8\pi D_k^2}\int_0^{D_k} \frac{1}{6}\left(1 - \frac{r^2}{D_k^2}\right) 4\pi r^2\,dr = \frac{D_k}{12}\left(\frac{1}{3} - \frac{1}{5}\right) = \frac{D_k}{90},$$
and $D(\delta_k, m_k) = \frac{1}{2}\int v_k\,d\delta_k = \frac{1}{12} Q_{k,\delta}$, where $Q_{k,\delta} := \int_{B_{(1-\delta)D_k}(R_k)} (1 - |y - R_k|^2/D_k^2)\tilde\rho(y)\,dy$. By Lemma 6.1(4),
$$D(\delta_k, \delta_k) \ge \frac{D(\delta_k, m_k)^2}{D(m_k, m_k)} = \frac{Q_{k,\delta}^2 / 144}{D_k / 90} = \frac{5}{8 D_k}\,Q_{k,\delta}^2.$$
Combining with Lemma 6.3 applied to $\eta'$ gives $D(\tilde\rho, \tilde\rho) - \int \Phi\tilde\rho + U \ge \frac{z^2}{8\pi}\sum_k S_k + \sum_k \frac{5}{8 D_k} Q_{k,\delta}^2$. Letting $\delta \downarrow 0$, monotone convergence gives $Q_{k,\delta} \uparrow Q_k$. $\square$

**Proposition 6.5 (Combined electrostatic lower bound).** *In the setting of Lemma 6.2, let $\alpha > 0$, $z = 2/(\pi\alpha)$, $Z_1 = \dots = Z_K = z$, $\xi \in (0, 1)$, $\tilde\lambda \ge 0$, and $C_{\mathrm{ext}} := C_D + C_I$. Suppose $A_u, A_v > 0$ satisfy $A_v \ge C_I$ and*
$$g_{\mathrm{LO}}(s) := A_u s^{4/3} + A_v (1 - s)^{4/3} - C_D s - C_I \ge 0 \qquad \forall s \in [0, 1]. \tag{6.3}$$
*For $r \in [0, 1)$, define $b_G(r) := 1 - r^2 - \frac{3}{5}\tau^2(1 - r)^2 > 0$, $\hat a(r)^2 := A_v^{3/2}\bigl(\frac{4\pi}{3}\tau^3(1 - r)^3\bigr)^{-1/2}$, $y_\xi := \frac{2}{3}\bigl(\frac{15}{8}(1 - \xi)\bigr)^{-1/2}$, and*
$$V_{\mathrm{LO},\alpha}(r) := \begin{cases} \alpha\left(\dfrac{3}{5\tau(1 - r)} + y_\xi\,\dfrac{\hat a(r)^2}{b_G(r)}\right) - \tilde\lambda\, b_G(r), & 0 \le r < r_s, \\[8pt] -\tilde\lambda (1 - r^2), & r_s \le r < 1. \end{cases}$$
*Then*
$$\begin{aligned}
\alpha \sum_{\sigma_1,\dots,\sigma_N=1}^q \int_{(\mathbb{R}^3)^N} V_{N,K}\,|\Psi|^2\,dx_1\cdots dx_N
&\ge \sum_{k=1}^K \left(\frac{1}{2\pi^3 \alpha}\,S_k - \frac{2\tilde\lambda^2}{5\xi\alpha D_k}\right) - \sum_{k=1}^K \int_{\Gamma_k} \frac{2}{\pi |x - R_k|}\,\rho(x)\,dx \\
&\quad - \sum_{k=1}^K \int_{B_k} \frac{1}{D_k} V_{\mathrm{LO},\alpha}\!\left(\frac{|x - R_k|}{D_k}\right) \rho(x)\,dx \\
&\quad - \alpha A_u \sum_{k=1}^K \int_{B_k \setminus B_{r_s D_k}(R_k)} \rho(x)^{4/3}\,dx - \alpha C_{\mathrm{ext}} \int_{\mathbb{R}^3 \setminus \bigcup_{k=1}^K B_k} \rho(x)^{4/3}\,dx.
\end{aligned}$$

*Proof.* First note that for $r \in [0, 1)$, $b_G(r) = (1 - r)\bigl(1 + r - \frac{3}{5}\tau^2(1 - r)\bigr) > 0$ since $\frac{3}{5}\tau^2 < \frac{3}{5} < 1$. By definition of $\Phi$, on each $\Gamma_k$ we have $W(x) = \Phi(x) + z |x - R_k|^{-1}$. Since $\mathbb{R}^3 \setminus \bigsqcup_k \Gamma_k$ is a null set, the electron-nucleus energy equals $-\int \Phi\rho\,dx - \sum_k \int_{\Gamma_k} z |x - R_k|^{-1}\rho(x)\,dx$. For every $x \in B_{r_s D_k}(R_k)$, $\mathrm{supp}\,\sigma_x \subset B_k \subset \Gamma_k$, where $\Phi = \Phi_k = z\sum_{l\neq k} |\cdot - R_l|^{-1}$; since $|R_l - x| > D_k > \rho_x$ for $l \neq k$, Lemma 6.1(2) yields $\int \Phi(y)\sigma_x(y)\,dy = \Phi(x)$. By Tonelli's theorem, $\int \Phi\bar\sigma_k = \int_{B_{r_s D_k}(R_k)} \Phi\rho$, hence $\int \Phi\tilde\rho = \int \Phi\rho$.

Next, for all $u, v \ge 0$, (6.3) implies $C_D u(u + v)^{1/3} + C_I(u + v)^{4/3} \le A_u u^{4/3} + A_v v^{4/3}$ (trivial if $u + v = 0$; otherwise set $s = u/(u+v) \in [0, 1]$ and multiply $g_{\mathrm{LO}}(s) \ge 0$ by $(u+v)^{4/3}$). Since the balls $B_k$ are pairwise disjoint and $\mathrm{supp}\,\bar\sigma_k \subset B_k$:
- on $B_{r_s D_k}(R_k)$, $\rho_{\mathrm{out}} = 0$ and $\tilde\rho = \bar\sigma_k$, so $C_I \tilde\rho^{4/3} \le A_v \bar\sigma_k^{4/3}$ (as $C_I \le A_v$);
- on $B_k \setminus B_{r_s D_k}(R_k)$, applying the $(u, v)$ bound with $u = \rho$, $v = \bar\sigma_k$ gives $A_u \rho^{4/3} + A_v \bar\sigma_k^{4/3}$;
- on $\mathbb{R}^3 \setminus \bigcup_k B_k$, $\bar\sigma = 0$ and $\tilde\rho = \rho_{\mathrm{out}} = \rho$, giving $C_{\mathrm{ext}}\rho^{4/3}$.

Now compute $Q_k$ in Lemma 6.4. For $x \in B_{r_s D_k}(R_k)$, writing $y = x + w$ ($w \in B_{\rho_x}$), the cross term $2(x - R_k)\cdot w$ integrates to $0$ by oddness and $|B_{\rho_x}|^{-1}\int_{B_{\rho_x}} |w|^2\,dw = \frac{3}{5}\rho_x^2$, so $\int_{B_k} (1 - |y - R_k|^2/D_k^2)\sigma_x(y)\,dy = b_G(|x - R_k|/D_k)$. By Tonelli's theorem, $Q_k = Q_{k,\mathrm{in}} + Q_{k,\mathrm{out}}$ with
$$Q_{k,\mathrm{in}} := \int_{B_{r_s D_k}(R_k)} b_G\!\left(\frac{|x - R_k|}{D_k}\right)\rho(x)\,dx \ge 0, \qquad Q_{k,\mathrm{out}} := \int_{B_k \setminus B_{r_s D_k}(R_k)} \left(1 - \frac{|x - R_k|^2}{D_k^2}\right)\rho(x)\,dx \ge 0.$$
To control $A_v \int_{B_k} \bar\sigma_k^{4/3}$, apply Minkowski's integral inequality in $L^{4/3}(B_k)$ (using $\|\sigma_x\|_{4/3} = |B_{\rho_x}|^{-1/4}$):
$$A_v^{3/4}\|\bar\sigma_k\|_{4/3} \le \int_{B_{r_s D_k}(R_k)} \rho(x)\, A_v^{3/4}|B_{\rho_x}|^{-1/4}\,dx = D_k^{-3/4}\int_{B_{r_s D_k}(R_k)} \rho(x)\,\hat a\!\left(\frac{|x - R_k|}{D_k}\right) dx.$$
By Cauchy–Schwarz with respect to $\rho(x)\,dx$, setting $X_k := D_k^{-3/2}\int_{B_{r_s D_k}(R_k)} \frac{\hat a(|x-R_k|/D_k)^2}{b_G(|x-R_k|/D_k)}\rho(x)\,dx$, we get $A_v \int_{B_k} \bar\sigma_k^{4/3} \le Q_{k,\mathrm{in}}^{2/3} X_k^{2/3}$. Let $C_k := \frac{5(1 - \xi)}{8 D_k} > 0$. By Young's inequality ($ab \le \frac{1}{3}a^3 + \frac{2}{3}b^{3/2}$) with $a = (3 C_k)^{1/3} Q_{k,\mathrm{in}}^{2/3}$ and $b = (3 C_k)^{-1/3} X_k^{2/3}$,
$$A_v \int_{B_k} \bar\sigma_k^{4/3}\,dy \le C_k Q_{k,\mathrm{in}}^2 + \frac{2}{3\sqrt{3 C_k}}\,X_k \le \frac{5(1 - \xi)}{8 D_k}\,Q_k^2 + \frac{y_\xi}{D_k}\int_{B_{r_s D_k}(R_k)} \frac{\hat a(|x - R_k|/D_k)^2}{b_G(|x - R_k|/D_k)}\,\rho(x)\,dx,$$
since $Q_{k,\mathrm{in}} \le Q_k$ and $3 C_k = \frac{15}{8}(1 - \xi) D_k^{-1}$. For the remaining $\xi$ fraction of $\frac{5}{8 D_k} Q_k^2$, completing the square gives
$$\alpha \frac{5\xi}{8 D_k}\,Q_k^2 - \frac{\tilde\lambda}{D_k}\,Q_k + \frac{2\tilde\lambda^2}{5\xi\alpha D_k} = \frac{5\xi\alpha}{8 D_k}\left(Q_k - \frac{4\tilde\lambda}{5\xi\alpha}\right)^2 \ge 0.$$
Combining Lemma 6.2 and Lemma 6.4, multiplying by $\alpha$, and using $\alpha z = 2/\pi$ and $\alpha \frac{z^2}{8\pi} = \frac{1}{2\pi^3\alpha}$ yields the proposition. $\square$

---

## 7. Finite-$t$ magnetic IMS localization and Voronoi-ray bound

Fix $b \in (0, 1)$ and a Lipschitz function $\psi : [0, \infty) \to [0, \pi/2]$ with $\psi(r) = \pi/2$ for all $r \ge b$. Set $\chi_1(r) := \cos\psi(r)$ and $\chi_0(r) := \sin\psi(r)$, so $\chi_1^2 + \chi_0^2 \equiv 1$, $0 \le \chi_0, \chi_1 \le 1$, $\chi_1(r) = 0$ and $\chi_0(r) = 1$ for $r \ge b$. For each $k = 1, \dots, K$, set
$$\phi_k(x) := \chi_1\!\left(\frac{|x - R_k|}{D_k}\right), \qquad \tilde\phi_k(x) := \chi_0\!\left(\frac{|x - R_k|}{D_k}\right), \qquad \Phi_0(x) := \prod_{k=1}^K \tilde\phi_k(x).$$
Because $x \mapsto |x - R_k|$, $\psi$, $\sin$, and $\cos$ are globally Lipschitz, $\phi_k, \tilde\phi_k, \Phi_0$ are bounded and globally Lipschitz on $\mathbb{R}^3$. Note $\mathrm{supp}\,\phi_k \subset \overline{B_{b D_k}(R_k)} \subset B_k \subset \Gamma_k$ and $\tilde\phi_k \equiv 1$ on $B_{b D_k}(R_k)^c$.

Let $h : [0, 1] \to (0, \infty)$ and $h_{\mathrm{in}} : [0, b] \to (0, \infty)$ be continuous, and let $\epsilon_0 : [0, b) \to (0, \infty)$ be Borel measurable with $0 < \varepsilon_{\min} \le \epsilon_0(r) \le \varepsilon_{\max} < \infty$ for all $r \in [0, b)$. Define:
$$\begin{aligned}
\theta_1(r) &:= \frac{8}{\pi h(r)} \int_0^1 \left[\frac{\sin\bigl((\psi(r) - \psi(s))/2\bigr)}{r - s}\right]^2 \left(\frac{s}{r + s}\right)^2 h(s)\,ds, & r &\in [0, 1], \\
\theta_{\mathrm{fe}}(r) &:= \frac{2\bigl(1 - \chi_0(r)\bigr)}{\pi h_{\mathrm{in}}(r)(1 - r^2)}, & r &\in [0, b), \\
\theta_{\mathrm{ext}}(\rho) &:= \frac{4}{\pi \rho^3} \int_0^b \frac{\bigl(1 - \chi_0(s)\bigr) h_{\mathrm{in}}(s)\, s^2}{\bigl(1 - s^2/\rho^2\bigr)^2}\,ds, & \rho &\ge 1, \\
\omega_{\mathrm{pt}}(\rho) &:= \frac{4}{3\pi^3 \rho^8} \int_0^b \frac{\bigl(1 - \chi_0(s)\bigr)^2}{\epsilon_0(s)}\,\frac{3 + 10(s/\rho)^2 + 3(s/\rho)^4}{\bigl(1 - s^2/\rho^2\bigr)^6}\,s^2\,ds, & \rho &\ge 1.
\end{aligned}$$
(In $\theta_1$, the single point $s = r$ has measure zero, and the integrand is bounded since $\psi$ is Lipschitz, $s/(r+s) \le 1$, and $h$ is bounded; in $\theta_{\mathrm{fe}}, \theta_{\mathrm{ext}}, \omega_{\mathrm{pt}}$, $b < 1$ keeps all denominators strictly positive.)

**Lemma 7.1 (Iterated magnetic IMS localization; cf. [1, Sec. 3]).** *Let $\gamma = \sum_{m=1}^n \lambda_m |u_m\rangle\langle u_m|$ with $n \ge 1$, $\lambda_m > 0$, $u_m \in C_c^\infty(\mathbb{R}^3)$, and $0 \le \gamma \le q$, and set $\rho(x) := \sum_{m=1}^n \lambda_m |u_m(x)|^2$. Then $\phi_k u_m, \Phi_0 u_m \in W^{1,\infty}_c(\mathbb{R}^3) \subset \mathcal{Q}(T)$, the operator $\gamma_0 := \sum_{m=1}^n \lambda_m |\Phi_0 u_m\rangle\langle \Phi_0 u_m|$ satisfies $0 \le \gamma_0 \le q$, and*
$$\sum_{m=1}^n \lambda_m t_A[u_m] \ge \sum_{k=1}^K \sum_{m=1}^n \lambda_m t_A[\phi_k u_m] + \sum_{m=1}^n \lambda_m t_A[\Phi_0 u_m] - \sum_{k=1}^K \int_{\Gamma_k} \Theta_k(x)\,\rho(x)\,dx - q \sum_{k=1}^K \int_{\Gamma_k^c} D_k^{-4}\,\omega_{\mathrm{pt}}\!\left(\frac{|y - R_k|}{D_k}\right) dy,$$
*where, writing $\hat r_k(x) := |x - R_k|/D_k$,*
$$\Theta_k(x) := \begin{cases} D_k^{-1}\bigl(\theta_1(\hat r_k(x)) + \theta_{\mathrm{fe}}(\hat r_k(x)) + \epsilon_0(\hat r_k(x))\bigr), & x \in B_{b D_k}(R_k), \\ D_k^{-1}\theta_1(\hat r_k(x)), & x \in B_k \setminus B_{b D_k}(R_k), \\ D_k^{-1}\theta_{\mathrm{ext}}(\hat r_k(x)), & x \in \Gamma_k \setminus B_k. \end{cases}$$

*Proof.* First consider a single index $k \in \{1, \dots, K\}$ and any $\gamma' = \sum_{m=1}^n \lambda_m |w_m\rangle\langle w_m|$ with $w_m \in W^{1,\infty}_c(\mathbb{R}^3)$ and $0 \le \gamma' \le q$, with density $\rho' := \sum_{m=1}^n \lambda_m |w_m|^2$. Since $\phi_k, \tilde\phi_k$ are bounded and Lipschitz, $\phi_k w_m, \tilde\phi_k w_m \in W^{1,\infty}_c(\mathbb{R}^3) \subset \mathcal{Q}(T)$ by Lemma 2.1(2).

Fix $t > 0$ and $w \in W^{1,\infty}_c(\mathbb{R}^3)$. Using $\phi_k^2 + \tilde\phi_k^2 \equiv 1$ (so $\|\phi_k w\|_2^2 + \|\tilde\phi_k w\|_2^2 = \|w\|_2^2$) and Lemma 2.2(5),
$$\frac{1}{t}\langle \phi_k w, (1 - e^{-tT})\phi_k w \rangle + \frac{1}{t}\langle \tilde\phi_k w, (1 - e^{-tT})\tilde\phi_k w \rangle - \frac{1}{t}\langle w, (1 - e^{-tT}) w \rangle = \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \overline{w(x)}\, L_{A,t}^{(k)}(x, y)\, w(y)\,dx\,dy, \tag{7.1}$$
where $L_{A,t}^{(k)}(x, y) := t^{-1} k_A(x, y, t)\bigl(1 - \phi_k(x)\phi_k(y) - \tilde\phi_k(x)\tilde\phi_k(y)\bigr)$. Observe that
$$1 - \cos\psi(r)\cos\psi(s) - \sin\psi(r)\sin\psi(s) = 1 - \cos\bigl(\psi(r) - \psi(s)\bigr) = 2\sin^2\!\left(\frac{\psi(r) - \psi(s)}{2}\right),$$
which equals $0$ when $r, s \ge b$, and equals $1 - \sin\psi(r) = 1 - \chi_0(r)$ when $r < b \le s$. Since $|k_A(x, y, t)| \le k_0(x, y, t) \le t \pi^{-2}|x - y|^{-4}$ a.e., we have $L_{A,t}^{(k)}(y, x) = \overline{L_{A,t}^{(k)}(x, y)}$ a.e., $L_{A,t}^{(k)}(x, y) = 0$ on $B_{b D_k}(R_k)^c \times B_{b D_k}(R_k)^c$, and
$$\bigl|L_{A,t}^{(k)}(x, y)\bigr| \le L_k(x, y) := \frac{2}{\pi^2 |x - y|^4}\sin^2\!\left(\frac{\psi(\hat r_k(x)) - \psi(\hat r_k(y))}{2}\right) \quad \text{a.e.}$$
Moreover, $\iint |w(x)|\,|L_{A,t}^{(k)}(x, y)|\,|w(y)|\,dx\,dy \le \frac{2}{t}\iint k_0(x, y, t)|w(x)||w(y)|\,dx\,dy \le \frac{2}{t}\|w\|_2^2 < \infty$, so we may split the right-hand side of (7.1) over the partition $\mathbb{R}^3 = B_k \sqcup (\Gamma_k \setminus B_k) \sqcup \Gamma_k^c$. Because $B_{b D_k}(R_k) \subset B_k$ and $L_{A,t}^{(k)}$ vanishes whenever both arguments lie outside $B_{b D_k}(R_k)$, only three pieces are nonzero:

*(a) $B_k \times B_k$.* Using $2|w(x)||w(y)| \le \frac{h(\hat r_k(y))}{h(\hat r_k(x))}|w(x)|^2 + \frac{h(\hat r_k(x))}{h(\hat r_k(y))}|w(y)|^2$, symmetry of $L_k$, Tonelli's theorem, and Lemma 3.1 (after substituting $y = R_k + D_k s \omega$),
$$\iint_{B_k \times B_k} L_k(x, y)|w(x)||w(y)|\,dx\,dy \le \int_{B_k} |w(x)|^2 \left(\frac{1}{h(\hat r_k(x))}\int_{B_k} L_k(x, y) h(\hat r_k(y))\,dy\right) dx = \int_{B_k} D_k^{-1}\theta_1(\hat r_k(x))|w(x)|^2\,dx.$$

*(b) $B_{b D_k}(R_k) \times (\Gamma_k \setminus B_k)$ and its transpose.* Here $L_k(x, y) = \frac{1 - \chi_0(\hat r_k(x))}{\pi^2 |x - y|^4}$. With $h_{\mathrm{out}}(\rho) := 1/\rho$, apply $2|w(x)||w(y)| \le \frac{h_{\mathrm{out}}(\hat r_k(y))}{h_{\mathrm{in}}(\hat r_k(x))}|w(x)|^2 + \frac{h_{\mathrm{in}}(\hat r_k(x))}{h_{\mathrm{out}}(\hat r_k(y))}|w(y)|^2$. For $x \in B_{b D_k}(R_k)$ with $r = \hat r_k(x) < b$, enlarging $\Gamma_k \setminus B_k \subset B_k^c$ and applying Lemma 3.1 gives
$$\frac{1}{h_{\mathrm{in}}(r)}\int_{\Gamma_k \setminus B_k} L_k(x, y) h_{\mathrm{out}}(\hat r_k(y))\,dy \le \frac{1 - \chi_0(r)}{\pi^2 D_k h_{\mathrm{in}}(r)}\int_1^\infty \frac{4\pi}{(\rho^2 - r^2)^2}\cdot \frac{1}{\rho}\cdot \rho^2\,d\rho = \frac{2(1 - \chi_0(r))}{\pi D_k h_{\mathrm{in}}(r)(1 - r^2)} = D_k^{-1}\theta_{\mathrm{fe}}(r),$$
since $\int_1^\infty \rho(\rho^2 - r^2)^{-2}\,d\rho = \frac{1}{2(1 - r^2)}$. For $y \in \Gamma_k \setminus B_k$ with $\rho = \hat r_k(y) \ge 1$, Lemma 3.1 gives
$$\frac{1}{h_{\mathrm{out}}(\rho)}\int_{B_{b D_k}(R_k)} L_k(x, y) h_{\mathrm{in}}(\hat r_k(x))\,dx = \frac{\rho}{\pi^2 D_k}\int_0^b \frac{4\pi(1 - \chi_0(s)) h_{\mathrm{in}}(s)\,s^2}{(\rho^2 - s^2)^2}\,ds = D_k^{-1}\theta_{\mathrm{ext}}(\rho).$$

*(c) $B_{b D_k}(R_k) \times \Gamma_k^c$ and its transpose.* Set $E_k(x) := D_k^{-1}\epsilon_0(\hat r_k(x))$ on $B_{b D_k}(R_k)$ (so $D_k^{-1}\varepsilon_{\min} \le E_k \le D_k^{-1}\varepsilon_{\max}$), and define the Borel kernel $M_t(x, y) := \mathbf{1}_{B_{b D_k}(R_k)}(x) E_k(x)^{-1/2} L_{A,t}^{(k)}(x, y) \mathbf{1}_{\Gamma_k^c}(y)$. Since $\Gamma_k^c \subset B_k^c$, for $y \in \Gamma_k^c$ with $\rho = \hat r_k(y) \ge 1$, Lemma 3.1 and Tonelli's theorem give
$$\begin{aligned}
\iint_{\mathbb{R}^3 \times \mathbb{R}^3} |M_t(x, y)|^2\,dx\,dy
&\le \int_{\Gamma_k^c} \left(\int_{B_{b D_k}(R_k)} \frac{(1 - \chi_0(\hat r_k(x)))^2}{\pi^4 E_k(x) |x - y|^8}\,dx\right) dy \\
&= \int_{\Gamma_k^c} D_k^{-4}\,\omega_{\mathrm{pt}}\!\left(\frac{|y - R_k|}{D_k}\right) dy < \infty,
\end{aligned}$$
where we used $D_k^1 \cdot D_k^{-8} \cdot D_k^3 = D_k^{-4}$ and $\omega_{\mathrm{pt}}(\rho) = O(\rho^{-8})$ as $\rho \to \infty$ (with $\omega_{\mathrm{pt}}$ bounded on $[1, \infty)$ since $b < 1$ and $\epsilon_0 \ge \varepsilon_{\min} > 0$). In particular, $M_t(x, \cdot) \in L^2(\mathbb{R}^3)$ for a.e. $x$. Using $L_{A,t}^{(k)}(y, x) = \overline{L_{A,t}^{(k)}(x, y)}$ a.e. and Cauchy–Schwarz, the sum of the two cross integrals in (c) equals
$$2\operatorname{Re}\int_{B_{b D_k}(R_k)} \overline{E_k(x)^{1/2} w(x)} \left(\int_{\Gamma_k^c} M_t(x, y) w(y)\,dy\right) dx \le \int_{B_{b D_k}(R_k)} E_k(x)|w(x)|^2\,dx + \int_{B_{b D_k}(R_k)} \bigl|\langle \overline{M_t(x, \cdot)}, w \rangle\bigr|^2\,dx.$$
Setting $w = w_m$, multiplying by $\lambda_m$, and summing over $m = 1, \dots, n$, we use $\gamma' \le q$ for a.e. $x \in B_{b D_k}(R_k)$:
$$\sum_{m=1}^n \lambda_m \bigl|\langle \overline{M_t(x, \cdot)}, w_m \rangle\bigr|^2 = \langle \overline{M_t(x, \cdot)}, \gamma' \overline{M_t(x, \cdot)} \rangle \le q \|M_t(x, \cdot)\|_2^2.$$
Integrating over $x$ bounds this sum by $q \int_{\Gamma_k^c} D_k^{-4}\omega_{\mathrm{pt}}(\hat r_k(y))\,dy$.

Combining (a), (b), and (c) in (7.1) summed against $\lambda_m$, the upper bound is independent of $t > 0$. Letting $t \downarrow 0$ and applying Lemma 2.2(4) to $w_m, \phi_k w_m, \tilde\phi_k w_m \in \mathcal{Q}(T)$ yields
$$\sum_{m=1}^n \lambda_m t_A[w_m] \ge \sum_{m=1}^n \lambda_m t_A[\phi_k w_m] + \sum_{m=1}^n \lambda_m t_A[\tilde\phi_k w_m] - \int_{\Gamma_k} \Theta_k(x)\,\rho'(x)\,dx - q \int_{\Gamma_k^c} D_k^{-4}\,\omega_{\mathrm{pt}}(\hat r_k(y))\,dy. \tag{7.2}$$

Now iterate over $k = 1, \dots, K$: set $w_m^{(0)} := u_m \in C_c^\infty(\mathbb{R}^3) \subset W^{1,\infty}_c(\mathbb{R}^3)$, $w_m^{(k)} := \tilde\phi_k w_m^{(k-1)} \in W^{1,\infty}_c(\mathbb{R}^3)$, and $\gamma^{(k)} := \sum_{m=1}^n \lambda_m |w_m^{(k)}\rangle\langle w_m^{(k)}| = \tilde\phi_k \gamma^{(k-1)} \tilde\phi_k$. Since $0 \le \tilde\phi_k \le 1$, $\langle f, \gamma^{(k)} f \rangle \le q \|\tilde\phi_k f\|_2^2 \le q \|f\|_2^2$ inductively, so $0 \le \gamma^{(k)} \le q$ for all $k$ (in particular for $\gamma_0 = \gamma^{(K)}$, where $w_m^{(K)} = \Phi_0 u_m$). For every $j < k$, $B_{b D_j}(R_j) \subset \Gamma_j$ is disjoint from $\Gamma_k$, so $\tilde\phi_j \equiv 1$ on $\Gamma_k$. Hence $w_m^{(k-1)} = u_m$ on $\Gamma_k$, which implies $\rho^{(k-1)} = \rho$ on $\Gamma_k$ and $\phi_k w_m^{(k-1)} = \phi_k u_m$ everywhere on $\mathbb{R}^3$ (as $\mathrm{supp}\,\phi_k \subset \Gamma_k$). Applying (7.2) to $\gamma^{(k-1)}$ and summing over $k = 1, \dots, K$ telescopes to the claimed inequality. $\square$

**Lemma 7.2 (Voronoi-ray lower bound).** *Fix $k \in \{1, \dots, K\}$. First, $S_k \ge \pi / D_k$. Second, let $0 = \mu_0 < \mu_1 < \dots < \mu_P = 1$ be a partition of $[0, 1]$, and let $\bar v_4, \bar\omega : (0, 1] \to [0, \infty)$ take constant values $\bar v_{4,m}, \bar\omega_m$ on $J_m := (\mu_m, \mu_{m+1}]$ ($0 \le m < P$). Suppose that $v_{\mathrm{ext}}, \omega : [1, \infty) \to [0, \infty)$ are Borel measurable and satisfy*
$$v_{\mathrm{ext}}(\rho) \le \bar v_4(1/\rho)\,\rho^{-4}, \qquad \omega(\rho) \le \bar\omega(1/\rho)\,\rho^{-4} \qquad \forall \rho \ge 1.$$
*For any $G_{\mathrm{lo}} \in \mathbb{R}$, define the continuous piecewise-linear function $\tilde F : [0, 1] \to \mathbb{R}$ by $\tilde F(\mu) := \int_0^\mu \bigl(G_{\mathrm{lo}} + \bar v_4(s) - \bar\omega(s)\bigr)\,ds$ (so $\tilde F(0) = 0$ and $\tilde F(\mu_{m+1}) - \tilde F(\mu_m) = (G_{\mathrm{lo}} + \bar v_{4,m} - \bar\omega_m)(\mu_{m+1} - \mu_m)$), and set $\tilde F_{\min, m} := \min_{m \le j \le P} \tilde F(\mu_j)$. Then*
$$\begin{aligned}
&G_{\mathrm{lo}} S_k - \int_{\Gamma_k \setminus B_k} D_k^{-4}\, v_{\mathrm{ext}}\!\left(\frac{|y - R_k|}{D_k}\right) dy - \int_{\Gamma_k^c} D_k^{-4}\,\omega\!\left(\frac{|y - R_k|}{D_k}\right) dy \\
&\qquad \ge \frac{1}{D_k}\left[2\pi \tilde F_{\min, 0} + 2\pi \sum_{m=0}^{P-1} \tilde F_{\min, m}(\mu_{m+1} - \mu_m) - 4\pi \sum_{m=0}^{P-1} \bar v_{4,m}(\mu_{m+1} - \mu_m)\right].
\end{aligned}$$

*Proof.* Choose $l_* \neq k$ attaining $|R_{l_*} - R_k| = 2 D_k$, and pick a rotation $O \in SO(3)$ such that $O(D_k^{-1}(R_{l_*} - R_k)) = (0, 0, 2)$. Set $a_l := O(D_k^{-1}(R_l - R_k))$ for $l \neq k$ (so $|a_l| \ge 2$ and $a_{l_*} = (0, 0, 2)$), and $\hat\Gamma := O(D_k^{-1}(\Gamma_k - R_k))$. Since $|y| < |y - a_l| \iff 2 y \cdot a_l < |a_l|^2$, we have $\hat\Gamma = \{y \in \mathbb{R}^3 : 2 y \cdot a_l < |a_l|^2 \ \forall l \neq k\}$ and $B_1 \subset \hat\Gamma$. For $\omega \in S^2$, define the continuous function
$$m(\omega) := \max_{l \neq k} \left(\frac{2\,\omega \cdot a_l}{|a_l|^2}\right)_+.$$
Since $2\omega \cdot a_l / |a_l|^2 \le 2/|a_l| \le 1$ and $2\omega \cdot a_{l_*} / |a_{l_*}|^2 = \omega_3$, we have $(\omega_3)_+ \le m(\omega) \le 1$ for all $\omega \in S^2$. Moreover, for every $\rho > 0$ and $\omega \in S^2$, $\rho\omega \in \hat\Gamma^c \iff \exists l \neq k \text{ with } 2\rho\omega \cdot a_l \ge |a_l|^2 \iff 1/\rho \le m(\omega)$ (in particular, if $m(\omega) = 0$, the ray does not meet $\hat\Gamma^c$).

Changing variables $y = R_k + D_k O^{-1} \hat y$ and then $\hat y = \rho\omega$, $\mu = 1/\rho$ (so $\rho^{-4}\cdot \rho^2\,d\rho = \rho^{-2}\,d\rho = -d\mu$), we first obtain
$$D_k S_k = \int_{\hat\Gamma^c} |\hat y|^{-4}\,d\hat y = \int_{S^2} \left(\int_0^{m(\omega)} d\mu\right) d\omega = \int_{S^2} m(\omega)\,d\omega \ge \int_{S^2} (\omega_3)_+\,d\omega = 2\pi \int_0^1 \omega_3\,d\omega_3 = \pi.$$

For the second assertion, after the same change of variables, the left-hand side multiplied by $D_k$ is bounded below by
$$G_{\mathrm{lo}} \int_{\hat\Gamma^c} |\hat y|^{-4}\,d\hat y - \int_{\hat\Gamma \setminus B_1} \bar v_4(|\hat y|^{-1})|\hat y|^{-4}\,d\hat y - \int_{\hat\Gamma^c} \bar\omega(|\hat y|^{-1})|\hat y|^{-4}\,d\hat y.$$
Since $B_1 \subset \hat\Gamma$, we have $B_1^c = (\hat\Gamma \setminus B_1) \sqcup \hat\Gamma^c$, and $\bar v_4(|\hat y|^{-1})|\hat y|^{-4} \in L^1(B_1^c)$ (as $\bar v_4$ is bounded and $\int_{B_1^c} |\hat y|^{-4}\,d\hat y = 4\pi$). Writing $-\int_{\hat\Gamma \setminus B_1} = -\int_{B_1^c} + \int_{\hat\Gamma^c}$ and passing to spherical coordinates with $\mu = 1/\rho$ converts the display into
$$-4\pi \int_0^1 \bar v_4(\mu)\,d\mu + \int_{S^2} \tilde F\bigl(m(\omega)\bigr)\,d\omega.$$
Because $\tilde F$ is continuous on $[0, 1]$ and affine on each $[\mu_j, \mu_{j+1}]$, its minimum on $[\mu_m, 1]$ is attained at one of the nodes $\mu_m, \dots, \mu_P$, so $\min_{[\mu_m, 1]} \tilde F = \tilde F_{\min, m}$. For $\omega_3 \in [-1, 0]$, $m(\omega) \in [0, 1]$, so $\tilde F(m(\omega)) \ge \tilde F_{\min, 0}$. For $\omega_3 \in (\mu_m, \mu_{m+1}]$, $m(\omega) \in [\omega_3, 1] \subset [\mu_m, 1]$, so $\tilde F(m(\omega)) \ge \tilde F_{\min, m}$. Integrating $d\omega = d\phi\,d\omega_3$ over $\phi \in [0, 2\pi)$ and $\omega_3 \in [-1, 1]$ yields
$$\int_{S^2} \tilde F\bigl(m(\omega)\bigr)\,d\omega \ge 2\pi \tilde F_{\min, 0} + 2\pi \sum_{m=0}^{P-1} \tilde F_{\min, m}(\mu_{m+1} - \mu_m),$$
while $\int_0^1 \bar v_4(\mu)\,d\mu = \sum_{m=0}^{P-1} \bar v_{4,m}(\mu_{m+1} - \mu_m)$. Dividing by $D_k$ completes the proof. $\square$

---

## 8. Assembly, monotonicity in $\alpha$, and certified computation

### 8.1. Potential shifting, kinetic absorption, and monotonicity in $\alpha$

**Proposition 8.1 (Master stability criterion).** *Fix $q = 2$, $\alpha_0 > 0$, $r_0 > 1$, $0 < r_{\mathrm{zero}} < r_s < b < 1$, $\tau \in (0, 1)$, $t_{\mathrm{LO}} > 0$, $A_u, A_v > 0$, $\xi \in (0, 1)$, and $\tilde\lambda \ge 0$. Let $K_q$ be as in Theorem 5.1, $C_D, C_I, C_{\mathrm{ext}}, V_{\mathrm{LO},\alpha}$ as in Lemma 6.2 and Proposition 6.5, $W_b$ as in Lemma 3.3, and $\psi, \chi_0, \chi_1, h, h_{\mathrm{in}}, \epsilon_0, \theta_1, \theta_{\mathrm{fe}}, \theta_{\mathrm{ext}}, \omega_{\mathrm{pt}}$ as in Section 7, assuming in addition that $\psi$ is nondecreasing on $[0, \infty)$ with $\psi(r) > 0$ for all $r > 0$. Define*
$$G(\alpha) := \frac{1}{2\pi^3 q \alpha}, \qquad \mathrm{sc}(\alpha) := \frac{2\tilde\lambda^2}{5\xi q \alpha},$$
$$U_{\mathrm{base}}(r) := \theta_1(r) + \theta_{\mathrm{fe}}(r) + V_{\mathrm{LO},\alpha_0}(r), \qquad e_f(r) := \chi_1(r)^2 W_b(r) - \chi_0(r)^2 \frac{2}{\pi r} - U_{\mathrm{base}}(r) \quad (r \in (0, b)).$$
*Assume the following conditions hold at $\alpha = \alpha_0$:*
1. *(Lieb–Oxford split.) $A_v \ge C_I$ and $g_{\mathrm{LO}}(s) \ge 0$ for all $s \in [0, 1]$ (see (6.3)).*
2. *(Positive effective kinetic constants.) $K_q > \alpha_0 C_{\mathrm{ext}}$, $K_q > \alpha_0 A_u$, and $K_q > \alpha_0 A_u \chi_0(r_s)^{-8/3}$. Set*
   $$L_0 := \frac{27}{256 q K_q^3}, \quad L_{\mathrm{ext}} := \frac{27}{256 q (K_q - \alpha_0 C_{\mathrm{ext}})^3}, \quad L_o := \frac{27}{256 q (K_q - \alpha_0 A_u)^3},$$
   *and $L(r) := L_0$ for $r \in (0, r_s)$, $L(r) := \frac{27}{256 q (K_q - \alpha_0 A_u \chi_0(r)^{-8/3})^3}$ for $r \in [r_s, b)$.*
3. *(Screening monotonicity.) $\pi G(\alpha_0) > \mathrm{sc}(\alpha_0)$.*
4. *(Inner nonnegativity.) $\epsilon_0(r) \le e_f(r)$ for all $r \in (0, r_{\mathrm{zero}})$.*
5. *(Positive final margin.) Define*
   $$V_{\mathrm{out}}(r) := \begin{cases} 0, & 0 < r < r_{\mathrm{zero}}, \\[4pt] \left[\dfrac{2}{\pi r} + \dfrac{\epsilon_0(r) + U_{\mathrm{base}}(r) - \chi_1(r)^2 W_b(r)}{\chi_0(r)^2}\right]_+, & r_{\mathrm{zero}} \le r < b, \\[10pt] \left[\dfrac{2}{\pi r} + \theta_1(r) - \tilde\lambda(1 - r^2)\right]_+, & b \le r < 1, \end{cases}$$
   *and $V_{\mathrm{ext}}(\rho) := \frac{2}{\pi \rho} + \theta_{\mathrm{ext}}(\rho)$ for $\rho \ge 1$. Set*
   $$J_b := 4\pi \int_{r_{\mathrm{zero}}}^b L(r)\, V_{\mathrm{out}}(r)^4\, r^2\,dr, \qquad J_o := 4\pi L_o \int_b^1 V_{\mathrm{out}}(r)^4\, r^2\,dr.$$
   *Suppose $G_{\mathrm{lo}} \le G(\alpha_0)$, $\mathrm{sc}_{\mathrm{hi}} \ge \mathrm{sc}(\alpha_0)$, $J_{b,\mathrm{hi}} \ge J_b$, $J_{o,\mathrm{hi}} \ge J_o$, and let $(\mu_m)_{m=0}^P$, $\bar v_4$, $\bar\omega$, $\tilde F_{\min, m}$ satisfy the hypotheses of Lemma 7.2 with $v_{\mathrm{ext}}(\rho) := L_{\mathrm{ext}} V_{\mathrm{ext}}(\rho)^4$ and $\omega(\rho) := \omega_{\mathrm{pt}}(\rho)$. Suppose*
   $$\mathcal{M} := 2\pi \tilde F_{\min, 0} + 2\pi \sum_{m=0}^{P-1} \tilde F_{\min, m}(\mu_{m+1} - \mu_m) - 4\pi \sum_{m=0}^{P-1} \bar v_{4,m}(\mu_{m+1} - \mu_m) - J_{b,\mathrm{hi}} - J_{o,\mathrm{hi}} - \mathrm{sc}_{\mathrm{hi}} > 0.$$

*Then for every $\alpha \in (0, \alpha_0]$, every $N \ge 1$, every $K \ge 2$, all pairwise distinct $R_1, \dots, R_K \in \mathbb{R}^3$, $Z_1 = \dots = Z_K = 2/(\pi\alpha)$, and every $\Psi \in \mathcal{D}_N$ with $\|\Psi\| = 1$, one has $h_{N,K}[\Psi] \ge q \mathcal{M} \sum_{k=1}^K D_k^{-1} > 0$.*

*Proof.* Fix $\alpha \in (0, \alpha_0]$ and $\Psi \in \mathcal{D}_N$ with $\|\Psi\| = 1$, and let $\gamma, \rho$ be as in Lemma 4.2. Combine Lemma 7.1 (localization), Lemma 3.3(2) applied to each $f = \phi_k u_m$ (so $\sum_m \lambda_m |\phi_k u_m|^2 = \phi_k^2 \rho$), Theorem 5.1 applied to $\gamma_0$ (with density $\rho_0 = \Phi_0^2 \rho$), and Proposition 6.5 (electrostatics).

First note the pointwise monotonicity in $\alpha \in (0, \alpha_0]$:
- On $[0, r_s)$, $V_{\mathrm{LO},\alpha}(r) \le V_{\mathrm{LO},\alpha_0}(r)$ because the coefficient of $\alpha$ is $\frac{3}{5\tau(1-r)} + y_\xi \frac{\hat a(r)^2}{b_G(r)} > 0$; on $[r_s, 1)$, $V_{\mathrm{LO},\alpha}(r) = V_{\mathrm{LO},\alpha_0}(r)$.
- On $B_k \setminus B_{r_s D_k}(R_k)$ and on $\mathbb{R}^3 \setminus \bigcup_k B_k$, $-\alpha A_u \rho^{4/3} \ge -\alpha_0 A_u \rho^{4/3}$ and $-\alpha C_{\mathrm{ext}} \rho^{4/3} \ge -\alpha_0 C_{\mathrm{ext}} \rho^{4/3}$.
- For each $k$, since $S_k \ge \pi / D_k$ (Lemma 7.2) and $\pi G(\alpha_0) > \mathrm{sc}(\alpha_0)$ (condition 3), we have $G(\alpha_0) S_k - \mathrm{sc}(\alpha_0)/D_k \ge (\pi G(\alpha_0) - \mathrm{sc}(\alpha_0))/D_k > 0$. Since $\alpha_0 / \alpha \ge 1$ and $S_k > 0$,
  $$G(\alpha) S_k - \frac{\mathrm{sc}(\alpha)}{D_k} = \frac{\alpha_0}{\alpha}\left(G(\alpha_0) S_k - \frac{\mathrm{sc}(\alpha_0)}{D_k}\right) \ge G(\alpha_0) S_k - \frac{\mathrm{sc}(\alpha_0)}{D_k} \ge G_{\mathrm{lo}} S_k - \frac{\mathrm{sc}_{\mathrm{hi}}}{D_k}.$$

Next check potential shifting on $B_{b D_k}(R_k) \setminus \{R_k\}$. Note that $\chi_1(\hat r_k)^2 W_b(\hat r_k)\rho \in L^1(B_{b D_k}(R_k))$ by Lemma 3.3(2), and $\chi_0(r) = \sin\psi(r)$ is nondecreasing and strictly positive on $(0, \infty)$. Using $1 - \chi_1(r)^2 = \chi_0(r)^2$, for every $r \in (0, b)$,
$$\chi_1(r)^2\left(\frac{2}{\pi r} + W_b(r)\right) - \left(\frac{2}{\pi r} + U_{\mathrm{base}}(r) + \epsilon_0(r)\right) = e_f(r) - \epsilon_0(r) \ge -\chi_0(r)^2 V_{\mathrm{out}}(r):$$
for $r \in (0, r_{\mathrm{zero}})$ this follows from condition 4 ($e_f(r) - \epsilon_0(r) \ge 0$ and $V_{\mathrm{out}}(r) = 0$); for $r \in [r_{\mathrm{zero}}, b)$ it follows from $\epsilon_0(r) - e_f(r) = \chi_0(r)^2 \frac{2}{\pi r} + \epsilon_0(r) + U_{\mathrm{base}}(r) - \chi_1(r)^2 W_b(r) \le \chi_0(r)^2 V_{\mathrm{out}}(r)$. Since $\rho_0(x) = \chi_0(\hat r_k(x))^2 \rho(x)$ on $B_{b D_k}(R_k)$ and $\rho_0(x) = \rho(x)$ on $\Gamma_k \setminus B_{b D_k}(R_k)$, we also have on $B_{b D_k}(R_k) \setminus B_{r_s D_k}(R_k)$ that $\rho = \chi_0(\hat r_k)^{-2}\rho_0$, so $\rho^{4/3} = \chi_0(\hat r_k)^{-8/3}\rho_0^{4/3}$, and $K_q - \alpha_0 A_u \chi_0(r)^{-8/3} \ge K_q - \alpha_0 A_u \chi_0(r_s)^{-8/3} > 0$ for all $r \in [r_s, b)$ by monotonicity of $\chi_0$ and condition 2.

Recall the pointwise Young inequality: for any $K_{\mathrm{eff}} > 0$, $V \ge 0$, and $t \ge 0$, applying $ab \le \frac{3}{4} a^{4/3} + \frac{1}{4} b^4$ to $a = (\frac{4}{3} K_{\mathrm{eff}})^{3/4} t$ and $b = (\frac{4}{3} K_{\mathrm{eff}})^{-3/4} V$ yields
$$K_{\mathrm{eff}}\, t^{4/3} - V t \ge -\frac{27}{256 K_{\mathrm{eff}}^3}\, V^4.$$
Decomposing $\mathbb{R}^3 = \bigsqcup_{k=1}^K \Gamma_k$ (up to a null set) and each $\Gamma_k$ into $B_{r_{\mathrm{zero}} D_k}(R_k)$, $B_{b D_k}(R_k) \setminus B_{r_{\mathrm{zero}} D_k}(R_k)$, $B_k \setminus B_{b D_k}(R_k)$, and $\Gamma_k \setminus B_k$ (dropping the nonnegative $K_q \rho_0^{4/3}$ on $B_{r_{\mathrm{zero}} D_k}(R_k)$), and applying this pointwise inequality to $t = \rho_0(x)$ with $V = D_k^{-1} V_{\mathrm{out}}(\hat r_k(x))$ on $B_k \setminus B_{r_{\mathrm{zero}} D_k}(R_k)$ and $V = D_k^{-1} V_{\mathrm{ext}}(\hat r_k(x))$ on $\Gamma_k \setminus B_k$, we obtain (after dividing by $q$ and scaling $x = R_k + D_k \hat x$ on $B_k$):
$$\frac{1}{q} h_{N,K}[\Psi] \ge \sum_{k=1}^K \left[G_{\mathrm{lo}} S_k - \int_{\Gamma_k \setminus B_k} D_k^{-4} L_{\mathrm{ext}} V_{\mathrm{ext}}(\hat r_k(x))^4\,dx - \int_{\Gamma_k^c} D_k^{-4} \omega_{\mathrm{pt}}(\hat r_k(y))\,dy - \frac{J_b + J_o + \mathrm{sc}_{\mathrm{hi}}}{D_k}\right].$$
Applying Lemma 7.2 to each $k = 1, \dots, K$ and using $J_b \le J_{b,\mathrm{hi}}$, $J_o \le J_{o,\mathrm{hi}}$ gives $\frac{1}{q} h_{N,K}[\Psi] \ge \mathcal{M}\sum_{k=1}^K D_k^{-1} > 0$. $\square$

### 8.2. Exact rational certificate parameters

All parameters in `verify.py` (`PARAMS`) are exact rational numbers:

| Parameter | Exact value | Role |
|---|---|---|
| $\alpha_0$ | $1/9$ | Target fine-structure constant |
| $q$ | $2$ | Number of spin states |
| $r_0$ (`r0_fhjn`) | $561/500$ | Magnetic FHJN cutoff parameter |
| $b$ | $24/25$ | Localization radius ($0.96$) |
| $r_{\mathrm{zero}}$ | $1/25$ | Inner radius where $V_{\mathrm{out}} = 0$ ($0.04$) |
| $(g_0, \dots, g_6)$ (`gs`) | $(1,\, 793/1000,\, 593/1000,\, 304/1000,\, 157/1000,\, 0,\, 0)$ | Bernstein coefficients of $f_\psi$ |
| $(h_0, h_1, h_2)$ | $(18/1000,\, -64/100,\, 17/100)$ | Schur weight $h(r) = e^{h_1 r + h_2 r^2}/(r + h_0)$ |
| $(b_0, b_{h_0}, b_1)$ | $(348/100,\, 20/1000,\, -88/100)$ | Schur weight $h_{\mathrm{in}}(r) = b_0 e^{b_1 r}/(r + b_{h_0})$ |
| $(\mathrm{ep}_0, \mathrm{ep}_1, \mathrm{ep}_2)$ | $(-82/100,\, -472/100,\, 9/100)$ | Shift $\delta_v(t) = \exp(\mathrm{ep}_0 + \mathrm{ep}_1 t + \mathrm{ep}_2 t^2)$ for choosing $\epsilon_0$ |
| $e_0$ | $53/10000$ | Constant floor of Barta polynomial $w$ |
| $(b_0^{(w)}, \dots, b_4^{(w)})$ (`bs`) | $(1,\, 1394/1000,\, 2053/1000,\, 2889/1000,\, 2193/1000)$ | Bernstein coefficients of $P$ in $w$ |
| $r_s$ | $59/100$ | Hybrid Lieb–Oxford inner-smearing radius |
| $\tau$ | $49/50$ | Inner-smearing factor ($0.98 < 1$) |
| $t_{\mathrm{LO}}$ | $3$ | Outer Lieb–Oxford inverse-radius scale |
| $(A_u, A_v)$ | $(265/100,\, 366/1000)$ (i.e. $53/20,\, 183/500$) | Pointwise Lieb–Oxford split constants |
| $(\xi, \tilde\lambda)$ | $(58/100,\, 64/1000)$ | Screening split of $\frac{5}{8} Q_k^2$ |

Here:
- $f_\psi(t) := \sum_{j=0}^6 g_j \binom{6}{j} t^j (1 - t)^{6-j}$, $g_r(r) := 1 - f_\psi(r/b)$, and $\psi(r) := \frac{\pi}{2} g_r(r)$ for $r \in [0, b]$, $\psi(r) := \frac{\pi}{2}$ for $r \ge b$. Since $g_0 = 1$ and $g_5 = g_6 = 0$, we have $\psi(0) = 0$, $\psi(b) = \pi/2$, and
  $$f_\psi'(t) = 6 \sum_{j=0}^5 (g_{j+1} - g_j)\binom{5}{j} t^j (1 - t)^{5-j} \le 0 \qquad \forall t \in [0, 1],$$
  because $g_0 \ge g_1 \ge \dots \ge g_6 \ge 0$. Thus $f_\psi'(1) = 6(g_6 - g_5) = 0$, so $\psi \in C^1([0, \infty))$ is constant on $[b, \infty)$ (hence globally Lipschitz) and nondecreasing with values in $[0, \pi/2]$. Since $g_1 < g_0 = 1$, $f_\psi'(0) = 6(g_1 - 1) < 0$, so $f_\psi(t) < 1$ for all $t \in (0, 1]$ and hence $\psi(r) > 0$ for all $r > 0$.
- $P(s) := \sum_{j=0}^4 b_j^{(w)} \binom{4}{j} s^j (1 - s)^{4-j} \ge 0$ for all $s \in [0, 1]$ because every $b_j^{(w)} \ge 0$; thus $w(s) = e_0 + (1 - s)^2 P(s) \ge e_0 > 0$ on $[0, 1)$, satisfying Lemma 3.3.
- $h$ and $h_{\mathrm{in}}$ are continuous and strictly positive on $[0, 1]$ and $[0, b]$, respectively, since $h_0, b_0, b_{h_0} > 0$.

### 8.3. How the certified computation enters (`verify.py`)

The standalone script `verify.py` uses only the Python standard library (`fractions.Fraction` for exact rational arithmetic) and `python-flint` (`arb` ball arithmetic, default precision 128 bits). It contains no floating-point literals, no `float()` calls, and no `assert` statements (every check uses `require()`, which raises `VerificationError` even under `python -O`). For a finite `arb` ball $x$, `lb(x) = x.lower()` and `ub(x) = x.upper()` return exact dyadic numbers (`rad == 0`) verified to satisfy `lb(x) <= x <= ub(x)`; in `arb`, relational operators return `True` only when the inequality holds for all pairs of points in the two balls.

Three elementary enclosure primitives are used:
- *Centered polynomial evaluation* (`poly_eval_centered`): for a polynomial $p$ and a finite `arb` ball $I$ with exact midpoint $m = I.\mathrm{mid}() \in I$, the mean value theorem gives $p(x) \in p(m) + p'(I)(I - m)$ for every $x \in I$.
- *Enclosure of $x\ln x$* (`xlogx_iv`): for exact rationals $0 \le a < b \le 1$, since $(x\ln x)' = \ln x + 1$, $x \mapsto x\ln x$ (with $0\ln 0 = 0$) decreases strictly on $[0, e^{-1}]$ and increases strictly on $[e^{-1}, 1]$ with minimum $-e^{-1}$. Checking $b \le e^{-1}$ or $a \ge e^{-1}$ in `arb` (and otherwise enclosing $[-e^{-1}, \max\{a\ln a, b\ln b\}]$) avoids passing a ball containing $0$ to `log`.
- *Exact rational grids*: the radial partition $0 = r_0 < r_1 < \dots < r_M = 1$ (here $r_0 = 0$ denotes the initial grid node, distinct from the FHJN parameter `r0_fhjn` $= 561/500$; $M = 1000$ at default `--scale 1`) is built by uniform subdivision of $[0, r_{\mathrm{zero}}]$ ($120$), $[r_{\mathrm{zero}}, 1/5]$ ($200$), $[1/5, r_s]$ ($320$), $[r_s, b]$ ($320$), and $[b, 1]$ ($40$), so $i_{r_z} = 120$, $i_{r_s} = 640$, $i_b = 960$. Write $I_i := [r_i, r_{i+1}]$. The $\mu$-grid is $\mu_m := 1 - (1 - m/P)^2$ for $m = 0, \dots, P$ ($P = 500$).

The six numbered steps of `verify.py` certify conditions 1–5 of Proposition 8.1 as follows:

- **[1] Magnetic FHJN.** Checks in exact `Fraction` arithmetic that $\varphi(\sigma) = 2 - 6\sigma^2 + 4\sigma^3$, $\int_0^1 \varphi = 1$, $\int_0^1 \varphi^2 = 52/35$, the inner polynomial $\frac{3}{35} - \frac{4}{35}u^2 + \frac{3}{55}u^3$, the three antiderivatives of $u^k(1+u^2)^{-3/2}$ ($k = 3, 5, 6$), and the resulting coefficients $(-\frac{20}{21}, \frac{2557}{4620}, \frac{9}{44})$ of $J_\varphi$. Evaluates $I(r_0), J_\varphi, B, K_{\mathrm{mag}}, K_q$ in `arb` and sets $K_{q,\mathrm{lo}} := \mathrm{lb}(K_q) \le K_q$.
- **[2] Lieb–Oxford, $(A_u, A_v)$, and conditions 1–3.** Verifies $1 - a_* - a_*^2 = 0$ and $I_0/\pi = (59 - 25\sqrt{5})/5$ in exact $\mathbb{Q}[\sqrt{5}]$ arithmetic, evaluates $I_0, C_D, C_I, C_{\mathrm{ext}}$, and checks $A_u > C_{\mathrm{ext}}$ and $A_v > C_I$. Since $g_{\mathrm{LO}}''(s) = \frac{4}{9}A_u s^{-2/3} + \frac{4}{9}A_v(1-s)^{-2/3} > 0$ on $(0, 1)$, $g_{\mathrm{LO}}$ is strictly convex on $[0, 1]$ and $g_{\mathrm{LO}}'(s) = \frac{4}{3}A_u s^{1/3} - \frac{4}{3}A_v(1-s)^{1/3} - C_D$ is strictly increasing with $g_{\mathrm{LO}}'(0) < 0 < g_{\mathrm{LO}}'(1)$. Bisection (up to 60 steps) finds exact rationals $0 < s_{\mathrm{lo}} < s_{\mathrm{hi}} < 1$ with $g_{\mathrm{LO}}'(s_{\mathrm{lo}}) < 0 < g_{\mathrm{LO}}'(s_{\mathrm{hi}})$, so the unique minimizer $s_*$ lies in $(s_{\mathrm{lo}}, s_{\mathrm{hi}})$. By monotonicity of each term, $g_{\mathrm{LO}}(s_*) \ge A_u s_{\mathrm{lo}}^{4/3} + A_v(1 - s_{\mathrm{hi}})^{4/3} - C_D s_{\mathrm{hi}} - C_I$, which is certified strictly positive (condition 1). Also certifies $K_{q,\mathrm{lo}} > \alpha_0 C_{\mathrm{ext},\mathrm{hi}}$, $K_{q,\mathrm{lo}} > \alpha_0 A_u$, $K_{q,\mathrm{lo}} - \alpha_0 A_u c_{0,r_s,\mathrm{lo}}^{-8/3} > 0$ (condition 2), computes exact dyadic upper bounds $L_{0,\mathrm{hi}}, L_{\mathrm{ext},\mathrm{hi}}, L_{o,\mathrm{hi}}$ and $\mathrm{sc}_{\mathrm{hi}}$ and lower bound $G_{\mathrm{lo}}$, and certifies $\pi G_{\mathrm{lo}} > \mathrm{sc}_{\mathrm{hi}}$ (condition 3).
- **[3] Upper bounds on $\theta_1$.** Converts $g_r$ and $w$ to exact `Fraction` monomials and computes $A_{1m}, A_{1p}, A_s, R_{\mathrm{tot}}$ from the recurrence of Lemma 3.3(1), cross-checking the three exact derivative identities. For each $I_j$, computes $h_{\mathrm{lo},j} \le \inf_{I_j} h$ and $w_{h,\mathrm{hi},j} \ge \int_{I_j} h(s)\,ds$ (by subdividing $I_j$ into $n_{\mathrm{hsub}} = 8$ equal subintervals). For $(r, s) \in [0, b]^2$, write $D(r, s) := \int_0^1 g_r'(s + t(r - s))\,dt \ge 0$ (equal to $(g_r(r) - g_r(s))/(r - s)$ for $r \neq s$ and $g_r'(r)$ for $r = s$). On $I_i \times I_j$ ($0 \le i \le j < i_b$) with midpoints $r_{m,i}, r_{m,j}$ and half-widths $\delta_i, \delta_j$, both $s + t(r - s)$ and $r_{m,j} + t(r_{m,i} - r_{m,j})$ lie in $[r_i, r_{j+1}]$, so with $M_2(i, j) \ge \max_{i \le k \le j} \sup_{I_k} |g_r''|$,
  $$|D(r, s) - D(r_{m,i}, r_{m,j})| \le M_2(i, j) \int_0^1 \bigl((1 - t)\delta_j + t\delta_i\bigr)\,dt = \frac{M_2(i, j)}{2}(\delta_i + \delta_j).$$
  Thus $0 \le D(r, s) \le d_{\mathrm{hi}}$, and since $z := (\psi(s) - \psi(r))/2 \in [0, \pi/4]$ and $z \mapsto \sin(z)/z$ is positive and strictly decreasing on $(0, \pi/2]$ (as $\frac{d}{dz}(\frac{\sin z}{z}) = \frac{z\cos z - \sin z}{z^2} < 0$ on $(0, \pi/2)$),
  $$\left[\frac{\sin z}{s - r}\right]^2 = \frac{\pi^2}{16} D(r, s)^2 \left(\frac{\sin z}{z}\right)^2 \le \frac{\pi^2}{16} d_{\mathrm{hi}}^2 \left(\frac{\sin z_{\min}}{z_{\min}}\right)^2$$
  whenever $z \ge z_{\min} > 0$ (and $\le \frac{\pi^2}{16} d_{\mathrm{hi}}^2$ in general, using $|\sin z| \le |z|$). For $j \ge i + 2$ with $r_{\mathrm{lo},j} > r_{\mathrm{hi},i}$, `verify.py` also takes the minimum with the separated bound $\bigl(\sin(z_{\max})/(r_{\mathrm{lo},j} - r_{\mathrm{hi},i})\bigr)^2$ (verifying $0 \le z_{\max} \le \pi/2$, where $\sin$ is increasing). For $i < i_b \le j$, $\psi(s) = \psi(b) = \pi/2$ and $s - r \ge b - r$, so $0 \le \frac{\sin z}{s - r} \le \frac{\pi}{4} D(r, b)$ (bounded by the same formula with $s = b$, $\delta_b = 0$), again intersected with the separated bound when $r_{\mathrm{lo},j} > r_{\mathrm{hi},i}$. For $i, j \ge i_b$, the integrand vanishes identically. Using that $s/(r + s)$ is nondecreasing in $s$ and nonincreasing in $r$ on $[0, 1]^2 \setminus \{(0, 0)\}$, and exploiting symmetry in $(i, j)$, `verify.py` produces exact dyadic bounds $\theta_{1,\mathrm{hi},i} \ge \sup_{r \in I_i} \theta_1(r)$ for all $0 \le i < M$.
- **[4] Barta bound, definition of $\epsilon_0$, $J_b$, and $J_o$.** Each $I_i$ ($0 \le i < i_b$) is subdivided into $n_{\mathrm{sub}} = 32$ equal subintervals $I_{i,u} = [r_{i,u}, r_{i,u+1}]$. On $I_{i,u} \cap (0, b)$, `verify.py` encloses $w(s)$ and $\pi(\mathcal{L}w)(s)$ via (3.3) (using that $s \mapsto 2 e_0 s / (1 - s^2)$ is strictly increasing on $[0, 1)$, so bounded below by its value at $s_a = r_{i,u}/b < 1$, plus `poly_eval_centered` and `xlogx_iv`), obtaining $W_{b,\mathrm{lo}} \le W_b(r)$ and, using monotonicity of $\chi_0 = \sin\psi$ and $\chi_1 = \cos\psi$ and the sign of $W_{b,\mathrm{lo}}$, a lower bound on $\chi_1(r)^2 W_b(r)$. For $\chi_0(r)^2 \frac{2}{\pi r}$, near $r = 0$ (in particular at $r_{0,0} = 0$) it uses $\sin\psi(r) \le \psi(r) = \frac{\pi}{2} r (g_r(r)/r)$, giving $\chi_0(r)^2 \frac{2}{\pi r} \le \frac{2}{\pi} r \bigl(\frac{\pi}{2} g_r(r)/r\bigr)^2$ with no $0/0$ singularity (since $g_r(r)/r$ is a polynomial and nonnegative on $(0, b]$); for $r_{i,u} > 0$ it also uses $\frac{2}{\pi} c_{0,\mathrm{hi},u}^2 / r_{i,u}$. Together with $\theta_{1,\mathrm{hi},i}$ and monotone/interval upper bounds on $\theta_{\mathrm{fe}}$ and $V_{\mathrm{LO},\alpha_0}$, this gives an exact dyadic upper bound $\mathrm{base}_{\mathrm{hi},i,u} \ge \sup_{I_{i,u} \cap (0, b)} (U_{\mathrm{base}} - \chi_1^2 W_b)$ and lower bound $e_{f,\mathrm{lo},i} \le \inf_{I_i \cap (0, b)} e_f$.

  We now **define** the piecewise-constant function $\epsilon_0 : [0, b) \to (0, \infty)$ by $\epsilon_0(r) := \varepsilon_i$ for $r \in [r_i, r_{i+1})$, where $\varepsilon_i$ is the exact dyadic number (`rad == 0`) computed in `verify.py`:
  - for $0 \le i < i_{r_z}$: $\varepsilon_i := e_{f,\mathrm{lo},i}$, after certifying $e_{f,\mathrm{lo},i} > 0$ (this establishes condition 4);
  - for $i_{r_z} \le i < i_b$: $\varepsilon_i := \mathrm{ub}\bigl(\max\{e_{f,\mathrm{lo},i}, 0\} + c_{0,\mathrm{lo},i}^2 \delta_v(t_{\mathrm{mid},i})\bigr)$ with $t_{\mathrm{mid},i} = (r_i + r_{i+1})/(2b)$, after certifying $\varepsilon_i > 0$.

  Since there are finitely many intervals ($i_b = 960$), $0 < \min_i \varepsilon_i \le \epsilon_0(r) \le \max_i \varepsilon_i < \infty$. For $i \ge i_{r_z}$ and each subinterval $I_{i,u}$, with $\mathrm{num}_{\mathrm{hi}} := \mathrm{ub}(\varepsilon_i + \mathrm{base}_{\mathrm{hi},i,u})$ (exact dyadic), `verify.py` bounds $(\varepsilon_i + U_{\mathrm{base}}(r) - \chi_1(r)^2 W_b(r))/\chi_0(r)^2$ above by $\mathrm{num}_{\mathrm{hi}}/c_{0,\mathrm{lo},u}^2$ if $\mathrm{num}_{\mathrm{hi}} \ge 0$ and by $\mathrm{num}_{\mathrm{hi}}/c_{0,\mathrm{hi},u}^2$ if $\mathrm{num}_{\mathrm{hi}} < 0$, adds $\frac{2}{\pi r_{i,u}}$, takes the positive part to get $v_{o,\mathrm{hi},u} \ge \sup_{I_{i,u} \cap [r_{\mathrm{zero}}, b)} V_{\mathrm{out}}$, and sums $4\pi \frac{r_{i,u+1}^3 - r_{i,u}^3}{3} L_{\mathrm{hi},u} v_{o,\mathrm{hi},u}^4$ to obtain $J_{b,\mathrm{hi}} \ge J_b$. Similarly, summing over $i_b \le i < M$ yields $J_{o,\mathrm{hi}} \ge J_o$. Simultaneously, `verify.py` accumulates exact dyadic upper bounds on $\int_{I_i} (1 - \chi_0(s)) h_{\mathrm{in}}(s) s^2\,ds$ and $\varepsilon_i^{-1} \int_{I_i} (1 - \chi_0(s))^2 s^2\,ds$ (using the **same** exact dyadic $\varepsilon_i$).
- **[5] Voronoi-ray integral.** For $\mu = 1/\rho \in J_m = (\mu_m, \mu_{m+1}]$, we have
  $$L_{\mathrm{ext}} V_{\mathrm{ext}}(1/\mu)^4 = \mu^4 L_{\mathrm{ext}}\left(\frac{2}{\pi} + \frac{4\mu^2}{\pi}\int_0^b \frac{(1 - \chi_0(s)) h_{\mathrm{in}}(s)\,s^2}{(1 - \mu^2 s^2)^2}\,ds\right)^4,$$
  $$\omega_{\mathrm{pt}}(1/\mu) = \mu^4 \cdot \frac{4\mu^4}{3\pi^3}\int_0^b \frac{(1 - \chi_0(s))^2}{\epsilon_0(s)}\,\frac{3 + 10\mu^2 s^2 + 3\mu^4 s^4}{(1 - \mu^2 s^2)^6}\,s^2\,ds.$$
  Since $x \mapsto (1 - x)^{-2}$ and $x \mapsto (3 + 10x + 3x^2)(1 - x)^{-6}$ are strictly increasing on $[0, 1)$, replacing $\mu$ by $\mu_{m+1}$ and $s$ by $r_{i+1}$ inside those factors on each $I_i$ (verifying $1 - \mathrm{ub}(\mu_{m+1}^2 r_{i+1}^2) > 0$) yields exact dyadic upper bounds $\bar v_{4,m}$ and $\bar\omega_m$ satisfying Lemma 7.2. Using the **same** exact dyadic $\bar v_{4,m}$ in both $\tilde F$ and $\sum_m \bar v_{4,m}(\mu_{m+1} - \mu_m)$, `verify.py` encloses $\tilde F(\mu_j)$ for $0 \le j \le P$, computes exact dyadic suffix-minimum lower bounds $F_{\min, m} := \min_{m \le j \le P} \mathrm{lb}(\tilde F(\mu_j)) \le \tilde F_{\min, m}$, and encloses `ray_gain` $= 2\pi F_{\min, 0} + 2\pi \sum_{m=0}^{P-1} F_{\min, m}(\mu_{m+1} - \mu_m)$ and `ext_full` $= 4\pi \sum_{m=0}^{P-1} \bar v_{4,m}(\mu_{m+1} - \mu_m)$.
- **[6] Final margin.** Computes `margin_lo` $= \mathrm{lb}(\text{ray\_gain} - \text{ext\_full} - J_{b,\mathrm{hi}} - J_{o,\mathrm{hi}} - \mathrm{sc}_{\mathrm{hi}}) \le \mathcal{M}$ and verifies `margin_lo > 0` (condition 5).

The certified bounds produced by `python3 -I -B verify.py` (recorded verbatim in `check_output.txt`; rounded strictly outward to the digits shown below) are:

| Quantity | Certified bound (at $\alpha_0 = 1/9$, $q = 2$) |
|---|---|
| $I(r_0)$ | $[0.665765724857 \pm 4.53 \times 10^{-13}]$ |
| $J_\varphi$ | $[0.0106151772124 \pm 3.99 \times 10^{-14}]$ |
| $B$ | $[0.000250384510604 \pm 4.79 \times 10^{-16}]$ |
| $K_{\mathrm{mag}}$ | $[2.38384536560 \pm 3.00 \times 10^{-12}]$ |
| $K_{\mathrm{mag}} / K_{\mathrm{cl}}$ | $[0.815454658978 \pm 4.20 \times 10^{-14}]$ |
| $L_0 / L_{\mathrm{cl}}$ | $[1.84416826789 \pm 7.75 \times 10^{-13}]$ |
| $K_2$ | $\ge 1.8920593205$ |
| $I_0$ | $[1.94671965716 \pm 4.08 \times 10^{-12}]$ |
| $C_D,\, C_I,\, C_{\mathrm{ext}}$ | $C_D = 9/5$, $C_I \le 0.2163021842$, $C_{\mathrm{ext}} \le 2.0163021843$ |
| $\min_{s \in [0, 1]} g_{\mathrm{LO}}(s)$ | $\ge 0.000397769 > 0$ |
| $L_0,\, L_{\mathrm{ext}},\, L_o$ | $\le 0.0077855547$, $\le 0.0113628051$, $\le 0.0129323520$ |
| $G(\alpha_0)$ | $G_{\mathrm{lo}} \ge 0.0725659524$ |
| $\pi G(\alpha_0)$ vs. $\mathrm{sc}(\alpha_0)$ | $\pi G_{\mathrm{lo}} \ge 0.2279726631 > 0.0127117242 \ge \mathrm{sc}_{\mathrm{hi}}$ |
| $K_2 - \alpha_0 A_u \chi_0(r_s)^{-8/3}$ | $\ge 1.53858041 > 0$ |
| $\theta_1$ on $I_0$, $\max_{[0,1]} \theta_1$ | $\le 0.16875803$, $\le 0.48027511$ |
| $\inf_{(0, r_{\mathrm{zero}}]} e_f$ | $\ge 0.01476919 > 0$ |
| $\inf_{(0, b)} W_b$ | $\ge -86.987011$ |
| $\epsilon_0$ range on $[0, b)$ | $\subset [0.00338523,\, 0.05892053]$ |
| $\sup_{(0, b)} V_{\mathrm{out}}$ | $\le 2.2736763$ |
| $J_b,\, J_o$ | $J_b \le 0.1657924418$, $J_o \le 0.0023703777$ |
| $\tilde F_{\min, 0}$, $\tilde F(1)$ | $\tilde F_{\min, 0} \ge 0$, $\tilde F(1) \in [0.06004010608 \pm 4.59 \times 10^{-12}]$ |
| `ray_gain`, `ext_full` | $\ge 0.2223201311$, $\le 0.0371925960$ |
| Final margin $\mathcal{M}$ | $\ge 0.0042529917 > 0$ |

(For reference, summing the rounded entries: $0.2223201311 - 0.0371925960 - 0.1657924418 - 0.0023703777 - 0.0127117242 = 0.0042529914 > 0$. The script also verifies $\alpha_0 = 1/10$ directly with margin $\ge 0.0402245$, though $\alpha_0 = 1/10$ already follows from $\alpha_0 = 1/9$.)

### 8.4. Proof of Theorem 1 and Corollary 1

*Proof of Theorem 1.* With the exact rational parameters of Section 8.2 and the piecewise-constant function $\epsilon_0$ constructed in step [4] of `verify.py`, all five hypotheses of Proposition 8.1 are rigorously certified at $\alpha_0 = 1/9$ and $q = 2$ (with $\mathcal{M} \ge 0.0042529917 > 0$). Hence for every $\alpha \in (0, 1/9]$, Proposition 8.1 gives $h_{N,K}[\Psi] > 0$ for all $N \ge 1$, $K \ge 2$, pairwise distinct $R_1, \dots, R_K$, $Z_1 = \dots = Z_K = 2/(\pi\alpha)$, and normalized $\Psi \in \mathcal{D}_N$. Lemma 4.3 then yields $h_{N,K}[\Psi] \ge 0$ for all integers $N, K \ge 0$, all pairwise distinct $R_1, \dots, R_K$, all $Z_1, \dots, Z_K > 0$ with $\alpha Z_k \le 2/\pi$, and all $\Psi \in \mathcal{Q}(T_N)$. Since $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$ was arbitrary, every $\alpha \in (0, 1/9]$ is admissible in the definition of $\alpha_c$, so $\alpha_c \ge 1/9 > 1/10$. $\square$

*Proof of Corollary 1.* (1) For every $\lambda \ge 0$ and $m \ge 0$, $\lambda \le \sqrt{\lambda^2 + m^2} \le \lambda + m$. By the spectral theorem, $\mathrm{dom}(((p+A)^2 + m^2)^{1/4}) = \mathrm{dom}(T^{1/2}) = \mathcal{Q}(T)$, so the massive and massless $N$-particle kinetic form domains coincide with $\mathcal{Q}(T_N)$, and $\sqrt{(p_j + A(x_j))^2 + m^2} - m \ge T_j - m$ as quadratic forms. Summing over $j = 1, \dots, N$ and applying Theorem 1 gives $H_{N,K}^{(m)} \ge H_{N,K} - mN \ge -mN$ on $\mathcal{Q}(T_N)$.

(2) Set $\alpha := 1/M_Z$. Since $M_Z \ge 9$, we have $0 < \alpha \le 1/9$, and for every $1 \le k \le K$, $\alpha Z_k = Z_k / M_Z \le 2/\pi$. By Theorem 1, $t_{A,N}[\Psi] + \alpha \int V_{N,K}\,|\Psi|^2 \ge 0$ for all $\Psi \in \mathcal{Q}(T_N)$. Multiplying by $M_Z = 1/\alpha > 0$ gives the claim. $\square$

---

## 9. Relation to earlier work

- **Published bounds on $\alpha_c$.** For $q = 2$ and $\alpha Z_k \le 2/\pi$ with arbitrary $A \in L^2_{\mathrm{loc}}(\mathbb{R}^3; \mathbb{R}^3)$, Frank, Lieb, and Seiringer [1, Theorem 2.1] proved $H_{N,K}^{(m)} \ge -mN$ for $q\alpha \le 1/66.5$, i.e. $\alpha \le 1/133$ for $q = 2$. Without magnetic field ($A = 0$), Lieb and Yau (1988, *Comm. Math. Phys.* 118, 177–213; not directly opened here, quoted via [1, Sec. 1]) proved $\alpha \le 1/94$, and also proved the upper bound $\alpha_c \le 128/(15\pi)$ (valid even for arbitrarily small $Z > 0$ when the particle number is large; quoted via [1, Sec. 1], alongside Daubechies and Lieb, 1983). For strictly subcritical $\alpha Z_k < 2/\pi$, Lieb, Loss, and Siedentop [2] gave a Thomas–Fermi-based proof including magnetic fields, with the allowed $\alpha$ degenerating as $\alpha Z_k \to 2/\pi$. Theorem 1 improves the general-$(N, K)$ lower bound for $q = 2$ from $1/133$ (and $1/94$ at $A = 0$) to $1/9$, a factor of $133/9 \approx 14.78$ over [1].
- **What comes from the literature and what is new here.**
  - *Magnetic kinetic Lieb–Thirring (Theorem 5.1):* The low-momentum averaging scheme is due to Frank, Hundertmark, Jex, and Nam [4, Sec. 4 and Sec. 6], who obtain $K_{3,1/2}/K_{\mathrm{cl}} \ge 0.826$ for $|p|$ ($A = 0$). Our contribution is choosing $f(t) = (1 - r_0 e^{-c/(2t^2)})_+$ so that $(1 - g(E/T))^2$ is bounded by a positive mixture of Gaussians in $T^2 = (p+A)^2$ (making the nonrelativistic diamagnetic inequality apply directly), together with the closed-form evaluation of $I(r_0)$ and $J_\varphi$ for $\varphi(\sigma) = 2(1-\sigma)^2(1+2\sigma)$ and the self-contained Lebesgue-point proof yielding $K_{\mathrm{mag}}/K_{\mathrm{cl}} \ge 0.815454$ for all $A \in L^2_{\mathrm{loc}}$. (In [1], Daubechies's 1983 dual constant $0.0258$ was used; our $L_0 \le 0.007786$ is smaller by more than a factor of $3.3$.)
  - *Ground-state representation and Barta bound (Section 3):* The ground-state representation of $|p| - \frac{2}{\pi|x|}$ is the $d = 3, s = 1/2$ case of [3, Prop. 4.1] (re-proved here directly via the symmetric radial truncation $D_\delta$). Applying a second ground-state (Barta) substitution with a positive polynomial $w$ on $[0, 1)$, computing $\mathcal{L}w$ in exact factored form, and allowing $W_b$ to become negative near $r = b$ while shifting the residual potential onto the $\chi_0$ component eliminates the need to bound sums of negative eigenvalues of the magnetic operator in $B_{b D_k}(R_k)$ (and thus avoids the factor $6(e/4)^3 \approx 1.883$ of [1, Lemma 4.2]).
  - *Electrostatics and hybrid Lieb–Oxford (Section 6):* The exact Voronoi electrostatic inequality and the lower bound $S_k \ge \pi/D_k$ (giving $\frac{z^2}{8}\sum_k D_k^{-1}$) go back to Lieb–Yau and are used in [2, Eq. (4.8)] and [1]; our Lemma 6.3 gives a short self-contained proof keeping the full integral $S_k = \int_{\Gamma_k^c} |x - R_k|^{-4}\,dx$. The elementary Lieb–Oxford step with $\mu = \mathcal{B}_1$, $\nu = \delta_0$, and monotone envelope $\zeta$ follows Lewin, Lieb, and Seiringer [5, Sec. 2 and Remark 3] (we deliberately do *not* use their numerical value $c_{\mathrm{LO}} \le 1.5765$, because [5, Sec. 5] notes that the tail and grid-discretization approximations used to evaluate it are not proved to be rigorous upper bounds). Combining deterministic inner-ball smearing $\sigma_x$ with density-scale outer smearing $\mu_x$, extracting the inner-ball Dirichlet self-energy $\frac{5}{8 D_k} Q_k^2$ by Poisson-kernel balayage, and absorbing $A_v \int \bar\sigma_k^{4/3}$ via Minkowski–Cauchy–Schwarz–Young plus screening is our adaptation.
  - *Magnetic IMS localization and Voronoi-ray matching (Section 7):* The relativistic magnetic IMS formula via $e^{-t|p+A|}$ and its iterated ball localization are due to [1, Sec. 3] and [3, Lemma B.1]; we perform the Schur and Hilbert–Schmidt bounds at finite $t > 0$ (avoiding any pointwise $t \downarrow 0$ limit of $t^{-1} k_A$) and split along the Voronoi cell $\Gamma_k$ rather than $B_k$ alone. Pairing the Hilbert–Schmidt error $\omega_{\mathrm{pt}}$ on $\Gamma_k^c$ against $G S_k$ and the saved exterior integral $L_{\mathrm{ext}} V_{\mathrm{ext}}^4$ ray by ray (Lemma 7.2) is new here and sharply reduces the localization penalty while keeping $b = 24/25$ close to $1$.
- **Concurrent open submission on PC-90641.** At the time of writing (2026-12-23), issue #5359 by `sultan11th` [7] is an open, unreviewed partial-result submission for PC-90641 (commit `ef197ae7d819ab531b951e5889fe3578a03891ab`). It reports: (1) an upper bound $\alpha_c \le 0.643$ via an explicit $N = 2, K = 3$ state at $\alpha Z = 2/\pi$ (addressing Milestone 3), (2) $N = 1, K = 2$ bounds (stable for $\alpha \le 0.71$, unstable for $\alpha \ge 0.718$), (3) stability for $K = 2$ and all $N$ when $\alpha \le 1/4$, and (4) stability for all $K$ when $N \pi \alpha \le 1$ (covering $\alpha = 1/10$ for $N \le 3$), while leaving the general-$(N, K)$ lower bound $\alpha_c \ge 1/10$ open. Our proof is independent of [7] (it does not rely on any result or code from [7]) and proves the full general-$(N, K)$ lower bound $\alpha_c \ge 1/9$. Note that for $K = 2$, [7]'s reported $\alpha \le 1/4$ is stronger than our $1/9$, and together with [7]'s reported upper bound (once independently verified) would bracket $\alpha_c \in [1/9, 0.643]$ (using only published results plus Theorem 1, $\alpha_c \in [1/9, 128/(15\pi)]$).

### References

*(Only sources directly opened and inspected are listed below; older works mentioned in the text—Kato 1978, Simon 1979 and 2005, Leinfelder–Simader 1981, Daubechies 1983, Daubechies–Lieb 1983, and Lieb–Yau 1988—are cited solely as quoted in [1]–[4].)*

1. R. L. Frank, E. H. Lieb, and R. Seiringer, *Stability of Relativistic Matter with Magnetic Fields for Nuclear Charges up to the Critical Value*, arXiv:math-ph/0610062 (2006; published in *Comm. Math. Phys.* 275 (2007), 479–489, as recorded in [6]). https://arxiv.org/abs/math-ph/0610062
2. E. H. Lieb, M. Loss, and H. Siedentop, *Stability of Relativistic Matter via Thomas–Fermi Theory*, arXiv:cond-mat/9608060 (1996; *Helv. Phys. Acta* 69 (1996), 974–984, as cited in [1]). https://arxiv.org/abs/cond-mat/9608060
3. R. L. Frank, E. H. Lieb, and R. Seiringer, *Hardy–Lieb–Thirring inequalities for fractional Schrödinger operators*, arXiv:math/0610593 (2006). https://arxiv.org/abs/math/0610593
4. R. L. Frank, D. Hundertmark, M. Jex, and P. T. Nam, *The Lieb–Thirring inequality revisited*, arXiv:1808.09017 (2018). https://arxiv.org/abs/1808.09017
5. M. Lewin, E. H. Lieb, and R. Seiringer, *Improved Lieb–Oxford bound on the indirect and exchange energies*, arXiv:2203.12473 (2022). https://arxiv.org/abs/2203.12473
6. Physics Commons problem PC-90641, proposal issue #5082 on `OpenRSI-Foundation/physics-commons` (2026). https://openrsi.foundation/openrsi-physics/#commons/p/PC-90641
7. `sultan11th`, *[PC-90641] Solution: alpha_c <= 0.643 (certified, was 2.716), and all two-nucleus systems are stable for alpha <= 1/4*, open issue #5359 on `OpenRSI-Foundation/physics-commons` (created 2026-12-23T08:39:41Z; commit `ef197ae7d819ab531b951e5889fe3578a03891ab`).
