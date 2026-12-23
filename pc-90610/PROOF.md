# Absence of Zero-Energy Flat Bands at Nonzero Same-Sublattice Tunnelling in the First-Harmonic Bistritzer--MacDonald Model (PC-90610)

## 1. Statement, conventions, and overview

We work in the exact conventions of PC-90610. Write $z = x + iy \in \mathbb{C}$, $\langle z, w \rangle = \operatorname{Re}(z \overline{w})$ for the real Euclidean pairing on $\mathbb{C}$, $\omega = e^{2\pi i/3} = -\frac{1}{2} + i\frac{\sqrt{3}}{2}$, $\Lambda = \mathbb{Z} + \omega\mathbb{Z}$, $K = 4\pi/3$, and
$$
\Lambda^\ast = \{ G \in \mathbb{C} : \langle \gamma, G \rangle \in 2\pi\mathbb{Z} \text{ for all } \gamma \in \Lambda \}.
$$
The first-harmonic tunnelling profiles are
$$
U(z) = -iK \sum_{\ell=0}^{2} \omega^\ell e^{i\langle z, \omega^\ell K \rangle},
\qquad
V(z) = \sum_{\ell=0}^{2} e^{i\langle z, \omega^\ell K \rangle}.
$$
For $s \in \{0, 1\}$, $X_s$ is the space of two-component $H^s_{\mathrm{loc}}(\mathbb{C}; \mathbb{C}^2)$ functions satisfying
$$
f(z + \gamma) = \operatorname{diag}\bigl(e^{-i\langle \gamma, K \rangle}, e^{i\langle \gamma, K \rangle}\bigr) f(z) \qquad (\gamma \in \Lambda),
$$
equipped with the $H^s$ norm on a fundamental cell $\Omega = \{ t_1 + t_2 \omega : t_1, t_2 \in [0, 1) \}$ (of area $|\Omega| = \sqrt{3}/2$). To distinguish Hilbert-space inner products from the real pairing $\langle z, w \rangle$ on $\mathbb{C}$, we denote the $L^2$ inner product on $X_0$ (and on $\ell^2$ spaces below) by $\langle f, g \rangle_2$, taken conjugate-linear in the first argument and linear in the second. With $P = -i(\partial_x + i\partial_y)$, define $D_\alpha : X_1 \to X_0$, $W : X_0 \to X_0$, and $H_k(\alpha, \lambda) : X_1 \oplus X_1 \to X_0 \oplus X_0$ by
$$
D_\alpha = \begin{pmatrix} P & \alpha U(z) \\ \alpha U(-z) & P \end{pmatrix},
\qquad
W = \begin{pmatrix} 0 & V(z) \\ V(-z) & 0 \end{pmatrix},
\qquad
H_k(\alpha, \lambda) = \begin{pmatrix} \lambda W & D_\alpha^\ast + \overline{k} I_2 \\ D_\alpha + k I_2 & \lambda W \end{pmatrix},
$$
where $D_\alpha^\ast$ is the adjoint of $D_\alpha$ with respect to $\langle \cdot, \cdot \rangle_2$ on $X_0$. A parameter $\alpha_\star$ is called *simple real magic* if $\alpha_\star \in \mathbb{R}$ and $\dim_{\mathbb{C}} \ker(D_{\alpha_\star} + k I_2) = 1$ for every $k \in \mathbb{C}$.

**Theorem 1.1.** *For every simple real magic parameter $\alpha_\star \in \mathbb{R}$,*
$$
\mathcal{F}(\alpha_\star) := \bigl\{ \lambda \in \mathbb{R} : \dim_{\mathbb{C}} \ker H_k(\alpha_\star, \lambda) \ge 1 \text{ for every } k \in \mathbb{C}/\Lambda^\ast \bigr\} = \{0\}.
$$

*Remark 1.2.* The inclusion $0 \in \mathcal{F}(\alpha_\star)$ uses $\dim_{\mathbb{C}} \ker(D_{\alpha_\star} + k I_2) = 1$ for all $k \in \mathbb{C}$, while the exclusion of every $\lambda \in \mathbb{R} \setminus \{0\}$ below evaluates the chiral operator only at $k = 0$ (using $\dim_{\mathbb{C}} \ker D_{\alpha_\star} = 1$). The proof is purely analytic and self-contained; it uses no computer-assisted bounds (only elementary inequalities verified directly in the text). The accompanying script `verify.py` is an independent check (in exact symbolic arithmetic and certified interval arithmetic) of the algebraic identities, elementary numerical bounds, and sample evaluations of the integral identities appearing in the proof.

### Notation and proof outline

Throughout, $\sigma_1 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$, $\sigma_2 = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}$, $\sigma_3 = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}$, and $J_b = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$. In a tensor product $A \otimes B$ of $2 \times 2$ matrices, the first factor acts on the two-block (sublattice) space $\mathbb{C}^2$ and the second factor acts on the two-component layer space $\mathbb{C}^2$. For a complex matrix or operator $T$, $\|T\|$ denotes the Euclidean ($\ell^2$) operator norm unless a subscript specifies the spaces. Unless noted otherwise, $\ln$ and fractional powers denote the principal branch on $\mathbb{C} \setminus (-\infty, 0]$.

The proof proceeds by contradiction. Clearly $0 \in \mathcal{F}(\alpha_\star)$. Suppose $\lambda \in \mathcal{F}(\alpha_\star) \setminus \{0\}$, and rescale by $K$, setting $c = \lambda/K$, $\kappa = 2\alpha_\star/\sqrt{3}$, and $\mu = 2c/\sqrt{3}$. By elementary sign symmetries we may assume $\alpha_\star > 0$ and $c > 0$ (Section 2).

1. *Complexification and two-center Grushin reduction (Sections 2--3).* In the Fourier basis indexed by the honeycomb lattice $\mathcal{L} \subset \mathbb{Z}[\omega]$, the rescaled row-swapped operator $\mathcal{H}(k_1, k_2)$ is complex-symmetric and must be singular for all $(k_1, k_2) \in \mathbb{C}^2$. Taking $(k_1, k_2) = (0, \overline{G})$ for large $G \in \Lambda^\ast/K$ yields a $2 \times 2$ complex-symmetric Schur complement $S(G)$ with $S_{12}(G)^2 = S_{11}(G) S_{22}(G)$ and $|S_{22}(G)| = |S_{11}(-\omega\overline{G})|$. If any formal asymptotic moment $a_m$ ($m \ge 1$) of $S_{11}(G)$ in powers of $\overline{G}^{-1}$ is nonzero (Case 1), then $|S_{11}(G) S_{22}(G)| \asymp |G|^{-2m}$ while $S_{12}(G) = O(|G|^{-m-1})$, a contradiction. If $a_m = 0$ for all $m \ge 1$ (Case 2), a symmetric $J$-step expansion in an interpolated scale of factorial weights on $\mathcal{L}$ (with $J = \lfloor \frac{2}{\sqrt{3}} |G| \ln |G| \rfloor$) gives
   $$
   |S_{11}(G)|, \, |S_{22}(G)|, \, |S_{12}(G)| \le \exp\Bigl(-\frac{4}{\sqrt{3}}(1 - \varepsilon)|G|\ln|G|\Bigr).
   $$
   For $G = G(M, q_0)$ along a zigzag direction with longitudinal shift $M \to \infty$ and fixed transverse shift $q_0 \in \mathbb{Z}$ ($M + q_0$ even, $|G| = \frac{\sqrt{3}}{2} M + O(1)$), this forces $|S_{12}(G)| \le \exp(-1.9 M \ln M)$ for all large $M$.

2. *Zigzag slicing, Wronskian, and Riccati reduction (Section 4).* Slicing $\mathcal{L}$ by $(s, q) \in \mathbb{Z}^2$ and passing to the dual transverse angle $\eta \in \mathbb{R}/2\pi\mathbb{Z}$ turns $\mathcal{H}(0, \overline{G})$ into a three-term block recurrence in $s$ with leading forward matrix $M_+ = -E \otimes \sigma_3$, $E = \begin{pmatrix} \kappa & i\mu \\ i\mu & -\kappa \end{pmatrix}$. Complex symmetry expresses $S_{12}(G)$ (up to $O(e^{-1.9 M \ln M})$) as a midpoint Wronskian $\mathcal{W}_{s_\ast}$ at $s_\ast = \lfloor M/2 \rfloor$ between the left Grushin solution $F^{(1)}[M, q_0]$ and its reflection-dual $F^{(1)}[M, -q_0]$. A backward Riccati recursion on $[S_0, M - S_0]$ eliminates the backward coupling $M_-$ at the cost of a bounded self-energy $\Sigma_s = O(\min(s, M-s)^{-1})$ and an error of order $e^{-1.05 M \ln M}$ at $s \le s_\ast + 1$.

3. *Chiral-mode tail and initial-zone WKB (Sections 5--6).* The normalized zero mode $u_0 \in \ker D_{\alpha_\star}$ has the $s \to +\infty$ asymptotic $\frac{\kappa^s}{s!} e^{\frac{\kappa}{\sqrt{3}}\sin(\eta + \pi/3)} \Phi_0(\eta + \sqrt{3}\ln s)$, where $\Phi_0$ is a nonzero entire $2\pi$-antiperiodic function (nonvanishing is proved by a two-step backward estimate using an exact-isometry weight in the transverse Fourier variable). A single rational parametrization $z(t)$ of the $2 \times 2$ transfer matrix $T_+(t) = \operatorname{diag}(t, 1-t)^{-1} E$ then propagates $F^{(1)}[M, q_0]$ from $S_0 = \lfloor \frac{\ln M}{10 \ln\ln M} \rfloor$ to $s_1 = \lfloor t_0 M \rfloor$ in all three regimes of $(\kappa, \mu)$.

4. *Off-diagonal lower bound of order $\exp(-M \ln M - O(M))$ (Sections 7--9).* In each of the three regimes $0 < \mu < \kappa$ (Section 7), $\mu = \kappa$ (Section 8), and $\mu > \kappa$ (Section 9), we prove that for a suitable fixed $q_0 \in \mathbb{Z}$ and a sequence $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$, one has $|\mathcal{W}_{s_\ast}| \ge \exp(-M_n \ln M_n - C M_n)$, contradicting $|\mathcal{W}_{s_\ast}| \le C e^{-1.9 M_n \ln M_n}$:
   - For $0 < \mu < \kappa$, $T_+(t)$ has no turning point on $[0, 1/2]$; a resonant $\tau$-flip of strength proportional to $\frac{3\kappa^2\mu}{\sqrt{\kappa^2 - \mu^2}} \sin\eta$ near $t = 1/2$ yields a nonzero leading integral of relative size $M^{-1/2}$ for some $q_0 \in \mathbb{Z}$.
   - For $\mu = \kappa$, $E = \kappa u u^T$ ($u = (1, i)^T$) has rank $1$; the recurrence collapses to a $2 \times 2$ system in $\tau$, and near $s = N = M/2$ (with $q_0 = 2$) a Laplace saddle at $\eta = \pi$ (and its parity partner $\eta = 0$) produces a leading term with relative factor $(N/2)^{3\kappa} (\ln N)^{-3/2}$ whose coefficient is evaluated explicitly by a bilateral Gamma-function sum (proved via a keyhole integral and Fourier inversion).
   - For $\mu > \kappa$, a constant null-vector basis $J_0$ of $E$ puts $T_+(t)$ in real equal-diagonal form with a single simple turning point $t_- = \frac{1 - \sqrt{1 - \kappa^2/\mu^2}}{2} \in (0, 1/2)$. After an a priori analytic-weight bound and truncation to transverse modes $|\xi| \le Q(M) = c \ln M$, discrete WKB on $[s_1, s_a]$ and $[s_b, s_\ast]$ matches through a self-contained Airy window $[s_a, s_b]$ of half-width $M^{1/3 + 1/15}$. The two resulting branches combine into an explicit Mellin-integral transport factor $g_\pm(\eta)$; if the leading integral vanished for all $q_0 \in \mathbb{Z}$ and all limit phases $\theta$ of $\sqrt{3}\ln(M\kappa/\mu) \bmod 2\pi$, combining even and odd $q_0$ and applying $\partial_x \partial_y \ln |\cdot|$ would force $\frac{\pi\kappa}{4\sinh(\pi\sqrt{3}/2)} \cos\frac{x-y}{2} = 0$, contradicting $\kappa > 0$.

---

## 2. Fourier-space representation, symmetries, and complexification

Define the rescaled reciprocal lattice and the two sublattices of the honeycomb lattice in $\mathbb{Z}[\omega]$:
$$
\Gamma^\ast := \{ a + b\omega : a, b \in \mathbb{Z},\ a + b \equiv 0 \pmod 3 \},
$$
$$
\mathcal{L}_1 := \{ a + b\omega : a, b \in \mathbb{Z},\ a + b \equiv 2 \pmod 3 \},
\qquad
\mathcal{L}_2 := \{ a + b\omega : a, b \in \mathbb{Z},\ a + b \equiv 1 \pmod 3 \},
$$
and set $\mathcal{L} := \mathcal{L}_1 \sqcup \mathcal{L}_2$. Write $d_\ell := \omega^\ell$ for $\ell \in \{0, 1, 2\}$, so $d_0 = 1$, $d_1 = \omega$, and $d_2 = \omega^2 = -1 - \omega$; each $d_\ell$ lies in $\mathcal{L}_2$. We equip $\mathcal{L}$ with the undirected bipartite graph structure in which $r_1 \in \mathcal{L}_1$ and $r_2 \in \mathcal{L}_2$ are adjacent (written $r_1 \sim r_2$) if and only if $r_1 - r_2 \in \{d_0, d_1, d_2\}$. Every vertex has degree $3$, and since $0 \notin \mathcal{L}$ and $|a + b\omega|^2 = a^2 - ab + b^2 \in \mathbb{Z}_{>0}$ for $(a, b) \neq (0, 0)$, we have $|r| \ge 1$ for all $r \in \mathcal{L}$.

**Lemma 2.1 (Fourier representation).** *We have $\Lambda^\ast = K \Gamma^\ast$. Define $e_r \in X_1$ for $r \in \mathcal{L}$ by $e_r(z) := |\Omega|^{-1/2} e^{i\langle z, rK \rangle} (1, 0)^T$ if $r \in \mathcal{L}_1$ and $e_r(z) := |\Omega|^{-1/2} e^{i\langle z, rK \rangle} (0, 1)^T$ if $r \in \mathcal{L}_2$. Then $\{e_r\}_{r \in \mathcal{L}}$ is an orthonormal basis of $X_0$, and $f = \sum_{r \in \mathcal{L}} f_r e_r$ lies in $X_1$ if and only if $\sum_{r \in \mathcal{L}} |r|^2 |f_r|^2 < \infty$ (with equivalent norm). For every $\alpha \in \mathbb{R}$, $D_\alpha$ is closed with domain $X_1$, $D_\alpha^\ast$ has domain $X_1$, and the rescaled operators $A_0 := K^{-1} D_\alpha$, $B_0 := K^{-1} D_\alpha^\ast$, and $W$ act on $f = (f_r)_{r \in \mathcal{L}}$ by*
$$
(A_0 f)_r = r f_r - i\alpha \sum_{\ell=0}^{2} d_\ell f_{r - \varepsilon(r) d_\ell},
\qquad
(B_0 f)_r = \overline{r} f_r + i\alpha \sum_{\ell=0}^{2} \overline{d_\ell} f_{r - \varepsilon(r) d_\ell},
\qquad
(W f)_r = \sum_{\ell=0}^{2} f_{r - \varepsilon(r) d_\ell},
$$
*where $\varepsilon(r) = +1$ for $r \in \mathcal{L}_1$ and $\varepsilon(r) = -1$ for $r \in \mathcal{L}_2$. Moreover, $H_{k + G K}(\alpha, \lambda)$ is unitarily equivalent to $H_k(\alpha, \lambda)$ for all $G \in \Gamma^\ast$ and $k \in \mathbb{C}$.*

*Proof.* Write any $G_0 \in \mathbb{C}$ uniquely as $G_0 = (a + b\omega) K$ with $a, b \in \mathbb{R}$. Since $\langle 1, \omega \rangle = -\frac{1}{2}$ and $K = \frac{4\pi}{3}$,
$$
\langle 1, G_0 \rangle = \frac{2\pi}{3}(2a - b), \qquad \langle \omega, G_0 \rangle = \frac{2\pi}{3}(2b - a).
$$
Thus $G_0 \in \Lambda^\ast$ if and only if $2a - b = 3m$ and $2b - a = 3n$ for some $m, n \in \mathbb{Z}$, which is equivalent to $a = 2m + n \in \mathbb{Z}$, $b = m + 2n \in \mathbb{Z}$, and $a + b = 3(m + n) \equiv 0 \pmod 3$. (Conversely, if $a, b \in \mathbb{Z}$ and $a + b = 3p$, then $2a - b = 3(a - p)$ and $2b - a = 3(b - p)$.) Hence $\Lambda^\ast = K \Gamma^\ast$.

For $f = (f^{(1)}, f^{(2)})^T$, the boundary condition of $X_s$ says precisely that $z \mapsto e^{i\langle z, K \rangle} f^{(1)}(z)$ and $z \mapsto e^{-i\langle z, K \rangle} f^{(2)}(z)$ are $\Lambda$-periodic and belong to $H^s(\mathbb{C}/\Lambda)$. Since $\{|\Omega|^{-1/2} e^{i\langle z, G K \rangle}\}_{G \in \Gamma^\ast}$ is an orthonormal basis of $L^2(\mathbb{C}/\Lambda)$, and $-1 + \Gamma^\ast = \mathcal{L}_1$, $+1 + \Gamma^\ast = \mathcal{L}_2$, the family $\{e_r\}_{r \in \mathcal{L}}$ is an orthonormal basis of $X_0$. Because $|r| \ge 1$ on $\mathcal{L}$ and $\partial_x e^{i\langle z, rK \rangle} = i K (\operatorname{Re} r) e^{i\langle z, rK \rangle}$, $\partial_y e^{i\langle z, rK \rangle} = i K (\operatorname{Im} r) e^{i\langle z, rK \rangle}$, the $H^1(\Omega)$ norm is equivalent to $(\sum_{r \in \mathcal{L}} |r|^2 |f_r|^2)^{1/2}$.

We compute $P e^{i\langle z, rK \rangle} = -i(iK \operatorname{Re} r - K \operatorname{Im} r) e^{i\langle z, rK \rangle} = r K e^{i\langle z, rK \rangle}$. For $r_2 \in \mathcal{L}_2$, $r_2 + d_\ell \in \mathcal{L}_1$, so $K^{-1} U(z) e^{i\langle z, r_2 K \rangle} = -i \sum_{\ell=0}^2 d_\ell e^{i\langle z, (r_2 + d_\ell) K \rangle}$; thus for $r \in \mathcal{L}_1$, the $e_r$-coefficient of $K^{-1} \alpha U f^{(2)}$ is $-i\alpha \sum_{\ell=0}^2 d_\ell f_{r - d_\ell}$. For $r_1 \in \mathcal{L}_1$, $r_1 - d_\ell \in \mathcal{L}_2$, so $K^{-1} U(-z) e^{i\langle z, r_1 K \rangle} = -i \sum_{\ell=0}^2 d_\ell e^{i\langle z, (r_1 - d_\ell) K \rangle}$; thus for $r \in \mathcal{L}_2$, the $e_r$-coefficient of $K^{-1} \alpha U(-z) f^{(1)}$ is $-i\alpha \sum_{\ell=0}^2 d_\ell f_{r + d_\ell}$. The same calculation with $-i d_\ell$ replaced by $1$ gives the formula for $W$ (in particular $D_\alpha$ and $W$ preserve the boundary condition of $X_0$).

The diagonal operator $P_0 := K^{-1} D_0$ maps $f_r \mapsto r f_r$ and is closed with domain $X_1$, and its adjoint $P_0^\ast$ has domain $X_1$ and maps $f_r \mapsto \overline{r} f_r$. Since $A_0 - P_0$ is bounded on $X_0$ (with norm at most $3|\alpha|$ by Schur's test, as every vertex has degree $3$ and $|d_\ell| = 1$), $A_0$ is closed with domain $X_1$ and $B_0 = A_0^\ast = P_0^\ast + (A_0 - P_0)^\ast$ has domain $X_1$. For each edge $r_1 \in \mathcal{L}_1$, $r_2 = r_1 - d_\ell \in \mathcal{L}_2$, the matrix entries are $\langle e_{r_1}, (A_0 - P_0) e_{r_2} \rangle_2 = \langle e_{r_2}, (A_0 - P_0) e_{r_1} \rangle_2 = -i\alpha d_\ell$, so taking the conjugate transpose yields $+i\alpha \overline{d_\ell}$ in both positions, giving the formula for $B_0$.

Finally, for $G \in \Gamma^\ast$, define the unitary shift $T_G$ on $X_0$ (preserving $X_1$) by $(T_G f)(z) := e^{-i\langle z, G K \rangle} f(z)$, equivalently $(T_G f)_r = f_{r + G}$ (since $T_G e_r = e_{r - G}$ and $G \in \Gamma^\ast$ preserves $\mathcal{L}_1$ and $\mathcal{L}_2$). Then $T_G^{-1} = T_{-G}$, $T_G^{-1} (A_0 + G) T_G = A_0$, $T_G^{-1} (B_0 + \overline{G}) T_G = B_0$, and $T_G^{-1} W T_G = W$. Hence $\operatorname{diag}(T_G, T_G)^{-1} H_{k + G K}(\alpha, \lambda) \operatorname{diag}(T_G, T_G) = H_k(\alpha, \lambda)$. $\square$

Henceforth we identify $X_0$ with $\ell^2(\mathcal{L})$ and $X_1$ with $\ell^2_1(\mathcal{L}) := \{ f \in \ell^2(\mathcal{L}) : \sum_{r \in \mathcal{L}} |r|^2 |f_r|^2 < \infty \}$. Denote entrywise complex conjugation by $(\overline{f})_r := \overline{f_r}$, and define the symmetric $\mathbb{C}$-bilinear pairing
$$
(f, g) := \sum_{r \in \mathcal{L}} f_r g_r = \langle \overline{f}, g \rangle_2 \qquad (f, g \in X_0),
$$
and similarly $((\phi_1, \psi_1), (\phi_2, \psi_2)) := (\phi_1, \phi_2) + (\psi_1, \psi_2)$ on $X_0 \oplus X_0$. From Lemma 2.1, for all $f, g \in X_1$:
$$
(f, A_0 g) = (A_0 f, g), \qquad (f, B_0 g) = (B_0 f, g), \qquad (f, W g) = (W f, g),
$$
and $B_0 f = \overline{A_0 \overline{f}}$, $W = W^\ast$, $\overline{W f} = W \overline{f}$, $\|W\| \le 3$, and $\|A_0 - P_0\| = \|B_0 - P_0^\ast\| \le 3|\alpha|$.

For $(k_1, k_2) \in \mathbb{C}^2$ and $c \in \mathbb{R}$, define $\mathcal{H}(k_1, k_2) : X_1 \oplus X_1 \to X_0 \oplus X_0$ by
$$
\mathcal{H}(k_1, k_2) := \begin{pmatrix} A_0 + k_1 & c W \\ c W & B_0 + k_2 \end{pmatrix}.
$$
Then $(F_1, \mathcal{H}(k_1, k_2) F_2) = (\mathcal{H}(k_1, k_2) F_1, F_2)$ for all $F_1, F_2 \in X_1 \oplus X_1$. For every $k \in \mathbb{C}$, swapping the two block rows of $K^{-1} H_{k K}(\alpha, c K)$ gives $\mathcal{H}(k, \overline{k})$, so $\ker \mathcal{H}(k, \overline{k}) = \ker H_{k K}(\alpha, c K)$.

**Lemma 2.2 (Sign reduction and complexification).**
1. *For every simple real magic $\alpha_\star \in \mathbb{R}$, we have $0 \in \mathcal{F}(\alpha_\star)$ and $\alpha_\star \neq 0$. Moreover, $-\alpha_\star$ is also simple real magic, and $\mathcal{F}(-\alpha_\star) = \mathcal{F}(\alpha_\star) = -\mathcal{F}(\alpha_\star)$.*
2. *If $\lambda = c K \in \mathcal{F}(\alpha_\star)$, then (with $\alpha = \alpha_\star$) $\ker \mathcal{H}(k_1, k_2) \neq \{0\}$ for every $(k_1, k_2) \in \mathbb{C}^2$.*

*Proof.* (1) At $\lambda = 0$, for every $k \in \mathbb{C}$ any nonzero $u \in \ker(D_{\alpha_\star} + k I_2)$ satisfies $H_k(\alpha_\star, 0)(u, 0)^T = 0$, so $0 \in \mathcal{F}(\alpha_\star)$. At $\alpha = 0$, $P_0 : X_1 \to X_0$ is injective since $|r| \ge 1$ for all $r \in \mathcal{L}$, so $\dim \ker D_0 = 0$ and $\alpha_\star \neq 0$. Define the unitary involution $\Sigma$ on $X_0$ (preserving $X_1$) by $(\Sigma f)_r := \varepsilon(r) f_r$. Then $\Sigma D_\alpha \Sigma = D_{-\alpha}$ (so $\dim \ker(D_{-\alpha_\star} + k I_2) = \dim \ker(D_{\alpha_\star} + k I_2) = 1$ for all $k$), $\Sigma D_\alpha^\ast \Sigma = D_{-\alpha}^\ast$, and $\Sigma W \Sigma = -W$. Thus $\operatorname{diag}(\Sigma, \Sigma) H_k(\alpha, \lambda) \operatorname{diag}(\Sigma, \Sigma) = H_k(-\alpha, -\lambda)$, while $\operatorname{diag}(I, -I) H_k(\alpha, \lambda) \operatorname{diag}(I, -I) = -H_k(\alpha, -\lambda)$. This gives $\mathcal{F}(\alpha_\star) = -\mathcal{F}(\alpha_\star) = \mathcal{F}(-\alpha_\star)$.

(2) Fix any $R > 0$ and choose $L := 2(R + 3|\alpha_\star| + 3|c| + 1)$. Let $\Pi_L$ be the orthogonal projection on $X_0 \oplus X_0$ onto the finite-dimensional subspace supported on $\{ r \in \mathcal{L} : |r| \le L \}$, and set $\Pi_L^\perp := I - \Pi_L$. Let $\mathcal{H}_0 := \operatorname{diag}(P_0, P_0^\ast)$. For all $(k_1, k_2) \in \mathbb{C}^2$ with $\max(|k_1|, |k_2|) < R$, the bounded operator $\mathcal{V}(k_1, k_2) := \mathcal{H}(k_1, k_2) - \mathcal{H}_0$ satisfies $\|\mathcal{V}(k_1, k_2)\| \le R + 3|\alpha_\star| + 3|c| < L/2$, while on $\operatorname{ran} \Pi_L^\perp$ the diagonal operator $\mathcal{H}_0$ is invertible with $\|(\Pi_L^\perp \mathcal{H}_0 \Pi_L^\perp)^{-1}\| \le L^{-1}$. Hence
$$
\Pi_L^\perp \mathcal{H}(k_1, k_2) \Pi_L^\perp = \bigl(I + \Pi_L^\perp \mathcal{V}(k_1, k_2) \Pi_L^\perp (\Pi_L^\perp \mathcal{H}_0 \Pi_L^\perp)^{-1}\bigr) \Pi_L^\perp \mathcal{H}_0 \Pi_L^\perp
$$
is invertible from $\Pi_L^\perp (X_1 \oplus X_1)$ onto $\Pi_L^\perp (X_0 \oplus X_0)$ by a convergent Neumann series, and its inverse $R_L(k_1, k_2)$ depends holomorphically on $(k_1, k_2)$ (as a bounded operator on $\Pi_L^\perp(X_0 \oplus X_0)$). Writing $F = F_0 + F_\perp$ with $F_0 \in \operatorname{ran} \Pi_L$ and $F_\perp \in \Pi_L^\perp(X_1 \oplus X_1)$, the equation $\mathcal{H}(k_1, k_2) F = 0$ is equivalent to $F_\perp = -R_L(k_1, k_2) \Pi_L^\perp \mathcal{V}(k_1, k_2) F_0$ and $M_L(k_1, k_2) F_0 = 0$, where
$$
M_L(k_1, k_2) := \Pi_L \mathcal{H}(k_1, k_2) \Pi_L - \Pi_L \mathcal{V}(k_1, k_2) \Pi_L^\perp R_L(k_1, k_2) \Pi_L^\perp \mathcal{V}(k_1, k_2) \Pi_L
$$
is a finite-dimensional matrix with holomorphic entries. Thus $\ker \mathcal{H}(k_1, k_2) \neq \{0\}$ if and only if $\det M_L(k_1, k_2) = 0$.

On the polydisc $D_R := \{ (k_x, k_y) \in \mathbb{C}^2 : |k_x| < R/2,\ |k_y| < R/2 \}$, we have $|k_x \pm i k_y| < R$, so $f(k_x, k_y) := \det M_L(k_x + i k_y, k_x - i k_y)$ is holomorphic in each variable. For $(k_x, k_y) \in (-R/2, R/2)^2$, setting $k = k_x + i k_y$ gives $k_x - i k_y = \overline{k}$, and since $\lambda \in \mathcal{F}(\alpha_\star)$ (and $\dim \ker H_{k K}$ depends only on $k K \bmod \Lambda^\ast$ by Lemma 2.1), we have $f(k_x, k_y) = 0$. For each fixed $k_y \in (-R/2, R/2)$, the one-variable identity theorem yields $f(k_x, k_y) = 0$ for all $|k_x| < R/2$; then for each fixed $|k_x| < R/2$, the identity theorem in $k_y$ yields $f(k_x, k_y) = 0$ for all $|k_y| < R/2$. Given any $(k_1, k_2) \in \mathbb{C}^2$, choosing $k_x = (k_1 + k_2)/2$, $k_y = (k_1 - k_2)/(2i)$, and $R > 2(|k_x| + |k_y| + 1)$ gives $\ker \mathcal{H}(k_1, k_2) \neq \{0\}$. $\square$

We also record the reflection symmetry connecting $A_0$ and $B_0$. For $r = a + b\omega \in \mathcal{L}$, note that $\omega \overline{r} = \omega(a + b\overline{\omega}) = b + a\omega \in \mathcal{L}$ preserves $a + b$ and hence preserves both $\mathcal{L}_1$ and $\mathcal{L}_2$, and satisfies $\omega \overline{(\omega \overline{r})} = r$. Moreover, $\omega \overline{d_0} = d_1$, $\omega \overline{d_1} = d_0$, and $\omega \overline{d_2} = d_2$. Define the real unitary involution $Q$ on $X_0$ (preserving $X_1$) by
$$
(Q f)_r := \varepsilon(r) f_{\omega \overline{r}} \qquad (r \in \mathcal{L}).
$$
For $G \in \Gamma^\ast$, set $G' := -\omega \overline{G} \in \Gamma^\ast$ (if $G = a + b\omega$, then $G' = -b - a\omega$, so $(G')' = G$ and $|G'| = |G|$), and define the real unitary operator $Q_G := T_G Q$.

**Lemma 2.3 (Reflection symmetry).** *We have $Q^2 = I$, $Q^\ast = Q$, $Q A_0 Q = \omega B_0$, $Q B_0 Q = \overline{\omega} A_0$, and $Q W Q = -W$. For every $G \in \Gamma^\ast$, $Q_G^{-1} = Q_G^\ast = Q T_{-G} = T_{G'} Q$, and*
$$
Q_G^{-1} (B_0 + \overline{G}) Q_G = \overline{\omega} A_0,
\qquad
Q_G^{-1} A_0 Q_G = \omega (B_0 + \overline{G'}),
\qquad
Q_G^{-1} W Q_G = -W.
$$

*Proof.* Since $\varepsilon(\omega \overline{r}) = \varepsilon(r)$ and $r \mapsto \omega \overline{r}$ is an involution on $\mathcal{L}$, $Q$ is real, unitary, and satisfies $Q^2 = I$. For $f \in X_1$ and $r \in \mathcal{L}$, as $\varepsilon(\omega \overline{r} - \varepsilon(r) d_\ell) = -\varepsilon(r)$ and $\omega \overline{d_\ell}$ permutes $\{d_0, d_1, d_2\}$,
$$
(Q A_0 Q f)_r = \omega \overline{r} f_r + i\alpha \sum_{\ell=0}^{2} d_\ell f_{r - \varepsilon(r) \omega \overline{d_\ell}} = \omega \overline{r} f_r + i\alpha \sum_{j=0}^{2} \omega \overline{d_j} f_{r - \varepsilon(r) d_j} = \omega (B_0 f)_r,
$$
where we substituted $d_j = \omega \overline{d_\ell}$ (so $d_\ell = \omega \overline{d_j}$). Conjugating by $Q$ gives $Q B_0 Q = \overline{\omega} A_0$. Replacing $-i\alpha d_\ell$ by $1$ (and dropping the diagonal) gives $(Q W Q f)_r = -\sum_{\ell=0}^2 f_{r - \varepsilon(r) \omega \overline{d_\ell}} = -(W f)_r$.

For $G \in \Gamma^\ast$, $(Q T_{-G} f)_r = \varepsilon(r) f_{\omega \overline{r} - G} = \varepsilon(r + G') f_{\omega \overline{(r + G')}} = (T_{G'} Q f)_r$, because $\omega \overline{G'} = \omega(-\overline{\omega} G) = -G$ and $\varepsilon(r + G') = \varepsilon(r)$. Using $T_{-G}(B_0 + \overline{G}) T_G = B_0$ and $T_{-G} A_0 T_G = A_0 - G$, we obtain $Q_G^{-1}(B_0 + \overline{G}) Q_G = Q B_0 Q = \overline{\omega} A_0$ and
$$
Q_G^{-1} A_0 Q_G = Q (A_0 - G) Q = \omega B_0 - G = \omega (B_0 - \overline{\omega} G) = \omega (B_0 + \overline{G'}),
$$
since $\overline{G'} = -\overline{\omega} G$. Finally, $Q_G^{-1} W Q_G = Q T_{-G} W T_G Q = Q W Q = -W$. $\square$

---

## 3. Two-center Grushin reduction and factorial-weight upper bounds

From now on, by Lemma 2.2(1), we fix a simple real magic parameter $\alpha = \alpha_\star > 0$ and assume for contradiction that there exists $\lambda = c K \in \mathcal{F}(\alpha)$ with $c > 0$. By Lemma 2.2(2), $\ker \mathcal{H}(0, \overline{G}) \neq \{0\}$ for every $G \in \Gamma^\ast$.

### 3.1. The two-center Grushin problem at $k = 0$

Since $P_0 : X_1 \to X_0$ is boundedly invertible and $P_0^{-1} : X_0 \to X_0$ is compact (as $|r|^{-1} \to 0$ as $|r| \to \infty$), $A_0 P_0^{-1} = I + (A_0 - P_0) P_0^{-1}$ is Fredholm of index $0$ on $X_0$. Hence $A_0 : X_1 \to X_0$ has closed range, and $\operatorname{ran} A_0 = (\ker B_0)^\perp$. By hypothesis, $\dim_{\mathbb{C}} \ker A_0 = 1$. Fix $u_0 \in \ker A_0$ with $\|u_0\|_2 = 1$, and set $v_0 := \overline{u_0} \in X_1$. Since $B_0 f = \overline{A_0 \overline{f}}$, we have $\ker B_0 = \mathbb{C} v_0$ and $\|v_0\|_2 = 1$.

By Lemma 2.3, $A_0 (Q v_0) = \omega Q B_0 v_0 = 0$ and $\|Q v_0\|_2 = 1$, so there exists a unique $\omega_0 \in \mathbb{C}$ with $|\omega_0| = 1$ such that
$$
Q v_0 = \omega_0 u_0, \qquad Q u_0 = \overline{\omega_0} v_0.
$$

Let $P_1, Q_1$ be the orthogonal projections on $X_0$ onto $\{u_0\}^\perp$ and $\{v_0\}^\perp$, respectively. Since $A_0 : P_1 X_1 \to Q_1 X_0$ is a continuous bijection between Hilbert spaces, the bounded inverse theorem gives a bounded inverse; extending it by $0$ on $\mathbb{C} v_0$ defines the pseudoinverse $R_0 : X_0 \to X_0$ (mapping $X_0$ boundedly into $X_1$, hence compact on $X_0$) satisfying
$$
R_0 = P_1 R_0 Q_1, \qquad A_0 R_0 = Q_1, \qquad R_0 A_0 = P_1 \text{ on } X_1.
$$
Its adjoint $R_0^\ast : X_0 \to X_0$ is compact, maps $X_0$ boundedly into $X_1$, and satisfies $R_0^\ast = Q_1 R_0^\ast P_1$, $B_0 R_0^\ast = P_1$, and $R_0^\ast B_0 = Q_1$ on $X_1$. (Indeed, set $S f := \overline{R_0 \overline{f}}$. Since $\overline{P_1 \overline{f}} = Q_1 f$, $\overline{Q_1 \overline{f}} = P_1 f$, and $B_0 h = \overline{A_0 \overline{h}}$, $S$ maps $X_0$ boundedly into $Q_1 X_1$ and satisfies $S = Q_1 S P_1$, $B_0 S = P_1$, and $S B_0 = Q_1$ on $X_1$. For all $f, g \in X_0$, $\langle S f, g \rangle_2 = \langle S f, A_0 R_0 g \rangle_2 = \langle B_0 S f, R_0 g \rangle_2 = \langle f, R_0 g \rangle_2$, so $R_0^\ast = S$, and hence $(f, R_0 g) = (R_0 f, g)$.)

For $G \in \Gamma^\ast$, note that $B_0 + \overline{G} = T_G B_0 T_G^{-1}$ has kernel $\mathbb{C} T_G v_0$ and cokernel (kernel of $(B_0 + \overline{G})^\ast = A_0 + G$) equal to $\mathbb{C} T_G u_0$. Define the orthogonal projections
$$
P_2 := I - |T_G v_0\rangle \langle T_G v_0|_2 = T_G Q_1 T_G^{-1},
\qquad
Q_2 := I - |T_G u_0\rangle \langle T_G u_0|_2 = T_G P_1 T_G^{-1},
$$
and the operator $\mathcal{T} := c^2 W R_0 W - B_0 : X_1 \to X_0$, with formal adjoint $\mathcal{T}^\ast = c^2 W R_0^\ast W - A_0 : X_1 \to X_0$ (indeed $\langle \mathcal{T}^\ast g, f \rangle_2 = \langle g, \mathcal{T} f \rangle_2$ for all $f, g \in X_1$). Set $K_2 := Q_2 (\overline{G} - \mathcal{T}) P_2 : P_2 X_1 \to Q_2 X_0$.

**Lemma 3.1 (Two-center Grushin reduction).** *There exists $G_{\min} > 0$ such that for all $G \in \Gamma^\ast$ with $|G| \ge G_{\min}$:*
1. *$K_2 : P_2 X_1 \to Q_2 X_0$ is invertible, and its inverse $K_2^{-1} : Q_2 X_0 \to P_2 X_1 \subset P_2 X_0$ satisfies $\|K_2^{-1}\|_{Q_2 X_0 \to P_2 X_0} \le 2 \|R_0\|$. Similarly, $K_2^\ast := P_2 (G - \mathcal{T}^\ast) Q_2 : Q_2 X_1 \to P_2 X_0$ is invertible with $\|(K_2^\ast)^{-1}\|_{P_2 X_0 \to Q_2 X_0} \le 2 \|R_0\|$, and $\langle (K_2^\ast)^{-1} h_1, h_2 \rangle_2 = \langle h_1, K_2^{-1} h_2 \rangle_2$ for all $h_1 \in P_2 X_0$, $h_2 \in Q_2 X_0$.*
2. *For every $(z_1, z_2) \in \mathbb{C}^2$, there exist a unique $F = (\phi, \psi) \in X_1 \oplus X_1$ and a unique $(w_1, w_2) \in \mathbb{C}^2$ such that*
   $$
   \mathcal{H}(0, \overline{G}) F = (w_1 v_0, w_2 T_G u_0), \qquad \langle u_0, \phi \rangle_2 = z_1, \qquad \langle T_G v_0, \psi \rangle_2 = z_2.
   $$
   *Writing $F^{(1)}(G) = (\phi^{(1)}, \psi^{(1)})$ for $(z_1, z_2) = (1, 0)$ and $F^{(2)}(G) = (\phi^{(2)}, \psi^{(2)})$ for $(z_1, z_2) = (0, 1)$, the linear map $(z_1, z_2)^T \mapsto (w_1, w_2)^T$ has matrix $S(G) = (S_{ij}(G))_{1 \le i, j \le 2}$ satisfying*
   $$
   \psi^{(1)} = -c K_2^{-1} Q_2 W u_0, \qquad \phi^{(1)} = u_0 - c R_0 W \psi^{(1)},
   $$
   $$
   S_{11}(G) = -c^2 \langle W v_0, K_2^{-1} Q_2 W u_0 \rangle_2, \qquad S_{21}(G) = c \langle T_G u_0, W \phi^{(1)} \rangle_2.
   $$
3. *We have $S_{12}(G) = S_{21}(G)$, $S_{22}(G) = \omega_0^2 \overline{\omega} S_{11}(G')$, $S_{12}(G) = -S_{21}(G')$, and*
   $$
   F^{(2)}(G) = \omega_0 \bigl(-\overline{\omega} Q_G \psi^{(1)}(G'), \, Q_G \phi^{(1)}(G')\bigr).
   $$
   *Moreover, $\det S(G) = 0$, so $|S_{12}(G)|^2 = |S_{11}(G)| \, |S_{11}(G')|$.*

*Proof.* (1) We first show $\|T_G R_0^\ast T_G^{-1} W R_0\| \to 0$ as $|G| \to \infty$. Let $\chi_L$ be the orthogonal projection on $X_0$ onto $\{r \in \mathcal{L} : |r| \le L\}$. Since $R_0$ and $R_0^\ast$ are compact and $\chi_L \to I$ strongly, given $\eta > 0$ we may pick $L$ so that $\|(I - \chi_L) R_0\| < \eta$ and $\|R_0^\ast (I - \chi_L)\| = \|(I - \chi_L) R_0\| < \eta$. For $|G| > 2L + 1$, if $|r| \le L$ and $r' \sim r$, then $|r'| \le L + 1$, so $W \chi_L f$ is supported on $\{|r'| \le L + 1\}$; for $|s| \le L$ we have $|s - G| \ge |G| - L > L + 1$, and since $(T_G^{-1} h)_s = h_{s - G}$, this gives $\chi_L T_G^{-1} W \chi_L = 0$. Therefore
$$
\|T_G R_0^\ast T_G^{-1} W R_0\| \le \|R_0^\ast (I - \chi_L)\| \|W\| \|R_0\| + \|R_0^\ast\| \|W\| \|(I - \chi_L) R_0\| \le 6 \eta \|R_0\|.
$$
Choose $G_{\min} > 0$ so that $c^2 \|T_G R_0^\ast T_G^{-1} W R_0\| \|W\| \le \frac{1}{2}$ for all $|G| \ge G_{\min}$. Set $R_2 := T_G R_0^\ast T_G^{-1}$, which maps $Q_2 X_0$ boundedly into $P_2 X_1$ with $\|R_2\| = \|R_0\|$, satisfies $Q_2 (B_0 + \overline{G}) R_2 = Q_2$, and $R_2 Q_2 (B_0 + \overline{G}) = P_2$ on $P_2 X_1$. Since $\overline{G} - \mathcal{T} = (B_0 + \overline{G}) - c^2 W R_0 W$, on $P_2 X_1$ we have
$$
R_2 K_2 = I_{P_2 X_0} - E_G, \qquad E_G := c^2 R_2 W R_0 W P_2,
$$
with $\|E_G\| \le \frac{1}{2}$ (noting $R_2 Q_2 = R_2$). Thus $I - E_G$ is invertible on $P_2 X_0$ with $\|(I - E_G)^{-1}\| \le 2$. Since $E_G$ maps $P_2 X_0$ into $P_2 X_1$, $(I - E_G)^{-1} R_2 = R_2 + E_G (I - E_G)^{-1} R_2$ maps $Q_2 X_0$ into $P_2 X_1$. For any $h \in Q_2 X_0$, setting $y = (I - E_G)^{-1} R_2 h \in P_2 X_1$ gives $R_2 (K_2 y - h) = (I - E_G) y - R_2 h = 0$, and since $R_2$ is injective on $Q_2 X_0$ (as $Q_2(B_0 + \overline{G}) R_2 = Q_2$), $K_2 y = h$. Conversely, $K_2 y = 0$ implies $(I - E_G) y = 0$, so $y = 0$. Hence $K_2^{-1} = (I - E_G)^{-1} R_2$ and $\|K_2^{-1}\| \le 2 \|R_0\|$.

Similarly, $R_2^\ast = T_G R_0 T_G^{-1}$ satisfies $R_2^\ast K_2^\ast = I_{Q_2 X_0} - \widetilde{E}_G$ on $Q_2 X_1$ with $\widetilde{E}_G = c^2 R_2^\ast W R_0^\ast W Q_2$ and $\|\widetilde{E}_G\| \le c^2 \|R_0^\ast T_G^{-1} W R_0\| \|W\| \le \frac{1}{2}$ (since $R_0 T_G^{-1} W R_0^\ast f = \overline{R_0^\ast T_G^{-1} W R_0 \overline{f}}$), giving $(K_2^\ast)^{-1} = (I - \widetilde{E}_G)^{-1} R_2^\ast$ with norm at most $2\|R_0\|$. For $h_1 \in P_2 X_0$, $h_2 \in Q_2 X_0$, putting $z = (K_2^\ast)^{-1} h_1 \in Q_2 X_1$ and $y = K_2^{-1} h_2 \in P_2 X_1$ gives $\langle z, h_2 \rangle_2 = \langle z, (\overline{G} - \mathcal{T}) y \rangle_2 = \langle (G - \mathcal{T}^\ast) z, y \rangle_2 = \langle h_1, y \rangle_2$.

(2) Write $\phi = z_1 u_0 + \phi_\perp$ ($\phi_\perp \in P_1 X_1$) and $\psi = z_2 T_G v_0 + \psi_\perp$ ($\psi_\perp \in P_2 X_1$). Since $A_0 u_0 = 0$ and $\operatorname{ran} A_0 = Q_1 X_0$, the first equation $A_0 \phi + c W \psi = w_1 v_0$ is equivalent to $\phi_\perp = -c R_0 W \psi$ and $w_1 = c \langle v_0, W \psi \rangle_2$. Substituting $\phi$ into the second equation $c W \phi + (B_0 + \overline{G}) \psi = w_2 T_G u_0$ and using $(B_0 + \overline{G}) T_G v_0 = 0$ and $\operatorname{ran}(B_0 + \overline{G}) = Q_2 X_0$, we get the equivalent pair
$$
K_2 \psi_\perp = -Q_2 \bigl(z_1 c W u_0 - z_2 c^2 W R_0 W T_G v_0\bigr),
\qquad
w_2 = c \langle T_G u_0, W \phi \rangle_2.
$$
By (1), $\psi_\perp$ (and hence $\phi_\perp, w_1, w_2$) is uniquely determined and linear in $(z_1, z_2)$. Setting $(z_1, z_2) = (1, 0)$ yields the stated formulas for $\psi^{(1)}, \phi^{(1)}, S_{11}(G), S_{21}(G)$ (using $W = W^\ast$).

(3) Since $\overline{v_0} = u_0$ and $\overline{T_G u_0} = T_G v_0$, complex symmetry of $\mathcal{H}(0, \overline{G})$ gives
$$
S_{21}(G) = S_{11}(G) \langle u_0, \phi^{(2)} \rangle_2 + S_{21}(G) \langle T_G v_0, \psi^{(2)} \rangle_2 = (F^{(2)}, \mathcal{H}(0, \overline{G}) F^{(1)})
$$
$$
= (\mathcal{H}(0, \overline{G}) F^{(2)}, F^{(1)}) = S_{12}(G) \langle u_0, \phi^{(1)} \rangle_2 + S_{22}(G) \langle T_G v_0, \psi^{(1)} \rangle_2 = S_{12}(G).
$$
Next, $|G'| = |G| \ge G_{\min}$. Write $(\phi', \psi') := F^{(1)}(G')$ and set $\widetilde{F} = (\widetilde{\phi}, \widetilde{\psi}) := \omega_0 (-\overline{\omega} Q_G \psi', Q_G \phi') \in X_1 \oplus X_1$. By Lemma 2.3 and $Q_G T_{G'} = T_G Q T_{G'} = Q$,
$$
A_0 \widetilde{\phi} + c W \widetilde{\psi} = \omega_0 Q_G \bigl(-(B_0 + \overline{G'}) \psi' - c W \phi'\bigr) = -\omega_0 S_{21}(G') Q_G T_{G'} u_0 = -\omega_0 S_{21}(G') \overline{\omega_0} v_0 = -S_{21}(G') v_0,
$$
$$
c W \widetilde{\phi} + (B_0 + \overline{G}) \widetilde{\psi} = \omega_0 \overline{\omega} Q_G \bigl(c W \psi' + A_0 \phi'\bigr) = \omega_0 \overline{\omega} S_{11}(G') T_G Q v_0 = \omega_0^2 \overline{\omega} S_{11}(G') T_G u_0.
$$
Also $\langle u_0, \widetilde{\phi} \rangle_2 = -\omega_0 \overline{\omega} \langle Q_G^{-1} u_0, \psi' \rangle_2 = -\omega_0 \overline{\omega} \langle \overline{\omega_0} T_{G'} v_0, \psi' \rangle_2 = 0$ and $\langle T_G v_0, \widetilde{\psi} \rangle_2 = \omega_0 \langle Q v_0, \phi' \rangle_2 = \omega_0 \langle \omega_0 u_0, \phi' \rangle_2 = 1$. By uniqueness in (2), $\widetilde{F} = F^{(2)}(G)$, $S_{12}(G) = -S_{21}(G')$, and $S_{22}(G) = \omega_0^2 \overline{\omega} S_{11}(G')$.

Finally, pick a nonzero $F = (\phi, \psi) \in \ker \mathcal{H}(0, \overline{G})$ and set $z_1 = \langle u_0, \phi \rangle_2$, $z_2 = \langle T_G v_0, \psi \rangle_2$. By uniqueness in (2), $(z_1, z_2) \neq (0, 0)$ (otherwise $F = 0$) and $S(G)(z_1, z_2)^T = (0, 0)^T$. Thus $\det S(G) = 0$, giving $S_{12}(G)^2 = S_{11}(G) S_{22}(G)$ and $|S_{12}(G)|^2 = |S_{11}(G)| \, |S_{11}(G')|$. $\square$

### 3.2. Zigzag coordinates, graph distance, and factorial weights

For every $r = a + b\omega \in \mathcal{L}$, define integers $s(r) := b - a$ and $q(r)$ by $a + b = 3 q(r) - 1$ if $r \in \mathcal{L}_1$, and $a + b = 3 q(r) - 2$ if $r \in \mathcal{L}_2$. Since $2a = (a + b) - (b - a)$ is even, $s + q$ is odd for $r \in \mathcal{L}_1$ and even for $r \in \mathcal{L}_2$. Conversely, every $(s, q) \in \mathbb{Z}^2$ determines a unique $r = r(s, q) \in \mathcal{L}$ via $a + b = 3q - 1$ (if $s + q$ is odd) or $3q - 2$ (if $s + q$ is even), with $a = \frac{1}{2}((a+b) - s)$ and $b = \frac{1}{2}((a+b) + s)$. Using $1 + \omega = e^{i\pi/3}$ and $\omega - 1 = i\sqrt{3} e^{i\pi/3}$, we have
$$
r(s, q) = e^{i\pi/3} \Bigl(\frac{a + b}{2} + i \frac{\sqrt{3}}{2} s\Bigr).
$$
In particular, $r(1, 0) = -1 \in \mathcal{L}_1$. The three neighbors of $(s, q)$ are:
- if $s + q$ is odd ($r \in \mathcal{L}_1$): $(s + 1, q)$ (via $r - d_0$), $(s - 1, q)$ (via $r - d_1$), and $(s, q + 1)$ (via $r - d_2$);
- if $s + q$ is even ($r \in \mathcal{L}_2$): $(s - 1, q)$ (via $r + d_0$), $(s + 1, q)$ (via $r + d_1$), and $(s, q - 1)$ (via $r + d_2$).

Let $d(r, r')$ denote the graph distance on $\mathcal{L}$, and set $d(r) := d(r, -1)$.

**Lemma 3.2 (Graph distance bounds).** *For all $r, r' \in \mathcal{L}$,*
$$
|r - r'| \le \frac{\sqrt{3}}{2} d(r, r') + 1, \qquad |s(r) - s(r')| + |q(r) - q(r')| \le d(r, r'),
$$
*and for all $r \in \mathcal{L}$,*
$$
|r| \le \frac{\sqrt{3}}{2} d(r) + 2, \qquad d(r) \le 3|r| + 4.
$$

*Proof.* First check connectivity and the upper bound on $d(r)$: from any $(s, q)$ one can change $q$ by $+1$ in at most $2$ steps (if $s + q$ is odd, step to $(s, q+1)$; if even, step to $(s+1, q)$ then $(s+1, q+1)$), and similarly change $q$ by $-1$ in at most $2$ steps (if even, step to $(s, q-1)$; if odd, step to $(s+1, q)$ then $(s+1, q-1)$), and then adjust $s$ by $\pm 1$ in $1$ step each. More precisely, to go from $(1, 0)$ to $(s, q)$: if $q > 0$, alternate $(s', q') \to (s', q'+1) \to (s' \pm 1, q'+1)$ (choosing the sign of $\pm 1$ to stay within $|s' - 1| \le 1$, e.g. $s' = 1 \to 0 \to 1 \to \cdots$), reaching $q' = q$ with $|s' - 1| \le 1$ in $2q - 1$ steps; if $q < 0$, start with $(1, 0) \to (0, 0)$ and alternate similarly, reaching $q' = q$ with $|s' - 1| \le 1$ in $2|q|$ steps. Then step in $s$ to $(s, q)$ in $|s - s'| \le |s - 1| + 1$ steps. Hence $d(r) \le |s - 1| + 2|q| + 1$. From $|r|^2 = \frac{1}{4}(a+b)^2 + \frac{3}{4} s^2$, we have $|s| \le \frac{2}{\sqrt{3}}|r|$ and $3|q| \le |a+b| + 2 \le 2|r| + 2$, so
$$
d(r) \le \Bigl(\frac{2}{\sqrt{3}} + \frac{4}{3}\Bigr)|r| + \frac{4}{3} + 2 \le 3|r| + 4,
$$
since $\frac{2}{\sqrt{3}} < \frac{5}{3}$ ($12 < 25$).

Every single edge changes $(s, q)$ by $(\pm 1, 0)$ or $(0, \pm 1)$, giving $|s(r) - s(r')| + |q(r) - q(r')| \le d(r, r')$. Since $\mathcal{L}$ is bipartite, any two consecutive edges along a path change $r$ by $\pm(d_\ell - d_{\ell'})$, and $|d_\ell - d_{\ell'}| \in \{0, \sqrt{3}\}$. Grouping a shortest path of length $n = d(r, r')$ into $\lfloor n/2 \rfloor$ pairs plus at most one edge of length $1$ yields $|r - r'| \le \sqrt{3}\lfloor n/2 \rfloor + 1 \le \frac{\sqrt{3}}{2} n + 1$. Taking $r' = -1$ gives $|r| \le |r + 1| + 1 \le \frac{\sqrt{3}}{2} d(r) + 2$. $\square$

For a parameter $C_0 \ge 1$ and integer $n \ge 0$, define
$$
\rho_{C_0}(n) := \prod_{\ell=1}^{n} \max\Bigl(1, \frac{\ell}{C_0}\Bigr) \ge 1,
$$
and write $\rho_{C_0}(r) := \rho_{C_0}(d(r))$ for $r \in \mathcal{L}$. For any positive weight $w : \mathcal{L} \to [1, \infty)$, write $\|f\|_w := (\sum_{r \in \mathcal{L}} w(r)^2 |f_r|^2)^{1/2}$ and $\ell^2(w) := \{ f \in X_0 : \|f\|_w < \infty \}$. Note that $\rho_{C_0}(n)$ is nondecreasing and satisfies $\rho_{C_0}(n) \ge n! / C_0^n \ge (n / (e C_0))^n$ for all $n \ge 0$ (since $e^n \ge n^n / n!$, with $0^0 = 1$).

**Lemma 3.3 (Factorial-weight estimates).** *Let $C_0 \ge C_\ast := \max(10, 48\alpha)$.*
1. *For every $\theta \in [0, 1]$ and $w := \rho_{C_0}^\theta$, and every $f \in X_0$ with $\|f\|_w < \infty$, we have*
   $$
   \||r| R_0 f\|_w \le 2 \|f\|_w + C_1(C_0) \|f\|_2,
   \qquad
   \||r| R_0^\ast f\|_w \le 2 \|f\|_w + C_1(C_0) \|f\|_2,
   $$
   *where $C_1(C_0)$ depends only on $\alpha, C_0$ (not on $\theta$). Moreover, $u_0, v_0 \in \ell^2(\rho_{C_0})$ and $W u_0, W v_0 \in \ell^2(\rho_{2 C_0})$.*
2. *For every $C_0 \ge 2 C_\ast$, every integer $J \ge 1$, and every $j \in \{0, 1, \dots, J - 1\}$, set $w_j := \rho_{C_0}^{1 - j/J}$ and $M_J(C_0) := \sup_{n \ge 0} n \, \rho_{C_0}(n)^{-1/J}$. Then both $\mathcal{T}$ and $\mathcal{T}^\ast$ map $\ell^2(w_j)$ into $\ell^2(w_{j+1})$ with*
   $$
   \|\mathcal{T} f\|_{w_{j+1}}, \, \|\mathcal{T}^\ast f\|_{w_{j+1}} \le \left[ \Bigl(\frac{\sqrt{3}}{2} + \frac{3\alpha + 72 c^2}{C_0}\Bigr) M_J(C_0) + C_2(C_0) \right] \|f\|_{w_j},
   $$
   *and $\|W R_0 W f\|_{w_{j+1}}, \|W R_0^\ast W f\|_{w_{j+1}}, \|R_0 W f\|_{w_{j+1}} \le \bigl(\frac{72}{C_0} M_J(C_0) + C_2(C_0)\bigr) \|f\|_{w_j}$, where $C_2(C_0)$ depends only on $\alpha, c, C_0$ (not on $j, J$).*

*Proof.* (1) For any integer $L \ge 1$, let $w_L(r) := \min(w(r), \rho_{C_0}(L)^\theta) \ge 1$. For adjacent $r \sim r'$, $|d(r) - d(r')| = 1$, so since $\theta \in [0, 1]$ and $w_L$ is nondecreasing in $d(r)$,
$$
\frac{w_L(r)}{w_L(r')} \le \max\Bigl(1, \frac{d(r)}{C_0}\Bigr)^\theta \le \max\Bigl(1, \frac{d(r)}{C_0}\Bigr) \le 1 + \frac{d(r') + 1}{C_0}.
$$
Let $h \in X_1$ satisfy $A_0 h = g \in X_0$. Since $w_L$ is bounded, $\||r| h\|_{w_L} < \infty$. For any $r \in \mathcal{L}$, $r h_r = g_r + i\alpha \sum_{\ell=0}^{2} d_\ell h_{r - \varepsilon(r) d_\ell}$ (with $|d_\ell| = 1$). Multiplying by $w_L(r)$ and applying the triangle inequality over the three shifts $\ell = 0, 1, 2$ (each map $r \mapsto r - \varepsilon(r) d_\ell$ is a bijection on $\mathcal{L}$) gives
$$
\||r| h\|_{w_L} \le \|g\|_{w_L} + 3\alpha \Bigl\| \Bigl(1 + \frac{d(\cdot) + 1}{C_0}\Bigr) h \Bigr\|_{w_L}.
$$
By Lemma 3.2, $d(r') + 1 \le 3|r'| + 5$. Set $R_\ast := \max(C_0, 10)$. For $|r'| \ge R_\ast$, we have $1 + \frac{3|r'| + 5}{C_0} \le \bigl(\frac{1}{R_\ast} + \frac{3}{C_0} + \frac{5}{C_0 R_\ast}\bigr) |r'| \le \frac{5}{C_0} |r'|$, and since $C_0 \ge 48\alpha$, $3\alpha \cdot \frac{5}{C_0} = \frac{15\alpha}{C_0} \le \frac{1}{2}$. Splitting into $|r'| \ge R_\ast$ and $|r'| < R_\ast$ (where $w_L(r') \le \rho_{C_0}(\lceil 3 R_\ast \rceil + 4)$) yields
$$
\||r| h\|_{w_L} \le \|g\|_{w_L} + \frac{1}{2} \||r| h\|_{w_L} + K_0(C_0) \|h\|_2,
$$
where $K_0(C_0) := 3\alpha (1 + \frac{3 R_\ast + 5}{C_0}) \rho_{C_0}(\lceil 3 R_\ast \rceil + 4)$. Subtracting $\frac{1}{2} \||r| h\|_{w_L}$ and letting $L \to \infty$ by monotone convergence gives $\||r| h\|_w \le 2 \|g\|_w + 2 K_0(C_0) \|h\|_2$.

Applying this with $\theta = 1$, $h = u_0$, and $g = 0$ gives $\|u_0\|_{\rho_{C_0}} \le \||r| u_0\|_{\rho_{C_0}} \le 2 K_0(C_0) < \infty$, and $\|v_0\|_{\rho_{C_0}} = \|u_0\|_{\rho_{C_0}} < \infty$. Next, for $f \in \ell^2(w)$, apply it to $h = R_0 f \in X_1$ and $g = Q_1 f = f - \langle v_0, f \rangle_2 v_0$: since $\|g\|_w \le \|f\|_w + \|f\|_2 \|v_0\|_{\rho_{C_0}}$ and $\|h\|_2 \le \|R_0\| \|f\|_2$, we obtain $\||r| R_0 f\|_w \le 2 \|f\|_w + C_1(C_0) \|f\|_2$ with $C_1(C_0) := 2 \|v_0\|_{\rho_{C_0}} + 2 K_0(C_0) \|R_0\|$. The bound for $R_0^\ast$ follows from $R_0^\ast f = \overline{R_0 \overline{f}}$.

For $W u_0$, note that for $r \sim r'$, $\rho_{2 C_0}(r) \le (1 + \frac{d(r') + 1}{2 C_0}) \rho_{2 C_0}(r') \le (1 + \frac{3|r'| + 5}{2 C_0}) \rho_{C_0}(r')$, so $\|W u_0\|_{\rho_{2 C_0}} \le 3 (1 + \frac{8}{2 C_0}) \||r| u_0\|_{\rho_{C_0}} < \infty$ (as $|r'| \ge 1$), and $\|W v_0\|_{\rho_{2 C_0}} = \|W u_0\|_{\rho_{2 C_0}}$.

(2) First observe that for any $f \in \ell^2(w_j)$, since $w_{j+1}(r) / w_j(r) = \rho_{C_0}(r)^{-1/J} \le 1$ and $d(r) w_{j+1}(r) \le M_J(C_0) w_j(r)$ (note $M_J(C_0) < \infty$ because $\rho_{C_0}(n) \ge (n/(e C_0))^n$), we have $\|f\|_{w_{j+1}} \le \|f\|_{w_j}$ and $\|d(\cdot) f\|_{w_{j+1}} \le M_J(C_0) \|f\|_{w_j}$. In particular, $\ell^2(w_j) \subset X_1$ (as $w_j \ge \rho_{C_0}^{1/J}$ and $|r| \le \frac{\sqrt{3}}{2} d(r) + 2$). Thus
$$
\|P_0^\ast f\|_{w_{j+1}} \le \Bigl(\frac{\sqrt{3}}{2} M_J(C_0) + 2\Bigr) \|f\|_{w_j}.
$$
For any $g \in \ell^2(w_{j+1})$ and any nearest-neighbor operator $S$ with edge weights of modulus at most $1$ (such as $W$ or $\alpha^{-1}(B_0 - P_0^\ast)$), using $w_{j+1}(r) / w_{j+1}(r') \le 1 + \frac{d(r') + 1}{C_0}$ gives
$$
\|S g\|_{w_{j+1}} \le 3 \Bigl\| \Bigl(1 + \frac{d(\cdot) + 1}{C_0}\Bigr) g \Bigr\|_{w_{j+1}}.
$$
Taking $g = f$ gives $\|W f\|_{w_{j+1}} \le \bigl(\frac{3}{C_0} M_J(C_0) + 3 + \frac{3}{C_0}\bigr) \|f\|_{w_j}$, and $\|(B_0 - P_0^\ast) f\|_{w_{j+1}} \le \alpha \bigl(\frac{3}{C_0} M_J(C_0) + 4\bigr) \|f\|_{w_j}$ (since $C_0 \ge 20$). Next, let $h = R_0 W f$. By (1) (since $C_0 \ge 2 C_\ast \ge C_\ast$) and $\|W f\|_2 \le 3 \|f\|_2 \le 3 \|f\|_{w_j}$,
$$
\|h\|_{w_{j+1}} \le \||r| h\|_{w_{j+1}} \le 2 \|W f\|_{w_{j+1}} + 3 C_1(C_0) \|f\|_{w_j} \le \Bigl(\frac{6}{C_0} M_J(C_0) + 8 + 3 C_1(C_0)\Bigr) \|f\|_{w_j}.
$$
Since $1 + \frac{d(r') + 1}{C_0} \le 1 + \frac{3|r'| + 5}{C_0} \le 4 |r'|$ (as $|r'| \ge 1$ and $C_0 \ge 20$), we obtain
$$
\|W R_0 W f\|_{w_{j+1}} \le 12 \||r| h\|_{w_{j+1}} \le \Bigl(\frac{72}{C_0} M_J(C_0) + 96 + 36 C_1(C_0)\Bigr) \|f\|_{w_j}.
$$
(Note also $\|R_0 W f\|_{w_{j+1}} \le \|h\|_{w_{j+1}}$ obeys the same bound.) Combining the bounds for $P_0^\ast$, $B_0 - P_0^\ast$, and $c^2 W R_0 W$ gives the estimate for $\mathcal{T}$ with $C_2(C_0) := 2 + 4\alpha + (1 + c^2)(96 + 36 C_1(C_0))$. Since $\mathcal{T}^\ast f = \overline{\mathcal{T} \overline{f}}$ and $R_0^\ast f = \overline{R_0 \overline{f}}$, the exact same bounds hold for $\mathcal{T}^\ast$, $W R_0^\ast W$, and $R_0^\ast W$. $\square$

### 3.3. Elimination of Case 1 and super-exponential upper bound in Case 2

By Lemma 3.3 (with $C_0 = 2 C_\ast$ and $J = m + 1$), $W u_0$ lies in $\ell^2(\rho_{C_0})$ and $\mathcal{T}^k (W u_0) \in X_1$ for every integer $k \ge 0$. Define the formal moments
$$
a_m := -c^2 \langle W v_0, \mathcal{T}^{m-1} W u_0 \rangle_2 \qquad (m \ge 1).
$$

**Proposition 3.4 (Moment vanishing and super-exponential bounds).** *Under the standing assumption $\ker \mathcal{H}(0, \overline{G}) \neq \{0\}$ for all $G \in \Gamma^\ast$:*
1. *We have $a_m = 0$ for every integer $m \ge 1$.*
2. *For every $\varepsilon \in (0, \frac{1}{2})$, there exists $G_0(\varepsilon) \ge G_{\min}$ such that for all $G \in \Gamma^\ast$ with $|G| \ge G_0(\varepsilon)$,*
   $$
   |S_{11}(G)|, \, |S_{22}(G)|, \, |S_{12}(G)| \le \exp\Bigl(-\frac{4}{\sqrt{3}}(1 - \varepsilon) |G| \ln |G|\Bigr),
   $$
   *and for every $s_0 \in \mathbb{Z}$ with $|s_0| \ge \frac{2}{\sqrt{3}}(1 - \frac{\varepsilon}{4}) |G|$, the slice of $F^{(1)}(G) = (\phi^{(1)}, \psi^{(1)})$ at $s(r) = s_0$ satisfies*
   $$
   \Bigl( \sum_{r \in \mathcal{L} : s(r) = s_0} \bigl(|\phi^{(1)}_r|^2 + |\psi^{(1)}_r|^2\bigr) \Bigr)^{1/2} \le \exp\Bigl(-\frac{2}{\sqrt{3}}(1 - \varepsilon) |G| \ln |G|\Bigr).
   $$
3. *There is a constant $C > 0$ such that for all $G \in \Gamma^\ast$ with $|G| \ge G_{\min}$,*
   $$
   \|F^{(1)}(G) - (u_0, 0)\|_2 \le \frac{C}{|G|}, \qquad \|F^{(1)}(G)\|_2 \le C, \qquad \|F^{(2)}(G)\|_2 \le C.
   $$

*Proof.* Set $f := W u_0$ and $g := W v_0 = \overline{f}$. For any $G \in \Gamma^\ast$ with $|G| \ge G_{\min}$ and any integer $J \ge 1$, put $y := K_2^{-1} Q_2 f \in P_2 X_1$ and $z := (K_2^\ast)^{-1} P_2 g \in Q_2 X_1$, and define
$$
y^{(J)} := \sum_{m=0}^{J-1} \overline{G}^{-m-1} \mathcal{T}^m f \in X_1,
\qquad
z^{(J)} := \sum_{m=0}^{J-1} G^{-m-1} (\mathcal{T}^\ast)^m g \in X_1.
$$
By telescoping, $(\overline{G} - \mathcal{T}) y^{(J)} = f - \overline{G}^{-J} \mathcal{T}^J f$. Writing $y = P_2 y^{(J)} + \delta y$ with $\delta y \in P_2 X_1$ and using $(I - P_2) y^{(J)} = \langle T_G v_0, y^{(J)} \rangle_2 T_G v_0$ together with $(\overline{G} + B_0) T_G v_0 = 0$ (so $(\overline{G} - \mathcal{T}) T_G v_0 = -c^2 W R_0 W T_G v_0$), we get
$$
r_y := K_2 \delta y = Q_2 \bigl( \overline{G}^{-J} \mathcal{T}^J f - c^2 \langle T_G v_0, y^{(J)} \rangle_2 W R_0 W T_G v_0 \bigr).
$$
Likewise, writing $z = Q_2 z^{(J)} + \delta z$ with $\delta z \in Q_2 X_1$ and using $(G + A_0) T_G u_0 = 0$,
$$
r_z := K_2^\ast \delta z = P_2 \bigl( G^{-J} (\mathcal{T}^\ast)^J g - c^2 \langle T_G u_0, z^{(J)} \rangle_2 W R_0^\ast W T_G u_0 \bigr).
$$
(In fact $z^{(J)} = \overline{y^{(J)}}$ and $r_z = \overline{r_y}$, since $\mathcal{T}^\ast \overline{h} = \overline{\mathcal{T} h}$, $g = \overline{f}$, and $\overline{T_G v_0} = T_G u_0$.)

We first prove (3) by taking $J = 1$. Then $y^{(1)} = \overline{G}^{-1} f$, so $\|y^{(1)}\|_2 \le |G|^{-1} \|f\|_2$, $|\langle T_G v_0, y^{(1)} \rangle_2| \le |G|^{-1} \|f\|_2$, and $\|r_y\|_2 \le |G|^{-1} (\|\mathcal{T} f\|_2 + 9 c^2 \|R_0\| \|f\|_2)$. By Lemma 3.1(1), $\|\delta y\|_2 \le 2 \|R_0\| \|r_y\|_2 = O(|G|^{-1})$, so $\|\psi^{(1)}\|_2 = c \|y\|_2 = O(|G|^{-1})$ and $\|\phi^{(1)} - u_0\|_2 = c \|R_0 W \psi^{(1)}\|_2 = O(|G|^{-1})$. Since $Q_G$ is unitary and $|G'| = |G|$, $\|F^{(2)}(G)\|_2 = \|F^{(1)}(G')\|_2 \le C$.

Next we record an overlap inequality for any $C_0 \ge 2 C_\ast$, any $J \ge 1$, any $m \in \{0, \dots, J\}$, and any $h_1 \in \ell^2(w_m)$, $h_2 \in \ell^2(\rho_{C_0})$ (where $w_m = \rho_{C_0}^{1 - m/J}$). For every $r \in \mathcal{L}$, the triangle inequality and Lemma 3.2 give $d(r) + d(r + G) \ge d(r, r + G) \ge D_0 := \max\bigl(0, \lceil \frac{2}{\sqrt{3}}(|G| - 1) \rceil\bigr)$. Choosing integers $0 \le d_1' \le d(r)$ and $0 \le d_2' \le d(r + G)$ with $d_1' + d_2' = D_0$, and using $\binom{D_0}{d_1'} \le 2^{D_0}$ and $D_0! \ge (D_0 / e)^{D_0}$, we get
$$
\rho_{C_0}(r) \rho_{C_0}(r + G) \ge \rho_{C_0}(d_1') \rho_{C_0}(d_2') \ge \frac{d_1'! \, d_2'!}{C_0^{D_0}} \ge \frac{D_0!}{(2 C_0)^{D_0}} \ge \Bigl(\frac{D_0}{2 e C_0}\Bigr)^{D_0}.
$$
Since $\rho_{C_0} \ge 1$ and $0 \le 1 - m/J \le 1$, it follows that $w_m(r) \rho_{C_0}(r + G) \ge (\rho_{C_0}(r) \rho_{C_0}(r + G))^{1 - m/J} \ge \bigl(\frac{D_0}{2 e C_0}\bigr)^{D_0(1 - m/J)}$. By Cauchy--Schwarz,
$$
|\langle T_G h_2, h_1 \rangle_2| \le \Bigl(\frac{2 e C_0}{D_0}\Bigr)^{D_0(1 - m/J)} \|h_2\|_{\rho_{C_0}} \|h_1\|_{w_m} \qquad (D_0 \ge 1). \tag{3.1}
$$

To prove (1), suppose for contradiction that some $a_m \neq 0$, and let $m_0 \ge 1$ be the smallest index with $a_{m_0} \neq 0$. Take $C_0 = 2 C_\ast$ and $J = m_0 + 1$, and apply Lemma 3.3(2) with $J' = m_0 + 2$ so that $\mathcal{T}^m f \in \ell^2(\rho_{C_0}^{1 - m/J'})$ and $W R_0 W \mathcal{T}^m f \in \ell^2(\rho_{C_0}^{1 - (m+1)/J'})$ for all $0 \le m \le J - 1$ (note $1 - (m+1)/J' \ge 1/J' > 0$). By (3.1), as $|G| \to \infty$, all overlaps $|\langle T_G v_0, y^{(J)} \rangle_2|$, $|\langle T_G u_0, f \rangle_2|$, and $|\langle T_G u_0, W R_0 W y^{(J)} \rangle_2|$ are $O(|G|^{-J})$. Hence $\|r_y\|_2 = O(|G|^{-J})$ and $\|\delta y\|_2 = O(|G|^{-J})$. Therefore
$$
S_{11}(G) = -c^2 \langle g, y^{(J)} \rangle_2 + c^2 \langle g, T_G v_0 \rangle_2 \langle T_G v_0, y^{(J)} \rangle_2 - c^2 \langle g, \delta y \rangle_2 = a_{m_0} \overline{G}^{-m_0} + O(|G|^{-m_0 - 1}),
$$
while from $\phi^{(1)} = u_0 + c^2 R_0 W (P_2 y^{(J)} + \delta y)$,
$$
S_{21}(G) = c \langle T_G u_0, f \rangle_2 + c^3 \langle T_G u_0, W R_0 W y^{(J)} \rangle_2 - c^3 \langle T_G v_0, y^{(J)} \rangle_2 \langle T_G u_0, W R_0 W T_G v_0 \rangle_2 + c^3 \langle T_G u_0, W R_0 W \delta y \rangle_2 = O(|G|^{-m_0 - 1}).
$$
Taking $G = N(1 - \omega) \in \Gamma^\ast$ with $N \to \infty$ (so $|G'| = |G| = \sqrt{3} N$), Lemma 3.1(3) gives $|a_{m_0}|^2 |G|^{-2 m_0} (1 + o(1)) = |S_{11}(G)| |S_{11}(G')| = |S_{21}(G)|^2 = O(|G|^{-2 m_0 - 2})$, contradicting $a_{m_0} \neq 0$. Thus $a_m = 0$ for all $m \ge 1$.

To prove (2), fix $\varepsilon \in (0, \frac{1}{2})$ and set $\eta := \varepsilon / 4$. Choose $C_0 \ge 2 C_\ast$ so large that $\frac{3\alpha + 72 c^2}{C_0} \le \frac{\sqrt{3}}{2} \eta$ (note $f, g \in \ell^2(\rho_{C_0})$ since $\rho_{C_0} \le \rho_{2 C_\ast}$). For $|G|$ large, set $J := \lfloor \frac{2}{\sqrt{3}} |G| \ln |G| \rfloor$. We bound $M_J(C_0)$: for $n \ge 1$, $\rho_{C_0}(n) \ge (n / (e C_0))^n$, so $\ln(n \rho_{C_0}(n)^{-1/J}) \le \varphi(n)$, where $\varphi(x) := \ln x - \frac{x}{J} \ln \frac{x}{e C_0}$ for $x > 0$. We have $\varphi'(x) = \frac{1}{x} - \frac{1}{J} \ln \frac{x}{C_0}$, which is strictly positive on $(0, x_\ast)$ and strictly negative on $(x_\ast, \infty)$, where $x_\ast > C_0$ is the unique root of $x_\ast \ln(x_\ast / C_0) = J$. For $|G|$ large enough that $\ln\bigl(\frac{2}{\sqrt{3}} |G| / C_0\bigr) \ge (1 + \eta)^{-1} \ln |G|$, putting $x_1 := (1 + \eta) \frac{2}{\sqrt{3}} |G|$ gives $x_1 \ln(x_1 / C_0) \ge \frac{2}{\sqrt{3}} |G| \ln |G| \ge J$, so $x_\ast \le x_1$. Also $x_\ast \to \infty$ as $|G| \to \infty$, and
$$
\varphi(x_\ast) = \ln x_\ast - \frac{x_\ast}{J}\Bigl(\ln \frac{x_\ast}{C_0} - 1\Bigr) = \ln \frac{x_\ast}{e} + \frac{1}{\ln(x_\ast / C_0)}.
$$
Hence for all sufficiently large $|G|$, $M_J(C_0) \le \frac{2}{\sqrt{3} e} (1 + \frac{3}{2}\eta) |G|$, and by Lemma 3.3(2) (since $(1 + \eta)(1 + \frac{3}{2}\eta) < 1 + \frac{11}{4}\eta$ for $\eta < \frac{1}{8}$ and $C_2(C_0)/|G| \to 0$),
$$
|G|^{-1} \|\mathcal{T}\|_{w_j \to w_{j+1}} \le \frac{1 + 3\eta}{e} \le e^{-(1 - 3\eta)} \qquad (0 \le j \le J - 1),
$$
using $\ln(1 + 3\eta) \le 3\eta$. Iterating gives, for all $0 \le m \le J$,
$$
|G|^{-m} \|\mathcal{T}^m f\|_{w_m} \le e^{-(1 - 3\eta) m} \|f\|_{\rho_{C_0}},
\qquad
|G|^{-m} \|(\mathcal{T}^\ast)^m g\|_{w_m} \le e^{-(1 - 3\eta) m} \|f\|_{\rho_{C_0}}. \tag{3.2}
$$
Moreover, $D_0 \ge \frac{2}{\sqrt{3}}(|G| - 1)$, so for $|G|$ sufficiently large, $D_0 \ln \frac{D_0}{2 e C_0} \ge (1 - 3\eta) J$. Applying (3.1) and (3.2) for each $0 \le m \le J - 1$ (with $|G| \ge 1$):
$$
|G|^{-m-1} |\langle T_G v_0, \mathcal{T}^m f \rangle_2| \le \exp\bigl(-(1 - \tfrac{m}{J})(1 - 3\eta) J - (1 - 3\eta) m\bigr) \|v_0\|_{\rho_{C_0}} \|f\|_{\rho_{C_0}} = e^{-(1 - 3\eta) J} \|v_0\|_{\rho_{C_0}} \|f\|_{\rho_{C_0}}.
$$
Summing over $m = 0, \dots, J - 1$ yields $|\langle T_G v_0, y^{(J)} \rangle_2| \le C J e^{-(1 - 3\eta) J}$, where $C$ depends only on $\alpha, c, C_0$. Similarly, by Lemma 3.3(2), $\|W R_0^\ast W (\mathcal{T}^\ast)^m g\|_{w_{m+1}} \le C |G| \|(\mathcal{T}^\ast)^m g\|_{w_m}$ for $0 \le m \le J - 1$, so applying (3.1) with $m + 1$ in place of $m$ gives
$$
|\langle W R_0^\ast W z^{(J)}, T_G v_0 \rangle_2| \le \sum_{m=0}^{J-1} |G|^{-m-1} \cdot C |G| e^{-(1 - 3\eta) m} |G|^m e^{-(1 - \frac{m+1}{J})(1 - 3\eta) J} \le C' J e^{-(1 - 3\eta) J}.
$$
Also $|\langle g, T_G v_0 \rangle_2| \le C e^{-(1 - 3\eta) J}$ (by (3.1) with $m = 0$), $|\langle T_G u_0, z^{(J)} \rangle_2| = |\langle T_G v_0, y^{(J)} \rangle_2| \le C J e^{-(1 - 3\eta) J}$, and $\|r_y\|_2 = \|r_z\|_2 \le C' J e^{-(1 - 3\eta) J}$, hence $\|\delta y\|_2, \|\delta z\|_2 \le 2 \|R_0\| C' J e^{-(1 - 3\eta) J}$.

Now expand $\langle g, y \rangle_2$ using Lemma 3.1(1) and $y = P_2 y^{(J)} + \delta y$, $z = Q_2 z^{(J)} + \delta z$:
$$
\langle g, y \rangle_2 = \langle g, y^{(J)} \rangle_2 - \langle g, (I - P_2) y^{(J)} \rangle_2 + \langle P_2 g, K_2^{-1} r_y \rangle_2
= \langle g, y^{(J)} \rangle_2 - \langle g, (I - P_2) y^{(J)} \rangle_2 + \langle Q_2 z^{(J)}, r_y \rangle_2 + \langle \delta z, r_y \rangle_2.
$$
By (1), $\langle g, y^{(J)} \rangle_2 = -c^{-2} \sum_{m=0}^{J-1} \overline{G}^{-m-1} a_{m+1} = 0$. Furthermore, since $\mathcal{T}^k f, (\mathcal{T}^\ast)^k g \in X_1$ for all $k \ge 0$ (applying Lemma 3.3(2) with $J' = 2J + 1$), we have $\langle (\mathcal{T}^\ast)^m g, \mathcal{T}^J f \rangle_2 = \langle g, \mathcal{T}^{J+m} f \rangle_2 = -c^{-2} a_{J+m+1} = 0$ for all $0 \le m \le J - 1$, so $\langle z^{(J)}, \overline{G}^{-J} \mathcal{T}^J f \rangle_2 = 0$. Expanding $\langle Q_2 z^{(J)}, r_y \rangle_2$ therefore leaves
$$
\langle g, y \rangle_2 = -\langle g, T_G v_0 \rangle_2 \langle T_G v_0, y^{(J)} \rangle_2 + \langle \delta z, r_y \rangle_2 - \overline{\langle T_G u_0, z^{(J)} \rangle_2} \langle T_G u_0, \overline{G}^{-J} \mathcal{T}^J f \rangle_2
$$
$$
- c^2 \langle T_G v_0, y^{(J)} \rangle_2 \Bigl( \langle W R_0^\ast W z^{(J)}, T_G v_0 \rangle_2 - \overline{\langle T_G u_0, z^{(J)} \rangle_2} \langle T_G u_0, W R_0 W T_G v_0 \rangle_2 \Bigr).
$$
Every one of the five terms is bounded in modulus by $C'' J^2 e^{-2(1 - 3\eta) J}$. Since $3\eta = \frac{3}{4}\varepsilon$ and $J = \frac{2}{\sqrt{3}} |G| \ln |G| + O(1)$, for all sufficiently large $|G|$ we have $c^2 \cdot 5 C'' J^2 e^{-2(1 - 3\eta) J} \le \exp\bigl(-\frac{4}{\sqrt{3}}(1 - \varepsilon) |G| \ln |G|\bigr)$. This bounds $|S_{11}(G)|$; since $|G'| = |G|$, Lemma 3.1(3) yields the same bound for $|S_{22}(G)| = |S_{11}(G')|$ and $|S_{12}(G)| = (|S_{11}(G)| |S_{11}(G')|)^{1/2}$.

For the slice bound on $F^{(1)}(G)$, let $\Pi_{s_0}$ project onto $\{ r \in \mathcal{L} : s(r) = s_0 \}$ with $|s_0| \ge \frac{2}{\sqrt{3}}(1 - \eta)|G|$. By Lemma 3.2, every $r$ with $s(r) = s_0$ satisfies $d(r) \ge |s_0 - 1| \ge D_1 := \lfloor \frac{2}{\sqrt{3}}(1 - \eta)|G| \rfloor - 1$. For $|G|$ large, $D_1 \ln \frac{D_1}{e C_0} \ge (1 - 3\eta) J$, so $w_m(r)^{-1} \le e^{-(1 - m/J)(1 - 3\eta) J}$ for all $0 \le m \le J$. Hence by (3.2) and Lemma 3.3(2),
$$
\|\Pi_{s_0} y^{(J)}\|_2 \le C J e^{-(1 - 3\eta) J},
\qquad
\|\Pi_{s_0} R_0 W y^{(J)}\|_2 \le C' J e^{-(1 - 3\eta) J},
\qquad
\|\Pi_{s_0} u_0\|_2 \le C e^{-(1 - 3\eta) J}.
$$
Since $\psi^{(1)} = -c(y^{(J)} - (I - P_2) y^{(J)} + \delta y)$ and $\phi^{(1)} = u_0 - c R_0 W \psi^{(1)}$, and both $\|(I - P_2) y^{(J)}\|_2$ and $\|\delta y\|_2$ are at most $C' J e^{-(1 - 3\eta) J}$, we get $\|\Pi_{s_0} F^{(1)}(G)\|_2 \le C''' J e^{-(1 - 3\eta) J} \le \exp\bigl(-\frac{2}{\sqrt{3}}(1 - \varepsilon)|G|\ln|G|\bigr)$ for all sufficiently large $|G|$. $\square$

### 3.4. Uniform exponential decay in the transverse coordinate $q$

For integers $M, q_0 \in \mathbb{Z}$ with $M + q_0$ even, define
$$
G(M, q_0) := a_G + b_G \omega \in \Gamma^\ast, \qquad a_G := \frac{3 q_0 + M}{2}, \qquad b_G := \frac{3 q_0 - M}{2}.
$$
Note that $a_G + b_G = 3 q_0 \equiv 0 \pmod 3$, $b_G - a_G = -M$, $G(M, q_0) = e^{i\pi/3}(\frac{3}{2} q_0 - i \frac{\sqrt{3}}{2} M)$, $|G(M, q_0)| = \sqrt{\frac{3}{4} M^2 + \frac{9}{4} q_0^2} \ge \frac{\sqrt{3}}{2} |M|$, and $G(M, q_0)' = -b_G - a_G \omega = G(M, -q_0)$. Moreover, $r(s, q) + G(M, q_0) = r(s - M, q + q_0)$ (since $(s - M) + (q + q_0) \equiv s + q \pmod 2$).

**Lemma 3.5 (Uniform transverse decay).** *For every $B \ge 0$ and every $q_0 \in \mathbb{Z}$, there exists $C(B, q_0) > 0$ such that for all $M \ge 1$ with $M + q_0$ even and $|G(M, q_0)| \ge G_{\min}$, writing $F^{(1)} = F^{(1)}(G(M, q_0)) = (\phi^{(1)}, \psi^{(1)})$,*
$$
\Bigl( \sum_{r \in \mathcal{L}} e^{2 B |q(r)|} \bigl(|\phi^{(1)}_r|^2 + |\psi^{(1)}_r|^2\bigr) \Bigr)^{1/2} \le C(B, q_0),
\qquad
\Bigl( \sum_{r \in \mathcal{L}} e^{2 B |q(r)|} |u_{0, r}|^2 \Bigr)^{1/2} \le C(B, 0).
$$

*Proof.* By Lemma 3.2, $|q(r)| \le d(r)$, and $e^{B n} \le C_B \rho_{C_\ast}(n)$ for all $n \ge 0$ (since $\rho_{C_\ast}(n) \ge n! / C_\ast^n$). Thus the bound on $u_0$ (and hence on $v_0 = \overline{u_0}$) follows from Lemma 3.3(1).

For $F^{(1)}$, put $G = G(M, q_0)$ and $R := \mathcal{H}(0, \overline{G}) F^{(1)} = (S_{11}(G) v_0, S_{21}(G) T_G u_0)$. By Lemma 3.1(2) and Proposition 3.4(3), $|S_{11}(G)|, |S_{21}(G)| \le C$ uniformly in $M$. Since $(T_G u_0)_{r(s, q)} = u_{0, r(s - M, q + q_0)}$ and $|q| \le |q + q_0| + |q_0|$, we have $\|e^{B |q|} R\|_2 \le C'(B, q_0)$. For any integer $L \ge 1$, set $\tau_L(r) := e^{B \min(|q(r)|, L)}$. For $r \sim r'$, $|q(r) - q(r')| \le 1$, so $\tau_L(r) / \tau_L(r') \le e^B$. Write $\mathcal{H}(0, \overline{G}) = \mathcal{D}_G + \mathcal{V}_0$, where $\mathcal{D}_G = \operatorname{diag}(P_0, P_0^\ast + \overline{G})$ and $\mathcal{V}_0$ is the nearest-neighbor hopping part. Then $\|\tau_L \mathcal{V}_0 F^{(1)}\|_2 \le 3(\alpha + c) e^B \|\tau_L F^{(1)}\|_2$. For $r = r(s, q)$, we have $|r| \ge \frac{1}{2}|a + b| \ge \frac{3}{2}|q| - 1$ and $|\overline{r} + \overline{G}| = |r + G| \ge \frac{3}{2}|q + q_0| - 1 \ge \frac{3}{2}|q| - \frac{3}{2}|q_0| - 1$. Choose $Q_B \ge 1$ so that $\frac{3}{2} Q_B - \frac{3}{2}|q_0| - 1 \ge \max(1, 6(\alpha + c) e^B)$. On $\{|q(r)| \ge Q_B\}$, $\mathcal{D}_G F^{(1)} = R - \mathcal{V}_0 F^{(1)}$ yields
$$
\|\mathbf{1}_{|q| \ge Q_B} \tau_L F^{(1)}\|_2 \le \|\tau_L R\|_2 + \frac{1}{2} \|\tau_L F^{(1)}\|_2.
$$
Adding $\|\mathbf{1}_{|q| < Q_B} \tau_L F^{(1)}\|_2 \le e^{B Q_B} \|F^{(1)}\|_2$, absorbing $\frac{1}{2} \|\tau_L F^{(1)}\|_2$ (which is finite since $\tau_L$ is bounded), and letting $L \to \infty$ by monotone convergence gives the claim. $\square$

---

## 4. The $(s, \eta)$ representation, midpoint Wronskian, and Riccati reduction

### 4.1. Transverse spaces and the gauged three-term recurrence

Let $\mathcal{Y}$ be the Hilbert space of $2\pi$-antiperiodic functions in $L^2_{\mathrm{loc}}(\mathbb{R})$, i.e., functions of the form
$$
f(\eta) = \sum_{\xi \in \mathbb{Z} - 1/2} \widehat{f}(\xi) e^{i \xi \eta},
\qquad
\|f\|_{\mathcal{Y}}^2 := \sum_{\xi \in \mathbb{Z} - 1/2} |\widehat{f}(\xi)|^2 = \int_0^{2\pi} |f(\eta)|^2 \, \frac{d\eta}{2\pi}.
$$
For any weight $w : \mathbb{Z} - \frac{1}{2} \to [1, \infty)$, let $\mathcal{Y}(w) := \{ f \in \mathcal{Y} : \|f\|_{\mathcal{Y}(w)}^2 := \sum_\xi w(\xi)^2 |\widehat{f}(\xi)|^2 < \infty \}$. For $A \ge 0$ and $r \ge 0$, write $\mathcal{Y}_{A, r} := \mathcal{Y}(w_{A, r})$ with $w_{A, r}(\xi) := (1 + |\xi|)^r e^{A |\xi|}$, and abbreviate $\mathcal{Y}_A := \mathcal{Y}_{A, 0}$ and $H^r := \mathcal{Y}_{0, r}$. We extend these norms to $\mathcal{Y}(w) \otimes \mathbb{C}^d$ by $\|(f_1, \dots, f_d)\|^2 := \sum_{j=1}^d \|f_j\|^2$.

Define $D_\eta := -\sqrt{3} \partial_\eta$, which acts as the Fourier multiplier $\widehat{f}(\xi) \mapsto -i\sqrt{3} \xi \widehat{f}(\xi)$ (with domain $\mathcal{Y}((1 + |\xi|) w)$ on $\mathcal{Y}(w)$). Note that if $w$ satisfies $w(\xi \pm 1) / w(\xi) \le e^B$ for all $\xi \in \mathbb{Z} - \frac{1}{2}$, then multiplication by $e^{i n \eta}$ ($n \in \mathbb{Z}$) is bounded on $\mathcal{Y}(w)$ with norm at most $e^{B |n|}$; in particular, for $w_{A, r}$, since $1 + |\xi \pm 1| \le 2(1 + |\xi|)$, we may take $B = A + r \ln 2$. Moreover, for any $f \in \mathcal{Y}_A$ and any $A' \in [0, A)$, the Fourier series of $f$ converges uniformly on $|\operatorname{Im} \eta| \le A'$ to a holomorphic $2\pi$-antiperiodic function, and for any $\zeta \in \mathbb{C}$ with $|\operatorname{Im} \zeta| \le A - A'$, $\|f(\cdot + \zeta)\|_{\mathcal{Y}_{A'}} \le \|f\|_{\mathcal{Y}_A}$.

Set
$$
c_1 := \frac{\omega - 1}{2} = i \frac{\sqrt{3}}{2} e^{i\pi/3},
\qquad
c_2 := \frac{1 - \overline{\omega}}{2} = i \frac{\sqrt{3}}{2} e^{-i\pi/3},
\qquad
\kappa := \frac{2\alpha}{\sqrt{3}} > 0,
\qquad
\mu := \frac{2c}{\sqrt{3}} > 0,
$$
and define the unitary $2 \times 2$ matrices
$$
U_g := \operatorname{diag}(1, e^{-i\pi/3}),
\qquad
U_h := \operatorname{diag}(1, e^{i\pi/3}) = U_g^{-1},
\qquad
S_1 := \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}.
$$
Note that $c_1 / c_2 = e^{2\pi i/3} = \omega$, $S_1 = S_1^T = S_1^{-1}$, $S_1 \sigma_1 S_1 = \sigma_3$, $S_1 \sigma_3 S_1 = \sigma_1$, and $S_1 \sigma_2 S_1 = -\sigma_2$.

For any $f \in X_0$ and $s \in \mathbb{Z}$, define the two $2\pi$-periodic functions
$$
g_{s, 1}[f](\eta) := \sum_{q : s + q \text{ odd}} f_{r(s, q)} e^{i q \eta},
\qquad
g_{s, 2}[f](\eta) := \sum_{q : s + q \text{ even}} f_{r(s, q)} e^{i q \eta},
$$
and write $g_s[f] := (g_{s, 1}[f], g_{s, 2}[f])^T$. Note that $g_s[f](\eta + \pi) = -(-1)^s \sigma_3 g_s[f](\eta)$. For $F = (\phi, \psi) \in X_0 \oplus X_0$, define $\widehat{F}_s = (\widehat{\phi}_s, \widehat{\psi}_s) \in \mathcal{Y} \otimes \mathbb{C}^4$ by
$$
\widehat{\phi}_s(\eta) := e^{-i\eta/2} S_1 U_g^{-1} g_s[\phi](\eta),
\qquad
\widehat{\psi}_s(\eta) := e^{-i\eta/2} S_1 U_h^{-1} g_s[\psi](\eta).
$$
We index the second (layer) $\mathbb{C}^2$ factor of $\widehat{\phi}_s, \widehat{\psi}_s$ by $\tau \in \{+, -\}$ (first component $+$, second component $-$), and write $\widehat{F}_{s, \pm} = (\widehat{\phi}_{s, \pm}, \widehat{\psi}_{s, \pm})^T \in \mathcal{Y} \otimes \mathbb{C}^2$. Since $U_g, U_h, S_1$ are unitary,
$$
\|\widehat{F}_s\|_{\mathcal{Y}}^2 = \sum_{q \in \mathbb{Z}} \bigl(|\phi_{r(s, q)}|^2 + |\psi_{r(s, q)}|^2\bigr),
$$
and since $S_1 \sigma_3 S_1 = \sigma_1$ and $e^{-i(\eta + \pi)/2} = -i e^{-i\eta/2}$, the parity relation $g_s(\eta + \pi) = -(-1)^s \sigma_3 g_s(\eta)$ becomes
$$
\widehat{F}_{s, -}(\eta) = -i (-1)^s \widehat{F}_{s, +}(\eta + \pi) \qquad (s \in \mathbb{Z}). \tag{4.1}
$$
(Indeed, $e^{-i\eta/2} (S_1 U^{-1} g_s(\eta))_- = e^{-i\eta/2} (-(-1)^s) (S_1 U^{-1} g_s(\eta + \pi))_+ = -(-1)^s e^{i\pi/2} \widehat{F}_{s, +}(\eta + \pi) = -i (-1)^s \widehat{F}_{s, +}(\eta + \pi)$.) Also, because $\xi = q - \frac{1}{2}$ satisfies $|q| - \frac{1}{2} \le |\xi| \le |q| + \frac{1}{2}$, we have $\|\widehat{F}_s\|_{\mathcal{Y}_A} \le e^{A/2} (\sum_q e^{2A|q|} (|\phi_{r(s,q)}|^2 + |\psi_{r(s,q)}|^2))^{1/2}$.

Define the $2 \times 2$ matrix $E := \begin{pmatrix} \kappa & i\mu \\ i\mu & -\kappa \end{pmatrix}$, $E_+ := -E$, and for $M, q_0 \in \mathbb{Z}$ ($M + q_0$ even) set $\delta := -i\sqrt{3} q_0$ and define the $4 \times 4$ operators
$$
M_+ := E_+ \otimes \sigma_3 = \begin{pmatrix} -\kappa & -i\mu \\ -i\mu & \kappa \end{pmatrix} \otimes \sigma_3,
\qquad
M_- := \begin{pmatrix} \kappa/2 & -i\mu \\ -i\mu & -\kappa/2 \end{pmatrix} \otimes \sigma_3 + \frac{\sqrt{3}}{2} \kappa \, I_2 \otimes \sigma_2,
$$
$$
V_0(\eta) := \begin{pmatrix} \kappa \cos(\eta + \frac{\pi}{3}) & -i\mu \cos\eta \\ -i\mu \cos\eta & -\kappa \cos(\eta - \frac{\pi}{3}) \end{pmatrix} \otimes \sigma_3
- \begin{pmatrix} \kappa \sin(\eta + \frac{\pi}{3}) & -i\mu \sin\eta \\ -i\mu \sin\eta & -\kappa \sin(\eta - \frac{\pi}{3}) \end{pmatrix} \otimes \sigma_2,
$$
$$
M_0(s) := \begin{pmatrix} s + D_\eta & 0 \\ 0 & M - s + D_\eta + \delta \end{pmatrix} \otimes I_2 - \frac{i}{2\sqrt{3}} I_2 \otimes \sigma_1 + V_0(\eta).
$$

**Lemma 4.1 (Gauged recurrence).** *Let $G = G(M, q_0)$ with $M + q_0$ even, and let $F = (\phi, \psi) \in X_1 \oplus X_1$ and $R = (R^{(1)}, R^{(2)}) := \mathcal{H}(0, \overline{G}) F$. Set $\widetilde{R}_s := (c_1^{-1} \widehat{R}^{(1)}_s, c_2^{-1} \widehat{R}^{(2)}_s)$ (where $\widehat{R}$ is obtained from $R$ by the same transform as $\widehat{F}$). Then for every $s \in \mathbb{Z}$, $\widehat{F}_s \in H^1 \otimes \mathbb{C}^4$ and*
$$
M_+ \widehat{F}_{s-1} + M_0(s) \widehat{F}_s + M_- \widehat{F}_{s+1} = \widetilde{R}_s. \tag{4.2}
$$
*In particular, for $u_0 \in \ker A_0$, writing $\widehat{u}_{0, s}(\eta) := e^{-i\eta/2} S_1 U_g^{-1} g_s[u_0](\eta) \in \mathcal{Y} \otimes \mathbb{C}^2$, we have*
$$
-\kappa \sigma_3 \widehat{u}_{0, s-1} + A_0(s) \widehat{u}_{0, s} + A_- \widehat{u}_{0, s+1} = 0 \qquad (s \in \mathbb{Z}), \tag{4.3}
$$
*where $A_0(s) := (s + D_\eta) I_2 - \frac{i}{2\sqrt{3}} \sigma_1 + \kappa \cos(\eta + \frac{\pi}{3}) \sigma_3 - \kappa \sin(\eta + \frac{\pi}{3}) \sigma_2$ and $A_- := \frac{\kappa}{2} \sigma_3 + \frac{\sqrt{3}}{2} \kappa \sigma_2$.*

*Proof.* Using the neighbor table in Section 3.2 and Lemma 2.1, for $f \in X_1$ and $s \in \mathbb{Z}$:
- On $g_{s, 1}[f]$ ($s + q$ odd, $a + b = 3q - 1$): $r(s, q) = e^{i\pi/3}(\frac{3}{2}(q - \frac{1}{2}) + \frac{1}{4} + i\frac{\sqrt{3}}{2} s)$, and the neighbors are $(s+1, q)$ ($d_0 = 1$), $(s-1, q)$ ($d_1 = \omega$), and $(s, q+1)$ ($d_2 = \omega^2$). Since $\sum_{q: s+q \text{ odd}} f_{r(s, q+1)} e^{i q \eta} = e^{-i\eta} g_{s, 2}[f](\eta)$, the off-diagonal part of $g_{s, 1}[A_0 f]$ is $-i\alpha (\omega g_{s-1, 2}[f] + \omega^2 e^{-i\eta} g_{s, 2}[f] + g_{s+1, 2}[f])$.
- On $g_{s, 2}[f]$ ($s + q$ even, $a + b = 3q - 2$): $r(s, q) = e^{i\pi/3}(\frac{3}{2}(q - \frac{1}{2}) - \frac{1}{4} + i\frac{\sqrt{3}}{2} s)$, and $\sum_{q: s+q \text{ even}} f_{r(s, q-1)} e^{i q \eta} = e^{i\eta} g_{s, 1}[f](\eta)$, so the off-diagonal part of $g_{s, 2}[A_0 f]$ is $-i\alpha (g_{s-1, 1}[f] + \omega^2 e^{i\eta} g_{s, 1}[f] + \omega g_{s+1, 1}[f])$.

Dividing by $c_1 = i\frac{\sqrt{3}}{2} e^{i\pi/3}$ (so $e^{i\pi/3}/c_1 = -\frac{2i}{\sqrt{3}}$ and $-i\alpha/c_1 = -\kappa e^{-i\pi/3}$), the diagonal of $c_1^{-1} A_0$ on $e^{i\eta/2} \cdot$ becomes $(s + D_\eta) I_2 - \frac{i}{2\sqrt{3}} \sigma_3$ (as $-\frac{2i}{\sqrt{3}} \cdot \frac{3}{2}(q - \frac{1}{2}) = -i\sqrt{3}(q - \frac{1}{2}) = D_\eta$ and $-\frac{2i}{\sqrt{3}} \cdot \frac{1}{4} = -\frac{i}{2\sqrt{3}}$). Conjugating the off-diagonal matrices by $U_g = \operatorname{diag}(1, e^{-i\pi/3})$ multiplies entry $(1, 2)$ by $e^{-i\pi/3}$ and entry $(2, 1)$ by $e^{i\pi/3}$. Using $\omega = e^{2\pi i/3}$ and $\omega^2 = -e^{i\pi/3}$:
- $s - 1$ term: $-\kappa \operatorname{antidiag}(e^{-2\pi i/3} \omega, 1) = -\kappa \sigma_1$;
- $s$ term: $\kappa \begin{pmatrix} 0 & e^{-i(\eta + \pi/3)} \\ e^{i(\eta + \pi/3)} & 0 \end{pmatrix} = \kappa \cos(\eta + \frac{\pi}{3}) \sigma_1 + \kappa \sin(\eta + \frac{\pi}{3}) \sigma_2$;
- $s + 1$ term: $-\kappa \begin{pmatrix} 0 & e^{-2\pi i/3} \\ e^{2\pi i/3} & 0 \end{pmatrix} = \frac{\kappa}{2} \sigma_1 - \frac{\sqrt{3}}{2} \kappa \sigma_2$.

Conjugating by $S_1$ (sending $\sigma_1 \mapsto \sigma_3$, $\sigma_3 \mapsto \sigma_1$, $\sigma_2 \mapsto -\sigma_2$) gives the $(1, 1)$ block of (4.2) and (4.3).

For $c_2^{-1}(B_0 + \overline{G})$, note $e^{-i\pi/3}/c_2 = -\frac{2i}{\sqrt{3}}$, $\overline{G}/c_2 = e^{-i\pi/3}(\frac{3}{2} q_0 + i\frac{\sqrt{3}}{2} M)/c_2 = M - i\sqrt{3} q_0 = M + \delta$, and $+i\alpha/c_2 = +\kappa e^{i\pi/3}$. The diagonal becomes $(M - s + D_\eta + \delta) I_2 - \frac{i}{2\sqrt{3}} \sigma_3$. Conjugating the off-diagonal of $c_2^{-1} B_0$ (which replaces $-i\alpha d_\ell$ by $+i\alpha \overline{d_\ell}$) by $U_h = \operatorname{diag}(1, e^{i\pi/3})$ yields $+\kappa \sigma_1$ for $s - 1$, $-\kappa \cos(\eta - \frac{\pi}{3}) \sigma_1 - \kappa \sin(\eta - \frac{\pi}{3}) \sigma_2$ for $s$, and $+\kappa \begin{pmatrix} 0 & e^{2\pi i/3} \\ e^{-2\pi i/3} & 0 \end{pmatrix} = -\frac{\kappa}{2} \sigma_1 - \frac{\sqrt{3}}{2} \kappa \sigma_2$ for $s + 1$. Conjugating by $S_1$ gives the $(2, 2)$ block.

For $W$, we have $g_s[W f] = \sigma_1 g_{s-1}[f] + (\cos\eta \, \sigma_1 + \sin\eta \, \sigma_2) g_s[f] + \sigma_1 g_{s+1}[f]$. For any off-diagonal $2 \times 2$ matrix $X$, $U_g^{-1} X U_h = e^{i\pi/3} X$ and $U_h^{-1} X U_g = e^{-i\pi/3} X$. Since $c e^{i\pi/3} / c_1 = c e^{-i\pi/3} / c_2 = -i\mu$, conjugating by $S_1$ yields $-i\mu \sigma_3$ for $s \mp 1$ and $-i\mu \cos\eta \, \sigma_3 + i\mu \sin\eta \, \sigma_2$ for $s$ in both the $(1, 2)$ and $(2, 1)$ blocks. This matches (4.2). $\square$

### 4.2. Midpoint Wronskian and reflection-duality

For $M \ge 1$ and $q_0 \in \mathbb{Z}$ with $M + q_0$ even and $|G(M, q_0)| \ge G_{\min}$, write $\widehat{F}[M, q_0]$ for the gauged transform of $F^{(1)}(G(M, q_0))$, and define the dual sequence $\widehat{G}_s \in \mathcal{Y} \otimes \mathbb{C}^4$ associated with $F^{(2)}(G(M, q_0)) = (\phi^{(2)}, \psi^{(2)})$ by
$$
\widehat{G}_s(\eta) := e^{i\eta/2} \begin{pmatrix} c_1 S_1 U_h^{-1} g_s[\phi^{(2)}](-\eta) \\ c_2 S_1 U_g^{-1} g_s[\psi^{(2)}](-\eta) \end{pmatrix}.
$$

**Lemma 4.2 (Duality and midpoint Wronskian).** *Let $G = G(M, q_0)$ with $M + q_0$ even and $|G| \ge G_{\min}$.*
1. *For every $s \in \mathbb{Z}$,*
   $$
   \widehat{G}_s(\eta) = -c_2 \omega_0 e^{i q_0 \eta} (J_b \otimes \sigma_1) \widehat{F}[M, -q_0]_{M - s}(-\eta), \tag{4.4}
   $$
   *and $\widehat{G}_{s, -}(\eta) = +i (-1)^s \widehat{G}_{s, +}(\eta + \pi)$.*
2. *For every $s_\ast \in \mathbb{Z}$, writing $\widehat{F} := \widehat{F}[M, q_0]$ and defining*
   $$
   \mathcal{W}_{s_\ast}(M, q_0) := \int_0^{2\pi} \Bigl( \widehat{G}_{s_\ast + 1}(\eta)^T M_+ \widehat{F}_{s_\ast}(\eta) - \widehat{G}_{s_\ast}(\eta)^T M_- \widehat{F}_{s_\ast + 1}(\eta) \Bigr) \frac{d\eta}{2\pi},
   $$
   *we have $|S_{12}(G) - \mathcal{W}_{s_\ast}(M, q_0)| \le (|S_{11}(G)| + |S_{12}(G)| + |S_{22}(G)|)(\|F^{(1)}(G)\|_2 + \|F^{(2)}(G)\|_2)$. In particular, for each fixed $q_0 \in \mathbb{Z}$ and all sufficiently large $M$ (with $M + q_0$ even),*
   $$
   |\mathcal{W}_{s_\ast}(M, q_0)| \le \exp(-1.9 M \ln M). \tag{4.5}
   $$
3. *For any $s_\ast \in \mathbb{Z}$ and any $f, g \in \mathcal{Y} \otimes \mathbb{C}^4$ satisfying $f_-(\eta) = -i (-1)^{s_\ast} f_+(\eta + \pi)$ and $g_-(\eta) = +i (-1)^{s_\ast + 1} g_+(\eta + \pi)$,*
   $$
   \int_0^{2\pi} g(\eta)^T M_+ f(\eta) \, \frac{d\eta}{2\pi} = 2 \int_0^{2\pi} g_+(\eta)^T E_+ f_+(\eta) \, \frac{d\eta}{2\pi}. \tag{4.6}
   $$

*Proof.* (1) Write $(\phi', \psi') = F^{(1)}(G(M, -q_0))$. For any $h \in X_0$, since $r(s, q) + G = r(s - M, q + q_0)$ and $\omega \overline{r(s - M, q + q_0)} = r(M - s, q + q_0)$, we have $(Q_G h)_{r(s, q)} = \varepsilon(r(s, q)) h_{r(M - s, q + q_0)}$. Since $M + q_0$ is even, $(M - s) + (q + q_0) \equiv s + q \pmod 2$, so setting $q' = q + q_0$ yields $g_s[Q_G h](-\eta) = e^{i q_0 \eta} \sigma_3 g_{M - s}[h](-\eta)$. By Lemma 3.1(3), $\phi^{(2)} = -\omega_0 \overline{\omega} Q_G \psi'$ and $\psi^{(2)} = \omega_0 Q_G \phi'$. Using $c_1 (-\overline{\omega}) = -c_2$, $S_1 U_h^{-1} \sigma_3 = \sigma_1 S_1 U_h^{-1}$, and $S_1 U_g^{-1} \sigma_3 = \sigma_1 S_1 U_g^{-1}$, we get
$$
\widehat{G}_s(\eta) = -c_2 \omega_0 e^{i q_0 \eta} e^{i\eta/2} \begin{pmatrix} \sigma_1 S_1 U_h^{-1} g_{M - s}[\psi'](-\eta) \\ -\sigma_1 S_1 U_g^{-1} g_{M - s}[\phi'](-\eta) \end{pmatrix}
= -c_2 \omega_0 e^{i q_0 \eta} (J_b \otimes \sigma_1) \widehat{F}[M, -q_0]_{M - s}(-\eta),
$$
since $e^{i\eta/2} = e^{-i(-\eta)/2}$ and $J_b (a, b)^T = (b, -a)^T$. For the parity of $\widehat{G}_s$, since $g_s(-\eta - \pi) = -(-1)^s \sigma_3 g_s(-\eta)$ and $e^{i\eta/2} = -i e^{i(\eta + \pi)/2}$, we obtain $\widehat{G}_{s, -}(\eta) = (-i)(-(-1)^s) \widehat{G}_{s, +}(\eta + \pi) = +i (-1)^s \widehat{G}_{s, +}(\eta + \pi)$.

(2) For any $a, b \in X_0$, Parseval gives $(a, b) = \sum_{s \in \mathbb{Z}} \int_0^{2\pi} g_s[a](-\eta)^T g_s[b](\eta) \, \frac{d\eta}{2\pi}$. Since $(S_1 U_h^{-1})^T (S_1 U_g^{-1}) = U_g S_1^2 U_g^{-1} = I_2$ and $(S_1 U_g^{-1})^T (S_1 U_h^{-1}) = I_2$, for any $F \in X_1 \oplus X_1$ Lemma 4.1 gives
$$
(F^{(2)}, \mathcal{H}(0, \overline{G}) F) = \sum_{s \in \mathbb{Z}} \int_0^{2\pi} \widehat{G}_s(\eta)^T \bigl(M_+ \widehat{F}_{s-1}(\eta) + M_0(s) \widehat{F}_s(\eta) + M_- \widehat{F}_{s+1}(\eta)\bigr) \, \frac{d\eta}{2\pi},
$$
and the same holds slice-by-slice. Let $\chi_L$ be the orthogonal projection onto $\{r \in \mathcal{L} : s(r) \le s_\ast\}$ (which maps $X_1$ into $X_1$). Using complex symmetry of $\mathcal{H}(0, \overline{G})$,
$$
(F^{(2)}, \chi_L \mathcal{H}(0, \overline{G}) F^{(1)}) - (\mathcal{H}(0, \overline{G}) F^{(2)}, \chi_L F^{(1)}) = (F^{(2)}, \chi_L \mathcal{H}(0, \overline{G}) F^{(1)} - \mathcal{H}(0, \overline{G}) \chi_L F^{(1)}).
$$
In the slice sum, all terms cancel except $s = s_\ast$ (leaving $+\widehat{G}_{s_\ast}^T M_- \widehat{F}_{s_\ast + 1}$) and $s = s_\ast + 1$ (leaving $-\widehat{G}_{s_\ast + 1}^T M_+ \widehat{F}_{s_\ast}$), so the right-hand side equals $-\mathcal{W}_{s_\ast}(M, q_0)$. On the left-hand side, using $\mathcal{H}(0, \overline{G}) F^{(1)} = (S_{11} v_0, S_{21} T_G u_0)$, $\mathcal{H}(0, \overline{G}) F^{(2)} = (S_{12} v_0, S_{22} T_G u_0)$, $(\phi^{(2)}, v_0) = \langle u_0, \phi^{(2)} \rangle_2 = 0$, and $(v_0, \phi^{(1)}) = \langle u_0, \phi^{(1)} \rangle_2 = 1$, we get
$$
-S_{12}(G) - S_{11}(G) (\phi^{(2)}, (I - \chi_L) v_0) + S_{21}(G) (\psi^{(2)}, \chi_L T_G u_0) + S_{12}(G) ((I - \chi_L) v_0, \phi^{(1)}) - S_{22}(G) (\chi_L T_G u_0, \psi^{(1)}).
$$
Since $S_{21} = S_{12}$ and $\|v_0\|_2 = \|T_G u_0\|_2 = 1$, Cauchy--Schwarz yields the stated bound on $|S_{12}(G) - \mathcal{W}_{s_\ast}(M, q_0)|$. Applying Proposition 3.4(2) with $\varepsilon = \frac{1}{40}$ (so $\frac{4}{\sqrt{3}}(1 - \varepsilon)|G| \ge 2(1 - \frac{1}{40}) M = 1.95 M$) and Proposition 3.4(3) gives (4.5) for all sufficiently large $M$.

(3) Since $M_+ = E_+ \otimes \sigma_3$, we have $g_-(\eta)^T (-E_+) f_-(\eta) = -(i (-1)^{s_\ast + 1})(-i (-1)^{s_\ast}) g_+(\eta + \pi)^T E_+ f_+(\eta + \pi) = g_+(\eta + \pi)^T E_+ f_+(\eta + \pi)$. Because $g_+$ and $f_+$ are $2\pi$-antiperiodic, $g_+^T E_+ f_+$ is $2\pi$-periodic, so integrating over $[0, 2\pi]$ and shifting $\eta \mapsto \eta - \pi$ gives (4.6). $\square$

### 4.3. Backward Riccati reduction to a two-term forward recurrence

We also record the elementary operator norms $\|M_+\| \le \kappa + \mu$ and $\|M_-\| \le 2(\kappa + \mu)$ (since $\|E_+\| = \|\begin{pmatrix} -\kappa & -i\mu \\ -i\mu & \kappa \end{pmatrix}\| \le \kappa + \mu$, and $\|M_-\| \le \frac{\kappa}{2} + \mu + \frac{\sqrt{3}}{2}\kappa \le 2(\kappa + \mu)$). Let $V_{\mathrm{tot}}(\eta) := V_0(\eta) - \frac{i}{2\sqrt{3}} I_2 \otimes \sigma_1$. For any weight $w$ with $w(\xi \pm 1)/w(\xi) \le e^B$, we have $\|V_{\mathrm{tot}}\|_{\mathcal{Y}(w)} \le 2(\kappa + \mu) e^B + 1 =: K_V(B)$.

**Lemma 4.3 (Backward Riccati reduction).** *Fix $q_0 \in \mathbb{Z}$ and $B \ge 0$, and set $S_{\min}(B) := \lceil 4 K_V(B) + 16(\kappa + \mu)^2 + 4(\kappa + \mu) + 10 \rceil$. Let $M$ and $S_0$ be integers with $M + q_0$ even, $S_0 \ge S_{\min}(B)$, and $M \ge 4 S_0$. Define $d_s := \min(s, M - s)$. Then for every $s \in \{S_0, \dots, M - S_0\}$, there is a bounded operator $\Sigma_s$ on $\mathcal{Y} \otimes \mathbb{C}^4$ defined recursively by*
$$
\Sigma_{M - S_0} := 0, \qquad \widetilde{M}_0(s) := M_0(s) - \Sigma_s, \qquad \Sigma_{s-1} := M_- \widetilde{M}_0(s)^{-1} M_+ \quad (S_0 < s \le M - S_0),
$$
*such that for every weight $w : \mathbb{Z} - \frac{1}{2} \to [1, \infty)$ satisfying $w(\xi \pm 1)/w(\xi) \le e^B$,*
$$
\|\widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}(w)} \le \frac{2}{d_s},
\qquad
\|\Sigma_s\|_{\mathcal{Y}(w)} \le \frac{8(\kappa + \mu)^2}{d_s}. \tag{4.7}
$$
*Moreover, let $S_0 = S_0(M) := \lfloor \frac{\ln M}{10 \ln\ln M} \rfloor$ and $s_\ast := \lfloor M/2 \rfloor$. For every fixed $A \ge 0$ and $r \ge 0$ (taking $B = A + r \ln 2$), and all sufficiently large $M$ (with $M + q_0$ even), define $F^{\mathrm{hom}}_s \in \mathcal{Y}_{A, r} \otimes \mathbb{C}^4$ for $s \in \{S_0, \dots, s_\ast + 1\}$ by*
$$
F^{\mathrm{hom}}_{S_0} := \widehat{F}[M, q_0]_{S_0}, \qquad F^{\mathrm{hom}}_s := -\widetilde{M}_0(s)^{-1} M_+ F^{\mathrm{hom}}_{s-1} \quad (S_0 < s \le s_\ast + 1). \tag{4.8}
$$
*Then $F^{\mathrm{hom}}_s$ satisfies the parity relation (4.1), and there exists $C(A, r, q_0) > 0$ such that*
$$
\|F^{\mathrm{hom}}_{S_0} - (\widehat{u}_{0, S_0}, 0)\|_{\mathcal{Y}_{A, r}} \le C(A, r, q_0) M^{-1/2}, \tag{4.9}
$$
$$
\|\widehat{F}[M, q_0]_s - F^{\mathrm{hom}}_s\|_{\mathcal{Y}} \le \exp(-1.05 M \ln M) \qquad (S_0 \le s \le s_\ast + 1). \tag{4.10}
$$

*Proof.* Write $D_0(s) := \operatorname{diag}(s + D_\eta, M - s + D_\eta + \delta) \otimes I_2$. Since $D_\eta$ and $\delta = -i\sqrt{3} q_0$ have purely imaginary Fourier multipliers, $|s - i\sqrt{3}\xi| \ge s \ge d_s$ and $|M - s - i\sqrt{3}(\xi + q_0)| \ge M - s \ge d_s$, so $D_0(s)^{-1}$ is bounded on $\mathcal{Y}(w)$ (mapping into $\mathcal{Y}((1 + |\xi|) w)$) with $\|D_0(s)^{-1}\|_{\mathcal{Y}(w)} \le d_s^{-1}$. We prove (4.7) by backward induction on $s$ from $M - S_0$ to $S_0$. Assume $\|\Sigma_s\|_{\mathcal{Y}(w)} \le 8(\kappa + \mu)^2 / d_s$ (trivial at $s = M - S_0$). Since $d_s \ge S_0 \ge S_{\min}(B)$, we have
$$
\|D_0(s)^{-1} (V_{\mathrm{tot}} - \Sigma_s)\|_{\mathcal{Y}(w)} \le \frac{K_V(B)}{d_s} + \frac{8(\kappa + \mu)^2}{d_s^2} \le \frac{1}{4} + \frac{1}{4} = \frac{1}{2}.
$$
Hence $\widetilde{M}_0(s) = D_0(s)(I + D_0(s)^{-1}(V_{\mathrm{tot}} - \Sigma_s))$ is invertible from $\mathcal{Y}((1 + |\xi|) w) \otimes \mathbb{C}^4$ onto $\mathcal{Y}(w) \otimes \mathbb{C}^4$ with $\|\widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}(w)} \le 2 d_s^{-1}$ (since $D_0(s)^{-1}$ maps $\mathcal{Y}(w)$ into $\mathcal{Y}((1 + |\xi|) w)$, and the Neumann series agrees with the inverse on $\mathcal{Y}$ since $\mathcal{Y}(w) \subset \mathcal{Y}$). For $s > S_0$, since $d_{s-1} \le d_s + 1 \le 2 d_s$,
$$
\|\Sigma_{s-1}\|_{\mathcal{Y}(w)} \le \|M_-\| \, \|\widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}(w)} \, \|M_+\| \le 2(\kappa + \mu) \cdot \frac{2}{d_s} \cdot (\kappa + \mu) = \frac{4(\kappa + \mu)^2}{d_s} \le \frac{8(\kappa + \mu)^2}{d_{s-1}},
$$
completing the induction.

For parity, define the involution $\mathcal{P}$ on $\mathcal{Y} \otimes \mathbb{C}^4$ by $(\mathcal{P} f)(\eta) := -i (I_2 \otimes \sigma_1) f(\eta + \pi)$ (since $f$ is $2\pi$-antiperiodic, $\mathcal{P}^2 f(\eta) = -f(\eta + 2\pi) = f(\eta)$). Then (4.1) is equivalent to $\mathcal{P} f = (-1)^s f$. Since $\sigma_1 \sigma_3 \sigma_1 = -\sigma_3$, $\sigma_1 \sigma_2 \sigma_1 = -\sigma_2$, and $\cos(\eta + \pi + \phi) = -\cos(\eta + \phi)$, $\sin(\eta + \pi + \phi) = -\sin(\eta + \phi)$, we have $\mathcal{P} M_0(s) = M_0(s) \mathcal{P}$ and $\mathcal{P} M_\pm = -M_\pm \mathcal{P}$. By backward induction $\mathcal{P} \Sigma_s = \Sigma_s \mathcal{P}$, and by forward induction $\mathcal{P} F^{\mathrm{hom}}_s = (-1)^s F^{\mathrm{hom}}_s$.

For (4.9), set $B' := 2A + 2r + 1$, so $(1 + |\xi|)^{2r} e^{2A|\xi|} \le e^{B' |\xi|}$ (as $1 + x \le e^x$). By Cauchy--Schwarz, for any $h \in \mathcal{Y}_{B'}$, $\|h\|_{\mathcal{Y}_{A, r}} \le \|h\|_{\mathcal{Y}}^{1/2} \|h\|_{\mathcal{Y}_{B'}}^{1/2}$. Applying this to $h = \widehat{F}[M, q_0]_{S_0} - (\widehat{u}_{0, S_0}, 0)$ and invoking Proposition 3.4(3) and Lemma 3.5 yields (4.9) (and also shows $F^{\mathrm{hom}}_{S_0} \in \mathcal{Y}_{A, r} \otimes \mathbb{C}^4$, hence $F^{\mathrm{hom}}_s \in \mathcal{Y}_{A, r} \otimes \mathbb{C}^4$ for all $s$).

For (4.10), write $\widehat{F} = \widehat{F}[M, q_0]$ and define $\tilde{r}_s \in \mathcal{Y} \otimes \mathbb{C}^4$ backwards by $\tilde{r}_{M - S_0} := \widetilde{R}_{M - S_0} - M_- \widehat{F}_{M - S_0 + 1}$ and $\tilde{r}_{s-1} := \widetilde{R}_{s-1} - M_- \widetilde{M}_0(s)^{-1} \tilde{r}_s$ for $S_0 < s \le M - S_0$. From (4.2), backward induction immediately gives $\widetilde{M}_0(s) \widehat{F}_s + M_+ \widehat{F}_{s-1} = \tilde{r}_s$ for all $S_0 \le s \le M - S_0$. (At $s = M - S_0$ this is (4.2); substituting $\widehat{F}_s = \widetilde{M}_0(s)^{-1}(\tilde{r}_s - M_+ \widehat{F}_{s-1})$ into (4.2) at $s - 1$ gives the step.)

Note that $|c_1| = |c_2| = \sqrt{3}/2$ and $\|v_0\|_2 = \|T_G u_0\|_2 = 1$, so $\|\widetilde{R}_s\|_{\mathcal{Y}} \le \frac{2}{\sqrt{3}}(|S_{11}(G)| + |S_{12}(G)|)$. By Proposition 3.4(2) with $\varepsilon = \frac{1}{20}$ (since $|G| = \frac{\sqrt{3}}{2} M + O(1)$ and $M - S_0 + 1 = M(1 - o(1)) \ge \frac{2}{\sqrt{3}}(1 - \frac{1}{80})|G|$ for large $M$), we have $\|\widetilde{R}_s\|_{\mathcal{Y}} \le e^{-1.85 M \ln M}$ for all $s$ and $\|\widehat{F}_{M - S_0 + 1}\|_{\mathcal{Y}} \le e^{-0.9 M \ln M}$. Put $C_0' := \max(1, 4(\kappa + \mu))$. By (4.7) with $w \equiv 1$, $\|M_- \widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}} \le C_0' / d_s \le \frac{1}{2}$ (for $S_0 \ge 2 C_0'$, which holds for large $M$). Unrolling the recursion for $\tilde{r}_s$, for every $s \in \{S_0, \dots, s_\ast + 1\}$,
$$
\|\tilde{r}_s\|_{\mathcal{Y}} \le 2 e^{-1.85 M \ln M} + \|M_-\| \, \|\widehat{F}_{M - S_0 + 1}\|_{\mathcal{Y}} \prod_{j = s + 1}^{M - S_0} \frac{C_0'}{d_j}.
$$
For $j \in \{s_\ast + 2, \dots, M - S_0\}$, we have $d_j = M - j$ (running from $S_0$ to $L := M - s_\ast - 2 = \frac{1}{2} M + O(1)$), while for $s + 1 \le j \le s_\ast + 1$ each factor is at most $1$. Thus
$$
\prod_{j = s + 1}^{M - S_0} \frac{C_0'}{d_j} \le \frac{(C_0')^L S_0!}{L!} \le (e C_0' / L)^L S_0^{S_0} \le e^{-0.4 M \ln M}
$$
for all sufficiently large $M$ (since $S_0^{S_0} \le M^{1/10}$ and $L \ln L = \frac{1}{2} M \ln M + O(M)$). Hence $\|\tilde{r}_s\|_{\mathcal{Y}} \le e^{-1.2 M \ln M}$ for all $S_0 \le s \le s_\ast + 1$. Finally, $e_s := \widehat{F}_s - F^{\mathrm{hom}}_s$ satisfies $e_{S_0} = 0$ and $e_s = -\widetilde{M}_0(s)^{-1} M_+ e_{s-1} + \widetilde{M}_0(s)^{-1} \tilde{r}_s$. Since $\|\widetilde{M}_0(s)^{-1} M_+\|_{\mathcal{Y}} \le 2(\kappa + \mu)/d_s \le 1$ (as $S_0 \ge S_{\min}(B)$) and $\|\widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}} \le 1$, induction gives $\|e_s\|_{\mathcal{Y}} \le \sum_{j = S_0 + 1}^s \|\tilde{r}_j\|_{\mathcal{Y}} \le M e^{-1.2 M \ln M} \le e^{-1.05 M \ln M}$ for all sufficiently large $M$. $\square$

---

## 5. The chiral-mode tail $\Phi_0$

For $s \ge 1$, define the Fourier multiplier $K_s := s(s + D_\eta)^{-1}$ on $\mathcal{Y}$, with symbol $m_s(\xi) = \frac{s}{s - i\sqrt{3}\xi}$. Note that $|m_s(\xi)| = (1 + 3\xi^2 / s^2)^{-1/2} \le 1$ for all $\xi \in \mathbb{R}$. We record two elementary estimates used repeatedly below:
- For all $s \ge 2$ and $\xi \in \mathbb{R}$,
  $$
  |m_s(\xi) - m_{s-1}(\xi)| = \frac{\sqrt{3}|\xi|}{|s - i\sqrt{3}\xi| \, |s - 1 - i\sqrt{3}\xi|} \le \frac{1}{s - 1}, \tag{5.1}
  $$
  since $\sqrt{3}|\xi| \le |s - i\sqrt{3}\xi|$ and $|s - 1 - i\sqrt{3}\xi| \ge s - 1$.
- For any $s \ge 1$, $n \in \mathbb{Z}$, and $\xi \in \mathbb{R}$,
  $$
  |m_s(\xi + n) - m_s(\xi)| = \frac{\sqrt{3} |n| s}{|s - i\sqrt{3}(\xi + n)| \, |s - i\sqrt{3}\xi|} \le \frac{\sqrt{3} |n|}{s}. \tag{5.2}
  $$
  Consequently, for any weight $w$ with $w(\xi \pm 1)/w(\xi) \le e^B$ and any $2\pi$-periodic matrix function $H(\eta) = \sum_{n \in \mathbb{Z}} \widehat{H}_n e^{i n \eta}$, we have $\|[K_s, H]\|_{\mathcal{Y}(w)} \le \frac{\sqrt{3}}{s} \sum_{n \in \mathbb{Z}} |n| e^{B |n|} \|\widehat{H}_n\|$.

Define the gauge matrix
$$
G_0(\eta) := \exp\Bigl(\frac{\kappa}{\sqrt{3}} \sin\bigl(\eta + \tfrac{\pi}{3}\bigr) \sigma_3\Bigr) = \operatorname{diag}\bigl(e^{\frac{\kappa}{\sqrt{3}}\sin(\eta + \pi/3)}, \, e^{-\frac{\kappa}{\sqrt{3}}\sin(\eta + \pi/3)}\bigr).
$$
Since $G_0(\eta)$ and $G_0(\eta)^{-1}$ are entire $2\pi$-periodic functions of $\eta$, their Fourier coefficients decay super-exponentially (by Cauchy's estimate, $\|\widehat{H}_n\| \le e^{-B'|n|} \sup_{|\operatorname{Im}\eta| = B'} \|H(\eta)\|$ for every $B' > 0$). Also $G_0$ commutes with $\sigma_3$, and since $D_\eta = -\sqrt{3}\partial_\eta$,
$$
G_0(\eta)^{-1} \bigl(D_\eta I_2 + \kappa \cos(\eta + \tfrac{\pi}{3}) \sigma_3\bigr) G_0(\eta) = D_\eta I_2.
$$
Set
$$
Q_{\mathrm{off}}(\eta) := G_0(\eta)^{-1} \Bigl(-\frac{i}{2\sqrt{3}} \sigma_1 - \kappa \sin(\eta + \tfrac{\pi}{3}) \sigma_2\Bigr) G_0(\eta).
$$
Then $Q_{\mathrm{off}}$ is entire, $2\pi$-periodic, and strictly off-diagonal, so $\sigma_3 Q_{\mathrm{off}} \sigma_3 = -Q_{\mathrm{off}}$.

**Proposition 5.1 (Chiral-mode tail).** *There exists a nonzero entire $2\pi$-antiperiodic function $\Phi_0 : \mathbb{C} \to \mathbb{C}$ such that $\Phi_0 \in \mathcal{Y}_{A, r}$ for every $A \ge 0$ and $r \ge 0$, and for every $A, r \ge 0$ there exists $C(A, r) > 0$ such that for all $s \ge 1$,*
$$
\Bigl\| \frac{s!}{\kappa^s} \widehat{u}_{0, s, +}(\cdot) - e^{\frac{\kappa}{\sqrt{3}} \sin(\cdot + \pi/3)} \Phi_0\bigl(\cdot + \sqrt{3} \ln s\bigr) \Bigr\|_{\mathcal{Y}_{A, r}} \le \frac{C(A, r)}{s}. \tag{5.3}
$$

*Proof.* *Step 1: Riccati reduction of (4.3).* Fix $B \ge 0$ and let $S_1(B) := \lceil 8\kappa e^B + 16\kappa^2 + 10 \rceil$. For any integer $L > S_1(B)$, apply the backward Riccati recursion of Lemma 4.3 to (4.3) on $[S_1(B), L]$: set $\Sigma^{(L)}_L := 0$, $\widetilde{A}^{(L)}_0(s) := A_0(s) - \Sigma^{(L)}_s$, and $\Sigma^{(L)}_{s-1} := A_- (\widetilde{A}^{(L)}_0(s))^{-1} (-\kappa \sigma_3)$. Since $\|A_-\| \le \kappa$ (as $A_- = \kappa(\frac{1}{2}\sigma_3 + \frac{\sqrt{3}}{2}\sigma_2)$ is unitary times $\kappa$) and $\|-\frac{i}{2\sqrt{3}}\sigma_1 + \kappa\cos(\eta+\frac{\pi}{3})\sigma_3 - \kappa\sin(\eta+\frac{\pi}{3})\sigma_2\|_{\mathcal{Y}(w)} \le 2\kappa e^B + 1$, for every weight $w$ with $w(\xi \pm 1)/w(\xi) \le e^B$ and all $S_1(B) \le s \le L$, we get $\|(\widetilde{A}^{(L)}_0(s))^{-1}\|_{\mathcal{Y}(w)} \le 2/s$ and $\|\Sigma^{(L)}_s\|_{\mathcal{Y}(w)} \le 2\kappa^2 / s$. For $L_2 > L_1 \ge s$, the resolvent identity gives
$$
\|\Sigma^{(L_2)}_{s-1} - \Sigma^{(L_1)}_{s-1}\|_{\mathcal{Y}(w)} \le \kappa^2 \cdot \frac{4}{s^2} \|\Sigma^{(L_2)}_s - \Sigma^{(L_1)}_s\|_{\mathcal{Y}(w)} \le \frac{1}{2} \|\Sigma^{(L_2)}_s - \Sigma^{(L_1)}_s\|_{\mathcal{Y}(w)},
$$
so as $L \to \infty$, $\Sigma^{(L)}_s$ converges in operator norm on $\mathcal{Y}(w)$ to an operator $\Sigma^{(0)}_s$ with $\|\Sigma^{(0)}_s\|_{\mathcal{Y}(w)} \le 2\kappa^2 / s$ (independent of $w$, since $\mathcal{Y}(w) \subset \mathcal{Y}$). Moreover, the residual $\tilde{r}^{(L)}_s$ (with $\tilde{r}^{(L)}_L = -A_- \widehat{u}_{0, L+1}$) satisfies $\|\tilde{r}^{(L)}_s\|_{\mathcal{Y}} \le 2^{-(L - s)} \kappa \|\widehat{u}_{0, L+1}\|_{\mathcal{Y}} \to 0$ as $L \to \infty$. Passing to the limit $L \to \infty$ gives $(A_0(s) - \Sigma^{(0)}_s) \widehat{u}_{0, s} = \kappa \sigma_3 \widehat{u}_{0, s-1}$ for all $s \ge S_1(B)$.

*Step 2: Two-step recurrence.* Define $c_s := \frac{s!}{\kappa^s} G_0^{-1} \widehat{u}_{0, s} \in \mathcal{Y} \otimes \mathbb{C}^2$. By Lemma 3.5, $c_s \in \mathcal{Y}_{A, r} \otimes \mathbb{C}^2$ for all $A, r \ge 0$ and $s \ge 1$. Conjugating by $G_0$ and setting $\widetilde{\Sigma}_s := G_0^{-1} \Sigma^{(0)}_s G_0$ and $B_s := Q_{\mathrm{off}} - \widetilde{\Sigma}_s$, we have
$$
\bigl((s + D_\eta) I_2 + B_s\bigr) c_s = s \sigma_3 c_{s-1} \qquad (s \ge S_1(B)).
$$
For any weight $w$ with $w(\xi \pm 1)/w(\xi) \le e^B$, there is a constant $C_B > 0$ (depending only on $\kappa$ and $B$) such that $\|Q_{\mathrm{off}}\|_{\mathcal{Y}(w)} \le C_B$, $\|[K_s, Q_{\mathrm{off}}]\|_{\mathcal{Y}(w)} \le C_B / s$ (by (5.2)), and $\|\widetilde{\Sigma}_s\|_{\mathcal{Y}(w)} \le C_B / s$. Choose $S_2(B) \ge \max(S_1(B), 4 C_B + 4)$. For $s \ge S_2(B)$, $\|\frac{1}{s} B_s K_s\|_{\mathcal{Y}(w)} \le \frac{1}{2}$, and writing $(s + D_\eta) I_2 + B_s = (I + \frac{1}{s} B_s K_s)(s + D_\eta)$ yields
$$
c_s = K_s \Bigl(I + \frac{1}{s} B_s K_s\Bigr)^{-1} \sigma_3 c_{s-1} = K_s \Bigl(I - \frac{1}{s} Q_{\mathrm{off}} K_s + F_s\Bigr) \sigma_3 c_{s-1},
$$
where $\|F_s\|_{\mathcal{Y}(w)} \le C_B' / s^2$ (since $(I + X)^{-1} = I - X + X^2(I + X)^{-1}$ and $\|\frac{1}{s}\widetilde{\Sigma}_s K_s\|_{\mathcal{Y}(w)} \le C_B / s^2$). Applying this at $s$ and $s - 1$ (for $s \ge S_2(B) + 2$), writing $L_s := I - \frac{1}{s} Q_{\mathrm{off}} K_s + F_s$, we have $c_s = K_s L_s \sigma_3 K_{s-1} L_{s-1} \sigma_3 c_{s-2}$. Expanding $L_s$ and $L_{s-1}$ using $\sigma_3 Q_{\mathrm{off}} \sigma_3 = -Q_{\mathrm{off}}$, $\sigma_3 K_{s-1} = K_{s-1} \sigma_3$, and $\sigma_3^2 = I_2$,
$$
c_s - K_s K_{s-1} c_{s-2} = K_s \Bigl(-\frac{1}{s} Q_{\mathrm{off}} K_s + \frac{1}{s-1} K_{s-1} Q_{\mathrm{off}}\Bigr) K_{s-1} c_{s-2} + R_s c_{s-2}, \tag{5.4}
$$
where
$$
R_s := K_s \Bigl[ -\frac{1}{s(s-1)} Q_{\mathrm{off}} K_s K_{s-1} Q_{\mathrm{off}} K_{s-1} + F_s K_{s-1} \sigma_3 L_{s-1} \sigma_3 + \Bigl(I - \frac{1}{s} Q_{\mathrm{off}} K_s\Bigr) K_{s-1} \sigma_3 F_{s-1} \sigma_3 \Bigr].
$$
Note that
$$
-\frac{1}{s} Q_{\mathrm{off}} K_s + \frac{1}{s-1} K_{s-1} Q_{\mathrm{off}} = \frac{1}{s} [K_s, Q_{\mathrm{off}}] + \frac{1}{s} (K_{s-1} - K_s) Q_{\mathrm{off}} + \frac{1}{s(s-1)} K_{s-1} Q_{\mathrm{off}},
$$
which by (5.1) and (5.2) has $\mathcal{Y}(w)$-operator norm at most $C_B'' / s^2$.

*Step 3: Existence and entireness of $\Phi_0$.* Fix $A, r \ge 0$ and take $w = w_{A, r}$ ($B = A + r \ln 2$). Since $\|K_s\|_{\mathcal{Y}_{A, r}} \le 1$, (5.4) implies $\|c_s - K_s K_{s-1} c_{s-2}\|_{\mathcal{Y}_{A, r}} \le \frac{C_1}{s^2} \|c_{s-2}\|_{\mathcal{Y}_{A, r}}$ for all $s \ge S_2(B) + 2$, hence $\|c_s\|_{\mathcal{Y}_{A, r}} \le (1 + C_1/s^2) \|c_{s-2}\|_{\mathcal{Y}_{A, r}}$. Since $\prod_{s \ge S_2(B)+2} (1 + C_1/s^2) < \infty$, we obtain $\sup_{s \ge 1} \|c_s\|_{\mathcal{Y}_{A, r}} < \infty$ for every $A, r \ge 0$.

Now define $d_s(\eta) := c_{s, +}(\eta - \sqrt{3} \ln s)$, so $\widehat{d}_s(\xi) = e^{-i\sqrt{3}\xi \ln s} \widehat{c}_{s, +}(\xi)$ and $\|d_s\|_{\mathcal{Y}_{A, r}} = \|c_{s, +}\|_{\mathcal{Y}_{A, r}}$. For $s \ge 2$ and $\xi \in \mathbb{R}$, put $x = \sqrt{3}\xi / s$ and $y = \sqrt{3}\xi \ln\frac{s}{s-1}$. Using $|(1 - ix)^{-1} - (1 + ix)| = \frac{x^2}{\sqrt{1+x^2}} \le x^2$, $|e^{iy} - (1 + iy)| \le \frac{1}{2} y^2$, and $0 \le \ln\frac{s}{s-1} - \frac{1}{s} \le \frac{1}{s(s-1)}$, we get
$$
\bigl| m_s(\xi) - e^{i\sqrt{3}\xi \ln(s/(s-1))} \bigr| \le \frac{20 (1 + |\xi|)^2}{s^2}.
$$
Since $|m_s(\xi)| \le 1$, we have $|m_s(\xi) m_{s-1}(\xi) - e^{i\sqrt{3}\xi \ln(s/(s-2))}| \le |m_s(\xi) - e^{i\sqrt{3}\xi \ln(s/(s-1))}| + |m_{s-1}(\xi) - e^{i\sqrt{3}\xi \ln((s-1)/(s-2))}|$ for $s \ge 3$, and hence $\|d_s - d_{s-2}\|_{\mathcal{Y}_{A, r}} \le \frac{C_2}{s^2} \|c_{s-2}\|_{\mathcal{Y}_{A, r+2}} \le \frac{C_3}{s^2}$ for all $s \ge S_2(B) + 2$. Also, from the one-step formula $c_s = K_s (I - \frac{1}{s} Q_{\mathrm{off}} K_s + F_s) \sigma_3 c_{s-1}$ (whose $(+, +)$ entry of $\sigma_3$ is $+1$), we have $\|d_s - d_{s-1}\|_{\mathcal{Y}_{A, r}} \le \frac{C_3'}{s}$. Thus $(d_{2m})$ converges in $\mathcal{Y}_{A, r}$ to a limit $\Phi_0 \in \mathcal{Y}_{A, r}$ (independent of $A, r$ since $\mathcal{Y}_{A, r} \hookrightarrow \mathcal{Y}$), and $\|d_s - \Phi_0\|_{\mathcal{Y}_{A, r}} \le C_4 / s$ for all $s \ge 1$ (both even and odd). Since $\Phi_0 \in \mathcal{Y}_A$ for every $A \ge 0$, $\Phi_0$ is entire and $2\pi$-antiperiodic. Shifting $\eta \mapsto \eta + \sqrt{3}\ln s$ (an isometry on $\mathcal{Y}_{A, r}$) and multiplying by $e^{\frac{\kappa}{\sqrt{3}}\sin(\eta + \pi/3)}$ (bounded on $\mathcal{Y}_{A, r}$) gives (5.3).

*Step 4: Nonvanishing of $\Phi_0$.* Suppose for contradiction that $\Phi_0 \equiv 0$. Set $B := 8$ and let $S_3 \ge S_2(8)$ be chosen below. For each integer $s \ge S_3 - 1$, define the weight
$$
w_s(\xi) := \prod_{j = S_3}^{s} \Bigl(1 + \frac{3\xi^2}{j^2}\Bigr)^{1/2} \qquad (\xi \in \mathbb{Z} - \tfrac{1}{2}),
$$
with the empty product $w_{S_3 - 1} \equiv 1$. First, since $x \mapsto \ln(1 + 3\xi^2/x^2)$ is decreasing on $(0, \infty)$, integration by parts gives
$$
2 \ln w_s(\xi) \le \int_0^\infty \ln\Bigl(1 + \frac{3\xi^2}{x^2}\Bigr) dx = \int_0^\infty \frac{6\xi^2}{x^2 + 3\xi^2} \, dx = \pi \sqrt{3} |\xi|,
$$
so $1 \le w_s(\xi) \le e^{\frac{\pi\sqrt{3}}{2} |\xi|}$ for all $s \ge S_3 - 1$. Second, for all $\xi \in \mathbb{Z} - \frac{1}{2}$, using $\ln(1 + u) \le u$ and $(\xi \pm 1)^2 - \xi^2 \le 2|\xi| + 1$,
$$
\ln \frac{w_s(\xi \pm 1)}{w_s(\xi)} \le \frac{1}{2} \sum_{j=1}^\infty \frac{3(2|\xi| + 1)}{j^2 + 3\xi^2}.
$$
If $|\xi| \ge 1$, then $2|\xi| + 1 \le 3|\xi|$ and the right-hand side is at most $\frac{1}{2} \int_0^\infty \frac{9|\xi|}{x^2 + 3\xi^2} \, dx = \frac{9\pi}{4\sqrt{3}} < 8$; if $|\xi| = \frac{1}{2}$, it is at most $\frac{1}{2} \sum_{j=1}^\infty \frac{6}{j^2} = \frac{\pi^2}{2} < 8$. Thus $w_s(\xi \pm 1) / w_s(\xi) \le e^8$ for every $s \ge S_3 - 1$, so the estimates of Step 2 apply with $B = 8$ and constants independent of $s$ and $S_3$.

Third, by definition of $w_s$, $w_s(\xi) |m_s(\xi)| = w_{s-1}(\xi)$, so $K_s : \mathcal{Y}(w_{s-1}) \to \mathcal{Y}(w_s)$ is an exact isometry for every $s \ge S_3$ (and also $\|K_s\|_{\mathcal{Y}(w_t)} \le 1$ for every $t$). Inspecting (5.4) for $s \ge S_3 + 2$, every term on the right-hand side has the form $K_s X K_{s-1} Y c_{s-2}$ (with $X$ bounded on $\mathcal{Y}(w_{s-1})$ and $Y$ bounded on $\mathcal{Y}(w_{s-2})$):
- in the first term, $Y = I$ and $\|X\|_{\mathcal{Y}(w_{s-1})} \le C_8'' / s^2$;
- in the first term of $R_s$, $X = -\frac{1}{s(s-1)} Q_{\mathrm{off}} K_s K_{s-1} Q_{\mathrm{off}}$ and $Y = I$, so $\|X\|_{\mathcal{Y}(w_{s-1})} \le C_8^2 / (s(s-1))$;
- in the second term of $R_s$, $X = F_s$ ($\|X\|_{\mathcal{Y}(w_{s-1})} \le C_8' / s^2$) and $Y = \sigma_3 L_{s-1} \sigma_3$ ($\|Y\|_{\mathcal{Y}(w_{s-2})} \le 2$);
- in the third term of $R_s$, $X = I - \frac{1}{s} Q_{\mathrm{off}} K_s$ ($\|X\|_{\mathcal{Y}(w_{s-1})} \le 2$) and $Y = \sigma_3 F_{s-1} \sigma_3$ ($\|Y\|_{\mathcal{Y}(w_{s-2})} \le C_8' / (s-1)^2$).

Hence there is a constant $C_\star > 0$ (independent of $s$ and $S_3$) such that $\|c_s - K_s K_{s-1} c_{s-2}\|_{\mathcal{Y}(w_s)} \le \frac{C_\star}{s^2} \|c_{s-2}\|_{\mathcal{Y}(w_{s-2})}$. Since $\|K_s K_{s-1} c_{s-2}\|_{\mathcal{Y}(w_s)} = \|c_{s-2}\|_{\mathcal{Y}(w_{s-2})}$, choosing $S_3 \ge \max(S_2(8), \lceil \sqrt{2 C_\star} \rceil + 1)$ gives
$$
\|c_{s-2}\|_{\mathcal{Y}(w_{s-2})} \le \Bigl(1 - \frac{C_\star}{s^2}\Bigr)^{-1} \|c_s\|_{\mathcal{Y}(w_s)} \qquad (s \ge S_3 + 2).
$$
By (4.1) and $\sin(\eta + \pi + \frac{\pi}{3}) = -\sin(\eta + \frac{\pi}{3})$, we have $c_{s, -}(\eta) = -i (-1)^s c_{s, +}(\eta + \pi)$, so $\|c_{s, -}\|_{\mathcal{Y}_{\pi\sqrt{3}/2}} = \|c_{s, +}\|_{\mathcal{Y}_{\pi\sqrt{3}/2}}$. Since $\Phi_0 \equiv 0$, Step 3 yields $\|c_s\|_{\mathcal{Y}(w_s)} \le \|c_s\|_{\mathcal{Y}_{\pi\sqrt{3}/2}} = O(s^{-1}) \to 0$ as $s \to \infty$. Because $\prod_{s = S_3 + 2}^\infty (1 - C_\star / s^2)^{-1} < \infty$, iterating the inequality above implies $c_s = 0$ (hence $\widehat{u}_{0, s} = 0$) for all $s \ge S_3$. Since $\kappa > 0$, (4.3) gives $\widehat{u}_{0, s-1} = \kappa^{-1} \sigma_3 (A_0(s) \widehat{u}_{0, s} + A_- \widehat{u}_{0, s+1}) = 0$ by backward induction for all $s \in \mathbb{Z}$, contradicting $\|u_0\|_2 = 1$. $\square$

---

## 6. Spectral parametrization and initial-zone WKB

### 6.1. Rational parametrization of $T_+(t)$ and the transport function $g_1$

Set $r_0 := \kappa / \mu > 0$, $D(t) := \operatorname{diag}(t, 1 - t)$, and $T_+(t) := D(t)^{-1} E$ for $t \in (0, 1)$, where $E = \begin{pmatrix} \kappa & i\mu \\ i\mu & -\kappa \end{pmatrix}$. We have
$$
\operatorname{tr} T_+(t) = \frac{\kappa(1 - 2t)}{t(1 - t)},
\qquad
\det T_+(t) = \frac{\mu^2 - \kappa^2}{t(1 - t)},
\qquad
(\operatorname{tr} T_+(t))^2 - 4 \det T_+(t) = \frac{\kappa^2 - 4\mu^2 t(1 - t)}{t^2 (1 - t)^2}.
$$
Let $\mathcal{D} := \mathbb{C} \setminus \bigl((-\infty, -1] \cup [1, \infty)\bigr)$. Note that $1 - z^2 \in \mathbb{C} \setminus (-\infty, 0]$ for every $z \in \mathcal{D}$, so the principal branch $\ln(1 - z^2)$ is holomorphic on $\mathcal{D}$. Define $p(z) := r_0 z^2 - 2z + r_0$, and define $g_1 : \mathcal{D} \times \mathbb{C} \to \mathbb{C}$ by
$$
g_1(z, \eta) := \frac{\kappa}{\sqrt{3}} \sin\bigl(\eta + \tfrac{\pi}{3}\bigr) + z \int_0^1 \frac{\kappa u z + 2\mu}{u^2 z^2 - 1} \cos\bigl(\eta - \sqrt{3} \ln u\bigr) \, du. \tag{6.1}
$$
For $z \in \mathcal{D}$ and $u \in [0, 1]$, we have $u z \in \mathcal{D}$, so $u^2 z^2 - 1$ is bounded away from $0$ uniformly on compact subsets of $\mathcal{D}$. Thus $g_1$ is holomorphic on $\mathcal{D} \times \mathbb{C}$, takes the form $g_1(z, \eta) = a_+(z) e^{i\eta} + a_-(z) e^{-i\eta}$ (a single harmonic in $\eta$, so $g_1(z, \eta + \pi) = -g_1(z, \eta)$), and satisfies $g_1(0, \eta) = \frac{\kappa}{\sqrt{3}} \sin(\eta + \frac{\pi}{3})$.

**Lemma 6.1 (Spectral and transport identities).**
1. *Let $t \in (0, 1)$ and let $R \in \mathbb{C} \setminus \{0\}$ satisfy $R^2 = \kappa^2 - 4\mu^2 t(1 - t)$. (Since $4\mu^2 t(1-t) > 0$, $\kappa + R \neq 0$.) Set $z := \frac{2\mu t}{\kappa + R}$ and $\lambda := \frac{\kappa(1 - 2t) + R}{2 t(1 - t)}$, and assume $\lambda \neq 0$ (which holds automatically whenever $r_0 \neq 1$, or when $r_0 = 1$ and $R = +\kappa(1 - 2t)$, or equivalently whenever $z \neq 1$). Then $z \neq 0$, $z^2 \neq 1$, and*
   $$
   t = \frac{z(z - r_0)}{z^2 - 1}, \qquad 1 - t = \frac{r_0 z - 1}{z^2 - 1}, \qquad R = \mu \frac{p(z)}{1 - z^2}, \qquad \lambda = \mu \frac{1 - z^2}{z}. \tag{6.2}
   $$
   *The vector $w(z) := (1, i z)^T$ satisfies $E w(z) = \lambda D(t) w(z)$ and $w(z)^T E w(z) = \mu p(z) \neq 0$. For any $2 \times 2$ matrix $V = \begin{pmatrix} v_{11} & -i v \\ -i v & v_{22} \end{pmatrix}$,*
   $$
   -\frac{w(z)^T V w(z)}{w(z)^T D(t) w(z)} = -\frac{1 + \kappa/R}{2t} v_{11} - \frac{1 - \kappa/R}{2(1 - t)} v_{22} - \frac{2\mu}{R} v. \tag{6.3}
   $$
   *Moreover, on any open interval $I \subset (0, 1)$ where $R = R(t)$ is a smooth nonvanishing branch with $\lambda(t) \neq 0$, $z = z(t)$ is smooth and satisfies*
   $$
   z'(t) = \frac{(1 - z^2)^2}{p(z)}, \qquad
   -\frac{1 + \kappa/R}{2t} = \frac{z'(t)}{z(z^2 - 1)}, \qquad
   -\frac{1 - \kappa/R}{2(1 - t)} = -\frac{z \, z'(t)}{z^2 - 1}, \qquad
   -\frac{2\mu}{R} = \frac{2 z'(t)}{z^2 - 1}. \tag{6.4}
   $$
2. *For all $(z, \eta) \in \mathcal{D} \times \mathbb{C}$,*
   $$
   (z \partial_z - \sqrt{3} \partial_\eta) g_1(z, \eta) = -\kappa \cos\bigl(\eta + \tfrac{\pi}{3}\bigr) + z \frac{\kappa z + 2\mu}{z^2 - 1} \cos\eta. \tag{6.5}
   $$
   *Consequently, if $I \subset (0, 1)$ is an interval on which $R(t)$ is smooth and nonvanishing with $z(t) \in \mathcal{D} \cap \{\operatorname{Re} z > 0\}$, then for any $\delta \in \mathbb{C}$, any $c_0 > 0$, any $\tau \in \{+, -\}$, and any holomorphic $2\pi$-antiperiodic function $\Psi$ on a strip containing $\{ \eta + \sqrt{3} \ln(c_0 z(t)) : t \in I,\ \eta \in \mathbb{R} \}$, the function*
   $$
   f_\tau(t, \eta) := \exp\Bigl(\tau g_1(z(t), \eta) - \frac{\delta}{2} \ln\bigl(1 - z(t)^2\bigr)\Bigr) \, \Psi\bigl(\eta + \sqrt{3} \ln(c_0 z(t))\bigr) \tag{6.6}
   $$
   *satisfies $\partial_t f_\tau(t, \eta) = \mathcal{L}_\tau(t) f_\tau(t, \eta)$, where (identifying $\tau \in \{+, -\}$ with $\pm 1$)*
   $$
   \mathcal{L}_\tau(t) := \sqrt{3} \frac{z'(t)}{z(t)} \partial_\eta - \frac{1 - \kappa/R}{2(1 - t)} \delta + \tau \Bigl( -\frac{1 + \kappa/R}{2t} \kappa \cos\bigl(\eta + \tfrac{\pi}{3}\bigr) + \frac{1 - \kappa/R}{2(1 - t)} \kappa \cos\bigl(\eta - \tfrac{\pi}{3}\bigr) - \frac{2\mu^2}{R} \cos\eta \Bigr).
   $$

*Proof.* (1) From $R = \frac{2\mu t}{z} - \kappa$ and $R^2 = \kappa^2 - 4\mu^2 t(1 - t)$, expanding gives $\frac{4\mu^2 t^2}{z^2} - \frac{4\mu\kappa t}{z} = -4\mu^2 t + 4\mu^2 t^2$. Dividing by $4\mu^2 t$ and multiplying by $z^2$ yields $t(1 - z^2) = r_0 z - z^2$. Note that $z \neq 0$ since $2\mu t > 0$. If $z = -1$, then $0 = -r_0 - 1$, contradicting $r_0 > 0$. If $z = 1$, then $r_0 = 1$ (so $\mu = \kappa$) and $R = 2\mu t - \kappa = -\kappa(1 - 2t)$, giving $\lambda = 0$; conversely, if $\lambda = 0$, then $R = -\kappa(1 - 2t)$, so $\kappa^2(1 - 2t)^2 = \kappa^2 - 4\mu^2 t(1 - t)$ gives $\mu = \kappa$ and $z = \frac{2\kappa t}{2\kappa t} = 1$. Since $\lambda \neq 0$, we have $z^2 \neq 1$. Solving gives $t = \frac{z(z - r_0)}{z^2 - 1}$ and $1 - t = \frac{r_0 z - 1}{z^2 - 1}$. Substituting into $R = \frac{2\mu t}{z} - \kappa$ gives $R = \mu \frac{2(z - r_0) - r_0(z^2 - 1)}{z^2 - 1} = \mu \frac{p(z)}{1 - z^2}$ (so $p(z) \neq 0$ since $R \neq 0$). Also
$$
E w(z) = \begin{pmatrix} \kappa - \mu z \\ i(\mu - \kappa z) \end{pmatrix} = \mu \frac{1 - z^2}{z} \begin{pmatrix} t \\ i z (1 - t) \end{pmatrix} = \mu \frac{1 - z^2}{z} D(t) w(z),
$$
and since $\kappa(1 - 2t) + R = 2\kappa(1 - t) - (\kappa - R)$ and $\kappa - R = \frac{4\mu^2 t(1-t)}{\kappa + R} = 2\mu z (1 - t)$, we get $\lambda = \frac{\kappa - \mu z}{t} = \mu \frac{1 - z^2}{z}$. Next, $w(z)^T E w(z) = \kappa - 2\mu z + \kappa z^2 = \mu p(z)$, so $w(z)^T D(t) w(z) = \lambda^{-1} \mu p(z) = \frac{z p(z)}{1 - z^2} = \frac{z R}{\mu}$. Since $w(z)^T V w(z) = v_{11} + 2 v z - v_{22} z^2$, dividing by $-\frac{z R}{\mu}$ gives coefficients $-\frac{\mu}{z R} = -\frac{\kappa + R}{2 t R} = -\frac{1 + \kappa/R}{2t}$, $+\frac{\mu z}{R} = \frac{\kappa - R}{2(1 - t) R} = -\frac{1 - \kappa/R}{2(1 - t)}$, and $-\frac{2\mu}{R}$, proving (6.3).

Differentiating $t = \frac{z^2 - r_0 z}{z^2 - 1}$ gives $\frac{dt}{dz} = \frac{(2z - r_0)(z^2 - 1) - 2z(z^2 - r_0 z)}{(z^2 - 1)^2} = \frac{p(z)}{(1 - z^2)^2} \neq 0$, so $z'(t) = \frac{(1 - z^2)^2}{p(z)}$. Using $\frac{\mu}{R} = \frac{1 - z^2}{p(z)} = \frac{z'(t)}{1 - z^2} = -\frac{z'(t)}{z^2 - 1}$ in $-\frac{\mu}{z R}$, $+\frac{\mu z}{R}$, and $-\frac{2\mu}{R}$ immediately yields all three remaining identities in (6.4).

(2) Write $h(\zeta) := \frac{\frac{\kappa}{2}\zeta + \mu}{\zeta^2 - 1}$, so $g_1(z, \eta) = \frac{\kappa}{\sqrt{3}}\sin(\eta + \frac{\pi}{3}) + \sum_{\sigma \in \{+, -\}} e^{i\sigma\eta} I_\sigma(z)$ with $I_\sigma(z) := \int_0^1 z h(u z) u^{-i\sigma\sqrt{3}} \, du$. Differentiating under the integral sign and integrating by parts (using $z \partial_z (z h(u z)) = \partial_u (u z h(u z))$ and $\lim_{u \to 0^+} u z h(u z) u^{-i\sigma\sqrt{3}} = 0$):
$$
z I_\sigma'(z) = \int_0^1 \partial_u \bigl(u z h(u z)\bigr) u^{-i\sigma\sqrt{3}} \, du = z h(z) + i\sigma\sqrt{3} I_\sigma(z).
$$
Hence $(z \partial_z - \sqrt{3}\partial_\eta)(e^{i\sigma\eta} I_\sigma(z)) = z h(z) e^{i\sigma\eta}$. Summing over $\sigma = \pm 1$ and noting $-\sqrt{3}\partial_\eta (\frac{\kappa}{\sqrt{3}}\sin(\eta + \frac{\pi}{3})) = -\kappa\cos(\eta + \frac{\pi}{3})$ gives (6.5).

For (6.6), write $\alpha(t) := \ln z(t)$, so $\alpha'(t) = z'(t)/z(t)$. Then $(\partial_t - \sqrt{3}\alpha'(t)\partial_\eta) \Psi(\eta + \sqrt{3}\ln(c_0 z(t))) = 0$, $\partial_t \bigl(-\frac{\delta}{2}\ln(1 - z^2)\bigr) = \frac{\delta z z'}{1 - z^2} = -\frac{\delta z z'}{z^2 - 1} = -\frac{1 - \kappa/R}{2(1 - t)} \delta$, and by (6.5) and (6.4), using $\frac{1}{z(z^2 - 1)} = -\frac{1}{z} + \frac{z}{z^2 - 1}$ and $\cos(\eta + \frac{\pi}{3}) + \cos(\eta - \frac{\pi}{3}) = \cos\eta$,
$$
(\partial_t - \sqrt{3}\alpha'(t)\partial_\eta) g_1(z(t), \eta) = -\frac{z'}{z} \kappa \cos\bigl(\eta + \tfrac{\pi}{3}\bigr) + \frac{\kappa z + 2\mu}{z^2 - 1} z' \cos\eta
$$
$$
= \frac{z'}{z(z^2 - 1)} \kappa \cos\bigl(\eta + \tfrac{\pi}{3}\bigr) + \frac{z z'}{z^2 - 1} \kappa \cos\bigl(\eta - \tfrac{\pi}{3}\bigr) + \frac{2 z'}{z^2 - 1} \mu \cos\eta,
$$
which by (6.4) matches the $\tau$-term of $\mathcal{L}_\tau(t)$. Note also that $\frac{1 + \kappa/R}{2t} + \frac{1 - \kappa/R}{2(1 - t)} = -\frac{z'}{z(z^2 - 1)} + \frac{z z'}{z^2 - 1} = \frac{z'}{z}$, so by (6.3), $\mathcal{L}_\tau(t) = -\frac{w(z)^T \mathcal{V}_{\tau\tau} w(z)}{w(z)^T D(t) w(z)}$ where $\mathcal{V}_{\tau\tau}$ is the $(\tau, \tau)$ block of $\mathcal{V} := D_\eta I_4 + \operatorname{diag}(0, \delta) \otimes I_2 + V_{\mathrm{tot}}(\eta)$. $\square$

We also record the elementary phase-density fact used in Sections 7--9.

**Lemma 6.2 (Density of logarithmic phases).** *For any $c_0 > 0$, any $\theta \in \mathbb{R}$, and any $p \in \{0, 1\}$, there exists a strictly increasing sequence of positive integers $M_n \to \infty$ with $M_n \equiv p \pmod 2$ and integers $k_n$ such that $\sqrt{3}\ln(c_0 M_n) - 2\pi k_n \to \theta$ as $n \to \infty$.*

*Proof.* For each sufficiently large integer $n$, put $x_n := c_0^{-1} \exp((\theta + 2\pi n)/\sqrt{3})$ and let $M_n$ be the unique integer in $[x_n, x_n + 2)$ with $M_n \equiv p \pmod 2$. Then $0 \le \sqrt{3}\ln(c_0 M_n) - 2\pi n - \theta = \sqrt{3}\ln(M_n / x_n) \le 2\sqrt{3} / x_n \to 0$, and $M_n$ is strictly increasing once $x_{n+1} > x_n + 2$. $\square$

### 6.2. The shared WKB basis and initial-zone propagation

Fix $t_0 \in (0, \frac{1}{2})$ and $t_{\max} \in [t_0, \frac{1}{2}]$ as follows:
- if $0 < \mu < \kappa$: $t_0 := \frac{1}{4}$ and $t_{\max} := \frac{1}{2}$;
- if $\mu = \kappa$: $t_0 := \frac{1}{4}$ and $t_{\max} := \frac{1}{4}$;
- if $\mu > \kappa$: let $\nu_0 := \sqrt{1 - \kappa^2/\mu^2} \in (0, 1)$ and $t_\pm := \frac{1 \pm \nu_0}{2}$, and set $t_0 := t_- / 2$ and $t_{\max} := t_- / 2$.

In all three cases, $R(t) := \sqrt{\kappa^2 - 4\mu^2 t(1 - t)} > 0$ is smooth and strictly positive on $[0, t_{\max}]$, and $z(t) := \frac{2\mu t}{\kappa + R(t)}$ is smooth and strictly increasing on $[0, t_{\max}]$ with $z(0) = 0$ and $z(t_{\max}) < 1$ (indeed, $z(\frac{1}{2}) = \frac{\mu}{\kappa + \sqrt{\kappa^2 - \mu^2}} < 1$ for $\mu < \kappa$; $z(\frac{1}{4}) = \frac{1}{3}$ for $\mu = \kappa$; and $z(t_-/2) < z(t_-) = \frac{1 - \nu_0}{r_0} = \sqrt{\frac{1 - \nu_0}{1 + \nu_0}} < 1$ for $\mu > \kappa$). Set
$$
\lambda_\pm(t) := \frac{\kappa(1 - 2t) \pm R(t)}{2 t(1 - t)} \qquad (t \in (0, t_{\max}]).
$$
Then $\lambda_+(t) > 0$, $\lambda_+(t) = \frac{\kappa}{t}(1 + O(t))$ as $t \to 0^+$, and $|\lambda_-(t)| \le \lambda_+(t)$ on $(0, t_{\max}]$ (since $\lambda_+ - \lambda_- = \frac{R}{t(1-t)} > 0$ and $\lambda_+ + \lambda_- = \frac{\kappa(1-2t)}{t(1-t)} \ge 0$). Moreover, $|\lambda_-(t)| = \frac{|\mu^2 - \kappa^2|}{t(1-t)\lambda_+(t)} = \frac{2|\mu^2 - \kappa^2|}{\kappa(1-2t) + R(t)} \le C$ is bounded on $(0, t_{\max}]$, so $|\lambda_-(t)| / \lambda_+(t) \le C t$ on $(0, t_{\max}]$, and on $(0, t_0]$ (where $1 - 2t \ge 1 - 2 t_0 > 0$) there is $\vartheta_0 \in (0, 1)$ such that $|\lambda_-(t)| / \lambda_+(t) \le \vartheta_0$.

For $t \in [0, t_{\max}]$, define the smooth $2 \times 2$ matrix $P(t) := [v_+(t), v_-(t)]$ by
$$
v_+(t) := \sqrt{\frac{r_0}{p(z(t))}} \begin{pmatrix} 1 \\ i z(t) \end{pmatrix},
\qquad
v_-(t) := \frac{1}{r_0} \begin{pmatrix} i(r_0 z(t) - 1) \\ r_0 - z(t) \end{pmatrix}. \tag{6.7}
$$
Note that $p(z(t)) = \frac{R(t)(1 - z(t)^2)}{\mu} > 0$ on $[0, t_{\max}]$ (including $t = 0$, where $p(0) = r_0$). Direct algebra gives:
- $v_+(0) = (1, 0)^T$, $v_-(0) = (-i/r_0, 1)^T$, and $\det P(t) = \sqrt{p(z)/r_0} > 0$, so $P$ and $P^{-1}$ are smooth on $[0, t_{\max}]$;
- $v_+(t)^T E v_+(t) = \kappa$ and $v_+(t)^T E v_-(t) = 0$;
- $E v_+(t) = \lambda_+(t) D(t) v_+(t)$ and $E v_-(t) = \lambda_-(t) D(t) v_-(t)$ for $t \in (0, t_{\max}]$ (for $r_0 = 1$, $v_-(t) = (1 - z)(-i, 1)^T$ and $E v_- = 0 = \lambda_- D v_-$; for $r_0 \neq 1$, $E v_- = \frac{\mu(r_0^2 - 1)}{r_0} (i z, -1)^T = \lambda_- D v_-$ since $\lambda_- = \frac{\mu(r_0^2 - 1)(z^2 - 1)}{(z - r_0)(r_0 z - 1)}$);
- the first row of $P(t)^{-1}$ is $\kappa^{-1} v_+(t)^T E$, so differentiating $v_+^T E v_+ = \kappa$ yields $(P(t)^{-1} P'(t))_{11} = \kappa^{-1} v_+(t)^T E v_+'(t) = 0$ identically on $[0, t_{\max}]$;
- for $t \in (0, t_{\max}]$, since $v_-^T D v_+ = \lambda_+^{-1} v_-^T E v_+ = 0$ and $D$ is invertible, the rows of $P(t)^{-1} D(t)^{-1}$ are $(v_+^T D v_+)^{-1} v_+^T$ and $(v_-^T D v_-)^{-1} v_-^T$;
- as $t \to 0^+$, $P(t) = \begin{pmatrix} 1 + O(t) & O(1) \\ O(t) & 1 + O(t) \end{pmatrix}$ and $P(t)^{-1} = \begin{pmatrix} 1 + O(t) & O(1) \\ O(t) & 1 + O(t) \end{pmatrix}$.

For $M \ge 1$ and $1 \le s \le \lfloor t_{\max} M \rfloor$, write $t_s := s / M$ and define the positive scalar WKB weight
$$
\Lambda_s := \prod_{j=1}^{s} \frac{\lambda_+(t_j)}{M} \qquad (\Lambda_0 := 1).
$$
Fix $q_0 \in \mathbb{Z}$ (with $\delta = -i\sqrt{3} q_0$) and let $\mathcal{U}(s, j) := \mathcal{A}_s \mathcal{A}_{s-1} \cdots \mathcal{A}_{j+1}$ (with $\mathcal{U}(j, j) = I$) be the forward propagator of $\mathcal{A}_s := -\widetilde{M}_0(s)^{-1} M_+$ from Lemma 4.3, for $S_0 \le j \le s \le \lfloor t_{\max} M \rfloor$.

**Lemma 6.3 (Propagator bound on $[S_0, \lfloor t_{\max} M \rfloor]$).** *There exists a constant $C_1 > 0$ depending only on $\kappa, \mu$ such that for every $A_{\mathrm{end}} \ge 0$ and every $q_0 \in \mathbb{Z}$, setting $A(s) := A_{\mathrm{end}} + C_1 (t_{\max} - s/M)$, there exists $C = C(A_{\mathrm{end}}, q_0) > 0$ such that for all sufficiently large $M$ (with $M + q_0$ even and $S_0 = S_0(M)$) and all $S_0 \le j \le s \le \lfloor t_{\max} M \rfloor$,*
$$
\|\mathcal{U}(s, j)\|_{\mathcal{Y}_{A(j)} \to \mathcal{Y}_{A(s)}} \le C \frac{\Lambda_s}{\Lambda_j}. \tag{6.8}
$$

*Proof.* Set $A_{\mathrm{top}} := A_{\mathrm{end}} + C_1$, where $C_1$ will be fixed below depending only on $\kappa, \mu$. Take $M$ large enough that $S_0 \ge S_{\min}(A_{\mathrm{top}})$ and $M \ge 4 S_0$. Define $\mathcal{G}_0 := I_2 \otimes G_0(\eta)$, which commutes with $M_+ = -E \otimes \sigma_3$ and is boundedly invertible on $\mathcal{Y}_A$ uniformly for $A \in [0, A_{\mathrm{top}}]$. Conjugating $\widetilde{M}_0(s) = D_0(s) + V_{\mathrm{tot}} - \Sigma_s$ by $\mathcal{G}_0$ gives $D_0(s) + \widetilde{V}(\eta) - \widetilde{\Sigma}_s$, where $\widetilde{V}_{11}(\eta) = Q_{\mathrm{off}}(\eta)$ (strictly off-diagonal in $\tau$), all blocks of $\widetilde{V}$ are entire $2\pi$-periodic (hence bounded on $\mathcal{Y}_A$ by $C_V = C_V(A_{\mathrm{top}})$ uniformly for $A \in [0, A_{\mathrm{top}}]$), and $\|\widetilde{\Sigma}_s\|_{\mathcal{Y}_A} \le C_V / s$ (since $d_s = s$ for $s \le \lfloor t_{\max} M \rfloor \le M/2$).

For $s \in \{S_0 + 1, \dots, \lfloor t_{\max} M \rfloor\}$ (taking $M$ large so $S_0 \ge 4 C_V + 4$), write
$$
\bigl(D_0(s) + \widetilde{V} - \widetilde{\Sigma}_s\bigr)^{-1} = \bigl(I - D_0(s)^{-1} \widetilde{V} + R_s'\bigr) D_0(s)^{-1},
$$
with $\|R_s'\|_{\mathcal{Y}_A} \le C_V' / s^2$ uniformly for $A \in [0, A_{\mathrm{top}}]$. Let $K_{1, s} := s(s + D_\eta)^{-1} = K_s$ and $K_{2, s} := (M - s)(M - s + D_\eta + \delta)^{-1}$; both are Fourier multipliers of modulus at most $1$. Every block of $D_0(s)^{-1} \widetilde{V} D_0(s)^{-1}$ except the $(1, 1)$ block contains at least one factor of $(M - s + D_\eta + \delta)^{-1}$ (norm at most $2/M$) and one factor of norm at most $1/s$, so
$$
D_0(s)^{-1} \widetilde{V} D_0(s)^{-1} = \frac{1}{s} \bigl(\operatorname{diag}(1, 0) \otimes K_{1, s} Q_{\mathrm{off}}\bigr) D_0(s)^{-1} + R_s'',
\qquad
\|R_s''\|_{\mathcal{Y}_A} \le \frac{C_V'}{s M}.
$$
Now set $\mathcal{T}_s := \frac{M}{\lambda_+(t_s)} (P(t_s)^{-1} \otimes G_0^{-1}) \mathcal{A}_s (P(t_{s-1}) \otimes G_0)$. Note that $\frac{M}{\lambda_+(t_s)} \le C s$ on $(0, t_{\max}]$, and $D_0(s)^{-1} (E \otimes \sigma_3) = \frac{1}{M} \bigl(\operatorname{diag}(K_{1, s}, K_{2, s}) T_+(t_s)\bigr) \otimes \sigma_3$. Putting
$$
N_s := P(t_s)^{-1} \operatorname{diag}(K_{1, s}, K_{2, s}) P(t_s) \operatorname{diag}\bigl(1, \tfrac{\lambda_-(t_s)}{\lambda_+(t_s)}\bigr) P(t_s)^{-1} P(t_{s-1}),
\qquad
H_s := \bigl(P(t_s)^{-1} \operatorname{diag}(1, 0) P(t_s)\bigr) \otimes (K_{1, s} Q_{\mathrm{off}}),
$$
we obtain $\mathcal{T}_s = (I - \frac{1}{s} H_s)(N_s \otimes \sigma_3) + E_s$, with $\|E_s\|_{\mathcal{Y}_A} \le C_V'' (\frac{1}{s^2} + \frac{1}{M})$ uniformly for $A \in [0, A_{\mathrm{top}}]$.

We estimate $N_s$ on each Fourier mode $\xi \in \mathbb{Z} - \frac{1}{2}$. Write $K_{1, s}(\xi) = \frac{s}{s - i\sqrt{3}\xi}$ and $K_{2, s}(\xi) = \frac{M - s}{M - s - i\sqrt{3}(\xi + q_0)}$. Since $M - s \ge M/2$,
$$
|K_{2, s}(\xi) - K_{1, s}(\xi)| = \frac{|(M - 2s) \sqrt{3}\xi - s \sqrt{3} q_0|}{|s - i\sqrt{3}\xi| \, |M - s - i\sqrt{3}(\xi + q_0)|} \le \frac{2\sqrt{3}(|\xi| + |q_0|)}{s} = \frac{2\sqrt{3}(|\xi| + |q_0|)}{M t_s}.
$$
Also $|K_{2, s}(\xi) - K_{1, s}(\xi)| \le 2$. Write $\operatorname{diag}(K_{1, s}, K_{2, s}) = K_{1, s} I_2 + (K_{2, s} - K_{1, s}) \operatorname{diag}(0, 1)$, so
$$
P(t_s)^{-1} \operatorname{diag}(K_{1, s}, K_{2, s}) P(t_s) \operatorname{diag}\bigl(1, \tfrac{\lambda_-}{\lambda_+}\bigr)
= K_{1, s} \operatorname{diag}\bigl(1, \tfrac{\lambda_-}{\lambda_+}\bigr) + (K_{2, s} - K_{1, s}) B(t_s),
$$
where $B(t) := P(t)^{-1} \operatorname{diag}(0, 1) P(t) \operatorname{diag}(1, \lambda_-(t)/\lambda_+(t))$. Since the $(2, 1)$ entry of $P(t)$ is $O(t)$ and $|\lambda_-(t)/\lambda_+(t)| \le C t$, we have $\|B(t)\| \le C_B t$ on $(0, t_{\max}]$ (with $C_B$ depending only on $\kappa, \mu$). Since $|K_{1, s}(\xi)| \le 1$, $|\lambda_-(t_s)/\lambda_+(t_s)| \le 1$, and $\|P(t_s)^{-1} P(t_{s-1})\| \le 1 + C_P / M$, setting $C_1 := 2\sqrt{3} C_B$ gives
$$
\|N_s(\xi)\| \le \Bigl(1 + \frac{C_1 (|\xi| + |q_0|)}{M}\Bigr) \Bigl(1 + \frac{C_P}{M}\Bigr) \le e^{C_1 |\xi| / M} \Bigl(1 + \frac{C_1'}{M}\Bigr),
$$
where $C_1'$ depends only on $\kappa, \mu, q_0$. Because $A(s) + C_1 / M = A(s - 1)$, this yields $\|N_s\|_{\mathcal{Y}_{A(s-1)} \to \mathcal{Y}_{A(s)}} \le 1 + C_1' / M$. In addition, using $|K_{2, s} - K_{1, s}| \le 2$, $|\lambda_-/\lambda_+| \le C t_s$, and $\|P(t_s)^{-1} P(t_{s-1}) - I\| \le C_P / M \le C_P t_s$, we have $\|N_s - \operatorname{diag}(K_{1, s}, 0)\|_{\mathcal{Y}_A} \le C_N t_s$ uniformly in $A$ (in particular $\|N_s\|_{\mathcal{Y}_A} \le 1 + C_N$).

Now consider the two-step product $\mathcal{T}_s \mathcal{T}_{s-1}$ for $s \ge S_0 + 2$:
$$
\mathcal{T}_s \mathcal{T}_{s-1} = (N_s N_{s-1}) \otimes I_2 - \frac{1}{s} H_s (N_s \otimes \sigma_3)(N_{s-1} \otimes \sigma_3) - \frac{1}{s-1} (N_s \otimes \sigma_3) H_{s-1} (N_{s-1} \otimes \sigma_3) + \widetilde{E}_s,
$$
where $\|\widetilde{E}_s\|_{\mathcal{Y}_{A(s-2)}} \le C_3 (\frac{1}{s^2} + \frac{1}{M})$. In the two cross-terms, replacing $N_s$ and $N_{s-1}$ by $\operatorname{diag}(K_{1, s}, 0)$ and $\operatorname{diag}(K_{1, s-1}, 0)$ incurs an error of order $\frac{t_s}{s} = \frac{1}{M}$ on $\mathcal{Y}_{A(s-2)}$. Furthermore, since $P(t)^{-1} \operatorname{diag}(1, 0) P(t) = \begin{pmatrix} 1 + O(t) & O(1) \\ O(t) & O(t) \end{pmatrix}$, multiplying on the right by $\operatorname{diag}(1, 0)$ gives $\operatorname{diag}(1, 0) + O(t)$. Thus, up to another $O(t_s / s) = O(1/M)$ error, and using $\sigma_3 Q_{\mathrm{off}} \sigma_3 = -Q_{\mathrm{off}}$, the sum of the two cross-terms equals
$$
\operatorname{diag}(1, 0) \otimes \Bigl( -\frac{1}{s} K_{1, s} Q_{\mathrm{off}} K_{1, s} K_{1, s-1} + \frac{1}{s-1} K_{1, s} K_{1, s-1} Q_{\mathrm{off}} K_{1, s-1} \Bigr),
$$
whose $\mathcal{Y}_{A(s-2)}$-norm is at most $C_4 / s^2$ by (5.1) and (5.2) (as in Step 2 of Proposition 5.1). Since $A(s) \le A(s - 2)$, we have $\|X\|_{\mathcal{Y}_{A(s-2)} \to \mathcal{Y}_{A(s)}} \le \|X\|_{\mathcal{Y}_{A(s-2)}}$, and hence
$$
\|\mathcal{T}_s \mathcal{T}_{s-1}\|_{\mathcal{Y}_{A(s-2)} \to \mathcal{Y}_{A(s)}} \le 1 + C_5 \Bigl(\frac{1}{s^2} + \frac{1}{M}\Bigr).
$$
Also any single step satisfies $\|\mathcal{T}_s\|_{\mathcal{Y}_{A(s-1)} \to \mathcal{Y}_{A(s)}} \le C_6$. Since $\sum_{s = S_0 + 1}^{\lfloor t_{\max} M \rfloor} (\frac{1}{s^2} + \frac{1}{M}) \le 2$, multiplying over pairs (plus at most one single step if $s - j$ is odd) and undoing the uniformly bounded factors $P(t) \otimes G_0$ yields (6.8). $\square$

Next we state the one-step WKB expansion in the $P(t)$ basis and deduce the asymptotic of $F^{\mathrm{hom}}_{s_1}$ at $s_1 := \lfloor t_0 M \rfloor$. Write $\mathcal{V} := D_\eta I_4 + \operatorname{diag}(0, \delta) \otimes I_2 + V_{\mathrm{tot}}(\eta)$, and for $t \in (0, t_{\max}]$ define the $4 \times 4$ operator matrices (indexed by $a = (j, \tau) \in \{+, -\} \times \{+, -\}$):
$$
\Lambda(t) := \operatorname{diag}(\lambda_+(t), \lambda_-(t)) \otimes \sigma_3,
\qquad
\mu_{(j, \tau)}(t) := \tau \lambda_j(t),
$$
$$
\mathcal{B}(t) := -\Lambda(t) \bigl(P(t)^{-1} P'(t) \otimes I_2\bigr) - \bigl(P(t)^{-1} D(t)^{-1} \otimes I_2\bigr) \mathcal{V} \bigl(P(t) \otimes I_2\bigr) \Lambda(t). \tag{6.9}
$$
Since $(P^{-1} P')_{11} = 0$, Lemma 6.1(2) gives $\mathcal{B}_{(+, \tau), (+, \tau)}(t) = \tau \lambda_+(t) \mathcal{L}_\tau(t)$ (with $R = R(t)$ and $z = z(t)$).

**Lemma 6.4 (One-step WKB expansion).** *Fix $A \ge 0$ and $q_0 \in \mathbb{Z}$. For all sufficiently large $M$, all $s \in \{S_0 + 1, \dots, \lfloor t_{\max} M \rfloor\}$, and all $c \in \mathcal{Y}_{A, 2} \otimes \mathbb{C}^4$,*
$$
(P(t_s)^{-1} \otimes I_2) \mathcal{A}_s (P(t_{s-1}) \otimes I_2) c = \frac{1}{M} \Bigl(\Lambda(t_s) + \frac{1}{M} \mathcal{B}(t_s)\Bigr) c + \mathcal{E}_s c,
$$
*where $\|\mathcal{E}_s c\|_{\mathcal{Y}_A} \le \frac{C(A, q_0)}{s^3} \|c\|_{\mathcal{Y}_{A, 2}}$.*

*Proof.* Write $\widetilde{M}_0(s) = X + \mathcal{V} - \Sigma_s$ with $X := M D(t_s) \otimes I_2 = \operatorname{diag}(s, M - s) \otimes I_2$. Since $\|X^{-1}\|_{\mathcal{Y}_{A, r}} = s^{-1}$ and $\|\widetilde{M}_0(s)^{-1}\|_{\mathcal{Y}_A} \le 2 s^{-1}$ (for $S_0 \ge S_{\min}(A)$), the exact resolvent identity
$$
\widetilde{M}_0(s)^{-1} - X^{-1} + X^{-1} \mathcal{V} X^{-1} = \widetilde{M}_0(s)^{-1} \bigl(\mathcal{V} X^{-1} \mathcal{V} X^{-1} + \Sigma_s X^{-1} - \Sigma_s X^{-1} \mathcal{V} X^{-1}\bigr)
$$
(checked by multiplying on the left by $\widetilde{M}_0(s) = X + \mathcal{V} - \Sigma_s$ on $\mathcal{Y}_{A, 2}$) has norm from $\mathcal{Y}_{A, 2}$ to $\mathcal{Y}_A$ at most $C s^{-3}$, because $\|\mathcal{V}\|_{\mathcal{Y}_{A, r+1} \to \mathcal{Y}_{A, r}} \le C$ and $\|\Sigma_s\|_{\mathcal{Y}_A} \le C s^{-1}$. Applying this to $-M_+ (P(t_{s-1}) \otimes I_2) c$, writing $P(t_s)^{-1} P(t_{s-1}) = I - \frac{1}{M} P(t_s)^{-1} P'(t_s) + O(M^{-2})$, and noting $\|\frac{1}{M} \Lambda(t_s)\| \le C s^{-1}$, $\|\frac{1}{M} D(t_s)^{-1}\| = s^{-1}$, and $M^{-1} \le s^{-1}$, the cross-terms of order $s^{-1} M^{-2}$ and $s^{-2} M^{-1}$ are all bounded by $C s^{-3}$ from $\mathcal{Y}_{A, 2}$ to $\mathcal{Y}_A$. $\square$

**Proposition 6.5 (Initial-zone WKB).** *Fix $A_0 \ge 0$ and $q_0 \in \mathbb{Z}$, and set $s_1 := \lfloor t_0 M \rfloor$ and $S_0 := S_0(M) = \lfloor \frac{\ln M}{10 \ln\ln M} \rfloor$. Define for $t \in (0, t_{\max}]$,*
$$
f_+^{\mathrm{lead}}(t, \eta) := \exp\Bigl(g_1(z(t), \eta) - \frac{\delta}{2} \ln\bigl(1 - z(t)^2\bigr)\Bigr) \, \Phi_0\Bigl(\eta + \sqrt{3} \ln\frac{M \kappa z(t)}{\mu}\Bigr),
$$
*and $f_-^{\mathrm{lead}}(t, \eta) := -i f_+^{\mathrm{lead}}(t, \eta + \pi)$. Then there exists $C = C(A_0, q_0) > 0$ such that for all sufficiently large $M$ (with $M + q_0$ even),*
$$
\Bigl\| F^{\mathrm{hom}}_{s_1} - \Lambda_{s_1} \, v_+(t_{s_1}) \otimes \begin{pmatrix} f_+^{\mathrm{lead}}(t_{s_1}) \\ (-1)^{s_1} f_-^{\mathrm{lead}}(t_{s_1}) \end{pmatrix} \Bigr\|_{\mathcal{Y}_{A_0}} \le \frac{C}{S_0} \Lambda_{s_1}. \tag{6.10}
$$

*Proof.* Set $A_{\mathrm{top}} := A_0 + C_1$ (with $C_1$ from Lemma 6.3) and $A(s) := A_0 + C_1 (t_{\max} - s/M) \in [A_0, A_{\mathrm{top}}]$. Since $g_1(z(t), \eta + \pi) = -g_1(z(t), \eta)$, Lemma 6.1(2) gives $\partial_t f_\tau^{\mathrm{lead}} = \mathcal{L}_\tau(t) f_\tau^{\mathrm{lead}}$ for both $\tau \in \{+, -\}$. Because $z(t) \in [0, z(t_0)]$ with $z(t_0) < 1$ is smooth and $z'(0) = \mu/\kappa > 0$, we have $|z'(t)/z(t)| \le C t^{-1}$, $|(z'/z)'(t)| \le C t^{-2}$, and the coefficients of $\mathcal{L}_\tau(t)$ (resp. $\partial_t \mathcal{L}_\tau(t)$) are bounded by $C t^{-1}$ (resp. $C t^{-2}$). Since $\Phi_0 \in \mathcal{Y}_{A_{\mathrm{top}}, 4}$ and real shifts of $\eta$ are isometries on $\mathcal{Y}_{A_{\mathrm{top}}, r}$, for all $t \in (0, t_0]$ and $r \in \{0, 1, 2, 3\}$:
$$
\|f_\tau^{\mathrm{lead}}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, 3}} \le C,
\qquad
\|\partial_t f_\tau^{\mathrm{lead}}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, 2}} \le \frac{C}{t},
\qquad
\|\partial_t^2 f_\tau^{\mathrm{lead}}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, 0}} \le \frac{C}{t^2},
$$
uniformly in $M$.

For $s \in \{S_0, \dots, s_1\}$, define $c^{(0)}_s \in \mathcal{Y}_{A_{\mathrm{top}}, 3} \otimes \mathbb{C}^4$ by $c^{(0)}_{s, (+, \tau)} := \Lambda_s \tau^s f_\tau^{\mathrm{lead}}(t_s)$ and $c^{(0)}_{s, (-, \tau)} := 0$. On $(0, t_0]$, for every $b = (+, \tau)$ and every $a \neq b$, we have $|\mu_b(t) - \mu_a(t)| \ge (1 - \vartheta_0) \lambda_+(t) \ge c_0' t^{-1}$ (if $a = (+, -\tau)$, $|\mu_b - \mu_a| = 2\lambda_+$; if $a = (-, \pm\tau)$, $|\mu_b - \mu_a| \ge \lambda_+ - |\lambda_-| \ge (1 - \vartheta_0)\lambda_+$). Set $Q_{ab}(t) := (\mu_b(t) - \mu_a(t))^{-1} \mathcal{B}_{ab}(t)$. Since $\|\mathcal{B}_{ab}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, r+1} \to \mathcal{Y}_{A_{\mathrm{top}}, r}} \le C t^{-2}$ and $\|\partial_t \mathcal{B}_{ab}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, 1} \to \mathcal{Y}_{A_{\mathrm{top}}}} \le C t^{-3}$ and $|\partial_t(\mu_b - \mu_a)| \le C t^{-2}$, we have $\|Q_{ab}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, r+1} \to \mathcal{Y}_{A_{\mathrm{top}}, r}} \le C t^{-1}$ ($r = 0, 1, 2$) and $\|\partial_t Q_{ab}(t)\|_{\mathcal{Y}_{A_{\mathrm{top}}, 1} \to \mathcal{Y}_{A_{\mathrm{top}}}} \le C t^{-2}$. Define
$$
c^{(1)}_{s, a} := \frac{1}{M} \sum_{b \in \{(+, +), (+, -)\} \setminus \{a\}} Q_{ab}(t_s) c^{(0)}_{s, b},
\qquad
W_s := (P(t_s) \otimes I_2) \bigl(c^{(0)}_s + c^{(1)}_s\bigr).
$$
Then $\|c^{(1)}_s\|_{\mathcal{Y}_{A_{\mathrm{top}}, 2}} \le \frac{C}{s} \Lambda_s$. Let $r_s := W_s - \mathcal{A}_s W_{s-1}$ for $S_0 < s \le s_1$. By Lemma 6.4 (noting $\Lambda_{s-1} / \Lambda_s = M / \lambda_+(t_s) \le C s$), writing $\tilde{r}_s := (P(t_s)^{-1} \otimes I_2) r_s$:
- For the diagonal part of $c^{(0)}$ at $b = (+, \tau)$, since $\frac{\mu_b(t_s)}{M} \Lambda_{s-1} \tau^{s-1} = \Lambda_s \tau^s$,
  $$
  c^{(0)}_{s, b} - \frac{\mu_b(t_s)}{M} \Bigl(1 + \frac{1}{M} \mathcal{L}_\tau(t_s)\Bigr) c^{(0)}_{s-1, b} = \Lambda_s \tau^s \Bigl(f_\tau^{\mathrm{lead}}(t_s) - f_\tau^{\mathrm{lead}}(t_{s-1}) - \frac{1}{M} \mathcal{L}_\tau(t_s) f_\tau^{\mathrm{lead}}(t_{s-1})\Bigr).
  $$
  Since $\mathcal{L}_\tau(t_s) f_\tau^{\mathrm{lead}}(t_{s-1}) = \partial_t f_\tau^{\mathrm{lead}}(t_s) - \mathcal{L}_\tau(t_s)(f_\tau^{\mathrm{lead}}(t_s) - f_\tau^{\mathrm{lead}}(t_{s-1}))$, Taylor's theorem (with $t_{s-1} \ge \frac{1}{2} t_s$) bounds this in $\mathcal{Y}_{A_{\mathrm{top}}}$ by $C \Lambda_s M^{-2} t_s^{-2} = C s^{-2} \Lambda_s$.
- For each off-diagonal pair $a \neq b$ ($b = (+, \tau)$), using $Q_{ab}(t_s) - \frac{\mu_a(t_s)}{\mu_b(t_s)} Q_{ab}(t_s) = \frac{\mathcal{B}_{ab}(t_s)}{\mu_b(t_s)}$ and $c^{(0)}_{s-1, b} = \frac{M}{\mu_b(t_s)} \Lambda_s \tau^s f_\tau^{\mathrm{lead}}(t_{s-1})$,
  $$
  \frac{1}{M} Q_{ab}(t_s) c^{(0)}_{s, b} - \frac{\mu_a(t_s)}{M^2} Q_{ab}(t_{s-1}) c^{(0)}_{s-1, b} - \frac{1}{M^2} \mathcal{B}_{ab}(t_s) c^{(0)}_{s-1, b}
  $$
  $$
  = \frac{\Lambda_s \tau^s}{M} \Bigl[ Q_{ab}(t_s) \bigl(f_\tau^{\mathrm{lead}}(t_s) - f_\tau^{\mathrm{lead}}(t_{s-1})\bigr) + \frac{\mu_a(t_s)}{\mu_b(t_s)} \bigl(Q_{ab}(t_s) - Q_{ab}(t_{s-1})\bigr) f_\tau^{\mathrm{lead}}(t_{s-1}) \Bigr],
  $$
  which is bounded in $\mathcal{Y}_{A_{\mathrm{top}}}$ by $C \Lambda_s M^{-2} t_s^{-2} = C s^{-2} \Lambda_s$.
- Finally, $\|\frac{1}{M^2} \mathcal{B}(t_s) c^{(1)}_{s-1}\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C M^{-2} t_s^{-2} \cdot s^{-1} \Lambda_{s-1} \le C s^{-2} \Lambda_s$, and $\|\mathcal{E}_s (c^{(0)}_{s-1} + c^{(1)}_{s-1})\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C s^{-3} \Lambda_{s-1} \le C s^{-2} \Lambda_s$.

Thus $\|r_s\|_{\mathcal{Y}_{A(s)}} \le \|r_s\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C s^{-2} \Lambda_s$ for all $S_0 < s \le s_1$.

At $s = S_0$, since $\frac{j \lambda_+(j/M)}{M \kappa} = 1 + O(j/M)$, we have $\Lambda_{S_0} = \frac{\kappa^{S_0}}{S_0!} (1 + O(S_0^2 / M))$. Also $\frac{M \kappa z(t_{S_0})}{\mu} = S_0 (1 + O(S_0 / M))$, $g_1(z(t_{S_0}), \eta) = \frac{\kappa}{\sqrt{3}}\sin(\eta + \frac{\pi}{3}) + O(S_0 / M)$, $\ln(1 - z(t_{S_0})^2) = O(S_0^2 / M^2)$, and $v_+(t_{S_0}) = (1, 0)^T + O(S_0 / M)$. Combining with Proposition 5.1 (and parity (4.1) for the $\tau = -$ component) and $\|c^{(1)}_{S_0}\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C S_0^{-1} \Lambda_{S_0}$ yields $\|W_{S_0} - (\widehat{u}_{0, S_0}, 0)\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C (S_0^{-1} + S_0^2 M^{-1}) \Lambda_{S_0} \le C' S_0^{-1} \Lambda_{S_0}$. Moreover, for large $M$, $S_0 \le \ln M$, so $S_0! \le S_0^{S_0} \le \exp(\frac{\ln M}{10 \ln\ln M} \ln\ln M) = M^{1/10}$ and $\kappa^{-S_0} \le M^{1/20}$, giving $\Lambda_{S_0}^{-1} \le 2 M^{3/20}$. By (4.9), $\|F^{\mathrm{hom}}_{S_0} - (\widehat{u}_{0, S_0}, 0)\|_{\mathcal{Y}_{A_{\mathrm{top}}}} \le C M^{-1/2} \le C M^{-7/20} \Lambda_{S_0} \le C S_0^{-1} \Lambda_{S_0}$.

By Duhamel's identity, $F^{\mathrm{hom}}_{s_1} - W_{s_1} = \mathcal{U}(s_1, S_0)(F^{\mathrm{hom}}_{S_0} - W_{S_0}) - \sum_{s = S_0 + 1}^{s_1} \mathcal{U}(s_1, s) r_s$. Applying Lemma 6.3 and $\sum_{s > S_0} s^{-2} \le S_0^{-1}$, together with $\|c^{(1)}_{s_1}\|_{\mathcal{Y}_{A_0}} \le C s_1^{-1} \Lambda_{s_1} \le C S_0^{-1} \Lambda_{s_1}$, gives (6.10). $\square$

---

## 7. Regime 1: $0 < \mu < \kappa$

Assume throughout this section that $0 < \mu < \kappa$, and set $\rho_0 := \sqrt{\kappa^2 - \mu^2} > 0$ and $z_h := z(\frac{1}{2}) = \frac{\mu}{\kappa + \rho_0} \in (0, 1)$. Here $t_0 = \frac{1}{4}$ and $t_{\max} = \frac{1}{2}$. On $(0, \frac{1}{2}]$, $R(t) \ge \rho_0 > 0$, $\lambda_+(t) > 0 > \lambda_-(t)$ (since $\det T_+(t) = -\frac{\rho_0^2}{t(1-t)} < 0$), and
$$
\frac{|\lambda_-(t)|}{\lambda_+(t)} = \frac{R(t) - \kappa(1 - 2t)}{R(t) + \kappa(1 - 2t)}.
$$
Since $\rho_0 \le R(t) \le \kappa$ on $[0, \frac{1}{2}]$, there exist constants $0 < \gamma_1 \le \gamma_2$ (depending only on $\kappa, \mu$) such that for all $t \in [\frac{1}{8}, \frac{1}{2}]$,
$$
e^{-\gamma_2 (1 - 2t)} \le \frac{|\lambda_-(t)|}{\lambda_+(t)} \le e^{-\gamma_1 (1 - 2t)}. \tag{7.1}
$$
(Indeed, $R(t) - \kappa(1 - 2t) = \frac{4 \rho_0^2 t(1-t)}{R(t) + \kappa(1-2t)} \ge \frac{7 \rho_0^2}{32 \kappa} > 0$ on $[\frac{1}{8}, \frac{1}{2}]$, and $1 - \frac{|\lambda_-|}{\lambda_+} = \frac{2\kappa(1-2t)}{R(t) + \kappa(1-2t)} \asymp 1 - 2t$.) Also $\lambda_+(t) \ge \frac{R(t)}{2 t(1-t)} \ge 2 \rho_0$ on $(0, \frac{1}{2}]$.

**Proposition 7.1 (Lower bound for $0 < \mu < \kappa$).** *If $0 < \mu < \kappa$, there exist $q_0 \in \mathbb{Z}$, a constant $C > 0$, and a sequence of integers $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$ such that for $s_\ast = \lfloor M_n / 2 \rfloor$,*
$$
|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n).
$$

*Proof.* *Step 1: Choice of $q_0$ and $M_n$.* Consider the function
$$
H(\eta) := \sin\eta \, e^{g_1(z_h, \eta) + g_1(z_h, -\eta)} \, \Phi_0(\eta) \Phi_0(-\eta).
$$
Since $\Phi_0$ is a nonzero entire $2\pi$-antiperiodic function (Proposition 5.1) and $g_1(z_h, \cdot)$ is entire and $2\pi$-periodic, $H$ is an entire $2\pi$-periodic function. It is not identically zero, because each of $\sin\eta$, $\Phi_0(\eta)$, and $\Phi_0(-\eta)$ is a nonzero entire function (hence has only isolated zeros) and the exponential never vanishes. By uniqueness of Fourier coefficients of continuous $2\pi$-periodic functions, there exists $q_0 \in \mathbb{Z}$ such that
$$
I_0 := \int_0^{2\pi} e^{i q_0 \eta} H(\eta) \, \frac{d\eta}{2\pi} \neq 0.
$$
Fix this $q_0$ (and set $\delta := -i\sqrt{3} q_0$). Note that $\frac{\kappa z_h}{\mu} = \frac{\kappa}{\kappa + \rho_0} > 0$. By Lemma 6.2 (with $\theta = 0$), choose a sequence $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$ such that $\theta_{M_n} := \sqrt{3} \ln\frac{M_n \kappa}{\kappa + \rho_0}$ satisfies $\theta_{M_n} - 2\pi k_n \to 0$ for some integers $k_n$.

*Step 2: Propagation from $s_1 = \lfloor M/4 \rfloor$ to $s \in \{s_\ast - 1, s_\ast\}$.* Let $q \in \{q_0, -q_0\}$ (with $\delta_q := -i\sqrt{3} q$), let $M$ be large with $M + q$ even, $s_\ast := \lfloor M/2 \rfloor$, and $s_1 := \lfloor M/4 \rfloor$. Let $C_1$ be from Lemma 6.3, and apply Proposition 6.5 with $A_0 := C_1 + 4$ (noting $\mathcal{Y}_{C_1 + 4} \hookrightarrow \mathcal{Y}_{C_1, 3}$ since $(1 + |\xi|)^3 \le e^{3|\xi|}$). Decompose $F^{\mathrm{hom}}_{s_1} = F^{\mathrm{hom}}[M, q]_{s_1}$ in the $P(t_{s_1})$ basis as
$$
F^{\mathrm{hom}}_{s_1} = \Lambda_{s_1} \Bigl( v_+(t_{s_1}) \otimes \begin{pmatrix} \phi_+ \\ (-1)^{s_1} \phi_- \end{pmatrix} + v_-(t_{s_1}) \otimes \psi_{\mathrm{in}} \Bigr).
$$
By Proposition 6.5 (and parity (4.1) of $F^{\mathrm{hom}}_{s_1}$), $\phi_-(\eta) = -i \phi_+(\eta + \pi)$, $\|\phi_+ - f_+^{\mathrm{lead}}(t_{s_1})\|_{\mathcal{Y}_{C_1, 3}} \le C S_0^{-1}$, $\|\phi_+\|_{\mathcal{Y}_{C_1, 3}} \le C$, and $\|\psi_{\mathrm{in}}\|_{\mathcal{Y}_{C_1, 3}} \le C S_0^{-1}$. (Here $f_+^{\mathrm{lead}}$ is taken with $\delta = \delta_q$.)

First we bound the contribution of the $v_-$ piece $\Lambda_{s_1} v_-(t_{s_1}) \otimes \psi_{\mathrm{in}}$. For $s \in \{s_1, \dots, s_\ast\}$, set
$$
X_s := \Lambda_{s_1} \Bigl(\prod_{\ell = s_1 + 1}^{s} \frac{\lambda_-(t_\ell)}{M}\Bigr) v_-(t_s) \otimes \sigma_3^{s - s_1} \psi_{\mathrm{in}}.
$$
By (7.1), setting $\beta_s := \prod_{\ell = s_1 + 1}^s \frac{|\lambda_-(t_\ell)|}{\lambda_+(t_\ell)}$, for $s \le \lfloor 3M/8 \rfloor$ we have $1 - 2 t_\ell \ge \frac{1}{4}$ so $\beta_s \le e^{-\gamma_1 (s - s_1)/4}$, and for $s > \lfloor 3M/8 \rfloor$ we have $\beta_s \le e^{-\gamma_1 M / 40}$ (for large $M$). Thus $\sum_{s = s_1 + 1}^{s_\ast} \beta_{s-1} \le C$ and $\beta_{s_\ast - 1}, \beta_{s_\ast} \le e^{-\gamma_1 M / 40}$. By Lemma 6.4 (with $s \ge M/5$), $\|X_s - \mathcal{A}_s X_{s-1}\|_{\mathcal{Y}_{C_1}} \le C M^{-2} \beta_{s-1} \Lambda_{s-1} \le C M^{-1} \beta_{s-1} \Lambda_s$. Applying Duhamel and Lemma 6.3 (with $A_{\mathrm{end}} = 0$, so $A(s) \le C_1$) gives, for $s \in \{s_\ast - 1, s_\ast\}$,
$$
\|\mathcal{U}(s, s_1) X_{s_1}\|_{\mathcal{Y}} \le \|X_s\|_{\mathcal{Y}} + C \Lambda_s \sum_{j = s_1 + 1}^s \frac{\beta_{j-1}}{M} \le \frac{C'}{M} \Lambda_s. \tag{7.2}
$$

Next, for the $v_+$ piece, define $\widetilde{\Phi}(\eta) := \exp\bigl(-g_1(z(t_{s_1}), \eta - \alpha_1) + \frac{\delta_q}{2}\ln(1 - z(t_{s_1})^2)\bigr) \phi_+(\eta - \alpha_1)$ with $\alpha_1 := \sqrt{3}\ln\frac{M \kappa z(t_{s_1})}{\mu}$ (so $\widetilde{\Phi} \in \mathcal{Y}_{C_1 + 4}$ is holomorphic on $|\operatorname{Im} \eta| < C_1 + 4$), and define $f_+(t, \eta)$ by (6.6) with $\tau = +$, $\delta = \delta_q$, $c_0 = M\kappa/\mu$, and $\Psi = \widetilde{\Phi}$, and $f_-(t, \eta) := -i f_+(t, \eta + \pi)$. Then $f_\pm(t_{s_1}) = \phi_\pm$, $\partial_t f_\tau = \mathcal{L}_\tau(t) f_\tau$ on $[t_{s_1}, \frac{1}{2}]$, $\|f_\tau(t)\|_{\mathcal{Y}_{C_1, 3}} + \|\partial_t f_\tau(t)\|_{\mathcal{Y}_{C_1, 2}} + \|\partial_t^2 f_\tau(t)\|_{\mathcal{Y}_{C_1}} \le C$ uniformly in $M$ and $t \in [t_{s_1}, \frac{1}{2}]$, and $\|f_+(\frac{1}{2}) - f_+^{\mathrm{lead}}(\frac{1}{2})\|_{\mathcal{Y}} \le C S_0^{-1}$.

For $s \in \{s_1, \dots, s_\ast\}$, set $c^{(0)}_{s, (+, \tau)} := \Lambda_s \tau^s f_\tau(t_s)$ and $c^{(0)}_{s, (-, \tau)} := 0$. Among the three pairs $a \neq b$ with $b = (+, \tau)$:
- The two pairs $a = (+, -\tau)$ and $a = (-, \tau)$ are *non-resonant* on $[t_{s_1}, \frac{1}{2}]$: $|\mu_{(+, \tau)} - \mu_{(+, -\tau)}| = 2\lambda_+(t) \ge 4\rho_0$, and since $\lambda_-(t) < 0$, $|\mu_{(+, \tau)} - \mu_{(-, \tau)}| = \lambda_+(t) + |\lambda_-(t)| \ge 2\rho_0$. Define the non-resonant corrector
  $$
  c^{\mathrm{nr}}_{s, a} := \frac{1}{M} \sum_{\substack{b = (+, \tau) \\ a \in \{(+, -\tau), (-, \tau)\}}} Q_{ab}(t_s) c^{(0)}_{s, b}, \qquad Q_{ab}(t) := \frac{\mathcal{B}_{ab}(t)}{\mu_b(t) - \mu_a(t)}.
  $$
  Then $\|c^{\mathrm{nr}}_s\|_{\mathcal{Y}_{C_1, 2}} \le C M^{-1} \Lambda_s$.
- The pair $a = (-, -\tau)$ is *resonant* at $t = \frac{1}{2}$: note $\mu_{(-, -\tau)}(t) = (-\tau) \lambda_-(t) = \tau |\lambda_-(t)|$. Define $c^{\mathrm{res}}_s$ recursively by $c^{\mathrm{res}}_{s_1} := 0$, $c^{\mathrm{res}}_{s, (+, \tau)} := 0$, and for $s_1 < s \le s_\ast$,
  $$
  c^{\mathrm{res}}_{s, (-, -\tau)} := \frac{\mu_{(-, -\tau)}(t_s)}{M} c^{\mathrm{res}}_{s-1, (-, -\tau)} + \frac{1}{M^2} \mathcal{B}_{(-, -\tau), (+, \tau)}(t_s) c^{(0)}_{s-1, (+, \tau)}.
  $$
  Since $\mathcal{B}_{(-, -\tau), (+, \tau)}(t) = \tau \lambda_+(t) \beta_\tau(t, \eta)$ where $\beta_\tau(t, \eta) := -\frac{v_-(t)^T (V_{\mathrm{tot}})_{-\tau, \tau}(\eta) v_+(t)}{v_-(t)^T D(t) v_-(t)}$ (a smooth multiplication operator in $\eta$, with no $D_\eta$), unrolling yields
  $$
  c^{\mathrm{res}}_{s, (-, -\tau)} = \Lambda_s \tau^s \cdot \frac{1}{M} \sum_{j = s_1 + 1}^{s} \Pi(j, s) \, \beta_\tau(t_j, \cdot) f_\tau(t_{j-1}),
  \qquad
  \Pi(j, s) := \prod_{\ell = j + 1}^{s} \frac{|\lambda_-(t_\ell)|}{\lambda_+(t_\ell)}. \tag{7.3}
  $$
  By (7.1), since $1 - 2 t_\ell = \frac{M - 2\ell}{M} \ge \frac{2(s_\ast - \ell)}{M}$, for $s_1 < j \le s \le s_\ast$ we have
  $$
  \sum_{\ell = j + 1}^{s} (1 - 2 t_\ell) \ge \frac{2}{M} \sum_{k = s_\ast - s}^{s_\ast - j - 1} k \ge \frac{2(s - j)(s_\ast - s) + (s - j)(s - j - 1)}{M}.
  $$
  Hence $\Pi(j, s) \le C \exp\bigl(-\frac{\gamma_1}{M} \bigl(2(s - j)(s_\ast - s) + (s - j)^2\bigr)\bigr)$. Summing over $m = s - j \ge 0$ gives
  $$
  \frac{1}{M} \sum_{j = s_1 + 1}^{s} \Pi(j, s) \le \frac{C}{\sqrt{M} + (s_\ast - s)} \qquad (s_1 \le s \le s_\ast).
  $$
  (If $s_\ast - s \le \sqrt{M}$, use $\sum_{m \ge 0} e^{-\gamma_1 m^2 / M} \le 1 + \int_0^\infty e^{-\gamma_1 x^2 / M} dx \le C \sqrt{M}$; if $s_\ast - s > \sqrt{M}$, use $\sum_{m \ge 0} e^{-2\gamma_1 m (s_\ast - s)/M} = (1 - e^{-2\gamma_1 (s_\ast - s)/M})^{-1} \le C M / (s_\ast - s)$.) Consequently, $\|c^{\mathrm{res}}_s\|_{\mathcal{Y}_{C_1, 2}} \le \frac{C}{\sqrt{M} + (s_\ast - s)} \Lambda_s$.

Set $W_s := (P(t_s) \otimes I_2)(c^{(0)}_s + c^{\mathrm{nr}}_s + c^{\mathrm{res}}_s)$. By Lemma 6.4, the exact definition of $c^{\mathrm{res}}$ cancels the resonant off-diagonal term $\frac{1}{M^2} \mathcal{B}_{(-, -\tau), (+, \tau)}(t_s) c^{(0)}_{s-1, (+, \tau)}$, while the diagonal and non-resonant terms of $c^{(0)} + c^{\mathrm{nr}}$ cancel to $O(M^{-2} \Lambda_s)$ exactly as in Proposition 6.5. The only additional residual from $c^{\mathrm{res}}$ is $-\frac{1}{M^2} \mathcal{B}(t_s) c^{\mathrm{res}}_{s-1} - \mathcal{E}_s c^{\mathrm{res}}_{s-1}$, which has $\mathcal{Y}_{C_1}$-norm at most $\frac{C}{M (\sqrt{M} + s_\ast - s)} \Lambda_s$ (since $\Lambda_{s-1} \le C M \Lambda_s$). Thus
$$
\|W_s - \mathcal{A}_s W_{s-1}\|_{\mathcal{Y}_{C_1}} \le C \Bigl(\frac{1}{M^2} + \frac{1}{M(\sqrt{M} + s_\ast - s)}\Bigr) \Lambda_s \qquad (s_1 < s \le s_\ast).
$$
Since $\sum_{s = s_1 + 1}^{s_\ast} \frac{1}{\sqrt{M} + s_\ast - s} \le C \ln M$ and $\|W_{s_1} - (F^{\mathrm{hom}}_{s_1} - X_{s_1})\|_{\mathcal{Y}_{C_1}} = \|(P(t_{s_1}) \otimes I_2) c^{\mathrm{nr}}_{s_1}\|_{\mathcal{Y}_{C_1}} \le C M^{-1} \Lambda_{s_1}$, Duhamel, Lemma 6.3, and (7.2) yield, for $s \in \{s_\ast - 1, s_\ast\}$,
$$
\|F^{\mathrm{hom}}_s - (P(t_s) \otimes I_2)(c^{(0)}_s + c^{\mathrm{res}}_s)\|_{\mathcal{Y}} \le C \frac{\ln M}{M} \Lambda_s.
$$
Furthermore, for $s \in \{s_\ast - 1, s_\ast\}$, we have $|\frac{1}{2} - t_s| \le \frac{2}{M}$, and in (7.3), replacing $\beta_\tau(t_j, \cdot) f_\tau(t_{j-1})$ by $\beta_\tau(\frac{1}{2}, \cdot) f_\tau(\frac{1}{2})$ gives an error bounded by $\frac{C}{M} \sum_{m \ge 0} e^{-\gamma_1 m^2 / M} \frac{m + 3}{M} \le C' M^{-1}$. Setting $S_s := \frac{1}{M} \sum_{j = s_1 + 1}^s \Pi(j, s)$, we have $S_s \le C M^{-1/2}$, and by the lower bound in (7.1), for $s - j \le \lfloor \sqrt{M} \rfloor$ we have $\sum_{\ell = j+1}^s (1 - 2 t_\ell) \le \frac{1}{M} \sum_{k=0}^{\lfloor \sqrt{M} \rfloor + 2} (2k + 1) \le 4$ (for large $M$), so $\Pi(j, s) \ge e^{-4\gamma_2}$ and hence $S_s \ge \frac{1}{2} e^{-4\gamma_2} M^{-1/2}$. Also replacing $P(t_s)$ by $P(\frac{1}{2})$ and $f_\tau(t_s)$ by $f_\tau(\frac{1}{2})$ costs $O(M^{-1} \Lambda_s)$. Thus, for $s \in \{s_\ast - 1, s_\ast\}$, writing $v_\pm := v_\pm(\frac{1}{2})$,
$$
F^{\mathrm{hom}}_{s, +} = \Lambda_s \Bigl( f_+(\tfrac{1}{2}) v_+ + S_s (-1)^s \beta_-(\tfrac{1}{2}, \cdot) f_-(\tfrac{1}{2}) v_- \Bigr) + O_{\mathcal{Y}}\Bigl(\frac{\ln M}{M} \Lambda_s\Bigr),
$$
$$
F^{\mathrm{hom}}_{s, -} = \Lambda_s \Bigl( (-1)^s f_-(\tfrac{1}{2}) v_+ + S_s \beta_+(\tfrac{1}{2}, \cdot) f_+(\tfrac{1}{2}) v_- \Bigr) + O_{\mathcal{Y}}\Bigl(\frac{\ln M}{M} \Lambda_s\Bigr). \tag{7.4}
$$

*Step 3: Evaluation of the midpoint Wronskian.* Set $m_\ast := M - s_\ast - 1 \in \{s_\ast - 1, s_\ast\}$. Let $F := F^{\mathrm{hom}}[M, q_0]$ and $F' := F^{\mathrm{hom}}[M, -q_0]$, with corresponding functions $f_\pm$ (for $\delta_{q_0} = \delta$) and $f'_\pm$ (for $\delta_{-q_0} = -\delta$). Since $\lambda_+(t) \ge 2\rho_0$, we have $\Lambda_s \ge (2\rho_0 / M)^s \ge \exp(-\frac{1}{2} M \ln M - C M)$ for $s \in \{m_\ast, s_\ast\}$. By (4.10), replacing $\widehat{F}[M, q_0]$ and $\widehat{F}[M, -q_0]$ in $\mathcal{W}_{s_\ast}(M, q_0)$ by $F$ and $F'$ incurs an error at most $C e^{-1.05 M \ln M} (\Lambda_{s_\ast} + \Lambda_{m_\ast} + e^{-1.05 M \ln M}) \le C M^{-2} \Lambda_{s_\ast} \Lambda_{m_\ast}$ (for large $M$). Moreover, by (4.7), $\|F_{s_\ast + 1}\|_{\mathcal{Y}} \le C M^{-1} \|F_{s_\ast}\|_{\mathcal{Y}} \le C M^{-1} \Lambda_{s_\ast}$ and $\|F'_{m_\ast + 1}\|_{\mathcal{Y}} \le C M^{-1} \|F'_{m_\ast}\|_{\mathcal{Y}} \le C M^{-1} \Lambda_{m_\ast}$, so the backward term $\int \widehat{G}_{s_\ast}^T M_- \widehat{F}_{s_\ast + 1}$ is $O(M^{-2} \Lambda_{s_\ast} \Lambda_{m_\ast})$.

Define $G^{\mathrm{hom}}_{s_\ast + 1}(\eta) := -c_2 \omega_0 e^{i q_0 \eta} (J_b \otimes \sigma_1) F'_{m_\ast}(-\eta)$. Since $F_{s_\ast}$ and $F'_{m_\ast}$ satisfy (4.1) and $M + q_0$ is even, $G^{\mathrm{hom}}_{s_\ast + 1, -}(\eta) = +i (-1)^{s_\ast + 1} G^{\mathrm{hom}}_{s_\ast + 1, +}(\eta + \pi)$ (indeed, $F'_{m_\ast, +}(-\eta) = i (-1)^{m_\ast} F'_{m_\ast, -}(-\eta - \pi)$ and $e^{-i q_0 \pi} (-1)^{m_\ast} = (-1)^{M - s_\ast - 1 + q_0} = (-1)^{s_\ast + 1}$). By (4.6),
$$
\int_0^{2\pi} (G^{\mathrm{hom}}_{s_\ast + 1})^T M_+ F_{s_\ast} \, \frac{d\eta}{2\pi} = 2 \int_0^{2\pi} (G^{\mathrm{hom}}_{s_\ast + 1, +})^T E_+ F_{s_\ast, +} \, \frac{d\eta}{2\pi}.
$$
At $t = \frac{1}{2}$, write $u := z_h \in (0, 1)$, so $\kappa = \rho_0 \frac{1 + u^2}{1 - u^2}$, $\mu = \rho_0 \frac{2u}{1 - u^2}$, $r_0 = \frac{1 + u^2}{2u}$, and $p(u) = \frac{(1 - u^2)^2}{2u}$. Thus
$$
v_+ = \frac{\sqrt{1 + u^2}}{1 - u^2} \begin{pmatrix} 1 \\ i u \end{pmatrix},
\qquad
v_- = \frac{1 - u^2}{1 + u^2} \begin{pmatrix} -i u \\ 1 \end{pmatrix}.
$$
Notice $J_b v_+ = \frac{\sqrt{1 + u^2}}{1 - u^2} (i u, -1)^T = -\frac{(1 + u^2)^{3/2}}{(1 - u^2)^2} v_-$. Since $v_-^T E v_+ = 0$ and $v_-^T v_- = \frac{(1 - u^2)^3}{(1 + u^2)^2}$, $E v_- = -\rho_0 v_-$ (as $\lambda_-(\frac{1}{2}) = -2\rho_0$ and $D(\frac{1}{2}) = \frac{1}{2} I_2$), and $E_+ = -E$, we obtain
$$
(J_b v_+)^T E_+ v_+ = 0,
\qquad
(J_b v_+)^T E_+ v_- = (J_b v_-)^T E_+ v_+ = -\rho_0 \frac{1 - u^2}{\sqrt{1 + u^2}}.
$$
(Indeed, $J_b^T E_+ = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix} \begin{pmatrix} -\kappa & -i\mu \\ -i\mu & \kappa \end{pmatrix} = \begin{pmatrix} i\mu & -\kappa \\ -\kappa & -i\mu \end{pmatrix}$ is symmetric, so $(J_b v_-)^T E_+ v_+ = (J_b v_+)^T E_+ v_- = -\frac{(1+u^2)^{3/2}}{(1-u^2)^2} \rho_0 v_-^T v_- = -\rho_0 \frac{1-u^2}{\sqrt{1+u^2}}$.) Next, $(V_{\mathrm{tot}})_{-, +}(\eta) = -\frac{i}{2\sqrt{3}} I_2 - i \begin{pmatrix} \kappa \sin(\eta + \pi/3) & -i\mu \sin\eta \\ -i\mu \sin\eta & -\kappa \sin(\eta - \pi/3) \end{pmatrix}$. Since $v_-^T v_+ = 0$ and $\sin(\eta + \frac{\pi}{3}) + \sin(\eta - \frac{\pi}{3}) = \sin\eta$,
$$
\begin{pmatrix} -i u & 1 \end{pmatrix} (V_{\mathrm{tot}})_{-, +}(\eta) \begin{pmatrix} 1 \\ i u \end{pmatrix}
= -i \bigl( -i u \kappa \sin\eta - i \mu (1 + u^2) \sin\eta \bigr) = -\bigl(u \kappa + (1 + u^2)\mu\bigr) \sin\eta = -\frac{3 u (1 + u^2)}{1 - u^2} \rho_0 \sin\eta.
$$
Multiplying by $\frac{1}{\sqrt{1 + u^2}}$ and dividing by $-v_-^T D(\frac{1}{2}) v_- = -\frac{(1 - u^2)^3}{2(1 + u^2)^2}$ gives
$$
\beta_+(\tfrac{1}{2}, \eta) = \frac{6 u (1 + u^2)^{5/2}}{(1 - u^2)^4} \rho_0 \sin\eta,
\qquad
(J_b v_+)^T (-E_+) v_- \cdot \beta_+(\tfrac{1}{2}, \eta) = \frac{6 u (1 + u^2)^2}{(1 - u^2)^3} \rho_0^2 \sin\eta = \frac{3 \kappa^2 \mu}{\rho_0} \sin\eta.
$$
Also $(V_{\mathrm{tot}})_{+, -}(\eta) = (V_{\mathrm{tot}})_{-, +}(\eta + \pi)$, so $\beta_-(\frac{1}{2}, \eta) = \beta_+(\frac{1}{2}, \eta + \pi) = -\beta_+(\frac{1}{2}, \eta)$, and $\beta_+(\frac{1}{2}, -\eta) = -\beta_+(\frac{1}{2}, \eta)$.

Now substitute (7.4) into $(G^{\mathrm{hom}}_{s_\ast + 1, +}(\eta))^T E_+ F_{s_\ast, +}(\eta) = -c_2 \omega_0 e^{i q_0 \eta} (J_b F'_{m_\ast, -}(-\eta))^T E_+ F_{s_\ast, +}(\eta)$. The $v_+$-$v_+$ term vanishes because $(J_b v_+)^T E_+ v_+ = 0$; the $v_-$-$v_-$ term is $O(S_{s_\ast} S_{m_\ast}) = O(M^{-1})$; the two cross-terms are:
1. $S_{m_\ast} \beta_+(\frac{1}{2}, -\eta) (J_b v_-)^T E_+ v_+ \, f'_+(\frac{1}{2}, -\eta) f_+(\frac{1}{2}, \eta) = S_{m_\ast} \frac{3\kappa^2\mu}{\rho_0} \sin\eta \, f'_+(\frac{1}{2}, -\eta) f_+(\frac{1}{2}, \eta)$;
2. $S_{s_\ast} (-1)^{m_\ast + s_\ast} \beta_-(\frac{1}{2}, \eta) (J_b v_+)^T E_+ v_- \, f'_-(\frac{1}{2}, -\eta) f_-(\frac{1}{2}, \eta)$. Using $f_-(\frac{1}{2}, \eta) = -i f_+(\frac{1}{2}, \eta + \pi)$, $f'_-(\frac{1}{2}, -\eta) = -i f'_+(\frac{1}{2}, -\eta + \pi) = +i f'_+(\frac{1}{2}, -(\eta + \pi))$ (by $2\pi$-antiperiodicity), $(-i)(+i) = 1$, $(-1)^{m_\ast + s_\ast} = (-1)^{M - 1} = -(-1)^{q_0}$, and $\beta_-(\frac{1}{2}, \eta) = \beta_+(\frac{1}{2}, \eta + \pi)$, multiplying by $e^{i q_0 \eta} = (-1)^{q_0} e^{i q_0 (\eta + \pi)}$ and shifting $\eta + \pi \mapsto \eta$ in the integral gives $S_{s_\ast} \frac{3\kappa^2\mu}{\rho_0} \int_0^{2\pi} e^{i q_0 \eta} \sin\eta \, f'_+(\frac{1}{2}, -\eta) f_+(\frac{1}{2}, \eta) \, \frac{d\eta}{2\pi}$.

Combining both terms and replacing $f_+(\frac{1}{2}), f'_+(\frac{1}{2})$ by $f_+^{\mathrm{lead}}(\frac{1}{2}), (f'_+)^{\mathrm{lead}}(\frac{1}{2})$ (error $O(S_0^{-1} M^{-1/2})$), and noting that the factors $e^{-\frac{\delta}{2}\ln(1 - z_h^2)}$ and $e^{+\frac{\delta}{2}\ln(1 - z_h^2)}$ cancel, we obtain
$$
\frac{\mathcal{W}_{s_\ast}(M, q_0)}{\Lambda_{s_\ast} \Lambda_{m_\ast} (S_{s_\ast} + S_{m_\ast})} = -2 c_2 \omega_0 \frac{3 \kappa^2 \mu}{\rho_0} \int_0^{2\pi} e^{i q_0 \eta} \sin\eta \, e^{g_1(z_h, \eta) + g_1(z_h, -\eta)} \Phi_0(\eta + \theta_M) \Phi_0(-\eta + \theta_M) \, \frac{d\eta}{2\pi} + O\Bigl(\frac{1}{S_0} + \frac{\ln M}{\sqrt{M}}\Bigr).
$$
Along $M = M_n$, since $\Phi_0(\eta + 2\pi k_n) \Phi_0(-\eta + 2\pi k_n) = (-1)^{2 k_n} \Phi_0(\eta) \Phi_0(-\eta) = \Phi_0(\eta) \Phi_0(-\eta)$ and $\theta_{M_n} - 2\pi k_n \to 0$, the integral converges to $I_0 \neq 0$, while $S_0^{-1} + M_n^{-1/2} \ln M_n \to 0$. Since $|c_2| = \sqrt{3}/2$, $|\omega_0| = 1$, $S_{s_\ast} + S_{m_\ast} \ge e^{-4\gamma_2} M_n^{-1/2}$, and $\Lambda_{s_\ast} \Lambda_{m_\ast} \ge (2\rho_0 / M_n)^{M_n - 1}$, passing to large $n$ gives $|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n)$. $\square$

---

## 8. Regime 2: $\mu = \kappa$

Assume throughout this section that $\mu = \kappa > 0$ (so $r_0 = 1$). Then $E = \kappa \begin{pmatrix} 1 & i \\ i & -1 \end{pmatrix} = \kappa u u^T$ where $u := (1, i)^T$, so $M_+ = -\kappa (u u^T) \otimes \sigma_3$, $u^T u = 0$, and $u^T J_b = (-i, 1) = -i u^T$. Also, for $t \in (0, \frac{1}{2})$, $R(t) = \kappa(1 - 2t)$, $z(t) = \frac{t}{1 - t}$, $p(z) = (1 - z)^2$, $\lambda_+(t) = \frac{\kappa(1 - 2t)}{t(1 - t)}$, $\lambda_-(t) = 0$, and $v_+(t) = \frac{1}{1 - z(t)} (1, i z(t))^T$ satisfies $u^T v_+(t) = 1$.

### 8.1. The central $2 \times 2$ matrix product and a bilateral Gamma sum

**Lemma 8.1 (Bilateral Gamma identity).** *For every $b > 0$ and $\delta \in i\mathbb{R}$, set $a := \frac{b + \delta}{2}$ and $a' := \frac{b - \delta}{2}$. Then*
$$
\sum_{m \in \mathbb{Z}} \frac{1}{\Gamma(a - m + 1) \Gamma(a' + m + 1)} = \frac{2^b}{\Gamma(b + 1)}, \tag{8.1}
$$
*and for any $0 < b_1 \le b_2$ there exists $C = C(b_1, b_2, \delta) > 0$ such that for all $b \in [b_1, b_2]$ and all integers $K_0 \ge 1$,*
$$
\sum_{|m| > K_0} \frac{1}{|\Gamma(a - m + 1) \Gamma(a' + m + 1)|} \le C K_0^{-b}. \tag{8.2}
$$

*Proof.* For $b > 0$ and $p \in \mathbb{C}$, define $I(p) := \frac{1}{2\pi} \int_{-\pi}^{\pi} (1 + e^{i\theta})^b e^{-i p \theta} \, d\theta$, where for $\theta \in (-\pi, \pi)$ we have $\operatorname{Re}(1 + e^{i\theta}) = 1 + \cos\theta > 0$ and $(1 + e^{i\theta})^b = (2\cos\frac{\theta}{2})^b e^{i b \theta / 2}$. Assume first that $-1 < \operatorname{Re} p < 0$. On the slit unit disc $\{ \zeta \in \mathbb{C} : |\zeta| < 1 \} \setminus (-1, 0]$, the function $\zeta^{-p - 1} (1 + \zeta)^b$ (principal branches) is holomorphic. Applying Cauchy's theorem to the domain $\{ \varepsilon < |\zeta| < 1,\ |\arg \zeta| < \pi - \varepsilon' \}$ (for $\varepsilon, \varepsilon' \in (0, \frac{1}{2})$, the integrand is holomorphic on a neighborhood of its closure) and letting $\varepsilon' \to 0^+$ then $\varepsilon \to 0^+$ (using $b > 0$ for continuity up to $\zeta = -1$ and $|\zeta^{-p-1}| \le \varepsilon^{-\operatorname{Re} p - 1} e^{\pi |\operatorname{Im} p|}$ with $\varepsilon \cdot \varepsilon^{-\operatorname{Re} p - 1} = \varepsilon^{-\operatorname{Re} p} \to 0$ at $\zeta = 0$):
- the outer circle $\zeta = e^{i\theta}$ ($\theta$ from $-\pi$ to $\pi$) contributes $i \int_{-\pi}^{\pi} (1 + e^{i\theta})^b e^{-i p \theta} \, d\theta = 2\pi i I(p)$;
- the upper lip $\zeta = t e^{i\pi}$ ($t$ from $1$ to $0$, $d\zeta = -dt$) contributes $\int_1^0 t^{-p-1} e^{-i\pi(p+1)} (1 - t)^b (-dt) = -e^{-i\pi p} \int_0^1 t^{-p-1} (1 - t)^b \, dt$;
- the lower lip $\zeta = t e^{-i\pi}$ ($t$ from $0$ to $1$, $d\zeta = -dt$) contributes $+e^{i\pi p} \int_0^1 t^{-p-1} (1 - t)^b \, dt$.

Since $\int_0^1 t^{-p-1} (1 - t)^b \, dt = \frac{\Gamma(-p)\Gamma(b + 1)}{\Gamma(b - p + 1)}$ and Euler's reflection formula gives $\Gamma(-p) \Gamma(1 + p) = -\frac{\pi}{\sin(\pi p)}$, we obtain
$$
I(p) = \frac{e^{-i\pi p} - e^{i\pi p}}{2\pi i} \frac{\Gamma(-p)\Gamma(b + 1)}{\Gamma(b - p + 1)} = -\frac{\sin(\pi p)}{\pi} \frac{\Gamma(-p)\Gamma(b + 1)}{\Gamma(b - p + 1)} = \frac{\Gamma(b + 1)}{\Gamma(p + 1) \Gamma(b - p + 1)}.
$$
Both sides are entire functions of $p \in \mathbb{C}$ (as $b > 0$ makes the integral locally uniformly convergent and $1/\Gamma$ is entire), so the identity holds for all $p \in \mathbb{C}$.

Now consider $f(\theta) := (2\cos\frac{\theta}{2})^b e^{i \delta \theta / 2}$ on $[-\pi, \pi]$. Since $b > 0$, $f(-\pi) = f(\pi) = 0$, so $f$ extends to a continuous $2\pi$-periodic function on $\mathbb{R}$. Its $m$-th Fourier coefficient is
$$
\widehat{f}(m) = \frac{1}{2\pi} \int_{-\pi}^{\pi} (1 + e^{i\theta})^b e^{-i (a' + m) \theta} \, d\theta = I(a' + m) = \frac{\Gamma(b + 1)}{\Gamma(a' + m + 1) \Gamma(a - m + 1)},
$$
since $b - (a' + m) = a - m$. To prove (8.2), let $m_1 := \lceil b_2 + |\delta| \rceil + 4$. For $m \ge m_1$, Euler's reflection formula gives $\frac{1}{\Gamma(a - m + 1)} = \frac{\sin(\pi(m - a))}{\pi} \Gamma(m - a)$, so
$$
\frac{1}{|\Gamma(a - m + 1) \Gamma(a' + m + 1)|} = \frac{|\sin(\pi a)|}{\pi} \Bigl|\frac{\Gamma(m_1 - a)}{\Gamma(m_1 + a' + 1)}\Bigr| \prod_{j = m_1}^{m - 1} \Bigl|\frac{j - a}{j + a' + 1}\Bigr|.
$$
Since $\operatorname{Re} a = \operatorname{Re} a' = b/2$ and $|\operatorname{Im} a| = |\operatorname{Im} a'| = |\delta|/2$, for $j \ge m_1$ we have
$$
\Bigl|\frac{j - a}{j + a' + 1}\Bigr| = \frac{\sqrt{(j - b/2)^2 + |\delta|^2/4}}{\sqrt{(j + b/2 + 1)^2 + |\delta|^2/4}} \le \frac{j - b/2 + |\delta|^2/(4j)}{j + b/2 + 1} \le 1 - \frac{b + 1}{j} + \frac{C_0}{j^2},
$$
with $C_0$ depending only on $b_2, \delta$. Using $1 + x \le e^x$ gives $\prod_{j = m_1}^{m - 1} |\frac{j - a}{j + a' + 1}| \le C_1 m^{-(b + 1)}$ uniformly for $b \in [b_1, b_2]$. (Note also $\operatorname{Re}(m_1 - a) \ge 4$ and $\operatorname{Re}(m_1 + a' + 1) \ge 5$, so the prefactor is uniformly bounded on $[b_1, b_2]$.) For $m \le -m_1$, replacing $m$ by $-m$ swaps $a$ and $a'$ and gives the same bound $C_2 |m|^{-(b + 1)}$. For $1 \le |m| < m_1$, $1/\Gamma$ is uniformly bounded. Summing over $|m| > K_0$ yields (8.2) (since $b \ge b_1 > 0$). In particular $\sum_{m \in \mathbb{Z}} |\widehat{f}(m)| < \infty$, so the Fourier series of $f$ converges uniformly to $f$; evaluating at $\theta = 0$ gives $\sum_{m \in \mathbb{Z}} \widehat{f}(m) = f(0) = 2^b$, which is (8.1). $\square$

For $m \in \mathbb{Z}$, $\eta \in \mathbb{R}$, and $\delta \in i\mathbb{R}$, define the $2 \times 2$ matrix
$$
B_m(\eta, \delta) := (-2m + \delta) \sigma_3 - 3\kappa \cos\eta \, I_2 + 3i\kappa \sin\eta \, \sigma_1,
$$
and for any even integer $K_0 \ge 2$, define the ordered product
$$
P_{K_0}(\eta, \delta) := B_{K_0}(\eta, \delta) B_{K_0 - 1}(\eta, \delta) \cdots B_{-K_0}(\eta, \delta).
$$
Note the algebraic identities (checked directly using $\sigma_1 \sigma_3 \sigma_1 = -\sigma_3$, $\sigma_3 \sigma_1 \sigma_3 = -\sigma_1$, and $B_m^T = B_m$):
$$
\sigma_1 B_{-m}(-\eta, -\delta)^T \sigma_1 = \sigma_3 B_m(\eta, \delta) \sigma_3,
\qquad
\sigma_1 B_m(\eta, \delta) \sigma_1 = -B_m(\eta + \pi, \delta). \tag{8.3}
$$
In particular, since $P_{K_0}$ has $2 K_0 + 1$ (odd) factors, $\sigma_1 P_{K_0}(\eta, \delta) \sigma_1 = -P_{K_0}(\eta + \pi, \delta)$, so $(P_{K_0})_{12}(\eta, \delta) = -(P_{K_0})_{21}(\eta + \pi, \delta)$.

**Lemma 8.2 (Bounds and asymptotics for $P_{K_0}$).** *Fix $\delta \in i\mathbb{R}$ and put $b(\eta) := -3\kappa \cos\eta$. There exists $C = C(\kappa, \delta) > 0$ such that for every even integer $K_0 \ge 2$:*
1. *For all $\eta \in \mathbb{R}$ and all $-K_0 \le m_1 \le m_2 \le K_0$,*
   $$
   \|B_{m_2}(\eta, \delta) \cdots B_{m_1}(\eta, \delta)\| \le C \prod_{m = m_1}^{m_2} \max(1, 2|m|) \cdot \prod_{\substack{m = m_1 \\ m \neq 0}}^{m_2} \Bigl(1 + \frac{|b(\eta)|}{2|m|}\Bigr). \tag{8.4}
   $$
   *In particular, $\|P_{K_0}(\eta, \delta)\| \le C (2^{K_0} K_0!)^2 K_0^{3\kappa |\cos\eta|}$ for all $\eta \in \mathbb{R}$.*
2. *For all $\eta \in \mathbb{R}$ with $b(\eta) \ge 2\kappa$ (in particular, $|\eta - \pi| \le \frac{1}{2}$), writing $b = b(\eta)$ and $s_0 = 3\kappa \sin\eta$,*
   $$
   \Bigl| \frac{(P_{K_0})_{21}(\eta, \delta)}{(2^{K_0} K_0!)^2 K_0^b} - \frac{i s_0 \, 2^b}{\Gamma(b + 1)} \Bigr| \le C \bigl(|s_0|^3 + K_0^{-1} + K_0^{-2\kappa}\bigr), \tag{8.5}
   $$
   *and for $(i, j) \in \{(1, 1), (1, 2), (2, 2)\}$,*
   $$
   \frac{|(P_{K_0})_{ij}(\eta, \delta)|}{(2^{K_0} K_0!)^2 K_0^b} \le C K_0^{-\min(2\kappa, 1)} \ln K_0. \tag{8.6}
   $$

*Proof.* For any $b \in [-3\kappa, 3\kappa]$ and any complex $\zeta \in \mathbb{C}$ with $|\zeta| \le 6\kappa$, write $\widetilde{B}_m(\zeta) := D_m + i \zeta \sigma_1$, where $D_m := \operatorname{diag}(b - 2m + \delta, b + 2m - \delta)$. For any $m \in \mathbb{Z}$, a direct multiplication gives
$$
\widetilde{B}_{m+1}(\zeta) \widetilde{B}_m(\zeta) = D_{m+1} D_m + i \zeta \begin{pmatrix} 0 & 2b - 2 \\ 2b + 2 & 0 \end{pmatrix} - \zeta^2 I_2. \tag{8.7}
$$
Since $\delta \in i\mathbb{R}$, for $m \neq 0$ we have $\|D_m\| = \sqrt{(2|m| + |b|)^2 + |\delta|^2} \le 2|m| \bigl(1 + \frac{|b|}{2|m|}\bigr) \bigl(1 + \frac{|\delta|^2}{8 m^2}\bigr)$, and $\|D_m\| \ge 2|m| \ge 2$. Therefore, whenever $m$ and $m + 1$ are both nonzero,
$$
\|\widetilde{B}_{m+1}(\zeta) \widetilde{B}_m(\zeta)\| \le \|D_{m+1}\| \|D_m\| + (2|b| + 2)|\zeta| + |\zeta|^2 \le \|D_{m+1}\| \|D_m\| \Bigl(1 + \frac{C_1 |\zeta|}{1 + m^2}\Bigr),
$$
with $C_1$ depending only on $\kappa$. Grouping any product $B_{m_2} \cdots B_{m_1}$ into adjacent nonzero pairs plus at most three isolated factors (at $m = 0$ and possibly the two endpoints, each satisfying $\|B_m\| \le C \|D_m\|$ for $m \neq 0$ and $\|B_0\| \le C$), and using $\prod_{m \neq 0} (1 + \frac{|\delta|^2}{8 m^2}) < \infty$ and $\prod_{m \in \mathbb{Z}} (1 + \frac{6\kappa C_1}{1 + m^2}) < \infty$, yields (8.4). Since $\sum_{m=1}^{K_0} \frac{1}{m} \le 1 + \ln K_0$, we have $\prod_{m=1}^{K_0} (1 + \frac{|b|}{2m}) \le e^{|b|/2} K_0^{|b|/2}$, giving the second assertion of (1).

For (2), fix $b \in [2\kappa, 3\kappa]$ and put $L := K_0 / 2 \ge 1$. Group $\widetilde{P}(\zeta) := \widetilde{B}_{K_0}(\zeta) \cdots \widetilde{B}_{-K_0}(\zeta) = \mathcal{Q}_L(\zeta) \cdots \mathcal{Q}_{-L}(\zeta)$, where $\mathcal{Q}_0(\zeta) := \widetilde{B}_0(\zeta)$, $\mathcal{Q}_\ell(\zeta) := \widetilde{B}_{2\ell}(\zeta) \widetilde{B}_{2\ell - 1}(\zeta)$ for $\ell \ge 1$, and $\mathcal{Q}_{-\ell}(\zeta) := \widetilde{B}_{-2\ell + 1}(\zeta) \widetilde{B}_{-2\ell}(\zeta)$ for $\ell \ge 1$. Set $\beta_0 := \max(1, \|D_0\|)$, $\beta_\ell := \|D_{2\ell}\| \|D_{2\ell - 1}\|$, and $\beta_{-\ell} := \|D_{-2\ell + 1}\| \|D_{-2\ell}\|$. Since $b > 0$ and $\delta \in i\mathbb{R}$, we have $\|D_m\| = |b + 2m - \delta|$ for $m \ge 1$ and $\|D_m\| = |b - 2m + \delta|$ for $m \le -1$. Setting $\widehat{\mathcal{Q}}_k(\zeta) := \beta_k^{-1} \mathcal{Q}_k(\zeta) = \widehat{D}_k + \widehat{R}_k(\zeta)$, we have $\|\widehat{D}_k\| \le 1$ and $\|\widehat{R}_k(\zeta)\| \le \frac{C_2 |\zeta|}{1 + k^2}$ for all $|\zeta| \le 6\kappa$ and all $k \in \{-L, \dots, L\}$. Thus $\widehat{P}(\zeta) := \widehat{\mathcal{Q}}_L(\zeta) \cdots \widehat{\mathcal{Q}}_{-L}(\zeta)$ satisfies $\|\widehat{P}(\zeta)\| \le C_3$ for all $|\zeta| \le 6\kappa$, and $\prod_{k = -L}^L \beta_k \le C_4 (2^{K_0} K_0!)^2 K_0^b$.

Since $\sigma_3 \widetilde{B}_m(\zeta) \sigma_3 = \widetilde{B}_m(-\zeta)$, we have $\sigma_3 \widehat{P}(\zeta) \sigma_3 = \widehat{P}(-\zeta)$, so $\zeta \mapsto \widehat{P}_{21}(\zeta)$ is an odd polynomial in $\zeta$. Hence $\widehat{P}_{21}(0) = \widehat{P}_{21}''(0) = 0$, and $h(\zeta) := \zeta^{-3} (\widehat{P}_{21}(\zeta) - \zeta \widehat{P}_{21}'(0))$ is entire. By Cauchy's estimate on $|\zeta| = 6\kappa$, $|\widehat{P}_{21}'(0)| \le C_3 / (6\kappa)$, so $|h(\zeta)| \le 2 C_3 / (6\kappa)^3$ on $|\zeta| = 6\kappa$, and by the maximum modulus principle $|\widehat{P}_{21}(s_0) - s_0 \widehat{P}_{21}'(0)| \le C_5 |s_0|^3$ for all $|s_0| \le 3\kappa$.

Next we compute $\widetilde{P}_{21}'(0)$. Differentiating $\widetilde{B}_{K_0}(\zeta) \cdots \widetilde{B}_{-K_0}(\zeta)$ at $\zeta = 0$ and setting $a := \frac{b + \delta}{2}$, $a' := \frac{b - \delta}{2}$ (note $a + a' = b$):
$$
\widetilde{P}_{21}'(0) = i \sum_{m_0 = -K_0}^{K_0} \Bigl(\prod_{m = m_0 + 1}^{K_0} 2(a' + m)\Bigr) \Bigl(\prod_{m = -K_0}^{m_0 - 1} 2(a - m)\Bigr)
= i \, 2^{2 K_0} \Gamma(K_0 + a + 1) \Gamma(K_0 + a' + 1) \sum_{m_0 = -K_0}^{K_0} \frac{1}{\Gamma(a - m_0 + 1) \Gamma(a' + m_0 + 1)}.
$$
(For $\delta \neq 0$, none of the Gamma arguments is a nonpositive integer; for $\delta = 0$ the identity $\prod_{j=1}^n (w + j) = \Gamma(w + n + 1) / \Gamma(w + 1)$ holds by continuity whenever $w + n + 1 > 0$, since $1/\Gamma$ vanishes at nonpositive integers.) For any $w \in \mathbb{C}$ with $\operatorname{Re} w \in [\kappa, \frac{3}{2}\kappa]$ and $|\operatorname{Im} w| = |\delta|/2$, we have $\frac{\Gamma(K_0 + w + 1)}{K_0! \, K_0^w} = 1 + O(K_0^{-1})$ uniformly in $b \in [2\kappa, 3\kappa]$ (by Stirling's formula, or directly from $\Gamma(w + 1) = \lim_{n \to \infty} \frac{n! n^w}{(w+1)\cdots(w+n)}$: the ratio at $n$ to $n - 1$ is $(1 + \frac{w}{n})^{-1} (1 - \frac{1}{n})^{-w} = 1 + O(n^{-2})$ for $n \ge 2(|w| + 2)$, whose tail product from $K_0 + 1$ to $\infty$ is $1 + O(K_0^{-1})$ for $K_0 \ge 2(|w| + 2)$, while for $2 \le K_0 < 2(|w| + 2)$ the ratio is uniformly bounded since $\operatorname{Re} w \ge \kappa > 0$). Since $a + a' = b$, this gives $\frac{\Gamma(K_0 + a + 1)\Gamma(K_0 + a' + 1)}{(K_0!)^2 K_0^b} = 1 + O(K_0^{-1})$. Combining with Lemma 8.1 and the bound on $|\widehat{P}_{21}(s_0) - s_0 \widehat{P}_{21}'(0)|$ yields (8.5).

For (8.6), set $Y_k := \widehat{\mathcal{Q}}_k(s_0) \cdots \widehat{\mathcal{Q}}_{-L}(s_0)$, so $\|Y_k\| \le C_3$ for all $k$. For $\ell \ge 1$, the $(1, 1)$ entry of $\widehat{D}_\ell$ is $d_\ell := \frac{(b - 4\ell + \delta)(b - 4\ell + 2 + \delta)}{|b + 4\ell - \delta| |b + 4\ell - 2 - \delta|}$. For $\ell \ge \ell_0 := \lceil 3\kappa + |\delta| \rceil + 2$, $|d_\ell| \le (1 - \frac{b}{2\ell} + \frac{C_6}{\ell^2})^2 \le 1 - \frac{b}{\ell} + \frac{C_6'}{\ell^2}$, while $|d_\ell| \le 1$ for all $\ell \ge 1$; hence $\prod_{j = \ell + 1}^L |d_j| \le C_7 \bigl(\frac{\ell + 1}{L}\bigr)^b$ for all $0 \le \ell \le L$. Writing $r_k := \max(|(Y_k)_{11}|, |(Y_k)_{12}|)$, we have $r_\ell \le |d_\ell| r_{\ell - 1} + \frac{C_8}{1 + \ell^2}$, so unrolling from $\ell = 0$ to $L$ gives
$$
r_L \le C_7 C_3 L^{-b} + \sum_{\ell = 1}^{L} C_7 C_8 \Bigl(\frac{\ell + 1}{L}\Bigr)^b \frac{1}{1 + \ell^2} \le C_9 K_0^{-\min(2\kappa, 1)} \ln K_0
$$
(using $b \ge 2\kappa$: if $b \ge 1$, $\sum_{\ell=1}^L (\ell+1)^{b-2} L^{-b} \le C L^{-1} (1 + \ln L)$; if $2\kappa \le b < 1$, $\sum_{\ell=1}^L (\ell+1)^{b-2} L^{-b} \le L^{-b} \sum_{\ell=1}^L \ell^{-1} \le C L^{-2\kappa} (1 + \ln L)$). This proves (8.6) for $(1, 1)$ and $(1, 2)$. The exact same recursion applied to the second column of $Z_k := \widehat{\mathcal{Q}}_L(s_0) \cdots \widehat{\mathcal{Q}}_{-k}(s_0)$ (using $|(\widehat{D}_{-\ell})_{22}| = |d_\ell|$) gives (8.6) for $(2, 2)$. $\square$

### 8.2. Lower bound for $\mu = \kappa$

**Proposition 8.3 (Lower bound for $\mu = \kappa$).** *If $\mu = \kappa$, then for $q_0 = 2$ there exist a constant $C > 0$ and a sequence of even integers $M_n = 2 N_n \to \infty$ such that*
$$
|\mathcal{W}_{N_n}(2 N_n, 2)| \ge \exp(-M_n \ln M_n - C M_n).
$$

*Proof.* Fix $q_0 := 2$, so $\delta = -2i\sqrt{3}$. Since $\Phi_0 \not\equiv 0$, choose $\theta_\ast \in \mathbb{R}$ such that $\Phi_0(\pi + \theta_\ast) \neq 0$. By Lemma 6.2 (with $c_0 = 1$, $p = 0$), choose even integers $M_n = 2 N_n \to \infty$ such that $\theta_{M_n} := \sqrt{3}\ln M_n$ satisfies $\theta_{M_n} - 2\pi k_n \to \theta_\ast$ for some integers $k_n$.

*Step 1: Behavior of $g_1(z, \eta)$ as $z \to 1^-$.* For $\mu = \kappa$, $\frac{\kappa w + 2\kappa}{w^2 - 1} = \frac{3\kappa/2}{w - 1} - \frac{\kappa/2}{w + 1}$. Substituting into (6.1) for $z \in [0, 1)$ gives $g_1(z, \eta) = \frac{3\kappa}{2} \cos\eta \ln(1 - z) + \tilde{g}(z, \eta)$, where
$$
\tilde{g}(z, \eta) := \frac{\kappa}{\sqrt{3}} \sin\bigl(\eta + \tfrac{\pi}{3}\bigr) + \frac{3\kappa}{2} \int_0^1 \frac{z \bigl(\cos(\eta - \sqrt{3}\ln u) - \cos\eta\bigr)}{u z - 1} \, du - \frac{\kappa}{2} \int_0^1 \frac{z \cos(\eta - \sqrt{3}\ln u)}{u z + 1} \, du.
$$
Define $g_3^{\mathrm{reg}}(\eta) := \tilde{g}(1, \eta)$ (well-defined and real-valued, since $|\cos(\eta - \sqrt{3}\ln u) - \cos\eta| \le \sqrt{3}|\ln u|$ and $|\ln u|/(1 - u) \in L^1(0, 1)$). Using $\frac{1}{1 - u} - \frac{z}{1 - u z} = \frac{1 - z}{(1 - u)(1 - u z)}$ and $\frac{|\ln u|}{1 - u} \le 2$ on $[\frac{1}{2}, 1]$, we obtain for all $z \in [\frac{1}{4}, 1)$ and $\eta \in \mathbb{R}$:
$$
|\tilde{g}(z, \eta) - g_3^{\mathrm{reg}}(\eta)| \le C (1 - z) \bigl(1 + |\ln(1 - z)|\bigr), \tag{8.8}
$$
and the same bound holds for all $\eta$-derivatives because $\tilde{g}(z, \eta)$ is a pure first harmonic in $\eta$.

*Step 2: Rank-one reduction and $L^2$ propagator bound on $[s_1, N]$.* Let $q \in \{2, -2\}$ (with $\delta_q := -i\sqrt{3} q$), $M = 2N$ large, $s_1 := \lfloor N/2 \rfloor = \lfloor M/4 \rfloor$, and $K_0 := 2 \lfloor N^{1/2} / 2 \rfloor$ (even, so $K_0 \asymp N^{1/2}$). For $F := F^{\mathrm{hom}}[2N, q]$, set $\chi_s := (u^T \otimes I_2) F_s \in \mathcal{Y} \otimes \mathbb{C}^2$. Since $-M_+ = \kappa (u u^T) \otimes \sigma_3$, (4.8) gives $F_s = \kappa \widetilde{M}_0(s)^{-1} (u \otimes \sigma_3 \chi_{s-1})$ and hence
$$
\chi_s = \mathcal{S}_s \chi_{s-1}, \qquad \mathcal{S}_s := \kappa (u^T \otimes I_2) \widetilde{M}_0(s)^{-1} (u \otimes I_2) \sigma_3 \qquad (S_0 < s \le N + 1).
$$
Let $s \in \{s_1 + 1, \dots, N\}$ and put $j := N - s \in \{0, \dots, N - s_1 - 1\}$. Note $s \ge N/2$ and $2N - s \ge N$. Write $D_0(s) = \operatorname{diag}(s + D_\eta, 2N - s + D_\eta + \delta_q) \otimes I_2$, $K_{1, s} := s(s + D_\eta)^{-1}$, and $K_{2, s} := (2N - s)(2N - s + D_\eta + \delta_q)^{-1}$ (both of modulus at most $1$). Expanding $\widetilde{M}_0(s)^{-1} = D_0(s)^{-1} - D_0(s)^{-1} V_{\mathrm{tot}} D_0(s)^{-1} + R_s$ with $\|R_s\|_{\mathcal{Y}} \le C N^{-3}$ (by (4.7) with $w \equiv 1$):
- $(u^T \otimes I_2) D_0(s)^{-1} (u \otimes I_2) = (s + D_\eta)^{-1} - (2N - s + D_\eta + \delta_q)^{-1} = \frac{2j + \delta_q}{s(2N - s)} K_{1, s} K_{2, s} I_2$.
- For all $\xi \in \mathbb{R}$, $|K_{2, s}(\xi) - K_{1, s}(\xi)| = \frac{|2j \sqrt{3}\xi - s \sqrt{3} q|}{|s - i\sqrt{3}\xi| |2N - s - i\sqrt{3}(\xi + q)|} \le \frac{2j + 2\sqrt{3}}{N}$ (since $\sqrt{3}|\xi| \le |s - i\sqrt{3}\xi|$ and $s \le N \le 2N - s$), and $\bigl|\frac{1}{s} - \frac{1}{\sqrt{s(2N-s)}}\bigr|, \bigl|\frac{1}{2N-s} - \frac{1}{\sqrt{s(2N-s)}}\bigr| \le \frac{C j}{N^2}$. Hence replacing $D_0(s)^{-1}$ by $\frac{1}{\sqrt{s(2N - s)}} K_{1, s} I_4$ in $-D_0(s)^{-1} V_{\mathrm{tot}} D_0(s)^{-1}$ makes an error of $\mathcal{Y}$-norm at most $C \frac{j + 1}{N^3}$.
- Since $u^T I_2 u = 0$, $u^T \begin{pmatrix} a & b \\ b & d \end{pmatrix} u = a + 2i b - d$, $\cos(\eta + \frac{\pi}{3}) + \cos(\eta - \frac{\pi}{3}) = \cos\eta$, and $\sin(\eta + \frac{\pi}{3}) + \sin(\eta - \frac{\pi}{3}) = \sin\eta$, we compute (with $\mu = \kappa$)
  $$
  (u^T \otimes I_2) V_{\mathrm{tot}}(\eta) (u \otimes I_2) = 3\kappa \cos\eta \, \sigma_3 - 3\kappa \sin\eta \, \sigma_2.
  $$
  Since $\sigma_2 \sigma_3 = i \sigma_1$, we get $-(u^T \otimes I_2) V_{\mathrm{tot}}(\eta) (u \otimes I_2) \sigma_3 = -3\kappa \cos\eta \, I_2 + 3i\kappa \sin\eta \, \sigma_1$.

Therefore $\mathcal{S}_s = \frac{\kappa}{s(2N - s)} \mathcal{B}_s$, where
$$
\mathcal{B}_s = (2j + \delta_q) K_{1, s} K_{2, s} \sigma_3 + K_{1, s} \bigl(-3\kappa \cos\eta \, I_2 + 3i\kappa \sin\eta \, \sigma_1\bigr) K_{1, s} + \Delta_s,
\qquad
\|\Delta_s\|_{\mathcal{Y}} \le C \frac{j + 1}{N}. \tag{8.9}
$$
For $j \ge 1$ (so $s \le N - 1$ and $N - (s - 1) = j + 1$), compute $\mathcal{B}_s \mathcal{B}_{s-1}$. Using $\|K_{1, s} - K_{1, s-1}\|_{\mathcal{Y}} \le C/N$, $\|K_{2, s} - K_{1, s}\|_{\mathcal{Y}} \le C(j+1)/N$, $\|[K_{1, s}, \sin\eta]\|_{\mathcal{Y}} \le C/N$ (by (5.1)--(5.2)), and $\sigma_3 \sigma_1 + \sigma_1 \sigma_3 = 0$, the two cross-terms between $(2j + \delta_q) K_{1, s} K_{2, s} \sigma_3$ and $3i\kappa K_{1, s} \sin\eta K_{1, s} \sigma_1$ cancel up to $\mathcal{Y}$-norm $C(1 + \frac{j^2}{N})$. Since $|2j + \delta_q| = \sqrt{4j^2 + 12} \le 2j + \frac{3}{j}$ and $\|K_{1, s}\|_{\mathcal{Y}}, \|K_{2, s}\|_{\mathcal{Y}} \le 1$, the triangle inequality yields
$$
\|\mathcal{B}_s \mathcal{B}_{s-1}\|_{\mathcal{Y}} \le |2j + \delta_q| |2j + 2 + \delta_q| + 3\kappa \bigl(|2j + \delta_q| + |2j + 2 + \delta_q|\bigr) + C \Bigl(1 + \frac{j^2}{N}\Bigr)
$$
$$
\le 4 j (j + 1) \Bigl(1 + \frac{3\kappa}{2j} + \frac{3\kappa}{2(j + 1)} + \frac{C'}{j^2} + \frac{C'}{N}\Bigr).
$$
Also $\|\mathcal{B}_s\|_{\mathcal{Y}} \le C \max(1, 2j)$ for all $0 \le j \le N/2$. Define for $s \in \{s_1, \dots, N\}$ the scalar weight
$$
\Lambda_s := \Lambda_{s_1} \prod_{\ell = s_1 + 1}^{s} \frac{\kappa \max(1, 2(N - \ell))}{\ell (2N - \ell)},
\qquad
w_s := \Lambda_s \Bigl(\frac{N}{1 + N - s}\Bigr)^{3\kappa / 2}.
$$
(For $s \le N - 1$, this agrees with $\Lambda_s = \prod_{\ell=1}^s \frac{\lambda_+(t_\ell)}{M}$ from Section 6.) Multiplying the two-step bound over pairs (plus at most two single steps) and using, with $j_a := N - s_a$ and $j_b := N - s_b$, $\sum_{\ell = \max(1, j_b)}^{j_a - 1} \frac{1}{\ell} \le \ln\frac{1 + j_a}{1 + j_b} + C$, we obtain for all $s_1 \le s_a \le s_b \le N$:
$$
\|\mathcal{S}_{s_b} \mathcal{S}_{s_b - 1} \cdots \mathcal{S}_{s_a + 1}\|_{\mathcal{Y}} \le C \frac{w_{s_b}}{w_{s_a}}. \tag{8.10}
$$

*Step 3: Ansatz and Duhamel on $[s_1, N]$.* Apply Proposition 6.5 with $A_0 = 4$ (so $\mathcal{Y}_4 \hookrightarrow H^3$). Since $u^T v_+(t_{s_1}) = 1$, writing $\chi_{s_1} = \Lambda_{s_1} (\phi_+, (-1)^{s_1} \phi_-)^T$, we have $\phi_-(\eta) = -i \phi_+(\eta + \pi)$, $\|\phi_+ - f_+^{\mathrm{lead}}(t_{s_1})\|_{H^3} \le C S_0^{-1}$, and $\|\phi_+\|_{H^3} \le C$. As in Section 7, define $f_+(t, \eta)$ on $[t_{s_1}, \frac{1}{2})$ by (6.6) (with $\tau = +$, $\delta = \delta_q$, $c_0 = M$, and $\Psi = \widetilde{\Phi} \in \mathcal{Y}_4$ chosen so that $f_+(t_{s_1}) = \phi_+$, hence holomorphic on $|\operatorname{Im} \eta| < 4$), and $f_-(t, \eta) := -i f_+(t, \eta + \pi)$. Note that $\|\widetilde{\Phi} - \Phi_0\|_{H^3} \le C S_0^{-1}$ (in particular $\|\widetilde{\Phi} - \Phi_0\|_{C^2} \le C S_0^{-1}$ by Sobolev embedding, as $\sum_\xi (1 + |\xi|)^{-2} < \infty$).

Put $s_K := N - K_0 - 1$. On $[t_{s_1}, t_{s_K}]$, we have $1 - z(t) = \frac{1 - 2t}{1 - t} \asymp 1 - 2t$, $z'(t)/z(t) = \frac{1}{t(1-t)} = O(1)$, and by (8.8), $|g_1(z(t), \eta)| \le \frac{3\kappa}{2} \ln\frac{1}{1 - 2t} + C$ and $|\partial_\eta^r g_1(z(t), \eta)| \le C_r (1 + \ln N)$ for $r \ge 1$. Since $\delta_q$ is purely imaginary, $|e^{-\frac{\delta_q}{2}\ln(1 - z^2)}| = 1$. Thus for $t \in [t_{s_1}, t_{s_K}]$:
$$
\|f_\tau(t)\|_{H^r} \le C (\ln N)^r (1 - 2t)^{-3\kappa/2} \quad (0 \le r \le 2),
\qquad
\|\partial_t f_\tau(t)\|_{H^r} \le \frac{C (\ln N)^{r+1}}{1 - 2t} (1 - 2t)^{-3\kappa/2} \quad (r \in \{0, 1\}),
\qquad
\|\partial_t^2 f_\tau(t)\|_{\mathcal{Y}} \le \frac{C (\ln N)^2}{(1 - 2t)^2} (1 - 2t)^{-3\kappa/2}.
$$
(Indeed, $\partial_t f_\tau = \mathcal{L}_\tau f_\tau$, where the zeroth-order coefficient of $\mathcal{L}_\tau$ and its $\eta$-derivative are $O((1 - 2t)^{-1})$ and its $t$-derivative is $O((1 - 2t)^{-2})$, while $z'/z$ and $(z'/z)'$ are $O(1)$.) For $s \in \{s_1 + 1, \dots, s_K\}$ ($j = N - s \ge K_0 + 1$), apply the resolvent identity of Lemma 6.4 with $X = D_s \otimes I_2$, $D_s := \operatorname{diag}(s, 2N - s) = M D(t_s)$: since $D_s^{-1} u = \frac{1}{s} w(z(t_s)) = \frac{1 - z(t_s)}{s} v_+(t_s)$, $u^T D_s^{-1} u = (D_s^{-1} u)^T D_s (D_s^{-1} u)$, and $\kappa u^T D_s^{-1} u = \frac{\lambda_+(t_s)}{M} = \frac{\Lambda_s}{\Lambda_{s-1}} = \frac{2\kappa j}{s(2N - s)}$, we have
$$
\mathcal{S}_s = \frac{\Lambda_s}{\Lambda_{s-1}} \Bigl( I_2 + \frac{1}{M} \operatorname{diag}\bigl(\mathcal{L}_+(t_s), \mathcal{L}_-(t_s)\bigr) + \frac{1}{M} \mathcal{C}(t_s, \eta) \Bigr) \sigma_3 + \mathcal{R}_s,
$$
where $\|\mathcal{R}_s\|_{H^2 \to \mathcal{Y}} \le C N^{-3} \le \frac{C}{N j} \frac{\Lambda_s}{\Lambda_{s-1}}$, and $\mathcal{C}(t, \eta)$ is strictly off-diagonal in $\tau$ with entries $\mathcal{C}_{-\tau, \tau}(t, \eta) := -\frac{w(z(t))^T (V_{\mathrm{tot}})_{-\tau, \tau}(\eta) w(z(t))}{w(z(t))^T D(t) w(z(t))}$. Since $w(z(t)) = (1, \frac{i t}{1 - t})^T$ is smooth on $[t_{s_1}, \frac{1}{2}]$ and $w(z(t))^T D(t) w(z(t)) = \frac{t(1 - 2t)}{1 - t}$, we have $\|\mathcal{C}(t, \cdot)\|_{C^2} \le \frac{C}{1 - 2t}$ and $\|\partial_t \mathcal{C}(t, \cdot)\|_{C^0} \le \frac{C}{(1 - 2t)^2}$.

Define $\chi^{(0)}_s := \Lambda_s (f_+(t_s), (-1)^s f_-(t_s))^T$ and $\chi^{\mathrm{ans}}_s := \chi^{(0)}_s + \frac{1}{2M} \mathcal{C}(t_s, \cdot) \chi^{(0)}_s$ for $s_1 \le s \le s_K$. Since $\sigma_3 \mathcal{C} \sigma_3 = -\mathcal{C}$, we have $\frac{1}{2M} \mathcal{C}(t_s) - \frac{1}{2M} \sigma_3 \mathcal{C}(t_s) \sigma_3 = \frac{1}{M} \mathcal{C}(t_s)$, so just as in Proposition 6.5 (noting $M(1 - 2 t_s) = 2j$ and $\Lambda_s (1 - 2 t_s)^{-3\kappa/2} \le C w_s$),
$$
\|\chi^{\mathrm{ans}}_s - \mathcal{S}_s \chi^{\mathrm{ans}}_{s-1}\|_{\mathcal{Y}} \le C \Bigl(\frac{(\ln N)^2}{j^2} + \frac{(\ln N)^2}{N j}\Bigr) w_s \qquad (s_1 < s \le s_K).
$$
(Here we also used $\frac{\Lambda_s}{\Lambda_{s-1}} w_{s-1} \le w_s$, $\|\frac{1}{2M} \mathcal{C}(t_{s-1}) \chi^{(0)}_{s-1}\|_{H^2} \le \frac{C (\ln N)^2}{j} w_{s-1}$, and $\|\frac{1}{M} \operatorname{diag}(\mathcal{L}_+(t_s), \mathcal{L}_-(t_s)) \sigma_3 \cdot \frac{1}{2M} \mathcal{C}(t_{s-1}) \chi^{(0)}_{s-1}\|_{\mathcal{Y}} \le \frac{C \ln N}{j^2} w_{s-1}$.) By Duhamel and (8.10), summing over $j = K_0 + 1, \dots, N - s_1$ and dropping the $O(K_0^{-1} w_{s_K})$ corrector at $s_K$ (and $O(N^{-1} w_{s_1})$ at $s_1$), we get
$$
\|\chi_{s_K} - \chi^{(0)}_{s_K}\|_{\mathcal{Y}} \le C N^{-1/2} (\ln N)^2 w_{s_K}.
$$

Now, for $m \in \{-K_0, \dots, 0\}$, define $\tilde{\chi}_{N + m} \in H^1 \otimes \mathbb{C}^2$ by $\tilde{\chi}_{s_K} := \chi^{(0)}_{s_K}$ and $\tilde{\chi}_{N + m}(\eta) := \frac{\kappa}{N^2} B_m(\eta, \delta_q) \tilde{\chi}_{N + m - 1}(\eta)$. Note that for $m \in \{-K_0, \dots, 0\}$, $\prod_{\ell = -K_0}^m \frac{N^2 - \ell^2}{N^2} = 1 + O(K_0^3 / N^2) = 1 + O(N^{-1/2})$. By Lemma 8.2(1) (with $|b(\eta)| \le 3\kappa$), $\|\tilde{\chi}_{N + m}\|_{\mathcal{Y}} \le C w_{N + m}$, and differentiating $B_m \cdots B_{-K_0} \chi^{(0)}_{s_K}$ by the product rule (using $\|\partial_\eta B_\ell\| \le 3\kappa$ and (8.4) on both subproducts, plus $\|\chi^{(0)}_{s_K}\|_{H^1} \le C (\ln N) w_{s_K}$) gives
$$
\|\tilde{\chi}_{N + m}\|_{H^1} \le C \Bigl(\ln N + \sum_{\ell = -K_0}^{m} \frac{1}{1 + |\ell|}\Bigr) w_{N + m} \le C' (\ln N) w_{N + m}.
$$
Compare $\mathcal{S}_{N + m}$ with $\frac{\kappa}{N^2} B_m(\eta, \delta_q)$ using (8.9): for $j = -m \in \{0, \dots, K_0\}$, we have $\bigl|\frac{1}{N^2 - j^2} - \frac{1}{N^2}\bigr| \le \frac{2 j^2}{N^4} \le \frac{2}{N^3}$, $\|K_{1, s} - I\|_{H^1 \to \mathcal{Y}} \le \frac{C}{N}$, and $\|K_{2, s} - I\|_{H^1 \to \mathcal{Y}} \le \frac{C}{N}$ (since $|\frac{s}{s - i\sqrt{3}\xi} - 1| \le \frac{\sqrt{3}|\xi|}{s}$). Hence
$$
\Bigl\| \Bigl(\mathcal{S}_{N + m} - \frac{\kappa}{N^2} B_m(\cdot, \delta_q)\Bigr) \tilde{\chi}_{N + m - 1} \Bigr\|_{\mathcal{Y}} \le C \frac{\max(1, 2j)}{N^2} \cdot \frac{\ln N}{N} w_{N + m - 1} \le C' \frac{\ln N}{N} w_{N + m}.
$$
Summing over $m = -K_0, \dots, 0$ ($K_0 + 1 \le 2 N^{1/2}$ terms) and applying Duhamel and (8.10) gives, for $s \in \{N - 1, N\}$,
$$
\|\chi_s - \tilde{\chi}_s\|_{\mathcal{Y}} \le C N^{-1/2} (\ln N)^2 w_s. \tag{8.11}
$$

*Step 4: Midpoint Wronskian and Laplace evaluation near $\eta = \pi$.* Write $F := F^{\mathrm{hom}}[2N, 2]$, $F' := F^{\mathrm{hom}}[2N, -2]$, $\chi, \tilde{\chi}$ for $q = 2$ (with $\widetilde{\Phi}$, $f_\pm$), and $\chi', \tilde{\chi}'$ for $q = -2$ (with $\widetilde{\Phi}'$, $f'_\pm$). Note that
$$
\Lambda_{N - 1} = \prod_{\ell = 1}^{N - 1} \frac{2\kappa (N - \ell)}{\ell (2N - \ell)} = \frac{(2\kappa)^{N - 1} N!}{(2N - 1)!} \ge \exp(-N \ln N - C N),
$$
and $\Lambda_N = \frac{\kappa}{N^2} \Lambda_{N - 1}$, so $w_{N - 1}, w_N \ge \exp(-\frac{1}{2} M \ln M - C M)$ (since $M = 2N$). Also $\|F_{N + 1}\|_{\mathcal{Y}} \le \frac{C}{N} \|\chi_N\|_{\mathcal{Y}} \le \frac{C}{N} w_N$ and $\|F'_N\|_{\mathcal{Y}} \le \frac{C}{N} \|\chi'_{N - 1}\|_{\mathcal{Y}} \le \frac{C}{N} w_{N - 1}$, and $\|F_N\|_{\mathcal{Y}} \le \frac{C}{N} w_{N - 1} \le C N w_N$, $\|F'_{N - 1}\|_{\mathcal{Y}} \le \frac{C}{N} \|\chi'_{N - 2}\|_{\mathcal{Y}} \le \frac{C'}{N} w_{N - 2} \le C'' N w_{N - 1}$ (using (8.10) for $\chi'_{N - 2}$). Thus by (4.10) (since $e^{-1.05 M \ln M} \ll N^{-4} w_N$) and (4.4),
$$
\mathcal{W}_N(2N, 2) = \int_0^{2\pi} \bigl(-c_2 \omega_0 e^{2i\eta} (J_b \otimes \sigma_1) F'_{N - 1}(-\eta)\bigr)^T \bigl(-\kappa (u u^T) \otimes \sigma_3\bigr) F_N(\eta) \, \frac{d\eta}{2\pi} + O(N^{-2} w_N w_{N - 1}).
$$
Using $u^T J_b = -i u^T$, the integrand simplifies to $-i \kappa c_2 \omega_0 e^{2i\eta} \chi'_{N - 1}(-\eta)^T \sigma_1 \sigma_3 \chi_N(\eta)$. By (8.11), replacing $\chi_N, \chi'_{N - 1}$ by $\tilde{\chi}_N, \tilde{\chi}'_{N - 1}$ incurs an error $O(N^{-1/2} (\ln N)^2 w_N w_{N - 1})$. Using (8.3) repeatedly,
$$
\bigl(B_{-1}(-\eta, -\delta) \cdots B_{-K_0}(-\eta, -\delta)\bigr)^T \sigma_1 \sigma_3 \bigl(B_0(\eta, \delta) \cdots B_{-K_0}(\eta, \delta)\bigr)
= \sigma_1 \sigma_3 B_{K_0}(\eta, \delta) \cdots B_1(\eta, \delta) B_0(\eta, \delta) \cdots B_{-K_0}(\eta, \delta) = \sigma_1 \sigma_3 P_{K_0}(\eta, \delta).
$$
Set $\mathcal{N}_N := \Lambda_{s_K}^2 \bigl(\frac{\kappa}{N^2}\bigr)^{2 K_0 + 1} (2^{K_0} K_0!)^2 \bigl(\frac{N}{2}\bigr)^{3\kappa}$. Since $\prod_{\ell = 1}^{K_0} \frac{N^2}{N^2 - \ell^2} = 1 + O(N^{-1/2})$, we have $w_N w_{N - 1} = 2^{3\kappa/2} \mathcal{N}_N (1 + O(N^{-1/2})) \asymp \mathcal{N}_N$ (up to constants depending only on $\kappa$). Also $\sigma_1 \sigma_3 = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$. Writing $\tilde{f}_\pm(\eta) := f_\pm(t_{s_K}, \eta)$ and $\tilde{f}'_\pm(\eta) := f'_\pm(t_{s_K}, \eta)$, we have
$$
\mathcal{W}_N(2N, 2) = -i \kappa c_2 \omega_0 \Lambda_{s_K}^2 \Bigl(\frac{\kappa}{N^2}\Bigr)^{2 K_0 + 1} \int_0^{2\pi} e^{2i\eta} \begin{pmatrix} \tilde{f}'_+(-\eta) \\ (-1)^{s_K} \tilde{f}'_-(-\eta) \end{pmatrix}^T \sigma_1 \sigma_3 P_{K_0}(\eta, \delta) \begin{pmatrix} \tilde{f}_+(\eta) \\ (-1)^{s_K} \tilde{f}_-(\eta) \end{pmatrix} \frac{d\eta}{2\pi} + O\bigl(N^{-1/2} (\ln N)^2 \mathcal{N}_N\bigr).
$$
Notice that the integrand is $\pi$-periodic in $\eta$: using $\tilde{f}_-(\eta) = -i \tilde{f}_+(\eta + \pi)$ and $\tilde{f}'_-(-\eta) = +i \tilde{f}'_+(-(\eta + \pi))$ (so the right vector at $\eta$ is $-i (-1)^{s_K} \sigma_1$ times its value at $\eta + \pi$, and the left vector at $\eta$ is $+i (-1)^{s_K} \sigma_1$ times its value at $\eta + \pi$), together with $\sigma_1 (\sigma_1 \sigma_3) P_{K_0}(\eta) \sigma_1 = -\sigma_1 \sigma_3 (\sigma_1 P_{K_0}(\eta) \sigma_1) = +\sigma_1 \sigma_3 P_{K_0}(\eta + \pi)$ and $e^{2i(\eta + \pi)} = e^{2i\eta}$, the integral over $[0, 2\pi]$ equals twice the integral over $[\frac{\pi}{2}, \frac{3\pi}{2}]$.

At $t_{s_K}$, $z_K := z(t_{s_K}) = \frac{N - K_0 - 1}{N + K_0 + 1}$, so $1 - z_K = \frac{2(K_0 + 1)}{N + K_0 + 1} = \frac{2 K_0}{N}(1 + O(N^{-1/2}))$ and $\ln z_K = O(N^{-1/2})$. By (8.8), for all $\eta \in \mathbb{R}$,
$$
g_1(z_K, \eta) = -\frac{3\kappa}{2} \cos\eta \ln\frac{N}{2 K_0} + g_3^{\mathrm{reg}}(\eta) + O(N^{-1/2} \ln N).
$$
In particular, $|\tilde{f}_\pm(\eta)|, |\tilde{f}'_\pm(-\eta)| \le C (N / (2 K_0))^{\frac{3\kappa}{2} |\cos\eta|}$. Set $\varepsilon_0 := (\ln N)^{-1/4}$ (so $\varepsilon_0 \le \frac{1}{2}$ for large $N$).
- On $[\frac{\pi}{2}, \frac{3\pi}{2}] \setminus [\pi - \varepsilon_0, \pi + \varepsilon_0]$, we have $|\cos\eta| \le \cos\varepsilon_0 \le 1 - \frac{1}{4}\varepsilon_0^2$. By Lemma 8.2(1), the integrand divided by $(2^{K_0} K_0!)^2 (N/2)^{3\kappa}$ is bounded by $C (N/2)^{-\frac{3\kappa}{4} \varepsilon_0^2} \le C \exp(-\frac{\kappa}{2} (\ln N)^{1/2}) = o((\ln N)^{-2})$.
- On $[\pi - \varepsilon_0, \pi + \varepsilon_0]$, we have $b(\eta) = -3\kappa \cos\eta \ge 2\kappa$. Since $\sigma_1 \sigma_3 P_{K_0} = \begin{pmatrix} -P_{21} & -P_{22} \\ P_{11} & P_{12} \end{pmatrix}$, by (8.6) the three entries other than $(1, 1)$ contribute at most $C K_0^{-\min(2\kappa, 1)} \ln K_0 = o((\ln N)^{-2})$ after dividing by $(2^{K_0} K_0!)^2 (N/2)^{3\kappa}$.
- For the $(1, 1)$ entry on $[\pi - \varepsilon_0, \pi + \varepsilon_0]$, the factors $e^{\mp \frac{\delta}{2}\ln(1 - z_K^2)}$ cancel, and replacing $g_1(z_K, \pm\eta)$ by $-\frac{3\kappa}{2}\cos\eta \ln\frac{N}{2 K_0} + g_3^{\mathrm{reg}}(\pm\eta)$ and $\ln(M z_K)$ by $\ln M$ incurs an error $O(N^{-1/2} \ln N) = o((\ln N)^{-2})$. Writing $\eta = \pi - \varepsilon$ ($\varepsilon \in [-\varepsilon_0, \varepsilon_0]$), $L_N := \ln(N/2)$, $b = 3\kappa \cos\varepsilon$, $s_0 = 3\kappa \sin\varepsilon$, and
  $$
  \widetilde{H}_N(\eta) := e^{2i\eta} e^{g_3^{\mathrm{reg}}(\eta) + g_3^{\mathrm{reg}}(-\eta)} \widetilde{\Phi}(\eta + \theta_M) \widetilde{\Phi}'(-\eta + \theta_M),
  $$
  note that $(N/(2 K_0))^b K_0^b = (N/2)^b = (N/2)^{3\kappa} e^{-3\kappa L_N (1 - \cos\varepsilon)}$. By (8.5), since $1 - \cos\varepsilon \ge \frac{1}{4}\varepsilon^2$ on $[-\frac{1}{2}, \frac{1}{2}]$, the $O(|s_0|^3)$ term integrates to at most $C \int_{-\infty}^\infty |\varepsilon|^3 e^{-\frac{3\kappa}{4} L_N \varepsilon^2} \, d\varepsilon = O(L_N^{-2})$, and $O(K_0^{-1} + K_0^{-2\kappa}) = o(L_N^{-2})$. Likewise, $\frac{s_0 2^b}{\Gamma(b + 1)} = \frac{3\kappa 2^{3\kappa}}{\Gamma(3\kappa + 1)} \varepsilon + O(|\varepsilon|^3)$, and the $O(|\varepsilon|^3)$ error gives $O(L_N^{-2})$.

Since $\|\widetilde{H}_N\|_{C^2} \le C$ uniformly in $N$, Taylor's theorem gives $\widetilde{H}_N(\pi - \varepsilon) = \widetilde{H}_N(\pi) - \varepsilon \widetilde{H}_N'(\pi) + O(\varepsilon^2)$. Because $\varepsilon e^{-3\kappa L_N (1 - \cos\varepsilon)}$ is odd in $\varepsilon$, the $\widetilde{H}_N(\pi)$ term integrates to $0$, and the $O(\varepsilon^2)$ term gives $O(L_N^{-2})$. Moreover, $1 - \cos\varepsilon \le \frac{1}{2}\varepsilon^2$, so
$$
J_N := \int_{-\varepsilon_0}^{\varepsilon_0} \varepsilon^2 e^{-3\kappa L_N (1 - \cos\varepsilon)} \, d\varepsilon \ge \int_{-\varepsilon_0}^{\varepsilon_0} \varepsilon^2 e^{-\frac{3\kappa}{2} L_N \varepsilon^2} \, d\varepsilon \ge c_J L_N^{-3/2}
$$
for a constant $c_J > 0$ and all large $N$ (since $\varepsilon_0 L_N^{1/2} \to \infty$), while $J_N \le C_J L_N^{-3/2}$. Putting everything together (noting $(-i)(-i) = -1$ and the minus sign from $-\varepsilon \widetilde{H}_N'(\pi)$):
$$
\frac{\mathcal{W}_N(2N, 2)}{\mathcal{N}_N J_N} = \frac{\kappa c_2 \omega_0}{\pi} \frac{3\kappa \, 2^{3\kappa}}{\Gamma(3\kappa + 1)} \widetilde{H}_N'(\pi) + O(L_N^{-1/2}).
$$
Along $M_n = 2 N_n$, since $\|\widetilde{\Phi} - \Phi_0\|_{C^1} + \|\widetilde{\Phi}' - \Phi_0\|_{C^1} \le C S_0^{-1} \to 0$ and $\theta_{M_n} - 2\pi k_n \to \theta_\ast$, we have $\widetilde{H}_{N_n}'(\pi) \to (e^{2i\eta} H_0(\eta))'|_{\eta = \pi}$, where $H_0(\eta) := e^{g_3^{\mathrm{reg}}(\eta) + g_3^{\mathrm{reg}}(-\eta)} \Phi_0(\eta + \theta_\ast) \Phi_0(-\eta + \theta_\ast)$. Because $H_0$ is even and $2\pi$-periodic, $H_0(\pi - \varepsilon) = H_0(-\pi + \varepsilon) = H_0(\pi + \varepsilon)$, so $H_0'(\pi) = 0$. Therefore, using $\Phi_0(-\pi + \theta_\ast) = -\Phi_0(\pi + \theta_\ast)$,
$$
(e^{2i\eta} H_0(\eta))'\big|_{\eta = \pi} = 2i H_0(\pi) = -2i e^{2 g_3^{\mathrm{reg}}(\pi)} \Phi_0(\pi + \theta_\ast)^2 \neq 0.
$$
Since $\mathcal{N}_{N_n} \asymp w_{N_n} w_{N_n - 1} \ge \exp(-M_n \ln M_n - C M_n)$ and $J_{N_n} \ge c_J (\ln N_n)^{-3/2}$, the claim follows for all sufficiently large $n$. $\square$

---

## 9. Regime 3: $\mu > \kappa$

Assume throughout this section that $\mu > \kappa > 0$, so $r_0 = \kappa/\mu \in (0, 1)$. Set
$$
\nu_0 := \sqrt{1 - r_0^2} \in (0, 1),
\qquad
t_\pm := \frac{1 \pm \nu_0}{2},
\qquad
\phi_0 := \arccos(r_0) \in \bigl(0, \tfrac{\pi}{2}\bigr),
\qquad
\sigma_0 := \frac{\pi \sqrt{3}}{2}.
$$
Note that $0 < t_- < \frac{1}{2} < t_+ < 1$, $t_+ - t_- = \nu_0$, $4 t_-(1 - t_-) = 1 - \nu_0^2 = r_0^2$ (so $\sqrt{t_-(1 - t_-)} = \frac{\kappa}{2\mu}$), and $\kappa^2 - 4\mu^2 t(1 - t) = 4\mu^2 (t_+ - t)(t_- - t)$. Recall from Section 6.2 that $t_0 = t_{\max} = t_- / 2$.

### 9.1. Two analytic lemmas: Airy connection and Mellin gluing

**Lemma 9.1 (Airy propagator and connection).** *Let $\Phi_{\mathrm{Ai}}(y_2, y_1) \in \mathbb{C}^{2 \times 2}$ denote the fundamental solution matrix of $\partial_y U(y) = \begin{pmatrix} 0 & 1 \\ -y & 0 \end{pmatrix} U(y)$ with $\Phi_{\mathrm{Ai}}(y_1, y_1) = I_2$. For $y \in \mathbb{R}$, set $D_y := \operatorname{diag}\bigl((1 + |y|)^{1/4}, (1 + |y|)^{-1/4}\bigr)$ and $E_{\mathrm{Ai}}(y) := \exp\bigl(-\frac{2}{3} \max(0, -y)^{3/2}\bigr)$. Then there exists an absolute constant $C_{\mathrm{Ai}} > 0$ such that:*
1. *For all $y_1 \le y_2$ in $\mathbb{R}$,*
   $$
   \bigl\| D_{y_2} \Phi_{\mathrm{Ai}}(y_2, y_1) D_{y_1}^{-1} \bigr\| \le C_{\mathrm{Ai}} \frac{E_{\mathrm{Ai}}(y_2)}{E_{\mathrm{Ai}}(y_1)}. \tag{9.1}
   $$
2. *For all $x_a \ge 1$ and $x_b \ge 1$,*
   $$
   \left\| D_{x_b} \left[ \Phi_{\mathrm{Ai}}(x_b, -x_a) \begin{pmatrix} x_a^{-1/4} \\ x_a^{1/4} \end{pmatrix} - e^{\frac{2}{3} x_a^{3/2}} \sum_{\sigma \in \{+, -\}} e^{i \sigma (\frac{2}{3} x_b^{3/2} - \frac{\pi}{4})} \begin{pmatrix} x_b^{-1/4} \\ i \sigma x_b^{1/4} \end{pmatrix} \right] \right\| \le C_{\mathrm{Ai}} e^{\frac{2}{3} x_a^{3/2}} \bigl(x_a^{-3/2} + x_b^{-3/2}\bigr). \tag{9.2}
   $$

*Proof.* Let $\mathcal{C}$ be the contour running from $\infty e^{-i\pi/3}$ to $0$ and then from $0$ to $\infty e^{i\pi/3}$, and define $\operatorname{Ai}(z) := \frac{1}{2\pi i} \int_{\mathcal{C}} e^{t^3/3 - z t} \, dt$. Since $t^3 = -|t|^3$ on $\mathcal{C}$, $\operatorname{Ai}$ is entire, and $\operatorname{Ai}''(z) - z \operatorname{Ai}(z) = \frac{1}{2\pi i} \int_{\mathcal{C}} \partial_t (e^{t^3/3 - z t}) \, dt = 0$. Substituting $u = \omega t$ and $u = \omega^2 t$ gives $\omega^j \operatorname{Ai}(\omega^j z) = \frac{1}{2\pi i} \int_{\omega^j \mathcal{C}} e^{u^3/3 - z u} \, du$ for $j = 0, 1, 2$; the three rays $\mathbb{R}_{\ge 0} e^{-i\pi/3}$, $\mathbb{R}_{\ge 0} e^{i\pi/3}$, and $\mathbb{R}_{\ge 0} e^{i\pi}$ are each traversed once in each direction, so
$$
\operatorname{Ai}(z) + \omega \operatorname{Ai}(\omega z) + \omega^2 \operatorname{Ai}(\omega^2 z) = 0 \qquad (z \in \mathbb{C}).
$$

Now let $z \in \mathbb{C}$ satisfy $|z| \ge 1$ and $|\arg z| \le \frac{2\pi}{3}$, and write $z^{1/2}$ for the principal square root (so $|\arg z^{1/2}| \le \frac{\pi}{3}$ and $\operatorname{Re}(z^{1/2}) \ge \frac{1}{2}|z|^{1/2}$). By Cauchy's theorem, we first shift $\mathcal{C}$ to $z^{1/2} + \mathcal{C}$ (on the segments joining $R e^{\pm i\pi/3}$ to $z^{1/2} + R e^{\pm i\pi/3}$, $\operatorname{Re}(t^3/3 - z t) = -\frac{1}{3} R^3 + O(R^2)$), and then deform $z^{1/2} + \mathcal{C}$ to the vertical line $t = z^{1/2} + i s$ ($s \in \mathbb{R}$). On the circular arc $t = z^{1/2} + R e^{i\theta}$ with $\theta \in [\frac{\pi}{3}, \frac{\pi}{2}]$, we have $t^3/3 - z t = -\frac{2}{3} z^{3/2} + z^{1/2} R^2 e^{2i\theta} + \frac{1}{3} R^3 e^{3i\theta}$: for $\theta \in [\frac{\pi}{3}, \frac{11\pi}{24}]$, $\cos(3\theta) \le -\sin(\frac{\pi}{8}) < 0$, so the real part is at most $-\frac{1}{3}\sin(\frac{\pi}{8}) R^3 + O(R^2)$; for $\theta \in [\frac{11\pi}{24}, \frac{\pi}{2}]$, $\cos(3\theta) \le 0$ and $2\theta + \arg(z^{1/2}) \in [\frac{7\pi}{12}, \frac{4\pi}{3}]$, so $\cos(2\theta + \arg(z^{1/2})) \le -\sin(\frac{\pi}{12}) < 0$ and the real part is at most $-\sin(\frac{\pi}{12}) |z|^{1/2} R^2 + O(1)$. The same holds on $\theta \in [-\frac{\pi}{2}, -\frac{\pi}{3}]$ (where $2\theta + \arg(z^{1/2}) \in [-\frac{4\pi}{3}, -\frac{7\pi}{12}]$ on $[-\frac{\pi}{2}, -\frac{11\pi}{24}]$), and likewise with an extra factor of $-t$ for $\operatorname{Ai}'(z)$. Letting $R \to \infty$ and dropping odd parts in $s$ yields
$$
\operatorname{Ai}(z) = \frac{e^{-\frac{2}{3} z^{3/2}}}{2\pi} \int_{-\infty}^{\infty} e^{-z^{1/2} s^2} \cos\bigl(\tfrac{s^3}{3}\bigr) \, ds,
\qquad
\operatorname{Ai}'(z) = -\frac{e^{-\frac{2}{3} z^{3/2}}}{2\pi} \int_{-\infty}^{\infty} e^{-z^{1/2} s^2} \Bigl(z^{1/2} \cos\bigl(\tfrac{s^3}{3}\bigr) + s \sin\bigl(\tfrac{s^3}{3}\bigr)\Bigr) ds.
$$
Using $\int_{-\infty}^\infty e^{-z^{1/2} s^2} \, ds = \sqrt{\pi} z^{-1/4}$ (by analytic continuation from $z > 0$), $|1 - \cos(s^3/3)| \le s^6 / 18$, $|s \sin(s^3/3)| \le s^4 / 3$, and $|e^{-z^{1/2} s^2}| \le e^{-\frac{1}{2}|z|^{1/2} s^2}$, we obtain uniformly for $|z| \ge 1$ and $|\arg z| \le \frac{2\pi}{3}$:
$$
\operatorname{Ai}(z) = \frac{e^{-\frac{2}{3} z^{3/2}}}{2\sqrt{\pi} z^{1/4}} \bigl(1 + O(|z|^{-3/2})\bigr),
\qquad
\operatorname{Ai}'(z) = -\frac{z^{1/4} e^{-\frac{2}{3} z^{3/2}}}{2\sqrt{\pi}} \bigl(1 + O(|z|^{-3/2})\bigr). \tag{9.3}
$$

Set $w_2(z) := \operatorname{Ai}(\omega z)$, which also solves $w'' = z w$ (as $\omega^3 = 1$). Then $X(y) := \begin{pmatrix} \operatorname{Ai}(-y) & w_2(-y) \\ -\operatorname{Ai}'(-y) & -w_2'(-y) \end{pmatrix}$ satisfies $X'(y) = \begin{pmatrix} 0 & 1 \\ -y & 0 \end{pmatrix} X(y)$, so $\det X(y)$ is constant in $y$ (since the coefficient matrix is traceless). For $x \ge 1$, applying (9.3) at $z = x$ and at $z = x e^{2\pi i/3}$ (where $z^{3/2} = -x^{3/2}$, $z^{1/4} = x^{1/4} e^{i\pi/6}$, and $-\omega e^{i\pi/6} = -e^{5\pi i/6} = e^{-i\pi/6}$) gives
$$
w_2(x) = \frac{e^{-i\pi/6}}{2\sqrt{\pi}} x^{-1/4} e^{\frac{2}{3} x^{3/2}} \bigl(1 + O(x^{-3/2})\bigr),
\qquad
w_2'(x) = \frac{e^{-i\pi/6}}{2\sqrt{\pi}} x^{1/4} e^{\frac{2}{3} x^{3/2}} \bigl(1 + O(x^{-3/2})\bigr).
$$
Letting $x \to +\infty$ yields $\det X(-x) = -\operatorname{Ai}(x) w_2'(x) + \operatorname{Ai}'(x) w_2(x) \to -\frac{e^{-i\pi/6}}{2\pi}$, so $\det X(y) = -\frac{e^{-i\pi/6}}{2\pi}$ for all $y \in \mathbb{R}$. For $x \ge 1$, we also have $\omega(-x) = x e^{-i\pi/3}$ and $\omega^2(-x) = x e^{i\pi/3}$, both in $\{|\arg z| \le \frac{2\pi}{3}\}$. Applying (9.3) in $\operatorname{Ai}(-x) = -\omega \operatorname{Ai}(x e^{-i\pi/3}) - \omega^2 \operatorname{Ai}(x e^{i\pi/3})$ and $-\operatorname{Ai}'(-x) = \omega^2 \operatorname{Ai}'(x e^{-i\pi/3}) + \omega \operatorname{Ai}'(x e^{i\pi/3})$ (using $-\omega e^{i\pi/12} = e^{-i\pi/4}$ and $-\omega^2 e^{-i\pi/12} = e^{i\pi/4} = i e^{-i\pi/4}$, and their conjugates) gives
$$
\begin{pmatrix} \operatorname{Ai}(-x) \\ -\operatorname{Ai}'(-x) \end{pmatrix} = \frac{1}{2\sqrt{\pi}} \sum_{\sigma \in \{+, -\}} e^{i \sigma (\frac{2}{3} x^{3/2} - \frac{\pi}{4})} \begin{pmatrix} x^{-1/4} \\ i \sigma x^{1/4} \end{pmatrix} + D_x^{-1} O(x^{-3/2}), \tag{9.4}
$$
as well as $|w_2(-x)| \le C x^{-1/4}$ and $|w_2'(-x)| \le C x^{1/4}$. Together with continuity on $|y| \le 1$, the matrix $\widehat{X}(y) := D_y X(y) \operatorname{diag}(E_{\mathrm{Ai}}(y)^{-1}, E_{\mathrm{Ai}}(y))$ satisfies $\|\widehat{X}(y)\| \le C$ and $|\det \widehat{X}(y)| = \frac{1}{2\pi}$, hence $\|\widehat{X}(y)^{-1}\| \le C$, uniformly for all $y \in \mathbb{R}$. Since $\Phi_{\mathrm{Ai}}(y_2, y_1) = X(y_2) X(y_1)^{-1}$,
$$
D_{y_2} \Phi_{\mathrm{Ai}}(y_2, y_1) D_{y_1}^{-1} = \widehat{X}(y_2) \operatorname{diag}\Bigl(\frac{E_{\mathrm{Ai}}(y_2)}{E_{\mathrm{Ai}}(y_1)}, \frac{E_{\mathrm{Ai}}(y_1)}{E_{\mathrm{Ai}}(y_2)}\Bigr) \widehat{X}(y_1)^{-1}.
$$
Because $E_{\mathrm{Ai}}$ is nondecreasing, $E_{\mathrm{Ai}}(y_1)/E_{\mathrm{Ai}}(y_2) \le 1 \le E_{\mathrm{Ai}}(y_2)/E_{\mathrm{Ai}}(y_1)$ for $y_1 \le y_2$, proving (9.1).

For (9.2), by (9.3) at $z = x_a \ge 1$, the vector $v_a := 2\sqrt{\pi} e^{\frac{2}{3} x_a^{3/2}} (\operatorname{Ai}(x_a), -\operatorname{Ai}'(x_a))^T$ satisfies $\|D_{-x_a} ((x_a^{-1/4}, x_a^{1/4})^T - v_a)\| \le C x_a^{-3/2}$. Since $\Phi_{\mathrm{Ai}}(x_b, -x_a) v_a = 2\sqrt{\pi} e^{\frac{2}{3} x_a^{3/2}} (\operatorname{Ai}(-x_b), -\operatorname{Ai}'(-x_b))^T$, applying (9.1) (with $E_{\mathrm{Ai}}(x_b)/E_{\mathrm{Ai}}(-x_a) = e^{\frac{2}{3} x_a^{3/2}}$) and (9.4) yields (9.2). $\square$

**Lemma 9.2 (Mellin gluing of $g_1$).** *For $\sigma \in \{+, -\}$ and $\eta_c \in \mathbb{C}$, put $\eta := \eta_c + i \sigma \sqrt{3} \phi_0$ and $z_\sigma := e^{-i \sigma \phi_0} \in \mathcal{D}$. Then*
$$
g_1(z_\sigma, \eta) + g_1(z_{-\sigma}, -\eta + \pi) = g_\sigma(\eta_c),
$$
*where (with $\sigma_0 = \frac{\pi\sqrt{3}}{2}$)*
$$
g_\sigma(\eta_c) := \frac{\pi \kappa}{2 \sinh \sigma_0} \sin(\eta_c + i \sigma \sigma_0) + i \sigma \frac{\pi \mu}{\cosh \sigma_0} \cos(\eta_c + i \sigma \sigma_0). \tag{9.5}
$$
*In particular, for all $\eta \in \mathbb{C}$,*
$$
g_+(\eta - i \sigma_0) - g_-(\eta + \pi + i \sigma_0) = \frac{\pi \kappa}{\sinh \sigma_0} \sin\eta. \tag{9.6}
$$

*Proof.* Write $\gamma := \sqrt{3}$ (so $\sigma_0 = \pi \gamma / 2$). From (6.1), $g_1(z, \eta) = \sum_{\tau \in \{+, -\}} a_\tau(z) e^{i \tau \eta}$, where
$$
a_\tau(z) = \frac{\kappa e^{i \tau \pi / 3}}{2 i \tau \gamma} + \int_0^1 \frac{\frac{\kappa}{2} u z + \mu}{u^2 z^2 - 1} u^{-i \tau \gamma} z \, du.
$$
Fix $\sigma, \tau \in \{+, -\}$. Note that $e^{i \tau \eta} = e^{i \tau \eta_c} e^{-\sigma \tau \gamma \phi_0} = e^{i \tau \eta_c} z_\sigma^{-i \tau \gamma}$ (principal branch, since $\arg z_\sigma = -\sigma \phi_0 \in (-\frac{\pi}{2}, \frac{\pi}{2})$), and $e^{-i \tau (-\eta + \pi)} = -e^{i \tau \eta}$. Thus the coefficient of $e^{i \tau \eta_c}$ in $g_1(z_\sigma, \eta) + g_1(z_{-\sigma}, -\eta + \pi)$ is $z_\sigma^{-i \tau \gamma} \bigl(a_\tau(z_\sigma) - a_{-\tau}(z_{-\sigma})\bigr)$. Using $e^{i \tau \pi/3} + e^{-i \tau \pi/3} = 1$, $z_{-\sigma} = z_\sigma^{-1}$, and substituting $u = 1/r$ ($r \in [1, \infty)$) in the integral for $a_{-\tau}(z_\sigma^{-1})$:
$$
-\int_0^1 \frac{\frac{\kappa}{2} u z_\sigma^{-1} + \mu}{u^2 z_\sigma^{-2} - 1} u^{i \tau \gamma} z_\sigma^{-1} \, du
= \int_1^\infty \frac{\frac{\kappa}{2} (r z_\sigma)^{-1} + \mu}{r^2 z_\sigma^2 - 1} r^{-i \tau \gamma} z_\sigma \, dr.
$$
Setting $\zeta = r z_\sigma$ along the ray $\mathcal{R}_\sigma := \{ r e^{-i \sigma \phi_0} : r > 0 \}$ (so $\zeta^{-i \tau \gamma} = r^{-i \tau \gamma} z_\sigma^{-i \tau \gamma}$), we obtain
$$
z_\sigma^{-i \tau \gamma} \bigl(a_\tau(z_\sigma) - a_{-\tau}(z_{-\sigma})\bigr)
= \mu \int_{\mathcal{R}_\sigma} \frac{\zeta^{-i \tau \gamma}}{\zeta^2 - 1} \, d\zeta
+ \frac{\kappa}{2} \left[ \frac{z_\sigma^{-i \tau \gamma}}{i \tau \gamma} + \int_0^{z_\sigma} \frac{\zeta^{1 - i \tau \gamma}}{\zeta^2 - 1} \, d\zeta + \int_{z_\sigma}^{\infty z_\sigma} \frac{\zeta^{-1 - i \tau \gamma}}{\zeta^2 - 1} \, d\zeta \right].
$$
For any $s \in \mathbb{C}$ with $0 < \operatorname{Re} s < 2$, consider $J_\sigma(s) := \int_{\mathcal{R}_\sigma} \frac{\zeta^{s - 1}}{\zeta^2 - 1} \, d\zeta$. Since $\zeta^2 - 1$ has no zeros in the closed sector between $\arg \zeta = -\sigma \phi_0$ and $\arg \zeta = -\sigma \frac{\pi}{2}$ (as $\phi_0 \in (0, \frac{\pi}{2})$), and the integrand is $O(|\zeta|^{\operatorname{Re} s - 1})$ near $0$ and $O(|\zeta|^{\operatorname{Re} s - 3})$ near $\infty$, Cauchy's theorem rotates $\mathcal{R}_\sigma$ to $\zeta = r e^{-i \sigma \pi / 2}$ ($r > 0$):
$$
J_\sigma(s) = -e^{-i \sigma \pi s / 2} \int_0^\infty \frac{r^{s - 1}}{r^2 + 1} \, dr = -\frac{1}{2} e^{-i \sigma \pi s / 2} \int_0^\infty \frac{v^{s/2 - 1}}{v + 1} \, dv = -\frac{\pi e^{-i \sigma \pi s / 2}}{2 \sin(\pi s / 2)},
$$
where the last equality is the standard Mellin integral $\int_0^\infty \frac{v^{p-1}}{v+1} \, dv = \frac{\pi}{\sin(\pi p)}$ for $0 < \operatorname{Re} p < 1$ (proved by a keyhole contour around $[0, \infty)$ with residue at $v = -1$). Moreover, for $s = \varepsilon - i \tau \gamma$ with $\varepsilon \in (0, 1)$, using $\frac{\zeta^{s-1}}{\zeta^2 - 1} = \frac{\zeta^{s+1}}{\zeta^2 - 1} - \zeta^{s-1}$ on $[0, z_\sigma]$ gives
$$
J_\sigma(s) = -\frac{z_\sigma^s}{s} + \int_0^{z_\sigma} \frac{\zeta^{s + 1}}{\zeta^2 - 1} \, d\zeta + \int_{z_\sigma}^{\infty z_\sigma} \frac{\zeta^{s - 1}}{\zeta^2 - 1} \, d\zeta.
$$
Letting $\varepsilon \to 0^+$ by dominated convergence evaluates the bracket above as $-\frac{\pi e^{-\sigma \tau \sigma_0}}{2 \sin(-i \tau \sigma_0)} = -\frac{i \tau \pi e^{-\sigma \tau \sigma_0}}{2 \sinh \sigma_0}$. Evaluating $J_\sigma(1 - i \tau \gamma)$ gives $-\frac{\pi (-i \sigma) e^{-\sigma \tau \sigma_0}}{2 \cosh \sigma_0} = \frac{i \sigma \pi e^{-\sigma \tau \sigma_0}}{2 \cosh \sigma_0}$. Therefore
$$
z_\sigma^{-i \tau \gamma} \bigl(a_\tau(z_\sigma) - a_{-\tau}(z_{-\sigma})\bigr) = e^{-\sigma \tau \sigma_0} \Bigl( \frac{\tau \pi \kappa}{4 i \sinh \sigma_0} + \frac{i \sigma \pi \mu}{2 \cosh \sigma_0} \Bigr).
$$
Multiplying by $e^{i \tau \eta_c}$ (so $e^{i \tau \eta_c - \sigma \tau \sigma_0} = e^{i \tau (\eta_c + i \sigma \sigma_0)}$) and summing over $\tau \in \{+, -\}$ gives (9.5). Finally, $g_+(\eta - i\sigma_0) = \frac{\pi\kappa}{2\sinh\sigma_0}\sin\eta + \frac{i\pi\mu}{\cosh\sigma_0}\cos\eta$ and $g_-(\eta + \pi + i\sigma_0) = -\frac{\pi\kappa}{2\sinh\sigma_0}\sin\eta + \frac{i\pi\mu}{\cosh\sigma_0}\cos\eta$; subtracting gives (9.6). $\square$

### 9.2. The null-vector basis and a priori transverse truncation

Define the constant invertible $2 \times 2$ matrix
$$
J_0 := \begin{pmatrix} \sqrt{1 + \nu_0} & -\sqrt{1 - \nu_0} \\ i \sqrt{1 - \nu_0} & -i \sqrt{1 + \nu_0} \end{pmatrix},
\qquad
\det J_0 = -2i \nu_0 \neq 0.
$$
Using $\sqrt{1 - \nu_0^2} = r_0 = \kappa/\mu$, direct matrix multiplication gives
$$
J_0^T E J_0 = 2\mu \nu_0^2 \sigma_1,
\qquad
J_0^{-1} J_b J_0 = -i \sigma_1,
\qquad
(J_b J_0)^T E_+ J_0 = 2i \mu \nu_0^2 I_2, \tag{9.7}
$$
and, for every $t \in (0, 1)$,
$$
J_0^{-1} T_+(t) J_0 = \frac{1}{2 t(1 - t)} \begin{pmatrix} \kappa(1 - 2t) & 2\mu (t_+ - t) \\ 2\mu (t_- - t) & \kappa(1 - 2t) \end{pmatrix}. \tag{9.8}
$$
Set $\lambda_\ast(t) := \frac{\mu \nu_0}{\sqrt{t(1 - t)}} = \sqrt{\det T_+(t)}$ (so $\lambda_\ast(t) \ge 2\mu \nu_0$ on $(0, \frac{1}{2}]$), and define:
- on $(0, t_-)$: $R(t) := \sqrt{\kappa^2 - 4\mu^2 t(1-t)} = 2\mu \sqrt{(t_+ - t)(t_- - t)} > 0$, $\lambda_\pm(t) := \frac{\kappa(1-2t) \pm R(t)}{2 t(1-t)}$ (so $\lambda_+(t) > \lambda_\ast(t) > \lambda_-(t) > 0$), and $\lambda_{\max}(t) := \lambda_+(t)$;
- on $[t_-, \frac{1}{2}]$: $S(t) := 2\mu \sqrt{(t_+ - t)(t - t_-)} \ge 0$, $\lambda_\pm(t) := \frac{\kappa(1-2t) \pm i S(t)}{2 t(1-t)} = \lambda_\ast(t) e^{\pm i \vartheta(t)}$ where $\vartheta(t) := \arccos\frac{\kappa(1-2t)}{2\mu\nu_0 \sqrt{t(1-t)}} \in [0, \frac{\pi}{2}]$ (note $\vartheta(\frac{1}{2}) = \frac{\pi}{2}$), and $\lambda_{\max}(t) := \lambda_\ast(t) = |\lambda_\pm(t)|$.

For $1 \le s \le s_\ast := \lfloor M/2 \rfloor$, extend the WKB weight by $\Lambda_s := \prod_{j=1}^s \frac{\lambda_{\max}(t_j)}{M}$ (agreeing with Section 6 on $[1, s_1]$, where $s_1 := \lfloor t_0 M \rfloor$).

For $t \in (0, \frac{1}{2}] \setminus \{t_-\}$, set $\rho(t) := \bigl(\frac{|t - t_-|}{t_+ - t}\bigr)^{1/4} \in (0, 1]$ (note $\rho(\frac{1}{2}) = 1$), and define $P_J(t) = [q_+(t), q_-(t)] := J_0 \operatorname{diag}(\rho(t)^{-1}, \rho(t)) U(t)$, where $U(t) := \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}$ for $t < t_-$ and $U(t) := \begin{pmatrix} 1 & 1 \\ i & -i \end{pmatrix}$ for $t > t_-$. From (9.8), $P_J(t)^{-1} T_+(t) P_J(t) = \operatorname{diag}(\lambda_+(t), \lambda_-(t))$. Since $U(t)^{-1} \sigma_3 U(t) = \sigma_1$ on both sides of $t_-$, for any $t, t'$ on the same side of $t_-$,
$$
P_J(t)^{-1} P_J(t') = \cosh \Delta \, I_2 + \sinh \Delta \, \sigma_1 \quad \Bigl(\Delta := \ln \frac{\rho(t)}{\rho(t')}\Bigr),
\qquad
P_J(t)^{-1} P_J'(t) = -g(t) \sigma_1, \tag{9.9}
$$
where $g(t) := \frac{\rho'(t)}{\rho(t)} = \frac{\nu_0}{4(t - t_-)(t_+ - t)}$. In particular, $\|P_J(t)^{-1} P_J(t')\| = e^{|\Delta|}$, and on $[t_0/2, \frac{1}{2}] \setminus \{t_-\}$ we have $\|P_J(t)\|, \|P_J(t)^{-1}\| \le C \rho(t)^{-1} \le C' |t - t_-|^{-1/4}$. Also, by (9.7), $q_+(t)^T E q_+(t) = 4\mu \nu_0^2$ on $[0, t_-)$, and as $t \to 0^+$, $q_+(0) = (\frac{2\nu_0}{r_0^{1/2}}, 0)^T = c_J^{-1} v_+(0)$ with $c_J := \frac{\sqrt{\kappa}}{2 \nu_0 \sqrt{\mu}} > 0$. Since $v_+(t)$ and $q_+(t)$ are continuous and span the same one-dimensional eigenspace of $T_+(t)$ with $v_+^T E v_+ = \kappa = c_J^2 q_+^T E q_+$, we have $v_+(t) = c_J q_+(t)$ for all $t \in [0, t_0]$. Likewise, $q_\pm(t)^T E q_\mp(t) = 0$ on $(0, \frac{1}{2}] \setminus \{t_-\}$, so the rows of $P_J(t)^{-1} D(t)^{-1}$ are $(q_+^T D q_+)^{-1} q_+^T$ and $(q_-^T D q_-)^{-1} q_-^T$.

Set the turning-point scaling parameters
$$
a_3 := \frac{4\mu^2}{\kappa^2 \nu_0} > 0, \qquad c_0 := a_3^{1/3}, \qquad \gamma_0 := \frac{\kappa c_0}{2\mu} = \frac{1}{\sqrt{c_0 \nu_0}}, \qquad h := M^{-1/3}, \qquad J_M := J_0 \operatorname{diag}(1, \gamma_0 h).
$$
For $t \in (0, \frac{1}{2}]$, write $J_0^{-1} \frac{T_+(t)}{\lambda_\ast(t)} J_0 = \begin{pmatrix} d(t) & a(t) \\ b(t) & d(t) \end{pmatrix}$, where $d(t) = \frac{\kappa(1-2t)}{2\mu\nu_0\sqrt{t(1-t)}}$, $a(t) = \frac{t_+ - t}{\nu_0\sqrt{t(1-t)}}$, and $b(t) = \frac{t_- - t}{\nu_0\sqrt{t(1-t)}}$. All three are smooth on $[t_0/2, \frac{1}{2}]$, with $d(t_-) = 1$, $a(t_-) = \frac{2\mu}{\kappa}$, $b(t_-) = 0$, and $b'(t_-) = -\frac{2\mu}{\kappa \nu_0}$. Writing $y_s := c_0 (s - M t_-) h$ (so $t_s - t_- = \frac{y_s}{c_0} h^2$), we have
$$
J_M^{-1} \frac{T_+(t_s)}{\lambda_\ast(t_s)} J_M = \begin{pmatrix} d(t_s) & \gamma_0 h \, a(t_s) \\ (\gamma_0 h)^{-1} b(t_s) & d(t_s) \end{pmatrix}
= I_2 + c_0 h \begin{pmatrix} 0 & 1 \\ -y_s & 0 \end{pmatrix} + O\bigl(|y_s| h^2 + |y_s|^2 h^3\bigr) \tag{9.10}
$$
whenever $t_s \in [t_0/2, \frac{1}{2}]$ (using $\gamma_0 a(t_-) = c_0$ and $\gamma_0^{-1} b'(t_-) c_0^{-1} = -a_3 c_0^{-2} = -c_0$).

For a positive integer $Q_M$, let $\Pi_{Q_M}$ denote the orthogonal projection on $\mathcal{Y}$ (and componentwise on $\mathcal{Y} \otimes \mathbb{C}^4$) onto the finite-dimensional subspace $\mathcal{Y}^{(Q_M)} := \operatorname{span}\{ e^{i\xi\eta} : |\xi| \le Q_M \}$. Given $q \in \mathbb{Z}$ (with $\delta_q = -i\sqrt{3} q$) and $\mathcal{A}_s = -\widetilde{M}_0(s)^{-1} M_+$, define the truncated step $\mathcal{A}_s^Q := \Pi_{Q_M} \mathcal{A}_s \Pi_{Q_M}$ and propagator $\mathcal{U}^Q(s, j) := \mathcal{A}_s^Q \cdots \mathcal{A}_{j+1}^Q$.

**Lemma 9.3 (A priori analytic bound and transverse truncation).** *There exists a constant $C_4 > 0$ depending only on $\kappa, \mu$ such that for every $q \in \mathbb{Z}$ and every $A_1 \ge 0$, setting $A_0 := A_1 + C_4$, there exists $C = C(A_1, q) > 0$ such that for all sufficiently large $M$ (with $M + q$ even) and all $s_1 \le j \le s \le s_\ast$:*
1. *$\|F^{\mathrm{hom}}[M, q]_s\|_{\mathcal{Y}_{A_1}} \le C M \Lambda_s$.*
2. *For any integer $Q_M \ge 1$, $\|\mathcal{U}^Q(s, j)\|_{\mathcal{Y} \to \mathcal{Y}} \le C_q e^{C_4 Q_M} M \frac{\Lambda_s}{\Lambda_j}$, where $C_q$ depends only on $\kappa, \mu, q$ (not on $A_1$ or $Q_M$).*

*Proof.* For $s \in \{s_1, \dots, s_\ast\}$, set $B_s := P_J(t_s)$ if $|t_s - t_-| > h^2$, and $B_s := J_M$ if $|t_s - t_-| \le h^2$, and put $\omega_s := \max(|t_s - t_-|^{1/2}, h)$. Then $\|B_s\| \, \|B_s^{-1}\| \le C \omega_s^{-1}$ (with $C$ depending only on $\kappa, \mu$). For $A \in [0, A_0]$ and $M$ large (so $S_0 \ge S_{\min}(A_0)$ and $s_1 \ge \frac{1}{2} t_0 M$), write $\widetilde{M}_0(s)^{-1} = (I + W_s) D_0(s)^{-1}$ where $W_s := (I + D_0(s)^{-1}(V_{\mathrm{tot}} - \Sigma_s))^{-1} - I$ satisfies $\|W_s\|_{\mathcal{Y}_A} \le C_V(A_0) / M$. Then
$$
(B_s^{-1} \otimes I_2) \mathcal{A}_s (B_{s-1} \otimes I_2) = \bigl(I + (B_s^{-1} \otimes I_2) W_s (B_s \otimes I_2)\bigr) \cdot \frac{1}{M} \bigl(B_s^{-1} \operatorname{diag}(K_{1, s}, K_{2, s}) B_s\bigr) \bigl(B_s^{-1} T_+(t_s) B_s\bigr) (B_s^{-1} B_{s-1}) \otimes \sigma_3
$$
(with the first factor multiplying the tensor product on the left). We bound the four factors:
- $\|I + (B_s^{-1} \otimes I_2) W_s (B_s \otimes I_2)\|_{\mathcal{Y}_A} \le 1 + \frac{C C_V(A_0)}{M \omega_s}$.
- Since $s \ge \frac{1}{2} t_0 M$, $|K_{2, s}(\xi) - K_{1, s}(\xi)| \le \frac{4\sqrt{3}(|\xi| + |q|)}{t_0 M}$, so writing $\operatorname{diag}(K_{1, s}, K_{2, s}) = K_{1, s} I_2 + (K_{2, s} - K_{1, s})\operatorname{diag}(0, 1)$ gives
  $$
  \|B_s^{-1} \operatorname{diag}(K_{1, s}(\xi), K_{2, s}(\xi)) B_s\| \le 1 + \frac{C_2 (|\xi| + |q|)}{M \omega_s} \le e^{\eta_s |\xi|} \Bigl(1 + \frac{C_2 |q|}{M \omega_s}\Bigr),
  \qquad
  \eta_s := \frac{C_2}{M \omega_s},
  $$
  where $C_2$ depends only on $\kappa, \mu$.
- $\|B_s^{-1} T_+(t_s) B_s\| = \lambda_{\max}(t_s)$ if $|t_s - t_-| > h^2$, and by (9.10) (since $|y_s| \le c_0$ when $|t_s - t_-| \le h^2$ and $\lambda_\ast(t_s) \le \lambda_{\max}(t_s)$), $\|B_s^{-1} T_+(t_s) B_s\| \le \lambda_{\max}(t_s) (1 + C h)$ if $|t_s - t_-| \le h^2$.
- For $B_s^{-1} B_{s-1}$: if both $s - 1, s$ lie in $\{t < t_- - h^2\}$ or both in $\{t > t_- + h^2\}$, then $\|B_s^{-1} B_{s-1}\| = e^{|\ln(\rho(t_s)/\rho(t_{s-1}))|}$ by (9.9); if both lie in $\{|t - t_-| \le h^2\}$, it is $1$; at the at most two transition steps (since $M^{-1} = h^3 < 2 h^2$, no step skips $\{|t - t_-| \le h^2\}$, and the outer endpoint satisfies $|t - t_-| \in (h^2, 2 h^2]$, so $\rho(t) \asymp h^{1/2}$), $\|J_M^{-1} P_J(t)\| \le C h^{-1/2}$ and $\|P_J(t)^{-1} J_M\| \le C h^{1/2}$. Since $\rho(t)$ decreases on $[t_{s_1}, t_-)$ and increases on $(t_-, \frac{1}{2}]$, the subproducts in the left region, center region, and right region are bounded by $C h^{-1/2}$, $1$, and $C h^{-1/2}$, respectively; thus in all six placements of $(j, s)$ across the three regions (zero, one, or two transitions), $\prod_{\ell = j + 1}^s \|B_\ell^{-1} B_{\ell - 1}\| \le C h^{-1}$ (at most $C h^{-1/2}$ within one region, $C h^{-1}$ from left to center, $C$ from center to right, and $C h^{-1/2} \cdot h^{-1/2} \cdot h^{1/2} \cdot h^{-1/2} = C h^{-1}$ from left to right). Since $\|B_s\| \le C h^{-1/2}$ and $\|B_j^{-1}\| \le C h^{-1}$, we get $\|B_s\| \|B_j^{-1}\| \prod_{\ell = j + 1}^s \|B_\ell^{-1} B_{\ell - 1}\| \le C h^{-5/2} = C M^{5/6} \le C M$.

Now observe that there are at most $2 M^{1/3} + 1 \le 3 h^{-1}$ indices $s$ with $|t_s - t_-| \le h^2$, and
$$
\sum_{s = s_1 + 1}^{s_\ast} \frac{1}{M \omega_s} \le 3 h^{-1} \cdot h^2 + 2 \Bigl(h + \int_0^{1/2} x^{-1/2} \, dx\Bigr) \le 8
$$
(for $M \ge 1$). Set $C_4 := 8 C_2$ and $A(s) := A_1 + \sum_{\ell = s + 1}^{s_\ast} \eta_\ell \in [A_1, A_0]$. Since $A(s) + \eta_s = A(s - 1)$ and $\prod_{|t_s - t_-| \le h^2} (1 + C h) \le e^{3 C}$, multiplying from $j + 1$ to $s$ yields $\|\mathcal{U}(s, j)\|_{\mathcal{Y}_{A(j)} \to \mathcal{Y}_{A(s)}} \le C(A_1, q) M \frac{\Lambda_s}{\Lambda_j}$. Taking $j = s_1$ and using $\|F^{\mathrm{hom}}_{s_1}\|_{\mathcal{Y}_{A_0}} \le C(A_0, q) \Lambda_{s_1}$ (from Proposition 6.5) gives (1).

For (2), take $A_1 = 0$ (so $A(s) \in [0, C_4]$). Since $\Pi_{Q_M}$ commutes with $B_s \otimes I_2$ and has norm $1$ on every $\mathcal{Y}_{A(s)}$, the exact same estimate holds for $\mathcal{U}^Q(s, j)$: $\|\mathcal{U}^Q(s, j)\|_{\mathcal{Y}_{A(j)} \to \mathcal{Y}_{A(s)}} \le C_q M \frac{\Lambda_s}{\Lambda_j}$. For $s = j$, $\mathcal{U}^Q(j, j) = I$ is trivial (taking $C_q \ge 1$); for $s > j$, $\mathcal{U}^Q(s, j) = \mathcal{U}^Q(s, j) \Pi_{Q_M}$, and because $\|\Pi_{Q_M} f\|_{\mathcal{Y}_{A(j)}} \le e^{C_4 Q_M} \|f\|_{\mathcal{Y}}$ and $\|g\|_{\mathcal{Y}} \le \|g\|_{\mathcal{Y}_{A(s)}}$, (2) follows. $\square$

### 9.3. Lower bound for $\mu > \kappa$

**Proposition 9.4 (Lower bound for $\mu > \kappa$).** *If $\mu > \kappa$, there exist $q_0 \in \mathbb{Z}$, a constant $C > 0$, and a sequence of integers $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$ such that for $s_\ast = \lfloor M_n / 2 \rfloor$,*
$$
|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n).
$$

*Proof.* *Step 1: Choice of $q_0$ and $\theta_\ast$.* For $\sigma \in \{+, -\}$ and $\eta, \theta \in \mathbb{C}$, define
$$
\mathcal{F}_\sigma(\eta; \theta) := e^{g_\sigma(\eta)} \, \Phi_0(\eta + \theta) \Phi_0(-\eta + \pi + \theta),
$$
where $g_\sigma$ is given by (9.5). Since $\Phi_0$ is entire and $2\pi$-antiperiodic, $\mathcal{F}_\sigma(\eta; \theta)$ is entire and $2\pi$-periodic in both $\eta$ and $\theta$. For $q_0 \in \mathbb{Z}$ and $\theta \in \mathbb{R}$, set
$$
I(q_0, \theta) := \int_0^{2\pi} e^{i q_0 \eta} \Bigl( \mathcal{F}_+(\eta - i\sigma_0; \theta) - (-1)^{q_0} \mathcal{F}_-(\eta + i\sigma_0; \theta) \Bigr) \frac{d\eta}{2\pi}.
$$
We claim that there exist $q_0 \in \mathbb{Z}$ and $\theta_\ast \in \mathbb{R}$ such that $I(q_0, \theta_\ast) \neq 0$. Suppose for contradiction that $I(q_0, \theta) = 0$ for all $q_0 \in \mathbb{Z}$ and all $\theta \in \mathbb{R}$. Fix $\theta \in \mathbb{R}$, and set $A(\eta) := \mathcal{F}_+(\eta - i\sigma_0; \theta) - \mathcal{F}_-(\eta + i\sigma_0; \theta)$ and $B(\eta) := \mathcal{F}_+(\eta - i\sigma_0; \theta) + \mathcal{F}_-(\eta + i\sigma_0; \theta)$. Since $\int_0^{2\pi} e^{i q_0 \eta} A(\eta) \, d\eta = 0$ for all even $q_0$, the $2\pi$-periodic function $A(\eta) + A(\eta + \pi)$ has all Fourier coefficients equal to $0$ (its odd coefficients vanish automatically, and its even coefficients are twice those of $A$), so $A(\eta) + A(\eta + \pi) = 0$ for all $\eta \in \mathbb{R}$. Similarly, $I(q_0, \theta) = 0$ for all odd $q_0$ implies $B(\eta) - B(\eta + \pi) = 0$ for all $\eta \in \mathbb{R}$. Adding these two identities gives $\mathcal{F}_+(\eta - i\sigma_0; \theta) = \mathcal{F}_-(\eta + \pi + i\sigma_0; \theta)$ for all $\eta, \theta \in \mathbb{R}$.

By (9.6), setting $x := \eta + \theta$ and $y := -\eta + \pi + \theta$ (so $\eta = \frac{x - y + \pi}{2}$ and $\sin\eta = \cos\frac{x - y}{2}$; as $(\eta, \theta)$ ranges over $\mathbb{R}^2$, $(x, y)$ ranges over all of $\mathbb{R}^2$), we obtain
$$
\exp\Bigl(\frac{\pi \kappa}{\sinh \sigma_0} \cos\frac{x - y}{2}\Bigr) \Phi_0(x - i\sigma_0) \Phi_0(y + i\sigma_0) = \Phi_0(x + \pi + i\sigma_0) \Phi_0(y - \pi - i\sigma_0) \qquad (x, y \in \mathbb{R}).
$$
Since $\Phi_0$ is a nonzero entire function (Proposition 5.1), its zeros are isolated. Hence we may pick $x_0 \in \mathbb{R}$ with $\Phi_0(x_0 - i\sigma_0) \neq 0$ and $\Phi_0(x_0 + \pi + i\sigma_0) \neq 0$, and then pick $y_0 \in \mathbb{R}$ with $\Phi_0(y_0 + i\sigma_0) \neq 0$, $\Phi_0(y_0 - \pi - i\sigma_0) \neq 0$, and $\cos\frac{x_0 - y_0}{2} \neq 0$. Taking the real part of the logarithm (i.e., $\ln |\cdot|$) on a small open neighborhood of $(x_0, y_0)$ and applying $\partial_x \partial_y$ kills all four terms $\ln|\Phi_0(\cdot)|$ (each depends on only one of $x, y$), leaving
$$
\frac{\pi \kappa}{4 \sinh \sigma_0} \cos\frac{x_0 - y_0}{2} = 0,
$$
contradicting $\kappa > 0$ and $\cos\frac{x_0 - y_0}{2} \neq 0$.

Fix $q_0 \in \mathbb{Z}$ and $\theta_\ast \in \mathbb{R}$ with $I(q_0, \theta_\ast) \neq 0$. By Lemma 6.2, choose $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$ such that $\theta_{M_n} := \sqrt{3} \ln(M_n \kappa / \mu)$ satisfies $\theta_{M_n} - 2\pi k_n \to \theta_\ast$ for some integers $k_n$.

*Step 2: Parameters and sharp truncated propagator bounds on $[s_1, s_a]$ and $[s_b, s_\ast]$.* Let $q \in \{q_0, -q_0\}$ ($\delta_q := -i\sqrt{3} q$), and let $M$ be large with $M + q$ even. Set
$$
h := M^{-1/3}, \qquad Y := M^{1/15}, \qquad s_- := \lfloor M t_- \rfloor, \qquad s_a := s_- - \lfloor Y M^{1/3} \rfloor, \qquad s_b := s_- + \lfloor Y M^{1/3} \rfloor,
$$
and let $s_1 := \lfloor t_0 M \rfloor$, $s_\ast := \lfloor M/2 \rfloor$. For large $M$, $s_1 < s_a < s_- < s_b < s_\ast - 2 M^{1/2}$, and $|t_s - t_-| \ge \frac{1}{2} Y h^2$ for all $s \in [s_1, s_a] \cup [s_b, s_\ast]$.

On $I_{\mathrm{out}} := [t_0/2, t_- - \frac{1}{2} Y h^2] \cup [t_- + \frac{1}{2} Y h^2, \frac{1}{2}]$, we have $|\lambda_+(t) - \lambda_-(t)| = \frac{2\mu \sqrt{(t_+ - t)|t - t_-|}}{t(1 - t)} \ge c_1' |t - t_-|^{1/2}$ and $|g(t)| \le C |t - t_-|^{-1}$, $|g'(t)| \le C |t - t_-|^{-2}$. Define the shearing matrix
$$
S_{\mathrm{sh}}(t) := I_2 + \frac{g(t)}{M} \begin{pmatrix} 0 & \frac{\lambda_+(t)}{\lambda_-(t) - \lambda_+(t)} \\ \frac{\lambda_-(t)}{\lambda_+(t) - \lambda_-(t)} & 0 \end{pmatrix},
\qquad
\widetilde{P}(t) := P_J(t) S_{\mathrm{sh}}(t).
$$
Then $\|S_{\mathrm{sh}}(t) - I_2\| \le \frac{C}{M |t - t_-|^{3/2}} \le C' Y^{-3/2} = C' M^{-1/10} \le \frac{1}{2}$ (for large $M$), so $\|S_{\mathrm{sh}}(t)\|, \|S_{\mathrm{sh}}(t)^{-1}\| \le 2$, and $\|S_{\mathrm{sh}}'(t)\| \le \frac{C}{M |t - t_-|^{5/2}}$ (since $|\lambda_\pm'(t)| \le C |t - t_-|^{-1/2}$). Writing $L(t) := \operatorname{diag}(\lambda_+(t), \lambda_-(t))$, we have $L(t) (S_{\mathrm{sh}}(t) - I_2) - (S_{\mathrm{sh}}(t) - I_2) L(t) + \frac{g(t)}{M} L(t) \sigma_1 = 0$. For any consecutive $s - 1, s$ in $[s_1, s_a]$ or in $[s_b, s_\ast]$, by (9.9), $P_J(t_s)^{-1} P_J(t_{s-1}) = I_2 + \frac{g(t_s)}{M} \sigma_1 + O(M^{-2} |t_s - t_-|^{-2})$ (note $\frac{1}{M |t_s - t_-|} \le 2 M^{-2/5} \ll 1$, so $|t - t_-| \asymp |t_s - t_-|$ on $[t_{s-1}, t_s]$). Therefore
$$
L(t_s) P_J(t_s)^{-1} P_J(t_{s-1}) S_{\mathrm{sh}}(t_{s-1}) - S_{\mathrm{sh}}(t_s) L(t_s) = O\Bigl(\frac{1}{M^2 |t_s - t_-|^{5/2}}\Bigr)
$$
(using $\|S_{\mathrm{sh}}(t_{s-1}) - S_{\mathrm{sh}}(t_s)\| \le \frac{C}{M^2 |t_s - t_-|^{5/2}}$ and $\frac{|g(t_s)|}{M} \|S_{\mathrm{sh}}(t_{s-1}) - I_2\| \le \frac{C}{M^2 |t_s - t_-|^{5/2}}$), and multiplying on the left by $S_{\mathrm{sh}}(t_s)^{-1}$ gives $\|S_{\mathrm{sh}}(t_s)^{-1} L(t_s) P_J(t_s)^{-1} P_J(t_{s-1}) S_{\mathrm{sh}}(t_{s-1})\| \le \lambda_{\max}(t_s) \bigl(1 + \frac{C}{M^2 |t_s - t_-|^{5/2}}\bigr)$.

For any integer $Q_M \ge 1$, on $\mathcal{Y}^{(Q_M)}$ we have $\|D_\eta\| \le \sqrt{3} Q_M$. As in Lemma 9.3 (with $A = 0$), using $\|\widetilde{P}(t_s)\| \|\widetilde{P}(t_s)^{-1}\| \le 4 \|P_J(t_s)\| \|P_J(t_s)^{-1}\| \le C |t_s - t_-|^{-1/2}$, $|K_{2, s}(\xi) - K_{1, s}(\xi)| \le C (Q_M + |q|) / M$ for $|\xi| \le Q_M$, and $1 + x \le e^x$ on each of the three factors, we obtain
$$
\bigl\| (\widetilde{P}(t_s)^{-1} \otimes I_2) \mathcal{A}_s^Q (\widetilde{P}(t_{s-1}) \otimes I_2) \bigr\|_{\mathcal{Y}} \le \frac{\lambda_{\max}(t_s)}{M} \exp\Bigl(\frac{C_5' (Q_M + 1)}{M |t_s - t_-|^{1/2}} + \frac{C}{M^2 |t_s - t_-|^{5/2}}\Bigr),
$$
where $C_5'$ depends only on $\kappa, \mu, q_0$. Since $\sum_{s \in [s_1 + 1, s_a] \cup [s_b + 1, s_\ast]} \frac{1}{M |t_s - t_-|^{1/2}} \le 8$ and $\sum \frac{1}{M^2 |t_s - t_-|^{5/2}} \le \frac{C}{M} (Y h^2)^{-3/2} = C Y^{-3/2} \le C$, setting $C_5 := 8 C_5'$ and now fixing
$$
Q_M := \Bigl\lfloor \frac{\ln M}{100 (C_4 + C_5 + 1)} \Bigr\rfloor,
\qquad
A_1 := 1000 (C_4 + C_5 + 1) + 10,
\qquad
A_0 := A_1 + C_4
$$
(so $e^{(C_4 + C_5) Q_M} \le M^{1/100}$ and, for large $M$, $e^{-A_1 Q_M} \le M^{-9}$), we obtain for all $s_1 \le j \le s \le s_a$ and for all $s_b \le j \le s \le s_\ast$:
$$
\bigl\| (P_J(t_s)^{-1} \otimes I_2) \mathcal{U}^Q(s, j) (P_J(t_j) \otimes I_2) \bigr\|_{\mathcal{Y}} \le C M^{1/100} \frac{\Lambda_s}{\Lambda_j}. \tag{9.11}
$$

Define $F^Q_s := \mathcal{U}^Q(s, s_1) \Pi_{Q_M} F^{\mathrm{hom}}_{s_1}$ for $s \in \{s_1, \dots, s_\ast\}$, where $F^{\mathrm{hom}} := F^{\mathrm{hom}}[M, q]$. Then $\Pi_{Q_M} F^{\mathrm{hom}}_s - \mathcal{A}_s^Q \Pi_{Q_M} F^{\mathrm{hom}}_{s-1} = \Pi_{Q_M} \mathcal{A}_s (I - \Pi_{Q_M}) F^{\mathrm{hom}}_{s-1}$, which by Lemma 9.3(1) and $\|\mathcal{A}_s\|_{\mathcal{Y}} \le C M^{-1}$ has $\mathcal{Y}$-norm at most $C M^{-1} e^{-A_1 Q_M} \cdot M \Lambda_{s-1} \le C M^{-8} \Lambda_s$. By Duhamel and Lemma 9.3(2), together with $\|(I - \Pi_{Q_M}) F^{\mathrm{hom}}_s\|_{\mathcal{Y}} \le C M^{-8} \Lambda_s$, we get
$$
\|F^{\mathrm{hom}}_s - F^Q_s\|_{\mathcal{Y}} \le C M^{-5} \Lambda_s \qquad (s_1 \le s \le s_\ast). \tag{9.12}
$$

*Step 3: Transport functions and WKB on $[s_1, s_a]$.* Decompose $F^{\mathrm{hom}}_{s_1}$ in the $P_J(t_{s_1})$ basis (using $v_+(t_{s_1}) = c_J q_+(t_{s_1})$ and Proposition 6.5 with $A_0$):
$$
F^{\mathrm{hom}}_{s_1} = \Lambda_{s_1} \Bigl( c_J q_+(t_{s_1}) \otimes \begin{pmatrix} \phi_+ \\ (-1)^{s_1} \phi_- \end{pmatrix} + q_-(t_{s_1}) \otimes \psi_{\mathrm{in}} \Bigr),
$$
with $\phi_-(\eta) = -i \phi_+(\eta + \pi)$, $\|\phi_+ - f_+^{\mathrm{lead}}(t_{s_1})\|_{\mathcal{Y}_{A_0}} \le C S_0^{-1}$, and $\|\psi_{\mathrm{in}}\|_{\mathcal{Y}_{A_0}} \le C S_0^{-1}$. Define $\widetilde{\Phi} \in \mathcal{Y}_{A_0}$ by $\widetilde{\Phi}(\eta) := \exp\bigl(-g_1(z(t_{s_1}), \eta - \alpha_1) + \frac{\delta_q}{2}\ln(1 - z(t_{s_1})^2)\bigr) \phi_+(\eta - \alpha_1)$ with $\alpha_1 := \sqrt{3}\ln\frac{M \kappa z(t_{s_1})}{\mu}$, so $\|\widetilde{\Phi} - \Phi_0\|_{\mathcal{Y}_{A_0}} \le C S_0^{-1}$ and $\|\widetilde{\Phi}\|_{\mathcal{Y}_{A_0}} \le C$.

For $t \in [t_0/2, t_-]$, write $z(t) = \frac{2\mu t}{\kappa + R(t)} \in [z(t_0/2), z_0]$ with $z_0 := \sqrt{\frac{1 - \nu_0}{1 + \nu_0}} < 1$. For $t \in [t_-, \frac{1}{2}]$ and $\sigma \in \{+, -\}$, write $z_\sigma(t) := \frac{2\mu t}{\kappa + i \sigma S(t)}$ (so $z_\sigma(t_-) = z_0$ and $z_\sigma(\frac{1}{2}) = e^{-i \sigma \phi_0}$). Observe that on $[t_-, \frac{1}{2}]$, $|z_\sigma(t)|^2 = \frac{4\mu^2 t^2}{\kappa^2 + S(t)^2} = \frac{t}{1 - t} \le 1$, $\operatorname{Re} z_\sigma(t) = \frac{\kappa}{2\mu(1 - t)} \ge \frac{r_0}{2} > 0$, $|\arg z_\sigma(t)| = \arctan(S(t)/\kappa) \le \phi_0 < \frac{\pi}{2}$, and $|z_\sigma(t) - 1|^2 = 1 + \frac{t}{1 - t} - \frac{r_0}{1 - t} = \frac{1 - r_0}{1 - t} \ge 1 - r_0 > 0$. Thus $z([t_0/2, t_-]) \cup z_+([t_-, \frac{1}{2}]) \cup z_-([t_-, \frac{1}{2}])$ is a compact subset of $\mathcal{D} \cap \{\operatorname{Re} z > 0\}$. Moreover, by (6.2) and (6.4), $|z'(t)| = \frac{\mu |1 - z^2|}{|R(t)|} \le C |t - t_-|^{-1/2}$ and $|z''(t)| \le C |t - t_-|^{-3/2}$ on $[t_0/2, t_-)$ (and identically for $z_\sigma$ on $(t_-, \frac{1}{2}]$ with $S(t)$ in place of $R(t)$).

Define $f_\tau(t, \eta)$ on $[t_0/2, t_-]$ by (6.6) with $z = z(t)$, $\delta = \delta_q$, scale parameter $M\kappa/\mu$ in place of $c_0$, and $\Psi = \widetilde{\Phi}$ for $\tau = +$, and $f_-(t, \eta) := -i f_+(t, \eta + \pi)$. Similarly, for $\sigma \in \{+, -\}$ and $t \in [t_-, \frac{1}{2}]$, define $f_{\sigma, +}(t, \eta)$ by (6.6) with $z = z_\sigma(t)$, scale parameter $M\kappa/\mu$, and $\Psi = \widetilde{\Phi}$, and $f_{\sigma, -}(t, \eta) := -i f_{\sigma, +}(t, \eta + \pi)$. Since $\widetilde{\Phi} \in \mathcal{Y}_{A_0} \subset \mathcal{Y}_{A_1}$, $|\operatorname{Im}(\sqrt{3}\ln z_\sigma(t))| \le \sqrt{3}\phi_0 < \sigma_0 < 3$ (so shifting maps $\mathcal{Y}_{A_1}$ into $\mathcal{Y}_{A_1 - 3}$), and $(1 + |\xi|)^3 \le e^{3|\xi|}$ (so $\mathcal{Y}_{A_1 - 3} \hookrightarrow \mathcal{Y}_{A_1 - 6, 3}$), all of $f_\tau(t)$ and $f_{\sigma, \tau}(t)$ satisfy, uniformly in $M$ and $t \in [t_0/2, \frac{1}{2}] \setminus \{t_-\}$ (on their respective domains),
$$
\|f(t)\|_{\mathcal{Y}_{A_1 - 6, 3}} \le C,
\qquad
\|\partial_t f(t)\|_{H^2} \le \frac{C}{|t - t_-|^{1/2}},
\qquad
\|\partial_t^2 f(t)\|_{\mathcal{Y}} \le \frac{C}{|t - t_-|^{3/2}},
$$
(note $A_1 - 6 > 1000(C_4 + C_5 + 1)$, so $(A_1 - 6) Q_M \ge 8 \ln M$ for large $M$), and since $z_\sigma(t_-) = z(t_-)$ (so $f_{\sigma, \tau}(t_-) = f_\tau(t_-)$ by continuity) and $\int_{t_{s_a}}^{t_{s_b}} |t - t_-|^{-1/2} \, dt \le C (Y h^2)^{1/2} = C M^{-3/10}$,
$$
\|f_{\sigma, \tau}(t_{s_b}) - f_\tau(t_{s_a})\|_{\mathcal{Y}} \le C M^{-3/10}. \tag{9.13}
$$

On $I_{\mathrm{out}}$, define $\Lambda_J(t) := \operatorname{diag}(\lambda_+(t), \lambda_-(t)) \otimes \sigma_3$ and $\mathcal{B}_J(t)$ by (6.9) with $P_J$ in place of $P$. By the same resolvent identity as in Lemma 6.4 (with $A = 0$, $s \ge \frac{1}{2} t_0 M$, and $\|P_J(t_s)^{-1}\| \|P_J(t_{s-1})\| \le C |t_s - t_-|^{-1/2}$), for any consecutive $s - 1, s$ in $[s_1, s_a]$ or $[s_b, s_\ast]$,
$$
(P_J(t_s)^{-1} \otimes I_2) \mathcal{A}_s (P_J(t_{s-1}) \otimes I_2) = \frac{1}{M} \Bigl(\Lambda_J(t_s) + \frac{1}{M} \mathcal{B}_J(t_s)\Bigr) + \mathcal{E}_s^J,
\qquad
\|\mathcal{E}_s^J\|_{H^2 \to \mathcal{Y}} \le \frac{C}{M^3 |t_s - t_-|^2}. \tag{9.14}
$$
(The cross-term from $\frac{1}{M} P_J^{-1} D^{-1} \mathcal{V} P_J$ and $\frac{1}{M} P_J^{-1} P_J'$ is $O(M^{-3} |t_s - t_-|^{-3/2}) \le O(M^{-3} |t_s - t_-|^{-2})$.) Also, by (9.9) and Lemma 6.1 (since $q_\sigma(t)$ is a nonzero multiple of $w(z_\sigma(t))$ on $(t_-, \frac{1}{2}]$, and $q_+(t)$ is a multiple of $w(z(t))$ on $(0, t_-)$), the diagonal entry $\mathcal{B}_{J; (j, \tau), (j, \tau)}(t)$ equals $\tau \lambda_j(t) \mathcal{L}_{j, \tau}(t)$, where $\partial_t f_\tau = \mathcal{L}_{+, \tau} f_\tau$ on $(0, t_-)$ and $\partial_t f_{\sigma, \tau} = \mathcal{L}_{\sigma, \tau} f_{\sigma, \tau}$ on $(t_-, \frac{1}{2}]$. For off-diagonal entries $a = (j', \tau') \neq b = (j, \tau)$, we have:
- if $j' \neq j$ and $\tau' = \tau$: $\|\mathcal{B}_{J; ab}\|_{H^{r+1} \to H^r} \le C |t - t_-|^{-1}$ and $\|\partial_t \mathcal{B}_{J; ab}\|_{H^1 \to \mathcal{Y}} \le C |t - t_-|^{-2}$;
- if $\tau' = -\tau$ (so $P_J^{-1} P_J'$ and $D_\eta$ do not contribute): $\|\mathcal{B}_{J; ab}\|_{H^r \to H^r} \le C |t - t_-|^{-1/2}$ and $\|\partial_t \mathcal{B}_{J; ab}\|_{\mathcal{Y}} \le C |t - t_-|^{-3/2}$.

(Here $\partial_t (P_J^{-1} D^{-1} \mathcal{V} P_J) = [P_J^{-1} D^{-1} \mathcal{V} P_J, P_J^{-1} P_J'] + P_J^{-1} (D^{-1})' \mathcal{V} P_J$ has norm $O(|t - t_-|^{-3/2})$, and $|\lambda_\pm'(t)| \le C |t - t_-|^{-1/2}$; also $\|\mathcal{B}_{J; ab}\|_{\mathcal{Y}_{A_1 - 6, 1} \to \mathcal{Y}_{A_1 - 6}}$ obeys the same $|t - t_-|$-bounds as on $H^1 \to \mathcal{Y}$.)

Now propagate on $[s_1, s_a]$. First, for the $q_-$ initial piece $X_{s_1} := \Lambda_{s_1} q_-(t_{s_1}) \otimes \psi_{\mathrm{in}}$, set $X_s := \Lambda_{s_1} (\prod_{\ell = s_1 + 1}^s \frac{\lambda_-(t_\ell)}{M}) q_-(t_s) \otimes \sigma_3^{s - s_1} \psi_{\mathrm{in}}$. On $[t_0/2, \frac{3}{4} t_-]$, $\lambda_-(t)/\lambda_+(t) \le \vartheta_1 < 1$, so $\beta_s := \prod_{\ell = s_1 + 1}^s \frac{\lambda_-(t_\ell)}{\lambda_+(t_\ell)}$ satisfies $\beta_s \le \vartheta_1^{s - s_1}$ for $s \le \lfloor \frac{3}{4} t_- M \rfloor$ and $\beta_s \le e^{-c' M}$ for $s \ge \lfloor \frac{3}{4} t_- M \rfloor$ (for large $M$). By (9.14), $\|(P_J(t_s)^{-1} \otimes I_2)(X_s - \mathcal{A}_s X_{s-1})\|_{\mathcal{Y}} \le \frac{C}{M |t_s - t_-|} \beta_{s-1} \Lambda_s$ (for $s > \lfloor \frac{3}{4} t_- M \rfloor$, $|t_s - t_-|^{-1} \le C M^{2/3}$ is absorbed by $\beta_{s-1} \le e^{-c' M}$), and since $\|P_J(t_s)^{-1}\| \|P_J(t_{s-1})\| \le C M^{1/3}$ and $\|\psi_{\mathrm{in}}\|_{\mathcal{Y}_{A_1}} \le C$, $\|(P_J(t_s)^{-1} \otimes I_2) \Pi_{Q_M} \mathcal{A}_s (I - \Pi_{Q_M}) X_{s-1}\|_{\mathcal{Y}} \le C M^{1/3} e^{-A_1 Q_M} \Lambda_s \le C M^{-8} \Lambda_s$. By Duhamel and (9.11), we get $\|(P_J(t_{s_a})^{-1} \otimes I_2) \mathcal{U}^Q(s_a, s_1) \Pi_{Q_M} X_{s_1}\|_{\mathcal{Y}} \le C M^{-1 + 1/100} \Lambda_{s_a}$.

Second, for the $q_+$ piece, set $c^{(0)}_{s, (+, \tau)} := c_J \Lambda_s \tau^s f_\tau(t_s)$, $c^{(0)}_{s, (-, \tau)} := 0$, and $c^{(1)}_{s, a} := \frac{1}{M} \sum_{b \in \{(+,+), (+,-)\} \setminus \{a\}} Q_{ab}(t_s) c^{(0)}_{s, b}$ with $Q_{ab}(t) := (\mu_b(t) - \mu_a(t))^{-1} \mathcal{B}_{J; ab}(t)$, and $W_s := (P_J(t_s) \otimes I_2)(c^{(0)}_s + c^{(1)}_s)$. On $[t_{s_1}, t_{s_a}]$, since $\lambda_+ > \lambda_- > 0$, we have $|\mu_b - \mu_a| \ge c_1' |t - t_-|^{1/2}$ for $a = (-, \tau)$ and $|\mu_b - \mu_a| \ge \lambda_+ \ge c_2'$ for $\tau' = -\tau$. Hence $\|Q_{ab}\|_{H^{r+1} \to H^r} \le C |t - t_-|^{-3/2}$ and $\|\partial_t Q_{ab}\|_{H^1 \to \mathcal{Y}} \le C |t - t_-|^{-5/2}$ for all such pairs. Repeating the exact residual calculation of Proposition 6.5 using (9.14) gives
$$
\|(P_J(t_s)^{-1} \otimes I_2)(W_s - \mathcal{A}_s W_{s-1})\|_{\mathcal{Y}} \le \frac{C}{M^2 |t_s - t_-|^{5/2}} \Lambda_s \qquad (s_1 < s \le s_a),
$$
and $\|c^{(1)}_s\|_{\mathcal{Y}_{A_1 - 6}} \le C Y^{-3/2} \Lambda_s = C M^{-1/10} \Lambda_s$ (in particular $\|c^{(1)}_s\|_{\mathcal{Y}} \le C M^{-1/10} \Lambda_s$). Also, since $\|P_J(t_s)^{-1}\| \|P_J(t_{s-1})\| \le C M^{1/3}$, $\|(P_J(t_s)^{-1} \otimes I_2) \Pi_{Q_M} \mathcal{A}_s (I - \Pi_{Q_M}) W_{s-1}\|_{\mathcal{Y}} \le C M^{1/3} e^{-(A_1 - 6) Q_M} \Lambda_s \le C M^{-7} \Lambda_s$. Since $\sum_{s = s_1 + 1}^{s_a} \frac{1}{M^2 |t_s - t_-|^{5/2}} \le C Y^{-3/2} = C M^{-1/10}$, Duhamel and (9.11) yield
$$
\Bigl\| (P_J(t_{s_a})^{-1} \otimes I_2) F^Q_{s_a} - \begin{pmatrix} 1 \\ 0 \end{pmatrix} \otimes c_J \Lambda_{s_a} \begin{pmatrix} \Pi_{Q_M} f_+(t_{s_a}) \\ (-1)^{s_a} \Pi_{Q_M} f_-(t_{s_a}) \end{pmatrix} \Bigr\|_{\mathcal{Y}} \le C M^{-9/100} \Lambda_{s_a}. \tag{9.15}
$$

*Step 4: The Airy turning-point window $[s_a, s_b]$.* Write $x_a := -y_{s_a}$ and $x_b := y_{s_b}$; for large $M$, $\frac{1}{2} c_0 Y \le x_a, x_b \le 2 c_0 Y$ (in particular $x_a, x_b \ge 1$). For $s \in \{s_a, \dots, s_b\}$, define the rescaled vector
$$
v_s := \Bigl(\prod_{j = s_a + 1}^{s} \frac{\lambda_\ast(t_j)}{M}\Bigr)^{-1} (J_M^{-1} \otimes \sigma_3^{s - s_a}) F^Q_s \in \mathcal{Y}^{(Q_M)} \otimes \mathbb{C}^4.
$$
On $\mathcal{Y}^{(Q_M)}$, since $\|D_\eta\| \le \sqrt{3} Q_M \le C \ln M$, we have $\|\mathcal{V} - \Sigma_s\|_{\mathcal{Y}^{(Q_M)} \to \mathcal{Y}} \le C \ln M$, so $\widetilde{M}_0(s)^{-1} = (M D(t_s) \otimes I_2)^{-1} + O_{\mathcal{Y}^{(Q_M)} \to \mathcal{Y}}(M^{-2} \ln M)$ (and $\Pi_{Q_M}$ fixes $(M D(t_s) \otimes I_2)^{-1} (-M_+) F^Q_{s-1}$ while projecting the remainder back into $\mathcal{Y}^{(Q_M)} \otimes \mathbb{C}^4$). Since $\|J_M\| \|J_M^{-1}\| \le C h^{-1}$ and $M^{-1} = h^3$, combining with (9.10) gives $v_s = (\Phi_{\mathrm{Ai}}(y_s, y_{s-1}) \otimes I_2 + \Delta_s) v_{s-1}$, where
$$
\|\Delta_s\|_{\mathcal{Y}^{(Q_M)}} \le C \bigl(Y^2 h^2 + h^2 \ln M\bigr) \le C' Y^2 h^2 \qquad (s_a < s \le s_b).
$$
(Indeed, for $A(y) = \begin{pmatrix} 0 & 1 \\ -y & 0 \end{pmatrix}$ we have $\|A(y)\| \le C Y$ on $[y_{s-1}, y_s]$ of length $c_0 h$, so $\|\Phi_{\mathrm{Ai}}(y, y_{s-1}) - I_2\| \le C Y h$ and $\|\Phi_{\mathrm{Ai}}(y_s, y_{s-1}) - I_2 - c_0 h A(y_s)\| \le C Y^2 h^2$.)

Put $v_s^0 := (\Phi_{\mathrm{Ai}}(y_s, y_{s_a}) \otimes I_2) v_{s_a}$. By Duhamel, $v_s - v_s^0 = \sum_{j = s_a + 1}^s (\Phi_{\mathrm{Ai}}(y_s, y_j) \otimes I_2) \Delta_j v_{j-1}$. Set $m_s := E_{\mathrm{Ai}}(y_s)^{-1} \|(D_{y_s} \otimes I_2) v_s\|_{\mathcal{Y}}$. Since $\|D_{y_j}\| \|D_{y_{j-1}}^{-1}\| \le C Y^{1/2}$ and $E_{\mathrm{Ai}}(y_{j-1}) \le E_{\mathrm{Ai}}(y_j)$, Lemma 9.1(1) yields
$$
E_{\mathrm{Ai}}(y_s)^{-1} \|(D_{y_s} \otimes I_2)(v_s - v_s^0)\|_{\mathcal{Y}} \le C_6 Y^{5/2} h^2 \sum_{j = s_a + 1}^{s} m_{j-1} \qquad (s_a \le s \le s_b),
$$
and $E_{\mathrm{Ai}}(y_s)^{-1} \|(D_{y_s} \otimes I_2) v_s^0\|_{\mathcal{Y}} \le C_{\mathrm{Ai}} m_{s_a}$. Since $s_b - s_a \le 2 Y h^{-1}$ and $Y^{5/2} h^2 \cdot Y h^{-1} = Y^{7/2} h = M^{7/30 - 1/3} = M^{-1/10}$, for large $M$ we have $C_6 Y^{5/2} h^2 (s_b - s_a) \le \frac{1}{2}$, so $\max_{s_a \le s \le s_b} m_s \le 2 C_{\mathrm{Ai}} m_{s_a}$ and hence (since $E_{\mathrm{Ai}}(y_{s_b}) = 1$ and $E_{\mathrm{Ai}}(y_{s_a}) = e^{-\frac{2}{3} x_a^{3/2}}$)
$$
\|(D_{x_b} \otimes I_2)(v_{s_b} - v_{s_b}^0)\|_{\mathcal{Y}} \le C M^{-1/10} e^{\frac{2}{3} x_a^{3/2}} \|(D_{-x_a} \otimes I_2) v_{s_a}\|_{\mathcal{Y}}. \tag{9.16}
$$

Now match the bases at $s_a$ and $s_b$. Since $t_- - t_{s_a} = \frac{x_a}{c_0} h^2$, $t_+ - t_{s_a} = \nu_0 (1 + O(Y h^2))$, and $(c_0 \nu_0)^{-1/2} = \gamma_0$, we have $\rho(t_{s_a}) = (\gamma_0 h)^{1/2} x_a^{1/4} (1 + O(Y h^2))$. Thus
$$
(\gamma_0 h)^{1/2} J_M^{-1} P_J(t_{s_a}) = \begin{pmatrix} x_a^{-1/4} (1 + O(Y h^2)) & x_a^{-1/4} (1 + O(Y h^2)) \\ x_a^{1/4} (1 + O(Y h^2)) & -x_a^{1/4} (1 + O(Y h^2)) \end{pmatrix},
$$
so $\|(\gamma_0 h)^{1/2} D_{-x_a} J_M^{-1} P_J(t_{s_a})\| \le C$. Similarly, $\rho(t_{s_b}) = (\gamma_0 h)^{1/2} x_b^{1/4} (1 + O(Y h^2))$, so
$$
(\gamma_0 h)^{-1/2} P_J(t_{s_b})^{-1} J_M = \frac{1}{2} \begin{pmatrix} x_b^{1/4} (1 + O(Y h^2)) & -i x_b^{-1/4} (1 + O(Y h^2)) \\ x_b^{1/4} (1 + O(Y h^2)) & i x_b^{-1/4} (1 + O(Y h^2)) \end{pmatrix},
$$
which satisfies $\|(\gamma_0 h)^{-1/2} P_J(t_{s_b})^{-1} J_M D_{x_b}^{-1}\| \le C$ and maps $(x_b^{-1/4}, i x_b^{1/4})^T$ to $(1, 0)^T + O(Y h^2)$ and $(x_b^{-1/4}, -i x_b^{1/4})^T$ to $(0, 1)^T + O(Y h^2)$. Define the positive scalar (independent of $q$)
$$
\widetilde{\Lambda}_{s_b} := \Lambda_{s_a} \Bigl(\prod_{j = s_a + 1}^{s_b} \frac{\lambda_\ast(t_j)}{M}\Bigr) e^{\frac{2}{3} x_a^{3/2}},
\qquad
\widetilde{\Lambda}_s := \widetilde{\Lambda}_{s_b} \frac{\Lambda_s}{\Lambda_{s_b}} \quad (s_b \le s \le s_\ast).
$$
Let us check $\widetilde{\Lambda}_{s_b} \asymp \Lambda_{s_b}$: for $s \in \{s_a + 1, \dots, s_-\}$, writing $\tau_s := t_- - t_s \ge 0$ and $u_s := \ln(\lambda_+(t_s)/\lambda_\ast(t_s)) \ge 0$, we have $\sinh u_s = \frac{\lambda_+ - \lambda_-}{2\lambda_\ast} = \frac{\sqrt{(t_+ - t_s)\tau_s}}{\nu_0 \sqrt{t_s(1 - t_s)}} = \sqrt{a_3 \tau_s} (1 + O(\tau_s))$, so $u_s = \sqrt{a_3 \tau_s} + O(\tau_s^{3/2}) = c_0 h \sqrt{-y_s} + O(Y^{3/2} h^3)$. Since $y \mapsto \sqrt{-y}$ is decreasing on $[-x_a, 0]$ and $0 \le -y_{s_-} < c_0 h$, summing over $s = s_a + 1, \dots, s_-$ gives $\sum u_s = \int_{-x_a}^0 \sqrt{-y} \, dy + O(Y^{1/2} h + Y^{5/2} h^2) = \frac{2}{3} x_a^{3/2} + o(1)$. Hence $\frac{1}{2} \Lambda_s \le \widetilde{\Lambda}_s \le 2 \Lambda_s$ for all $s_b \le s \le s_\ast$ and large $M$.

Combining (9.15), (9.16), Lemma 9.1(2) (with $x_a^{-3/2} + x_b^{-3/2} \le C M^{-1/10}$), $Y h^2 = M^{-3/5}$, and (9.13) (and noting that the factors $(\gamma_0 h)^{\pm 1/2}$ cancel and $\sigma_3^{s_b - s_a}$ turns $(-1)^{s_a}$ into $(-1)^{s_b}$), and setting $\psi_b := \frac{2}{3} x_b^{3/2} - \frac{\pi}{4}$, we obtain
$$
\Bigl\| (P_J(t_{s_b})^{-1} \otimes I_2) F^Q_{s_b} - c^{(0), Q}_{s_b} \Bigr\|_{\mathcal{Y}} \le C M^{-9/100} \widetilde{\Lambda}_{s_b}, \tag{9.17}
$$
where for $s \in \{s_b, \dots, s_\ast\}$ we define $c^{(0)}_s \in \mathcal{Y}_{A_1 - 6, 3} \otimes \mathbb{C}^4$ (and $c^{(0), Q}_s := \Pi_{Q_M} c^{(0)}_s$) by
$$
c^{(0)}_{s, (\sigma, \tau)} := c_J \widetilde{\Lambda}_s \, \tau^s \, e^{i \sigma \psi_b} \Bigl(\prod_{\ell = s_b + 1}^{s} e^{i \sigma \vartheta(t_\ell)}\Bigr) f_{\sigma, \tau}(t_s) \qquad (\sigma, \tau \in \{+, -\}).
$$

*Step 5: WKB on $[s_b, s_\ast]$.* Put $s_c := s_\ast - \lfloor M^{1/2} \rfloor$. On $[t_{s_b}, \frac{1}{2}]$, for $a = (\sigma', \tau') \neq b = (\sigma, \tau)$, examine $|\mu_b(t) - \mu_a(t)|$:
- if $\sigma' = -\sigma, \tau' = \tau$: $|\mu_b - \mu_a| = 2 \lambda_\ast(t) \sin \vartheta(t) = \frac{S(t)}{t(1-t)} \ge c_1' (t - t_-)^{1/2}$, so $Q_{ab} := (\mu_b - \mu_a)^{-1} \mathcal{B}_{J; ab}$ obeys $\|Q_{ab}\|_{H^{r+1} \to H^r} \le C (t - t_-)^{-3/2}$ and $\|\partial_t Q_{ab}\|_{H^1 \to \mathcal{Y}} \le C (t - t_-)^{-5/2}$;
- if $\sigma' = \sigma, \tau' = -\tau$: $|\mu_b - \mu_a| = 2 \lambda_\ast(t) \ge 4\mu \nu_0$, so $\|Q_{ab}\|_{H^r \to H^r} \le C (t - t_-)^{-1/2}$ and $\|\partial_t Q_{ab}\|_{\mathcal{Y}} \le C (t - t_-)^{-3/2}$;
- if $\sigma' = -\sigma, \tau' = -\tau$: $|\mu_b - \mu_a| = |\lambda_+(t) + \lambda_-(t)| = \frac{\kappa(1 - 2t)}{t(1 - t)} \ge 4\kappa (1 - 2t)$. Since $(t - t_-) + \frac{1}{2}(1 - 2t) = \frac{\nu_0}{2} > 0$, on $[t_{s_b}, t_{s_c}]$ we have $\|Q_{ab}\|_{H^r \to H^r} \le C \bigl((t - t_-)^{-1/2} + (1 - 2t)^{-1}\bigr)$ and $\|\partial_t Q_{ab}\|_{\mathcal{Y}} \le C \bigl((t - t_-)^{-3/2} + (1 - 2t)^{-2}\bigr)$.

For $s \in \{s_b, \dots, s_\ast\}$, define $c^{(1)}_{s, a} := \frac{1}{M} \sum_{b \neq a} \chi_{ab}(s) Q_{ab}(t_s) c^{(0)}_{s, b}$, where $\chi_{ab}(s) := 0$ if $a = (-\sigma, -\tau)$, $b = (\sigma, \tau)$, and $s > s_c$, and $\chi_{ab}(s) := 1$ otherwise. Set $W_s := (P_J(t_s) \otimes I_2)(c^{(0)}_s + c^{(1)}_s)$. Then:
- for $s_b < s \le s_c$, by (9.14) and the same calculation as in Proposition 6.5 (noting $|\mu_b(t_s)| = \lambda_\ast(t_s) = \lambda_{\max}(t_s)$ for all $b$), $\|(P_J(t_s)^{-1} \otimes I_2)(W_s - \mathcal{A}_s W_{s-1})\|_{\mathcal{Y}} \le \frac{C}{M^2} \bigl((t_s - t_-)^{-5/2} + (1 - 2 t_s)^{-2}\bigr) \widetilde{\Lambda}_s$;
- at $s = s_c + 1$ (noting $1 - 2 t_{s_c} \ge \frac{2\lfloor M^{1/2} \rfloor}{M} \ge M^{-1/2}$ for large $M$), dropping the $(-\sigma, -\tau)$ corrector adds a single term of size $O(\frac{1}{M(1 - 2 t_{s_c})}) \widetilde{\Lambda}_{s_c + 1} = O(M^{-1/2}) \widetilde{\Lambda}_{s_c + 1}$;
- for $s_c + 1 \le s \le s_\ast$, the uncancelled $(-\sigma, -\tau)$ coupling gives $O(M^{-1}) \widetilde{\Lambda}_s$ per step (over $\lfloor M^{1/2} \rfloor$ steps, summing to $O(M^{-1/2})$), while all other terms are $O(M^{-3/2}) \widetilde{\Lambda}_s$.

Also $\sum_{s = s_b + 1}^{s_c} \frac{1}{M^2} \bigl((t_s - t_-)^{-5/2} + (1 - 2 t_s)^{-2}\bigr) \le C (Y^{-3/2} + M^{-1/2}) \le C' M^{-1/10}$, $\|c^{(1)}_s\|_{\mathcal{Y}_{A_1 - 6}} \le C \widetilde{\Lambda}_s$ for all $s \in [s_b, s_\ast]$, $\|c^{(1)}_{s_b}\|_{\mathcal{Y}} \le C M^{-1/10} \widetilde{\Lambda}_{s_b}$, $\|c^{(1)}_s\|_{\mathcal{Y}} \le C M^{-1} \widetilde{\Lambda}_s$ for $s \in \{s_\ast - 1, s_\ast\}$ (as $s_c < s_\ast - 1$ for large $M$), $\|(I - \Pi_{Q_M}) c^{(0)}_s\|_{\mathcal{Y}} \le C M^{-8} \widetilde{\Lambda}_s$, and the truncation residual $\|(P_J(t_s)^{-1} \otimes I_2) \Pi_{Q_M} \mathcal{A}_s (I - \Pi_{Q_M}) W_{s-1}\|_{\mathcal{Y}}$ is at most $C M^{1/3} e^{-(A_1 - 6) Q_M} \widetilde{\Lambda}_s \le C M^{-7} \widetilde{\Lambda}_s$. Applying Duhamel, (9.11), (9.17), and (9.12) (noting $\|P_J(t_s)\| \le C$ for $s \in \{s_\ast - 1, s_\ast\}$ and $M^{1/100} \cdot M^{-9/100} = M^{-2/25}$), and replacing $t_s$ by $\frac{1}{2}$ (error $O(M^{-1})$) and $\widetilde{\Phi}$ by $\Phi_0$ (error $O(S_0^{-1})$, since $\|\widetilde{\Phi}(\cdot + \zeta) - \Phi_0(\cdot + \zeta)\|_{\mathcal{Y}} \le \|\widetilde{\Phi} - \Phi_0\|_{\mathcal{Y}_{A_0}} \le C S_0^{-1}$ for $|\operatorname{Im}\zeta| \le \sqrt{3}\phi_0 < A_0$), we obtain for $s \in \{s_\ast - 1, s_\ast\}$:
$$
F^{\mathrm{hom}}_{s, +}(\eta) = c_J \widetilde{\Lambda}_s \sum_{\sigma \in \{+, -\}} e^{i \sigma \psi_b} \Bigl(\prod_{\ell = s_b + 1}^{s} e^{i \sigma \vartheta(t_\ell)}\Bigr) f^{\mathrm{lead}}_{\sigma, q}(\eta) \, q_\sigma(\tfrac{1}{2}) + O_{\mathcal{Y}}\Bigl(\bigl(S_0^{-1} + M^{-2/25}\bigr) \widetilde{\Lambda}_s\Bigr), \tag{9.18}
$$
where $f^{\mathrm{lead}}_{\sigma, q}(\eta) := \exp\bigl(g_1(z_\sigma, \eta) - \frac{\delta_q}{2} \ln(1 - z_\sigma^2)\bigr) \Phi_0(\eta - i \sigma \sqrt{3} \phi_0 + \theta_M)$, with $z_\sigma := e^{-i \sigma \phi_0}$ and $\theta_M := \sqrt{3}\ln(M \kappa / \mu)$.

*Step 6: Midpoint Wronskian and conclusion.* Set $m_\ast := M - s_\ast - 1 \in \{s_\ast - 1, s_\ast\}$, $F := F^{\mathrm{hom}}[M, q_0]$, and $F' := F^{\mathrm{hom}}[M, -q_0]$. Since $\lambda_{\max}(t) \ge 2\mu \nu_0$, we have $\widetilde{\Lambda}_s \ge \frac{1}{2} (2\mu \nu_0 / M)^s \ge \exp(-\frac{1}{2} M \ln M - C M)$ for $s \in \{m_\ast, s_\ast\}$. As in Step 3 of Proposition 7.1, by (4.10), (4.7), (4.4), (4.6), and the parity relation $F'_{m_\ast, -}(-\eta) = -i (-1)^{m_\ast} F'_{m_\ast, +}(-\eta + \pi)$,
$$
\mathcal{W}_{s_\ast}(M, q_0) = 2 i c_2 \omega_0 (-1)^{m_\ast} \int_0^{2\pi} e^{i q_0 \eta} \bigl(J_b F'_{m_\ast, +}(-\eta + \pi)\bigr)^T E_+ F_{s_\ast, +}(\eta) \, \frac{d\eta}{2\pi} + O\bigl(M^{-2} \widetilde{\Lambda}_{s_\ast} \widetilde{\Lambda}_{m_\ast}\bigr).
$$
At $t = \frac{1}{2}$, $\rho(\frac{1}{2}) = 1$, so $q_\sigma(\frac{1}{2}) = J_0 (1, i \sigma)^T$. By (9.7), $(J_b q_{\sigma'}(\frac{1}{2}))^T E_+ q_\sigma(\frac{1}{2}) = 2i \mu \nu_0^2 (1 - \sigma \sigma')$, which vanishes for $\sigma' = \sigma$ and equals $4i \mu \nu_0^2$ for $\sigma' = -\sigma$. Substituting (9.18), for each $\sigma \in \{+, -\}$ (with $\sigma' = -\sigma$):
- the Airy phases cancel: $e^{i \sigma \psi_b} e^{-i \sigma \psi_b} = 1$;
- the WKB phase factor $(-1)^{m_\ast} \exp\bigl(i \sigma (\sum_{\ell = s_b + 1}^{s_\ast} \vartheta(t_\ell) - \sum_{\ell = s_b + 1}^{m_\ast} \vartheta(t_\ell))\bigr)$ equals $-i \sigma e^{i \sigma \pi M / 2}$: indeed, if $M = 2N$ then $s_\ast = N$, $m_\ast = N - 1$, and $\vartheta(t_N) = \vartheta(\frac{1}{2}) = \frac{\pi}{2}$, giving $(-1)^{N-1} (i \sigma) = -i \sigma (-1)^N = -i \sigma e^{i \sigma \pi M / 2}$; if $M = 2N + 1$ then $s_\ast = m_\ast = N$, giving $(-1)^N = -i \sigma (i \sigma (-1)^N) = -i \sigma e^{i \sigma \pi M / 2}$;
- since $1 - z_\sigma^2 = 1 - e^{-2i \sigma \phi_0} = 2 \sin\phi_0 \, e^{i \sigma (\frac{\pi}{2} - \phi_0)}$ with $\frac{\pi}{2} - \phi_0 \in (0, \frac{\pi}{2})$, and $\delta_{q_0} = -i\sqrt{3} q_0 = -\delta_{-q_0}$,
  $$
  -\frac{\delta_{q_0}}{2} \ln(1 - z_\sigma^2) - \frac{\delta_{-q_0}}{2} \ln(1 - z_{-\sigma}^2) = \frac{i\sqrt{3} q_0}{2} \cdot 2i \sigma \bigl(\tfrac{\pi}{2} - \phi_0\bigr) = -\sigma \sqrt{3} q_0 \bigl(\tfrac{\pi}{2} - \phi_0\bigr);
  $$
- setting $\eta_c := \eta - i \sigma \sqrt{3} \phi_0$, Lemma 9.2 gives $g_1(z_\sigma, \eta) + g_1(z_{-\sigma}, -\eta + \pi) = g_\sigma(\eta_c)$, and $e^{i q_0 \eta - \sigma \sqrt{3} q_0 (\frac{\pi}{2} - \phi_0)} = e^{i q_0 \eta_c - \sigma \sigma_0 q_0} = e^{i q_0 (\eta_c + i \sigma \sigma_0)}$. Thus
  $$
  \int_0^{2\pi} e^{i q_0 \eta} f^{\mathrm{lead}}_{-\sigma, -q_0}(-\eta + \pi) f^{\mathrm{lead}}_{\sigma, q_0}(\eta) \, \frac{d\eta}{2\pi}
  = \int_0^{2\pi} e^{i q_0 (\eta + i \sigma (\sigma_0 - \sqrt{3}\phi_0))} \mathcal{F}_\sigma(\eta - i \sigma \sqrt{3}\phi_0; \theta_M) \, \frac{d\eta}{2\pi}
  = \int_0^{2\pi} e^{i q_0 \eta} \mathcal{F}_\sigma(\eta - i \sigma \sigma_0; \theta_M) \, \frac{d\eta}{2\pi},
  $$
  where the last equality shifts the horizontal contour of the entire $2\pi$-periodic integrand by $-i \sigma (\sigma_0 - \sqrt{3}\phi_0)$ using Cauchy's theorem.

Note that $(2i c_2 \omega_0)(4i \mu \nu_0^2) c_J^2 (-i) = 2i \kappa c_2 \omega_0$ (since $c_J^2 \mu \nu_0^2 = \kappa / 4$), and for $M \equiv q_0 \pmod 2$, $e^{-i \pi M / 2} = (-1)^M e^{i \pi M / 2} = (-1)^{q_0} e^{i \pi M / 2}$. Therefore
$$
\frac{\mathcal{W}_{s_\ast}(M, q_0)}{\widetilde{\Lambda}_{s_\ast} \widetilde{\Lambda}_{m_\ast}} = 2 i \kappa c_2 \omega_0 \, e^{i \pi M / 2} \, I(q_0, \theta_M) + O\bigl(S_0^{-1} + M^{-2/25}\bigr).
$$
Along $M = M_n$, since $I(q_0, \cdot)$ is continuous and $2\pi$-periodic and $\theta_{M_n} - 2\pi k_n \to \theta_\ast$, we have $I(q_0, \theta_{M_n}) \to I(q_0, \theta_\ast) \neq 0$, while $S_0^{-1} + M_n^{-2/25} \to 0$. Since $|2i \kappa c_2 \omega_0| = \sqrt{3}\kappa > 0$ and $\widetilde{\Lambda}_{s_\ast} \widetilde{\Lambda}_{m_\ast} \ge \frac{1}{4} (2\mu \nu_0 / M_n)^{M_n - 1}$, passing to large $n$ yields $|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n)$. $\square$

---

## 10. Proof of Theorem 1.1

Let $\alpha_\star \in \mathbb{R}$ be a simple real magic parameter. By Lemma 2.2(1), $0 \in \mathcal{F}(\alpha_\star)$ and $\alpha_\star \neq 0$, and to prove $\mathcal{F}(\alpha_\star) = \{0\}$ it suffices to assume $\alpha = \alpha_\star > 0$ and derive a contradiction from the existence of $\lambda = c K \in \mathcal{F}(\alpha)$ with $c > 0$.

Set $\kappa = 2\alpha/\sqrt{3} > 0$ and $\mu = 2c/\sqrt{3} > 0$. By Lemma 2.2(2), $\ker \mathcal{H}(0, \overline{G}) \neq \{0\}$ for all $G \in \Gamma^\ast$. By Proposition 3.4 and Lemma 4.2(2), for every fixed $q_0 \in \mathbb{Z}$ and all sufficiently large $M$ with $M \equiv q_0 \pmod 2$, the midpoint Wronskian at $s_\ast = \lfloor M/2 \rfloor$ satisfies
$$
|\mathcal{W}_{s_\ast}(M, q_0)| \le \exp(-1.9 M \ln M).
$$
On the other hand, applying Proposition 7.1 (if $0 < \mu < \kappa$), Proposition 8.3 (if $\mu = \kappa$), or Proposition 9.4 (if $\mu > \kappa$) yields a fixed $q_0 \in \mathbb{Z}$, a constant $C > 0$, and a sequence $M_n \to \infty$ with $M_n \equiv q_0 \pmod 2$ such that
$$
|\mathcal{W}_{s_\ast}(M_n, q_0)| \ge \exp(-M_n \ln M_n - C M_n).
$$
For $n$ large enough that $0.9 \ln M_n > C$ (and $M_n$ exceeds the threshold in (4.5)), these two inequalities contradict each other. Hence $\mathcal{F}(\alpha_\star) = \{0\}$. $\square$

---

## 11. Relation to earlier work

Huang and Stubbs [1] showed that for a simple real magic parameter $\alpha_\star$ of the chiral model with the standard first-harmonic profiles $U$ and $V$, the nonchiral perturbation projected onto the two-dimensional zero-energy subspace (Lemma 2.1 of [1]) is invertible at some momentum $k_0$ (Proposition 2.5 of [1]), which excludes zero energy at $k_0$ for sufficiently small $|\lambda| > 0$ (Proposition 2.3 of [1]) and restricts exact zero-energy flat bands to a discrete set $\Sigma_V \subset \mathbb{R}$ with no finite accumulation point (Theorem 2.4 of [1]). They also constructed admissible nonchiral potentials $V[f](z) = f(z) p(z) \overline{p(-z)}$ (built from a component $p$ of a chiral zero mode) that preserve at least two exact zero-energy flat bands for every $\lambda \in \mathbb{R}$ (Theorem 2.2 of [1]). By Theorem 2.2, Proposition 2.3, and Proposition 2.5 of [1], the standard first-harmonic profile $V$ does not lie in this family; our proof relies on the specific first-harmonic (nearest-neighbor, three-term) structure of $U$ and $V$. (For the existence and simplicity of the first real magic angle and background on the chiral model, see the works of Watson--Luskin, Becker--Humbert--Zworski, and Becker--Zworski as cited in [1].)

In a prior Physics Commons submission on PC-90610, Titov [2] proved $\mathcal{F}(\alpha_\star) = \{0\}$ for simple real magic parameters in the interval $0.583 \le |\alpha_\star| \le 0.589$ (covering the first chiral magic angle and its negative) by complexifying $(k, \overline{k})$ to independent $(k_1, k_2) \in \mathbb{C}^2$, performing a two-center Schur reduction at $k = K$ with $k_2 = K + \overline{G}$ ($|G| \to \infty$), and certifying numerically that the fourth-order asymptotic coefficient in $\overline{G}^{-1}$ (which is affine in $\lambda^2$ after factoring out $\lambda^2$) has no positive root $\lambda^2 > 0$ on that interval. (In our exploratory calculations, that fourth-order coefficient acquires a positive root $\lambda^2/K^2 \approx 5.416$ at the second magic angle $\alpha_2 \approx 2.2212$, so a fourth-order sign check alone does not extend to all magic angles.)

What comes from earlier work and what is new here: the problem formulation and symmetries of the model follow [1], and the idea of complexifying $(k, \overline{k})$ to $(k_1, k_2)$ and applying a two-center Schur reduction as $|G| \to \infty$ (yielding a contradiction whenever a finite-order asymptotic moment of $S_{11}$ is nonzero) is adapted from [2] (here carried out at $k = 0$ with the Moore--Penrose pseudoinverse $R_0$, without a scalar gauge or deleted-mode inverse, and without copying any text or code from [2]). Everything handling the case where all asymptotic moments vanish---the symmetric $J$-step factorial-weight bound giving $|S_{12}(G)| \le \exp(-\frac{4}{\sqrt{3}}(1 - \varepsilon)|G|\ln|G|)$ (Proposition 3.4(2)), the gauged zigzag $(s, \eta)$ slicing, reflection-duality, midpoint Wronskian, and backward Riccati reduction (Section 4), the chiral-mode tail and its nonvanishing (Proposition 5.1), the rational parametrization $z(t)$ and transport function $g_1$ (Section 6), and the discrete WKB, rank-one/bilateral-Gamma, and Airy/Mellin lower bounds across all three regimes $0 < \mu < \kappa$, $\mu = \kappa$, and $\mu > \kappa$ (Sections 7--9)---is new, and resolves Theorem 1.1 for every simple real magic $\alpha_\star \in \mathbb{R}$ and every $\lambda \in \mathbb{R}$.

## References

1. Zhen Huang and Kevin D. Stubbs, *Exactly flat bands beyond the chiral limit in Bistritzer--MacDonald Hamiltonians*, arXiv:2608.31147v1 (2026), https://arxiv.org/abs/2608.31147v1.
2. DTitovAI (Denis Titov), *[PC-90610] Solution: No zero-energy flat-band return at the first chiral magic angle for any nonzero real tunnelling strength*, Physics Commons issue #5245 (2026-12-22, accepted 2026-12-23), https://github.com/OpenRSI-Foundation/physics-commons/issues/5245; proof at https://github.com/DTitovAI/physics-commons-research/blob/0abf911ff8dd5b3d150b431ea80c94749195635f/pc-90610-first-angle/proof.md.
