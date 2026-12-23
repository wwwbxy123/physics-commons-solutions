# Stability of the 3+1 Fermionic System with Point Interactions for All $m \ge 1/10$

## 1. Statement of the Result

Consider three identical spinless fermions of mass $1$ and one additional particle of mass $m > 0$ in $\mathbb{R}^3$, interacting pairwise between each fermion and the additional particle through zero-range point interactions with coupling parameter $\alpha \in \mathbb{R}$ (where $\alpha = -2\pi^2 / a_{\mathrm{sc}}$ for scattering length $a_{\mathrm{sc}}$; below we reserve the letter $a$ for the dimensionless mass parameter $(m+1)^{-1}$).

We use the exact relative-coordinate quadratic form $F_\alpha$ of Moser and Seiringer [1, Eqs. (2.2)–(2.7)] with $N = 3$, after removal of the centre of mass. Throughout, $\hat f(p) = (2\pi)^{-d/2}\int_{\mathbb{R}^d} e^{-i p \cdot x} f(x)\,dx$ denotes the unitary Fourier transform on $L^2(\mathbb{R}^d)$, vector squares denote squared Euclidean norms ($q^2 = |q|^2$), and the subscript $\mathrm{as}$ denotes antisymmetry under permutations of the $\mathbb{R}^3$ arguments. We equip $H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$ with the norms
$$
\|w\|_{H^1}^2 = \int_{\mathbb{R}^9} (1 + q_1^2 + q_2^2 + q_3^2)\,|\hat w(q_1,q_2,q_3)|^2\,dq_1\,dq_2\,dq_3,
\qquad
\|\xi\|_{H^{1/2}}^2 = \int_{\mathbb{R}^6} (1 + s^2 + q^2)^{1/2}\,|\hat\xi(s,q)|^2\,ds\,dq.
$$

For $m > 0$, set $a := (m+1)^{-1} \in (0, 1)$. For any $a \in [0, 1)$ and $\mu > 0$, define
$$
E_a(q_1, q_2, q_3) := q_1^2 + q_2^2 + q_3^2 + 2a(q_1 \cdot q_2 + q_1 \cdot q_3 + q_2 \cdot q_3),
\qquad
G_{a,\mu}(q_1, q_2, q_3) := \bigl(E_a(q_1, q_2, q_3) + \mu\bigr)^{-1},
$$
and
$$
D_{a,\mu}(s, q) := \bigl((1 - a^2)(s^2 + q^2) + 2a(1 - a)\,s \cdot q + \mu\bigr)^{1/2},
\qquad
L_{a,\mu}(s, q) := 2\pi^2 D_{a,\mu}(s, q).
$$
Since $2a = \frac{2}{m+1}$, $1 - a^2 = \frac{m(m+2)}{(m+1)^2}$, and $2a(1-a) = \frac{2m}{(m+1)^2}$, these match [1, Eqs. (2.2) and (2.7)] for $N = 3$. For $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, define $G_{a,\mu}\xi$ via [1, Eq. (2.4)]:
$$
\widehat{G_{a,\mu}\xi}(q_1, q_2, q_3) := G_{a,\mu}(q_1, q_2, q_3)\,\Xi(\xi)(q_1, q_2, q_3),
\qquad
\Xi(\xi)(q_1, q_2, q_3) := \hat\xi(q_2, q_3) - \hat\xi(q_1, q_3) + \hat\xi(q_1, q_2).
$$
The form domain [1, Eq. (2.3)] is
$$
D(F_\alpha) := \bigl\{ u \in L^2_{\mathrm{as}}(\mathbb{R}^9) \mid u = w + G_{a,\mu}\xi,\; w \in H^1_{\mathrm{as}}(\mathbb{R}^9),\; \xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6) \bigr\},
$$
and the quadratic form [1, Eqs. (2.5)–(2.6)] is
$$
F_\alpha(u) := \int_{\mathbb{R}^9} \bigl(E_a(q_1,q_2,q_3) + \mu\bigr)\,|\hat w(q_1,q_2,q_3)|^2\,dq_1\,dq_2\,dq_3 - \mu\|u\|_{L^2(\mathbb{R}^9)}^2 + 3\Bigl(\alpha\|\xi\|_{L^2(\mathbb{R}^6)}^2 + T_{\mathrm{diag}}^{a,\mu}(\xi) + T_{\mathrm{off}}^{a,\mu}(\xi)\Bigr),
$$
where
$$
T_{\mathrm{diag}}^{a,\mu}(\xi) := \int_{\mathbb{R}^6} |\hat\xi(s, q)|^2 L_{a,\mu}(s, q)\,ds\,dq,
\qquad
T_{\mathrm{off}}^{a,\mu}(\xi) := 2 \int_{\mathbb{R}^9} \overline{\hat\xi(s, q)}\,\hat\xi(t, q)\,G_{a,\mu}(s, t, q)\,ds\,dt\,dq.
$$
Write $\Gamma_{a,\mu}(\xi) := T_{\mathrm{diag}}^{a,\mu}(\xi) + T_{\mathrm{off}}^{a,\mu}(\xi)$.

**Theorem 1.** *Let $N = 3$ and $m \ge 1/10$ (equivalently, mass ratio $1/m \le 10$).*
1. *At $m = 1/10$ ($a_0 = 10/11$), for every $\mu > 0$ and every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$,*
   $$
   T_{\mathrm{off}}^{a_0,\mu}(\xi) \ge -\frac{97}{100}\,T_{\mathrm{diag}}^{a_0,\mu}(\xi).
   $$
2. *For every $m \ge 1/10$, putting $a = (m+1)^{-1} \in (0, 10/11]$ and $\theta = \frac{11}{10}a \in (0, 1]$, we have for every $\mu > 0$ and every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$,*
   $$
   \Gamma_{a,\mu}(\xi) \ge \left(1 - \frac{97}{100}\theta\right) 2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2(\mathbb{R}^6)}^2
   \qquad\text{and}\qquad
   \Gamma_{a,\mu}(\xi) \ge c_0\,T_{\mathrm{diag}}^{a,\mu}(\xi),
   $$
   *where $c_0 := \frac{3}{100}\sqrt{\frac{8}{99}} > \frac{1}{120}$.*
3. *Consequently, for every $m \ge 1/10$ and every $\alpha \in \mathbb{R}$, the form $F_\alpha$ is densely defined, symmetric, closed, and bounded from below on $D(F_\alpha) \subset L^2_{\mathrm{as}}(\mathbb{R}^9)$, satisfying*
   $$
   F_\alpha(u) \ge \begin{cases}
   0, & \alpha \ge 0, \\[4pt]
   -\left(\dfrac{\alpha}{2\pi^2\bigl(1 - \frac{97}{100}\theta\bigr)}\right)^2 \|u\|_{L^2(\mathbb{R}^9)}^2 \ge -\left(\dfrac{50\alpha}{3\pi^2}\right)^2 \|u\|_{L^2(\mathbb{R}^9)}^2, & \alpha < 0,
   \end{cases}
   $$
   *for all $u \in D(F_\alpha)$. In particular, $F_\alpha$ defines a unique bounded-from-below self-adjoint Hamiltonian on $L^2_{\mathrm{as}}(\mathbb{R}^9)$, and the $3+1$ system is stable at $m = 0.1$.*

**Overview and attribution.** The proof holds simultaneously on all angular-momentum and parity sectors without partial-wave decomposition. We combine: (i) the centered-fiber parity decomposition of Moser and Seiringer [1, Sec. 4] with the $N = 3$ diagonal partition of unity $\eta(s, q) = |s|/(|s|+|q|)$ (cf. the $|s|^2$ partition used for general $N$ in [2, 3]); (ii) a pointwise harmonic-mean reduction that makes the diagonal weight invariant under all three coordinate reflections; (iii) the coordinate-reflection Schur test with a non-radial weight $\phi_i(u) = |u_i|\,\eta_h(u)^{-1}(u^2 + B)^{-3/2}$, avoiding the absolute-value loss on the odd kernel (adapting the coordinate-reflection technique of [4, 5] from radial to axisymmetric weights); (iv) a three-factor Feynman parameterization that proves, by convexity alone, that the axial sector at $u = r e_3$ dominates all three coordinate sectors and all directions of $u$, reducing the problem to a single smooth scalar function $\Phi(r)$ on $[0, \infty)$; (v) a zero-float, exact-integer/rational verification (`verify.py`) of $\Phi(r) < 97/100$ on $[0, 100]$ via separate convexity in the Feynman variables, paired with an elementary analytic tail bound on $[100, \infty)$; and (vi) joint concavity of $\Gamma_{a,\mu}$ in $(a, \mu)$ (adapting [5] from $2+2$ to $3+1$, interpolating between $a = 0$ and $a_0 = 10/11$) to extend stability from $m = 1/10$ to all $m \ge 1/10$. Every step is proved independently below; no external certificate file or earlier computer-checked bound is used.

---

## 2. Preliminaries, Shift Independence, and Concavity

We first record the elementary algebraic bounds for $a \in [0, 1)$ and $\mu \ge 0$:
$$
E_a(q_1, q_2, q_3) = (1 - a)(q_1^2 + q_2^2 + q_3^2) + a(q_1 + q_2 + q_3)^2,
$$
so, since $0 \le (q_1 + q_2 + q_3)^2 \le 3(q_1^2 + q_2^2 + q_3^2)$,
$$
(1 - a)(q_1^2 + q_2^2 + q_3^2) \le E_a(q_1, q_2, q_3) \le (1 + 2a)(q_1^2 + q_2^2 + q_3^2). \tag{2.1}
$$
Completing the square in $t \in \mathbb{R}^3$ gives
$$
E_a(s, q, t) + \mu = |t + a(s + q)|^2 + D_{a,\mu}(s, q)^2, \tag{2.2}
$$
because $s^2 + q^2 + 2a\,s\cdot q - a^2(s+q)^2 = (1-a^2)(s^2+q^2) + 2a(1-a)\,s\cdot q$. Moreover, $D_{a,\mu}(s, q)^2 = (1-a)(s^2+q^2) + a(1-a)(s+q)^2 + \mu$. Since $0 \le (s+q)^2 \le 2(s^2+q^2)$ and $(1-a)(1+2a) = \frac{9}{8} - 2(a - \frac{1}{4})^2 \le \frac{9}{8}$,
$$
(1 - a)(s^2 + q^2) + \mu \le D_{a,\mu}(s, q)^2 \le (1 - a)(1 + 2a)(s^2 + q^2) + \mu \le \frac{9}{8}(s^2 + q^2) + \mu. \tag{2.3}
$$

We also recall the radial integral, valid for all $P \ge 0$ and $Q > 0$:
$$
\int_{\mathbb{R}^3} \frac{dt}{(t^2 + P^2)(t^2 + Q^2)} = \frac{2\pi^2}{P + Q}. \tag{2.4}
$$
Indeed, for $P = 0$ this is $4\pi\int_0^\infty (r^2 + Q^2)^{-1}\,dr = 2\pi^2/Q$; for $0 < P \ne Q$, $\frac{r^2}{(r^2+P^2)(r^2+Q^2)} = \frac{1}{Q^2-P^2}\bigl(\frac{Q^2}{r^2+Q^2} - \frac{P^2}{r^2+P^2}\bigr)$ integrates over $(0,\infty)$ to $\frac{\pi}{2(P+Q)}$, and multiplying by $4\pi$ yields $2\pi^2/(P+Q)$; for $P = Q$, substituting $r = Q\tan\varphi$ gives $\frac{4\pi}{Q}\int_0^{\pi/2}\sin^2\varphi\,d\varphi = \pi^2/Q$.

**Lemma 1 (Well-definedness and uniqueness).** *Let $a \in [0, 1)$.*
1. *For every $\mu > 0$ and every $\xi \in L^2_{\mathrm{as}}(\mathbb{R}^6)$, $G_{a,\mu}\xi \in L^2_{\mathrm{as}}(\mathbb{R}^9)$ with $\|G_{a,\mu}\xi\|_{L^2}^2 \le \frac{9\pi^2}{\sqrt{\mu}}\|\xi\|_{L^2}^2$. If $G_{a,\mu}\xi \in H^1(\mathbb{R}^9)$, then $\xi = 0$.*
2. *For every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$ and every $\mu \ge 0$, the integral defining $T_{\mathrm{off}}^{a,\mu}(\xi)$ converges absolutely, is real, and satisfies*
   $$
   2\int_{\mathbb{R}^9} |\hat\xi(s,q)|\,|\hat\xi(t,q)|\,G_{a,\mu}(s,t,q)\,ds\,dt\,dq \le \frac{2}{(1-a)^{3/2}}\,T_{\mathrm{diag}}^{a,\mu}(\xi) < \infty.
   $$

*Proof.* (1) Using $\hat\xi(q_1,q_3) = -\hat\xi(q_3,q_1)$ a.e., $\Xi(\xi)(q_1,q_2,q_3) = \hat\xi(q_2,q_3) + \hat\xi(q_3,q_1) + \hat\xi(q_1,q_2)$ changes sign under every transposition of $(q_1,q_2,q_3)$, while $G_{a,\mu}$ is symmetric. By Cauchy–Schwarz, $|\Xi(\xi)|^2 \le 3(|\hat\xi(q_2,q_3)|^2 + |\hat\xi(q_3,q_1)|^2 + |\hat\xi(q_1,q_2)|^2)$. By permutation symmetry, (2.2), and (2.4) with $P = Q = D_{a,\mu}(q_1,q_2) \ge \sqrt{\mu}$,
$$
\|G_{a,\mu}\xi\|_{L^2}^2 \le 9 \int_{\mathbb{R}^6} |\hat\xi(q_1,q_2)|^2 \frac{\pi^2}{D_{a,\mu}(q_1,q_2)}\,dq_1\,dq_2 \le \frac{9\pi^2}{\sqrt{\mu}}\|\xi\|_{L^2}^2.
$$
Suppose $G_{a,\mu}\xi \in H^1(\mathbb{R}^9)$. By (2.1), $\int_{\mathbb{R}^9} |\Xi(\xi)|^2 (E_a + \mu)^{-1}\,dq_1\,dq_2\,dq_3 = \int_{\mathbb{R}^9} (E_a+\mu)|\widehat{G_{a,\mu}\xi}|^2\,dq_1\,dq_2\,dq_3 < \infty$. Since $\int_{\mathbb{R}^9} (1+q_1^2)^{-2}|\hat\xi(q_2,q_3)|^2\,dq_1\,dq_2\,dq_3 = \pi^2\|\xi\|_{L^2}^2 < \infty$ by (2.4) (and symmetrically for $\hat\xi(q_3,q_1)$), for a.e. $(q_1,q_2) \in \mathbb{R}^6$ both $q_3 \mapsto \hat\xi(q_2,q_3)$ and $q_3 \mapsto \hat\xi(q_3,q_1)$ belong to $L^2(\mathbb{R}^3, dq_3)$, hence to $L^2(\mathbb{R}^3, (E_a+\mu)^{-1}dq_3)$ because $E_a + \mu \ge \mu > 0$. Subtracting them from $\Xi(\xi)$ shows that the constant $\hat\xi(q_1,q_2)$ satisfies $|\hat\xi(q_1,q_2)|^2 \int_{\mathbb{R}^3} (|q_3 + a(q_1+q_2)|^2 + D_{a,\mu}(q_1,q_2)^2)^{-1}\,dq_3 < \infty$. Since the integral diverges, $\hat\xi = 0$ a.e., so $\xi = 0$.

(2) For $s, t \in \mathbb{R}^3 \setminus \{0\}$, AM–GM gives $2|\hat\xi(s,q)|\,|\hat\xi(t,q)| \le |\hat\xi(s,q)|^2 \frac{s^2}{t^2} + |\hat\xi(t,q)|^2 \frac{t^2}{s^2}$. By (2.1), $G_{a,\mu}(s,t,q) \le (1-a)^{-1}(s^2+t^2)^{-1}$. By Tonelli, symmetry in $(s, t)$, and (2.4) with $P = 0$, $Q = |s|$,
$$
2\int_{\mathbb{R}^9} |\hat\xi(s,q)|\,|\hat\xi(t,q)|\,G_{a,\mu}(s,t,q)\,ds\,dt\,dq
\le \frac{2}{1-a}\int_{\mathbb{R}^6} |\hat\xi(s,q)|^2 s^2 \frac{2\pi^2}{|s|}\,ds\,dq
= \frac{4\pi^2}{1-a}\int_{\mathbb{R}^6} |s|\,|\hat\xi(s,q)|^2\,ds\,dq.
$$
By (2.3), $|s| \le (1-a)^{-1/2} D_{a,\mu}(s,q)$ and $T_{\mathrm{diag}}^{a,\mu}(\xi) < \infty$ for $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. Swapping $s$ and $t$ sends $T_{\mathrm{off}}^{a,\mu}(\xi)$ to its complex conjugate, so it is real. $\square$

**Lemma 2 (Concavity in $a$ and independence of $\mu$).** *Let $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, $\theta \in [0, 1]$, and $(a_k, \mu_k) \in [0, 1) \times (0, \infty)$ for $k = 1, 2, 3$, with $a_3 = \theta a_1 + (1-\theta)a_2$ and $\mu_3 \ge \theta \mu_1 + (1-\theta)\mu_2$. Put $M_k := E_{a_k} + \mu_k$ and $J := \theta M_1^{-1} + (1-\theta) M_2^{-1} - M_3^{-1} \ge 0$. Then*
$$
3\bigl(\Gamma_{a_3,\mu_3}(\xi) - \theta\Gamma_{a_1,\mu_1}(\xi) - (1-\theta)\Gamma_{a_2,\mu_2}(\xi)\bigr) = \int_{\mathbb{R}^9} |\Xi(\xi)|^2 J\,dq_1\,dq_2\,dq_3 \ge 0. \tag{2.5}
$$
*In particular, for each $a \in (0, 1)$ and $\alpha \in \mathbb{R}$, both $D(F_\alpha)$ and $F_\alpha(u)$ are independent of $\mu > 0$. Moreover, $\Gamma_{0,\mu}(\xi) \ge T_{\mathrm{diag}}^{0,\mu}(\xi)$ for all $\mu > 0$.*

*Proof.* Because $E_a$ is affine in $a$, $M_3 \ge \theta M_1 + (1-\theta) M_2 > 0$. Since $x \mapsto x^{-1}$ and $x \mapsto e^{-\tau x}$ ($\tau > 0$) are convex and decreasing on $(0, \infty)$, both $J$ and $\theta e^{-\tau M_1} + (1-\theta)e^{-\tau M_2} - e^{-\tau M_3}$ are nonnegative pointwise. Fix $(q_1, q_2) \in \mathbb{R}^6$ and put $D_k := D_{a_k,\mu_k}(q_1, q_2) > 0$. By (2.2), $D_3^2 = \min_{q_3} M_3 \ge \theta D_1^2 + (1-\theta) D_2^2$, so $\theta e^{-\tau D_1^2} + (1-\theta)e^{-\tau D_2^2} - e^{-\tau D_3^2} \ge 0$ as well. Using $M_k^{-1} = \int_0^\infty e^{-\tau M_k}\,d\tau$, Tonelli's theorem, and translation invariance of the Gaussian integral $\int_{\mathbb{R}^3} e^{-\tau |q_3 + a_k(q_1+q_2)|^2}\,dq_3 = \int_{\mathbb{R}^3} e^{-\tau t^2}\,dt$, we obtain
$$
\begin{aligned}
\int_{\mathbb{R}^3} J(q_1,q_2,q_3)\,dq_3
&= \int_0^\infty \int_{\mathbb{R}^3} e^{-\tau t^2}\bigl(\theta e^{-\tau D_1^2} + (1-\theta)e^{-\tau D_2^2} - e^{-\tau D_3^2}\bigr)\,dt\,d\tau \\
&= \int_{\mathbb{R}^3} \left[\theta\left(\frac{1}{t^2+D_1^2} - \frac{1}{t^2+D_3^2}\right) + (1-\theta)\left(\frac{1}{t^2+D_2^2} - \frac{1}{t^2+D_3^2}\right)\right] dt \\
&= 2\pi^2\bigl(D_3 - \theta D_1 - (1-\theta)D_2\bigr),
\end{aligned}
$$
where the last step applies (2.4) to each separately integrable difference $\frac{D_3^2 - D_k^2}{(t^2+D_k^2)(t^2+D_3^2)}$. Hence each $|\hat\xi(q_i,q_j)|^2 J$ is integrable on $\mathbb{R}^9$, and every cross term $\overline{\hat\xi(q_2,q_3)}\hat\xi(q_3,q_1) J$ is integrable by Lemma 1(2) (since $0 \le J \le \theta M_1^{-1} + (1-\theta)M_2^{-1}$). Expanding $|\Xi(\xi)|^2$ with $\Xi(\xi) = \hat\xi(q_2,q_3) + \hat\xi(q_3,q_1) + \hat\xi(q_1,q_2)$, using $\hat\xi(q_3,q_1) = -\hat\xi(q_1,q_3)$ and permutation symmetry of $J$, gives
$$
\int_{\mathbb{R}^9} |\Xi(\xi)|^2 J\,dq_1\,dq_2\,dq_3
= 3\int_{\mathbb{R}^9} |\hat\xi(q_1,q_2)|^2 J\,dq_1\,dq_2\,dq_3 - 6\int_{\mathbb{R}^9} \overline{\hat\xi(s,q)}\,\hat\xi(t,q)\,J(s,t,q)\,ds\,dt\,dq,
$$
which equals the left-hand side of (2.5).

For $\mu$-independence, fix $a \in (0, 1)$, $0 < \mu_1 \le \mu_3$, and take $a_1 = a_2 = a_3 = a$, $\theta = 1$, $\mu_2 = \mu_1$. Put $\delta := \mu_3 - \mu_1$ and $\zeta := G_{a,\mu_1}\xi - G_{a,\mu_3}\xi$, so $\hat\zeta = J\Xi(\xi)$ with $J = \delta/(M_1 M_3)$. Since $M_3 J^2 = \frac{\delta}{M_1} J \le \frac{\delta}{\mu_1} J$, (2.5) implies $\int M_3 |\hat\zeta|^2 < \infty$, so $\zeta \in H^1_{\mathrm{as}}(\mathbb{R}^9)$ by (2.1). Thus $u = w_1 + G_{a,\mu_1}\xi$ with $w_1 \in H^1_{\mathrm{as}}(\mathbb{R}^9)$ if and only if $u = w_3 + G_{a,\mu_3}\xi$ with $w_3 = w_1 + \zeta \in H^1_{\mathrm{as}}(\mathbb{R}^9)$. Using $M_3 = M_1 + \delta$, $M_3 \hat\zeta = \delta\widehat{G_{a,\mu_1}\xi}$, $M_3 J^2 + J = \frac{\delta(\delta + M_1)}{M_1^2 M_3} = \frac{\delta}{M_1^2}$, and (2.5), the difference between $F_\alpha(u)$ evaluated at $\mu_3$ and at $\mu_1$ is
$$
\delta\bigl(\|w_1\|_{L^2}^2 - \|u\|_{L^2}^2\bigr) + 2\delta\operatorname{Re}\langle w_1, G_{a,\mu_1}\xi\rangle_{L^2} + \delta\|G_{a,\mu_1}\xi\|_{L^2}^2 = 0.
$$

Finally, at $a = 0$, $G_{0,\mu}(s,t,q) = \int_0^\infty e^{-\tau(q^2+\mu)} e^{-\tau s^2} e^{-\tau t^2}\,d\tau$. By Lemma 1(2) and Fubini's theorem,
$$
T_{\mathrm{off}}^{0,\mu}(\xi) = 2\int_{\mathbb{R}^3} dq \int_0^\infty e^{-\tau(q^2+\mu)} \left|\int_{\mathbb{R}^3} e^{-\tau s^2}\hat\xi(s,q)\,ds\right|^2 d\tau \ge 0,
$$
so $\Gamma_{0,\mu}(\xi) \ge T_{\mathrm{diag}}^{0,\mu}(\xi)$. $\square$

---

## 3. Reduction to a Single-Fiber Coordinate-Reflection Schur Bound

Fix $a \in (0, 1)$ and set
$$
d := 1 - a^2, \qquad A := \frac{a}{1 + a} = \frac{1}{m + 2}, \qquad C := \frac{(1 - a)(1 + 2a)}{1 + a} = \frac{m(m + 3)}{(m + 1)(m + 2)}, \qquad B := \frac{C}{d}. \tag{3.1}
$$
For $\tau \ge 0$ and $u, v \in \mathbb{R}^3$, define the symmetric positive kernel
$$
K_{a,\tau}(u, v) := \frac{1}{2\pi^2(u^2 + v^2 - 2a\,u \cdot v + \tau)}.
$$
Note that $u^2 + v^2 - 2a\,u\cdot v = (1-a)(u^2+v^2) + a|u-v|^2 \ge (1-a)(u^2+v^2)$.

**Lemma 3 (Positivity and $\tau$-monotonicity of $K_{a,\tau}$).** *Let $g : \mathbb{R}^3 \to \mathbb{C}$ be measurable with $\int_{\mathbb{R}^3} |u|\,|g(u)|^2\,du < \infty$, and let $0 \le \tau_1 \le \tau_2$. Then $\iint_{\mathbb{R}^6} |g(u)|\,|g(v)|\,K_{a,\tau_1}(u,v)\,du\,dv < \infty$ and*
$$
0 \le \iint_{\mathbb{R}^6} \overline{g(u)}\,g(v)\,K_{a,\tau_2}(u,v)\,du\,dv \le \iint_{\mathbb{R}^6} \overline{g(u)}\,g(v)\,K_{a,\tau_1}(u,v)\,du\,dv.
$$

*Proof.* The same AM–GM estimate as in Lemma 1(2) (with $u^2/v^2$ and (2.4)) gives
$$
\iint_{\mathbb{R}^6} |g(u)|\,|g(v)|\,K_{a,\tau_1}(u,v)\,du\,dv \le \frac{1}{1-a}\int_{\mathbb{R}^3} |u|\,|g(u)|^2\,du < \infty.
$$
For each $\sigma > 0$, put $g_\sigma(u) := e^{-\sigma(1-a)u^2} g(u)$. By Cauchy–Schwarz, $\|g_\sigma\|_{L^1}^2 \le \bigl(\int |u|\,|g(u)|^2\,du\bigr)\bigl(\int |u|^{-1} e^{-2\sigma(1-a)u^2}\,du\bigr) < \infty$, so $g_\sigma \in L^1(\mathbb{R}^3)$. Using the Gaussian Fourier identity $e^{-\sigma a |u-v|^2} = (4\pi\sigma a)^{-3/2}\int_{\mathbb{R}^3} e^{-k^2/(4\sigma a)} e^{i k\cdot(u-v)}\,dk$ and Fubini's theorem,
$$
\iint_{\mathbb{R}^6} \overline{g(u)}\,g(v)\,e^{-\sigma(u^2+v^2-2a\,u\cdot v)}\,du\,dv
= \frac{1}{(4\pi\sigma a)^{3/2}}\int_{\mathbb{R}^3} e^{-k^2/(4\sigma a)}\left|\int_{\mathbb{R}^3} g_\sigma(v)\,e^{-i k\cdot v}\,dv\right|^2 dk \ge 0.
$$
Writing $K_{a,\tau_2}(u,v) = \frac{1}{2\pi^2}\int_0^\infty e^{-\sigma\tau_2} e^{-\sigma(u^2+v^2-2a\,u\cdot v)}\,d\sigma$ and $K_{a,\tau_1}(u,v) - K_{a,\tau_2}(u,v) = \frac{1}{2\pi^2}\int_0^\infty (e^{-\sigma\tau_1} - e^{-\sigma\tau_2}) e^{-\sigma(u^2+v^2-2a\,u\cdot v)}\,d\sigma$, where $0 \le e^{-\sigma\tau_2} \le e^{-\sigma\tau_1}$, Fubini's theorem (justified by the absolute integrability of $|g(u)||g(v)|K_{a,\tau_1}(u,v)$) yields both inequalities. $\square$

Let $e_3 = (0, 0, 1) \in \mathbb{R}^3$. On $\mathbb{R}^3 \setminus \{\pm A e_3\}$, define
$$
D(u) := \sqrt{d\,u^2 + C} = \sqrt{d}\,(u^2 + B)^{1/2},
\qquad
\eta_0(u) := \frac{|u - A e_3|}{|u - A e_3| + 1},
$$
and the harmonic mean of $\eta_0(u)$ and $\eta_0(-u)$:
$$
\eta_h(u) := \frac{2}{\eta_0(u)^{-1} + \eta_0(-u)^{-1}},
\qquad\text{so that}\qquad
\eta_h(u)^{-1} = 1 + \frac{1}{2|u - A e_3|} + \frac{1}{2|u + A e_3|}. \tag{3.2}
$$
Set $\psi(u) := \eta_h(u)^{-1}(u^2 + B)^{-3/2}$ (which equals $d^{3/2}\eta_h(u)^{-1} D(u)^{-3}$). For each $i \in \{1, 2, 3\}$ and $u \in \mathbb{R}^3$ with $u_i \ne 0$, define
$$
\mathcal{R}_i(u) := \frac{u^2 + B}{\sqrt{d}} \cdot \frac{1}{u_i}\int_{\mathbb{R}^3} K_{a,C}(u, v)\,v_i\,\psi(v)\,dv. \tag{3.3}
$$
Note that for every $u \in \mathbb{R}^3$, $v \mapsto K_{a,C}(u, v)|v_i|\psi(v)$ belongs to $L^1(\mathbb{R}^3)$: on $|v| \le 2A + 1$ we have $K_{a,C}(u,v) \le (2\pi^2 C)^{-1}$, $(v^2+B)^{-3/2} \le B^{-3/2}$, and $|v \mp A e_3|^{-1}$ is locally integrable in $\mathbb{R}^3$; on $|v| > 2A + 1$ we have $K_{a,C}(u,v) \le \bigl(2\pi^2(1-a)v^2\bigr)^{-1}$, $\eta_h(v)^{-1} \le 1 + (A+1)^{-1} \le 2$, and $|v_i|(v^2+B)^{-3/2} \le |v|^{-2}$, so the integrand is $O(|v|^{-4})$.

**Lemma 4 (Single-fiber reflection-Schur bound).** *Suppose $\Lambda \in (0, \infty)$ satisfies $\mathcal{R}_i(u) \le \Lambda$ for all $i \in \{1, 2, 3\}$ and all $u \in \mathbb{R}^3 \setminus \{\pm A e_3\}$ with $u_i \ne 0$. Then for every $\mu > 0$ and every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$,*
$$
T_{\mathrm{off}}^{a,\mu}(\xi) \ge -\Lambda\,T_{\mathrm{diag}}^{a,\mu}(\xi).
$$

*Proof.* Set $\eta(s, q) := \frac{|s|}{|s| + |q|}$ for $(s, q) \ne (0, 0)$. Since $\eta(s, q) + \eta(q, s) = 1$, $D_{a,\mu}(s, q) = D_{a,\mu}(q, s)$, and $|\hat\xi(s, q)|^2 = |\hat\xi(q, s)|^2$ a.e., Tonelli's theorem gives
$$
T_{\mathrm{diag}}^{a,\mu}(\xi) = 4\pi^2 \int_{\mathbb{R}^3} dq \int_{\mathbb{R}^3} \eta(s, q)\,D_{a,\mu}(s, q)\,|\hat\xi(s, q)|^2\,ds.
$$
By Lemma 1(2) and Fubini's theorem,
$$
T_{\mathrm{off}}^{a,\mu}(\xi) = 4\pi^2 \int_{\mathbb{R}^3} dq \left(\frac{1}{2\pi^2}\iint_{\mathbb{R}^6} \overline{\hat\xi(s, q)}\,\hat\xi(t, q)\,G_{a,\mu}(s, t, q)\,ds\,dt\right).
$$
Fix any $q \in \mathbb{R}^3 \setminus \{0\}$ such that $\int_{\mathbb{R}^3} D_{a,\mu}(s, q)|\hat\xi(s, q)|^2\,ds < \infty$ (this holds for a.e. $q$). Shift $s = u - A q$, $t = v - A q$, and put $\tau := C q^2 + \mu$. Using $A(1+a) = a$, direct expansion gives
$$
\begin{aligned}
E_a(u - Aq, v - Aq, q) + \mu &= u^2 + v^2 + 2a\,u\cdot v + \bigl(1 + 2A^2(1+a) - 4aA\bigr)q^2 + \mu = u^2 + v^2 + 2a\,u\cdot v + \tau, \\
D_{a,\mu}(u - Aq, q)^2 &= d\,u^2 + (1-a)\bigl(1 + a + A^2(1+a) - 2aA\bigr)q^2 + \mu = d\,u^2 + \tau,
\end{aligned}
$$
since $1 - 2aA = 1 - \frac{2a^2}{1+a} = \frac{(1-a)(1+2a)}{1+a} = C$ and $(1-a)(1 + a - aA) = \frac{(1-a)(1+2a)}{1+a} = C$. Thus $\frac{1}{2\pi^2} G_{a,\mu}(u-Aq, v-Aq, q) = K_{a,\tau}(u, -v)$.

Put $h(u) := \hat\xi(u - Aq, q)$. Since $\int |u|\,|h(u)|^2\,du \le d^{-1/2}\int \sqrt{d\,u^2 + \tau}\,|h(u)|^2\,du < \infty$, the even and odd parts $h_e(u) := \frac{1}{2}(h(u) + h(-u))$ and $h_o(u) := \frac{1}{2}(h(u) - h(-u))$ also satisfy $\int |u|\,|h_{e,o}(u)|^2\,du < \infty$. By Lemma 3 (applied to the even function $|h_e| + |h_o|$, after substituting $v \mapsto -v$), all four terms in expanding $\iint \overline{(h_e+h_o)(u)}(h_e+h_o)(v) K_{a,\tau}(u, -v)\,du\,dv$ are absolutely integrable. Because $K_{a,\tau}(-u, v) = K_{a,\tau}(u, -v)$, the change of variables $(u, v) \mapsto (-u, -v)$ shows the two cross terms vanish. Substituting $v \mapsto -v$ in the remaining two terms and applying Lemma 3 with $\tau_1 = C q^2 \le \tau = \tau_2$ gives
$$
\begin{aligned}
\iint_{\mathbb{R}^6} \overline{h(u)}\,h(v)\,K_{a,\tau}(u, -v)\,du\,dv
&= \iint_{\mathbb{R}^6} \overline{h_e(u)}\,h_e(v)\,K_{a,\tau}(u, v)\,du\,dv - \iint_{\mathbb{R}^6} \overline{h_o(u)}\,h_o(v)\,K_{a,\tau}(u, v)\,du\,dv \\
&\ge -\iint_{\mathbb{R}^6} \overline{h_o(u)}\,h_o(v)\,K_{a, C q^2}(u, v)\,du\,dv.
\end{aligned}
$$
Meanwhile, $D_{a,\mu}(u - Aq, q) = \sqrt{d\,u^2 + \tau} \ge \sqrt{d\,u^2 + C q^2}$. Choose an orthogonal matrix $O \in SO(3)$ with $O e_3 = q/|q|$, set $\rho := |q| > 0$, and change variables $u = \rho O \tilde u$, $v = \rho O \tilde v$, putting $f(\tilde u) := h(\rho O \tilde u)$ (so $f_o(\tilde u) = h_o(\rho O \tilde u)$). Both $\iint \overline{h_o(u)} h_o(v) K_{a, C q^2}(u, v)\,du\,dv$ and $\int \eta(u - Aq, q)\sqrt{d\,u^2 + C q^2}\,|h(u)|^2\,du$ scale by $\rho^4$, and $\eta(\rho O(\tilde u - A e_3), \rho O e_3) = \eta_0(\tilde u)$. Dropping tildes, it suffices to prove, for every measurable $f$ with $\int_{\mathbb{R}^3} D(u)|f(u)|^2\,du < \infty$,
$$
\iint_{\mathbb{R}^6} \overline{f_o(u)}\,f_o(v)\,K_{a,C}(u, v)\,du\,dv \le \Lambda \int_{\mathbb{R}^3} \eta_0(u)\,D(u)\,|f(u)|^2\,du. \tag{3.4}
$$

For every $u \in \mathbb{R}^3 \setminus \{\pm A e_3\}$, Cauchy–Schwarz gives
$$
4|f_o(u)|^2 = |f(u) - f(-u)|^2 \le \bigl(\eta_0(u)^{-1} + \eta_0(-u)^{-1}\bigr)\bigl(\eta_0(u)|f(u)|^2 + \eta_0(-u)|f(-u)|^2\bigr) = \frac{2}{\eta_h(u)}\bigl(\eta_0(u)|f(u)|^2 + \eta_0(-u)|f(-u)|^2\bigr).
$$
Multiplying by $\frac{1}{4}\eta_h(u) D(u)$, integrating over $\mathbb{R}^3$, and using $D(-u) = D(u)$ yields
$$
\int_{\mathbb{R}^3} \eta_h(u)\,D(u)\,|f_o(u)|^2\,du \le \int_{\mathbb{R}^3} \eta_0(u)\,D(u)\,|f(u)|^2\,du. \tag{3.5}
$$

Let $R_1, R_2, R_3$ denote the reflections reversing the first, second, and third coordinates of $\mathbb{R}^3$, respectively. Put $P_i^\pm g(u) := \frac{1}{2}(g(u) \pm g(R_i u))$. These operators commute and satisfy $P_i^+ + P_i^- = I$. Since $R_1 R_2 R_3 u = -u$ and $f_o(-u) = -f_o(u)$, we have $P_1^+ P_2^+ P_3^+ f_o = 0$. Therefore $f_o = g_1 + g_2 + g_3$, where
$$
g_1 := P_1^- f_o, \qquad g_2 := P_1^+ P_2^- f_o, \qquad g_3 := P_1^+ P_2^+ P_3^- f_o.
$$
Each $g_i$ satisfies $g_i(R_i u) = -g_i(u)$ and $\int D(u)|g_i(u)|^2\,du < \infty$. For any $1 \le i < j \le 3$, $g_i$ is odd under $R_i$ while $g_j$ is even under $R_i$. Because $\eta_h(u)$ and $D(u)$ depend only on $(u_1^2 + u_2^2, u_3^2)$ (hence are invariant under every $R_i$), and $K_{a,C}(R_i u, R_i v) = K_{a,C}(u, v)$, substituting $u \mapsto R_i u$ and $(u, v) \mapsto (R_i u, R_i v)$ shows that all cross terms vanish (all integrals converge absolutely since $0 \le \eta_h \le 1$ and by Lemma 3):
$$
\int_{\mathbb{R}^3} \eta_h D\,|f_o|^2\,du = \sum_{i=1}^3 \int_{\mathbb{R}^3} \eta_h D\,|g_i|^2\,du,
\qquad
\iint_{\mathbb{R}^6} \overline{f_o(u)}\,f_o(v)\,K_{a,C}(u,v)\,du\,dv = \sum_{i=1}^3 \iint_{\mathbb{R}^6} \overline{g_i(u)}\,g_i(v)\,K_{a,C}(u,v)\,du\,dv.
$$

Fix $i \in \{1, 2, 3\}$. Since $g_i(R_i v) = -g_i(v)$, we may replace $K_{a,C}(u, v)$ by the symmetric kernel
$$
M_i(u, v) := \frac{1}{2}\bigl(K_{a,C}(u, v) - K_{a,C}(u, R_i v)\bigr).
$$
Putting $S_i := u^2 + v^2 + C - 2a\sum_{j \ne i} u_j v_j$, both $S_i \mp 2a u_i v_i \ge (1-a)(u^2+v^2) + C > 0$, so
$$
M_i(u, v) = \frac{1}{4\pi^2}\left(\frac{1}{S_i - 2a u_i v_i} - \frac{1}{S_i + 2a u_i v_i}\right) = \frac{a\,u_i v_i}{\pi^2(S_i^2 - 4a^2 u_i^2 v_i^2)}.
$$
Hence $|M_i(u, v)| = \operatorname{sgn}(u_i)\operatorname{sgn}(v_i) M_i(u, v)$ for all $u, v \in \mathbb{R}^3$. Let $\Omega_i := \{u \in \mathbb{R}^3 \setminus \{\pm A e_3\} : u_i \ne 0\}$, whose complement has Lebesgue measure zero, and set $\phi_i(u) := |u_i|\,\psi(u) \in (0, \infty)$ on $\Omega_i$. By AM–GM, $2|g_i(u)|\,|g_i(v)| \le |g_i(u)|^2 \frac{\phi_i(v)}{\phi_i(u)} + |g_i(v)|^2 \frac{\phi_i(u)}{\phi_i(v)}$ on $\Omega_i \times \Omega_i$. Using $|M_i(u, v)| = |M_i(v, u)|$ and Tonelli's theorem,
$$
\iint_{\mathbb{R}^6} \overline{g_i(u)}\,g_i(v)\,M_i(u, v)\,du\,dv
\le \iint_{\Omega_i \times \Omega_i} |g_i(u)|\,|g_i(v)|\,|M_i(u, v)|\,du\,dv
\le \int_{\Omega_i} |g_i(u)|^2 \left(\frac{1}{\phi_i(u)}\int_{\mathbb{R}^3} |M_i(u, v)|\,\phi_i(v)\,dv\right) du.
$$
For each $u \in \Omega_i$, since $K_{a,C}(u, \cdot)|v_i|\psi \in L^1(\mathbb{R}^3)$ and $\psi(R_i v) = \psi(v)$, substituting $v \mapsto R_i v$ in the second term of $M_i$ yields
$$
\frac{1}{|u_i|}\int_{\mathbb{R}^3} |M_i(u, v)|\,|v_i|\,\psi(v)\,dv
= \frac{1}{u_i}\int_{\mathbb{R}^3} M_i(u, v)\,v_i\,\psi(v)\,dv
= \frac{1}{u_i}\int_{\mathbb{R}^3} K_{a,C}(u, v)\,v_i\,\psi(v)\,dv.
$$
Since $\psi(u)^{-1} = \eta_h(u)(u^2 + B)^{3/2} = \eta_h(u) D(u)\,\frac{u^2 + B}{\sqrt{d}}$, we obtain
$$
\frac{1}{\phi_i(u)}\int_{\mathbb{R}^3} |M_i(u, v)|\,\phi_i(v)\,dv = \eta_h(u)\,D(u)\,\mathcal{R}_i(u) \le \Lambda\,\eta_h(u)\,D(u).
$$
Summing over $i = 1, 2, 3$ and applying (3.5) proves (3.4). Integrating over $q \in \mathbb{R}^3$ completes the proof. $\square$

---

## 4. Feynman Parameterization and Reduction to One Scalar Variable

For $d_-, d_+ > 0$, define
$$
F_1(d_-, d_+) := \frac{1}{2}\bigl(d_-^{-3/2} + d_+^{-3/2}\bigr),
\qquad
F_2(d_-, d_+) := 3\int_0^1 \bigl((1 - \lambda)d_- + \lambda d_+\bigr)^{-5/2}\,d\lambda. \tag{4.1}
$$
Observe the following elementary properties of $F_1$ and $F_2$:
- **Algebraic formula for $F_2$.** Writing $s_\pm := \sqrt{d_\pm} > 0$, when $d_- \ne d_+$ we have
  $$
  F_2(d_-, d_+) = 2\,\frac{d_-^{-3/2} - d_+^{-3/2}}{d_+ - d_-} = 2\,\frac{s_+^3 - s_-^3}{(s_+^2 - s_-^2)\,s_-^3 s_+^3} = \frac{2(s_-^2 + s_- s_+ + s_+^2)}{(s_- + s_+)\,s_-^3 s_+^3}, \tag{4.2}
  $$
  and the rightmost expression also equals $3 s_-^{-5} = F_2(d_-, d_-)$ when $d_- = d_+$.
- **Monotonicity and joint convexity.** Because $\xi \mapsto \xi^{-3/2}$ and $\xi \mapsto \xi^{-5/2}$ are strictly decreasing and strictly convex on $(0, \infty)$, both $F_1$ and $F_2$ are strictly decreasing in each argument and jointly convex on $(0, \infty)^2$.
- **Spread monotonicity.** For any convex function $\varphi$ on $(0, \infty)$ and $0 \le \delta_1 \le \delta_2 < \Delta_0$, if $\delta_2 > 0$ then putting $t = \frac{\delta_2 + \delta_1}{2\delta_2} \in [\frac{1}{2}, 1]$ gives $\Delta_0 - \delta_1 = t(\Delta_0 - \delta_2) + (1-t)(\Delta_0 + \delta_2)$ and $\Delta_0 + \delta_1 = (1-t)(\Delta_0 - \delta_2) + t(\Delta_0 + \delta_2)$, so $\varphi(\Delta_0 - \delta_1) + \varphi(\Delta_0 + \delta_1) \le \varphi(\Delta_0 - \delta_2) + \varphi(\Delta_0 + \delta_2)$. Applying this to $\varphi(\xi) = \xi^{-3/2}$ and (after substituting $\lambda = \frac{1 \pm \tau}{2}$ to write $F_2(\Delta_0 - \delta, \Delta_0 + \delta) = \frac{3}{2}\int_0^1 [(\Delta_0 - \tau\delta)^{-5/2} + (\Delta_0 + \tau\delta)^{-5/2}]\,d\tau$) to $\varphi(\xi) = \xi^{-5/2}$ shows that both $\delta \mapsto F_1(\Delta_0 - \delta, \Delta_0 + \delta)$ and $\delta \mapsto F_2(\Delta_0 - \delta, \Delta_0 + \delta)$ are nondecreasing on $[0, \Delta_0)$.

For $r \ge 0$ and $(\zeta, z) \in [0, 1]^2$ (in `verify.py`, $\zeta$ is named `u`), define
$$
\begin{aligned}
\mathcal{D}_0(\zeta; r) &:= (1 - \zeta)B + \zeta C + \zeta d\,r^2 + \zeta(1 - \zeta)a^2 r^2, \\
\widetilde\Delta_\pm(\zeta, z; r) &:= (1 - \zeta)B + \zeta C + \zeta d\,r^2 + (1 - z)\zeta(1 - \zeta)a^2 r^2 + (1 - \zeta)z A^2 + \zeta z(a r \pm A)^2.
\end{aligned} \tag{4.3}
$$
Since $B = C/d > C > 0$, every term is nonnegative and $\mathcal{D}_0(\zeta; r) \ge C$, $\widetilde\Delta_\pm(\zeta, z; r) \ge C$ everywhere on $[0, 1]^2 \times [0, \infty)$. Define, for $r \ge 0$,
$$
\begin{aligned}
I_0(r) &:= \frac{2a}{\pi}\int_0^1 \frac{s^2(1 - s^2)}{\mathcal{D}_0(1 - s^2; r)}\,ds, \\
I_1(r) &:= \frac{2a}{\pi}\int_0^1 \int_0^1 s^2(1 - s^2)\Bigl[(1 - w^2)\,F_1\bigl(\widetilde\Delta_-, \widetilde\Delta_+\bigr) + A^2 w^4\,F_2\bigl(\widetilde\Delta_-, \widetilde\Delta_+\bigr)\Bigr]\,dw\,ds, \\
\Phi(r) &:= \frac{r^2 + B}{\sqrt{d}}\bigl(I_0(r) + I_1(r)\bigr),
\end{aligned} \tag{4.4}
$$
where $\widetilde\Delta_\pm$ in $I_1(r)$ is evaluated at $(1 - s^2, w^2; r)$.

**Lemma 5 (Axial dominance and Feynman representation).** *For every $i \in \{1, 2, 3\}$ and every $u \in \mathbb{R}^3$ with $u_i \ne 0$, we have $\mathcal{R}_i(u) \le \Phi(|u|)$ (with equality when $i = 3$ and $u = \pm |u| e_3$).*

*Proof.* Fix $u \in \mathbb{R}^3$ with $u_i \ne 0$ and put $r := |u| > 0$. By (3.2) and (3.3), write $\mathcal{R}_i(u) = \frac{r^2 + B}{\sqrt{d}}\bigl(J_{i,0}(u) + J_{i,1}(u)\bigr)$, where, putting $P(v) := v^2 + B$, $Q(v) := v^2 - 2a\,u\cdot v + r^2 + C$, and $R_\sigma(v) := |v - \sigma A e_3|^2$ ($\sigma \in \{+1, -1\}$),
$$
J_{i,0}(u) := \frac{1}{2\pi^2 u_i}\int_{\mathbb{R}^3} \frac{v_i}{P(v)^{3/2} Q(v)}\,dv,
\qquad
J_{i,1}(u) := \frac{1}{4\pi^2 u_i}\sum_{\sigma \in \{+1, -1\}} \int_{\mathbb{R}^3} \frac{v_i}{P(v)^{3/2} Q(v) R_\sigma(v)^{1/2}}\,dv.
$$

*First term $J_{i,0}$.* For $P, Q > 0$, differentiating $s \mapsto \frac{s^3}{Q(s^2 P + (1-s^2)Q)^{3/2}}$ on $[0, 1]$ gives
$$
\frac{1}{P^{3/2} Q} = \int_0^1 \frac{3s^2\,ds}{\bigl(s^2 P + (1 - s^2)Q\bigr)^{5/2}}.
$$
Since $|v_i| P(v)^{-3/2} Q(v)^{-1} \in L^1(\mathbb{R}^3)$ and the kernel above is nonnegative, Tonelli and Fubini allow exchanging the $v$- and $s$-integrals. With $\zeta = 1 - s^2$, completing the square in $v$ gives
$$
s^2 P(v) + (1 - s^2)Q(v) = |v - \zeta a u|^2 + (1 - \zeta)B + \zeta(r^2 + C) - \zeta^2 a^2 r^2 = |v - \zeta a u|^2 + \mathcal{D}_0(\zeta; r),
$$
since $\zeta - \zeta^2 a^2 = \zeta(1 - a^2) + \zeta(1 - \zeta)a^2$. For any $p \in \mathbb{R}^3$ and $\Delta > 0$, shifting $v = p + \tilde v$ (the odd part $\tilde v_i$ is $O(|\tilde v|^{-4})$ and integrates to $0$) and setting $|\tilde v| = \sqrt{\Delta}\tan\varphi$ gives
$$
\int_{\mathbb{R}^3} \frac{v_i\,dv}{(|v - p|^2 + \Delta)^{5/2}} = p_i\,\frac{4\pi}{\Delta}\int_0^{\pi/2} \sin^2\varphi\cos\varphi\,d\varphi = \frac{4\pi\,p_i}{3\Delta}.
$$
Taking $p = (1 - s^2)a u$ yields $J_{i,0}(u) = \frac{1}{2\pi^2 u_i}\int_0^1 3s^2 \cdot \frac{4\pi(1-s^2)a u_i}{3\mathcal{D}_0(1-s^2; r)}\,ds = I_0(r)$.

*Second term $J_{i,1}$.* For $P, Q, R > 0$, using $P^{-3/2} = \frac{2}{\sqrt\pi}\int_0^\infty t_1^{1/2} e^{-t_1 P}\,dt_1$, $Q^{-1} = \int_0^\infty e^{-t_2 Q}\,dt_2$, and $R^{-1/2} = \frac{1}{\sqrt\pi}\int_0^\infty t_3^{-1/2} e^{-t_3 R}\,dt_3$, and changing variables $(t_1, t_2, t_3) = (\lambda x, \lambda y, \lambda z)$ with $\lambda > 0$, $(x, y) \in \Sigma := \{(x, y) : x > 0,\, y > 0,\, x + y < 1\}$, $z := 1 - x - y$ (absolute Jacobian $\lambda^2$), we get
$$
\frac{1}{P^{3/2} Q R^{1/2}} = \frac{2}{\pi}\iint_\Sigma x^{1/2} z^{-1/2}\left(\int_0^\infty \lambda^2 e^{-\lambda(xP + yQ + zR)}\,d\lambda\right) dx\,dy = \frac{4}{\pi}\iint_\Sigma \frac{x^{1/2} z^{-1/2}}{(xP + yQ + zR)^3}\,dx\,dy.
$$
Because $|v_i| P(v)^{-3/2} Q(v)^{-1} R_\sigma(v)^{-1/2} \in L^1(\mathbb{R}^3)$ (and $R_\sigma(v) > 0$ a.e.), Tonelli and Fubini justify exchanging the $v$- and $(x, y)$-integrals. Since $x + y + z = 1$, completing the square in $v$ gives
$$
x P(v) + y Q(v) + z R_\sigma(v) = |v - p_\sigma|^2 + \Delta_\sigma,
\qquad
p_\sigma := y a u + \sigma z A e_3,
$$
where
$$
\Delta_\sigma := \Delta_0 - 2\sigma y z a A u_3,
\qquad
\Delta_0 := x B + y C + y(1 - y a^2)r^2 + z(1 - z)A^2.
$$
Put $\delta := 2 y z a A |u_3|$ and $\delta_{\max} := 2 y z a A r$, so $0 \le \delta \le \delta_{\max}$. Using $1 - y = x + z$ and $1 - z = x + y$, we have
$$
\begin{aligned}
\Delta_0 \pm \delta_{\max}
&= x B + y C + y d\,r^2 + y(x + z)a^2 r^2 + z(x + y)A^2 \pm 2 y z a A r \\
&= x B + y C + y d\,r^2 + x y a^2 r^2 + x z A^2 + y z(a r \pm A)^2 \ge (x + y)C > 0.
\end{aligned} \tag{4.5}
$$
In particular, $\Delta_\sigma \ge \Delta_0 - \delta \ge \Delta_0 - \delta_{\max} > 0$ on $\Sigma$. Shifting $v = p_\sigma + \tilde v$ and setting $|\tilde v| = \sqrt{\Delta_\sigma}\tan\varphi$ gives
$$
\int_{\mathbb{R}^3} \frac{v_i\,dv}{(|v - p_\sigma|^2 + \Delta_\sigma)^3} = p_{\sigma, i}\,\frac{4\pi}{\Delta_\sigma^{3/2}}\int_0^{\pi/2} \sin^2\varphi\cos^2\varphi\,d\varphi = \frac{\pi^2\,p_{\sigma, i}}{4\Delta_\sigma^{3/2}}.
$$
Since $\frac{1}{4\pi^2} \cdot \frac{4}{\pi} \cdot \frac{\pi^2}{4} = \frac{1}{4\pi}$, we obtain
$$
J_{i,1}(u) = \frac{1}{2\pi}\iint_\Sigma x^{1/2} z^{-1/2} \left(\frac{1}{2 u_i}\sum_{\sigma \in \{+1, -1\}} \frac{p_{\sigma, i}}{\Delta_\sigma^{3/2}}\right) dx\,dy.
$$
Let $d_\pm := \Delta_0 \pm \delta$.
- If $i \in \{1, 2\}$, then $p_{\sigma, i} = y a u_i$, so the parenthesized expression equals $y a\,F_1(d_-, d_+) \le y a\,F_1(d_-, d_+) + y z^2 a A^2\,F_2(d_-, d_+)$.
- If $i = 3$, then $u_3 \ne 0$ (so $\delta > 0$) and $p_{\sigma, 3} = y a u_3 + \sigma z A$. Re-indexing $\sigma$ by $\sigma\operatorname{sgn}(u_3)$ gives
  $$
  \frac{1}{2 u_3}\sum_{\sigma \in \{+1, -1\}} \frac{y a u_3 + \sigma z A}{(\Delta_0 - 2\sigma y z a A u_3)^{3/2}}
  = \frac{y a}{2}\bigl(d_-^{-3/2} + d_+^{-3/2}\bigr) + \frac{z A}{2|u_3|}\bigl(d_-^{-3/2} - d_+^{-3/2}\bigr)
  = y a\,F_1(d_-, d_+) + y z^2 a A^2\,F_2(d_-, d_+),
  $$
  by (4.2), since $d_+ - d_- = 2\delta = 4 y z a A |u_3|$ and hence $\frac{z A}{2|u_3|} = \frac{2 y z^2 a A^2}{d_+ - d_-}$.

By spread monotonicity of $F_1$ and $F_2$ and $0 \le \delta \le \delta_{\max} < \Delta_0$, in all three cases $i \in \{1, 2, 3\}$ the parenthesized expression is bounded above by
$$
y a\,F_1(\Delta_0 - \delta_{\max}, \Delta_0 + \delta_{\max}) + y z^2 a A^2\,F_2(\Delta_0 - \delta_{\max}, \Delta_0 + \delta_{\max}),
$$
with equality when $i = 3$ and $|u_3| = r$. Finally, apply the diffeomorphism $(0, 1)^2 \to \Sigma$ given by
$$
x = (1 - w^2)s^2, \qquad y = (1 - w^2)(1 - s^2), \qquad z = w^2, \qquad \varepsilon := x + y = 1 - w^2, \qquad \zeta := 1 - s^2.
$$
Its Jacobian determinant is
$$
\det\begin{pmatrix} 2s(1-w^2) & -2w s^2 \\ -2s(1-w^2) & -2w(1-s^2) \end{pmatrix} = -4 s w \varepsilon,
$$
so $\frac{1}{2\pi} x^{1/2} z^{-1/2}\,dx\,dy = \frac{1}{2\pi}\frac{\varepsilon^{1/2} s}{w}\cdot 4 s w \varepsilon\,dw\,ds = \frac{2}{\pi}\varepsilon^{3/2} s^2\,dw\,ds$. By (4.5), $\Delta_0 \pm \delta_{\max} = \varepsilon\,\widetilde\Delta_\pm(\zeta, z; r)$. Using $y = \varepsilon(1 - s^2)$, $F_1(\varepsilon\widetilde\Delta_-, \varepsilon\widetilde\Delta_+) = \varepsilon^{-3/2} F_1(\widetilde\Delta_-, \widetilde\Delta_+)$, and $F_2(\varepsilon\widetilde\Delta_-, \varepsilon\widetilde\Delta_+) = \varepsilon^{-5/2} F_2(\widetilde\Delta_-, \widetilde\Delta_+)$, the powers of $\varepsilon$ simplify to $\varepsilon = 1 - w^2$ and $\varepsilon^0 = 1$, giving $J_{i,1}(u) \le I_1(r)$. $\square$

*Remark (consistency with the $2+1$ threshold).* Define
$$
\lambda_{2+1}(a) := \frac{2a}{\pi\sqrt{d}}\int_0^1 \frac{s^2}{d + a^2 s^2}\,ds = \frac{2}{\pi a^2}\left(\frac{a}{\sqrt{1 - a^2}} - \arcsin a\right), \tag{4.6}
$$
where the second equality uses $\frac{s^2}{d + a^2 s^2} = \frac{1}{a^2}\bigl(1 - \frac{d}{d + a^2 s^2}\bigr)$ and $\arctan(a/\sqrt{d}) = \arcsin a$. As $r \to \infty$, $\Phi(r) \to \lambda_{2+1}(a)$ (the $I_1$ contribution is $O(r^{-1})$ by Lemma 6 below, and $\frac{r^2+B}{\sqrt{d}}I_0(r) \to \lambda_{2+1}(a)$ by dominated convergence). Thus $\sup_{r \ge 0}\Phi(r) < 1$ necessarily fails whenever $\lambda_{2+1}(a) \ge 1$, i.e., at or below the $2+1$ Efimov critical mass $m_c(2+1) \approx 0.0734918$ ($1/m_c(2+1) \approx 13.60697$).

---

## 5. Tail Bound and Exact Finite Verification at $m = 1/10$

**Lemma 6 (Large-$r$ tail).** *For any $R_0 > 0$ satisfying $d R_0^2 > B$ and every $r \ge R_0$,*
$$
\Phi(r) \le \left(1 + \frac{B}{R_0^2}\right)\lambda_{2+1}(a) + \frac{4a}{3\pi d^2}\left(\frac{1}{R_0} + \frac{B}{R_0^3}\right) + \frac{4a A^2}{5\pi\sqrt{C}}\,\frac{R_0^2 + B}{(d R_0^2 - B)^2}. \tag{5.1}
$$

*Proof.* Let $r \ge R_0$ and $\zeta = 1 - s^2$. For $s \in [0, 1)$, $\mathcal{D}_0(\zeta; r) \ge \zeta(d + a^2 s^2)r^2$, so canceling $\zeta > 0$ gives $\frac{r^2 + B}{\sqrt{d}} I_0(r) \le (1 + B/r^2)\lambda_{2+1}(a)$.

For $I_1(r)$, dropping nonnegative terms in (4.3) gives $\widetilde\Delta_\pm(\zeta, z; r) \ge (1 - \zeta)B + \zeta d r^2 = B + \zeta K$, where $K := d r^2 - B > 0$. In particular, $\widetilde\Delta_\pm \ge \zeta d r^2$, so $F_1(\widetilde\Delta_-, \widetilde\Delta_+) \le (\zeta d r^2)^{-3/2}$ and $F_2(\widetilde\Delta_-, \widetilde\Delta_+) \le 3(B + \zeta K)^{-5/2}$. Using $s^2 \le s$ on $[0, 1]$ and $d\zeta = -2s\,ds$:
$$
\int_0^1 s^2 \zeta \cdot \zeta^{-3/2}\,ds \le \int_0^1 \frac{s}{\sqrt{1 - s^2}}\,ds = 1,
$$
and, substituting $v = B + \zeta K$,
$$
\int_0^1 \frac{s^2 \zeta}{(B + \zeta K)^{5/2}}\,ds \le \frac{1}{2}\int_0^\infty \frac{\zeta}{(B + \zeta K)^{5/2}}\,d\zeta = \frac{1}{2 K^2}\int_B^\infty \bigl(v^{-3/2} - B v^{-5/2}\bigr)\,dv = \frac{1}{2 K^2}\left(2 - \frac{2}{3}\right)B^{-1/2} = \frac{2}{3 K^2 \sqrt{B}}.
$$
Using $\int_0^1 (1 - w^2)\,dw = \frac{2}{3}$, $\int_0^1 w^4\,dw = \frac{1}{5}$, and $\sqrt{d B} = \sqrt{C}$, we obtain (5.1) with $r$ in place of $R_0$. Each of the three terms is strictly decreasing in $r$ on $[R_0, \infty)$: this is immediate for the first two, and for the third write $\frac{r^2 + B}{(d r^2 - B)^2} = \frac{r^{-2} + B r^{-4}}{(d - B r^{-2})^2}$, whose numerator decreases while its positive denominator increases. $\square$

**Lemma 7 (Convex-chord majorant).** *Let $0 = s_0 < s_1 < \dots < s_{n_s - 1} = 1$ and $0 = w_0 < w_1 < \dots < w_{n_w - 1} = 1$, and put $\zeta_i := 1 - s_i^2$ (strictly decreasing) and $z_j := w_j^2$ (strictly increasing). Define positive nodal weights $\omega_i$ (`alpha[i]` in `verify.py`) by accumulating, for each $i = 0, \dots, n_s - 2$,*
$$
\omega_i \mathrel{+}= \frac{m_1 - \zeta_{i+1} m_0}{\zeta_i - \zeta_{i+1}}, \qquad \omega_{i+1} \mathrel{+}= \frac{\zeta_i m_0 - m_1}{\zeta_i - \zeta_{i+1}},
\qquad m_k := \int_{s_i}^{s_{i+1}} s^2(1 - s^2)^{k+1}\,ds \;\;(k = 0, 1),
$$
*and define positive nodal weights $\beta^{(1)}_j, \beta^{(2)}_j$ by accumulating, for each $j = 0, \dots, n_w - 2$ and $\ell \in \{1, 2\}$,*
$$
\beta^{(\ell)}_j \mathrel{+}= \frac{z_{j+1} n^{(\ell)}_0 - n^{(\ell)}_1}{z_{j+1} - z_j}, \qquad \beta^{(\ell)}_{j+1} \mathrel{+}= \frac{n^{(\ell)}_1 - z_j n^{(\ell)}_0}{z_{j+1} - z_j},
$$
*where $n^{(1)}_k := \int_{w_j}^{w_{j+1}} (1 - w^2) w^{2k}\,dw$ and $n^{(2)}_k := \int_{w_j}^{w_{j+1}} w^{4 + 2k}\,dw$ ($k = 0, 1$). Then for every $r \ge 0$,*
$$
\frac{\pi}{2a}\bigl(I_0(r) + I_1(r)\bigr) \le \sum_{i=0}^{n_s - 1} \omega_i \left[\frac{1}{\mathcal{D}_0(\zeta_i; r)} + \sum_{j=0}^{n_w - 1} \Bigl(\beta^{(1)}_j F_1\bigl(\widetilde\Delta_-(\zeta_i, z_j; r), \widetilde\Delta_+(\zeta_i, z_j; r)\bigr) + A^2 \beta^{(2)}_j F_2\bigl(\widetilde\Delta_-(\zeta_i, z_j; r), \widetilde\Delta_+(\zeta_i, z_j; r)\bigr)\Bigr)\right]. \tag{5.2}
$$

*Proof.* For fixed $r \ge 0$ and $z \in [0, 1]$, we have $\partial_\zeta^2 \mathcal{D}_0(\zeta; r) = -2 a^2 r^2 \le 0$ and $\partial_\zeta^2 \widetilde\Delta_\pm(\zeta, z; r) = -2(1 - z)a^2 r^2 \le 0$, so $\mathcal{D}_0$ and $\widetilde\Delta_\pm$ are concave in $\zeta$ on $[0, 1]$. For fixed $r \ge 0$ and $\zeta \in [0, 1]$, $\widetilde\Delta_\pm(\zeta, z; r)$ is affine in $z$ on $[0, 1]$. Since $\xi \mapsto \xi^{-1}$ is decreasing and convex on $(0, \infty)$, and $F_1, F_2$ are coordinatewise decreasing and jointly convex on $(0, \infty)^2$, the function $\zeta \mapsto \mathcal{D}_0(\zeta; r)^{-1}$ is convex on $[0, 1]$, and for $k \in \{1, 2\}$ the function $G_k(\zeta, z) := F_k(\widetilde\Delta_-(\zeta, z; r), \widetilde\Delta_+(\zeta, z; r))$ is convex in $\zeta$ for each fixed $z$ and convex in $z$ for each fixed $\zeta$.

For any convex $g$ on $[0, 1]$ and $s \in [s_i, s_{i+1}]$, putting $\zeta = 1 - s^2 \in [\zeta_{i+1}, \zeta_i]$, we have $g(\zeta) \le \frac{\zeta - \zeta_{i+1}}{\zeta_i - \zeta_{i+1}} g(\zeta_i) + \frac{\zeta_i - \zeta}{\zeta_i - \zeta_{i+1}} g(\zeta_{i+1})$. Multiplying by $s^2(1 - s^2) \ge 0$, integrating over $[s_i, s_{i+1}]$, and summing over $i$ gives $\int_0^1 s^2(1 - s^2) g(1 - s^2)\,ds \le \sum_i \omega_i g(\zeta_i)$, with $\omega_i > 0$. Applying this to $\mathcal{D}_0(\cdot; r)^{-1}$ and to $G_k(\cdot, w^2)$ for each fixed $w \in [0, 1]$, and then applying the analogous chord inequality in $z = w^2$ against the nonnegative weights $1 - w^2$ and $w^4$ (using $\omega_i > 0$), yields (5.2). $\square$

**Proposition 1 (Certified bound at $m = 1/10$).** *At $m = 1/10$, we have $\Phi(r) < \frac{97}{100}$ for all $r \ge 0$.*

*Proof.* At $m = 1/10$, the exact rational parameters in (3.1) are
$$
a = \frac{10}{11}, \qquad d = \frac{21}{121}, \qquad A = \frac{10}{21}, \qquad C = \frac{31}{231}, \qquad B = \frac{341}{441}, \qquad r_{\mathrm{crit}} := \frac{A}{a} = \frac{11}{21}.
$$
On any interval $[r_0, r_1] \subset [0, \infty)$, for every $r \in [r_0, r_1]$ we have $r^2 \ge r_0^2$, $(a r + A)^2 \ge (a r_0 + A)^2$, and $(a r - A)^2 \ge q_-$, where $q_- = (A - a r_1)^2$ if $r_1 \le r_{\mathrm{crit}}$, $q_- = (a r_0 - A)^2$ if $r_0 \ge r_{\mathrm{crit}}$, and $q_- = 0$ otherwise. Because all coefficients of $r^2$ and $(a r \pm A)^2$ in (4.3) are nonnegative, replacing $(r^2, (ar-A)^2, (ar+A)^2)$ by $(r_0^2, q_-, (ar_0+A)^2)$ gives lower bounds on $\mathcal{D}_0(\zeta_i; r)$ and $\widetilde\Delta_\pm(\zeta_i, z_j; r)$ at every grid node $(\zeta_i, z_j)$ simultaneously for all $r \in [r_0, r_1]$. Moreover, if $0 < \underline{s}_\pm \le \sqrt{\widetilde\Delta_\pm(\zeta_i, z_j; r)}$, then by coordinatewise monotonicity of $F_1$ and $F_2$ and (4.2),
$$
F_1(\widetilde\Delta_-, \widetilde\Delta_+) \le \frac{1}{2}\bigl(\underline{s}_-^{-3} + \underline{s}_+^{-3}\bigr),
\qquad
F_2(\widetilde\Delta_-, \widetilde\Delta_+) \le F_2(\underline{s}_-^2, \underline{s}_+^2) = \frac{2(\underline{s}_-^2 + \underline{s}_-\underline{s}_+ + \underline{s}_+^2)}{(\underline{s}_- + \underline{s}_+)\,\underline{s}_-^3 \underline{s}_+^3}.
$$
In addition, $r^2 + B \le r_1^2 + B$ on $[r_0, r_1]$.

The standalone Python script `verify.py` executes this bound using only exact `Fraction` and integer arithmetic (with `math.isqrt`, fixed-point scale $2^{80}$ for outward-rounded lower/upper bounds, and $2^{40}$ for $\underline{s}_\pm = \lfloor\sqrt{\underline{d}_\pm}\rfloor / 2^{40}$, where $\underline{d}_\pm \in \mathbb{Z}_{>0}$ (`dm`, `dp` in `verify.py`) satisfy $\underline{d}_\pm / 2^{80} \le \widetilde\Delta_\pm(\zeta_i, z_j; r)$ on $[r_0, r_1]$; zero floating-point operations and no external data). It encloses $\pi$ via Machin's identity $\pi = 16\arctan(1/5) - 4\arctan(1/239)$ using alternating-series partial sums (32/33 terms at $1/5$ and 12/13 terms at $1/239$), builds $n_s = 58$ rational $s$-nodes (uniform step $1/32$ together with the refinement nodes $1 - 2^{-k}$ and $1 - \frac{3}{2} 2^{-k}$ for $5 \le k \le 17$, deduplicated and sorted) and $n_w = 17$ uniform rational $w$-nodes (step $1/16$), checks the exactness of the nodal weights on affine functions, and verifies:
1. On $[0, 11/21]$, partitioned into $40$ equal subintervals: $\Phi(r) \le 0.96772267 < 97/100$.
2. On $[11/21, 100]$, partitioned into $162$ contiguous rational subintervals $[r_0, r_1]$ (each chosen so that the upper bound on $d^{-1/2}(I_0(r_0) + I_1(r_0))$ multiplied by $(r_1^2 + B)$ does not exceed $969/1000$, using monotonicity of $r^2$, $(ar-A)^2$, and $(ar+A)^2$ on $[11/21, \infty)$): $\Phi(r) \le 0.96899997 \le 969/1000 < 97/100$ (with maximum pointwise node upper bound $\le 0.95514091$ at $r = 11/21$).
3. On $[100, \infty)$, applying Lemma 6 with $R_0 = 100$ (where $d R_0^2 = 210000/121 > 341/441 = B$) and bounding $\lambda_{2+1}(10/11) \le 0.80196868$ by convex-chord interpolation of $v \mapsto (d + a^2 v)^{-1}$ ($v = s^2$) on $200$ equal subintervals of $[0, 1]$ in $s$ ($s_k = k/200$): $\Phi(r) \le 0.93061066 < 97/100$.

(As a consistency check on (4.6), the same script also encloses $\lambda_{2+1}$ via chord upper bounds and Jensen lower bounds at the weighted mean on each subinterval, confirming $\lambda_{2+1} \le 0.99994077 < 1$ at $m = 0.0735$ and $\lambda_{2+1} \ge 1.00000705 > 1$ at $m = 0.07349$.)

The exact output is recorded in `check_output.txt`. Since $[0, 11/21] \cup [11/21, 100] \cup [100, \infty) = [0, \infty)$, we conclude $\Phi(r) < 97/100$ for all $r \ge 0$. $\square$

---

## 6. Proof of Theorem 1

*Part 1.* Combine Lemma 4, Lemma 5, and Proposition 1 with $\Lambda = 97/100$ at $a_0 = 10/11$.

*Part 2.* Let $m \ge 1/10$, so $a = (m+1)^{-1} = \theta a_0 + (1 - \theta)\cdot 0$ with $\theta = \frac{11}{10}a \in (0, 1]$. For any $\mu > 0$ and $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, Lemma 2 (with $a_1 = a_0$, $a_2 = 0$, $a_3 = a$, and $\mu_1 = \mu_2 = \mu_3 = \mu$) together with Part 1 and $\Gamma_{0,\mu}(\xi) \ge T_{\mathrm{diag}}^{0,\mu}(\xi)$ yields
$$
\Gamma_{a,\mu}(\xi) \ge \theta\,\Gamma_{a_0,\mu}(\xi) + (1 - \theta)\,\Gamma_{0,\mu}(\xi) \ge \frac{3}{100}\theta\,T_{\mathrm{diag}}^{a_0,\mu}(\xi) + (1 - \theta)\,T_{\mathrm{diag}}^{0,\mu}(\xi). \tag{6.1}
$$
Since $D_{a_0,\mu}(s, q) \ge \sqrt{\mu}$ and $D_{0,\mu}(s, q) \ge \sqrt{\mu}$, and $\|\hat\xi\|_{L^2} = \|\xi\|_{L^2}$, (6.1) gives
$$
\Gamma_{a,\mu}(\xi) \ge \left(\frac{3}{100}\theta + 1 - \theta\right) 2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2 = \left(1 - \frac{97}{100}\theta\right) 2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2.
$$
Furthermore, by (2.3), $D_{a,\mu}(s, q)^2 \le \frac{9}{8}(s^2 + q^2 + \mu) = \frac{9}{8} D_{0,\mu}(s, q)^2$, and $D_{a_0,\mu}(s, q)^2 \ge \frac{1}{11}(s^2 + q^2) + \mu \ge \frac{1}{11}(s^2 + q^2 + \mu) \ge \frac{8}{99} D_{a,\mu}(s, q)^2$. Thus $D_{0,\mu} \ge \sqrt{\frac{8}{9}}\,D_{a,\mu} \ge c_0 D_{a,\mu}$ and $\frac{3}{100} D_{a_0,\mu} \ge c_0 D_{a,\mu}$ with $c_0 = \frac{3}{100}\sqrt{\frac{8}{99}}$. Substituting into (6.1) gives $\Gamma_{a,\mu}(\xi) \ge c_0 T_{\mathrm{diag}}^{a,\mu}(\xi)$. Note $c_0^2 = \frac{9}{10000}\cdot\frac{8}{99} = \frac{1}{13750} > \frac{1}{14400} = \bigl(\frac{1}{120}\bigr)^2$.

*Part 3.* Fix $m \ge 1/10$ and $\alpha \in \mathbb{R}$. By Lemma 1, the decomposition $u = w + G_{a,\mu}\xi$ is unique, so $D(F_\alpha)$ is a linear subspace and $F_\alpha$ is the quadratic form of a well-defined Hermitian (symmetric) sesquilinear form on $D(F_\alpha)$. Taking $\xi = 0$ shows $H^1_{\mathrm{as}}(\mathbb{R}^9) \subset D(F_\alpha)$, so $D(F_\alpha)$ is dense in $L^2_{\mathrm{as}}(\mathbb{R}^9)$.

For the lower bound, let $u \in D(F_\alpha)$. By (2.1), the $w$-term in $F_\alpha(u)$ is nonnegative for every $\mu > 0$. By Lemma 2, we may evaluate $F_\alpha(u)$ at any $\mu > 0$.
- If $\alpha \ge 0$, then $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge 0$ by Part 2, so $F_\alpha(u) \ge -\mu\|u\|_{L^2}^2$ for all $\mu > 0$. Letting $\mu \downarrow 0$ yields $F_\alpha(u) \ge 0$.
- If $\alpha < 0$, choose $\mu = \bigl(\frac{\alpha}{2\pi^2(1 - \frac{97}{100}\theta)}\bigr)^2 > 0$. Then $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge 0$ by Part 2, so $F_\alpha(u) \ge -\mu\|u\|_{L^2}^2$. Since $\theta \le 1$, $1 - \frac{97}{100}\theta \ge \frac{3}{100}$, giving $\frac{1}{2\pi^2(1 - \frac{97}{100}\theta)} \le \frac{50}{3\pi^2}$.

For closedness, fix $\mu = 1$ if $\alpha \ge 0$, and $\mu = \bigl(\frac{\alpha}{\pi^2 c_0}\bigr)^2 > 0$ if $\alpha < 0$. In the latter case, $\frac{c_0}{2} T_{\mathrm{diag}}^{a,\mu}(\xi) \ge \frac{c_0}{2}\cdot 2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2 = |\alpha|\,\|\xi\|_{L^2}^2$. Hence in both cases, Part 2 gives $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge \frac{c_0}{2} T_{\mathrm{diag}}^{a,\mu}(\xi)$. Combining (2.1), (2.3), and Lemma 1(2), there exist constants $0 < K_1 \le K_2 < \infty$ (depending only on $m, \alpha, \mu$) such that for every $v = w + G_{a,\mu}\xi \in D(F_\alpha)$,
$$
K_1\bigl(\|w\|_{H^1}^2 + \|\xi\|_{H^{1/2}}^2\bigr) \le F_\alpha(v) + \mu\|v\|_{L^2}^2 \le K_2\bigl(\|w\|_{H^1}^2 + \|\xi\|_{H^{1/2}}^2\bigr).
$$
Explicitly, we may take $K_1 = \min\bigl\{1 - a,\, \mu,\, 3\pi^2 c_0 \sqrt{\min(1-a, \mu)}\bigr\}$ and $K_2 = \max\bigl\{1 + 2a,\, \mu,\, 3|\alpha| + 6\pi^2\bigl(1 + 2(1-a)^{-3/2}\bigr)\sqrt{\max(9/8, \mu)}\bigr\}$. Now let $(u_n)$ be a sequence in $D(F_\alpha)$ with $\|u_n - u_k\|_{L^2} \to 0$ and $F_\alpha(u_n - u_k) \to 0$ as $n, k \to \infty$. Writing $u_n = w_n + G_{a,\mu}\xi_n$, the lower bound implies that $(w_n)$ is Cauchy in $H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $(\xi_n)$ is Cauchy in $H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. By completeness of these closed subspaces, $w_n \to w \in H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $\xi_n \to \xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. Put $u := w + G_{a,\mu}\xi \in D(F_\alpha)$. By Lemma 1(1),
$$
\|u_n - u\|_{L^2} \le \|w_n - w\|_{L^2} + \frac{3\pi}{\mu^{1/4}}\|\xi_n - \xi\|_{L^2} \to 0,
$$
and the upper bound (together with $F_\alpha(u_n - u) + \mu\|u_n - u\|_{L^2}^2 \ge 0$) gives $F_\alpha(u_n - u) \to 0$. Thus $F_\alpha$ is closed. By the first representation theorem for densely defined, closed, symmetric, bounded-from-below quadratic forms (as in [1, Sec. 2.1]), $F_\alpha$ uniquely determines a bounded-from-below self-adjoint Hamiltonian on $L^2_{\mathrm{as}}(\mathbb{R}^9)$. $\square$

---

## References

1. T. Moser and R. Seiringer, *Stability of a fermionic $N+1$ particle system with point interactions*, Commun. Math. Phys. **356** (2017), 329–355, doi:10.1007/s00220-017-2980-0, https://arxiv.org/abs/1609.08342.
2. X. Huang, Physics Commons submission #3286 (PC-4071, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/3286 (proof at https://github.com/xiaohuang-6/physics-commons-solutions-202612/blob/322e9c0227d7e5339a603e42d01fe17e645d809d/pc-4071-sharp-mass-ratio-threshold-for/proof.md).
3. X. Zhang and Z. Cui, Physics Commons submission #3324 (PC-4071, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/3324 (proof at https://github.com/DelicateNorman/pc-4071-impurity/blob/6b51716e708d1b816d2a264a9ca0e1268364f645/submission/proof.md).
4. B. Chen, Physics Commons submission #792 (PC-1130, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/792 (proof at https://github.com/bochencs/pc1130-fermion-stability-102/blob/2aca71dfedc6675e29e6e61564689b256924e703/Proof.md).
5. Z.-H. Liang and Y. Fan, Physics Commons submission #5181 (PC-1130, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/5181 (manuscript source at https://github.com/lzh210/fermionic-stability/tree/d5998bff926a5b1699957d0890698728ab9c7822/paper, `cartesian_model.tex` and `cartesian_rows.tex`).
