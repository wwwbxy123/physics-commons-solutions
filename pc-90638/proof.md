# Stability of the 3+1 Fermionic System with Point Interactions for All $m > 20/267$

## 1. Statement of the Result

Consider three identical spinless fermions of mass $1$ and one additional particle of mass $m > 0$ in $\mathbb{R}^3$, interacting pairwise between each fermion and the additional particle through zero-range point interactions with coupling parameter $\alpha \in \mathbb{R}$ (where $\alpha = -2\pi^2 / a_{\mathrm{sc}}$ for scattering length $a_{\mathrm{sc}}$; below we reserve $a$ for the dimensionless mass parameter $(m+1)^{-1}$).

We use the exact relative-coordinate quadratic form $F_\alpha$ of Moser and Seiringer [1, Eqs. (2.2)–(2.7)] with $N = 3$, after removal of the centre of mass. Throughout, $\hat f(p) = (2\pi)^{-d/2}\int_{\mathbb{R}^d} e^{-i p \cdot x} f(x)\,dx$ denotes the unitary Fourier transform on $L^2(\mathbb{R}^d)$, vector squares of real vectors denote squared Euclidean norms ($q^2 = |q|^2$), and the subscript $\mathrm{as}$ denotes antisymmetry under permutations of the $\mathbb{R}^3$ arguments. All Hilbert-space inner products $\langle \cdot, \cdot \rangle$ are conjugate-linear in the first argument and linear in the second, $|u\rangle\langle v|$ denotes the rank-one operator $f \mapsto \langle v, f\rangle u$, $\|\cdot\|_2$ denotes the Euclidean/operator norm, and $\|\cdot\|_F$ denotes the Hilbert–Schmidt (Frobenius) norm. We equip $H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$ with the norms
$$
\|w\|_{H^1}^2 = \int_{\mathbb{R}^9} (1 + q_1^2 + q_2^2 + q_3^2)\,|\hat w(q_1,q_2,q_3)|^2\,dq_1\,dq_2\,dq_3,
\qquad
\|\xi\|_{H^{1/2}}^2 = \int_{\mathbb{R}^6} (1 + s^2 + q^2)^{1/2}\,|\hat\xi(s,q)|^2\,ds\,dq.
$$

For $m > 0$, set $a := (m+1)^{-1} \in (0, 1)$. For any $a \in [0, 1)$ and $\mu \ge 0$, define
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
Since $2a = \frac{2}{m+1}$, $1 - a^2 = \frac{m(m+2)}{(m+1)^2}$, and $2a(1-a) = \frac{2m}{(m+1)^2}$, these match [1, Eqs. (2.2) and (2.7)] for $N = 3$. For $\mu > 0$ and $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, define $G_{a,\mu}\xi$ via [1, Eq. (2.4)]:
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
where, for $\mu \ge 0$,
$$
T_{\mathrm{diag}}^{a,\mu}(\xi) := \int_{\mathbb{R}^6} |\hat\xi(s, q)|^2 L_{a,\mu}(s, q)\,ds\,dq,
\qquad
T_{\mathrm{off}}^{a,\mu}(\xi) := 2 \int_{\mathbb{R}^9} \overline{\hat\xi(s, q)}\,\hat\xi(t, q)\,G_{a,\mu}(s, t, q)\,ds\,dt\,dq.
$$
Write $\Gamma_{a,\mu}(\xi) := T_{\mathrm{diag}}^{a,\mu}(\xi) + T_{\mathrm{off}}^{a,\mu}(\xi)$. Set
$$
m_0 := \frac{20}{267} \quad \left(\frac{1}{m_0} = \frac{267}{20} = 13.35\right),
\qquad
a_0 := \frac{1}{m_0 + 1} = \frac{267}{287}.
$$
Note that $m_0 < \frac{3}{40} = 0.0750$ (since $20 \cdot 40 = 800 < 801 = 3 \cdot 267$).

**Theorem 1.** *Let $N = 3$.*
1. *At $m = m_0 = 20/267$ ($a_0 = 267/287$), for every $\mu \ge 0$ and every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$,*
   $$
   \Gamma_{a_0, \mu}(\xi) \ge \Gamma_{a_0, 0}(\xi) \ge 0.
   $$
2. *For every $m > 20/267$ (equivalently, mass ratio $1/m < 13.35$), put $a := (m+1)^{-1} \in (0, a_0)$, $\theta := a/a_0 = \frac{1+m_0}{1+m} \in (0, 1)$, so that $1 - \theta = \frac{m - m_0}{m + 1} > 0$, and $c(m) := \frac{2\sqrt{2}}{3}(1 - \theta) > 0$. Then for every $\mu > 0$ and every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$,*
   $$
   \Gamma_{a,\mu}(\xi) \ge \sqrt{1 - \theta}\;2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2(\mathbb{R}^6)}^2
   \qquad\text{and}\qquad
   \Gamma_{a,\mu}(\xi) \ge c(m)\,T_{\mathrm{diag}}^{a,\mu}(\xi),
   $$
   *i.e., $T_{\mathrm{off}}^{a,\mu}(\xi) \ge -(1 - c(m))\,T_{\mathrm{diag}}^{a,\mu}(\xi)$.*
3. *Consequently, for every $m > 20/267$ and every $\alpha \in \mathbb{R}$, the form $F_\alpha$ is densely defined, symmetric, closed, and bounded from below on $D(F_\alpha) \subset L^2_{\mathrm{as}}(\mathbb{R}^9)$, satisfying*
   $$
   F_\alpha(u) \ge \begin{cases}
   0, & \alpha \ge 0, \\[4pt]
   -\dfrac{\alpha^2}{4\pi^4(1 - \theta)}\,\|u\|_{L^2(\mathbb{R}^9)}^2, & \alpha < 0,
   \end{cases}
   $$
   *for all $u \in D(F_\alpha)$, and defines a unique bounded-from-below self-adjoint Hamiltonian on $L^2_{\mathrm{as}}(\mathbb{R}^9)$. In particular, the $3+1$ system is stable for every $m \ge 0.0750$ (where $1 - \theta \ge 1/11481$), including $m = 0.08$ ($1 - \theta = 34/7209$) and $m = 0.1$ ($1 - \theta = 67/2937$).*

This resolves the stability milestones 1 ($m = 0.1$), 2 ($m = 0.08$), and 3 (every $m > 0.0750$) of PC-90638, extending the proved $3+1$ stability range from $m \ge 0.36$ [1], $m \ge 2/9$ (uniform in $N$) [4], and $m \ge 1/10$ [5] to $m > 20/267 \approx 0.074906$, close to the numerical four-body Efimov threshold $1/m_c \simeq 13.384$ ($m_c \approx 0.0747$) of Castin, Mora, and Pricoupenko [2]. No claim is made here about instability or the sharp value of $m_c$.

**Overview and attribution.** Section 2 reproduces the well-definedness, $\mu$-independence, and joint concavity of $\Gamma_{a,\mu}$ in $(a, \mu)$ from [5] (adapting [3] from $2+2$ to $3+1$), together with the $\mu_1 \downarrow 0$ limit reducing Theorem 1 to $\Gamma_{a_0, 0} \ge 0$. Section 3 performs the Mellin transform in $|q|$ and the centered-fiber parity and partial-wave decomposition of [1], constructs an explicit holomorphic Laplace/power-series feature map (reproducing kernel) for each partial wave $g_\ell$ on a complex domain $\Omega$, and proves closed-form $2+1$ norm bounds $\lambda_1, \lambda_3$ and $\lambda_5 \le q_a^2 \lambda_3$. Section 4 derives the body-fixed $SO(3) \times \text{parity}$ decomposition into sectors $(L, P)$, proves that $S = 0$ dominates all $S \in \mathbb{R}$ in the critical $L^P = 1^+$ sector, and establishes the 3D Peter–Weyl Hilbert–Schmidt trace identity directly from the feature maps. Section 5 proves a Faddeev–Sherman–Morrison reduction (retaining a single rank-one repulsive vector from the even kernel $\mathcal{K}_e$ in $L^P = 1^+$), a two-sided finite-rank Loewner bound on the singular $p$-wave resolvent $T_1 = K_1(I - K_1)^{-1}$ (where $(1 - \lambda_1)^{-1} \approx 74.59$ at $m_0$), and Nyström lower bounds on $K_\ell$. Section 6 proves weighted Cauchy–Schwarz trace bounds controlling all infinite-dimensional remainders. Section 7 proves all analytic quadrature, Chebyshev interpolation, complex-strip, contour-shift, and truncation-tail error bounds. Section 8 records the certified ball-arithmetic verification executed by `verify.py` (using `python-flint` `arb`, zero Python floating-point operations, and an integer-only candidate certificate `cert.json`), and Section 9 completes the proof of Theorem 1. Every step is proved independently below; no earlier computer-checked bound is used.

---

## 2. Preliminaries, Shift Independence, and Concavity

For $a \in [0, 1)$ and $\mu \ge 0$, we have $E_a(q_1, q_2, q_3) = (1 - a)(q_1^2 + q_2^2 + q_3^2) + a(q_1 + q_2 + q_3)^2$, so since $0 \le (q_1 + q_2 + q_3)^2 \le 3(q_1^2 + q_2^2 + q_3^2)$,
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
We also use the radial integral, valid for all $P \ge 0$ and $Q > 0$:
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
Suppose $G_{a,\mu}\xi \in H^1(\mathbb{R}^9)$. By (2.1), $\int_{\mathbb{R}^9} |\Xi(\xi)|^2 (E_a + \mu)^{-1}\,dq_1\,dq_2\,dq_3 = \int_{\mathbb{R}^9} (E_a+\mu)|\widehat{G_{a,\mu}\xi}|^2\,dq_1\,dq_2\,dq_3 < \infty$. Since $\int_{\mathbb{R}^9} (1+q_1^2)^{-2}|\hat\xi(q_2,q_3)|^2\,dq_1\,dq_2\,dq_3 = \pi^2\|\xi\|_{L^2}^2 < \infty$ by (2.4) (and symmetrically for $\hat\xi(q_3,q_1)$), for a.e. $(q_1,q_2) \in \mathbb{R}^6$ both $q_3 \mapsto \hat\xi(q_2,q_3)$ and $q_3 \mapsto \hat\xi(q_3,q_1)$ belong to $L^2(\mathbb{R}^3, dq_3)$, hence to $L^2(\mathbb{R}^3, (E_a+\mu)^{-1}dq_3)$ because $E_a + \mu \ge \mu > 0$. Subtracting them from $\Xi(\xi)$ shows that $|\hat\xi(q_1,q_2)|^2 \int_{\mathbb{R}^3} (|q_3 + a(q_1+q_2)|^2 + D_{a,\mu}(q_1,q_2)^2)^{-1}\,dq_3 < \infty$. Since the integral diverges, $\hat\xi = 0$ a.e., so $\xi = 0$.

(2) For $s, t \in \mathbb{R}^3 \setminus \{0\}$, AM–GM gives $2|\hat\xi(s,q)|\,|\hat\xi(t,q)| \le |\hat\xi(s,q)|^2 \frac{s^2}{t^2} + |\hat\xi(t,q)|^2 \frac{t^2}{s^2}$. By (2.1), $G_{a,\mu}(s,t,q) \le (1-a)^{-1}(s^2+t^2)^{-1}$. By Tonelli, symmetry in $(s, t)$, and (2.4) with $P = 0$, $Q = |s|$,
$$
2\int_{\mathbb{R}^9} |\hat\xi(s,q)|\,|\hat\xi(t,q)|\,G_{a,\mu}(s,t,q)\,ds\,dt\,dq
\le \frac{2}{1-a}\int_{\mathbb{R}^6} |\hat\xi(s,q)|^2 s^2 \frac{2\pi^2}{|s|}\,ds\,dq
= \frac{4\pi^2}{1-a}\int_{\mathbb{R}^6} |s|\,|\hat\xi(s,q)|^2\,ds\,dq.
$$
By (2.3), $|s| \le (1-a)^{-1/2} D_{a,\mu}(s,q)$ and $T_{\mathrm{diag}}^{a,\mu}(\xi) < \infty$ for $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. Swapping $s$ and $t$ sends $T_{\mathrm{off}}^{a,\mu}(\xi)$ to its complex conjugate, so it is real. $\square$

**Lemma 2 (Joint concavity in $(a, \mu)$ and independence of $\mu$).** *Let $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, $\theta \in [0, 1]$, and $(a_k, \mu_k) \in [0, 1) \times (0, \infty)$ for $k = 1, 2, 3$, with $a_3 = \theta a_1 + (1-\theta)a_2$ and $\mu_3 \ge \theta \mu_1 + (1-\theta)\mu_2$. Put $M_k := E_{a_k} + \mu_k$ and $\Delta := \theta M_1^{-1} + (1-\theta) M_2^{-1} - M_3^{-1} \ge 0$. Then*
$$
3\bigl(\Gamma_{a_3,\mu_3}(\xi) - \theta\Gamma_{a_1,\mu_1}(\xi) - (1-\theta)\Gamma_{a_2,\mu_2}(\xi)\bigr) = \int_{\mathbb{R}^9} |\Xi(\xi)|^2 \Delta\,dq_1\,dq_2\,dq_3 \ge 0. \tag{2.5}
$$
*In particular, for each $a \in (0, 1)$ and $\alpha \in \mathbb{R}$, both $D(F_\alpha)$ and $F_\alpha(u)$ are independent of $\mu > 0$. Moreover, $\Gamma_{0,\mu}(\xi) \ge T_{\mathrm{diag}}^{0,\mu}(\xi)$ for all $\mu > 0$, and for every $a_1 \in (0, 1)$ and $\mu > 0$:*
$$
\Gamma_{a_1, \mu}(\xi) \ge \Gamma_{a_1, 0}(\xi),
\qquad
\Gamma_{\theta a_1, \mu}(\xi) \ge \theta\,\Gamma_{a_1, 0}(\xi) + (1 - \theta)\,T_{\mathrm{diag}}^{0, \mu/(1-\theta)}(\xi) \quad (\theta \in (0, 1)). \tag{2.6}
$$

*Proof.* Because $E_a$ is affine in $a$, $M_3 \ge \theta M_1 + (1-\theta) M_2 > 0$. Since $x \mapsto x^{-1}$ and $x \mapsto e^{-\tau x}$ ($\tau > 0$) are convex and decreasing on $(0, \infty)$, both $\Delta$ and $\theta e^{-\tau M_1} + (1-\theta)e^{-\tau M_2} - e^{-\tau M_3}$ are nonnegative pointwise. Fix $(q_1, q_2) \in \mathbb{R}^6$ and put $D_k := D_{a_k,\mu_k}(q_1, q_2) > 0$. By (2.2), $D_3^2 = \min_{q_3} M_3 \ge \theta D_1^2 + (1-\theta) D_2^2$, so $\theta e^{-\tau D_1^2} + (1-\theta)e^{-\tau D_2^2} - e^{-\tau D_3^2} \ge 0$. Using $M_k^{-1} = \int_0^\infty e^{-\tau M_k}\,d\tau$, Tonelli's theorem, and translation invariance $\int_{\mathbb{R}^3} e^{-\tau |q_3 + a_k(q_1+q_2)|^2}\,dq_3 = \int_{\mathbb{R}^3} e^{-\tau t^2}\,dt$, we obtain
$$
\begin{aligned}
\int_{\mathbb{R}^3} \Delta(q_1,q_2,q_3)\,dq_3
&= \int_0^\infty \int_{\mathbb{R}^3} e^{-\tau t^2}\bigl(\theta e^{-\tau D_1^2} + (1-\theta)e^{-\tau D_2^2} - e^{-\tau D_3^2}\bigr)\,dt\,d\tau \\
&= \int_{\mathbb{R}^3} \left[\theta\left(\frac{1}{t^2+D_1^2} - \frac{1}{t^2+D_3^2}\right) + (1-\theta)\left(\frac{1}{t^2+D_2^2} - \frac{1}{t^2+D_3^2}\right)\right] dt \\
&= 2\pi^2\bigl(D_3 - \theta D_1 - (1-\theta)D_2\bigr),
\end{aligned}
$$
applying (2.4) to each separately integrable difference $\frac{D_3^2 - D_k^2}{(t^2+D_k^2)(t^2+D_3^2)}$. Hence each $|\hat\xi(q_i,q_j)|^2 \Delta$ is integrable on $\mathbb{R}^9$, and every cross term $\overline{\hat\xi(q_2,q_3)}\hat\xi(q_3,q_1) \Delta$ is integrable by Lemma 1(2) (since $0 \le \Delta \le \theta M_1^{-1} + (1-\theta)M_2^{-1}$). Expanding $|\Xi(\xi)|^2$ with $\Xi(\xi) = \hat\xi(q_2,q_3) + \hat\xi(q_3,q_1) + \hat\xi(q_1,q_2)$, using $\hat\xi(q_3,q_1) = -\hat\xi(q_1,q_3)$ and permutation symmetry of $\Delta$, gives
$$
\int_{\mathbb{R}^9} |\Xi(\xi)|^2 \Delta\,dq_1\,dq_2\,dq_3
= 3\int_{\mathbb{R}^9} |\hat\xi(q_1,q_2)|^2 \Delta\,dq_1\,dq_2\,dq_3 - 6\int_{\mathbb{R}^9} \overline{\hat\xi(s,q)}\,\hat\xi(t,q)\,\Delta(s,t,q)\,ds\,dt\,dq,
$$
which equals the left-hand side of (2.5).

For $\mu$-independence, fix $a \in (0, 1)$, $0 < \mu_1 \le \mu_3$, and take $a_1 = a_2 = a_3 = a$, $\theta = 1$, $\mu_2 = \mu_1$. Put $\delta := \mu_3 - \mu_1$ and $\zeta := G_{a,\mu_1}\xi - G_{a,\mu_3}\xi$, so $\hat\zeta = \Delta\Xi(\xi)$ with $\Delta = \delta/(M_1 M_3)$. Since $M_3 \Delta^2 = \frac{\delta}{M_1} \Delta \le \frac{\delta}{\mu_1} \Delta$, (2.5) and (2.1) imply $\zeta \in H^1_{\mathrm{as}}(\mathbb{R}^9)$. Thus $u = w_1 + G_{a,\mu_1}\xi$ with $w_1 \in H^1_{\mathrm{as}}(\mathbb{R}^9)$ if and only if $u = w_3 + G_{a,\mu_3}\xi$ with $w_3 = w_1 + \zeta \in H^1_{\mathrm{as}}(\mathbb{R}^9)$. Using $M_3 = M_1 + \delta$, $M_3 \hat\zeta = \delta\widehat{G_{a,\mu_1}\xi}$, $M_3 \Delta^2 + \Delta = \frac{\delta}{M_1^2}$, and (2.5), the difference between $F_\alpha(u)$ evaluated at $\mu_3$ and at $\mu_1$ is
$$
\delta\bigl(\|w_1\|_{L^2}^2 - \|u\|_{L^2}^2\bigr) + 2\delta\operatorname{Re}\langle w_1, G_{a,\mu_1}\xi\rangle_{L^2} + \delta\|G_{a,\mu_1}\xi\|_{L^2}^2 = 0.
$$

At $a = 0$, $G_{0,\mu}(s,t,q) = \int_0^\infty e^{-\tau(q^2+\mu)} e^{-\tau s^2} e^{-\tau t^2}\,d\tau$. By Lemma 1(2) and Fubini's theorem,
$$
T_{\mathrm{off}}^{0,\mu}(\xi) = 2\int_{\mathbb{R}^3} dq \int_0^\infty e^{-\tau(q^2+\mu)} \left|\int_{\mathbb{R}^3} e^{-\tau s^2}\hat\xi(s,q)\,ds\right|^2 d\tau \ge 0,
$$
so $\Gamma_{0,\mu}(\xi) \ge T_{\mathrm{diag}}^{0,\mu}(\xi)$.

Finally, for $a_1 \in (0, 1)$ and $0 < \varepsilon \le 1$, we have $0 \le D_{a_1, \varepsilon} \le D_{a_1, 1}$ and $0 \le G_{a_1, \varepsilon} \le G_{a_1, 0}$ (with $G_{a_1, 0}(s, t, q) < \infty$ a.e.). By (2.3), Lemma 1(2) at $\mu = 0$, and dominated convergence, $\lim_{\varepsilon \downarrow 0} \Gamma_{a_1, \varepsilon}(\xi) = \Gamma_{a_1, 0}(\xi)$. Applying (2.5) with $\theta = 1$, $a_1 = a_2 = a_3$, $\mu_1 = \mu_2 = \varepsilon \in (0, \mu)$, $\mu_3 = \mu$, and letting $\varepsilon \downarrow 0$ yields the first inequality in (2.6). For $\theta \in (0, 1)$ and $0 < \varepsilon < \mu/\theta$, setting $\mu_2 := (\mu - \theta\varepsilon)/(1-\theta) > 0$, applying (2.5) with $(a_1, \varepsilon)$, $(0, \mu_2)$, and $(\theta a_1, \mu)$, bounding $\Gamma_{0, \mu_2} \ge T_{\mathrm{diag}}^{0, \mu_2}$, and letting $\varepsilon \downarrow 0$ (using monotone convergence as $\mu_2 \uparrow \mu/(1-\theta)$) yields the second inequality in (2.6). $\square$

---

## 3. Mellin Transform, Partial Waves, and Holomorphic Feature Maps

Throughout Sections 3–8, fix $a \in (0, 1)$ (specialized to $a = a_0 = 267/287$, $m_0 = 20/267$, in Section 8; the letter $m$ is therefore free to denote integer indices and magnetic quantum numbers in Sections 4–8). Define
$$
d := 1 - a^2, \qquad A := \frac{a}{1 + a}, \qquad C := \frac{(1 - a)(1 + 2a)}{1 + a}, \qquad B := \frac{C}{d}, \qquad q_a := \frac{a}{1 + \sqrt{d}} \in (0, 1). \tag{3.1}
$$
At $m_0 = 20/267$, the exact rational values are
$$
a_0 = \frac{267}{287}, \qquad d = \frac{11080}{82369}, \qquad A = \frac{267}{554}, \qquad C = \frac{8210}{79499}, \qquad B = \frac{235627}{306916}. \tag{3.2}
$$
Put $D(u) := \sqrt{d\,u^2 + C}$ for $u \in \mathbb{R}^3$. For any $\hat q \in S^2$ and $u, v \in \mathbb{R}^3$, using $A(1 + a) = a$ gives $1 + 2A^2(1+a) - 4aA = 1 - 2aA = C$ and $(1-a)(1 + a + A^2(1+a) - 2aA) = (1-a)(1 + a - aA) = C$, so
$$
E_a(u - A\hat q, v - A\hat q, \hat q) = u^2 + v^2 + 2a\,u\cdot v + C,
\qquad
D_{a,0}(u - A\hat q, \hat q) = D(u). \tag{3.3}
$$

### 3.1. Mellin reduction to $S \ge 0$

Let $\mathcal{H}_0 := L^2(\mathbb{R}^3 \times S^2, ds\,d\hat q)$, where $d\hat q$ is the standard surface measure on $S^2$ (total area $4\pi$). Define the fiberwise exchange operator $\mathcal{K}_{\mathrm{ex}}$ on $\mathcal{H}_0$ by
$$
(\mathcal{K}_{\mathrm{ex}} f)(s, \hat q) := \int_{\mathbb{R}^3} \mathcal{K}_{\mathrm{ex}}(s, t; \hat q)\,f(t, \hat q)\,dt,
\qquad
\mathcal{K}_{\mathrm{ex}}(s, t; \hat q) := \frac{G_{a,0}(s, t, \hat q)}{L_{a,0}(s, \hat q)^{1/2} L_{a,0}(t, \hat q)^{1/2}}.
$$
By Cauchy–Schwarz applied to $g_1(s) := L_{a,0}(s, \hat q)^{-1/2}|f(s, \hat q)|$ and $g_2(t) := L_{a,0}(t, \hat q)^{-1/2}|h(t, \hat q)|$ on each $\hat q$-fiber, using (2.1), (2.3), and (2.4) as in Lemma 1(2),
$$
\iint_{\mathbb{R}^6} |f(s,\hat q)|\,|h(t,\hat q)|\,\mathcal{K}_{\mathrm{ex}}(s,t;\hat q)\,ds\,dt
\le \left(\iint_{\mathbb{R}^6} g_1(s)^2 \frac{s^2}{t^2} G_{a,0}(s,t,\hat q)\,ds\,dt\right)^{1/2}
    \left(\iint_{\mathbb{R}^6} g_2(t)^2 \frac{t^2}{s^2} G_{a,0}(s,t,\hat q)\,ds\,dt\right)^{1/2}
\le \frac{\|f(\cdot,\hat q)\|_{L^2}\|h(\cdot,\hat q)\|_{L^2}}{(1-a)^{3/2}}.
$$
Hence $\mathcal{K}_{\mathrm{ex}}$ is a bounded self-adjoint operator on $\mathcal{H}_0$ with $\|\mathcal{K}_{\mathrm{ex}}\|_2 \le (1-a)^{-3/2}$.

For $u, v \in \mathbb{R}^3$, set
$$
K_+(u, v) := \frac{1}{2\pi^2 D(u)^{1/2} D(v)^{1/2}\,(u^2 + v^2 - 2a\,u\cdot v + C)},
\qquad
K_e(u, v) := \frac{K_+(u, v) + K_+(u, -v)}{2},
\qquad
K_o(u, v) := \frac{K_+(u, v) - K_+(u, -v)}{2}.
$$
By (3.3), $\mathcal{K}_{\mathrm{ex}}(s, t; \hat q) = K_+(s + A\hat q, -(t + A\hat q)) = K_e(s + A\hat q, t + A\hat q) - K_o(s + A\hat q, t + A\hat q)$. Let $\mathcal{K}_+, \mathcal{K}_e, \mathcal{K}_o$ be the corresponding bounded self-adjoint fiberwise operators on $\mathcal{H}_0$, so $\mathcal{K}_{\mathrm{ex}} = \mathcal{K}_e - \mathcal{K}_o$. Because $K_e$ and $K_o$ are respectively even and odd under $u \mapsto -u$ (i.e., $s \mapsto -s - 2A\hat q$), $\mathcal{K}_e \mathcal{K}_o = \mathcal{K}_o \mathcal{K}_e = 0$.

For each $S \in \mathbb{R}$, define $\mathcal{S}_S$ on $\mathcal{H}_0$ (for $s \ne 0$, with $\hat s := s/|s|$) by
$$
(\mathcal{S}_S f)(s, \hat q) := -|s|^{-3} e^{i S \ln |s|} f\bigl(\hat q / |s|, \hat s\bigr),
\qquad
P_S := \frac{1}{2}(I + \mathcal{S}_S). \tag{3.4}
$$
Under the unitary map $\mathcal{H}_0 \to L^2(\mathbb{R} \times S^2 \times S^2, dx\,d\hat s\,d\hat q)$ given by $\tilde f(x, \hat s, \hat q) = e^{3x/2} f(e^x \hat s, \hat q)$, we have $(\mathcal{S}_S \tilde f)(x, \hat s, \hat q) = -e^{i S x} \tilde f(-x, \hat q, \hat s)$. Clearly $\mathcal{S}_S$ is unitary and $\mathcal{S}_S^2 = I$, so $\mathcal{S}_S^* = \mathcal{S}_S$ and $P_S$ is an orthogonal projection.

**Lemma 3 (Mellin reduction).** *If $2 P_S (\mathcal{K}_o - \mathcal{K}_e) P_S \le I$ on $\mathcal{H}_0$ for every $S \ge 0$, then $\Gamma_{a, 0}(\xi) \ge 0$ for every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$.*

*Proof.* Let $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$ and set $F(s, q) := L_{a,0}(s, q)^{1/2} \hat\xi(s, q)$. Since $L_{a,0}(s, q) = L_{a,0}(q, s) > 0$ a.e., $F \in L^2_{\mathrm{as}}(\mathbb{R}^6)$ with $\|F\|_{L^2}^2 = T_{\mathrm{diag}}^{a,0}(\xi)$. Putting $q = e^\lambda \hat q$ and $s = e^\lambda \tilde s$ ($ds\,dq = e^{6\lambda} d\lambda\,d\tilde s\,d\hat q$), the function $\widetilde F(\lambda; \tilde s, \hat q) := e^{3\lambda} F(e^\lambda \tilde s, e^\lambda \hat q)$ lies in $L^2(\mathbb{R}, d\lambda; \mathcal{H}_0)$ with $\|\widetilde F\|^2 = \|F\|_{L^2}^2$. By homogeneity $L_{a,0}(e^\lambda \tilde s, e^\lambda \hat q) = e^\lambda L_{a,0}(\tilde s, \hat q)$ and $G_{a,0}(e^\lambda \tilde s, e^\lambda \tilde t, e^\lambda \hat q) = e^{-2\lambda} G_{a,0}(\tilde s, \tilde t, \hat q)$, Lemma 1(2) and Fubini's theorem give
$$
\Gamma_{a,0}(\xi) = \int_{\mathbb{R}} \Bigl(\|\widetilde F(\lambda)\|_{\mathcal{H}_0}^2 + 2\langle \widetilde F(\lambda), \mathcal{K}_{\mathrm{ex}} \widetilde F(\lambda)\rangle_{\mathcal{H}_0}\Bigr)\,d\lambda.
$$
Let $f_S := (2\pi)^{-1/2} \int_{\mathbb{R}} e^{-i S \lambda} \widetilde F(\lambda)\,d\lambda$ be the unitary Fourier–Plancherel transform of $\widetilde F$ in $L^2(\mathbb{R}, dS; \mathcal{H}_0)$. Since $\mathcal{K}_{\mathrm{ex}}$ is bounded and independent of $\lambda$, Plancherel's theorem yields
$$
\Gamma_{a,0}(\xi) = \int_{\mathbb{R}} \Bigl(\|f_S\|_{\mathcal{H}_0}^2 - 2\langle f_S, (\mathcal{K}_o - \mathcal{K}_e) f_S\rangle_{\mathcal{H}_0}\Bigr)\,dS.
$$
Antisymmetry of $F$ gives $\widetilde F(\lambda; s, \hat q) = -|s|^{-3} \widetilde F(\lambda + \ln |s|; \hat q/|s|, \hat s)$ a.e. For a.e. $(s, \hat q)$ with $s \ne 0$, $\lambda \mapsto \widetilde F(\lambda; s, \hat q)$ is in $L^2(\mathbb{R})$, and the 1D Fourier–Plancherel transform turns translation $\lambda \mapsto \lambda + \ln|s|$ into multiplication by $e^{i S \ln|s|}$; hence $f_S = \mathcal{S}_S f_S = P_S f_S$ in $\mathcal{H}_0$ for a.e. $S \in \mathbb{R}$. Finally, for $S < 0$, complex conjugation satisfies $\overline{\mathcal{S}_S f} = \mathcal{S}_{-S} \bar f$ and preserves $\mathcal{K}_{\mathrm{ex}}$ (whose kernel is real), so $2 P_{-S}(\mathcal{K}_o - \mathcal{K}_e) P_{-S} \le I$ implies $2 P_S(\mathcal{K}_o - \mathcal{K}_e) P_S \le I$. Thus the integrand is nonnegative for a.e. $S \in \mathbb{R}$. $\square$

### 3.2. Partial waves, $\Phi_\ell$, and the holomorphic feature map on $\Omega$

For each integer $\ell \ge 0$ and $u \in (-1, 1)$, define
$$
\Phi_\ell(u) := \int_{-1}^1 \frac{(1 - t^2)^\ell}{(1 - u t)^{\ell+1}}\,dt,
\qquad
\beta_{\ell, k} := \int_{-1}^1 (1 - t^2)^\ell t^{2k}\,dt \quad (k \ge 0). \tag{3.5}
$$
Expanding $(1 - u t)^{-(\ell+1)} = \sum_{n=0}^\infty \binom{\ell+n}{n} u^n t^n$ (uniformly on $t \in [-1, 1]$ for $|u| < 1$), odd powers vanish and $\Phi_\ell(u) = \sum_{k=0}^\infty c_{\ell, k} u^{2k}$ with $c_{\ell, k} = \binom{\ell+2k}{2k} \beta_{\ell, k} > 0$. Using the Beta integral $\beta_{\ell, k} = B(k + \frac{1}{2}, \ell + 1) = \frac{\Gamma(k+1/2)\,\ell!}{\Gamma(k+\ell+3/2)}$, we have
$$
c_{\ell, 0} = \frac{2^{2\ell+1}(\ell!)^2}{(2\ell+1)!},
\qquad
\frac{c_{\ell, k+1}}{c_{\ell, k}} = \frac{(\ell + 2k + 1)(\ell + 2k + 2)}{2(k + 1)(2\ell + 2k + 3)}. \tag{3.6}
$$
For $\ell \ge 1$ and all $k \ge K$, since $\frac{\ell+2k+2}{2\ell+2k+3} < 1$ and $\frac{\ell+2k+1}{2k+2} = 1 + \frac{\ell-1}{2k+2}$ is nonincreasing in $k$, we have $\frac{c_{\ell, k+1}}{c_{\ell, k}} \le r_{\ell, K} := \frac{\ell + 2K + 1}{2K + 2}$. Hence whenever $r_{\ell, K} u^2 < 1$,
$$
0 \le \sum_{k=K}^\infty c_{\ell, k} u^{2k} \le \frac{c_{\ell, K} u^{2K}}{1 - r_{\ell, K} u^2}. \tag{3.7}
$$
For $\ell = 1$, (3.6) gives $c_{1, k} = \frac{4}{2k+3}$ (strictly decreasing, $r_{1, K} = 1$) and $\Phi_1(u) = \frac{4(\operatorname{artanh} u - u)}{u^3}$ for $0 < |u| < 1$. Moreover, for $z = 1/u > 1$, let $Q_\ell(z) := \frac{1}{2}\int_{-1}^1 \frac{P_\ell(t)}{z - t}\,dt$. Applying Rodrigues' formula $P_\ell(t) = \frac{(-1)^\ell}{2^\ell \ell!}\frac{d^\ell}{dt^\ell}(1 - t^2)^\ell$ and integrating by parts $\ell$ times (all boundary terms vanish) gives
$$
Q_\ell(z) = \frac{1}{2^{\ell+1}}\int_{-1}^1 \frac{(1 - t^2)^\ell}{(z - t)^{\ell+1}}\,dt = (2z)^{-(\ell+1)} \Phi_\ell(1/z), \tag{3.8}
$$
so $\Phi_\ell(u) = (2z)^{\ell+1} Q_\ell(z)$. Directly, $Q_0(z) = \operatorname{artanh}(1/z)$ and $Q_1(z) = z Q_0(z) - 1$; for $\ell \ge 1$, dividing $(\ell+1)P_{\ell+1}(t) = (2\ell+1)t P_\ell(t) - \ell P_{\ell-1}(t)$ by $z - t$ and using $\frac{t}{z-t} = \frac{z}{z-t} - 1$ and $\int_{-1}^1 P_\ell(t)\,dt = 0$ yields $(\ell+1)Q_{\ell+1}(z) = (2\ell+1)z Q_\ell(z) - \ell Q_{\ell-1}(z)$. Note also that $\Phi_\ell$ is strictly increasing on $[0, 1)$.

For any $z > 1$, put $q(z) := z - \sqrt{z^2 - 1} = (z + \sqrt{z^2 - 1})^{-1} \in (0, 1)$. Since $q + q^{-1} = 2z$, we have $2q(z - t) - (1 - t^2) = (t - q)^2 \ge 0$, so
$$
0 \le \frac{1 - t^2}{2(z - t)} \le q(z) \qquad \forall t \in [-1, 1]. \tag{3.9}
$$
Note that $q(z)$ is strictly decreasing in $z > 1$, and $q(1/a) = q_a$.

For $r = e^y, r' = e^{y'} > 0$ and $\ell \ge 0$, define the 1D radial partial-wave kernel $K_\ell(y, y')$ and reduced kernel $g_\ell(r^2, r'^2)$ by
$$
g_\ell(r^2, r'^2) := \frac{a^\ell}{\pi (d r^2 + C)^{1/4}(d r'^2 + C)^{1/4}} \int_{-1}^1 \frac{(1 - t^2)^\ell}{(r^2 + r'^2 + C - 2a r r' t)^{\ell+1}}\,dt,
\qquad
K_\ell(y, y') := (r r')^{\ell + 3/2} g_\ell(r^2, r'^2). \tag{3.10}
$$
Equivalently, putting $X := r^2 + r'^2 + C$, $g_\ell(r^2, r'^2) = \frac{a^\ell}{\pi (d r^2 + C)^{1/4}(d r'^2 + C)^{1/4}} X^{-(\ell+1)} \Phi_\ell(2a r r'/X)$, and by (3.8),
$$
(r r')^{-3/2} K_\ell(y, y') = \frac{1}{\pi (d r^2 + C)^{1/4}(d r'^2 + C)^{1/4}} \int_{-1}^1 \frac{P_\ell(t)}{X - 2a r r' t}\,dt = 2\pi \int_{-1}^1 K_+(r e_3, r'(\sqrt{1-t^2}\,e_1 + t e_3))\,P_\ell(t)\,dt. \tag{3.11}
$$

Define the open complex domain
$$
\Omega := \bigl\{ w \in \mathbb{C} : 2\operatorname{Re} w + C > 2a |w| \bigr\}. \tag{3.12}
$$
Note that $\Omega$ is invariant under complex conjugation, contains $[0, \infty)$ (since $a < 1$ and $C > 0$), and satisfies $\operatorname{Re}(d w + C) > (1 - d/2) C > 0$ for all $w \in \Omega$, so the principal branch $(d w + C)^{-1/4}$ is holomorphic on $\Omega$.

**Lemma 4 (Partial-wave monotonicity, $2+1$ norms, and holomorphic feature map).**
1. *For all $y, y' \in \mathbb{R}$ and $\ell \ge 0$, putting $z := (e^{2y} + e^{2y'} + C)/(2a e^{y+y'}) > 1/a$, we have $0 < K_{\ell+1}(y, y') \le q(z)\,K_\ell(y, y') \le q_a\,K_\ell(y, y')$. Consequently, for all $u, v \in \mathbb{R}^3$,*
   $$
   K_+(u, v) = \sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi}\,|u|^\ell |v|^\ell P_\ell(\hat u \cdot \hat v)\,g_\ell(u^2, v^2) \tag{3.13}
   $$
   *(with the $\ell \ge 1$ terms interpreted as $0$ when $u = 0$ or $v = 0$), converging absolutely and uniformly on $\mathbb{R}^3 \times \mathbb{R}^3$.*
2. *For each $\ell \ge 0$, the integral operator $K_\ell$ on $L^2(\mathbb{R}, dy)$ is bounded, self-adjoint, and satisfies $\|K_\ell\|_2 \le \lambda_\ell := \int_{\mathbb{R}} K_\ell^{(0)}(u)\,du$, where $K_\ell^{(0)}(u) := \frac{1}{2\pi\sqrt{d}}\int_{-1}^1 \frac{P_\ell(t)}{\cosh u - a t}\,dt$. With $\theta_0 := \arcsin a$, $I_1 := \sin\theta_0 - \theta_0\cos\theta_0$, and $I_3 := \frac{3}{4} I_1 - \frac{1}{36}(\sin 3\theta_0 - 3\theta_0\cos 3\theta_0)$, we have*
   $$
   \lambda_1 = \frac{2}{\pi a^2}\left(\frac{a}{\sqrt{d}} - \arcsin a\right),
   \qquad
   \lambda_3 = \frac{2}{\pi\sqrt{d}}\left(\frac{5}{2}\frac{I_3}{a^4} - \frac{3}{2}\frac{I_1}{a^2}\right),
   \qquad
   \lambda_{\ell+1} \le q_a \lambda_\ell \;\; (\ell \ge 0). \tag{3.14}
   $$
3. *For each $\ell \ge 0$, let $\mathcal{F}_\ell := \ell^2(\mathbb{Z}_{\ge 0}; L^2((0, \infty), d\sigma))$ and define $\varphi_\ell : \Omega \to \mathcal{F}_\ell$ by*
   $$
   \varphi_{\ell, k}(w; \sigma) := \left(\frac{a^\ell \beta_{\ell, k}}{\pi\,\ell!\,(2k)!}\right)^{1/2} (2a\sigma)^k \sigma^{\ell/2} e^{-\sigma C/2}\,\frac{w^k e^{-\sigma w}}{(d w + C)^{1/4}}.
   $$
   *Then $\varphi_\ell(w) \in \mathcal{F}_\ell$ for all $w \in \Omega$, $\varphi_\ell(\bar w) = \overline{\varphi_\ell(w)}$, $g_\ell$ extends to a holomorphic function on $\Omega \times \Omega$ given by $g_\ell(w_1, w_2) = \langle \varphi_\ell(\bar w_2), \varphi_\ell(w_1)\rangle_{\mathcal{F}_\ell}$, and for every $w \in \Omega$,*
   $$
   \|\varphi_\ell(w)\|_{\mathcal{F}_\ell}^2 = g_\ell(w, \bar w) = \frac{a^\ell}{\pi |d w + C|^{1/2}} \int_{-1}^1 \frac{(1 - t^2)^\ell}{(2\operatorname{Re} w + C - 2a |w| t)^{\ell+1}}\,dt. \tag{3.15}
   $$
   *In particular, $|g_\ell(w_1, w_2)| \le g_\ell(w_1, \bar w_1)^{1/2} g_\ell(w_2, \bar w_2)^{1/2}$ and $g_\ell(\bar w, w) = g_\ell(w, \bar w)$. Moreover, for every $h \in \mathcal{F}_\ell$, $w \mapsto \langle \varphi_\ell(\bar w), h\rangle_{\mathcal{F}_\ell}$ is holomorphic on $\Omega$, and there is a unique bounded operator $V_\ell : L^2(\mathbb{R}, dy) \to \mathcal{F}_\ell$ such that $V_\ell^* V_\ell = K_\ell$ (hence $K_\ell \ge 0$ and $\|V_\ell\|_2 \le \lambda_\ell^{1/2}$) and $(V_\ell^* h)(y) = e^{(\ell+3/2)y}\langle \varphi_\ell(e^{2y}), h\rangle_{\mathcal{F}_\ell}$ for all $h \in \mathcal{F}_\ell$ and $y \in \mathbb{R}$.*

*Proof.* (1) In (3.10), passing from $\ell$ to $\ell + 1$ multiplies the positive integrand by $\frac{a r r'(1 - t^2)}{r^2 + r'^2 + C - 2a r r' t} = \frac{1 - t^2}{2(z - t)} \le q(z) \le q_a$ by (3.9), since $z > \frac{2 r r'}{2a r r'} = 1/a$. Also $|u|^\ell |v|^\ell g_\ell(u^2, v^2) \le q_a^\ell g_0(u^2, v^2) \le q_a^\ell \frac{2}{\pi C^{3/2}}$ (since $u^2 + v^2 + C - 2a|u||v| \ge C$). As $q_a < 1$ and $|P_\ell(t)| \le 1$, the series in (3.13) converges uniformly on $\mathbb{R}^3 \times \mathbb{R}^3$; for $u, v \ne 0$ its $L^2([-1,1])$ Legendre coefficients match $K_+(u, v)$ by (3.11) and $\int_{-1}^1 P_\ell^2 = \frac{2}{2\ell+1}$, so equality holds by continuity; for $u = 0$ or $v = 0$, $\frac{1}{4\pi} g_0$ equals $K_+$ directly.

(2) Dropping $C > 0$ in (3.10) increases the positive integrand, giving $0 < K_\ell(y, y') \le K_\ell^{(0)}(y - y')$ (by (3.8), $K_\ell^{(0)}(u) = \frac{a^\ell}{\pi\sqrt{d}}\int_{-1}^1 \frac{(1-t^2)^\ell}{(2\cosh u - 2at)^{\ell+1}}\,dt > 0$). By (3.9), $K_{\ell+1}^{(0)} \le q_a K_\ell^{(0)}$, so $\lambda_{\ell+1} \le q_a \lambda_\ell$. Since $K_\ell$ is real, symmetric, and positive, Schur's test gives $\|K_\ell\|_2 \le \sup_y \int_{\mathbb{R}} K_\ell(y, y')\,dy' \le \lambda_\ell$ (and also $\|K_\ell f\|_{L^1} \le \lambda_\ell \|f\|_{L^1}$). For any $\varphi \in (-\pi/2, \pi/2)$, substituting $x = e^u$ gives
$$
\int_{\mathbb{R}} \frac{du}{\cosh u - \sin\varphi} = 2\int_0^\infty \frac{dx}{(x - \sin\varphi)^2 + \cos^2\varphi} = \frac{2}{\cos\varphi}\left(\frac{\pi}{2} + \varphi\right). \tag{3.16}
$$
For odd $\ell$, applying Fubini's theorem to $\int_{\mathbb{R}} K_\ell^{(0)}(u)\,du$ (valid since $\cosh u - at \ge \cosh u - a$), substituting $a t = \sin\varphi$ ($dt = \frac{\cos\varphi}{a}\,d\varphi$), and using $P_\ell(-t) = -P_\ell(t)$ (so the $\pi/2$ term cancels) gives
$$
\lambda_\ell = \frac{2}{\pi a \sqrt{d}} \int_0^{\theta_0} \varphi\,P_\ell\!\left(\frac{\sin\varphi}{a}\right) d\varphi.
$$
Integration by parts gives $\int_0^{\theta_0} \varphi\sin\varphi\,d\varphi = I_1$ and $\int_0^{\theta_0} \varphi\sin(3\varphi)\,d\varphi = \frac{1}{9}(\sin 3\theta_0 - 3\theta_0\cos 3\theta_0)$. Using $P_1(x) = x$, $\sin\theta_0 = a$, $\cos\theta_0 = \sqrt{d}$, $P_3(x) = \frac{5}{2}x^3 - \frac{3}{2}x$, and $\sin^3\varphi = \frac{3}{4}\sin\varphi - \frac{1}{4}\sin(3\varphi)$ yields (3.14).

(3) For $w_1, w_2 \in \Omega$, $\operatorname{Re}(w_1 + w_2 + C) = \frac{1}{2}(2\operatorname{Re} w_1 + C) + \frac{1}{2}(2\operatorname{Re} w_2 + C) > a(|w_1| + |w_2|) \ge 2a |w_1|^{1/2}|w_2|^{1/2}$. By Tonelli,
$$
\sum_{k=0}^\infty \int_0^\infty |\varphi_{\ell, k}(w_1; \sigma)\,\varphi_{\ell, k}(w_2; \sigma)|\,d\sigma
= \frac{a^\ell}{\pi |d w_1 + C|^{1/4}|d w_2 + C|^{1/4}\,\ell!} \int_0^\infty \sigma^\ell e^{-\sigma\operatorname{Re}(w_1+w_2+C)} \int_{-1}^1 (1-t^2)^\ell \cosh\bigl(2a\sigma |w_1|^{1/2}|w_2|^{1/2} t\bigr)\,dt\,d\sigma.
$$
Using $\int_{-1}^1 (1-t^2)^\ell \cosh(\alpha t)\,dt = \int_{-1}^1 (1-t^2)^\ell e^{\alpha t}\,dt$ and $\frac{1}{\ell!}\int_0^\infty \sigma^\ell e^{-\sigma Z}\,d\sigma = Z^{-(\ell+1)}$ (for $\operatorname{Re} Z > 0$), this is finite and locally uniformly bounded on $\Omega \times \Omega$; taking $w_1 = w$, $w_2 = \bar w$ yields (3.15). For $w_1, w_2 \in \Omega$, setting $g_\ell(w_1, w_2) := \sum_{k=0}^\infty \int_0^\infty \varphi_{\ell, k}(w_1; \sigma)\varphi_{\ell, k}(w_2; \sigma)\,d\sigma = \langle \varphi_\ell(\bar w_2), \varphi_\ell(w_1)\rangle_{\mathcal{F}_\ell}$, Fubini and Morera's theorem give holomorphicity on $\Omega \times \Omega$, and for $w_1 = r^2, w_2 = r'^2 \ge 0$ summing the $\cosh(2a\sigma r r' t)$ series reproduces (3.10). Similarly, for $h \in \mathcal{F}_\ell$, on any compact $K \subset \Omega$, $\sup_{w \in K} \|\varphi_\ell(\bar w)\|_{\mathcal{F}_\ell} < \infty$ by (3.15), so Cauchy–Schwarz, Fubini, and Morera's theorem show $w \mapsto \langle \varphi_\ell(\bar w), h\rangle_{\mathcal{F}_\ell}$ is holomorphic on $\Omega$. (Since $w \mapsto \|\varphi_\ell(w)\|_{\mathcal{F}_\ell}^2 = g_\ell(w, \bar w)$ is continuous and $w \mapsto \varphi_\ell(w)$ is weakly continuous, $\varphi_\ell : \Omega \to \mathcal{F}_\ell$ is norm-continuous.)

Finally, for $f \in C_c(\mathbb{R})$, define the Bochner integral $V_\ell f := \int_{\mathbb{R}} e^{(\ell+3/2)y} \varphi_\ell(e^{2y}) f(y)\,dy \in \mathcal{F}_\ell$. Then $\|V_\ell f\|_{\mathcal{F}_\ell}^2 = \iint \overline{f(y)} f(y') K_\ell(y, y')\,dy\,dy' = \langle f, K_\ell f\rangle \le \lambda_\ell \|f\|_{L^2}^2$, so $V_\ell$ extends uniquely by density to a bounded operator $L^2(\mathbb{R}, dy) \to \mathcal{F}_\ell$ with $V_\ell^* V_\ell = K_\ell$. Pairing $V_\ell^* h$ with $f \in C_c(\mathbb{R})$ gives $(V_\ell^* h)(y) = e^{(\ell+3/2)y}\langle \varphi_\ell(e^{2y}), h\rangle_{\mathcal{F}_\ell}$ (choosing the continuous representative). $\square$

On $\mathcal{H}_0$, let $\mathcal{K}_\ell$ denote the fiberwise operator with kernel $\frac{2\ell+1}{4\pi} |u|^\ell |v|^\ell P_\ell(\hat u \cdot \hat v) g_\ell(u^2, v^2)$ ($u = s + A\hat q$, $v = t + A\hat q$). Expanding $L^2(\mathbb{R}^3, du) \cong \bigoplus_{\ell=0}^\infty \bigoplus_{m=-\ell}^\ell L^2(\mathbb{R}, dy)$ in spherical harmonics (with $du = r^3 dy\,d\hat u$), the operators $\mathcal{K}_\ell$ are pairwise orthogonal, satisfy $0 \le \mathcal{K}_\ell \le \lambda_\ell I$, and give the orthogonal decompositions $\mathcal{K}_e = \bigoplus_{\ell \ge 0 \text{ even}} \mathcal{K}_\ell \ge 0$ and $\mathcal{K}_o = \bigoplus_{\ell \ge 1 \text{ odd}} \mathcal{K}_\ell \ge 0$. For odd $L_0 \ge 3$, write $\mathcal{K}_{\ge L_0} := \bigoplus_{\ell \ge L_0 \text{ odd}} \mathcal{K}_\ell$; then $\|\mathcal{K}_{\ge 3}\|_2 \le \lambda_3$ and $\|\mathcal{K}_{\ge 5}\|_2 \le \lambda_5 \le q_a^2 \lambda_3$. Whenever $\lambda_1 < 1$, put $T_\ell := K_\ell(I - K_\ell)^{-1}$ (odd $\ell$), $\mathcal{T}_\ell := \mathcal{K}_\ell(I - \mathcal{K}_\ell)^{-1}$, and $\mathcal{T}_o := \mathcal{K}_o(I - \mathcal{K}_o)^{-1} = \bigoplus_{\ell \ge 1 \text{ odd}} \mathcal{T}_\ell$.

---

## 4. Body-Fixed $(L, P)$ Decomposition and the 3D Peter–Weyl Trace

### 4.1. Body-fixed sectors $(L, P)$

For non-collinear $(\hat q, \hat s) \in S^2 \times S^2$ (a full-measure subset), let $c := \hat q \cdot \hat s = \cos\theta$ with $\theta \in (0, \pi)$, and define the right-handed orthonormal frame $R(\hat q, \hat s) \in SO(3)$ with columns
$$
e_1' := \frac{\hat s - c\hat q}{\sin\theta}, \qquad e_2' := \frac{\hat q \times \hat s}{\sin\theta}, \qquad e_3' := \hat q.
$$
The map $(\hat q, \hat s) \mapsto (c, R(\hat q, \hat s))$ is a diffeomorphism onto $(-1, 1) \times SO(3)$ pushing $d\hat q\,d\hat s$ forward to $8\pi^2\,dc\,d\mu(R)$, where $\mu$ is normalized Haar measure on $SO(3)$ (indeed, $d\hat q\,d\hat s = d\hat q\,dc\,d\phi$ is left-$SO(3)$-invariant for each $c$, with total mass $4\pi \cdot 2\pi = 8\pi^2$). Writing $R_y(\theta)$ and $R_z(\phi)$ for the standard rotations ($R_y(\theta) e_1 = \cos\theta\,e_1 - \sin\theta\,e_3$, $R_y(\theta) e_2 = e_2$, $R_y(\theta) e_3 = \sin\theta\,e_1 + \cos\theta\,e_3$; $R_z(\phi) e_1 = \cos\phi\,e_1 + \sin\phi\,e_2$, $R_z(\phi) e_3 = e_3$), direct evaluation gives:
- **Exchange:** $\hat s = \sin\theta\,e_1' + \cos\theta\,e_3'$, $\frac{\hat q - c\hat s}{\sin\theta} = -\cos\theta\,e_1' + \sin\theta\,e_3'$, $\frac{\hat s \times \hat q}{\sin\theta} = -e_2'$, so
  $$
  R(\hat s, \hat q) = R(\hat q, \hat s)\,R_{\mathrm{swap}}(\theta),
  \qquad
  R_{\mathrm{swap}}(\theta) := R_y(\theta) R_z(\pi) = \begin{pmatrix} -\cos\theta & 0 & \sin\theta \\ 0 & -1 & 0 \\ \sin\theta & 0 & \cos\theta \end{pmatrix}. \tag{4.1}
  $$
- **Parity:** $R(-\hat q, -\hat s) = R(\hat q, \hat s)\,R_y(\pi)$, and $R_y(\pi) R_{\mathrm{swap}}(\theta) = R_{\mathrm{swap}}(\theta) R_y(\pi)$ in $SO(3)$ (since $R_y(\pi) R_z(\pi) = R_z(\pi) R_y(\pi)$).
- **Azimuthal rotation at fixed $\hat q$:** if $\hat s' = R(\hat q, \hat s)(\sin\theta'\cos\phi, \sin\theta'\sin\phi, \cos\theta')^T$, then $R(\hat q, \hat s') = R(\hat q, \hat s) R_z(\phi)$.

For each integer $L \ge 0$, let $D^L : SO(3) \to U(2L+1)$ be the standard irreducible unitary representation of spin $L$ in the orthonormal basis $\{|L, m\rangle\}_{m=-L}^L$, with $D^L(R_z(\phi)) = \operatorname{diag}(e^{-im\phi})$ and $D^L(R_y(\theta)) = e^{\theta G_L}$, where $G_L = -i J_y$ is the real skew-symmetric matrix with nonzero entries
$$
(G_L)_{m+1, m} = -(G_L)_{m, m+1} = -\frac{1}{2}\sqrt{L(L+1) - m(m+1)} \qquad (-L \le m \le L - 1).
$$
(Since $i G_L = J_y$ is unitarily equivalent to $J_z$, $i G_L$ is Hermitian with eigenvalues $-L, -L+1, \dots, L$.) On this basis, $D^L(R_y(\pi)) |L, m\rangle = (-1)^{L-m} |L, -m\rangle$ (verified on standard Condon–Shortley spherical harmonics $Y_L^m$, where $(D^L(R) Y)(\hat n) = Y(R^{-1}\hat n)$ and $Y_L^{-m} = (-1)^m \overline{Y_L^m}$, via $R_y(-\pi)(\theta, \phi) = (\pi - \theta, \pi - \phi)$ and $Y_L^m(\pi-\theta, \pi-\phi) = (-1)^L \overline{Y_L^m(\theta,\phi)} = (-1)^{L-m} Y_L^{-m}(\theta,\phi)$). Define the real isometries $Q_{L, P} : \mathbb{C}^{|\mathcal{M}_{L,P}|} \to \mathbb{C}^{2L+1}$ for natural parity $P = (-1)^L$ ($\sigma = +1$, $\mathcal{M}_{L,P} = \{0, 1, \dots, L\}$) and unnatural parity $P = (-1)^{L+1}$ ($\sigma = -1$, $\mathcal{M}_{L,P} = \{1, \dots, L\}$, empty for $L = 0$) with columns $v_0 := |L, 0\rangle$ (when $\sigma = +1$) and
$$
v_m := \frac{1}{\sqrt{2}}\bigl(|L, m\rangle + \sigma (-1)^m |L, -m\rangle\bigr) \qquad (1 \le m \le L).
$$
Then $D^L(R_y(\pi)) v_m = \sigma (-1)^L v_m = P v_m$, and $[Q_{L, (-1)^L}, Q_{L, (-1)^{L+1}}]$ is orthogonal on $\mathbb{C}^{2L+1}$. Since $D^L(R_{\mathrm{swap}}(\theta)) = e^{\theta G_L} D^L(R_z(\pi))$ is real, orthogonal, involutive ($R_{\mathrm{swap}}(\theta)^2 = I$), and commutes with $D^L(R_y(\pi))$, it leaves each parity subspace invariant and restricts to the real symmetric orthogonal involution
$$
S^{(L, P)}(\theta) := Q_{L, P}^T e^{\theta G_L} D^L(R_z(\pi)) Q_{L, P}. \tag{4.2}
$$
Because $D^L(R_z(\pi)) = \operatorname{diag}((-1)^m)$ satisfies $(-1)^{-m} = (-1)^m$, we have $D^L(R_z(\pi)) Q_{L, P} = Q_{L, P} D_\pm$ with $D_\pm := \operatorname{diag}((-1)^m)_{m \in \mathcal{M}_{L,P}}$. Moreover:
1. For $L = 1$, $P = +1$ (unnatural), $v_1 = (|1, 1\rangle + |1, -1\rangle)/\sqrt{2}$ satisfies $G_1 v_1 = 0$, so $S^{(1, +)}(\theta) = -1$ for all $\theta$.
2. For all $\theta = \theta_0 + i v_\theta \in \mathbb{C}$ ($\theta_0, v_\theta \in \mathbb{R}$), $e^{\theta_0 G_L}$ is unitary and $i G_L = J_y$ has spectrum $\{-L, \dots, L\}$, so
   $$
   \|S^{(L, P)}(\theta_0 + i v_\theta)\|_2 \le \|e^{\theta_0 G_L} e^{v_\theta (i G_L)}\|_2 = e^{L |v_\theta|}. \tag{4.3}
   $$
3. Since $G_L$ connects only $m$ to $m \pm 1$, $D^L(R_z(\pi)) G_L D^L(R_z(\pi)) = -G_L$, so $S^{(L, P)}(-\theta) = D_\pm S^{(L, P)}(\theta) D_\pm$, i.e. $S^{(L, P)}_{m_a, m_b}(-\theta) = (-1)^{m_a + m_b} S^{(L, P)}_{m_a, m_b}(\theta)$; and $e^{2\pi G_L} = I$, so $S^{(L, P)}$ is entire and $2\pi$-periodic.

For $0 \le m \le \ell$, define the unnormalized associated Legendre function (without Condon–Shortley phase) $P_\ell^m(t) := (1 - t^2)^{m/2} P_\ell^{(m)}(t)$ and the normalized version
$$
\widetilde P_\ell^m(t) := \sqrt{\frac{2\ell + 1}{2}\frac{(\ell - m)!}{(\ell + m)!}}\,P_\ell^m(t),
\qquad
\int_{-1}^1 \widetilde P_\ell^m(t)^2\,dt = 1.
$$
By the spherical-harmonic addition theorem, for $\hat u = (\sin\theta_u, 0, \cos\theta_u)$ and $\hat u' = (\sin\theta_u'\cos\phi, \sin\theta_u'\sin\phi, \cos\theta_u')$,
$$
\frac{2\ell + 1}{4\pi} P_\ell(\hat u \cdot \hat u') = \frac{1}{2\pi} \sum_{m=-\ell}^\ell \widetilde P_\ell^{|m|}(\cos\theta_u)\,\widetilde P_\ell^{|m|}(\cos\theta_u')\,e^{i m \phi}. \tag{4.4}
$$
Setting $\hat u' = \hat u$ ($\phi = 0$) gives $\widetilde P_\ell^0(t)^2 + 2\sum_{m=1}^\ell \widetilde P_\ell^m(t)^2 = \frac{2\ell+1}{2}$, hence
$$
\widetilde P_\ell^0(t)^2 \le \frac{2\ell + 1}{2},
\qquad
\widetilde P_\ell^m(t)^2 \le \frac{2\ell + 1}{4} \quad (1 \le m \le \ell, \; t \in [-1, 1]). \tag{4.5}
$$
Also, from $P_{k+1}'(t) - P_{k-1}'(t) = (2k+1) P_k(t)$ (with $P_0' = 0$, $P_1' = 1$) and $|P_k(t)| \le 1$, induction gives $|P_\ell'(t)| \le \frac{\ell(\ell+1)}{2}$ on $[-1, 1]$, hence for all $\ell \ge 1$ and $t \in [-1, 1]$,
$$
\widetilde P_\ell^1(t)^2 = \frac{2\ell + 1}{2\ell(\ell + 1)}(1 - t^2) P_\ell'(t)^2 \le \min\!\left(\frac{2\ell + 1}{4},\; \frac{(2\ell + 1)\ell(\ell + 1)}{8}(1 - t^2)\right). \tag{4.6}
$$

For $(x, c) \in \mathbb{R} \times [-1, 1]$, put $\rho := e^x$, $\hat s(c) := (\sqrt{1-c^2}, 0, c)$, $u(x, c) := \rho \hat s(c) + A e_3 = (u_\perp, 0, u_z)$ with $u_\perp = \rho\sqrt{1-c^2}$, $u_z = \rho c + A$, $r_u(x, c) := |u(x, c)| = \sqrt{\rho^2 + 2 A c \rho + A^2}$, $y_u := \ln r_u$, and (for $r_u > 0$, i.e., everywhere except the single point $(x, c) = (\ln A, -1)$) $t_u := u_z / r_u$, $s_u := u_\perp / r_u$. Note that $e^{3x}\,dx\,dc = r_u^3\,dy_u\,dt_u$ (since $ds = \rho^2 d\rho\,dc\,d\phi = e^{3x} dx\,dc\,d\phi$ and $du = r_u^3 dy_u\,dt_u\,d\phi$), so for each $m \ge 0$ and $\ell \ge m$, the map $\iota_{\ell, m} : L^2(\mathbb{R}, dy) \to L^2(\mathbb{R} \times [-1, 1], dx\,dc)$,
$$
(\iota_{\ell, m} \psi)(x, c) := e^{3x/2} r_u(x, c)^{-3/2} \psi\bigl(\ln r_u(x, c)\bigr)\,\widetilde P_\ell^m\bigl(t_u(x, c)\bigr), \tag{4.7}
$$
is an isometry, with pairwise orthogonal ranges as $\ell$ varies over $\{\ell \ge m\}$.

By the Peter–Weyl theorem, $\{\sqrt{2L+1}\,D^L_{M, m}(R) : L \ge 0,\, -L \le M, m \le L\}$ is an orthonormal basis of $L^2(SO(3), d\mu)$. Expanding $\sqrt{8\pi^2}\,\tilde f(x, c, R) = \sum_{L, M, P} \sqrt{2L+1} \sum_{m \in \mathcal{M}_{L,P}} (D^L(R) Q_{L, P})_{M, m}\,\chi^{L, P, M}_m(x, c)$ gives a unitary decomposition
$$
\mathcal{H}_0 \cong \bigoplus_{L=0}^\infty \bigoplus_{P} \bigoplus_{M=-L}^L \mathcal{H}_{L, P},
\qquad
\mathcal{H}_{L, P} := L^2(\mathbb{R} \times [-1, 1], dx\,dc; \mathbb{C}^{|\mathcal{M}_{L,P}|}),
$$
with $2L + 1$ identical copies of each nonempty sector $(L, P)$ (no $0^-$ sector). Using $D^L(R R_{\mathrm{swap}}(\theta)) = D^L(R) D^L(R_{\mathrm{swap}}(\theta))$, $D^L(R R_z(\phi))_{M, m} = D^L_{M, m}(R) e^{-im\phi}$, and (4.4), both $\mathcal{S}_S$ and every $\mathcal{K}_\ell$ preserve each copy of $\mathcal{H}_{L, P}$ and act independently of $M$ as:
$$
(\mathcal{S}_{L, P, S} \chi)(x, c) = -e^{i S x} S^{(L, P)}(\arccos c)\,\chi(-x, c),
\qquad
(\mathcal{K}_\ell^{(L, P)} \chi)_m = \begin{cases} \iota_{\ell, m} K_\ell \iota_{\ell, m}^* \chi_m, & m \le \ell, \\ 0, & m > \ell. \end{cases} \tag{4.8}
$$
In particular, $\mathcal{K}_\ell^{(L, P)}$ is diagonal in $m$ and depends only on $|m|$, so it commutes with $Q_{L, P}$; and for any $\psi_a, \psi_b \in L^2(\mathbb{R}, dy)$ and $m_a, m_b \in \mathcal{M}_{L, P}$, the factors $e^{3x/2}$ and $e^{-3x/2}$ cancel in the matrix element
$$
\langle \iota_{\ell_a, m_a} \psi_a \otimes e_{m_a},\; \mathcal{S}_{L, P, S} (\iota_{\ell_b, m_b} \psi_b \otimes e_{m_b})\rangle
= -\int_{-1}^1 dc \int_{\mathbb{R}} dx\,e^{i S x} S^{(L, P)}_{m_a, m_b}(\arccos c)\,\frac{\overline{\psi_a(y_u)}\,\widetilde P_{\ell_a}^{m_a}(t_u)}{r_u^{3/2}}\,\frac{\psi_b(y_v)\,\widetilde P_{\ell_b}^{m_b}(t_v)}{r_v^{3/2}}, \tag{4.9}
$$
where $(r_u, y_u, t_u)$ are evaluated at $(x, c)$ and $(r_v, y_v, t_v)$ at $(-x, c)$.

### 4.2. Dominance of $S = 0$ in $L^P = 1^+$

**Lemma 5 ($S = 0$ dominance in $L^P = 1^+$).** *If $2 P_{1^+, 0} (\mathcal{K}_o^{(1^+)} - \mathcal{K}_e^{(1^+)}) P_{1^+, 0} \le I$ on $\mathcal{H}_{1^+}$, then $2 P_{1^+, S} (\mathcal{K}_o^{(1^+)} - \mathcal{K}_e^{(1^+)}) P_{1^+, S} \le I$ for every $S \in \mathbb{R}$.*

*Proof.* On $\mathcal{H}_{1^+} = L^2(\mathbb{R} \times [-1, 1], dx\,dc)$ ($\mathcal{M}_{1^+} = \{1\}$), $S^{(1,+)}(\theta) = -1$, so $(\mathcal{S}_{1^+, S} \chi)(x, c) = e^{i S x} \chi(-x, c)$. Integrating $\mathcal{K}_{\mathrm{ex}}$ against $e^{-i\phi}$ (the $\sin\phi$ part vanishes by parity in $\phi$), the operator $-\mathcal{K}_{\mathrm{ex}}^{(1^+)} = \mathcal{K}_o^{(1^+)} - \mathcal{K}_e^{(1^+)}$ has integral kernel
$$
W(x, c; x', c') = \frac{e^{3(x+x')/2}}{2\pi^2 D(u)^{1/2} D(u')^{1/2}} \left(-\int_0^{2\pi} \frac{\cos\phi}{b_0 + b_1 \cos\phi}\,d\phi\right),
$$
where $u = u(x, c)$, $u' = u(x', c')$, $b_0 := r_u^2 + r_{u'}^2 + C + 2a u_z u_z'$, and $b_1 := 2a u_\perp u_\perp' \ge 0$. Since $b_0 - b_1 \ge (1 - a)(r_u^2 + r_{u'}^2) + C > 0$, folding $[0, 2\pi]$ onto $[0, \pi/2]$ gives
$$
-\int_0^{2\pi} \frac{\cos\phi}{b_0 + b_1 \cos\phi}\,d\phi
= 2\int_0^{\pi/2} \cos\phi \left(\frac{1}{b_0 - b_1\cos\phi} - \frac{1}{b_0 + b_1\cos\phi}\right) d\phi
= 4 b_1 \int_0^{\pi/2} \frac{\cos^2\phi}{b_0^2 - b_1^2\cos^2\phi}\,d\phi \ge 0.
$$
Thus $W \ge 0$ pointwise, and $W$ is bounded by the $m = 0$ integral of the nonnegative kernel $\mathcal{K}_{\mathrm{ex}}$, so $\iint |\chi(x,c)|\,|\chi(x',c')|\,W(x,c;x',c')\,dx\,dc\,dx'\,dc' < \infty$ for every $\chi \in \mathcal{H}_{1^+}$. Given any $\chi \in \mathcal{H}_{1^+}$ with $\mathcal{S}_{1^+, S} \chi = \chi$, put $\tilde\chi := |\chi| \in \mathcal{H}_{1^+}$. Then $\tilde\chi(-x, c) = |e^{-i S x}\chi(x, c)| = \tilde\chi(x, c)$, so $\mathcal{S}_{1^+, 0} \tilde\chi = \tilde\chi$, and
$$
2\langle \chi, (\mathcal{K}_o^{(1^+)} - \mathcal{K}_e^{(1^+)}) \chi\rangle \le 2\langle \tilde\chi, (\mathcal{K}_o^{(1^+)} - \mathcal{K}_e^{(1^+)}) \tilde\chi\rangle \le \|\tilde\chi\|_{L^2}^2 = \|\chi\|_{L^2}^2. \quad \square
$$

### 4.3. Feature-map Hilbert–Schmidt trace identities

Say that a bounded positive self-adjoint, $O(3)$-equivariant fiberwise operator $\mathcal{A}$ on $\mathcal{H}_0$ *admits a continuous feature map* if there exist a separable Hilbert space $\mathcal{G}_A$, a bounded operator $X : L^2(S^2; \mathcal{G}_A) \to \mathcal{H}_0$ with $X X^* = \mathcal{A}$, and a continuous map $\xi_A : \mathbb{R}^3 \times S^2 \to \mathcal{G}_A$ such that $(X h)(s, \hat q) = \langle \xi_A(s; \hat q), h(\hat q)\rangle_{\mathcal{G}_A}$ for all $h \in L^2(S^2; \mathcal{G}_A)$, and $A(s, s'; \hat q) := \langle \xi_A(s; \hat q), \xi_A(s'; \hat q)\rangle_{\mathcal{G}_A}$ is real and satisfies $A(O s, O s'; O \hat q) = A(s, s'; \hat q)$ for all $O \in O(3)$.

For any bounded operator $M \ge 0$ on $\mathcal{F}_\ell$ with $M$ real, the radial operator $A_\ell := V_\ell^* M V_\ell$ induces a fiberwise operator $\mathcal{A}_\ell$ (acting as $A_\ell$ on the $\ell$-th partial wave of $u = s + A\hat q$) with continuous feature map $\xi(s; \hat q) := \bigl(M^{1/2} \varphi_\ell(u^2) \cdot |u|^\ell \overline{Y_\ell^m(\hat u)}\bigr)_{m=-\ell}^\ell \in \mathcal{F}_\ell \otimes \mathbb{C}^{2\ell+1}$ (each $|u|^\ell Y_\ell^m(\hat u)$ is a homogeneous harmonic polynomial, hence continuous on $\mathbb{R}^3$), whose kernel is $\frac{2\ell+1}{4\pi} |u|^\ell |u'|^\ell P_\ell(\hat u \cdot \hat u') \langle \varphi_\ell(u^2), M \varphi_\ell(u'^2)\rangle_{\mathcal{F}_\ell}$. In particular, this covers $\mathcal{K}_\ell$ ($M = I$), $\mathcal{T}_1 - \mathcal{K}_1$ ($M = V_1(I - K_1)^{-1} V_1^*$), all Nyström operators and remainders $\mathcal{R}_{\ell, K}$, $\mathcal{R}_A$ in Section 5, and (by orthogonal direct sum over odd $\ell$, since $\sum_{\ell \text{ odd}} (2\ell+1) q_a^\ell < \infty$) $\mathcal{K}_o$, $\mathcal{K}_{\ge 3}$, $\mathcal{K}_{\ge 19}$, and $\mathcal{T}_1$. Moreover, putting $A_\ell(y, y) := e^{(2\ell+3)y}\langle \varphi_\ell(e^{2y}), M \varphi_\ell(e^{2y})\rangle_{\mathcal{F}_\ell} = \|e^{(\ell+3/2)y} M^{1/2}\varphi_\ell(e^{2y})\|_{\mathcal{F}_\ell}^2$, for any measurable weight $w : \mathbb{R} \to [0, \infty)$ with $\int_{\mathbb{R}} w(y)^2 A_\ell(y, y)\,dy < \infty$, the operator $w V_\ell^* M^{1/2}$ is Hilbert–Schmidt with $\operatorname{Tr}(w A_\ell w) = \|w V_\ell^* M^{1/2}\|_F^2 = \int_{\mathbb{R}} w(y)^2 A_\ell(y, y)\,dy$ (by Parseval in an orthonormal basis of $\mathcal{F}_\ell$ and Tonelli's theorem).

**Lemma 6 (3D Peter–Weyl and $L^P = 1^+$ trace identities).**
1. *Let $\mathcal{A}, \mathcal{B}$ on $\mathcal{H}_0$ admit continuous feature maps with kernels $A, B$, and suppose*
   $$
   \int_{-1}^1 \left(\int_{\mathbb{R}} \sqrt{A(e^x \hat s(c), e^x \hat s(c); e_3)\,B(e^{-x} \hat s(c), e^{-x} \hat s(c); e_3)}\,dx\right)^2 dc < \infty. \tag{4.10}
   $$
   *Then for every $S \in \mathbb{R}$, $\mathcal{A}^{1/2} \mathcal{S}_S \mathcal{B}^{1/2}$ is Hilbert–Schmidt and*
   $$
   \begin{aligned}
   \operatorname{Tr}_{\mathrm{PW}}(\mathcal{A}, \mathcal{B}; S)
   &:= \sum_{L, P} (2L + 1)\,\bigl\|(\mathcal{A}^{(L,P)})^{1/2} \mathcal{S}_{L,P,S} (\mathcal{B}^{(L,P)})^{1/2}\bigr\|_F^2 \\
   &= 8\pi^2 \int_{-1}^1 dc \iint_{\mathbb{R}^2} dx\,dx'\,e^{i S (x - x')} A\bigl(e^x \hat s(c), e^{x'}\hat s(c); e_3\bigr)\,B\bigl(e^{-x'}\hat s(c), e^{-x}\hat s(c); e_3\bigr) \\
   &\le 8\pi^2 \int_{-1}^1 \left(\int_{\mathbb{R}} \sqrt{A(e^x \hat s(c), e^x \hat s(c); e_3)\,B(e^{-x}\hat s(c), e^{-x}\hat s(c); e_3)}\,dx\right)^2 dc.
   \end{aligned} \tag{4.11}
   $$
   *Moreover, $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{A}, \mathcal{B}; S) = \operatorname{Tr}_{\mathrm{PW}}(\mathcal{B}, \mathcal{A}; S)$ is additive and Loewner-monotone in each argument (for arbitrary bounded $\mathcal{A}, \mathcal{B} \ge 0$).*
2. *Similarly, on $\mathcal{H}_{1^+}$, if $\mathcal{A} = X X^*$ and $\mathcal{B} = Y Y^*$ are bounded with $(X h)(x, c) = e^{3x/2}\langle \alpha(x, c), h\rangle_{\mathcal{G}_A}$ and $(Y g)(x, c) = e^{3x/2}\langle \beta(x, c), g\rangle_{\mathcal{G}_B}$ for continuous $\alpha, \beta$ on $\mathbb{R} \times [-1, 1]$, then*
   $$
   \|\mathcal{A}^{1/2} \mathcal{S}_{1^+, 0} \mathcal{B}^{1/2}\|_F \le \int_{-1}^1 dc \int_{\mathbb{R}} dx\,\|\alpha(x, c)\|_{\mathcal{G}_A}\,\|\beta(-x, c)\|_{\mathcal{G}_B}. \tag{4.12}
   $$

*Proof.* (1) By polar decomposition $X^* = U \mathcal{A}^{1/2}$ and $Y^* = V \mathcal{B}^{1/2}$ (with $U, V$ isometric on $\overline{\operatorname{ran}\mathcal{A}^{1/2}}, \overline{\operatorname{ran}\mathcal{B}^{1/2}}$), $\|\mathcal{A}^{1/2} \mathcal{S}_S \mathcal{B}^{1/2}\|_F = \|X^* \mathcal{S}_S Y\|_F$. For $R > 0$, let $\mathbf{1}_R$ multiply by $\mathbf{1}_{\{e^{-R} \le |s| \le e^R\}}$. For any $h \in L^2(S^2; \mathcal{G}_A)$ and $g \in L^2(S^2; \mathcal{G}_B)$, writing $s = e^x \hat s$ ($ds = e^{3x} dx\,d\hat s$, canceling $|s|^{-3}$ in (3.4)),
$$
\langle h, X^* \mathbf{1}_R \mathcal{S}_S Y g\rangle = -\iint_{S^2 \times S^2} d\hat q\,d\hat s \int_{-R}^R dx\,e^{i S x} \langle h(\hat q), \xi_A(e^x \hat s; \hat q)\rangle\,\langle \xi_B(e^{-x} \hat q; \hat s), g(\hat s)\rangle = \langle h, \mathcal{M}_R g\rangle,
$$
where $\mathcal{M}_R$ has Hilbert–Schmidt-valued kernel $M_R(\hat q, \hat s) := -\int_{-R}^R e^{i S x} |\xi_A(e^x \hat s; \hat q)\rangle\langle \xi_B(e^{-x}\hat q; \hat s)|\,dx$ (Bochner-integrable since $\xi_A, \xi_B$ are continuous). By $O(3)$-invariance (rotating $(\hat q, \hat s)$ to $(e_3, \hat s(c))$ for $A$, and $(\hat s, \hat q)$ to $(e_3, \hat s(c))$ for $B$, where $c = \hat q \cdot \hat s$), $\|\xi_A(e^x \hat s; \hat q)\|^2 = A(e^x \hat s(c), e^x \hat s(c); e_3)$ and $\|\xi_B(e^{-x}\hat q; \hat s)\|^2 = B(e^{-x}\hat s(c), e^{-x}\hat s(c); e_3)$. Since $d\hat q\,d\hat s = 8\pi^2 dc\,d\mu(R)$ and (4.10) holds, the kernel $M(\hat q, \hat s) := -\int_{\mathbb{R}} e^{i S x} |\xi_A(e^x \hat s; \hat q)\rangle\langle \xi_B(e^{-x}\hat q; \hat s)|\,dx$ satisfies $\iint \|M_R - M\|_F^2\,d\hat q\,d\hat s \to 0$ as $R \to \infty$ by dominated convergence. Since $\mathbf{1}_R \to I$ strongly, $X^* \mathcal{S}_S Y = \mathcal{M}$ and $\|X^* \mathcal{S}_S Y\|_F^2 = \iint_{S^2 \times S^2} \|M(\hat q, \hat s)\|_F^2\,d\hat q\,d\hat s$. Expanding $\|M(\hat q, \hat s)\|_F^2 = \operatorname{Tr}(M^* M)$ by Fubini (using $\operatorname{Tr}(|b'\rangle\langle a'|a\rangle\langle b|) = \langle a', a\rangle \langle b, b'\rangle$ and symmetry of $A, B$) and summing over the orthogonal Peter–Weyl decomposition gives the equality in (4.11); the triangle inequality $\|M(\hat q, \hat s)\|_F \le \int_{\mathbb{R}} \|\xi_A\|\,\|\xi_B\|\,dx$ gives the bound. Symmetry follows from $\|T\|_F = \|T^*\|_F$ and $\mathcal{S}_S^* = \mathcal{S}_S$; additivity and monotonicity follow from $\|\mathcal{A}^{1/2} \mathcal{S}_S \mathcal{B}^{1/2}\|_F^2 = \operatorname{Tr}(\mathcal{B}^{1/2} \mathcal{S}_S \mathcal{A} \mathcal{S}_S \mathcal{B}^{1/2})$.

(2) Assuming the right-hand side of (4.12) is finite, the same cutoff $\mathbf{1}_{|x| \le R}$ yields $X^* \mathbf{1}_{|x|\le R} \mathcal{S}_{1^+, 0} Y = \int_{-1}^1 dc \int_{-R}^R dx\,|\alpha(x, c)\rangle\langle \beta(-x, c)|$ (as $e^{3x/2} e^{-3x/2} = 1$), which converges in $\|\cdot\|_F$ as $R \to \infty$ to $X^* \mathcal{S}_{1^+, 0} Y$; the triangle inequality for $\|\cdot\|_F$ yields (4.12). $\square$

---

## 5. Faddeev–Sherman–Morrison Reduction and Finite-Rank Loewner Bounds

### 5.1. Faddeev–Sherman–Morrison and Schur-complement lemmas

**Lemma 7 (Faddeev–Sherman–Morrison reduction).** *Let $\mathcal{H}, \mathcal{K}$ be Hilbert spaces, $\mathcal{S} = \mathcal{S}^*$ with $\mathcal{S}^2 = I$, $P := \frac{1}{2}(I + \mathcal{S})$, and let $K_o, K_e$ be bounded operators on $\mathcal{H}$ with $0 \le K_o$, $\|K_o\|_2 < 1$, and $K_e \ge 0$. Set $T_o := K_o(I - K_o)^{-1}$. Let $v_e \in \mathcal{H}$ satisfy $|v_e\rangle\langle v_e| \le K_e$, put $D := 1 + \|v_e\|^2 + \langle v_e, \mathcal{S} v_e\rangle = 1 + 2\|P v_e\|^2 \ge 1$ and $z := D^{-1/2} \mathcal{S} v_e$, and let $J : \mathcal{K} \to \mathcal{H}$ be bounded with $J J^* \ge T_o$ and $J^* v_e = 0$. If*
$$
J^*(\mathcal{S} - |z\rangle\langle z|) J \le I_{\mathcal{K}}, \tag{5.1}
$$
*then $2 P (K_o - K_e) P \le I_{\mathcal{H}}$.*

*Proof.* Put $B := J J^* \ge T_o \ge 0$ and $\widetilde K_o := B(I + B)^{-1} = I - (I + B)^{-1}$. Since $I + B \ge I + T_o \ge I$, operator antitonicity of inversion gives $(I + B)^{-1} \le (I + T_o)^{-1}$, so $\widetilde K_o \ge I - (I + T_o)^{-1} = K_o$. Put $W := I + 2|P v_e\rangle\langle P v_e| \ge I$; since $K_e \ge |v_e\rangle\langle v_e|$, we have $I + 2 P K_e P \ge W$, so it suffices to show $2 P \widetilde K_o P \le W$, equivalently $\|\sqrt{2}\,W^{-1/2} P \widetilde K_o^{1/2}\|_2 \le 1$, equivalently $2 \widetilde K_o^{1/2} P W^{-1} P \widetilde K_o^{1/2} \le I$. By direct multiplication, $W^{-1} = I - \frac{2}{D}|P v_e\rangle\langle P v_e|$, so
$$
2 P W^{-1} P = 2 P - \frac{4}{D}|P v_e\rangle\langle P v_e| = I + \mathcal{S} - \frac{1}{D}|(I + \mathcal{S}) v_e\rangle\langle (I + \mathcal{S}) v_e|.
$$
Since $J^* v_e = 0$, we have $\|B^{1/2} v_e\|^2 = \langle v_e, B v_e\rangle = \|J^* v_e\|^2 = 0$, so $B^{1/2}(I + \mathcal{S}) v_e = D^{1/2} B^{1/2} z$. Writing $\widetilde K_o^{1/2} = B^{1/2}(I + B)^{-1/2}$ and conjugating by $(I + B)^{1/2}$, the desired bound reduces to $B + B^{1/2}(\mathcal{S} - |z\rangle\langle z|) B^{1/2} \le I + B$, i.e., $B^{1/2}(\mathcal{S} - |z\rangle\langle z|) B^{1/2} \le I$. Let $J^* = U B^{1/2}$ be the polar decomposition of $J^*$, where $U : \mathcal{H} \to \mathcal{K}$ is a partial isometry with $U^* U B^{1/2} = B^{1/2}$, so $J U = B^{1/2}$ and $\|U\|_2 \le 1$. By (5.1), for every $f \in \mathcal{H}$,
$$
\langle f, B^{1/2}(\mathcal{S} - |z\rangle\langle z|) B^{1/2} f\rangle = \langle U f, J^*(\mathcal{S} - |z\rangle\langle z|) J U f\rangle \le \|U f\|^2 \le \|f\|^2. \quad \square
$$

**Lemma 8 (Block Schur complement).** *In the setting of Lemma 7, write $\mathcal{K} = \mathcal{K}_0 \oplus \mathcal{K}_R$, $J = [J_0, J_R]$, $H_{ab} := J_a^* \mathcal{S} J_b$, and $w_a := J_a^* z$ ($a, b \in \{0, R\}$). Suppose $\|H_{RR}\|_2 \le h_{RR} < 1$.*
1. *For any $\eta > 0$, (5.1) holds whenever*
   $$
   H_{00} + \frac{1 + \eta}{1 - h_{RR}}\,H_{0R} H_{R0} - \left(1 - \frac{(1 + \eta^{-1})\|w_R\|^2}{1 - h_{RR}}\right)|w_0\rangle\langle w_0| \le I_{\mathcal{K}_0}. \tag{5.2}
   $$
2. *If $v_e = 0$ ($w_0 = 0, w_R = 0$), (5.1) holds whenever $H_{00} + \frac{1}{1 - h_{RR}} H_{0R} H_{R0} \le I_{\mathcal{K}_0}$. In particular, if $\lambda_3 < \frac{1}{2}$ and $c_3 := (1 - 2\lambda_3)^{-1}$, taking $J_0 = (\mathcal{T}_1^{(L,P)})^{1/2}$ and $J_R = (1 - \lambda_3)^{-1/2} (\mathcal{K}_{\ge 3}^{(L,P)})^{1/2}$ shows that $2 P_{L,P,S}(\mathcal{K}_o^{(L,P)} - \mathcal{K}_e^{(L,P)}) P_{L,P,S} \le I$ whenever*
   $$
   \bigl\|(\mathcal{T}_1^{(L,P)})^{1/2} \mathcal{S}_{L,P,S} (\mathcal{T}_1^{(L,P)})^{1/2}\bigr\|_F + c_3\,\bigl\|(\mathcal{T}_1^{(L,P)})^{1/2} \mathcal{S}_{L,P,S} (\mathcal{K}_{\ge 3}^{(L,P)})^{1/2}\bigr\|_F^2 \le 1. \tag{5.3}
   $$

*Proof.* (1) Put $X := H_{0R}$, $Y := |w_0\rangle\langle w_R|$, and $D_R := I - H_{RR} + |w_R\rangle\langle w_R| \ge (1 - h_{RR}) I > 0$. For any $(x, y) \in \mathcal{K}_0 \oplus \mathcal{K}_R$,
$$
\begin{aligned}
\langle (x, y), \bigl(I - J^*(\mathcal{S} - |z\rangle\langle z|)J\bigr)(x, y)\rangle
&\ge \langle x, (I - H_{00} + |w_0\rangle\langle w_0|) x\rangle - 2\operatorname{Re}\langle (X - Y)^* x, y\rangle + (1 - h_{RR})\|y\|^2 \\
&\ge \left\langle x, \left(I - H_{00} + |w_0\rangle\langle w_0| - \frac{1}{1 - h_{RR}}(X - Y)(X - Y)^*\right) x\right\rangle
\end{aligned}
$$
by completing the square in $y$. Since $(\eta^{1/2} X + \eta^{-1/2} Y)(\eta^{1/2} X + \eta^{-1/2} Y)^* \ge 0$, we have $(X - Y)(X - Y)^* \le (1 + \eta) X X^* + (1 + \eta^{-1}) Y Y^*$, and $Y Y^* = \|w_R\|^2 |w_0\rangle\langle w_0|$, giving (5.2).

(2) When $Y = 0$, drop the Young step. For (5.3), since $0 \le \mathcal{K}_{\ge 3} \le \lambda_3 I$, we have $\mathcal{T}_{\ge 3} := \mathcal{K}_{\ge 3}(I - \mathcal{K}_{\ge 3})^{-1} \le (1 - \lambda_3)^{-1} \mathcal{K}_{\ge 3}$ and $\|H_{RR}\|_2 \le t_3 := \frac{\lambda_3}{1 - \lambda_3} < 1$. Then $\frac{1}{(1 - t_3)(1 - \lambda_3)} = \frac{1}{1 - 2\lambda_3} = c_3$, and $\|H_{00}\|_2 \le \|H_{00}\|_F$, $\|H_{0R} H_{R0}\|_2 = \|H_{0R}\|_2^2 \le \|H_{0R}\|_F^2$. $\square$

We also note the elementary block-norm bound: if $H_{RR} = (B_{ij})_{1 \le i, j \le r}$ is self-adjoint with $\|B_{ij}\|_2 \le m_{ij} = m_{ji}$, then $|\langle x, H_{RR} x\rangle| \le \sum_{i,j} m_{ij}\|x_i\|\|x_j\| \le \|M\|_2 \|x\|^2$, where $\|M\|_2 \le \max_i \sum_j m_{ij}$ (by Gershgorin/Schur, used for $r = 3$), and for $r = 2$, $\|M\|_2 = \frac{1}{2}\bigl(m_{11} + m_{22} + \sqrt{(m_{11} - m_{22})^2 + 4 m_{12}^2}\bigr)$.

### 5.2. Exact-midpoint inverse Cholesky, Loewner bound on $T_1$, and Nyström bounds

**Lemma 9 (Certified inverse-Cholesky enclosure).** *Let $G \in \mathbb{R}^{n \times n}$ be symmetric and let $W \in \mathbb{R}^{n \times n}$ be invertible (e.g., lower-triangular with strictly positive diagonal). If $\varepsilon := \max_i \sum_j |(W G W^T - I)_{ij}| < 1$, then $G$ is positive definite and*
$$
(1 + \varepsilon)^{-1} W^T W \le G^{-1} \le (1 - \varepsilon)^{-1} W^T W. \tag{5.4}
$$

*Proof.* Since $W G W^T - I$ is real symmetric, $\|W G W^T - I\|_2 \le \|W G W^T - I\|_\infty = \varepsilon < 1$, so $(1 - \varepsilon) I \le W G W^T \le (1 + \varepsilon) I$. Thus $G$ is positive definite; inverting gives $(1 + \varepsilon)^{-1} I \le W^{-T} G^{-1} W^{-1} \le (1 - \varepsilon)^{-1} I$, and conjugating by $W^T$ yields (5.4). $\square$

**Lemma 10 (Two-sided Loewner bound on $T_1$ and Nyström bounds on $K_\ell$).** *Assume $\lambda_1 < 1$ and put $\kappa_1 := (1 - \lambda_1)^{-1}$.*
1. *Let $q_1, \dots, q_{M_A} \in L^2(\mathbb{R}, dy)$ be real-valued, and put $g_j := K_1 q_j$, $f_j := q_j - g_j = (I - K_1) q_j$, $H_{jk} := \langle q_j, f_k\rangle$, $F_{jk} := \langle f_j, f_k\rangle$. Let $W_H, W_F \in \mathbb{R}^{M_A \times M_A}$ be invertible with $\varepsilon_H, \varepsilon_F \in [0, 1)$ satisfying (5.4) for $H$ and $F$. Set $W_{H,\mathrm{sc}} := (1 + \varepsilon_H)^{-1/2} W_H$, define $h_j := \sum_{k=1}^{M_A} (W_{H,\mathrm{sc}})_{jk} g_k$, and let $J_A : \mathbb{C}^{M_A} \to L^2(\mathbb{R}, dy)$ have columns $h_1, \dots, h_{M_A}$. Then $R_A := T_1 - K_1 - J_A J_A^*$ satisfies $0 \le R_A \le T_1 - K_1 \le \frac{\lambda_1}{1 - \lambda_1} K_1$, and for any bounded nonnegative weight $w$ with $w K_1$ Hilbert–Schmidt, putting $(M_w)_{jk} := \langle w K_1 f_j, w K_1 f_k\rangle$,*
   $$
   \operatorname{Tr}(w R_A w) \le \kappa_1 \left(\|w K_1\|_F^2 - \frac{\operatorname{Tr}(W_F M_w W_F^T)}{1 + \varepsilon_F}\right) + \frac{2\varepsilon_H}{1 - \varepsilon_H}\,\kappa_1 \|w K_1\|_F^2. \tag{5.5}
   $$
   *Moreover, for any $w \in \mathbb{C}$ such that $y \mapsto e^{5y/2} g_1(w, e^{2y})$ belongs to $L^2(\mathbb{R}, dy)$, setting $\tilde h_j(w) := \sum_k (W_{H,\mathrm{sc}})_{jk} \int_{\mathbb{R}} e^{5y/2} g_1(w, e^{2y}) q_k(y)\,dy$, we have*
   $$
   \sum_{j=1}^{M_A} |\tilde h_j(w)|^2 \le \kappa_1 \int_{\mathbb{R}} e^{5y} |g_1(w, e^{2y})|^2\,dy,
   \qquad\text{and if } w \in \Omega,\quad
   \sum_{j=1}^{M_A} |\tilde h_j(w)|^2 \le \frac{\lambda_1}{1 - \lambda_1}\,g_1(w, \bar w). \tag{5.6}
   $$
2. *Let $\ell \ge 1$, $z_0, \dots, z_{N_z-1} \in \mathbb{R}$, $(K_{\ell, zz})_{ij} := K_\ell(z_i, z_j)$, and $C_\ell \in \mathbb{R}^{N_z \times M_\ell}$. Put $G_\ell := C_\ell^T K_{\ell, zz} C_\ell$, let $W_\ell, \varepsilon_\ell \in [0, 1)$ satisfy (5.4) for $G_\ell$, and set $C_{\ell,\mathrm{orth}} := (1 + \varepsilon_\ell)^{-1/2} C_\ell W_\ell^T$. Define $u_{\ell, j}(y) := \sum_n (C_{\ell,\mathrm{orth}})_{nj} K_\ell(y, z_n)$ and $\tilde u_{\ell, j}(w) := \sum_n (C_{\ell,\mathrm{orth}})_{nj} e^{(\ell+3/2)z_n} g_\ell(w, e^{2z_n})$ ($w \in \Omega$), and let $J_\ell : \mathbb{C}^{M_\ell} \to L^2(\mathbb{R}, dy)$ have columns $u_{\ell, j}$. Then $0 \le J_\ell J_\ell^* \le K_\ell$, and for all $w \in \Omega$, $\sum_{j=1}^{M_\ell} |\tilde u_{\ell, j}(w)|^2 \le g_\ell(w, \bar w)$. (The same holds for any column subset of $J_\ell$ or $J_A$.) In particular, for $\ell = 1$,*
   $$
   \sum_{j=1}^{M_1} |\tilde u_{1, j}(w)|^2 + \sum_{j=1}^{M_A} |\tilde h_j(w)|^2 \le g_1(w, \bar w) + \sum_{j=1}^{M_A} |\tilde h_j(w)|^2 \le \kappa_1\,g_1(w, \bar w) \qquad (w \in \Omega). \tag{5.7}
   $$
3. *For real vectors $c_{e, 2}, c_{e, 4} \in \mathbb{R}^{N_z}$, put $\psi_\ell(y) := \sum_n c_{e, \ell, n} K_\ell(y, z_n)$, $\tilde\psi_\ell(w) := \sum_n c_{e, \ell, n} e^{(\ell+3/2)z_n} g_\ell(w, e^{2z_n})$, and $q_{e, \ell} := c_{e, \ell}^T K_{\ell, zz} c_{e, \ell}$ ($\ell = 2, 4$). If $q_{e, 2}, q_{e, 4} > 0$, put $q_e := q_{e, 2} + q_{e, 4}$, $\psi_e := \iota_{2, 1}\psi_2 + \iota_{4, 1}\psi_4 \in \mathcal{H}_{1^+}$, and $v_e := q_e^{-1/2} \psi_e$. Then $|v_e\rangle\langle v_e| \le \mathcal{K}_2^{(1^+)} + \mathcal{K}_4^{(1^+)} \le \mathcal{K}_e^{(1^+)}$, $|\tilde\psi_\ell(w)|^2 \le q_{e, \ell} g_\ell(w, \bar w)$ for all $w \in \Omega$, and in Lemma 7 we have $z = D_e^{-1/2} \mathcal{S}_{1^+, 0} \psi_e$ with $D_e := q_e + \|\psi_2\|_{L^2}^2 + \|\psi_4\|_{L^2}^2 + \langle \psi_e, \mathcal{S}_{1^+, 0} \psi_e\rangle \ge q_e$.*

*Proof.* (1) Put $A_1 := (I - K_1)^{-1}$, so $I \le A_1 \le \kappa_1 I$, $A_1 f_j = q_j$, and $H_{jk} = \langle f_j, A_1 f_k\rangle$. Let $Q : \mathbb{C}^{M_A} \to L^2(\mathbb{R})$ have columns $q_j$, and set $\underline{A}_1 := Q H^{-1} Q^*$. Let $P_F$ be the $L^2$-orthogonal projection onto $\mathcal{V} := \operatorname{span}\{f_1, \dots, f_{M_A}\}$, and let $\Pi$ be the orthogonal projection onto $A_1^{1/2}\mathcal{V}$; explicitly, $\Pi = A_1^{1/2} (\sum_{j,k} (H^{-1})_{jk} |f_j\rangle\langle f_k|) A_1^{1/2}$, so $A_1^{1/2} \Pi A_1^{1/2} = \underline{A}_1$. Hence, for every $v \in L^2(\mathbb{R})$,
$$
0 \le \langle v, (A_1 - \underline{A}_1) v\rangle = \|(I - \Pi) A_1^{1/2} v\|^2 = \min_{u \in \mathcal{V}} \|A_1^{1/2}(v - u)\|^2 \le \|A_1^{1/2}(v - P_F v)\|^2 \le \kappa_1 \langle v, (I - P_F) v\rangle.
$$
Set $\widetilde A_1 := Q W_{H,\mathrm{sc}}^T W_{H,\mathrm{sc}} Q^* = (1 + \varepsilon_H)^{-1} Q W_H^T W_H Q^*$. By (5.4), $0 \le \widetilde A_1 \le \underline{A}_1 \le A_1$ and
$$
\underline{A}_1 - \widetilde A_1 \le \bigl((1 - \varepsilon_H)^{-1} - (1 + \varepsilon_H)^{-1}\bigr) Q W_H^T W_H Q^* = \frac{2\varepsilon_H}{1 - \varepsilon_H}\,\widetilde A_1 \le \frac{2\varepsilon_H}{1 - \varepsilon_H}\,A_1 \le \frac{2\varepsilon_H}{1 - \varepsilon_H}\,\kappa_1 I.
$$
Since $T_1 - K_1 = K_1 A_1 K_1$ and $J_A J_A^* = K_1 \widetilde A_1 K_1$, we get $R_A = K_1 (A_1 - \widetilde A_1) K_1 = V_1^* \bigl(V_1(A_1 - \widetilde A_1) V_1^*\bigr) V_1 \ge 0$, $R_A \le K_1 A_1 K_1 \le \frac{\lambda_1}{1-\lambda_1} K_1$ (by functional calculus, as $\frac{t^2}{1-t} \le \frac{\lambda_1}{1-\lambda_1} t$ on $[0, \lambda_1]$), and
$$
R_A \le \kappa_1 K_1 (I - P_F) K_1 + \frac{2\varepsilon_H}{1 - \varepsilon_H}\,\kappa_1 K_1^2.
$$
Since $P_F = \sum_{j,k} (F^{-1})_{jk} |f_j\rangle\langle f_k|$, we have $\operatorname{Tr}(w K_1 P_F K_1 w) = \operatorname{Tr}(F^{-1} M_w) = \operatorname{Tr}(M_w^{1/2} F^{-1} M_w^{1/2}) \ge (1 + \varepsilon_F)^{-1} \operatorname{Tr}(W_F M_w W_F^T)$ by (5.4) (as $M_w \ge 0$), and $\operatorname{Tr}(w K_1^2 w) = \|w K_1\|_F^2$, proving (5.5).

For (5.6), put $k_w(y) := e^{5y/2} \overline{g_1(w, e^{2y})} \in L^2(\mathbb{R})$. Since $q_k$ and $W_{H,\mathrm{sc}}$ are real, $\overline{\tilde h_j(w)} = (W_{H,\mathrm{sc}} Q^* k_w)_j$, so $\sum_j |\tilde h_j(w)|^2 = \langle k_w, \widetilde A_1 k_w\rangle \le \langle k_w, A_1 k_w\rangle \le \kappa_1 \|k_w\|_{L^2}^2$. When $w \in \Omega$, $\overline{g_1(w, e^{2y})} = g_1(\bar w, e^{2y})$, so $k_w = V_1^* \varphi_1(\bar w)$ by Lemma 4(3), and $\|k_w\|_{L^2}^2 \le \|V_1\|_2^2 \|\varphi_1(\bar w)\|_{\mathcal{F}_1}^2 \le \lambda_1 g_1(w, \bar w)$.

(2) Set $\eta_j := \sum_{n=0}^{N_z-1} (C_{\ell,\mathrm{orth}})_{nj} e^{(\ell+3/2)z_n} \varphi_\ell(e^{2z_n}) \in \mathcal{F}_\ell$, and let $\Upsilon : \mathbb{C}^{M_\ell} \to \mathcal{F}_\ell$ have columns $\eta_j$. Then $\Upsilon^* \Upsilon = C_{\ell,\mathrm{orth}}^T K_{\ell, zz} C_{\ell,\mathrm{orth}} = (1 + \varepsilon_\ell)^{-1} W_\ell G_\ell W_\ell^T \le I$, so $E_\ell := \Upsilon \Upsilon^* = \sum_j |\eta_j\rangle\langle \eta_j| \le I_{\mathcal{F}_\ell}$. Since $u_{\ell, j} = V_\ell^* \eta_j$, we have $J_\ell J_\ell^* = V_\ell^* E_\ell V_\ell \le V_\ell^* V_\ell = K_\ell$ and $R_{\ell, K} := K_\ell - J_\ell J_\ell^* = V_\ell^* (I - E_\ell) V_\ell \ge 0$. Also $\tilde u_{\ell, j}(w) = \langle \varphi_\ell(\bar w), \eta_j\rangle_{\mathcal{F}_\ell}$, so $\sum_j |\tilde u_{\ell, j}(w)|^2 = \langle \varphi_\ell(\bar w), E_\ell \varphi_\ell(\bar w)\rangle \le \|\varphi_\ell(\bar w)\|_{\mathcal{F}_\ell}^2 = g_\ell(w, \bar w)$. Since $1 + \frac{\lambda_1}{1-\lambda_1} = \kappa_1$, (5.7) follows.

(3) Put $\eta_{e, \ell} := \sum_n c_{e, \ell, n} e^{(\ell+3/2)z_n} \varphi_\ell(e^{2z_n}) \in \mathcal{F}_\ell$. Then $\|\eta_{e, \ell}\|_{\mathcal{F}_\ell}^2 = q_{e, \ell}$, $\psi_\ell = V_\ell^* \eta_{e, \ell}$, and $|\tilde\psi_\ell(w)|^2 = |\langle \varphi_\ell(\bar w), \eta_{e, \ell}\rangle|^2 \le q_{e, \ell} g_\ell(w, \bar w)$. For any $\chi \in \mathcal{H}_{1^+}$, setting $\chi_\ell := \iota_{\ell, 1}^* \chi$, Cauchy–Schwarz gives
$$
|\langle \psi_e, \chi\rangle|^2 = \bigl|\langle \eta_{e, 2}, V_2 \chi_2\rangle + \langle \eta_{e, 4}, V_4 \chi_4\rangle\bigr|^2
\le (q_{e, 2} + q_{e, 4})\bigl(\|V_2 \chi_2\|^2 + \|V_4 \chi_4\|^2\bigr)
= q_e \langle \chi, (\mathcal{K}_2^{(1^+)} + \mathcal{K}_4^{(1^+)}) \chi\rangle.
$$
By orthogonality of $\iota_{2, 1}$ and $\iota_{4, 1}$, $\|\psi_e\|^2 = \|\psi_2\|_{L^2}^2 + \|\psi_4\|_{L^2}^2$, so $D = D_e / q_e \ge 1$ and $z = D^{-1/2} \mathcal{S}_{1^+, 0} v_e = D_e^{-1/2} \mathcal{S}_{1^+, 0} \psi_e$. $\square$

Note also that $T_1 \le \kappa_1 K_1$ and $K_1^2 \le \lambda_1 K_1$ (by functional calculus on $[0, \lambda_1]$); evaluating on the feature map gives $K_1^2(y, y) = \|V_1^* (e^{5y/2}\varphi_1(e^{2y}))\|_{L^2}^2 \le \lambda_1 K_1(y, y)$ for all $y \in \mathbb{R}$. We write $T_{1, \mathrm{mid}} := K_1 + J_A J_A^*$ (so $T_1 = T_{1, \mathrm{mid}} + R_A$ and $T_{1, \mathrm{mid}}(y, y) \le \kappa_1 K_1(y, y)$) and $T_{1, A} := J_A J_A^*$.

---

## 6. Weighted Cauchy–Schwarz Trace Bounds

Define the radial weight $w(y) := (e^{2y} + A^2)^{-5/8}$ (so $w(y)^2 = (r^2 + A^2)^{-5/4}$ for $r = e^y$). Since $A = \frac{a}{1+a} < \frac{1}{2}$, we have $1 - \frac{15}{4} A^2 > \frac{1}{16} > 0$, and for every $u \in \mathbb{R}^3$ with $r = |u|$,
$$
1 + |u - A e_3|^2 - \frac{3}{4}(r^2 + A^2) \ge 1 + (r - A)^2 - \frac{3}{4}(r^2 + A^2) = \left(\frac{r}{2} - 2A\right)^2 + 1 - \frac{15}{4} A^2 > 0. \tag{6.1}
$$
Also, for every $r > 0$,
$$
\int_{-1}^1 \frac{dt}{\sqrt{r^2 + A^2 - 2 A r t}} = \frac{(r + A) - |r - A|}{A r} = \frac{2}{\max(r, A)} \le \frac{2\sqrt{2}}{\sqrt{r^2 + A^2}}. \tag{6.2}
$$
Setting $C_{w, 2} := 2\sqrt{2}\,(4/3)^{3/4}$ and $C_{w, 3} := (4/3)^{5/4}$, (6.1) and (6.2) imply, for all $r > 0$,
$$
\int_{-1}^1 \frac{dt}{|u - A e_3|\,(1 + |u - A e_3|^2)^{3/4}} \le C_{w, 2}\,(r^2 + A^2)^{-5/4},
\qquad
\frac{1}{(1 + |u - A e_3|^2)^{5/4}} \le C_{w, 3}\,(r^2 + A^2)^{-5/4}, \tag{6.3}
$$
where $u = r(\sqrt{1-t^2}, 0, t)$. For any measurable $f : [0, \infty) \to [0, \infty)$, define
$$
\mathrm{CS}_2(f) := \sup_{c \in [-1, 1]} \int_{\mathbb{R}} \rho^{1/2}(1 + \rho^2)^{3/4}\,f\bigl(r_u(x, c)\bigr)\,dx \qquad (\rho = e^x). \tag{6.4}
$$

**Lemma 11 (Weighted trace bounds).**
1. *Let $\mathcal{A}_\ell$ be a single-partial-wave fiberwise operator as in Section 4.3 with radial operator $A_\ell \ge 0$, and let $\mathcal{B}$ admit a continuous feature map with diagonal $B(s, s; e_3) \le f(|s + A e_3|)$. Then for all $S \in \mathbb{R}$,*
   $$
   \operatorname{Tr}_{\mathrm{PW}}(\mathcal{A}_\ell, \mathcal{B}; S) \le 2\pi(2\ell + 1)\,C_{w, 2}\,\operatorname{Tr}(w A_\ell w)\,\mathrm{CS}_2(f). \tag{6.5}
   $$
   *In particular, if $\mathcal{B} = \mathcal{B}_1$ is an $\ell = 1$ operator with $B_1(y, y) \le r^3 g(r)$, then $f(r) = \frac{3}{4\pi} g(r)$ and the prefactor becomes $\frac{3}{2}(2\ell + 1)\,C_{w, 2}\,\operatorname{Tr}(w A_\ell w)\,\mathrm{CS}_2(g)$.*
2. *On $\mathcal{H}_{1^+}$, let $\mathcal{A}$ be as in Lemma 6(2) with $\|\alpha(x, c)\|^2 \le a_*(x, c)$, and fix $X_0 > 0$. Define*
   $$
   I_{\le} := \int_{-1}^1 dc \int_{-\infty}^{X_0} \rho^{1/2}(1 + \rho^2)^{5/4} a_*(x, c)\,dx,
   \quad
   I_{>} := \int_{-1}^1 dc \int_{X_0}^\infty \rho^{1/2}(1 + \rho^2)^{3/4} a_*(x, c)\,dx,
   \quad
   J_{>} := \int_{-1}^1 dc \int_{X_0}^\infty \sqrt{a_*(x, c)}\,dx.
   $$
   *Then for any $\ell \ge 1$ and $\mathcal{R}_\ell = \iota_{\ell, 1} R_\ell \iota_{\ell, 1}^*$ with $R_\ell = V_\ell^* M V_\ell \ge 0$,*
   $$
   \|\mathcal{A}^{1/2} \mathcal{S}_{1^+, 0} \mathcal{R}_\ell^{1/2}\|_F^2 \le \left(\sqrt{I_{\le}\,C_{w, 3}\,\operatorname{Tr}(w R_\ell w)} + \sqrt{I_{>}\,C_{w, 2}\,\frac{2\ell + 1}{4}\,\operatorname{Tr}(w R_\ell w)}\right)^2. \tag{6.6}
   $$
   *Moreover, for $\mathcal{K}_{\ge 19}^{(1^+)}$, putting $r_{\max} := A + e^{-X_0}$, $q_{>} := q\bigl((2 r_{\max}^2 + C)/(2a r_{\max}^2)\bigr)$, and $b_{>} := \frac{1}{4}\bigl(\frac{39}{1 - q_{>}^2} + \frac{4 q_{>}^2}{(1 - q_{>}^2)^2}\bigr) \sup_{r \in [0, r_{\max}]} r^{-3} K_{19}(\ln r, \ln r)$ (where $r^{-3} K_{19}(\ln r, \ln r) = r^{38} g_{19}(r^2, r^2)$),*
   $$
   \bigl\|\mathcal{A}^{1/2} \mathcal{S}_{1^+, 0} (\mathcal{K}_{\ge 19}^{(1^+)})^{1/2}\bigr\|_F^2 \le \left(\sqrt{\frac{I_{\le}\,C_{w, 3}\,\operatorname{Tr}(w K_{19} w)}{1 - q_a^2}} + J_{>}\sqrt{b_{>}}\right)^2. \tag{6.7}
   $$

*Proof.* Put $\gamma_2(x) := e^{2x}(1 + e^{2x})^{-3/4}$ and $\gamma_3(x) := e^{3x}(1 + e^{2x})^{-5/4}$. With $\rho = e^x$, we have $\gamma_2(-x)^{-1} = \rho^2(1 + \rho^{-2})^{3/4} = \rho^{1/2}(1 + \rho^2)^{3/4}$ and $\gamma_3(-x)^{-1} = \rho^3(1 + \rho^{-2})^{5/4} = \rho^{1/2}(1 + \rho^2)^{5/4}$. Also, under $(x, c) \mapsto (y_u, t_u)$, $e^{3x} r_u^{-3}\,dx\,dc = dy_u\,dt_u$ and $e^x = |u - A e_3|$.

(1) In (4.11), $A(e^x \hat s(c), e^x \hat s(c); e_3) = \frac{2\ell+1}{4\pi} r_u^{-3} A_\ell(y_u, y_u)$. Applying Cauchy–Schwarz in $x$ with $\gamma_2(x)^{1/2} \gamma_2(x)^{-1/2}$ and substituting $x' = -x$ in the second factor gives
$$
\left(\int_{\mathbb{R}} \sqrt{r_u^{-3} A_\ell(y_u, y_u)\,f(r_u(-x, c))}\,dx\right)^2
\le \left(\int_{\mathbb{R}} \gamma_2(x)\,r_u^{-3} A_\ell(y_u, y_u)\,dx\right) \mathrm{CS}_2(f).
$$
Integrating over $c \in [-1, 1]$, changing variables to $(y_u, t_u)$ (so $\gamma_2(x) r_u^{-3}\,dx\,dc = |u - A e_3|^{-1}(1 + |u - A e_3|^2)^{-3/4}\,dy_u\,dt_u$), applying (6.3), and noting $8\pi^2 \cdot \frac{2\ell+1}{4\pi} = 2\pi(2\ell+1)$ yields (6.5).

(2) In (4.12), split the $x$-integral into $x \le X_0$ and $x > X_0$. For $\mathcal{R}_\ell$, $\|\beta(x', c)\|^2 = r_u(x', c)^{-3} R_\ell(y_u, y_u) \widetilde P_\ell^1(t_u)^2$. On $x \le X_0$, Cauchy–Schwarz with $\gamma_3(-x)^{-1/2} \gamma_3(-x)^{1/2}$ and $x' = -x$ gives $\sqrt{I_{\le}}$ times the square root of
$$
\int_{-1}^1 dc \int_{\mathbb{R}} dx'\,\gamma_3(x')\,r_u^{-3} R_\ell(y_u, y_u) \widetilde P_\ell^1(t_u)^2
\le C_{w, 3} \int_{\mathbb{R}} w(y)^2 R_\ell(y, y) \left(\int_{-1}^1 \widetilde P_\ell^1(t)^2\,dt\right) dy = C_{w, 3}\,\operatorname{Tr}(w R_\ell w),
$$
by (6.3). On $x > X_0$, Cauchy–Schwarz with $\gamma_2(-x)$, (4.5) ($\widetilde P_\ell^1(t)^2 \le \frac{2\ell+1}{4}$), and (6.3) yields (6.6). For (6.7), $\|\beta(x', c)\|^2 = \sum_{\ell \ge 19 \text{ odd}} r_u^{-3} K_\ell(y_u, y_u) \widetilde P_\ell^1(t_u)^2$. On $x \le X_0$, the same $\gamma_3$ step and Lemma 4(1) give $\sum_{k=0}^\infty \operatorname{Tr}(w K_{19+2k} w) \le (1 - q_a^2)^{-1} \operatorname{Tr}(w K_{19} w)$. On $x > X_0$, $r_v = r_u(-x, c) \le A + e^{-x} \le r_{\max}$, so Lemma 4(1) gives $K_{19+2k}(\ln r_v, \ln r_v) \le q_{>}^{2k} K_{19}(\ln r_v, \ln r_v)$, and (4.5) with $\sum_{k=0}^\infty (39 + 4k) q_{>}^{2k} = \frac{39}{1 - q_{>}^2} + \frac{4 q_{>}^2}{(1 - q_{>}^2)^2}$ gives $\|\beta(-x, c)\|^2 \le b_{>}$. $\square$

---

## 7. Analytic Quadrature, Complex-Strip Bounds, and Truncation Tails

### 7.1. General quadrature, interpolation, and $S$-interval lemmas

**Lemma 12 (Trapezoidal rule, Chebyshev interpolation, and Fejér-1 rule).** *Let $(\mathcal{E}, \|\cdot\|)$ be a finite-dimensional complex normed space.*
1. *(Trapezoidal rule.) Let $h > 0$, $0 < \delta < \delta'$, and let $f : \{z \in \mathbb{C} : |\operatorname{Im} z| < \delta'\} \to \mathcal{E}$ be holomorphic with $f(\cdot), f(\cdot \pm i\delta) \in L^1(\mathbb{R}; \mathcal{E})$, $\sum_{k \in \mathbb{Z}} \|f(k h)\| < \infty$, and $\int_{-\delta}^\delta \|f(\pm(n + \frac{1}{2})h + i v)\|\,dv \to 0$ as $n \to \infty$. Then*
   $$
   \left\| h \sum_{k \in \mathbb{Z}} f(k h) - \int_{\mathbb{R}} f(u)\,du \right\| \le \frac{1}{e^{2\pi\delta/h} - 1} \left(\int_{\mathbb{R}} \|f(u + i\delta)\|\,du + \int_{\mathbb{R}} \|f(u - i\delta)\|\,du\right). \tag{7.1}
   $$
   *Moreover, for any nonincreasing $g : [X, \infty) \to [0, \infty)$, $h \sum_{k=1}^\infty g(X + k h) \le \int_X^\infty g(t)\,dt$.*
2. *(Chebyshev-1 interpolation and Fejér-1 quadrature.) Let $N \ge 1$, $0 < \rho < \rho'$, and let $F : \{\theta \in \mathbb{C} : |\operatorname{Im}\theta| < \rho'\} \to \mathcal{E}$ be even, $2\pi$-periodic, and holomorphic. Define $f(\cos\theta) := F(\theta)$ for $\theta \in [0, \pi]$, and put $M_{\mathrm{avg}} := \frac{1}{2\pi}\int_0^{2\pi} \|F(\theta_0 + i\rho)\|\,d\theta_0$. Let $\theta_j := \frac{(2j+1)\pi}{2N}$ and $c_j := \cos\theta_j$ ($j = 0, \dots, N - 1$). Let $p_{N-1}(t) := \sum_{m=0}^{N-1} \hat c_m T_m(t)$ with $\hat c_0 := \frac{1}{N}\sum_{j=0}^{N-1} f(c_j)$ and $\hat c_m := \frac{2}{N}\sum_{j=0}^{N-1} f(c_j)\cos(m\theta_j)$ ($1 \le m < N$), and let $w_j := \frac{2}{N}\bigl(1 - 2\sum_{m=1}^{\lfloor(N-1)/2\rfloor} \frac{\cos(2m\theta_j)}{4m^2 - 1}\bigr)$. Then $\sum_{j=0}^{N-1} w_j = 2$, and*
   $$
   \sup_{t \in [-1, 1]} \|f(t) - p_{N-1}(t)\| \le \frac{4 M_{\mathrm{avg}}\,e^{-N\rho}}{1 - e^{-\rho}},
   \qquad
   \left\| \int_{-1}^1 f(c)\,dc - \sum_{j=0}^{N-1} w_j f(c_j) \right\| \le \frac{8 M_{\mathrm{avg}}\,e^{-N\rho}}{1 - e^{-\rho}}. \tag{7.2}
   $$

*Proof.* (1) By Hahn–Banach, it suffices to prove (7.1) for $\mathcal{E} = \mathbb{C}$. Put $R_n := (n + \frac{1}{2})h$. By the residue theorem on the rectangle $[-R_n, R_n] \times [-\delta, \delta]$, $h\sum_{k=-n}^n f(k h) = \oint \frac{1}{2i}\cot(\frac{\pi z}{h}) f(z)\,dz$. On the vertical edges, $|\cot(\pm(n+\frac{1}{2})\pi + i\pi v/h)| = |\tanh(\pi v/h)| \le 1$, so their contribution vanishes as $n \to \infty$. Using $\frac{1}{2i}\cot(\frac{\pi z}{h}) = -\frac{1}{2} - \frac{e^{2\pi i z/h}}{1 - e^{2\pi i z/h}}$ on $z = u + i\delta$ (traversed right to left) and $+\frac{1}{2} + \frac{e^{-2\pi i z/h}}{1 - e^{-2\pi i z/h}}$ on $z = u - i\delta$ (traversed left to right), together with $\int_{-R_n}^{R_n} f(u \pm i\delta)\,du \to \int_{\mathbb{R}} f(u)\,du$ (Cauchy's theorem) and $\bigl|\frac{e^{\pm 2\pi i(u \pm i\delta)/h}}{1 - e^{\pm 2\pi i(u \pm i\delta)/h}}\bigr| \le \frac{e^{-2\pi\delta/h}}{1 - e^{-2\pi\delta/h}} = (e^{2\pi\delta/h} - 1)^{-1}$, letting $n \to \infty$ gives (7.1). The tail bound is $h g(X + kh) \le \int_{X+(k-1)h}^{X+kh} g(t)\,dt$ summed over $k \ge 1$.

(2) Since $F$ is even, $2\pi$-periodic, and holomorphic, $F(\theta) = a_0 + \sum_{k=1}^\infty a_k \cos(k\theta)$ with $a_k = \frac{1}{\pi}\int_0^{2\pi} F(\theta) e^{i k \theta}\,d\theta$ ($k \ge 1$). Shifting the contour to $\theta = \theta_0 + i\rho$ (vertical sides cancel by $2\pi$-periodicity) gives $\|a_k\| \le 2 e^{-k\rho} M_{\mathrm{avg}}$, so $f(t) = a_0 + \sum_{k=1}^\infty a_k T_k(t)$ converges uniformly on $[-1, 1]$. By discrete orthogonality $\sum_{j=0}^{N-1} \cos(r\theta_j)\cos(m\theta_j) = N\delta_{r,0}\delta_{m,0} + \frac{N}{2}\delta_{r,m}(1 - \delta_{r,0})$ ($0 \le r, m < N$), the operator $\mathcal{I}_{N-1} : f \mapsto p_{N-1}$ reproduces $T_r$ for $0 \le r < N$. For any $k \ge N$, write $k = 2qN \pm r$ with $q \in \mathbb{Z}_{\ge 0}$ and $0 \le r \le N$; then $\cos(k\theta_j) = (-1)^q \cos(r\theta_j)$ (which is $0$ if $r = N$), so $\mathcal{I}_{N-1}(T_k) = (-1)^q T_r$ (or $0$), giving $|T_k(t) - \mathcal{I}_{N-1}(T_k)(t)| \le 2$ on $[-1, 1]$. Summing $2\|a_k\|$ over $k \ge N$ gives the first bound in (7.2). Since $\int_{-1}^1 T_0 = 2$, $\int_{-1}^1 T_{2m} = -\frac{2}{4m^2 - 1}$ ($m \ge 1$), and $\int_{-1}^1 T_{2m-1} = 0$, we have $\sum_{j=0}^{N-1} w_j f(c_j) = \int_{-1}^1 p_{N-1}(c)\,dc$; in particular $\sum_j w_j = 2$, and integrating the first bound in (7.2) over $[-1, 1]$ (length $2$) yields the second bound in (7.2). $\square$

*(Remark: every strip condition verified in `verify.py` below is a strict inequality in the strip half-width, so by continuity it holds on a slightly wider open strip $\delta' > \delta$ or $\rho' > \rho$, and every $x$- or $y$-integrand decays uniformly to $0$ on the vertical edges as noted below.)*

For a real cosine polynomial $T(S) = d_0 + 2\sum_{k=1}^{K} d_k \cos(S k h_x)$, we have $T'(S) = -2\sum_{k=1}^K k h_x d_k \sin(S k h_x)$ and $|T''(S)| \le M_2 := 2\sum_{k=1}^K (k h_x)^2 |d_k|$, so Taylor's theorem gives $|T(S) - T(S_0)| \le \delta_S |T'(S_0)| + \frac{1}{2}\delta_S^2 M_2$ for all $S \in [S_0 - \delta_S, S_0 + \delta_S]$. For a matrix trigonometric polynomial $H(S) = \sum_n e^{i S x_n} H_n$, since $|e^{i S x_n} - e^{i S_0 x_n}| \le |S - S_0|\,|x_n|$, we have $\|H(S) - H(S_0)\|_2 \le |S - S_0| \sum_n |x_n|\,\|H_n\|_F$.

### 7.2. One-dimensional $y$-bounds and $s$-panel Chebyshev bounds

Write $K_1(y, z) = \frac{1}{\pi}(d + C e^{-2y})^{-1/4}(d + C e^{-2z})^{-1/4} \Psi_1(\Sigma)$, where $\Sigma := 2\cosh(y - z) + C e^{-(y+z)} \ge 2$ and $\Psi_1(\Sigma) := \frac{a}{\Sigma^2}\Phi_1(2a/\Sigma) = \int_{-1}^1 \frac{t}{\Sigma - 2at}\,dt$. Since $\Phi_1(2a/\Sigma) \le \Phi_1(a)$:
- $K_1(y, z) \le C_{\mathrm{dec}} e^{-2|y-z|}$ and $K_1(y, z) \le M_{K_1} := C_{\mathrm{dec}}/4$, where $C_{\mathrm{dec}} := \frac{a\Phi_1(a)}{\pi\sqrt{d}}$ (using $\Sigma \ge e^{|y-z|}$ and $\Sigma \ge 2$).
- Since $\Sigma \ge e^{z-y} + C e^{-y-z} \ge 2\sqrt{C}\,e^{-y}$, $K_1(y, z) \le C_{\mathrm{left}} e^{5y/2}$ with $C_{\mathrm{left}} := \frac{a\Phi_1(a)}{4\pi C^{5/4} d^{1/4}}$; on the diagonal, $\Sigma \ge C e^{-2y}$ gives $K_1(y, y) \le C_{\mathrm{diag,L}} e^{5y}$ with $C_{\mathrm{diag,L}} := \frac{a\Phi_1(a)}{\pi C^{5/2}}$.
- $\Psi_1$ is strictly positive and strictly decreasing on $[2, \infty)$ (from $\Psi_1(\Sigma) = a\int_{-1}^1 \frac{1-t^2}{(\Sigma - 2at)^2}\,dt$), and $|\Psi_1'(\Sigma)| \le \int_{-1}^1 \frac{dt}{(\Sigma - 2at)^2} = \frac{2}{\Sigma^2 - 4a^2} \le \frac{1}{2d}$. Thus for $\Sigma_0 := 2\cosh(y - z)$, $0 \le \frac{1}{\pi}(\Psi_1(\Sigma_0) - \Psi_1(\Sigma)) \le \frac{C e^{-(y+z)}}{2\pi d}$.

**Single-variable $y$-strip ($\delta_y = 32/100$).** Assume $\cos\delta_y > a$ and $\cos(2\delta_y) > 0$. For $y \in \mathbb{R}$, $z = u + i v$ with $|v| \le \delta_y$, and any $\ell \ge 0$, in (3.11) we have $\operatorname{Re}(d + C e^{-2z}) = d + C e^{-2u}\cos(2v) \ge \cos(2\delta_y)(d + C e^{-2u}) > 0$ and $\operatorname{Re}(2\cosh(y - z) + C e^{-(y+z)} - 2at) \ge 2(\cos\delta_y \cosh(y - u) - a) > 0$. Since $|P_\ell(t)| \le 1$,
$$
|K_\ell(y, u + i v)| \le \frac{1}{\pi \sqrt{d}\,(\cos 2\delta_y)^{1/4}(\cos\delta_y \cosh(y - u) - a)} \le M_{K_1, s} := \frac{1}{\pi\sqrt{d}\,(\cos 2\delta_y)^{1/4}(\cos\delta_y - a)}, \tag{7.3}
$$
and for $u < 0$ (using $d + C e^{-2u} \ge C e^{-2u}$) this improves by $(d/C)^{1/4} e^{u/2}$. Integrating (7.3) in $u$ (or $y$) via (3.16) with $\sin\varphi = a/\cos\delta_y$ (and $\frac{\pi}{2} + \varphi < \pi$) gives
$$
\int_{\mathbb{R}} |K_\ell(y, u + i v)|\,du \le L_{K_1, s} := \frac{2}{\sqrt{d}\,(\cos 2\delta_y)^{1/4}\sqrt{\cos^2\delta_y - a^2}}. \tag{7.4}
$$
Hence for any $q \in L^2(\mathbb{R})$, $(K_1 q)(z)$ is holomorphic on $|\operatorname{Im} z| \le \delta_y$, decays to $0$ uniformly in $|v| \le \delta_y$ as $|u| \to \infty$ (convolution of two $L^2$ functions), and satisfies $|(K_1 q)(u + i v)| \le \sqrt{M_{K_1, s} L_{K_1, s}}\,\|q\|_{L^2}$ and $\|(K_1 q)(\cdot + i v)\|_{L^2} \le L_{K_1, s}\|q\|_{L^2}$ (by Schur's test). Also, for any $v$ with $\cos(2v) > 0$, $|e^{2(u+iv)} + A^2| \ge \cos(2v)(e^{2u} + A^2)$, so $|w(u + i v)^2| \le (\cos 2v)^{-5/4} w(u)^2$, with $\int_0^\infty w(u)^2\,du \le \frac{2}{5}$ and $\int_{-\infty}^0 w(u)^2 e^u\,du \le A^{-5/2}$.

**Trial basis for $q_j$.** Each $q_j = \sum_{m=0}^{N_g-1} C_{q, mj} \phi_m$ ($N_g = 168$) is a linear combination of Gaussians $\phi_m(y) = \exp(-(y - c_m)^2/(2\sigma_m^2))$ and one tail function $\phi_{167}(y) = (e^{k_0(y - y_0)} + e^{-(y - y_0)})^{-1}$ ($0 < k_0 < 1$, $y_0 = 10$). For $|\operatorname{Im} y| = \delta \in [0, \pi/2)$: $|\phi_m(u + i\delta)| = e^{\delta^2/(2\sigma_m^2)} \phi_m(u)$ (so $\|\cdot\|_\infty = e^{\delta^2/(2\sigma_m^2)}$, $\|\cdot\|_1 = \sqrt{2\pi}\sigma_m e^{\delta^2/(2\sigma_m^2)}$); and for $t = u - y_0$, $|e^{k_0(t+i\delta)} + e^{-(t+i\delta)}| \ge e^{k_0 t}\cos(k_0\delta) + e^{-t}\cos\delta \ge \cos\delta\,(e^{k_0 t} + e^{-t})$ (since $\cos(k_0\delta) \ge \cos\delta > 0$), so $|\phi_{167}(u+i\delta)| \le (\cos\delta)^{-1}$ and $\|\phi_{167}(\cdot + i\delta)\|_1 \le (\cos\delta)^{-1}(1 + k_0^{-1})$. For $|y - c_m| \ge D_m > 0$, $(y - c_m)^2 \ge D_m^2 + 2 D_m(|y - c_m| - D_m)$, giving $\phi_m(y) \le e^{-D_m^2/(2\sigma_m^2)} e^{-(D_m/\sigma_m^2)(|y-c_m| - D_m)}$. For $g_j = K_1 q_j$ on $y > 150$, splitting $z \le 130$ and $z > 130$ (where $|q_j(z)| \le c_{\mathrm{eff}} e^{-k_0(z - y_0)}$ with $c_{\mathrm{eff}} := |C_{q, 167, j}| + e^{k_0(130 - y_0)} \sum_{m=0}^{166} |C_{q, mj}| e^{-(130 - c_m)^2/(2\sigma_m^2)}$ once $(130 - c_m)/\sigma_m^2 > k_0$) uses $\int_{\mathbb{R}} e^{-2|y-z|} e^{-k_0(z-y_0)}\,dz = \frac{4}{4 - k_0^2} e^{-k_0(y-y_0)}$. For $K_1 f_j$ on $y < -12$, $\|f_j\|_{L^1} \le (1 + \lambda_1)\|q_j\|_{L^1} \le 2\|q_j\|_{L^1}$.

**$s$-coordinate and diagonal strip ($\delta_2 = 16/100$).** Set $s(r) := \frac{1}{2}\ln(r^2 + C/8)$, so $e^{2s} = r^2 + C/8$. Assume $c_2 := \cos(2\delta_2) > a$, and put $q_s := q(c_2/a) = \frac{a}{c_2 + \sqrt{c_2^2 - a^2}} < 1$ and $M_{s,\mathrm{base}} := \frac{1}{\pi\sqrt{d c_2}\,(c_2 - a)}$. For any $s = u + i v \in \mathbb{C}$ with $|v| \le \delta_2$, put $w := e^{2s} - C/8$. Then $2\operatorname{Re} w + C \ge 2 c_2 e^{2u} + \frac{3}{4} C$ and $2a|w| \le 2a e^{2u} + \frac{a}{4} C$, so for every $t \in [-1, 1]$ (with $\tau = |t|$),
$$
2\operatorname{Re} w + C - 2a|w| t \ge 2 e^{2u}(c_2 - a\tau) + \frac{C}{4}(3 - a\tau) > 2 e^{2u}(c_2 - a\tau) > 0.
$$
Thus $w \in \Omega$ for all $u \in \mathbb{R}$. Also $|d w + C| \ge \operatorname{Re}(d w + C) \ge d c_2 e^{2u} + (1 - d/8) C \ge d c_2 e^{2u}$. By (3.15) and (3.9) (with $z = c_2/a$),
$$
e^{(2\ell + 3)u} g_\ell(w, \bar w) \le \frac{e^{3u}}{\pi \sqrt{d c_2}\,e^u} \int_{-1}^1 q_s^\ell\,\frac{dt}{2 e^{2u}(c_2 - a)} = M_{s,\mathrm{base}}\,q_s^\ell \qquad (\ell \ge 0). \tag{7.5}
$$
The same estimate holds for $w = e^{2(u+iv)}$ (used for $\operatorname{Tr}(w R_{\ell, K} w)$, $\operatorname{Tr}(w K_{19} w)$, and the $J_A$ slice tail at step $h_w = 1/40$, where $|K_\ell(y, y)| \le e^{(2\ell+3)u} g_\ell(e^{2y}, e^{2\bar y})$ by Lemma 4(3) and $\sum_j |u_{\ell, j}(y)|^2 \le e^{(2\ell+3)u} g_\ell(e^{2y}, e^{2\bar y})$ by Lemma 10(2), giving $|K_\ell(y, y) - \sum_j u_{\ell, j}(y)^2| \le 2 e^{(2\ell+3)u} g_\ell(e^{2y}, e^{2\bar y})$), and for $u < 0$ using $|d e^{2(u+iv)} + C| \ge \operatorname{Re}(d e^{2(u+iv)} + C) \ge C \ge C c_2$ yields the extra factor $(d/C)^{1/2} e^u$. Set $s_0 := \frac{1}{2}\ln(C/8)$ and $s_1 := s_0 + 21/2$. On each panel $[s_0 + p/2, s_0 + (p+1)/2]$ ($p = 0, \dots, 20$, midpoint $s_{\mathrm{mid}} = s_0 + p/2 + 1/4$, half-width $1/4$), setting $s = s_{\mathrm{mid}} + \frac{1}{4}\cos(\theta_0 + i\rho_s)$ with $\rho_s := \operatorname{arsinh}(4\delta_2) = \operatorname{arsinh}(16/25)$ keeps $|\operatorname{Im} s| = \delta_2 |\sin\theta_0| \le \delta_2$, so (7.5), Lemma 10, and Lemma 12(2) (in $\mathcal{E} = \mathbb{C}^M$ with $\|\cdot\|_2$) bound the $\ell^2$-norm interpolation error of $\hat u_{\ell, j}(s) := e^{(\ell+3/2)s} \tilde u_{\ell, j}(e^{2s} - C/8)$, $\hat h_j(s) := e^{5s/2} \tilde h_j(e^{2s} - C/8)$, and $\hat\psi_\ell(s) := e^{(\ell+3/2)s} \tilde\psi_\ell(e^{2s} - C/8)$ uniformly on $[s_0, s_1]$.

To evaluate $\hat g_j(s_m) = e^{5s_m/2}\int_{\mathbb{R}} e^{5z/2} g_1(r_m^2, e^{2z}) q_j(z)\,dz$ at each node $s_m \in [s_0, s_1]$ ($r_m^2 = e^{2s_m} - C/8 > 0$) on $z = u + i v$ ($|v| \le \delta_y$), rotate the denominator of $g_1$ by $e^{-iv}$:
$$
\operatorname{Re}\bigl(e^{-iv}(r_m^2 + C + e^{2u+2iv} - 2a r_m e^{u+iv} t)\bigr) = (r_m^2 + C + e^{2u})\cos v - 2a r_m e^u t \ge 2 e^{s_m + u}(\cos\delta_y - a),
$$
since $r_m^2 + C > e^{2s_m}$ and $r_m < e^{s_m}$. Since $d r_m^2 + C \ge d e^{2s_m}$ and $\int_{-1}^1 (1 - t^2)\,dt = \frac{4}{3}$, we obtain
$$
\bigl|e^{5s_m/2} e^{5z/2} g_1(r_m^2, e^{2z})\bigr| \le M_{sg, s} := \frac{a}{3\pi\sqrt{d}\,(\cos 2\delta_y)^{1/4}(\cos\delta_y - a)^2}. \tag{7.6}
$$
For real $z < -12$, $\frac{e^{5s_m/2}}{(d r_m^2 + C)^{1/4}(r_m^2 + C)^2} \le \frac{e^{2s_m}}{d^{1/4}(r_m^2 + C)^2} \le d^{-1/4} C^{-1}$ gives the bound $\frac{a\Phi_1(a)}{\pi d^{1/4} C^{5/4}} e^{5z/2}$; for real $z > 26$, $\frac{e^{5s_m/2}}{(d r_m^2 + C)^{1/4}} \le d^{-1/4} e^{2s_1}$ and $\frac{e^{5z/2}}{(d e^{2z} + C)^{1/4} e^{4z}} \le d^{-1/4} e^{-2z}$ give $C_{\mathrm{dec}} e^{2(s_1 - 26)}$.

### 7.3. Complex solid harmonics and RKHS strip bounds in $x$ and $\theta$

**Lemma 13 (Complex solid-harmonic and Legendre bounds).** *For every $\ell \in \{1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 17\}$ and $0 \le m \le \min(\ell, 3)$, the polynomial identity*
$$
\frac{1}{2\pi}\int_0^{2\pi} (t + i s \cos\phi)^\ell \cos(m\phi)\,d\phi = i^m \frac{\ell!}{(\ell + m)!}\,s^m P_\ell^{(m)}(t) \qquad (s^2 = 1 - t^2) \tag{7.7}
$$
*holds (verified in exact rational arithmetic in `verify.py` via $\frac{1}{2\pi}\int_0^{2\pi} \cos^j\phi \cos(m\phi)\,d\phi = 2^{-j}\binom{j}{(j-m)/2}$ for $j - m \in 2\mathbb{Z}_{\ge 0}$, else $0$). Consequently:*
1. *For $u = (u_\perp, u_z) = u_R + i u_I \in \mathbb{C}^2$ ($u_R, u_I \in \mathbb{R}^2$), the homogeneous polynomial $\mathcal{Y}_{\ell, m}(u_\perp, u_z) := r^\ell \widetilde P_\ell^m(u_z/r)$ (with $r^2 = u_\perp^2 + u_z^2$, $s = u_\perp/r$) satisfies $\mathcal{Y}_{\ell, m}(-u_\perp, u_z) = (-1)^m \mathcal{Y}_{\ell, m}(u_\perp, u_z)$ and*
   $$
   |\mathcal{Y}_{\ell, m}(u_\perp, u_z)| \le C_{\ell, m}\,(|u_R| + |u_I|)^\ell,
   \qquad
   C_{\ell, m} := \sqrt{\frac{2\ell + 1}{2}}\,\frac{\sqrt{(\ell + m)!(\ell - m)!}}{\ell!}
   \quad \Bigl(\text{and } C_{1, 1} := \sqrt{\tfrac{3}{4}}\Bigr). \tag{7.8}
   $$
2. *For $w_1 = (x_1, z_1) = w_{1R} + i w_{1I}$ and $w_2 = (x_2, z_2) = w_{2R} + i w_{2I}$ in $\mathbb{C}^2$, the polynomial $\mathcal{P}_\ell(w_1, w_2) := r_1^\ell r_2^\ell P_\ell\bigl((w_1 \cdot w_2)/(r_1 r_2)\bigr)$ (where $w_1 \cdot w_2 := x_1 x_2 + z_1 z_2$, $r_k^2 := w_k \cdot w_k$) satisfies*
   $$
   |\mathcal{P}_\ell(w_1, w_2)| \le (|w_{1R}| + |w_{1I}|)^\ell (|w_{2R}| + |w_{2I}|)^\ell. \tag{7.9}
   $$

*Proof.* (1) Homogenizing (7.7) with $t = u_z/r$, $s = u_\perp/r$ gives $\mathcal{Y}_{\ell, m}(u_\perp, u_z) = i^{-m} C_{\ell, m} \frac{1}{2\pi}\int_0^{2\pi} (u_z + i u_\perp \cos\phi)^\ell \cos(m\phi)\,d\phi$. For any real $(p_\perp, p_z)$, $|p_z + i p_\perp \cos\phi| = \sqrt{p_z^2 + p_\perp^2 \cos^2\phi} \le |p|$, so $|u_z + i u_\perp \cos\phi| \le |u_R| + |u_I|$ by the triangle inequality. For $(\ell, m) = (1, 1)$, $\mathcal{Y}_{1, 1}(u_\perp, u_z) = \sqrt{3/4}\,u_\perp$ directly, and $|u_\perp| \le |u_R| + |u_I|$.

(2) Since $(w_1 \cdot w_2)^2 + \det(w_1, w_2)^2 = (w_1 \cdot w_1)(w_2 \cdot w_2)$ (where $\det(w_1, w_2) = x_1 z_2 - z_1 x_2$), homogenizing (7.7) at $m = 0$ gives $\mathcal{P}_\ell(w_1, w_2) = \frac{1}{2\pi}\int_0^{2\pi} (w_1 \cdot w_2 + i \det(w_1, w_2)\cos\phi)^\ell\,d\phi$. For any real $p, q \in \mathbb{R}^2$, $|p \cdot q + i \det(p, q)\cos\phi| \le \sqrt{(p \cdot q)^2 + \det(p, q)^2} = |p|\,|q|$. Expanding bilinearly over $w_{1R} + i w_{1I}$ and $w_{2R} + i w_{2I}$ gives $|w_1 \cdot w_2 + i\det(w_1, w_2)\cos\phi| \le (|w_{1R}| + |w_{1I}|)(|w_{2R}| + |w_{2I}|)$, proving (7.9). $\square$

Note that in (4.9), $r_u^{-3/2} u_{\ell, j}(y_u) \widetilde P_\ell^m(t_u) = \mathcal{Y}_{\ell, m}(u_\perp, u_z)\,\tilde u_{\ell, j}(u \cdot u)$ (and similarly for $h_j, \psi_2, \psi_4$). Together with $S^{(L, P)}_{m_a, m_b}(-\theta) = (-1)^{m_a + m_b} S^{(L, P)}_{m_a, m_b}(\theta)$ and $\mathcal{Y}_{\ell, m}(-\rho\sin\theta, \rho\cos\theta + A) = (-1)^m \mathcal{Y}_{\ell, m}(\rho\sin\theta, \rho\cos\theta + A)$, every integrand in (4.9) (and in (4.11)) is an even, $2\pi$-periodic holomorphic function of $\theta$ on the strips below, with no branch points at $r_u = 0$ or $c = \pm 1$.

**Lemma 14 (Unified RKHS strip bound).** *Let $w_{\mathrm{vec}} = w_R + i w_I \in \mathbb{C}^2$ ($w_R, w_I \in \mathbb{R}^2$), put $r := |w_R|$ and $w := w_{\mathrm{vec}} \cdot w_{\mathrm{vec}}$, and suppose $|w_I|^2 \le \alpha_0 r^2 + \beta_0$ ($\alpha_0, \beta_0 \ge 0$). Set $p_r := 1 - \alpha_0$, $q_r := a(1 + \alpha_0)$, $c_0 := C - 2(1 + a)\beta_0$, and $d_0 := C - \frac{d}{2}(C - c_0)$. Assume $p_r > q_r$ and $c_0 > 0$ (hence $d_0 > 0$). Then $w \in \Omega$, and for any $A_1, B_1 \ge 0$ and $\ell \ge 0$,*
$$
(A_1 r + B_1)^{2\ell} g_\ell(w, \bar w) \le R^\ell\,\psi(r)^2, \tag{7.10}
$$
*where $L_0 := \frac{p_r}{q_r}\ln\frac{p_r}{p_r - q_r}$,*
$$
R := a\left(\frac{A_1^2}{p_r + \sqrt{p_r^2 - q_r^2}} + \frac{B_1^2}{c_0}\right),
\qquad
\psi(r)^2 := \frac{2 L_0}{\pi \sqrt{d p_r r^2 + d_0}\,(2 p_r r^2 + c_0)}. \tag{7.11}
$$

*Proof.* We have $\operatorname{Re} w = r^2 - |w_I|^2 \ge p_r r^2 - \beta_0$ and $|w| \le \sqrt{(r^2 - |w_I|^2)^2 + 4 r^2 |w_I|^2} = r^2 + |w_I|^2 \le (1 + \alpha_0) r^2 + \beta_0$. Hence for all $t \in [-1, 1]$ with $\tau = |t|$,
$$
2\operatorname{Re} w + C - 2a|w| t \ge 2(p_r - q_r \tau) r^2 + C - 2(1 + a\tau)\beta_0 \ge 2(p_r - q_r \tau) r^2 + c_0 > 0,
$$
so $w \in \Omega$. Also $|d w + C| \ge d\operatorname{Re} w + C \ge d p_r r^2 + C - d\beta_0 \ge d p_r r^2 + d_0$ (since $2\beta_0 \le 2(1+a)\beta_0 = C - c_0$). For $\tau \in [0, 1)$, by (3.9) with $z = p_r/q_r$, $\frac{2(p_r - q_r\tau)}{1 - \tau^2} \ge p_r + \sqrt{p_r^2 - q_r^2} =: \Lambda$, and $\frac{c_0}{1 - \tau^2} \ge c_0$. By Cauchy–Schwarz, $(A_1 r + B_1)^2 \le \bigl(\frac{A_1^2}{\Lambda} + \frac{B_1^2}{c_0}\bigr)(\Lambda r^2 + c_0)$, so $\frac{a(A_1 r + B_1)^2(1 - \tau^2)}{2(p_r - q_r\tau) r^2 + c_0} \le R$ (trivially also at $\tau = 1$). Finally, since $\frac{2 q_r r^2}{2 p_r r^2 + c_0} \le \frac{q_r}{p_r}$,
$$
\int_{-1}^1 \frac{dt}{2(p_r - q_r |t|) r^2 + c_0} \le \frac{2}{2 p_r r^2 + c_0}\int_0^1 \frac{d\tau}{1 - (q_r/p_r)\tau} = \frac{2 L_0}{2 p_r r^2 + c_0}.
$$
Substituting into (3.15) yields (7.10). $\square$

We apply Lemma 14 to three strips (in each case, on $|x| > 8$, $\psi(r_1)\psi(r_2) = O(e^{-3|x|/2})$):
1. **$x$-strip ($v_x = 14/100$, $\gamma_x = 7/20$).** For $z = x + i v$ ($|v| \le v_x$) and real $c \in [-1, 1]$, $u = e^x(\cos v + i\sin v)\hat s(c) + A e_3$ has $u_R = (e^x\cos v)\hat s(c) + A e_3$ and $u_I = \tan v\,(u_R - A e_3)$. With $\tau_v := \tan v_x$, $|u_I| \le \tau_v(|u_R| + A)$, so $|u_I|^2 \le \tau_v^2(1 + \gamma_x)|u_R|^2 + \tau_v^2(1 + \gamma_x^{-1}) A^2$ and $|u_R| + |u_I| \le (1 + \tau_v)|u_R| + A\tau_v$. Thus $\alpha_0 = \tau_v^2(1 + \gamma_x)$, $\beta_0 = \tau_v^2(1 + \gamma_x^{-1}) A^2$, $A_1 = 1 + \tau_v$, $B_1 = A\tau_v$ give $R_x$. At $v = \pm v_x$, $|u_R|^2 = (\rho\cos v_x)^2 + 2(\rho\cos v_x) A c + A^2$, and the same holds for $u(-z)$ with $\rho = e^{-x}$.
2. **Sector $\theta$-strip ($v_\theta = 1/4$).** For real $\rho > 0$ and $\theta = \theta_0 + i v$ ($|v| \le v_\theta$), $u = (\rho\sin\theta, \rho\cos\theta + A) = R(\theta) w_{\mathrm{vec}}$, where $R(\theta) = \bigl(\begin{smallmatrix}\cos\theta & \sin\theta \\ -\sin\theta & \cos\theta\end{smallmatrix}\bigr)$ is complex orthogonal and $w_{\mathrm{vec}} = (-A\sin\theta, \rho + A\cos\theta)$ (so $u \cdot u = w_{\mathrm{vec}} \cdot w_{\mathrm{vec}}$). Then $w_R = (-A\cosh v \sin\theta_0, \rho + A\cosh v \cos\theta_0)$ has $|w_R|^2 = \rho^2 + 2\rho(A\cosh v)\cos\theta_0 + (A\cosh v)^2$, and $w_I = (-A\sinh v \cos\theta_0, -A\sinh v \sin\theta_0)$ has $|w_I| = A\sinh|v|$ (independent of $\rho$ and $\theta_0$). Writing $R(\theta) = R(\theta_0)(\cosh v\,I + i\sinh v\,J)$ with $R(\theta_0)$ and $J = \bigl(\begin{smallmatrix}0 & 1 \\ -1 & 0\end{smallmatrix}\bigr)$ real orthogonal gives $|u_R| + |u_I| \le (\cosh v + \sinh|v|)(|w_R| + |w_I|) \le e^{v_\theta}(|w_R| + A\sinh v_\theta)$. Thus $\alpha_0 = 0$, $\beta_0 = A^2\sinh^2 v_\theta$, $A_1 = e^{v_\theta}$, $B_1 = A\sinh v_\theta\,e^{v_\theta}$ give $R_t$. Because $|w_R|$ depends on $\theta_0$ only through $\cos\theta_0$, the average of the majorant over $[0, 2\pi]$ equals its average over $[0, \pi]$.
3. **3D Peter–Weyl $\theta$-strip ($v_{\theta,\mathrm{pw}} = 28/100$).** Since $R(\theta)$ preserves both $u_1 \cdot u_2$ and $\det(u_1, u_2)$, we have $\mathcal{P}_\ell(u_1, u_2) = \mathcal{P}_\ell(w_1, w_2)$, so we take $A_1 = 1$, $B_1 = A\sinh v_{\theta,\mathrm{pw}}$ (no $e^{v_\theta}$ factor) to obtain $R_{t,\mathrm{pw}}$. Moreover, for $K_o(v, v')$, since $|2a w_1 \cdot w_2| \le a(|w_{1R}|^2 + |w_{2R}|^2 + 2 A^2\sinh^2 v_{\theta,\mathrm{pw}})$, both denominators satisfy
   $$
   |w_1 \cdot w_1 + w_2 \cdot w_2 + C \mp 2a w_1 \cdot w_2| \ge (1 - a)(|w_{1R}|^2 + |w_{2R}|^2) + c_{0,\mathrm{pw}} \ge 2\sqrt{(1-a)|w_{1R}|^2 + \tfrac{c_{0,\mathrm{pw}}}{2}}\sqrt{(1-a)|w_{2R}|^2 + \tfrac{c_{0,\mathrm{pw}}}{2}},
   $$
   so $|K_o(v, v')| \le \frac{1}{4\pi^2} \phi_k(|w_{1R}|)\,\phi_k(|w_{2R}|)$ with $\phi_k(r) := (d r^2 + d_{0,\mathrm{pw}})^{-1/4}((1-a)r^2 + c_{0,\mathrm{pw}}/2)^{-1/2}$.

### 7.4. Wide $x$-strip ($v_w = 1/4$) and high-$|S|$ contour shift

For the 3D Peter–Weyl traces of $\mathcal{T}_{1,\mathrm{mid}}$ with $\mathcal{T}_{1,\mathrm{mid}}$ and $\mathcal{K}_{\ge 3} = \mathcal{K}_o - \mathcal{K}_1$, we shift $x$ alone to $z = x + i v$ ($|v| \le v_w = 1/4$) while keeping $x' \in \mathbb{R}$ (and $c \in [-1, 1]$) real. Put $c_h := \cos(v_w/2)$, $s_h := \sin(v_w/2)$, $c_v := \cos v_w$, and $\gamma_w := 7/10$. For $u(z) = e^x e^{iv}\hat s(c) + A e_3$ and $u_0 := e^x \hat s(c) + A e_3$ ($r_0 := |u_0|$), rotate by $e^{-iv/2}$:
$$
\tilde w := e^{-iv/2} u(z) = \cos(v/2)\,u_0 + i\sin(v/2)\,(u_0 - 2A e_3).
$$
Then $|\tilde w_R| = \cos(v/2)\,r_0$ and $|\tilde w_I| \le \sin(|v|/2)\,(r_0 + 2A)$, so $\|\tilde w\|_2 \le (c_h + s_h) r_0 + 2 A s_h =: \bar u(r_0)$ (since $\cos t + \sin t$ is increasing on $[0, \pi/4]$ and $v_w/2 = 1/8 < \pi/4$), and for all $|v| \le v_w$,
$$
|\tilde w_R|^2 - |\tilde w_I|^2 \ge p_0 r_0^2 - (1 + \gamma_w^{-1}) 4 A^2 s_h^2,
\qquad
a\bigl(|\tilde w_R|^2 + |\tilde w_I|^2\bigr) \le q_0 r_0^2 + c_{0Q},
$$
where $p_0 := c_h^2 - (1 + \gamma_w) s_h^2$, $q_0 := a(c_h^2 + (1 + \gamma_w) s_h^2) = a(1 + \gamma_w s_h^2)$, and $c_{0Q} := a(1 + \gamma_w^{-1}) 4 A^2 s_h^2$ (note both $c_h^2 - (1+\gamma_w)s_h^2 = 1 - (2+\gamma_w)s_h^2$ and $1 + \gamma_w s_h^2$ are monotone in $|v| \in [0, v_w]$). Put $c_{0P} := C c_v - (1 + \gamma_w^{-1}) 4 A^2 s_h^2$, $c_{r0} := p_0 - q_0$, $c_{rn} := c_v - a$, and $c_{0w} := c_{0P} - c_{0Q}$, and assume $c_{r0}, c_{rn}, c_{0w} > 0$. Also, using $(r_0 + 2A)^2 \le 2 r_0^2 + 8 A^2$,
$$
\operatorname{Re}\bigl(e^{-iv}(d\,u(z)\cdot u(z) + C)\bigr) \ge d_r r_0^2 + d_{0w} > 0,
\qquad
d_r := d(c_h^2 - 2 s_h^2), \quad d_{0w} := C c_v - 8 d A^2 s_h^2.
$$
Since $|v| \le 1/4 < \pi/2$, $d\,u(z)\cdot u(z) + C$ stays in $\mathbb{C} \setminus (-\infty, 0]$, so its principal fourth root is holomorphic on $|\operatorname{Im} z| \le v_w$.

For any real $u' \in \mathbb{R}^3$ with $r' = |u'|$, set $X := u(z)\cdot u(z) + r'^2 + C$, $P_0 := p_0 r_0^2 + c_v r'^2 + c_{0P}$, and $Q_0 := q_0 r_0^2 + a r'^2 + c_{0Q}$. Rotating by $e^{-iv}$ gives $\operatorname{Re}(e^{-iv} X) \ge P_0$, while both $2a |u(z)\cdot u(z)|^{1/2} r'$ and $2a |u(z)\cdot u'|$ are at most $2a \|\tilde w\|_2 r' \le a(\|\tilde w\|_2^2 + r'^2) \le Q_0$. Hence for every $t \in [-1, 1]$ (with $\tau = |t|$), $|X \mp 2a\sqrt{u(z)\cdot u(z)}\,r' t| \ge P_0 - Q_0 \tau \ge P_0 - Q_0 = c_{r0} r_0^2 + c_{rn} r'^2 + c_{0w} > 0$. Writing $\int_{-1}^1 \frac{1-t^2}{(X - Y t)^2}\,dt = 2\int_0^1 \frac{(1-t^2)(X^2 + Y^2 t^2)}{(X^2 - Y^2 t^2)^2}\,dt$ shows that $g_1(u(z)\cdot u(z), r'^2)$ depends only on $Y^2 = 4a^2(u(z)\cdot u(z)) r'^2$ and extends holomorphically to $|\operatorname{Im} z| \le v_w$. Putting $u_{\max} := \max(q_0/p_0, a/c_v, c_{0Q}/c_{0P}) < 1$ and $L_w := -\ln(1 - u_{\max})/u_{\max}$, we have $Q_0/P_0 \le u_{\max}$, $1 - \tau^2 \le 2(1 - \tau)$, and $P_0 - Q_0\tau \ge P_0(1 - \tau)$, so
$$
\left|\int_{-1}^1 \frac{1 - t^2}{(X - Y t)^2}\,dt\right| \le 2\int_0^1 \frac{2\,d\tau}{P_0(P_0 - Q_0\tau)} \le \frac{4 L_w}{P_0^2},
\qquad
|g_1(u(z)\cdot u(z), r'^2)| \le \frac{c_{g_1}}{(d_r r_0^2 + d_{0w})^{1/4}(d r'^2 + C)^{1/4} P_0^2}, \tag{7.12}
$$
with $c_{g_1} := \frac{4a L_w}{\pi}$. (By Fubini and Morera, each $\tilde h_j(u(z)\cdot u(z))$ is also holomorphic on $|\operatorname{Im} z| \le v_w$.) Applying (5.6) to (7.12) with $S_0 := p_0 r_0^2 + c_{0P}$ and substituting $t = e^{2y}$ ($e^{5y}\,dy = \frac{1}{2} t^{3/2}\,dt$, $(dt + C)^{1/2} \ge \sqrt{d}\,t^{1/2}$), using $\int_0^\infty \frac{t}{(S_0 + c_v t)^4}\,dt = \frac{1}{c_v^2}\int_{S_0}^\infty \frac{u - S_0}{u^4}\,du = \frac{1}{6 c_v^2 S_0^2}$, yields
$$
\left(\sum_{j=1}^{M_A} |\tilde h_j(u(z)\cdot u(z))|^2\right)^{1/2} \le \frac{c_A}{(d_r r_0^2 + d_{0w})^{1/4} S_0},
\qquad
c_A := c_{g_1}\sqrt{\frac{\kappa_1}{12\sqrt{d}\,c_v^2}}. \tag{7.13}
$$
Using $P_0^2 \ge 4(p_0 r_0^2 + c_{0P}/2)(c_v r'^2 + c_{0P}/2)$, $P_0 - Q_0 \ge 2\sqrt{c_{r0} r_0^2 + c_{0w}/2}\sqrt{c_{rn} r'^2 + c_{0w}/2}$, and $|u(z)\cdot u'| \le \bar u(r_0) r'$, we get the factored bounds $|\mathcal{K}_1(u(z), u')| \le \frac{3}{4\pi}\alpha_k(r_0)\beta_k(r')$, $|\mathcal{T}_{1,A}(u(z), u')| \le \frac{3}{4\pi}\alpha_A(r_0)\beta_A(r')$, and $|K_o(u(z), u')| \le \frac{1}{4\pi^2}\alpha_{ko}(r_0)\beta_{ko}(r')$ (with $|\mathcal{K}_{\ge 3}| \le |K_o| + |\mathcal{K}_1|$), where
$$
\begin{aligned}
\alpha_k(r_0) &:= \frac{c_{g_1}\,\bar u(r_0)}{2(d_r r_0^2 + d_{0w})^{1/4}(p_0 r_0^2 + c_{0P}/2)}, &
\beta_k(r') &:= \frac{r'}{2(d r'^2 + C)^{1/4}(c_v r'^2 + c_{0P}/2)}, \\
\alpha_A(r_0) &:= \frac{c_A\,\bar u(r_0)}{(d_r r_0^2 + d_{0w})^{1/4}(p_0 r_0^2 + c_{0P})}, &
\beta_A(r') &:= \bigl(r'^{-3} T_{1,A}(\ln r', \ln r')\bigr)^{1/2}, \\
\alpha_{ko}(r_0) &:= (d_r r_0^2 + d_{0w})^{-1/4}(c_{r0} r_0^2 + c_{0w}/2)^{-1/2}, &
\beta_{ko}(r') &:= (d r'^2 + C)^{-1/4}(c_{rn} r'^2 + c_{0w}/2)^{-1/2}.
\end{aligned}
$$
(For $r' = 0$, $\beta_A(0) = 0$ since $r'^{-3} T_{1,A}(\ln r', \ln r') = r'^2 \sum_j \tilde h_j(r'^2)^2$.) The same bounds apply to $u(-z) = u(-x - iv)$ (replacing $v$ by $-v$). Expanding the resulting factored products gives nonnegative upper bounds $m_{11}(c)$ and $m_{13}(c)$ on $\iint_{\mathbb{R}^2} |\mathcal{T}_{1,\mathrm{mid}}(u(x\pm i v_w), u(x'))|\,|\mathcal{B}(u(-x\mp i v_w), u(-x'))|\,dx\,dx'$ (for $\mathcal{B} = \mathcal{T}_{1,\mathrm{mid}}$ and $\mathcal{B} = \mathcal{K}_{\ge 3}$, respectively), as well as on the mixed sum-integral with $h_x \sum_{x' \in h_x\mathbb{Z}}$ in place of $\int dx'$. Setting $M_{11} := 8\pi^2 \int_{-1}^1 m_{11}(c)\,dc$, $M_{13} := 8\pi^2 \int_{-1}^1 m_{13}(c)\,dc$, and $M_{1k,\mathrm{sup}} := 16\pi^2 \sup_{c \in [-1,1]} m_{1k}(c)$ ($k \in \{1, 3\}$, incorporating $\sum_j w_j = 2$), for $S \ge 0$, shifting the $x$-contour in (4.11) from $\mathbb{R}$ to $\mathbb{R} + i v_w$ (vertical sides are $O(e^{-3|x|/2}) \to 0$) multiplies $e^{i S(x - x')}$ by $e^{-S v_w}$, giving
$$
\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{T}_{1,\mathrm{mid}}; S) \le M_{11}\,e^{-v_w S},
\qquad
\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{\ge 3}; S) \le M_{13}\,e^{-v_w S}. \tag{7.14}
$$
For 2D trapezoidal quadrature of $F(x, x')$ at each Fejér-1 node $c_j$, writing $\iint F - h_x^2 \sum_{x, x'} F = \int dx'(\int dx\,F - h_x\sum_x F) + h_x\sum_x (\int dx'\,F - h_x\sum_{x'} F)$ and using $e^{S v} + e^{-S v} = 2\cosh(S v)$ yields the factor $\frac{4\cosh(S v_w)}{e^{2\pi v_w / h_x} - 1}$ times $M_{1k,\mathrm{sup}}$ (evaluated on $20$ $c$-bins of $[-1, 1]$ and $160$ $x$-bins of $[-8, 8]$, where each half-open bin $[x_a, x_b)$ of width $1/10 = 2 h_x$ contains exactly two grid points of step $h_x = 1/20$, and the endpoint $x = +8$ is included in the tail factor $(\frac{2}{3} + h_x) e^{-12}$, so the same upper sum bounds both $\int_{\mathbb{R}}$ and $h_x \sum_{\mathbb{Z}}$). For $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{357,\mathrm{sm}}; S)$ on $S \in [0, 10]$, the same 2D splitting uses the RKHS $x$-strip ($v_x = 14/100$, weighted over $c_j$) on the shifted variable and the real-line bound $\sqrt{r_{u'}^{-3} T_{1,\mathrm{mid}}(y_{u'}, y_{u'})\,q_a^{\ell-1} r_{v'}^{-3} K_1(y_{v'}, y_{v'})}$ on the unshifted variable (via (7.9) with $w_{2I} = 0$).

### 7.5. Real-line truncation tails and 2D-to-1D quadrature error

For any $X \ge 5$ with $X \in h_x \mathbb{Z}$ (so $1 - A e^{-X} > 0$) and $|x| > X$: when $x > X$, $r_u(x, c) \ge (1 - A e^{-X}) e^x$ and $r_v = r_u(-x, c) \in [A - e^{-X}, A + e^{-X}]$ (and $s_v = e^{-x}\sqrt{1-c^2}/r_v \le e^{-X}/(A - e^{-X})$, used with (4.6) in $L^P = 1^+$); symmetrically for $x < -X$. If $a(x, c) \le a_\infty r_u(x, c)^{-3}$ and $a(-x, c) \le a_A$ for all $x > X$ (and similarly for $b$), Lemma 12(1) gives
$$
h_x \sum_{|n h_x| > X} \sqrt{a(n h_x, c)\,b(-n h_x, c)} \le \frac{2}{3} e^{-3X/2} (1 - A e^{-X})^{-3/2} \bigl(\sqrt{a_\infty b_A} + \sqrt{a_A b_\infty}\bigr). \tag{7.15}
$$
For a 2D sum over $\mathbb{Z}^2 \setminus [-N, N]^2$ with $|F(x, x')| \le g(x) g(x')$, the omitted tail is bounded by $2 I_{\mathrm{in}} I_{\mathrm{tail}} + I_{\mathrm{tail}}^2$, where $I_{\mathrm{in}} = h_x \sum_{|n| \le N} g(n h_x)$ and $I_{\mathrm{tail}} = h_x \sum_{|n| > N} g(n h_x)$. For each matrix block in (4.9), we first apply Fejér-1 quadrature in $c$ (Lemma 12(2) with $v_\theta = 1/4$, (4.3), and the Frobenius norm $\|u v^T\|_F = \|u\|_2 \|v\|_2$, using $L = 0$ in (4.3) for $L^P = 1^+$ since $S^{(1,+)} \equiv -1$), and then apply the trapezoidal rule in $x$ at each Fejér-1 node $c_j$ (Lemma 12(1) with $v_x = 14/100$, summing against $w_j > 0$ with $\sum_j w_j = 2$ and $|S^{(L,P)}_{m_a, m_b}| \le 1$), followed by (7.15) and the Chebyshev-error propagation $\|P_1^{\mathrm{true}} (P_2^{\mathrm{true}})^T - P_1 P_2^T\|_F \le \|P_1\|_F \|\delta P_2\|_F + \|\delta P_1\|_F \|P_2\|_F + \|\delta P_1\|_F \|\delta P_2\|_F$ (in Part 6, with the pointwise angular-and-phase factor bounded by $|e^{iSx} \widetilde P_{\ell_a}^{m_a} \widetilde P_{\ell_b}^{m_b} S^{(L,P)}_{m_a, m_b}| \le \sqrt{(2\ell_a+1)/2}\sqrt{(2\ell_b+1)/2}$ via (4.5)).

---

## 8. Certified Numerical Verification at $m_0 = 20/267$

### 8.1. Arithmetic soundness, certificate format, and midpoint-shifted $LDL^*$

The standalone script `verify.py` uses only the Python standard library (`fractions`, `json`, `pathlib`, `sys`, `time`) and `python-flint` (`arb`, `arb_mat`, `arb_poly`, `ctx`, `fmpq`), with zero Python floating-point literals or operations. Every check calls `check(cond, msg)`, which tests `cond is not True` and raises `RuntimeError` (so indeterminate `arb` comparisons fail and `python -O` cannot bypass checks). All printed upper/lower bounds are deterministically rounded outward via exact-integer ceiling/floor at $\ge 256$-bit precision.

The file `cert.json` (402,215 bytes; loaded with `parse_float` and `parse_constant` rejecting any non-integer numeric token) stores only integer-scaled candidate vectors (scale $10^{12}$): `Cq` ($168 \times 35$), `Ck` ($121 \times M_\ell$ for $\ell \in \{1, 3, 5, 7, 9, 11, 13, 15, 17\}$ with $M_\ell = 45, 35, 35, 30, 30, 25, 25, 25, 25$), and `ce2`, `ce4` (length $121$), plus the metadata integers `m0_num = 20`, `m0_den = 267`, `scale_exp10 = 12`, `k0_num = 221923`, `k0_den = 1000000`, `y0_tail = 10`, and a string field `description`. None of these vectors is trusted; `verify.py` certifies every Gram matrix and remainder from scratch.

Every call to `.mid()` or `.rad()` in `verify.py` is rigorously accounted for:
- **Exact-midpoint inverse Cholesky (`exact_inv_chol_and_eps`):** takes the exact midpoint of the approximate inverse Cholesky factor as a lower-triangular matrix $W$ with $W_{ii} > 0$, then certifies $\|W G W^T - I\|_\infty \le \varepsilon < 1$ on the full enclosing ball matrix $G$ (Lemma 9).
- **Midpoint-shifted $LDL^T$ / $LDL^*$ (`try_is_spd_real`, `is_spd_hermitian`):** given ball matrices $A, B$ enclosing a Hermitian matrix $H_{\mathrm{true}} = A_{\mathrm{true}} + i B_{\mathrm{true}}$ ($A_{\mathrm{true}}$ real symmetric, $B_{\mathrm{true}}$ real skew-symmetric), forms exact symmetric $A_{\mathrm{mid}}$ and exact skew-symmetric $B_{\mathrm{mid}}$ from the midpoints of $\frac{1}{2}(A_{ij} + A_{ji})$ and $\frac{1}{2}(B_{ij} - B_{ji})$ (with $(B_{\mathrm{mid}})_{ii} = 0$), and accumulates $\varepsilon_A \ge \|A_{\mathrm{true}} - A_{\mathrm{mid}}\|_\infty$ and $\varepsilon_B \ge \|B_{\mathrm{true}} - B_{\mathrm{mid}}\|_\infty$ from the corresponding radii. Since $A_{\mathrm{true}} - A_{\mathrm{mid}}$ and $i(B_{\mathrm{true}} - B_{\mathrm{mid}})$ are Hermitian, $\|H_{\mathrm{true}} - H_{\mathrm{mid}}\|_2 \le \varepsilon := \varepsilon_A + \varepsilon_B$. It then executes interval $LDL^*$ on the exact Hermitian matrix $H_{\mathrm{mid}} - \varepsilon I$ and verifies every pivot $D_i > 0$; by induction on $i$, this certifies $H_{\mathrm{mid}} - \varepsilon I = L D L^* > 0$, hence $H_{\mathrm{true}} > 0$.
- **Chebyshev coefficient stripping (`strip_cheb_and_err`):** replaces each panel's coefficient matrix by its exact midpoint and adds $\max_p \bigl(\sum_j (\sum_m \operatorname{rad}(c_{m, j}))^2\bigr)^{1/2}$ to the $\ell^2$ interpolation error (valid since $|T_m(t)| \le 1$ on $[-1, 1]$).
- **Sub-bin Chebyshev enclosure (`cheb_T_row_clamped`):** evaluates $T_m$ at an exact $t_m \in [-1, 1]$, inflates by $m^2 \max(t_m - t_0, t_1 - t_m)$ (since $|T_m'(\cos\theta)| = m|\sin(m\theta)/\sin\theta| \le m^2$), and clamps to $[-1, 1]$.
- **Panel selection (`eval_cheb_batch`):** uses `.mid()` only to pick a candidate panel index $p$, then explicitly verifies $t \in [-1, 1]$ for the full `arb` ball $t = 4(s - s_{\mathrm{mid}})$.

### 8.2. Certified steps and output summary

**Proposition 1 (Certified bound at $m_0 = 20/267$).** *At $a = a_0 = 267/287$, we have $2 P_{L, P, S}(\mathcal{K}_o^{(L, P)} - \mathcal{K}_e^{(L, P)}) P_{L, P, S} \le I$ on $\mathcal{H}_{L, P}$ for every nonempty sector $(L, P)$ and every $S \ge 0$.*

*Proof.* Running `verify.py` (exact output in `check_output.txt`) establishes the following at $a_0 = 267/287$:

**Part 0 (Parameters and identities).** Verifies (3.2), $m_0 < \frac{3}{40} < \frac{2}{25} < \frac{1}{10}$, $1 - \theta = \frac{1}{11481}$ at $m = \frac{3}{40}$, $1 - \frac{15}{4} A^2 > 0$, the exact Laplace identity (7.7) for all $\ell \in \{1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 17\}$ and $m \le \min(\ell, 3)$, the $2+1$ consistency check $\lambda_1(0.0735) \le 0.99992080 < 1$ and $\lambda_1(0.07349) \ge 1.00001704 > 1$ (bracketing the $2+1$ Efimov threshold $m_c(2+1) \in (0.07349, 0.0735)$, at or below which the hypothesis $\lambda_1 < 1$ fails; note $m_0 = 20/267 > 0.0735$), and:
$$
\lambda_1 \in [0.98659285, 0.98659286], \quad \kappa_1 \le 74.5871, \quad \lambda_3 \in [0.20560933, 0.20560934], \quad q_a^2 \le 0.463310, \quad \lambda_5 \le 0.095261, \quad c_3 \le 1.69843.
$$

**Part 1 (Loewner bound on $T_1$).** Uses $141$ Gaussians on $[-4, 10]$ (step $1/10$, $\sigma = 9/50$), $26$ Gaussians on $[19/2, 22]$ (step $1/2$, $\sigma = 3/5$), and $\phi_{167}$ ($k_0 = 221923/1000000$, $y_0 = 10$), on $y \in [-12, 150]$ with $h_y = 1/20$ ($3241$ nodes; Gaussians truncated past $12\sigma$ with error $e^{-72}\max_j \sum_{m=0}^{167} |C_{q, mj}|$ added to each entry of the evaluated $q_j$ matrix; $\delta_q = 1/2$ for $\langle q_j, q_k\rangle$, $\delta_y = 32/100$ for $K_1$-integrals). $K_1$ is applied as a banded Toeplitz convolution ($|y - z| \le 16$, via `arb_poly`) minus the exact near-field correction for $y + z < 30$, with pointwise error bounded by $\max(C_{\mathrm{dec}} e^{-32}, \frac{C e^{-30}}{2\pi d^{3/2}})$. Both $M_w$ and $\|w K_1\|_F^2$ are integrated on $y \in [-12, 16]$ (using $\Psi_1(\Sigma) \le \Psi_1(\Sigma_0)$ as an upper bound for $y + z \ge 30$ in $\|w K_1\|_F^2$). By Lemma 10(1),
$$
\varepsilon_F \le 3.983 \times 10^{-9}, \qquad \varepsilon_H \le 2.340 \times 10^{-9}, \qquad \|w K_1\|_F^2 \le 0.188461, \qquad \operatorname{Tr}(w R_A w) \le 3.733 \times 10^{-7}.
$$

**Part 2 (Nyström operators, $\psi_e$, and Chebyshev panels).** Uses $N_z = 121$ nodes $z_n = -7/2 + n/10$ ($n = 0, \dots, 120$), evaluating $\Phi_\ell$ at $192$-bit precision via (3.7) for $u^2 < 1/4$ and the forward $Q_\ell$ recurrence (3.8) otherwise, and constructs $21$ Chebyshev-1 panels of width $1/2$ ($N_p = 40$ nodes each, $840$ total) on $[s_0, s_1]$ with $s_0 = \frac{1}{2}\ln(C/8)$ and $s_1 = s_0 + 21/2$ (evaluating $\hat g_j(s_m)$ on $z \in [-12, 26]$, $h_y = 1/20$, with (7.6)). Weighted traces $\operatorname{Tr}(w R_{\ell, K} w)$, $\operatorname{Tr}(w K_{19} w)$, and the small-rank remainders $R_{1, A, \mathrm{sm}} := T_1 - K_1 - J_{A, :25} J_{A, :25}^*$, $R_{1, K, \mathrm{sm}} := K_1 - J_{1, :25} J_{1, :25}^*$ (where the subscript $:25$ denotes the first $25$ columns), $R_{1, \mathrm{sm}} := R_{1, A, \mathrm{sm}} + R_{1, K, \mathrm{sm}}$ are certified on $y \in [-6, 8]$ with $h_w = 1/40$ ($\delta_2 = 16/100$), and $\|\psi_2\|_{L^2}^2 + \|\psi_4\|_{L^2}^2$ on $y \in [-8, 18]$ with $h_y = 1/20$ ($\delta_y = 32/100$). Results: $\max_\ell \varepsilon_\ell \le 3.746 \times 10^{-31}$, Chebyshev $\ell^2$-errors $\le 1.666 \times 10^{-8}$ ($J_A$) and $\le 1.849 \times 10^{-9}$ ($J_1$), $\operatorname{Tr}(w R_1 w) \le 9.508 \times 10^{-7}$ (where $R_1 := R_A + R_{1, K}$), $\operatorname{Tr}(w R_{1, \mathrm{sm}} w) \le 3.414 \times 10^{-5}$, $\operatorname{Tr}(w R_{1, A, \mathrm{sm}} w) \le 4.912 \times 10^{-7}$, $\operatorname{Tr}(w K_{19} w) \le 2.459 \times 10^{-5}$, and $\operatorname{Tr}(w R_{\ell, K} w)$ bounded for $\ell = 1, 3, 5, 7, 9, 11, 13, 15, 17$ by $5.78\times 10^{-7}, 2.42\times 10^{-6}, 1.46\times 10^{-6}, 2.18\times 10^{-6}, 1.18\times 10^{-6}, 1.63\times 10^{-6}, 8.12\times 10^{-7}, 4.01\times 10^{-7}, 1.96\times 10^{-7}$.

**Part 3 (Weighted-CS constants, strip constants, and high-$S$ tail).** Builds $1050$ sub-bin upper bounds ($50$ per panel) on $\sum_j \hat h_j(s)^2$, $\hat\psi_2(s)^2$, and $\hat\psi_4(s)^2$ (with fallback (7.5) for $s > s_1$), and certifies $\mathrm{CS}_2$ on $400 \times 60$ boxes of $[-12, 8] \times [-1, 1]$ plus analytic tails: $\mathrm{CS}_2(r^{-3} T_{1,\mathrm{mid}}) \le 10.058$, $\mathrm{CS}_2(K_o) \le 2.369$. At $X_0 = 3/2$ (on $800 \times 80$ boxes of $[-12, 8] \times [-1, 1]$ plus tails, with $b_{>}$ bounded over $50$ subintervals of $[0, A + e^{-3/2}]$), taking $a_*(x, c) = r_u^{-3}\bigl[\frac{3}{4} s_u^2 T_{1,\mathrm{mid}}(y_u, y_u) + \widetilde P_3^1(t_u)^2 \frac{q_a^2}{1 - \lambda_3} K_1(y_u, y_u)\bigr]$ (using $\widetilde P_3^1(t)^2 = \frac{21}{32}(1 - t^2)(5t^2 - 1)^2$ and $K_3 \le q_a^2 K_1$) yields $I_{\le} \le 9.568$, $I_{>} \le 1.390$, $J_{>} \le 0.229$ (and analogously $I_{e,\le}, I_{e,>}, J_{e,>}$ for $D_e^{-1} e^{-3x}|\psi_e(x, c)|^2 \le \frac{2}{q_e} r_u^{-3}(\widetilde P_2^1(t_u)^2 \psi_2^2 + \widetilde P_4^1(t_u)^2 \psi_4^2)$, with tail bound $\frac{7}{2} q_a r_u^{-3} K_1$ from Lemma 10(3), Cauchy–Schwarz, and (4.5)). On the shared Fejér-1 grid $N_c = 88$ (all $w_j > 0$ verified, so $\sum_j |w_j| = 2$), writing $I_x(c)$ for the upper bound on $\int_{\mathbb{R}} \psi(|u_R(x + i v_x, c)|)\,\psi(|u_R(-x - i v_x, c)|)\,dx$ ($160$ bins on $[-8, 8]$ plus tails) and $I_t$ for the $[0, \pi]$-average ($80$ bins in $\theta_0$) of the analogous $v_\theta = 1/4$ integral: $R_x \le 1.1688$, $\bar I_x := \frac{1}{2}\sum_j w_j I_x(c_j) \le 8.54$, $R_t \le 1.6160$, $I_t \le 7.10$. For the wide $x$-strip ($v_w = 1/4$): $M_{11} \le 1.140 \times 10^5$, $M_{13} \le 3.584 \times 10^4$. By Lemma 6(1) and Lemma 11(1) (using $R_A \le T_1 \le \kappa_1 K_1$ and $\mathcal{K}_{\ge 3} \le \mathcal{K}_o$),
$$
\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_1, \mathcal{T}_1; S) - \operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{T}_{1,\mathrm{mid}}; S) \le 2.634 \times 10^{-3},
\qquad
\operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_A, \mathcal{K}_{\ge 3}; S) \le 5.849 \times 10^{-5}.
$$
By (7.14) and (5.3), for **all $(L, P)$ and all $S \ge 50$**, the left-hand side of (5.3) is at most $0.880547 < 1$.

**Part 4 (Sector $L^P = 1^+$, all $S \ge 0$).** By Lemma 5, it suffices to check $S = 0$. Apply Lemmas 7 and 8(1) with $v_e = q_e^{-1/2}\psi_e$, $J_0 = [\iota_{1,1} J_1,\, \iota_{1,1} J_A,\, (1 - \lambda_3)^{-1/2} \iota_{3,1} J_3]$ (dimension $45 + 35 + 35 = 115$), and $J_R = [(\iota_{1,1} R_1 \iota_{1,1}^*)^{1/2},\, (1 - \lambda_3)^{-1/2}(\iota_{3,1} R_{3, K} \iota_{3,1}^*)^{1/2},\, (1 - \bar\lambda_5)^{-1/2}(\mathcal{K}_{\ge 5}^{(1^+)})^{1/2}]$ (where $\bar\lambda_5 \ge \lambda_5$ is the certified upper bound). Then $J J^* = \mathcal{T}_1^{(1^+)} + (1 - \lambda_3)^{-1}\mathcal{K}_3^{(1^+)} + (1 - \bar\lambda_5)^{-1}\mathcal{K}_{\ge 5}^{(1^+)} \ge \mathcal{T}_o^{(1^+)}$, and $J^* v_e = 0$ by odd/even $\ell$-orthogonality. Quadrature uses $h_x = 1/20$, $N_c = 88$, $x \in [-8, 8]$ ($321$ nodes) for $H_{00}, b_{0e} = J_0^* \mathcal{S}_{1^+,0}\psi_e$, and $\langle \psi_e, \mathcal{S}_{1^+,0}\psi_e\rangle$, and $x \in [-6, 6]$ ($241$ nodes) for $H_{0, 5} = [J_0^* \mathcal{S}_{1^+,0} \iota_{\ell, 1} J_\ell]_{\ell \in \{5,7,\dots,17\}}$ (dimension $115 \times 195$) and $V_5 := H_{0, 5} H_{0, 5}^T$. Splitting $\mathcal{K}_{\ge 5} = \sum_{\ell=5,7,\dots,17} (\mathcal{K}_{\ell,\mathrm{lo}} + \mathcal{R}_{\ell, K}) + \mathcal{K}_{\ge 19}$, the $\mathcal{K}_{\ell, \mathrm{lo}}$ contribution to $\|w_R\|^2$ is computed directly as $\sum_{\ell \in \{5,7,\dots,17\}} \|J_\ell^* \iota_{\ell,1}^* \mathcal{S}_{1^+,0}\psi_e\|_2^2 / (D_e(1 - \bar\lambda_5))$, the remaining trace terms in $H_{0R} H_{R0}$ and $\|w_R\|^2 = \langle z, J_R J_R^* z\rangle$ are bounded by Lemma 11(2), and $h_{RR}$ is bounded by the $3 \times 3$ block-norm bound using Lemma 11(1) divided by $2L + 1 = 3$ and $t_5 = \bar\lambda_5/(1 - \bar\lambda_5)$. With $\eta = 1/10$, `verify.py` certifies $D_e \in [1.17651, 1.17654]$, $h_{RR} \le 0.1330$, $\|w_R\|^2 \le 2.191 \times 10^{-4}$, $\gamma_e := 1 - \frac{(1 + \eta^{-1})\|w_R\|^2}{1 - h_{RR}} \ge 0.99722$, matrix errors $\mathrm{err}_{H_{00}} \le 6.704 \times 10^{-5}$ (on $H_{00}$), $\mathrm{err}_{V_5} \le 4.999 \times 10^{-5}$ (on $V_5$), $\mathrm{err}_{ww} \le 1.248 \times 10^{-5}$ (on $(\underline{\gamma}_e / \overline{D}_e) b_{0e} b_{0e}^T$, using $-\gamma_e D_e^{-1} b_{0e} b_{0e}^T \le -\underline{\gamma}_e \overline{D}_e^{-1} b_{0e} b_{0e}^T$ for the certified lower/upper bounds $\underline{\gamma}_e > 0$ and $\overline{D}_e \ge D_e$), remainder trace $\le 1.594 \times 10^{-3}$ (individually rounded-up components: $R_1$: $3.00 \times 10^{-5}$, $R_3$: $1.34 \times 10^{-4}$, $R_{5..17}$: $6.25 \times 10^{-4}$, $K_{\ge 19}$: $8.06 \times 10^{-4}$), total scalar error/remainder shift $\le 2.172 \times 10^{-3}$, and (via `try_is_spd_real` at $96$-bit precision) that the left-hand side $H_{\mathrm{eff}}$ of (5.2) satisfies
$$
\lambda_{\max}(H_{\mathrm{eff}}) \le \frac{50901}{51200} \le 0.994161 < 1.
$$
(As a non-proof sanity check, `verify.py` also verifies that `try_is_spd_real` returns `False` on $I - H_{00}$ without the repulsive $\mathcal{K}_e$ term; this is not used in the proof.)

**Part 5 (3D Peter–Weyl traces on $[0, 50]$).** On $x \in [-7, 7]$ ($h_x = 1/20$, $n_x = 281$) and $N_c = 88$, `verify.py` computes the cosine polynomials for $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{T}_{1,\mathrm{mid}}; S)$, $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{\ge 3}; S)$, and $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{357,\mathrm{sm}}; S)$, where $\mathcal{K}_{357,\mathrm{sm}} := \sum_{\ell \in \{3, 5, 7\}} \mathcal{K}_{\ell, :25}$ (using the first $25$ columns of $J_\ell$, and inflating each Chebyshev inner product by $2 M \varepsilon_c + \varepsilon_c^2$ using (7.5), with $M = \sqrt{\kappa_1 M_{s,\mathrm{base}} q_s}$ for $J_A$ and $M = \sqrt{M_{s,\mathrm{base}} q_s^\ell}$ for $J_{\ell, :25}$). Total errors (Fejér-1 in $c$ at $v_{\theta,\mathrm{pw}} = 28/100$, 2D trapezoidal in $(x, x')$, discrete tail outside $[-7, 7]^2$, and the $R_A$ remainder for the first two) are $\mathrm{err}_{11,\mathrm{pw}} \le 3.359 \times 10^{-2}$ (individually rounded-up components: $c$: $2.64 \times 10^{-3}$, $x$: $9.12 \times 10^{-3}$, tail: $1.93 \times 10^{-2}$, plus $R_A$: $2.634 \times 10^{-3}$), $\mathrm{err}_{13,\mathrm{pw}} \le 1.687 \times 10^{-2}$ (valid on $[0, 50]$), and $\mathrm{err}_{357,\mathrm{pw}} \le 1.770 \times 10^{-2}$ (valid on $[0, 10]$). (At $S = 0$, the quadrature values lie in $[14.1355, 14.1359]$, $[3.2009, 3.2011]$, and, for the difference $\mathrm{Tr}_{13} - \mathrm{Tr}_{357}$, $[0.1513, 0.1515]$.) Covering $[4, 50]$ by contiguous intervals of width $1/20$ ($\delta_S = 1/40$) with direct `sin_cos` evaluation and second-order Taylor enclosure, and dividing by $2L_{\min} + 1$ in (4.11) and (5.3), certifies:

| Sectors | $S$-interval | Multiplicity $2L_{\min}+1$ | Certified upper bound on (5.3) |
| --- | --- | --- | --- |
| $L \ge 0$ (all $P$) | $[10, 50]$ | $1$ | $0.63181 < 1$ |
| $L \ge 1$ (all $P$) | $[6, 10]$ | $3$ | $0.86669 < 1$ |
| $L \ge 2$ (all $P$) | $[5, 6]$ | $5$ | $0.80933 < 1$ |
| $L \ge 3$ (all $P$) | $[4, 5]$ | $7$ | $0.86431 < 1$ |

**Part 6 (Sectors $L \in \{0, 1, 2, 3\}$ and $L \ge 4$ on finite $S$).** On the same grid ($x \in [-7, 7]$, $h_x = 1/20$, $N_c = 88$), set $J_{1,\mathrm{sm}} := [J_{1, :25}, J_{A, :25}]$ ($M_{1,\mathrm{sm}} = 50$, $T_{1,\mathrm{sm}} := J_{1,\mathrm{sm}} J_{1,\mathrm{sm}}^* \le T_{1,\mathrm{mid}} \le T_1$) and $J_{\ell, \mathrm{sm}} := J_{\ell, :25}$ for $\ell \in \{3, 5, 7\}$. For each sector $(L, P) \in \{0^+, 1^-, 2^+, 2^-, 3^-, 3^+\}$ with multiplicity $2L + 1$, apply Lemma 8(2) ($v_e = 0$) with $J_0$ given by $J_{1,\mathrm{sm}}$ on $m \in \mathcal{M}_{L, P} \cap \{0, 1\}$ and $J_R = [(\mathcal{R}_{1,\mathrm{sm}}^{(L,P)})^{1/2},\, (1 - \lambda_3)^{-1/2}(\mathcal{K}_{\ge 3}^{(L,P)})^{1/2}]$. Since $R_{1,\mathrm{sm}} = R_{1,A,\mathrm{sm}} + R_{1,K,\mathrm{sm}}$ with $R_{1,K,\mathrm{sm}} \le K_1$ and $R_{1,\mathrm{sm}} \le T_1 \le \kappa_1 K_1$, Lemma 6(1) gives
$$
\operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,\mathrm{sm}}, \mathcal{R}_{1,\mathrm{sm}}; S)
= \operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,\mathrm{sm}}, \mathcal{R}_{1,K,\mathrm{sm}}; S) + \operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,A,\mathrm{sm}}, \mathcal{R}_{1,\mathrm{sm}}; S)
\le \operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,\mathrm{sm}}, \mathcal{K}_1; S) + \kappa_1 \operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,A,\mathrm{sm}}, \mathcal{K}_1; S),
$$
bounded via Lemma 11(1). Dividing this bound by $2L + 1$ and taking the square root gives $h_{r1} \ge \|(\mathcal{R}_{1,\mathrm{sm}}^{(L,P)})^{1/2} \mathcal{S}_{L,P,S} (\mathcal{R}_{1,\mathrm{sm}}^{(L,P)})^{1/2}\|_2$, and similarly $h_{rp} := \bigl(\operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,\mathrm{sm}}, \mathcal{K}_o)_{\mathrm{ub}} / ((2L+1)(1 - \lambda_3))\bigr)^{1/2}$ (from Lemma 11(1) and $\mathcal{K}_{\ge 3} \le \mathcal{K}_o$) bounds the off-diagonal block, giving $h_{RR}$ from the exact $2 \times 2$ spectral norm of $\bigl(\begin{smallmatrix} h_{r1} & h_{rp} \\ h_{rp} & t_3 \end{smallmatrix}\bigr)$. Since $T_{1,\mathrm{sm}} \le T_{1,\mathrm{mid}}$ and $\mathcal{K}_{\ge 3} - \mathcal{K}_{357,\mathrm{sm}} \ge 0$, the omitted $\ell \ge 3$ trace in sector $(L, P)$ satisfies
$$
\bigl\|(\mathcal{T}_{1,\mathrm{sm}}^{(L,P)})^{1/2} \mathcal{S}_{L,P,S} (\mathcal{K}_{\ge 3}^{(L,P)} - \mathcal{K}_{357,\mathrm{sm}}^{(L,P)})^{1/2}\bigr\|_F^2
\le \frac{\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{\ge 3}; S) - \operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_{1,\mathrm{mid}}, \mathcal{K}_{357,\mathrm{sm}}; S)}{2L + 1},
$$
enclosed directly from the difference cosine polynomial plus $\mathrm{err}_{13,\mathrm{pw}} + \mathrm{err}_{357,\mathrm{pw}}$ (since $\mathrm{err}_{13,\mathrm{pw}}$ contains the quadrature/tail error of $\mathrm{Tr}_{13}$ plus the nonnegative $R_A$ term). Because $S^{(L,P)}(\theta)$ is real symmetric and the $x$-grid is symmetric about $0$, the per-$x$ quadrature matrices satisfy $H_{11, -x} = H_{11, x}^T$, so the quadrature matrix $H_{11}^{\mathrm{quad}}(S_0)$ is Hermitian. On each interval $[i/20, (i+1)/20]$ (midpoint $S_0 = (2i+1)/40$, half-width $\delta_S = 1/40$), if $\|H_{11}^{\mathrm{quad}}(S)\|_F + \mathrm{err}_{11}$ plus the Schur-complement shift is strictly below $99/100$, the interval is certified directly; otherwise `verify.py` certifies $(\mu - \text{shift} - \mathrm{err}_{11} - \delta_S \mathrm{Lip}_{11}) I - H_{11}^{\mathrm{quad}}(S_0) > 0$ (for some $\mu \in \{90/100, 95/100, 98/100, 99/100, 999/1000\}$) via `is_spd_hermitian` at $96$-bit precision (with exact-rational bisection up to depth $5$ if needed). Finally, for **all $L \ge 4$ (both parities) and $S \in [0, 4]$**, since $T_{1,\mathrm{sm}} \le T_1$ and $\mathcal{K}_{357,\mathrm{sm}} \le \mathcal{K}_{\ge 3}$, subtracting the certified lower bounds on $\sum_{L \le 3, P} (2L + 1)\|H_{11}^{(L,P)}(S)\|_F^2$ and $\sum_{L \le 3, P} (2L + 1)\|H_{1,357}^{(L,P)}(S)\|_F^2$ (across all seven distinct sectors $0^+, 1^-, 1^+, 2^+, 2^-, 3^-, 3^+$) from the upper bounds on $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_1, \mathcal{T}_1; S)$ and $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{T}_1, \mathcal{K}_{\ge 3}; S)$ and dividing by $2L + 1 \ge 9$ certifies (5.3). The certified bounds are:

| Sector | $S$-interval | $\mathrm{err}_{11}$ | $\mathrm{err}_{13}$ | $h_{RR}$ | $LDL^*$ intervals (subintervals) | Certified upper bound |
| --- | --- | --- | --- | --- | --- | --- |
| $L^P = 0^+$ | $[0, 10]$ | $\le 1.31 \times 10^{-3}$ | $\le 9.26 \times 10^{-4}$ | $\le 0.291$ | $28/200$ ($28$) | $0.9825 < 1$ |
| $L^P = 1^-$ | $[0, 6]$ | $\le 2.37 \times 10^{-3}$ | $\le 1.76 \times 10^{-3}$ | $\le 0.269$ | $34/120$ ($34$) | $0.9801 < 1$ |
| $L^P = 2^+$ | $[0, 5]$ | $\le 2.36 \times 10^{-3}$ | $\le 2.18 \times 10^{-3}$ | $\le 0.265$ | $0/100$ ($0$) | $0.9034 < 1$ |
| $L^P = 2^-$ | $[0, 5]$ | $\le 1.15 \times 10^{-3}$ | $\le 1.25 \times 10^{-3}$ | $\le 0.265$ | $0/100$ ($0$) | $0.4400 < 1$ |
| $L^P = 3^-$ | $[0, 4]$ | $\le 2.36 \times 10^{-3}$ | $\le 2.61 \times 10^{-3}$ | $\le 0.263$ | $0/80$ ($0$) | $0.6266 < 1$ |
| $L^P = 3^+$ | $[0, 4]$ | $\le 1.15 \times 10^{-3}$ | $\le 1.58 \times 10^{-3}$ | $\le 0.263$ | $0/80$ ($0$) | $0.2380 < 1$ |
| $L \ge 4$ (both $P$) | $[0, 4]$ | — | — | — | — (subtracted (5.3), $2L+1 \ge 9$) | $0.66659 < 1$ |

Together, Parts 3–6 partition $[0, \infty)$ for every nonempty sector $(L, P)$:
- $L^P = 0^+$: $[0, 10]$ (Part 6) $\cup$ $[10, 50]$ (Part 5) $\cup$ $[50, \infty)$ (Part 3);
- $L^P = 1^+$: $[0, \infty)$ (Part 4 and Lemma 5);
- $L^P = 1^-$: $[0, 6]$ (Part 6) $\cup$ $[6, 10]$ and $[10, 50]$ (Part 5) $\cup$ $[50, \infty)$ (Part 3);
- $L^P = 2^\pm$: $[0, 5]$ (Part 6) $\cup$ $[5, 6], [6, 10], [10, 50]$ (Part 5) $\cup$ $[50, \infty)$ (Part 3);
- $L^P = 3^\pm$: $[0, 4]$ (Part 6) $\cup$ $[4, 5], [5, 6], [6, 10], [10, 50]$ (Part 5) $\cup$ $[50, \infty)$ (Part 3);
- $L \ge 4$, both parities: $[0, 4]$ (Part 6) $\cup$ $[4, 5], [5, 6], [6, 10], [10, 50]$ (Part 5) $\cup$ $[50, \infty)$ (Part 3).

This completes the proof of Proposition 1. $\square$

---

## 9. Proof of Theorem 1

*Part 1.* By Proposition 1 and the orthogonal Peter–Weyl decomposition of Section 4.1, $2 P_S (\mathcal{K}_o - \mathcal{K}_e) P_S \le I$ on $\mathcal{H}_0$ for every $S \ge 0$ at $a = a_0 = 267/287$. Lemma 3 gives $\Gamma_{a_0, 0}(\xi) \ge 0$ for every $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, and the first inequality in (2.6) gives $\Gamma_{a_0, \mu}(\xi) \ge \Gamma_{a_0, 0}(\xi) \ge 0$ for every $\mu > 0$.

*Part 2.* Let $m > m_0 = 20/267$, so $a = (m+1)^{-1} = \theta a_0$ with $\theta = \frac{1 + m_0}{1 + m} \in (0, 1)$ and $1 - \theta = \frac{m - m_0}{m + 1} > 0$. For any $\mu > 0$ and $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$, the second inequality in (2.6) and Part 1 yield
$$
\Gamma_{a, \mu}(\xi) \ge (1 - \theta)\,T_{\mathrm{diag}}^{0, \mu/(1-\theta)}(\xi) = (1 - \theta) \int_{\mathbb{R}^6} |\hat\xi(s, q)|^2\,2\pi^2\sqrt{s^2 + q^2 + \frac{\mu}{1 - \theta}}\,ds\,dq. \tag{9.1}
$$
Since $\sqrt{s^2 + q^2 + \mu/(1-\theta)} \ge \sqrt{\mu/(1-\theta)}$ and $\|\hat\xi\|_{L^2} = \|\xi\|_{L^2}$, (9.1) gives $\Gamma_{a, \mu}(\xi) \ge \sqrt{1 - \theta}\,2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2$. Moreover, since $\mu/(1 - \theta) > \mu$, (2.3) gives $D_{a, \mu}(s, q)^2 \le \frac{9}{8}(s^2 + q^2) + \mu \le \frac{9}{8}(s^2 + q^2 + \mu/(1 - \theta))$, so $\sqrt{s^2 + q^2 + \mu/(1-\theta)} \ge \frac{2\sqrt{2}}{3} D_{a, \mu}(s, q)$. Substituting into (9.1) yields $\Gamma_{a, \mu}(\xi) \ge c(m)\,T_{\mathrm{diag}}^{a, \mu}(\xi)$ with $c(m) = \frac{2\sqrt{2}}{3}(1 - \theta) > 0$.

*Part 3.* Fix $m > m_0$ and $\alpha \in \mathbb{R}$, and abbreviate $c_0 := c(m) > 0$. By Lemma 1, the decomposition $u = w + G_{a,\mu}\xi$ is unique, so $D(F_\alpha)$ is a linear subspace and $F_\alpha$ is the quadratic form of a well-defined Hermitian (symmetric) sesquilinear form on $D(F_\alpha)$. Taking $\xi = 0$ shows $H^1_{\mathrm{as}}(\mathbb{R}^9) \subset D(F_\alpha)$, so $D(F_\alpha)$ is dense in $L^2_{\mathrm{as}}(\mathbb{R}^9)$.

For the lower bound, let $u \in D(F_\alpha)$. By (2.1), the $w$-term in $F_\alpha(u)$ is nonnegative for every $\mu > 0$. By Lemma 2, we may evaluate $F_\alpha(u)$ at any $\mu > 0$.
- If $\alpha \ge 0$, then $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge 0$ by Part 2, so $F_\alpha(u) \ge -\mu\|u\|_{L^2}^2$ for all $\mu > 0$. Letting $\mu \downarrow 0$ yields $F_\alpha(u) \ge 0$.
- If $\alpha < 0$, choose $\mu = \frac{\alpha^2}{4\pi^4(1 - \theta)} > 0$. Then $\sqrt{1 - \theta}\,2\pi^2\sqrt{\mu} = |\alpha|$, so $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge 0$ by Part 2, giving $F_\alpha(u) \ge -\frac{\alpha^2}{4\pi^4(1 - \theta)}\|u\|_{L^2}^2$.

For closedness, fix $\mu = 1$ if $\alpha \ge 0$, and $\mu = \bigl(\frac{\alpha}{\pi^2 c_0}\bigr)^2 > 0$ if $\alpha < 0$. In the latter case, $\frac{c_0}{2} T_{\mathrm{diag}}^{a,\mu}(\xi) \ge \frac{c_0}{2}\cdot 2\pi^2\sqrt{\mu}\,\|\xi\|_{L^2}^2 = |\alpha|\,\|\xi\|_{L^2}^2$. Hence in both cases, Part 2 gives $\alpha\|\xi\|_{L^2}^2 + \Gamma_{a,\mu}(\xi) \ge \frac{c_0}{2} T_{\mathrm{diag}}^{a,\mu}(\xi)$. Combining (2.1), (2.3), and Lemma 1(2), for every $v = w + G_{a,\mu}\xi \in D(F_\alpha)$,
$$
C_-\bigl(\|w\|_{H^1}^2 + \|\xi\|_{H^{1/2}}^2\bigr) \le F_\alpha(v) + \mu\|v\|_{L^2}^2 \le C_+\bigl(\|w\|_{H^1}^2 + \|\xi\|_{H^{1/2}}^2\bigr),
$$
with $C_- := \min\bigl\{1 - a,\, \mu,\, 3\pi^2 c_0 \sqrt{\min(1-a, \mu)}\bigr\} > 0$ and $C_+ := \max\bigl\{1 + 2a,\, \mu,\, 3|\alpha| + 6\pi^2\bigl(1 + 2(1-a)^{-3/2}\bigr)\sqrt{\max(9/8, \mu)}\bigr\} < \infty$. Let $(u_n)$ be a sequence in $D(F_\alpha)$ with $\|u_n - u_k\|_{L^2} \to 0$ and $F_\alpha(u_n - u_k) \to 0$ as $n, k \to \infty$. Writing $u_n = w_n + G_{a,\mu}\xi_n$, the lower bound implies that $(w_n)$ is Cauchy in $H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $(\xi_n)$ is Cauchy in $H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. By completeness of these closed subspaces, $w_n \to w \in H^1_{\mathrm{as}}(\mathbb{R}^9)$ and $\xi_n \to \xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^6)$. Put $u := w + G_{a,\mu}\xi \in D(F_\alpha)$. By Lemma 1(1),
$$
\|u_n - u\|_{L^2} \le \|w_n - w\|_{L^2} + \frac{3\pi}{\mu^{1/4}}\|\xi_n - \xi\|_{L^2} \to 0,
$$
and the upper bound (together with $F_\alpha(u_n - u) + \mu\|u_n - u\|_{L^2}^2 \ge 0$) gives $F_\alpha(u_n - u) \to 0$. Thus $F_\alpha$ is closed. By the first representation theorem for densely defined, closed, symmetric, bounded-from-below quadratic forms (as in [1, Sec. 2.1]), $F_\alpha$ uniquely determines a bounded-from-below self-adjoint Hamiltonian on $L^2_{\mathrm{as}}(\mathbb{R}^9)$.

Finally, since $m \mapsto 1 - \theta = 1 - \frac{1 + m_0}{1 + m}$ is strictly increasing on $(m_0, \infty)$, direct rational arithmetic gives $1 - \theta = \frac{3/40 - 20/267}{43/40} = \frac{1}{11481}$ at $m = 3/40 = 0.0750$ (hence $1 - \theta \ge \frac{1}{11481}$ for all $m \ge 0.0750$), $1 - \theta = \frac{2/25 - 20/267}{27/25} = \frac{34}{7209}$ at $m = 2/25 = 0.08$, and $1 - \theta = \frac{1/10 - 20/267}{11/10} = \frac{67}{2937}$ at $m = 1/10 = 0.1$. $\square$

---

## References

1. T. Moser and R. Seiringer, *Stability of a fermionic $N+1$ particle system with point interactions*, Commun. Math. Phys. **356** (2017), 329–355, doi:10.1007/s00220-017-2980-0, https://arxiv.org/abs/1609.08342.
2. Y. Castin, C. Mora, and L. Pricoupenko, *Four-body Efimov effect*, Phys. Rev. Lett. **105** (2010), 223201, doi:10.1103/PhysRevLett.105.223201, https://arxiv.org/abs/1006.4720.
3. Z.-H. Liang and Y. Fan, Physics Commons submission #5181 (PC-1130, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/5181 (manuscript source at https://github.com/lzh210/fermionic-stability/tree/d5998bff926a5b1699957d0890698728ab9c7822/paper, `cartesian_model.tex`).
4. X. Zhang and Z. Cui, Physics Commons submission #3324 (PC-4071, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/3324 (proof at https://github.com/DelicateNorman/pc-4071-impurity/blob/6b51716e708d1b816d2a264a9ca0e1268364f645/submission/proof.md).
5. Earlier Physics Commons submission #5338 (PC-90638, December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/5338.
