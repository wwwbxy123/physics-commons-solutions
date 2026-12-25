# The square strictly minimizes the lowest Dirichlet magnetic eigenvalue among unit-area rectangles

**Problem:** PC-90239 (Physics Commons issue `#2388`; Krejčiřík, `arXiv:2508.16152v1`, Conjecture 1, Eq. (6)).
**Claim:** Full solution (affirmative, with strict inequality for every nonsquare rectangle).

---

## 1. Statement, symmetries, and regime decomposition

For $a > 0$ and $B \in \mathbb{R}$, let
$$
R_a = \left(-\frac{a}{2}, \frac{a}{2}\right) \times \left(-\frac{1}{2a}, \frac{1}{2a}\right), \qquad
A_B(x, y) = \frac{B}{2}(-y, x),
$$
and define the lowest Dirichlet eigenvalue of the magnetic Laplacian $(-i\nabla - A_B)^2$ on $R_a$ by
$$
E(a, B) = \inf_{0 \neq u \in H^1_0(R_a; \mathbb{C})}
\frac{\int_{R_a} \lvert (-i\nabla - A_B) u \rvert^2 \, dx \, dy}{\int_{R_a} \lvert u \rvert^2 \, dx \, dy}. \tag{1}
$$

**Theorem 1.1.** *For every $a > 0$ with $a \neq 1$ and every $B \in \mathbb{R}$,*
$$
E(a, B) > E(1, B). \tag{2}
$$
*In particular, $E(a, B) \ge E(1, B)$ for all $a > 0$ and $B \in \mathbb{R}$, with equality if and only if $a = 1$.*

The proof is completely self-contained and combines analytic reductions with rigorous interval-arithmetic computations in `verify.py` (using `python-flint` ball arithmetic `arb`/`acb` at 192-bit working precision, together with the exact-integer certificate `certificate.json`). Every numerical inequality quoted below is verified by `verify.py`, whose output is recorded in `check_output.txt`.

### 1.1. Spectral setup and symmetry reductions

Throughout, inner products $\langle f, g \rangle = \int \bar f g$ are conjugate-linear in the first argument, and $dA$ denotes two-dimensional Lebesgue measure. Because $A_B \in C^\infty(\overline{R_a}; \mathbb{R}^2)$ is bounded, the pointwise bounds
$$
\lvert \nabla u \rvert^2 \le 2 \lvert (-i\nabla - A_B) u \rvert^2 + 2 \lVert A_B \rVert_\infty^2 \lvert u \rvert^2, \qquad
\lvert (-i\nabla - A_B) u \rvert^2 \le 2 \lvert \nabla u \rvert^2 + 2 \lVert A_B \rVert_\infty^2 \lvert u \rvert^2
$$
show that the nonnegative sesquilinear form $q_{a,B}(u, v) = \int_{R_a} \overline{(-i\nabla - A_B) u} \cdot (-i\nabla - A_B) v \, dx \, dy$ is closed on $H^1_0(R_a; \mathbb{C})$, with form norm equivalent to the $H^1_0(R_a)$ norm. By the Rellich–Kondrachov theorem, the associated self-adjoint operator $H_{a,B}$ has compact resolvent and purely discrete spectrum tending to $+\infty$. In particular, the infimum in (1) is attained, and the same holds on every closed invariant subspace of $H^1_0(R_a; \mathbb{C})$. Moreover, every $u \in C^\infty(\overline{R_a}; \mathbb{C})$ vanishing on $\partial R_a$ belongs to $\operatorname{dom}(H_{a,B})$ with $H_{a,B} u = (-i\nabla - A_B)^2 u$, by integration by parts against $\varphi \in H^1_0(R_a; \mathbb{C})$.

**Lemma 1.2 (Symmetries and parity splitting).** *For all $a > 0$ and $B \in \mathbb{R}$:*
1. *$E(a, -B) = E(a, B)$ and $E(1/a, B) = E(a, B)$.*
2. *The inversion $(Ju)(x, y) = u(-x, -y)$ splits $H^1_0(R_a; \mathbb{C}) = H^1_{0,+}(R_a) \oplus H^1_{0,-}(R_a)$ into its even ($Ju = u$) and odd ($Ju = -u$) subspaces, orthogonally in both $L^2(R_a)$ and $q_{a,B}$. Writing $\lambda_1^\pm(t, B) \le \lambda_2^\pm(t, B) \le \cdots$ for the eigenvalues (counted with multiplicity) of $H_{e^t, B}$ on $H^1_{0,\pm}(R_{e^t})$, we have $E(e^t, B) = \min(\lambda_1^+(t, B), \lambda_1^-(t, B))$.*

*Proof.* For $u \in H^1_0(R_a; \mathbb{C})$, complex conjugation gives $(-i\nabla - A_{-B})\bar u = -\overline{(-i\nabla - A_B)u}$, preserving both $L^2$ norm and $q$, so $E(a, -B) = E(a, B)$. For $\tilde u(x, y) = u(-y, x)$ on $R_{1/a}$, the map $u \mapsto \tilde u$ is a unitary bijection $L^2(R_a) \to L^2(R_{1/a})$ sending $H^1_0(R_a)$ onto $H^1_0(R_{1/a})$, and
$$
\left(-i\partial_x + \frac{B}{2} y\right)\tilde u(x, y) = \left(-i\partial_2 u - A_{B,2} u\right)(-y, x), \qquad
\left(-i\partial_y - \frac{B}{2} x\right)\tilde u(x, y) = -\left(-i\partial_1 u - A_{B,1} u\right)(-y, x),
$$
so $\lvert (-i\nabla - A_B)\tilde u(x, y) \rvert^2 = \lvert (-i\nabla - A_B)u(-y, x) \rvert^2$ and $E(1/a, B) = E(a, B)$. Finally, $A_B(-x, -y) = -A_B(x, y)$ gives $(-i\nabla - A_B)(Ju) = -J((-i\nabla - A_B)u)$, so $J$ is a unitary involution preserving $q_{a,B}$; the orthogonal projections $\frac{1}{2}(I \pm J)$ decompose both $L^2$ and $q_{a,B}$, giving (2). $\square$

By Lemma 1.2, setting $t = \log a$, Theorem 1.1 reduces to proving $\lambda_1^+(t, B) > E(1, B)$ and $\lambda_1^-(t, B) > E(1, B)$ for all $B \ge 0$ and all $t > 0$. For $B \ge 0$, we define the shifted eigenvalues
$$
\mu(t, B) = E(e^t, B) - B, \qquad \mu_k^\pm(t, B) = \lambda_k^\pm(t, B) - B \quad (k \ge 1).
$$

### 1.2. Decomposition of the parameter space

For $B \ge 130$ and small $t$, we parametrize $R_a$ by the Schwarz–Christoffel corner-shift angle $\delta \in [0, \pi/4)$ of Section 4.1, which yields a strictly increasing smooth bijection $\delta \mapsto t(\delta)$ with $t(0) = 0$ and certified $t(21/50) > 1/5$. Set
$$
\delta_0(B) = \min\!\left(\frac{4}{25},\, \sqrt{\frac{4}{B}}\right), \qquad B \ge 130, \tag{3}
$$
so $\delta_0(B) = 4/25$ on $[130, 625/4]$ and $\delta_0(B) = 2/\sqrt{B}$ on $[625/4, \infty)$. The proof covers $[0, \infty) \times (0, \infty)$ in $(B, t)$ across the following overlapping regimes.

| Regime | Field $B$ | Shape range | Sector | Method | Section |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Part B (low/mid $B$) | $[0, 130]$ | $t \in (0, \infty)$ | even and odd | Sine-Schur anchors, $M(s_0)$ + Shen–Legendre Temple, torsion–Poincaré, diamagnetic | 3 |
| Part B (outer) | $[130, \infty)$ | $t \in [1/5, \infty)$ | even and odd | Sine-Schur anchors, torsion–Poincaré, trial bound on $\mu(0, B)$ | 3.6 |
| Part A4, Mode 1 | $[130, 2640]$ | $\delta \in (0, \delta_0(B)]$ | even | Conformal torsion gauge, polynomial $P_K$ residual + IBP (20 slabs) | 6.2, 7 |
| Part A4, Mode 2 | $[2640, 10^6]$ | $\delta \in (0, \delta_0(B)]$ | even | Pólya-kernel and single-crossing operator bounds (32 slabs) | 6.1, 7 |
| Part A4, Mode 3a | $[10^6, 10^9]$ | $\delta \in (0, \delta_0(B)]$ | even | Szegő outer function + Minkowski–Parseval, Pólya tail (8 slabs) | 6.3, 7 |
| Part A4, Mode 3b | $\nu_c(B) \in [21/20, \infty)$ | $\delta \in (0, \delta_0(B)]$ | even | Szegő outer function + Minkowski–Parseval, Wiener tail (7 slabs) | 6.3, 7 |
| Part A5 (even) | $[130, \infty)$ | $\delta \in [\delta_0(B), 21/50]$ | even | Even Cauchy–Pompeiu kernel and interior/boundary torsion bounds | 8 |
| Part A5 (odd) | $[130, \infty)$ | $\delta \in [0, 21/50]$ | odd | Odd Cauchy–Pompeiu kernel and interior/boundary torsion bounds | 8 |

Since $\nu_c(B)$ is strictly increasing in $B$ with certified $\nu_c(10^9) > 21/20$ (Section 6.3), Mode 3b covers all $B \ge 10^9$. Since $t(21/50) > 1/5$, Parts A4 and A5 together cover all $t \in (0, t(21/50)] \supset (0, 1/5]$ for all $B \ge 130$, strictly overlapping Part B (outer).

---

## 2. Torsion function, torsion gauge, and basic spectral bounds

### 2.1. The torsion function of $R_a$

Let $\phi_a$ be the unique solution of $-\Delta \phi_a = 1$ in $R_a$ with $\phi_a = 0$ on $\partial R_a$.

**Lemma 2.1 (Series, regularity, monotonicity, and gradient bounds).** *For every $a = e^t > 0$:*
1. *We have $\phi_a \in C^1(\overline{R_a}) \cap C^\infty(R_a) \cap H^1_0(R_a)$, given by*
   $$
   \phi_a(x, y) = \left(\frac{1}{8a^2} - \frac{y^2}{2}\right) - \frac{4}{\pi^3 a^2} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2}}{k^3} \frac{\cosh(k\pi a x)}{\cosh(k\pi a^2 / 2)} \cos(k\pi a y). \tag{4}
   $$
2. *$\phi_a$ is even in $x$ and in $y$, positive in $R_a$, and strictly decreasing in $\lvert x \rvert \in [0, a/2]$ and in $\lvert y \rvert \in [0, 1/(2a)]$ (for fixed other coordinate in the open interval). Hence $\max_{\overline{R_a}} \phi_a = \phi_a(0, 0) =: m(t)$, where*
   $$
   m(t) = \frac{1}{8a^2} - \frac{4}{\pi^3 a^2} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2}}{k^3 \cosh(k\pi a^2 / 2)} < \frac{1}{8a^2}, \tag{5}
   $$
   *and $m(-t) = m(t)$.*
3. *On $\overline{R_a}$,*
   $$
   \lVert \partial_x \phi_a \rVert_\infty = -\partial_x \phi_a\!\left(\frac{a}{2}, 0\right) = \frac{4}{\pi^2 a} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2}}{k^2} \tanh\!\left(\frac{k\pi a^2}{2}\right),
   $$
   $$
   \lVert \partial_y \phi_a \rVert_\infty = -\partial_y \phi_a\!\left(0, \frac{1}{2a}\right) = \frac{1}{2a} - \frac{4}{\pi^2 a} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{1}{k^2 \cosh(k\pi a^2 / 2)}. \tag{6}
   $$
4. *In polar coordinates $(x, y) = (r\cos\varphi, r\sin\varphi)$ with $s = r^2$, for $r < \min(a/2, 1/(2a))$,*
   $$
   \phi_a(x, y) - m(t) = -\frac{s}{4}\bigl(1 - \gamma(t)\cos 2\varphi\bigr) + R_4(x, y; a), \qquad
   \gamma(t) = 1 - \frac{8}{\pi} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2}}{k \cosh(k\pi a^2 / 2)}, \tag{7}
   $$
   *where $R_4(x, y; a) = \sum_{m=2}^\infty c_{2m}(a^2) s^m \cos(2m\varphi)$ with*
   $$
   c_{2m}(a^2) = -\frac{4}{\pi^3 (2m)!} (\pi^2 a^2)^{m-1} \pi^2 \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2} k^{2m-3}}{\cosh(k\pi a^2 / 2)}
   = -\frac{4 \pi^{2m-3} a^{2m-2}}{(2m)!} \sum_{\substack{k \ge 1 \\ k \text{ odd}}} \frac{(-1)^{(k-1)/2} k^{2m-3}}{\cosh(k\pi a^2 / 2)}. \tag{8}
   $$

*Proof.* (1) For $\xi \in [-1/2, 1/2]$, integrating by parts twice gives $2\int_{-1/2}^{1/2} (\frac{1}{8} - \frac{\xi^2}{2}) \cos(k\pi\xi)\,d\xi = \frac{4(-1)^{(k-1)/2}}{\pi^3 k^3}$ for odd $k \ge 1$ (and $0$ for even $k$ against the orthogonal basis $\{\cos(k\pi\xi)\}_{k\text{ odd}}$ of even functions on $[-1/2, 1/2]$ vanishing at $\pm 1/2$, obtained by extending $\frac{1}{8}-\frac{\xi^2}{2}$ as an odd-about-$1/2$, $2$-periodic continuous piecewise-$C^1$ function). Hence the series in (4) cancels $\frac{1}{8a^2} - \frac{y^2}{2}$ at $x = \pm a/2$, and each term vanishes at $y = \pm 1/(2a)$. On $\overline{R_a}$, $\lvert \cosh(k\pi a x) \rvert$ and $\lvert \sinh(k\pi a x) \rvert$ are bounded by $\cosh(k\pi a^2/2)$, so (4) and its termwise first partial derivatives are uniformly dominated by constant multiples of $k^{-3}$ and $k^{-2}$, respectively; thus the right-hand side belongs to $C^1(\overline{R_a})$ and vanishes on $\partial R_a$. On any compact subset of $R_a$, $\cosh(k\pi a x)/\cosh(k\pi a^2/2) \le 2 e^{-k\pi a(a/2 - \lvert x \rvert)}$, so termwise differentiation of all orders is valid and each summand is harmonic, giving $-\Delta \phi_a = -\Delta(-y^2/2) = 1$. Since $\phi_a \in C^1(\overline{R_a})$ vanishes on $\partial R_a$, $\phi_a \in H^1_0(R_a)$ (for instance, $\phi_a = \lim_{\varepsilon \to 0^+} (\phi_a - \varepsilon)_+$ in $H^1(R_a)$ once $\phi_a \ge 0$ is noted, or directly via standard truncation on the Lipschitz boundary). Uniqueness follows from the maximum principle.

(2) By the strong maximum principle, $\phi_a > 0$ in $R_a$. For any $x_0 \in (0, a/2)$, let $D_{x_0} = (x_0, a/2) \times (-1/(2a), 1/(2a))$ and $h(x, y) = \phi_a(2x_0 - x, y) - \phi_a(x, y)$. Since $2x_0 - x \in (-a/2, x_0)$ on $D_{x_0}$, $h$ is harmonic in $D_{x_0}$, continuous on $\overline{D_{x_0}}$, zero on $x = x_0$ and $y = \pm 1/(2a)$, and equal to $\phi_a(2x_0 - a/2, y) > 0$ on $\{a/2\} \times (-1/(2a), 1/(2a))$. By the strong maximum principle $h > 0$ in $D_{x_0}$, and by the Hopf boundary-point lemma at $(x_0, y)$ we have $-2\partial_x \phi_a(x_0, y) = \partial_x h(x_0, y) > 0$, so $\partial_x \phi_a(x_0, y) < 0$. The same reflection argument in $y$ gives $\partial_y \phi_a(x, y_0) < 0$ for $y_0 \in (0, 1/(2a))$. Thus $\phi_a$ attains its maximum at $(0, 0)$. The sum in (5) is alternating with strictly decreasing positive terms $k^{-3}\operatorname{sech}(k\pi a^2/2)$ beginning with a positive $k = 1$ term, so it is strictly positive and $m(t) < 1/(8a^2)$. Since $\phi_{1/a}(x, y) = \phi_a(-y, x)$, we have $m(-t) = m(t)$.

(3) On $(0, a/2) \times (-1/(2a), 1/(2a))$, the function $-\partial_x \phi_a \in C(\overline{R_a})$ is harmonic and nonnegative, vanishes on $x = 0$ (by evenness) and on $y = \pm 1/(2a)$, and satisfies $-\partial_x \phi_a(a/2, y) = \lim_{\varepsilon \to 0^+} \phi_a(a/2 - \varepsilon, y)/\varepsilon \le \lim_{\varepsilon \to 0^+} \phi_a(a/2 - \varepsilon, 0)/\varepsilon = -\partial_x \phi_a(a/2, 0)$ by (2). The maximum principle and termwise differentiation of (4) yield the first identity in (6). The second follows symmetrically on $(-a/2, a/2) \times (0, 1/(2a))$, noting $(-1)^{(k-1)/2} \sin(k\pi/2) = 1$ for odd $k$.

(4) Writing $z = x + iy = r e^{i\varphi}$, we have $\cosh(k\pi a x)\cos(k\pi a y) - 1 = \operatorname{Re}(\cosh(k\pi a z) - 1) = \sum_{m=1}^\infty \frac{(k\pi a r)^{2m}}{(2m)!} \cos(2m\varphi)$. When $r < \min(a/2, 1/(2a)) \le a/2$, $\sum_{m=1}^\infty \frac{(k\pi a r)^{2m}}{(2m)!} \le \cosh(k\pi a r) \le e^{k\pi a r}$ while $\operatorname{sech}(k\pi a^2/2) \le 2 e^{-k\pi a^2/2}$, so the double series converges absolutely and Fubini's theorem permits exchanging the sums. Using $-y^2/2 = -\frac{s}{4}(1 - \cos 2\varphi)$, the $m = 1$ term combines with $-y^2/2$ to give $-\frac{s}{4}(1 - \gamma(t)\cos 2\varphi)$, and the terms $m \ge 2$ yield (8). $\square$

*Remark (enclosing $m(t)$ and its derivatives).* Because the series in (5) is alternating with strictly decreasing positive terms, truncating after $k = 11$ (a negative term) yields a rigorous upper bound on $m(t)$ (`m_of_t_upper_arb`), and truncating after $k = 15$ has error at most the $k = 17$ term (`m_of_t_encl_arb`). For $g(u) = \operatorname{sech} u$ ($u > 0$), $g'(u) = -\operatorname{sech} u \tanh u$ and $g''(u) = \operatorname{sech} u (1 - 2\operatorname{sech}^2 u)$ satisfy $\lvert g \rvert, \lvert g' \rvert, \lvert g'' \rvert \le 2 e^{-u}$ since $\lvert 1 - 2\operatorname{sech}^2 u \rvert \le 1$; this gives the exact geometric tails in `m_of_a2_jet` and `gamma_of_a2_jet` (using $\sum_{j \ge 0} (k_0 + 2j) r^j = \frac{k_0}{1-r} + \frac{2r}{(1-r)^2}$ for $\gamma''$). We write $m_0 = m(0)$.

### 2.2. The torsion gauge

Set $\partial_z = \frac{1}{2}(\partial_x - i\partial_y)$ and $\partial_{\bar z} = \frac{1}{2}(\partial_x + i\partial_y)$.

**Lemma 2.2 (Torsion-gauge factorization).** *Let $a > 0$ and $B \ge 0$. There exists a real-valued function $\chi \in C^1(\overline{R_a}) \cap C^\infty(R_a)$ with $\chi(0, 0) = 0$ and $\chi(-x, -y) = \chi(x, y)$ (and $\chi(-y, x) = \chi(x, y)$ when $a = 1$) such that the map $v \mapsto u = e^{i\chi + B\phi_a} v$ is a linear bijection of $H^1_0(R_a; \mathbb{C})$ onto itself preserving $H^1_{0,\pm}(R_a)$ (and preserving $C_4$-invariance when $a = 1$), and for every $v \in H^1_0(R_a; \mathbb{C})$,*
$$
\int_{R_a} \lvert (-i\nabla - A_B) u \rvert^2 \, dx \, dy - B \int_{R_a} \lvert u \rvert^2 \, dx \, dy
= 4 \int_{R_a} \lvert \partial_{\bar z} v \rvert^2 e^{2B\phi_a} \, dx \, dy, \qquad
\int_{R_a} \lvert u \rvert^2 \, dx \, dy = \int_{R_a} \lvert v \rvert^2 e^{2B\phi_a} \, dx \, dy. \tag{9}
$$

*Proof.* Set $\tilde A_B = B(\partial_y \phi_a, -\partial_x \phi_a) \in C(\overline{R_a}; \mathbb{R}^2) \cap C^\infty(R_a; \mathbb{R}^2)$. In $R_a$, $\partial_x \tilde A_{B,2} - \partial_y \tilde A_{B,1} = -B\Delta \phi_a = B = \partial_x A_{B,2} - \partial_y A_{B,1}$. Since $R_a$ is star-shaped about $0$, setting $F = A_B - \tilde A_B$ and $\chi(x, y) = \int_0^1 F(\sigma x, \sigma y) \cdot (x, y)\,d\sigma$ defines $\chi \in C^\infty(R_a)$ with $\nabla\chi = F$ (by differentiating under the integral sign using $\partial_x F_2 = \partial_y F_1$). Since $F$ extends continuously to $\overline{R_a}$, $\chi \in C^1(\overline{R_a})$. Because $F$ is odd, $\chi(-x, -y) = \chi(x, y)$. When $a = 1$, $\phi_1(-y, x) = \phi_1(x, y)$ implies $(\partial_x \phi_1)(-y, x) = -\partial_y \phi_1(x, y)$ and $(\partial_y \phi_1)(-y, x) = \partial_x \phi_1(x, y)$, so $F(Rz) = R F(z)$ for $R(x, y) = (-y, x)$; since $R$ is orthogonal, $\chi(Rz) = \chi(z)$.

Since $\chi, \phi_a \in C^1(\overline{R_a})$, multiplication by $e^{\pm(i\chi + B\phi_a)}$ maps $H^1_0(R_a)$ boundedly into itself and preserves parity (and $C_4$-invariance at $a = 1$). Writing $w = e^{-i\chi} u = e^{B\phi_a} v$, we have $(-i\nabla - A_B) u = e^{i\chi} (-i\nabla - \tilde A_B) w$. Put $D_1 = -i\partial_x - \tilde A_{B,1}$, $D_2 = -i\partial_y - \tilde A_{B,2}$, and $D_+ = D_1 + i D_2$. For $w \in C_c^\infty(R_a)$, integration by parts gives
$$
\int_{R_a} \lvert D_+ w \rvert^2 \, dx \, dy
= \int_{R_a} \bigl(\lvert D_1 w \rvert^2 + \lvert D_2 w \rvert^2\bigr) \, dx \, dy + i \langle w, [D_1, D_2] w \rangle.
$$
Since $[D_1, D_2] = i(\partial_x \tilde A_{B,2} - \partial_y \tilde A_{B,1}) = iB$, we have $i[D_1, D_2] = -B$. By density of $C_c^\infty(R_a)$ in $H^1_0(R_a)$ and boundedness of $\tilde A_B$, this identity extends to all $w \in H^1_0(R_a)$. Finally,
$$
D_+ = -i(\partial_x + i\partial_y) - B\partial_y \phi_a + iB\partial_x \phi_a
= -2i(\partial_{\bar z} - B\partial_{\bar z}\phi_a),
$$
so $D_+(e^{B\phi_a} v) = -2i e^{B\phi_a} \partial_{\bar z} v$ for all $v \in H^1_0(R_a)$, giving (9). $\square$

Note also that for every $v \in H^1_0(R_a; \mathbb{C})$, $4\int_{R_a} \lvert \partial_{\bar z} v \rvert^2 \, dx \, dy = \int_{R_a} \lvert \nabla v \rvert^2 \, dx \, dy$ (the $B = 0$ case of (9)).

### 2.3. Square upper bound, torsion–Poincaré transfer, and diamagnetic bound

For $B \ge 0$, define the square partition integral $Z_0(B) = \int_{R_1} e^{2B\phi_1(x, y)} \, dx \, dy$, and let $H^1_{0, C_4}(R_1) = \{v \in H^1_0(R_1; \mathbb{C}) : v(-y, x) = v(x, y)\}$. Set
$$
\mu_0(B) = \inf_{0 \neq v \in H^1_{0, C_4}(R_1)} \frac{4 \int_{R_1} \lvert \partial_{\bar z} v \rvert^2 e^{2B\phi_1} \, dx \, dy}{\int_{R_1} \lvert v \rvert^2 e^{2B\phi_1} \, dx \, dy} \ge \mu(0, B). \tag{10}
$$

**Lemma 2.3 (Bounds on $Z_0$ and $\mu_0$).** *For every $B > 0$,*
$$
Z_0(B) \ge \frac{2\pi}{B} e^{2B m_0} \bigl(1 - e^{-B/8}\bigr). \tag{11}
$$
*Whenever $Z_0(B) > 2$, we have*
$$
\mu(0, B) \le \mu_0(B) \le \frac{2B}{Z_0(B) - 2}. \tag{12}
$$

*Proof.* The function $h(x, y) = \phi_1(x, y) + \frac{1}{4}(x^2 + y^2)$ is harmonic in $R_1$ with $h(0, 0) = m_0$. Since the open disk $B(0, 1/2)$ lies in $R_1$, Jensen's inequality and the mean-value property on each circle of radius $r \in (0, 1/2)$ yield $\frac{1}{2\pi}\int_0^{2\pi} e^{2B h(r\cos\theta, r\sin\theta)}\,d\theta \ge e^{2B m_0}$. Hence
$$
Z_0(B) \ge \int_0^{1/2} 2\pi r e^{2B m_0 - B r^2 / 2} \, dr = \frac{2\pi}{B} e^{2B m_0} \bigl(1 - e^{-B/8}\bigr).
$$
For (12), test (10) with $v = 1 - e^{-2B\phi_1}$. Since $s \mapsto 1 - e^{-2Bs}$ is smooth with value $0$ at $0$ and $\phi_1 \in H^1_{0, C_4}(R_1) \cap C^1(\overline{R_1})$, we have $v \in H^1_{0, C_4}(R_1)$ and $\partial_{\bar z} v = 2B e^{-2B\phi_1} \partial_{\bar z}\phi_1$. Since $\phi_1$ is real, $4\lvert \partial_{\bar z}\phi_1 \rvert^2 = \lvert \nabla\phi_1 \rvert^2$, so
$$
4 \int_{R_1} \lvert \partial_{\bar z} v \rvert^2 e^{2B\phi_1} \, dx \, dy
= 4B^2 \int_{R_1} \lvert \nabla\phi_1 \rvert^2 e^{-2B\phi_1} \, dx \, dy
= 2B \int_{R_1} \nabla\phi_1 \cdot \nabla v \, dx \, dy
= 2B \int_{R_1} v \, dx \, dy \le 2B,
$$
using $-\Delta \phi_1 = 1$ in the weak sense, $0 \le v \le 1$, and $\lvert R_1 \rvert = 1$. Meanwhile, $\int_{R_1} \lvert v \rvert^2 e^{2B\phi_1} = \int_{R_1} (e^{2B\phi_1} - 2 + e^{-2B\phi_1}) > Z_0(B) - 2 > 0$, proving (12). $\square$

**Lemma 2.4 (Torsion–Poincaré, scaling transfer, and diamagnetic bound).**
1. *For all $t \in \mathbb{R}$, $B' \ge B_* \ge 0$, $k \ge 1$, and either parity $\pm$,*
   $$
   \mu_k^\pm(t, B') \ge e^{-2(B' - B_*) m(t)} \mu_k^\pm(t, B_*). \tag{13}
   $$
   *For $t \ge 0$, with $a_1 = e^{-2t}$ and $a_2 = e^{2t}$, we have $\mu_1^+(t, 0) = \pi^2(a_1 + a_2)$, $\mu_1^-(t, 0) = \pi^2(4a_1 + a_2)$, and $\mu_2^+(t, 0) = \pi^2 \min(4a_1 + 4a_2, 9a_1 + a_2)$.*
2. *For all $t, t_0 \in \mathbb{R}$, any $\eta \ge \lvert t - t_0 \rvert$, $B \ge 0$, $k \ge 1$, and either parity $\pm$,*
   $$
   \mu_k^\pm(t, B) \ge e^{-2\eta} \mu_k^\pm(t_0, e^{2\eta} B). \tag{14}
   $$
   *In particular, if $e^{2\eta} B \ge B_* \ge 0$, then $\mu_k^\pm(t, B) \ge e^{-2\eta} e^{-2(e^{2\eta} B - B_*) m(t_0)} \mu_k^\pm(t_0, B_*)$.*
3. *For all $a > 0$ and $B \in \mathbb{R}$, $E(a, B) \ge \pi^2(a^2 + a^{-2})$.*

*Proof.* (1) By Lemma 2.2 and the Courant–Fischer min-max principle, $\mu_k^\pm(t, B)$ is the infimum over all $k$-dimensional subspaces $\mathcal{V} \subset H^1_{0,\pm}(R_{e^t})$ of $\max_{0 \neq v \in \mathcal{V}} \frac{4\int \lvert \partial_{\bar z} v \rvert^2 e^{2B\phi_a}}{\int \lvert v \rvert^2 e^{2B\phi_a}}$. Since $0 \le \phi_a \le m(t)$ and $B' - B_* \ge 0$, we have $e^{2B'\phi_a} \ge e^{2B_*\phi_a}$ in the numerator and $e^{2B'\phi_a} \le e^{2(B'-B_*)m(t)} e^{2B_*\phi_a}$ in the denominator, giving (13). At $B_* = 0$, the orthonormal Dirichlet eigenfunctions on $R_{e^t}$ are $2\sin(n_1\pi(x/a + 1/2))\sin(n_2\pi(ay + 1/2))$ ($n_1, n_2 \ge 1$), with eigenvalues $\pi^2(n_1^2 a_1 + n_2^2 a_2)$ and $J$-parity $(-1)^{n_1 + n_2}$. Since $a_1 \le a_2$ for $t \ge 0$, the lowest even pair is $(1, 1)$, the lowest odd pair is $(2, 1)$, and the second-lowest even pair is $(2, 2)$ or $(3, 1)$.

(2) Since $\eta \ge \lvert t - t_0 \rvert$, $e^t \le e^\eta e^{t_0}$ and $e^{-t} \le e^\eta e^{-t_0}$, so $R_{e^t} \subset e^\eta R_{e^{t_0}}$. For $u \in H^1_{0,\pm}(R_{e^t})$, extend $u$ by $0$ to $e^\eta R_{e^{t_0}}$ and set $\tilde u(z) = e^\eta u(e^\eta z)$ on $R_{e^{t_0}}$. Then $u \mapsto \tilde u$ is an isometric linear injection preserving parity, and since $A_{e^{2\eta} B}(z) = e^\eta A_B(e^\eta z)$, we have $(-i\nabla_z - A_{e^{2\eta} B}(z))\tilde u(z) = e^{2\eta}((-i\nabla - A_B)u)(e^\eta z)$, so $q_{e^t, B}(u, u) = e^{-2\eta} q_{e^{t_0}, e^{2\eta} B}(\tilde u, \tilde u)$. Min-max yields $\lambda_k^\pm(t, B) \ge e^{-2\eta} \lambda_k^\pm(t_0, e^{2\eta} B)$; subtracting $B = e^{-2\eta}(e^{2\eta} B)$ gives (14), and applying (13) gives the corollary.

(3) For $u \in C_c^\infty(R_a)$ and $\varepsilon > 0$, put $w_\varepsilon = \sqrt{\lvert u \rvert^2 + \varepsilon^2} - \varepsilon \in H^1_0(R_a; \mathbb{R})$. Because $A_B$ is real, $\nabla w_\varepsilon = \operatorname{Re}(\bar u \nabla u)/\sqrt{\lvert u \rvert^2 + \varepsilon^2} = \operatorname{Re}(i\bar u (-i\nabla - A_B)u)/\sqrt{\lvert u \rvert^2 + \varepsilon^2}$, so $\lvert \nabla w_\varepsilon \rvert \le \lvert (-i\nabla - A_B)u \rvert$. Thus $\int_{R_a} \lvert (-i\nabla - A_B)u \rvert^2 \ge \int_{R_a} \lvert \nabla w_\varepsilon \rvert^2 \ge \pi^2(a^2 + a^{-2}) \int_{R_a} w_\varepsilon^2$. Letting $\varepsilon \to 0^+$ and using density of $C_c^\infty(R_a)$ in $H^1_0(R_a)$ gives $E(a, B) \ge \pi^2(a^2 + a^{-2})$. $\square$

### 2.4. The $C_4$-symmetric square minimizer $F_0$

In Parts A4 and A5 we compare $\mu(\delta, B)$ against $\mu_0(B)$ from (10) rather than directly against $\mu(0, B)$; since $\mu_0(B) \ge \mu(0, B)$, proving $\mu(\delta, B) > \mu_0(B)$ immediately implies $E(a(\delta), B) > E(1, B)$ without assuming a priori that the global square ground state is $C_4$-invariant.

**Lemma 2.5 (Existence, symmetry, Euler–Lagrange equation, and $H^2$ regularity of $F_0$).** *For every $B > 0$, there exists a minimizer $F_0 \in H^1_{0, C_4}(R_1)$ of (10) satisfying:*
1. *$\int_{R_1} \lvert F_0 \rvert^2 e^{2B\phi_1} \, dx \, dy = 1$, $F_0(x, -y) = \overline{F_0(x, y)}$, and $M_0 := \int_{R_1} F_0 e^{2B\phi_1} \, dx \, dy \in [0, \sqrt{Z_0(B)}]$.*
2. *For every $\varphi \in H^1_0(R_1; \mathbb{C})$ (not necessarily $C_4$-invariant),*
   $$
   4 \int_{R_1} \partial_{\bar z} F_0 \, \overline{\partial_{\bar z} \varphi} \, e^{2B\phi_1} \, dx \, dy
   = \mu_0(B) \int_{R_1} F_0 \bar\varphi \, e^{2B\phi_1} \, dx \, dy. \tag{15}
   $$
3. *$F_0 \in H^2(R_1; \mathbb{C}) \cap H^1_0(R_1; \mathbb{C})$, with $-\Delta F_0 = 8B (\partial_z \phi_1)(\partial_{\bar z} F_0) + \mu_0(B) F_0$ in $L^2(R_1)$, and $\lVert D^2 F_0 \rVert_{L^2(R_1)} = \lVert \Delta F_0 \rVert_{L^2(R_1)}$ (where $\lvert D^2 F_0 \rvert^2 = \lvert \partial_{xx} F_0 \rvert^2 + 2\lvert \partial_{xy} F_0 \rvert^2 + \lvert \partial_{yy} F_0 \rvert^2$).*

*Proof.* (1) By Lemma 2.2, $H^1_{0, C_4}(R_1)$ corresponds to the closed $C_4$-invariant subspace of $H_{1,B}$, which has compact resolvent, so (10) is attained by some nonzero $F \in H^1_{0, C_4}(R_1)$. Put $F^\#(z) = \overline{F(\bar z)}$ ($z = x + iy$). Then $F^\#(iz) = \overline{F(-i\bar z)} = \overline{F(\bar z)} = F^\#(z)$, and $\partial_{\bar z} F^\#(z) = \overline{(\partial_{\bar z} F)(\bar z)}$. Since $\phi_1(\bar z) = \phi_1(z)$, $F^\#$ is also a minimizer of (10) (hence in the $\mu_0(B)$-eigenspace). Setting $G = F + F^\#$ if nonzero, and $G = i(F - F^\#)$ otherwise, gives a nonzero minimizer with $G(\bar z) = \overline{G(z)}$. Normalizing $G$ and flipping its sign if necessary yields $F_0$ with $M_0$ real and nonnegative; Cauchy–Schwarz gives $M_0 \le \sqrt{Z_0(B)}$.

(2) First variation of (10) gives (15) for all $\varphi \in H^1_{0, C_4}(R_1)$. Decompose a general $\varphi \in H^1_0(R_1)$ into $C_4$ character components $\varphi = \sum_{j=0}^3 \varphi_j$, $\varphi_j(z) = \frac{1}{4}\sum_{\ell=0}^3 i^{-j\ell} \varphi(i^\ell z)$, so $\varphi_j(iz) = i^j \varphi_j(z)$. Since $\partial_{\bar z}[g(iz)] = -i(\partial_{\bar z} g)(iz)$, substituting $w = iz$ and using $F_0(iz) = F_0(z)$, $\phi_1(iz) = \phi_1(z)$ multiplies both integrals in (15) (for $\varphi = \varphi_j$) by $i^{-j}$ (the factors $-i$ and $\overline{-i} = i$ cancel). Thus both sides vanish for $j \in \{1, 2, 3\}$, proving (15).

(3) For any $\psi \in C_c^\infty(R_1)$, set $\varphi = e^{-2B\phi_1}\psi \in H^1_0(R_1)$ in (15). Since $\overline{\partial_{\bar z}\varphi} e^{2B\phi_1} = \partial_z \bar\psi - 2B(\partial_z\phi_1)\bar\psi$ and $4\partial_z\partial_{\bar z} = \Delta$, (15) reads
$$
-\int_{R_1} F_0 \, \Delta \bar\psi \, dx \, dy = \int_{R_1} \bigl(8B(\partial_z\phi_1)(\partial_{\bar z} F_0) + \mu_0(B) F_0\bigr) \bar\psi \, dx \, dy.
$$
Because $\nabla\phi_1 \in L^\infty(R_1)$ and $F_0 \in H^1_0(R_1)$, the right-hand side $g := 8B(\partial_z\phi_1)(\partial_{\bar z} F_0) + \mu_0(B) F_0$ lies in $L^2(R_1)$. Expanding $F_0$ in the orthonormal Dirichlet sine basis $\{e_{n_1, n_2}\}$ of $L^2(R_1)$ (testing against $e_{n_1, n_2} \in H^1_0(R_1)$ by density of $C_c^\infty(R_1)$ in $H^1_0(R_1)$ via $\int \nabla F_0 \cdot \nabla \bar\psi = \int g\bar\psi$) yields $\pi^2(n_1^2 + n_2^2) \langle e_{n_1, n_2}, F_0 \rangle = \langle e_{n_1, n_2}, g \rangle$. Therefore $\sum_{n_1, n_2} \pi^4 (n_1^2 + n_2^2)^2 \lvert \langle e_{n_1, n_2}, F_0 \rangle \rvert^2 = \lVert g \rVert_{L^2}^2 < \infty$. Since $(n_1^2 + n_2^2)^2 = n_1^4 + 2 n_1^2 n_2^2 + n_2^4$ and the mixed-derivative basis functions $2\cos(n_1\pi(x+1/2))\cos(n_2\pi(y+1/2))$ are orthonormal in $L^2(R_1)$, the sine series of $F_0$ converges in $H^2(R_1)$ with $\lVert D^2 F_0 \rVert_{L^2}^2 = \lVert g \rVert_{L^2}^2 = \lVert \Delta F_0 \rVert_{L^2}^2$. $\square$

---

## 3. Part B: $B \in [0, 130]$ (all $t > 0$) and $B \ge 130$ ($t \ge 1/5$)

### 3.1. Rescaling and real-symmetric reduction

For $a = e^t$ ($t \ge 0$), put $a_1 = e^{-2t}$ and $a_2 = e^{2t}$ (so $a_1 a_2 = 1$). The unitary change of variables $f(u, v) = \psi(au, v/a)$ maps $H^1_0(R_a; \mathbb{C})$ onto $H^1_0(R_1; \mathbb{C})$ and transforms $H_{a, B}$ into
$$
H(t, B) = a_1 P_1^2 + a_2 P_2^2, \qquad
P_1 = -i\partial_u + \frac{B}{2} v, \qquad P_2 = -i\partial_v - \frac{B}{2} u, \tag{16}
$$
preserving $J$. Consider the antiunitary involution $(Tf)(u, v) = \overline{f(u, -v)}$ on $L^2(R_1; \mathbb{C})$. Direct inspection gives $T P_1 = -P_1 T$, $T P_2 = P_2 T$, and $T J = J T$, so $T$ commutes with $P_1^2$, $P_2^2$, $H(t, B)$, and $J$. Therefore $\mathcal{H}_\pm := L^2_\pm(R_1; \mathbb{C}) = \mathcal{H}_{\mathbb{R}, \pm} \oplus i \mathcal{H}_{\mathbb{R}, \pm}$ where $\mathcal{H}_{\mathbb{R}, \pm} = \{f \in \mathcal{H}_\pm : Tf = f\}$ is a real Hilbert space, and the eigenvalues (with multiplicity) of $H(t, B)$ on $\mathcal{H}_\pm$ coincide with those of its real-symmetric restriction to $\mathcal{H}_{\mathbb{R}, \pm}$.

Writing $f = f_r + i f_i$ with $f_r, f_i$ real-valued, $Tf = f$ means $f_r$ is even in $v$ and $f_i$ is odd in $v$. Combining with $Jf = \pm f$:
- $\mathcal{H}_{\mathbb{R}, +}$ (even sector): $f_r$ is even–even (`ee`) and $f_i$ is odd–odd (`oo`) in $(u, v)$;
- $\mathcal{H}_{\mathbb{R}, -}$ (odd sector): $f_r$ is odd–even (`oe`) and $f_i$ is even–odd (`eo`) in $(u, v)$.

Identifying $f$ with $(f_r, f_i)^T$, we have $P_1^2 = -\partial_u^2 - i B v \partial_u + \frac{B^2}{4} v^2$ and $P_2^2 = -\partial_v^2 + i B u \partial_v + \frac{B^2}{4} u^2$, so $H(t, B) = D_0 + K$ where
$$
D_0 = \begin{pmatrix} -a_1 \partial_u^2 - a_2 \partial_v^2 & 0 \\ 0 & -a_1 \partial_u^2 - a_2 \partial_v^2 \end{pmatrix}, \qquad
K = \begin{pmatrix} W & L \\ -L & W \end{pmatrix}, \tag{17}
$$
with $W = \frac{B^2}{4}(a_1 v^2 + a_2 u^2)$ and $L = B(a_1 v\partial_u - a_2 u\partial_v)$. On $H^1_0(R_1; \mathbb{R})$, $L$ is formally skew-symmetric (zero boundary terms since $v$ is independent of $u$ and $u$ of $v$), so $K$ is symmetric, and $K$ preserves both $\mathcal{H}_{\mathbb{R}, +}$ and $\mathcal{H}_{\mathbb{R}, -}$.

### 3.2. Two-level sine-Schur eigenvalue lower bounds (anchors)

Let $e_m(u) = \sqrt{2}\sin(m\pi(u + 1/2))$ ($m \ge 1$) be the orthonormal Dirichlet sine basis of $L^2(-1/2, 1/2)$; $e_m$ is even for odd $m$ and odd for even $m$. For even integers $2 \le M_x \le M_{1x}$ and $2 \le M_y \le M_{1y}$, and a fixed sector $\sigma \in \{+, -\}$, partition the sector's orthonormal sine basis of $\mathcal{H}_{\mathbb{R}, \sigma}$ into:
- $P$: modes $(m_x, m_y)$ with $1 \le m_x \le M_x$ and $1 \le m_y \le M_y$ (in both components);
- $Q_1$: modes in $P_1 \setminus P$, where $P_1$ consists of $1 \le m_x \le M_{1x}$ and $1 \le m_y \le M_{1y}$;
- $Q_2$: all remaining sector modes, and $Q = Q_1 \oplus Q_2 = P^\perp$.

Each basis mode $j = (m_x, m_y)$ has $D_0$-eigenvalue $d_j = \pi^2(a_1 m_x^2 + a_2 m_y^2)$. Hence $D_0|_Q \ge \lambda_Q I_Q$ and $D_0|_{Q_2} \ge \lambda_{Q_2} I_{Q_2}$ where
$$
\lambda_Q = \pi^2 \min\bigl(a_1(M_x + 1)^2 + a_2,\, a_1 + a_2(M_y + 1)^2\bigr), \qquad
\lambda_{Q_2} = \pi^2 \min\bigl(a_1(M_{1x} + 1)^2 + a_2,\, a_1 + a_2(M_{1y} + 1)^2\bigr).
$$
Set $S = \frac{B^2}{16}(a_1 + a_2)$, and define the symmetric matrix on $P$ by
$$
R_{\mathrm{inv}} = \frac{1}{\lambda_{Q_2}} (K^2)_{PP} + K_{P, P_1} \operatorname{diag}(w) K_{P, P_1}^T, \qquad
w_j = \begin{cases} -\lambda_{Q_2}^{-1}, & j \in P, \\ d_j^{-1} - \lambda_{Q_2}^{-1}, & j \in Q_1, \end{cases} \tag{18}
$$
where $((K^2)_{PP})_{i, j} = \langle K \psi_i, K \psi_j \rangle$ for the basis $\{\psi_i\}$ of $P$.

**Lemma 3.1 (Two-level Schur complement and rank-1 shift).** *Fix $t \ge 0$, $B \ge 0$, $\sigma \in \{+, -\}$, and $E > 0$. Suppose $S < \lambda_Q$ and $c_Q := (1 - \sqrt{S/\lambda_Q})^2 - E/\lambda_Q > 0$. Set $S_E = H_{PP} - E I_P - c_Q^{-1} R_{\mathrm{inv}}$.*
1. *If $S_E$ is strictly positive definite, then $\lambda_1^\sigma(t, B) > E$.*
2. *If there exist a vector $v_1 \in \mathbb{R}^{\dim P}$ and $C > 0$ such that $S_E + C v_1 v_1^T$ is strictly positive definite, then $\lambda_2^\sigma(t, B) > E$.*

*Proof.* For any $q \in Q \cap H^1_0(R_1)$, let $X = \sqrt{a_1}\lVert \partial_u q \rVert$, $Y = \sqrt{a_2}\lVert \partial_v q \rVert$, $U = \frac{B}{2}\sqrt{a_1}\lVert v q \rVert$, and $V = \frac{B}{2}\sqrt{a_2}\lVert u q \rVert$. Since $\lvert u \rvert, \lvert v \rvert \le 1/2$, we have $U^2 + V^2 \le S \lVert q \rVert^2 \le (S/\lambda_Q)(X^2 + Y^2)$ and $X^2 + Y^2 = \langle q, D_0 q \rangle \ge \lambda_Q \lVert q \rVert^2$. By Cauchy–Schwarz,
$$
\langle q, H q \rangle \ge X^2 + Y^2 + U^2 + V^2 - 2(XU + YV)
\ge \bigl(\sqrt{X^2 + Y^2} - \sqrt{U^2 + V^2}\bigr)^2
\ge \left(1 - \sqrt{\frac{S}{\lambda_Q}}\right)^2 \langle q, D_0 q \rangle.
$$
Since $E \lVert q \rVert^2 \le (E/\lambda_Q)\langle q, D_0 q \rangle$, it follows that $\langle q, (H - E) q \rangle \ge c_Q \lVert D_0^{1/2} q \rVert^2$.

Now let $f = p + q \in H^1_0 \cap \mathcal{H}_{\mathbb{R}, \sigma}$ with $p \in P$ and $q \in Q \cap H^1_0$. Since $D_0$ is diagonal in the sine basis and $p$ is a finite sine sum, $Kp \in \mathcal{H}_{\mathbb{R}, \sigma}$ and the cross term in the quadratic form of $H - E$ is $2\langle Kp, q \rangle = 2\langle D_0^{-1/2} Q K p, D_0^{1/2} q \rangle$. Completing the square yields
$$
\langle f, (H - E) f \rangle \ge \langle p, (H_{PP} - E I_P) p \rangle - c_Q^{-1} \lVert D_0^{-1/2} Q K p \rVert^2.
$$
By Parseval in $\mathcal{H}_{\mathbb{R}, \sigma}$ and $d_j \ge \lambda_{Q_2}$ for $j \in Q_2$,
$$
\lVert D_0^{-1/2} Q K p \rVert^2
\le \sum_{j \in Q_1} \frac{\langle \psi_j, Kp \rangle^2}{d_j} + \frac{1}{\lambda_{Q_2}} \left(\lVert Kp \rVert^2 - \sum_{j \in P_1} \langle \psi_j, Kp \rangle^2\right)
= \langle p, R_{\mathrm{inv}} p \rangle,
$$
so $\langle f, (H - E) f \rangle \ge \langle p, S_E p \rangle$ (and if $p = 0$, $\langle f, (H - E) f \rangle \ge c_Q \lambda_Q \lVert q \rVert^2$).

For (1), if $S_E > 0$, then $\langle f, (H - E) f \rangle > 0$ for every nonzero $f \in H^1_0 \cap \mathcal{H}_{\mathbb{R}, \sigma}$; evaluating at a ground-state eigenfunction gives $\lambda_1^\sigma(t, B) > E$. For (2), the subspace $\mathcal{W} = \{p + q : \langle p, v_1 \rangle = 0\}$ has codimension at most $1$ (no normalization of $v_1$ is needed). The two-dimensional span of two orthonormal eigenfunctions for $\lambda_1^\sigma, \lambda_2^\sigma$ meets $\mathcal{W}$ in a nonzero vector $f = p + q$, giving $\lambda_2^\sigma \lVert f \rVert^2 \ge \langle f, H f \rangle > E \lVert f \rVert^2$ (since $\langle p, S_E p \rangle = \langle p, (S_E + C v_1 v_1^T) p \rangle > 0$ when $p \neq 0$, and $c_Q \lambda_Q \lVert q \rVert^2 > 0$ when $p = 0$). $\square$

*Exact matrix entries (`sine_1d_arb`, `build_schur_arb`).* Since $p|_{\partial R_1} = 0$, $\langle K(f_r, f_i), K(g_r, g_i) \rangle$ has diagonal blocks $\langle W f, W g \rangle + \langle L f, L g \rangle$ and $(1, 2)$ block $\langle W f_r, L g_i \rangle - \langle L f_r, W g_i \rangle = \langle f_r, (WL + LW) g_i \rangle$. With $c = B^2/4$ and $a_1 a_2 = 1$,
$$
\langle L f, L g \rangle = B^2\bigl(a_1^2 \langle v\partial_u f, v\partial_u g \rangle + a_2^2 \langle u\partial_v f, u\partial_v g \rangle - \langle v\partial_u f, u\partial_v g \rangle - \langle u\partial_v f, v\partial_u g \rangle\bigr),
$$
where $-\langle e_i', u e_j \rangle = -\mathrm{XD}_{ji} = \mathrm{DX}_{ij}$ with $\mathrm{XD}_{ij} = \langle e_i, u e_j' \rangle$, and
$$
WL + LW = Bc\bigl(2 a_1^2 v^3 \partial_u - 2 a_2^2 u^3 \partial_v + v(u^2 \partial_u + \partial_u u^2) - u(v^2 \partial_v + \partial_v v^2)\bigr),
$$
where $\langle e_i, \partial_u(u^2 e_j) \rangle = -\langle e_j, u^2 e_i' \rangle$. All 1D integrals $C_p(k) = \int_{-1/2}^{1/2} u^p \cos(k\pi(u+1/2))\,du$ and $S_p(k) = \int_{-1/2}^{1/2} u^p \sin(k\pi(u+1/2))\,du$ ($0 \le p \le 4$) are computed in `arb` by the exact integration-by-parts recurrences $C_p(k) = -\frac{p}{k\pi} S_{p-1}(k)$ and $S_p(k) = \frac{(-1/2)^p - (-1)^k (1/2)^p}{k\pi} + \frac{p}{k\pi} C_{p-1}(k)$ for $k \neq 0$, and $C_p(0) = \frac{1}{(p+1)2^p}$ for even $p$, using $2\sin\alpha\sin\beta = \cos(\alpha-\beta) - \cos(\alpha+\beta)$ and $2\sin\alpha\cos\beta = \sin(\alpha+\beta) + \sin(\alpha-\beta)$.

*Blocked interval Cholesky (`is_spd_blocked_cholesky`).* Given a square interval matrix $A$, the routine checks that $A_{ij}$ overlaps $A_{ji}$ and replaces both by $A_{ij} \cup A_{ji}$, enclosing every real symmetric matrix $M_0 \in A$. Partitioning $M_0 = \begin{pmatrix} M_{11} & M_{12} \\ M_{12}^T & M_{22} \end{pmatrix}$ with block size $b \le 24$, it computes an interval lower-triangular factor $L$ of $M_{11}$ verifying every diagonal pivot satisfies $s > 0$ strictly (so $M_{11} = L_0 L_0^T > 0$ for some $L_0 \in L$), computes a certified enclosure $U$ of $L_0^{-1} M_{12}$ via `arb_mat.solve`, and replaces the trailing block by $M_{22} - U^T U$, which encloses the symmetric Schur complement $M_{22} - M_{12}^T M_{11}^{-1} M_{12}$. By induction and the Schur-complement criterion for positive definiteness, returning `True` certifies $M_0 > 0$.

In `verify_anchors`, 61 anchors $(B_*, t_0)$ from `certificate.json` are certified for $\mu_1^+(t_0, B_*) > \mu_{1,*}$ and $\mu_1^-(t_0, B_*) > \mu_{2,*}$, and 39 of them also for $\mu_2^+(t_0, B_*) > \mu_{3,*}$ (with shift $C = 2(\mu_{3,*} + 1)$ and dyadic vector $v_1$). On any box $t \in t_{\mathrm{iv}}$, $B \in B_{\mathrm{iv}}$, `best_mu_lo_iv` returns the maximum of the $B_* = 0$ bound of Lemma 2.4(1) and all applicable anchor-transfer bounds of Lemma 2.4(2) (choosing the single constant $\eta = \sup_{t \in t_{\mathrm{iv}}} \lvert t - t_0 \rvert$, provided $e^{2\eta} B_{\mathrm{lo}} \ge B_*$).

### 3.3. The $M(s_0)$ reduction near $t = 0$ and Temple's inequality

On $\mathcal{H}_{\mathbb{R}, +}$, let $(Rf)(u, v) = f(-v, u)$. For $f = f_r + i f_i \in \mathcal{H}_{\mathbb{R}, +}$, $f_r(-v, u) = f_r(v, u)$ is `ee` and $f_i(-v, u) = -f_i(v, u)$ is `oo`, so $R$ maps $\mathcal{H}_{\mathbb{R}, +}$ to itself; since $R^2 = J = I$ on $\mathcal{H}_{\mathbb{R}, +}$, $R$ is a self-adjoint unitary involution with orthogonal projections $P_\pm = \frac{1}{2}(I \pm R)$. By the calculation in Lemma 1.2, $R P_1^2 R = P_2^2$ and $R P_2^2 R = P_1^2$. Hence $H_0 := P_1^2 + P_2^2$ commutes with $R$, while $V := P_2^2 - P_1^2$ anticommutes with $R$. For $t \ge 0$ and $s = \tanh(2t) \in [0, 1)$, we have $a_1 = (1-s)/\sqrt{1-s^2}$ and $a_2 = (1+s)/\sqrt{1-s^2}$, so
$$
H(t, B) = \frac{1}{\sqrt{1 - s^2}} (H_0 + s V).
$$
For $s_0 \in (0, 1)$ and $E \in \mathbb{R}$, define the self-adjoint operator on $\mathcal{H}_{\mathbb{R}, +}$ (with form domain $H^1_0 \cap \mathcal{H}_{\mathbb{R}, +}$) by
$$
M_E(s_0) = H_0 + s_0 V + \frac{s_0^2}{2} E P_+ = (1 - s_0) P_1^2 + (1 + s_0) P_2^2 + \frac{s_0^2}{2} E P_+. \tag{19}
$$

**Lemma 3.2 (Uniform small-$t$ reduction).** *Fix $B \ge 0$, $s_0 \in (0, 1)$, and set $t_{s_0} = \frac{1}{2}\operatorname{artanh}(s_0)$. Let $\bar E_1 \ge E_0 := E(1, B)$.*
1. *$\lambda_2(M_{\bar E_1}(s_0)) \ge \sqrt{1 - s_0^2}\, \lambda_2^+(t_{s_0}, B)$.*
2. *If $\lambda_1(M_{\bar E_1}(s_0)) > \bar E_1$, then $\lambda_1^+(t, B) > E(1, B)$ for every $t \in (0, t_{s_0}]$.*

*Proof.* Note $E_0 \ge 2\pi^2 > 0$ by Lemma 2.4(3), so $\bar E_1 > 0$. Since $\frac{s_0^2}{2}\bar E_1 P_+ \ge 0$ and $H_0 + s_0 V = \sqrt{1 - s_0^2}\, H(t_{s_0}, B)$, (1) follows from min-max. For (2), since $I - \frac{s_0^2}{2} P_+ \ge (1 - \frac{s_0^2}{2}) I > 0$ and $\bar E_1 \ge E_0$,
$$
M_{E_0}(s_0) - E_0 I = \bigl(M_{\bar E_1}(s_0) - \bar E_1 I\bigr) + (\bar E_1 - E_0)\!\left(I - \frac{s_0^2}{2} P_+\right) \ge M_{\bar E_1}(s_0) - \bar E_1 I,
$$
so $\lambda_1(M_{E_0}(s_0)) > E_0$. Now let $t \in (0, t_{s_0}]$, $s = \tanh(2t) \in (0, s_0]$, $\theta = s/s_0 \in (0, 1]$, and let $0 \neq f = f_+ + f_- \in H^1_0 \cap \mathcal{H}_{\mathbb{R}, +}$ with $f_\pm = P_\pm f$. Set $g = \theta f_+ + f_- \neq 0$. Because $H_0$ is block-diagonal and $V$ is block-off-diagonal with respect to $P_\pm$, and because $\sqrt{1 - s^2} \le 1 - s^2/2 \le 1$ (squaring gives $1 - s^2 \le 1 - s^2 + s^4/4$), $E_0 > 0$, $H_0 \ge E_0 I$, and $1 - \theta^2 \ge 0$, we obtain (interpreting $\langle f_+, V f_- \rangle$ as the bounded quadratic form of $P_2^2 - P_1^2$ on $H^1_0$)
$$
\begin{aligned}
\langle f, (H_0 + sV - \sqrt{1 - s^2} E_0) f \rangle
&\ge \langle f_+, (H_0 - E_0) f_+ \rangle + \frac{s^2}{2} E_0 \lVert f_+ \rVert^2 + 2s \langle f_+, V f_- \rangle + \langle f_-, (H_0 - E_0) f_- \rangle \\
&\ge \theta^2 \langle f_+, (H_0 - E_0) f_+ \rangle + \frac{s_0^2}{2} E_0 \lVert \theta f_+ \rVert^2 + 2s_0 \langle \theta f_+, V f_- \rangle + \langle f_-, (H_0 - E_0) f_- \rangle \\
&= \langle g, (M_{E_0}(s_0) - E_0) g \rangle > 0.
\end{aligned}
$$
Evaluating at a ground-state eigenfunction of $H(t, B)|_{\mathcal{H}_{\mathbb{R}, +}}$ and dividing by $\sqrt{1 - s^2}$ yields $\lambda_1^+(t, B) > E_0$. $\square$

**Lemma 3.3 (Temple's inequality).** *Let $A$ be a self-adjoint operator on a Hilbert space with purely discrete spectrum $\lambda_1 \le \lambda_2 \le \cdots$. Let $0 \neq u \in \operatorname{dom}(A)$, set $\mu = \langle u, A u \rangle / \lVert u \rVert^2$ and $r^2 = \lVert (A - \mu) u \rVert^2 / \lVert u \rVert^2 = (\lVert A u \rVert^2 \lVert u \rVert^2 - \langle u, A u \rangle^2) / \lVert u \rVert^4$. If $\Lambda \le \lambda_2$ satisfies $\Lambda > \mu$, then $\lambda_1 \ge \mu - r^2 / (\Lambda - \mu)$.*

*Proof.* Normalize $\lVert u \rVert = 1$. Every eigenvalue $\lambda_k$ of $A$ satisfies either $\lambda_k = \lambda_1$ or $\lambda_k \ge \lambda_2 \ge \Lambda$, so $(\lambda_k - \lambda_1)(\lambda_k - \Lambda) \ge 0$. By the spectral theorem, $0 \le \langle (A - \lambda_1) u, (A - \Lambda) u \rangle = \lVert (A - \mu) u \rVert^2 + (\mu - \lambda_1)(\mu - \Lambda) = r^2 - (\mu - \lambda_1)(\Lambda - \mu)$. Dividing by $\Lambda - \mu > 0$ gives the claim. $\square$

### 3.4. Shen–Legendre polynomial trial families on $B \in [0, 130]$

For even $N \ge 2$ and $j \in \{0, \dots, N-1\}$, define the Shen–Legendre basis functions $b_j(u) = P_j(2u) - P_{j+2}(2u)$ on $[-1/2, 1/2]$, where $P_k$ is the $k$-th Legendre polynomial. Since $P_k(\pm 1) = (\pm 1)^k$, each $b_j$ is a polynomial of parity $(-1)^j$ vanishing at $\pm 1/2$, so every tensor-product combination $u = (u_r, u_i)$ (with $u_r$ built from even $j$, $u_i$ from odd $j$) lies in $C^\infty(\overline{R_1}) \cap H^1_0(R_1) \cap \mathcal{H}_{\mathbb{R}, +} \subset \operatorname{dom}(H(t, B)) = \operatorname{dom}(M_E(s_0))$. Using the orthonormal Legendre basis $q_k(u) = \sqrt{2k+1}\, P_k(2u)$ ($0 \le k \le N+3$) of polynomials of degree $\le N+3$ in $L^2(-1/2, 1/2)$, the identities
$$
b_j'(u) = -2(2j+3) P_{j+1}(2u), \qquad
-b_j''(u) = 4(2j+3) \sum_{\substack{\ell = j, j-2, \dots \\ \ell \ge 0}} (2\ell + 1) P_\ell(2u),
$$
and $(2k+1) x P_k(x) = (k+1) P_{k+1}(x) + k P_{k-1}(x)$ (with $u = x/2$) map $b_j, b_j', -b_j'', u b_j, u^2 b_j$ exactly into $\operatorname{span}\{q_0, \dots, q_{N+3}\}$ (since $\deg(u^2 b_j) \le N + 3$). Thus `shen_leg_maps` and `apply_shen_ops` represent $u$, the $B^0, B^1, B^2$ parts of $P_1^2 u$ and $P_2^2 u$, and $P_+ u$ (acting on the coefficient matrices $(I_r, I_i)$ as $(\frac{1}{2}(I_r + I_r^T), \frac{1}{2}(I_i - I_i^T))$) exactly in the orthonormal 2D Legendre basis, reducing all $L^2$ inner products and norms to Euclidean dot products with zero quadrature error.

The interval $[0, 130]$ is partitioned into 14 contiguous slabs $[B_a, B_b]$ (twelve of width $10$ covering $[0, 120]$, plus $[120, 125]$ and $[125, 130]$). Write $B = B_c + h_B \xi$ with $B_c = (B_a + B_b)/2$, $h_B = (B_b - B_a)/2$, $\xi \in [-1, 1]$. On each slab, `certificate.json` supplies:
1. A polynomial-in-$\xi$ trial vector $u_0(\xi)$ (`build_u0_polys`), giving exact polynomials $n_0(\xi) = \lVert u_0(\xi) \rVert^2$ and $m_0(\xi) = \langle u_0(\xi), (H_0 - B) u_0(\xi) \rangle$. Whenever $n_0(\xi) > 0$, $\bar\mu_0(B) := m_0(\xi)/n_0(\xi) \ge \mu(0, B)$ and $\bar E_1(B) := B + \bar\mu_0(B) \ge E(1, B)$.
2. A rational $s_0 \in (0, 1)$ and a polynomial-in-$\xi$ trial vector $u_s(\xi)$ (`verify_schur_slab`). Writing $M_{\bar E_1}(s_0) - B I = K_B + \alpha P_+$ with $K_B = (1 - s_0) P_1^2 + (1 + s_0) P_2^2 - B I + \frac{s_0^2}{2} B P_+$ and $\alpha = \frac{s_0^2}{2} \bar\mu_0(B)$, the five Gram polynomials $p_{UU}, p_{UP}, p_{UK}, p_{PK}, p_{KK}$ in $\xi$ (using $\lVert P_+ u_s \rVert^2 = \langle u_s, P_+ u_s \rangle$) yield the exact-cancellation polynomials
   $$
   (\mu_s - \bar\mu_0)\, p_{UU} n_0 = p_{UK} n_0 - m_0 \!\left(p_{UU} - \frac{s_0^2}{2} p_{UP}\right),
   $$
   $$
   r^2 p_{UU}^2 = (p_{KK} p_{UU} - p_{UK}^2) + 2\alpha (p_{PK} p_{UU} - p_{UK} p_{UP}) + \alpha^2 (p_{UP} p_{UU} - p_{UP}^2),
   $$
   where $\mu_s$ and $r^2$ are the Rayleigh quotient and squared residual of $M_{\bar E_1}(s_0) - B I$ at $u_s$. By Lemma 3.2(1), $\lambda_2(M_{\bar E_1}(s_0)) - B \ge \Lambda := \sqrt{1 - s_0^2}\,\mu_{3,\mathrm{lo}} - (1 - \sqrt{1 - s_0^2}) B$, where $\mu_{3,\mathrm{lo}} \le \mu_2^+(t_{s_0}, B)$ comes from `best_mu_lo_iv`. Adaptive bisection of $\xi \in [-1, 1]$ certifies $n_0 > 0$, $m_0 > 0$, $p_{UU} > 0$, $\Lambda - \mu_s > 0$, and $\mu_s - \bar\mu_0 > r^2 / (\Lambda - \mu_s)$ on every leaf. By Lemmas 3.3 and 3.2(2), $\lambda_1^+(t, B) > E(1, B)$ for all $t \in (0, t_{s_0}]$.
3. A sequence of intermediate boxes $a_2 = e^{2t} \in [a_{2,\mathrm{lo}}, a_{2,\mathrm{hi}}]$ (`t_boxes`, 52 total across the 14 slabs) starting at $a_{2,\mathrm{lo}} \le e^{2 t_{s_0}}$ and overlapping consecutively with exact rational checks in `run_part_b` up to $a_{2,\mathrm{done}}$. Writing $a_2 = a_c + a_h \tau$ ($\tau \in [-1, 1]$) and $Q = a_2(H(t, B) - B I) = P_1^2 + a_2^2 P_2^2 - a_2 B I$, a bivariate polynomial trial vector $u(\xi, \tau)$ produces exact Gram polynomials $p_{UU}, p_{UQ}, p_{QQ}$ in $(\xi, \tau)$, with $(\mu_t - \bar\mu_0) a_2 p_{UU} n_0 = p_{UQ} n_0 - a_2 p_{UU} m_0$ and $r^2 a_2^2 p_{UU}^2 = p_{QQ} p_{UU} - p_{UQ}^2$. Adaptive bisection of $[-1, 1]^2$ in `verify_tbox` certifies $n_0 > 0$, $p_{UU} > 0$, $\mu_{3,\mathrm{lo}} - \mu_t > 0$, and $\mu_t - \bar\mu_0 > r^2 / (\mu_{3,\mathrm{lo}} - \mu_t)$, proving $\lambda_1^+(t, B) > \bar E_1(B) \ge E(1, B)$ on the box by Lemma 3.3.

### 3.5. Odd sector and outer $t$ on $B \in [0, 130]$

Let $t_{\mathrm{done}} \le \frac{1}{2}\log a_{2,\mathrm{done}}$ (checked to lie in $(0, 13/20)$). In `verify_slab_outer_and_odd`, adaptive bisection on $(\xi, t)$ verifies for every leaf $[x_0, x_1] \times [y_0, y_1]$ of $[-1, 1] \times [0, 13/20]$ (odd sector, $\mu_1^-$) and of $[-1, 1] \times [t_{\mathrm{done}}, 13/20]$ (even sector, $\mu_1^+$) that either $\pi^2(e^{2y_0} + e^{-2y_0}) - B > \bar\mu_0(B)$ (using Lemma 2.4(3) and monotonicity of $\cosh(2t)$ for $t \ge 0$) or $\mu_{1,\mathrm{lo}}^\pm > \bar\mu_0(B)$ (from `best_mu_lo_iv`). For all $t \ge t_{\mathrm{cap}} = 13/20$, we have $\pi^2(e^{2t} + e^{-2t}) \ge \lambda_{0,\mathrm{cap}} := \pi^2(e^{13/10} + e^{-13/10})$ and, by (5), $m(t) < m_{\mathrm{cap}} := \frac{1}{8} e^{-13/10}$; adaptive bisection of $\xi \in [-1, 1]$ certifies that either $\lambda_{0,\mathrm{cap}} - B > \bar\mu_0(B)$ or $\lambda_{0,\mathrm{cap}} e^{-2B m_{\mathrm{cap}}} > \bar\mu_0(B)$, which implies $\mu(t, B) > \bar\mu_0(B) \ge \mu(0, B)$ for all $t \ge 13/20$ by Lemma 2.4(1),(3).

### 3.6. Large-$B$ outer regime: $B \ge 130$ and $t \ge 1/5$

In `verify_large_B_outer`, put $B_{\min} = 130$. Since $2 m_0 B_{\min} > 1$, the function $B \mapsto B^{-1} e^{2B m_0}$ is strictly increasing on $[B_{\min}, \infty)$, as is $1 - e^{-B/8}$. Thus (11) gives $Z_0(B) \ge Z_{0,\min} := \frac{2\pi}{B_{\min}} e^{2B_{\min} m_0}(1 - e^{-B_{\min}/8}) > 2$, and (12) gives
$$
\mu(0, B) \le C_0 B^2 e^{-2B m_0}, \qquad
C_0 := \frac{1}{\pi (1 - e^{-B_{\min}/8})(1 - 2/Z_{0,\min})}, \qquad \forall B \ge 130. \tag{20}
$$
Note that for any $\Delta m > 0$, $B \mapsto B^{-2} e^{\Delta m \cdot B}$ has logarithmic derivative $\Delta m - 2/B$, hence is strictly increasing on $[B_1, \infty)$ whenever $\Delta m \cdot B_1 > 2$. The routine certifies three subregions covering $[130, \infty) \times [1/5, \infty)$:
1. *$t \ge 1/2$, $B \ge 130$:* By (5), $m(t) < m_{\mathrm{cap}} = 1/(8e)$, and $\lambda_{0,\mathrm{cap}} = \pi^2(e + e^{-1})$. With $\Delta m = 2(m_0 - m_{\mathrm{cap}})$, it verifies $\Delta m \cdot 130 > 2$ and $\lambda_{0,\mathrm{cap}} e^{130 \Delta m} > C_0 \cdot 130^2$, so Lemma 2.4(1) yields $\mu(t, B) \ge \lambda_{0,\mathrm{cap}} e^{-2B m_{\mathrm{cap}}} > C_0 B^2 e^{-2B m_0} \ge \mu(0, B)$.
2. *$t \in [1/5, 1/2]$, $B \ge 1000$:* Partitioning $[1/5, 1/2]$ into 60 equal segments $[y_0, y_1]$, with $m_t \ge \sup_{[y_0, y_1]} m$ and $\Delta m_i = 2(m_0 - m_t)$, it verifies $1000 \Delta m_i > 2$ and $\pi^2(e^{2y_0} + e^{-2y_0}) e^{1000 \Delta m_i} > C_0 \cdot 1000^2$, giving $\mu(t, B) > \mu(0, B)$.
3. *$t \in [1/5, 1/2]$, $B \in [130, 1000]$:* For each sector $\pm$, adaptive bisection verifies on every leaf $[b_0, b_1] \times [y_0, y_1]$ that either $\Delta m_i > 0$ and $\pi^2(e^{2y_0} + e^{-2y_0}) e^{\Delta m_i b_0} > C_0 b_1^2$, or some verified anchor $(B_*, t_0, \mu_*^\pm)$ with $\eta = \sup_{t \in [y_0, y_1]} \lvert t - t_0 \rvert$, $e^{2\eta} b_0 \ge B_*$, and $\bar m_* \ge m(t_0)$ satisfies
   $$
   \mu_*^\pm \exp\!\bigl(-2\eta + 2 B_* \bar m_* + 2(m_0 - e^{2\eta}\bar m_*) B\bigr) > C_0 b_1^2 \qquad \forall B \in [b_0, b_1].
   $$
   Because $e^{2\eta} B - B_* \ge 0$, replacing $m(t_0)$ by $\bar m_*$ in Lemma 2.4(2) decreases the lower bound, so multiplying by $e^{-2B m_0}$ yields $\mu_1^\pm(t, B) > C_0 B^2 e^{-2B m_0} \ge \mu(0, B)$.

---

## 4. Conformal pullback and torsion-function estimates (Module A1)

### 4.1. Schwarz–Christoffel map and conformal pullback

For $\delta \in (-\pi/4, \pi/4)$, set $s = \sin(2\delta) \in (-1, 1)$ and $\theta_\pm = \pm(\pi/4 - \delta)$, so that $1 - 2s\zeta^2 + \zeta^4 = (1 - \zeta^2 e^{-2i\theta_+})(1 - \zeta^2 e^{-2i\theta_-})$. With the principal branch of the square root (equal to $1$ at $\zeta = 0$), define
$$
\Phi_\delta(\zeta) = c(\delta) \int_0^\zeta \frac{d\xi}{\sqrt{1 - 2s\xi^2 + \xi^4}}, \qquad \zeta \in \mathbb{D} = \{\lvert \zeta \rvert < 1\}. \tag{21}
$$
Let $b_k = 2^{-2k}\binom{2k}{k} = (-1)^k \binom{-1/2}{k}$ ($k \ge 0$), and $I(s) = \int_0^1 (1 - 2sx^2 + x^4)^{-1/2}\,dx$. Substituting $x = \tan(\vartheta/2)$ ($\vartheta \in [0, \pi/2]$) gives $1 - 2sx^2 + x^4 = (1+x^2)^2 - 2(1+s)x^2 = \sec^4(\vartheta/2)(1 - \frac{1+s}{2}\sin^2\vartheta)$ and $dx = \frac{1}{2}\sec^2(\vartheta/2)\,d\vartheta$, hence
$$
I(s) = \frac{1}{2} \int_0^{\pi/2} \left(1 - \frac{1+s}{2}\sin^2\vartheta\right)^{-1/2} d\vartheta
= \frac{\pi}{4} \sum_{k=0}^\infty b_k^2 \left(\frac{1+s}{2}\right)^k, \tag{22}
$$
using $\frac{2}{\pi}\int_0^{\pi/2} \sin^{2k}\vartheta\,d\vartheta = b_k$. By the Schwarz–Christoffel formula, $\Phi_\delta$ maps $\mathbb{D}$ biholomorphically onto $R_{a(\delta)}$ (extending continuously to $\overline{\mathbb{D}}$, sending the four points $\pm e^{i\theta_+}, \pm e^{i\theta_-}$ to the four corners of $R_{a(\delta)}$, and $1 \mapsto c(\delta) I(s) = a/2$, $i \mapsto i c(\delta) I(-s) = i/(2a)$) when we set
$$
c(\delta)^2 = \frac{1}{4 I(s) I(-s)}, \qquad a(\delta)^2 = \frac{I(s)}{I(-s)}, \qquad t(\delta) = \frac{1}{2}\log a(\delta)^2, \qquad
q(\delta) = \frac{1}{2\cos 2\delta}, \qquad A(\delta) = c(\delta)^2 q(\delta). \tag{23}
$$
Because $I$ is smooth and strictly increasing on $(-1, 1)$, $\delta \mapsto t(\delta)$ is an odd, smooth, strictly increasing bijection of $(-\pi/4, \pi/4)$ onto $\mathbb{R}$ (and $c^2, q, A$ are even). We have $\Phi_\delta(-\zeta) = -\Phi_\delta(\zeta)$, $\Phi_\delta(\bar\zeta) = \overline{\Phi_\delta(\zeta)}$, $\Phi_{-\delta}(\zeta) = -i\Phi_\delta(i\zeta)$, and $\Phi_0(i\zeta) = i\Phi_0(\zeta)$. Write $c_0 = c(0)$, $\kappa = c_0^2/(2\pi)$, $c_{\mathrm{cor}} = c_0^2(\frac{3}{2\pi} - \frac{1}{4})$, and $c_{\mathrm{bd}} = c_0^2/\pi$. Note the area identity at $\delta = 0$: since $(1 + \zeta^4)^{-1/2} = \sum_{k \ge 0} b_k (-\zeta^4)^k$,
$$
1 = \lvert R_1 \rvert = \int_{\mathbb{D}} \lvert \Phi_0'(\zeta) \rvert^2 \, dA = \pi c_0^2 \sum_{k=0}^\infty \frac{b_k^2}{4k + 1}
\implies c_0^2 \sum_{k=0}^\infty \frac{b_k^2}{4k + 1} = \frac{1}{\pi}. \tag{24}
$$
Using second-order interval jets `Jet2` (tracking $(f, f', f'')$ in $\delta$) and the geometric tail $0 < b_k^2 \le 1$ in (22) (`ellip_I_jet`, `sc_jet`), `verify_a1_sc` certifies:
- $t(21/50) > 1/5$ (strict overlap with Section 3.6);
- $-\frac{d^2}{d\delta^2} m(t(\delta)) > c_m := \frac{705}{10000}$ for all $\delta \in [0, 21/50]$ (via adaptive bisection of 42 subintervals). Since $\delta \mapsto m(t(\delta))$ is even, $m'(0) = 0$ and Taylor's theorem gives
  $$
  2\bigl(m_0 - m(t(\delta))\bigr) \ge c_m \delta^2 \qquad \forall \delta \in [-21/50, 21/50]; \tag{25}
  $$
- $(c^2)''(\delta) < 0$ and $A''(\delta) > 0$ on $[0, 4/25]$ (80 subintervals), together with uniform bounds on $c^2, (c^2)'', A, A'', q, q''$.

Because $\Phi_\delta$ is a biholomorphism, $v \mapsto f = v \circ \Phi_\delta$ maps $C_c^\infty(R_{a(\delta)})$ onto $C_c^\infty(\mathbb{D})$ and preserves the Dirichlet integral $\int_{\mathbb{D}} \lvert \nabla f \rvert^2 \, dA = \int_{R_a} \lvert \nabla v \rvert^2 \, dx \, dy$, hence extends to an isomorphism $H^1_0(R_{a(\delta)}) \to H^1_0(\mathbb{D})$ preserving parity (and $C_4$-invariance at $\delta = 0$). Writing $\tilde\phi_\delta = \phi_{a(\delta)} \circ \Phi_\delta$, $w_\delta = e^{-2B\tilde\phi_\delta}$, and $\rho_\delta = \lvert \Phi_\delta' \rvert^2 e^{2B\tilde\phi_\delta}$, the chain rule $\partial_{\bar\zeta} f = ((\partial_{\bar z} v)\circ\Phi_\delta)\overline{\Phi_\delta'}$ and Lemma 2.2 give, for $f \in H^1_0(\mathbb{D})$,
$$
N_\delta(f) := 4 \int_{\mathbb{D}} \lvert \partial_{\bar\zeta} f \rvert^2 w_\delta^{-1} \, dA, \qquad
D_\delta(f) := \int_{\mathbb{D}} \lvert f \rvert^2 \rho_\delta \, dA, \qquad
\mu_1^\pm(t(\delta), B) = \inf_{0 \neq f \in H^1_{0,\pm}(\mathbb{D})} \frac{N_\delta(f)}{D_\delta(f)}. \tag{26}
$$
Moreover, $\tilde\phi_\delta \in C(\overline{\mathbb{D}}) \cap C^\infty(\mathbb{D})$ satisfies $\tilde\phi_\delta|_{\partial\mathbb{D}} = 0$ and
$$
-\Delta \tilde\phi_\delta(\zeta) = \lvert \Phi_\delta'(\zeta) \rvert^2 = \frac{c(\delta)^2}{d_+ d_-}, \qquad
d_\pm(\zeta) = \lvert 1 - \zeta^2 e^{-2i\theta_\pm} \rvert = \sqrt{(1 - r^2)^2 + 4 r^2 \sin^2(\theta - \theta_\pm)},
$$
for $\zeta = r e^{i\theta} = e^{-t + i\theta}$ (from now on in Sections 4–8, $t = -\log r \in (0, \infty)$ denotes the radial coordinate on $\mathbb{D}$, while the rectangle parameter is written $t(\delta)$). Note that $\tilde\phi_{-\delta}(r e^{i\theta}) = \tilde\phi_\delta(r e^{i(\theta + \pi/2)})$, and $\tilde\phi_\delta$ is even in $\theta$ and $\pi$-periodic in $\theta$. At $\delta = 0$, we set $\alpha = 4\theta - \pi$, so $-\zeta^4 = r^4 e^{i\alpha}$, and write $\tilde\phi_0(r, \alpha)$ (even and $2\pi$-periodic in $\alpha$, with the four corners at $\alpha \equiv 0 \pmod{2\pi}$).

### 4.2. Wallis bounds and the double-integration-by-parts lemma

**Lemma 4.1 (Wallis inequalities and $F_2$ bound).** *Let $b_k = 2^{-2k}\binom{2k}{k}$.*
1. *For all $k \ge 0$, $\frac{1}{\pi(k+1)} < \frac{1}{\pi(k+1/2)} < b_k^2 < \frac{1}{\pi(k+1/4)}$. For all $k \ge 1$, $b_k^2 > \frac{1}{\pi(k + 1/4 + 1/(32k))}$, and hence $0 < 1 - b_k \sqrt{\pi(k + 1/4)} < \frac{1}{64 k^2}$.*
2. *Define the signed Radon measure $d\mu(x) = \sum_{k=0}^\infty b_k \delta_{k+1/4}(x) - \pi^{-1/2} x^{-1/2}\,dx$ on $[0, \infty)$, $F_1(x) = \mu([0, x])$, and $F_2(x) = \int_0^x F_1(y)\,dy$. Then $\lvert F_2(x) \rvert \le \frac{1}{4\sqrt{\pi x}}$ for all $x > 0$.*
3. *For every integer $m \ge 1$ and every $g \in C^2([0, \infty))$ satisfying $0 \le g(x) \le (x+m)^{-5/2}$, $\lvert g'(x) \rvert = O(x^{-7/2})$, and $\lvert g''(x) \rvert \le \frac{35}{4}(x+m)^{-9/2}$,*
   $$
   \left\lvert \sum_{k=0}^\infty b_k g(k + \tfrac{1}{4}) - \frac{1}{\sqrt{\pi}} \int_0^\infty x^{-1/2} g(x)\,dx \right\rvert \le \frac{2}{\sqrt{\pi}\, m^4}, \qquad
   \sum_{k=0}^\infty b_k g(k + \tfrac{1}{4}) \le \frac{7}{3\sqrt{\pi}\, m^2}. \tag{27}
   $$

*Proof.* (1) By Wallis's product, $\lim_{k\to\infty} \pi k b_k^2 = 1$. Using $b_{k+1}/b_k = (2k+1)/(2k+2)$:
- $u_k := b_k^2(k + 1/4)$ is strictly increasing because $(2k+1)^2(4k+5) - (2k+2)^2(4k+1) = 1 > 0$, so $u_k < \lim u_n = 1/\pi$.
- $v_k := b_k^2(k + 1/2)$ is strictly decreasing because $(2k+2)^2(2k+1) - (2k+1)^2(2k+3) = (2k+1) > 0$, so $v_k > 1/\pi$.
- For $k \ge 1$, $w_k := b_k^2(k + 1/4 + 1/(32k))$ is strictly decreasing because $(k+1)(2k+2)^2(32k^2+8k+1) - k(2k+1)^2(32(k+1)^2+8(k+1)+1) = 3k + 4 > 0$ (verified at $k = 0, \dots, 5$ in `verify_wallis_and_rm_constants`), so $w_k > 1/\pi$. Thus $b_k \sqrt{\pi(k+1/4)} > (1 + \frac{1}{32k(k+1/4)})^{-1/2} > 1 - \frac{1}{64k(k+1/4)} > 1 - \frac{1}{64k^2}$, using $(1+y)^{-1/2} > 1 - y/2$ for $y > 0$.

(2) By induction on $K \ge 1$ (using $(2K+1) b_K = 2(K+1) b_{K+1}$), $S_K := \sum_{k=0}^{K-1} b_k = 2K b_K$ and $\sum_{k=0}^{K-1} (k + 1/4) b_k = \frac{K(4K-1)}{6} b_K = \frac{1}{3}(K - 1/4) S_K$ (step: $\frac{K(4K-1)}{6} + K + \frac{1}{4} = \frac{(2K+1)(4K+3)}{12}$). Let $E_K = F_1(K - 1/4) = 2K b_K - \frac{2}{\sqrt{\pi}}\sqrt{K - 1/4}$. By (1), since $K^2 - (K - 1/4)(K + 1/4 + \frac{1}{32K}) = \frac{1}{32} + \frac{1}{128K} > 0$, we have $E_K > 0$; and since $\frac{K}{\sqrt{K+1/4}} = \sqrt{K - 1/4 + \frac{1}{16(K+1/4)}}$ and $\sqrt{A + \varepsilon} - \sqrt{A} \le \frac{\varepsilon}{2\sqrt{A}}$,
$$
0 < E_K < \frac{1}{16\sqrt{\pi}(K + 1/4)\sqrt{K - 1/4}} < \frac{1}{16\sqrt{\pi}\, K^{3/2}},
$$
where the last step uses $(1 + \frac{1}{4K})^2(1 - \frac{1}{4K}) = 1 + \frac{16K^2 - 4K - 1}{64K^3} > 1$ for $K \ge 1$. By Fubini, $F_2(x) = x F_1(x) - \int_{[0, x]} y\,d\mu(y)$, so $F_2(K - 1/4) = \frac{2}{3}(K - 1/4) E_K \in (0, \frac{1}{24\sqrt{\pi K}})$. Now check four intervals:
- On $(0, 1/4]$: $F_2(x) = -\frac{4}{3\sqrt{\pi}} x^{3/2}$, so $\lvert F_2(x) \rvert \sqrt{\pi x} = \frac{4}{3} x^2 \le \frac{1}{12} < \frac{1}{4}$.
- On $[1/4, 3/4]$: $F_1(x) = 1 - \frac{2}{\sqrt{\pi}} x^{1/2}$ decreases to $E_1 > 0$, so $F_2$ increases from $-\frac{1}{6\sqrt{\pi}}$ to $F_2(3/4) < \frac{1}{24\sqrt{\pi}}$; hence $\lvert F_2(x) \rvert \sqrt{\pi x} \le \frac{1}{6}\sqrt{3/4} = \sqrt{3/144} < \frac{1}{4}$.
- On $[K - 1/4, K + 1/4]$ ($K \ge 1$): $F_1$ decreases on $[K - 1/4, K + 1/4)$ from $E_K$, so $F_2$ is concave and $F_2(x) \le F_2(K - 1/4) + \frac{1}{2} E_K = \frac{2K+1}{3} E_K \le K E_K < \frac{1}{16\sqrt{\pi K}}$, giving $F_2(x)\sqrt{\pi x} < \frac{1}{16}\sqrt{5/4} < \frac{1}{4}$. From below, by concavity and $F_2(K - 1/4) > 0$, $F_2(x) \ge \min(0, F_2(K + 1/4))$, and $F_2(K + 1/4) = F_2(K - 1/4) + \frac{1}{2} E_K - \frac{1}{\sqrt{\pi}}\int_{K-1/4}^{K+1/4} (K + 1/4 - y) y^{-1/2}\,dy > -\frac{1}{8\sqrt{\pi(K - 1/4)}}$.
- On $[K + 1/4, K + 3/4]$ ($K \ge 1$): $F_1$ decreases to $E_{K+1} > 0$, so $F_2$ increases from $F_2(K + 1/4)$ to $F_2(K + 3/4) < \frac{1}{24\sqrt{\pi(K+1)}}$. Thus $F_2(x)\sqrt{\pi x} < \frac{1}{24} < \frac{1}{4}$ when $F_2(x) \ge 0$, and on all of $[K - 1/4, K + 3/4]$, when $F_2(x) < 0$ we have $\lvert F_2(x) \rvert \sqrt{\pi x} \le \frac{1}{8}\sqrt{\frac{K+3/4}{K-1/4}} \le \frac{1}{8}\sqrt{\frac{7}{3}} = \sqrt{\frac{7}{192}} < \frac{1}{4}$.

(3) Integrating by parts twice on $[0, R]$ with $R = K - 1/4$ (using $F_1(0) = F_2(0) = 0$) gives $\int_{[0, R]} g\,d\mu = F_1(R) g(R) - F_2(R) g'(R) + \int_0^R F_2(x) g''(x)\,dx$. Letting $K \to \infty$, the boundary terms vanish, and (2) gives $\lvert \int_0^\infty F_2 g'' \rvert \le \frac{35}{16\sqrt{\pi}} \int_0^\infty x^{-1/2}(x+m)^{-9/2}\,dx = \frac{35}{16\sqrt{\pi}} B(\frac{1}{2}, 4) m^{-4} = \frac{2}{\sqrt{\pi} m^4}$ since $B(\frac{1}{2}, 4) = \frac{32}{35}$. (Here and below, substituting $x = m\tan^2\vartheta$ gives $B(\frac{1}{2}, n) = 2\int_0^{\pi/2} \cos^{2n-1}\vartheta\,d\vartheta = \frac{2^{2n-1}((n-1)!)^2}{(2n-1)!}$, namely $2, \frac{4}{3}, \frac{16}{15}, \frac{32}{35}$ for $n = 1, 2, 3, 4$.) For the second bound in (27), $b_k g(k+1/4) \le \pi^{-1/2}(k+1/4)^{-1/2}(k+m+1/4)^{-5/2}$ is bounded for $k \ge 1$ by $\pi^{-1/2}\int_{k-3/4}^{k+1/4} x^{-1/2}(x+m)^{-5/2}\,dx$; for $k = 0$, since $b_0 = 1 < 2/\sqrt{\pi}$ and $\int_0^{1/4} x^{-1/2}\,dx = 1$, $b_0(m+1/4)^{-5/2} \le \pi^{-1/2}\int_0^{1/4} x^{-1/2}(x+m)^{-5/2}\,dx + \pi^{-1/2} m^{-2}$. Summing gives $\pi^{-1/2}(B(\frac{1}{2}, 2) + 1) m^{-2} = \frac{7}{3\sqrt{\pi} m^2}$. $\square$

We also record the elementary exponential-integral bound (Gautschi): for all $a > 0$, $E_1(a) := \int_a^\infty x^{-1} e^{-x}\,dx < e^{-a}\log(1 + 1/a)$. Indeed, $h(a) = e^{-a}\log(1+1/a) - E_1(a)$ vanishes at $\infty$ and has $h'(a) = -e^{-a}(\log(1+1/a) - \frac{1}{a+1}) < 0$ because $\log(1+1/a) = \int_a^{a+1} x^{-1}\,dx > \frac{1}{a+1}$. Consequently, for any $c > 0$ and integer $M \ge 1$, $\sum_{m > M} m^{-1} e^{-cm} \le \int_M^\infty x^{-1} e^{-cx}\,dx = E_1(cM) \le e^{-cM}\log(1 + \frac{1}{cM})$, and $\sum_{m \ge 1} m^{-1} e^{-cm} \le e^{-c}(1 + \log(1 + 1/c))$.

### 4.3. The exact two-corner potential $U$ and angular monotonicity

Let $U \in C(\overline{\mathbb{D}}) \cap C^\infty(\mathbb{D})$ solve $-\Delta U(w) = \frac{\lvert w \rvert^2}{\lvert 1 - w^2 \rvert}$ on $\mathbb{D}$ with $U|_{\partial\mathbb{D}} = 0$.

**Lemma 4.2 (Closed form and properties of $U$).**
1. *For all $w \in \mathbb{D}$ (with the removable singularity at $w = 0$ filled by $U(0) = \frac{1}{\pi} - \frac{1}{4}$),*
   $$
   U(w) = \frac{1}{4}\left[\frac{2}{\pi}\operatorname{Re}\!\left(\frac{1 - w^2}{w}\log\frac{1 + w}{1 - w}\right) - \lvert 1 - w^2 \rvert\right]. \tag{28}
   $$
2. *For $w = e^{-t + i\psi}$ with $t > 0$ and $\psi \in [0, \pi/2]$, set $\rho = \sqrt{\sinh^2 t + \sin^2\psi}$, $u = \sin\psi / \sinh t = \tan\beta$ ($\beta \in [0, \pi/2)$), $L = \log\frac{\cosh t + \cos\psi}{\rho}$, $S(\beta) = \frac{1}{2\cos\beta} - \frac{\beta}{\pi}\tan\beta = \frac{1}{2(\sqrt{1+u^2}+u)} + \frac{u}{\pi}\arctan(1/u)$, and $\operatorname{asym}(u) = \frac{\sin\beta}{2} - \frac{\beta}{\pi}$. Then*
   $$
   U(e^{-t + i\psi}) = \sinh t \left(\frac{\cos\psi}{\pi} L + \frac{\sin\psi}{\pi}\beta - e^{-t} S(\beta)\right), \tag{29}
   $$
   $$
   \partial_\psi U = -e^{-t}\cos\psi\,\operatorname{asym}(u) + \frac{\sinh t}{\pi}(\beta\cos\psi - L\sin\psi), \qquad
   -(\partial_\psi^2 U + U) = \frac{\sinh t \cosh t}{\rho^2}\left(\frac{1 + e^{-2t}}{4}\cos\beta - \frac{1}{\pi}\right). \tag{30}
   $$
3. *For all $t > 0$ and $\psi \in [0, \pi/2]$: $\beta\cos\psi - L\sin\psi \ge 0$; $0 \le \operatorname{asym}(u) \le c_{uxx}/2$ where $\beta_0 = \arccos(2/\pi)$ and $c_{uxx} = \sin\beta_0 - 2\beta_0/\pi$; $\sqrt{1 + u^2}\,\operatorname{asym}(u) \le 1/\pi$; and $S(\beta)$ is strictly decreasing on $[0, \pi/2]$ from $1/2$ to $1/\pi$, with $0 \le S(\beta) - 1/\pi \le \frac{1}{2(\sqrt{1+u^2}+u)} \le \frac{1}{4u}$.*
4. *For all $t > 0$, the circular mean satisfies $\hat U_0(e^{-t}) := \frac{1}{2\pi}\int_0^{2\pi} U(e^{-t+i\psi})\,d\psi \le t/\pi$.*
5. *Let $U_4(t, \alpha) = \frac{1}{4} U(e^{-2t + i\alpha/2})$ (so $-\Delta_\zeta U_4 = \frac{r^6}{\lvert 1 + \zeta^4 \rvert}$). Then for all $t > 0$, $\int_0^\pi \lvert \partial_\alpha^2 (c_0^2 U_4(t, \alpha)) \rvert \, d\alpha \le \frac{c_0^2}{16} + \frac{t}{8}$ (`verify_u4_part_constant`).*

*Proof.* (1) The function $\frac{1-w^2}{w}\log\frac{1+w}{1-w}$ is holomorphic on $\mathbb{D}$ (since $\log\frac{1+w}{1-w} = 2w + \frac{2}{3}w^3 + \cdots$), so its real part is harmonic. Since $h(w) = (1 - w^2)^{1/2}$ is holomorphic and nonvanishing on $\mathbb{D}$, $\Delta \lvert h \rvert = 4\partial_w\partial_{\bar w}(h^{1/2}\bar h^{1/2}) = \lvert h' \rvert^2 / \lvert h \rvert = \lvert w \rvert^2 / \lvert 1 - w^2 \rvert$, so $-\Delta(-\frac{1}{4}\lvert 1 - w^2 \rvert) = \lvert w \rvert^2 / \lvert 1 - w^2 \rvert$. As $w \to e^{i\psi}$ with $\psi \in (0, \pi)$, $\frac{1-w^2}{w} \to -2i\sin\psi$ and $\log\frac{1+w}{1-w} \to \log\cot(\psi/2) + i\frac{\pi}{2}$, so $\frac{2}{\pi}\operatorname{Re}(\cdots) \to 2\sin\psi = \lvert 1 - e^{2i\psi} \rvert$; as $w \to \pm 1$, $(1-w^2)\log\frac{1+w}{1-w} \to 0$. By symmetry $U(\bar w) = U(w)$ and uniqueness (maximum principle), (28) holds.

(2) For $w = e^{-t+i\psi}$, $\frac{1-w^2}{w} = 2\sinh(t - i\psi) = 2(\sinh t\cos\psi - i\cosh t\sin\psi)$, $\lvert 1 - w^2 \rvert = 2 e^{-t}\rho$, and $\frac{1+w}{1-w} = \frac{\cosh((t-i\psi)/2)}{\sinh((t-i\psi)/2)} = \frac{\sinh t + i\sin\psi}{\cosh t - \cos\psi}$. Since $\cosh^2 t - \cos^2\psi = \sinh^2 t + \sin^2\psi = \rho^2$, we have $\lvert \frac{1+w}{1-w} \rvert = \frac{\rho}{\cosh t - \cos\psi} = \frac{\cosh t + \cos\psi}{\rho} = e^L$ and $\arg\frac{1+w}{1-w} = \arctan(\frac{\sin\psi}{\sinh t}) = \beta$. Substituting into (28) and writing $\cosh t = \sinh t + e^{-t}$ and $\rho = \sinh t / \cos\beta$, $\sin\psi = \sinh t \tan\beta$ gives (29). Note $S(\beta) = \frac{1 - \sin\beta}{2\cos\beta} + \frac{\pi/2 - \beta}{\pi}\tan\beta = \frac{1}{2(\sqrt{1+u^2}+u)} + \frac{u}{\pi}\arctan(1/u)$. Direct differentiation of $L$ and $\beta$ gives $\partial_\psi L = -\frac{\sin\psi\cosh t}{\rho^2}$, $\partial_\psi\beta = \frac{\sinh t\cos\psi}{\rho^2}$, and $\partial_\psi \rho = \frac{\sin\psi\cos\psi}{\rho}$. From $U = \frac{1}{\pi}(\sinh t\cos\psi\, L + \cosh t\sin\psi\,\beta) - \frac{1}{2}e^{-t}\rho$:
$$
\sinh t\cos\psi\,\partial_\psi L + \cosh t\sin\psi\,\partial_\psi\beta = \frac{-\sinh t\cosh t\sin\psi\cos\psi + \cosh t\sinh t\sin\psi\cos\psi}{\rho^2} = 0,
$$
so $\partial_\psi U = \frac{1}{\pi}(-\sinh t\sin\psi\, L + \cosh t\cos\psi\,\beta) - \frac{1}{2}e^{-t}\cos\psi\sin\beta$; writing $\cosh t = \sinh t + e^{-t}$ gives the first identity in (30). Differentiating once more and adding $U$ gives
$$
\partial_\psi^2 U + U = \frac{1}{\pi}(-\sinh t\sin\psi\,\partial_\psi L + \cosh t\cos\psi\,\partial_\psi\beta) - \frac{e^{-t}}{2}(\partial_\psi^2\rho + \rho)
= \frac{\sinh t\cosh t}{\pi\rho^2} - \frac{e^{-t}}{2}\frac{\sinh^2 t\cosh^2 t}{\rho^3},
$$
since $\partial_\psi^2\rho + \rho = \frac{(\cos^2\psi - \sin^2\psi)\rho^2 - \sin^2\psi\cos^2\psi + \rho^4}{\rho^3} = \frac{\sinh^2 t(1 + \sinh^2 t)}{\rho^3} = \frac{\sinh^2 t\cosh^2 t}{\rho^3}$. Using $e^{-t}\cosh t = \frac{1 + e^{-2t}}{2}$ and $\frac{\sinh t}{\rho} = \cos\beta$ gives the second identity in (30).

(3) Since $\partial_t\beta = -\frac{\sin\psi\cosh t}{\rho^2}$ and $\partial_t L = -\frac{\sinh t\cos\psi}{\rho^2}$, we have $\partial_t(\beta\cos\psi - L\sin\psi) = -\frac{\sin\psi\cos\psi\, e^{-t}}{\rho^2} \le 0$; as $t \to \infty$, $\beta, L \to 0$, so $\beta\cos\psi - L\sin\psi \ge 0$. Next, $\beta \mapsto \frac{\sin\beta}{2} - \frac{\beta}{\pi}$ is concave on $[0, \pi/2]$, vanishes at $0$ and $\pi/2$, and attains its unique maximum $c_{uxx}/2$ at $\cos\beta_0 = 2/\pi$. Setting $\gamma = \pi/2 - \beta \in (0, \pi/2]$, $\sqrt{1+u^2}\,\operatorname{asym}(u) = \frac{1}{\sin\gamma}(\frac{\gamma}{\pi} - \sin^2\frac{\gamma}{2}) \le \frac{1}{\pi}$ is equivalent to $\gamma - \sin\gamma \le \pi\sin^2(\gamma/2)$, which holds since $\gamma - \sin\gamma \le \frac{\gamma^3}{6} \le \frac{\pi}{12}\gamma^2 < \frac{2}{\pi}\gamma^2 \le \pi\sin^2(\gamma/2)$ (using $\pi^2 < 24$ and $\sin x \ge 2x/\pi$ on $[0, \pi/2]$). For $S$, $S'(\beta) = \frac{q(\beta)}{\pi\cos^2\beta}$ with $q(\beta) = \frac{\pi}{2}\sin\beta - \beta - \frac{1}{2}\sin 2\beta$; we have $q(0) = q(\pi/2) = 0$ and $q'(\beta) = \cos\beta(\frac{\pi}{2} - 2\cos\beta)$, which changes sign once from negative to positive on $(0, \pi/2)$, so $q < 0$ on $(0, \pi/2)$ and $S$ is strictly decreasing from $S(0) = 1/2$ to $S(\pi/2) = 1/\pi$. Since $u\arctan(1/u) < 1$, $S(\beta) - 1/\pi \le \frac{1}{2(\sqrt{1+u^2}+u)} \le \frac{1}{4u}$.

(4) First compute $\sum_{k=0}^\infty \frac{b_k^2}{k+1} = \frac{4}{\pi}\int_0^1 \frac{1}{2} K(m)\,dm = \frac{2}{\pi}\int_0^{\pi/2}\int_0^1 (1 - m\sin^2\vartheta)^{-1/2}\,dm\,d\vartheta = \frac{4}{\pi}\int_0^{\pi/2} \frac{1 - \cos\vartheta}{\sin^2\vartheta}\,d\vartheta = \frac{4}{\pi}[\tan(\vartheta/2)]_0^{\pi/2} = \frac{4}{\pi}$. Expanding $\lvert w \rvert^2 \lvert 1 - w^2 \rvert^{-1} = r^2 \lvert \sum_{k \ge 0} b_k w^{2k} \rvert^2$ and solving $-\Delta u = r^{4k+2}$ with $u(1) = 0$ (namely $u = \frac{1 - r^{4k+4}}{(4k+4)^2}$) gives $\hat U_0(e^{-t}) = \frac{1}{16}\sum_{k=0}^\infty \frac{b_k^2}{(k+1)^2}(1 - e^{-4(k+1)t}) \le \frac{t}{4}\sum_{k=0}^\infty \frac{b_k^2}{k+1} = \frac{t}{\pi}$.

(5) Put $s = 2t$ and $\psi = \alpha/2$. Since $\partial_\alpha U_4$ vanishes at $\alpha = 0, \pi$, $\int_0^\pi \partial_\alpha^2 U_4\,d\alpha = 0$, so $\int_0^\pi \lvert \partial_\alpha^2 U_4 \rvert\,d\alpha = 2\int_0^\pi (-\partial_\alpha^2 U_4)_+\,d\alpha = \frac{1}{4}\int_0^{\pi/2} (-\partial_\psi^2 U(e^{-s+i\psi}))_+\,d\psi \le \frac{1}{4}\int_0^{\pi/2} U\,d\psi + \frac{1}{4}\int_0^{\pi/2} (-(\partial_\psi^2 U + U))_+\,d\psi$. By (4), $\frac{1}{4}\int_0^{\pi/2} U\,d\psi = \frac{\pi}{8}\hat U_0(e^{-s}) \le \frac{s}{8} = \frac{t}{4}$, and $c_0^2 < 1/2$ gives $c_0^2 t / 4 < t/8$. By (30), the second integrand vanishes for $s \ge s_0 := 13/20$ because $1 + e^{-2s_0} < 4/\pi$. For $s \in (0, s_0]$, it is nonzero only when $\cos\beta > 2/\pi$, i.e. $\beta < \beta_0$; substituting $\sin\psi = \sinh s \tan\beta$ ($\frac{\sinh s}{\rho^2}\,d\psi = \frac{d\beta}{\cos\psi}$) and using $\frac{1+e^{-2s}}{4} \le \frac{1}{2}$ bounds the second term by $\frac{\cosh s_0}{4\sqrt{1 - (\sinh s_0 \tan\beta_0)^2}} \int_0^{\beta_0} (\frac{\cos\beta}{2} - \frac{1}{\pi})\,d\beta = \frac{c_{uxx}\cosh s_0}{8\sqrt{1 - (\sinh s_0 \tan\beta_0)^2}} < \frac{1}{16}$, as certified in `verify_u4_part_constant`. $\square$

Note that in (30) we also have $\partial_\psi U \le 0$ on $[0, \pi/2]$ (and similarly for $V$, $\tilde\phi_0$, and $v_0^{(4)}$) by the following polar-point maximum principle.

**Lemma 4.3 (Angular monotonicity).** *Let $h \in C(\overline{\mathbb{D}}) \cap C^\infty(\mathbb{D})$ solve $-\Delta h = \frac{g(r)}{\lvert 1 - w^p \rvert}$ on $\mathbb{D}$ with $h|_{\partial\mathbb{D}} = 0$, where $p \in \{2, 4\}$ and $g : [0, 1] \to [0, \infty)$ is Lipschitz continuous. Then for every $r \in (0, 1)$, $\partial_\psi h(r e^{i\psi}) \le 0$ for all $\psi \in [0, \pi/p]$.*

*Proof.* On the sector $S = \{r e^{i\psi} : 0 < r < 1,\, 0 < \psi < \pi/p\}$, $\Delta$ commutes with $\partial_\psi$, and $\partial_\psi \lvert 1 - r^p e^{ip\psi} \rvert^{-1} = -\frac{p r^p \sin(p\psi)}{\lvert 1 - r^p e^{ip\psi} \rvert^3} \le 0$, so $v := \partial_\psi h$ is subharmonic in $S$ ($\Delta v \ge 0$). By symmetry $h(r e^{-i\psi}) = h(r e^{i\psi})$ and $2\pi/p$-periodicity, $v = 0$ on $\psi = 0$, $\psi = \pi/p$, and $r = 0$ (since $h$ is smooth at $0$, $v = x h_y - y h_x = 0$ at $0$). Away from $w = 1$, $g(r)\lvert 1 - w^p \rvert^{-1}$ is bounded (indeed Lipschitz, hence in $L^q$ for all $q < \infty$) near $\partial\mathbb{D} \cap \overline{S}$ with $h = 0$ on $\partial\mathbb{D}$; by standard local $W^{2,q}$ elliptic boundary regularity ($q > 2$) and the Sobolev embedding $W^{2,q} \hookrightarrow C^1$, $h$ is $C^1$ up to $(\partial\mathbb{D} \cap \overline{S}) \setminus \{1\}$ with $v = 0$ there. Moreover, $v$ is bounded on $S$: set $q = 2$ if $p = 2$ and $q = 6$ if $p = 4$, and split $g(r) = g(1) r^q + (g(r) - g(1) r^q)$. Since $g$ is Lipschitz with some constant $L_g$ and $\lvert 1 - w^p \rvert \ge 1 - r^p \ge 1 - r$, the remainder $f(w) := (g(r) - g(1) r^q)/\lvert 1 - w^p \rvert$ satisfies $\lvert f(w) \rvert \le L_g + q g(1)$ on $\mathbb{D}$, so $h = h_0 + h_f$ where $h_0(w) = g(1) U(w)$ ($p = 2$) or $h_0(w) = \frac{1}{4} g(1) U(w^2)$ ($p = 4$, since $-\Delta[U(w^2)] = 4 r^6 / \lvert 1 - w^4 \rvert$) and $-\Delta h_f = f$ with $h_f|_{\partial\mathbb{D}} = 0$. The bounded-source part satisfies $\lvert \nabla h_f(w) \rvert \le \lVert f \rVert_\infty \int_{\mathbb{D}} \frac{1}{\pi \lvert w - \eta \rvert}\,dA(\eta) \le 2\lVert f \rVert_\infty$ (since $\lvert \nabla_w G_{\mathbb{D}}(w, \eta) \rvert \le \frac{1}{\pi\lvert w - \eta \rvert}$ and $\int_{\mathbb{D}} \lvert w - \eta \rvert^{-1}\,dA(\eta) \le \int_{B(w, 1)} \lvert w - \eta \rvert^{-1}\,dA(\eta) = 2\pi$), while $\partial_\psi U$ is bounded on $\mathbb{D}$ (smooth on $\overline{B(0, e^{-1})}$, and for $t \in (0, 1]$, $\partial_\psi U = \frac{1}{\pi}(-\sinh t\sin\psi\, L + \cosh t\cos\psi\,\beta) - \frac{1}{2} e^{-t}\frac{\sin\psi\cos\psi}{\rho}$ with $\sinh t \cdot L \le \sinh t \log\frac{2\cosh 1}{\sinh t}$ bounded, $\lvert \beta \rvert \le \pi/2$, and $\lvert \sin\psi \rvert \le \rho$). Hence $v \le M < \infty$ on $S$. For every $\varepsilon > 0$, $v_\varepsilon(w) = v(w) - \varepsilon \log\frac{3}{\lvert w - 1 \rvert}$ is subharmonic on $S$ with $\limsup_{w \to w_0} v_\varepsilon(w) \le 0$ for every $w_0 \in \partial S$ (including $w_0 = 1$, where $v_\varepsilon \to -\infty$). By the maximum principle $v_\varepsilon \le 0$ on $S$; letting $\varepsilon \to 0^+$ yields $v \le 0$. $\square$

Lemma 4.3 applies to $U$ ($p=2, g(r)=r^2$), $V$ ($p=2, g(r)=1-r^2$, Section 4.6), $\tilde\phi_0$ ($p=4$, rotated by $\pi/4$ so $w = e^{-i\pi/4}\zeta$, $g(r)=c_0^2$), and $v_0^{(4)}$ ($p=4$, $g(r) = 1 - r^6$). In particular, $\partial_\alpha \tilde\phi_0 \le 0$ and $\partial_\alpha v_0^{(4)} \le 0$ on $\alpha \in [0, \pi]$, so on each circle $\lvert \zeta \rvert = r$, $\tilde\phi_0$ attains its maximum at $\alpha = 0$ and its minimum at $\alpha = \pi$ (used in `phi0_min_max_on_r`). Also, on any annulus $r_0 \le \lvert \zeta \rvert \le r_1$, $\min \tilde\phi_0$ is attained on $\lvert \zeta \rvert = r_1$ (by the minimum principle for superharmonic $\tilde\phi_0$ on $\lvert \zeta \rvert \le r_1$), and $\max \tilde\phi_0 = \tilde\phi_0(r_0, 0)$ (since $\Phi_0(r e^{i\pi/4}) = (x(r), x(r))$ moves strictly outward along the diagonal of $R_1$, where $\phi_1$ decreases by Lemma 2.1(2)). Moreover, for any $0 < r_0 < 1$ with $t_0 = -\log r_0$, $\tilde\phi_0(\zeta) - \frac{\min_{\lvert \xi \rvert = r_0}\tilde\phi_0(\xi)}{t_0}(-\log\lvert \zeta \rvert)$ is superharmonic on $r_0 < \lvert \zeta \rvert < 1$ and nonnegative on its boundary, hence nonnegative throughout (and similarly the linear-in-$t$ lower bound between $r_0$ and $r_1$ holds on $r_0 \le \lvert \zeta \rvert \le r_1$).

Also note the constant $c_{ux2}$ in `compute_c_ux2`: substituting $\gamma = \pi/2 - \beta$ in $2\int_0^\infty \operatorname{asym}(u)^2\,du = 2\int_0^{\pi/2} (\frac{\gamma}{\pi} - \sin^2\frac{\gamma}{2})^2 \sin^{-2}\gamma\,d\gamma =: c_{ux2}$, both $\gamma/\sin\gamma$ and $\sin^2(\gamma/2)/\sin\gamma = \frac{1}{2}\tan(\gamma/2)$ are strictly increasing on $(0, \pi/2]$ (with $1 \le \gamma/\sin\gamma \le (1 - \gamma^2/6)^{-1}$).

### 4.4. Square decomposition $\tilde\phi_0 = c_0^2(U_4 + v_0^{(4)})$ and boundary profile $\nu_{\mathrm{bd}}$

Define $v_0^{(4)} = \tilde\phi_0 / c_0^2 - U_4$, which solves $-\Delta v_0^{(4)} = \frac{1 - r^6}{\lvert 1 + \zeta^4 \rvert}$ on $\mathbb{D}$ with $v_0^{(4)}|_{\partial\mathbb{D}} = 0$. Expanding $\lvert 1 + \zeta^4 \rvert^{-1} = \lvert \sum_{k \ge 0} b_k r^{4k} e^{ik\alpha} \rvert^2$ and using the radial Dirichlet solution $(-\Delta)^{-1}(r^p e^{in\theta}) = \frac{r^n(1 - r^{p+2-n})}{(p+2-n)(p+2+n)} e^{in\theta}$ gives, for $r = e^{-t}$ and $m \ge 0$, the cosine Fourier modes $\tilde\phi_0(r, \alpha) = \hat\phi_0(r) + 2\sum_{m=1}^\infty \hat\phi_m(r)\cos(m\alpha)$ with
$$
\hat\phi_m(r) = \frac{c_0^2}{4} r^{4m} \sum_{k=0}^\infty \frac{b_k b_{k+m}}{(4k+1)(4k+4m+1)} \bigl(1 - r^{8k+2}\bigr) \ge 0. \tag{31}
$$
In particular, $\hat\phi_0(e^{-t})/t$ is strictly decreasing in $t > 0$ (each $(1 - e^{-2at})/(2at)$ is strictly decreasing) and bounded above by $\lim_{t\to 0^+} \hat\phi_0(e^{-t})/t = \frac{c_0^2}{2}\sum_{k \ge 0} \frac{b_k^2}{4k+1} = \frac{1}{2\pi}$ by (24). The tail $m > M_p$ of $\hat\phi_m(r)$ is bounded via $b_{k+m} \le b_k$ and (24) by $\frac{r^{4m}}{4\pi(4m+1)}$ (`phi0_min_max_on_r`).

Setting $\psi_0(x) = 1 - \frac{1 - e^{-x}}{x}$ (so $0 < \psi_0(x) = \frac{1}{x}\int_0^x (1 - e^{-u})\,du \le \min(1, x/2)$ and $0 < \psi_0'(x) = \frac{1}{x^2}\int_0^x u e^{-u}\,du \le \min(1/2, 1/x^2)$, with both $\psi_0(x)/x$ and $\psi_0'(x)$ strictly decreasing on $(0, \infty)$ since $\psi_0(x)/x = \int_0^1 (1-\sigma) e^{-\sigma x}\,d\sigma$ and $\psi_0'(x) = \int_0^1 \sigma e^{-\sigma x}\,d\sigma$), subtracting the $r^6$ term yields $\hat v_{0,m}^{(4)}(e^{-t}) = t e^{-4mt} \hat\nu_{v_4, m} + R_m(t)$, where
$$
\hat\nu_{v_4, m} = \frac{3}{2} \sum_{k=0}^\infty \frac{b_k b_{k+m}}{(4k+4m+1)(4k+4m+4)}, \qquad
R_m(t) = e^{-4mt} \sum_{k=0}^\infty b_k b_{k+m} \bigl(h_m(4k+4, t) - h_m(4k+1, t)\bigr), \tag{32}
$$
with $h_m(a, t) = \frac{t}{2(a+4m)}\psi_0(2at)$.

**Lemma 4.4 (Asymptotics of $\hat\nu_{v_4, m}$ and bounds on $R_m$).**
1. *For every $m \ge 1$, writing $r_m := \hat\nu_{v_4, m} - \frac{1}{8\pi m^2} + \frac{3}{40\pi m^3}$, we have $\lvert r_m \rvert \le (\frac{3}{16} + \frac{27}{560} + \frac{1}{256})\frac{1}{\pi m^4} < \frac{1}{4\pi m^4}$. Moreover, $0 < \hat\nu_{v_4, m} < \frac{1}{8\pi m^2}$ for all $m \ge 1$.*
2. *$\nu_{v_4}(0) := \hat\nu_{v_4, 0} + 2\sum_{m=1}^\infty \hat\nu_{v_4, m} = \frac{3}{2\pi}$.*
3. *For every $m \ge 1$ and $t > 0$, $\lvert R_m(t) \rvert \le \frac{3}{4\pi m}(1 + \frac{1}{2\sqrt{m}}) t^2 e^{-4mt} \le \frac{9}{8\pi m} t^2 e^{-4mt}$, and $\lvert R_0(t) \rvert \le \frac{3}{8}(4 + \frac{\pi}{6}) t^2$.*

*Proof.* (1) Write $\hat\nu_{v_4, m} = \frac{3}{32}\sum_{k \ge 0} \frac{b_k b_{k+m}}{(k+m+1/4)(k+m+1)}$ and set $g_m(x) = (x+m)^{-3/2}(x+m+3/4)^{-1}$. Replacing $b_{k+m}$ by $(\pi(k+m+1/4))^{-1/2}$ incurs error at most $\frac{1}{64 m^2} \cdot \frac{3}{32\sqrt{\pi}} \sum_{k \ge 0} b_k g_m(k+1/4) \le \frac{1}{64 m^2} \cdot \frac{7}{32\pi m^2} < \frac{1}{256\pi m^4}$ by Lemma 4.1(1),(3). For $y = x + m$, $0 < g_m''(x) = g_m(x)[(\frac{3}{2y} + \frac{1}{y+3/4})^2 + \frac{3}{2y^2} + \frac{1}{(y+3/4)^2}] \le \frac{35}{4} y^{-9/2}$, so Lemma 4.1(3) replaces the sum by $\frac{3}{32\pi}\int_0^\infty x^{-1/2} g_m(x)\,dx$ with error at most $\frac{3}{32\sqrt{\pi}} \cdot \frac{2}{\sqrt{\pi} m^4} = \frac{3}{16\pi m^4}$. Finally, $\frac{1}{y+3/4} = \frac{1}{y} - \frac{3}{4y^2} + \frac{9}{16 y^2(y+3/4)}$ gives $\frac{3}{32\pi}[B(\frac{1}{2}, 2) m^{-2} - \frac{3}{4} B(\frac{1}{2}, 3) m^{-3}] = \frac{1}{8\pi m^2} - \frac{3}{40\pi m^3}$ plus a positive remainder bounded by $\frac{3}{32\pi}\cdot\frac{9}{16} B(\frac{1}{2}, 4) m^{-4} = \frac{27}{560\pi m^4}$. For $m \ge 4$, $-\frac{3}{40\pi m^3} + \frac{1}{4\pi m^4} = \frac{10 - 3m}{40\pi m^4} < 0$; for $m = 1, 2, 3$ (and $4$), `compute_v04_data` certifies $\hat\nu_{v_4, m} < \frac{1}{8\pi m^2}$ in `arb` (using the exact tail integral `_int_x_m_tail` via $u = \sqrt{x/(x+m)}$).

(2) By Tonelli, $\nu_{v_4}(0) = \frac{3}{2}\sum_{j,\ell \ge 0} \frac{b_j b_\ell}{(4\max(j,\ell)+1)(4\max(j,\ell)+4)}$. Grouping by $n = \max(j, \ell)$, $\sum_{\max(j,\ell)=n} b_j b_\ell = b_n(2 S_n + b_n) = (4n+1) b_n^2$ (since $S_n = 2n b_n$). Thus $\nu_{v_4}(0) = \frac{3}{8}\sum_{n=0}^\infty \frac{b_n^2}{n+1} = \frac{3}{2\pi}$ by the proof of Lemma 4.2(4).

(3) With $a_1 = 4k+1$ and $a_2 = 4k+4$,
$$
h_m(a_2, t) - h_m(a_1, t) = \frac{t}{2}\left[\frac{\psi_0(2a_2 t) - \psi_0(2a_1 t)}{a_2 + 4m} - \frac{3\psi_0(2a_1 t)}{(a_1 + 4m)(a_2 + 4m)}\right].
$$
Both terms inside the bracket are nonnegative and bounded by $\frac{3t}{a_2 + 4m}$ (since $\psi_0' \le 1/2$, $\psi_0(x) \le x/2$, and $\frac{a_1}{a_1+4m} \le 1$), so $\lvert h_m(a_2, t) - h_m(a_1, t) \rvert \le \frac{3t^2}{2(a_2+4m)} = \frac{3t^2}{8(k+m+1)}$. For $m \ge 1$, Lemma 4.1(1) and the same $k = 0$ / $k \ge 1$ integral comparison as in Lemma 4.1(3) give $\sum_{k \ge 0} \frac{b_k b_{k+m}}{k+m+1/4} \le \frac{1}{\pi}(B(\frac{1}{2}, 1) m^{-1} + m^{-3/2}) = \frac{2}{\pi m}(1 + \frac{1}{2\sqrt{m}})$, yielding the bound on $\lvert R_m(t) \rvert$. For $m = 0$, $\sum_{k \ge 0} \frac{b_k^2}{k+1} \le \sum_{k \ge 0} \frac{b_k^2}{k+1/4} \le 4 + \frac{1}{\pi}\sum_{k \ge 1} k^{-2} = 4 + \frac{\pi}{6}$. $\square$

From Lemma 4.4 and Gautschi's bound we immediately get `R_tail_wiener` ($2\sum_{m > M_0} \lvert R_m(t) \rvert$), $\lvert \partial_\alpha R \rvert / t \le 2\sum_{m \ge 1} \frac{9t}{8\pi} e^{-4mt} \le \frac{9}{16\pi}$ (as $e^{4t} - 1 \ge 4t$), and $\lvert v_0^{(4)}(e^{-t}, \alpha)/t - \nu_{v_4}(\alpha) \rvert \le C_{vt0} t + C_{vt,\log} t(1 + \log(1 + \frac{1}{4t}))$ (using $\sum_{m \ge 1} \frac{1 - e^{-4mt}}{m^2} = \int_0^{4t} \log\frac{1}{1 - e^{-\sigma}}\,d\sigma \le \int_0^{4t} \log(1 + \frac{1}{\sigma})\,d\sigma = 4t\log(1 + \frac{1}{4t}) + \log(1 + 4t) \le 4t(1 + \log(1 + \frac{1}{4t}))$). Using the Fourier identity $2\sum_{m=1}^\infty \frac{\cos(m\alpha)}{m^2} = \frac{\pi^2}{3} - \pi\alpha + \frac{\alpha^2}{2}$ for $\alpha \in [0, \pi]$ and Lemma 4.4(2), the boundary slope $\nu_{\mathrm{bd}}(\alpha) := \lim_{t \to 0^+} \tilde\phi_0(e^{-t}, \alpha)/t$ ($\alpha \in (0, \pi]$, $\psi = \alpha/2$) satisfies
$$
\nu_{\mathrm{bd}}(\alpha) = \kappa \log\frac{4}{\alpha} + c_{\mathrm{bd}} + c_0^2\left[\frac{\cos\psi - 1}{2\pi}\log\frac{1+\cos\psi}{\sin\psi} + \frac{1}{2\pi}\log\!\left(\frac{1+\cos\psi}{2}\frac{\psi}{\sin\psi}\right) + \frac{\sin\psi - \psi}{4} + \frac{\alpha^2}{16\pi} + 2\sum_{m=1}^\infty \left(\frac{3}{40\pi m^3} - r_m\right)(1 - \cos m\alpha)\right],
$$
since the linear terms $\frac{1}{4}\sin(\alpha/2) - \frac{\alpha}{8}$ cancel to $\frac{\sin\psi - \psi}{4}$ and $\frac{3}{2\pi} - \frac{1}{2\pi} = \frac{1}{\pi}$. On $(0, 1/100]$, $2\sum_{m \ge 1} m^{-3}(1 - \cos m\alpha) \le \alpha^2(4 + \log(1/\alpha))$ (splitting at $M = \lfloor 1/\alpha \rfloor \ge 100$: $\sum_{m \le M} \alpha^2/m \le \alpha^2(1 + \log(1/\alpha))$ and $\sum_{m > M} 4/m^3 \le 2/M^2 \le 2\alpha^2/0.99^2 < 3\alpha^2$). Together with a 300-bin graded grid on $[1/100, \pi]$, `compute_v04_data` certifies $\nu_{\mathrm{bd}}$ and its excess bounds `exc_lo_all`, `exc_sin_lo_all`, `exc_hi_01`, `exc_hi_all`, `nu_min_bd`.

Comparing (29) (at $s = 2t \le 1/2$, $u = \sin(\alpha/2)/\sinh(2t)$) with $\nu_{\mathrm{bd}}(\alpha)$ gives `phi0_over_t_eps` for all $t \in (0, t_{\max}]$ ($t_{\max} \le 1/4$): noting $\frac{\sin\psi}{\pi}(\frac{\pi}{2} - \beta) = \frac{\sinh(2t)}{\pi} u\arctan(1/u) \le \frac{\sinh(2t)}{\pi}$, $\frac{\cosh(2t)+\cos\psi}{1+\cos\psi} \in [1, \cosh(2t)]$, $\log\cosh(2t) \le 2t^2$, $\frac{\sinh(2t)}{2t} - 1 \in [0, t^2]$ (for $2t \le 1$), $S(\beta) - \frac{1}{\pi} \le \min(\frac{1}{2} - \frac{1}{\pi}, \frac{1}{4u})$, and at $\alpha = 0$, $\frac{\cosh(2t)+1}{\sinh(2t)} = \coth t$ with $t/(1+t^2) \le \tanh t \le t$, we get
$$
\nu_{\mathrm{bd}}(\alpha) - \frac{\kappa}{2}\log\!\left(1 + \frac{1}{u^2}\right) - c_0^2 \min\!\left(\frac{1}{4} - \frac{1}{2\pi},\, \frac{1}{4u}\right) - \varepsilon_{\mathrm{lo}}
\le \frac{\tilde\phi_0(e^{-t}, \alpha)}{t}
\le \nu_{\mathrm{bd}}(\alpha) - \frac{\kappa\cos(\alpha/2)}{2}\log\!\left(1 + \frac{1}{u^2}\right) + \varepsilon_{\mathrm{hi}},
$$
and $\kappa\log(1/t) + c_{\mathrm{cor}} - \varepsilon_{0,\mathrm{lo}} \le \tilde\phi_0(e^{-t}, 0)/t \le \kappa\log(1/t) + c_{\mathrm{cor}} + \varepsilon_{0,\mathrm{hi}}$ (note $c_{\mathrm{cor}} = c_0^2(\frac{3}{2\pi} - \frac{1}{4})$ since $\frac{1}{2}S(0) = \frac{1}{4}$).

### 4.5. The moving-corner remainder $v_\delta$, $F_\delta$, $\tilde H_\delta$, and $k_G$

For $\delta \in (-\pi/4, \pi/4)$, put $U_\pm(\zeta) = U(\zeta e^{-i\theta_\pm})$ and decompose
$$
\tilde\phi_\delta = A(\delta)(U_+ + U_-) + c(\delta)^2 v_\delta, \qquad
-\Delta v_\delta = F_\delta := \frac{1}{d_+ d_-} - q(\delta) r^2 \left(\frac{1}{d_+} + \frac{1}{d_-}\right), \qquad v_\delta|_{\partial\mathbb{D}} = 0. \tag{33}
$$
Note $D_\pm := \partial_\delta \mp \partial_\theta$ satisfies $D_+(\theta - \theta_+) = 0$ and $D_-(\theta - \theta_-) = 0$ (since $\theta_+ = \pi/4 - \delta$, $\theta_- = -\pi/4 + \delta$), so $D_+ U_+ = D_- U_- = 0$ and $D_+ D_- = \partial_\delta^2 - \partial_\theta^2$. Writing $\psi = \theta - \theta_+$ and $c = \cos(2\delta)$, we have $\theta - \theta_- = \psi + \pi/2 - 2\delta$, $\partial_\theta(d_+^{-1}) = r^2 g_p$ with $g_p = -2\sin(2\psi)/d_+^3$, and $\partial_\theta(d_-^{-1}) = r^2 g_m$ with $g_m = 2\sin(2\psi - 4\delta)/d_-^3$. Because $\lvert e^{2i\theta_+} - e^{2i\theta_-} \rvert = 2\cos(2\delta) = 2c$, the triangle inequality gives $\lvert 2c - d_- \rvert \le d_+$, and explicitly $4c^2 - d_-^2 = (1 - r^2)(4c^2 - (1 - r^2)) + 4r^2\sin\psi\sin(\psi - 4\delta)$. Moreover, $D_+ D_- F_\delta = \tilde H_\delta - q''(\delta) r^2(d_+^{-1} + d_-^{-1})$, where (since $D_+(d_-^{-1}) = -2r^2 g_m$, $D_-(d_+^{-1}) = 2r^2 g_p$, and $4\sin(4\delta) = 8 c^3 q'(\delta)$)
$$
\tilde H_\delta = r^4 \bigl[2 g_p (-2 g_m - q') + 2 q' g_m\bigr], \qquad
-2 g_m - q' = -\frac{4\sin(2\psi)\cos(4\delta)}{d_-^3} + q' \frac{8c^3\cos(2\psi) - d_-^3}{d_-^3}. \tag{34}
$$
When applying $D_+ D_-$ to $v_\delta$, the term $-q'' r^2(d_+^{-1} + d_-^{-1})$ gives $-q''(U_+ + U_-)$, which cancels $+q''(U_+ + U_-)$ in $\partial_\delta^2(q(U_+ + U_-) + v_\delta)$. Thus $v_\delta$ satisfies
$$
(\partial_\delta^2 - \partial_\theta^2) v_\delta + q''(U_+ + U_-) = G_{\mathbb{D}}[\tilde H_\delta], \tag{35}
$$
where $G_{\mathbb{D}}(z, \eta) = \frac{1}{2\pi}\log\frac{\lvert 1 - \bar\eta z \rvert}{\lvert z - \eta \rvert} = \frac{1}{2\pi} G_0(r, s) + \frac{1}{\pi}\sum_{n=1}^\infty G_n(r, s)\cos(n(\theta - \theta_\eta))$ is the Dirichlet Green function of $\mathbb{D}$, with $G_0(r, s) = -\log\max(r, s)$ and $G_n(r, s) = \frac{1}{2n} r_<^n(r_>^{-n} - r_>^n)$ ($r_< = \min(r, s)$, $r_> = \max(r, s)$). Note that $\int_0^{2\pi} G_{\mathbb{D}}(e^{-t+i\theta}, \eta)\,d\theta = G_0(e^{-t}, \lvert \eta \rvert) \le t$, and $G_{\mathbb{D}}(z, \eta) \le \frac{(1-r^2)(1-s^2)}{4\pi\lvert z - \eta \rvert^2}$ (since $\lvert 1 - \bar\eta z \rvert^2 - \lvert z - \eta \rvert^2 = (1-r^2)(1-s^2)$ and $\log(1+x) \le x$).

In `verify_a1_F_delta`, splitting the first quadrant $\theta \in [0, \pi/2]$ (four symmetric copies cover $[0, 2\pi]$) into $r \le 0.96$, $r \in [0.96, 1)$ with $\lvert \psi \rvert > 0.04$, and the near-corner strip $\lvert \psi \rvert \le 0.04$ (where $\int_{-\psi_0}^{\psi_0} d_+^{-1}\,d\psi \le \frac{1}{r\cos\psi_0}\operatorname{arsinh}\frac{2r\sin\psi_0}{1-r^2} \le \frac{1}{r\cos\psi_0}\log(1 + \frac{4r\sin\psi_0}{1-r^2}) \le \frac{1}{r\cos\psi_0}\log\frac{1+r^2}{1-r^2}$ since $2\sin\psi_0 \le 0.96$, and $(-\tilde H_\delta)_+$ is bounded by completing the square in $\sin(2\psi)$ when $\cos(4\delta) > 0$) certifies $C_{t1}, C_{t2}, C_{d1}, C_{d2}, C_{F,\infty}, C_{D_+,\mathrm{near}}, C_{H,\mathrm{neg}}, C_{Ha1}, C_{Ha2}$, and `C_v_shift` (bounding $\lvert v_\delta(r, \theta_+ + \psi) - v_0(r, \pi/4 + \psi) \rvert \le C_{v,\mathrm{shift}} \lvert \delta \rvert t$ for $r \ge 0.8$, $\lvert \psi \rvert \le 0.1$ by integrating $D_+ v_\delta = G_{\mathbb{D}}[D_+ F_\delta]$ over $Q_{\mathrm{near}} = Q_1 \cup Q_3$ using $\int_{\mathbb{D}} G_{\mathbb{D}}\,dA = (1-r^2)/4 \le t/2$, and over $Q_{\mathrm{far}} = Q_2 \cup Q_4$ using $\lvert z - \eta \rvert \ge \min(\operatorname{Re} z, \operatorname{Im} z) \ge 0.8\sin(\pi/4 - \delta_{\max} - 0.1)$ and $\frac{1}{2}\int_0^1 (1-u)\log\frac{1+u}{1-u}\,du = \log 2 - \frac{1}{2}$).

*Radial Green-kernel bounds (`kG_integrals`, `v_delta_tail_ot`, `v_delta_shift_ot`).* Since $F_\delta$ is $\pi$-periodic and $G_{\mathbb{D}}(r e^{i\theta}, s e^{i\varphi})$ has $\max_\theta \lvert \partial_\theta G_{\mathbb{D}} \rvert$ integrated in $L^1$ bounded via $k_G(r, s) := \int_0^{2\pi} \lvert \partial_\theta G_{\mathbb{D}}(r e^{i\theta}, s) \rvert\,d\theta = 2(G_{\mathbb{D}}(r, s) - G_{\mathbb{D}}(-r, s)) = \frac{4}{\pi}\sum_{n \text{ odd}} G_n(r, s)$ (because $G_{\mathbb{D}}(r e^{i\theta}, s)$ is even and strictly decreasing on $\theta \in (0, \pi)$), we have for $a = p + 2$ and $n \ge 1$:
$$
\frac{1}{t}\int_0^1 G_n(e^{-t}, s) s^{p+1}\,ds = \frac{e^{-at} - e^{-nt}}{t(n^2 - a^2)} = \frac{1}{n + a} \cdot \frac{1}{n - a}\int_a^n e^{-\sigma t}\,d\sigma,
$$
which is strictly decreasing in $t > 0$, bounded by $\frac{1}{n+a}$, and also bounded by $\frac{2}{t n(n+a)}$ (if $a \le n/2$, $\frac{1}{n-a} \le \frac{2}{n}$; if $a > n/2$, $t e^{-\min(a,n)t} \le t e^{-nt/2} \le \frac{2}{en} < \frac{2}{n}$). Expanding $\log\frac{1+s^2}{1-s^2} = 2\sum_{j \ge 0} \frac{s^{4j+2}}{2j+1}$ and splitting $2\sum_{j \ge 0} \frac{1}{(2j+1)(n+4j+4)}$ at $2j + 1 \le n$ gives $\frac{1}{n}[(2 + \log n) + n(\frac{1}{(n+1)^2} + \frac{1}{2(n+1)})] \le \frac{3 + \log(n+1)}{n}$ for all $n \ge 1$; for $n = 2k + 1$ ($k \ge 30$), $\frac{2}{t n^2} < \frac{3}{4 t k^2}$ and $n + 1 \le 4k$, validating `kG_integrals`, `v_delta_tail_ot` (via $\lvert \hat F_{2m}(s) \rvert \le \frac{1}{4\pi m}\lVert \partial_\theta F(s) \rVert_{L^1}$ and $2x + 1 \le 3x$), and `v_delta_shift_ot` (noting $\int_0^1 \log\frac{1+s^2}{1-s^2} s\,ds = \log 2$ for $m = 0$).

### 4.6. The secondary potential $V$ and the log-free remainder $F_{\mathrm{rem}}$

Let $V \in C(\overline{\mathbb{D}}) \cap C^\infty(\mathbb{D})$ solve $-\Delta V(w) = \frac{1 - r^2}{\lvert 1 - w^2 \rvert}$ on $\mathbb{D}$ with $V|_{\partial\mathbb{D}} = 0$. Since $0 \le \frac{1-r^2}{\lvert 1-w^2 \rvert} \le 1$, the maximum principle gives $0 \le V(w) \le \frac{1-r^2}{4} \le \frac{t}{2}$. Writing $V(e^{-t+i\psi}) = \hat V_0(e^{-t}) + 2\sum_{m=1}^\infty \hat V_m(e^{-t})\cos(2m\psi)$, we have $\hat V_m(e^{-t}) \ge 0$ (since every Fourier mode of $\lvert 1 - w^2 \rvert^{-1}$ is nonnegative and $G_{2m} \ge 0$) and $\hat V_m(e^{-t}) = t e^{-2mt}\hat\nu_{V, m} + R_{V, m}(t)$, where
$$
\hat\nu_{V, m} = \frac{1}{2}\sum_{k=0}^\infty \frac{b_k b_{k+m}}{(2k+2m+1)(2k+2m+2)}, \qquad
R_{V, m}(t) = e^{-2mt}(\alpha_m(t) - \beta_m(t)), \tag{36}
$$
with $a_1 = 2k+1$, $a_2 = 2k+2$, $\alpha_m(t) = t^2 \sum_{k \ge 0} \frac{b_k b_{k+m}}{a_2 + 2m}\frac{\psi_0(2a_2 t) - \psi_0(2a_1 t)}{2t} \ge 0$, and $\beta_m(t) = t^2 \sum_{k \ge 0} \frac{b_k b_{k+m} a_1}{(a_1+2m)(a_2+2m)}\frac{\psi_0(2a_1 t)}{2a_1 t} \ge 0$.

**Lemma 4.5 (Bounds on $\hat\nu_{V, m}$, $R_{V, m}$, and $\lVert \partial_\psi^2 R_V \rVert_{L^1}$).**
1. *For every $m \ge 1$, $r_{V, m} := \hat\nu_{V, m} - \frac{1}{6\pi m^2} + \frac{2}{15\pi m^3}$ satisfies $\lvert r_{V, m} \rvert \le (\frac{7}{1536} + \frac{1}{4} + \frac{4}{35})\frac{1}{\pi m^4} < \frac{1}{2\pi m^4}$, and $0 < \hat\nu_{V, m} < \frac{1}{6\pi m^2}$.*
2. *For all $m \ge 1$ and $t > 0$, $A_m := m^2 \alpha_m \le t^2(\frac{m}{2\pi} + \frac{\sqrt{m}}{4\pi})$, $B_m := m^2 \beta_m \le t^2(\frac{m}{6\pi} + \frac{1}{2\pi})$, and $\lvert R_{V, m}(t) \rvert \le \frac{3 t^2}{4\pi m} e^{-2mt}$. Moreover, $\lvert R_{V, 0}(t) \rvert \le \frac{t^2}{4}(1 + \frac{\pi}{6})$.*
3. *For all $m \ge 1$ and $t > 0$, $\lvert e^{-2(m+1)t} A_{m+1} - e^{-2mt} A_m \rvert \le e^{-2mt}\max(2t, \frac{2m+1}{m^2}) A_m$ and $\lvert e^{-2(m+1)t} B_{m+1} - e^{-2mt} B_m \rvert \le e^{-2mt}\max(2t + \frac{1}{2m}, \frac{2m+1}{m^2}) B_m$.*
4. *(Carlson summation-by-parts bound.) For any real sequence $(c_m)_{m \ge 1} \in \ell^2$, setting $S(\psi) = 8\sum_{m \ge 1} c_m \cos(2m\psi)$, $s_{c2} = \sum_{m \ge 1} c_m^2$, and $s_{d2} = c_1^2 + \sum_{m \ge 1} (c_m - c_{m+1})^2$, we have $\int_0^{2\pi} S(\psi)_+\,d\psi = \frac{1}{2}\int_0^{2\pi} \lvert S(\psi) \rvert\,d\psi \le 4\sqrt{2}\,\pi (s_{c2} s_{d2})^{1/4}$.*

*Proof.* (1) Apply Lemma 4.1 to $g_{V, m}(x) = (x+m)^{-1/2}(x+m+1/4)^{-1}(x+m+3/4)^{-1}$ (prefactor $\frac{1}{8}$): the Wallis replacement error is at most $\frac{1}{64 m^2}\cdot\frac{1}{8\sqrt{\pi}}\cdot\frac{7}{3\sqrt{\pi} m^2} = \frac{7}{1536\pi m^4}$; since $0 < g_{V, m}''(x) \le ((\frac{5}{2})^2 + \frac{5}{2})(x+m)^{-9/2} = \frac{35}{4}(x+m)^{-9/2}$, the double-IBP error is at most $\frac{1}{8\sqrt{\pi}}\cdot\frac{2}{\sqrt{\pi} m^4} = \frac{1}{4\pi m^4}$; and for $y = x + m \ge 1$, $\frac{1}{(y+1/4)(y+3/4)} - (\frac{1}{y^2} - \frac{1}{y^3}) = \frac{\frac{13}{16} y + \frac{3}{16}}{y^3(y^2 + y + 3/16)} \in (0, y^{-4})$, giving $\frac{1}{8\pi}[B(\frac{1}{2}, 2) m^{-2} - B(\frac{1}{2}, 3) m^{-3}] = \frac{1}{6\pi m^2} - \frac{2}{15\pi m^3}$ plus a remainder at most $\frac{1}{8\pi} B(\frac{1}{2}, 4) m^{-4} = \frac{4}{35\pi m^4}$. For $m \ge 4$, $\frac{1}{2m} \le \frac{1}{8} < \frac{2}{15}$ gives $\hat\nu_{V, m} < \frac{1}{6\pi m^2}$; $m = 1, 2, 3, 4$ are verified in `compute_V_data`.

(2) Using $\psi_0' \le 1/2$ and $\psi_0(x)/x \le 1/2$, $\alpha_m \le \frac{t^2}{4}\sum_{k \ge 0} \frac{b_k b_{k+m}}{k+m+1} \le \frac{t^2}{4}\cdot\frac{2}{\pi m}(1 + \frac{1}{2\sqrt{m}})$ as in Lemma 4.4(3), giving the $A_m$ bound. Since $\frac{a_1}{a_1+2m} \le 1$, $\beta_m$ obeys the same bound, so $\lvert R_{V, m} \rvert \le e^{-2mt}\max(\alpha_m, \beta_m) \le \frac{3t^2}{4\pi m} e^{-2mt}$ (and $\lvert R_{V, 0} \rvert \le \frac{t^2}{4}\sum_{k \ge 0} \frac{b_k^2}{k+1} \le \frac{t^2}{4}(1 + \frac{\pi}{6})$). For the sharper $B_m$ bound, split $k + 1/2 = (k + 1/4) + 1/4$: $\sum_{k \ge 0} \frac{b_k b_{k+m}(k+1/4)}{(k+m+1/2)(k+m+1)} \le \frac{1}{\pi}\sum_{k \ge 0} f(k+1/4)$ where $f(x) = x^{1/2}(x+m)^{-5/2}$ is unimodal with maximum $f(m/4) = \frac{16}{25\sqrt{5}} m^{-2} < m^{-2}$, so $\sum_{k \ge 0} f(k+1/4) \le \int_0^\infty f + f(m/4) \le \frac{2}{3m} + \frac{1}{m^2}$ (as $B(\frac{3}{2}, 1) = \frac{2}{3}$); the $\frac{1}{4}$ part is at most $\frac{1}{4\pi}\cdot\frac{7}{3m^2} = \frac{7}{12\pi m^2}$ by Lemma 4.1(3). Since $1 + \frac{7}{12} < 2$, multiplying by $\frac{t^2 m^2}{4}$ yields $B_m \le t^2(\frac{m}{6\pi} + \frac{1}{2\pi})$.

(3) Write $g_k(m) = \frac{m^2 b_{k+m}}{k+m+1}$ and $h_k(m) = \frac{m^2 b_{k+m}}{(k+m+1/2)(k+m+1)}$, and let $x = k + m \ge m$. Then $\frac{g_k(m+1)}{g_k(m)} = \frac{(m+1)^2}{m^2}\frac{2x+1}{2x+4}$ and $\frac{h_k(m+1)}{h_k(m)} = \frac{(m+1)^2}{m^2}\frac{(2x+1)^2}{(2x+3)(2x+4)}$. Both $x$-factors are strictly increasing in $x \ge m$ and strictly less than $1$. Evaluating at $x = m$, the exact identities $(m+1)^2(2m+1) - 2m^2(m+2) = m^2 + 4m + 1 > 0$ and $2m(m+1)^2(2m+1)^2 - m^2(2m-1)(2m+3)(2m+4) = 16m^3 + 24m^2 + 2m > 0$ (`verify_V_constants`) give $\frac{g_k(m+1)}{g_k(m)} \in (1, 1 + \frac{2m+1}{m^2})$ and $\frac{h_k(m+1)}{h_k(m)} \in (1 - \frac{1}{2m}, 1 + \frac{2m+1}{m^2})$. Since the $k$-weights in $\alpha_m, \beta_m$ are nonnegative and independent of $m$, $A_{m+1}/A_m$ and $B_{m+1}/B_m$ obey the same bounds; multiplying by $e^{-2t} \in [1 - 2t, 1]$ and noting $(1 - 2t)(1 - \frac{1}{2m}) \ge 1 - 2t - \frac{1}{2m}$ proves (3).

(4) Put $g(\psi) = \sum_{m \ge 1} c_m \cos(2m\psi)$. Then $2\sin\psi\, g(\psi) = -c_1\sin\psi + \sum_{m \ge 1} (c_m - c_{m+1})\sin((2m+1)\psi)$. By orthogonality of $\{\cos(2m\psi)\}_{m \ge 1}$ and $\{\sin((2m-1)\psi)\}_{m \ge 1}$ on $[0, \pi/2]$ (each of squared norm $\pi/4$), and $\int_0^{\pi/2} \frac{d\psi}{\varepsilon^2 + 4\sin^2\psi} = \frac{\pi}{2\varepsilon\sqrt{\varepsilon^2 + 4}} \le \frac{\pi}{4\varepsilon}$ (via $u = \tan\psi$), Cauchy–Schwarz gives, for every $\varepsilon > 0$,
$$
\int_0^{\pi/2} \lvert g(\psi) \rvert\,d\psi \le \sqrt{\frac{\pi}{4\varepsilon}} \sqrt{\frac{\pi}{4}(\varepsilon^2 s_{c2} + s_{d2})} = \frac{\pi}{4}\sqrt{\varepsilon s_{c2} + s_{d2}/\varepsilon}.
$$
If $s_{c2} = 0$ the claim is trivial; otherwise choosing $\varepsilon = \sqrt{s_{d2}/s_{c2}}$ (if $s_{d2} = 0$ then $c_m \equiv 0$) and multiplying by $16$ (since $\frac{1}{2}\int_0^{2\pi} \lvert S \rvert = 16\int_0^{\pi/2} \lvert g \rvert$) gives $4\sqrt{2}\,\pi(s_{c2} s_{d2})^{1/4}$. $\square$

Applying Lemma 4.5(2)–(4) with Minkowski's inequality in $\ell^2$ yields `RV_d2_l1_ot_uniform` (uniform in $t \in (0, t_{\max}]$, $t_{\max} \le 2/5$), and splitting $V = V_1 + V_2 + R_V$ with $V_1(e^{-t+i\psi}) = \frac{t}{6\pi}\cdot 2\sum_{m \ge 1} \frac{r^{2m}}{m^2}\cos(2m\psi)$ (so $-\partial_\psi V_1 / t = \frac{2}{3\pi}\arctan\frac{\sin 2\psi}{e^{2t} - 1 + 2\sin^2\psi}$ and $-\partial_\psi^2 V_1 / t = \frac{2}{3\pi}(P_{r^2}(2\psi) - 1)$, where $P_{r^2}(2\psi) = \frac{\sinh t \cosh t}{\sinh^2 t + \sin^2\psi}$ is the Poisson kernel) yields `hat_V_modes_ot` and `build_V_t_table` (note for $k \ge K_f$, $\psi_0'(x) \le \min(1/2, 1/x^2)$ and $\psi_0(x)/x \le \min(1/2, 1/x)$ with $b_k b_{k+m} \le \frac{1}{\pi k}$ and $a_1 > 2k$ give the tails `tail_A` and `tail_B`).

Now set $W = U + \frac{3}{2} V$, $V_\pm(\zeta) = V(\zeta e^{-i\theta_\pm})$, and define the refined remainder $v_{\mathrm{rem}, \delta} = v_\delta - \frac{3}{2} q(\delta)(V_+ + V_-)$, so that
$$
\tilde\phi_\delta = A(\delta)(W_+ + W_-) + c(\delta)^2 v_{\mathrm{rem}, \delta}, \qquad
-\Delta v_{\mathrm{rem}, \delta} = F_{\mathrm{rem}, \delta} := \frac{1}{d_+ d_-} - q(\delta)\!\left(1 + \frac{1 - r^2}{2}\right)\!\left(\frac{1}{d_+} + \frac{1}{d_-}\right), \tag{37}
$$
and $\partial_\delta v_\delta = \frac{3}{2} q \partial_\theta(V_+ - V_-) + v_{d,\mathrm{rem}}$ where $-\Delta v_{d,\mathrm{rem}} = \mathrm{dd}_r := \partial_\delta F_\delta - \frac{3}{2} q(1-r^2)\partial_\theta(d_+^{-1} - d_-^{-1})$. The coefficient $\frac{3}{2}$ is chosen to cancel the $O(1 - r^2)$ and $O(\sin\psi)$ near-corner singularity of $\partial_\theta F_{\mathrm{rem}}$: using $8c^2 - d_-(d_- + 2c) = (2c - d_-)(d_- + 4c)$, $8c^3 - d_-^3 = (2c - d_-)(4c^2 + 2c d_- + d_-^2)$, and $r^2\sin^2(2\psi) - \cos(2\psi) d_+^2 = 4r^2\sin^4\psi - \cos(2\psi)(1 - r^2)^2$ (with $4\sin(4\delta) = 8c^3 q'$ and $\frac{q\sin(4\delta)}{8c^2} = \frac{q'}{8}$), `verify_F_rem` rewrites $\partial_\theta F_{\mathrm{rem}}/r^2$ and $\mathrm{dd}_r/r^2$ in exact cancellation-free form and integrates the near-corner strip $\lvert \psi \rvert \le \psi_0$ uniformly in $r \in [s_{\mathrm{cut}}, 1)$ with **no** logarithmic divergence ($C_{t2} = C_{d2} = 0$). (In particular, $\int_{-\psi_0}^{\psi_0} \frac{(1-r^2)^2}{d_+^3}\,d\psi \le \frac{1}{r\cos\psi_0}$ and $\int_0^{\psi_0} \frac{2r^2\sin(2\psi)(1-r^2) d_+}{d_+^3}\,d\psi = (1-r^2)\log\frac{d_+(\psi_0)}{1-r^2} \le (1-r^2)\log(1 + \frac{2\sin\psi_0}{1-r^2})$.)

Splitting each source into a piecewise-constant midpoint part $f_{\mathrm{mid}}$, box-radius error $f_{\mathrm{err}}$, and near-corner/fringe part $f_{\mathrm{near}}$, `verify_F_rem` integrates the first $M_f$ even Fourier modes ($2m$, $m \le M_f$) against exact enclosures of $\int_{u_0}^{u_1} \frac{G_{2m}(e^{-t}, \sqrt{u})}{t} \frac{u\,du}{2}$ (`_gn_ot_u_iv`, using monotonicity of $\frac{\sinh(nt)}{nt}$ for $u_1 \le e^{-2t_b}$ and of $\frac{e^{-nt}}{4nt}$ for $u_0 \ge e^{-2t_a}$, plus $G_n(e^{-t}, s)/t \le \frac{1 - e^{-2nt}}{2nt}$). For the $m > M_f$ tail of $f_{\mathrm{near}}$, let $M_1 = M_f + 1$: since $G_{2m}(e^{-t}, \sqrt{u}) = \frac{1}{4m} q_u^m (1 - r_>^{4m})$ with $q_u = \min(u/r^2, r^2/u)$ and $m \mapsto (1 - e^{-mc})/m$ is decreasing, $G_{2m} \le q_u^{m - M_1} G_{2M_1}$ on disjoint $u$-bins (yielding the geometric $\ell^2$ factor $\sqrt{2/(1 - q_g^2)}$), while on overlapping bins each mode is bounded by $\frac{2}{\pi}\min(W, \frac{C}{2(m+2)})$ and summed via $\int_{M_f+2}^\infty \min(W, \frac{C}{2x})^2\,dx$ (`_nt_cap_l2`). Since $\partial_\delta v_{\mathrm{rem}} = v_{d,\mathrm{rem}} - \frac{3}{2} q'(V_+ + V_-)$ and $0 \le V \le t/2$ with all $\hat V_m \ge 0$, `v_rem_shift_ot` bounds $\sup_{t \in (0, 0.35], \theta} \lvert v_{\mathrm{rem}, \delta} - v_{\mathrm{rem}, \delta_c} \rvert / t$ for $\lvert \delta - \delta_c \rvert \le h_\delta$ via a Fourier split at $M$.

### 4.7. Certified $\tilde\phi_\delta / t$ tables and interior/polar $R_4$ bounds

*Legendre expansion and Abel bound (`legendre_jets`, `legendre_point_arb`, `vrem_modes_at_dc`, `certify_phid_band`).* From $(1 - 2s u + u^2)^{-1/2} = (1 - e^{i\gamma} u)^{-1/2}(1 - e^{-i\gamma} u)^{-1/2} = \sum_{n=0}^\infty P_n(\cos\gamma) u^n$ with $\gamma = \pi/2 - 2\delta$, we have
$$
P_n(\sin 2\delta) = \sum_{j=0}^n b_j b_{n-j} \cos\bigl((n - 2j)\gamma\bigr), \qquad
\Phi_\delta(\zeta) = c(\delta) \sum_{n=0}^\infty \frac{P_n(\sin 2\delta)}{2n + 1} \zeta^{2n+1}. \tag{38}
$$
Since $b_j > 0$ and $\sum_{j=0}^n b_j b_{n-j} = P_n(1) = 1$, we have $\lvert P_n(\sin 2\delta) \rvert \le 1$, $\lvert \partial_\delta P_n \rvert \le 2n < 2n+1$, and $\lvert \partial_\delta^2 P_n \rvert \le 4n^2 \le 2n(2n+1)$, giving the exact geometric tails in `phi_sc_jet` and `interior_Q_bounds`. Moreover, for $\gamma \in (0, \pi)$, $a_j := b_j b_{k-j}$ satisfies $\frac{a_{j+1}}{a_j} = \frac{(2j+1)(2k-2j)}{(2j+2)(2k-2j-1)} \le 1$ whenever $2j + 1 \le k$, so $a_j$ decreases on $0 \le j \le \lfloor (k-1)/2 \rfloor$ from $a_0 = b_k$ and increases symmetrically on the second half to $a_k = b_k$. Since $\lvert \sum_{j=0}^r e^{-2ij\gamma} \rvert \le \frac{1}{\sin\gamma} = \frac{1}{\cos 2\delta}$, Abel summation on each half gives $\lvert P_k(\sin 2\delta) \rvert \le \frac{2 b_k}{\cos 2\delta}$ for all $k \ge 0$.

Because $-\Delta(U + V) = \lvert 1 - w^2 \rvert^{-1}$, we write $v_{\mathrm{rem}, \delta} = [\tilde\phi_\delta / c^2 - q(U_+ + V_+ + U_- + V_-)] - \frac{1}{2} q(V_+ + V_-)$. Expanding $\lvert 1 - 2s\zeta^2 + \zeta^4 \rvert^{-1} = \lvert \sum_{k \ge 0} P_k(s)\zeta^{2k} \rvert^2$ gives the exact $2m$-th cosine mode of $v_{\mathrm{rem}, \delta_c}(e^{-t})/t$ as
$$
e^{-2mt} \sum_{k=0}^\infty \left(\frac{P_k(s_c) P_{k+m}(s_c)}{2(2k+2m+1)} - q(\delta_c)\cos(2m\theta_+)\frac{b_k b_{k+m}}{2k+2m+1}\right)\frac{1 - e^{-2(2k+1)t}}{2(2k+1)t} - q(\delta_c)\cos(2m\theta_+)\frac{\hat V_m(e^{-t})}{t},
$$
with $k \ge K$ tail bounded using $\lvert P_k \rvert \le 2b_k/\cos(2\delta_c)$ and $b_k b_{k+m} \le \frac{1}{\pi k}$ by $c_{\mathrm{tail}} \min(\frac{1}{K-1}, \frac{1}{8 t_a (K-1)^2})$ where $c_{\mathrm{tail}} = \frac{1}{\pi\cos^2 2\delta_c} + \frac{1}{4\pi\cos 2\delta_c}$. On the first bin $(0, t_b]$, `vrem_modes_at_dc` evaluates at $t = 0$ with $K_0 = 16000$ via `arb_poly` convolution and adds the Green-kernel Lipschitz bound: for $n = 2m \ge 2$, $\lim_{t\to 0^+} G_n(e^{-t}, s)/t = s^n$, and
$$
\int_0^1 \left\lvert s^n - \frac{G_n(e^{-t}, s)}{t} \right\rvert s\,ds
= \frac{e^{-(n+2)t}}{n+2}\left(\frac{\sinh(nt)}{nt} - 1\right) + \int_{e^{-t}}^1 \left\lvert s^n - \frac{G_n(e^{-t}, s)}{t} \right\rvert s\,ds
\le \frac{t}{6} + \frac{1 - e^{-2t}}{2} \le \frac{7}{6} t,
$$
because for $x = nt > 0$, $\frac{x^2 e^x}{6} - \sinh x + x = \sum_{j \ge 1} \frac{x^{2j}}{6(2j-2)!} + \sum_{j \ge 1} (\frac{1}{6(2j-1)!} - \frac{1}{(2j+1)!}) x^{2j+1} > 0$ (so $\frac{e^{-x}(\sinh x - x)}{x^2} < \frac{1}{6}$), and on $[e^{-t}, 1]$ both $s^n$ and $G_n/t$ lie in $[0, 1]$. For $m = 0$, $1 - G_0/t$ vanishes on $[0, e^{-t}]$ and lies in $[0, 1]$ on $[e^{-t}, 1]$, giving $\le t$. Since $\lvert \hat F_{\mathrm{rem}, 2m}(s) \rvert \le \frac{C_{t0}}{4\pi m}$, this gives the Lipschitz error $\frac{7}{6} t_b \frac{C_{t0}}{4\pi m}$ (and $t_b C_{F,\infty}$ for $m = 0$). Using angular monotonicity of $U$ and $V$ on $[0, \pi/2]$ (Lemma 4.3) and `v_rem_shift_ot`, `certify_phid_band` produces certified lower/upper bounds on $\tilde\phi_\delta(e^{-t}, \theta)/t$ and on $(\tilde\phi_\delta(e^{-t}, \theta_+ + \psi) - A(\delta) U(e^{-t}, \psi))/t$ for $\lvert \psi \rvert \le 0.1, 0.02, 0.005$.

*Polar $R_4$ tail (`r4_polar_coeffs`, `r4_polar_tail`, `phi_a_minus_m_polar_jet`) and interior grid.* First note the unimodal odd-sum inequality: if $g : [0, \infty) \to [0, \infty)$ increases on $[0, x_*]$ and decreases on $[x_*, \infty)$, then $\sum_{k \text{ odd}} g(k) \le \frac{1}{2}\int_0^\infty g(x)\,dx + g(x_*)$ (for consecutive odd integers $k_1 < x_* < k_2 = k_1 + 2$, $\int_{k_1}^{k_2} g \ge 2\min(g(k_1), g(k_2))$, while $\max(g(k_1), g(k_2)) \le g(x_*)$, and the remaining terms are bounded by $\frac{1}{2}\int$ on adjacent intervals of length $2$; if $x_* \le 1$, drop $k_1$). Applying this to $g(x) = x^q e^{-ux}$ ($q \ge 1$, $u > 0$, $x_* = q/u$) and using $(q/e)^q \le q!$ (from $e^q \ge q^q/q!$) gives
$$
2 \sum_{\substack{k \ge 1 \\ k \text{ odd}}} k^q e^{-ku} \le \frac{q!}{u^{q+1}} + \frac{2 q!}{u^q} = \frac{2 q!}{u^{q+1}}\left(u + \frac{1}{2}\right).
$$
In (8), set $u = \pi a^2/2$ and $n = 2m$ ($m \ge 2$). Since $\lvert \operatorname{sech}^{(j)}(ku) \rvert \le 2 k^j e^{-ku}$ for $j = 0, 1, 2$, differentiating $c_{2m}(a^2) = -\frac{2^{m+1}\pi^{m-2}}{(2m)!} u^{m-1} \sum_{k \text{ odd}} (-1)^{(k-1)/2} k^{2m-3} \operatorname{sech}(ku)$ with respect to $u$ and using $a^2 \partial_{a^2} = u\partial_u$, $(a^2)^2 \partial_{a^2}^2 = u^2 \partial_u^2$, and $C_u := \frac{4}{\pi^2} u(u + \frac{1}{2})$ yields
$$
\lvert c_{2m} \rvert \le C_u \left(\frac{4}{a^2}\right)^m D_0(m), \qquad
\lvert a^2 c_{2m}' \rvert \le C_u \left(\frac{4}{a^2}\right)^m D_1(m), \qquad
\lvert a^4 c_{2m}'' \rvert \le C_u \left(\frac{4}{a^2}\right)^m D_2(m),
$$
where $D_0(m) = \frac{1}{n(n-1)(n-2)}$, $D_1(m) = \frac{(m-1) + (2m-2)}{n(n-1)(n-2)} = \frac{3/2}{n(n-1)}$, and $D_2(m) = \frac{9/4}{n}$ (since $\frac{(m-1)(m-2) + 2(m-1)(2m-2) + (2m-1)(2m-2)}{n(n-1)(n-2)} = \frac{9m - 8}{2n(n-1)} < \frac{9}{4n}$). For $\rho = 4 s_{\mathrm{hi}} / a_{\mathrm{lo}}^2 < 1$, all three factors (as well as $m D_0 = \frac{1/2}{(n-1)(n-2)}$, $m D_1 = \frac{3/4}{n-1}$, and $m(m-1) D_0 = \frac{1/4}{n-1}$ when $w(\tau) = z(\tau)^2$ varies with $\lvert w \rvert \le s_0$, $\lvert w' \rvert \le q_1 s_0$, $\lvert w'' \rvert \le q_2 s_0$) decrease in $m$, giving the exact geometric tails in `r4_polar_tail` and `phi_a_minus_m_polar_jet`. Away from the polar radius ($\rho > 0.65$), `phi_a_minus_m_jet` evaluates (4) directly (swapping $(a, x, y) \leftrightarrow (1/a, y, x)$ when the $y$-boundary gap is larger), writing $\frac{\cosh(k\pi a x)}{\cosh(k\pi a^2/2)} = (e^{-k u_-} + e^{-k u_+}) h(u_0)$ with $h(u_0) = (1 + e^{-k u_0})^{-1}$ satisfying $0 < h < 1$, $\lvert h' \rvert = k h(1-h) \le k$, $\lvert h'' \rvert = k^2 h(1-h)\lvert 1 - 2h \rvert \le k^2$, yielding the exact `Jet2` tail. Finally, `interior_Q_bounds` writes $\tilde\phi_\tau(\zeta) = m(t(\tau)) - \frac{c^2}{4} r^2(1 - \gamma\cos 2\theta) + r^4 Q_\tau(\zeta)$ and $\log(\lvert \Phi_\tau'(\zeta) \rvert^2 / c^2) = r^2 L_J(\zeta)$ on $r \le r_c$ using norm-jets and $h_4(\xi) = (\cosh\xi - 1 - \xi^2/2)/\xi^4 = \sum_{j \ge 0} \frac{\xi^{2j}}{(2j+4)!}$ (so $\lvert h_4 \rvert, \lvert h_4' \rvert, \lvert h_4'' \rvert \le \frac{1}{24} e^{\lvert \xi \rvert}$), and `build_interior_grid` combines these on $r \in [0.20, 0.90]$ (14 radial bins, each split into 4 sub-bins and 36 angular bins in $[0, \pi/2]$).

---

## 5. The square minimizer $f_0$ and dual equation (Module A2)

### 5.1. Pullback, Cauchy–Pompeiu, and the dual holomorphic function $q_0$

Fix $B \ge 110$ (in the proof, $B \ge 130$) and let $f_0 = F_0 \circ \Phi_0 \in H^1_{0, C_4}(\mathbb{D})$, where $F_0$ is the minimizer of Lemma 2.5. Then $D_0(f_0) = 1$, $N_0(f_0) = \mu_0 := \mu_0(B)$, $f_0(\bar\zeta) = \overline{f_0(\zeta)}$, and $M_0 = \int_{\mathbb{D}} f_0 \rho_0\,dA \in [0, \sqrt{Z_0}]$, where $Z_0 = Z_0(B) = \int_{\mathbb{D}} \rho_0\,dA$. By Lemma 2.3, on any interval $B \in [B_a, B_b]$ (with $B_b = \infty$ allowed and $2 m_0 B_a > 1$), setting $z_0 = 1 - e^{-B_a/8}$, $Z_{0,\min} = \frac{2\pi}{B_a} e^{2B_a m_0} z_0 > 2$, and $\mu_{\mathrm{fac}} = (1 - 2/Z_{0,\min})^{-1}$, we have
$$
Z_0 \ge z_0 \frac{2\pi}{B} e^{2B m_0}, \qquad \mu_0 Z_0 \le 2 B \mu_{\mathrm{fac}}, \qquad
\mu_0 \le c_{\mu_0} B^2 e^{-2B m_0}, \quad c_{\mu_0} := \frac{\mu_{\mathrm{fac}}}{\pi z_0}. \tag{39}
$$
Throughout, functions $B^p e^{-\lambda B}$ ($\lambda > 0$, $p \ge 0$) are strictly log-concave on $(0, \infty)$ with unique maximum at $B_* = p/\lambda$, giving the exact bound `_max_Bp_exp` on $[B_a, B_b]$ (or $[B_a, \infty)$).

Recall the Cauchy–Pompeiu formula: for every $f \in H^1_0(\mathbb{D})$,
$$
f(z) = \frac{1}{\pi} \int_{\mathbb{D}} \frac{\partial_{\bar\eta} f(\eta)}{z - \eta}\,dA(\eta) \qquad \text{for a.e. } z \in \mathbb{D} \tag{40}
$$
(proved for $f \in C_c^\infty(\mathbb{D})$ by Green's theorem since $\partial_{\bar z}(\frac{1}{\pi z}) = \delta_0$, and extended to $H^1_0(\mathbb{D})$ by density since convolution with $\frac{1}{\pi z}\mathbf{1}_{\lvert z \rvert < 2}$ is bounded on $L^2(\mathbb{D})$ by Young's inequality; when $f$ is continuous and the right-hand side is continuous, equality holds pointwise).

Set $g_0 := w_0^{-1} \partial_{\bar\eta} f_0 = e^{2B\tilde\phi_0} \partial_{\bar\eta} f_0 \in L^2(\mathbb{D})$, and for $\delta \in (-\pi/4, \pi/4)$ define
$$
I_\delta := 4 \int_{\mathbb{D}} \lvert g_0 \rvert^2 w_\delta \, dA, \qquad \text{so } I_0 = N_0(f_0) = \mu_0. \tag{41}
$$

**Lemma 5.1 (Dual representation and orthogonality system).** *Suppose $M_0 > 0$, and put $c_* = \frac{\mu_0 M_0}{4\pi}$. Define*
$$
e_0(\eta) = \frac{1}{M_0} \int_{\mathbb{D}} \frac{\zeta}{\eta - \zeta} \overline{f_0(\zeta)} \rho_0(\zeta)\,dA(\zeta)
= \frac{1}{M_0} \int_{\mathbb{D}} \frac{\zeta^4}{\eta^4 - \zeta^4} \overline{f_0(\zeta)} \rho_0(\zeta)\,dA(\zeta). \tag{42}
$$
*Then there exists a holomorphic function $q_0$ on $\mathbb{D}$ of the form $q_0(\eta) = \sum_{j=0}^\infty \hat q_j (-\eta^4)^j$ with $\hat q_0 = 1$ and $\hat q_j \in \mathbb{R}$ such that, setting $Q_0 = q_0 + e_0$,*
$$
\overline{g_0(\eta)} = -\frac{c_*}{\eta} Q_0(\eta) \qquad (\text{a.e. } \eta \in \mathbb{D}). \tag{43}
$$
*Writing $w_0(e^{-t}, \alpha) = \sum_{m \in \mathbb{Z}} \hat w_m(t) e^{im\alpha}$ (with $\hat w_{-m} = \hat w_m \in \mathbb{R}$), the coefficients $(\hat q_j)$ satisfy the infinite linear system*
$$
\sum_{j=0}^\infty A_{k, j} \hat q_j = -b_k \quad (k \ge 1), \qquad
A_{k, j} = \int_0^\infty e^{-4(k+j)t} \hat w_{k-j}(t)\,dt, \qquad
b_k = \frac{1}{2\pi} \int_{\mathbb{D}} w_0(\eta) e_0(\eta) (-\bar\eta^4)^k \frac{dA(\eta)}{\lvert \eta \rvert^2}, \tag{44}
$$
*and the diagonal entries $d_k := A_{k, k}$ satisfy $d_k^{-1} \le 8k + B/\pi$ for all $k \ge 1$. Moreover, $q_0 \in L^2(\mathbb{D}, w_0 \lvert \eta \rvert^{-2} dA)$ away from $0$, and specifically $\sum_{j \ge 0} \hat q_j^2 d_j < \infty$ (with the series in (44) converging in $L^2$ on $\mathbb{D}$).*

*Proof.* Pulling back (15) to $\mathbb{D}$ gives $4\int_{\mathbb{D}} g_0 \overline{\partial_{\bar\eta}\varphi}\,dA = \mu_0 \int_{\mathbb{D}} f_0 \bar\varphi \rho_0\,dA$ for all $\varphi \in H^1_0(\mathbb{D})$. Taking conjugates and testing with $\varphi \in C_c^\infty(\mathbb{D})$ yields $\partial_{\bar\eta}\overline{g_0} = -\frac{\mu_0}{4} \overline{f_0}\rho_0$ in $\mathcal{D}'(\mathbb{D})$. Since $f_0 \rho_0 \in L^1(\mathbb{D})$ (in fact $L^2$ on compact subsets, and $\int \lvert f_0 \rvert \rho_0 \le \sqrt{Z_0}$), the Cauchy transform $C(\eta) := \frac{\mu_0}{4\pi}\int_{\mathbb{D}} \frac{\overline{f_0(\zeta)}\rho_0(\zeta)}{\eta - \zeta}\,dA(\zeta)$ lies in $L^1(\mathbb{D})$ and satisfies $\partial_{\bar\eta} C = \frac{\mu_0}{4}\overline{f_0}\rho_0$ in $\mathcal{D}'(\mathbb{D})$. By Weyl's lemma, $\tilde h_0 := -c_*^{-1}(\overline{g_0} + C)$ agrees a.e. with a holomorphic function on $\mathbb{D}$. Using $\frac{1}{\eta - \zeta} = \frac{1}{\eta}(1 + \frac{\zeta}{\eta - \zeta})$ and $\int \overline{f_0}\rho_0 = M_0$, we get $C(\eta) = \frac{c_*}{\eta}(1 + e_0(\eta))$; averaging $\zeta \mapsto i^\ell \zeta$ ($\ell = 0, 1, 2, 3$) and using $C_4$-invariance of $f_0\rho_0$ gives the second formula in (42). Setting $q_0(\eta) = 1 + \eta \tilde h_0(\eta)$ yields (43) with $q_0(0) = 1$.

Because $f_0(i\eta) = f_0(\eta)$, we have $(\partial_{\bar\eta} f_0)(i\eta) = i(\partial_{\bar\eta} f_0)(\eta)$, so $(i\eta)\overline{g_0(i\eta)} = \eta\overline{g_0(\eta)}$; similarly $e_0(i\eta) = e_0(\eta)$, hence $q_0(i\eta) = q_0(\eta)$. Because $f_0(\bar\eta) = \overline{f_0(\eta)}$, $\overline{g_0(\bar\eta)} = g_0(\eta)$ and $e_0(\bar\eta) = \overline{e_0(\eta)}$, so $q_0(\bar\eta) = \overline{q_0(\eta)}$. Thus $q_0(\eta) = \sum_{j=0}^\infty \hat q_j (-\eta^4)^j$ with $\hat q_j \in \mathbb{R}$ and $\hat q_0 = 1$.

For any $k \ge 1$, since $f_0 \in H^1_0(\mathbb{D})$ and $\eta^{4k-1}$ is holomorphic, integrating by parts gives $\int_{\mathbb{D}} (\partial_{\bar\eta} f_0) \eta^{4k-1}\,dA = 0$. Taking conjugates and substituting $\overline{\partial_{\bar\eta} f_0} = w_0 \overline{g_0} = -\frac{c_*}{\eta} w_0(q_0 + e_0)$ gives $\int_{\mathbb{D}} w_0(q_0 + e_0)(-\bar\eta^4)^k \frac{dA}{\lvert \eta \rvert^2} = 0$ (note $\lvert \eta \rvert^{4k-2} \le 1$ and $\lvert g_0 \rvert \in L^2(\mathbb{D})$, while $C \in L^1(\mathbb{D})$, so $\tilde h_0 \in L^2(\mathbb{D})$ in fact follows from $C \in L^2(\mathbb{D})$ since $f_0\rho_0 \in L^{5/2}$ near $\partial\mathbb{D}$ by Section 5.2 and $L^2$ in the interior). Since $w_0 \ge e^{-2B m_0} > 0$ and $\tilde h_0 \in L^2(\mathbb{D})$, the partial sums of $q_0(\eta) - 1 = \eta \tilde h_0(\eta)$ converge to $q_0 - 1$ in $L^2(\mathbb{D}, \lvert \eta \rvert^{-2} dA)$, which gives $\sum_{j \ge 1} \hat q_j^2 d_j < \infty$ (as $d_j \le \frac{1}{8j}$) and allows exchanging $\sum_{j \ge 0}$ with $\int_{\mathbb{D}}$ (since $w_0 \lvert \eta \rvert^{4k-1} \in L^2(\mathbb{D})$ for $k \ge 1$). Changing to $\eta = e^{-t+i\theta}$, $\alpha = 4\theta - \pi$, $\frac{dA}{\lvert \eta \rvert^2} = dt\,d\theta$ yields (44). Finally, by Jensen's inequality and $\hat\phi_0(e^{-t}) \le \frac{t}{2\pi}$ (Section 4.4), $\hat w_0(t) \ge e^{-2B\hat\phi_0(e^{-t})} \ge e^{-Bt/\pi}$, so $d_k = \int_0^\infty e^{-8kt}\hat w_0(t)\,dt \ge (8k + B/\pi)^{-1}$. $\square$

*Remark (membership of $(\hat q_j)_{j \ge 1}$ in $\ell^1$).* Note that in Section 6 we solve $(I + \mathcal{M}) \hat q_+ = -D^{-1}(A_{+,0} + b)$ in $\ell^1(\mathbb{N})$ where $D = \operatorname{diag}(d_k)_{k \ge 1}$ and $\mathcal{M}_{k, j} = d_k^{-1} A_{k, j}$ ($k \neq j$), $\mathcal{M}_{k, k} = 0$. To confirm that the unique $\ell^1$ solution coincides with our actual $\hat q_+ = (\hat q_j)_{j \ge 1}$ (which lies in $\ell^2(d_j)$): whenever $\lVert \mathcal{M} \rVert_{\ell^1 \to \ell^1} < 1$ (or on the high block $j > K$, $\lVert \mathcal{M}_{hh} \rVert_{\ell^1 \to \ell^1} < 1$), note that $\ell^1 \subset \ell^2(d_j)$ (since $d_j \le 1/8$), so the difference $\delta q = \hat q_+ - \tilde q_+ \in \ell^2(d_j)$ satisfies $\sum_{j \ge 1} A_{k, j} \delta q_j = 0$ for all $k \ge 1$ (with $\delta q_0 = 0$). Writing $h(\eta) = \sum_{j \ge 1} \delta q_j (-\eta^4)^j$, we have $h/\eta \in L^2(\mathbb{D})$ (as $d_j \ge e^{-2B m_0}/(8j)$) and $\int_{\mathbb{D}} w_0 \frac{h(\eta)}{\eta} \bar\eta^{4k-1}\,dA = 0$ for all $k \ge 1$; by $L^2$-density of the partial sums of $h/\eta$, $\int_{\mathbb{D}} w_0 \lvert h/\eta \rvert^2\,dA = 0$, hence $h \equiv 0$ and $\hat q_+ = \tilde q_+ \in \ell^1$. (The exact same argument applies to $\hat q_{>K}$ when $\hat q_{\le K}$ is fixed and $\lVert \mathcal{M}_{hh} \rVert_{\ell^1 \to \ell^1} < 1$, since $h(\eta) = \sum_{j > K} \delta q_j (-\eta^4)^j$ is orthogonal to $\eta^{4k-1}$ for all $k > K$ in $L^2(w_0\,dA)$.)

### 5.2. Regularity, Sobolev, and gradient constants (`compute_a2_static`)

**Lemma 5.2 (A priori bounds on $\phi_a$, $F_0$, $f_0$, and $\partial_\alpha \tilde\phi_0$).**
1. *Set $d_{x,\mathrm{hi}} = \frac{4}{\pi^2}(1 - \frac{1}{9} + \frac{1}{25}) + \frac{8}{9\pi^2}\frac{e^{-3\pi}}{1 - e^{-2\pi}}$. Then $\lVert \nabla\phi_1 \rVert_\infty \le G_1 := \sqrt{2}\, d_{x,\mathrm{hi}}$, and for every $a \ge 1$, $\lVert \nabla\phi_a \rVert_\infty \le G_a := \sqrt{d_{x,\mathrm{hi}}^2 + 1/4}$.*
2. *$\lVert \Delta F_0 \rVert_{L^2(R_1)} \le c_{\mathrm{lap}} B \sqrt{\mu_0}$, where $c_{\mathrm{lap}} = 2 G_1 + \frac{\mu_{0,\max}}{\sqrt{2}\pi B_a}$ and $\mu_{0,\max} \ge \sup_{B \ge B_a} \mu_0(B)$.*
3. *$\lvert F_0(z) \rvert \le C_{34} \operatorname{dist}(z, \partial R_1)^{3/4} \lVert \Delta F_0 \rVert_{L^2(R_1)}$ for all $z \in R_1$, with $C_{34} = \frac{2}{\pi^{5/4}} S_{34}^{1/2}$ and $S_{34} = \sum_{m, n \ge 1} m^{3/2}(m^2 + n^2)^{-2}$ (and $\lvert F_0(z) \rvert \le C_0 \lVert \Delta F_0 \rVert_2$ with $C_0 = \frac{2}{\pi^2} S_0^{1/2}$, $S_0 = \sum_{m,n \ge 1} (m^2+n^2)^{-2}$). For $r = \lvert \zeta \rvert \in [0.98, 1)$, $\operatorname{dist}(\Phi_0(\zeta), \partial R_1) \le \frac{2 c_0}{\sqrt{s_{4,98}}}\sqrt{1 - r}$ where $s_{4,98} = 1 + 0.98 + 0.98^2 + 0.98^3$.*
4. *(Ladyzhenskaya bounds.) $\lVert f_0 \rVert_{L^4(\mathbb{D})} \le \pi^{-1/2}\sqrt{\mu_0}$, and $\lVert \partial_{\bar z} F_0 \rVert_{L^4(R_1)} \le 2^{-1/2} \lVert \nabla F_0 \rVert_2^{1/2} \lVert \Delta F_0 \rVert_2^{1/2} \le \sqrt{c_{\mathrm{lap}} B}\,\sqrt{\mu_0}$. Hence for any $r_p \in (0, 1)$, $\lVert \partial_{\bar\eta} f_0 \rVert_{L^4(\lvert \eta \rvert \le r_p)} \le (\frac{c_0}{\sqrt{1 - r_p^4}})^{1/2} \sqrt{c_{\mathrm{lap}} B}\,\sqrt{\mu_0}$.*
5. *For all $t > 0$, $\lVert \partial_\alpha \tilde\phi_0(e^{-t}, \cdot) \rVert_{L^2(d\alpha/(2\pi))} \le C_{dp, u}\sqrt{t} + C_{dp, v1} t + C_{dp, v2} t^{3/2}$ with $C_{dp, u} = \frac{c_0^2}{8}\sqrt{\frac{2 c_{ux2}}{\pi}}$, $C_{dp, v1} = c_0^2 (2\sum_{m \ge 1} m^2 \hat\nu_{v_4, m}^2)^{1/2} \le \frac{c_0^2}{8\sqrt{3}}$, and $C_{dp, v2} = \frac{9 c_0^2}{16\pi}$. Also $\lVert \partial_\alpha \tilde\phi_0(e^{-t}, \cdot) \rVert_2 \le C_{dp, u} + C_{dp, v}$ for all $t > 0$ (where $C_{dp, v} = c_0^2 C_{dv4}$).*

*Proof.* (1) In (6), write $\tanh u = 1 - \frac{2 e^{-2u}}{1 + e^{-2u}}$ with $u = k\pi a^2/2$. For $a \ge 1$, the alternating series $\sum_{k \text{ odd}} (-1)^{(k-1)/2} k^{-2} < 1 - \frac{1}{9} + \frac{1}{25}$; dropping the negative $k \equiv 1 \pmod 4$ correction terms, the remaining $k \equiv 3 \pmod 4$ terms are bounded by $\sum_{j \ge 0} \frac{2}{9} e^{-(3+4j)\pi a^2} \le \frac{2 e^{-3\pi}}{9(1 - e^{-2\pi})}$. Dividing by $a \ge 1$ gives $\lVert \partial_x \phi_a \rVert_\infty \le d_{x,\mathrm{hi}}$. At $a = 1$, $\lVert \partial_y \phi_1 \rVert_\infty = \lVert \partial_x \phi_1 \rVert_\infty$; for $a \ge 1$, (6) gives $\lVert \partial_y \phi_a \rVert_\infty < \frac{1}{2a} \le \frac{1}{2}$.

(2) Since $\lVert \nabla F_0 \rVert_2^2 = 4\lVert \partial_{\bar z} F_0 \rVert_2^2 \le \mu_0$, $\lVert F_0 \rVert_2 \le \frac{1}{\sqrt{2}\pi}\lVert \nabla F_0 \rVert_2 \le \frac{\sqrt{\mu_0}}{\sqrt{2}\pi}$, and $\lvert \partial_z \phi_1 \rvert = \frac{1}{2}\lvert \nabla\phi_1 \rvert \le G_1/2$, Lemma 2.5(3) yields $\lVert \Delta F_0 \rVert_2 \le (2 G_1 B + \frac{\mu_0}{\sqrt{2}\pi})\sqrt{\mu_0}$.

(3) Expand $F_0 = \sum_{m, n \ge 1} c_{m,n} e_{m,n}$ with $\sum \pi^4(m^2+n^2)^2 \lvert c_{m,n} \rvert^2 = \lVert \Delta F_0 \rVert_2^2$. By symmetry assume $d := \operatorname{dist}(z, \partial R_1) = \frac{1}{2} - \lvert x \rvert$; then $\lvert e_{m,n}(z) \rvert \le 2\min(1, m\pi d) \le 2(m\pi d)^{3/4}$, and Cauchy–Schwarz gives the bound (and continuity of $F_0$ on $\overline{R_1}$). The tails beyond $N = 200$ satisfy: for $S_0$, each square $[m-1, m] \times [n-1, n]$ with $\max(m, n) > N$ lies in $\{x^2 + y^2 \ge N^2\}$, giving $\le \int_0^{\pi/2}\int_N^\infty r^{-3}\,dr\,d\theta = \frac{\pi}{4N^2}$; for $S_{34}$, $m > N$ gives $\sum_{m > N} m^{3/2} \int_0^\infty (m^2 + y^2)^{-2}\,dy = \frac{\pi}{4}\sum_{m > N} m^{-3/2} \le \frac{\pi}{2\sqrt{N}}$, and $m \le N, n > N$ gives $N^{5/2}\sum_{n > N} n^{-4} \le \frac{1}{3\sqrt{N}}$. For the distance bound, integrate $\lvert \Phi_0'(\sigma e^{i\theta}) \rvert \le c_0 (1 - \sigma^4)^{-1/2} \le c_0 (s_{4,98}(1-\sigma))^{-1/2}$ from $\sigma = r$ to $1$.

(4) For $g \in C_c^\infty(\mathbb{D})$, averaging $\int_{-\infty}^x$ and $\int_x^\infty$ of $\partial_x \lvert g \rvert^2$ gives $\lvert g(x, y) \rvert^2 \le \int_{\mathbb{R}} \lvert g \rvert \lvert \partial_x g \rvert\,dx$, and similarly in $y$; multiplying and integrating yields $\lVert g \rVert_4^4 \le \lVert g \rVert_2^2 \lVert \partial_x g \rVert_2 \lVert \partial_y g \rVert_2 \le \frac{1}{2}\lVert g \rVert_2^2 \lVert \nabla g \rVert_2^2$. Since $\mathbb{D} \subset (-1, 1)^2$, $\lambda_1(-\Delta_D^{\mathbb{D}}) \ge \pi^2/2$, so $\lVert g \rVert_2^2 \le \frac{2}{\pi^2}\lVert \nabla g \rVert_2^2$ and $\lVert g \rVert_4 \le \pi^{-1/2}\lVert \nabla g \rVert_2$. By density, $\lVert f_0 \rVert_4 \le \pi^{-1/2}\sqrt{\mu_0}$. Next, let $F = u + iv$ be a finite Dirichlet sine sum on $R_1$ (dense in $H^2 \cap H^1_0(R_1)$). For each $y$, $\int_{-1/2}^{1/2} u_x(s, y)\,ds = 0$, so $u_x(x_0, y) = 0$ for some $x_0$, giving $u_x(x, y)^2 \le 2\int_{-1/2}^{1/2} \lvert u_x \rvert \lvert u_{xx} \rvert\,ds$; similarly for $v_x$, so $\lvert F_x(x, y) \rvert^2 \le 2\int_{-1/2}^{1/2} \lvert F_x \rvert \lvert F_{xx} \rvert\,ds$. For each $x$, $F_x(x, \pm 1/2) = 0$, so averaging from $-1/2$ and $1/2$ gives $\lvert F_x(x, y) \rvert^2 \le \int_{-1/2}^{1/2} \lvert F_x \rvert \lvert F_{xy} \rvert\,dt$. Multiplying, integrating, and passing to the $H^2$ limit $F_0$ yields $\lVert \partial_x F_0 \rVert_4^4 \le 2\lVert \partial_x F_0 \rVert_2^2 \lVert \partial_{xx} F_0 \rVert_2 \lVert \partial_{xy} F_0 \rVert_2$. By $C_4$-invariance, $\lVert \partial_x F_0 \rVert_2^2 = \lVert \partial_y F_0 \rVert_2^2 = \frac{1}{2}\lVert \nabla F_0 \rVert_2^2$ and $\lVert \partial_{xx} F_0 \rVert_2^2 = \lVert \partial_{yy} F_0 \rVert_2^2$, so Lemma 2.5(3) gives $2\lVert \partial_{xx} F_0 \rVert_2 \lVert \partial_{xy} F_0 \rVert_2 \le \lVert \partial_{xx} F_0 \rVert_2^2 + \lVert \partial_{xy} F_0 \rVert_2^2 = \frac{1}{2}\lVert \Delta F_0 \rVert_2^2$. Hence $\lVert \partial_x F_0 \rVert_4 = \lVert \partial_y F_0 \rVert_4 \le 2^{-1/2}\lVert \nabla F_0 \rVert_2^{1/2}\lVert \Delta F_0 \rVert_2^{1/2}$, and $\lVert \partial_{\bar z} F_0 \rVert_4 \le \frac{1}{2}(\lVert \partial_x F_0 \rVert_4 + \lVert \partial_y F_0 \rVert_4)$ satisfies the same bound. Changing variables via $\Phi_0$ gives $\int_{\lvert \eta \rvert \le r_p} \lvert \partial_{\bar\eta} f_0 \rvert^4\,dA = \int_{\Phi_0(B_{r_p})} \lvert \partial_{\bar z} F_0 \rvert^4 \lvert \Phi_0' \rvert^2\,dx\,dy$, completing (4).

(5) By Lemmas 4.2(3) and 4.3, $0 \le -\partial_\psi U(e^{-2t+i\psi}) \le e^{-2t}\cos\psi\,\operatorname{asym}(u)$ for $\psi \in [0, \pi/2]$ ($u = \sin\psi/\sinh 2t$). Since $\partial_\alpha U_4 = \frac{1}{8}\partial_\psi U$ and $\cos\psi\,d\psi = \sinh(2t)\,du$,
$$
\frac{1}{2\pi}\int_0^{2\pi} \lvert \partial_\alpha U_4 \rvert^2\,d\alpha
\le \frac{e^{-4t}\sinh(2t)}{32\pi} \int_0^{1/\sinh(2t)} \operatorname{asym}(u)^2\,du
\le \frac{e^{-4t}\sinh(2t)}{64\pi} c_{ux2}.
$$
Since $e^{-4t}\sinh(2t) = e^{-2t}\frac{1 - e^{-4t}}{2} \le \min(2t, \frac{1}{2})$, we get $\lVert \partial_\alpha(c_0^2 U_4) \rVert_2 \le C_{dp, u}\min(\sqrt{t}, 1)$. For $v_0^{(4)} = v_{\mathrm{main}} + R$, Parseval and Lemma 4.4(1),(3) give $\lVert \partial_\alpha v_{\mathrm{main}} \rVert_2 \le t e^{-4t} (2\sum_{m \ge 1} m^2 \hat\nu_{v_4, m}^2)^{1/2}$ and $\lVert \partial_\alpha R \rVert_2 \le \frac{9}{8\pi} t^2 (2\sum_{m \ge 1} e^{-8mt})^{1/2} = \frac{9}{8\pi} t^2 (\frac{e^{-4t}}{\sinh 4t})^{1/2} \le \frac{9}{16\pi} e^{-2t} t^{3/2}$ (since $\sinh 4t \ge 4t$). For $t > 1$, $t e^{-4t} < 1$ and $t^{3/2} e^{-2t} < 1$ give the uniform bound $C_{dp, u} + C_{dp, v}$. $\square$

### 5.3. Bounds on $\varepsilon_f$, $M_0$, $f_0$, $e_0$, $\lVert D^{-1} b \rVert_1$, and $J_{I_0}$ (`a2_bounds_for_B`)

We also use the elementary angular kernel bound (`ang_inv_sq` / `_ang_inv_sq`): for $\lvert z \rvert = r \in [r_0, r_1]$, $\lvert \eta \rvert = s \in [s_0, s_1]$, and $d_0 > 0$,
$$
\frac{1}{2\pi}\int_{\lvert z - \eta \rvert \ge d_0} \frac{d\theta_\eta}{\lvert z - \eta \rvert^2}
\le \min\!\left(\frac{1}{d_0^2},\, \frac{1}{d_0\sqrt{r_0 s_0}},\, \frac{1}{\lvert s^2 - r^2 \rvert}\right) \tag{45}
$$
(the second term when $r_0, s_0 > 0$, the third when $[r_0, r_1] \cap [s_0, s_1] = \emptyset$). Indeed, the third is the exact Poisson integral $\frac{1}{2\pi}\int_0^{2\pi} \frac{d\theta}{r^2 + s^2 - 2rs\cos\theta} = \frac{1}{\lvert s^2 - r^2 \rvert}$; for the second, $\lvert z - \eta \rvert \ge 2\sqrt{rs}\sin(\theta/2) \ge \frac{2\sqrt{rs}}{\pi}\theta$ on $[0, \pi]$, so splitting $\frac{1}{\pi}\int_0^\pi$ at $\theta_1 = \frac{\pi d_0}{2\sqrt{rs}}$ bounds $[0, \min(\pi, \theta_1)]$ by $\frac{\theta_1}{\pi d_0^2} = \frac{1}{2 d_0\sqrt{rs}}$ and $[\theta_1, \pi]$ (if $\theta_1 < \pi$) by $\frac{\pi}{4rs}\int_{\theta_1}^\pi \theta^{-2}\,d\theta \le \frac{1}{2 d_0\sqrt{rs}}$.

1. *Flatness $\varepsilon_f$ and $M_0 > 0$:* Set $c_{f_0} = -\frac{1}{\pi}\int_{\lvert \eta \rvert \ge 0.74} \eta^{-1}\partial_{\bar\eta} f_0(\eta)\,dA(\eta)$. By Cauchy–Schwarz and $4\int \lvert \partial_{\bar\eta} f_0 \rvert^2 w_0^{-1} = \mu_0$, $\lvert c_{f_0} \rvert \sqrt{Z_0} \le \sqrt{\mu_{\mathrm{fac}} W_{74}/\pi} \le \sqrt{\mu_{\mathrm{fac}} W_{70}/\pi}$, where $W_{r_0} \ge \frac{B}{2\pi}\int_{r_0 \le \lvert \eta \rvert < 1} w_0 \lvert \eta \rvert^{-2}\,dA$ (`_w0_int_upper`). By $C_4$-symmetry of $f_0$, averaging $\eta \mapsto i^\ell \eta$ in (40) replaces $\frac{1}{z - \eta}$ by $\frac{\eta^3}{z^4 - \eta^4} = -\frac{1}{\eta} + \frac{z^4}{\eta(z^4 - \eta^4)}$. We bound $\lVert f_0 - c_{f_0} \rVert_{D_0}$ in quadrature over three disjoint regions:
   - $\lvert z \rvert \le 0.70$: for $\lvert \eta \rvert \ge 0.74$, Cauchy–Schwarz and $\frac{1}{2\pi}\int_0^{2\pi} \frac{d\theta_\eta}{\lvert s^4 e^{4i\theta_\eta} - r^4 \rvert^2} = \frac{1}{s^8 - r^8}$ give `Ta_sq`; for $\lvert \eta \rvert < 0.74$, split at $\lvert z - \eta \rvert = d_0 = 0.03$, applying Schur's test on $\lvert z - \eta \rvert < d_0$ (using $\int_{\lvert z-\eta \rvert < d_0} \frac{dA}{\pi\lvert z-\eta \rvert} = 2 d_0$ and $\lvert \tilde\phi_0(z) - \tilde\phi_0(\eta) \rvert \le G_{93} d_0$ where $G_{93} = G_1 c_0 (1 - 0.93^4)^{-1/2} \ge \sup_{B_{0.93}} \lvert \nabla\tilde\phi_0 \rvert$) and Hilbert–Schmidt with (45) on $\lvert z - \eta \rvert \ge d_0$.
   - $\lvert z \rvert \in [0.70, 0.90]$: $\lVert f_0 \rVert_{D_0}$ by the same Schur ($d_0 = 0.03$, staying inside $B_{0.93}$) plus Hilbert–Schmidt split, plus $\lvert c_{f_0} \rvert Z_0([0.70, 0.90])^{1/2}$.
   - $\lvert z \rvert \in (0.90, 1)$: $\lVert f_0 \rVert_{D_0} \le e^{B\phi_{\max, 90}} \lVert F_0 \rVert_{L^2(R_1)} \le \frac{e^{B\phi_{\max, 90}}\sqrt{\mu_0}}{\sqrt{2}\pi}$, plus $\lvert c_{f_0} \rvert Z_0((0.90, 1))^{1/2}$ (using $\int_{\lvert z \rvert > 0.90} \lvert \Phi_0' \rvert^2\,dA \le \lvert R_1 \rvert = 1$).

   This gives $\lVert f_0 - c_{f_0} \rVert_{D_0} \le \varepsilon_f < 1/2$. Since $\bar f_0 := M_0 / Z_0$ minimizes $\lVert f_0 - c \rVert_{D_0}$ over $c \in \mathbb{C}$, we have $\lVert f_0 - \bar f_0 \rVert_{D_0} \le \varepsilon_f$ and $M_0 / \sqrt{Z_0} = \sqrt{1 - \lVert f_0 - \bar f_0 \rVert_{D_0}^2} \ge \sqrt{1 - \varepsilon_f^2} > 0$.

2. *Pointwise bound on $f_0$ (`f0_pt_max`):* For $\lvert z \rvert \in [r_l, r_u]$ and $r_p = r_u + d_1 \le 0.96$, set $d_0 = B^{-3} < d_1$ in (40) (valid pointwise since $f_0$ is continuous and $\partial_{\bar\eta} f_0 \in L^4_{\mathrm{loc}}$). On $\lvert z - \eta \rvert < d_0$, Hölder $(4, 4/3)$ with Lemma 5.2(4) and $\lVert \lvert z - \eta \rvert^{-1} \rVert_{L^{4/3}(B_{d_0})} = (6\pi d_0^{2/3})^{3/4}$ gives `t_near`; on $d_0 \le \lvert z - \eta \rvert < d_1$, Cauchy–Schwarz with $\int_{d_0}^{d_1} 2\pi \rho^{-1}\,d\rho = 2\pi\log(d_1 B^3)$ and monotonicity of $B \mapsto B^{-1}\log(d_1 B^3)$ when $\log(d_1 B_a^3) > 3$ gives `t_mid`; on $\lvert z - \eta \rvert \ge d_1$, Cauchy–Schwarz with (45) gives `t_far`.

3. *Bound on $e_0(\eta)$ (`e0_inner_at`, `e0_at`):* In (42), split $\lvert \zeta \rvert$ at $0.72$. For $\lvert \zeta \rvert \le 0.72$ and $\lvert \eta \rvert \ge s_{\mathrm{lo}} > 0.72$, write $f_0 = \bar f_0 + (f_0 - \bar f_0)$ and apply Cauchy–Schwarz with $\lVert f_0 - \bar f_0 \rVert_{D_0} \le \varepsilon_f$ to $\frac{r^4}{s_{\mathrm{lo}}^4 - r^4}$. For $\lvert \zeta \rvert \in [0.72, 0.90]$, use `f0_pt_max` and $\int_A \lvert \eta - \zeta \rvert^{-1}\,dA \le \min(2\pi R_{\mathrm{eq}},\, \lvert A \rvert / \sqrt{s_{\mathrm{lo}}^2 - r_1^2})$ (by symmetric decreasing rearrangement onto a disk of radius $R_{\mathrm{eq}} = \sqrt{r_1^2 - r_0^2}$, and Cauchy–Schwarz against the Poisson integral when $s_{\mathrm{lo}} > r_1$). For $[0.90, 0.98]$, use Hölder $(4, 4/3)$ with $\lVert f_0 \rVert_4 \le \pi^{-1/2}\sqrt{\mu_0}$ and rearrangement $\lVert \lvert \eta - \zeta \rvert^{-1} \rVert_{L^{4/3}(A)} \le (6\pi)^{3/4}\sqrt{R_{\mathrm{eq}}}$. For $[0.98, 1)$, use Hölder $(5/2, 5/3)$ with Lemma 5.2(3), $\int_0^{2\pi} \lvert 1 + \zeta^4 \rvert^{-5/2}\,d\theta \le \frac{2}{B_{s,98}(s_{4,98} y)^{3/2}}\int_0^\infty (1+u^2)^{-5/4}\,du \le \frac{10}{3 B_{s,98}(s_{4,98} y)^{3/2}}$ ($y = 1 - r$, $B_{s,98} = 2\cdot 0.98^2/\pi$), and $\lVert \lvert \eta - \zeta \rvert^{-1} \rVert_{L^{5/3}(A_{98})} \le (6\pi R_{\mathrm{eq},98}^{1/3})^{3/5}$ (`C_e0_98`). (This also confirms $f_0\rho_0 \in L^{5/2}$ on $[0.98, 1)$ and $C \in L^2(\mathbb{D})$ in Lemma 5.1.)

4. *Bound on $\lVert D^{-1} b \rVert_1 = \sum_{k \ge 1} \lvert b_k \rvert / d_k \le \sum_{k \ge 1} (8k + B/\pi)\lvert b_k \rvert$:* Split the $(\zeta, \eta)$ integral in (44) into three parts:
   - `b_out` ($\lvert \zeta \rvert = \rho > 0.72$): For $r = \lvert \eta \rvert < \rho$, expand $\frac{\zeta^4}{\eta^4 - \zeta^4} = -\sum_{\ell \ge 0} (\eta/\zeta)^{4\ell}$; the angular integral against $w_0(r) (-\bar\eta^4)^k$ has modulus at most $r^{4k} \lVert w_0(r) \rVert_A$, where $\lVert w_0(r) \rVert_A := \sum_{m \in \mathbb{Z}} \lvert \hat w_m(r) \rvert \le \lVert w_0(r) \rVert_\infty + \frac{\pi}{\sqrt{3}}\lVert \partial_\alpha w_0(r) \rVert_2$ (by Cauchy–Schwarz with $2\sum_{m \ge 1} m^{-2} = \pi^2/3$), bounded both by $e^{-2B\phi_{\min}(\rho)}(1 + c_{wA} B)$ and by $c_{wA,0} + c_{wA,s}\sqrt{B}$ (using Lemma 5.2(5) and $\tilde\phi_0 \ge c_{\mathrm{lin}, 70} t$ on $[0.70, 1)$). Integrating $r^{4k-1}\,dr$ over $(0, \rho)$ and summing gives $\sum_{k \ge 1} (8k + B/\pi)\frac{\rho^{4k}}{4k} \le \frac{2}{1 - \rho^4} + \frac{B}{4\pi}\log\frac{1}{1 - \rho^4}$. For $r > \rho$ ($t \in (0, t_\rho)$, $t_\rho = -\log\rho$), expand $\frac{\zeta^4}{\eta^4 - \zeta^4} = \sum_{\ell \ge 1} (\zeta/\eta)^{4\ell}$; by Cauchy–Schwarz, $\sum_{\ell \ge 1} (\rho/r)^{4\ell}\lvert \hat w_{k+\ell}(t) \rvert \le \frac{1}{\sqrt{e^{8(t_\rho - t)} - 1}}\frac{\lVert \partial_\alpha w_0(t) \rVert_2}{\sqrt{2}\, k}$. Using $\sum_{k \ge 1} e^{-4kt} \le \frac{1}{4t}$ and $\sum_{k \ge 1} k^{-1} e^{-4kt} \le \log(1 + \frac{1}{4t}) \le \frac{1}{2\sqrt{t}}$ (since $\frac{d}{du}(u - \log(1+u^2)) = \frac{(1-u)^2}{1+u^2} \ge 0$), either $e^{8(t_\rho - t)} - 1 \ge 8(t_\rho - t)$ on all of $(0, t_\rho)$ (using $\int_0^{t_\rho} \frac{dt}{\sqrt{t(t_\rho - t)}} = \pi$ and $\int_0^{t_\rho} \frac{dt}{\sqrt{t_\rho - t}} = 2\sqrt{t_\rho}$), or splitting at $t_\rho/2$ (where $e^{8(t_\rho - t)} - 1 \ge e^{4 t_\rho} - 1$ on $[0, t_\rho/2]$ with $w_0 \le e^{-2B c_{\mathrm{lin}, 70} t}$, and $w_0 \le e^{-B c_{\mathrm{lin}, 70} t_\rho}$ on $[t_\rho/2, t_\rho]$) yields `b_out` (with Lemma 5.2(3) and $\int_0^{2\pi} \lvert 1 + \zeta^4 \rvert^{-1}\,d\theta \le \frac{2}{B_{s,98}}\log(2/y)$ on $[0.98, 1)$).
   - `b_in_eta` ($\lvert \zeta \rvert \le 0.72$, $\lvert \eta \rvert < 0.74$): Binned in $s = \lvert \eta \rvert \in [s_0, s_1]$, splitting $\lvert \zeta \rvert$ at $z_c = s_0 - 0.06$ (for $s_0 \ge 0.26$): on $\lvert \zeta \rvert \le z_c$, use `e0_inner_at` and $\int_{s_0}^{s_1} s^{4k-1}\,ds = \frac{s_1^{4k} - s_0^{4k}}{4k}$, summing $\sum_{k \ge 1} 2(s_1^{4k} - s_0^{4k}) = \frac{2(s_1^4 - s_0^4)}{(1-s_0^4)(1-s_1^4)}$ and $\sum_{k \ge 1} \frac{s_1^{4k} - s_0^{4k}}{4\pi k} = \frac{1}{4\pi}\log(1 + \frac{s_1^4 - s_0^4}{1 - s_1^4})$; on $\lvert \zeta \rvert > z_c$, use $s^{4k-2} \le s_1^{4k-2}$ and $\int_{[s_0, s_1]} \lvert \eta - \zeta \rvert^{-1}\,dA \le 2\pi\sqrt{s_1^2 - s_0^2}$.
   - `b_main` ($\lvert \zeta \rvert \le 0.72$, $\lvert \eta \rvert \ge 0.74$): Expand $\frac{\zeta^4}{\eta^4 - \zeta^4} = \sum_{\ell \ge 1} (\zeta/\eta)^{4\ell}$. For each $\ell \ge 1$, Cauchy–Schwarz gives $\sum_{k \ge 1} (8k + B/\pi) e^{-4kt}\lvert \hat w_{k+\ell}(t) \rvert \le \frac{1}{\sqrt{2}}\lVert \partial_\alpha w_0(t) \rVert_2 S_b(t)$, where $S_b(t) := (\sum_{k \ge 1} (\frac{8k + B/\pi}{k+1})^2 e^{-8kt})^{1/2} \le \sqrt{8/t} + \frac{B}{\pi}\sqrt{\frac{\pi^2}{6} - 1}$. Summing $\sum_{\ell \ge 1} (\lvert \zeta \rvert / s)^{4\ell} = \frac{\lvert \zeta \rvert^4}{s^4 - \lvert \zeta \rvert^4}$ yields `e0_inner_at(s_0)`. For finite $B_b$, `_bm_bin_val` sharpens this by summing the first 24 terms of $S_b(t)$ directly, weighting the 16 $\beta$-bins of $\partial_\alpha U_4$ by $e^{-2B_a \Delta\phi}$ using $\tilde\phi_0(t, \alpha) - \tilde\phi_0(t, \pi) \ge c_0^2(U_4(t, \alpha) - U_4(t, \pi))$ (since $\partial_\alpha v_0^{(4)} \le 0$ by Lemma 4.3), keeping the $e^{-4t_l}$ and $e^{-2t_l}$ decay factors of Lemma 5.2(5), and using the superharmonic linear-in-$t$ lower bound $\tilde\phi_0(t, \pi) \ge p_{m,1} + \mathrm{sl}\cdot(t - t_l)$ on $[t_l, t_h]$. When $B_b = \infty$, the same formulas also bound $B^{3/4}\lVert D^{-1} b \rVert_1$ (`B34_b_l1`, since `e0_inner_at(0.98)` is $O(B^{-2})$ and $B^{3/4}\cdot B^{1/2}\cdot B^{-2} = B^{-3/4}$).

5. *Jensen lower bound on $I_0$ (`J_I0_lo`):* By (41) and (43), $\frac{B I_0}{8\pi c_*^2} \ge B\int_0^{t_{74}} \frac{1}{2\pi}\int_0^{2\pi} \lvert q_0 + e_0 \rvert^2 w_0\,d\theta\,dt$ ($t_{74} = -\log 0.74$). Because $q_0$ is holomorphic with $q_0(0) = 1$, $\log\lvert q_0 \rvert^2$ is subharmonic on $\mathbb{D}$, so $\frac{1}{2\pi}\int_0^{2\pi} \log\lvert q_0(e^{-t+i\theta}) \rvert^2\,d\theta \ge 0$ (even if $q_0$ has zeros, by Jensen's formula). Jensen's inequality therefore gives $\frac{1}{2\pi}\int_0^{2\pi} \lvert q_0 \rvert^2 e^{-2B\tilde\phi_0}\,d\theta \ge e^{-2B\hat\phi_0(e^{-t})}$. Using $\hat\phi_0(e^{-t}) \le t/(2\pi)$ gives $J_{\mathrm{jen}} := B\int_0^{t_{74}} e^{-2B\hat\phi_0(e^{-t})}\,dt \ge \pi(1 - e^{-B_a t_{74}/\pi})$; for finite $B_b$, substituting $s = (B/B_b) t \le t$ and using that $\hat\phi_0(e^{-t})/t$ decreases in $t$ gives $J_{\mathrm{jen}} \ge B_b \int_0^{(B_a/B_b) t_{74}} e^{-2B_b \hat\phi_0(e^{-s})}\,ds$, evaluated via `hp0_bins`. By the reverse triangle inequality in $L^2$, $\frac{B I_0}{8\pi c_*^2} \ge (\sqrt{J_{\mathrm{jen, lo}}} - \sqrt{e_{0, w2}})^2 =: J_{I_0, \mathrm{lo}} > 0$. Since $I_0 = \mu_0$ and $c_* = \frac{\mu_0 M_0}{4\pi}$, this also gives the refined upper bound
   $$
   \mu_0 Z_0 \le \frac{2\pi B}{(M_0 / \sqrt{Z_0})^2 J_{I_0, \mathrm{lo}}}. \tag{46}
   $$

---

## 6. Controlling the dual holomorphic function $q_0$ (Module A3)

Write (44) as $(I + \mathcal{M})\hat q_+ = -D^{-1}(A_{+,0} + b)$ on $\ell^1(\mathbb{N})$, where $\hat q_+ = (\hat q_j)_{j \ge 1}$, $D = \operatorname{diag}(d_k)_{k \ge 1}$, $L_k = d_k^{-1}$, and $\mathcal{M}_{k, j} = L_k A_{k, j}$ for $k \neq j$ ($\mathcal{M}_{k, k} = 0$). By the remark after Lemma 5.1, any certified $\ell^1$ contraction bound $\lVert \mathcal{M} \rVert_{\ell^1 \to \ell^1} = \sup_{j \ge 1} \sum_{k \ge 1, k \neq j} L_k \lvert A_{k, j} \rvert \le m_c < 1$ implies $\hat q_+ \in \ell^1$ and hence, for any polynomial $P_K(z) = 1 + \sum_{j=1}^K p_j z^j$,
$$
\lVert q_0 - P_K \rVert_{L^\infty(\mathbb{D})} \le \sum_{j=1}^\infty \lvert \hat q_j - p_j \rvert
\le \frac{\sum_{k=1}^\infty L_k \lvert (A P_K)_k \rvert + \lVert D^{-1} b \rVert_1}{1 - m_c}. \tag{47}
$$
(Taking $P_K \equiv 1$ gives $\lVert q_0 \rVert_\infty \le 1 + \frac{\mathrm{col}_0 + \lVert D^{-1} b \rVert_1}{1 - m_c}$, where $\mathrm{col}_0 = \sum_{k \ge 1} L_k \lvert A_{k, 0} \rvert$.)

### 6.1. Pólya-kernel and single-crossing bounds (`make_polya_pre`, `polya_bounds_on_B`)

Put $y = 2Bt$ and $\sigma_j = 4j/B$ (so $8jt = \sigma_j y$). For $\sigma > 0$, define $D(\sigma) = \int_0^\infty e^{-\sigma y} \hat w_0(y/(2B))\,dy$ and $\hat L(\sigma) = 1/D(\sigma)$ (so $L_j = 2B \hat L(\sigma_j)$ for $j \ge 1$); for a cutoff $y_0 = 2B t_0$, also set $D_{y_0}(\sigma) = \int_0^{y_0} e^{-\sigma y}\hat w_0(y/(2B))\,dy$ and $\hat L_{y_0}(\sigma) = 1/D_{y_0}(\sigma)$ (finite at $\sigma = 0$).

**Lemma 6.1 (Log-convexity of $\hat w_0$ and slope of $\hat L$).** *For every $B > 0$, $t \mapsto \log \hat w_0(t)$ is convex on $(0, \infty)$, and $\hat L'(\sigma) \ge 1$ for all $\sigma > 0$.*

*Proof.* On $\mathbb{D} \setminus \{0\}$, $\Delta \log w_0 = -2B\Delta\tilde\phi_0 = 2B\lvert \Phi_0' \rvert^2 > 0$. Hence for every $c \in \mathbb{R}$, $u_c(\zeta) = \lvert \zeta \rvert^c w_0(\zeta)$ satisfies $\Delta u_c = u_c(\Delta \log u_c + \lvert \nabla\log u_c \rvert^2) \ge 0$. Since $r^2 \Delta = \partial_t^2 + \partial_\theta^2$, averaging over $\theta$ gives $0 \le \partial_t^2(e^{-ct}\hat w_0(t)) = e^{-ct}(\hat w_0'' - 2c\hat w_0' + c^2 \hat w_0)$ for all $c \in \mathbb{R}$. The discriminant of this quadratic in $c$ is nonpositive, so $(\hat w_0')^2 \le \hat w_0 \hat w_0''$, i.e., $\log\hat w_0$ is convex.

Fix $\sigma > 0$, put $D = D(\sigma)$, $h(y) = e^{-\sigma y}\hat w_0(y/(2B))$, and $g(y) = e^{-y/D}$. Then $\int_0^\infty (h - g)\,dy = 0$, $h(0) = g(0) = 1$, and $\log(h/g)$ is convex on $[0, \infty)$ with value $0$ at $0$. Hence either $h \equiv g$, or there exists $y_* > 0$ such that $h \le g$ on $[0, y_*]$ and $h \ge g$ on $[y_*, \infty)$. In both cases $(y - y_*)(h(y) - g(y)) \ge 0$ for all $y \ge 0$, so
$$
-D'(\sigma) - D^2 = \int_0^\infty y\bigl(h(y) - g(y)\bigr)\,dy = \int_0^\infty (y - y_*)\bigl(h(y) - g(y)\bigr)\,dy \ge 0.
$$
Thus $\hat L'(\sigma) = -D'(\sigma)/D(\sigma)^2 \ge 1$. $\square$

In the opposite direction, `polya_bounds_on_B` certifies $C_d$ such that $-D'(\sigma)/D_{y_0}(\sigma)^2 \le C_d$ for all $\sigma \ge 0$ (scanning $\sigma \in [0, 2]$ on 261 bins and bounding $\sigma \ge 2$ analytically; for $k \ge 1$, the $t > t_0$ tail uses $8k(t - t_0) \ge 8(t - t_0)$). Since $D(\sigma) \ge D_{y_0}(\sigma)$ and $-D_{y_0}'(\sigma) \le -D'(\sigma)$, this yields both $\hat L'(\sigma) \le C_d$ ($\sigma > 0$) and $\hat L_{y_0}'(\sigma) \le C_d$ ($\sigma \ge 0$), hence $L_{j+m} - L_j \le 8 C_d m$ for all $j \ge 0, m \ge 1$ (setting $L_0 := 2B \hat L_{y_0}(0)$ and using $L_m \le 2B\hat L_{y_0}(\sigma_m)$).

*Pólya representation and Wiener truncation.* Write $\tilde\phi_0 = \phi_m + \phi_R$, where $\phi_m$ keeps $c_0^2(U_4 + v_{\mathrm{main}})$ plus the first $M_0$ modes of $c_0^2 R$ (and, when $M_0 > 0$, optionally extracts a multiple $c_R$ of $-2\log\lvert 1 - r^4 e^{i\alpha} \rvert = 2\sum_{n \ge 1} \frac{r^{4n}}{n}\cos(n\alpha)$, whose exact derivatives are $\partial_\alpha = -\frac{\sin(\alpha/2)\cos(\alpha/2)}{\rho^2}$ and $-\partial_\alpha^2 = \frac{1 - \cosh(4t) u^2}{2\rho^2(1+u^2)}$ with $\rho = \sqrt{\sinh^2 2t + \sin^2(\alpha/2)}$, $u = \sin(\alpha/2)/\sinh 2t$). Set $w_m = e^{-2B\phi_m}$ and $x = 2B\lVert \phi_R(t) \rVert_A$. Since $w_m$ is even, $2\pi$-periodic, and $C^2$ in $\alpha$ (so $w_m'(0) = w_m'(\pi) = 0$ and $\int_0^\pi w_m'' = 0$), integrating by parts twice yields
$$
\hat w_m(n) = \frac{1}{\pi n^2} \int_0^\pi w_m''(\alpha)(1 - \cos n\alpha)\,d\alpha \qquad (n \ge 1). \tag{48}
$$
Using $\frac{1}{\pi}\sum_{n=1}^\infty \frac{1 - \cos n\alpha}{n^2} = \frac{1}{2}\mathrm{ker}_P(\alpha)$ with $\mathrm{ker}_P(\alpha) := \alpha - \frac{\alpha^2}{2\pi}$, together with $2\sum_{n \ge 1} (-\hat w_m(n)) = \hat w_m(0) - w_m(0)$ and $\lvert \hat w_m(n) \rvert = -\hat w_m(n) + 2(\hat w_m(n))_+$, we obtain
$$
2 \sum_{n=1}^\infty \lvert \hat w_m(n) \rvert \le \hat w_m(0) - w_m(0) + P_{\mathrm{full}}(t), \qquad
P_{\mathrm{full}}(t) := 2 \int_0^\pi \bigl(w_m''(t, \alpha)\bigr)_+ \mathrm{ker}_P(\alpha)\,d\alpha. \tag{49}
$$
In the Wiener algebra $A(\mathbb{T})$, $\lVert w_0 - w_m \rVert_A \le (e^x - 1)\lVert w_m \rVert_A \le (e^x - 1)(2\hat w_m(0) + P_{\mathrm{full}})$ with $\hat w_m(0) \le e^x \hat w_0(0)$, while $\lvert \hat w_m(0) - \hat w_0(0) \rvert + \lvert w_m(0) - w_0(0) \rvert \le 2(e^x - 1)\hat w_0(0)$ (since $w_0(0) \le \hat w_0(0)$). Summing gives $(e^x - 1)[2(2 + e^x - 1)\hat w_0(0) + P_{\mathrm{full}}]$; multiplying by $\sup_{k \ge 1} \frac{8k + B/\pi}{2B} e^{-4kt} \le \frac{1}{2\pi} + \frac{2}{ey}$ (and bounding $\hat L_{y_0}(0)$ by $\lambda_{0,u0}$) yields `R_err_int`.

*Column-sum decomposition and single crossing.* On $[t_{\min}, t_0]$, for a fixed column $j \ge 0$, write $k = j + m$ ($m \ge 1$) and $k = j - m$ ($1 \le m \le j - 1$, empty for $j \in \{0, 1\}$). Put $f_\pm(m, t) = \min(L_j, L_{j \pm m} e^{\mp 4mt})$ and $g_\pm(m, t) = (L_{j \pm m} e^{\mp 4mt} - L_j)_+$, so $L_{j \pm m} e^{-4(2j \pm m)t} = e^{-8jt}(f_\pm(m, t) + g_\pm(m, t))$.
1. *Main part $f_\pm$:* Write $\lvert \int e^{-8jt} f_\pm \hat w_m(m)\,dt \rvert = \int e^{-8jt} f_\pm (-\hat w_m(m))\,dt + 2(\int e^{-8jt} f_\pm \hat w_m(m)\,dt)_+$. In (48), notice that $H_\pm(t) := e^{-8jt} f_\pm(m, t) = \min(L_j e^{-8jt}, L_{j \pm m} e^{-4(2j \pm m)t})$ is nonnegative and nonincreasing in $t$ (since $2j - m > 0$ for $m < j$). An outer $\alpha$-bin is classified `sc_good` if $w_m''(t, \alpha) \le 0$ for all $y \le y_*$ and $\int_{y_{\min}}^{y_*} (-w_m'')\,dy \ge \int_{y_*}^{y_0} (w_m'')_+\,dy$; then $\int H_\pm(y) w_m''(y, \alpha)\,dy \le H_\pm(y_*)(\int_{y_*}^{y_0} (w_m'')_+ - \int_{y_{\min}}^{y_*} (-w_m'')) \le 0$, so its positive-part contribution vanishes (and likewise $\int e^{-8jt}(-w_m'')\,dt \ge 0$ allows extending $\sum_{m=1}^{j-1}$ to $\sum_{m=1}^\infty$). On `sc_good` bins, replacing $f_\pm$ by $L_j$ in $\int e^{-8jt} f_\pm(-w_m'')$ adds at most $\int e^{-8jt}(L_j - f_\pm)(w_m'')_+$:
   - For $f_+$: $L_j - f_+ \le L_j(1 - e^{-4mt})$ (as $L_{j+m} \ge L_j$), and
     $$
     S(\alpha, t) := \frac{1}{\pi}\sum_{m=1}^\infty \frac{(1 - e^{-4mt})(1 - \cos m\alpha)}{m^2}
     = \frac{1}{2\pi}\int_0^{4t} \log\!\left(1 + \frac{\sin^2(\alpha/2)}{\sinh^2(\sigma/2)}\right) d\sigma
     \le \frac{2t}{\pi}\left[\log\!\left(1 + \frac{\alpha^2}{16t^2}\right) + \min\!\left(2,\, \frac{\pi\alpha}{4t}\right)\right]
     $$
     (using $\sin(\alpha/2) \le \alpha/2$, $\sinh(\sigma/2) \ge \sigma/2$, $\int_0^T \log(1 + \alpha^2/\sigma^2)\,d\sigma = T\log(1 + \alpha^2/T^2) + 2\alpha\arctan(T/\alpha)$, and $\arctan z \le \min(z, \pi/2)$), as well as $S(\alpha, t) \le \frac{1}{2}\mathrm{ker}_P(\alpha)$ (`wg`).
   - For $f_-$: since $\hat L_{j-m} \ge \hat L_j - \frac{4 C_d m}{B}$ and $e^{4mt} \ge 1 + \frac{2my}{B}$, we have $(\hat L_j - \frac{4 C_d m}{B}) e^{4mt} - \hat L_j \ge \frac{2m}{B}[y(\hat L_j - C_d \sigma_j) - 2 C_d] \ge 0$ whenever $y(\hat L_j - C_d \sigma_j) \ge 2 C_d$, so $L_j - f_- = 0$; otherwise $L_j - f_- \le L_j$ contributes at most $\frac{1}{4} L_j P_{\mathrm{good}}$.
   - The $L_j$ term sums to $L_j \int e^{-8jt}(\hat w_m(0) - w_m(0))\,dt \le 1 - \mathrm{gap}_{\mathrm{lo}}$ (with $\mathrm{gap}_{\mathrm{lo}} \le L_j \int_{t_{\min}}^{t_0} e^{-8jt} w_0(t, 0)\,dt$, and factor $\frac{1}{2}$ for $j \in \{0, 1\}$ where $k < j$ is empty), while non-`sc_good` bins contribute $L_j P_{\mathrm{bad}}$ (factor $\frac{1}{2}$ for $j \in \{0, 1\}$).
2. *Upper excess `rp` ($g_+$):* Using $L_{j+m} \le L_j + 8 C_d m$ and $e^{4mt} \ge 1 + 4mt$, $g_+(m, t) \le m e^{-4mt}(8 C_d - 4\hat L_j y)_+$. Summing (48) via $\frac{1}{\pi}\sum_{m \ge 1} \frac{e^{-4mt}(1 - \cos m\alpha)}{m} = \frac{1}{2\pi}\log(1 + u^2)$ against $\lvert w_m'' \rvert$ yields `rp`.
3. *Lower excess `rm` ($g_-$, $j \ge 2$):* By Lemma 6.1, $L_{j-m} \le L_j - 8m$. Put $x = 4(j-m)t > 0$, $s = 4mt > 0$, and $u_0' = \frac{t}{2}(L_j - 8j) = \frac{y}{2}(\hat L_j - \sigma_j) \le \frac{y}{4\pi} =: u_0$ (since $\hat L_j \le \sigma_j + \frac{1}{2\pi}$). Setting $F(z) = (z + u_0') e^{-z}$, we have $e^{-8jt} g_-(m, t) \le e^{-4jt} \frac{2}{t}(F(x) - F(x+s))_+$. If $\hat L_j y \le 2$, then $x + s + u_0' = \frac{1}{2}\hat L_j y \le 1$, where $F'(z) = (1 - z - u_0') e^{-z} \ge 0$, so $g_- = 0$. If $\hat L_j y > 2$, set $A_0 = 8 e^{u_0 - 2}$ for $u_0 \le 2$ and $A_0 = 8(u_0 - 1)$ for $u_0 > 2$; then $\sup_{z \ge 0}(-F'(z)) \le A_0/8$ (attained at $\max(0, 2 - u_0')$) and $\sup_{z \ge 0} F(z) \le e A_0/8$ (for $u_0' \le 1$: $e^{u_0'-1}$; for $1 < u_0' \le 2$: $u_0' \le e^{u_0'-1}$; for $u_0' > 2$: $u_0' < e(u_0'-1)$ since $(e-1)u_0' > 2(e-1) > e$). Thus $F(x) - F(x+s) \le \frac{A_0}{8}\min(s, e) \le \frac{A_0 e}{8(1 - e^{-1})}(1 - e^{-s/e})$ (by concavity of $1 - e^{-s/e}$). Summing against (48) using $S(\alpha, t/e)$ cancels $e/t$ and gives `rm_fac` $= \frac{1}{2\pi(1 - e^{-1})}$; alternatively, using $\min(s, e) \le s = 4mt < 4jt$ and $\sum_{m=1}^{j-1} \lvert \hat w_m(m) \rvert \le \frac{1}{2}(\hat w_m(0) + P_{\mathrm{full}})$ with $j\,dt = \frac{\sigma_j}{8}\,dy$ gives `m_cap` $= \frac{\sigma_j}{16}(\hat w_m(0) + P_{\mathrm{full}})$.

For $\sigma_j \ge 16$, `mc_tail` uses $L_k e^{-4kt} \le 2B(\lambda_{0,u} + \frac{2}{ey})$ and $e^{-4jt} \le e^{-8y}$ with (49). For Mode 3a, `M_sup` bounds the block norms $M_{hh} = \sup_{j > K}\sum_{k > K, k \neq j} L_k \lvert A_{k, j} \rvert$ and $M_{hl} = \sup_{1 \le j \le K}\sum_{k > K} L_k \lvert A_{k, j} \rvert$ at $v_K = 2K/B$ by maximizing $(2v + \lambda_{0,u}) e^{-vy}$ over $v = 2k/B \ge v_K$ (at $v_* = \max(v_K, \frac{1}{y} - \frac{\lambda_{0,u}}{2})$), using (49) (with factor $\frac{1}{2}$ for $M_{hl}$ since only $k - j \ge 1$ occurs, and extra $e^{-v_K y}$ for $M_{hh}$).

### 6.2. Polynomial $P_K$ residual certification on $[130, 2640]$ (`build_pk_grid`, `verify_pk_slab`)

On each of the 20 Mode 1 slabs $[B_a, B_b]$ partitioning $[130, 2640]$, `certificate.json` stores exact dyadic coefficients $p_1, \dots, p_K$ ($p_0 = 1$, $28$-bit scale, $K \in [64, 176]$) of $P_K(z) = 1 + \sum_{j=1}^K p_j z^j$. `certify_pk_minmax` verifies $\lVert p \rVert_1 < 2$, so $\lvert P_K(z) \rvert \ge 2 - \lVert p \rVert_1 > 0$ on $\overline{\mathbb{D}}$; by the maximum and minimum modulus principles, evaluating $P_K$ at $2048$ roots of unity via `acb.dft` with Lipschitz margin $\frac{\pi}{2048}\sum_{j=1}^K j\lvert p_j \rvert$ certifies $0 < P_{\min} \le \lvert P_K(z) \rvert \le P_{\max}$ on $\overline{\mathbb{D}}$.

To bound $\sum_{k \ge 1} (8k + \lambda_b)\lvert (A(B) P_K)_k \rvert$ ($\lambda_b = B_b/\pi$) uniformly for $B \in [B_a, B_b]$, put $B_c = (B_a + B_b)/2$, $h = (B_b - B_a)/2$, $b = 2B_c$, and expand $e^{-2B\phi} = \sum_{p=0}^3 (B - B_c)^p f_p(\phi) + R_4(\phi; B)$ with $f_p(\phi) = \frac{(-2\phi)^p}{p!} e^{-b\phi}$. On a graded grid $t_{\min} = 2\times 10^{-7} = t_0' < \cdots < t_{n_t-1}' = 0.60$ (stopped early at $t_e$ once $2B_a \phi_{\min}(t_e) > 30$), `build_pk_grid` evaluates a truncated $\phi_{\mathrm{tr}}(t_i', \alpha_n)$ ($\alpha_n = 2\pi n/N$, $N = 4096$ or $8192$) with certified uniform error $\rho_{\mathrm{tr}, i} \ge \lVert \tilde\phi_0(t_i', \cdot) - \phi_{\mathrm{tr}}(t_i', \cdot) \rVert_\infty$. For $1 \le k \le K_1$ (with $K_1 + K < N/2$), `verify_pk_slab` computes the $N$-point DFT of $f_p(\phi_{\mathrm{tr}}(t_i', \cdot))$, linearly interpolates $g_p(t) = f_p(\tilde\phi_0(t, \cdot))$ on each $[t_a, t_b]$ ($h_t = t_b - t_a$), expands $e^{-4j(t - t_i')}$ to degree $3$ (`arb_poly` convolution), and integrates $e^{-4kt}$ analytically against the resulting polynomials via `_exp_moments_4` ($J_r(x) = \int_0^1 u^r e^{-xu}\,du$, $r = 0, \dots, 4$). Every truncation and discretization error is bounded rigorously:
- *Derivative bounds (`_dt_phi0_l4_sq`, `_phi0_deriv_bounds`):* Differentiating (31) gives $\partial_t \hat\phi_m(e^{-t}) = \frac{c_0^2}{4} e^{-4mt} \sum_{k \ge 0} \frac{b_k b_{k+m}}{4k+4m+1}[2 e^{-(8k+2)t} - \frac{4m}{4k+1}(1 - e^{-(8k+2)t})]$. Both terms in brackets are nonnegative and bounded by $2$ and $8mt$, respectively, so $\lvert \partial_t \hat\phi_m \rvert \le \frac{3 c_0^2}{8\pi m}\max(1, 4mt) e^{-4mt} \le \frac{3 c_0^2}{8\pi m} =: C/m$ (using $\sum_{k \ge 0} \frac{b_k b_{k+m}}{k+m+1/4} \le \frac{3}{\pi m}$ from Lemma 4.4(3)). Summing $\max(1, 4mt) e^{-4mt}/m \le e^{-4mt}/m + 4t e^{-4mt}$ gives $\lVert \partial_t \tilde\phi_0 \rVert_\infty \le \frac{1}{2\pi} + \frac{3c_0^2}{4\pi}(1 + \log(1 + \frac{1}{4t}))$. For $g = \partial_t \tilde\phi_0 - \partial_t \hat\phi_0$, its Fourier coefficients satisfy $\lvert c_m \rvert \le C/\lvert m \rvert$ ($m \neq 0$), so for $k \ge 1$, $\lvert (c * c)_k \rvert \le C^2(\sum_{j=1}^{k-1} \frac{1}{j(k-j)} + 2\sum_{j=1}^\infty \frac{1}{j(j+k)}) \le \frac{4 C^2(1 + \log k)}{k}$; since $(1 + \log x)/x$ decreases on $[1, \infty)$, $\sum_{k \ge 1} \frac{(1+\log k)^2}{k^2} \le 1 + \int_0^\infty (1+u)^2 e^{-u}\,du = 6$, giving $2\sum_{k \ge 1} \lvert (c*c)_k \rvert^2 \le 192 C^4$ and $\lVert (\partial_t \tilde\phi_0)^2 \rVert_2$. Also $\partial_t^2 \tilde\phi_0 = -16\partial_\alpha^2 \tilde\phi_0 - c_0^2 r^2/\lvert 1 + \zeta^4 \rvert$, with $\int_0^\pi \lvert 1 + \zeta^4 \rvert^{-1}\,d\alpha = \pi\sum_{k \ge 0} b_k^2 e^{-8kt} \le \pi + \log(1 + \frac{1}{8t})$, and $\int_0^\pi \lvert \partial_\alpha^2 \tilde\phi_0 \rvert\,d\alpha$ bounded using Lemma 4.2(5) and Lemma 4.4.
- *Taylor remainder `err_R4`:* From $R_4(\phi; B) = \frac{(B - B_c)^4}{6}\int_0^1 (1-\sigma)^3 (2\phi)^4 e^{-2B_\sigma \phi}\,d\sigma$ ($B_\sigma \in [B_a, B_b]$), with $u = 2B_a\phi$, $\lvert R_4 \rvert \le \frac{h^4}{24 B_a^4} u^4 e^{-u}$ and $\lvert \partial_\phi R_4 \rvert \le \frac{h^4}{24 B_a^4}\max(8 B_a u^3 e^{-u}, 2 B_b u^4 e^{-u})$, bounded both via the Wiener norm and via $L^2$ Parseval ($S_2$).
- *Linear $t$-interpolation `err_tint`:* The Peano kernel of linear interpolation on $[t_a, t_b]$ is nonnegative with $\int_{t_a}^{t_b} \frac{1}{2}(t - t_a)(t_b - t)\,dt = h_t^3/12$, applied to $\partial_t^2 f_p(\tilde\phi_0) = f_p'\partial_t^2\tilde\phi_0 + f_p''(\partial_t\tilde\phi_0)^2$ (bounding the first in $L^1$ via $S_1$, the second in $L^2$ via $S_2$).
- *DFT aliasing `err_alias`, $\phi_{\mathrm{tr}}$ error `err_tr`, and $j$-Taylor error `err_jt`:* For $\lvert m \rvert \le K_1 < N/2$, $\lvert \tilde g_m - \hat g_m \rvert \le \frac{\lVert g'' \rVert_{L^1(0,\pi)}}{\pi}\sum_{\ell \ge 1} ((\ell N - N/2)^{-2} + (\ell N)^{-2}) = \frac{2\pi}{3 N^2}\lVert g'' \rVert_{L^1(0,\pi)} < \frac{\pi}{N^2}\lVert g'' \rVert_{L^1(0,\pi)}$. Because $K_1 + K < N/2$, for each $j \in \{0, \dots, K\}$ the indices $k - j$ ($1 \le k \le K_1$) are distinct modulo $N$, so discrete Parseval bounds $\sum_{k=1}^{K_1} \lvert \tilde\delta_{k-j} \rvert^2 \le \lVert \delta \rVert_\infty^2$, giving `err_tr` and `err_jt` (using $\lvert e^{-4j(t-t_i')} - \sum_{q=0}^3 \frac{(-4j(t-t_i'))^q}{q!} \rvert e^{-4jt_i'} \le e^{-4j t_a} \frac{(4j h_t)^4}{24}$).
- *Tails `tail_tmin`, `tail_t0`, `tail_K1`:* On $[0, t_{\min}]$, since all $\hat\phi_m \ge 0$, $\lVert w_0 - \hat w_0 \rVert_A \le e^{2B\tilde\phi_0(t,0)} - 1 \le 4B\tilde\phi_0(t, 0)$ (as $2B\tilde\phi_0(t, 0) \le y_{\min} A_y < 1/2$ and $e^z - 1 \le 2z$ on $[0, 1/2]$), integrated against $\frac{2}{et} + \frac{B}{\pi}$ (plus the diagonal $k = j$ sum). On $[t_e, \infty)$, $\lvert \hat w_{k-j} \rvert \le e^{-2B_a \phi_{\min}(t_e)}$ and $\int_{t_e}^\infty (8k + \lambda_b) e^{-4kt}\,dt \le (2 + \lambda_b/4) e^{-4k t_e}$. For $k > K_1$ on $[0, t_0]$, $k - j > M_1 := K_1 - K$ and $\frac{k}{k-j} \le \frac{K_1}{M_1}$, bounded by Cauchy–Schwarz against $\frac{1}{\sqrt{2}}\lVert \partial_\alpha w_0 \rVert_2$ and Lemma 5.2(5).

### 6.3. Szegő outer function and Minkowski–Parseval on $[10^6, \infty)$ (`mp_bounds_on_nu`)

For $B \ge 4 \times 10^5$, let $\nu_c = \nu_c(B) > \kappa$ be the unique root of $\nu_c = \kappa\log(2B\nu_c) + c_{\mathrm{cor}}$ (`solve_nu_c` brackets it strictly; $\frac{d}{d\nu}(\nu - \kappa\log(2B\nu) - c_{\mathrm{cor}}) = 1 - \kappa/\nu > 0$ on $(\kappa, \infty)$, and $\nu_c'(B) = \frac{\kappa/B}{1 - \kappa/\nu_c} > 0$, so $\nu_c$ is strictly increasing in $B$). Put $\lambda_c = 2B\nu_c = e^{(\nu_c - c_{\mathrm{cor}})/\kappa}$, $x = \lambda_c t$, and $t_0 = 2 \times 10^{-4}$.

Define $W_0(\alpha) = \int_0^{t_0} w_0(e^{-t}, \alpha)\,dt$, $\ell(\alpha) = \log W_0(\alpha) = \sum_{m \in \mathbb{Z}} \hat\ell_m e^{im\alpha}$ (even, real, $C^1$ on $\mathbb{T}$ with $\ell' \in L^2(\mathbb{T})$ and $\sum_{m \in \mathbb{Z}} \lvert \hat\ell_m \rvert < \infty$, nondecreasing on $[0, \pi]$ since $\partial_\alpha \tilde\phi_0 \le 0$), $G(W_0) = e^{\hat\ell_0}$, $\ell_+(z) = \sum_{m=1}^\infty \hat\ell_m z^m$, and the Szegő outer function $S_0(z) = e^{-\ell_+(z)}$ ($z = -\eta^4 \in \mathbb{D}$). Indeed, by Lemmas 4.2(3), 4.3, and 4.4, $\lvert \partial_\alpha \tilde\phi_0(e^{-t}, \alpha) \rvert \le c_0^2\bigl(\frac{c_{uxx}}{16} + \frac{t}{4\pi}\log\frac{1}{1 - e^{-4t}} + \frac{9t}{16\pi}\bigr)$ is uniformly bounded on $(0, t_0] \times \mathbb{T}$, so $\partial_\alpha w_0 = 2B w_0 \partial_\alpha \tilde\phi_0$ is uniformly bounded there; dominated convergence gives $W_0 \in C^1(\mathbb{T})$, and since $W_0 \ge W_0(0) > 0$, we obtain $\ell \in C^1(\mathbb{T})$ with $\ell' \in C(\mathbb{T}) \subset L^2(\mathbb{T})$ and $\sum_{m \in \mathbb{Z}} \lvert \hat\ell_m \rvert < \infty$ by Cauchy–Schwarz. Then $S_0(0) = 1$, $S_0$ is holomorphic and nonvanishing on $\mathbb{D}$ (continuous on $\overline{\mathbb{D}}$ with boundary trace in $H^1(\mathbb{T})$ and $\partial_\alpha S_0 = -S_0 \partial_\alpha \ell_+ \in L^2(\mathbb{T})$), and $\lvert S_0(e^{i\alpha}) \rvert^2 = G(W_0)/W_0(\alpha)$. Because $W_0(\alpha) \ge W_0(0)$, the maximum modulus principle gives $S_{0,\infty} := \lVert S_0 \rVert_{L^\infty(\mathbb{D})} = \sqrt{G(W_0)/W_0(0)} \ge 1$. Moreover, $W_0(\alpha) S_0(e^{i\alpha}) = G(W_0) e^{\overline{\ell_+(e^{i\alpha})}}$ has only nonpositive Fourier modes, so $\int_0^{2\pi} W_0(\alpha) S_0(e^{i\alpha}) e^{-ik\alpha}\,d\alpha = 0$ for all $k \ge 1$. This regularity suffices for the angular integration by parts in `I_lo`/`I_hi`, the radial FTC representation in `II_lo` (in $L^2(\mathbb{T})$), and the absolute convergence of the power series $S_0(z) = \sum_{j=0}^\infty s_j z^j$, giving $(s_j) \in \ell^1 \subset \ell^2(d_j)$ in (51)–(52).

For $t \in (0, t_0]$, `phi0_over_t_eps` and $x\log(1/x) \le 1/e$ give $2B\tilde\phi_0(t, 0) \le x(1 + \varepsilon_{0,\mathrm{hi}}/\nu_c) + \frac{\kappa}{e\nu_c}$, so for every $k \ge 0$,
$$
\int_0^{t_0} w_0(e^{-t}, 0) e^{-8kt}\,dt \ge \frac{1}{\mathrm{rat}_W (\lambda_c + 8k)}, \qquad
\mathrm{rat}_W := \frac{(1 + \varepsilon_{0,\mathrm{hi}}/\nu_{\mathrm{lo}}) e^{\kappa/(e\nu_{\mathrm{lo}})}}{1 - e^{-2B_{\mathrm{lo}}\nu_{\min, t} t_0}}. \tag{50}
$$
In particular, $W_0(0)^{-1} \le \mathrm{rat}_W \lambda_c$. For $u := q_0 - S_0 = \sum_{k=1}^\infty u_k z^k$ and $r_k := (A S_0)_k + b_k = -(A u)_k$ ($k \ge 1$), since $w_0(t, \alpha) \ge w_0(t, 0)$, (50) and Cauchy–Schwarz yield
$$
\frac{1}{\mathrm{rat}_W} \sum_{k=1}^\infty \frac{u_k^2}{\lambda_c + 8k} \le \langle u, A u \rangle = -\sum_{k=1}^\infty u_k r_k
\implies \left(\sum_{k=1}^\infty \frac{u_k^2}{\lambda_c + 8k}\right)^{1/2} \le \mathrm{rat}_W \left(\sum_{k=1}^\infty (\lambda_c + 8k) r_k^2\right)^{1/2}. \tag{51}
$$
Set $K = \lfloor m_K \lambda_c / 2 \rfloor$ and $a_K = 2 m_K$. By Cauchy–Schwarz, $\lVert u_{\le K} \rVert_1 \le (\sum_{k=1}^K (\lambda_c + 8k))^{1/2} (\sum \frac{u_k^2}{\lambda_c + 8k})^{1/2}$ with $\sum_{k=1}^K (\lambda_c + 8k) = K\lambda_c + 4K(K+1) \le \lambda_c^2[\frac{m_K}{2}(1 + 2m_K) + \frac{2m_K}{\lambda_c}]$. On $k > K$, $(I + \mathcal{M}_{hh}) u_{>K} = -D_{>K}^{-1} r_{>K} - \mathcal{M}_{hl} u_{\le K}$, so when $M_{hh} < 1$,
$$
\frac{\lVert u \rVert_1}{S_{0,\infty}} \le u_{\mathrm{rat}} := u_{\mathrm{low}} + \frac{\mathrm{res}_{\mathrm{hi}} + M_{hl} u_{\mathrm{low}}}{1 - M_{hh}}, \qquad
\lVert q_0 \rVert_\infty \le (1 + u_{\mathrm{rat}}) S_{0,\infty}. \tag{52}
$$
To bound $r_k / S_{0,\infty}$ on $t \in [0, t_0]$ (normalized by $\lambda_c$), split at $k = m_0 \lambda_c$ ($m_0 = 1/2$):
- *Low modes $1 \le k \le m_0 \lambda_c$:* Subtracting $0 = e^{-4k t_*} \int_0^{t_0} \widehat{w_0(t) S_0(e^{i\cdot})}(k)\,dt$ ($t_* = 1/\lambda_c$) decomposes the integrand into $(e^{-4kt} - e^{-4kt_*}) w_0(t) S_0(e^{i\alpha})$ (`I_lo`) and $-e^{-4kt} w_0(t) \int_0^t \partial_s S_0(e^{-4s+i\alpha})\,ds$ (`II_lo`). In `I_lo`, $\lvert e^{-4kt} - e^{-4kt_*} \rvert \le 4k\lvert t - t_* \rvert e^{-4k\min(t, t_*)}$, and integrating by parts once in $\alpha$ cancels $k$ against $\partial_\alpha(w_0 S_0) = (\partial_\alpha w_0) S_0 - w_0 S_0 \partial_\alpha \ell_+$; Minkowski's integral inequality, Parseval, and `_exact_sup_sqrt_hi` ($\sup_{0 \le v \le m_0} \sqrt{(1+8v) e^{-8vx}}$) bound `I_lo` (using $\lvert S_0(e^{i\alpha}) \rvert / S_{0,\infty} = \sqrt{W_0(0)/W_0(\alpha)} \le \mathrm{sf}$). In `II_lo`, holomorphy gives $\partial_s S_0(e^{-4s+i\alpha}) = 4i\partial_\alpha S_0(e^{-4s+i\alpha}) = -4i S_0(e^{-4s+i\alpha})\partial_\alpha \ell_+(e^{-4s+i\alpha})$, bounded via $\lvert S_0 \rvert \le S_{0,\infty}$ and Minkowski–Parseval.
- *High modes $k > m_0 \lambda_c$ (`I_hi`) and $\ell^1$ tail $k > K$ (`res_hi`):* Integrate by parts once in $\alpha$ directly, using $\frac{\sqrt{1 + 8k/\lambda_c}}{k/\lambda_c} \le \frac{\sqrt{1+8m_0}}{m_0}$ for `I_hi`, and for `res_hi` (since $K > m_K\lambda_c/2 - 1 \implies e^{-4Kt} \le e^{4t_0} e^{-a_K x}$ and $k > m_K \lambda_c/2$), $\sum_{k > K} \frac{8k + B/\pi}{k} e^{-4kt} \lvert \hat g_k \rvert \le (8 + \frac{1}{\pi m_K \nu_c}) \frac{e^{4t_0 - a_K x}}{\sqrt{8t}} \lVert g \rVert_2$.
- *Dyadic-shell bounds on $\partial_\alpha \ell_+(r^4 e^{i\alpha})$:* Split $\ell' = W_0'/W_0 = \ell'_{\mathrm{main}} + \ell'_R$ (where $\lVert \partial_\alpha \ell_+ \rVert_2 = \frac{1}{\sqrt{2}}\lVert \ell' \rVert_2$). By Lemma 5.2(5) and $\Gamma(5/2) = \frac{3\sqrt{\pi}}{4}$, $\lVert \ell'_R \rVert_2 / \sqrt{\lambda_c} \le \mathrm{rat}_W c_0^2 \frac{27}{64\sqrt{\pi}} \frac{\nu_c^{3/2}}{\lambda_c \nu_{\min, t}^{5/2}}$ (`ell_R_norm`). For $\ell'_{\mathrm{main}}$, `certify_kappa_eff` verifies $\alpha \lvert \partial_\alpha \phi_{\mathrm{main}}(e^{-t}, \alpha) \rvert / t \le \kappa_{\mathrm{eff}}$ on $(0, t_0] \times (0, \pi]$ (cancelling the $\pm 1/8$ terms of $U_4$ and $v_{\mathrm{main}}$), giving $\beta \lvert \ell'_{\mathrm{main}}(\beta) \rvert \le \kappa_{\mathrm{eff}} Q(\beta)$ with $Q(\beta) = \frac{2B\int_0^{t_0} t w_0(t, \beta)\,dt}{W_0(\beta)}$ (`Q_beta_hi`, noting $\nu \mapsto (\nu + \varepsilon_{\mathrm{hi}})/\max(\nu - \delta_u, \nu_{\min, t})^2$ is maximized on $[\nu_{b,\mathrm{lo}}, \infty)$ at $\nu_* = \max(\nu_{b,\mathrm{lo}}, \nu_{\min, t} + \delta_u)$). On each dyadic shell $\alpha \in [R, 2R]$ ($R = Z/\lambda_c$, $Z \ge C_a = 128$), split the odd function $f = \ell'_{\mathrm{main}}$ into $f_1 = f \mathbf{1}_{\lvert \beta \rvert \le R/2}$ and $f_2 = f - f_1$. Pairing $\pm\beta$ in the Cauchy projection and using $\lvert 1 - r^4 e^{i\vartheta} \rvert \ge 2 r^2 \lvert \sin(\vartheta/2) \rvert$ (cancelling $r^4$) yields
  $$
  \lvert P_{r^4} P_+ f_1(\alpha) \rvert \le \frac{1}{4\pi} \int_0^{R/2} \frac{\beta \lvert f_1(\beta) \rvert}{\sin\frac{\alpha - \beta}{2} \sin\frac{\alpha + \beta}{2}}\,d\beta.
  $$
  For $2R \le 0.2$, $\frac{\alpha+\beta}{2} \le 0.15$ gives $\sin\vartheta \ge c_s \vartheta$ and $\alpha^2 - \beta^2 \ge \frac{3}{4}\alpha^2$; for general $\alpha \in [R, \pi]$ and $\beta \le \alpha/2$, $\sin\frac{\alpha-\beta}{2} \ge \frac{\alpha}{2\pi}$ and $\sin\frac{\alpha+\beta}{2} \ge \frac{\sqrt{2}}{2\pi}\alpha$, so the product is $\ge \frac{\alpha^2}{4\pi^2}$. Integrating $\frac{1}{\pi}\int_R^{2R} \alpha^{-4}\,d\alpha = \frac{7}{24\pi R^3}$ gives `cf_sm` and `cf_lg`, while $\lVert P_{r^4} P_+ f_2 \rVert_2 \le \frac{1}{\sqrt{2}}\lVert f_2 \rVert_2$. For the unbounded slab $\nu_c \in [4, \infty)$ (`is_inf`), in `I_in_x` ($z_{\mathrm{in}} = C_a/8 = 16 \le x_{\mathrm{cut}} = 40$), $\sqrt{x^2 + z_{\mathrm{in}}^2} \le 2x$ shifts $\kappa\log x$ by $\kappa\log 2$, and every tail is split at $X_2 = e^{\nu_c/(2\kappa)}$ (or $X_4 = e^{\nu_c/(4\kappa)}$) with explicit monotonicity checks in $\nu_c \ge \nu_{\mathrm{lo}}$. In particular, in `t2_int` the sub-tail $x \in [x_{\mathrm{cut}}, X_4]$, $u > X_4/x$ uses $2\int_{X_4/x}^\infty \operatorname{asym}(u)^2\,du \le \frac{2x}{\pi^2 X_4}$ and $e^{\eta_{\mathrm{extra}} x/\nu_c - r_\nu x} \le e^{-x/r_{n,t2}}$ with $r_{n,t2} = \nu_{\mathrm{lo}}/(\nu_{\min,t} - \eta_{\mathrm{extra}})$, giving $\frac{2}{\pi^2 X_4}\int_{x_{\mathrm{cut}}}^{X_4} x^2 e^{-x/r_{n,t2}}\,dx \le \frac{4}{\pi^2} e^{-\nu_{\mathrm{lo}}/(4\kappa)} r_{n,t2}^3$ (strictly decreasing in $\nu_c$ for $\nu_c > 12\kappa$, covered by $\nu_{\mathrm{lo}} > 24\kappa$).
- *Tails `u_t0`, `res_t0`, `u_b`:* Since $2B_{\mathrm{lo}}\nu_{\min, t} t_0 > 20$ and $\nu_{\mathrm{lo}} > 2\kappa$, $\lambda_c^{3/2} e^{-2B\nu_{\min, t} t_0}$ and $B e^{-2B\nu_{\min, t} t_0}$ are strictly decreasing in $\nu_c \ge \nu_{\mathrm{lo}}$. For `u_b`, with $M = 2B\nu_{\min, t}$ and $e^{-M t_0} M < 8$ (verified via `exp_t0 * B_0_hi * nu_min_t < 4`), $d_k \le \frac{1}{M + 8k} + \frac{e^{-M t_0}}{8k}$. Since $M \le 2\lambda_c$, $v \mapsto \frac{\sqrt{\lambda_c + v}}{M + v}$ decreases on $[0, \infty)$, so $\frac{\sqrt{\lambda_c + 8k}}{M + 8k} \le \frac{\sqrt{\lambda_c}}{M}$, while $\frac{\sqrt{\lambda_c + 8k}}{8k} e^{-M t_0} \le \frac{\sqrt{\lambda_c} + \sqrt{8}}{M} \le \frac{\sqrt{2}\sqrt{\lambda_c}}{M}$ (as $\lambda_c > 10^5$). Multiplying by $\lambda_c$ gives $\lambda_c \sqrt{\lambda_c + 8k}\, d_k \le \frac{\sqrt{2} + 2}{\nu_{\min, t}} \nu_c^{3/2}\sqrt{B} < \frac{4}{\nu_{\min, t}} B^{3/4}$ (using $\nu_c^{3/2} \le B^{1/4}$, i.e. $2\nu_c^7 \le \lambda_c$, verified with $\nu_{\mathrm{lo}} > 7\kappa$).
- *Wiener tail `_wiener_M_hh_hl` (Mode 3b, $m_K = 5/4$, $a_K = 5/2$):* Since all $\hat\phi_m(t) \ge 0$, $\lVert w_0(t) - \hat w_0(t) \rVert_A \le e^{2B\tilde\phi_0(t, 0)} - 1$, and $2B\tilde\phi_0(t, 0) \le x(\alpha_{\mathrm{hi}} + \frac{\kappa}{\nu_{\mathrm{lo}}}\log_+(1/x))$ with $\alpha_{\mathrm{hi}} = 1 + \varepsilon_{0,\mathrm{hi}}/\nu_{\mathrm{lo}} < a_K - 1/4$. For $k > K$, $v = 4k/\lambda_c > a_K$ and $\frac{8k + B/\pi}{\lambda_c} e^{-4kt} \le (2v + r_{0,u}) e^{-vx}$ ($r_{0,u} = \frac{1}{2\pi\nu_{\mathrm{lo}}}$), integrated over $(0, 10^{-3}]$ (using $e^p - 1 \le 2p$ for $p < 1/2$), $[10^{-3}, 1]$ (60 geometric bins), and $[1, \infty)$ (exact exponential integral). All terms decrease in $\nu_c \ge \nu_{\mathrm{lo}}$. (In Mode 3a, $B \in [10^6, 10^9]$, $M_{hh}$ and $M_{hl}$ are supplied instead by `polya_bounds_on_B` at $v_K = 2 m_K \nu_c$.)
- *Leading A4 integrals `t1`, `t2` and `drop_b0`:* Put $f(\beta) = \frac{1}{\pi}\log\sec\beta - (\frac{1}{2} - S(\beta))$; then $f(0) = 0$ and $f'(\beta) = \frac{\operatorname{asym}(\tan\beta)}{\cos^2\beta} \ge 0$. For $s = 2t$ and $\psi \in [0, \pi/2]$ with $u = \sin\psi/\sinh t \le \tan\beta_0$, we have $u_4 := \frac{\sin(2\psi)}{\sinh(2t)} = u\frac{\cos\psi}{\cosh t} \le u \le \tan\beta_0$. Integrating $-\partial_\phi U(e^{-s}, \phi) \le e^{-s}\cos\phi\,\operatorname{asym}(\sin\phi/\sinh s)$ over $\phi \in [0, 2\psi]$ gives
  $$
  \frac{U(e^{-s}, 0) - U(e^{-s}, 2\psi)}{s} \le \frac{e^{-s}\sinh s}{s} f(\arctan u_4) \le f(\beta_0) = \frac{\log(\pi/2)}{\pi} - \left(\frac{1}{2} - S(\beta_0)\right), \tag{53}
  $$
  so $c_0^2(U_4(t, 0) - U_4(t, 4\psi))/t \le \frac{c_0^2}{2} f(\beta_0) =: \mathrm{drop}_{\beta_0}$. Note also that $f(\beta_4) \le f(\beta)$ implies $S(\beta_4) - S(\beta) \le \frac{1}{\pi}\log\frac{\sec\beta}{\sec\beta_4} \le \frac{1}{\pi}\log\frac{\cosh t}{\cos\psi}$ (used in `_eta_shift_corner`). Finally, $S_{0,\infty}^2 \int_0^{t_0} w_0(t, 0) e^{2B\eta_{t1} t}\,dt \le G(W_0)(1 + \mathrm{rat}_W \frac{\eta_{t1}}{\nu_c} I_\eta)$ (via $e^z - 1 \le z e^z$), and $2B\, G(W_0) \le J_{0,\mathrm{norm, hi}}$ from $W_0(\alpha) \le (2B \nu_{\mathrm{eff}}(\alpha))^{-1}$.

---

## 7. Small-$\delta$ even sector for $B \ge 130$ (Module A4)

Throughout this section, fix $B \ge 130$ and $\delta \in (0, \delta_0(B)]$, where $\delta_0(B) = \min(4/25, \sqrt{4/B})$ is defined in (3). We prove $\mu_1^+(t(\delta), B) > \mu_0(B)$ by comparing the pulled-back Rayleigh quotient $N_\delta(f)/D_\delta(f)$ of (26) against the square minimizer $f_0 = F_0 \circ \Phi_0$ and its dual function $g_0 = w_0^{-1}\partial_{\bar\eta} f_0$. Write $\psi_\tau = \tilde\phi_\tau - m(t(\tau))$, $m_r = M_{0,\mathrm{rat,lo}} \le M_0/\sqrt{Z_0}$, and $J_{\mathrm{lo}} = J_{I_0,\mathrm{lo}}$, and define the rescaled denominator weight and norm
$$
\hat\rho_\tau(\zeta) := e^{2B(m_0 - m(t(\tau)))} \rho_\tau(\zeta) = \lvert \Phi_\tau'(\zeta) \rvert^2 e^{2B(m_0 + \psi_\tau(\zeta))}, \qquad
\hat D_\tau(f) := \int_{\mathbb{D}} \lvert f \rvert^2 \hat\rho_\tau\,dA = e^{2B(m_0 - m(t(\tau)))} D_\tau(f), \tag{54}
$$
so $\hat\rho_0 = \rho_0$ and $\hat D_0(f_0) = D_0(f_0) = 1$.

### 7.1. Refined pointwise bounds on $f_0$ and one-pass post-hoc sharpening (`_f0_bounds`)

Recall $c_* = \frac{\mu_0 M_0}{4\pi}$ and $M_0 \le \sqrt{Z_0}$. Combining (46) with (12) and (39) ($\mu_0 Z_0 \le 2\mu_{\mathrm{fac}} B$) yields the bound `cs_z`:
$$
\frac{c_* \sqrt{Z_0}}{B} \le \min\!\left(\frac{1}{2 m_r J_{\mathrm{lo}}},\, \frac{\mu_{\mathrm{fac}}}{2\pi}\right). \tag{55}
$$
Using $\partial_{\bar\eta} f_0(\eta) = w_0(\eta) g_0(\eta) = -\frac{c_*}{\bar\eta} w_0(\eta)\overline{Q_0(\eta)}$ from (43) together with a certified bound $\lVert q_0 \rVert_\infty \le q_{\mathrm{inf}}$ (or $q_{\mathrm{inf}, c} B^{1/4}$ in Mode 3), `_f0_bounds` refines the pointwise bounds on $\sqrt{Z_0}\lvert f_0(z) \rvert$ and $\sqrt{Z_0}\lvert f_0(z) - \bar f_0 \rvert$ (where $\bar f_0 = M_0 / Z_0$, so $\sqrt{Z_0}\,\bar f_0 \le 1$) via Cauchy–Pompeiu (40) and four elementary kernel estimates:

1. *Annular logarithmic kernel (`_int_log_ker`, `_F_log4`).* For $r, s \in (0, 1]$ with $r \neq s$, using $\sin(\theta/2) \ge \theta/\pi$ on $[0, \pi]$, $\operatorname{arsinh} X \le \log(1 + 2X)$ ($X \ge 0$), and $rs \le 1$,
   $$
   \frac{1}{\pi}\int_0^{2\pi} \frac{d\theta}{\lvert r - s e^{i\theta} \rvert}
   \le \frac{2}{\pi}\int_0^\pi \frac{d\theta}{\sqrt{(r - s)^2 + (4rs/\pi^2)\theta^2}}
   = \frac{1}{\sqrt{rs}}\operatorname{arsinh}\frac{2\sqrt{rs}}{\lvert r - s \rvert}
   \le \frac{1}{\sqrt{rs}}\log\!\left(1 + \frac{4}{\lvert r - s \rvert}\right),
   $$
   and by Cauchy–Schwarz with the Poisson integral $\frac{1}{2\pi}\int_0^{2\pi} \lvert r - s e^{i\theta} \rvert^{-2}\,d\theta = \lvert s^2 - r^2 \rvert^{-1}$, the same integral is also at most $2/\sqrt{\lvert s^2 - r^2 \rvert}$. Set $F(x) = \int_0^x \log(1 + 4/u)\,du = x\log(1 + 4/x) + 4\log(1 + x/4)$, which is increasing and concave on $[0, \infty)$ with $F(0) = 0$. For $r \in [r_l, r_u]$ and $s \in [s_0, s_1]$ ($h = s_1 - s_0$, $r_l, s_0 > 0$), integrating in $s$ yields at most $\frac{1}{\sqrt{r_l s_0}}(F(d_0 + h) - F(d_0))$ when $d_0 := \operatorname{dist}([r_l, r_u], [s_0, s_1]) > 0$ (also capped using $2/\sqrt{\lvert s^2 - r^2 \rvert}$), and at most $\frac{2}{\sqrt{r_l s_0}} F(h/2)$ when the intervals overlap (since $F(r - s_0) + F(s_1 - r) \le 2 F(h/2)$ for $r \in [s_0, s_1]$, and $F(d + h) - F(d) \le F(h) \le 2 F(h/2)$ for $d \ge 0$).

2. *Inner $\lvert \eta \rvert < 0.74$ Fubini kernel.* For the particular part of $g_0$ arising from (42), swapping the $\eta$- and $\zeta$-integrals over annuli $A_s$ ($\lvert A_s \rvert = \pi R_s^2$) and $A_z$ ($\lvert A_z \rvert = \pi R_z^2$) produces $K(z, \zeta) = \frac{1}{\pi}\int_{A_s} \frac{dA(\eta)}{\lvert z - \eta \rvert \lvert \eta - \zeta \rvert}$. For $d = \lvert z - \zeta \rvert > 0$, the subsets $A_s \cap B(z, d/2)$ and $A_s \cap B(\zeta, d/2)$ each contribute at most $\frac{2}{\pi d}\int_0^{d/2} 2\pi\,d\rho = 2$. On the remainder, AM–GM gives $\lvert z - \eta \rvert^{-1}\lvert \eta - \zeta \rvert^{-1} \le \frac{1}{2}(\lvert z - \eta \rvert^{-2} + \lvert \eta - \zeta \rvert^{-2})$, and radial rearrangement onto the annulus $\{d/2 \le \rho \le \sqrt{d^2/4 + R_s^2}\}$ of area $\pi R_s^2$ bounds the sum by $\log(1 + 4 R_s^2 / d^2) \le 2\sqrt{2 R_s / d}$ (using $1 + u^4 \le (1 + u^2)^2$ and $\log(1 + u^2) \le u$ at $u = \sqrt{2 R_s / d}$). Since $\int_{A_z} \lvert z - \zeta \rvert^{-1}\,dA(\zeta) \le \int_0^{R_z} 2\pi\,d\rho = 2\pi R_z$, Minkowski's inequality gives
   $$
   \lVert K(z, \cdot) \rVert_{L^2(A_z)} \le 4\sqrt{\pi} R_z + 2\sqrt{2 R_s}\sqrt{2\pi R_z} = 4\sqrt{\pi}\bigl(R_z + \sqrt{R_s R_z}\bigr).
   $$

3. *Radial subtraction (`rad_bins`, Mode 1).* For any radial function $F_{\mathrm{rad}}(s)$ and $z \in \mathbb{D}$ with $\lvert z \rvert \neq s$, substituting $\eta = s e^{i\theta}$ and $w = e^{i\theta}$ gives
   $$
   \frac{1}{\pi}\int_0^{2\pi} \frac{F_{\mathrm{rad}}(s)}{\bar\eta (z - \eta)}\, s\,d\theta
   = \frac{F_{\mathrm{rad}}(s)}{\pi i}\oint_{\lvert w \rvert = 1} \frac{dw}{z - s w}
   = -\frac{2}{s} F_{\mathrm{rad}}(s)\,\mathbf{1}_{s > \lvert z \rvert}.
   $$
   Subtracting a certified radial reference $F_{\mathrm{rad}}(s)$ from $w_0 \overline{Q_0}$ on outer $s$-bins reduces the singular kernel estimate to the angular oscillation $w_0 \overline{Q_0} - F_{\mathrm{rad}}(s)$, while the subtracted part contributes an explicit constant on $\lvert z \rvert < s$ (cancelling in $f_0(z) - f_0(0)$ for $s > \lvert z \rvert$, and integrating against $ds/s = dt$).

4. *Reflected Cauchy–Pompeiu on $[0.90, 1)$ (`c_ylog`, `f0_out_unif`).* For $z = r e^{i\theta}$ with $r \in [0.90, 1)$ and $y = 1 - r \in (0, 0.10]$, set $z^* = (1 + y) e^{i\theta} \notin \overline{\mathbb{D}}$. Because $\eta \mapsto (z^* - \eta)^{-1}$ is holomorphic on a neighborhood of $\overline{\mathbb{D}}$ and $f_0 \in H^1_0(\mathbb{D})$, integration by parts (by density of $C_c^\infty(\mathbb{D})$) gives $\int_{\mathbb{D}} (z^* - \eta)^{-1}\partial_{\bar\eta} f_0(\eta)\,dA(\eta) = 0$. Subtracting from (40) gives
   $$
   f_0(z) = \frac{1}{\pi}\int_{\mathbb{D}} \frac{z^* - z}{(z - \eta)(z^* - \eta)}\,\partial_{\bar\eta} f_0(\eta)\,dA(\eta), \tag{56}
   $$
   with $\lvert z^* - z \rvert = 2y$, $\lvert z^* - \eta \rvert > y$, and $\lvert z^* - \eta \rvert^2 - \lvert z - \eta \rvert^2 = 4y(1 - \operatorname{Re}(\eta e^{-i\theta})) > 0$ for all $\eta \in \mathbb{D}$. Split (56) at $s_0 = 0.80$. On $\lvert \eta \rvert < 0.80$, $\lvert z - \eta \rvert \ge 0.1$ and $\lvert z^* - \eta \rvert \ge 0.2$, so Cauchy–Schwarz gives a bound linear in $y$ (`c_in_y`). On $\lvert \eta \rvert = s \in [0.80, 1)$, we have $\lvert \partial_{\bar\eta} f_0(\eta) \rvert \le \frac{c_* m_{q, 80}}{s} w_0(\eta)$ with $m_{q, 80} \ge \sup_{\lvert \eta \rvert \ge 0.80} \lvert Q_0(\eta) \rvert$, yielding two bounds:
   - *Near-boundary $y\log(2e/y)$ bound (`c_ylog`):* Using $w_0 \le 1$, $s \ge 0.80$, and $\mathbb{D} \subset B(z, 2)$, split at $\rho = \lvert z - \eta \rvert = y$: on $\rho \le y$ use $\lvert z^* - \eta \rvert \ge y$ to get $\frac{2y}{\pi}\int_0^y \frac{2\pi\rho}{\rho y}\,d\rho = 4y$, and on $y \le \rho \le 2$ use $\lvert z^* - \eta \rvert \ge \rho$ to get $\frac{2y}{\pi}\int_y^2 \frac{2\pi}{\rho}\,d\rho = 4y\log(2/y)$, summing to $4y\log(2e/y)$.
   - *Uniform $B$-independent bound (`f0_out_unif`):* Put $x = 1 - s \in (0, 0.20]$ and $k = 2B c_{\mathrm{lin}, 70}$, so $w_0(\eta) \le e^{-k(-\log s)} \le e^{-kx}$. Cancelling $s$ in $dA = s\,ds\,d\varphi$ against $1/s$, Cauchy–Schwarz and the Poisson integral give
     $$
     \frac{2y}{\pi}\int_0^{2\pi} \frac{d\varphi}{\lvert z - \eta \rvert \lvert z^* - \eta \rvert}
     \le \frac{4y}{\sqrt{\lvert r^2 - s^2 \rvert ((1+y)^2 - s^2)}}
     = \frac{4y}{\sqrt{(r+s)(1+y+s)\lvert y - x \rvert (y + x)}}.
     $$
     Here $r + s \ge 1.7$ and $1 + y + s = 2 + y - x \ge 1.8$. On $x \in [0, y/2]$, $1 + y + s \ge 2$, $\lvert y - x \rvert \ge y/2$, and $y + x \ge y$, bounding the kernel by $2 c_{s1}$ with $c_{s1} = \sqrt{4/1.7}$. On $x \in [y/2, 2y]$, $(1 + y + s)(y + x) \ge 2.7 y > 2y$, $e^{-kx} \le e^{-ky/2}$, and $\int_{y/2}^{2y} \lvert y - x \rvert^{-1/2}\,dx = (\sqrt{2} + 2)\sqrt{y}$, giving $\frac{2 c_{s2}}{k}(ky e^{-ky/2})$ with $c_{s2} = \sqrt{2/1.7}(\sqrt{2} + 2)$. On $x \in [2y, 0.20]$, $\lvert y - x \rvert \ge y$ and $(1 + y + s)(y + x) \ge 5.4 y > 2y$, bounding the kernel by $2 c_{s3}$ with $c_{s3} = \sqrt{2/1.7}$ and its integral against $e^{-kx}$ by $\frac{2 c_{s3}}{k} e^{-2ky}$.

In Mode 1, `verify_a4_finite_slab` performs a single, non-circular post-hoc refinement: first it computes the preliminary $\varepsilon_{q, 0} = (\mathrm{res}_{\mathrm{hi}} + b_{\ell^1})/(1 - m_c)$ from (47) using Module A2's a priori `b_l1`, evaluates `_f0_bounds` to obtain `f0b0`, substitutes the resulting sharper bounds on $\lvert f_0 \rvert$ into `b_out` (using exact antiderivatives `_int_yp_log2` and `_int_yp_log3` for $\int_0^Y y^p \log^m(2e/y)\,dy$, $m \in \{2, 3\}$, on $[0.98, 1)$) and into `e0_post_fn`, and thereby obtains a tightened `b_l1_post` and $\varepsilon_q = (\mathrm{res}_{\mathrm{hi}} + b_{\ell^1,\mathrm{post}})/(1 - m_c)$. If $\varepsilon_q + e_{0,\mathrm{post}}(0.74) < P_{\min}$, the slab uses Mode 1 integration by parts (Section 7.4); otherwise it falls back to the uniform bound $q_{\mathrm{polya}} = P_{\max} + \varepsilon_q$ with $L^2$ override $P_{\ell^2} + \varepsilon_q$.

### 7.2. Pythagorean reduction, Taylor expansion of $I_\delta$, and $\tau$-averaging

Let $\mathcal{K}_\tau$ be the weighted Hilbert space on $\mathbb{D}$ with inner product $\langle h_1, h_2 \rangle_{\mathcal{K}_\tau} = 4\int_{\mathbb{D}} \overline{h_1} h_2 w_\tau^{-1}\,dA$, so $N_\tau(f) = \lVert \partial_{\bar\eta} f \rVert_{\mathcal{K}_\tau}^2$. Set $h_\delta := w_\delta g_0$, so $\lVert h_\delta \rVert_{\mathcal{K}_\delta}^2 = I_\delta$ by (41), and recall $I_0 = \mu_0 > 0$.

**Lemma 7.1 (Small-$\delta$ closure criterion).** *Fix $B \ge 130$ and $\delta \in (0, \delta_0(B)]$. Put $\alpha := \min(1, I_0 / I_\delta) \in (0, 1]$ and $g_1 := (w_\delta - w_0) g_0$. Suppose there exist constants $C_I, C_\rho, b_x, b_d, c_x, c_d \ge 0$ with $c_x < 1$ such that:*
1. *$I_\delta \le (1 + C_I \delta^2) I_0$;*
2. *for every $f = f_0 + r \in H^1_{0,+}(\mathbb{D})$ with $\langle f_0, r \rangle_{D_0} = 0$, setting $\tilde h := \partial_{\bar\eta} f - \alpha h_\delta$ and $x := \lVert \tilde h \rVert_{\mathcal{K}_\delta} / \sqrt{\mu_0}$, one has*
   $$
   \hat D_\delta(f) \le 1 + C_\rho \delta^2 + (b_x x + b_d \delta)\delta + (c_x x + c_d \delta)^2. \tag{57}
   $$
*Define*
$$
C_D := C_\rho + b_d + c_d^2 + \frac{(b_x + 2 c_x c_d)^2}{4(1 - c_x^2)}. \tag{58}
$$
*If $C_I / B + C_D / B < c_m$, then $\mu_1^+(t(\delta), B) > \mu_0(B)$.*

*Proof.* First let $f \in H^1_{0,+}(\mathbb{D})$ satisfy $\langle f_0, f \rangle_{D_0} = 1$, and write $f = f_0 + r$ with $\langle f_0, r \rangle_{D_0} = 0$. Pulling back the Euler–Lagrange identity (15) to $\mathbb{D}$ (with $\varphi = f \circ \Phi_0^{-1}$) gives $\langle h_\delta, \partial_{\bar\eta} f \rangle_{\mathcal{K}_\delta} = 4\int_{\mathbb{D}} \overline{g_0}\,\partial_{\bar\eta} f\,dA = \mu_0 \langle f_0, f \rangle_{D_0} = \mu_0 = I_0$. Expanding $\partial_{\bar\eta} f = \tilde h + \alpha h_\delta$ yields
$$
N_\delta(f) = \lVert \tilde h \rVert_{\mathcal{K}_\delta}^2 + 2\alpha \operatorname{Re}\langle h_\delta, \partial_{\bar\eta} f \rangle_{\mathcal{K}_\delta} - \alpha^2 \lVert h_\delta \rVert_{\mathcal{K}_\delta}^2
= \mu_0 x^2 + \alpha(2 I_0 - \alpha I_\delta).
$$
If $I_\delta \ge I_0$, then $\alpha = I_0 / I_\delta$ and $\alpha(2 I_0 - \alpha I_\delta) = I_0^2 / I_\delta \ge \mu_0 / (1 + C_I \delta^2)$; if $I_\delta < I_0$, then $\alpha = 1$ and $2 I_0 - I_\delta > I_0 = \mu_0 \ge \mu_0 / (1 + C_I \delta^2)$. Thus $N_\delta(f)/\mu_0 \ge (1 + C_I \delta^2)^{-1} + x^2$ in both cases. On the other hand, completing the square in $x$ in (57) (since $1 - c_x^2 > 0$) gives
$$
(c_x^2 - 1) x^2 + (b_x + 2 c_x c_d)\delta x \le \frac{(b_x + 2 c_x c_d)^2}{4(1 - c_x^2)}\delta^2,
$$
so $\hat D_\delta(f) \le 1 + C_D \delta^2 + x^2$. Using (25), $1 + u \le e^u$ ($u \in \mathbb{R}$), $\delta > 0$, and $C_I + C_D < c_m B$, we obtain
$$
e^{2B(m_0 - m(t(\delta)))} \frac{N_\delta(f)}{\mu_0}
\ge e^{c_m B \delta^2}\!\left(\frac{1}{1 + C_I \delta^2} + x^2\right)
\ge e^{(c_m B - C_I)\delta^2} + x^2
\ge 1 + (c_m B - C_I)\delta^2 + x^2
> 1 + C_D \delta^2 + x^2 \ge \hat D_\delta(f),
$$
whence $N_\delta(f) > \mu_0 D_\delta(f)$ by (54). By homogeneity, the same holds for every $f \in H^1_{0,+}(\mathbb{D})$ with $\langle f_0, f \rangle_{D_0} \neq 0$.

If instead $0 \neq f \in H^1_{0,+}(\mathbb{D})$ satisfies $\langle f_0, f \rangle_{D_0} = 0$, apply (57) to $f_\lambda = f_0 + \lambda f$ ($\lambda > 0$), divide by $\lambda^2$, and let $\lambda \to \infty$. Since $x_\lambda / \lambda = \lVert \partial_{\bar\eta} f + \lambda^{-1}(\partial_{\bar\eta} f_0 - \alpha h_\delta) \rVert_{\mathcal{K}_\delta}/\sqrt{\mu_0} \to \sqrt{N_\delta(f)/\mu_0}$ and $N_\delta(f) > 0$, we obtain $\hat D_\delta(f) \le c_x^2 N_\delta(f)/\mu_0 < N_\delta(f)/\mu_0 < e^{2B(m_0 - m(t(\delta)))} N_\delta(f)/\mu_0$, so again $N_\delta(f) > \mu_0 D_\delta(f)$. Because the infimum in (26) is attained (Section 1.1), $\mu_1^+(t(\delta), B) > \mu_0(B)$. $\square$

Note that for $f = f_0 + r$ as above, since $\partial_{\bar\eta} f_0 = w_0 g_0$,
$$
\partial_{\bar\eta} r = \tilde h + \alpha g_1 - (1 - \alpha)\partial_{\bar\eta} f_0, \qquad
g_1 = \int_0^\delta v_\tau\,d\tau, \qquad v_\tau := -2B(\partial_\tau \tilde\phi_\tau) w_\tau g_0, \tag{59}
$$
with $0 \le 1 - \alpha \le \frac{C_I \delta^2}{1 + C_I \delta^2}$ (and $\lVert (1 - \alpha)\partial_{\bar\eta} f_0 \rVert_{\mathcal{K}_0}/\sqrt{\mu_0} = 1 - \alpha$). In particular, using $1 + s \ge \sqrt{1 + s}$ and monotonicity of $u \mapsto u/\sqrt{1 + c u^2}$ on $[0, \infty)$ for $c = C_I / B \ge 0$ (with $u = \sqrt{B}\delta \le 2$ for all $\delta \le \delta_0(B)$), $\frac{1 - \alpha}{\delta\sqrt{B}} \le \frac{(C_I/B)\sqrt{B}\delta}{\sqrt{1 + C_I \delta^2}} \le \frac{2(C_I/B)}{\sqrt{1 + 4(C_I/B)}} \le 2(C_I/B)$ (and for finite $B_b$, `k2_sB` may likewise substitute $u \le \delta_0(B_a)\sqrt{B_b}$).

*Taylor expansion of $I_\delta$.* For each fixed $\eta \in \mathbb{D}$, $\tau \mapsto w_\tau(\eta) = e^{-2B\tilde\phi_\tau(\eta)}$ is smooth on $[0, \delta]$, so $w_\delta(\eta) - w_0(\eta) = \delta (\partial_\tau w_\tau|_{\tau=0})(\eta) + \int_0^\delta (\delta - \tau)\partial_\tau^2 w_\tau(\eta)\,d\tau$, where
$$
\partial_\tau^2 w_\tau = \bigl(-2B\partial_\tau^2 \tilde\phi_\tau + 4B^2(\partial_\tau \tilde\phi_\tau)^2\bigr) w_\tau. \tag{60}
$$
Because $\Phi_{-\tau}(\eta) = -i\Phi_\tau(i\eta)$ and $\phi_{1/a}(-y, x) = \phi_a(x, y)$, we have $\tilde\phi_{-\tau}(\eta) = \tilde\phi_\tau(i\eta)$ and $w_{-\tau}(\eta) = w_\tau(i\eta)$, so $(\partial_\tau w_\tau|_{\tau=0})(i\eta) = -(\partial_\tau w_\tau|_{\tau=0})(\eta)$. Meanwhile $\lvert g_0(i\eta) \rvert = \lvert g_0(\eta) \rvert$ by $C_4$-invariance of $f_0$, and $\lvert \partial_\tau \tilde\phi_\tau|_{\tau=0} \rvert$ is bounded on $\mathbb{D}$ while $g_0 \in L^2(\mathbb{D})$ (as $w_0 \ge e^{-2B m_0} > 0$ and $I_0 = \mu_0 < \infty$), so $\int_{\mathbb{D}} \lvert g_0 \rvert^2 (\partial_\tau w_\tau|_{\tau=0})\,dA = 0$. Moreover, $\int_0^\delta (\delta - \tau)\int_{\mathbb{D}} \lvert g_0 \rvert^2 \lvert \partial_\tau^2 w_\tau \rvert\,dA\,d\tau < \infty$: on $\lvert \eta \rvert < 0.74$, $\partial_\tau \tilde\phi_\tau$ and $\partial_\tau^2 \tilde\phi_\tau$ are uniformly bounded and $g_0 \in L^2$; on $\lvert \eta \rvert \ge 0.74$, $Q_0$ is bounded and $\int_0^{2\pi} \lvert \partial_\tau^2 \tilde\phi_\tau(e^{-t}, \theta) \rvert\,d\theta$ and $\int_0^{2\pi} (\partial_\tau \tilde\phi_\tau)^2\,d\theta$ are uniformly bounded in $(t, \tau) \in (0, t_{74}] \times [0, \delta]$ (by the estimates of Sections 4.3–4.6). By Fubini's theorem, $I_\delta - I_0 = \int_0^\delta (\delta - \tau) I''(\tau)\,d\tau$ with $I''(\tau) = 4\int_{\mathbb{D}} \lvert g_0 \rvert^2 \partial_\tau^2 w_\tau\,dA$. Since $I_0 \ge 8\pi c_*^2 J_{\mathrm{lo}} / B$ (Section 5.3),
$$
\frac{I''(\tau)}{2 B I_0} \le \frac{1}{4\pi J_{\mathrm{lo}}} \int_{\mathbb{D}} \frac{\lvert g_0(\eta) \rvert^2}{c_*^2} \partial_\tau^2 w_\tau(\eta)\,dA(\eta) \qquad \text{(whenever the integral is }\ge 0\text{)}, \tag{61}
$$
and on $\lvert \eta \rvert \ge 0.74$, $\frac{\lvert g_0 \rvert^2}{c_*^2}\,dA = \lvert Q_0(e^{-t+i\theta}) \rvert^2\,d\theta\,dt$ with $dt = dy/(2B)$ for $y = 2Bt$.

*Monotone-envelope $\tau$-averaging (`_tau_weighted_sup`, `_tau_lin_sup`).* Given contiguous subintervals $[a_j, b_j]$ ($j = 0, \dots, m$, $a_0 = 0$, $b_m \ge d_0$) with $K(\tau) \le K_j$ on $[a_j, b_j]$, form the nondecreasing running maximum $\tilde K_j = \max(0, \max_{i \le j} K_i)$ and step function $\tilde K(\tau) = \tilde K_j$ on $[a_j, b_j)$. For every $\delta \in (0, d_0]$, $\frac{2}{\delta^2}\int_0^\delta (\delta - \tau) \tilde K(\tau)\,d\tau = 2\int_0^1 (1 - \sigma)\tilde K(\delta\sigma)\,d\sigma$ is nondecreasing in $\delta$, so it is bounded by its value at $\delta = d_0$; summation by parts gives
$$
\sup_{\delta \in (0, d_0]} \frac{2}{\delta^2}\int_0^\delta (\delta - \tau) K(\tau)\,d\tau
\le \tilde K_0 + \sum_{j=1}^m (\tilde K_j - \tilde K_{j-1})\!\left(1 - \frac{a_j}{d_0}\right)_+^2, \tag{62}
$$
and identically $\sup_{\delta \in (0, d_0]} \frac{1}{\delta}\int_0^\delta K(\tau)\,d\tau \le \tilde K_0 + \sum_{j=1}^m (\tilde K_j - \tilde K_{j-1})(1 - a_j/d_0)_+$. In particular, if $I''(\tau)/(2 B I_0) \le K_j$ on $[a_j, b_j]$, then $(I_\delta - I_0)/(B I_0 \delta^2) = \frac{2}{\delta^2}\int_0^\delta (\delta - \tau)\frac{I''(\tau)}{2 B I_0}\,d\tau$ is bounded by (62).

### 7.3. Denominator bounds $C_D$ (`_compute_D_bounds`)

For $f = f_0 + r$ with $\langle f_0, r \rangle_{D_0} = 0$, expand
$$
\hat D_\delta(f_0 + r) = \hat D_\delta(f_0) + 2\operatorname{Re}\int_{\mathbb{D}} \overline{f_0}\, r\, (\hat\rho_\delta - \rho_0)\,dA + \hat D_\delta(r). \tag{63}
$$
Note first a geometric lower bound on the opposite-corner distance $d_- = \lvert \zeta^2 - e^{2i\theta_-} \rvert$ ($\theta_- = -\pi/4 + \tau$) used in both Modules A4 and A5: for all $r \in [0, 1]$, $\theta \in [0, \pi/2]$, and $\lvert \tau \rvert \le d_b < \pi/4$, we have $\theta - \theta_- \in [\pi/4 - d_b, 3\pi/4 + d_b]$, so $\sin(\theta - \theta_-) \ge \sin(\pi/4 - d_b) =: \sigma$ and $d_-^2 = (1 - r^2)^2 + 4 r^2 \sin^2(\theta - \theta_-) \ge (1 - u)^2 + 4 u \sigma^2$ ($u = r^2 \in [0, 1]$). The quadratic attains its minimum at $u_* = 1 - 2\sigma^2 = \sin(2 d_b) \in [0, 1]$ with value $4\sigma^2(1 - \sigma^2) = \cos^2(2 d_b)$, so $d_- \ge \cos(2 d_b)$ (and for $r \ge 0.90$, directly $d_- \ge 2(0.90)\sigma > 1$ when $d_b = 4/25$).

1. *Diagonal term $\hat D_\delta(f_0) - 1 \le C_\rho \delta^2$ (`T_rho`, `T_fdiff`, `C_A2`).* By $C_4$ symmetry, $\hat\rho_{-\tau}(\zeta) = \hat\rho_\tau(i\zeta)$ and $\lvert f_0(i\zeta) \rvert = \lvert f_0(\zeta) \rvert$, so $\partial_\tau|_{\tau=0}\int_{r \le 0.90} \lvert f_0 \rvert^2 \hat\rho_\tau\,dA = 0$ (and likewise on $r > 0.90$, and for $\int_{r \le 0.90} \hat\rho_\tau\,dA$ and $\int_{r \le 0.90} \overline{f_0}\,\hat\rho_\tau\,dA$). On $r \le 0.90$, split $\lvert f_0 \rvert^2 = \bar f_0^2 + (\lvert f_0 \rvert^2 - \bar f_0^2)$ with $\bar f_0^2 \le 1/Z_0$. The difference term `T_fdiff` (and `T_fdiff_1` for $\overline{f_0} - \bar f_0$) is bounded via $\partial_\tau^2 \hat\rho_\tau = (L'' + (L')^2)\hat\rho_\tau$ ($L = \log\hat\rho_\tau$) on $r \le 0.20$ (8 angular bins with incomplete-gamma radial moments) and on the certified interior grid $r \in [0.20, 0.90]$, averaged via (62).

   For $Z_{90, \tau} := \int_{r \le 0.90} \hat\rho_\tau\,dA$, insert the smooth cutoff $\chi(s) = \chi_0((s - s_a)/(s_b - s_a))$ in physical coordinates $s = \lvert \Phi_\tau(\zeta) \rvert^2$, where $s_a = 12/100$, $s_b = 158/1000$, $\chi_0(u) = 1$ for $u \le 0$, $\chi_0(u) = 0$ for $u \ge 1$, and $\chi_0(u) = 1 - 10 u^3 + 15 u^4 - 6 u^5$ on $[0, 1]$. On $[0, 1]$, $\chi_0'(u) = -30 u^2(1-u)^2$ satisfies $\lvert \chi_0' \rvert \le 15/8$ (at $u = 1/2$), and $\chi_0''(u) = -60 u(1-u)(1-2u)$ satisfies $\lvert \chi_0'' \rvert \le 10/\sqrt{3}$ (at $u = (1 \mp 1/\sqrt{3})/2$). Since `build_a4_static` certifies $\lvert \Phi_\tau \rvert^2 < s_a$ on $0.20 \le r \le 0.60$ and $\lvert \Phi_\tau \rvert^2 > s_b$ on $0.85 \le r \le 0.90$ for all $\tau \in [0, 4/25]$, the maximum modulus principle gives $\Phi_\tau(B_{0.60}) \subset B_{\sqrt{s_a}}$, and injectivity of $\Phi_\tau$ with $\Phi_\tau(0) = 0$ (so the connected disk $B_{\sqrt{s_b}}$ misses $\partial\Phi_\tau(B_{0.90}) = \Phi_\tau(\partial B_{0.90})$) gives $B_{\sqrt{s_b}} \subset \Phi_\tau(B_{0.90})$. Changing variables $z = \Phi_\tau(\zeta)$ therefore removes the Jacobian from the $\chi$-part:
   $$
   \int_{r \le 0.90} \chi(\lvert \Phi_\tau \rvert^2)\hat\rho_\tau\,dA
   = \int_{B_{\sqrt{s_b}}} \chi(\lvert z \rvert^2) e^{2B(m_0 + \phi_{a(\tau)}(z) - m(t(\tau)))}\,dA(z).
   $$
   For finite $B_b$ with $B_a < 2500$ (`use_polar_trho`), the second $\tau$-derivative is enclosed over the polar $R_4$ grid (`_build_Ra_polar_grid`, sub-stepping $B$ into 8 or 12 subintervals), integrating $s e^{-r s}$ and $s^2 e^{-r s}$ via `_iye` and `_iy2e_hi`, and keeping negative second-derivative terms `q2h < 0` only on boxes with $s_b' \le s_a$ where $\chi \equiv 1$ (since $0 \le \chi \le 1$ on $[s_a, s_b]$). For $B_a \ge 2500$ (including $B_b = \infty$), split at $s_c = 1/100$. On $s \le s_c$, using (7), $Z_0 \ge \frac{2\pi z_0}{B} e^{2B m_0}$, and $w = Bs/2$, the leading Gaussian quadratic term is
   $$
   \frac{(\gamma')^2}{4\pi z_0}\int_0^{2\pi} \cos^2(2\varphi)\!\left(\int_0^{B s_c / 2} w^2 e^{-w(1 - \gamma\cos 2\varphi)}\,dw\right) d\varphi.
   $$
   The full integral $w \in [0, \infty)$ equals $\frac{(\gamma')^2}{2 z_0}\frac{d^2}{d\gamma^2}(1 - \gamma^2)^{-1/2} = \frac{(\gamma')^2(1 + 2\gamma^2)}{2 z_0 (1 - \gamma^2)^{5/2}}$ (`g_full / z0`). For finite $B_b$, setting $c = B_b s_c / 2 \ge B s_c / 2$, the function $h(u) = \int_c^\infty w^2 e^{-uw}\,dw$ is convex on $(0, \infty)$, so pairing $\varphi$ with $\varphi + \pi/2$ yields $\frac{1}{2}(h(1 - \gamma\cos 2\varphi) + h(1 + \gamma\cos 2\varphi)) \ge h(1) = 2 e^{-c}(1 + c + c^2/2)$, allowing subtraction of $\frac{(\gamma')^2}{2} e^{-c}(1 + c + c^2/2)$ before replacing $\lvert \gamma' \rvert$ and $\lvert \gamma \rvert$ by their band upper bounds. The $\gamma''$ and $R_4$ terms on $s \le s_c$ (using $\lvert e^{2B R_4} - 1 \rvert \le 2B K_0 s^2 e^{2B K_0 s_c s}$ with $\beta_s = \frac{1 - \gamma_{\mathrm{hi}}}{2} - 2 K_0 s_c > 1/5$) are bounded by incomplete-gamma moments, the annulus $[s_c, s_b]$ by `ra_band_boxes`, and the $(1 - \chi)$ remainder on $r \in [0.60, 0.90]$ by `T_rho_chi` (using the product rule on $(1 - \chi)\hat\rho_\tau$ and $\psi_\tau \le \mathrm{dp}_{12} < 0$ for $s \ge s_a$). Together these certify $Z_{90, \delta} - Z_{90, 0} \le C_{Z, 90} \delta^2 Z_0$ and $\lvert Z_{90, \delta} - Z_{90, 0} \rvert \le C_{Z, 90, \mathrm{abs}} \delta^2 Z_0$.

   On the outer annulus $r \in [0.90, 1)$ (`C_A2`), restrict to $Q_1 = [0, \pi/2]$ (4 quadrants), where $d_- \ge d_{-, 90} > 1$. Since $d_\pm^2 = 1 + r^4 - 2 r^2 \cos(2(\theta - \theta_\pm))$ with $\theta_\pm = \pm(\pi/4 - \tau)$, we have $\lvert \partial_\tau \log d_\pm \rvert = \frac{2 r^2 \lvert \sin(2(\theta - \theta_\pm)) \rvert}{d_\pm^2} \le \frac{2}{d_\pm}$ (as $d_\pm \ge 2 r \lvert \sin(\theta - \theta_\pm) \rvert$) and $\lvert \partial_\tau^2 \log d_\pm \rvert \le \frac{4 r^2}{d_\pm^2} + 2(\partial_\tau \log d_\pm)^2 \le \frac{12}{d_\pm^2}$. Hence $\lvert L' \rvert \le a_{l1} + 2B C_{p1} + 2/d_+$ with $a_{l1} = \lvert (c^2)' \rvert / c^2 + 2/d_{-,90}$, so $\lvert L' \rvert^2 \le 2(a_{l1} + 2B C_{p1})^2 + 8/d_+^2$ and the $d_+^{-2}$ coefficient in $\lvert L'' \rvert + \lvert L' \rvert^2$ is $12 + 8 = 20$. With $y = 1 - r$, $s_2 = 1 + r_0$, and $B_s = 4 r_0 / \pi$, $d_+^2 \ge (s_2 y)^2 + B_s^2 \psi^2$ for $\psi = \theta - \theta_+ \in [-\pi/2, \pi/2]$, giving $4\int_{Q_1} d_+^{-p}\,d\theta \le \frac{8}{B_s}\log(2e/y)$ ($p=1$, verifying $y_{\mathrm{hi}} + 4/s_2 < 2e$), $\frac{4\pi}{B_s s_2 y}$ ($p=2$), $\frac{8}{B_s s_2^2 y^2}$ ($p=3$), and $\frac{2\pi}{B_s s_2^3 y^3}$ ($p=4$). On the final bin $[0.99, 1)$, the `c_ylog` factor $y^2 \log^2(2e/y)$ makes every integral convergent via `_int_yp_log2` and `_int_yp_log3` (while the $\partial_\tau^2 \psi_\tau$ term uses $d_+ \ge s_2 y$ and $\int_0^{2\pi} \lvert \partial_\tau^2 \tilde\phi_\tau \rvert\,d\theta \le C_{p2, 90}$), justifying Fubini and yielding $C_\rho = C_{Z, 90} + T_{\mathrm{fdiff}} + C_{A2}$.

2. *Outer cross term `B.2` and outer $\hat D_\delta(r)$.* For $r \in H^1_0(\mathbb{D})$, 1D Hardy's inequality in $y = 1 - \rho$ (for $g \in C_c^\infty((0, 1])$, integrating by parts drops the boundary term $-\lvert g(0.1) \rvert^2 / 0.1 \le 0$ and Cauchy–Schwarz gives $\int_0^{0.1} \frac{\lvert g(y) \rvert^2}{y^2}\,dy \le 4\int_0^{0.1} \lvert g'(y) \rvert^2\,dy$, extended to $H^1_0(\mathbb{D})$ by density of $C_c^\infty(\mathbb{D})$) gives
   $$
   \int_{0.90 \le \lvert z \rvert < 1} \frac{\lvert r(z) \rvert^2}{(1 - \lvert z \rvert)^2}\,dA(z)
   \le \frac{4}{0.90}\int_{0.90 \le \lvert z \rvert < 1} \lvert \partial_\rho r \rvert^2\,dA
   \le \frac{4}{0.90} \lVert \nabla r \rVert_{L^2(\mathbb{D})}^2
   = \frac{16}{0.90} \lVert \partial_{\bar\eta} r \rVert_{L^2(\mathbb{D})}^2.
   $$
   Since $w_\tau \le 1$, (59) gives $2\lVert \partial_{\bar\eta} r \rVert_2 \le \lVert \tilde h \rVert_{\mathcal{K}_\delta} + \alpha \int_0^\delta \lVert v_\tau \rVert_{\mathcal{K}_\tau}\,d\tau + (1 - \alpha)\lVert \partial_{\bar\eta} f_0 \rVert_{\mathcal{K}_0}$. Applying Cauchy–Schwarz to $2\int_{0.90 \le \lvert z \rvert < 1} \frac{\lvert r \rvert}{y} \cdot y \lvert f_0 \rvert \lvert \partial_\tau \hat\rho_\tau \rvert\,dA$ with the $p = 2, 4$ integrals above and $\mu_0 / Z_0 \le c_{\mathrm{smu}, z}^2 B^3 e^{-4B m_0}$ yields `K_B2` (and `K_B2_B`). Likewise, on $r \ge 0.90$, $\int_{r \ge 0.90} \lvert r \rvert^2 \hat\rho_\delta\,dA$ is bounded by Poincaré's inequality $\lambda_1(-\Delta_D^{R_a}) \ge 2\pi^2$ and $e^{2B(m_0 - m(t(\delta)) + \phi_{\max, 90})}$.

3. *Even-kernel decomposition of $r$ (`T_rem`).* Because $r \in H^1_{0,+}(\mathbb{D})$ is even, $\partial_{\bar\eta} r$ is odd. Averaging $\eta \mapsto -\eta$ in (40) replaces $(z - \eta)^{-1}$ by $\frac{\eta}{z^2 - \eta^2} = -\frac{1}{\eta} + \frac{z^2}{\eta(z^2 - \eta^2)}$. Write $r = c_r + r_{\mathrm{rem}}$ with the constant $c_r = -\frac{1}{\pi}\int_{\lvert \eta \rvert \ge 0.74} \eta^{-1}\partial_{\bar\eta} r\,dA$ (in Mode 1, replacing the $-(1 - \alpha)\partial_{\bar\eta} f_0$ part of $r$ directly by $-(1 - \alpha)(f_0 - \bar f_0)$ and absorbing $-(1 - \alpha)\bar f_0$ into $c_r$). On $\lvert z \rvert \le 0.90$, $\lVert r_{\mathrm{rem}} \rVert_{\hat D_{\tau, 90}}$ (uniformly for $\tau \in [0, \delta]$, including $\tau = 0$ and $\tau = \delta$) is bounded by Hilbert–Schmidt/Schur estimates on the three terms of (59) using (45) and the near-diagonal Schur cutoff $d_0 = 0.02$. In Mode 1, for the $g_1$ contribution, we further split $\frac{z^2}{\eta(z^2 - \eta^2)} = -\frac{z^2}{\eta^3} + \frac{z^4}{\eta^3(z^2 - \eta^2)}$: in the $z^2$ coefficient `g1_c2`, substituting $\overline{P_K(-\eta^4)}/(\bar\eta \eta^3) = s^{-4}\sum_{j=0}^K p_j (-1)^j s^{4j} e^{-i(4j+2)\theta}$ leaves only $\cos((4j+2)\theta)$ by evenness of $w_\tau \partial_\tau \tilde\phi_\tau$ in $\theta$, and the outer $v_\tau$ bins are split per $z$-bin (`e2_g1`) between Hilbert–Schmidt and $L^1$ estimates.

4. *$D_0$-orthogonality and completion of the square (`q_z`).* From $0 = \langle f_0, c_r + r_{\mathrm{rem}} \rangle_{D_0} = c_r M_0 + \langle f_0, r_{\mathrm{rem}} \rangle_{D_0}$, we get $\lvert c_r \rvert \sqrt{Z_0} \le \lVert r_{\mathrm{rem}} \rVert_{D_0} / m_r$ (bounding `cr_x`, `cr_d`), and rewriting $f_0 = \bar f_0 + (f_0 - \bar f_0)$ (with $\bar f_0 = M_0 / Z_0$) gives
   $$
   c_r Z_0 + \int_{r \le 0.90} r_{\mathrm{rem}} \rho_0\,dA
   = -\int_{r > 0.90} r_{\mathrm{rem}} \rho_0\,dA - \frac{Z_0}{M_0}\langle f_0 - \bar f_0, r_{\mathrm{rem}} \rangle_{D_0}.
   $$
   Here $\lVert f_0 - \bar f_0 \rVert_{D_0} = \sqrt{1 - M_0^2 / Z_0}$, so $\frac{\sqrt{Z_0}}{M_0}\lVert f_0 - \bar f_0 \rVert_{D_0} \le \sqrt{1 - m_r^2}/m_r$. Adding $\int_{r \le 0.90} r_{\mathrm{rem}}(\hat\rho_\delta - \rho_0)\,dA = \int_0^\delta \int_{r \le 0.90} r_{\mathrm{rem}} (\partial_\tau \log\hat\rho_\tau)\hat\rho_\tau\,dA\,d\tau$ (bounded by $\delta \sqrt{Z_0}\, S_{L1, 0} \sup_{\tau \in [0, \delta]} \lVert r_{\mathrm{rem}} \rVert_{\hat D_{\tau, 90}}$ via Cauchy–Schwarz) yields $\lvert c_r Z_0 + \int_{r \le 0.90} r_{\mathrm{rem}} \hat\rho_\delta\,dA \rvert \le \sqrt{Z_0}\, E$. Since $Z_{90, \delta} \le Z_{90, 0} + C_{Z, 90} \delta_0^2 Z_0 \le (1 + C_{Z, 90}\delta_0^2) Z_0$, setting $q_z := 1 - C_{Z, 90}\delta_0^2 > 0$ (verified strictly) ensures $2 Z_0 - Z_{90, \delta} \ge q_z Z_0$, and therefore
   $$
   \begin{aligned}
   \lVert c_r + r_{\mathrm{rem}} \rVert_{\hat D_{\delta, 90}}^2
   &= \lVert r_{\mathrm{rem}} \rVert_{\hat D_{\delta, 90}}^2 + \lvert c_r \rvert^2 (Z_{90, \delta} - 2 Z_0) + 2\operatorname{Re}\!\left[\overline{c_r}\!\left(c_r Z_0 + \int_{r \le 0.90} r_{\mathrm{rem}}\hat\rho_\delta\,dA\right)\right] \\
   &\le \lVert r_{\mathrm{rem}} \rVert_{\hat D_{\delta, 90}}^2 - q_z (\lvert c_r \rvert \sqrt{Z_0})^2 + 2 (\lvert c_r \rvert \sqrt{Z_0}) E
   \le \lVert r_{\mathrm{rem}} \rVert_{\hat D_{\delta, 90}}^2 + \frac{E^2}{q_z}.
   \end{aligned} \tag{64}
   $$
   Combining (64) with the $r > 0.90$ part of $\hat D_\delta(r)$ gives $\hat D_\delta(r) \le (c_x x + c_d \delta)^2$, and `_compute_D_bounds` checks $c_x < 1$. Finally, in the interior cross term $2\operatorname{Re}\int_{r \le 0.90} \overline{f_0}(c_r + r_{\mathrm{rem}})(\hat\rho_\delta - \rho_0)\,dA$, $c_r$ pairs with $\lvert \int_{r \le 0.90} \overline{f_0}(\hat\rho_\delta - \rho_0)\,dA \rvert \le C_{f\rho 2} \delta^2 \sqrt{Z_0}$ ($C_{f\rho 2} = C_{Z, 90, \mathrm{abs}} + T_{\mathrm{fdiff}, 1}$), while $r_{\mathrm{rem}}$ pairs with $\int_0^\delta \overline{f_0}(\partial_\tau \log\hat\rho_\tau)\hat\rho_\tau\,d\tau$ (bounded by $\delta S_{L1} \sup_\tau \lVert r_{\mathrm{rem}} \rVert_{\hat D_{\tau, 90}}$). Adding `B.2` produces (57) and $C_D$ in (58).

### 7.4. Numerator bounds $C_I / B$ across Modes 1, 2, and 3

From $\tilde\phi_\tau = c(\tau)^2(q(\tau)(U_+ + U_-) + v_\tau)$ with $A = c^2 q$, $\partial_\tau U_\pm = \pm \partial_\theta U_\pm$, and $\partial_\tau^2 U_\pm = \partial_\theta^2 U_\pm$, differentiating twice in $\tau$ and substituting (35) (which cancels $c^2 q''(U_+ + U_-)$) gives the exact identity
$$
\partial_\tau^2 \tilde\phi_\tau - \partial_\theta^2 \tilde\phi_\tau
= \frac{(c^2)''}{c^2}\tilde\phi_\tau + 2 A' \partial_\theta(U_+ - U_-) + 2(c^2)' q' (U_+ + U_-) + 2(c^2)' \partial_\tau v_\tau + c^2 G_{\mathbb{D}}[\tilde H_\tau]. \tag{65}
$$
We also split $v_\tau = \frac{3}{2} q (V_+ + V_-) + v_{\mathrm{rem}, \tau}$ from (37), so $\partial_\theta^2 \tilde\phi_\tau = A \partial_\theta^2(U_+ + U_-) + \frac{3}{2} A \partial_\theta^2(V_+ + V_-) + c^2 \partial_\theta^2 v_{\mathrm{rem}, \tau}$. For $U_\pm$, (30) expresses $-\partial_\psi^2 U = -(\partial_\psi^2 U + U) + U$, with $-(\partial_\psi^2 U + U) \le 0$ for $\beta \ge \beta_0 := \arccos(2/\pi)$ (since $\frac{1 + e^{-2t}}{4} \le \frac{1}{2}$). For the Poisson-kernel part of $V_1$, with $P_{r^2}(2\psi) = \frac{1 - r^4}{1 - 2r^2\cos(2\psi) + r^4} = \frac{d}{d\psi}\arctan(\coth t \tan\psi)$ and $\sin\psi(u_0) = u_0 \sinh t$ (for any $u_0 > 0$ with $u_0 \sinh t < 1$), we have $\int_{\psi(u_0)}^{\pi/2} P_{r^2}(2\psi)\,d\psi = \frac{\pi}{2} - \arctan(\coth t \tan\psi(u_0)) \le \arctan(1/u_0)$ since $\coth t \tan\psi(u_0) = u_0 \frac{\cosh t}{\cos\psi(u_0)} \ge u_0$. For the inner disk $\lvert \eta \rvert < 0.74$, `_inner_tail_I_and_g1` bounds the contribution to (61) (and to $\lVert v_\tau \rVert_{\mathcal{K}_\tau}^2 / (B\mu_0)$) using uniform bounds on $\partial_\tau \tilde\phi_\tau$, $\partial_\tau^2 \tilde\phi_\tau$, $\tilde\phi_\tau \ge \phi_{\min}$, and $\lVert g_0 \rVert_{L^2} / c_*$. On $\lvert \eta \rvert \ge 0.74$ ($t \in (0, t_{74}]$), the three modes bound (61) as follows:

- *Mode 1: $[130, 2640]$, angular integration by parts (`_eval_band_I_ygrid` with `pk_info`).* Using $\partial_\theta^2 w_\tau = (-2B\partial_\theta^2\tilde\phi_\tau + 4B^2(\partial_\theta\tilde\phi_\tau)^2) w_\tau$, rewrite (60) as
  $$
  \partial_\tau^2 w_\tau = \partial_\theta^2 w_\tau + 4B^2\bigl[(\partial_\tau \tilde\phi_\tau)^2 - (\partial_\theta \tilde\phi_\tau)^2\bigr] w_\tau - 2B(\partial_\tau^2 \tilde\phi_\tau - \partial_\theta^2 \tilde\phi_\tau) w_\tau. \tag{66}
  $$
  On each $t$-bin with $\varepsilon := \varepsilon_q + e_{0,\mathrm{post}}(e^{-t_b}) < P_{\min}$, set $\psi_P(\theta) := (\lvert P_K(-\eta^4) \rvert - \varepsilon)^2$, which is $C^\infty$ in $\theta$ because $\lvert P_K \rvert \ge P_{\min} > \varepsilon > 0$. Since $\lvert \lvert Q_0 \rvert - \lvert P_K \rvert \rvert \le \varepsilon$, we have $0 \le \lvert Q_0 \rvert^2 - \psi_P \le (\lvert P_K \rvert + \varepsilon)^2 - (\lvert P_K \rvert - \varepsilon)^2 = 4\lvert P_K \rvert \varepsilon \le 4 P_{\max} \varepsilon$. Integrating the $\psi_P \partial_\theta^2 w_\tau$ term by parts once in $\theta$ gives
  $$
  \int_0^{2\pi} \psi_P \partial_\theta^2 w_\tau\,d\theta
  = -\int_0^{2\pi} (\partial_\theta \psi_P)(\partial_\theta w_\tau)\,d\theta
  = 2B \int_0^{2\pi} (\partial_\theta \psi_P)(\partial_\theta \tilde\phi_\tau) w_\tau\,d\theta,
  $$
  where $\lvert \partial_\theta \psi_P \rvert = 4(1 - \varepsilon/\lvert P_K \rvert)\lvert \partial_\alpha \lvert P_K \rvert^2 \rvert \le 4(1 - \varepsilon / P_{\max, t})\lvert \partial_\alpha \lvert P_K \rvert^2 \rvert$ (since $\alpha = 4\theta - \pi$), bounded in $L^2$ by `_pk_dalpha_l2_hi` (`ac_ibp`). On the nonnegative remainder $(\lvert Q_0 \rvert^2 - \psi_P)\partial_\theta^2 w_\tau$, drop negative parts and apply the Mode 2 pointwise-combined bound `T_comb` (with $\eta = 0$). On the middle term $4B^2[(\partial_\tau\tilde\phi_\tau)^2 - (\partial_\theta\tilde\phi_\tau)^2]_+ w_\tau$ (`ac_cr`), $D_2$-symmetry restricts the integral to $Q_1 = [0, \pi/2]$ (factor $4$). Writing $u_\pm = \partial_\theta U_\pm$, we have $\partial_\tau \tilde\phi_\tau = A u_+ + D_{\mathrm{lo}} + S_{\tau, \mathrm{hi}}$ (keeping $r_\tau = A'(U_+ + U_-) + (c^2)' v_\tau$ signed inside $D_{\mathrm{lo}}$) and $\partial_\theta \tilde\phi_\tau = A u_+ + T_{\mathrm{lo}} + S_{\theta, \mathrm{hi}}$, so the singular $A^2 u_+^2$ term cancels identically in $(\partial_\tau\tilde\phi_\tau)^2 - (\partial_\theta\tilde\phi_\tau)^2 = (2 A u_+ + D_{\mathrm{lo}} + T_{\mathrm{lo}} + S_{\tau,\mathrm{hi}} + S_{\theta,\mathrm{hi}})(D_{\mathrm{lo}} - T_{\mathrm{lo}} + S_{\tau,\mathrm{hi}} - S_{\theta,\mathrm{hi}})$. In $S_{\tau,\mathrm{hi}} - S_{\theta,\mathrm{hi}} = c^2(v_{d,\mathrm{hi}} - v_{\theta,\mathrm{hi}}) - 3 A R'_{V, >M_s, -}$, the $R'_{V, >M_s, +}$ tail cancels while $R'_{V, >M_s, -}$ is only $\pi$-periodic, so $\lVert R'_{V, >M_s, -} \rVert_{L^2(Q_1, 2\,d\theta/\pi)} \le \sqrt{2}\lVert R'_{V, >M_s, -} \rVert_{L^2(d\theta/(2\pi))}$ (giving the $\sqrt{2}$ factor in `Sdiff_hi`); likewise $\lVert u_+ w_\tau \rVert_{L^2(Q_1, 2\,d\theta/\pi)} \le \sqrt{2}\lVert u_+ w_\tau \rVert_{L^2(d\theta/(2\pi))}$ (cancelling $1/\sqrt{2}$ in $\sqrt{t} = \sqrt{y/(2B)}$ in `cr3`). On the innermost $t$-bin (`i_cur == 0`), `cr4` uses the parallelogram law and `ww_c1` uses $\int_0^{\pi/2} \lvert V' \rvert\,d\psi = V(0) - V(\pi/2) \le t/2$ (by Lemma 4.3 and $0 \le V \le t/2$). The last term of (66) is bounded via (65).

- *Mode 2: $[2640, 10^6]$, combined corner integral (`_eval_band_I_ygrid` with `q_polya`, $\eta \in \{0, 1/4, 1/8\}$).* Here $\psi_P = 0$ and $\lvert Q_0 \rvert \le q_{\mathrm{polya}} + e_0$ (with $q_{\mathrm{polya}} = 1 + (\mathrm{col}_0 + b_{\ell^1})/(1 - m_c)$ from Section 6.1). Splitting $(\partial_\tau \tilde\phi_\tau)^2 \le (1 + \eta) A^2 (u_+ - u_-)^2 + (1 + \eta^{-1}) Z_\tau^2$ when $\eta > 0$ (or expanding the cross term directly when $\eta = 0$), `T_comb` combines $2B A(-(\partial_\psi^2 U_+ + U_+))$ with $4B^2(1 + \eta) A^2 u_+^2$ pointwise in $\beta$ ($\sin\psi = \sinh t \tan\beta$, $y = 2Bt$). For $\beta > \beta_0$, the first term is negative (and $1/\cos\psi \ge 1$ preserves the upper bound), yielding a binwise bound of the form $\int_{y_a}^{y_b} (a_u + b_u y)_+ e^{-\nu_l y}\,dy$ with $b_u \ge 0$, $\nu_l > 0$. In `_int_lin_pos_exp`, exact endpoints $y_{al} = y_a.\mathrm{lower}()$ and $y_{bu} = y_b.\mathrm{upper}()$ are taken; when $a_u < 0 < b_u$ and $a_u + b_u y_{bu} > 0$, setting $y_{\mathrm{lo}} = (-a_u / b_u).\mathrm{lower}()$ and $y_s = \max(y_{al}, y_{\mathrm{lo}})$ gives $(a_u + b_u y)_+ \le b_u(y - y_{\mathrm{lo}})$ on $[y_s, y_{bu}]$ (and $0$ on $[y_{al}, y_s]$), evaluated via `_iye` and `_ie` and returned as an exact upper bound. For $B_a \ge 1600$ (where $\delta_0(B_a) \le 0.05$), `_eta_shift_corner` sharpens the lower bound on $\tilde\phi_\tau(e^{-t}, \theta_+ + \psi)/t$ by comparing with $\tilde\phi_0(e^{-t}, \pi/4 + \psi)/t$, using $A(\tau) \ge A(0)$ (since $A'(0) = 0$ and $A'' > 0$ on $[0, 0.05]$), `C_v_shift`, and $S(\beta_4) - S(\beta) \le \frac{1}{\pi}\log\frac{\cosh t}{\cos\psi}$ from (53).

- *Mode 3: $[10^6, \infty)$, Szegő/Minkowski–Parseval (`verify_a4_mp_slab`).* Fix $t_0 = 2 \times 10^{-4}$, $\psi_0 = 1/20$, and $\eta = 1/100$, and take a slab $\nu_c(B) \in [\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}]$ (with $\nu_{\mathrm{hi}} = \infty$ on $[4, \infty)$), setting $B_{\mathrm{lo}} = \frac{1}{2\nu_{\mathrm{lo}}} e^{(\nu_{\mathrm{lo}} - c_{\mathrm{cor}})/\kappa}$ (verified $B_{\mathrm{lo}} \ge 10^6 - 100 = 999900$, where the monotone-in-$B$ Module A2 table `a2_inf` is evaluated) and $d_{0,\mathrm{hi}} = \sqrt{4/B_{\mathrm{lo}}} \le 1/100$. Since $S_{0,\infty} \ge 1$, (52) gives $\lvert Q_0 \rvert \le u_{\mathrm{eff}} S_{0,\infty}$ on $r \ge 0.74$ with $u_{\mathrm{eff}} = 1 + u_{\mathrm{rat}} + e_0(0.74)$. Because $S_{0,\infty}^2 W_0(0) = G(W_0)$ and $2B\, G(W_0) \le J_{0,\mathrm{norm, hi}} = 2\pi \cdot \mathrm{J0\_over\_2pi}$, the factor $W_0(0)$ cancels in the two leading corner integrals on $(0, t_0]$ (using `eta_extra` from `_eta_shift_corner` plus $4 c_0^2 C_{dv_4} \psi_{\beta_0}$), yielding $C_{I,\mathrm{lead}} = u_{\mathrm{eff}}^2 \frac{J_{0,\mathrm{norm, hi}}}{2 J_{\mathrm{lo}}}(t_{1,\mathrm{eff}} + t_{2,\mathrm{eff}})$ with $A(\tau) \le A(0) + \frac{1}{2}\lVert A'' \rVert_\infty d_{0,\mathrm{hi}}^2$. For the subleading terms on $(0, t_0]$, (50) gives $M_q(B) := \sup_{r \ge 0.74} \lvert Q_0 \rvert^2 \le c_{M_q} \nu_c$ with $c_{M_q} = u_{\mathrm{eff}}^2 J_{0,\mathrm{norm, hi}}\,\mathrm{rat}_W$. Since $c_{\mathrm{cor}} = c_0^2(\frac{3}{2\pi} - \frac{1}{4}) > 0$ and $\nu_{\mathrm{lo}} > \max(3\kappa, 1/2)$, we have $\log(2B) = \frac{\nu_c - c_{\mathrm{cor}}}{\kappa} - \log\nu_c \le \frac{\nu_c}{\kappa} + \log 2$, and $\nu_c^p / B = 2\nu_c^{p+1} e^{-(\nu_c - c_{\mathrm{cor}})/\kappa}$ is strictly decreasing in $\nu_c \ge \nu_{\mathrm{lo}}$ for $p \in \{1, 2\}$, bounding $M_q / B$ and $M_q \log(2B) / B$ at $\nu_{\mathrm{lo}}$. Writing $y = 2Bt$ ($dt = dy/(2B)$) and $\tilde\phi_\tau / t \ge \nu_{m, 0} \in (0, 1)$, we use $\int_0^\infty y e^{-\nu_{m,0} y}\,dy = \nu_{m,0}^{-2}$, $\int_0^\infty y^2 e^{-\nu_{m,0} y}\,dy = 2\nu_{m,0}^{-3}$, $\log(1/t) = \log(2B\nu_{m,0}) + \log(1/(\nu_{m,0} y)) \le \log(2B) + \log(1/u)$ ($u = \nu_{m,0} y$) with $\int_0^\infty u^p \log(1/u) e^{-u}\,du \le \int_0^1 u^p \log(1/u)\,du = (p+1)^{-2}$ ($p = 1, 2$), the far-angle tail $8\int_{\psi_0}^{\pi/2} (\frac{t}{\pi\sin\psi})^2\,d\psi = \frac{8 t^2}{\pi^2}\cot\psi_0 \le \frac{8 t^2}{\pi^2 \psi_0}$, and for the $(c^2)''/c^2$ term (since $(c^2)'' < 0$ and $z e^{-z} \le 1/e$ is decreasing for $z \ge 1$),
  $$
  \int_0^\infty \nu(y) y e^{-\nu(y) y}\,dy \le \int_0^{1/\nu_{m,0}} \frac{dy}{e} + \int_{1/\nu_{m,0}}^\infty \nu_{m,0} y e^{-\nu_{m,0} y}\,dy = \frac{3}{e \nu_{m,0}} \qquad (\nu(y) \ge \nu_{m,0}).
  $$
  On $[t_0, t_{74}]$, superharmonicity of $\tilde\phi_\tau$ gives $w_\tau \le e^{-2B\nu_{m,0} t_0}$, and $\nu_c \ge 1/2$ with $\nu_c^{3/2} \le B^{1/4}$ (Section 6.3) gives $M_q(B) \le 2 c_{M_q} B^{1/2}$ and $\lVert q_0 \rVert_\infty \le \sqrt{2 c_{M_q}}\, B^{1/4}$, bounding both `CI_t0` and the inner tail `CI_in` ($\lvert \eta \rvert < 0.74$) uniformly for all $B \ge B_{\mathrm{lo}}$ via `_max_Bp_exp`.

On every slab of Modes 1, 2, 3a, and 3b, `verify.py` certifies $C_I / B + C_D / B_a < c_m$ (with $B_a = B_{\mathrm{lo}}$ in Mode 3), so Lemma 7.1 yields $\mu_1^+(t(\delta), B) > \mu_0(B)$ for all $B \ge 130$ and all $\delta \in (0, \delta_0(B)]$.

---

## 8. Odd sector and intermediate-$\delta$ even sector for $B \ge 130$ (Module A5)

Fix $B \ge 130$ and $\delta \in [0, 21/50]$ (with $\delta \ge \delta_0(B)$ in the even sector), and set $a = a(\delta) = e^{t(\delta)}$. To prove $\mu_1^\pm(t(\delta), B) > \mu_0(B)$, let $0 \neq f \in H^1_{0,\pm}(\mathbb{D})$ be normalized so that $N_\delta(f) = 1$, i.e., $h := 2 w_\delta^{-1/2} \partial_{\bar\eta} f$ satisfies $\lVert h \rVert_{L^2(\mathbb{D})} = 1$. By (26), (54), and attainment of the infimum, it suffices to show $\mu_0 \hat D_\delta(f) < e^{2B(m_0 - m(t(\delta)))}$. Throughout, (12), (39), and (46) give $\mu_0 Z_0 \le \mu_Z B$ with $\mu_Z := \min(2\mu_{\mathrm{fac}}, \frac{2\pi}{m_r^2 J_{\mathrm{lo}}})$.

### 8.1. Parity-symmetrized Cauchy–Pompeiu decomposition

Split $\hat D_\delta(f)$ at $r = \lvert z \rvert = 0.90$.

- *Outer annulus $r \in [0.90, 1)$ (`T_out`).* Since $v = f \circ \Phi_\delta^{-1} \in H^1_0(R_a)$, $\lambda_1(-\Delta_D^{R_a}) = \pi^2(a^2 + a^{-2}) \ge 2\pi^2$, and $w_\delta \le 1$, conformal invariance of the Dirichlet integral gives $\int_{\mathbb{D}} \lvert f \rvert^2 \lvert \Phi_\delta' \rvert^2\,dA \le \frac{1}{2\pi^2}\int_{\mathbb{D}} 4\lvert \partial_{\bar\eta} f \rvert^2\,dA \le \frac{1}{2\pi^2} N_\delta(f) = \frac{1}{2\pi^2}$. Using (39), $m(t(\delta)) \ge m_{\mathrm{lo}}$, and $\tilde\phi_\delta \le \phi_{\max, 90}$ on $r \ge 0.90$,
  $$
  \mu_0 \int_{0.90 \le \lvert z \rvert < 1} \lvert f(z) \rvert^2 \hat\rho_\delta(z)\,dA(z)
  \le \frac{c_{\mu_0}}{2\pi^2} B^2 e^{-2B(m_{\mathrm{lo}} - \phi_{\max, 90})}.
  $$

- *Inner disk $r \le 0.90$.* For $f \in H^1_{0,\pm}(\mathbb{D})$, $\partial_{\bar\eta} f(-\eta) = \mp \partial_{\bar\eta} f(\eta)$. Averaging $\eta \mapsto -\eta$ in (40) gives $\sqrt{\mu_0 \hat\rho_\delta(z)}\, f(z) = \frac{1}{2\pi}\int_{\mathbb{D}} \sqrt{\mu_0 \hat\rho_\delta(z) w_\delta(\eta)}\, K_\pm(z, \eta) h(\eta)\,dA(\eta)$, where
  $$
  K_-(z, \eta) = \frac{1}{2}\!\left(\frac{1}{z - \eta} + \frac{1}{z + \eta}\right) = \frac{z}{z^2 - \eta^2}, \qquad
  K_+(z, \eta) = \frac{1}{2}\!\left(\frac{1}{z - \eta} - \frac{1}{z + \eta}\right) = \frac{\eta}{z^2 - \eta^2} = -\frac{1}{\eta(1 - \xi)}, \tag{67}
  $$
  with $\xi = z^2 / \eta^2$. We partition $(z, \eta) \in B_{0.90} \times \mathbb{D}$ into three disjoint regions with cutoff $d_0 = 1/50$:
  1. *Near-diagonal (`T_in`):* $\min(\lvert z - \eta \rvert, \lvert z + \eta \rvert) < d_0$. Here $\lvert \eta \rvert < 0.92$, and since $\tilde\phi_\delta(-\eta) = \tilde\phi_\delta(\eta)$, we have $\lvert \tilde\phi_\delta(z) - \tilde\phi_\delta(\eta) \rvert \le G_{92} d_0$, where $G_{92} \ge \sup_{\lvert \zeta \rvert \le 0.92} \lvert \nabla\tilde\phi_\delta(\zeta) \rvert$ is bounded using Lemma 5.2(1) and $d_- \ge \cos(2 d_b)$ (Section 7.3). Thus $\sqrt{\mu_0 \hat\rho_\delta(z) w_\delta(\eta)} \le \sqrt{\mathrm{jac}_{90} c_{\mu_0}}\, B e^{-B(m_{\mathrm{lo}} - G_{92} d_0)}$. For each $z$, by radial rearrangement $\int_{B(-z, d_0)} \lvert z - \eta \rvert^{-1}\,dA(\eta) \le \int_{B(z, d_0)} \lvert z - \eta \rvert^{-1}\,dA(\eta) = 2\pi d_0$, so $\frac{1}{2\pi}\int_{B(z, d_0) \cup B(-z, d_0)} \lvert K_\pm(z, \eta) \rvert\,dA(\eta) \le 2 d_0$, and symmetrically in $z$ for each $\eta$. The Schur test bounds this operator's $L^2 \to L^2$ norm by $2 d_0 \sqrt{\mathrm{jac}_{90} c_{\mu_0}}\, B e^{-B(m_{\mathrm{lo}} - G_{92} d_0)}$.
  2. *Off-main pairs (`hs_rest`):* $\min(\lvert z - \eta \rvert, \lvert z + \eta \rvert) \ge d_0$ with either $(r \le 0.65,\, s < 0.74)$ or $(r \in [0.65, 0.90],\, s \in [0, 1))$, where $s = \lvert \eta \rvert$. Using $\lvert K_\pm(z, \eta) \rvert^2 \le \frac{1}{2}(\lvert z - \eta \rvert^{-2} + \lvert z + \eta \rvert^{-2})$, the Hilbert–Schmidt norm is bounded binwise via (45).
  3. *Main block:* $r \le 0.65$ and $s \ge 0.74$ (disjoint from the near-diagonal since $s - r \ge 0.09 > d_0$). We bound its squared Hilbert–Schmidt norm $\frac{\mu_0}{4\pi^2}\int_{r \le 0.65}\int_{s \ge 0.74} \hat\rho_\delta(z) w_\delta(\eta) \lvert K_\pm(z, \eta) \rvert^2\,dA(\eta)\,dA(z)$ separately for each parity.

### 8.2. Main-block estimates, partition ratio $Z_{\mathrm{rat}}$, and grid coverage

- *Odd main block.* For fixed $r \in [0, 0.65]$ and $s \in [0.74, 1)$, the Poisson integral gives $\frac{1}{2\pi}\int_0^{2\pi} \frac{r^2}{\lvert s^2 e^{2i\theta} - r^2 \rvert^2}\,d\theta = \frac{r^2}{s^4 - r^4}$. Writing $s\,ds = s^2\,dt$ ($s = e^{-t}$), the factor $\frac{s^2}{s^4 - r^4} = (s^2 - r^4/s^2)^{-1}$ is strictly decreasing in $s \in (r, 1]$, giving an upper bound at the lower endpoint of each $s$-bin, paired with the radial $r^2$-moment of $\hat\rho_\delta / Z_0$ (which is $O(B^{-1})$) and the certified boundary integral of $w_\delta$.

- *Even main block.* Set $q = \lvert \xi \rvert = r^2 / s^2 \in [0, 1)$. Since $(1 - \xi)^{-1} = 1 + \frac{\xi}{1 - \xi} = 1 + \xi + \xi^2 + \frac{\xi^3}{1 - \xi}$, expanding $\lvert 1 + \frac{\xi}{1 - \xi} \rvert^2$ gives the exact identity and bound
  $$
  \frac{1}{\lvert 1 - \xi \rvert^2} - 1 - 2\operatorname{Re}\xi - 2\operatorname{Re}(\xi^2)
  = 2\operatorname{Re}\frac{\xi^3}{1 - \xi} + \frac{q^2}{\lvert 1 - \xi \rvert^2}
  \le \frac{2 q^3}{1 - q} + \frac{q^2}{(1 - q)^2}
  = \frac{q^2(1 + 2q - 2q^2)}{(1 - q)^2}. \tag{68}
  $$
  As the sum of $\frac{q^2}{(1-q)^2}$ and $\frac{2q^3}{1-q}$, the right-hand side of (68) is strictly increasing on $[0, 1)$, and is bounded binwise at $q_{\max} = r_{\max}^2 / s_{\min}^2$.
  - *Constant term $1$ (`Z_rat`, `W74`):* Using $\int_{r \le 0.65} \hat\rho_\delta\,dA \le \hat Z_\delta := e^{2B(m_0 - m(t(\delta)))}\int_{R_a} e^{2B\phi_a}\,dA$ and $\mu_0 Z_0 \le \mu_Z B$, the constant term contributes at most $\frac{\mu_Z}{2\pi} Z_{\mathrm{rat}} W_{74}$, where $W_{74} \ge \frac{B}{2\pi}\int_0^{t_{74}}\int_0^{2\pi} w_\delta(e^{-t}, \theta)\,d\theta\,dt$ and $Z_{\mathrm{rat}} \ge \hat Z_\delta / Z_0$. For $B_a < 400$, `_Z_rat_polar` bounds $\hat Z_\delta / Z_0$ on $B_{\sqrt{s_b}} \subset R_a$ ($s_b = 18/100$ for $d_b \le 261/1000$, else $s_b = 14/100$) using a polar $R_4$ grid (separating exact upper bounds $r_{4h} > 0$ and $r_{4h} \le 0$ in $e^{2B R_4}$), plus the outer region $R_a \setminus B_{\sqrt{s_b}}$ of area $1 - \pi s_b$ using $\phi_a - m \le \mathrm{dp}_{s_b} < 0$. For $B_a \ge 400$ (including $B_b = \infty$), `_Z_rat_hi` splits off $s \le s_c$, evaluates the exact Gaussian integral $\frac{1}{2\pi}\int_0^{2\pi} (1 - \gamma\cos 2\varphi)^{-1}\,d\varphi = (1 - \gamma^2)^{-1/2}$ (subtracting the $s > s_c$ Gaussian tail, which is at least $e^{-B s_c / 2}$ by convexity of $u \mapsto e^{-cu}/u$ on $(0, \infty)$ applied to $1 \pm \gamma\cos 2\varphi$), and uses harmonicity $\int_{B_{\sqrt{s_c}}} R_4 e^{-Bs/2}\,dA = 0$ (from (8), since $m \ge 2$) to cancel the leading linear $R_4$ term, bounding the remaining $R_4$ and $s > s_c$ terms uniformly.
  - *Harmonic terms $2\operatorname{Re}\xi$ and $2\operatorname{Re}(\xi^2)$ (`_W74_band`, `c_z`):* Because $\hat\rho_\delta$ and $w_\delta$ are even in $\theta$, the sine parts of $\operatorname{Re}(z^{2k}/\eta^{2k})$ ($k = 1, 2$) integrate to zero, leaving $2\cos(2k\theta_z)\cos(2k\theta_\eta)(r/s)^{2k}$. In `_W74_band`, `W74_2` pairs $(\theta, \pi/2 - \theta)$ (since $\cos(2(\pi/2 - \theta)) = -\cos 2\theta$) and `W74_4` pairs $(\theta, \pi/4 - \theta)$ and $(\pi/2 - \theta, \pi/4 + \theta)$ (since $\cos(4(\pi/4 \mp \theta)) = -\cos 4\theta$) via `_pdiff`, using a $y = 2Bt$ grid for finite $B_b$ and splitting $(0, t_{b0}] \cup [t_{b0}, t_{74}]$ for $B_b = \infty$. On the $z$-side, `c_z` uses $\lvert e^u - 1 \rvert \le \lvert u \rvert e^{\lvert u \rvert}$ on $r \le 0.20$ and $(\theta, \pi/2 - \theta)$ pairing on $[0.20, 0.65]$ (using log-concavity of $B \mapsto B e^{-rB}$ on $[B_a, B_b]$ so its minimum is attained at an endpoint).

- *Gain and exact rational coverage (`verify_a5`).* Combining the three inner operator-norm bounds by the triangle inequality, squaring, and adding `T_out` yields `lhs` $\ge \mu_0 \hat D_\delta(f)$. On a cell $[d_a, d_b] \times [B_a, B_b]$ (with $B_b = \infty$ allowed), set $\mathrm{dm}_2 = \max(2(m_0 - m_{\mathrm{hi}}), c_m d_a^2)$ and
  $$
  \mathrm{exp\_g} := \begin{cases} B_a\,\mathrm{dm}_2, & B_a < 625/4 \text{ (or odd sector)}, \\ \max(B_a\,\mathrm{dm}_2,\, 4 c_m), & B_a \ge 625/4 \text{ (even sector, } \delta \ge \delta_0(B)\text{)}, \end{cases} \tag{69}
  $$
  since for $B \ge 625/4$ and $\delta \ge \delta_0(B) = 2/\sqrt{B}$, (25) gives $2B(m_0 - m(t(\delta))) \ge c_m B \delta^2 \ge 4 c_m$. Thus $e^{2B(m_0 - m(t(\delta)))} \ge e^{\mathrm{exp\_g}} =: \mathrm{gain}$, and verifying `lhs < gain` (in the odd sector, `lhs_od < gain_od`, i.e., `lhs_od / gain_od < 1`, with `gain_od = exp(B_a * dm2) >= 1`) proves $\mu_1^\pm(t(\delta), B) > \mu_0(B)$.

  `verify_a5` builds 11 interior geometries and partitions $[0, 21/50]$ in exact `Fraction` arithmetic into 32 contiguous $\delta$-bands ($8$ of width $1/50$ on $[0, 4/25]$, $8$ of width $1/200$ on $[4/25, 1/5]$, $10$ of width $1/100$ on $[1/5, 3/10]$, and $6$ of width $1/50$ on $[3/10, 21/50]$), and partitions $[130, \infty)$ into 23 contiguous $B$-slabs with exact endpoints
  $$
  130,\, 132,\, 135,\, 140,\, 148,\, \tfrac{625}{4},\, 175,\, 200,\, 240,\, 300,\, 400,\, 550,\, 800,\, 1200,\, 2000,\, 3500,\, 6000,\, 10^4,\, 2\cdot 10^4,\, 4\cdot 10^4,\, 8\cdot 10^4,\, 1.5\cdot 10^5,\, 2.5\cdot 10^5,\, \infty.
  $$
  All $32 \times 23 = 736$ cells are checked in the odd sector. In the even sector, `need_ev` selects a cell in exact `Fraction` arithmetic whenever $d_b > 4/25$ (for $B_b \le 625/4$), $d_b^2 B_b > 4$ (for $625/4 < B_b < \infty$), or $B_b = \infty$ (652 cells in total). Indeed, if $(B, \delta) \in [B_a, B_b] \times [d_a, d_b]$ satisfies $\delta > \delta_0(B)$, then either $B_b \le 625/4$ and $d_b \ge \delta > 4/25$, or $B_b > 625/4$ and $d_b^2 B_b \ge \delta^2 B > 4$ (or $B_b = \infty$); the boundary curve $\delta = \delta_0(B)$ is already covered by Module A4 on $(0, \delta_0(B)]$.

---

## 9. Computer-assisted verification and proof of Theorem 1.1

### 9.1. Structure of `verify.py`, `certificate.json`, and determinism

The standalone script `verify.py` (12,439 lines, 570,751 bytes, 183 top-level definitions, SHA-256 `131051c3fd280cafa68c9f5ebe558ea8379b553eba6d47a48259a566dbdbe5e0`) uses only the Python standard library and `python-flint` (`arb`/`acb` ball arithmetic at 192-bit working precision). Its sections correspond directly to this paper:

| Lines | Module | Contents | Proof section |
| :--- | :--- | :--- | :--- |
| 1–76 | Header and helpers | Splits $B_0 = 130$, $B_1 = 2640$, $B_2 = 10^6$; `CheckFailed`, `require`, `arb_iv`, `arb_frac`, `verify_u4_part_constant` | 1, 4 |
| 77–1067 | Part B | Two-level sine-Schur anchors, blocked Cholesky, Shen–Legendre Temple, odd/outer, large-$B$ outer | 3 |
| 1068–1969 | Module A1 | Schwarz–Christoffel map, $v_0^{(4)}$, $\nu_{\mathrm{bd}}$, $F_\delta$, $\tilde H_\delta$ | 4.1–4.5 |
| 1970–2530 | Module A1-int | Legendre jets, interior torsion grid, polar $R_4$ enclosures | 4.7 |
| 2531–2630 | Module A1-extra | $k_G$ radial integrals, Fourier tail and shift bounds | 4.5 |
| 2631–3792 | Module A1-V | Secondary two-corner potential $V$, refined remainder $F_{\mathrm{rem}}$ | 4.6 |
| 3793–4193 | Module A1-phid | Certified $\tilde\phi_\delta / t$ tables | 4.7 |
| 4194–5192 | Module A2 | Square minimizer $f_0$, $e_0$, $b_k$, $J_{I_0}$ | 5 |
| 5193–6441 | Module A3-polya | Pólya-kernel and single-crossing operator bounds | 6.1 |
| 6442–7004 | Module A3-pk | Polynomial $P_K$ residual certification on $[130, 2640]$ | 6.2 |
| 7005–7665 | Module A3-mp | Szegő outer function and Minkowski–Parseval on $[10^6, \infty)$ | 6.3 |
| 7666–10968 | Module A4 | Cauchy–Pompeiu $f_0$ bounds and small-$\delta$ even closure | 7 |
| 10969–11704 | Module A5 | Odd sector on $[0, 21/50]$, even sector on $[\delta_0(B), 21/50]$ | 8 |
| 11705–12439 | Driver | Strict certificate parser/validator, `run_selftest` (32 checks), `_run_all`, `main` | 9 |

The file `certificate.json` (3,580,963 bytes, SHA-256 `7abebaf3cefed8b0d4791fc6b3ddc7b3d08aa9eb82faada95b869b360eb468b8`) contains only exact integer/rational/schema data: `mu_bits = 30`, `v1_bits = 24`, `anchors` (61 entries; 39 with `v1_q` and 22 with `null`), `slabs` (14 contiguous slabs covering $[0, 130]$, carrying 52 `t_boxes` in total with counts $0, 1, 1, 2, 3, 4, 4, 4, 5, 5, 5, 6, 6, 6$), `p_bits = 28`, and `pk_slabs` (20 contiguous slabs covering $[130, 2640]$). `verify.py` validates the JSON schema strictly (and requires the expected SHA-256 digest when loading the default `certificate.json`) and treats every certificate value as an untrusted witness, re-certifying all spectral, residual, and coverage inequalities in `arb`/`acb`.

The script contains zero floating-point literals, zero `assert` statements, zero `__debug__` branches, zero bare integer true-divisions, and zero `!=` comparisons on `arb` values; every check uses `require`, raising `CheckFailed` and exiting with code `1` (`NOT VERIFIED`) on failure (exit code `0` for `VERIFIED` or `SELFTEST OK`, exit code `2` for invalid CLI arguments). For determinism across `--jobs 1` and `--jobs 2`, cached exponentials in `w_cache` are computed independently via `(-4 * k * ta).exp()`, every slab task is independent and printed in fixed canonical order, and both modes invoke `verify_a5(..., strict=True)`.

### 9.2. Certified output summary (`check_output.txt`)

Running `verify.py` under Python `3.13.18` and `python-flint` `0.9.0` with `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error -O verify.py --jobs 3` (and identically without `-O`) exited with status `0`, 0 bytes on stderr, and byte-identical stdout (`check_output.txt`, 16,090 bytes, 93 lines, SHA-256 `1ad290ebf61077d6780c8fcba805fbcf222a6482e2dabbc5b73ad6559fa30afe`) ending in `VERIFIED`. The `-O` run completed in `22:40.39` (user `3263.48s`, sys `29.40s`, `242%` CPU, max RSS `1460392` KB); the non-`-O` run completed in `22:43.25` (user `3283.90s`, sys `30.83s`, `243%` CPU, max RSS `1463000` KB). Key certified enclosures are:

- **Self-test:** `32 checks` passed (`[selftest] OK (32 checks)`).
- **A1–A2 constants:** `c02 = [0.29090123 +/- 1.60e-9]`, `m0 = [0.073671353 +/- 2.82e-10]`, `t(0.42) = [0.20811643 +/- 1.11e-9]` (so $t(21/50) > 1/5$), `min(-m'') = [0.0705011 +/- 5.6e-10]`, `c_m = [0.0705000 +/- 3e-11]`, `u4_bd = [0.059799 +/- 2.80e-7]`, `nu_min_98 = [0.127266 +/- 1.88e-7]`, `c_lin_70 = [0.101518 +/- 2.52e-7]`.
- **Part B:** 61 anchors certified (39 with $\mu_2^+$); 14 slabs on $[0, 130]$ certified with `sch = 34`, `tbox = 5693` (across 52 boxes), `odd = 348`, `outer = 427` bisection leaves; outer regime $B \ge 130$, $t \ge 1/5$ certified with `even = 56`, `odd = 16` leaves.
- **A4 static constants:** `C_U0 = [0.318310 +/- 4.48e-7]`, `C_U_l2 = [0.389836 +/- 2.61e-7]`, `dp_12 = [-0.0243890 +/- 1.74e-8]`, `C_p1_90 = [0.122726 +/- 4.17e-7]`, `C_p2_90 = [2.72270 +/- 4.13e-6]`, `nm_16 = [0.0833543 +/- 4.41e-8]`, `kappa_eff = [0.0475879 +/- 7.30e-9]`, `nu_c(10^9) = [1.06043 +/- 1.38e-6]` (so $\nu_c(10^9) > 21/20 = 1.05$).
- **A4 (67 slabs, all strictly below `c_m = 0.0705`):** tightest slab in each mode, plus the unbounded tail slab:

| Mode | Slabs | Representative slab | `tot/B` | Key auxiliary values |
| :--- | :---: | :--- | :--- | :--- |
| M1 | 20 | $B \in [130, 134]$ ($K=144$, $K_1=1200$, tightest) | `[0.0692982 +/- 9.61e-9]` | `CI/B=[0.044365 +/- 1.98e-7]`, `CD=[3.2413 +/- 8.46e-6]`, `res=[0.01154 +/- 4.70e-6]`, `mc=[0.5526 +/- 2.82e-5]`, `eq=[0.04423 +/- 1.85e-6]` |
| M2 | 32 | $B \in [2640, 2760]$ ($\eta = 0$, tightest) | `[0.0687719 +/- 2.49e-9]` | `CI/B=[0.068247 +/- 4.72e-7]`, `CD=[1.3870 +/- 2.63e-5]`, `mc=[0.7246 +/- 4.22e-5]`, `q=[2.455 +/- 8.51e-5]` |
| M3a | 8 | $B \in [2\cdot 10^6, 3\cdot 10^6]$ ($m_K = 1/2$, tightest) | `[0.0655616 +/- 5.37e-9]` | `lead=[0.065009 +/- 4.72e-8]`, `sub=[0.0005521 +/- 2.22e-8]`, `Mhh=[0.4682 +/- 4.04e-6]`, `Mhl=[0.5151 +/- 3.45e-6]` |
| M3b | 7 | $\nu_c \in [21/20, 6/5]$ ($m_K = 5/4$, tightest) | `[0.0606123 +/- 3.66e-9]` | `lead=[0.060610 +/- 3.86e-7]`, `sub=[1.910e-6 +/- 1.90e-11]`, `Mhh=[0.4158 +/- 2.87e-5]`, `Mhl=[0.8258 +/- 5.15e-6]` |
| M3b (tail) | (incl.) | $\nu_c \in [4, \infty)$ ($m_K = 5/4$, unbounded) | `[0.0341160 +/- 2.73e-8]` | `lead=[0.034116 +/- 2.73e-8]`, `sub=[5.045e-33 +/- 1.80e-37]`, `Mhh=[0.3904 +/- 1.67e-5]`, `Mhl=[0.7930 +/- 6.67e-6]` |

- **A5:** 11 geometries, 32 $\delta$-bands, 23 $B$-slabs; `odd = 736`, `even = 652`, `fails = 0`; `max_odd = [0.128842 +/- 1.99e-7]` (maximum of `lhs_od / gain_od`, strictly below $1$); `min_gain_over_lhs = [1.01069 +/- 4.08e-6]` (strictly above $1$), attained at $\delta \in [4/25, 33/200]$, $B \in [130, 132]$ (`lhs = [1.25106 +/- 4.47e-6]`, `gain = [1.26443 +/- 3.26e-6]`, `Z = [1.0311 +/- 1.28e-5]`, `W = [1.1562 +/- 3.05e-5]`).

### 9.3. Proof of Theorem 1.1

Let $a > 0$ with $a \neq 1$ and let $B \in \mathbb{R}$. By Lemma 1.2(1), replacing $B$ by $\lvert B \rvert$ and $a$ by $\max(a, 1/a) = e^t$, we may assume $B \ge 0$ and $t > 0$. By Lemma 1.2(2), it suffices to show $\lambda_1^+(t, B) > E(1, B)$ and $\lambda_1^-(t, B) > E(1, B)$.

1. *Case $0 \le B \le 130$, $t > 0$:* The 14 contiguous Part B slabs cover $[0, 130]$; Sections 3.1–3.5 and the certified `[B2]` and `[B3-B4]` checks give $\lambda_1^\pm(t, B) > E(1, B)$ for all $t > 0$.
2. *Case $B \ge 130$, $t \ge 1/5$:* Section 3.6 and the certified `[B-outer]` check give $\lambda_1^\pm(t, B) > E(1, B)$.
3. *Case $B \ge 130$, $0 < t < 1/5$:* Since $\delta \mapsto t(\delta)$ is continuous and strictly increasing on $[0, 21/50]$ with $t(0) = 0$ and certified $t(21/50) > 0.2081 > 1/5$ (Section 4.1 and `[A1-A2]`), there is a unique $\delta \in (0, 21/50)$ such that $t(\delta) = t$.
   - *Odd sector:* Section 8 and `[A5]` (736 cells covering $[0, 21/50] \times [130, \infty)$) give $\mu_1^-(t, B) > \mu_0(B)$.
   - *Even sector, $0 < \delta \le \delta_0(B)$:* The contiguous slabs of Modes 1, 2, and 3a cover $[130, 2640]$, $[2640, 10^6]$, and $[10^6, 10^9]$, respectively. For $B \ge 10^9$, strict monotonicity of $\nu_c$ (Section 6.3) and `[A4-static]` give $\nu_c(B) \ge \nu_c(10^9) > 21/20$, so $B$ lies in one of the 7 contiguous Mode 3b slabs covering $[21/20, \infty)$. In every case, Section 7 and `[A4]` give $\mu_1^+(t, B) > \mu_0(B)$.
   - *Even sector, $\delta_0(B) < \delta < 21/50$:* Section 8 and `[A5]` (652 cells covering all $(B, \delta) \in [130, \infty) \times [0, 21/50]$ with $\delta > \delta_0(B)$) give $\mu_1^+(t, B) > \mu_0(B)$.

   Using $\mu_0(B) \ge \mu(0, B)$ from (10) and adding $B$ yields $\lambda_1^\pm(t, B) = B + \mu_1^\pm(t, B) > B + \mu(0, B) = E(1, B)$.

Hence $E(a, B) > E(1, B)$ in all cases, proving (2) and showing that $E(a, B) \ge E(1, B)$ holds for all $a > 0$ and $B \in \mathbb{R}$ with equality if and only if $a = 1$. $\square$

---

## 10. Relation to earlier work and references

The conjecture proved in Theorem 1.1 was formulated by Krejčiřík [1, Conjecture 1, Eq. (6)] (see also [1, Remark 1] for the analogous fixed-perimeter conjecture). Using the rescaled symmetric-gauge formulation [1, Eqs. (9)–(10)], [1] proved the conjecture for weak magnetic fields $\lvert B \rvert \le C$ with $C$ independent of $a$ [1, Theorem 1], reduced Conjecture 1 to a symmetry property of a non-convex optimization problem [1, Theorem 2], established local optimality of the square at $a = 1$ for weak fields [1, Lemma 2, Eqs. (17)–(19); Theorem 3, Eq. (24)], and gave the explicit upper bound $\pi^2(a^{-2} + a^2) + c \frac{a^2}{1 + a^4} B^2$ with $c = \frac{1}{12} - \frac{1}{2\pi^2}$ [1, Proposition 1, Eqs. (26)–(27)] together with the diamagnetic lower bound $\pi^2(a^{-2} + a^2)$ [1, Proposition 2, Eq. (30)].

In the strong-field regime, Lotoreichik and Morin [2] studied two-dimensional Dirichlet magnetic shape optimization via the torsion function and the torsion-gauge factorization [2, Eqs. (3.1)–(3.2), Lemmas 7–8]. For unit-area rectangles they proved the quantitative maximal-torsion inequality $m(0) - m(\log a) \ge \frac{(a^2 - 1)^2}{24(1 + a^4)}$ [2, Theorem 5] and a strong-field comparison showing that any minimizing rectangle converges to the square as $B \to \infty$, without establishing exact optimality of the square uniformly near $a = 1$ or an explicit field threshold [2, Theorem 2]. Our Section 2 gives a self-contained proof of the torsion-gauge reduction and the basic $Z_0$ and $\mu_0$ estimates; the main new step for large fields is making the comparison fully quantitative and uniform down to $B = 130$ and simultaneously all the way to $\delta \to 0^+$ and $B \to \infty$ via the Schwarz–Christoffel pullback, the square's dual holomorphic equation on $\mathbb{D}$, and the three-mode certification of $q_0$ (polynomial residual with angular integration by parts, Pólya-kernel/single-crossing bounds, and Szegő/Minkowski–Parseval bounds). In the related relativistic setting, Krejčiřík, Lotoreichik, and Sannipoli [3, §1, Theorem 1.1, Eq. (1.3), §2.2] (unrefereed preprint) proved that for every mass $m \ge 0$, the square uniquely minimizes the lowest positive Dirac eigenvalue among rectangles of fixed area (and of fixed perimeter), and noted [1] (their ref. `[12]`).

On the Physics Commons tracker, issue `#2388` [4] (proposed by X. Zhang and Z. Cui) states PC-90239 and mentions partial bounds for $\lvert B \rvert \le 26$ (with $E(a, B) - E(1, B) \ge (a - a^{-1})^2 / 2$) and non-explicit large $\lvert B \rvert$. Two earlier closed submissions (both labeled `type:solution`, `no-checker`, `accepted`) report partial results: issue `#2663` [5] reports verification for $\lvert B \rvert \le 40$, the strong-field asymptotic $\lambda_k(t, B) - B \sim C_k(t) B^{k+1} e^{-2B m_t}$, and enclosures $1.589945 < D_* < 1.589947$ and $5.841700 < w_* < 5.841701$ without an explicit large-field onset; issue `#2927` [6] reports strong-field ordering of $F_B(t) = (\lambda_1(t, B) - B)/\cosh(2t)$ and a strip transition, likewise without an explicit onset. Only the issue texts of [4]–[6] were read; none of their linked external repositories were opened, and our proof is entirely independent of those partial claims, closing the entire parameter space $(a, B) \in (0, \infty) \times \mathbb{R}$ with strict inequality for $a \neq 1$.

### References

1. D. Krejčiřík, *Is the optimal magnetic rectangle a square?*, `arXiv:2508.16152v1` [math.SP], 22 Aug 2025 (manuscript dated 19 Aug 2025). Published in *J. Geom. Anal.* 36 (2026), 116, DOI `10.1007/s12220-026-02356-6` (journal volume/article metadata *J. Geom. Anal.* 36 (2026), 116 from [3, ref. 12] and [4], DOI from [4]; the preprint `2508.16152v1` was opened).
2. V. Lotoreichik and L. Morin, *On shape optimization with large magnetic fields in two dimensions*, `arXiv:2509.08412v1` [math.SP], 10 Sep 2025 (preprint opened; [4] lists DOI `10.1007/s12220-026-02363-7`, 2026, not separately opened).
3. D. Krejčiřík, V. Lotoreichik, and R. Sannipoli, *The square is the optimal Dirac rectangle*, `arXiv:2612.22194v1` [math.SP], 14 Dec 2026 (unrefereed preprint).
4. X. Zhang and Z. Cui, Physics Commons issue `#2388` (PC-90239), `https://github.com/OpenRSI-Foundation/physics-commons/issues/2388`, 17 Dec 2026 (issue text only; linked repository not opened).
5. Physics Commons issue `#2663` (PC-90239 partial submission, closed), `https://github.com/OpenRSI-Foundation/physics-commons/issues/2663`, 18 Dec 2026 (issue text only; linked repository not opened).
6. Physics Commons issue `#2927` (PC-90239 partial submission, closed), `https://github.com/OpenRSI-Foundation/physics-commons/issues/2927`, 18 Dec 2026 (issue text only; linked repository not opened).
