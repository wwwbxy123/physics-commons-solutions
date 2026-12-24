# A Single Unimodal Transverse Instability Threshold for the Axial Pulse in the Exponential Square Lattice (PC-90357)

## 1. Statement and Overview

Consider the scalar exponential lattice on $(n, m) \in \mathbb{Z}^2$,
$$
\partial_t^2 u_{n,m} = (\Delta_n + \Delta_m) e^{u_{n,m}}, \qquad
(\Delta_n f)_{n,m} = f_{n+1,m} - 2 f_{n,m} + f_{n-1,m}, \tag{1.1}
$$
with $\Delta_m$ defined analogously. For each $\kappa > 0$, set $s = \sinh\kappa$, $C = \cosh\kappa$, $b = s^{-2}$, and $\tau = s t$. The axial line pulse is
$$
u_{n,m}(t) = \log\!\left(1 + s^2 \operatorname{sech}^2(\tau - \kappa n)\right). \tag{1.2}
$$
For a transverse wavenumber $q \in (0, \pi]$, set $\ell = 4\sin^2(q/2) \in (0, 4]$ (a bijection from $(0, \pi]$ onto $(0, 4]$), $d = 2 + \ell$, and $a_n(\tau) = b + \operatorname{sech}^2(\tau - \kappa n)$. The linearized equation for a perturbation $e^{iqm} w_n(\tau)$, with prime denoting $\partial_\tau$, is
$$
w_n'' = a_{n-1}(\tau) w_{n-1} - d\, a_n(\tau) w_n + a_{n+1}(\tau) w_{n+1}. \tag{1.3}
$$
Let $(Lx)_n = x_{n+1}$ denote the left shift, and let $U_{\kappa,\ell}(\tau_1, \tau_0)$ denote the evolution operator of (1.3) on pairs $x_n = (w_n, w_n')$ from $\tau_0$ to $\tau_1$. The relative Floquet map on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$ is
$$
M_{\kappa,\ell} = L\, U_{\kappa,\ell}(\kappa/2, -\kappa/2). \tag{1.4}
$$
Following the problem statement, *growth* occurs at $(\kappa, \ell)$ if $M_{\kappa,\ell}$ has an eigenvalue $\mu \in \mathbb{C}$ with $|\mu| > 1$ on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$.

**Theorem 1.1.** *There exists a real-analytic function $K : (0, 4) \to (25/2, \infty)$ and a unique $\ell_* \in (0, 4)$ such that:*

1. *$\lim_{\ell \to 0^+} K(\ell) = \lim_{\ell \to 4^-} K(\ell) = +\infty$.*
2. *$K'(\ell) < 0$ on $(0, \ell_*)$, $K'(\ell_*) = 0$, $K'(\ell) > 0$ on $(\ell_*, 4)$, and $K''(\ell) > 0$ on $[3/2, 5/2]$. In particular, $K$ is strictly decreasing on $(0, \ell_*]$ and strictly increasing on $[\ell_*, 4)$.*
3. *The unique minimum satisfies*
   $$
   \ell_* \in (1.99855,\, 1.99857), \qquad K(\ell_*) \in (12.910387,\, 12.910394). \tag{1.5}
   $$
4. *For every $\kappa > 0$ and $\ell \in (0, 4]$, $M_{\kappa,\ell}$ has an eigenvalue $\mu$ with $|\mu| > 1$ on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$ if and only if $0 < \ell < 4$ and $\kappa > K(\ell)$. In particular, there is no growth at $\ell = 4$ for any $\kappa > 0$, and no growth at $\kappa = K(\ell)$ for any $\ell \in (0, 4)$.*
5. *Whenever $0 < \ell < 4$ and $\kappa > K(\ell)$, $M_{\kappa,\ell}$ has a unique eigenvalue $\mu$ in $\{|\mu| > 1\}$; it is real, satisfies $\mu < -1$, and is algebraically simple on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$.*

*In addition, at $\ell = 2$ we have $K(2) \in (12.910, 12.911)$, so there is no growth at $\kappa = 12.910$ and growth at $\kappa = 12.911$ and $\kappa = 13$.*

The proof is a self-contained computer-assisted proof splitting $\kappa \in (0, \infty)$ into three regimes:

- **Regime I ($\kappa \in (0, 10]$):** We exclude all unit-circle eigenvalues of the exponentially weighted map $M_{\kappa,\ell}$ on $X_{2, e^{\alpha\kappa}}$ across five weight domains ($\alpha \in \{1, 3/4, 1/2, 5/16, 1/4\}$, partitioned into six corner slabs and eight outer slabs) and conclude by Riesz continuation from the anchor $(1/8, 4)$ (and exterior equivalence across slab boundaries) that there is no growth on $(0, 10] \times (0, 4]$. Small-$\kappa$ outer regions are eliminated by a scalar symbol bound $|m| < 1$ (Stage [2a] and Part A0); the singular corner near $(\lambda, \ell) = (0, 0)$ is eliminated by a self-contained dual-pairing splitting identity combined with a Grushin parabolic-ray Cauchy bound (Part A1); the remaining compact regions are eliminated by an adaptive 3D Birman–Schwinger scan in an explicit Legendre-derived orthonormal basis of $L^2(\mathbb{R})$ with first-order linearized operator-norm certificates (Part A2).
- **Regime II ($\kappa \in [10, 26]$):** With fixed spatial weight $r = 16$ on $X_{\infty, r}$, a certified five-block supersolution bounds the difference between the full $2 \times 2$ Schur determinant $f(z, \ell, \kappa)$ and the three-site truncation $f_3(z, \ell, \kappa)$ on complex $(\kappa, \ell)$-polydisks (Stage [2b]). A validated second-order $(\kappa, \ell)$-jet ODE integrator encloses $f_3$ on $[10, 26] \times [0, 4]$ and at refined bracket points near $(\ell_*, K(\ell_*))$ and $\ell = 2$ (Part B), and Stage [5] combines these with the one-site scattering determinant $f_1$ to exclude all unit-circle zeros except at $z = -1$, prove $F = f(-1) > 0$ on $[10, 25/2]$, and certify the signs of $F_\kappa$, $F_\ell$, $K''$, and $f_z(-1)$ at every zero of $F$.
- **Regime III ($\kappa \in [26, \infty)$):** The same five-block supersolution with a monotone scaling bound in $\kappa$ compares $f$ directly with $f_1$ for all $\kappa \ge 26$, and certified `arb` enclosures of $f_1$ close all remaining inequalities uniformly in $\kappa \ge 26$ (Stage [2c]).

All numerical assertions are reproduced from scratch (with no external certificate file) by `verify.py`, which audits `iv.hpp` and `verify_core.cpp`, runs exact `Fraction` and `python-flint` `arb`/`acb` checks, builds the basis table, compiles and runs `verify_core.cpp` under permanent IEEE-754 `FE_UPWARD` directed rounding, and audits the resulting box partitions.

**Lemma 1.2 (Pulse, linearization, and conjugacy).** *For every $\kappa > 0$, (1.2) solves (1.1), its linearization along $e^{iqm} w_n(\tau)$ is (1.3), and for any $\tau_0, \tau_1 \in \mathbb{R}$ the relative map $M^{(\tau_1)} = L U_{\kappa,\ell}(\tau_1 + \kappa, \tau_1)$ is conjugate to $M^{(\tau_0)}$ via $U_{\kappa,\ell}(\tau_1, \tau_0)$ on every weighted space $X_{2,r}$ and $X_{\infty,r}$ ($r \ge 1$) defined in Section 2. Passing to physical-time coordinates $(w_n, \dot w_n) = (w_n, s w_n')$ with period $T = \kappa/s$ is a bounded diagonal similarity.*

*Proof.* Set $f_n(t) = \log\cosh(\tau - \kappa n)$ and $x = \tau - \kappa n$. By the hyperbolic addition formula,
$$
\cosh(x + \kappa)\cosh(x - \kappa) = \cosh^2 x \cosh^2\kappa - \sinh^2 x \sinh^2\kappa
= \cosh^2 x + \sinh^2\kappa = \cosh^2 x\,(1 + s^2 \operatorname{sech}^2 x).
$$
Taking logarithms gives $u_{n,m}(t) = (\Delta_n f)_n(t)$, while $\partial_t^2 f_n = s^2 \operatorname{sech}^2 x = e^{u_{n,m}} - 1$. Since $u_{n,m}$ is independent of $m$ and $\Delta_n(1) = 0$, $\partial_t^2 u_{n,m} = \Delta_n \partial_t^2 f_n = \Delta_n e^{u_{n,m}} = (\Delta_n + \Delta_m) e^{u_{n,m}}$. Substituting $u_{n,m} + \varepsilon e^{iqm} w_n(st)$, differentiating at $\varepsilon = 0$, using $e^{u_{n,m}} = s^2 a_n(\tau)$ and $\Delta_m(e^{iqm}) = (2\cos q - 2)e^{iqm} = -\ell e^{iqm}$, and dividing by $s^2 > 0$ yields (1.3).

On each $X_{2,r}$ or $X_{\infty,r}$ ($r \ge 1$), the shifts $L$ and $L^{-1}$ have norms $r^{-1}$ and $r$, and $0 < a_n(\tau) \le b + 1$ with $\tau \mapsto a(\tau)$ norm-continuous in $\ell^\infty(\mathbb{Z})$ (since $|(\operatorname{sech}^2)'| \le 1$). Thus (1.3) is a bounded non-autonomous linear ODE whose propagator $U_{\kappa,\ell}(\tau_1, \tau_0)$ is boundedly invertible with inverse $U_{\kappa,\ell}(\tau_0, \tau_1)$. Because $a_{n+1}(\tau + \kappa) = a_n(\tau)$, if $x(\tau)$ solves (1.3) then $\tilde x(\tau) = L x(\tau + \kappa)$ also solves (1.3), so $L U_{\kappa,\ell}(\tau_1 + \kappa, \tau_0 + \kappa) = U_{\kappa,\ell}(\tau_1, \tau_0) L$ by uniqueness. Hence
$$
M^{(\tau_1)} = L U_{\kappa,\ell}(\tau_1 + \kappa, \tau_0 + \kappa) U_{\kappa,\ell}(\tau_0 + \kappa, \tau_0) U_{\kappa,\ell}(\tau_0, \tau_1)
= U_{\kappa,\ell}(\tau_1, \tau_0) M^{(\tau_0)} U_{\kappa,\ell}(\tau_1, \tau_0)^{-1}.
$$
Finally, multiplying the second component of every site by $s > 0$ conjugates $M^{(\tau_0)}$ to the physical-time relative map over $[t_0, t_0 + T]$ with $t_0 = \tau_0/s$ and $T = \kappa/s$. $\square$

---

## 2. Weighted Spaces, Exterior Equivalence, and Riesz Continuation

For $r \ge 1$, define the Banach spaces
$$
X_{2,r} = \left\{x = (x_n)_{n\in\mathbb{Z}} : \|x\|_{2,r}^2 = \sum_{n\in\mathbb{Z}} r^{2n} |x_n|_2^2 < \infty\right\}, \qquad
X_{\infty,r} = \left\{x : \|x\|_{\infty,r} = \sup_{n\in\mathbb{Z}} r^n |x_n|_\infty < \infty\right\},
$$
where $x_n = (w_n, v_n) \in \mathbb{C}^2$, $|x_n|_2^2 = |w_n|^2 + |v_n|^2$, and $|x_n|_\infty = \max(|w_n|, |v_n|)$. Note $X_{2,1} = \ell^2(\mathbb{Z}; \mathbb{C}^2)$. Let $(W_r x)_n = r^n x_n$ be the isometric isomorphism onto $\ell^2(\mathbb{Z}; \mathbb{C}^2)$ (or $\ell^\infty(\mathbb{Z}; \mathbb{C}^2)$), and write $M_r = W_r M_{\kappa,\ell} W_r^{-1}$. Let $U^0_{\kappa,\ell}$ and $M^0_{\kappa,\ell} = L U^0_{\kappa,\ell}(\kappa/2, -\kappa/2)$ denote the constant-coefficient background evolution and relative map obtained by replacing $a_n(\tau)$ with $b = s^{-2}$, and set $M_r^0 = W_r M^0_{\kappa,\ell} W_r^{-1}$.

**Lemma 2.1 (Background spectral radius).** *Let $\kappa > 0$ and $\ell \ge 0$. On $X_{2,1}$, $\rho(M^0_{\kappa,\ell}) \le 1$. For every $\alpha \in (0, 2)$ and $r = e^{\alpha\kappa}$, on $X_{2,r}$ we have*
$$
\rho(M^0_{\kappa,\ell}|_{X_{2,r}}) \le \exp\!\left(-\kappa\left(\alpha - \frac{2\sinh(\alpha\kappa/2)}{\sinh\kappa}\right)\right) < 1. \tag{2.1}
$$

*Proof.* Set $\alpha \in [0, 2)$ and $r = e^{\alpha\kappa}$. For $y \in \ell^2(\mathbb{Z}; \mathbb{C}^2)$, $(W_r L W_r^{-1} y)_n = r^{-1} y_{n+1}$ and $(W_r (\Delta_n - \ell) W_r^{-1} y)_n = r^{-1} y_{n+1} - (2 + \ell) y_n + r y_{n-1}$. Under the unitary Fourier transform $\hat y(\theta) = \sum_{n\in\mathbb{Z}} y_n e^{-in\theta}$ on $L^2([-\pi, \pi], d\theta/(2\pi))$, the symbol of $W_r(\Delta_n - \ell)W_r^{-1}$ is
$$
q(\theta) = e^{-\alpha\kappa + i\theta} + e^{\alpha\kappa - i\theta} - 2 - \ell = 4\sinh^2\!\left(\frac{-\alpha\kappa + i\theta}{2}\right) - \ell.
$$
For any $z \in \mathbb{C}$ and any $\zeta$ with $\zeta^2 = z$, $2(\operatorname{Re}\zeta)^2 = \sqrt{(\operatorname{Re} z)^2 + (\operatorname{Im} z)^2} + \operatorname{Re} z$, which is nondecreasing in $\operatorname{Re} z$. Since $\ell \ge 0$, comparing $q(\theta)$ with $q_0(\theta) = 4\sinh^2((-\alpha\kappa + i\theta)/2)$ shows that any $\zeta$ with $\zeta^2 = q(\theta)$ satisfies
$$
|\operatorname{Re}\zeta| \le \left|\operatorname{Re}\!\left(2\sinh\!\left(\frac{-\alpha\kappa + i\theta}{2}\right)\right)\right|
= 2\sinh(\alpha\kappa/2)\,|\cos(\theta/2)| \le 2\sinh(\alpha\kappa/2).
$$
Setting $\omega(\theta) = \zeta/s$ and $\gamma_0 = 2\sinh(\alpha\kappa/2)/s$, we have $|\operatorname{Re}\omega(\theta)| \le \gamma_0$ and $|\omega(\theta)| \le \omega_{\max} := s^{-1}\sqrt{2\cosh(\alpha\kappa) + 2 + \ell}$. Because $M_r^0$ is autonomous, for every integer $j \ge 0$ the Fourier multiplier of $(M_r^0)^j$ is
$$
e^{j(-\alpha\kappa + i\theta)}
\begin{pmatrix}
\cosh(j\kappa\omega) & j\kappa\,\operatorname{sinhc}(j\kappa\omega) \\
\omega\sinh(j\kappa\omega) & \cosh(j\kappa\omega)
\end{pmatrix}, \qquad
\operatorname{sinhc}(z) = \frac{1}{2}\int_{-1}^1 e^{zt}\,dt,
$$
which is even and entire in $\omega$ (including $\omega = 0$). Using $|\cosh z|, |\sinh z|, |\operatorname{sinhc} z| \le e^{|\operatorname{Re} z|}$, the Frobenius norm of this $2 \times 2$ matrix is at most $C_{\kappa,\ell}(1 + j) e^{-j\kappa(\alpha - \gamma_0)}$ uniformly in $\theta$. Taking $j$-th roots and letting $j \to \infty$ gives $\rho(M_r^0) \le e^{-\kappa(\alpha - \gamma_0)}$. For $\alpha = 0$ this is $1$. For $\alpha \in (0, 2)$, $\operatorname{sinhc}(u) = \sum_{m=0}^\infty u^{2m}/(2m+1)!$ is strictly increasing on $(0, \infty)$ and $0 < \alpha\kappa/2 < \kappa$, so $\operatorname{sinhc}(\alpha\kappa/2) < \operatorname{sinhc}(\kappa)$, i.e., $\gamma_0 < \alpha$. $\square$

**Lemma 2.2 (Compactness and exterior spectral equivalence).** *Let $\kappa > 0$, $\ell \in [0, 4]$, and $1 < r < e^{2\kappa}$.*

1. *The operator $K_M = M_{\kappa,\ell} - M^0_{\kappa,\ell}$ is compact on each of $X_{2,1}$, $X_{2,r}$, and $X_{\infty,r}$, and maps each of these three spaces boundedly into $X_{2,1} \cap X_{2,r} \cap X_{\infty,r}$.*
2. *On any space $X \in \{X_{2,1}, X_{2,r}, X_{\infty,r}\}$, the set $\sigma(M_{\kappa,\ell}|_X) \cap \{|\mu| > \rho(M^0_{\kappa,\ell}|_X)\}$ consists solely of isolated eigenvalues of finite algebraic multiplicity, with algebraic multiplicity equal to $\dim \bigcup_{m \ge 1} \ker((\mu - M_{\kappa,\ell}|_X)^m)$.*
3. *Let $X, Y \in \{X_{2,1}, X_{2,r}, X_{\infty,r}\}$ satisfy $\rho(M^0_{\kappa,\ell}|_X) \le 1$ and $\rho(M^0_{\kappa,\ell}|_Y) \le 1$. Then for every $|\mu| > 1$ and every integer $m \ge 1$, $\ker((\mu - M_{\kappa,\ell}|_X)^m) = \ker((\mu - M_{\kappa,\ell}|_Y)^m)$. In particular, $M_{\kappa,\ell}$ has the same eigenvalues in $\{|\mu| > 1\}$, with the same geometric and algebraic multiplicities, on $X$ and on $Y$.*

*Proof.* Put $h_n(\tau) = \operatorname{sech}^2(\tau - \kappa n)$ and $(B_V(\tau)(w, v))_n = (0, (\Delta_n - \ell)(h(\tau) w)_n)$. For $\tau \in [-\kappa/2, \kappa/2]$, $|\tau - \kappa n| \ge \kappa|n| - \kappa/2$, so $0 < h_n(\tau) \le 4 e^{\kappa} e^{-2\kappa|n|}$. Setting $q = r e^{-2\kappa} \in (0, 1)$, we have $\max(1, r^n, r^{-n}) h_n(\tau) \le 4 e^\kappa q^{|n|}$ for all $n \in \mathbb{Z}$ (since $r > 1$ gives $r^{\pm n} \le r^{|n|}$). Because $\sum_{n\in\mathbb{Z}} q^{2|n|} < \infty$, for any $X, Y \in \{X_{2,1}, X_{2,r}, X_{\infty,r}\}$ and any $x \in X$ (noting $|w_n| \le \|x\|_X$ if $X = X_{2,1}$ and $|w_n| \le r^{-n}\|x\|_X$ otherwise), the diagonal multiplication $H(\tau) : w \mapsto h(\tau) w$ maps $X$ into $Y$ with tail norm (for $|n| > N$) bounded by $4 e^\kappa (\sum_{|n|>N} q^{2|n|})^{1/2} \to 0$ uniformly in $\tau \in [-\kappa/2, \kappa/2]$.

For any $X, Y$ among the three spaces, $X \cap Y$ with norm $\|\cdot\|_X + \|\cdot\|_Y$ is a Banach space on which both (1.3) and the background ODE have bounded norm-continuous generators, so $U_{\kappa,\ell}$ and $U^0_{\kappa,\ell}$ agree on $X \cap Y$ by uniqueness. By Duhamel's formula,
$$
K_M x = L \int_{-\kappa/2}^{\kappa/2} U^0_{\kappa,\ell}(\kappa/2, \tau)\, B_V(\tau)\, U_{\kappa,\ell}(\tau, -\kappa/2) x\, d\tau.
$$
Since $U_{\kappa,\ell}$ is uniformly bounded on $X$, $B_V(\tau) : X \to Y$ is uniformly bounded and continuous, and $L, U^0_{\kappa,\ell}$ are uniformly bounded on $Y$, $K_M$ maps $X$ boundedly into $Y$. Moreover, truncating $h_n(\tau)$ to $|n| \le N$ and approximating the norm-continuous Bochner integral by Riemann sums yields finite-rank operators converging to $K_M$ in operator norm on $X$, so $K_M$ is compact on $X$. This proves (1).

For (2), on the connected open set $\Omega = \{|\mu| > \rho(M^0_{\kappa,\ell}|_X)\}$, write $\mu - M_{\kappa,\ell} = (\mu - M^0_{\kappa,\ell})(I - T(\mu))$ where $T(\mu) = (\mu - M^0_{\kappa,\ell})^{-1} K_M$ is holomorphic and compact-valued, and $\|T(\mu)\| \to 0$ as $|\mu| \to \infty$ so $I - T(\mu)$ is invertible for large $|\mu|$. By the analytic Fredholm theorem (and Riesz–Schauder theory for compact perturbations, since $\mu - M_{\kappa,\ell}$ is Fredholm of index $0$ on $\Omega$), $\sigma(M_{\kappa,\ell}|_X) \cap \Omega$ consists of isolated poles of the resolvent of finite rank; at each such $\mu$, the Riesz spectral subspace has finite dimension and equals $\bigcup_{m \ge 1} \ker((\mu - M_{\kappa,\ell}|_X)^m)$.

For (3), fix $|\mu| > 1$ and argue by induction on $m \ge 0$, the case $m = 0$ being $\{0\} = \{0\}$. Suppose $x \in X$ satisfies $(\mu - M_{\kappa,\ell}) x = y \in \ker((\mu - M_{\kappa,\ell}|_X)^{m-1})$. By the induction hypothesis, $y \in X \cap Y$, and by (1), $K_M x \in X \cap Y$. Thus $(\mu - M^0_{\kappa,\ell}) x = z := K_M x + y \in X \cap Y$. Since $|\mu| > \max(\rho(M^0|_X), \rho(M^0|_Y))$, the Neumann series $\sum_{j=0}^\infty \mu^{-j-1} (M^0_{\kappa,\ell})^j z$ converges in $X$ (to $x$) and in $Y$ (to some $\tilde x \in Y$). Because $(M^0_{\kappa,\ell})^j z$ is the same sequence in both spaces and coordinate evaluations are continuous on $X$ and $Y$, $x = \tilde x \in X \cap Y$. By consistency of $M_{\kappa,\ell}$ on $X \cap Y$, $(\mu - M_{\kappa,\ell}|_Y)^m x = 0$. Reversing $X$ and $Y$ completes the induction. $\square$

**Lemma 2.3 (Riesz continuation).** *Fix $\alpha \in (0, 2)$ and let $\Omega \subset (0, \infty) \times [0, 4]$ be connected. Suppose that for every $(\kappa, \ell) \in \Omega$, $M_{\kappa,\ell}|_{X_{2, e^{\alpha\kappa}}}$ has no eigenvalue on $\{|\mu| = 1\}$, and that at some $(\kappa_0, \ell_0) \in \Omega$ it has no eigenvalue in $\{|\mu| > 1\}$. Then for every $(\kappa, \ell) \in \Omega$, $M_{\kappa,\ell}$ has no eigenvalue in $\{|\mu| > 1\}$ on $X_{2, e^{\alpha\kappa}}$ (and hence none on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$).*

*Proof.* Consider the conjugated family $T(\kappa, \ell) = W_{e^{\alpha\kappa}} M_{\kappa,\ell} W_{e^{\alpha\kappa}}^{-1}$ on the fixed Hilbert space $\ell^2(\mathbb{Z}; \mathbb{C}^2)$. Rescaling $\tau = \kappa u$ for $u \in [-1/2, 1/2]$, the conjugated ODE is $\partial_u y = G_{\kappa,\ell}(u) y$ with
$$
G_{\kappa,\ell}(u)(w, v) = \kappa\bigl(v,\; e^{-\alpha\kappa} L(a w) - (2 + \ell) a w + e^{\alpha\kappa} L^{-1}(a w)\bigr), \qquad
a_n = \operatorname{csch}^2\kappa + \operatorname{sech}^2(\kappa(u - n)).
$$
As $\kappa' \to \kappa > 0$, for $\kappa'$ near $\kappa$ (say $\kappa' \ge \kappa/2$) we have $\operatorname{sech}^2(\kappa'(u - n)) \le 4 e^{-\kappa(|n| - 1/2)}$ for $|n| > N$, while finitely many indices $|n| \le N$ are uniformly continuous in $(\kappa', u)$; hence $\sup_{u \in [-1/2, 1/2]} \|G_{\kappa',\ell'}(u) - G_{\kappa,\ell}(u)\| \to 0$ as $(\kappa', \ell') \to (\kappa, \ell)$. By Duhamel's formula and Grönwall's inequality, $(\kappa, \ell) \mapsto T(\kappa, \ell)$ is operator-norm continuous on $\Omega$.

By Lemmas 2.1 and 2.2(2), $\sigma(T(\kappa, \ell)) \cap \{|\mu| = 1\} = \emptyset$ for all $(\kappa, \ell) \in \Omega$. Therefore the exterior Riesz projection
$$
P_{\mathrm{ext}}(\kappa, \ell) = I - \frac{1}{2\pi i} \oint_{|\mu| = 1} (\mu I - T(\kappa, \ell))^{-1}\, d\mu
$$
is well-defined and operator-norm continuous on $\Omega$, and $P_{\mathrm{ext}}(\kappa, \ell) = 0$ if and only if $\sigma(T(\kappa, \ell)) \cap \{|\mu| > 1\} = \emptyset$. For any two bounded projections $P, Q$, if $P = 0$ and $\|Q - P\| < 1$ then $\|Q\| = \|Q^2\| \le \|Q\|^2$ forces $Q = 0$. Hence $\{(\kappa, \ell) \in \Omega : P_{\mathrm{ext}}(\kappa, \ell) = 0\}$ is both open and closed in $\Omega$. Since it contains $(\kappa_0, \ell_0)$, it equals $\Omega$. Lemma 2.2(3) transfers the conclusion to $\ell^2(\mathbb{Z}; \mathbb{C}^2)$. $\square$

---

## 3. Birman–Schwinger Reduction and the Small-$\kappa$ Scalar Bound

### 3.1. Tiling, symbols, and nonvanishing of the free denominator

Fix $\kappa > 0$ and $\alpha \in (0, 2)$. For $\lambda_\tau, \ell \in \mathbb{C}$ and $\xi \in \mathbb{R}$, set $p = -\alpha + i\xi$ and define the unscaled symbol
$$
B_{\kappa}(p) = 2\cosh(\kappa p) - 2, \qquad
N_{\mathrm{un}} = B_\kappa(p) - \ell, \qquad
D_{\mathrm{un}} = (\lambda_\tau - p)^2 - b\, N_{\mathrm{un}}, \qquad
m_{\mathrm{un}}(\xi) = \frac{N_{\mathrm{un}}}{D_{\mathrm{un}}}. \tag{3.1}
$$
For $\kappa \in (0, 1]$, introduce the scaled variables $\Lambda, \delta \in \mathbb{C}$ related to $(\lambda_\tau, \ell)$ by
$$
\lambda_\tau = \frac{\kappa^3}{s}\Lambda = \frac{\kappa^2}{\operatorname{sinhc}(\kappa)}\Lambda, \qquad
\ell = \kappa^4 \delta, \tag{3.2}
$$
together with the entire functions
$$
\operatorname{sinhc}(\kappa) = \sum_{j=0}^\infty \frac{\kappa^{2j}}{(2j+1)!}, \qquad
\sigma_2(\kappa) = \frac{\sinh^2\kappa - \kappa^2}{\kappa^4} = \sum_{j=2}^\infty \frac{2^{2j-1} \kappa^{2j-4}}{(2j)!}, \qquad
\chi_4(z) = \frac{2\cosh z - 2 - z^2}{z^4} = \sum_{j=2}^\infty \frac{2 z^{2j-4}}{(2j)!}.
$$
(For $\sigma_2$, use $\sinh^2\kappa = (\cosh(2\kappa) - 1)/2 = \sum_{j=1}^\infty 2^{2j-1}\kappa^{2j}/(2j)!$.) Multiplying numerator and denominator of $m_{\mathrm{un}}$ by $s^2$ gives the direct scaled form $m_{\mathrm{sc}} = s^2(B_\kappa(p) - \kappa^4 \delta) / ((\kappa^3 \Lambda - s p)^2 - (B_\kappa(p) - \kappa^4 \delta))$, and dividing both by $\kappa^4$ gives the series form (valid also at $\kappa = 0$):
$$
N_{\mathrm{sc}} = \operatorname{sinhc}(\kappa)^2\bigl(p^2 + \kappa^2 p^4 \chi_4(\kappa p) - \kappa^2 \delta\bigr), \qquad
D_{\mathrm{sc}} = \sigma_2(\kappa) p^2 - p^4 \chi_4(\kappa p) - 2\operatorname{sinhc}(\kappa)\Lambda p + \kappa^2 \Lambda^2 + \delta, \tag{3.3}
$$
with $m_{\mathrm{sc}}(\xi) = N_{\mathrm{sc}}/D_{\mathrm{sc}} = m_{\mathrm{un}}(\xi)$ for all $\kappa > 0$. Likewise, in the unscaled variables $(\lambda_\tau, \ell)$ on $\kappa \in (0, 1]$ with $|\kappa p| \le 4$, multiplying $N_{\mathrm{un}}$ and $D_{\mathrm{un}}$ by $s^2 > 0$ cancels $\kappa^2 p^2$ without rescaling $(\lambda_\tau, \ell)$:
$$
s^2 N_{\mathrm{un}} = s^2\bigl(\kappa^2 p^2 + \kappa^4 p^4 \chi_4(\kappa p) - \ell\bigr), \qquad
s^2 D_{\mathrm{un}} = \kappa^4\bigl(\sigma_2(\kappa) p^2 - p^4 \chi_4(\kappa p)\bigr) - 2 s^2 \lambda_\tau p + s^2 \lambda_\tau^2 + \ell,
$$
which `eval_nd_un_series` uses on nondegenerate $\kappa$-intervals in slab `A2[0e]`.

Use the Fourier transform $\hat u(\xi) = \int_{\mathbb{R}} u(x) e^{-i\xi x}\,dx$, $u(x) = (2\pi)^{-1}\int_{\mathbb{R}} \hat u(\xi) e^{i\xi x}\,d\xi$. Whenever $m \in L^\infty(\mathbb{R})$, define the Birman–Schwinger operator $K$ on $L^2(\mathbb{R})$ by
$$
(K\varphi)(x) = \operatorname{sech}(x)\, \mathcal{F}^{-1}\!\bigl[m(\cdot)\,\widehat{\operatorname{sech}\cdot\varphi}(\cdot)\bigr](x). \tag{3.4}
$$

**Lemma 3.1 (Nonvanishing of $D$ and tiling).**

1. *For every $\kappa > 0$, $\alpha \in (0, 2)$, $\ell \ge 0$, $\lambda_\tau \in \mathbb{C}$ with $\operatorname{Re}\lambda_\tau \ge 0$, and $\xi \in \mathbb{R}$, we have $D_{\mathrm{un}} \ne 0$. Likewise, at $\kappa = 0$, $D_{\mathrm{sc}} \ne 0$ for all $\alpha \in (0, 2)$, $\delta \ge 0$, $\operatorname{Re}\Lambda = 0$, and $\xi \in \mathbb{R}$.*
2. *Let $\kappa > 0$, $\alpha \in (0, 2)$, $\lambda_\tau, \ell \in \mathbb{C}$, and $\mu = e^{\lambda_\tau \kappa}$. Suppose $\inf_{\xi\in\mathbb{R}} |D_{\mathrm{un}}(\xi)| > 0$. Then there is an injective linear map $\ker(M_{\kappa,\ell}|_{X_{2, e^{\alpha\kappa}}} - \mu I) \hookrightarrow \ker(I - K)$. In particular, if $I - K$ is injective (for instance if $\|K\|_{\mathrm{op}} < 1$), then $\mu$ is not an eigenvalue of $M_{\kappa,\ell}|_{X_{2, e^{\alpha\kappa}}}$.*
3. *For every $m \in L^\infty(\mathbb{R})$,*
   $$
   \|K\|_{\mathrm{op}} \le \min\!\left(\|m\|_\infty,\; \frac{\|m\|_1}{\pi},\; \sqrt{\frac{2}{3\pi}}\,\|m\|_2\right). \tag{3.5}
   $$
   *Moreover, for real $(\kappa, \ell)$, $\mu$ is an eigenvalue of $M_{\kappa,\ell}|_{X_{2, e^{\alpha\kappa}}}$ if and only if $\bar\mu$ is, so to exclude $|\mu| = 1$ it suffices to take $\lambda_\tau = i\pi u / \kappa$ with $u \in [0, 1]$.*

*Proof.* For (1), write $a = \alpha + \operatorname{Re}\lambda_\tau \ge \alpha > 0$, $y = \operatorname{Im}\lambda_\tau - \xi$, and $\theta = \kappa\xi$. Since $B_\kappa(-\alpha + i\xi) = 2\cosh(\alpha\kappa)\cos\theta - 2 - 2i\sinh(\alpha\kappa)\sin\theta$, if $\operatorname{Im} D_{\mathrm{un}} = 0$ then $2ay = -2b\sinh(\alpha\kappa)\sin\theta$, so $y = -b\sinh(\alpha\kappa)\sin\theta/a$. Then, using $\sin^2\theta = (1 - \cos\theta)(1 + \cos\theta) \le 2(1 - \cos\theta)$ and $2(\cosh(\alpha\kappa) - 1) = 4\sinh^2(\alpha\kappa/2)$,
$$
\operatorname{Re} D_{\mathrm{un}} \ge \left(a^2 - \frac{4\sinh^2(\alpha\kappa/2)}{s^2}\right) + b\ell + 2b(1 - \cos\theta)\!\left(\cosh(\alpha\kappa) - \frac{\sinh^2(\alpha\kappa)}{a^2 s^2}\right).
$$
As in Lemma 2.1, $2\sinh(\alpha\kappa/2) < \alpha s \le a s$, so the first term is strictly positive, and $\sinh^2(\alpha\kappa)/(a^2 s^2) = 4\sinh^2(\alpha\kappa/2)\cosh^2(\alpha\kappa/2)/(a^2 s^2) < \cosh^2(\alpha\kappa/2) = (\cosh(\alpha\kappa) + 1)/2 \le \cosh(\alpha\kappa)$, so the third term is nonnegative. Thus $\operatorname{Re} D_{\mathrm{un}} > 0$. At $\kappa = 0$ with $\Lambda = i\Omega$ ($\Omega \in \mathbb{R}$) and $p = -\alpha + i\xi$, $\operatorname{Im} D_{\mathrm{sc}} = \alpha\bigl(2\Omega - \xi(2 - \alpha^2 + \xi^2)/3\bigr)$; when $\operatorname{Im} D_{\mathrm{sc}} = 0$, substituting $2\Omega\xi = \xi^2(2 - \alpha^2 + \xi^2)/3$ gives
$$
\operatorname{Re} D_{\mathrm{sc}} = \frac{\alpha^2(4 - \alpha^2)}{12} + \xi^2\!\left(\frac{1}{3} + \frac{\alpha^2}{6}\right) + \frac{\xi^4}{4} + \delta > 0.
$$

For (2), by Lemma 1.2 work with $M^{(0)} = L U_{\kappa,\ell}(\kappa, 0)$. Given $x \in \ker(M^{(0)} - \mu I)$, let $(w(\tau), w'(\tau)) = U_{\kappa,\ell}(\tau, 0) x$ for $\tau \in [0, \kappa]$, and define $W : \mathbb{R} \to \mathbb{C}$ on each interval $[\kappa(n-1), \kappa n]$ by $W(\kappa n - \tau) = e^{-\lambda_\tau \tau} w_n(\tau)$. At each join $z = \kappa n$, the eigenvalue relation $w_{n+1}(\kappa) = \mu w_n(0)$, $w'_{n+1}(\kappa) = \mu w'_n(0)$ with $\mu = e^{\lambda_\tau\kappa}$ gives $e^{-\lambda_\tau\kappa} w_{n+1}(\kappa) = w_n(0)$ and $\lambda_\tau e^{-\lambda_\tau\kappa} w_{n+1}(\kappa) - e^{-\lambda_\tau\kappa} w'_{n+1}(\kappa) = \lambda_\tau w_n(0) - w'_n(0)$, so $W \in C^1(\mathbb{R})$ and is $C^2$ on each open cell, with $(\lambda_\tau - \partial_z)^2 W(\kappa n - \tau) = e^{-\lambda_\tau \tau} w_n''(\tau)$. Since $\sup_{\tau \in [0,\kappa]} \|(w(\tau), w'(\tau))\|_{2, e^{\alpha\kappa}} < \infty$ and $w''(\tau)$ is likewise uniformly bounded in the weighted $\ell^2$ norm by (1.3), and $e^{\alpha(\kappa n - \tau)} \le e^{\alpha\kappa n}$ for $\tau \in [0, \kappa]$, integrating over $\tau \in [0, \kappa]$ and summing over $n$ shows $u(z) := e^{\alpha z} W(z) \in H^2(\mathbb{R})$. Using $a_{n\pm 1}(\tau) = b + \operatorname{sech}^2(z \pm \kappa)$ (as $\operatorname{sech}^2$ is even) and (1.3), $u$ satisfies
$$
(\lambda_\tau - (\partial_z - \alpha))^2 u(z) = e^{-\alpha\kappa} g(z + \kappa) - (2 + \ell) g(z) + e^{\alpha\kappa} g(z - \kappa), \qquad g = (b + \operatorname{sech}^2) u,
$$
almost everywhere on $\mathbb{R}$. Taking the Fourier transform sends $\partial_z - \alpha$ to $p = -\alpha + i\xi$ and $e^{\mp\alpha\kappa} g(\cdot \pm \kappa)$ to $e^{\pm \kappa p}\hat g(\xi)$, yielding $D_{\mathrm{un}}(\xi)\hat u(\xi) = N_{\mathrm{un}}(\xi)\widehat{\operatorname{sech}^2 u}(\xi)$. Since $\inf_\xi |D_{\mathrm{un}}(\xi)| > 0$ and $|N_{\mathrm{un}}(\xi)| \le 2\cosh(\alpha\kappa) + 2 + |\ell|$ is bounded, $m_{\mathrm{un}} \in L^\infty(\mathbb{R})$ and $\hat u = m_{\mathrm{un}} \widehat{\operatorname{sech}^2 u}$. Setting $\varphi = \operatorname{sech}\cdot u \in L^2(\mathbb{R})$ gives $\varphi = K\varphi$. The map $x \mapsto \varphi$ is linear; if $\varphi = 0$, then $u = 0$ (as $\operatorname{sech} > 0$), so $W \equiv 0$ by continuity, hence $w_n(0) = W(\kappa n) = 0$ and $w_n'(0) = \lambda_\tau W(\kappa n) - W'(\kappa n) = 0$, i.e., $x = 0$.

For (3), $\|\operatorname{sech}\|_\infty = 1$ and Plancherel give $\|K\|_{\mathrm{op}} \le \|m\|_\infty$. Using $\int_{\mathbb{R}} \operatorname{sech}^2 x\,dx = 2$, Cauchy–Schwarz gives $|\widehat{\operatorname{sech}\cdot\varphi}(\xi)| \le \sqrt{2}\,\|\varphi\|_2$, so $|\langle \psi, K\varphi\rangle| \le (2\pi)^{-1}\int |m(\xi)| \cdot 2 \|\psi\|_2 \|\varphi\|_2\,d\xi = (\|m\|_1/\pi)\|\psi\|_2\|\varphi\|_2$. For the third bound, if $m \in L^2(\mathbb{R})$, let $k = \mathcal{F}^{-1} m$, so $\|k\|_2^2 = (2\pi)^{-1}\|m\|_2^2$ and $K$ has integral kernel $\operatorname{sech}(x) k(x - y) \operatorname{sech}(y)$. Since $\int_{\mathbb{R}} \operatorname{sech}^2(x)\operatorname{sech}^2(x - z)\,dx \le \int_{\mathbb{R}} \operatorname{sech}^4 x\,dx = \int_{-1}^1 (1 - t^2)\,dt = 4/3$,
$$
\|K\|_{\mathrm{op}}^2 \le \|K\|_{\mathrm{HS}}^2 = \int_{\mathbb{R}} |k(z)|^2 \!\left(\int_{\mathbb{R}} \operatorname{sech}^2(x)\operatorname{sech}^2(x - z)\,dx\right) dz \le \frac{2}{3\pi}\|m\|_2^2.
$$
Finally, for real $(\kappa, \ell)$, (1.3) has real coefficients, so $M_{\kappa,\ell} \bar x = \overline{M_{\kappa,\ell} x}$. $\square$

### 3.2. High-frequency tail constant $C_{\mathrm{tail}}$

**Lemma 3.2 (High-frequency symbol tail).** *Let $X_q = 36$ and $|\xi| \ge X_q$.*

1. *(Unscaled.) For $\kappa > 0$, $\alpha' \in (0, 2)$, set $B_{\max} = 2\cosh(\alpha'\kappa) + 2 + |\ell|$. If $y_{\min} = X_q - |\operatorname{Im}\lambda_\tau| > 0$ and $(y_{\min}/X_q)^2 > b B_{\max}/X_q^2$, then $D_{\mathrm{un}} \ne 0$ and $\xi^2 |m_{\mathrm{un}}(\xi)| \le B_{\max} / \bigl((y_{\min}/X_q)^2 - b B_{\max}/X_q^2\bigr)$.*
2. *(Scaled.) For all $\kappa \in [0, 1]$, $\alpha' \in [3/4, 5/4]$, $|\Lambda| \le 4$, $|\delta| \le 16$ with $\kappa^2 |\Lambda| \le 1$ and $\kappa^4 |\delta| \le 1$, we have $D_{\mathrm{sc}} \ne 0$ and $\xi^2 |m_{\mathrm{sc}}(\xi)| \le 20$ (certified in Stage [1]).*

*Proof.* For (1), $|\cosh(-\alpha'\kappa + i\kappa\xi)|^2 = \cosh^2(\alpha'\kappa) - \sin^2(\kappa\xi) \le \cosh^2(\alpha'\kappa)$, so $|N_{\mathrm{un}}| \le B_{\max}$. Also $|\lambda_\tau - p| \ge |\xi| - |\operatorname{Im}\lambda_\tau| \ge (y_{\min}/X_q)|\xi|$ for $|\xi| \ge X_q$, so $|D_{\mathrm{un}}|/\xi^2 \ge (y_{\min}/X_q)^2 - b B_{\max}/X_q^2 > 0$.

For (2), take $\kappa \in (0, 1]$ first and set $\theta = \kappa\xi$, $a = 5/4 \ge \alpha'$.

- *Case 1: $|\theta| \le 3$.* Then $\kappa \le 3/36 = 1/12 =: \kappa_1$. Write
  $$
  \operatorname{Re}\bigl(s^2 p^2 - B_\kappa(p)\bigr) = -(s^2 - \kappa^2)\xi^2 - \bigl(\theta^2 - 2(1 - \cos\theta)\bigr) + \bigl(s^2 \alpha'^2 - 2(\cosh(\kappa\alpha') - 1)\bigr) + 2(\cosh(\kappa\alpha') - 1)(1 - \cos\theta).
  $$
  Since $2(1 - \cos\theta) = \sum_{j=1}^\infty (-1)^{j-1} 2\theta^{2j}/(2j)!$ has alternating terms decreasing for $j \ge 3$ when $\theta^2 \le 9 < 56$, we have $\theta^2 - 2(1 - \cos\theta) \ge \theta^4/12 - \theta^6/360 \ge (7/120)\theta^4$. Also $2(\cosh(\kappa\alpha') - 1) \ge \kappa^2 \alpha'^2$, so $s^2 \alpha'^2 - 2(\cosh(\kappa\alpha') - 1) \le \kappa^4 \sigma_2(\kappa) a^2$, and $1 - \cos\theta \le \theta^2/2$. Since $\operatorname{sinhc}(\kappa)$, $\sigma_2(\kappa)$, $(\cosh(\kappa\alpha') - 1)/\kappa^2$, and $\sinh(\kappa\alpha')/\kappa$ are nondecreasing in $\kappa$ and $\alpha'$, dividing by $\kappa^4 \xi^4$ and using $\kappa^2 |\Lambda|^2 \le 16$ gives
  $$
  \frac{|D_{\mathrm{sc}}|}{\xi^4} \ge \frac{-\operatorname{Re} D_{\mathrm{sc}}}{\xi^4}
  \ge \frac{7}{120} - \frac{c_1}{X_q^2} - \frac{\sigma_2(\kappa_1) a^2}{X_q^4} - \frac{8\,\operatorname{sinhc}(\kappa_1)(a + X_q) + 32}{X_q^4},
  $$
  where $c_1 = (\cosh(\kappa_1 a) - 1)/\kappa_1^2$. (Each subtracted term decreases in $|\xi| \ge X_q$.) For the numerator, $B_\kappa(p) = 2(\cosh(\kappa\alpha') - 1)\cos\theta - 2(1 - \cos\theta) - 2i\sinh(\kappa\alpha')\sin\theta$, with $2(1 - \cos\theta) \le \kappa^2\xi^2$ and $|\sin\theta| \le \kappa|\xi|$, so
  $$
  \frac{|N_{\mathrm{sc}}|}{\xi^2} \le \operatorname{sinhc}(\kappa_1)^2\!\left(1 + \frac{2\sinh(\kappa_1 a)/\kappa_1}{X_q} + \frac{2 c_1 + 16 \kappa_1^2}{X_q^2}\right).
  $$
- *Case 2: $3 \le |\theta| \le 6$* (so $\kappa \le 1/6 =: \kappa_2$), and *Case 3: $|\theta| \ge 6$* (so $\kappa \le 1$). Here $|\lambda_\tau| = \kappa^2|\Lambda|/\operatorname{sinhc}(\kappa) \le 1$ and $|\ell| = \kappa^4|\delta| \le 1$, so $|\lambda_\tau - p|/|\xi| \ge 35/36$ and $b B_{\max}/\xi^2 = B_{\max}/(s^2 \xi^2) \le B_{\max}/\theta^2$, bounded by $B_2/9$ with $B_2 = 2\cosh(\kappa_2 a) + 3$ in Case 2 and by $B_3/36$ with $B_3 = 2\cosh(a) + 3$ in Case 3.

Stage [1] verifies in `arb` that all three denominators are strictly positive and all three quotients are strictly less than $20$. The case $\kappa = 0$ follows by continuity of $N_{\mathrm{sc}}$ and $D_{\mathrm{sc}}$ as $\kappa \to 0^+$ (using the Case 1 lower bound on $|D_{\mathrm{sc}}|/\xi^4$). $\square$

### 3.3. Small-$\kappa$ scalar bound on $\kappa \in (0, 3/8]$

**Lemma 3.3 (Scalar exclusion for $\kappa \in (0, 3/8]$).** *Fix $\alpha = 1$ and $\kappa \in (0, 3/8]$. Set $\theta = \kappa\xi$, $u = 1 - \cos\theta \in [0, 2]$, $S = |\sin\theta| = \sqrt{u(2 - u)}$, $X = (C - 1) + u$, and $Z_0 = \ell + X^2$.*

1. *For every $\ell \ge 0$, $\lambda_\tau \in \mathbb{C}$ with $\operatorname{Re}\lambda_\tau \ge 0$, and $\xi \in \mathbb{R}$,*
   $$
   |B_\kappa(p) - \ell|^2 = 4 X^2 + 4\ell\bigl(C u - (C - 1)\bigr) + \ell^2 \le (2X + \ell)^2, \tag{3.6}
   $$
   $$
   |m_{\mathrm{un}}(\xi)|^2 \le \frac{|B_\kappa(p) - \ell|^2}{Z_0^2}\!\left(s^4 + \frac{s^2\bigl(\sqrt{S^2 + Z_0} + S\bigr)^2}{4}\right). \tag{3.7}
   $$
2. *In particular, together with Stage [2a] and Part A0:*
   - *for all $\kappa \in (0, 3/8]$, $\ell \in [16\kappa^4, 4]$, and $\operatorname{Re}\lambda_\tau \ge 0$, $\sup_{\xi\in\mathbb{R}} |m_{\mathrm{un}}(\xi)| < 1$ (so $M_{\kappa,\ell}|_{X_{2, e^\kappa}}$ has no eigenvalue in $\{|\mu| \ge 1\}$; this covers the anchor $(1/8, 4)$);*
   - *for all $\kappa \in (0, 3/8]$, $\ell = \kappa^4 \delta$ with $\delta \in [0, 16]$, and $\lambda_\tau = i\phi/\kappa$ with $\phi \in [0, \pi]$ such that $\Omega := (s/\kappa^3)(\phi/\kappa) \ge 4$, $\sup_{\xi\in\mathbb{R}} |m_{\mathrm{un}}(\xi)| < 1$.*

*Proof.* Write $A = s(1 + \operatorname{Re}\lambda_\tau) \ge s$ and $\beta = s(\operatorname{Im}\lambda_\tau - \xi)$. We have $\operatorname{Re} B_\kappa = 2(C - 1) - 2Cu$ and $\operatorname{Im} B_\kappa = -2s\sin\theta$. Using $s^2 = C^2 - 1$,
$$
|B_\kappa|^2 = 4\bigl((C - 1)^2 - 2C(C - 1)u + C^2 u^2 + (C^2 - 1)(2u - u^2)\bigr) = 4(C - 1 + u)^2 = 4X^2,
$$
which gives (3.6) (since $|B_\kappa - \ell|^2 = |B_\kappa|^2 - 2\ell\operatorname{Re} B_\kappa + \ell^2$ and $|B_\kappa - \ell| \le |B_\kappa| + \ell$). Next, $s^2 - \operatorname{Re} B_\kappa - S^2 = (C - 1)^2 + 2Cu - (2u - u^2) = X^2$. Setting $y_* = -s\sin\theta/A$ (so $|y_*| \le S$) and $Z = (A^2 - s^2) + Z_0 + (S^2 - y_*^2) \ge Z_0 > 0$, we obtain
$$
\operatorname{Re}(s^2 D_{\mathrm{un}}) = Z + y_*^2 - \beta^2, \qquad \operatorname{Im}(s^2 D_{\mathrm{un}}) = 2A(\beta - y_*).
$$
Let $R_0 = \sqrt{Z + y_*^2}$. If $|\beta| \le R_0$, then $Z = (R_0^2 - \beta^2) + (\beta^2 - y_*^2) \le |\operatorname{Re}(s^2 D_{\mathrm{un}})| + (R_0 + |y_*|)|\beta - y_*|$. If $|\beta| > R_0$, then $|\beta - y_*| \ge R_0 - |y_*|$, so $Z = (R_0 + |y_*|)(R_0 - |y_*|) \le (R_0 + |y_*|)|\beta - y_*|$. In both cases, $Z \le |\operatorname{Re}(s^2 D_{\mathrm{un}})| + \frac{R_0 + |y_*|}{2A}|\operatorname{Im}(s^2 D_{\mathrm{un}})|$. By Cauchy–Schwarz,
$$
\frac{1}{|s^2 D_{\mathrm{un}}|^2} \le \frac{1}{Z^2} + \frac{1}{4A^2}\!\left(\sqrt{\frac{1}{Z} + \frac{y_*^2}{Z^2}} + \frac{|y_*|}{Z}\right)^2
\le \frac{1}{Z_0^2}\!\left(1 + \frac{(\sqrt{S^2 + Z_0} + S)^2}{4s^2}\right),
$$
since the middle expression decreases in $Z \ge Z_0$ and $A \ge s$ and increases in $|y_*| \le S$. Multiplying by $s^4 |B_\kappa - \ell|^2$ gives (3.7).

For (2), first consider any $(\kappa, u, \ell) \in (0, 3/8] \times [0, 2] \times [0, 4]$ with either $\ell \ge 16\kappa^4$ or $u \ge 1 - \cos(5\kappa)$. Put $\kappa_{\max} = 3/8$, $s_{\max} = \sinh\kappa_{\max}$, $C_{\max} = \cosh\kappa_{\max}$, $\operatorname{sc}_{\max} = s_{\max}/\kappa_{\max}$.
- When $u \le 1/8$ and $\ell \le 1/8$, write $v = u/\kappa^2$, $\delta = \ell/\kappa^4$, $c_1(\kappa) = (C - 1)/\kappa^2 = \frac{1}{2}\operatorname{sinhc}(\kappa/2)^2 \ge 1/2$, $x = c_1 + v$, $z = \delta + x^2 = Z_0/\kappa^4$, and $s_k = S/\kappa = \sqrt{v(2 - u)}$. Then (3.7) becomes
  $$
  |m_{\mathrm{un}}|^2 \le \left(\frac{\operatorname{sinhc}(\kappa)^2\, |B_\kappa - \ell|/\kappa^2}{z}\right)^2 \!\left(1 + \frac{(\sqrt{s_k^2 + \kappa^2 z} + s_k)^2}{4\operatorname{sinhc}(\kappa)^2}\right).
  $$
  If $z \ge 256$, then $2x + \kappa^2\delta = 2x + \sqrt{\ell}\sqrt{\delta} \le \sqrt{4 + 1/8}\,\sqrt{z}$ by Cauchy–Schwarz, $s_k^2 \le 2v \le 2x \le 2\sqrt{z}$, $Z_0 \le Z_{\max} := 1/8 + (C_{\max} - 1 + 1/8)^2$ so $\kappa^2 z = \sqrt{Z_0}\sqrt{z} \le \sqrt{Z_{\max}}\sqrt{z}$, and $\operatorname{sinhc}(\kappa) \ge 1$; setting $c_s = \sqrt{2 + \sqrt{Z_{\max}}} + \sqrt{2}$, the right-hand side is at most $\operatorname{sc}_{\max}^4(4 + 1/8)(z^{-1} + c_s^2/(4\sqrt{z}))$, maximized at $z = 256$ and verified $< 1$ in Stage [2a]. If $z < 256$, then $v < 16$ and $\delta < 256$; moreover, when $u \ge 1 - \cos(5\kappa)$, since $(1 - \cos(5\kappa))/\kappa^2 = \frac{25}{2}\bigl(\frac{\sin(5\kappa/2)}{5\kappa/2}\bigr)^2$ is strictly decreasing on $(0, 3/8]$ (as $5\kappa/2 \le 15/16 < \pi/2$ and $(\sin t / t)' = (t\cos t - \sin t)/t^2 < 0$ on $(0, \pi/2)$), we have $v \ge v_{\min} := (1 - \cos(15/8))/(3/8)^2$. Stage [2a] bisects $[0, 3/8] \times [0, 16] \times [0, 256]$ and verifies the right-hand side is $< 98/100$ on every box intersecting $\{\delta > 16 \text{ or } v > v_{\min,\mathrm{lo}}\} \cap \{\kappa^2 v < 1/8,\, \kappa^4\delta < 1/8,\, \delta + (1/2 + v)^2 < 256\}$; by continuity in $(\kappa, v, \delta)$ at fixed $\kappa > 0$, the bound $\le 98/100 < 1$ extends to the boundary $\delta = 16$ and $v = v_{\min}$ (and $u = 1/8$, $\ell = 1/8$).
- When $u \ge 1/8$ or $\ell \ge 1/8$, Stage [2a] bisects $[0, 3/8] \times [1/8, 2] \times [0, 4]$ and $[0, 3/8] \times [0, 1/8] \times [1/8, 4]$ and verifies (3.7) is $< 98/100$ on every box not contained in $\{\ell \le 16\kappa^4,\, u \le 1 - \cos(5\kappa)\}$ (note $1 - \cos(5\kappa)$ is increasing on $[0, 3/8]$ since $15/8 < \pi$); again by continuity, the bound $\le 98/100 < 1$ covers the boundary $\ell = 16\kappa^4$ and $u = 1 - \cos(5\kappa)$.

This proves the first bullet (and, at $(1/8, 4)$, $4 \ge 16(1/8)^4 = 1/256$). For the second bullet, $\ell \le 16\kappa^4$, $\operatorname{Re}\lambda_\tau = 0$, $\phi \in [0, \pi]$, and $\Omega \ge 4$. Since $5\kappa \le 15/8 < \pi$, every $|\theta| \in [5\kappa, 2\pi - 15/8]$ satisfies $u = 1 - \cos\theta \ge 1 - \cos(5\kappa)$ and is covered above. Set $B_\ell = 2(C_{\max} + 1) + 16\kappa_{\max}^4 \ge |B_\kappa - \ell|$.
- If $|\theta| \in [2\pi - 15/8, 2\pi - 1/2]$, then $\operatorname{Im}(s^2 D_{\mathrm{un}}) = 2s\bigl((s/\kappa)(\phi - \theta) + \sin\theta\bigr)$. For $\theta > 0$, $\theta \in (\pi, 2\pi)$ gives $\sin\theta < 0$ and $\phi - \theta \le -(\pi - 15/8) < 0$; for $\theta < 0$, $\sin\theta > 0$ and $\phi - \theta \ge \pi - 15/8 > 0$. Since $s/\kappa \ge 1$, $|s^2 D_{\mathrm{un}}| \ge 2s(\pi - 15/8)$, so $|m_{\mathrm{un}}| \le s_{\max} B_\ell / (2(\pi - 15/8)) < 1$ (Stage [2a]).
- If $|\theta| \ge 2\pi - 1/2$, then $|\beta| = (s/\kappa)|\phi - \theta| \ge |\theta| - \pi \ge \pi - 1/2 =: b_{\min}$, so $|s^2 D_{\mathrm{un}}| \ge b_{\min}^2 - B_\ell > 0$ and $|m_{\mathrm{un}}| \le s_{\max}^2 B_\ell / (b_{\min}^2 - B_\ell) < 1$ (Stage [2a]).
- If $|\theta| \le 5\kappa$ (i.e., $|\xi| \le 5$) and $\Omega \ge 40$, then $(s/\kappa)(\phi - \theta) + \sin\theta = \kappa^3\Omega - (s - \kappa)\xi - (\kappa\xi - \sin(\kappa\xi))$. Since $(s - \kappa)/\kappa^3 = \sum_{j=1}^\infty \kappa^{2j-2}/(2j+1)!$ increases on $(0, 3/8]$ to $s_3 = (s_{\max} - \kappa_{\max})/\kappa_{\max}^3$ and $|t - \sin t| \le |t|^3/6$, we get $|\operatorname{Im}(s^2 D_{\mathrm{un}})| \ge 2s\kappa^3(40 - 5 s_3 - 125/6)$, while $|B_\kappa - \ell| \le 2(C - 1) + \kappa^2\xi^2 + 16\kappa^4 \le \kappa^2\bigl(2(C_{\max} - 1)/\kappa_{\max}^2 + 25 + 16\kappa_{\max}^2\bigr)$; Stage [2a] verifies the ratio is $< 1$.
- If $|\xi| \le 5$ and $\Omega \in [4, 40]$, Part A0 covers $[0, 3/8] \times [0, 16] \times [4, 40] \times [-5, 5]$ by finitely many boxes on each of which $|m_{\mathrm{sc}}| < 1$ (with a uniform maximum strictly below $1$).

Thus $\sup_{\xi\in\mathbb{R}} |m_{\mathrm{un}}(\xi)| < 1$ in all cases. $\square$

---

## 4. Orthonormal Basis, Quadrature, and Linearized Grushin Certificates

### 4.1. The basis $\{e_n\}_{n \ge 1}$ and its Fourier transforms

Let $P_n$ be the $n$-th Legendre polynomial on $[-1, 1]$, and put $y = \tanh(x/2) \in (-1, 1)$, so $1 - y^2 = \operatorname{sech}^2(x/2)$ and $dy = \frac{1}{2}(1 - y^2)\,dx$. For each integer $n \ge 1$, define
$$
e_n(x) = \sqrt{\frac{2n + 1}{4n(n + 1)}}\,(1 - y^2) P_n'(y), \qquad
v_n(x) = \cosh(x/2)\, e_n(x) = \sqrt{\frac{2n + 1}{4n(n + 1)}}\,\operatorname{sech}(x/2)\, P_n'(y). \tag{4.1}
$$
Note that $e_n$ is real-valued with parity $e_n(-x) = (-1)^{n-1} e_n(x)$. Let $P_N$ be the orthogonal projection onto $\operatorname{span}\{e_1, \dots, e_N\}$ and $Q_N = I - P_N$.

**Lemma 4.1 (Basis properties and $H^2$ tail bound).**

1. *$\{e_n\}_{n \ge 1}$ is an orthonormal basis of $L^2(\mathbb{R})$.*
2. *The multiplication operator $(Y f)(x) = \tanh(x/2) f(x)$ is self-adjoint with $0 \le Y^2 \le I$ and is symmetric tridiagonal in $\{e_n\}$ with $Y_{n,n} = 0$ and*
   $$
   Y_{n, n+1} = Y_{n+1, n} = \sqrt{\frac{n(n + 2)}{(2n + 1)(2n + 3)}} \qquad (n \ge 1). \tag{4.2}
   $$
3. *Each $v_n$ satisfies $(-4\partial_x^2 + 1) v_n = n(n + 1)\operatorname{sech}^2(x/2)\, v_n = n(n + 1)\operatorname{sech}(x/2)\, e_n$. Consequently, for every integer $K_0 \ge 1$ and every $g \in H^2(\mathbb{R})$,*
   $$
   \|Q_{K_0}(\operatorname{sech}\cdot g)\|_2 \le \frac{4\bigl(\|g\|_2 + \|g'\|_2 + \|g''\|_2\bigr)}{(K_0 + 1)(K_0 + 2)}. \tag{4.3}
   $$

*Proof.* For (1), changing variables $dx = 2\,dy/(1 - y^2)$ and integrating by parts using Legendre's equation $((1 - y^2) P_n')' = -n(n + 1) P_n$ gives
$$
\int_{\mathbb{R}} e_n(x) e_m(x)\,dx = \frac{\sqrt{(2n+1)(2m+1)}}{2\sqrt{n(n+1)m(m+1)}} \int_{-1}^1 (1 - y^2) P_n'(y) P_m'(y)\,dy = \delta_{nm},
$$
since $\int_{-1}^1 P_n P_m\,dy = \frac{2}{2n+1}\delta_{nm}$. The map $f(x) \mapsto \sqrt{2}\, f(2\operatorname{artanh} y)/(1 - y^2)$ is unitary from $L^2(\mathbb{R})$ onto $L^2((-1, 1), (1 - y^2)\,dy)$ and sends $e_n$ to a nonzero multiple of $P_n'(y)$, a polynomial of exact degree $n - 1$. Since polynomials are dense in $L^2((-1, 1), (1 - y^2)\,dy)$ (by Weierstrass approximation and finiteness of the measure), $\{e_n\}_{n \ge 1}$ is complete.

For (2), since $Y$ is multiplication by $y$, $Y_{n,m} = 0$ for $|n - m| > 1$ (as $y P_n'$ has degree $n$ and is orthogonal to $P_m'$ for $m > n + 1$) and $Y_{n,n} = 0$ by parity. By the standard Legendre identity $(1 - y^2) P_n' = \frac{n(n+1)}{2n+1}(P_{n-1} - P_{n+1})$ (from $P_{n+1}' - P_{n-1}' = (2n+1)P_n$ and $((1-y^2)P_n')' = -n(n+1)P_n$, both vanishing at $\pm 1$), integrating by parts gives
$$
\int_{-1}^1 y (1 - y^2) P_n' P_{n+1}'\,dy = -\int_{-1}^1 P_{n+1} \bigl((1 - y^2) P_n' - n(n+1) y P_n\bigr)\,dy.
$$
Using Bonnet's recurrence $y P_n = \frac{n+1}{2n+1} P_{n+1} + \frac{n}{2n+1} P_{n-1}$ and orthogonality of $P_{n+1}$ to $P_{n-1}$, the integral equals $\bigl(\frac{n(n+1)}{2n+1} + \frac{n(n+1)^2}{2n+1}\bigr)\frac{2}{2n+3} = \frac{2n(n+1)(n+2)}{(2n+1)(2n+3)}$. Multiplying by $\frac{\sqrt{(2n+1)(2n+3)}}{2(n+1)\sqrt{n(n+2)}}$ yields (4.2).

For (3), write $v_n(x) = c_n (1 - y^2)^{1/2} P_n'(y)$ and use $2\partial_x = (1 - y^2)\partial_y$. Differentiating Legendre's equation gives $(1 - y^2) P_n''' - 4y P_n'' + (n(n+1) - 2) P_n' = 0$. Computing directly,
$$
2\partial_x\bigl((1 - y^2)^{1/2} P_n'\bigr) = (1 - y^2)^{1/2}\bigl((1 - y^2) P_n'' - y P_n'\bigr),
$$
and applying $2\partial_x$ again yields
$$
4\partial_x^2\bigl((1 - y^2)^{1/2} P_n'\bigr) = (1 - y^2)^{1/2}\Bigl[(1 - y^2)\bigl((1 - y^2) P_n''' - 4y P_n'' - 2 P_n'\bigr) + P_n'\Bigr]
= \bigl(1 - n(n+1)(1 - y^2)\bigr)(1 - y^2)^{1/2} P_n',
$$
since $-y((1-y^2)P_n'' - y P_n') + (1-y^2)((1-y^2)P_n''' - 3y P_n'' - P_n') = (1-y^2)^2 P_n''' - 4y(1-y^2)P_n'' + (2y^2 - 1)P_n'$ and $2y^2 - 1 = 1 - 2(1 - y^2)$. This gives the ODE for $v_n$.

Now set $w(x) = \cosh(x/2)/\cosh x = \operatorname{sech}(x/2)/(1 + y^2)$ (since $\cosh x = \cosh^2(x/2) + \sinh^2(x/2) = \cosh^2(x/2)(1 + y^2)$) and $u = y^2 \in [0, 1)$. For $g \in H^2(\mathbb{R})$, $g$ and $g'$ are bounded on $\mathbb{R}$, while $v_n, v_n', w, w' = O(e^{-|x|/2})$ as $|x| \to \infty$. Integrating by parts twice yields
$$
n(n+1)\langle e_n, \operatorname{sech}\cdot g\rangle = \langle (-4\partial_x^2 + 1) v_n, w g\rangle
= \bigl\langle e_n,\; \cosh(x/2)\bigl[(w - 4w'') g - 8w' g' - 4w g''\bigr]\bigr\rangle.
$$
With $\operatorname{ch} = \cosh(x/2)$, we have $\operatorname{ch}\cdot w = (1 + u)^{-1}$, so $|4\,\operatorname{ch}\cdot w| \le 4$. Using $\partial_x \operatorname{sech}(x/2) = -\frac{1}{2}y\operatorname{sech}(x/2)$ and $\partial_x y = \frac{1}{2}(1 - u)$,
$$
\operatorname{ch}\cdot w' = \frac{-y(1 + u) - 2y(1 - u)}{2(1 + u)^2} = \frac{y(u - 3)}{2(1 + u)^2},
$$
and differentiating $w' = \operatorname{sech}(x/2)\frac{y(u - 3)}{2(1 + u)^2}$ once more gives
$$
4\,\operatorname{ch}\cdot w'' = \frac{-u(u - 3)(1 + u) + (1 - u)\bigl[(3u - 3)(1 + u) - 4u(u - 3)\bigr]}{(1 + u)^3}
= \frac{-11u^2 + 18u - 3}{(1 + u)^3},
$$
since $-u(u - 3)(1 + u) = -u^3 + 2u^2 + 3u$ and $(1 - u)(-u^2 + 12u - 3) = u^3 - 13u^2 + 15u - 3$. Subtracting from $\operatorname{ch}\cdot w = (1 + 2u + u^2)/(1 + u)^3$ gives $\operatorname{ch}\cdot(w - 4w'') = \frac{4 - 16u + 12u^2}{(1 + u)^3} = \frac{4(1 - u)(1 - 3u)}{(1 + u)^3}$. On $u \in [0, 1]$:
- $(1 + u)^4 - u(3 - u)^2 = (1 - \tfrac{5}{2}u)^2 + \tfrac{23}{4}u^2 + 3u^3 + u^4 > 0$, so $|8\,\operatorname{ch}\cdot w'| = 4|y|(3 - u)/(1 + u)^2 \le 4$;
- $(1 + u)^3 - (1 - u)(1 - 3u) = 7u + u^3 \ge 0$ and $(1 + u)^3 + (1 - u)(1 - 3u) = 2 - u + 6u^2 + u^3 > 0$, so $|\operatorname{ch}\cdot(w - 4w'')| \le 4$.

Applying Bessel's inequality over $n \ge K_0 + 1$ and the triangle inequality in $L^2(\mathbb{R})$ yields (4.3). $\square$

### 4.2. Certified computation of $d_n(\xi)$ and the basis table

For $n \ge 1$ and $z \in \mathbb{C}$ with $|\operatorname{Im} z| < 1$, define
$$
d_n(z) = \int_{\mathbb{R}} e_n(x)\operatorname{sech}(x)\, e^{izx}\,dx, \qquad
c_n(z) = \int_{\mathbb{R}} e_n(x)\operatorname{sech}^2(x/2)\, e^{izx}\,dx. \tag{4.4}
$$
Both are holomorphic on $|\operatorname{Im} z| < 1$ because $e_n \in L^2(\mathbb{R})$ and $\operatorname{sech}(x), \operatorname{sech}^2(x/2) \le 4 e^{-|x|}$ (so $e^{\rho|x|}\operatorname{sech}(x) \in L^2(\mathbb{R})$ for every $\rho \in [0, 1)$). For $\xi \in \mathbb{R}$, set $\tilde d_n(\xi) = i^{-(n-1)} d_n(\xi)$ and $\tilde c_n(\xi) = i^{-(n-1)} c_n(\xi)$. Since $e_n$ is real with parity $(-1)^{n-1}$, $\tilde d_n$ and $\tilde c_n$ are real-valued on $\mathbb{R}$ with parity $(-1)^{n-1}$, and $d_n(-\xi) = \overline{d_n(\xi)}$. In the basis $\{e_n\}$ (writing $a, b \ge 0$ for indices $n = a + 1$, $m = b + 1$),
$$
K_{a,b} = \langle e_{a+1}, K e_{b+1}\rangle
= \frac{1}{2\pi}\int_{\mathbb{R}} m(\xi)\, d_{a+1}(\xi)\overline{d_{b+1}(\xi)}\,d\xi
= \frac{i^{a-b}}{2\pi}\int_{\mathbb{R}} m(\xi)\, \tilde d_{a+1}(\xi)\tilde d_{b+1}(\xi)\,d\xi, \tag{4.5}
$$
so $K_{b,a} = (-1)^{a-b} K_{a,b}$, and $K^*$ is obtained by replacing $m(\xi)$ with $\overline{m(\xi)}$. By Parseval's identity, for every $\xi \in \mathbb{R}$, $\sum_{n=1}^\infty |d_n(\xi)|^2 = \|\operatorname{sech}\|_2^2 = 2$.

**Lemma 4.2 (Recurrence for $\tilde c_n$ and inversion of $I + Y^2$).**

1. *For $z \in \mathbb{R}$ and $n \ge 0$, let $J_n(z) = \int_{-1}^1 P_n(y)\bigl(\frac{1+y}{1-y}\bigr)^{iz/2}\,dy = i^n \tilde J_n(z)$. Then $\tilde J_0(0) = 2$, $\tilde J_n(0) = 0$ for $n \ge 1$, and for $z \ne 0$,*
   $$
   \tilde J_0(z) = \frac{\pi z}{\sinh(\pi z/2)}, \qquad
   \tilde J_1(z) = \frac{z}{2}\tilde J_0(z), \qquad
   \tilde J_{n+1}(z) = \frac{(2n+1) z \tilde J_n(z) - n(n-1)\tilde J_{n-1}(z)}{(n+1)(n+2)} \quad (n \ge 1). \tag{4.6}
   $$
   *For all $n \ge 1$ and $\xi \in \mathbb{R}$, $\tilde c_n(\xi) = \sqrt{\frac{n(n+1)}{2n+1}}\bigl(\tilde J_{n-1}(2\xi) + \tilde J_{n+1}(2\xi)\bigr)$.*
2. *Let $S = (I + Y^2)^{-1}$ on $L^2(\mathbb{R})$, and let $A$ be the $M \times M$ principal submatrix of $I + Y^2$ in $\{e_1, \dots, e_M\}$ (so $A_{n,n} = 1 + y_{n-1}^2 + y_n^2$ with $y_0 = 0$ and $y_n = Y_{n,n+1}$, and $A_{n,n+2} = A_{n+2,n} = y_n y_{n+1}$). For $1 \le n \le M$, let $s_n = A^{-1} e_n$ extended by zero to $m > M$, and set $r_{n,1} = y_{M-1} y_M (s_n)_{M-1}$, $r_{n,2} = y_M y_{M+1} (s_n)_M$, and $\eta_{S,n} = \sqrt{r_{n,1}^2 + r_{n,2}^2}$. Then $\|S e_n - s_n\|_2 \le \eta_{S,n}$,*
   $$
   \left|\tilde d_n(\xi) - \sum_{\substack{1 \le m \le M \\ m \equiv n \pmod 2}} (-1)^{(m-n)/2} (s_n)_m \tilde c_m(\xi)\right| \le \sqrt{\frac{8}{3}}\,\eta_{S,n}, \tag{4.7}
   $$
   *and*
   $$
   \|e_n \operatorname{sech}\|_2 \le \left(\sum_{m=1}^M \bigl(2(s_n)_m - \delta_{nm}\bigr)^2 + r_{n,1}^2 + r_{n,2}^2\right)^{1/2} + \eta_{S,n}. \tag{4.8}
   $$

*Proof.* For (1), at $z = 0$ we have $J_n(0) = \int_{-1}^1 P_n(y)\,dy = 2\delta_{n0}$. Substituting $y = \tanh u$ gives $J_0(z) = \int_{\mathbb{R}} \operatorname{sech}^2(u) e^{izu}\,du$. For $z \ne 0$, integrate $\operatorname{sech}^2(u) e^{izu}$ around the rectangle $[-R, R] + i[0, \pi]$: the vertical sides are $O(e^{-2R}) \to 0$, $\operatorname{sech}^2(u + i\pi) = \operatorname{sech}^2 u$, and the sole pole inside is $u = i\pi/2$, where $\operatorname{sech}^2(i\pi/2 + w) = -\operatorname{csch}^2 w = -w^{-2} + O(1)$ and $e^{iz(i\pi/2 + w)} = e^{-\pi z/2}(1 + izw + O(w^2))$, giving residue $-iz e^{-\pi z/2}$. Thus $(1 - e^{-\pi z}) J_0(z) = 2\pi z e^{-\pi z/2}$, so $\tilde J_0(z) = \pi z / \sinh(\pi z/2)$.

Next, set $E(y) = \bigl(\frac{1+y}{1-y}\bigr)^{iz/2}$, so $|E(y)| = 1$ and $(1 - y^2) E'(y) = iz E(y)$. For $n \ge 1$, integrate $I_n = \int_{-1}^1 (1 - y^2) P_n'(y) E(y)\,dy$ by parts (the boundary terms vanish at $\pm 1$):
$$
I_n = \int_{-1}^1 P_n(y)\bigl(2y E(y) - iz E(y)\bigr)\,dy = \frac{2(n+1) J_{n+1} + 2n J_{n-1}}{2n + 1} - iz J_n,
$$
by Bonnet's recurrence. Comparing with $I_n = \frac{n(n+1)}{2n+1}(J_{n-1} - J_{n+1})$ gives $(n+1)(n+2) J_{n+1} = i(2n+1) z J_n + n(n-1) J_{n-1}$. Setting $J_k = i^k \tilde J_k$ and dividing by $i^{n+1}$ gives the recurrence in (4.6). For $n = 0$, $0 = \int_{-1}^1 ((1 - y^2) E(y))'\,dy = -2 J_1(z) + iz J_0(z)$, so $\tilde J_1(z) = \frac{z}{2}\tilde J_0(z)$. Finally, with $y = \tanh(x/2)$ we have $e^{i\xi x} = \bigl(\frac{1+y}{1-y}\bigr)^{i\xi}$ and $\operatorname{sech}^2(x/2)\,dx = 2\,dy$, so
$$
c_n(\xi) = \sqrt{\frac{2n+1}{n(n+1)}} \int_{-1}^1 (1 - y^2) P_n'(y) e^{i\xi x}\,dy
= \sqrt{\frac{n(n+1)}{2n+1}}\bigl(J_{n-1}(2\xi) - J_{n+1}(2\xi)\bigr),
$$
and since $i^{n+1} = -i^{n-1}$, dividing by $i^{n-1}$ gives the formula for $\tilde c_n(\xi)$.

For (2), since $Y^2 \ge 0$, $I + Y^2 \ge I$ and $\|S\|_{\mathrm{op}} \le 1$ (and $A \ge I$ is invertible). Because $I + Y^2$ has only diagonal and $\pm 2$-off-diagonal entries, $(I + Y^2) s_n - e_n = r_{n,1} e_{M+1} + r_{n,2} e_{M+2}$, so $\|s_n - S e_n\|_2 = \|S((I + Y^2) s_n - e_n)\|_2 \le \eta_{S,n}$, and $(s_n)_m = 0$ for $m \not\equiv n \pmod 2$. Since $\operatorname{sech} x = (1 - y^2)/(1 + y^2) = \operatorname{sech}^2(x/2)/(1 + y^2)$, we have $d_n(\xi) = \langle S e_n, \operatorname{sech}^2(\cdot/2) e^{i\xi\cdot}\rangle$, whereas $\sum_{m=1}^M (s_n)_m c_m(\xi) = \langle s_n, \operatorname{sech}^2(\cdot/2) e^{i\xi\cdot}\rangle$. Using $\|\operatorname{sech}^2(\cdot/2)\|_2^2 = 2\int_{-1}^1 (1 - y^2)\,dy = 8/3$ and $i^{m-1}/i^{n-1} = (-1)^{(m-n)/2}$ for $m \equiv n \pmod 2$ yields (4.7). Moreover, $e_n \operatorname{sech} = (I - Y^2) S e_n$, $\|I - Y^2\|_{\mathrm{op}} \le 1$, and $(I - Y^2) s_n = 2 s_n - (I + Y^2) s_n = 2 s_n - e_n - r_{n,1} e_{M+1} - r_{n,2} e_{M+2}$, so the triangle inequality gives (4.8). $\square$

### 4.3. Trapezoidal quadrature, Lagrange interpolation, and tail bounds

For $K_0 \ge 1$, put $f_{K_0}(z) = \sum_{n=1}^{K_0} \tilde d_n(z)^2$ and $r_{K_0}(z) = 2 - f_{K_0}(z)$. On $\mathbb{R}$, $r_{K_0}(\xi) = \sum_{n > K_0} |d_n(\xi)|^2 \in [0, 2]$ is even and nonnegative. Write $D(\xi) = (d_1(\xi), d_2(\xi), \dots)^T \in \ell^2(\mathbb{N})$ (with $\|D(\xi)\|_2 = \sqrt{2}$), and write $D_P(\xi) = P_N D(\xi) \in \mathbb{C}^N$.

**Lemma 4.3 (Trapezoidal rule and central Lagrange bounds).**

1. *Let $h > 0$, $\rho \in (0, 1)$, and let $\mu(z)$ be holomorphic and bounded on the closed strip $|\operatorname{Im} z| \le \rho$ with $M_\pm = \sup_{\xi\in\mathbb{R}} |\mu(\xi \pm i\rho)|$. Then for all $\psi, \varphi \in L^2(\mathbb{R})$, setting $F_+(z) = \int_{\mathbb{R}} \overline{\psi(x)}\operatorname{sech}(x) e^{izx}\,dx$ and $G_-(z) = \int_{\mathbb{R}} \varphi(x)\operatorname{sech}(x) e^{-izx}\,dx$,*
   $$
   \left|\frac{h}{2\pi}\sum_{j\in\mathbb{Z}} \mu(jh) F_+(jh) G_-(jh) - \frac{1}{2\pi}\int_{\mathbb{R}} \mu(\xi) F_+(\xi) G_-(\xi)\,d\xi\right|
   \le \frac{4(M_+ + M_-)}{e^{2\pi\rho/h} - 1}\,\|\psi\|_2 \|\varphi\|_2. \tag{4.9}
   $$
   *In particular, taking $\mu \equiv 1$ and $\rho = 1/2$ gives the discrete frame bound*
   $$
   \frac{h}{2\pi}\sum_{j\in\mathbb{Z}} |D(jh)^* \varphi|^2 \le (1 + c_h)\,\|\varphi\|_2^2, \qquad c_h := \frac{8}{e^{\pi/h} - 1}. \tag{4.10}
   $$
2. *Let $m = 2q$ be a positive even integer, $h_0 > 0$, and $\rho > 0$. If $g$ is holomorphic on $|\operatorname{Im} z| \le \rho$ with $\sup_{|\operatorname{Im} z| \le \rho} |g(z)| \le M_g$, and $\Pi_m g$ is the Lagrange interpolant of $g$ at the nodes $(j + k) h_0$ for $k \in \{-q + 1, \dots, q\}$, then for every $\xi = (j + t) h_0$ with $t \in [0, 1]$,*
   $$
   |g(\xi) - (\Pi_m g)(\xi)| \le \kappa_g\, M_g \frac{((m - 1)!!)^2}{(2\rho)^m}\, h_0^m, \tag{4.11}
   $$
   *where $\kappa_g = 1$ if $g$ is real-valued on $\mathbb{R}$ and $\kappa_g = \sqrt{2}$ in general. For $m = 4$, $\sum_{k=-1}^2 |L_k(t)| = 1 + t(1 - t) \le 5/4$ on $[0, 1]$.*
3. *For every $\rho \in (0, 1)$ and $|\operatorname{Im} z| \le \rho$, $|f_{K_0}(z)| \le 4/(1 - \rho)$, $|r_{K_0}(z)| \le 2 + 4/(1 - \rho)$, and $|G_-(z)| \le \sqrt{4/(1 - \rho)}\,\|\varphi\|_2$.*

*Proof.* For (1), set $\Phi(z) = (2\pi)^{-1} \mu(z) F_+(z) G_-(z)$. For every $|y| \le \rho < 1$, $\operatorname{sech}(x) e^{\pm y x} = 2 e^{\pm y x}/(e^x + e^{-x}) \le 2$ and $\operatorname{sech}(x) e^{\rho|x|} \le 2 e^{-(1-\rho)|x|}$. By Plancherel, $(2\pi)^{-1}\int_{\mathbb{R}} |F_+(\xi \pm i\rho)|^2\,d\xi = \|\psi \operatorname{sech} e^{\mp\rho\cdot}\|_2^2 \le 4\|\psi\|_2^2$, and similarly for $G_-$, so Cauchy–Schwarz gives $\int_{\mathbb{R}} |\Phi(\xi \pm i\rho)|\,d\xi \le 4 M_\pm \|\psi\|_2 \|\varphi\|_2$. For any integer $L_0 \ge 1$, put $R = (L_0 + 1/2) h$ and apply the residue theorem to $\frac{1}{2i}\cot(\pi z/h)\Phi(z)$ on $[-R, R] + i[-\rho, \rho]$ (whose poles are simple at $z = jh$, $|j| \le L_0$, with residues $h\Phi(jh)/(2\pi i)$, so $2\pi i$ times each residue is $h\Phi(jh)$). Using $\frac{1}{2i}\cot(\pi z/h) = -\frac{1}{2} - (e^{-2\pi i z/h} - 1)^{-1}$ on $\operatorname{Im} z = +\rho$ and $\frac{1}{2} + (e^{2\pi i z/h} - 1)^{-1}$ on $\operatorname{Im} z = -\rho$, and shifting the two $\pm \frac{1}{2}\int \Phi(\xi \pm i\rho)\,d\xi$ integrals to $\operatorname{Im} z = 0$ by Cauchy's theorem on $[-R, R] + i[0, \pm\rho]$, we obtain
$$
h\sum_{|j|\le L_0} \Phi(jh) - \int_{-R}^R \Phi(\xi)\,d\xi
= \int_{-R}^R \frac{\Phi(\xi + i\rho)}{e^{-2\pi i(\xi + i\rho)/h} - 1}\,d\xi
+ \int_{-R}^R \frac{\Phi(\xi - i\rho)}{e^{2\pi i(\xi - i\rho)/h} - 1}\,d\xi + V_R,
$$
where $V_R$ consists of integrals along $z = \pm R + iy$ ($|y| \le \rho$) of $\Phi(z)$ multiplied by factors of modulus at most $|\cot(\pi/2 + i\pi y/h)|/2 + 1/2 = |\tanh(\pi y/h)|/2 + 1/2 \le 1$. Moreover, $\sup_{|y|\le\rho} |F_+(\pm R + iy)| \to 0$ as $R \to \infty$: given $\varepsilon > 0$, choose $\psi_0 \in C_c^1(\mathbb{R})$ with $\|\psi - \psi_0\|_2 < \varepsilon$; the remainder is bounded by $\varepsilon \|\operatorname{sech} e^{\rho|\cdot|}\|_2$ uniformly in $R$ and $y$, and integrating the $\psi_0$ term by parts once gives $O(R^{-1})$ uniformly in $|y| \le \rho$. Since $|G_-|$ and $|\mu|$ are uniformly bounded on $|\operatorname{Im} z| \le \rho$, $V_R \to 0$ as $L_0 \to \infty$. (When $\mu \equiv 1$ and $\psi = \varphi$, $\Phi(jh) \ge 0$ so the sum converges absolutely, proving (4.10) since $(2\pi)^{-1}\int |F_+(\xi)|^2\,d\xi = \|\operatorname{sech}\cdot\varphi\|_2^2 \le \|\varphi\|_2^2$; for general bounded $\mu$, (4.10) and Cauchy–Schwarz then ensure absolute convergence of $\sum_j \Phi(jh)$.) Since $|e^{\mp 2\pi i(\xi \pm i\rho)/h} - 1| \ge e^{2\pi\rho/h} - 1$, letting $L_0 \to \infty$ proves (4.9). (Note: for $\mu$ holomorphic on the open strip and continuous on $|\operatorname{Im} z| \le \rho$, apply the argument at $\rho' \uparrow \rho$; here $m$ is in fact holomorphic on an open neighborhood of $|\operatorname{Im} z| \le \rho$.)

For (2), if $g$ is real on $\mathbb{R}$, the Lagrange remainder theorem gives $g(\xi) - (\Pi_m g)(\xi) = \frac{g^{(m)}(\eta)}{m!} h_0^m \prod_{k=-q+1}^q (t - k)$ for some $\eta \in \mathbb{R}$. Cauchy's estimate on $|z - \eta| = \rho$ gives $|g^{(m)}(\eta)|/m! \le M_g / \rho^m$. Pairing $k = 1 - r$ and $k = r$ for $r = 1, \dots, q$, $|(t - 1 + r)(t - r)| = (r - 1/2)^2 - (t - 1/2)^2 \le (2r - 1)^2/4$, so the product is at most $((m - 1)!!)^2 / 2^m$. For complex-valued $g$, apply the real case to $\operatorname{Re} g$ and $\operatorname{Im} g$ on $\mathbb{R}$ (noting $|(\operatorname{Re} g)^{(m)}(\eta)|, |(\operatorname{Im} g)^{(m)}(\eta)| \le |g^{(m)}(\eta)|$), contributing $\sqrt{2}$. For $m = 4$ and $t \in [0, 1]$, $L_{-1}(t) = -t(1-t)(2-t)/6 \le 0$, $L_2(t) = -t(1-t)(1+t)/6 \le 0$, and $L_0(t), L_1(t) \ge 0$, so $\sum_{k=-1}^2 |L_k(t)| = \sum L_k(t) - 2(L_{-1}(t) + L_2(t)) = 1 + t(1 - t) \le 5/4$.

For (3), $\int_{\mathbb{R}} \operatorname{sech}^2(x) e^{2\rho|x|}\,dx \le \int_{\mathbb{R}} 4 e^{-2(1-\rho)|x|}\,dx = 4/(1 - \rho)$. Cauchy–Schwarz gives $|G_-(z)| \le \sqrt{4/(1 - \rho)}\,\|\varphi\|_2$. Since $\tilde d_n(z)^2 = d_n(z) d_n(-z)$ (by $d_n(z) = i^{n-1}\tilde d_n(z)$ and $\tilde d_n(-z) = (-1)^{n-1}\tilde d_n(z)$), Cauchy–Schwarz and Bessel's inequality give $|f_{K_0}(z)| \le \bigl(\sum_{n=1}^{K_0} |d_n(z)|^2\bigr)^{1/2}\bigl(\sum_{n=1}^{K_0} |d_n(-z)|^2\bigr)^{1/2} \le 4/(1 - \rho)$, and $|r_{K_0}(z)| \le 2 + 4/(1 - \rho)$. $\square$

We fix $N = 36$, $N_2 = 120$ ($N_{\mathrm{mid}} = 84$), $M = 176$, $h_0 = 1/64$, $X_q = 36$ ($J = 2304$), $X_0 = 8$ ($J_{R0} = 512$), and $X_2 = 12$ ($J_R = 768$). For stride $s \in \{1, 2, 4, 8\}$, set $h = s h_0$ and $J_s = J/s$. Stage [3] certifies in $\max(\text{prec}, 256)$-bit `arb`:
- quantized values $\hat d_n(j h_0) = q_{n,j} 2^{-51}$ ($1 \le n \le N_2$, $0 \le j \le J + 2$) with $|\tilde d_n(j h_0) - \hat d_n(j h_0)| \le \delta_D := 2^{-51}$ and $|\hat d_n(j h_0)| \le 2$;
- cell upper bounds `rN_hi[j]` $\ge \sup_{[jh_0, (j+1)h_0]} r_N$ and `rN2_hi[j]` $\ge \sup_{[jh_0, (j+1)h_0]} r_{N_2}$ ($0 \le j < J_R$) via (4.11) with $m = 16$, $\rho = 3/4$, $M_g = 18$, and $\Lambda_{16} \ge \sup_{t \in [0,1]} \sum_k |L_k(t)|$ (using $r_{K_0} \ge 0$ and evenness);
- $\tau_{\mathrm{cont}} \ge \frac{1}{2\pi}\int_{|\xi| \ge X_q} f_N(\xi)\,d\xi = \sum_{n=1}^N \|e_n\operatorname{sech}\|_2^2 - \frac{1}{\pi}\int_0^{X_q} f_N(\xi)\,d\xi$, using (4.8) and integrated $m = 20$ central Lagrange interpolation with $\rho = 3/4$, $M_g = 16$;
- $\tau_{\mathrm{trap}, s} \ge \frac{h}{2\pi}\sum_{|j| > J_s} f_N(jh)$, using (4.9) at $\mu \equiv 1$, $\rho = 7/8$ summed over $\psi = \varphi = e_1, \dots, e_N$ (error $8N/(e^{7\pi/(4h)} - 1)$) minus the interior sum $\frac{h}{2\pi}\sum_{|j| \le J_s} f_N(jh)$.

Note that for $m(z)$ evaluated at $p = -\alpha + iz$, $z = \xi \pm i\rho$ gives $p = -(\alpha \pm \rho) + i\xi$. Writing $K_{\mathrm{trap}}(m) = \frac{h}{2\pi}\sum_{|j| \le J_s} m(jh) D_P(jh) D_P(jh)^*$ and $M_{\mathrm{hi}} = \sup_{|\xi| \ge X_q} |m(\xi)|$, whenever $D \ne 0$ on the strip $\alpha' \in [\alpha - \rho, \alpha + \rho]$ (automatic in Part A2 by Lemma 3.1(1) since $\operatorname{Re}\lambda_\tau = 0$, $\ell \ge 0$, and $[\alpha - \rho, \alpha + \rho] \subset (0, 2)$; explicitly scanned in Part A1 via `need_strip = true`), (4.9) and (4.10) yield:
$$
\|P_N K P_N - K_{\mathrm{trap}}(m)\|_2 \le \eta_{\mathrm{quad}} := \eta_{\mathrm{contour}} + M_{\mathrm{hi}}\,\tau_{\mathrm{trap}, s}, \qquad
\eta_{\mathrm{contour}} := \frac{4(M_+ + M_-)}{e^{2\pi\rho/h} - 1}, \tag{4.12}
$$
and for the middle block $P_{\mathrm{mid}} = P_{N_2} - P_N$ (and likewise for $K^*$, since $\overline{m(\bar z)}$ is holomorphic on $|\operatorname{Im} z| \le \rho$ with the same $M_+ + M_-$), by Cauchy–Schwarz and (4.10),
$$
\left\|P_{\mathrm{mid}} K P_N - \frac{h}{2\pi}\sum_{|j|\le J_s} m(jh) D_{\mathrm{mid}}(jh) D_P(jh)^*\right\|_2
\le \eta_{\mathrm{contour}} + M_{\mathrm{hi}}\sqrt{1 + c_h}\,\sqrt{\tau_{\mathrm{trap}, s}}. \tag{4.13}
$$
(In (4.12)–(4.13), for $\|\varphi\|_2 = 1$ in $\operatorname{ran} P_N$, $|D_P(jh)^*\varphi|^2 \le f_N(jh)$.) Replacing $D_P$ by $\hat D_P$ (with $\|D_P - \hat D_P\|_2 \le s_N := \sqrt{N}\delta_D$ and $\|D_P\|_2 \le \sqrt{2}$) satisfies $\|D_P D_P^* - \hat D_P \hat D_P^*\|_2 \le (2\sqrt{2} + s_N) s_N$, and similarly $\|D_{\mathrm{mid}} D_P^* - \hat D_{\mathrm{mid}} \hat D_P^*\|_2 \le \sqrt{2}(s_N + s_{\mathrm{mid}}) + s_N s_{\mathrm{mid}}$ with $s_{\mathrm{mid}} = \sqrt{N_{\mathrm{mid}}}\delta_D$.

**Lemma 4.4 (Split operator tail and $N_2$ vector tail).** *Suppose $\xi^2 |m(\xi)| \le C_{\mathrm{tail}}$ for $|\xi| \ge X_q$.*

1. *Let $s_r = \sup_{|\xi| \ge X_0} |\xi|^r |m(\xi)|$ ($r = 0, 1, 2$). Then*
   $$
   \max\bigl(\|Q_N K\|_{\mathrm{op}},\, \|Q_N K^*\|_{\mathrm{op}}\bigr)
   \le \left(\frac{1}{2\pi}\int_{|\xi| \le X_0} |m(\xi)|^2 r_N(\xi)\,d\xi\right)^{1/2}
   + \frac{4(s_0 + s_1 + s_2)}{(N + 1)(N + 2)}. \tag{4.14}
   $$
2. *For any $\hat v, v \in \operatorname{ran} P_N$ with $\|v - \hat v\|_2 \le v_{\mathrm{err}}$, set $h_{\hat v}(\xi) = D_P(\xi)^* \hat v = \widehat{\operatorname{sech}\cdot \hat v}(\xi)$ and let $\tilde K \in \{K, K^*\}$ with symbol $\tilde m \in \{m, \bar m\}$. Then $\|Q_N \tilde K v\|_2 \le \bigl(\|P_{\mathrm{mid}} \tilde K \hat v\|_2^2 + (c_{\mathrm{lo}} + c_{\mathrm{hi}})^2\bigr)^{1/2} + \varepsilon\, v_{\mathrm{err}}$, where $\varepsilon \ge \|Q_N \tilde K\|_{\mathrm{op}}$,*
   $$
   c_{\mathrm{lo}} = \frac{1}{2\pi}\int_{|\xi| \le X_2} |m(\xi)|\sqrt{r_{N_2}(\xi)}\,|h_{\hat v}(\xi)|\,d\xi, \qquad
   c_{\mathrm{hi}} = \frac{4(g_0 + g_1 + g_2)}{(N_2 + 1)(N_2 + 2)},
   $$
   *and $g_r = \bigl(\frac{1}{2\pi}\int_{X_2 \le |\xi| \le X_q} |\xi|^{2r} |m(\xi)|^2 |h_{\hat v}(\xi)|^2\,d\xi + (C_{\mathrm{tail}} X_q^{r-2})^2 \tau_{\mathrm{cont}} \|\hat v\|_2^2\bigr)^{1/2}$. On each cell $[kh_0, (k+1)h_0]$, $|h_{\hat v}(\xi)| \le \frac{5}{4}\max_{-1 \le i \le 2} |h_{\hat v}((k+i)h_0)| + 36 h_0^4 \|\hat v\|_2$.*

*Proof.* Split $m = m \mathbf{1}_{|\xi| \le X_0} + m \mathbf{1}_{|\xi| > X_0}$. For the low part and any $\varphi \in L^2(\mathbb{R})$, $Q_N K_{\mathrm{lo}} \varphi = (2\pi)^{-1}\int_{|\xi| \le X_0} m(\xi) (Q_N D(\xi)) (D(\xi)^*\varphi)\,d\xi$; since $\|Q_N D(\xi)\|_2^2 = r_N(\xi)$ and $(2\pi)^{-1}\int |D(\xi)^*\varphi|^2\,d\xi = \|\operatorname{sech}\cdot\varphi\|_2^2 \le \|\varphi\|_2^2$, Cauchy–Schwarz yields the first term of (4.14). For the high part, $g = \mathcal{F}^{-1}[m\mathbf{1}_{|\xi| > X_0}\widehat{\operatorname{sech}\cdot\varphi}]$ satisfies $\|g^{(r)}\|_2 \le s_r \|\varphi\|_2$ by Plancherel, so (4.3) gives the second term. Replacing $m$ by $\bar m$ gives the same bound for $Q_N K^*$.

For (2), $Q_N = P_{\mathrm{mid}} + Q_{N_2}$ is an orthogonal decomposition. On $|\xi| \le X_2$, the triangle inequality (Minkowski) gives $\|Q_{N_2} \tilde K_{\mathrm{lo}} \hat v\|_2 \le c_{\mathrm{lo}}$. On $|\xi| \ge X_2$, $|h_{\hat v}(\xi)|^2 \le f_N(\xi)\|\hat v\|_2^2$ and $|\xi|^r |m(\xi)| \le C_{\mathrm{tail}} X_q^{r-2}$ for $|\xi| \ge X_q$ ($r = 0, 1, 2$), so (4.3) gives $\|Q_{N_2} \tilde K_{\mathrm{hi}} \hat v\|_2 \le c_{\mathrm{hi}}$. The cell bound on $|h_{\hat v}|$ follows from Lemma 4.3(2)–(3) with $m = 4$, $\rho = 1/2$, $\kappa_g = \sqrt{2}$, $M_g = \sqrt{8}\,\|\hat v\|_2$, and $(3!!)^2 / (2\rho)^4 = 9$, since $\sqrt{2}\cdot\sqrt{8}\cdot 9 = 36$. $\square$

### 4.4. Spectral-norm witness and linearized Woodbury–Grushin certificates

**Lemma 4.5 (Matrix inversion, spectral-norm witness, and Woodbury–Grushin).**

1. *If $G, R \in \mathbb{C}^{m \times m}$ and $\delta := \|I - RG\|_F < 1$, then $G$ is invertible and $\|G^{-1} - R\|_2 \le \frac{\delta}{1 - \delta}\|R\|_F$. (Likewise, in the induced $\ell^\infty$ norm, if $\delta_\infty := \|I - RG\|_\infty < 1$, then $\|G^{-1} - R\|_\infty \le \frac{\delta_\infty}{1 - \delta_\infty}\|R\|_\infty$.)*
2. *If $E, L \in \mathbb{C}^{N \times N}$, $\gamma_0^2 > 0$, and $\Delta = \gamma_0^2 I - E^* E - L L^*$, then $\|E\|_2 \le \sqrt{\gamma_0^2 + \|\Delta\|_F}$.*
3. *Let $G_0 = \begin{pmatrix} I - K_0 & u_0 \\ v_0^* & 0 \end{pmatrix}$ be invertible on $\mathbb{C}^N \oplus \mathbb{C}$ with inverse $G_0^{-1} = \begin{pmatrix} E_0 & e_{+,0} \\ e_{-,0}^* & g_0 \end{pmatrix}$. Let $K_P = P_N K P_N$, $\delta K = K_P - K_0$, and $G_P = \begin{pmatrix} I - K_P & u_0 \\ v_0^* & 0 \end{pmatrix}$. If $\rho_E := \|E_0 \delta K\|_2 < 1$, then $G_P$ is invertible with inverse $\begin{pmatrix} E' & e_+' \\ e_-'^* & g_P \end{pmatrix}$ satisfying*
   $$
   \|E'\|_2 \le \frac{\|E_0\|_2}{1 - \rho_E}, \qquad
   \|e_+' - e_{+,0}\|_2 \le \frac{\|E_0 \delta K e_{+,0}\|_2}{1 - \rho_E}, \qquad
   \|e_-' - e_{-,0}\|_2 \le \frac{\|e_{-,0}^* \delta K\|_2 \|E_0\|_2}{1 - \rho_E},
   $$
   $$
   g_P = g_0 + e_{-,0}^* \delta K e_{+,0} + (e_{-,0}^* \delta K)(I - E_0 \delta K)^{-1}(E_0 \delta K e_{+,0}). \tag{4.15}
   $$
4. *With $\varepsilon \ge \max(\|Q_N K\|_{\mathrm{op}}, \|Q_N K^*\|_{\mathrm{op}})$, suppose $\rho_W := \varepsilon + \varepsilon^2 \|E'\|_2 < 1$ and put $\mu_W = (1 - \rho_W)^{-1}$. Then the full bordered operator $\mathcal{G}_{\mathrm{full}} = \begin{pmatrix} I - K & u_0 \\ v_0^* & 0 \end{pmatrix}$ on $L^2(\mathbb{R}) \oplus \mathbb{C}$ is invertible, its bottom-right inverse entry $g_{\mathrm{full}}$ satisfies*
   $$
   |g_{\mathrm{full}} - g_P| \le \mu_W\, \|Q_N K e_+'\|_2\, \|Q_N K^* e_-'\|_2, \tag{4.16}
   $$
   *$\dim \ker(I - K) \le 1$, and $g_{\mathrm{full}} \ne 0$ implies $\ker(I - K) = \{0\}$. In the unbordered (direct) case, if $E_0 = (I - K_0)^{-1}$, $\rho_E = \|E_0 \delta K\|_2 < 1$, and $\varepsilon + \varepsilon^2 \|E_0\|_2/(1 - \rho_E) < 1$, then $I - K$ is invertible.*

*Proof.* For (1), $RG = I - (I - RG)$ is invertible by Neumann series (using $\|\cdot\|_2 \le \|\cdot\|_F$), so $G^{-1} = (I - (I - RG))^{-1} R$ and $G^{-1} - R = (I - RG)(I - (I - RG))^{-1} R$; the same holds in $\|\cdot\|_\infty$. For (2), for every unit vector $x \in \mathbb{C}^N$, $\|Ex\|_2^2 = x^* E^* E x = \gamma_0^2 - \|L^* x\|_2^2 - x^* \Delta x \le \gamma_0^2 + \|\Delta\|_2 \le \gamma_0^2 + \|\Delta\|_F$.

For (3), $G_P = G_0\bigl(I - G_0^{-1}\operatorname{diag}(\delta K, 0)\bigr) = G_0 \begin{pmatrix} I - E_0 \delta K & 0 \\ -e_{-,0}^* \delta K & 1 \end{pmatrix}$. Since $\rho_E < 1$, the lower-triangular factor has inverse $\begin{pmatrix} (I - E_0\delta K)^{-1} & 0 \\ e_{-,0}^*\delta K (I - E_0\delta K)^{-1} & 1 \end{pmatrix}$. Multiplying on the right by $G_0^{-1}$ gives $E' = (I - E_0\delta K)^{-1} E_0$, $e_+' = (I - E_0\delta K)^{-1} e_{+,0}$, $e_-'^* = e_{-,0}^* + e_{-,0}^*\delta K(I - E_0\delta K)^{-1} E_0$, and $g_P = g_0 + e_{-,0}^*\delta K(I - E_0\delta K)^{-1} e_{+,0}$; using $(I - T)^{-1} = I + (I - T)^{-1} T$ gives (4.15) and the three norm bounds.

For (4), write $K = \begin{pmatrix} K_P & B \\ C & D \end{pmatrix}$ on $\operatorname{ran} P_N \oplus \operatorname{ran} Q_N$, so $\|C\|, \|D\| \le \|Q_N K\| \le \varepsilon$ and $\|B\| = \|B^*\| = \|Q_N K^* P_N\| \le \varepsilon$. Reordering as $(\operatorname{ran} P_N \oplus \mathbb{C}) \oplus \operatorname{ran} Q_N$, $\mathcal{G}_{\mathrm{full}} = \begin{pmatrix} G_P & \tilde B \\ \tilde C & I - D \end{pmatrix}$ with $\tilde B = (-B, 0)^T$ and $\tilde C = (-C, 0)$. The Schur complement $W = I - D - \tilde C G_P^{-1} \tilde B = I - D - C E' B$ satisfies $\|D + C E' B\| \le \rho_W < 1$, so $W$ is invertible with $\|W^{-1}\| \le \mu_W$. Standard block inversion shows $\mathcal{G}_{\mathrm{full}}$ is invertible with upper-left inverse block $G_P^{-1} + G_P^{-1} \tilde B W^{-1} \tilde C G_P^{-1}$, whose $(2, 2)$ entry is $g_P + (e_-'^* B) W^{-1} (C e_+')$, proving (4.16). If $\varphi \in \ker(I - K)$, then $\mathcal{G}_{\mathrm{full}}(\varphi, 0)^T = (0, v_0^*\varphi)^T$, so $(\varphi, 0)^T = (v_0^*\varphi)(e_{+,\mathrm{full}}, g_{\mathrm{full}})^T$; hence $\ker(I - K) \subset \mathbb{C} e_{+,\mathrm{full}}$, and if $\varphi \ne 0$ then $v_0^*\varphi \ne 0$ so $g_{\mathrm{full}} = 0$. The direct case is the same Schur-complement inversion with $G_P$ replaced by $I - K_P$. $\square$

**First-order linearization of $\delta K$ (`build_cert` and `eval_pert`).** Given a point center $p_0 = (\kappa_0, L_0, d_0)$ and a parameter box $\mathcal{P}$ with $(\Delta\kappa, \Delta L, \Delta d) = (\kappa - \kappa_0, L - L_0, d - d_0)$, write $m = N/D$ and $m_0 = N_0/D_0$ at $p_0$. If $N - N_0 = \Delta N_1 + r_N$ and $D - D_0 = \Delta D_1 + r_D =: \Delta D$, where $\Delta N_1, \Delta D_1$ are the first-order differentials in $(\Delta\kappa, \Delta L, \Delta d)$, and $\operatorname{lin} := (\Delta N_1 - m_0 \Delta D_1)/D_0 = \Delta\kappa\, m_\kappa + \Delta L\, m_L + \Delta d\, m_d$, then
$$
m - m_0 - \operatorname{lin} = \frac{\Delta N_1 - m_0 \Delta D_1 + r_N - m_0 r_D}{D} - \frac{(D_0 + \Delta D)\operatorname{lin}}{D}
= \frac{r_N - m_0 r_D - \operatorname{lin}\cdot \Delta D}{D}. \tag{4.17}
$$
- In the unscaled case, $B_\kappa(p) - B_{\kappa_0}(p) = \Delta\kappa\, B_1 + r_B$ with $B_1 = 2p\sinh(\kappa_0 p)$ and, by the integral Taylor remainder, $|r_B| \le |\Delta\kappa|^2 |p|^2 \cosh(\alpha \kappa_{\mathrm{hi}})$ (since $|\partial_\kappa^2 B_\kappa| = |2p^2\cosh(\kappa p)| \le 2|p|^2\cosh(\alpha\kappa)$). For $b(\kappa) = \operatorname{csch}^2\kappa$, $b' = -2b\coth\kappa$ and $\frac{1}{2}b'' = b(3\coth^2\kappa - 1)$, which is positive and strictly decreasing on $(0, \infty)$, so $|r_b| := |b(\kappa) - b_0 - b_0'\Delta\kappa| \le |\Delta\kappa|^2 b(\kappa_{\mathrm{lo}})(3\coth^2\kappa_{\mathrm{lo}} - 1)$. Then $r_N = r_B$, $\Delta D_1 = -\Delta\kappa(b_0' N_0 + b_0 B_1) + 2(L_0 - p)\Delta L + b_0 \Delta d$, and $r_D = (\Delta L)^2 - r_b N_0 - (b - b_0)(N - N_0) - b_0 r_B$.
- In the scaled series case ($|\kappa p| \le 4$), set $N_a(\kappa) = \operatorname{sinhc}(\kappa)^2 p^2 + s_{22}(\kappa) p^4 \chi_4(\kappa p)$ with $s_{22}(\kappa) = \kappa^2 \operatorname{sinhc}(\kappa)^2$, and $D_a(\kappa) = \sigma_2(\kappa) p^2 - p^4 \chi_4(\kappa p)$. Each second-order $\kappa$-remainder satisfies $|f(\kappa) - f(\kappa_0) - f'(\kappa_0)\Delta\kappa| \le |\Delta\kappa|^2 \sup_{\kappa_{\mathrm{hull}}} \frac{1}{2}|f''|$, enclosed by the `RJ2`/`CJ2` Taylor-jet arithmetic. Then $r_N = r_{N_a} - r_{s_{22}} d_0 - (s_{22} - s_{22,0})\Delta d$ and $r_D = r_{D_a} - 2 r_{\mathrm{sc}} L_0 p - 2(\operatorname{sinhc} - \operatorname{sinhc}_0)\Delta L\, p + (\Delta\kappa)^2 L_0^2 + (\kappa^2 - \kappa_0^2)\Delta L(L + L_0) + \kappa_0^2 (\Delta L)^2$.

For each coordinate $a \in \{\kappa, L, d\}$ and its cutoff $J_{\mathrm{lin}, a} \le J_s$, `build_cert` stores exact binary64 midpoints $\hat m_0(jh)$ and $\hat m_a(jh)$ (with $\hat m_a(jh) = 0$ for $|j| > J_{\mathrm{lin}, a}$), assembles $K_0$ (absorbing the rounding of $1 - (K_0)_{ii}$ into $\eta_0$) and $K_{a,\mathrm{trap}} = \frac{h}{2\pi}\sum_{|j| \le J_{\mathrm{lin}, a}} \hat m_a(jh) D_P(jh) D_P(jh)^*$ (approximated by $\hat K_a$ within $\eta_a$), and certifies $\|E_0 K_{a,\mathrm{trap}}\|_2 \le \|\hat E \hat K_a\|_F + e_R \|\hat K_a\|_F + \|E_0\|_2 \eta_a$ (where $e_R \ge \|G_0^{-1} - R\|_2$), together with (in the Grushin case) $g_a = e_{-,0}^* K_{a,\mathrm{trap}} e_{+,0}$, $\|E_0 K_{a,\mathrm{trap}} e_{+,0}\|_2$, and $\|e_{-,0}^* K_{a,\mathrm{trap}}\|_2$ by the triangle inequality. (Specifically, $J_{\mathrm{cut}} = \min(J_s, \lfloor x_{\mathrm{cut}}/h\rfloor)$ with $x_{\mathrm{cut}} = 4$ unscaled and $x_{\mathrm{cut}} = 8$ scaled; in the unscaled case $J_{\mathrm{lin}, \kappa} = J_s$ and $J_{\mathrm{lin}, L} = J_{\mathrm{lin}, d} = \min(J_s, \max(J_{\mathrm{cut}}, \lfloor x_{\mathrm{ld}}/h\rfloor))$ with $x_{\mathrm{ld}} = 16$ if $|\operatorname{Im} L_0| > 4$ and $8$ otherwise; in the scaled case all three $J_{\mathrm{lin}, a}$ equal the largest $j \le J_{\mathrm{cut}}$ with $\kappa_{0,\mathrm{hi}} \sqrt{\alpha^2 + (jh)^2} \le 7/2$.) At each node $|j| \le J_s$, split $m(jh) - \hat m_0(jh) - \sum_a \Delta a\, \hat m_a(jh) = r_j + \varepsilon_j$ with $|\varepsilon_j| \le r_{m_0} + \sum_a |\Delta a| r_{m_a}$: where (4.17) is used, $r_j = m - m_0 - \sum_{a : |j| \le J_{\mathrm{lin}, a}} \Delta a\, m_a$ (adding $|\Delta L|\,|m_L| + |\Delta d|\,|m_d|$ to $|m - m_0 - \operatorname{lin}|$ when $|j| > J_{\mathrm{lin}, L}$ in the unscaled case) and $\varepsilon_j = (m_0 - \hat m_0) + \sum_{a : |j| \le J_{\mathrm{lin}, a}} \Delta a\,(m_a - \hat m_a)$; where `eval_dm_pt` bounds $|m - \hat m_0|$ directly in the scaled case, $\varepsilon_j = 0$ and $|r_j| \le |m - \hat m_0| + \sum_{a : |j| \le J_{\mathrm{lin}, a}} |\Delta a|\,|\hat m_a|$ (and where `eval_dm_un_hi` bounds $|m - m_0|$ on $|j| > J_{\mathrm{cut}}$, $\varepsilon_j = m_0 - \hat m_0$). Writing $\delta K = \sum_a \Delta a\, K_{a,\mathrm{trap}} + R_{\mathrm{lo}} + R_{\mathrm{hi}} + R_{\mathrm{rem}}$, where $R_{\mathrm{rem}}$ collects the quadrature error $\eta_{\mathrm{quad}}$, the assembly error $\eta_0$, and the midpoint-rounding error $(1 + c_h)(r_{m_0} + \sum_a |\Delta a| r_{m_a})$ (via (4.10)), the remaining trapezoidal multiplier $r_j$ on $|j| \le J_{\mathrm{cut}}$ satisfies, by $\|D_P\|_2 \le \sqrt{2}$, Cauchy–Schwarz, and (4.10),
$$
\|E_0 R_{\mathrm{lo}}\|_2 \le \min\!\left(\frac{h\sqrt{2}}{2\pi}\sum_{|j|\le J_{\mathrm{cut}}} |r_j|\,\|E_0 D_P(jh)\|_2,\;
\sqrt{1 + c_h}\!\left(\frac{h}{2\pi}\sum_{|j|\le J_{\mathrm{cut}}} |r_j|^2 \|E_0 D_P(jh)\|_2^2\right)^{1/2},\;
\|E_0\|_2 (1 + c_h)\max_{|j|\le J_{\mathrm{cut}}} |r_j|\right),
$$
and on $J_{\mathrm{cut}} < |j| \le J_s$, with $S_{\mathrm{hi}} = \max_{J_{\mathrm{cut}} < |j| \le J_s} |r_j|$, $\|E_0 R_{\mathrm{hi}}\|_2 \le \|E_0\|_2 (1 + c_h) S_{\mathrm{hi}}$, $\|e_{-,0}^* R_{\mathrm{hi}}\|_2 \le S_{\mathrm{hi}}\sqrt{1 + c_h}\, h_{-,\mathrm{hi}}$, $\|E_0 R_{\mathrm{hi}} e_{+,0}\|_2 \le \|E_0\|_2 S_{\mathrm{hi}}\sqrt{1 + c_h}\, h_{+,\mathrm{hi}}$, and $|e_{-,0}^* R_{\mathrm{hi}} e_{+,0}| \le S_{\mathrm{hi}} h_{-,\mathrm{hi}} h_{+,\mathrm{hi}}$, where $h_{\pm,\mathrm{hi}}^2 = \frac{h}{2\pi}\sum_{J_{\mathrm{cut}} < |j| \le J_s} |D_P(jh)^* e_{\pm,0}|^2$. (In the unscaled high-frequency block bound, $|\sinh(-\alpha\kappa + i\kappa\xi)|^2 = \sinh^2(\alpha\kappa) + \sin^2(\kappa\xi) \le \cosh^2(\alpha\kappa)$.)

---

## 5. The Corner Near $(\lambda, \ell) = (0, 0)$: Dual Pairing and Parabolic-Ray Cauchy

### 5.1. Exact Jordan pair and dual-pairing splitting

Fix $\kappa > 0$ and work in physical time $t$ with $T = \kappa/s$, $\xi_n(t) = \kappa n - s t$, $H(x) = \operatorname{sech}^2 x$, $V_n(t) = 1 + s^2 H(\xi_n)$, $f_n(t) = \log\cosh\xi_n$, and $R_n(t) = (\Delta_n f)_n(t) = \log V_n(t)$, so $\ddot f_n = s^2 H(\xi_n) = V_n - 1$ and $\ddot w = (\Delta_n - \ell)(Vw)$. Write $M_{\kappa,\ell}^{(t)}$ for the physical-time relative map from $t = 0$ to $t = T$ followed by $L$. Define $p_n = \partial_t R_n$ and $q_{1,n} = \partial_\kappa R_n$ (at fixed $n, t$), and put $\gamma = -T'(\kappa) = (\kappa C - s)/s^2 > 0$.

**Lemma 5.1 (Jordan pair and exact small-$\ell$ splitting).** *Let $\kappa > 0$ and $\alpha \in (0, 2)$, and set $r = e^{\alpha\kappa} \in (1, e^{2\kappa})$.*

1. *The pairs $\mathbf{p}(t) = (p(t), \dot p(t))$ and $\mathbf{q}_1(t) = (q_1(t), \dot q_1(t))$ lie in $X_{2,r} \cap X_{\infty,r}$, solve $\ddot w = \Delta_n(Vw)$, have $\mathbf{p}(0) \ne 0$, and satisfy $M_{\kappa,0}^{(t)} \mathbf{p}(0) = \mathbf{p}(0)$ and $M_{\kappa,0}^{(t)} \mathbf{q}_1(0) = \mathbf{q}_1(0) + \gamma \mathbf{p}(0)$.*
2. *Suppose $\mathcal{G}_{\mathrm{full}}(0, 0)$ is invertible at $(\kappa, \alpha)$ for some real vectors $u_0, v_0 \in \operatorname{ran} P_N$. Then $\mu = 1$ has algebraic multiplicity $2$ for $M_{\kappa,0}^{(t)}$ on $X_{2,r}$, and for all sufficiently small $\ell > 0$, $M_{\kappa,\ell}^{(t)}|_{X_{2,r}}$ has an eigenvalue $\mu_+(\ell) = e^{\kappa \lambda_{\tau,+}(\ell)}$ with*
   $$
   \lambda_{\tau,+}(\ell) = i b_\kappa \sqrt{\ell} - a_\kappa \ell + O(\ell^{3/2}), \qquad
   b_\kappa^2 = \frac{\kappa\coth\kappa - 1}{3\kappa^2} > 0, \qquad
   2 a_\kappa = \frac{2\coth\kappa}{3\kappa} > 0. \tag{5.1}
   $$
3. *Consequently, expanding $g_{\mathrm{full}}(L, d) = \sum_{j,m \ge 0} c_{jm} L^j d^m$ near $(0, 0)$, we have $c_{jm} \in \mathbb{R}$,*
   $$
   c_{00} = c_{10} = 0, \qquad c_{01} = b_\kappa^2 c_{20}, \qquad c_{11} - b_\kappa^2 c_{30} = 2 a_\kappa c_{20}, \tag{5.2}
   $$
   *where in the unscaled variables $(L, d) = (\lambda_\tau, \ell)$, $(b_\kappa^2, 2a_\kappa)$ are as in (5.1), and in the scaled variables $(L, d) = (\Lambda, \delta)$ (for $\kappa \in (0, 1]$),*
   $$
   b_{\kappa,\mathrm{sc}}^2 = \frac{\operatorname{sinhc}(\kappa)}{3}\,\frac{\kappa\cosh\kappa - \sinh\kappa}{\kappa^3}, \qquad
   2 a_{\kappa,\mathrm{sc}} = \frac{2\cosh\kappa}{3}. \tag{5.3}
   $$

*Proof.* For (1), differentiating $\ddot R_n = \Delta_n(e^{R_n})$ in $t$ and in $\kappa$ shows that $p$ and $q_1$ solve $\ddot w = \Delta_n(Vw)$. Since $H(\xi_n) = O(e^{-2\kappa|n|})$, we have $|p_n|, |\dot p_n| = O(e^{-2\kappa|n|})$ and $|q_{1,n}|, |\dot q_{1,n}| = O((1 + |n|)e^{-2\kappa|n|})$ uniformly on $[0, T]$; as $r < e^{2\kappa}$, both pairs lie in $X_{2,r} \cap X_{\infty,r}$. Also $p_1(0) = 2s^3 \operatorname{sech}^2(\kappa)\tanh(\kappa)/(1 + s^2\operatorname{sech}^2\kappa) > 0$. Since $\xi_{n+1}(t + T) = \xi_n(t)$, we have $R_{n+1}(t + T(\kappa); \kappa) = R_n(t; \kappa)$. Differentiating in $t$ gives $p_{n+1}(t + T) = p_n(t)$; differentiating in $\kappa$ gives $q_{1,n+1}(t + T) + T'(\kappa) p_{n+1}(t + T) = q_{1,n}(t)$, i.e., $q_{1,n+1}(t + T) = q_{1,n}(t) + \gamma p_n(t)$; differentiating once more in $t$ gives the velocity identities. Note $\kappa C - s = \sum_{j=1}^\infty \frac{2j\,\kappa^{2j+1}}{(2j+1)!} > 0$, so $\gamma > 0$.

For (2), following the dual-pairing calculation of [2, §4] (adapted to arbitrary $\alpha \in (0, 2)$ and without using the Bäcklund step of [2, §3]), set
$$
A_n(t) = -s(1 + \tanh\xi_n) = \partial_t f_n - s, \qquad
B_n(t) = (n - Ct)(1 + \tanh\xi_n) = \partial_\kappa f_n + (n - Ct).
$$
Then $\dot A_n = s^2 H(\xi_n) = V_n - 1$, $\ddot A_n = V_n p_n$, $\Delta_n A = p$, $\dot B_n = -C(1 + \tanh\xi_n) - s(n - Ct) H(\xi_n)$, $\ddot B_n = V_n q_1$, and $\Delta_n B = q_1$. As $n \to +\infty$, $|A_n|, |\dot B_n| = O(1)$, $|B_n| = O(n)$, $|\dot A_n| = O(e^{-2\kappa n})$, while $r^{-n} = e^{-\alpha\kappa n}$ decays exponentially since $\alpha > 0$. As $n \to -\infty$, $1 + \tanh\xi_n = 2e^{2\xi_n}/(1 + e^{2\xi_n}) = O(e^{-2\kappa|n|})$, so $r^{-n}(|A_n| + |\dot A_n| + |B_n| + |\dot B_n|) = O((1 + |n|)e^{-(2-\alpha)\kappa|n|})$, which is square-summable since $\alpha < 2$. Hence for $D \in \{A, B\}$, the linear functional $\omega_D(t)(w, \dot w) = \sum_{n\in\mathbb{Z}} (D_n(t)\dot w_n - \dot D_n(t) w_n)$ is bounded on $X_{2,r}$ uniformly in $t \in [0, T]$.

Recall the discrete Green identity $\sum_{n=-N_0}^{N_0} (F_n \Delta_n G_n - (\Delta_n F_n) G_n) = [F_n G_{n+1} - F_{n+1} G_n]_{n=-N_0-1}^{n=N_0}$. For any solution $\mathbf{w}(t)$ of $\ddot w = \Delta_n(Vw)$ in $X_{2,r}$, $\frac{d}{dt}\omega_D(t)(\mathbf{w}(t)) = \sum_n (D_n \Delta_n(Vw)_n - (\Delta_n D_n) V_n w_n) = 0$, because $|D_n V_{n+1} w_{n+1}| = r^{-1}(r^{-n}|D_n|)(r^{n+1}|V_{n+1} w_{n+1}|) \to 0$ as $|n| \to \infty$ (and similarly for $D_{n+1} V_n w_n$). Next, since $1 - CT = -(\kappa C - s)/s = -s\gamma$, we have $A_{n+1}(t + T) = A_n(t)$ and $B_{n+1}(t + T) = B_n(t) + \gamma A_n(t)$, and likewise for $\dot A, \dot B$. Thus for every $x \in X_{2,r}$, with $U(t)$ the $\ell = 0$ physical-time evolution from $0$ to $t$,
$$
\omega_A(0)(M_{\kappa,0}^{(t)} x) = \omega_A(T)(U(T) x) = \omega_A(0)(x), \qquad
\omega_B(0)(M_{\kappa,0}^{(t)} x) = \omega_B(0)(x) - \gamma\,\omega_A(0)(x).
$$

We evaluate the four pairings at any $t$ using the discrete Green identity:
- $\omega_A(\mathbf{p}) = \lim_{N_0\to\infty} [A_n \dot A_{n+1} - A_{n+1}\dot A_n]_{-N_0-1}^{N_0} = 0$, since $A$ is bounded and $\dot A_n \to 0$.
- $\omega_A(\mathbf{q}_1) + \omega_B(\mathbf{p}) = \lim_{N_0\to\infty} [A_n \dot B_{n+1} - A_{n+1}\dot B_n + B_n \dot A_{n+1} - B_{n+1}\dot A_n]_{-N_0-1}^{N_0} = 0$, since as $n \to +\infty$, $A_n \to -2s$, $\dot B_n \to -2C$, and $B_n \dot A_{n+1} = O(n e^{-2\kappa n}) \to 0$, while all terms vanish as $n \to -\infty$. Thus $\omega_B(\mathbf{p}) = -d_0$ where $d_0 := \omega_A(\mathbf{q}_1)$.
- $b_0 := \omega_B(\mathbf{q}_1) = \lim_{N_0\to\infty} [B_n \dot B_{n+1} - B_{n+1}\dot B_n]_{-N_0-1}^{N_0} = 4C$, since as $n \to +\infty$, $B_n = 2(n - Ct) + O(n e^{-2\kappa n})$ and $\dot B_n = -2C + O(n e^{-2\kappa n})$, giving $(B_n - B_{n+1})(-2C) + o(1) = 4C$.
- To find $d_0$, set $u_n^* = \tanh\xi_n$. From $s/C = \tanh\kappa = (u_{n+1}^* - u_n^*)/(1 - u_n^* u_{n+1}^*)$ we get $(C/s)(u_{n+1}^* - u_n^*) = 1 - u_n^* u_{n+1}^*$, hence $(u_{n+1}^* - u_n^*)^2 = 2(C/s)(u_{n+1}^* - u_n^*) - H(\xi_n) - H(\xi_{n+1})$. Since $\dot f_n = -s u_n^*$,
  $$
  \tfrac{1}{2}(\dot f_{n+1} - \dot f_n)^2 + V_n - 1 = sC(u_{n+1}^* - u_n^*) + \tfrac{1}{2}s^2\bigl(H(\xi_n) - H(\xi_{n+1})\bigr),
  $$
  which telescopes to $2sC$, while $\sum_{n=-N_0}^{N_0} R_n = (f_{N_0+1} - f_{N_0}) - (f_{-N_0} - f_{-N_0-1}) \to 2\kappa$. Thus $\mathcal{H}(\kappa) := \sum_{n\in\mathbb{Z}} \bigl(\frac{1}{2}(\dot f_{n+1} - \dot f_n)^2 + e^{R_n} - 1 - R_n\bigr) = 2sC - 2\kappa$, so $\mathcal{H}'(\kappa) = 2(C^2 + s^2) - 2 = 4s^2$. Differentiating termwise (justified by locally uniform $O((1+|n|)e^{-2\kappa|n|})$ bounds), using $\partial_\kappa \dot f_n = \dot B_n + C$ (the constant $C$ cancels in $\dot B_{n+1} - \dot B_n$), and summing by parts twice (boundary terms vanish since $\dot f_{n+1} - \dot f_n \to 0$, $\dot B$ is bounded, and $A_n \dot B_{n+1} - A_{n+1}\dot B_n \to 0$),
  $$
  4s^2 = \sum_{n\in\mathbb{Z}} \bigl((\dot f_{n+1} - \dot f_n)(\dot B_{n+1} - \dot B_n) + (V_n - 1) q_{1,n}\bigr)
  = \sum_{n\in\mathbb{Z}} \bigl(-(\Delta_n A_n)\dot B_n + \dot A_n q_{1,n}\bigr)
  = -\omega_A(\mathbf{q}_1),
  $$
  so $d_0 = -4s^2$.

Now, since $\mathcal{G}_{\mathrm{full}}(0, 0)$ is invertible, Lemmas 3.1(2) and 4.5(4) give $\dim\ker(M_{\kappa,0}^{(t)} - I) \le 1$, so $\ker(M_{\kappa,0}^{(t)} - I) = \mathbb{C}\mathbf{p}(0)$. Since $(M_{\kappa,0}^{(t)} - I)\mathbf{q}_1(0) = \gamma\mathbf{p}(0)$ with $\gamma > 0$, $\ker((M_{\kappa,0}^{(t)} - I)^2) = \operatorname{span}\{\mathbf{p}(0), \mathbf{q}_1(0)\}$. If $(M_{\kappa,0}^{(t)} - I) z = c_1 \mathbf{p}(0) + c_2 \mathbf{q}_1(0)$, applying $\omega_A(0)$ yields $0 = c_2 d_0 = -4s^2 c_2$, so $c_2 = 0$ and $z \in \ker((M_{\kappa,0}^{(t)} - I)^2)$. Thus $\bigcup_{m \ge 1} \ker((M_{\kappa,0}^{(t)} - I)^m) = \operatorname{span}\{\mathbf{p}(0), \mathbf{q}_1(0)\}$ has dimension $2$.

Put $\mathbf{P}(t) = (\mathbf{p}(t), \mathbf{q}_1(t))$ and $\mathbf{D}(t) = \begin{pmatrix} (b_0/d_0^2)\omega_A(t) - \omega_B(t)/d_0 \\ \omega_A(t)/d_0 \end{pmatrix}$. Then $\mathbf{D}(t)\mathbf{P}(t) = I_2$, $\mathbf{D}(t) U(t) = \mathbf{D}(0)$, and $\mathbf{D}(0) M_{\kappa,0}^{(t)} = J \mathbf{D}(0)$ with $J = \begin{pmatrix} 1 & \gamma \\ 0 & 1 \end{pmatrix}$. By Lemmas 2.1 and 2.2(2), $\mu = 1$ is an isolated eigenvalue of $M_{\kappa,0}^{(t)}$; let $Q_\ell$ be the Riesz projection of $M_{\kappa,\ell}^{(t)}$ over a small circle $|\mu - 1| = \eta$ containing no other spectrum of $M_{\kappa,0}^{(t)}$. Since $\Pi_0 := \mathbf{P}(0)\mathbf{D}(0)$ commutes with $M_{\kappa,0}^{(t)}$, it commutes with $Q_0$, and $\operatorname{ran}\Pi_0 = \operatorname{ran} Q_0$, so $\Pi_0 = Q_0 \Pi_0 = \Pi_0 Q_0 = Q_0$. Since $\ell \mapsto M_{\kappa,\ell}^{(t)}$ is holomorphic (and real on real $\ell$), for small $|\ell|$ we have $\operatorname{rank} Q_\ell = 2$ and $\mathbf{D}(0) Q_\ell \mathbf{P}(0)$ is invertible; set $\mathbf{P}_\ell = Q_\ell \mathbf{P}(0)(\mathbf{D}(0) Q_\ell \mathbf{P}(0))^{-1}$, so $\mathbf{D}(0)\mathbf{P}_\ell = I_2$, $\mathbf{P}_0 = \mathbf{P}(0)$, $\mathbf{D}(0)\mathbf{P}_0' = 0$, and $M_{\kappa,\ell}^{(t)} \mathbf{P}_\ell = \mathbf{P}_\ell \mathcal{A}_\ell$ with $\mathcal{A}_\ell = \mathbf{D}(0) M_{\kappa,\ell}^{(t)} \mathbf{P}_\ell$. Differentiating at $\ell = 0$ and using $\mathbf{D}(0) M_{\kappa,0}^{(t)} \mathbf{P}_0' = J \mathbf{D}(0)\mathbf{P}_0' = 0$ together with Duhamel's formula $\partial_\ell M_{\kappa,\ell}^{(t)}|_{\ell=0} = M_{\kappa,0}^{(t)} \int_0^T U(t)^{-1} \begin{pmatrix} 0 & 0 \\ -V(t) & 0 \end{pmatrix} U(t)\,dt$ gives
$$
\mathcal{A}_\ell = J + \ell J Z + O(\ell^2), \qquad
Z = \int_0^T \mathbf{D}(t) \begin{pmatrix} 0 & 0 \\ -V(t) & 0 \end{pmatrix} \mathbf{P}(t)\,dt.
$$
Compute the two required integrals (both summable uniformly in $t \in [0, T]$ by $O((1+|n|)e^{-2\kappa|n|})$ decay):
- $I_* := \int_0^T \sum_n A_n V_n p_n\,dt = \sum_n [A_n \dot A_n]_0^T - \int_0^T \sum_n \dot A_n^2\,dt = -s^4 \int_0^T \sum_n H(\kappa n - st)^2\,dt = -s^3 \int_{\mathbb{R}} \operatorname{sech}^4 x\,dx = -\frac{4}{3}s^3$, since $A_{n+1}(T)\dot A_{n+1}(T) = A_n(0)\dot A_n(0)$ and $A\dot A \in \ell^1$.
- $B_* := \int_0^T \sum_n (B_n V_n p_n - A_n V_n q_{1,n})\,dt = \lim_{N_0\to\infty} \sum_{n=-N_0}^{N_0} \bigl(G_n(T) - G_n(0)\bigr)$, where $G_n = B_n \dot A_n - A_n \dot B_n$. Since $G_{n+1}(T) = (B_n(0) + \gamma A_n(0))\dot A_n(0) - A_n(0)(\dot B_n(0) + \gamma \dot A_n(0)) = G_n(0)$, the sum telescopes to $G_{-N_0-1}(0) - G_{N_0}(0) \to 0 - \bigl(0 - (-2s)(-2C)\bigr) = 4sC$.

Hence $Z_{21} = -I_*/d_0$ and $\operatorname{tr} Z = -(b_0/d_0^2) I_* + B_*/d_0$, giving
$$
\gamma Z_{21} = -\frac{\kappa C - s}{s^2}\cdot\frac{-4s^3/3}{-4s^2} = -\frac{\kappa\coth\kappa - 1}{3}, \qquad
\operatorname{tr} Z = -\frac{4C}{16 s^4}\!\left(-\frac{4s^3}{3}\right) + \frac{4sC}{-4s^2} = -\frac{2\coth\kappa}{3}.
$$
For real $\ell > 0$, $\mathcal{A}_\ell = J(I_2 + \ell Z + O(\ell^2))$ is real with $\det \mathcal{A}_\ell = 1 + \ell\operatorname{tr} Z + O(\ell^2)$ and $\operatorname{tr} \mathcal{A}_\ell = 2 + \ell(\operatorname{tr} Z + \gamma Z_{21}) + O(\ell^2)$, so its discriminant is $(\operatorname{tr}\mathcal{A}_\ell)^2 - 4\det\mathcal{A}_\ell = 4\gamma Z_{21}\ell + O(\ell^2) < 0$ for small $\ell > 0$. Its eigenvalues are therefore a complex conjugate pair $\mu_\pm(\ell)$ with $\operatorname{Re}\mu_+ = 1 + O(\ell)$, $\operatorname{Im}\mu_+ = \sqrt{-\gamma Z_{21}}\,\sqrt{\ell} + O(\ell^{3/2})$, and $|\mu_+|^2 = \det\mathcal{A}_\ell = 1 + \ell\operatorname{tr} Z + O(\ell^2)$. Taking the principal logarithm $\lambda_{\tau,+} = \kappa^{-1}\log\mu_+$ gives $\operatorname{Re}\lambda_{\tau,+} = (2\kappa)^{-1}\log|\mu_+|^2 = -\frac{\coth\kappa}{3\kappa}\ell + O(\ell^2)$ and $\operatorname{Im}\lambda_{\tau,+} = \kappa^{-1}\arg\mu_+ = b_\kappa\sqrt{\ell} + O(\ell^{3/2})$, proving (5.1).

For (3), since $\inf_\xi |D_{\mathrm{un}}(0, 0, \xi)| > 0$ and $|D_{\mathrm{un}}| \sim \xi^2$ as $|\xi| \to \infty$, $(L, d) \mapsto m(L, d, \cdot)$ is holomorphic into $L^\infty(\mathbb{R})$ on a small open polydisk around $(0, 0)$, so $\mathcal{G}_{\mathrm{full}}(L, d)$ and hence $g_{\mathrm{full}}(L, d)$ are jointly holomorphic near $(0, 0)$. Because $m(\bar L, \bar d, -\xi) = \overline{m(L, d, \xi)}$, $e_n$ are real, and $u_0, v_0$ are real, $\mathcal{G}_{\mathrm{full}}(\bar L, \bar d)$ is the complex conjugate of $\mathcal{G}_{\mathrm{full}}(L, d)$, so $g_{\mathrm{full}}(\bar L, \bar d) = \overline{g_{\mathrm{full}}(L, d)}$ and $c_{jm} \in \mathbb{R}$. For sufficiently small $\ell = \varepsilon^2 > 0$, Lemmas 3.1(2) and 4.5(4) give $g_{\mathrm{full}}(\lambda_{\tau,+}(\varepsilon^2), \varepsilon^2) = 0$. Expanding as $\varepsilon \to 0^+$:
- at order $\varepsilon^0$: $c_{00} = 0$;
- at order $\varepsilon^1$: $i b_\kappa c_{10} = 0$, so $c_{10} = 0$ (as $b_\kappa > 0$);
- at order $\varepsilon^2$ (using $c_{10} = 0$): $c_{01} - b_\kappa^2 c_{20} = 0$;
- at order $\varepsilon^3$ (using $c_{10} = 0$, so the $O(\varepsilon^3)$ remainder in $\lambda_{\tau,+}$ enters $c_{20}\lambda_{\tau,+}^2$ only at $O(\varepsilon^4)$): $i b_\kappa(c_{11} - b_\kappa^2 c_{30} - 2 a_\kappa c_{20}) = 0$, giving (5.2).

For $\kappa \in (0, 1]$, substituting $\Lambda_+ = (s/\kappa^3)\lambda_{\tau,+}$ and $\ell = \kappa^4\delta$ gives $b_{\kappa,\mathrm{sc}}^2 = (s/\kappa)^2 b_\kappa^2 = \frac{s}{\kappa}\frac{\kappa C - s}{3\kappa^3}$ and $2a_{\kappa,\mathrm{sc}} = s\kappa \cdot 2a_\kappa = \frac{2C}{3}$, which is (5.3). $\square$

### 5.2. Parabolic-ray Cauchy exclusion (Part A1)

**Lemma 5.2 (Parabolic-ray Cauchy test).** *Fix $\kappa > 0$, $\alpha \in (0, 2)$, real $u_0, v_0 \in \operatorname{ran} P_N$, $R_L, R_d > 0$, and $s_0 \in (0, 1)$. Set $w_0 = s_0 R_L$, $d_0 = s_0^2 R_d$, $q_s = s_0^2/(1 - s_0^2)$, and $\Sigma = (\{R_L\} \times [0, R_d]) \cup ([0, R_L] \times \{R_d\})$. Suppose that for every $(a, b) \in \Sigma$ and every $z \in \mathbb{C}$ with $|z| \le 1$ and $\operatorname{Re} z \ge 0$, $\inf_\xi |D(iza, z^2 b, \xi)| > 0$ and $\mathcal{G}_{\mathrm{full}}(iza, z^2 b)$ is invertible.*

1. *For every $(a, b) \in \Sigma$, $h_{a,b}(z) := g_{\mathrm{full}}(iza, z^2 b)$ is holomorphic on an open neighborhood of $\{|z| \le 1\}$, satisfies $h_{a,b}(-\bar z) = \overline{h_{a,b}(z)}$, and expands as $h_{a,b}(z) = \sum_{n=2}^\infty h_n z^n$ with $h_{2p} \in \mathbb{R}$, $h_{2p+1} \in i\mathbb{R}$, $h_2 = c_{20}(b_\kappa^2 b - a^2)$, and $h_3 = i\bigl(2a_\kappa c_{20} a b + a c_{30}(b_\kappa^2 b - a^2)\bigr)$. If $M_{a,b} \ge \sup_{\theta \in [-\pi/2, \pi/2]} |h_{a,b}(e^{i\theta})|$, then $|h_n| \le M_{a,b}$ for all $n \ge 2$.*
2. *If $M_d \ge \sup_{\theta \in [0, \pi/2]} |g_{\mathrm{full}}(0, e^{2i\theta} R_d)|$ and $M_0 \ge \sup_{\theta \in [-\pi/2, \pi/2]} |g_{\mathrm{full}}(i e^{i\theta} R_L, 0)|$, then*
   $$
   |c_{01}| R_d \ge 2\bigl|\operatorname{Re}\bigl(g_{\mathrm{full}}(0, R_d/4) - g_{\mathrm{full}}(0, -R_d/4)\bigr)\bigr| - \frac{M_d}{15}, \tag{5.4}
   $$
   $$
   |c_{30}| R_L^3 \le \min\!\left(M_0,\; 8\bigl|\operatorname{Im} g_{\mathrm{full}}(i R_L/2, 0)\bigr| + \frac{M_0}{3}\right). \tag{5.5}
   $$
3. *Let $0 < c_{20,\mathrm{lo}} \le |c_{20}| = |c_{01}|/b_\kappa^2$ and $c_{30,\mathrm{up}} \ge |c_{30}|$. If for every $(a, b) \in \Sigma$ either*
   $$
   c_{20,\mathrm{lo}}\,|b_\kappa^2 b - a^2| > M_{a,b}\, q_s
   \qquad \text{or} \qquad
   2 a_\kappa c_{20,\mathrm{lo}}\, a b > \left(\frac{a\, c_{30,\mathrm{up}}}{c_{20,\mathrm{lo}}} + 1\right) q_s M_{a,b}, \tag{5.6}
   $$
   *then $g_{\mathrm{full}}(iw, d) \ne 0$ for all $(w, d) \in [0, w_0] \times (0, d_0]$.*

*Proof.* For (1), since $(i(-\bar z) a, (-\bar z)^2 b) = (\overline{iza}, \overline{z^2 b})$, complex conjugation extends invertibility of $\mathcal{G}_{\mathrm{full}}$ and $\inf_\xi |D| > 0$ to all $|z| \le 1$, and by openness of invertibility (and compactness of $\{|z| \le 1\}$) to an open neighborhood of $\{|z| \le 1\}$. It also gives $h_{a,b}(-\bar z) = \overline{h_{a,b}(z)}$, so $(-1)^n h_n = \overline{h_n}$, i.e., $h_{2p} \in \mathbb{R}$ and $h_{2p+1} \in i\mathbb{R}$, and $\sup_{|z|=1} |h_{a,b}(z)| = \sup_{\theta \in [-\pi/2, \pi/2]} |h_{a,b}(e^{i\theta})| \le M_{a,b}$. Cauchy's inequality on $|z| = 1$ gives $|h_n| \le M_{a,b}$. By (5.2), $h_0 = c_{00} = 0$, $h_1 = i a c_{10} = 0$, $h_2 = c_{01} b - c_{20} a^2 = c_{20}(b_\kappa^2 b - a^2)$, and $h_3 = i(c_{11} a b - c_{30} a^3) = i\bigl(ab(c_{11} - b_\kappa^2 c_{30}) + a c_{30}(b_\kappa^2 b - a^2)\bigr) = i\bigl(2a_\kappa c_{20} ab + a c_{30}(b_\kappa^2 b - a^2)\bigr)$.

For (2), applying the hypothesis at $(0, R_d) \in \Sigma$ shows $\zeta \mapsto g_{\mathrm{full}}(0, \zeta R_d) = \sum_{m=1}^\infty c_{0m} R_d^m \zeta^m$ is holomorphic on a neighborhood of $\{|\zeta| \le 1\}$, and by conjugation its supremum on $|\zeta| = 1$ equals $\sup_{\theta \in [0, \pi/2]} |g_{\mathrm{full}}(0, e^{2i\theta} R_d)| \le M_d$, so $|c_{0m}| R_d^m \le M_d$. At $\zeta = \pm 1/4$, $\frac{1}{2(1/4)}\bigl(g_{\mathrm{full}}(0, R_d/4) - g_{\mathrm{full}}(0, -R_d/4)\bigr) = c_{01} R_d + \sum_{p=1}^\infty c_{0,2p+1} R_d^{2p+1} 4^{-2p}$, and $\sum_{p=1}^\infty 4^{-2p} = 1/15$, giving (5.4). At $(R_L, 0) \in \Sigma$, $h_{R_L, 0}(z)$ has $h_3 = -i c_{30} R_L^3$, so $|c_{30}| R_L^3 \le M_0$, and at $z = 1/2$, $\operatorname{Im} h_{R_L, 0}(1/2) = -c_{30} R_L^3 / 8 + \sum_{p=2}^\infty (\operatorname{Im} h_{2p+1}) 2^{-(2p+1)}$; multiplying by $8$ and using $\sum_{p=2}^\infty 2^{-(2p-2)} = 1/3$ gives (5.5).

For (3), take $(w, d) \in [0, w_0] \times (0, d_0]$ and set $\sigma = \max(w/R_L, \sqrt{d/R_d}) \in (0, s_0]$, $a = w/\sigma$, and $b = d/\sigma^2$. Then $(a, b) \in \Sigma$ and $g_{\mathrm{full}}(iw, d) = h_{a,b}(\sigma)$. Suppose for contradiction that $h_{a,b}(\sigma) = 0$. From $\operatorname{Re} h_{a,b}(\sigma) = 0$,
$$
c_{20,\mathrm{lo}}\,|b_\kappa^2 b - a^2| \le |h_2| \le \sum_{p=2}^\infty |h_{2p}| \sigma^{2p-2} \le M_{a,b} \frac{\sigma^2}{1 - \sigma^2} \le M_{a,b}\, q_s,
$$
contradicting the first inequality of (5.6). Otherwise, $|b_\kappa^2 b - a^2| \le M_{a,b} q_s / c_{20,\mathrm{lo}}$, and from $\operatorname{Im} h_{a,b}(\sigma) = 0$,
$$
2 a_\kappa c_{20,\mathrm{lo}}\, a b \le |2 a_\kappa c_{20} a b|
\le a |c_{30}|\,|b_\kappa^2 b - a^2| + \sum_{p=2}^\infty |h_{2p+1}| \sigma^{2p-2}
\le \left(\frac{a\, c_{30,\mathrm{up}}}{c_{20,\mathrm{lo}}} + 1\right) q_s M_{a,b},
$$
contradicting the second inequality of (5.6). $\square$

In `circle_sup_rec`, on an arc $\theta \in [\theta_0, \theta_1]$ with midpoint $\theta_m$, $\Delta\theta = \theta - \theta_m$, and $(a, b)$ centered at $(a_m, b_m)$ with $a_m, b_m \ge 0$, the linear part $g_L(L - L_0) + g_d(d - d_0)$ is also bounded using $e^{i\theta} = e^{i\theta_m}(1 + i\Delta\theta) + r_1$ ($|r_1| \le |\Delta\theta|^2/2$) and $e^{2i\theta} = e^{2i\theta_m}(1 + 2i\Delta\theta) + r_2$ ($|r_2| \le 2|\Delta\theta|^2$), so that $L(\theta, a) = i e^{i\theta_m} a_m - e^{i\theta_m} a_m \Delta\theta + i r_1 a_m + i e^{i\theta}(a - a_m)$ and $d(\theta, b) = e^{2i\theta_m} b_m + 2i e^{2i\theta_m} b_m \Delta\theta + r_2 b_m + e^{2i\theta}(b - b_m)$, grouping the $\Delta\theta$ coefficient $(2i e^{2i\theta_m} b_m g_d - e^{i\theta_m} a_m g_L)$ before taking moduli.

---

## 6. Large-$\kappa$ Schur Determinant, Scattering, and Five-Block Bounds

### 6.1. The $2 \times 2$ Schur determinant and multiplicity

For $\kappa_0 \ge 10$, fix the spatial weight $r = 16$ (note $1 < 16 < 2^{20} < e^{2\kappa_0}$) and velocity scale $\sigma > 0$. On $X_{\infty, r}$, introduce the equivalent scaled norm $\|x\|_{\infty, r, \sigma} = \sup_{n \in \mathbb{Z}} r^n \max(|w_n|, \sigma |w_n'|)$, and let $M_{r,\sigma}$ be the corresponding conjugated relative map on $\ell^\infty(\mathbb{Z}; \mathbb{C}^2)$ (with site norm $|\cdot|_\infty$). For complex $\kappa$ with $\operatorname{Re}\kappa \ge 10$ and complex $\ell$, $M_{r,\sigma}$ is defined by integrating (1.3) along the straight segment $\tau = \kappa u$, $u \in [-1/2, 1/2]$ (keeping $w' = \partial_\tau w$), followed by the weighted left shift $r^{-1} L$. Since $|\operatorname{Re}(\kappa(u - n))| \ge (\operatorname{Re}\kappa)(|n| - 1/2)$ for $n \ne 0$ and $|\operatorname{Im}(\kappa u)| \le 1/8 < \pi/2$ when $|\operatorname{Im}\kappa| \le 1/4$, the sequence $a(\kappa u)$ is bounded and holomorphic in $\kappa$ in $\ell^\infty(\mathbb{Z})$ (by uniform exponential decay of $\operatorname{sech}^2(\kappa(u - n))$ as $|n| \to \infty$), so $(\kappa, \ell) \mapsto M_{r,\sigma}$ is operator-norm holomorphic on $\{|\kappa - \kappa_0| \le r_\kappa\} \times \mathbb{C}$ (for $r_\kappa \in [0, 1/4]$, $\kappa_0 - r_\kappa \ge 10$).

Split $\ell^\infty(\mathbb{Z}; \mathbb{C}^2) = \mathbb{C}^2 \oplus \ell^\infty(\mathbb{Z} \setminus \{0\}; \mathbb{C}^2)$ (site $0$ versus $n \ne 0$) and write
$$
M_{r,\sigma} = \begin{pmatrix} C & P \\ R & H \end{pmatrix}, \qquad
S(z) = I_2 - z C - z^2 P (I - z H)^{-1} R, \qquad
f(z, \ell, \kappa) = \det S(z), \tag{6.1}
$$
whenever $|z|\,\|H\|_\infty < 1$. Note that changing $\sigma$ conjugates $M_{r,\sigma}$ by a block-diagonal similarity $\operatorname{diag}(1, \sigma'/\sigma)$ at every site, so $f(z, \ell, \kappa)$ is independent of $\sigma$; moreover $f(0, \ell, \kappa) = 1$, and $f(\bar z, \bar\ell, \bar\kappa) = \overline{f(z, \ell, \kappa)}$.

**Lemma 6.1 (Schur determinant, Jordan pairs, and simplicity).** *Suppose $z_{\max} \|H\|_\infty < 1$ ($z_{\max} \ge 1$).*

1. *For every $0 < |z_0| \le z_{\max}$ and $\mu_0 = 1/z_0$, $\mu_0$ is an eigenvalue of $M_{r,\sigma}$ if and only if $f(z_0) = 0$, with $\dim\ker(M_{r,\sigma} - \mu_0 I) = \dim\ker S(z_0)$.*
2. *If there exist $x_0, y$ with $x_0 \ne 0$, $M_{r,\sigma} x_0 = \mu_0 x_0$, and $(M_{r,\sigma} - \mu_0 I) y = x_0$, then $f(z_0) = f_z(z_0) = 0$. In particular, for every real $\kappa \ge 10$ with $\|H\|_\infty < 1$, $f(1, 0, \kappa) = f_z(1, 0, \kappa) = 0$.*
3. *Conversely, if $0 < |z_0| < 1$ is a simple zero of $f$ ($f(z_0) = 0$, $f_z(z_0) \ne 0$), then $\dim \bigcup_{m \ge 1} \ker((\mu_0 I - M_{r,\sigma})^m) = 1$.*

*Proof.* For (1), $(I - z_0 M_{r,\sigma})(x_0, x_1)^T = 0$ is equivalent to $x_1 = z_0 (I - z_0 H)^{-1} R x_0$ and $S(z_0) x_0 = 0$, giving a linear isomorphism $\ker(I - z_0 M_{r,\sigma}) \cong \ker S(z_0)$.

For (2), set $v(z) = x_0 - \frac{z - z_0}{z_0^2} y$. Direct expansion gives $(I - z M_{r,\sigma}) x_0 = -\frac{z - z_0}{z_0} x_0$ and $(I - z M_{r,\sigma}) y = -\frac{z - z_0}{z_0} y - z x_0$, so
$$
(I - z M_{r,\sigma}) v(z) = \frac{(z - z_0)^2}{z_0^2}\!\left(x_0 + \frac{y}{z_0}\right) = O\bigl((z - z_0)^2\bigr).
$$
Write $v(z) = (v_0(z), v_1(z))^T$; by (1), $v_0(z_0) \ne 0$ since $x_0 \ne 0$. Applying the bounded holomorphic row operator $\bigl(I_2,\; z P (I - z H)^{-1}\bigr)$ eliminates $v_1(z)$ and yields $S(z) v_0(z) = O((z - z_0)^2)$. Multiplying by the $2 \times 2$ adjugate $\operatorname{adj} S(z)$ gives $f(z) v_0(z) = O((z - z_0)^2)$, and since $v_0(z_0) \ne 0$, $f(z_0) = f_z(z_0) = 0$. At $\ell = 0$ and $z_0 = 1$, Lemmas 1.2 and 5.1(1) supply such a Jordan pair in $X_{\infty, r}$ (with $y = \gamma^{-1}\mathbf{q}_1(0)$).

For (3), if $\dim\ker S(z_0) = 2$ then $S(z_0) = 0$, so $S(z) = (z - z_0) T(z)$ and $f(z) = (z - z_0)^2 \det T(z)$, contradicting $f_z(z_0) \ne 0$. Thus $\dim\ker(M_{r,\sigma} - \mu_0 I) = 1$, and by (2) no vector $y$ satisfies $(M_{r,\sigma} - \mu_0 I) y \in \ker(M_{r,\sigma} - \mu_0 I) \setminus \{0\}$, so $\ker((M_{r,\sigma} - \mu_0 I)^m) = \ker(M_{r,\sigma} - \mu_0 I)$ for all $m \ge 1$. $\square$

### 6.2. Single-site scattering and the determinant $f_1$

For $d = 2 + \ell \in \mathbb{C}$, let $\Phi_0(\tau)$ be the fundamental matrix of $w'' + d\operatorname{sech}^2(\tau)\, w = 0$ in $(w, w')$ with $\Phi_0(0) = I_2$, let $F(\tau) = \begin{pmatrix} 1 & \tau \\ 0 & 1 \end{pmatrix}$, and define the interaction-picture matrix $\Psi(\tau) = F(-\tau)\Phi_0(\tau)$. Then $\Psi(0) = I_2$, $\det\Psi(\tau) = 1$, and
$$
\Psi'(\tau) = Q(\tau)\Psi(\tau), \qquad
Q(\tau) = d\operatorname{sech}^2(\tau)\begin{pmatrix} \tau & \tau^2 \\ -1 & -\tau \end{pmatrix}, \qquad
\|Q(\tau)\|_\infty \le |d|\,|\operatorname{sech}^2\tau|\,(1 + |\tau| + |\tau|^2). \tag{6.2}
$$
Since $\operatorname{sech}^2$ is even, with $J = \operatorname{diag}(1, -1)$ we have $\Phi_0(-\tau) = J\Phi_0(\tau) J$ and $F(\tau) = J F(-\tau) J$, hence $\Psi(-\tau) = J\Psi(\tau) J$. Because $\int_0^\infty \|Q(\tau)\|_\infty\,d\tau < \infty$, the limit $\Psi_\infty(d) = \lim_{\tau \to +\infty} \Psi(\tau)$ exists locally uniformly in $d \in \mathbb{C}$ (so is entire in $d$), has $\det\Psi_\infty = 1$, and $\lim_{\tau \to -\infty} \Psi(\tau) = J\Psi_\infty J$. Define the scattering matrix $\mathcal{S}(d) = \Psi_\infty J \Psi_\infty^{-1} J$, and note that for any $\tau$ in $|\operatorname{Im}\tau| < \pi/2$,
$$
\Phi_0(\tau, -\tau) = \Phi_0(\tau)\Phi_0(-\tau)^{-1} = F(\tau)\, M_{\mathrm{end}}(\tau)\, F(\tau), \qquad
M_{\mathrm{end}}(\tau) := \Psi(\tau) J \Psi(\tau)^{-1} J.
$$

**Lemma 6.2 (Exact scattering formula for $\mathcal{S}$ and $f_1$).** *For $d = 2 + \ell$ with $\operatorname{Re} d > 0$, set $\nu = \sqrt{\ell + 9/4} - 1/2$ (principal branch, so $\nu(\nu + 1) = d$ and $\nu \in [1, 2]$ for $\ell \in [0, 4]$), and define*
$$
\beta(\ell) = -\frac{2\sin(\pi\nu)}{\pi}, \qquad
\alpha_{\mathrm{sc}}(\ell) = \cos(\pi\nu) - \beta(\ell)\bigl(\gamma_{\mathrm{E}} + \psi(\nu + 1)\bigr), \tag{6.3}
$$
*where $\gamma_{\mathrm{E}} = -\psi(1)$ is Euler's constant and $\psi = \Gamma'/\Gamma$ is the digamma function. Then $\mathcal{S}(d) = \begin{pmatrix} \alpha_{\mathrm{sc}} & \gamma_{\mathrm{sc}} \\ \beta & \alpha_{\mathrm{sc}} \end{pmatrix}$ with $\alpha_{\mathrm{sc}}^2 - \beta\gamma_{\mathrm{sc}} = 1$. Setting $C_{\mathrm{sc}} = d^{-1}\bigl(F(\kappa) - F(\kappa/2)\mathcal{S}(d) F(\kappa/2)\bigr)$ and $f_1(z, \ell, \kappa) = \det(I_2 - z C_{\mathrm{sc}})$, we have*
$$
f_1(z, \ell, \kappa) = 1 - t_1(\kappa, \ell) z + p_1(\ell) z^2, \qquad
t_1 = t_0(\ell) - \kappa B(\ell), \quad
t_0 = \frac{2 - 2\alpha_{\mathrm{sc}}}{d}, \quad
B = \frac{\beta}{d}, \quad
p_1 = \frac{2 - 2\alpha_{\mathrm{sc}}}{d^2}. \tag{6.4}
$$
*In particular, $f_1(z, 0, \kappa) = (1 - z)^2$, $f_1(z, 4, \kappa) = 1$, and $B(\ell) > 0$ for all $\ell \in (0, 4)$.*

*Proof.* Writing $\Psi_\infty = (p_{ij})$ with $p_{11} p_{22} - p_{12} p_{21} = 1$, we have $J\Psi_\infty^{-1} J = \begin{pmatrix} p_{22} & p_{12} \\ p_{21} & p_{11} \end{pmatrix}$, so $\det\mathcal{S} = 1$ and $\mathcal{S}_{11} = \mathcal{S}_{22} = p_{11} p_{22} + p_{12} p_{21}$. Since both $\mathcal{S}(d)$ and the expressions in (6.3) are holomorphic on $\operatorname{Re} d > 0$ (where $\operatorname{Re}(\ell + 9/4) > 1/4$ and $\operatorname{Re}(\nu + 1) > 1$), by the identity theorem it suffices to prove $(\mathcal{S}_{11}, \mathcal{S}_{21}) = (\alpha_{\mathrm{sc}}, \beta)$ for $\nu \in (1, 2)$.

Set $u = (1 + e^{-2\tau})^{-1} \in (0, 1)$, so $du/d\tau = 2u(1 - u)$ and $\operatorname{sech}^2\tau = 4u(1 - u)$. For $c_n = \frac{(-\nu)_n (\nu + 1)_n}{(n!)^2}$ ($c_0 = 1$, $(a)_n = \prod_{j=0}^{n-1}(a + j)$), the recurrence $(n + 1)^2 c_{n+1} = (n - \nu)(n + \nu + 1) c_n = (n(n + 1) - d) c_n$ gives $|c_{n+1}/c_n| \to 1$, so $w(\tau) := \sum_{n=0}^\infty c_n u^n$ converges on $u \in (0, 1)$ and satisfies $u(1 - u) w_{uu} + (1 - 2u) w_u + d w = 0$, hence $w'' + d\operatorname{sech}^2(\tau) w = 0$. As $\tau \to -\infty$, $u = O(e^{2\tau})$, so $F(-\tau)(w(\tau), w'(\tau))^T = (1, 0)^T + O(|\tau| e^{2\tau}) \to (1, 0)^T$. Therefore $(w(\tau), w'(\tau))^T = \Phi_0(\tau)(J\Psi_\infty J)^{-1}(1, 0)^T$, and $F(-\tau)(w(\tau), w'(\tau))^T \to \mathcal{S}(1, 0)^T = (\mathcal{S}_{11}, \mathcal{S}_{21})^T$ as $\tau \to +\infty$. Since $w(\tau) = O(1 + |\tau|)$, $|w''(\tau)| = O(\tau e^{-2\tau})$, so $|w'(\tau) - \mathcal{S}_{21}| = O(\tau e^{-2\tau})$ and hence $w(\tau) = \mathcal{S}_{11} + \mathcal{S}_{21}\tau + o(1)$ as $\tau \to +\infty$.

First establish Gauss's summation for $G(\varepsilon; \nu) := \sum_{n=0}^\infty c_n \frac{n!}{(1 + \varepsilon)_n}$ at any fixed $\varepsilon > 0$. For any $\nu \in \mathbb{C}$, put $\tilde r_n = n c_n$; then $\tilde r_{n+1}/\tilde r_n = 1 - \frac{\nu(\nu+1)}{n(n+1)}$, so $|\tilde r_n|$ is bounded uniformly on compact $\nu$-sets (since $\sum_{n \ge 1} (n(n+1))^{-1} < \infty$). Also $\frac{n!}{(1+\varepsilon)_n} = \prod_{k=1}^n (1 + \varepsilon/k)^{-1} \le C_\varepsilon n^{-\varepsilon}$ (using $\log(1 + \varepsilon/k) \ge \varepsilon/(k + \varepsilon)$). Hence $G(\varepsilon; \nu)$ converges uniformly on compact subsets of $\mathbb{C}$ and is entire in $\nu$. For $\nu \in (-1, 0)$, we have $0 < \nu + 1 < 1 + \varepsilon$ and $(-\nu)_n \ge 0$; substituting Euler's beta integral $\frac{(\nu+1)_n}{(1+\varepsilon)_n} = \frac{\Gamma(1+\varepsilon)}{\Gamma(\nu+1)\Gamma(\varepsilon-\nu)}\int_0^1 t^{\nu+n}(1 - t)^{\varepsilon-\nu-1}\,dt$ and applying Tonelli's theorem with $\sum_{n=0}^\infty \frac{(-\nu)_n}{n!} t^n = (1 - t)^\nu$ yields
$$
G(\varepsilon; \nu) = \frac{\Gamma(1 + \varepsilon)}{\Gamma(\nu + 1)\Gamma(\varepsilon - \nu)} \int_0^1 t^\nu (1 - t)^{\varepsilon - 1}\,dt
= \frac{\Gamma(1 + \varepsilon)\Gamma(\varepsilon)}{\Gamma(1 + \nu + \varepsilon)\Gamma(\varepsilon - \nu)}.
$$
Since $1/\Gamma$ is entire, the identity theorem extends this formula to all $\nu \in \mathbb{C}$.

Now fix $\nu \in (1, 2)$. By Euler's reflection formula, $\Gamma(-\nu)\Gamma(\nu + 1) = -\pi/\sin(\pi\nu) = 2/\beta > 0$, so $c_n > 0$ for $n \ge 2$. For $n \ge 3$, $0 < d/(n(n+1)) < 1/2$, so $\tilde r_{n+1} = \tilde r_n(1 - d/(n(n+1)))$ is positive, strictly decreasing, and converges to some limit $L_* \ge 0$ with $0 \le \tilde r_n - L_* = \sum_{k=n}^\infty \tilde r_k \frac{d}{k(k+1)} \le \tilde r_3 d / n$. Setting $\delta_n = c_n - L_*/n$ for $n \ge 1$, we have $\delta_n = O(n^{-2})$, so $\sum_{n=1}^\infty |\delta_n| < \infty$. For $\varepsilon > 0$, the identity $\frac{(n-1)!}{(\varepsilon)_n} - \frac{n!}{(\varepsilon)_{n+1}} = \frac{(n-1)!}{(1+\varepsilon)_n}$ telescopes to $\sum_{n=1}^\infty \frac{(n-1)!}{(1+\varepsilon)_n} = \frac{1}{\varepsilon}$ (since $\frac{n!}{(\varepsilon)_{n+1}} = \frac{1}{\varepsilon}\frac{n!}{(1+\varepsilon)_n} \to 0$). Thus
$$
G(\varepsilon; \nu) = 1 + \frac{L_*}{\varepsilon} + \sum_{n=1}^\infty \delta_n \frac{n!}{(1 + \varepsilon)_n}.
$$
Since $0 < n!/(1 + \varepsilon)_n \le 1$ and $n!/(1 + \varepsilon)_n \to 1$ as $\varepsilon \to 0^+$, dominated convergence shows the sum tends to $\sum_{n=1}^\infty \delta_n$. On the other hand, $\varphi(\varepsilon) := \varepsilon G(\varepsilon; \nu) = \frac{\Gamma(1+\varepsilon)^2}{\Gamma(1+\nu+\varepsilon)\Gamma(-\nu+\varepsilon)}$ is smooth at $\varepsilon = 0$ with $\varphi(0) = \beta/2$, so $L_* = \lim_{\varepsilon\to 0^+} \varphi(\varepsilon) = \beta/2$, and
$$
1 + \sum_{n=1}^\infty \delta_n = \lim_{\varepsilon \to 0^+} \left(G(\varepsilon; \nu) - \frac{\beta}{2\varepsilon}\right)
= \varphi'(0) = \frac{\beta}{2}\bigl(2\psi(1) - \psi(\nu + 1) - \psi(-\nu)\bigr).
$$
Differentiating $\log\bigl(\Gamma(-z)\Gamma(z + 1)\bigr) = \log(-\pi/\sin(\pi z))$ at $z = \nu$ gives $-\psi(-\nu) = -\psi(\nu + 1) - \pi\cot(\pi\nu)$. Since $\psi(1) = -\gamma_{\mathrm{E}}$ and $-(\beta/2)\pi\cot(\pi\nu) = \cos(\pi\nu)$, we obtain $1 + \sum_{n=1}^\infty \delta_n = \alpha_{\mathrm{sc}}(\ell)$. Therefore, as $\tau \to +\infty$ ($u \uparrow 1$), using $-\log(1 - u) = 2\tau + \log(1 + e^{-2\tau}) = 2\tau + o(1)$ and dominated convergence,
$$
w(\tau) = -\frac{\beta}{2}\log(1 - u) + 1 + \sum_{n=1}^\infty \delta_n u^n = \alpha_{\mathrm{sc}}(\ell) + \beta(\ell)\tau + o(1).
$$
Comparing with $\mathcal{S}_{11} + \mathcal{S}_{21}\tau + o(1)$ gives $\mathcal{S}_{11} = \alpha_{\mathrm{sc}}$ and $\mathcal{S}_{21} = \beta$.

Finally, $C_{\mathrm{sc}} = d^{-1} F(\kappa/2)(I_2 - \mathcal{S}) F(\kappa/2)$. By cyclicity of the trace, $\operatorname{tr} C_{\mathrm{sc}} = d^{-1}\operatorname{tr}\bigl((I_2 - \mathcal{S}) F(\kappa)\bigr) = (2 - 2\alpha_{\mathrm{sc}} - \kappa\beta)/d = t_1$, and since $\det F(\kappa/2) = 1$, $\det C_{\mathrm{sc}} = d^{-2}\det(I_2 - \mathcal{S}) = d^{-2}\bigl((1 - \alpha_{\mathrm{sc}})^2 - \beta\gamma_{\mathrm{sc}}\bigr) = (2 - 2\alpha_{\mathrm{sc}})/d^2 = p_1$. This yields (6.4). At $\ell = 0$ ($\nu = 1$), $\beta = 0, \alpha_{\mathrm{sc}} = -1, d = 2$, so $t_1 = 2, p_1 = 1$; at $\ell = 4$ ($\nu = 2$), $\beta = 0, \alpha_{\mathrm{sc}} = 1$, so $t_1 = p_1 = 0$; for $\ell \in (0, 4)$, $\nu \in (1, 2)$, so $\sin(\pi\nu) < 0$ and $B(\ell) > 0$. $\square$

### 6.3. Five-block supersolution and monotonicity in $\kappa$ (Stage [2b])

Define two truncated relative maps on $X_{\infty, r}$ ($r = 16$):
- **Three-site model $M^{(3)}$:** keep $a_{-1}, a_0, a_1$ (including $b$) and set $a_n \equiv 0$ for $|n| \ge 2$. Write $f_3(z, \ell, \kappa) = \det S_3(z)$ for its site-$0$ Schur determinant.
- **One-site model $M^{(1)}$:** set $a_0(\tau) = \operatorname{sech}^2\tau$ and $a_n \equiv 0$ for $n \ne 0$.

Fix a band $\mathcal{D} = [d_{\mathrm{lo}}, d_{\mathrm{hi}}] + i[-1/4, 1/4] \subset [7/4, 25/4] + i[-1/4, 1/4]$, with $d_{\min} = d_{\mathrm{lo}}$ and $d_{\max} = \sqrt{d_{\mathrm{hi}}^2 + 1/16}$. Note that for every $d = x + iy \in \mathcal{D}$, $|d - 1/d|^2 = |d|^2 - 2\frac{x^2 - y^2}{x^2 + y^2} + \frac{1}{|d|^2} < |d|^2$, because $2\frac{x^2 - y^2}{x^2 + y^2} = 2 - \frac{4y^2}{x^2 + y^2} \ge \frac{2(49 - 1)}{49 + 1} > \frac{16}{49} \ge \frac{1}{|d|^2}$ (checked in Stage [1]).

**Certified $\Psi$ bounds.** By conjugation symmetry $\Psi(\tau; \bar d) = \overline{\Psi(\tau; d)}$, Stage [2b] covers $[7/4, 25/4] + i[0, 1/4]$ by $36 \times 2$ rectangles of size $1/8 \times 1/8$ and integrates $\Phi_0$ on $[0, 10]$ in $80$ steps of length $h = 1/8$ using order-$14$ Taylor recursion and Lohner preconditioning $\Phi_0(t_0) = U Z$. On the disk $|z - t_0| \le \rho = 1/2$, $|\cosh(x + iy)|^2 = \cosh^2 x \cos^2 y + \sinh^2 x \sin^2 y \ge \cosh^2 x \cos^2 y$, so $|\operatorname{sech}^2 z| \le s_{2,\max} := \sec^2(1/2)/\cosh^2(\max(0, t_0 - 1/2))$; the step propagator $Y(z)$ satisfies $\|Y(z)\|_\infty \le e^{\rho g}$ with $g = \max(1, |d| s_{2,\max})$ by radial Grönwall, so Cauchy's inequality bounds the tail $\sum_{m \ge 15} Y_m u^m$ ($u \in [0, 1]$) entrywise by $e^{\rho g} (1/4)^{15}/(3/4) \cdot u^{15}$. Converting via $\Psi(t) = (F(-t) U) Z$ (for $t_0 \ge 2$, using Grönwall $\|\Psi(t) - \Psi(t_0)\|_\infty \le (\exp(|d| h \operatorname{sech}^2(t_0)(1 + t_1 + t_1^2)) - 1)\|\Psi(t_0)\|_\infty$ on $[t_0, t_1]$) and bounding the tail $[10, \infty)$ via $\int_T^\infty (1 + t + t^2) e^{-2t}\,dt = (T^2/2 + T + 1) e^{-2T}$ and $\operatorname{sech}^2 t \le 4 e^{-2t}$ gives entrywise upper bounds `mx_all` (on $[0, \infty)$), `mx_ge5` (on $[5, \infty)$), `mx_end` (on $\Psi_\infty$), and `mx_S` (on $\mathcal{S}$).

**Lemma 6.3 (Five-block bound and monotonicity in $\kappa$).** *Fix $\mathcal{D}$ as above, $r_\kappa \in [0, 1/4]$, $\kappa_0$ with $K_- := \kappa_0 - r_\kappa \ge 10$, $K_+ := \kappa_0 + r_\kappa$, $\sigma = \kappa_0/2$, and $z_{\max} \in \{1, 2\}$. Suppose `five_block_cert` succeeds at $(\kappa_0, r_\kappa, z_{\max})$ in mode $m \in \{1, 3\}$, returning $(H_{\mathrm{bd}}, M_{0,\mathrm{bd}}, \mathrm{df})$ with $M_{0,\mathrm{bd}} < 1$ and $z_{\max} H_{\mathrm{bd}} < 1$. Then for every real $\kappa_* \ge \kappa_0$ (with $\sigma_* = \kappa_*/2$), every $\kappa \in \mathbb{C}$ with $|\kappa - \kappa_*| \le r_\kappa$, every $d \in \mathcal{D}$, and every $|z| \le z_{\max}$, we have $\|M_{r,\sigma_*}^0\|_\infty \le M_{0,\mathrm{bd}} < 1$, $\|H\|_\infty, \|H^{(m)}\|_\infty \le H_{\mathrm{bd}} < 1/z_{\max}$, and*
$$
|f(z, \ell, \kappa) - f_3(z, \ell, \kappa)| \le \left(\frac{\kappa_*}{\kappa_0}\right)^4 e^{-2(\kappa_* - \kappa_0)}\,\mathrm{df} \quad (m = 3), \tag{6.5}
$$
$$
|f(z, \ell, \kappa) - f_1(z, \ell, \kappa)| \le \left(\frac{\kappa_*}{\kappa_0}\right)^4 e^{-(\kappa_* - \kappa_0)}\,\mathrm{df} \quad (m = 1). \tag{6.6}
$$
*In particular, both right-hand sides are nonincreasing in $\kappa_* \ge \kappa_0$, and for $m = 1$, $\kappa_* |f - f_1| \le \kappa_0\,\mathrm{df}$ for all $\kappa_* \ge \kappa_0$.*

*Proof.* First verify the bound at $\kappa_* = \kappa_0$. Write $\kappa = \kappa_r + i\kappa_i$ with $\kappa_r \ge K_-$, $|\kappa_i| \le r_\kappa$, $|\kappa| \le K_+$, and put $\phi = 1 + K_+/\sigma$, $u_{1/2} = K_+/(2\sigma)$, $u_{\mathrm{fac}} = 1 + u_{1/2}$. On the segment $\tau = \kappa u = x + iy$ ($u \in [-1/2, 1/2]$), $|y| \le (r_\kappa/K_-)|x|$ and $|y| \le r_\kappa/2 \le 1/8$. Integrating $\Psi' = Q\Psi$ vertically from $x \ge 0$ to $x + iy$ (and using $\Psi(-\tau) = J\Psi(\tau) J$ for $x < 0$), each column $c$ changes in $|\cdot|_\infty$ by at most $e_v |c(x)|_\infty$ with $e_v := e^{d_v} - 1$, where $d_v = d_{\max}\sec^2(1/8)(r_\kappa/K_-) \sup_{x \ge 0} x\operatorname{sech}^2(x)(1 + (x + 1/8) + (x + 1/8)^2)$ (certified in `vert_max_factor`, using that $x^3 e^{-2x}$ decreases for $x \ge 3/2$; when $r_\kappa = 0$, $d_v = e_v = q_{\mathrm{vert}} = e_{ve} = 0$). At the endpoint $\tau = \kappa/2$, $x = \kappa_r/2 \ge x_e := K_-/2 \ge 5$; since $\frac{d}{dx}\bigl[(1 + (x + c) + (x + c)^2)e^{-2x}\bigr] = -(1 + 2(x + c)^2)e^{-2x} < 0$ and $x_e + r_\kappa/2 = \sigma$, the vertical integral is at most $q_{\mathrm{vert}} = 4 d_{\max}\sec^2(1/8)(r_\kappa/2)(1 + \sigma + \sigma^2) e^{-2x_e}$ (giving column inflation $e_{ve} := e^{q_{\mathrm{vert}}} - 1$ for $\Psi(\pm\kappa/2)$) and the real tail $\int_x^\infty \|Q\|_\infty\,dt$ is at most $q_{\mathrm{real}} = 4 d_{\max}(\sigma^2/2 + \sigma + 1) e^{-2x_e}$ (since $x_e \le \sigma$). Using $(e^{q_{\mathrm{real}}} - 1) + (e^{q_{\mathrm{vert}}} - 1) \le e^{q_{\mathrm{real}} + q_{\mathrm{vert}}} - 1$ gives $\|\Psi(\kappa/2) - \Psi_\infty\|_\infty \le \delta_\Psi := (e^{q_{\mathrm{real}} + q_{\mathrm{vert}}} - 1)\|\text{mx\_ge5}\|_\infty$. For any $2 \times 2$ unit-determinant matrices $A, B$, setting $\tilde A = J A^{-1} J = \begin{pmatrix} a_{22} & a_{12} \\ a_{21} & a_{11} \end{pmatrix}$, we have $\|\tilde B\|_\infty = \|B\|_1$ and $\|\tilde A - \tilde B\|_\infty = \|A - B\|_1 \le 2\|A - B\|_\infty$, so $\|M_{\mathrm{end}}(\kappa/2) - \mathcal{S}\|_\infty \le \delta_M := \delta_\Psi(\|\Psi_\infty\|_1 + 2\delta_\Psi) + 2\|\Psi_\infty\|_\infty \delta_\Psi$. Conjugating by $D_\sigma = \operatorname{diag}(1, \sigma)$ (noting $\|D_\sigma F(\tau) D_\sigma^{-1}\|_\infty \le u_{\mathrm{fac}}$ and $\sigma \ge 5 \ge 1$) yields the scaled-norm bounds $C_{0,\mathrm{sc}} \ge \|F(\kappa/2)\mathcal{S} F(\kappa/2)\|_\sigma$, $C_{0,\mathrm{end}} \ge \|\Phi_0(\kappa/2, -\kappa/2)\|_\sigma$, $C_{0,\mathrm{all}} \ge \sup_\tau \|\Phi_0(\tau, -\kappa/2)\|_\sigma$, and $G_{0,\mathrm{all}} \ge \sup_{\tau, \tau'} \|D_\sigma \Phi_0(\tau, \tau')(0, 1)^T\|_\infty$.

For the coefficient integrals, $|\sinh\kappa| \ge \sinh K_-$ gives $|b| \le b_{\max} := \operatorname{csch}^2 K_-$ and $B_0 := K_+ b_{\max} \ge \int |b|\,|d\tau|$. Using $|\cosh(x + iy)|^2 = \sinh^2 x + \cos^2 y \ge \sinh^2|x|$ and $\sinh|x| \ge \frac{1}{2}e^{|x|}(1 - e^{-K_-})$ for $|x| \ge K_-/2$, set $c_{\mathrm{sh}} = (1 - e^{-K_-})^{-2}$; with $|d\tau| = (|\kappa|/\kappa_r)|dx| \le (K_+/K_-)|dx|$, we get $\int |a_{\pm 1}(\tau)|\,|d\tau| \le X := (K_+/K_-) 2 c_{\mathrm{sh}} e^{-K_-} + B_0$ and $\int |a_n(\tau)|\,|d\tau| \le Y := (K_+/K_-) 4 c_{\mathrm{sh}} e^{-3K_-} + B_0$ for every $|n| \ge 2$.

Set $u_n = r^n w_n$, so $u_n'' = r a_{n-1} u_{n-1} - d a_n u_n + r^{-1} a_{n+1} u_{n+1}$. Any solution of $y'' = g$ satisfies $\|(y, y')(\tau)\|_\sigma \le \phi \|(y, y')(-\kappa/2)\|_\sigma + K_+ \int |g|\,|d\tau'|$ (since $|\tau - \tau'| \le K_+$ and $\sigma \le K_+$). For the background ODE ($a_n \equiv b$), with $s_r = r + d_{\max} + r^{-1}$, $U := \sup_{n,\tau} \|(u_n, u_n')(\tau)\|_\sigma \le \phi + K_+ s_r B_0 U$ for unit initial data; dividing by $r$ after the left shift gives $\|M_{r,\sigma}^0\|_\infty \le M_{0,\mathrm{bd}} < 1$.

For the full ODE, group the site suprema over $\tau$ into the five-vector $\mathbf{u} = (U_0, N_-, N_+, T_-, T_+)^T$ corresponding to $n = 0$, $n = -1$, $n = +1$, $n \le -2$, and $n \ge 2$. At $n = 0$, $u_0'' + d\operatorname{sech}^2(\tau) u_0 = -d b u_0 + r a_{-1} u_{-1} + r^{-1} a_1 u_1$. At $n = \pm 1$, the combinations $z_- = u_{-1} + (rd)^{-1} u_0$ and $z_+ = u_1 + (r/d) u_0$ cancel $a_0 u_0$ identically:
$$
z_-'' = r a_{-2} u_{-2} - (d - d^{-1}) a_{-1} u_{-1} + (r^2 d)^{-1} a_1 u_1, \qquad
z_+'' = (r^2/d) a_{-1} u_{-1} - (d - d^{-1}) a_1 u_1 + r^{-1} a_2 u_2.
$$
Using $|d - d^{-1}| < d_{\max}$ and recovering $u_{\pm 1} = z_\pm - r^{\pm 1} d^{-1} u_0$ yields $\mathbf{u} \le \mathcal{L}\mathbf{u} + \mathbf{r}_0$ for unit initial data supported at $n = 0$ (with $\mathbf{r}_0 = (C_{0,\mathrm{all}}, \phi/(r d_{\min}), \phi r / d_{\min}, 0, 0)^T$) and $\mathbf{u} \le \mathcal{L}\mathbf{u} + \mathbf{r}_o$ for unit initial data supported at $n \ne 0$ (with $\mathbf{r}_o = (0, \phi, \phi, \phi, \phi)^T$), where $\mathcal{L}$ is the nonnegative $5 \times 5$ matrix (indexed $0, \dots, 4$) in `five_block_cert`,
$$
\mathcal{L} = \begin{pmatrix}
G_{0,\mathrm{all}} d_{\max} B_0 & G_{0,\mathrm{all}} r X & G_{0,\mathrm{all}} X / r & 0 & 0 \\
(r d_{\min})^{-1} & K_+ d_{\max} X & K_+ X / (r^2 d_{\min}) & K_+ r Y & 0 \\
r / d_{\min} & K_+ r^2 X / d_{\min} & K_+ d_{\max} X & 0 & K_+ Y / r \\
0 & K_+ X / r & 0 & K_+ s_r Y & 0 \\
0 & 0 & K_+ r X & 0 & K_+ s_r Y
\end{pmatrix}.
$$
Whenever a nonnegative finite vector $\mathbf{u}$ satisfies $\mathbf{u} \le \mathcal{L}\mathbf{u} + \mathbf{r}$ and $\mathbf{v} > 0$ satisfies $\mathcal{L}\mathbf{v} + \mathbf{r} < \mathbf{v}$ entrywise, we have $\mathbf{u} < \mathbf{v}$: otherwise $\theta = \max_i (u_i/v_i) \ge 1$, and at a maximizing index $i_*$, $\theta v_{i_*} = u_{i_*} \le (\mathcal{L}\mathbf{u})_{i_*} + r_{i_*} \le \theta((\mathcal{L}\mathbf{v})_{i_*} + r_{i_*}) < \theta v_{i_*}$, a contradiction. Thus $\mathbf{x}_0, \mathbf{x}_o$ bound $\mathbf{u}$ for $M$ (and also for $M^{(m)}$, whose matrix $\widehat{\mathcal{L}}$ satisfies $0 \le \widehat{\mathcal{L}} \le \mathcal{L}$). Evaluating at $\tau = \kappa/2$ (using $C_{0,\mathrm{end}}$ for $U_0$) and dividing by $r$ for the left shift gives the bounds $C_{\mathrm{bd}}, R_{\mathrm{bd}}, P_{\mathrm{bd}}, H_{\mathrm{bd}}$ for both $M$ and $M^{(m)}$.

Subtracting the $M^{(m)}$ ODE from the full ODE (with the same initial data, so zero initial difference), the difference five-vector $\boldsymbol{\delta}$ satisfies $\boldsymbol{\delta} \le \widehat{\mathcal{L}}\boldsymbol{\delta} + (\mathcal{L} - \widehat{\mathcal{L}})\mathbf{u}$, where $\widehat{\mathcal{L}}$ zeros the four $Y$-entries for $m = 3$ and retains only $\mathcal{L}_{1,0}, \mathcal{L}_{2,0}$ for $m = 1$ (note $b u_0$ cancels in $z_\pm''$). Strict supersolutions $\delta\mathbf{x}_0, \delta\mathbf{x}_o$ give $\delta C, \delta R, \delta P, \delta H$. With $\mathrm{res} = (1 - z_{\max} H_{\mathrm{bd}})^{-1}$, the resolvent identity gives
$$
\|S(z) - S^{(m)}(z)\|_\infty \le z_{\max} \delta C + z_{\max}^2\bigl(\delta P\,\mathrm{res}\,R_{\mathrm{bd}} + P_{\mathrm{bd}}\,\mathrm{res}\,\delta R + z_{\max} P_{\mathrm{bd}}\,\mathrm{res}^2\,\delta H\, R_{\mathrm{bd}}\bigr).
$$
For $m = 1$, $R^{(1)}$ writes only to sites $\{-2, -1\}$ (since $u_n \equiv 0$ for $|n| \ge 2$ and shifting left sends $\{-1, 0\}$ to $\{-2, -1\}$), $H^{(1)}$ maps $\{n \le -1\}$ into $\{n \le -2\}$ (since $a_n \equiv 0$ for $n \ne 0$, every site $n \ne 0$ evolves freely when $u_0(-\kappa/2) = 0$), and $P^{(1)}$ reads only site $1$, so $P^{(1)}(I - z H^{(1)})^{-1} R^{(1)} = 0$ and $S^{(1)}(z) = I_2 - z C^{(1)}$ with $C^{(1)} = d^{-1}(F(\kappa) - \Phi_0(\kappa/2, -\kappa/2))$; moreover $\|C^{(1)} - C_{\mathrm{sc}}\|_\sigma \le u_{\mathrm{fac}}^2 \sigma \delta_M / d_{\min}$. Finally, for any $2 \times 2$ matrices $A, B$, $|\det A - \det B| = |(a_{00} - b_{00}) a_{11} - (a_{01} - b_{01}) a_{10} + b_{00}(a_{11} - b_{11}) - b_{01}(a_{10} - b_{10})| \le \|A - B\|_\infty (\|A\|_\infty + \|B\|_\infty)$, yielding $|f - f_m| \le \mathrm{df}$ at $\kappa_0$.

For monotonicity at $\kappa_* \ge \kappa_0$, set $t = \kappa_*/\kappa_0 \ge 1$ and $\Delta = \kappa_* - \kappa_0 \ge 0$. Note that $x^p e^{-x}$ is decreasing for $x \ge p$, and $\kappa_0 \ge 10$, so $t^p e^{-\Delta} \le 1$ for all $p \le 5$ and $t^4 e^{-2\Delta} \le 1$. As $\kappa_*$ increases, $K_+/\sigma_*$, $\phi$, $u_{1/2}$, $u_{\mathrm{fac}}$, $K_+/K_-$, $r_\kappa/K_-$, $d_v$, $e_v$, $e_{ve}$, and $c_{\mathrm{sh}}$ are all nonincreasing, while $K_+(\kappa_*) \le t K_+(\kappa_0)$ and $b_{\max}(\kappa_*) \le e^{-2\Delta} b_{\max}(\kappa_0)$. Also $q_{\mathrm{real}} + q_{\mathrm{vert}}$ scales by at most $t^2 e^{-\Delta} \le 1$; by convexity of $e^x - 1$ vanishing at $0$, $\delta_\Psi$ and $\delta_M$ scale by at most $t^2 e^{-\Delta}$, so $\sigma_* \delta_M$ (and $\delta C_{\mathrm{sc}}$) scales by at most $t^3 e^{-\Delta} \le 1$. Thus $C_{0,\mathrm{sc}}, C_{0,\mathrm{end}}, C_{0,\mathrm{all}}$ scale by at most $t$, $G_{0,\mathrm{all}}$ by at most $t^2$, $B_0$ and $Y$ by at most $t e^{-2\Delta}$, and $X$ by at most $e^{-\Delta}$ (since $t e^{-2\Delta} \le e^{-\Delta}$). Consequently $G_{0,\mathrm{all}} B_0$ scales by at most $t^3 e^{-2\Delta} \le t^2 e^{-\Delta} \le 1$, $G_{0,\mathrm{all}} X$ by at most $t^2 e^{-\Delta} \le 1$, $K_+ X$ by at most $t e^{-\Delta} \le 1$, and $K_+ Y$ by at most $t^2 e^{-2\Delta} \le 1$. Hence $\mathcal{L}(\kappa_*) \le \mathcal{L}(\kappa_0)$ entrywise, $M_{0,\mathrm{bd}}(\kappa_*) \le M_{0,\mathrm{bd}}(\kappa_0)$, $t \mathbf{x}_0$ and $\mathbf{x}_o$ remain strict supersolutions at $\kappa_*$, so $C_{\mathrm{bd}}, R_{\mathrm{bd}}, C_{\mathrm{sc},\mathrm{bd}}$ scale by at most $t$ and $P_{\mathrm{bd}}, H_{\mathrm{bd}}, \mathrm{res}$ do not increase. Setting $\eta = t^2 e^{-2\Delta}$ ($m = 3$) or $\eta = t^2 e^{-\Delta}$ ($m = 1$), we have $(\mathcal{L} - \widehat{\mathcal{L}})(\kappa_*) \le \eta (\mathcal{L} - \widehat{\mathcal{L}})(\kappa_0)$, so $t\eta\,\delta\mathbf{x}_0$ and $\eta\,\delta\mathbf{x}_o$ are strict supersolutions at $\kappa_*$. Therefore $\delta C, \delta R$ scale by at most $t\eta$, $\delta P, \delta H$ by at most $\eta$, $\delta S$ by at most $t\eta$ (also $t\eta \le 1 \le t$ for the $+ \delta S$ term in $m = 1$), and $S_{\mathrm{bd}}, S_{\mathrm{ref}}$ by at most $t$, giving $\mathrm{df}(\kappa_*) \le t^2 \eta\,\mathrm{df}(\kappa_0)$, which is (6.5)–(6.6). $\square$

### 6.4. Three-site reduction and validated `J2` ODE integration (Part B)

In $M^{(3)}$, sites $n \le -2$ and $n \ge 2$ have $a_n \equiv 0$. Starting from any vector supported on $\{n \le 1\}$, $w_n(\kappa/2) = 0$ for all $n \ge 3$, so after shifting left the output is supported on $\{n \le 1\}$; starting from $\{n \le -2\}$, $w_n(\kappa/2) = 0$ for all $n \ge -1$, so after shifting left the output is supported on $\{n \le -3\}$. Hence, in the Neumann series $P^{(3)} (H^{(3)})^j R^{(3)}$ ($j \ge 0$), neither $\{n \le -2\}$ nor $\{n \ge 2\}$ ever contributes: $S_3(z)$ equals the Schur complement of the $6 \times 6$ block $B_6$ of $M^{(3)}$ on input and output sites $\{-1, 0, 1\}$. Removing the spatial weight $r = 16$ and setting velocity scale $\sigma_B = 4$ is a diagonal similarity leaving $f_3(z) = \det S_3(z)$ unchanged.

To compute $B_6$, integrate the $8$-component system for $(w_n, 4 w_n')$ at $n \in \{-1, 0, 1, 2\}$ (where $w_2'' = a_1 w_1$ and $w_2$ does not feed back into $\{-1, 0, 1\}$); its $8 \times 8$ propagator is block lower triangular with columns $6, 7$ equal to $(0, F_{\sigma_B}(\Delta\tau))^T$, and rows $2\text{--}7$ of its first $6$ columns form $B_6$ (after shifting $n = 0, 1, 2$ to $-1, 0, 1$). Partitioning $B_6$ into site $0$ (indices $\{2, 3\}$) and sites $\{-1, 1\}$ (indices $\{0, 1, 4, 5\}$) as $\begin{pmatrix} C_3 & P_3 \\ R_3 & B_o \end{pmatrix}$, whenever $\|B_o\|_\infty < 1/2$ we have on $|z| \le 2$:
$$
S_3(z) = I_2 - z C_3 - z^2 Q(z), \qquad
Q(z) = P_3 (I_4 - z B_o)^{-1} R_3 = P_3 R_3 + Q_r(z),
$$
with $Q_r(z) = z P_3 B_o R_3 + z^2 (P_3 B_o)(I_4 - z B_o)^{-1}(B_o R_3)$. Writing $t_3 = \operatorname{tr} C_3$, $p_3 = \det C_3$, $A_1(z) = I_2 - z C_3 - z^2 P_3 R_3$, and $W_r(z) = z^2 Q_r(z)$, we have the exact identity
$$
\det A_1(z) - (1 - t_3 z + p_3 z^2) = -z^2 \operatorname{tr}(P_3 R_3) + z^3 \bigl((C_3)_{00}(P_3 R_3)_{11} + (C_3)_{11}(P_3 R_3)_{00} - (C_3)_{01}(P_3 R_3)_{10} - (C_3)_{10}(P_3 R_3)_{01}\bigr) + z^4 \det(P_3 R_3),
$$
while $|\det(A_1 - W_r) - \det A_1| \le \|W_r\|_\infty(2\|A_1\|_\infty + \|W_r\|_\infty)$ and $|\partial_\ell(\det(A_1 - W_r) - \det A_1)| \le 2(\|A_1'\|_\infty \|W_r\|_\infty + \|A_1\|_\infty \|W_r'\|_\infty + \|W_r\|_\infty \|W_r'\|_\infty)$ (using $\partial_\ell (I_4 - z B_o)^{-1} = z (I_4 - z B_o)^{-1} B_o' (I_4 - z B_o)^{-1}$). This gives `q3_up` $\ge \sup_{|z| \le 2} |f_3(z) - (1 - t_3 z + p_3 z^2)|$ and `dq3_up` $\ge \sup_{|z| \le 2} |\partial_\ell(f_3(z) - (1 - t_3 z + p_3 z^2))|$. At $z = -1$, with $Q_- = P_3 (I_4 + B_o)^{-1} R_3$, $F_3 = \det(I_2 + C_3 - Q_-) = 1 + t_3 + p_3 - \operatorname{tr} Q_- - \bigl((C_3)_{00}(Q_-)_{11} + (C_3)_{11}(Q_-)_{00} - (C_3)_{01}(Q_-)_{10} - (C_3)_{10}(Q_-)_{01}\bigr) + \det Q_-$.

Part B propagates truncated second-order $(\kappa, \ell)$-jets `J2` $= (f, f_\kappa, f_\ell, f_{\kappa\kappa}/2, f_{\kappa\ell}, f_{\ell\ell}/2)$ (whose 15-term product and 10-term $\kappa$-only product are audited in Stage [1]). For $x = x_0 + x_1(\kappa - \kappa_{\mathrm{ref}})$, $\partial_\kappa \tanh x = x_1 \operatorname{sech}^2 x$, $\frac{1}{2}\partial_\kappa^2 \tanh x = -x_1^2 \tanh x \operatorname{sech}^2 x$, $\partial_\kappa \operatorname{sech}^2 x = -2 x_1 \tanh x \operatorname{sech}^2 x$, and $\frac{1}{2}\partial_\kappa^2 \operatorname{sech}^2 x = x_1^2 \operatorname{sech}^2 x (2\tanh^2 x - \operatorname{sech}^2 x)$. On each step $u \in [0, 1]$ of the linear jet ODE $Y'(u) = G(u) Y(u)$, $Y(0) = Y_0$, a closed box $\mathcal{B}$ satisfying the strict inclusion $Y_0 + [0, 1]\, G([0, 1])\mathcal{B} \subset \operatorname{int}\mathcal{B}$ encloses $Y(u)$ for all $u \in [0, 1]$ by continuity (if $u_* = \inf\{u \in [0, 1] : Y(u) \notin \operatorname{int}\mathcal{B}\}$ existed, then $Y([0, u_*]) \subset \mathcal{B}$, so $Y(u_*) = Y_0 + \int_0^{u_*} G(s) Y(s)\,ds \in \operatorname{int}\mathcal{B}$, a contradiction). In `ode_step_3site`, Lagrange's remainder in each real jet component gives $Y(1) \in \sum_{m=0}^p Y_m(0) + Y_{p+1}([0, 1])$, and `lohner_advance` multiplies $S (U Z) = U_{\mathrm{new}} \bigl((U_{\mathrm{new}}^{-1} (S U)) Z\bigr)$ with $U_{\mathrm{new}}^{-1}$ certified in $\|\cdot\|_\infty$ by Lemma 4.5(1). For the scan boxes `B`, the middle segment $[-T_0, T_0]$ (exact dyadic $T_0 \le \kappa_{b,0}/2$) is integrated once, and each wing $[-\kappa/2, -T_0]$ and $[T_0, \kappa/2]$ of length $L_1 = \kappa/2 - T_0 \ge 0$ is enclosed in the free-flight frame $Y(u) = F_{\sigma_B}(u L_1) W(u)$ (so $X_{\mathrm{wing}} = F_{\sigma_B}(L_1) W$, using the four-corner hull of the bilinear function $\tau(u, \kappa) - n\kappa$ on $[u_0, u_1] \times [\kappa_0, \kappa_1]$). Setting $\widetilde W_1 = I + F_{\sigma_B}(L_1)(W_1 - I) F_{\sigma_B}(-L_1)$ gives $X = F_{\sigma_B}(L_1) M F_{\sigma_B}(L_1)$ with $M = W_3 X_2 \widetilde W_1$, so $C_3 = F_{\sigma_B}(L_1) M_{1,0} F_{\sigma_B}(L_1)$ satisfies $t_3 = (M_{1,0})_{00} + (M_{1,0})_{11} + (2 L_1/\sigma_B)(M_{1,0})_{10}$ and $p_3 = \det M_{1,0}$. For the refined bracket points `BP`, `eval_3site_exact` integrates all three segments with `ode_step_3site` (order $10$ on the wings, order $12$ with $128$ steps on $[-5, 5]$).

---

## 7. Unified Closure of Regimes II and III and Proof of Theorem 1.1

### 7.1. Unit-circle exclusion and $f_z(-1) > 0$ from $E = f - f_1$

**Lemma 7.1 (Error criteria on $|z| \le 2$).** *Fix real $\kappa \ge 10$ with $2\|H\|_\infty < 1$ on $\ell \in [0, 4]$, and put $E(z, \ell) = f(z, \ell, \kappa) - f_1(z, \ell, \kappa)$.*

1. *Suppose at a given $\ell \in (0, 4]$, $\sup_{|z| = 2} |E(z, \ell)| \le \mathcal{E}$.*
   - *If $\mathcal{E}/2 < 1 - p_1(\ell)$, then $f(e^{i\theta}, \ell, \kappa) \ne 0$ for all $\theta \in (-\pi, \pi) \setminus \{0\}$.*
   - *If $1 + p_1(\ell) - t_1(\kappa, \ell) - \mathcal{E}/2 > 0$, then $f(1, \ell, \kappa) > 0$.*
   - *If $f(-1, \ell, \kappa) = 0$ and $1 - p_1(\ell) > 2\mathcal{E}$, then $f_z(-1, \ell, \kappa) > 0$.*
   - *At $\ell = 4$, if $\mathcal{E} < 1/2$, then $f(z, 4, \kappa) \ne 0$ for all $|z| \le 1$.*
2. *Suppose on $\ell \in [0, 1/4]$ we have $\sup_{|z| = 2} |E(z, 0)| \le \mathcal{E}_0$, $\sup_{\ell \in [0, 1/4],\, |z| = 2} |\partial_\ell E(z, \ell)| \le \mathcal{E}_\ell$, $p_1(\ell) \ge p_{\mathrm{lo}}$, $-p_1'(\ell) \ge c_p > 0$, $b_{\mathrm{lo}} \le B'(\ell) \le b_{\mathrm{hi}}$, and $c_{a,\mathrm{lo}} \le (1 + p_1 - t_0)'(\ell) \le c_{a,\mathrm{hi}}$ (put $c_{a,+} = \max(0, c_{a,\mathrm{hi}})$). If $1 + p_{\mathrm{lo}} - 2\mathcal{E}_0 > 0$,*
   $$
   \frac{2\mathcal{E}_0\bigl(c_{a,+} + \kappa b_{\mathrm{hi}} + \mathcal{E}_\ell/2\bigr)}{1 + p_{\mathrm{lo}} - 2\mathcal{E}_0} + \frac{\mathcal{E}_\ell}{2} < c_p,
   \qquad \text{and} \qquad
   c_{a,\mathrm{lo}} + \kappa b_{\mathrm{lo}} - \frac{\mathcal{E}_\ell}{2} > 0, \tag{7.1}
   $$
   *then $f(e^{i\theta}, \ell, \kappa) \ne 0$ for all $\ell \in (0, 1/4]$ and all $\theta \in (-\pi, \pi)$ (including $z = 1$).*

*Proof.* Since $E(0, \ell) = 0$, $g(z, \ell) := E(z, \ell)/z$ is holomorphic on a neighborhood of $\{|z| \le 2\}$, real on $[-2, 2]$, and satisfies $|g(z, \ell)| \le \mathcal{E}/2$ on $|z| \le 2$ by the maximum modulus principle. For any $|w| \le 1$, Cauchy's estimate on $|\zeta - w| = 1 \subset \{|\zeta| \le 2\}$ gives $|g_z(w, \ell)| \le \mathcal{E}/2$. Integrating along the vertical segment from $e^{-i\theta}$ to $e^{i\theta}$ (which lies in $\{|w| \le 1\}$) yields $|\operatorname{Im} g(e^{i\theta}, \ell)| = \frac{1}{2}|g(e^{i\theta}, \ell) - g(e^{-i\theta}, \ell)| \le \frac{\mathcal{E}}{2}|\sin\theta|$.

For (1), $e^{-i\theta} f(e^{i\theta}, \ell, \kappa) = (1 + p_1)\cos\theta - t_1 - i(1 - p_1)\sin\theta + g(e^{i\theta}, \ell)$. For $\sin\theta \ne 0$, $|\operatorname{Im}(e^{-i\theta} f)| \ge (1 - p_1 - \mathcal{E}/2)|\sin\theta| > 0$. At $z = 1$, $f(1) = 1 + p_1 - t_1 + g(1) \ge 1 + p_1 - t_1 - \mathcal{E}/2 > 0$. If $f(-1) = 1 + t_1 + p_1 + E(-1) = 0$, then $-t_1 = 1 + p_1 + E(-1)$, so $f_z(-1) = -t_1 - 2p_1 + E_z(-1) = 1 - p_1 + E(-1) + E_z(-1)$; since $|E(-1)| = |g(-1)| \le \mathcal{E}/2$ and $|E_z(-1)| \le \mathcal{E}$ (Cauchy on $|\zeta + 1| = 1$), $f_z(-1) \ge 1 - p_1 - \frac{3}{2}\mathcal{E} \ge 1 - p_1 - 2\mathcal{E} > 0$. At $\ell = 4$, $f_1(z, 4, \kappa) = 1$ and $|E(z, 4)| \le \mathcal{E} < 1/2$ on $|z| \le 1$.

For (2), by Lemmas 6.1(2) and 6.2, $E(1, 0) = E_z(1, 0) = 0$, so $q_0(z) := E(z, 0)/(z - 1)^2$ is holomorphic on a neighborhood of $\{|z| \le 2\}$ and real on $[-2, 2]$. On $|z| = 2$, $|z - 1| \ge 1$, so $|q_0(z)| \le \mathcal{E}_0$ on $|z| \le 2$ and $|q_0'(w)| \le \mathcal{E}_0$ on $|w| \le 1$, whence $|\operatorname{Im} q_0(e^{i\theta})| \le \mathcal{E}_0 |\sin\theta|$. On $z = e^{i\theta}$, $(z - 1)^2/z = z - 2 + z^{-1} = -2(1 - \cos\theta)$, so $g(e^{i\theta}, 0) = -2(1 - \cos\theta) q_0(e^{i\theta})$. Meanwhile, the same bound applied to $\partial_\ell g(z, \ell) = \partial_\ell E(z, \ell)/z$ gives $|g(e^{i\theta}, \ell) - g(e^{i\theta}, 0)| \le \frac{\mathcal{E}_\ell}{2}\ell$ and $|\operatorname{Im}(g(e^{i\theta}, \ell) - g(e^{i\theta}, 0))| \le \frac{\mathcal{E}_\ell}{2}\ell|\sin\theta|$. Since $1 + p_1(0) - t_0(0) = 0$ and $B(0) = 0$, at $z = 1$ we have $f(1, \ell, \kappa) \ge (c_{a,\mathrm{lo}} + \kappa b_{\mathrm{lo}} - \mathcal{E}_\ell/2)\ell > 0$. If $f(e^{i\theta}, \ell, \kappa) = 0$ for some $\theta \in (-\pi, \pi) \setminus \{0\}$, taking the real part of $e^{-i\theta} f = 0$ gives
$$
(1 + p_1)(1 - \cos\theta) = (1 + p_1 - t_0 + \kappa B) + \operatorname{Re} g(e^{i\theta}, 0) + \operatorname{Re}\bigl(g(e^{i\theta}, \ell) - g(e^{i\theta}, 0)\bigr)
\le \bigl(c_{a,+} + \kappa b_{\mathrm{hi}} + \mathcal{E}_\ell/2\bigr)\ell + 2\mathcal{E}_0(1 - \cos\theta),
$$
so $1 - \cos\theta \le \frac{c_{a,+} + \kappa b_{\mathrm{hi}} + \mathcal{E}_\ell/2}{1 + p_{\mathrm{lo}} - 2\mathcal{E}_0}\ell$. Taking the imaginary part, dividing by $|\sin\theta| > 0$, and using $1 - p_1(\ell) \ge c_p \ell$ gives $c_p \ell \le 2\mathcal{E}_0(1 - \cos\theta) + \frac{\mathcal{E}_\ell}{2}\ell$, contradicting (7.1). $\square$

### 7.2. Cauchy derivative bounds, partition audit, and proof of Theorem 1.1

For any function $e(\kappa, \ell)$ holomorphic on $\{|\kappa - \kappa_0| \le r_\kappa\} \times \{|\ell - \ell_0| \le r_\ell\}$ with $|e| \le M_e$ and $r_\kappa = r_\ell = 1/4$, Cauchy's integral estimates give $|\partial_\kappa e|, |\partial_\ell e| \le 4 M_e$, $|\partial_\kappa \partial_\ell e| \le 16 M_e$, and $|\partial_\kappa^2 e|, |\partial_\ell^2 e| \le 2!/(1/4)^2 M_e = 32 M_e$ at $(\kappa_0, \ell_0)$. (Every $d_0 \in [2, 6]$ has $[d_0 - 1/4, d_0 + 1/4]$ inside one of the $16$ overlapping bands $[(7 + i)/4, (10 + i)/4]$, $i = 0, \dots, 15$; for `BP`, every $\ell_0 \in [15/8, 17/8]$ has $[d_0 - 1/4, d_0 + 1/4] \subset [29/8, 35/8]$.) In Stage [5], on each `B` box $[\kappa_0, \kappa_1] \times [\ell_0, \ell_1]$ with midpoint $(\kappa_m, \ell_m)$, the mean value theorem bounds $|t_3 - t_1|$, $|p_3 - p_1|$, and (for $\ell_1 \le 1/4$) $|\partial_\ell(t_3 - t_1)|$, $|\partial_\ell(p_3 - p_1)|$, so $\sup_{|z|=2} |f_3 - f_1| \le 2|t_3 - t_1| + 4|p_3 - p_1| + q_{3,\mathrm{up}}$ and similarly for $\partial_\ell(f_3 - f_1)$.

**Lemma 7.2 (Soundness of `PartitionStack`).** *In exact rational arithmetic, if a nonempty stream of closed $d$-dimensional boxes $B_1, \dots, B_m$ (each with $a_i < b_i$ in every coordinate) is pushed onto `PartitionStack` and ends with the single-element stack $[R]$, then $B_1, \dots, B_m$ have pairwise disjoint interiors and $\bigcup_{j=1}^m B_j = R$.*

*Proof.* We maintain by induction the invariant that the boxes currently on the stack are in bijection with a partition of the pushed boxes into groups such that, within each group, the pushed boxes have pairwise disjoint interiors and union equal to the corresponding stack box. Each push creates a singleton group (trivial). Each merge replaces two stack boxes $T$ and $C$ that agree on all coordinates except one axis $i$, where $T_i = [a, b]$ and $C_i = [b, c]$ ($a < b < c$), by the box with $i$-th coordinate $[a, c]$; since $T$ and $C$ have disjoint interiors and $T \cup C$ is that merged box, the invariant is preserved. When the stack terminates as $[R]$, the single group is $\{B_1, \dots, B_m\}$. $\square$

*Proof of Theorem 1.1.* Assume the certified outputs of `verify.py` (Stages [1]–[5], recorded in Section 8 and `check_output.txt`).

*Step 1: No growth on Regime I, $(0, 10] \times (0, 4]$.* Consider the five connected weight domains $\Omega_1 = (0, 3/2] \times (0, 4]$ ($\alpha = 1$), $\Omega_2 = [3/2, 5/2] \times (0, 4]$ ($\alpha = 3/4$), $\Omega_3 = [5/2, 9/2] \times (0, 4]$ ($\alpha = 1/2$), $\Omega_4 = [9/2, 7] \times (0, 4]$ ($\alpha = 5/16$), and $\Omega_5 = [7, 10] \times (0, 4]$ ($\alpha = 1/4$). On each $\Omega_j$, we verify that $M_{\kappa,\ell}|_{X_{2, e^{\alpha\kappa}}}$ has no eigenvalue on $|\mu| = 1$ (by Lemma 3.1(3), take $\lambda_\tau = i\pi u/\kappa$, $u \in [0, 1]$):
- For $\kappa \in (0, 3/8]$: if $\ell \ge 16\kappa^4$, or if $\delta = \ell/\kappa^4 \in (0, 16]$ and $\Omega = \pi u \sinh\kappa / \kappa^4 \ge 4$, Lemma 3.3(2) applies. The remaining region $(\kappa, \delta, \Omega) \in (0, 3/8] \times (0, 16] \times [0, 4]$ is covered by `A2[0c]`, whose `SKIP` boxes satisfy $\delta \le d_0^{(0)}$ and $\Omega \le w_0^{(0)}$ and are excluded by `A1[0]` (Lemma 5.2).
- For $\kappa \in [3/8, 1]$: `A2[0e]` covers $[3/8, 1] \times [0, 4] \times [0, 1]$. Every `SKIP` box satisfies $\ell \le \kappa_{\mathrm{lo}}^4 \le \kappa^4$ and $u \le \kappa_{\mathrm{lo}}^4/4 \le \kappa^4/4$; since $\pi\sinh\kappa \le \pi\sinh 1 < 4$ (Stage [1]), this implies $\delta = \ell/\kappa^4 \le 1$ and $\Omega = \pi u \sinh\kappa / \kappa^4 < 1$, which lies in `A2[0d]`, whose `SKIP` boxes are in turn excluded by `A1[0]`.
- For $\kappa \in [1, 10]$: slabs `A2[1]`–`A2[5]` cover $[1, 3/2]$, $[3/2, 5/2]$, $[5/2, 9/2]$, $[9/2, 7]$, and $[7, 10]$ times $[0, 4] \times [0, 1]$. Every `SKIP` box satisfies $\ell \le d_0^{(j)}$ and $\pi u / \kappa \le \pi_{\mathrm{hi}} u_{\mathrm{hi}} / \kappa_{\mathrm{lo}} \le w_0^{(j)}$, hence is excluded by `A1[j]` (Lemma 5.2).

Every non-`SKIP` box in `A2` has $\ker(I - K) = \{0\}$ by Lemma 3.1(3) (`NORM`) or Lemma 4.5(4) (`DIR`, `GRU`). At $(1/8, 4) \in \Omega_1$, Lemma 3.3(2) rules out all eigenvalues in $\{|\mu| \ge 1\}$. Lemma 2.3 gives no eigenvalues in $\{|\mu| > 1\}$ on $\Omega_1$. At each overlap point $(3/2, 4)$, $(5/2, 4)$, $(9/2, 4)$, and $(7, 4)$, Lemma 2.2(3) transfers the absence of eigenvalues in $\{|\mu| > 1\}$ to the next weight, and Lemma 2.3 propagates it across $\Omega_2, \Omega_3, \Omega_4, \Omega_5$. Thus there is no growth on $(0, 10] \times (0, 4]$.

*Step 2: Unit-circle exclusion and $\ell = 4$ on $[10, \infty) \times (0, 4]$.* On $[10, 26]$ (Stage [5], using `B` and Lemma 6.3 with $m = 3$) and on $[26, \infty)$ (Stage [2c], using Lemma 6.3 with $m = 1$ and the fact that $\kappa |f - f_1| \le 26\,\mathrm{df}_1(26)$ and $B(\ell) \ge 0$), Lemma 7.1 proves that $f(z, \ell, \kappa) \ne 0$ for all $(\kappa, \ell) \in [10, \infty) \times (0, 4]$ and all $z \in \{|z| = 1\} \setminus \{-1\}$, and that $f(z, 4, \kappa) \ne 0$ for all $|z| \le 1$ and $\kappa \ge 10$. Together with Step 1, Lemma 2.2(3), and Lemma 6.1(1), there is no growth at $\ell = 4$ for any $\kappa > 0$.

*Step 3: Existence, uniqueness, analyticity, and shape of $K$.* Write $F(\kappa, \ell) = f(-1, \ell, \kappa) = A(\ell) - \kappa B(\ell) + e(\kappa, \ell)$, where $A = 1 + t_0 + p_1$. By Lemma 6.3 (with $r_\kappa = r_\ell = 1/4$), $F$ is real-analytic on an open neighborhood of $[25/2, \infty) \times [0, 4]$. Stage [5] certifies $F(\kappa, \ell) > 0$ on $[10, 25/2] \times [0, 4]$. At every zero $F(\kappa, \ell) = 0$ in $[25/2, \infty) \times (0, 4)$, we have $F_\kappa(\kappa, \ell) < 0$: on $[25/2, 26]$ directly by Stage [5], and on $[26, \infty)$ because $B(\ell) = (A(\ell) + e(\kappa, \ell))/\kappa$ gives $\kappa(-F_\kappa) = A(\ell) + e(\kappa, \ell) - \kappa e_\kappa(\kappa, \ell) \ge A_{\mathrm{lo}} - \mathrm{df}_1(26, 1) - 26 \cdot 4\,\mathrm{df}_1(26, 1) > 0$ (Stage [2c], using Lemma 6.3). For each fixed $\ell \in (0, 4)$, $B(\ell) > 0$ and $|e(\kappa, \ell)| \le \mathrm{df}_1(26, 1)$ for $\kappa \ge 26$, so $\lim_{\kappa \to \infty} F(\kappa, \ell) = -\infty$. Since $F(25/2, \ell) > 0$ and $F_\kappa < 0$ at every zero, there is a unique $K(\ell) \in (25/2, \infty)$ with $F(K(\ell), \ell) = 0$, and $F(\kappa, \ell) > 0$ for $\kappa \in [10, K(\ell))$, $F(\kappa, \ell) < 0$ for $\kappa > K(\ell)$. By the real-analytic implicit function theorem, $K$ is real-analytic on $(0, 4)$, with
$$
K'(\ell) = -\frac{F_\ell}{F_\kappa}, \qquad
K''(\ell) = \frac{F_{\ell\ell} + 2 F_{\kappa\ell} K'(\ell) + F_{\kappa\kappa} K'(\ell)^2}{-F_\kappa} \tag{7.2}
$$
evaluated at $(K(\ell), \ell)$.

For any $\kappa \ge 26$, $F(\kappa, 0) = 4 + e(\kappa, 0) > 0$ and $F(\kappa, 4) = 1 + e(\kappa, 4) > 0$ (since $|e| < 1/2$); by continuity of $F(\kappa, \cdot)$, $F(\kappa, \ell) > 0$ and hence $K(\ell) > \kappa$ for all $\ell$ sufficiently close to $0$ or $4$. This proves (1).

For $\kappa \ge 26$, Stage [2c] certifies: (i) on $[0, 3/4]$, $B' > 0$ and $A' - 26 B' + 4\,\mathrm{df}_1(26, 1) < 0$, so $F_\ell(\kappa, \ell) < 0$; (ii) on $[3/4, 13/4]$, $B > 0$ and $A - 26 B + \mathrm{df}_1(26, 1) < 0$, so $F(\kappa, \ell) < 0$ (hence $K(\ell) < 26$ on $[3/4, 13/4]$); (iii) on $[13/4, 4]$, $B' < 0$ and $A' - 26 B' - 4\,\mathrm{df}_1(26, 1) > 0$, so $F_\ell(\kappa, \ell) > 0$. Combining with Stage [5] on $[25/2, 26]$ (where every zero-containing box has $F_\ell < 0$ for $\ell \le 3/2$, $K'' > 0$ for $\ell \in [3/2, 5/2]$, and $F_\ell > 0$ for $\ell \ge 5/2$) and noting $[3/2, 5/2] \subset [3/4, 13/4]$, we obtain $K'(\ell) < 0$ on $(0, 3/2]$, $K''(\ell) > 0$ on $[3/2, 5/2]$, and $K'(\ell) > 0$ on $[5/2, 4)$. Hence $K'$ is strictly increasing on $[3/2, 5/2]$ from $K'(3/2) < 0$ to $K'(5/2) > 0$, so there is a unique $\ell_* \in (3/2, 5/2)$ with $K'(\ell_*) = 0$, proving (2).

*Step 4: Brackets (1.5) and $\ell = 2$.* Let $\ell_a = 1.99855$, $\ell_m = 1.99856$, $\ell_b = 1.99857$, $\kappa_{\mathrm{lo}} = 12.910387$, $\kappa_{\mathrm{hi}} = 12.910394$. Using the localized five-block bound $\mathrm{df}_{\mathrm{bp}} = \mathrm{df}_{3,\mathrm{near2}}(12.9, 1)$ (with $r_\kappa = 0$, $r_\ell = 1/4$, so $|F - F_3| \le \mathrm{df}_{\mathrm{bp}}$ and $|F_\ell - F_{3,\ell}| \le 4\,\mathrm{df}_{\mathrm{bp}}$ for all $\kappa \ge 12.9$ and $\ell \in [15/8, 17/8]$), Stage [5e] certifies $F(\kappa_{\mathrm{lo}}, \ell_a) > 0 > F(\kappa_{\mathrm{hi}}, \ell_a)$ (so $K(\ell_a) \in (\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}})$). Letting $M_{\kappa\ell}$ be the maximum of $|F_{3,\kappa\ell}|$ over all `B` boxes intersecting $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}] \times [\ell_a, \ell_b]$ (which cover that rectangle by Lemma 7.2), the mean value theorem applied to $F_{3,\ell}(\cdot, \ell_a)$ gives $|F_{3,\ell}(\kappa, \ell_a) - F_{3,\ell}(\kappa_{\mathrm{lo}}, \ell_a)| \le (\kappa_{\mathrm{hi}} - \kappa_{\mathrm{lo}}) M_{\kappa\ell}$ for all $\kappa \in [\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}]$; adding $4\,\mathrm{df}_{\mathrm{bp}}$, Stage [5e] certifies $F_\ell < 0$ on $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}] \times \{\ell_a\}$, so $K'(\ell_a) < 0$. Likewise $K(\ell_b) \in (\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}})$ and $F_\ell > 0$ on $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}] \times \{\ell_b\}$, so $K'(\ell_b) > 0$. Therefore $\ell_* \in (\ell_a, \ell_b)$. By the mean value theorem around $\ell_m$, Stage [5e] certifies $F(\kappa_{\mathrm{lo}}, \ell) \ge F(\kappa_{\mathrm{lo}}, \ell_m) - 10^{-5} \sup_{[\ell_a, \ell_b]} |F_\ell(\kappa_{\mathrm{lo}}, \cdot)| > 0$ for all $\ell \in [\ell_a, \ell_b]$, so $K(\ell_*) > \kappa_{\mathrm{lo}}$; and $F(\kappa_{\mathrm{hi}}, \ell_m) < 0$, so $K(\ell_*) \le K(\ell_m) < \kappa_{\mathrm{hi}}$. At $\ell = 2$, Stage [5e] certifies $F(12.910, 2) > 0$, $F(12.911, 2) < 0$, and $F(13, 2) < 0$, giving $K(2) \in (12.910, 12.911)$.

*Step 5: Exact zero count and algebraic simplicity.* At $\kappa = 10$, $f(\cdot, \ell, 10)$ has no zeros on $|z| = 1$ for any $\ell \in (0, 4]$ and no zeros in $|z| < 1$ at $\ell = 4$; by the argument principle, it has no zeros in $|z| < 1$ for all $\ell \in (0, 4]$. Now fix $\ell \in (0, 4)$ and set $\kappa_* = K(\ell)$. For $\kappa \in [10, \kappa_*)$, $f(\cdot, \ell, \kappa) \ne 0$ on $|z| = 1$, so by the argument principle $f(\cdot, \ell, \kappa)$ has no zeros in $|z| < 1$. Letting $\kappa \uparrow \kappa_*$, since $f(0, \ell, \kappa_*) = 1 \ne 0$, Hurwitz's theorem shows $f(\cdot, \ell, \kappa_*)$ has no zeros in $|z| < 1$ (no growth at $\kappa = K(\ell)$).

Moreover, $f_z(-1, \ell, \kappa_*) > 0$: for $\kappa_* \le 26$ by Stage [5] and Lemma 7.1(1); for $\kappa_* \ge 26$ and $\ell \in [1/4, 4)$ by Stage [2c]; and for $\kappa_* \ge 26$ and $\ell \in (0, 1/4)$ because $b_{\mathrm{hi}} \ell \ge B(\ell) = (A(\ell) + e)/\kappa_* \ge (A_{\mathrm{lo}} - \mathrm{df}_1(26, 1))/\kappa_*$ implies $\kappa_*(1 - p_1(\ell)) \ge c_p (A_{\mathrm{lo}} - \mathrm{df}_1(26, 1))/b_{\mathrm{hi}} > 2 \cdot 26\,\mathrm{df}_1(26, 2) \ge 2 \kappa_* \sup_{|z|=2} |E|$ (Stage [2c]). Thus $z = -1$ is the sole zero of $f(\cdot, \ell, \kappa_*)$ on $\{|z| \le 1\}$, and it is simple. Choose $\rho \in (0, 1/2)$ so that $f(\cdot, \ell, \kappa_*)$ has no zero on $0 < |z + 1| \le \rho$, and then by compactness choose $\eta \in (0, \rho/2)$ so that $f(\cdot, \ell, \kappa_*)$ has no zero on $\{|z| \le 1 + \eta\} \setminus \{|z + 1| < \rho\}$. Then $f(\cdot, \ell, \kappa_*)$ is nonvanishing on $|z| = 1 + \eta$ and has a single zero (counted with multiplicity) in $|z| < 1 + \eta$. By Rouché's theorem, for $\kappa > \kappa_*$ sufficiently close to $\kappa_*$, $f(\cdot, \ell, \kappa)$ has exactly one zero (counted with multiplicity) in $|z| < 1 + \eta$. Since $f(-1, \ell, \kappa) < 0 < 1 = f(0, \ell, \kappa)$, the intermediate value theorem gives a zero in $(-1, 0) \subset \{|z| < 1\}$, so $f(\cdot, \ell, \kappa)$ has exactly one zero (counted with multiplicity) in $|z| < 1$. Because $f(\cdot, \ell, \kappa) \ne 0$ on $|z| = 1$ for all $\kappa \in (\kappa_*, \infty)$, the argument principle preserves this count of $1$ for all $\kappa > \kappa_*$, and $f(-1, \ell, \kappa) < 0 < f(0, \ell, \kappa)$ again forces the unique zero $z_0$ to lie in $(-1, 0)$ and be simple. By Lemmas 6.1(1),(3) and 2.2(3), $\mu = 1/z_0 < -1$ is the unique eigenvalue of $M_{\kappa,\ell}$ in $\{|\mu| > 1\}$ on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$, and it is algebraically simple. $\square$

---

## 8. Computational Verification and Certified Outputs

### 8.1. Arithmetic, rounding, and elementary functions

All computations in `verify.py` use exact Python integers, `fractions.Fraction`, and `python-flint` ball arithmetic (`arb`, `acb`, `arb_series`, `arb_mat`, `acb_mat`). The file contains no `float` or `complex` literals, no calls to `float`, `complex`, `round`, `eval`, or `exec`, and no `assert` statements (all checks call `require`, which stays active under `python3 -O`).

All computations in `iv.hpp` and `verify_core.cpp` use IEEE-754 binary64 intervals under permanent `FE_UPWARD` rounding, compiled with
```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror -frounding-math -ffp-contract=off \
    -mno-fma -mfpmath=sse -msse2 -fno-fast-math -fno-math-errno -pthread
```
The main thread and every worker thread call `iv::set_round_up_and_check()` before executing any interval operation, checking `fegetround() == FE_UPWARD` and `volatile` directed-rounding probes on addition, subtraction, multiplication, and division. Downward-rounded operations use exact sign-flip duality (`add_dn(a, b) = -((-a) + (-b))`, `sub_dn(a, b) = -(b - a)`, `mul_dn(a, b) = -((-a) * b)`, `div_dn(a, b) = -((-a) / b)`). Every decimal floating-point literal in `iv.hpp` and `verify_core.cpp` is an exact dyadic binary64 number; all non-dyadic constants (`LN2`, `PI`, `PI2_0`/`PI2_1`, `INV_N[20]`) are stored as hex-float brackets and verified by Stage [1]. Every `NaN`, infinity, or overflow produces `nan_iv()` and propagates; every acceptance test is a strict finite comparison that evaluates to `false` on `NaN`. Neither file contains a runtime `assert`, and `fmt_hex` formats binary64 outputs directly from their 64-bit representations without `printf` rounding.

No `libm` transcendental functions are called (verified by `nm -u` in Stage [4]; `std::strtod` appears solely in the standalone diagnostic `--probe-iv` parser, never in the verification path):

- **Square root:** In `iv.hpp`, `std::sqrt` supplies only an initial guess, adjusted via `next_up`/`next_dn` and certified by directed-rounding squaring. In `verify_core.cpp`, `std::sqrt` is called only inside heuristic routines constructing the candidate Cholesky witness $L$ of Lemma 4.5(2) (and a branch returning the certified Frobenius norm) and the candidate bordering vectors $u_0, v_0$ in `heur_sing_vecs` (with imaginary parts forced to `0.0` in Part A1), all of which are certified a posteriori.
- **Exponential and hyperbolic functions:** For $x \le 700$, `exp_up` and `exp_dn` reduce $x = k \ln 2 + r$ with $r \in [0, 3/4]$ (using `[LN2_LO, LN2_HI]`, clamping $x < -700$ to $-700$ for `exp_up` and returning $0$ for `exp_dn`), set $t = r/4 \in [0, 3/16]$, evaluate the degree-$12$ Taylor–Horner sum (all terms nonnegative; `exp_up` adds $2^{-62} > e^{3/16}(3/16)^{13}/13!$), square twice, and multiply by the exact bit-constructed $2^k$. Then `iv_sinh` and `iv_cosh` use monotonicity on $\mathbb{R}$ and $[0, \infty)$, and `iv_tanh_sech2` uses $e^{-2|x|}$ for $|x| \le 300$ and $4 e^{-600} < 2^{-100}$ for $|x| > 300$.
- **Sine and cosine:** For $|x| \le 4096$, `sincos_pt` reduces $x = k(\pi/2) + r$ with $|k| \le 4096$ using the split constant `PI2_0` (bottom $12$ significand bits zero, so $2^{40}\,\text{PI2\_0} \in \mathbb{Z}$) plus `[PI2_1_LO, PI2_1_HI]`, checks $r \subset [-1, 1]$, and evaluates Taylor–Horner sums of degree $19$ for $\sin$ (tail $1/21! < 2^{-65}$) and degree $20$ for $\cos$ (tail $1/22! < 2^{-69}$), falling back to $[-1, 1]$ outside $|x| \le 4096$ or if $r \not\subset [-1, 1]$. For intervals of width $\le 6.5$, `iv_sincos` expands around the midpoint (or four equal-split subinterval midpoints, each of half-width $< 1$) via the angle-addition formulas.
- **Entire scaled-symbol functions:** For $|\kappa| \le 1$, `sinhc` (and its `RJ2` jet) truncates at $j = 10$ (tail $\le 2 \cdot 22 \cdot 21 / 23! < 2^{-64}$ for $f, f', f''/2$), `sigma2` truncates at $j = 14$ (tail $\le 2 \cdot 26 \cdot 25 \cdot 2^{29} / 30! < 2^{-64}$), and $(\kappa\cosh\kappa - \sinh\kappa)/\kappa^3$ truncates at $j = 10$ (tail $\le 2 \cdot 22 / 23! < 2^{-64}$). For $|z| \le 4$, `chi4` (and its `CJ2` jet) truncates at $j = 20$ (tail $\le 4 \cdot 38 \cdot 37 \cdot 4^{36} / 42! < 2^{-70}$, multiplied by $1, |p|, |p|^2$ for the $0$-th, $1$-st, and $2$-nd $\kappa$-jet components). All loop bounds and tail inequalities are verified in Stage [1].

### 8.2. Verification pipeline and slab parameters

Running `verify.py` executes five stages in sequence:

1. **Stage [1] (source and constant audit):** Computes SHA-256 digests of `iv.hpp` and `verify_core.cpp`, verifies all hex-float brackets (at $\max(\text{prec}, 128)$ bits so the split `PI2` bracket is resolved even at `--prec 64`), Taylor-remainder bounds, loop bounds, `C_TAIL_SC = 20.0`, the $15$-term `J2` product (`operator*` and `J2Acc::add_mul`) and $10$-term `J2Acc::add_mul_k`, $\pi\sinh 1 < 4$, the $w'$ polynomial identity of Lemma 4.1(3), the $4$-point Lagrange constant $36 \cdot 2^{-24}$, $|d - 1/d| < |d|$ on $[7/4, 25/4] + i[-1/4, 1/4]$, and the three cases of Lemma 3.2(2).
2. **Stage [2] (analytic and `arb` enclosures):** Stage [2a] executes Lemma 3.3(2) (the $z \ge 256$ bound, scaled and unscaled bisections with $|m|^2 < 98/100$, and the `mid`, `far`, and $\Omega \ge 40$ bounds). Stage [2b] certifies the $\Psi$ strips on $[7/4, 25/4] + i[0, 1/4]$ and runs `five_block_cert` ($r = 16$) in mode $3$ across the $16$ overlapping bands at $\kappa_0 \in \{10, 11\}$ ($r_\kappa = 0$) and $\kappa_0 \in \{25/2, 14, 16, 20, 24\}$ ($r_\kappa = 1/4$) for $z_{\max} \in \{1, 2\}$, on the localized band $[29/8, 35/8]$ at $\kappa_0 = 12.9$ ($r_\kappa = 0$, $z_{\max} = 1$), and in mode $1$ at $\kappa_0 = 26$ ($r_\kappa = 1/4$, $z_{\max} \in \{1, 2\}$). Stage [2c] encloses $f_1$ and its derivatives via `arb_series` (with `cap = 4`, using orders $0, 1, 2$ of $\psi(\nu + 1) = (\log\Gamma(\nu + 1))'/\nu'$) and closes Regime III ($\kappa \ge 26$).
3. **Stage [3] (basis table):** In $\max(\text{prec}, 256)$-bit `arb`, computes and quantizes $\hat d_n(j h_0)$, `rN_hi`, `rN2_hi`, $\tau_{\mathrm{cont}}$, and $\tau_{\mathrm{trap}, s}$ ($s \in \{1, 2, 4, 8\}$), writing a little-endian binary file with an 8-word header and 64-bit FNV-1a checksum. `verify_core.cpp` validates the file size, checksum, header, and every integer range upon loading.
4. **Stage [4] (C++ kernel):** Compiles `verify_core.cpp`, checks `nm -u` against the forbidden `libm` symbol list, and executes Parts A0, A1, A2, and B (plus the $12$ `BP` evaluations). Top-level tasks are assigned dynamically to worker threads, and each task writes into its own string buffer emitted in fixed lexicographic order, so the box dump is independent of thread count.
5. **Stage [5] (exact partition audit and Regime II closure):** Parses every hex-float into an exact `Fraction`, verifies all $16$ partitions (`A0`, six `A1` slabs, eight `A2` slabs, and `B`) with `PartitionStack` (Lemma 7.2), verifies every `A2` `SKIP` rule (checking $\pi < \pi_{\mathrm{hi}}$), verifies strictly positive margins, closes Lemma 7.1 on the three $\kappa$-bands $[10, 25/2]$, $[25/2, 16]$, $[16, 26]$ for $\ell \in (0, 1/4]$ and boxwise for $\ell \in [1/4, 4]$, checks $F > 0$ on $[10, 25/2]$ and $F_\kappa, F_\ell, K'', f_z(-1)$ on every zero-containing box in $[25/2, 26]$, and checks the `BP` brackets.

The six Part A1 corner slabs all use $s_0 = 1/4$ (so $q_s = 1/15$, $d_0 = R_d/16$, $w_0 = R_L/4$) and stride $2$ ($h = 1/32$):

| Slab | Coords | $[\kappa_0, \kappa_1]$ | $\alpha$ | $\rho$ | $R_L$ | $R_d$ | $d_0$ | $w_0$ |
|---|---|---|---|---|---|---|---|---|
| `A1[0]` | scaled | $[0, 1]$ | $1$ | $3/32$ | $1/16$ | $1/32$ | $1/512$ | $1/64$ |
| `A1[1]` | unscaled | $[1, 3/2]$ | $1$ | $3/32$ | $1/16$ | $1/32$ | $1/512$ | $1/64$ |
| `A1[2]` | unscaled | $[3/2, 5/2]$ | $3/4$ | $3/32$ | $3/32$ | $3/32$ | $3/512$ | $3/128$ |
| `A1[3]` | unscaled | $[5/2, 9/2]$ | $1/2$ | $1/8$ | $1/8$ | $1/4$ | $1/64$ | $1/32$ |
| `A1[4]` | unscaled | $[9/2, 7]$ | $5/16$ | $3/32$ | $1/8$ | $5/16$ | $5/256$ | $1/32$ |
| `A1[5]` | unscaled | $[7, 10]$ | $1/4$ | $3/32$ | $3/32$ | $1/4$ | $1/64$ | $3/128$ |

In Part A2, each slab starts with its base $(\rho, \text{stride})$ below. Away from $\ell = 0$, `a2_rec` may switch a box (matching `BoxEnv::stride` and `Cert::stride`, enforced in `eval_pert` and `vec_tail_N2`) to a coarser stride with a wider strip still strictly inside $(0, 2)$: $(\rho, \text{stride}) = (3/16, 4)$ on `A2[4]` and `A2[5]` for $\ell_0 \ge 1/16$ (so $[\alpha - \rho, \alpha + \rho] = [1/8, 1/2]$ and $[1/16, 7/16]$), and $(\rho, \text{stride}) = (3/8, 8)$ on `A2[0e]` and `A2[1]`–`A2[3]` for $\ell_0 \ge 1/4$ (so $[\alpha - \rho, \alpha + \rho] \subset [1/8, 11/8]$), falling back to the base $(\rho, \text{stride})$ whenever $\eta_{\mathrm{quad}}$ exceeds the threshold or $\frac{1}{8}|g_0|$.

| Slab | Coords | Domain $(\kappa \times d \times w)$ | $\alpha$ | Base $(\rho, s)$ | `SKIP` rule |
|---|---|---|---|---|---|
| `A2[0c]` | scaled | $[0, 3/8] \times [0, 16] \times [0, 4]$ | $1$ | $(1/4, 4)$ | $\delta_1 \le 1/512,\; \Omega_1 \le 1/64$ (`A1[0]`) |
| `A2[0d]` | scaled | $[3/8, 1] \times [0, 1] \times [0, 1]$ | $1$ | $(1/4, 4)$ | $\delta_1 \le 1/512,\; \Omega_1 \le 1/64$ (`A1[0]`) |
| `A2[0e]` | unscaled | $[3/8, 1] \times [0, 4] \times [0, 1]$ | $1$ | $(1/4, 4)$ | $\ell_1 \le \kappa_0^4,\; u_1 \le \kappa_0^4/4$ (`A2[0d]`) |
| `A2[1]` | unscaled | $[1, 3/2] \times [0, 4] \times [0, 1]$ | $1$ | $(1/4, 4)$ | $\ell_1 \le 1/512,\; \pi_{\mathrm{hi}} u_1 \le \kappa_0/64$ (`A1[1]`) |
| `A2[2]` | unscaled | $[3/2, 5/2] \times [0, 4] \times [0, 1]$ | $3/4$ | $(1/4, 4)$ | $\ell_1 \le 3/512,\; \pi_{\mathrm{hi}} u_1 \le 3\kappa_0/128$ (`A1[2]`) |
| `A2[3]` | unscaled | $[5/2, 9/2] \times [0, 4] \times [0, 1]$ | $1/2$ | $(1/4, 4)$ | $\ell_1 \le 1/64,\; \pi_{\mathrm{hi}} u_1 \le \kappa_0/32$ (`A1[3]`) |
| `A2[4]` | unscaled | $[9/2, 7] \times [0, 4] \times [0, 1]$ | $5/16$ | $(1/8, 2)$ | $\ell_1 \le 5/256,\; \pi_{\mathrm{hi}} u_1 \le \kappa_0/32$ (`A1[4]`) |
| `A2[5]` | unscaled | $[7, 10] \times [0, 4] \times [0, 1]$ | $1/4$ | $(1/8, 2)$ | $\ell_1 \le 1/64,\; \pi_{\mathrm{hi}} u_1 \le 3\kappa_0/128$ (`A1[5]`) |

In Part B, `b_rec` partitions $[10, 26] \times [0, 4]$ from the three $\kappa$-bands $[10, 25/2]$, $[25/2, 16]$, $[16, 26]$ and eight $\ell$-slices aligned at $0, 1/4, 1/2, 1, 3/2, 2, 5/2, 13/4, 4$, taking $T_0 = 6$ for $\kappa_{b,0} \ge 12$ and $T_0 = \lfloor 16 \kappa_{b,0} \rfloor / 32 \le \kappa_{b,0}/2$ for $\kappa_{b,0} < 12$, with $64$ order-$8$ steps on $[-T_0, T_0]$.

### 8.3. Certified outputs

All bounds below are outward-rounded exactly as printed in `check_output.txt` (from `verify.py --threads 2 --prec 256`, with `basis_prec=256`, `nm_checked=True`, `elapsed: 1506.091s`, peak RSS `341156` KiB, ending in `VERIFIED`).

- **Source SHA-256 digests (Stage [1]):**
  - `iv.hpp`: `a0a95b062f9433af08ed83605446f60e5a33cb7c213c371e3a0454c8f84d15a0`
  - `verify_core.cpp`: `2aa85d21b9e41eeced334c232a312948271cf788625a6afe477f37974abc53d5`
  - Scaled high-frequency tail (Lemma 3.2(2)): `C_tail_max <= 18.6562 < 20`.
- **Stage [2a] (Lemma 3.3(2)):** `z256 <= 0.7998`, `sc <= 0.9899` (325 boxes), `un <= 0.9900` (3567 boxes), `mid <= 0.6757`, `far <= 0.2608`, `om40 <= 0.7893` (upper bounds on $|m_{\mathrm{un}}|$, all strictly below $1$).
- **Stage [2b] (five-block supersolution, $r = 16$, Lemma 6.3):** `df3(10, z=2) <= 5.024e-03`, `df3(11, z=2) <= 3.428e-04`, `df3(12.5, z=2) <= 2.852e-05`, `df3(12.5, z=1) <= 1.471e-06`, `df3_near2(12.9, z=1) <= 1.708e-07`, `df1(26, z=2) <= 9.142e-04`, `df1(26, z=1) <= 1.929e-04`, and `H(26) <= 0.1888`.
- **Stage [2c] (Regime III, $\kappa \ge 26$):** `cp_lo >= 0.5608`, `omp_lo >= 0.1520`, `A_lo >= 0.9999`, and `im_err0 <= 1.047e-02` (against `cp_lo >= 0.5608`).
- **Stage [3] (basis table, $N = 36$, $N_2 = 120$, $M = 176$, $J = 2304$):** FNV-1a checksum `0xdaa984fc4e69aa45`, `eta_S <= 6.291e-23`, `tau_cont <= 1.814e-20`, `tau_trap1 <= 3.450e-22`, `tau_trap2 <= 3.367e-22`, `tau_trap4 <= 3.202e-22`, `tau_trap8 <= 2.282e-17`, `rN_max <= 2.247e-02` (on $[0, 8]$), and `rN2_max <= 8.960e-04` (on $[0, 12]$).
- **Stage [5a] (Part A0 on $[0, 3/8] \times [0, 16] \times [4, 40] \times [-5, 5]$):** `4142` boxes, `max_m <= 0.999999` (exact maximum upper bound `0x1.ffffbd609d4d7p-1` $< 1$; `a0_rec` stops subdividing a box as soon as its certified upper bound is strictly less than $1$).

**Stage [5b] (Part A1 corner slabs, 102 boxes total, 23210 sub-boxes):**

| Slab | `boxes` | `c01_lo >=` | `c20_lo >=` | `margin_lo >=` | `sub` |
|---|---|---|---|---|---|
| `A1[0]` | 17 | 0.729175 | 6.263702 | 0.00027092 | 2210 |
| `A1[1]` | 17 | 0.246481 | 2.388332 | 0.00010238 | 3364 |
| `A1[2]` | 8 | 0.152880 | 1.675933 | 0.00018853 | 2966 |
| `A1[3]` | 16 | 0.177912 | 2.785220 | 0.00037330 | 2836 |
| `A1[4]` | 20 | 0.297516 | 5.271297 | 0.00076907 | 4580 |
| `A1[5]` | 24 | 0.321274 | 8.184967 | 0.00050759 | 7254 |

**Stage [5c] (Part A2 outer slabs, 93265 boxes total):** Here `a2_rec` stops subdividing as soon as the certified margin is strictly positive, so `min_margin` reflects the tightest stopping margin rather than the infimum of $|g_{\mathrm{full}}|$.

| Slab | `total` | `SKIP` | `NORM` | `DIR` | `GRU` | `min_margin >=` |
|---|---|---|---|---|---|---|
| `A2[0c]` | 2231 | 2 | 89 | 364 | 1776 | 9.416e-08 |
| `A2[0d]` | 3807 | 4 | 0 | 97 | 3706 | 4.614e-08 |
| `A2[0e]` | 13850 | 74 | 3078 | 10558 | 140 | 1.596e-05 |
| `A2[1]` | 14154 | 103 | 0 | 718 | 13333 | 1.110e-08 |
| `A2[2]` | 10483 | 112 | 0 | 1103 | 9268 | 4.168e-09 |
| `A2[3]` | 11245 | 211 | 0 | 1353 | 9681 | 6.635e-08 |
| `A2[4]` | 12923 | 109 | 0 | 1011 | 11803 | 5.635e-08 |
| `A2[5]` | 24572 | 199 | 0 | 174 | 24199 | 1.737e-08 |

**Stage [5d] (Part B on $[10, 26] \times [0, 4]$):** `20215` boxes (`1814` zero-containing boxes), `max_E_hi <= 1.177e-01`, `max_im0 <= 4.404e-01` (against `cp_lo >= 0.5608`), `max_Bo <= 1.255e-02` ($< 1/2$), `min_F_le12.5 >= 0.015621`, `max_Fk <= -0.038553`, `max_Fl_L <= -0.066822`, `min_Fl_R >= 0.063725`, and `min_Kpp >= 0.023483` (evaluated via `arb` ball arithmetic on (7.2)).

**Stage [5e] (refined bracket points, 12 `BP` evaluations):** Exact binary64 enclosures of $F_3$ and $F_{3,\ell}$ (with `df_bp <= 1.708e-07`, `4 * df_bp <= 6.832e-07`, and `|F_{3,kl}| <= 0.0832` on the unique covering `B` box $[12.5, 14.25] \times [1.998046875, 2]$) certify $\ell_* \in (1.99855, 1.99857)$, $K(\ell_*) \in (12.910387, 12.910394)$, and at $\ell = 2$: $F(12.910) > 0$, $F(12.911) < 0$, $F(13) < 0$.

| `BP` tag | $F_3$ lower | $F_3$ upper | $F_{3,\ell}$ lower | $F_{3,\ell}$ upper |
|---|---|---|---|---|
| `l2_12910` | `0x1.043ef9c8d6ff0p-14` | `0x1.04438fa9bf34cp-14` | `0x1.7be69305b5170p-10` | `0x1.7be7293958c7bp-10` |
| `l2_12911` | `-0x1.8ac28a0908746p-14` | `-0x1.8abe1f77919a4p-14` | `0x1.8c3e8e51d951dp-10` | `0x1.8c3f1e91aae47p-10` |
| `l2_13` | `-0x1.ca85e42664990p-7` | `-0x1.ca85db8f7d621p-7` | `0x1.ceb584097679ep-8` | `0x1.ceb5a73e5543bp-8` |
| `la_klo` | `0x1.279593a423c77p-21` | `0x1.29c1812a4dce4p-21` | `-0x1.5c361f5e3d9c2p-17` | `-0x1.5bef2936d6bdcp-17` |
| `la_khi` | `-0x1.23a115f96a2a2p-21` | `-0x1.217b1484681b8p-21` | `-0x1.4d95db5b50881p-17` | `-0x1.4d4fae2ce044cp-17` |
| `la_box` | `-0x1.c7d1199b250aap-16` | `0x1.c801fc8d35428p-16` | `-0x1.28623823cdf34p-13` | `0x1.fb92e1d2d10c8p-14` |
| `lb_klo` | `0x1.27a039f3dcf38p-21` | `0x1.29b620905eeadp-21` | `0x1.52fefc14203a9p-17` | `0x1.53432297d141cp-17` |
| `lb_khi` | `-0x1.23a4fb1f3382fp-21` | `-0x1.2175853f59dfdp-21` | `0x1.619d4eb85a5aep-17` | `0x1.61e4b229659dcp-17` |
| `lb_box` | `-0x1.c7d0835c30599p-16` | `0x1.c8016a099df9ep-16` | `-0x1.fadcdbf8a9e05p-14` | `0x1.28bc1e51efd63p-13` |
| `kstar_lo_m` | `0x1.2790514e3640dp-21` | `0x1.29b85413cc077p-21` | `-0x1.26e277c4a1cc9p-23` | `-0x1.15483af725108p-23` |
| `kstar_lo` | `-0x1.09695b4a0c78fp-12` | `0x1.0a91d351c6b42p-12` | `-0x1.5d8afe55e6ab3p-10` | `0x1.5d74572311f30p-10` |
| `kstar_hi` | `-0x1.23b048cf58268p-21` | `-0x1.21791f33dee97p-21` | `0x1.406b0deb168d2p-22` | `0x1.4979b0684ca05p-22` |

---

## 9. Relation to Earlier Work, Scope, and References

### 9.1. Relation to earlier work

Problem PC-90357 was posed by Zhang and Cui in [1], who proved that for all sufficiently large $\kappa$ (with an unspecified threshold) the unstable set in $\ell$ is a single interval with asymptotic edges $12/\kappa + O(\kappa^{-2})$ and $4 - 15/\kappa + O(\kappa^{-2})$ and a single real negative growing multiplier, and who separately certified at $\ell = 2$ no growth at $\kappa = 12.910$ and growth at $\kappa = 12.911$ and $\kappa = 13$. In the accepted partial result [2], Zhang and Cui proved non-effective stability for $0 < \kappa \le \kappa_0$ and for $0 < \ell < \ell_B$ on bounded $\kappa \in (0, B]$, derived the small-$\ell$ splitting (5.1) for the weighted pair near $\mu = 1$, and established the local threshold curves $K_-(\ell) = 12/\ell + 13/3 + O(\ell)$ (for all $\kappa > 0$ and sufficiently small $\ell > 0$) and $K_+(\ell) = 15/(4 - \ell) + 2/5 + O(4 - \ell)$ (for $\ell$ near $4$ and $\kappa$ above a fixed large constant). They left open the global, effective intermediate-amplitude region away from $\ell = 0$, the alternating mode $\ell = 4$ there, the absence of extra instability windows, and the existence and uniqueness of a single minimum.

The present proof is logically self-contained (every lemma is proved directly without importing unproved results from [1], [2], or external special-function tables), and adapts several structural ideas from [1] and [2]:

- From [1]: the exponentially weighted formulation and exterior-spectrum equivalence (Section 2), the $2 \times 2$ site-$0$ Schur determinant and one-site scattering reduction with the $z_\pm = u_{\pm 1} + r^{\pm 1} d^{-1} u_0$ cancellation and $f_1$ formula (Sections 6.1–6.3), the long-wave factorization at $z = 1$ using the double zero $f(1, 0, \kappa) = f_z(1, 0, \kappa) = 0$ (Lemma 7.1(2)), and the comparison against a truncated finite-site model (Section 6.4).
- From [2]: the dual-pairing functionals $\omega_A, \omega_B$ and small-$\ell$ perturbation calculation of [2, §4] (adapted in Lemma 5.1(2) to arbitrary $\alpha \in (0, 2)$, replacing the Bäcklund multiplicity step of [2, §3] with $\dim\ker(I - K) \le 1$ from Grushin invertibility), the Birman–Schwinger tiling and the $\alpha = 1$ free-denominator square identity $s^2 - \operatorname{Re} B_\kappa - \sin^2\theta = (C - 1 + u)^2$ of [2, §5] (Lemma 3.3(1)), and the complex-$\kappa$ scaling $\tau = \kappa u$ for $\partial_\kappa$ bounds (Section 6.1).

The new elements that close the full problem globally and effectively are: (i) the effective scalar bound on $(0, 3/8]$ (Lemma 3.3(2), Stage [2a], Part A0); (ii) the Legendre-derived orthonormal basis $\{e_n\}$ with its $H^2$ tail bound, certified $(I + Y^2)^{-1}$ truncation, trapezoidal and Lagrange bounds, $N_2 = 120$ vector tail, and first-order linearized Woodbury–Grushin certificates covering all of $(0, 10] \times (0, 4]$ (Section 4, Part A2); (iii) the derivation of the Grushin Taylor identities (5.2) directly from (5.1) and the parabolic-ray Cauchy exclusion with correlated arc expansion across all six corner slabs (Section 5.2, Part A1); (iv) the self-contained proof of Lemma 6.2 via Gauss summation and telescoping, the explicit five-block supersolution at $r = 16$ with exact $(\kappa_*/\kappa_0)^4 e^{-c(\kappa_* - \kappa_0)}$ monotonicity down to $\kappa = 10$ (mode $3$) and $\kappa = 26$ (mode $1$) (Lemma 6.3); and (v) the validated second-order $(\kappa, \ell)$-jet three-site ODE scan with free-flight-factored wings certifying global uniqueness, real-analyticity, strict monotonicity, strict convexity on $[3/2, 5/2]$, algebraic simplicity of the unique growing multiplier, and the certified minimum brackets (1.5) (Sections 6.4 and 7, Part B). Our independent re-certification at $\ell = 2$ agrees with the three points reported in [1].

### 9.2. Scope and limitations

Theorem 1.1 resolves strictly the linear spectral problem posed in [1]: existence (and uniqueness, sign, and algebraic simplicity) of eigenvalues of $M_{\kappa,\ell}$ with $|\mu| > 1$ on $\ell^2(\mathbb{Z}; \mathbb{C}^2)$ for each fixed transverse wavenumber $q \in (0, \pi]$. It does not address nonlinear stability or instability of the axial pulse (1.2), decay rates or embedded eigenvalues on the unit circle $|\mu| = 1$ (including at $\kappa = K(\ell)$ or $\ell = 0$), continuous-spectrum scattering, or dispersive shocks. In addition, the verifier in `verify_core.cpp` assumes an `x86_64` SSE2 IEEE-754 binary64 environment honoring `FE_UPWARD` under the stated compiler flags.

### 9.3. References

Only sources directly read and consulted are listed below.

1. Xinglang Zhang and Zhiqing Cui, *A transverse instability band for a square lattice*, 18 December 2026, Physics Commons issue #3302, https://github.com/OpenRSI-Foundation/physics-commons/issues/3302 (companion proof: https://github.com/DelicateNorman/transverse-pulse-band/blob/a7d2f570ceaf70bd19b8143561b2ba00ce1df5ed/proof.md).
2. Xinglang Zhang and Zhiqing Cui, *Long transverse waves and small axial pulses*, 19 December 2026, Physics Commons issue #3392 (accepted partial result for PC-90357), https://github.com/OpenRSI-Foundation/physics-commons/issues/3392 (submission proof: https://github.com/DelicateNorman/pc-90357-wave/blob/e789a0b64809182be2bd9b5cc4e5946598bc58d0/submission/proof.md).
