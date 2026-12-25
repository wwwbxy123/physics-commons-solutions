# Positive-Measure Interval Spectrum for the Two-Flux ("Moth") Hofstadter Model

## 1. Main Result

We address the Milestone of PC-90828 for the two-flux ("moth") Hofstadter Hamiltonian $H(\alpha_1, \alpha_2)$ on $\ell^2(\mathbb{Z}^2)$ introduced by Osterloh, Baig, Santos, Zoller, and Lewenstein (2005), where magnetic fluxes $2\pi\alpha_1$ and $2\pi\alpha_2$ alternate between even and odd columns. Passing to the Fourier transform along the translation-invariant vertical direction yields the direct integral over $\nu \in [0, 2\pi)$ of two decoupled one-dimensional discrete Schrödinger operators on $\ell^2(\mathbb{Z})$, namely
$$
(h_\nu u)_m = u_{m+1} + u_{m-1} + 2\cos(2\pi \alpha_{s(m)} m - \nu)\, u_m, \qquad s(m) = \begin{cases} 1, & m \text{ even}, \\ 2, & m \text{ odd}, \end{cases}
$$
and the $(\alpha_1 \leftrightarrow \alpha_2)$-swapped chain $\tilde{h}_\nu$ with $\tilde{s}(m) = 2$ for even $m$ and $\tilde{s}(m) = 1$ for odd $m$, giving
$$
S(\alpha_1, \alpha_2) := \sigma(H(\alpha_1, \alpha_2)) = \overline{\bigcup_{\nu \in [0, 2\pi)} \big(\sigma(h_\nu) \cup \sigma(\tilde{h}_\nu)\big)}.
$$

Fix the rational parameter square
$$
Q := [a_1^* - \rho_0,\, a_1^* + \rho_0] \times [a_2^* - \rho_0,\, a_2^* + \rho_0] \subset [0, 1]^2,
$$
with
$$
a_1^* = \frac{19422}{100000}, \qquad a_2^* = \frac{45455}{100000}, \qquad \rho_0 = \frac{8}{100000}, \qquad \operatorname{mes}_2(Q) = 2.56 \times 10^{-8}.
$$
Let $\omega := (2\alpha_1, 2\alpha_2) \in \mathbb{T}^2$, let $\lVert z \rVert_{\mathbb{T}^2} := \max(\lVert z_1 \rVert_{\mathbb{T}}, \lVert z_2 \rVert_{\mathbb{T}})$ where $\lVert t \rVert_{\mathbb{T}} := \operatorname{dist}(t, \mathbb{Z})$, and define the simultaneous Diophantine set
$$
\mathcal{D}_{\mathrm{sim}} := \left\{ (\alpha_1, \alpha_2) \in [0, 1]^2 : \lVert j\omega \rVert_{\mathbb{T}^2} \ge \frac{1}{5\lvert j \rvert} \text{ for all } j \in \mathbb{Z} \setminus \{0\} \right\}
$$
and the standard dual Diophantine sets
$$
\mathrm{DC}_t := \left\{ \omega \in \mathbb{T}^2 : \lVert k \cdot \omega \rVert_{\mathbb{T}} \ge \frac{t}{\lvert k \rvert_1^3} \text{ for all } k \in \mathbb{Z}^2 \setminus \{0\} \right\}, \qquad t > 0,
$$
where $\lvert k \rvert_1 = \lvert k_1 \rvert + \lvert k_2 \rvert$. Set
$$
\mathcal{E} := \left\{ (\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}} : (2\alpha_1, 2\alpha_2) \in \bigcup_{t > 0} \mathrm{DC}_t \right\}.
$$

**Theorem 1.1 (Main Theorem).**
*The measurable set $\mathcal{E} \subset Q \subset [0, 1]^2$ satisfies*
$$
\operatorname{mes}_2(\mathcal{E}) \ge 2.53905 \times 10^{-8} > 0,
$$
*and for every $(\alpha_1, \alpha_2) \in \mathcal{E}$ there exists $\varepsilon = \varepsilon(\alpha_1, \alpha_2) > 0$ such that*
$$
[\overline{E} - \varepsilon,\, \overline{E}] \subset S(\alpha_1, \alpha_2) \qquad \text{and} \qquad [-\overline{E},\, -\overline{E} + \varepsilon] \subset S(\alpha_1, \alpha_2),
$$
*where $\overline{E} = \sup S(\alpha_1, \alpha_2) > 3.486$. In particular, the set of $(\alpha_1, \alpha_2) \in [0, 1]^2$ for which $S(\alpha_1, \alpha_2)$ contains a non-empty open interval has positive two-dimensional Lebesgue measure.*

### Overview of the Proof

The direct obstruction to applying the edge-interval theorem of Goldstein, Schlag, and Voda (2019, Theorem C) at a fixed computable scale is that Theorem C requires an initial scale $N_0 \ge (B_0 + S_V + \gamma^{-1})^C$ with an ineffective exponent $C(a, b, \rho)$ and small large-deviation exponents $\mathfrak{d} \ll \delta \ll \mu \ll \beta \ll \sigma$, making $N_0$ far beyond direct numerical reach. We resolve this in three stages:

1. **Certified finite-scale base (`verify.py`, Section 4).** On the box $Q$, exact rational arithmetic and 35-digit `arb` interval arithmetic certify: (i) simultaneous Diophantine clearance for $1 \le j \le 120$ and $\operatorname{mes}_2(\mathcal{E}) \ge 2.53905 \times 10^{-8}$; (ii) a bulk M-matrix Green's function decay bound at radius $L_{\mathrm{bulk}} = 20$ on the complement of the peak neighborhood $U_{\mathrm{bulk}}(0.034) \subset \mathbb{T}^2$; (iii) a spectral gap $\Delta_{100} \ge 0.096$ at $L_0 = 100$ and strict concavity $-\mathfrak{H}(\overline{E}_{36}) \ge 24.2 I$ on the inner square $[-0.006, 0.006]^2 \times Q$, transferred rigorously to $L_0 = 100$; and (iv) an outer-annulus upper bound $\overline{E}_{100}(\overline{x} + u) < \overline{E}_{100}(\overline{x}) - 10^{-5}$ on $([-0.034, 0.034]^2 \setminus (-0.006, 0.006)^2) \times Q$.
2. **Deterministic M-matrix edge multiscale induction (Section 5).** Using only elementary M-matrix monotonicity, a weighted maximum principle, a 1-bad-block resolvent gluing lemma, a quadratic Rayleigh-quotient eigenvalue shift bound, and a one-variable Cauchy--Taylor transfer lemma—with no large-deviation estimates—we propagate Green's function decay ($\gamma_s \ge 0.22$), subexponential prefactor ($\log M_s \le 0.05 L_s^{0.85}$), and uniform non-degenerate concavity ($\nu_s \ge 23.5$) along the explicit scale sequence $L_0 = 100$, $L_1 = 2000$, $L_{s+1} = 2\lceil L_s^{1.35}/2 \rceil$ to all $s \ge 0$ simultaneously for every $(\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}}$. Crucially, this induction is completely independent of the dual Diophantine parameter $t$ in $\mathrm{DC}_t$.
3. **2-sublattice adaptation of Goldstein--Schlag--Voda Theorem C (Section 6).** For any fixed $(\alpha_1, \alpha_2) \in \mathcal{E}$ with $\omega \in \mathrm{DC}_t$, we choose $s$ large enough that $N_0 = L_s$ exceeds the $t$-dependent threshold of the 2-sublattice extension of Goldstein--Schlag--Voda (2019, Theorem C). We verify all four edge conditions $(\underline{A})$--$(\underline{D})$ at $N_0 = L_s$ for $\widetilde{H} = -h$, establish the positive Lyapunov exponent $L(E) \ge \frac{1}{2}\operatorname{arccosh}(\lvert E \rvert / 2) > 0.50$ via a self-contained Herman subharmonic bound, and verify every prerequisite of the 2-sublattice extension of Theorem C using only opened peer-reviewed sources (Duarte--Klein 2019, Goldstein--Schlag 2008, Goldstein--Schlag--Voda 2016/2024, Goldstein--Schlag--Voda 2019).

---

## 2. Two-Phase Embedding, Symmetries, and Self-Contained Herman Bound

### 2.1 Two-Phase Family and Spectral Identity

For $y = (y_1, y_2) \in \mathbb{T}^2 = (\mathbb{R}/\mathbb{Z})^2$ and $(\alpha_1, \alpha_2) \in [0, 1]^2$, define the bounded self-adjoint operator $h_y = h_y(\alpha_1, \alpha_2)$ on $\ell^2(\mathbb{Z})$ by
$$
(h_y u)_m = u_{m+1} + u_{m-1} + v_m(y)\, u_m, \qquad v_m(y) = \begin{cases} 2\cos(2\pi(y_1 + m\alpha_1)), & m \text{ even}, \\ 2\cos(2\pi(y_2 + m\alpha_2)), & m \text{ odd}. \end{cases}
$$
Let $h_J(y)$ denote the Dirichlet restriction of $h_y$ to a finite interval $J = [a, b] \cap \mathbb{Z}$, and let $\overline{E}_J(y) := \sup\sigma(h_J(y))$ and $\overline{E}_L(y) := \overline{E}_{[-L, L]}(y)$. Define $\omega := (2\alpha_1, 2\alpha_2)$ and the shift map $T(y) := y + \omega$ on $\mathbb{T}^2$.

**Lemma 2.1 (Translation, Reflection, Chiral, and Spectral Identities).**
*For all $y \in \mathbb{T}^2$, $(\alpha_1, \alpha_2) \in [0, 1]^2$, $k \in \mathbb{Z}$, and $a \le b$:*
1. *(Even translation covariance)* $h_{2k + [a, b]}(y)$ *is unitarily equivalent (via index shift by $2k$) to* $h_{[a, b]}(y + k\omega)$.
2. *(Exact reflection symmetry)* *For every $L \ge 0$, the reflection unitary $(R u)_m = u_{-m}$ on $\ell^2([-L, L])$ satisfies $R h_{[-L, L]}(y) R^{-1} = h_{[-L, L]}(-y)$. In particular, $\overline{E}_L(-y) = \overline{E}_L(y)$ on $\mathbb{T}^2$, so the fixed point*
   $$
   \overline{x} := \left(0,\, \tfrac{1}{2}\right) \in \mathbb{T}^2
   $$
   *satisfies $\overline{E}_L(\overline{x} - u) = \overline{E}_L(\overline{x} + u)$ for all $u \in \mathbb{R}^2$. Whenever $\overline{E}_L$ is a simple eigenvalue at $\overline{x}$, it is real-analytic near $\overline{x}$ with $\nabla \overline{E}_L(\overline{x}) = 0$.*
3. *(Bipartite chiral symmetry)* *The unitary $(U u)_m = (-1)^m u_m$ on $\ell^2(\mathbb{Z})$ satisfies $U h_y U^{-1} = -h_{y + (1/2, 1/2)}$.*
4. *(Minimality and spectrum identification)* *If $\omega = (2\alpha_1, 2\alpha_2) \in \mathrm{DC}_t$ for some $t > 0$, then for every $y \in \mathbb{T}^2$ and every $\nu \in [0, 2\pi)$,*
   $$
   \sigma(h_y) = \sigma(h_\nu) = \sigma(\tilde{h}_\nu) = S(\alpha_1, \alpha_2) = -S(\alpha_1, \alpha_2).
   $$

*Proof.*
(1) For even $m = 2r$, $v_{2k+2r}(y) = 2\cos(2\pi(y_1 + 2k\alpha_1 + 2r\alpha_1)) = v_{2r}(y + k\omega)$, and for odd $m = 2r + 1$, $v_{2k+2r+1}(y) = 2\cos(2\pi(y_2 + 2k\alpha_2 + (2r+1)\alpha_2)) = v_{2r+1}(y + k\omega)$.
(2) By evenness of $\cos$, $v_{-m}(y) = 2\cos(2\pi(y_{s(m)} - m\alpha_{s(m)})) = 2\cos(2\pi(-y_{s(m)} + m\alpha_{s(m)})) = v_m(-y)$, since $s(-m) = s(m)$. At $\overline{x} = (0, 1/2)$, $-(\overline{x} + u) = (-u_1, -1/2 - u_2) \equiv (-u_1, 1/2 - u_2) = \overline{x} - u \pmod{\mathbb{Z}^2}$, giving $\overline{E}_L(\overline{x} - u) = \overline{E}_L(\overline{x} + u)$. Differentiating at $u = 0$ gives $\nabla \overline{E}_L(\overline{x}) = 0$.
(3) On $\ell^2(\mathbb{Z})$, $(U h_y U^{-1} u)_m = -u_{m+1} - u_{m-1} + v_m(y) u_m = -(u_{m+1} + u_{m-1} + v_m(y + (1/2, 1/2)) u_m) = -(h_{y + (1/2, 1/2)} u)_m$.
(4) Since $\omega \in \mathrm{DC}_t$, $k \cdot \omega \notin \mathbb{Z}$ for all $k \in \mathbb{Z}^2 \setminus \{0\}$, so the translation $y \mapsto y + \omega$ is minimal on $\mathbb{T}^2$: every orbit $\{y_0 + k\omega : k \in \mathbb{Z}\}$ is dense in $\mathbb{T}^2$. Fix any $y_0, y \in \mathbb{T}^2$ and pick $k_n \in \mathbb{Z}$ with $y_0 + k_n \omega \to y$ in $\mathbb{T}^2$. Then $v_m(y_0 + k_n \omega) \to v_m(y)$ for each $m \in \mathbb{Z}$, so the unitarily equivalent operators $h_{y_0 + k_n \omega}$ converge strongly to $h_y$. By strong convergence of bounded self-adjoint operators, $\sigma(h_y) \subset \overline{\bigcup_n \sigma(h_{y_0 + k_n \omega})} = \sigma(h_{y_0})$. Reversing the roles of $y$ and $y_0$ yields $\sigma(h_y) = \sigma(h_{y_0})$ for all $y, y_0 \in \mathbb{T}^2$. Note that $h_\nu = h_{(-\nu/(2\pi), -\nu/(2\pi))}$ belongs to $\{h_y : y \in \mathbb{T}^2\}$, and the one-site shift $(S u)_m := u_{m+1}$ satisfies $(S \tilde{h}_\nu S^{-1} u)_m = u_{m+1} + u_{m-1} + 2\cos(2\pi(\alpha_{s(m)} - \nu/(2\pi) + m\alpha_{s(m)})) u_m$, so $S \tilde{h}_\nu S^{-1} = h_{(\alpha_1 - \nu/(2\pi),\, \alpha_2 - \nu/(2\pi))}$ also belongs to $\{h_y : y \in \mathbb{T}^2\}$. Hence $\sigma(h_y) = \sigma(h_\nu) = \sigma(\tilde{h}_\nu) = S(\alpha_1, \alpha_2)$ for all $y \in \mathbb{T}^2$ and $\nu \in [0, 2\pi)$, and (3) then yields $S(\alpha_1, \alpha_2) = -S(\alpha_1, \alpha_2)$. $\square$

### 2.2 Transfer Matrices and Self-Contained Herman Lower Bound

For $E \in \mathbb{C}$ and $m \in \mathbb{Z}$, define the one-step transfer matrix
$$
A_m(y, E) := \begin{pmatrix} E - v_m(y) & -1 \\ 1 & 0 \end{pmatrix} \in \mathrm{SL}(2, \mathbb{C}),
$$
and for any integer interval $[a, b]$ set $M_{[a, b]}(y, E) := A_b(y, E) A_{b-1}(y, E) \cdots A_a(y, E)$. Let $B(y, E) := A_1(y, E) A_0(y, E)$ be the two-step transfer matrix, so that $M_{[0, 2N-1]}(y, E) = \prod_{k=N-1}^{0} B(y + k\omega, E)$ is a two-frequency analytic $\mathrm{SL}(2, \mathbb{C})$ cocycle over $T(y) = y + \omega$. Define
$$
L_{[a, b]}(E) := \frac{1}{b - a + 1} \int_{\mathbb{T}^2} \log \lVert M_{[a, b]}(y, E) \rVert\, dy, \qquad L(E) := \lim_{N \to \infty} L_{[0, 2N-1]}(E),
$$
where the limit exists by subadditivity of $N \mapsto \int_{\mathbb{T}^2} \log \lVert M_{[0, 2N-1]}(y, E) \rVert\, dy$ (using $\lVert \cdot \rVert$ for the operator $2$-norm). Note that for the sign-flipped operator $\widetilde{H}(y) := -h_y = -\Delta - v(y)$ (used in Section 6 to match the $-\Delta + V$ convention of Goldstein--Schlag--Voda), the eigenvalue equation $-u_{m+1} - u_{m-1} - v_m(y) u_m = \widetilde{E} u_m$ has one-step transfer matrix $\widetilde{A}_m(y, \widetilde{E}) := \bigl(\begin{smallmatrix} -v_m(y) - \widetilde{E} & -1 \\ 1 & 0 \end{smallmatrix}\bigr) = A_m(y, -\widetilde{E})$ identically, so $L_{\widetilde{H}}(\widetilde{E}) = L(-\widetilde{E})$.

**Proposition 2.2 (Self-Contained Herman Bound).**
*For every $(\alpha_1, \alpha_2) \in \mathbb{R}^2$, every integer $N \ge 1$, and every real $E$ with $\lvert E \rvert \ge 2$,*
$$
L_{[0, 2N-1]}(E) \ge \frac{1}{2}\operatorname{arccosh}\!\left(\frac{\lvert E \rvert}{2}\right), \qquad \text{and hence} \qquad L(E) \ge \frac{1}{2}\operatorname{arccosh}\!\left(\frac{\lvert E \rvert}{2}\right).
$$
*In particular, for $\lvert E \rvert \ge 3.45$, $L(E) \ge \frac{1}{2}\operatorname{arccosh}(3.45/2) > 0.50$.*

*Proof.*
Complexify only the first phase coordinate: set $\zeta := e^{2\pi i (\theta + i\eta)} \in \mathbb{C}$ ($\theta \in \mathbb{R}$, $\eta \ge 0$), and evaluate $B(y_1 + \theta + i\eta, y_2, E)$ multiplied by $\zeta$. Since $\zeta v_0(y_1 + \theta + i\eta) = e^{-2\pi i y_1} + e^{2\pi i y_1}\zeta^2$ while $v_1(y_2)$ is independent of $\zeta$, the matrix-valued function
$$
\widetilde{B}_y(\zeta) := \zeta B(y_1 + \theta + i\eta, y_2, E) = \begin{pmatrix} (E - v_1(y_2))(\zeta E - e^{-2\pi i y_1} - e^{2\pi i y_1}\zeta^2) - \zeta & -\zeta(E - v_1(y_2)) \\ \zeta E - e^{-2\pi i y_1} - e^{2\pi i y_1}\zeta^2 & -\zeta \end{pmatrix}
$$
is entire in $\zeta \in \mathbb{C}$, and at $\zeta = 0$ equals
$$
\widetilde{B}_y(0) = \begin{pmatrix} -e^{-2\pi i y_1}(E - v_1(y_2)) & 0 \\ -e^{-2\pi i y_1} & 0 \end{pmatrix}.
$$
Since every factor $\widetilde{B}_{y + k\omega}(0)$ has vanishing second column, their product has $(1, 1)$ entry
$$
\left(\prod_{k=N-1}^{0} \widetilde{B}_{y + k\omega}(0)\right)_{1,1} = \prod_{k=0}^{N-1} \Big(-e^{-2\pi i(y_1 + 2k\alpha_1)}\big(E - 2\cos(2\pi(y_2 + (2k+1)\alpha_2))\big)\Big).
$$
The function $\zeta \mapsto \log \lVert \prod_{k=N-1}^{0} \widetilde{B}_{y + k\omega}(\zeta) \rVert$ is subharmonic on $\mathbb{C}$, and on $\lvert \zeta \rvert = 1$ ($\eta = 0$) it equals $\log \lVert M_{[0, 2N-1]}(y_1 + \theta, y_2, E) \rVert$. Applying the subharmonic mean-value inequality at $\zeta = 0$ and lower-bounding the matrix norm by the modulus of its $(1, 1)$ entry yields
$$
\int_0^1 \log \lVert M_{[0, 2N-1]}(y_1 + \theta, y_2, E) \rVert\, d\theta \ge \sum_{k=0}^{N-1} \log \lvert E - 2\cos(2\pi(y_2 + (2k+1)\alpha_2)) \rvert.
$$
Integrating over $y_2 \in \mathbb{T}$ and dividing by $2N$ gives
$$
L_{[0, 2N-1]}(E) \ge \frac{1}{2} \int_0^1 \log \lvert E - 2\cos(2\pi \phi) \rvert\, d\phi.
$$
Write $\lvert E \rvert = 2\cosh \beta$ with $\beta = \operatorname{arccosh}(\lvert E \rvert / 2) \ge 0$. By the shift $\phi \mapsto \phi + 1/2$ if $E < 0$, we may replace $E$ by $\lvert E \rvert$. Then
$$
\lvert E \rvert - 2\cos(2\pi\phi) = e^\beta (1 - e^{-\beta} e^{2\pi i\phi})(1 - e^{-\beta} e^{-2\pi i\phi}).
$$
For $\beta > 0$, $\log(1 - e^{-\beta} z)$ is holomorphic on a neighborhood of the closed unit disk with value $0$ at $z = 0$, so by the harmonic mean-value property $\int_0^1 \log\lvert 1 - e^{-\beta} e^{\pm 2\pi i\phi} \rvert\, d\phi = 0$. (At $\beta = 0$, the bound is trivially $\ge 0$.) Thus $\int_0^1 \log\lvert E - 2\cos(2\pi\phi) \rvert\, d\phi = \beta$, giving $L_{[0, 2N-1]}(E) \ge \beta/2$ for every $N \ge 1$. Taking $N \to \infty$ completes the proof. The numerical lower bound $\frac{1}{2}\operatorname{arccosh}(3.45/2) \ge 0.570607 > 0.50$ is certified in `verify.py` (Check 2). $\square$

---

## 3. Deterministic M-Matrix, Gluing, Variational, and Cauchy--Taylor Tools

All tools in this section are completely elementary and hold for any real tridiagonal operator $h_I$ on a finite integer interval $I = [a, b] \cap \mathbb{Z}$ with unit off-diagonals and real diagonal potential $v$: $(h_I u)_m = u_{m+1} + u_{m-1} + v_m u_m$.

### 3.1 M-Matrix Properties and Tridiagonal $LDL^T$ Inversion

**Lemma 3.1 (M-Matrix Monotonicity and Exact Tridiagonal Formula).**
*Let $A = E I - h_{[a, b]}$ have diagonal entries $a_i = E - v_{a+i}$ ($0 \le i \le n-1$, $n = b - a + 1$) and off-diagonal entries $-1$.*
1. *(Stieltjes / M-matrix positivity and monotonicity)* *If $A$ is symmetric positive definite (equivalently $E > \sup\sigma(h_{[a, b]})$), then $G_{[a, b]}(E) := A^{-1}$ has strictly positive entries $G_{[a, b]}(E; j, k) > 0$. If $E' \ge E$ and $v'_m \le v_m$ for all $m \in [a, b]$, then $E' I - h'_{[a, b]}$ is also symmetric positive definite and*
   $$
   0 < G'_{[a, b]}(E'; j, k) \le G_{[a, b]}(E; j, k) \qquad \text{for all } j, k \in [a, b].
   $$
   *Moreover, for any sub-interval $J \subset [a, b]$, $\sup\sigma(h_J) \le \sup\sigma(h_{[a, b]}) < E$ and $0 < G_J(E; j, k) \le G_{[a, b]}(E; j, k)$ for all $j, k \in J$.*
2. *(Forward/backward Schur recursion)* *Define $d_0 = a_0$, $d_i = a_i - d_{i-1}^{-1}$ ($1 \le i \le n-1$) and $e_{n-1} = a_{n-1}$, $e_i = a_i - e_{i+1}^{-1}$ ($n-2 \ge i \ge 0$). Then $A$ is symmetric positive definite if and only if $d_i > 0$ for all $i$ (equivalently $e_i > 0$ for all $i$). In that case, $G = A^{-1}$ satisfies*
   $$
   G(a+i, a+i) = \frac{1}{d_i + e_i - a_i}, \qquad G(a+i, a+j) = \frac{G(a+i, a+i)}{\prod_{r=i+1}^{j} e_r} \quad (i < j),
   $$
   *and in particular $G(a, a+j) = \prod_{r=0}^{j} e_r^{-1}$ and $G(a+i, b) = \prod_{r=i}^{n-1} d_r^{-1}$.*
3. *(Sylvester inertia)* *If the forward recursion $d_0 = a_0$, $d_i = a_i - d_{i-1}^{-1}$ encounters no zero pivot, then the number of negative pivots $d_i < 0$ equals the number of eigenvalues of $h_{[a, b]}$ strictly exceeding $E$.*
4. *(1D one-sided resolvent identity)* *Suppose $E > \sup\sigma(h_{[a, b]})$ and $a \le m < b$. For $a \le j \le m < k \le b$,*
   $$
   G_{[a, b]}(j, k) = G_{[a, m]}(j, m)\, G_{[a, b]}(m+1, k),
   $$
   *and for $a \le j \le m$,*
   $$
   G_{[a, b]}(j, m) = G_{[a, m]}(j, m)\,\big(1 + G_{[a, b]}(m+1, m)\big).
   $$

*Proof.*
(1) Write $A = c I - B$ with $c > \max_i a_i$ and $B \ge 0$ entrywise irreducible. The spectral radius of $B$ satisfies $\rho(B) = c - \lambda_{\min}(A) < c$, so $A^{-1} = \sum_{r=0}^\infty c^{-r-1} B^r > 0$ entrywise. If $A' = E' I - h'_{[a, b]}$ has $A' - A = \operatorname{diag}(E' - E + v_m - v'_m) \ge 0$, then $A' \ge A > 0$ in the Loewner order, hence $A'$ is positive definite with $(A')^{-1} > 0$, and $A^{-1} - (A')^{-1} = A^{-1}(A' - A)(A')^{-1} \ge 0$ entrywise. For $J \subset [a, b]$, letting $P_J$ be the coordinate projection onto $J$, $A - (A_J \oplus A_{I\setminus J})$ is negative off-diagonal; equivalently $G_I|_J = G_J + G_J \Gamma G_I \Gamma^T G_J \ge G_J$ entrywise because the boundary coupling $\Gamma$ has nonnegative entries $+1$ in the equation $(E - h_J)(G_I(\cdot, k)|_J) = \mathbf{1}_{k \in J} e_k + \sum_{(v,w)\in\partial J} G_I(w, k) e_v$.
(2) Forward Gaussian elimination gives $A = L D L^T$ where $D = \operatorname{diag}(d_0, \dots, d_{n-1})$ and $L$ is unit lower bidiagonal with subdiagonal $-d_{i-1}^{-1}$; backward elimination gives $A = U E U^T$ with $E = \operatorname{diag}(e_0, \dots, e_{n-1})$. The diagonal entry $(A^{-1})_{ii}$ is the reciprocal of the $1 \times 1$ Schur complement of site $i$ in $A$, namely $a_i - d_{i-1}^{-1} - e_{i+1}^{-1} = d_i + e_i - a_i$ (with $d_{-1}^{-1} = e_n^{-1} = 0$). For fixed $i$, the column $g_k = G(a+k, a+i)$ satisfies $a_k g_k - g_{k-1} - g_{k+1} = 0$ for $k > i$ (with $g_n = 0$); backward induction yields $g_k = g_{k-1} / e_k$, giving $G(a+i, a+j) = G(a+i, a+i) \prod_{r=i+1}^{j} e_r^{-1}$. Since $d_0 = a_0$, $G(a, a) = e_0^{-1}$, and symmetrically $G(b, b) = d_{n-1}^{-1}$.
(3) From $A = L D L^T$, Sylvester's law of inertia implies that the number of negative eigenvalues of $A = E I - h_{[a, b]}$ equals the number of negative diagonal entries of $D$.
(4) Fix $k \in [m+1, b]$. On $[a, m]$, the vector $g(j) = G_{[a, b]}(j, k)$ satisfies $(E - h_{[a, m]}) g = G_{[a, b]}(m+1, k) e_m$, so $g(j) = G_{[a, m]}(j, m) G_{[a, b]}(m+1, k)$. Similarly, for $k = m$, $(E - h_{[a, m]}) G_{[a, b]}(\cdot, m)|_{[a, m]} = (1 + G_{[a, b]}(m+1, m)) e_m$, yielding $G_{[a, b]}(j, m) = G_{[a, m]}(j, m)(1 + G_{[a, b]}(m+1, m))$. $\square$

### 3.2 Weighted Maximum Principle and 1-Bad-Block Gluing

**Lemma 3.2 (Weighted Maximum Principle — Variable Block Sizes).**
*Let $I = [a, b] \cap \mathbb{Z}$, $E \in \mathbb{R}$, $\gamma' > 0$, and $M > 0$. Suppose that for every site $j \in I$ there exists a sub-interval $B_j \subset I$ containing $j$ such that $E > \sup\sigma(h_{B_j})$,*
$$
G_{B_j}(E; j, k) \le M e^{-\gamma' \lvert j - k \rvert} \quad \text{for all } k \in B_j,
$$
*and every interior boundary pair $(v, w)$ with $v \in B_j$, $w \in I \setminus B_j$, $\lvert v - w \rvert = 1$ satisfies*
$$
4\, G_{B_j}(E; j, v)\, e^{\gamma' (\lvert j - v \rvert + 1)} \le 1.
$$
*Then $\sup\sigma(h_I) < E$ and*
$$
G_I(E; j, k) \le 2 M e^{-\gamma' \lvert j - k \rvert} \qquad \text{for all } j, k \in I.
$$

*Proof.*
First suppose for contradiction that $\lambda := \sup\sigma(h_I) \ge E$. By Perron--Frobenius (since $h_I + c I$ is entrywise nonnegative and irreducible for $c > \lVert v \rVert_\infty$), there is a strictly positive eigenvector $\psi > 0$ with $h_I \psi = \lambda \psi$. Let $j_* \in I$ maximize $\psi(j)$. On $B := B_{j_*}$, $(\lambda - h_B)\psi|_B = \sum_{(v, w)} \psi(w) e_v$, where the sum runs over at most two interior boundary pairs $(v, w)$ with $v \in B$, $w \in I \setminus B$, $\lvert v - w \rvert = 1$. Since $\lambda \ge E > \sup\sigma(h_B)$, Lemma 3.1(1) gives $0 < G_B(\lambda) \le G_B(E)$, so
$$
\psi(j_*) = \sum_{(v, w)} G_B(\lambda; j_*, v)\, \psi(w) \le \psi(j_*) \sum_{(v, w)} G_B(E; j_*, v) \le \psi(j_*) \cdot 2 \cdot \frac{1}{4} = \frac{1}{2}\psi(j_*),
$$
contradicting $\psi(j_*) > 0$. Hence $\sup\sigma(h_I) < E$ and $G_I(E) > 0$.

Now fix $k \in I$, set $f(j) := G_I(E; j, k) e^{\gamma' \lvert j - k \rvert}$, and let $F := \max_{j \in I} f(j)$ be attained at $j_* \in I$. On $B := B_{j_*}$, the resolvent identity gives
$$
G_I(E; j_*, k) = \mathbf{1}_{k \in B} G_B(E; j_*, k) + \sum_{(v, w)} G_B(E; j_*, v)\, G_I(E; w, k).
$$
Multiplying by $e^{\gamma' \lvert j_* - k \rvert}$ and applying the triangle inequality $\lvert j_* - k \rvert \le (\lvert j_* - v \rvert + 1) + \lvert w - k \rvert$ yields
$$
F = f(j_*) \le M + F \sum_{(v, w)} G_B(E; j_*, v)\, e^{\gamma'(\lvert j_* - v \rvert + 1)} \le M + \frac{1}{2} F,
$$
so $F \le 2M$. $\square$

*Remark 3.3 (Scale-$s$ Decay Loss).* If $G_B(E; j, k) \le M_s e^{-\gamma_s \lvert j - k \rvert}$ on blocks $B$ of radius $L_s$ and every interior boundary point $v$ of $B_j$ has $\lvert j - v \rvert \ge L_s - 1$, then setting
$$
\gamma_{s+1} := \gamma_s - \frac{\log(4 M_s) + \gamma_s}{L_s}
$$
gives the exact algebraic identity $(\gamma_s - \gamma_{s+1})(L_s - 1) - \gamma_{s+1} = \log(4 M_s)$, so $4 M_s e^{\gamma_{s+1}} e^{-(\gamma_s - \gamma_{s+1})\lvert j - v \rvert} \le 1$ whenever $\gamma_{s+1} > 0$. Thus Lemma 3.2 applies directly with decay $\gamma' = \gamma_{s+1}$ and constant $2 M_s$.

**Lemma 3.4 (1-Bad-Block Resolvent Gluing).**
*Let $I = [a, b] \cap \mathbb{Z}$, $E \in \mathbb{R}$, $\delta > 0$, $\gamma' > 0$, and $M \ge 1$. Let $C = [c_L, c_R] \subset I$ be a non-empty sub-interval of width $w_{\mathrm{core}} := c_R - c_L$, and set $W_L := [a, c_L - 1] \cap \mathbb{Z}$ and $W_R := [c_R + 1, b] \cap \mathbb{Z}$ (either of which may be empty). Let $J_0 = [p_L, p_R] \subset I$ be an interval containing $C$. Suppose:*
1. $\sup\sigma(h_{J_0}) \le E - 3\delta$;
2. *If $W_L$ (resp. $W_R$) is non-empty, then $\sup\sigma(h_{W_L}) < E$ (resp. $\sup\sigma(h_{W_R}) < E$) and $G_{W_L}(E; j, k) \le M e^{-\gamma' \lvert j - k \rvert}$ (resp. $G_{W_R}(E; j, k) \le M e^{-\gamma' \lvert j - k \rvert}$);*
3. *Setting $\beta_L := \mathbf{1}_{p_L > a}\, G_{W_L}(E; p_L - 1, c_L - 1)$ and $\beta_R := \mathbf{1}_{p_R < b}\, G_{W_R}(E; p_R + 1, c_R + 1)$, the contraction parameter satisfies*
   $$
   \kappa := \frac{\beta_L + \beta_R}{3\delta} \le \frac{1}{4}.
   $$
*Then $\sup\sigma(h_I) < E$, and with $G_{\max} := \max(M,\, \frac{2}{3\delta})$,*
$$
G_I(E; j, k) \le 4 M^2 G_{\max}\, e^{\gamma'(w_{\mathrm{core}} + 2)}\, e^{-\gamma' \lvert j - k \rvert} \qquad \text{for all } j, k \in I.
$$

*Proof.*
First suppose for contradiction that $\lambda := \sup\sigma(h_I) \ge E$, with strictly positive eigenvector $\psi > 0$. On $W_L$ (when $p_L > a$), $(\lambda - h_{W_L})\psi|_{W_L} = \psi(c_L) e_{c_L - 1}$, so Lemma 3.1(1) gives $\psi(p_L - 1) = G_{W_L}(\lambda; p_L - 1, c_L - 1)\psi(c_L) \le \beta_L \psi(c_L)$. Symmetrically $\psi(p_R + 1) \le \beta_R \psi(c_R)$ when $p_R < b$. On $J_0$, $(\lambda - h_{J_0})\psi|_{J_0} = \mathbf{1}_{p_L > a}\psi(p_L - 1) e_{p_L} + \mathbf{1}_{p_R < b}\psi(p_R + 1) e_{p_R}$. Since $\lambda \ge E \ge \sup\sigma(h_{J_0}) + 3\delta$, $\lVert G_{J_0}(\lambda) \rVert_2 \le (3\delta)^{-1}$, so every $x \in J_0$ satisfies
$$
\psi(x) \le \frac{1}{3\delta}\big(\mathbf{1}_{p_L > a}\psi(p_L - 1) + \mathbf{1}_{p_R < b}\psi(p_R + 1)\big) \le \kappa \max(\psi(c_L), \psi(c_R)).
$$
Taking $x \in \{c_L, c_R\}$ gives $\max(\psi(c_L), \psi(c_R)) \le \frac{1}{4}\max(\psi(c_L), \psi(c_R))$, contradicting $\psi > 0$. Thus $\sup\sigma(h_I) < E$.

Next, for any $k \in C$, put $g(j) := G_I(E; j, k) > 0$. On $W_L$ (resp. $W_R$), since $k \notin W_L$ (resp. $k \notin W_R$), $(E - h_{W_L}) g|_{W_L} = g(c_L) e_{c_L - 1}$, so $g(p_L - 1) = \beta_L g(c_L)$ (when $p_L > a$), and symmetrically $g(p_R + 1) = \beta_R g(c_R)$. On $J_0$, $(E - h_{J_0}) g|_{J_0} = e_k + \mathbf{1}_{p_L > a} g(p_L - 1) e_{p_L} + \mathbf{1}_{p_R < b} g(p_R + 1) e_{p_R}$. Since $0 < G_{J_0}(E; x, y) \le \lVert G_{J_0}(E) \rVert_2 \le (3\delta)^{-1}$, every $j \in C$ obeys
$$
g(j) \le \frac{1}{3\delta} + \kappa \max(g(c_L), g(c_R)) \le \frac{1}{3\delta} + \frac{1}{4}\max(g(c_L), g(c_R)).
$$
Taking the maximum over $j \in \{c_L, c_R\}$ yields $\max(g(c_L), g(c_R)) \le \frac{4}{9\delta}$, and substituting back gives $G_I(E; j, k) \le \frac{4}{9\delta} < \frac{2}{3\delta}$ for all $j, k \in C$.

We now extend to all pairs $(j, k) \in I \times I$ via Lemma 3.1(4) and symmetry $G_I(j, k) = G_I(k, j)$:
- If $j, k \in C$: $G_I(j, k) \le \frac{2}{3\delta} \le G_{\max} e^{\gamma' w_{\mathrm{core}}} e^{-\gamma'\lvert j - k \rvert}$.
- If $j \in W_L$ and $k \in C$: $G_I(j, k) = G_{W_L}(j, c_L - 1) G_I(c_L, k) \le M e^{-\gamma'(c_L - 1 - j)} G_{\max} \le M G_{\max} e^{\gamma'(w_{\mathrm{core}} + 1)} e^{-\gamma'\lvert j - k \rvert}$ (and symmetrically for $W_R$).
- If $j \in W_L$ and $k \in W_R$: applying Lemma 3.1(4) at both $(c_L - 1, c_L)$ and $(c_R, c_R + 1)$,
  $$
  G_I(j, k) = G_{W_L}(j, c_L - 1)\, G_I(c_L, c_R)\, G_{W_R}(c_R + 1, k) \le M^2 G_{\max}\, e^{\gamma'(w_{\mathrm{core}} + 2)}\, e^{-\gamma'\lvert j - k \rvert}.
  $$
- If $j, k \in W_L$: $(E - h_{W_L}) G_I(\cdot, k)|_{W_L} = e_k + G_I(c_L, k) e_{c_L - 1}$, and $G_I(c_L, k) = G_I(k, c_L) = G_{W_L}(k, c_L - 1) G_I(c_L, c_L)$, so
  $$
  G_I(j, k) = G_{W_L}(j, k) + G_{W_L}(j, c_L - 1) G_I(c_L, c_L) G_{W_L}(c_L - 1, k) \le (M + M^2 G_{\max}) e^{-\gamma'\lvert j - k \rvert} \le 2 M^2 G_{\max} e^{-\gamma'\lvert j - k \rvert},
  $$
  since $(c_L - 1 - j) + (c_L - 1 - k) \ge \lvert j - k \rvert$ and $M \ge 1$ (and symmetrically for $j, k \in W_R$).

All four cases are dominated by $4 M^2 G_{\max} e^{\gamma'(w_{\mathrm{core}} + 2)} e^{-\gamma'\lvert j - k \rvert}$. $\square$

### 3.3 Quadratic Eigenvalue Shift and Courant--Fischer Gap Preservation

**Lemma 3.5 (Quadratic Eigenvalue Shift and Spectral Gap Preservation).**
*Let $0 < L < L'$ and $h_{[-L', L']}$ have top eigenvalue $E := \overline{E}_{L'}$ with positive unit eigenvector $\psi$, and second eigenvalue $\lambda_2(h_{[-L', L']})$. Put $W_L^- := [-L', -L-1]$ and $W_R^+ := [L+1, L']$, and assume $\sup\sigma(h_{W_L^-}) < E_{\mathrm{w}}$ and $\sup\sigma(h_{W_R^+}) < E_{\mathrm{w}}$ for some $E_{\mathrm{w}} \le E$.*
1. *(Quadratic eigenvalue shift)* *If $\lVert \psi|_{W_L^-} \rVert_2^2 + \lVert \psi|_{W_R^+} \rVert_2^2 \le 1/2$, then*
   $$
   0 \le \overline{E}_{L'} - \overline{E}_L \le 2\Big(G_{W_L^-}(E_{\mathrm{w}}; -L-1, -L-1)\,\psi(-L)^2 + G_{W_R^+}(E_{\mathrm{w}}; L+1, L+1)\,\psi(L)^2\Big).
   $$
2. *(Gap preservation)* *Suppose further that $\lambda_2(h_{[-L', L']}) \ge E_{\mathrm{w}}$, with unit eigenvector $\psi_2 \perp \psi$, and suppose both $\psi_1 := \psi$ and $\psi_2$ satisfy $\lvert \psi_i(\pm L) \rvert \le \tau$ and $\lVert \psi_i|_{W_L^-} \rVert_2^2 + \lVert \psi_i|_{W_R^+} \rVert_2^2 \le 1/4$ ($i = 1, 2$). Setting $\Gamma_{\mathrm{w}} := G_{W_L^-}(E_{\mathrm{w}}; -L-1, -L-1) + G_{W_R^+}(E_{\mathrm{w}}; L+1, L+1)$, we have*
   $$
   \lambda_2(h_{[-L', L']}) \le \lambda_2(h_{[-L, L]}) + 4 \tau^2 \Gamma_{\mathrm{w}},
   $$
   *so in all cases (whether $\lambda_2 < E_{\mathrm{w}}$ or $\lambda_2 \ge E_{\mathrm{w}}$),*
   $$
   \overline{E}_{L'} - \lambda_2(h_{[-L', L']}) \ge \min\big(\overline{E}_L - E_{\mathrm{w}},\, \Delta_L - 4 \tau^2 \Gamma_{\mathrm{w}}\big), \qquad \Delta_L := \overline{E}_L - \lambda_2(h_{[-L, L]}).
   $$

*Proof.*
(1) Write $\psi_0 := \psi|_{[-L, L]}$, $\psi_L := \psi|_{W_L^-}$, $\psi_R := \psi|_{W_R^+}$. On $W_R^+$, $(E - h_{W_R^+})\psi_R = \psi(L) e_{L+1}$, so $\psi(L+1) = G_{W_R^+}(E; L+1, L+1)\psi(L)$ and $\langle \psi_R, (E - h_{W_R^+})\psi_R \rangle = \psi(L)\psi(L+1)$. The analogous identity holds on $W_L^-$. Expanding $\langle \psi, (E - h_{[-L', L']})\psi \rangle = 0$ gives
$$
\langle \psi_0, (E - h_{[-L, L]})\psi_0 \rangle + \psi(-L)\psi(-L-1) + \psi(L)\psi(L+1) - 2\psi(-L-1)\psi(-L) - 2\psi(L)\psi(L+1) = 0,
$$
that is,
$$
E \lVert \psi_0 \rVert_2^2 - \langle \psi_0, h_{[-L, L]} \psi_0 \rangle = G_{W_L^-}(E; -L-1, -L-1)\psi(-L)^2 + G_{W_R^+}(E; L+1, L+1)\psi(L)^2.
$$
Dividing by $\lVert \psi_0 \rVert_2^2 = 1 - \lVert \psi_L \rVert_2^2 - \lVert \psi_R \rVert_2^2 \ge 1/2$, using $\langle \psi_0, h_{[-L, L]} \psi_0 \rangle / \lVert \psi_0 \rVert_2^2 \le \overline{E}_L$, and applying Lemma 3.1(1) ($E \ge E_{\mathrm{w}} \implies G(E) \le G(E_{\mathrm{w}})$) gives (1), while $\overline{E}_L \le \overline{E}_{L'}$ holds by Dirichlet restriction.

(2) Suppose $\lambda_2 := \lambda_2(h_{[-L', L']}) \ge E_{\mathrm{w}}$, so $A_L := \lambda_2 I - h_{W_L^-} > 0$ and $A_R := \lambda_2 I - h_{W_R^+} > 0$. For any unit vector $v = c_1 \psi_1 + c_2 \psi_2$ ($c_1^2 + c_2^2 = 1$), Cauchy--Schwarz gives $v(\pm L)^2 \le (c_1^2 + c_2^2)(\psi_1(\pm L)^2 + \psi_2(\pm L)^2) \le 2\tau^2$ and $\lVert v_L \rVert_2^2 + \lVert v_R \rVert_2^2 \le \sum_{i=1}^2 (\lVert \psi_{i, L} \rVert_2^2 + \lVert \psi_{i, R} \rVert_2^2) \le 1/2$, so $\lVert v_0 \rVert_2^2 \ge 1/2$ (in particular $V_2 := \{v_0 : v \in \operatorname{span}(\psi_1, \psi_2)\}$ has dimension $2$). Completing the square on $W_R^+$ with $A_R > 0$ gives
$$
-\langle v_R, A_R v_R \rangle + 2 v(L) \langle e_{L+1}, v_R \rangle = -\big\langle v_R - v(L) A_R^{-1} e_{L+1},\, A_R(v_R - v(L) A_R^{-1} e_{L+1}) \big\rangle + v(L)^2 G_{W_R^+}(\lambda_2; L+1, L+1) \le 2\tau^2 G_{W_R^+}(E_{\mathrm{w}}; L+1, L+1),
$$
where the last step uses Lemma 3.1(1) ($\lambda_2 \ge E_{\mathrm{w}}$), and symmetrically $-\langle v_L, A_L v_L \rangle + 2 v(-L)\langle e_{-L-1}, v_L \rangle \le 2\tau^2 G_{W_L^-}(E_{\mathrm{w}}; -L-1, -L-1)$. Substituting both bounds into $0 \le \langle v, (h_{[-L', L']} - \lambda_2) v \rangle$ yields
$$
\langle v_0, (\lambda_2 - h_{[-L, L]}) v_0 \rangle \le 2\tau^2 \Gamma_{\mathrm{w}}.
$$
Dividing by $\lVert v_0 \rVert_2^2 \ge 1/2$ gives $\langle v_0, h_{[-L, L]} v_0 \rangle / \lVert v_0 \rVert_2^2 \ge \lambda_2 - 4\tau^2 \Gamma_{\mathrm{w}}$ for every $v_0 \in V_2 \setminus \{0\}$. By the Courant--Fischer min-max theorem, $\lambda_2(h_{[-L, L]}) \ge \lambda_2 - 4\tau^2 \Gamma_{\mathrm{w}}$. Since $\overline{E}_{L'} \ge \overline{E}_L$, this gives $\overline{E}_{L'} - \lambda_2 \ge \Delta_L - 4\tau^2 \Gamma_{\mathrm{w}}$. If instead $\lambda_2 < E_{\mathrm{w}}$, then $\overline{E}_{L'} - \lambda_2 > \overline{E}_L - E_{\mathrm{w}}$. $\square$

### 3.4 Certified Variational Upper Bound on the Hessian

**Lemma 3.6 (Variational Hessian Upper Bound).**
*Let $H(u) = h_{[-L, L]}(\overline{x} + u)$ ($u \in \mathbb{R}^2$), with simple top eigenvalue $E(u)$ and real unit eigenvector $\psi(u)$, spectral gap $\Delta(u) \ge \Delta_{\mathrm{lo}} > 0$, $W_j := \partial_{u_j} H$, and $D_{jj} := \partial_{u_j}^2 H$ ($j = 1, 2$; note $\partial_{u_1}\partial_{u_2} H = 0$). Let $Q_\psi := I - \lvert \psi \rangle \langle \psi \rvert$ and $A := (E I - H)\vert_{\psi^\perp} \ge \Delta_{\mathrm{lo}} I$. Then for any vectors $z_1, z_2 \in \mathbb{R}^{2L+1}$, the Hessian $\mathfrak{H}(E) = (\partial_{u_j}\partial_{u_k} E)_{j,k=1}^2$ obeys the Loewner inequality*
$$
\mathfrak{H}(E) \preceq \operatorname{diag}\big(\langle \psi, D_{11} \psi \rangle,\, \langle \psi, D_{22} \psi \rangle\big) + \big(2(\langle Q_\psi W_j \psi, z_k \rangle + \langle Q_\psi W_k \psi, z_j \rangle - \langle z_j, (E I - H) z_k \rangle)\big)_{j,k=1}^2 + \frac{2(\lVert r_1 \rVert_2^2 + \lVert r_2 \rVert_2^2)}{\Delta_{\mathrm{lo}}}\, I_2,
$$
*where $r_j := Q_\psi(W_j \psi - c_j \psi - (E I - H) z_j)$ for any scalars $c_1, c_2 \in \mathbb{R}$.*

*Proof.*
Differentiating $(H - E)\psi = 0$ and $\langle \psi, \psi \rangle = 1$ gives $\partial_{u_j} E = \langle \psi, W_j \psi \rangle$, $\partial_{u_j} \psi = A^{-1} Q_\psi W_j \psi$, and
$$
\partial_{u_j}\partial_{u_k} E = \delta_{jk} \langle \psi, D_{jj} \psi \rangle + 2 \langle Q_\psi W_j \psi,\, A^{-1} Q_\psi W_k \psi \rangle.
$$
For any $x = (x_1, x_2) \in \mathbb{R}^2$, put $w := \sum_{j=1}^2 x_j Q_\psi W_j \psi \in \psi^\perp$, $\tilde{z} := \sum_{j=1}^2 x_j z_j$, $\tilde{z}_\perp := Q_\psi \tilde{z}$, and $r_\perp := w - A \tilde{z}_\perp = \sum_{j=1}^2 x_j r_j \in \psi^\perp$. Because $(E I - H)\psi = 0$, we have $(E I - H)\tilde{z}_\perp = (E I - H)\tilde{z} \in \psi^\perp$, so $\langle \tilde{z}_\perp, A \tilde{z}_\perp \rangle = \langle \tilde{z}, (E I - H)\tilde{z} \rangle$, $\langle w, \tilde{z}_\perp \rangle = \langle w, \tilde{z} \rangle$, and $Q_\psi(c_j \psi) = 0$ justifies inserting $c_j \psi$ in $r_j$. Expanding $0 \le \langle r_\perp, A^{-1} r_\perp \rangle = \langle w, A^{-1} w \rangle - 2\langle w, \tilde{z}_\perp \rangle + \langle \tilde{z}_\perp, A \tilde{z}_\perp \rangle$ and using $\langle r_\perp, A^{-1} r_\perp \rangle \le \Delta_{\mathrm{lo}}^{-1} \lVert r_\perp \rVert_2^2 \le \Delta_{\mathrm{lo}}^{-1} \lVert x \rVert_2^2 (\lVert r_1 \rVert_2^2 + \lVert r_2 \rVert_2^2)$ gives the claimed Loewner inequality. $\square$

### 3.5 One-Variable Analyticity and Cauchy--Taylor Concavity Transfer

**Lemma 3.7 (Analyticity, Third-Derivative Bound, and Concavity Transfer).**
*Let $0 < L < L'$ and assume $\Delta_L := \overline{E}_L(\overline{x}) - \lambda_2(h_{[-L, L]}(\overline{x})) \ge \Delta_L^{\mathrm{lb}} > 0$ and $\Delta_{L'} := \overline{E}_{L'}(\overline{x}) - \lambda_2(h_{[-L', L']}(\overline{x})) \ge \Delta_{L'}^{\mathrm{lb}} > 0$ with $\Delta_{L'}^{\mathrm{lb}} \le \Delta_L^{\mathrm{lb}} < 0.52$. Set*
$$
r_{L'} := \min\!\left(\frac{1}{100},\, \frac{\Delta_{L'}^{\mathrm{lb}}}{52}\right), \qquad M_{L'}^{(3)} := \frac{24\, \Delta_{L'}^{\mathrm{lb}}}{r_{L'}^3}.
$$
1. *For every unit vector $v \in \mathbb{R}^2$, the directional function $g_{L'}(\zeta) := \overline{E}_{L'}(\overline{x} + \zeta v)$ extends holomorphically to $\lvert \zeta \rvert \le r_{L'}$ with $\lvert g_{L'}(\zeta) - \overline{E}_{L'}(\overline{x}) \rvert < \Delta_{L'}^{\mathrm{lb}}/2$, and satisfies $\lvert g_{L'}'''(t) \rvert \le M_{L'}^{(3)}$ (and likewise $\lvert g_L'''(t) \rvert \le M_{L'}^{(3)}$) for all real $t$ with $\lvert t \rvert \le r_{L'}/2$.*
2. *Suppose that for some $\epsilon > 0$, $\eta > 0$, and $\nu > 0$,*
   $$
   0 \le \overline{E}_{L'}(\overline{x} + u) - \overline{E}_L(\overline{x} + u) \le \eta \qquad \text{for all } \lVert u \rVert_\infty \le \epsilon,
   $$
   *with $-\mathfrak{H}(\overline{E}_L)(\overline{x}) \succeq \nu I_2$ and $t_{\mathrm{opt}} := (6\eta / M_{L'}^{(3)})^{1/3} \le \min(\epsilon, r_{L'}/2)$. Then*
   $$
   -\mathfrak{H}(\overline{E}_{L'})(\overline{x}) \succeq (\nu - dH)\, I_2, \qquad dH := 2 (M_{L'}^{(3)})^{2/3} \eta^{1/3}.
   $$
3. *Assume further that $\nu' := \nu - dH > 0$, that $\overline{E}_L(\overline{x} + u) \le \overline{E}_L(\overline{x}) - \frac{\nu_0'}{4}\lVert u \rVert_2^2$ on $\lVert u \rVert_\infty \le \epsilon$, and put $\rho := \min\!\big(\frac{r_{L'}}{2},\, \frac{3\nu'}{2 M_{L'}^{(3)}}\big)$. Then*
   $$
   \overline{E}_{L'}(\overline{x} + u) \le \overline{E}_{L'}(\overline{x}) - \frac{\nu_{\mathrm{next}}}{4}\lVert u \rVert_2^2 \qquad \text{for all } \lVert u \rVert_\infty \le \epsilon,
   $$
   *where $\nu_{\mathrm{next}} := \min\!\big(\nu',\, \nu_0' - 4\eta / \rho^2\big)$.*

*Proof.*
(1) For $\lvert \zeta \rvert \le r_{L'} \le 1/100$ and unit $v \in \mathbb{R}^2$, each diagonal entry of $h_{[-L', L']}(\overline{x} + \zeta v) - h_{[-L', L']}(\overline{x})$ has modulus at most $4\pi \cosh(2\pi/100)\, \lvert \zeta \rvert < 13 r_{L'} \le \Delta_{L'}^{\mathrm{lb}} / 4$ (the inequality $4\pi\cosh(2\pi/100) < 13$ is certified in Check 2 of `verify.py`). On the circle $\Gamma = \{z \in \mathbb{C} : \lvert z - \overline{E}_{L'}(\overline{x}) \rvert = \Delta_{L'}^{\mathrm{lb}} / 2\}$, $\lVert (z - h_{[-L', L']}(\overline{x}))^{-1} \rVert_2 \le 2 / \Delta_{L'}^{\mathrm{lb}}$, so the Neumann series for $(z - h_{[-L', L']}(\overline{x} + \zeta v))^{-1}$ converges uniformly on $\lvert \zeta \rvert \le r_{L'}$. Hence the simple top eigenvalue $g_{L'}(\zeta)$ is holomorphic on $\lvert \zeta \rvert \le r_{L'}$ with $\lvert g_{L'}(\zeta) - \overline{E}_{L'}(\overline{x}) \rvert < \Delta_{L'}^{\mathrm{lb}}/2$. For $\lvert t \rvert \le r_{L'}/2$, Cauchy's integral formula on the circle $\lvert \zeta - t \rvert = r_{L'}/2$ gives $\lvert g_{L'}'''(t) \rvert \le 3!\,(\Delta_{L'}^{\mathrm{lb}}/2)/(r_{L'}/2)^3 = M_{L'}^{(3)}$. Since $\Delta \mapsto 24\Delta / (\Delta/52)^3 = 24 \cdot 52^3 / \Delta^2$ is decreasing on $(0, 0.52)$, the same bound holds for $g_L'''(t)$ because $\Delta_L^{\mathrm{lb}} \ge \Delta_{L'}^{\mathrm{lb}}$.

(2) For any unit $v \in \mathbb{R}^2$, let $\phi(t) := g_{L'}(t) - g_L(t)$. By Lemma 2.1(2), $\phi$ is even, so $\phi'(0) = 0$. On $[0, t_{\mathrm{opt}}]$, $0 \le \phi(t) \le \eta$ (hence $\lvert \phi(t) - \phi(0) \rvert \le \eta$) and $\lvert \phi'''(t) \rvert \le 2 M_{L'}^{(3)}$. Taylor's theorem at $t = 0$ gives
$$
\lvert \phi''(0) \rvert \le \frac{2\eta}{t_{\mathrm{opt}}^2} + \frac{2 M_{L'}^{(3)}}{3}\, t_{\mathrm{opt}} = 6^{1/3} (M_{L'}^{(3)})^{2/3} \eta^{1/3} < 2 (M_{L'}^{(3)})^{2/3} \eta^{1/3} = dH.
$$
Thus $g_{L'}''(0) = g_L''(0) + \phi''(0) \le -\nu + dH = -(\nu - dH)$ for all unit $v$.

(3) Write $u = t v$ with $\lVert v \rVert_2 = 1$ and $t = \lVert u \rVert_2$. If $t \le \rho$, then $g_{L'}'(0) = 0$, $g_{L'}''(0) \le -\nu'$, and $\lvert g_{L'}''' \rvert \le M_{L'}^{(3)}$ on $[0, \rho]$ give
$$
g_{L'}(t) \le g_{L'}(0) - \frac{\nu'}{2} t^2 + \frac{M_{L'}^{(3)}}{6} t^3 \le g_{L'}(0) - \left(\frac{\nu'}{2} - \frac{M_{L'}^{(3)}}{6}\rho\right) t^2 \le g_{L'}(0) - \frac{\nu'}{4} t^2.
$$
If $t > \rho$ and $\lVert u \rVert_\infty \le \epsilon$, then using $\overline{E}_L(\overline{x}) \le \overline{E}_{L'}(\overline{x})$ and $\overline{E}_{L'}(\overline{x} + u) \le \overline{E}_L(\overline{x} + u) + \eta$,
$$
\overline{E}_{L'}(\overline{x} + u) \le \overline{E}_{L'}(\overline{x}) - \frac{\nu_0'}{4} t^2 + \eta \le \overline{E}_{L'}(\overline{x}) - \frac{\nu_0' - 4\eta/\rho^2}{4} t^2. \qquad \square
$$

---

## 4. Certified Base-Scale Bounds (`verify.py`)

Every finite-scale inequality below is certified unconditionally by `verify.py` using exact rational arithmetic (`fractions.Fraction`) for Check 1 and 35-digit ball arithmetic (`flint.arb`) for Checks 2--6. Float computations (`numpy`/`scipy`) are used exclusively to generate trial vectors and preconditioners; every bound is proved strictly inside `arb` (and exact `Fraction`).

**Proposition 4.1 (Certified Base Bounds on $Q$).**
*Set $r_{\mathrm{peak}} := 0.034$, $r_{\mathrm{inner}} := 0.006$, $a_{\mathrm{sim}} := 1/5$, $L_{\mathrm{bulk}} := 20$, $L_{\mathrm{small}} := 36$, $L_0 := 100$, $E_{\mathrm{lo}} := 3.486$, $E_{\mathrm{cut}} := 3.4855$, $E_{\mathrm{low36}} := 3.483$. For all $(\alpha_1, \alpha_2) \in Q$:*
1. *(Check 1: Diophantine clearance and positive measure)* *For all $1 \le j \le 120$,*
   $$
   \lVert j\omega \rVert_{\mathbb{T}^2} \ge 0.076120 > 2 r_{\mathrm{peak}} = 0.068 \qquad \text{and} \qquad \lVert j\omega \rVert_{\mathbb{T}^2} \ge \frac{a_{\mathrm{sim}}}{j}.
   $$
   *Moreover, $\operatorname{mes}_2(\mathcal{E}) = \operatorname{mes}_2(Q \cap \mathcal{D}_{\mathrm{sim}}) \ge 2.53905 \times 10^{-8} > 0$ (exceeding $99.18\%$ of $\operatorname{mes}_2(Q)$).*
2. *(Check 2: Peak energy, Herman bound, and collars)* *$\overline{E}_0(\alpha) := \overline{E}_{100}(\overline{x}; \alpha) \ge 3.487272 > E_{\mathrm{lo}} = 3.486$; $L(E) \ge \frac{1}{2}\operatorname{arccosh}(3.45/2) > 0.50$ for $\lvert E \rvert \ge 3.45$; $4\pi\cosh(2\pi/100) < 13$. On $\lVert u \rVert_\infty \le r_{\mathrm{inner}}$, $\overline{E}_{36}(\overline{x} + u) \ge 3.483065 > E_{\mathrm{low36}}$, and at energy $E_{\mathrm{low36}}$:*
   $$
   \max\big(G_{[2, 36]}(2, 36),\, G_{[-36, -2]}(-36, -2)\big) \le G_{\mathrm{col36}} \le 2.962 \times 10^{-16},
   $$
   $$
   \max\big(G_{[37, 100]}(37, 37),\, G_{[-100, -37]}(-37, -37),\, G_{[2, 100]}(36, 37),\, G_{[-100, -2]}(-37, -36)\big) \le G_{\mathrm{wing36}} \le 0.251.
   $$
   *On $\lVert u \rVert_\infty \le 10^{-4}$ at energy $E_{\mathrm{cut}}$,*
   $$
   \max\big(G_{[2, 100]}(2, 100),\, G_{[-100, -2]}(-100, -2)\big) \le G_{\mathrm{col100}}, \qquad \log G_{\mathrm{col100}} \le -96.83.
   $$
3. *(Check 3: Bulk Green's function off the peak neighborhood)* *Define the excluded bulk neighborhood*
   $$
   U_{\mathrm{bulk}}(\alpha) := \bigcup_{\lvert k \rvert \le 10} \left\{ y \in \mathbb{T}^2 : \lVert y + k\omega - \overline{x} \rVert_{\mathbb{T}^2} < r_{\mathrm{peak}} \right\}.
   $$
   *For every $y \in \mathbb{T}^2 \setminus U_{\mathrm{bulk}}(\alpha)$, the block $h_{[-20, 20]}(y)$ satisfies $\sup\sigma(h_{[-20, 20]}(y)) < E_{\mathrm{cut}}$,*
   $$
   G_{[-20, 20]}(E_{\mathrm{cut}}; j, k) < M_{\mathrm{bulk}}\, e^{-\gamma_b \lvert j - k \rvert} \qquad (j, k \in [-20, 20]),
   $$
   *with $\gamma_b := 0.68$ and $M_{\mathrm{bulk}} := 120$, and the boundary contraction $4 G_{[-20, 20]}(E_{\mathrm{cut}}; j, \pm 20) e^{\gamma_b(\lvert j \mp 20 \rvert + 1)} < 1$ holds for every $j \in [-20, 20]$ with $\lvert j \mp 20 \rvert \ge 19 = L_{\mathrm{bulk}} - 1$. Consequently, by Lemma 3.2, on any interval $I = [a, b]$ covered by even-centered blocks $2m + [-20, 20]$ containing no site $2r$ with $\lVert y + r\omega - \overline{x} \rVert_{\mathbb{T}^2} < r_{\mathrm{peak}}$, we have $\sup\sigma(h_I(y)) < E_{\mathrm{cut}}$ and $G_I(E_{\mathrm{cut}}; j, k) \le M_{\mathrm{glued}} e^{-\gamma_b \lvert j - k \rvert}$ with $M_{\mathrm{glued}} := 240$.*
4. *(Check 4: Spectral gap, inner concavity, and outer annulus)* *At $y = \overline{x}$, $\Delta_{100} := \overline{E}_{100}(\overline{x}) - \lambda_2(h_{[-100, 100]}(\overline{x})) \ge 0.0960$. On $\lVert u \rVert_\infty \le r_{\mathrm{inner}}$, $\Delta_{36}(\overline{x} + u) \ge 0.20 > 0.0960$ and $-\mathfrak{H}(\overline{E}_{36})(\overline{x} + u) \succeq 24.2 I_2$. On the outer annulus $[-r_{\mathrm{peak}}, r_{\mathrm{peak}}]^2 \setminus (-r_{\mathrm{inner}}, r_{\mathrm{inner}})^2$,*
   $$
   \overline{E}_{100}(\overline{x} + u; \alpha) < \inf_{\alpha' \in Q} \overline{E}_{100}(\overline{x}; \alpha') - 10^{-5} \le \overline{E}_0(\alpha) - 10^{-5}.
   $$
5. *(Check 5: Transfer $L_{\mathrm{small}} = 36 \to L_0 = 100$)* *At $y = \overline{x}$, $-\mathfrak{H}(\overline{E}_{100})(\overline{x}; \alpha) \succeq 24.1999 I_2 \succ 24 I_2$, and for all $\lVert u \rVert_\infty \le r_{\mathrm{inner}}$,*
   $$
   \overline{E}_{100}(\overline{x} + u; \alpha) \le \overline{E}_0(\alpha) - \frac{24}{4}\lVert u \rVert_2^2 = \overline{E}_0(\alpha) - 6\lVert u \rVert_2^2.
   $$

*Proof.*
(1) For $1 \le j \le 120$, `torus_dist_lower_rat` computes an exact rational lower bound on $\inf_{x \in [a_i^* - \rho_0, a_i^* + \rho_0]} \lVert 2jx \rVert_{\mathbb{T}}$ and verifies $\max(d_1, d_2) \ge 2 r_{\mathrm{peak}}$ and $\ge a_{\mathrm{sim}}/j$. For $121 \le j \le J_{\mathrm{cut}} = 15000$, `bad_1d_rat` computes the exact rational 1D measure $b_i(j)$ of $\{\alpha_i \in [a_i^* - \rho_0, a_i^* + \rho_0] : \lVert 2j\alpha_i \rVert_{\mathbb{T}} < a_{\mathrm{sim}}/j\}$, and sums $b_1(j) b_2(j)$. For $j > J_{\mathrm{cut}}$, since $\alpha_i \mapsto \lVert 2j\alpha_i \rVert_{\mathbb{T}}$ is periodic of period $h = (2j)^{-1}$ and every interval of length $h$ contains measure exactly $a_{\mathrm{sim}}/j^2$ of the bad set, covering $[a_i^* - \rho_0, a_i^* + \rho_0]$ by $\lceil 4j\rho_0 \rceil \le 4j\rho_0 + 1$ intervals of length $h$ gives $b_i(j) \le (4j\rho_0 + 1) a_{\mathrm{sim}} / j^2$. Hence
$$
\sum_{j > J_{\mathrm{cut}}} b_1(j) b_2(j) \le a_{\mathrm{sim}}^2 \sum_{j > J_{\mathrm{cut}}} \left(\frac{16\rho_0^2}{j^2} + \frac{8\rho_0}{j^3} + \frac{1}{j^4}\right) \le a_{\mathrm{sim}}^2 \left(\frac{16\rho_0^2}{J_{\mathrm{cut}}} + \frac{4\rho_0}{J_{\mathrm{cut}}^2} + \frac{1}{3 J_{\mathrm{cut}}^3}\right)
$$
by integral comparison over $[J_{\mathrm{cut}}, \infty)$. Subtracting from $\operatorname{mes}_2(Q) = (2\rho_0)^2$ gives $\operatorname{mes}_2(Q \cap \mathcal{D}_{\mathrm{sim}}) \ge 2.53905 \times 10^{-8}$. Because $\bigcup_{t > 0} \mathrm{DC}_t$ has full Lebesgue measure in $\mathbb{T}^2$ (by Borel--Cantelli, since $\sum_{k \in \mathbb{Z}^2 \setminus \{0\}} \lvert k \rvert_1^{-3} < \infty$), $\operatorname{mes}_2(\mathcal{E}) = \operatorname{mes}_2(Q \cap \mathcal{D}_{\mathrm{sim}})$.

(2) The lower bounds on $\overline{E}_0(\alpha)$ and $\overline{E}_{36}(\overline{x} + u)$ evaluate certified Rayleigh quotients of explicit integer trial vectors across $Q$ (and a $4 \times 4$ partition of $[-r_{\mathrm{inner}}, r_{\mathrm{inner}}]^2$). The collar and wing upper bounds evaluate Lemma 3.1(2) on the upper-bound diagonal $v^{\mathrm{hi}}_m$ via Lemma 3.1(1).

(3) An adaptive quadtree covers $[0, 1]^2$ starting from a $16 \times 16$ grid. Each box is either certified to lie entirely inside $U_{\mathrm{bulk}}(\alpha)$ for all $\alpha \in Q$ (using exact rational arithmetic in `box_inside_u_bulk`, $1046$ excluded boxes) or certified via Lemma 3.1(1)--(2) on $v^{\mathrm{hi}}$ to satisfy positivity, $G_{[-20, 20]} < M_{\mathrm{bulk}} e^{-\gamma_b \lvert j - k \rvert}$, and the boundary contraction at all distances $\ge 19$ ($3032$ passed boxes, maximum depth $6$). For any interval $I = [a, b]$ containing no $r_{\mathrm{peak}}$-resonant even site $2r$ and having even endpoints with $b - a \ge 40$, every site $j \in I$ lies in an even-centered block $2m + [-20, 20] \subset I$ at distance $\ge 19$ from any interior boundary of $I$ (using $2m = a + 20$ near $a$, $2m \in \{j, j-1\}$ in the interior, and $2m = b - 20$ near $b$); Lemma 3.2 yields $G_I(E_{\mathrm{cut}}; j, k) \le 240 e^{-\gamma_b \lvert j - k \rvert}$.

(4) The gap $\Delta_{100} \ge 0.0960$ is certified by Lemma 3.1(3) (at most $1$ negative pivot at $3.39$ across a $16 \times 16$ partition of $Q$). On $[-r_{\mathrm{inner}}, r_{\mathrm{inner}}]^2$, a $12 \times 12$ grid applies Lemma 3.6 with certified Davis--Kahan eigenvector bounds $d_\psi = \sqrt{2}\, r_{\mathrm{box}} / \eta_{\mathrm{dk}}$ and Lemma 3.1(3) gap $\Delta_{36} \ge 0.20$ on each sub-box, yielding $\lambda_{\max}(\mathfrak{H}(\overline{E}_{36})) \le -24.204 < -24.2$. On the outer annulus, an adaptive k-d tree ($1592$ boxes, maximum depth $16$) certifies via Lemma 3.1(1)--(2) that $(\inf_Q \overline{E}_0 - 10^{-5}) I - h_{[-100, 100]}^{\mathrm{hi}}$ is positive definite.

(5) For $\lVert u \rVert_\infty \le r_{\mathrm{inner}}$, let $\psi$ be the positive unit top eigenvector of $h_{[-100, 100]}(\overline{x} + u)$ with eigenvalue $E = \overline{E}_{100}(\overline{x} + u) \ge \overline{E}_{36}(\overline{x} + u) > E_{\mathrm{low36}}$. On $[2, 100]$, $(E - h_{[2, 100]})\psi|_{[2, 100]} = \psi(1) e_2$, so Lemma 3.1(1) and 3.1(4) give
$$
\psi(36) \le G_{[2, 100]}(E_{\mathrm{low36}}; 36, 2) = G_{[2, 36]}(E_{\mathrm{low36}}; 36, 2)\big(1 + G_{[2, 100]}(E_{\mathrm{low36}}; 37, 36)\big) \le G_{\mathrm{col36}}(1 + G_{\mathrm{wing36}}) =: \psi_{36}^{\mathrm{bd}},
$$
and symmetrically for $\psi(-36)$. The tail mass $\lVert \psi|_{[-100,-37]} \rVert_2^2 + \lVert \psi|_{[37, 100]} \rVert_2^2$ is bounded in `verify.py` by $1.826 \times 10^{-32} < 1/2$, so Lemma 3.5(1) gives $0 \le \overline{E}_{100} - \overline{E}_{36} \le 4 G_{\mathrm{wing36}} (\psi_{36}^{\mathrm{bd}})^2 =: \eta_{\mathrm{init}} \le 1.376 \times 10^{-31}$. Applying Lemma 3.7(2)--(3) (with global quadratic bound $\overline{E}_{36}(\overline{x} + u) \le \overline{E}_{36}(\overline{x}) - \frac{24.2}{2}\lVert u \rVert_2^2$ from (4), so $\nu_0' = 48.4$) yields $-\mathfrak{H}(\overline{E}_{100})(\overline{x}) \succeq 24.1999 I_2 \succ 24 I_2$ and $\overline{E}_{100}(\overline{x} + u) \le \overline{E}_0 - 6\lVert u \rVert_2^2$ on $\lVert u \rVert_\infty \le r_{\mathrm{inner}}$. $\square$

---

## 5. Infinite Deterministic M-Matrix Edge Multiscale Induction

Fix any $(\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}}$. Define the sequence of even scales
$$
L_0 := 100, \qquad L_1 := 2000, \qquad L_{s+1} := 2 \left\lceil \frac{L_s^{1.35}}{2} \right\rceil \quad (s \ge 1),
$$
so $L_2 = 28602$ and $L_3 = 1037852$. Fix $c_{\mathfrak{T}} := 1.1$ and define, for each $s \ge 0$,
$$
\mathfrak{T}_s := \{ k\omega \in \mathbb{T}^2 : k \in \mathbb{Z},\; \lvert 2k \rvert \le c_{\mathfrak{T}} L_s \}, \qquad m_{\max}(s) := \left\lfloor \frac{1 + c_{\mathfrak{T}}}{2} L_{s+1} + \frac{c_{\mathfrak{T}}}{2} L_s \right\rfloor, \qquad \epsilon_s := \frac{a_{\mathrm{sim}}}{2.01\, m_{\max}(s)}.
$$
Notice that for every $1 \le j \le m_{\max}(s)$, the simultaneous Diophantine condition $(\alpha_1, \alpha_2) \in \mathcal{D}_{\mathrm{sim}}$ implies
$$
\lVert j\omega \rVert_{\mathbb{T}^2} \ge \frac{a_{\mathrm{sim}}}{m_{\max}(s)} = 2.01\,\epsilon_s > 2\epsilon_s.
$$
Given sequences $\gamma_s > 0$, $M_s \ge 1$, and $\nu_s \in [23.5, 24]$ defined recursively below, set
$$
\overline{E}_s := \overline{E}_{L_s}(\overline{x}; \alpha), \qquad \delta_s := \frac{\nu_s}{16}\,\epsilon_s^2, \qquad E_s^{\mathrm{test}} := \overline{E}_s - \delta_s.
$$
Because $\overline{E}_{s+1} \ge \overline{E}_s$, $\epsilon_{s+1} < \epsilon_s$, and $\nu_{s+1} \le \nu_s$, the test energies satisfy $E_{\mathrm{cut}} < E_0^{\mathrm{test}} < E_1^{\mathrm{test}} < E_2^{\mathrm{test}} < \cdots$, so by Lemma 3.1(1) every Green's function decay estimate established at energy $E_s^{\mathrm{test}}$ persists automatically at all higher energies $E \ge E_s^{\mathrm{test}}$.

**Definition 5.1 (Scale-$s$ Induction Statement $\mathcal{I}(s)$).**
*For $s \ge 0$, we say $\mathcal{I}(s)$ holds with parameters $(\gamma_s, M_s, \nu_s)$ if:*
- $\mathcal{I}_1(s)$ *(Good blocks)*: *For every $y \in \mathbb{T}^2$ with $\operatorname{dist}(y - \overline{x}, \mathfrak{T}_s) \ge \epsilon_s$, $\sup\sigma(h_{[-L_s, L_s]}(y)) < E_s^{\mathrm{test}}$ and*
  $$
  G_{[-L_s, L_s]}(E_s^{\mathrm{test}}; j, k) \le M_s\, e^{-\gamma_s \lvert j - k \rvert} \qquad \text{for all } j, k \in [-L_s, L_s].
  $$
- $\mathcal{I}_2(s)$ *(Local non-degenerate maximum)*: *At $y = \overline{x}$, $-\mathfrak{H}(\overline{E}_{L_s})(\overline{x}) \succeq \nu_s I_2$, $\Delta_s := \overline{E}_s - \lambda_2(h_{[-L_s, L_s]}(\overline{x})) \ge \Delta_s^{\mathrm{lb}}$ (with $\Delta_0^{\mathrm{lb}} = 0.096$ and $\Delta_s^{\mathrm{lb}} = \delta_{s-1}/2$ for $s \ge 1$), and*
  $$
  \overline{E}_{L_s}(\overline{x} + u) \le \overline{E}_s - \frac{\nu_s}{4}\lVert u \rVert_2^2 \qquad \text{for all } \lVert u \rVert_\infty \le \epsilon_s.
  $$

**Theorem 5.2 (Infinite Deterministic Edge Multiscale Induction).**
*For every $(\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}}$, there exist sequences $(\gamma_s, M_s, \nu_s)_{s \ge 0}$ (independent of $\alpha \in Q \cap \mathcal{D}_{\mathrm{sim}}$) such that $\mathcal{I}(s)$ holds for every integer $s \ge 0$, and for every $s \ge 3$ the closed analytic invariant $\mathcal{J}(s)$ holds:*
$$
L_s \ge 10^6, \qquad 0.22 + 0.14\, L_s^{-0.15} \le \gamma_s \le 0.30, \qquad \log M_s \le 0.05\, L_s^{0.85}, \qquad 23.5 + L_s^{-1} \le \nu_s \le 24.
$$

*Proof.*
We proceed in three steps: the bootstrap $\mathcal{I}(0)$, the explicit steps $s = 0, 1, 2$ certified in `verify.py`, and the closed analytic step $\mathcal{J}(s) \implies \mathcal{J}(s+1)$ for all $s \ge 3$.

**Step 1: Base scale $\mathcal{I}(0)$.**
Set $\gamma_0 := \gamma_b = 0.68$ and $\nu_0 := 24$. Since $\epsilon_0 < r_{\mathrm{inner}} = 0.006$ and $\Delta_0 \ge 0.0960$, Proposition 4.1(4)--(5) directly gives $\mathcal{I}_2(0)$. To verify $\mathcal{I}_1(0)$, fix $y \in \mathbb{T}^2$ with $\operatorname{dist}(y - \overline{x}, \mathfrak{T}_0) \ge \epsilon_0$, and call an even site $2r$ a *bulk peak* if $\lVert y + r\omega - \overline{x} \rVert_{\mathbb{T}^2} < r_{\mathrm{peak}}$. By Check 1, $\min_{1 \le j \le 120} \lVert j\omega \rVert_{\mathbb{T}^2} > 2 r_{\mathrm{peak}}$, so $[-100, 100]$ contains at most one bulk peak $2r_0$.
- If $[-100, 100]$ contains no bulk peak, Proposition 4.1(3) (and $E_0^{\mathrm{test}} > E_{\mathrm{cut}}$, certified in Check 6) gives $G_{[-100, 100]}(E_0^{\mathrm{test}}; j, k) \le 240 e^{-\gamma_0 \lvert j - k \rvert} \le M_0 e^{-\gamma_0 \lvert j - k \rvert}$.
- If $[-100, 100]$ contains a unique bulk peak $2r_0$, put $C := [2r_0 - 1, 2r_0 + 1] \cap [-100, 100]$ ($w_{\mathrm{core}} \le 2$), $W_L := [-100, 2r_0 - 2]$, $W_R := [2r_0 + 2, 100]$, and $J_0 := (2r_0 + [-100, 100]) \cap [-100, 100]$. On $W_R$, if $\lvert W_R \rvert \ge 40$ then Proposition 4.1(3) gives $G_{W_R} \le M_{\mathrm{glued}} e^{-\gamma_b \lvert j - k \rvert}$; if $\lvert W_R \rvert < 40$ then $W_R \subset [2r_0 + 2, 2r_0 + 42]$, which is a single good bulk block (any other bulk peak $2r_1$ inside it would satisfy $1 \le r_1 - r_0 \le 21 \le 120$, impossible), so Lemma 3.1(1) gives $G_{W_R} \le M_{\mathrm{bulk}} e^{-\gamma_b \lvert j - k \rvert} \le M_{\mathrm{glued}} e^{-\gamma_b \lvert j - k \rvert}$ (and symmetrically for $W_L$). Next, since $\lvert 2r_0 \rvert \le 100 \le 1.1 L_0$, $(-r_0)\omega \in \mathfrak{T}_0$, so $u := (y + r_0 \omega) - \overline{x} = (y - \overline{x}) - (-r_0)\omega$ satisfies $\epsilon_0 \le \lVert u \rVert_{\mathbb{T}^2} < r_{\mathrm{peak}}$. Combining Proposition 4.1(4) (outer annulus, using $4\delta_0 < 10^{-5}$, Check 6) and Proposition 4.1(5) (inner square, using $6\epsilon_0^2 = 4\delta_0$) yields $\sup\sigma(h_{J_0}(y)) \le \overline{E}_{100}(\overline{x} + u) \le \overline{E}_0 - 4\delta_0 = E_0^{\mathrm{test}} - 3\delta_0$. Any interior boundary $p_L = 2r_0 - 100$ (or $p_R = 2r_0 + 100$) has collar distance $(c_L - 1) - (p_L - 1) = L_0 - 1 = 99$, and Check 6 verifies $\kappa_{\mathrm{boot}} = 2 M_{\mathrm{glued}} e^{-99\gamma_b} / (3\delta_0) < 1/4$. Lemma 3.4 therefore proves $\mathcal{I}_1(0)$ with $M_0 := 4 M_{\mathrm{glued}}^2 \max(M_{\mathrm{glued}}, \frac{2}{3\delta_0}) e^{4\gamma_b}$.

**Step 2: Inductive step $\mathcal{I}(s) \implies \mathcal{I}(s+1)$ ($s \ge 0$).**
Assume $\mathcal{I}(s)$ holds. Define $\gamma_{s+1} := \gamma_s - (\log(4 M_s) + \gamma_s)/L_s$. Call an even site $2r$ a *scale-$s$ resonance* for $y \in \mathbb{T}^2$ if $\lVert y + r\omega - \overline{x} \rVert_{\mathbb{T}^2} < \epsilon_s$. A scale-$s$ block $2m + [-L_s, L_s]$ fails the hypothesis of $\mathcal{I}_1(s)$ if and only if there is a scale-$s$ resonance $2r$ with $\lvert 2m - 2r \rvert \le c_{\mathfrak{T}} L_s$. Any such resonance affecting a block inside $[-L_{s+1}, L_{s+1}]$ satisfies $\lvert 2r \rvert \le L_{s+1} + (c_{\mathfrak{T}} - 1) L_s < c_{\mathfrak{T}} L_{s+1}$. If two distinct resonances $2r_0, 2r_1$ satisfy $\lvert 2r_0 \rvert \le c_{\mathfrak{T}} L_{s+1}$ and $\lvert 2r_1 \rvert \le L_{s+1} + (c_{\mathfrak{T}} - 1) L_s$, then
$$
1 \le \lvert r_1 - r_0 \rvert \le \frac{c_{\mathfrak{T}} L_{s+1} + L_{s+1} + (c_{\mathfrak{T}} - 1) L_s}{2} = 1.05 L_{s+1} + 0.05 L_s \le m_{\max}(s),
$$
contradicting $\lVert (r_1 - r_0)\omega \rVert_{\mathbb{T}^2} > 2\epsilon_s$. Hence at most one scale-$s$ resonance $2r_0$ affects $[-L_{s+1}, L_{s+1}]$.

Let $q_s := \lfloor c_{\mathfrak{T}} L_s / 2 \rfloor + 1$ so $2q_s$ is the smallest even integer strictly exceeding $c_{\mathfrak{T}} L_s$. For $s \ge 1$, set $r_{\mathrm{core}}(s) := 2q_s - L_s - 1 \le 0.1 L_s + 1$, $w_{\mathrm{core}}(s) := 2 r_{\mathrm{core}}(s) \le 0.2 L_s + 2$, and $d_{\mathrm{col}}(s) := L_s - r_{\mathrm{core}}(s) \ge 0.9 L_s - 1$. For $s = 0$, we use the sharper bulk-covered inner collar $r_{\mathrm{core}}(0) := 1$, $w_{\mathrm{core}}(0) := 2$, $d_{\mathrm{col}}(0) := 99$: around the unique scale-$0$ resonance $2r_0$, any other even site $2r \in [2r_0 - 180, 2r_0 + 180]$ satisfies $1 \le \lvert r - r_0 \rvert \le 90 \le 120$, so $\lVert y + r\omega - \overline{x} \rVert_{\mathbb{T}^2} \ge 0.07612 - \epsilon_0 > r_{\mathrm{peak}}$ and every bulk block inside $[2r_0 + 2, 2r_0 + 180]$ (and $[2r_0 - 180, 2r_0 - 2]$) is good at $E_{\mathrm{cut}}$ with decay $\gamma_b > \gamma_1$ and constant $M_{\mathrm{bulk}} \le M_0$.

*Proof of $\mathcal{I}_1(s+1)$.* Fix $y$ with $\operatorname{dist}(y - \overline{x}, \mathfrak{T}_{s+1}) \ge \epsilon_{s+1}$. To avoid any circular dependence on $\nu_{s+1}$ before $\mathcal{I}_2(s+1)$ is proved (matching `verify.py`), define the auxiliary margin $\tilde{\delta}_{s+1} := \frac{\nu_s}{16}\,\epsilon_{s+1}^2$ and energy $\tilde{E}_{s+1} := \overline{E}_{s+1} - \tilde{\delta}_{s+1}$. Since $\epsilon_{s+1} < \epsilon_s$ and $\nu_{s+1} \le \nu_s$, we have $E_s^{\mathrm{test}} < \tilde{E}_{s+1} \le E_{s+1}^{\mathrm{test}}$; hence establishing $\mathcal{I}_1(s+1)$ at energy $E = \tilde{E}_{s+1}$ automatically implies $\mathcal{I}_1(s+1)$ at $E_{s+1}^{\mathrm{test}}$ by M-matrix upward monotonicity (Lemma 3.1(1)).
- If no scale-$s$ resonance affects $[-L_{s+1}, L_{s+1}]$, every site $j \in [-L_{s+1}, L_{s+1}]$ lies in a good scale-$s$ block inside $[-L_{s+1}, L_{s+1}]$ at distance $\ge L_s - 1$ from any interior boundary, so Lemma 3.2 and Remark 3.3 give $G_{[-L_{s+1}, L_{s+1}]}(E; j, k) \le 2 M_s e^{-\gamma_{s+1} \lvert j - k \rvert} \le M_{s+1} e^{-\gamma_{s+1} \lvert j - k \rvert}$.
- If $s = 0$ and a unique scale-$0$ resonance $2r_0$ satisfies $\lvert 2r_0 \rvert \in \{2002, 2004, 2006, 2008, 2010\}$ (no-core boundary case, where $2r_0 \notin [-2000, 2000]$): suppose $2r_0 > 2000$ (the case $2r_0 < -2000$ is symmetric). Every even site $2r \in [2r_0 - 180, 2000] \subset [2r_0 - 180, 2r_0 - 2]$ has $1 \le r_0 - r \le 90 \le 120$, so $\lVert y + r\omega - \overline{x} \rVert_{\mathbb{T}^2} \ge 0.07612 - \epsilon_0 > r_{\mathrm{peak}}$; thus every site $j \in [2r_0 - 160, 2000]$ is covered by a good bulk block $2m + [-20, 20] \subset [2r_0 - 180, 2000] \subset [-2000, 2000]$ (as $2000 - (2r_0 - 180) \ge 170 \ge 40$). Every remaining site $j \in [-2000, 2r_0 - 161]$ lies in a good scale-$0$ block $2m + [-100, 100] \subset [-2000, 2000]$ (using $2m = -1900$ for $j \le -1900$, and $2m \in \{j, j-1\}$ for $-1899 \le j \le 2r_0 - 161$, since $2r_0 - 2m \ge 161 > 110$ and $2m + 100 \le 2r_0 - 61 < 2000$). Since $M_{\mathrm{bulk}} \le M_0$ and $\gamma_b > \gamma_1$, Lemma 3.2 directly yields $G_{[-2000, 2000]}(E; j, k) \le 2 M_0 e^{-\gamma_1 \lvert j - k \rvert} \le M_1 e^{-\gamma_1 \lvert j - k \rvert}$.
- Otherwise, a unique scale-$s$ resonance $2r_0$ affects $[-L_{s+1}, L_{s+1}]$ with $\lvert 2r_0 \rvert \le 2000$ (for $s = 0$) or $\lvert 2r_0 \rvert \le L_{s+1} + (c_{\mathfrak{T}} - 1)L_s$ (for $s \ge 1$). Note that for $s \ge 1$, since $2r_0 - L_{s+1}$ and $2q_s - L_s$ are both even with $2r_0 - L_{s+1} \le (c_{\mathfrak{T}} - 1)L_s < 2q_s - L_s$, we have $2r_0 - L_{s+1} \le 2q_s - L_s - 2 = r_{\mathrm{core}}(s) - 1$, i.e. $2r_0 - r_{\mathrm{core}}(s) \le L_{s+1} - 1$ (and symmetrically $2r_0 + r_{\mathrm{core}}(s) \ge -L_{s+1} + 1$). Therefore, in every case of this branch, the core $C := [2r_0 - r_{\mathrm{core}}(s), 2r_0 + r_{\mathrm{core}}(s)] \cap [-L_{s+1}, L_{s+1}]$ and $J_0 := (2r_0 + [-L_s, L_s]) \cap [-L_{s+1}, L_{s+1}] \supset C$ are strictly non-empty, with complementary wings $W_L := [-L_{s+1}, 2r_0 - r_{\mathrm{core}}(s) - 1]$ and $W_R := [2r_0 + r_{\mathrm{core}}(s) + 1, L_{s+1}]$.
  - *Wing decay on $W_R$ (and symmetrically $W_L$):* For $s \ge 1$, every even center $2m \ge 2r_0 + 2q_s$ gives a good scale-$s$ block (if $W_R$ has length $< 2L_s$, then $W_R \subset 2m_R + [-L_s, L_s]$ with $2m_R = 2r_0 + 2q_s$, which is good because any second resonance affecting it would satisfy $1 \le \lvert r_1 - r_0 \rvert \le (2q_s + c_{\mathfrak{T}} L_s)/2 \le 1.1 L_s + 1 \le m_{\max}(s)$). Lemma 3.2 and Remark 3.3 therefore yield $G_{W_R}(E_s^{\mathrm{test}}; j, k) \le 2 M_s e^{-\gamma_{s+1} \lvert j - k \rvert}$. For $s = 0$, on $W_R = [2r_0 + 2, L_1]$ (if non-empty): if $0 < L_1 - 2r_0 \le 40$, then $W_R \subset [2r_0 + 2, 2r_0 + 42]$, which is a single good bulk block (any other bulk peak inside it would satisfy $1 \le r_1 - r_0 \le 21 \le 120$, impossible), so Lemma 3.1(1) gives $G_{W_R} \le M_{\mathrm{bulk}} e^{-\gamma_b \lvert j - k \rvert} \le 2 M_0 e^{-\gamma_1 \lvert j - k \rvert}$; if $40 < L_1 - 2r_0 \le 180$, then $W_R$ is covered by good bulk blocks inside $W_R$; if $L_1 - 2r_0 > 180$, sites in $[2r_0 + 2, 2r_0 + 160]$ are covered by good bulk blocks in $[2r_0 + 2, 2r_0 + 180]$ while sites in $[2r_0 + 161, L_1]$ are covered by good scale-$0$ blocks (using $W_R \cap [2r_0 + 12, 2r_0 + 212]$ if $L_1 - 2r_0 < 212$, which has left boundary distance $\ge 149 > L_0$ and no interior right boundary, and $2m \in \{j, j-1\}$ or $L_1 - 100$ if $L_1 - 2r_0 \ge 212$). Since $M_{\mathrm{bulk}} \le M_0$ and $\gamma_b > \gamma_1$, Lemma 3.2 (variable block sizes) gives $G_{W_R}(E_0^{\mathrm{test}}; j, k) \le 2 M_0 e^{-\gamma_1 \lvert j - k \rvert}$ in all cases.
  - *Core spectral bound:* Since $\lvert 2r_0 \rvert < c_{\mathfrak{T}} L_{s+1}$, $(-r_0)\omega \in \mathfrak{T}_{s+1}$, so $u := (y + r_0\omega) - \overline{x}$ satisfies $\epsilon_{s+1} \le \lVert u \rVert_{\mathbb{T}^2} < \epsilon_s$. By $\mathcal{I}_2(s)$ and $\overline{E}_s \le \overline{E}_{s+1}$,
    $$
    \sup\sigma(h_{J_0}(y)) \le \overline{E}_{L_s}(\overline{x} + u) \le \overline{E}_s - \frac{\nu_s}{4}\epsilon_{s+1}^2 \le \overline{E}_{s+1} - 4\tilde{\delta}_{s+1} = \tilde{E}_{s+1} - 3\tilde{\delta}_{s+1}.
    $$
  - *Gluing contraction:* For $s \ge 1$, $\beta_L + \beta_R \le 2 \cdot (2 M_s) e^{-\gamma_{s+1} d_{\mathrm{col}}(s)}$, so $\kappa_s \le 4 M_s e^{-\gamma_{s+1} d_{\mathrm{col}}(s)} / (3\tilde{\delta}_{s+1})$. For $s = 0$, applying the standard resolvent identity on $V_R := [2r_0 + 2, 2r_0 + 180] \cap W_R \subset W_R$ (when $L_1 > 2r_0 + 180$, so $(E - h_{V_R}) G_{W_R}(\cdot, 2r_0 + 2)|_{V_R} = e_{2r_0 + 2} + G_{W_R}(2r_0 + 181, 2r_0 + 2) e_{2r_0 + 180}$, while for $L_1 \le 2r_0 + 180$ the second term is absent) yields
    $$
    G_{W_R}(2r_0 + 101, 2r_0 + 2) \le M_{\mathrm{glued}} e^{-99\gamma_b} + M_{\mathrm{glued}} e^{-79\gamma_b}\big(2 M_0 e^{-179\gamma_1}\big),
    $$
    and symmetrically on $W_L$. Once $\kappa_s \le 1/4$, Lemma 3.4 yields $\mathcal{I}_1(s+1)$ at $\tilde{E}_{s+1}$ (hence at $E_{s+1}^{\mathrm{test}}$) with
    $$
    M_{s+1} := 4(2 M_s)^2 \max\!\left(2 M_s,\, \frac{2}{3\tilde{\delta}_{s+1}}\right) e^{\gamma_{s+1}(w_{\mathrm{core}}(s) + 2)} = 16 M_s^2 \max\!\left(2 M_s,\, \frac{2}{3\tilde{\delta}_{s+1}}\right) e^{\gamma_{s+1}(w_{\mathrm{core}}(s) + 2)}.
    $$

*Proof of $\mathcal{I}_2(s+1)$.* Fix $\lVert u \rVert_\infty \le \epsilon_{s+1}$ and $y = \overline{x} + u$. Then $r_0 = 0$ is the unique scale-$s$ resonance in $[-L_{s+1}, L_{s+1}]$, so $W_L = [-L_{s+1}, -r_{\mathrm{core}}(s) - 1]$ and $W_R = [r_{\mathrm{core}}(s) + 1, L_{s+1}]$ satisfy $G_{W_L}, G_{W_R} \le 2 M_s e^{-\gamma_{s+1}\lvert j - k \rvert}$ at energy $E_s^{\mathrm{test}}$. To see that $\overline{E}_{L_{s+1}}(\overline{x} + u) \ge \overline{E}_{L_s}(\overline{x} + u) > E_s^{\mathrm{test}}$, let $\phi_0$ be the positive unit top eigenvector of $h_{[-L_s, L_s]}(\overline{x})$. By exact reflection symmetry $R h_{[-L_s, L_s]}(\overline{x}) R^{-1} = h_{[-L_s, L_s]}(\overline{x})$ (Lemma 2.1(2)) and simplicity of $\overline{E}_s$, $\phi_0(-m) = \phi_0(m)$ for all $m \in [-L_s, L_s]$. Expanding $2\cos(2\pi(y_j + u_j + m\alpha_j)) = 2\cos(2\pi(y_j + m\alpha_j))\cos(2\pi u_j) - 2\sin(2\pi(y_j + m\alpha_j))\sin(2\pi u_j)$, the $\sin(2\pi(y_j + m\alpha_j))$ term is odd in $m$ (since $y_1 = 0$ and $y_2 = 1/2$), so its expectation in the even state $\phi_0$ vanishes identically. Therefore the Rayleigh quotient of $\phi_0$ satisfies
$$
\overline{E}_{L_s}(\overline{x} + u) \ge \langle \phi_0, h_{[-L_s, L_s]}(\overline{x} + u) \phi_0 \rangle = \overline{E}_s - \sum_{m=-L_s}^{L_s} v_m(\overline{x})\big(1 - \cos(2\pi u_{s(m)})\big)\phi_0(m)^2 \ge \overline{E}_s - 4\pi^2 \lVert u \rVert_\infty^2 \ge \overline{E}_s - 4\pi^2 \epsilon_{s+1}^2,
$$
using $1 - \cos(2\pi t) \le 2\pi^2 t^2$ and $\lvert v_m(\overline{x}) \rvert \le 2$. Since $\epsilon_{s+1} / \epsilon_s \le 1/10$ for all $s \ge 0$, we have $4\pi^2 \epsilon_{s+1}^2 < \frac{23.5}{16} \epsilon_s^2 \le \delta_s$, and hence $\overline{E}_{L_{s+1}}(\overline{x} + u) \ge \overline{E}_{L_s}(\overline{x} + u) > E_s^{\mathrm{test}}$ for all $\lVert u \rVert_\infty \le \epsilon_{s+1}$.

Now let $\psi$ be the positive unit top eigenvector of $h_{[-L_{s+1}, L_{s+1}]}(\overline{x} + u)$. Since $\overline{E}_{L_{s+1}}(\overline{x} + u) > E_s^{\mathrm{test}}$, Lemma 3.1(1) gives $\psi(m) \le G_{W_R}(E_s^{\mathrm{test}}; m, r_{\mathrm{core}}(s) + 1)$ for $m \in W_R$ (and symmetrically on $W_L$).
- For $s = 0$, since $\epsilon_1 < 10^{-4}$ and $E_0^{\mathrm{test}} > E_{\mathrm{cut}}$, the resolvent identity on $[2, 180] \subset W_R$ (and $[101, 180] \subset W_R^+$) gives $G_{W_R}(E_0^{\mathrm{test}}; 101, 100)$ and $G_{W_R^+}(E_0^{\mathrm{test}}; 101, 101) \le M_{\mathrm{glued}} + M_{\mathrm{glued}} e^{-79\gamma_b} (2 M_0) \le 241 =: G_{101}^{\mathrm{ub}}$ (Check 6), and Lemma 3.1(4) then gives $\psi(\pm 100) \le G_{\mathrm{col100}}(1 + G_{101}^{\mathrm{ub}})$.
- For $s \ge 1$, $\psi(\pm L_s) \le 2 M_s e^{-\gamma_{s+1}(d_{\mathrm{col}}(s) - 1)}$ and $G_{W_R^+}(E_s^{\mathrm{test}}; L_s + 1, L_s + 1) \le 2 M_s$.
In both cases, on $W_R^+$ (and symmetrically $W_L^-$), $\lVert \psi|_{W_L^-} \rVert_2^2 + \lVert \psi|_{W_R^+} \rVert_2^2 \le \frac{8 M_s^2}{1 - e^{-2\gamma_{s+1}}} \psi_{\mathrm{bd}}^2 < 1/4$ (where $\psi_{\mathrm{bd}}$ is the bound on $\lvert \psi(\pm L_s) \rvert$), so Lemma 3.5(1) gives $0 \le \overline{E}_{L_{s+1}}(\overline{x} + u) - \overline{E}_{L_s}(\overline{x} + u) \le \eta_s$ with $\eta_0 = 4 G_{101}^{\mathrm{ub}} (G_{\mathrm{col100}}(1 + G_{101}^{\mathrm{ub}}))^2$ and $\eta_s = 32 M_s^3 e^{-2\gamma_{s+1}(d_{\mathrm{col}}(s) - 1)}$ ($s \ge 1$). At $u = 0$, the identical decay estimate gives $\lvert \psi_2(\pm L_s) \rvert \le \psi_{\mathrm{bd}}$ and $\lVert \psi_2|_{W_L^-} \rVert_2^2 + \lVert \psi_2|_{W_R^+} \rVert_2^2 < 1/4$ for any second unit eigenvector $\psi_2$ with $\lambda_2 \ge E_s^{\mathrm{test}}$; since $4 \psi_{\mathrm{bd}}^2 \Gamma_{\mathrm{w}} \le 2\eta_s$, Lemma 3.5(2) yields $\Delta_{s+1} \ge \min(\delta_s, \Delta_s^{\mathrm{lb}} - 2\eta_s) \ge \delta_s / 2 =: \Delta_{s+1}^{\mathrm{lb}}$ (as $2\eta_s < \delta_s/2$ and $\Delta_s^{\mathrm{lb}} > \delta_s$). Finally, Lemma 3.7(2)--(3) produces $\nu_{s+1} := \nu_s - dH_s - 4\eta_s / \rho_s^2$, establishing $\mathcal{I}_2(s+1)$.

**Step 3: Verification for $s = 0, 1, 2$ and closed induction $\mathcal{J}(s) \implies \mathcal{J}(s+1)$ for $s \ge 3$.**
Check 6 of `verify.py` certifies all inequalities of Step 2 in 35-digit `arb` arithmetic for $s = 0, 1, 2$, producing:

| Step $s$ | $L_s \to L_{s+1}$ | $\gamma_{s+1}$ | $\log M_{s+1}$ | $\log \kappa_s$ | $\log \eta_s$ | $\nu_{s+1}$ |
| --- | --- | --- | --- | --- | --- | --- |
| $0$ | $100 \to 2000$ | $0.3171$ | $107.4$ | $-37.3$ | $-175.8$ | $24.0000$ |
| $1$ | $2000 \to 28602$ | $0.2626$ | $431.7$ | $-332.6$ | $-618.5$ | $24.0000$ |
| $2$ | $28602 \to 1037852$ | $0.2474$ | $2714.8$ | $-5894.6$ | $-11437.6$ | $24.0000$ |

At $s = 3$ ($L_3 = 1037852 \ge 10^6$), Check 6 certifies $\mathcal{J}(3)$: $\gamma_3 \ge 0.2474 > 0.2375 \ge 0.22 + 0.14 L_3^{-0.15}$, $\log M_3 \le 2714.8 < 6496.6 \le 0.05 L_3^{0.85}$, and $\nu_3 \ge 23.9999 > 23.5 + L_3^{-1}$.

Now assume $\mathcal{J}(s)$ holds at some $s \ge 3$, and write $L := L_s \ge 10^6$. Check 6 certifies at $L_{\min} = 10^6$ each of the following monotone-in-$L$ inequalities (every quotient of the form $c_1 L^{-\theta} + c_2 (\log L)/L$ or $L e^{-c L}$ is strictly decreasing on $[10^6, \infty)$):
- **(A) Scale growth:** $L^{1.35} \le L_{s+1} < 1.0001 L^{1.35}$, $L_{s+1} > 100 L$, and $L_{s+2} < 1.0003 L^{1.8225}$.
- **(B) Decay rate:** $\gamma_s - \gamma_{s+1} \le (0.05 + (\log 4 + 0.30) L^{-0.85}) L^{-0.15} < 0.06 L^{-0.15} < 0.14(1 - 100^{-0.15}) L^{-0.15} \le 0.14(L^{-0.15} - L_{s+1}^{-0.15})$, so $0.22 + 0.14 L_{s+1}^{-0.15} \le \gamma_{s+1} < \gamma_s \le 0.30$.
- **(C) $\epsilon$ and $\delta$ bounds:** $m_{\max}(s) \le 1.06 L^{1.35}$, $m_{\max}(s+1) \le 1.07 L^{1.8225}$, so $\epsilon_s > 0.09 L^{-1.35}$, $\epsilon_{s+1} > 0.09 L^{-1.8225}$, $-\log(3\tilde{\delta}_{s+1}) \le 4 + 3.65 \log L$, and $-\log \Delta_{s+1}^{\mathrm{lb}} \le 6 + 2.70 \log L$ (with $\Delta_{s+1}^{\mathrm{lb}} < 10^{-18} < 0.52$, so $r_{s+1} = \Delta_{s+1}^{\mathrm{lb}}/52$).
- **(D) Contraction:** $d_{\mathrm{col}}(s) \ge 0.9 L - 1$, so $\log \kappa_s \le \log 4 + 0.05 L^{0.85} + 4 + 3.65 \log L - 0.22(0.9 L - 1) \le -0.18 L < -\log 4$.
- **(E) Prefactor:** $0.05 L^{0.85} > 4 + 3.65 \log L$, so $\log M_{s+1} \le \log 32 + 0.15 L^{0.85} + 0.30(0.2 L + 4) \le 0.08 L < 0.05 L^{0.1475} L \le 0.05 L_{s+1}^{0.85}$.
- **(F) Shift, tail mass, and gap:** $\log \eta_s \le \log 32 + 0.15 L^{0.85} - 0.44(0.9 L - 2) \le -0.36 L$, tail mass $\le \frac{32}{1 - e^{-0.44}} \exp(0.20 L^{0.85} - 0.44(0.9 L - 2)) < e^{-2} < 1/4$, and $2\eta_s \le 2 e^{-0.36 L} < \Delta_{s+1}^{\mathrm{lb}}$.
- **(G) $C^3$ constant and $t_{\mathrm{opt}}$:** $\log M_{s+1}^{(3)} \le 30 + 5.40 \log L$, $\log \min(\epsilon_{s+1}, r_{s+1}/2) \ge -11 - 2.70 \log L > \frac{1}{3}(\log 6 - 0.36 L) \ge \log t_{\mathrm{opt}}$.
- **(H) Concavity:** $\log dH_s \le \log 2 + 20 + 3.60 \log L - 0.12 L < -0.10 L$ (so $\nu' = \nu_s - dH_s > 23$, $\log \rho_s \ge -30 - 5.40 \log L$), $\log(4\eta_s/\rho_s^2) \le \log 4 + 60 + 10.80 \log L - 0.36 L < -0.25 L$, and $dH_s + 4\eta_s/\rho_s^2 \le 2 e^{-0.10 L} < 0.99 / L < L^{-1} - L_{s+1}^{-1}$, so $\nu_{s+1} \ge 23.5 + L_{s+1}^{-1}$.

Thus $\mathcal{J}(s) \implies \mathcal{J}(s+1)$ and $\mathcal{I}(s) \implies \mathcal{I}(s+1)$ hold for all $s \ge 3$. $\square$

---

## 6. Two-Sublattice Extension of Goldstein--Schlag--Voda Theorem C and Proof of Theorem 1.1

Fix $(\alpha_1, \alpha_2) \in \mathcal{E}$, so $(\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}}$ and $\omega = (2\alpha_1, 2\alpha_2) \in \mathrm{DC}_t$ for some $t > 0$. To align sign conventions with Goldstein--Schlag--Voda (2019), set
$$
\widetilde{H}(y) := -h_y, \qquad \underline{E}^{[-N, N]}(y) := -\overline{E}_N(y) = \inf\sigma(\widetilde{H}_{[-N, N]}(y)), \qquad \underline{E}_s := -\overline{E}_s.
$$
By Lemma 2.1(4), $\sigma(\widetilde{H}(y)) = -S(\alpha_1, \alpha_2) = S(\alpha_1, \alpha_2)$ for every $y \in \mathbb{T}^2$.

### 6.1 Verification of All Basic Tools for the 2-Sublattice Operator $\widetilde{H}(y)$

In Goldstein--Schlag--Voda (2019, Sections 2, 4, 5, 6, and 8), Theorems D, E, B, and C depend on the underlying operator solely through: (i) the matrix LDT (`thm:anyLDT`), (ii) the rate of convergence of finite-scale Lyapunov exponents (`prop:uniform`), (iii) the determinant LDT (`thm:DirLDT`) and its standard consequences (`prop:logupper`, `cor:liplap`, `lem:Green`, `cor:4.6zeros`, `lem:Poissoncover`, `lem:Greencoverap0`, `lem:Greencoverap1`, `prop:localization`, `lem:eigenvector-stability`, `prop:stabilization`), and (iv) translation covariance of Dirichlet restrictions. We verify each of these four ingredients for $\widetilde{H}(y)$ directly from our opened references.

**Proposition 6.1 (Basic Tools for the 2-Sublattice Cocycle).**
*Assume $\omega = (2\alpha_1, 2\alpha_2) \in \mathrm{DC}_t$ and let $\rho = 1/2$. Denote the transfer matrix of $\widetilde{H}(y)$ at energy $E \in \mathbb{C}$ by $\widetilde{M}_{[a, b]}(y, E) := M_{[a, b]}(y, -E)$, and put $L_{\widetilde{H}, [a, b]}(E; \eta) := \frac{1}{b - a + 1} \int_{\mathbb{T}^2} \log \lVert \widetilde{M}_{[a, b]}(y + i\eta, E) \rVert\, dy$ and $L_{\widetilde{H}, [a, b]}(E) := L_{\widetilde{H}, [a, b]}(E; 0)$. For every compact set $K \subset \mathbb{C}$ with $\inf_{E \in K} L_{\widetilde{H}}(E) > \gamma > 0$, there exist exponents $\sigma, \tau \in (0, 1)$ (depending only on the Diophantine exponent $b = 3$ and dimension $d = 2$) and constants $C_0, N_0$ (depending on $t, \gamma, K$) such that:*
1. *(Matrix LDT on complex strips)* *For all $N \ge N_0$, $E \in K$, and $\eta \in \mathbb{R}^2$ with $\lVert \eta \rVert_\infty \le 3\rho/4$,*
   $$
   \operatorname{mes}_2\left\{ y \in \mathbb{T}^2 : \left\lvert \frac{1}{N} \log \lVert \widetilde{M}_{[a, a+N-1]}(y + i\eta, E) \rVert - L_{\widetilde{H}, [a, a+N-1]}(E; \eta) \right\rvert > N^{-\tau} \right\} < \exp(-N^\sigma).
   $$
2. *(Rate of convergence)* *For all $N \ge 2$ and $E \in K$,*
   $$
   \lvert L_{\widetilde{H}, [a, a+N-1]}(E) - L_{\widetilde{H}}(E) \rvert \le C_0 \frac{(\log N)^{1/\sigma}}{N}.
   $$
3. *(Determinant LDT for all four endpoint parities)* *Let $f_{[a, b]}(y, E) := \det(\widetilde{H}_{[a, b]}(y) - E I)$. For every integer interval $[a, b]$ of length $N = b - a + 1 \ge N_0$ (of any endpoint parity), every $E \in K$, and every $\eta \in \mathbb{R}^2$ with $\lVert \eta \rVert_\infty \le \rho/2$,*
   $$
   \operatorname{mes}_2\left\{ y \in \mathbb{T}^2 : \left\lvert \frac{1}{N} \log \lvert f_{[a, b]}(y + i\eta, E) \rvert - L_{\widetilde{H}, [a, b]}(E; \eta) \right\rvert > N^{-\tau} \right\} < \exp(-N^\sigma).
   $$

*Proof.*
(1) Since $\lvert k \rvert_1 \le 2\lvert k \rvert_\infty$, $\omega \in \mathrm{DC}_t$ implies $\lVert k \cdot \omega \rVert_{\mathbb{T}} \ge (t/8) \lvert k \rvert_\infty^{-3}$ for all $k \in \mathbb{Z}^2 \setminus \{0\}$, matching the Diophantine conventions of Duarte--Klein (2019) and Goldstein--Schlag--Voda (2019) with $a = t/8$ and $b = 3$. Put $C_1 := \sup_{E \in K,\, \lVert \eta \rVert_\infty \le \rho} \max_{m \in \{0, 1\}} \log \lVert \widetilde{A}_m(y + i\eta, E) \rVert < \infty$. Because $\det \widetilde{M}_{[a, a+N-1]} = 1$, we have $0 \le u_N(z) := \frac{1}{N}\log\lVert \widetilde{M}_{[a, a+N-1]}(z + i\eta, E) \rVert \le C_1$ on the strip $\lvert \operatorname{Im} z \rvert_\infty < \rho/4$ (for $\lVert \eta \rVert_\infty \le 3\rho/4$, as the cosine potential is entire), and $u_N$ is separately subharmonic. Under the even shift $T(z) = z + \omega$, $\widetilde{M}_{[a, a+N-1]}(T^j z) = \widetilde{M}_{[a+N, a+N+2j-1]}(z) \widetilde{M}_{[a, a+N-1]}(z) \widetilde{M}_{[a, a+2j-1]}(z)^{-1}$, so $\lvert u_N(T^j z) - u_N(z) \rvert \le 4 C_1 j / N$ for all $j \ge 1$. Applying the quantitative Birkhoff ergodic theorem for separately subharmonic functions of Duarte and Klein (2019, Theorem 3.1, with its dimension-dependent exponent $a = a(2) > 0$) to $u_N$ over the Diophantine torus translation $T$ with averaging length $K = \lfloor N^{1/(1 + a(2))} \rfloor$ gives (1) immediately, uniformly in $E \in K$ and $\lVert \eta \rVert_\infty \le 3\rho/4$.

(2) By single-step perturbation it suffices to prove the bound for $\widetilde{M}_{[0, N-1]}$ with even $N$; abbreviate $L_m(E) := L_{\widetilde{H}, [0, m-1]}(E)$. Viewing the two-step $\mathrm{SL}(2, \mathbb{C})$ cocycle via $\mathbb{C}^2 \cong \mathbb{R}^4$ as an analytic $\mathrm{GL}(4, \mathbb{R})$ cocycle, Theorem 1.2 of Duarte and Klein (2019) implies that $E \mapsto L_{\widetilde{H}}(E)$ is continuous on $\mathbb{C}$. By subadditivity, the continuous functions $E \mapsto L_{2^r}(E)$ decrease monotonically to $L_{\widetilde{H}}(E)$, so by Dini's theorem $L_{2^r} \to L_{\widetilde{H}}$ uniformly on the compact set $K$, and hence (again by subadditivity) $L_m \to L_{\widetilde{H}}$ uniformly on $K$ along even $m$. We may therefore choose a single even $m_0$ (uniform over $E \in K$) so that $L_{2m}(E) \ge \gamma/2$ and $\lvert L_{2m}(E) - L_m(E) \rvert < \gamma/10$ for all even $m \ge m_0$ and all $E \in K$. For any even $m \ge m_0$ and integer $k \ge 2$ with $k \le \exp(\frac{1}{2} m^\sigma)$, split $\widetilde{M}_{[0, km - 1]}(y)$ into $k$ blocks $A_j(y) = \widetilde{M}_{[0, m-1]}(y + \frac{jm}{2}\omega)$. By (1) at lengths $m$ and $2m$, outside a set $\mathcal{B}$ of measure $\le 2k \exp(-m^\sigma) \le \exp(-c' m^\sigma)$ all $k$ blocks satisfy the hypotheses of the Avalanche Principle (Goldstein--Schlag--Voda 2019, Proposition 2.3; Duarte--Klein 2019, Proposition 4.1). Integrating the Avalanche Principle expansion over $\mathbb{T}^2 \setminus \mathcal{B}$, bounding the integral on $\mathcal{B}$ by $O(k m \operatorname{mes}_2(\mathcal{B}))$, and dividing by $k m$ yields
$$
L_{km}(E) + \frac{k - 2}{k} L_m(E) - \frac{2(k - 1)}{k} L_{2m}(E) = O\!\left(e^{-c'' m^\sigma}\right),
$$
or equivalently
$$
L_{km}(E) - \big(2 L_{2m}(E) - L_m(E)\big) = \frac{2}{k}\big(L_m(E) - L_{2m}(E)\big) + O\!\left(e^{-c'' m^\sigma}\right).
$$
Setting $k = 4$ and $d_r := L_{2^r m}(E) - L_{2^{r+1} m}(E) \ge 0$ gives $d_{r+1} = \frac{1}{2} d_r + \varepsilon_r$ with $\lvert \varepsilon_r \rvert \le C e^{-c''(2^r m)^\sigma}$. Summing over $r \ge 0$ yields $S - d_0 = \frac{1}{2} S + \sum_{r=0}^\infty \varepsilon_r$, where $S := L_m(E) - L_{\widetilde{H}}(E)$, so $L_{\widetilde{H}}(E) = 2 L_{2m}(E) - L_m(E) + O(e^{-c'' m^\sigma})$. Substituting back into the $k$-block identity gives $\lvert L_{km}(E) - L_{\widetilde{H}}(E) \rvert \le \frac{2}{k}\lvert L_m(E) - L_{2m}(E) \rvert + O(e^{-c'' m^\sigma})$. For any $N \ge 2 m_0$, choose an even $m \asymp (\log N)^{1/\sigma}$ with $e^{-c'' m^\sigma} \le N^{-1}$, write $N = k m + r_{\mathrm{rem}}$ ($0 \le r_{\mathrm{rem}} < m$), and note $\lvert N L_N - k m L_{km} \rvert \le C_1 m$; this gives $\lvert L_N(E) - L_{\widetilde{H}}(E) \rvert \le C_0 (\log N)^{1/\sigma} / N$.

(3) We first establish an exact lower bound on $\sup_{y \in \mathbb{T}^2} \lvert f_{[c, d]}(y + i\eta, E) \rvert$ valid for every finite integer interval $[c, d]$ of any parity, every $\eta \in \mathbb{R}^2$, and every $E \in \mathbb{C}$. Let $n_1$ (resp. $n_2$) be the number of even (resp. odd) integers in $[c, d]$. In the Leibniz expansion of $\det(\widetilde{H}_{[c, d]}(y) - E I)$, every off-diagonal entry is constant ($-1$), each even diagonal entry $-v_m(y) - E$ is a trigonometric polynomial of degree $1$ in $y_1$ (degree $0$ in $y_2$) with leading coefficients $-e^{\pm 2\pi i m \alpha_1}$, and each odd diagonal entry has degree $1$ in $y_2$ (degree $0$ in $y_1$) with leading coefficients $-e^{\pm 2\pi i m \alpha_2}$. Thus for any choice of signs $\sigma_1, \sigma_2 \in \{\pm 1\}$, only the identity permutation contributes to the extreme Fourier coefficient $c_{\sigma_1 n_1, \sigma_2 n_2}(E)$, which therefore has modulus exactly $1$. Choosing $\sigma_j = -\operatorname{sgn}(\eta_j)$ (with $+1$ if $\eta_j = 0$) gives
$$
\sup_{y \in \mathbb{T}^2} \lvert f_{[c, d]}(y + i\eta, E) \rvert \ge \left\lvert \int_{\mathbb{T}^2} f_{[c, d]}(y + i\eta, E)\, e^{-2\pi i(\sigma_1 n_1 y_1 + \sigma_2 n_2 y_2)}\, dy \right\rvert = e^{2\pi(n_1 \lvert \eta_1 \rvert + n_2 \lvert \eta_2 \rvert)} \ge 1.
$$
With this exact supremum bound in place of Lemma 2.5 and Lemma 2.6 of Goldstein and Schlag (2008), we follow Section 2 of Goldstein and Schlag (2008) verbatim using the even shift $T(y) = y + \omega$:
- Lemma 2.7 (`lem:basic2`) of Goldstein--Schlag (2008) follows immediately for every $[c, d]$ of any parity via their Cartan supremum lemma (Lemma 2.2), since $\sup_{\mathbb{T}^2} \lvert f_{[c, d]}(\cdot + i\eta, E) \rvert \le e^{-C_1 \ell^2}$ contradicts $\sup \ge 1$.
- For any $[a, b]$ of length $N$ and any shift $T^j y = y + j\omega$, the matrix identity $\widetilde{M}_{[a, b+2j]}(y) = \widetilde{M}_{[a, b]}(T^j y) \widetilde{M}_{[a, a+2j-1]}(y)$ and the entry identities $f_{[a, b]} = \widetilde{M}_{[a, b]} e_1 \wedge e_2$, $f_{[a, a+2j-2]} = e_1 \wedge \widetilde{M}_{[a, a+2j-1]} e_1$, and $+f_{[b+2, b+2j]} = e_2 \wedge \widetilde{M}_{[b+1, b+2j]} e_2$ hold identically for all four endpoint parities of $[a, b]$. Hence Lemma 2.8 (`lem:3small`) and Lemma 2.9 (`lem:meanlower`) of Goldstein--Schlag (2008) (using the separately-subharmonic Cartan and $L^2$ estimates of Duarte--Klein 2019, Lemmas 3.1 and 3.2, on $\mathbb{T}^2$) hold verbatim for $f_{[a, b]}(\cdot + i\eta, E)$, giving $\int_{\mathbb{T}^2} \frac{1}{N} \log \lvert f_{[a, b]}(y + i\eta, E) \rvert\, dy > L_{\widetilde{H}, [a, b]}(E; \eta) - N^{-\kappa}$.
- On the other hand, applying (1) on the slightly wider strip $\lVert \eta \rVert_\infty \le 3\rho/4$ and the subharmonic mean-value property exactly as in Goldstein--Schlag--Voda (2016/2024, Proposition 2.13) gives the uniform upper estimate $\sup_{y \in \mathbb{T}^2} \frac{1}{N} \log \lvert f_{[a, b]}(y + i\eta, E) \rvert \le \sup_{y \in \mathbb{T}^2} \frac{1}{N} \log \lVert \widetilde{M}_{[a, b]}(y + i\eta, E) \rVert < L_{\widetilde{H}, [a, b]}(E; \eta) + N^{-\kappa}$ for all $\lVert \eta \rVert_\infty \le \rho/2$.
- Writing $u(y) := \frac{1}{N}\log\lvert f_{[a, b]}(y + i\eta, E) \rvert$, we have $\langle u \rangle > L_{\widetilde{H}, [a, b]}(E; \eta) - N^{-\kappa}$ and $\sup_{\mathbb{T}^2} u < L_{\widetilde{H}, [a, b]}(E; \eta) + N^{-\kappa}$, so $\lVert u - \langle u \rangle \rVert_{L^1(\mathbb{T}^2)} \le 4 N^{-\kappa}$. By Markov's inequality, $\operatorname{mes}_2\{y \in \mathbb{T}^2 : \lvert u(y) - \langle u \rangle \rvert > 4 N^{-\kappa/(p+1)}\} \le N^{-\kappa p/(p+1)}$, and applying Lemma 3.3 (`splitting-ssh`) of Duarte and Klein (2019) directly to the separately subharmonic function $u$ yields (3). $\square$

### 6.2 Even-Shift Indexing in GSV (2019) Theorems D, E, B, and C

With Proposition 6.1 established for all four endpoint parities of $[a, b]$, all remaining tools of Goldstein--Schlag--Voda (2016/2024, Section 2) and Goldstein--Schlag--Voda (2019, Sections 2 and 4) follow verbatim, since Cramer's rule expresses every Green's function entry $G_{[a, b]}(y, E; j, k)$ in terms of $f_{[a, j-1]}$, $f_{[k+1, b]}$, and $f_{[a, b]}$ (all covered by Proposition 6.1(3)) and Lemma 2.13 / Lemma 2.14 / Lemma 2.15 of Goldstein--Schlag--Voda (2019) (`lem:Poissoncover`, `lem:Greencoverap0`, `lem:Greencoverap1`) allow arbitrary covering intervals $J_m \ni m$ with $\operatorname{dist}(m, \partial J_m) \ge \lvert J_m \rvert / 100$.

In Sections 5, 6, and 8 of Goldstein--Schlag--Voda (2019) (Theorems D, E, B, and C), the sole modification required for the 2-sublattice operator $\widetilde{H}(y)$ is restricting the translation centers $m$ to even integers $m = 2k$, where $\widetilde{H}_{2k + [a, b]}(y) = \widetilde{H}_{[a, b]}(y + k\omega)$ (Lemma 2.1(1)):
- Replace $\mathfrak{T}_s^{\mathrm{GSV}} = \{n\omega : 0 \le \lvert n \rvert \le 3 N_s / 2\}$ by
  $$
  \mathfrak{T}_s^{\mathrm{GSV}} := \left\{ k\omega \in \mathbb{T}^2 : k \in \mathbb{Z},\; \lvert 2k \rvert \le \frac{3 N_s}{2} \right\}.
  $$
- In every covering step (`lem:inductive1`, `prop:inductive4`, `prop:inductive8`, `prop:inductive4D`, `prop:inducopositD`), construct the good intervals $J_{2k} = 2k + [-N_s + n', N_s + n'']$ for even centers $2k$ outside the excluded set. For each odd site $m$ to be covered (for instance $3 N_s / 2 < \lvert m \rvert \le N_{s+1}$ in `lem:inductive1`/`prop:inductive4D`, or $\lvert m + 2k_1 \rvert > 3 N_s / 2$ in `prop:inductive8`/`prop:inducopositD`), assign $J_m := J_{2k(m)}$ where $2k(m) \in \{m - 1, m + 1\}$ is chosen as an adjacent even integer that remains strictly outside the excluded set and within $[-N_{s+1}, N_{s+1}]$ (specifically, for $3 N_s / 2 < \lvert m \rvert \le N_{s+1}$, take $2k(m) = m + 1$ when $0 < m < N_{s+1}$, $2k(m) = m - 1$ when $m = N_{s+1}$, and symmetrically for $m < 0$, so $3 N_s / 2 < \lvert 2k(m) \rvert \le N_{s+1}$ always holds—avoiding the boundary collision at $m = \pm(3 N_s / 2 + 1)$ when $4 \mid N_s$; in `prop:inductive8`/`prop:inducopositD`, step away from the resonant center $-2k_1$ so $\lvert 2k(m) + 2k_1 \rvert > 3 N_s / 2$). Because $\lvert m - 2k(m) \rvert \le 1$ and $\lvert n' \rvert, \lvert n'' \rvert < N_s^{1/2}$, every site $m$ satisfies $\operatorname{dist}(m, \partial J_m) \ge N_s - N_s^{1/2} - 1 \ge \lvert J_m \rvert / 100$ for large $N_s$. This shift by $1$ relative to Goldstein--Schlag--Voda (2019, `prop:localization`)'s stated $N_s - N_s^{1/2}$ leaves the proof of `prop:localization` intact, since `prop:localization` iterates down to distance $d \ge N_s / 4 \gg N_s^{1/2} + 1$.
- In the Diophantine separation estimates of `lem:inductive1`, `prop:inductive8`, `prop:inductive4D`, and `prop:inducopositD`, for any $k, k'$ with $0 < \lvert k - k' \rvert \le 3 N_{s+1}$, $\omega \in \mathrm{DC}_t$ gives $\lVert (k - k')\omega \rVert_{\mathbb{T}^2} \ge (t/8) (3 N_{s+1})^{-3} > \exp(-N_s^\mu)$ (and $> \exp(-N_s^{2\mathfrak{d}})$).
- All spectral-stability, analyticity, level-set Cartan (`prop:levelsetshifts`), and interval-overlapping arguments in Sections 4, 5, 6, and 8 of Goldstein--Schlag--Voda (2019) operate purely on the finite-volume eigenvalues and eigenfunctions and use no single-site translation.

Consequently, Goldstein--Schlag--Voda (2019, Theorem C) holds for $\widetilde{H}(y)$ with $\mathfrak{T}_s^{\mathrm{GSV}} = \{k\omega : \lvert 2k \rvert \le 3 N_s / 2\}$: for any $(\alpha_1, \alpha_2) \in \mathcal{E}$ with $\omega \in \mathrm{DC}_t$, there exists a threshold $N_{\mathrm{GSV}} = N_{\mathrm{GSV}}(t, \gamma)$ and small exponent $\mathfrak{d} \in (0, 1/100)$ such that if Conditions $(\underline{A})$--$(\underline{D})$ hold at some initial scale $N_0 \ge N_{\mathrm{GSV}}$ with $L_{\widetilde{H}}(E) > \gamma > 0$ on $(\underline{E}_0 - 2 r_0, \underline{E}_0 + 2 r_0)$ ($r_0 = \exp(-N_0^{\mathfrak{d}})$), then there exists $\underline{E} \in \mathbb{R}$ with $\lvert \underline{E} - \underline{E}_0 \rvert < \exp(-\gamma N_0 / 100)$, $S(\alpha_1, \alpha_2) \cap (-\infty, \underline{E}) = \emptyset$, and $[\underline{E}, \underline{E}_0 + \exp(-N_0^{20\mathfrak{d}})] \subset S(\alpha_1, \alpha_2)$.

### 6.3 Verification of Conditions $(\underline{A})$--$(\underline{D})$ at $N_0 = L_s$ and Proof of Theorem 1.1

*Proof of Theorem 1.1.*
The positive measure bound $\operatorname{mes}_2(\mathcal{E}) \ge 2.53905 \times 10^{-8} > 0$ is proved in Proposition 4.1(1). Fix any $(\alpha_1, \alpha_2) \in \mathcal{E}$ and let $t > 0$ be such that $\omega = (2\alpha_1, 2\alpha_2) \in \mathrm{DC}_t$. Set $\gamma := 0.50$. By Theorem 5.2, $\mathcal{I}(s)$ and $\mathcal{J}(s)$ hold for every $s \ge 3$ with $L_s \to \infty$, $\gamma_s \ge 0.22$, $\log M_s \le 0.05 L_s^{0.85}$, and $\nu_s \ge 23.5$.

Choose $s \ge 4$ sufficiently large so that $N_0 := L_s \ge N_{\mathrm{GSV}}(t, \gamma)$ and the explicit asymptotic inequalities below hold. Set $\underline{x}_0 := \overline{x} = (0, 1/2)$, $N_0' = N_0'' = N_0 = L_s$, $r_0 := \exp(-N_0^{\mathfrak{d}})$, and $\underline{\Pi}_0 := \{y \in \mathbb{R}^2 : \lvert y - \underline{x}_0 \rvert < r_0\}$.

1. **Positive Lyapunov exponent on $(\underline{E}_0 - 2 r_0, \underline{E}_0 + 2 r_0)$.** By Proposition 4.1(2) and Dirichlet monotonicity, $-\underline{E}_0 = \overline{E}_s \ge \overline{E}_0 \ge 3.486$. Choosing $s$ large enough that $2 r_0 < 0.036$, every $E \in (\underline{E}_0 - 2 r_0, \underline{E}_0 + 2 r_0)$ satisfies $\lvert E \rvert \ge 3.45$, so Proposition 2.2 gives $L_{\widetilde{H}}(E) = L(-E) \ge \frac{1}{2}\operatorname{arccosh}(3.45/2) > 0.50 = \gamma$.

2. **Condition $(\underline{A})$ (spectral separation on $\underline{\Pi}_0$).** By $\mathcal{I}_2(s)$ and Step (C) of Theorem 5.2, at $y = \underline{x}_0$ the spectral gap satisfies $\Delta_s \ge \delta_{s-1}/2 \ge 0.005 L_{s-1}^{-2.70} \ge c N_0^{-2}$. For any $y \in \underline{\Pi}_0$, $\lVert \widetilde{H}_{[-N_0, N_0]}(y) - \widetilde{H}_{[-N_0, N_0]}(\underline{x}_0) \rVert_{\mathrm{op}} \le 4\pi r_0$, so by Weyl's inequality every other eigenvalue satisfies
   $$
   E_j^{[-N_0, N_0]}(y) - \underline{E}^{[-N_0, N_0]}(y) \ge \Delta_s - 8\pi \exp(-N_0^{\mathfrak{d}}) \ge \exp(-N_0^{\mathfrak{d}})
   $$
   for sufficiently large $s$.

3. **Condition $(\underline{B})$ (eigenfunction decay on $\underline{\Pi}_0$).** For $y \in \underline{\Pi}_0$, we have $\lVert y - \overline{x} \rVert_\infty < r_0 < \epsilon_s$, so $k_0 = 0$ is the unique scale-$(s-1)$ resonance affecting $[-L_s, L_s]$, and $\overline{E}_{L_s}(y) \ge \overline{E}_s - 4\pi r_0 > E_{s-1}^{\mathrm{test}}$. As in Step 2 of Theorem 5.2, the wings $W_R = [r_{\mathrm{core}}(s-1) + 1, L_s]$ and $W_L = [-L_s, -r_{\mathrm{core}}(s-1) - 1]$ obey $G_{W_R}(E_{s-1}^{\mathrm{test}}), G_{W_L}(E_{s-1}^{\mathrm{test}}) \le 2 M_{s-1} e^{-\gamma_s \lvert j - k \rvert}$. Hence for every $n \in [-N_0, N_0]$ with $\lvert n \rvert \ge N_0 / 4$,
   $$
   \lvert \underline{\psi}^{[-N_0, N_0]}(y, n) \rvert \le 2 M_{s-1} e^{-\gamma_s(\lvert n \rvert - r_{\mathrm{core}}(s-1) - 1)} \le 2 \exp\!\big(0.05 L_{s-1}^{0.85} + 0.30(0.1 L_{s-1} + 2) - 0.22 \lvert n \rvert\big).
   $$
   Since $L_{s-1} \le N_0^{1/1.35} = o(N_0)$ and $\lvert n \rvert \ge N_0 / 4$, the $L_{s-1}$ terms are $o(\lvert n \rvert)$, so for large $s$ we obtain $\lvert \underline{\psi}^{[-N_0, N_0]}(y, n) \rvert \le \exp(-0.20 \lvert n \rvert) \le \exp(-\gamma \lvert n \rvert / 10)$ (as $\gamma / 10 = 0.05 < 0.20$).

4. **Condition $(\underline{C})$ (non-degenerate minimum at $\underline{x}_0$).** By Lemma 2.1(2) and $\mathcal{I}_2(s)$, $\nabla \underline{E}^{[-N_0, N_0]}(\underline{x}_0) = 0$ and $\mathfrak{H}(\underline{E}^{[-N_0, N_0]})(\underline{x}_0) = -\mathfrak{H}(\overline{E}_{L_s})(\overline{x}) \succeq \nu_s I_2 \succeq 23.5 I_2 \succeq \exp(-N_0^{\mathfrak{d}}) I_2$.

5. **Condition $(\underline{D})$ (shifted spectral gap for $\operatorname{dist}(h, \mathfrak{T}_0^{\mathrm{GSV}}) \ge \exp(-N_0^{2\mathfrak{d}})$).** Let $h \in \mathbb{R}^2$ satisfy $\operatorname{dist}(h, \mathfrak{T}_0^{\mathrm{GSV}}) \ge \exp(-N_0^{2\mathfrak{d}})$, where $\mathfrak{T}_0^{\mathrm{GSV}} = \{k\omega : \lvert 2k \rvert \le 3 L_s / 2\} \supset \mathfrak{T}_s$. We choose $n'(h) = n''(h) = 0$ and distinguish two cases:
   - *Subcase 1 ($\operatorname{dist}(h, \mathfrak{T}_s) \ge \epsilon_s$):* By $\mathcal{I}_1(s)$, $\sup\sigma(h_{[-L_s, L_s]}(\overline{x} + h)) < E_s^{\mathrm{test}} = \overline{E}_s - \delta_s$. Since $\delta_s \ge 0.01 L_s^{-3.65} > \exp(-N_0^{4\mathfrak{d}})$ for large $s$, we get $\operatorname{dist}(\sigma(\widetilde{H}_{[-N_0, N_0]}(\underline{x}_0 + h)), (-\infty, \underline{E}_s]) \ge \delta_s \ge \exp(-N_0^{4\mathfrak{d}})$.
   - *Subcase 2 ($\operatorname{dist}(h, \mathfrak{T}_s) < \epsilon_s$):* Then there exists $k_1 \in \mathbb{Z}$ with $\lvert 2k_1 \rvert \le 1.1 L_s \le 3 L_s / 2$ such that $u := h - k_1 \omega$ obeys $\lVert u \rVert_{\mathbb{T}^2} < \epsilon_s$. Because $k_1 \omega \in \mathfrak{T}_0^{\mathrm{GSV}}$, our hypothesis on $h$ implies
     $$
     \exp(-N_0^{2\mathfrak{d}}) \le \lVert u \rVert_{\mathbb{T}^2} < \epsilon_s < \epsilon_{s-1}.
     $$
     Put $k_0 := -k_1$, so $y := \overline{x} + h$ has $y + k_0 \omega = \overline{x} + u$. As verified in Step 2 of Theorem 5.2, any other scale-$(s-1)$ resonance $2r_1 \ne 2k_0$ affecting $[-L_s, L_s]$ would satisfy $1 \le \lvert r_1 - k_0 \rvert \le 1.05 L_s + 0.05 L_{s-1} \le m_{\max}(s-1)$, contradicting $\lVert (r_1 - k_0)\omega \rVert_{\mathbb{T}^2} > 2\epsilon_{s-1}$. Hence no scale-$(s-1)$ resonance other than possibly $2k_0$ affects $[-L_s, L_s]$. We split into two sub-branches:
     - *Subcase 2a ($L_s + (c_{\mathfrak{T}} - 1) L_{s-1} < \lvert 2k_0 \rvert \le 1.1 L_s$):* Every even center $2m$ of a scale-$(s-1)$ block $2m + [-L_{s-1}, L_{s-1}] \subset [-L_s, L_s]$ satisfies $\lvert 2m \rvert \le L_s - L_{s-1}$, hence $\lvert 2m - 2k_0 \rvert > c_{\mathfrak{T}} L_{s-1}$. Combined with uniqueness, no scale-$(s-1)$ resonance affects any block inside $[-L_s, L_s]$, so Lemma 3.2 and Remark 3.3 directly give $\sup\sigma(h_{[-L_s, L_s]}(y)) < E_{s-1}^{\mathrm{test}} = \overline{E}_{s-1} - \delta_{s-1} \le \overline{E}_s - \delta_{s-1} < \overline{E}_s - \exp(-N_0^{4\mathfrak{d}})$ for large $s$.
     - *Subcase 2b ($\lvert 2k_0 \rvert \le L_s + (c_{\mathfrak{T}} - 1) L_{s-1}$):* Because $s - 1 \ge 3 \ge 1$, the parity calculation in Step 2 of Theorem 5.2 guarantees that the core $C := [2k_0 - r_{\mathrm{core}}(s-1), 2k_0 + r_{\mathrm{core}}(s-1)] \cap [-L_s, L_s]$ and $J_0 := (2k_0 + [-L_{s-1}, L_{s-1}]) \cap [-L_s, L_s] \supset C$ are strictly non-empty, with complementary wings $W_L, W_R$ in $[-L_s, L_s]$. By $\mathcal{I}_2(s-1)$ and $\overline{E}_{s-1} \le \overline{E}_s$,
       $$
       \sup\sigma(h_{J_0}(y)) \le \overline{E}_{L_{s-1}}(\overline{x} + u) \le \overline{E}_{s-1} - \frac{23.5}{4} \exp(-2 N_0^{2\mathfrak{d}}) \le \overline{E}_s - 4 \exp(-N_0^{4\mathfrak{d}}) = E_* - 3 \delta_*,
       $$
       where $\delta_* := \exp(-N_0^{4\mathfrak{d}})$ and $E_* := \overline{E}_s - \delta_*$ (using $2 N_0^{2\mathfrak{d}} < N_0^{4\mathfrak{d}}$ for large $N_0$). On $W_L, W_R$, since $E_* > E_{s-1}^{\mathrm{test}}$, we have $G_{W_L}(E_*), G_{W_R}(E_*) \le 2 M_{s-1} e^{-\gamma_s \lvert j - k \rvert}$, and the gluing contraction parameter of Lemma 3.4 is
       $$
       \kappa_* \le \frac{4 M_{s-1} e^{-\gamma_s d_{\mathrm{col}}(s-1)}}{3 \delta_*} \le \frac{4}{3} \exp\!\Big(0.05 L_{s-1}^{0.85} + N_0^{4\mathfrak{d}} - 0.22(0.9 L_{s-1} - 1)\Big).
       $$
       Since $N_0 = L_s \le 1.0001 L_{s-1}^{1.35}$ and $\mathfrak{d} < 1/100$, we have $N_0^{4\mathfrak{d}} \le 2 L_{s-1}^{5.4\mathfrak{d}} = o(L_{s-1})$, so $\kappa_* < 1/4$ for large $s$. By Lemma 3.4, $\sup\sigma(h_{[-L_s, L_s]}(y)) < E_* = \overline{E}_s - \exp(-N_0^{4\mathfrak{d}})$, i.e. $\operatorname{dist}(\sigma(\widetilde{H}_{[-N_0, N_0]}(\underline{x}_0 + h)), (-\infty, \underline{E}_s]) \ge \exp(-N_0^{4\mathfrak{d}})$.

All hypotheses of the 2-sublattice extension of Goldstein--Schlag--Voda (2019, Theorem C) are therefore satisfied at $N_0 = L_s$. Consequently, with $\underline{E} = \inf S(\alpha_1, \alpha_2) = -\overline{E}$ and $\varepsilon := \underline{E}_0 + \exp(-N_0^{20\mathfrak{d}}) - \underline{E} > \frac{1}{2}\exp(-N_0^{20\mathfrak{d}}) > 0$ (since $\lvert \underline{E} - \underline{E}_0 \rvert < \exp(-\gamma N_0 / 100) \ll \exp(-N_0^{20\mathfrak{d}})$), we obtain $[\underline{E}, \underline{E} + \varepsilon] \subset S(\alpha_1, \alpha_2)$. By chiral symmetry $S(\alpha_1, \alpha_2) = -S(\alpha_1, \alpha_2)$ (Lemma 2.1(4)), $[\overline{E} - \varepsilon, \overline{E}] \subset S(\alpha_1, \alpha_2)$ as well, with $\overline{E} = -\underline{E} \ge -\underline{E}_0 - \exp(-\gamma N_0 / 100) > 3.486$. $\square$

---

## 7. Relation to Earlier Work

- **Osterloh, Baig, Santos, Zoller, and Lewenstein (2005)** (*Phys. Rev. Lett.* **95**, 010403) introduced the two-flux alternating-column Hofstadter model and derived the 1D two-sublattice generalized Harper equation $h_\nu$.
- **Goldstein and Schlag (2008)** (*Geom. Funct. Anal.* **18**, 755--869) developed the multi-frequency determinant large-deviation machinery (Section 2) from which we adapt `lem:basic2`, `lem:3small`, and `lem:meanlower`, replacing their single-site shift lemma `lem:basic1`/`lem:ergod` by our exact top-Fourier-mode bound $\sup_{\mathbb{T}^2} \lvert f_{[c, d]}(\cdot + i\eta, E) \rvert \ge 1$.
- **Duarte and Klein (2019)** (*J. Eur. Math. Soc.* **21**, 2051--2106) proved the quantitative Birkhoff ergodic theorem (Theorem 3.1) and the deviation-boosting lemma (Lemma 3.3) for separately subharmonic functions over $\mathrm{DC}_t$ translations, which supply our matrix LDT on complex strips and the final boost of the determinant LDT.
- **Goldstein, Schlag, and Voda (2016/2024)** (*Vietnam J. Math.* **52**, 915--966) and **Goldstein, Schlag, and Voda (2019)** (*Invent. Math.* **217**, 603--701) established the non-perturbative multi-frequency localization tools and the finite-scale edge-interval criterion (Theorem C) for single-frequency-shift analytic potentials $V(x + n\omega)$ at large coupling.
- **New contributions in this proof:** (i) an explicit certified positive-measure box $\mathcal{E} \subset Q \subset [0, 1]^2$ at fixed unit coupling ($2\cos$, outside the large-coupling regime of GSV 2019 Theorem A); (ii) a self-contained deterministic M-matrix edge multiscale induction from $L_{\mathrm{bulk}} = 20$ through $L_0 = 100 \to L_1 = 2000 \to L_2 = 28602 \to L_3 = 1037852 \to \infty$ (with exact quadratic Rayleigh-quotient shift, variational Hessian certification, and Cauchy--Taylor concavity transfer) that bridges computable finite scales to arbitrary $t$-dependent large-scale thresholds $N_{\mathrm{GSV}}(t, \gamma)$; (iii) the self-contained single-phase-complexification Herman lower bound $L(E) \ge \frac{1}{2}\operatorname{arccosh}(\lvert E \rvert / 2)$ for the two-sublattice chain; and (iv) the exact 2-sublattice verification of GSV (2019) Theorem C via the top-Fourier-mode determinant bound and even-shift indexing.

---

## References

1. P. Duarte and S. Klein, *Large deviations for quasiperiodic cocycles*, J. Eur. Math. Soc. **21** (2019), no. 7, 2051--2106 (`arXiv:1603.06851`).
2. M. Goldstein and W. Schlag, *Fine properties of the integrated density of states and a quantitative separation property of the Dirichlet eigenvalues*, Geom. Funct. Anal. **18** (2008), no. 3, 755--869 (`arXiv:math-ph/0501005`).
3. M. Goldstein, W. Schlag, and M. Voda, *On localization and the spectrum of multi-frequency quasi-periodic operators*, Vietnam J. Math. **52** (2024), 915--966 (`arXiv:1610.00380`).
4. M. Goldstein, W. Schlag, and M. Voda, *On the spectrum of multi-frequency quasiperiodic Schrödinger operators with large coupling*, Invent. Math. **217** (2019), 603--701 (`arXiv:1708.09711`).
5. K. Osterloh, M. Baig, L. Santos, P. Zoller, and M. Lewenstein, *Cold atoms in non-Abelian gauge potentials: from the Hofstadter "moth" to lattice gauge theory*, Phys. Rev. Lett. **95** (2005), 010403 (`arXiv:cond-mat/0502251`).
