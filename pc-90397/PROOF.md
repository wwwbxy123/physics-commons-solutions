# Global Optimality of the Single-Turn Crack History in PC-90397

## 0. Problem statement and main result

Fix log-radial coordinate $x \in (0, 3)$ and angular coordinate $y \in \mathbb{R} / (2\pi\mathbb{Z})$. Let $\mathcal{A}$ denote the set of all real Lipschitz functions $p : [0, 3] \to \mathbb{R}$ satisfying
$$
p(x) = 0 \quad \text{for all } x \in [0, 1], \qquad p(3) = 0, \qquad |p'(x)| \le 1 \quad \text{for a.e. } x \in [0, 3].
$$
For $p \in \mathcal{A}$ and $0 < \delta < 1$, let $C_\delta(p)$ be the minimum of
$$
\iint_{(0, 3) \times (\mathbb{R}/2\pi\mathbb{Z})} |\nabla u|^2\,dx\,dy
$$
over real-valued $u \in H^1((0, 3) \times (\mathbb{R}/2\pi\mathbb{Z}))$ with trace $u = 1$ at $x = 0$, trace $u = 0$ at $x = 3$, and trace $u = 0$ along the crack graph $\{(x, p(x) \bmod 2\pi) : \delta \le x \le 3\}$. Define
$$
E_\delta(p) := \frac{1}{2 C_\delta(p)}, \qquad G_\delta(p) := e^{-\delta} \partial_\delta E_\delta(p), \qquad B(p) := \lim_{\delta \downarrow 0} \log(1/\delta)\left(1 - \frac{G_\delta(p)}{G_\delta(0)}\right).
$$
Let $P \in \mathcal{A}$ be the single-turn tent history defined by $P(x) := 0$ on $[0, 1]$ and $P(x) := \min(x - 1, 3 - x)$ on $[1, 3]$.

**Theorem 0.1 (Main theorem).** *For every $p \in \mathcal{A}$, the derivative $G_\delta(p)$ exists for all $\delta \in (0, 1)$ and the limits $D(p) := \lim_{\delta \downarrow 0}(C_\delta(p) - C_\delta(0))$ and $B(p)$ exist and satisfy $B(p) = \frac{\pi}{2} D(p)$. Furthermore, with $d := 1 - |p(2)| \in [0, 1]$:*
1. *(Reference value)* $0.0908092928 < D(P) < 0.0908092930$ *(and $0.1426429037 < B(P) < 0.1426429038$)*.
2. *(Effective local bound)* *For every $p \in \mathcal{A}$ with $0 < d \le 1/64$,*
   $$
   D(P) - D(p) \ge c_* d^{4/3} > 0, \qquad c_* = 0.0001463575.
   $$
3. *(Global exclusion)* *For every $p \in \mathcal{A}$ with $1/64 \le d \le 1$,*
   $$
   D(p) < 0.09080000 < D(P).
   $$

*Consequently, $B(p) \le B(P)$ for every admissible history $p \in \mathcal{A}$, with equality if and only if $p = P$ or $p = -P$.*

*Proof of the uniqueness and reflection reduction from (1)–(3).* Angular reflection $(x, y) \mapsto (x, -y)$ leaves the Dirichlet integral and boundary values at $x = 0, 3$ invariant and maps the graph of $p$ to that of $-p$, so $C_\delta(-p) = C_\delta(p)$, $D(-p) = D(p)$, and $B(-p) = B(p)$. Replacing $p$ by $-p$ if needed, assume $p(2) \ge 0$. Set $k := P - p$. Since $p(1) = P(1) = 0$, $p(3) = P(3) = 0$, $P' = 1$ on $(1, 2)$, $P' = -1$ on $(2, 3)$, and $|p'| \le 1$ a.e., the Lipschitz function $k$ satisfies
$$
k(1) = k(3) = 0, \qquad 0 \le k' \le 2 \text{ a.e. on } (1, 2), \qquad -2 \le k' \le 0 \text{ a.e. on } (2, 3). \tag{0.1}
$$
In particular, $k$ is nondecreasing on $[1, 2]$ and nonincreasing on $[2, 3]$, so $0 \le k(x) \le k(2) = 1 - p(2) = d \le 1$ for all $x \in [1, 3]$. If $d = 0$, then $k \equiv 0$, i.e., $p = P$ (so $p = \pm P$ before reflection). If $d \in (0, 1/64]$, then (2) gives $D(p) < D(P)$. If $d \in [1/64, 1]$, then (1) and (3) give $D(p) < D(P)$. Since $B = \frac{\pi}{2} D$, this yields $B(p) \le B(P)$ with equality if and only if $p \in \{P, -P\}$. $\square$

### Overview of the proof and relation to prior work

Part (1) and the reduction $B = \frac{\pi}{2} D$ are re-proved here in self-contained form (originally obtained in the problem proposal `#3419` and the partial solutions `#3573`, `#3654`). Part (3) is also proved here in self-contained form via the Dirichlet-to-Neumann (DtN) upper-bound functional and 261-leaf exact rational partition introduced in `#4213`, independently re-verified in `verify.py` using `python-flint` ball arithmetic.

The main obstacle left open by `#3654` (which proved local optimality on an unspecified neighborhood $0 < d < d_0$ by two compactness arguments) and `#4213` (which excluded $1/64 \le d \le 1$) is to certify an explicit neighborhood $d_0 \ge 1/64$ covering all admissible histories with arbitrarily many oscillations. Part (2) resolves this without any compactness argument by introducing three quantitative estimates valid uniformly for every polygonal history $q$ with $P - \delta \le q \le P$ ($\delta \in [0, 1/64]$):

- **Upper-apex log-harmonic Caccioppoli bound (Lemma 2.3):** encloses $\mu_q^U$ near $(2, 2\pi + 1)$ using the outer Schwarz–Christoffel (SC) comparison potential $u_{\mathrm{out}}$ on $\Omega_{\mathrm{out}}$ (height $2\pi + 1/64$, shifted down by $1/64$).
- **Rotated-rectangle harmonic-measure lower bound (Lemma 2.4):** applies Green's second identity to the explicit harmonic measure $\phi$ of a $45^\circ$-rotated rectangle resting on $y = P(x) - \delta_* \le q(x)$ together with Cauchy–Schwarz and the inner SC comparison potential $u_{\mathrm{in}}$ on $\Omega_{\mathrm{in}}$ (height $2\pi - 1/64$), yielding both explicit $r^{1/3}$ small-scale lower bounds on $\mu_q^L$ (with a 2-term sector barrier) and explicit macroscopic lower bounds up to $r = 1$.
- **Explicit harmonic-measure majorant and L-notched Cauchy–Rellich bounds (Lemma 2.2 and Section 4.4–4.5):** constructs a 22-step harmonic-measure majorant $W$ on $\Omega_P$ satisfying $u_P - u_q \le W$ on $\Omega_q \cap \Omega_P$, hence $0 \le g := u_{\mathrm{out}} - u_q \le W + (u_{\mathrm{out}} - u_P)$. Pointwise Poisson gradient bounds (with odd Schwarz reflection across $\{x = 3\}$ and $(0, 1) \times \{2\pi\}$), a Hopf boundary-derivative subtraction on $[1/2, 1) \times \{2\pi\}$, and log-harmonic Caccioppoli notch budgets yield explicit upper bounds on $\mu_q^U([2, 3])$, $\mu_q^U([7/5, 2])$, and $\mu_q^U([1, 2])$ that bridge all macroscopic scales $r \in [1/20, 1]$ with positive margin $\sigma_q \ge 3/10000$.

---

## 1. Tip reduction, finite functional, and DtN representation

Note that every $p \in \mathcal{A}$ satisfies $|p(x)| \le P(x) \le 1 < \pi$, so $y = p(x)$ is embedded in the cylinder $Q := (0, 3) \times (\mathbb{R}/2\pi\mathbb{Z})$ without self-intersection. Denote the cut cylinder by $Q_{p,\delta} := Q \setminus \{(x, p(x) \bmod 2\pi) : \delta \le x \le 3\}$ and the fully cut-open strip by
$$
\Omega_p := \{(x, y) \in \mathbb{R}^2 : 0 < x < 3,\; p(x) < y < H + p(x)\}, \qquad H := 2\pi.
$$
We also write $\Gamma_p^L := \{(x, p(x)) : x \in [0, 3]\}$ and $\Gamma_p^U := \{(x, H + p(x)) : x \in [0, 3]\}$ (and $\Gamma_p^L(I), \Gamma_p^U(I)$ for their restrictions over $x \in I$).

For each $p \in \mathcal{A}$ and $\delta \in (0, 1)$, the admissible set for $C_\delta(p)$ is a nonempty closed affine subspace of $H^1(Q)$ (nonempty because $(1 - x/\delta)_+$ belongs to it). By the direct method and strict convexity (with Poincaré's inequality on the zero-trace variation space), there is a unique minimizer $u_{p,\delta}$. Truncation $\max(0, \min(1, u_{p,\delta}))$ preserves the traces and cannot increase the Dirichlet integral, so $0 \le u_{p,\delta} \le 1$ a.e. Moreover $u_{p,\delta}$ is harmonic on $Q_{p,\delta}$, hence smooth there, with $0 < u_{p,\delta} < 1$ by the strong maximum principle.

**Lemma 1.1 (Lindelöf maximum principle).** *Let $U \subset \mathbb{R}^2$ be a bounded domain, $F \subset \partial U$ a finite set, and $h$ a bounded harmonic function on $U$ such that $\limsup_{z \to \zeta} h(z) \le 0$ for every $\zeta \in \partial U \setminus F$. Then $h \le 0$ on $U$.*

*Proof.* Choose $M > 0$ with $h \le M$ on $U$ and $R > \operatorname{diam}(U)$. For every $\varepsilon > 0$, the function $h_\varepsilon(z) := h(z) - \varepsilon \sum_{\zeta \in F} \log(R / |z - \zeta|)$ is harmonic on $U$ and satisfies $\limsup_{z \to \zeta} h_\varepsilon(z) \le 0$ for all $\zeta \in \partial U$ (including $\zeta \in F$, where $h_\varepsilon \to -\infty$). By the classical maximum principle, $h_\varepsilon \le 0$ on $U$. Letting $\varepsilon \downarrow 0$ gives $h \le 0$. $\square$

**Lemma 1.2 (Universal tip derivative and reduction to $D$).** *For every $p \in \mathcal{A}$, $\delta \mapsto C_\delta(p)$ is differentiable on $(0, 1)$ and satisfies $\delta \partial_\delta C_\delta(p) = -4/\pi + O(\delta)$ as $\delta \downarrow 0$, uniformly in $p \in \mathcal{A}$. Consequently $C_\delta(p) = \frac{4}{\pi}\log(1/\delta) + c(p) + O(\delta)$ for a finite constant $c(p)$, $D(p) = \lim_{\delta \downarrow 0}(C_\delta(p) - C_\delta(0)) = c(p) - c(0)$ exists, and $B(p) = \frac{\pi}{2} D(p)$.*

*Proof.* Fix $p \in \mathcal{A}$ and unwrap the half-disk $\{X = (\rho\cos\phi, \rho\sin\phi) : 0 < \rho < 1/2,\; |\phi| < \pi/2\}$ near $(0, 0)$ in $Q$. For $0 < \delta < 1/16$, since $p = 0$ on $[0, 1]$, the slit inside this half-disk is $\{(\rho, 0) : \delta \le \rho < 1/2\}$, splitting $\{\delta < \rho < 1/2\}$ into two sectors $S_\pm$ with $0 < \pm\phi < \pi/2$. Compare $u := u_{p,\delta}$ with $u_*(\rho, \phi) := 2|\phi|/\pi$. On $S_+$, $w := u - u_*$ is harmonic, satisfies $|w| \le 1$, and vanishes continuously on $\phi = 0$ and $\phi = \pi/2$ (away from the four corners, since $u$ is continuous up to smooth Dirichlet arcs). In coordinates $(\xi, \phi)$ with $\xi = \log(\rho/\delta) \in (0, L)$, $L := \log(1/(2\delta))$, $w$ is harmonic on $(0, L) \times (0, \pi/2)$ with zero horizontal traces and $|w| \le 1$, so by separation of variables and Lemma 1.1 (validating the Fourier sine series on $(0, L) \times (0, \pi/2)$ via dominated boundary values on the two ends $\xi = 0, L$, obtained by integrating against $\sin(2j\phi)$ on $[\eta, L - \eta]$ and letting $\eta \downarrow 0$),
$$
w(\rho, \phi) = \sum_{j=1}^\infty \left(a_j \frac{\sinh(2j(L - \xi))}{\sinh(2jL)} + b_j \frac{\sinh(2j\xi)}{\sinh(2jL)}\right)\sin(2j\phi),
$$
with $|a_j|, |b_j| \le 4/\pi$. For $\delta < 1/16$, $e^{-4jL} = (2\delta)^{4j} \le 1/2$, so $\sinh(2j(L - \xi))/\sinh(2jL) \le 2 e^{-2j\xi} = 2(\delta/\rho)^{2j}$ and $\sinh(2j\xi)/\sinh(2jL) \le 2 e^{-2j(L-\xi)} = 2(2\rho)^{2j}$. On the annulus $\sqrt{\delta} \le \rho \le 2\sqrt{\delta}$ (for $\delta < 1/64$, so $\delta/\rho \le \sqrt{\delta} < 1/8$ and $2\rho \le 4\sqrt{\delta} < 1/2$), termwise differentiation in $\xi$ and $\phi$ yields $|\partial_\xi w| + |\partial_\phi w| \le C_1 \delta$ for an absolute constant $C_1$, hence $|\nabla(u - u_*)| \le C_1 \delta / \rho$ on both $S_+$ and $S_-$.

To differentiate $C_\delta(p)$ at a fixed $\delta \in (0, 1/64)$, choose a smooth radial cutoff $\chi : [0, \infty) \to [0, 1]$ with $\chi(\rho) = 1$ for $\rho \le \sqrt{\delta}$, $\chi(\rho) = 0$ for $\rho \ge 2\sqrt{\delta}$, and $|\chi'(\rho)| \le 2/\sqrt{\delta}$. Let $\Phi_t$ be the flow of $V(X) := \chi(|X|) X$ for small $|t|$. Because $V$ vanishes outside $\rho \le 2\sqrt{\delta} < 1$, is tangent to the bore $\{x = 0\}$ and to the straight slit $\{y = 0, x \ge \delta\}$, and satisfies $\Phi_t(\delta, 0) = (\delta e^t, 0)$, pullback $v \mapsto v \circ \Phi_t^{-1}$ is a bijection between the admissible trace spaces for $\delta$ and $\delta e^t$ with transformed energy $\int_Q \nabla v^T M_t \nabla v\,dX$, where $M_t := (\det D\Phi_t) (D\Phi_t)^{-1} (D\Phi_t)^{-T}$. Here $t \mapsto M_t$ is $C^1$ into $L^\infty(Q; \mathbb{R}^{2\times 2})$ with $M_0 = I$ and $M_t'(0) = (\operatorname{div} V) I - DV - DV^T$, and uniformly coercive for small $|t|$. Writing $v_t := u_{p, \delta e^t} \circ \Phi_t$, subtracting the Euler–Lagrange equations for $v_t$ and $v_0 = u_{p,\delta}$ and testing with $v_t - v_0$ gives $\|\nabla(v_t - v_0)\|_{L^2} = O(|t|)$. By stationarity of $v_0$,
$$
\delta \partial_\delta C_\delta(p) = \left.\frac{d}{dt}\right|_{t=0} C_{\delta e^t}(p) = \int_Q \nabla u^T M_0' \nabla u\,dX = \int_Q \bigl((\operatorname{div} V)|\nabla u|^2 - 2\nabla u^T (DV) \nabla u\bigr)\,dX.
$$
For $V(X) = \chi(\rho) X$, $\operatorname{div} V = 2\chi + \rho\chi'$ and $DV = \chi I + \rho\chi' e_\rho \otimes e_\rho$, so the integrand is $\rho\chi'(\rho)(|\nabla u|^2 - 2 u_\rho^2)$ supported in $\sqrt{\delta} \le \rho \le 2\sqrt{\delta}$. For arbitrary $\delta \in (0, 1)$, replacing $\sqrt{\delta}, 2\sqrt{\delta}$ by $\delta + (1 - \delta)/3$ and $\delta + 2(1 - \delta)/3$ yields differentiability on all of $(0, 1)$ by the same formula. For $u_* = 2|\phi|/\pi$, we have $u_{*,\rho} = 0$ and $|\nabla u_*|^2 = 4/(\pi^2 \rho^2)$, giving
$$
\int_{\sqrt{\delta}}^{2\sqrt{\delta}} \int_{-\pi/2}^{\pi/2} \rho\chi'(\rho)\,\frac{4}{\pi^2\rho^2}\,\rho\,d\phi\,d\rho = \frac{4}{\pi}\bigl(\chi(2\sqrt{\delta}) - \chi(\sqrt{\delta})\bigr) = -\frac{4}{\pi}.
$$
Since $|\nabla u| + |\nabla u_*| \le C_2/\rho$ and $|\nabla(u - u_*)| \le C_1 \delta/\rho$ on the support of $\chi'$, the remainder is bounded in magnitude by $C_3 \int_{\sqrt{\delta}}^{2\sqrt{\delta}} \rho^2 \frac{2}{\sqrt{\delta}} \frac{\delta}{\rho^2}\,d\rho = 2 C_3 \delta$ with $C_3$ independent of $p$ and $\delta$.

Integrating $\partial_\delta C_\delta(p) = -\frac{4}{\pi\delta} + O(1)$ over $[\delta, \delta_1]$ ($\delta_1 = 1/128$) shows that $C_\delta(p) - \frac{4}{\pi}\log(1/\delta)$ has a finite limit $c(p)$ as $\delta \downarrow 0$ with $C_\delta(p) = \frac{4}{\pi}\log(1/\delta) + c(p) + O(\delta)$ uniformly in $p$. Hence $D(p) = \lim_{\delta \downarrow 0}(C_\delta(p) - C_\delta(0)) = c(p) - c(0)$. Finally, $G_\delta(p) = -e^{-\delta} \partial_\delta C_\delta(p) / (2 C_\delta(p)^2) > 0$, so
$$
\frac{G_\delta(p)}{G_\delta(0)} = \frac{\delta \partial_\delta C_\delta(p)}{\delta \partial_\delta C_\delta(0)}\left(\frac{C_\delta(0)}{C_\delta(p)}\right)^2 = (1 + O(\delta))\left(1 - \frac{D(p) + O(\delta)}{\frac{4}{\pi}\log(1/\delta) + c(p) + O(\delta)}\right)^2 = 1 - \frac{\pi D(p)}{2\log(1/\delta)} + O\bigl((\log(1/\delta))^{-2}\bigr).
$$
Multiplying $1 - G_\delta(p)/G_\delta(0)$ by $\log(1/\delta)$ and sending $\delta \downarrow 0$ yields $B(p) = \frac{\pi}{2} D(p)$. $\square$

**Lemma 1.3 (Sheared finite formula, limiting potential, and continuity).** *Set $S := (0, 3) \times (0, H)$ and $T := (1, 3) \times (0, H)$. Let $U$ be the unique bounded harmonic function on $S$ with trace $1$ on $\{0\} \times (0, H)$ and $0$ on the other three sides, namely*
$$
U(x, y) = \sum_{j \ge 1,\; j\text{ odd}} \frac{4}{\pi j}\,\frac{\sinh(a_j(3 - x))}{\sinh(3 a_j)}\sin(a_j y), \qquad a_j := \frac{j}{2}. \tag{1.1}
$$
*For any $p \in \mathcal{A}$ with $v := p'$, set $A_v := \begin{pmatrix} 1 & -v \\ -v & 1 + v^2 \end{pmatrix}$. Then*
$$
D(p) = \min_{w \in H_0^1(S)} \left[\iint_S |\nabla w|^2\,dx\,dy + \iint_T \nabla(U + w)^T (A_v - I) \nabla(U + w)\,dx\,dy\right]. \tag{1.2}
$$
*The functional has a unique minimizer $w_p \in H_0^1(S)$. Writing $u_p(x, y + p(x)) := (U + w_p)(x, y)$ defines the unique bounded harmonic function on $\Omega_p$ with $u_p \in [0, 1]$, continuous boundary value $1$ on $\{0\} \times (0, H)$, and continuous boundary value $0$ on $\partial\Omega_p \setminus (\{0\} \times [0, H])$. If $p_n \in \mathcal{A}$ satisfies $p_n' \to p'$ a.e. on $[0, 3]$, then $D(p_n) \to D(p)$.*

*Proof.* The volume-preserving bi-Lipschitz shear $\Psi_p(x, y) := (x, y + p(x))$ maps $S$ onto $\Omega_p$, equals the identity on $(0, 1) \times (0, H)$ and at $x = 3$, and transforms $\iint |\nabla \tilde u|^2$ into $\iint \nabla u^T A_v \nabla u$ for $u = \tilde u \circ \Psi_p$, since $\det A_v = 1$ and $\operatorname{tr} A_v = 2 + v^2 \le 3$ (so $A_v$ has eigenvalues in $[1/3, 3]$). Let $U_\delta := u_{0, \delta}|_S$ and let $V_\delta \subset H^1(S)$ be the closed subspace of functions vanishing at $x = 0$, $x = 3$, and on $[\delta, 3] \times \{0, H\}$, with matching traces $w(x, 0) = w(x, H)$ for $x \in (0, \delta)$. Writing $u_{p,\delta} \circ \Psi_p = U_\delta + w$ with $w \in V_\delta$ and using the stationarity $\iint_S \nabla U_\delta \cdot \nabla w = 0$ and the fact that $A_v = I$ for $x < 1$, we obtain
$$
C_\delta(p) - C_\delta(0) = \min_{w \in V_\delta} \mathcal{J}_{p,\delta}(w), \qquad \mathcal{J}_{p,\delta}(w) := \iint_S |\nabla w|^2 + \iint_T \nabla(U_\delta + w)^T (A_v - I) \nabla(U_\delta + w).
$$
Notice $\mathcal{J}_{p,\delta}(w) = \iint_{x < 1} |\nabla w|^2 + \iint_T (\nabla w^T A_v \nabla w + 2 \nabla U_\delta^T (A_v - I) \nabla w + \nabla U_\delta^T (A_v - I) \nabla U_\delta)$. As $\delta \downarrow 0$, the functions $U_\delta$ are harmonic on $S$ with $0 \le U_\delta \le 1$; by interior compactness, odd reflection across $\{0\} \times (0, H)$ (after subtracting $1$), $(0, 3) \times \{0, H\}$, and $\{3\} \times (0, H)$, double odd reflection at the right corners $(3, 0), (3, H)$, and Lemma 1.1 at the two left corners $(0, 0), (0, H)$, $U_\delta$ converges to $U$ locally uniformly on $\overline{S} \setminus \{(0, 0), (0, H)\}$, and $\nabla U_\delta \to \nabla U$ uniformly on $\overline{T}$ (in particular $\nabla U \in L^\infty(T)$). For $\delta_1 < \delta_2$ we have $H_0^1(S) \subset V_{\delta_1} \subset V_{\delta_2}$. Since $A_v \ge \frac{1}{3} I$ and $\|\nabla U_\delta\|_{L^2(T)}$ is uniformly bounded, the minimizers $w_\delta \in V_\delta$ of $\mathcal{J}_{p,\delta}$ are uniformly bounded in $H^1(S)$ by Poincaré's inequality (as $w_\delta = 0$ at $x = 3$). Every weak subsequential limit $w_*$ lies in $\bigcap_{\delta > 0} V_\delta = H_0^1(S)$. By weak lower semicontinuity of the coercive quadratic form and strong $L^2(T)$ convergence $\nabla U_\delta \to \nabla U$, $\liminf_{\delta \downarrow 0} \mathcal{J}_{p,\delta}(w_\delta) \ge \mathcal{J}_p(w_*)$, where $\mathcal{J}_p$ is the bracketed functional in (1.2). Conversely, testing with any fixed $w \in H_0^1(S) \subset V_\delta$ gives $\limsup_{\delta \downarrow 0} \mathcal{J}_{p,\delta}(w_\delta) \le \mathcal{J}_p(w)$. This proves (1.2) and shows $w_\delta \rightharpoonup w_p$ (the unique minimizer of $\mathcal{J}_p$, by strict convexity).

Pushing forward, $u_{p,\delta} = (U_\delta + w_\delta) \circ \Psi_p^{-1} \to u_p$ weakly in $H^1_{\mathrm{loc}}(\Omega_p)$ and boundedly in $[0, 1]$. Hence $u_p$ is harmonic on $\Omega_p$ with $0 \le u_p \le 1$. Because $w_p \in H_0^1(S)$ has zero trace on $\partial S$, $u_p - 1$ has zero trace on $\{0\} \times (\varepsilon, H - \varepsilon)$ (where $w_p$ is harmonic and vanishes on the boundary, hence extends smoothly across the side by odd reflection), and $u_p$ has zero trace on $\partial\Omega_p \setminus (\{0\} \times [0, H])$, which satisfies a uniform exterior cone condition of angle $\pi/2$ (since $|p'| \le 1$); thus $u_p$ attains its boundary values continuously away from $(0, 0)$ and $(0, H)$. Uniqueness follows from Lemma 1.1 with $F = \{(0, 0), (0, H)\}$.

For continuity, let $p_n' \to p'$ a.e. with $|p_n'| \le 1$, and write $A_n := A_{p_n'}$, $A := A_{p'}$. Subtracting the Euler–Lagrange equations for $w_n := w_{p_n}$ and $w := w_p$ against $w_n - w$ gives
$$
\iint_{x < 1} |\nabla(w_n - w)|^2 + \iint_T \nabla(w_n - w)^T A_n \nabla(w_n - w) = \iint_T \nabla(U + w)^T (A - A_n) \nabla(w_n - w).
$$
Since $A_n \ge \frac{1}{3} I$, $\|A_n - A\|_{L^\infty} \le 4$, $A_n \to A$ a.e., and $\nabla(U + w) \in L^2(T)$, dominated convergence implies $\|\nabla(w_n - w)\|_{L^2(S)} \to 0$, and then $\mathcal{J}_{p_n}(w_n) \to \mathcal{J}_p(w)$ again by dominated convergence. $\square$

**Lemma 1.4 (Comparison on nested domains).** *Let $\Omega_1 \subset \Omega_2$ be two bounded Lipschitz domains contained in $\{x > 0\}$, each bounded on the left by a vertical segment of $\{x = 0\}$, and let $u_i$ be the bounded harmonic function on $\Omega_i$ ($0 \le u_i \le 1$) attaining value $1$ continuously on the open left boundary segment and $0$ continuously on the remainder of $\partial\Omega_i$ except the two left endpoints. Then $u_1 \le u_2$ on $\Omega_1$.*

*Proof.* Apply Lemma 1.1 to $u_1 - u_2$ on $\Omega_1$ with $F$ consisting of the two left corner points of $\Omega_1$ (and of $\Omega_2$ if they lie on $\partial\Omega_1$). At every other boundary point of $\Omega_1$, either $x = 0$ (so $u_1 = 1 = u_2$) or $u_1 = 0 \le u_2$. $\square$

**Lemma 1.5 (DtN variational formula and domain shrinkage).** *Let $\Omega_p^+ := \Omega_p \cap \{1 < x < 3\}$, and let $\mathcal{V}(\Omega_p^+)$ be the space of $u \in H^1(\Omega_p^+)$ with zero trace on $\partial\Omega_p^+ \setminus (\{1\} \times (0, H))$ and finite boundary norm $\sum_{k=1}^\infty d_k f_k(u)^2 < \infty$, where $f_k(u) := \frac{1}{\pi}\int_0^H u(1, y)\sin(a_k y)\,dy$, $a_k = k/2$, $d_k := a_k \coth(a_k)$, and*
$$
\ell_k := \begin{cases} \dfrac{2}{\pi\sinh(a_k)}, & k \text{ odd}, \\[4pt] 0, & k \text{ even}, \end{cases} \qquad C_* := \sum_{k \ge 1,\; k\text{ odd}} \frac{8}{\pi k}\bigl(\coth(a_k) - \coth(3 a_k)\bigr). \tag{1.3}
$$
*Then for every $p \in \mathcal{A}$,*
$$
D(p) = \min_{u \in \mathcal{V}(\Omega_p^+)} \mathcal{E}_p(u), \qquad \mathcal{E}_p(u) := C_* + \pi \sum_{k=1}^\infty \bigl(d_k f_k(u)^2 - 2\ell_k f_k(u)\bigr) + \iint_{\Omega_p^+} |\nabla u|^2\,dx\,dy. \tag{1.4}
$$
*In particular, if $\Omega_{\mathrm{sub}}^+ \subset \Omega_p^+$ is an open Lipschitz subdomain whose left boundary is $\{1\} \times (0, H)$, and $u \in H^1(\Omega_{\mathrm{sub}}^+)$ vanishes on $\partial\Omega_{\mathrm{sub}}^+ \setminus (\{1\} \times (0, H))$ with $u(1, \cdot) \in H_0^1(0, H)$, then extending $u$ by zero to $\Omega_p^+$ gives $u \in \mathcal{V}(\Omega_p^+)$ and $D(p) \le \mathcal{E}_p(u)$.*

*Proof.* Split (1.2) into $S_- := (0, 1) \times (0, H)$ and $T = (1, 3) \times (0, H)$. For $w \in H_0^1(S)$, set $\tilde u := (U + w)|_T$ and let $f_k$ be the sine coefficients of $\tilde u(1, y) = \sum_{k \ge 1} f_k \sin(a_k y)$ on $(0, H)$. From (1.1), $U(x, y) = \sum_{k \ge 1} \alpha_k \frac{\sinh(a_k(3 - x))}{\sinh(3 a_k)}\sin(a_k y)$ with $\alpha_k = 4/(\pi k)$ for odd $k$ and $0$ for even $k$. Write $U_k := \alpha_k \frac{\sinh(2 a_k)}{\sinh(3 a_k)}$ and $U_k' := -a_k \alpha_k \frac{\cosh(2 a_k)}{\sinh(3 a_k)}$; since $U_k$ decays like $e^{-a_k}$, $\sum d_k U_k^2 < \infty$, so $\sum d_k (f_k - U_k)^2 < \infty \iff \sum d_k f_k^2 < \infty$ (the exact trace condition for $H_0^1(S_-)$ matching at $x = 1$). Minimizing $\iint_{S_-} |\nabla w|^2$ over $w \in H^1(S_-)$ with trace $0$ on $x = 0, y = 0, y = H$ and $w(1, y) = \sum_k (f_k - U_k)\sin(a_k y)$ gives the harmonic extension $\sum_k (f_k - U_k)\frac{\sinh(a_k x)}{\sinh(a_k)}\sin(a_k y)$, of energy $\pi \sum_{k \ge 1} d_k (f_k - U_k)^2$.

On $T$, since $\Delta U = 0$ and $\tilde u = U + w$ with $w = 0$ on $x = 3$ and $y = 0, H$, integration by parts gives
$$
\iint_T \bigl(|\nabla w|^2 + \nabla \tilde u^T (A_v - I)\nabla \tilde u\bigr) = \iint_T \nabla \tilde u^T A_v \nabla \tilde u - \iint_T \bigl(2 \nabla U \cdot \nabla w + |\nabla U|^2\bigr),
$$
and $-\iint_T (2\nabla U \cdot \nabla w + |\nabla U|^2) = \int_0^H (2 w(1, y) + U(1, y)) U_x(1, y)\,dy = \pi \sum_{k \ge 1} (2(f_k - U_k) U_k' + U_k U_k')$. For each $k \ge 1$, the elementary hyperbolic identities
$$
d_k U_k - U_k' = a_k \alpha_k \frac{\cosh(a_k)\sinh(2 a_k) + \sinh(a_k)\cosh(2 a_k)}{\sinh(a_k)\sinh(3 a_k)} = \frac{a_k \alpha_k}{\sinh(a_k)} = \ell_k,
$$
$$
d_k U_k^2 - U_k U_k' = U_k (d_k U_k - U_k') = a_k \alpha_k^2 \frac{\sinh(2 a_k)}{\sinh(a_k)\sinh(3 a_k)} = a_k \alpha_k^2 \bigl(\coth(a_k) - \coth(3 a_k)\bigr)
$$
(using $2 a_k = 3 a_k - a_k$ and $\pi a_k \alpha_k^2 = 8/(\pi k)$ for odd $k$) simplify $d_k(f_k - U_k)^2 + 2(f_k - U_k) U_k' + U_k U_k'$ to $d_k f_k^2 - 2\ell_k f_k + (d_k U_k^2 - U_k U_k')$. Summing over $k$ (all series converge absolutely) and pushing $\tilde u$ forward via $\Psi_p$ yields (1.4). The shrinkage bound follows because zero extension of $u$ belongs to $H^1(\Omega_p^+)$ without changing the trace at $x = 1$ or the Dirichlet integral, and $u(1, \cdot) \in H_0^1(0, H)$ implies $\sum k^2 f_k^2 < \infty$, hence $\sum d_k f_k^2 < \infty$. $\square$

---

## 2. Shape derivative, Rellich identities, Caccioppoli, and flux bounds

Throughout Sections 2 and 4, call a history $q \in \mathcal{A}$ *polygonal* if $q$ is piecewise affine on $[1, 3]$ with finitely many corners. For polygonal $q$, $\Omega_q$ is a Lipschitz polygon whose corner angles on $x \in [1, 3]$ all satisfy $\theta \in [\pi/4, 7\pi/4]$ (in fact, since $|q'| \le 1$, every interior corner along $\Gamma_q^L([1, 3])$ and $\Gamma_q^U([1, 3])$ has angle $\theta \in [\pi/2, 3\pi/2]$, and the two corners at $x = 3$ have angle $\theta \in [\pi/4, 3\pi/4]$). At every such zero-Dirichlet corner of interior angle $\theta \le 3\pi/2$, standard wedge separation (and odd reflection across the two flat rays, identical to Lemma 1.2) yields $u_q = O(r^{\pi/\theta}) = O(r^{2/3})$ and $|\nabla u_q| = O(r^{\pi/\theta - 1}) = O(r^{-1/3})$ near the vertex, while $u_q$ extends smoothly across the interior of every edge. In particular, $|\partial_n u_q|^2$ is integrable along $\Gamma_q^L([1, 3])$ and $\Gamma_q^U([1, 3])$, so we may define the finite nonnegative Borel measures on $[1, 3]$ (absolutely continuous with respect to Lebesgue measure) and their signed difference:
$$
d\mu_q^L(x) := |\partial_n u_q(x, q(x))|^2\,dx, \qquad d\mu_q^U(x) := |\partial_n u_q(x, H + q(x))|^2\,dx, \qquad \sigma_q := \mu_q^L - \mu_q^U. \tag{2.1}
$$

**Lemma 2.1 (Shape derivative and layer-cake representation).** *Let $p \in \mathcal{A}$ be polygonal with $p(2) \ge 0$, set $k := P - p$, $d := k(2) > 0$, and $q_t := P - t k$ for $t \in [0, 1]$. For each $s \in [0, d)$, let $I_s^- := (2 - r_-(s), 2]$ and $I_s^+ := [2, 2 + r_+(s))$ where $r_-(s) := 2 - \sup\{x \in [1, 2] : k(x) \le s\}$ and $r_+(s) := \inf\{x \in [2, 3] : k(x) \le s\} - 2$. Then $r_\pm(s) \in [(d - s)/2, 1]$ for all $s \in [0, d)$, and*
$$
D(P) - D(p) = \int_0^1 \int_1^3 k(x)\,d\sigma_{q_t}(x)\,dt = \int_0^1 \int_0^d \bigl(\sigma_{q_t}(I_s^-) + \sigma_{q_t}(I_s^+)\bigr)\,ds\,dt. \tag{2.2}
$$

*Proof.* Note $q_t \in \mathcal{A}$ is polygonal for every $t \in [0, 1]$ (by convexity of $\mathcal{A}$). From (1.2), writing $v_t := q_t' = P' - t k'$ and $w_t := w_{q_t} \in H_0^1(S)$, we have $D(q_t) = \iint_S |\nabla w_t|^2 + \iint_T \nabla(U + w_t)^T (A_{v_t} - I)\nabla(U + w_t)$. The map $t \mapsto A_{v_t}$ is smooth into $L^\infty(T)$ with uniform coercivity $A_{v_t} \ge \frac{1}{3} I$, so subtracting the Euler–Lagrange equations for $w_{t + h}$ and $w_t$ shows $\|\nabla(w_{t+h} - w_t)\|_{L^2(S)} = O(|h|)$ and $t \mapsto \nabla w_t$ is continuous into $L^2(S)$. Thus $t \mapsto D(q_t)$ is $C^1$ on $[0, 1]$ with derivative
$$
\frac{d}{dt} D(q_t) = \iint_T \nabla(U + w_t)^T \left(\frac{d}{dt} A_{v_t}\right) \nabla(U + w_t)\,dx\,dy, \qquad \frac{d}{dt} A_{v_t} = k' \begin{pmatrix} 0 & 1 \\ 1 & -2 v_t \end{pmatrix}.
$$
Let $u := u_{q_t} = (U + w_t) \circ \Psi_{q_t}^{-1}$ on $\Omega_{q_t}$. Since $\partial_x(u \circ \Psi_{q_t}) = u_x + v_t u_y$ and $\partial_y(u \circ \Psi_{q_t}) = u_y$, a direct algebraic check gives
$$
\begin{pmatrix} u_x + v_t u_y & u_y \end{pmatrix} \begin{pmatrix} 0 & k' \\ k' & -2 v_t k' \end{pmatrix} \begin{pmatrix} u_x + v_t u_y \\ u_y \end{pmatrix} = 2 k'(x) u_x u_y.
$$
With the vertical velocity field $V(x, y) := (0, -k(x))$ (so $\operatorname{div} V = 0$ and $\partial_x V_2 = -k'$), define the stress-flux vector
$$
\mathcal{F}(u; V) := V |\nabla u|^2 - 2 (V \cdot \nabla u)\nabla u = \bigl(2 k(x) u_x u_y,\; -k(x)(u_x^2 - u_y^2)\bigr).
$$
On any open rectangle-like piece where $u$ is harmonic and $k$ is smooth (away from vertices), $\operatorname{div} \mathcal{F}(u; V) = 2 k'(x) u_x u_y$ identically. Partition $\Omega_{q_t} \cap \{1 < x < 3\}$ along the finitely many vertical lines through the breakpoints of $q_t$ and $k$, and excise $\varepsilon$-disks around the finitely many vertices on $\partial\Omega_{q_t} \cap \{1 \le x \le 3\}$. Applying the divergence theorem on each smooth piece:
- Internal vertical cuts cancel because $k$ and $\nabla u$ are continuous across them.
- The outer vertical cuts $x = 1$ and $x = 3$ vanish because $k(1) = k(3) = 0$.
- Each excised $\varepsilon$-arc contributes $O(\varepsilon \cdot (\varepsilon^{-1/3})^2) = O(\varepsilon^{1/3}) \to 0$.
- On $\Gamma_{q_t}^L$, the outward unit normal is $\nu = (q_t', -1)/\sqrt{1 + (q_t')^2}$, arclength is $ds = \sqrt{1 + (q_t')^2}\,dx$, and since $u = 0$ there, $\nabla u = (\partial_\nu u)\nu$, so $\mathcal{F} \cdot \nu = -(V \cdot \nu)|\partial_\nu u|^2 = -(k(x)/\sqrt{1 + (q_t')^2})|\partial_\nu u|^2$, giving $\int_{\Gamma_{q_t}^L} \mathcal{F} \cdot \nu\,ds = -\int_1^3 k(x)\,d\mu_{q_t}^L(x)$.
- On $\Gamma_{q_t}^U$, $\nu = (-q_t', 1)/\sqrt{1 + (q_t')^2}$, so $-(V \cdot \nu) = +k(x)/\sqrt{1 + (q_t')^2}$, giving $+\int_1^3 k(x)\,d\mu_{q_t}^U(x)$.

Thus $\frac{d}{dt} D(q_t) = -\int_1^3 k(x)\,d\sigma_{q_t}(x)$, and integrating over $t \in [0, 1]$ yields the first equality in (2.2). By (0.1), for every $s \in [0, d)$, $\{x \in [1, 3] : k(x) > s\} = I_s^- \cup I_s^+$ with $I_s^- \cap I_s^+ = \{2\}$ (of $\sigma_{q_t}$-measure zero), and $2$-Lipschitz continuity of $k$ gives $d - s = k(2) - k(2 \pm r_\pm(s)) \le 2 r_\pm(s)$, so $r_\pm(s) \in [(d - s)/2, 1]$. Since $\mu_{q_t}^L([1, 3])$ and $\mu_{q_t}^U([1, 3])$ are finite for each fixed $t \in [0, 1]$, Fubini–Tonelli gives $\int_1^3 k\,d\sigma_{q_t} = \int_0^d (\sigma_{q_t}(I_s^-) + \sigma_{q_t}(I_s^+))\,ds$, yielding the second equality in (2.2). $\square$

**Lemma 2.2 (Localized Rellich identity and L-notched contour bound).** *Let $u$ be harmonic on $\Omega_q$ (for polygonal $q \in \mathcal{A}$), vanishing on $\partial\Omega_q \setminus \{x = 0\}$. For any Lipschitz domain $D \subset \Omega_q$ separated from $\{x = 0\}$ and any Lipschitz function $\psi : \overline{D} \to [0, 1]$, let $J := \bigl(-2\psi u_x u_y,\; \psi(u_x^2 - u_y^2)\bigr)$ and $f := 2\partial_z u = u_x - i u_y$. Then*
$$
\int_{\partial D} J \cdot \nu\,ds = \iint_D \bigl(\psi_y (u_x^2 - u_y^2) - 2\psi_x u_x u_y\bigr)\,dx\,dy, \tag{2.3}
$$
*with $|\psi_y (u_x^2 - u_y^2) - 2\psi_x u_x u_y| \le |\nabla \psi|\,|\nabla u|^2$ a.e. In particular:*
1. *(Radial upper-lip bound)* *For any $z_* \in \Gamma_P^U$ and $0 < R < R_1$ such that $\overline{B(z_*, R_1)}$ is disjoint from $\{x = 0\}$ and $\Gamma_q^L$,*
   $$
   \mu_q^U\bigl(\{x \in [0, 3] : (x, H + q(x)) \in B(z_*, R)\}\bigr) \le \frac{1}{R \log(R_1 / R)} \iint_{\Omega_q \cap B(z_*, R_1)} |\nabla u_q|^2\,dx\,dy. \tag{2.4}
   $$
2. *(L-notched rectangular upper-lip bound)* *Extending $\mu_q^U$ from (2.1) by the same formula to $(0, 3]$, suppose $0 < a < b \le 3$, $\eta_L, \eta_R \ge 0$, $1 < y_0 < \min_{[a, b]}(H + q)$, and $y_{1,L}, y_{1,R} \in (y_0, H + 1)$ are such that the segments $[a - \eta_L, a] \times \{y_{1,L}\}$ and $[b, b + \eta_R] \times \{y_{1,R}\}$ lie strictly inside $\Omega_q$ (whenever $\eta_L > 0$, resp. $\eta_R > 0$; if $\eta_L = 0$ then no left notch is added, and we require $a < 1$ so the vertical segment $\{a\} \times [y_0, H]$ meets the flat lip at $(a, H)$; if $\eta_R = 0$ we require $b = 3$ so the right wall is $\{3\} \times [y_0, H]$). Set $Q_L := \Omega_q \cap ((a - \eta_L, a) \times (y_{1,L}, \infty))$ and $Q_R := \Omega_q \cap ((b, b + \eta_R) \times (y_{1,R}, \infty))$. Then, with $y_{\mathrm{top},L} := y_{1,L}$ (or $H$ if $\eta_L = 0$) and $y_{\mathrm{top},R} := y_{1,R}$ (or $H$ if $\eta_R = 0$),*
   $$
   \begin{aligned}
   \mu_q^U([a, b]) &\le \int_a^b (u_{q,y}^2 - u_{q,x}^2)\big|_{y = y_0}\,dx + \int_{y_0}^{y_{\mathrm{top},L}} 2 u_{q,x} u_{q,y}\big|_{x = a}\,dy - \int_{y_0}^{y_{\mathrm{top},R}} 2 u_{q,x} u_{q,y}\big|_{x = b}\,dy \\
   &\quad + \mathbf{1}_{\eta_L > 0}\!\left(\int_{a - \eta_L}^a |f_q(x, y_{1,L})|^2\,dx + \frac{1}{\eta_L}\iint_{Q_L} |\nabla u_q|^2\,dx\,dy\right) \\
   &\quad + \mathbf{1}_{\eta_R > 0}\!\left(\int_b^{b + \eta_R} |f_q(x, y_{1,R})|^2\,dx + \frac{1}{\eta_R}\iint_{Q_R} |\nabla u_q|^2\,dx\,dy\right),
   \end{aligned} \tag{2.5}
   $$
   *where the $x = b$ integral vanishes identically when $b = 3$. Moreover, for $u_P$ on $\Omega_P \cap ((a, b) \times (y_0, \infty))$ (taking $\psi \equiv 1$ with no notches),*
   $$
   \mu_P^U([a, b]) = \int_a^b (u_{P,y}^2 - u_{P,x}^2)\big|_{y = y_0}\,dx + \int_{y_0}^{H + P(a)} 2 u_{P,x} u_{P,y}\big|_{x = a}\,dy - \int_{y_0}^{H + P(b)} 2 u_{P,x} u_{P,y}\big|_{x = b}\,dy. \tag{2.6}
   $$

*Proof.* On $D$, Rademacher's theorem gives $\nabla \psi \in L^\infty(D)$, and $\operatorname{div} J = \psi_y(u_x^2 - u_y^2) - 2\psi_x u_x u_y$ because $\Delta u = 0$. Excising $\varepsilon$-balls around any corner points of $\partial D$ lying on $\partial\Omega_q$ (each contributing $O(\varepsilon^{1/3}) \to 0$ as in Lemma 2.1, since $|\nabla u| = O(r^{-1/3})$ and $\psi$ is bounded) and approximating $\psi$ by smooth cutoffs yields (2.3). By Cauchy–Schwarz, $|\psi_y(u_x^2 - u_y^2) - 2\psi_x u_x u_y| \le |\nabla\psi|\sqrt{(u_x^2 - u_y^2)^2 + 4 u_x^2 u_y^2} = |\nabla\psi|\,|\nabla u|^2$.

For (1), take $D = \Omega_q \cap B(z_*, R_1)$ and $\psi(z) := \min\bigl(1, \frac{\log(R_1 / |z - z_*|)}{\log(R_1 / R)}\bigr)$. On $\partial B(z_*, R_1)$, $\psi = 0$; on $\{x = 3\}$ (if met), $u_q = 0 \implies u_{q,y} = 0 \implies J \cdot (1, 0) = 0$; on $\Gamma_q^U$, $J \cdot \nu\,ds = -\psi\,d\mu_q^U$ (reversing the sign of $V$ from Lemma 2.1). Since $\nabla\psi = 0$ on $B(z_*, R)$ and $|\nabla\psi(z)| = \frac{1}{|z - z_*|\log(R_1/R)} \le \frac{1}{R \log(R_1/R)}$ on $B(z_*, R_1) \setminus B(z_*, R)$, (2.3) gives (2.4).

For (2), take $D = (\Omega_q \cap ((a, b) \times (y_0, \infty))) \cup Q_L \cup Q_R$ and define the continuous piecewise-affine function $\psi$ to be $1$ on $x \in [a, b]$, $(x - (a - \eta_L))/\eta_L$ on $Q_L$, and $(b + \eta_R - x)/\eta_R$ on $Q_R$. On $\Gamma_q^U$, $\psi \ge 0$ and $\psi = 1$ over $[a, b]$, so $-\int_{\Gamma_q^U \cap \partial D} J \cdot \nu\,ds \ge \mu_q^U([a, b])$. On the vertical boundary segments $x = a - \eta_L$ (when $\eta_L > 0$) and $x = b + \eta_R$ (when $\eta_R > 0$), $\psi = 0$; on $x = 3$, $u_{q,y} = 0$. On the bottom edge $y = y_0$, $\nu = (0, -1)$ gives $J \cdot \nu = u_{q,y}^2 - u_{q,x}^2$; on the left vertical edge $x = a$, $\nu = (-1, 0)$ gives $J \cdot \nu = +2 u_{q,x} u_{q,y}$; on the right vertical edge $x = b$, $\nu = (1, 0)$ gives $J \cdot \nu = -2 u_{q,x} u_{q,y}$. On each shelf $y = y_{1,L}$ or $y = y_{1,R}$, $0 \le \psi \le 1$ and $|u_{q,y}^2 - u_{q,x}^2| \le |\nabla u_q|^2 = |f_q|^2$. Finally, $\nabla\psi$ vanishes outside $Q_L \cup Q_R$ and equals $(1/\eta_L, 0)$ on $Q_L$ and $(-1/\eta_R, 0)$ on $Q_R$. Applying (2.3) yields (2.5); taking $q = P$ with $\eta_L = \eta_R = 0$ and $\psi \equiv 1$ yields (2.6). $\square$

Note that when subtracting (2.6) from (2.5), on any interior contour segment $\gamma$ with $|f_q - f_P| \le \delta_g$, the identity $f_q^2 = (u_{q,x}^2 - u_{q,y}^2) - 2 i u_{q,x} u_{q,y}$ gives
$$
\max\bigl(|(u_{q,y}^2 - u_{q,x}^2) - (u_{P,y}^2 - u_{P,x}^2)|,\; |2 u_{q,x} u_{q,y} - 2 u_{P,x} u_{P,y}|\bigr) \le |f_q^2 - f_P^2| \le \delta_g (2|f_P| + \delta_g). \tag{2.7}
$$

**Lemma 2.3 (Log-harmonic Caccioppoli inequality).** *Let $q \in \mathcal{A}$ be polygonal with $P - d_0 \le q \le P$ ($d_0 = 1/64$), and let $u_{\mathrm{out}}$ be the potential of Lemma 1.4 on the outer polygon $\Omega_{\mathrm{out}} := \{0 < x < 3,\; P(x) - d_0 < y < H + P(x)\}$ (with $P = 0$ on $[0, 1]$). For any $z_* \in \mathbb{R}^2$ and $0 < R_1 < R_2$ such that $\overline{B(z_*, R_2)}$ is disjoint from $\{x = 0\}$,*
$$
\iint_{\Omega_q \cap B(z_*, R_1)} |\nabla u_q|^2\,dx\,dy \le \frac{1}{2\log(R_2 / R_1)} \int_{\{\phi \in [0, 2\pi) : z_* + R_2 e^{i\phi} \in \Omega_{\mathrm{out}}\}} u_{\mathrm{out}}(z_* + R_2 e^{i\phi})^2\,d\phi. \tag{2.8}
$$
*In particular, taking $z_* = z_5 := (2, H + 1)$ and $R_U = 2/5$:*
- *(a) For any $0 < R < R_2 < \sqrt{2}$, with $I_U(R_2) := \int_{-3\pi/4}^{-\pi/4} u_{\mathrm{out}}(z_5 + R_2 e^{i\phi})^2\,d\phi$,*
  $$
  \mu_q^U\bigl(\{x : (x, H + q(x)) \in B(z_5, R)\}\bigr) \le \frac{2 I_U(R_2)}{R (\log(R_2 / R))^2}. \tag{2.9}
  $$
- *(b) If $u_{\mathrm{out}}(z_5 + R_U e^{i(-3\pi/4 + \phi)}) \le A_0 R_U^2 \sin(2\phi)$ for all $\phi \in [0, \pi/2]$, then for all $0 < R \le e^{-1/4} R_U$,*
  $$
  \iint_{\Omega_q \cap B(z_5, R)} |\nabla u_q|^2\,dx\,dy \le \frac{\pi e}{2} A_0^2 R^4, \tag{2.10}
  $$
  *and for all $0 < R \le e^{-1/2} R_U$,*
  $$
  \mu_q^U\bigl(\{x : (x, H + q(x)) \in B(z_5, R)\}\bigr) \le C_U R^3, \qquad C_U := 2\pi e^2 A_0^2. \tag{2.11}
  $$

*Proof.* Define the radial Lipschitz cutoff $\eta(\rho) := 1$ for $\rho \le R_1$, $\eta(\rho) := \frac{\log(R_2 / \rho)}{\log(R_2 / R_1)}$ for $R_1 \le \rho \le R_2$, and $\eta(\rho) := 0$ for $\rho \ge R_2$, where $\rho = |z - z_*|$. Set $D_2 := \Omega_q \cap B(z_*, R_2)$. Since $u_q \in H^1(D_2)$ vanishes on $\partial\Omega_q \cap B(z_*, R_2)$ (as $B(z_*, R_2)$ misses $\{x = 0\}$) and $\eta = 0$ on $\partial B(z_*, R_2)$, we have $\eta u_q \in H_0^1(D_2)$. Testing $\Delta u_q = 0$ against $\eta u_q$ gives
$$
\iint_{D_2} \eta |\nabla u_q|^2 = -\frac{1}{2} \iint_{A} \nabla \eta \cdot \nabla(u_q^2), \qquad A := \Omega_q \cap \{R_1 < \rho < R_2\}.
$$
Because $\eta$ is smooth and harmonic on $\{R_1 < \rho < R_2\}$, $\nabla\eta \cdot \nabla(u_q^2) = \operatorname{div}(u_q^2 \nabla\eta)$ on $A$. Integrating by parts on $A$ (note $u_q = 0$ on $\partial\Omega_q \cap \overline{A}$ and $u_q$ is continuous and bounded, so excised $\varepsilon$-balls around boundary vertices vanish) and using $\rho \eta'(\rho) = -1/\log(R_2 / R_1)$ gives
$$
-\frac{1}{2} \iint_A \nabla\eta \cdot \nabla(u_q^2) = \frac{1}{2\log(R_2 / R_1)}\left(\int_{\rho = R_2} u_q^2\,d\phi - \int_{\rho = R_1} u_q^2\,d\phi\right) \le \frac{1}{2\log(R_2 / R_1)} \int_{\rho = R_2} u_q^2\,d\phi.
$$
Since $\Omega_q \subset \Omega_{\mathrm{out}}$, Lemma 1.4 gives $0 \le u_q \le u_{\mathrm{out}}$ on $\Omega_q$, yielding (2.8). For $z_* = z_5$ and $R_2 < \sqrt{2}$, $B(z_5, R_2) \cap \Omega_{\mathrm{out}}$ is the downward right-angle sector $\phi \in (-3\pi/4, -\pi/4)$. Choosing $R_1 = \sqrt{R R_2}$ in (2.4) and (2.8) gives $\log(R_1/R)\log(R_2/R_1) = \frac{1}{4}(\log(R_2/R))^2$, proving (2.9). Under the hypothesis of (b), the harmonic function $A_0 \rho^2 \sin(2\phi)$ vanishes on the two bounding rays $\phi = 0, \pi/2$ and majorizes $u_{\mathrm{out}}$ on $\rho = R_U$, so by the maximum principle $u_{\mathrm{out}} \le A_0 \rho^2 \sin(2\phi)$ on the whole sector $\rho \le R_U$; hence $I_U(R_2) \le \frac{\pi}{4} A_0^2 R_2^4$ for all $0 < R_2 \le R_U$. Taking $R_2 = e^{1/4} R$ in (2.8) gives (2.10), and taking $R_2 = e^{1/2} R$ in (2.9) gives (2.11). $\square$

**Lemma 2.4 (Rotated-rectangle harmonic-measure lower bound).** *Let $\Omega_{\mathrm{in}} := \{0 < x < 3,\; P(x) < y < H - d_0 + P(x)\}$ with potential $u_{\mathrm{in}}$, and let $q \in \mathcal{A}$ be polygonal with $P - \min(d_0, \delta_*) \le q \le P$ on $[1, 3]$ for some $\delta_* > 0$. Fix a sign $\sigma \in \{+1, -1\}$ (right: $\sigma = +1$, left: $\sigma = -1$), a radius $r \in (\delta_* / 2, 1]$ (in particular $\delta_* < 2$), and a height $h_t > 0$ satisfying $u_1 + h_t < \sqrt{2}$ if $\sigma = +1$ or $u_1 + h_t < 2\sqrt{2}$ if $\sigma = -1$, where $u_0 := \delta_* / \sqrt{2}$ and $u_1 := \sqrt{2}\,r$, together with $1 + h_t / \sqrt{2} < H - d_0$. Define the rotated coordinates*
$$
x(u, v) := 2 + \sigma \frac{u + v}{\sqrt{2}}, \qquad y(u, v) := 1 + \frac{v - u}{\sqrt{2}},
$$
*and the open rectangle $\mathcal{R} := (u_0, u_1) \times (-u_0, h_t)$ of width $L := u_1 - u_0 > 0$ and height $H_R := h_t + u_0$. Set $I := [2, 2 + r]$ if $\sigma = +1$ and $I := [2 - r, 2]$ if $\sigma = -1$. Then for*
$$
K_{\mathrm{top}}^{\mathrm{rect}}(s_u) := \frac{4}{L}\sum_{m \ge 1,\; m\text{ odd}} \frac{\sin(m\pi s_u / L)}{\sinh(m\pi H_R / L)}, \qquad K_{\mathrm{side}}^{\mathrm{rect}}(s_v) := \frac{4}{L}\sum_{m \ge 1,\; m\text{ odd}} \frac{\sinh(m\pi(H_R - s_v)/L)}{\sinh(m\pi H_R / L)}, \tag{2.12}
$$
*we have*
$$
\mu_q^L(I) \ge \frac{F^2}{2 r}, \quad F := \int_{u_0}^{u_1} u_{\mathrm{in}}(x(u, h_t), y(u, h_t)) K_{\mathrm{top}}^{\mathrm{rect}}(u - u_0)\,du + \int_0^{h_t} \sum_{u \in \{u_0, u_1\}} u_{\mathrm{in}}(x(u, v), y(u, v)) K_{\mathrm{side}}^{\mathrm{rect}}(v + u_0)\,dv. \tag{2.13}
$$
*Moreover, for all $s_v \in (0, H_R]$ and $s_u \in (0, L)$, writing $\alpha := \pi H_R / L$ and $q_\alpha := e^{-\alpha}$,*
$$
\max\!\left(0,\; \frac{2}{L\sinh(\pi s_v / L)} - \frac{2}{L\sinh(\pi(2 H_R - s_v)/L)}\right) \le K_{\mathrm{side}}^{\mathrm{rect}}(s_v) \le \frac{2}{L\sinh(\pi s_v / L)}, \tag{2.14}
$$
$$
\left|K_{\mathrm{top}}^{\mathrm{rect}}(s_u) - \frac{4\sin(\pi s_u / L)}{L\sinh\alpha}\right| \le \frac{4\sin(\pi s_u / L)}{L}\,\frac{2 q_\alpha^3 (3 - q_\alpha^2)}{(1 - q_\alpha^6)(1 - q_\alpha^2)^2}. \tag{2.15}
$$

*Proof.* First verify the geometry (the isometry $(u, v) \mapsto (x, y)$ preserves the Laplacian). For $(u, v) \in \mathcal{R}$:
- If $v \in (0, h_t)$: when $\sigma = +1$, $x \in (2, 3)$ and $y - P(x) = 1 + \frac{v-u}{\sqrt{2}} - (1 - \frac{u+v}{\sqrt{2}}) = \sqrt{2}\,v > 0$, while $y < 1 + h_t/\sqrt{2} < H - d_0 \le H - d_0 + P(x)$. When $\sigma = -1$, $x \in (0, 2)$; if $x \ge 1$ then $y - P(x) = \sqrt{2}\,v > 0$, and if $x \in (0, 1)$ then $P(x) = 0$ and $y > 1 - u_1/\sqrt{2} = 1 - r \ge 0$, while again $y < H - d_0$. Thus the image of $(u_0, u_1) \times (0, h_t)$ lies inside $\Omega_{\mathrm{in}} \subset \Omega_q$, and $u_q \ge u_{\mathrm{in}}$ there by Lemma 1.4.
- Every point $(x, y) \in \Gamma_q^L \cap \overline{\mathcal{R}}$ satisfies $x \in I$. Indeed, on $\overline{\mathcal{R}}$ we have $0 = u_0 - u_0 \le u + v \le u_1 + h_t$, so the assumed upper bound on $u_1 + h_t$ gives $x \in [2, 3)$ when $\sigma = +1$ and $x \in (0, 2]$ when $\sigma = -1$, with $\sigma(x - 2) = \frac{u + v}{\sqrt{2}} \ge 0$ in both cases. When $\sigma = -1$, we cannot have $x \in (0, 1)$, because otherwise $u + v = \sqrt{2}(2 - x) > \sqrt{2} \ge \sqrt{2}\,r = u_1 \ge u$ forces $v > 0$, whence $y = 1 + (v - u)/\sqrt{2} > 1 - u_1/\sqrt{2} = 1 - r \ge 0 = q(x)$, contradicting $y = q(x)$. Thus $x \in [1, 2]$ when $\sigma = -1$ and $x \in [2, 3)$ when $\sigma = +1$, so $P(x) = 1 - \sigma(x - 2)$ holds identically. Therefore $y = q(x) \le P(x) = 1 - \sigma(x - 2)$ implies $v = \frac{\sigma(x - 2) + (y - 1)}{\sqrt{2}} \le 0$, and hence $0 \le \sigma(x - 2) = \frac{u + v}{\sqrt{2}} \le \frac{u_1}{\sqrt{2}} = r$, i.e., $x \in I$.
- On the bottom edge $v = -u_0$, $u \in [u_0, u_1]$, we have $x \in I \subset [1, 3]$ (specifically $\sigma(x - 2) \in [0, r - \delta_*/2]$) and $y = 1 - \sigma(x - 2) - \sqrt{2}\,u_0 = P(x) - \delta_* \le q(x)$. Thus the bottom edge is disjoint from $\Omega_q$.

Let $\phi(u, v) := \frac{4}{\pi}\sum_{m \ge 1\text{ odd}} \frac{1}{m}\sin\bigl(\frac{m\pi(u - u_0)}{L}\bigr)\frac{\sinh(m\pi(h_t - v)/L)}{\sinh(m\pi H_R / L)}$ be the bounded harmonic function on $\mathcal{R}$ equal to $1$ on $v = -u_0$ and $0$ on the other three sides, so $0 < \phi < 1$ on $\mathcal{R}$ by Lemma 1.1. Apply Green's second identity $0 = \iint_W (u_q \Delta\phi - \phi \Delta u_q) = \int_{\partial W} (u_q \partial_\nu \phi - \phi \partial_\nu u_q)\,ds$ on $W := \Omega_q \cap \mathcal{R}$ after excising $\varepsilon$-balls around the vertices of $\partial W$ (including the two bottom corners $(u_0, -u_0)$ and $(u_1, -u_0)$ if $\partial W$ meets them: since those points lie on or below $\Gamma_q^L$, if a bottom corner lies in $\partial W$ it lies on $\Gamma_q^L$, where $u_q = O(\varepsilon^{2/3})$ and $|\nabla u_q| = O(\varepsilon^{-1/3})$, while $|\phi| \le 1$ and $|\nabla\phi| = O(\varepsilon^{-1})$ by the explicit arctangent/Poisson behavior of a step jump at a $90^\circ$ corner, giving arc integral $O(\varepsilon \cdot \varepsilon^{-1/3}) = O(\varepsilon^{2/3}) \to 0$). On $\Gamma_q^L \cap \overline{\mathcal{R}}$, $u_q = 0$, $0 \le \phi \le 1$, and $-\partial_\nu u_q = |\partial_\nu u_q| \ge 0$. On $\partial\mathcal{R} \cap \Omega_q$ (contained in the top and two side edges), $\phi = 0$, $u_q \ge 0$, and $-\partial_\nu \phi \ge 0$ (matching (2.12)). Rearranging and dropping the nonnegative contribution from $v \le 0$ on the two sides while replacing $u_q$ by $u_{\mathrm{in}} \le u_q$ on $v > 0$ gives
$$
F \le \int_{\Gamma_q^L \cap \overline{\mathcal{R}}} \phi |\partial_\nu u_q|\,ds \le \int_I |\partial_\nu u_q(x, q(x))|\sqrt{1 + q'(x)^2}\,dx \le \sqrt{2} \int_I |\partial_\nu u_q(x, q(x))|\,dx.
$$
By Cauchy–Schwarz, $F^2 \le 2 |I| \int_I |\partial_\nu u_q|^2\,dx = 2 r \mu_q^L(I)$, proving (2.13).

For (2.14), write $a := \pi H_R / L$ and $b := \pi s_v / L \in (0, a]$. For every $m \ge 1$,
$$
e^{-m b} - e^{-m(2a - b)} \le \frac{e^{-m b} - e^{-m(2a - b)}}{1 - e^{-2 m a}} = \frac{\sinh(m(a - b))}{\sinh(m a)} \le e^{-m b}.
$$
Summing over odd $m \ge 1$ via $\sum_{m \ge 1\text{ odd}} e^{-m x} = \frac{e^{-x}}{1 - e^{-2x}} = \frac{1}{2\sinh x}$ (and noting $K_{\mathrm{side}}^{\mathrm{rect}} \ge 0$) gives (2.14). For (2.15), $|\sin(m\theta)| \le m\sin\theta$ for all $\theta \in (0, \pi)$ and integers $m \ge 1$, $\sinh(m\alpha) = \frac{1}{2} e^{m\alpha}(1 - e^{-2m\alpha}) \ge \frac{1}{2} q_\alpha^{-m}(1 - q_\alpha^6)$ for $m \ge 3$, and $\sum_{m \ge 3\text{ odd}} m q_\alpha^m = \frac{q_\alpha^3(3 - q_\alpha^2)}{(1 - q_\alpha^2)^2}$. $\square$

**Lemma 2.5 (Poisson gradient bounds).** *Let $g$ be harmonic on a disk $B(z_0, \rho)$ and continuous on $\overline{B(z_0, \rho)}$.*
1. *If $g \ge 0$ on $B(z_0, \rho)$, then $|\nabla g(z_0)| \le \frac{2}{\rho} g(z_0)$.*
2. *If $|g| \le M$ on $B(z_0, \rho)$, then $|\nabla g(z_0)| \le \frac{4}{\pi \rho} M$.*

*Proof.* Differentiating the Poisson integral formula at $z_0$ along any unit vector $e_\alpha = (\cos\alpha, \sin\alpha)$ gives $\nabla g(z_0) \cdot e_\alpha = \frac{1}{\pi\rho}\int_0^{2\pi} g(z_0 + \rho e^{i\theta})\cos(\theta - \alpha)\,d\theta$. If $g \ge 0$, bounding $|\cos(\theta - \alpha)| \le 1$ and using the mean-value property gives $|\nabla g(z_0) \cdot e_\alpha| \le \frac{2}{\rho} g(z_0)$. If $|g| \le M$, using $\int_0^{2\pi} |\cos(\theta - \alpha)|\,d\theta = 4$ gives $|\nabla g(z_0) \cdot e_\alpha| \le \frac{4}{\pi\rho} M$. Taking the supremum over unit vectors $e_\alpha$ yields (1) and (2). $\square$

---

## 3. Schwarz–Christoffel maps and certified interval inversion

For a given target height $H_* > 0$ and vertical shift $s_0 \in \mathbb{R}$, consider the simple 8-gon $\Omega(H_*, s_0)$ with vertices in counterclockwise order: $z_0 = (0, s_0)$, $z_1 = (1, s_0)$, $z_2 = (2, 1 + s_0)$, $z_3 = (3, s_0)$, $z_4 = (3, H_* + s_0)$, $z_5 = (2, H_* + 1 + s_0)$, $z_6 = (1, H_* + s_0)$, and $z_\infty = (0, H_* + s_0)$. The three reference domains are
$$
\Omega_P = \Omega(H, 0), \qquad \Omega_{\mathrm{in}} = \Omega(H - d_0, 0), \qquad \Omega_{\mathrm{out}} = \Omega(H + d_0, -d_0), \qquad d_0 := \frac{1}{64}.
$$
Let $t_0 := 0$, $t_1 := 1$ ($g_0 := 1$), $t_{i+1} := t_i + g_i$ for $g_1, \dots, g_5 > 0$, $K > 0$, and $4\beta := (-2, -1, 2, -3, -1, -2, 1)$, so $\sum_{i=0}^6 \beta_i = -3/2$. On the upper half-plane $\mathbb{H} := \{w \in \mathbb{C} : \operatorname{Im} w > 0\}$, define
$$
z'(w) := -K \prod_{i=0}^6 (w - t_i)^{\beta_i}, \qquad z(w) := z_0 + \int_0^w z'(\xi)\,d\xi, \tag{3.1}
$$
taking arguments $\arg(w - t_i) \in (0, \pi)$ for $w \in \mathbb{H}$. Since $\beta_i \ge -3/4 > -1$ and $\sum \beta_i = -3/2 < -1$, $z$ extends continuously to $\overline{\mathbb{H}} \cup \{\infty\}$. Walking leftward along $\mathbb{R}$ from $+\infty$ to $-\infty$, the constant direction $\arg z'(t + i 0^+)$ on the eight intervals $(t_6, +\infty)$, $(t_5, t_6)$, $(t_4, t_5)$, $(t_3, t_4)$, $(t_2, t_3)$, $(t_1, t_2)$, $(t_0, t_1)$, $(-\infty, t_0)$ is respectively $180^\circ, 225^\circ, 135^\circ, 90^\circ, -45^\circ, 45^\circ, 0^\circ, -90^\circ$ (matching the exact exterior turning angles $-\pi\beta_i$). If the six finite side lengths $S_k := \int_{t_k}^{t_{k+1}} |z'(t)|\,dt$ ($k = 0, \dots, 5$) equal $(L_0, \dots, L_5) := (1, \sqrt{2}, \sqrt{2}, H_*, \sqrt{2}, \sqrt{2})$, then $z(t_j) = z_j$ for $j = 0, \dots, 6$; because $z(+\infty) = z(-\infty)$, the remaining horizontal ray from $z_6$ (direction $180^\circ$) and vertical ray into $z_0$ (direction $-90^\circ$) close automatically at $z_\infty = (0, H_* + s_0)$ with lengths $1$ and $H_*$. Hence $z$ maps $\mathbb{R} \cup \{\infty\}$ homeomorphically and positively onto $\partial\Omega(H_*, s_0)$, so by the argument principle (after Cayley transform to the unit disk) $z$ maps $\mathbb{H}$ conformally onto $\Omega(H_*, s_0)$. The unique potential of Lemma 1.3–1.4 on $\Omega(H_*, s_0)$ is therefore $u(z(w)) = \frac{1}{\pi}\arg w = \operatorname{Im}\bigl(\frac{1}{\pi}\log w\bigr)$, with holomorphic complex gradient
$$
f(z(w)) := u_x - i u_y = 2 \partial_z u = \frac{1}{i \pi w z'(w)}. \tag{3.2}
$$
Along a sloping side $t \in (t_k, t_{k+1})$ ($k \in \{1, 2, 4, 5\}$), $|dx| = |z'(t)|\,dt / \sqrt{2}$ and $|\partial_n u| = |f| = 1/(\pi t |z'(t)|)$, so $|\partial_n u|^2\,|dx| = \frac{dt}{\sqrt{2}\pi^2 t^2 |z'(t)|}$.

### Brouwer root certification

Following `#3654`, for a given 36-digit center $(g_1^{(0)}, \dots, g_5^{(0)}, K^{(0)})$ (printed in `SC_CENTERS` of `verify.py`), write $g_b(v) := g_b^{(0)}(1 + v_b)$ ($b = 1, \dots, 5$), $g_0 := 1$, $K(v) := K^{(0)}(1 + v_6)$, and $F_k(v) := S_k(v)/L_k - 1$ for $k = 0, \dots, 5$. Splitting each side at its midpoint and substituting $t = t_j \pm \frac{1}{2} g_k u^4$ ($u \in [0, 1]$, $j \in \{k, k + 1\}$) cancels the endpoint singularity and leaves an analytic integrand on $[0, 1]$ with $u^{3 + 4\beta_j}$ ($3 + 4\beta_j \in \{0, 1, 2, 5\}$). `verify.py` encloses $F(0)$, $J := DF(0)$, and $J^{-1}$ using complex ball quadrature (`acb.integral` with `analytic=True` branch checking) at 140-bit precision. For any $v$ with $\|v\|_\infty \le R := 10^{-24}$ and $s \in [0, 1]$, each factor $K(sv)$, $g_k(sv)$, and $|t(sv) - t_i(sv)|$ (after canceling $u^4$) is a nonnegative linear combination of $g_0, \dots, g_5$ (or equals $K$), hence scales relative to $s = 0$ as $1 + s\theta_m$ with $|\theta_m| \le R$. Because the sum of absolute exponents is $1 + 1 + \sum_{i=0}^6 |\beta_i| = 5$, $\phi(s) := \prod_m (1 + s\theta_m)^{b_m}$ satisfies
$$
|\phi''(s)| = |\phi(s)|\,\bigl|(\log\phi)''(s) + ((\log\phi)'(s))^2\bigr| \le (1 - R)^{-5} \frac{(5 + 25) R^2}{(1 - R)^2} = \frac{30 R^2}{(1 - R)^7}.
$$
Integrating with weight $(1 - s)$ over $s \in [0, 1]$ and against the nonnegative center integrand (whose integral is $1 + F_k(0)$) gives $\|F(v) - F(0) - J v\|_\infty \le 32 R^2$ whenever $\|F(0)\|_\infty \le 10^{-30}$. In Part 1, `verify.py` verifies $\|J^{-1}\|_\infty (\|F(0)\|_\infty + 32 R^2) < R$ for all three domains $\Omega_P, \Omega_{\mathrm{in}}, \Omega_{\mathrm{out}}$; by Brouwer's fixed-point theorem, $v \mapsto v - J^{-1} F(v)$ has a fixed point $v^* \in [-R, R]^6$, i.e., $F(v^*) = 0$.

For every subsequent computation in Parts 1–2, `verify.py` replaces each parameter by the interval ball $g_b^{(0)}(1 + [-R, R])$, $K^{(0)}(1 + [-R, R])$, and evaluates all SC maps, derivatives, and integrals over these balls. At the true root $v^*$, $z(t_j(v^*); v^*) = z_j$ is exact (independent of $v^*$), so integrating $z'$ from $z_j$ or $z_\infty$ over the parameter balls encloses $z(w; v^*)$ and $z'(w; v^*)$ for the exact conformal map.

### Reference value $D(P)$

Let $I_q(\varepsilon) := \int_0^H (-u_{q,x}(\varepsilon, y))\,dy$ for $0 < \varepsilon < 1$. In (1.2), testing stationarity against $w_P$ leaves $D(P) = \iint_T \nabla(U + w_P)^T (A_{P'} - I) \nabla U$. Since $\iint_S \nabla w_P \cdot \nabla U = 0$ (verified by excising tiny disks around $(0, 0), (0, H)$ where $w_P = O(r^2)$ by odd reflection across both perpendicular zero-Dirichlet walls, so $|\nabla w_P| = O(r)$ and $|\nabla U| = O(r^{-1})$), subtracting $\iint_{S \cap \{x > \varepsilon\}} \nabla w_P \cdot \nabla U$ and applying the Euler–Lagrange equation $\operatorname{div}(A_{P'} \nabla(U + w_P)) = 0$ together with $\Delta U = 0$ gives $D(P) = \lim_{\varepsilon \downarrow 0} \int_0^H (-w_{P,x}(\varepsilon, y)) U(\varepsilon, y)\,dy = \lim_{\varepsilon \downarrow 0} (I_P(\varepsilon) - I_0(\varepsilon))$ (because $w_P$ is harmonic near $x = 0$ and vanishes on $\{0\} \times (0, H)$, so $w_{P,x}$ is uniformly bounded up to $x = 0$ and $U(\varepsilon, y) \to 1$ boundedly). For $\Omega_P$, $\frac{1}{\pi}\log w = \frac{1}{\pi}\log|w| + i u_P$, so Cauchy–Riemann gives $-u_{P,x} = \partial_y(\frac{1}{\pi}\log|w|)$ and $I_P(\varepsilon) = \frac{1}{\pi}\log(t_{\mathrm{top}}(\varepsilon) / t_{\mathrm{bot}}(\varepsilon))$. Near $t_0 = 0$, $\varepsilon \sim 2 K \bigl(\prod_{i=1}^6 t_i^{\beta_i}\bigr) \sqrt{t_{\mathrm{bot}}}$; near $+\infty$, $\varepsilon \sim 2 K / \sqrt{t_{\mathrm{top}}}$. With $A := 4 K^2 \prod_{i=1}^6 t_i^{\beta_i}$, $I_P(\varepsilon) = \frac{2}{\pi}\log(A / \varepsilon^2) + o(1)$. From (1.1),
$$
I_0(\varepsilon) = \frac{8}{\pi} \sum_{j \ge 1,\; j\text{ odd}} \frac{\cosh(3 j / 2 - j\varepsilon / 2)}{j \sinh(3 j / 2)} = \frac{8}{\pi}\sum_{j \ge 1,\; j\text{ odd}} \frac{1}{j}\left(e^{-j\varepsilon / 2} + \frac{2\cosh(j\varepsilon / 2)}{e^{3j} - 1}\right).
$$
Since $\sum_{j \ge 1\text{ odd}} e^{-j\varepsilon/2}/j = \operatorname{artanh}(e^{-\varepsilon/2}) = \frac{1}{2}\log(4/\varepsilon) + o(1)$, we get $I_0(\varepsilon) = \frac{2}{\pi}\log(16/\varepsilon^2) + \frac{16}{\pi}\sum_{j \ge 1\text{ odd}} \frac{1}{j(e^{3j} - 1)} + o(1)$, and hence
$$
D(P) = \frac{2}{\pi}\log\!\left(\frac{A}{16}\right) - \frac{16}{\pi}\sum_{j \ge 1,\; j\text{ odd}} \frac{1}{j(e^{3j} - 1)}. \tag{3.3}
$$
Bounding the tail $j \ge 31$ by $2 e^{-93}/(1 - e^{-3})$ (in fact $1/(31(e^{93} - 1)) \cdot 1/(1 - e^{-6}) < 2 e^{-93}/(1 - e^{-3})$), Part 1 certifies (3.3) to be inside $(0.0908092928, 0.0908092930)$.

### Branch-safe evaluation and Banach-contraction inversion

To evaluate $z'(w)$ rigorously without crossing the principal branch cut $(-\infty, 0]$:
- On $\mathbb{H}$ (`cut="uhp"`), we rewrite $(w - t_i)^{\beta_i} = e^{i\pi\beta_i / 2}(-i(w - t_i))^{\beta_i}$, where $\operatorname{Re}(-i(w - t_i)) = \operatorname{Im} w > 0$.
- For analytic continuation across an open real side $(t_k, t_{k+1})$ ($k \in \{0, \dots, 6\}$, $t_7 := +\infty$, `cut=k`), we write $(w - t_i)^{\beta_i}$ for $i \le k$ and $e^{i\pi\beta_i}(t_i - w)^{\beta_i}$ for $i > k$, which agrees with (3.1) on $\mathbb{H}$ and extends holomorphically to $\mathbb{C} \setminus ((-\infty, t_k] \cup [t_{k+1}, +\infty))$.

To invert a target complex rectangle $Z \subset \mathbb{C}$, `SCMap.invert_box` picks an exact zero-radius center $w_0$ (from an uncertified float64 Newton seed), encloses $z(w_0; v^*)$ via `acb.integral` (anchored from the nearest vertex $z_j$ with $\xi = t_j + (w_0 - t_j) u^4$, from $z_\infty$ with $\xi = w_0 / s^2$, or chained from the preceding certified point via $z(w_1) = z(w_0) + (w_1 - w_0)\int_0^1 z'(w_0 + s(w_1 - w_0))\,ds$), sets $A := \operatorname{mid}(1/z'(w_0))$, and chooses a square box $W_{\mathrm{sq}} := w_0 + [-r_w, r_w] + i[-r_w, r_w]$ inside the analyticity domain (either $\operatorname{Im} W_{\mathrm{sq}} > 0$, or $t_k < \operatorname{Re} W_{\mathrm{sq}} < t_{k+1}$). With $\varepsilon_0 := \sup |A(z(w_0) - Z)|$ and $q_B := \sup |1 - A z'(W_{\mathrm{sq}})|$, it checks $q_B < 1/2$ and $\varepsilon_0 + q_B r_w < r_w$. Then for every $z_t \in Z$ and every $w$ in the closed disk $\overline{D}(w_0, r_w) \subset W_{\mathrm{sq}}$, the map $T(w) := w - A(z(w) - z_t)$ satisfies $|T(w) - w_0| \le \varepsilon_0 + q_B r_w < r_w$ and $|T(w_1) - T(w_2)| \le q_B |w_1 - w_2|$, so by Banach's fixed-point theorem $T$ has a unique fixed point $w \in \overline{D}(w_0, r_w) \subset W_{\mathrm{sq}}$. In the `cut="uhp"` case, injectivity of $z$ on $\mathbb{H}$ forces $w = w(z_t; v^*)$; in the `cut=k` case, let $e_k := z((t_k, t_{k+1}))$ and let $R_{\ell_k}$ denote reflection across the supporting line $\ell_k$ of side $k$; then $z$ maps $\mathbb{H}$, $(t_k, t_{k+1})$, and $-\mathbb{H}$ bijectively onto $\Omega_*$, $e_k$, and $R_{\ell_k}(\Omega_*)$, respectively, with $e_k$ disjoint from $\Omega_* \cup R_{\ell_k}(\Omega_*)$. Because $\Omega_*$ is nonconvex (reflex corners at $z_2$ and $z_6$), $R_{\ell_k}(\Omega_*)$ is not globally disjoint from $\Omega_*$ for every $k$; rather, whenever $z_t \in \Omega_* \cup e_k$ satisfies the local condition $R_{\ell_k}(z_t) \notin \Omega_*$, the unique fixed point $w \in W_{\mathrm{sq}} \subset \mathbb{H} \cup (t_k, t_{k+1}) \cup (-\mathbb{H})$ cannot lie in $-\mathbb{H}$, so it lies in $W_{\mathrm{sq}} \cap (\mathbb{H} \cup (t_k, t_{k+1}))$ and equals $w(z_t; v^*)$ (and for $z_t \notin \Omega_* \cap R_{\ell_k}(\Omega_*)$ in general, $w$ is the unique Schwarz-reflected preimage in $\mathbb{H} \cup (t_k, t_{k+1}) \cup (-\mathbb{H})$). This holds at every `cut=k` call site in `verify.py`: for `cut=3` ($\Omega_* \subset \{x < 3\}$) and `cut=4` ($\Omega_{\mathrm{out}} \subset \{x + y < H + 3\}$), $\Omega_* \cap R_{\ell_k}(\Omega_*) = \emptyset$ globally (covering all of $Z_{\mathrm{pad}}$ for `cut=3`); for `cut=1` ($\Omega_{\mathrm{in}}$, $R_L = 1/5$, $\theta \in [3\pi/2 - 1/20, 3\pi/2]$) and `cut=2` ($\Omega_{\mathrm{in}}$, $R_L = 1/5$, $\theta \in [0, 1/20]$), every target point reflects into $(1, 2)$ with $y \le x - 1 = P(x)$ or into $(2, 3)$ with $y \le 3 - x = P(x)$, hence outside $\Omega_{\mathrm{in}}$; for `cut=5` ($\Omega_{\mathrm{out}}$ arcs with $R \in \{2/5, 9/20, 3/5\}$ around $z_5$ and $R = 7/50$ around $(7/5, H + 2/5)$; $\Omega_P$ segment $\{7/5\} \times [H + 17/50, H + 2/5]$ and point $(7/5, H + 2/5)$), every target point satisfies $y \in (H, H + 1)$ and $y \le H + x - 1$, so $R_{\ell_5}(x, y) = (y - H + 1, x + H - 1)$ has first coordinate $x' \in (1, 2)$ and second coordinate $y' \ge H + x' - 1 = H + P(x')$, hence lies outside $\Omega_*$; and for `cut=6` ($\Omega_P$ and $\Omega_{\mathrm{out}}$, including $Z_{\mathrm{pad}}$ around $x \in \{1/10, 1/2, 9/10\}$ with padding $10^{-7}$), $Z_{\mathrm{pad}} \subset (0, 1) \times \mathbb{R}$, where $P \equiv 0$, so $\Omega_* \cap ((0, 1) \times \mathbb{R}) = (0, 1) \times (s_0, H)$ and $R_{\ell_6}(\Omega_*) \cap ((0, 1) \times \mathbb{R}) = (0, 1) \times (H, 2H - s_0)$ are disjoint.

To evaluate $z'(w)$ on a box $W_{\mathrm{sq}}$ without complex-product wrapping, `SCMap.zp` uses the centered logarithmic factorization $z'(w) = z'(w_0)\exp\bigl(\sum_{i=0}^6 \beta_i \log(1 + (w - w_0)/(w_0 - t_i))\bigr)$ whenever $\sup|(W_{\mathrm{sq}} - w_0)/(w_0 - t_i)| < 4/5$ for all $i$ (so each $1 + \delta_i$ stays in the open right half-plane, preserving the branch). To eliminate interval-wrapping cancellation when bounding $W - u_P$ on a convex box $W_{\mathrm{sq}} \subset \mathbb{H}$, `eval_W_minus_u_centered` uses the first-order centered form $g(w) \in g(w_0) + \operatorname{Im}((h_W'(W_{\mathrm{sq}}) - h_u'(W_{\mathrm{sq}}))(W_{\mathrm{sq}} - w_0))$ where $h_W'(w) = \frac{1}{\pi}\sum_j \frac{M_j(a_{j+1} - a_j)}{(w - a_j)(w - a_{j+1})}$ and $h_u'(w) = \frac{1}{\pi w}$. Similarly, when simultaneously enclosing $u_{\mathrm{out}} - u_P$ and $|f_{\mathrm{out}} - f_P|$ across a segment box $Z$, `cover_1d_pair` inflates $Z$ by $10^{-7}$ to a convex rectangle $Z_{\mathrm{pad}}$ verified to contain both midpoint images $z_{Pm} = z_P(w_{Pm})$ and $z_{Om} = z_{\mathrm{out}}(w_{Om})$. Using $f'(z) = -\frac{f(z)}{z'(w)}\bigl(\frac{1}{w} + \sum_{i=0}^6 \frac{\beta_i}{w - t_i}\bigr)$ and integrating along segments inside $Z_{\mathrm{pad}}$ with $r_Z := \sup_{z \in Z_{\mathrm{pad}}} |z - z_{Pm}|$ and $d_m := |z_{Om} - z_{Pm}|$,
$$
\begin{aligned}
|f_{\mathrm{out}}(z) - f_P(z)| &\le |f_{\mathrm{out}}(w_{Om}) - f_P(w_{Pm})| + \sup|f_{\mathrm{out}}'(W_O) - f_P'(W_P)|\,r_Z + \sup|f_{\mathrm{out}}'(W_O)|\,d_m =: \Delta_f, \\
u_{\mathrm{out}}(z) - u_P(z) &\le \bigl(u_{\mathrm{out}}(w_{Om}) - u_P(w_{Pm})\bigr) + \bigl(\Delta_f + \sup|f_{\mathrm{out}}'(W_O)|\,d_m\bigr) r_Z + \sup|f_{\mathrm{out}}(W_O)|\,d_m,
\end{aligned} \tag{3.4}
$$
valid across the analytic continuation (`cut=3` or `cut=6`, where $u = \operatorname{Im}(\log w)/\pi$ extends harmonically across the positive real ray). All interval minima and maxima are computed via exact zero-radius `.lower()` and `.upper()` endpoints (`amax_lo`, `amax_hi`, `amin_lo`, `amin_hi`), avoiding overlapping-ball comparisons.

---

## 4. Proof of Part (2): effective local optimality on $0 < d \le 1/64$

Fix a polygonal $p \in \mathcal{A}$ with $p(2) \ge 0$ and $d = 1 - p(2) \in (0, d_0]$, $d_0 = 1/64$. For every $t \in [0, 1]$, $q := q_t = P - t(P - p) \in \mathcal{A}$ is polygonal and satisfies $P - \delta \le q \le P$ on $[1, 3]$ with $\delta := t d \in [0, d_0]$, as well as $q \ge q_{\min}$ on $[1, 3]$ where
$$
q_{\min}(x) := \max\bigl(P(x) - d_0,\; -(x - 1),\; -(3 - x)\bigr). \tag{4.1}
$$
Note $\Omega_{\mathrm{in}} \subset \Omega_q \subset \Omega_{\mathrm{out}}$ and $\Omega_P \subset \Omega_{\mathrm{out}}$, so Lemma 1.4 gives $u_{\mathrm{in}} \le u_q$ on $\Omega_{\mathrm{in}}$ and $u_q \le u_{\mathrm{out}}$ on $\Omega_q$, $u_P \le u_{\mathrm{out}}$ on $\Omega_P$.

### 4.1. Sector barriers on $\Omega_{\mathrm{in}}$ and $\Omega_{\mathrm{out}}$

- **Lower sector (Part 2A):** Set $R_L := 1/5$, $b_1 := 258/1000$, $b_2 := 183/1000$. The $270^\circ$ sector $S_L(R_L) := \{z_2 + R e^{i(-\pi/4 + \theta)} : 0 < R < R_L,\; 0 < \theta < 3\pi/2\}$ around $z_2 = (2, 1)$ lies strictly inside $\Omega_{\mathrm{in}}$ (since $R_L < \sqrt{2}$ and $1 + R_L < H - d_0$). On $\gamma(\theta) = z_2 + R_L e^{i(-\pi/4 + \theta)}$, the harmonic function $h_L(R, \theta) := b_1 R^{2/3}\sin(2\theta/3) - b_2 R^{4/3}\sin(4\theta/3)$ vanishes at $\theta = 0$ and $\theta = 3\pi/2$, as does $u_{\mathrm{in}}$. Using $\frac{d}{d\theta} u_{\mathrm{in}}(\gamma(\theta)) = \operatorname{Im}\bigl(\frac{\gamma'(\theta)}{\pi w z_{\mathrm{in}}'(w)}\bigr)$ from (3.2), `verify.py` certifies $\frac{d}{d\theta}(u_{\mathrm{in}} \circ \gamma - h_L \circ \gamma) > 0$ on $[0, 1/20]$ (via `cut=2`), $u_{\mathrm{in}} > h_L$ on $[1/20, 3\pi/2 - 1/20]$ (via `cut="uhp"`), and $\frac{d}{d\theta}(u_{\mathrm{in}} \circ \gamma - h_L \circ \gamma) < 0$ on $[3\pi/2 - 1/20, 3\pi/2]$ (via `cut=1`). By the mean value theorem and the maximum principle on $S_L(R_L)$,
  $$
  u_{\mathrm{in}}(z_2 + R e^{i(-\pi/4 + \theta)}) \ge b_1 R^{2/3}\sin(2\theta/3) - b_2 R^{4/3}\sin(4\theta/3) \qquad \forall (R, \theta) \in (0, R_L] \times [0, 3\pi/2]. \tag{4.2}
  $$
- **Upper sector (Part 2B):** Set $R_U := 2/5$ and $A_0 := 68/1000$. By the exact same derivative-and-interior check on the arc $z_5 + R_U e^{i(-3\pi/4 + \phi)}$, $\phi \in [0, \pi/2]$ (using `cut=5` on $[0, 1/40]$, `cut="uhp"` on $[1/40, \pi/2 - 1/40]$, and `cut=4` on $[\pi/2 - 1/40, \pi/2]$), `verify.py` certifies $u_{\mathrm{out}}(z_5 + R_U e^{i(-3\pi/4 + \phi)}) \le A_0 R_U^2 \sin(2\phi)$, giving (2.10)–(2.11) with $C_U = 2\pi e^2 A_0^2 \le 0.214677564$ for all $R \le R_{\mathrm{small}} := e^{-1/2} R_U$ ($R_{\mathrm{small}} \ge 0.24261225$). It also encloses $I_U(9/20) \le 0.000132304452$ and $I_U(3/5) \le 0.000416443143$ for (2.9) by adaptive ball integration.

Note that for any $r \in (0, 1]$ and $x \in [2 - r, 2 + r]$, since $q(x) \in [1 - r - \delta, 1]$,
$$
|(x, H + q(x)) - z_5| \le \sqrt{r^2 + (r + \delta)^2}, \tag{4.3}
$$
so (2.9) and (2.11) directly upper-bound both $\mu_q^U([2, 2 + r])$ and $\mu_q^U([2 - r, 2])$ at radius $R = \sqrt{r^2 + (r + \delta)^2}$ (since the inequality is strict for $x \in (2 - r, 2 + r)$ and the endpoints $2 \pm r$ have $\mu_q^U$-measure zero).

### 4.2. Small-scale lower bounds on $\sigma_q$ (Part 2C)

Set $r_0 := 1/20$, $H_t := 3/2$, and consider the 11 ratio knots
$$
(k_1, \dots, k_{11}) := \left(2,\; \frac{5}{2},\; 3,\; 4,\; 5,\; 7,\; 10,\; 15,\; 25,\; 50,\; 100\right), \qquad k_{12} := +\infty.
$$
Suppose $r \in (0, r_0]$ and $\delta \le r / k_j$ (so $r \ge k_j \delta$). Apply Lemma 2.4 with the larger displacement $\delta_* := r / k_j \ge \delta$ (valid because $\delta \le \min(d_0, \delta_*)$, so $P - \min(d_0, \delta_*) \le P - \delta \le q \le P$ on $[1, 3]$, and $r > \delta_*/2$ as $k_j \ge 2$) and scaled height $h_t := H_t r$. In rescaled coordinates $(U, V) = (u/r, v/r)$ on $(U_0, U_1) \times (-U_0, H_t)$ with $U_0 = 1/(\sqrt{2}\,k_j)$ and $U_1 = \sqrt{2}$, every point with $V \ge 0$ lies at distance $R = r \sqrt{U^2 + V^2} \le r_0 \sqrt{2 + 9/4} < 0.104 < R_L = 0.20$ from $z_2$ (and $u_1 + h_t \le 0.05(\sqrt{2} + 1.5) < 0.15 < \sqrt{2}$). Setting $\varphi := \arctan(V / U) \in [0, \pi/2)$:
- For $\sigma = +1$ (right), the sector angle in (4.2) is $\theta = \varphi$, so $u_{\mathrm{in}} \ge b_1 R^{2/3}\sin(2\varphi/3) - b_2 R^{4/3}\sin(4\varphi/3)$, with $\sin(2\varphi/3) \ge 0$ and $\sin(4\varphi/3) \ge 0$.
- For $\sigma = -1$ (left), the sector angle is $\theta = 3\pi/2 - \varphi$; since $\sin(2(3\pi/2 - \varphi)/3) = \sin(2\varphi/3)$ and $\sin(4(3\pi/2 - \varphi)/3) = -\sin(4\varphi/3) \le 0$, and $b_2 > 0$, the exact same lower bound holds a fortiori.

Since $K_{\mathrm{top}}^{\mathrm{rect}}$ and $K_{\mathrm{side}}^{\mathrm{rect}}$ scale as $r^{-1}$ and $du, dv$ scale as $r$, (2.13) and $r \le r_0$ yield $F \ge r^{2/3} (b_1 F_1(k_j) - b_2 r_0^{2/3} F_2(k_j))$, where $F_1(k_j), F_2(k_j)$ are the rescaled boundary integrals of $(U^2 + V^2)^{1/3}\sin(2\varphi/3)$ and $(U^2 + V^2)^{2/3}\sin(4\varphi/3)$ against the kernels of $(U_0, U_1) \times (-U_0, H_t)$. Using (2.14)–(2.15), `verify.py` certifies a lower bound on $F_1(k_j)$ and an upper bound on $F_2(k_j)$ (with 48 uniform top subintervals and 160 cubically graded side subintervals), checks $F_{\min}(k_j) := b_1 F_1^{\mathrm{lo}}(k_j) - b_2 r_0^{2/3} F_2^{\mathrm{hi}}(k_j) > 0$, sets $c(k_j) := F_{\min}(k_j)^2 / 2$, checks $r_0 \sqrt{1 + (1 + 1/k_j)^2} \le R_{\mathrm{small}}$, and combines $\mu_q^L \ge c(k_j) r^{1/3}$ with (2.11) and (4.3) ($\delta \le r / k_j$) to obtain, for both $I = [2, 2 + r]$ and $I = [2 - r, 2]$ whenever $k_j \delta \le r \le r_0$:
$$
\sigma_q(I) \ge c(k_j) r^{1/3} - C_U \bigl(1 + (1 + 1/k_j)^2\bigr)^{3/2} r^3 \ge c_{\mathrm{net}}(k_j) r^{1/3}, \qquad c_{\mathrm{net}}(k_j) := c(k_j) - C_U \bigl(1 + (1 + 1/k_j)^2\bigr)^{3/2} r_0^{8/3} > 0. \tag{4.4}
$$
In Part 2C, all 11 values are certified strictly positive (`min >= 0.00051191975`, `max >= 0.029625325`).

### 4.3. Macroscopic lower bounds on $\mu_q^L$ (Part 2D)

For any $r \in [1/20, 1]$, applying Lemma 2.4 with the fixed displacement $\delta_* := d_0 = 1/64 \ge \delta$ (so $P - d_0 \le q \le P$ holds simultaneously for all $\delta \in [0, d_0]$) and dropping the nonnegative side integral over $v \in [0, 1/5000]$, `verify.py` evaluates (2.13) via adaptive ball enclosures of $u_{\mathrm{in}}$ on $\Omega_{\mathrm{in}}$ and (2.14)–(2.15), certifying the lower bounds listed in Table 4.1 (verified in `check_output.txt`).

### 4.4. Harmonic-measure majorant $W$ (Part 2E)

Fix the 23 exact dyadic/integer knots $a_0 < a_1 < \dots < a_{22}$ in `W_KNOTS_FRAC` ($a_0 = 813/2 = 406.5$, $a_{22} = 1078$) and the 22 nonnegative rational weights $M_0, \dots, M_{21} \ge 0$ in `W_M_STR`. Define on $\overline{\mathbb{H}} \setminus \{a_0, \dots, a_{22}\}$
$$
W(w) := \sum_{j=0}^{21} M_j \,\omega(w; a_j, a_{j+1}), \qquad \omega(w; a, b) := \frac{\arg(w - b) - \arg(w - a)}{\pi} \in (0, 1) \quad (w \in \mathbb{H}), \tag{4.5}
$$
and identify $W$ with $W \circ w_P$ on $\Omega_P$. `verify.py` checks $t_4 < a_0 < a_{22} < t_6$, so $W$ vanishes continuously on $\partial\Omega_P \setminus \Gamma_P^U([1, 3])$ (in particular $W = 0$ on $(0, 1) \times \{H\}$ and on $\{3\} \times (0, H)$, extending smoothly across both sides), and satisfies $0 \le W \le \max_j M_j < 1$ on $\Omega_P$ with $\liminf W \ge 0$ on $\Gamma_P^U([1, 3]) \setminus z_P(\{a_0, \dots, a_{22}\})$.

We claim $W(z) \ge u_P(z)$ for all $z = (x, H + q_{\min}(x))$ with $x \in (1, 3)$:
1. **Near $(1, H)$ and $(3, H)$:** Set $\delta_6 := 1/2$, $x_6 := 1/40000$ (around $t_6$), and $\delta_4 := 1/20$, $x_4 := 10^{-3}$ (around $t_4$). For $w = s + i\tau \in \mathbb{H}$ with $|w - t_m| \le \delta_m$ ($m \in \{4, 6\}$), every active interval $[a_j, a_{j+1}]$ satisfies $(s - a_j)(s - a_{j+1}) > 0$ (both factors positive at $m = 6$, both negative at $m = 4$), so
   $$
   \omega(w; a_j, a_{j+1}) = \frac{1}{\pi}\arctan u_j \ge \frac{u_j}{\pi}\!\left(1 - \frac{u_j^2}{3}\right), \qquad u_j := \frac{\tau (a_{j+1} - a_j)}{(s - a_j)(s - a_{j+1}) + \tau^2} > 0,
   $$
   using $\arctan u \ge u - u^3/3$ for $u \ge 0$. Meanwhile $u_P(w) = \frac{1}{\pi}\arctan(\tau / s) \le \frac{\tau}{\pi s}$. Dividing by $\tau / \pi > 0$, `verify.py` verifies $\sum_j M_j \frac{a_{j+1} - a_j}{(s - a_j)(s - a_{j+1}) + \tau^2}(1 - u_j^2/3) > 1/s$ across the covering boxes $[t_m - \delta_m, t_m + \delta_m] \times [0, \delta_m]$, so $W(w) > u_P(w)$ for all $w \in \mathbb{H}$ with $|w - t_m| \le \delta_m$. It then verifies on 24 arcs covering the semicircle $\{w \in \overline{\mathbb{H}} : |w - t_m| = \delta_m\}$ that $|z_P(w) - z_m| > \sqrt{2}\,x_m$. Since $z_P$ is a homeomorphism of $\overline{\mathbb{H}} \cup \{\infty\}$ onto $\overline{\Omega_P}$ and $\Omega_P \cap \overline{B(z_m, \sqrt{2}\,x_m)}$ is connected and contains points arbitrarily close to $z_m$, every $z = (x, H + q_{\min}(x))$ with $x \in (1, 1 + x_6]$ or $x \in [3 - x_4, 3)$ has $|z - z_m| = \sqrt{2}|x - x(z_m)| \le \sqrt{2}\,x_m$ and therefore satisfies $|w_P(z) - t_m| < \delta_m$, hence $W(z) > u_P(z)$.
2. **Remaining four segments:** On $[1 + x_6, 1 + d_0/2]$, $[1 + d_0/2, 2]$, $[2, 3 - d_0/2]$, and $[3 - d_0/2, 3 - x_4]$, `verify.py` covers $\{(x, H + q_{\min}(x))\}$ with Banach-contraction boxes in $\mathbb{H}$ (using logarithmic spacing on the two outer segments) and checks $W > u_P$ on every box.

Applying Lemma 1.1 to $u_P - W$ on the strip $\{1 < x < 3,\; H + q_{\min}(x) < y < H + P(x)\}$ (with finite exceptional set $\{(1, H), (3, H)\} \cup z_P(\{a_0, \dots, a_{22}\})$) gives $u_P \le W$ on the entire strip, hence on $\Gamma_q^U((1, 3))$ (whenever $q(x) = P(x)$ away from the jump points, $u_P = 0 \le W$). Applying Lemma 1.1 again to $(u_P - u_q) - W$ on $\Omega_q \cap \Omega_P$ (bounded in $[-2, 1]$; equal to $0$ on $x = 0$, $x = 3$, $(0, 1) \times \{0\}$, and $(0, 1) \times \{H\}$; equal to $-u_q \le 0$ on $\Gamma_P^L((1, 3))$; equal to $u_P - W \le 0$ on $\Gamma_q^U((1, 3))$; with finite exceptional set $\partial(\Omega_q \cap \Omega_P) \cap (\{(0, 0), (1, 0), (3, 0), (0, H), (1, H), (3, H)\} \cup z_P(\{a_0, \dots, a_{22}\}))$) gives $u_P - u_q \le W$ on $\Omega_q \cap \Omega_P$. Consequently, defining $g := u_{\mathrm{out}} - u_q$ and $\Phi := W + (u_{\mathrm{out}} - u_P)$, both harmonic on $\Omega_q \cap \Omega_P$, we have
$$
0 \le g(z) \le \Phi(z) \qquad \forall z \in \Omega_q \cap \Omega_P, \tag{4.6}
$$
and on any interior disk $B(z, \rho) \subset \Omega_q \cap \Omega_P$, Lemma 2.5(1) gives
$$
|f_q(z) - f_P(z)| \le |f_P(z) - f_{\mathrm{out}}(z)| + \frac{2}{\rho}\Phi(z). \tag{4.7}
$$
Moreover, along the flat upper segment $(0, 1) \times \{H\}$, $u_P$, $u_q$, and $W$ are all smooth up to the boundary (since $a_{22} < t_6$ and $q = P = 0$ on $[0, 1]$), all vanish on $y = H$, and satisfy $u_P - u_q \le W$ below $y = H$, so $-\partial_y u_P - (-\partial_y u_q) \le -\partial_y W$, i.e., $-\partial_y u_q \ge (-\partial_y u_P - (-\partial_y W))_+$.

### 4.5. Three macroscopic Cauchy–Rellich upper bounds on $\mu_q^U$ (Part 2F)

Set $y_0 := H - 1$, $y_{\mathrm{co}} := 3/50 = 0.06$, $\eta := 1/40 = 0.025$, and $y_{\mathrm{top},c} := H + 1 - y_{\mathrm{co}}$. Since $q \ge q_{\min}$ on $[1, 3]$, setting $q_{\min} := 0$ on $[0, 1]$, and noting $q = 0$ on $[0, 1]$ and $P \le 1$, any point $(x, y) \in (0, 3) \times (1, H + q_{\min}(x))$ has Euclidean distance to $\partial(\Omega_q \cap \Omega_P)$ bounded below by the minimum of $x$, $3 - x$, $y - 1$, and its distances to the five boundary segments joining $(0, H)$, $(1, H)$, $(1 + d_0/2, H - d_0/2)$, $(2, H + 1 - d_0)$, $(3 - d_0/2, H - d_0/2)$, and $(3, H)$ (computed in `_dist_to_upper_lip_lb`).

- **Shared center line and apex notch at $x = 2$:** On $\{2\} \times [y_0, y_{\mathrm{top},c}]$, integrating (2.7) with (4.7) yields $E_c$. The apex notch $Q_2^\pm := \Omega_q \cap ((2, 2 + \eta) \times (y_{\mathrm{top},c}, \infty))$ (or $(2 - \eta, 2)$) lies inside $B(z_5, R_1^{(2)})$ with $R_1^{(2)} = \sqrt{\eta^2 + y_{\mathrm{co}}^2} = 0.065$, and $e^{1/4} R_1^{(2)} < 0.084 < R_U = 0.40$, so (2.10) bounds $\frac{1}{\eta}\iint_{Q_2^\pm} |\nabla u_q|^2 \le \frac{\pi e}{2} A_0^2 (R_1^{(2)})^4 / \eta =: B_2$. The shelf integrals $\int_2^{2+\eta} |f_q(x, y_{\mathrm{top},c})|^2\,dx$ and $\int_{2-\eta}^2 |f_q(x, y_{\mathrm{top},c})|^2\,dx$ are bounded using $|f_q| \le |f_P| + \delta_g$ (giving $S_R, S_L$). For the omitted $u_P$-tail on $\{2\} \times [y_{\mathrm{top},c}, H + 1]$, at $z = (2, H + 1 - h)$ ($0 < h \le y_{\mathrm{co}}$), $B(z, h/\sqrt{2}) \subset S_U(R_U)$ and $0 \le u_P \le u_{\mathrm{out}} \le A_0 \rho^2 \sin(2\phi)$, so Lemma 2.5(1) gives $|f_P(z)| \le \frac{2}{h/\sqrt{2}} A_0 h^2 = 2\sqrt{2}\,A_0 h$, whence $\int_{y_{\mathrm{top},c}}^{H+1} |f_P(2, y)|^2\,dy \le \frac{8}{3} A_0^2 y_{\mathrm{co}}^3 =: T_2$.

- **Bound on $\mu_q^U([2, 3])$:** Apply (2.5) with $a = 2, b = 3, \eta_L = \eta, y_{1,L} = y_{\mathrm{top},c}, \eta_R = 0$ and subtract (2.6). On the bottom segment $[2, 3] \times \{y_0\}$, use (4.7) on $[2, 27/10]$, and on $[27/10, 3]$ extend $g = u_{\mathrm{out}} - u_q$ by odd Schwarz reflection across $\{x = 3\}$ (where $u_{\mathrm{out}} = u_q = 0$): for radius $\rho = 4/5$, every reflected disk's left half lies in $[19/10, 3] \times [y_0 - 4/5, y_0 + 4/5] = [19/10, 3] \times [H - 9/5, H - 1/5]$, strictly inside $(\Omega_q \cap \Omega_P) \cup (\{3\} \times (1, H))$. By (4.6) and the maximum principle (since $\Phi = 0$ on $x = 3$), $|g| \le \Phi_{\mathrm{br}}$ where $\Phi_{\mathrm{br}}$ is the maximum of $\Phi$ over the three interior edges, so Lemma 2.5(2) gives $|f_q - f_P| \le |f_P - f_{\mathrm{out}}| + \frac{4}{\pi\rho}\Phi_{\mathrm{br}}$. Summing yields $\mu_q^U([2, 3]) \le \mu_P^U([2, 3]) + E_c + B_2 + S_L + T_2 + E_{\mathrm{br}}$.

- **Bound on $\mu_q^U([7/5, 2])$:** Apply (2.5) with $a = 7/5, b = 2, \eta_L = 3/100, y_{1,L} = y_a - y_{\mathrm{co},L}$ ($y_a := H + 2/5, y_{\mathrm{co},L} := 3/50$), $\eta_R = \eta, y_{1,R} = y_{\mathrm{top},c}$, and subtract (2.6). The left notch $Q_L$ lies in $B((a, y_a), R_{1,L})$ with $R_{1,L} = \sqrt{\eta_L^2 + y_{\mathrm{co},L}^2} < R_{2,L} := 7/50$, and $B((a, y_a), R_{2,L}) \cap \Omega_{\mathrm{out}}$ is the open half-disk $\phi \in (-3\pi/4, \pi/4)$ (since $R_{2,L} < \frac{2}{5}\sqrt{2}$ avoids $(1, H)$ and $(2, H + 1)$). Thus (2.8) bounds $\frac{1}{\eta_L}\iint_{Q_L} |\nabla u_q|^2 \le \frac{1}{2\eta_L \log(R_{2,L}/R_{1,L})} \int_{-3\pi/4}^{\pi/4} u_{\mathrm{out}}((a, y_a) + R_{2,L} e^{i\phi})^2\,d\phi =: B_L$. The segment $[a - \eta_L, a] \times \{y_{1,L}\}$ satisfies $y_{1,L} = H + 0.34 < H + 0.37 - d_0$, staying strictly inside $\Omega_q$. The reference mass $\mu_P^U([7/5, 2])$ is bounded by enclosing $t_a \in (t_5, t_6)$ with $z_P(t_a) = (a, y_a)$ via `cut=5` and integrating from $t_5$ to $t_a^{\mathrm{hi}}$; the omitted $u_P$-tail $\int_{y_{1,L}}^{y_a} |f_P(a, y)|^2\,dy$ is enclosed via `cut=5`.

- **Bound on $\mu_q^U([1, 2])$:** Apply (2.5) with $a = x_L := 1/2, b = 2, \eta_L = 0, \eta_R = \eta, y_{1,R} = y_{\mathrm{top},c}$ and subtract (2.6), then rewrite
  $$
  \mu_q^U([1, 2]) = \mu_q^U([x_L, 2]) - \mu_q^U([x_L, 1]), \qquad \mu_P^U([x_L, 2]) - \mu_q^U([x_L, 1]) = \mu_P^U([1, 2]) + \int_{x_L}^1 \bigl((-\partial_y u_P)^2 - (-\partial_y u_q)^2\bigr)\big|_{y = H}\,dx.
  $$
  On the vertical segment $\{x_L\} \times [y_0, H]$, use (4.7) on $[y_0, H - r_{\mathrm{refl}}]$ ($r_{\mathrm{refl}} := 2/5$), and on $[H - r_{\mathrm{refl}}, H]$ reflect $g$ oddly across $(0, 1) \times \{H\}$: every reflected disk's lower half lies in $[1/10, 9/10] \times [H - 4/5, H] \subset \Omega_q \cap \Omega_P \cup ((0, 1) \times \{H\})$, so Lemma 2.5(2) gives $|f_q - f_P| \le |f_P - f_{\mathrm{out}}| + \frac{4}{\pi r_{\mathrm{refl}}}\Phi_{\mathrm{top}}$ where $\Phi_{\mathrm{top}}$ is the maximum of $\Phi$ on the three interior edges (with `cut=6` entered only within distance $1/200$ of $y = H$ on $x \in \{1/10, 9/10\}$ and $1/20$ on $x = 1/2$, where $\operatorname{Re} w > t_6$). For the flat-segment difference, define $\mathrm{du}(t) := \frac{1}{\pi t}$ and $\mathrm{dW}(t) := \sum_{j=0}^{21} \frac{M_j(a_{j+1} - a_j)}{\pi(t - a_j)(t - a_{j+1})}$. Changing variables along $t \in (t_6, t_{x_L})$ (where $z_P(t_{x_L}) = (x_L, H)$, $|dx| = |z_P'(t)|\,dt$, $-\partial_y u_P = \mathrm{du}(t)/|z_P'(t)|$, and $-\partial_y W = \mathrm{dW}(t)/|z_P'(t)|$) and using the Hopf inequality gives
  $$
  \int_{x_L}^1 \bigl((-\partial_y u_P)^2 - (-\partial_y u_q)^2\bigr)\big|_{y = H}\,dx \le \int_{t_6}^{t_{x_L}^{\mathrm{hi}}} \frac{\mathrm{du}(t)^2 - (\mathrm{du}(t) - \mathrm{dW}(t))_+^2}{|z_P'(t)|}\,dt,
  $$
  which becomes nonsingular upon substituting $t = t_6 + (t_{x_L}^{\mathrm{hi}} - t_6) u^4$ (since $|z_P'(t)|$ carries $(t - t_6)^{+1/4}$, leaving $u^2$) and is evaluated with 256 interval subintervals.

### 4.6. Overlap chain, layer integration, and general Lipschitz histories (Part 2G)

Because $\mu_q^L$ and $\mu_q^U$ are nonnegative measures, for every subinterval $[r_1, r_2] \subset [1/20, 1]$ and every $r \in [r_1, r_2]$,
$$
\sigma_q([2, 2 + r]) = \mu_q^L([2, 2 + r]) - \mu_q^U([2, 2 + r]) \ge \mu_q^L([2, 2 + r_1]) - \mu_q^U([2, 2 + r_2]),
$$
and identically on the left. Partitioning $[1/20, 1]$ into five intervals on the right ($[0.05, 0.08], [0.08, 0.12], [0.12, 0.16], [0.16, 0.20], [0.20, 1]$) and four intervals on the left ($[0.05, 0.14], [0.14, 0.28], [0.28, 0.60], [0.60, 1]$), Part 2G certifies (see Table 4.1) that every difference is at least $M_{\min} := 3/10000$. Thus
$$
\sigma_q([2, 2 + r]) \ge M_{\min} \quad \text{and} \quad \sigma_q([2 - r, 2]) \ge M_{\min} \qquad \forall r \in [r_0, 1]. \tag{4.8}
$$

**Table 4.1 (Certified Part 2G overlap bounds, valid for all $\delta \in [0, 1/64]$; each value is rounded strictly outward in the conservative direction from the full bracketed Arb enclosures in `check_output.txt`).**

| Side | Interval $[r_1, r_2]$ | $\mu_q^L$ lower bound | $\mu_q^U$ upper bound (source) | Certified $\sigma_q$ floor |
| :--- | :--- | :--- | :--- | :--- |
| Right | $[0.05, 0.08]$ | `0.00144287711` | `0.00041604158` (2.11) | `0.0010268354` |
| Right | $[0.08, 0.12]$ | `0.00316549635` | `0.00127491445` (2.11) | `0.0018905818` |
| Right | $[0.12, 0.16]$ | `0.00479049621` | `0.00287882295` (2.11) | `0.0019116732` |
| Right | $[0.16, 0.20]$ | `0.00576778020` | `0.00497342757` (2.9, $R_2 = 0.45$) | `0.00079435263` |
| Right | $[0.20, 1.00]$ | `0.00656894033` | `0.00618346502` (Sec. 4.5) | `0.00038547531` |
| Left | $[0.05, 0.14]$ | `0.00293418078` | `0.00196916652` (2.11) | `0.00096501426` |
| Left | $[0.14, 0.28]$ | `0.0189436178` | `0.0136099819` (2.9, $R_2 = 0.60$) | `0.0053336359` |
| Left | $[0.28, 0.60]$ | `0.0460925686` | `0.0405392917` (Sec. 4.5) | `0.0055532769` |
| Left | $[0.60, 1.00]$ | `0.124154946` | `0.120710870` (Sec. 4.5) | `0.003444076` |

Now set $c_j^* := \min\bigl(c_{\mathrm{net}}(k_j),\; M_{\min} (d_0 / 2)^{-1/3}\bigr) > 0$ for $j = 1, \dots, 11$. For any $(t, s) \in [0, 1] \times [0, d)$ and either choice of $I = I_s^\pm$ of length $r = r_\pm(s)$, put $u := (d - s)/d \in (0, 1]$, $r_{\mathrm{lb}} := u d / 2 \le d_0 / 2 < r_0$, and $\delta := t d \le d_0$. By Lemma 2.1, $r \ge r_{\mathrm{lb}}$.
- **Case 1:** $u / (2 t) \in [k_j, k_{j+1})$ for some $j \in \{1, \dots, 11\}$ (with $t = 0$ assigned to $j = 11$). Then $r \ge r_{\mathrm{lb}} = u d / 2 \ge k_j \delta$. If $r \le r_0$, (4.4) gives $\sigma_{q_t}(I) \ge c_{\mathrm{net}}(k_j) r^{1/3} \ge c_j^* r_{\mathrm{lb}}^{1/3}$. If $r > r_0$, (4.8) gives $\sigma_{q_t}(I) \ge M_{\min} \ge c_j^* (d_0/2)^{1/3} \ge c_j^* r_{\mathrm{lb}}^{1/3}$.
- **Case 2:** $u / (2 t) < k_1 = 2$. If $r > r_0$ then $\sigma_{q_t}(I) \ge M_{\min} > 0$; if $k_1 \delta \le r \le r_0$ then $\sigma_{q_t}(I) \ge c_{\mathrm{net}}(k_1) r^{1/3} > 0$; if $r < k_1 \delta$ then $r^2 + (r + \delta)^2 \le (k_1^2 + (k_1 + 1)^2)\delta^2 = 13 \delta^2$ with $\sqrt{13}\,d_0 < 0.057 < R_{\mathrm{small}}$, so (2.11) and (4.3) give $\sigma_{q_t}(I) \ge -\mu_{q_t}^U(I) \ge -C_U 13^{3/2} \delta^3$.

For every $u \in (0, 1]$ and $j \ge 1$, since $2 k_j \ge 4 > 1$, the entire interval $[u/(2 k_{j+1}), u/(2 k_j)]$ lies inside $[0, 1]$. Changing variables $s = d(1 - u)$ ($ds = d\,du$) in (2.2) and integrating the pointwise lower bound over $(t, u) \in [0, 1]^2$, each half ($\pm$) contributes at least
$$
d \sum_{j=1}^{11} c_j^* \left(\frac{d}{2}\right)^{1/3} \int_0^1 u^{1/3}\,\frac{u}{2}\!\left(\frac{1}{k_j} - \frac{1}{k_{j+1}}\right) du - d \int_0^1 \int_0^1 C_U 13^{3/2} t^3 d^3\,du\,dt = A_{\mathrm{pos}} d^{4/3} - A_{\mathrm{neg}} d^4,
$$
where $A_{\mathrm{pos}} := \frac{3}{14} 2^{-1/3} \sum_{j=1}^{11} c_j^* (k_j^{-1} - k_{j+1}^{-1})$ and $A_{\mathrm{neg}} := \frac{1}{4} C_U 13^{3/2}$. Since $d \le d_0 = 1/64$, adding both halves gives $D(P) - D(p) \ge 2(A_{\mathrm{pos}} - A_{\mathrm{neg}} d_0^{8/3}) d^{4/3}$. Part 2G certifies $A_{\mathrm{pos}} \ge 0.0001115638067$ and $A_{\mathrm{neg}} d_0^{8/3} \le 3.838501938 \times 10^{-5}$ (ratio $\ge 2.90643$), hence $2(A_{\mathrm{pos}} - A_{\mathrm{neg}} d_0^{8/3}) \ge 0.0001463575747 > 0.0001463575 =: c_* > 0$.

Finally, let $p \in \mathcal{A}$ be an *arbitrary* Lipschitz history with $p(2) \ge 0$ and $d = 1 - p(2) \in (0, 1/64]$. Let $p_n$ be the piecewise-affine interpolant of $p$ on the uniform dyadic grid $\{j / 2^n : 0 \le j \le 3 \cdot 2^n\}$ ($n \ge 1$). Then $p_n \in \mathcal{A}$ is polygonal, fixes the nodes $0, 1, 2, 3$ (so $1 - p_n(2) = d$), and satisfies $p_n'(x) \to p'(x)$ at every non-dyadic point of differentiability of $p$, hence a.e. on $[0, 3]$. Therefore $D(P) - D(p_n) \ge c_* d^{4/3}$ for all $n \ge 1$, and Lemma 1.3 gives $D(P) - D(p) \ge c_* d^{4/3}$. This completes the proof of Part (2). $\square$

---

## 5. Proof of Part (3): global exclusion on $1/64 \le d \le 1$

By reflection, assume $p \in \mathcal{A}$ has $p(2) \ge 0$ and $d = 1 - p(2) \in [1/64, 1]$. We re-verify the exact rational partition and integer-nodal DtN upper bound of `#4213` inside Part 3 of `verify.py`.

### 5.1. Exact rational checkpoint partition and inner domain envelopes

Fix the seven checkpoints $(x_0, \dots, x_6) := (1, \frac{42}{32}, \frac{52}{32}, \frac{59}{32}, 2, \frac{74}{32}, 3)$ and set $h := P - p$. By (0.1), $h(x_0) = h(x_6) = 0$, $0 \le h(x_{i+1}) - h(x_i) \le 2(x_{i+1} - x_i)$ for $i = 0, 1, 2, 3$, and $0 \le h(x_i) - h(x_{i+1}) \le 2(x_{i+1} - x_i)$ for $i = 4, 5$. Thus the 5-tuple $(h(x_1), \dots, h(x_5))$ lies in $[0, b]^3 \times [a, b] \times [0, b]$ for either $(a, b) = (3/64, 1)$ or $(a, b) = (1/64, 3/64)$.

Every step of `tighten_exact` intersects a 5D closed rational box $B$ with the exact necessary inequalities above; if any coordinate interval becomes empty ($a_i > b_i$), $B$ contains no admissible history and is discarded. `iter_refined_leaves` recursively traverses `data/partA_tree.json` (splitting one coordinate $i$ at an exact interior rational midpoint $a_i < m < b_i$ into the two closed children $[a_i, m]$ and $[m, b_i]$) and then refines each surviving leaf in depth-first order using `data/paths.txt` (each digit $2i + s$ bisects coordinate $i$ at its exact midpoint $(a_i + b_i)/2$ and selects the left ($s = 0$) or right ($s = 1$) closed half), verifying that both nonempty children are visited and every entry of `paths.txt` is consumed. This produces 261 terminal boxes covering all admissible $(h(x_1), \dots, h(x_5))$ with $d \in [1/64, 1]$.

On a terminal box $B$, write $[l_i, u_i]$ for the interval of $h(x_i)$ ($l_0 = u_0 = l_6 = u_6 = 0$). For $z \in [x_i, x_{i+1}]$:
$$
h_-(z) := \begin{cases} \max(l_i, l_{i+1} - 2(x_{i+1} - z)), & i \le 3, \\ \max(l_{i+1}, l_i - 2(z - x_i)), & i \ge 4, \end{cases}
\qquad
h_+(z) := \begin{cases} \min(u_{i+1}, u_i + 2(z - x_i)), & i \le 3, \\ \min(u_i, u_{i+1} + 2(x_{i+1} - z)), & i \ge 4. \end{cases}
$$
By (0.1), every $p$ in $B$ satisfies $0 \le h_-(z) \le h(z) \le h_+(z)$. Setting $L(z) := P(z) - h_-(z)$ and $U(z) := P(z) - h_+(z)$, we have $U(z) \le p(z) \le L(z)$ on $[1, 3]$ and $L = U = 0$ at $z \in \{1, 3\}$. Thus the narrowed domain $\Omega_{\mathrm{sub}}^+(B) := \{(x, y) : 1 < x < 3,\; L(x) < y < H + U(x)\}$ lies inside $\Omega_p^+$ for every $p$ in $B$ and shares the full left boundary $\{1\} \times (0, H)$. `build_walls` builds a sorted exact rational grid $X = (X_0, \dots, X_{n_x})$ containing all seven checkpoints, all exact switch points of $h_-$ and $h_+$ ($x_{i+1} - (l_{i+1} - l_i)/2$ and $x_i + (u_{i+1} - u_i)/2$ for $i \le 3$, and the reflected formulas for $i \ge 4$), and verifies $0 \le h_- \le h_+$ at every node and exact unit slopes $L', U' \in \{-1, +1\}$ on every subinterval $[X_i, X_{i+1}]$.

### 5.2. Exact integer-nodal trial energy and Fourier tails

For a leaf grid size $n \in \{64, 128, 192, 256, 320\}$ (even), define the graded vertical grid $s_j = Y_j / M \in [0, 1]$ ($j = 0, \dots, n$, $M := n^2/2$, $Y_j = j^2$ for $j \le n/2$ and $Y_j = M - (n - j)^2$ for $j \ge n/2$, so $\Delta Y_j := Y_{j+1} - Y_j \ge 1$). Parameterize $\Omega_{\mathrm{sub}}^+(B)$ by $(x, s) \mapsto (x, L(x) + H(x) s)$ with width $H(x) := 2\pi + U(x) - L(x)$ (checked to satisfy $H(X_i) > 5$). An uncertified sparse-FEM solve proposes nodal values, which are immediately rounded to exact signed integers $V_{i,j}$ divided by $S := 2^{36}$. `certified_leaf_energy` verifies $V_{i, 0} = V_{i, n} = 0$ for all $i$, $V_{n_x, j} = 0$ for all $j$, and $|V_{i,j}| \le 2 S$ for all $(i, j)$. The resulting continuous piecewise-bilinear trial function satisfies all hypotheses of Lemma 1.5, so $D(p) \le \mathcal{E}_p(u)$ for every $p$ in $B$.

On cell $[X_i, X_{i+1}] \times [s_j, s_{j+1}]$ of widths $R = X_{i+1} - X_i$ and $\Delta = \Delta Y_j / M$, let $(\xi, \zeta) \in [0, 1]^2$, $S u = V_{i,j} + a\xi + b\zeta + t\xi\zeta$ ($a = V_{i+1,j} - V_{i,j}$, $b = V_{i,j+1} - V_{i,j}$, $t = V_{i+1,j+1} - V_{i,j+1} - a$), $H(\xi) = (1 - \xi) p_H + \xi q_H$, and $C(\zeta) = L' + (U' - L')(s_j + \Delta\zeta) = (c + f\zeta)/M$ with $c = M L' + (U' - L') Y_j$ and $f = (U' - L')\Delta Y_j$. Pulling back $\iint |\nabla u|^2\,dx\,dy$ gives $S^{-2}$ times the integral over $[0, 1]^2$ of
$$
\frac{\Delta H(\xi)}{R}(a + t\zeta)^2 - 2 C(\zeta)(a + t\zeta)(b + t\xi) + \frac{R}{\Delta H(\xi)}\bigl(1 + C(\zeta)^2\bigr)(b + t\xi)^2.
$$
The first two terms integrate to $\frac{p_H + q_H}{6 M R}\Delta Y_j(3 a^2 + 3 a t + t^2)$ and $-\frac{1}{6 M}(6 c a + 3 c t + 3 f a + 2 f t)(2 b + t)$. For the third term, convexity of $1/H$ on $(0, \infty)$ gives $1/H(\xi) \le (1 - \xi)/p_H + \xi / q_H$, and $\int_0^1 (1 + C^2)\,d\zeta = \frac{w}{3 M^2}$ with $w := 3 M^2 + 3 c^2 + 3 c f + f^2 = 3 M^2 + \frac{3}{4}(2c + f)^2 + \frac{1}{4} f^2 > 0$, while $\int_0^1 (1 - \xi)(b + t\xi)^2\,d\xi = \frac{1}{12}(6 b^2 + 4 b t + t^2)$ and $\int_0^1 \xi(b + t\xi)^2\,d\xi = \frac{1}{12}(6 b^2 + 8 b t + 3 t^2)$ are both nonnegative (as $6 b^2 + 4 b t + t^2 = 6(b + t/3)^2 + t^2/3$ and $6 b^2 + 8 b t + 3 t^2 = 6(b + 2t/3)^2 + t^2/3$). Summing over $j = 0, \dots, n - 1$ with integer ceiling division `(num + step - 1) // step` for the positive third-term numerators yields the certified column upper bound $((p_H + q_H) e_1 / R - e_2 + R(e_3 / p_H + e_4 / q_H)/6) / (6 M S^2)$.

At $x = 1$, writing $q_j := V_{0, j+1} - V_{0, j}$, two integrations by parts and Parseval's identity for $u_y(1, y)$ give
$$
f_k = \frac{2 M}{S \pi^2 k^2} \sum_{j=0}^{n-1} q_j \frac{\sin(\pi k Y_{j+1} / M) - \sin(\pi k Y_j / M)}{\Delta Y_j}, \qquad \sum_{k=1}^\infty \frac{k^2}{4} f_k^2 = \frac{M}{2 \pi^2 S^2}\sum_{j=0}^{n-1} \frac{q_j^2}{\Delta Y_j}.
$$
Each $\sin(\pi i / M)$ ($0 \le i \le M$) is cached as an integer $s_i$ multiplied by $T := 2^{88}$ verified to satisfy $s_i - 2 \le T \sin(\pi i / M) \le s_i + 2$, and extended by symmetry $\sin(\pi(2M - i)/M) = -\sin(\pi i / M)$. Replacing $q_j(s_{j+1} - s_j)/\Delta Y_j$ by integer floor division incurs an error of at most $4|q_j|/\Delta Y_j + 1 \le 4|q_j| + 1$ (since $\Delta Y_j \ge 1$), so `err_int = 4 * sum(|q_j|) + n` rigorously encloses the sum. With $K := 3 n \ge 192$, for every $k \ge K + 1 \ge 193$ we have $d_k = \frac{2}{k}\coth(k/2) \cdot \frac{k^2}{4} \le \frac{2}{K}(1 + \frac{2 e^{-193}}{1 - e^{-193}}) \frac{k^2}{4} < \frac{2.000002}{K}\frac{k^2}{4}$, bounding the quadratic tail by $\frac{2.000002\,\pi}{K}\bigl(\sum_{k=1}^\infty \frac{k^2}{4} f_k^2 - \sum_{k=1}^K \frac{k^2}{4} f_k^2\bigr)$. Since $|u(1, y)| \le 2$, $|f_k| \le \frac{1}{\pi}\int_0^{2\pi} 2\,dy = 4$, so the omitted linear tail satisfies
$$
2\pi \sum_{k \ge K + 1,\; k\text{ odd}} \ell_k |f_k| \le 16 \sum_{k \ge 193,\; k\text{ odd}} \frac{1}{\sinh(k/2)} \le \frac{32 e^{-193/2}}{(1 - e^{-193})(1 - e^{-1})} < 10^{-30}.
$$
In $C_*$, summing odd $k = 1, \dots, 79$ omits $\sum_{k \ge 81\text{ odd}} \frac{8}{\pi k}\bigl(\frac{2 e^{-k}}{1 - e^{-k}} - \frac{2 e^{-3k}}{1 - e^{-3k}}\bigr) \le \frac{16 e^{-81}}{\pi \cdot 81 (1 - e^{-81})(1 - e^{-2})} < 10^{-30}$ (checked explicitly in `verify.py`). Part 3 verifies that all 261 leaf upper bounds are strictly below $0.09080000 < D(P)$, with maximum `[0.090799260683721005605 +/- 1.04e-22]` (worst leaf `64 0 00`, $n = 192$). This proves Part (3) and completes Theorem 0.1. $\square$

---

## 6. Sources and software verification

Every cited source was opened and inspected directly:

1. **Physics Commons `#3419` (PC-90397 proposal):** X. Zhang and Z. Cui, *Does one turn maximize crack-tip shielding by the old path in an annulus with screw mismatch?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/3419`, pinned proof `DelicateNorman/crack-history-shielding` commit `21ef5a69a8f0253679fc417ed7301d65658fbce8` (CC BY 4.0). Source of the problem statement, the tip reduction $B = \frac{\pi}{2} D$, and the sheared variational formula (re-proved in Section 1).
2. **Physics Commons `#3573` (accepted partial solution):** H.-M. Yu and Q. Qian, *Full-slope bounds and localization for PC-90397*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/3573`, pinned proof `hmyuuu/OP` commit `51a5ea5ddb5d501e41eb42ec361382cb9f7627fa` (Section 1 DtN elimination and earlier localization $|p(2)| > 17/24$).
3. **Physics Commons `#3654` (accepted partial solution):** D. Titov, *Full-slope stability of the old crack, including the exact near-top optimizer at fixed midpoint*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/3654`, pinned materials `DTitovAI/physics-commons-research` commit `68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93` (CC BY 4.0 / Apache-2.0). Source of the shape derivative (2.2), the Schwarz–Christoffel parameterization of $\Omega_P$, the Brouwer certification template, and the formula (3.3) for $D(P)$ (re-proved and extended to $\Omega_{\mathrm{in}}, \Omega_{\mathrm{out}}$ at $R = 10^{-24}$ in Sections 2–3).
4. **Physics Commons `#4213` (accepted partial solution):** Q. Qian and H.-M. Yu, *A uniform midpoint exclusion and a near-two-peak stability estimate*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/4213`, pinned materials `QingyunQian/OpenProblemHunter` commit `3f2770e3c4c4454bbe2637dfd06d576218a16bb2` (CC BY 4.0 / Apache-2.0). Source of the 261-leaf exact rational partition files `data/partA_tree.json` and `data/paths.txt` and the exact integer-nodal DtN upper-bound scheme for $d \in [1/64, 1]$, copied verbatim for the two partition data files and re-implemented without `assert` statements in `verify.py` using `python-flint` ball arithmetic.

The verifier `verify.py` uses Python 3, `python-flint` (`arb`/`acb`), `fractions.Fraction`, `numpy`, and `scipy.sparse` (the latter two solely for uncertified seed/trial proposals), contains zero `assert` statements (all checks use an explicit `require` helper), and runs cleanly with `-W error -I -B -O`. See `README.md` for exact reproduction commands and `check_output.txt` for the complete output log.
