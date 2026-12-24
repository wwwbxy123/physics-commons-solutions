# Symmetric Rotational Diamond Waves Approaching a Nonuniform Shear Flow (PC-12220)

## 1. Problem Statement, Main Results, and Scope

### 1.1. Governing equations, symmetries, and the Lortz–Clebsch class

This document resolves Physics Commons problem PC-12220 (`PC-012220`), which asks whether a family or sequence of genuinely two-directional, symmetric, steady three-dimensional capillary-gravity water waves on a diamond lattice, belonging to the Lortz–Clebsch vorticity class with $h(q) = L_x^2/(2q^2)$ (up to an additive constant) on the background shear's range of travel times, can converge as the amplitude tends to zero to a positive, strictly monotone, flat-surface background shear flow $(U(z), 0, 0)$, allowing transverse variation that first appears at higher order than leading order.

The answer is **affirmative** in the standard sense of strict monotonicity ($U(z_1) < U(z_2)$ for $-d \le z_1 < z_2 \le 0$): Theorem 1.1 constructs a genuine nonlinear family of classical solutions (indexed by all $\varepsilon \in (0, \varepsilon_0)$, with fixed $d, L_x, L_y, g, T$, fixed $h(q) = L_x^2/(2q^2)$, and fixed zero Bernoulli additive constant $Q = 0$) converging to an explicit real-analytic shear $U_0$ satisfying $U_0 > 0$ on $[-d, 0]$, $U_0' > 0$ on $(-d, 0]$, $U_0'(-d) = 0$, and $U_0''(-d) > 0$. Simultaneously, Theorem 1.3 proves that the vanishing bed derivative $U'(-d) = 0$, strict positivity of $U'$ on $(-d, 0]$, and a rigid cubic compatibility relation $E_0(z) = c_0 U(z)^3$ are **necessary** for any sequence of non-flat $C^2$ solutions (even two-dimensional ones) in this class with fixed $(d, L_x, L_y, g, T)$ to converge to $(U(z), 0, 0)$ in flattened $C^1 \times C^2$. In particular, if strict monotonicity is strengthened to $U' \neq 0$ everywhere on the closed interval $[-d, 0]$ (or if $U$ is strictly decreasing, or if $U$ is a Couette flow $a + bz$ with $b \neq 0$), no such converging sequence exists.

Following [1, (1.1)–(1.5)] and [3, Sec. 1.1], we consider an inviscid, incompressible liquid of unit density (arbitrary constant density $\varrho > 0$ is recovered in Corollary 1.2(b)) in a frame moving with the wave, occupying the finite-depth domain
$$
\Omega^\eta := \{ \mathbf{x} = (x, y, z) \in \mathbb{R}^3 : -d < z < \eta(x, y) \},
$$
where $d > 0$ is the undisturbed depth and $\eta : \mathbb{R}^2 \to (-d, \infty)$ is the free surface. With velocity $\mathbf{u} = (u_1, u_2, u_3)$, pressure $p$ (measured relative to constant atmospheric pressure $0$), gravitational acceleration $g > 0$, surface-tension coefficient $T > 0$, and standard basis $(\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3)$, the steady capillary-gravity Euler system is
$$
(\mathbf{u} \cdot \nabla)\mathbf{u} + \nabla p + g \mathbf{e}_3 = 0 \qquad \text{in } \Omega^\eta, \tag{1.1}
$$
$$
\nabla \cdot \mathbf{u} = 0 \qquad \text{in } \Omega^\eta, \tag{1.2}
$$
$$
u_3 = 0 \qquad \text{on } B := \{ z = -d \}, \tag{1.3}
$$
$$
u_3 = u_1 \partial_x \eta + u_2 \partial_y \eta \qquad \text{on } S^\eta := \{ z = \eta(x, y) \}, \tag{1.4}
$$
$$
p + T \mathcal{H}(\eta) = 0 \qquad \text{on } S^\eta, \qquad \mathcal{H}(\eta) := \nabla' \cdot \left( \frac{\nabla' \eta}{\sqrt{1 + |\nabla' \eta|^2}} \right), \tag{1.5}
$$
where $\nabla' := (\partial_x, \partial_y)$ and $\Delta' := \partial_x^2 + \partial_y^2$.

Given $L_x, L_y > 0$, set $\kappa_1 := 2\pi / L_x$ and $\kappa_2 := 2\pi / L_y$. Define the rectangular lattice $\Lambda := L_x \mathbb{Z} \times L_y \mathbb{Z}$ and the finer diamond lattice
$$
\Lambda^\diamond := \mathbb{Z}\left(\frac{L_x}{2}, \frac{L_y}{2}\right) + \mathbb{Z}\left(\frac{L_x}{2}, -\frac{L_y}{2}\right) = \Lambda \cup \left(\Lambda + \left(\frac{L_x}{2}, \frac{L_y}{2}\right)\right),
$$
with dual lattices $\Lambda^* := \kappa_1 \mathbb{Z} \times \kappa_2 \mathbb{Z}$ and $\Lambda^{\diamond *} := \{ (m \kappa_1, n \kappa_2) : m, n \in \mathbb{Z},\; m + n \text{ even} \} \subset \Lambda^*$. We write $\mathbb{T}^2 := (\mathbb{R}/L_x\mathbb{Z}) \times (\mathbb{R}/L_y\mathbb{Z})$ and $\Omega^0 := \mathbb{T}^2 \times (-d, 0)$ (identifying $\Lambda$-periodic functions on $\mathbb{R}^2 \times [-d, 0]$ with functions on $\overline{\Omega^0}$). For scalar fields we denote parity under $(x \mapsto -x, y \mapsto -y)$ by `ee` (even in $x$, even in $y$), `oe` (odd in $x$, even in $y$), `eo` (even in $x$, odd in $y$), and `oo` (odd in $x$, odd in $y$). A triple $(\mathbf{u}, p, \eta)$ is called $(+)$-symmetric if $\eta$ and $p$ are `ee` and $(u_1, u_2, u_3)$ has parities (`ee`, `oo`, `oe`), that is, $u_1$ is even and $u_2, u_3$ are odd under $x \mapsto -x$, while $u_2$ is odd and $u_1, u_3$ are even under $y \mapsto -y$. This agrees with [1, Sec. 2.2] and [3, (1.5)].

When $\mathbf{u}$ is $(+)$-symmetric, $\Lambda$-periodic, tangent to $B \cup S^\eta$, and satisfies $\inf_{\overline{\Omega^\eta}} u_1 > 0$, every streamline crosses every plane $\{x = \text{const}\}$ transversely and is $L_x$-periodic in the sense that a particle starting at $\mathbf{x}$ arrives at $\mathbf{x} + L_x \mathbf{e}_1$ (Lemma 2.1). The travel time $\tau$ from $\{x = 0\}$ and the one-period travel time $q$ are uniquely defined by
$$
\mathbf{u} \cdot \nabla \tau = 1 \quad \text{in } \Omega^\eta, \qquad \tau|_{x=0} = 0, \qquad q(\mathbf{x}) := \tau(\mathbf{x} + L_x \mathbf{e}_1) - \tau(\mathbf{x}),
$$
and the Lortz–Clebsch vorticity class (as formulated in [2, Sec. 8.4.2, (8.11)] and [3, Sec. 1.2, (1.10)], after Lortz's 1970 magnetohydrostatic ansatz) requires
$$
\nabla \times \mathbf{u} = \nabla h(q) \times \nabla \tau \qquad \text{in } \Omega^\eta, \tag{1.6}
$$
for a prescribed $C^1$ function $h$ satisfying $h(q) = L_x^2/(2q^2) + C_0$ on the background shear's range of travel times $I_U := \{ L_x / U(z) : z \in [-d, 0] \}$. Since $\mathbf{u} \cdot \nabla q = 0$ and $\mathbf{u} \cdot \nabla \tau = 1$, (1.6) yields $\mathbf{u} \times (\nabla \times \mathbf{u}) = \nabla h(q)$, so (1.1) holds if and only if the Bernoulli head satisfies $\frac{1}{2}|\mathbf{u}|^2 + p + gz = h(q) + Q$ for a constant $Q \in \mathbb{R}$.

To compare solutions on a fixed domain, we use the flattening map $\Pi_\eta : \mathbb{R}^2 \times [-d, 0] \to \overline{\Omega^\eta}$ of [1, Sec. 2.1] and [3, Sec. 2]:
$$
\Pi_\eta(x, y, z) := (x, y, z + \varphi(x, y, z)), \qquad \varphi(x, y, z) := \left(1 + \frac{z}{d}\right) \eta(x, y), \qquad \rho := 1 + \frac{\eta}{d}, \tag{1.7}
$$
with Jacobian $J := D\Pi_\eta = I + \mathbf{e}_3 \otimes \nabla \varphi$ ($\det J = \rho > 0$), Piola-transformed velocity $\bar{\mathbf{u}} := \rho J^{-1}(\mathbf{u} \circ \Pi_\eta)$, and flattened dynamic pressure $\wp := p \circ \Pi_\eta + g(z + \varphi)$. Throughout, we denote normalized averages by
$$
\langle f \rangle_x(y, z) := \frac{1}{L_x} \int_0^{L_x} f(x, y, z)\,dx, \qquad
\langle f \rangle_{\mathbb{T}^2} := \frac{1}{L_x L_y} \int_{\mathbb{T}^2} f\,dx\,dy, \qquad
\langle f \rangle_{\Omega^0} := \frac{1}{d L_x L_y} \int_{\Omega^0} f\,dx\,dy\,dz.
$$

For a positive $U \in C^1([-d, 0])$ and $\mathbf{k} = (k_1, k_2) \in \mathbb{R}^2 \setminus \{0\}$, let $q_{\mathbf{k}} \in C^1([-d, 0])$ be the unique solution of the Riccati problem $q_{\mathbf{k}}' = 2(U'/U) q_{\mathbf{k}} + |\mathbf{k}|^2 - q_{\mathbf{k}}^2$, $q_{\mathbf{k}}(-d) = 0$ (Lemma 2.3; note $q_{\mathbf{k}}(0) > 0$), and define
$$
N_0(\mathbf{k}) := \frac{k_1^2 U(0)^2}{q_{\mathbf{k}}(0)}, \qquad
Q_{\mathbf{k}}(z) := N_0(\mathbf{k}) \exp\!\left(\int_0^z q_{\mathbf{k}}(t)\,dt\right). \tag{1.8}
$$
We write $N(U) := \{ \mathbf{k} \in \Lambda^* \setminus \{0\} : N_0(\mathbf{k}) = g + T|\mathbf{k}|^2 \}$, $N(U)^+ := \{ (k_1, k_2) \in N(U) : k_1 > 0,\; k_2 > 0 \}$, and $N_{\mathrm{2D}}(U) := \{ (k_1, 0) \in N(U) : k_1 > 0 \}$.

### 1.2. Main results

Define the strictly increasing real-analytic function $\mathcal{Z} : (-\sqrt{3}, \sqrt{3}) \to (-z_*, z_*)$ by
$$
\mathcal{Z}(\xi) := 2\arctan(\xi) - \sqrt{3}\arctan\!\left(\frac{\xi}{\sqrt{3}}\right), \qquad z_* := \frac{\pi(8 - 3\sqrt{3})}{12} \in (0.734045579217,\, 0.734045579218). \tag{1.9}
$$
For any $d > 0$ and $k_0 > 0$ with $k_0 d < z_*$, define the real-analytic profile $U_{0, k_0} : [-d, 0] \to [1, 2)$ by
$$
U_{0, k_0}(z) := \frac{3(1 + \xi(z)^2)}{3 + \xi(z)^2}, \qquad \text{where } \xi(z) := \mathcal{Z}^{-1}\!\big(k_0(z + d)\big) \in [0, \sqrt{3}). \tag{1.10}
$$
By Proposition 2.4, $U_{0, k_0}(-d) = 1$, $U_{0, k_0}'(-d) = 0$, $U_{0, k_0}''(-d) = \frac{4}{3} k_0^2 > 0$, and $U_{0, k_0}'(z) > 0$ for all $z \in (-d, 0]$; hence $U_{0, k_0}$ is strictly positive and strictly increasing on $[-d, 0]$.

**Theorem 1.1 (Existence of converging symmetric rotational diamond waves).**
*Fix $d = 1$, $r = \frac{4}{5}$, and any integer $s \ge 6$. There exists $\kappa_*(s) \in (0, \frac{1}{5}]$ such that for every $\kappa \in (0, \kappa_*(s))$, the following holds. Set $\kappa_1 := \kappa$, $\kappa_2 := \frac{4}{5}\kappa$, $k_0 := 2\kappa$, $L_x := 2\pi/\kappa$, $L_y := 5\pi/(2\kappa)$, $U_0 := U_{0, k_0}$ from (1.10), and $h(q) := L_x^2/(2q^2)$ for all $q > 0$. Let $\mathbf{k}^{(0)} := (2\kappa_1, 0)$ and $\mathbf{k}^{(1)} := (\kappa_1, \kappa_2)$, and define $(g, T)$ by*
$$
T := \frac{N_0(\mathbf{k}^{(0)}) - N_0(\mathbf{k}^{(1)})}{|\mathbf{k}^{(0)}|^2 - |\mathbf{k}^{(1)}|^2}, \qquad g := N_0(\mathbf{k}^{(0)}) - T |\mathbf{k}^{(0)}|^2.
$$
*Then $g > 0$, $T > 0$, and there exist $\varepsilon_0 = \varepsilon_0(s, \kappa) > 0$ and $C = C(s, \kappa) > 0$ such that for every $\varepsilon \in (0, \varepsilon_0)$ there is a classical solution $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon) \in C^{s-2}(\overline{\Omega^{\eta_\varepsilon}}; \mathbb{R}^3) \times C^{s-2}(\overline{\Omega^{\eta_\varepsilon}}) \times C^{s-1}(\mathbb{R}^2)$ (with $\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon}, \wp_\varepsilon \in H^s(\Omega^0)$ and $\eta_\varepsilon \in H^{s+1}(\mathbb{T}^2)$) satisfying:*
1. *(Euler and Lortz–Clebsch equations, fixed $Q = 0$.) $\eta_\varepsilon > -1$ and $u_{\varepsilon, 1} \ge \frac{1}{2}$ everywhere, $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$ solves (1.1)–(1.5), and $\mathbf{u}_\varepsilon$ satisfies (1.6) with $\tau_\varepsilon, q_\varepsilon \in C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})$ (meaning $(s-2)$-times continuously differentiable up to the boundary; $q_\varepsilon$ and $\tau_\varepsilon - (x/L_x) q_\varepsilon$ are bounded and $\Lambda^\diamond$-periodic) and exact Bernoulli head $\frac{1}{2}|\mathbf{u}_\varepsilon|^2 + p_\varepsilon + gz = h(q_\varepsilon)$ identically in $\overline{\Omega^{\eta_\varepsilon}}$. Moreover, $\nabla \times \mathbf{u}_\varepsilon \not\equiv 0$ (and $\partial_y u_{\varepsilon, 1} \not\equiv 0$).*
2. *(Symmetry, exact diamond lattice, and two-directionality.) $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$ is $(+)$-symmetric and $\Lambda^\diamond$-periodic. The full group of horizontal periods of $\eta_\varepsilon$ (and of $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$) equals $\Lambda^\diamond$ exactly. In particular, $(\mathbf{v} \cdot \nabla')\eta_\varepsilon \not\equiv 0$ for every $\mathbf{v} \in \mathbb{R}^2 \setminus \{0\}$.*
3. *(Surface asymptotics.) With $\sigma_* := -\frac{24300}{2325869} \in (-\frac{11}{1000}, -\frac{1}{100})$, there exist $\sigma_\varepsilon \in [\sigma_* - \frac{1}{200}, \sigma_* + \frac{1}{200}] \subset (-\frac{1}{50}, -\frac{1}{200})$, $a_\varepsilon \in \mathbb{R}$, and $\tilde\eta_{\perp, \varepsilon} \in H^{s+1}(\mathbb{T}^2)$ orthogonal in $L^2(\mathbb{T}^2)$ to $1$, $\cos(2\kappa_1 x)$, and $\cos(\kappa_1 x)\cos(\kappa_2 y)$, such that, with $\delta_\varepsilon := \sigma_\varepsilon \varepsilon^2 \neq 0$,*
   $$
   \eta_\varepsilon(x, y) = a_\varepsilon + \delta_\varepsilon \Big( \cos(2\kappa_1 x) + \varepsilon \cos(\kappa_1 x)\cos(\kappa_2 y) + \tilde\eta_{\perp, \varepsilon}(x, y) \Big),
   $$
   *and $|a_\varepsilon| \le C \varepsilon^4$, $\|\tilde\eta_{\perp, \varepsilon}\|_{H^s(\mathbb{T}^2)} \le C \varepsilon^2$, and $\|\tilde\eta_{\perp, \varepsilon}\|_{H^{s+1}(\mathbb{T}^2)} \le C \varepsilon$.*
4. *(Convergence to the background shear.) As $\varepsilon \to 0^+$,*
   $$
   \|\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1\|_{H^s(\Omega^0)} \le C \varepsilon, \qquad
   \|\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1\|_{H^{s-1}(\Omega^0)} + \|\wp_\varepsilon\|_{H^s(\Omega^0)} + \|\eta_\varepsilon\|_{H^{s+1}(\mathbb{T}^2)} \le C \varepsilon^2.
   $$
   *In particular, $\|\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1\|_{C^{s-2}(\overline{\Omega^0})} + \|\bar{\mathbf{u}}_\varepsilon - U_0 \mathbf{e}_1\|_{C^{s-2}(\overline{\Omega^0})} + \|\wp_\varepsilon\|_{C^{s-2}(\overline{\Omega^0})} + \|\eta_\varepsilon\|_{C^{s-1}(\mathbb{R}^2)} \to 0$, and for the real-analytic extension of $U_0$ to $[-1, \frac{1}{20}]$ (given by (1.10)), once $\varepsilon$ is small enough that $\eta_\varepsilon \le \frac{1}{20}$, $\|\mathbf{u}_\varepsilon - U_0 \mathbf{e}_1\|_{C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})} + \|p_\varepsilon + gz\|_{C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})} \to 0$.*

**Corollary 1.2 (Zero-mean-elevation variant and dimensional rescaling).**
*(a) Under the hypotheses of Theorem 1.1, one may instead impose $\langle \eta_\varepsilon \rangle_{\mathbb{T}^2} = 0$ ($a_\varepsilon = 0$) for every $\varepsilon \in (0, \varepsilon_0)$, obtaining solutions satisfying all conclusions of Theorem 1.1 except that $\frac{1}{2}|\mathbf{u}_\varepsilon|^2 + p_\varepsilon + gz = h(q_\varepsilon) + Q_\varepsilon$ for a constant $Q_\varepsilon \in \mathbb{R}$ with $|Q_\varepsilon| \le C \varepsilon^4$ (while $h(q) = L_x^2/(2q^2)$ in (1.6) remains fixed).*
*(b) Given any physical density $\varrho > 0$, gravity $g_{\mathrm{phys}} > 0$, and surface tension $T_{\mathrm{phys}} > 0$, and any $(g, T, L_x, L_y, U_0)$ from Theorem 1.1, setting $L := \sqrt{(T_{\mathrm{phys}}/(\varrho g_{\mathrm{phys}}))/(T/g)}$ and $c := \sqrt{g_{\mathrm{phys}} L / g}$ rescales $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$ to a converging family of steady solutions of the Euler–Lortz system of density $\varrho$, gravity $g_{\mathrm{phys}}$, surface tension $T_{\mathrm{phys}}$, depth $L$, diamond-lattice parameters $(L L_x, L L_y)$, background shear $c U_0(z/L)$, and $h_{\mathrm{phys}}(q) = (L L_x)^2/(2q^2)$.*

**Theorem 1.3 (Necessary condition and non-existence in the Lortz–Clebsch class).**
*Fix $d, L_x, L_y, g, T > 0$, and let $U \in C^1([-d, 0])$ be strictly positive and strictly monotone on $[-d, 0]$, with $I_U := [L_x / \max U, L_x / \min U]$. Suppose $(\mathbf{u}_n, p_n, \eta_n) \in C^2(\overline{\Omega^{\eta_n}}; \mathbb{R}^3) \times C^2(\overline{\Omega^{\eta_n}}) \times C^2(\mathbb{R}^2)$ is a sequence of $(+)$-symmetric, $\Lambda$-periodic (in particular, $\Lambda^\diamond$-periodic) solutions of (1.1)–(1.5) with $\eta_n > -d$ and each $\eta_n$ non-constant, such that for all sufficiently large $n$, $\mathbf{u}_n$ satisfies (1.6) for some $C^1$ function $h_n$ (defined on an open set containing $q_n(\overline{\Omega^{\eta_n}})$) obeying $h_n(q) = L_x^2/(2q^2) + C_{0, n}$ on $I_U$ (with $C_{0, n}$ and the Bernoulli constant $Q_n$ allowed to depend on $n$), and such that*
$$
\|\bar{\mathbf{u}}_n - U \mathbf{e}_1\|_{C^1(\overline{\Omega^0})} + \|\eta_n\|_{C^2(\mathbb{R}^2)} \to 0 \qquad \text{as } n \to \infty. \tag{1.11}
$$
*Then:*
1. *$N_{\mathrm{2D}}(U)$ is nonempty, and there exist real numbers $(a_k)_{(k, 0) \in N_{\mathrm{2D}}(U)}$, not all zero, and a constant $c_0 > 0$ such that*
   $$
   2 \sum_{(k, 0) \in N_{\mathrm{2D}}(U)} a_k^2 Q_{(k, 0)}(z)^2 \left( 1 + \frac{q_{(k, 0)}(z)^2}{k^2} \right) = c_0 U(z)^3 \qquad \text{for all } z \in [-d, 0]. \tag{1.12}
   $$
   *(If every $\eta_n$ is $\Lambda^\diamond$-periodic, then $a_k = 0$ unless $k \in 2\kappa_1 \mathbb{Z}_{>0}$.)*
2. *Consequently, $U \in C^\infty([-d, 0])$, $U'(-d) = 0$, $U'(z) > 0$ for all $z \in (-d, 0]$, and*
   $$
   \frac{4}{3} k_{\min}^2 U(-d) \le U''(-d) \le \frac{4}{3} k_{\max}^2 U(-d),
   $$
   *where $k_{\min} := \min\{k : a_k \neq 0\}$ and $k_{\max} := \max\{k : a_k \neq 0\}$. In particular, no such sequence exists if $U'(-d) \neq 0$ (hence whenever $U' \neq 0$ everywhere on $[-d, 0]$), if $U$ is strictly decreasing, or if $N_{\mathrm{2D}}(U) = \emptyset$.*
3. *If only a single coefficient $a_{k_0}$ is nonzero (in particular, if $N_{\mathrm{2D}}(U) = \{(k_0, 0)\}$), then $k_0 d < z_* = \pi(8 - 3\sqrt{3})/12$ and $U(z) = U(-d) U_{0, k_0}(z)$ for all $z \in [-d, 0]$.*

**Proposition 1.4 (Sequence-level leading-order two-dimensionality for general steady Euler).**
*Fix $d, L_x, L_y, g, T > 0$, and let $U \in C^1([-d, 0])$ be non-constant and strictly positive on $[-d, 0]$. Suppose $(\mathbf{u}_n, p_n, \eta_n) \in C^2(\overline{\Omega^{\eta_n}}; \mathbb{R}^3) \times C^2(\overline{\Omega^{\eta_n}}) \times C^2(\mathbb{R}^2)$ is a sequence of $(+)$-symmetric, $\Lambda$-periodic solutions of (1.1)–(1.5) (without imposing (1.6)) with $\eta_n > -d$ and each $\eta_n$ non-constant, satisfying (1.11). Set $U_n(y, z) := \langle \bar{u}_{n, 1} \rangle_x(y, z)$, $a_n := \langle \eta_n \rangle_{\mathbb{T}^2}$, $\tilde{\mathbf{u}}_n := \bar{\mathbf{u}}_n - U_n \mathbf{e}_1$, $\tilde\wp_n := \wp_n - g a_n$, $\tilde\eta_n := \eta_n - a_n$, and $\delta_n := \|\tilde{\mathbf{u}}_n\|_{L^2(\Omega^0)} + \|\tilde\wp_n\|_{H^1(\Omega^0)} + \|\tilde\eta_n\|_{H^2(\mathbb{T}^2)} > 0$. Then every subsequence of $(\tilde{\mathbf{u}}_n, \tilde\wp_n, \tilde\eta_n)/\delta_n$ has a further subsequence converging strongly in $L^2(\Omega^0) \times H^1(\Omega^0) \times H^2(\mathbb{T}^2)$ to a nonzero linearized solution $(\hat{\mathbf{u}}, \hat\wp, \hat\eta)$ with $\hat{u}_2 \equiv 0$, $\partial_y(\hat{u}_1, \hat{u}_3, \hat\wp, \hat\eta) \equiv 0$, and $\hat\eta(x) = 2 \sum_{(k, 0) \in N_{\mathrm{2D}}(U)} a_k \cos(kx)$ for some $(a_k)$ not all zero. In particular, if $N_{\mathrm{2D}}(U) = \emptyset$, no such sequence exists.*

### 1.3. Mechanism, relation to prior work, and explicit scope

In [2, Sec. 8.4.2, p. 68], Haziot et al. noted that applying the Lortz–Clebsch formulation of [3] to strictly monotone shear flows forces $h(q) = L_x^2/(2q^2)$ (up to an additive constant), making the linearized kernel at $(U(z), 0, 0)$ infinite-dimensional because every flat-surface parallel flow $(U(y, z), 0, 0)$ with $U > 0$ also solves (1.1)–(1.6). (For two-dimensional rotational gravity waves, where a stream function avoids this degeneracy, see the survey [4].) Subsequently, Svensson Seth, Varholm, Wahlén, and Weber [1, Theorem 3.1] proved that for any $C^2$ curve of $(+)$-symmetric, $\Lambda$-periodic $C^2$ solutions of (1.1)–(1.5) bifurcating from a non-constant, non-stagnant shear $(U(z), 0, 0)$, the first-order variation satisfies $u_2^{(1)} \equiv 0$ and $\partial_y(u_3^{(1)}, \wp^{(1)}, \eta^{(1)}) \equiv 0$, because of a quadratic-order $x$-averaged Reynolds-stress curl obstruction; they explicitly noted [1, p. 5] that a $y$-dependent streak $u_1^{(1)}(y, z)$ is not excluded, and conjectured [1, Sec. 1, Remark, p. 2] that genuinely three-dimensional waves do not appear at higher order. Related recent unrefereed preprints (none used as premises here) establish global bifurcation of doubly periodic waves on Beltrami flows [6], adapt the leading-order rigidity of [1] to hydroelastic waves [7], and construct genuinely three-dimensional steady water waves near monotone shear flows whose direction is Diophantine with respect to the period lattice [5]; the waves in [5] have no reflection symmetry with respect to any vertical plane [5, Sec. 1.4, p. 10], and [5] contains no corollary for the symmetric diamond-lattice case.

The mechanism behind both Theorem 1.1 and Theorem 1.3 is an exact circulation–travel-time identity (Proposition 2.2(a)). Setting $V := L_x / q$ and $\Theta := V \tau$, equation (1.6) with $h'(q) = -L_x^2/q^3$ reads $\nabla \times (\mathbf{u} - V \nabla \Theta) = 0$. Integrating around any closed streamline yields
$$
\int_0^q |\mathbf{u} - V \mathbf{e}_1|^2 \, d\tau = \mu_0 L_x = \text{const},
$$
which absorbs arbitrary $x$-independent streaks $U(y, z)\mathbf{e}_1$ to all orders. At quadratic order in a wave of amplitude $\delta$ riding on a parallel flow $(U(y, z), 0, 0)$, this becomes $E(y, z) = c_0 U(y, z)^3$, where $E(y, z) = \frac{1}{2}\sum_{k_1 > 0}(P_{k_1}^2 + |\nabla_\perp P_{k_1}|^2 / k_1^2)$ is the quadratic wave-energy density of the linearized pressure modes (and the pure-Euler Reynolds-stress obstruction of [1] is $\nabla_\perp E \times \nabla_\perp U = 0$, via the Rellich identity $\nabla_\perp \langle \wp_2 \rangle_x = -(2U^2)^{-1}\nabla_\perp E$).

- For Theorem 1.3, passing to the limit along any converging sequence forces $E_0(y, z) = c_0 U(z)^3$ on $[-d, 0]$; since $P_{k_1}'(-d) = 0$ and $E_0(-d) > 0$, this forces $U'(-d) = 0$ and yields (1.12).
- For Theorem 1.1, when $U_0 = U_{0, k_0}$ satisfies $E_0(z) = c_{0, *} U_0(z)^3$, the infinite-dimensional streak degeneracy lifts at order $\delta^2$ into a strictly elliptic, non-degenerate equation $V^3 = (c_0 L_x)^{-1} \int_0^{L_x} |\mathbf{m}|^2 (V/u_1)\,dt$ for $V$ in terms of $\mathbf{m} := V(\mathbf{u} - V\mathbf{e}_1)/\delta$, with no small divisors and no degeneracy at the bed $z = -1$. In the triad-resonant scaling $\delta_\varepsilon = \sigma_\varepsilon \varepsilon^2$ at $\mathbf{k}^{(0)} = (2\kappa_1, 0)$ and $\mathbf{k}^{(1)} = (\kappa_1, \kappa_2)$ with $r = \frac{4}{5}$, the surface is $O(\varepsilon^2)$ and two-dimensional at leading order, while the three-dimensional mode $\cos(\kappa_1 x)\cos(\kappa_2 y)$ enters at $O(\varepsilon^3)$. Its $O(\varepsilon^6)$ Reynolds-stress curl at $\sin(2\kappa_2 y)$ is canceled by the $O(\varepsilon^2)$ transverse streak $V_\varepsilon - U_0 \approx \varepsilon^2 v_1 \cos(2\kappa_2 y)$ and the induced $O(\varepsilon^4)$ wave mode at $(2\kappa_1, 2\kappa_2)$ interacting with the $O(\varepsilon^2)$ two-dimensional wave, keeping $\nabla_\perp E \times \nabla_\perp U = 0$. The rescaled system (S1)–(S7) closes in integer Sobolev spaces $H^s$ ($s \ge 6$) without Nash–Moser iteration, using a nested two-norm Banach contraction, a two-line integer-Sobolev trace interpolation, and Brouwer's fixed-point theorem on $\mathbb{R}^2$.

**Explicit scope and limitations.**
1. *Strict monotonicity vs. $U' \neq 0$ on $[-d, 0]$:* Theorem 1.1 gives a single explicit family of strictly increasing profiles $U_0$ with $U_0' > 0$ on $(-1, 0]$ and $U_0'(-1) = 0$ (not an arbitrary prescribed $U$). Theorem 1.3 shows that $U'(-d) = 0$ is unavoidable for fixed $(d, L_x, L_y, g, T)$ and convergence (1.11); thus, under the stronger requirement $U' \neq 0$ on $[-d, 0]$, no converging sequence exists in this regime.
2. *Parameter regularity in $\varepsilon$:* Because the final $2 \times 2$ bifurcation step uses Brouwer's fixed-point theorem, Theorem 1.1 produces an indexed family $\{(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)\}_{\varepsilon \in (0, \varepsilon_0)}$ (and hence converging sequences $\varepsilon_n \to 0^+$). We do not prove continuity or $C^2$ differentiability of $\varepsilon \mapsto (\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$; thus Theorem 1.1 does not by itself construct a $C^2$ curve in the exact sense of [1, Theorem 3.1], though it produces genuinely three-dimensional solutions converging to $(U_0, 0, 0)$ with two-dimensional leading-order and three-dimensional subleading-order surface.
3. *Spatial regularity and smallness of $\kappa$:* Theorem 1.1 holds for any prescribed integer $s \ge 6$ with $\kappa \in (0, \kappa_*(s))$ (not asserted uniform as $s \to \infty$, so $C^\infty$ regularity of the constructed waves is not claimed here), and for $r = \frac{4}{5}$ and small $\kappa$ (so $k_0 d = 2\kappa$ is small, though strictly positive and fixed as $\varepsilon \to 0^+$). Whether other profiles obeying (1.12) (larger $k_0 d < z_*$ or multi-mode $N_{\mathrm{2D}}(U)$) also admit converging three-dimensional diamond waves is left open.
4. *Hypotheses of Theorem 1.3 and Proposition 1.4:* Both assume fixed $(d, L_x, L_y, g, T)$, $C^2$ solutions, $U \in C^1([-d, 0])$, and flattened convergence (1.11). Weaker convergence topologies (such as $L^2$-only or weak solutions), sequences where $L_{x, n} \to L_x$ while $h(q) = L_x^2/(2q^2)$ stays fixed at the limiting $L_x$, and general steady Euler sequences where $h_n$ departs from $L_x^2/(2q^2) + C_{0, n}$ on $I_U$ (when $N_{\mathrm{2D}}(U) \neq \emptyset$) are not excluded by Theorem 1.3. (Note that if $(L_{x, n}, L_{y, n}, g_n, T_n)$ were fixed except for varying $Q_n$ and $C_{0, n}$, or varying $h_n$ outside $I_U$, Theorem 1.3 already covers them.)
5. *Choice of $h$ outside $I_U$ and $\langle \eta_\varepsilon \rangle_{\mathbb{T}^2}$:* In Theorem 1.1, $h(q) = L_x^2/(2q^2)$ on all of $(0, \infty)$ (note $q_\varepsilon$ can step slightly outside $I_{U_0}$ near $z = -1$ and $z = \eta_\varepsilon$ by $O(\varepsilon^2)$), $Q = 0$ is fixed, and $\langle \eta_\varepsilon \rangle_{\mathbb{T}^2} = a_\varepsilon = O(\varepsilon^4) \to 0$; Corollary 1.2(a) trades $Q = 0$ for $\langle \eta_\varepsilon \rangle_{\mathbb{T}^2} = 0$ with $Q_\varepsilon = O(\varepsilon^4) \to 0$.
6. *Self-containment:* Every result below is proved directly from standard textbook analysis (Picard–Lindelöf, Grönwall, Plancherel, Banach and Brouwer fixed-point theorems, Banach-space implicit function theorem, Lax–Milgram, and Hilbert-space weak compactness). No unrefereed preprint is used as a premise, and all algebraic identities, exact rational constants, and decimal enclosures are checked by the standalone offline script `verify.py`.

### 1.4. Prior-art comparison table

| Result | Classification | Closest prior work and exact relation |
|---|---|---|
| Theorem 1.1 | `new` | Answers the open question in [2, Sec. 8.4.2, p. 68] and [1, Sec. 1, Remark, p. 2] for $U_0 = U_{0, k_0}$ ($U_0'(-1) = 0$, $U_0' > 0$ on $(-1, 0]$); extends Lortz-class existence past uniform-flow small-vorticity [3, Thm. 1.2] and differs from non-symmetric Diophantine [5, Thm. 1.3] (unrefereed) and Beltrami [6]. |
| Corollary 1.2 | `new` | Zero-mean-elevation variant and standard Euler–capillary dimensional rescaling of Theorem 1.1 (cf. [5, (1.13)] for the scaling convention). |
| Theorem 1.3 | `new` | First sequence-level necessary condition (1.12) and non-existence for $U'(-d) \neq 0$ and strictly decreasing $U$ in the $h(q) = L_x^2/(2q^2) + C_0$ Lortz class of [2, Sec. 8.4.2]; strengthens [1, Thm. 3.1] within that class. |
| Proposition 1.4 | `generalization/refinement` | Lifts [1, Thm. 3.1] from $C^2$ curves of $C^2$ solutions with $U \in C^2$ to arbitrary converging sequences in flattened $C^1 \times C^2$ with $U \in C^1$, even when the streak dominates $\delta_n$. |
| Lemma 2.1 | `independent re-derivation / rigorous certification of known result` | Streamline closure and symmetry from [3, Sec. 1.2, Prop. 3.5] and [2, Sec. 8.4.2, p. 67], with explicit $\Lambda^\diamond$-periodicity of $I_{\mathbf{v}}$ and $F_{\mathrm{per}, \mathbf{v}}$ proved directly. |
| Proposition 2.2 | `new` | Exact circulation–travel-time identity and rescaled flattened $(\underline{\mathbf{m}}, V, \hat{R}, c_0)$ equivalence for $h(q) = L_x^2/(2q^2)$, built on the flattening of [3, Lemma 2.1, (2.7)]. |
| Lemma 2.3 | `independent re-derivation / rigorous certification of known result` | Rayleigh–Riccati ODE, subsolution, and uniqueness of $k_2^2$ from [1, Sec. 4.1, (4.8)–(4.16), Lemmas 4.1–4.2], re-proved for $U \in C^1$, plus elementary $K\coth K \le 1 + K^2/3$. |
| Proposition 2.4 | `new` | Closed-form parametric solution (1.9)–(1.10) of $E_0 = c_0 U^3$, threshold $z_* = \pi(8 - 3\sqrt{3})/12$, and $\kappa$-uniform $C^m$ bounds on $U_0, Q_{20}, Q_{(k_0, M)}, Q_{11}$. |
| Lemma 3.1 | `new` | Weak-form $L^2 \times H^1 \times H^2$ blow-up compactness around the $x$-averaged streak $U_n(y, z)$, using the flattened system [1, (2.2)–(2.5)] and kernel [1, (4.21)]. |
| Lemma 4.1 | `restatement of known/textbook result` | Standard integer-Sobolev trace, $H^2 \hookrightarrow C^0$, Banach algebra ($m \ge 3$), and binomial-series bounds on $\Omega^0$, proved directly with $\kappa$-tracking. |
| Lemma 4.2 | `restatement of known/textbook result` | Standard Fourier–ODE Neumann, flat-slab div-curl, and Neumann-series elliptic estimates on $\Omega^0$ (cf. [3, Sec. 3.1] in Hölder spaces), proved with $\kappa$-uniform constants where needed. |
| Lemma 4.3 | `generalization/refinement` | Standard Grönwall $H^m$ transport estimate specialized to closed-streamline $I_{\mathbf{v}}$ and $F_{\mathrm{per}, \mathbf{v}}$ with sharp leading constant $1 + C_{m,\kappa}\lVert \mathbf{v}\rVert_{H^m}$ (cf. [3, Sec. 3.2] in Hölder spaces). |
| Lemma 5.1 | `new` | Sharp $\kappa$-uniform decomposition of the linearized $V$-response giving contraction factor $\frac{100}{123} + C_m \kappa$ at $r = \frac{4}{5}$. |
| Lemma 5.2 | `new` | Dispersion parameters $(g, T)$ and uniform lower bound on the feedback-coupled multiplier $\mathcal{L}_{\mathrm{full}}$ on $\Lambda^{\diamond *}$ at $r = \frac{4}{5}$. |
| Proposition 5.3 | `new` | Two-norm Banach fixed point for the rescaled interior Lortz system, $\delta = 0$ $C^2$ regularity, and $H^{s-2}$ mixed-difference estimate. |
| Proposition 6.1 | `new` | Outer Lyapunov–Schmidt fixed point in $H^{s+1}/H^s$ via trace interpolation, avoiding Nash–Moser and fractional Sobolev spaces (cf. [3, Sec. 4] for uniform-flow reduction). |
| Lemma 7.1 | `new` | $\delta = 0$ $O(\varepsilon^2)$ expansion of $(V^{(0)}, \tilde\eta_\perp^{(0)})$ at $r = \frac{4}{5}$, giving $v_1 = -\frac{1350}{25559}$ and $e_1 = -\frac{331875}{4191676}$. |
| Lemma 7.2 | `new` | Two-dimensional ($\varepsilon = 0$) $\mathcal{S}_x$-parity bounds yielding $O(\delta^2)$ cancellation in $G_0(\bar{V}, \delta, 0)$ and $\lVert V_{\mathrm{2D}}^- \rVert_{L^2} \le C \kappa^2 \lvert\delta\rvert + C_\kappa \delta^2$. |
| Lemma 7.3 | `new` | $\mathcal{S}$-parity and mixed-difference bounds in the scaling $\bar{V} = \bar{V}_0 + \varepsilon^2 \nu$, $\delta = \varepsilon^2 \sigma$ (controlling $V^{\mathrm{ev}}, V^{\mathrm{odd}}, \mathbf{b}^{\mathrm{odd}}$, and $G_0$). |
| Lemma 7.4 | `new` | Green's-identity asymptotics for $(G_0, G_1)$ against $\chi_{20}$ and $\chi_{11}$, yielding $c_1 = \frac{2275}{3362}$, $c_2 = \frac{303750}{42964679}$, and $\sigma_* = -\frac{24300}{2325869}$. |

---

## 2. Exact Reformulation, Circulation Identity, and the Background Profile

### 2.1. Streamline closure and transport operators

**Lemma 2.1 (Streamline closure and symmetries).**
*Let $\mathbf{v} = (v_y, v_z) \in C^1(\mathbb{R}^2 \times [-d, 0]; \mathbb{R}^2)$ be $\Lambda$-periodic with $v_y$ of parity `oo`, $v_z$ of parity `oe`, and $v_z(x, y, -d) = v_z(x, y, 0) = 0$.*
1. *For every $(x, y, z) \in \mathbb{R}^2 \times [-d, 0]$, the ODE $\partial_t \Phi(t; x, y, z) = \mathbf{v}(t, \Phi(t; x, y, z))$, $\Phi(x; x, y, z) = (y, z)$, has a unique global solution $\Phi = (Y, Z) : \mathbb{R} \times \mathbb{R}^2 \times [-d, 0] \to \mathbb{R} \times [-d, 0]$, of class $C^k$ whenever $\mathbf{v} \in C^k$ ($k \ge 1$ or $k = \infty$). It satisfies the flow property $\Phi(t; t_1, \Phi(t_1; x, y, z)) = \Phi(t; x, y, z)$ and*
   $$
   \Phi(t + L_x; x, y, z) = \Phi(t; x, y, z), \qquad \Phi(-t; -x, y, z) = \Phi(t; x, y, z),
   $$
   $$
   \Phi(t; x, -y, z) = (-Y(t; x, y, z), Z(t; x, y, z)), \qquad \Phi(t; x, y + L_y, z) = \Phi(t; x, y, z) + (L_y, 0).
   $$
   *If $\mathbf{v}$ is $\Lambda^\diamond$-periodic, then $\Phi(t + L_x/2; x + L_x/2, y + L_y/2, z) = \Phi(t; x, y, z) + (L_y/2, 0)$.*
2. *For any $\Lambda$-periodic scalar $f \in C^1(\mathbb{R}^2 \times [-d, 0])$ of parity `ee`, define*
   $$
   F_{\mathbf{v}}[f](x, y, z) := \int_0^x f\big(t, \Phi(t; x, y, z)\big)\,dt, \qquad
   I_{\mathbf{v}}[f](x, y, z) := \int_0^{L_x} f\big(t, \Phi(t; x, y, z)\big)\,dt,
   $$
   $$
   F_{\mathrm{per}, \mathbf{v}}[f](x, y, z) := F_{\mathbf{v}}[f](x, y, z) - \frac{x}{L_x} I_{\mathbf{v}}[f](x, y, z).
   $$
   *Then $F_{\mathbf{v}}[f], I_{\mathbf{v}}[f], F_{\mathrm{per}, \mathbf{v}}[f] \in C^k$ whenever $\mathbf{v}, f \in C^k$. Writing $D_{\mathbf{v}} := \partial_x + v_y \partial_y + v_z \partial_z$, we have*
   $$
   D_{\mathbf{v}} F_{\mathbf{v}}[f] = f, \qquad D_{\mathbf{v}} I_{\mathbf{v}}[f] = 0, \qquad D_{\mathbf{v}} F_{\mathrm{per}, \mathbf{v}}[f] = f - \frac{I_{\mathbf{v}}[f]}{L_x},
   $$
   *with $F_{\mathbf{v}}[f]|_{x=0} = F_{\mathrm{per}, \mathbf{v}}[f]|_{x=0} = 0$, $I_{\mathbf{v}}[f](0, y, z) = F_{\mathbf{v}}[f](L_x, y, z)$, and $F_{\mathbf{v}}[f](x + L_x, y, z) - F_{\mathbf{v}}[f](x, y, z) = I_{\mathbf{v}}[f](x, y, z)$. Moreover, $I_{\mathbf{v}}[f]$ is $\Lambda$-periodic of parity `ee`, $F_{\mathrm{per}, \mathbf{v}}[f]$ is $\Lambda$-periodic of parity `oe`, and both are $\Lambda^\diamond$-periodic whenever $\mathbf{v}$ and $f$ are $\Lambda^\diamond$-periodic.*

*Proof.*
(1) Since $\mathbf{v}$ is bounded and globally Lipschitz on $\mathbb{R}^2 \times [-d, 0]$ (by $\Lambda$-periodicity and $C^1$ regularity) and $v_z = 0$ on $z \in \{-d, 0\}$, extending $\mathbf{v}$ by $v_y(t, y, z) := v_y(t, y, 0)$, $v_z := 0$ for $z > 0$ (and similarly for $z < -d$) preserves Lipschitz continuity and leaves $\{z = -d\}$ and $\{z = 0\}$ invariant; by Picard–Lindelöf uniqueness, trajectories starting in $\mathbb{R} \times [-d, 0]$ remain in $\mathbb{R} \times [-d, 0]$ for all $t \in \mathbb{R}$, and standard $C^k$ dependence on initial data (using a $C^k$ extension of $\mathbf{v}$ across $z = -d, 0$, which preserves the invariant planes) yields $\Phi \in C^k$.

Since $\mathbf{v}(-t, \cdot) = -\mathbf{v}(t, \cdot)$, the curve $t \mapsto \Phi(-t; -x, y, z)$ satisfies $\partial_t [\Phi(-t; -x, y, z)] = -\mathbf{v}(-t, \Phi(-t; -x, y, z)) = \mathbf{v}(t, \Phi(-t; -x, y, z))$ and equals $(y, z)$ at $t = x$, giving $\Phi(-t; -x, y, z) = \Phi(t; x, y, z)$ by uniqueness. At $x = 0$, $\Phi(-t; 0, y_0, z_0) = \Phi(t; 0, y_0, z_0)$. Likewise, $\mathbf{v}(L_x - t, \cdot) = \mathbf{v}(-t, \cdot) = -\mathbf{v}(t, \cdot)$, so $t \mapsto \Phi(L_x - t; 0, y_0, z_0)$ solves the same ODE and agrees with $\Phi(t; 0, y_0, z_0)$ at $t = L_x/2$; hence $\Phi(L_x - t; 0, y_0, z_0) = \Phi(t; 0, y_0, z_0)$. Replacing $t$ by $-t$ gives $\Phi(t + L_x; 0, y_0, z_0) = \Phi(-t; 0, y_0, z_0) = \Phi(t; 0, y_0, z_0)$. For general $(x, y, z)$, setting $(y_0, z_0) := \Phi(0; x, y, z)$ and applying the flow property yields $\Phi(t + L_x; x, y, z) = \Phi(t; x, y, z)$. The $y$-reflection, $L_y$-periodicity, and $\Lambda^\diamond$-shift identities follow directly from ODE uniqueness and the corresponding symmetries of $\mathbf{v}$. Also note $\Phi(t; x + L_x, y, z) = \Phi(t; x, y, z)$ because $\Phi(x + L_x; x, y, z) = \Phi(x; x, y, z) = (y, z)$.

(2) Differentiating $\Phi(t; s, \Phi(s; x, y, z)) = \Phi(t; x, y, z)$ at $s = x$ gives $D_{\mathbf{v}} \Phi(t; x, y, z) = 0$ for every fixed $t$. Applying $D_{\mathbf{v}}$ under the integral sign yields $D_{\mathbf{v}} F_{\mathbf{v}}[f] = f(x, \Phi(x; x, y, z)) = f(x, y, z)$, $D_{\mathbf{v}} I_{\mathbf{v}}[f] = 0$, and $D_{\mathbf{v}} F_{\mathrm{per}, \mathbf{v}}[f] = f - I_{\mathbf{v}}[f]/L_x$. Since $t \mapsto f(t, \Phi(t; x, y, z))$ is $L_x$-periodic and $\Phi(t; x + L_x, y, z) = \Phi(t; x, y, z)$, we have $I_{\mathbf{v}}[f](x + L_x, y, z) = I_{\mathbf{v}}[f](x, y, z)$, $F_{\mathbf{v}}[f](L_x, y, z) = \int_0^{L_x} f(t, \Phi(t; L_x, y, z))\,dt = I_{\mathbf{v}}[f](0, y, z)$, and $F_{\mathbf{v}}[f](x + L_x, y, z) - F_{\mathbf{v}}[f](x, y, z) = \int_x^{x+L_x} f(t, \Phi(t; x, y, z))\,dt = I_{\mathbf{v}}[f](x, y, z)$, so $F_{\mathrm{per}, \mathbf{v}}[f]$ is $L_x$-periodic. Substituting $t = -u$ and using $f(-u, \cdot) = f(u, \cdot)$ and $\Phi(-u; -x, y, z) = \Phi(u; x, y, z)$ gives $F_{\mathbf{v}}[f](-x, y, z) = -F_{\mathbf{v}}[f](x, y, z)$ and $I_{\mathbf{v}}[f](-x, y, z) = \int_{-L_x}^0 f(u, \Phi(u; x, y, z))\,du = I_{\mathbf{v}}[f](x, y, z)$. Evenness and $L_y$-periodicity in $y$ follow immediately from (1). Hence $F_{\mathrm{per}, \mathbf{v}}[f]$ is odd and $L_x$-periodic in $x$, which implies $F_{\mathrm{per}, \mathbf{v}}[f](L_x/2, y, z) = -F_{\mathrm{per}, \mathbf{v}}[f](-L_x/2, y, z) = -F_{\mathrm{per}, \mathbf{v}}[f](L_x/2, y, z) = 0$. Finally, if $\mathbf{v}$ and $f$ are $\Lambda^\diamond$-periodic, substituting $t = u + L_x/2$ gives
$$
I_{\mathbf{v}}[f]\!\left(x + \frac{L_x}{2}, y + \frac{L_y}{2}, z\right) = \int_{-L_x/2}^{L_x/2} f\big(u, \Phi(u; x, y, z)\big)\,du = I_{\mathbf{v}}[f](x, y, z),
$$
and, setting $g := f - I_{\mathbf{v}}[f]/L_x$ (so $g(t, \Phi(t; x, y, z)) = f(t, \Phi(t; x, y, z)) - I_{\mathbf{v}}[f](x, y, z)/L_x$),
$$
F_{\mathrm{per}, \mathbf{v}}[f]\!\left(x + \frac{L_x}{2}, y + \frac{L_y}{2}, z\right)
= F_{\mathrm{per}, \mathbf{v}}[f]\!\left(\frac{L_x}{2}, \Phi\!\left(\frac{L_x}{2}; x + \frac{L_x}{2}, y + \frac{L_y}{2}, z\right)\right)
+ \int_0^x g\big(u, \Phi(u; x, y, z)\big)\,du
= F_{\mathrm{per}, \mathbf{v}}[f](x, y, z),
$$
since the first term vanishes. $\square$

### 2.2. Circulation–travel-time identity and rescaled flattened reformulation

For $\eta \in C^2(\mathbb{R}^2)$ with $\eta > -d$, recall (1.7) and define the symmetric positive-definite matrix
$$
G[\eta] := \rho J^{-1} J^{-\top} =
\begin{pmatrix}
\rho & 0 & -\partial_x \varphi \\
0 & \rho & -\partial_y \varphi \\
-\partial_x \varphi & -\partial_y \varphi & \rho^{-1}(1 + (\partial_x \varphi)^2 + (\partial_y \varphi)^2)
\end{pmatrix}, \qquad
J^{-\top} =
\begin{pmatrix}
1 & 0 & -\rho^{-1}\partial_x \varphi \\
0 & 1 & -\rho^{-1}\partial_y \varphi \\
0 & 0 & \rho^{-1}
\end{pmatrix}. \tag{2.1}
$$
Direct differentiation (verified symbolically in `verify.py`, Section 1) gives, for any $C^1$ scalar $f$ and vector field $\mathbf{w}$ on $\overline{\Omega^\eta}$ with $\bar{f} := f \circ \Pi_\eta$ and $\mathbf{w}_p := \mathbf{w} \circ \Pi_\eta$:
$$
(\nabla f) \circ \Pi_\eta = J^{-\top} \nabla \bar{f}, \qquad
\nabla \cdot (\rho J^{-1} \mathbf{w}_p) = \rho \, (\nabla \cdot \mathbf{w}) \circ \Pi_\eta, \qquad
(\rho J^{-1} \mathbf{w}_p) \cdot \nabla \bar{f} = \rho \, (\mathbf{w} \cdot \nabla f) \circ \Pi_\eta, \tag{2.2}
$$
together with $J^\top \mathbf{e}_1 = \mathbf{e}_1$ and $\rho J^{-1} \mathbf{e}_1 = (\rho, 0, -\partial_x \varphi)^\top$ (which is divergence-free since $\partial_x \rho = \partial_x \eta / d = \partial_z \partial_x \varphi$).

**Proposition 2.2 (Circulation identity and rescaled flattened Lortz system).**
*(a) (Exact circulation–travel-time identity.) Let $(\mathbf{u}, \eta) \in C^2(\overline{\Omega^\eta}; \mathbb{R}^3) \times C^2(\mathbb{R}^2)$ be $(+)$-symmetric and $\Lambda$-periodic, with $\eta > -d$, $\inf u_1 > 0$, and (1.3)–(1.4) satisfied. Let $\tau, q$ be the travel-time functions of $\mathbf{u}$ (which satisfy $\tau, q \in C^2(\Omega^\eta) \cap C^1(\overline{\Omega^\eta})$), and set $V := L_x / q$. Suppose $W = \mathbb{R}^2 \times (z_1, z_2) \subset \Omega^\eta$ is a horizontal slab on which $\nabla \times \mathbf{u} = -(L_x^2 / q^3) \nabla q \times \nabla \tau$. Then there exists a constant $C_\Gamma \in \mathbb{R}$ such that for every $\mathbf{x} \in W$ whose entire streamline $\gamma : [0, q(\mathbf{x})] \to \Omega^\eta$ ($\dot\gamma = \mathbf{u}(\gamma)$, $\gamma(0) = \mathbf{x}$) lies in $W$,*
$$
\int_0^{q(\mathbf{x})} \big|\mathbf{u}(\gamma(t)) - V(\gamma(t)) \mathbf{e}_1\big|^2 \, dt = C_\Gamma. \tag{2.3}
$$
*(b) (Sufficiency of the rescaled flattened system.) Let $\delta \in \mathbb{R} \setminus \{0\}$, $c_0, Q, a_0 \in \mathbb{R}$, let $\tilde\eta \in C^3(\mathbb{R}^2)$ be $\Lambda^\diamond$-periodic of parity `ee`, and set $\eta := a_0 + \delta \tilde\eta$ with $\eta > -d$. Suppose $V, \hat{R} \in C^2(\overline{\Omega^0})$ and $\underline{\mathbf{m}} \in C^2(\overline{\Omega^0}; \mathbb{R}^3)$ are $\Lambda^\diamond$-periodic, with $V$ of parity `ee`, $\hat{R}$ of parity `oe`, $\underline{\mathbf{m}}$ of parity (`ee`, `oo`, `oe`), and $V > 0$ on $\overline{\Omega^0}$. Set*
$$
\mathbf{m}_p := J^{-\top} \underline{\mathbf{m}}, \qquad
\bar{\mathbf{u}} := V \begin{pmatrix} \rho \\ 0 \\ -\partial_x \varphi \end{pmatrix} + \frac{\delta}{V} G[\eta] \underline{\mathbf{m}}, \qquad
u_{1, p} := \frac{\bar{u}_1}{\rho} = V + \frac{\delta m_{p, 1}}{V},
$$
*assume $u_{1, p} > 0$ on $\overline{\Omega^0}$, and set $\mathbf{v} := (\bar{u}_2 / \bar{u}_1, \bar{u}_3 / \bar{u}_1)$. Assume that:*
- *(S1) $\nabla \cdot (V^{-2} G[\eta] \underline{\mathbf{m}}) = 0$ in $\Omega^0$;*
- *(S2) $\nabla \times \underline{\mathbf{m}} = \delta \nabla V \times (\nabla \hat{R} + c_0 \mathbf{e}_1)$ in $\Omega^0$;*
- *(S3) $(V^{-2} G[\eta] \underline{\mathbf{m}})_3 = 0$ on $z = -d$ and $(V^{-2} G[\eta] \underline{\mathbf{m}})_3 = \partial_x \tilde\eta$ on $z = 0$;*
- *(S4) $\langle \underline{m}_1 - \delta V (\partial_x \hat{R} + c_0) \rangle_{\Omega^0} = 0$;*
- *(S5) $c_0 > 0$ and $c_0 V^3 = L_x^{-1} I_{\mathbf{v}}[|\mathbf{m}_p|^2 V / u_{1, p}]$ on $\overline{\Omega^0}$;*
- *(S6) $\hat{R} = F_{\mathrm{per}, \mathbf{v}}[|\mathbf{m}_p|^2 / (V^2 u_{1, p})]$ on $\overline{\Omega^0}$;*
- *(S7) $g \eta - T \mathcal{H}(\eta) + \delta m_{p, 1}|_{z=0} + \frac{\delta^2}{2} (|\mathbf{m}_p|^2 / V^2)|_{z=0} = Q$ on $\mathbb{R}^2$.*

*Define on $\overline{\Omega^\eta}$ (via $\Pi_\eta^{-1}$) the fields $V_{\mathrm{ph}} := V \circ \Pi_\eta^{-1}$, $\mathbf{m}_{\mathrm{ph}} := \mathbf{m}_p \circ \Pi_\eta^{-1}$, $\mathbf{u} := V_{\mathrm{ph}} \mathbf{e}_1 + \delta \mathbf{m}_{\mathrm{ph}} / V_{\mathrm{ph}}$, and $p(\mathbf{x}) := \frac{1}{2} V_{\mathrm{ph}}(\mathbf{x})^2 + Q - \frac{1}{2}|\mathbf{u}(\mathbf{x})|^2 - g z$. Then $(\mathbf{u}, p, \eta)$ is a $(+)$-symmetric, $\Lambda^\diamond$-periodic classical solution of (1.1)–(1.5) and (1.6) with $h(q) := L_x^2/(2q^2)$ on $(0, \infty)$, $u_1 > 0$, $q = L_x / V_{\mathrm{ph}}$, and $\frac{1}{2}|\mathbf{u}|^2 + p + gz = h(q) + Q$. Moreover, if $V, \hat{R}, \underline{\mathbf{m}} \in C^k(\overline{\Omega^0})$ and $\eta \in C^{k+1}(\mathbb{R}^2)$ for some $k \ge 2$, then $\mathbf{u}, p, \tau, q \in C^k(\overline{\Omega^\eta})$.*

*Proof.*
(a) Applying Lemma 2.1 to the flattened velocity $\bar{\mathbf{u}} = \rho J^{-1}(\mathbf{u} \circ \Pi_\eta) \in C^1(\overline{\Omega^0}; \mathbb{R}^3)$ (which satisfies $\bar{u}_1 = \rho (u_1 \circ \Pi_\eta) > 0$ and $\bar{u}_3 = 0$ on $z = -d, 0$ by (1.3)–(1.4)) shows that $\tau \circ \Pi_\eta = F_{\mathbf{v}}[1/(u_1 \circ \Pi_\eta)] \in C^1$, $q \circ \Pi_\eta = I_{\mathbf{v}}[1/(u_1 \circ \Pi_\eta)] \in C^1$ is $\Lambda$-periodic and `ee`, $\mathbf{u} \cdot \nabla q = 0$, every physical streamline starting at $\mathbf{x} \in \overline{\Omega^\eta}$ arrives at $\mathbf{x} + L_x \mathbf{e}_1$ at time $q(\mathbf{x})$, and streamlines starting in the open domain $\Omega^\eta$ remain in $\Omega^\eta$ for all time (since $\{z = -d\}$ and $\{z = 0\}$ are invariant for $\mathbf{v}$). On the open domain $\Omega^\eta$, the physical ODE $\partial_t \Phi_{\mathrm{ph}} = (u_2/u_1, u_3/u_1)(t, \Phi_{\mathrm{ph}})$, $\Phi_{\mathrm{ph}}(x; x, y, z) = (y, z)$, has $C^2$ right-hand side and leaves $\Omega^\eta$ invariant, so $C^2$ dependence on initial data yields $\tau(\mathbf{x}) = \int_0^x u_1(t, \Phi_{\mathrm{ph}}(t; \mathbf{x}))^{-1}\,dt \in C^2(\Omega^\eta)$ and $q \in C^2(\Omega^\eta)$. Set $\Theta := V \tau \in C^2(\Omega^\eta) \cap C^1(\overline{\Omega^\eta})$. Then $\Theta(\mathbf{x} + L_x \mathbf{e}_1) - \Theta(\mathbf{x}) = V(\mathbf{x}) q(\mathbf{x}) = L_x$, so $\nabla \Theta$ is $\Lambda$-periodic, and $\mathbf{u} \cdot \nabla \Theta = V (\mathbf{u} \cdot \nabla \tau) + \tau (\mathbf{u} \cdot \nabla V) = V$. On $W$, since $V \nabla V = \nabla(\frac{1}{2} V^2) = -(L_x^2/q^3)\nabla q$,
$$
\nabla \times (V \nabla \Theta) = \nabla V \times \nabla(V \tau) = V \nabla V \times \nabla \tau = -\frac{L_x^2}{q^3} \nabla q \times \nabla \tau = \nabla \times \mathbf{u}.
$$
Hence $\mathbf{f} := \mathbf{u} - V \nabla \Theta \in C^1(W; \mathbb{R}^3)$ is curl-free, $\Lambda$-periodic, and has parity (`ee`, `oo`, `oe`) (as $\Theta$ is `oe`). Define $\Psi(x, y, z) := \int_0^x f_1(t, y, z)\,dt$ on $W$. Since $f_2(0, y, z) = f_3(0, y, z) = 0$ and $\partial_y f_1 = \partial_x f_2$, $\partial_z f_1 = \partial_x f_3$, we have $\nabla \Psi = \mathbf{f}$ on $W$. Moreover, $\nabla[\Psi(\mathbf{x} + L_x \mathbf{e}_1) - \Psi(\mathbf{x})] = \mathbf{f}(\mathbf{x} + L_x \mathbf{e}_1) - \mathbf{f}(\mathbf{x}) = 0$ on the connected set $W$, so $\Psi(\mathbf{x} + L_x \mathbf{e}_1) - \Psi(\mathbf{x}) = C_\Gamma$ for a constant $C_\Gamma \in \mathbb{R}$. For any $\mathbf{x} \in W$ whose streamline $\gamma([0, q(\mathbf{x})]) \subset W$, $V(\gamma(t)) \equiv V(\mathbf{x})$ and $\int_0^{q(\mathbf{x})} u_1(\gamma(t))\,dt = \gamma_1(q(\mathbf{x})) - \gamma_1(0) = L_x = V(\mathbf{x}) q(\mathbf{x})$, so
$$
C_\Gamma = \int_0^{q(\mathbf{x})} \mathbf{f}(\gamma(t)) \cdot \mathbf{u}(\gamma(t))\,dt
= \int_0^{q(\mathbf{x})} \big(|\mathbf{u}|^2 - V^2\big)(\gamma(t))\,dt
= \int_0^{q(\mathbf{x})} \big(|\mathbf{u}|^2 - 2 V u_1 + V^2\big)(\gamma(t))\,dt,
$$
which equals (2.3).

(b) Assume $V, \hat{R}, \underline{\mathbf{m}} \in C^k(\overline{\Omega^0})$ and $\eta \in C^{k+1}(\mathbb{R}^2)$ with $k \ge 2$. Since $\rho = 1 + \eta/d > 0$, $\Pi_\eta$ is a $C^{k+1}$ diffeomorphism onto $\overline{\Omega^\eta}$ with $J, J^{-\top}, G[\eta] \in C^k$, so $\mathbf{u}, p, V_{\mathrm{ph}}, \mathbf{m}_{\mathrm{ph}} \in C^k(\overline{\Omega^\eta})$ and $\hat{R}_{\mathrm{ph}} := \hat{R} \circ \Pi_\eta^{-1} \in C^k(\overline{\Omega^\eta})$. By (2.1), $\rho J^{-1}(\mathbf{u} \circ \Pi_\eta) = \bar{\mathbf{u}}$, so $u_1 \circ \Pi_\eta = u_{1, p} > 0$. Since $\partial_x \varphi = \delta (1 + z/d) \partial_x \tilde\eta$, (S3) gives $\bar{u}_3 = V\big(-\partial_x \varphi + \delta (V^{-2} G[\eta] \underline{\mathbf{m}})_3\big) = 0$ on $z = -d$ and $z = 0$. Using $\bar{u}_3 = u_3 \circ \Pi_\eta - (u_1 \circ \Pi_\eta)\partial_x \varphi - (u_2 \circ \Pi_\eta)\partial_y \varphi$, this yields (1.3) and (1.4), and also $v_z|_{z=-d, 0} = 0$. Checking parities of $\varphi$ (`ee`), $\partial_x \varphi$ (`oe`), $\partial_y \varphi$ (`eo`), and $\rho$ (`ee`) shows that $\mathbf{m}_p$ and $\bar{\mathbf{u}}$ are (`ee`, `oo`, `oe`), $\mathbf{v}$ is (`oo`, `oe`), and $(\mathbf{u}, p, \eta)$ is $(+)$-symmetric and $\Lambda^\diamond$-periodic.

By (S5) and Lemma 2.1(2), $D_{\mathbf{v}}(c_0 V^3) = 0$; since $c_0 > 0$ and $V > 0$, $D_{\mathbf{v}} V = 0$. Multiplying by $\bar{u}_1$ and using (2.2) gives $\mathbf{u} \cdot \nabla V_{\mathrm{ph}} = 0$. Moreover, $V(t, \Phi(t; x, y, z)) = V(x, y, z)$ along every streamline of $\mathbf{v}$, so by (S5),
$$
\frac{1}{L_x} I_{\mathbf{v}}\!\left[\frac{|\mathbf{m}_p|^2}{V^2 u_{1, p}}\right] = \frac{1}{V^3 L_x} I_{\mathbf{v}}\!\left[\frac{|\mathbf{m}_p|^2 V}{u_{1, p}}\right] = c_0.
$$
Hence (S6) and Lemma 2.1(2) give $D_{\mathbf{v}} \hat{R} = |\mathbf{m}_p|^2 / (V^2 u_{1, p}) - c_0$. Multiplying by $u_{1, p} = \bar{u}_1 / \rho$ and using (2.2) yields $\mathbf{u} \cdot \nabla \hat{R}_{\mathrm{ph}} = |\mathbf{m}_{\mathrm{ph}}|^2 / V_{\mathrm{ph}}^2 - c_0 u_1$.

For (1.2), note that $\bar{\mathbf{u}} / V = \rho J^{-1} \mathbf{e}_1 + \delta V^{-2} G[\eta] \underline{\mathbf{m}}$ is divergence-free by (S1) and $\nabla \cdot (\rho J^{-1} \mathbf{e}_1) = 0$. Thus $\nabla \cdot \bar{\mathbf{u}} = V \nabla \cdot (\bar{\mathbf{u}}/V) + (\bar{\mathbf{u}} \cdot \nabla V)/V = 0$, and (2.2) gives $\nabla \cdot \mathbf{u} = 0$.

Next, set $\mathbf{a} := \underline{\mathbf{m}} - \delta V (\nabla \hat{R} + c_0 \mathbf{e}_1) \in C^{k-1}(\overline{\Omega^0}; \mathbb{R}^3)$. Then $\mathbf{a}$ is $\Lambda^\diamond$-periodic of parity (`ee`, `oo`, `oe`), and $\nabla \times \mathbf{a} = 0$ by (S2) (since $\hat{R} \in C^2$). Define $\bar\chi(x, y, z) := \int_0^x a_1(t, y, z)\,dt$. Since $a_2(0, y, z) = a_3(0, y, z) = 0$ and $\partial_y a_1 = \partial_x a_2$, $\partial_z a_1 = \partial_x a_3$, we obtain $\nabla \bar\chi = \mathbf{a} \in C^{k-1}$, hence $\bar\chi \in C^k(\overline{\Omega^0})$, with $\bar\chi|_{x=0} = 0$, $\bar\chi$ of parity `oe`, and $L_y$-periodic. The function $P(y, z) := \bar\chi(x + L_x, y, z) - \bar\chi(x, y, z) = \int_0^{L_x} a_1(t, y, z)\,dt$ satisfies $\partial_y P = \int_0^{L_x} \partial_x a_2\,dt = 0$ and $\partial_z P = \int_0^{L_x} \partial_x a_3\,dt = 0$, so $P$ is constant and equals $L_x \langle a_1 \rangle_{\Omega^0} = 0$ by (S4). Thus $\bar\chi$ is $\Lambda$-periodic (and in fact $\Lambda^\diamond$-periodic since $\bar\chi|_{x=L_x/2} = 0$).

Set $\chi_{\mathrm{ph}} := \bar\chi \circ \Pi_\eta^{-1} \in C^k(\overline{\Omega^\eta})$ and $\mu_0 := c_0 \delta^2$. Applying $J^{-\top}$ to $\underline{\mathbf{m}} = \nabla \bar\chi + \delta V (\nabla \hat{R} + c_0 \mathbf{e}_1)$ and using (2.2) and $J^{-\top} \mathbf{e}_1 = \mathbf{e}_1$ gives $\mathbf{m}_{\mathrm{ph}} = \nabla \chi_{\mathrm{ph}} + \delta V_{\mathrm{ph}} (\nabla \hat{R}_{\mathrm{ph}} + c_0 \mathbf{e}_1)$, so $\mathbf{w} := \mathbf{u} - V_{\mathrm{ph}} \mathbf{e}_1 = \delta \mathbf{m}_{\mathrm{ph}} / V_{\mathrm{ph}}$ satisfies
$$
\mathbf{w} = \frac{\delta}{V_{\mathrm{ph}}} \nabla \chi_{\mathrm{ph}} + \delta^2 \nabla \hat{R}_{\mathrm{ph}} + \mu_0 \mathbf{e}_1.
$$
Taking the inner product with $\mathbf{u} = V_{\mathrm{ph}} \mathbf{e}_1 + \mathbf{w}$ and substituting $\delta^2 \mathbf{u} \cdot \nabla \hat{R}_{\mathrm{ph}} + \mu_0 u_1 = |\mathbf{w}|^2$ gives
$$
V_{\mathrm{ph}} w_1 + |\mathbf{w}|^2 = \frac{\delta}{V_{\mathrm{ph}}} (\mathbf{u} \cdot \nabla \chi_{\mathrm{ph}}) + |\mathbf{w}|^2
\implies \frac{\delta}{V_{\mathrm{ph}}^2} (\mathbf{u} \cdot \nabla \chi_{\mathrm{ph}}) = w_1 = u_1 - V_{\mathrm{ph}}.
$$
Define $\Theta_{\mathrm{ph}}(\mathbf{x}) := x - \delta \chi_{\mathrm{ph}}(\mathbf{x}) / V_{\mathrm{ph}}(\mathbf{x})^2$ and $\tau(\mathbf{x}) := \Theta_{\mathrm{ph}}(\mathbf{x}) / V_{\mathrm{ph}}(\mathbf{x})$, both in $C^k(\overline{\Omega^\eta})$. Using $\mathbf{u} \cdot \nabla V_{\mathrm{ph}} = 0$, we obtain $\mathbf{u} \cdot \nabla \Theta_{\mathrm{ph}} = u_1 - (u_1 - V_{\mathrm{ph}}) = V_{\mathrm{ph}}$, hence $\mathbf{u} \cdot \nabla \tau = 1$. Since $\chi_{\mathrm{ph}}|_{x=0} = 0$, $\tau|_{x=0} = 0$, so $\tau$ is the unique travel time from $\{x = 0\}$. Since $\chi_{\mathrm{ph}}$ and $V_{\mathrm{ph}}$ are $L_x$-periodic in $x$, $q(\mathbf{x}) = \tau(\mathbf{x} + L_x \mathbf{e}_1) - \tau(\mathbf{x}) = L_x / V_{\mathrm{ph}}(\mathbf{x}) \in C^k(\overline{\Omega^\eta})$ (and by Lemma 2.1(1) this is the travel time along the streamline from $\mathbf{x}$ to $\mathbf{x} + L_x \mathbf{e}_1$). Taking the curl of $\mathbf{u} = V_{\mathrm{ph}} \mathbf{e}_1 + \mathbf{w}$ (since $\chi_{\mathrm{ph}}, \hat{R}_{\mathrm{ph}} \in C^2$) yields
$$
\nabla \times \mathbf{u} = \nabla V_{\mathrm{ph}} \times \mathbf{e}_1 - \frac{\delta}{V_{\mathrm{ph}}^2} \nabla V_{\mathrm{ph}} \times \nabla \chi_{\mathrm{ph}}
= \nabla V_{\mathrm{ph}} \times \nabla \Theta_{\mathrm{ph}}
= V_{\mathrm{ph}} \nabla V_{\mathrm{ph}} \times \nabla \tau
= \nabla h(q) \times \nabla \tau,
$$
proving (1.6) since $h(q) = L_x^2/(2q^2) = \frac{1}{2} V_{\mathrm{ph}}^2$. Next, $\mathbf{u} \times (\nabla \times \mathbf{u}) = (\mathbf{u} \cdot \nabla \tau)\nabla h(q) - (\mathbf{u} \cdot \nabla h(q))\nabla \tau = \nabla(\frac{1}{2} V_{\mathrm{ph}}^2)$. By the Lamb identity $(\mathbf{u} \cdot \nabla)\mathbf{u} + \mathbf{u} \times (\nabla \times \mathbf{u}) = \nabla(\frac{1}{2}|\mathbf{u}|^2)$, we have $(\mathbf{u} \cdot \nabla)\mathbf{u} + \nabla p + g \mathbf{e}_3 = 0$, proving (1.1). Finally, $\frac{1}{2}(|\mathbf{u}|^2 - V_{\mathrm{ph}}^2) = V_{\mathrm{ph}} w_1 + \frac{1}{2}|\mathbf{w}|^2 = \delta m_{\mathrm{ph}, 1} + \frac{\delta^2}{2}|\mathbf{m}_{\mathrm{ph}}|^2 / V_{\mathrm{ph}}^2$, so on $S^\eta$ we have $p + T \mathcal{H}(\eta) = Q - g\eta - \delta m_{p, 1}|_{z=0} - \frac{\delta^2}{2}(|\mathbf{m}_p|^2/V^2)|_{z=0} + T \mathcal{H}(\eta) = 0$ by (S7), proving (1.5). $\square$

### 2.3. The Rayleigh–Riccati ODE and the exact background profile

**Lemma 2.3 (Rayleigh–Riccati ODE and dispersion properties).**
*Let $d > 0$ and let $U \in C^1([-d, 0])$ satisfy $U > 0$ on $[-d, 0]$. For every $\mathbf{k} = (k_1, k_2) \in \mathbb{R}^2 \setminus \{0\}$, set $K := |\mathbf{k}| > 0$.*
1. *The linear ODE $(U^{-2} \phi')' = K^2 U^{-2} \phi$ with $\phi(-d) = 1$, $\phi'(-d) = 0$ has a unique solution $\phi \in C^2([-d, 0])$, satisfying $\phi \ge 1$ on $[-d, 0]$ and $\phi' > 0$ on $(-d, 0]$. Its logarithmic derivative $q_{\mathbf{k}} := \phi'/\phi \in C^1([-d, 0])$ is the unique solution of $q_{\mathbf{k}}' = 2(U'/U) q_{\mathbf{k}} + K^2 - q_{\mathbf{k}}^2$, $q_{\mathbf{k}}(-d) = 0$, and satisfies $q_{\mathbf{k}} > 0$ on $(-d, 0]$. The function $Q_{\mathbf{k}} \in C^2([-d, 0])$ in (1.8) is the unique solution of $(U^{-2} Q')' = K^2 U^{-2} Q$ with $Q'(-d) = 0$ and $U(0)^{-2} Q'(0) = k_1^2$.*
2. *With $m_- := \min_{[-d, 0]} (U'/U)$ and $\alpha_- := \sqrt{m_-^2 + K^2}$, we have*
   $$
   q_{\mathbf{k}}(z) \ge \ell_K(z) := \frac{K^2 \tanh(\alpha_-(z + d))}{\alpha_- - m_- \tanh(\alpha_-(z + d))} \qquad \text{for all } z \in [-d, 0].
   $$
   *In particular, $\liminf_{K \to \infty} q_{\mathbf{k}}(0)/K \ge 1$, so for any $g, T > 0$ the set $N(U)$ is finite and every $\mathbf{k} \in N(U)$ has $k_1 \neq 0$. If $U' \ge 0$ on $[-d, 0]$, then $q_{\mathbf{k}}(0) \ge K \tanh(Kd)$.*
3. *For $0 < K_1 < K_2$, the corresponding Riccati solutions satisfy $q_{K_1}(0) < q_{K_2}(0)$. Hence if $\mathbf{k}, \mathbf{l} \in N(U)$ have $k_1^2 = l_1^2$, then $k_2^2 = l_2^2$.*
4. *For all $K > 0$, $K \coth K \le 1 + \frac{1}{3} K^2$.*

*Proof.*
(1) Rewrite the ODE as the linear first-order system $\phi' = U^2 \psi$, $\psi' = K^2 U^{-2} \phi$ with continuous coefficients, $\phi(-d) = 1$, $\psi(-d) = 0$. It has a unique solution $(\phi, \psi) \in C^1([-d, 0])^2$, and since $U \in C^1$, $\phi \in C^2([-d, 0])$. On $[-d, 0]$, if $\phi$ remained positive on $[-d, z_0)$, then $\psi(z) = \int_{-d}^z K^2 U^{-2} \phi > 0$ for $z \in (-d, z_0]$, so $\phi' > 0$ and $\phi(z_0) \ge 1$; hence $\phi \ge 1$ on $[-d, 0]$ and $\phi' > 0$ on $(-d, 0]$. Thus $q_{\mathbf{k}} = \phi'/\phi \in C^1([-d, 0])$ solves the Riccati ODE, and uniqueness follows from Picard–Lindelöf. Since $\phi'(0) > 0$, $Q_{\mathbf{k}} = (k_1^2 U(0)^2 / \phi'(0)) \phi$ is the unique solution of the stated Neumann problem (any solution with $Q'(-d) = 0$ is a scalar multiple of $\phi$).

(2) Since $\alpha_- > |m_-|$ and $|\tanh| < 1$, the denominator of $\ell_K$ is strictly positive, $\ell_K(-d) = 0$, $\ell_K \ge 0$, and direct differentiation gives $\ell_K' = 2 m_- \ell_K + K^2 - \ell_K^2$. For $w := q_{\mathbf{k}} - \ell_K$, we have $w(-d) = 0$ and $w' - (2 m_- - q_{\mathbf{k}} - \ell_K) w = 2(U'/U - m_-) q_{\mathbf{k}} \ge 0$. Multiplying by the positive integrating factor $\exp(-\int_{-d}^z (2 m_- - q_{\mathbf{k}} - \ell_K)\,dt)$ yields $w \ge 0$ on $[-d, 0]$. Dividing $\ell_K(0)$ by $K$ gives $\lim_{K \to \infty} \ell_K(0)/K = 1$. Since $N_0(\mathbf{k}) = 0 < g + T K^2$ when $k_1 = 0$, and $N_0(\mathbf{k}) \le U(0)^2 K^2 / q_{\mathbf{k}}(0) = O(K)$ while $g + T K^2 \ge T K^2$ as $K \to \infty$, $N(U)$ is finite and contains no mode with $k_1 = 0$. When $U' \ge 0$, we may replace $m_-$ by $0$, giving $\ell_K(0) = K \tanh(Kd)$.

(3) For $w := q_{K_2} - q_{K_1}$, $w(-d) = 0$ and $w' - (2 U'/U - q_{K_1} - q_{K_2}) w = K_2^2 - K_1^2 > 0$, so the same integrating factor gives $w(0) > 0$. Thus for fixed $k_1 \neq 0$, $k_2^2 \mapsto q_{(k_1, k_2)}(0)$ is strictly increasing while $k_2^2 \mapsto k_1^2 U(0)^2 / (g + T(k_1^2 + k_2^2))$ is strictly decreasing, forcing $k_2^2 = l_2^2$.

(4) Comparing power series of $(1 + \frac{1}{3} K^2)\frac{\sinh K}{K}$ and $\cosh K$, the $K^0$ terms are both $1$, and for each $j \ge 1$ the coefficient of $K^{2j}$ in their difference is $\frac{1}{(2j)!}\big(\frac{1}{2j+1} + \frac{2j}{3} - 1\big) = \frac{4j(j-1)}{3(2j+1)!} \ge 0$. $\square$

**Proposition 2.4 (Exact single-mode profile and small-$\kappa$ estimates).**
1. *The function $\mathcal{Z}$ in (1.9) satisfies $\mathcal{Z}(0) = 0$, $\mathcal{Z}'(\xi) = \frac{3 - \xi^2}{(1 + \xi^2)(3 + \xi^2)} > 0$ on $(-\sqrt{3}, \sqrt{3})$, and $\lim_{\xi \to \sqrt{3}^-} \mathcal{Z}(\xi) = z_* = \frac{\pi(8 - 3\sqrt{3})}{12}$, as well as $\mathcal{Z}(\frac{1}{2}) \in (\frac{44}{100}, \frac{45}{100})$. For any $d > 0$ and $k_0 > 0$ with $k_0 d < z_*$, the profile $U_0 := U_{0, k_0}$ in (1.10) is real-analytic on $[-d, 0]$ (and extends real-analytically to $[-d, z_*/k_0 - d)$), satisfies $U_0(-d) = 1$, $U_0'(-d) = 0$, $U_0''(-d) = \frac{4}{3} k_0^2 > 0$, and $U_0'(z) = \frac{4 k_0 \xi(z)}{3 - \xi(z)^2} U_0(z) > 0$ for all $z \in (-d, 0]$. Moreover, $q_{(k_0, 0)}(z) = k_0 \xi(z)$, and setting $P_0(z) := 3\sqrt{3}(1 + \xi(z)^2)(3 + \xi(z)^2)^{-3/2}$, we have $Q_{(k_0, 0)}(z) = A_0 P_0(z)$ with $A_0 := \frac{k_0 U_0(0)^2}{\xi(0) P_0(0)}$, and*
   $$
   E_0(z) := \frac{1}{2}\left( Q_{(k_0, 0)}(z)^2 + \frac{Q_{(k_0, 0)}'(z)^2}{k_0^2} \right) = c_{0, *} U_0(z)^3, \qquad c_{0, *} := \frac{1}{2} A_0^2. \tag{2.4}
   $$
2. *Fix $d = 1$, $r = \frac{4}{5}$, and let $\kappa \in (0, \frac{1}{5}]$, $k_0 := 2\kappa \le \frac{2}{5}$, $U_0 := U_{0, k_0}$, $\bar{V}_0 := \int_{-1}^0 U_0(z)\,dz$, $Q_{20} := Q_{(k_0, 0)}$, $Q_{11} := Q_{(\kappa, r\kappa)}$, and $\chi_{20}(x, z) := -k_0^{-1} Q_{20}(z) \sin(k_0 x)$. Then $\xi(z) \in [0, \frac{1}{2}]$ on $[-1, 0]$ (and $U_0$ extends real-analytically to $[-1, \frac{1}{20}]$ since $k_0(1 + \frac{1}{20}) \le \frac{21}{50} < \frac{44}{100} < \mathcal{Z}(\frac{1}{2})$), and for every integer $m \ge 0$ there is a constant $C_m > 0$ independent of $\kappa$ such that*
   $$
   \|U_0 - 1\|_{C^m([-1, 0])} + \|Q_{20} - 1\|_{C^m([-1, 0])} + \left\|E_0 - \frac{1}{2}\right\|_{C^m([-1, 0])} + |\bar{V}_0 - 1| + \left|c_{0, *} - \frac{1}{2}\right| \le C_m \kappa^2,
   $$
   $$
   \|\partial_z \chi_{20}\|_{C^m(\overline{\Omega^0})} \le C_m \kappa, \qquad \|\nabla \chi_{20}\|_{C^m(\overline{\Omega^0})} \le C_m.
   $$
   *Furthermore, there is an absolute constant $C > 0$ such that for every $k_1 \in (0, k_0]$ and every $M \ge 0$,*
   $$
   \left\| Q_{(k_1, M)} - \frac{k_1^2}{k_1^2 + M^2} \right\|_{C^1([-1, 0])} \le C \kappa^2, \qquad
   \left\| \frac{Q_{(k_1, M)}'}{k_1} \right\|_{C^0([-1, 0])} \le C \kappa. \tag{2.5}
   $$
   *In particular, $|N_0(\mathbf{k}^{(0)}) - 1| + |N_0(\mathbf{k}^{(1)}) - \frac{25}{41}| + \|Q_{11} - \frac{25}{41}\|_{C^1([-1, 0])} \le C \kappa^2$ and $\|Q_{11}'/\kappa\|_{C^0([-1, 0])} \le C \kappa$.*

*Proof.*
(1) Differentiating (1.9) yields $\mathcal{Z}'(\xi) = \frac{2}{1+\xi^2} - \frac{1}{1+\xi^2/3} = \frac{3 - \xi^2}{(1+\xi^2)(3+\xi^2)} > 0$ on $(-\sqrt{3}, \sqrt{3})$, and $\mathcal{Z}(\sqrt{3}) = 2(\frac{\pi}{3}) - \sqrt{3}(\frac{\pi}{4}) = \frac{\pi(8 - 3\sqrt{3})}{12} = z_*$. The interval enclosures $z_* \in (0.734045579217, 0.734045579218)$ and $\mathcal{Z}(\frac{1}{2}) \in (\frac{44}{100}, \frac{45}{100})$ are certified by 128-bit `arb` ball arithmetic in `verify.py`, Section 2 (separately, $\mathcal{Z}'(\xi) \ge \mathcal{Z}'(\frac{1}{2}) = \frac{44}{65} > 0$ on $[0, \frac{1}{2}]$ gives a uniform slope lower bound, though not by itself the sharper enclosure $\mathcal{Z}(\frac{1}{2}) > \frac{44}{100}$). By the real-analytic inverse function theorem, $S := \mathcal{Z}^{-1}$ is odd and real-analytic on $(-z_*, z_*)$ with $S(0) = 0$ and $S'(0) = 1$. Since $\xi'(z) = k_0 \frac{(1+\xi^2)(3+\xi^2)}{3 - \xi^2}$, we compute
$$
\frac{U_0'}{U_0} = \left(\frac{2\xi}{1+\xi^2} - \frac{2\xi}{3+\xi^2}\right) \xi' = \frac{4\xi}{(1+\xi^2)(3+\xi^2)} \xi' = \frac{4 k_0 \xi}{3 - \xi^2},
$$
$$
\frac{P_0'}{P_0} = \left(\frac{2\xi}{1+\xi^2} - \frac{3\xi}{3+\xi^2}\right) \xi' = \frac{\xi(3 - \xi^2)}{(1+\xi^2)(3+\xi^2)} \xi' = k_0 \xi.
$$
Thus $U_0(-d) = 1$, $U_0'(-d) = 0$, $U_0'(z) > 0$ on $(-d, 0]$, and $U_0''(-d) = \frac{4}{3} k_0 \xi'(-d) = \frac{4}{3} k_0^2$. Moreover, $2(U_0'/U_0)(k_0 \xi) + k_0^2 - k_0^2 \xi^2 = k_0^2 \frac{8\xi^2 + (1-\xi^2)(3-\xi^2)}{3-\xi^2} = k_0^2 \frac{(1+\xi^2)(3+\xi^2)}{3-\xi^2} = (k_0 \xi)'$, so $q_{(k_0, 0)} = k_0 \xi$ by Lemma 2.3(1). Since $P_0' = q_{(k_0, 0)} P_0$ and $P_0(-d) = 1$, $Q_{(k_0, 0)} = A_0 P_0$ with $A_0 = k_0 U_0(0)^2 / (\xi(0) P_0(0))$. Finally, $P_0^2 (1 + \xi^2) = 27(1+\xi^2)^3 (3+\xi^2)^{-3} = U_0^3$, giving (2.4).

(2) The functions $\widetilde{U}(t) := \frac{3(1 + S(t)^2)}{3 + S(t)^2}$ and $\widetilde{P}(t) := 3\sqrt{3}(1 + S(t)^2)(3 + S(t)^2)^{-3/2}$ are even and real-analytic on $[-\frac{21}{50}, \frac{21}{50}] \subset (-z_*, z_*)$ with $\widetilde{U}(0) = \widetilde{P}(0) = 1$ and $\widetilde{U}'(0) = \widetilde{P}'(0) = 0$. Since $U_0(z) = \widetilde{U}(k_0(z+1))$ and $k_0 \le \frac{2}{5} < 1$, Taylor's theorem gives $|U_0(z) - 1| \le C k_0^2$, $|U_0'(z)| = k_0 |\widetilde{U}'(k_0(z+1))| \le C k_0^2$, and $|\partial_z^j U_0(z)| = k_0^j |\widetilde{U}^{(j)}(k_0(z+1))| \le C_j k_0^2$ for all $j \ge 2$. The same gives $\|P_0 - 1\|_{C^m} \le C_m k_0^2$. Since $t/S(t)$ is even and real-analytic with value $1$ at $t = 0$, $|k_0 / \xi(0) - 1| \le C k_0^2$, hence $|A_0 - 1| \le C k_0^2$, $|c_{0, *} - \frac{1}{2}| \le C k_0^2$, $\|Q_{20} - 1\|_{C^m} \le C_m k_0^2$, $\|E_0 - \frac{1}{2}\|_{C^m} \le C_m k_0^2$, and $|\bar{V}_0 - 1| \le C k_0^2$. Since $\partial_z \chi_{20} = -A_0 \widetilde{P}'(k_0(z+1)) \sin(k_0 x)$ with $\widetilde{P}'(0) = 0$, we have $|\partial_z \chi_{20}| \le C k_0$ and every derivative $\partial_x^a \partial_z^b (\partial_z \chi_{20})$ with $a + b \ge 1$ carries a factor $k_0^{a+b} \le k_0$, giving $\|\partial_z \chi_{20}\|_{C^m} \le C_m \kappa$; similarly $\partial_x \chi_{20} = -Q_{20}(z)\cos(k_0 x)$ gives $\|\nabla \chi_{20}\|_{C^m} \le C_m$.

For (2.5), let $Q := Q_{(k_1, M)}$ and $K := \sqrt{k_1^2 + M^2} > 0$. By Lemma 2.3(1), $Q > 0$, $Q' \ge 0$, and $U_0^{-2} Q'$ increases from $0$ at $z = -1$ to $k_1^2$ at $z = 0$. Since $1 \le U_0(z) \le U_0(0) \le \frac{15}{13}$ (as $\xi \le \frac{1}{2}$), we have $0 \le Q'(z) \le U_0(0)^2 k_1^2 \le 2 k_1^2 \le 8 \kappa^2$ and $0 \le Q'(z)/k_1 \le 2 k_1 \le 4 \kappa$ for all $z \in [-1, 0]$ and all $M \ge 0$. In particular, $0 \le Q(0) - Q(-1) \le 2 k_1^2 \le 8 \kappa^2$. If $K \le \frac{1}{2}$, integrating $(U_0^{-2} Q')' = K^2 U_0^{-2} Q$ over $[-1, 0]$ gives $k_1^2 = K^2 \int_{-1}^0 U_0^{-2} Q\,dz$, so $Q(-1) \le \frac{k_1^2}{K^2 I_U^*} \le Q(0)$ where $I_U^* := \int_{-1}^0 U_0^{-2}\,dz$ satisfies $|I_U^* - 1| \le C \kappa^2$. Hence $|Q(z) - \frac{k_1^2}{K^2 I_U^*}| \le Q(0) - Q(-1) \le 8 \kappa^2$, and $|\frac{k_1^2}{K^2 I_U^*} - \frac{k_1^2}{K^2}| \le \frac{|1 - I_U^*|}{I_U^*} \le C \kappa^2$. If $K > \frac{1}{2}$, Lemma 2.3(2) (since $U_0' \ge 0$) gives $0 \le Q(z) \le Q(0) \le \frac{k_1^2 U_0(0)^2}{K \tanh K} \le \frac{2 k_1^2}{\frac{1}{2}\tanh(\frac{1}{2})} \le C \kappa^2$, while $0 < \frac{k_1^2}{K^2} \le 4 k_1^2 \le 16 \kappa^2$. Combining both cases gives (2.5). $\square$

---

## 3. Proof of Proposition 1.4 and Theorem 1.3

Throughout this section we fix $d, L_x, L_y, g, T > 0$ and use standard (unnormalized or normalized; fixed $d, L_x, L_y$ makes them equivalent) $L^2$ and Sobolev norms on $\Omega^0$ and $\mathbb{T}^2$: $\|f\|_{L^2(\Omega^0)}^2 := \int_{\Omega^0} |f|^2\,dx\,dy\,dz$, $\|f\|_{H^1(\Omega^0)}^2 := \|f\|_{L^2(\Omega^0)}^2 + \|\nabla f\|_{L^2(\Omega^0)}^2$, and $\|h\|_{H^2(\mathbb{T}^2)}^2 := \sum_{|\alpha| \le 2} \int_{\mathbb{T}^2} |\partial^\alpha h|^2\,dx\,dy$.

**Lemma 3.1 (Streak-subtracted blow-up compactness).**
*Let $U \in C^1([-d, 0])$ satisfy $U > 0$ on $[-d, 0]$, and let $(\mathbf{u}_n, p_n, \eta_n) \in C^2(\overline{\Omega^{\eta_n}}; \mathbb{R}^3) \times C^2(\overline{\Omega^{\eta_n}}) \times C^2(\mathbb{R}^2)$ be a sequence of $(+)$-symmetric, $\Lambda$-periodic solutions of (1.1)–(1.5) with $\eta_n > -d$, each $\eta_n$ non-constant, satisfying (1.11). Define $U_n, a_n, \tilde{\mathbf{u}}_n, \tilde\wp_n, \tilde\eta_n, \delta_n$ as in Proposition 1.4, and set $(\hat{\mathbf{u}}_n, \hat\wp_n, \hat\eta_n) := (\tilde{\mathbf{u}}_n, \tilde\wp_n, \tilde\eta_n)/\delta_n$. Then $\delta_n > 0$ for all $n$, and every subsequence has a further subsequence converging strongly in $L^2(\Omega^0; \mathbb{R}^3) \times H^1(\Omega^0) \times H^2(\mathbb{T}^2)$ to a limit $(\hat{\mathbf{u}}, \hat\wp, \hat\eta)$ of the form*
$$
\hat\eta(x, y) = \sum_{\mathbf{k} \in N(U)} a_{\mathbf{k}} e^{i \mathbf{k} \cdot (x, y)}, \qquad
\hat\wp(x, y, z) = \sum_{\mathbf{k} \in N(U)} a_{\mathbf{k}} Q_{\mathbf{k}}(z) e^{i \mathbf{k} \cdot (x, y)}, \tag{3.1}
$$
*where the coefficients $a_{\mathbf{k}} \in \mathbb{R}$ are not all zero and satisfy $a_{(\pm k_1, \pm k_2)} = a_{(k_1, k_2)}$ (and $a_{\mathbf{k}} = 0$ for $\mathbf{k} \notin \Lambda^{\diamond *}$ if each $\eta_n$ is $\Lambda^\diamond$-periodic), and $\hat{\mathbf{z}} := \hat{\mathbf{u}} + \nabla \times (U \hat\varphi \mathbf{e}_2)$ (with $\hat\varphi := (1 + z/d)\hat\eta$) satisfies*
$$
\hat{z}_2 = 4 \sum_{\mathbf{k} \in N(U)^+} \frac{a_{\mathbf{k}} k_2 Q_{\mathbf{k}}}{k_1 U} \sin(k_1 x)\sin(k_2 y), \qquad
\hat{z}_3 = -2 \sum_{(k_1, 0) \in N_{\mathrm{2D}}(U)} \frac{a_{(k_1, 0)} Q_{(k_1, 0)} q_{(k_1, 0)}}{k_1 U} \sin(k_1 x) - 4 \sum_{\mathbf{k} \in N(U)^+} \frac{a_{\mathbf{k}} Q_{\mathbf{k}} q_{\mathbf{k}}}{k_1 U} \sin(k_1 x)\cos(k_2 y), \tag{3.2}
$$
*and $\hat{z}_1 = \sum_{\mathbf{k} \in N(U)} a_{\mathbf{k}} Q_{\mathbf{k}} \big(-\frac{1}{U} - \frac{q_{\mathbf{k}} U'}{k_1^2 U^2}\big) e^{i \mathbf{k} \cdot (x, y)}$. Moreover, for every $\zeta \in (0, d/2)$, along this subsequence, $u_{n, 2}/\delta_n \to \hat{z}_2$, $u_{n, 3}/\delta_n \to \hat{z}_3$, and $(p_n + gz - g a_n)/\delta_n \to \hat\wp$ strongly in $L^2(\mathbb{T}^2 \times (-d + \zeta, -\zeta))$.*

*Proof.*
Since $\eta_n$ is non-constant, $\tilde\eta_n \not\equiv 0$, so $\delta_n > 0$. By (1.11), $\|U_n - U\|_{C^1(\overline{\Omega^0})} \to 0$, $\|\tilde{\mathbf{u}}_n\|_{C^1(\overline{\Omega^0})} \le 2 \|\bar{\mathbf{u}}_n - U \mathbf{e}_1\|_{C^1(\overline{\Omega^0})} \to 0$, $a_n \to 0$, and $\|\tilde\eta_n\|_{C^2(\mathbb{R}^2)} \to 0$. By $(+)$-symmetry, $\langle \bar{u}_{n, 2} \rangle_x = \langle \bar{u}_{n, 3} \rangle_x = 0$, so $\langle \tilde{\mathbf{u}}_n \rangle_x = 0$; by (1.2)–(1.4) and (2.2), $\nabla \cdot \tilde{\mathbf{u}}_n = 0$ and $\tilde{u}_{n, 3}|_{z=-d, 0} = 0$.

Set $\rho_{0, n} := 1 + a_n / d$, $\rho_n := 1 + \eta_n / d$, $\varphi_n := (1 + z/d)\eta_n$, $\tilde\varphi_n := (1 + z/d)\tilde\eta_n$, $J_n := D\Pi_{\eta_n}$, and $M_n := \rho_n^{-1} J_n$. Pulling back (1.1) via (2.2) (since $\mathbf{u}_n \circ \Pi_{\eta_n} = M_n \bar{\mathbf{u}}_n$) gives $(\bar{\mathbf{u}}_n \cdot \nabla)(M_n \bar{\mathbf{u}}_n) + \rho_n J_n^{-\top} \nabla \tilde\wp_n = 0$ (equivalently [1, (2.2)] multiplied by $\rho_n J_n^{-\top}$). Decompose
$$
\mathbf{v}_n := M_n \bar{\mathbf{u}}_n - \frac{U_n}{\rho_{0, n}} \mathbf{e}_1
= M_n \tilde{\mathbf{u}}_n + U_n \left(\frac{1}{\rho_n} - \frac{1}{\rho_{0, n}}\right) \mathbf{e}_1 + \frac{U_n}{\rho_n} (\partial_x \tilde\varphi_n) \mathbf{e}_3.
$$
Because $\partial_x U_n = 0$, the flattened momentum equation becomes
$$
U_n \partial_x \mathbf{v}_n + \frac{1}{\rho_{0, n}} (\tilde{\mathbf{u}}_n \cdot \nabla U_n) \mathbf{e}_1 + (\tilde{\mathbf{u}}_n \cdot \nabla)\mathbf{v}_n + \rho_n J_n^{-\top} \nabla \tilde\wp_n = 0. \tag{3.3}
$$
Since $\|\nabla \mathbf{v}_n\|_{L^\infty} \le C(\|\tilde{\mathbf{u}}_n\|_{C^1} + \|\tilde\eta_n\|_{C^2}) = o(1)$ (here $C$ depends only on $U, d, L_x, L_y, g, T$), we have $\|(\tilde{\mathbf{u}}_n \cdot \nabla)\mathbf{v}_n\|_{L^2} \le \|\nabla \mathbf{v}_n\|_{L^\infty} \|\tilde{\mathbf{u}}_n\|_{L^2} = o(\delta_n)$. For large $n$, $U_n \ge \frac{1}{2} \min U > 0$, so (3.3) yields $\|\partial_x \mathbf{v}_n\|_{L^2} \le C \delta_n$. Inverting $\tilde{\mathbf{u}}_n = \rho_n J_n^{-1}\big(\mathbf{v}_n - U_n(\rho_n^{-1} - \rho_{0,n}^{-1})\mathbf{e}_1 - U_n \rho_n^{-1}(\partial_x \tilde\varphi_n)\mathbf{e}_3\big)$ and differentiating in $x$ then gives $\|\partial_x \tilde{\mathbf{u}}_n\|_{L^2} \le C \delta_n$. Setting $\mathbf{v}_n^{\mathrm{lin}} := \tilde{\mathbf{u}}_n + U \nabla \times (\tilde\varphi_n \mathbf{e}_2) = \tilde{\mathbf{u}}_n - \frac{U}{d}\tilde\eta_n \mathbf{e}_1 + U(\partial_x \tilde\varphi_n)\mathbf{e}_3$, we have $\|M_n - I\|_{C^1} \le C \|\eta_n\|_{C^2} = o(1)$ and $\|U_n - U\|_{C^1} = o(1)$, whence $\|\mathbf{v}_n - \mathbf{v}_n^{\mathrm{lin}}\|_{L^2} + \|\partial_x(\mathbf{v}_n - \mathbf{v}_n^{\mathrm{lin}})\|_{L^2} = o(\delta_n)$. Furthermore, $\|(U_n - U)\partial_x \mathbf{v}_n\|_{L^2} = o(\delta_n)$, $\|\rho_{0,n}^{-1}(\tilde{\mathbf{u}}_n \cdot \nabla U_n) - \tilde{u}_{n, 3} U'\|_{L^2} = o(\delta_n)$, and $\|(\rho_n J_n^{-\top} - I)\nabla \tilde\wp_n\|_{L^2} = o(\delta_n)$. Dividing (3.3) by $\delta_n$ and setting $\hat\varphi_n := \tilde\varphi_n / \delta_n$ and $\hat{\mathbf{z}}_n := \hat{\mathbf{u}}_n + \nabla \times (U \hat\varphi_n \mathbf{e}_2) = \hat{\mathbf{u}}_n + (-\partial_z(U \hat\varphi_n), 0, U \partial_x \hat\varphi_n)^\top$, we obtain (using $U \partial_x \hat{\mathbf{z}}_n + \hat{z}_{n, 3} U' \mathbf{e}_1 = U \partial_x \hat{\mathbf{u}}_n + \hat{u}_{n, 3} U' \mathbf{e}_1 + U^2 \partial_x \nabla \times (\hat\varphi_n \mathbf{e}_2)$)
$$
U \partial_x \hat{\mathbf{z}}_n + \hat{z}_{n, 3} U' \mathbf{e}_1 + \nabla \hat\wp_n = \mathbf{r}_n, \qquad \|\mathbf{r}_n\|_{L^2(\Omega^0)} \to 0. \tag{3.4}
$$
From (1.5), $\tilde\wp_n|_{z=0} - g \tilde\eta_n + T \mathcal{H}(\tilde\eta_n) = 0$. Since
$$
\mathcal{H}(\tilde\eta_n) - \Delta' \tilde\eta_n = \left((1 + |\nabla' \tilde\eta_n|^2)^{-1/2} - 1\right) \Delta' \tilde\eta_n - \frac{\sum_{i, j=1}^2 \partial_i \tilde\eta_n \partial_j \tilde\eta_n \partial_i \partial_j \tilde\eta_n}{(1 + |\nabla' \tilde\eta_n|^2)^{3/2}},
$$
dividing by $\delta_n$ gives $\hat\wp_n|_{z=0} - g \hat\eta_n + T \Delta' \hat\eta_n = s_n$ with $\|s_n\|_{L^2(\mathbb{T}^2)} \le C \|\nabla' \tilde\eta_n\|_{L^\infty}^2 \|\hat\eta_n\|_{H^2(\mathbb{T}^2)} \to 0$.

Now extract a strongly convergent subsequence. For any $f \in H^1(-d, 0)$, integrating $\frac{d}{dz}[(1 + z/d)|f(z)|^2]$ over $[-d, 0]$ yields $|f(0)|^2 \le d^{-1}\|f\|_{L^2}^2 + 2 \|f\|_{L^2} \|f'\|_{L^2}$. Applying this to the horizontal Fourier coefficients $\hat\wp_{n, \mathbf{k}}(z) := \langle \hat\wp_n(\cdot, z) e^{-i \mathbf{k} \cdot (\cdot)} \rangle_{\mathbb{T}^2}$, for every $R \ge 1$ we have
$$
L_x L_y \sum_{|\mathbf{k}| > R} |\hat\wp_{n, \mathbf{k}}(0)|^2
\le \frac{1}{d R^2} \|\nabla' \hat\wp_n\|_{L^2}^2 + \frac{2}{R} \|\nabla' \hat\wp_n\|_{L^2} \|\partial_z \hat\wp_n\|_{L^2}
\le \frac{d^{-1} + 2}{R},
$$
since $\|\hat\wp_n\|_{H^1(\Omega^0)} \le 1$. Since each sequence $(\hat\wp_{n, \mathbf{k}}(0))_n$ is bounded, a diagonal extraction produces a subsequence along which $\hat\wp_n|_{z=0}$ converges strongly in $L^2(\mathbb{T}^2)$. Because $(g - T \Delta') \hat\eta_n = \hat\wp_n|_{z=0} - s_n$ and $g, T > 0$, Plancherel's theorem implies $\hat\eta_n \to \hat\eta$ strongly in $H^2(\mathbb{T}^2)$ for some `ee` function $\hat\eta$ with $\langle \hat\eta \rangle_{\mathbb{T}^2} = 0$.

Next, multiply (3.4) by $U^{-2} \nabla \phi$ for any $\phi \in C^\infty(\overline{\Omega^0})$ and integrate over $\Omega^0$. Since $\hat{\mathbf{u}}_n \in C^1(\overline{\Omega^0}; \mathbb{R}^3)$, $\hat\eta_n \in C^2(\mathbb{R}^2)$, and $U \in C^1([-d, 0])$, we have $\partial_x \hat{z}_{n, 1} = \partial_x \hat{u}_{n, 1} - \partial_z(U \partial_x \hat\varphi_n) \in C^0(\overline{\Omega^0})$, $\hat{z}_{n, 2} = \hat{u}_{n, 2} \in C^1(\overline{\Omega^0})$, and $\hat{z}_{n, 3} = \hat{u}_{n, 3} + U \partial_x \hat\varphi_n \in C^1(\overline{\Omega^0})$, with $\partial_x(U^{-1}\hat{z}_{n, 1}) + \partial_y(U^{-1}\hat{z}_{n, 2}) + \partial_z(U^{-1}\hat{z}_{n, 3}) = U^{-1}(\nabla \cdot \hat{\mathbf{u}}_n) - U^{-2} U' \hat{z}_{n, 3} = -U^{-2} U' \hat{z}_{n, 3}$ continuously on $\overline{\Omega^0}$. Setting $\mathbf{F}_n := U^{-1} \partial_x \hat{\mathbf{z}}_n + U^{-2} U' \hat{z}_{n, 3} \mathbf{e}_1 \in C^0(\overline{\Omega^0}; \mathbb{R}^3)$, integrating $\partial_x$ onto $\nabla \phi$ first by $L_x$-periodicity and then integrating each coordinate derivative of $-\partial_x \phi$ by parts gives
$$
\int_{\Omega^0} \mathbf{F}_n \cdot \nabla \phi
= \int_{\Omega^0} \left( U^{-1} \hat{\mathbf{z}}_n \cdot \nabla(-\partial_x \phi) + U^{-2} U' \hat{z}_{n, 3} \partial_x \phi \right)
= -\int_{\mathbb{T}^2} (\partial_x \hat\eta_n) \partial_x \phi|_{z=0}
= \int_{\mathbb{T}^2} (\partial_x^2 \hat\eta_n) \phi|_{z=0},
$$
using $\hat{z}_{n, 3}|_{z=-d} = 0$ and $U(0)^{-1} \hat{z}_{n, 3}|_{z=0} = \partial_x \hat\eta_n$. By density of $C^\infty(\overline{\Omega^0})$ in $H^1(\Omega^0)$ (since $\mathbf{F}_n \in L^2(\Omega^0)$ and $\partial_x^2 \hat\eta_n \in L^2(\mathbb{T}^2)$), this yields
$$
\int_{\Omega^0} U^{-2} \nabla \hat\wp_n \cdot \nabla \phi = \int_{\Omega^0} U^{-2} \mathbf{r}_n \cdot \nabla \phi - \int_{\mathbb{T}^2} (\partial_x^2 \hat\eta_n) \phi|_{z=0} \qquad \forall \phi \in H^1(\Omega^0). \tag{3.5}
$$
Let $\hat\wp \in H^1(\Omega^0)$ be the unique weak solution (by Lax–Milgram on $\{ \phi \in H^1(\Omega^0) : \langle \phi \rangle_{\Omega^0} = 0 \}$, shifted by a constant so that $\langle \hat\wp|_{z=0} \rangle_{\mathbb{T}^2} = 0$) of $\int_{\Omega^0} U^{-2} \nabla \hat\wp \cdot \nabla \phi = -\int_{\mathbb{T}^2} (\partial_x^2 \hat\eta) \phi|_{z=0}$. Subtracting from (3.5) and testing with $\phi := (\hat\wp_n - \hat\wp) - \langle \hat\wp_n - \hat\wp \rangle_{\Omega^0}$ (using Poincaré $\|\phi\|_{H^1} \le C \|\nabla \phi\|_{L^2}$ and $\|\phi|_{z=0}\|_{L^2} \le C \|\phi\|_{H^1}$) gives $\|\nabla(\hat\wp_n - \hat\wp)\|_{L^2} \le C(\|\mathbf{r}_n\|_{L^2} + \|\partial_x^2(\hat\eta_n - \hat\eta)\|_{L^2}) \to 0$. Since $\langle \hat\wp_n|_{z=0} \rangle_{\mathbb{T}^2} = \langle s_n \rangle_{\mathbb{T}^2} \to 0 = \langle \hat\wp|_{z=0} \rangle_{\mathbb{T}^2}$, we also get $|\langle \hat\wp_n - \hat\wp \rangle_{\Omega^0}| \le |\langle (\hat\wp_n - \hat\wp)|_{z=0} \rangle_{\mathbb{T}^2}| + C \|\nabla(\hat\wp_n - \hat\wp)\|_{L^2} \to 0$, so $\hat\wp_n \to \hat\wp$ strongly in $H^1(\Omega^0)$.

Testing the limit of (3.5) with $\phi(x, y, z) = \psi(z) e^{-i \mathbf{k} \cdot (x, y)}$ shows that $\hat\wp_{\mathbf{0}}$ is constant (hence $0$ as $\langle \hat\wp|_{z=0} \rangle_{\mathbb{T}^2} = 0$), and for $\mathbf{k} \neq 0$, $\hat\wp_{\mathbf{k}} = Q_{\mathbf{k}} \hat\eta_{\mathbf{k}}$ by Lemma 2.3(1) (note $\int_{-d}^0 U^{-2}(Q_{\mathbf{k}}' \psi' + |\mathbf{k}|^2 Q_{\mathbf{k}} \psi)\,dz = k_1^2 \psi(0)$). Passing to the limit in $(g - T \Delta')\hat\eta_n = \hat\wp_n|_{z=0} - s_n$ gives $(g + T|\mathbf{k}|^2 - N_0(\mathbf{k})) \hat\eta_{\mathbf{k}} = 0$ for all $\mathbf{k} \neq 0$. Thus $\hat\eta_{\mathbf{k}} = 0$ for $\mathbf{k} \notin N(U)$, proving (3.1) with $a_{\mathbf{k}} := \hat\eta_{\mathbf{k}} \in \mathbb{R}$ (by `ee` parity and real-valuedness of $\hat\eta$). In particular, $\langle \hat\eta \rangle_x = 0$ and $\langle \hat\wp \rangle_x = 0$ since every $\mathbf{k} \in N(U)$ has $k_1 \neq 0$.

Define $\hat{\mathbf{z}}$ by (3.2) and the stated formula for $\hat{z}_1$, and set $\hat{\mathbf{u}} := \hat{\mathbf{z}} - \nabla \times (U \hat\varphi \mathbf{e}_2)$. Direct inspection gives $\langle \hat{\mathbf{u}} \rangle_x = 0$ and $U \partial_x \hat{\mathbf{z}} + \hat{z}_3 U' \mathbf{e}_1 + \nabla \hat\wp = 0$. Subtracting from (3.4) and using $\hat\eta_n \to \hat\eta$ in $H^2$, $\hat\wp_n \to \hat\wp$ in $H^1$, and $\mathbf{r}_n \to 0$ in $L^2$, we obtain $\partial_x(\hat{u}_{n, 2} - \hat{u}_2) \to 0$ and $\partial_x(\hat{u}_{n, 3} - \hat{u}_3) \to 0$ in $L^2(\Omega^0)$. Since $\langle \hat{\mathbf{u}}_n - \hat{\mathbf{u}} \rangle_x = 0$, Poincaré's inequality in $x$ ($\|f\|_{L^2} \le \kappa_1^{-1} \|\partial_x f\|_{L^2}$) gives $\hat{u}_{n, 2} \to \hat{u}_2$ and $\hat{u}_{n, 3} \to \hat{u}_3$ in $L^2(\Omega^0)$. Then the first component of (3.4) gives $\partial_x(\hat{u}_{n, 1} - \hat{u}_1) \to 0$, hence $\hat{u}_{n, 1} \to \hat{u}_1$ in $L^2(\Omega^0)$. Since $\|\hat{\mathbf{u}}_n\|_{L^2} + \|\hat\wp_n\|_{H^1} + \|\hat\eta_n\|_{H^2} = 1$, the limit has unit norm, so not all $a_{\mathbf{k}}$ can vanish (if all $a_{\mathbf{k}} = 0$, then $\hat\eta = \hat\wp = 0$ and $\hat{\mathbf{u}} = 0$).

Finally, since $(u_{n, 2} \circ \Pi_{\eta_n}, u_{n, 3} \circ \Pi_{\eta_n}) = (v_{n, 2}, v_{n, 3})$ and $\mathbf{v}_n^{\mathrm{lin}}/\delta_n$ has second and third components $(\hat{z}_{n, 2}, \hat{z}_{n, 3})$, we have $(u_{n, j} \circ \Pi_{\eta_n})/\delta_n \to \hat{z}_j$ ($j = 2, 3$) and $\tilde\wp_n / \delta_n \to \hat\wp$ strongly in $L^2(\Omega^0)$. For any $\zeta \in (0, d/2)$ and large $n$, $\|\eta_n\|_{L^\infty} < \zeta/2$, so $\Pi_{\eta_n}^{-1}$ maps $\mathbb{T}^2 \times (-d + \zeta, -\zeta)$ into $\Omega^0$ with Jacobian $\rho_n^{-1} \to 1$ and $\|\Pi_{\eta_n}^{-1} - \mathrm{id}\|_{L^\infty} \le \|\eta_n\|_{L^\infty} \to 0$. Since $\hat{z}_2, \hat{z}_3, \hat\wp \in C^1(\overline{\Omega^0})$ (finite sums), $\|f_n - f\|_{L^2(\mathbb{T}^2 \times (-d+\zeta, -\zeta))} \le \|f_n - f \circ \Pi_{\eta_n}^{-1}\|_{L^2} + \|f \circ \Pi_{\eta_n}^{-1} - f\|_{L^2} \to 0$ for each of the three fields. $\square$

For the limit in (3.1)–(3.2), define on $\mathbb{T}_{L_y} \times [-d, 0]$ the wave-energy density
$$
E_0(y, z) := \left\langle \hat\wp^2 + U^2 (\hat{z}_2^2 + \hat{z}_3^2) \right\rangle_x. \tag{3.6}
$$
By Lemma 2.3(3), distinct modes in $N_{\mathrm{2D}}(U) \cup N(U)^+$ have distinct $k_1 > 0$, so their $x$-Fourier factors $\cos(k_1 x)$ and $\sin(k_1 x)$ are pairwise orthogonal on $[0, L_x]$. Writing $\hat\wp = \sum_{k_1 > 0} P_{k_1}(y, z) \cos(k_1 x)$ (where $P_{k_1} = 2 a_{(k_1, 0)} Q_{(k_1, 0)}(z)$ for $(k_1, 0) \in N_{\mathrm{2D}}(U)$ and $P_{k_1} = 4 a_{\mathbf{k}} Q_{\mathbf{k}}(z) \cos(k_2 y)$ for $\mathbf{k} = (k_1, k_2) \in N(U)^+$), we have $\hat{z}_2 = -\sum_{k_1} (k_1 U)^{-1} \partial_y P_{k_1} \sin(k_1 x)$, $\hat{z}_3 = -\sum_{k_1} (k_1 U)^{-1} \partial_z P_{k_1} \sin(k_1 x)$, and
$$
E_0(y, z) = \frac{1}{2} \sum_{k_1 > 0} \left( P_{k_1}^2 + \frac{(\partial_y P_{k_1})^2 + (\partial_z P_{k_1})^2}{k_1^2} \right)
= 2 \sum_{(k_1, 0) \in N_{\mathrm{2D}}(U)} a_{(k_1, 0)}^2 Q_{(k_1, 0)}^2 \left(1 + \frac{q_{(k_1, 0)}^2}{k_1^2}\right)
$$
$$
\qquad + 4 \sum_{\mathbf{k} \in N(U)^+} \frac{a_{\mathbf{k}}^2 Q_{\mathbf{k}}^2}{k_1^2} \Big[ (k_1^2 + k_2^2 + q_{\mathbf{k}}^2) + (k_1^2 - k_2^2 + q_{\mathbf{k}}^2) \cos(2 k_2 y) \Big]. \tag{3.7}
$$
Moreover, for each $k_1$, $P_{k_1} \in C^2$ solves $\partial_y(U^{-2} \partial_y P_{k_1}) + \partial_z(U^{-2} \partial_z P_{k_1}) = k_1^2 U^{-2} P_{k_1}$, so the $x$-averaged Reynolds-stress components $m_{ij} := \langle \hat{z}_i \hat{z}_j \rangle_x = \sum_{k_1} (2 k_1^2 U^2)^{-1} \partial_i P_{k_1} \partial_j P_{k_1} \in C^1$ ($i, j \in \{2, 3\}$, with $\partial_2 = \partial_y$, $\partial_3 = \partial_z$) satisfy the Rellich identity
$$
\partial_2 m_{i 2} + \partial_3 m_{i 3}
= \sum_{k_1 > 0} \frac{1}{2 k_1^2} \left[ (\partial_i P_{k_1}) \frac{k_1^2 P_{k_1}}{U^2} + \frac{1}{2 U^2} \partial_i \big( (\partial_2 P_{k_1})^2 + (\partial_3 P_{k_1})^2 \big) \right]
= \frac{1}{2 U^2} \partial_i E_0 \qquad (i = 2, 3). \tag{3.8}
$$
(Note that (3.8) also holds verbatim when $U = U(y, z) \in C^1$, as verified in `verify.py`, Section 3, and requires no second derivative of $U$.)

*Proof of Proposition 1.4.*
Apply Lemma 3.1 to obtain a convergent subsequence and limit $(\hat{\mathbf{u}}, \hat\wp, \hat\eta)$. Fix any $\psi \in C_c^\infty(\mathbb{T}_{L_y} \times (-d, 0))$, supported in $\mathbb{T}_{L_y} \times (-d + \zeta, -\zeta)$ for some $\zeta \in (0, d/2)$. For large $n$, $\min \eta_n > -\zeta/2$. By (1.1)–(1.2), $\sum_{j=1}^3 \partial_j(u_{n, j} u_{n, i}) + \partial_i(p_n + gz) = 0$ on $\Omega^{\eta_n}$. Averaging over $x \in [0, L_x]$ eliminates $\partial_1(u_{n, 1} u_{n, i})$ by $L_x$-periodicity. Multiplying the $i = 3$ equation by $\partial_y \psi$, subtracting the $i = 2$ equation multiplied by $\partial_z \psi$, and integrating by parts over $\mathbb{T}_{L_y} \times (-d, 0)$ eliminates $\langle p_n + gz \rangle_x$ and yields
$$
\frac{1}{L_x} \int_{\mathbb{T}^2 \times (-d+\zeta, -\zeta)} \Big[ u_{n, 2} u_{n, 3} (\partial_y^2 - \partial_z^2)\psi + (u_{n, 3}^2 - u_{n, 2}^2) \partial_y \partial_z \psi \Big]\,dx\,dy\,dz = 0.
$$
Dividing by $\delta_n^2$ and passing to the limit using the strong $L^2$ convergence of $u_{n, 2}/\delta_n, u_{n, 3}/\delta_n$ gives
$$
0 = \int_{\mathbb{T}_{L_y} \times (-d, 0)} \Big[ m_{23} (\partial_y^2 - \partial_z^2)\psi + (m_{33} - m_{22}) \partial_y \partial_z \psi \Big]\,dy\,dz
= \int_{\mathbb{T}_{L_y} \times (-d, 0)} \Big[ (\partial_2 m_{22} + \partial_3 m_{23}) \partial_z \psi - (\partial_2 m_{32} + \partial_3 m_{33}) \partial_y \psi \Big]\,dy\,dz.
$$
Substituting (3.8) and integrating by parts once more (using $\partial_y E_0 \in C^1$ and $\partial_z E_0 \in C^\infty_y C^0_z$, so $\partial_y \partial_z E_0 = \partial_z \partial_y E_0$ continuously) yields
$$
0 = \int_{\mathbb{T}_{L_y} \times (-d, 0)} \frac{1}{2 U^2} \big( (\partial_y E_0) \partial_z \psi - (\partial_z E_0) \partial_y \psi \big)\,dy\,dz
= \int_{\mathbb{T}_{L_y} \times (-d, 0)} \frac{U'(z)}{U(z)^3} (\partial_y E_0)(y, z) \psi(y, z)\,dy\,dz.
$$
Since $\psi$ is arbitrary and $(U'/U^3)\partial_y E_0$ is continuous on $\mathbb{T}_{L_y} \times [-d, 0]$, we obtain $U'(z) \partial_y E_0(y, z) = 0$ everywhere. (By (3.7), $(U'/U^3)\partial_y E_0 = -8(U'/U^3)\sum_{\mathbf{k} \in N(U)^+} a_{\mathbf{k}}^2 k_2 k_1^{-2} Q_{\mathbf{k}}^2 (k_1^2 - k_2^2 + q_{\mathbf{k}}^2)\sin(2 k_2 y)$, matching the barred averaged $x_1$-integral (meaning $\lambda_1^{-1}\int_0^{\lambda_1}$, introduced on [1, p. 10]) displayed on [1, p. 11].) Differentiating in $y$ at $y = 0$ gives $U'(z) f(z) = 0$ on $[-d, 0]$, where
$$
f(z) := \sum_{\mathbf{k} \in N(U)^+} \frac{a_{\mathbf{k}}^2 k_2^2}{k_1^2} Q_{\mathbf{k}}(z)^2 (k_1^2 - k_2^2 + q_{\mathbf{k}}(z)^2) \in C^1([-d, 0]).
$$
Using $Q_{\mathbf{k}}' = q_{\mathbf{k}} Q_{\mathbf{k}}$ and $q_{\mathbf{k}}' = 2(U'/U) q_{\mathbf{k}} + k_1^2 + k_2^2 - q_{\mathbf{k}}^2$, we compute (as in [1, Lemma 5.1])
$$
f'(z) = 4 \sum_{\mathbf{k} \in N(U)^+} \frac{a_{\mathbf{k}}^2 k_2^2}{k_1^2} Q_{\mathbf{k}}(z)^2 q_{\mathbf{k}}(z) \left( k_1^2 + \frac{U'(z)}{U(z)} q_{\mathbf{k}}(z) \right). \tag{3.9}
$$
Suppose for contradiction that $a_{\mathbf{k}} \neq 0$ for some $\mathbf{k} \in N(U)^+$. Let $Z_0 := \{ z \in (-d, 0) : U'(z) = 0 \}$, which is closed in $(-d, 0)$ since $U \in C^1$. Because $N(U)^+$ is finite, $q_{\mathbf{k}}(-d) = 0$, and $U'/U$ is bounded, there exists $\eta_* \in (0, d)$ such that $k_1^2 + (U'/U) q_{\mathbf{k}} \ge \frac{1}{2} k_1^2$ on $(-d, -d + \eta_*)$ for all $\mathbf{k} \in N(U)^+$. Since $Q_{\mathbf{k}} > 0$ and $q_{\mathbf{k}} > 0$ on $(-d, 0]$, (3.9) gives $f' > 0$ on $(-d, -d + \eta_*)$, so $f$ has at most one zero there; hence $U' = 0$ on $(-d, -d + \eta_*)$ by continuity, and $Z_0 \neq \emptyset$. Moreover, for any $z_0 \in Z_0$, (3.9) gives $f'(z_0) > 0$, so $f$ is nonzero on $I \setminus \{z_0\}$ for some open interval $I \subset (-d, 0)$ containing $z_0$; thus $U' = 0$ on $I \setminus \{z_0\}$ and hence $I \subset Z_0$. By connectedness, $Z_0 = (-d, 0)$, contradicting that $U$ is non-constant. Therefore $a_{\mathbf{k}} = 0$ for all $\mathbf{k} \in N(U)^+$. Since not all $a_{\mathbf{k}}$ vanish, $N_{\mathrm{2D}}(U) \neq \emptyset$, and (3.1)–(3.2) show $\hat{u}_2 \equiv 0$ and $\partial_y(\hat{u}_1, \hat{u}_3, \hat\wp, \hat\eta) \equiv 0$. $\square$

*Proof of Theorem 1.3.*
(1) Since $U$ is strictly monotone, it is non-constant, and $I_U = [q_{\min}, q_{\max}]$ has $0 < q_{\min} < q_{\max}$. Apply Proposition 1.4 and Lemma 3.1 to extract a subsequence (still indexed by $n$) whose blow-up limit has $a_{\mathbf{k}} = 0$ for all $\mathbf{k} \in N(U)^+$ and $(a_k)_{(k, 0) \in N_{\mathrm{2D}}(U)}$ (writing $a_k := a_{(k, 0)}$) not all zero (with $a_k = 0$ unless $k \in 2\kappa_1 \mathbb{Z}_{>0}$ in the $\Lambda^\diamond$-periodic case).

Fix any $\zeta \in (0, d/2)$ and set $W' := \mathbb{R}^2 \times (-d + \zeta/4, -\zeta/4)$, $W := \mathbb{R}^2 \times (-d + \zeta/2, -\zeta/2)$, and $W_0 := \mathbb{T}_{L_y} \times (-d + \zeta, -\zeta)$. By strict monotonicity of $U$, the compact set $\{ L_x / U(z) : z \in [-d + \zeta/2, -\zeta/2] \}$ lies strictly inside $(q_{\min}, q_{\max})$. By (1.11), for all sufficiently large $n$, $\|\eta_n\|_{L^\infty} < \zeta/8$ (so $W \subset W' \subset \Omega^{\eta_n}$) and $u_{n, 1} \ge \frac{1}{2} \min U > 0$ on $\overline{\Omega^{\eta_n}}$, with $\|u_{n, 1} - U\|_{L^\infty(W')} \to 0$ and $\|(u_{n, 2}, u_{n, 3})\|_{L^\infty(\Omega^{\eta_n})} \to 0$. The physical streamline map $\Phi_n(t; x, y, z) = (Y_n, Z_n)$ solving $\partial_t \Phi_n = (u_{n, 2}/u_{n, 1}, u_{n, 3}/u_{n, 1})(t, \Phi_n)$, $\Phi_n(x; x, y, z) = (y, z)$, is $L_x$-periodic in $t$ (by Lemma 2.1(1)), so choosing $t' \in [x, x + L_x]$ congruent to $t$ modulo $L_x$ yields $\sup_{t \in \mathbb{R}} |\Phi_n(t; x, y, z) - (y, z)| \le L_x \|(u_{n,2}, u_{n,3})/u_{n,1}\|_{L^\infty(\Omega^{\eta_n})} \to 0$. Once this bound is below $\zeta/4$, every streamline meeting $W$ stays inside $W'$ and every streamline meeting $\mathbb{R} \times W_0$ stays inside $W$. Since $U$ is uniformly continuous on $[-d, 0]$ and $\|u_{n, 1} - U\|_{L^\infty(W')} \to 0$, we obtain $q_n(\mathbf{x}) = \int_0^{L_x} u_{n, 1}(t, \Phi_n(t; \mathbf{x}))^{-1}\,dt \to L_x / U(z)$ uniformly on $W$; hence for large $n$, $q_n(W) \subset (q_{\min}, q_{\max})$ and $V_n := L_x / q_n \to U$ uniformly on $W$.

On $W$, $h_n(q_n) = L_x^2/(2q_n^2) + C_{0, n} = \frac{1}{2} V_n^2 + C_{0, n}$. Hence Proposition 2.2(a) yields a constant $C_{\Gamma, n} \in \mathbb{R}$ such that (2.3) holds for every $\mathbf{x} \in \mathbb{R} \times W_0$. Also, by (1.1), (1.6), and the Lamb identity, $\nabla(\frac{1}{2}|\mathbf{u}_n|^2 + p_n + gz - \frac{1}{2} V_n^2) = 0$ on the connected set $W$, so there exists $\widetilde{Q}_n \in \mathbb{R}$ (absorbing $C_{0, n}$ into the Bernoulli constant $Q_n$) such that on $W$,
$$
u_{n, 1} - V_n = \frac{(\widetilde{Q}_n - g a_n) - (p_n + gz - g a_n) - \frac{1}{2}(u_{n, 2}^2 + u_{n, 3}^2)}{\frac{1}{2}(u_{n, 1} + V_n)}. \tag{3.10}
$$
For fixed $(y_0, z_0) \in W_0$, let $J_n(x, y_0, z_0) := \det D_{(y_0, z_0)} \Phi_n(x; 0, y_0, z_0)$. By Liouville's formula and $\nabla \cdot \mathbf{u}_n = 0$,
$$
\partial_x \big( u_{n, 1}(x, \Phi_n) J_n \big)
= J_n \left[ \partial_x u_{n, 1} + \frac{u_{n, 2}}{u_{n, 1}} \partial_y u_{n, 1} + \frac{u_{n, 3}}{u_{n, 1}} \partial_z u_{n, 1} + u_{n, 1} \partial_y\!\left(\frac{u_{n, 2}}{u_{n, 1}}\right) + u_{n, 1} \partial_z\!\left(\frac{u_{n, 3}}{u_{n, 1}}\right) \right] = J_n (\nabla \cdot \mathbf{u}_n) = 0,
$$
so $J_n(x, y_0, z_0) = u_{n, 1}(0, y_0, z_0) / u_{n, 1}(x, \Phi_n(x; 0, y_0, z_0))$. Hence, for any $\psi \in C_c^\infty(W_0)$, setting $\tilde\psi_n(\mathbf{x}) := \psi(\Phi_n(0; \mathbf{x}))$ (supported in $W$ for large $n$, with $\tilde\psi_n \to \psi$ uniformly on $W$) and changing variables $(x, y, z) = (x, \Phi_n(x; 0, y_0, z_0))$ (with $dt = dx / u_{n, 1}$) gives, for every continuous $\Lambda$-periodic $F$ on $W$,
$$
\int_{\mathbb{T}^2 \times (-d+\zeta/2, -\zeta/2)} F(\mathbf{x}) \tilde\psi_n(\mathbf{x})\,dx\,dy\,dz
= \int_{W_0} u_{n, 1}(0, y_0, z_0) \psi(y_0, z_0) \left( \int_0^{q_n(0, y_0, z_0)} F(\gamma(t))\,dt \right) dy_0\,dz_0. \tag{3.11}
$$
Fix $\psi_0 \in C_c^\infty(W_0)$ with $\psi_0 \ge 0$ and $\int_{W_0} \psi_0 = 1$. Taking $F = (u_{n, 1} - V_n)/\delta_n$ in (3.11), the right-hand side vanishes because $\int_0^{q_n} u_{n, 1}\,dt = L_x = V_n q_n$. Substituting (3.10) and noting that $\delta_n^{-1} \|u_{n, 2}^2 + u_{n, 3}^2\|_{L^2} \le (\|u_{n, 2}\|_{L^\infty} + \|u_{n, 3}\|_{L^\infty}) \delta_n^{-1}(\|u_{n, 2}\|_{L^2} + \|u_{n, 3}\|_{L^2}) \to 0$, $(p_n + gz - g a_n)/\delta_n \to \hat\wp$ in $L^2(\mathbb{T}^2 \times (-d+\zeta/2, -\zeta/2))$ (by Lemma 3.1 applied with $\zeta/2$), $\frac{1}{2}(u_{n, 1} + V_n) \to U$ uniformly, and $\tilde\psi_{0, n} \to \psi_0$ uniformly, we find
$$
\frac{\widetilde{Q}_n - g a_n}{\delta_n} \int \frac{\tilde\psi_{0, n}}{\frac{1}{2}(u_{n, 1} + V_n)} \to \int_{\mathbb{T}^2 \times (-d+\zeta/2, -\zeta/2)} \frac{\hat\wp}{U} \psi_0 = 0
$$
(since $\langle \hat\wp \rangle_x = 0$), while the integral multiplying $(\widetilde{Q}_n - g a_n)/\delta_n$ converges to $L_x \int_{W_0} \psi_0 / U > 0$. Thus $(\widetilde{Q}_n - g a_n)/\delta_n \to 0$. Returning to (3.10) yields $(u_{n, 1} - V_n)/\delta_n \to -\hat\wp / U$ strongly in $L^2(\mathbb{T}^2 \times (-d + \zeta/2, -\zeta/2))$, and therefore $|\mathbf{u}_n - V_n \mathbf{e}_1|^2 / \delta_n^2 \to \hat\wp^2 / U^2 + \hat{z}_2^2 + \hat{z}_3^2$ strongly in $L^1(\mathbb{T}^2 \times (-d + \zeta/2, -\zeta/2))$.

Now apply (3.11) with $F = |\mathbf{u}_n - V_n \mathbf{e}_1|^2 / \delta_n^2$ and use (2.3): for every $\psi \in C_c^\infty(W_0)$,
$$
\int_{\mathbb{T}^2 \times (-d+\zeta/2, -\zeta/2)} \frac{|\mathbf{u}_n - V_n \mathbf{e}_1|^2}{\delta_n^2} \tilde\psi_n \, dx\,dy\,dz
= \frac{C_{\Gamma, n}}{\delta_n^2} \int_{W_0} u_{n, 1}(0, y_0, z_0) \psi(y_0, z_0)\,dy_0\,dz_0.
$$
As $n \to \infty$, the left-hand side converges to $L_x \int_{W_0} (E_0 / U^2) \psi\,dy\,dz$ by (3.6), while $\int_{W_0} u_{n, 1}(0, \cdot) \psi \to \int_{W_0} U \psi$. Evaluating first at $\psi = \psi_0$ (for which $\int_{W_0} U \psi_0 > 0$) shows that $C_{\Gamma, n} / (L_x \delta_n^2) \to c_{0, \zeta}$ for some $c_{0, \zeta} \in \mathbb{R}$; then for arbitrary $\psi \in C_c^\infty(W_0)$, $\int_{W_0} (E_0 / U^2 - c_{0, \zeta} U) \psi = 0$, so $E_0(z)/U(z)^3 = c_{0, \zeta}$ on $(-d + \zeta, -\zeta)$ (note $E_0$ is independent of $y$ since $a_{\mathbf{k}} = 0$ on $N(U)^+$). Since these intervals overlap as $\zeta \to 0^+$ and $E_0, U$ are continuous on $[-d, 0]$, $E_0(z) / U(z)^3$ equals a single constant $c_0$ on $[-d, 0]$, giving (1.12) via (3.7). Evaluating at $z = -d$, where $Q_{(k, 0)}(-d) > 0$ and not all $a_k$ vanish, gives $c_0 = E_0(-d)/U(-d)^3 > 0$.

(2) Differentiating $E_0(z) / U(z)^3 = c_0$ on $[-d, 0]$ (using $Q_{(k, 0)}' = q_{(k, 0)} Q_{(k, 0)}$ and $q_{(k, 0)}' = 2(U'/U) q_{(k, 0)} + k^2 - q_{(k, 0)}^2$; verified in `verify.py`, Section 3) gives
$$
\sum_{(k, 0) \in N_{\mathrm{2D}}(U)} a_k^2 Q_{(k, 0)}(z)^2 \left[ 4 q_{(k, 0)}(z) + \frac{U'(z)}{U(z)} \left( \frac{q_{(k, 0)}(z)^2}{k^2} - 3 \right) \right] = 0 \qquad \text{for all } z \in [-d, 0]. \tag{3.12}
$$
Set $\mathcal{A}(z) := 4 \sum a_k^2 Q_{(k, 0)}^2 q_{(k, 0)}$ and $\mathcal{B}(z) := \sum a_k^2 Q_{(k, 0)}^2 (3 - q_{(k, 0)}^2 / k^2)$, so (3.12) reads $(U'/U)\mathcal{B} = \mathcal{A}$. At $z = -d$, $q_{(k, 0)}(-d) = 0$, so $\mathcal{A}(-d) = 0$ and $\mathcal{B}(-d) = 3 \sum a_k^2 Q_{(k, 0)}(-d)^2 > 0$, forcing $U'(-d) = 0$. For every $z \in (-d, 0]$, $\mathcal{A}(z) > 0$ (as $Q_{(k, 0)} > 0$ and $q_{(k, 0)} > 0$), so neither $U'(z)$ nor $\mathcal{B}(z)$ can vanish on $(-d, 0]$. Since $\mathcal{B}$ is continuous on $[-d, 0]$ with $\mathcal{B}(-d) > 0$, we have $\mathcal{B}(z) > 0$ for all $z \in [-d, 0]$, and hence $U'(z) = U(z) \mathcal{A}(z) / \mathcal{B}(z) > 0$ for all $z \in (-d, 0]$. By induction, if $U \in C^j([-d, 0])$ ($j \ge 1$), then each $q_{(k, 0)} \in C^j([-d, 0])$ (from its Riccati ODE) and $Q_{(k, 0)} \in C^{j+1}([-d, 0])$, so $\mathcal{A}, \mathcal{B} \in C^j([-d, 0])$ with $\mathcal{B} > 0$, hence $U' = U \mathcal{A}/\mathcal{B} \in C^j([-d, 0])$, i.e., $U \in C^{j+1}([-d, 0])$. Thus $U \in C^\infty([-d, 0])$. Differentiating $U' = U \mathcal{A}/\mathcal{B}$ at $z = -d$ using $\mathcal{A}(-d) = 0$ and $q_{(k, 0)}'(-d) = k^2$ gives
$$
U''(-d) = \frac{4}{3} U(-d) \frac{\sum a_k^2 Q_{(k, 0)}(-d)^2 k^2}{\sum a_k^2 Q_{(k, 0)}(-d)^2} \in \left[ \frac{4}{3} k_{\min}^2 U(-d),\, \frac{4}{3} k_{\max}^2 U(-d) \right].
$$

(3) If only $a_{k_0} \neq 0$, set $\xi(z) := q_{(k_0, 0)}(z) / k_0$. Then $\mathcal{B}(z) > 0$ gives $0 \le \xi(z) < \sqrt{3}$ on $[-d, 0]$, and (3.12) gives $U'/U = 4 k_0 \xi / (3 - \xi^2)$. Substituting into the Riccati ODE for $q_{(k_0, 0)}$ gives $\xi' = k_0 \frac{(1 + \xi^2)(3 + \xi^2)}{3 - \xi^2}$, i.e., $\frac{d}{dz} \mathcal{Z}(\xi(z)) = k_0$ with $\xi(-d) = 0$. Integrating yields $\mathcal{Z}(\xi(z)) = k_0(z + d)$ on $[-d, 0]$. Since $\xi(0) < \sqrt{3}$, $k_0 d = \mathcal{Z}(\xi(0)) < z_*$. Finally, $\frac{d}{dz} \log U(z) = \frac{4 k_0 \xi}{3 - \xi^2} = \frac{d}{dz} \log U_{0, k_0}(z)$ and $U_{0, k_0}(-d) = 1$, so $U(z) = U(-d) U_{0, k_0}(z)$. $\square$


---

## 4. Function Spaces, Elliptic Estimates, and Transport Estimates

### 4.1. Normalized Sobolev spaces and constant conventions

Throughout Sections 4–7, fix $d = 1$, $r = \frac{4}{5}$, an integer $s \ge 6$, and $\kappa \in (0, \frac{1}{5}]$. Set $\kappa_1 := \kappa$, $\kappa_2 := r\kappa = \frac{4}{5}\kappa$, $k_0 := 2\kappa \le \frac{2}{5}$, $L_x := 2\pi/\kappa$, $L_y := 2\pi/\kappa_2 = 5\pi/(2\kappa)$, $\mathbb{T}_{L_y} := \mathbb{R}/L_y\mathbb{Z}$, $\Sigma := \mathbb{T}_{L_y} \times (-1, 0)$, $\mathbb{T}^2 := (\mathbb{R}/L_x\mathbb{Z}) \times \mathbb{T}_{L_y}$, and $\Omega^0 := \mathbb{T}^2 \times (-1, 0)$. Recall $U_0 := U_{0, k_0}$, $\bar{V}_0 := \int_{-1}^0 U_0(z)\,dz$, $Q_{20} := Q_{(k_0, 0)}$, $Q_{11} := Q_{(\kappa_1, \kappa_2)}$, and $E_0(z) = c_{0, *} U_0(z)^3$ from Proposition 2.4, and define
$$
\eta_0(x) := \cos(k_0 x), \qquad \eta_1(x, y) := \cos(\kappa_1 x)\cos(\kappa_2 y),
$$
$$
\chi_{20}(x, z) := -\frac{Q_{20}(z)}{k_0}\sin(k_0 x), \qquad \chi_{11}(x, y, z) := -\frac{Q_{11}(z)}{\kappa_1}\sin(\kappa_1 x)\cos(\kappa_2 y). \tag{4.1}
$$
By Lemma 2.3(1), both $\chi_{20}$ and $\chi_{11}$ are `oe`, $\Lambda^\diamond$-periodic, and solve $\nabla \cdot (U_0^{-2} \nabla \chi) = 0$ in $\Omega^0$ with $\partial_z \chi|_{z=-1} = 0$, $U_0(0)^{-2} \partial_z \chi_{20}|_{z=0} = \partial_x \eta_0$, $U_0(0)^{-2} \partial_z \chi_{11}|_{z=0} = \partial_x \eta_1$, $\partial_x \chi_{20}|_{z=0} = -N_0(\mathbf{k}^{(0)}) \eta_0$, $\partial_x \chi_{11}|_{z=0} = -N_0(\mathbf{k}^{(1)}) \eta_1$, and $\langle |\nabla \chi_{20}|^2 \rangle_x = E_0(z)$.

For each integer $m \ge 0$ and real-valued functions, we equip $H^m(\Sigma)$, $H^m(\Omega^0)$, and $H^m(\mathbb{T}^2)$ with the normalized norms
$$
\|g\|_{H^m_{y, z}}^2 := \sum_{\alpha_2 + \alpha_3 \le m} \frac{1}{L_y} \int_{\Sigma} |\partial_y^{\alpha_2} \partial_z^{\alpha_3} g(y, z)|^2\,dy\,dz, \qquad
\|h\|_{H^m(\mathbb{T}^2)}^2 := \sum_{\alpha_1 + \alpha_2 \le m} \langle |\partial_x^{\alpha_1} \partial_y^{\alpha_2} h|^2 \rangle_{\mathbb{T}^2},
$$
$$
\|f\|_{H^m}^2 := \sum_{|\alpha| \le m} \langle |\partial^\alpha f|^2 \rangle_{\Omega^0}
= \sum_{j=0}^m \frac{1}{L_x} \int_0^{L_x} \|\partial_x^j f(x, \cdot)\|_{H^{m-j}_{y, z}}^2\,dx, \tag{4.2}
$$
writing $\|f\|_{L^2} := \|f\|_{H^0}$, $\|g\|_{L^2_{y, z}} := \|g\|_{H^0_{y, z}}$, and $\|h\|_{L^2(\mathbb{T}^2)} := \|h\|_{H^0(\mathbb{T}^2)}$; for non-periodic functions on $(0, L_x) \times \Sigma$, $\|f\|_{H^m((0, L_x) \times \Sigma)}$ is defined by the same right-hand side of (4.2). For vector- and matrix-valued fields we set $\|\mathbf{F}\|_{H^m}^2 := \sum_i \|F_i\|_{H^m}^2$ and $\|A\|_{H^m}^2 := \sum_{i, j} \|A_{ij}\|_{H^m}^2$, and for $C^m$ functions $\|a\|_{C^m} := \max_{|\alpha| \le m} \|\partial^\alpha a\|_{L^\infty}$. (For fixed $\kappa$, (4.2) differs from the unnormalized Sobolev norm only by the factor $(L_x L_y)^{-1/2}$, so Theorem 1.1(3)–(4) holds in either normalization upon adjusting $C(s, \kappa)$.) Note that $\|1\|_{H^m} = \|1\|_{H^m(\mathbb{T}^2)} = 1$, that $\|f\|_{H^m} = \|f\|_{H^m_{y, z}}$ when $\partial_x f = 0$, and that $\|f - \langle f \rangle_{\Omega^0}\|_{H^m} \le \|f\|_{H^m}$ (since $\|f - \langle f \rangle_{\Omega^0}\|_{L^2}^2 = \|f\|_{L^2}^2 - \langle f \rangle_{\Omega^0}^2$ and all derivatives of order $\ge 1$ are unchanged).

For $\mathrm{p} \in \{\mathrm{ee}, \mathrm{oe}, \mathrm{eo}, \mathrm{oo}\}$, let $H^m_{\diamond, \mathrm{p}}$ (respectively $H^m_{\diamond, \mathrm{p}}(\mathbb{T}^2)$) denote the closed subspace of real-valued, $\Lambda^\diamond$-periodic functions in $H^m(\Omega^0)$ (respectively $H^m(\mathbb{T}^2)$) of parity $\mathrm{p}$. Set
$$
H^m_{\diamond, +} := H^m_{\diamond, \mathrm{ee}} \times H^m_{\diamond, \mathrm{oo}} \times H^m_{\diamond, \mathrm{oe}}, \qquad
H^m_{\diamond, -} := H^m_{\diamond, \mathrm{oo}} \times H^m_{\diamond, \mathrm{ee}} \times H^m_{\diamond, \mathrm{eo}},
$$
$$
H^m_{\diamond, \mathrm{ee}, \mathrm{ind}} := \{ v \in H^m_{\diamond, \mathrm{ee}} : \partial_x v = 0 \}, \qquad
H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0} := \{ v \in H^m_{\diamond, \mathrm{ee}, \mathrm{ind}} : \langle v \rangle_{\Omega^0} = 0 \},
$$
and define $H^m_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2) := \{ h \in H^m_{\diamond, \mathrm{ee}}(\mathbb{T}^2) : \langle h \rangle_{\mathbb{T}^2} = \langle h \eta_0 \rangle_{\mathbb{T}^2} = \langle h \eta_1 \rangle_{\mathbb{T}^2} = 0 \}$, with the orthogonal projection
$$
\mathbb{P}_\perp h := h - \langle h \rangle_{\mathbb{T}^2} - 2 \langle h \eta_0 \rangle_{\mathbb{T}^2} \eta_0 - 4 \langle h \eta_1 \rangle_{\mathbb{T}^2} \eta_1. \tag{4.3}
$$
Since $\langle \eta_0^2 \rangle_{\mathbb{T}^2} = \frac{1}{2}$ and $\langle \eta_1^2 \rangle_{\mathbb{T}^2} = \frac{1}{4}$, on $H^m_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$ the projection $\mathbb{P}_\perp$ annihilates precisely the Fourier modes $(m_1 \kappa_1, n_1 \kappa_2)$ with $(m_1, n_1) \in \{(0, 0), (\pm 2, 0), (\pm 1, \pm 1)\}$, and satisfies $\|\mathbb{P}_\perp h\|_{H^m(\mathbb{T}^2)} \le \|h\|_{H^m(\mathbb{T}^2)}$. We write $\nabla_\perp := (\partial_y, \partial_z)$, and for $f \in L^2(\Omega^0)$ we denote its horizontal Fourier coefficients by $f_{\mathbf{k}}(z) := \langle f(\cdot, z) e^{-i \mathbf{k} \cdot (\cdot)} \rangle_{\mathbb{T}^2}$ ($\mathbf{k} \in \Lambda^*$), so that $\langle |f|^2 \rangle_{\Omega^0} = \sum_{\mathbf{k} \in \Lambda^*} \|f_{\mathbf{k}}\|_{L^2(-1, 0)}^2$ by Plancherel's theorem.

*Constant convention.* Throughout Sections 4–7, $C$ denotes an absolute positive constant, $C_m$ depends only on $m$ (independent of $\kappa$ and $s$), $C_{m, \kappa}$ depends only on $(m, \kappa)$, and $C_\kappa$ depends only on $(s, \kappa)$; none of these depends on $(\delta, \varepsilon, \bar{V}, a_0, \nu, \sigma)$ or on the unknown fields. Values of generic constants may increase from line to line; fixed constants tracked across steps carry subscripts or superscripts. We write $O(X)$ and $O_\kappa(X)$ for quantities bounded in absolute value (or in the stated norm) by $C X$ and $C_\kappa X$, respectively.

**Lemma 4.1 (Trace, embedding, algebra, binomial series, and four-point difference).**
1. *(Trace and interpolation.) For every complex-valued $u \in H^1(-1, 0)$ and every $z \in [-1, 0]$, $|u(z)|^2 \le \|u\|_{L^2(-1, 0)}^2 + 2 \|u\|_{L^2(-1, 0)} \|u'\|_{L^2(-1, 0)}$. Consequently, for every integer $m \ge 1$, $f \in H^m(\Omega^0)$, and $z \in [-1, 0]$,*
   $$
   \|f(\cdot, z)\|_{H^{m-1}(\mathbb{T}^2)}^2 \le \|f\|_{H^{m-1}}^2 + 2 \|f\|_{H^{m-1}} \|f\|_{H^m} \le 3 \|f\|_{H^{m-1}} \|f\|_{H^m} \le 3 \|f\|_{H^m}^2. \tag{4.4}
   $$
2. *(Sobolev embedding.) For every integer $m \ge 2$, $H^m(\Omega^0) \hookrightarrow C^{m-2}(\overline{\Omega^0})$, $H^m(\Sigma) \hookrightarrow C^{m-2}(\overline{\Sigma})$, and $H^m(\mathbb{T}^2) \hookrightarrow C^{m-2}(\mathbb{T}^2)$, with $\|f\|_{C^{m-2}} \le C_{2, \kappa} \|f\|_{H^m}$ in each case.*
3. *(Multiplier and Banach algebra.) For every $m \ge 0$, $a \in C^m(\overline{\Omega^0})$, and $f \in H^m(\Omega^0)$, $\|a f\|_{H^m} \le C_m \|a\|_{C^m} \|f\|_{H^m}$ (and analogously on $\Sigma$, $(0, L_x) \times \Sigma$, and $\mathbb{T}^2$, with $C_m$ independent of $\kappa$). For every $m \ge 3$, there exists $K_{m, \kappa} \ge \max(1, C_{2, \kappa})$ such that $\|f g\|_X \le K_{m, \kappa} \|f\|_X \|g\|_X$ for all $f, g \in X$, where $X$ is any of $H^m(\Omega^0)$, $H^m(\Sigma)$, or $H^m(\mathbb{T}^2)$.*
4. *(Binomial series.) Let $m \ge 3$, let $X$ be $H^m(\Omega^0)$ or $H^m(\mathbb{T}^2)$, and let $\gamma \in \mathbb{R}$. On the open ball $B_X := \{ w \in X : \|w\|_X < (2 K_{m, \kappa})^{-1} \}$, we have $\|w\|_{L^\infty} < \frac{1}{2}$ and the map $w \mapsto (1 + w)^\gamma = \sum_{n=0}^\infty \binom{\gamma}{n} w^n$ is $C^\infty$ from $B_X$ to $X$, with bounded Fréchet derivatives of every order, $D[(1+w)^\gamma][h] = \gamma(1+w)^{\gamma-1} h$, and $D^2[(1+w)^\gamma][h_1, h_2] = \gamma(\gamma - 1)(1+w)^{\gamma-2} h_1 h_2$. It maps `ee` $\Lambda^\diamond$-periodic functions to `ee` $\Lambda^\diamond$-periodic functions.*
5. *(Four-point difference.) Let $\mathcal{F} : \mathcal{U} \to Y$ be a $C^2$ map on a convex open subset $\mathcal{U}$ of a Banach space $X$ into a Banach space $Y$, with $\sup_{x \in \mathcal{U}} \|D^2 \mathcal{F}(x)\| \le M$. For any $x_*, x_1, x_2, x_1^0, x_2^0 \in \mathcal{U}$, writing $\Delta_{12} x := (x_1 - x_2) - (x_1^0 - x_2^0)$ and $\Delta_{12} \mathcal{F} := (\mathcal{F}(x_1) - \mathcal{F}(x_2)) - (\mathcal{F}(x_1^0) - \mathcal{F}(x_2^0))$,*
   $$
   \|\Delta_{12} \mathcal{F} - D\mathcal{F}(x_*)[\Delta_{12} x]\|_Y
   \le M \max_{i=1, 2} \|x_i - x_*\|_X \, \|\Delta_{12} x\|_X
   + M \max_{i=1, 2} \|x_i - x_i^0\|_X \, \|x_1^0 - x_2^0\|_X. \tag{4.5}
   $$

*Proof.*
(1) For $u \in H^1(-1, 0)$ (identified with its continuous representative) and $z, t \in [-1, 0]$, $|u(z)|^2 - |u(t)|^2 = \int_t^z 2\operatorname{Re}(\overline{u} u') \le 2 \|u\|_{L^2(-1, 0)} \|u'\|_{L^2(-1, 0)}$; integrating in $t \in [-1, 0]$ gives the 1D bound. Applying it to $\partial_x^{\alpha_1} \partial_y^{\alpha_2} f(x, y, \cdot)$ for $\alpha_1 + \alpha_2 \le m - 1$, averaging over $\mathbb{T}^2$, and applying Cauchy–Schwarz first on $\mathbb{T}^2$ and then over $(\alpha_1, \alpha_2)$ gives $\|f(\cdot, z)\|_{H^{m-1}(\mathbb{T}^2)}^2 \le \|f\|_{H^{m-1}}^2 + 2 \|f\|_{H^{m-1}} \|\partial_z f\|_{H^{m-1}}$, yielding (4.4) since $\|\partial_z f\|_{H^{m-1}} \le \|f\|_{H^m}$ and $\|f\|_{H^{m-1}} \le \|f\|_{H^m}$.

(2) For $f \in H^2(\Omega^0)$ and $\mathbf{k} \in \Lambda^*$, (1) and Young's inequality yield
$$
(1 + |\mathbf{k}|^2)^{3/2} \|f_{\mathbf{k}}\|_{C^0([-1, 0])}^2
\le 2 (1 + |\mathbf{k}|^2)^2 \|f_{\mathbf{k}}\|_{L^2(-1, 0)}^2 + (1 + |\mathbf{k}|^2) \|f_{\mathbf{k}}'\|_{L^2(-1, 0)}^2.
$$
Since $\sum_{\mathbf{k} \in \Lambda^*} (1 + |\mathbf{k}|^2)^{-3/2} < \infty$ (as $|\mathbf{k}|^2 \ge \kappa_2^2 (m_1^2 + n_1^2)$), Cauchy–Schwarz and Plancherel give $\sum_{\mathbf{k} \in \Lambda^*} \|f_{\mathbf{k}}\|_{C^0([-1, 0])} \le C_{2, \kappa} \|f\|_{H^2}$, so the Fourier series converges uniformly to a continuous representative on $\overline{\Omega^0}$. On $\Sigma$, $(1 + k_2^2) \|g_{k_2}\|_{C^0([-1, 0])}^2 \le 3(1 + k_2^2)(\|g_{k_2}\|_{L^2}^2 + \|g_{k_2}'\|_{L^2}^2)$ and $\sum_{n \in \mathbb{Z}} (1 + n^2 \kappa_2^2)^{-1} < \infty$ give $\|g\|_{C^0(\overline{\Sigma})} \le C_{2, \kappa} \|g\|_{H^2_{y, z}}$. On $\mathbb{T}^2$, $\sum_{\mathbf{k} \in \Lambda^*} (1 + |\mathbf{k}|^2)^{-2} < \infty$ gives $\|h\|_{C^0(\mathbb{T}^2)} \le C_{2, \kappa} \|h\|_{H^2(\mathbb{T}^2)}$. Applying the $m = 2$ bound to $\partial^\alpha f$ for $|\alpha| \le m - 2$ yields $H^m \hookrightarrow C^{m-2}$ with the same constant $C_{2, \kappa}$.

(3) The smooth-multiplier bound follows from the Leibniz rule and the triangle inequality. For $m \ge 3$ and any multi-indices $\beta, \gamma$ with $|\beta| + |\gamma| \le m$, we have $\min(|\beta|, |\gamma|) \le \lfloor m/2 \rfloor \le m - 2$. Placing the lower-order factor in $L^\infty$ via (2) and the other factor in $L^2$ gives $\|(\partial^\beta f)(\partial^\gamma g)\|_{L^2} \le C_{2, \kappa} \|f\|_X \|g\|_X$; summing over the Leibniz expansion (justified by approximating in $X$ by smooth functions, or directly since $f, g \in C^{m-2}$) gives $\|f g\|_X \le K_{m, \kappa} \|f\|_X \|g\|_X$.

(4) Since $K_{m, \kappa} \ge C_{2, \kappa}$, $\|w\|_{L^\infty} \le C_{2, \kappa} \|w\|_X < \frac{1}{2}$ on $B_X$. By induction, $\|w^n\|_X \le K_{m, \kappa}^{n-1} \|w\|_X^n$ for $n \ge 1$. For any $j \ge 0$, the $j$-th Fréchet derivative of $w \mapsto w^n$ ($n \ge \max(j, 1)$) is bounded in operator norm by $\frac{n!}{(n-j)!} K_{m, \kappa}^{n-1} \|w\|_X^{n-j} \le K_{m, \kappa}^{j-1} \frac{n!}{(n-j)!} 2^{-(n-j)}$ on $B_X$. Because the scalar binomial series $\sum_{n=0}^\infty \binom{\gamma}{n} t^n$ has radius of convergence $1 > \frac{1}{2}$, the series and all its termwise Fréchet derivatives converge uniformly in operator norm on $B_X$, yielding a $C^\infty$ map with bounded derivatives of all orders; by (2), it coincides pointwise with $(1 + w)^\gamma$ and preserves $\Lambda^\diamond$-periodicity and `ee` parity.

(5) Set $x_t := x_2 + t(x_1 - x_2)$ and $x_t^0 := x_2^0 + t(x_1^0 - x_2^0)$ for $t \in [0, 1]$. By the fundamental theorem of calculus,
$$
\Delta_{12} \mathcal{F} - D\mathcal{F}(x_*)[\Delta_{12} x]
= \int_0^1 \big(D\mathcal{F}(x_t) - D\mathcal{F}(x_*)\big)[\Delta_{12} x]\,dt
+ \int_0^1 \big(D\mathcal{F}(x_t) - D\mathcal{F}(x_t^0)\big)[x_1^0 - x_2^0]\,dt.
$$
Since $\|x_t - x_*\|_X \le \max_{i=1,2} \|x_i - x_*\|_X$ and $\|x_t - x_t^0\|_X \le \max_{i=1,2} \|x_i - x_i^0\|_X$, the mean-value bound $\|D\mathcal{F}(a) - D\mathcal{F}(b)\| \le M \|a - b\|_X$ yields (4.5). $\square$

### 4.2. Elliptic and div-curl estimates

For each integer $m \ge 0$, set $Z^m := \{ \nabla \phi : \phi \in H^{m+1}(\Omega^0),\; \langle \phi \rangle_{\Omega^0} = 0 \} \subset H^m(\Omega^0; \mathbb{R}^3)$. Since any $\phi \in H^1(\Omega^0)$ with $\langle \phi \rangle_{\Omega^0} = 0$ satisfies $\|\phi_{\mathbf{0}}\|_{L^2(-1, 0)} \le \|\phi_{\mathbf{0}}'\|_{L^2(-1, 0)}$ and $\|\phi_{\mathbf{k}}\|_{L^2(-1, 0)} \le \kappa_2^{-1} |\mathbf{k}| \|\phi_{\mathbf{k}}\|_{L^2(-1, 0)}$ for $\mathbf{k} \neq \mathbf{0}$, we have $\|\phi\|_{L^2} \le \kappa_2^{-1} \|\nabla \phi\|_{L^2}$ (as $\kappa_2 \le \frac{4}{25} < 1$), so $Z^m$ is a closed subspace of $H^m(\Omega^0; \mathbb{R}^3)$.

**Lemma 4.2 (Elliptic and div-curl estimates on $\Omega^0$).**
1. *(Divergence-form Neumann problem.) For every $m \ge 0$ and $\mathbf{F} \in H^m(\Omega^0; \mathbb{R}^3)$, there is a unique $\phi \in H^{m+1}(\Omega^0)$ with $\langle \phi \rangle_{\Omega^0} = 0$ such that $\int_{\Omega^0} \nabla \phi \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F} \cdot \nabla \theta$ for all $\theta \in H^1(\Omega^0)$ (so $\Delta \phi = \nabla \cdot \mathbf{F}$ in $\Omega^0$ and $\partial_z \phi = F_3$ on $z = -1, 0$ when $m \ge 1$). Writing $\mathcal{G}_\Delta \mathbf{F} := \nabla \phi \in Z^m$, there is a $\kappa$-independent constant $C_m^{\mathrm{ell}} > 0$ such that $\|\mathcal{G}_\Delta \mathbf{F}\|_{H^m} \le C_m^{\mathrm{ell}} \|\mathbf{F}\|_{H^m}$. If $\mathbf{F} \in H^m_{\diamond, +}$, then $\phi \in H^{m+1}_{\diamond, \mathrm{oe}}$ and $\mathcal{G}_\Delta \mathbf{F} \in H^m_{\diamond, +}$.*
2. *(Non-divergence Neumann problem, zero $(0, 0)$ mode.) For every $m \ge 1$ and $f \in H^{m-1}(\Omega^0)$ with $f_{\mathbf{0}} \equiv 0$, there is a unique $\phi \in H^{m+1}(\Omega^0)$ with $\phi_{\mathbf{0}} \equiv 0$ solving $\int_{\Omega^0} \nabla \phi \cdot \nabla \theta = -\int_{\Omega^0} f \theta$ for all $\theta \in H^1(\Omega^0)$ (i.e., $\Delta \phi = f$ in $\Omega^0$, $\partial_z \phi|_{z=-1, 0} = 0$). It satisfies $\|\phi\|_{H^{m+1}} \le C_{m, \kappa} \|f\|_{H^{m-1}}$ (hence $\|\nabla \phi\|_{H^m} \le C_{m, \kappa} \|f\|_{H^{m-1}}$), and preserves $\Lambda^\diamond$-periodicity and parity.*
3. *(Zero-$z$-mean Neumann problem.) For every $m \ge 0$ and $f \in H^m(\Omega^0)$ with $\int_{-1}^0 f(x, y, z)\,dz = 0$ a.e., the unique $\phi \in H^{m+1}(\Omega^0)$ with $\langle \phi \rangle_{\Omega^0} = 0$ solving $\int_{\Omega^0} \nabla \phi \cdot \nabla \theta = -\int_{\Omega^0} f \theta$ for all $\theta \in H^1(\Omega^0)$ satisfies $\|\nabla \phi\|_{H^m} \le \sqrt{2}\, C_m^{\mathrm{ell}} \|f\|_{H^m}$ (independent of $\kappa$).*
4. *(Flat-slab div-curl.) For every $m \ge 1$ and $\mathbf{g} \in H^{m-1}_{\diamond, -}$ satisfying $\int_{\Omega^0} \mathbf{g} \cdot \nabla \theta = 0$ for all $\theta \in C_c^\infty(\Omega^0)$, there exists a linearly assigned field $\mathbf{b} = \mathcal{B}(\mathbf{g}) \in H^m_{\diamond, +}$ (independent of $m$) with $\nabla \times \mathbf{b} = \mathbf{g}$ in $H^{m-1}(\Omega^0)$ and $\|\mathbf{b}\|_{H^m} \le C_{m, \kappa} \|\mathbf{g}\|_{H^{m-1}}$. Moreover, if $g_3 \equiv 0$, then $\|\mathbf{b}\|_{H^1} \le C \|(g_1, g_2)\|_{L^2}$ and $\|\mathbf{b}\|_{L^2} + \|b_1|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C \|(g_1, g_2)\|_{L^2}$ with an absolute constant $C$.*
5. *(Weighted and variable-coefficient Neumann problems.) There exists $\kappa_0(s) \in (0, \frac{1}{5}]$ such that for all $\kappa \in (0, \kappa_0(s))$ and all $0 \le m \le s$, there is a bounded linear operator $\mathcal{G}_{U_0} : H^m(\Omega^0; \mathbb{R}^3) \to Z^m$ (independent of $m$) assigning to $\mathbf{F}$ the unique $\nabla \phi \in Z^m$ solving $\int_{\Omega^0} U_0^{-2} \nabla \phi \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F} \cdot \nabla \theta$ for all $\theta \in H^1(\Omega^0)$, with*
   $$
   \|\mathcal{G}_{U_0} \mathbf{F}\|_{H^m} \le 2 C_m^{\mathrm{ell}} \|\mathbf{F}\|_{H^m}, \qquad
   \|(\mathcal{G}_{U_0} - \mathcal{G}_\Delta)\mathbf{F}\|_{H^m} \le C_m \kappa^2 \|\mathbf{F}\|_{H^m}. \tag{4.6}
   $$
   *Furthermore, for each $m \in \{3, \dots, s\}$ there exists $\rho_{m, \kappa} > 0$ such that on $\mathcal{A}_m := \{ A \in H^m(\Omega^0; \mathbb{R}^{3 \times 3}) : \|A - U_0^{-2} I\|_{H^m} < \rho_{m, \kappa} \}$, the problem $\int_{\Omega^0} (A \nabla \phi) \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F} \cdot \nabla \theta$ ($\forall \theta \in H^1(\Omega^0)$, $\langle \phi \rangle_{\Omega^0} = 0$) has a unique solution $\nabla \phi =: \mathcal{G}(A, \mathbf{F}) \in Z^m$ (independent of $m$), satisfying $\nabla \cdot (A \nabla \phi) = \nabla \cdot \mathbf{F}$ in $\Omega^0$ and $(A \nabla \phi)_3 = F_3$ on $z = -1, 0$. The map $(A, \mathbf{F}) \mapsto \mathcal{G}(A, \mathbf{F})$ is $C^\infty$ from $\mathcal{A}_m \times H^m(\Omega^0; \mathbb{R}^3)$ to $Z^m$, with bounded derivatives of every order on $\mathcal{A}_m \times \{ \|\mathbf{F}\|_{H^m} < R \}$ for each $R > 0$, and $D_A \mathcal{G}(U_0^{-2} I, \mathbf{F})[\dot{A}] = -\mathcal{G}_{U_0}(\dot{A}\, \mathcal{G}_{U_0} \mathbf{F})$, $D_{\mathbf{F}} \mathcal{G}(U_0^{-2} I, \mathbf{F})[\dot{\mathbf{F}}] = \mathcal{G}_{U_0} \dot{\mathbf{F}}$. If $A$ is $\Lambda^\diamond$-periodic with $A_{11}, A_{22}, A_{33}$ `ee`, $A_{12} = A_{21} = 0$, $A_{13}, A_{31}$ `oe`, and $A_{23}, A_{32}$ `eo`, then $\mathcal{G}(A, \cdot)$ maps $H^m_{\diamond, +}$ into $H^m_{\diamond, +}$.*

*Proof.*
(1) Uniqueness in $H^1(\Omega^0)$ follows by testing with $\phi$. We solve mode by mode in $\mathbf{k} = (k_1, k_2) \in \Lambda^*$, writing $K := |\mathbf{k}|$. For $\mathbf{k} = \mathbf{0}$, take $\phi_{\mathbf{0}} \in H^{m+1}(-1, 0)$ with $\phi_{\mathbf{0}}' = F_{3, \mathbf{0}}$ and $\int_{-1}^0 \phi_{\mathbf{0}} = 0$, so $\|\partial_z^j \phi_{\mathbf{0}}'\|_{L^2} = \|\partial_z^j F_{3, \mathbf{0}}\|_{L^2}$ for $0 \le j \le m$. For $\mathbf{k} \neq \mathbf{0}$, Lax–Milgram on $H^1(-1, 0)$ gives a unique $\phi_{\mathbf{k}} \in H^1(-1, 0)$ satisfying
$$
\int_{-1}^0 \big(\phi_{\mathbf{k}}' \overline{\vartheta'} + K^2 \phi_{\mathbf{k}} \overline{\vartheta}\big)\,dz
= \int_{-1}^0 \big(F_{3, \mathbf{k}} \overline{\vartheta'} - (i k_1 F_{1, \mathbf{k}} + i k_2 F_{2, \mathbf{k}}) \overline{\vartheta}\big)\,dz \qquad \forall \vartheta \in H^1(-1, 0).
$$
Taking $\vartheta = \phi_{\mathbf{k}}$ and applying Cauchy–Schwarz yields $\|\phi_{\mathbf{k}}'\|_{L^2}^2 + K^2 \|\phi_{\mathbf{k}}\|_{L^2}^2 \le \|\mathbf{F}_{\mathbf{k}}\|_{L^2}^2$. Distributionally on $(-1, 0)$, $\phi_{\mathbf{k}}'' = K^2 \phi_{\mathbf{k}} + i k_1 F_{1, \mathbf{k}} + i k_2 F_{2, \mathbf{k}} + F_{3, \mathbf{k}}'$. By induction on $j = 0, 1, \dots, m$, we have $\phi_{\mathbf{k}} \in H^{j+1}(-1, 0)$ and, for every integer $a \ge 0$ with $a + j \le m$,
$$
K^a \big(\|\partial_z^j \phi_{\mathbf{k}}'\|_{L^2} + K \|\partial_z^j \phi_{\mathbf{k}}\|_{L^2}\big)
\le C_j \sum_{b=0}^j K^{a + j - b} \|\partial_z^b \mathbf{F}_{\mathbf{k}}\|_{L^2}.
$$
Indeed, $j = 0$ is the energy bound multiplied by $K^a$; for $j \ge 1$, $K^{a+1} \|\partial_z^j \phi_{\mathbf{k}}\|_{L^2} = K^{a+1} \|\partial_z^{j-1} \phi_{\mathbf{k}}'\|_{L^2}$ and $K^{a+2} \|\partial_z^{j-1} \phi_{\mathbf{k}}\|_{L^2}$ are both controlled by the $(j - 1)$-step with $a$ replaced by $a + 1$, while the remaining terms of $K^a \partial_z^{j-1} \phi_{\mathbf{k}}''$ are bounded by $\sqrt{2}\, K^{a+1} \|\partial_z^{j-1} \mathbf{F}_{\mathbf{k}}\|_{L^2} + K^a \|\partial_z^j F_{3, \mathbf{k}}\|_{L^2}$. Since $|k_1|^{\alpha_1} |k_2|^{\alpha_2} \le K^{\alpha_1 + \alpha_2}$ and $K^c \le 2^c(|k_1|^c + |k_2|^c)$, summing over $\mathbf{k} \in \Lambda^*$ by Plancherel gives $\phi \in H^{m+1}(\Omega^0)$ (real-valued since $\overline{\phi_{\mathbf{k}}} = \phi_{-\mathbf{k}}$) and $\|\nabla \phi\|_{H^m} \le C_m^{\mathrm{ell}} \|\mathbf{F}\|_{H^m}$. When $m \ge 1$, integrating by parts on each mode gives $\phi_{\mathbf{k}}' = F_{3, \mathbf{k}}$ at $z = -1, 0$. Parity and $\Lambda^\diamond$-periodicity follow from uniqueness under $(x, y) \mapsto (-x, y)$, $(x, -y)$, and $(x + L_x/2, y + L_y/2)$.

(2) Set $\phi_{\mathbf{0}} := 0$. For $\mathbf{k} \neq \mathbf{0}$ ($K \ge \kappa_2$), Lax–Milgram gives a unique $\phi_{\mathbf{k}} \in H^1(-1, 0)$ with $\int_{-1}^0 (\phi_{\mathbf{k}}' \overline{\vartheta'} + K^2 \phi_{\mathbf{k}} \overline{\vartheta}) = -\int_{-1}^0 f_{\mathbf{k}} \overline{\vartheta}$. Testing with $\phi_{\mathbf{k}}$ yields $\|\phi_{\mathbf{k}}'\|_{L^2}^2 + K^2 \|\phi_{\mathbf{k}}\|_{L^2}^2 \le \|f_{\mathbf{k}}\|_{L^2} \|\phi_{\mathbf{k}}\|_{L^2}$, so $K^2 \|\phi_{\mathbf{k}}\|_{L^2} \le \|f_{\mathbf{k}}\|_{L^2}$ and $K \|\phi_{\mathbf{k}}'\|_{L^2} \le \|f_{\mathbf{k}}\|_{L^2}$. Since $1 + K^2 \le (1 + \kappa_2^{-2}) K^2$, we have $(1 + K^2)\|\phi_{\mathbf{k}}\|_{L^2} + (1 + K^2)^{1/2} \|\phi_{\mathbf{k}}'\|_{L^2} \le C_{1, \kappa} \|f_{\mathbf{k}}\|_{L^2}$. Using $\phi_{\mathbf{k}}'' = K^2 \phi_{\mathbf{k}} + f_{\mathbf{k}}$, induction on $j = 2, \dots, m + 1$ gives $(1 + K^2)^{(m+1-j)/2} \|\partial_z^j \phi_{\mathbf{k}}\|_{L^2} \le C_{m, \kappa} \sum_{b=0}^{j-2} (1 + K^2)^{(m-1-b)/2} \|\partial_z^b f_{\mathbf{k}}\|_{L^2}$. Summing over $\mathbf{k} \neq \mathbf{0}$ gives $\|\phi\|_{H^{m+1}} \le C_{m, \kappa} \|f\|_{H^{m-1}}$; integration by parts gives $\partial_z \phi|_{z=-1, 0} = 0$, and uniqueness yields symmetry preservation.

(3) Set $F_3(x, y, z) := \int_{-1}^z f(x, y, t)\,dt$ and $\mathbf{F} := (0, 0, F_3)^\top$. Then $F_3|_{z=-1} = F_3|_{z=0} = 0$ and $\partial_z F_3 = f$, so $\int_{\Omega^0} \mathbf{F} \cdot \nabla \theta = -\int_{\Omega^0} f \theta$ for all $\theta \in H^1(\Omega^0)$. For $\alpha_3 = 0$, Cauchy–Schwarz on $[-1, 0]$ gives $\|\partial_x^{\alpha_1} \partial_y^{\alpha_2} F_3\|_{L^2} \le \|\partial_x^{\alpha_1} \partial_y^{\alpha_2} f\|_{L^2}$; for $\alpha_3 \ge 1$, $\partial^\alpha F_3 = \partial_x^{\alpha_1} \partial_y^{\alpha_2} \partial_z^{\alpha_3 - 1} f$. Hence $\|\mathbf{F}\|_{H^m}^2 \le 2 \|f\|_{H^m}^2$, and (1) gives $\|\nabla \phi\|_{H^m} \le \sqrt{2}\, C_m^{\mathrm{ell}} \|f\|_{H^m}$.

(4) For $i \in \{1, 2\}$ and every $\mathbf{k} \in \Lambda^*$, let $A_{i, \mathbf{k}} \in H^1_0(-1, 0)$ be the unique Lax–Milgram solution of $\int_{-1}^0 (A_{i, \mathbf{k}}' \overline{\vartheta'} + K^2 A_{i, \mathbf{k}} \overline{\vartheta}) = \int_{-1}^0 g_{i, \mathbf{k}} \overline{\vartheta}$ ($\forall \vartheta \in H^1_0(-1, 0)$). Since $A_{i, \mathbf{k}}(z) = \int_{-1}^z A_{i, \mathbf{k}}'$, we have $\|A_{i, \mathbf{k}}\|_{L^2} \le \|A_{i, \mathbf{k}}'\|_{L^2}$, so $(1 + K^2)\|A_{i, \mathbf{k}}\|_{L^2}^2 \le \|A_{i, \mathbf{k}}'\|_{L^2}^2 + K^2 \|A_{i, \mathbf{k}}\|_{L^2}^2 \le \|g_{i, \mathbf{k}}\|_{L^2} \|A_{i, \mathbf{k}}\|_{L^2}$. Thus $(1 + K^2)\|A_{i, \mathbf{k}}\|_{L^2} \le \|g_{i, \mathbf{k}}\|_{L^2}$ and $(1 + K^2)^{1/2} \|A_{i, \mathbf{k}}'\|_{L^2} \le \|g_{i, \mathbf{k}}\|_{L^2}$. Using $A_{i, \mathbf{k}}'' = K^2 A_{i, \mathbf{k}} - g_{i, \mathbf{k}}$, the same induction as in (2) gives $\|A_i\|_{H^{m+1}} \le C_m \|g_i\|_{H^{m-1}}$ (independent of $\kappa$). For $i = 3$, since $g_3$ is `eo` (odd in $y$), $g_{3, \mathbf{0}} \equiv 0$; apply (2) to $-g_3$ to obtain $A_3 \in H^{m+1}_{\diamond, \mathrm{eo}}$ solving $-\Delta A_3 = g_3$, $\partial_z A_3|_{z=-1, 0} = 0$, with $\|A_3\|_{H^{m+1}} \le C_{m, \kappa} \|g_3\|_{H^{m-1}}$. Then $\mathbf{A} \in H^{m+1}_{\diamond, -}$ is independent of $m$, and $q_A := \nabla \cdot \mathbf{A} \in H^m(\Omega^0) \subset H^1(\Omega^0)$ satisfies $q_A|_{z=-1, 0} = 0$ (since $A_{1, \mathbf{k}} = A_{2, \mathbf{k}} = A_{3, \mathbf{k}}' = 0$ at $z = -1, 0$). For every $\theta \in C_c^\infty(\Omega^0)$, integrating by parts gives $\int_{\Omega^0} \nabla q_A \cdot \nabla \theta = \int_{\Omega^0} (\Delta \mathbf{A}) \cdot \nabla \theta = -\int_{\Omega^0} \mathbf{g} \cdot \nabla \theta = 0$. By density of $C_c^\infty(\Omega^0)$ in $\{ \theta \in H^1(\Omega^0) : \theta|_{z=-1, 0} = 0 \}$, $\|\nabla q_A\|_{L^2} = 0$, so $q_A \equiv 0$. Setting $\mathbf{b} := \nabla \times \mathbf{A} \in H^m_{\diamond, +}$ (parity verified in `verify.py`, Section 1), we obtain $\nabla \times \mathbf{b} = \nabla(\nabla \cdot \mathbf{A}) - \Delta \mathbf{A} = \mathbf{g}$ and $\|\mathbf{b}\|_{H^m} \le C_{m, \kappa} \|\mathbf{g}\|_{H^{m-1}}$. When $g_3 \equiv 0$, $A_3 \equiv 0$, so $\|\mathbf{b}\|_{H^1} \le C(\|A_1\|_{H^2} + \|A_2\|_{H^2}) \le C \|(g_1, g_2)\|_{L^2}$, and (4.4) gives $\|b_1|_{z=0}\|_{L^2(\mathbb{T}^2)} \le \sqrt{3}\, \|\mathbf{b}\|_{H^1}$.

(5) By Proposition 2.4(2), $1 \le U_0 \le \frac{15}{13}$ and $\|1 - U_0^{-2}\|_{C^m([-1, 0])} \le C_m \kappa^2$ for every $0 \le m \le s$. For $\mathbf{w} = \nabla \phi \in Z^m$, the weak equation $\int_{\Omega^0} U_0^{-2} \nabla \phi \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F} \cdot \nabla \theta$ is equivalent to $(I - \mathcal{T}_0)\mathbf{w} = \mathcal{G}_\Delta \mathbf{F}$, where $\mathcal{T}_0 \mathbf{w} := \mathcal{G}_\Delta((1 - U_0^{-2})\mathbf{w})$. By (1) and Lemma 4.1(3), $\|\mathcal{T}_0\|_{Z^m \to Z^m} \le C_m' \kappa^2$. Choose $\kappa_0(s) \in (0, \frac{1}{5}]$ so that $\max_{0 \le m \le s} C_m' \kappa_0(s)^2 \le \frac{1}{2}$. Then $\mathcal{G}_{U_0} := (I - \mathcal{T}_0)^{-1} \mathcal{G}_\Delta$ satisfies $\|(I - \mathcal{T}_0)^{-1}\|_{Z^m \to Z^m} \le 2$ and $\mathcal{G}_{U_0} - \mathcal{G}_\Delta = \mathcal{T}_0 \mathcal{G}_{U_0}$, yielding (4.6). Uniqueness in $H^1(\Omega^0)$ (as $U_0^{-2} \ge \frac{169}{225} > \frac{1}{2}$) gives independence of $m$.

For $m \in \{3, \dots, s\}$ and $A \in H^m(\Omega^0; \mathbb{R}^{3 \times 3})$, set $\mathcal{T}_A \mathbf{w} := \mathcal{G}_{U_0}((U_0^{-2} I - A)\mathbf{w})$. By Lemma 4.1(2)–(3) and (4.6), $\|\mathcal{T}_A\|_{Z^m \to Z^m} \le C_{m, \kappa} \|A - U_0^{-2} I\|_{H^m}$ and $\sup_{\Omega^0} \|A - U_0^{-2} I\|_{\mathrm{op}} \le 3 C_{2, \kappa} \|A - U_0^{-2} I\|_{H^m}$. Choose $\rho_{m, \kappa} > 0$ so that on $\mathcal{A}_m$ we have $\|\mathcal{T}_A\|_{Z^m \to Z^m} \le \frac{1}{2}$ and $\sup_{\Omega^0} \|A - U_0^{-2} I\|_{\mathrm{op}} \le \frac{1}{4}$. Then $(A \boldsymbol{\xi}) \cdot \boldsymbol{\xi} \ge \frac{1}{4} |\boldsymbol{\xi}|^2$ pointwise (giving uniqueness in $H^1(\Omega^0)$ and hence independence of $m$), and $\mathcal{G}(A, \mathbf{F}) := (I - \mathcal{T}_A)^{-1} \mathcal{G}_{U_0} \mathbf{F}$ solves the weak problem; since $A \nabla \phi, \mathbf{F} \in H^m \subset H^1$, integration by parts gives $\nabla \cdot (A \nabla \phi) = \nabla \cdot \mathbf{F}$ and $(A \nabla \phi)_3 = F_3$ on $z = -1, 0$. Because $A \mapsto \mathcal{T}_A$ is continuous affine with $\|\mathcal{T}_A\| \le \frac{1}{2}$ and $\mathcal{T} \mapsto (I - \mathcal{T})^{-1} = \sum_{n=0}^\infty \mathcal{T}^n$ is $C^\infty$ with bounded derivatives of every order on $\{ \|\mathcal{T}\| \le \frac{1}{2} \}$, $(A, \mathbf{F}) \mapsto \mathcal{G}(A, \mathbf{F})$ is $C^\infty$ with bounded derivatives on $\mathcal{A}_m \times \{ \|\mathbf{F}\|_{H^m} < R \}$ and the stated first derivatives at $A = U_0^{-2} I$ (where $\mathcal{T}_A = 0$ and $D_A \mathcal{T}_A[\dot{A}] = -\mathcal{G}_{U_0}(\dot{A}\,\cdot)$). Finally, under the stated parity pattern on $A$, multiplication by $A$ preserves $H^m_{\diamond, +}$, so $\mathcal{T}_A$ preserves $Z^m \cap H^m_{\diamond, +}$ and hence so does $(I - \mathcal{T}_A)^{-1}$. $\square$

### 4.3. Transport estimates along closed streamlines

For $m \ge 4$, let $\mathcal{V}^m := \{ \mathbf{v} = (v_y, v_z) \in H^m_{\diamond, \mathrm{oo}} \times H^m_{\diamond, \mathrm{oe}} : v_z|_{z=-1} = v_z|_{z=0} = 0,\; \|\mathbf{v}\|_{H^m} \le 1 \}$. By Lemma 4.1(2), every $\mathbf{v} \in \mathcal{V}^m$ lies in $C^2(\overline{\Omega^0}; \mathbb{R}^2)$, so Lemma 2.1 applies.

**Lemma 4.3 (Sobolev transport estimates).**
*Let $m \ge 4$ be an integer.*
1. *(Sharp bound.) For every $\mathbf{v} \in \mathcal{V}^m$ and $f \in H^m_{\diamond, \mathrm{ee}}$, we have $I_{\mathbf{v}}[f] \in H^m_{\diamond, \mathrm{ee}}$, $F_{\mathrm{per}, \mathbf{v}}[f] \in H^m_{\diamond, \mathrm{oe}}$, and*
   $$
   \left\| \frac{1}{L_x} I_{\mathbf{v}}[f] \right\|_{H^m} \le \big(1 + C_{m, \kappa} \|\mathbf{v}\|_{H^m}\big) \frac{1}{L_x} \int_0^{L_x} \|f(t, \cdot)\|_{H^m_{y, z}}\,dt, \tag{4.7}
   $$
   $$
   \|F_{\mathrm{per}, \mathbf{v}}[f]\|_{H^m} \le C_{m, \kappa} \|f\|_{H^m}, \qquad
   \|\partial_x I_{\mathbf{v}}[f]\|_{H^{m-1}} \le C_{m, \kappa} \|\mathbf{v}\|_{H^{m-1}} \|I_{\mathbf{v}}[f]\|_{H^m}. \tag{4.8}
   $$
2. *(Difference bound.) For every $\mathbf{v}_1 \in \mathcal{V}^m$, $\mathbf{v}_2 \in \mathcal{V}^{m+1}$, $f_1 \in H^m_{\diamond, \mathrm{ee}}$, and $f_2 \in H^{m+1}_{\diamond, \mathrm{ee}}$,*
   $$
   \left\| \frac{1}{L_x} I_{\mathbf{v}_1}[f_1] - \frac{1}{L_x} I_{\mathbf{v}_2}[f_2] \right\|_{H^m}
   \le \big(1 + C_{m, \kappa} \|\mathbf{v}_1\|_{H^m}\big) \frac{1}{L_x} \int_0^{L_x} \|(f_1 - f_2)(t, \cdot)\|_{H^m_{y, z}}\,dt
   + C_{m, \kappa} \|\mathbf{v}_1 - \mathbf{v}_2\|_{H^m} \|f_2\|_{H^{m+1}}, \tag{4.9}
   $$
   $$
   \|F_{\mathrm{per}, \mathbf{v}_1}[f_1] - F_{\mathrm{per}, \mathbf{v}_2}[f_2]\|_{H^m}
   \le C_{m, \kappa} \big( \|f_1 - f_2\|_{H^m} + \|\mathbf{v}_1 - \mathbf{v}_2\|_{H^m} \|f_2\|_{H^{m+1}} \big). \tag{4.10}
   $$
   *In particular, taking $\mathbf{v}_2 = 0$ and $f_1 = f_2 = f \in H^{m+1}_{\diamond, \mathrm{ee}}$ yields $\|L_x^{-1} I_{\mathbf{v}_1}[f] - \langle f \rangle_x\|_{H^m} \le C_{m, \kappa} \|\mathbf{v}_1\|_{H^m} \|f\|_{H^{m+1}}$ and $\|F_{\mathrm{per}, \mathbf{v}_1}[f] - F_{\mathrm{per}, 0}[f]\|_{H^m} \le C_{m, \kappa} \|\mathbf{v}_1\|_{H^m} \|f\|_{H^{m+1}}$.*

*Proof.*
*Step 1 (A priori estimate for smooth transport).* Let $\mathbf{v} \in C^\infty(\overline{\Omega^0}; \mathbb{R}^2)$ satisfy $v_z|_{z=-1, 0} = 0$ and $\|\mathbf{v}\|_{H^m} \le 2$, and suppose $u, g \in C^\infty([0, L_x] \times \overline{\Sigma})$ satisfy $\partial_x u + \mathbf{v} \cdot \nabla_\perp u = g$. For any $\alpha = (\alpha_2, \alpha_3)$ with $|\alpha| \le m$, applying $\partial_\perp^\alpha := \partial_y^{\alpha_2} \partial_z^{\alpha_3}$ gives
$$
\partial_x (\partial_\perp^\alpha u) + \mathbf{v} \cdot \nabla_\perp (\partial_\perp^\alpha u)
= \partial_\perp^\alpha g - \sum_{0 \neq \beta \le \alpha} \binom{\alpha}{\beta} (\partial_\perp^\beta \mathbf{v}) \cdot \nabla_\perp (\partial_\perp^{\alpha - \beta} u).
$$
Multiply by $\partial_\perp^\alpha u$ and integrate over $\Sigma$ (divided by $L_y$). Since $v_z|_{z=-1, 0} = 0$ and $v_y, u$ are $L_y$-periodic,
$$
\left| \frac{1}{L_y} \int_\Sigma \big(\mathbf{v} \cdot \nabla_\perp (\partial_\perp^\alpha u)\big) \partial_\perp^\alpha u \right|
= \left| \frac{1}{2 L_y} \int_\Sigma (\nabla_\perp \cdot \mathbf{v}) |\partial_\perp^\alpha u|^2 \right|
\le C_{2, \kappa} \|\mathbf{v}(x)\|_{H^m_{y, z}} \|\partial_\perp^\alpha u(x)\|_{L^2_{y, z}}^2,
$$
because $m \ge 4 \ge 3$ gives $\|\nabla_\perp \cdot \mathbf{v}(x)\|_{L^\infty(\Sigma)} \le 2 C_{2, \kappa} \|\mathbf{v}(x)\|_{H^3_{y, z}}$. In each commutator term, $|\beta| + (|\alpha - \beta| + 1) \le m + 1$; since $m \ge 4$, $\min(|\beta|, |\alpha - \beta| + 1) \le \lfloor (m + 1)/2 \rfloor \le m - 2$. Placing the lower-order factor in $L^\infty(\Sigma)$ via Lemma 4.1(2) and the other in $L^2(\Sigma)$ bounds $\|(\partial_\perp^\beta \mathbf{v}(x)) \cdot \nabla_\perp(\partial_\perp^{\alpha - \beta} u(x))\|_{L^2_{y, z}} \le 2 C_{2, \kappa} \|\mathbf{v}(x)\|_{H^m_{y, z}} \|u(x)\|_{H^m_{y, z}}$. Summing over $|\alpha| \le m$ and using Cauchy–Schwarz on the $g$-term, for any $\nu > 0$ the smooth function $E_\nu(x) := (\|u(x)\|_{H^m_{y, z}}^2 + \nu^2)^{1/2}$ satisfies
$$
E_\nu'(x) \le a(x) E_\nu(x) + \|g(x)\|_{H^m_{y, z}}, \qquad a(x) := C_{m, \kappa}^{(1)} \|\mathbf{v}(x)\|_{H^m_{y, z}}.
$$
Multiplying by $\exp(-\int_0^x a(t)\,dt)$, integrating over $[0, x] \subset [0, L_x]$, letting $\nu \to 0^+$, and noting $\int_0^{L_x} a(t)\,dt \le C_{m, \kappa}^{(1)} L_x \|\mathbf{v}\|_{H^m}$ by Cauchy–Schwarz gives, with $S_0(u) := \sup_{x \in [0, L_x]} \|u(x)\|_{H^m_{y, z}}$,
$$
S_0(u) \le \exp\!\big(C_{m, \kappa}^{(1)} L_x \|\mathbf{v}\|_{H^m}\big) \left( \|u(0)\|_{H^m_{y, z}} + \int_0^{L_x} \|g(t)\|_{H^m_{y, z}}\,dt \right). \tag{4.11}
$$

Next, for $0 \le j \le m$, set $N_j(u) := \big(L_x^{-1} \int_0^{L_x} \|\partial_x^j u(x)\|_{H^{m-j}_{y, z}}^2\,dx\big)^{1/2}$, so $N_0(u) \le S_0(u)$. For $1 \le j \le m$ and $|\alpha_\perp| \le m - j$, differentiate $\partial_x u = g - \mathbf{v} \cdot \nabla_\perp u$ by $\partial_x^{j-1} \partial_\perp^{\alpha_\perp}$. Every Leibniz term $(\partial^\beta \mathbf{v}) \cdot \nabla_\perp (\partial^\gamma u)$ satisfies $\beta_1 + \gamma_1 = j - 1$ and $|\beta| + |\gamma| + 1 \le m$. If $|\beta| \le m - 2$, Lemma 4.1(2) on $\Omega^0$ gives $\|\partial^\beta \mathbf{v}\|_{L^\infty(\Omega^0)} \le \sqrt{2}\, C_{2, \kappa} \|\mathbf{v}\|_{H^m}$, while $\gamma_1 \le j - 1$ and $|\gamma_\perp| + 1 \le m - \gamma_1$, so $\|\nabla_\perp \partial^\gamma u\|_{L^2((0, L_x) \times \Sigma)} \le \sqrt{2}\, N_{\gamma_1}(u)$. Otherwise, $|\beta| = m - 1$ and $|\gamma| = 0$, so $\|\partial^\beta \mathbf{v}\|_{L^2} \le \|\mathbf{v}\|_{H^m}$ and $\sup_{x \in [0, L_x]} \|\nabla_\perp u(x)\|_{L^\infty(\Sigma)} \le \sqrt{2}\, C_{2, \kappa} S_0(u)$ (as $m \ge 3$). Hence, using $\|\mathbf{v}\|_{H^m} \le 2$, induction on $j = 1, \dots, m$ yields
$$
\sum_{j=1}^m N_j(u) \le C_{m, \kappa} \big( \|\mathbf{v}\|_{H^m} S_0(u) + \|g\|_{H^{m-1}((0, L_x) \times \Sigma)} \big). \tag{4.12}
$$

*Step 2 (Smooth data).* Assume first that $\mathbf{v}, f$ are smooth with the required symmetries, $v_z|_{z=-1, 0} = 0$, and $\|\mathbf{v}\|_{H^m} \le 2$. By Lemma 2.1(2), $F := F_{\mathbf{v}}[f]$, $I := I_{\mathbf{v}}[f]$, and $F_{\mathrm{per}} := F_{\mathrm{per}, \mathbf{v}}[f]$ are $C^\infty$, with $F(0) = 0$, $D_{\mathbf{v}} F = f$, $I(0) = F(L_x)$, and $D_{\mathbf{v}} I = 0$. Applying (4.11) to $F$ and then to $I$ gives $S_0(I) \le \exp(2 C_{m, \kappa}^{(1)} L_x \|\mathbf{v}\|_{H^m}) \int_0^{L_x} \|f(t)\|_{H^m_{y, z}}\,dt$. Since $e^t \le 1 + e^M t$ for $t \in [0, M]$ and $\|\mathbf{v}\|_{H^m} \le 2$, combining with (4.12) for $I$ (where $g = 0$) and $\|I\|_{H^m} \le S_0(I) + \sum_{j=1}^m N_j(I)$ gives (4.7). Applying (4.11)–(4.12) to $F$ (noting $L_x^{-1} \int_0^{L_x} \|f(t)\|_{H^m_{y, z}}\,dt \le \|f\|_{H^m}$) gives $\|F\|_{H^m((0, L_x) \times \Sigma)} \le C_{m, \kappa} \|f\|_{H^m}$; since $F_{\mathrm{per}} = F - (x/L_x) I$ is smooth and $L_x$-periodic, $\|F_{\mathrm{per}}\|_{H^m} = \|F_{\mathrm{per}}\|_{H^m((0, L_x) \times \Sigma)} \le C_{m, \kappa} \|f\|_{H^m}$.

For smooth $\mathbf{v}_1, \mathbf{v}_2, f_2$ with $\|\mathbf{v}_1\|_{H^m} \le 2$ and $\|\mathbf{v}_2\|_{H^{m+1}} \le 2$, set $w_F := F_{\mathbf{v}_1}[f_2] - F_{\mathbf{v}_2}[f_2]$ and $w_I := I_{\mathbf{v}_1}[f_2] - I_{\mathbf{v}_2}[f_2]$. Then $D_{\mathbf{v}_1} w_F = -(\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp F_{\mathbf{v}_2}[f_2]$ with $w_F(0) = 0$, and $D_{\mathbf{v}_1} w_I = -(\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp I_{\mathbf{v}_2}[f_2]$ with $w_I(0) = w_F(L_x)$. Writing $F_{\mathbf{v}_2}[f_2] = F_{\mathrm{per}, \mathbf{v}_2}[f_2] + (x/L_x) I_{\mathbf{v}_2}[f_2]$ and applying Lemma 4.1(3) (in $H^m(\Omega^0)$ and with the smooth multiplier $x/L_x$ on $[0, L_x]$) together with the already-proved $H^{m+1}$ bounds for $I_{\mathbf{v}_2}[f_2]$ and $F_{\mathrm{per}, \mathbf{v}_2}[f_2]$, we obtain
$$
\|(\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp F_{\mathbf{v}_2}[f_2]\|_{H^m((0, L_x) \times \Sigma)}
+ \|(\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp I_{\mathbf{v}_2}[f_2]\|_{H^m}
\le C_{m, \kappa} \|\mathbf{v}_1 - \mathbf{v}_2\|_{H^m} \|f_2\|_{H^{m+1}}.
$$
Applying (4.11)–(4.12) to $w_F$ and then to $w_I$ yields $\|w_F\|_{H^m((0, L_x) \times \Sigma)} + \|w_I\|_{H^m} \le C_{m, \kappa} \|\mathbf{v}_1 - \mathbf{v}_2\|_{H^m} \|f_2\|_{H^{m+1}}$, and hence the same bound for $F_{\mathrm{per}, \mathbf{v}_1}[f_2] - F_{\mathrm{per}, \mathbf{v}_2}[f_2] = w_F - (x/L_x) w_I$.

*Step 3 (Smooth approximation).* Given any $w \in H^\ell_{\diamond, \mathrm{p}}$ ($\ell \ge 4$) and $\epsilon > 0$, first choose $N$ large enough that the horizontal Fourier truncation $w_N := \sum_{|\mathbf{k}| \le N} w_{\mathbf{k}}(z) e^{i \mathbf{k} \cdot (x, y)}$ satisfies $\|w - w_N\|_{H^\ell} < \epsilon/3$. For $\theta \in (0, \frac{1}{4})$ and a standard nonnegative even mollifier $\varrho_{\theta/2} \in C_c^\infty(-\theta/2, \theta/2)$ with $\int \varrho_{\theta/2} = 1$, set $w_{N, \theta}(x, y, z) := \int \varrho_{\theta/2}(t)\, w_N\big(x, y, -\frac{1}{2} + (1 - 2\theta)(z + \frac{1}{2}) - t\big)\,dt$ (well defined since $|(1 - 2\theta)(z + \frac{1}{2}) - t| \le \frac{1 - \theta}{2} < \frac{1}{2}$ for $z \in [-1, 0]$). Then $w_{N, \theta} \in C^\infty(\overline{\Omega^0}) \cap H^\ell_{\diamond, \mathrm{p}}$ and $\|w_{N, \theta} - w_N\|_{H^\ell} \to 0$ as $\theta \to 0^+$ (by continuity of dilation and translation in $L^2(-1, 0)$ for each of the finitely many modes $|\mathbf{k}| \le N$). If $w|_{z=-1, 0} = 0$, then $w_N|_{z=-1, 0} = 0$, so replacing $w_{N, \theta}$ by $w_{N, \theta} - (1 + z) w_{N, \theta}(\cdot, 0) + z w_{N, \theta}(\cdot, -1)$ restores vanishing on $z = -1, 0$ while preserving $C^\infty \cap H^\ell_{\diamond, \mathrm{p}}$, and the subtracted term tends to $0$ in $H^\ell$ as $\theta \to 0^+$ because $w_{N, \theta}$ contains only modes $|\mathbf{k}| \le N$ and each $\|w_{N, \theta, \mathbf{k}} - w_{\mathbf{k}}\|_{C^0([-1, 0])} \to 0$.

Approximating $\mathbf{v} \in \mathcal{V}^m$ and $f \in H^m_{\diamond, \mathrm{ee}}$ in $H^m$ by such smooth $(\mathbf{v}^{(n)}, f^{(n)})$ (with $\|\mathbf{v}^{(n)}\|_{H^m} \le 2$ for large $n$), Lemma 4.1(2) gives $(\mathbf{v}^{(n)}, f^{(n)}) \to (\mathbf{v}, f)$ in $C^2(\overline{\Omega^0})$. By Grönwall's inequality on the defining ODE, $\Phi^{(n)} \to \Phi$ uniformly on $[0, L_x] \times [0, L_x] \times \overline{\Sigma}$, so $I_{\mathbf{v}^{(n)}}[f^{(n)}] \to I_{\mathbf{v}}[f]$ and $F_{\mathrm{per}, \mathbf{v}^{(n)}}[f^{(n)}] \to F_{\mathrm{per}, \mathbf{v}}[f]$ uniformly on $\overline{\Omega^0}$. Also $L_x^{-1} \int_0^{L_x} \|f^{(n)}(t)\|_{H^m_{y, z}}\,dt \to L_x^{-1} \int_0^{L_x} \|f(t)\|_{H^m_{y, z}}\,dt$. Weak compactness and weak lower semicontinuity of the $H^m$ norm yield (4.7) and the first bound in (4.8); parity and $\Lambda^\diamond$-periodicity hold by Lemma 2.1(2). Since $\partial_x I_{\mathbf{v}}[f] = -\mathbf{v} \cdot \nabla_\perp I_{\mathbf{v}}[f]$ and $m - 1 \ge 3$, Lemma 4.1(3) gives the second bound in (4.8). Similarly, approximating $\mathbf{v}_1$ in $H^m$ and $(\mathbf{v}_2, f_2)$ in $H^{m+1}$ yields the bounds for $I_{\mathbf{v}_1}[f_2] - I_{\mathbf{v}_2}[f_2]$ and $F_{\mathrm{per}, \mathbf{v}_1}[f_2] - F_{\mathrm{per}, \mathbf{v}_2}[f_2]$; adding $I_{\mathbf{v}_1}[f_1 - f_2]$ and $F_{\mathrm{per}, \mathbf{v}_1}[f_1 - f_2]$ via (1) gives (4.9)–(4.10). $\square$

---

## 5. Linearized Operators and the Inner Fixed Point

### 5.1. Sharp linearized $V$-response and the feedback-coupled dispersion operator

For $\kappa \in (0, \kappa_0(s))$ and $0 \le m \le s$, define the boundary-lifting field and the linearized response operators
$$
\mathbf{F}_{\mathrm{bc}}[\dot\eta](x, y, z) := \big(-\dot\eta(x, y),\, 0,\, (1 + z)\partial_x \dot\eta(x, y)\big)^\top, \qquad
\mathcal{K}_\eta(\dot\eta) := \mathcal{G}_{U_0}(\mathbf{F}_{\mathrm{bc}}[\dot\eta]), \tag{5.1}
$$
$$
\mathcal{K}_V(v) := \mathcal{G}_{U_0}(2 U_0^{-3} v \nabla \chi_{20}), \qquad
\mathcal{L}_{\mathrm{norm}}(\dot{\mathcal{J}}) := w(\dot{\mathcal{J}}) - \frac{U_0}{\bar{V}_0} \langle w(\dot{\mathcal{J}}) \rangle_{\Omega^0}, \qquad
w(\dot{\mathcal{J}}) := \frac{\dot{\mathcal{J}}}{3 c_{0, *} U_0^2}. \tag{5.2}
$$
Note that for $\dot\eta \in H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$, we have $\mathbf{F}_{\mathrm{bc}}[\dot\eta] \in H^m_{\diamond, +}$, $\|\mathbf{F}_{\mathrm{bc}}[\dot\eta]\|_{H^m} \le C_m \|\dot\eta\|_{H^{m+1}(\mathbb{T}^2)}$, $\nabla \cdot \mathbf{F}_{\mathrm{bc}}[\dot\eta] = 0$, $F_{\mathrm{bc}, 3}|_{z=-1} = 0$, and $F_{\mathrm{bc}, 3}|_{z=0} = \partial_x \dot\eta$; hence $\int_{\Omega^0} \mathbf{F}_{\mathrm{bc}}[\dot\eta] \cdot \nabla \theta = \int_{\mathbb{T}^2} (\partial_x \dot\eta) \theta|_{z=0}$ for all $\theta \in H^1(\Omega^0)$, and in particular $\mathcal{K}_\eta(\eta_0) = \nabla \chi_{20}$ and $\mathcal{K}_\eta(\eta_1) = \nabla \chi_{11}$. For $m \ge 3$ and $\mathcal{J} \in H^m_{\diamond, \mathrm{ee}}$ close to $E_0$, define the normalization map
$$
\mathcal{N}(\mathcal{J}, \bar{V}) := \bar{V} \frac{\mathcal{J}^{1/3}}{\langle \mathcal{J}^{1/3} \rangle_{\Omega^0}}, \qquad \mathcal{J}^{1/3} := E_0^{1/3} \big(1 + E_0^{-1}(\mathcal{J} - E_0)\big)^{1/3}. \tag{5.3}
$$
Since $E_0 = c_{0, *} U_0^3$ gives $E_0^{1/3} = c_{0, *}^{1/3} U_0$ and $\langle E_0^{1/3} \rangle_{\Omega^0} = c_{0, *}^{1/3} \bar{V}_0$, we have $\mathcal{N}(E_0, \bar{V}_0) = U_0$, $D_{\mathcal{J}} \mathcal{N}(E_0, \bar{V}) = (\bar{V}/\bar{V}_0) \mathcal{L}_{\mathrm{norm}}$, and $D_{\bar{V}} \mathcal{N}(E_0, \bar{V}_0) = U_0 / \bar{V}_0$. Finally, set $\mathcal{L}_V(v) := \mathcal{L}_{\mathrm{norm}}\big(\langle 2 \nabla \chi_{20} \cdot \mathcal{K}_V(v) \rangle_x\big)$.

**Lemma 5.1 (Sharp $\kappa$-uniform linearized $V$-response).**
*There exists $\kappa_1^*(s) \in (0, \kappa_0(s)]$ such that for all $\kappa \in (0, \kappa_1^*(s))$ and all integers $0 \le m \le s$, we have $c_{0, *} \in [\frac{1}{4}, 1]$ and the following hold.*
1. *For every $v \in H^m_{\diamond, \mathrm{ee}}$ (assuming $\partial_x v = 0$ if $m = 0$), set $\bar{v}(y, z) := \langle v \rangle_x(y, z)$ and $\mu(y) := \int_{-1}^0 2 U_0(z)^{-3} Q_{20}(z) \bar{v}(y, z)\,dz = \sum_{j \in \mathbb{Z}} \mu_{2j} e^{i (2j \kappa_2) y}$, and define*
   $$
   \dot{P}^{(1)}[v](y) := -\sum_{j \in \mathbb{Z}} \frac{k_0^2}{k_0^2 + (2j \kappa_2)^2} \mu_{2j} e^{i (2j \kappa_2) y}, \qquad
   \phi_a(x, y) := \frac{1}{k_0} \dot{P}^{(1)}[v](y) \sin(k_0 x).
   $$
   *Then $\mathbf{m}_{\mathrm{sm}}[v] := \mathcal{K}_V(v) - \nabla \phi_a \in Z^m \cap H^m_{\diamond, +}$ satisfies*
   $$
   \|\dot{P}^{(1)}[v]\|_{H^m_{y, z}} \le \left(\frac{50}{41} + C_m \kappa^2\right) \|v\|_{H^m} + 2 |\langle v \rangle_{\Omega^0}|, \qquad
   \|\mathbf{m}_{\mathrm{sm}}[v]\|_{H^m} \le C_m \kappa \|v\|_{H^m} + C_{m, \kappa} \|\partial_x v\|_{H^{m-1}}, \tag{5.4}
   $$
   *where the last term is omitted when $\partial_x v = 0$. Moreover, if $\partial_x v = 0$, then $m_{\mathrm{sm}, 1}[v]$ has a well-defined trace at $z = 0$ with $\|m_{\mathrm{sm}, 1}[v]|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C \kappa \|v\|_{L^2}$.*
2. *For every $\dot{\mathcal{J}} \in H^m(\Omega^0)$,*
   $$
   \|\mathcal{L}_{\mathrm{norm}}(\dot{\mathcal{J}})\|_{H^m} \le \left(\frac{2}{3} + C_m \kappa^2\right) \|\dot{\mathcal{J}}\|_{H^m}, \qquad
   \left\| \mathcal{L}_{\mathrm{norm}}(\dot{\mathcal{J}}) - \frac{2}{3}\big(\dot{\mathcal{J}} - \langle \dot{\mathcal{J}} \rangle_{\Omega^0}\big) \right\|_{H^m} \le C_m \kappa^2 \|\dot{\mathcal{J}}\|_{H^m}. \tag{5.5}
   $$
3. *For every $v \in H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ ($0 \le m \le s$), $\|\mathcal{L}_V(v)\|_{H^m} \le \frac{21}{25} \|v\|_{H^m}$; hence $I - \mathcal{L}_V$ is a bounded isomorphism of $H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ onto itself with $\|(I - \mathcal{L}_V)^{-1}\| \le \frac{25}{4}$. Furthermore, for every $m \in \{4, \dots, s\}$, $\mathbf{v} \in \mathcal{V}^m$, and $v \in H^m_{\diamond, \mathrm{ee}}$,*
   $$
   \left\| \mathcal{L}_{\mathrm{norm}}\!\left( \frac{1}{L_x} I_{\mathbf{v}}\big[2 \nabla \chi_{20} \cdot \mathcal{K}_V(v)\big] \right) \right\|_{H^m}
   \le \frac{21}{25}\big(1 + C_{m, \kappa} \|\mathbf{v}\|_{H^m}\big) \|v\|_{H^m} + C_{m, \kappa}\big(|\langle v \rangle_{\Omega^0}| + \|\partial_x v\|_{H^{m-1}}\big). \tag{5.6}
   $$

*Proof.*
(1) Write $\mathbf{F} := 2 U_0^{-3} v \nabla \chi_{20} = \mathbf{F}^{(1)} + \mathbf{F}^{(2)}$ with $\mathbf{F}^{(1)} := (-q_v \cos(k_0 x), 0, 0)^\top$, $q_v := 2 U_0^{-3} Q_{20} v \in H^m_{\diamond, \mathrm{ee}}$, and $\mathbf{F}^{(2)} := (0, 0, 2 U_0^{-3} v \partial_z \chi_{20})^\top$. By Proposition 2.4(2), Lemma 4.1(3), and Lemma 4.2(1),(5),
$$
\|(\mathcal{G}_{U_0} - \mathcal{G}_\Delta)\mathbf{F}\|_{H^m} \le C_m \kappa^2 \|v\|_{H^m}, \qquad
\|\mathcal{G}_\Delta \mathbf{F}^{(2)}\|_{H^m} \le C_m \kappa \|v\|_{H^m}.
$$
Decompose $q_v = \bar{q}_v + q_{\mathrm{osc}}$ with $\bar{q}_v(y, z) := \langle q_v \rangle_x(y, z) = 2 U_0^{-3} Q_{20} \bar{v}$ and $q_{\mathrm{osc}} := 2 U_0^{-3} Q_{20} (v - \bar{v})$. If $\partial_x v \not\equiv 0$ (so $m \ge 1$), set $f_{\mathrm{osc}} := \partial_x(-q_{\mathrm{osc}} \cos(k_0 x)) = -(\partial_x q_{\mathrm{osc}})\cos(k_0 x) + k_0 q_{\mathrm{osc}} \sin(k_0 x) \in H^{m-1}_{\diamond, \mathrm{oe}}$. Because $f_{\mathrm{osc}}$ is odd in $x$, $(f_{\mathrm{osc}})_{\mathbf{0}} \equiv 0$, and $\mathcal{G}_\Delta((-q_{\mathrm{osc}}\cos(k_0 x), 0, 0)^\top) = \nabla \phi_{\mathrm{osc}}$ where $\phi_{\mathrm{osc}}$ is given by Lemma 4.2(2). Since $\langle \partial^\alpha(v - \bar{v}) \rangle_x = 0$ gives $\|v - \bar{v}\|_{H^{m-1}} \le \kappa_1^{-1} \|\partial_x v\|_{H^{m-1}}$ by Plancherel, Lemma 4.2(2) yields $\|\nabla \phi_{\mathrm{osc}}\|_{H^m} \le C_{m, \kappa} \|f_{\mathrm{osc}}\|_{H^{m-1}} \le C_{m, \kappa} \|\partial_x v\|_{H^{m-1}}$ (when $\partial_x v = 0$, set $\phi_{\mathrm{osc}} := 0$).

For the $\bar{q}_v$ part, $\partial_x(-\bar{q}_v \cos(k_0 x)) = k_0 \bar{q}_v \sin(k_0 x) = k_0 \mu(y) \sin(k_0 x) + k_0 \bar{q}_0(y, z) \sin(k_0 x)$, where $\bar{q}_0 := \bar{q}_v - \mu$ satisfies $\int_{-1}^0 \bar{q}_0\,dz = 0$ and $\|\bar{q}_0\|_{H^m} \le \|\bar{q}_v\|_{H^m} \le C_m \|v\|_{H^m}$. Since $\|\sin(k_0 x)\|_{C^m} \le 1$ (as $k_0 \le \frac{2}{5} < 1$), Lemma 4.2(3) gives $\phi_b \in H^{m+1}_{\diamond, \mathrm{oe}}$ solving $\Delta \phi_b = k_0 \bar{q}_0 \sin(k_0 x)$, $\partial_z \phi_b|_{z=-1, 0} = 0$, with $\|\nabla \phi_b\|_{H^m} \le C_m \kappa \|v\|_{H^m}$. Because $\bar{v}$ is $\Lambda^\diamond$-periodic and independent of $x$, $\bar{v}(y + L_y/2, z) = \bar{v}(y, z)$, so only even $y$-harmonics $2j \kappa_2$ ($j \in \mathbb{Z}$) appear in $\mu$, with $\mu_{-2j} = \mu_{2j} \in \mathbb{R}$. Since $\frac{k_0^2}{k_0^2 + (2j\kappa_2)^2} \le 1$ and $\frac{k_0 |2j\kappa_2|}{k_0^2 + (2j\kappa_2)^2} \le \frac{1}{2}$, we have $\phi_a \in H^{m+1}_{\diamond, \mathrm{oe}}$, $\partial_z \phi_a = 0$, and $\Delta \phi_a = k_0 \mu(y) \sin(k_0 x)$. Thus $\mathcal{G}_\Delta(\mathbf{F}^{(1)}) = \nabla \phi_a + \nabla \phi_b + \nabla \phi_{\mathrm{osc}}$, and summing the four remainder pieces gives the second bound in (5.4).

For every $j \in \mathbb{Z} \setminus \{0\}$, since $k_0 = 2\kappa$ and $\kappa_2 = \frac{4}{5}\kappa$,
$$
\frac{k_0^2}{k_0^2 + (2j \kappa_2)^2} = \frac{1}{1 + j^2 r^2} \le \frac{1}{1 + r^2} = \frac{25}{41}.
$$
For $j = 0$, $|\mu_0| = |\langle 2 U_0^{-3} Q_{20} v \rangle_{\Omega^0}| \le 2 |\langle v \rangle_{\Omega^0}| + \|2 U_0^{-3} Q_{20} - 2\|_{L^\infty} \|v\|_{L^2} \le 2 |\langle v \rangle_{\Omega^0}| + C \kappa^2 \|v\|_{L^2}$. By Cauchy–Schwarz in $z$ and $x$, $\|\mu\|_{H^m_{y, z}} \le \|\bar{q}_v\|_{H^m_{y, z}} \le (2 + C_m \kappa^2) \|\bar{v}\|_{H^m_{y, z}} \le (2 + C_m \kappa^2) \|v\|_{H^m}$ (since $\|2 U_0^{-3} Q_{20} - 2\|_{C^m([-1, 0])} \le C_m \kappa^2$). Hence $\|\dot{P}^{(1)}[v]\|_{H^m_{y, z}} \le |\mu_0| + \frac{25}{41} \|\mu - \mu_0\|_{H^m_{y, z}} \le (\frac{50}{41} + C_m \kappa^2) \|v\|_{H^m} + 2 |\langle v \rangle_{\Omega^0}|$, proving (5.4).

If $\partial_x v = 0$, then $\mathbf{F}$ has only $x$-Fourier modes $k_1 = \pm k_0$, and since $U_0$ depends only on $z$, so does $\phi_{\mathrm{sm}} \in H^1_{\diamond, \mathrm{oe}}$ (where $\mathbf{m}_{\mathrm{sm}}[v] = \nabla \phi_{\mathrm{sm}}$). Thus $\phi_{\mathrm{sm}}(x, y, z) = \tilde\phi(y, z) \sin(k_0 x)$ with $\tilde\phi \in H^1(\Sigma)$, and $m_{\mathrm{sm}, 1}[v] = k_0 \tilde\phi(y, z) \cos(k_0 x)$ satisfies $\partial_z m_{\mathrm{sm}, 1}[v] = \partial_x m_{\mathrm{sm}, 3}[v] \in L^2(\Omega^0)$ with $\|\partial_z m_{\mathrm{sm}, 1}[v]\|_{L^2} = k_0 \|m_{\mathrm{sm}, 3}[v]\|_{L^2}$. By Lemma 4.1(1) (at $m = 1$ in $z$ only), $\|m_{\mathrm{sm}, 1}[v]|_{z=0}\|_{L^2(\mathbb{T}^2)}^2 \le \|m_{\mathrm{sm}, 1}[v]\|_{L^2}^2 + 2 \|m_{\mathrm{sm}, 1}[v]\|_{L^2} \|\partial_z m_{\mathrm{sm}, 1}[v]\|_{L^2} \le (1 + k_0) \|\mathbf{m}_{\mathrm{sm}}[v]\|_{L^2}^2 \le C \kappa^2 \|v\|_{L^2}^2$.

(2) By Proposition 2.4(2), for $\kappa$ small enough that $|c_{0, *} - \frac{1}{2}| \le \frac{1}{4}$, we have $\|(3 c_{0, *} U_0^2)^{-1} - \frac{2}{3}\|_{C^m([-1, 0])} \le C_m \kappa^2$ and $\|U_0 / \bar{V}_0 - 1\|_{H^m} \le C_m \kappa^2$. Writing $\mathcal{L}_{\mathrm{norm}}(\dot{\mathcal{J}}) = (w - \langle w \rangle_{\Omega^0}) - (U_0/\bar{V}_0 - 1)\langle w \rangle_{\Omega^0}$ with $w = \frac{2}{3}\dot{\mathcal{J}} + ((3 c_{0, *} U_0^2)^{-1} - \frac{2}{3})\dot{\mathcal{J}}$, and using $\|f - \langle f \rangle_{\Omega^0}\|_{H^m} \le \|f\|_{H^m}$ and $|\langle w \rangle_{\Omega^0}| \le \|w\|_{L^2} \le \|w\|_{H^m}$, both bounds in (5.5) follow immediately.

(3) Since $\partial_y \chi_{20} = 0$ and $\partial_z \phi_a = 0$, we have $2 \nabla \chi_{20}(t) \cdot \mathcal{K}_V(v)(t) = -2 \cos^2(k_0 t) Q_{20}(z) \dot{P}^{(1)}[v](y) + 2 \nabla \chi_{20}(t) \cdot \mathbf{m}_{\mathrm{sm}}[v](t)$. Because $2 \cos^2(k_0 t) \ge 0$ is independent of $(y, z)$ and $L_x^{-1} \int_0^{L_x} 2 \cos^2(k_0 t)\,dt = 1$, using $\|Q_{20} - 1\|_{C^m} \le C_m \kappa^2$, $\|\nabla \chi_{20}\|_{C^m} \le C_m$, Cauchy–Schwarz in $t$, and (5.4) yields
$$
\frac{1}{L_x} \int_0^{L_x} \|2 \nabla \chi_{20}(t) \cdot \mathcal{K}_V(v)(t)\|_{H^m_{y, z}}\,dt
\le \left(\frac{50}{41} + C_m^{(1)} \kappa\right) \|v\|_{H^m} + C_m |\langle v \rangle_{\Omega^0}| + C_{m, \kappa} \|\partial_x v\|_{H^{m-1}}
$$
(with the last term absent when $\partial_x v = 0$). Since $\frac{2}{3} \cdot \frac{50}{41} = \frac{100}{123} < \frac{21}{25}$ (in fact $\frac{100}{123} \in (0.813008, 0.813009)$), choose $\kappa_1^*(s) \in (0, \kappa_0(s)]$ so that $c_{0, *} \in [\frac{1}{4}, 1]$ and $(\frac{2}{3} + C_m^{(2)} \kappa^2)(\frac{50}{41} + C_m^{(1)} \kappa) \le \frac{21}{25}$ for all $0 \le m \le s$ and $\kappa \in (0, \kappa_1^*(s))$, where $C_m^{(2)}$ is the constant in (5.5). For $v \in H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$, Minkowski's integral inequality gives $\|\langle f \rangle_x\|_{H^m} \le L_x^{-1} \int_0^{L_x} \|f(t)\|_{H^m_{y, z}}\,dt$, so $\|\mathcal{L}_V(v)\|_{H^m} \le \frac{21}{25} \|v\|_{H^m}$ and $\|(I - \mathcal{L}_V)^{-1}\| \le (1 - \frac{21}{25})^{-1} = \frac{25}{4}$ by Neumann series. For $m \in \{4, \dots, s\}$ and $\mathbf{v} \in \mathcal{V}^m$, combining (5.5) with (4.7) (and $\|\mathbf{v}\|_{H^m} \le 1$) gives (5.6). $\square$

For $\kappa \in (0, \kappa_1^*(s))$ and $0 \le \ell \le s - 1$, define $\mathcal{V}_\eta : H^{\ell + 2}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) \to H^{\ell + 1}_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ by
$$
\mathcal{V}_\eta(\dot\eta) := (I - \mathcal{L}_V)^{-1} \mathcal{L}_{\mathrm{norm}}\!\big(\langle 2 \nabla \chi_{20} \cdot \mathcal{K}_\eta(\dot\eta) \rangle_x\big), \tag{5.7}
$$
and, with $(g, T)$ defined as in Theorem 1.1, define the bounded linear operator $\mathcal{L}_{\mathrm{full}} : H^{\ell + 2}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2) \to H^\ell_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ by
$$
\mathcal{L}_{\mathrm{full}}(\dot\eta) := \mathbb{P}_\perp \Big( g \dot\eta - T \Delta' \dot\eta + \big(\mathcal{K}_\eta(\dot\eta) + \mathcal{K}_V(\mathcal{V}_\eta(\dot\eta))\big)_1\big|_{z=0} \Big). \tag{5.8}
$$

**Lemma 5.2 (Dispersion parameters and invertibility of $\mathcal{L}_{\mathrm{full}}$).**
*Set $g_0 := \frac{819}{2419}$ and $\hat{T}_0 := \frac{400}{2419}$. There exists $\kappa_2^*(s) \in (0, \kappa_1^*(s)]$ such that for every $\kappa \in (0, \kappa_2^*(s))$:*
1. *With $\hat{T} := T \kappa^2$, we have $|g - g_0| + |\hat{T} - \hat{T}_0| \le C \kappa^2$, $g \ge \frac{33}{100} > 0$, $\hat{T} - \frac{1}{3} U_0(0)^2 \kappa^2 \ge \frac{16}{100} > 0$ (hence $T > 0$), $U_0(0)^2 \le \frac{101}{100}$, and $g + T |\mathbf{k}^{(i)}|^2 = N_0(\mathbf{k}^{(i)})$ for $i = 0, 1$.*
2. *On every basis mode $e_{m_1, n_1}(x, y) := \cos(m_1 \kappa_1 x)\cos(n_1 \kappa_2 y)$ with $m_1, n_1 \in \mathbb{Z}_{\ge 0}$, $m_1 + n_1$ even, and $(m_1, n_1) \notin \{(0, 0), (2, 0), (1, 1)\}$, we have $\mathcal{L}_{\mathrm{full}}(e_{m_1, n_1}) = L_{\mathrm{full}}(m_1, n_1) e_{m_1, n_1}$, where $L_{\mathrm{full}}(m_1, n_1) = g + T K^2 - N_0(m_1 \kappa_1, n_1 \kappa_2)$ for $m_1 \neq 2$ and $L_{\mathrm{full}}(2, 2j) = g + T K^2 - N_{\mathrm{full}}(2j)$ for $j \ge 1$ (with $\hat{K}^2 := m_1^2 + r^2 n_1^2$, $K := \kappa \hat{K}$). Uniformly for all $j \ge 1$, setting $\hat{M}_j := 2 j r$ and $M_j := 2 j \kappa_2$,*
   $$
   \left\| \mathcal{V}_\eta(e_{2, 2j}) - \frac{8}{3 \hat{M}_j^2 - 4} \cos(M_j y) \right\|_{L^2} \le C \kappa, \qquad
   \left| N_{\mathrm{full}}(2j) - \frac{12}{3 \hat{M}_j^2 - 4} \right| \le C \kappa. \tag{5.9}
   $$
   *In particular, for $j = 1$, $\big\|\mathcal{V}_\eta(e_{2, 2}) - \frac{50}{23}\cos(2\kappa_2 y)\big\|_{L^2} \le C \kappa$ and $\big|L_{\mathrm{full}}(2, 2) + \frac{102236}{55637}\big| \le C \kappa$.*
3. *For all such $(m_1, n_1)$, $|L_{\mathrm{full}}(m_1, n_1)| \ge \frac{1}{20}(1 + \hat{K}^2) \ge \frac{1}{20}(1 + K^2)$ (and $|L_{\mathrm{full}}(2, 2)| \ge 1$). Consequently, for every integer $0 \le \ell \le s - 1$, $\mathcal{L}_{\mathrm{full}} : H^{\ell + 2}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2) \to H^\ell_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ is a bounded isomorphism with $\|\mathcal{L}_{\mathrm{full}}^{-1} h\|_{H^{\ell + 2}(\mathbb{T}^2)} \le C_\ell \|h\|_{H^\ell(\mathbb{T}^2)}$. Moreover, $\mathcal{V}_\eta(\eta_1) = 0$ and $\mathbb{P}_\perp\big(g \eta_1 - T \Delta' \eta_1 + (\mathcal{K}_\eta(\eta_1))_1|_{z=0}\big) = 0$.*

*Proof.*
(1) Here $|\mathbf{k}^{(0)}|^2 = 4 \kappa^2$ and $|\mathbf{k}^{(1)}|^2 = (1 + r^2)\kappa^2 = \frac{41}{25}\kappa^2$, so $\hat{T}_0 = \frac{1 - 25/41}{4 - 41/25} = \frac{400}{2419} \in (0.165357, 0.165358)$ and $g_0 = 1 - 4\hat{T}_0 = \frac{819}{2419} \in (0.338569, 0.338570)$. By Proposition 2.4(2), $|N_0(\mathbf{k}^{(0)}) - 1| + |N_0(\mathbf{k}^{(1)}) - \frac{25}{41}| + |U_0(0)^2 - 1| \le C \kappa^2$, giving $|g - g_0| + |\hat{T} - \hat{T}_0| \le C \kappa^2$. Since $g_0 - \frac{33}{100} > \frac{8}{1000}$ and $\hat{T}_0 - \frac{16}{100} > \frac{5}{1000}$, the stated inequalities hold for $\kappa$ sufficiently small, and $g + T|\mathbf{k}^{(i)}|^2 = N_0(\mathbf{k}^{(i)})$ holds by definition.

(2) For $m_1 = 0$, $\partial_x e_{0, n_1} = 0$, so $\mathcal{K}_\eta(e_{0, n_1}) = 0$ and $N_0(0, n_1 \kappa_2) = 0$. For $m_1 \ge 1$, setting $\mathbf{k} := (m_1 \kappa_1, n_1 \kappa_2)$, Lemma 2.3(1) gives $\mathcal{K}_\eta(e_{m_1, n_1}) = \nabla \big(-k_1^{-1} Q_{\mathbf{k}}(z) \sin(k_1 x)\cos(k_2 y)\big)$, whose first component at $z = 0$ is $-N_0(\mathbf{k}) e_{m_1, n_1}$. When $m_1 \neq 2$, $\langle 2 \nabla \chi_{20} \cdot \mathcal{K}_\eta(e_{m_1, n_1}) \rangle_x = 0$ by $x$-orthogonality of $\cos(2\kappa_1 x), \sin(2\kappa_1 x)$ with $\cos(m_1 \kappa_1 x), \sin(m_1 \kappa_1 x)$, so $\mathcal{V}_\eta(e_{m_1, n_1}) = 0$ (including $\mathcal{V}_\eta(\eta_1) = 0$ for $(m_1, n_1) = (1, 1)$), giving $L_{\mathrm{full}}(m_1, n_1) = g + T K^2 - N_0(\mathbf{k})$.

Now let $m_1 = 2$ and $n_1 = 2j$ ($j \ge 1$), so $k_1 = k_0$, $M_j = 2j \kappa_2 = \kappa \hat{M}_j$, and $\hat{M}_j \ge \frac{8}{5}$ (hence $3 \hat{M}_j^2 - 4 \ge \frac{92}{25}$). Since $U_0$ and $\chi_{20}$ are independent of $y$, for any $v(y, z) = \hat{v}(z) \cos(M_j y)$ with $\hat{v} \in L^2(-1, 0)$, $\mathcal{K}_V(v) = \nabla(\hat\phi(z) \sin(k_0 x)\cos(M_j y))$ for some $\hat\phi \in H^1(-1, 0)$, so $\mathcal{L}_V$ maps the closed subspace $Y_j := \{ \hat{v}(z)\cos(M_j y) : \hat{v} \in L^2(-1, 0) \} \subset H^0_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ into itself. Note that
$$
\dot{\mathcal{J}}_j := \langle 2 \nabla \chi_{20} \cdot \mathcal{K}_\eta(e_{2, 2j}) \rangle_x
= \left( Q_{20} Q_{(k_0, M_j)} + \frac{Q_{20}' Q_{(k_0, M_j)}'}{k_0^2} \right) \cos(M_j y) \in Y_j.
$$
By Proposition 2.4(2) and (2.5), since $\frac{k_0^2}{k_0^2 + M_j^2} = \frac{4}{4 + \hat{M}_j^2} \le 1$, we have $\big\|\dot{\mathcal{J}}_j - \frac{4}{4 + \hat{M}_j^2} \cos(M_j y)\big\|_{L^2} \le C \kappa^2$ uniformly in $j \ge 1$, so (5.5) gives $\big\|\mathcal{L}_{\mathrm{norm}}(\dot{\mathcal{J}}_j) - \frac{8}{3(4 + \hat{M}_j^2)} \cos(M_j y)\big\|_{L^2} \le C \kappa^2$. Likewise, applying Lemma 5.1(1)–(2) (at $m = 0$) to $\cos(M_j y)$ gives $\dot{P}^{(1)}[\cos(M_j y)] = -\frac{4}{4 + \hat{M}_j^2}\big(\int_{-1}^0 2 U_0^{-3} Q_{20}\,dz\big)\cos(M_j y)$, hence
$$
\left\| \mathcal{L}_V(\cos(M_j y)) - \frac{16}{3(4 + \hat{M}_j^2)} \cos(M_j y) \right\|_{L^2} \le C \kappa. \tag{5.10}
$$
Set $v_{\mathrm{sw}, j} := \frac{8}{3 \hat{M}_j^2 - 4} \cos(M_j y)$ (note $0 < \frac{8}{3 \hat{M}_j^2 - 4} \le \frac{50}{23}$). Since $\big(1 - \frac{16}{3(4 + \hat{M}_j^2)}\big) \frac{8}{3 \hat{M}_j^2 - 4} = \frac{8}{3(4 + \hat{M}_j^2)}$, we obtain $\|(I - \mathcal{L}_V)(\mathcal{V}_\eta(e_{2, 2j}) - v_{\mathrm{sw}, j})\|_{L^2} \le C \kappa$. By Lemma 5.1(3) (at $m = 0$), $\mathcal{V}_\eta(e_{2, 2j}) = \hat{v}_j(z)\cos(M_j y) \in Y_j$ satisfies the first bound in (5.9) (and $\|\mathcal{V}_\eta(e_{2, 2j})\|_{L^2} \le C$). Next, $(\mathcal{K}_V(\mathcal{V}_\eta(e_{2, 2j})))_1|_{z=0} = \alpha_j e_{2, 2j}$ for a scalar $\alpha_j \in \mathbb{R}$. By Lemma 5.1(1), $\|m_{\mathrm{sm}, 1}[\mathcal{V}_\eta(e_{2, 2j})]|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C \kappa \|\mathcal{V}_\eta(e_{2, 2j})\|_{L^2} \le C \kappa$, while $\dot{P}^{(1)}[\mathcal{V}_\eta(e_{2, 2j})] = -\frac{4}{4 + \hat{M}_j^2}\big(\int_{-1}^0 2 U_0^{-3} Q_{20} \hat{v}_j\,dz\big)\cos(M_j y)$ has coefficient within $C \kappa$ of $-\frac{64}{(4 + \hat{M}_j^2)(3 \hat{M}_j^2 - 4)}$. Since $\|e_{2, 2j}\|_{L^2(\mathbb{T}^2)} = \frac{1}{2}$, setting $N_{\mathrm{full}}(2j) := N_0(k_0, M_j) - \alpha_j$ and using (2.5) and $\frac{4}{4 + \hat{M}_j^2} + \frac{64}{(4 + \hat{M}_j^2)(3 \hat{M}_j^2 - 4)} = \frac{12}{3 \hat{M}_j^2 - 4}$ gives the second bound in (5.9). For $j = 1$, $\hat{M}_1 = \frac{8}{5}$, $\frac{8}{3\hat{M}_1^2 - 4} = \frac{50}{23}$, $\frac{12}{3\hat{M}_1^2 - 4} = \frac{75}{23}$, and $g_0 + \hat{T}_0(4 + \frac{64}{25}) - \frac{75}{23} = -\frac{102236}{55637} \in (-1.837555, -1.837554)$ (verified in `verify.py`, Section 4).

(3) Set $\hat{T}_{\mathrm{eff}} := \hat{T} - \frac{1}{3} U_0(0)^2 \kappa^2 \ge \frac{16}{100}$. Since $U_0' \ge 0$, Lemma 2.3(2),(4) gives, for all $(m_1, n_1) \neq (0, 0)$,
$$
N_0(m_1 \kappa_1, n_1 \kappa_2) \le \frac{m_1^2}{\hat{K}^2} U_0(0)^2 (K \coth K)
\le U_0(0)^2 \frac{m_1^2}{\hat{K}^2} + \frac{1}{3} U_0(0)^2 \kappa^2 \hat{K}^2.
$$
Thus for $m_1 \neq 2$, $L_{\mathrm{full}}(m_1, n_1) \ge \frac{33}{100} + \frac{16}{100} \hat{K}^2 - \frac{101}{100} \frac{m_1^2}{\hat{K}^2}$. If $\hat{K}^2 \ge 9$, this is at least $\frac{33}{100} - \frac{101}{100} + \frac{11}{100} \cdot 9 + \frac{1}{20} \hat{K}^2 = \frac{31}{100} + \frac{1}{20} \hat{K}^2 \ge \frac{1}{20}(1 + \hat{K}^2)$. Since $m_1 \ge 3$ gives $m_1^2 \ge 9$ and $n_1 \ge 4$ gives $r^2 n_1^2 \ge \frac{256}{25} > 9$, the only pairs in $\mathbb{Z}_{\ge 0}^2$ with $m_1 + n_1$ even and $\hat{K}^2 < 9$ are $(0, 0), (0, 2), (1, 1), (1, 3), (2, 0), (2, 2)$. For $(0, 2)$ ($\hat{K}^2 = \frac{64}{25}$) and $(1, 3)$ ($\hat{K}^2 = \frac{169}{25}$), direct arithmetic (checked in `verify.py`, Section 4) gives $\frac{33}{100} + \frac{16}{100}\hat{K}^2 - \frac{101}{100}\frac{m_1^2}{\hat{K}^2} > \frac{1}{2} > \frac{1}{20}(1 + \hat{K}^2)$.

For $m_1 = 2$, $n_1 = 2j$ ($j \ge 1$), shrink $\kappa_2^*(s)$ so that $|N_{\mathrm{full}}(2j) - \frac{12}{3 \hat{M}_j^2 - 4}| \le \frac{1}{4}$ for all $j \ge 1$ and $|g - g_0| + |\hat{T} - \hat{T}_0|(4 + \frac{64}{25}) \le \frac{1}{4}$. For $j = 1$, since $-\frac{102236}{55637} < -\frac{9}{5}$, we get $L_{\mathrm{full}}(2, 2) \le -\frac{13}{10} < -1$, so $|L_{\mathrm{full}}(2, 2)| \ge 1 > \frac{1}{20}(1 + 4 + \frac{64}{25})$. For $j \ge 2$, $\hat{M}_j \ge \frac{16}{5}$, so $\frac{12}{3 \hat{M}_j^2 - 4} \le \frac{75}{167} < \frac{1}{2}$, hence $N_{\mathrm{full}}(2j) < 1$ and $L_{\mathrm{full}}(2, 2j) \ge \frac{33}{100} - 1 + \frac{11}{100}(4 + \frac{256}{25}) + \frac{1}{20}\hat{K}^2 > \frac{1}{2} + \frac{1}{20}\hat{K}^2 \ge \frac{1}{20}(1 + \hat{K}^2)$. Since $\kappa \le \frac{1}{5} < 1$, $K^2 \le \hat{K}^2$. By density of finite linear combinations of $\{e_{m_1, n_1}\}$ in $H^{\ell + 2}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ and continuity of $\mathcal{L}_{\mathrm{full}}$, $\mathcal{L}_{\mathrm{full}}$ is the Fourier multiplier $L_{\mathrm{full}}(|m_1|, |n_1|)$, and Plancherel (using $(1 + K^2)^{\ell + 2} = (1 + K^2)^2 (1 + K^2)^\ell$) gives $\|\mathcal{L}_{\mathrm{full}}^{-1} h\|_{H^{\ell + 2}(\mathbb{T}^2)} \le C_\ell \|h\|_{H^\ell(\mathbb{T}^2)}$. $\square$

### 5.2. The inner fixed point for (S1)–(S6)

Fix $\kappa \in (0, \kappa_2^*(s))$. Define the transverse half-period shift $(\mathcal{S} f)(x, y, z) := f(x, y + L_y/2, z)$ (and analogously on $\mathbb{T}^2$). Since $f(x, -y + L_y/2, z) = f(x, -(y + L_y/2), z)$ for $L_y$-periodic $f$, $\mathcal{S}$ is an isometric involution preserving every $H^m_{\diamond, \mathrm{p}}$, fixing $U_0$ and $\eta_0$, and satisfying $\mathcal{S} \eta_1 = -\eta_1$.

For $m \in \{s - 2, s - 1, s\}$ (so $m \ge 4$ and $m - 1 \ge 3$), consider the tuple $\mathbf{z} := (V, w_R, w_c, \tilde\eta, a_0, \delta)$ in the Banach space
$$
\mathcal{X}_m := H^m_{\diamond, \mathrm{ee}} \times H^m_{\diamond, \mathrm{oe}} \times \mathbb{R} \times H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) \times \mathbb{R} \times \mathbb{R}
$$
(equipped with the sum of component norms), centered at $\mathbf{z}_* := (U_0, 0, 0, \eta_0, 0, 0)$. For $\mathbf{z}$ near $\mathbf{z}_*$, set $\eta := a_0 + \delta \tilde\eta$, $\varphi := (1 + z)\eta$, $\rho := 1 + \eta$, and define:
$$
\mathbf{g} := \nabla V \times (\nabla w_R + w_c \mathbf{e}_1), \qquad
\mathbf{b} := \mathcal{B}(\mathbf{g}), \qquad
\beta_0 := \langle V(\partial_x w_R + w_c) - b_1 \rangle_{\Omega^0}, \tag{5.11}
$$
$$
A := V^{-2} G[\eta], \qquad
\nabla \psi := \mathcal{G}\big(A,\, \mathbf{F}_{\mathrm{bc}}[\tilde\eta] - A(\mathbf{b} + \beta_0 \mathbf{e}_1)\big), \qquad
\underline{\mathbf{m}} := \nabla \psi + \mathbf{b} + \beta_0 \mathbf{e}_1, \tag{5.12}
$$
where $\psi \in H^{m+1}_{\diamond, \mathrm{oe}}$ has $\langle \psi \rangle_{\Omega^0} = 0$, together with $\mathbf{m}_p := J^{-\top} \underline{\mathbf{m}}$, $u_{1, p} := V + \delta m_{p, 1} / V$, $\bar{u}_1 := \rho u_{1, p}$,
$$
\tilde{\mathbf{v}} := \frac{1}{\bar{u}_1} \begin{pmatrix} V^{-1} (G[\eta] \underline{\mathbf{m}})_2 \\ V \big((A \underline{\mathbf{m}})_3 - (1 + z)\partial_x \tilde\eta\big) \end{pmatrix}, \qquad
\mathbf{v} := \delta \tilde{\mathbf{v}}, \qquad
h_1 := \frac{|\mathbf{m}_p|^2 V}{u_{1, p}}, \qquad
h_2 := \frac{|\mathbf{m}_p|^2}{V^2 u_{1, p}}. \tag{5.13}
$$
(Because $m \ge 4$, $V, w_R \in C^2(\overline{\Omega^0})$, so $\mathbf{g} \in H^{m-1}_{\diamond, -} \cap C^1$ satisfies $\nabla \cdot \mathbf{g} = 0$ classically, and Lemma 4.2(4) applies.) When $(w_R, w_c) = (\delta \hat{R}, \delta c_0)$, (5.11)–(5.13) ensure that $\underline{\mathbf{m}} \in H^m_{\diamond, +}$ satisfies (S1)–(S4) (since $\int_{\Omega^0} A \underline{\mathbf{m}} \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F}_{\mathrm{bc}}[\tilde\eta] \cdot \nabla \theta$, $\nabla \times \underline{\mathbf{m}} = \nabla \times \mathbf{b} = \mathbf{g}$, and $\langle \partial_x \psi \rangle_{\Omega^0} = 0$), that $\mathbf{v} = (\bar{u}_2/\bar{u}_1, \bar{u}_3/\bar{u}_1)$ matches Proposition 2.2(b), and that $v_z|_{z=-1, 0} = 0$ by (S3).

**Proposition 5.3 (Inner fixed point for (S1)–(S6)).**
*For every $\kappa \in (0, \kappa_2^*(s))$, there exist constants $r_V, r_c, M_R, M_1, \rho_{\mathrm{in}}, \delta_{\mathrm{in}} > 0$ (depending only on $s$ and $\kappa$, with $r_c \le \frac{1}{8}$ and $\delta_{\mathrm{in}} \le \rho_{\mathrm{in}}/4$) such that on the parameter set*
$$
\mathcal{P}_{\mathrm{in}} := \Big\{ (\tilde\eta, a_0, \bar{V}, \delta) \in H^{s+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) \times \mathbb{R}^3 :
\|\tilde\eta - \eta_0\|_{H^{s+1}(\mathbb{T}^2)} + |a_0| + |\bar{V} - \bar{V}_0| + |\delta| \le \rho_{\mathrm{in}},\; |\delta| \le \delta_{\mathrm{in}} \Big\},
$$
*the following hold (with $\mathbf{b}, \beta_0, \nabla \psi, \underline{\mathbf{m}}, \mathbf{m}_p, \mathbf{v}, u_{1, p}, h_1, h_2$ evaluated at $(w_R, w_c) = (\delta \hat{R}, \delta c_0)$):*
1. *(Existence, uniqueness, $H^s$ bound, and $H^{s-1}$ Lipschitz continuity.) For each $p = (\tilde\eta, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$, there is a unique triple $(V, \hat{R}, c_0) =: \mathcal{S}_{\mathrm{in}}(p)$ in*
   $$
   \mathcal{B}_{\mathrm{in}}(\bar{V}, \delta) := \Big\{ (V, \hat{R}, c_0) \in H^s_{\diamond, \mathrm{ee}} \times H^s_{\diamond, \mathrm{oe}} \times \mathbb{R} :
   \langle V \rangle_{\Omega^0} = \bar{V},\; \|V - U_0\|_{H^s} \le r_V,\;
   $$
   $$
   \qquad \|\partial_x V\|_{H^{s-1}} \le M_1 |\delta|,\; \|\hat{R}\|_{H^s} \le M_R,\; |c_0 - c_{0, *}| \le r_c \Big\}
   $$
   *solving (S1)–(S6), with $\rho \ge \frac{3}{4}$, $V \ge \frac{3}{4}$, $u_{1, p} \ge \frac{1}{2}$, $c_0 \ge \frac{1}{8}$, $\mathbf{v} \in \mathcal{V}^s$, $\|\mathbf{v}\|_{H^s} \le C_\kappa |\delta|$, and*
   $$
   \|V - U_0\|_{H^s} + \|\underline{\mathbf{m}} - \nabla \chi_{20}\|_{H^s} + \|\mathbf{m}_p - \nabla \chi_{20}\|_{H^s}
   \le C_\kappa \big( \|\tilde\eta - \eta_0\|_{H^{s+1}(\mathbb{T}^2)} + |a_0| + |\bar{V} - \bar{V}_0| + |\delta| \big). \tag{5.14}
   $$
   *For any $p_1, p_2 \in \mathcal{P}_{\mathrm{in}}$, setting $d(p_1, p_2) := \|\tilde\eta_1 - \tilde\eta_2\|_{H^s(\mathbb{T}^2)} + |a_{0, 1} - a_{0, 2}| + |\bar{V}_1 - \bar{V}_2| + |\delta_1 - \delta_2|$,*
   $$
   \|V_1 - V_2\|_{H^{s-1}} + \|\hat{R}_1 - \hat{R}_2\|_{H^{s-1}} + |c_{0, 1} - c_{0, 2}|
   + \|\underline{\mathbf{m}}_1 - \underline{\mathbf{m}}_2\|_{H^{s-1}} + \|\mathbf{m}_{p, 1} - \mathbf{m}_{p, 2}\|_{H^{s-1}}
   + \|\nabla \psi_1 - \nabla \psi_2\|_{H^{s-1}}
   \le C_\kappa d(p_1, p_2). \tag{5.15}
   $$
2. *($C^2$ regularity at $\delta = a_0 = 0$.) For each $m \in \{s - 2, s - 1, s\}$, there exist $C^2$ maps $(\tilde\eta, \bar{V}) \mapsto V^0(\tilde\eta, \bar{V}) \in H^m_{\diamond, \mathrm{ee}, \mathrm{ind}}$ and $\mathbf{m}^0(\tilde\eta, \bar{V}) := \mathcal{G}((V^0)^{-2} I, \mathbf{F}_{\mathrm{bc}}[\tilde\eta]) \in Z^m \cap H^m_{\diamond, +}$ with bounded first and second Fréchet derivatives on $\mathcal{Q}_m := \{ \|\tilde\eta - \eta_0\|_{H^{m+1}(\mathbb{T}^2)} \le \rho_{\mathrm{in}},\; |\bar{V} - \bar{V}_0| \le \rho_{\mathrm{in}} \}$, agreeing with the $(V, \mathbf{m}_p)$ components of $\mathcal{S}_{\mathrm{in}}(\tilde\eta, 0, \bar{V}, 0)$ whenever $(\tilde\eta, 0, \bar{V}, 0) \in \mathcal{P}_{\mathrm{in}}$. They satisfy $\langle m_1^0(\tilde\eta, \bar{V})|_{z=0} \rangle_{\mathbb{T}^2} = 0$, $D_{\tilde\eta} V^0(\eta_0, \bar{V}_0) = \mathcal{V}_\eta$, $D_{\tilde\eta} \mathbf{m}^0(\eta_0, \bar{V}_0) = \mathcal{K}_\eta + \mathcal{K}_V \circ \mathcal{V}_\eta$, and, setting $U_{\bar{V}} := (\bar{V}/\bar{V}_0) U_0$ and $\chi_{20, \bar{V}} := (\bar{V}/\bar{V}_0)^2 \chi_{20}$,*
   $$
   V^0(\eta_0, \bar{V}) = U_{\bar{V}}, \qquad \mathbf{m}^0(\eta_0, \bar{V}) = \nabla \chi_{20, \bar{V}}. \tag{5.16}
   $$
3. *($H^{s-2}$ mixed-difference bound.) For any $(\tilde\eta_1, a_0, \bar{V}, \delta), (\tilde\eta_2, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$, writing $(V_i, \underline{\mathbf{m}}_i, \mathbf{m}_{p, i}, \nabla \psi_i)$ for the fields at $(\tilde\eta_i, a_0, \bar{V}, \delta)$ and $(V_i^0, \mathbf{m}_i^0) := (V^0, \mathbf{m}^0)(\tilde\eta_i, \bar{V})$,*
   $$
   \|(V_1 - V_2) - (V_1^0 - V_2^0)\|_{H^{s-2}}
   + \|(\mathbf{m}_{p, 1} - \mathbf{m}_{p, 2}) - (\mathbf{m}_1^0 - \mathbf{m}_2^0)\|_{H^{s-2}}
   + \|(\underline{\mathbf{m}}_1 - \underline{\mathbf{m}}_2) - (\mathbf{m}_1^0 - \mathbf{m}_2^0)\|_{H^{s-2}}
   $$
   $$
   \qquad + \|(\nabla \psi_1 - \nabla \psi_2) - (\mathbf{m}_1^0 - \mathbf{m}_2^0)\|_{H^{s-2}}
   \le C_\kappa (|\delta| + |a_0|) \|\tilde\eta_1 - \tilde\eta_2\|_{H^s(\mathbb{T}^2)}. \tag{5.17}
   $$
4. *(Symmetries.) For every $(\tilde\eta, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$, $\mathcal{S}_{\mathrm{in}}(\mathcal{S}\tilde\eta, a_0, \bar{V}, \delta) = (\mathcal{S} V, \mathcal{S} \hat{R}, c_0)$ (and $\mathbf{m}_p, \underline{\mathbf{m}}, \mathbf{b}, \nabla \psi, \mathbf{v}$ transform by $\mathcal{S}$). If $\partial_y \tilde\eta = 0$, then $V, \hat{R}, \underline{\mathbf{m}}, \mathbf{m}_p, \mathbf{b}, \nabla \psi, \mathbf{v}$ are all independent of $y$, with $\underline{m}_2 = m_{p, 2} = b_2 = v_y = 0$.*

*Proof.*
*Step 1 (Smoothness of the elliptic block and constant setup).* Set $h_{2, *} := |\nabla \chi_{20}|^2 / U_0^3 \in H^s_{\diamond, \mathrm{ee}}$, let $C_{s, \kappa}^{\mathrm{tr}}$ be the constant in the first bound of (4.8) at $m = s$, and fix $M_R := 2 C_{s, \kappa}^{\mathrm{tr}} (\|h_{2, *}\|_{H^s} + 1)$. Writing $\rho^{-1} = (1 + \eta)^{-1}$, $V^{-\gamma} = U_0^{-\gamma}(1 + U_0^{-1}(V - U_0))^{-\gamma}$, and $u_{1, p}^{-1} = U_0^{-1}(1 + U_0^{-1}(u_{1, p} - U_0))^{-1}$, by Lemma 4.1(2)–(4) and Lemma 4.2(4)–(5) (and noting that $\mathcal{B}$ is a bounded linear map on $H^{m-1}_{\diamond, -}$ via its defining vector potential, and $(V, w_R, w_c) \mapsto \mathbf{g}$ is continuous bilinear into $H^{m-1}_{\diamond, -}$), there exists $r_0 = r_0(s, \kappa) \in (0, \frac{1}{4}]$ such that for every $m \in \{s - 2, s - 1, s\}$, on the open ball $\mathcal{U}_m := \{ \mathbf{z} \in \mathcal{X}_m : \|\mathbf{z} - \mathbf{z}_*\|_{\mathcal{X}_m} < r_0 \}$:
- $\rho \ge \frac{3}{4}$, $V \ge \frac{3}{4}$, $u_{1, p} \ge \frac{1}{2}$, $A \in \mathcal{A}_m$, $\|\mathbf{v}\|_{H^m} \le 1$, and (for $m = s$) $\|h_2 - h_{2, *}\|_{H^s} \le 1$;
- the maps $\mathbf{z} \mapsto (\mathbf{b}, \beta_0, \nabla \psi, \underline{\mathbf{m}}, \mathbf{m}_p, \tilde{\mathbf{v}}, h_1, h_2)$ are $C^\infty$ with bounded values and bounded first and second Fréchet derivatives;
- at $\mathbf{z}_*$, $\mathbf{b} = 0$, $\beta_0 = 0$, $\underline{\mathbf{m}} = \mathbf{m}_p = \nabla \chi_{20}$, $h_1(\mathbf{z}_*) = |\nabla \chi_{20}|^2$, and $D_V h_1(\mathbf{z}_*)[v] = 2 \nabla \chi_{20} \cdot \mathcal{K}_V(v)$.

Likewise, choose $r_J = r_J(s, \kappa) > 0$ so that for every $m \in \{s - 2, s - 1, s\}$, on $\mathcal{W}_m := \{ (\mathcal{J}, \bar{V}) \in H^m_{\diamond, \mathrm{ee}} \times \mathbb{R} : \|\mathcal{J} - E_0\|_{H^m} < r_J,\; |\bar{V} - \bar{V}_0| < \frac{1}{4} \}$, we have $\|E_0^{-1}(\mathcal{J} - E_0)\|_{H^m} < (2 K_{m, \kappa})^{-1}$, $\mathcal{J} \ge \frac{1}{2} E_0 > 0$, $\langle \mathcal{J}^{1/3} \rangle_{\Omega^0} \ge \frac{1}{2} c_{0, *}^{1/3} \bar{V}_0 > 0$, and both $\mathcal{N}(\mathcal{J}, \bar{V})$ and $\mathcal{C}(\mathcal{J}, \bar{V}) := (\langle \mathcal{J}^{1/3} \rangle_{\Omega^0} / \bar{V})^3$ are $C^\infty$ with bounded first and second Fréchet derivatives (note $\mathcal{C}(E_0, \bar{V}_0) = c_{0, *}$). Fix $r_c := \frac{1}{8}$ and $M_1 := 2 K_{s-1, \kappa} \big(\sup_{\mathcal{U}_s} \|\tilde{\mathbf{v}}\|_{H^{s-1}}\big) (\|U_0\|_{H^s} + r_0)$. In what follows, let $C_1$ denote a sufficiently large constant depending only on $(s, \kappa)$ (including $M_R, r_0, r_J, M_1$), independent of $r_V, \rho_{\mathrm{in}}, \delta_{\mathrm{in}}$.

Whenever $(V, \hat{R}, c_0) \in \mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ and $p \in \mathcal{P}_{\mathrm{in}}$ with $r_V + \rho_{\mathrm{in}} + (M_R + 2)\delta_{\mathrm{in}} < r_0$, the tuple $\mathbf{z} := (V, \delta \hat{R}, \delta c_0, \tilde\eta, a_0, \delta)$ lies in $\mathcal{U}_s$ (hence in $\mathcal{U}_m$ for $m \in \{s - 2, s - 1, s\}$, since $\|\cdot\|_{\mathcal{X}_m} \le \|\cdot\|_{\mathcal{X}_s}$), with $\|\mathbf{z} - \mathbf{z}_*\|_{\mathcal{X}_s} \le \|V - U_0\|_{H^s} + (M_R + 3)\rho(p)$, where $\rho(p) := \|\tilde\eta - \eta_0\|_{H^{s+1}(\mathbb{T}^2)} + |a_0| + |\bar{V} - \bar{V}_0| + |\delta|$. Set $\mathcal{J} := L_x^{-1} I_{\mathbf{v}}[h_1(\mathbf{z})]$ and define the inner map
$$
\Phi_{\mathrm{in}}(V, \hat{R}, c_0; p) := \big(\mathcal{N}(\mathcal{J}, \bar{V}),\, F_{\mathrm{per}, \mathbf{v}}[h_2(\mathbf{z})],\, \mathcal{C}(\mathcal{J}, \bar{V})\big).
$$
Notice that a fixed point of $\Phi_{\mathrm{in}}(\cdot; p)$ satisfies $c_0 V^3 = \mathcal{J} = L_x^{-1} I_{\mathbf{v}}[h_1]$ and $\hat{R} = F_{\mathrm{per}, \mathbf{v}}[h_2]$, i.e., (S5)–(S6), and conversely any solution of (S1)–(S6) in $\mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ satisfies $\mathcal{J}^{1/3} = c_0^{1/3} V$ and $\langle \mathcal{J}^{1/3} \rangle_{\Omega^0} = c_0^{1/3} \bar{V}$, hence is a fixed point of $\Phi_{\mathrm{in}}(\cdot; p)$.

*Step 2 (Self-map, contraction, and $H^{s-1}$ Lipschitz bound).* Write $h_1(\mathbf{z}) - |\nabla \chi_{20}|^2 = 2 \nabla \chi_{20} \cdot \mathcal{K}_V(V - U_0) + r_h$. By Taylor's theorem on $\mathcal{U}_s$ (comparing $\mathbf{z}$ to $(V, 0, 0, \eta_0, 0, 0)$ and then to $\mathbf{z}_*$), $\|r_h\|_{H^s} \le C_1 (\|V - U_0\|_{H^s}^2 + \rho(p))$. Since $\langle |\nabla \chi_{20}|^2 \rangle_x = E_0$ and $|\nabla \chi_{20}|^2 \in C^\infty(\overline{\Omega^0}) \subset H^{s+1}(\Omega^0)$, Lemma 4.3(2) gives $\|L_x^{-1} I_{\mathbf{v}}[|\nabla \chi_{20}|^2] - E_0\|_{H^s} \le C_1 |\delta|$. Hence $\|\mathcal{J} - E_0\|_{H^s} \le C_1 (\|V - U_0\|_{H^s} + \rho(p))$. Assuming $C_1(r_V + \rho_{\mathrm{in}}) < r_J$ and $\rho_{\mathrm{in}} < \frac{1}{4}$, we have $(\mathcal{J}, \bar{V}) \in \mathcal{W}_s$. Applying (5.6) at $m = s$ (with $|\langle V - U_0 \rangle_{\Omega^0}| = |\bar{V} - \bar{V}_0| \le \rho(p)$ and $\|\partial_x(V - U_0)\|_{H^{s-1}} = \|\partial_x V\|_{H^{s-1}} \le M_1 |\delta|$), (4.7), and $\|\mathcal{N}(\mathcal{J}, \bar{V}) - U_0 - \mathcal{L}_{\mathrm{norm}}(\mathcal{J} - E_0)\|_{H^s} \le C_1(\|\mathcal{J} - E_0\|_{H^s}^2 + |\bar{V} - \bar{V}_0|)$, we obtain for $(V_{\mathrm{new}}, \hat{R}_{\mathrm{new}}, c_{0, \mathrm{new}}) := \Phi_{\mathrm{in}}(V, \hat{R}, c_0; p)$:
$$
\|V_{\mathrm{new}} - U_0\|_{H^s} \le \left(\frac{21}{25} + C_1(r_V + \rho_{\mathrm{in}})\right) \|V - U_0\|_{H^s} + C_1 \rho(p), \tag{5.18}
$$
together with $|c_{0, \mathrm{new}} - c_{0, *}| \le C_1(r_V + \rho_{\mathrm{in}})$ and $\|\hat{R}_{\mathrm{new}}\|_{H^s} \le C_{s, \kappa}^{\mathrm{tr}}(\|h_{2, *}\|_{H^s} + 1) \le M_R$. Moreover, $\langle V_{\mathrm{new}} \rangle_{\Omega^0} = \bar{V}$, and since $D_{\mathbf{v}} \mathcal{J} = 0$ and $\mathcal{J} > 0$, we have $D_{\mathbf{v}} V_{\mathrm{new}} = 0$, so $\partial_x V_{\mathrm{new}} = -\mathbf{v} \cdot \nabla_\perp V_{\mathrm{new}}$; whenever $\|V_{\mathrm{new}} - U_0\|_{H^s} \le r_V < r_0$, Lemma 4.1(3) yields $\|\partial_x V_{\mathrm{new}}\|_{H^{s-1}} \le 2 K_{s-1, \kappa} \|\mathbf{v}\|_{H^{s-1}} \|V_{\mathrm{new}}\|_{H^s} \le M_1 |\delta|$.

Next, take $(V_i, \hat{R}_i, c_{0, i}) \in \mathcal{B}_{\mathrm{in}}(\bar{V}_i, \delta_i)$ for $p_i \in \mathcal{P}_{\mathrm{in}}$ ($i = 1, 2$), and put $dV := V_1 - V_2$, $dR := \hat{R}_1 - \hat{R}_2$, $dc := c_{0, 1} - c_{0, 2}$, $dp := d(p_1, p_2)$, and $\bar\delta := \max(|\delta_1|, |\delta_2|) \le \delta_{\mathrm{in}}$. Then $\|\delta_1 \hat{R}_1 - \delta_2 \hat{R}_2\|_{H^{s-1}} + |\delta_1 c_{0, 1} - \delta_2 c_{0, 2}| \le \bar\delta(\|dR\|_{H^{s-1}} + |dc|) + (M_R + 2) dp$, and writing $\mathbf{v}_1 - \mathbf{v}_2 = \delta_1(\tilde{\mathbf{v}}_1 - \tilde{\mathbf{v}}_2) + (\delta_1 - \delta_2)\tilde{\mathbf{v}}_2$ gives $\|\mathbf{v}_1 - \mathbf{v}_2\|_{H^{s-1}} \le C_1 \bar\delta(\|dV\|_{H^{s-1}} + \|dR\|_{H^{s-1}} + |dc|) + C_1 dp$. By the boundedness of $D h_1, D^2 h_1$ on $\mathcal{U}_{s-1}$,
$$
\|h_1(\mathbf{z}_1) - h_1(\mathbf{z}_2) - 2 \nabla \chi_{20} \cdot \mathcal{K}_V(dV)\|_{H^{s-1}}
\le C_1 (r_V + \rho_{\mathrm{in}}) \|dV\|_{H^{s-1}} + C_1 \bar\delta(\|dR\|_{H^{s-1}} + |dc|) + C_1 dp.
$$
Since $\|h_1(\mathbf{z}_2)\|_{H^s} + \|h_2(\mathbf{z}_2)\|_{H^s} \le C_1$ and $\mathbf{v}_2 \in \mathcal{V}^s$, applying (4.9) and (5.6) at $m = s - 1 \ge 5$ (with $|\langle dV \rangle_{\Omega^0}| = |\bar{V}_1 - \bar{V}_2| \le dp$) and the $C^2$ bound for $\mathcal{N}$ on $\mathcal{W}_{s-1}$ (where $\|\mathcal{J}_i - E_0\|_{H^{s-1}} + |\bar{V}_i - \bar{V}_0| \le C_1(r_V + \rho_{\mathrm{in}})$) gives, for a constant $C_2$ depending only on $(s, \kappa)$,
$$
\|dV_{\mathrm{new}}\|_{H^{s-1}} \le \left(\frac{21}{25} + C_2(r_V + \rho_{\mathrm{in}})\right) \|dV\|_{H^{s-1}} + C_2 \|\partial_x dV\|_{H^{s-2}} + C_2 \bar\delta(\|dR\|_{H^{s-1}} + |dc|) + C_2 dp.
$$
From $\partial_x dV_{\mathrm{new}} = -\mathbf{v}_1 \cdot \nabla_\perp dV_{\mathrm{new}} - (\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp V_{2, \mathrm{new}}$ (in the algebra $H^{s-2}$, using $\|V_{2, \mathrm{new}}\|_{H^s} \le \|U_0\|_{H^s} + r_0$) and from (4.9)–(4.10) for $\mathcal{C}$ and $F_{\mathrm{per}}$, we obtain (for $C_3 \ge C_2$ depending only on $(s, \kappa)$, using $r_V + \rho_{\mathrm{in}} \le 1$):
$$
\|\partial_x dV_{\mathrm{new}}\|_{H^{s-2}} \le C_3 \bar\delta \big(\|dV\|_{H^{s-1}} + \|\partial_x dV\|_{H^{s-2}} + \|dR\|_{H^{s-1}} + |dc|\big) + C_3 dp,
$$
$$
\|dR_{\mathrm{new}}\|_{H^{s-1}} + |dc_{\mathrm{new}}| \le C_3 \big(\|dV\|_{H^{s-1}} + \bar\delta(\|dR\|_{H^{s-1}} + |dc|) + dp\big).
$$
Let $C_4$ (depending only on $(s, \kappa)$) be the analogous constant from Step 4 below, and set $C_* := \max(C_1, C_2, C_3, C_4, 1)$. Now choose the remaining constants in strict order:
1. $M_2 := 4 C_* + 1$ and $\lambda_R := (100 C_* + 1)^{-1}$;
2. $r_V \in (0, r_0/4)$ so that $C_* r_V \le \min(\frac{1}{200}, \frac{1}{3} r_J, \frac{1}{2} r_c)$;
3. $\rho_{\mathrm{in}} \in (0, \min(r_V, r_0/4))$ so that $C_* \rho_{\mathrm{in}} \le \min(\frac{1}{200}, \frac{1}{3} r_J, \frac{1}{2} r_c, \frac{3}{20} r_V)$ (and also small enough for Step 3 below);
4. $\delta_{\mathrm{in}} \in (0, \rho_{\mathrm{in}}/4]$ so that $(M_R + 2)\delta_{\mathrm{in}} < r_0/4$, $M_2 C_* \delta_{\mathrm{in}} \le \frac{1}{100}$, and $(C_* + M_2 C_* + \lambda_R C_*)\delta_{\mathrm{in}} \le \frac{1}{2} \lambda_R$.

Then $\frac{21}{25} + C_*(r_V + \rho_{\mathrm{in}}) \le \frac{17}{20}$, so (5.18) gives $\|V_{\mathrm{new}} - U_0\|_{H^s} \le \frac{17}{20} r_V + \frac{3}{20} r_V = r_V$, and $\Phi_{\mathrm{in}}(\cdot; p)$ maps $\mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ into itself. Defining $\|(dV, dR, dc)\|_W := \|dV\|_{H^{s-1}} + M_2 \|\partial_x dV\|_{H^{s-2}} + \lambda_R(\|dR\|_{H^{s-1}} + |dc|)$, the coefficients of $\|dV\|_{H^{s-1}}$, $M_2 \|\partial_x dV\|_{H^{s-2}}$, and $\lambda_R(\|dR\|_{H^{s-1}} + |dc|)$ are bounded respectively by $\frac{17}{20} + \frac{1}{100} + \frac{1}{100} = \frac{87}{100} \le \frac{9}{10}$, $\frac{1}{4} + \frac{1}{100} \le \frac{1}{2} \le \frac{9}{10}$, and $\frac{1}{2} \le \frac{9}{10}$, yielding
$$
\|(dV_{\mathrm{new}}, dR_{\mathrm{new}}, dc_{\mathrm{new}})\|_W \le \frac{9}{10} \|(dV, dR, dc)\|_W + C_\kappa dp.
$$
The set $\mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ is nonempty (it contains $(U_0 + \bar{V} - \bar{V}_0, 0, c_{0, *})$ since $|\bar{V} - \bar{V}_0| \le \rho_{\mathrm{in}} \le r_V$) and complete under $\|\cdot\|_W$ (equivalent to the $H^{s-1} \times H^{s-1} \times \mathbb{R}$ norm): strong convergence in $H^{s-1}$ preserves parity, $\Lambda^\diamond$-periodicity, and $\langle V \rangle_{\Omega^0} = \bar{V}$, while Hilbert-space weak compactness and weak lower semicontinuity preserve the $H^s$ bounds on $V - U_0, \hat{R}$ and the $H^{s-1}$ bound on $\partial_x V$. Taking $p_1 = p_2 = p$, Banach's fixed-point theorem yields a unique fixed point $\mathcal{S}_{\mathrm{in}}(p) \in \mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$. Subtracting $\frac{17}{20}\|V - U_0\|_{H^s}$ in (5.18) gives $\|V - U_0\|_{H^s} \le \frac{20}{3} C_1 \rho(p)$, and Lipschitz continuity of $(\underline{\mathbf{m}}, \mathbf{m}_p)$ on $\mathcal{U}_s$ gives (5.14). Evaluating the weighted inequality at two fixed points yields $\|(dV, dR, dc)\|_W \le 10 C_\kappa dp$, whence (5.15) follows by Lipschitz continuity on $\mathcal{U}_{s-1}$.

*Step 3 (The case $\delta = a_0 = 0$).* For each $m \in \{s - 2, s - 1, s\}$, define on a small open neighborhood of $(0, \eta_0, \bar{V}_0)$ in $H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0} \times H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) \times \mathbb{R}$ the $C^\infty$ map
$$
\Psi_m(v; \tilde\eta, \bar{V}) := v - \Big( \mathcal{N}\!\big(\langle |\mathcal{G}((U_0 + \bar{V} - \bar{V}_0 + v)^{-2} I, \mathbf{F}_{\mathrm{bc}}[\tilde\eta])|^2 \rangle_x, \bar{V}\big) - U_0 - (\bar{V} - \bar{V}_0) \Big)
$$
into $H^m_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$. Then $\Psi_m(0; \eta_0, \bar{V}_0) = 0$ and $D_v \Psi_m(0; \eta_0, \bar{V}_0) = I - \mathcal{L}_V$, which is a bounded isomorphism by Lemma 5.1(3). By the Banach-space implicit function theorem, there exist $r_V' \in (0, r_V]$ and $\rho_0' > 0$ such that for all $m \in \{s - 2, s - 1, s\}$ and all $(\tilde\eta, \bar{V})$ with $\|\tilde\eta - \eta_0\|_{H^{m+1}} \le \rho_0'$ and $|\bar{V} - \bar{V}_0| \le \rho_0'$, $\Psi_m(\cdot; \tilde\eta, \bar{V}) = 0$ has a unique solution $v = v^0(\tilde\eta, \bar{V})$ with $\|v\|_{H^m} < r_V'$, and $(\tilde\eta, \bar{V}) \mapsto V^0(\tilde\eta, \bar{V}) := U_0 + \bar{V} - \bar{V}_0 + v^0(\tilde\eta, \bar{V})$ is $C^2$ with bounded first and second derivatives (shrinking $\rho_0'$ so $\|(D_v \Psi_m)^{-1}\|$ is uniformly bounded and using the boundedness of $D\Psi_m, D^2\Psi_m$). In item 3 of Step 2 we also require $\rho_{\mathrm{in}} \le \rho_0'$ and $(\frac{20}{3} C_1 + 1 + \|U_0\|_{H^s}/\bar{V}_0) \rho_{\mathrm{in}} < r_V'$. For $(\tilde\eta, 0, \bar{V}, 0) \in \mathcal{P}_{\mathrm{in}}$, the fixed point $V$ of $\mathcal{S}_{\mathrm{in}}$ has $\partial_x V = 0$ and $\|V - U_0 - (\bar{V} - \bar{V}_0)\|_{H^m} \le (\frac{20}{3} C_1 + 1)\rho_{\mathrm{in}} < r_V'$, so $V = V^0(\tilde\eta, \bar{V})$ by uniqueness (and $\mathbf{m}_p = \mathbf{m}^0$). Since $\mathbf{m}^0 = \nabla \psi^0$ with $\psi^0 \in H^{m+1}(\Omega^0)$, $\langle m_1^0|_{z=0} \rangle_{\mathbb{T}^2} = 0$. Differentiating $\Psi_m(v^0; \tilde\eta, \bar{V}_0) = 0$ at $\eta_0$ gives $(I - \mathcal{L}_V) D_{\tilde\eta} V^0(\eta_0, \bar{V}_0)[\dot\eta] = \mathcal{L}_{\mathrm{norm}}(\langle 2 \nabla \chi_{20} \cdot \mathcal{K}_\eta(\dot\eta) \rangle_x)$, i.e., $D_{\tilde\eta} V^0(\eta_0, \bar{V}_0) = \mathcal{V}_\eta$, and hence $D_{\tilde\eta} \mathbf{m}^0(\eta_0, \bar{V}_0) = \mathcal{K}_\eta + \mathcal{K}_V \circ \mathcal{V}_\eta$. Finally, with $\lambda := \bar{V}/\bar{V}_0$, we have $U_{\bar{V}}^{-2} \nabla \chi_{20, \bar{V}} = U_0^{-2} \nabla \chi_{20}$, $\langle |\nabla \chi_{20, \bar{V}}|^2 \rangle_x = \lambda^4 E_0$, $\mathcal{N}(\lambda^4 E_0, \bar{V}) = \lambda U_0 = U_{\bar{V}}$, and $\|U_{\bar{V}} - U_0 - (\bar{V} - \bar{V}_0)\|_{H^m} \le (\|U_0\|_{H^s}/\bar{V}_0 + 1)|\bar{V} - \bar{V}_0| < r_V'$, yielding (5.16).

*Step 4 ($H^{s-2}$ mixed-difference bound).* Put $\mu := |\delta| + |a_0|$, $d\eta := \|\tilde\eta_1 - \tilde\eta_2\|_{H^s(\mathbb{T}^2)}$, $\mathbf{z}_i := (V_i, \delta \hat{R}_i, \delta c_{0, i}, \tilde\eta_i, a_0, \delta)$, and $\mathbf{z}_i^0 := (V_i^0, 0, 0, \tilde\eta_i, 0, 0)$ in $\mathcal{U}_{s-2}$, and write $\Delta_{12} X := (X_1 - X_2) - (X_1^0 - X_2^0)$. By (5.15), $\|\mathbf{z}_i - \mathbf{z}_i^0\|_{\mathcal{X}_{s-1}} \le C_\kappa \mu$, $\|\mathbf{z}_1 - \mathbf{z}_2\|_{\mathcal{X}_{s-1}} + \|\mathbf{z}_1^0 - \mathbf{z}_2^0\|_{\mathcal{X}_{s-1}} \le C_\kappa d\eta$, and $\|\hat{R}_1 - \hat{R}_2\|_{H^{s-1}} + |c_{0, 1} - c_{0, 2}| \le C_\kappa d\eta$. Hence $\|h_1(\mathbf{z}_1^0) - h_1(\mathbf{z}_2^0)\|_{H^{s-1}} \le C_\kappa d\eta$, $\|\mathbf{v}_1 - \mathbf{v}_2\|_{H^{s-2}} = |\delta| \|\tilde{\mathbf{v}}_1 - \tilde{\mathbf{v}}_2\|_{H^{s-2}} \le C_\kappa |\delta| d\eta$, and $\Delta_{12} \mathbf{z} = (\Delta_{12} V, \delta(\hat{R}_1 - \hat{R}_2), \delta(c_{0, 1} - c_{0, 2}), 0, 0, 0)$. Applying (4.5) to $h_1$ on $\mathcal{U}_{s-2}$ (with base point $\mathbf{z}_*$, noting $\|\mathbf{z}_i - \mathbf{z}_*\|_{\mathcal{X}_{s-2}} \le r_V + (M_R + 3)\rho_{\mathrm{in}}$) gives
$$
\|\Delta_{12} h_1 - 2 \nabla \chi_{20} \cdot \mathcal{K}_V(\Delta_{12} V)\|_{H^{s-2}}
\le C_4'(r_V + \rho_{\mathrm{in}}) \|\Delta_{12} V\|_{H^{s-2}} + C_\kappa \mu \, d\eta,
$$
where $C_4'$ depends only on $(s, \kappa)$ (via $\mathcal{U}_{s-2}$, not on $r_V, \rho_{\mathrm{in}}, \delta_{\mathrm{in}}$). Decompose
$$
\Delta_{12} \mathcal{J}
= \frac{1}{L_x} I_{\mathbf{v}_1}[\Delta_{12} h_1]
+ \left( \frac{1}{L_x} I_{\mathbf{v}_1}[h_1(\mathbf{z}_1^0) - h_1(\mathbf{z}_2^0)] - \langle h_1(\mathbf{z}_1^0) - h_1(\mathbf{z}_2^0) \rangle_x \right)
+ \frac{1}{L_x}\big(I_{\mathbf{v}_1}[h_1(\mathbf{z}_2)] - I_{\mathbf{v}_2}[h_1(\mathbf{z}_2)]\big).
$$
By (4.9) at $m = s - 2 \ge 4$, the second and third terms are bounded in $H^{s-2}$ by $C_\kappa \|\mathbf{v}_1\|_{H^{s-2}} \|h_1(\mathbf{z}_1^0) - h_1(\mathbf{z}_2^0)\|_{H^{s-1}} + C_\kappa \|\mathbf{v}_1 - \mathbf{v}_2\|_{H^{s-2}} \|h_1(\mathbf{z}_2)\|_{H^{s-1}} \le C_\kappa |\delta| d\eta$. Likewise, $\|\mathcal{J}_i - \mathcal{J}_i^0\|_{H^{s-2}} \le C_\kappa \mu$, $\|\mathcal{J}_1^0 - \mathcal{J}_2^0\|_{H^{s-2}} \le C_\kappa d\eta$, and $\|\mathcal{J}_i - E_0\|_{H^{s-2}} \le C_1(r_V + \rho_{\mathrm{in}})$. Since $\partial_x V_i^0 = 0$ and $\partial_x V_i = -\mathbf{v}_i \cdot \nabla_\perp V_i$, we have $\partial_x \Delta_{12} V = -\mathbf{v}_1 \cdot \nabla_\perp(V_1 - V_2) - (\mathbf{v}_1 - \mathbf{v}_2) \cdot \nabla_\perp V_2$, so in the Banach algebra $H^{s-3}$ ($s - 3 \ge 3$), $\|\partial_x \Delta_{12} V\|_{H^{s-3}} \le C_\kappa |\delta| d\eta$. Also $\langle \Delta_{12} V \rangle_{\Omega^0} = 0$. Applying (4.5) to $\mathcal{N}(\cdot, \bar{V})$ on $\mathcal{W}_{s-2}$ (with base point $E_0$ and $D_{\mathcal{J}} \mathcal{N}(E_0, \bar{V}) = (\bar{V}/\bar{V}_0)\mathcal{L}_{\mathrm{norm}}$) together with (5.6) at $m = s - 2$ gives
$$
\|\Delta_{12} V\|_{H^{s-2}} \le \left(\frac{21}{25} + C_4(r_V + \rho_{\mathrm{in}})\right) \|\Delta_{12} V\|_{H^{s-2}} + C_\kappa \mu \, d\eta,
$$
where $C_4$ depends only on $(s, \kappa)$ (via $M_R, r_0, r_J, C_1$). Since $C_4(r_V + \rho_{\mathrm{in}}) \le \frac{1}{100}$, subtracting $\frac{17}{20}\|\Delta_{12} V\|_{H^{s-2}}$ gives $\|\Delta_{12} V\|_{H^{s-2}} \le C_\kappa \mu \, d\eta$. Applying (4.5) to $\mathbf{m}_p, \underline{\mathbf{m}}, \nabla \psi$ on $\mathcal{U}_{s-2}$ then yields (5.17).

*Step 5 (Symmetries).* Since $\mathcal{S}$ commutes with $\nabla$, preserves averages and $H^m$ norms, and fixes $U_0, \eta_0$, it commutes with $\mathcal{B}$ and satisfies $\mathcal{G}(\mathcal{S} A, \mathcal{S} \mathbf{F}) = \mathcal{S} \mathcal{G}(A, \mathbf{F})$ by uniqueness. By ODE uniqueness, $\Phi_{\mathcal{S}\mathbf{v}}(t; x, y, z) = \Phi_{\mathbf{v}}(t; x, y + L_y/2, z) - (L_y/2, 0)$, so $I_{\mathcal{S}\mathbf{v}}[\mathcal{S} f] = \mathcal{S} I_{\mathbf{v}}[f]$ and $F_{\mathrm{per}, \mathcal{S}\mathbf{v}}[\mathcal{S} f] = \mathcal{S} F_{\mathrm{per}, \mathbf{v}}[f]$. Thus $(\mathcal{S} V, \mathcal{S} \hat{R}, c_0) \in \mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ is a fixed point of $\Phi_{\mathrm{in}}(\cdot; \mathcal{S}\tilde\eta, a_0, \bar{V}, \delta)$, giving equivariance by uniqueness.

If $\partial_y \tilde\eta = 0$, the closed subset $\mathcal{B}_{\mathrm{in}, \mathrm{2D}} := \{ (V, \hat{R}, c_0) \in \mathcal{B}_{\mathrm{in}}(\bar{V}, \delta) : \partial_y V = \partial_y \hat{R} = 0 \}$ is nonempty (containing $(U_0 + \bar{V} - \bar{V}_0, 0, c_{0, *})$) and mapped into itself by $\Phi_{\mathrm{in}}(\cdot; p)$: for any element of $\mathcal{B}_{\mathrm{in}, \mathrm{2D}}$, we have $g_1 = g_3 = 0$ and $\partial_y g_2 = 0$, so $\mathbf{b} = (-\partial_z A_2, 0, \partial_x A_2)^\top$ is $y$-independent; $G_{23} = G_{32} = 0$ and $\partial_y A = 0$, so every $y$-translation leaves the weak Neumann problem (5.12) invariant, forcing $\partial_y \psi = 0$ by uniqueness in $H^1(\Omega^0)$; hence $\underline{m}_2 = m_{p, 2} = v_y = 0$ and $\partial_y(v_z, h_1, h_2) = 0$, so $\Phi(t; x, y, z) = (y, Z(t; x, z))$ and $V_{\mathrm{new}}, \hat{R}_{\mathrm{new}}$ are independent of $y$. Applying Banach's fixed-point theorem on $\mathcal{B}_{\mathrm{in}, \mathrm{2D}}$ and uniqueness in $\mathcal{B}_{\mathrm{in}}(\bar{V}, \delta)$ proves the claim. $\square$

---

## 6. Outer Lyapunov–Schmidt Reduction

Fix $\kappa \in (0, \kappa_2^*(s))$ and recall the constants $\rho_{\mathrm{in}}, \delta_{\mathrm{in}}$ from Proposition 5.3. For $\tilde\eta_\perp \in H^{s+1}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ and $\varepsilon, a_0, \delta \in \mathbb{R}$, set $\tilde\eta := \eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp$ (so $\langle \tilde\eta \rangle_{\mathbb{T}^2} = 0$) and $\eta := a_0 + \delta \tilde\eta$. For $m \ge 3$ and $w \in H^m_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$ with $\|w\|_{H^m(\mathbb{T}^2)} < (2 K_{m, \kappa})^{-1}$, define $\phi_{\mathcal{H}}(w) := -\frac{1}{2} \int_0^1 (1 + t w)^{-3/2}\,dt = \sum_{n=1}^\infty \binom{-1/2}{n} w^{n-1}$, which is $C^\infty$ with bounded derivatives by Lemma 4.1(4) and satisfies $(1 + w)^{-1/2} - 1 = w \phi_{\mathcal{H}}(w)$. Since $\nabla' \eta = \delta \nabla' \tilde\eta$, we have $\mathcal{H}(\eta) = \delta \Delta' \tilde\eta + \delta^3 \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)$, where
$$
\mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta) := \nabla' \cdot \Big( |\nabla' \tilde\eta|^2 \phi_{\mathcal{H}}\big(\delta^2 |\nabla' \tilde\eta|^2\big) \nabla' \tilde\eta \Big) \in H^{m-1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) \tag{6.1}
$$
whenever $\tilde\eta \in H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$ and $\delta^2 \||\nabla' \tilde\eta|^2\|_{H^m(\mathbb{T}^2)} < (2 K_{m, \kappa})^{-1}$ (note $\langle \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta) \rangle_{\mathbb{T}^2} = 0$).

For $(\tilde\eta, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$ with $\delta$ small enough that (6.1) is defined for $m \in \{s - 2, s - 1, s\}$, let $(V, \hat{R}, c_0) = \mathcal{S}_{\mathrm{in}}(\tilde\eta, a_0, \bar{V}, \delta)$ with associated $\mathbf{m}_p$, and define the rescaled dynamic-boundary operator
$$
\mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta)
:= g \tilde\eta - T \Delta' \tilde\eta - T \delta^2 \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)
+ m_{p, 1}\big|_{z=0} + \frac{\delta}{2} \left.\frac{|\mathbf{m}_p|^2}{V^2}\right|_{z=0} \in H^{s-1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2), \tag{6.2}
$$
together with its $\delta = a_0 = 0$ counterpart $\mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta, \bar{V}) := g \tilde\eta - T \Delta' \tilde\eta + m_1^0(\tilde\eta, \bar{V})|_{z=0}$. The left-hand side of (S7) equals $g a_0 + \delta \mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta)$. By (4.3), for $\delta \neq 0$, condition (S7) holds if and only if
$$
g a_0 + \delta \langle \mathcal{G}_{\mathrm{dyn}} \rangle_{\mathbb{T}^2} = Q, \qquad
\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}} = 0, \qquad
2 \langle \mathcal{G}_{\mathrm{dyn}}\, \eta_0 \rangle_{\mathbb{T}^2} = 0, \qquad
4 \langle \mathcal{G}_{\mathrm{dyn}}\, \eta_1 \rangle_{\mathbb{T}^2} = 0. \tag{6.3}
$$

**Proposition 6.1 (Outer fixed point).**
*For every $\kappa \in (0, \kappa_2^*(s))$, there exist constants $r_\eta, r_a, \rho_{\mathrm{out}}, \delta_{\mathrm{out}} > 0$ (depending only on $s$ and $\kappa$, with $\delta_{\mathrm{out}} \le \delta_{\mathrm{in}}$) such that on $\mathcal{P}_{\mathrm{out}} := \{ (\bar{V}, \delta, \varepsilon) \in \mathbb{R}^3 : |\bar{V} - \bar{V}_0| \le \rho_{\mathrm{out}},\; |\delta| \le \delta_{\mathrm{out}},\; |\varepsilon| \le \rho_{\mathrm{out}} \}$, setting $\mathcal{B}_{\mathrm{out}} := \{ (\tilde\eta_\perp, a_0) \in H^{s+1}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2) \times \mathbb{R} : \|\tilde\eta_\perp\|_{H^{s+1}(\mathbb{T}^2)} \le r_\eta,\; |a_0| \le r_a \}$:*
1. *(Fixed $Q = 0$.) For every $q = (\bar{V}, \delta, \varepsilon) \in \mathcal{P}_{\mathrm{out}}$, every $(\tilde\eta_\perp, a_0) \in \mathcal{B}_{\mathrm{out}}$ satisfies $(\eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$, and there is a unique pair $(\tilde\eta_\perp, a_0) = (\tilde\eta_\perp(q), a_0(q)) \in \mathcal{B}_{\mathrm{out}}$ solving $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}} = 0$ and $g a_0 + \delta \langle \mathcal{G}_{\mathrm{dyn}} \rangle_{\mathbb{T}^2} = 0$. It satisfies*
   $$
   |a_0| \le C_\kappa \delta^2, \qquad
   \|\tilde\eta_\perp\|_{H^{s+1}(\mathbb{T}^2)} \le C_\kappa \big(\varepsilon^2 + |\varepsilon||\bar{V} - \bar{V}_0| + |\delta|^{1/2}\big), \tag{6.4}
   $$
   $$
   \|\tilde\eta_\perp\|_{H^s(\mathbb{T}^2)} \le C_\kappa \big(\varepsilon^2 + |\varepsilon||\bar{V} - \bar{V}_0| + |\delta|\big), \tag{6.5}
   $$
   *and, for all $q_1, q_2 \in \mathcal{P}_{\mathrm{out}}$,*
   $$
   \|\tilde\eta_\perp(q_1) - \tilde\eta_\perp(q_2)\|_{H^s(\mathbb{T}^2)} + |a_0(q_1) - a_0(q_2)|
   \le C_\kappa \big(|\bar{V}_1 - \bar{V}_2| + |\delta_1 - \delta_2| + |\varepsilon_1 - \varepsilon_2|\big). \tag{6.6}
   $$
   *In particular, $\tilde\eta_\perp(\bar{V}, 0, 0) = 0$ and $a_0(\bar{V}, 0, \varepsilon) = 0$.*
2. *(Symmetries.) For all $(\bar{V}, \delta, \varepsilon) \in \mathcal{P}_{\mathrm{out}}$, $\tilde\eta_\perp(\bar{V}, \delta, -\varepsilon) = \mathcal{S} \tilde\eta_\perp(\bar{V}, \delta, \varepsilon)$ and $a_0(\bar{V}, \delta, -\varepsilon) = a_0(\bar{V}, \delta, \varepsilon)$. At $\varepsilon = 0$, $\partial_y \tilde\eta_\perp(\bar{V}, \delta, 0) = 0$.*
3. *(Zero-mean-elevation variant, $a_0 \equiv 0$.) Fixing $a_0 = 0$ instead, for every $q \in \mathcal{P}_{\mathrm{out}}$ there is a unique $\tilde\eta_\perp^{\mathrm{zm}}(q) \in H^{s+1}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ with $\|\tilde\eta_\perp^{\mathrm{zm}}(q)\|_{H^{s+1}(\mathbb{T}^2)} \le r_\eta$ solving $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}(\eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp^{\mathrm{zm}}, 0, \bar{V}, \delta) = 0$. It satisfies (6.4)–(6.6) (with $a_0 \equiv 0$) and the symmetries in (2), and $Q(q) := \delta \langle \mathcal{G}_{\mathrm{dyn}} \rangle_{\mathbb{T}^2}$ satisfies $|Q(q)| \le C_\kappa \delta^2$.*

*Proof.*
First fix $\delta_1 \in (0, \delta_{\mathrm{in}}]$ so that for every $m \in \{s - 2, s - 1, s\}$, whenever $\tilde\eta \in H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$ satisfies $\|\tilde\eta - \eta_0\|_{H^{m+1}(\mathbb{T}^2)} \le \rho_{\mathrm{in}}$ and $|\delta| \le \delta_1$, we have $\delta^2 \||\nabla' \tilde\eta|^2\|_{H^m(\mathbb{T}^2)} \le 2 K_{m, \kappa} \delta^2 \|\tilde\eta\|_{H^{m+1}(\mathbb{T}^2)}^2 < (2 K_{m, \kappa})^{-1}$ (taking $2 K_{m, \kappa} \delta_1^2 (\|\eta_0\|_{H^{m+1}(\mathbb{T}^2)} + \rho_{\mathrm{in}})^2 < (2 K_{m, \kappa})^{-1}$); then $(\tilde\eta, \delta) \mapsto \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)$ is bounded and Lipschitz from $\{ \tilde\eta \in H^{m+1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2) : \|\tilde\eta - \eta_0\|_{H^{m+1}} \le \rho_{\mathrm{in}} \} \times [-\delta_1, \delta_1]$ to $H^{m-1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$.

By Proposition 5.3(2) and (4.4), for each $m \in \{s - 2, s - 1, s\}$, $\mathcal{G}_{\mathrm{dyn}}^0 : \mathcal{Q}_m \to H^{m-1}_{\diamond, \mathrm{ee}}(\mathbb{T}^2)$ is $C^2$ with bounded first and second derivatives, and $D_{\tilde\eta}(\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0)(\eta_0, \bar{V}_0)|_{H^{m+1}_{\diamond, \mathrm{ee}, \perp}} = \mathcal{L}_{\mathrm{full}}$. By (5.16), $\mathcal{G}_{\mathrm{dyn}}^0(\eta_0, \bar{V}) = (1 - (\bar{V}/\bar{V}_0)^2) N_0(\mathbf{k}^{(0)}) \eta_0$, so $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\eta_0, \bar{V}) = 0$ for all $|\bar{V} - \bar{V}_0| \le \rho_{\mathrm{in}}$. By Lemma 5.2(3), $D_{\tilde\eta}(\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0)(\eta_0, \bar{V}_0)[\eta_1] = 0$. Setting $\mathcal{R}_0(\tilde\eta_\perp; \bar{V}, \varepsilon) := \mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp, \bar{V}) - \mathcal{L}_{\mathrm{full}}(\tilde\eta_\perp)$, the boundedness of $D^2 \mathcal{G}_{\mathrm{dyn}}^0$ on $\mathcal{Q}_m$ yields, for $m \in \{s - 2, s - 1, s\}$,
$$
\|\mathcal{R}_0(0; \bar{V}, \varepsilon)\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa |\varepsilon|\big(|\varepsilon| + |\bar{V} - \bar{V}_0|\big), \tag{6.7}
$$
$$
\|\mathcal{R}_0(\tilde\eta_{\perp, 1}; \bar{V}, \varepsilon) - \mathcal{R}_0(\tilde\eta_{\perp, 2}; \bar{V}, \varepsilon)\|_{H^{m-1}(\mathbb{T}^2)}
\le C_\kappa \Big(\max_{i=1, 2} \|\tilde\eta_{\perp, i}\|_{H^{m+1}(\mathbb{T}^2)} + |\varepsilon| + |\bar{V} - \bar{V}_0|\Big)
\|\tilde\eta_{\perp, 1} - \tilde\eta_{\perp, 2}\|_{H^{m+1}(\mathbb{T}^2)}. \tag{6.8}
$$

Write $\mathcal{D}(\tilde\eta, a_0, \bar{V}, \delta) := \mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta) - \mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta, \bar{V}) = (m_{p, 1} - m_1^0(\tilde\eta, \bar{V}))|_{z=0} + \frac{\delta}{2}(|\mathbf{m}_p|^2 / V^2)|_{z=0} - T \delta^2 \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)$. Since $\langle \tilde\eta \rangle_{\mathbb{T}^2} = \langle \Delta' \tilde\eta \rangle_{\mathbb{T}^2} = \langle \mathcal{R}_{\mathcal{H}} \rangle_{\mathbb{T}^2} = \langle m_1^0|_{z=0} \rangle_{\mathbb{T}^2} = 0$, we have $\langle \mathcal{G}_{\mathrm{dyn}} \rangle_{\mathbb{T}^2} = \langle \mathcal{D} \rangle_{\mathbb{T}^2}$. Define $\Phi_{\mathrm{out}}(\tilde\eta_\perp, a_0; q) := (\tilde\eta_{\perp, \mathrm{new}}, a_{0, \mathrm{new}})$ by
$$
\tilde\eta_{\perp, \mathrm{new}} := \tilde\eta_\perp - \mathcal{L}_{\mathrm{full}}^{-1} \mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta)
= -\mathcal{L}_{\mathrm{full}}^{-1}\big(\mathcal{R}_0(\tilde\eta_\perp; \bar{V}, \varepsilon) + \mathbb{P}_\perp \mathcal{D}(\tilde\eta, a_0, \bar{V}, \delta)\big),
$$
$$
a_{0, \mathrm{new}} := -\frac{\delta}{g} \left\langle \big(m_{p, 1} - m_1^0(\tilde\eta, \bar{V})\big)\big|_{z=0} + \frac{\delta}{2} \left.\frac{|\mathbf{m}_p|^2}{V^2}\right|_{z=0} \right\rangle_{\mathbb{T}^2}.
$$
By Lemma 5.2(3), fixed points of $\Phi_{\mathrm{out}}(\cdot; q)$ are precisely solutions of the first two equations of (6.3) with $Q = 0$.

Assume $(\tilde\eta, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$ and $|\delta| \le \delta_1$ (note $\delta_1 \le \rho_{\mathrm{in}}/4 \le 1$). By (5.14) and (5.15), $\|m_{p, 1} - m_1^0\|_{H^s} \le C_\kappa$ and $\|m_{p, 1} - m_1^0\|_{H^{s-1}} \le C_\kappa(|\delta| + |a_0|)$. Applying the trace interpolation (4.4) at $m = s$ gives $\|(m_{p, 1} - m_1^0)|_{z=0}\|_{H^{s-1}(\mathbb{T}^2)} \le \sqrt{3}\, \|m_{p, 1} - m_1^0\|_{H^{s-1}}^{1/2} \|m_{p, 1} - m_1^0\|_{H^s}^{1/2} \le C_\kappa (|\delta|^{1/2} + |a_0|^{1/2})$, while (4.4) at $m = s - 1$ gives $\|(m_{p, 1} - m_1^0)|_{z=0}\|_{H^{s-2}(\mathbb{T}^2)} \le C_\kappa (|\delta| + |a_0|)$. Since $\|(|\mathbf{m}_p|^2 / V^2)|_{z=0}\|_{H^{s-1}(\mathbb{T}^2)} + \|\mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa$ and $g \ge \frac{33}{100}$, Lemma 5.2(3) and (6.7)–(6.8) give, for a constant $C_{\mathrm{o}} \ge 1$ depending only on $(s, \kappa)$ (independent of $r_\eta, r_a, \rho_{\mathrm{out}}, \delta_{\mathrm{out}}$),
$$
\|\tilde\eta_{\perp, \mathrm{new}}\|_{H^{s+1}(\mathbb{T}^2)}
\le C_{\mathrm{o}}\big(\|\tilde\eta_\perp\|_{H^{s+1}} + |\varepsilon| + |\bar{V} - \bar{V}_0|\big) \|\tilde\eta_\perp\|_{H^{s+1}}
+ C_{\mathrm{o}}\big(\varepsilon^2 + |\varepsilon||\bar{V} - \bar{V}_0| + |\delta|^{1/2} + |a_0|^{1/2}\big),
$$
$$
\|\tilde\eta_{\perp, \mathrm{new}}\|_{H^s(\mathbb{T}^2)}
\le C_{\mathrm{o}}\big(\|\tilde\eta_\perp\|_{H^s} + |\varepsilon| + |\bar{V} - \bar{V}_0|\big) \|\tilde\eta_\perp\|_{H^s}
+ C_{\mathrm{o}}\big(\varepsilon^2 + |\varepsilon||\bar{V} - \bar{V}_0| + |\delta| + |a_0|\big),
$$
and $|a_{0, \mathrm{new}}| \le C_{\mathrm{o}} |\delta| (|\delta| + |a_0|)$.

For two pairs $(\tilde\eta_{\perp, i}, a_{0, i}) \in \mathcal{B}_{\mathrm{out}}$ ($i = 1, 2$) at the same $q \in \mathcal{P}_{\mathrm{out}}$, put $d\eta := \|\tilde\eta_{\perp, 1} - \tilde\eta_{\perp, 2}\|_{H^s(\mathbb{T}^2)}$ and $da := |a_{0, 1} - a_{0, 2}|$. Set $f := \big(m_{p, 1}(\tilde\eta_1, a_{0, 1}) - m_1^0(\tilde\eta_1, \bar{V})\big) - \big(m_{p, 1}(\tilde\eta_2, a_{0, 1}) - m_1^0(\tilde\eta_2, \bar{V})\big)$. By (5.15), $\|f\|_{H^{s-1}} \le C_\kappa d\eta$; by (5.17), $\|f\|_{H^{s-2}} \le C_\kappa (|\delta| + |a_{0, 1}|) d\eta$. Applying (4.4) at $m = s - 1$ gives $\|f|_{z=0}\|_{H^{s-2}(\mathbb{T}^2)} \le \sqrt{3}\, \|f\|_{H^{s-2}}^{1/2} \|f\|_{H^{s-1}}^{1/2} \le C_\kappa (|\delta|^{1/2} + r_a^{1/2}) d\eta$. Moreover, (5.15) and (4.4) give $\|(m_{p, 1}(\tilde\eta_2, a_{0, 1}) - m_{p, 1}(\tilde\eta_2, a_{0, 2}))|_{z=0}\|_{H^{s-2}(\mathbb{T}^2)} \le C_\kappa da$, and the differences of $\frac{\delta}{2}(|\mathbf{m}_p|^2 / V^2)|_{z=0}$ and $T \delta^2 \mathcal{R}_{\mathcal{H}}$ in $H^{s-2}(\mathbb{T}^2)$ are bounded by $C_\kappa |\delta| (d\eta + da)$ (using (5.15) and the Banach algebra $H^{s-1}$). Enlarging $C_{\mathrm{o}}$ (still depending only on $(s, \kappa)$) and using (6.8) at $m = s - 1$ and Lemma 5.2(3) at $\ell = s - 2$, we obtain
$$
\|\tilde\eta_{\perp, 1, \mathrm{new}} - \tilde\eta_{\perp, 2, \mathrm{new}}\|_{H^s(\mathbb{T}^2)}
\le C_{\mathrm{o}}\big(r_\eta + |\varepsilon| + |\bar{V} - \bar{V}_0| + |\delta|^{1/2} + r_a^{1/2}\big) d\eta + C_{\mathrm{o}} da,
$$
$$
|a_{0, 1, \mathrm{new}} - a_{0, 2, \mathrm{new}}| \le C_{\mathrm{o}} |\delta| (d\eta + da).
$$

Choose constants in strict order: (i) $M_a := 4 C_{\mathrm{o}} + 1$; (ii) $r_\eta \in (0, \rho_{\mathrm{in}}/4]$ with $C_{\mathrm{o}} r_\eta \le \frac{1}{8}$; (iii) $r_a \in (0, \rho_{\mathrm{in}}/4]$ with $C_{\mathrm{o}} r_a^{1/2} \le \min(\frac{1}{8}, \frac{1}{4} r_\eta)$; (iv) $\rho_{\mathrm{out}} > 0$ with $\rho_{\mathrm{out}}(1 + \|\eta_1\|_{H^{s+1}(\mathbb{T}^2)}) \le \rho_{\mathrm{in}}/4$, $2 C_{\mathrm{o}} \rho_{\mathrm{out}} \le \frac{1}{8}$, and $2 C_{\mathrm{o}} \rho_{\mathrm{out}}^2 \le \frac{1}{8} r_\eta$; (v) $\delta_{\mathrm{out}} \in (0, \delta_1]$ with $C_{\mathrm{o}} \delta_{\mathrm{out}}^{1/2} \le \min(\frac{1}{16}, \frac{1}{8} r_\eta)$, $C_{\mathrm{o}} \delta_{\mathrm{out}}(\delta_{\mathrm{out}} + r_a) \le r_a$, and $M_a C_{\mathrm{o}} \delta_{\mathrm{out}} \le \frac{1}{16}$. Then for every $q \in \mathcal{P}_{\mathrm{out}}$ and $(\tilde\eta_\perp, a_0) \in \mathcal{B}_{\mathrm{out}}$, we have $\|\tilde\eta - \eta_0\|_{H^{s+1}} + |a_0| + |\bar{V} - \bar{V}_0| + |\delta| \le \rho_{\mathrm{in}}$ (so $(\tilde\eta, a_0, \bar{V}, \delta) \in \mathcal{P}_{\mathrm{in}}$), $\|\tilde\eta_{\perp, \mathrm{new}}\|_{H^{s+1}} \le (\frac{1}{4} + \frac{1}{8} + \frac{1}{8} + \frac{1}{4}) r_\eta \le r_\eta$, and $|a_{0, \mathrm{new}}| \le r_a$. In the weighted norm $\|(h, a)\|_{\mathrm{out}} := \|h\|_{H^s(\mathbb{T}^2)} + M_a |a|$, the coefficients of $d\eta$ and $M_a da$ are at most $\frac{1}{8} + \frac{1}{8} + \frac{1}{16} + \frac{1}{8} + \frac{1}{16} = \frac{1}{2}$ and $\frac{1}{4} + \frac{1}{16} \le \frac{1}{2}$, so $\Phi_{\mathrm{out}}(\cdot; q)$ is a $\frac{1}{2}$-contraction on $\mathcal{B}_{\mathrm{out}}$. Since $\mathcal{B}_{\mathrm{out}}$ contains $(0, 0)$ and is closed in $H^s(\mathbb{T}^2) \times \mathbb{R}$ by weak lower semicontinuity of the $H^{s+1}(\mathbb{T}^2)$ norm, Banach's fixed-point theorem yields a unique fixed point $(\tilde\eta_\perp(q), a_0(q)) \in \mathcal{B}_{\mathrm{out}}$.

At the fixed point, since $C_{\mathrm{o}} |\delta| \le \frac{1}{16} < \frac{1}{2}$, $|a_0| \le C_{\mathrm{o}} |\delta|(|\delta| + |a_0|)$ gives $|a_0| \le 2 C_{\mathrm{o}} \delta^2$. Inserting this into the $H^{s+1}$ and $H^s$ bounds (where $C_{\mathrm{o}}(r_\eta + 2\rho_{\mathrm{out}}) \le \frac{1}{4}$) gives (6.4) and (6.5). For $q_1, q_2 \in \mathcal{P}_{\mathrm{out}}$, (5.15) and (4.4) (at $m = s - 1$) give $\|\Phi_{\mathrm{out}}(\tilde\eta_\perp(q_2), a_0(q_2); q_1) - \Phi_{\mathrm{out}}(\tilde\eta_\perp(q_2), a_0(q_2); q_2)\|_{\mathrm{out}} \le C_\kappa (|\bar{V}_1 - \bar{V}_2| + |\delta_1 - \delta_2| + |\varepsilon_1 - \varepsilon_2|)$; combining with the $\frac{1}{2}$-contraction at $q_1$ yields (6.6).

For (2), $\mathcal{S}(\eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp) = \eta_0 - \varepsilon \eta_1 + \mathcal{S}\tilde\eta_\perp$, and $\mathcal{S}$ commutes with $\mathbb{P}_\perp$, $\mathcal{L}_{\mathrm{full}}$, $\mathcal{R}_{\mathcal{H}}$, and (by Proposition 5.3(4)) $\mathcal{S}_{\mathrm{in}}$, so $(\mathcal{S}\tilde\eta_\perp(q), a_0(q)) \in \mathcal{B}_{\mathrm{out}}$ solves the fixed-point equation at $(\bar{V}, \delta, -\varepsilon)$; uniqueness gives $\mathcal{S}$-equivariance. At $\varepsilon = 0$, the closed subset $\{ (\tilde\eta_\perp, a_0) \in \mathcal{B}_{\mathrm{out}} : \partial_y \tilde\eta_\perp = 0 \}$ contains $(0, 0)$ and is mapped into itself by $\Phi_{\mathrm{out}}(\cdot; \bar{V}, \delta, 0)$ (by Proposition 5.3(4) and Lemma 5.2(2)), so Banach's fixed-point theorem and uniqueness give $\partial_y \tilde\eta_\perp(\bar{V}, \delta, 0) = 0$.

For (3), restricting to the first component $\tilde\eta_\perp \mapsto \tilde\eta_{\perp, \mathrm{new}}(\tilde\eta_\perp, 0; q)$ on $\{ \|\tilde\eta_\perp\|_{H^{s+1}(\mathbb{T}^2)} \le r_\eta \}$ gives a self-map and a $\frac{1}{2}$-contraction in $H^s(\mathbb{T}^2)$ by the exact same estimates with $a_0 = a_{0, 1} = a_{0, 2} = 0$, and $|Q(q)| = g |a_{0, \mathrm{new}}(\tilde\eta_\perp^{\mathrm{zm}}, 0; q)| \le g C_{\mathrm{o}} \delta^2$. $\square$

---

## 7. Bifurcation Asymptotics and Proof of Theorem 1.1

Throughout this section, let $\kappa \in (0, \kappa_2^*(s))$. For $q = (\bar{V}, \delta, \varepsilon) \in \mathcal{P}_{\mathrm{out}}$, let $(\tilde\eta_\perp, a_0)$ denote either the $Q = 0$ solution of Proposition 6.1(1) or the pair $(\tilde\eta_\perp^{\mathrm{zm}}, 0)$ of Proposition 6.1(3) (the two coincide at $\delta = 0$, and both satisfy (6.4)–(6.6), Proposition 6.1(2), and $|a_0| \le C_\kappa \delta^2$). Set $\tilde\eta := \eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp$, let $(V, \hat{R}, c_0) = \mathcal{S}_{\mathrm{in}}(\tilde\eta, a_0, \bar{V}, \delta)$ with associated fields $(\mathbf{b}, \beta_0, \nabla \psi, \underline{\mathbf{m}}, \mathbf{m}_p, \mathbf{v}, h_1, h_2)$, and define the reduced bifurcation functions
$$
G_0(\bar{V}, \delta, \varepsilon) := 2 \langle \mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta)\, \eta_0 \rangle_{\mathbb{T}^2}, \qquad
G_1(\bar{V}, \delta, \varepsilon) := 4 \langle \mathcal{G}_{\mathrm{dyn}}(\tilde\eta, a_0, \bar{V}, \delta)\, \eta_1 \rangle_{\mathbb{T}^2}. \tag{7.1}
$$
By (5.15), (4.4), and (6.6), $G_0$ and $G_1$ are continuous (in fact Lipschitz) on $\mathcal{P}_{\mathrm{out}}$.

### 7.1. Asymptotic expansion of the reduced fields

**Lemma 7.1 ($\delta = 0$ expansion at order $\varepsilon^2$).**
*Set $v_1 := -\frac{1350}{25559}$ and $e_1 := -\frac{331875}{4191676}$. There exist an absolute constant $C > 0$ (independent of $\kappa$ and $s$) and $\varepsilon_1 = \varepsilon_1(s, \kappa) \in (0, \min(\rho_{\mathrm{out}}, 1)]$ such that for all $\varepsilon \in [0, \varepsilon_1]$ and $|\nu| \le 1$, writing $\bar{V} := \bar{V}_0 + \varepsilon^2 \nu$ and denoting by $(V^{(0)}, \mathbf{m}^{(0)}, \tilde\eta_\perp^{(0)})$ the fields at $(\bar{V}, 0, \varepsilon)$, we have*
$$
\|V^{(0)} - U_0\|_{H^s} + \|\tilde\eta_\perp^{(0)}\|_{H^{s+1}(\mathbb{T}^2)} + \|\mathbf{m}^{(0)} - \nabla \chi_{20} - \varepsilon \nabla \chi_{11}\|_{H^s} \le C_\kappa \varepsilon^2, \tag{7.2}
$$
$$
\big\| V^{(0)} - U_0 - \varepsilon^2 \big(\nu + v_1 \cos(2\kappa_2 y)\big) \big\|_{L^2} \le C \kappa \varepsilon^2 + C_\kappa \varepsilon^3. \tag{7.3}
$$

*Proof.*
From (4.1), $\nabla \chi_{11} = (-Q_{11}\cos(\kappa_1 x)\cos(\kappa_2 y),\, r Q_{11}\sin(\kappa_1 x)\sin(\kappa_2 y),\, -\kappa_1^{-1} Q_{11}' \sin(\kappa_1 x)\cos(\kappa_2 y))^\top$. Since $U_0 \in C^\infty([-1, 0])$, $Q_{11} \in C^\infty([-1, 0])$, and averaging $|\nabla \chi_{11}|^2$ over $x$ gives $E_1(y, z) := \langle |\nabla \chi_{11}|^2 \rangle_x = E_{1, 0}(z) + E_{1, c}(z)\cos(2\kappa_2 y) \in H^s_{\diamond, \mathrm{ee}, \mathrm{ind}}$, where
$$
E_{1, 0}(z) := \frac{1}{4}\left((1 + r^2) Q_{11}(z)^2 + \frac{Q_{11}'(z)^2}{\kappa_1^2}\right), \qquad
E_{1, c}(z) := \frac{1}{4}\left((1 - r^2) Q_{11}(z)^2 + \frac{Q_{11}'(z)^2}{\kappa_1^2}\right).
$$
With $\hat{K}_{11}^2 := 1 + r^2 = \frac{41}{25}$, $E_{1, 0}^{\mathrm{sw}} := \frac{1}{4 \hat{K}_{11}^2} = \frac{25}{164}$, and $E_{1, c}^{\mathrm{sw}} := \frac{1 - r^2}{4 \hat{K}_{11}^4} = \frac{225}{6724}$, Proposition 2.4(2) gives $\|E_{1, 0} - E_{1, 0}^{\mathrm{sw}}\|_{C^0([-1, 0])} + \|E_{1, c} - E_{1, c}^{\mathrm{sw}}\|_{C^0([-1, 0])} \le C \kappa^2$.

Define $v_{\mathrm{inh}} := (I - \mathcal{L}_V)^{-1} \mathcal{L}_{\mathrm{norm}}(E_1) \in H^s_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ via Lemma 5.1(3). Because $U_0$ and $\chi_{20}$ are independent of $y$, $\mathcal{L}_V$ preserves both the $y$-independent subspace and $Y_1 = \{ \hat{v}(z)\cos(2\kappa_2 y) : \hat{v} \in L^2(-1, 0) \}$, so $v_{\mathrm{inh}}(y, z) = v_{\mathrm{inh}, 0}(z) + v_{\mathrm{inh}, c}(z)\cos(2\kappa_2 y)$ and $(\mathcal{K}_V(v_{\mathrm{inh}}))_1|_{z=0} = m_{\mathrm{inh}, 0} \eta_0 + m_{\mathrm{inh}, c} e_{2, 2}$ for scalars $m_{\mathrm{inh}, 0}, m_{\mathrm{inh}, c} \in \mathbb{R}$. Set
$$
e_2 := -\frac{m_{\mathrm{inh}, c}}{L_{\mathrm{full}}(2, 2)}, \qquad
V_2 := \nu \frac{U_0}{\bar{V}_0} + v_{\mathrm{inh}} + e_2 \mathcal{V}_\eta(e_{2, 2}) \in H^s_{\diamond, \mathrm{ee}, \mathrm{ind}}.
$$
Note that $\mathcal{K}_V(U_0) = \mathcal{G}_{U_0}(2 U_0^{-2} \nabla \chi_{20}) = 2 \nabla \chi_{20}$, so $\mathcal{L}_V(U_0) = \mathcal{L}_{\mathrm{norm}}(4 E_0) = \frac{4}{3} U_0 - \frac{U_0}{\bar{V}_0}(\frac{4}{3}\bar{V}_0) = 0$ and $\mathbb{P}_\perp((\mathcal{K}_V(U_0))_1|_{z=0}) = 0$. Therefore $\langle V_2 \rangle_{\Omega^0} = \nu$,
$$
V_2 = \nu \frac{U_0}{\bar{V}_0} + \mathcal{L}_{\mathrm{norm}}\!\Big( \big\langle 2 \nabla \chi_{20} \cdot \big(\mathcal{K}_V(V_2) + e_2 \mathcal{K}_\eta(e_{2, 2})\big) \big\rangle_x + E_1 \Big),
$$
and $\mathbb{P}_\perp\big(e_2 (g - T \Delta') e_{2, 2} + (e_2 \mathcal{K}_\eta(e_{2, 2}) + \mathcal{K}_V(V_2))_1|_{z=0}\big) = (e_2 L_{\mathrm{full}}(2, 2) + m_{\mathrm{inh}, c}) e_{2, 2} = 0$.

For the $\kappa$-asymptotics of $V_2$, (5.5) gives $\|\mathcal{L}_{\mathrm{norm}}(E_1) - \frac{2}{3} E_{1, c}^{\mathrm{sw}} \cos(2\kappa_2 y)\|_{L^2} \le C \kappa^2$. Set $\rho_1 := \frac{100}{123} = \frac{16}{3(4 + \hat{M}_1^2)}$, $v_{\mathrm{inh}}^{\mathrm{sw}} := \frac{2}{3} E_{1, c}^{\mathrm{sw}} / (1 - \rho_1)$, and $m_{\mathrm{inh}}^{\mathrm{sw}} := -\frac{50}{41} v_{\mathrm{inh}}^{\mathrm{sw}}$. By (5.10) at $j = 1$, $\|(I - \mathcal{L}_V)(v_{\mathrm{inh}} - v_{\mathrm{inh}}^{\mathrm{sw}} \cos(2\kappa_2 y))\|_{L^2} \le C \kappa$, so Lemma 5.1(3) (at $m = 0$) gives $\|v_{\mathrm{inh}} - v_{\mathrm{inh}}^{\mathrm{sw}} \cos(2\kappa_2 y)\|_{L^2} \le C \kappa$. Applying Lemma 5.1(1) to $v_{\mathrm{inh}, c}(z)\cos(2\kappa_2 y)$ (noting $\frac{8}{4 + \hat{M}_1^2} = \frac{50}{41}$ and $\|e_{2, 2}\|_{L^2(\mathbb{T}^2)} = \frac{1}{2}$) yields $|m_{\mathrm{inh}, c} - m_{\mathrm{inh}}^{\mathrm{sw}}| \le C \kappa$. Since $|L_{\mathrm{full}}(2, 2) + \frac{102236}{55637}| \le C \kappa$ and $|L_{\mathrm{full}}(2, 2)| \ge 1$ by Lemma 5.2(2)–(3), and since $-m_{\mathrm{inh}}^{\mathrm{sw}} / (-\frac{102236}{55637}) = e_1$ and $v_{\mathrm{inh}}^{\mathrm{sw}} + \frac{50}{23} e_1 = v_1$ (verified in `verify.py`, Section 4, where $(v_1, e_1, p_1)$ also solves the equivalent $3 \times 3$ shallow-water system with $p_1 = \frac{19366875}{343717432}$), we obtain $|e_2 - e_1| \le C \kappa$ and, by Lemma 5.2(2) and $\|U_0/\bar{V}_0 - 1\|_{L^2} \le C \kappa^2$,
$$
\|V_2 - (\nu + v_1 \cos(2\kappa_2 y))\|_{L^2} \le C \kappa. \tag{7.4}
$$

Now set $V_{\mathrm{app}} := U_0 + \varepsilon^2 V_2$ and $\tilde\eta_{\mathrm{app}} := \eta_0 + \varepsilon \eta_1 + \varepsilon^2 e_2 e_{2, 2}$. For $\varepsilon \le \varepsilon_1(s, \kappa)$ sufficiently small, $(\tilde\eta_{\mathrm{app}}, \bar{V}) \in \mathcal{Q}_s$, $\varepsilon^2 |e_2| \|e_{2, 2}\|_{H^{s+1}} \le r_\eta$, and $(v_{\mathrm{app}}; \tilde\eta_{\mathrm{app}}, \bar{V})$, where $v_{\mathrm{app}} := V_{\mathrm{app}} - U_0 - \varepsilon^2 \nu \in H^s_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$, lies in the domain of $\Psi_s$ from Step 3 of Proposition 5.3. Using linearity of $\mathcal{G}(V_{\mathrm{app}}^{-2} I, \cdot)$ and Lemma 4.2(5) (expanding separately on $\mathbf{F}_{\mathrm{bc}}[\eta_0]$, $\varepsilon \mathbf{F}_{\mathrm{bc}}[\eta_1]$, and $\varepsilon^2 e_2 \mathbf{F}_{\mathrm{bc}}[e_{2, 2}]$), we obtain for $\mathbf{m}_{\mathrm{app}} := \mathcal{G}(V_{\mathrm{app}}^{-2} I, \mathbf{F}_{\mathrm{bc}}[\tilde\eta_{\mathrm{app}}])$:
$$
\big\| \mathbf{m}_{\mathrm{app}} - \nabla \chi_{20} - \varepsilon \nabla \chi_{11} - \varepsilon^2 \big(\mathcal{K}_V(V_2) + e_2 \mathcal{K}_\eta(e_{2, 2})\big) \big\|_{H^s} \le C_\kappa \varepsilon^3.
$$
Since $\langle \nabla \chi_{20} \cdot \nabla \chi_{11} \rangle_x = 0$, the average $\mathcal{J}_{\mathrm{app}} := \langle |\mathbf{m}_{\mathrm{app}}|^2 \rangle_x$ satisfies $\big\|\mathcal{J}_{\mathrm{app}} - E_0 - \varepsilon^2 \big(\langle 2 \nabla \chi_{20} \cdot (\mathcal{K}_V(V_2) + e_2 \mathcal{K}_\eta(e_{2, 2})) \rangle_x + E_1\big)\big\|_{H^s} \le C_\kappa \varepsilon^3$. Expanding $\mathcal{N}(\mathcal{J}_{\mathrm{app}}, \bar{V}_0 + \varepsilon^2 \nu)$ to first order at $(E_0, \bar{V}_0)$ (with quadratic remainder $O_\kappa(\varepsilon^4)$) gives $\|V_{\mathrm{app}} - \mathcal{N}(\mathcal{J}_{\mathrm{app}}, \bar{V})\|_{H^s} \le C_\kappa \varepsilon^3$. Writing $v^0 := V^0(\tilde\eta_{\mathrm{app}}, \bar{V}) - U_0 - \varepsilon^2 \nu$, we have $\Psi_s(v^0; \tilde\eta_{\mathrm{app}}, \bar{V}) = 0$, $\|\Psi_s(v_{\mathrm{app}}; \tilde\eta_{\mathrm{app}}, \bar{V})\|_{H^s} \le C_\kappa \varepsilon^3$, and (since $\|v^0\|_{H^s} + \|v_{\mathrm{app}}\|_{H^s} + \|\tilde\eta_{\mathrm{app}} - \eta_0\|_{H^{s+1}} \le C_\kappa \varepsilon$ and $\|(I - \mathcal{L}_V)^{-1}\| \le \frac{25}{4}$) $\|(I - \mathcal{L}_V)(v^0 - v_{\mathrm{app}})\|_{H^s} \le C_\kappa \varepsilon \|v^0 - v_{\mathrm{app}}\|_{H^s} + C_\kappa \varepsilon^3$. Shrinking $\varepsilon_1$ so that $\frac{25}{4} C_\kappa \varepsilon_1 \le \frac{1}{2}$ yields $\|V^0(\tilde\eta_{\mathrm{app}}, \bar{V}) - V_{\mathrm{app}}\|_{H^s} \le C_\kappa \varepsilon^3$, and hence $\|\mathbf{m}^0(\tilde\eta_{\mathrm{app}}, \bar{V}) - \mathbf{m}_{\mathrm{app}}\|_{H^s} \le C_\kappa \varepsilon^3$.

By the defining identity for $e_2$ and $(g - T \Delta')\eta_i + \partial_x \chi_i|_{z=0} = 0$ ($i = 0, 1$, writing $\chi_0 := \chi_{20}$, $\chi_1 := \chi_{11}$), it follows that $\|\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta_{\mathrm{app}}, \bar{V})\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa \varepsilon^3$. Subtracting from $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\eta_0 + \varepsilon \eta_1 + \tilde\eta_\perp^{(0)}, \bar{V}) = 0$ and applying $\mathcal{L}_{\mathrm{full}}^{-1}$ with (6.8) (at $m = s$) and (6.4) gives $\|\tilde\eta_\perp^{(0)} - \varepsilon^2 e_2 e_{2, 2}\|_{H^{s+1}(\mathbb{T}^2)} \le C_\kappa \varepsilon \|\tilde\eta_\perp^{(0)} - \varepsilon^2 e_2 e_{2, 2}\|_{H^{s+1}(\mathbb{T}^2)} + C_\kappa \varepsilon^3$, so (shrinking $\varepsilon_1$) $\|\tilde\eta_\perp^{(0)} - \varepsilon^2 e_2 e_{2, 2}\|_{H^{s+1}(\mathbb{T}^2)} \le C_\kappa \varepsilon^3$. By Proposition 5.3(2), $\|V^{(0)} - V_{\mathrm{app}}\|_{H^s} + \|\mathbf{m}^{(0)} - \mathbf{m}_{\mathrm{app}}\|_{H^s} \le C_\kappa \varepsilon^3$. Since $\|V_2\|_{H^s} + |e_2| \le C_\kappa$, this yields (7.2), and combining with (7.4) yields (7.3). $\square$

**Lemma 7.2 (Two-dimensional $\mathcal{S}_x$-parity bounds at $\varepsilon = 0$).**
*There exist an absolute constant $C > 0$ (independent of $\kappa$ and $s$) and $\rho_2 = \rho_2(s, \kappa) \in (0, \rho_{\mathrm{out}}]$ such that for all $|\bar{V} - \bar{V}_0| \le \rho_2$ and $|\delta| \le \delta_{\mathrm{out}}$, denoting the fields at $(\bar{V}, \delta, 0)$ with subscript $\mathrm{2D}$ and setting $(\mathcal{S}_x f)(x, z) := f(x + L_x/4, z)$, $f^\pm := \frac{1}{2}(f \pm \mathcal{S}_x f)$, we have*
$$
\|V_{\mathrm{2D}}^+ - U_{\bar{V}}\|_{H^{s-2}} + \|\mathbf{m}_{p, \mathrm{2D}}^- - \nabla \chi_{20, \bar{V}}\|_{H^{s-2}} + \|\tilde\eta_{\perp, \mathrm{2D}}^-\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa \delta^2, \tag{7.5}
$$
$$
\|V_{\mathrm{2D}}^-\|_{L^2} \le C \kappa^2 |\delta| + C_\kappa \delta^2, \qquad
|G_0(\bar{V}, \delta, 0) - G_0(\bar{V}, 0, 0)| \le C_\kappa \delta^2. \tag{7.6}
$$

*Proof.*
By Proposition 6.1(2) and Proposition 5.3(4), all $\mathrm{2D}$ fields are independent of $y$ and $\Lambda^\diamond$-periodic, hence $L_x/2$-periodic in $x$, with $v_y = \underline{m}_2 = m_{p, 2} = b_2 = 0$. On such functions, $\mathcal{S}_x$ is an isometric involution preserving $x$-parity (as $f(-x + L_x/4) = f(-(x + L_x/4) + L_x/2) = \pm f(x + L_x/4)$) and commuting with $\nabla, \mathcal{B}, \mathcal{G}_{U_0}, \mathbb{P}_\perp, \mathcal{L}_{\mathrm{full}}$; moreover $(fg)^+ = f^+ g^+ + f^- g^-$, $(fg)^- = f^+ g^- + f^- g^+$, and $\langle f^- \rangle_x = 0$ (every nonzero $x$-mode of $f^-$ has $|k_1| \ge k_0 = 2\kappa$).

Set $\lambda := \bar{V}/\bar{V}_0 \in [\frac{3}{4}, \frac{5}{4}]$. At $(\bar{V}, 0, 0)$, we have $\tilde\eta_\perp = 0$, $a_0 = 0$, $V = U_{\bar{V}}$ ($+$), $c_0 = \lambda c_{0, *}$, $\underline{\mathbf{m}} = \mathbf{m}_p = \nabla \chi_{20, \bar{V}}$ ($-$, since $k_0 L_x / 4 = \pi$), $\eta_0$ ($-$), $h_{1, \bar{V}} := \lambda^4 |\nabla \chi_{20}|^2$ ($+$), $h_{2, \bar{V}} := \lambda U_0^{-3} |\nabla \chi_{20}|^2$ ($+$), and both $\hat{R}_{\bar{V}} := F_{\mathrm{per}, 0}[h_{2, \bar{V}}]$ and $F_{1, \bar{V}} := F_{\mathrm{per}, 0}[h_{1, \bar{V}}]$ are $+$ (since $|\nabla \chi_{20}|^2 - E_0$ is proportional to $\cos(2 k_0 x)$, so their $x$-integrals from $0$ are proportional to $\sin(2 k_0 x)$). Also $\tilde{v}_{z, \bar{V}} := U_0^{-2} \partial_z \chi_{20} - (1 + z)\partial_x \eta_0$ is $-$ and satisfies $\|\tilde{v}_{z, \bar{V}}\|_{L^\infty} \le C \kappa$ by Proposition 2.4(2).

Drop the subscript $\mathrm{2D}$ for readability in this proof. By (6.4)–(6.5) and (5.15) (comparing $(\bar{V}, \delta, 0)$ with $(\bar{V}, 0, 0)$), $|a_0| \le C_\kappa \delta^2$, $\|\tilde\eta_\perp\|_{H^s} \le C_\kappa |\delta|$, and
$$
\|V - U_{\bar{V}}\|_{H^{s-1}} + \|\hat{R} - \hat{R}_{\bar{V}}\|_{H^{s-1}} + |c_0 - \lambda c_{0, *}|
+ \|\underline{\mathbf{m}} - \nabla \chi_{20, \bar{V}}\|_{H^{s-1}} + \|\mathbf{m}_p - \nabla \chi_{20, \bar{V}}\|_{H^{s-1}}
+ \|\tilde{v}_z - \tilde{v}_{z, \bar{V}}\|_{H^{s-1}} \le C_\kappa |\delta|.
$$
Projecting onto $\pm$ gives $\|V^-\|_{H^{s-1}} + \|\hat{R}^-\|_{H^{s-1}} + \|\underline{\mathbf{m}}^+\|_{H^{s-1}} + \|\mathbf{m}_p^+\|_{H^{s-1}} + \|\tilde\eta^+\|_{H^s} \le C_\kappa |\delta|$, $\|\eta^+\|_{H^s} \le |a_0| + |\delta| \|\tilde\eta^+\|_{H^s} \le C_\kappa \delta^2$, $\|\eta^-\|_{H^s} \le C_\kappa |\delta|$, $\|v_z - \delta \tilde{v}_{z, \bar{V}}\|_{H^{s-1}} \le C_\kappa \delta^2$, and hence $\|v_z^+\|_{H^{s-1}} \le C_\kappa \delta^2$ and $\|v_z^-\|_{H^{s-1}} \le C_\kappa |\delta|$.

From $\partial_x V = -v_z \partial_z V$, the $-$ part reads $\partial_x V^- = -\delta \tilde{v}_{z, \bar{V}} U_{\bar{V}}' - (v_z^- - \delta \tilde{v}_{z, \bar{V}}) U_{\bar{V}}' - v_z^- \partial_z(V^+ - U_{\bar{V}}) - v_z^+ \partial_z V^-$. Since $\|U_{\bar{V}}'\|_{L^\infty} = \lambda \|U_0'\|_{L^\infty} \le C \kappa^2$ and $\|\tilde{v}_{z, \bar{V}}\|_{L^\infty} \le C \kappa$, Poincaré's inequality in $x$ (with $|k_1| \ge k_0 = 2\kappa$) gives
$$
\|V^-\|_{L^2} \le \frac{1}{k_0} \|\partial_x V^-\|_{L^2}
\le \frac{|\delta|}{2\kappa} \|\tilde{v}_{z, \bar{V}}\|_{L^\infty} \|U_{\bar{V}}'\|_{L^\infty} + C_\kappa \delta^2
\le C \kappa^2 |\delta| + C_\kappa \delta^2,
$$
proving the first bound in (7.6). The $+$ part $\partial_x V^+ = -v_z^+ \partial_z V^+ - v_z^- \partial_z V^-$ gives $\|\partial_x V^+\|_{H^{s-2}} \le C_\kappa \delta^2$ in the algebra $H^{s-2}$; setting $w := V^+ - U_{\bar{V}}$ and $\bar{w} := \langle w \rangle_x \in H^{s-2}_{\diamond, \mathrm{ee}, \mathrm{ind}, 0}$ (as $\langle w \rangle_{\Omega^0} = 0$), we get $\|w - \bar{w}\|_{H^{s-2}} \le \kappa^{-1} \|\partial_x V^+\|_{H^{s-2}} \le C_\kappa \delta^2$.

Next, $\mathbf{g}^- = \delta \big(\nabla V^+ \times \nabla \hat{R}^- + \nabla V^- \times (\nabla \hat{R}^+ + c_0 \mathbf{e}_1)\big)$ satisfies $\|\mathbf{g}^-\|_{H^{s-2}} \le C_\kappa \delta^2$, so $\|\mathbf{b}^-\|_{H^{s-1}} \le C_\kappa \delta^2$ by Lemma 4.2(4), and $(\beta_0 \mathbf{e}_1)^- = 0$. For any $C^2$ $\mathcal{S}_x$-equivariant map $\mathcal{F}$, $\mathcal{F}(x_0 + u)^+ = \mathcal{F}(x_0) + D\mathcal{F}(x_0)[u^+] + O(\|u\|^2)$ when $x_0$ is $+$; hence in $H^{s-1}$, $\|(G[\eta] - I)^+\|_{H^{s-1}} + \|(J^{-\top} - I)^+\|_{H^{s-1}} \le C_\kappa \delta^2$, $\|(G[\eta] - I)^-\|_{H^{s-1}} + \|(J^{-\top} - I)^-\|_{H^{s-1}} \le C_\kappa |\delta|$, $\|(V^{-2} - U_{\bar{V}}^{-2})^+ + 2 U_{\bar{V}}^{-3} w\|_{H^{s-1}} \le C_\kappa \delta^2$, and $\|(V^{-2})^-\|_{H^{s-1}} \le C_\kappa |\delta|$. Thus $A = V^{-2} G[\eta]$ satisfies $\|A^+ - U_{\bar{V}}^{-2} I + 2 U_{\bar{V}}^{-3} w I\|_{H^{s-1}} \le C_\kappa \delta^2$ and $\|A^-\|_{H^{s-1}} \le C_\kappa |\delta|$. Taking the $-$ part of $\int_{\Omega^0} A \underline{\mathbf{m}} \cdot \nabla \theta = \int_{\Omega^0} \mathbf{F}_{\mathrm{bc}}[\tilde\eta] \cdot \nabla \theta$ (using $\underline{\mathbf{m}}^- = \nabla \psi^- + \mathbf{b}^-$ and $\|A^- \underline{\mathbf{m}}^+\|_{H^{s-1}} + \|(A^+ - U_{\bar{V}}^{-2} I)(\underline{\mathbf{m}}^- - \nabla \chi_{20, \bar{V}})\|_{H^{s-1}} \le C_\kappa \delta^2$), multiplying by $\lambda^2$, and applying $\mathcal{G}_{U_0}$ (noting $\lambda^2 U_{\bar{V}}^{-3} \nabla \chi_{20, \bar{V}} = \lambda U_0^{-3} \nabla \chi_{20}$ and $\mathbf{m}_p^- = (J^{-\top})^+ \underline{\mathbf{m}}^- + (J^{-\top})^- \underline{\mathbf{m}}^+$) yields
$$
\big\| \mathbf{m}_p^- - \nabla \chi_{20, \bar{V}} - \lambda \mathcal{K}_V(w) - \lambda^2 \mathcal{K}_\eta(\tilde\eta_\perp^-) \big\|_{H^{s-1}} \le C_\kappa \delta^2. \tag{7.7}
$$

In $h_1 = |\mathbf{m}_p|^2 V / u_{1, p}$, since $u_{1, p} = V + \delta m_{p, 1} / V$, we have $V / u_{1, p} = 1 - \delta m_{p, 1}/V^2 + \delta^2 m_{p, 1}^2 / (V^3 u_{1, p}) = 1 - \delta m_{p, 1}/V^2 + O_\kappa(\delta^2)$ in $H^{s-1}$, whose $+$ part is $1 + O_\kappa(\delta^2)$ (since $\|(m_{p, 1}/V^2)^+\|_{H^{s-1}} \le C_\kappa |\delta|$) and whose $-$ part is $O_\kappa(|\delta|)$. Since $(|\mathbf{m}_p|^2)^- = 2 \mathbf{m}_p^+ \cdot \mathbf{m}_p^- = O_\kappa(|\delta|)$ and $(|\mathbf{m}_p|^2)^+ = |\mathbf{m}_p^-|^2 + |\mathbf{m}_p^+|^2$, substituting (7.7) and averaging over $x$—noting that $\langle \nabla \chi_{20} \cdot \mathcal{K}_\eta(\tilde\eta_\perp^-) \rangle_x = 0$ because $\tilde\eta_\perp^-$ is $y$-independent and orthogonal to $\eta_0$—and replacing $w$ by $\bar{w}$ in $H^{s-2}$ gives
$$
\big\| \langle h_1 \rangle_x - \lambda^4 E_0 - \lambda^3 \langle 2 \nabla \chi_{20} \cdot \mathcal{K}_V(\bar{w}) \rangle_x \big\|_{H^{s-2}} \le C_\kappa \delta^2.
$$
Set $\mathcal{J} := L_x^{-1} I_{\mathbf{v}}[h_1]$ and $F_1 := F_{\mathrm{per}, \mathbf{v}}[h_1]$. By (4.10) at $m = s - 1$, $\|F_1 - F_{1, \bar{V}}\|_{H^{s-1}} \le C_\kappa |\delta|$, so $\|F_1^-\|_{H^{s-1}} \le C_\kappa |\delta|$ and $\|F_1^+\|_{H^{s-1}} \le C_\kappa$. Averaging $\partial_x F_1 + v_z \partial_z F_1 = h_1 - \mathcal{J}$ over $x$ gives $\langle \mathcal{J} \rangle_x = \langle h_1 \rangle_x - \langle v_z^+ \partial_z F_1^+ + v_z^- \partial_z F_1^- \rangle_x$, so $\|\langle \mathcal{J} \rangle_x - \langle h_1 \rangle_x\|_{H^{s-2}} \le C_\kappa \delta^2$. On the other hand, by (S5), $\mathcal{J} = c_0 V^3$, so $\langle \mathcal{J} \rangle_x = c_0 U_{\bar{V}}^3 + 3 \lambda c_{0, *} U_{\bar{V}}^2 \bar{w} + O_\kappa(\delta^2)$ in $H^{s-2}$ (since $\langle V^- \rangle_x = 0$ and $|c_0 - \lambda c_{0, *}| + \|V - U_{\bar{V}}\|_{H^{s-1}} \le C_\kappa |\delta|$). Dividing by $\lambda^3$ and applying $\mathcal{L}_{\mathrm{norm}}$—using $\mathcal{L}_{\mathrm{norm}}(U_0^3) = 0$, $\mathcal{L}_{\mathrm{norm}}(E_0) = 0$, and $\mathcal{L}_{\mathrm{norm}}(3 c_{0, *} U_0^2 \bar{w}) = \bar{w}$—gives $\|(I - \mathcal{L}_V)\bar{w}\|_{H^{s-2}} \le C_\kappa \delta^2$. By Lemma 5.1(3), $\|\bar{w}\|_{H^{s-2}} \le C_\kappa \delta^2$, hence $\|w\|_{H^{s-2}} \le C_\kappa \delta^2$.

Finally, take the $-$ part of $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}} = 0$ in $H^{s-3}(\mathbb{T}^2)$. Since $\mathcal{V}_\eta(\tilde\eta_\perp^-) = 0$, we have $\mathbb{P}_\perp\big((g - T\Delta')\tilde\eta_\perp^- + \lambda^2 (\mathcal{K}_\eta(\tilde\eta_\perp^-))_1|_{z=0}\big) = \mathcal{L}_{\mathrm{full}}(\tilde\eta_\perp^-) + (\lambda^2 - 1)\mathbb{P}_\perp(\mathcal{K}_\eta(\tilde\eta_\perp^-))_1|_{z=0}$. Using (7.7), $\|w\|_{H^{s-2}} \le C_\kappa \delta^2$, $\|(|\mathbf{m}_p|^2 / V^2)^-\|_{H^{s-1}} \le C_\kappa |\delta|$, (4.4) at $m = s - 2$, and Lemma 5.2(3) at $\ell = s - 3$, we get $\|\tilde\eta_\perp^-\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa |\lambda^2 - 1| \|\tilde\eta_\perp^-\|_{H^{s-1}(\mathbb{T}^2)} + C_\kappa \delta^2$. Choosing $\rho_2 \in (0, \rho_{\mathrm{out}}]$ so that $C_\kappa |\lambda^2 - 1| \le \frac{1}{2}$ yields $\|\tilde\eta_\perp^-\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa \delta^2$, and inserting this back into (7.7) proves (7.5). Since $\eta_0$ is $-$ and $\langle (g - T\Delta')\tilde\eta_\perp^-\, \eta_0 \rangle_{\mathbb{T}^2} = 0$,
$$
G_0(\bar{V}, \delta, 0) - G_0(\bar{V}, 0, 0)
= 2 \left\langle \left( (m_{p, 1}^- - \partial_x \chi_{20, \bar{V}})\big|_{z=0} + \frac{\delta}{2}\left.\left(\frac{|\mathbf{m}_p|^2}{V^2}\right)^-\right|_{z=0} - T \delta^2 \mathcal{R}_{\mathcal{H}}^- \right) \eta_0 \right\rangle_{\mathbb{T}^2},
$$
whose absolute value is at most $C_\kappa \delta^2$ by (7.5) and (4.4). $\square$

**Lemma 7.3 ($\mathcal{S}$-parity and mixed-difference bounds in the $\delta = O(\varepsilon^2)$ scaling).**
*For any field $f$, write $f^{\mathrm{ev}} := \frac{1}{2}(f + \mathcal{S} f)$ and $f^{\mathrm{odd}} := \frac{1}{2}(f - \mathcal{S} f)$. There exist an absolute constant $C_{\mathrm{str}} > 0$ (independent of $\kappa$ and $s$) and $\varepsilon_2 = \varepsilon_2(s, \kappa) \in (0, \varepsilon_1]$ such that for all $\varepsilon \in (0, \varepsilon_2]$ and all $\nu, \sigma \in [-1, 1]$, setting $\bar{V} := \bar{V}_0 + \varepsilon^2 \nu$ and $\delta := \varepsilon^2 \sigma$, we have $(\bar{V}, \delta, \varepsilon) \in \mathcal{P}_{\mathrm{out}}$ and:*
$$
\|V - U_0\|_{H^{s-1}} + \|\mathbf{m}_p - \nabla \chi_{20} - \varepsilon \nabla \chi_{11}\|_{H^{s-1}}
+ \|\underline{\mathbf{m}} - \nabla \chi_{20} - \varepsilon \nabla \chi_{11}\|_{H^{s-1}} \le C_\kappa \varepsilon^2, \tag{7.8}
$$
$$
\big\| V^{\mathrm{ev}} - U_0 - \varepsilon^2 \big(\nu + v_1 \cos(2\kappa_2 y)\big) \big\|_{L^2} \le C_{\mathrm{str}} \kappa \varepsilon^2 + C_\kappa \varepsilon^3, \tag{7.9}
$$
$$
\|V^{\mathrm{odd}}\|_{L^2} + \|\mathbf{b}^{\mathrm{odd}}\|_{L^2} + \|b_1^{\mathrm{odd}}|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C_{\mathrm{str}} \kappa^2 \varepsilon^3 + C_\kappa \varepsilon^4, \tag{7.10}
$$
$$
|G_0(\bar{V}, \delta, \varepsilon) - G_0(\bar{V}, 0, \varepsilon)| \le C_\kappa \varepsilon^3. \tag{7.11}
$$

*Proof.*
Require $\varepsilon_2^2 \le \min(\rho_2, \delta_{\mathrm{out}})$. Compare the four outer solutions at the same $\bar{V}$: $(V, \mathbf{m}_p, \tilde\eta, a_0)$ at $(\bar{V}, \delta, \varepsilon)$, $(V_{\mathrm{2D}}, \mathbf{m}_{p, \mathrm{2D}}, \tilde\eta_{\mathrm{2D}}, a_{0, \mathrm{2D}})$ at $(\bar{V}, \delta, 0)$, $(V^{(0)}, \mathbf{m}^{(0)}, \tilde\eta^{(0)}, 0)$ at $(\bar{V}, 0, \varepsilon)$, and $(U_{\bar{V}}, \nabla \chi_{20, \bar{V}}, \eta_0, 0)$ at $(\bar{V}, 0, 0)$. By (6.4)–(6.5), $|a_0| + |a_{0, \mathrm{2D}}| \le C_\kappa \varepsilon^4$ and $\|\tilde\eta_\perp\|_{H^s} + \|\tilde\eta_{\perp, \mathrm{2D}}\|_{H^s} + \|\tilde\eta_\perp^{(0)}\|_{H^s} \le C_\kappa \varepsilon^2$. Hence $\|\tilde\eta - \tilde\eta^{(0)}\|_{H^s} \le C_\kappa \varepsilon^2$ and $\|\tilde\eta - \tilde\eta_{\mathrm{2D}}\|_{H^s} + \|\tilde\eta^{(0)} - \eta_0\|_{H^s} \le C_\kappa \varepsilon$. Applying (5.15) between $(\tilde\eta, a_0, \bar{V}, \delta)$ and $(\tilde\eta^{(0)}, 0, \bar{V}, 0)$ and combining with (7.2) yields (7.8).

Next, apply (5.17) to $\tilde\eta$ and $\tilde\eta_{\mathrm{2D}}$ at $(a_0, \bar{V}, \delta)$, and (5.15) to replace $a_0$ by $a_{0, \mathrm{2D}}$ (at cost $|a_0 - a_{0, \mathrm{2D}}| \le C_\kappa \varepsilon^4$):
$$
\big\| (V - V_{\mathrm{2D}}) - \big(V^0(\tilde\eta, \bar{V}) - V^0(\tilde\eta_{\mathrm{2D}}, \bar{V})\big) \big\|_{H^{s-2}}
+ \big\| (\mathbf{m}_p - \mathbf{m}_{p, \mathrm{2D}}) - \big(\mathbf{m}^0(\tilde\eta, \bar{V}) - \mathbf{m}^0(\tilde\eta_{\mathrm{2D}}, \bar{V})\big) \big\|_{H^{s-2}}
\le C_\kappa \varepsilon^3.
$$
Set $\Delta \tilde\eta_\perp := (\tilde\eta_\perp - \tilde\eta_{\perp, \mathrm{2D}}) - \tilde\eta_\perp^{(0)} = (\tilde\eta - \tilde\eta_{\mathrm{2D}}) - (\tilde\eta^{(0)} - \eta_0) \in H^{s-1}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$. Since $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}} = 0$ at all four points,
$$
\big(\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta, \bar{V}) - \mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta_{\mathrm{2D}}, \bar{V})\big)
- \big(\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\tilde\eta^{(0)}, \bar{V}) - \mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\eta_0, \bar{V})\big)
= -\mathbb{P}_\perp \big(\mathcal{D}(\tilde\eta, a_0, \bar{V}, \delta) - \mathcal{D}(\tilde\eta_{\mathrm{2D}}, a_{0, \mathrm{2D}}, \bar{V}, \delta)\big).
$$
By the preceding display, (4.4) at $m = s - 2$, and (5.15) (which bounds the $\frac{\delta}{2}(|\mathbf{m}_p|^2/V^2)$ difference by $C_\kappa |\delta| \varepsilon \le C_\kappa \varepsilon^3$, while $T \delta^2 \mathcal{R}_{\mathcal{H}} = O_\kappa(\varepsilon^4)$), the right-hand side has $H^{s-3}(\mathbb{T}^2)$ norm at most $C_\kappa \varepsilon^3$. Applying (4.5) to $\mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\cdot, \bar{V})$ on the interior of $\mathcal{Q}_{s-2}$ (with base point $\eta_0$, and noting $\|D_{\tilde\eta} \mathbb{P}_\perp \mathcal{G}_{\mathrm{dyn}}^0(\eta_0, \bar{V}) - \mathcal{L}_{\mathrm{full}}\| \le C_\kappa \varepsilon^2$) gives $\|\mathcal{L}_{\mathrm{full}}(\Delta \tilde\eta_\perp)\|_{H^{s-3}(\mathbb{T}^2)} \le C_\kappa \varepsilon \|\Delta \tilde\eta_\perp\|_{H^{s-1}(\mathbb{T}^2)} + C_\kappa \varepsilon^3$. By Lemma 5.2(3) (at $\ell = s - 3$) and shrinking $\varepsilon_2$, $\|\Delta \tilde\eta_\perp\|_{H^{s-1}(\mathbb{T}^2)} \le C_\kappa \varepsilon^3$. Applying (4.5) to $V^0(\cdot, \bar{V})$ and $\mathbf{m}^0(\cdot, \bar{V})$ on the interior of $\mathcal{Q}_{s-2}$ then gives
$$
\|(V - V_{\mathrm{2D}}) - (V^{(0)} - U_{\bar{V}})\|_{H^{s-2}}
+ \|(\mathbf{m}_p - \mathbf{m}_{p, \mathrm{2D}}) - (\mathbf{m}^{(0)} - \nabla \chi_{20, \bar{V}})\|_{H^{s-2}}
\le C_\kappa \varepsilon^3.
$$
By Lemma 7.2, $\|V_{\mathrm{2D}} - U_{\bar{V}}\|_{L^2} \le C \kappa^2 \varepsilon^2 + C_\kappa \varepsilon^4$; combining with (7.3) and projecting onto the $\mathcal{S}$-even part (since $U_0, \nu, \cos(2\kappa_2 y)$ are $\mathcal{S}$-even and $\|f^{\mathrm{ev}}\|_{L^2} \le \|f\|_{L^2}$) yields (7.9). Likewise, pairing the four-point difference of $\mathcal{G}_{\mathrm{dyn}}$ with $2 \eta_0$ (using $\langle (g - T\Delta')\Delta \tilde\eta_\perp\, \eta_0 \rangle_{\mathbb{T}^2} = 0$) gives $|(G_0(\bar{V}, \delta, \varepsilon) - G_0(\bar{V}, \delta, 0)) - (G_0(\bar{V}, 0, \varepsilon) - G_0(\bar{V}, 0, 0))| \le C_\kappa \varepsilon^3$, which together with (7.6) ($\delta^2 \le \varepsilon^4$) yields (7.11).

For (7.10), compare $\mathbf{z} := (V, \delta \hat{R}, \delta c_0, \tilde\eta, a_0, \delta)$ with $\mathbf{z}_\varepsilon := (U_0, 0, 0, \eta_0 + \varepsilon \eta_1, 0, 0)$ in $\mathcal{U}_{s-1}$: by (7.8), $\|\mathbf{z} - \mathbf{z}_\varepsilon\|_{\mathcal{X}_{s-1}} \le C_\kappa \varepsilon^2$. At $\mathbf{z}_\varepsilon$, $\underline{\mathbf{m}} = \mathbf{m}_p = \nabla \chi_{20} + \varepsilon \nabla \chi_{11}$, so $\tilde{v}_z(\mathbf{z}_\varepsilon)^{\mathrm{odd}} = \varepsilon \tilde{v}_{z, 11}$ with $\tilde{v}_{z, 11} := U_0^{-2} \partial_z \chi_{11} - (1 + z)\partial_x \eta_1$, which satisfies $\|\tilde{v}_{z, 11}\|_{L^\infty} \le C \kappa$ by Proposition 2.4(2). By Lipschitz continuity of $\tilde{\mathbf{v}}$ on $\mathcal{U}_{s-1}$, $\|v_z^{\mathrm{odd}} - \delta \varepsilon \tilde{v}_{z, 11}\|_{H^{s-1}} \le C_\kappa \varepsilon^4$, while $\|\mathbf{v}\|_{H^{s-1}} \le C_\kappa \varepsilon^2$. Taking the $\mathcal{S}$-odd part of $\partial_x V = -v_z U_0' - \mathbf{v} \cdot \nabla_\perp (V - U_0)$ gives
$$
\|\partial_x V^{\mathrm{odd}}\|_{L^2}
\le |\delta| \varepsilon \|\tilde{v}_{z, 11}\|_{L^\infty} \|U_0'\|_{L^\infty}
+ \|v_z^{\mathrm{odd}} - \delta \varepsilon \tilde{v}_{z, 11}\|_{L^2} \|U_0'\|_{L^\infty}
+ \|\mathbf{v}\|_{L^\infty} \|\nabla_\perp(V - U_0)\|_{L^2}
\le C \kappa^3 \varepsilon^3 + C_\kappa \varepsilon^4.
$$
Because $V^{\mathrm{odd}}$ is $\Lambda^\diamond$-periodic, $V^{\mathrm{odd}}(x + L_x/2, y, z) = V^{\mathrm{odd}}(x, y + L_y/2, z) = -V^{\mathrm{odd}}(x, y, z)$, so $\langle V^{\mathrm{odd}} \rangle_x = 0$; Poincaré's inequality in $x$ gives $\|V^{\mathrm{odd}}\|_{L^2} \le \kappa^{-1} \|\partial_x V^{\mathrm{odd}}\|_{L^2} \le C \kappa^2 \varepsilon^3 + C_\kappa \varepsilon^4$.

Finally, at $\mathbf{z}_\varepsilon$ we have $h_2(\mathbf{z}_\varepsilon) = h_{2, *} + \varepsilon h_{2, 11} + \varepsilon^2 U_0^{-3} |\nabla \chi_{11}|^2$, where $h_{2, 11} := 2 U_0^{-3} \nabla \chi_{20} \cdot \nabla \chi_{11} \in H^s_{\diamond, \mathrm{ee}}$ satisfies (setting $q_{21} := Q_{20}' Q_{11}' / (k_0 \kappa_1)$ and using $2\cos 2t \cos t = \cos t + \cos 3t$, $2\sin 2t \sin t = \cos t - \cos 3t$)
$$
h_{2, 11} = U_0^{-3} \big[ (Q_{20} Q_{11} + q_{21}) \cos(\kappa_1 x) + (Q_{20} Q_{11} - q_{21}) \cos(3\kappa_1 x) \big] \cos(\kappa_2 y).
$$
Thus $\langle h_{2, 11} \rangle_x = 0$, and $R_{11} := F_{\mathrm{per}, 0}[h_{2, 11}] = U_0^{-3} \big[ \kappa_1^{-1}(Q_{20} Q_{11} + q_{21})\sin(\kappa_1 x) + (3\kappa_1)^{-1}(Q_{20} Q_{11} - q_{21})\sin(3\kappa_1 x) \big] \cos(\kappa_2 y) \in H^s_{\diamond, \mathrm{oe}}$ is $\mathcal{S}$-odd. Since $\kappa_2 / \kappa_1 = \frac{4}{5}$, Proposition 2.4(2) gives $\|\partial_x R_{11}\|_{L^\infty} + \|\partial_y R_{11}\|_{L^\infty} \le C$. Since $\|h_2(\mathbf{z}) - (h_{2, *} + \varepsilon h_{2, 11})\|_{H^{s-1}} \le C_\kappa \varepsilon^2$, (4.10) at $m = s - 1$ (with $\mathbf{v}_2 = 0$) gives $\|\hat{R} - F_{\mathrm{per}, 0}[h_{2, *}] - \varepsilon R_{11}\|_{H^{s-1}} \le C_\kappa \varepsilon^2$; taking the $\mathcal{S}$-odd part (as $F_{\mathrm{per}, 0}[h_{2, *}]$ is $y$-independent) gives $\|\hat{R}^{\mathrm{odd}} - \varepsilon R_{11}\|_{H^{s-1}} \le C_\kappa \varepsilon^2$. Write $\mathbf{g}^{\mathrm{odd}} = \mathbf{g}_{11} + \mathbf{g}_{\mathrm{rem}}$, where $\mathbf{g}_{11} := \delta \varepsilon \nabla U_0 \times \nabla R_{11} = \delta \varepsilon U_0'(z)(-\partial_y R_{11}, \partial_x R_{11}, 0)^\top$ and
$$
\mathbf{g}_{\mathrm{rem}} := \delta \nabla U_0 \times \nabla(\hat{R}^{\mathrm{odd}} - \varepsilon R_{11}) + \delta \big(\nabla(V - U_0) \times (\nabla \hat{R} + c_0 \mathbf{e}_1)\big)^{\mathrm{odd}}.
$$
Both $\mathbf{g}_{11}$ and $\mathbf{g}_{\mathrm{rem}} = \mathbf{g}^{\mathrm{odd}} - \mathbf{g}_{11}$ lie in $H^{s-2}_{\diamond, -}$ and are divergence-free. Since the third component of $\mathbf{g}_{11}$ vanishes, Lemma 4.2(4) gives $\|\mathcal{B}(\mathbf{g}_{11})\|_{L^2} + \|(\mathcal{B}(\mathbf{g}_{11}))_1|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C \|\mathbf{g}_{11}\|_{L^2} \le C \kappa^2 \varepsilon^3$. Meanwhile, $\|\mathbf{g}_{\mathrm{rem}}\|_{L^2} \le C_\kappa |\delta| (\|\hat{R}^{\mathrm{odd}} - \varepsilon R_{11}\|_{H^1} + \|V - U_0\|_{H^{s-1}}) \le C_\kappa \varepsilon^4$, so Lemma 4.2(4) (at $m = 1$) and (4.4) give $\|\mathcal{B}(\mathbf{g}_{\mathrm{rem}})\|_{L^2} + \|(\mathcal{B}(\mathbf{g}_{\mathrm{rem}}))_1|_{z=0}\|_{L^2(\mathbb{T}^2)} \le C_\kappa \varepsilon^4$. Since $\mathbf{b}^{\mathrm{odd}} = \mathcal{B}(\mathbf{g}_{11}) + \mathcal{B}(\mathbf{g}_{\mathrm{rem}})$, this completes (7.10). $\square$

**Lemma 7.4 (Green's-identity asymptotics for $G_0$ and $G_1$).**
*Set $c_1 := \frac{2275}{3362}$ and $c_2 := \frac{303750}{42964679}$. There exists an absolute constant $C_{\mathrm{bif}} > 0$ (independent of $\kappa$ and $s$) such that for all $\varepsilon \in (0, \varepsilon_2]$ and all $\nu, \sigma \in [-1, 1]$, with $\bar{V} := \bar{V}_0 + \varepsilon^2 \nu$ and $\delta := \varepsilon^2 \sigma$,*
$$
\big| \varepsilon^{-2} G_0(\bar{V}, \delta, \varepsilon) + 2 \nu \big| \le C_{\mathrm{bif}} \kappa + C_\kappa \varepsilon, \tag{7.12}
$$
$$
\left| \varepsilon^{-3} G_1(\bar{V}, \delta, \varepsilon) - \left(-\frac{50}{41} \nu + c_1 \sigma + c_2\right) \right| \le C_{\mathrm{bif}} \kappa + C_\kappa \varepsilon. \tag{7.13}
$$

*Proof.*
For $i \in \{0, 1\}$, write $(\chi_0, \chi_1) := (\chi_{20}, \chi_{11})$. At any point of $\mathcal{P}_{\mathrm{out}}$, testing the weak equation for $\chi_i$ with $\psi$ and the weak equation (5.12) for $\underline{\mathbf{m}} = \nabla \psi + \mathbf{b} + \beta_0 \mathbf{e}_1$ with $\chi_i$ (using $d = 1$, $L_x$-periodicity, and $\partial_x \chi_i|_{z=0} = -N_0(\mathbf{k}^{(i)}) \eta_i$) gives
$$
\langle (\partial_x \psi)|_{z=0}\, \eta_i \rangle_{\mathbb{T}^2} = -\langle \psi|_{z=0}\, \partial_x \eta_i \rangle_{\mathbb{T}^2} = -\langle U_0^{-2} \nabla \psi \cdot \nabla \chi_i \rangle_{\Omega^0},
$$
$$
\langle A \underline{\mathbf{m}} \cdot \nabla \chi_i \rangle_{\Omega^0} = \langle (\partial_x \tilde\eta)\, \chi_i|_{z=0} \rangle_{\mathbb{T}^2} = -\langle \tilde\eta\, (\partial_x \chi_i)|_{z=0} \rangle_{\mathbb{T}^2} = N_0(\mathbf{k}^{(i)}) \langle \tilde\eta\, \eta_i \rangle_{\mathbb{T}^2}.
$$
Adding these two identities and using $\langle (g - T\Delta')\tilde\eta\, \eta_i \rangle_{\mathbb{T}^2} = (g + T|\mathbf{k}^{(i)}|^2)\langle \tilde\eta\, \eta_i \rangle_{\mathbb{T}^2} = N_0(\mathbf{k}^{(i)})\langle \tilde\eta\, \eta_i \rangle_{\mathbb{T}^2}$, $m_{p, 1}|_{z=0} = (\partial_x \psi + b_1 + \beta_0 - \rho^{-1} \delta (\partial_x \tilde\eta) \underline{m}_3)|_{z=0}$, and $\langle \eta_i \rangle_{\mathbb{T}^2} = \langle U_0^{-2} \partial_x \chi_i \rangle_{\Omega^0} = 0$, we obtain
$$
\langle \mathcal{G}_{\mathrm{dyn}}\, \eta_i \rangle_{\mathbb{T}^2}
= \langle (A - U_0^{-2} I) \underline{\mathbf{m}} \cdot \nabla \chi_i \rangle_{\Omega^0}
+ \langle U_0^{-2} \mathbf{b} \cdot \nabla \chi_i \rangle_{\Omega^0}
+ \langle b_1|_{z=0}\, \eta_i \rangle_{\mathbb{T}^2}
$$
$$
\qquad - \delta \left\langle \left.\frac{(\partial_x \tilde\eta) \underline{m}_3}{\rho}\right|_{z=0} \eta_i \right\rangle_{\mathbb{T}^2}
+ \frac{\delta}{2} \left\langle \left.\frac{|\mathbf{m}_p|^2}{V^2}\right|_{z=0} \eta_i \right\rangle_{\mathbb{T}^2}
- T \delta^2 \langle \mathcal{R}_{\mathcal{H}}(\tilde\eta, \delta)\, \eta_i \rangle_{\mathbb{T}^2}. \tag{7.14}
$$

Applying (7.14) with $i = 0$ at $(\bar{V}, 0, \varepsilon)$ gives $G_0(\bar{V}, 0, \varepsilon) = 2 \langle ((V^{(0)})^{-2} - U_0^{-2}) \mathbf{m}^{(0)} \cdot \nabla \chi_{20} \rangle_{\Omega^0}$. By (7.2), $\|(V^{(0)})^{-2} - U_0^{-2} + 2 U_0^{-3}(V^{(0)} - U_0)\|_{L^\infty} \le C_\kappa \varepsilon^4$ and $\|\mathbf{m}^{(0)} - \nabla \chi_{20}\|_{L^\infty} \le C_\kappa \varepsilon$. Since $\partial_x V^{(0)} = 0$, $\langle |\nabla \chi_{20}|^2 \rangle_x = E_0 = c_{0, *} U_0^3$, and $\langle V^{(0)} - U_0 \rangle_{\Omega^0} = \varepsilon^2 \nu$, we get
$$
G_0(\bar{V}, 0, \varepsilon) = -4 \langle U_0^{-3}(V^{(0)} - U_0) |\nabla \chi_{20}|^2 \rangle_{\Omega^0} + O_\kappa(\varepsilon^3)
= -4 c_{0, *} \varepsilon^2 \nu + O_\kappa(\varepsilon^3).
$$
Since $|c_{0, *} - \frac{1}{2}| \le C \kappa^2$ (Proposition 2.4(2)), combining with (7.11) gives (7.12).

Now apply (7.14) with $i = 1$ at $(\bar{V}, \delta, \varepsilon)$ and multiply by $4$. Since $\eta_1$ and $\nabla \chi_{11}$ are $\mathcal{S}$-odd, only the $\mathcal{S}$-odd part of each paired quantity contributes. Set $\hat{K}_{11}^2 := \frac{41}{25}$, $\mathbf{w}_{20} := (-\cos(k_0 x), 0, 0)^\top$, and $\mathbf{w}_{11} := (-\hat{K}_{11}^{-2}\cos(\kappa_1 x)\cos(\kappa_2 y),\, r \hat{K}_{11}^{-2}\sin(\kappa_1 x)\sin(\kappa_2 y),\, 0)^\top$. By Proposition 2.4(2), $\|\nabla \chi_{20} - \mathbf{w}_{20}\|_{L^\infty} + \|\nabla \chi_{11} - \mathbf{w}_{11}\|_{L^\infty} \le C \kappa$ and $\|U_0 - 1\|_{L^\infty} \le C \kappa^2$. We estimate the six terms of $4 \langle \mathcal{G}_{\mathrm{dyn}}\, \eta_1 \rangle_{\mathbb{T}^2}$:
- *Second, third, and sixth terms:* By (7.10) and $\|U_0^{-2} \nabla \chi_{11}\|_{L^\infty} \le C$, $|4 \langle U_0^{-2} \mathbf{b}^{\mathrm{odd}} \cdot \nabla \chi_{11} \rangle_{\Omega^0} + 4 \langle b_1^{\mathrm{odd}}|_{z=0}\, \eta_1 \rangle_{\mathbb{T}^2}| \le C \kappa^2 \varepsilon^3 + C_\kappa \varepsilon^4$. Also $|4 T \delta^2 \langle \mathcal{R}_{\mathcal{H}}\, \eta_1 \rangle_{\mathbb{T}^2}| \le C_\kappa \varepsilon^4$.
- *Fourth term:* By (6.4)–(6.5), (7.8), and Lemma 4.1(2), $\|\rho^{-1} - 1\|_{L^\infty} + \|\tilde\eta - \eta_0 - \varepsilon \eta_1\|_{C^1} + \|\underline{m}_3 - \partial_z \chi_{20} - \varepsilon \partial_z \chi_{11}\|_{L^\infty} \le C_\kappa \varepsilon^2$. Hence $\|(\rho^{-1}(\partial_x \tilde\eta)\underline{m}_3)^{\mathrm{odd}} - \varepsilon((\partial_x \eta_0)\partial_z \chi_{11} + (\partial_x \eta_1)\partial_z \chi_{20})\|_{L^\infty} \le C_\kappa \varepsilon^2$. Since $\|\partial_x \eta_0\|_{L^\infty}, \|\partial_x \eta_1\|_{L^\infty}, \|\partial_z \chi_{20}\|_{L^\infty}, \|\partial_z \chi_{11}\|_{L^\infty} \le C \kappa$, the fourth term is bounded by $C \kappa^2 \varepsilon^3 + C_\kappa \varepsilon^4$.
- *Fifth term:* Since $\|V^{-2} - U_0^{-2}\|_{L^\infty} \le C_\kappa \varepsilon^2$ and $(|\mathbf{m}_p|^2)^{\mathrm{odd}} = 2 \mathbf{m}_p^{\mathrm{ev}} \cdot \mathbf{m}_p^{\mathrm{odd}} = 2 \varepsilon \nabla \chi_{20} \cdot \nabla \chi_{11} + O_\kappa(\varepsilon^2)$ in $L^\infty$ by (7.8), the fifth term equals
  $$
  4 \delta \varepsilon U_0(0)^{-2} \langle (\nabla \chi_{20} \cdot \nabla \chi_{11})|_{z=0}\, \eta_1 \rangle_{\mathbb{T}^2} + O_\kappa(\varepsilon^4)
  = 4 \varepsilon^3 \sigma \langle (\mathbf{w}_{20} \cdot \mathbf{w}_{11}) \eta_1 \rangle_{\mathbb{T}^2} + O(\kappa \varepsilon^3) + O_\kappa(\varepsilon^4)
  = \frac{\varepsilon^3 \sigma}{2 \hat{K}_{11}^2} + O(\kappa \varepsilon^3) + O_\kappa(\varepsilon^4).
  $$
- *First term:* Define $G^{(1)}[h] := \begin{pmatrix} h & 0 & -(1+z)\partial_x h \\ 0 & h & -(1+z)\partial_y h \\ -(1+z)\partial_x h & -(1+z)\partial_y h & -h \end{pmatrix}$. Since $|a_0| \le C_\kappa \varepsilon^4$, $\|\tilde\eta_\perp\|_{C^1} \le C_\kappa \varepsilon^2$, $\|\eta\|_{C^1} \le C_\kappa \varepsilon^2$, and $\|V - U_0\|_{L^\infty} \le C_\kappa \varepsilon^2$, (2.1) gives
  $$
  \big\| A - U_0^{-2} I + 2 U_0^{-3}(V - U_0) I - \delta U_0^{-2} G^{(1)}[\eta_0 + \varepsilon \eta_1] \big\|_{L^\infty} \le C_\kappa \varepsilon^4.
  $$
  Taking the $\mathcal{S}$-odd part of $(A - U_0^{-2} I)\underline{\mathbf{m}}$ and using (7.8) ($\|\underline{\mathbf{m}}^{\mathrm{ev}} - \nabla \chi_{20}\|_{L^\infty} + \|\underline{\mathbf{m}}^{\mathrm{odd}} - \varepsilon \nabla \chi_{11}\|_{L^\infty} \le C_\kappa \varepsilon^2$), (7.9), and (7.10) (noting $\|V^{\mathrm{odd}} \nabla \chi_{20}\|_{L^2} \le C \kappa^2 \varepsilon^3 + C_\kappa \varepsilon^4$ and $\|G^{(1)}[\eta_i]\|_{L^\infty} \le C$), the first term equals, up to an error bounded by $C \kappa \varepsilon^3 + C_\kappa \varepsilon^4$,
  $$
  4 \varepsilon^3 \Big\langle -2\big(\nu + v_1 \cos(2\kappa_2 y)\big) |\mathbf{w}_{11}|^2 \Big\rangle_{\mathbb{T}^2}
  + 4 \varepsilon^3 \sigma \big\langle (\eta_0 \mathbf{w}_{11} + \eta_1 \mathbf{w}_{20}) \cdot \mathbf{w}_{11} \big\rangle_{\mathbb{T}^2},
  $$
  because $(G^{(1)}[h] \mathbf{w}_a) \cdot \mathbf{w}_b = h (\mathbf{w}_a \cdot \mathbf{w}_b)$ as the third components of $\mathbf{w}_{20}, \mathbf{w}_{11}$ vanish.

Evaluating the elementary trigonometric averages (all verified symbolically in `verify.py`, Section 4): since $\langle |\mathbf{w}_{11}|^2 \rangle_x = \frac{25}{164} + \frac{225}{6724}\cos(2\kappa_2 y)$, the first average gives $-8 \nu \cdot \frac{25}{164} - 4 v_1 \cdot \frac{225}{6724} = -\frac{50}{41}\nu + \frac{303750}{42964679} = -\frac{50}{41}\nu + c_2$ (with $c_2 \in (0.007069760, 0.007069761)$); and since $\langle \cos(2t)\cos^2 t \rangle = \frac{1}{4}$ and $\langle \cos(2t)\sin^2 t \rangle = -\frac{1}{4}$, we have $4 \langle (\eta_0 \mathbf{w}_{11} + \eta_1 \mathbf{w}_{20}) \cdot \mathbf{w}_{11} \rangle_{\mathbb{T}^2} = 4\big(\frac{1 - r^2}{8 \hat{K}_{11}^4} + \frac{1}{8 \hat{K}_{11}^2}\big) = \frac{1}{\hat{K}_{11}^4}$. Adding $\frac{1}{2 \hat{K}_{11}^2}$ from the fifth term gives $\frac{r^2 + 3}{2(r^2 + 1)^2} = \frac{2275}{3362} = c_1$ (with $c_1 \in (0.676680, 0.676681)$). Summing all six terms and dividing by $\varepsilon^3$ yields (7.13). $\square$

### 7.2. Proof of Theorem 1.1 and Corollary 1.2

*Proof of Theorem 1.1.*
Let $C_{\mathrm{str}}$ and $C_{\mathrm{bif}}$ be the absolute constants from Lemmas 7.3 and 7.4 (independent of $\kappa$ and $s$, and independent of whether the $Q = 0$ or $a_0 \equiv 0$ branch is chosen). Define
$$
\kappa_*(s) := \min\!\left\{ \kappa_2^*(s),\; \frac{1}{800 \sqrt{2}\, C_{\mathrm{bif}}},\; \frac{1}{80 C_{\mathrm{str}}} \right\} \in \left(0, \frac{1}{5}\right].
$$
Fix any $\kappa \in (0, \kappa_*(s))$. By Lemma 5.2(1), $g > 0$ and $T > 0$. Take the $Q = 0$ branch of Proposition 6.1(1). Set $\sigma_* := -c_2 / c_1 = -\frac{24300}{2325869} \in (-0.010447708, -0.010447707) \subset (-\frac{11}{1000}, -\frac{1}{100})$, $\boldsymbol{\mu}_* := (0, \sigma_*)$, and consider the compact convex disk $D := \{ \boldsymbol{\mu} = (\nu, \sigma) \in \mathbb{R}^2 : \|\boldsymbol{\mu} - \boldsymbol{\mu}_*\|_2 \le \frac{1}{200} \}$. Every $\boldsymbol{\mu} \in D$ satisfies $|\nu| \le \frac{1}{200} < 1$ and $\sigma \in [\sigma_* - \frac{1}{200}, \sigma_* + \frac{1}{200}] \subset (-\frac{1}{50}, -\frac{1}{200})$, so $D \subset [-1, 1]^2$ and $\sigma \neq 0$. Define
$$
J_{\mathrm{bif}} := \begin{pmatrix} -2 & 0 \\ -\frac{50}{41} & \frac{2275}{3362} \end{pmatrix}, \qquad
J_{\mathrm{bif}}^{-1} = \begin{pmatrix} -\frac{1}{2} & 0 \\ -\frac{82}{91} & \frac{3362}{2275} \end{pmatrix},
$$
which satisfy $\det J_{\mathrm{bif}} = -\frac{2275}{1681}$ and $\|J_{\mathrm{bif}}^{-1}\|_{\mathrm{op}}^2 \le \|J_{\mathrm{bif}}^{-1}\|_F^2 = \frac{67197801}{20702500} < 4$, hence $\|J_{\mathrm{bif}}^{-1}\|_{\mathrm{op}} < 2$ (verified in `verify.py`, Section 4).

For each $\varepsilon \in (0, \varepsilon_2]$, define the continuous map $F_\varepsilon : D \to \mathbb{R}^2$ by $F_\varepsilon(\nu, \sigma) := \big(\varepsilon^{-2} G_0,\, \varepsilon^{-3} G_1\big)(\bar{V}_0 + \varepsilon^2 \nu, \varepsilon^2 \sigma, \varepsilon)$. Since $J_{\mathrm{bif}}(\boldsymbol{\mu} - \boldsymbol{\mu}_*) = (-2\nu,\, -\frac{50}{41}\nu + c_1 \sigma + c_2)^\top$, Lemma 7.4 and the choice of $\kappa_*(s)$ give
$$
\|F_\varepsilon(\boldsymbol{\mu}) - J_{\mathrm{bif}}(\boldsymbol{\mu} - \boldsymbol{\mu}_*)\|_2
\le \sqrt{2}\, C_{\mathrm{bif}} \kappa + C_\kappa^{(1)} \varepsilon
\le \frac{1}{800} + C_\kappa^{(1)} \varepsilon \qquad \forall \boldsymbol{\mu} \in D.
$$
Choose $\varepsilon_0 = \varepsilon_0(s, \kappa) \in (0, \varepsilon_2]$ small enough that $C_\kappa^{(1)} \varepsilon_0 \le \frac{1}{800}$ (and also meeting the two non-vanishing bounds below). Then for every $\varepsilon \in (0, \varepsilon_0)$ and $\boldsymbol{\mu} \in D$, the continuous map $\Theta_\varepsilon(\boldsymbol{\mu}) := \boldsymbol{\mu} - J_{\mathrm{bif}}^{-1} F_\varepsilon(\boldsymbol{\mu})$ satisfies
$$
\|\Theta_\varepsilon(\boldsymbol{\mu}) - \boldsymbol{\mu}_*\|_2
= \big\| J_{\mathrm{bif}}^{-1}\big(J_{\mathrm{bif}}(\boldsymbol{\mu} - \boldsymbol{\mu}_*) - F_\varepsilon(\boldsymbol{\mu})\big) \big\|_2
\le 2 \cdot \frac{1}{400} = \frac{1}{200},
$$
so $\Theta_\varepsilon(D) \subset D$. By Brouwer's fixed-point theorem, there exists $\boldsymbol{\mu}_\varepsilon = (\nu_\varepsilon, \sigma_\varepsilon) \in D$ with $\Theta_\varepsilon(\boldsymbol{\mu}_\varepsilon) = \boldsymbol{\mu}_\varepsilon$, hence $F_\varepsilon(\boldsymbol{\mu}_\varepsilon) = 0$.

Set $\bar{V}_\varepsilon := \bar{V}_0 + \varepsilon^2 \nu_\varepsilon$, $\delta_\varepsilon := \sigma_\varepsilon \varepsilon^2 \neq 0$, $(\tilde\eta_{\perp, \varepsilon}, a_\varepsilon) := (\tilde\eta_\perp, a_0)(\bar{V}_\varepsilon, \delta_\varepsilon, \varepsilon)$, $\tilde\eta_\varepsilon := \eta_0 + \varepsilon \eta_1 + \tilde\eta_{\perp, \varepsilon}$, $\eta_\varepsilon := a_\varepsilon + \delta_\varepsilon \tilde\eta_\varepsilon$, and $(V_\varepsilon, \hat{R}_\varepsilon, c_{0, \varepsilon}) := \mathcal{S}_{\mathrm{in}}(\tilde\eta_\varepsilon, a_\varepsilon, \bar{V}_\varepsilon, \delta_\varepsilon)$. By Proposition 5.3(1), Proposition 6.1(1), and (6.3), conditions (S1)–(S7) hold with $Q = 0$, $\eta_\varepsilon = \rho_\varepsilon - 1 \ge -\frac{1}{4} > -1$, and $u_{1, p} \ge \frac{1}{2}$. By Lemma 4.1(2), $V_\varepsilon, \hat{R}_\varepsilon, \underline{\mathbf{m}}_\varepsilon \in C^{s-2}(\overline{\Omega^0})$ and $\eta_\varepsilon \in C^{s-1}(\mathbb{R}^2)$ (with $s - 2 \ge 4 \ge 2$). Applying Proposition 2.2(b) with $k = s - 2$ gives $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$ solving (1.1)–(1.6) with $h(q) = L_x^2/(2q^2)$, $u_{\varepsilon, 1} \ge \frac{1}{2}$, $\tau_\varepsilon, q_\varepsilon \in C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})$, $q_\varepsilon = L_x / V_{\mathrm{ph}}$ and $\tau_\varepsilon - (x/L_x) q_\varepsilon = -\delta_\varepsilon \chi_{\mathrm{ph}} / V_{\mathrm{ph}}^3$ bounded and $\Lambda^\diamond$-periodic, and $\frac{1}{2}|\mathbf{u}_\varepsilon|^2 + p_\varepsilon + gz = h(q_\varepsilon)$. Moreover, $\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} = V_\varepsilon \mathbf{e}_1 + \delta_\varepsilon \mathbf{m}_{p, \varepsilon} / V_\varepsilon \in H^s(\Omega^0; \mathbb{R}^3)$ and $\wp_\varepsilon = -\delta_\varepsilon m_{p, \varepsilon, 1} - \frac{\delta_\varepsilon^2}{2} |\mathbf{m}_{p, \varepsilon}|^2 / V_\varepsilon^2 \in H^s(\Omega^0)$.

Item 3 follows directly from (6.4)–(6.5) and $|\delta_\varepsilon| \le \varepsilon^2$. For item 4, $\|\tilde\eta_\varepsilon - \eta_0\|_{H^{s+1}(\mathbb{T}^2)} \le \varepsilon \|\eta_1\|_{H^{s+1}(\mathbb{T}^2)} + \|\tilde\eta_{\perp, \varepsilon}\|_{H^{s+1}(\mathbb{T}^2)} \le C_\kappa \varepsilon$, so (5.14) gives $\|V_\varepsilon - U_0\|_{H^s} \le C_\kappa \varepsilon$ and hence $\|\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1\|_{H^s} \le C_\kappa \varepsilon$. By (7.8), $\|\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1\|_{H^{s-1}} \le \|V_\varepsilon - U_0\|_{H^{s-1}} + C_\kappa |\delta_\varepsilon| \le C_\kappa \varepsilon^2$; also $\|\wp_\varepsilon\|_{H^s} \le C_\kappa |\delta_\varepsilon| \le C_\kappa \varepsilon^2$ and $\|\eta_\varepsilon\|_{H^{s+1}(\mathbb{T}^2)} \le |a_\varepsilon| + |\delta_\varepsilon| \|\tilde\eta_\varepsilon\|_{H^{s+1}(\mathbb{T}^2)} \le C_\kappa \varepsilon^2$. Lemma 4.1(2) gives the flattened $C^{s-2}$ and $C^{s-1}$ convergence, and $\bar{\mathbf{u}}_\varepsilon - U_0 \mathbf{e}_1 = \rho_\varepsilon J_\varepsilon^{-1}(\mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0 \mathbf{e}_1) + U_0(\eta_\varepsilon, 0, -\partial_x \varphi_\varepsilon)^\top \to 0$ in $C^{s-2}(\overline{\Omega^0})$. For the Eulerian norms, since $\Pi_{\eta_\varepsilon}^{-1}(x, y, z) = (x, y, (z - \eta_\varepsilon)/(1 + \eta_\varepsilon))$ and $\|J_\varepsilon^{-\top}\|_{C^{s-2}(\overline{\Omega^0})} \le C_\kappa$, iterating $(\nabla(f \circ \Pi_{\eta_\varepsilon}^{-1})) \circ \Pi_{\eta_\varepsilon} = J_\varepsilon^{-\top} \nabla f$ up to $s - 2$ times yields $\|f \circ \Pi_{\eta_\varepsilon}^{-1}\|_{C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})} \le C_\kappa \|f\|_{C^{s-2}(\overline{\Omega^0})}$. Taking $f = \wp_\varepsilon$ gives $\|p_\varepsilon + gz\|_{C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})} \to 0$. Once $\|\eta_\varepsilon\|_{L^\infty} \le \frac{1}{20}$, Proposition 2.4(2) gives $U_0 \in C^\infty([-1, \frac{1}{20}])$, and $U_0(z + \varphi_\varepsilon) - U_0(z) = \varphi_\varepsilon \int_0^1 U_0'(z + t \varphi_\varepsilon)\,dt$ tends to $0$ in $C^{s-2}(\overline{\Omega^0})$ as $\|\varphi_\varepsilon\|_{C^{s-2}} \le C \|\eta_\varepsilon\|_{C^{s-2}} \to 0$; taking $f = \mathbf{u}_\varepsilon \circ \Pi_{\eta_\varepsilon} - U_0(z + \varphi_\varepsilon)\mathbf{e}_1$ gives $\|\mathbf{u}_\varepsilon - U_0 \mathbf{e}_1\|_{C^{s-2}(\overline{\Omega^{\eta_\varepsilon}})} \to 0$.

To complete item 1, since $U_0'(0) > 0$ and $\|\mathbf{u}_\varepsilon - U_0 \mathbf{e}_1\|_{C^1(\overline{\Omega^{\eta_\varepsilon}})} + \|\eta_\varepsilon\|_{C^0} \to 0$ (uniformly bounded by $C_\kappa \varepsilon$ for $\boldsymbol{\mu}_\varepsilon \in D$), shrinking $\varepsilon_0$ ensures $\|\eta_\varepsilon\|_{L^\infty} \le \frac{1}{20}$ and $(\nabla \times \mathbf{u}_\varepsilon)_2(0, 0, \eta_\varepsilon(0, 0)) \ge \frac{1}{2} U_0'(0) > 0$, so $\nabla \times \mathbf{u}_\varepsilon \not\equiv 0$. For $\partial_y u_{\varepsilon, 1} \not\equiv 0$, note by (2.2) that $(\partial_y u_{\varepsilon, 1}) \circ \Pi_{\eta_\varepsilon} = \partial_y u_{1, p} - \rho_\varepsilon^{-1}(\partial_y \varphi_\varepsilon)\partial_z u_{1, p}$. Since $\cos(2\kappa_2 y)$ is $\mathcal{S}$-even with $\langle \cos^2(2\kappa_2 y) \rangle_{\Omega^0} = \frac{1}{2}$, $|v_1| = \frac{1350}{25559} > \frac{1}{20}$, $C_{\mathrm{str}} \kappa \le \frac{1}{80}$, and $\langle (\delta_\varepsilon m_{p, \varepsilon, 1} / V_\varepsilon) \cos(2\kappa_2 y) \rangle_{\Omega^0} = O_\kappa(\varepsilon^3)$ (as $\partial_x \chi_{20} / U_0$ is $y$-independent and $\|m_{p, \varepsilon, 1}/V_\varepsilon - \partial_x \chi_{20}/U_0\|_{L^2} \le C_\kappa \varepsilon$), (7.9) gives $|\langle u_{1, p} \cos(2\kappa_2 y) \rangle_{\Omega^0}| \ge (\frac{1}{40} - \frac{1}{80})\varepsilon^2 - C_\kappa \varepsilon^3 = \frac{1}{80}\varepsilon^2 - C_\kappa \varepsilon^3$. Since $\|\partial_y \varphi_\varepsilon\|_{L^\infty} \le |\delta_\varepsilon|(\varepsilon \|\partial_y \eta_1\|_{L^\infty} + \|\partial_y \tilde\eta_{\perp, \varepsilon}\|_{L^\infty}) \le C_\kappa \varepsilon^3$, integrating by parts in $y$ yields
$$
\big| \langle ((\partial_y u_{\varepsilon, 1}) \circ \Pi_{\eta_\varepsilon}) \sin(2\kappa_2 y) \rangle_{\Omega^0} \big|
\ge \frac{\kappa_2}{40} \varepsilon^2 - C_\kappa^{(2)} \varepsilon^3 > 0
$$
upon shrinking $\varepsilon_0$ so that $C_\kappa^{(2)} \varepsilon_0 < \kappa_2 / 40$. Thus $\partial_y u_{\varepsilon, 1} \not\equiv 0$.

For item 2, every $\mathbf{t} \in \Lambda^\diamond$ is a horizontal period of $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$ and hence of $\eta_\varepsilon$. Conversely, if $\mathbf{t} = (t_1, t_2) \in \mathbb{R}^2$ satisfies $\eta_\varepsilon(\mathbf{x}' + \mathbf{t}) = \eta_\varepsilon(\mathbf{x}')$ for all $\mathbf{x}' \in \mathbb{R}^2$, then for $\mathbf{k}_\pm := (\kappa_1, \pm \kappa_2)$ the Fourier coefficient $\hat\eta_\varepsilon(\mathbf{k}_\pm) := \langle \eta_\varepsilon e^{-i \mathbf{k}_\pm \cdot (\cdot)} \rangle_{\mathbb{T}^2}$ satisfies $\hat\eta_\varepsilon(\mathbf{k}_\pm) = e^{i \mathbf{k}_\pm \cdot \mathbf{t}} \hat\eta_\varepsilon(\mathbf{k}_\pm)$. Since $\tilde\eta_{\perp, \varepsilon} \in H^{s+1}_{\diamond, \mathrm{ee}, \perp}(\mathbb{T}^2)$ has zero $(\pm 1, \pm 1)$ Fourier modes, $\hat\eta_\varepsilon(\mathbf{k}_\pm) = \frac{1}{4} \delta_\varepsilon \varepsilon \neq 0$, so $\kappa_1 t_1 + \kappa_2 t_2 = 2\pi m_1$ and $\kappa_1 t_1 - \kappa_2 t_2 = 2\pi m_2$ for some $m_1, m_2 \in \mathbb{Z}$. Adding and subtracting yields $\mathbf{t} = m_1(\frac{L_x}{2}, \frac{L_y}{2}) + m_2(\frac{L_x}{2}, -\frac{L_y}{2}) \in \Lambda^\diamond$. Thus the full horizontal period group of $\eta_\varepsilon$ (and of $(\mathbf{u}_\varepsilon, p_\varepsilon, \eta_\varepsilon)$) is $\Lambda^\diamond$. If $(\mathbf{v} \cdot \nabla')\eta_\varepsilon \equiv 0$ for some $\mathbf{v} \in \mathbb{R}^2 \setminus \{0\}$, then $t \mathbf{v}$ would be a period of $\eta_\varepsilon$ for all $t \in \mathbb{R}$, contradicting the discreteness of $\Lambda^\diamond$. $\square$

*Proof of Corollary 1.2.*
(a) Repeat the proof of Theorem 1.1 verbatim using the $a_0 \equiv 0$ branch $(\tilde\eta_\perp^{\mathrm{zm}}, 0)$ of Proposition 6.1(3) (to which Lemmas 7.1–7.4 apply identically, taking $\varepsilon_0$ as the smaller and $C$ as the larger of the two $(s, \kappa)$-dependent constants). Setting $Q_\varepsilon := Q(\bar{V}_\varepsilon, \delta_\varepsilon, \varepsilon) = \delta_\varepsilon \langle \mathcal{G}_{\mathrm{dyn}} \rangle_{\mathbb{T}^2}$, we have $|Q_\varepsilon| \le C_\kappa \delta_\varepsilon^2 \le C_\kappa \varepsilon^4$, (S7) holds with $Q = Q_\varepsilon$ by (6.3), $\langle \eta_\varepsilon \rangle_{\mathbb{T}^2} = 0$, and $\wp_\varepsilon = Q_\varepsilon - \delta_\varepsilon m_{p, \varepsilon, 1} - \frac{\delta_\varepsilon^2}{2}|\mathbf{m}_{p, \varepsilon}|^2 / V_\varepsilon^2$ still satisfies $\|\wp_\varepsilon\|_{H^s} \le C_\kappa \varepsilon^2$.

(b) With $L := \sqrt{(T_{\mathrm{phys}}/(\varrho g_{\mathrm{phys}}))/(T/g)} > 0$ and $c := \sqrt{g_{\mathrm{phys}} L / g} > 0$, we have $g_{\mathrm{phys}} L / c^2 = g$ and $T_{\mathrm{phys}} / (\varrho c^2 L) = T$. Define $\eta_{\mathrm{phys}}(X, Y) := L \eta_\varepsilon(X/L, Y/L)$, $\mathbf{u}_{\mathrm{phys}}(\mathbf{X}) := c \mathbf{u}_\varepsilon(\mathbf{X}/L)$, $p_{\mathrm{phys}}(\mathbf{X}) := \varrho c^2 p_\varepsilon(\mathbf{X}/L)$, and $\tau_{\mathrm{phys}}(\mathbf{X}) := (L/c)\tau_\varepsilon(\mathbf{X}/L)$ on $\{ -L \le Z \le \eta_{\mathrm{phys}}(X, Y) \}$. Direct chain-rule substitution yields $\varrho(\mathbf{u}_{\mathrm{phys}} \cdot \nabla_{\mathbf{X}})\mathbf{u}_{\mathrm{phys}} + \nabla_{\mathbf{X}} p_{\mathrm{phys}} + \varrho g_{\mathrm{phys}} \mathbf{e}_3 = 0$, $\nabla_{\mathbf{X}} \cdot \mathbf{u}_{\mathrm{phys}} = 0$, the kinematic conditions on $Z = -L$ and $Z = \eta_{\mathrm{phys}}$, and $p_{\mathrm{phys}} + T_{\mathrm{phys}} \mathcal{H}_{\mathbf{X}}(\eta_{\mathrm{phys}}) = 0$ on $Z = \eta_{\mathrm{phys}}$ (since $\mathcal{H}_{\mathbf{X}}(\eta_{\mathrm{phys}}) = L^{-1} \mathcal{H}(\eta_\varepsilon)$). Moreover, $\mathbf{u}_{\mathrm{phys}} \cdot \nabla_{\mathbf{X}} \tau_{\mathrm{phys}} = 1$, $\tau_{\mathrm{phys}}|_{X=0} = 0$, $q_{\mathrm{phys}}(\mathbf{X}) = \tau_{\mathrm{phys}}(\mathbf{X} + L L_x \mathbf{e}_1) - \tau_{\mathrm{phys}}(\mathbf{X}) = (L/c) q_\varepsilon(\mathbf{X}/L)$, and $h_{\mathrm{phys}}(q_{\mathrm{phys}}) = (L L_x)^2 / (2 q_{\mathrm{phys}}^2) = c^2 h(q_\varepsilon(\mathbf{X}/L))$, so $\nabla_{\mathbf{X}} h_{\mathrm{phys}}(q_{\mathrm{phys}}) \times \nabla_{\mathbf{X}} \tau_{\mathrm{phys}} = (c/L)(\nabla h(q_\varepsilon) \times \nabla \tau_\varepsilon)(\mathbf{X}/L) = \nabla_{\mathbf{X}} \times \mathbf{u}_{\mathrm{phys}}$, with $\frac{1}{2}|\mathbf{u}_{\mathrm{phys}}|^2 + p_{\mathrm{phys}}/\varrho + g_{\mathrm{phys}} Z = h_{\mathrm{phys}}(q_{\mathrm{phys}})$. Symmetry, exact period lattice $L \Lambda^\diamond$, two-directionality, and convergence to $(c U_0(Z/L), 0, 0)$ follow immediately. $\square$

---

## 8. Computational Verification Summary and References

### 8.1. Scope of `verify.py`

The proofs in Sections 2–7 are analytic, with the interval enclosures for $z_*$ and $\mathcal{Z}(\frac{1}{2})$ in Proposition 2.4(1) (together with the quoted decimal enclosures) certified by 128-bit `arb` ball arithmetic in `verify.py`. The standalone offline script `verify.py` (using only Python's `fractions` and `sys`, SymPy exact symbolic/rational arithmetic, and `python-flint` 128-bit `arb` ball arithmetic, with no floating-point literals) certifies those enclosures and independently checks all algebraic identities and exact rational constants used in the proof (output saved in `check_output.txt`):
1. *Section 1 of `verify.py`:* Physical and flattened (S1)–(S7) identities (curl, Lamb, divergence, Bernoulli, circulation integrand, Eulerian Reynolds-stress curl, $J^{-1}$, $G[\eta]$, Piola divergence, covariant curl pullback, $\mathbf{F}_{\mathrm{bc}}$, kinematic and transport pullbacks), parity table, dimensional rescaling (Corollary 1.2(b)), and $U_{\bar{V}}$ scaling (5.16).
2. *Section 2 of `verify.py`:* Closed-form $\mathcal{Z}'(\xi)$, $U_0$, $P_0$, Riccati and Rayleigh ODEs, $P_0^2(1 + \xi^2) = U_0^3$, $U_0'(-d) = 0$, $U_0''(-d) = \frac{4}{3} k_0^2$, $z_* = \pi(8 - 3\sqrt{3})/12$, Taylor expansions of $\mathcal{Z}, N_0(k_0, 0), c_{0, *}$, and 128-bit `arb` enclosures $z_* \in (0.734045579217, 0.734045579218)$, $\mathcal{Z}(\frac{1}{2}) \in (\frac{44}{100}, \frac{45}{100})$, and $\mathcal{Z}(1) \in (\frac{66}{100}, \frac{67}{100})$.
3. *Section 3 of `verify.py`:* The $f'(z)$ identity (3.9), $x$-averaged Reynolds-stress curl, $(E_0/U^3)'$ identity (3.12), general two-dimensional Rellich identity (3.8), Lemma 3.1 momentum/divergence and $\mathbf{v}_n$ decompositions, $K \coth K \le 1 + \frac{1}{3} K^2$ power-series coefficients, Riccati subsolution $\ell_K$, and Liouville streamline-flux identity.
4. *Section 4 of `verify.py`:* At $r = \frac{4}{5}$, exact rationals $g_0 = \frac{819}{2419}$, $\hat{T}_0 = \frac{400}{2419}$, exhaustive enumeration of $(m_1, n_1) \in \mathbb{Z}_{\ge 0}^2$ with $m_1 + n_1$ even and $\hat{K}^2 < 9$, all lower bounds on $L_{\mathrm{full}}$, $\rho_1 = \frac{100}{123} < \frac{21}{25}$, $N_{\mathrm{full}, 0}(2) = \frac{75}{23}$, $L_{\mathrm{full}, 0}(2, 2) = -\frac{102236}{55637}$, $N_{\mathrm{full}, 0}(4) = \frac{75}{167}$, $(v_1, e_1, p_1) = (-\frac{1350}{25559}, -\frac{331875}{4191676}, \frac{19366875}{343717432})$, $|v_1| > \frac{1}{20}$, the Lemma 7.1 two-step formulas, the Green's-identity integrals and independent shallow-water PDE cross-checks for $c_1 = \frac{2275}{3362}$ and $c_2 = \frac{303750}{42964679}$, $\sigma_* = -\frac{24300}{2325869}$, $J_{\mathrm{bif}}^{-1}$ and $\|J_{\mathrm{bif}}^{-1}\|_F^2 = \frac{67197801}{20702500} < 4$, the Brouwer disk and weighted-contraction margins, the $O(\varepsilon^6)$ Reynolds-stress cancellation, the diamond-lattice duality matrix, and all quoted decimal enclosures.

An exploratory three-dimensional Fourier–Chebyshev solver (recorded in `log.md`, not included in `verify.py`) was also run during development as a non-rigorous numerical sanity check on the signs and full-system residuals; no step of the proof relies on it.

### 8.2. References

- [1] Douglas Svensson Seth, Kristoffer Varholm, Erik Wahlén, and Jörg Weber, *Rigidity of symmetric doubly-periodic water waves near shear flows*, Nonlinearity 39 (2026), no. 3, 035015, DOI: `10.1088/1361-6544/ae49d8`; arXiv:2504.20221v1 (28 Apr 2025), https://arxiv.org/abs/2504.20221. (Preprint PDF inspected; publisher PDF returned HTTP 403 and was not accessed.)
- [2] Susanna V. Haziot, Vera Mikyoung Hur, Walter Strauss, J. F. Toland, Erik Wahlén, Samuel Walsh, and Miles H. Wheeler, *Traveling water waves — the ebb and flow of two centuries*, Quarterly of Applied Mathematics 80 (2022), no. 2, 317–401, DOI: `10.1090/qam/1614`; arXiv:2109.09208v1 (19 Sep 2021), https://arxiv.org/abs/2109.09208.
- [3] Douglas S. Seth, Kristoffer Varholm, and Erik Wahlén, *Symmetric doubly periodic gravity-capillary waves with small vorticity*, Advances in Mathematics 447 (2024), 109683, DOI: `10.1016/j.aim.2024.109683`; arXiv:2204.13093v3 (9 Jun 2024; originally 27 Apr 2022), https://arxiv.org/abs/2204.13093.
- [4] Jörg Weber, *On travelling water waves with general vorticity*, Séminaire Laurent Schwartz — EDP et applications, Année 2025–2026, Exposé no. VIII, 1–11 (2026), DOI: `10.5802/slsedp.187`, https://doi.org/10.5802/slsedp.187.
- [5] Dag Nilsson, Erik Wahlén, and Jörg Weber, *Three-dimensional steady Euler flows with irrational invariant tori: non-flat walls and water waves*, arXiv:2612.39691v1 (23 Dec 2026; also listed as aiXiv:2612.10131), https://arxiv.org/abs/2612.39691. *(Unrefereed preprint; cited for context only, not used as a premise.)*
- [6] Bastian Hilder, Giang To, and Erik Wahlén, *Global bifurcation of doubly periodic gravity-capillary waves on Beltrami flows*, arXiv:2607.03282v2 (29 Jul 2026; originally 3 Jul 2026), https://arxiv.org/abs/2607.03282. *(Unrefereed preprint; cited for context only, not used as a premise.)*
- [7] Jian Li and Shaojie Yang, *Hydroelastic waves near shear flows*, arXiv:2609.21778v1 (18 Sep 2026), https://arxiv.org/abs/2609.21778. *(Unrefereed preprint; cited for context only, not used as a premise.)*

*Historical background cited only via [3, ref. 23] (not opened directly):* D. Lortz, *Über die Existenz toroidaler magnetohydrostatischer Gleichgewichte ohne Rotationstransformation*, Z. Angew. Math. Phys. 21 (1970), no. 2, 196–211.
