# Validity of the Cubic Nonlinear Schrödinger Approximation for Two-Dimensional Deep Gravity–Capillary Wave Packets (PC-8276)

## 1. Problem Setup, Nondimensionalization, and Main Results

### 1.1. The free-boundary Euler and Zakharov–Craig–Sulem equations

Consider a two-dimensional inviscid, incompressible, irrotational fluid of constant density $\rho > 0$ and infinite depth occupying the moving domain
$$
\Omega_t = \{(x, y) \in \mathbb{R}^2 : y < \eta(t, x)\}, \qquad \Gamma_t = \{(x, y) \in \mathbb{R}^2 : y = \eta(t, x)\},
$$
subject to gravitational acceleration $g > 0$ and surface tension $\sigma > 0$. The velocity field $V = (V_1, V_2) : \overline{\Omega_t} \to \mathbb{R}^2$, pressure $p : \overline{\Omega_t} \to \mathbb{R}$, and free-surface elevation $\eta : \mathbb{R} \to \mathbb{R}$ satisfy the free-boundary Euler system
$$
\begin{cases}
\rho (V_t + (V \cdot \nabla) V) = -\nabla p + (0, -\rho g)^{\mathsf{T}}, \quad \nabla \cdot V = 0, \quad \partial_x V_2 - \partial_y V_1 = 0 & \text{in } \Omega_t, \\
\partial_t \eta = V_2 - (\partial_x \eta) V_1, \quad p = -\sigma \partial_x \!\left(\dfrac{\partial_x \eta}{\sqrt{1 + (\partial_x \eta)^2}}\right) & \text{on } \Gamma_t, \\
V(t, x, y) \to 0 \quad \text{as } |(x, y)| \to \infty \text{ in } \overline{\Omega_t}, \qquad V(t, \cdot) \in L^2(\Omega_t).
\end{cases}
\tag{1.1}
$$
For a potential flow $V = \nabla \phi$ with $\Delta \phi = 0$ in $\Omega_t$, $\nabla \phi \in L^2(\Omega_t)$, and boundary trace $\psi(t, x) := \phi(t, x, \eta(t, x))$, the Dirichlet–Neumann operator is defined by
$$
(G(\eta)\psi)(t, x) := (\partial_y \phi)(t, x, \eta(t, x)) - (\partial_x \eta)(t, x)\, (\partial_x \phi)(t, x, \eta(t, x)),
$$
where $\phi(t, \cdot) \in C^2(\Omega_t) \cap C^1(\overline{\Omega_t})$ is the unique harmonic function in $\Omega_t$ with $\phi|_{\Gamma_t} = \psi$ and $\nabla \phi \in L^2(\Omega_t)$ (uniqueness is proved in Lemma 2.4 below). Recovering the pressure via Bernoulli's law $p = -\rho(\partial_t \phi + \frac{1}{2}|\nabla \phi|^2 + g y)$ reduces (1.1) to the Zakharov–Craig–Sulem system
$$
\begin{cases}
\partial_t \eta - G(\eta)\psi = 0, \\
\partial_t \psi + g \eta - \dfrac{\sigma}{\rho} \partial_x \!\left(\dfrac{\partial_x \eta}{\sqrt{1 + (\partial_x \eta)^2}}\right) + \dfrac{1}{2} (\partial_x \psi)^2 - \dfrac{\big((\partial_x \eta)(\partial_x \psi) + G(\eta)\psi\big)^2}{2\big(1 + (\partial_x \eta)^2\big)} = 0.
\end{cases}
\tag{1.2}
$$
Linearizing (1.2) about $(\eta, \psi) = (0, 0)$ yields $\partial_t \eta = |D|\psi$, $\partial_t \psi = -(g - \frac{\sigma}{\rho}\partial_x^2)\eta$, with dispersion relation
$$
\omega(k) = \sqrt{g |k| + \frac{\sigma}{\rho} |k|^3}, \qquad k \in \mathbb{R}.
\tag{1.3}
$$

Fix a carrier wavenumber $k_0 > 0$ and introduce the dimensionless carrier Bond number
$$
\beta := \frac{\sigma k_0^2}{\rho g} > 0.
\tag{1.4}
$$
Setting $\omega_0 := \omega(k_0)$ and $c_g := \omega'(k_0)$, direct differentiation gives
$$
\omega_0 = \sqrt{g k_0 (1 + \beta)}, \qquad
\omega'(k_0) = \frac{1 + 3\beta}{2(1 + \beta)} \frac{\omega_0}{k_0}, \qquad
\omega''(k_0) = \frac{3\beta^2 + 6\beta - 1}{4(1 + \beta)^2} \frac{\omega_0}{k_0^2}.
\tag{1.5}
$$
In particular, $\omega''(k_0)$ vanishes at the unique positive value $\beta_0 := \frac{2}{\sqrt{3}} - 1 \in (\frac{1547}{10000}, \frac{1548}{10000})$, is negative on $(0, \beta_0)$, and is positive on $(\beta_0, \infty)$.

For a small dimensionless amplitude parameter $\varepsilon > 0$, define the slow variables $X = \varepsilon(x - \omega'(k_0) t)$ and $T = \varepsilon^2 t$, and, for $\beta \neq \frac{1}{2}$, consider the scalar cubic nonlinear Schrödinger (NLS) equation
$$
i A_T + \frac{1}{2} \omega''(k_0) A_{XX} + \nu |A|^2 A = 0, \qquad
\nu := -\frac{\omega_0 k_0^2 (8 + \beta + 2\beta^2)}{4(1 + \beta)(1 - 2\beta)}.
\tag{1.6}
$$
Following the complex-conjugate carrier convention of Düll [1, 2] (in which (1.6) reads $A_T = \frac{i}{2}\omega''(k_0) A_{XX} + i \nu |A|^2 A$), the leading-order reconstructed surface elevation, boundary velocity potential, and boundary velocity trace are
$$
\begin{aligned}
\eta_{\mathrm{NLS}}(t, x) &:= \varepsilon \Big( A(X, T) e^{i(k_0 x - \omega_0 t)} + \overline{A(X, T)} e^{-i(k_0 x - \omega_0 t)} \Big), \\
\psi_{\mathrm{NLS}}(t, x) &:= \varepsilon \frac{\omega_0}{k_0} \Big( -i A(X, T) e^{i(k_0 x - \omega_0 t)} + i \overline{A(X, T)} e^{-i(k_0 x - \omega_0 t)} \Big), \\
V_{\mathrm{NLS}}(t, x) &:= \varepsilon \omega_0 \left( \begin{pmatrix} 1 \\ -i \end{pmatrix} A(X, T) e^{i(k_0 x - \omega_0 t)} + \begin{pmatrix} 1 \\ i \end{pmatrix} \overline{A(X, T)} e^{-i(k_0 x - \omega_0 t)} \right).
\end{aligned}
\tag{1.7}
$$
(Under the alternative normalization $\eta_{\mathrm{NLS}}(t, x) = \varepsilon \operatorname{Re}(\widetilde{A}(X, T) e^{i(k_0 x - \omega_0 t)})$, setting $\widetilde{A} = 2A$ replaces $\nu$ by $\nu/4 = -\frac{\omega_0 k_0^2(8 + \beta + 2\beta^2)}{16(1+\beta)(1-2\beta)}$ and leaves all statements below unchanged. Note the consistency limits $\nu \to -2\omega_0 k_0^2$ as $\beta \to 0^+$ and $\nu / (\omega_0 k_0^2) \to +\frac{1}{4}$ as $\beta \to \infty$.)

### 1.2. Main results

Unlike finite depth (where a large-Bond-number regime $b > b_1(k_0)$ has no three-wave resonances with the carrier apart from $k \in \{0, \pm k_0\}$ [2]), in infinite depth $\omega(k) \sim \sqrt{g|k|}$ is strictly sublinear near $k = 0$ while $\omega(k) \sim \sqrt{\sigma/\rho}\,|k|^{3/2}$ is strictly superlinear at infinity. Consequently, for **every** $\beta > 0$ there is a nontrivial sum-type three-wave resonance $\omega(k_*) = \omega(k_* - k_0) + \omega(k_0)$ with $k_* > k_0$; moreover, for **every** $\beta \ge 2$ there is an additional subharmonic decay resonance $\omega(k_0) = \omega(k_1) + \omega(k_0 - k_1)$ with $0 < k_1 < k_0$. Our two main theorems justify (1.6) across all $\beta \in (0, \infty) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$: for general Sobolev envelopes on $(0, 2) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$, and for spatially localized envelopes on $[2, \infty)$.

**Theorem 1.1 (Validity in the triad-stable regime, unweighted Sobolev envelopes).**
*Let $g, \rho, \sigma, k_0 > 0$ be such that*
$$
\beta = \frac{\sigma k_0^2}{\rho g} \in (0, 2) \setminus \left\{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\right\}.
\tag{1.8}
$$
*Let $s \ge 8$ be an integer, set $s_A := s + 11$, and let $T_0, C_0, C_1 > 0$. Then there exist $\varepsilon_0 > 0$ and $C > 0$, depending only on $(g, \rho, \sigma, k_0, s, T_0, C_0, C_1)$, such that the following holds. For every solution $A \in C([0, T_0]; H^{s_A}(\mathbb{R}; \mathbb{C}))$ of (1.6) satisfying*
$$
\sup_{T \in [0, T_0]} \|A(\cdot, T)\|_{H^{s_A}(\mathbb{R})} \le C_0
\tag{1.9}
$$
*and every $\varepsilon \in (0, \varepsilon_0)$, there exists an explicitly constructed smooth well-prepared initial pair $(\eta_0^\varepsilon, \psi_0^\varepsilon) \in H^\infty(\mathbb{R}; \mathbb{R})^2$ (depending only on $A(\cdot, 0)$, $\varepsilon$, and the physical parameters) satisfying*
$$
\|\eta_0^\varepsilon - \eta_{\mathrm{NLS}}(0)\|_{H^{s+1}} + \|\psi_0^\varepsilon - \psi_{\mathrm{NLS}}(0)\|_{H^{s+1}} \le C \varepsilon^{3/2}, \qquad
\|\eta_0^\varepsilon - \eta_{\mathrm{NLS}}(0)\|_{W^{s,\infty}} + \|\psi_0^\varepsilon - \psi_{\mathrm{NLS}}(0)\|_{W^{s,\infty}} \le C \varepsilon^2,
\tag{1.10}
$$
*such that for every initial datum $(\eta_0, \psi_0) \in H^{s+1}(\mathbb{R}; \mathbb{R})^2$ with*
$$
\|\eta_0 - \eta_0^\varepsilon\|_{H^{s+1}(\mathbb{R})} + \|\psi_0 - \psi_0^\varepsilon\|_{H^{s+1}(\mathbb{R})} \le C_1 \varepsilon^{5/2},
\tag{1.11}
$$
*the Cauchy problem for (1.2) with $(\eta, \psi)|_{t=0} = (\eta_0, \psi_0)$ admits a unique solution*
$$
(\eta, \psi) \in C\big([0, T_0 \varepsilon^{-2}]; H^s(\mathbb{R}; \mathbb{R})^2\big) \cap C^1\big([0, T_0 \varepsilon^{-2}]; H^{s-2}(\mathbb{R}; \mathbb{R})^2\big)
$$
*(unique among solutions of (1.2) in $C([0, T_0 \varepsilon^{-2}]; H^s(\mathbb{R}; \mathbb{R})^2)$ satisfying (1.2) in $\mathcal{D}'((0, T_0 \varepsilon^{-2}); H^{s-2})$), which generates via its harmonic potential $\phi$ a classical solution $(\eta, V, p)$ of the free-boundary Euler system (1.1) on $[0, T_0 \varepsilon^{-2}]$ with $V|_{\Gamma_t}(x) := V(t, x, \eta(t, x))$, and satisfies*
$$
\sup_{t \in [0, T_0 \varepsilon^{-2}]} \Big( \|\eta(t) - \eta_{\mathrm{NLS}}(t)\|_{H^s} + \|\partial_x(\psi(t) - \psi_{\mathrm{NLS}}(t))\|_{H^{s-1}} + \|V|_{\Gamma_t} - V_{\mathrm{NLS}}(t)\|_{H^{s-1}} \Big) \le C \varepsilon^{3/2},
\tag{1.12}
$$
$$
\sup_{t \in [0, T_0 \varepsilon^{-2}]} \Big( \|\eta(t) - \eta_{\mathrm{NLS}}(t)\|_{W^{s-1,\infty}} + \|\psi(t) - \psi_{\mathrm{NLS}}(t)\|_{W^{s-1,\infty}} + \|V|_{\Gamma_t} - V_{\mathrm{NLS}}(t)\|_{W^{s-2,\infty}} \Big) \le C \varepsilon^2.
\tag{1.13}
$$

**Theorem 1.2 (Validity in the subharmonic-decay regime, spatially localized envelopes).**
*Let $g, \rho, \sigma, k_0 > 0$ be such that $\beta = \frac{\sigma k_0^2}{\rho g} \ge 2$. Let $s \ge 8$ be an integer, $s_A := s + 11$, and $T_0, C_0, C_1 > 0$. Then there exist $\varepsilon_0 > 0$ and $C > 0$, depending only on $(g, \rho, \sigma, k_0, s, T_0, C_0, C_1)$, such that for every solution $A \in C([0, T_0]; H^{s_A}(\mathbb{R}; \mathbb{C}))$ of (1.6) satisfying (1.9) together with the spatial-localization bound*
$$
\sup_{T \in [0, T_0]} \|(1 + X^2) A(\cdot, T)\|_{L^\infty(\mathbb{R})} \le C_0,
\tag{1.14}
$$
*and every $\varepsilon \in (0, \varepsilon_0)$, all conclusions of Theorem 1.1 hold verbatim, including (1.10)–(1.13).*

Note that for a nontrivial envelope $A$, $\|\eta_{\mathrm{NLS}}(t)\|_{L^\infty} \asymp \varepsilon$ and $\|\eta_{\mathrm{NLS}}(t)\|_{H^s} \asymp \varepsilon^{1/2}$; thus both (1.12) and (1.13) yield errors strictly smaller than the leading $O(\varepsilon)$ surface amplitude (in fact $O(\varepsilon^{3/2})$ in $H^s$, which already embeds into $W^{s-1,\infty}$, and the sharp $O(\varepsilon^2)$ in $W^{s-1,\infty}$). Moreover, (1.10) ensures that the well-prepared family actually lies within $O(\varepsilon^{3/2})$ in $H^{s+1}$ and $O(\varepsilon^2)$ in $W^{s,\infty}$ of the leading packet at $t = 0$.

**Proposition 1.3 (Resonance classification and non-degeneracy of resonant couplings).**
*Let $\beta > 0$ and write $\omega_\beta(\kappa) := \sqrt{|\kappa| + \beta |\kappa|^3}$ (the nondimensionalized dispersion at $k_0 = 1$).*
1. *(Harmonic resonances.) For every integer $j \ge 2$, $\omega_\beta(j)^2 - j^2 \omega_\beta(1)^2 = j(j - 1)(\beta j - 1)$, so $\omega_\beta(j) = j \omega_\beta(1)$ if and only if $\beta = 1/j$. At the second-harmonic Wilton-ripple value $\beta = \frac{1}{2}$, the coefficient $\nu$ in (1.6) has a simple pole (since $8 + \beta + 2\beta^2 = 9$ at $\beta = \frac{1}{2}$), and the resonant second-harmonic quadratic forcing is strictly nonzero for every $A \neq 0$ (in nondimensionalized Eulerian variables, $-\frac{3}{2} A^2 e^{2i(x - \omega_0 t)}$ on the right-hand side of $\partial_t \psi + (1 - \beta \partial_x^2)\eta = \cdots$ and $0$ on the right-hand side of $\partial_t \eta - |D|\psi = \cdots$, lying outside the range of the resonant linear operator; in holomorphic variables, $K_{2,2} = \frac{3}{4} B_1^2 \neq 0$, where $B_1 = 2 i \bar A$).*
2. *(Sum three-wave resonance.) For every $\beta > 0$, the equation $\omega_\beta(\kappa) = \omega_\beta(\kappa - 1) + \omega_\beta(1)$ on $\mathbb{R}$ has precisely two roots: the trivial root $\kappa = 1$ and a unique nontrivial root $\kappa_*(\beta) \in (1, 2 + \beta^{-1})$, with $\kappa_*(\beta) = 2$ if and only if $\beta = \frac{1}{2}$ (and $\kappa_*(\beta) > 2$ for $\beta < \frac{1}{2}$, $\kappa_*(\beta) \in (1, 2)$ for $\beta > \frac{1}{2}$). By the substitution $\kappa \mapsto 1 - \kappa$, $\omega_\beta(\kappa - 1) = \omega_\beta(\kappa) + \omega_\beta(1)$ has precisely the roots $\kappa = 0$ and $\kappa = 1 - \kappa_*(\beta)$. The Zakharov interaction kernel (5.6) satisfies $K_1(\kappa_*(\beta), 1) > 0$, and the associated linearized two-mode sum-triad system about a constant carrier amplitude $a_0 \in \mathbb{C}$ is elliptic with purely imaginary eigenvalues $\pm i K_1(\kappa_*(\beta), 1) |a_0|$.*
3. *(Subharmonic decay resonance.) The equation $\omega_\beta(\kappa) + \omega_\beta(1 - \kappa) = \omega_\beta(1)$ has no roots outside $[0, 1]$ and always has the trivial roots $\kappa = 0, 1$. On $(0, 1)$:*
   - *if $\beta \in (0, 2)$, it has no roots and $\omega_\beta(\kappa) + \omega_\beta(1 - \kappa) > \omega_\beta(1)$ for all $\kappa \in (0, 1)$;*
   - *if $\beta = 2$, it has the unique root $x_*(2) = \frac{1}{2}$;*
   - *if $\beta > 2$, it has precisely two roots $x_*(\beta) \in (0, \frac{1}{2})$ and $1 - x_*(\beta) \in (\frac{1}{2}, 1)$, given by $x_*(\beta) = \frac{1}{2}\big(1 - \sqrt{1 - 4 p_*(\beta)}\big)$ with $p_*(\beta) = \frac{9\beta + 8 - \sqrt{\beta(81\beta + 80)}}{8\beta} \in (0, \frac{1}{4})$.*

   *For every $\beta \ge 2$, the Zakharov decay kernel (5.6) satisfies $K_2(x_*(\beta), 1) > 0$, so the linearized two-mode decay-triad system (or, at $\beta = 2$, the degenerate single-mode system $i c_t = K_2(\frac{1}{2}, 1) a_0 \bar c$) about a constant carrier $a_0 \neq 0$ is hyperbolic with real eigenvalues $\pm K_2(x_*(\beta), 1)|a_0|$ (parametric amplification on the $O(\varepsilon^{-1})$ scale for an unlocalized pump). Nevertheless, the resonant roots are strictly ordered as $0 < \kappa_*(\beta) - 1 < x_*(\beta) \le 1 - x_*(\beta) < 1 < \kappa_*(\beta)$, and both daughter group velocities are strictly smaller than the carrier group velocity:*
   $$
   \omega_\beta'(x_*(\beta)) \le \omega_\beta'(1 - x_*(\beta)) < \omega_\beta'(1).
   \tag{1.15}
   $$
4. *(Remaining branch.) $\omega_\beta(\kappa) + \omega_\beta(\kappa - 1) + \omega_\beta(1) \ge \omega_\beta(1) > 0$ for all $\kappa \in \mathbb{R}$.*

**Lemma 1.4 (Persistence of spatial localization for NLS).**
*Let $\beta \neq \frac{1}{2}$, $T_0 > 0$, and let $A \in C([0, T_0]; H^4(\mathbb{R}; \mathbb{C}))$ solve (1.6). If $(1 + X^2) A(\cdot, 0) \in H^2(\mathbb{R}; \mathbb{C})$, then $\sup_{T \in [0, T_0]} \|(1 + X^2) A(\cdot, T)\|_{H^1(\mathbb{R})} < \infty$, and hence (1.14) holds for a finite constant $C_0$. In particular, for every $\beta > \frac{1}{2}$ (where $\omega''(k_0) > 0$ and $\nu > 0$), the bright-soliton family $A(X, T) = a \operatorname{sech}\!\big(a \sqrt{\nu / \omega''(k_0)}\, X\big) e^{i \frac{1}{2} \nu a^2 T}$ ($a > 0$) satisfies both (1.9) and (1.14) for every $s_A$ and $T_0$.*

**Remark 1.5 (Context, scope, and limitations).**
- *Relation to prior work.* Düll's survey [1] posed the rigorous justification of the NLS approximation for water waves with surface tension as an open problem. Without surface tension ($\sigma = 0$), validity was proved in infinite depth by Totz and Wu [3] (2D), Totz [4] (3D), and Ifrim and Tataru [7] (2D, holomorphic coordinates), and in finite depth by Düll, Schneider, and Wayne [5] (quoted in [1]). With surface tension in *finite* depth, Düll [2, Theorem 1.1] proved an $O(\varepsilon^{3/2})$ Sobolev estimate on $[0, T_0 \varepsilon^{-2}]$ excluding an interval $[b_0, b_1] \subset (0, \frac{1}{3})$ containing the unstable subharmonic-decay values, the Benney–Roskes resonance $\lim_{k \to 0^\pm} \omega'(k) = \omega'(k_0)$, zero dispersion $\omega''(k_0) = 0$, and harmonic resonances $\omega(m k_0) = m \omega(k_0)$ for $m \in \{2, 3, 4, 5\}$. Our proof adapts the holomorphic gravity–capillary formulation and high-frequency quasilinear modified energy of Ifrim and Tataru [6] (originally for pure capillary waves, $g = 0$; here we derive and verify all coefficients independently with gravity retained, including the gravity correction in $\Phi_3$ and $c_2 = \frac{8n-2}{3}$), combined with a canonical Zakharov wave-action energy at low frequencies, a convective-stability exponential weight for $\beta \ge 2$, and a self-contained fourth-order parabolic regularization for existence and continuation.
- *Zero dispersion and Benney–Roskes.* Because $\omega'(0^+) = +\infty$ in infinite depth, there is no Benney–Roskes mean-flow resonance, and the $k = 0$ singularity of the three-wave denominator is $\asymp |k|^{1/2}$, which is cancelled directly by the Zakharov null structure without any singular low-frequency weight or trilinear normal form. Moreover, the zero-dispersion value $\beta_0 = \frac{2}{\sqrt{3}} - 1$ is *included* in Theorem 1.1: the proof never divides by $\omega''(k_0)$ (at $\beta = \beta_0$, (1.6) reduces to the degenerate ODE $i A_T + \nu |A|^2 A = 0$, which remains valid on $[0, T_0 \varepsilon^{-2}]$ with third-order dispersion contributing at $O(\varepsilon^4)$).
- *Uniqueness class.* Our proof of existence, continuation, and uniqueness in $C([0, T_0 \varepsilon^{-2}]; H^s \times H^s)$ is completely self-contained. (In fact, since $s - \frac{1}{2} > \frac{5}{2}$, the uniqueness theorem of Alazard, Burq, and Zuily [8, Theorem 1.1 and Section 6.2, Lemma 6.4]—after rescaling $\psi$ and $t$ to set the surface-tension coefficient to $1$ and taking $\Omega_2 = \mathbb{R}^2$—extends uniqueness to $C([0, T_0 \varepsilon^{-2}]; H^s \times H^{s-1/2})$ for the variational formulation of (1.2); we do not rely on [8] for any step of our proof.)
- *Left-moving carriers.* Replacing $x \mapsto -x$ immediately yields the identical results for left-moving carriers $e^{i(k_0 x + \omega_0 t)}$ with $X = \varepsilon(x + \omega'(k_0) t)$.
- *Explicit limitations (not claimed).* (a) At $\beta = \frac{1}{2}$, (1.6) itself is singular (Proposition 1.3(1)); the two isolated higher-harmonic Wilton-ripple points $\beta = \frac{1}{3}$ and $\beta = \frac{1}{4}$ are excluded so that the $j = 3, 4$ linear operators $M_j$ are invertible in our quartic-order ansatz, and we leave validity at $\beta \in \{\frac{1}{3}, \frac{1}{4}\}$ open (we do not claim failure there). (b) For $\beta \ge 2$, we leave open whether validity holds for general $A \in H^{s_A}(\mathbb{R})$ without a spatial decay condition such as (1.14). (c) The constants $\varepsilon_0$ and $C$ depend on the fixed $\beta > 0$ ($\varepsilon_0$ may shrink to $0$ and $C$ may blow up as $\beta \to 0^+$, $\beta \to \infty$, or $\beta \to \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$, and in Theorem 1.1 as $\beta \to 2^-$); uniformity in the zero-surface-tension limit $\beta \to 0^+$ is not claimed. (d) Initial data are assumed well-prepared within $O(\varepsilon^{5/2})$ of $(\eta_0^\varepsilon, \psi_0^\varepsilon)$ in $H^{s+1} \times H^{s+1}$ (so that quadratic error-error interactions are $O(\varepsilon^{5/2}) \ll \varepsilon^2$). (e) Note that in (1.12) the potential $\psi$ is controlled via $\partial_x \psi$ in $H^{s-1}$ and via (1.13) in $W^{s-1,\infty}$ (we also obtain $\|\psi - \psi_{\mathrm{NLS}}\|_{L^2} \le C \varepsilon^{1/2}$).

### 1.3. Nondimensionalization

Introduce dimensionless variables (temporarily marked with tildes):
$$
\tilde x = k_0 x, \quad \tilde y = k_0 y, \quad \tilde t = (g k_0)^{1/2} t, \quad
\tilde \eta = k_0 \eta, \quad \tilde \phi = g^{-1/2} k_0^{3/2} \phi, \quad \tilde \psi = g^{-1/2} k_0^{3/2} \psi,
$$
$$
\tilde V = (g / k_0)^{-1/2} V, \quad \tilde p = (\rho g k_0^{-1})^{-1} p, \quad
\tilde X = k_0 X, \quad \tilde T = (g k_0)^{1/2} T, \quad \tilde A(\tilde X, \tilde T) = k_0 A(X, T).
$$
Then (1.1)–(1.2) hold in the tilde variables with $g = \rho = k_0 = 1$ and $\sigma = \beta = \frac{\sigma k_0^2}{\rho g} > 0$, $\tilde \omega(\tilde k) = \sqrt{|\tilde k| + \beta |\tilde k|^3}$, $\tilde X = \varepsilon(\tilde x - \tilde \omega'(1) \tilde t)$, $\tilde T = \varepsilon^2 \tilde t$, and $\tilde A$ solves (1.6) on $[0, \tilde T_0]$ ($\tilde T_0 = (g k_0)^{1/2} T_0$) with
$$
\tilde \nu = (g k_0)^{-1/2} k_0^{-2} \nu = -\frac{8 + \beta + 2\beta^2}{4\sqrt{1 + \beta}\,(1 - 2\beta)} = \frac{8 + \beta + 2\beta^2}{4\sqrt{1 + \beta}\,(2\beta - 1)}.
$$
Because $1 + \tilde X^2 \le \max(1, k_0^2)(1 + X^2)$ and all $H^r$ and $W^{r,\infty}$ norms scale by positive constants depending only on $(g, k_0, r)$, it suffices to prove Theorems 1.1 and 1.2 and Lemma 1.4 in the nondimensionalized setting $g = \rho = k_0 = 1$, $\sigma = \beta > 0$. Dropping tildes, from Section 2 onward we write
$$
\omega(k) = \sqrt{|k| + \beta |k|^3}, \qquad \omega_0 = \sqrt{1 + \beta}, \qquad c_g = \frac{1 + 3\beta}{2\omega_0}, \qquad \omega_2 = \omega''(1) = \frac{3\beta^2 + 6\beta - 1}{4\omega_0^3},
$$
and fix an integer $s \ge 8$, setting $n := s + 1 \ge 9$ and $s_A := s + 11 = n + 10$. (In Lemma 6.3 we briefly display $g = 1$ explicitly as $g$ when tracking the gravity contribution.)

---

## 2. Function Spaces, Wiener-Algebra Estimates, and Holomorphic Formulation

### 2.1. Fourier conventions and function spaces

For $f \in \mathcal{S}(\mathbb{R})$ we use the Fourier transform
$$
\hat f(\xi) = \int_{\mathbb{R}} f(\alpha) e^{-i\xi\alpha} \, d\alpha, \qquad
f(\alpha) = \int_{\mathbb{R}} \hat f(\xi) e^{i\xi\alpha} \, \frac{d\xi}{2\pi},
$$
so that $\widehat{fg}(\xi) = \int_{\mathbb{R}} \hat f(\xi - \eta) \hat g(\eta) \frac{d\eta}{2\pi}$, $\int_{\mathbb{R}} f \bar g \, d\alpha = \int_{\mathbb{R}} \hat f(\xi) \overline{\hat g(\xi)} \frac{d\xi}{2\pi}$, and $\widehat{\bar f}(\xi) = \overline{\hat f(-\xi)}$. Define the Fourier multipliers $D = -i\partial_\alpha$, $H$, $|D|$, $P$, and $\bar P$ by
$$
\widehat{H f}(\xi) = -i \operatorname{sgn}(\xi) \hat f(\xi), \qquad
\widehat{|D| f}(\xi) = |\xi| \hat f(\xi), \qquad
\widehat{P f}(\xi) = \mathbf{1}_{(-\infty, 0)}(\xi) \hat f(\xi), \qquad
\widehat{\bar P f}(\xi) = \mathbf{1}_{(0, \infty)}(\xi) \hat f(\xi),
$$
with $\operatorname{sgn}(0) = 0$ (the singleton $\{0\}$ has Lebesgue measure zero). Thus on $L^2(\mathbb{R})$, $|D| = H \partial_\alpha$, $H^2 = -I$, $P = \frac{1}{2}(I - i H)$, $\bar P = \frac{1}{2}(I + i H) = I - P$, and $\overline{P f} = \bar P \bar f$. For every real-valued $f \in L^2(\mathbb{R})$, $H f$ is real-valued, so
$$
\operatorname{Re}(2 P f) = f, \qquad \operatorname{Im}(2 i P f) = f.
\tag{2.1}
$$
Set $L^2_- := P L^2(\mathbb{R}; \mathbb{C})$ and $L^2_+ := \bar P L^2(\mathbb{R}; \mathbb{C})$. For any $f = u + i v \in L^2_-$ ($u, v$ real), $P f = f$ gives $H f = i f$, i.e., $H u = -v$ and $H v = u$, and consequently $f = 2 P u = 2 i P v$.

For $r \in \mathbb{R}$, define the Sobolev norm (equivalent to the standard $(1 + \xi^2)^{r/2}$ norm, since $1 + \xi^2 \le (1 + |\xi|)^2 \le 2(1 + \xi^2)$) and, for $r \ge 0$, the homogeneous Sobolev and weighted Wiener-algebra norms:
$$
\|f\|_{H^r} := \left( \int_{\mathbb{R}} (1 + |\xi|)^{2r} |\hat f(\xi)|^2 \, \frac{d\xi}{2\pi} \right)^{1/2}, \quad
\|f\|_{\dot H^r} := \left( \int_{\mathbb{R}} |\xi|^{2r} |\hat f(\xi)|^2 \, \frac{d\xi}{2\pi} \right)^{1/2}, \quad
\|f\|_{\mathcal{A}^r} := \int_{\mathbb{R}} (1 + |\xi|)^r |\hat f(\xi)| \, \frac{d\xi}{2\pi}.
$$
Let $H^r_- := \{f \in H^r(\mathbb{R}; \mathbb{C}) : \operatorname{supp} \hat f \subset (-\infty, 0]\}$, $X_m := H^m_- \times H^{m-1/2}_-$, and for an integer $m \ge 4$ define the error norm
$$
\|(w, q)\|_{\mathcal{H}^m} := \|w\|_{H^m} + \|q\|_{\dot H^{1/2}} + \|q_\alpha\|_{H^{m-3/2}}.
\tag{2.2}
$$
For $f \in H^k$ ($k \in \mathbb{N}_0$) we also write $f^{(k)} := \partial_\alpha^k f$, and $\|f\|_{W^{k,\infty}} := \sum_{j=0}^k \|f^{(j)}\|_{L^\infty}$.

**Lemma 2.1 (Wiener-algebra, tame product, Szegő, and composition bounds).**
1. *For all $r \ge 0$ and $k \in \mathbb{N}_0$ with $k \le r$: $\|f^{(k)}\|_{L^\infty} \le \|f\|_{\mathcal{A}^r}$, $\|f\|_{\mathcal{A}^r} \le \pi^{-1/2} \|f\|_{H^{r+1}}$, and $\|P f\|_{\mathcal{A}^r}, \|\bar P f\|_{\mathcal{A}^r}, \|H f\|_{\mathcal{A}^r}, \|\bar f\|_{\mathcal{A}^r} \le \|f\|_{\mathcal{A}^r}$. For any $r \in \mathbb{R}$, $\|P f\|_{H^r}, \|\bar P f\|_{H^r} \le \|f\|_{H^r}$, and $|\int_{\mathbb{R}} f \bar g \, d\alpha| \le \|f\|_{H^r} \|g\|_{H^{-r}}$.*
2. *For all $r \ge 0$, $\|f g\|_{\mathcal{A}^r} \le \|f\|_{\mathcal{A}^r} \|g\|_{\mathcal{A}^r}$. For all $r \in \mathbb{R}$, $\|f g\|_{H^r} \le \|f\|_{\mathcal{A}^{|r|}} \|g\|_{H^r}$. If $f, g \in L^2_- \cap \mathcal{A}^0$, then $f g \in L^2_-$.*
3. *For all $r \ge 0$ and integers $j \ge 1$, $\|f_1 \cdots f_j\|_{H^r} \le j^r \sum_{i=1}^j \|f_i\|_{H^r} \prod_{l \neq i} \|f_l\|_{\mathcal{A}^0}$ and $\|f_1 \cdots f_j\|_{\mathcal{A}^r} \le j^r \sum_{i=1}^j \|f_i\|_{\mathcal{A}^r} \prod_{l \neq i} \|f_l\|_{\mathcal{A}^0}$. In particular, $\|f^j\|_{H^r} \le j^{r+1} \|f\|_{\mathcal{A}^0}^{j-1} \|f\|_{H^r}$ and $\|f^j\|_{\mathcal{A}^r} \le j^{r+1} \|f\|_{\mathcal{A}^0}^{j-1} \|f\|_{\mathcal{A}^r}$. Moreover, for integers $0 \le a_1 \le j \le b_1 \le k$ and any $\sigma \ge 0$,*
   $$
   \|f^{(j)} g^{(k-j)}\|_{H^\sigma} \le \|f\|_{H^{b_1 + \sigma}} \|g\|_{\mathcal{A}^{k - b_1 + \sigma}} + \|f\|_{\mathcal{A}^{a_1 + \sigma}} \|g\|_{H^{k - a_1 + \sigma}}.
   \tag{2.3}
   $$
4. *(Szegő derivative shift.) For $h \in L^2_-$ and $\bar g \in L^2_+$ (whenever the right-hand sides are finite) and any $\sigma, \ell \ge 0$,*
   $$
   \|\bar P[h \bar g]\|_{H^\sigma} \le \|h\|_{H^{-\ell}} \|\bar g\|_{\mathcal{A}^{\sigma + \ell}}, \qquad
   \|\bar P[h \bar g]\|_{H^\sigma} \le \|h\|_{\mathcal{A}^0} \|\bar g\|_{H^\sigma},
   \tag{2.4}
   $$
   $$
   \|P[h \bar g]\|_{H^\sigma} \le \|h\|_{\mathcal{A}^{\sigma + \ell}} \|\bar g\|_{H^{-\ell}}, \qquad
   \|P[h \bar g]\|_{H^\sigma} \le \|h\|_{H^\sigma} \|\bar g\|_{\mathcal{A}^0}.
   \tag{2.5}
   $$
5. *(Bilinear multipliers.) Let $m : \mathbb{R}^2 \to \mathbb{C}$ be measurable with $|m(k, q)| \le M$ a.e., and let $\tau_1, \tau_2 \in \{+1, -1\}$. Then the operator $\widehat{T(a, g)}(k) := \int_{\mathbb{R}} m(k, q) \hat a(q) \hat g(\tau_1 k + \tau_2 q) \frac{dq}{2\pi}$ satisfies $\|T(a, g)\|_{L^2} \le M \|a\|_{\mathcal{A}^0} \|g\|_{L^2}$, and hence $\big|\iint m(k, q) \hat a(q) \overline{\hat f(k)} \hat g(\tau_1 k + \tau_2 q) \frac{dk\,dq}{(2\pi)^2}\big| \le M \|a\|_{\mathcal{A}^0} \|f\|_{L^2} \|g\|_{L^2}$.*
6. *(Slow-weight commutators.) Let $m \in C_c^\infty(\mathbb{R})$ with inverse Fourier transform $\check m(z) = \int_{\mathbb{R}} m(\xi) e^{i\xi z} \frac{d\xi}{2\pi} \in \mathcal{S}(\mathbb{R})$, and let $\Lambda \in C^2(\mathbb{R})$ have bounded derivatives $\Lambda, \Lambda', \Lambda''$. Then for all $f \in L^2(\mathbb{R})$,*
   $$
   \|[m(D), \Lambda] f\|_{L^2} \le \|z \check m\|_{L^1} \|\Lambda'\|_{L^\infty} \|f\|_{L^2}, \qquad
   \|[i m(D), \Lambda] f - \Lambda' m'(D) f\|_{L^2} \le \frac{1}{2} \|z^2 \check m\|_{L^1} \|\Lambda''\|_{L^\infty} \|f\|_{L^2}.
   \tag{2.6}
   $$
7. *(Analytic composition.) For $\gamma \in \mathbb{R}$, set $\varphi_\gamma(z) := (1 + z)^\gamma - 1 = \sum_{j=1}^\infty \binom{\gamma}{j} z^j$ and $\psi_\gamma(z) := \varphi_\gamma(z) - \gamma z = \sum_{j=2}^\infty \binom{\gamma}{j} z^j$. For any $r \ge 0$ and $\|u\|_{\mathcal{A}^r} \le \frac{1}{2}$, the series converge in $\mathcal{A}^r$ with $\|\varphi_\gamma(u)\|_{\mathcal{A}^r} \le C_\gamma \|u\|_{\mathcal{A}^r}$ and $\|\psi_\gamma(u)\|_{\mathcal{A}^r} \le C_\gamma \|u\|_{\mathcal{A}^r}^2$ (and lie in $L^2_-$ if $u \in L^2_-$). If $u_2 \in \mathcal{A}^r$ and $w \in H^r \cap \mathcal{A}^0$ satisfy $\|u_2\|_{\mathcal{A}^r} + \|w\|_{\mathcal{A}^0} \le \frac{1}{2}$, then*
   $$
   \|\varphi_\gamma(u_2 + w) - \varphi_\gamma(u_2)\|_{H^r} \le C_{\gamma, r} \|w\|_{H^r}, \qquad
   \|\psi_\gamma(u_2 + w) - \psi_\gamma(u_2)\|_{H^r} \le C_{\gamma, r} \big(\|u_2\|_{\mathcal{A}^r} + \|w\|_{\mathcal{A}^0}\big) \|w\|_{H^r}.
   \tag{2.7}
   $$
   *More generally, for $\varphi_{\gamma, \ge d}(z) := \sum_{j=d}^\infty \binom{\gamma}{j} z^j$ ($d \ge 1$) and any $r \ge 0$: if $\|u\|_{\mathcal{A}^0} \le \frac{1}{2}$, then $\|\varphi_{\gamma, \ge d}(u)\|_{H^r} \le C_{\gamma, r, d} \|u\|_{\mathcal{A}^0}^{d-1} \|u\|_{H^r}$ and $\|\varphi_{\gamma, \ge d}(u)\|_{\mathcal{A}^r} \le C_{\gamma, r, d} \|u\|_{\mathcal{A}^0}^{d-1} \|u\|_{\mathcal{A}^r}$; if $u_2 \in \mathcal{A}^r$ and $w \in H^r \cap \mathcal{A}^0$ satisfy $\|u_2\|_{\mathcal{A}^r} + \|w\|_{\mathcal{A}^0} \le \frac{1}{2}$, then $\|\varphi_{\gamma, \ge d}(u_2 + w) - \varphi_{\gamma, \ge d}(u_2)\|_{H^r} \le C_{\gamma, r, d} (\|u_2\|_{\mathcal{A}^r} + \|w\|_{\mathcal{A}^0})^{d-1} \|w\|_{H^r}$; and if $r \ge 1$ and $u_1, u_2 \in H^r$ satisfy $\|u_1\|_{\mathcal{A}^0}, \|u_2\|_{\mathcal{A}^0} \le \frac{1}{2}$, then $\|\varphi_\gamma(u_1) - \varphi_\gamma(u_2)\|_{H^r} \le C_{\gamma, r} (1 + \|u_1\|_{H^r} + \|u_2\|_{H^r}) \|u_1 - u_2\|_{H^r}$.*

*Proof.*
(1) Fourier inversion gives $\|f^{(k)}\|_{L^\infty} \le \|f\|_{\mathcal{A}^r}$. Cauchy–Schwarz and $\int_{\mathbb{R}} (1 + |\xi|)^{-2} \frac{d\xi}{2\pi} = \frac{1}{\pi}$ yield $\|f\|_{\mathcal{A}^r} \le \pi^{-1/2} \|f\|_{H^{r+1}}$. The multiplier and duality bounds follow directly from Plancherel since all symbols have modulus $\le 1$.

(2) For all $\xi, \eta \in \mathbb{R}$, $1 + |\xi| \le 1 + |\xi - \eta| + |\eta| \le (1 + |\xi - \eta|)(1 + |\eta|)$, and swapping $\xi, \eta$ gives $(1 + |\xi|)^r \le (1 + |\xi - \eta|)^{|r|} (1 + |\eta|)^r$ for every $r \in \mathbb{R}$. Young's convolution inequality ($L^1 * L^1 \to L^1$ and $L^1 * L^2 \to L^2$ with respect to $\frac{d\xi}{2\pi}$) gives both bounds. If $\hat f, \hat g$ vanish on $(0, \infty)$, then $\hat f(\xi - \eta) \hat g(\eta) = 0$ for $\xi > 0$, so $f g \in L^2_-$.

(3) Since $1 + |\xi_1 + \dots + \xi_j| \le j(1 + \max_i |\xi_i|)$, raising to $r \ge 0$ gives $(1 + |\xi_1 + \dots + \xi_j|)^r \le j^r \sum_{i=1}^j (1 + |\xi_i|)^r$, and repeated Young's inequality gives the $j$-fold bound. For (2.3), let $u = 1 + |\xi_1|$, $v = 1 + |\xi_2|$; since $0 \le j - a_1 \le b_1 - a_1$, we have $(u/v)^{j - a_1} \le 1 + (u/v)^{b_1 - a_1}$, so $u^j v^{k-j} \le u^{a_1} v^{k - a_1} + u^{b_1} v^{k - b_1}$. Multiplying by $(1 + |\xi_1 + \xi_2|)^\sigma \le u^\sigma v^\sigma$ and applying Young's inequality yields (2.3).

(4) In $\widehat{\bar P[h \bar g]}(\xi) = \mathbf{1}_{\xi > 0} \int \hat h(\xi_1) \widehat{\bar g}(\xi - \xi_1) \frac{d\xi_1}{2\pi}$, the integrand is nonzero only when $\xi_1 < 0 < \xi$ and $\xi_2 := \xi - \xi_1 > 0$, which forces $|\xi| < \xi_2$ and $|\xi_1| < \xi_2$. Hence $(1 + |\xi|)^\sigma \le (1 + |\xi_1|)^{-\ell} (1 + |\xi_2|)^{\sigma + \ell}$ (and for $\ell = 0$, $(1 + |\xi|)^\sigma \le (1 + |\xi_2|)^\sigma$). Young's inequality yields (2.4). Taking complex conjugates gives (2.5).

(5) By Minkowski's integral inequality, $\|\widehat{T(a, g)}\|_{L^2} \le M \int |\hat a(q)| \, \|\hat g(\tau_1 \cdot + \tau_2 q)\|_{L^2} \frac{dq}{2\pi} = M \|a\|_{\mathcal{A}^0} \|\hat g\|_{L^2}$, and Cauchy–Schwarz yields the trilinear bound.

(6) Since $([m(D), \Lambda] f)(\alpha) = \int_{\mathbb{R}} \check m(z) (\Lambda(\alpha - z) - \Lambda(\alpha)) f(\alpha - z) \, dz$, Taylor's theorem gives $|\Lambda(\alpha - z) - \Lambda(\alpha)| \le \|\Lambda'\|_{L^\infty} |z|$ and $|\Lambda(\alpha - z) - \Lambda(\alpha) + z \Lambda'(\alpha)| \le \frac{1}{2} \|\Lambda''\|_{L^\infty} z^2$. Because $\int (-i z) \check m(z) e^{-i\xi z} \, dz = m'(\xi)$, we have $i \int \check m(z)(-z) f(\alpha - z) \, dz = (m'(D) f)(\alpha)$. Young's inequality yields (2.6).

(7) Since $\sum_{j=0}^\infty |\binom{\gamma}{j}| j^{r+2} 2^{-j} < \infty$ (the binomial series has radius of convergence $1$), the $\mathcal{A}^r$ bounds follow from (2). Expanding $(u_2 + w)^j - u_2^j = \sum_{l=1}^j \binom{j}{l} u_2^{j-l} w^l$ and applying (2) and (3) gives
$$
\|(u_2 + w)^j - u_2^j\|_{H^r} \le \sum_{l=1}^j \binom{j}{l} \|u_2\|_{\mathcal{A}^r}^{j-l} l^{r+1} \|w\|_{\mathcal{A}^0}^{l-1} \|w\|_{H^r} \le j^{r+2} \big(\|u_2\|_{\mathcal{A}^r} + \|w\|_{\mathcal{A}^0}\big)^{j-1} \|w\|_{H^r},
$$
using $\sum_{l=1}^j \binom{j}{l} a^{j-l} b^{l-1} \le j (a + b)^{j-1}$ (as $\binom{j}{l} \le j \binom{j-1}{l-1}$). Summing over $j \ge 1$, $j \ge 2$, and $j \ge d$ yields (2.7) and the $\varphi_{\gamma, \ge d}$ difference bound. The single-argument bounds on $\varphi_{\gamma, \ge d}(u)$ follow from (3) via $\|u^j\|_{H^r} \le j^{r+1} \|u\|_{\mathcal{A}^0}^{j-1} \|u\|_{H^r}$ and its $\mathcal{A}^r$ counterpart. Finally, for $r \ge 1$ and $\|u_1\|_{\mathcal{A}^0}, \|u_2\|_{\mathcal{A}^0} \le \frac{1}{2}$, writing $u_1^j - u_2^j = (u_1 - u_2)\sum_{l=0}^{j-1} u_1^l u_2^{j-1-l}$ and applying (3) and $\|u_1 - u_2\|_{\mathcal{A}^0} \le \pi^{-1/2} \|u_1 - u_2\|_{H^r}$ gives $\|u_1^j - u_2^j\|_{H^r} \le j^{r+2} 2^{2-j} (1 + \|u_1\|_{H^r} + \|u_2\|_{H^r}) \|u_1 - u_2\|_{H^r}$; summing over $j \ge 1$ concludes. $\square$

The next elementary lemma isolates the $O(\varepsilon)$ linearized part of every bilinear remainder term in Section 6.

**Lemma 2.2 (Bilinear splitting).**
*Let $\mathcal{X}_1, \mathcal{X}_2, \mathcal{Y}$ be normed spaces, let $m \ge 4$, and let $B$ be a $\mathbb{R}$-bilinear map satisfying, for some constant $K_B > 0$,*
$$
\|B(f, g)\|_{\mathcal{Y}} \le K_B \|f\|_{\mathcal{A}^{m+2}} \|g\|_{\mathcal{X}_2}, \quad
\|B(f, g)\|_{\mathcal{Y}} \le K_B \|f\|_{\mathcal{X}_1} \|g\|_{\mathcal{A}^{m+2}}, \quad
\|B(f, g)\|_{\mathcal{Y}} \le K_B \big(\|f\|_{\mathcal{A}^4} \|g\|_{\mathcal{X}_2} + \|f\|_{\mathcal{X}_1} \|g\|_{\mathcal{A}^4}\big).
\tag{2.8}
$$
*Suppose $X_i = X_i^\varepsilon + x_i$ with $X_i^\varepsilon = X_{i,0} + X_{i,\ge 2}^\varepsilon$ and $x_i = x_{i,1} + x_{i,\ge 2}$ ($i = 1, 2$) satisfy, for some $\varepsilon \in (0, 1)$, $A_0 \ge 1$, and $E_0 \ge 0$,*
$$
\|X_{i,0}\|_{\mathcal{A}^{m+2}} \le A_0 \varepsilon, \quad \|X_{i,\ge 2}^\varepsilon\|_{\mathcal{A}^{m+2}} \le A_0 \varepsilon^2, \quad
\|x_i\|_{\mathcal{X}_i} \le A_0 E_0, \quad \|x_{i,\ge 2}\|_{\mathcal{X}_i} \le A_0 \varepsilon E_0, \quad \|x_i\|_{\mathcal{A}^4} \le A_0 \varepsilon^2.
$$
*Then*
$$
\big\| B(X_1, X_2) - B(X_1^\varepsilon, X_2^\varepsilon) \big\|_{\mathcal{Y}} \le 6 K_B A_0^2 \varepsilon E_0,
\tag{2.9}
$$
$$
\big\| B(X_1, X_2) - B(X_1^\varepsilon, X_2^\varepsilon) - B(X_{1,0}, x_{2,1}) - B(x_{1,1}, X_{2,0}) \big\|_{\mathcal{Y}} \le 6 K_B A_0^2 \varepsilon^2 E_0.
\tag{2.10}
$$
*Moreover, without the $\varepsilon$-splitting, if $\|X_i^\varepsilon\|_{\mathcal{A}^{m+2}} \le M_0$ and $\|x_i\|_{\mathcal{A}^4} \le M_0$, then $\|B(X_1, X_2) - B(X_1^\varepsilon, X_2^\varepsilon)\|_{\mathcal{Y}} \le 2 K_B M_0 (\|x_1\|_{\mathcal{X}_1} + \|x_2\|_{\mathcal{X}_2})$.*

*Proof.* We have $B(X_1, X_2) - B(X_1^\varepsilon, X_2^\varepsilon) = B(X_1^\varepsilon, x_2) + B(x_1, X_2^\varepsilon) + B(x_1, x_2)$, and subtracting $B(X_{1,0}, x_{2,1}) + B(x_{1,1}, X_{2,0})$ gives
$$
B(X_{1,\ge 2}^\varepsilon, x_2) + B(X_{1,0}, x_{2,\ge 2}) + B(x_1, X_{2,\ge 2}^\varepsilon) + B(x_{1,\ge 2}, X_{2,0}) + B(x_1, x_2).
$$
Applying the three bounds in (2.8) term by term (noting $\|X_i^\varepsilon\|_{\mathcal{A}^{m+2}} \le 2 A_0 \varepsilon$ and $\varepsilon^2 \le \varepsilon$) yields (2.9), (2.10), and the final estimate immediately. $\square$

### 2.2. Integer-Sobolev composition and the holomorphic formulation

**Lemma 2.3 (Diffeomorphism composition in integer Sobolev spaces).**
*Let $k \ge 2$ be an integer. There exists $C_k \ge 1$ such that for every real-valued $h \in H^k(\mathbb{R})$ with $\|h'\|_{L^\infty} \le \frac{1}{4}$ and $\|h\|_{H^k} \le 1$, the map $\Phi(\alpha) := \alpha + h(\alpha)$ is a strictly increasing $C^{k-1}$ diffeomorphism of $\mathbb{R}$ onto $\mathbb{R}$ with $\frac{3}{4} \le \Phi' \le \frac{5}{4}$, and:*
1. *For every $f \in H^k(\mathbb{R})$, $f \circ \Phi \in H^k(\mathbb{R})$ and $\|f \circ \Phi\|_{H^k} \le C_k \|f\|_{H^k}$.*
2. *The inverse has the form $\Phi^{-1}(x) = x + \tilde h(x)$ with $\tilde h \in H^k(\mathbb{R})$, $\|\tilde h\|_{H^k} \le C_k \|h\|_{H^k}$, $\|\tilde h'\|_{L^\infty} \le \frac{1}{3}$, and $\|\tilde h\|_{W^{k-1,\infty}} \le C_k \|h\|_{W^{k-1,\infty}}$ (provided $\|h\|_{W^{k-1,\infty}} \le 1$).*
3. *If $h_1, h_2 \in H^k(\mathbb{R})$ both satisfy $\|h_i'\|_{L^\infty} \le \frac{1}{4}$ and $\|h_i\|_{H^k} \le 1$, with $\Phi_i = \mathrm{id} + h_i$ and $\Phi_i^{-1} = \mathrm{id} + \tilde h_i$, then for all $f \in H^{k+1}(\mathbb{R})$,*
   $$
   \|f \circ \Phi_1 - f \circ \Phi_2\|_{H^k} \le C_k \|f\|_{H^{k+1}} \|h_1 - h_2\|_{H^k},
   \tag{2.11}
   $$
   *and (if also $h_1 \in H^{k+1}$ with $\|h_1\|_{H^{k+1}} \le 1$) $\|\tilde h_1 - \tilde h_2\|_{H^k} \le C_k \|h_1 - h_2\|_{H^k}$.*
4. *For $f \in H^k(\mathbb{R})$ and $h \in H^k(\mathbb{R})$ with $\|h\|_{W^{k-1,\infty}} \le \frac{1}{3}$,*
   $$
   \|f \circ \Phi - f\|_{H^{k-1}} \le C_k \|f\|_{H^k} \|h\|_{W^{k-1,\infty}}, \qquad
   \|f \circ \Phi - f\|_{W^{k-2,\infty}} \le C_k \|f\|_{W^{k-1,\infty}} \|h\|_{W^{k-2,\infty}}.
   \tag{2.12}
   $$
   *Moreover, for any $M \ge 1$, parts 1 and (2.11) remain valid (with a constant $C_k(M)$) whenever $\|h'\|_{L^\infty} \le \frac{1}{3}$ and $\|h\|_{H^k} \le M$ (in particular for $\Phi^{-1} = \mathrm{id} + \tilde h$), and part 2 remains valid (with $C_k(M)$) whenever $\|h'\|_{L^\infty} \le \frac{1}{4}$ and $\|h\|_{H^k} \le M$.*

*Proof.* Since $h \in H^k \subset C^{k-1}_b$ and $\Phi' = 1 + h' \in [\frac{3}{4}, \frac{5}{4}]$, $\Phi$ is a strictly increasing $C^{k-1}$ bijection with $|\Phi(\alpha)| \to \infty$ as $|\alpha| \to \infty$. By change of variables, $\|g \circ \Phi\|_{L^2} \le (4/3)^{1/2} \|g\|_{L^2}$ for all $g \in L^2$.

(1) For $f \in C_c^\infty(\mathbb{R})$ and $1 \le j \le k$, Faà di Bruno's formula writes $\partial_\alpha^j(f \circ \Phi)$ as a linear combination of $(f^{(r)} \circ \Phi) \prod_{i=1}^r \Phi^{(m_i)}$ with $1 \le r \le j$, $m_i \ge 1$, $\sum_{i=1}^r m_i = j$. If $r = 1$ and $m_1 = j \ge 2$, then $\|(f' \circ \Phi) h^{(j)}\|_{L^2} \le \|f'\|_{L^\infty} \|h^{(j)}\|_{L^2} \le C_k \|f\|_{H^2} \|h\|_{H^k}$. Otherwise every $m_i \le k - 1$ (so $\|\Phi^{(m_i)}\|_{L^\infty} \le 1 + C_k \|h\|_{H^k} \le C_k$ by Sobolev embedding $H^1 \hookrightarrow L^\infty$), while $\|f^{(r)} \circ \Phi\|_{L^2} \le (4/3)^{1/2} \|f^{(r)}\|_{L^2}$. Summing over $0 \le j \le k$ and extending from $C_c^\infty$ to $H^k$ by density gives (1).

(2) Since $\tilde h(x) = -h(\Phi^{-1}(x))$, we have $\tilde h' = -\frac{h' \circ \Phi^{-1}}{1 + h' \circ \Phi^{-1}}$, so $\|\tilde h'\|_{L^\infty} \le \frac{1/4}{3/4} = \frac{1}{3}$ and $(\Phi^{-1})' \in [\frac{4}{5}, \frac{4}{3}]$. Applying Faà di Bruno to $\tilde h = -h \circ \Phi^{-1}$ first in $L^\infty$ inductively for $j = 0, 1, \dots, k - 1$ (at step $j \ge 2$, the only term containing $\tilde h^{(j)}$ is $-(h' \circ \Phi^{-1}) \tilde h^{(j)}$, whose coefficient is $\le \frac{1}{4}$ and is absorbed on the left, while all other terms have $m_i \le j - 1$ already bounded in $L^\infty$) gives $\|\tilde h\|_{W^{k-1,\infty}} \le C_k \|h\|_{W^{k-1,\infty}}$ (for $\|h\|_{W^{k-1,\infty}} \le 1$, and $\le C_k(M)$ whenever $\|h\|_{H^k} \le M$). Using this $W^{k-1,\infty}$ bound for every $m_i \le k - 1$, the same Faà di Bruno estimate in $L^2$ for $j = 0, 1, \dots, k$ (first for smooth mollifications $h_\delta$ and then by weak compactness in $H^k$) yields $\|\tilde h\|_{H^k} \le C_k(M) \|h\|_{H^k}$.

(3) Write $f \circ \Phi_1 - f \circ \Phi_2 = (h_1 - h_2) \int_0^1 f' \circ \Phi_\theta \, d\theta$, where $\Phi_\theta = \mathrm{id} + (1 - \theta) h_2 + \theta h_1$ satisfies the same hypotheses. By (1) and the $H^k$ algebra property (Lemma 2.1(1)–(3)), $\|f \circ \Phi_1 - f \circ \Phi_2\|_{H^k} \le C_k \|h_1 - h_2\|_{H^k} \|f'\|_{H^k}$, giving (2.11) (and with $C_k(M)$ when $\|h_i'\|_{L^\infty} \le \frac{1}{3}$, $\|h_i\|_{H^k} \le M$, since $\Phi_\theta' \ge \frac{2}{3}$). Moreover, $\tilde h_1 - \tilde h_2 = -(h_1 \circ \Phi_1^{-1} - h_1 \circ \Phi_2^{-1}) - (h_1 - h_2) \circ \Phi_2^{-1}$; writing the first term as $-(\tilde h_1 - \tilde h_2) G$ with $G = \int_0^1 h_1' \circ ((1-\theta)\Phi_2^{-1} + \theta \Phi_1^{-1}) \, d\theta$, we have $\|G\|_{L^\infty} \le \frac{1}{4}$ (so $1 + G \ge \frac{3}{4}$) and $\|G\|_{H^k} \le C_k$. By Faà di Bruno on $(1 + G)^{-1} - 1 = -G/(1 + G)$ (bounding $(1+G)^{-r-1}$ in $L^\infty$, one factor $G^{(m_i)}$ in $L^2$, and any remaining factors with $m_i \le k - 1$ in $L^\infty$), $\|(1 + G)^{-1} - 1\|_{H^k} \le C_k$, so $\|\tilde h_1 - \tilde h_2\|_{H^k} = \|(1 + G)^{-1} ((h_1 - h_2) \circ \Phi_2^{-1})\|_{H^k} \le C_k \|h_1 - h_2\|_{H^k}$.

(4) Write $f \circ \Phi - f = h \int_0^1 f' \circ (\mathrm{id} + \theta h) \, d\theta$. For $0 \le j \le k - 1$, every derivative of $h$ of order $\le k - 1$ is bounded in $L^\infty$ by $\|h\|_{W^{k-1,\infty}} \le \frac{1}{3}$, and $1 + \theta h' \ge \frac{2}{3}$ gives $\|f^{(r+1)} \circ (\mathrm{id} + \theta h)\|_{L^2} \le (3/2)^{1/2} \|f^{(r+1)}\|_{L^2}$ (and for $W^{k-2,\infty}$, $\|f^{(r+1)} \circ (\mathrm{id} + \theta h)\|_{L^\infty} = \|f^{(r+1)}\|_{L^\infty}$). Leibniz's rule and Faà di Bruno give (2.12). The $C_k(M)$ extension of (1) follows identically using $\Phi' \ge \frac{2}{3}$. $\square$

We now state the nondimensionalized ($g = \rho = 1$, $\sigma = \beta > 0$) **holomorphic gravity–capillary system** for $(W, Q) : [0, T] \times \mathbb{R} \to \mathbb{C}^2$ taking values in $L^2_- \times L^2_-$ (cf. [6, 7]):
$$
\begin{cases}
W_t + F (1 + W_\alpha) = 0, \\
Q_t + F Q_\alpha - i W + P\!\left[\dfrac{|Q_\alpha|^2}{J}\right] + i \beta P\!\left[\dfrac{W_{\alpha\alpha}}{J^{1/2}(1 + W_\alpha)} - \dfrac{\bar W_{\alpha\alpha}}{J^{1/2}(1 + \bar W_\alpha)}\right] = 0,
\end{cases}
\tag{2.13}
$$
where
$$
F := P\!\left[\frac{Q_\alpha - \bar Q_\alpha}{J}\right], \qquad J := |1 + W_\alpha|^2 = (1 + W_\alpha)(1 + \bar W_\alpha).
\tag{2.14}
$$
Let $\mathbb{H}_- := \{z = \alpha + i \zeta \in \mathbb{C} : \zeta < 0\}$ denote the open lower half-plane.

**Lemma 2.4 (Eulerian–holomorphic equivalence).**
*Let $k \ge 5$ be an integer.*
1. *(Forward map.) Let $T > 0$ and let $(W, Q) \in C([0, T]; H^k_- \times H^k_-) \cap C^1([0, T]; H^{k-2}_- \times H^{k-2}_-)$ satisfy $\sup_{t \in [0, T]} \|W_\alpha(t)\|_{\mathcal{A}^0} \le \frac{1}{4}$ and $\sup_{t \in [0, T]} \|W(t)\|_{H^k} \le 1$, with $W \in L^\infty([0, T]; H^{k+1}_-)$ and $\sup_{t \in [0, T]} \|W(t)\|_{H^{k+1}} \le 1$. Extend $W, Q$ to $\overline{\mathbb{H}_-}$ by*
   $$
   W(t, \alpha + i\zeta) = \int_{-\infty}^0 \widehat{W}(t, \xi) e^{i\xi\alpha - \xi\zeta} \, \frac{d\xi}{2\pi}, \qquad
   Q(t, \alpha + i\zeta) = \int_{-\infty}^0 \widehat{Q}(t, \xi) e^{i\xi\alpha - \xi\zeta} \, \frac{d\xi}{2\pi} \qquad (\zeta \le 0).
   $$
   *Then for each $t \in [0, T]$, setting $\Phi_t(\alpha) := \alpha + \operatorname{Re} W(t, \alpha)$ and $\eta(t, x) := (\operatorname{Im} W)(t, \Phi_t^{-1}(x))$, $\psi(t, x) := (\operatorname{Re} Q)(t, \Phi_t^{-1}(x))$, the map $\mathcal{Z}(t, z) := z + W(t, z)$ is a biholomorphism from $\mathbb{H}_-$ onto $\Omega_t = \{y < \eta(t, x)\}$ extending to a $C^{k-1}$ diffeomorphism $\overline{\mathbb{H}_-} \to \overline{\Omega_t}$ (with $\mathcal{Z}(t, \mathbb{R}) = \Gamma_t$). The function $\phi(t, x, y) := \operatorname{Re} Q(t, \mathcal{Z}(t, \cdot)^{-1}(x + i y))$ is the unique harmonic function in $C^2(\Omega_t) \cap C^1(\overline{\Omega_t})$ with $\phi|_{\Gamma_t} = \psi$ and $\nabla \phi \in L^2(\Omega_t)$; it satisfies $\|\nabla \phi(t)\|_{L^2(\Omega_t)}^2 = \frac{1}{2} \|Q(t)\|_{\dot H^{1/2}}^2$, $\nabla \phi(t, x, y) \to 0$ as $|(x, y)| \to \infty$, and*
   $$
   (G(\eta)\psi)(t, \Phi_t(\alpha)) = -\frac{\operatorname{Im} Q_\alpha(t, \alpha)}{\Phi_t'(\alpha)}, \qquad
   (V_1 + i V_2)(t, \Phi_t(\alpha), \eta(t, \Phi_t(\alpha))) = \overline{\left(\frac{Q_\alpha(t, \alpha)}{1 + W_\alpha(t, \alpha)}\right)}.
   \tag{2.15}
   $$
   *Moreover, $(\eta, \psi) \in C([0, T]; H^k(\mathbb{R}; \mathbb{R})^2) \cap C^1([0, T]; H^{k-2}(\mathbb{R}; \mathbb{R})^2)$. If $(W, Q)$ solves (2.13), then $(\eta, \psi)$ solves (1.2) and $(\eta, V, p)$ with $V = \nabla \phi$ and $p = -(\phi_t + \frac{1}{2}|\nabla \phi|^2 + y)$ is a classical solution of (1.1) (with $g = \rho = 1$, $\sigma = \beta$).*
2. *(Backward map at fixed time.) For every integer $m \ge 3$, there exist $\delta_m \in (0, \frac{1}{4})$ and $C_m \ge 1$ such that for every $(\eta, \psi) \in H^m(\mathbb{R}; \mathbb{R})^2$ with $\|\eta\|_{H^m} \le \delta_m$, there exists a unique $y \in H^m(\mathbb{R}; \mathbb{R})$ with $\|y\|_{H^m} \le 1$ solving $y(\alpha) = \eta(\alpha + H y(\alpha))$. Setting $W := H y + i y = 2 i P y \in H^m_-$ and $Q := 2 P[\psi \circ (\mathrm{id} + H y)] \in H^m_-$, we have $\|W\|_{H^m} \le C_m \|\eta\|_{H^m}$, $\|W_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$, $\|Q\|_{H^m} \le C_m \|\psi\|_{H^m}$, and the forward map sends $(W, Q)$ back to $(\eta, \psi)$. If in addition $(\eta^\star, \psi^\star) \in H^{m+1}(\mathbb{R}; \mathbb{R})^2$ satisfies $\|\eta^\star\|_{H^{m+1}} \le \delta_m$ with corresponding $(W^\star, Q^\star)$, then*
   $$
   \|W - W^\star\|_{H^m} \le C_m \|\eta - \eta^\star\|_{H^m}, \qquad
   \|Q - Q^\star\|_{H^m} \le C_m \big(\|\psi - \psi^\star\|_{H^m} + \|\psi^\star\|_{H^{m+1}} \|\eta - \eta^\star\|_{H^m}\big).
   \tag{2.16}
   $$
3. *(Backward map for solutions.) If $k \ge 5$ and $(\eta, \psi) \in C([0, T]; H^k(\mathbb{R}; \mathbb{R})^2)$ solves (1.2) (in $\mathcal{D}'((0, T); H^{k-2})$) with $\sup_{t \in [0, T]} \|\eta(t)\|_{H^k} \le \delta_k$, then the corresponding pair $(W, Q)$ from part 2 satisfies $(W, Q) \in L^\infty([0, T]; H^k_- \times H^k_-) \cap C([0, T]; H^{k-1}_- \times H^{k-1}_-) \cap C^1([0, T]; H^{k-2}_- \times H^{k-2}_-)$ and solves (2.13) on $[0, T]$.*

*Proof.*
(1) For $\xi < 0$ and $\zeta \le 0$, $0 < e^{-\xi\zeta} = e^{-|\xi||\zeta|} \le 1$. Since $(1 + |\xi|)^{k-1} |\widehat{W}(t, \xi)| \in L^1$, dominated convergence shows $W(t, \cdot), Q(t, \cdot)$ are holomorphic on $\mathbb{H}_-$ and $C^{k-1}$ up to $\mathbb{R}$, with $|\partial_z W(t, z)| \le \|W_\alpha(t)\|_{\mathcal{A}^0} \le \frac{1}{4}$ on $\overline{\mathbb{H}_-}$. Thus for all $z_1, z_2 \in \overline{\mathbb{H}_-}$,
$$
\operatorname{Re}\!\big((\mathcal{Z}(t, z_1) - \mathcal{Z}(t, z_2)) \overline{(z_1 - z_2)}\big) = |z_1 - z_2|^2 \int_0^1 \operatorname{Re} \partial_z \mathcal{Z}(t, z_2 + \theta(z_1 - z_2)) \, d\theta \ge \frac{3}{4} |z_1 - z_2|^2,
$$
so $|\mathcal{Z}(t, z_1) - \mathcal{Z}(t, z_2)| \ge \frac{3}{4} |z_1 - z_2|$ and $\mathcal{Z}(t, \cdot)$ is injective on $\overline{\mathbb{H}_-}$. Clearly $\mathcal{Z}(t, \mathbb{R}) = \Gamma_t$, so $\mathcal{Z}(t, \mathbb{H}_-) \cap \Gamma_t = \emptyset$. Since $\mathbb{H}_-$ is connected and $\operatorname{Im} \mathcal{Z}(t, -i R) \le -R + \|W\|_{L^\infty} < -\|W\|_{L^\infty} \le \inf \eta$ for $R > 2\|W\|_{L^\infty}$, we have $\mathcal{Z}(t, \mathbb{H}_-) \subset \Omega_t$. Because $\partial_z \mathcal{Z} \neq 0$, $\mathcal{Z}(t, \mathbb{H}_-)$ is open; if $\mathcal{Z}(t, z_j) \to w \in \Omega_t$ with $z_j \in \mathbb{H}_-$, then $|z_j| \le |\mathcal{Z}(t, z_j)| + \|W\|_{L^\infty}$ is bounded, so a subsequence converges to $z \in \overline{\mathbb{H}_-}$ with $\mathcal{Z}(t, z) = w \notin \Gamma_t$, hence $z \in \mathbb{H}_-$. Connectedness of $\Omega_t$ gives $\mathcal{Z}(t, \mathbb{H}_-) = \Omega_t$.

Writing $\Theta := Q \circ \mathcal{Z}^{-1}$ (holomorphic on $\Omega_t$, $C^{k-1}$ on $\overline{\Omega_t}$) and $\phi = \operatorname{Re} \Theta$, the Cauchy–Riemann equations give $\Theta_w = \phi_x - i \phi_y = (Q_z / \mathcal{Z}_z) \circ \mathcal{Z}^{-1}$, proving the second formula in (2.15). By conformal change of variables ($dx\,dy = |\mathcal{Z}_z|^2 d\alpha\,d\zeta$), Plancherel, and Tonelli,
$$
\int_{\Omega_t} |\nabla \phi|^2 \, dx\,dy = \int_{-\infty}^0 \int_{\mathbb{R}} |Q_z(t, \alpha + i\zeta)|^2 \, d\alpha\,d\zeta
= \int_{-\infty}^0 |\xi|^2 |\widehat{Q}(t, \xi)|^2 \left(\int_{-\infty}^0 e^{2|\xi|\zeta} \, d\zeta\right) \frac{d\xi}{2\pi}
= \frac{1}{2} \|Q(t)\|_{\dot H^{1/2}}^2.
$$
As $|z| \to \infty$ in $\overline{\mathbb{H}_-}$, $|Q_z(t, \alpha + i\zeta)| \le \int_{-\infty}^0 |\widehat{Q_\alpha}(t, \xi)| e^{-|\xi||\zeta|} \frac{d\xi}{2\pi} \to 0$ uniformly in $\alpha$ as $\zeta \to -\infty$, while for bounded $|\zeta| \le M$, the family $\{\xi \mapsto \widehat{Q_\alpha}(t, \xi) e^{-|\xi||\zeta|}\}$ is compact in $L^1$ so $Q_z(t, \alpha + i\zeta) \to 0$ uniformly in $|\zeta| \le M$ as $|\alpha| \to \infty$ by Riemann–Lebesgue; since $|\mathcal{Z}_z| \ge \frac{3}{4}$ and $|z| \to \infty$ as $|w| \to \infty$, $\nabla \phi \to 0$ at infinity. If $\tilde \phi \in C^2(\Omega_t) \cap C^1(\overline{\Omega_t})$ is another harmonic function with $\tilde \phi|_{\Gamma_t} = \psi$ and $\nabla \tilde \phi \in L^2(\Omega_t)$, then $h := (\phi - \tilde \phi) \circ \mathcal{Z}$ is harmonic on $\mathbb{H}_-$, continuous up to $\mathbb{R}$ with $h|_{\mathbb{R}} = 0$, and satisfies $\nabla h \in L^2(\mathbb{H}_-)$. By Schwarz reflection, extending $h(\alpha + i\zeta) := -h(\alpha - i\zeta)$ for $\zeta > 0$ yields a harmonic function on $\mathbb{R}^2$ with $\nabla h \in L^2(\mathbb{R}^2)$. By the mean-value property and Cauchy–Schwarz, $|\nabla h(z)| \le (\pi R^2)^{-1/2} \|\nabla h\|_{L^2(\mathbb{R}^2)} \to 0$ as $R \to \infty$, so $\nabla h \equiv 0$ and $h \equiv 0$.

On $\mathbb{R}$, write $x(\alpha) = \Phi_t(\alpha)$, $y(\alpha) = \operatorname{Im} W(t, \alpha)$, so $\eta_x(x) = y_\alpha / x_\alpha$. Then
$$
x_\alpha (G(\eta)\psi)(x) = x_\alpha \phi_y - y_\alpha \phi_x = \operatorname{Im}\!\big((x_\alpha - i y_\alpha)(\phi_x + i \phi_y)\big) = \operatorname{Im}\!\big(\overline{\mathcal{Z}_\alpha}\, \overline{Q_\alpha / \mathcal{Z}_\alpha}\big) = -\operatorname{Im} Q_\alpha,
$$
giving the first formula in (2.15). For continuity of $\eta, \psi$ in $H^k$: by Lemma 2.3(3) (using $\|W(t_0)\|_{H^{k+1}} \le 1$), $\|\tilde h(t) - \tilde h(t_0)\|_{H^k} \le C_k \|W(t) - W(t_0)\|_{H^k} \to 0$ as $t \to t_0$. For any $f \in C([0, T]; H^k)$, approximating $f(t_0)$ in $H^k$ by $f_\delta \in C_c^\infty$ and applying Lemma 2.3(1),(3) shows $f(t) \circ \Phi_t^{-1} \to f(t_0) \circ \Phi_{t_0}^{-1}$ in $H^k$. Differentiating $\eta(t, \Phi_t(\alpha)) = y(t, \alpha)$ and $\psi(t, \Phi_t(\alpha)) = \operatorname{Re} Q(t, \alpha)$ via difference quotients in $H^{k-2}$ (as in Lemma 2.3(3) at order $k - 2 \ge 3$, using $W, Q \in C_t H^k \cap C^1_t H^{k-2}$ and $C_c^\infty$-density in $H^{k-2}$ for $W_t(t), Q_t(t)$) shows $\eta, \psi \in C^1([0, T]; H^{k-2})$ with $\eta_t = (y_t - (y_\alpha / x_\alpha) x_t) \circ \Phi_t^{-1}$ and $\psi_t = (\operatorname{Re} Q_t - (\operatorname{Re} Q_\alpha / x_\alpha) x_t) \circ \Phi_t^{-1}$.

Now suppose $(W, Q)$ solves (2.13). Since $F = 2 i P[\operatorname{Im} Q_\alpha / J]$, (2.1) gives $\operatorname{Im} F = \operatorname{Im} Q_\alpha / J$. From $\mathcal{Z}_t = W_t = -F \mathcal{Z}_\alpha$,
$$
x_\alpha y_t - y_\alpha x_t = \operatorname{Im}(\overline{\mathcal{Z}_\alpha} \mathcal{Z}_t) = -J \operatorname{Im} F = -\operatorname{Im} Q_\alpha = x_\alpha (G(\eta)\psi)(x),
$$
so $\eta_t = G(\eta)\psi = \phi_y - \eta_x \phi_x$ on $\Gamma_t$. Next, $\Theta(t, \mathcal{Z}(t, z)) = Q(t, z)$ implies $\Theta_t \circ \mathcal{Z} = Q_t - \Theta_w \mathcal{Z}_t = Q_t + F Q_\alpha$ (since $\Theta_w \mathcal{Z}_\alpha = Q_\alpha$ and $\mathcal{Z}_t = -F \mathcal{Z}_\alpha$). On $\mathbb{R}$, the signed curvature is
$$
\kappa := \partial_x\!\left(\frac{\eta_x}{\sqrt{1 + \eta_x^2}}\right)\Big|_{x = \Phi_t(\alpha)}
= \frac{1}{x_\alpha} \partial_\alpha\!\left(\frac{y_\alpha}{J^{1/2}}\right)
= \frac{x_\alpha y_{\alpha\alpha} - y_\alpha x_{\alpha\alpha}}{J^{3/2}}
= \frac{1}{2i}\left(\frac{W_{\alpha\alpha}}{J^{1/2}(1 + W_\alpha)} - \frac{\bar W_{\alpha\alpha}}{J^{1/2}(1 + \bar W_\alpha)}\right).
\tag{2.17}
$$
Hence the second equation of (2.13) reads $Q_t + F Q_\alpha = i W - P[|Q_\alpha|^2 / J] + 2 \beta P[\kappa]$. Taking real parts and using (2.1) and $\operatorname{Re}(i W) = -y$ gives $\phi_t|_{\Gamma_t} = -y - \frac{1}{2} |Q_\alpha|^2 / J + \beta \kappa = -\eta - \frac{1}{2} |\nabla \phi|^2 + \beta \kappa$. Since $\psi_t = \phi_t + \phi_y \eta_t$, $\psi_x = \phi_x + \eta_x \phi_y$, and $G(\eta)\psi = \phi_y - \eta_x \phi_x$, we have $\phi_y = \frac{\eta_x \psi_x + G(\eta)\psi}{1 + \eta_x^2}$ and $\phi_x = \psi_x - \eta_x \phi_y$, so $-\frac{1}{2}(\phi_x^2 + \phi_y^2) + \phi_y (\phi_y - \eta_x \phi_x) = -\frac{1}{2}\psi_x^2 + \frac{1}{2}(1 + \eta_x^2)\phi_y^2$, giving (1.2). In $\Omega_t$, since $k \ge 5$, $\phi \in C^1_t C^2_{x,y}(\overline{\Omega_t}) \cap C^0_t C^4_{x,y}(\overline{\Omega_t})$, and taking $\nabla$ of $p = -(\phi_t + \frac{1}{2}|\nabla \phi|^2 + y)$ yields $V_t + (V \cdot \nabla) V = -\nabla p + (0, -1)^{\mathsf{T}}$ (using $\partial_x V_2 = \partial_y V_1$), while $p|_{\Gamma_t} = -\beta \kappa$. Thus (1.1) holds classically.

(2) Let $C_m^{(0)} \ge 1$ be the constant of Lemma 2.3 at order $m$, and choose $\delta_m \in (0, \frac{1}{4})$ (nonincreasing in $m$) so small that $R_m := C_m^{(0)} \delta_m \le \frac{1}{4}$, $\pi^{-1/2} R_m \le \frac{1}{8}$, and (for $m \ge 4$) $\pi^{-1/2} C_{m-1}^{(0)} \delta_m \le \frac{1}{2}$. For $y$ in the ball $\mathcal{B}_m := \{y \in H^m(\mathbb{R}; \mathbb{R}) : \|y\|_{H^m} \le C_m^{(0)} \|\eta\|_{H^m}\}$, we have $\|H y\|_{H^m} = \|y\|_{H^m} \le \frac{1}{4}$ and $\|(H y)'\|_{L^\infty} \le \pi^{-1/2} \|y\|_{H^2} \le \frac{1}{8}$. Hence $\mathcal{T}(y) := \eta \circ (\mathrm{id} + H y)$ satisfies $\|\mathcal{T}(y)\|_{H^m} \le C_m^{(0)} \|\eta\|_{H^m}$ by Lemma 2.3(1), so $\mathcal{T}(\mathcal{B}_m) \subset \mathcal{B}_m$. Moreover, $\mathcal{B}_m$ is closed in $L^2(\mathbb{R})$ (by weak compactness and weak lower semicontinuity of the $H^m$ norm), and for any $y_1, y_2 \in H^m$, $\|\mathcal{T}(y_1) - \mathcal{T}(y_2)\|_{L^2} \le \|\eta'\|_{L^\infty} \|H(y_1 - y_2)\|_{L^2} \le \frac{1}{8} \|y_1 - y_2\|_{L^2}$. By the Banach fixed-point theorem, $\mathcal{T}$ has a unique fixed point $y \in \mathcal{B}_m$ (and in fact unique in all of $H^m$). Setting $W = H y + i y$ gives $\|W\|_{H^m} = \sqrt{2}\|y\|_{H^m}$, $\|W_\alpha\|_{\mathcal{A}^0} \le \pi^{-1/2} \|W\|_{H^2} \le \frac{\sqrt{2}}{8} < \frac{1}{4}$, and $Q = 2 P[\psi \circ (\mathrm{id} + H y)]$ gives $\|Q\|_{H^m} \le 2 C_m^{(0)} \|\psi\|_{H^m}$. For (2.16), write
$$
y - y^\star = (\eta - \eta^\star) \circ (\mathrm{id} + H y) + \big(\eta^\star \circ (\mathrm{id} + H y) - \eta^\star \circ (\mathrm{id} + H y^\star)\big).
$$
By Lemma 2.3(1),(3), $\|y - y^\star\|_{H^m} \le C_m^{(0)} \|\eta - \eta^\star\|_{H^m} + C_m^{(0)} \|\eta^\star\|_{H^{m+1}} \|y - y^\star\|_{H^m}$. Shrinking $\delta_m$ so that $C_m^{(0)} \delta_m \le \frac{1}{2}$ yields $\|y - y^\star\|_{H^m} \le 2 C_m^{(0)} \|\eta - \eta^\star\|_{H^m}$. The bound on $Q - Q^\star$ follows identically from $\psi \circ \Phi - \psi^\star \circ \Phi^\star = (\psi - \psi^\star) \circ \Phi + (\psi^\star \circ \Phi - \psi^\star \circ \Phi^\star)$.

(3) Applying part 2 at each $t \in [0, T]$ gives $(W, Q) \in L^\infty([0, T]; H^k_- \times H^k_-)$, and applying (2.16) at order $m = k - 1$ (since $\eta, \psi \in L^\infty_t H^k$) gives $(W, Q) \in C([0, T]; H^{k-1}_- \times H^{k-1}_-)$. By (2.15) and (1.2), $\eta_t = G(\eta)\psi \in C([0, T]; H^{k-2})$ and $\psi_t \in C([0, T]; H^{k-2})$, so $(\eta, \psi) \in C^1([0, T]; H^{k-2} \times H^{k-2})$. For $h \neq 0$, setting $\Delta_h y(t) = (y(t+h) - y(t))/h$ and $\Phi_t = \mathrm{id} + H y(t)$, we have
$$
\Delta_h y(t) - G_{t,h} H(\Delta_h y(t)) = (\Delta_h \eta(t)) \circ \Phi_{t+h}, \qquad G_{t,h} := \int_0^1 \eta_x(t) \circ \big((1-\theta)\Phi_t + \theta \Phi_{t+h}\big) \, d\theta.
$$
By our choice of $\delta_k \le \delta_{k-1}$, $\|G_{t,h}\|_{\mathcal{A}^{k-2}} \le \pi^{-1/2} \|G_{t,h}\|_{H^{k-1}} \le \frac{1}{2}$, so $I - G_{t,h} H$ is invertible on $H^{k-2}$ with inverse norm $\le 2$. Approximating $\eta_x(t)$ in $H^{k-1}$ by $C_c^\infty$ functions and applying Lemma 2.3(1),(3) at order $k - 1$ gives $G_{t,h} \to \eta_x(t) \circ \Phi_t$ in $H^{k-1} \hookrightarrow \mathcal{A}^{k-2}$ as $h \to 0$, so $I - G_{t,h} H \to I - (\eta_x(t) \circ \Phi_t) H$ in operator norm on $H^{k-2}$; similarly, approximating $\eta_t(t)$ in $H^{k-2}$ by $C_c^\infty$ gives $(\Delta_h \eta(t)) \circ \Phi_{t+h} \to \eta_t(t) \circ \Phi_t$ in $H^{k-2}$, and the same density argument shows $t \mapsto (I - (\eta_x(t) \circ \Phi_t) H)^{-1}(\eta_t(t) \circ \Phi_t)$ is continuous into $H^{k-2}$. Hence $y \in C^1([0, T]; H^{k-2})$, so $W \in C^1([0, T]; H^{k-2}_-)$ and similarly $Q = 2 P[\psi \circ \Phi_t] \in C^1([0, T]; H^{k-2}_-)$. Reversing the algebraic identities in part 1 gives $\operatorname{Im}(W_t / (1 + W_\alpha)) = -\operatorname{Im} Q_\alpha / J = -\operatorname{Im} F$; since $W_t / (1 + W_\alpha) \in L^2_-$ (by Lemma 2.1(2),(7)), applying $2 i P$ yields $W_t + F(1 + W_\alpha) = 0$. Likewise, $\operatorname{Re}(Q_t + F Q_\alpha) = \phi_t|_{\Gamma_t} = -y - \frac{1}{2}|Q_\alpha|^2/J + \beta \kappa$; since $Q_t + F Q_\alpha \in L^2_-$, applying $2 P$ yields the second equation of (2.13). $\square$

### 2.3. Differentiated system, curvature identity, and mass-conservation identity

Given a smooth holomorphic pair $(W, Q)$ with $\|W_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$, set
$$
U := W_\alpha, \quad Z := 1 + U, \quad R := \frac{Q_\alpha}{Z}, \quad Y := \frac{U}{Z} = 1 - Z^{-1}, \quad h_1 := Z^{-1/2} - 1, \quad L := \frac{U_\alpha}{Z},
\tag{2.18}
$$
and note that $U, R, Y, h_1, L$ are all holomorphic (in $L^2_-$), $J = Z \bar Z$, $J^{-1/2} = Z^{-1/2} \bar Z^{-1/2} = (1 + h_1)(1 + \bar h_1)$ (since $\operatorname{Re} Z \ge \frac{3}{4} > 0$, the principal branch satisfies $\overline{Z^{-1/2}} = \bar Z^{-1/2}$ and $|Z^{-1/2}|^2 = J^{-1/2}$), and $h_{1,\alpha} = -\frac{1}{2} Z^{-3/2} U_\alpha$. Define the real-valued advection velocity and frequency-shift functions
$$
b := 2 \operatorname{Re} P\!\left[\frac{R}{\bar Z}\right] = P\!\left[\frac{R}{\bar Z}\right] + \bar P\!\left[\frac{\bar R}{Z}\right], \qquad
a := i \Big( \bar P[\bar R R_\alpha] - P[R \bar R_\alpha] \Big).
\tag{2.19}
$$

**Lemma 2.5 (Algebraic identities for the holomorphic system).**
*Let $(W, Q) \in H^4_- \times H^4_-$ with $\|W_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$.*
1. *We have $F = R - P[R \bar Y - Y \bar R]$ and $F + \frac{\bar R}{Z} = b$. Moreover,*
   $$
   \mathcal{K}(U) := P\!\left[\frac{U_\alpha}{J^{1/2} Z} - \frac{\bar U_\alpha}{J^{1/2} \bar Z}\right] = -2 h_{1,\alpha} - 2 P\big[h_{1,\alpha} \bar h_1 - h_1 \bar h_{1,\alpha}\big].
   \tag{2.20}
   $$
2. *If $(W, Q)$ satisfies $W_t + F Z = \mathfrak{g}$ and $Q_t + F Q_\alpha - i W + P[|Q_\alpha|^2/J] + i \beta \mathcal{K}(U) = \mathfrak{k}$, then $(U, R)$ satisfies*
   $$
   U_t = \mathcal{N}_1(U, R) + \mathfrak{g}_\alpha, \qquad R_t = \mathcal{N}_2(U, R) + \frac{\mathfrak{k}_\alpha - R \mathfrak{g}_\alpha}{Z},
   \tag{2.21}
   $$
   *where*
   $$
   \mathcal{N}_1(U, R) := -\partial_\alpha (Z F), \qquad
   \mathcal{N}_2(U, R) := -b R_\alpha + \frac{i(U - a)}{Z} - \frac{i \beta}{Z} \partial_\alpha \mathcal{K}(U).
   \tag{2.22}
   $$
   *In particular, when $(W, Q) \in H^5_- \times H^5_-$, for $\mathfrak{g} = -\mu \partial_\alpha^4 W$ and $\mathfrak{k} = -\mu \partial_\alpha^4 Q$ we have $\mathfrak{g}_\alpha = -\mu U^{(4)}$ and $\frac{\mathfrak{k}_\alpha - R \mathfrak{g}_\alpha}{Z} = -\mu R^{(4)} + \mu \mathcal{D}(U, R)$ with*
   $$
   \mathcal{D}(U, R) := -\frac{1}{Z}\big(4 R''' U' + 6 R'' U'' + 4 R' U'''\big).
   \tag{2.23}
   $$
3. *The linear and quadratic parts of $(\mathcal{N}_1, \mathcal{N}_2)$ at $(0, 0)$ are $\mathcal{N}_1^{(1)} = -R_\alpha$, $\mathcal{N}_2^{(1)} = i U - i \beta U_{\alpha\alpha}$, and*
   $$
   \begin{aligned}
   \mathcal{N}_1^{(2)}(U, R) &= -\partial_\alpha \big( U R - P[R \bar U] + P[U \bar R] \big), \\
   \mathcal{N}_2^{(2)}(U, R) &= -\frac{1}{2} \partial_\alpha (R^2) - \partial_\alpha P[|R|^2] - i U^2 + i \beta U U_{\alpha\alpha} + i \beta \partial_\alpha \!\left(\frac{3}{2} U U_\alpha + \frac{1}{2} P[U_\alpha \bar U - U \bar U_\alpha]\right).
   \end{aligned}
   \tag{2.24}
   $$
4. *(Mass-conservation identity.) Writing $W = X_W + i Y_W$ and $\mathcal{V} := -F(1 + W_\alpha) = \mathcal{V}_1 + i \mathcal{V}_2$ (real and imaginary parts), and $G(W, Q) := Q_\alpha - F(1 + W_\alpha) = Q_\alpha + \mathcal{V}$, we have*
   $$
   \operatorname{Im} G(W, Q) = \partial_\alpha (Y_W \mathcal{V}_1) - (\mathcal{V}_2 X_{W,\alpha} + Y_W \mathcal{V}_{1,\alpha}).
   \tag{2.25}
   $$

*Proof.*
(1) Since $Q_\alpha / J = R / \bar Z = R(1 - \bar Y)$ and $\bar Q_\alpha / J = \bar R / Z = \bar R(1 - Y)$, applying $P$ (with $P R = R$, $P \bar R = 0$) gives $F = R - P[R \bar Y - Y \bar R]$. Also $F + \frac{\bar R}{Z} = P[R/\bar Z] - P[\bar R/Z] + (P + \bar P)[\bar R/Z] = b$. Next, $\frac{U_\alpha}{J^{1/2} Z} = U_\alpha Z^{-3/2} \bar Z^{-1/2} = -2 h_{1,\alpha}(1 + \bar h_1)$; subtracting its conjugate and applying $P$ (with $P h_{1,\alpha} = h_{1,\alpha}$, $P \bar h_{1,\alpha} = 0$) gives (2.20).

(2) Differentiating $W_t = -F Z + \mathfrak{g}$ gives $U_t = \mathcal{N}_1(U, R) + \mathfrak{g}_\alpha$. Since $Q_\alpha = R Z$, differentiating the $Q$-equation yields
$$
Z R_t + R (U_t + (F Z)_\alpha) + F Z R_\alpha - i U + \partial_\alpha P[|R|^2] + i \beta \partial_\alpha \mathcal{K}(U) = \mathfrak{k}_\alpha.
$$
Using $U_t + (F Z)_\alpha = \mathfrak{g}_\alpha$, $F Z = b Z - \bar R$, and $-\bar R R_\alpha + P[\bar R R_\alpha + R \bar R_\alpha] = -\bar P[\bar R R_\alpha] + P[R \bar R_\alpha] = i a$, and dividing by $Z$, gives (2.21)–(2.22). For (2.23), Leibniz's rule gives $(R Z)^{(4)} - R Z^{(4)} = Z R^{(4)} + 4 R''' U' + 6 R'' U'' + 4 R' U'''$.

(3) Expanding $Y = U + O(U^2)$, $h_1 = -\frac{1}{2} U + \frac{3}{8} U^2 + O(U^3)$ (so $-2 h_{1,\alpha} = U_\alpha - \frac{3}{2} U U_\alpha + O(U^3)$ and $-2(h_{1,\alpha}\bar h_1 - h_1 \bar h_{1,\alpha}) = -\frac{1}{2}(U_\alpha \bar U - U \bar U_\alpha) + O(U^3)$), $b = R + \bar R + O_2$, and noting $-\bar R R_\alpha - i a = -\partial_\alpha P[|R|^2]$ and $\frac{i U}{1 + U} = i U - i U^2 + O(U^3)$, yields (2.24).

(4) Write $F = f_1 + i f_2$; by (2.1), $f_2 = \operatorname{Im} Q_\alpha / J$. Then $\mathcal{V}_1 = -f_1(1 + X_{W,\alpha}) + f_2 Y_{W,\alpha}$ and $\mathcal{V}_2 = -f_1 Y_{W,\alpha} - f_2(1 + X_{W,\alpha})$, so $\mathcal{V}_2(1 + X_{W,\alpha}) - Y_{W,\alpha} \mathcal{V}_1 = -f_2((1 + X_{W,\alpha})^2 + Y_{W,\alpha}^2) = -f_2 J = -\operatorname{Im} Q_\alpha$. Hence $\operatorname{Im} G = \operatorname{Im} Q_\alpha + \mathcal{V}_2 = -\mathcal{V}_2 X_{W,\alpha} + Y_{W,\alpha} \mathcal{V}_1 = \partial_\alpha(Y_W \mathcal{V}_1) - (\mathcal{V}_2 X_{W,\alpha} + Y_W \mathcal{V}_{1,\alpha})$. $\square$

---

## 3. Resonance Analysis

For $\beta > 0$, recall $\omega_\beta(\kappa) = \sqrt{|\kappa| + \beta |\kappa|^3}$ (written $\omega(\kappa)$ when $\beta$ is fixed). For $\kappa > 0$,
$$
\omega_\beta'(\kappa) = \frac{1 + 3\beta \kappa^2}{2\sqrt{\kappa + \beta \kappa^3}} > 0, \qquad
\omega_\beta''(\kappa) = \frac{3\beta^2 \kappa^4 + 6\beta \kappa^2 - 1}{4 \kappa^{3/2} (1 + \beta \kappa^2)^{3/2}}.
\tag{3.1}
$$
Since $3 u^2 + 6 u - 1 = 3(u + 1)^2 - 4$, the unique positive inflection point is $\kappa_c(\beta) := \sqrt{\beta_0 / \beta}$ with $\beta_0 = \frac{2}{\sqrt{3}} - 1$: $\omega_\beta'' < 0$ on $(0, \kappa_c(\beta))$ and $\omega_\beta'' > 0$ on $(\kappa_c(\beta), \infty)$. Also note the exact scaling identity
$$
\omega_\beta(q x) = q^{1/2} \omega_{\beta q^2}(x) \qquad \forall\, q > 0,\ x \in \mathbb{R}.
\tag{3.2}
$$

**Lemma 3.1 (Exact three-wave and harmonic resonance structure).**
*Let $\beta > 0$.*
1. *For every integer $j \ge 2$, $\omega_\beta(j)^2 - j^2 \omega_\beta(1)^2 = j(j - 1)(\beta j - 1)$.*
2. *Define $f_\beta(x) := \omega_\beta(x) + \omega_\beta(1 - x) - \omega_\beta(1)$ for $x \in \mathbb{R}$. Then $f_\beta(x) > \omega_\beta(x)$ for $x < 0$, $f_\beta(x) > \omega_\beta(x - 1)$ for $x > 1$, and $f_\beta(0) = f_\beta(1) = 0$. For $x \in (0, 1)$, setting $p := x(1 - x) \in (0, \frac{1}{4}]$ and*
   $$
   Q_\beta(p) := 4\beta^2 p^2 - (9\beta^2 + 8\beta) p + 4(1 + \beta),
   \tag{3.3}
   $$
   *we have*
   $$
   f_\beta(x) = \frac{p\, Q_\beta(p)}{\big(\omega_\beta(x) + \omega_\beta(1 - x) + \omega_\beta(1)\big)\Big(2\sqrt{p(1 + \beta(1 - 2p) + \beta^2 p^2)} + 3\beta p\Big)}.
   \tag{3.4}
   $$
   *The polynomial $Q_\beta$ is strictly decreasing on $[0, \frac{1}{4}]$ with $Q_\beta(0) = 4(1 + \beta) > 0$ and $Q_\beta(\frac{1}{4}) = 2(2 - \beta)(1 + \beta)$. Hence: (a) if $\beta \in (0, 2)$, then $f_\beta(x) > 0$ on $(0, 1)$; (b) if $\beta = 2$, $f_2$ vanishes on $(0, 1)$ solely at $x_*(2) = \frac{1}{2}$ and is positive elsewhere; (c) if $\beta > 2$, $Q_\beta$ has the unique root $p_*(\beta) = \frac{9\beta + 8 - \sqrt{\beta(81\beta + 80)}}{8\beta} \in (0, \frac{1}{4})$, so $f_\beta$ vanishes on $(0, 1)$ solely at $x_*(\beta) = \frac{1}{2}(1 - \sqrt{1 - 4 p_*(\beta)})$ and $1 - x_*(\beta)$, with $f_\beta > 0$ on $(0, x_*(\beta)) \cup (1 - x_*(\beta), 1)$ and $f_\beta < 0$ on $(x_*(\beta), 1 - x_*(\beta))$.*
3. *Define $h_\beta(\kappa) := \omega_\beta(\kappa) - \omega_\beta(\kappa - 1) - \omega_\beta(1)$ for $\kappa \in \mathbb{R}$. Then $h_\beta(\kappa) < -\omega_\beta(1)$ for $\kappa < 0$, $h_\beta(\kappa) < -\omega_\beta(1 - \kappa)$ for $\kappa \in (0, 1)$, and $h_\beta(0) = -2\omega_\beta(1)$, $h_\beta(1) = 0$. On $(1, \infty)$, there is a unique root $\kappa_*(\beta) = 1 + y_*(\beta) \in (1, 2 + \beta^{-1})$, depending continuously on $\beta > 0$, such that $h_\beta < 0$ on $(1, \kappa_*(\beta))$, $h_\beta > 0$ on $(\kappa_*(\beta), \infty)$, and $h_\beta'(\kappa) > 0$ for all $\kappa \ge \kappa_*(\beta)$. Moreover, for $y > 0$, $\operatorname{sgn} h_\beta(1 + y) = \operatorname{sgn} S_\beta(y)$ where*
   $$
   S_\beta(y) := 9\beta^2 y (1 + y)^2 - 4(1 + \beta)(1 + \beta y^2) = 9\beta^2 y^3 + (14\beta^2 - 4\beta) y^2 + 9\beta^2 y - 4(1 + \beta),
   \tag{3.5}
   $$
   *with $S_\beta(1) = 4(2\beta - 1)(4\beta + 1)$, so $\kappa_*(\beta) > 2$ for $\beta < \frac{1}{2}$, $\kappa_*(\frac{1}{2}) = 2$, and $\kappa_*(\beta) \in (1, 2)$ for $\beta > \frac{1}{2}$.*
4. *For every $\beta \ge 2$, we have $\kappa_c(\beta) < \frac{1}{2}$, $\omega_\beta'(x_*(\beta)) \le \omega_\beta'(1 - x_*(\beta)) < \omega_\beta'(1)$, and $0 < \kappa_*(\beta) - 1 < x_*(\beta) \le 1 - x_*(\beta) < 1 < \kappa_*(\beta)$.*

*Proof.*
(1) $\omega_\beta(j)^2 - j^2 \omega_\beta(1)^2 = j + \beta j^3 - j^2 - \beta j^2 = j(j - 1)(\beta j - 1)$.

(2) Since $\omega_\beta$ is strictly increasing on $[0, \infty)$, if $x < 0$ then $1 - x > 1$ so $\omega_\beta(1 - x) > \omega_\beta(1)$; if $x > 1$ then $\omega_\beta(x) > \omega_\beta(1)$. For $x \in (0, 1)$, using $x^3 + (1 - x)^3 = 1 - 3p$ and $(1 + \beta x^2)(1 + \beta(1 - x)^2) = 1 + \beta(1 - 2p) + \beta^2 p^2$,
$$
(\omega_\beta(x) + \omega_\beta(1 - x))^2 - \omega_\beta(1)^2 = 2\sqrt{p(1 + \beta(1 - 2p) + \beta^2 p^2)} - 3\beta p.
$$
Multiplying numerator and denominator by $2\sqrt{p(1 + \beta(1 - 2p) + \beta^2 p^2)} + 3\beta p > 0$ gives (3.4), since $4(1 + \beta(1 - 2p) + \beta^2 p^2) - 9\beta^2 p = Q_\beta(p)$. For $p \in [0, \frac{1}{4}]$, $Q_\beta'(p) = 8\beta^2 p - 9\beta^2 - 8\beta \le -\beta(7\beta + 8) < 0$. Direct evaluation gives $Q_\beta(0) = 4(1 + \beta)$, $Q_\beta(\frac{1}{4}) = 2(2 - \beta)(1 + \beta)$, and discriminant $(9\beta^2 + 8\beta)^2 - 64\beta^2(1 + \beta) = \beta^3(81\beta + 80) > 0$. Since $Q_\beta$ has positive leading coefficient and $Q_\beta(0) > 0 > Q_\beta(\frac{1}{4})$ for $\beta > 2$, its smaller root $p_*(\beta)$ is the unique root in $(0, \frac{1}{4})$.

(3) For $\kappa < 0$, $|\kappa| < 1 - \kappa = |\kappa - 1|$ gives $\omega_\beta(\kappa) < \omega_\beta(\kappa - 1)$; for $\kappa \in (0, 1)$, $\omega_\beta(\kappa) < \omega_\beta(1)$. On $(0, \infty)$, let $g_\beta(y) := h_\beta(1 + y)$, so $g_\beta'(y) = \omega_\beta'(1 + y) - \omega_\beta'(y)$. Since $\omega_\beta'$ is strictly decreasing on $(0, \kappa_c]$ and strictly increasing on $[\kappa_c, \infty)$: $g_\beta'(y) < 0$ whenever $1 + y \le \kappa_c$; $g_\beta'(y) > 0$ whenever $y \ge \kappa_c$; and on $(\max(0, \kappa_c - 1), \kappa_c)$ we have $g_\beta''(y) = \omega_\beta''(1 + y) - \omega_\beta''(y) > 0$. Since $\lim_{y \to 0^+} g_\beta'(y) = -\infty$ and $g_\beta'(\kappa_c) > 0$, there is a unique $y_m \in (0, \kappa_c)$ with $g_\beta' < 0$ on $(0, y_m)$ and $g_\beta' > 0$ on $(y_m, \infty)$. Moreover, $\omega_\beta(1 + y)^2 - (\omega_\beta(1) + \omega_\beta(y))^2 = 3\beta y(1 + y) - 2\sqrt{y(1 + \beta)(1 + \beta y^2)}$, whose sign equals that of $S_\beta(y)$. At $y = 1 + \beta^{-1}$,
$$
\beta S_\beta(1 + \beta^{-1}) = 32\beta^3 + 56\beta^2 + 29\beta + 5 > 0,
$$
so $g_\beta(1 + \beta^{-1}) > 0$. Since $g_\beta(0) = 0$ and $g_\beta(y_m) < 0$, $g_\beta$ has a unique root $y_*(\beta) \in (y_m, 1 + \beta^{-1})$, with $g_\beta < 0$ on $(0, y_*)$, $g_\beta > 0$ on $(y_*, \infty)$, and $g_\beta'(y) > 0$ for all $y \ge y_*$. Continuity of $y_*(\beta)$ follows from the implicit function theorem (as $g_\beta'(y_*(\beta)) > 0$). Finally, $S_\beta(1) = 4(2\beta - 1)(4\beta + 1)$ compares $y_*(\beta)$ with $1$.

(4) Since $\frac{4}{3} < \frac{9}{4}$, we have $\beta_0 = \frac{2}{\sqrt{3}} - 1 < \frac{1}{2}$, so for $\beta \ge 2$, $\kappa_c(\beta)^2 = \beta_0 / \beta < \frac{1}{4}$, i.e., $\kappa_c(\beta) < \frac{1}{2}$. Hence $\omega_\beta$ is strictly convex on $[\frac{1}{2}, \infty)$. Put $x_* = x_*(\beta) \in (0, \frac{1}{2}]$. Since $\frac{1}{2} \le 1 - x_* < 1$, we have $\omega_\beta'(1 - x_*) < \omega_\beta'(1)$. If $\beta = 2$, $x_* = \frac{1}{2} = 1 - x_*$; if $\beta > 2$, $f_\beta > 0$ on $(0, x_*)$ and $f_\beta < 0$ on $(x_*, \frac{1}{2}]$, so $f_\beta'(x_*) = \omega_\beta'(x_*) - \omega_\beta'(1 - x_*) \le 0$. Thus $\omega_\beta'(x_*) \le \omega_\beta'(1 - x_*) < \omega_\beta'(1)$. Finally, strict convexity of $\omega_\beta$ on $[1 - x_*, 1 + x_*] \subset [\frac{1}{2}, \infty)$ implies $\omega_\beta(1 + x_*) - \omega_\beta(1) > \omega_\beta(1) - \omega_\beta(1 - x_*) = \omega_\beta(x_*)$, so $g_\beta(x_*) > 0$, and therefore $y_*(\beta) < x_*$ by part 3. $\square$

For $q > 0$ and $k \in \mathbb{R}$, define the three low-frequency phase functions and the four high-frequency phase functions ($s_1, s_2 \in \{+1, -1\}$):
$$
\begin{aligned}
\Omega_1(k, q) &:= \omega(k) - \omega(k - q) - \omega(q), \qquad
\Omega_2(k, q) := \omega(k) + \omega(q - k) - \omega(q), \\
\Omega_3(k, q) &:= \omega(k) + \omega(q + k) + \omega(q), \qquad
\Omega_{s_1, s_2}^{\mathrm{hi}}(k, q) := \omega(q) + s_1 \omega(k) - s_2 \omega(k + q).
\end{aligned}
\tag{3.6}
$$
By (3.2), $\Omega_1(k, q) = q^{1/2} h_{\beta q^2}(k/q)$ and $\Omega_2(k, q) = q^{1/2} f_{\beta q^2}(k/q)$, so the unique nontrivial root of $\Omega_1(\cdot, q) = 0$ is $\kappa_*(q) := q\, \kappa_*(\beta q^2)$, which depends continuously on $q > 0$.

**Lemma 3.2 (Choice of frequency parameters and uniform lower bounds).**
*Fix $\beta > 0$, write $\kappa_* := \kappa_*(\beta) > 1$, and set $K := \kappa_* + 4$. There exist constants $\delta_0, \delta_1, c_{\mathrm{nr}} > 0$ (and, when $\beta \ge 2$, also $\delta_2, \gamma > 0$), depending only on $\beta$, with $\delta_1 \le \frac{1}{64}$ and $2\delta_0 \le \frac{1}{4}\min(1, \kappa_* - 1)$, such that for all $q \in [1 - \delta_1, 1 + \delta_1]$:*
1. *$\kappa_*(q) - q \ge 4\delta_0$ and $\kappa_*(q) \le \kappa_* + \frac{1}{2} = K - \frac{7}{2}$.*
2. *For all $k \in \mathbb{R}$ with $|k| \le K + 4$: $\Omega_3(k, q) \ge c_{\mathrm{nr}}$; if $|k| \le 2\delta_0$, then $|\Omega_1(k, q)| \ge c_{\mathrm{nr}}$; if $|k - q| \le 2\delta_0$, then $|\Omega_1(k, q)| \ge \frac{1}{2} |k - q|^{1/2}$; if $|k| \ge K + 1$ or $|k - q| \ge K + 1$, then $|\Omega_1(k, q)| \ge c_{\mathrm{nr}}$.*
3. *If $\beta \in (0, 2)$, then for all $k \in \mathbb{R}$ with $|k| \le K + 4$,*
   $$
   \Omega_2(k, q) \ge c_{\mathrm{nr}} \min\!\big(1, |k|^{1/2}, |q - k|^{1/2}\big).
   \tag{3.7}
   $$
4. *If $\beta \ge 2$, let $x_* := x_*(\beta) \in (0, \frac{1}{2}]$ and set $I_r := [x_* - r\delta_2, x_* + r\delta_2] \cup [1 - x_* - r\delta_2, 1 - x_* + r\delta_2]$ for $r > 0$. Then $\delta_1 \le \frac{1}{4}\delta_2$, $I_5 \subset (\kappa_* - 1 + 2\delta_2, 1 - 2\delta_2) \subset (2\delta_0, K + 1)$, $\kappa_*(q) - q \le \kappa_* - 1 + \delta_2$, $0 < \omega'(k) \le c_g - \gamma$ for all $k \in I_5$, and:*
   - *for all $k \in I_4$, $|\Omega_1(k, q)| \ge c_{\mathrm{nr}}$ and $|\Omega_1(k + q, q)| \ge c_{\mathrm{nr}}$;*
   - *for all $k \in [-K - 4, K + 4]$ such that either $k \notin I_1$ or $q - k \notin I_1$, $|\Omega_2(k, q)| \ge c_{\mathrm{nr}} \min(1, |k|^{1/2}, |q - k|^{1/2})$.*
5. *(High frequencies.) For all $k \ge K - 3$ and all $q \in [1 - \delta_1, 1 + \delta_1]$,*
   $$
   |\Omega_{+,+}^{\mathrm{hi}}(k, q)| \ge c_{\mathrm{nr}} k^{1/2}, \quad
   |\Omega_{-,-}^{\mathrm{hi}}(k, q)| \ge c_{\mathrm{nr}} k^{1/2}, \quad
   |\Omega_{+,-}^{\mathrm{hi}}(k, q)| \ge c_{\mathrm{nr}} k^{3/2}, \quad
   |\Omega_{-,+}^{\mathrm{hi}}(k, q)| \ge c_{\mathrm{nr}} k^{3/2}.
   \tag{3.8}
   $$

*Proof.*
Let $M_\omega := \max_{r \in [1/2, 3/2]} \omega'(r)$. Choose $\delta_0 > 0$ so that $2\delta_0 \le \frac{1}{4}\min(1, \kappa_* - 1)$ and $M_\omega \sqrt{2\delta_0} \le \frac{1}{2}$. For any $q \in [\frac{3}{4}, \frac{5}{4}]$ and $|k - q| \le 2\delta_0$, we have $k \in [\frac{1}{2}, \frac{3}{2}]$, $|\omega(k) - \omega(q)| \le M_\omega |k - q| \le \frac{1}{2}|k - q|^{1/2}$, and $\omega(k - q) \ge |k - q|^{1/2}$, so $|\Omega_1(k, q)| \ge \frac{1}{2}|k - q|^{1/2}$ and $\Omega_2(k, q) \ge \frac{1}{2}|q - k|^{1/2}$; symmetrically, for $|k| \le 2\delta_0$, $\Omega_2(k, q) \ge \frac{1}{2}|k|^{1/2}$.

By continuity of $\kappa_*(q)$ at $q = 1$, choose $\delta_1 \in (0, \frac{1}{64}]$ so that $\kappa_*(q) - q \ge \frac{1}{2}(\kappa_* - 1) \ge 4\delta_0$ and $\kappa_*(q) \le \kappa_* + \frac{1}{2}$ for all $q \in [1 - \delta_1, 1 + \delta_1]$, proving (1). For (2), $\Omega_3(k, q) \ge \omega(q) \ge \omega(\frac{1}{2})$. If $|k| \le 2\delta_0 \le \frac{1}{4}$, then $k < q - \frac{1}{2}$, so $\Omega_1(k, q) < -\min(\omega(q), \omega(\frac{1}{2})) = -\omega(\frac{1}{2})$ by Lemma 3.1(3). If $|k| \ge K + 1$ or $|k - q| \ge K + 1$, then either $k < 0$ (giving $\Omega_1(k, q) < -\omega(\frac{1}{2})$) or $k \ge K + 1 - q > K - \frac{1}{2} > \kappa_*(q) + 3$, where $\Omega_1(k, q) > 0$ and is bounded below on the compact set by continuity.

For (3), shrink $\delta_1$ so that $\beta(1 + \delta_1)^2 \le \beta_{\max} < 2$. For $k \notin [0, q]$, Lemma 3.1(2) gives $\Omega_2(k, q) \ge \min(|k|^{1/2}, |q - k|^{1/2})$. For $k \in [0, q]$ with $|k| \le 2\delta_0$ or $|q - k| \le 2\delta_0$, we already have $\Omega_2(k, q) \ge \frac{1}{2}\min(|k|^{1/2}, |q - k|^{1/2})$. On the compact set $\{(k, q) : q \in [1 - \delta_1, 1 + \delta_1],\, 2\delta_0 \le k \le q - 2\delta_0\}$, $\Omega_2 > 0$ by Lemma 3.1(2)(a), giving (3.7).

For (4), by Lemma 3.1(4) and continuity of $\omega'$, set $\gamma := \frac{1}{2}(c_g - \omega'(1 - x_*)) > 0$ and choose $\delta_2 > 0$ small enough that $I_5 \subset (\kappa_* - 1 + 2\delta_2, 1 - 2\delta_2)$ and $0 < \omega'(k) \le c_g - \gamma$ on $I_5$ (note $2\delta_0 \le \frac{1}{4}(\kappa_* - 1) < \kappa_* - 1$). Shrink $\delta_1 \le \min(\frac{1}{4}\delta_2, \delta_0)$ so that $\kappa_*(q) - q \le \kappa_* - 1 + \delta_2$ (and $[2\delta_0, q - 2\delta_0] \subset [\delta_0, 1 - \delta_0]$). For $k \in I_4$, we have $k < q - \delta_2$ (so $\Omega_1(k, q) < -\omega(\delta_2)$) and $k + q > \kappa_*(q) + \delta_2$ (so $\Omega_1(k + q, q) > 0$, bounded below by compactness). If $k \notin I_1$ or $q - k \notin I_1$, then since $|q - 1| \le \frac{1}{4}\delta_2$ and $I_{3/4}$ is symmetric under $k \mapsto 1 - k$, we have $k \notin I_{3/4}$. On the compact set $\{k \in [\delta_0, 1 - \delta_0] : k \notin \operatorname{int}(I_{3/4})\}$, $\Omega_2(k, 1)$ is nonzero by Lemma 3.1(2)(b)–(c); shrinking $\delta_1$ further (using uniform continuity of $\Omega_2$) gives $|\Omega_2(k, q)| \ge c > 0$ for all $k \in [2\delta_0, q - 2\delta_0] \setminus I_{3/4}$ (note $2\delta_0 < \kappa_* - 1 < x_* - 5\delta_2$). The remaining regions $k \notin [2\delta_0, q - 2\delta_0]$ are handled as in (3).

For (5), let $k \ge K - 3 = \kappa_* + 1$ and $q \in [1 - \delta_1, 1 + \delta_1] \subset [\frac{1}{2}, \frac{3}{2}]$. Then $k + q \ge \kappa_* + 2 - \delta_1 > \kappa_*(q) + 1$, so $-\Omega_{+,+}^{\mathrm{hi}}(k, q) = \Omega_1(k + q, q) > 0$. By the mean-value theorem, $\omega(k + q) - \omega(k) \ge q \min_{r \in [k, k+q]} \omega'(r) \ge \frac{1}{2} \cdot \frac{3}{2} \sqrt{\beta}\, k^{1/2} (1 + (\beta k^2)^{-1})^{-1/2}$, so for $k \ge K_1(\beta)$ sufficiently large, $\Omega_1(k + q, q) \ge \frac{1}{4} \sqrt{\beta}\, k^{1/2}$, while on the compact set $[K - 3, K_1(\beta)] \times [1 - \delta_1, 1 + \delta_1]$, $\Omega_1(k + q, q) > 0$ has a positive minimum. Moreover, $\Omega_{-,-}^{\mathrm{hi}}(k, q) = \Omega_1(k + q, q) + 2\omega(q) > \Omega_1(k + q, q)$, $\Omega_{+,-}^{\mathrm{hi}}(k, q) \ge \omega(k) \ge \sqrt{\beta}\, k^{3/2}$, and $-\Omega_{-,+}^{\mathrm{hi}}(k, q) = \omega(k) + (\omega(k + q) - \omega(q)) > \omega(k) \ge \sqrt{\beta}\, k^{3/2}$. $\square$

---

## 4. Construction of the Quartic-Order Approximate Solution

Fix $\beta \in (0, \infty) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$ and let $\delta_1 \in (0, \frac{1}{64}]$ be as in Lemma 3.2. Write (2.13) as $\mathcal{L}(W, Q) = (G(W, Q), K(W, Q))^{\mathsf{T}}$, where
$$
\mathcal{L}(W, Q) := \begin{pmatrix} W_t + Q_\alpha \\ Q_t - i W + i \beta W_{\alpha\alpha} \end{pmatrix}, \qquad
\begin{aligned}
G(W, Q) &:= Q_\alpha - F(1 + W_\alpha), \\
K(W, Q) &:= -F Q_\alpha - P\!\left[\frac{|Q_\alpha|^2}{J}\right] - i \beta \big(\mathcal{K}(W_\alpha) - W_{\alpha\alpha}\big).
\end{aligned}
\tag{4.1}
$$
Fix an even smooth cutoff $\chi_{\mathrm{tr}} \in C_c^\infty(\mathbb{R})$ with $0 \le \chi_{\mathrm{tr}} \le 1$, $\chi_{\mathrm{tr}} \equiv 1$ on $[-\frac{1}{2}, \frac{1}{2}]$, and $\operatorname{supp} \chi_{\mathrm{tr}} \subset [-1, 1]$, and set $\Pi_\varepsilon := \chi_{\mathrm{tr}}(\varepsilon D_X / \delta_1)$.

**Proposition 4.1 (Quartic-order approximate solution).**
*Let $\beta \in (0, \infty) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$, $n \ge 9$, $s_A = n + 10$, and $T_0, C_0 > 0$. Let $A \in C([0, T_0]; H^{s_A}(\mathbb{R}; \mathbb{C}))$ solve the nondimensionalized NLS (1.6) with $\sup_{T \in [0, T_0]} \|A(\cdot, T)\|_{H^{s_A}} \le C_0$. Set $\theta := \alpha - \omega_0 t$, $X := \varepsilon(\alpha - c_g t)$, $T := \varepsilon^2 t$, $B_1 := 2 i \bar A$, $\tilde B_1 := \Pi_\varepsilon B_1$, and define the single-branch leading packet*
$$
W_1(t, \alpha) := \varepsilon \tilde B_1(X, T) e^{-i\theta}, \qquad Q_1(t, \alpha) := \frac{\omega(D)}{|D|} W_1(t, \alpha).
\tag{4.2}
$$
*Then there exist $\varepsilon_1 > 0$ (depending only on $\beta, n, T_0, C_0$) and, for every $\varepsilon \in (0, \varepsilon_1)$, a pair $(W^\varepsilon, Q^\varepsilon) \in C^1([0, T_0 \varepsilon^{-2}]; H^\infty_- \times H^\infty_-)$, with $(W^\varepsilon(0), Q^\varepsilon(0))$ determined solely by $A(\cdot, 0)$, $\varepsilon$, and $\beta$, such that for every integer $N \ge 0$ there is $C_N = C_N(\beta, n, N, T_0, C_0) > 0$ satisfying, uniformly for $t \in [0, T_0 \varepsilon^{-2}]$:*
1. *$\operatorname{supp} \widehat{W_1}(t), \operatorname{supp} \widehat{Q_1}(t) \subset [-1 - \delta_1, -1 + \delta_1]$ and $\operatorname{supp} \widehat{W^\varepsilon}(t), \operatorname{supp} \widehat{Q^\varepsilon}(t) \subset [-5, 0]$.*
2. *$\|W_1\|_{\mathcal{A}^N} + \|Q_1\|_{\mathcal{A}^N} + \|W^\varepsilon\|_{\mathcal{A}^N} + \|Q^\varepsilon\|_{\mathcal{A}^N} \le C_N \varepsilon$ and $\|W^\varepsilon\|_{H^N} + \|Q^\varepsilon\|_{H^N} \le C_N \varepsilon^{1/2}$, with $\|(D + 1) W_1\|_{\mathcal{A}^N} \le C_N \varepsilon^2$.*
3. *$\|W^\varepsilon - W_1\|_{\mathcal{A}^N} + \|Q^\varepsilon - Q_1\|_{\mathcal{A}^N} \le C_N \varepsilon^2$ and $\|W^\varepsilon - W_1\|_{H^N} + \|Q^\varepsilon - Q_1\|_{H^N} \le C_N \varepsilon^{3/2}$.*
4. *$\|\operatorname{Im} W^\varepsilon - \eta_{\mathrm{NLS}}\|_{H^n} + \|\operatorname{Re} Q^\varepsilon - \psi_{\mathrm{NLS}}\|_{H^n} \le C_n \varepsilon^{3/2}$ and $\|\operatorname{Im} W^\varepsilon - \eta_{\mathrm{NLS}}\|_{W^{n,\infty}} + \|\operatorname{Re} Q^\varepsilon - \psi_{\mathrm{NLS}}\|_{W^{n,\infty}} \le C_n \varepsilon^2$.*
5. *$\partial_t W_1 = i \omega(D) W_1 + e_1$ and $\partial_t Q_1 = i \omega(D) Q_1 + \frac{\omega(D)}{|D|} e_1$ with $\operatorname{supp} \widehat{e_1}(t) \subset [-1 - \delta_1, -1 + \delta_1]$ and $\|e_1\|_{\mathcal{A}^N} \le C_N \varepsilon^3$.*
6. *The residual $(g^\varepsilon, k^\varepsilon)^{\mathsf{T}} := \mathcal{L}(W^\varepsilon, Q^\varepsilon) - (G(W^\varepsilon, Q^\varepsilon), K(W^\varepsilon, Q^\varepsilon))^{\mathsf{T}}$ satisfies $\|g^\varepsilon\|_{H^N} + \|k^\varepsilon\|_{H^N} \le C_N \varepsilon^{9/2}$.*
7. *Setting $U^\varepsilon := W^\varepsilon_\alpha$, $R^\varepsilon := Q^\varepsilon_\alpha / (1 + W^\varepsilon_\alpha)$, $U_0 := W_{1,\alpha}$, $R_0 := Q_{1,\alpha}$, we have $\|U^\varepsilon - U_0\|_{\mathcal{A}^N} + \|R^\varepsilon - R_0\|_{\mathcal{A}^N} \le C_N \varepsilon^2$ (and $\|W^\varepsilon_\alpha\|_{\mathcal{A}^{n+6}} \le \frac{1}{8}$ for $\varepsilon \in (0, \varepsilon_1)$).*

*Proof.*
*Step 1: Two-scale algebra and linear operators.* Since $A$ solves (1.6), $B_1 = 2 i \bar A$ satisfies $|B_1|^2 = 4 |A|^2$ and
$$
\partial_T B_1 = -\frac{i}{2} \omega_2 \partial_X^2 B_1 - \frac{i \nu}{4} |B_1|^2 B_1,
\tag{4.3}
$$
so $B_1 \in C([0, T_0]; H^{s_A}) \cap C^1([0, T_0]; H^{s_A - 2})$. For a two-scale profile $U(X, T) e^{-i j \theta}$ ($j \in \mathbb{Z}$), $\partial_\alpha$ and $\partial_t$ act as $(-i j + \varepsilon \partial_X)$ and $(i j \omega_0 - \varepsilon c_g \partial_X + \varepsilon^2 \partial_T)$, so
$$
\mathcal{L}\big(U(X, T) e^{-i j \theta}\big) = e^{-i j \theta} \Big( M_j + \varepsilon N_j \partial_X + \varepsilon^2 (I \partial_T + S \partial_X^2) \Big) U(X, T),
\tag{4.4}
$$
with
$$
M_j = \begin{pmatrix} i j \omega_0 & -i j \\ -i(1 + \beta j^2) & i j \omega_0 \end{pmatrix}, \qquad
N_j = \begin{pmatrix} -c_g & 1 \\ 2\beta j & -c_g \end{pmatrix}, \qquad
S = \begin{pmatrix} 0 & 0 \\ i \beta & 0 \end{pmatrix}.
$$
For $j \ge 2$, $\det M_j = j(1 + \beta j^2) - j^2(1 + \beta) = j(j - 1)(\beta j - 1)$, so $M_2, M_3, M_4$ are invertible because $\beta \notin \{\frac{1}{2}, \frac{1}{3}, \frac{1}{4}\}$. For $j = 1$, $V_1 := (1, \omega_0)^{\mathsf{T}}$ and $L_1 := (\omega_0, 1)$ satisfy $M_1 V_1 = 0$, $L_1 M_1 = 0$, and $L_1 V_1 = 2\omega_0$. Whenever $L_1 (r_1, r_2)^{\mathsf{T}} = \omega_0 r_1 + r_2 = 0$, the vector $B V_1 + (0, i r_1)^{\mathsf{T}}$ solves $M_1 u = (r_1, r_2)^{\mathsf{T}}$ for every scalar $B$. Moreover, $L_1 N_1 V_1 = \omega_0^2 - 2 c_g \omega_0 + 2\beta = 0$, the vector $u_{1,2}^{\mathrm{p}} := (0, i(c_g - \omega_0))^{\mathsf{T}}$ solves $M_1 u_{1,2}^{\mathrm{p}} = -N_1 V_1$, and since $c_g - \omega_0 = \frac{\beta - 1}{2\omega_0}$,
$$
L_1 (S V_1 + N_1 u_{1,2}^{\mathrm{p}}) = i\big(\beta - (c_g - \omega_0)^2\big) = i \frac{3\beta^2 + 6\beta - 1}{4(1 + \beta)} = i \omega_0 \omega_2 = 2\omega_0 \left(\frac{i}{2} \omega_2\right).
\tag{4.5}
$$

Let $(G^{(\le 4)}, K^{(\le 4)})$ denote the degree-$\le 4$ homogeneous Taylor truncations of $(G, K)$ in $(W_\alpha, \bar W_\alpha, W_{\alpha\alpha}, \bar W_{\alpha\alpha}, Q_\alpha, \bar Q_\alpha)$, obtained by expanding $J^{-1} = (1 + W_\alpha)^{-1}(1 + \bar W_\alpha)^{-1}$ and $(1 + W_\alpha)^{-3/2}(1 + \bar W_\alpha)^{-1/2}$ to total degree $3$ and keeping terms of total degree $2, 3, 4$ in $(W, Q)$. Define the formal two-scale projection $\mathbb{P}$ on $\sum_{j \in \mathbb{Z}} f_j(X) e^{-i j \theta}$ by $\mathbb{P}(f_j e^{-i j \theta}) = f_j e^{-i j \theta}$ for $j \ge 1$, $(P_X f_0)$ for $j = 0$, and $0$ for $j \le -1$. Note that if $\operatorname{supp} \widehat{f_j} \subset [-\frac{1}{4\varepsilon}, \frac{1}{4\varepsilon}]$, then $\mathbb{P}(f_j(X) e^{-i j \theta}) = P_\alpha(f_j(X) e^{-i j \theta})$ identically (since $\varepsilon > 0$ preserves the sign of frequencies at $j = 0$, and $-j \pm \frac{1}{4}$ has the sign of $-j$ for $j \neq 0$). Also, because $(G, K)$ depend on $(W, Q)$ strictly through $(W_\alpha, W_{\alpha\alpha}, Q_\alpha)$ and are at least quadratic, any zero-mode term $\varepsilon^m (W_{0,m}, Q_{0,m})$ contributes to $(W_\alpha, Q_\alpha)$ at order $\varepsilon^{m+1}$ and hence to $(G^{(\le 4)}, K^{(\le 4)})$ only at order $\varepsilon^{m+2}$ and higher.

*Step 2: Algebraic construction of the envelopes up to order $\varepsilon^4$.* Given any pair of smooth-enough functions $(b_1, b_2)$ of $X$ (we will first take $(B_1, B_2)$ to define $B_2$, and then plug in $(\tilde B_1, \tilde B_2)$), set $\dot b_1 := -\frac{i}{2} \omega_2 b_{1,XX} - \frac{i\nu}{4} |b_1|^2 b_1$, and expand
$$
\mathbf{W} = \sum_{m=1}^4 \varepsilon^m \sum_{j=0}^m W_{j,m}(X) e^{-i j \theta}, \qquad
\mathbf{Q} = \sum_{m=1}^4 \varepsilon^m \sum_{j=0}^m Q_{j,m}(X) e^{-i j \theta},
$$
with $U_{j,m} := (W_{j,m}, Q_{j,m})^{\mathsf{T}}$, $U_{0,1} = 0$, $Q_{0,4} = 0$, and $W_{0,m}, Q_{0,m} \in L^2_-(\mathbb{R}_X)$. Let $(G_{j,m}, K_{j,m})$ denote the coefficient of $\varepsilon^m e^{-i j \theta}$ in $(G^{(\le 4)}(\mathbf{W}, \mathbf{Q}), K^{(\le 4)}(\mathbf{W}, \mathbf{Q}))$ evaluated with $\partial_\alpha \mapsto -i j + \varepsilon \partial_X$ and $P \mapsto \mathbb{P}$. We determine $U_{j,m}$ recursively without circularity:

- *Order $m = 1$:* $U_{1,1} := b_1 V_1$.
- *Order $m = 2$:* Here $\mathbf{W}_\alpha$ at $O(\varepsilon)$ is $-i b_1 e^{-i\theta}$, $\mathbf{W}_{\alpha\alpha}$ is $-b_1 e^{-i\theta}$, and $\mathbf{Q}_\alpha$ is $-i \omega_0 b_1 e^{-i\theta}$. Thus $Q_{1,\alpha} \bar W_{1,\alpha} = \omega_0 |b_1|^2$ is real, so $G_{0,2} = G_{1,2} = G_{2,2} = 0$. In $K^{(2)} = -Q_\alpha^2 - \mathbb{P}[|Q_\alpha|^2] + i\beta \mathbb{P}[(\frac{3}{2} W_\alpha + \frac{1}{2}\bar W_\alpha) W_{\alpha\alpha} - \mathrm{c.c.}]$:
  - at $j = 0$: $K_{0,2} = -\omega_0^2 P_X[|b_1|^2] + i\beta P_X[\frac{1}{2}(i\bar b_1)(-b_1) - \frac{1}{2}(-i b_1)(-\bar b_1)] = (-(1+\beta) + \beta) P_X[|b_1|^2] = -P_X[|b_1|^2]$. Set $W_{0,2} := i K_{0,2} = -i P_X[|b_1|^2]$.
  - at $j = 1$: $K_{1,2} = 0$. Set $U_{1,2} := b_2 V_1 + b_{1,X} u_{1,2}^{\mathrm{p}} = (b_2,\, \omega_0 b_2 + i(c_g - \omega_0) b_{1,X})^{\mathsf{T}}$.
  - at $j = 2$: $K_{2,2} = -(-i\omega_0 b_1)^2 + i\beta \cdot \frac{3}{2}(-i b_1)(-b_1) = (1 + \beta - \frac{3}{2}\beta) b_1^2 = (1 - \frac{\beta}{2}) b_1^2$. (At $\beta = \frac{1}{2}$, $K_{2,2} = \frac{3}{4} b_1^2 \neq 0$.) Set $U_{2,2} := M_2^{-1}(0, K_{2,2})^{\mathsf{T}} = c_{22} b_1^2 V_1$ with $c_{22} := \frac{i(2 - \beta)}{2(2\beta - 1)}$.
- *Order $m = 3$:*
  - at $j = 0$: $G_{0,3}$ comes solely from $P_X[Q_\alpha \bar W_\alpha - \bar Q_\alpha W_\alpha]$ at $O(\varepsilon^3)$ (cubic terms in $e^{\pm i\theta}$ have odd $j$, and $W_{0,2}, Q_{0,2}$ enter only at $O(\varepsilon^4)$). The $b_2$-contribution $(-i\omega_0 b_2)(i\bar b_1) + (-i\omega_0 b_1)(i\bar b_2) = \omega_0(b_2 \bar b_1 + b_1 \bar b_2)$ is real and cancels; the remaining terms use $(-i b_1, b_{1,X})$ and $(-i\omega_0 b_1, c_g b_{1,X})$, yielding $G_{0,3} = i(c_g - \omega_0) P_X \partial_X(|b_1|^2)$. Setting $Q_{0,2} := -i \omega_0 P_X[|b_1|^2]$ (independent of $b_2$) gives $-c_g W_{0,2,X} + Q_{0,2,X} = i(c_g - \omega_0) P_X \partial_X(|b_1|^2) = G_{0,3}$. Then set $W_{0,3} := i(K_{0,3} + c_g Q_{0,2,X})$.
  - at $j = 1$: neither $b_2$ nor $b_{1,X}$ nor $(W_{0,2}, Q_{0,2})$ enters $(G_{1,3}, K_{1,3})$ (by parity of $j$ and $\varepsilon$-degree); $(G_{1,3}, K_{1,3})$ comes purely from the unmodulated profile $w = \varepsilon b_1 e^{-i\theta} + \varepsilon^2 c_{22} b_1^2 e^{-2i\theta}$ and $q = \omega_0 w$. Since $\frac{w_\alpha - \bar w_\alpha}{(1+w_\alpha)(1+\bar w_\alpha)} = (1 - \frac{1}{1+w_\alpha}) - (1 - \frac{1}{1+\bar w_\alpha})$, applying $\mathbb{P}$ gives $F = \omega_0 \frac{w_\alpha}{1 + w_\alpha}$, so $F(1 + w_\alpha) = \omega_0 w_\alpha = q_\alpha$ and hence $G_{1,3} = 0$, while $F q_\alpha = \omega_0^2 \frac{w_\alpha^2}{1+w_\alpha}$ has only harmonics $j \ge 2$. Writing $\gamma_2 := -2 i c_{22} = \frac{2 - \beta}{2\beta - 1} \in \mathbb{R}$, so $w_\alpha = \varepsilon(-i b_1) e^{-i\theta} + \varepsilon^2 \gamma_2 b_1^2 e^{-2i\theta}$ and $w_{\alpha\alpha} = \varepsilon(-b_1) e^{-i\theta} + \varepsilon^2(-2 i \gamma_2 b_1^2) e^{-2i\theta}$, the $O(\varepsilon^3) e^{-i\theta}$ coefficient of $-\omega_0^2 |w_\alpha|^2 (1 - w_\alpha - \bar w_\alpha)$ is $-i(1 + \beta)(\gamma_2 + 1) |b_1|^2 b_1 = -i \frac{(1+\beta)^2}{2\beta - 1} |b_1|^2 b_1$. For $h := w_{\alpha\alpha}(1 - \frac{3}{2} w_\alpha - \frac{1}{2}\bar w_\alpha + \frac{15}{8} w_\alpha^2 + \frac{3}{4}|w_\alpha|^2 + \frac{3}{8}\bar w_\alpha^2)$, the $e^{-i\theta}$ coefficient is $(-\gamma_2 - \frac{3}{4}) |b_1|^2 b_1$ and the $e^{+i\theta}$ coefficient is $(\frac{1}{2}\gamma_2 + \frac{3}{8}) |b_1|^2 \bar b_1$, so the $e^{-i\theta}$ coefficient of $-i\beta(h - \bar h)$ is $+i\beta(\frac{3}{2}\gamma_2 + \frac{9}{8}) |b_1|^2 b_1$. Adding gives
    $$
    K_{1,3} = -i \frac{8(1 + \beta)^2 - 12\beta(2 - \beta) - 9\beta(2\beta - 1)}{8(2\beta - 1)} |b_1|^2 b_1 = -i \frac{8 + \beta + 2\beta^2}{8(2\beta - 1)} |b_1|^2 b_1 = -2\omega_0 \left(\frac{i \nu}{4}\right) |b_1|^2 b_1.
    \tag{4.6}
    $$
    By (4.5), (4.6), and the definition of $\dot b_1$, the right-hand side $r_{1,3} := (G_{1,3}, K_{1,3})^{\mathsf{T}} - N_1 U_{1,2,X} - S U_{1,1,XX} - \dot b_1 V_1$ satisfies $L_1 r_{1,3} = 0$. Set $U_{1,3} := (0, i r_{1,3}^{(1)})^{\mathsf{T}}$; note that $U_{1,3}$ depends on $b_2$ solely through $b_{2,X} u_{1,2}^{\mathrm{p}}$.
  - at $j = 2, 3$: set $U_{2,3} := M_2^{-1}\big((G_{2,3}, K_{2,3})^{\mathsf{T}} - N_2 U_{2,2,X}\big)$ (whose $b_2$-dependence is solely $2 c_{22} b_1 b_2 V_1$) and $U_{3,3} := M_3^{-1}(G_{3,3}, K_{3,3})^{\mathsf{T}}$ (independent of $b_2$).
- *Order $m = 4$:* Note that $W_{0,3}, Q_{0,3}, W_{0,4}$ and all $U_{j,4}$ enter $(G, K)$ only at $O(\varepsilon^5)$, so $(G_{j,4}, K_{j,4})$ are already determined.
  - at $j = 1$: since $b_2$ enters $U_{1,2}$ as $b_2 V_1$, $U_{2,3}$ as $2 c_{22} b_1 b_2 V_1$, and $U_{1,3}$ as $b_{2,X} u_{1,2}^{\mathrm{p}}$ (and does not enter $U_{1,1}, U_{2,2}, W_{0,2}, Q_{0,2}, U_{3,3}$, while $U_{1,3}$ enters $G_{1,4}, K_{1,4}$ not at all by $j$-parity, and $\partial_X$ on $b_2$ enters $(G, K)$ at $j = 1$ only at $O(\varepsilon^5)$), the $b_2$-dependence of $(G_{1,4}, K_{1,4})$ is precisely the directional derivative of $(G_{1,3}, K_{1,3})$ under $b_1 \mapsto b_1 + \varepsilon b_2$, namely $(0, -2\omega_0 \frac{i\nu}{4}(2|b_1|^2 b_2 + b_1^2 \bar b_2))^{\mathsf{T}}$. By (4.5), defining
    $$
    \mathcal{S}_4(b_1) := \frac{1}{2\omega_0} L_1 \Big[ (G_{1,4}, K_{1,4})^{\mathsf{T}} - N_1 U_{1,3,X} - S U_{1,2,XX} - \dot b_{1,X} u_{1,2}^{\mathrm{p}} \Big]\Big|_{b_2 = 0}
    \tag{4.7}
    $$
    and setting $\dot b_2 := -\frac{i}{2}\omega_2 b_{2,XX} - \frac{i\nu}{4}(2|b_1|^2 b_2 + b_1^2 \bar b_2) + \mathcal{S}_4(b_1)$, the vector $r_{1,4} := (G_{1,4}, K_{1,4})^{\mathsf{T}} - N_1 U_{1,3,X} - S U_{1,2,XX} - \dot b_2 V_1 - \dot b_{1,X} u_{1,2}^{\mathrm{p}}$ satisfies $L_1 r_{1,4} = 0$. Set $U_{1,4} := (0, i r_{1,4}^{(1)})^{\mathsf{T}}$.
  - at $j = 2, 3, 4$: set $\dot U_{2,2} := 2 c_{22} b_1 \dot b_1 V_1$, $U_{2,4} := M_2^{-1}\big((G_{2,4}, K_{2,4})^{\mathsf{T}} - N_2 U_{2,3,X} - S U_{2,2,XX} - \dot U_{2,2}\big)$, $U_{3,4} := M_3^{-1}\big((G_{3,4}, K_{3,4})^{\mathsf{T}} - N_3 U_{3,3,X}\big)$, and $U_{4,4} := M_4^{-1}(G_{4,4}, K_{4,4})^{\mathsf{T}}$.
  - at $j = 0$: let $\dot D_T$ denote the formal derivation acting on polynomials in $(b_1, \bar b_1, b_2, \bar b_2)$ (commuting with $\partial_X$, $P_X$, and conjugation) via $\dot D_T b_1 = \dot b_1$, $\dot D_T b_2 = \dot b_2$, and set $\partial_t^{\mathrm{f}} := i j \omega_0 - \varepsilon c_g \partial_X + \varepsilon^2 \dot D_T$. By construction, $\partial_t^{\mathrm{f}} \mathbf{W} = \mathcal{V} := -\mathbf{F}(1 + \mathbf{W}_\alpha)$ holds identically at orders $m = 1, 2, 3$ for all $j$. Since $\mathbf{W}$ and $\mathbf{W}_\alpha$ start at $O(\varepsilon)$, replacing $\mathcal{V}$ by $\partial_t^{\mathrm{f}} \mathbf{W}$ in the second term of (2.25) changes nothing through order $m = 4$ (and note $\operatorname{Im} \mathbf{F} = \operatorname{Im} \mathbf{Q}_\alpha / \mathbf{J}$ holds through $m = 4$ in the two-scale algebra because $\operatorname{Im}(2 i \mathbb{P}[f]) = f$ for every real two-scale series $f$). Thus, writing $\mathbf{W} = X_W + i Y_W$ and $\mathcal{V} = \mathcal{V}_1 + i \mathcal{V}_2$, we obtain at $(m, j) = (4, 0)$:
    $$
    \operatorname{Im}\!\big(\partial_t^{\mathrm{f}} \mathbf{W} + \mathbf{Q}_\alpha - G^{(\le 4)}\big)_{0,4}
    = \dot D_T \mathcal{M}_{2,0} - c_g \partial_X \mathcal{M}_{3,0} + \partial_X \big(\operatorname{Im} Q_{0,3} - (Y_W \mathcal{V}_1)_{0,3}\big),
    $$
    where $\mathcal{M}_{m,0} := (Y_W + Y_W X_{W,\alpha})_{0,m}$. At $m = 2$, $Y_{W,1} = \frac{1}{2i}(b_1 e^{-i\theta} - \bar b_1 e^{i\theta}) = \operatorname{Re}(-i b_1 e^{-i\theta}) = X_{W,1,\alpha}$, so $(Y_W X_{W,\alpha})_{0,2} = \frac{1}{2}|b_1|^2$, while $\operatorname{Im} W_{0,2} = \operatorname{Im}(-i P_X[|b_1|^2]) = -\frac{1}{2}|b_1|^2$. Hence $\mathcal{M}_{2,0} \equiv 0$ and $\dot D_T \mathcal{M}_{2,0} \equiv 0$. Setting
    $$
    Q_{0,3} := 2 i P_X \big[ (Y_W \mathcal{V}_1)_{0,3} + c_g \mathcal{M}_{3,0} \big] \in L^2_-(\mathbb{R}_X)
    \tag{4.8}
    $$
    makes $\operatorname{Im}(\partial_t^{\mathrm{f}} \mathbf{W} + \mathbf{Q}_\alpha - G^{(\le 4)})_{0,4} = 0$. Because $W_{0,2}, W_{0,3}, Q_{0,3}, G_{0,4}$ all lie in $L^2_-(\mathbb{R}_X)$ (the product of two $\mathbb{P}$-holomorphic series is $\mathbb{P}$-holomorphic), applying $2 i P_X$ yields $-c_g W_{0,3,X} + Q_{0,3,X} + \dot D_T W_{0,2} = G_{0,4}$ identically. Finally, set $W_{0,4} := i(K_{0,4} + c_g Q_{0,3,X} - \dot D_T Q_{0,2} - i \beta W_{0,2,XX}) \in L^2_-(\mathbb{R}_X)$, where $\dot D_T W_{0,2} = -i P_X(\dot b_1 \bar b_1 + b_1 \overline{\dot b_1})$ and $\dot D_T Q_{0,2} = \omega_0 \dot D_T W_{0,2}$.

By inspection of the recursion, every $U_{j,m}$ is a finite sum of products (and $P_X$-projections/conjugates thereof) of $b_1, b_2$ and their $\partial_X$-derivatives of order at most $3$ on $b_1$ and at most $2$ on $b_2$, of total homogeneous degree at most $4$ in $(b_1, b_2)$ (counting $\dot b_1$ as degree $\le 3$ and $\dot b_2$ as degree $\le 4$; indeed, $U_{1,4}, U_{2,4}, W_{0,4}$ contain at most $4$ factors of $b_1, b_2$). Moreover, $\mathcal{S}_4(b_1)$ involves at most $3$ $\partial_X$-derivatives of $b_1$ and is locally Lipschitz from $H^{r+3}$ to $H^r$ for every $r \ge 1$.

*Step 3: Solving for $B_2$ and truncating in frequency.* Since $B_1 \in C([0, T_0]; H^{s_A})$, we have $\mathcal{S}_4(B_1) \in C([0, T_0]; H^{s_A - 3})$. Consider the linear inhomogeneous Cauchy problem
$$
\partial_T B_2 + \frac{i}{2} \omega_2 \partial_X^2 B_2 + \frac{i \nu}{4} \big(2 |B_1|^2 B_2 + B_1^2 \bar B_2\big) = \mathcal{S}_4(B_1), \qquad B_2(\cdot, 0) = 0.
\tag{4.9}
$$
Since $e^{-i \frac{\omega_2}{2} T \partial_X^2}$ is unitary on $H^{s_A - 3}$ (including when $\omega_2 = 0$) and $B_2 \mapsto -\frac{i\nu}{4}(2|B_1|^2 B_2 + B_1^2 \bar B_2)$ is bounded on $H^{s_A - 3}$ with norm $\le L_0 = L_0(\beta, s_A, C_0)$, the Duhamel map is a $\frac{1}{2}$-contraction on $C([0, T_0]; H^{s_A - 3})$ under the equivalent norm $\sup_{T \in [0, T_0]} e^{-2 L_0 T} \|B_2(T)\|_{H^{s_A - 3}}$. Hence (4.9) has a unique solution $B_2 \in C([0, T_0]; H^{s_A - 3}) \cap C^1([0, T_0]; H^{s_A - 5})$ with $\|B_2\|_{C_T H^{s_A - 3}} + \|\partial_T B_2\|_{C_T H^{s_A - 5}} \le C(\beta, n, T_0, C_0)$.

Now set $\tilde B_1 := \Pi_\varepsilon B_1$ and $\tilde B_2 := \Pi_\varepsilon B_2$, and define $(W^\varepsilon, Q^\varepsilon)$ by plugging $(b_1, b_2) = (\tilde B_1, \tilde B_2)$ into the formulas of Step 2 (evaluated at $X = \varepsilon(\alpha - c_g t)$, $T = \varepsilon^2 t$). Since $B_2(\cdot, 0) = 0$, $(W^\varepsilon(0), Q^\varepsilon(0))$ depends only on $A(\cdot, 0)$, $\varepsilon$, and $\beta$. Because $\operatorname{supp} \widehat{\tilde B_i} \subset [-\delta_1/\varepsilon, \delta_1/\varepsilon]$, every $U_{j,m}$ has $X$-Fourier support in $[-4\delta_1/\varepsilon, 4\delta_1/\varepsilon]$, so $U_{j,m}(X, T) e^{-i j \theta}$ has $\alpha$-Fourier support in $[-j - 4\delta_1, -j + 4\delta_1]$ (and in $[-4\delta_1, 0]$ for $j = 0$). Since $4\delta_1 \le \frac{1}{16}$, this proves (1). Furthermore, every product of at most $4$ factors from $(W^\varepsilon, Q^\varepsilon)$ and their conjugates has $X$-Fourier support in $[-16\delta_1/\varepsilon, 16\delta_1/\varepsilon] \subset [-\frac{1}{4\varepsilon}, \frac{1}{4\varepsilon}]$, so $\mathbb{P} = P_\alpha$ identically in evaluating $(G^{(\le 4)}(W^\varepsilon, Q^\varepsilon), K^{(\le 4)}(W^\varepsilon, Q^\varepsilon))$, and the output has $\alpha$-Fourier support in $[-17, 0]$.

*Step 4: Verification of bounds (2)–(7).* For any $f \in H^1_X$ with $\operatorname{supp} \hat f \subset [-4\delta_1/\varepsilon, 4\delta_1/\varepsilon]$ and $g(\alpha) = \varepsilon^m f(\varepsilon(\alpha - c_g t)) e^{-i j \theta}$, we have $|\hat g(\xi)| = \varepsilon^{m-1} |\hat f((\xi + j)/\varepsilon)|$, so
$$
\|g\|_{L^2_\alpha} = \varepsilon^{m - 1/2} \|f\|_{L^2_X}, \qquad
\|g\|_{\mathcal{A}^0_\alpha} = \varepsilon^m \|f\|_{\mathcal{A}^0_X} \le \pi^{-1/2} \varepsilon^m \|f\|_{H^1_X},
\tag{4.10}
$$
and because $\operatorname{supp} \hat g \subset [-5, 0]$, $\|g\|_{H^N_\alpha} \le 6^N \|g\|_{L^2_\alpha}$ and $\|g\|_{\mathcal{A}^N_\alpha} \le 6^N \|g\|_{\mathcal{A}^0_\alpha}$. Since $s_A - 5 = n + 5 \ge 14$, every $U_{j,m}$ is bounded in $C_T H^6_X \cap C^1_T H^2_X$ uniformly in $\varepsilon$ (indeed, $\partial_T U_{j,m}$ uses at most $\partial_T \tilde B_1 \in H^{s_A - 2} \subset H^{17}$ and $\partial_T \tilde B_2 \in H^{s_A - 5} \subset H^{14}$, differentiated at most $3$ and $2$ times in $X$, respectively). Also $\|(D + 1) W_1\|_{\mathcal{A}^0} = \varepsilon^2 \|\tilde B_{1,X}\|_{\mathcal{A}^0_X} \le C \varepsilon^2$, and since $|\frac{\omega(\xi)}{|\xi|} - \omega_0| \le C |\xi + 1|$ on $[-1 - \delta_1, -1 + \delta_1]$, we have $\|Q_1 - \omega_0 W_1\|_{\mathcal{A}^N} \le C_N \varepsilon^2$ and $\|Q_1 - \omega_0 W_1\|_{H^N} \le C_N \varepsilon^{3/2}$. This proves (2) and (3). Choosing $\varepsilon_1 \in (0, 1)$ small enough that $C_{n+7} \varepsilon_1 \le \frac{1}{8}$ (so $\|W^\varepsilon_\alpha\|_{\mathcal{A}^{n+6}} \le \frac{1}{8}$ and $C_2 \varepsilon_1 \le \frac{1}{8}$), writing $R^\varepsilon - R_0 = (Q^\varepsilon_\alpha - Q_{1,\alpha}) + Q^\varepsilon_\alpha \varphi_{-1}(W^\varepsilon_\alpha)$, and applying the $\mathcal{A}^N$ bound of Lemma 2.1(7) (with $\|W^\varepsilon_\alpha\|_{\mathcal{A}^0} \le \frac{1}{8}$) yields (7) for every $N \ge 0$ with $\varepsilon_1$ independent of $N$.

For (4), note $\operatorname{Im}(\varepsilon B_1 e^{-i\theta}) = \eta_{\mathrm{NLS}}$ and $\operatorname{Re}(\varepsilon \omega_0 B_1 e^{-i\theta}) = \psi_{\mathrm{NLS}}$. Since $\operatorname{supp} \widehat{(I - \Pi_\varepsilon) B_1} \subset \{|\xi_X| \ge \delta_1/(2\varepsilon)\}$, for $\varepsilon \in (0, 1)$ we have $(1 + |1 - \varepsilon \xi_X|)^{n+1} \le C (\varepsilon |\xi_X|)^{n+1} \le C (2/\delta_1)^{s_A - n - 1} \varepsilon^{s_A} |\xi_X|^{s_A}$ on that support, so
$$
\|\varepsilon (B_1 - \tilde B_1)(X, T) e^{-i\theta}\|_{H^{n+1}_\alpha} \le C \varepsilon^{s_A + 1/2} \|B_1\|_{H^{s_A}_X} \le C \varepsilon^{n + 10},
$$
which controls both $H^n$ and $W^{n,\infty}$ (via Lemma 2.1(1)). Combining with (3) and $\|Q_1 - \omega_0 W_1\|$ yields (4).

For (5), put $\rho_1 := \partial_T \tilde B_1 - \dot b_1(\tilde B_1)$ and $\rho_2 := \partial_T \tilde B_2 - \dot b_2(\tilde B_1, \tilde B_2)$. Using $\|(I - \Pi_\varepsilon) h\|_{H^r_X} \le C \varepsilon^{q - r} \|h\|_{H^q_X}$ ($0 \le r \le q$), we get $\|\rho_1\|_{H^4_X} \le C \varepsilon^{s_A - 4}$ and (since $\mathcal{S}_4(B_1) \in H^{s_A - 3}$ and $B_2 \in H^{s_A - 3}$) $\|\rho_2\|_{H^4_X} \le C \varepsilon^{s_A - 7} \le C \varepsilon^{12}$. Now $\partial_t W_1 = i(\omega_0 - c_g(D + 1) + \frac{1}{2}\omega_2(D + 1)^2) W_1 + \varepsilon^3 (-\frac{i\nu}{4}|\tilde B_1|^2 \tilde B_1 + \rho_1) e^{-i\theta}$ (check: on $\xi = -1 + \eta$, $\omega(-1 + \eta) = \omega(1 - \eta) = \omega_0 - c_g \eta + \frac{1}{2}\omega_2 \eta^2 + O(|\eta|^3)$, and $-\varepsilon c_g \partial_X = -i c_g (D + 1)$, $-\frac{i}{2}\omega_2 \varepsilon^2 \partial_X^2 = +\frac{i}{2}\omega_2 (D + 1)^2$). Since $|\omega(\xi) - (\omega_0 - c_g(\xi + 1) + \frac{1}{2}\omega_2(\xi + 1)^2)| \le C |\xi + 1|^3$ on $[-1 - \delta_1, -1 + \delta_1]$, we have $\|(D + 1)^3 W_1\|_{\mathcal{A}^0} \le C \varepsilon^4 \|\tilde B_1\|_{H^4_X}$, and $\|-\frac{i\nu}{4}|\tilde B_1|^2 \tilde B_1 + \rho_1\|_{\mathcal{A}^0_X} \le C$, so $\|e_1\|_{\mathcal{A}^0} \le C \varepsilon^3$. Because $e_1 = \partial_t W_1 - i \omega(D) W_1$ inherits $\operatorname{supp} \widehat{e_1} \subset [-1 - \delta_1, -1 + \delta_1]$ from $W_1$, it follows that $\|e_1\|_{\mathcal{A}^N} \le 3^N \|e_1\|_{\mathcal{A}^0} \le C_N \varepsilon^3$.

For (6), decompose $(g^\varepsilon, k^\varepsilon)^{\mathsf{T}} = \big[\mathcal{L}(W^\varepsilon, Q^\varepsilon) - (G^{(\le 4)}, K^{(\le 4)})^{\mathsf{T}}\big] - (G^{(\ge 5)}, K^{(\ge 5)})^{\mathsf{T}}$. In the first bracket, all terms of order $\varepsilon^1, \dots, \varepsilon^4$ with $\partial_T$ replaced by $\dot D_T$ vanish identically by Step 2. What remains is: (a) the discrepancy $\varepsilon^2 (\partial_T - \dot D_T)$ acting on $\varepsilon U_{1,1}$ and $\varepsilon^2 U_{j,2}$ ($j = 0, 1, 2$), bounded in $L^2_\alpha$ by $C \varepsilon^{5/2} (\|\rho_1\|_{H^1_X} + \|\rho_2\|_{L^2_X}) \le C \varepsilon^{14}$; and (b) finitely many terms of the form $\varepsilon^m f(X, T) e^{-i j \theta}$ with $5 \le m \le 21$ and $\|f\|_{L^2_X} \le C$ (coming from $\varepsilon N_j \partial_X U_{j,4}$, $\varepsilon^2 (I \partial_T + S \partial_X^2)(U_{j,3}, U_{j,4})$, and the $\varepsilon^{\ge 5}$ cross-terms of $(G^{(\le 4)}, K^{(\le 4)})$), bounded in $L^2_\alpha$ by $C \varepsilon^{9/2}$. Since the entire first bracket is supported in $[-17, 0]$, its $H^N_\alpha$ norm is $\le 18^N C \varepsilon^{9/2}$. For $(G^{(\ge 5)}, K^{(\ge 5)})$, expand $J^{-1} = \sum_{a, b \ge 0} (-1)^{a+b} (W^\varepsilon_\alpha)^a (\bar W^\varepsilon_\alpha)^b$ and $(1 + W^\varepsilon_\alpha)^{-3/2}(1 + \bar W^\varepsilon_\alpha)^{-1/2} = \sum_{a, b \ge 0} \binom{-3/2}{a}\binom{-1/2}{b} (W^\varepsilon_\alpha)^a (\bar W^\varepsilon_\alpha)^b$. By Lemma 2.1(1),(3), every monomial $f_1 \cdots f_j$ of degree $j \ge 4$ in $(W^\varepsilon_\alpha, \bar W^\varepsilon_\alpha, W^\varepsilon_{\alpha\alpha}, \bar W^\varepsilon_{\alpha\alpha}, Q^\varepsilon_\alpha, \bar Q^\varepsilon_\alpha)$ satisfies $\|P(f_1 \cdots f_j)\|_{H^N} \le \|f_1 \cdots f_j\|_{H^N} \le j^{N+1} (C_2 \varepsilon)^{j-1} C_{N+2} \varepsilon^{1/2}$ (and for the degree-$j \ge 4$ pieces $F^{(j)}$ of $F$ multiplying $W^\varepsilon_\alpha$ or $Q^\varepsilon_\alpha$, Lemma 2.1(2) gives $\|F^{(j)} W^\varepsilon_\alpha\|_{H^N} + \|F^{(j)} Q^\varepsilon_\alpha\|_{H^N} \le C_{N+1} \varepsilon \|F^{(j)}\|_{H^N}$). Since $C_2 \varepsilon_1 \le \frac{1}{8}$ and $|\binom{-3/2}{a}|, |\binom{-1/2}{b}| \le 2^{a+b}$, summing over all terms of total degree $\ge 5$ yields $\|(G^{(\ge 5)}, K^{(\ge 5)})\|_{H^N} \le C_N \varepsilon^{9/2}$ for every $N \ge 0$ with $\varepsilon_1$ independent of $N$. $\square$


---

## 5. Low-Frequency Modified Energy and Proof of Proposition 1.3

Throughout Sections 5 and 6, fix $\beta \in (0, \infty) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$, $n = s + 1 \ge 9$, $s_A = n + 10$, $T_0, C_0 > 0$, and let $K = \kappa_* + 4$, $\delta_0, \delta_1, c_{\mathrm{nr}}$ (and $\delta_2, \gamma$ when $\beta \ge 2$) be the constants of Lemma 3.2. Let $(W^\varepsilon, Q^\varepsilon)$ and $(W_1, Q_1)$ be given by Proposition 4.1 for $\varepsilon \in (0, \varepsilon_1)$. For $\mu \in [0, \varepsilon^{10}]$, consider a solution $(W, Q) \in C^1(I; X_{n+4})$ on an open interval $I \subset (0, T_0 \varepsilon^{-2})$ of the fourth-order parabolically regularized system
$$
\begin{cases}
W_t + F(1 + W_\alpha) = -\mu \partial_\alpha^4 W, \\
Q_t + F Q_\alpha - i W + P\!\left[\dfrac{|Q_\alpha|^2}{J}\right] + i \beta \mathcal{K}(W_\alpha) = -\mu \partial_\alpha^4 Q.
\end{cases}
\tag{5.1}
$$
Set $w := W - W^\varepsilon$, $q := Q - Q^\varepsilon$, and $E_0(t) := \|(w(t), q(t))\|_{\mathcal{H}^n} = \|w\|_{H^n} + \|q\|_{\dot H^{1/2}} + \|q_\alpha\|_{H^{n-3/2}}$. (To avoid collision with $q$, we denote the carrier Fourier variable in $[1 - \delta_1, 1 + \delta_1]$ by $\ell$ throughout Sections 5 and 6.) We work under the bootstrap assumption
$$
E_0(t) \le \varepsilon^2, \qquad \varepsilon \in (0, \varepsilon_2),
\tag{5.2}
$$
where $\varepsilon_2 \in (0, \min(\varepsilon_1, \frac{1}{8}))$ depends only on $(\beta, n, T_0, C_0)$ and will be chosen sufficiently small below (in particular, $\|W_\alpha\|_{\mathcal{A}^0} \le \|W^\varepsilon_\alpha\|_{\mathcal{A}^0} + \pi^{-1/2} E_0 \le \frac{1}{8} + \varepsilon^2 \le \frac{3}{16} < \frac{1}{4}$). All constants $C$ in Sections 5 and 6 depend only on $(\beta, n, T_0, C_0)$ (never on $\varepsilon$, $\mu$, $C_1$, or any bootstrap constant $M$).

### 5.1. Quadratic-accurate Zakharov proxy

For any $(W, Q) \in H^5_- \times H^5_-$ with $\|W_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$, write $W = X_W + i Y_W$ and $Q = \Phi_Q + i \Psi_Q$ (real and imaginary parts), and define the real-valued proxy variables
$$
\eta_*(W) := Y_W - X_W Y_{W,\alpha}, \qquad \psi_*(W, Q) := \Phi_Q - X_W \Phi_{Q,\alpha},
\tag{5.3}
$$
together with the quadratic Zakharov bilinear forms
$$
\mathcal{Z}_1(\eta, \psi) := -\partial_\alpha(\eta \psi_\alpha) - |D|(\eta |D|\psi), \qquad
\mathcal{Z}_2(\psi, \tilde\psi) := -\frac{1}{2} \psi_\alpha \tilde\psi_\alpha + \frac{1}{2} (|D|\psi)(|D|\tilde\psi).
$$

**Lemma 5.1 (Quadratic Zakharov reduction).**
1. *If $(W, Q) \in C^1(I; H^5_- \times H^5_-)$ has $\|W_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$ and satisfies $W_t + F(1 + W_\alpha) = \mathfrak{g}$ and $Q_t + F Q_\alpha - i W + P[|Q_\alpha|^2 / J] + i \beta \mathcal{K}(W_\alpha) = \mathfrak{k}$, then*
   $$
   \begin{aligned}
   \partial_t \eta_* &= |D| \psi_* + \mathcal{Z}_1(\eta_*, \psi_*) + \mathcal{R}_1(W, Q_\alpha) + \mathfrak{f}_1, \\
   \partial_t \psi_* &= -(1 - \beta \partial_\alpha^2) \eta_* + \mathcal{Z}_2(\psi_*, \psi_*) + \mathcal{R}_2(W, Q_\alpha) + \mathfrak{f}_2,
   \end{aligned}
   \tag{5.4}
   $$
   *where $\mathfrak{f}_1 := \operatorname{Im} \mathfrak{g} - (\operatorname{Re} \mathfrak{g}) Y_{W,\alpha} - X_W \operatorname{Im} \mathfrak{g}_\alpha$, $\mathfrak{f}_2 := \operatorname{Re} \mathfrak{k} - (\operatorname{Re} \mathfrak{g}) \Phi_{Q,\alpha} - X_W \operatorname{Re} \mathfrak{k}_\alpha$, and $\mathcal{R}_1, \mathcal{R}_2$ are cubic-and-higher expressions depending only on $(W, Q_\alpha)$ (not on undifferentiated $Q$).*
2. *Under (5.1)–(5.2), set $\tilde\eta := \eta_*(W) - \eta_*(W^\varepsilon)$, $\tilde\psi := \psi_*(W, Q) - \psi_*(W^\varepsilon, Q^\varepsilon)$, $\eta^{(0)} := \operatorname{Im} W_1$, and $\psi^{(0)} := \operatorname{Re} Q_1$. Then $\|\tilde\eta - \operatorname{Im} w\|_{H^2} + \|\tilde\psi - \operatorname{Re} q\|_{H^2} \le C \varepsilon E_0$, and*
   $$
   \begin{aligned}
   \partial_t \tilde\eta &= |D| \tilde\psi + \mathcal{Z}_1(\eta^{(0)}, \tilde\psi) + \mathcal{Z}_1(\tilde\eta, \psi^{(0)}) + \mathfrak{h}_1, \\
   \partial_t \tilde\psi &= -(1 - \beta \partial_\alpha^2) \tilde\eta + 2 \mathcal{Z}_2(\psi^{(0)}, \tilde\psi) + \mathfrak{h}_2,
   \end{aligned}
   \tag{5.5}
   $$
   *with $\|\mathfrak{h}_1\|_{L^2} + \|\mathfrak{h}_2\|_{L^2} \le C (\varepsilon^2 + \mu) E_0 + C (\varepsilon^{9/2} + \mu)$.*

*Proof.*
(1) Write $J^{-1} = 1 - W_\alpha - \bar W_\alpha + \sigma_J$ with $\sigma_J := \psi_{-1}(W_\alpha) + \psi_{-1}(\bar W_\alpha) + \varphi_{-1}(W_\alpha)\varphi_{-1}(\bar W_\alpha)$, and $(1 + W_\alpha)^{-3/2}(1 + \bar W_\alpha)^{-1/2} = 1 - \frac{3}{2} W_\alpha - \frac{1}{2} \bar W_\alpha + \sigma_\kappa$ with $\sigma_\kappa := \psi_{-3/2}(W_\alpha) + \psi_{-1/2}(\bar W_\alpha) + \varphi_{-3/2}(W_\alpha)\varphi_{-1/2}(\bar W_\alpha)$. Then $F = Q_\alpha + F^{(2)} + F^{(\ge 3)}$ with $F^{(2)} := -Q_\alpha W_\alpha - P[Q_\alpha \bar W_\alpha - \bar Q_\alpha W_\alpha]$ and $F^{(\ge 3)} := P[(Q_\alpha - \bar Q_\alpha)\sigma_J]$, so $W_t = W_t^{(1)} + W_t^{(2)} + W_t^{(\ge 3)} + \mathfrak{g}$ and $Q_t = Q_t^{(1)} + Q_t^{(2)} + Q_t^{(\ge 3)} + \mathfrak{k}$, where
$$
\begin{aligned}
W_t^{(1)} &= -Q_\alpha, \qquad W_t^{(2)} = P[Q_\alpha \bar W_\alpha - \bar Q_\alpha W_\alpha], \qquad W_t^{(\ge 3)} = -F^{(2)} W_\alpha - F^{(\ge 3)}(1 + W_\alpha), \\
Q_t^{(1)} &= i W - i \beta W_{\alpha\alpha}, \qquad Q_t^{(2)} = -Q_\alpha^2 - P[|Q_\alpha|^2] + i \beta P\big[(\tfrac{3}{2} W_\alpha + \tfrac{1}{2}\bar W_\alpha) W_{\alpha\alpha} - \mathrm{c.c.}\big], \\
Q_t^{(\ge 3)} &= -(F^{(2)} + F^{(\ge 3)}) Q_\alpha - P\big[|Q_\alpha|^2 (J^{-1} - 1)\big] - i \beta P\big[W_{\alpha\alpha} \sigma_\kappa - \bar W_{\alpha\alpha} \bar \sigma_\kappa\big].
\end{aligned}
$$
Put $g_1 := \Phi_{Q,\alpha}$ and $v_1 := |D|\Phi_Q = H g_1$. Since $W, Q \in L^2_-$, we have $X_W = H Y_W$ and $\Psi_Q = -H \Phi_Q$, so $Q_\alpha = g_1 - i v_1$. At linear order, $\operatorname{Im} W_t^{(1)} = v_1 = |D|\Phi_Q$ and $\operatorname{Re} Q_t^{(1)} = -Y_W + \beta Y_{W,\alpha\alpha}$.

At quadratic order in $\partial_t \eta_*$, (2.1) gives $\operatorname{Im} W_t^{(2)} = \operatorname{Im}(Q_\alpha \bar W_\alpha) = -g_1 Y_{W,\alpha} - v_1 X_{W,\alpha}$, while $-\operatorname{Re}(W_t^{(1)}) Y_{W,\alpha} - X_W \operatorname{Im}(W_{t,\alpha}^{(1)}) = g_1 Y_{W,\alpha} - X_W v_{1,\alpha}$. Their sum is $-\partial_\alpha(X_W v_1) = -\partial_\alpha((H Y_W)(H g_1))$. Since $H Y_W + i Y_W = W$ and $H g_1 + i g_1 = i Q_\alpha$ both lie in $L^2_- \cap \mathcal{A}^0$, their product lies in $L^2_-$ by Lemma 2.1(2), so its real part equals $H$ of its imaginary part (Tricomi's identity):
$$
(H Y_W)(H g_1) - Y_W g_1 = H\big((H Y_W) g_1 + Y_W (H g_1)\big).
$$
Applying $-\partial_\alpha$ and using $\partial_\alpha H = |D|$ gives
$$
-\partial_\alpha(X_W v_1) = -\partial_\alpha(Y_W g_1) - |D|(X_W g_1 + Y_W v_1) = |D|(-X_W \Phi_{Q,\alpha}) + \mathcal{Z}_1(Y_W, \Phi_Q).
$$
At quadratic order in $\partial_t \psi_*$, (2.1) gives $\operatorname{Re}(-Q_\alpha^2 - P[|Q_\alpha|^2]) = -(g_1^2 - v_1^2) - \frac{1}{2}(g_1^2 + v_1^2) = -\frac{3}{2} g_1^2 + \frac{1}{2} v_1^2$; adding $-\operatorname{Re}(W_t^{(1)}) \Phi_{Q,\alpha} = g_1^2$ yields $\mathcal{Z}_2(\Phi_Q, \Phi_Q)$. For the capillary and gravity terms, writing $\zeta_2 := (\frac{3}{2} W_\alpha + \frac{1}{2} \bar W_\alpha) W_{\alpha\alpha} = (2 X_{W,\alpha} + i Y_{W,\alpha})(X_{W,\alpha\alpha} + i Y_{W,\alpha\alpha})$, we have $i\beta(\zeta_2 - \bar\zeta_2) = -2\beta \operatorname{Im} \zeta_2$, so by (2.1), $\operatorname{Re}(i\beta P[\zeta_2 - \bar\zeta_2]) = -\beta \operatorname{Im} \zeta_2 = -\beta(2 X_{W,\alpha} Y_{W,\alpha\alpha} + X_{W,\alpha\alpha} Y_{W,\alpha})$. Adding $-X_W \operatorname{Re}(Q_{t,\alpha}^{(1)}) = X_W Y_{W,\alpha} - \beta X_W Y_{W,\alpha\alpha\alpha}$ gives $-(1 - \beta \partial_\alpha^2)(-X_W Y_{W,\alpha})$. Collecting the remaining terms yields (5.4) with (writing $W_t^{(\ge 2)} := W_t^{(2)} + W_t^{(\ge 3)}$ and $Q_t^{(\ge 2)} := Q_t^{(2)} + Q_t^{(\ge 3)}$)
$$
\begin{aligned}
\mathcal{R}_1(W, Q_\alpha) &:= \operatorname{Im} W_t^{(\ge 3)} - (\operatorname{Re} W_t^{(\ge 2)}) Y_{W,\alpha} - X_W \operatorname{Im} W_{t,\alpha}^{(\ge 2)} + \mathcal{Z}_1(Y_W, \Phi_Q) - \mathcal{Z}_1(\eta_*, \psi_*), \\
\mathcal{R}_2(W, Q_\alpha) &:= \operatorname{Re} Q_t^{(\ge 3)} - (\operatorname{Re} W_t^{(\ge 2)}) \Phi_{Q,\alpha} - X_W \operatorname{Re} Q_{t,\alpha}^{(\ge 2)} + \mathcal{Z}_2(\Phi_Q, \Phi_Q) - \mathcal{Z}_2(\psi_*, \psi_*),
\end{aligned}
$$
which depend on $Q$ solely through $Q_\alpha$ because $|D| = H \partial_\alpha$ and $\psi_{*,\alpha} = \Phi_{Q,\alpha} - \partial_\alpha(X_W \Phi_{Q,\alpha})$.

(2) Since $n \ge 9$, Lemma 2.1(1), Proposition 4.1(2), and (5.2) give $\|W^\varepsilon\|_{\mathcal{A}^4} + \|Q^\varepsilon_\alpha\|_{\mathcal{A}^4} \le C \varepsilon$, $\|w\|_{\mathcal{A}^4} + \|q_\alpha\|_{\mathcal{A}^4} \le \pi^{-1/2}(\|w\|_{H^5} + \|q_\alpha\|_{H^5}) \le E_0 \le \varepsilon^2$, and hence $\|W\|_{\mathcal{A}^4} + \|Q_\alpha\|_{\mathcal{A}^4} \le C \varepsilon$ (with $\|W^\varepsilon_\alpha\|_{\mathcal{A}^3} + \|w_\alpha\|_{\mathcal{A}^0} \le \frac{1}{4}$). Writing $\tilde\eta - \operatorname{Im} w = -(\operatorname{Re} w) Y_{W,\alpha} - X_{W^\varepsilon} \operatorname{Im} w_\alpha$ and $\tilde\psi - \operatorname{Re} q = -(\operatorname{Re} w) \Phi_{Q,\alpha} - X_{W^\varepsilon} \operatorname{Re} q_\alpha$, Lemma 2.1(2) yields $\|\tilde\eta - \operatorname{Im} w\|_{H^2} + \|\tilde\psi - \operatorname{Re} q\|_{H^2} \le C \varepsilon E_0$. In particular, $\|\tilde\eta\|_{H^2} + \|\tilde\psi_\alpha\|_{H^1} \le C E_0$ and $\|\tilde\eta\|_{\mathcal{A}^1} + \|\tilde\psi_\alpha\|_{\mathcal{A}^1} \le C E_0 \le C \varepsilon^2$ (since $\|\tilde\psi_\alpha\|_{H^2} \le C E_0$ as well).

By Lemma 2.1(1),(2),(7), $\|\sigma_J(W)\|_{\mathcal{A}^1} + \|\sigma_\kappa(W)\|_{\mathcal{A}^1} \le C \varepsilon^2$ and $\|\sigma_J(W) - \sigma_J(W^\varepsilon)\|_{H^1} + \|\sigma_\kappa(W) - \sigma_\kappa(W^\varepsilon)\|_{H^1} \le C \varepsilon E_0$. Hence $\|W_t^{(\ge 2)}\|_{\mathcal{A}^1} + \|Q_t^{(\ge 2)}\|_{\mathcal{A}^1} \le C \varepsilon^2$, $\|W_t^{(\ge 2)}(W, Q) - W_t^{(\ge 2)}(W^\varepsilon, Q^\varepsilon)\|_{H^1} + \|Q_t^{(\ge 2)}(W, Q) - Q_t^{(\ge 2)}(W^\varepsilon, Q^\varepsilon)\|_{H^1} \le C \varepsilon E_0$, and $\|W_t^{(\ge 3)}(W, Q) - W_t^{(\ge 3)}(W^\varepsilon, Q^\varepsilon)\|_{L^2} + \|Q_t^{(\ge 3)}(W, Q) - Q_t^{(\ge 3)}(W^\varepsilon, Q^\varepsilon)\|_{L^2} \le C \varepsilon^2 E_0$. Likewise, $\eta_* - Y_W$ and $\partial_\alpha(\psi_* - \Phi_Q)$ are $O(\varepsilon^2)$ in $\mathcal{A}^1$ with differences $O(\varepsilon E_0)$ in $H^1$, so telescoping every product in $\mathcal{R}_1, \mathcal{R}_2$ gives $\|\mathcal{R}_j(W, Q_\alpha) - \mathcal{R}_j(W^\varepsilon, Q^\varepsilon_\alpha)\|_{L^2} \le C \varepsilon^2 E_0$ ($j = 1, 2$).

Subtracting (5.4) for $(W^\varepsilon, Q^\varepsilon)$ (with $(\mathfrak{g}, \mathfrak{k}) = (g^\varepsilon, k^\varepsilon)$) from (5.4) for $(W, Q)$ (with $(\mathfrak{g}, \mathfrak{k}) = (-\mu \partial_\alpha^4 W, -\mu \partial_\alpha^4 Q)$) yields (5.5), where $\mathfrak{h}_1 = \mathcal{Z}_1(\eta_*^\varepsilon - \eta^{(0)}, \tilde\psi) + \mathcal{Z}_1(\tilde\eta, \psi_*^\varepsilon - \psi^{(0)}) + \mathcal{Z}_1(\tilde\eta, \tilde\psi) + \Delta \mathcal{R}_1 + \mathfrak{f}_1 - \mathfrak{f}_1^\varepsilon$ and $\mathfrak{h}_2 = 2\mathcal{Z}_2(\psi_*^\varepsilon - \psi^{(0)}, \tilde\psi) + \mathcal{Z}_2(\tilde\psi, \tilde\psi) + \Delta \mathcal{R}_2 + \mathfrak{f}_2 - \mathfrak{f}_2^\varepsilon$. By Proposition 4.1(2),(3), $\|\eta_*^\varepsilon - \eta^{(0)}\|_{\mathcal{A}^1} + \|\partial_\alpha(\psi_*^\varepsilon - \psi^{(0)})\|_{\mathcal{A}^1} \le C \varepsilon^2$, so the $\mathcal{Z}_1, \mathcal{Z}_2$ terms in $\mathfrak{h}_1, \mathfrak{h}_2$ are bounded in $L^2$ by $C \varepsilon^2 E_0$. Finally, $\|\mathfrak{f}_1\|_{L^2} + \|\mathfrak{f}_2\|_{L^2} \le C \mu (\|W^{(4)}\|_{H^1} + \|Q_\alpha^{(3)}\|_{H^1}) \le C \mu (\varepsilon^{1/2} + E_0)$ (since $n - \frac{3}{2} \ge \frac{15}{2} > 4$) and $\|\mathfrak{f}_1^\varepsilon\|_{L^2} + \|\mathfrak{f}_2^\varepsilon\|_{L^2} \le C (\|g^\varepsilon\|_{H^1} + \|k^\varepsilon\|_{H^1}) \le C \varepsilon^{9/2}$ by Proposition 4.1(6). $\square$

### 5.2. Canonical Zakharov variables and proof of Proposition 1.3

For $k \in \mathbb{R} \setminus \{0\}$, set $\varrho(k) := \big((1 + \beta k^2)/|k|\big)^{1/4} > 0$, so that $\varrho(k) = \varrho(-k)$, $\omega(k) = |k| \varrho(k)^2 = (1 + \beta k^2) \varrho(k)^{-2}$, $\varrho(k) \omega(k)^{1/2} = \sqrt{1 + \beta k^2}$, and $\varrho(k)^{-1} \omega(k)^{1/2} = |k|^{1/2}$. Define the canonical and energy-normalized error variables in Fourier space by
$$
\hat r(k) := \frac{1}{\sqrt{2}}\!\left(\varrho(k) \widehat{\tilde\eta}(k) + i \varrho(k)^{-1} \widehat{\tilde\psi}(k)\right) \quad (k \neq 0), \qquad
\hat u(k) := \frac{1}{\sqrt{2}}\!\left(\sqrt{1 + \beta k^2}\, \widehat{\tilde\eta}(k) + i |k|^{1/2} \widehat{\tilde\psi}(k)\right),
$$
so $\hat u(k) = \omega(k)^{1/2} \hat r(k)$ for $k \neq 0$, and similarly define $\widehat{a_0}(k) := \frac{1}{\sqrt{2}}(\varrho(k) \widehat{\eta^{(0)}}(k) + i \varrho(k)^{-1} \widehat{\psi^{(0)}}(k))$. Set $\mathcal{L}_0(a, c) := a c + |a||c|$ (which equals $2 a c$ if $a c > 0$ and $0$ if $a c \le 0$). For $\ell > 0$ and $k \in \mathbb{R} \setminus \{0, \ell\}$ (respectively $k \in \mathbb{R} \setminus \{0, -\ell\}$ for $K_3$), define the real-valued Zakharov three-wave interaction kernels
$$
\begin{aligned}
K_1(k, \ell) &:= \frac{1}{2\sqrt{2}}\!\left[-\mathcal{L}_0(-k, k - \ell) \frac{\varrho(k)\varrho(k - \ell)}{\varrho(\ell)} + \mathcal{L}_0(\ell, k - \ell) \frac{\varrho(\ell)\varrho(k - \ell)}{\varrho(k)} - \mathcal{L}_0(\ell, -k) \frac{\varrho(\ell)\varrho(k)}{\varrho(k - \ell)}\right], \\
K_2(k, \ell) &:= \frac{1}{2\sqrt{2}}\!\left[\mathcal{L}_0(-k, k - \ell) \frac{\varrho(k)\varrho(\ell - k)}{\varrho(\ell)} - \mathcal{L}_0(\ell, k - \ell) \frac{\varrho(\ell)\varrho(\ell - k)}{\varrho(k)} - \mathcal{L}_0(\ell, -k) \frac{\varrho(\ell)\varrho(k)}{\varrho(\ell - k)}\right], \\
K_3(k, \ell) &:= \frac{1}{2\sqrt{2}}\!\left[\mathcal{L}_0(-k, k + \ell) \frac{\varrho(k)\varrho(k + \ell)}{\varrho(\ell)} + \mathcal{L}_0(-\ell, k + \ell) \frac{\varrho(\ell)\varrho(k + \ell)}{\varrho(k)} + \mathcal{L}_0(-\ell, -k) \frac{\varrho(\ell)\varrho(k)}{\varrho(k + \ell)}\right],
\end{aligned}
\tag{5.6}
$$
and the energy-normalized kernels
$$
\widetilde K_1(k, \ell) := \frac{K_1(k, \ell)}{\sqrt{\omega(k)\omega(k - \ell)}}, \qquad
\widetilde K_2(k, \ell) := \frac{K_2(k, \ell)}{\sqrt{\omega(k)\omega(\ell - k)}}, \qquad
\widetilde K_3(k, \ell) := \frac{K_3(k, \ell)}{\sqrt{\omega(k)\omega(k + \ell)}}.
$$

**Lemma 5.2 (Canonical equations, null structure, and weighted action identity).**
1. *(Single-branch carrier.) $\operatorname{supp} \widehat{a_0}(t) \subset [1 - \delta_1, 1 + \delta_1]$, with $\widehat{a_0}(\ell) = \frac{i}{\sqrt{2}} \varrho(\ell) \overline{\widehat{W_1}(-\ell)}$ for $\ell > 0$ and $\widehat{a_0}(\ell) = 0$ for $\ell \le 0$. Moreover, $\|a_0\|_{\mathcal{A}^0} \le C \varepsilon$, $\|(D - 1) a_0\|_{\mathcal{A}^0} \le C \varepsilon^2$, $\|a_0 - \sqrt{2}\varrho(1)\varepsilon A(X, T) e^{i\theta}\|_{L^\infty} \le C \varepsilon^2$, and $\partial_t \widehat{a_0}(\ell) = -i \omega(\ell) \widehat{a_0}(\ell) + \widehat{e_a}(\ell)$ with $\operatorname{supp} \widehat{e_a} \subset [1 - \delta_1, 1 + \delta_1]$ and $\|e_a\|_{\mathcal{A}^0} \le C \varepsilon^3$.*
2. *(Symmetries and null structure.) For all $\ell > 0$, $K_2(\ell - k, \ell) = K_2(k, \ell)$ and $K_3(-\ell - k, \ell) = K_3(k, \ell)$. In each of the three sign intervals for $k \notin \{0, \ell\}$, only one term of (5.6) is nonzero:*
   $$
   \begin{aligned}
   -\widetilde K_1(k, \ell) = \widetilde K_2(k, \ell) &= \frac{\sqrt{k(\ell - k)}}{\sqrt{2}\,\varrho(\ell)} && (0 < k < \ell), \\
   \widetilde K_1(k, \ell) = -\widetilde K_2(k, \ell) &= \frac{\ell \sqrt{k - \ell}\,\varrho(\ell)}{\sqrt{2(1 + \beta k^2)}} && (k > \ell), \\
   -\widetilde K_1(k, \ell) = -\widetilde K_2(k, \ell) &= \frac{\ell \sqrt{|k|}\,\varrho(\ell)}{\sqrt{2(1 + \beta (k - \ell)^2)}} && (k < 0),
   \end{aligned}
   \tag{5.7}
   $$
   *and $\widetilde K_3(k, \ell) = |\widetilde K_1(-k, \ell)|$ for $k \notin \{0, -\ell\}$. In particular, for all $\ell \in [1 - \delta_1, 1 + \delta_1]$ and all $k \in [-K - 4, K + 4]$ (away from $0, \pm \ell$),*
   $$
   |\widetilde K_1(k, \ell)| = |\widetilde K_2(k, \ell)| \le C \min\!\big(|k|^{1/2}, |k - \ell|^{1/2}\big), \qquad |\widetilde K_3(k, \ell)| \le C.
   \tag{5.8}
   $$
3. *(Evolution and weighted action.) Under (5.1)–(5.2), for a.e. $k \in \mathbb{R}$,*
   $$
   i \partial_t \hat u(k) = \omega(k) \hat u(k) + \omega(k) \widehat{\mathcal{B}_u}(k) + i \widehat{\mathfrak{h}_u}(k),
   \tag{5.9}
   $$
   *where $\widehat{\mathfrak{h}_u}(k) := \frac{1}{\sqrt{2}}(\sqrt{1 + \beta k^2}\,\widehat{\mathfrak{h}_1}(k) + i |k|^{1/2} \widehat{\mathfrak{h}_2}(k))$ and*
   $$
   \begin{aligned}
   \widehat{\mathcal{B}_u}(k) := \int_{\mathbb{R}} \Big[ &\widetilde K_1(k, \ell) \widehat{a_0}(\ell) \hat u(k - \ell) + \widetilde K_1(k + \ell, \ell) \overline{\widehat{a_0}(\ell)} \hat u(k + \ell) \\
   &+ \widetilde K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat u(\ell - k)} + \widetilde K_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat u(-\ell - k)} \Big] \frac{d\ell}{2\pi}.
   \end{aligned}
   $$
   *Equivalently, for $k \neq 0$, $i \partial_t \hat r(k) = \omega(k) \hat r(k) + \int [K_1(k, \ell) \widehat{a_0}(\ell) \hat r(k - \ell) + K_1(k + \ell, \ell) \overline{\widehat{a_0}(\ell)} \hat r(k + \ell) + K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat r(\ell - k)} + K_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat r(-\ell - k)}] \frac{d\ell}{2\pi} + i \omega(k)^{-1/2} \widehat{\mathfrak{h}_u}(k)$. Moreover, $\|\mathbf{1}_{|k| \le K+6} \hat u\|_{L^2} \le C E_0$, $\|\mathbf{1}_{|k| \le K+4} \widehat{\mathfrak{h}_u}\|_{L^2} \le C(\varepsilon^2 + \mu) E_0 + C(\varepsilon^{9/2} + \mu)$, and $\|\mathbf{1}_{|k| \le K+4} (\partial_t \hat u + i \omega \hat u)\|_{L^2} \le C(\varepsilon + \mu) E_0 + C(\varepsilon^{9/2} + \mu)$. For any bounded measurable $\mathfrak{w} : \mathbb{R} \to [0, \infty)$ supported in $[-K - 2, K + 2]$ such that $\tilde{\mathfrak{w}}(k) := \mathfrak{w}(k)/\omega(k)$ is bounded on $\mathbb{R} \setminus \{0\}$,*
   $$
   \begin{aligned}
   \frac{d}{dt} \int_{\mathbb{R}} \tilde{\mathfrak{w}}(k) |\hat u(k)|^2 \, \frac{dk}{2\pi}
   &= 2 \operatorname{Im} \iint \big(\mathfrak{w}(k) - \mathfrak{w}(k - \ell)\big) \widetilde K_1(k, \ell) \widehat{a_0}(\ell) \overline{\hat u(k)} \hat u(k - \ell) \, \frac{dk\,d\ell}{(2\pi)^2} \\
   &\quad + \operatorname{Im} \iint \big(\mathfrak{w}(k) + \mathfrak{w}(\ell - k)\big) \widetilde K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat u(k)} \overline{\hat u(\ell - k)} \, \frac{dk\,d\ell}{(2\pi)^2} \\
   &\quad + \operatorname{Im} \iint \big(\mathfrak{w}(k) + \mathfrak{w}(-\ell - k)\big) \widetilde K_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat u(k)} \overline{\hat u(-\ell - k)} \, \frac{dk\,d\ell}{(2\pi)^2} \\
   &\quad + 2 \operatorname{Re} \int_{\mathbb{R}} \tilde{\mathfrak{w}}(k) \overline{\hat u(k)} \widehat{\mathfrak{h}_u}(k) \, \frac{dk}{2\pi}.
   \end{aligned}
   \tag{5.10}
   $$

*Proof.*
(1) Since $\operatorname{supp} \widehat{W_1} \subset [-1 - \delta_1, -1 + \delta_1]$ and $\widehat{Q_1}(-\ell) = \frac{\omega(\ell)}{\ell} \widehat{W_1}(-\ell) = \varrho(\ell)^2 \widehat{W_1}(-\ell)$ for $\ell > 0$, we have $\widehat{\eta^{(0)}}(-\ell) = \frac{1}{2i}\widehat{W_1}(-\ell)$ and $\widehat{\psi^{(0)}}(-\ell) = \frac{1}{2}\varrho(\ell)^2 \widehat{W_1}(-\ell)$, so $\widehat{a_0}(-\ell) = \frac{1}{\sqrt{2}}(-\frac{i}{2} + \frac{i}{2})\varrho(\ell)\widehat{W_1}(-\ell) = 0$. At $+\ell > 0$, $\widehat{\eta^{(0)}}(\ell) = \frac{i}{2}\overline{\widehat{W_1}(-\ell)}$ and $\widehat{\psi^{(0)}}(\ell) = \frac{1}{2}\varrho(\ell)^2 \overline{\widehat{W_1}(-\ell)}$, giving $\widehat{a_0}(\ell) = \frac{i}{\sqrt{2}}\varrho(\ell)\overline{\widehat{W_1}(-\ell)} = \frac{i}{\sqrt{2}}\varrho(\ell)\widehat{\overline{W_1}}(\ell)$. Since $\varrho$ is smooth and positive on $[1 - \delta_1, 1 + \delta_1]$, Proposition 4.1(2),(5) give $\|a_0\|_{\mathcal{A}^0} \le C \varepsilon$, $\|(D - 1)a_0\|_{\mathcal{A}^0} \le C \|(D + 1) W_1\|_{\mathcal{A}^0} \le C \varepsilon^2$, and the formula for $\partial_t \widehat{a_0}$ with $\widehat{e_a}(\ell) = \frac{i}{\sqrt{2}}\varrho(\ell)\overline{\widehat{e_1}(-\ell)}$. Moreover, $|\varrho(\ell) - \varrho(1)| \le C |\ell - 1|$ gives $\|a_0 - \frac{i}{\sqrt{2}}\varrho(1)\overline{W_1}\|_{L^\infty} \le C \|(D + 1) W_1\|_{\mathcal{A}^0} \le C \varepsilon^2$, while $\frac{i}{\sqrt{2}}\overline{B_1} = \frac{i}{\sqrt{2}}(-2i A) = \sqrt{2} A$ and $\|\varepsilon(B_1 - \tilde B_1)\|_{L^\infty} \le C \varepsilon^{n+10}$ (from Step 4 of Proposition 4.1).

(2) The symmetries $K_2(\ell - k, \ell) = K_2(k, \ell)$ and $K_3(-\ell - k, \ell) = K_3(k, \ell)$ follow directly from (5.6) and evenness of $\varrho$ (the first term is invariant and the second and third swap). For $\ell > 0$: if $0 < k < \ell$, then $-k < 0$ and $k - \ell < 0$, so only $\mathcal{L}_0(-k, k - \ell) = 2 k(\ell - k)$ is nonzero; if $k > \ell$, only $\mathcal{L}_0(\ell, k - \ell) = 2\ell(k - \ell)$ is nonzero; if $k < 0$, only $\mathcal{L}_0(\ell, -k) = 2\ell |k|$ is nonzero. Using $\varrho(m)/\sqrt{\omega(m)} = |m|^{-1/2}$ and $\varrho(m)\sqrt{\omega(m)} = \sqrt{1 + \beta m^2}$ gives (5.7). Replacing $k$ by $-k$ in $K_3$ and using $\mathcal{L}_0(-a, -c) = \mathcal{L}_0(a, c)$ gives $\widetilde K_3(k, \ell) = |\widetilde K_1(-k, \ell)|$. On $(0, \ell)$, $\sqrt{k(\ell - k)} \le \sqrt{\ell}\min(k^{1/2}, (\ell - k)^{1/2})$; on $(\ell, \infty)$, $k - \ell < k$; on $(-\infty, 0)$, $|k| < |k - \ell|$; hence (5.8) holds (with $\widetilde K_j$ in fact bounded for all $k \in \mathbb{R}$).

(3) Since $\tilde\eta, \tilde\psi$ are real, $\widehat{\tilde\eta}(m) = \frac{1}{\sqrt{2}\varrho(m)}(\hat r(m) + \overline{\hat r(-m)})$ and $\widehat{\tilde\psi}(m) = \frac{\varrho(m)}{i\sqrt{2}}(\hat r(m) - \overline{\hat r(-m)})$ for $m \neq 0$, and similarly for $(\eta^{(0)}, \psi^{(0)})$ in terms of $\widehat{a_0}$. For the linear part of (5.5), $\frac{1}{\sqrt{2}}(\varrho |k| \widehat{\tilde\psi} - i \varrho^{-1}(1 + \beta k^2) \widehat{\tilde\eta}) = -i \omega(k) \hat r(k)$. For the quadratic part, in Fourier space $\widehat{\mathcal{Z}_1(\eta, \psi)}(k) = -\int \mathcal{L}_0(-k, m) \hat\eta(k - m) \hat\psi(m) \frac{dm}{2\pi}$ and $2\widehat{\mathcal{Z}_2(\psi^{(0)}, \tilde\psi)}(k) = \int \mathcal{L}_0(k_0, m) \widehat{\psi^{(0)}}(k_0) \widehat{\tilde\psi}(m) \frac{dk_0}{2\pi}$ ($m = k - k_0$). Multiplying by $i$ in $i \partial_t \hat r(k) = \frac{1}{\sqrt{2}}(i \varrho(k) \partial_t \widehat{\tilde\eta}(k) - \varrho(k)^{-1} \partial_t \widehat{\tilde\psi}(k))$ and substituting $k_0 = +\ell > 0$ (where $\widehat{\eta^{(0)}}(\ell) = \frac{\widehat{a_0}(\ell)}{\sqrt{2}\varrho(\ell)}$, $\widehat{\psi^{(0)}}(\ell) = \frac{\varrho(\ell)\widehat{a_0}(\ell)}{i\sqrt{2}}$, $m = k - \ell$) yields the integrand
$$
\frac{\widehat{a_0}(\ell)}{2\sqrt{2}}\!\left[-\mathcal{L}_0(-k, m)\frac{\varrho_k \varrho_m}{\varrho_\ell}(r_m - \bar r_{-m}) - \mathcal{L}_0(-k, \ell)\frac{\varrho_k \varrho_\ell}{\varrho_m}(r_m + \bar r_{-m}) + \mathcal{L}_0(\ell, m)\frac{\varrho_\ell \varrho_m}{\varrho_k}(r_m - \bar r_{-m})\right],
$$
which equals $K_1(k, \ell) \widehat{a_0}(\ell) \hat r(k - \ell) + K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat r(\ell - k)}$. Substituting $k_0 = -\ell < 0$ (where $\widehat{\eta^{(0)}}(-\ell) = \frac{\overline{\widehat{a_0}(\ell)}}{\sqrt{2}\varrho(\ell)}$, $\widehat{\psi^{(0)}}(-\ell) = -\frac{\varrho(\ell)\overline{\widehat{a_0}(\ell)}}{i\sqrt{2}}$, $m = k + \ell$) yields
$$
\frac{\overline{\widehat{a_0}(\ell)}}{2\sqrt{2}}\!\left[-\mathcal{L}_0(-k, m)\frac{\varrho_k \varrho_m}{\varrho_\ell}(r_m - \bar r_{-m}) + \mathcal{L}_0(-k, -\ell)\frac{\varrho_k \varrho_\ell}{\varrho_m}(r_m + \bar r_{-m}) - \mathcal{L}_0(-\ell, m)\frac{\varrho_\ell \varrho_m}{\varrho_k}(r_m - \bar r_{-m})\right],
$$
which (using $\mathcal{L}_0(-a, -c) = \mathcal{L}_0(a, c)$) equals $K_1(k + \ell, \ell) \overline{\widehat{a_0}(\ell)} \hat r(k + \ell) + K_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat r(-\ell - k)}$. Multiplying by $\omega(k)^{1/2}$ and substituting $\hat r(m) = \omega(m)^{-1/2} \hat u(m)$ gives (5.9) (since $\omega(k)^{1/2} K_j / \omega(m)^{1/2} = \omega(k) \widetilde K_j$).

The $L^2$ bounds on $\hat u$ and $\widehat{\mathfrak{h}_u}$ follow from Lemma 5.1(2) (since $\|\tilde\psi\|_{\dot H^{1/2}} \le \|q\|_{\dot H^{1/2}} + \|\tilde\psi - \operatorname{Re} q\|_{H^1} \le C E_0$, and $\sqrt{1 + \beta k^2} + |k|^{1/2} \le C$ on $|k| \le K + 6$), and the bound on $\partial_t \hat u + i \omega \hat u$ follows from (5.8) and Lemma 2.1(5) (using $\ell \in [1 - \delta_1, 1 + \delta_1] \subset (0, 2)$ and noting (5.7) also bounds $|\widetilde K_1(k + \ell, \ell)| \le C$ on $|k| \le K + 4$). Finally, since $(W, Q) \in C^1(I; X_{n+4})$, $\mathbf{1}_{|k| \le K+4} \hat u \in C^1(I; L^2)$. Using $\tilde{\mathfrak{w}}(k) \omega(k) = \mathfrak{w}(k)$ and $\operatorname{Re}(-i z) = \operatorname{Im} z$ in $\partial_t |\hat u|^2 = 2 \operatorname{Re}(\overline{\hat u} \partial_t \hat u)$, changing variables $k' = k + \ell$ (with $\operatorname{Im} \bar z = -\operatorname{Im} z$) in the second term of $\widehat{\mathcal{B}_u}$, and symmetrizing the third and fourth terms via $k \mapsto \ell - k$ and $k \mapsto -\ell - k$ (using part 2 and Fubini, justified by Lemma 2.1(5)) yields (5.10). $\square$

*Proof of Proposition 1.3.* The dispersion and root-classification statements in parts 1–3, together with (1.15) and the ordering $0 < \kappa_*(\beta) - 1 < x_*(\beta) \le 1 - x_*(\beta) < 1 < \kappa_*(\beta)$, are proved in Lemma 3.1 (for $\omega_\beta(\kappa - 1) = \omega_\beta(\kappa) + \omega_\beta(1)$, put $\kappa' = 1 - \kappa$ and use evenness of $\omega_\beta$). Part 4 is immediate from $\omega_\beta \ge 0$. For the remaining assertions of part 1, at $\beta = \frac{1}{2}$ we have $8 + \beta + 2\beta^2 = 9 \neq 0$ and $\omega_0^2 = \frac{3}{2}$, so $\nu$ has a simple pole at $\beta = \frac{1}{2}$. For the unmodulated leading Eulerian mode $\eta_1 = A e^{i\theta} + \bar A e^{-i\theta}$, $\psi_1 = -i\omega_0 A e^{i\theta} + i\omega_0 \bar A e^{-i\theta}$ ($\theta = x - \omega_0 t$), the quadratic right-hand side of (5.4) (equivalently of (1.2), since $G(\eta)\psi = |D|\psi + \mathcal{Z}_1(\eta, \psi) + O_3$) gives $\mathcal{Z}_1(\eta_1, \psi_1) = 0$ and $\mathcal{Z}_2(\psi_1, \psi_1) = -\omega_0^2 (A^2 e^{2i\theta} + \bar A^2 e^{-2i\theta}) = -\frac{3}{2} A^2 e^{2i\theta} + \mathrm{c.c.}$ at $\beta = \frac{1}{2}$. On $e^{2i\theta}$, the linear operator $\begin{pmatrix} -2i\omega_0 & -2 \\ 1 + 4\beta & -2i\omega_0 \end{pmatrix} = \begin{pmatrix} -2i\omega_0 & -2 \\ 3 & -2i\omega_0 \end{pmatrix}$ has left null vector $(-2i\omega_0, 2)$, whose pairing with $(0, -\frac{3}{2} A^2)^{\mathsf{T}}$ is $-3 A^2 \neq 0$ for $A \neq 0$. In holomorphic variables, Step 2 of Proposition 4.1 gives $K_{2,2} = (1 - \frac{\beta}{2}) B_1^2 = \frac{3}{4} B_1^2 \neq 0$ (and $G_{2,2} = 0$, paired with the left null vector $(\omega_0, 1)$ of $M_2$ at $\beta = \frac{1}{2}$).

For part 2, since $\kappa_* = \kappa_*(\beta) > 1$, (5.7) gives $K_1(\kappa_*, 1) = \sqrt{\omega(\kappa_*)\omega(\kappa_* - 1)}\,\frac{\sqrt{\kappa_* - 1}\,\varrho(1)}{\sqrt{2(1 + \beta \kappa_*^2)}} > 0$. Retaining only the resonant pair $r(\kappa_*) = c_2(t) e^{-i\omega(\kappa_*) t}$, $r(\kappa_* - 1) = c_1(t) e^{-i\omega(\kappa_* - 1) t}$ and a monochromatic carrier $a_0 e^{-i\omega(1) t}$ in the canonical $\hat r$-equation of Lemma 5.2(3) gives $i \dot c_2 = \kappa_1 a_0 c_1$, $i \dot c_1 = \kappa_1 \bar a_0 c_2$ with $\kappa_1 := K_1(\kappa_*, 1)$, i.e., $\frac{d}{dt}(c_2, c_1)^{\mathsf{T}} = \begin{pmatrix} 0 & -i \kappa_1 a_0 \\ -i \kappa_1 \bar a_0 & 0 \end{pmatrix} (c_2, c_1)^{\mathsf{T}}$, whose eigenvalues are $\pm i \kappa_1 |a_0|$.

For part 3, since $x_* = x_*(\beta) \in (0, \frac{1}{2}] \subset (0, 1)$, (5.7) gives $\kappa_2 := K_2(x_*, 1) = \sqrt{\omega(x_*)\omega(1 - x_*)}\,\frac{\sqrt{x_*(1 - x_*)}}{\sqrt{2}\,\varrho(1)} > 0$. For $\beta > 2$, retaining $r(x_*) = c_1 e^{-i\omega(x_*) t}$ and $r(1 - x_*) = c_2 e^{-i\omega(1 - x_*) t}$ gives $i \dot c_1 = \kappa_2 a_0 \bar c_2$, $i \dot c_2 = \kappa_2 a_0 \bar c_1$, so $\frac{d}{dt}(c_1, \bar c_2)^{\mathsf{T}} = \begin{pmatrix} 0 & -i \kappa_2 a_0 \\ i \kappa_2 \bar a_0 & 0 \end{pmatrix}(c_1, \bar c_2)^{\mathsf{T}}$, with eigenvalues $\pm \kappa_2 |a_0|$. For $\beta = 2$ ($x_* = 1 - x_* = \frac{1}{2}$), the single mode $r(\frac{1}{2}) = c e^{-i\omega(1/2) t}$ satisfies $i \dot c = \kappa_2 a_0 \bar c$; writing $a_0 = |a_0| e^{i\varphi}$ and $c = e^{i\varphi/2}(u_1 + i u_2)$ ($u_1, u_2 \in \mathbb{R}$) gives $\dot u_1 = -\kappa_2 |a_0| u_2$, $\dot u_2 = -\kappa_2 |a_0| u_1$, again with eigenvalues $\pm \kappa_2 |a_0|$. $\square$

### 5.3. Low-frequency energy estimates for $\beta \in (0, 2)$ and $\beta \ge 2$

Fix an even continuous weight $\mathfrak{w}_0 : \mathbb{R} \to [0, \infty)$ such that: $\mathfrak{w}_0(k) = \omega(k)$ for $|k| \le \delta_0$; $\mathfrak{w}_0(k) \in [\min(\omega(\delta_0), 1), \max(\omega(2\delta_0), 1)]$ for $\delta_0 \le |k| \le 2\delta_0$; $\mathfrak{w}_0(k) = 1$ for $2\delta_0 \le |k| \le K + 1$; $0 \le \mathfrak{w}_0(k) \le 1$ for $K + 1 \le |k| \le K + 2$; and $\mathfrak{w}_0(k) = 0$ for $|k| \ge K + 2$. Then $\tilde{\mathfrak{w}}_0(k) := \mathfrak{w}_0(k)/\omega(k)$ satisfies $0 \le \tilde{\mathfrak{w}}_0(k) \le C$ on $\mathbb{R} \setminus \{0\}$ and $\tilde{\mathfrak{w}}_0(k) \ge c_0(\beta) > 0$ for $0 < |k| \le K + 1$. Note that because $\tilde\eta, \tilde\psi$ are real and $w, q \in L^2_-$, we have $|\hat u(k)|^2 + |\hat u(-k)|^2 = (1 + \beta k^2)|\widehat{\tilde\eta}(k)|^2 + |k||\widehat{\tilde\psi}(k)|^2$ and $|\widehat{\operatorname{Im} w}(\pm k)| = \frac{1}{2}|\hat w(-k)|$, $|\widehat{\operatorname{Re} q}(\pm k)| = \frac{1}{2}|\hat q(-k)|$ for $k > 0$. By Lemma 5.1(2) and Cauchy–Schwarz,
$$
\int_{|k| \le K+1} |\hat u(k)|^2 \, \frac{dk}{2\pi}
\ge \frac{1}{4} \int_{-(K+1)}^0 \big(|\hat w(\xi)|^2 + |\xi| |\hat q(\xi)|^2\big) \, \frac{d\xi}{2\pi} - C \varepsilon E_0^2.
\tag{5.11}
$$

Given a weight $\mathfrak{w}$ as in Lemma 5.2(3), define (setting the integrands to $0$ wherever the numerator $\mathfrak{w}$-factor vanishes)
$$
E_{\mathrm{low}}^{(2)}[\mathfrak{w}] := \int_{\mathbb{R}} \tilde{\mathfrak{w}}(k) |\hat u(k)|^2 \, \frac{dk}{2\pi},
$$
$$
\begin{aligned}
E_{\mathrm{low}}^{(3)}[\mathfrak{w}] &:= 2 \operatorname{Re} \iint m_1(k, \ell) \widehat{a_0}(\ell) \overline{\hat u(k)} \hat u(k - \ell) \, \frac{dk\,d\ell}{(2\pi)^2} \\
&\quad + \operatorname{Re} \iint m_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat u(k)} \overline{\hat u(\ell - k)} \, \frac{dk\,d\ell}{(2\pi)^2} \\
&\quad + \operatorname{Re} \iint m_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat u(k)} \overline{\hat u(-\ell - k)} \, \frac{dk\,d\ell}{(2\pi)^2},
\end{aligned}
\tag{5.12}
$$
where
$$
m_1(k, \ell) := \frac{\mathfrak{w}(k) - \mathfrak{w}(k - \ell)}{\Omega_1(k, \ell)} \widetilde K_1(k, \ell), \quad
m_2(k, \ell) := \frac{\mathfrak{w}(k) + \mathfrak{w}(\ell - k)}{\Omega_2(k, \ell)} \widetilde K_2(k, \ell), \quad
m_3(k, \ell) := \frac{\mathfrak{w}(k) + \mathfrak{w}(-\ell - k)}{\Omega_3(k, \ell)} \widetilde K_3(k, \ell).
$$

**Proposition 5.3 (Low-frequency energy for $\beta \in (0, 2)$).**
*Assume $\beta \in (0, 2) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$ and (5.1)–(5.2). Set $E_{\mathrm{low}} := E_{\mathrm{low}}^{(2)}[\mathfrak{w}_0] + E_{\mathrm{low}}^{(3)}[\mathfrak{w}_0]$. Then there exist $c_{\mathrm{low}}, C > 0$ depending only on $(\beta, n, T_0, C_0)$ such that on $I$,*
$$
c_{\mathrm{low}} \int_{-(K+1)}^0 \big(|\hat w(\xi)|^2 + |\xi| |\hat q(\xi)|^2\big) \, \frac{d\xi}{2\pi} - C \varepsilon E_0^2 \le E_{\mathrm{low}} \le C E_0^2,
\tag{5.13}
$$
$$
\frac{d}{dt} E_{\mathrm{low}} \le C (\varepsilon^2 + \mu) E_0^2 + C (\varepsilon^{9/2} + \mu) E_0.
\tag{5.14}
$$

*Proof.* Take $\mathfrak{w} = \mathfrak{w}_0$ and $\ell \in [1 - \delta_1, 1 + \delta_1] \subset (0, 2)$. Since $\operatorname{supp} \mathfrak{w}_0 \subset [-K - 2, K + 2]$, on the support of $m_1, m_2, m_3$ both $k$ and the shifted argument ($k - \ell$, $\ell - k$, or $-\ell - k$) lie in $[-K - 4, K + 4]$. Whenever both $|k|$ and $|k - \ell|$ lie in $[2\delta_0, K + 1]$—which by Lemma 3.2(1) covers a full neighborhood of the sum resonance $k = \kappa_*(\ell)$—we have $\mathfrak{w}_0(k) - \mathfrak{w}_0(k - \ell) = 0$, so $m_1(k, \ell) = 0$. Otherwise at least one of $|k| \le 2\delta_0$, $|k - \ell| \le 2\delta_0$, $|k| \ge K + 1$, or $|k - \ell| \ge K + 1$ holds, and Lemma 3.2(2) together with (5.8) gives $|m_1(k, \ell)| \le C$. Similarly, Lemma 3.2(3) and (5.8) give $|m_2(k, \ell)| \le C$ (the factors $|k|^{1/2}$ and $|\ell - k|^{1/2}$ cancel at $k = 0$ and $k = \ell$), and Lemma 3.2(2) and (5.8) give $|m_3(k, \ell)| \le C$.

By Lemma 2.1(5) and Lemma 5.2(1),(3), $|E_{\mathrm{low}}^{(3)}[\mathfrak{w}_0]| \le C \|a_0\|_{\mathcal{A}^0} \|\mathbf{1}_{|k| \le K+4} \hat u\|_{L^2}^2 \le C \varepsilon E_0^2$, which combined with (5.11) proves (5.13). Differentiating (5.12) in $t$ (justified since $\widehat{a_0} \in C^1(I; L^1)$ and $\mathbf{1}_{|k| \le K+4} \hat u \in C^1(I; L^2)$), write $\partial_t \widehat{a_0} = -i \omega \widehat{a_0} + \widehat{e_a}$ and $\partial_t \hat u = -i \omega \hat u + \widehat{\mathfrak{n}_u}$. The linear parts multiply the three products $\widehat{a_0}(\ell)\overline{\hat u(k)}\hat u(k - \ell)$, $\widehat{a_0}(\ell)\overline{\hat u(k)}\overline{\hat u(\ell - k)}$, and $\overline{\widehat{a_0}(\ell)}\overline{\hat u(k)}\overline{\hat u(-\ell - k)}$ by $i \Omega_1(k, \ell)$, $i \Omega_2(k, \ell)$, and $i \Omega_3(k, \ell)$, respectively. Since $\operatorname{Re}(i z) = -\operatorname{Im} z$, these cancel the three bilinear integrals in (5.10) identically. Applying Lemma 2.1(5) and Lemma 5.2(1),(3) to the remaining terms containing $\widehat{e_a}$ and $\widehat{\mathfrak{n}_u}$, and Cauchy–Schwarz to the $\widehat{\mathfrak{h}_u}$ term in (5.10), yields
$$
\frac{d}{dt} E_{\mathrm{low}} \le C \|e_a\|_{\mathcal{A}^0} E_0^2 + C \|a_0\|_{\mathcal{A}^0} E_0 \big((\varepsilon + \mu) E_0 + \varepsilon^{9/2} + \mu\big) + C E_0 \big((\varepsilon^2 + \mu) E_0 + \varepsilon^{9/2} + \mu\big),
$$
which gives (5.14). $\square$

**Proposition 5.4 (Low-frequency energy for $\beta \ge 2$).**
*Assume $\beta \ge 2$, (1.14), and (5.1)–(5.2). Then there exist a functional $E_{\mathrm{low}}$ (defined in (5.15) below) and constants $c_{\mathrm{low}}, C > 0$ depending only on $(\beta, n, T_0, C_0)$ such that (5.13) and (5.14) hold on $I$.*

*Proof.* Let $I_r$, $\delta_2$, and $\gamma$ be as in Lemma 3.2(4). Choose smooth cutoffs $\chi_0, \chi_d, \tilde\chi_d \in C_c^\infty(\mathbb{R})$ taking values in $[0, 1]$ with $\chi_0 \equiv 1$ on $I_1$, $\operatorname{supp} \chi_0 \subset I_{3/2}$; $\chi_d \equiv 1$ on $I_2$, $\operatorname{supp} \chi_d \subset I_4$; and $\tilde\chi_d \equiv 1$ on $I_4$, $\operatorname{supp} \tilde\chi_d \subset I_5$. Since $I_5 \subset (2\delta_0, K + 1)$, the weight $\mathfrak{w}(k) := \mathfrak{w}_0(k) - \chi_d(k)^2$ satisfies $0 \le \mathfrak{w} \le \mathfrak{w}_0$, $\mathfrak{w} \equiv 0$ on $I_2$, and $\mathfrak{w} = \mathfrak{w}_0$ outside $I_4$.

*Step 1: Estimate for $E_{\mathrm{low}}^{(2)}[\mathfrak{w}] + E_{\mathrm{low}}^{(3)}[\mathfrak{w}]$.* For $\ell \in [1 - \delta_1, 1 + \delta_1]$, if $\mathfrak{w}(k) - \mathfrak{w}(k - \ell) \neq 0$, then either one of the four conditions of Lemma 3.2(2) holds, or $k \in I_4$, or $k - \ell \in I_4$. In the latter two cases, Lemma 3.2(4) gives $|\Omega_1(k, \ell)| \ge c_{\mathrm{nr}}$ (writing $\Omega_1(k, \ell) = \Omega_1(k' + \ell, \ell)$ for $k' = k - \ell \in I_4$). Hence $|m_1(k, \ell)| \le C$. If $\mathfrak{w}(k) + \mathfrak{w}(\ell - k) \neq 0$, then either $k \notin I_2$ or $\ell - k \notin I_2$, so in particular $k \notin I_1$ or $\ell - k \notin I_1$; Lemma 3.2(4) and (5.8) yield $|m_2(k, \ell)| \le C$. Also $|m_3(k, \ell)| \le C$ as before. Repeating the proof of Proposition 5.3 verbatim gives $|E_{\mathrm{low}}^{(3)}[\mathfrak{w}]| \le C \varepsilon E_0^2$ and $\frac{d}{dt}(E_{\mathrm{low}}^{(2)}[\mathfrak{w}] + E_{\mathrm{low}}^{(3)}[\mathfrak{w}]) \le C(\varepsilon^2 + \mu) E_0^2 + C(\varepsilon^{9/2} + \mu) E_0$.

*Step 2: Convectively weighted decay-band energy.* Define $v := \chi_d(D) r$, i.e., $\hat v(k) := \chi_d(k) \omega(k)^{-1/2} \hat u(k)$, so $\operatorname{supp} \hat v \subset I_4$ and $\|v\|_{L^2} \le C E_0$. Set $\tilde\omega(k) := \tilde\chi_d(k) \omega(k) \in C_c^\infty(\mathbb{R})$ and $\sigma_d(k) := \tilde\chi_d(k) \omega'(k) \in C_c^\infty(\mathbb{R})$. Because $\tilde\chi_d \equiv 1$ on $I_4$, we have $\tilde\omega(D) v = \omega(D) v$ and $\tilde\omega'(D) v = \sigma_d(D) v$; by Lemma 3.2(4), $0 \le \sigma_d(k) \le c_g - \gamma$ for all $k \in \mathbb{R}$.

By Lemma 5.2(3), $i \partial_t v = \tilde\omega(D) v + B_{\mathrm{res}} + B_{\mathrm{nr}} + i h_v$, where $\widehat{h_v}(k) := \chi_d(k) \omega(k)^{-1/2} \widehat{\mathfrak{h}_u}(k)$,
$$
\widehat{B_{\mathrm{res}}}(k) := \chi_0(k) \int_{\mathbb{R}} K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat r(\ell - k)} \, \frac{d\ell}{2\pi},
$$
and (using $\chi_d \chi_0 = \chi_0$)
$$
\begin{aligned}
\widehat{B_{\mathrm{nr}}}(k) := \int_{\mathbb{R}} \Big[ &\chi_d(k) K_1(k, \ell) \widehat{a_0}(\ell) \hat r(k - \ell) + \chi_d(k) K_1(k + \ell, \ell) \overline{\widehat{a_0}(\ell)} \hat r(k + \ell) \\
&+ \big(\chi_d(k) - \chi_0(k)\big) K_2(k, \ell) \widehat{a_0}(\ell) \overline{\hat r(\ell - k)} + \chi_d(k) K_3(k, \ell) \overline{\widehat{a_0}(\ell)} \overline{\hat r(-\ell - k)} \Big] \frac{d\ell}{2\pi}.
\end{aligned}
$$
Define $N_{\mathrm{nr}}$ (with $\operatorname{supp} \widehat{N_{\mathrm{nr}}} \subset I_4$) by dividing the four terms inside $\widehat{B_{\mathrm{nr}}}(k)$ by $\Omega_1(k, \ell)$, $-\Omega_1(k + \ell, \ell)$, $\Omega_2(k, \ell)$, and $\Omega_3(k, \ell)$, respectively. For $k \in I_4$ and $\ell \in [1 - \delta_1, 1 + \delta_1]$, since $I_5 \subset (\kappa_* - 1 + 2\delta_2, 1 - 2\delta_2)$ and $\delta_1 \le \frac{1}{4}\delta_2$, we have $k \in (2\delta_0, 1 - 3\delta_2)$, so $|k| \ge 2\delta_0$, $|\ell - k| = \ell - k \ge 2\delta_2$, $|k + \ell| \ge \frac{1}{2}$, and all four frequencies $k, k - \ell, \ell - k, \pm(k + \ell)$ lie in $[-3, 3] \subset [-K - 4, K + 4]$. Moreover, whenever $\chi_d(k) - \chi_0(k) \neq 0$ we have $k \notin I_1$. Thus Lemma 3.2(2),(4) bound all four denominators below by a positive constant $c(\beta) > 0$, while $\omega(k')^{-1/2} \le C(\beta)$ for every argument $k'$ involved. Hence Lemma 2.1(5) and Lemma 5.2(3) give $\|B_{\mathrm{res}}\|_{L^2} + \|B_{\mathrm{nr}}\|_{L^2} + \|N_{\mathrm{nr}}\|_{L^2} \le C \varepsilon E_0$ and $\|h_v\|_{L^2} \le C(\varepsilon^2 + \mu) E_0 + C(\varepsilon^{9/2} + \mu)$.

For a constant $\mu_d > 0$ to be fixed momentarily, set $\Phi(X) := \arctan X$, $\Phi'(X) = (1 + X^2)^{-1}$, $\Lambda(t, \alpha) := \exp(\mu_d \Phi(\varepsilon(\alpha - c_g t)))$, and $W_d(t, \alpha) := \sqrt{\Phi'(X) \Lambda(t, \alpha)}$. Define
$$
E_{\mathrm{dec}} := \int_{\mathbb{R}} \Lambda |v|^2 \, d\alpha, \qquad
E_{\mathrm{dec}}^{(3)} := 2 \operatorname{Re} \int_{\mathbb{R}} \Lambda \bar v N_{\mathrm{nr}} \, d\alpha, \qquad
E_{\mathrm{low}} := E_{\mathrm{low}}^{(2)}[\mathfrak{w}] + E_{\mathrm{low}}^{(3)}[\mathfrak{w}] + E_{\mathrm{dec}} + E_{\mathrm{dec}}^{(3)}.
\tag{5.15}
$$
Note that $e^{-\mu_d \pi/2} \le \Lambda \le e^{\mu_d \pi/2}$, $\partial_t \Lambda = -\varepsilon c_g \mu_d W_d^2$, $\partial_\alpha \Lambda = \varepsilon \mu_d W_d^2$, $\|\partial_\alpha \Lambda\|_{L^\infty} + \|\partial_\alpha W_d\|_{L^\infty} \le C(\mu_d) \varepsilon$, and $\|\partial_\alpha^2 \Lambda\|_{L^\infty} + \|\partial_\alpha^2 W_d\|_{L^\infty} \le C(\mu_d) \varepsilon^2$.

*Step 3: Linear convective damping and resonant $K_2$ bound.* Since $\tilde\omega(D)$ is self-adjoint on $L^2$,
$$
\frac{d}{dt} E_{\mathrm{dec}} = -\varepsilon \mu_d c_g \|W_d v\|_{L^2}^2 + \int_{\mathbb{R}} \bar v [i \tilde\omega(D), \Lambda] v \, d\alpha + 2 \operatorname{Im} \int_{\mathbb{R}} \Lambda \bar v (B_{\mathrm{res}} + B_{\mathrm{nr}}) \, d\alpha + 2 \operatorname{Re} \int_{\mathbb{R}} \Lambda \bar v h_v \, d\alpha.
$$
By Lemma 2.1(6) and $\tilde\omega'(D) v = \sigma_d(D) v$,
$$
\begin{aligned}
\operatorname{Re} \int_{\mathbb{R}} \bar v [i \tilde\omega(D), \Lambda] v \, d\alpha
&\le \varepsilon \mu_d \operatorname{Re} \int_{\mathbb{R}} W_d^2 \bar v\, \sigma_d(D) v \, d\alpha + C(\mu_d) \varepsilon^2 \|v\|_{L^2}^2 \\
&= \varepsilon \mu_d \int_{\mathbb{R}} \overline{W_d v}\, \sigma_d(D)(W_d v) \, d\alpha + \varepsilon \mu_d \operatorname{Re} \int_{\mathbb{R}} \overline{W_d v}\, [W_d, \sigma_d(D)] v \, d\alpha + C(\mu_d) \varepsilon^2 \|v\|_{L^2}^2 \\
&\le \varepsilon \mu_d (c_g - \gamma) \|W_d v\|_{L^2}^2 + C(\mu_d) \varepsilon^2 \|v\|_{L^2}^2,
\end{aligned}
$$
using Plancherel with $\sigma_d \le c_g - \gamma$ and Lemma 2.1(6) on $[W_d, \sigma_d(D)]$. Combined with $-\varepsilon \mu_d c_g \|W_d v\|_{L^2}^2$, the linear part is at most $-\varepsilon \mu_d \gamma \|W_d v\|_{L^2}^2 + C(\mu_d) \varepsilon^2 \|v\|_{L^2}^2$.

For $B_{\mathrm{res}}$, whenever $k \in I_{3/2}$ and $\ell \in [1 - \delta_1, 1 + \delta_1]$, we have $\ell - k = (1 - k) + (\ell - 1) \in I_{7/4} \subset I_2$, so $\overline{\hat r(\ell - k)} = \overline{\hat v(\ell - k)} = \widehat{\bar v}(k - \ell)$. Set $m_0(k) := \chi_0(k) K_2(k, 1) \in C_c^\infty(\mathbb{R})$ (real-valued). Since $K_2$ is smooth on $I_{3/2} \times [1 - \delta_1, 1 + \delta_1]$, $|K_2(k, \ell) - K_2(k, 1)| \le C |\ell - 1|$, so Lemma 2.1(5) and Lemma 5.2(1) yield $\|B_{\mathrm{res}} - m_0(D)(a_0 \bar v)\|_{L^2} \le C \|(D - 1) a_0\|_{\mathcal{A}^0} \|v\|_{L^2} \le C \varepsilon^2 \|v\|_{L^2}$. By self-adjointness of $m_0(D)$,
$$
\int_{\mathbb{R}} \Lambda \bar v\, m_0(D)(a_0 \bar v) \, d\alpha = \int_{\mathbb{R}} \Lambda \overline{m_0(D) v}\, a_0 \bar v \, d\alpha + \int_{\mathbb{R}} \overline{[m_0(D), \Lambda] v}\, a_0 \bar v \, d\alpha.
$$
By Lemma 5.2(1) and (1.14), $|a_0(t, \alpha)| \le \sqrt{2}\varrho(1) C_0 \varepsilon \Phi'(X) + C \varepsilon^2$ (and $\|a_0\|_{L^\infty} \le C \varepsilon$). Using $\Lambda \Phi' = W_d^2$ and Lemma 2.1(6) to bound $\|[m_0(D), \Lambda] v\|_{L^2} \le C(\mu_d) \varepsilon \|v\|_{L^2}$ and $\|W_d m_0(D) v\|_{L^2} \le \|m_0\|_{L^\infty} \|W_d v\|_{L^2} + \|[W_d, m_0(D)] v\|_{L^2} \le \|m_0\|_{L^\infty} \|W_d v\|_{L^2} + C(\mu_d) \varepsilon \|v\|_{L^2}$, we obtain
$$
\left|2 \operatorname{Im} \int_{\mathbb{R}} \Lambda \bar v B_{\mathrm{res}} \, d\alpha\right| \le C_{\mathrm{res}} \varepsilon \|W_d v\|_{L^2}^2 + C(\mu_d) \varepsilon^2 \|v\|_{L^2}^2, \qquad
C_{\mathrm{res}} := 2\sqrt{2}\,\varrho(1) C_0 \|m_0\|_{L^\infty}.
$$
Since $C_{\mathrm{res}} > 0$ is independent of $\mu_d$ and $\varepsilon$, we now fix $\mu_d := 2 C_{\mathrm{res}} / \gamma$ (depending only on $\beta$ and $C_0$), so that $(-\mu_d \gamma + C_{\mathrm{res}}) \varepsilon \|W_d v\|_{L^2}^2 \le 0$.

*Step 4: Cancellation of $B_{\mathrm{nr}}$ and conclusion.* By direct calculation of the four phase combinations, $(\partial_t + i \tilde\omega(D)) N_{\mathrm{nr}} = i B_{\mathrm{nr}} + \mathfrak{n}_N$, where $\mathfrak{n}_N$ is obtained by replacing $\widehat{a_0}$ with $\widehat{e_a}$ or $\hat u$ with $\partial_t \hat u + i \omega \hat u$ in the definition of $N_{\mathrm{nr}}$; by Lemma 2.1(5) and Lemma 5.2(1),(3), $\|\mathfrak{n}_N\|_{L^2} \le C(\varepsilon^2 + \varepsilon \mu) E_0 + C \varepsilon(\varepsilon^{9/2} + \mu)$. Writing $\mathfrak{n}_v := (\partial_t + i \tilde\omega(D)) v = -i(B_{\mathrm{res}} + B_{\mathrm{nr}}) + h_v$ (so $\|\mathfrak{n}_v\|_{L^2} \le C(\varepsilon + \mu) E_0 + C(\varepsilon^{9/2} + \mu)$) and differentiating $E_{\mathrm{dec}}^{(3)}$ gives
$$
\begin{aligned}
\frac{d}{dt} E_{\mathrm{dec}}^{(3)} &= -2 \operatorname{Im} \int_{\mathbb{R}} \Lambda \bar v B_{\mathrm{nr}} \, d\alpha + 2 \operatorname{Re} \int_{\mathbb{R}} \bar v [i \tilde\omega(D), \Lambda] N_{\mathrm{nr}} \, d\alpha \\
&\quad + 2 \operatorname{Re} \int_{\mathbb{R}} \big((\partial_t \Lambda) \bar v N_{\mathrm{nr}} + \Lambda \overline{\mathfrak{n}_v} N_{\mathrm{nr}} + \Lambda \bar v \mathfrak{n}_N\big) \, d\alpha.
\end{aligned}
$$
The first term cancels $2 \operatorname{Im} \int \Lambda \bar v B_{\mathrm{nr}} \, d\alpha$ in $\frac{d}{dt} E_{\mathrm{dec}}$. Since $\mu_d$ is now fixed, Lemma 2.1(6) gives $\|[i \tilde\omega(D), \Lambda] N_{\mathrm{nr}}\|_{L^2} \le C \varepsilon \|N_{\mathrm{nr}}\|_{L^2} \le C \varepsilon^2 E_0$, and all remaining terms (together with $2 \operatorname{Re} \int \Lambda \bar v h_v$) are bounded by $C(\varepsilon^2 + \mu) E_0^2 + C(\varepsilon^{9/2} + \mu) E_0$. Combining with Step 1 yields (5.14). Finally, since $e^{-\mu_d \pi/2} \le 1$ and $\mathfrak{w} + \chi_d^2 = \mathfrak{w}_0$,
$$
E_{\mathrm{low}}^{(2)}[\mathfrak{w}] + E_{\mathrm{dec}} \ge e^{-\mu_d \pi/2} \int_{\mathbb{R}} \tilde{\mathfrak{w}}_0(k) |\hat u(k)|^2 \, \frac{dk}{2\pi},
$$
while $|E_{\mathrm{low}}^{(3)}[\mathfrak{w}]| + |E_{\mathrm{dec}}^{(3)}| \le C \varepsilon E_0^2$; invoking (5.11) yields (5.13). $\square$

---

## 6. High-Frequency Quasilinear Modified Energy

In this section we establish the high-frequency energy estimate for the differentiated variables $(U, R)$ of (2.18)–(2.22), both in a general form at order $m \ge 4$ (used at $m = 4$ for uniqueness in Section 7.4) and in a cubic-accurate modified-energy form at order $m = n \ge 9$ (with fourth-order parabolic dissipation).

For two holomorphic pairs $(U_1, R_1)$ and $(U_2, R_2)$ with $\|U_j\|_{\mathcal{A}^0} \le \frac{1}{4}$, set $\mathbf{w} := U_1 - U_2$, $\mathbf{r} := R_1 - R_2$, and $\mathcal{E}_m := \|\mathbf{w}\|_{H^{m-1}} + \|\mathbf{r}\|_{H^{m-3/2}}$. Write $Z := 1 + U_1$, $J := |Z|^2$, $Y := U_1 / Z = -\varphi_{-1}(U_1)$, $h_1 := \varphi_{-1/2}(U_1)$, $h_3 := \varphi_{-3/2}(U_1)$, $h_5 := \varphi_{-5/2}(U_1)$, $L := U_{1,\alpha} / Z$, $h_0 := Z^{-5/2} \bar Z^{-1/2}$, and $b := 2 \operatorname{Re} P[R_1 / \bar Z]$, and denote the corresponding quantities for $(U_2, R_2)$ with a subscript $2$, with $\Delta f := f(U_1, R_1) - f(U_2, R_2)$.

In the main setting ($m = n \ge 9$, $(U_1, R_1) = (U, R)$, $(U_2, R_2) = (U^\varepsilon, R^\varepsilon)$ under (5.2)), we have $\mathbf{w} = w_\alpha$ and $\mathbf{r} - q_\alpha = \varphi_{-1}(U) q_\alpha - (1 + \varphi_{-1}(U)) R^\varepsilon w_\alpha$. Splitting $\varphi_{-1}(U) = \varphi_{-1}(U^\varepsilon) + \Delta \varphi_{-1}(U)$ and applying Lemma 2.1(1)–(3),(7) (since $\|U^\varepsilon\|_{\mathcal{A}^{n+6}} + \|\mathbf{w}\|_{\mathcal{A}^0} \le \frac{1}{4}$) gives
$$
\|\mathbf{r} - q_\alpha\|_{H^{n-3/2}} \le C \varepsilon E_0, \qquad \mathcal{E}_n \le C E_0, \qquad \|\mathbf{w}\|_{\mathcal{A}^4} + \|\mathbf{r}\|_{\mathcal{A}^4} \le C E_0 \le C \varepsilon^2,
\tag{6.1}
$$
since $n - \frac{3}{2} \ge \frac{15}{2} \ge 5$ (and in fact $\|\mathbf{w}\|_{\mathcal{A}^7} + \|\mathbf{r}\|_{\mathcal{A}^6} \le C E_0 \le C \varepsilon^2$).

### 6.1. Principal-part decomposition

**Lemma 6.1 (Principal-part decomposition).**
*Let $m \ge 4$ be an integer and let $(U_1, R_1), (U_2, R_2) \in H^{m+2}_- \times H^{m+2}_-$ with $U_2, R_2 \in \mathcal{A}^{m+2}$ satisfy $\|U_2\|_{\mathcal{A}^{m+2}} + \|\mathbf{w}\|_{\mathcal{A}^0} \le \frac{1}{2}$ and $\|U_1\|_{\mathcal{A}^0} \le \frac{1}{4}$. Then*
$$
\begin{aligned}
\partial_\alpha^{m-1} \Delta \mathcal{N}_1 &= -\frac{Z}{\bar Z} \mathbf{r}^{(m)} - m \frac{Z}{\bar Z}(L - \bar L) \mathbf{r}^{(m-1)} - b \mathbf{w}^{(m)} + \mathcal{R}_U^{(m)}, \\
\partial_\alpha^{m-2} \Delta \mathcal{N}_1 &= -\frac{Z}{\bar Z} \mathbf{r}^{(m-1)} + \widetilde{\mathcal{R}}_U^{(m)}, \\
\partial_\alpha^{m-2} \Delta \mathcal{N}_2 &= -i \beta h_0 \mathbf{w}^{(m)} + i \beta h_0 \!\left(\frac{5m - 4}{2} L + \frac{m - 2}{2} \bar L\right) \mathbf{w}^{(m-1)} - b \mathbf{r}^{(m-1)} + i \mathbf{w}^{(m-2)} + \mathcal{R}_R^{(m)},
\end{aligned}
\tag{6.2}
$$
*where the remainders satisfy:*
1. *(General bound.) If $\|U_2\|_{\mathcal{A}^{m+2}} + \|R_2\|_{\mathcal{A}^{m+2}} + \|\mathbf{w}\|_{\mathcal{A}^4} + \|\mathbf{r}\|_{\mathcal{A}^4} \le M_0$, then*
   $$
   \|\mathcal{R}_U^{(m)}\|_{L^2} + \|\widetilde{\mathcal{R}}_U^{(m)}\|_{L^2} + \|\mathcal{R}_R^{(m)}\|_{H^{1/2}} \le C(m, \beta, M_0) \mathcal{E}_m.
   \tag{6.3}
   $$
2. *(Cubic-accurate splitting.) For $m = n \ge 9$, $(U_1, R_1) = (U, R)$, and $(U_2, R_2) = (U^\varepsilon, R^\varepsilon)$ under (5.2), let $\mathcal{R}_{U,\mathrm{lin}}^{(n)}, \widetilde{\mathcal{R}}_{U,\mathrm{lin}}^{(n)}, \mathcal{R}_{R,\mathrm{lin}}^{(n)}$ denote the bilinear-in-$((U_0, R_0), (\mathbf{w}, \mathbf{r}))$ parts obtained by applying $\left.\partial_\tau \partial_\lambda\right|_{\tau = \lambda = 0}$ to the expressions in (6.2) evaluated at $(U_2, R_2) = \tau(U_0, R_0)$ and $(U_1, R_1) = \tau(U_0, R_0) + \lambda(\mathbf{w}, \mathbf{r})$. Then*
   $$
   \|\mathcal{R}_U^{(n)}\|_{L^2} + \|\widetilde{\mathcal{R}}_U^{(n)}\|_{L^2} + \|\mathcal{R}_R^{(n)}\|_{H^{1/2}} \le C \varepsilon E_0,
   \tag{6.4}
   $$
   $$
   \|\mathcal{R}_U^{(n)} - \mathcal{R}_{U,\mathrm{lin}}^{(n)}\|_{L^2} + \|\widetilde{\mathcal{R}}_U^{(n)} - \widetilde{\mathcal{R}}_{U,\mathrm{lin}}^{(n)}\|_{L^2} + \|\mathcal{R}_R^{(n)} - \mathcal{R}_{R,\mathrm{lin}}^{(n)}\|_{H^{1/2}} \le C \varepsilon^2 E_0.
   \tag{6.5}
   $$

*Proof.* We first derive the exact single-state decompositions for a generic pair $(U, R)$ (dropping the subscript $1$).

*Decomposition of $\mathcal{N}_1$.* Recall $F = R - P[R \bar Y] + P[Y \bar R]$, $1 - \bar Y = \bar Z^{-1}$, $Y' = Z^{-2} U' = (1 + h_2) U'$ (with $h_2 := \varphi_{-2}(U)$), so $\bar Y' = \bar L / \bar Z$. Differentiating $m - 1$ and $m$ times and writing $P = I - \bar P$ only on the top holomorphic-derivative terms gives $F^{(m-1)} = \bar Z^{-1} R^{(m-1)} + S_{F,1}$ and $F^{(m)} = \bar Z^{-1} R^{(m)} - m \bar Z^{-1} \bar L R^{(m-1)} + Z^{-2} \bar R U^{(m)} + S_{F,0}$, where
$$
\begin{aligned}
S_{F,1} &:= \bar P[R^{(m-1)} \bar Y] - \sum_{j=0}^{m-2} \binom{m-1}{j} P[R^{(j)} \bar Y^{(m-1-j)}] + \sum_{j=0}^{m-1} \binom{m-1}{j} P[Y^{(j)} \bar R^{(m-1-j)}], \\
S_{F,0} &:= \bar P[R^{(m)} \bar Y] + m \bar P[R^{(m-1)} \bar Y'] - \sum_{j=0}^{m-2} \binom{m}{j} P[R^{(j)} \bar Y^{(m-j)}] \\
&\quad - \bar P[Y^{(m)} \bar R] + \sum_{j=0}^{m-1} \binom{m}{j} P[Y^{(j)} \bar R^{(m-j)}] + \bar R \sum_{j=1}^{m-1} \binom{m-1}{j} h_2^{(j)} U^{(m-j)}.
\end{aligned}
$$
Inserting these into $-\partial_\alpha^{m-1}(Z F)$ and $-\partial_\alpha^m(Z F) = -Z F^{(m)} - m U' F^{(m-1)} - F U^{(m)} - \sum_{j=2}^{m-1} \binom{m}{j} U^{(j)} F^{(m-j)}$, and using $F + \bar R / Z = b$ (Lemma 2.5(1)) and $U' = L Z$, yields
$$
\partial_\alpha^{m-2} \mathcal{N}_1 = -\frac{Z}{\bar Z} R^{(m-1)} + \widetilde S_U^{(m)}, \qquad
\partial_\alpha^{m-1} \mathcal{N}_1 = -\frac{Z}{\bar Z} R^{(m)} - m \frac{Z}{\bar Z}(L - \bar L) R^{(m-1)} - b U^{(m)} + S_U^{(m)},
$$
with
$$
\widetilde S_U^{(m)} := -Z S_{F,1} - \sum_{j=1}^{m-1} \binom{m-1}{j} U^{(j)} F^{(m-1-j)}, \qquad
S_U^{(m)} := -Z S_{F,0} - m U' S_{F,1} - \sum_{j=2}^{m-1} \binom{m}{j} U^{(j)} F^{(m-j)}.
$$

*Decomposition of $\mathcal{N}_2$.* Differentiating (2.20) cancels $h_1' \bar h_1'$, giving $\mathcal{K}' = -2 h_1'' - 2 P[h_1'' \bar h_1 - h_1 \bar h_1'']$. Since $-2 h_1' = Z^{-3/2} U' = (1 + h_3) U'$, $h_3' = -\frac{3}{2} Z^{-5/2} U' = -\frac{3}{2} L Z^{-3/2} = -\frac{3}{2}(1 + h_5) U'$, and $m - 1 \ge 3 > 1$, Leibniz's rule gives
$$
-2 h_1^{(m-1)} = Z^{-3/2} U^{(m-1)} + S_{h,1}, \qquad
-2 h_1^{(m)} = Z^{-3/2} U^{(m)} - \frac{3}{2} m L Z^{-3/2} U^{(m-1)} + S_{h,0},
$$
where
$$
S_{h,1} := \sum_{j=1}^{m-2} \binom{m-2}{j} h_3^{(j)} U^{(m-1-j)}, \qquad
S_{h,0} := \sum_{j=2}^{m-2} \binom{m-1}{j} h_3^{(j)} U^{(m-j)} - \frac{3}{2} U' \sum_{j=1}^{m-2} \binom{m-2}{j} h_5^{(j)} U^{(m-1-j)}.
$$
Next, differentiating $\mathcal{K}'$ ($m - 3 \ge 1$ and $m - 2 \ge 2$ times), using $P = I - \bar P$ on the terms containing $h_1^{(m)}$ or $h_1^{(m-1)}$, and noting $1 + \bar h_1 = \bar Z^{-1/2}$ and $\bar h_1' = -\frac{1}{2} \bar L \bar Z^{-1/2}$, we obtain
$$
\mathcal{K}^{(m-2)} = Z^{-3/2} \bar Z^{-1/2} U^{(m-1)} + S_{\mathcal{K},1}, \qquad
\mathcal{K}^{(m-1)} = Z^{-3/2} \bar Z^{-1/2} \!\left(U^{(m)} - \Big(\frac{3}{2} m L + \frac{m - 2}{2} \bar L\Big) U^{(m-1)}\right) + S_{\mathcal{K},0},
$$
where
$$
\begin{aligned}
S_{\mathcal{K},1} &:= \bar Z^{-1/2} S_{h,1} + 2 \bar P[h_1^{(m-1)} \bar h_1] - 2 \sum_{j=0}^{m-4} \binom{m-3}{j} P[h_1^{(j+2)} \bar h_1^{(m-3-j)}] + 2 \sum_{j=0}^{m-3} \binom{m-3}{j} P[h_1^{(j)} \bar h_1^{(m-1-j)}], \\
S_{\mathcal{K},0} &:= \bar Z^{-1/2} S_{h,0} - \frac{m - 2}{2} \bar L \bar Z^{-1/2} S_{h,1} + 2 \bar P[h_1^{(m)} \bar h_1] + 2(m - 2) \bar P[h_1^{(m-1)} \bar h_1'] \\
&\quad - 2 \sum_{j=0}^{m-4} \binom{m-2}{j} P[h_1^{(j+2)} \bar h_1^{(m-2-j)}] + 2 \sum_{j=0}^{m-2} \binom{m-2}{j} P[h_1^{(j)} \bar h_1^{(m-j)}].
\end{aligned}
$$
Since $Z^{-1} = 1 - Y$ and $(Z^{-1})' = -L Z^{-1}$, expanding $\partial_\alpha^{m-2}(Z^{-1} \mathcal{K}') = Z^{-1} \mathcal{K}^{(m-1)} - (m - 2) L Z^{-1} \mathcal{K}^{(m-2)} - \sum_{l=2}^{m-2} \binom{m-2}{l} Y^{(l)} \mathcal{K}^{(m-1-l)}$ combines the $L$-coefficients as $-(\frac{3}{2} m + m - 2) = -\frac{5m - 4}{2}$. Together with $i Z^{-1} U = i U - i U^2 - i \varphi_{-1, \ge 3}(U)$, we obtain
$$
\partial_\alpha^{m-2} \mathcal{N}_2 = -i \beta h_0 U^{(m)} + i \beta h_0 \!\left(\frac{5m - 4}{2} L + \frac{m - 2}{2} \bar L\right) U^{(m-1)} - b R^{(m-1)} + i U^{(m-2)} + S_R^{(m)},
$$
where
$$
\begin{aligned}
S_R^{(m)} &:= -\sum_{j=1}^{m-2} \binom{m-2}{j} b^{(j)} R^{(m-1-j)} - i \partial_\alpha^{m-2}\big(U^2 + \varphi_{-1, \ge 3}(U) + (1 - Y) a\big) \\
&\quad - i \beta \left(Z^{-1} S_{\mathcal{K},0} - (m - 2) L Z^{-1} S_{\mathcal{K},1} - \sum_{l=2}^{m-2} \binom{m-2}{l} Y^{(l)} (\mathcal{K}')^{(m-2-l)}\right).
\end{aligned}
$$
Taking the difference between $(U_1, R_1)$ and $(U_2, R_2)$ yields (6.2) with
$$
\begin{aligned}
\mathcal{R}_U^{(m)} &:= \Delta S_U^{(m)} - \Delta\!\left(\frac{Z}{\bar Z}\right) R_2^{(m)} - m \Delta\!\left(\frac{Z}{\bar Z}(L - \bar L)\right) R_2^{(m-1)} - (\Delta b) U_2^{(m)}, \\
\widetilde{\mathcal{R}}_U^{(m)} &:= \Delta \widetilde S_U^{(m)} - \Delta\!\left(\frac{Z}{\bar Z}\right) R_2^{(m-1)}, \\
\mathcal{R}_R^{(m)} &:= \Delta S_R^{(m)} - i \beta (\Delta h_0) U_2^{(m)} + i \beta \Delta\!\left(h_0 \Big(\frac{5m - 4}{2} L + \frac{m - 2}{2} \bar L\Big)\right) U_2^{(m-1)} - (\Delta b) R_2^{(m-1)}.
\end{aligned}
$$

*Verification of (6.3)–(6.5).* Consider the auxiliary quantities $U, Y, h_1, h_2, h_3, h_5$ (with space $\mathcal{X}_U := H^{m-1}$), $R, F, b$ (with $\mathcal{X}_R := H^{m-3/2}$), and $\mathcal{K}'$ (with $\mathcal{X}_{\mathcal{K}} := H^{m-3}$). By Lemma 2.1(1)–(3),(7) and Proposition 4.1(2),(7), in setting 2 each of these admits the splitting of Lemma 2.2 with linear parts $(U_0, U_0, -\frac{1}{2} U_0, -2 U_0, -\frac{3}{2} U_0, -\frac{5}{2} U_0)$ (and $\mathbf{w}$ in place of $U_0$ for $x_{i,1}$), $(R_0, R_0, R_0 + \bar R_0)$ (and $\mathbf{r}$ for $x_{i,1}$), and $U_{0,\alpha\alpha}$ (and $\mathbf{w}_{\alpha\alpha}$ for $x_{i,1}$); note that for $\mathcal{K}'$ we use $\|U^\varepsilon\|_{\mathcal{A}^{n+4}} \le C \varepsilon$ and $\|\mathbf{w}\|_{\mathcal{A}^6} \le C \varepsilon^2$ (while in setting 1 we need only $\|\mathcal{K}_2'\|_{\mathcal{A}^{m-1}} \le C(m) \|U_2\|_{\mathcal{A}^{m+1}}$ and $\|\Delta \mathcal{K}'\|_{\mathcal{A}^{1/2}} \le C(M_0)$).

Every elementary bilinear block $B(f, g)$ appearing in $S_{F,1}, S_{F,0}, \widetilde S_U^{(m)}, S_U^{(m)}$ (into $\mathcal{Y} = L^2$) and in $S_{h,1}, S_{h,0}, S_{\mathcal{K},1}, S_{\mathcal{K},0}, S_R^{(m)}$ (into $\mathcal{Y} = H^{1/2}$) satisfies (2.8) by Lemma 2.1(1)–(4):
- *Szegő-shifted terms in $L^2$:* $\bar P[R^{(m)} \bar Y]$ ($\sigma = 0, \ell = \frac{3}{2}$ in (2.4)), $\bar P[R^{(m-1)} \bar Y]$ and $\bar P[R^{(m-1)} \bar Y']$ ($\ell = \frac{1}{2}$), $\bar P[Y^{(m)} \bar R]$ ($\ell = 1$), $P[R \bar Y^{(m)}]$ ($\ell = 1$ in (2.5)), $P[Y \bar R^{(m)}]$ ($\ell = \frac{3}{2}$), and $P[Y' \bar R^{(m-1)}], P[Y \bar R^{(m-1)}]$ ($\ell = \frac{1}{2}$). Each needs at most $\mathcal{A}^2$ on the low factor and at most $\mathcal{A}^m$ on the high factor (using the second inequalities in (2.4)–(2.5) for the swapped bound).
- *Interior products in $L^2$:* $R^{(j)} \bar Y^{(m-1-j)}$ ($0 \le j \le m - 2$), $Y^{(j)} \bar R^{(m-1-j)}$ and $U^{(j)} F^{(m-1-j)}$ ($1 \le j \le m - 1$), $R^{(j)} \bar Y^{(m-j)}$ ($1 \le j \le m - 2$), $Y^{(j)} \bar R^{(m-j)}$ and $U^{(j)} F^{(m-j)}$ ($2 \le j \le m - 1$), and $h_2^{(j)} U^{(m-j)}$ ($1 \le j \le m - 1$). By (2.3) with $\sigma = 0$, each is bounded by $\|f\|_{\mathcal{X}_1} \|g\|_{\mathcal{A}^2} + \|f\|_{\mathcal{A}^2} \|g\|_{\mathcal{X}_2}$.
- *Szegő-shifted terms in $H^{1/2}$:* $\bar P[h_1^{(m)} \bar h_1]$ ($\sigma = \frac{1}{2}, \ell = 1$ in (2.4)), $\bar P[h_1^{(m-1)} \bar h_1]$ and $\bar P[h_1^{(m-1)} \bar h_1']$ ($\sigma = \frac{1}{2}, \ell = 0$), $P[h_1 \bar h_1^{(m)}]$ ($\sigma = \frac{1}{2}, \ell = 1$ in (2.5)), and $P[h_1' \bar h_1^{(m-1)}], P[h_1 \bar h_1^{(m-1)}]$ ($\sigma = \frac{1}{2}, \ell = 0$). Each needs at most $\mathcal{A}^{3/2}$ on the low factor and $\mathcal{A}^m$ on the high factor.
- *Interior products in $H^{1/2}$:* $h_3^{(j)} U^{(m-1-j)}$ and $h_5^{(j)} U^{(m-1-j)}$ ($1 \le j \le m - 2$), $h_3^{(j)} U^{(m-j)}$ ($2 \le j \le m - 2$), $h_1^{(i)} \bar h_1^{(m-1-i)}$ ($1 \le i \le m - 2$), $h_1^{(i)} \bar h_1^{(m-i)}$ ($2 \le i \le m - 2$), $b^{(j)} R^{(m-1-j)}$ ($1 \le j \le m - 2$), and $Y^{(l)} (\mathcal{K}')^{(m-2-l)}$ ($2 \le l \le m - 2$). By (2.3) with $\sigma = \frac{1}{2}$, each is bounded using at most $\mathcal{A}^{5/2}$ on the low factor and $\mathcal{A}^{m+1}$ in the first two bounds of (2.8) (for $Y^{(l)} (\mathcal{K}')^{(m-2-l)}$, $\|Y\|_{H^{m-3/2}} \|\mathcal{K}'\|_{\mathcal{A}^{1/2}} + \|Y\|_{\mathcal{A}^{5/2}} \|\mathcal{K}'\|_{H^{m-7/2}}$).
- *The $a$ and gravity terms:* by (2.4)–(2.5) with $\sigma = m - \frac{3}{2}$, $\|\bar P[\bar R R_\alpha]\|_{H^{m-3/2}} \le \min(\|R\|_{\mathcal{A}^1} \|\bar R\|_{H^{m-3/2}}, \|R\|_{H^1} \|\bar R\|_{\mathcal{A}^{m-3/2}})$ (and similarly for $P[R \bar R_\alpha]$), so $a$ obeys (2.8) into $H^{m-3/2}$. Then $\Delta(Y a) = Y_2 \Delta a + (\Delta Y) a_2 + (\Delta Y)(\Delta a)$ is bounded in $H^{m-3/2}$ by Lemma 2.1(2),(3) (giving $O(\varepsilon^2 E_0)$ in setting 2, since $\|a_2\|_{\mathcal{A}^{m-3/2}} \le C \varepsilon^2$ and $\|\Delta a\|_{H^{m-3/2}} \le C \varepsilon E_0$). For $U^2$ we apply Lemma 2.1(3) and Lemma 2.2 into $H^{m-3/2}$, and for $\varphi_{-1, \ge 3}(U)$ Lemma 2.1(7) gives $\|\Delta \varphi_{-1, \ge 3}(U)\|_{H^{m-3/2}} \le C (\|U_2\|_{\mathcal{A}^{m-3/2}} + \|\mathbf{w}\|_{\mathcal{A}^0})^2 \|\mathbf{w}\|_{H^{m-3/2}}$.

Next, each multiplicative prefactor of a bilinear block $S$ above is either $1 + \alpha$ (for $Z = 1 + U$, $Z^{-1} = 1 - Y$, $\bar Z^{-1/2} = 1 + \bar h_1$) or $\alpha$ (for $\bar R$, $U'$, $\bar L \bar Z^{-1/2}$, $L Z^{-1}$), where $\alpha$ vanishes at $(0, 0)$. For $\Delta(\alpha S) = \alpha_1 \Delta S + (\Delta \alpha) S_2$, Lemma 2.1(2) gives $\|\Delta(\alpha S)\|_{H^\sigma} \le \|\alpha_1\|_{\mathcal{A}^\sigma} \|\Delta S\|_{H^\sigma} + \|\Delta \alpha\|_{H^\sigma} \|S_2\|_{\mathcal{A}^\sigma}$ ($\sigma \in \{0, \frac{1}{2}\}$). In setting 1, $\|\alpha_1\|_{\mathcal{A}^{1/2}} + \|S_2\|_{\mathcal{A}^{1/2}} \le C(m, M_0)$ and $\|\Delta \alpha\|_{H^{1/2}} \le C \mathcal{E}_m$ (as $m \ge 4$ implies $m - 1 \ge 3 \ge \frac{3}{2}$); in setting 2, $\|\alpha_1\|_{\mathcal{A}^{1/2}} \le C \varepsilon$, $\|\Delta S\|_{H^\sigma} \le C \varepsilon E_0$, and $\|S_2\|_{\mathcal{A}^{1/2}} \le C \varepsilon^2$, so $\|\Delta(\alpha S)\|_{H^\sigma} \le C \varepsilon^2 E_0$ (and $\alpha S$ contributes nothing to $\partial_\tau \partial_\lambda|_0$). Finally, for the coefficient-difference terms $(\Delta c) V_2$ (with $c \in \{Z/\bar Z - 1, (Z/\bar Z)(L - \bar L), b, h_0 - 1, h_0(\frac{5m-4}{2} L + \frac{m-2}{2}\bar L)\}$ and $V_2 \in \{U_2^{(m)}, U_2^{(m-1)}, R_2^{(m)}, R_2^{(m-1)}\}$), we have $\|V_2\|_{\mathcal{A}^{1/2}} \le \|(U_2, R_2)\|_{\mathcal{A}^{m+1}}$, $\|\Delta c\|_{H^{1/2}} \le C \mathcal{E}_m$, and in setting 2, $\|\Delta c - c_{\mathrm{lin}}(\mathbf{w}, \mathbf{r})\|_{H^{1/2}} \le C \varepsilon E_0$ and $\|V_2 - V_0\|_{\mathcal{A}^{1/2}} \le C \varepsilon^2$ by Lemma 2.1(7) and Proposition 4.1(7). Summing yields (6.3)–(6.5). $\square$

### 6.2. Quasilinear energies $E_1, E_2, E_3$, cancellations, and dissipation

For an integer $m \ge 4$, set
$$
p_m := \frac{1}{2} - m, \qquad q_m := 2 - m = p_m + \frac{3}{2}, \qquad c_1 := 4m - 3,
$$
and define (with $Z, J, L$ evaluated at $U_1$)
$$
E_1^{(m)} := \int_{\mathbb{R}} \Big[ \beta J^{p_m} \Big(|\mathbf{w}^{(m-1)}|^2 + c_1 \operatorname{Im}(L) \operatorname{Im}\!\big(\overline{\mathbf{w}^{(m-1)}} \mathbf{w}^{(m-2)}\big)\Big) + J^{1-m} |\mathbf{w}^{(m-2)}|^2 + J^{q_m} \operatorname{Im}\!\big(\overline{\mathbf{r}^{(m-1)}} \mathbf{r}^{(m-2)}\big) \Big] d\alpha.
\tag{6.6}
$$
For $m = n \ge 9$, write $E_1 := E_1^{(n)}$, set
$$
c_2 := \frac{8n - 2}{3}, \qquad c_{3a} := -\frac{26n - 29}{9}, \qquad c_{3b} := \frac{8n - 2}{9\beta},
\tag{6.7}
$$
$$
\Phi_2 := c_2 \operatorname{Re} R_0, \qquad \Phi_3 := c_{3a} \operatorname{Im} W_{1,\alpha\alpha} + c_{3b} \operatorname{Im} W_1,
$$
and define the two quasilinear cubic corrections
$$
\begin{aligned}
E_2 &:= \int_{\mathbb{R}} \Phi_2 \operatorname{Im}\!\big(Z^2 \mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n-1)}}\big) \, d\alpha, \\
E_3 &:= \int_{\mathbb{R}} \Phi_3 \Big[ \beta J^{p_n} \operatorname{Im}\!\big(\overline{\mathbf{w}^{(n-1)}} \mathbf{w}^{(n-2)}\big) + J^{q_n} |\mathbf{r}^{(n-2)}|^2 \Big] d\alpha.
\end{aligned}
\tag{6.8}
$$
Also write $E^{(2)}(\mathbf{w}, \mathbf{r})$ for the value of $E_1$ at $U_1 = 0$, namely
$$
E^{(2)}(\mathbf{w}, \mathbf{r}) := \int_{\mathbb{R}} \Big[\beta |\mathbf{w}^{(n-1)}|^2 + |\mathbf{w}^{(n-2)}|^2 + \operatorname{Im}\!\big(\overline{\mathbf{r}^{(n-1)}} \mathbf{r}^{(n-2)}\big)\Big] d\alpha,
$$
and $E^{(3)}(W_1, R_0; \mathbf{w}, \mathbf{r})$ for the part of $E_1 + E_2 + E_3$ (with $U_1$ replaced by $U_0 = W_{1,\alpha}$) that is linear in $(W_1, R_0)$ and quadratic in $(\mathbf{w}, \mathbf{r})$:
$$
\begin{aligned}
E^{(3)}(W_1, R_0; \mathbf{w}, \mathbf{r}) &:= \int_{\mathbb{R}} \Big[ \beta p_n (U_0 + \bar U_0) |\mathbf{w}^{(n-1)}|^2 + (1 - n)(U_0 + \bar U_0) |\mathbf{w}^{(n-2)}|^2 \\
&\quad + q_n (U_0 + \bar U_0) \operatorname{Im}\!\big(\overline{\mathbf{r}^{(n-1)}} \mathbf{r}^{(n-2)}\big) + \beta c_1 \operatorname{Im}(U_{0,\alpha}) \operatorname{Im}\!\big(\overline{\mathbf{w}^{(n-1)}} \mathbf{w}^{(n-2)}\big) \\
&\quad + \Phi_2 \operatorname{Im}\!\big(\mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n-1)}}\big) + \Phi_3 \Big(\beta \operatorname{Im}\!\big(\overline{\mathbf{w}^{(n-1)}} \mathbf{w}^{(n-2)}\big) + |\mathbf{r}^{(n-2)}|^2\Big) \Big] d\alpha.
\end{aligned}
\tag{6.9}
$$
Let $\mathcal{B}^{(2)}((U_0, R_0), (\mathbf{w}, \mathbf{r})) := \left.\partial_\tau \partial_\lambda\right|_{\tau = \lambda = 0} \mathcal{N}^{(2)}(\tau(U_0, R_0) + \lambda(\mathbf{w}, \mathbf{r}))$ be the polarized quadratic nonlinearity of (2.24), and define
$$
\mathcal{Q}_3(W_1, R_0; \mathbf{w}, \mathbf{r}) := D E^{(2)}(\mathbf{w}, \mathbf{r})\big[\mathcal{B}^{(2)}((U_0, R_0), (\mathbf{w}, \mathbf{r}))\big] + \left.\frac{d}{dt}\right|_{\mathrm{lin}} E^{(3)}(W_1, R_0; \mathbf{w}, \mathbf{r}),
\tag{6.10}
$$
where $\left.\frac{d}{dt}\right|_{\mathrm{lin}}$ substitutes the linear time derivatives $\partial_t W_1 \mapsto -R_0$ (so $\partial_t U_0 \mapsto -R_{0,\alpha}$), $\partial_t R_0 \mapsto i U_0 - i \beta U_{0,\alpha\alpha}$, $\partial_t \mathbf{w} \mapsto -\mathbf{r}_\alpha$, and $\partial_t \mathbf{r} \mapsto i \mathbf{w} - i \beta \mathbf{w}_{\alpha\alpha}$.

**Lemma 6.2 (Quasilinear energy identities and dissipation).**
1. *(General $E_1^{(m)}$ bound.) Let $m \ge 4$ and let $(U_1, R_1), (U_2, R_2) \in C(I; H^{m+2}_- \times H^{m+2}_-) \cap C^1(I; H^{m+1}_- \times H^{m+1}_-)$ solve $U_{j,t} = \mathcal{N}_1(U_j, R_j)$, $R_{j,t} = \mathcal{N}_2(U_j, R_j)$ on an interval $I$, with $\sup_I (\|U_2\|_{\mathcal{A}^{m+2}} + \|\mathbf{w}\|_{\mathcal{A}^0}) \le \frac{1}{2}$, $\sup_I \|U_1\|_{\mathcal{A}^0} \le \frac{1}{4}$, and $\sup_I (\|U_2\|_{\mathcal{A}^{m+2}} + \|R_2\|_{\mathcal{A}^{m+2}} + \|\mathbf{w}\|_{\mathcal{A}^4} + \|\mathbf{r}\|_{\mathcal{A}^4}) \le M_0$. Then $E_1^{(m)} \in C^1(I)$,*
   $$
   \big|E_1^{(m)} - \big(\beta \|\mathbf{w}^{(m-1)}\|_{L^2}^2 + \|\mathbf{w}^{(m-2)}\|_{L^2}^2 + \|\mathbf{r}^{(m-2)}\|_{\dot H^{1/2}}^2\big)\big| \le C(m, \beta) \|U_1\|_{\mathcal{A}^1} \mathcal{E}_m^2,
   \tag{6.11}
   $$
   *and $\frac{d}{dt} E_1^{(m)} \le C(m, \beta, M_0) \mathcal{E}_m^2$ on $I$.*
2. *(Cubic-accurate bound at $m = n$.) Under (5.1)–(5.2), set $D_0 := \big(\|\mathbf{w}^{(n+1)}\|_{L^2}^2 + \|\mathbf{r}^{(n)}\|_{\dot H^{1/2}}^2\big)^{1/2}$. Then $|E_1 + E_2 + E_3 - E^{(2)}| \le C \varepsilon E_0^2$, and on $I$,*
   $$
   \frac{d}{dt}(E_1 + E_2 + E_3) \le \mathcal{Q}_3(W_1, R_0; \mathbf{w}, \mathbf{r}) - 2 \mu \min(\beta, 1) D_0^2 + C \mu \varepsilon D_0^2 + C (\varepsilon^2 + \mu) E_0^2 + C (\varepsilon^{9/2} + \mu) E_0.
   \tag{6.12}
   $$

*Proof.* First note that for any $f \in H^1_-$, Plancherel gives $\int \operatorname{Im}(\bar f_\alpha f) \, d\alpha = \int_0^\infty \operatorname{Im}(i k) |\hat f(-k)|^2 \frac{dk}{2\pi} = \|f\|_{\dot H^{1/2}}^2$, and for any real $\psi \in \mathcal{A}^{1/2}$, $|\int \psi \operatorname{Im}(\bar f_\alpha f) \, d\alpha| \le \|\psi\|_{\mathcal{A}^{1/2}} \|f\|_{H^{1/2}} \|f_\alpha\|_{H^{-1/2}}$ by Lemma 2.1(1),(2). Since $\|J^\gamma - 1\|_{\mathcal{A}^1} + \|J^{p_m} \operatorname{Im} L\|_{\mathcal{A}^0} \le C \|U_1\|_{\mathcal{A}^1}$ (by Lemma 2.1(7), writing $J^\gamma = (1 + \varphi_\gamma(U_1))(1 + \varphi_\gamma(\bar U_1))$), this yields (6.11) and $|E_1 + E_2 + E_3 - E^{(2)}| \le C \varepsilon E_0^2$.

Next, for any real-valued $\psi \in C^1_t C^1_b$ and $f \in C^1_t H^1$, integrating by parts in $\int \psi \operatorname{Im}(\bar f_{t,\alpha} f)$ (and using $-\operatorname{Im}(\bar a c) = \operatorname{Im}(\bar c a)$) gives
$$
\frac{d}{dt} \int_{\mathbb{R}} \psi \operatorname{Im}(\bar f_\alpha f) \, d\alpha = \int_{\mathbb{R}} \psi_t \operatorname{Im}(\bar f_\alpha f) \, d\alpha + 2 \int_{\mathbb{R}} \psi \operatorname{Im}(\bar f_\alpha f_t) \, d\alpha + \int_{\mathbb{R}} \psi_\alpha \operatorname{Im}(\bar f f_t) \, d\alpha.
\tag{6.13}
$$
Set $\alpha_0 := J^{p_m} \frac{Z}{\bar Z} = Z^{p_m + 1} \bar Z^{p_m - 1}$. Because $q_m = p_m + \frac{3}{2}$, we have the exact algebraic identities
$$
J^{q_m} \overline{h_0} = Z^{p_m + 3/2} \bar Z^{p_m + 3/2} \bar Z^{-5/2} Z^{-1/2} = \alpha_0, \quad
\partial_\alpha \alpha_0 = \alpha_0 \big((p_m + 1) L + (p_m - 1) \bar L\big), \quad
\partial_\alpha (J^{q_m}) = q_m J^{q_m} (L + \bar L).
$$

*Step 1: Inviscid post-IBP identity for $E_1^{(m)}$.* Let $\mathcal{I}_1^{(m)}(U_2, R_2; \mathbf{w}, \mathbf{r})$ denote the expression obtained by differentiating $E_1^{(m)}$ via (6.13) and substituting $U_{1,t} \mapsto \mathcal{N}_1(U_1, R_1)$ (written $\dot U_1$, with $\partial_t^{\mathrm{inv}} \psi$ for the resulting time derivative of a function $\psi$ of $U_1$), $\mathbf{w}_t \mapsto \Delta \mathcal{N}_1$, and $\mathbf{r}_t \mapsto \Delta \mathcal{N}_2$, expanded via (6.2).
- In $2\beta \operatorname{Re} \int J^{p_m} \overline{\mathbf{w}^{(m-1)}} \partial_\alpha^{m-1}\Delta \mathcal{N}_1$: integrating $-2\beta \operatorname{Re} \int \alpha_0 \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m)}$ by parts gives $+2\beta \operatorname{Re} \int \alpha_0 \overline{\mathbf{w}^{(m)}} \mathbf{r}^{(m-1)} + 2\beta \operatorname{Re} \int \alpha_0 ((p_m + 1) L + (p_m - 1)\bar L) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)}$; the sub-top term gives $-2\beta m \operatorname{Re} \int \alpha_0 (L - \bar L) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)}$; and $-2\beta \operatorname{Re} \int J^{p_m} b \overline{\mathbf{w}^{(m-1)}} \mathbf{w}^{(m)} = \beta \int \partial_\alpha(J^{p_m} b) |\mathbf{w}^{(m-1)}|^2$ since $J^{p_m} b$ is real.
- In $2 \int J^{q_m} \operatorname{Im}(\overline{\mathbf{r}^{(m-1)}} \partial_\alpha^{m-2}\Delta \mathcal{N}_2)$: the top term $-i\beta h_0 \mathbf{w}^{(m)}$ gives $-2\beta \operatorname{Re} \int \overline{\alpha_0} \mathbf{w}^{(m)} \overline{\mathbf{r}^{(m-1)}} = -2\beta \operatorname{Re} \int \alpha_0 \overline{\mathbf{w}^{(m)}} \mathbf{r}^{(m-1)}$, cancelling the top term above identically; the sub-top term gives $+2\beta \operatorname{Re} \int \alpha_0 (\frac{5m-4}{2}\bar L + \frac{m-2}{2} L) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)}$; the advection term $-b \mathbf{r}^{(m-1)}$ vanishes identically since $\operatorname{Im}(-b |\mathbf{r}^{(m-1)}|^2) = 0$; and $+i \mathbf{w}^{(m-2)}$ gives $+2 \operatorname{Re} \int J^{q_m} \overline{\mathbf{w}^{(m-2)}} \mathbf{r}^{(m-1)}$.
- In $\int (J^{q_m})_\alpha \operatorname{Im}(\overline{\mathbf{r}^{(m-2)}} \partial_\alpha^{m-2}\Delta \mathcal{N}_2)$: integrating the top term $-\beta \operatorname{Re} \int q_m \alpha_0 (L + \bar L) \overline{\mathbf{w}^{(m)}} \mathbf{r}^{(m-2)}$ by parts gives $+2\beta \operatorname{Re} \int \alpha_0 \frac{q_m}{2}(L + \bar L) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)} + \beta \operatorname{Re} \int \partial_\alpha(q_m \alpha_0 (L + \bar L)) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-2)}$.
- In $2\beta c_1 \int J^{p_m} \operatorname{Im}(L) \operatorname{Im}(\overline{\mathbf{w}^{(m-1)}} \partial_\alpha^{m-2}\Delta \mathcal{N}_1)$: using $\operatorname{Im}(L) \operatorname{Im}(-z) = \operatorname{Re}(i \operatorname{Im}(L) z) = \operatorname{Re}(\frac{L - \bar L}{2} z)$, the term $-\frac{Z}{\bar Z}\mathbf{r}^{(m-1)}$ gives $+2\beta \operatorname{Re} \int \alpha_0 \frac{c_1}{2}(L - \bar L) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)}$.

Summing the five sub-top coefficients of $2\beta \operatorname{Re} \int \alpha_0 [\cdots] \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-1)}$ gives
$$
\left(p_m + 1 - m + \frac{m - 2}{2} + \frac{q_m}{2} + \frac{c_1}{2}\right) L + \left(p_m - 1 + m + \frac{5m - 4}{2} + \frac{q_m}{2} - \frac{c_1}{2}\right) \bar L = 0
$$
for $p_m = \frac{1}{2} - m$, $q_m = 2 - m$, $c_1 = 4m - 3$. Writing $\mathcal{M}_R^{(m)} := \partial_\alpha^{m-2}\Delta \mathcal{N}_2 + i \beta h_0 \mathbf{w}^{(m)}$ and $\mathcal{M}_U^{(m)} := \partial_\alpha^{m-2}\Delta \mathcal{N}_1$, we obtain the exact derivative-loss-free identity
$$
\begin{aligned}
\mathcal{I}_1^{(m)} &= \beta \int \big(\partial_t^{\mathrm{inv}}(J^{p_m}) + \partial_\alpha(J^{p_m} b)\big) |\mathbf{w}^{(m-1)}|^2 + \int \partial_t^{\mathrm{inv}}(J^{q_m}) \operatorname{Im}(\overline{\mathbf{r}^{(m-1)}} \mathbf{r}^{(m-2)}) + \int \partial_t^{\mathrm{inv}}(J^{1-m}) |\mathbf{w}^{(m-2)}|^2 \\
&\quad + 2\beta \operatorname{Re} \int J^{p_m} \overline{\mathbf{w}^{(m-1)}} \mathcal{R}_U^{(m)} + 2 \operatorname{Im} \int J^{q_m} \overline{\mathbf{r}^{(m-1)}} \mathcal{R}_R^{(m)} + 2 \operatorname{Re} \int J^{1-m} \overline{\mathbf{w}^{(m-2)}} \widetilde{\mathcal{R}}_U^{(m)} \\
&\quad + 2 \operatorname{Re} \int \!\left(J^{q_m} - J^{1-m}\frac{Z}{\bar Z}\right) \overline{\mathbf{w}^{(m-2)}} \mathbf{r}^{(m-1)} + \beta \operatorname{Re} \int \partial_\alpha\big(q_m \alpha_0 (L + \bar L)\big) \overline{\mathbf{w}^{(m-1)}} \mathbf{r}^{(m-2)} \\
&\quad + \int (J^{q_m})_\alpha \operatorname{Im}(\overline{\mathbf{r}^{(m-2)}} \mathcal{M}_R^{(m)}) + \beta c_1 \int \partial_t^{\mathrm{inv}}(J^{p_m} \operatorname{Im} L) \operatorname{Im}(\overline{\mathbf{w}^{(m-1)}} \mathbf{w}^{(m-2)}) \\
&\quad + 2\beta c_1 \int J^{p_m} \operatorname{Im}(L) \operatorname{Im}(\overline{\mathbf{w}^{(m-1)}} \widetilde{\mathcal{R}}_U^{(m)}) + \beta c_1 \int (J^{p_m} \operatorname{Im} L)_\alpha \operatorname{Im}(\overline{\mathbf{w}^{(m-2)}} \mathcal{M}_U^{(m)}).
\end{aligned}
\tag{6.14}
$$
Every coefficient in (6.14) involves at most $\mathcal{A}^3$ norms of $(U_1, R_1)$ (since $\|\dot U_1\|_{\mathcal{A}^2} \le C(\|U_1\|_{\mathcal{A}^3}, \|R_1\|_{\mathcal{A}^3})$), and every integral is bounded by $L^2 \times L^2$ or $H^{1/2} \times H^{-1/2}$ duality (noting $\|\mathcal{M}_U^{(m)}\|_{H^{-1/2}} + \|\mathcal{M}_R^{(m)}\|_{H^{-1/2}} \le C(m, \beta, M_0) \mathcal{E}_m$). Together with (6.3), this proves part 1.

*Step 2: Inviscid post-IBP identities for $E_2$ and $E_3$ ($m = n$).* Let $\mathcal{I}_2, \mathcal{I}_3$ denote the analogous inviscid derivatives of $E_2, E_3$, using $\dot W_1 := -R_0$ and $\dot R_0 := i U_0 - i \beta U_{0,\alpha\alpha}$ (hence $\dot \Phi_2 := c_2 \operatorname{Re} \dot R_0$, $\dot \Phi_3 := c_{3a} \operatorname{Im} \dot W_{1,\alpha\alpha} + c_{3b} \operatorname{Im} \dot W_1$, and extending $\partial_t^{\mathrm{inv}}$ to products of $\Phi_2, \Phi_3$ with functions of $U_1$ by the product rule).
- In $\mathcal{I}_2$, note that $Z^2 h_0 = J^{-1/2}$ and $Z^2 \frac{\bar Z}{Z} = J$ are both real-valued, as are $\Phi_2$ and $b$. Hence:
  - $\operatorname{Im} \int \Phi_2 Z^2 (-i\beta h_0 \mathbf{w}^{(n)}) \overline{\mathbf{w}^{(n-1)}} = -\frac{\beta}{2} \int \Phi_2 J^{-1/2} \partial_\alpha |\mathbf{w}^{(n-1)}|^2 = \frac{\beta}{2} \int \partial_\alpha(\Phi_2 J^{-1/2}) |\mathbf{w}^{(n-1)}|^2$;
  - $\operatorname{Im} \int \Phi_2 Z^2 \mathbf{r}^{(n-2)} \overline{(-\frac{Z}{\bar Z} \mathbf{r}^{(n)})} = -\operatorname{Im} \int \Phi_2 J \mathbf{r}^{(n-2)} \overline{\mathbf{r}^{(n)}} = \operatorname{Im} \int \partial_\alpha(\Phi_2 J) \mathbf{r}^{(n-2)} \overline{\mathbf{r}^{(n-1)}}$ (since $\operatorname{Im}(\Phi_2 J |\mathbf{r}^{(n-1)}|^2) = 0$);
  - the two advection terms combine as $-\operatorname{Im} \int \Phi_2 Z^2 b \partial_\alpha(\mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n-1)}}) = \operatorname{Im} \int \partial_\alpha(\Phi_2 Z^2 b) \mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n-1)}}$.
  Thus
  $$
  \begin{aligned}
  \mathcal{I}_2 &= \operatorname{Im} \int \big(\partial_t^{\mathrm{inv}}(\Phi_2 Z^2) + \partial_\alpha(\Phi_2 Z^2 b)\big) \mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n-1)}} + \frac{\beta}{2} \int \partial_\alpha(\Phi_2 J^{-1/2}) |\mathbf{w}^{(n-1)}|^2 \\
  &\quad + \operatorname{Im} \int \partial_\alpha(\Phi_2 J) \mathbf{r}^{(n-2)} \overline{\mathbf{r}^{(n-1)}} + \operatorname{Im} \int \Phi_2 Z^2 \big(\mathcal{M}_R^{(n)} + b \mathbf{r}^{(n-1)}\big) \overline{\mathbf{w}^{(n-1)}} \\
  &\quad + \operatorname{Im} \int \Phi_2 Z^2 \mathbf{r}^{(n-2)} \overline{\Big(-n \frac{Z}{\bar Z}(L - \bar L) \mathbf{r}^{(n-1)} + \mathcal{R}_U^{(n)}\Big)}.
  \end{aligned}
  $$
- In $\mathcal{I}_3$, applying (6.13) to the first term gives the top contribution $-2\beta \operatorname{Im} \int \Phi_3 \alpha_0 \overline{\mathbf{w}^{(n-1)}} \mathbf{r}^{(n-1)}$. In $2 \operatorname{Re} \int \Phi_3 J^{q_n} \overline{\mathbf{r}^{(n-2)}} (-i\beta h_0 \mathbf{w}^{(n)}) = -2\beta \operatorname{Im} \int \Phi_3 \alpha_0 \overline{\mathbf{w}^{(n)}} \mathbf{r}^{(n-2)}$, integrating by parts produces $+2\beta \operatorname{Im} \int \Phi_3 \alpha_0 \overline{\mathbf{w}^{(n-1)}} \mathbf{r}^{(n-1)}$ (cancelling the first identically) plus $2\beta \operatorname{Im} \int \partial_\alpha(\Phi_3 \alpha_0) \overline{\mathbf{w}^{(n-1)}} \mathbf{r}^{(n-2)}$. Thus
  $$
  \begin{aligned}
  \mathcal{I}_3 &= \beta \int \partial_t^{\mathrm{inv}}(\Phi_3 J^{p_n}) \operatorname{Im}(\overline{\mathbf{w}^{(n-1)}} \mathbf{w}^{(n-2)}) + \int \partial_t^{\mathrm{inv}}(\Phi_3 J^{q_n}) |\mathbf{r}^{(n-2)}|^2 + 2\beta \operatorname{Im} \int \partial_\alpha(\Phi_3 \alpha_0) \overline{\mathbf{w}^{(n-1)}} \mathbf{r}^{(n-2)} \\
  &\quad + 2\beta \int \Phi_3 J^{p_n} \operatorname{Im}(\overline{\mathbf{w}^{(n-1)}} \widetilde{\mathcal{R}}_U^{(n)}) + \beta \int (\Phi_3 J^{p_n})_\alpha \operatorname{Im}(\overline{\mathbf{w}^{(n-2)}} \mathcal{M}_U^{(n)}) + 2 \operatorname{Re} \int \Phi_3 J^{q_n} \overline{\mathbf{r}^{(n-2)}} \mathcal{M}_R^{(n)}.
  \end{aligned}
  $$

*Step 3: Extraction of $\mathcal{Q}_3$.* Set $\mathcal{I}(W_1, R_0; U_2, R_2; \mathbf{w}, \mathbf{r}) := \mathcal{I}_1^{(n)} + \mathcal{I}_2 + \mathcal{I}_3$. Since $(W, Q) \in X_{n+4}$, $(\mathbf{w}, \mathbf{r}) \in H^{n+3}_- \times H^{n+5/2}_-$, so for small $(\tau, \lambda) \in \mathbb{R}^2$ the map $(\tau, \lambda) \mapsto \mathcal{I}(\tau W_1, \tau R_0; \tau U_0, \tau R_0; \lambda \mathbf{w}, \lambda \mathbf{r})$ is smooth and equals the pre-IBP expression identically. Applying $\frac{1}{2}\partial_\tau \partial_\lambda^2|_{\tau = \lambda = 0}$ to the pre-IBP expression yields precisely $\mathcal{Q}_3(W_1, R_0; \mathbf{w}, \mathbf{r})$ in (6.10). On the other hand, applying $\frac{1}{2}\partial_\tau \partial_\lambda^2|_{\tau = \lambda = 0}$ term by term to the post-IBP formulas for $\mathcal{I}_1^{(n)}, \mathcal{I}_2, \mathcal{I}_3$ retains only the terms linear in $(W_1, U_0, R_0)$ and quadratic in $(\mathbf{w}, \mathbf{r})$. Under (5.2), Proposition 4.1(2),(7) and (6.1) give $\|U - U_0\|_{\mathcal{A}^4} + \|R - R_0\|_{\mathcal{A}^4} \le C \varepsilon^2$, hence $\|\dot U - (-R_{0,\alpha})\|_{\mathcal{A}^2} \le C \varepsilon^2$, $\|b - (R_0 + \bar R_0)\|_{\mathcal{A}^2} \le C \varepsilon^2$, $\|J^\gamma - 1 - \gamma(U_0 + \bar U_0)\|_{\mathcal{A}^2} \le C \varepsilon^2$, $\|L - U_{0,\alpha}\|_{\mathcal{A}^2} \le C \varepsilon^2$, $\|\alpha_0 - 1\|_{\mathcal{A}^2} + \|Z^2 - 1\|_{\mathcal{A}^2} \le C \varepsilon$, $\|(J^{q_n} - J^{1-n}\frac{Z}{\bar Z}) - 2\bar U_0\|_{\mathcal{A}^1} \le C \varepsilon^2$, $\|\mathcal{M}_U^{(n)} - (-\mathbf{r}^{(n-1)})\|_{H^{-1/2}} \le C \varepsilon E_0$, $\|\mathcal{M}_R^{(n)} - i \mathbf{w}^{(n-2)}\|_{H^{-1/2}} \le C \varepsilon E_0$, and $\|\mathcal{M}_R^{(n)} + b \mathbf{r}^{(n-1)} - i \mathbf{w}^{(n-2)}\|_{L^2} \le C \varepsilon E_0$. Combining these with (6.4)–(6.5) and Lemma 2.1(1),(2) in every term of $\mathcal{I}_1^{(n)}, \mathcal{I}_2, \mathcal{I}_3$ yields
$$
\big|\mathcal{I}(W_1, R_0; U^\varepsilon, R^\varepsilon; \mathbf{w}, \mathbf{r}) - \mathcal{Q}_3(W_1, R_0; \mathbf{w}, \mathbf{r})\big| \le C \varepsilon^2 E_0^2.
$$

*Step 4: Carrier error, residual, and parabolic dissipation.* On $\operatorname{supp} \widehat{W_1} \subset (-\infty, 0)$, $i \omega(D) W_1 = -Q_{1,\alpha} = -R_0$ and $i \omega(D) R_0 = i U_0 - i \beta U_{0,\alpha\alpha}$, so Proposition 4.1(5) gives $\|\partial_t \Phi_2 - \dot \Phi_2\|_{L^\infty} + \|\partial_t \Phi_3 - \dot \Phi_3\|_{L^\infty} \le C \|e_1\|_{\mathcal{A}^3} \le C \varepsilon^3$, contributing at most $C \varepsilon^3 E_0^2$. Likewise, $U_t - \dot U = -\mu U^{(4)}$ satisfies $\|\mu U^{(4)}\|_{\mathcal{A}^2} \le \mu(\|U^\varepsilon\|_{\mathcal{A}^6} + \pi^{-1/2}\|\mathbf{w}\|_{H^7}) \le C \mu \varepsilon$ (since $n - 1 \ge 8$), so the $-\mu U^{(4)}$ terms in the time derivatives of $J^{p_n}, J^{q_n}, J^{1-n}, J^{p_n}\operatorname{Im} L, Z^2$ contribute at most $C \mu \varepsilon E_0^2$.

By Lemma 2.5(2), $\mathbf{w}_t - \Delta \mathcal{N}_1 = -\mu \mathbf{w}^{(4)} + \mathfrak{s}_U$ and $\mathbf{r}_t - \Delta \mathcal{N}_2 = -\mu \mathbf{r}^{(4)} + \mu \Delta \mathcal{D} + \mathfrak{s}_R$, where
$$
\mathfrak{s}_U := -\mu (U^\varepsilon)^{(4)} - g^\varepsilon_\alpha, \qquad
\mathfrak{s}_R := -\mu (R^\varepsilon)^{(4)} + \mu \mathcal{D}(U^\varepsilon, R^\varepsilon) - \frac{k^\varepsilon_\alpha - R^\varepsilon g^\varepsilon_\alpha}{1 + U^\varepsilon}.
$$
By Proposition 4.1(2),(6),(7) and Lemma 2.1(2),(7), $\|\mathfrak{s}_U\|_{H^{n-1}} + \|\mathfrak{s}_R\|_{H^{n-3/2}} \le C(\varepsilon^{9/2} + \mu)$, so pairing $(\mathfrak{s}_U, \mathfrak{s}_R)$ into (6.13) and $E_1, E_2, E_3$ gives at most $C(\varepsilon^{9/2} + \mu) E_0$.

For the dissipative terms, observe that $\|\mathbf{w}\|_{H^{n+1}} + \|\mathbf{r}\|_{H^{n+1/2}} \le C(D_0 + E_0)$ (since $(1 + |\xi|)^{2r} \le 2^{2r}(1 + |\xi|^{2r})$). Integrating by parts twice in the top $\mathbf{w}$-term and gravity term of $E_1$ gives
$$
-2\mu\beta \operatorname{Re} \int J^{p_n} \overline{\mathbf{w}^{(n-1)}} \mathbf{w}^{(n+3)} = -2\mu\beta \operatorname{Re} \int \partial_\alpha^2(J^{p_n} \overline{\mathbf{w}^{(n-1)}}) \mathbf{w}^{(n+1)} \le -2\mu\beta \|\mathbf{w}^{(n+1)}\|_{L^2}^2 + C \mu \varepsilon (D_0^2 + E_0^2),
$$
and $-2\mu \operatorname{Re} \int J^{1-n} \overline{\mathbf{w}^{(n-2)}} \mathbf{w}^{(n+2)} \le -2\mu \|\mathbf{w}^{(n)}\|_{L^2}^2 + C \mu \varepsilon (D_0^2 + E_0^2) \le C \mu \varepsilon (D_0^2 + E_0^2)$. In the $\mathbf{r}$-term of $E_1$, writing $J^{q_n} = 1 + (J^{q_n} - 1)$ and using Plancherel with $\operatorname{Im}((i k)^{n-1}(-i k)^{n+2}) = \operatorname{Im}(i k^{2n+1}) = +k^{2n+1}$ for $k > 0$ gives
$$
-2\mu \int \operatorname{Im}(\overline{\mathbf{r}^{(n-1)}} \mathbf{r}^{(n+2)}) \, d\alpha = -2\mu \|\mathbf{r}^{(n)}\|_{\dot H^{1/2}}^2,
$$
while $H^{3/2} \times H^{-3/2}$ duality bounds $-2\mu \int (J^{q_n} - 1) \operatorname{Im}(\overline{\mathbf{r}^{(n-1)}} \mathbf{r}^{(n+2)}) - \mu \int (J^{q_n})_\alpha \operatorname{Im}(\overline{\mathbf{r}^{(n-2)}} \mathbf{r}^{(n+2)})$ by $C \mu \|J^{q_n} - 1\|_{\mathcal{A}^{5/2}} \|\mathbf{r}\|_{H^{n+1/2}}^2 \le C \mu \varepsilon (D_0^2 + E_0^2)$. Similarly, the $-\mu \mathbf{w}^{(4)}$ and $-\mu \mathbf{r}^{(4)}$ contributions in the $c_1$-term of $E_1$ and in $E_3$ are bounded by $C \mu \varepsilon (D_0^2 + E_0^2)$ via $H^1 \times H^{-1}$ duality (for $\mathbf{w}^{(n+2)}$) and $H^{3/2} \times H^{-3/2}$ duality (for $\mathbf{r}^{(n+2)}$), and in $E_2$ via $H^{3/2} \times H^{-3/2}$ duality on $\Phi_2 Z^2 \mathbf{r}^{(n+2)} \overline{\mathbf{w}^{(n-1)}}$ and $H^2 \times H^{-2}$ duality on $\Phi_2 Z^2 \mathbf{r}^{(n-2)} \overline{\mathbf{w}^{(n+3)}}$ (since $\|\mathbf{r}^{(n-2)}\|_{H^2} \le \|\mathbf{r}\|_{H^{n+1/2}}$ and $\|\mathbf{w}^{(n+3)}\|_{H^{-2}} \le \|\mathbf{w}\|_{H^{n+1}}$).

Finally, for $\Delta \mathcal{D} = \mathcal{D}(U, R) - \mathcal{D}(U^\varepsilon, R^\varepsilon)$ in (2.23), applying Lemma 2.1(2),(3),(7) to $4 R''' U' + 6 R'' U'' + 4 R' U'''$ and $Z^{-1} = 1 - Y$ (using $\|U^\varepsilon\|_{\mathcal{A}^n} + \|R^\varepsilon\|_{\mathcal{A}^n} \le C \varepsilon$ and $\|\mathbf{w}\|_{\mathcal{A}^3} + \|\mathbf{r}\|_{\mathcal{A}^3} \le C \varepsilon^2$) gives
$$
\|\Delta \mathcal{D}\|_{H^{n-3}} \le C \varepsilon \big(\|\mathbf{w}\|_{H^n} + \|\mathbf{r}\|_{H^n}\big) \le C \varepsilon (D_0 + E_0).
\tag{6.15}
$$
Hence $\|\partial_\alpha^{n-2} \Delta \mathcal{D}\|_{H^{-3/2}} \le \|\Delta \mathcal{D}\|_{H^{n-7/2}} \le \|\Delta \mathcal{D}\|_{H^{n-3}} \le C \varepsilon (D_0 + E_0)$. Pairing $\mu \partial_\alpha^{n-2} \Delta \mathcal{D}$ by $H^{-3/2} \times H^{3/2}$ duality against $J^{q_n} \mathbf{r}^{(n-1)}$, $(J^{q_n})_\alpha \mathbf{r}^{(n-2)}$, $\Phi_2 Z^2 \overline{\mathbf{w}^{(n-1)}}$, and $\Phi_3 J^{q_n} \mathbf{r}^{(n-2)}$ yields at most $C \mu \varepsilon (D_0 + E_0)^2 \le C \mu \varepsilon (D_0^2 + E_0^2)$. Summing all contributions gives (6.12). $\square$

### 6.3. Cubic symbol cancellation and total modified energy

Fix a smooth cutoff $\chi_{\mathrm{hi}} \in C^\infty(\mathbb{R})$ with $0 \le \chi_{\mathrm{hi}} \le 1$, $\chi_{\mathrm{hi}}(k) = 0$ for $k \le K - 1$, and $\chi_{\mathrm{hi}}(k) = 1$ for $k \ge K$. For $k > 0$, define the diagonalized high-frequency variables (setting $a_w(k) := \sqrt{1 + \beta k^2}\, k^{n-2}$ and $a_r(k) := k^{n-3/2}$)
$$
z_\pm(k) := \frac{1}{\sqrt{2}}\big(a_w(k) \hat{\mathbf{w}}(-k) \pm a_r(k) \hat{\mathbf{r}}(-k)\big),
\tag{6.16}
$$
so that $|z_+(k)|^2 + |z_-(k)|^2 = (\beta k^{2n-2} + k^{2n-4})|\hat{\mathbf{w}}(-k)|^2 + k^{2n-3}|\hat{\mathbf{r}}(-k)|^2$, $\hat{\mathbf{w}}(-k) = \frac{z_+(k) + z_-(k)}{\sqrt{2} a_w(k)}$, $\hat{\mathbf{r}}(-k) = \frac{z_+(k) - z_-(k)}{\sqrt{2} a_r(k)}$, and under the linear flow $\partial_t^{\mathrm{lin}} \hat{\mathbf{w}}(-k) = i k \hat{\mathbf{r}}(-k)$, $\partial_t^{\mathrm{lin}} \hat{\mathbf{r}}(-k) = i(1 + \beta k^2) \hat{\mathbf{w}}(-k)$, we have $\partial_t^{\mathrm{lin}} z_\pm(k) = \pm i \omega(k) z_\pm(k)$ (since $k a_w(k) = \omega(k) a_r(k)$ and $(1 + \beta k^2) a_r(k) = \omega(k) a_w(k)$).

In (6.9), every term has the form $\int \phi Q_2 \, d\alpha$ with $\phi, Q_2$ real and $\phi = 2 \operatorname{Re}(P\phi)$. Writing $k_1 = k > 0$, $k_2 = k + \ell$, $u_0 = \widehat{U_0}(-\ell)$, $r_0 = \widehat{R_0}(-\ell)$, $w_1 = \hat{\mathbf{w}}(-k_1)$, $r_1 = \hat{\mathbf{r}}(-k_1)$, $\bar w_2 = \overline{\hat{\mathbf{w}}(-k_2)}$, $\bar r_2 = \overline{\hat{\mathbf{r}}(-k_2)}$, and using $\widehat{W_1}(-\ell) = \frac{i}{\ell} u_0$ (so $\widehat{\operatorname{Im} W_1}(-\ell) = \frac{1}{2\ell} u_0$, $\widehat{\operatorname{Im} W_{1,\alpha\alpha}}(-\ell) = -\frac{\ell}{2} u_0$, $\widehat{\operatorname{Re} R_0}(-\ell) = \frac{1}{2} r_0$), Plancherel gives $E^{(3)} = 2 \operatorname{Re} \iint_{k > 0,\, \ell > 0} \mathfrak{e}_3(k, \ell) \frac{dk\,d\ell}{(2\pi)^2}$ with (temporarily displaying $g = 1$ explicitly as $g$, and setting $\phi_3(\ell) := -\frac{c_{3a}}{2}\ell + \frac{c_{3b}}{2\ell}$ with $c_{3b} = \frac{(8n-2)g}{9\beta}$)
$$
\begin{aligned}
\mathfrak{e}_3(k, \ell) &:= \beta p_n u_0 (k_1 k_2)^{n-1} \bar w_2 w_1 + g(1 - n) u_0 (k_1 k_2)^{n-2} \bar w_2 w_1 \\
&\quad + \frac{q_n}{2} u_0 (k_1 + k_2)(k_1 k_2)^{n-2} \bar r_2 r_1 - \frac{\beta c_1}{4} \ell u_0 (k_1 + k_2)(k_1 k_2)^{n-2} \bar w_2 w_1 \\
&\quad + \frac{c_2}{4} r_0 (k_1 k_2)^{n-2} (k_2 \bar w_2 r_1 + k_1 \bar r_2 w_1) \\
&\quad + \phi_3(\ell) u_0 (k_1 k_2)^{n-2} \Big(\frac{\beta}{2}(k_1 + k_2) \bar w_2 w_1 + \bar r_2 r_1\Big).
\end{aligned}
\tag{6.17}
$$
Define the low-frequency subtractions
$$
\begin{aligned}
E_{\mathrm{cut}}^{(2)}(\mathbf{w}, \mathbf{r}) &:= \int_0^\infty \big(1 - \chi_{\mathrm{hi}}(k)\big) \big(a_w(k)^2 |\hat{\mathbf{w}}(-k)|^2 + a_r(k)^2 |\hat{\mathbf{r}}(-k)|^2\big) \, \frac{dk}{2\pi}, \\
E_{\mathrm{cut}}^{(3)}(W_1, R_0; \mathbf{w}, \mathbf{r}) &:= 2 \operatorname{Re} \iint_{k > 0,\, \ell > 0} \big(1 - \chi_{\mathrm{hi}}(k)\big) \mathfrak{e}_3(k, \ell) \, \frac{dk\,d\ell}{(2\pi)^2},
\end{aligned}
\tag{6.18}
$$
and set $\mathcal{Q}_3^{\mathrm{hi}} := \mathcal{Q}_3 - D E_{\mathrm{cut}}^{(2)}(\mathbf{w}, \mathbf{r})[\mathcal{B}^{(2)}((U_0, R_0), (\mathbf{w}, \mathbf{r}))] - \left.\frac{d}{dt}\right|_{\mathrm{lin}} E_{\mathrm{cut}}^{(3)}(W_1, R_0; \mathbf{w}, \mathbf{r})$.

**Lemma 6.3 (High-frequency cubic symbol cancellation).**
*For $(W_1, Q_1)$ as in (4.2) (so $r_0 = \frac{\omega(\ell)}{\ell} u_0$ and $\operatorname{supp} \widehat{U_0} \subset [-1 - \delta_1, -1 + \delta_1]$) and any $(\mathbf{w}, \mathbf{r}) \in H^{n+1}_- \times H^{n+1}_-$, we have*
$$
\mathcal{Q}_3^{\mathrm{hi}} = 2 \operatorname{Re} \sum_{s_1, s_2 \in \{+1, -1\}} \iint_{k \ge K - 3,\, \ell \in [1 - \delta_1, 1 + \delta_1]} S_{s_1, s_2}(k, \ell) \widehat{U_0}(-\ell) z_{s_1}(k) \overline{z_{s_2}(k + \ell)} \, \frac{dk\,d\ell}{(2\pi)^2},
\tag{6.19}
$$
*where the smooth symbols $S_{s_1, s_2}$ satisfy $|S_{s_1, s_1}(k, \ell)| \le C k^{-1}$ and $|S_{s_1, -s_1}(k, \ell)| \le C$ for all $k \ge K - 3$ and $\ell \in [1 - \delta_1, 1 + \delta_1]$. Consequently, setting $m_{s_1, s_2}(k, \ell) := -S_{s_1, s_2}(k, \ell) / (i \Omega_{s_1, s_2}^{\mathrm{hi}}(k, \ell))$, we have*
$$
|m_{s_1, s_2}(k, \ell)| \le C k^{-3/2} \qquad \forall\, k \ge K - 3,\ \ell \in [1 - \delta_1, 1 + \delta_1],\ s_1, s_2 \in \{+1, -1\}.
\tag{6.20}
$$

*Proof.* In $D(E^{(2)} - E_{\mathrm{cut}}^{(2)})[\mathcal{B}^{(2)}]$, the weight $\chi_{\mathrm{hi}}(k)$ vanishes for $k \le K - 1$. Since $K - 1 = \kappa_* + 3 > 4 > 1 + \delta_1$, every term of $\mathcal{B}^{(2)}$ of the form $P[R_0 \bar{\mathbf{w}}]$, $P[U_0 \bar{\mathbf{r}}]$, $P[R_0 \bar{\mathbf{r}}]$, or $P[U_{0,\alpha}\bar{\mathbf{w}} - U_0 \bar{\mathbf{w}}_\alpha]$ has Fourier support in $[-1 - \delta_1, 0]$ and therefore vanishes identically on $\operatorname{supp} \chi_{\mathrm{hi}}$. From (2.24) (with $g = 1$ displayed as $g$, and $a_w(k)^2 = (g + \beta k^2) k^{2n-4}$), the remaining holomorphic–holomorphic terms evaluated at $-k_2 = -(k_1 + \ell)$ (where $\chi_{\mathrm{hi}}(k_2) \neq 0$ forces $k_1 = k_2 - \ell > K - 1 - (1 + \delta_1) > K - 3$) have symbols
$$
w_{2,t}^{(2)} = i k_2 (u_0 r_1 + w_1 r_0), \qquad
r_{2,t}^{(2)} = i k_2 r_0 r_1 - 2 i g u_0 w_1 - i \beta \big(k_1^2 + \ell^2 + \tfrac{3}{2} k_2^2\big) u_0 w_1,
$$
while the remaining holomorphic–antiholomorphic terms evaluated at $-k_1 = -k_2 + \ell$ (where $\chi_{\mathrm{hi}}(k_1) \neq 0$ forces $k_1 \ge K - 1$), after conjugating inside $2 \operatorname{Re}$, have symbols
$$
\overline{w_{1,t}^{(2)}} = -i k_1 (-\bar r_2 u_0 + r_0 \bar w_2), \qquad
\overline{r_{1,t}^{(2)}} = -i k_1 \bar r_2 r_0 + \tfrac{1}{2} i \beta k_1 (k_2 + \ell) \bar w_2 u_0.
$$
Hence $\mathcal{Q}_3^{\mathrm{hi}} = 2 \operatorname{Re} \iint_{k \ge K - 3} \mathfrak{q}(k, \ell) \frac{dk\,d\ell}{(2\pi)^2}$, where
$$
\begin{aligned}
\mathfrak{q}(k, \ell) &= \chi_{\mathrm{hi}}(k_2) \big(a_w(k_2)^2 \bar w_2 w_{2,t}^{(2)} + a_r(k_2)^2 \bar r_2 r_{2,t}^{(2)}\big) \\
&\quad + \chi_{\mathrm{hi}}(k_1) \big(a_w(k_1)^2 \overline{w_{1,t}^{(2)}} w_1 + a_r(k_1)^2 \overline{r_{1,t}^{(2)}} r_1\big) + \chi_{\mathrm{hi}}(k_1) \left.\frac{d}{dt}\right|_{\mathrm{lin}} \mathfrak{e}_3(k, \ell),
\end{aligned}
$$
with $\left.\frac{d}{dt}\right|_{\mathrm{lin}}$ acting via $(u_0, r_0, w_1, r_1, \bar w_2, \bar r_2) \mapsto (i\ell r_0, i(g + \beta \ell^2) u_0, i k_1 r_1, i(g + \beta k_1^2) w_1, -i k_2 \bar r_2, -i(g + \beta k_2^2) \bar w_2)$. By parity of the $(w, r)$-degree (every term of $\mathfrak{e}_3$ has an even number of $(r_0, r_1, \bar r_2)$ factors, and $\left.\frac{d}{dt}\right|_{\mathrm{lin}}$ flips this parity), $\mathfrak{q}$ contains only the four monomials
$$
\mathfrak{q}(k, \ell) = P_{ww} r_0 \bar w_2 w_1 + P_{rr} r_0 \bar r_2 r_1 + P_{wr} u_0 \bar w_2 r_1 + P_{rw} u_0 \bar r_2 w_1.
$$
On the compact set $k \in [K - 3, K]$, $\ell \in [1 - \delta_1, 1 + \delta_1]$, all four coefficients are uniformly bounded, so the desired bounds on $S_{s_1, s_2}$ hold immediately there.

Now assume $k \ge K$, so $\chi_{\mathrm{hi}}(k_1) = \chi_{\mathrm{hi}}(k_2) = 1$, and $P_{ww}, P_{rr}, P_{wr}, P_{rw}$ are polynomials in $k$ (with coefficients smooth in $\ell \in [1 - \delta_1, 1 + \delta_1]$). Put $\tau := k^{-1} \in (0, K^{-1}]$ and $K_\alpha := (1 + \ell \tau)^\alpha = 1 + \alpha \ell \tau + \binom{\alpha}{2} \ell^2 \tau^2 + O(\tau^3)$, and expand $\tau^{2n} \mathfrak{q}$ using the three parts $\mathfrak{q} = \mathfrak{q}_1 + \mathfrak{q}_2 + \mathfrak{q}_3$ corresponding to $E_1$, $E_2$, and $E_3$:
- *Contribution of $E_1$ ($\tau^{2n} \mathfrak{q}_1$):*
  - $r_0 \bar w_2 w_1$: $i\beta \tau (K_{2n-1} - 1) + i\beta p_n \ell \tau^2 K_{n-1} + O(\tau^3) = i\beta \ell (2n - 1 + p_n) \tau^2 + O(\tau^3) = \frac{i\beta \ell (2n - 1)}{2} \tau^2 + O(\tau^3)$.
  - $r_0 \bar r_2 r_1$: $i \tau^2 (K_{2n-2} - 1) + \frac{i}{2} q_n \ell \tau^3 (1 + K_1) K_{n-2} = i \ell (2n - 2 + q_n) \tau^3 + O(\tau^4) = i n \ell \tau^3 + O(\tau^4)$.
  - $u_0 \bar w_2 r_1$: $i\beta \tau \big[K_{2n-1} + \frac{1}{2}(1 + 2\ell\tau) + p_n K_{n-1} - \frac{q_n}{2}(1 + K_1) K_n - \frac{c_1}{4} \ell \tau (1 + K_1) K_{n-2}\big] + i g \tau^3 (1 + (1 - n) - q_n) + O(\tau^4)$. The $g \tau^3$ term vanishes since $q_n = 2 - n$; the $\tau^1$ coefficient is $\frac{3}{2} + p_n - q_n = 0$; the $\tau^2$ coefficient is $i\beta \ell [2n + p_n(n - 1) - q_n(n + \frac{1}{2}) - \frac{c_1}{2}] = 0$; and the $\tau^3$ coefficient is $i\beta \ell^2 \big[\binom{2n-1}{2} + p_n \binom{n-1}{2} - q_n \frac{n^2}{2} - \frac{c_1}{2}(n - \frac{3}{2})\big] = \frac{i\beta \ell^2 (3n^2 - n - 3)}{4}$.
  - $u_0 \bar r_2 w_1$: $i\beta \tau \big[1 - K_{2n-3}(1 + \ell^2 \tau^2) - \frac{3}{2} K_{2n-1} - p_n K_n + \frac{q_n}{2}(1 + K_1) K_{n-2} + \frac{c_1}{4} \ell \tau (1 + K_1) K_{n-1}\big] + i g \tau^3 (1 - 2 - (1 - n) + q_n) + O(\tau^4)$. Again $g \tau^3$ vanishes, $\tau^1$ is $-\frac{3}{2} - p_n + q_n = 0$, $\tau^2$ is $i\beta \ell [-(2n - 3) - \frac{3}{2}(2n - 1) - p_n n + q_n(n - \frac{3}{2}) + \frac{c_1}{2}] = 0$, and $\tau^3$ is $i\beta \ell^2 \big[-\binom{2n-3}{2} - 1 - \frac{3}{2}\binom{2n-1}{2} - p_n \binom{n}{2} + q_n \frac{(n-2)^2}{2} + \frac{c_1}{2}(n - \frac{1}{2})\big] = \frac{i\beta \ell^2 (-3n^2 + 13n - 15)}{4}$.
- *Contribution of $E_2$ ($\tau^{2n} \mathfrak{q}_2$):* differentiating $\frac{c_2}{4} r_0 \tau^3 K_{n-2}(K_1 \bar w_2 r_1 + \bar r_2 w_1)$ gives
  - $r_0 \bar w_2 w_1$: $\frac{i\beta c_2}{4} \tau K_{n-2}(K_1 - K_2) + O(\tau^3) = -\frac{i\beta c_2 \ell}{4} \tau^2 + O(\tau^3)$;
  - $r_0 \bar r_2 r_1$: $\frac{i c_2}{4} \tau^2 K_{n-2}(1 - K_2) = -\frac{i c_2 \ell}{2} \tau^3 + O(\tau^4)$;
  - $u_0 \bar w_2 r_1$ and $u_0 \bar r_2 w_1$: each $\frac{i c_2 (\beta \ell^2 + g)}{4} \tau^3 + O(\tau^4)$.
- *Contribution of $E_3$ ($\tau^{2n} \mathfrak{q}_3$):* differentiating $\phi_3(\ell) u_0 \tau^3 K_{n-2}[\frac{\beta}{2}(1 + K_1)\bar w_2 w_1 + \tau \bar r_2 r_1]$ gives $O(\tau^3)$ for $r_0 \bar w_2 w_1$, $O(\tau^4)$ for $r_0 \bar r_2 r_1$, and for $u_0 \bar w_2 r_1$ and $u_0 \bar r_2 w_1$ respectively $i\beta \phi_3 \tau^2 K_{n-2}[\frac{1}{2}(1 + K_1) - K_2] + O(\tau^4)$ and $i\beta \phi_3 \tau^2 K_{n-2}[1 - \frac{1}{2}(1 + K_1) K_1] + O(\tau^4)$, both equal to $-\frac{3}{2} i\beta \ell \phi_3(\ell) \tau^3 + O(\tau^4) = \frac{3 i \beta}{4}(c_{3a} \ell^2 - c_{3b}) \tau^3 + O(\tau^4)$.

Summing with the values (6.7) ($c_2 = \frac{8n-2}{3}$, $c_{3a} = -\frac{26n-29}{9}$, $c_{3b} = \frac{(8n-2)g}{9\beta}$) and returning to $k = \tau^{-1}$ (with $g = 1$) gives, uniformly for $k \ge K$ and $\ell \in [1 - \delta_1, 1 + \delta_1]$,
$$
\begin{aligned}
P_{ww}(k, \ell) &= \frac{i \beta \ell (n - 1)}{3} k^{2n-2} + O(k^{2n-3}), &
P_{rr}(k, \ell) &= -\frac{i \ell (n - 1)}{3} k^{2n-3} + O(k^{2n-4}), \\
P_{wr}(k, \ell) &= \frac{i \beta \ell^2 (3n^2 - 7n + 6)}{4} k^{2n-3} + O(k^{2n-4}), &
P_{rw}(k, \ell) &= -\frac{i \beta \ell^2 (3n^2 - 7n + 6)}{4} k^{2n-3} + O(k^{2n-4}).
\end{aligned}
\tag{6.21}
$$
Substituting (6.16) and $r_0 = \frac{\omega(\ell)}{\ell} u_0$ yields (6.19) with
$$
S_{s_1, s_2}(k, \ell) = \frac{1}{2}\!\left[\frac{\omega(\ell)}{\ell}\!\left(\frac{P_{ww}}{a_w(k) a_w(k_2)} + s_1 s_2 \frac{P_{rr}}{a_r(k) a_r(k_2)}\right) + s_1 \frac{P_{wr}}{a_w(k_2) a_r(k)} + s_2 \frac{P_{rw}}{a_r(k_2) a_w(k)}\right].
$$
Since $a_w(k) a_w(k_2) = \beta k^{2n-2}(1 + O(k^{-1}))$, $a_r(k) a_r(k_2) = k^{2n-3}(1 + O(k^{-1}))$, and $a_w(k_2) a_r(k), a_r(k_2) a_w(k) = \sqrt{\beta}\, k^{2n - 5/2}(1 + O(k^{-1}))$, (6.21) gives $|S_{s_1, -s_1}(k, \ell)| \le C$, while for $s_1 = s_2$ both the leading $O(1)$ terms $\pm \frac{i\ell(n-1)}{3}$ and the leading $O(k^{-1/2})$ terms $\pm \frac{i\sqrt{\beta}\ell^2(3n^2 - 7n + 6)}{4} k^{-1/2}$ cancel, leaving $|S_{s_1, s_1}(k, \ell)| \le C k^{-1}$. Dividing by $\Omega_{s_1, s_2}^{\mathrm{hi}}(k, \ell)$ and applying (3.8) yields (6.20). $\square$

Now define the bounded high-frequency normal-form correction and the total modified energy:
$$
\widetilde{\mathcal{J}} := 2 \operatorname{Re} \sum_{s_1, s_2 \in \{+1, -1\}} \iint_{k \ge K - 3,\, \ell \in [1 - \delta_1, 1 + \delta_1]} m_{s_1, s_2}(k, \ell) \widehat{U_0}(-\ell) z_{s_1}(k) \overline{z_{s_2}(k + \ell)} \, \frac{dk\,d\ell}{(2\pi)^2},
$$
$$
E_{\mathrm{hi}} := E_1 + E_2 + E_3 - E_{\mathrm{cut}}^{(2)} - E_{\mathrm{cut}}^{(3)} + \widetilde{\mathcal{J}}, \qquad E := E_{\mathrm{low}} + E_{\mathrm{hi}},
\tag{6.22}
$$
where $E_{\mathrm{low}}$ is given by Proposition 5.3 for $\beta \in (0, 2) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$ and by Proposition 5.4 for $\beta \ge 2$.

**Proposition 6.4 (Total modified energy estimate).**
*Assume $\beta \in (0, \infty) \setminus \{\frac{1}{4}, \frac{1}{3}, \frac{1}{2}\}$ (and (1.14) if $\beta \ge 2$). There exist $\varepsilon_2 \in (0, \min(\varepsilon_1, \frac{1}{8}))$ and constants $c_*, C_* > 0$, depending only on $(\beta, n, T_0, C_0)$, such that for every $\varepsilon \in (0, \varepsilon_2)$, every $\mu \in [0, \varepsilon^{10}]$, and every solution $(W, Q) \in C^1(I; X_{n+4})$ of (5.1) satisfying $E_0(t) \le \varepsilon^2$ on $I$, we have*
$$
c_* E_0(t)^2 \le E(t) \le C_* E_0(t)^2, \qquad
\frac{d}{dt} E(t) \le C_* \varepsilon^2 E(t) + C_* \varepsilon^{9/2} E(t)^{1/2} \qquad \forall\, t \in I.
\tag{6.23}
$$
*Moreover, the equivalence $c_* E_0^2 \le E \le C_* E_0^2$ holds for any $(W, Q) \in X_n$ with $E_0 \le \varepsilon^2$, and $t \mapsto E(t)$ is continuous on $[0, T)$ whenever $(W, Q) \in C([0, T); X_n)$ satisfies $E_0(t) \le \varepsilon^2$ on $[0, T)$.*

*Proof.* Write $\mathbf{w}_t = -\mathbf{r}_\alpha + \mathbf{w}_t^{\mathrm{NL}} - \mu \mathbf{w}^{(4)} + \mathfrak{s}_U$ and $\mathbf{r}_t = i \mathbf{w} - i \beta \mathbf{w}_{\alpha\alpha} + \mathbf{r}_t^{\mathrm{NL}} - \mu \mathbf{r}^{(4)} + \mu \Delta \mathcal{D} + \mathfrak{s}_R$, where $\mathbf{w}_t^{\mathrm{NL}} := \Delta(\mathcal{N}_1 - \mathcal{N}_1^{(1)})$ and $\mathbf{r}_t^{\mathrm{NL}} := \Delta(\mathcal{N}_2 - \mathcal{N}_2^{(1)})$. Since $\mathcal{N}_1 - \mathcal{N}_1^{(1)} = -\partial_\alpha(U F - P[R \bar Y - Y \bar R])$ and $\mathcal{N}_2 - \mathcal{N}_2^{(1)} = -b R_\alpha - i \psi_{-1}(U) - i(1 - Y) a + i \beta Y \mathcal{K}' - i \beta \partial_\alpha(-2 \partial_\alpha \psi_{-1/2}(U) - 2 P[h_1' \bar h_1 - h_1 \bar h_1'])$, Lemma 2.1(1)–(3),(7), Proposition 4.1(2),(7), and (6.1) give
$$
\|\mathbf{w}_t^{\mathrm{NL}}\|_{H^{n-5/2}} + \|\mathbf{r}_t^{\mathrm{NL}}\|_{H^{n-3}} \le C \varepsilon E_0, \qquad
\|\mathbf{w}_t^{\mathrm{NL}} - \mathcal{B}_1^{(2)}\|_{L^2} + \|\mathbf{r}_t^{\mathrm{NL}} - \mathcal{B}_2^{(2)}\|_{L^2} \le C \varepsilon^2 E_0,
\tag{6.24}
$$
where $\mathcal{B}^{(2)} = \mathcal{B}^{(2)}((U_0, R_0), (\mathbf{w}, \mathbf{r}))$ (the second bound uses only $U, R$ in $\mathcal{A}^2$ and $H^2$, where $\|U - U_0\|_{\mathcal{A}^2} + \|R - R_0\|_{\mathcal{A}^2} \le C \varepsilon^2$).

*Coercivity and continuity.* By (6.17), (6.20), and Lemma 2.1(5), $|E_{\mathrm{cut}}^{(3)}| + |\widetilde{\mathcal{J}}| \le C \|U_0\|_{\mathcal{A}^0} \mathcal{E}_n^2 \le C \varepsilon E_0^2$ (and every term of $E_{\mathrm{low}}$ and $E_{\mathrm{hi}}$ is well-defined and continuous in $(t, W, Q) \in [0, T_0 \varepsilon^{-2}] \times X_n$, interpreting $\int \psi \operatorname{Im}(\overline{\mathbf{r}^{(n-1)}} \mathbf{r}^{(n-2)})$ via $H^{-1/2} \times H^{1/2}$ duality). Since $E^{(2)} - E_{\mathrm{cut}}^{(2)} \ge \int_K^\infty (\beta k^{2n-2}|\hat{\mathbf{w}}(-k)|^2 + k^{2n-3}|\hat{\mathbf{r}}(-k)|^2) \frac{dk}{2\pi}$, $|\hat{\mathbf{w}}(-k)| = k |\hat w(-k)|$, and $\|\mathbf{r} - q_\alpha\|_{H^{n-3/2}} \le C \varepsilon E_0$ by (6.1), combining Lemma 6.2(2) with (5.13) gives
$$
E \ge c_{\mathrm{low}} \int_0^{K+1} \big(|\hat w(-k)|^2 + k |\hat q(-k)|^2\big) \frac{dk}{2\pi} + \int_K^\infty \big(\beta k^{2n} |\hat w(-k)|^2 + k^{2n-3} |\widehat{q_\alpha}(-k)|^2\big) \frac{dk}{2\pi} - C \varepsilon E_0^2.
$$
Because $(1 + k)^{2n} \le (1 + K)^{2n}$ and $(1 + k)^{2n-3} k^2 \le (1 + K)^{2n-3} K k$ on $[0, K]$, while $(1 + k) \le 2 k$ and $k \le k^{2n-1}$ on $[K, \infty)$ (as $K > 1$), the two integrals dominate $2 c_* E_0^2$ for a constant $c_* = c_*(\beta, n, T_0, C_0) > 0$. Shrinking $\varepsilon_2$ so that $C \varepsilon_2 \le c_*$ gives $c_* E_0^2 \le E \le C_* E_0^2$.

*Time derivative of $E_{\mathrm{cut}}^{(2)}$, $E_{\mathrm{cut}}^{(3)}$, and $\widetilde{\mathcal{J}}$.* Because $D E_{\mathrm{cut}}^{(2)}[\mathcal{N}^{(1)}(\mathbf{w}, \mathbf{r})] = 0$ and $1 - \chi_{\mathrm{hi}}(k)$ is supported in $[0, K]$, (6.24) and $\|\Delta \mathcal{D}\|_{L^2} \le C \varepsilon E_0$ yield
$$
\left|\frac{d}{dt} E_{\mathrm{cut}}^{(2)} - D E_{\mathrm{cut}}^{(2)}[\mathcal{B}^{(2)}]\right| \le C (\varepsilon^2 + \mu) E_0^2 + C (\varepsilon^{9/2} + \mu) E_0,
$$
and similarly (since $k \le K$ and $k + \ell \le K + 2$ on $\operatorname{supp}(1 - \chi_{\mathrm{hi}})$)
$$
\left|\frac{d}{dt} E_{\mathrm{cut}}^{(3)} - \left.\frac{d}{dt}\right|_{\mathrm{lin}} E_{\mathrm{cut}}^{(3)}\right| \le C (\varepsilon^2 + \mu) E_0^2 + C (\varepsilon^{9/2} + \mu) E_0.
$$
For $\widetilde{\mathcal{J}}$, write $\partial_t z_\pm(k) = \pm i \omega(k) z_\pm(k) - \mu k^4 z_\pm(k) + N_\pm(k)$ for $k \ge K - 3$, where $N_\pm(k) := \frac{1}{\sqrt{2}}\big(a_w(k) \widehat{(\mathbf{w}_t^{\mathrm{NL}} + \mathfrak{s}_U)}(-k) \pm a_r(k) \widehat{(\mathbf{r}_t^{\mathrm{NL}} + \mu \Delta \mathcal{D} + \mathfrak{s}_R)}(-k)\big)$. By (6.15) and (6.24), since $k^{-3/2} a_w(k) \le C k^{n-5/2}$ and $k^{-3/2} a_r(k) = k^{n-3}$,
$$
\big\|\mathbf{1}_{k \ge K-3} k^{-3/2} N_\pm\big\|_{L^2} \le C \varepsilon E_0 + C \mu \varepsilon (D_0 + E_0) + C (\varepsilon^{9/2} + \mu).
$$
Also $\partial_t \widehat{U_0}(-\ell) = i \omega(\ell) \widehat{U_0}(-\ell) + \widehat{e_{1,\alpha}}(-\ell)$ with $\|e_{1,\alpha}\|_{\mathcal{A}^0} \le C \varepsilon^3$. Differentiating $\widetilde{\mathcal{J}}$, the linear part multiplies $m_{s_1, s_2}(k, \ell)$ by $i(\omega(\ell) + s_1 \omega(k) - s_2 \omega(k + \ell)) = i \Omega_{s_1, s_2}^{\mathrm{hi}}(k, \ell)$, giving $-\mathcal{Q}_3^{\mathrm{hi}}$ and cancelling $\mathcal{Q}_3^{\mathrm{hi}}$ identically. For the remaining terms, note $k \le k + \ell \le 2 k$ for $k \ge K - 3 > 2$ and $\ell \in [1 - \delta_1, 1 + \delta_1]$. Using (6.20) and Lemma 2.1(5):
- the $\widehat{e_{1,\alpha}}$ term is bounded by $C \|e_{1,\alpha}\|_{\mathcal{A}^0} E_0^2 \le C \varepsilon^3 E_0^2$;
- the $N_\pm$ terms are bounded by $C \|U_0\|_{\mathcal{A}^0} E_0 \|\mathbf{1}_{k \ge K-3} k^{-3/2} N_\pm\|_{L^2} \le C \varepsilon^2 E_0^2 + C \mu \varepsilon^2 (D_0^2 + E_0^2) + C (\varepsilon^{9/2} + \mu) E_0$;
- the $-\mu k^4 z_{s_1}(k)$ and $-\mu (k + \ell)^4 \overline{z_{s_2}(k + \ell)}$ terms satisfy $k^{-3/2} \max(k^4, (k + \ell)^4) \le C k^2 (k + \ell)^2$, so they are bounded by $C \mu \|U_0\|_{\mathcal{A}^0} (\|\mathbf{1}_{k \ge K-3} k^2 z_+\|_{L^2}^2 + \|\mathbf{1}_{k \ge K-3} k^2 z_-\|_{L^2}^2) \le C \mu \varepsilon (\|\mathbf{w}\|_{H^{n+1}}^2 + \|\mathbf{r}\|_{H^{n+1/2}}^2) \le C \mu \varepsilon (D_0^2 + E_0^2)$.

Adding (5.14), (6.12), and the estimates for $-\frac{d}{dt} E_{\mathrm{cut}}^{(2)}$, $-\frac{d}{dt} E_{\mathrm{cut}}^{(3)}$, and $\frac{d}{dt} \widetilde{\mathcal{J}}$ yields
$$
\frac{d}{dt} E \le \big(-2 \min(\beta, 1) + C \varepsilon\big) \mu D_0^2 + C (\varepsilon^2 + \mu) E_0^2 + C (\varepsilon^{9/2} + \mu) E_0.
$$
Shrinking $\varepsilon_2$ so that $C \varepsilon_2 \le \min(\beta, 1)$, using $\mu \le \varepsilon^{10} \le \varepsilon^{9/2} \le \varepsilon^2$, and substituting $E_0 \le c_*^{-1/2} E^{1/2}$ yields (6.23). $\square$


---

## 7. Existence, Uniqueness, Eulerian Reconstruction, and Proof of Lemma 1.4

### 7.1. Parabolic regularization: local existence, continuation, and smoothing

Recall $X_r = H^r_- \times H^{r-1/2}_-$ (for any $r \in \mathbb{R}$), equipped with $\|(W, Q)\|_{X_r} := \|W\|_{H^r} + \|Q\|_{H^{r-1/2}}$. Write (5.1) as $\partial_t \mathcal{U} + \mu \partial_\alpha^4 \mathcal{U} = \mathcal{F}(\mathcal{U})$ for $\mathcal{U} = (W, Q)$, where
$$
\mathcal{F}(W, Q) := \left(-F(1 + W_\alpha),\; -F Q_\alpha + i W - P\!\left[\frac{|Q_\alpha|^2}{J}\right] - i \beta \mathcal{K}(W_\alpha)\right).
$$
For $\mu > 0$ and $t \ge 0$, define the Fourier-multiplier semigroup $S_\mu(t)$ by $\widehat{S_\mu(t) f}(\xi) := e^{-\mu t \xi^4} \hat f(\xi)$. Then $S_\mu(t)$ preserves $L^2_-$, is a strongly continuous contraction semigroup on $H^r_-$ for every $r \in \mathbb{R}$ (by dominated convergence), satisfies $\|S_\mu(t) f\|_{\mathcal{A}^0} \le \|f\|_{\mathcal{A}^0}$, and for every $\theta \ge 0$ and $t > 0$ obeys
$$
\|S_\mu(t) f\|_{H^{r+\theta}} \le C_\theta \big(1 + (\mu t)^{-\theta/4}\big) \|f\|_{H^r},
\tag{7.1}
$$
since $(1 + |\xi|)^\theta e^{-\mu t \xi^4} \le 2^\theta \big(1 + (\mu t)^{-\theta/4} \sup_{u \ge 0} u^\theta e^{-u^4}\big)$.

**Lemma 7.1 (Regularized Cauchy problem).**
*Let $\mu > 0$, $n \ge 9$, and $\mathcal{U}_0 = (W_0, Q_0) \in X_n$ with $\|W_{0,\alpha}\|_{\mathcal{A}^0} < \frac{1}{4}$. Then there exist a maximal time $T_\mu \in (0, \infty]$ and a unique mild solution $\mathcal{U} = (W, Q) \in C([0, T_\mu); X_n)$ of $\mathcal{U}(t) = S_\mu(t) \mathcal{U}_0 + \int_0^t S_\mu(t - \tau) \mathcal{F}(\mathcal{U}(\tau)) \, d\tau$ satisfying $\|W_\alpha(t)\|_{\mathcal{A}^0} < \frac{1}{4}$ for all $t \in [0, T_\mu)$. Moreover:*
1. *If $T_\mu < \infty$, then $\limsup_{t \to T_\mu^-} \|\mathcal{U}(t)\|_{X_n} = \infty$ or $\limsup_{t \to T_\mu^-} \|W_\alpha(t)\|_{\mathcal{A}^0} = \frac{1}{4}$.*
2. *$\mathcal{U} \in C((0, T_\mu); X_{n+8}) \cap C^1((0, T_\mu); X_{n+4}) \cap C^1([0, T_\mu); X_{n-4})$, and $\mathcal{U}$ solves (5.1) classically on $(0, T_\mu)$ (and in $X_{n-4}$ on $[0, T_\mu)$).*

*Proof.* First, for any integer $m \ge 4$ and any $B > 0$, if $\mathcal{U}_1, \mathcal{U}_2 \in X_m$ satisfy $\|W_{i,\alpha}\|_{\mathcal{A}^0} \le \frac{1}{4}$ and $\|\mathcal{U}_i\|_{X_m} \le B$, then $J_i^{-1} - 1 = \varphi_{-1}(W_{i,\alpha}) + \varphi_{-1}(\bar W_{i,\alpha}) + \varphi_{-1}(W_{i,\alpha})\varphi_{-1}(\bar W_{i,\alpha})$ and $h_{1,i} = \varphi_{-1/2}(W_{i,\alpha})$ are bounded and Lipschitz in $H^{m-1}$ by Lemma 2.1(1)–(3),(7) (since $m - 2 \ge 2 \ge 1$). Using (2.20) and Lemma 2.1(2),(3), $\mathcal{F}$ maps into $X_{m - 3/2} = H^{m-3/2}_- \times H^{m-2}_-$ with
$$
\|\mathcal{F}(\mathcal{U}_1)\|_{X_{m-3/2}} \le C_m(B), \qquad
\|\mathcal{F}(\mathcal{U}_1) - \mathcal{F}(\mathcal{U}_2)\|_{X_{m-3/2}} \le C_m(B) \|\mathcal{U}_1 - \mathcal{U}_2\|_{X_m}.
\tag{7.2}
$$
Second, for any $r \in \mathbb{R}$, $\theta \in [0, 4)$, $T > 0$, and $g \in C([0, T]; X_r)$, the Bochner integral $\mathcal{J}(t) := \int_0^t S_\mu(t - \tau) g(\tau) \, d\tau$ lies in $C([0, T]; X_{r+\theta})$: by (7.1), $\int_0^t (1 + (\mu \tau)^{-\theta/4}) \, d\tau = t + (1 - \frac{\theta}{4})^{-1} \mu^{-\theta/4} t^{1 - \theta/4} < \infty$; right-continuity at $t_1$ follows from $\mathcal{J}(t_2) - \mathcal{J}(t_1) = \int_{t_1}^{t_2} S_\mu(t_2 - \tau) g(\tau) \, d\tau + (S_\mu(t_2 - t_1) - I)\mathcal{J}(t_1)$; and left-continuity at $t_2 > 0$ follows by fixing small $\delta \in (0, t_2)$ and writing, for $t_1 \in (t_2 - \delta, t_2)$,
$$
\mathcal{J}(t_2) - \mathcal{J}(t_1) = S_\mu(t_1 - t_2 + \delta)(S_\mu(t_2 - t_1) - I)\mathcal{J}(t_2 - \delta) + \int_{t_2 - \delta}^{t_2} S_\mu(t_2 - \tau) g(\tau) \, d\tau - \int_{t_2 - \delta}^{t_1} S_\mu(t_1 - \tau) g(\tau) \, d\tau,
$$
where the first term has $X_{r+\theta}$ norm $\le \|(S_\mu(t_2 - t_1) - I)\mathcal{J}(t_2 - \delta)\|_{X_{r+\theta}} \to 0$ as $t_1 \to t_2^-$ and the two tails vanish as $\delta \to 0^+$.

Given $\mathcal{U}_0 \in X_n$ with $\|\mathcal{U}_0\|_{X_n} \le B_0$ and $\|W_{0,\alpha}\|_{\mathcal{A}^0} \le r_0 < \frac{1}{4}$, set $\rho_0 := \min(1, \frac{1}{2}(\frac{1}{4} - r_0))$ and $\mathcal{B} := \{\mathcal{U} \in C([0, T_1]; X_n) : \sup_{[0, T_1]} \|\mathcal{U}(t) - S_\mu(t)\mathcal{U}_0\|_{X_n} \le \rho_0\}$. Every $\mathcal{U} \in \mathcal{B}$ satisfies $\|\mathcal{U}(t)\|_{X_n} \le B_0 + 1$ and $\|W_\alpha(t)\|_{\mathcal{A}^0} \le r_0 + \pi^{-1/2} \rho_0 < \frac{1}{4}$. Applying (7.1)–(7.2) with $m = n$ and $\theta = \frac{3}{2}$ (so $\theta/4 = \frac{3}{8} < 1$), for $T_1 = T_1(\mu, \beta, n, B_0, r_0) > 0$ small enough that $C_{3/2} C_n(B_0 + 1) (T_1 + \frac{8}{5}\mu^{-3/8} T_1^{5/8}) \le \min(\rho_0, \frac{1}{2})$, the Duhamel map is a $\frac{1}{2}$-contraction on $\mathcal{B}$. The same short-time contraction bound gives uniqueness among all mild solutions in $C([0, T]; X_n)$ with $\|W_\alpha\|_{\mathcal{A}^0} < \frac{1}{4}$ (by restarting at the supremum of agreement times), and because $T_1$ depends only on $(\mu, \beta, n, B_0, r_0)$, standard continuation gives the maximal time $T_\mu$ and part 1.

For part 2, suppose $\mathcal{U} \in C((0, T_\mu); X_m)$ for some integer $m \ge n$. For any $t_0 \in (0, T_\mu)$ and $t \in [t_0, T_\mu)$, the semigroup property gives $\mathcal{U}(t) = S_\mu(t - t_0)\mathcal{U}(t_0) + \int_{t_0}^t S_\mu(t - \tau) \mathcal{F}(\mathcal{U}(\tau)) \, d\tau$. By (7.2), $\mathcal{F}(\mathcal{U}) \in C([t_0, T_\mu); X_{m-3/2})$, so applying the Duhamel continuity property with $\theta = \frac{5}{2} < 4$ ($\theta/4 = \frac{5}{8} < 1$) shows the integral lies in $C([t_0, T_\mu); X_{m+1})$, while for any $t_1 \in (t_0, T_\mu)$, $S_\mu(t - t_0)\mathcal{U}(t_0) = S_\mu(t - t_1)[S_\mu(t_1 - t_0)\mathcal{U}(t_0)] \in C([t_1, T_\mu); X_{m+1})$. Since $t_0 > 0$ is arbitrary, $\mathcal{U} \in C((0, T_\mu); X_{m+1})$. Iterating eight times from $m = n$ yields $\mathcal{U} \in C((0, T_\mu); X_{n+8})$.

Consequently, $g := \mathcal{F}(\mathcal{U}) \in C((0, T_\mu); X_{n+13/2})$ and $\partial_\alpha^4 \mathcal{U} \in C((0, T_\mu); X_{n+4})$. For any $0 < t_0 \le \tau \le t < T_\mu$, using $e^{-\mu (t - \tau)\xi^4} - 1 = -\int_\tau^t \mu \xi^4 e^{-\mu(\sigma - \tau)\xi^4} \, d\sigma$ and noting $\|\partial_\alpha^4 S_\mu(\sigma - \tau) g(\tau)\|_{X_{n+4}} \le C_{3/2}(1 + (\mu(\sigma - \tau))^{-3/8}) \|g(\tau)\|_{X_{n+13/2}}$ is integrable over $t_0 \le \tau < \sigma \le t$, Fubini's theorem (together with $S_\mu(t - t_0)\mathcal{U}(t_0) - \mathcal{U}(t_0) = -\int_{t_0}^t \mu \partial_\alpha^4 S_\mu(\sigma - t_0)\mathcal{U}(t_0) \, d\sigma$ in $X_{n+4}$) yields
$$
\mathcal{U}(t) - \mathcal{U}(t_0) = \int_{t_0}^t \big(-\mu \partial_\alpha^4 \mathcal{U}(\sigma) + \mathcal{F}(\mathcal{U}(\sigma))\big) \, d\sigma \qquad \text{in } X_{n+4}.
$$
Since the integrand is continuous in $X_{n+4}$, $\mathcal{U} \in C^1((0, T_\mu); X_{n+4})$ and solves (5.1) on $(0, T_\mu)$. Finally, since $-\mu \partial_\alpha^4 \mathcal{U} + \mathcal{F}(\mathcal{U}) \in C([0, T_\mu); X_{n-4})$, passing to the limit $t_0 \to 0^+$ in $X_{n-4}$ gives the same integral identity on $[0, T_\mu)$, so $\mathcal{U} \in C^1([0, T_\mu); X_{n-4})$. $\square$

### 7.2. Initial data, bootstrap on $[0, T_0 \varepsilon^{-2}]$, and vanishing-viscosity limit

We now prove Theorems 1.1 and 1.2 simultaneously in the nondimensionalized setting of Section 1.3 (assuming (1.14) whenever $\beta \ge 2$). Let $T_\varepsilon := T_0 \varepsilon^{-2}$, and let $\varepsilon_2, c_*, C_*$ be given by Proposition 6.4 (depending only on $\beta, n, T_0, C_0$).

*Well-prepared initial data.* Set $\Phi_0^\varepsilon(\alpha) := \alpha + \operatorname{Re} W^\varepsilon(0, \alpha)$, $\eta_0^\varepsilon := (\operatorname{Im} W^\varepsilon(0)) \circ (\Phi_0^\varepsilon)^{-1}$, and $\psi_0^\varepsilon := (\operatorname{Re} Q^\varepsilon(0)) \circ (\Phi_0^\varepsilon)^{-1}$. By Proposition 4.1, $(\eta_0^\varepsilon, \psi_0^\varepsilon)$ depends only on $A(\cdot, 0)$, $\varepsilon$, and $\beta$, and since $W^\varepsilon(0), Q^\varepsilon(0) \in H^\infty_-$ with $\|\operatorname{Re} W^\varepsilon_\alpha(0)\|_{L^\infty} \le \frac{1}{8} \le \frac{1}{4}$, Lemma 2.3(1),(2),(4) gives $(\eta_0^\varepsilon, \psi_0^\varepsilon) \in H^\infty(\mathbb{R}; \mathbb{R})^2$. Writing $(\Phi_0^\varepsilon)^{-1} = \mathrm{id} + \tilde h_0^\varepsilon$, for $\varepsilon$ small we have $\|\tilde h_0^\varepsilon\|_{W^{n,\infty}} \le C \|W^\varepsilon(0)\|_{W^{n,\infty}} \le C \varepsilon \le \frac{1}{3}$ (Lemma 2.3(2) at $k = n + 1$), so Lemma 2.3(4) at $k = n + 1 = s + 2$ gives
$$
\|\eta_0^\varepsilon - \operatorname{Im} W^\varepsilon(0)\|_{H^n} + \|\psi_0^\varepsilon - \operatorname{Re} Q^\varepsilon(0)\|_{H^n} \le C \big(\|W^\varepsilon(0)\|_{H^{n+1}} + \|Q^\varepsilon(0)\|_{H^{n+1}}\big) \|\tilde h_0^\varepsilon\|_{W^{n,\infty}} \le C \varepsilon^{3/2},
$$
and $\|\eta_0^\varepsilon - \operatorname{Im} W^\varepsilon(0)\|_{W^{n-1,\infty}} + \|\psi_0^\varepsilon - \operatorname{Re} Q^\varepsilon(0)\|_{W^{n-1,\infty}} \le C \varepsilon^2$. Combining with Proposition 4.1(4) proves (1.10). Moreover, $\|\eta_0^\varepsilon\|_{H^{n+1}} + \|\psi_0^\varepsilon\|_{H^{n+1}} \le C \varepsilon^{1/2}$.

Now let $(\eta_0, \psi_0) \in H^n(\mathbb{R}; \mathbb{R})^2$ satisfy (1.11). Shrinking $\varepsilon_0 \in (0, \varepsilon_2)$ (now allowed to depend on $C_1$ as well) so that $\|\eta_0^\varepsilon\|_{H^{n+1}} \le \frac{1}{2}\delta_n$, $\|\eta_0\|_{H^n} \le \delta_n$, and $\|\operatorname{Im} W^\varepsilon(0)\|_{H^n} \le 1$, Lemma 2.4(2) applies at $m = n$. Because $y^\varepsilon := \operatorname{Im} W^\varepsilon(0)$ satisfies $H y^\varepsilon = \operatorname{Re} W^\varepsilon(0)$ and $y^\varepsilon = \eta_0^\varepsilon \circ (\mathrm{id} + H y^\varepsilon)$, uniqueness in Lemma 2.4(2) identifies the backward image of $(\eta_0^\varepsilon, \psi_0^\varepsilon)$ with $(W^\varepsilon(0), Q^\varepsilon(0))$. Thus the backward image $(W_0, Q_0) \in H^n_- \times H^n_- \subset X_n$ of $(\eta_0, \psi_0)$ satisfies, by (2.16) and (1.11),
$$
\|W_0 - W^\varepsilon(0)\|_{H^n} + \|Q_0 - Q^\varepsilon(0)\|_{H^n} \le C_{\mathrm{init}} \varepsilon^{5/2}
\tag{7.3}
$$
for a constant $C_{\mathrm{init}} = C_{\mathrm{init}}(\beta, n, T_0, C_0, C_1) > 0$. In particular, $\|(W_0 - W^\varepsilon(0), Q_0 - Q^\varepsilon(0))\|_{\mathcal{H}^n} \le 3 C_{\mathrm{init}} \varepsilon^{5/2}$.

*Uniform bootstrap for $\mu \in (0, \varepsilon^{10}]$.* Define (note $c_*, C_*$ are independent of $M$ and $C_1$)
$$
M := 2 c_*^{-1/2} e^{\frac{1}{2} C_* T_0} \left(\sqrt{9 C_* C_{\mathrm{init}}^2 + 1} + \frac{1}{2} C_* T_0\right),
$$
and shrink $\varepsilon_0 \in (0, \varepsilon_2)$ so that $M \varepsilon_0^{1/2} \le 1$. Note that $3 C_{\mathrm{init}} \le c_*^{-1/2} \sqrt{9 C_* C_{\mathrm{init}}^2} < \frac{1}{2} M$ (since $c_* \le C_*$). For any $\varepsilon \in (0, \varepsilon_0)$ and $\mu \in (0, \varepsilon^{10}]$, note $\|W_{0,\alpha}\|_{\mathcal{A}^0} \le \frac{1}{8} + \pi^{-1/2} \varepsilon^2 \le \frac{3}{16} < \frac{1}{4}$, let $\mathcal{U}^\mu = (W^\mu, Q^\mu)$ be the maximal solution of Lemma 7.1 with initial datum $(W_0, Q_0)$, set $(w^\mu, q^\mu) := (W^\mu - W^\varepsilon, Q^\mu - Q^\varepsilon)$, $E_0^\mu(t) := \|(w^\mu(t), q^\mu(t))\|_{\mathcal{H}^n}$, and define
$$
T_* := \sup \big\{ T \in [0, \min(T_\mu, T_\varepsilon)] : T < T_\mu \text{ and } E_0^\mu(t) \le M \varepsilon^{5/2} \text{ for all } t \in [0, T] \big\}.
$$
By continuity of $E_0^\mu$ and $E_0^\mu(0) < \frac{1}{2} M \varepsilon^{5/2}$, we have $T_* > 0$. For every $t \in [0, T_*)$, $E_0^\mu(t) \le M \varepsilon^{5/2} \le \varepsilon^2$ (as $M \varepsilon^{1/2} \le 1$) and $\|W^\mu_\alpha(t)\|_{\mathcal{A}^0} \le \frac{1}{8} + \pi^{-1/2} \varepsilon^2 \le \frac{3}{16} < \frac{1}{4}$. By Proposition 6.4, the energy $E^\mu(t)$ is continuous on $[0, T_*)$, $C^1$ on $(0, T_*)$, and satisfies (6.23). Setting $\mathcal{Y}(t) := \sqrt{E^\mu(t) + \varepsilon^{10}}$, we obtain on $(0, T_*)$
$$
\mathcal{Y}'(t) = \frac{(E^\mu)'(t)}{2 \mathcal{Y}(t)} \le \frac{1}{2} C_* \varepsilon^2 \mathcal{Y}(t) + \frac{1}{2} C_* \varepsilon^{9/2}.
$$
Multiplying by $e^{-\frac{1}{2} C_* \varepsilon^2 t}$, integrating over $[t_0, t] \subset (0, T_*)$, and letting $t_0 \to 0^+$ (using continuity of $E^\mu$ at $0$ and $E^\mu(0) \le 9 C_* C_{\mathrm{init}}^2 \varepsilon^5$) yields
$$
\mathcal{Y}(t) \le e^{\frac{1}{2} C_* \varepsilon^2 t} \left(\mathcal{Y}(0) + \frac{1}{2} C_* \varepsilon^{9/2} t\right) \le \frac{1}{2} c_*^{1/2} M \varepsilon^{5/2},
$$
and hence $E_0^\mu(t) \le c_*^{-1/2} \mathcal{Y}(t) \le \frac{1}{2} M \varepsilon^{5/2}$ for all $t \in [0, T_*)$.

To control the low-frequency $L^2$ norm of $q^\mu$, subtract the $Q^\varepsilon$-equation from the second equation of (5.1):
$$
q^\mu_t = i w^\mu - i \beta w^\mu_{\alpha\alpha} - \Delta(F Q_\alpha) - P\big[\Delta(|Q_\alpha|^2 / J)\big] - i \beta \Delta\big(\mathcal{K}(W_\alpha) - W_{\alpha\alpha}\big) - \mu \partial_\alpha^4 Q^\mu - k^\varepsilon.
$$
Since $q^\mu \in C^1([0, T_\mu); L^2)$ (as $n - \frac{9}{2} \ge \frac{9}{2} > 0$), Lemma 2.1(1),(2),(7), Proposition 4.1(2),(6), and $\mu \le \varepsilon^{10}$ give $\|q^\mu_t(t)\|_{L^2} \le C E_0^\mu(t) + C \mu (\varepsilon^{1/2} + E_0^\mu(t)) + C \varepsilon^{9/2} \le C M \varepsilon^{5/2}$ on $[0, T_*)$ (using $\|\partial_\alpha^4 Q^\mu\|_{L^2} \le \|Q^\varepsilon\|_{H^4} + \|q^\mu_\alpha\|_{H^3}$ and $M \ge 2 c_*^{-1/2}$). Integrating from $0$ to $t \le T_\varepsilon$ gives
$$
\|q^\mu(t)\|_{L^2} \le C_{\mathrm{init}} \varepsilon^{5/2} + C M T_0 \varepsilon^{1/2} \le C_q \varepsilon^{1/2} \qquad \forall\, t \in [0, T_*),
\tag{7.4}
$$
for $C_q = C_q(\beta, n, T_0, C_0, C_1)$. Hence $\|\mathcal{U}^\mu(t)\|_{X_n} \le C(\|W^\varepsilon\|_{H^n} + \|Q^\varepsilon\|_{H^n} + E_0^\mu(t) + \|q^\mu(t)\|_{L^2}) \le C' \varepsilon^{1/2}$ and $\|W^\mu_\alpha(t)\|_{\mathcal{A}^0} \le \frac{3}{16}$ uniformly on $[0, T_*)$. By Lemma 7.1(1), we cannot have $T_* = T_\mu$; thus $T_* < T_\mu$. By continuity, $E_0^\mu(T_*) \le \frac{1}{2} M \varepsilon^{5/2} < M \varepsilon^{5/2}$, so we cannot have $T_* < T_\varepsilon$ either. Therefore $T_\mu > T_\varepsilon$, and on the entire interval $[0, T_\varepsilon]$ we have
$$
E_0^\mu(t) \le \frac{1}{2} M \varepsilon^{5/2}, \qquad \|q^\mu(t)\|_{L^2} \le C_q \varepsilon^{1/2}, \qquad \|\mathcal{U}^\mu(t)\|_{X_n} \le C' \varepsilon^{1/2}, \qquad \|W^\mu_\alpha(t)\|_{\mathcal{A}^0} \le \frac{3}{16},
\tag{7.5}
$$
together with $\|\partial_t \mathcal{U}^\mu(t)\|_{X_{n-4}} \le \mu \|\mathcal{U}^\mu(t)\|_{X_n} + \|\mathcal{F}(\mathcal{U}^\mu(t))\|_{X_{n-3/2}} \le C''$ uniformly in $\mu \in (0, \varepsilon^{10}]$.

*Vanishing-viscosity limit.* Fix $\varepsilon \in (0, \varepsilon_0)$ and set $\mu_j := \varepsilon^{10} / j \to 0^+$. Since $n - \frac{9}{2} \ge \frac{9}{2} > 4$, Lemma 2.1(1) shows that $\partial_\alpha^l W^{\mu_j}$ and $\partial_\alpha^l Q^{\mu_j}$ ($0 \le l \le 3$) are uniformly bounded and equicontinuous on $[0, T_\varepsilon] \times [-L_0, L_0]$ for every integer $L_0 \ge 1$ (their $\partial_\alpha$-derivatives lie in $H^{n - 9/2} \hookrightarrow L^\infty$ and their $\partial_t$-derivatives lie in $H^{n - 15/2} \hookrightarrow L^\infty$). By Arzelà–Ascoli and a diagonal extraction, passing to a subsequence (still indexed by $\mu_j$), there exists $\mathcal{U} = (W, Q)$ such that $\partial_\alpha^l W^{\mu_j} \to \partial_\alpha^l W$ and $\partial_\alpha^l Q^{\mu_j} \to \partial_\alpha^l Q$ uniformly on $[0, T_\varepsilon] \times [-L_0, L_0]$ for all $0 \le l \le 3$ and $L_0 \ge 1$.

For each fixed $t \in [0, T_\varepsilon]$, $\mathcal{U}^{\mu_j}(t)$ is bounded in the Hilbert space $X_n$ and every weakly convergent subsequence in $X_n$ must coincide with $\mathcal{U}(t)$ (by local uniform convergence); thus $\mathcal{U}(t) \in X_n$ and $\mathcal{U}^{\mu_j}(t) \rightharpoonup \mathcal{U}(t)$ weakly in $X_n$. Setting $(w, q) := (W - W^\varepsilon, Q - Q^\varepsilon)$, weak lower semicontinuity of the norms $H^n$, $\dot H^{1/2}$, $H^{n-3/2}$, $L^2$, and $X_{n-4}$ (applied to $(w^{\mu_j}, q^{\mu_j})$ and $\mathcal{U}^{\mu_j}(t) - \mathcal{U}^{\mu_j}(t')$) gives, for all $t, t' \in [0, T_\varepsilon]$,
$$
\|(w(t), q(t))\|_{\mathcal{H}^n} \le M \varepsilon^{5/2}, \qquad \|q(t)\|_{L^2} \le C_q \varepsilon^{1/2}, \qquad \|\mathcal{U}(t)\|_{X_n} \le C' \varepsilon^{1/2},
\tag{7.6}
$$
$\|W_\alpha(t)\|_{\mathcal{A}^0} \le \frac{1}{8} + \pi^{-1/2} \|w(t)\|_{H^2} \le \frac{3}{16}$, $\mathcal{U}(0) = (W_0, Q_0)$, and $\|\mathcal{U}(t) - \mathcal{U}(t')\|_{X_{n-4}} \le C'' |t - t'|$. By Hölder's inequality in Fourier space (since $s = n - 1$),
$$
\|W(t) - W(t')\|_{H^s} \le \|W(t) - W(t')\|_{H^{n-4}}^{1/4} \|W(t) - W(t')\|_{H^n}^{3/4} \le C |t - t'|^{1/4},
$$
$$
\|Q(t) - Q(t')\|_{H^s} \le \|Q(t) - Q(t')\|_{H^{n-9/2}}^{1/8} \|Q(t) - Q(t')\|_{H^{n-1/2}}^{7/8} \le C |t - t'|^{1/8},
$$
so $(W, Q) \in C([0, T_\varepsilon]; H^s_- \times H^s_-)$ (and $W \in L^\infty([0, T_\varepsilon]; H^{s+1}_-)$, with strong measurability following from weak continuity and separability of $H^{s+1}_-$).

To pass to the limit in (5.1), fix $\tau \in [0, T_\varepsilon]$ and put $h_j := (Q^{\mu_j}_\alpha - \bar Q^{\mu_j}_\alpha)/J^{\mu_j}$ and $h := (Q_\alpha - \bar Q_\alpha)/J$ at time $\tau$. Since $h_j$ is uniformly bounded in $H^1(\mathbb{R})$ and converges locally uniformly to $h$, we have $h_j \rightharpoonup h$ weakly in $H^1(\mathbb{R})$. Boundedness of $P$ on $H^1(\mathbb{R})$ implies $F^{\mu_j}(\tau) = P h_j \rightharpoonup P h = F(\tau)$ weakly in $H^1(\mathbb{R})$, and since $H^1(-L_0, L_0)$ embeds compactly into $C([-L_0, L_0])$ (by Arzelà–Ascoli, as $|f(\alpha_1) - f(\alpha_2)| \le |\alpha_1 - \alpha_2|^{1/2} \|f'\|_{L^2}$), $F^{\mu_j}(\tau) \to F(\tau)$ uniformly on every $[-L_0, L_0]$. The exact same argument applies to $P[|Q^{\mu_j}_\alpha|^2 / J^{\mu_j}]$ and $\mathcal{K}(W^{\mu_j}_\alpha)$, so $\mathcal{F}(\mathcal{U}^{\mu_j}(\tau)) \to \mathcal{F}(\mathcal{U}(\tau))$ uniformly on every $[-L_0, L_0]$. Testing $\mathcal{U}^{\mu_j}(t) - \mathcal{U}_0 = \int_0^t (-\mu_j \partial_\alpha^4 \mathcal{U}^{\mu_j}(\tau) + \mathcal{F}(\mathcal{U}^{\mu_j}(\tau))) \, d\tau$ against any $\varphi \in C_c^\infty(\mathbb{R})$ and applying dominated convergence (since $\mu_j \|\partial_\alpha^4 \mathcal{U}^{\mu_j}\|_{L^2} \le C \mu_j \to 0$ and $\|\mathcal{F}(\mathcal{U}^{\mu_j})\|_{L^2} \le C$) gives $\mathcal{U}(t) - \mathcal{U}_0 = \int_0^t \mathcal{F}(\mathcal{U}(\tau)) \, d\tau$ for all $t \in [0, T_\varepsilon]$. Since $(W, Q) \in C([0, T_\varepsilon]; H^s_- \times H^s_-) \subset C([0, T_\varepsilon]; X_s)$, (7.2) gives $\mathcal{F}(\mathcal{U}) \in C([0, T_\varepsilon]; H^{s-2}_- \times H^{s-2}_-)$, so $(W, Q) \in C^1([0, T_\varepsilon]; H^{s-2}_- \times H^{s-2}_-)$ and solves (2.13) on $[0, T_\varepsilon]$.

### 7.3. Eulerian reconstruction and error bounds

Shrink $\varepsilon_0$ so that $C' \varepsilon_0^{1/2} \le 1$, hence $\sup_{t \in [0, T_\varepsilon]} \|W(t)\|_{H^{s+1}} \le 1$. Applying Lemma 2.4(1) at $k = s \ge 8$ to $(W, Q)$ yields a solution $(\eta, \psi) \in C([0, T_\varepsilon]; H^s(\mathbb{R}; \mathbb{R})^2) \cap C^1([0, T_\varepsilon]; H^{s-2}(\mathbb{R}; \mathbb{R})^2)$ of (1.2) with $(\eta, \psi)|_{t=0} = (\eta_0, \psi_0)$, generating via $\phi$ a classical solution $(\eta, V, p)$ of (1.1).

Fix $t \in [0, T_\varepsilon]$ and write $\Phi_t = \mathrm{id} + h$ with $h := \operatorname{Re} W(t)$ and $\Phi_t^{-1} = \mathrm{id} + \tilde h$. By Proposition 4.1(2), (7.6), and Lemma 2.1(1), $\|h\|_{H^{s+1}} \le C \varepsilon^{1/2} \le 1$ and $\|h\|_{W^{s,\infty}} \le \|W^\varepsilon\|_{W^{s,\infty}} + (s + 1)\pi^{-1/2}\|w\|_{H^{s+1}} \le C \varepsilon$. By Lemma 2.3(2) at $k = s + 1 = n$, $\|\tilde h\|_{H^{s+1}} \le C \varepsilon^{1/2}$ and $\|\tilde h\|_{W^{s,\infty}} \le C \varepsilon \le \frac{1}{3}$ (shrinking $\varepsilon_0$ if needed). Note also that for any $r \in \{0, \dots, s\}$ and $f \in W^{r,\infty}(\mathbb{R})$, Faà di Bruno gives $\|f \circ \Phi_t^{-1}\|_{W^{r,\infty}} \le C_r \|f\|_{W^{r,\infty}}$. (Here and below, $C$ may depend on $\beta, s, T_0, C_0, C_1$.)

- *Surface elevation $\eta$:* Write $\eta - \operatorname{Im} W^\varepsilon = ((\operatorname{Im} W^\varepsilon) \circ \Phi_t^{-1} - \operatorname{Im} W^\varepsilon) + (\operatorname{Im} w) \circ \Phi_t^{-1}$. By Lemma 2.3(1),(4) at $k = s + 1$, Proposition 4.1(2), and (7.6),
  $$
  \|\eta - \operatorname{Im} W^\varepsilon\|_{H^s} \le C \|W^\varepsilon\|_{H^{s+1}} \|\tilde h\|_{W^{s,\infty}} + C \|w\|_{H^s} \le C \varepsilon^{3/2} + C \varepsilon^{5/2} \le C \varepsilon^{3/2},
  $$
  $$
  \|\eta - \operatorname{Im} W^\varepsilon\|_{W^{s-1,\infty}} \le C \|W^\varepsilon\|_{W^{s,\infty}} \|\tilde h\|_{W^{s-1,\infty}} + C \|w\|_{W^{s-1,\infty}} \le C \varepsilon^2 + C \varepsilon^{5/2} \le C \varepsilon^2.
  $$
  Combining with Proposition 4.1(4) yields the $\eta$-bounds in (1.12) and (1.13).

- *Velocity potential $\psi$:* Since $\partial_x \psi = (\operatorname{Re} Q_\alpha / \Phi_t') \circ \Phi_t^{-1}$ and $\|\operatorname{Re} W_\alpha\|_{\mathcal{A}^{s-1}} \le \|W^\varepsilon_\alpha\|_{\mathcal{A}^{s-1}} + \pi^{-1/2}\|w\|_{H^{s+1}} \le C \varepsilon \le \frac{1}{4}$ (for $\varepsilon_0$ small), Lemma 2.1(7) gives $\|(\Phi_t')^{-1} - 1\|_{\mathcal{A}^{s-1}} \le C \varepsilon$. Writing
  $$
  \partial_x \psi - \operatorname{Re} Q^\varepsilon_\alpha = \big(\operatorname{Re} Q^\varepsilon_\alpha ((\Phi_t')^{-1} - 1)\big) \circ \Phi_t^{-1} + \big((\operatorname{Re} Q^\varepsilon_\alpha) \circ \Phi_t^{-1} - \operatorname{Re} Q^\varepsilon_\alpha\big) + \big(\operatorname{Re} q_\alpha / \Phi_t'\big) \circ \Phi_t^{-1},
  $$
  Lemma 2.1(2) and Lemma 2.3(1),(4) (at $k = s$) give $\|\partial_x \psi - \operatorname{Re} Q^\varepsilon_\alpha\|_{H^{s-1}} \le C \varepsilon \|Q^\varepsilon_\alpha\|_{H^{s-1}} + C \|Q^\varepsilon_\alpha\|_{H^s} \|\tilde h\|_{W^{s-1,\infty}} + C \|q_\alpha\|_{H^{s-1}} \le C \varepsilon^{3/2}$. Together with Proposition 4.1(4), this yields the $\partial_x \psi$-bound in (1.12).

  For $\|\psi - \psi_{\mathrm{NLS}}\|_{W^{s-1,\infty}}$, split the Fourier integral of $q$ at $|\xi| = \varepsilon^4$ and $|\xi| = 1$ (with $\varepsilon \in (0, \frac{1}{8})$) and apply Cauchy–Schwarz with (7.6):
  $$
  \begin{aligned}
  \|q\|_{L^\infty} \le \|q\|_{\mathcal{A}^0}
  &= \left(\int_{|\xi| \le \varepsilon^4} + \int_{\varepsilon^4 < |\xi| \le 1} + \int_{|\xi| > 1}\right) |\hat q(\xi)| \, \frac{d\xi}{2\pi} \\
  &\le \varepsilon^2 \|q\|_{L^2} + \big(4 \log(1/\varepsilon)\big)^{1/2} \|q\|_{\dot H^{1/2}} + \|q_\alpha\|_{L^2} \\
  &\le C \varepsilon^{5/2} \big(1 + (\log(1/\varepsilon))^{1/2}\big) \le C \varepsilon^2,
  \end{aligned}
  $$
  since $\sup_{\varepsilon \in (0, 1/8)} \varepsilon^{1/2} (\log(1/\varepsilon))^{1/2} < \infty$. For $1 \le j \le s - 1$, $\|q^{(j)}\|_{L^\infty} \le \pi^{-1/2} \|q_\alpha\|_{H^{s-1}} \le C \varepsilon^{5/2}$ (as $s - 1 < n - \frac{3}{2}$), so $\|q\|_{W^{s-1,\infty}} \le C \varepsilon^2$. Thus, by Lemma 2.3(4) at $k = s + 1$ and Proposition 4.1(4),
  $$
  \|\psi - \psi_{\mathrm{NLS}}\|_{W^{s-1,\infty}} \le C \|Q^\varepsilon\|_{W^{s,\infty}} \|\tilde h\|_{W^{s-1,\infty}} + C \|q\|_{W^{s-1,\infty}} + \|\operatorname{Re} Q^\varepsilon - \psi_{\mathrm{NLS}}\|_{W^{s-1,\infty}} \le C \varepsilon^2,
  $$
  and likewise $\|\psi - \psi_{\mathrm{NLS}}\|_{L^2} \le C \varepsilon^{3/2} + C \|q\|_{L^2} \le C \varepsilon^{1/2}$.

- *Boundary velocity $V|_{\Gamma_t}$:* By (2.15), $(V_1 + i V_2)|_{\Gamma_t} = \bar R \circ \Phi_t^{-1}$ with $R = R^\varepsilon + \mathbf{r}$, while (1.7) gives $V_{\mathrm{NLS},1} + i V_{\mathrm{NLS},2} = 2 \varepsilon \omega_0 A e^{i\theta} = \overline{-i \omega_0 \varepsilon B_1 e^{-i\theta}}$. By (6.1) and (7.6), $\|\mathbf{r}\|_{H^{s-1}} \le \|\mathbf{r}\|_{H^{n-3/2}} \le C \varepsilon^{5/2}$ and $\|\mathbf{r}\|_{W^{s-2,\infty}} \le C \|\mathbf{r}\|_{H^{s-1}} \le C \varepsilon^{5/2}$. Since $R^\varepsilon = Q^\varepsilon_\alpha (1 + \varphi_{-1}(W^\varepsilon_\alpha))$ and $R^\varepsilon - (-i \omega_0 \varepsilon B_1 e^{-i\theta}) = Q^\varepsilon_\alpha \varphi_{-1}(W^\varepsilon_\alpha) + (Q^\varepsilon_\alpha - Q_{1,\alpha}) + (Q_{1,\alpha} - \omega_0 W_{1,\alpha}) + \varepsilon^2 \omega_0 \tilde B_{1,X} e^{-i\theta} + i \omega_0 \varepsilon (B_1 - \tilde B_1) e^{-i\theta}$, Proposition 4.1(2),(3) (and Step 4 of its proof) bound $\|R^\varepsilon + i \omega_0 \varepsilon B_1 e^{-i\theta}\|_{H^{s-1}} \le C \varepsilon^{3/2}$ and $\|R^\varepsilon + i \omega_0 \varepsilon B_1 e^{-i\theta}\|_{W^{s-2,\infty}} \le C \varepsilon^2$. Writing $\bar R \circ \Phi_t^{-1} - \bar R^\varepsilon = (\bar R^\varepsilon \circ \Phi_t^{-1} - \bar R^\varepsilon) + \bar{\mathbf{r}} \circ \Phi_t^{-1}$ and applying Lemma 2.3(1),(4) at $k = s$ yields the $V|_{\Gamma_t}$-bounds in (1.12) and (1.13).

### 7.4. Uniqueness

Let $\delta_s, C_s$ be the constants of Lemma 2.4(2) at $m = s \ge 8$, and set $\delta_{\mathrm{u}} := \min(\delta_s, (8 C_s)^{-1})$. By Lemma 2.3(1),(2) and (7.6), $\sup_{t \in [0, T_\varepsilon]} \|\eta(t)\|_{H^s} \le C \varepsilon^{1/2}$; shrink $\varepsilon_0$ so that $\sup_{t \in [0, T_\varepsilon]} \|\eta(t)\|_{H^s} \le \frac{1}{2} \delta_{\mathrm{u}}$, $\sup_{t \in [0, T_\varepsilon]} \|W(t)\|_{H^s} \le \frac{1}{8}$, and $C(4, \beta) \sup_{t \in [0, T_\varepsilon]} \|U(t)\|_{\mathcal{A}^1} \le \frac{1}{2} c_4^{(0)}$ (where $C(4, \beta)$ is from (6.11) and $c_4^{(0)} = c_4^{(0)}(\beta) > 0$ is fixed below; note $\|U(t)\|_{\mathcal{A}^1} \le C \varepsilon$).

Let $(\tilde\eta, \tilde\psi) \in C([0, T_\varepsilon]; H^s(\mathbb{R}; \mathbb{R})^2)$ be any solution of (1.2) (in $\mathcal{D}'((0, T_\varepsilon); H^{s-2})$) with $(\tilde\eta, \tilde\psi)|_{t=0} = (\eta_0, \psi_0)$, and set
$$
t_* := \sup \big\{ t \in [0, T_\varepsilon] : (\tilde\eta, \tilde\psi) = (\eta, \psi) \text{ on } [0, t] \big\}.
$$
Suppose for contradiction that $t_* < T_\varepsilon$. By continuity, $(\tilde\eta(t_*), \tilde\psi(t_*)) = (\eta(t_*), \psi(t_*))$, so $\|\tilde\eta(t_*)\|_{H^s} \le \frac{1}{2}\delta_{\mathrm{u}}$, and there exists $\tau \in (0, T_\varepsilon - t_*]$ such that $\sup_{t \in [t_*, t_* + \tau]} \|\tilde\eta(t)\|_{H^s} \le \delta_{\mathrm{u}}$. Applying Lemma 2.4(3) on $I_* := [t_*, t_* + \tau]$ gives $(\tilde W, \tilde Q) \in L^\infty(I_*; H^s_- \times H^s_-) \cap C(I_*; H^{s-1}_- \times H^{s-1}_-) \cap C^1(I_*; H^{s-2}_- \times H^{s-2}_-)$ solving (2.13), with $\|\tilde W(t)\|_{H^s} \le C_s \delta_{\mathrm{u}} \le \frac{1}{8}$ and $(\tilde W(t_*), \tilde Q(t_*)) = (W(t_*), Q(t_*))$ (by uniqueness in Lemma 2.4(2)).

Set $(U_1, R_1) := (U, R)$ (from $(W, Q)$), $(U_2, R_2) := (\tilde W_\alpha, \tilde Q_\alpha / (1 + \tilde W_\alpha))$, $\mathbf{w} := U_1 - U_2$, and $\mathbf{r} := R_1 - R_2$. Because $s \ge 8$, both $(U_1, R_1)$ and $(U_2, R_2)$ belong to $L^\infty(I_*; H^7_- \times H^7_-) \cap C(I_*; H^6_- \times H^6_-) \cap C^1(I_*; H^5_- \times H^5_-)$ and solve $U_{j,t} = \mathcal{N}_1(U_j, R_j)$, $R_{j,t} = \mathcal{N}_2(U_j, R_j)$ on $I_*$ by Lemma 2.5(2). Moreover, $\|U_1\|_{\mathcal{A}^6} \le \pi^{-1/2}\|W\|_{H^8} \le \frac{1}{8}$ and $\|U_2\|_{\mathcal{A}^6} \le \pi^{-1/2}\|\tilde W\|_{H^8} \le \frac{1}{8}$, so $\|U_2\|_{\mathcal{A}^6} + \|\mathbf{w}\|_{\mathcal{A}^0} \le \frac{3}{8} \le \frac{1}{2}$, and $M_0 := \sup_{I_*} (\|U_2\|_{\mathcal{A}^6} + \|R_2\|_{\mathcal{A}^6} + \|\mathbf{w}\|_{\mathcal{A}^4} + \|\mathbf{r}\|_{\mathcal{A}^4}) < \infty$.

Define $\mathcal{D}_4(t) := E_1^{(4)}(t) + \|\mathbf{w}\|_{L^2}^2 + \|\mathbf{r}\|_{L^2}^2 + \|W - \tilde W\|_{L^2}^2 + \|Q - \tilde Q\|_{L^2}^2$ on $I_*$. Since $\beta \|\mathbf{w}'''\|_{L^2}^2 + \|\mathbf{w}\|_{L^2}^2 + \|\mathbf{r}''\|_{\dot H^{1/2}}^2 + \|\mathbf{r}\|_{L^2}^2 \ge c_4^{(0)} \mathcal{E}_4^2$ for a constant $c_4^{(0)}(\beta) > 0$, (6.11) and our choice of $\varepsilon_0$ imply
$$
\mathcal{D}_4(t) \ge \frac{1}{2} c_4^{(0)} \mathcal{E}_4(t)^2 + \|W(t) - \tilde W(t)\|_{L^2}^2 + \|Q(t) - \tilde Q(t)\|_{L^2}^2.
$$
By Lemma 6.2(1) at $m = 4$, $\frac{d}{dt} E_1^{(4)} \le C(\beta, M_0) \mathcal{E}_4^2$. Directly from (2.22) and (2.13) (using $Q_\alpha - \tilde Q_\alpha = Z \mathbf{r} + R_2 \mathbf{w}$ and Lemma 2.1(1),(2),(7)), $\|\mathbf{w}_t\|_{L^2} + \|\mathbf{r}_t\|_{L^2} \le C(\beta, M_0) \mathcal{E}_4$ and $\|W_t - \tilde W_t\|_{L^2} + \|Q_t - \tilde Q_t\|_{L^2} \le C(\beta, M_0)(\mathcal{E}_4 + \|W - \tilde W\|_{L^2})$. Hence $\mathcal{D}_4 \in C^1(I_*)$ satisfies $\mathcal{D}_4'(t) \le C'(\beta, M_0) \mathcal{D}_4(t)$ and $\mathcal{D}_4(t_*) = 0$. Grönwall's inequality gives $\mathcal{D}_4 \equiv 0$ on $I_*$, so $(W, Q) = (\tilde W, \tilde Q)$ and hence $(\eta, \psi) = (\tilde\eta, \tilde\psi)$ on $I_*$, contradicting the definition of $t_*$. Thus $t_* = T_\varepsilon$. Rescaling back to dimensional variables via Section 1.3 completes the proofs of Theorems 1.1 and 1.2. $\square$

### 7.5. Proof of Lemma 1.4

In nondimensionalized variables, $A \in C([0, T_0]; H^4(\mathbb{R}; \mathbb{C}))$ solves $A_T = \frac{i}{2}\omega_2 A_{XX} + i \nu |A|^2 A$, so $A \in C^1([0, T_0]; H^2(\mathbb{R}; \mathbb{C}))$ and $B_A := \sup_{T \in [0, T_0]} \|A(\cdot, T)\|_{H^4} < \infty$. For $R \ge 1$, define the smooth bounded weight $\chi_R(X) := \frac{1 + X^2}{1 + X^2 / R^2} \in [1, R^2]$. Setting $u := X^2 \ge 0$ and $t := R^{-2} \in (0, 1]$, we have $\chi_R'(X) = \frac{2 X (1 - t)}{(1 + t u)^2}$ and
$$
4 \chi_R(X) - \big(\chi_R'(X)\big)^2 = \frac{4}{(1 + t u)^4}\Big[1 + u t(2 - t) + (1 + u)(3 t u + 3 t^2 u^2 + t^3 u^3)\Big] > 0,
$$
so $|\chi_R'(X)| \le 2 \chi_R(X)^{1/2}$ for all $X \in \mathbb{R}$ and $R \ge 1$.

Set $F_R(T) := \|\chi_R A\|_{L^2}^2 + \|\chi_R A_X\|_{L^2}^2 + \|\chi_R^{1/2} A_{XX}\|_{L^2}^2$. Since $(1 + X^2) A(0) \in H^2$ and $|2X| \le 1 + X^2$, writing $(1 + X^2) A_X = \partial_X((1 + X^2) A) - 2 X A$ and $(1 + X^2) A_{XX} = \partial_X^2((1 + X^2) A) - 4 X A_X - 2 A$ shows $F_R(0) \le \|(1 + X^2) A(0)\|_{L^2}^2 + \|(1 + X^2) A_X(0)\|_{L^2}^2 + \|(1 + X^2) A_{XX}(0)\|_{L^2}^2 =: F_0 < \infty$ uniformly in $R \ge 1$. Because $A \in C^1([0, T_0]; H^2) \cap C([0, T_0]; H^4)$ and $\chi_R \in C^\infty_b$, $F_R \in C^1([0, T_0])$, and integrating by parts in the dispersive terms gives (using $\chi_R \ge 1$ and $|\chi_R'| \le 2 \chi_R^{1/2}$):
$$
\begin{aligned}
\frac{d}{dT} \|\chi_R A\|_{L^2}^2 &= 2 \omega_2 \operatorname{Im} \int_{\mathbb{R}} \chi_R \chi_R' \bar A A_X \, dX \le 4 |\omega_2| \|\chi_R A\|_{L^2} \|\chi_R^{1/2} A_X\|_{L^2} \le 2 |\omega_2| F_R, \\
\frac{d}{dT} \|\chi_R A_X\|_{L^2}^2 &= 2 \omega_2 \operatorname{Im} \int_{\mathbb{R}} \chi_R \chi_R' \bar A_X A_{XX} \, dX - 2 \nu \operatorname{Im} \int_{\mathbb{R}} \chi_R^2 A^2 \bar A_X^2 \, dX \\
&\le \big(2 |\omega_2| + 2 |\nu| \|A\|_{L^\infty}^2\big) F_R, \\
\frac{d}{dT} \|\chi_R^{1/2} A_{XX}\|_{L^2}^2 &= \omega_2 \operatorname{Im} \int_{\mathbb{R}} \chi_R' \bar A_{XX} \partial_X^3 A \, dX - 2 \nu \operatorname{Im} \int_{\mathbb{R}} \chi_R \bar A_{XX} \partial_X^2(|A|^2 A) \, dX \\
&\le |\omega_2| \big(F_R + B_A^2\big) + 2 |\nu| \big(3 \|A\|_{L^\infty}^2 + 3 \|A_X\|_{L^\infty}^2\big) F_R,
\end{aligned}
$$
where we used $|\partial_X^2(|A|^2 A)| = |2 |A|^2 A_{XX} + A^2 \bar A_{XX} + 2 A_X^2 \bar A + 4 A |A_X|^2| \le 3 |A|^2 |A_{XX}| + 6 |A| |A_X|^2$ and $2 \|\chi_R^{1/2} A_{XX}\|_{L^2} \|\chi_R^{1/2} A\|_{L^2} \le F_R$. Since $\|A\|_{L^\infty} + \|A_X\|_{L^\infty} \le 2 B_A$, Grönwall's inequality gives $\sup_{T \in [0, T_0]} F_R(T) \le C(\beta, T_0, B_A, F_0)$ independently of $R \ge 1$. Letting $R \to \infty$, since $\chi_R(X) \uparrow 1 + X^2$ monotonically, the monotone convergence theorem gives $\sup_{T \in [0, T_0]} (\|(1 + X^2) A\|_{L^2}^2 + \|(1 + X^2) A_X\|_{L^2}^2) \le C$. Because $\partial_X((1 + X^2) A) = (1 + X^2) A_X + 2 X A$, we obtain $\sup_{T \in [0, T_0]} \|(1 + X^2) A(\cdot, T)\|_{H^1} < \infty$, and Lemma 2.1(1) yields (1.14).

Finally, for $\beta > \frac{1}{2}$ we have $\beta > \beta_0$ (as $\beta_0 < \frac{1}{2}$), so $\omega''(k_0) > 0$ and $\nu > 0$ in (1.5)–(1.6). Setting $\kappa_s := a \sqrt{\nu / \omega''(k_0)} > 0$ and $A(X, T) := a \operatorname{sech}(\kappa_s X) e^{i \frac{1}{2} \nu a^2 T}$, the identity $\operatorname{sech}''(z) = \operatorname{sech}(z) - 2 \operatorname{sech}^3(z)$ yields
$$
i A_T + \frac{1}{2} \omega''(k_0) A_{XX} + \nu |A|^2 A = \left(-\frac{1}{2}\nu a^2 + \frac{1}{2}\nu a^2 \big(1 - 2 \operatorname{sech}^2(\kappa_s X)\big) + \nu a^2 \operatorname{sech}^2(\kappa_s X)\right) A = 0.
$$
Since $\operatorname{sech}(\kappa_s X) \in \mathcal{S}(\mathbb{R})$ (every derivative is a polynomial in $\operatorname{sech}$ and $\tanh$ decaying as $O(e^{-\kappa_s |X|})$), both (1.9) and (1.14) hold for every $s_A$ and $T_0$. $\square$

---

## References

All theorems in this paper are proved without invoking any external PDE theorem; the references below provide problem provenance, context, and related formulations (with [4] checked from its arXiv abstract and [5] checked from Crossref metadata and its theorem statement quoted in [1]).

- [1] W.-P. Düll, *On the Mathematical Description of Time-Dependent Surface Water Waves*, Jahresber. Dtsch. Math.-Ver. **120**(2), 117–141 (2018; published online 2017), https://doi.org/10.1365/s13291-017-0173-6 | https://arxiv.org/abs/1612.06242
- [2] W.-P. Düll, *Validity of the Nonlinear Schrödinger Approximation for the Two-Dimensional Water Wave Problem With and Without Surface Tension in the Arc Length Formulation*, Arch. Ration. Mech. Anal. **239**(2), 831–914 (2021; published online 2020), https://doi.org/10.1007/s00205-020-01586-4 | https://arxiv.org/abs/1907.03014
- [3] N. Totz and S. Wu, *A Rigorous Justification of the Modulation Approximation to the 2D Full Water Wave Problem*, Comm. Math. Phys. **310**(3), 817–883 (2012), https://doi.org/10.1007/s00220-012-1422-2 | https://arxiv.org/abs/1101.0545
- [4] N. Totz, *A Justification of the Modulation Approximation to the 3D Full Water Wave Problem*, Comm. Math. Phys. **335**(1), 369–443 (2015), https://doi.org/10.1007/s00220-014-2259-7 | https://arxiv.org/abs/1309.5995
- [5] W.-P. Düll, G. Schneider, and C. E. Wayne, *Justification of the Nonlinear Schrödinger Equation for the Evolution of Gravity Driven 2D Surface Water Waves in a Canal of Finite Depth*, Arch. Ration. Mech. Anal. **220**(2), 543–602 (2016; published online 2015), https://doi.org/10.1007/s00205-015-0937-z
- [6] M. Ifrim and D. Tataru, *The Lifespan of Small Data Solutions in Two Dimensional Capillary Water Waves*, Arch. Ration. Mech. Anal. **225**(3), 1279–1346 (2017), https://doi.org/10.1007/s00205-017-1126-z | https://arxiv.org/abs/1406.5471
- [7] M. Ifrim and D. Tataru, *The NLS approximation for two dimensional deep gravity waves*, Sci. China Math. **62**(6), 1101–1120 (2019), https://doi.org/10.1007/s11425-018-9501-y | https://arxiv.org/abs/1809.05060
- [8] T. Alazard, N. Burq, and C. Zuily, *On the water-wave equations with surface tension*, Duke Math. J. **158**(3), 413–499 (2011), https://doi.org/10.1215/00127094-1345653 | https://arxiv.org/abs/0906.4406
