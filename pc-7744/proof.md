# Tree-Level Ultraviolet Four-Graviton Amplitudes with a Nonzero Cubic Lovelock Contact (PC-7744)

## 1. Introduction and Summary

We consider weakly coupled tree-level four-graviton scattering about flat Minkowski spacetime in dimension $D = d + 1 \ge 7$, addressing Physics Commons problem PC-7744 (posed in [1, Sec. VII]; see also [2, 3]). At low energy, Einstein gravity supplemented by the cubic Lovelock density $\mathcal{E}_6$ (the antisymmetrized product of three Riemann curvature tensors) has an unmodified two- and three-graviton sector and produces a unique independent parity-even, six-derivative, four-graviton contact interaction proportional to the seven-vector Gram structure $\mathcal{G}$, with coupling $\alpha_4'$ defined in the local-module convention $\mathcal{M}^{(1)}(0,0) = 8\pi G \alpha_4'$ of [2, Eq. (D4)]. In isolation, this contact grows as $O(s^2)$ at fixed $t < 0$ and fails strict twice-subtracted Regge boundedness, while known perturbative closed-string four-graviton amplitudes have $\alpha_4' = 0$ [1, Sec. VII].

We answer the four-graviton tree-level construction question affirmatively in dimensions $D \in \{7, 8, 9, 10\}$ for every nonzero real $\alpha_4'$ (both signs), and in dimension $D = 11$ for every $\alpha_4' > 0$. Specifically, we construct two explicit, tachyon-free, parity-even, $S_4$-crossing-symmetric, gauge-invariant meromorphic families of four-graviton amplitudes whose massless sector is strictly pure Einstein–Hilbert ($\alpha_2 = \alpha_4 = 0$, with no massless dilaton or two-form exchange), whose low-energy expansions resum convergent infinite towers of local higher-derivative contacts starting with $8\pi G \alpha_4' \mathcal{G}$, whose massive poles sit solely at $s, t, u \in M^2 \mathbb{Z}_{\ge 1}$ with finitely many physical $\mathrm{SO}(D-1)$ states (highest weight $m_1 \le 2n + 2$) and positive-semidefinite residues at every level $n \ge 1$, and which obey strict $o(|s|^2)$ Regge boundedness at every fixed $t < 0$ in the complex $s$-plane away from the real poles:

1. **Family I (single-scale, $D \in \{7, 8, 9, 10, 11\}$):** $\mathcal{M}_{\mathrm{I}} = 8\pi G[\mathcal{R}^4 V_M(s,t,u) + c M^2 \mathcal{G} F_M(s,t,u)]$, where $V_M$ is the Type II Virasoro–Shapiro scalar factor at mass gap $M > 0$ and $F_M = V_M - (stu)^{-1}$. It is tree-level unitary at all mass levels if and only if $c \in [c_-(D), c_+(D)]$, yielding $\alpha_4' M^4 = 2\zeta(3) c$. At fixed $t < 0$ it satisfies $\mathcal{M}_{\mathrm{I}} = O(|s|^{2 + 2t/M^2}) + O(1) = o(|s|^2)$, and its Lovelock deformation $\Delta \mathcal{M}_{\mathrm{I}}$ is $O(1)$ uniformly on $t \in [-T, 0]$ and $O(1)$ at physical fixed angle.
2. **Family II (two-scale, exponentially soft, $D \in \{7, 8, 9, 10\}$):** A convex-weighted combination of $(\mathcal{R}^4 + c_1 M^2 \mathcal{G}) V_M$ and $(\mathcal{R}^4 + c_2 M^2 \mathcal{G}) V_{\sqrt{k} M}$ for integer $k \ge 2$ and $\lambda \in (0, 1)$, with $(1 - \lambda) c_1 = -\lambda c_2 =: \kappa_0$ canceling the $(stu)^{-1}$ term multiplying $\mathcal{G}$. It has linearly falling Regge behavior $O(|s|^{2 + 2t/(k M^2)})$ at every fixed $t < 0$ (hence superpolynomial softness as $t \to -\infty$), exponential Gross–Mende decay $O(|s| \exp(-2 h(\xi) \operatorname{Re}(s) / (k M^2)))$ at physical fixed angle $t = -\xi s$ ($\xi \in (0, 1)$), and as $k \ge 2$ and $\lambda \in (0, 1)$ vary its coupling $\alpha_4' M^4 = 2\zeta(3)(1 - k^{-3})\kappa_0$ covers the entire open interval $(2\zeta(3) c_-(D), 2\zeta(3) c_+(D))$.

The mechanism is straightforward. A standalone term $\mathcal{G} F(s,t,u)$ cannot be unitary because $\mathcal{G}$ vanishes at forward scattering and carries both positive and negative eigenvalues across $\mathrm{O}(d)$ channels. However, in the center-of-mass (CM) frame at $s = n M^2$, the exact $\mathrm{O}(d)$ decomposition of $\mathcal{R}^4$ populates every channel of $\mathcal{G}$—namely $[0]$, $[2]$, $[2,2]$, and $[2,2,2]$—with strictly positive coefficients for $D \in \{7, 8, 9, 10\}$ (and strictly positive on $[0], [2,2], [2,2,2]$ with zero on $[2]$ for $D = 11$, realizing the higher closed-string four-point threshold anticipated qualitatively in [4, Sec. 2]). Because $\mathcal{G}/s^3$ is suppressed by $1/n$ relative to $\mathcal{R}^4/s^4$, positivity of $\mathcal{R}^4 + c M^2 \mathcal{G}$ at $s = M^2$ together with $0 \in [c_-(D), c_+(D)]$ immediately implies positivity of $\mathcal{R}^4 + c M^2 \mathcal{G}$ at every $s = n M^2$. Multiplying by the closed-string residue polynomial $(R_n^{\mathrm{I}}(x))^2$ preserves unitary factorization once $(R_n^{\mathrm{I}}(x))^2$ has nonnegative Gegenbauer coefficients in $C_J^{((D-3)/2)}(x)$ for all $n \ge 1$.

Notice that $D = 7$ is the special dimension where $\mathcal{G}$ admits a parity-odd vector double copy, whereas $D \in \{8, 9, 10, 11\}$ lie in the generic $D \ge 8$ regime where $\mathcal{G}$ requires a triple-copy representation in [1, Sec. V.B, Eqs. (57)–(58)]. In $D = 7$ and $D = 10$, the resulting intervals for $\alpha_4' M^4$ sit strictly inside the dispersive causality bounds $\lvert \alpha_4' M^4 \rvert \le 56$ ($D = 7$) and $\lvert \alpha_4' M^4 \rvert \le 25$ ($D = 10$) of [2, Eq. (31)].

**Self-containedness and dependencies.** Every theorem below is proved from scratch using only elementary algebra, classical complex analysis (Gamma function, Euler reflection, Stirling's formula, Cauchy's theorem), compact-group Schur orthogonality, and the spherical-harmonic addition theorem, paired with exact integer/rational checks in `verify.py` (captured in `check_output.txt`). In particular, we do not invoke the ten-dimensional Veneziano positivity proof of [5] or any theorem from the unrefereed preprint [6] as a black box; instead, adapting the Bessel-recurrence and first-exit technique of [6, Eqs. (10)–(11), (14)–(15), (17)–(19)] to the Type I residue polynomial $R_n^{\mathrm{I}}$, we give a complete, self-contained proof of Gegenbauer positivity for all $n \ge 1$ and $4 \le D \le 11$. For $D \in \{7, 8\}$ alone, this positivity follows from a single 19-term polynomial with positive integer coefficients (no first-exit step needed).

**Scope.** We do not resolve $D \ge 12$, $D = 11$ with $\alpha_4' < 0$, or exponential fixed-angle softness in $D = 11$. (For Family I specifically, the $s = M^2$ residue forces $c \in [20/63, 5/13]$ in $D = 12$ and admits no real $c$ in $D \ge 13$; this does not rule out other ansatze.) We also do not prove higher-multiplicity ($N \ge 5$) tree-level factorization, loop-level consistency, nonperturbative upper bounds on partial waves, or the existence of an underlying UV-complete quantum gravity theory; see Section 8.

---

## 2. Conventions, Kinematics, and Low-Energy Structures

### 2.1. Conventions and polarization tensors

Fix an integer $D = d + 1 \ge 7$ (so $d \ge 6$), Newton constant $G > 0$, and mass scale $M > 0$. We use the mostly-plus metric $\eta = \operatorname{diag}(-1, +1, \dots, +1)$ on $\mathbb{R}^{1,d}$, extended $\mathbb{C}$-bilinearly to $\mathbb{C}^{1,d}$ as $u \cdot v = \eta_{\mu\nu} u^\mu v^\nu$. All-outgoing null four-momenta $p_1, p_2, p_3, p_4 \in \mathbb{C}^{1,d}$ satisfy $p_i^2 = 0$ and $p_1 + p_2 + p_3 + p_4 = 0$. The Mandelstam invariants are
$$
s = -(p_1 + p_2)^2 = -2 p_1 \cdot p_2, \qquad
t = -(p_2 + p_3)^2 = -2 p_2 \cdot p_3, \qquad
u = -(p_1 + p_3)^2 = -2 p_1 \cdot p_3, \tag{1}
$$
satisfying $s + t + u = 0$.

We write $S = 1 + i T$ and $\langle f | T | i \rangle = (2\pi)^D \delta^{(D)}(P_f - P_i)\, \mathcal{M}$. For a local real action $S = \int d^D x\, \mathcal{L}$ in the path integral $e^{iS}$, a quartic contact contributes $i \mathcal{M} = i \mathcal{V}_4$ (so $\mathcal{M} = +\mathcal{V}_4$), while tree-level $s$-channel exchange of a physical particle of mass $m \ge 0$ with propagator $(-i)/(P^2 + m^2 - i 0^+) = (-i)/(m^2 - s - i 0^+)$ and vertices $i \mathcal{M}_3$ gives
$$
\mathcal{M} = \frac{1}{m^2 - s - i 0^+} \sum_I \mathcal{M}_3(1, 2 \to X_I)\, \mathcal{M}_3(X_I \to 3, 4) + \text{regular}, \tag{2}
$$
with $\mathcal{M}_3(X_I \to 3, 4) = \overline{\mathcal{M}_3(3, 4 \to X_I)}$ and $\operatorname{Im}[(m^2 - s - i 0^+)^{-1}] = +\pi \delta(s - m^2)$. For $1, 2 \to 3, 4$ scattering of incoming gravitons $(k_1, h_1^{\mathrm{in}}), (k_2, h_2^{\mathrm{in}})$ to outgoing gravitons $(k_3, h_3^{\mathrm{out}}), (k_4, h_4^{\mathrm{out}})$, the all-outgoing variables are $(p_1, p_2, p_3, p_4) = (-k_1, -k_2, k_3, k_4)$ and $(h_1, h_2, h_3, h_4) = (h_1^{\mathrm{in}}, h_2^{\mathrm{in}}, (h_3^{\mathrm{out}})^*, (h_4^{\mathrm{out}})^*)$, where $*$ denotes complex conjugation.

A transverse-traceless (TT) polarization tensor for a null momentum $p_i$ is a symmetric tensor $h_{i,\mu\nu} = h_{i,\nu\mu} \in \mathbb{C}$ satisfying $p_i^\mu h_{i,\mu\nu} = 0$ and $\eta^{\mu\nu} h_{i,\mu\nu} = 0$, considered modulo linearized diffeomorphisms $\delta h_{i,\mu\nu} = p_{i\mu} \xi_{i\nu} + p_{i\nu} \xi_{i\mu}$ with $p_i \cdot \xi_i = 0$. Define the linearized curvature tensor
$$
K_{i,\mu\nu;\rho\sigma}(p_i, h_i) := p_{i\mu} p_{i\rho} h_{i,\nu\sigma} - p_{i\nu} p_{i\rho} h_{i,\mu\sigma} - p_{i\mu} p_{i\sigma} h_{i,\nu\rho} + p_{i\nu} p_{i\sigma} h_{i,\mu\rho}. \tag{3}
$$
On a factorized TT tensor $h_{i,\mu\nu} = \varepsilon_{i\mu} \varepsilon_{i\nu}$ (with $p_i \cdot \varepsilon_i = \varepsilon_i^2 = 0$), Eq. (3) reduces to $K_{i,\mu\nu;\rho\sigma} = F_{i,\mu\nu} F_{i,\rho\sigma}$, where $F_i{}^\mu{}_\nu := p_i^\mu \varepsilon_{i\nu} - \varepsilon_i^\mu p_{i\nu}$.

**Lemma 2.1 (Null-vector spanning and gauge-invariant projection).**
1. *For every integer $r \ge 2$, the set $\{e \otimes e : e \in \mathbb{C}^r,\, e \cdot e = 0\}$ spans the complex space $\operatorname{Sym}^2_0(\mathbb{C}^r)$ of symmetric traceless $r \times r$ matrices (with respect to the standard $\mathbb{C}$-bilinear dot product $u \cdot v = \sum_{a=1}^r u_a v_a$).*
2. *For any $p_i$ with $p_i^2 = 0$, any TT tensor $h_i$, and any $q \in \mathbb{C}^{1,d}$ with $q \cdot p_i \ne 0$, the tensor*
   $$
   \tilde h_{i,\mu\nu} := \frac{1}{(q \cdot p_i)^2} q^\alpha q^\beta K_{i,\alpha\mu;\beta\nu}(p_i, h_i) \tag{4}
   $$
   *is invariant under $\delta h_{i,\mu\nu} = p_{i\mu} \zeta_\nu + p_{i\nu} \zeta_\mu$ (for all $\zeta \in \mathbb{C}^{1,d}$), equals $h_{i,\mu\nu} + p_{i\mu} \xi_{i\nu} + p_{i\nu} \xi_{i\mu}$ for $\xi_{i\nu} = -(q \cdot p_i)^{-1} q^\alpha h_{i,\alpha\nu} + \frac{1}{2}(q \cdot p_i)^{-2}(q^\alpha q^\beta h_{i,\alpha\beta}) p_{i\nu}$ (which satisfies $p_i \cdot \xi_i = 0$), and is symmetric, traceless, and orthogonal to both $p_i$ and $q$.*
3. *For any nonzero null momenta $p_1, \dots, p_4 \in \mathbb{C}^{1,d}$, every gauge-invariant $\mathbb{C}$-multilinear function of TT tensors $(h_1, \dots, h_4)$ is uniquely determined by its values on factorized TT tensors $h_i = \varepsilon_i \otimes \varepsilon_i$. Moreover, any polynomial $F(e_1, e_2)$ on $\mathbb{C}^r \times \mathbb{C}^r$ of bidegree $(2, 2)$ with real coefficients lifts uniquely (by replacing $e_{1a} e_{1b} \mapsto h_{1,ab}$ and $e_{2c} e_{2d} \mapsto h_{2,cd}$) to a $\mathbb{C}$-bilinear map $\widetilde F$ on $\operatorname{Sym}^2(\mathbb{C}^r) \times \operatorname{Sym}^2(\mathbb{C}^r)$ satisfying $\widetilde F(h_1^*, h_2^*) = \overline{\widetilde F(h_1, h_2)}$.*

*Proof.* (1) In the standard basis $\{u_1, \dots, u_r\}$, for any $a \ne b$ the vectors $u_a \pm i u_b$ are null, and
$$
u_a \otimes u_a - u_b \otimes u_b = \frac{1}{2}\big[(u_a + i u_b)^{\otimes 2} + (u_a - i u_b)^{\otimes 2}\big], \qquad
u_a \otimes u_b + u_b \otimes u_a = \frac{1}{2i}\big[(u_a + i u_b)^{\otimes 2} - (u_a - i u_b)^{\otimes 2}\big].
$$
These elements (for $b = 1, a = 2, \dots, r$ and $1 \le a < b \le r$) form a basis of $\operatorname{Sym}^2_0(\mathbb{C}^r)$.

(2) Substituting $\delta h_{i,\mu\nu} = p_{i\mu} \zeta_\nu + p_{i\nu} \zeta_\mu$ into (3) gives $K_i(p_i, \delta h_i) = 0$ directly by antisymmetry in $(\mu, \nu)$ and $(\rho, \sigma)$. Expanding $q^\alpha q^\beta K_{i,\alpha\mu;\beta\nu}$ gives $(q \cdot p_i)^2 h_{i,\mu\nu} - (q \cdot p_i)[p_{i\mu}(q^\alpha h_{i,\alpha\nu}) + p_{i\nu}(q^\beta h_{i,\mu\beta})] + (q^\alpha q^\beta h_{i,\alpha\beta}) p_{i\mu} p_{i\nu} = (q \cdot p_i)^2 (h_{i,\mu\nu} + p_{i\mu} \xi_{i\nu} + p_{i\nu} \xi_{i\mu})$. Since $p_i^\nu h_{i,\alpha\nu} = 0$ and $p_i^2 = 0$, we have $p_i \cdot \xi_i = 0$, so $\tilde h_i$ remains symmetric, traceless, and orthogonal to $p_i$. Finally, $q^\mu \tilde h_{i,\mu\nu} = 0$ because $K_{i,\alpha\mu;\beta\nu}$ is antisymmetric in $(\alpha, \mu)$.

(3) Since $\eta$ is nondegenerate and $p_i \ne 0$, choose $w \in \mathbb{C}^{1,d}$ with $p_i \cdot w = 1$ and put $q = w - \frac{1}{2} w^2 p_i$, so $q^2 = 0$ and $p_i \cdot q = 1$. Then $\operatorname{span}(p_i, q)$ is nondegenerate of dimension $2$, so its orthogonal complement $W_i = \operatorname{span}(p_i, q)^\perp$ is a nondegenerate $(D-2)$-dimensional complex orthogonal space and therefore admits a $\mathbb{C}$-orthonormal basis. By (2), every TT $h_i$ is gauge-equivalent to $\tilde h_i \in \operatorname{Sym}^2_0(W_i)$, and since $D - 2 \ge 5 \ge 2$, (1) spans $\operatorname{Sym}^2_0(W_i)$ by null squares $\varepsilon_i \otimes \varepsilon_i$ with $\varepsilon_i \in W_i$ (hence $p_i \cdot \varepsilon_i = \varepsilon_i^2 = 0$). The final statement is immediate from writing $F(e_1, e_2) = \sum_{a,b,c,e} c_{ab;ce} e_{1a} e_{1b} e_{2c} e_{2e}$ with real coefficients $c_{ab;ce}$ symmetric in $(a, b)$ and in $(c, e)$. $\square$

### 2.2. The kinematic structures $\mathcal{R}^4$ and $\mathcal{G}$

For four $\eta$-antisymmetric two-tensors $A_i$ (viewed as matrices $A_i{}^\mu{}_\nu = \eta^{\mu\alpha} A_{i,\alpha\nu}$), define
$$
t_8(A_1, A_2, A_3, A_4) := \operatorname{tr}(A_1 A_2 A_3 A_4) + \operatorname{tr}(A_1 A_3 A_2 A_4) + \operatorname{tr}(A_1 A_2 A_4 A_3) - \frac{1}{4}\big(\operatorname{tr}(A_1 A_2)\operatorname{tr}(A_3 A_4) + \operatorname{tr}(A_1 A_3)\operatorname{tr}(A_2 A_4) + \operatorname{tr}(A_1 A_4)\operatorname{tr}(A_2 A_3)\big). \tag{5}
$$
Since $\eta A_i^T \eta^{-1} = -A_i$, reversing a trace of four $A_i$'s multiplies by $(-1)^4 = +1$, so the three four-traces run over all three undirected four-cycles on $\{1,2,3,4\}$ and the three double traces run over all three pair partitions. Thus $t_8$ is $S_4$-symmetric and $\mathrm{O}(1, d)$-invariant. Contracting one copy of $t_8$ on the first index pairs $(\mu_i, \nu_i)$ of $K_i$ and a second copy on the second index pairs $(\rho_i, \sigma_i)$, we define
$$
\mathcal{R}^4(p, h) := 4\, (t_8 \otimes t_8)(K_1, K_2, K_3, K_4). \tag{6}
$$
On factorized TT tensors $h_i = \varepsilon_i \otimes \varepsilon_i$, $\mathcal{R}^4 = 4\, t_8(F_1, F_2, F_3, F_4)^2$.

With the unnormalized generalized Kronecker delta $\delta^{\mu_1 \dots \mu_r}_{\nu_1 \dots \nu_r} := \det(\delta^{\mu_a}_{\nu_b})_{1 \le a, b \le r}$, define the six-derivative structure
$$
\mathcal{G}(p, h) := \delta^{\mu_1 \dots \mu_7}_{\nu_1 \dots \nu_7}\, p_{1\mu_1} p_{2\mu_2} p_{3\mu_3}\, p_1^{\nu_1} p_2^{\nu_2} p_3^{\nu_3}\, h_{1,\mu_4}{}^{\nu_4} h_{2,\mu_5}{}^{\nu_5} h_{3,\mu_6}{}^{\nu_6} h_{4,\mu_7}{}^{\nu_7}. \tag{7}
$$
Both $\mathcal{R}^4$ and $\mathcal{G}$ are $\mathbb{C}$-multilinear in $(h_1, h_2, h_3, h_4)$, polynomial in $p$ (homogeneous of degrees $8$ and $6$, respectively), and manifestly $\mathrm{O}(1, d)$-invariant (hence parity-even, since no Levi-Civita tensor appears). For $\mathcal{G}$:
- **Factorized form:** On $h_i = \varepsilon_i \otimes \varepsilon_i$, $\delta^{\mu_1 \dots \mu_7}_{\nu_1 \dots \nu_7} \prod_{a=1}^7 v_{a,\mu_a} v_a^{\nu_a} = \det(v_a \cdot v_b)_{1 \le a, b \le 7} = \det \operatorname{Gram}(p_1, p_2, p_3, \varepsilon_1, \varepsilon_2, \varepsilon_3, \varepsilon_4)$, matching $\mathcal{G}$ in [2, Eq. (8)] (and proportional to $\mathcal{G}^{(6)}$ in [1, Eqs. (55), (57)] and $T_1$ in [3, Eq. (4.25)]).
- **Gauge invariance:** Under $\delta h_{i,\mu\nu} = p_{i\mu} \zeta_\nu + p_{i\nu} \zeta_\mu$, $K_i(p_i, \delta h_i) = 0$ gives $\delta \mathcal{R}^4 = 0$. Since $p_4 = -p_1 - p_2 - p_3$, every $p_i$ lies in $\operatorname{span}(p_1, p_2, p_3)$, so both $p_{i\mu} \zeta^\nu$ and $\zeta_\mu p_i^\nu$ vanish upon antisymmetrization against $p_1, p_2, p_3$ in (7); hence $\delta \mathcal{G} = 0$.
- **$S_4$ crossing symmetry:** $\mathcal{R}^4$ is $S_4$-invariant by (5)–(6). In (7), swapping $(1, 2)$ or $(2, 3)$ performs the same two transpositions on upper and lower indices (sign $+1$). Swapping $(3, 4)$ swaps $h_3$ with $h_4$ (sign $(-1)^2 = +1$) and replaces $p_3$ by $p_4 = -p_1 - p_2 - p_3$ in both upper and lower slots; the $-p_1 - p_2$ pieces drop out by antisymmetry against $p_1, p_2$, leaving $(-1)^2 = +1$. Since $(12), (23), (34)$ generate $S_4$, $\mathcal{G}$ is $S_4$-invariant.
- **Nonvanishing for $D \ge 7$:** For $D \le 6$, $\delta^{\mu_1 \dots \mu_7}_{\nu_1 \dots \nu_7} \equiv 0$. For $D \ge 7$, take the first seven coordinates with $p_1 = (1, 1, 0, 0, 0, 0, 0)$, $p_2 = (1, -1, 0, 0, 0, 0, 0)$, $p_3 = (-1, 0, -1, 0, 0, 0, 0)$, $p_4 = (-1, 0, 1, 0, 0, 0, 0)$ ($s = 4, t = u = -2$), and unit-norm physical TT polarizations $\varepsilon_{1,2} = \frac{1}{\sqrt{2}}(0, 0, 0, 1, \pm i, 0, 0)$, $\varepsilon_{3,4} = \frac{1}{\sqrt{2}}(0, 0, 0, 0, 0, 1, \pm i)$ (padded with zeros for $D > 7$). The $7 \times 7$ Gram matrix is block-diagonal with $\det \operatorname{Gram}(p_1, p_2, p_3) = -stu/4 = -4$ and transverse $4 \times 4$ determinant $(-1)(-1) = 1$, so $\mathcal{G} = -4 \ne 0$. (Because $\mathcal{G}$ is homogeneous of degree $6$ in $p$ while $\mathcal{R}^4$ is of degree $8$, $\mathcal{G}$ is also linearly independent of $\mathcal{R}^4$ and of all $\ge 8$-derivative local contacts.)

### 2.3. Einstein–Hilbert amplitude and cubic Lovelock contact

**Lemma 2.2 (Einstein–Hilbert match and massless factorization).**
*Define $\mathcal{M}_{\mathrm{EH}}(p, h) := \frac{8\pi G}{stu} \mathcal{R}^4(p, h)$.*
1. *In the 29-element parity-even local-module basis of [2, Eq. (8)], $\mathcal{M}_{\mathrm{EH}}$ has $\mathcal{M}^{(1)} = \mathcal{M}^{(8)} = \mathcal{M}^{(9)} = \mathcal{M}^{(10)} = 0$ and $(\mathcal{M}^{(2)}, \mathcal{M}^{(3)}, \mathcal{M}^{(4)}, \mathcal{M}^{(5)}, \mathcal{M}^{(6)}, \mathcal{M}^{(7)}) = \frac{8\pi G}{stu}(1, 2, 4, 8, 4, 8)$, matching [2, Eq. (D4)] at $\alpha_2 = \alpha_4 = 0$ identically.*
2. *On the $s = 0$ locus ($u = -t$, $t \ne 0$) with nonzero null $P := p_1 + p_2 = -p_3 - p_4$, for factorized TT polarizations,*
   $$
   t_8(F_1, F_2, F_3, F_4)\big|_{s=0} = t\, (V_L \cdot V_R), \tag{8}
   $$
   *where $V_L := (\varepsilon_1 \cdot \varepsilon_2) p_1 - (p_1 \cdot \varepsilon_2) \varepsilon_1 + (p_2 \cdot \varepsilon_1) \varepsilon_2$ and $V_R := (\varepsilon_3 \cdot \varepsilon_4) p_3 - (p_3 \cdot \varepsilon_4) \varepsilon_3 + (p_4 \cdot \varepsilon_3) \varepsilon_4$ satisfy $P \cdot V_L = P \cdot V_R = V_L^2 = V_R^2 = 0$. Consequently, for all TT tensors $(h_1, h_2, h_3, h_4)$ and any null reference vector $q$ with $P \cdot q = 1$,*
   $$
   \lim_{s \to 0} (-s)\, \mathcal{M}_{\mathrm{EH}}(p, h) = 32\pi G\, T_L^{\mu\nu} \mathcal{P}_{\mu\nu;\rho\sigma} T_R^{\rho\sigma} = \sum_{\lambda} \mathcal{M}_3^{\mathrm{EH}}(1, 2, -P^\lambda)\, \mathcal{M}_3^{\mathrm{EH}}(3, 4, +P^{\lambda*}), \tag{9}
   $$
   *where $\Pi_{\mu\nu} = \eta_{\mu\nu} - P_\mu q_\nu - q_\mu P_\nu$, $\mathcal{P}_{\mu\nu;\rho\sigma} = \frac{1}{2}(\Pi_{\mu\rho}\Pi_{\nu\sigma} + \Pi_{\mu\sigma}\Pi_{\nu\rho}) - \frac{1}{D-2}\Pi_{\mu\nu}\Pi_{\rho\sigma}$ is the $\mathrm{SO}(D-2)$ symmetric-traceless massless graviton polarization sum, $T_L, T_R$ are the bilinear lifts of $V_L \otimes V_L, V_R \otimes V_R$, and $\mathcal{M}_3^{\mathrm{EH}}(1, 2, 3) = \sqrt{32\pi G}\, \mathcal{A}_1^2$ as in [2, Eqs. (D2)–(D3)]. No massless dilaton or antisymmetric two-form is exchanged, and by $S_4$ symmetry the $t = 0$ and $u = 0$ poles factorize identically.*

*Proof.* (1) Write $H_{ij} = \operatorname{tr}(F_i F_j)$, $H_{ijkl} = \operatorname{tr}(F_i F_j F_k F_l)$, $h_s = H_{12}H_{34}$, $h_t = H_{14}H_{23}$, $h_u = H_{13}H_{24}$, $Q_0 = \frac{1}{4}(h_s + h_t + h_u)$, and $X_u = H_{1234} - Q_0$, $X_s = H_{1324} - Q_0$, $X_t = H_{1243} - Q_0$. Then $X_s + X_t + X_u = H_{1234} + H_{1324} + H_{1243} - 3 Q_0 = t_8 - 2 Q_0$, so $2 t_8 = (h_s + h_t + h_u) + 2(X_s + X_t + X_u)$. Squaring and using $4 h_t(X_t - X_s - X_u) + 8(h_t X_s + h_t X_u) = 4 h_t(X_s + X_t + X_u)$ (plus cyclic permutations in $s, t, u$) gives
$$
4 t_8^2 = (h_t^2 + h_s^2 + h_u^2) + 2(h_s h_u + h_s h_t + h_t h_u) + 4\big[h_t(X_t - X_s - X_u) + \text{cyc}\big] + 8 \sum_{a \ne b} h_a X_b + 4(X_t^2 + X_s^2 + X_u^2) + 8(X_s X_u + X_s X_t + X_t X_u),
$$
matching the coefficients $(1, 2, 4, 8, 4, 8)$ of [2, Eq. (D4)] (also checked in `verify.py` `[1]`).

(2) At $s = 0$, $p_1 \cdot p_2 = p_3 \cdot p_4 = 0$, $p_1 \cdot p_3 = p_2 \cdot p_4 = t/2$, and $p_2 \cdot p_3 = p_1 \cdot p_4 = -t/2$. Using $p_i^2 = \varepsilon_i^2 = p_i \cdot \varepsilon_i = 0$, we compute directly
$$
P \cdot V_L = -(p_1 \cdot \varepsilon_2)(p_2 \cdot \varepsilon_1) + (p_2 \cdot \varepsilon_1)(p_1 \cdot \varepsilon_2) = 0, \qquad
V_L^2 = 2(\varepsilon_1 \cdot \varepsilon_2)(p_2 \cdot \varepsilon_1)(p_1 \cdot \varepsilon_2) - 2(p_1 \cdot \varepsilon_2)(p_2 \cdot \varepsilon_1)(\varepsilon_1 \cdot \varepsilon_2) = 0,
$$
and identically $P \cdot V_R = V_R^2 = 0$. Since $F_a{}^\mu{}_\nu = p_a^\mu \varepsilon_{a\nu} - \varepsilon_a^\mu p_{a\nu}$, every trace $\operatorname{tr}(F_{i_1} \cdots F_{i_k})$ is a polynomial in the 15 independent Lorentz invariants $(t, \varepsilon_i \cdot \varepsilon_j, p_2 \cdot \varepsilon_1, p_3 \cdot \varepsilon_1, p_1 \cdot \varepsilon_2, p_3 \cdot \varepsilon_2, p_1 \cdot \varepsilon_3, p_2 \cdot \varepsilon_3, p_1 \cdot \varepsilon_4, p_2 \cdot \varepsilon_4)$ (after eliminating $p_4 = -p_1 - p_2 - p_3$ and $p_i \cdot \varepsilon_i = 0$), independent of $D$. Expanding both sides in $\mathbb{Q}[t, \varepsilon_i \cdot \varepsilon_j, p_a \cdot \varepsilon_b]$ yields (8) identically (verified symbolically via exact $2 \times 2$ transfer matrices in `verify.py` `[1]`).

Because $u = -t$, we have $\lim_{s \to 0} (-s) \frac{8\pi G}{stu} (4 t_8^2) = \frac{32\pi G}{t^2} t^2 (V_L \cdot V_R)^2 = 32\pi G (V_L^\mu V_L^\nu)(V_{R\mu} V_{R\nu})$. Note that under $\varepsilon_1 \mapsto \varepsilon_1 + p_1$, $V_L$ is unchanged, and under $\varepsilon_2 \mapsto \varepsilon_2 + p_2$, $V_L$ shifts by $(p_2 \cdot \varepsilon_1) P$; for the bilinear lift $T_L^{\mu\nu}$ defined on the gauge-projected TT tensors $\tilde h_1, \tilde h_2$ of Lemma 2.1(3) (with $p_i \ne 0$, which holds since $t \ne 0$), linearity and Lemma 2.1(1) imply $T_L^{\mu\nu} = T_L^{\nu\mu}$, $P_\mu T_L^{\mu\nu} = 0$, and $\eta_{\mu\nu} T_L^{\mu\nu} = 0$, and likewise for $T_R^{\rho\sigma}$. Hence $T_L^{\mu\nu} \Pi_{\mu\rho} T_R^{\rho\sigma} = T_L^{\mu\nu} T_{R\mu}{}^\sigma$ (since $P_\mu T_L^{\mu\nu} = P_\rho T_R^{\rho\sigma} = 0$) and $\Pi_{\mu\nu} T_L^{\mu\nu} = 0$, so $T_L^{\mu\nu} \mathcal{P}_{\mu\nu;\rho\sigma} T_R^{\rho\sigma} = T_L^{\mu\nu} T_{R,\mu\nu}$ (and because any gauge shift alters $T_L$ only by terms proportional to $P$, which $\Pi$ annihilates, (9) is independent of the projection in (4)). Finally, for $\mathcal{A}_1(1, 2, 3) = (p_1 \cdot \varepsilon_3)(\varepsilon_1 \cdot \varepsilon_2) + (p_3 \cdot \varepsilon_2)(\varepsilon_1 \cdot \varepsilon_3) + (p_2 \cdot \varepsilon_1)(\varepsilon_2 \cdot \varepsilon_3)$, setting $p_3 = -P$ gives $\mathcal{A}_1(1, 2, -P) = V_L \cdot \varepsilon_P$, and $\mathcal{A}_1(3, 4, +P) = V_R \cdot \varepsilon_P^*$, establishing (9). (For a real null $P$, the basis $\{h_P^\lambda\}$ of $\operatorname{Sym}^2_0(\operatorname{span}(P, q)^\perp)$ is orthonormal with $\sum_\lambda h_{P,\mu\nu}^\lambda (h_{P,\rho\sigma}^\lambda)^* = \mathcal{P}_{\mu\nu;\rho\sigma}$, and for complex null $P$ at $t \ne 0$ one takes a $\mathbb{C}$-orthonormal basis $\{h_P^\lambda\}$ with $h_P^{\lambda*}$ denoting the dual element in the same basis, i.e., $\sum_\lambda h_{P,\mu\nu}^\lambda h_{P,\rho\sigma}^\lambda = \mathcal{P}_{\mu\nu;\rho\sigma}$.) $\square$

**Lemma 2.3 (Cubic Lovelock four-graviton contact).**
*Adopt MTW curvature conventions: $\Gamma^c_{bd} = \frac{1}{2} g^{ce}(\partial_b g_{ed} + \partial_d g_{eb} - \partial_e g_{bd})$, $R^c{}_{dab} = \partial_a \Gamma^c_{bd} - \partial_b \Gamma^c_{ad} + \Gamma^c_{ae} \Gamma^e_{bd} - \Gamma^c_{be} \Gamma^e_{ad}$, $R^{cd}{}_{ab} = R^c{}_{eab} g^{ed}$, $R_{db} = R^a{}_{dab}$, and $g_{\mu\nu} = \eta_{\mu\nu} + \kappa h_{\mu\nu}$ with $\kappa = \sqrt{32\pi G}$ (so the quadratic Einstein–Hilbert Lagrangian for TT $h$ is $-\frac{1}{2} \partial_\rho h_{\mu\nu} \partial^\rho h^{\mu\nu}$ up to a total derivative). Define the cubic Lovelock density (cf. [1, Eq. (56)], [3, Eqs. (4.19)–(4.20)])*
$$
\mathcal{E}_6 := \frac{1}{8}\, \delta^{\mu_1 \dots \mu_6}_{\nu_1 \dots \nu_6}\, R^{\nu_1 \nu_2}{}_{\mu_1 \mu_2}\, R^{\nu_3 \nu_4}{}_{\mu_3 \mu_4}\, R^{\nu_5 \nu_6}{}_{\mu_5 \mu_6}. \tag{10}
$$
*Then for every $D \ge 7$:*
1. *Around flat space, $S_{\mathrm{L3}} = \frac{\lambda_3}{16\pi G} \int d^D x \sqrt{-g}\, \mathcal{E}_6$ has vanishing quadratic and cubic vertices (even off shell), so adding $S_{\mathrm{L3}}$ to Einstein–Hilbert introduces no new two- or three-graviton vertices and no new tree-level four-graviton exchange diagrams.*
2. *For four on-shell TT plane waves $g_{\mu\nu} = \eta_{\mu\nu} + \sum_{r=1}^4 t_r h_{r,\mu\nu} e^{i p_r \cdot x}$ with $\sum_{r=1}^4 p_r = 0$, the multilinear coefficient of $t_1 t_2 t_3 t_4$ in $\sqrt{-g}\, \mathcal{E}_6$ is $3\, \mathcal{G}(p, h)$. Hence the tree-level four-graviton amplitude of $S_{\mathrm{EH}} + S_{\mathrm{L3}}$ is $\mathcal{M}_{\mathrm{EH}} + 8\pi G (24 \lambda_3) \mathcal{G}$, giving $\alpha_4' = 24 \lambda_3$ in the convention $\mathcal{M}^{(1)}(0, 0) = 8\pi G \alpha_4'$ of [2, Eq. (D4)].*
3. *Algebraically, $\mathcal{E}_6 = 4 I_1 - 8 I_2 + (\text{Ricci terms}) = -4 C'^3 + (\text{Ricci terms})$, where $I_1 := R_{\mu\nu\rho\sigma} R^{\rho\sigma}{}_{\alpha\beta} R^{\alpha\beta\mu\nu}$, $I_2 := R_{\mu\nu\rho\sigma} R^{\nu\alpha\sigma\beta} R_\alpha{}^\mu{}_\beta{}^\rho$, and $C'^3$ is the Weyl invariant of [2, Eq. (D1)].*

*Proof.* (1) Since $R = O(h)$, $\mathcal{E}_6 = O(h^3)$, so there is no quadratic term. At $O(h^3)$, only $(\sqrt{-g})^{(0)} \mathcal{E}_6^{(3)}$ contributes. For three arbitrary (possibly off-shell) plane waves with $p_1 + p_2 + p_3 = 0$, each $R^{(1)c}{}_{dab}(r) = i(p_{ra} \Gamma^{(1)c}_{bd}(r) - p_{rb} \Gamma^{(1)c}_{ad}(r))$ (with $R^{(1)cd}{}_{ab} = R^{(1)c}{}_{eab}\eta^{ed}$) places a factor of $p_r$ in its lower index pair. Antisymmetrizing over $(\mu_1, \dots, \mu_6)$ produces $p_1 \wedge p_2 \wedge p_3 = 0$.

(2) Since $S_{\mathrm{L3}}$ is diffeomorphism-invariant and has no two- or three-point vertices, its on-shell quartic coefficient is gauge-invariant and multilinear in $(h_1, \dots, h_4)$; by Lemma 2.1(3) (and continuity at $p_i = 0$) it suffices to take factorized TT waves $h_{r,\mu\nu} = \varepsilon_{r\mu} \varepsilon_{r\nu}$. Because $\eta^{\mu\nu} h_{r,\mu\nu} = 0$, we have $\sqrt{-g} = 1 + O(t^2)$, so $[t_1 t_2 t_3 t_4](\sqrt{-g}\, \mathcal{E}_6) = [t_1 t_2 t_3 t_4] \mathcal{E}_6$. For each wave $r$,
$$
\Gamma^{(1)c}_{bd}(r) = \frac{i}{2}(\varepsilon_r^c p_{rb} \varepsilon_{rd} + \varepsilon_r^c \varepsilon_{rb} p_{rd} - p_r^c \varepsilon_{rb} \varepsilon_{rd}), \qquad
R^{(1)cd}{}_{ab}(r) = \frac{1}{2}(p_r^c \varepsilon_r^d - \varepsilon_r^c p_r^d)(p_{ra} \varepsilon_{rb} - \varepsilon_{ra} p_{rb}).
$$
For an unordered pair $\{r, s\} \subset \{1, 2, 3, 4\}$ with complement $\{p, q\}$, the quadratic curvature coefficient is $R^{(2)cd}{}_{ab}(r, s) = R^{(2)c}{}_{eab}(r, s) \eta^{ed} - \sum_{(x,y)} R^{(1)c}{}_{eab}(x) \varepsilon_y^e \varepsilon_y^d$, where $(x, y)$ runs over $\{(r, s), (s, r)\}$ and $R^{(2)c}{}_{dab}(r, s) = \partial_a \Gamma^{(2)c}_{bd} - \partial_b \Gamma^{(2)c}_{ad} + \sum_{(x,y)} [\Gamma^{(1)c}_{ae}(x) \Gamma^{(1)e}_{bd}(y) - (a \leftrightarrow b)]$. In $\partial_a \Gamma^{(2)c}_{bd} - \partial_b \Gamma^{(2)c}_{ad}$, the derivative supplies $i(p_r + p_s) = -i(p_p + p_q)$ in the lower pair, which vanishes upon antisymmetrizing against $p_p$ and $p_q$ from $R^{(1)}(p)$ and $R^{(1)}(q)$.

There are $6$ slot assignments of $(R^{(2)}(r, s), R^{(1)}(p), R^{(1)}(q))$ into (10), and inside the antisymmetrization each $R^{(1)}(p)$ reduces to $\frac{1}{2} \cdot 4\, p_p^c \varepsilon_p^d p_{pa} \varepsilon_{pb} = 2\, p_p^c \varepsilon_p^d p_{pa} \varepsilon_{pb}$, giving overall prefactor $6 \cdot \frac{1}{8} \cdot 4 = 3$ (doubled to $6$ for $\Gamma^{(1)} \Gamma^{(1)}$ after combining $-(a \leftrightarrow b)$, and $-3$ for $-R^{(1)} h$). Every resulting vector lies in the span of $(v_0, \dots, v_6) := (p_1, p_2, p_3, \varepsilon_1, \varepsilon_2, \varepsilon_3, \varepsilon_4)$, with Gram matrix $G_7 = (v_a \cdot v_b)_{0 \le a, b \le 6}$. For any $u_i = \sum_{a=0}^6 U_{ia} v_a$ and $w_j = \sum_{b=0}^6 W_{jb} v_b$ ($1 \le i, j \le 6$), Cauchy–Binet gives
$$
\delta^{\mu_1 \dots \mu_6}_{\nu_1 \dots \nu_6} \prod_{i=1}^6 w_{i,\mu_i} u_i^{\nu_i} = \det(U G_7 W^T) = \sum_{m, n = 0}^6 \alpha_m \beta_n\, (\operatorname{adj} G_7)_{nm},
$$
where $\alpha_m = (-1)^m \det(U_{\hat m})$ and $\beta_n = (-1)^n \det(W_{\hat n})$ (deleting column $m$ or $n$). Summing over all $6$ pairs $\{r, s\}$ produces $[t_1 t_2 t_3 t_4] \mathcal{E}_6 = \operatorname{tr}(C \operatorname{adj} G_7)$ for a $7 \times 7$ matrix $C$ linear in the 16 independent on-shell Lorentz invariants $(s, t, \varepsilon_i \cdot \varepsilon_j, p_a \cdot \varepsilon_b)$, independent of $D$. Exact symbolic summation (`verify.py` `[2]`) establishes the identity
$$
C = 3 G_7 \Sigma, \qquad \Sigma := \operatorname{diag}(-1, -1, -1, 1, 1, 1, 1). \tag{11}
$$
Because $G_7$ and $\operatorname{adj} G_7$ are symmetric, (11) gives $\operatorname{tr}(C \operatorname{adj} G_7) = \operatorname{tr}(C^T \operatorname{adj} G_7) = 3 \operatorname{tr}(\Sigma G_7 \operatorname{adj} G_7) = 3 \operatorname{tr}(\Sigma) \det G_7 = 3 \det G_7 = 3 \mathcal{G}$. (In `verify.py` `[2]`, this is also cross-checked independently by a direct six-index MTW tensor contraction in $D = 7$, retaining $\Gamma^{(2)}$ and $\partial \Gamma^{(2)}$, on two exact $\mathbb{Q}[i]$ configurations.) Restoring $\kappa = \sqrt{32\pi G}$ gives $\frac{\lambda_3 \kappa^4}{16\pi G} \cdot 3 \mathcal{G} = 64\pi G \lambda_3 \cdot 3 \mathcal{G} = 8\pi G (24 \lambda_3) \mathcal{G}$. (Because $\mathcal{E}_6$ has six derivatives, replacing $e^{i p_r \cdot x}$ by $e^{-i p_r \cdot x}$ leaves the sign unchanged.)

(3) Partition $\{0, 1, 2, 3, 4, 5\}$ into pairs $P_0 = \{0, 1\}$, $P_1 = \{2, 3\}$, $P_2 = \{4, 5\}$, and expand $\delta^{a_0 \dots a_5}_{b_0 \dots b_5} = \sum_{\pi \in S_6} \operatorname{sgn}(\pi) \prod_{k=0}^5 \delta^{a_{\pi(k)}}_{b_k}$. Of the $720$ permutations, $640$ satisfy $\pi(k) \in P_{\lfloor k/2 \rfloor}$ for some $k$ and yield a Ricci self-contraction. The remaining $80$ split into: $16$ permutations mapping each pair wholly to another pair in a 3-cycle, each contributing $+I_1$ (since $\operatorname{sgn}(2,3,4,5,0,1) = +1$ and each within-pair swap flips both $\operatorname{sgn}(\pi)$ and $R$); and $64$ permutations sending one element of each pair to each of the other two pairs, each contributing $-J_0 := -R_{a_0 a_1 a_2 a_4} R^{a_2 a_3 a_0 a_5} R^{a_4}{}_{a_5}{}^{a_1}{}_{a_3}$ (since $\pi_0 = (2, 4, 0, 5, 1, 3)$ has $7$ inversions, $\operatorname{sgn}(\pi_0) = -1$; all $720$ cases are checked in `verify.py` `[2]`). Applying the first Bianchi identity $R_{0124} = R_{0214} + R_{0421}$ (abbreviating $a_k$ by $k$, with indices contracted by $g$):
- In $R_{0214} R_{0523} R_{1345}$, antisymmetry in $(0, 2)$ replaces $R_{0523}$ by $\frac{1}{2}(R_{0523} - R_{2503}) = \frac{1}{2} R_{0253}$ (from $R_{5023} + R_{5230} + R_{5302} = 0$), and antisymmetry in $(1, 4)$ replaces $R_{1345}$ by $\frac{1}{2} R_{1435} = -\frac{1}{2} R_{1453}$, yielding $-\frac{1}{4} R_{0214} R_{1453} R_{5302} = -\frac{1}{4} I_1$.
- In $R_{0421} R_{0523} R_{4513}$, using $R_{0523} = R_{5032}$ yields $R_{0421} R_{4513} R_{5032} = I_2$.

Thus $J_0 = I_2 - \frac{1}{4} I_1$, so $\mathcal{E}_6 = \frac{1}{8}(16 I_1 - 64 J_0) + (\text{Ricci}) = 4 I_1 - 8 I_2 + (\text{Ricci})$. Replacing $R$ by the Weyl tensor $C$ plus Ricci/scalar terms and comparing with $C'^3 = -C_{\mu\nu\rho\sigma} C^{\rho\sigma}{}_{\alpha\beta} C^{\alpha\beta\mu\nu} + 2 C_{\mu\nu\rho\sigma} C^{\nu\alpha\sigma\beta} C_\alpha{}^\mu{}_\beta{}^\rho$ in [2, Eq. (D1)] gives $\mathcal{E}_6 = -4 C'^3 + (\text{Ricci})$. $\square$

*Remark 2.4 (Sign convention for $\alpha_4'$).* At first order in $\lambda_3$, a local metric field redefinition removes the Ricci terms in $\mathcal{E}_6 + 4 C'^3$, mapping $R + \lambda_3 \mathcal{E}_6$ to $R - 4 \lambda_3 C'^3 + O(\lambda_3^2) = R - \frac{\alpha_4'}{6} C'^3 + O(\lambda_3^2)$ in MTW conventions (whereas [2, Eq. (1)] writes $+\frac{\alpha_4'}{6} C'^3$, while matching $\frac{\alpha_4}{12} C^3 \mapsto +\sqrt{32\pi G}\, \alpha_4 \mathcal{A}_2^2$ at three points). This overall sign does not affect the two-sided bound on $|\alpha_4' M^4|$ in [2, Eq. (31)]. Throughout this paper, $\alpha_4'$ is fixed unambiguously by the amplitude convention $\mathcal{M}^{(1)}(0, 0) = 8\pi G \alpha_4'$ of [2, Eq. (D4)] (equivalently $\alpha_4' = 24 \lambda_3$ for $S_{\mathrm{L3}}$ in (10)).

---

## 3. Main Theorem

For dimensionless variables $\hat s + \hat t + \hat u = 0$, define the Virasoro–Shapiro scalar factor and its massless-subtracted part by
$$
H(\hat s, \hat t, \hat u) := \frac{\Gamma(1 - \hat s)\Gamma(1 - \hat t)\Gamma(1 - \hat u)}{\Gamma(1 + \hat s)\Gamma(1 + \hat t)\Gamma(1 + \hat u)}, \qquad
V(\hat s, \hat t, \hat u) := \frac{H(\hat s, \hat t, \hat u)}{\hat s \hat t \hat u} = -\frac{\Gamma(-\hat s)\Gamma(-\hat t)\Gamma(-\hat u)}{\Gamma(1 + \hat s)\Gamma(1 + \hat t)\Gamma(1 + \hat u)}, \tag{12}
$$
and $F(\hat s, \hat t, \hat u) := V(\hat s, \hat t, \hat u) - (\hat s \hat t \hat u)^{-1} = (H(\hat s, \hat t, \hat u) - 1)/(\hat s \hat t \hat u)$. For any mass scale $\Lambda > 0$, set
$$
V_\Lambda(s, t, u) := \Lambda^{-6} V\!\left(\frac{s}{\Lambda^2}, \frac{t}{\Lambda^2}, \frac{u}{\Lambda^2}\right), \qquad
F_\Lambda(s, t, u) := V_\Lambda(s, t, u) - \frac{1}{stu} = \Lambda^{-6} F\!\left(\frac{s}{\Lambda^2}, \frac{t}{\Lambda^2}, \frac{u}{\Lambda^2}\right). \tag{13}
$$
For $d = D - 1 \ge 6$, define the rational bounds $c_-(D) \le c_+(D)$ by Table 1:

| $D$ | $d$ | $c_-(D)$ | $c_+(D)$ | Binding $\mathrm{O}(d)$ channels | $\alpha_4' M^4$ interval (Family I) |
|---:|---:|---:|---:|---|---|
| $7$ | $6$ | $-4$ | $20/3$ | $[2,2,2]$ / $[2,2]$ | $[-8\zeta(3),\, \frac{40}{3}\zeta(3)]$ |
| $8$ | $7$ | $-36/11$ | $8/3$ | $[2]$ / $[0]$ | $[-\frac{72}{11}\zeta(3),\, \frac{16}{3}\zeta(3)]$ |
| $9$ | $8$ | $-49/36$ | $21/20$ | $[2]$ / $[0]$ | $[-\frac{49}{18}\zeta(3),\, \frac{21}{10}\zeta(3)]$ |
| $10$ | $9$ | $-32/65$ | $32/55$ | $[2]$ / $[0]$ | $[-\frac{64}{65}\zeta(3),\, \frac{64}{55}\zeta(3)]$ |
| $11$ | $10$ | $0$ | $3/7$ | $[2]$ / $[0]$ | $[0,\, \frac{6}{7}\zeta(3)]$ |

For $M > 0$ and $c \in \mathbb{R}$, define **Family I**:
$$
\mathcal{M}_{\mathrm{I}}(p, h) := 8\pi G \big[\mathcal{R}^4(p, h)\, V_M(s, t, u) + c M^2 \mathcal{G}(p, h)\, F_M(s, t, u)\big] = \mathcal{M}_{\mathrm{EH}}(p, h) + 8\pi G \big[\mathcal{R}^4 + c M^2 \mathcal{G}\big] F_M(s, t, u). \tag{14}
$$
For $D \in \{7, 8, 9, 10\}$, integer $k \ge 2$, $\lambda \in (0, 1)$, $c_1 \in [c_-(D), c_+(D)]$, and $c_2 \in [k c_-(D), k c_+(D)]$ satisfying $\kappa_0 := (1 - \lambda) c_1 = -\lambda c_2$, define **Family II**:
$$
\begin{aligned}
\mathcal{M}_{\mathrm{II}}(p, h) &:= 8\pi G \big[(1 - \lambda)(\mathcal{R}^4 + c_1 M^2 \mathcal{G})\, V_M(s, t, u) + \lambda (\mathcal{R}^4 + c_2 M^2 \mathcal{G})\, V_{\sqrt{k} M}(s, t, u)\big] \\
&= \mathcal{M}_{\mathrm{EH}}(p, h) + 8\pi G\, \mathcal{R}^4 \big[(1 - \lambda) F_M + \lambda F_{\sqrt{k} M}\big] + 8\pi G\, \kappa_0 M^2 \mathcal{G} \big[F_M - F_{\sqrt{k} M}\big].
\end{aligned} \tag{15}
$$
(The second equality in (15) follows immediately from $(1 - \lambda) + \lambda = 1$ and $(1 - \lambda) c_1 + \lambda c_2 = 0$.)

**Theorem 3.1 (Main Theorem).** *Fix $G > 0$ and $M > 0$.*

*(a) Symmetries, analyticity, and low-energy expansion.* *For every $D \ge 7$, both $\mathcal{M}_{\mathrm{I}}$ and $\mathcal{M}_{\mathrm{II}}$ (the latter for $D \in \{7, 8, 9, 10\}$, or more generally for any $D \ge 7$ with integer $k \ge 2$ and real parameters satisfying $(1 - \lambda) c_1 = -\lambda c_2$) are $\mathrm{O}(1, D-1)$-invariant (parity-even), $S_4$-crossing-symmetric, invariant under linearized diffeomorphisms on all four legs, and real-analytic on the real locus away from poles. Their local-module coefficient functions satisfy $\mathcal{M}^{(8)} = \mathcal{M}^{(9)} = \mathcal{M}^{(10)} = 0$ (and in $D = 7$, $\mathcal{M}^{(11)} = \mathcal{M}^{(12)} = \mathcal{M}^{(13)} = 0$). Apart from the pure Einstein–Hilbert term $\mathcal{M}_{\mathrm{EH}}$, the scalar factors $F_M$ and $F_{\sqrt{k} M}$ are holomorphic on $\Omega_M := \{(s, t) \in \mathbb{C}^2 : s, t, u \notin M^2 \mathbb{Z}_{\ge 1}\}$, have only simple poles along $s, t, u \in M^2 \mathbb{Z}_{\ge 1}$ with polynomial residues and no simultaneous poles in two channels (and no tachyons or massless poles), and expand in homogeneous $S_3$-symmetric polynomials converging absolutely and uniformly on compact subsets of $\{|s|, |t|, |u| < M^2\}$ (with the bivariate monomial series in $(s, t)$ converging absolutely on $\{|s| + |t| < M^2\}$). Writing $\sigma_2 = s^2 + t^2 + u^2$, the low-energy expansion of $\mathcal{M}_{\mathrm{I}}$ is*
$$
\mathcal{M}_{\mathrm{I}} = \mathcal{M}_{\mathrm{EH}} + 8\pi G\, \frac{2\zeta(3) c}{M^4}\, \mathcal{G} + 8\pi G\, \frac{2\zeta(3)}{M^6}\, \mathcal{R}^4 + 8\pi G\, \frac{\zeta(5) c}{M^8}\, \sigma_2 \mathcal{G} + \cdots, \tag{16}
$$
*giving $\alpha_2 = \alpha_4 = 0$ and $\alpha_4' M^4 = 2\zeta(3) c$. For $\mathcal{M}_{\mathrm{II}}$, the leading contact is $8\pi G \alpha_4' \mathcal{G}$ with $\alpha_2 = \alpha_4 = 0$ and $\alpha_4' M^4 = 2\zeta(3)(1 - k^{-3}) \kappa_0$.*

*(b) Tree-level unitary factorization.*
- *For $D \in \{7, 8, 9, 10, 11\}$, $\mathcal{M}_{\mathrm{I}}$ obeys tree-level unitary factorization at all poles if and only if $c \in [c_-(D), c_+(D)]$. Specifically, for $c \in [c_-(D), c_+(D)]$, the massless poles at $s, t, u = 0$ factorize solely over the single $\mathrm{SO}(D-2)$ massless Einstein graviton (Lemma 2.2), and at every massive pole $s = n M^2$ ($n \in \mathbb{Z}_{\ge 1}$; and likewise in $t, u$ by $S_4$), the residue $\lim_{s \to n M^2} (n M^2 - s) \mathcal{M}_{\mathrm{I}}$ factorizes over a finite direct sum of positive-norm, unitary irreducible representations of $\mathrm{SO}(D-1)$ (assembled into real orthogonal $\mathrm{O}(D-1)$-representations, preserving parity and pairing conjugate chiral representations) with highest-weight first row $m_1 \le 2n + 2$, via local, polynomial, Lorentz-covariant, gauge-invariant, Bose-symmetric three-point vertices satisfying the Hermitian-Lagrangian reality condition. Conversely, for $c \notin [c_-(D), c_+(D)]$, the $s = M^2$ residue fails to be positive semidefinite on physical two-graviton states.*
- *For $D = 12$, the $s = M^2$ residue of $\mathcal{M}_{\mathrm{I}}$ is positive semidefinite if and only if $c \in [20/63, 5/13]$ (higher levels are left open). For every $D \ge 13$, there is no $c \in \mathbb{R}$ for which the $s = M^2$ residue of $\mathcal{M}_{\mathrm{I}}$ is positive semidefinite.*
- *For $D \in \{7, 8, 9, 10\}$, every $\mathcal{M}_{\mathrm{II}}$ with parameters as in (15) obeys the same tree-level unitary factorization at all massless and massive poles $s, t, u \in M^2 \mathbb{Z}_{\ge 0}$, with $m_1 \le 2n + 2$ at level $s = n M^2$.*

*(c) Causal high-energy boundedness and fixed-angle softness.* *For fixed (or uniformly bounded) TT polarization components in the standard CM scattering-plane transverse frame (Section 4.3), for every $T > 0$ and $\delta \in (0, 1/2]$, and all $t \in [-T M^2, 0)$ and $s \in \mathbb{C}$ satisfying $\operatorname{dist}(s/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$ and $\operatorname{dist}(u/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$:*
- *For $|s| \ge (4T + 4) M^2$, $|\mathcal{M}_{\mathrm{I}}(p, h)| \le C_1 \big[(M^2/|t|)(|s|/M^2)^{2 + 2t/M^2} + 1\big]$ and $|\mathcal{M}_{\mathrm{I}} - 8\pi G \mathcal{R}^4 V_M| \le C_1$ (uniformly also at $t = 0$, where the difference denotes the algebraically canceled expression $8\pi G c M^2 \mathcal{G} F_M$). In particular, $\mathcal{M}_{\mathrm{I}} = o(|s|^2)$ at every fixed $t < 0$.*
- *For $|s| \ge (4T + 4k) M^2$, $|\mathcal{M}_{\mathrm{II}}(p, h)| \le C_2 (M^2/|t|)(|s|/M^2)^{2 + 2t/(k M^2)}$ and $|\mathcal{M}_{\mathrm{II}} - \mathcal{M}_{\mathrm{II}}|_{\kappa_0=0}| \le C_2 (|s|/M^2)^{2t/(k M^2)}$ (uniformly also at $t = 0$, where the difference denotes the algebraically canceled expression $8\pi G \kappa_0 M^2 \mathcal{G}(F_M - F_{\sqrt{k} M})$).*
- *For both families, every dispersive sum rule of Regge spin $k_{\mathrm{R}} \ge 2$ in [2, Eqs. (A1)–(A2)] (and [2, Eq. (A4)] in $D = 7$) vanishes on the expanding pole-avoiding circles $|s + t/2| = (N + \frac{1}{2}) M^2 + t/2$ (for integers $N \ge 5T + 5k$ with $T \ge |t|/M^2$, taking $k = 1$ for Family I) as $N \to \infty$ for every fixed $t < 0$, and for any wavepacket $\Psi$ on $[0, p_{\max}]$ with $\int_0^{p_{\max}} |\Psi(p)| p^{-2}\, dp < \infty$, the smeared amplitude $\mathcal{M}_\Psi(s) := \int_0^{p_{\max}} \Psi(p)\, \mathcal{M}(s, -p^2)\, dp$ (cf. [2, Eq. (9)]) satisfies $\mathcal{M}_\Psi(s)/s^2 \to 0$ as $|s| \to \infty$ with $|\operatorname{Im} s| \ge \delta M^2$.*
- *At fixed angle $t = -\xi s$ with $\xi \in (0, 1)$, for $\operatorname{Re}(s) > 0$, $|s| \ge 2 k M^2 / \min(\xi, 1 - \xi)$ (taking $k = 1$ for $\mathcal{M}_{\mathrm{I}}$), and $\operatorname{dist}(s/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$, with $h(\xi) := -\xi \ln \xi - (1 - \xi) \ln(1 - \xi) > 0$,*
  $$
  |\mathcal{M}_{\mathrm{II}}(p, h)| \le C_3\, |s| \exp\!\left(-\frac{2 h(\xi) \operatorname{Re}(s)}{k M^2}\right), \tag{17}
  $$
  *while $|\mathcal{M}_{\mathrm{I}}(p, h)| \le C_3' \big[|s| \exp(-2 h(\xi) \operatorname{Re}(s)/M^2) + 1\big]$. Here $C_1, C_2$ depend only on $(D, G, M, T, \delta)$ and the family parameters (and polarization norm bound), and $C_3, C_3'$ depend on $\xi$ in place of $T$.*

*(d) Parameter range of Family II and arbitrary $\alpha_4'$.* *For $D \in \{7, 8, 9, 10\}$ and $k = 2, \lambda = 1/2, c_1 = -c_2 = c$, every $c \in [c_-(D), c_+(D)]$ is admissible in (15), giving $\alpha_4' M^4 = \frac{7}{8} \zeta(3) c$. For general $k \ge 2$, the admissible values of $\alpha_4' M^4$ in (15) form the closed interval*
$$
\left[-2\zeta(3)(1 - k^{-3}) \frac{k |c_-| c_+}{|c_-| + k c_+},\; 2\zeta(3)(1 - k^{-3}) \frac{k c_+ |c_-|}{c_+ + k |c_-|}\right], \tag{18}
$$
*whose union over $k \ge 2$ is the entire open interval $(2\zeta(3) c_-(D), 2\zeta(3) c_+(D))$. Moreover, for any fixed $c \in [c_-(D), c_+(D)] \setminus \{0\}$, choosing $c_1 = c$, $c_2 = -k |c_-|$ (if $c > 0$) or $c_2 = k c_+$ (if $c < 0$), and $\lambda = |c|/(|c| + |c_2|)$ yields $\mathcal{M}_{\mathrm{II}} - \mathcal{M}_{\mathrm{I}} \to 0$ uniformly on compact subsets of $\Omega_M$ (for bounded momenta and polarizations, with $\mathcal{M}_{\mathrm{EH}}$ algebraically canceled across $stu = 0$) as $k \to \infty$.*

**Corollary 3.2.** *For every $D \in \{7, 8, 9, 10\}$ and every nonzero $\alpha_4' \in \mathbb{R}$, choosing $c \in (c_-(D), c_+(D))$ of the same sign as $\alpha_4'$ and $M = (2\zeta(3) c / \alpha_4')^{1/4} > 0$ (or $M = (\frac{7}{8}\zeta(3) c / \alpha_4')^{1/4} > 0$ for Family II with $k = 2, \lambda = 1/2$) realizes $\alpha_4'$ in both Family I and Family II. For $D = 11$ and every $\alpha_4' > 0$, choosing $c \in (0, 3/7]$ and $M = (2\zeta(3) c / \alpha_4')^{1/4} > 0$ realizes $\alpha_4'$ in Family I.*

Theorem 3.1 is proved across Sections 4–7: part (a), part (c), and part (d) in Section 4; the $\mathrm{O}(d)$ decomposition of $\mathcal{R}^4 + c M^2 \mathcal{G}$ and the $s = M^2$ necessity/obstruction statements in Section 5; the all-level Gegenbauer positivity of $(R_n^{\mathrm{I}})^2$ in Section 6; and the complete $\mathrm{SO}(D-1)$ factorization of part (b) in Section 7.

---

## 4. Analyticity, Low-Energy Expansion, and High-Energy Bounds

Throughout Sections 4.1–4.2 we work in dimensionless variables $(\hat s, \hat t, \hat u)$ with $\hat u = -\hat s - \hat t$, and set $\Omega := \{(\hat s, \hat t) \in \mathbb{C}^2 : \hat s, \hat t, \hat u \notin \mathbb{Z}_{\ge 1}\}$. Define, for each $n \in \mathbb{Z}_{\ge 1}$,
$$
q_n(\hat t) := \frac{(\hat t + 1)_{n-1}}{n!} = \frac{1}{n!} \prod_{r=1}^{n-1} (\hat t + r), \qquad
R_n^{\mathrm{I}}(x) := q_n\!\left(-\frac{n}{2}(1 - x)\right) = \frac{1}{n!} \prod_{r=1}^{n-1} \left(\frac{n(x - 1)}{2} + r\right), \tag{19}
$$
with the empty product equal to $1$ for $n = 1$ (so $q_1 \equiv 1$, $R_1^{\mathrm{I}} \equiv 1$). Note that replacing $r$ by $n - r$ gives $R_n^{\mathrm{I}}(-x) = (-1)^{n-1} R_n^{\mathrm{I}}(x)$, so $(R_n^{\mathrm{I}}(x))^2$ is an even polynomial of degree $2n - 2$.

### 4.1. Analyticity, residues, absence of simultaneous poles, and low-energy expansion

**Proposition 4.1.**
1. *$F$ extends from $\Omega \setminus \{\hat s \hat t \hat u = 0\}$ to an $S_3$-symmetric holomorphic function on $\Omega$, satisfying $\overline{F(\hat s, \hat t, \hat u)} = F(\overline{\hat s}, \overline{\hat t}, \overline{\hat u})$.*
2. *For every $n \in \mathbb{Z}_{\ge 1}$, $F(\hat s, \hat t, \hat u) - \frac{q_n(\hat t)^2}{n - \hat s}$ extends holomorphically across $\{(\hat s, \hat t) : \hat s = n,\, \hat t \notin \mathbb{Z}_{\ge 1},\, \hat u \notin \mathbb{Z}_{\ge 1}\}$ (including $(n, 0)$ and $(n, -n)$). For every $n, m \in \mathbb{Z}_{\ge 1}$, $F(\hat s, \hat t, \hat u) - \frac{q_n(\hat t)^2}{n - \hat s} - \frac{q_m(\hat s)^2}{m - \hat t}$ extends holomorphically to a neighborhood of $(n, m)$. By $S_3$ symmetry, the analogous statement holds for all $(s, u)$ and $(t, u)$ intersections; no point has $\hat s, \hat t, \hat u$ all in $\mathbb{Z}_{\ge 1}$ since $\hat s + \hat t + \hat u = 0$.*
3. *On $U := \{(\hat s, \hat t) \in \mathbb{C}^2 : |\hat s| < 1,\, |\hat t| < 1,\, |\hat u| < 1\}$, $F$ expands as $\sum_{r=0}^\infty F_r(\hat s, \hat t, \hat u)$, where each $F_r$ is a real homogeneous $S_3$-symmetric polynomial of degree $r$, converging absolutely and uniformly on compact subsets of $U$ (and its bivariate monomial series in $(\hat s, \hat t)$ converges absolutely on $\{|\hat s| + |\hat t| < 1\}$), with*
   $$
   F(\hat s, \hat t, \hat u) = 2\zeta(3) + \zeta(5)(\hat s^2 + \hat t^2 + \hat u^2) + 2\zeta(3)^2 \hat s \hat t \hat u + \frac{1}{2}\zeta(7)(\hat s^2 + \hat t^2 + \hat u^2)^2 + \cdots. \tag{20}
   $$

*Proof.* (1) Since $1/\Gamma$ is entire and $\Gamma(1 - z)$ is holomorphic on $\mathbb{C} \setminus \mathbb{Z}_{\ge 1}$, $H$ in (12) is holomorphic on $\Omega$. For any $(0, \hat t) \in \Omega$, neither $\hat t$ nor $-\hat t$ lies in $\mathbb{Z}_{\ge 1}$, so $\Gamma(1 \pm \hat t)$ are finite and nonzero and $H(0, \hat t, -\hat t) = 1$. Writing $\tilde H(\hat s, \hat t) := H(\hat s, \hat t, -\hat s - \hat t)$, on any bidisk around $(0, \hat t_0)$ contained in $\Omega$, $H_1(\hat s, \hat t) := \int_0^1 (\partial_1 \tilde H)(\tau \hat s, \hat t)\, d\tau$ is holomorphic and equals $(H - 1)/\hat s$ for $\hat s \ne 0$, so $H_1$ extends holomorphically to $\Omega$. Next, for $(\hat s, 0) \in \Omega$ with $\hat s \ne 0$, $H(\hat s, 0, -\hat s) = 1$ gives $H_1(\hat s, 0) = 0$; by continuity $H_1(0, 0) = 0$ as well. The same integral division shows $H_2 := H_1 / \hat t$ extends holomorphically to $\Omega$. Finally, for $(\hat s, -\hat s) \in \Omega$ with $\hat s \ne 0$, $H(\hat s, -\hat s, 0) = 1$ gives $H_2(\hat s, -\hat s) = 0$, and by continuity $H_2(0, 0) = 0$; changing coordinates to $(\hat s, \hat u)$ and dividing by $\hat u$ shows $F = H_2 / \hat u$ extends holomorphically to $\Omega$. $S_3$ symmetry and Schwarz reflection follow from (12) and $\overline{\Gamma(z)} = \Gamma(\overline{z})$.

(2) Fix $n \in \mathbb{Z}_{\ge 1}$. Let $\Omega^{(n)} := \{(\hat s, \hat t) \in \mathbb{C}^2 : \hat s \notin \mathbb{Z}_{\ge 1} \setminus \{n\},\, \hat t \notin \mathbb{Z}_{\ge 1},\, \hat u \notin \mathbb{Z}_{\ge 1}\}$. Since $(n - \hat s)\Gamma(1 - \hat s)$ is holomorphic near $\hat s = n$, the function $(n - \hat s)(H - 1)$ is holomorphic on $\Omega^{(n)}$ and vanishes on $\hat t = 0$ (where $H = 1$ for $\hat s \ne n$, hence $(n - \hat s)(H - 1) = 0$ at $(n, 0)$ by continuity) and on $\hat u = 0$. Dividing sequentially by $\hat t$ and $\hat u$ (and by $\hat s$, which is nonzero near $n$) shows $(n - \hat s) F$ is holomorphic on $\Omega^{(n)} \cap \{|\hat s - n| < 1/2\}$. For $\hat t \notin \mathbb{Z}$, using $\Gamma(-\hat s) = \frac{(-1)^n}{n!(n - \hat s)} + O(1)$ as $\hat s \to n$ and $\Gamma(1 + n) = n!$, we obtain
$$
\lim_{\hat s \to n} (n - \hat s) F(\hat s, \hat t, -\hat s - \hat t) = \lim_{\hat s \to n} (n - \hat s) V(\hat s, \hat t, -\hat s - \hat t) = \frac{(-1)^{n+1}}{(n!)^2} \frac{\Gamma(\hat t + n)}{\Gamma(1 + \hat t)} \frac{\Gamma(-\hat t)}{\Gamma(1 - n - \hat t)}.
$$
By $\Gamma(z + 1) = z \Gamma(z)$, $\frac{\Gamma(\hat t + n)}{\Gamma(1 + \hat t)} = (\hat t + 1)_{n-1}$ and $\frac{\Gamma(-\hat t)}{\Gamma(1 - n - \hat t)} = \prod_{r=1}^{n-1} (-\hat t - r) = (-1)^{n-1} (\hat t + 1)_{n-1}$. Since $(-1)^{n+1}(-1)^{n-1} = +1$, the limit equals $q_n(\hat t)^2$ for all $\hat t \notin \mathbb{Z}$, and hence by continuity for all $(n, \hat t) \in \Omega^{(n)}$. Dividing $(n - \hat s) F - q_n(\hat t)^2$ by $(n - \hat s)$ proves the first claim.

Now fix $n, m \in \mathbb{Z}_{\ge 1}$ and take the bidisk $B = \{|\hat s - n| < 1/4,\, |\hat t - m| < 1/4\}$. On $B$, $\hat s, \hat t, \hat u$ are bounded away from $0$, $\operatorname{Re}(1 - \hat u) > n + m + 1/2 > 0$, $(n - \hat s)\Gamma(1 - \hat s)$ and $(m - \hat t)\Gamma(1 - \hat t)$ are holomorphic, and $1/\Gamma(1 + \hat u)$ is entire with a zero at $1 + \hat u = 1 - n - m \in \mathbb{Z}_{\le -1}$. Hence $g(\hat s, \hat t) := (n - \hat s)(m - \hat t) F(\hat s, \hat t, \hat u)$ is holomorphic on $B$ and satisfies $g(n, m) = 0$. By the first claim and $S_3$ symmetry, $g(n, \hat t) = (m - \hat t) q_n(\hat t)^2$ for $\hat t \ne m$ (and at $\hat t = m$, both vanish), and $g(\hat s, m) = (n - \hat s) q_m(\hat s)^2$ for all $\hat s$ in $B$. Therefore $\tilde g(\hat s, \hat t) := g(\hat s, \hat t) - (m - \hat t) q_n(\hat t)^2 - (n - \hat s) q_m(\hat s)^2$ is holomorphic on $B$ and vanishes on both $\{\hat s = n\}$ and $\{\hat t = m\}$. Dividing sequentially by $(n - \hat s)$ and $(m - \hat t)$ yields holomorphicity of $F - \frac{q_n(\hat t)^2}{n - \hat s} - \frac{q_m(\hat s)^2}{m - \hat t}$ on $B$.

(3) Since $U \subset \Omega$ is a balanced open domain ($\zeta U \subset U$ for all $|\zeta| \le 1$), for any compact $K \subset U$ there exists $\rho > 1$ such that $K_\rho := \{\zeta x : |\zeta| \le \rho,\, x \in K\} \subset U$; applying Cauchy's integral formula to $\zeta \mapsto F(\zeta \hat s, \zeta \hat t, \zeta \hat u)$ on $|\zeta| = \rho$ yields $F = \sum_{r=0}^\infty F_r$ with $\sup_K |F_r| \le \rho^{-r} \sup_{K_\rho} |F|$, where each $F_r$ is a real homogeneous $S_3$-symmetric polynomial of degree $r$. On the complete Reinhardt domain $\{|\hat s| + |\hat t| < 1\} \subset U$, every point lies in a closed polydisk $\{|\hat s| \le r_1, |\hat t| \le r_2\} \subset U$, so the bivariate monomial Taylor series converges absolutely. From the Weierstrass product of $\Gamma(1 + z)$, $\ln \Gamma(1 + z) = -\gamma z + \sum_{m=2}^\infty \frac{(-1)^m \zeta(m)}{m} z^m$ for $|z| < 1$, whence $\ln[\Gamma(1 - z)/\Gamma(1 + z)] = 2\gamma z + 2 \sum_{r=1}^\infty \frac{\zeta(2r+1)}{2r+1} z^{2r+1}$. Summing over $z \in \{\hat s, \hat t, \hat u\}$ cancels $2\gamma(\hat s + \hat t + \hat u) = 0$ and gives
$$
\ln H(\hat s, \hat t, \hat u) = 2 \sum_{r=1}^\infty \frac{\zeta(2r+1)}{2r+1} (\hat s^{2r+1} + \hat t^{2r+1} + \hat u^{2r+1}) \qquad ((\hat s, \hat t) \in U).
$$
Writing $\hat\sigma_2 = \hat s^2 + \hat t^2 + \hat u^2$ and $\hat\sigma_3 = \hat s \hat t \hat u$, on $\hat s + \hat t + \hat u = 0$ we have $\hat s^3 + \hat t^3 + \hat u^3 = 3 \hat\sigma_3$, $\hat s^5 + \hat t^5 + \hat u^5 = \frac{5}{2} \hat\sigma_3 \hat\sigma_2$, and $\hat s^7 + \hat t^7 + \hat u^7 = \frac{7}{4} \hat\sigma_3 \hat\sigma_2^2$. Substituting into $(e^{\ln H} - 1)/\hat\sigma_3$ yields (20) (checked in `verify.py` `[6]`). $\square$

Restoring $M$ via (13), for any $\Lambda > 0$ and $m \in \mathbb{Z}_{\ge 1}$, near $s = m \Lambda^2$ we have
$$
\lim_{s \to m \Lambda^2} (m \Lambda^2 - s)\, F_\Lambda(s, t, u) = \Lambda^{-4}\, q_m\!\left(\frac{t}{\Lambda^2}\right)^2 = \Lambda^{-4} \big(R_m^{\mathrm{I}}(x_t)\big)^2, \qquad x_t := 1 + \frac{2t}{s}. \tag{21}
$$
Since $F_M(0, 0, 0) = 2\zeta(3) M^{-6}$ and $F_{\sqrt{k} M}(0, 0, 0) = 2\zeta(3) k^{-3} M^{-6}$, inserting (20) into (14) and (15) proves (16) and all of Theorem 3.1(a) (noting that in $D = 7$ the 29 parity-even generators have no linear relations and the three extra permutation multiplets of [2, Eq. (A3)] (one singlet $\mathcal{M}^{(13)}$ and two triplets $\mathcal{M}^{(11)}, \mathcal{M}^{(12)}$, i.e., seven generators) are parity-odd, so $\mathcal{M}^{(11)} = \mathcal{M}^{(12)} = \mathcal{M}^{(13)} = 0$). Also, in (14) and (15), $\mathcal{M}_{\mathrm{EH}}$ and $F_\Lambda$ are separated additively, so there is no simultaneous pole between a massless and a massive channel.

### 4.2. Complex-plane Regge and fixed-angle bounds for $V$

**Lemma 4.2 (Trigonometric bound).** *For every $\delta \in (0, 1/2]$ and every $z = x + i y \in \mathbb{C}$ with $\operatorname{dist}(z, \mathbb{Z}) \ge \delta$, we have $|\sin(\pi z)| \ge 2\delta$ and $|\cot(\pi z)|^2 \le 1 + (4\delta^2)^{-1}$.*

*Proof.* Let $d_x = \operatorname{dist}(x, \mathbb{Z}) \in [0, 1/2]$. By concavity of $\sin$ on $[0, \pi/2]$, $|\sin(\pi x)| = \sin(\pi d_x) \ge 2 d_x$, and $|\sinh(\pi y)| \ge \pi |y| \ge 2 |y|$. Thus $|\sin(\pi z)|^2 = \sin^2(\pi x) + \sinh^2(\pi y) \ge 4(d_x^2 + y^2) = 4 \operatorname{dist}(z, \mathbb{Z})^2 \ge 4 \delta^2$. Since $|\cos(\pi z)|^2 - |\sin(\pi z)|^2 = \cos^2(\pi x) - \sin^2(\pi x) = \cos(2\pi x) \le 1$, dividing by $|\sin(\pi z)|^2$ gives $|\cot(\pi z)|^2 \le 1 + (4\delta^2)^{-1}$. $\square$

**Proposition 4.3 (Regge and fixed-angle bounds for $V$).**
1. *For every $T > 0$ and $\delta \in (0, 1/2]$, there exists $A_{T, \delta} > 0$ such that for all $\hat t \in [-T, 0]$ and all $\hat s \in \mathbb{C}$ with $|\hat s| \ge 4T + 4$, $\operatorname{dist}(\hat s, \mathbb{Z}_{\ge 1}) \ge \delta$, and $\operatorname{dist}(\hat u, \mathbb{Z}_{\ge 1}) \ge \delta$ (interpreting $(-\hat t) V$ at $\hat t = 0$ as its continuous limit $\hat s^{-2}$),*
   $$
   |(-\hat t)\, V(\hat s, \hat t, \hat u)| \le A_{T, \delta}\, |\hat s|^{2\hat t - 2}, \qquad
   |\hat s \hat t \hat u\, F(\hat s, \hat t, \hat u)| \le \frac{3}{2} A_{T, \delta}\, |\hat s|^{2\hat t} + 1. \tag{22}
   $$
2. *For every $\xi \in (0, 1)$ and $\delta \in (0, 1/2]$, there exists $B_{\xi, \delta} > 0$ such that for all $\hat s \in \mathbb{C}$ with $\operatorname{Re}(\hat s) > 0$, $|\hat s| \ge 2/\min(\xi, 1 - \xi)$, and $\operatorname{dist}(\hat s, \mathbb{Z}_{\ge 1}) \ge \delta$,*
   $$
   |V(\hat s, -\xi \hat s, -(1 - \xi)\hat s)| \le B_{\xi, \delta}\, |\hat s|^{-3} \exp\!\big(-2 h(\xi) \operatorname{Re}(\hat s)\big), \tag{23}
   $$
   *where $h(\xi) = -\xi \ln \xi - (1 - \xi) \ln(1 - \xi) > 0$.*

*Proof.* (1) First prove a bound $A'_{T, \delta} |\hat s|^{2\hat t - 2}$ assuming $\operatorname{Re}(\hat s) \ge -\hat t/2 \ge 0$, $|\hat s| \ge 2|\hat t| + 2$, and $\operatorname{dist}(\hat s, \mathbb{Z}_{\ge 1}) \ge \delta$. Since $\operatorname{Re}(\hat s) \ge 0$ and $|\hat s| \ge 2$, we have $|\hat s - 0| \ge 2$ and $|\hat s - m| \ge 1$ for all $m \in \mathbb{Z}_{\le -1}$, so $\operatorname{dist}(\hat s, \mathbb{Z}) \ge \delta$. Applying Euler's reflection formula $\Gamma(-\hat s) = -\pi / [\sin(\pi \hat s)\Gamma(1 + \hat s)]$ and $1/\Gamma(1 - \hat s - \hat t) = \sin(\pi(\hat s + \hat t))\Gamma(\hat s + \hat t)/\pi$ to (12), together with $(-\hat t)\Gamma(-\hat t) = \Gamma(1 - \hat t)$, gives
$$
(-\hat t)\, V(\hat s, \hat t, \hat u) = \frac{\Gamma(1 - \hat t)}{\Gamma(1 + \hat t)}\, \frac{\sin(\pi(\hat s + \hat t))}{\sin(\pi \hat s)} \left(\frac{\Gamma(\hat s + \hat t)}{\Gamma(1 + \hat s)}\right)^2.
$$
(This remains valid at $\hat t \in \mathbb{Z}_{\le -1}$, where $1/\Gamma(1 + \hat t) = 0$ and both sides vanish, and at $\hat t = 0$, where it equals $\hat s^{-2}$.) On $[-T, 0]$, $\Gamma(1 - \hat t)$ and the entire function $1/\Gamma(1 + \hat t)$ are continuous, hence bounded by a constant $K_T$. Since $\hat t \in \mathbb{R}$, $\sin(\pi(\hat s + \hat t))/\sin(\pi \hat s) = \cos(\pi \hat t) + \sin(\pi \hat t)\cot(\pi \hat s)$, which has modulus at most $1 + \sqrt{1 + (4\delta^2)^{-1}}$ by Lemma 4.2.

Next, $|\arg \hat s| \le \pi/2$, $|\hat t / \hat s| \le 1/2$, and $|1/\hat s| \le 1/2$. For any $|w| \le 1/2$, $|\arg(1 + w)| \le \arcsin(1/2) = \pi/6$ and $|\ln(1 + w) - w| \le \sum_{r=2}^\infty |w|^r / r \le |w|^2$ (principal branch). Hence $|\arg \hat s + \arg(1 + \hat t/\hat s)| \le 2\pi/3 < \pi$, so $\ln(\hat s + \hat t) = \ln \hat s + \ln(1 + \hat t/\hat s)$ with no branch-cut jump, $|\arg(\hat s + \hat t)| \le 2\pi/3$, and $|\hat s + \hat t| \ge |\hat s|/2 + 1 \ge 2$; similarly $|\arg(1 + \hat s)| \le \pi/2$, $|1 + \hat s| \ge 2$, and $\ln(1 + \hat s) = \ln \hat s + \ln(1 + 1/\hat s)$. By Stirling's formula, $\ln \Gamma(w) = (w - \frac{1}{2})\ln w - w + \frac{1}{2}\ln(2\pi) + O(|w|^{-1})$ uniformly on $\{|\arg w| \le 2\pi/3,\, |w| \ge 1\}$. Subtracting at $w = \hat s + \hat t$ and $w = 1 + \hat s$ gives
$$
\ln \Gamma(\hat s + \hat t) - \ln \Gamma(1 + \hat s) = (\hat t - 1)\ln \hat s + \left(\hat s + \hat t - \frac{1}{2}\right)\ln\!\left(1 + \frac{\hat t}{\hat s}\right) - \left(\hat s + \frac{1}{2}\right)\ln\!\left(1 + \frac{1}{\hat s}\right) - (\hat t - 1) + O(|\hat s|^{-1}).
$$
Using $\ln(1 + w) = w + O(|w|^2)$, the $\hat s \cdot (\hat t/\hat s) - \hat s \cdot (1/\hat s)$ cancels $-(\hat t - 1)$, leaving $(\hat t - 1)\ln \hat s + R(\hat s, \hat t)$ with $|R(\hat s, \hat t)| \le K'_T$ uniformly for $\hat t \in [-T, 0]$ and $|\hat s| \ge 2|\hat t| + 2$. Since $\hat t \in \mathbb{R}$, taking real parts and exponentiating gives $|\Gamma(\hat s + \hat t)/\Gamma(1 + \hat s)|^2 \le e^{2 K'_T} |\hat s|^{2\hat t - 2}$, yielding $A'_{T, \delta}$.

Now suppose $|\hat s| \ge 4T + 4$. If $\operatorname{Re}(\hat s) \ge -\hat t/2$, the bound holds with $A'_{T, \delta}$. If $\operatorname{Re}(\hat s) < -\hat t/2$, then $\operatorname{Re}(\hat u) = -\operatorname{Re}(\hat s) - \hat t > -\hat t/2$, $|\hat u| = |\hat s + \hat t| \ge |\hat s| - T \ge 3T + 4 \ge 2|\hat t| + 2$, and $|\hat u| \ge |\hat s|/2$. By $V(\hat s, \hat t, \hat u) = V(\hat u, \hat t, \hat s)$ and $2\hat t - 2 \le 0$, we obtain $|(-\hat t) V| \le A'_{T, \delta} |\hat u|^{2\hat t - 2} \le 2^{2 + 2T} A'_{T, \delta} |\hat s|^{2\hat t - 2}$. Setting $A_{T, \delta} := 2^{2 + 2T} A'_{T, \delta}$ gives the first bound in (22). For the second, $\hat s \hat t \hat u F = \hat s \hat t \hat u V - 1$ and $|\hat u| \le |\hat s| + T \le \frac{3}{2} |\hat s|$, so $|\hat s \hat t \hat u F| \le |\hat s| |\hat u| |(-\hat t) V| + 1 \le \frac{3}{2} A_{T, \delta} |\hat s|^{2\hat t} + 1$ (and at $\hat t = 0$, $\hat s \hat t \hat u F = 0 \le 1$).

(2) Since $\operatorname{Re}(\hat s) > 0$ and $|\hat s| \ge 2/\min(\xi, 1 - \xi) \ge 4$, we have $\operatorname{dist}(\hat s, \mathbb{Z}) \ge \delta$. Applying Euler's reflection formula to $\Gamma(-\hat s)$, $1/\Gamma(1 - \xi \hat s)$, and $1/\Gamma(1 - (1 - \xi)\hat s)$ in (12) yields
$$
V(\hat s, -\xi \hat s, -(1 - \xi)\hat s) = \frac{1}{\pi}\, \frac{\sin(\pi \xi \hat s)\sin(\pi(1 - \xi)\hat s)}{\sin(\pi \hat s)} \left(\frac{\Gamma(\xi \hat s)\Gamma((1 - \xi)\hat s)}{\hat s\, \Gamma(\hat s)}\right)^2.
$$
Write $\hat s = x + i y$. Since $|\sin(\pi w)| \le e^{\pi |\operatorname{Im} w|}$, the numerator has modulus at most $e^{\pi \xi |y|} e^{\pi(1 - \xi)|y|} = e^{\pi |y|}$. If $|y| \ge 1$, $|\sin(\pi \hat s)| \ge \sinh(\pi |y|) = \frac{1}{2}(1 - e^{-2\pi |y|}) e^{\pi |y|} \ge \frac{1}{4} e^{\pi |y|}$; if $|y| < 1$, $|\sin(\pi \hat s)| \ge 2\delta$ by Lemma 4.2 and $e^{\pi |y|} < e^\pi$. Thus the trigonometric ratio is bounded by $\max(4, e^\pi/(2\delta))$. Since $\xi \hat s$, $(1 - \xi)\hat s$, and $\hat s$ all lie in $\{|\arg w| < \pi/2,\, |w| \ge 2\}$, Stirling's formula gives
$$
\ln \Gamma(\xi \hat s) + \ln \Gamma((1 - \xi)\hat s) - \ln \hat s - \ln \Gamma(\hat s) = -h(\xi) \hat s - \frac{3}{2} \ln \hat s - \frac{1}{2}\ln\big(\xi(1 - \xi)\big) + \frac{1}{2}\ln(2\pi) + O_\xi(|\hat s|^{-1}).
$$
Taking real parts, exponentiating, and squaring gives (23). $\square$

### 4.3. Polarization bounds, sum rules, smeared bound, and Family II range

Let $(e_0, u_1, u_2, \dots, u_d)$ be the standard orthonormal basis of $\mathbb{R}^{1,d}$. In the $1, 2 \to 4, 3$ CM frame (so $t = 0$ is forward scattering, matching [2]), for $s \in \mathbb{C} \setminus \{0\}$ and $t \in \mathbb{C}$, put $\omega = \sqrt{s}/2$, $x_t = 1 + 2t/s$, and $y_t = \sqrt{1 - x_t^2}$ (so $y_t^2 = 1 - (1 + 2t/s)^2 = 4tu/s^2$). Set $n = u_1$, $m = x_t u_1 + y_t u_2$, and
$$
p_1 = -\omega(e_0 + n), \quad p_2 = -\omega(e_0 - n), \quad p_3 = \omega(e_0 - m), \quad p_4 = \omega(e_0 + m). \tag{24}
$$
One checks from (1) that $p_i^2 = 0$, $\sum p_i = 0$, $-(p_1 + p_2)^2 = 4\omega^2 = s$, and $-(p_2 + p_3)^2 = -\omega^2 (m - n) \cdot (m - n) = -2\omega^2(1 - x_t) = t$. The standard $\mathbb{C}$-orthonormal transverse frames are $\mathcal{F}_n = (u_2, u_3, \dots, u_d)$ for legs $1, 2$ and $\mathcal{F}_m = (-y_t u_1 + x_t u_2, u_3, \dots, u_d)$ for legs $3, 4$. Whenever $|t| \le |s|/2$ (which holds for $|s| \ge (4T + 4) M^2$ and $t \in [-T M^2, 0]$) or $t = -\xi s$ with $\xi \in (0, 1)$, we have $|x_t| \le 2$ and $|y_t| \le \sqrt{5}$, so every vector in $\mathcal{F}_n \cup \mathcal{F}_m$ has Euclidean norm at most $3$. Hence for any TT tensors $h_i$ whose coefficient matrices in $\mathcal{F}_n, \mathcal{F}_m$ have Frobenius norm at most $1$ (and for real $s > 0$, $t \in [-s, 0]$, this is literally any unit-norm spatial TT polarization, by $\mathrm{O}(d)$-invariance):
- Every component of $p_i$ is $O(|s|^{1/2})$ and every component of $h_i$ is $O(1)$, so $|\mathcal{R}^4(p, h)| \le K_d |s|^4$ for a constant $K_d$ depending only on $d$.
- In (24), $p_1 \wedge p_2 \wedge p_3 = (-2\omega^2 e_0 \wedge u_1) \wedge (-\omega y_t u_2) = 2\omega^3 y_t\, e_0 \wedge u_1 \wedge u_2$. Because $e_0, u_1, u_2$ are saturated in both upper and lower indices of (7), all components of $h_i$ along $e_0, u_1, u_2$ drop out, and since $\eta_{00}\eta_{11}\eta_{22} (2\omega^3 y_t)^2 = -4 (s^3/64)(4tu/s^2) = -stu/4$,
  $$
  \mathcal{G}(p, h) = -\frac{stu}{4}\, \delta^{a_1 a_2 a_3 a_4}_{b_1 b_2 b_3 b_4}\, h_{1,a_1}{}^{b_1} h_{2,a_2}{}^{b_2} h_{3,a_3}{}^{b_3} h_{4,a_4}{}^{b_4} \qquad (a_r, b_r \in \{3, \dots, d\}). \tag{25}
  $$
  Therefore $|\mathcal{G}(p, h)| \le K'_d |stu|$ uniformly for all such $s, t$.

Combining $|\mathcal{R}^4| \le K_d |s|^4$ and (25) with Proposition 4.3 immediately gives the bounds of Theorem 3.1(c):
- For Family I, with $\hat s = s/M^2$, $\hat t = t/M^2 \in [-T, 0)$, $|\mathcal{R}^4 V_M| \le K_d M^2 (|\hat t|)^{-1} A_{T, \delta} |\hat s|^{2 + 2\hat t}$, and $|M^2 \mathcal{G} F_M| \le K'_d M^2 |\hat s \hat t \hat u F| \le K'_d M^2 (\frac{3}{2} A_{T, \delta} + 1)$ (since $|\hat s| \ge 4 > 1$ and $\hat t \le 0$).
- For Family II, if $|s| \ge (4T + 4k) M^2$ and $\operatorname{dist}(s/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$, then $|s/(kM^2)| \ge 4(T/k) + 4$ and $\operatorname{dist}(s/(kM^2), \mathbb{Z}_{\ge 1}) = k^{-1} \operatorname{dist}(s/M^2, k \mathbb{Z}_{\ge 1}) \ge \delta/k$ (and similarly for $u$). Applying (22) to both $V_M$ and $V_{\sqrt{k} M}$, and noting $|\hat s|^{2\hat t} \le |\hat s|^{2\hat t / k}$ for $|\hat s| \ge 1, \hat t \le 0, k \ge 2$, gives $|M^2 \mathcal{G} (F_M - F_{\sqrt{k} M})| = |M^2 \mathcal{G} (V_M - V_{\sqrt{k} M})| \le C |\hat s|^{2\hat t / k}$ for $t < 0$ (using $|stu V_M| \le \frac{3}{2} A_{T, \delta} |\hat s|^{2\hat t}$ and likewise for $V_{\sqrt{k} M}$; at $t = 0$, $\mathcal{G} = 0$ so the left-hand side vanishes), and since $1 \le T / |\hat t|$ and $|\hat s|^{2\hat t/k} \le |\hat s|^{2 + 2\hat t/k}$, we obtain $|\mathcal{M}_{\mathrm{II}}| \le C_2 (M^2/|t|) |\hat s|^{2 + 2\hat t/k}$.
- At fixed angle $t = -\xi s$, applying (23) to $V_M$ (with $\delta$) and $V_{\sqrt{k} M}$ (with $\delta/k$), together with $|\mathcal{R}^4| \le K_d |s|^4$, $|\mathcal{G}| \le K'_d \xi(1 - \xi) |s|^3$, and $\exp(-2 h(\xi) \operatorname{Re}(s)/M^2) \le \exp(-2 h(\xi) \operatorname{Re}(s)/(kM^2))$, yields (17) (and for Family I, $|M^2 \mathcal{G} / (stu)| \le K'_d M^2$ gives the $+1$ term). In particular, $\mathcal{M}_{\mathrm{II}}$ decays exponentially as $s \to +\infty$ along the real axis (away from poles) and in every sector $|\arg s| \le \pi/2 - \epsilon$ ($\epsilon > 0$).

**Pole-avoiding circles and dispersive sum rules.** Fix $t \in [-T M^2, 0)$ (write $\hat t = t/M^2 \in [-T, 0)$) and an integer $N \ge 5T + 5k$ (taking $k = 1$ for Family I). Consider the circle $\Gamma_N := \{\hat s = -\hat t/2 + z : |z| = R_N\}$ with $R_N := N + \frac{1}{2} + \frac{\hat t}{2}$. On $\Gamma_N$, $|\hat s| \ge R_N - |\hat t|/2 = N + \frac{1}{2} - |\hat t| > 4T + 4k$. If $\operatorname{Re}(z) \ge 0$ (i.e., $\operatorname{Re}(\hat s) \ge -\hat t/2$), then for every $m \in \mathbb{Z}_{\ge 1}$: when $m + \hat t/2 \ge 0$, $|\hat s - m| = |z - (m + \hat t/2)| \ge |R_N - (m + \hat t/2)| = |N + \frac{1}{2} - m| \ge \frac{1}{2}$; when $m + \hat t/2 < 0$, $\operatorname{Re}(z) \ge 0$ gives $|z - (m + \hat t/2)| \ge |z| = R_N > \frac{1}{2}$. Thus $\operatorname{dist}(\hat s, \mathbb{Z}_{\ge 1}) \ge \frac{1}{2}$. If $\operatorname{Re}(z) < 0$, then $\hat u = -\hat t/2 - z$ has $\operatorname{Re}(-z) > 0$, so by the same estimate $\operatorname{dist}(\hat u, \mathbb{Z}_{\ge 1}) \ge \frac{1}{2}$. (The proof of Proposition 4.3(1) uses only $\operatorname{dist}(\hat s, \mathbb{Z}_{\ge 1}) \ge \delta$ when $\operatorname{Re}(\hat s) \ge -\hat t/2$, and only $\operatorname{dist}(\hat u, \mathbb{Z}_{\ge 1}) \ge \delta$ when $\operatorname{Re}(\hat s) < -\hat t/2$.) Therefore, on $\Gamma_N$, $|V_M| = O(R_N^{-2 + 2\hat t})$, $|V_{\sqrt{k} M}| = O(R_N^{-2 + 2\hat t/k})$, and $|F_M| = O(R_N^{-2})$.

In the local-module basis [2, Eq. (8)], $\mathcal{M}^{(2)}, \dots, \mathcal{M}^{(7)}$ are constant multiples of the $S_3$-symmetric function $V_M$ (or $(1 - \lambda) V_M + \lambda V_{\sqrt{k} M}$), so they are $O(R_N^{-2 - 2\eta_t})$ with $\eta_t := |t|/(k M^2) > 0$, and all antisymmetric combinations $\mathcal{M}^{(i)-}(s, t)$, $\mathcal{M}^{(5)-}(s, u)$, and $\mathcal{M}^{(5)-}(t, u)$ vanish identically; $\mathcal{M}^{(8)} = \mathcal{M}^{(9)} = \mathcal{M}^{(10)} = 0$ (and $\mathcal{M}^{(11,12,13)} = 0$ in $D = 7$, so [2, Eq. (A4)] vanishes identically); and $\mathcal{M}^{(1)} = O(R_N^{-2})$ for Family I (and $O(R_N^{-2 - 2\eta_t})$ for Family II). In [2, Eq. (A1)] (even $k_{\mathrm{R}} \ge 2$), the slowest-decaying integrands are $(s - u) \mathcal{M}^{(i)} / (-su)^{(k_{\mathrm{R}} - 2)/2} = O(R_N^{1 - k_{\mathrm{R}} - 2\eta_t}) \le O(R_N^{-1 - 2\eta_t})$ for $i \in \{2, \dots, 7\}$, and $(s - u) \mathcal{M}^{(1)} / (-su)^{k_{\mathrm{R}}/2} = O(R_N^{-1 - k_{\mathrm{R}}}) \le O(R_N^{-3})$. In [2, Eq. (A2)] (odd $k_{\mathrm{R}} \ge 3$), the nonvanishing integrands are at most $(s - u) \mathcal{M}^{(i)+} / (-su)^{(k_{\mathrm{R}} - 1)/2} = O(R_N^{-k_{\mathrm{R}} - 2\eta_t}) \le O(R_N^{-3 - 2\eta_t})$ (note that [2, Eq. (A2)] prints the denominator of $\mathcal{M}^{(4,7)+}(s, t)$ as $(-su)\frac{k_{\mathrm{R}} - 1}{2}$ without a superscript; even read literally, the integrand is $O(R_N^{-3 - 2\eta_t})$ and its contour integral vanishes as $N \to \infty$). Multiplying by the circumference $2\pi R_N M^2$, every contour integral tends to $0$ as $N \to \infty$.

As an explicit illustration, for $\hat t = -\hat p^2$ with $\hat p^2 \in (0, 1)$, the poles of $(\hat s - \hat u) F(\hat s, -\hat p^2, \hat u)/(-\hat s \hat u)$ inside $\Gamma_N$ are all simple and disjoint: $\hat s = 0$ and $\hat s = \hat p^2$ (each with residue $+F(0, -\hat p^2, \hat p^2)$), and $\hat s = n$ and $\hat s = \hat p^2 - n$ for $1 \le n \le N$ (each with residue $-\frac{2n - \hat p^2}{n(n - \hat p^2)} q_n(-\hat p^2)^2$). Letting $N \to \infty$ gives
$$
\sum_{n=1}^\infty \frac{2n - \hat p^2}{n(n - \hat p^2)}\, q_n(-\hat p^2)^2 = F(0, -\hat p^2, \hat p^2) = -\frac{\psi(1 - \hat p^2) + \psi(1 + \hat p^2) - 2\psi(1)}{\hat p^4}, \tag{26}
$$
where $\psi = \Gamma'/\Gamma$ and the second equality comes from differentiating $\ln H(\hat s, -\hat p^2, \hat p^2 - \hat s)$ at $\hat s = 0$ and dividing by $\hat t \hat u = -\hat p^4$ (as $\hat p \to 0^+$, both sides converge to $\sum_{n=1}^\infty 2/n^3 = 2\zeta(3)$). Similarly, integrating $(\hat s - \hat u) V(\hat s, -\hat p^2, \hat u)/(4\pi i)$ around $\Gamma_N$ gives $\sum_{n=1}^\infty (2n - \hat p^2) q_n(-\hat p^2)^2 = 1/\hat p^2$. Both identities are cross-checked at $\hat p^2 = 1/2$ (where (26) equals $16 \ln 2 - 8$) in `verify.py` `[6]`.

**Smeared Regge bound.** For $\Psi$ on $[0, p_{\max}]$ with $\int_0^{p_{\max}} |\Psi(p)| p^{-2}\, dp < \infty$, define $\mathcal{M}_\Psi(s) := \int_0^{p_{\max}} \Psi(p)\, \mathcal{M}(s, -p^2)\, dp$ (cf. [2, Eq. (9)]) and set $T = p_{\max}^2 / M^2$ (if $p_{\max} = 0$, $\mathcal{M}_\Psi \equiv 0$). Whenever $|\operatorname{Im} s| \ge \delta M^2$, both $\operatorname{dist}(s/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$ and $\operatorname{dist}(u/M^2, \mathbb{Z}_{\ge 1}) \ge \delta$ hold uniformly for all $p \in [0, p_{\max}]$ (since $\operatorname{Im} u = -\operatorname{Im} s$). For $|s| \ge (4T + 4k) M^2$, $|\Psi(p) \mathcal{M}(s, -p^2)| / |s|^2 \le C |\Psi(p)| [p^{-2} (|s|/M^2)^{-2 p^2 / (k M^2)} + |s|^{-2}] \le C' |\Psi(p)| p^{-2} \in L^1(0, p_{\max})$, and the integrand tends to $0$ pointwise for every $p \in (0, p_{\max}]$. By dominated convergence, $\mathcal{M}_\Psi(s)/s^2 \to 0$ as $|s| \to \infty$ with $|\operatorname{Im} s| \ge \delta M^2$. (Note that the stronger nonperturbative bound $|\mathcal{M}_\Psi(s)| \le C |s|$ of [2, Eq. (10)] is not satisfied by tree-level Type II Virasoro–Shapiro itself either, because near $p = 0$ the tree-level graviton Regge pole gives $s^2 / (\ln s)^{(D-4)/2}$ for $\Psi(p) \sim p^{D-3}$; meanwhile the Lovelock shift alone satisfies $|\Delta \mathcal{M}_\Psi(s)| = O(1)$.)

**Proof of Theorem 3.1(d).** Write $c_- = c_-(D) < 0 < c_+ = c_+(D)$ for $D \in \{7, 8, 9, 10\}$ (assuming Table 1, proved in Section 5). From Table 1, $|c_-| < 2 c_+$ and $c_+ < 2 |c_-|$ in all four dimensions ($D = 7$: $4 < 40/3$, $20/3 < 8$; $D = 8$: $36/11 < 16/3$, $8/3 < 72/11$; $D = 9$: $49/36 < 21/10$, $21/20 < 49/18$; $D = 10$: $32/65 < 64/55$, $32/55 < 64/65$). Hence for $k = 2, \lambda = 1/2$, any $c \in [c_-, c_+]$ satisfies $c_2 = -c \in [2 c_-, 2 c_+]$, with $\kappa_0 = c/2$ and $\alpha_4' M^4 = 2\zeta(3)(1 - 1/8)(c/2) = \frac{7}{8}\zeta(3) c$.

For general $k \ge 2$ and $\lambda \in (0, 1)$, the constraints $c_1 = \kappa_0/(1 - \lambda) \in [c_-, c_+]$ and $c_2 = -\kappa_0/\lambda \in [k c_-, k c_+]$ are equivalent to
$$
-\min\!\big((1 - \lambda)|c_-|,\, \lambda k c_+\big) \le \kappa_0 \le \min\!\big((1 - \lambda) c_+,\, \lambda k |c_-|\big).
$$
The upper bound is maximized uniquely at $(1 - \lambda) c_+ = \lambda k |c_-|$, i.e., $\lambda = c_+ / (c_+ + k |c_-|) \in (0, 1)$, giving $\kappa_0 = k c_+ |c_-| / (c_+ + k |c_-|)$; the lower bound is minimized at $\lambda = |c_-| / (|c_-| + k c_+) \in (0, 1)$, giving $\kappa_0 = -k |c_-| c_+ / (|c_-| + k c_+)$. Scaling $\kappa_0$ toward $0$ at the same $\lambda$ attains every intermediate value, proving (18). As $k \to \infty$, both endpoints lie strictly inside $(2\zeta(3) c_-, 2\zeta(3) c_+)$ and converge to $2\zeta(3) c_-$ and $2\zeta(3) c_+$, so the union over $k \ge 2$ is the entire open interval. Finally, for fixed $c \in [c_-, c_+] \setminus \{0\}$ and any compact $K \subset \Omega_M$, for $k$ large enough that $\sup_K \max(|s|, |t|, |u|) \le \frac{1}{2} k M^2$, $F(s/(kM^2), t/(kM^2), u/(kM^2))$ is uniformly bounded on $K$, so $\sup_K |F_{\sqrt{k} M}| = O(k^{-3})$, while $\lambda = O(k^{-1})$ and $\kappa_0 = (1 - \lambda) c \to c$; thus $\mathcal{M}_{\mathrm{II}} - \mathcal{M}_{\mathrm{I}} \to 0$ uniformly on $K$ (for bounded momenta and polarizations, since $\mathcal{M}_{\mathrm{EH}}$ cancels between (15) and (14)).

---

## 5. Exact $\mathrm{O}(d)$ Decomposition of $\mathcal{R}^4$ and $\mathcal{G}$

### 5.1. Center-of-mass formulas for $t_8$ and $\mathcal{G}$

Fix $s = 4\omega^2 > 0$ ($\omega > 0$) and work in the $s$-channel CM frame for $1, 2 \to 3, 4$ scattering: for unit vectors $n, m \in S^{d-1} \subset \mathbb{R}^d$, take incoming momenta $k_1 = \omega(1, n)$, $k_2 = \omega(1, -n)$ and outgoing momenta $k_3 = \omega(1, m)$, $k_4 = \omega(1, -m)$, so the all-outgoing momenta are
$$
p_1 = -\omega(1, n), \qquad p_2 = -\omega(1, -n), \qquad p_3 = \omega(1, m), \qquad p_4 = \omega(1, -m). \tag{27}
$$
Here $s = 4\omega^2$, $u = -\frac{s}{2}(1 - n \cdot m)$, and $t = -\frac{s}{2}(1 + n \cdot m)$, so $x_t = 1 + 2t/s = -n \cdot m$ (note that $(R_n^{\mathrm{I}}(x_t))^2 = (R_n^{\mathrm{I}}(n \cdot m))^2$ because $(R_n^{\mathrm{I}})^2$ is even). By Lemma 2.1(2) with $q = P := p_1 + p_2 = (-2\omega, 0)$ (so $P \cdot p_1 = P \cdot p_2 = -s/2$ and $P \cdot p_3 = P \cdot p_4 = +s/2$), every TT polarization tensor is uniquely gauge-projected to a purely spatial tensor $\tilde h_1, \tilde h_2 \in \operatorname{Sym}^2_0(n^\perp)_{\mathbb{C}}$ and $\tilde h_3, \tilde h_4 \in \operatorname{Sym}^2_0(m^\perp)_{\mathbb{C}}$.

Consider first factorized spatial TT polarizations $\varepsilon_1 = (0, e_1)$, $\varepsilon_2 = (0, e_2)$ with $e_1, e_2 \in \mathbb{C}^d$, $e_1^2 = e_2^2 = e_1 \cdot n = e_2 \cdot n = 0$, and $\varepsilon_3 = (0, f_1)$, $\varepsilon_4 = (0, f_2)$ with $f_1, f_2 \in \mathbb{C}^d$, $f_1^2 = f_2^2 = f_1 \cdot m = f_2 \cdot m = 0$. (In (2), $(f_1, f_2)$ will correspond to $(h_3^{\mathrm{out}*}, h_4^{\mathrm{out}*})$.) Equip $\Lambda^r(\mathbb{R}^d)$ with the $\mathrm{O}(d)$-invariant Euclidean inner product in which $\{u_{i_1} \wedge \dots \wedge u_{i_r} : 1 \le i_1 < \dots < i_r \le d\}$ is orthonormal, so $\langle v_1 \wedge \dots \wedge v_r, w_1 \wedge \dots \wedge w_r \rangle = \det(v_a \cdot w_b)$, and extend $\langle \cdot, \cdot \rangle$ $\mathbb{C}$-bilinearly to $\Lambda^r(\mathbb{C}^d)$ and tensor products. Define
$$
s_0 := e_1 \cdot e_2, \qquad T := e_1 \otimes e_2 + e_2 \otimes e_1 + s_0\, n \otimes n \in \operatorname{Sym}^2(\mathbb{C}^d), \qquad A := e_1 \wedge e_2 \wedge n \in \Lambda^3(\mathbb{C}^d), \tag{28}
$$
and the bidegree-$(2, 2)$ tensors (in $(e_1, e_2)$):
$$
Z_0 := s_0^2 \in \mathbb{C}, \qquad L_1 := s_0 T \in \Lambda^1 \otimes \Lambda^1, \qquad L_2 := \Lambda^2(T) \in \Lambda^2 \otimes \Lambda^2, \qquad L_3 := -A \otimes A \in \Lambda^3 \otimes \Lambda^3, \tag{29}
$$
where $L_2 = \sum_{i < j,\, k < l} (T_{ik} T_{jl} - T_{il} T_{jk})\, (u_i \wedge u_j) \otimes (u_k \wedge u_l)$. Define $s'_0, T', A', Z'_0, L'_1, L'_2, L'_3$ identically from $(f_1, f_2, m)$.

**Lemma 5.1 (CM-frame identities).** *With the definitions (27)–(29), $T^2 = s_0 T$, $\operatorname{tr} T = 3 s_0$, and*
$$
t_8(F_1, F_2, F_3, F_4) = \frac{s^2}{8}\big(\langle T, T' \rangle - s_0 s'_0 + 2 \langle A, A' \rangle\big), \tag{30}
$$
$$
\mathcal{G}(p, h) = -\frac{s^3}{16}\big(Z_0 Z'_0 - \langle L_1, L'_1 \rangle + \langle L_2, L'_2 \rangle - \langle L_3, L'_3 \rangle\big). \tag{31}
$$

*Proof.* Put $U = [e_1, e_2, n] \in \mathbb{C}^{d \times 3}$, $V = [f_1, f_2, m] \in \mathbb{C}^{d \times 3}$, and $M_{\mathrm{in}} := U^T V = (m_{ab})_{1 \le a, b \le 3}$. Then $G_{AA} := U^T U = \begin{pmatrix} 0 & s_0 & 0 \\ s_0 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}$ and $T = U A_0 U^T$ with $A_0 := \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & s_0 \end{pmatrix}$, and similarly $G_{BB} := V^T V$, $T' = V B_0 V^T$. Direct multiplication gives $A_0 G_{AA} = s_0 I_3$, so $T^2 = U A_0 G_{AA} A_0 U^T = s_0 T$ and $\operatorname{tr} T = \operatorname{tr}(A_0 G_{AA}) = 3 s_0$. Setting $Q := A_0 M_{\mathrm{in}} B_0 M_{\mathrm{in}}^T$, cyclicity of trace yields $\operatorname{tr}((T T')^r) = \operatorname{tr}(Q^r)$, so $\langle T, T' \rangle = \operatorname{tr} Q$, $\langle L_1, L'_1 \rangle = s_0 s'_0 \operatorname{tr} Q$, $\langle L_2, L'_2 \rangle = \frac{1}{4} \sum_{i,j,k,l} (T_{ik} T_{jl} - T_{il} T_{jk})(T'_{ik} T'_{jl} - T'_{il} T'_{jk}) = \frac{1}{2}[(\operatorname{tr} Q)^2 - \operatorname{tr}(Q^2)]$, and $\langle L_3, L'_3 \rangle = \langle A, A' \rangle^2 = (\det M_{\mathrm{in}})^2$.

For (30), negating all four $p_i$ leaves $t_8$ and $\mathcal{G}$ invariant (since they have even degree in $p$). In the CM frame, $H_{12} H_{34} = 16 \omega^4 s_0 s'_0$, $H_{1234} + H_{1243} = \omega^4 (2 s_0 s'_0 + 2 \langle T, T' \rangle)$, and $H_{1324} - \frac{1}{4}(H_{13} H_{24} + H_{14} H_{23}) = 4 \omega^4 \det M_{\mathrm{in}}$ as exact identities in $\mathbb{Q}[\omega, s_0, s'_0, m_{11}, \dots, m_{33}]$ (each verified symbolically in `verify.py` `[3]`). Combining them in (5) gives $t_8 = \omega^4(2 \langle T, T' \rangle - 2 s_0 s'_0 + 4 \det M_{\mathrm{in}}) = \frac{s^2}{8}(\langle T, T' \rangle - s_0 s'_0 + 2 \langle A, A' \rangle)$ since $s^2 = 16 \omega^4$. (As a check, at $m = n$, $m_{13} = m_{23} = m_{31} = m_{32} = 0$ and $m_{33} = 1$, giving $t_8 = \frac{s^2}{2} m_{11} m_{22}$ and $\mathcal{R}^4 = s^4 m_{11}^2 m_{22}^2$, matching the universal forward pole $\mathcal{M}_{\mathrm{EH}} \sim \frac{8\pi G s^2}{-u}$ in (27), i.e. $\frac{8\pi G s^2}{-t}$ in (24); compare also [4, Eqs. (1.6), (2.11)].)

For (31), let $G_7$ be the Gram matrix of $(-p_1, -p_2, -p_3, \varepsilon_1, \varepsilon_2, \varepsilon_3, \varepsilon_4)$ and $G_6 = \begin{pmatrix} G_{AA} & M_{\mathrm{in}} \\ M_{\mathrm{in}}^T & G_{BB} \end{pmatrix}$ the $6 \times 6$ Gram matrix of $(e_1, e_2, n, f_1, f_2, m)$. Replacing $(-p_1, -p_2, -p_3)$ by $(-p_1 - p_2,\, -p_1 + p_2,\, p_1 + p_2 + 2 p_3) = (2\omega e_0,\, 2\omega n,\, 2\omega m)$ and reordering applies an integer matrix $L$ with $(\det L)^2 = 16$ such that $L G_7 L^T = D_s \operatorname{diag}(-1, G_6) D_s$, where $D_s = \operatorname{diag}(2\omega, 1, 1, 2\omega, 1, 1, 2\omega)$ has $\det D_s = 8\omega^3$. Thus $\det G_7 = -\frac{64\omega^6}{16} \det G_6 = -4\omega^6 \det G_6 = -\frac{s^3}{16} \det G_6$. In the fraction field $\mathbb{Q}(s_0, s'_0, m_{ab})$, $G_{AA}^{-1} = s_0^{-1} A_0$, $G_{BB}^{-1} = (s'_0)^{-1} B_0$, $\det G_{AA} = -s_0^2$, and $\det G_{BB} = -(s'_0)^2$. By the Schur complement and $\det(I - XY) = \det(I - YX)$,
$$
\det G_6 = \det(G_{AA})\det(G_{BB})\det\!\big(I_3 - (s_0 s'_0)^{-1} Q\big) = (s_0 s'_0)^2 - s_0 s'_0 \operatorname{tr} Q + \frac{(\operatorname{tr} Q)^2 - \operatorname{tr}(Q^2)}{2} - \frac{\det Q}{s_0 s'_0}.
$$
Since $\det A_0 = -s_0$ and $\det B_0 = -s'_0$, we have $\det Q = s_0 s'_0 (\det M_{\mathrm{in}})^2$. Both sides of the resulting identity lie in $\mathbb{Z}[s_0, s'_0, m_{ab}]$, so it holds for all complex values, including $s_0 = 0$ and $s'_0 = 0$ (also verified directly by the Leibniz expansion of $\det G_6$ in `verify.py` `[3]`). This yields (31). $\square$

### 5.2. Orthogonal decomposition via exterior-algebra operators

Let $\varepsilon_a : \Lambda^r(\mathbb{R}^d) \to \Lambda^{r+1}(\mathbb{R}^d)$ be left exterior multiplication by $u_a$ and $\iota_a = \varepsilon_a^*$ be interior contraction with $u_a$. They obey the canonical anticommutation relations (CAR) $\varepsilon_a \iota_b + \iota_b \varepsilon_a = \delta_{ab}$, $\varepsilon_a \varepsilon_b + \varepsilon_b \varepsilon_a = 0$, $\iota_a \iota_b + \iota_b \iota_a = 0$, and $N := \sum_{a=1}^d \varepsilon_a \iota_a = r$ on $\Lambda^r$. On $\bigoplus_{r, s} \Lambda^r \otimes \Lambda^s$, define the $\mathrm{O}(d)$-equivariant real operators
$$
\mathcal{D} := \sum_{a=1}^d \iota_a \otimes \iota_a, \qquad
\mathcal{D}^* := \sum_{a=1}^d \varepsilon_a \otimes \varepsilon_a, \qquad
\mathcal{B} := \sum_{a=1}^d \varepsilon_a \otimes \iota_a, \qquad
\mathcal{B}^* := \sum_{a=1}^d \iota_a \otimes \varepsilon_a. \tag{32}
$$
**Lemma 5.2 (CAR identities and Casimir).** *On $\Lambda^r(\mathbb{R}^d) \otimes \Lambda^r(\mathbb{R}^d)$:*
1. *$[\mathcal{D}, \mathcal{D}^*] = d - 2r$, and $[\mathcal{B}, \mathcal{D}] = [\mathcal{B}, \mathcal{D}^*] = 0$.*
2. *If $v, v' \in \Lambda^r \otimes \Lambda^r$ satisfy $\mathcal{D} v = \mathcal{D} v' = 0$, then for every integer $k \ge 1$, $\mathcal{D}(\mathcal{D}^*)^k v = k(d - 2r - k + 1)(\mathcal{D}^*)^{k-1} v$ and $\langle (\mathcal{D}^*)^k v, (\mathcal{D}^*)^k v' \rangle = k! \prod_{j=0}^{k-1} (d - 2r - j)\, \langle v, v' \rangle$. If $v \in \Lambda^r \otimes \Lambda^r$ and $w \in \Lambda^{r'} \otimes \Lambda^{r'}$ satisfy $\mathcal{D} v = \mathcal{D} w = 0$ with $r + k = r' + k'$ and $k \ne k'$, then $\langle (\mathcal{D}^*)^k v, (\mathcal{D}^*)^{k'} w \rangle = 0$.*
3. *Let $M_{ab} = L_{ab} \otimes 1 + 1 \otimes L_{ab}$ with $L_{ab} = \varepsilon_a \iota_b - \varepsilon_b \iota_a$ be the $\mathfrak{so}(d)$ generators. The $\mathrm{O}(d)$-invariant quadratic Casimir $C_2 := -\frac{1}{2} \sum_{a,b=1}^d M_{ab}^2$ satisfies*
   $$
   C_2 = 2r(d + 1 - r) - 2 \mathcal{D}^* \mathcal{D} - 2 \mathcal{B}^* \mathcal{B}. \tag{33}
   $$
4. *Define $P : \operatorname{Sym}^2_0(\mathbb{R}^d) \otimes \Lambda^3(\mathbb{R}^d) \to \Lambda^3(\mathbb{R}^d)$ by $P(S \otimes \alpha) := \sum_{a,b=1}^d S_{ab} \varepsilon_a \iota_b \alpha$, with inner product $\langle S \otimes \alpha, S' \otimes \alpha' \rangle = (\sum_{a,b} S_{ab} S'_{ab}) \langle \alpha, \alpha' \rangle$. Then $P P^* = \frac{3(d - 3)(d + 2)}{2d}\, \mathrm{id}_{\Lambda^3}$.*

*Proof.* (1) Substituting $\iota_a \varepsilon_b = \delta_{ab} - \varepsilon_b \iota_a$ gives $(\iota_a \varepsilon_b) \otimes (\iota_a \varepsilon_b) - (\varepsilon_b \iota_a) \otimes (\varepsilon_b \iota_a) = \delta_{ab}(1 \otimes 1 - 1 \otimes \varepsilon_a \iota_a - \varepsilon_a \iota_a \otimes 1)$; summing over $a, b$ gives $d - 2r$. Similarly, $\mathcal{D}\mathcal{B} = \sum_{a,b} (\delta_{ab} - \varepsilon_a \iota_b) \otimes (-\iota_a \iota_b) = \mathcal{B}\mathcal{D}$ since $\iota_a^2 = 0$, and $\mathcal{B}\mathcal{D}^* = \sum_{a,b} (-\varepsilon_b \varepsilon_a) \otimes (\delta_{ab} - \varepsilon_b \iota_a) = \mathcal{D}^*\mathcal{B}$ since $\varepsilon_a^2 = 0$.

(2) By induction on $k$ using (1), $\mathcal{D}(\mathcal{D}^*)^k v = \sum_{j=0}^{k-1} (d - 2(r + j))(\mathcal{D}^*)^{k-1} v = k(d - 2r - k + 1)(\mathcal{D}^*)^{k-1} v$. Applying $\langle (\mathcal{D}^*)^k v, (\mathcal{D}^*)^k v' \rangle = \langle (\mathcal{D}^*)^{k-1} v, \mathcal{D}(\mathcal{D}^*)^k v' \rangle$ inductively yields the norm formula. For $k > k'$, $\mathcal{D}^{k'}(\mathcal{D}^*)^{k'} w$ is a scalar multiple of $w$, so $\langle (\mathcal{D}^*)^k v, (\mathcal{D}^*)^{k'} w \rangle \propto \langle (\mathcal{D}^*)^{k - k' - 1} v, \mathcal{D} w \rangle = 0$.

(3) Write $E_{ab} = \varepsilon_a \iota_b$. On $\Lambda^r$, $\sum_{a,b} E_{ab} E_{ab} = \sum_{a,b} \varepsilon_a(\delta_{ab} - \varepsilon_a \iota_b)\iota_b = \sum_a \varepsilon_a \iota_a = r$ (since $\varepsilon_a^2 = 0$), and $\sum_{a,b} E_{ab} E_{ba} = \sum_a \varepsilon_a (d - N) \iota_a = r(d - r + 1)$. Hence $-\frac{1}{2} \sum_{a,b} L_{ab}^2 = -\sum_{a,b}(E_{ab} E_{ab} - E_{ab} E_{ba}) = r(d - r)$. For the cross term, $-\sum_{a,b} L_{ab} \otimes L_{ab} = -2 \sum_{a,b}(E_{ab} \otimes E_{ab} - E_{ab} \otimes E_{ba})$. We have $\sum_{a,b} E_{ab} \otimes E_{ab} = \mathcal{D}^* \mathcal{D}$ and $\sum_{a,b} E_{ab} \otimes E_{ba} = \sum_{a,b} (\delta_{ab} - \iota_b \varepsilon_a) \otimes (\varepsilon_b \iota_a) = r - \mathcal{B}^* \mathcal{B}$. Adding $2 r(d - r) - 2 \mathcal{D}^* \mathcal{D} + 2(r - \mathcal{B}^* \mathcal{B})$ gives (33). (Since $g M_{ab} g^{-1} = \sum_{c,e} g_{ca} g_{eb} M_{ce}$ for all $g \in \mathrm{O}(d)$, $C_2$ commutes with $\mathrm{O}(d)$.)

(4) Since $E_{ab}^* = E_{ba}$, for $\beta \in \Lambda^3$ the adjoint is $(P^* \beta)_{ab} = \frac{1}{2}(E_{ab} + E_{ba})\beta - \frac{3}{d} \delta_{ab} \beta$. Using the two sums from (3) at $r = 3$, $P P^* \beta = \frac{1}{2}[3 + 3(d - 2)]\beta - \frac{9}{d}\beta = \frac{3(d - 3)(d + 2)}{2d} \beta$. $\square$

Now compute the action of $\mathcal{D}, \mathcal{B}$ from (32) and $P$ on the tensors (28)–(29). Since $\iota_a A = e_{1a}(e_2 \wedge n) - e_{2a}(e_1 \wedge n) + n_a(e_1 \wedge e_2)$ and $e_1^2 = e_2^2 = e_1 \cdot n = e_2 \cdot n = 0$, $e_1 \cdot e_2 = s_0$, $n^2 = 1$:
- $\mathcal{D}(L_3) = -\sum_a (\iota_a A) \otimes (\iota_a A) = s_0[(e_1 \wedge n) \otimes (e_2 \wedge n) + (e_2 \wedge n) \otimes (e_1 \wedge n)] - (e_1 \wedge e_2) \otimes (e_1 \wedge e_2)$, which coincides with $\Lambda^2(U A_0 U^T) = L_2$ (the nonzero $2 \times 2$ minors of $A_0$ are $-1$ at $(12; 12)$ and $+s_0$ at $(13; 23), (23; 13)$).
- $\mathcal{D}(L_2) = s_0(e_1 \otimes e_2 + e_2 \otimes e_1) + 2 s_0^2 n \otimes n + s_0(e_1 \otimes e_2 + e_2 \otimes e_1) = 2 s_0 T = 2 L_1$, and $\mathcal{D}(L_1) = s_0 \operatorname{tr} T = 3 Z_0$.
- $\mathcal{B}(L_3) = -(e_1 \wedge A) \otimes (e_2 \wedge n) + (e_2 \wedge A) \otimes (e_1 \wedge n) - (n \wedge A) \otimes (e_1 \wedge e_2) = 0$.
- Writing $\widehat T := T - \frac{3 s_0}{d} I \in \operatorname{Sym}^2_0(\mathbb{C}^d)$, we have $\sum_{a,b} T_{ab} \varepsilon_a \iota_b A = (e_1 \wedge \iota_{e_2} + e_2 \wedge \iota_{e_1} + s_0 n \wedge \iota_n) A = 3 s_0 A$ and $\sum_a \varepsilon_a \iota_a A = 3 A$, so $P(\widehat T \otimes A) = \frac{3(d - 3)}{d} s_0 A$.

For $d \ge 6$ and $r \in \{0, 1, 2, 3\}$, put $\mathcal{W}_r := \ker \mathcal{D} \cap \ker \mathcal{B} \subset \Lambda^r(\mathbb{R}^d) \otimes \Lambda^r(\mathbb{R}^d)$ (the real $\mathrm{O}(d)$-subspaces of symmetry types $[0], [2], [2,2], [2,2,2]$, also denoted $\mathcal{W}_{[0]}, \mathcal{W}_{[2]}, \mathcal{W}_{[2,2]}, \mathcal{W}_{[2,2,2]}$), and $\mathcal{W}_4 = \mathcal{W}_{[4]} := \operatorname{Sym}^4_0(\mathbb{R}^d)$ (totally symmetric traceless rank-4 tensors, type $[4]$). Define the real-coefficient bidegree-$(2, 2)$ tensors
$$
\begin{aligned}
W_{[0]} &:= Z_0, \qquad
W_{[2]} := Z_2 := L_1 - \frac{3}{d} Z_0\, \mathcal{D}^*(1) = s_0 \widehat T, \\
W_{[2,2]} &:= L_2 - \frac{2}{d - 2} \mathcal{D}^*(Z_2) - \frac{3}{d(d - 1)} Z_0\, (\mathcal{D}^*)^2(1), \\
W_{[2,2,2]} &:= L_3 - \frac{1}{d - 4} \mathcal{D}^*(W_{[2,2]}) - \frac{1}{(d - 2)(d - 3)} (\mathcal{D}^*)^2(Z_2) - \frac{1}{d(d - 1)(d - 2)} Z_0\, (\mathcal{D}^*)^3(1).
\end{aligned} \tag{34}
$$
For the rank-4 symmetric part, put $(S_4)_{ijkl} := \frac{1}{3}(T_{ij} T_{kl} + T_{ik} T_{jl} + T_{il} T_{jk})$, $G^{(0)}_{ijkl} := \delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}$, $(G^{(2)} H)_{ijkl} := \delta_{ij} H_{kl} + \delta_{ik} H_{jl} + \delta_{il} H_{jk} + \delta_{jk} H_{il} + \delta_{jl} H_{ik} + \delta_{kl} H_{ij}$, and
$$
W_{[4]} := S_4 - \frac{5}{d(d + 2)} Z_0\, G^{(0)} - \frac{5}{3(d + 4)} G^{(2)}(Z_2). \tag{35}
$$
For the odd sector, put
$$
Z_{111} := s_0 A \in \Lambda^3(\mathbb{C}^d), \qquad
W_{\mathrm{odd}} := \widehat T \otimes A - \frac{2}{d + 2} P^*(s_0 A) \in \big(\operatorname{Sym}^2_0(\mathbb{R}^d) \otimes \Lambda^3(\mathbb{R}^d)\big)_{\mathbb{C}}. \tag{36}
$$

**Proposition 5.3 (Exact $\mathrm{O}(d)$ decomposition and $s = M^2$ positivity intervals).**
*Let $d = D - 1 \ge 6$ and $\tilde c \in \mathbb{R}$. Then $W_{[0]} \in \mathcal{W}_{0,\mathbb{C}}$, $W_{[2]} \in \mathcal{W}_{1,\mathbb{C}}$, $W_{[2,2]} \in \mathcal{W}_{2,\mathbb{C}}$, $W_{[2,2,2]} \in \mathcal{W}_{3,\mathbb{C}}$, $W_{[4]} \in \mathcal{W}_{4,\mathbb{C}}$, and $P(W_{\mathrm{odd}}) = 0$. For all spatial TT tensors $\tilde h_1, \tilde h_2 \in \operatorname{Sym}^2_0(n^\perp)_{\mathbb{C}}$ and $\tilde h_3, \tilde h_4 \in \operatorname{Sym}^2_0(m^\perp)_{\mathbb{C}}$ in the CM frame (27) (denoting the real-coefficient bilinear lifts of Lemma 2.1(3) by the same symbols, evaluated at $(\tilde h_1, \tilde h_2, n)$ and primed at $(\tilde h_3, \tilde h_4, m)$),*
$$
\frac{16}{s^4}\big(\mathcal{R}^4 + \tilde c s\, \mathcal{G}\big) = \sum_{\rho \in \{[0], [2], [2,2], [2,2,2], [4]\}} (r_\rho - \tilde c g_\rho)\, \langle W_\rho, W'_\rho \rangle + 4 c_{111}\, \langle Z_{111}, Z'_{111} \rangle + 4\, \langle W_{\mathrm{odd}}, W'_{\mathrm{odd}} \rangle, \tag{37}
$$
*where $c_{111} = \frac{13 - d}{d + 2}$ and*
$$
\begin{aligned}
r_{[0]} &= \frac{d^3 - 18 d^2 + 95 d - 30}{d(d - 2)(d + 2)}, & g_{[0]} &= \frac{(d - 5)(d - 4)(d - 3)}{d(d - 2)(d - 1)}, \\
r_{[2]} &= \frac{2(10 - d)(d - 1)^2}{(d - 3)(d - 2)(d + 4)}, & g_{[2]} &= -\frac{(d - 5)(d - 4)}{(d - 3)(d - 2)}, \\
r_{[2,2]} &= \frac{4(d - 1)}{3(d - 4)}, & g_{[2,2]} &= \frac{d - 5}{d - 4}, \\
r_{[2,2,2]} &= 4, \quad g_{[2,2,2]} = -1, & r_{[4]} &= 1, \quad g_{[4]} = 0.
\end{aligned} \tag{38}
$$
*Consequently, the Hermitian kernel $K_{\tilde c}\big((h_1, h_2, n), (h_3, h_4, m)\big) := \frac{16}{s^4}(\mathcal{R}^4 + \tilde c s \mathcal{G})\big|_{\tilde h_3 = h_3^*, \tilde h_4 = h_4^*}$ on physical two-graviton CM states is positive semidefinite:*
- *for $D \in \{7, 8, 9, 10, 11\}$, if and only if $\tilde c \in [c_-(D), c_+(D)]$ (Table 1);*
- *for $D = 12$, if and only if $\tilde c \in [20/63, 5/13]$;*
- *for $D \ge 13$, for no $\tilde c \in \mathbb{R}$.*

*Proof.* By Lemma 2.1(3), it suffices to verify (37) on factorized states. Applying Lemma 5.2(2) to (34) inductively gives $\mathcal{D}(Z_2) = 3 Z_0 - 3 Z_0 = 0$, $\mathcal{D}(W_{[2,2]}) = 2 L_1 - 2 Z_2 - \frac{6}{d} Z_0 \mathcal{D}^*(1) = 0$, and $\mathcal{D}(W_{[2,2,2]}) = L_2 - W_{[2,2]} - \frac{2}{d-2} \mathcal{D}^*(Z_2) - \frac{3}{d(d-1)} Z_0 (\mathcal{D}^*)^2(1) = 0$. Since $\mathcal{B}(L_3) = 0$ and $[\mathcal{B}, \mathcal{D}] = [\mathcal{B}, \mathcal{D}^*] = 0$, we have $\mathcal{B}(L_2) = \mathcal{B}(L_1) = \mathcal{B}(1) = 0$ and inductively $\mathcal{B}(Z_2) = \mathcal{B}(W_{[2,2]}) = \mathcal{B}(W_{[2,2,2]}) = 0$. Writing $p_\rho := \langle W_\rho, W'_\rho \rangle$, the orthogonality and norm formulas of Lemma 5.2(2) yield
$$
\begin{aligned}
\langle L_1, L'_1 \rangle &= \frac{9}{d} p_{[0]} + p_{[2]}, \qquad
\langle L_2, L'_2 \rangle = \frac{18}{d(d - 1)} p_{[0]} + \frac{4}{d - 2} p_{[2]} + p_{[2,2]}, \\
\langle L_3, L'_3 \rangle &= \frac{6}{d(d - 1)(d - 2)} p_{[0]} + \frac{2}{(d - 2)(d - 3)} p_{[2]} + \frac{1}{d - 4} p_{[2,2]} + p_{[2,2,2]}.
\end{aligned}
$$
For $S_4$, $\langle S_4, S'_4 \rangle = \frac{1}{3}[(\operatorname{tr}(T T'))^2 + 2 \operatorname{tr}((T T')^2)]$, so $\langle T, T' \rangle^2 = \langle S_4, S'_4 \rangle + \frac{4}{3} \langle L_2, L'_2 \rangle$. Using $T^2 = s_0 T$ and $\operatorname{tr} T = 3 s_0$, we have $\sum_k (S_4)_{ijkk} = \frac{5}{3} s_0 T_{ij} = \frac{5}{3} (Z_2)_{ij} + \frac{5}{d} Z_0 \delta_{ij}$. Since $\sum_k G^{(0)}_{ijkk} = (d + 2)\delta_{ij}$ and $\sum_k (G^{(2)} Z_2)_{ijkk} = (d + 4)(Z_2)_{ij}$ (as $\operatorname{tr} Z_2 = 0$), $W_{[4]}$ in (35) is traceless. Using $\|G^{(0)}\|^2 = 3 d(d + 2)$, $\langle G^{(2)} Z_2, G^{(2)} Z'_2 \rangle = 6(d + 4) p_{[2]}$, and mutual orthogonality of $W_{[4]}, G^{(0)}, G^{(2)}(Z_2)$, we obtain
$$
\langle S_4, S'_4 \rangle = \frac{75}{d(d + 2)} p_{[0]} + \frac{50}{3(d + 4)} p_{[2]} + p_{[4]}.
$$
By (30), $\frac{16}{s^4} \mathcal{R}^4 = (\langle T, T' \rangle - s_0 s'_0 + 2 \langle A, A' \rangle)^2 = [Z_0 Z'_0 - 2 \langle L_1, L'_1 \rangle + \langle T, T' \rangle^2 + 4 \langle L_3, L'_3 \rangle] + 4(\langle T, T' \rangle - s_0 s'_0) \langle A, A' \rangle$. Collecting coefficients of $p_\rho$ in the bracket and in $Z_0 Z'_0 - \langle L_1, L'_1 \rangle + \langle L_2, L'_2 \rangle - \langle L_3, L'_3 \rangle$ from (31) yields (38) (checked symbolically in `verify.py` `[3]`). For the odd cross term, $\langle T, T' \rangle - s_0 s'_0 = \langle \widehat T, \widehat T' \rangle + \frac{9 - d}{d} s_0 s'_0$. By Lemma 5.2(4) applied to (36), $P(W_{\mathrm{odd}}) = \frac{3(d-3)}{d} s_0 A - \frac{2}{d+2} \frac{3(d-3)(d+2)}{2d} s_0 A = 0$, so $W_{\mathrm{odd}} \perp \operatorname{im} P^*$ and
$$
\langle \widehat T \otimes A, \widehat T' \otimes A' \rangle = \langle W_{\mathrm{odd}}, W'_{\mathrm{odd}} \rangle + \frac{4}{(d + 2)^2} \frac{3(d - 3)(d + 2)}{2d} \langle Z_{111}, Z'_{111} \rangle = \langle W_{\mathrm{odd}}, W'_{\mathrm{odd}} \rangle + \frac{6(d - 3)}{d(d + 2)} \langle Z_{111}, Z'_{111} \rangle.
$$
Adding $\frac{9 - d}{d}$ gives $c_{111} = \frac{6(d - 3) + (9 - d)(d + 2)}{d(d + 2)} = \frac{13 - d}{d + 2}$, proving (37).

*Sufficiency.* Each $W_\rho, Z_{111}, W_{\mathrm{odd}}$ has real coefficients, so $W_\rho(h_3^*, h_4^*, m) = \overline{W_\rho(h_3, h_4, m)}$ and $\langle W_\rho(h_1, h_2, n), \overline{W_\rho(h_3, h_4, m)} \rangle$ is a positive-semidefinite Hermitian inner product. For $6 \le d \le 11$, $c_{111} > 0$, $r_{[4]} = 1 > 0$, $g_{[0]}, g_{[2,2]} > 0$, and $g_{[2]}, g_{[2,2,2]} < 0$, so $r_\rho - \tilde c g_\rho \ge 0$ for all five $\rho$ holds if and only if $\max(r_{[2]}/g_{[2]}, r_{[2,2,2]}/g_{[2,2,2]}) \le \tilde c \le \min(r_{[0]}/g_{[0]}, r_{[2,2]}/g_{[2,2]})$. Evaluating (38) (exact values in `verify.py` `[3]`):
- $D = 7$ ($d = 6$): $r = (\frac{9}{16}, \frac{5}{3}, \frac{10}{3}, 4, 1)$, $g = (\frac{1}{20}, -\frac{1}{6}, \frac{1}{2}, -1, 0)$, $c_{111} = \frac{7}{8}$ $\implies \max(-10, -4) = -4 \le \tilde c \le \min(\frac{45}{4}, \frac{20}{3}) = \frac{20}{3}$.
- $D = 8$ ($d = 7$): $r = (\frac{32}{105}, \frac{54}{55}, \frac{8}{3}, 4, 1)$, $g = (\frac{4}{35}, -\frac{3}{10}, \frac{2}{3}, -1, 0)$, $c_{111} = \frac{2}{3}$ $\implies \max(-\frac{36}{11}, -4) = -\frac{36}{11} \le \tilde c \le \min(\frac{8}{3}, 4) = \frac{8}{3}$.
- $D = 9$ ($d = 8$): $r = (\frac{3}{16}, \frac{49}{90}, \frac{7}{3}, 4, 1)$, $g = (\frac{5}{28}, -\frac{2}{5}, \frac{3}{4}, -1, 0)$, $c_{111} = \frac{1}{2}$ $\implies \max(-\frac{49}{36}, -4) = -\frac{49}{36} \le \tilde c \le \min(\frac{21}{20}, \frac{28}{9}) = \frac{21}{20}$.
- $D = 10$ ($d = 9$): $r = (\frac{32}{231}, \frac{64}{273}, \frac{32}{15}, 4, 1)$, $g = (\frac{5}{21}, -\frac{10}{21}, \frac{4}{5}, -1, 0)$, $c_{111} = \frac{4}{11}$ $\implies \max(-\frac{32}{65}, -4) = -\frac{32}{65} \le \tilde c \le \min(\frac{32}{55}, \frac{8}{3}) = \frac{32}{55}$.
- $D = 11$ ($d = 10$): $r = (\frac{1}{8}, 0, 2, 4, 1)$, $g = (\frac{7}{24}, -\frac{15}{28}, \frac{5}{6}, -1, 0)$, $c_{111} = \frac{1}{4}$ $\implies \max(0, -4) = 0 \le \tilde c \le \min(\frac{3}{7}, \frac{12}{5}) = \frac{3}{7}$.
- $D = 12$ ($d = 11$): $r = (\frac{56}{429}, -\frac{5}{27}, \frac{40}{21}, 4, 1)$, $g = (\frac{56}{165}, -\frac{7}{12}, \frac{6}{7}, -1, 0)$, $c_{111} = \frac{2}{13}$ $\implies \max(\frac{20}{63}, -4) = \frac{20}{63} \le \tilde c \le \min(\frac{5}{13}, \frac{20}{9}) = \frac{5}{13}$.

For $D \ge 13$ ($d \ge 12$), setting $d = 12 + v$ ($v \ge 0$),
$$
\frac{r_{[2]}}{g_{[2]}} - \frac{r_{[0]}}{g_{[0]}} = \frac{d(d - 1)(d^3 - 10 d^2 + 7 d - 238)}{(d - 5)(d - 4)(d - 3)(d + 2)(d + 4)} = \frac{d(d - 1)(v^3 + 26 v^2 + 199 v + 134)}{(d - 5)(d - 4)(d - 3)(d + 2)(d + 4)} > 0, \tag{39}
$$
so for every $\tilde c \in \mathbb{R}$, at least one of $r_{[0]} - \tilde c g_{[0]}$ and $r_{[2]} - \tilde c g_{[2]}$ is strictly negative.

*Necessity.* Take the physical witness state $\psi_0 = (e_1 \otimes e_1, e_2 \otimes e_2, u_3)$ with $e_1 = (u_1 + i u_2)/\sqrt{2}$ and $e_2 = (u_1 - i u_2)/\sqrt{2}$. Then $s_0 = 1$, $T = \operatorname{diag}(1, 1, 1, 0, \dots, 0)$, $A = -i\, u_1 \wedge u_2 \wedge u_3$, and $L_3 = (u_1 \wedge u_2 \wedge u_3)^{\otimes 2}$, so $\|W_{[0]}(\psi_0)\|^2 = 1$, $\langle L_1, L_1 \rangle = 3$, $\langle L_2, L_2 \rangle = 3$, $\langle L_3, L_3 \rangle = 1$, $\langle S_4, S_4 \rangle = 5$, and all five $W_\rho(\psi_0)$ are real with
$$
\|W_{[2]}\|^2 = \frac{3(d - 3)}{d}, \quad
\|W_{[2,2]}\|^2 = \frac{3(d - 4)(d - 3)}{(d - 2)(d - 1)}, \quad
\|W_{[2,2,2]}\|^2 = \frac{d - 5}{d - 2}, \quad
\|W_{[4]}\|^2 = \frac{5(d - 3)(d - 1)}{(d + 2)(d + 4)},
$$
all strictly positive for every $d \ge 6$. For any $g \in \mathrm{O}(d)$, $g \cdot \psi_0 := (g h_1 g^T, g h_2 g^T, g u_3)$ is a valid physical TT configuration, and every map $W_\rho, Z_{111}, W_{\mathrm{odd}}$ is $\mathrm{O}(d)$-equivariant (and invariant under Bose exchange $(h_1, h_2, n) \mapsto (h_2, h_1, -n)$). Under $-I \in \mathrm{O}(d)$, $\mathcal{W}_0, \dots, \mathcal{W}_4$ have eigenvalue $+1$ (even tensor rank), whereas $\Lambda^3$ and $\operatorname{Sym}^2_0 \otimes \Lambda^3$ have eigenvalue $-1$ (odd tensor rank). By (33), $C_2$ acts on $\mathcal{W}_0, \mathcal{W}_1, \mathcal{W}_2, \mathcal{W}_3$ as the scalars $0 < 2d < 4d - 4 < 6d - 12$ (strictly increasing for $d \ge 6$). On $\mathcal{W}_4 = \operatorname{Sym}^4_0(\mathbb{R}^d)$, identified with harmonic homogeneous degree-$4$ polynomials via $x \mapsto \sum S_{ijkl} x_i x_j x_k x_l$, $C_2 = -\sum_{a < b}(x_a \partial_b - x_b \partial_a)^2 = E(E + d - 2) - |x|^2 \Delta = 4(d + 2)$ (where $E = \sum_a x_a \partial_a = 4$).

Whenever $\tilde c$ violates the stated interval (or for any $\tilde c \in \mathbb{R}$ when $d \ge 12$), there is a binding channel $\rho \in \{[2,2], [2,2,2]\}$ (if $d = 6$) or $\rho \in \{[0], [2]\}$ (if $d \ge 7$) with $r_\rho - \tilde c g_\rho < 0$. Its Casimir eigenvalue is strictly distinct from those of all four other even spaces: at $d = 6$ the five values are $(0, 12, 20, 24, 32)$, and for all $d \ge 7$ we have $0 < 2d < 4d - 4 < \min(6d - 12, 4d + 8)$. (Even for $[2,2,2]$ at $d = 10$, where $6d - 12 = 4d + 8 = 48$, $\mathcal{W}_4$ is irreducible with $i M_{12}$-eigenvalue $4$, whereas every $i M_{12}$-eigenvalue on $\Lambda^3 \otimes \Lambda^3$ has modulus at most $2$.) Therefore the corresponding $\mathcal{W}_{\rho,\mathbb{C}}$ shares no irreducible $\mathrm{O}(d)$-summand with any other space in (37). Pick an irreducible complex $\mathrm{O}(d)$-summand $\tau \subset \mathcal{W}_{\rho,\mathbb{C}}$ on which $W_\rho(\psi_0)$ has nonzero orthogonal projection, and set $f(g) := (\dim \tau)\, \overline{\chi_\tau(g)}$ with normalized Haar measure $dg$ on $\mathrm{O}(d)$. By Schur orthogonality, $P_\tau := \int_{\mathrm{O}(d)} f(g) \pi(g)\, dg$ annihilates every other summand in (37) and satisfies $P_\tau W_\rho(\psi_0) \ne 0$, so
$$
\int_{\mathrm{O}(d)} \int_{\mathrm{O}(d)} f(g) \overline{f(g')}\, K_{\tilde c}(g \cdot \psi_0, g' \cdot \psi_0)\, dg\, dg' = (r_\rho - \tilde c g_\rho)\, \|P_\tau W_\rho(\psi_0)\|^2 < 0.
$$
Since $f$ and $K_{\tilde c}$ are continuous on the compact group $\mathrm{O}(d)$, approximating the Haar integral by a finite measurable partition with weights $w_a = \int_{E_a} f(g)\, dg$ yields a finite linear combination of physical (and, upon symmetrizing under $(1 \leftrightarrow 2)$, Bose-symmetric) two-graviton states on which $K_{\tilde c}$ is strictly negative. $\square$

---

## 6. All-Level Gegenbauer Positivity of $(R_n^{\mathrm{I}}(x))^2$ for $4 \le D \le 11$

For integer $D \ge 4$, let $\nu := (D - 3)/2 > 0$ and let $C_j^{(\nu)}(x)$ be the Gegenbauer polynomials defined by $(1 - 2xr + r^2)^{-\nu} = \sum_{j=0}^\infty C_j^{(\nu)}(x) r^j$, so $C_j^{(\nu)}(x) = \sum_{s=0}^{\lfloor j/2 \rfloor} (-1)^s \frac{(\nu)_{j-s}}{s!(j-2s)!} (2x)^{j-2s}$ and $C_j^{(\nu)}(1) = \frac{(2\nu)_j}{j!} > 0$ (where $(a)_m = \prod_{k=0}^{m-1}(a + k)$). Write
$$
R_n^{\mathrm{I}}(x) = \sum_{j=0}^{n-1} B_{n,j}^D\, C_j^{(\nu)}(x), \qquad
\big(R_n^{\mathrm{I}}(x)\big)^2 = \sum_{J=0}^{2n-2} C_{n,J}^{(D)}\, C_J^{(\nu)}(x). \tag{40}
$$

### 6.1. Generating function and Bessel recurrence

**Lemma 6.1 (Generating function and recurrence).** *Fix integers $D \ge 4$, $n \ge 1$, and $0 \le j \le n - 1$, and set $\nu = (D - 3)/2$ and $b := j + \nu + 1 = j + (D - 1)/2$. If $n - 1 - j$ is odd, then $B_{n,j}^D = 0$. If $n - 1 - j = 2\ell$ with $\ell \in \mathbb{Z}_{\ge 0}$, define the even formal power series (holomorphic on $|z| < \pi$)*
$$
\mathcal{H}(z) := \left(\frac{z}{\sinh z}\right)^n {}_0F_1\!\left(; b; \frac{n^2 z^2}{4}\right) = \sum_{p=0}^\infty h_p z^{2p}, \qquad h_0 = 1, \tag{41}
$$
*where ${}_0F_1(; b; w) = \sum_{m=0}^\infty \frac{w^m}{m!(b)_m}$. Then*
$$
B_{n,j}^D = \frac{n^{j-1}}{2^{n - 1 + j} (\nu)_j}\, h_\ell, \tag{42}
$$
*and with $\alpha_r := \frac{2^{2r-1}}{(2r)!}$ and $\Delta_p := 2p(2j + 2p + D - 3)$, the coefficients satisfy, for every $p \ge 1$,*
$$
\Delta_p\, h_p = \sum_{r=2}^{p+1} \alpha_r\, M_{p,r}^{(D)}\, h_{p + 1 - r}, \tag{43}
$$
*where, setting $q := p + 1 - r$ and $n = j + 2\ell + 1$,*
$$
M_{p,r}^{(D)} := -\big[2q(2q + 2b - 2 - 2n) + n(n + 2 - 2b) + r n (4q + 2b - 1 - 2n)\big]. \tag{44}
$$

*Proof.* First verify the monomial inversion formula
$$
x^k = \frac{k!}{2^k} \sum_{m=0}^{\lfloor k/2 \rfloor} \frac{\nu + k - 2m}{m!\, (\nu)_{k - m + 1}}\, C_{k - 2m}^{(\nu)}(x).
$$
Multiplying by $2^k$, substituting the explicit formula for $C_{k - 2m}^{(\nu)}(x)$, and putting $r = m + s$, the coefficient of $(2x)^{k - 2r}$ is $\frac{k!}{(k - 2r)!} \sum_{m=0}^r u_m$ with $u_m := \frac{(-1)^{r-m} (\nu + k - 2m)}{m!(r - m)!\, (\nu + k - r - m)_{r+1}}$. For $r = 0$, $u_0 = 1$. For $r \ge 1$, the identity $r(\nu + k - 2m) = (r - m)(\nu + k - m) + m(\nu + k - r - m)$ gives $u_m = v_m - v_{m-1}$ where $v_m := \frac{(-1)^{r-m}}{r\, m!(r - 1 - m)!\, (\nu + k - r - m)_r}$ for $0 \le m \le r - 1$ and $v_{-1} = v_r = 0$, so $\sum_{m=0}^r u_m = 0$. Inserting this into $e^{y x} = \sum_{k=0}^\infty \frac{y^k}{k!} x^k$ with $k = j + 2m$ and using $(\nu)_{j + m + 1} = (\nu)_j (\nu + j)(b)_m$ gives, as a formal power series in $y$,
$$
e^{y x} = \sum_{j=0}^\infty \frac{(y/2)^j}{(\nu)_j}\, {}_0F_1\!\left(; j + \nu + 1; \frac{y^2}{4}\right) C_j^{(\nu)}(x).
$$

Next, by (19), $n R_n^{\mathrm{I}}(x) = \binom{nx/2 + n/2 - 1}{n - 1}$, so for small $\varepsilon > 0$,
$$
R_n^{\mathrm{I}}(x) = \frac{1}{n} \oint_{|w| = \varepsilon} \frac{dw}{2\pi i}\, \frac{(1 + w)^{nx/2 + n/2 - 1}}{w^n} = \frac{1}{n 2^{n-1}} \oint_{|z| = \varepsilon'} \frac{dz}{2\pi i}\, \frac{e^{n x z}}{(\sinh z)^n} = \frac{1}{n 2^{n-1}} [z^{n-1}] \left[\left(\frac{z}{\sinh z}\right)^n e^{n x z}\right],
$$
via the local biholomorphism $1 + w = e^{2z}$ ($w = 2 e^z \sinh z$, $dw = 2 e^{2z} dz$). Substituting the expansion of $e^{nxz}$ and extracting $[z^{n-1}]$ gives $B_{n,j}^D = 0$ for odd $n - 1 - j$ and (42) for $n - 1 - j = 2\ell$.

Finally, $f(z) := {}_0F_1(; b; n^2 z^2 / 4)$ obeys $z f'' + (2b - 1) f' - n^2 z f = 0$, since $[2m(2m - 1) + (2b - 1)2m] = 4m(m + b - 1)$. Write $f = \mu \mathcal{H}$ with $\mu(z) = (\sinh z / z)^n$, so $\phi := \mu'/\mu = n(\coth z - z^{-1})$, $\phi' = n(z^{-2} - \sinh^{-2} z)$, and $\mu''/\mu = \phi' + \phi^2$. Dividing the ODE by $\mu$, multiplying by $z \sinh^2 z$, and using $\cosh^2 z = 1 + \sinh^2 z$ yields (checked algebraically in `verify.py` `[4]`)
$$
\sinh^2 z \big[z^2 \mathcal{H}'' + (2b - 1 - 2n) z \mathcal{H}' + n(n + 2 - 2b)\mathcal{H}\big] + z \sinh z \cosh z \big[2n z \mathcal{H}' + n(2b - 1 - 2n)\mathcal{H}\big] + z^2 n(n - 1)\mathcal{H} = 0.
$$
Substitute (41), $\sinh^2 z = \frac{1}{2}(\cosh 2z - 1) = \sum_{r=1}^\infty \alpha_r z^{2r}$, and $z \sinh z \cosh z = \frac{z}{2} \frac{d}{dz}(\sinh^2 z) = \sum_{r=1}^\infty r \alpha_r z^{2r}$, and extract $[z^{2p+2}]$ for $p \ge 1$ ($q = p + 1 - r$, $1 \le r \le p + 1$). The $r = 1$ term ($\alpha_1 = 1$, $q = p$) plus $n(n - 1) h_p$ equals $[2p(2p + 2b - 2 - 2n) + n(n + 2 - 2b) + 4np + n(2b - 1 - 2n) + n(n - 1)] h_p = 2p(2p + 2b - 2) h_p = \Delta_p h_p$. Moving the $r \ge 2$ terms to the right-hand side gives (43)–(44). $\square$

### 6.2. Exact sign classification of $B_{n,j}^D$ for $D = 8, 10, 11$

**Proposition 6.2 (Open-string Gegenbauer positivity).** *For all integers $n \ge 1$ and $0 \le j \le n - 1$ with $n - 1 - j = 2\ell$ even:*
1. *For $D = 8$, $B_{n,j}^8 > 0$ for all $(n, j)$.*
2. *For $D = 10$, $B_{n,j}^{10} \ge 0$ for all $(n, j)$, with equality solely at $(n, j) = (3, 0)$.*
3. *For $D = 11$, $B_{n,j}^{11} > 0$ for all $(n, j)$ except the two zeros $(4, 1), (8, 1)$ and the six negative pairs $(3, 0), (5, 0), (6, 1), (7, 0), (9, 0), (11, 0)$.*

*Proof.* Since the prefactor in (42) is strictly positive, $B_{n,j}^D$ has the same sign as $h_\ell$. Also $\Delta_p > 0$ and $\alpha_r > 0$ for all $p \ge 1, r \ge 2, j \ge 0, D \ge 4$.

*Step 1 (Positive bulk).* For a strip width $S \in \{0, 1\}$, any integers $j \ge 0$, $1 \le p \le \ell - S$, and $2 \le r \le p + 1$ are parameterized by nonnegative integers $J := j$, $Y := r - 2$, $Q := p + 1 - r$, and $X := \ell - S - p$ (so $r = Y + 2$, $p = Q + Y + 1$, $\ell = Q + Y + 1 + S + X$). Expanding (44) gives (`verify.py` `[4]`, `[7]`):
- $D = 8$, $S = 0$ (19 terms): $M_{p,r}^{(8)} = J^2 + 4JXY + 8JX + 4JY^2 + 8JY + 5J + 8QXY + 16QX + 8QY^2 + 16QY + 8X^2Y + 12X^2 + 16XY^2 + 36XY + 22X + 8Y^3 + 24Y^2 + 22Y + 6$.
- $D = 10$, $S = 1$ (20 terms): $M_{p,r}^{(10)} = J^2 + 4JXY + 8JX + 4JY^2 + 10JY + 11J + 8QXY + 16QX + 8QY^2 + 20QY + 8Q + 8X^2Y + 12X^2 + 16XY^2 + 48XY + 42X + 8Y^3 + 36Y^2 + 52Y + 30$.
- $D = 11$, $S = 1$ (20 terms): $M_{p,r}^{(11)} = J^2 + 4JXY + 8JX + 4JY^2 + 9JY + 10J + 8QXY + 16QX + 8QY^2 + 18QY + 4Q + 8X^2Y + 12X^2 + 16XY^2 + 46XY + 40X + 8Y^3 + 34Y^2 + 45Y + 25$.
Every coefficient (including the constant term: $6$, $30$, and $25$, respectively) is a strictly positive integer. Since $h_0 = 1$, induction on $p$ in (43) proves $h_p > 0$ for all $0 \le p \le \ell$ when $D = 8$ (immediately proving (1), and hence already covering $D \in \{7, 8\}$ by Theorem 6.3 below), and $h_p > 0$ for all $0 \le p \le \ell - 1$ when $D \in \{10, 11\}$.

*Step 2 (Shallow cases $\ell \le 2$).* For $\ell = 0$, $h_0 = 1 > 0$. Evaluating (43) at $\ell = 1, 2$ (using $\alpha_2 = 1/3$, $\alpha_3 = 2/45$; checked in `verify.py` `[4]`) gives:
- For $D = 10$: $h_1 = \frac{j(j + 3)}{6(2j + 9)}$ (zero at $j = 0$, i.e. $(n, j) = (3, 0)$; positive for $j \ge 1$), and $h_2 = \frac{(j + 5)(5 j^3 + 53 j^2 + 150 j + 48)}{360(2j + 9)(2j + 11)} > 0$ for all $j \ge 0$.
- For $D = 11$: $h_1 = \frac{(j - 1)(j + 3)}{12(j + 5)}$ (negative at $(3, 0)$, zero at $(4, 1)$, positive for $j \ge 2$), and $h_2 = \frac{(j + 5)(5 j^2 + 18 j - 27)}{1440(j + 6)}$ (negative at $j = 0$, i.e. $(5, 0)$, and $j = 1$, i.e. $(6, 1)$; for $j = 2 + T$ with $T \ge 0$, $5 j^2 + 18 j - 27 = 5 T^2 + 38 T + 29 > 0$).

*Step 3 (Three-step first-exit expansion for $\ell \ge 3$).* Put $C_{p, r} := \alpha_r M_{p, r}^{(D)} / \Delta_p$, so $h_p = \sum_{s=1}^p C_{p, s+1} h_{p - s}$. For $\ell \ge 3$, eliminating $h_{\ell - 1}$ and then $h_{\ell - 2}$ from the recurrence for $h_\ell$ gives
$$
h_\ell = \sum_{R=3}^\ell E_R\, h_{\ell - R}, \qquad
E_R := C_{\ell, R+1} + C_{\ell, 2} C_{\ell - 1, R} + (C_{\ell, 3} + C_{\ell, 2} C_{\ell - 1, 2}) C_{\ell - 2, R - 1}. \tag{45}
$$
Using $\alpha_2 = \frac{1}{3}$, $\alpha_3 = \frac{2}{45}$, $\frac{\alpha_R}{\alpha_{R+1}} = \frac{(R + 1)(2R + 1)}{2}$, and $\frac{\alpha_{R-1}}{\alpha_{R+1}} = \frac{R(R + 1)(2R - 1)(2R + 1)}{4}$, we obtain
$$
E_R = \frac{\alpha_{R+1}}{180\, \Delta_\ell \Delta_{\ell - 1} \Delta_{\ell - 2}}\, P_D(j,\, R - 3,\, \ell - R), \tag{46}
$$
where, writing $R = 3 + Y$, $\ell = 3 + Y + Q$, and $j = J$ ($J, Y, Q \in \mathbb{Z}_{\ge 0}$),
$$
\begin{aligned}
P_D(J, Y, Q) &:= 180\, \Delta_{\ell - 1} \Delta_{\ell - 2} M_{\ell, R+1}^{(D)} + 30 (R + 1)(2R + 1) \Delta_{\ell - 2} M_{\ell, 2}^{(D)} M_{\ell - 1, R}^{(D)} \\
&\quad + R(R + 1)(2R - 1)(2R + 1)\big(2 \Delta_{\ell - 1} M_{\ell, 3}^{(D)} + 5 M_{\ell, 2}^{(D)} M_{\ell - 1, 2}^{(D)}\big) M_{\ell - 2, R - 1}^{(D)}.
\end{aligned} \tag{47}
$$
By Step 1, $h_{\ell - R} > 0$ for every $3 \le R \le \ell$ (since $\ell - R \le \ell - 3 \le \ell - 1$), and the prefactor in (46) is strictly positive. Exact expansion of (47) in $\mathbb{Z}[J, Y, Q]$ (`verify.py` `[4]`, with every monomial printed in full in Appendix A and `check_output.txt`) shows:
- For $D = 10$, $P_{10}(J, Y, Q)$ (total degree $11$, partial degrees $(6, 10, 5)$) has $182$ nonzero monomials, all with strictly positive integer coefficients (minimum $20$, constant term $P_{10}(0, 0, 0) = 47658240$). Hence $E_R > 0$ and $h_\ell > 0$ for all $j \ge 0$ and $\ell \ge 3$, proving (2).
- For $D = 11$, $P_{11}(J, Y, Q)$ has $182$ nonzero monomials, of which $9$ are negative, all with $J$-exponent $0$ and $Q$-exponent at most $2$. Partition $\{(J, Y, Q) \in \mathbb{Z}_{\ge 0}^3 : J \ge 1 \text{ or } Y + Q \ge 3\}$ into five subsets:
  1. $J \ge 1$: $P_{11}(1 + J', Y, Q)$ has $181$ nonzero monomials, all strictly positive (minimum $20$), constant term $P_{11}(1, 0, 0) = 0$, and strictly positive linear coefficients $(77045760, 11916288, 17694720)$ in $(J', Y, Q)$. Thus $P_{11}(1 + J', Y, Q) > 0$ for all $(J', Y, Q) \in \mathbb{Z}_{\ge 0}^3 \setminus \{(0, 0, 0)\}$. At $j = 1, \ell = 3$ (i.e. $(n, j) = (8, 1)$), the sum (45) has the single term $R = 3$ ($(J', Y, Q) = (0, 0, 0)$), so $h_3 = 0$. For $j = 1, \ell \ge 4$ (so $Y + Q = \ell - 3 \ge 1$) and for $j \ge 2, \ell \ge 3$ (so $J' \ge 1$), every $E_R > 0$, so $h_\ell > 0$.
  2. $J = 0, Q \ge 3$: $P_{11}(0, Y, 3 + Q')$ has $48$ nonzero monomials, all strictly positive (minimum $1536$, constant term $114451380$).
  3. $J = 0, Q = 0, Y \ge 3$: $P_{11}(0, 3 + T, 0)$ has $11$ terms, all strictly positive (minimum $1536$, constant term $19142304480$).
  4. $J = 0, Q = 1, Y \ge 2$: $P_{11}(0, 2 + T, 1)$ has $11$ terms, all strictly positive (minimum $1536$, constant term $3564284310$).
  5. $J = 0, Q = 2, Y \ge 1$: $P_{11}(0, 1 + T, 2)$ has $11$ terms, all strictly positive (minimum $1536$, constant term $203682600$).

  Pieces 2–5 cover every $j = 0, \ell \ge 6$ (since $Y + Q = \ell - 3 \ge 3$), giving $h_\ell > 0$. The only remaining pairs are $j = 0, \ell \in \{3, 4, 5\}$, i.e. $(n, j) \in \{(7, 0), (9, 0), (11, 0)\}$. Direct exact evaluation (`verify.py` `[5]`) confirms all six negative values: $B_{3,0}^{11} = -1/240$, $B_{5,0}^{11} = -1/5120$, $B_{6,1}^{11} = -1/107520$, $B_{7,0}^{11} = -169/8601600$, $B_{9,0}^{11} = -6791/2642411520$, and $B_{11,0}^{11} = -23815349/104639496192000$. $\square$

### 6.3. Closed-string positivity and dimensional descent

**Theorem 6.3 (Gegenbauer positivity of $(R_n^{\mathrm{I}})^2$).** *For every integer $D \in \{4, 5, \dots, 11\}$ and every integer $n \ge 1$, the expansion (40) satisfies $C_{n,J}^{(D)} = 0$ for all odd $J$ and $C_{n,J}^{(D)} \ge 0$ for all even $0 \le J \le 2n - 2$.*

*Proof.* Since $(R_n^{\mathrm{I}}(x))^2$ is even and $C_J^{(\nu)}(-x) = (-1)^J C_J^{(\nu)}(x)$, $C_{n,J}^{(D)} = 0$ for odd $J$. For any $d \ge 3$ ($\nu = (d - 2)/2$), let $\mathcal{H}_J(\mathbb{R}^d)$ be the real space of harmonic homogeneous polynomials of degree $J$ on $\mathbb{R}^d$, and let $\{Y_{J, \alpha}\}_{\alpha = 1}^{\dim \mathcal{H}_J(\mathbb{R}^d)}$ be a real orthonormal basis with respect to the normalized surface measure $d\sigma$ on $S^{d-1}$. By the spherical-harmonic addition theorem,
$$
C_J^{(\nu)}(n \cdot m) = \frac{C_J^{(\nu)}(1)}{\dim \mathcal{H}_J(\mathbb{R}^d)} \sum_{\alpha = 1}^{\dim \mathcal{H}_J(\mathbb{R}^d)} Y_{J, \alpha}(n)\, Y_{J, \alpha}(m) \qquad (n, m \in S^{d-1}), \tag{48}
$$
with $C_J^{(\nu)}(1) = (2\nu)_J / J! > 0$.

First work in $D = 11$ ($d = 10$, $\nu = 4$, sphere $S^9$). If $n \notin \{3, 5, 6, 7, 9, 11\}$, Proposition 6.2(3) gives $B_{n,j}^{11} \ge 0$ for all $j$, so by (48), $R_n^{\mathrm{I}}(\hat u \cdot \hat v) = \sum_\beta w_\beta \psi_\beta(\hat u) \psi_\beta(\hat v)$ on $S^9$ with $w_\beta > 0$ and real continuous $\psi_\beta$; squaring gives $(R_n^{\mathrm{I}}(\hat u \cdot \hat v))^2 = \sum_{\beta, \beta'} w_\beta w_{\beta'} (\psi_\beta \psi_{\beta'})(\hat u)(\psi_\beta \psi_{\beta'})(\hat v)$. If $n \in \{3, 5, 6, 7, 9, 11\}$, exact rational expansion of $(R_n^{\mathrm{I}}(x))^2$ in $C_J^{(4)}(x)$ (reconstructed identically via the three-term Gegenbauer recurrence in `verify.py` `[5]`) shows that every even-$J$ coefficient $C_{n,J}^{(11)}$ is strictly positive:

| $n$ | $J$ | $C_{n,J}^{(11)}$ (exact) |
|---:|---:|---|
| $3$ | $0$ | `49/23040` |
| $3$ | $2$ | `13/17920` |
| $3$ | $4$ | `9/35840` |
| $5$ | $0$ | `41903/734003200` |
| $5$ | $2$ | `1927/56623104` |
| $5$ | $4$ | `565/28311552` |
| $5$ | $6$ | `40625/4359979008` |
| $5$ | $8$ | `3125/1245708288` |
| $6$ | $0$ | `14407/1032192000` |
| $6$ | $2$ | `42577/4128768000` |
| $6$ | $4$ | `439/63078400` |
| $6$ | $6$ | `3987/1009254400` |
| $6$ | $8$ | `783/468582400` |
| $6$ | $10$ | `729/1874329600` |
| $7$ | $0$ | `1479432089/355140108288000` |
| $7$ | $2$ | `78765967/21743271936000` |
| $7$ | $4$ | `1958054357/717527973888000` |
| $7$ | $6$ | `298288921/169597521100800` |
| $7$ | $8$ | `261063131/282662535168000` |
| $7$ | $10$ | `40353607/115158810624000` |
| $7$ | $12$ | `40353607/565325070336000` |
| $9$ | $0$ | `10252831904113/17455846602571776000` |
| $9$ | $2$ | `2117996593039/3394192394944512000` |
| $9$ | $4$ | `1138738540193/2074228685799424000` |
| $9$ | $6$ | `91970045703/220122227880755200` |
| $9$ | $8$ | `3400369030413/12326844761322291200` |
| $9$ | $10$ | `80414473571379/523890902356197376000` |
| $9$ | $12$ | `804930635979/11906611417186304000` |
| $9$ | $14$ | `1453989095217/69607882131243008000` |
| $9$ | $16$ | `94143178827/27843152852497203200` |
| $11$ | $0$ | `1942412561344599653887/15329193828641815501209600000` |
| $11$ | $2$ | `56575643439476088499/380062656908474764492800000` |
| $11$ | $4$ | `219515629324178694991/1520250627633899057971200000` |
| $11$ | $6$ | `241459995016371328373/1976325815924068775362560000` |
| $11$ | $8$ | `906780492334904951863/9881629079620343876812800000` |
| $11$ | $10$ | `18055370846621789131/296274593216130239692800000` |
| $11$ | $12$ | `18642320469394894625837/531961032119561845368422400000` |
| $11$ | $14$ | `14458353504863310317/861475355659209466183680000` |
| $11$ | $16$ | `1800393961018145581/287158451886403155394560000` |
| $11$ | $18$ | `35886739023449857741/22144984142533796277780480000` |
| $11$ | $20$ | `505447028499293771/2331050962371978555555840000` |

Hence, by (48), for *every* $n \ge 1$ we have $(R_n^{\mathrm{I}}(\hat u \cdot \hat v))^2 = \sum_\gamma \tilde w_\gamma \phi_\gamma(\hat u) \phi_\gamma(\hat v)$ on $S^9$ with finitely many $\tilde w_\gamma > 0$ and real continuous $\phi_\gamma$.

Now let $D \in \{4, \dots, 11\}$ ($d = D - 1 \le 10$) and embed $S^{d-1} \hookrightarrow S^9$ isometrically via $\iota(n) = (n, 0, \dots, 0)$, so $\iota(n) \cdot \iota(m) = n \cdot m$. Integrating (40) against $Y_{J, 1}(n) Y_{J, 1}(m)\, d\sigma(n)\, d\sigma(m)$ on $S^{d-1} \times S^{d-1}$ and using (48) and orthonormality of $\{Y_{J', \alpha}\}$ gives
$$
\frac{C_J^{(\nu)}(1)}{\dim \mathcal{H}_J(\mathbb{R}^d)}\, C_{n,J}^{(D)} = \sum_\gamma \tilde w_\gamma \left(\int_{S^{d-1}} \phi_\gamma(\iota(n))\, Y_{J, 1}(n)\, d\sigma(n)\right)^2 \ge 0,
$$
so $C_{n,J}^{(D)} \ge 0$ for every even $0 \le J \le 2n - 2$. (Note that for $D \le 10$ the same argument starting from $S^8$ and Proposition 6.2(2) bypasses the six exceptional levels, and for $D \le 8$ starting from $S^6$ and Proposition 6.2(1) bypasses the first-exit polynomials altogether.) $\square$

---

## 7. Full Unitary Factorization (Proof of Theorem 3.1(b))

**Massless poles.** Since $F_M$ and $F_{\sqrt{k} M}$ are holomorphic across $s = 0$ (away from $t, u \in M^2 \mathbb{Z}_{\ge 1}$) by Proposition 4.1(1), the $s = 0$ residue of both $\mathcal{M}_{\mathrm{I}}$ and $\mathcal{M}_{\mathrm{II}}$ equals that of $\mathcal{M}_{\mathrm{EH}}$, which factorizes solely over the single $\mathrm{SO}(D-2)$ massless Einstein graviton by Lemma 2.2(2). (At $(s, t) = (0, m M^2)$, Proposition 4.1(2) shows $F_M - M^{-6} q_m(\hat s)^2/(m - \hat t)$ is holomorphic, so the $s = 0$ pole is still purely that of $\mathcal{M}_{\mathrm{EH}}$.) By $S_4$ symmetry, the $t = 0$ and $u = 0$ poles factorize identically.

**Massive poles of Family I.** Let $D \in \{7, 8, 9, 10, 11\}$ and $c \in [c_-(D), c_+(D)]$. Fix a level $n \in \mathbb{Z}_{\ge 1}$ and set $m_n := \sqrt{n}\, M$, so $s = m_n^2 = n M^2$. Because $0 \in [c_-(D), c_+(D)]$ for every $D \in \{7, 8, 9, 10, 11\}$, we have $\tilde c_n := c/n \in [c_-(D), c_+(D)]$. By (14), (21), and Proposition 4.1(2), in the CM frame (27) (where $x_t = -n_{\mathrm{in}} \cdot n_{\mathrm{out}}$, writing $n_{\mathrm{in}}, n_{\mathrm{out}} \in S^{d-1}$ to distinguish from the level index $n$, and using $(R_n^{\mathrm{I}}(-x))^2 = (R_n^{\mathrm{I}}(x))^2$),
$$
\lim_{s \to m_n^2} (m_n^2 - s)\, \mathcal{M}_{\mathrm{I}}(p, h) = \frac{\pi G\, m_n^8}{2 M^4}\, \frac{16}{m_n^8}\big(\mathcal{R}^4 + \tilde c_n m_n^2 \mathcal{G}\big)\, \big(R_n^{\mathrm{I}}(n_{\mathrm{in}} \cdot n_{\mathrm{out}})\big)^2. \tag{49}
$$
By Proposition 5.3, all seven weights in (37) at $\tilde c = \tilde c_n$—namely $\lambda_\rho := r_\rho - \tilde c_n g_\rho$ ($\rho \in \{[0], [2], [2,2], [2,2,2], [4]\}$), $\lambda_{111} := 4 c_{111}$, and $\lambda_{\mathrm{odd}} := 4$—are nonnegative. By Theorem 6.3 and (48),
$$
\big(R_n^{\mathrm{I}}(n_{\mathrm{in}} \cdot n_{\mathrm{out}})\big)^2 = \sum_{\substack{0 \le J \le 2n - 2 \\ J \text{ even}}} \mu_{n, J} \sum_{\alpha = 1}^{\dim \mathcal{H}_J(\mathbb{R}^d)} Y_{J, \alpha}(n_{\mathrm{in}})\, Y_{J, \alpha}(n_{\mathrm{out}}), \qquad
\mu_{n, J} := \frac{C_J^{(\nu)}(1)}{\dim \mathcal{H}_J(\mathbb{R}^d)}\, C_{n, J}^{(D)} \ge 0.
$$
Writing $W_{111} := Z_{111}$, $U_\rho := \mathcal{W}_\rho$, $U_{111} := \Lambda^3(\mathbb{R}^d)$, and $U_{\mathrm{odd}} := \operatorname{Sym}^2_0(\mathbb{R}^d) \otimes \Lambda^3(\mathbb{R}^d)$, and retaining only pairs $(\sigma, J)$ with $\lambda_\sigma \mu_{n, J} > 0$, let $\mathcal{U}_{n, +}$ (for $\sigma \in \{[0], [2], [2,2], [2,2,2], [4]\}$) and $\mathcal{U}_{n, -}$ (for $\sigma \in \{111, \mathrm{odd}\}$) be the finite orthogonal direct sums of the real Euclidean $\mathrm{O}(d)$-representations $U_\sigma \otimes \mathcal{H}_J(\mathbb{R}^d)$, and define $\Phi_{n, \pm}(\tilde h_1, \tilde h_2, n_{\mathrm{in}}) \in \mathcal{U}_{n, \pm, \mathbb{C}}$ with $(\sigma, J)$-component
$$
\sqrt{\frac{\pi G\, m_n^8}{2 M^4}\, \lambda_\sigma \mu_{n, J}}\; W_\sigma(\tilde h_1, \tilde h_2, n_{\mathrm{in}}) \otimes \sum_\alpha Y_{J, \alpha}(n_{\mathrm{in}})\, Y_{J, \alpha}.
$$
(Since $Y_{J, \alpha}$ is a real orthonormal basis of $\mathcal{H}_J(\mathbb{R}^d)$, the map $n_{\mathrm{in}} \mapsto \sum_\alpha Y_{J, \alpha}(n_{\mathrm{in}}) Y_{J, \alpha}$ is $\mathrm{O}(d)$-equivariant and polynomial of even degree $J$ in $n_{\mathrm{in}}$.) Substituting into (49) gives
$$
\lim_{s \to m_n^2} (m_n^2 - s)\, \mathcal{M}_{\mathrm{I}}(p, h) = \sum_{\epsilon \in \{+, -\}} \big\langle \Phi_{n, \epsilon}(\tilde h_1, \tilde h_2, n_{\mathrm{in}}),\, \Phi_{n, \epsilon}(\tilde h_3, \tilde h_4, n_{\mathrm{out}}) \big\rangle. \tag{50}
$$

We verify every physical property of the intermediate states and three-point couplings in (50):
1. **Unitary $\mathrm{SO}(d)$ and $\mathrm{O}(d)$ decomposition, parity, and chiral pairs.** Since $\mathrm{O}(d)$ is compact, each $\mathcal{U}_{n, \epsilon}$ decomposes into a finite orthogonal direct sum of irreducible real orthogonal $\mathrm{O}(d)$-representations, and $\mathcal{U}_{n, \epsilon, \mathbb{C}}$ decomposes into a finite orthogonal direct sum of irreducible unitary $\mathrm{SO}(d)$-representations $\bigoplus_a V_a$ with respect to the positive-definite Hermitian inner product $(u, v) := \langle u, \overline{v} \rangle$. For physical scattering with $\tilde h_1 = \tilde h_1^{\mathrm{in}}$, $\tilde h_2 = \tilde h_2^{\mathrm{in}}$, $\tilde h_3 = (\tilde h_3^{\mathrm{out}})^*$, $\tilde h_4 = (\tilde h_4^{\mathrm{out}})^*$, reality of the coefficients of $\Phi_{n, \epsilon}$ gives $\Phi_{n, \epsilon}(\tilde h_3, \tilde h_4, n_{\mathrm{out}}) = \overline{\Phi_{n, \epsilon}(\tilde h_3^{\mathrm{out}}, \tilde h_4^{\mathrm{out}}, n_{\mathrm{out}})}$. Choosing a Hermitian-orthonormal basis $\{e_{a, I}\}$ of each $V_a$ and setting $\mathcal{M}_3(1, 2 \to X_{a, I}) := \eta_\epsilon (\Phi_{n, \epsilon}(\tilde h_1^{\mathrm{in}}, \tilde h_2^{\mathrm{in}}, n_{\mathrm{in}}), e_{a, I})$ (with $\eta_+ = 1$, $\eta_- = i$), (50) becomes
   $$
   \lim_{s \to m_n^2} (m_n^2 - s)\, \mathcal{M}_{\mathrm{I}} = \sum_a \sum_I \mathcal{M}_3(1, 2 \to X_{a, I})\, \overline{\mathcal{M}_3(3, 4 \to X_{a, I})}, \tag{51}
   $$
   matching (2) with strictly positive-norm states (in particular, in every $\mathrm{SO}(d)$ irrep $\rho$, the partial-wave residue matrix in [2, Eq. (13)] is a Gram matrix, hence positive semidefinite). Because $\mathcal{U}_{n, \epsilon}$ is a real $\mathrm{O}(d)$-representation, complex conjugation and spatial reflections preserve $\mathcal{U}_{n, \epsilon, \mathbb{C}}$; thus whenever an $\mathrm{SO}(d)$ irrep is chiral or complex (such as $(m_1, m_2, \pm m_3)$ with $m_3 > 0$ in $D = 7$, $d = 6$), both chiralities appear with equal multiplicity and conjugate, parity-related couplings (forming a single real $\mathrm{O}(d)$ multiplet).
2. **Spin bound $m_1 \le 2n + 2$.** In a standard Cartan subalgebra of $\mathfrak{so}(d)$ spanned by $i M_{12}, i M_{34}, \dots$, every weight $\mu$ of $\Lambda^r$ has $|\mu_1| \le 1$, so every weight of $U_\sigma$ satisfies $|\mu_1| \le 4$ ($\mathcal{W}_0$: $0$; $\mathcal{W}_1, \mathcal{W}_2, \mathcal{W}_3$: $\le 2$; $\mathcal{W}_4$: $\le 4$; $\Lambda^3$: $\le 1$; $\operatorname{Sym}^2_0 \otimes \Lambda^3$: $\le 3$). Every weight of $\mathcal{H}_J(\mathbb{R}^d)$ satisfies $|\mu_1| \le J \le 2n - 2$. Since weights of a tensor product add, every $\mathrm{SO}(d)$ irrep in $\mathcal{U}_{n, \pm, \mathbb{C}}$ has highest-weight first entry $m_1 \le J + 4 \le 2n + 2$.
3. **Bose symmetry.** Under $(1 \leftrightarrow 2)$, $(e_1, e_2, n_{\mathrm{in}}) \mapsto (e_2, e_1, -n_{\mathrm{in}})$, which leaves $s_0$, $T$, and $A = e_1 \wedge e_2 \wedge n_{\mathrm{in}}$ (since $e_2 \wedge e_1 \wedge (-n_{\mathrm{in}}) = +A$) invariant. Hence every $W_\sigma$ is invariant under $(\tilde h_1, \tilde h_2, n_{\mathrm{in}}) \mapsto (\tilde h_2, \tilde h_1, -n_{\mathrm{in}})$, and since $J$ is even, $Y_{J, \alpha}(-n_{\mathrm{in}}) = Y_{J, \alpha}(n_{\mathrm{in}})$. Thus every $\mathcal{M}_3(1, 2 \to X_{a, I})$ is symmetric under exchanging the two gravitons.
4. **Lorentz covariance, locality, gauge invariance, and Hermitian reality.** In an arbitrary Lorentz frame, for two all-outgoing null gravitons $(p_a, h_a), (p_b, h_b)$ with $P_{ab} := p_a + p_b$ and $P_{ab}^2 = -m_n^2$, we have $P_{ab} \cdot p_a = P_{ab} \cdot p_b = -m_n^2/2$. By Lemma 2.1(2) with $q = P_{ab}$, $\tilde h_{a, \mu\nu} = \frac{4}{m_n^4} P_{ab}^\alpha P_{ab}^\beta K_{a, \alpha\mu; \beta\nu}$ is a polynomial, Lorentz-covariant, gauge-invariant TT tensor in $P_{ab}^\perp$ (even in $p_a, p_b$), and $\hat q_{ab}^\mu := (p_b^\mu - p_a^\mu)/m_n \in P_{ab}^\perp$ satisfies $\hat q_{ab}^2 = 1$ (odd in $p_a, p_b$). Identifying $\mathbb{R}^d$ with the Euclidean subspace $P_{ab}^\perp$ (with metric $\eta_{\mu\nu} + P_{ab,\mu} P_{ab,\nu}/m_n^2$), for any real orthonormal basis $\{f_I\}$ of a real irreducible $\mathrm{O}(d)$-summand of $\mathcal{U}_{n, \epsilon}$, define the all-outgoing three-point vertex
   $$
   \mathcal{M}_3^{\mathrm{out}}(p_a, h_a; p_b, h_b; -P_{ab}, f_I) := \eta_\epsilon\, \big\langle \Phi_{n, \epsilon}(\tilde h_a, \tilde h_b, \hat q_{ab}),\, f_I \big\rangle \qquad (\eta_+ = 1,\; \eta_- = i).
   $$
   Since $\Phi_{n, +}$ is even in $\hat q_{ab}$ and $\Phi_{n, -}$ is odd in $\hat q_{ab}$ (reflecting even and odd derivative counts under $\partial_\mu \mapsto i p_\mu$), this vertex is a real polynomial in $(i p_a, i p_b, h_a, h_b, f_I)$ and satisfies (for real $p_a, p_b$) the Hermitian-Lagrangian reality condition $\overline{\mathcal{M}_3^{\mathrm{out}}(p_a, h_a; p_b, h_b; -P_{ab}, f_I)} = \mathcal{M}_3^{\mathrm{out}}(-p_a, h_a^*; -p_b, h_b^*; P_{ab}, f_I)$. In the CM frame (27), $\hat q_{12} = +n_{\mathrm{in}}$ and $\hat q_{34} = -n_{\mathrm{out}}$, so $\eta_\epsilon^2 \Phi_{n, \epsilon}(\tilde h_3, \tilde h_4, -n_{\mathrm{out}}) = +\Phi_{n, \epsilon}(\tilde h_3, \tilde h_4, n_{\mathrm{out}})$ for both $\epsilon = +$ ($1^2 \cdot 1 = 1$) and $\epsilon = -$ ($i^2 \cdot (-1) = 1$), reproducing (50) and (51) directly (and by polynomiality, also for complex $t$ on the $s = m_n^2$ locus).
5. **Other channels.** By $S_4$ crossing symmetry, the $t = n M^2$ and $u = n M^2$ poles factorize identically over the same spectrum and vertices.

**Necessity and $D \ge 12$.** At $n = 1$ ($s = M^2$), $R_1^{\mathrm{I}}(x) \equiv 1$ and $\tilde c_1 = c$, so (49) reduces to $\frac{\pi G M^4}{2} K_c$. Since $\pi G M^4 / 2 > 0$, Proposition 5.3 (including (39)) immediately gives necessity of $c \in [c_-(D), c_+(D)]$ for $D \in \{7, 8, 9, 10, 11\}$, the exact $s = M^2$ interval $[20/63, 5/13]$ for $D = 12$, and the nonexistence of any $c \in \mathbb{R}$ for $D \ge 13$.

**Massive poles of Family II.** Let $D \in \{7, 8, 9, 10\}$ with parameters as in (15). By (15), (21), and Proposition 4.1(2), the only massive $s$-channel poles lie at $s = n M^2$ ($n \in \mathbb{Z}_{\ge 1}$). If $k \nmid n$, only $F_M$ has a pole at $s = n M^2$, and the residue is $(1 - \lambda)$ times the residue of Family I at $(M, c_1)$, which factorizes as above since $1 - \lambda > 0$ and $c_1 \in [c_-(D), c_+(D)]$. If $n = k m$ ($m \in \mathbb{Z}_{\ge 1}$), the residue is the sum of $(1 - \lambda)$ times the level-$n$ residue of Family I at $(M, c_1)$ and $\lambda$ times the level-$m$ residue of Family I at $(\sqrt{k} M, c_2 / k)$ (since $c_2 M^2 = (c_2 / k)(\sqrt{k} M)^2$). Because $\lambda > 0$ and $c_2 / k \in [c_-(D), c_+(D)]$, taking the orthogonal direct sum of the two finite-dimensional intermediate-state spaces (with spins at most $\max(2n + 2, 2m + 2) = 2n + 2$) gives unitary factorization at every level $n \ge 1$. This completes the proof of Theorem 3.1. $\square$

---

## 8. Comparison with Dispersive Bounds, Context, and Scope

### 8.1. Certified numerical enclosures

Using the elementary integral-test inequality $\sum_{k=1}^N k^{-3} + \frac{1}{2(N+1)^2} < \zeta(3) < \sum_{k=1}^N k^{-3} + \frac{1}{2 N^2}$ at $N = 2000$ with $10^{18}$ directed-rounding integer arithmetic (cross-checked against 30 terms of Apéry's alternating series in `verify.py` `[6]`), we obtain $\zeta(3) \in [1.20205690, 1.20205691]$ and the certified enclosures in Table 2:

| $D$ | Family I $\alpha_4' M^4$ (exact) | Lower endpoint enclosure | Upper endpoint enclosure | Family II ($k=2$, sym / max) $\div \zeta(3)$ | [2, Eq. (31)] bound |
|---:|---|---|---|---|---|
| $7$ | $[-8\zeta(3),\, \frac{40}{3}\zeta(3)]$ | $[-9.616456,\, -9.616455]$ | $[16.027425,\, 16.027426]$ | $[-\frac{7}{2}, \frac{35}{6}]$ / $[-\frac{70}{13}, \frac{70}{11}]$ | $\lvert \alpha_4' M^4 \rvert \le 56$ |
| $8$ | $[-\frac{72}{11}\zeta(3),\, \frac{16}{3}\zeta(3)]$ | $[-7.868009,\, -7.868008]$ | $[6.410970,\, 6.410971]$ | $[-\frac{63}{22}, \frac{7}{3}]$ / $[-\frac{252}{71}, \frac{63}{19}]$ | — |
| $9$ | $[-\frac{49}{18}\zeta(3),\, \frac{21}{10}\zeta(3)]$ | $[-3.272267,\, -3.272266]$ | $[2.524319,\, 2.524320]$ | $[-\frac{343}{288}, \frac{147}{160}]$ / $[-\frac{1029}{712}, \frac{1029}{776}]$ | — |
| $10$ | $[-\frac{64}{65}\zeta(3),\, \frac{64}{55}\zeta(3)]$ | $[-1.183564,\, -1.183563]$ | $[1.398757,\, 1.398758]$ | $[-\frac{28}{65}, \frac{28}{55}]$ / $[-\frac{112}{185}, \frac{16}{25}]$ | $\lvert \alpha_4' M^4 \rvert \le 25$ |
| $11$ | $[0,\, \frac{6}{7}\zeta(3)]$ | $[0.000000,\, 0.000000]$ | $[1.030334,\, 1.030335]$ | — | — |

In both $D = 7$ and $D = 10$, the allowed ranges lie strictly inside the published dispersive causality bounds [2, Eq. (31)], as they must since both families satisfy all $k_{\mathrm{R}} \ge 2$ dispersive sum rules and $\mathrm{SO}(D-1)$ partial-wave positivity (with mass gap $M$ to the lightest massive state, which is also the lightest $m_1 > 2$ state, since $W_{[4]}$ appears at $s = M^2$). Conversely, Table 2 gives rigorous primal inner bounds (lower bounds on the maximal and upper bounds on the minimal $\alpha_4' M^4$) compatible with four-point tree-level dispersive bootstrap axioms at $\alpha_2 = \alpha_4 = 0$.

### 8.2. Remarks on Regge causality, double/triple copy, and $D = 11$

- **Why $\mathcal{G} F_M$ alone fails.** In (38), $g_{[0]}, g_{[2,2]} > 0$ while $g_{[2]}, g_{[2,2,2]} < 0$, reflecting that $\mathcal{G} = 0$ at forward scattering (so the diagonal of its kernel vanishes identically). Without the positive diagonal supplied by $\mathcal{R}^4$, no nonzero multiple of $\mathcal{G}$ has a positive-semidefinite residue at $s = M^2$; this is also why $|\alpha_4' M^4|$ cannot be made arbitrarily large at fixed $M$ (consistent with [2, Eq. (31)]).
- **Regge and eikonal behavior.** Both families satisfy both the classical Regge growth (CRG) bound $O(s^2)$ [3, Secs. 1.4–1.5] and the strict twice-subtracted dispersive bound $\lim_{|s| \to \infty} \mathcal{M}(s, t)/s^2 = 0$ at fixed $t < 0$ (away from real poles; cf. [7, Sec. 1]). Because $\alpha_2 = \alpha_4 = 0$ and $F_M$ is analytic at $t = 0$, the $t$-channel massless pole is purely Einstein–Hilbert, so there is no modification to the long-range Shapiro time delay; moreover, at large $|s|$ and fixed $t \in [-T M^2, 0]$, the Lovelock deformation is suppressed to $O(1)$ (Family I) or $O(|s|^{2t/(k M^2)})$ (Family II), so for any compactly supported integrable wavepacket $\Psi(p)$, $\Delta \mathcal{M}_\Psi(s)/s = O(|s|^{-1}) \to 0$ as $|s| \to \infty$ with $|\operatorname{Im} s| \ge \delta M^2$.
- **Relation to [1].** In $D = 7$, $\mathcal{G}$ can be written as a double copy of parity-odd vector amplitudes, whereas for $D \ge 8$ it falls outside the pure-gluon double copy and enters via a triple-copy construction [1, Table II, Sec. V.B, Eqs. (55)–(58)]. Our constructions cover both $D = 7$ and the generic dimensions $D = 8, 9, 10$ (both signs, both families) as well as $D = 11$ ($\alpha_4' > 0$, Family I).
- **The $D = 11$ endpoint.** At $c = 0$, Theorem 3.1(b) also shows that the Type II Virasoro–Shapiro four-graviton amplitude itself has positive-semidefinite tree-level residues at all levels in $D = 11$ (even though the open-string $t_8$ scalar coefficient $(9 - d)/d = -1/10$ is negative and six open-string coefficients $B_{n,j}^{11}$ are negative), with the $[2]$ channel vanishing at $s = M^2$ ($r_{[2]} = 0$) and turning negative in $D = 12$ ($r_{[2]} = -5/27$).

### 8.3. What is not proved

1. **Dimensions $D \ge 12$ and $D = 11$ with $\alpha_4' < 0$.** We do not construct a tree-level UV four-graviton amplitude for $D \ge 12$ (nor prove a general no-go there; (39) rules out only the $s = M^2$ residue of $\mathcal{R}^4 + c M^2 \mathcal{G}$, and in $D = 12$ levels $n \ge 2$ of Family I for $c \in [20/63, 5/13]$ are not analyzed). In $D = 11$, Family I covers only $\alpha_4' \ge 0$ and Family II is unavailable because $c_-(11) = 0$, so $\alpha_4' < 0$ and exponential fixed-angle softness in $D = 11$ remain open.
2. **Higher multiplicity, loops, and nonperturbative unitarity.** Theorem 3.1 establishes consistency strictly at the level of the weakly coupled tree-level four-graviton amplitude (including factorization of all its poles into local three-point vertices). It does not establish $N \ge 5$ tree-level factorization, mixed amplitudes involving the massive states, loop-level finiteness/unitarity, the nonperturbative partial-wave upper bound $\operatorname{Im} a_\rho \le 2$, the nonperturbative smeared bound $|\mathcal{M}_\Psi(s)| \le C |s|$ of [2, Eq. (10)], or the existence of a worldsheet or full quantum gravity theory realizing $\mathcal{M}_{\mathrm{I}}$ or $\mathcal{M}_{\mathrm{II}}$.
3. **Optimality of the $\alpha_4' M^4$ intervals and $\alpha_2, \alpha_4 \ne 0$.** The intervals in Table 1 are exact (necessary and sufficient) for Family I, not for arbitrary tree-level four-graviton amplitudes, and we fix $\alpha_2 = \alpha_4 = 0$ (no Gauss–Bonnet or $C^3$ three-point couplings).
4. **Fixed-angle behavior of Family I and complex-$s$ fixed-angle behavior of Family II.** Family I has an $O(1)$ (not exponentially decaying) contribution at physical fixed angle; Family II eliminates this and achieves exponential decay in (17) for $\operatorname{Re}(s) > 0$ (in particular along real $s \to +\infty$ and in any sector $|\arg s| \le \pi/2 - \epsilon$).

---

## Appendix A. Complete Exact Certificate Polynomials

All polynomials below are generated and verified in exact integer arithmetic by `verify.py` (`[4]` and `[7]`) and match `check_output.txt` verbatim. Each entry `(a, b, c):k` denotes the monomial `k * J^a * Y^b * Q^c` (and `(b, c):k` denotes `k * Y^b * Q^c`), with every omitted monomial having coefficient `0`.

### A.1. Univariate $D = 11$ pieces ($J = 0$, $Q \in \{0, 1, 2\}$, 11 terms each, $T^{10}$ down to $T^0$)

```text
P_11(0, 3+T, 0) coeffs (T^10..T^0): [1536, 89472, 2296128, 34173504, 326292984, 2084341068, 8991902082, 25729624491, 46308414165, 46544085090, 19142304480]
P_11(0, 2+T, 1) coeffs (T^10..T^0): [1536, 80256, 1834944, 24155520, 202351128, 1123227924, 4160797326, 10063334145, 14961693906, 11942459505, 3564284310]
P_11(0, 1+T, 2) coeffs (T^10..T^0): [1536, 71040, 1419840, 16111296, 114378552, 526467420, 1570221210, 2931572679, 3149750547, 1604661030, 203682600]
```

### A.2. The 9 negative monomials of unshifted $P_{11}(J, Y, Q)$

```text
[((0, 4, 0), -2884074), ((0, 3, 0), -68742165), ((0, 2, 1), -43499418), ((0, 2, 0), -131245986), ((0, 1, 1), -62253660), ((0, 1, 0), -113764959), ((0, 0, 2), -201600), ((0, 0, 1), -27274320), ((0, 0, 0), -40245660)]
```

### A.3. $P_{11}(0, Y, 3 + Q)$ (48 nonzero terms, all strictly positive)

```text
P_11(0, Y, 3+Q) terms (Y,Q):c [48]: (10, 0):1536, (9, 1):6144, (9, 0):61824, (8, 2):9216, (8, 1):210432, (8, 0):1050816, (7, 3):6144, (7, 2):260352, (7, 1):2985024, (7, 0):9856512, (6, 4):1536, (6, 3):136704, (6, 2):2959680, (6, 1):22738848, (6, 0):55624536, (5, 4):24960, (5, 3):1167552, (5, 2):17344896, (5, 1):100389528, (5, 0):191773476, (4, 4):142080, (4, 3):4851840, (4, 2):56101584, (4, 1):258671328, (4, 0):387706854, (3, 4):412320, (3, 3):11228976, (3, 2):105047088, (3, 1):384054726, (3, 0):407782653, (2, 5):23040, (2, 4):1266144, (2, 3):21139536, (2, 2):144334200, (2, 1):379150662, (2, 0):181006728, (1, 5):120960, (1, 4):3489600, (1, 3):38709408, (1, 2):195839664, (1, 1):395518308, (1, 0):102122685, (0, 5):115200, (0, 4):2957760, (0, 3):29226240, (0, 2):134219520, (0, 1):261716400, (0, 0):114451380
```

### A.4. $P_{10}(J, Y, Q)$ (182 nonzero terms, all strictly positive)

```text
P_10(J, Y, Q) terms (J,Y,Q):c [182]: (6, 4, 0):20, (6, 3, 0):260, (6, 2, 0):1255, (6, 1, 0):2665, (6, 0, 0):2100, (5, 6, 0):80, (5, 5, 0):1352, (5, 4, 1):32, (5, 4, 0):9800, (5, 3, 1):416, (5, 3, 0):39890, (5, 2, 1):2248, (5, 2, 0):97445, (5, 1, 1):6064, (5, 1, 0):134393, (5, 0, 1):6720, (5, 0, 0):79380, (4, 7, 0):288, (4, 6, 1):288, (4, 6, 0):6640, (4, 5, 1):4816, (4, 5, 0):64920, (4, 4, 2):32, (4, 4, 1):34712, (4, 4, 0):350440, (4, 3, 2):416, (4, 3, 1):140316, (4, 3, 0):1136892, (4, 2, 2):2248, (4, 2, 1):340000, (4, 2, 0):2241595, (4, 1, 2):6064, (4, 1, 1):478208, (4, 1, 0):2504505, (4, 0, 2):9600, (4, 0, 1):304320, (4, 0, 0):1217460, (3, 8, 0):384, (3, 7, 1):768, (3, 7, 0):12480, (3, 6, 2):384, (3, 6, 1):18816, (3, 6, 0):165392, (3, 5, 2):6336, (3, 5, 1):194624, (3, 5, 0):1193928, (3, 4, 2):46624, (3, 4, 1):1105312, (3, 4, 0):5211976, (3, 3, 2):198352, (3, 3, 1):3755808, (3, 3, 0):14236190, (3, 2, 2):518432, (3, 2, 1):7704272, (3, 2, 0):23975883, (3, 1, 2):793952, (3, 1, 1):8912320, (3, 1, 0):22934167, (3, 0, 3):5760, (3, 0, 2):552000, (3, 0, 1):4505280, (3, 0, 0):9571500, (2, 9, 0):256, (2, 8, 1):768, (2, 8, 0):13440, (2, 7, 2):768, (2, 7, 1):31104, (2, 7, 0):233952, (2, 6, 3):256, (2, 6, 2):21888, (2, 6, 1):447584, (2, 6, 0):2104848, (2, 5, 3):4224, (2, 5, 2):244416, (2, 5, 1):3331888, (2, 5, 0):11434712, (2, 4, 3):30784, (2, 4, 2):1436864, (2, 4, 1):14756568, (2, 4, 0):39959580, (2, 3, 3):128352, (2, 3, 2):5029184, (2, 3, 1):40923404, (2, 3, 0):91013968, (2, 2, 3):363040, (2, 2, 2):10829608, (2, 2, 1):70333360, (2, 2, 0):131120982, (2, 1, 3):683904, (2, 1, 2):13354912, (2, 1, 1):68829384, (2, 1, 0):108804782, (2, 0, 4):2880, (2, 0, 3):569280, (2, 0, 2):7194480, (2, 0, 1):29405040, (2, 0, 0):39703800, (1, 9, 0):7936, (1, 8, 1):23808, (1, 8, 0):197376, (1, 7, 2):23808, (1, 7, 1):525696, (1, 7, 0):2152512, (1, 6, 3):7936, (1, 6, 2):459264, (1, 6, 1):4985216, (1, 6, 0):13605408, (1, 5, 3):130944, (1, 5, 2):3700992, (1, 5, 1):26790912, (1, 5, 0):55405440, (1, 4, 3):868288, (1, 4, 2):16480320, (1, 4, 1):90426608, (1, 4, 0):151980264, (1, 3, 3):3167904, (1, 3, 2):44953392, (1, 3, 1):198792552, (1, 3, 0):282171968, (1, 2, 4):57600, (1, 2, 3):7204576, (1, 2, 2):76808016, (1, 2, 1):279874568, (1, 2, 0):341909832, (1, 1, 4):316800, (1, 1, 3):9795072, (1, 1, 2):76447728, (1, 1, 1):230371560, (1, 1, 0):244347744, (1, 0, 4):365760, (1, 0, 3):5845440, (1, 0, 2):33777360, (1, 0, 1):84296400, (1, 0, 0):78023520, (0, 10, 0):3072, (0, 9, 1):12288, (0, 9, 0):86016, (0, 8, 2):18432, (0, 8, 1):308736, (0, 8, 0):1052160, (0, 7, 3):12288, (0, 7, 2):410112, (0, 7, 1):3340032, (0, 7, 0):7415808, (0, 6, 4):3072, (0, 6, 3):238080, (0, 6, 2):3849984, (0, 6, 1):20470656, (0, 6, 0):33486528, (0, 5, 4):50688, (0, 5, 3):1888512, (0, 5, 2):20025216, (0, 5, 1):78814272, (0, 5, 0):101974272, (0, 4, 4):326400, (0, 4, 3):8082048, (0, 4, 2):63895488, (0, 4, 1):199909056, (0, 4, 0):214413120, (0, 3, 4):1134720, (0, 3, 3):20826816, (0, 3, 2):130773888, (0, 3, 1):339430464, (0, 3, 0):311331072, (0, 2, 5):23040, (0, 2, 4):2533248, (0, 2, 3):33880512, (0, 2, 2):172105536, (0, 2, 1):378262272, (0, 2, 0):301966080, (0, 1, 5):126720, (0, 1, 4):3612672, (0, 1, 3):33305664, (0, 1, 2):135730944, (0, 1, 1):253601664, (0, 1, 0):177340032, (0, 0, 5):138240, (0, 0, 4):2280960, (0, 0, 3):15102720, (0, 0, 2):49196160, (0, 0, 1):77846400, (0, 0, 0):47658240
```

### A.5. $P_{11}(1 + J, Y, Q)$ (181 nonzero terms, all strictly positive; constant term $0$)

```text
P_11(1+J, Y, Q) terms (J,Y,Q):c [181]: (6, 4, 0):20, (6, 3, 0):260, (6, 2, 0):1255, (6, 1, 0):2665, (6, 0, 0):2100, (5, 6, 0):80, (5, 5, 0):1332, (5, 4, 1):32, (5, 4, 0):9600, (5, 3, 1):416, (5, 3, 0):39415, (5, 2, 1):2248, (5, 2, 0):98545, (5, 1, 1):6064, (5, 1, 0):140288, (5, 0, 1):6720, (5, 0, 0):85680, (4, 7, 0):288, (4, 6, 1):288, (4, 6, 0):6808, (4, 5, 1):4744, (4, 5, 0):67280, (4, 4, 2):32, (4, 4, 1):33616, (4, 4, 0):364690, (4, 3, 2):416, (4, 3, 1):133478, (4, 3, 0):1190462, (4, 2, 2):2248, (4, 2, 1):319166, (4, 2, 0):2386792, (4, 1, 2):6064, (4, 1, 1):450468, (4, 1, 0):2753720, (4, 0, 2):9600, (4, 0, 1):295920, (4, 0, 0):1400160, (3, 8, 0):384, (3, 7, 1):768, (3, 7, 0):12384, (3, 6, 2):384, (3, 6, 1):18624, (3, 6, 0):165952, (3, 5, 2):6240, (3, 5, 1):190048, (3, 5, 0):1218840, (3, 4, 2):45088, (3, 4, 1):1065200, (3, 4, 0):5421936, (3, 3, 2):187864, (3, 3, 1):3582072, (3, 3, 0):15117896, (3, 2, 2):480008, (3, 2, 1):7305976, (3, 2, 0):26156528, (3, 1, 2):716336, (3, 1, 1):8510672, (3, 1, 0):26021440, (3, 0, 3):5760, (3, 0, 2):497280, (3, 0, 1):4435200, (3, 0, 0):11456640, (2, 9, 0):256, (2, 8, 1):768, (2, 8, 0):11840, (2, 7, 2):768, (2, 7, 1):27840, (2, 7, 0):202592, (2, 6, 3):256, (2, 6, 2):20160, (2, 6, 1):386688, (2, 6, 0):1854736, (2, 5, 3):4160, (2, 5, 2):213728, (2, 5, 1):2852496, (2, 5, 0):10423176, (2, 4, 3):29632, (2, 4, 2):1214480, (2, 4, 1):12699936, (2, 4, 0):38008400, (2, 3, 3):119696, (2, 3, 2):4184392, (2, 3, 1):35787912, (2, 3, 0):90698568, (2, 2, 3):328432, (2, 2, 2):9037720, (2, 2, 1):62985288, (2, 2, 0):137335984, (2, 1, 3):598304, (2, 1, 2):11318352, (2, 1, 1):63594432, (2, 1, 0):120506688, (2, 0, 4):2880, (2, 0, 3):481920, (2, 0, 2):6247680, (2, 0, 1):28362240, (2, 0, 0):46940160, (1, 9, 0):5632, (1, 8, 1):16896, (1, 8, 0):142592, (1, 7, 2):16896, (1, 7, 1):376704, (1, 7, 0):1568576, (1, 6, 3):5632, (1, 6, 2):325632, (1, 6, 1):3560064, (1, 6, 0):9963200, (1, 5, 3):91520, (1, 5, 2):2571968, (1, 5, 1):18895968, (1, 5, 0):41005616, (1, 4, 3):580480, (1, 4, 2):11083392, (1, 4, 1):63167712, (1, 4, 0):115476848, (1, 3, 3):2021600, (1, 3, 2):29563280, (1, 3, 1):140051040, (1, 3, 0):224549344, (1, 2, 4):57600, (1, 2, 3):4664608, (1, 2, 2):51365616, (1, 2, 1):204016608, (1, 2, 0):289732800, (1, 1, 4):302400, (1, 1, 3):6914240, (1, 1, 2):54124736, (1, 1, 1):177261888, (1, 1, 0):222782592, (1, 0, 4):316800, (1, 0, 3):4450560, (1, 0, 2):25706880, (1, 0, 1):69185280, (1, 0, 0):77045760, (0, 10, 0):1536, (0, 9, 1):6144, (0, 9, 0):48768, (0, 8, 2):9216, (0, 8, 1):171264, (0, 8, 0):633600, (0, 7, 3):6144, (0, 7, 2):221184, (0, 7, 1):1938432, (0, 7, 0):4456800, (0, 6, 4):1536, (0, 6, 3):123648, (0, 6, 2):2118144, (0, 6, 1):11697600, (0, 6, 0):18746208, (0, 5, 4):24960, (0, 5, 3):955392, (0, 5, 2):10549248, (0, 5, 1):41377152, (0, 5, 0):48942144, (0, 4, 4):142080, (0, 4, 3):3697728, (0, 4, 2):30021312, (0, 4, 1):89216256, (0, 4, 0):79651200, (0, 3, 4):412320, (0, 3, 3):8183040, (0, 3, 2):51817920, (0, 3, 1):120136128, (0, 3, 0):79075200, (0, 2, 5):23040, (0, 2, 4):978144, (0, 2, 3):12355584, (0, 2, 2):59035008, (0, 2, 1):104520960, (0, 2, 0):45017856, (0, 1, 5):120960, (0, 1, 4):1977600, (0, 1, 3):14036544, (0, 1, 2):46750848, (0, 1, 1):59480064, (0, 1, 0):11916288, (0, 0, 5):115200, (0, 0, 4):1543680, (0, 0, 3):8075520, (0, 0, 2):19745280, (0, 0, 1):17694720
```

---

## References

All equation and section numbers refer to the cited arXiv versions (verified against the arXiv TeX sources and, for [1, 2, 3, 4, 6], the compiled arXiv PDFs; typeset publisher PDFs were not separately opened). Crossref update checks on all six published DOIs returned zero errata or updates as of 2026-12-23.

1. J. J. M. Carrasco, S. S. Chava, A. Edison, E. Kloster, and S. Zekioğlu, *Entire Four-Graviton EFT from the Duality Between Color and Kinematics*, Phys. Rev. D **113**, 125008 (2026), arXiv:2601.09815v2 (v1: 14 Jan 2026; v2: 1 Jul 2026), https://arxiv.org/abs/2601.09815 — DOI: https://doi.org/10.1103/fxbh-9sgd
2. S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, and D. Simmons-Duffin, *Graviton partial waves and causality in higher dimensions*, Phys. Rev. D **108**, 026007 (2023), arXiv:2205.01495v1 (3 May 2022), https://arxiv.org/abs/2205.01495 — DOI: https://doi.org/10.1103/PhysRevD.108.026007
3. S. Dutta Chowdhury, A. Gadde, T. Gopalka, I. Halder, L. Janagal, and S. Minwalla, *Classifying and constraining local four photon and four graviton S-matrices*, JHEP **02** (2020) 114, arXiv:1910.14392v2 (v1: 31 Oct 2019; v2: 18 Nov 2019), https://arxiv.org/abs/1910.14392 — DOI: https://doi.org/10.1007/JHEP02(2020)114
4. N. Arkani-Hamed, L. Eberhardt, Y.-t. Huang, and S. Mizera, *On Unitarity of Tree-Level String Amplitudes*, JHEP **02** (2022) 197, arXiv:2201.11575v1 (27 Jan 2022), https://arxiv.org/abs/2201.11575 — DOI: https://doi.org/10.1007/JHEP02(2022)197
5. G. Mansfield, *Positivity of the Veneziano Amplitude in Ten Dimensions*, JHEP **07** (2025) 179, arXiv:2502.20372v2 (v1: 27 Feb 2025; v2: 17 Feb 2026), https://arxiv.org/abs/2502.20372 — DOI: https://doi.org/10.1007/JHEP07(2025)179 *(Context only; not invoked in the proof.)*
6. Q. Chen and Y. Yin, *Exact All-Level Positivity of the Bosonic Veneziano Amplitude*, arXiv:2608.25183v1 (25 Aug 2026), preprint, https://arxiv.org/abs/2608.25183 *(Unrefereed; method inspiration only, not invoked as a theorem in the proof.)*
7. K. Häring and A. Zhiboedov, *Gravitational Regge bounds*, SciPost Phys. **16**, 034 (2024), arXiv:2202.08280v2 (v1: 16 Feb 2022; v2: 3 Aug 2022), https://arxiv.org/abs/2202.08280 — DOI: https://doi.org/10.21468/SciPostPhys.16.1.034 *(Context only.)*
