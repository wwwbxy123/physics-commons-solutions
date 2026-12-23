# Rigorous Existence of an Exponentially Growing $\ell = 2$ Mode in the Osipkov–Merritt Plummer Sphere (PC-90440)

## 1. Main Result

We work in units $G = M = b = 1$ with the Plummer potential and density
$$U_0(r) = -\frac{1}{\sqrt{1+r^2}}, \qquad \Psi(r) := -U_0(r) = \frac{1}{\sqrt{1+r^2}}, \qquad \rho_0(r) = \frac{3}{4\pi}(1+r^2)^{-5/2},$$
and, for an anisotropy radius $r_a > 0$, the Osipkov–Merritt distribution function $f_0(x,v) = F(\mathcal{Q}(x,v))$, where
$$\mathcal{Q}(x,v) = -E(x,v) - \frac{L(x,v)^2}{2 r_a^2}, \qquad E(x,v) = \frac{|v|^2}{2} + U_0(|x|), \qquad \mathbf{L}(x,v) = x \times v, \qquad L = |\mathbf{L}|,$$
with $F(\mathcal{Q}) = 0$ for $\mathcal{Q} \le 0$ and, for $0 < \mathcal{Q} \le 1$,
$$F(\mathcal{Q}) = \frac{3}{8\sqrt{2}\,\pi^3}\left[\frac{128}{7}\left(1 - \frac{1}{r_a^2}\right)\mathcal{Q}^{7/2} + \frac{8}{r_a^2}\mathcal{Q}^{3/2}\right].$$
Let $\Omega := \{(x,v) \in \mathbb{R}^6 : \mathcal{Q}(x,v) > 0\}$. For $r_a > r_* := \sqrt{13}/4$, $F'(\mathcal{Q}) > 0$ on $(0,1]$, and the weighted phase space is
$$X := \left\{ g : \mathbb{R}^6 \to \mathbb{C} \text{ measurable},\ g = 0 \text{ a.e. on } \mathbb{R}^6 \setminus \Omega,\ \|g\|_X^2 := \iint_\Omega \frac{|g(x,v)|^2}{F'(\mathcal{Q}(x,v))}\,dx\,dv < \infty \right\}.$$

**Theorem 1 (Certified radial-orbit instability, Milestones 1 and 2).**
Let $r_a = R_{\mathrm{inst}} := \frac{103}{100} = 1.03 > r_* = \frac{\sqrt{13}}{4}$ (and likewise $r_a = 1$, with the enclosures stated below). The linearized gravitational Vlasov–Poisson system around the Osipkov–Merritt Plummer steady state $f_0$,
$$\partial_t g + v \cdot \nabla_x g - \nabla U_0 \cdot \nabla_v g = \nabla U_g \cdot \nabla_v f_0, \qquad \Delta U_g = 4\pi \int_{\mathbb{R}^3} g\,dv, \qquad \lim_{|x|\to\infty} U_g(t,x) = 0,$$
admits a purely growing, real-valued, axisymmetric quadrupole ($\ell = 2$, $m = 0$) mode $g(t,x,v) = e^{\gamma_* t}\hat g(x,v) = \operatorname{Re}(e^{\lambda t}\hat g(x,v))$ with $\lambda = \gamma_* \in \mathbb{R}$ and $0 \ne \hat g \in X$ supported in $\operatorname{supp} f_0 = \overline{\Omega}$, satisfying:
- For $r_a = \frac{103}{100} = 1.03$: $\lambda = \gamma_* \in \bigl(\frac{1}{100000},\, \frac{1}{6}\bigr)$ (in particular $\operatorname{Re}\lambda > 10^{-5} > 0$).
- For $r_a = 1$: $\lambda = \gamma_* \in \bigl(\frac{1}{10000},\, \frac{1}{6}\bigr)$ (in particular $\operatorname{Re}\lambda > 10^{-4} > 0$).

More precisely, $\hat g$ is real-valued, $\hat g \in X \cap L^1(\mathbb{R}^6) \cap C_0(\mathbb{R}^6)$ with $\hat g = 0$ on $\mathbb{R}^6 \setminus \Omega$; its spatial density $\rho_{\hat g}(x) = \int_{\mathbb{R}^3} \hat g(x,v)\,dv$ lies in $L^1(\mathbb{R}^3) \cap L^6(\mathbb{R}^3) \cap C_0(\mathbb{R}^3)$ and is of the form $\varrho(|x|) Y_{2,0}(x/|x|)$; its Newtonian potential $U_{\hat g}(x) = -\int_{\mathbb{R}^3} \frac{\rho_{\hat g}(y)}{|x-y|}\,dy$ is nonzero, of the form $\phi_*(|x|) Y_{2,0}(x/|x|)$, lies in $\dot H^1(\mathbb{R}^3) \cap W^{2,2}_{\mathrm{loc}}(\mathbb{R}^3) \cap W^{2,6}_{\mathrm{loc}}(\mathbb{R}^3) \cap C^1_0(\mathbb{R}^3)$ with $\Delta U_{\hat g} = 4\pi \rho_{\hat g}$ strongly in $L^2(\mathbb{R}^3) \cap L^6(\mathbb{R}^3)$ and $U_{\hat g}(x) \to 0$ as $|x| \to \infty$; and $g(t) = e^{\gamma_* t}\hat g$ satisfies the linearized Vlasov equation simultaneously (i) strongly in $X$ (with $\hat g$ in the domain of the transport generator on $X$), (ii) in the sense of distributions on $\mathbb{R} \times \mathbb{R}^6$, and (iii) classically along every characteristic curve of the unperturbed Hamiltonian flow.

**Scope and relation to the milestones.** This establishes $R_{\mathrm{inst}} = 1.03$ (clearing Milestone 1, $r_a > r_* \approx 0.9014$, and Milestone 2, $R_{\mathrm{inst}} \ge 0.95$). Because monotonicity of instability in $r_a$ is not proved, Theorem 1 asserts instability at the explicitly certified values of $r_a$ only; it does not establish an upper stability bound $R_{\mathrm{stab}}$ (Milestones 3–6 remain open here). For context, the numerical linear-response study of Petersen, Roule, Fouvry, Pichon, and Tep (arXiv:2311.10630, Section 3.1 and Fig. 1) reports an $\ell = 2$ instability threshold of $r_a/b_c = 1.035$, while their $N$-body runs (Section 3.3.1) did not detect an instability at $r_a/b_c = 1.0$. For broader background on stability and instability results for self-gravitating collisionless equilibria, see Rein (2023).

**Proof strategy.** For real $\gamma > 0$, we formulate the linearized eigenvalue problem as the fixed-point equation $M(\gamma)\Phi = \Phi$ for the Kalnajs response operator $M(\gamma)$ on $\mathcal{H} = \dot H^1(\mathbb{R}^3)$, restricted to the closed $\ell = 2, m = 0$ subspace $\mathcal{H}_{2,0}$. We prove that $M_2(\gamma) := M(\gamma)|_{\mathcal{H}_{2,0}}$ is compact, self-adjoint, and operator-norm continuous in $\gamma \in (0,\infty)$, with $\mu(\gamma) := \sup_{\|\Phi\|_{\mathcal{H}}=1} \langle \Phi, M_2(\gamma)\Phi\rangle_{\mathcal{H}}$ satisfying $\mu(1/6) < 1$ by an elementary analytic estimate. By the variational principle on the *full* infinite-dimensional operator $M_2(\gamma_0)$, a single smooth trial potential $\Phi \in \mathcal{H}_{2,0}$ satisfying $\langle \Phi, M_2(\gamma_0)\Phi\rangle_{\mathcal{H}} > \|\Phi\|_{\mathcal{H}}^2$ implies $\mu(\gamma_0) > 1$ — **no radial-basis truncation or matrix-determinant test is needed**. By the intermediate value theorem, $\mu(\gamma_*) = 1$ for some $\gamma_* \in (\gamma_0, 1/6)$; compactness and self-adjointness yield a nonzero eigenfunction $\Phi_* \in \mathcal{H}_{2,0}$ with $M(\gamma_*)\Phi_* = \Phi_*$, from which $\hat g \in X$ is reconstructed directly. We take the two-term rational trial potential
$$\Phi(x) = \phi(|x|) Y_{2,0}(x/|x|), \qquad \phi(r) = \frac{r^2}{(9/4 + r^2)^2} + \frac{r^2}{(25 + r^2)^2},$$
and certify $\langle \Phi, M_2(\gamma_0)\Phi\rangle_{\mathcal{H}} > \|\Phi\|_{\mathcal{H}}^2$ using an exact, singularity-free algebraic parametrization of all Plummer orbits in $s = \sqrt{1+r^2}$, rigorous Parseval and tail bounds for all radial resonance numbers $n_1 \in \mathbb{Z}$ and for the core and outer-orbit tails, and validated real ball arithmetic (`python-flint` `arb` and `arb_series`) in `verify.py`.

---

## 2. Equilibrium Properties and Exact Velocity Moments

For $r > 0$, $U_0'(r) = r(1+r^2)^{-3/2}$ and $\Delta U_0(r) = r^{-2}\frac{d}{dr}(r^3(1+r^2)^{-3/2}) = 3(1+r^2)^{-5/2} = 4\pi \rho_0(r)$ (extending smoothly to $r = 0$ since $U_0(x) = -(1+|x|^2)^{-1/2} \in C^\infty(\mathbb{R}^3)$). Moreover,
$$\partial_i \partial_j U_0(x) = \frac{\delta_{ij}}{(1+r^2)^{3/2}} - \frac{3 x_i x_j}{(1+r^2)^{5/2}},$$
so for every $\xi \in \mathbb{R}^3$, $|\nabla^2 U_0(x)\xi| \le 2|\xi|$ (the eigenvalues of $\nabla^2 U_0(x)$ are $(1+r^2)^{-3/2} \in (0,1]$ and $(1-2r^2)(1+r^2)^{-5/2} \in [-2,1]$). Thus the Hamiltonian vector field $V_0(x,v) = (v, -\nabla U_0(x))$ is $C^\infty$ and globally Lipschitz on $\mathbb{R}^6$.

Differentiating $F$ on $(0,1]$ yields
$$F'(\mathcal{Q}) = \frac{3}{8\sqrt{2}\,\pi^3}\left[64\left(1 - \frac{1}{r_a^2}\right)\mathcal{Q}^{5/2} + \frac{12}{r_a^2}\mathcal{Q}^{1/2}\right] = \frac{3}{2\sqrt{2}\,\pi^3}\,\mathcal{Q}^{1/2}\left[16\left(1 - \frac{1}{r_a^2}\right)\mathcal{Q}^2 + \frac{3}{r_a^2}\right].$$
Since $F(\mathcal{Q}) = O(\mathcal{Q}^{3/2})$ and $F'(\mathcal{Q}) = O(\mathcal{Q}^{1/2})$ as $\mathcal{Q} \to 0^+$, $F \in C^1((-\infty, 1])$ (indeed $C^1(\mathbb{R})$ if extended smoothly above $1$, and $\mathcal{Q}(x,v) \le \Psi(|x|) \le 1$ everywhere on $\mathbb{R}^6$) with $F'(\mathcal{Q}) = 0$ for $\mathcal{Q} \le 0$. For $r_a > r_* = \sqrt{13}/4$, $F'(\mathcal{Q}) > 0$ for all $\mathcal{Q} \in (0,1]$; for $r_a \ge 1$, both terms in the bracket are nonnegative and $F'$ is strictly increasing on $[0,1]$. In particular, $f_0 \in C^1(\mathbb{R}^6)$. Since $\mathbf{L} \times x = (x \times v) \times x = |x|^2 v - (x \cdot v)x$ and $\frac{1}{2}L^2 = \frac{1}{2}(|x|^2|v|^2 - (x\cdot v)^2)$, we have
$$\nabla_v f_0(x,v) = -F'(\mathcal{Q}(x,v))\left(v + \frac{\mathbf{L} \times x}{r_a^2}\right) \qquad \text{for all } (x,v) \in \mathbb{R}^6.$$
Note that $\operatorname{supp} f_0 = \overline{\Omega} = \{\mathcal{Q} \ge 0\}$: if $\mathcal{Q}(x,v) = 0$, then for every $\theta \in (0,1)$, $\mathcal{Q}(x,\theta v) = (1-\theta^2)\Psi(|x|) > 0$. Also $\partial\Omega = \{\mathcal{Q} = 0\}$ has Lebesgue measure zero in $\mathbb{R}^6$, as each $x$-slice is an ellipsoid in $\mathbb{R}^3$ of positive semi-axes. On $\Omega$, we have $|v|^2 < 2\Psi(r) \le 2$ and $L^2 < 2 r_a^2 \Psi(r) \le 2 r_a^2$.

**Lemma 1 (Exact velocity moments).** Let $r_a > r_*$ and $x \in \mathbb{R}^3$ with $r = |x|$. For $r > 0$, decompose any $\xi \in \mathbb{C}^3$ into radial and tangential parts $\xi = \xi_r \hat x + \xi_\perp$ with $\hat x = x/r$, $\xi_r = \xi \cdot \hat x$, and $\xi_\perp \cdot \hat x = 0$ (at $r = 0$, set $|\xi_r| = |\xi|$ and $\xi_\perp = 0$). Then:
1. $\int_{\mathbb{R}^3} F(\mathcal{Q})\,dv = \rho_0(r)$, and
   $$w(r) := \int_{\mathbb{R}^3} F'(\mathcal{Q})\,dv = \frac{3}{4\pi (1+r^2)^2}\,\frac{5 - 2 r_a^{-2} + 3 r^2 r_a^{-2}}{1 + r^2 r_a^{-2}}.$$
   For $r_a \ge 1$, $0 < 4\pi w(r) \le 3(5 - 2 r_a^{-2})(1+r^2)^{-2} < 15(1+r^2)^{-2}$, and $w \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$.
2. $\int_{\mathbb{R}^3} F'(\mathcal{Q}) |v \cdot \xi|^2\,dv = \rho_0(r)\left(|\xi_r|^2 + \frac{|\xi_\perp|^2}{1 + r^2/r_a^2}\right) \le \rho_0(r)|\xi|^2$.
3. $\int_{\mathbb{R}^3} F'(\mathcal{Q}) |(\mathbf{L} \times x) \cdot \xi|^2\,dv = \frac{r^4 \rho_0(r)}{1 + r^2/r_a^2}|\xi_\perp|^2$.
4. $\int_{\mathbb{R}^3} F'(\mathcal{Q}) \left|\left(v + r_a^{-2}(\mathbf{L} \times x)\right) \cdot \xi\right|^2 dv = \rho_0(r)\left(|\xi_r|^2 + \left(1 + \frac{r^2}{r_a^2}\right)|\xi_\perp|^2\right)$.

*Proof.* Set $\kappa_r := \sqrt{1 + r^2/r_a^2}$. Choose an orthonormal basis $(e_1, e_2, e_3)$ of $\mathbb{R}^3$ with $e_1 = \hat x$ (when $r > 0$; arbitrary when $r = 0$). Writing $v = v_1 e_1 + v_2 e_2 + v_3 e_3$, we have $L^2 = r^2(v_2^2 + v_3^2)$ and $\mathbf{L} \times x = r^2(v_2 e_2 + v_3 e_3)$. Change variables to $z = (v_1, \kappa_r v_2, \kappa_r v_3)$, so $dv = \kappa_r^{-2}\,dz$ and $\mathcal{Q} = \Psi - |z|^2/2$. In spherical coordinates for $z$, with $\mathcal{Q} = \Psi - |z|^2/2 = \Psi t$,
$$\int_{\mathbb{R}^3} F(\Psi - |z|^2/2)\,dz = 4\pi\sqrt{2}\int_0^\Psi F(\mathcal{Q})(\Psi - \mathcal{Q})^{1/2}\,d\mathcal{Q}.$$
Using the Beta integrals $B(9/2, 3/2) = \frac{7\pi}{256}$ and $B(5/2, 3/2) = \frac{\pi}{16}$ (verified by $t = \sin^2\varphi$: $\int_0^{\pi/2} 2\sin^8\varphi\cos^2\varphi\,d\varphi = \frac{7\pi}{256}$ and $\int_0^{\pi/2} 2\sin^4\varphi\cos^2\varphi\,d\varphi = \frac{\pi}{16}$), we obtain
$$\rho_Q(\Psi) := \int_{\mathbb{R}^3} F(\Psi - |z|^2/2)\,dz = \frac{3}{4\pi}\left[\left(1 - r_a^{-2}\right)\Psi^5 + r_a^{-2}\Psi^3\right] = \frac{3}{4\pi}\Psi^5\left(1 + r^2 r_a^{-2}\right) = \kappa_r^2 \rho_0(r),$$
since $\Psi^{-2} - 1 = r^2$. Dividing by $\kappa_r^2$ gives $\int F(\mathcal{Q})\,dv = \rho_0(r)$. Similarly, using $B(7/2, 3/2) = \frac{5\pi}{128}$ and $B(3/2, 3/2) = \frac{\pi}{8}$,
$$\int_{\mathbb{R}^3} F'(\Psi - |z|^2/2)\,dz = \frac{3}{4\pi}\left[5(1 - r_a^{-2})\Psi^4 + 3 r_a^{-2}\Psi^2\right] = \frac{3}{4\pi (1+r^2)^2}\left(5 - 2 r_a^{-2} + 3 r^2 r_a^{-2}\right),$$
since $\Psi^2 = (1+r^2)\Psi^4$. Dividing by $\kappa_r^2$ gives $w(r)$. For $r_a \ge 1$, $5 - 2 r_a^{-2} \ge 3$, so for all $\tau = r^2 r_a^{-2} \ge 0$, $5 - 2 r_a^{-2} + 3\tau \le (5 - 2 r_a^{-2})(1+\tau)$, and $\int_{\mathbb{R}^3} (1+r^2)^{-2}\,dx = 4\pi \int_0^\infty r^2(1+r^2)^{-2}\,dr = \pi^2 < \infty$.

For (2)–(4), since $z \mapsto F(\Psi - |z|^2/2)$ is $C^1$ and compactly supported in $\overline{B_{\sqrt{2\Psi}}(0)}$, integrating by parts gives
$$\int_{\mathbb{R}^3} F'(\Psi - |z|^2/2)\, z_i z_j\,dz = -\int_{\mathbb{R}^3} z_i\,\partial_{z_j}\!\left[F(\Psi - |z|^2/2)\right] dz = \delta_{ij} \rho_Q(\Psi) = \delta_{ij} \kappa_r^2 \rho_0(r).$$
Dividing by $\kappa_r^2$, $\int_{\mathbb{R}^3} F'(\mathcal{Q}) |z \cdot \eta|^2\,dv = \rho_0(r)|\eta|^2$ for every $\eta \in \mathbb{C}^3$. Substituting $\eta = (\xi_1, \kappa_r^{-1}\xi_2, \kappa_r^{-1}\xi_3)$ for $v \cdot \xi$, $\eta = (0, r^2\kappa_r^{-1}\xi_2, r^2\kappa_r^{-1}\xi_3)$ for $(\mathbf{L}\times x)\cdot \xi$, and $\eta = (\xi_1, \kappa_r\xi_2, \kappa_r\xi_3)$ for $(v + r_a^{-2}(\mathbf{L}\times x))\cdot \xi$ (noting $1 + r^2 r_a^{-2} = \kappa_r^2$) yields (2), (3), and (4). $\square$

---

## 3. The Response Operator $M(\gamma)$ and Variational Existence Principle

Throughout Sections 3–7, fix $r_a \ge 1$ (so $r_a > r_* = \sqrt{13}/4$).

Let $\mathcal{H} = \dot H^1(\mathbb{R}^3)$ be the completion of $C_c^\infty(\mathbb{R}^3; \mathbb{C})$ under the inner product (conjugate-linear in the first slot)
$$\langle \Psi_1, \Psi_2 \rangle_{\mathcal{H}} := \frac{1}{4\pi}\int_{\mathbb{R}^3} \overline{\nabla \Psi_1} \cdot \nabla \Psi_2\,dx, \qquad \|\Psi_1\|_{\mathcal{H}} := \langle \Psi_1, \Psi_1 \rangle_{\mathcal{H}}^{1/2}.$$
By Hardy's inequality in $\mathbb{R}^3$, $\int_{\mathbb{R}^3} |x|^{-2} |\Psi_1(x)|^2\,dx \le 4 \int_{\mathbb{R}^3} |\nabla \Psi_1(x)|^2\,dx$ for all $\Psi_1 \in \mathcal{H}$ (for $\Psi_1 \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$, expand $0 \le \int |\nabla \Psi_1 + \frac{x}{2|x|^2}\Psi_1|^2\,dx$ and integrate by parts using $\nabla \cdot (x/|x|^2) = 1/|x|^2$; then pass to the completion, since $C_c^\infty(\mathbb{R}^3\setminus\{0\})$ is dense in $C_c^\infty(\mathbb{R}^3)$ in $\dot H^1(\mathbb{R}^3)$). Hence $\mathcal{H}$ is concretely realized as a space of functions in $L^2(\mathbb{R}^3, |x|^{-2}\,dx)$ with weak gradient in $L^2(\mathbb{R}^3)$, and for every $R > 0$ the restriction $\mathcal{H} \to H^1(B_R)$ is bounded.

Let $\mathcal{Y} := L^2(\Omega, d\mu_F)$ with $d\mu_F := F'(\mathcal{Q})\,dx\,dv$ (a finite positive Borel measure on $\Omega$, since $\mu_F(\Omega) = \int_{\mathbb{R}^3} w(r)\,dx < \infty$ by Lemma 1(1)). The map $h \mapsto F'(\mathcal{Q}) h$ (extended by $0$ on $\mathbb{R}^6 \setminus \Omega$) is a unitary isomorphism from $\mathcal{Y}$ onto $X$.

### 3.1. Commuting unitary groups and velocity reversal

1. **Transport flow.** Since $V_0(x,v) = (v, -\nabla U_0(x))$ is smooth, divergence-free, and globally Lipschitz on $\mathbb{R}^6$, it generates a global smooth flow $\Phi_t : \mathbb{R}^6 \to \mathbb{R}^6$ ($t \in \mathbb{R}$) preserving Lebesgue measure, $E$, and $\mathbf{L}$ (since $\nabla U_0(x)$ is parallel to $x$), hence preserving $\mathcal{Q}$, $\Omega$, and $\mu_F$. Thus $(U(t)h)(z) := h(\Phi_t(z))$ is a strongly continuous unitary group on $\mathcal{Y}$ (continuity at $t = 0$ holds on $C_c(\Omega)$ by dominated convergence, and extends by density). By Stone's theorem, its generator $T$ is skew-adjoint ($T^* = -T$), so $A := -iT$ is self-adjoint on $\mathcal{Y}$. For every $\gamma > 0$, $\gamma \pm T$ are boundedly invertible on $\mathcal{Y}$ with $\|(\gamma \pm T)^{-1}\| \le \gamma^{-1}$, and
   $$(\gamma + T)^{-1} h = \int_0^\infty e^{-\gamma s} U(-s) h\,ds, \qquad (\gamma - T)^{-1} h = \int_0^\infty e^{-\gamma s} U(s) h\,ds$$
   as Bochner integrals in $\mathcal{Y}$ (indeed, for $h \in D(T)$, $\frac{d}{ds}(e^{-\gamma s} U(-s) h) = -e^{-\gamma s} U(-s)(\gamma + T)h$, and $U(-s)$ is unitary).

2. **Orbital-plane rotation flow.** For $z = (x,v) \in \mathbb{R}^6$ and $\alpha \in \mathbb{R}$, let $R_{\mathbf{L}, \alpha} := \exp(\alpha\,\mathbf{L}\times\cdot) \in SO(3)$ and set $\Psi_\alpha(x,v) := (R_{\mathbf{L},\alpha} x, R_{\mathbf{L},\alpha} v)$. Because $R_{\mathbf{L},\alpha} \in SO(3)$ fixes $\mathbf{L}$, we have $(R_{\mathbf{L},\alpha} x) \times (R_{\mathbf{L},\alpha} v) = R_{\mathbf{L},\alpha}\mathbf{L} = \mathbf{L}$, so $\Psi_\alpha$ is a global smooth one-parameter group solving $\frac{d}{d\alpha}\Psi_\alpha(x,v) = (\mathbf{L}\times x, \mathbf{L}\times v) = (\nabla_v(\frac{1}{2}L^2), -\nabla_x(\frac{1}{2}L^2))$. Being a Hamiltonian flow, $\Psi_\alpha$ preserves Lebesgue measure, and it preserves $|x|, |v|, \mathbf{L}$, hence $\mathcal{Q}$, $\Omega$, and $\mu_F$. Moreover, because $\Phi_t$ is $SO(3)$-equivariant ($\Phi_t(Ox, Ov) = (O x(t), O v(t))$ for every constant $O \in SO(3)$) and preserves $\mathbf{L}$, we have $\Phi_t \circ \Psi_\alpha = \Psi_\alpha \circ \Phi_t$ for all $t, \alpha \in \mathbb{R}$. Hence $(W(\alpha)h)(z) := h(\Psi_\alpha(z))$ is a strongly continuous unitary group on $\mathcal{Y}$ commuting with $U(t)$ for all $t, \alpha \in \mathbb{R}$.

3. **Velocity reversal.** Let $\iota(x,v) := (x, -v)$ and $(Rh)(z) := h(\iota(z))$. Then $R$ is unitary and self-adjoint on $\mathcal{Y}$ ($R^2 = I$). Since $\Phi_t \circ \iota = \iota \circ \Phi_{-t}$ (if $(x(t), v(t))$ solves $\dot x = v, \dot v = -\nabla U_0(x)$, so does $(x(-t), -v(-t))$), we have $R U(t) R = U(-t)$ for all $t \in \mathbb{R}$.

### 3.2. Definition and properties of $M(\gamma)$

Define linear maps $J, B_T, B_L, B : \mathcal{H} \to \mathcal{Y}$ by
$$(J\Phi)(x,v) := \Phi(x), \qquad (B_T\Phi)(x,v) := v \cdot \nabla\Phi(x), \qquad (B_L\Phi)(x,v) := (\mathbf{L}\times x)\cdot \nabla\Phi(x), \qquad B := B_T + r_a^{-2} B_L.$$
By Lemma 1 and $r_a \ge 1$:
- $\|J\Phi\|_{\mathcal{Y}}^2 = \int_{\mathbb{R}^3} w(r)|\Phi|^2\,dx \le \frac{15}{4\pi} \int_{\mathbb{R}^3} (1+r^2)^{-2}|\Phi|^2\,dx \le 60 \|\Phi\|_{\mathcal{H}}^2$ (using $(1+r^2)^{-2} \le r^{-2}$ and Hardy's inequality).
- $\|B_T\Phi\|_{\mathcal{Y}}^2 \le \int_{\mathbb{R}^3} \rho_0(r)|\nabla\Phi|^2\,dx \le 3 \|\Phi\|_{\mathcal{H}}^2$.
- $\|B_L\Phi\|_{\mathcal{Y}}^2 = \int_{\mathbb{R}^3} \frac{r^4 \rho_0(r)}{1 + r^2/r_a^2}|\nabla_\perp\Phi|^2\,dx \le 3 r_a^2 \|\Phi\|_{\mathcal{H}}^2$ (since $\frac{r^4}{1+r^2/r_a^2} \le r_a^2 r^2$ and $r^2(1+r^2)^{-5/2} \le 1$).
- $\|B\Phi\|_{\mathcal{Y}}^2 \le \int_{\mathbb{R}^3} \rho_0(r)(1 + r^2/r_a^2)|\nabla\Phi|^2\,dx \le 3 \|\Phi\|_{\mathcal{H}}^2$ (since $1 + r^2/r_a^2 \le 1 + r^2$ for $r_a \ge 1$).

For $\gamma > 0$, define the response operator
$$M(\gamma) := J^* (\gamma + T)^{-1} B : \mathcal{H} \to \mathcal{H}, \qquad \langle \Psi_1, M(\gamma)\Psi_2 \rangle_{\mathcal{H}} = \langle J\Psi_1, (\gamma + T)^{-1} B\Psi_2 \rangle_{\mathcal{Y}}.$$

**Lemma 2 (Compactness, continuity, self-adjointness, and symmetry).** For every $\gamma > 0$:
1. $J : \mathcal{H} \to \mathcal{Y}$ is compact, hence $M(\gamma)$ is compact on $\mathcal{H}$.
2. $\gamma \mapsto M(\gamma)$ is operator-norm continuous on $(0,\infty)$, with $\|M(\gamma_1) - M(\gamma_2)\| \le \|J\|\,\|B\|\,\frac{|\gamma_1 - \gamma_2|}{\gamma_1 \gamma_2}$.
3. $M(\gamma)$ is self-adjoint on $\mathcal{H}$, and for all $\Psi_1, \Psi_2 \in \mathcal{H}$,
   $$\langle \Psi_1, M(\gamma)\Psi_2 \rangle_{\mathcal{H}} = \left\langle J\Psi_1, \frac{A^2}{\gamma^2 + A^2} J\Psi_2 \right\rangle_{\mathcal{Y}} + \frac{1}{r_a^2}\left\langle J\Psi_1, \frac{-iA}{\gamma^2 + A^2} B_L \Psi_2 \right\rangle_{\mathcal{Y}}.$$
4. $M(\gamma)$ preserves real-valued functions and commutes with the unitary $SO(3)$ representation $(\mathcal{R}_O \Phi)(x) := \Phi(O^{-1}x)$ ($O \in SO(3)$).

*Proof.*
(1) For $R > 0$, let $(J_R \Phi)(x,v) := \mathbf{1}_{B_R}(x)\Phi(x)$. Since $\|J_R\Phi\|_{\mathcal{Y}} \le \|w\|_\infty^{1/2} \|\Phi\|_{L^2(B_R)}$, the restriction $\mathcal{H} \to H^1(B_R)$ is bounded, and $H^1(B_R) \hookrightarrow L^2(B_R)$ is compact (Rellich–Kondrachov), $J_R$ is compact. For $|x| \ge R$, $(1+r^2)^{-2} \le R^{-2} r^{-2}$, so $\|(J - J_R)\Phi\|_{\mathcal{Y}}^2 \le \frac{15}{4\pi R^2}\int_{|x|\ge R} r^{-2}|\Phi|^2\,dx \le \frac{60}{R^2}\|\Phi\|_{\mathcal{H}}^2$. Thus $J_R \to J$ in operator norm as $R \to \infty$, so $J$ (hence $J^*$, hence $M(\gamma)$) is compact.

(2) From the Bochner integral, $\|(\gamma_1 + T)^{-1} - (\gamma_2 + T)^{-1}\| \le \int_0^\infty |e^{-\gamma_1 s} - e^{-\gamma_2 s}|\,ds = \frac{|\gamma_1 - \gamma_2|}{\gamma_1 \gamma_2}$.

(3) Let $\Phi \in C_c^\infty(\mathbb{R}^3)$, supported in $B_{R_0}$. On $\Omega$, $|v| \le \sqrt{2}$ and $L \le \sqrt{2}\,r_a$. For every $z = (x,v) \in \Omega$ and $t \in \mathbb{R}$, $|\frac{d}{dt}\Phi(x(t))| \le \sqrt{2}\|\nabla\Phi\|_\infty$, and $|\frac{d}{d\alpha}\Phi(R_{\mathbf{L},\alpha}x)| \le R_0 \sqrt{2}\,r_a \|\nabla\Phi\|_\infty$ (since $|R_{\mathbf{L},\alpha}x| = |x|$). Because $\mu_F(\Omega) < \infty$, dominated convergence shows that $t^{-1}(U(t)J\Phi - J\Phi) \to B_T\Phi$ and $\alpha^{-1}(W(\alpha)J\Phi - J\Phi) \to B_L\Phi$ in $\mathcal{Y}$ as $t, \alpha \to 0$. In particular, $J\Phi \in D(T)$ with $T(J\Phi) = B_T\Phi$.

Now let $\Psi_1, \Psi_2 \in C_c^\infty(\mathbb{R}^3)$ and $s \ge 0$. Using $U(-s)W(\alpha) = W(\alpha)U(-s)$ and $W(\alpha)^* = W(-\alpha)$,
$$\langle J\Psi_1, U(-s) B_L \Psi_2 \rangle_{\mathcal{Y}} = \left.\frac{d}{d\alpha}\right|_{\alpha=0} \langle W(-\alpha) J\Psi_1, U(-s) J\Psi_2 \rangle_{\mathcal{Y}} = -\langle B_L \Psi_1, U(-s) J\Psi_2 \rangle_{\mathcal{Y}} = -\langle U(s) B_L \Psi_1, J\Psi_2 \rangle_{\mathcal{Y}}.$$
Since $R$ is unitary with $R U(s) = U(-s) R$, $R B_L \Psi_1 = -B_L \Psi_1$, and $R J\Psi_2 = J\Psi_2$,
$$-\langle U(s) B_L \Psi_1, J\Psi_2 \rangle_{\mathcal{Y}} = -\langle U(-s) R B_L \Psi_1, R J\Psi_2 \rangle_{\mathcal{Y}} = \langle U(-s) B_L \Psi_1, J\Psi_2 \rangle_{\mathcal{Y}} = \overline{\langle J\Psi_2, U(-s) B_L \Psi_1 \rangle_{\mathcal{Y}}}.$$
The identical calculation with $U(\alpha)$ in place of $W(\alpha)$ gives $\langle J\Psi_1, U(-s) B_T \Psi_2 \rangle_{\mathcal{Y}} = \overline{\langle J\Psi_2, U(-s) B_T \Psi_1 \rangle_{\mathcal{Y}}}$. Multiplying by $e^{-\gamma s}$, integrating over $s \in (0,\infty)$, and extending from $C_c^\infty(\mathbb{R}^3)$ to $\mathcal{H}$ by density proves $M(\gamma)^* = M(\gamma)$.

Furthermore, inserting $R$ into $\langle J\Psi_1, (\gamma + T)^{-1} B\Psi_2 \rangle_{\mathcal{Y}}$ gives $-\langle J\Psi_1, (\gamma - T)^{-1} B\Psi_2 \rangle_{\mathcal{Y}}$ (since $R(\gamma + T)^{-1}R = (\gamma - T)^{-1}$ and $R B\Psi_2 = -B\Psi_2$). Averaging the two and applying the Borel functional calculus for $A = -iT$,
$$\frac{1}{2}\left[(\gamma + iA)^{-1} - (\gamma - iA)^{-1}\right] = \frac{-iA}{\gamma^2 + A^2}.$$
For $\Psi_2 \in C_c^\infty(\mathbb{R}^3)$, $B_T\Psi_2 = iA(J\Psi_2)$, so $\frac{-iA}{\gamma^2 + A^2} B_T\Psi_2 = \frac{A^2}{\gamma^2 + A^2} J\Psi_2$. Since both sides are bounded operators from $\mathcal{H}$ to $\mathcal{Y}$, the displayed identity extends to all $\Psi_1, \Psi_2 \in \mathcal{H}$ by density.

(4) Reality is immediate because $\gamma$, $F'$, $\Phi_{-s}$, $v$, and $\mathbf{L}\times x$ are real. For $O \in SO(3)$, the unitary operator $(\widetilde{\mathcal{R}}_O h)(x,v) := h(O^{-1}x, O^{-1}v)$ on $\mathcal{Y}$ commutes with $U(-s)$ and satisfies $\widetilde{\mathcal{R}}_O J = J \mathcal{R}_O$ and $\widetilde{\mathcal{R}}_O B = B \mathcal{R}_O$ (since $\det O = 1$ implies $(O^{-1}x)\times(O^{-1}v) = O^{-1}\mathbf{L}$ and $(O^{-1}\mathbf{L})\times(O^{-1}x) = O^{-1}(\mathbf{L}\times x)$). Hence $\mathcal{R}_O M(\gamma) = M(\gamma) \mathcal{R}_O$. $\square$

### 3.3. The $\ell = 2$ sector and the explicit upper bound at $\gamma_{\mathrm{hi}} = 1/6$

Let $\{Y_{\ell, m}\}_{m=-\ell}^{\ell}$ be the standard orthonormal spherical harmonics of degree $\ell$ on $S^2$ ($\int_{S^2} \overline{Y_{\ell,m}} Y_{\ell',m'}\,d\omega = \delta_{\ell\ell'}\delta_{mm'}$), with $Y_{2,0}(\omega) = \sqrt{\frac{5}{4\pi}} P_2(\omega \cdot e_3) = \sqrt{\frac{5}{16\pi}}(3\omega_3^2 - 1)$ real-valued, where $P_2(t) = \frac{1}{2}(3t^2 - 1)$. Using normalized Haar measure $dO$ on $SO(3)$, define the orthogonal projection $P_{2,0} : \mathcal{H} \to \mathcal{H}$ by
$$P_{2,0}\Phi := 5 \int_{SO(3)} P_2(e_3 \cdot O e_3)\, \mathcal{R}_O \Phi\,dO.$$
(Recall that $P_2(e_3 \cdot O e_3) = \frac{4\pi}{5}\sum_{m=-2}^2 \overline{Y_{2,m}(e_3)} Y_{2,m}(O e_3) = \langle Y_{2,0}, \mathcal{R}_O Y_{2,0}\rangle_{L^2(S^2)}$ is the real $(0,0)$ matrix coefficient of the $5$-dimensional irreducible representation of $SO(3)$ on degree-$2$ spherical harmonics; by Schur orthogonality, for $\Phi \in C_c^\infty(\mathbb{R}^3)$, $(P_{2,0}\Phi)(x) = Y_{2,0}(\hat x)\int_{S^2} Y_{2,0}(\omega)\Phi(|x|\omega)\,d\omega$, and $P_{2,0}^2 = P_{2,0} = P_{2,0}^*$ on $\mathcal{H}$.) Let $\mathcal{H}_{2,0} := P_{2,0}\mathcal{H}$. Because $M(\gamma)$ commutes with every $\mathcal{R}_O$, it commutes with $P_{2,0}$ and preserves $\mathcal{H}_{2,0}$; we denote $M_2(\gamma) := M(\gamma)|_{\mathcal{H}_{2,0}}$.

Every $\Phi \in \mathcal{H}_{2,0}$ has the form $\Phi(x) = \phi(|x|) Y_{2,0}(x/|x|)$ with $\phi \in H^1_{\mathrm{loc}}((0,\infty))$ and
$$\|\Phi\|_{\mathcal{H}}^2 = \frac{1}{4\pi}\int_0^\infty \left(|\phi'(r)|^2 + \frac{6}{r^2}|\phi(r)|^2\right) r^2\,dr,$$
since $\int_{S^2} |\nabla_{S^2} Y_{2,0}|^2\,d\omega = \langle Y_{2,0}, -\Delta_{S^2} Y_{2,0}\rangle_{L^2(S^2)} = 2(2+1) = 6$.

**Lemma 3 (Weighted Hardy inequality on $\mathcal{H}_{2,0}$ and upper bound on $M_2(\gamma)$).**
1. For every $\Phi(x) = \phi(r) Y_{2,0}(\hat x) \in \mathcal{H}_{2,0}$,
   $$\int_0^\infty \frac{|\phi(r)|^2}{(1+r^2)^2}\,r^2\,dr \le \frac{1}{35}\int_0^\infty \left(|\phi'(r)|^2 + \frac{6}{r^2}|\phi(r)|^2\right) r^2\,dr = \frac{4\pi}{35}\|\Phi\|_{\mathcal{H}}^2.$$
2. For every $r_a \ge 1$, $\gamma > 0$, and $\Phi \in \mathcal{H}_{2,0}$,
   $$\langle \Phi, M_2(\gamma)\Phi \rangle_{\mathcal{H}} \le \left(c_J + \frac{\sqrt{c_J c_D}}{2 \gamma r_a}\right)\|\Phi\|_{\mathcal{H}}^2, \qquad c_J := \frac{3(5 - 2 r_a^{-2})}{35}, \qquad c_D := \frac{4\sqrt{3}}{35}.$$
   In particular, for every $r_a \in [1, 1.03]$ and $\gamma_{\mathrm{hi}} = \frac{1}{6}$, $\sup_{\|\Phi\|_{\mathcal{H}}=1} \langle \Phi, M_2(\gamma_{\mathrm{hi}})\Phi\rangle_{\mathcal{H}} < 1$.

*Proof.*
(1) Let $u_0(r) := r^2(1+r^2)^{-5/2} > 0$ on $(0,\infty)$. Direct differentiation gives $u_0'(r) = r(2 - 3r^2)(1+r^2)^{-7/2}$ and
$$-\frac{1}{r^2}\frac{d}{dr}\bigl(r^2 u_0'(r)\bigr) + \frac{6}{r^2} u_0(r) = \frac{35}{(1+r^2)^2}\,u_0(r).$$
For any $\phi \in C_c^\infty((0,\infty))$, write $\phi = u_0 q$ with $q \in C_c^\infty((0,\infty))$. Then $|\phi'|^2 = u_0^2 |q'|^2 + u_0 u_0' (|q|^2)' + (u_0')^2 |q|^2$. Integrating $r^2 u_0 u_0' (|q|^2)'$ by parts yields
$$\int_0^\infty \left(|\phi'|^2 + \frac{6}{r^2}|\phi|^2\right) r^2\,dr = \int_0^\infty u_0^2 |q'|^2 r^2\,dr + \int_0^\infty \left[-(r^2 u_0')' + 6 u_0\right] u_0 |q|^2\,dr \ge 35 \int_0^\infty \frac{|\phi|^2}{(1+r^2)^2}\,r^2\,dr.$$
For general $\Phi = \phi Y_{2,0} \in \mathcal{H}_{2,0}$, we have $\int_0^\infty |\phi(r)|^2\,dr < \infty$ and $\int_0^\infty |\phi'(r)|^2 r^2\,dr < \infty$. Fix $\chi \in C^\infty([0,\infty))$ with $\chi = 0$ on $[0,1]$, $\chi = 1$ on $[2,\infty)$, and $0 \le \chi \le 1$, and set $\phi_{\varepsilon, R}(r) := \chi(r/\varepsilon)(1 - \chi(r/R))\phi(r)$. Since $\int_\varepsilon^{2\varepsilon} \varepsilon^{-2}|\phi|^2 r^2\,dr \le 4\int_\varepsilon^{2\varepsilon} |\phi|^2\,dr \to 0$ as $\varepsilon \to 0^+$ and $\int_R^{2R} R^{-2}|\phi|^2 r^2\,dr \le 4\int_R^{2R} |\phi|^2\,dr \to 0$ as $R \to \infty$, $\phi_{\varepsilon, R} \to \phi$ in the radial norm; standard mollification on the compactly supported $\phi_{\varepsilon, R}$ shows $C_c^\infty((0,\infty))$ is dense, giving (1).

(2) By Lemma 1(1) and (1),
$$\|J\Phi\|_{\mathcal{Y}}^2 = \int_0^\infty w(r)|\phi(r)|^2 r^2\,dr \le \frac{3(5 - 2 r_a^{-2})}{4\pi}\int_0^\infty \frac{|\phi(r)|^2}{(1+r^2)^2}\,r^2\,dr \le c_J \|\Phi\|_{\mathcal{H}}^2.$$
By Lemma 1(3) and $\int_{S^2} |\nabla_\perp \Phi(r\omega)|^2\,d\omega = \frac{6}{r^2}|\phi(r)|^2$,
$$\|B_L\Phi\|_{\mathcal{Y}}^2 = \int_0^\infty \frac{6 r^2 \rho_0(r)}{1 + r^2/r_a^2}|\phi(r)|^2 r^2\,dr = \frac{1}{4\pi}\int_0^\infty \frac{18 r^2}{(1 + r^2/r_a^2)(1+r^2)^{5/2}}|\phi(r)|^2 r^2\,dr.$$
Since $r_a \ge 1$, $1 + r^2/r_a^2 \ge (1+r^2)/r_a^2$. Moreover, for all $t = r^2 \ge 0$, $4(1+t)^3 - 27 t^2 = (t-2)^2(4t+1) \ge 0$, so $\frac{r^2}{(1+r^2)^{3/2}} \le \frac{2}{3\sqrt{3}}$. Hence $\frac{18 r^2}{(1+r^2/r_a^2)(1+r^2)^{5/2}} \le \frac{4\sqrt{3}\,r_a^2}{(1+r^2)^2}$, and (1) gives $\|B_L\Phi\|_{\mathcal{Y}}^2 \le c_D r_a^2 \|\Phi\|_{\mathcal{H}}^2$.

By Lemma 2(3) and the spectral theorem for $A$, $\left\|\frac{A^2}{\gamma^2 + A^2}\right\| \le 1$ and $\left\|\frac{-iA}{\gamma^2 + A^2}\right\| \le \sup_{\omega \in \mathbb{R}} \frac{|\omega|}{\gamma^2 + \omega^2} = \frac{1}{2\gamma}$ (since $(\gamma - |\omega|)^2 \ge 0$). Cauchy–Schwarz therefore gives
$$\langle \Phi, M_2(\gamma)\Phi \rangle_{\mathcal{H}} \le \|J\Phi\|_{\mathcal{Y}}^2 + \frac{1}{2\gamma r_a^2}\|J\Phi\|_{\mathcal{Y}}\|B_L\Phi\|_{\mathcal{Y}} \le \left(c_J + \frac{\sqrt{c_J c_D}}{2\gamma r_a}\right)\|\Phi\|_{\mathcal{H}}^2.$$
For $r_a = 1$ and $r_a = 103/100$ at $\gamma_{\mathrm{hi}} = 1/6$, `verify.py` certifies this constant is strictly below $1$ (indeed, even crudely for $r_a \in [1, 1.03]$: $c_J \le \frac{9.35}{35} < 0.268$, $c_D < \frac{7}{35} = 0.2$, so $c_J + 3\sqrt{c_J c_D} < 0.268 + 3\sqrt{0.0536} < 0.268 + 0.696 = 0.964 < 1$). $\square$

### 3.4. From a single trial potential to a growing mode in $X$

**Proposition 1 (Existence and regularity of a growing mode).** Suppose $0 < \gamma_0 < \gamma_{\mathrm{hi}}$, $\sup_{\|\Psi_1\|_{\mathcal{H}}=1} \langle \Psi_1, M_2(\gamma_{\mathrm{hi}})\Psi_1\rangle_{\mathcal{H}} < 1$, and there exists $\Phi \in \mathcal{H}_{2,0}$ such that $\langle \Phi, M_2(\gamma_0)\Phi\rangle_{\mathcal{H}} > \|\Phi\|_{\mathcal{H}}^2$. Then there exists $\gamma_* \in (\gamma_0, \gamma_{\mathrm{hi}})$ and a real-valued $\hat g \in X \setminus \{0\}$ satisfying all conclusions of Theorem 1.

*Proof.* Set $\mu(\gamma) := \sup_{\Psi_1 \in \mathcal{H}_{2,0},\, \|\Psi_1\|_{\mathcal{H}}=1} \langle \Psi_1, M_2(\gamma)\Psi_1\rangle_{\mathcal{H}}$. Since $M_2(\gamma)$ is bounded and self-adjoint, $|\mu(\gamma_1) - \mu(\gamma_2)| \le \|M_2(\gamma_1) - M_2(\gamma_2)\|$, so $\mu$ is continuous on $(0,\infty)$ by Lemma 2(2). By hypothesis, $\mu(\gamma_0) > 1 > \mu(\gamma_{\mathrm{hi}})$ (note $\Phi \ne 0$). By the intermediate value theorem, there exists $\gamma_* \in (\gamma_0, \gamma_{\mathrm{hi}})$ with $\mu(\gamma_*) = 1$. Since $M_2(\gamma_*)$ is compact and self-adjoint on $\mathcal{H}_{2,0}$, $\mu(\gamma_*) = \max \sigma(M_2(\gamma_*)) = 1 > 0$ is an eigenvalue of $M_2(\gamma_*)$. Because $M_2(\gamma_*)$ and $P_{2,0}$ preserve real-valued functions, taking the real or imaginary part of an eigenvector yields a nonzero real-valued $\Phi_* \in \mathcal{H}_{2,0}$ with $M(\gamma_*)\Phi_* = M_2(\gamma_*)\Phi_* = \Phi_*$.

Define $h_* := -(\gamma_* + T)^{-1} B\Phi_* \in D(T) \subset \mathcal{Y}$ (real-valued) and set $\hat g(z) := F'(\mathcal{Q}(z)) h_*(z)$ for $z \in \Omega$ and $\hat g(z) := 0$ for $z \in \mathbb{R}^6 \setminus \Omega$. Then $\hat g \in X$ with $\|\hat g\|_X = \|h_*\|_{\mathcal{Y}} \le \gamma_*^{-1}\sqrt{3}\,\|\Phi_*\|_{\mathcal{H}} < \infty$, and $\hat g$ vanishes outside $\Omega \subset \operatorname{supp} f_0$. Since $\mu_F(\Omega) < \infty$, Cauchy–Schwarz gives $\hat g \in L^1(\mathbb{R}^6)$ and $\nabla\Phi_* \cdot \nabla_v f_0 = -F'(\mathcal{Q}) B\Phi_* \in L^1(\mathbb{R}^6)$.

*Vlasov equation (strong and distributional).* We have $(\gamma_* + T)h_* = -B\Phi_*$ in $\mathcal{Y}$, so under the unitary isomorphism $h \mapsto F'(\mathcal{Q})h$, $\hat g$ lies in the domain of the transport generator $T_X$ on $X$ (generated by the same flow $\Phi_t$, since $\mathcal{Q} \circ \Phi_t = \mathcal{Q}$) and satisfies $(\gamma_* + T_X)\hat g = \nabla\Phi_* \cdot \nabla_v f_0$ in $X$. For any $\varphi \in C_c^\infty(\mathbb{R}^6)$, $\varphi|_\Omega \in D(T)$ with $T(\varphi|_\Omega) = (V_0 \cdot \nabla_{x,v}\varphi)|_\Omega$ (by dominated convergence, as $\mu_F(\Omega) < \infty$ and $\sup |V_0 \cdot \nabla\varphi| < \infty$). Using $T^* = -T$,
$$\iint_{\mathbb{R}^6} \hat g\,(\gamma_* - V_0 \cdot \nabla_{x,v})\varphi\,dx\,dv = \langle (\gamma_* - T)\overline{\varphi}|_\Omega, h_* \rangle_{\mathcal{Y}} = \langle \overline{\varphi}|_\Omega, (\gamma_* + T)h_* \rangle_{\mathcal{Y}} = \iint_{\mathbb{R}^6} (\nabla\Phi_* \cdot \nabla_v f_0)\,\varphi\,dx\,dv.$$
Thus $(\gamma_* + v\cdot\nabla_x - \nabla U_0 \cdot \nabla_v)\hat g = \nabla\Phi_* \cdot \nabla_v f_0$ in $\mathcal{D}'(\mathbb{R}^6)$, and hence $g(t) = e^{\gamma_* t}\hat g$ solves the linearized Vlasov equation in $\mathcal{D}'(\mathbb{R} \times \mathbb{R}^6)$.

*Poisson equation and decay at infinity.* Set $\rho_{\hat g}(x) := \int_{\mathbb{R}^3} \hat g(x,v)\,dv$ (well-defined a.e. by Fubini). By Cauchy–Schwarz in $v$,
$$|\rho_{\hat g}(x)|^2 \le w(r) \int_{\mathbb{R}^3} \frac{|\hat g(x,v)|^2}{F'(\mathcal{Q})}\,dv.$$
Integrating in $x$ and using Lemma 1(1) gives $\|\rho_{\hat g}\|_{L^1} \le \|w\|_{L^1}^{1/2}\|\hat g\|_X < \infty$ and $\|(1+|x|^2)\rho_{\hat g}\|_{L^2} \le (\frac{15}{4\pi})^{1/2}\|\hat g\|_X < \infty$; in particular $\rho_{\hat g} \in L^1(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)$. Define the Newtonian potential $U_{\hat g}(x) := -\int_{\mathbb{R}^3} \frac{\rho_{\hat g}(y)}{|x-y|}\,dy$. Splitting $|x-y| < 1$ and $|x-y| \ge 1$ gives
$$|U_{\hat g}(x)| \le \sqrt{4\pi}\,\|\rho_{\hat g}\|_{L^2(B_1(x))} + \int_{|x-y|\ge 1} \frac{|\rho_{\hat g}(y)|}{|x-y|}\,dy \xrightarrow{|x|\to\infty} 0$$
by dominated convergence, and the same split (via continuity of translation in $L^2$ and dominated convergence on $|x-y| \ge 1$, using a smooth cutoff of $|z|^{-1}$) shows $U_{\hat g} \in C_0(\mathbb{R}^3)$. In $\mathcal{S}'(\mathbb{R}^3)$, $\Delta U_{\hat g} = 4\pi \rho_{\hat g}$, and with the Fourier transform convention $\widehat u(\xi) = \int e^{-ix\cdot\xi} u(x)\,dx$, $\widehat{U_{\hat g}}(\xi) = -4\pi |\xi|^{-2}\widehat{\rho_{\hat g}}(\xi)$ (since $U_{\hat g} \in C_0(\mathbb{R}^3)$ and $\widehat{\rho_{\hat g}} \in L^\infty \cap L^2$, while $|\xi|^{-2} \in L^1(B_1)$ in $\mathbb{R}^3$). Because $|\xi|^{-1} \in L^2(B_1)$ in $\mathbb{R}^3$, both $|\xi|\widehat{U_{\hat g}}$ and $|\xi|^2\widehat{U_{\hat g}}$ belong to $L^2(\mathbb{R}^3)$. Thus $\nabla U_{\hat g} \in H^1(\mathbb{R}^3)$, $U_{\hat g} \in \dot H^1(\mathbb{R}^3)$ (indeed, approximating $\rho_{\hat g}$ in $L^1 \cap L^2$ by $\rho_k \in C_c^\infty$ and truncating at large radius shows $U_{\hat g}$ lies in the $\dot H^1$-completion of $C_c^\infty(\mathbb{R}^3)$), and $\Delta U_{\hat g} = 4\pi \rho_{\hat g}$ strongly in $L^2(\mathbb{R}^3)$. For every $\Psi_1 \in C_c^\infty(\mathbb{R}^3)$,
$$\langle \Psi_1, U_{\hat g} \rangle_{\mathcal{H}} = -\frac{1}{4\pi}\int_{\mathbb{R}^3} \overline{\Delta\Psi_1}\, U_{\hat g}\,dx = -\int_{\mathbb{R}^3} \overline{\Psi_1}\,\rho_{\hat g}\,dx = -\langle J\Psi_1, h_* \rangle_{\mathcal{Y}} = \langle \Psi_1, M(\gamma_*)\Phi_* \rangle_{\mathcal{H}} = \langle \Psi_1, \Phi_* \rangle_{\mathcal{H}}.$$
By density, $U_{\hat g} = \Phi_*$ in $\mathcal{H}$ (hence a.e., and $\nabla U_{\hat g} = \nabla \Phi_*$). Since $\Phi_* \ne 0$, we have $\rho_{\hat g} \ne 0$ and therefore $\hat g \ne 0$ in $X$.

*Bootstrap to $C^1_0$ and classical characteristic regularity.* Since $\nabla U_{\hat g} \in H^1(\mathbb{R}^3)$, the Sobolev embedding gives $\nabla U_{\hat g} \in L^6(\mathbb{R}^3)$. On $\Omega$, $|v| \le \sqrt{2}$ and $|\mathbf{L}\times x| = r L \le \sqrt{2}\,r_a r (1+r^2)^{-1/4}$, so $(|v| + r_a^{-2} r L)^6 \le C(1+r^2)^{3/2}$. Since $w(r) \le C(1+r^2)^{-2}$, we have $(1+r^2)^{3/2} w(r) \in L^\infty(\mathbb{R}^3)$, hence $B U_{\hat g} \in L^6(\Omega, d\mu_F)$. Because $U(-s)$ is an isometry on $L^6(\Omega, d\mu_F)$, Minkowski's integral inequality yields $\|h_*\|_{L^6(\mu_F)} \le \gamma_*^{-1}\|B U_{\hat g}\|_{L^6(\mu_F)} < \infty$. By Hölder's inequality in $v$,
$$|\rho_{\hat g}(x)| \le w(r)^{5/6}\left(\int_{\mathbb{R}^3} F'(\mathcal{Q}) |h_*(x,v)|^6\,dv\right)^{1/6},$$
so $(1+|x|^2)^{5/3}\rho_{\hat g} \in L^6(\mathbb{R}^3)$; in particular $\rho_{\hat g} \in L^1 \cap L^6$. By Calderón–Zygmund elliptic regularity, $U_{\hat g} \in W^{2,6}_{\mathrm{loc}}(\mathbb{R}^3)$ (with $\Delta U_{\hat g} = 4\pi \rho_{\hat g}$ in $L^2 \cap L^6$), and by Morrey's embedding $U_{\hat g} \in C^1(\mathbb{R}^3)$ with $\nabla U_{\hat g}(x) = \int_{\mathbb{R}^3} \frac{x-y}{|x-y|^3}\rho_{\hat g}(y)\,dy$. For $|x| \ge 2$, splitting the integral into $|y| \le |x|/2$, $|x-y| < 1$, and $\{|y| > |x|/2,\, |x-y| \ge 1\}$ yields
$$|\nabla U_{\hat g}(x)| \le \frac{4}{|x|^2}\|\rho_{\hat g}\|_{L^1} + \||z|^{-2}\|_{L^{6/5}(B_1)}\|\rho_{\hat g}\|_{L^6(B_1(x))} + \||z|^{-2}\|_{L^2(B_1^c)}\|\rho_{\hat g}\|_{L^2(|y|>|x|/2)} \le C(1+|x|)^{-2},$$
since $|z|^{-2} \in L^{6/5}(B_1)$ ($12/5 < 3$), $\|\rho_{\hat g}\|_{L^6(B_1(x))} \le C|x|^{-10/3}$, and $\|\rho_{\hat g}\|_{L^2(|y|>|x|/2)} \le C|x|^{-2}$. Thus $U_{\hat g} \in C^1_0(\mathbb{R}^3)$, and on $\Omega$, $|B U_{\hat g}(x,v)| \le C(1+|x|)^{1/2}(1+|x|)^{-2} = C(1+|x|)^{-3/2}$ is globally bounded and continuous. Consequently, the pointwise formula
$$\hat g(z) = -F'(\mathcal{Q}(z)) \int_0^\infty e^{-\gamma_* s} (B U_{\hat g})(\Phi_{-s}(z))\,ds \quad (z \in \Omega), \qquad \hat g(z) = 0 \quad (z \notin \Omega),$$
defines a representative in $C_0(\mathbb{R}^6)$ (continuity on $\Omega$ by dominated convergence; as $\mathcal{Q}(z) \to 0^+$ or $|z| \to \infty$, $F'(\mathcal{Q}(z)) \to 0$ uniformly while the integral is uniformly bounded by $\gamma_*^{-1}\|B U_{\hat g}\|_{L^\infty(\Omega)}$). For every $z \in \Omega$ and $t \in \mathbb{R}$, substituting $\tau = t - s$ gives $g(t, \Phi_t(z)) = -F'(\mathcal{Q}(z))\int_{-\infty}^t e^{\gamma_* \tau} (B U_{\hat g})(\Phi_\tau(z))\,d\tau$, which is $C^1$ in $t$ with derivative $e^{\gamma_* t}(\nabla U_{\hat g} \cdot \nabla_v f_0)(\Phi_t(z))$; for $z \notin \Omega$, both sides are identically $0$. Finally, $\rho_{\hat g} \in C_0(\mathbb{R}^3)$ (since $|\rho_{\hat g}(x)| \le C w(r)$ and $\hat g \in C_0(\mathbb{R}^6)$ vanishes for $|v| \ge \sqrt{2}$), and applying $P_{2,0}$ to the continuous function $\rho_{\hat g}$ (using $P_{2,0}\Phi_* = \Phi_*$ and $SO(3)$-equivariance of the map $\Phi_* \mapsto \rho_{\hat g}$) shows $\rho_{\hat g}(x) = \varrho(|x|) Y_{2,0}(x/|x|)$ and $U_{\hat g}(x) = \phi_*(|x|) Y_{2,0}(x/|x|)$. $\square$

---

## 4. Exact Orbital-Plane Representation and Singularity-Free Plummer Coordinates

### 4.1. Reduction of $\langle \Phi, M_2(\gamma)\Phi\rangle_{\mathcal{H}}$ to a Fourier sum over orbits

Let $\phi : [0,\infty) \to \mathbb{R}$ be of the form $\phi(r) = r^2 \tilde\phi(\sqrt{1+r^2})$ where $\tilde\phi \in C^\infty([1,\infty))$ satisfies $|\tilde\phi(s)| \le C s^{-4}$ and $|\tilde\phi'(s)| \le C s^{-5}$. For each $m \in \{-2,-1,0,1,2\}$, set $\Phi_m(x) := \phi(|x|) Y_{2,m}(x/|x|)$. Since $r^2 Y_{2,m}(\hat x)$ is a homogeneous harmonic polynomial of degree $2$, $\Phi_m \in C^\infty(\mathbb{R}^3)$ with $|\Phi_m(x)| \le C(1+r)^{-2}$ and $|\nabla \Phi_m(x)| \le C(1+r)^{-3}$, so $\Phi_m \in \mathcal{H}$ (truncating by $1 - \chi(r/R)$ converges to $\Phi_m$ in $\dot H^1$ as $R \to \infty$), and $\Phi_0 \in \mathcal{H}_{2,0}$ is real-valued.

**Lemma 4 (Orbital Fourier formula).** Let $\gamma > 0$ and $\Phi_0 = \phi Y_{2,0}$ as above. Let $\mathcal{D} := \{(s_-, s_+) \in \mathbb{R}^2 : 1 < s_- < s_+,\ (s_-^2 - 1)(s_+^2 - 1) < r_a^2(s_- s_+ + 1)\}$. For $(s_-, s_+) \in \mathcal{D}$, set $u := s_- + s_+$, $v := s_- s_+$, $D_0 := uv$, $A_0 := v + 1$, $a := s_- - 1$, $b := s_+ - 1$, and
$$\varepsilon := \frac{v+1}{uv}, \qquad K := \frac{(s_-^2-1)(s_+^2-1)}{uv}, \qquad L := \sqrt{2K}, \qquad \mathcal{Q} := \varepsilon - \frac{K}{r_a^2} > 0, \qquad a_L := \frac{2L}{r_a^2}.$$
For $\theta \in [0,\pi]$, define $s(\theta) := 1 + a\cos^2(\theta/2) + b\sin^2(\theta/2)$, $r(\theta) := \sqrt{s(\theta)^2 - 1}$, $P(s) := A_0 s + u$,
$$\frac{dt}{d\theta}(\theta) := s(\theta)^{3/2}\sqrt{\frac{D_0}{2 P(s(\theta))}}, \qquad G(s) := \frac{A_0 s(3s+1) + u(4s^2 + 3s + 1)}{2(s+1)\sqrt{P(s)}\left[2 s^{3/2}\sqrt{A_0 + u} + (s+1)\sqrt{P(s)}\right]},$$
and let $t(\theta) := \int_0^\theta \frac{dt}{d\theta'}\,d\theta'$, $\eta(\theta) := \int_0^\theta G(s(\theta'))\,d\theta'$, $T_r := 2 t(\pi)$, $\eta_\pi := \eta(\pi)$, $\Delta\psi := \pi + 2\sqrt{ab}\,\eta_\pi$, $\Omega_1 := \frac{2\pi}{T_r}$, $\Omega_2 := \frac{\Delta\psi}{T_r}$, and $\omega_{n_1, 2} := n_1 \Omega_1 + 2\Omega_2 = (n_1 + 1)\Omega_1 + \omega_p$ with $\omega_p := \frac{4\sqrt{ab}\,\eta_\pi}{T_r}$. Define, for $n_1 \in \mathbb{Z}$,
$$C_{n_1, 0} := 2\int_0^\pi \phi(r(\theta)) \cos\bigl(n_1 \Omega_1 t(\theta)\bigr)\,\frac{dt}{d\theta}\,d\theta,$$
$$C_{n_1, 2} := 2\int_0^\pi \bigl(s(\theta)+1\bigr)\tilde\phi(s(\theta))\Bigl[\bigl(a\cos^2\tfrac{\theta}{2} - b\sin^2\tfrac{\theta}{2}\bigr)\cos\beta_{n_1}(\theta) - \sqrt{ab}\sin\theta\sin\beta_{n_1}(\theta)\Bigr]\frac{dt}{d\theta}\,d\theta,$$
where $\beta_{n_1}(\theta) := 2\sqrt{ab}\,\eta(\theta) - \omega_{n_1, 2} t(\theta)$, and $I_2 := 2\int_0^\pi \phi(r(\theta))^2\,\frac{dt}{d\theta}\,d\theta$. Then:
1. $\pi < \Delta\psi < 2\pi$ for every $(s_-, s_+)$ with $1 < s_- < s_+$; in particular $\omega_{n_1, 2} \ge \omega_p > 0$ for all $n_1 \ge -1$, and $\omega_{n_1, 2} < 0$ for all $n_1 \le -2$.
2. Parseval's identity holds: $\sum_{n_1 \in \mathbb{Z}} \frac{C_{n_1, 0}^2}{T_r} = \sum_{n_1 \in \mathbb{Z}} \frac{C_{n_1, 2}^2}{T_r} = I_2$.
3. We have
   $$\langle \Phi_0, M_2(\gamma)\Phi_0 \rangle_{\mathcal{H}} = 2\pi \iint_{\mathcal{D}} F'(\mathcal{Q})\,\mathcal{J}(s_-, s_+)\,\mathcal{I}_\gamma(s_-, s_+)\,ds_-\,ds_+,$$
   where
   $$\mathcal{J}(s_-, s_+) := \frac{(s_+ - s_-)\bigl[v(v+1)^2 + u^2(v+2)\bigr]}{u^3 v^3},$$
   $$\mathcal{I}_\gamma(s_-, s_+) := \frac{1}{4}\sum_{n_1 \in \mathbb{Z}} \frac{(n_1\Omega_1)^2}{\gamma^2 + (n_1\Omega_1)^2}\,\frac{C_{n_1, 0}^2}{T_r} + \frac{3}{4}\sum_{n_1 \in \mathbb{Z}} \frac{\omega_{n_1, 2}(\omega_{n_1, 2} + a_L)}{\gamma^2 + \omega_{n_1, 2}^2}\,\frac{C_{n_1, 2}^2}{T_r}.$$

*Proof.*
*Step 1 (Averaging over $m$).* Consider the Hermitian matrix $Q_{m,m'} := \langle \Phi_m, M(\gamma)\Phi_{m'}\rangle_{\mathcal{H}}$ on $\mathbb{C}^5$. Since $M(\gamma)$ commutes with $\mathcal{R}_O$ and $\operatorname{span}\{Y_{2,m}\}_{m=-2}^2$ carries an irreducible unitary representation of $SO(3)$, Schur's lemma implies $Q$ is a scalar multiple of the identity, so $\langle \Phi_0, M_2(\gamma)\Phi_0\rangle_{\mathcal{H}} = \frac{1}{5}\sum_{m=-2}^2 \langle \Phi_m, M(\gamma)\Phi_m\rangle_{\mathcal{H}}$. Since $\Phi_m$ and $B\Phi_m$ are bounded on $\Omega$ (as $|B\Phi_m| \le C(1+r)^{1/2}(1+r)^{-3} \le C$) and $\mu_F(\Omega) < \infty$, Fubini's theorem lets us interchange the phase-space integral with $\int_0^\infty e^{-\gamma \tau}\,d\tau$. For any $z = (x,v) \in \Omega$ with $x \ne 0$ and $L > 0$, write $(x(\tau), v(\tau)) = \Phi_\tau(z)$ (note $x(\tau) \ne 0$ for all $\tau$ because $L = |x(\tau)\times v(\tau)| > 0$). By the spherical harmonic addition theorem, $\frac{1}{5}\sum_{m=-2}^2 \overline{Y_{2,m}(\hat x)} Y_{2,m}(\hat y) = \frac{1}{4\pi} P_2(\hat x \cdot \hat y)$. In the fixed orbital plane orthogonal to $\mathbf{L}$, choose a positively oriented orthonormal basis $(e_1, e_2, \hat{\mathbf{L}})$ and write $x(\tau) = r(\tau)(\cos\psi(\tau)\,e_1 + \sin\psi(\tau)\,e_2)$, where $\psi \in C^\infty(\mathbb{R})$ satisfies $\dot\psi(\tau) = L/r(\tau)^2$ (since $\mathbf{L} = x \times v = r^2 \dot\psi\,\hat{\mathbf{L}}$). Then $R_{\mathbf{L},\alpha} x(\tau)$ has polar angle $\psi(\tau) + L\alpha$, so
$$\frac{1}{5}\sum_{m=-2}^2 \overline{\Phi_m(x(0))}\,\Phi_m(R_{\mathbf{L},\alpha} x(\tau)) = \frac{1}{4\pi}\phi(r(0))\phi(r(\tau)) P_2\bigl(\cos(\psi(\tau) + L\alpha - \psi(0))\bigr).$$
Using $P_2(\cos\Delta) = \frac{3}{2}\cos^2\Delta - \frac{1}{2} = \sum_{n_2 \in \{-2,0,2\}} c_{2,n_2} e^{i n_2 \Delta}$ with $c_{2,0} = \frac{1}{4}$ and $c_{2,\pm 2} = \frac{3}{8}$, and applying $(\partial_\tau + r_a^{-2}\partial_\alpha)|_{\tau = -\sigma,\, \alpha = 0}$ (since $(B_T\Phi_m)(x(\tau), v(\tau)) = \partial_\tau \Phi_m(x(\tau))$ and $(B_L\Phi_m)(x(\tau), v(\tau)) = \partial_\alpha|_{\alpha=0}\Phi_m(R_{\mathbf{L},\alpha}x(\tau))$), we obtain
$$\frac{1}{5}\sum_{m=-2}^2 \overline{\Phi_m(x)}\,\bigl[(\gamma+T)^{-1}B\Phi_m\bigr](x,v) = \frac{1}{4\pi}\sum_{n_2 \in \{-2,0,2\}} c_{2,n_2} \overline{f_{n_2}(0)} \int_0^\infty e^{-\gamma\sigma}\left(f_{n_2}'(-\sigma) + \frac{i n_2 L}{r_a^2} f_{n_2}(-\sigma)\right) d\sigma,$$
where $f_{n_2}(\tau) := \phi(r(\tau)) e^{i n_2 \psi(\tau)}$. Notice this expression depends on $(x,v)$ only through $(r, v_r, v_t)$ (where $v_r = v \cdot \hat x$ and $v_t = L/r$), since shifting $\psi$ by a constant cancels between $\overline{f_{n_2}(0)}$ and $f_{n_2}(-\sigma)$.

*Step 2 (Exact Plummer orbit parametrization and Jacobian).* Remove from $\Omega$ the null set $\{x = 0\} \cup \{L = 0\} \cup \{v_r = 0\}$ to obtain $\Omega'$. For $(x,v) \in \Omega'$, set $\varepsilon = -E > 0$, $K = L^2/2 > 0$, and $s_0 = \sqrt{1+r^2} > 1$. Then
$$v_r^2 = 2\left(\frac{1}{s_0} - \varepsilon - \frac{K}{s_0^2 - 1}\right) = \frac{2\,g(s_0)}{s_0(s_0^2 - 1)}, \qquad g(s) := -\varepsilon s^3 + s^2 + (\varepsilon - K)s - 1.$$
Because $\lim_{s\to -\infty} g(s) = +\infty$, $g(0) = -1 < 0$, $g(1) = -K < 0$, $g(s_0) > 0$, and $\lim_{s\to +\infty} g(s) = -\infty$, the cubic $g$ has three distinct real roots: one in $(-\infty, 0)$, one $s_- \in (1, s_0)$, and one $s_+ \in (s_0, \infty)$. Solving $\frac{1}{s_-} - \frac{K}{s_-^2-1} = \frac{1}{s_+} - \frac{K}{s_+^2-1} = \varepsilon$ and cancelling $s_+ - s_- > 0$ from $s_+^2 - s_-^2 = (s_+ - s_-)(s_+ + s_-)$ gives uniquely $K = \frac{(s_-^2-1)(s_+^2-1)}{uv}$ and $\varepsilon = \frac{v+1}{uv}$. Conversely, for any $1 < s_- < s_+$, these formulas give $\varepsilon > 0$, $K > 0$, and the exact polynomial identity
$$2\left(\frac{1}{s} - \varepsilon - \frac{K}{s^2 - 1}\right) = \frac{2(s - s_-)(s_+ - s)\bigl((v+1)s + u\bigr)}{s(s^2 - 1) uv}$$
(both sides multiplied by $\frac{1}{2}s(s^2-1)uv$ are cubics in $s$ with leading term $-(v+1)s^3$, constant term $-uv$, and roots $s_-, s_+$). Moreover, $\mathcal{Q} = \varepsilon - K/r_a^2 > 0$ holds if and only if $(s_-^2 - 1)(s_+^2 - 1) < r_a^2(v+1)$, i.e. $(s_-, s_+) \in \mathcal{D}$.

Writing $\varepsilon = \frac{1}{u} + \frac{1}{uv}$ and $K = \frac{(v+1)^2}{uv} - \frac{u}{v}$ (since $(s_-^2-1)(s_+^2-1) = v^2 - (u^2 - 2v) + 1 = (v+1)^2 - u^2$), we compute
$$\det\frac{\partial(\varepsilon, K)}{\partial(u, v)} = \left(-\frac{v+1}{u^2 v}\right)\left(\frac{v^2-1}{uv^2} + \frac{u}{v^2}\right) - \left(-\frac{1}{uv^2}\right)\left(-\frac{(v+1)^2}{u^2 v} - \frac{1}{v}\right) = -\frac{v(v+1)^2 + u^2(v+2)}{u^3 v^3},$$
and $\left|\det\frac{\partial(u,v)}{\partial(s_-, s_+)}\right| = s_+ - s_- > 0$. Hence $(s_-, s_+) \mapsto (\varepsilon, K)$ is a $C^\infty$ diffeomorphism onto the set of non-radial, non-circular bound-orbit invariants in $\Omega'$, with Jacobian $\mathcal{J}(s_-, s_+)$.

For fixed $(s_-, s_+) \in \mathcal{D}$, because $s_-$ and $s_+$ are simple roots of $g$, the effective radial acceleration $\ddot r = \frac{d}{dr}(\Psi(r) - K/r^2)$ is strictly positive at $r_- = \sqrt{s_-^2-1}$ and strictly negative at $r_+ = \sqrt{s_+^2-1}$, so the radial motion oscillates smoothly and periodically between $r_-$ and $r_+$. Choosing the time origin $t = 0$ at pericentre $r(0) = r_-$ with $\psi(0) = 0$, on the outgoing half-period $r \in (r_-, r_+)$ we substitute $s(\theta) = s_- + (s_+ - s_-)\sin^2(\theta/2) = 1 + a\cos^2(\theta/2) + b\sin^2(\theta/2)$ for $\theta \in (0,\pi)$. Then $ds = \frac{s_+-s_-}{2}\sin\theta\,d\theta = \sqrt{(s-s_-)(s_+-s)}\,d\theta$ and $dr = \frac{s}{r}\,ds$, while $v_r = \frac{1}{r}\sqrt{\frac{2(s-s_-)(s_+-s)P(s)}{s D_0}}$. Cancelling $r$ and $\sqrt{(s-s_-)(s_+-s)}$ gives
$$dt = \frac{dr}{v_r} = s^{3/2}\sqrt{\frac{D_0}{2 P(s)}}\,d\theta,$$
so the half-period is $t(\pi)$ and the full radial period is $T_r = 2 t(\pi)$, with $r(-t) = r(t)$, $r(t+T_r) = r(t)$, $\psi(-t) = -\psi(t)$, and $\psi(t + T_r) = \psi(t) + 2\psi(T_r/2)$.

*Step 3 (Azimuthal angle and bounds on $\Delta\psi$).* Define $\alpha(\theta) \in [0,\pi]$ for $\theta \in [0,\pi]$ by $\tan(\alpha/2) = \sqrt{b/a}\tan(\theta/2)$ (with $\alpha(\pi) = \pi$). Since $s - 1 = a\cos^2(\theta/2) + b\sin^2(\theta/2) > 0$, differentiating yields $\frac{d\alpha}{d\theta} = \frac{\sqrt{ab}}{s - 1}$, and the double-angle formulas give
$$(s-1)\cos\alpha(\theta) = a\cos^2\tfrac{\theta}{2} - b\sin^2\tfrac{\theta}{2}, \qquad (s-1)\sin\alpha(\theta) = \sqrt{ab}\sin\theta.$$
Using $L = \sqrt{\frac{2 ab (s_-+1)(s_++1)}{D_0}} = \sqrt{\frac{2 ab (A_0 + u)}{D_0}}$ (as $(s_-+1)(s_++1) = v + u + 1 = A_0 + u$) and $r^2 = (s-1)(s+1)$, we obtain
$$\frac{d\psi}{d\theta} = \frac{L}{r^2}\frac{dt}{d\theta} = \frac{s^{3/2}\sqrt{A_0 + u}}{(s+1)\sqrt{P(s)}}\,\frac{\sqrt{ab}}{s-1} = \frac{1}{2}\sqrt{\mathcal{R}(s)}\,\frac{d\alpha}{d\theta}, \qquad \mathcal{R}(s) := \frac{4 s^3 (A_0 + u)}{(s+1)^2 P(s)}.$$
Since $4s^3 - s(s+1)^2 = (s-1)s(3s+1)$ and $4s^3 - (s+1)^2 = (s-1)(4s^2 + 3s + 1)$,
$$\mathcal{R}(s) - 1 = \frac{(s-1)\bigl[A_0 s(3s+1) + u(4s^2 + 3s + 1)\bigr]}{(s+1)^2 P(s)},$$
and rationalizing $\frac{1}{2}(\sqrt{\mathcal{R}(s)} - 1) = \frac{\mathcal{R}(s) - 1}{2(\sqrt{\mathcal{R}(s)} + 1)} = (s-1) G(s)$ gives $\frac{d\psi}{d\theta} = \frac{1}{2}\frac{d\alpha}{d\theta} + \sqrt{ab}\,G(s(\theta))$. Integrating from $0$ to $\theta$ yields $\psi(t(\theta)) = \frac{1}{2}\alpha(\theta) + \sqrt{ab}\,\eta(\theta)$, and at $\theta = \pi$ we get $\Delta\psi = 2\psi(T_r/2) = \pi + 2\sqrt{ab}\,\eta_\pi$. Since $G(s) > 0$ for all $s \ge 1$ and $a, b > 0$, we have $\Delta\psi > \pi$.

For the upper bound $\Delta\psi < 2\pi$, substitute $\zeta = 1/r \in (\zeta_+, \zeta_-)$ with $\zeta_\pm = 1/r_\pm$:
$$\Delta\psi = 2\int_{\zeta_+}^{\zeta_-} \frac{d\zeta}{\sqrt{\frac{2}{L^2}(q(\zeta) - \varepsilon) - \zeta^2}}, \qquad q(\zeta) := \Psi(1/\zeta) = \frac{\zeta}{\sqrt{1+\zeta^2}}.$$
Since $q''(\zeta) = -3\zeta(1+\zeta^2)^{-5/2} < 0$ on $(0,\infty)$, $q$ is strictly concave, so on $(\zeta_+, \zeta_-)$ it lies strictly above its secant line $\ell(\zeta)$ connecting $(\zeta_+, q(\zeta_+))$ and $(\zeta_-, q(\zeta_-))$. The quadratic $\frac{2}{L^2}(\ell(\zeta) - \varepsilon) - \zeta^2$ has leading term $-\zeta^2$ and vanishes at $\zeta_\pm$, so it equals $(\zeta_- - \zeta)(\zeta - \zeta_+)$. Thus $\Delta\psi < 2\int_{\zeta_+}^{\zeta_-} \frac{d\zeta}{\sqrt{(\zeta_- - \zeta)(\zeta - \zeta_+)}} = 2\pi$. This proves (1), since $\omega_{-1,2} = \frac{2(\Delta\psi - \pi)}{T_r} > 0$ and $\omega_{-2,2} = -\frac{2(2\pi - \Delta\psi)}{T_r} < 0$.

*Step 4 (Fourier series and phase-space integration).* In spherical coordinates for $x$ ($4\pi r^2\,dr$) and cylindrical-around-$\hat x$ coordinates for $v$ ($2\pi v_t\,dv_t\,dv_r$), changing $(|v_r|, v_t) \mapsto (\varepsilon, K)$ for each sign of $v_r$ gives $v_t\,dv_t = r^{-2}\,dK$ and $d|v_r| = |v_r|^{-1}\,d\varepsilon$, so $dx\,dv$ pushes forward to $8\pi^2\,d\varepsilon\,dK\,\frac{dr}{|v_r|}$ per sign of $v_r$. Summing over both signs of $v_r$ integrates $t_0$ over one full period $[0, T_r]$, and multiplying by the $\frac{1}{4\pi}$ from Step 1 gives $2\pi$.

For each $n_2 \in \{-2, 0, 2\}$, the function $h_{n_2}(t) := f_{n_2}(t) e^{-i n_2 \Omega_2 t} = \phi(r(t)) e^{i n_2(\psi(t) - \Omega_2 t)}$ is $C^\infty$ and $T_r$-periodic, with $h_{n_2}(-t) = \overline{h_{n_2}(t)}$ (since $\phi$ is real, $r$ is even, and $\psi$ is odd). Its Fourier series $h_{n_2}(t) = \sum_{n_1 \in \mathbb{Z}} W_{n_1, n_2} e^{i n_1 \Omega_1 t}$ and its termwise derivative converge uniformly and absolutely, with real coefficients
$$W_{n_1, n_2} = \frac{1}{T_r}\int_{-T_r/2}^{T_r/2} \phi(r(t)) e^{i(n_2\psi(t) - \omega_{n_1, n_2} t)}\,dt = \frac{2}{T_r}\int_0^{T_r/2} \phi(r(t))\cos\bigl(n_2\psi(t) - \omega_{n_1, n_2} t\bigr)\,dt,$$
where $\omega_{n_1, n_2} := n_1\Omega_1 + n_2\Omega_2$. Note $W_{-n_1, -n_2} = W_{n_1, n_2}$. For $n_2 = 0$, $T_r W_{n_1, 0} = C_{n_1, 0}$. For $n_2 = 2$, $2\psi(t(\theta)) - \omega_{n_1, 2} t(\theta) = \alpha(\theta) + \beta_{n_1}(\theta)$, and $\phi(r(\theta)) = (s-1)(s+1)\tilde\phi(s)$; expanding $\cos(\alpha + \beta_{n_1})$ and substituting $(s-1)\cos\alpha$, $(s-1)\sin\alpha$ from Step 3 gives $T_r W_{n_1, 2} = C_{n_1, 2}$. Parseval's identity for $h_{n_2}$ (noting $|h_{n_2}(t)| = |\phi(r(t))|$) gives $T_r \sum_{n_1} W_{n_1, n_2}^2 = \int_0^{T_r} \phi(r(t))^2\,dt = I_2$, proving (2).

Finally, substituting $f_{n_2}(t) = \sum_{n_1} W_{n_1, n_2} e^{i\omega_{n_1, n_2} t}$ into Step 1, integrating termwise over $\sigma \in (0,\infty)$ (justified by uniform convergence of $f_{n_2}, f_{n_2}'$ and $e^{-\gamma\sigma} \in L^1(0,\infty)$) using $\int_0^\infty e^{-(\gamma + i\omega)\sigma}\,d\sigma = (\gamma + i\omega)^{-1}$, and integrating over $t_0 \in [0, T_r]$ by orthogonality of $\{e^{i n_1 \Omega_1 t_0}\}$ gives
$$\int_0^{T_r} \overline{f_{n_2}(t_0)} \int_0^\infty e^{-\gamma\sigma}\left(f_{n_2}'(t_0 - \sigma) + \frac{i n_2 L}{r_a^2} f_{n_2}(t_0 - \sigma)\right) d\sigma\,dt_0 = \sum_{n_1 \in \mathbb{Z}} \frac{i(\omega_{n_1, n_2} + n_2 L / r_a^2)}{\gamma + i\omega_{n_1, n_2}}\,\frac{(T_r W_{n_1, n_2})^2}{T_r}.$$
Pairing $(n_1, n_2)$ with $(-n_1, -n_2)$ and using $\frac{1}{2}\left(\frac{i(\omega + \alpha_0)}{\gamma + i\omega} + \frac{-i(\omega + \alpha_0)}{\gamma - i\omega}\right) = \frac{\omega(\omega + \alpha_0)}{\gamma^2 + \omega^2}$, together with $c_{2,0} = \frac{1}{4}$ and $c_{2,2} + c_{2,-2} = \frac{3}{4}$, gives (3). $\square$

---

## 5. Trial Potential, Domain Partition, and Rigorous Tail Bounds

### 5.1. Trial potential and exact $\dot H^1$ norm

For $a_0 > 0$, set $\phi_{a_0}(r) := \frac{r^2}{(a_0^2 + r^2)^2}$. Our trial potential is $\Phi_0(x) = \phi(|x|) Y_{2,0}(x/|x|)$ with
$$\phi(r) := \phi_{3/2}(r) + \phi_5(r) = \frac{r^2}{(9/4 + r^2)^2} + \frac{r^2}{(25 + r^2)^2} = r^2\left(\frac{1}{(s^2 + 5/4)^2} + \frac{1}{(s^2 + 24)^2}\right),$$
so $\tilde\phi(s) = (s^2 + d_1^2)^{-2} + (s^2 + d_2^2)^{-2}$ with $d_1^2 = 5/4$ and $d_2^2 = 24$. Clearly $\phi(r) > 0$ for all $r > 0$, so $I_1 := 2\int_0^\pi |\phi(r(\theta))|\,\frac{dt}{d\theta}\,d\theta = C_{0,0}$, and $|C_{n_1, 2}| \le I_1$ for all $n_1 \in \mathbb{Z}$.

**Lemma 5 (Exact norm of $\Phi_0$).** For all $a_1, a_2 > 0$,
$$\langle \phi_{a_1} Y_{2,0}, \phi_{a_2} Y_{2,0} \rangle_{\mathcal{H}} = \frac{a_1^2 + 5 a_1 a_2 + a_2^2}{4(a_1 + a_2)^5}.$$
Consequently,
$$\|\Phi_0\|_{\mathcal{H}}^2 = \frac{3116777377}{160398576000}.$$

*Proof.* For $a, b > 0$, partial fractions (for $a \ne b$, and continuity at $a = b$) give
$$K_0(a,b) := \int_0^\infty \frac{dr}{(a^2+r^2)(b^2+r^2)} = \frac{\pi}{2ab(a+b)}, \qquad K_1(a,b) := \int_0^\infty \frac{r^2\,dr}{(a^2+r^2)(b^2+r^2)} = \frac{\pi}{2(a+b)}.$$
Since $\frac{r^4}{(a^2+r^2)(b^2+r^2)} - 1 = -\frac{(a^2+b^2)r^2 + a^2 b^2}{(a^2+r^2)(b^2+r^2)}$, integrating over $(0,\infty)$ yields
$$\int_0^\infty \left(\frac{r^4}{(a^2+r^2)(b^2+r^2)} - 1\right) dr = -(a^2+b^2)K_1(a,b) - a^2 b^2 K_0(a,b) = -\frac{\pi}{2}\left(a + b - \frac{ab}{a+b}\right).$$
Applying $\frac{1}{4ab}\partial_a\partial_b$ under the integral sign (justified by uniform domination on compact subsets of $(0,\infty)^2$, since $\partial_a\frac{r^2}{a^2+r^2} = -\frac{2a r^2}{(a^2+r^2)^2} = O(r^{-2})$) and using $\partial_a\partial_b\bigl(\frac{ab}{a+b}\bigr) = \frac{2ab}{(a+b)^3}$ gives $\int_0^\infty \frac{r^4\,dr}{(a^2+r^2)^2(b^2+r^2)^2} = \frac{\pi}{4(a+b)^3}$, and hence
$$\int_0^\infty \frac{6}{r^2}\phi_a(r)\phi_b(r)\,r^2\,dr = \frac{3\pi}{2(a+b)^3}.$$
For the derivative term, set $\psi_a(r) := \frac{r^2}{a^2+r^2}$, so $\phi_a = -\frac{1}{2a}\partial_a \psi_a$, $\phi_a' = -\frac{1}{2a}\partial_a \psi_a'$, and $\psi_a'(r) = \frac{2 a^2 r}{(a^2+r^2)^2}$. Then $\int_0^\infty \psi_a'(r)\psi_b'(r)\,r^2\,dr = 4 a^2 b^2 \int_0^\infty \frac{r^4\,dr}{(a^2+r^2)^2(b^2+r^2)^2} = \frac{\pi a^2 b^2}{(a+b)^3}$. Differentiating under the integral sign with $\frac{1}{4ab}\partial_a\partial_b$ (justified by uniform domination on compact subsets of $(0,\infty)^2$ since $|\partial_a \psi_a'(r)| \le C r(1+r^2)^{-2}$):
$$\partial_b\!\left(\frac{a^2 b^2}{(a+b)^3}\right) = \frac{a^2 b(2a - b)}{(a+b)^4}, \qquad \partial_a\!\left(\frac{a^2 b(2a - b)}{(a+b)^4}\right) = \frac{2ab(-a^2 + 4ab - b^2)}{(a+b)^5},$$
so $\int_0^\infty \phi_a'(r)\phi_b'(r)\,r^2\,dr = \frac{\pi(-a^2 + 4ab - b^2)}{2(a+b)^5}$. Adding $\frac{3\pi(a+b)^2}{2(a+b)^5} = \frac{\pi(3a^2 + 6ab + 3b^2)}{2(a+b)^5}$ gives $\frac{\pi(a^2 + 5ab + b^2)}{(a+b)^5}$, and dividing by $4\pi$ yields the stated formula. Evaluating at $(a_1, a_2) = (3/2, 5)$ gives
$$\frac{7}{128(3/2)^3} + 2\cdot\frac{9/4 + 75/2 + 25}{4(13/2)^5} + \frac{7}{128\cdot 125} = \frac{7}{432} + \frac{1036}{371293} + \frac{7}{16000} = \frac{3116777377}{160398576000}.$$
(This value is also independently enclosed in `verify.py` by validated quadrature of the integral via $r = 3\tan u$.) $\square$

### 5.2. Elementary bounds on $G$, $\Delta\psi$, $T_r$, and $I_1$

**Lemma 6 (Core and outer-tail bounds).** Let $r_a \ge 1$ and $\gamma > 0$.
1. For all $1 \le s_- \le s_+$ and $s \ge 1$, $G(s) \le \frac{\sqrt{2}}{s}$, and $\Delta\psi - \pi \le \frac{2\sqrt{2}\,\pi\sqrt{ab}}{\sqrt{s_- s_+}}$. For all $(s_-, s_+) \in \mathcal{D}$, $\Delta\psi - \pi \le \frac{2\pi r_a}{\sqrt{s_+}}$.
2. *(Core, $1 < s_+ \le S_{\min} = \frac{11}{10}$.)* For every $(s_-, s_+) \in \mathcal{D}$ with $s_+ \le \frac{11}{10}$, we have $-\omega_{-2,2} > a_L$, and hence $\mathcal{I}_\gamma(s_-, s_+) \ge 0$.
3. *(Outer tail, $s_+ > S_{\max}$.)* Let $S_{\max} \in \mathbb{N}$ satisfy $3 S_{\max} > r_a^2$, $3(S_{\max}^2 - 1) > r_a^2(2 S_{\max} + 1)$, and $S_{\max} > 4 r_a^2$. Set $\varepsilon_0 := S_{\max}^{-1}$, $\delta_0 := \pi(1 - 2 r_a / \sqrt{S_{\max}}) > 0$, $\kappa := (1 + \varepsilon_0)^{3/2}/r_a$,
   $$I_{1,\max} := \frac{9\pi}{8}\sqrt{2(1 + 2\varepsilon_0)}\sum_{j=1}^2 \frac{1}{\sqrt{1 + d_j}}, \qquad C_F := \frac{3}{2\sqrt{2}\,\pi^3}\left[16(1 - r_a^{-2})\varepsilon_0^2 + 3 r_a^{-2}\right].$$
   Then the contribution of $\mathcal{D}_{\mathrm{out}} := \{(s_-, s_+) \in \mathcal{D} : s_+ > S_{\max}\}$ satisfies
   $$2\pi \iint_{\mathcal{D}_{\mathrm{out}}} F'(\mathcal{Q})\,\mathcal{J}\,\mathcal{I}_\gamma\,ds_-\,ds_+ \ge -\frac{\sqrt{2}\,\pi^2}{8}\, C_F r_a I_{1,\max}^2 \varepsilon_0^3 \left[\frac{1}{2\delta_0} + \frac{1}{2\pi}\left(\ln\!\left(1 + \frac{\pi\kappa}{\delta_0 \varepsilon_0}\right) + \frac{1}{3}\right)\right].$$

*Proof.*
(1) For $s \ge 1$, $s(3s+1) \le 4s(s+1)$ and $4s^2 + 3s + 1 = 4s(s+1) - (s-1) \le 4s(s+1)$, so the numerator of $G(s)$ is at most $4s(s+1)(A_0 + u)$. Dropping the positive term $(s+1)\sqrt{P(s)}$ in the denominator and using $P(s) = A_0 s + u \ge A_0 s$ gives
$$G(s) \le \frac{4s(s+1)(A_0 + u)}{4(s+1)s^{3/2}\sqrt{A_0 s}\sqrt{A_0 + u}} = \frac{\sqrt{1 + u/A_0}}{s} \le \frac{\sqrt{2}}{s},$$
because $A_0 - u = (s_- - 1)(s_+ - 1) \ge 0$. Recall that for any $\alpha_1, \alpha_2 > 0$, substituting $\tan(\varphi/2) = \sqrt{\alpha_2/\alpha_1}\tan(\theta/2)$ yields $\int_0^\pi \frac{d\theta}{\alpha_1 \cos^2(\theta/2) + \alpha_2 \sin^2(\theta/2)} = \frac{\pi}{\sqrt{\alpha_1 \alpha_2}}$. Applying this with $(\alpha_1, \alpha_2) = (s_-, s_+)$ gives $\Delta\psi - \pi = 2\sqrt{ab}\int_0^\pi G(s(\theta))\,d\theta \le \frac{2\sqrt{2}\,\pi\sqrt{ab}}{\sqrt{s_- s_+}}$. On $\mathcal{D}$, $ab(s_-+1)(s_++1) = (s_-^2-1)(s_+^2-1) < r_a^2(s_- s_+ + 1)$, and $s_-(s_-+1)(s_++1) - 2(s_- s_+ + 1) = (s_- - 1)(s_- s_+ + s_- + 2) \ge 0$, so $\frac{ab}{s_- s_+} < \frac{r_a^2}{2 s_+}$, giving $\Delta\psi - \pi \le \frac{2\pi r_a}{\sqrt{s_+}}$.

(2) For $1 < s_- < s_+ \le S_{\min} = \frac{11}{10}$, we have $a, b \in (0, \frac{1}{10}]$ and $s, s_-, s_+ \in [1, \frac{11}{10}]$. Direct interval evaluation of $L$, $T_r \le 2\pi \sup \frac{dt}{d\theta}$, and $\Delta\psi - \pi \le 2\pi (S_{\min}-1)\sup G$ in `verify.py` (and already by hand: $L^2 = \frac{2ab(s_-+1)(s_++1)}{s_- s_+(s_-+s_+)} \le 0.01 \cdot \frac{2 \cdot 2.1^2}{2} = 0.0441$, so $a_L \le 2L \le 0.42$; $P(s) \ge 4$ and $D_0 \le 1.1^2 \cdot 2.2 = 2.662$, so $T_r \le 2\pi \cdot 1.1^{3/2}\sqrt{2.662/8} < 4.2$; and $\Delta\psi - \pi \le 0.2\sqrt{2}\,\pi < 0.3\pi$, so $x_0 := -\omega_{-2,2} = \frac{2(2\pi - \Delta\psi)}{T_r} > \frac{1.4\pi}{4.2} > 1 > 0.42 \ge a_L$) proves $x_0 > a_L$. Then for every $n_1 \le -2$, $\omega_{n_1, 2} \le -x_0 < -a_L$, so $\omega_{n_1, 2}(\omega_{n_1, 2} + a_L) > 0$; for $n_1 \ge -1$, $\omega_{n_1, 2} > 0$; and every $n_2 = 0$ term is nonnegative. Thus $\mathcal{I}_\gamma(s_-, s_+) \ge 0$.

(3) Let $(s_-, s_+) \in \mathcal{D}_{\mathrm{out}}$. First, for $s_+ > S_{\max}$, the function $s_+ \mapsto 3(s_+^2 - 1) - r_a^2(2s_+ + 1)$ has derivative $6 s_+ - 2 r_a^2 > 0$ and is positive at $S_{\max}$, so at $s_- = 2$ the quadratic $h(s_-) := (s_+^2 - 1)(s_-^2 - 1) - r_a^2(s_- s_+ + 1)$ is positive; since $h(1) < 0$ and $h$ is convex, $h(s_-) < 0$ forces $s_- < 2$. Hence $u = s_- + s_+ < (1 + 2\varepsilon_0)s_+$.

Second, since $P(s) = (v+1)s + u > vs$, we have $\frac{dt}{d\theta} \le s\sqrt{u/2}$. For each $d > 0$ and $s \ge 1$,
$$9(s^2 + d^2)^2 - 8 s^3(s + d) = s^2(s - 4d)^2 + 2 s^2 d^2 + 9 d^4 > 0,$$
so $\frac{s(s^2-1)}{(s^2+d^2)^2} \le \frac{s^3}{(s^2+d^2)^2} \le \frac{9}{8(s+d)}$. Integrating with $(\alpha_1, \alpha_2) = (s_- + d_j, s_+ + d_j)$ yields
$$I_1 \le \sqrt{2u}\sum_{j=1}^2 \frac{9}{8}\frac{\pi}{\sqrt{(s_- + d_j)(s_+ + d_j)}} \le \frac{9\pi}{8}\sqrt{\frac{2u}{s_+}}\sum_{j=1}^2 \frac{1}{\sqrt{1+d_j}} \le I_{1,\max}.$$

Third, $\varepsilon = \frac{s_- s_+ + 1}{s_- s_+(s_- + s_+)} < \frac{1}{s_+} < \varepsilon_0$ (since $s_-(s_- + s_+) - (s_- s_+ + 1) = s_-^2 - 1 > 0$). Also $v = s_- s_+ > S_{\max} = \varepsilon_0^{-1}$, so $\varepsilon = \frac{1 + v^{-1}}{u} < \frac{1 + \varepsilon_0}{u}$, i.e. $u < \frac{1+\varepsilon_0}{\varepsilon}$. Hence $T_r = 2\int_0^\pi \frac{dt}{d\theta}\,d\theta \le \sqrt{2u}\int_0^\pi s(\theta)\,d\theta = \frac{\pi}{\sqrt{2}} u^{3/2} \le \frac{\pi}{\sqrt{2}}(1+\varepsilon_0)^{3/2}\varepsilon^{-3/2}$ (since $\int_0^\pi s(\theta)\,d\theta = \frac{\pi}{2}(s_- + s_+) = \frac{\pi u}{2}$). Since $\mathcal{Q} > 0$ gives $L < r_a\sqrt{2\varepsilon}$, we have $a_L = \frac{2L}{r_a^2} < \frac{2\sqrt{2\varepsilon}}{r_a}$ and $\frac{a_L T_r}{2\pi} < \frac{\kappa}{\varepsilon}$. By (1), $\delta := 2\pi - \Delta\psi \ge \delta_0 > 0$.

Fourth, in $\mathcal{I}_\gamma$, drop all nonnegative terms ($n_2 = 0$, $n_1 \ge -1$, and $n_1 = -2-k$ with $x_k := -\omega_{-2-k, 2} \ge a_L$). For $k \ge 0$ with $0 < x_k < a_L$, we have $x_k T_r = 2\pi k + 2\delta \ge 2\pi k + 2\delta_0$, so $k \le N := \lfloor \kappa/\varepsilon \rfloor$, and since $x_k^2 - a_L x_k < 0$ and $\gamma^2 + x_k^2 > x_k^2$,
$$\frac{x_k^2 - a_L x_k}{\gamma^2 + x_k^2}\,\frac{C_{-2-k, 2}^2}{T_r} \ge \left(1 - \frac{a_L}{x_k}\right)\frac{C_{-2-k, 2}^2}{T_r} \ge -\frac{a_L C_{-2-k, 2}^2}{x_k T_r} \ge -\frac{a_L I_{1,\max}^2}{2\pi k + 2\delta_0}.$$
Since $\frac{1}{2\pi k + 2\delta_0} \le \int_{k-1}^k \frac{dt}{2\pi t + 2\delta_0}$ for every $k \ge 1$,
$$\sum_{k=0}^N \frac{1}{2\pi k + 2\delta_0} \le \frac{1}{2\delta_0} + \frac{1}{2\pi}\ln\!\left(1 + \frac{\pi N}{\delta_0}\right) \le \frac{1}{2\delta_0} + \frac{1}{2\pi}\ln\!\left(1 + \frac{\pi\kappa}{\delta_0 \varepsilon}\right).$$
For $0 < \varepsilon < \varepsilon_0$, $1 + \frac{\pi\kappa}{\delta_0 \varepsilon} \le \frac{\varepsilon_0}{\varepsilon}\left(1 + \frac{\pi\kappa}{\delta_0 \varepsilon_0}\right)$. Changing variables back via $\mathcal{J}\,ds_-\,ds_+ = d\varepsilon\,dK = L\,dL\,d\varepsilon$, enlarging the domain to $\{0 < \varepsilon < \varepsilon_0,\ 0 < L < r_a\sqrt{2\varepsilon}\}$ (the negative-part upper bound is nonnegative), and using $F'(\mathcal{Q}) \le C_F \mathcal{Q}^{1/2}$ (since $0 < \mathcal{Q} < \varepsilon_0$ and $r_a \ge 1$), we evaluate (with $L = r_a\sqrt{2\varepsilon}\sin\varphi$):
$$\int_0^{r_a\sqrt{2\varepsilon}} \left(\varepsilon - \frac{L^2}{2r_a^2}\right)^{1/2} L^2\,dL = 2\sqrt{2}\,r_a^3 \varepsilon^2 \int_0^{\pi/2} \sin^2\varphi\cos^2\varphi\,d\varphi = \frac{\sqrt{2}\,\pi}{8}\,r_a^3 \varepsilon^2.$$
Multiplying by $2\pi \cdot \frac{3}{4} \cdot C_F \cdot \frac{2}{r_a^2} = \frac{3\pi C_F}{r_a^2}$ gives $\frac{3\sqrt{2}\,\pi^2}{8} C_F r_a \varepsilon^2$. Integrating over $\varepsilon \in (0, \varepsilon_0)$ using $\int_0^{\varepsilon_0} \varepsilon^2\,d\varepsilon = \frac{\varepsilon_0^3}{3}$ and $\int_0^{\varepsilon_0} \varepsilon^2 \ln(\varepsilon_0/\varepsilon)\,d\varepsilon = \frac{\varepsilon_0^3}{9}$ yields (3). $\square$

---

## 6. Smooth Coordinates, Resonance-Tail Reduction, and Validated Quadrature

### 6.1. Smooth $(p, y)$ coordinates on $S_{\min} \le s_+ \le S_{\max}$

Set $p := 1/s_+ \in [p_{\min}, p_{\mathrm{core}}]$ with $p_{\min} := S_{\max}^{-1} = \frac{1}{150}$ and $p_{\mathrm{core}} := S_{\min}^{-1} = \frac{10}{11}$, so $ds_+ = p^{-2}\,dp$ and $b = s_+ - 1 = \frac{1-p}{p}$. For fixed $p \in (0,1)$, writing $s_- = 1 + a$ ($a > 0$), the condition $\mathcal{Q} > 0$ reads
$$(1 - p^2) a^2 + B_p a - C_p < 0, \qquad B_p := 2(1 - p^2) - r_a^2 p, \qquad C_p := r_a^2 p (1 + p) > 0.$$
Its unique positive root is $a_q(p) := \frac{2 C_p}{B_p + \sqrt{B_p^2 + 4(1-p^2)C_p}}$ (note $\sqrt{B_p^2 + 4(1-p^2)C_p} > |B_p|$, so the denominator is strictly positive for all $p \in (0,1)$). Thus $a \in (0, \min(b, a_q(p)))$. The boundary $a_q(p) = b$ (i.e. $\mathcal{Q}(s_+, s_+) = 0$) is $(s_+^2 - 1)^2 = r_a^2(s_+^2 + 1)$; writing $r_c^2 = s_c^2 - 1 > 0$, $r_c^4 - r_a^2 r_c^2 - 2 r_a^2 = 0$ has the unique positive root $r_c^2 = \frac{1}{2}(r_a^2 + \sqrt{r_a^4 + 8 r_a^2})$, giving $s_c := \sqrt{1 + r_c^2}$ and $p_c := 1/s_c$. Since $(s_+^2-1)^2 - r_a^2(s_+^2+1)$ is strictly positive for $s_+ > s_c$ and strictly negative for $1 < s_+ < s_c$, we have:
- **Region I** ($p \in [p_{\min}, p_c]$): $a_{\max}(p) = a_q(p) \le b$.
- **Region II** ($p \in [p_c, p_{\mathrm{core}}]$): $a_{\max}(p) = b \le a_q(p)$.

In both regions, substitute $a = a_{\max}(p)\sin^2(\frac{\pi}{2}y)$ for $y \in (0,1)$, writing $\sigma := \sin(\frac{\pi}{2}y)$ and $c := \cos(\frac{\pi}{2}y)$, so $da = 2 a_{\max}(p)\sigma\,d\sigma = \pi a_{\max}(p)\sigma c\,dy$ and $\sqrt{ab} = \sigma\sqrt{a_{\max}(p) b}$. Define the $p$-scaled quantities $u_p := p u = 1 + s_- p$, $D_p := p^2 D_0 = s_- u_p$, $A_p := p A_0 = s_- + p$, and $AB_p := p(A_0 + u) = (s_- + 1)(1 + p)$. Then:
- $\mathcal{J}(s_-, s_+) s_+^2 = \frac{(1 - s_- p)\bigl[s_- A_p^2 + u_p^2(s_- + 2p)\bigr]}{D_p^3}$.
- $\frac{L}{\sqrt{ab}} = \sqrt{\frac{2 p\, AB_p}{D_p}}$, and with $q := 1/s$, $\frac{dt}{d\theta} = s\sqrt{\frac{D_p}{2 p (A_p + u_p q)}}$ and
  $$G(s) = \frac{q\bigl[A_p(q+3) + u_p(q^2 + 3q + 4)\bigr]}{2(q+1)\sqrt{A_p + u_p q}\bigl[2\sqrt{AB_p} + (q+1)\sqrt{A_p + u_p q}\bigr]}.$$
  Equivalently, setting $s_{\mathrm{mid}} := 1 + \frac{a+b}{2}$, $e := \frac{b-a}{2 s_{\mathrm{mid}}}$, and $r_u := \frac{u_p}{A_p} = 1 - \frac{a(1-p)}{A_p}$ (so $AB_p = A_p(1+r_u)$ and $s/s_{\mathrm{mid}} = 1 - e(\cos^2\frac{\theta}{2} - \sin^2\frac{\theta}{2})$), we have $\frac{dt}{d\theta} = d_{\mathrm{ref}}\,\widehat{dt}$ with $d_{\mathrm{ref}} := s_{\mathrm{mid}}\sqrt{\frac{D_p}{2 p A_p}}$ and $\widehat{dt} := \frac{1 - e(\cos^2(\theta/2) - \sin^2(\theta/2))}{\sqrt{1 + r_u q}}$, so $t(\theta)/t(\pi) = \tau(\theta)/\tau(\pi)$ with $\tau(\theta) := \int_0^\theta \widehat{dt}\,d\theta'$, and $A_p$ cancels from $G(s)$.
- In Region I, $a_{\max}(p) b = \frac{2 r_a^2(1-p^2)}{B_p + \sqrt{B_p^2 + 4(1-p^2)C_p}}$, and since $(1-p^2)a_q^2 + B_p a_q = C_p$,
  $$p(s_- + p)r_a^2 - a(a+2)(1-p^2) = C_p - B_p a - (1-p^2)a^2 = (1 - \sigma^2)\bigl(C_p + (1-p^2)a_q a\bigr),$$
  so $\mathcal{Q} = c^2 \frac{C_p + (1-p^2)a_q a}{r_a^2 D_p}$ and $\sqrt{\mathcal{Q}} = c\sqrt{\frac{C_p + (1-p^2)a_q a}{r_a^2 D_p}}$, which is $C^\infty$ on all of $[p_{\min}, p_c] \times [0,1]$ (including $y = 0$, $y = 1$, and $(p_c, 1)$).
- In Region II, $\mathcal{Q} = \frac{p(s_- + p) - a(a+2)(1-p^2)r_a^{-2}}{D_p} \ge 0$, strictly positive everywhere on $[p_c, p_{\mathrm{core}}] \times [0,1] \setminus \{(p_c, 1)\}$.

The orbital weight is $W(p,y) := 2\pi F'(\mathcal{Q})\mathcal{J} s_+^2 \pi a_{\max} \sigma c = W_{\mathrm{base}}(p,y)\,\frac{\pi}{2}\sigma c$, where $W_{\mathrm{base}}(p,y) := 4\pi F'(\mathcal{Q})\mathcal{J} s_+^2 a_{\max} \ge 0$.

### 6.2. Exact per-box lower bound on $\mathcal{I}_{\gamma_0}$ (all $n_1 \in \mathbb{Z}$)

Fix a rectangle $B = [p_a, p_b] \times [y_a, y_b]$ in Region I or Region II, integers $n_{\mathrm{neg}} \ge 0$ and $n_{\mathrm{pos}} \ge -1$, and set $S_{\mathrm{in}} := \{-1 - n_{\mathrm{neg}}, \dots, n_{\mathrm{pos}}\}$. Write $x_k := -\omega_{-2-k, 2} = \frac{2\pi k + 2\delta}{T_r} > 0$ for $k \ge 0$, where $\delta := 2\pi - \Delta\psi = \pi - 2\sqrt{ab}\,\eta_\pi$. Suppose on $B$ we have certified bounds $\delta \ge \delta_{\min} > 0$, $T_r \le T_{\max}$, $a_L \le a_{L,\max}$, and $a_L T_r \le (a_L T_r)_{\max}$. Set $\Omega_{1,\min} := 2\pi / T_{\max}$, $X_0 := 2\pi n_{\mathrm{neg}} + 2\delta_{\min} \le x_{n_{\mathrm{neg}}} T_r$, and $x_{0,\min} := 2\delta_{\min}/T_{\max}$.

**Lemma 7 (Per-box Parseval reduction and $\gamma_0$-loss).**
1. *(Parseval mode.)* Define the constant $m_{\mathrm{rem}} \in \mathbb{R}$ on $B$ by:
   - if $(a_L T_r)_{\max} \le X_0$: $m_{\mathrm{rem}} := \left(1 - \frac{(a_L T_r)_{\max}}{X_0}\right)\frac{\omega_{\mathrm{lo}}^2}{\gamma_0^2 + \omega_{\mathrm{lo}}^2} \ge 0$, where $\omega_{\mathrm{lo}} := \Omega_{1,\min}$ if $n_{\mathrm{neg}} \ge 1$ and $\omega_{\mathrm{lo}} := X_0/T_{\max}$ if $n_{\mathrm{neg}} = 0$;
   - otherwise: $m_{\mathrm{rem}} := 1 - \frac{(a_L T_r)_{\max}}{X_0} < 0$.

   (In fact, any real constant bounded above by this $m_{\mathrm{rem}}$ also suffices, since $I_2 - \sum_{n_1 \in S_{\mathrm{in}}} C_{n_1,2}^2/T_r \ge 0$.)

   Define the smooth ($\gamma_0$-free, save for the constant $m_{\mathrm{rem}}$) integrand $H(p,y) := W(p,y)\,\mathcal{I}_{\mathrm{box}}(p,y)$, where
   $$\mathcal{I}_{\mathrm{box}} := \frac{1}{4}\left(I_2 - \frac{I_1^2}{T_r}\right) + \frac{3}{4}\left[m_{\mathrm{rem}} I_2 + \sum_{n_1 \in S_{\mathrm{in}}}\left(1 + \frac{a_L}{\omega_{n_1, 2}} - m_{\mathrm{rem}}\right)\frac{C_{n_1, 2}^2}{T_r}\right],$$
   with the $n_1 = -1$ term written without $0/0$ cancellation as $\left(\frac{1 - m_{\mathrm{rem}}}{T_r} + \frac{L/\sqrt{ab}}{2 r_a^2 \eta_\pi}\right) C_{-1, 2}^2$. Then for every $(p,y) \in B$ with $y \in (0, 1)$,
   $$\mathcal{I}_{\gamma_0} \ge \mathcal{I}_{\mathrm{box}} - \mathcal{L}_{-1} - \mathcal{L}_{\mathrm{rest}},$$
   where
   $$\mathcal{L}_{-1} := \frac{3}{4}\left(\frac{1}{T_r} + \frac{L/\sqrt{ab}}{2 r_a^2 \eta_\pi}\right) C_{-1, 2}^2\,\frac{\gamma_0^2}{\gamma_0^2 + \omega_p^2},$$
   $$\mathcal{L}_{\mathrm{rest}} := I_2\left[\frac{3}{4}\left(1 + \frac{a_{L,\max}}{\Omega_{1,\min}}\right)\frac{\gamma_0^2}{\gamma_0^2 + \Omega_{1,\min}^2} + \frac{3}{4}\frac{\gamma_0^2}{\gamma_0^2 + x_{0,\min}^2} + \frac{1}{4}\frac{\gamma_0^2}{\gamma_0^2 + \Omega_{1,\min}^2}\right].$$
   Moreover, if on $B$ we have $\tilde\omega_p := \frac{4\sqrt{a_{\max} b}\,\eta_\pi}{T_r} \ge \tilde\omega_{\min} > 0$ and $W_{\mathrm{base}} \cdot \frac{3}{4}\left(\frac{1}{T_r} + \frac{L/\sqrt{ab}}{2 r_a^2 \eta_\pi}\right) C_{-1, 2}^2 \le M_{-1}$, then with $\sigma_a = \sin(\frac{\pi}{2}y_a)$ and $\sigma_b = \sin(\frac{\pi}{2}y_b)$,
   $$\iint_B W(p,y)\,\mathcal{L}_{-1}(p,y)\,dy\,dp \le (p_b - p_a)\, M_{-1}\,\frac{\gamma_0^2}{2 \tilde\omega_{\min}^2}\ln\!\left(\frac{\gamma_0^2 + \tilde\omega_{\min}^2 \sigma_b^2}{\gamma_0^2 + \tilde\omega_{\min}^2 \sigma_a^2}\right).$$

2. *(Corner-box mode, $n_{\mathrm{neg}} = 0$.)* On any box $B$ (in particular near $(p_c, 1)$ in Region II), if $(a_L T_r)_{\max} \le X_0$ then $\mathcal{I}_{\gamma_0} \ge 0$; otherwise, letting $K_{\max} \in \mathbb{Z}$ satisfy $K_{\max} \ge \frac{(a_L T_r)_{\max}}{2\pi}$,
   $$\mathcal{I}_{\gamma_0} \ge -\frac{3}{4}\min\!\left( I_1^2 \sum_{k=0}^{K_{\max}} \max\!\left(0,\, \frac{a_{L,\max}}{2\pi k + 2\delta_{\min}} - \frac{1}{T_{\max}}\right),\ \left(\frac{(a_L T_r)_{\max}}{X_0} - 1\right) I_2 \right).$$

*Proof.*
(1) First verify that every $n_1 \notin S_{\mathrm{in}}$ satisfies $\frac{\omega_{n_1,2}(\omega_{n_1,2} + a_L)}{\gamma_0^2 + \omega_{n_1,2}^2} \ge m_{\mathrm{rem}}$. For $n_1 > n_{\mathrm{pos}}$, $\omega_{n_1, 2} \ge (n_{\mathrm{pos}} + 2)\Omega_1 \ge \Omega_1 \ge \Omega_{1,\min}$ and $a_L > 0$, so the ratio is at least $\frac{\Omega_{1,\min}^2}{\gamma_0^2 + \Omega_{1,\min}^2} \ge m_{\mathrm{rem}}$ in both cases (since $\omega_{\mathrm{lo}} \le \Omega_{1,\min}$ and $1 - (a_L T_r)_{\max}/X_0 \le 1$). For $n_1 < -1 - n_{\mathrm{neg}}$, write $n_1 = -2 - k$ with $k \ge n_{\mathrm{neg}}$; then $x_k T_r \ge X_0$, so $\frac{a_L}{x_k} = \frac{a_L T_r}{x_k T_r} \le \frac{(a_L T_r)_{\max}}{X_0}$. If $(a_L T_r)_{\max} \le X_0$, then $1 - \frac{a_L}{x_k} \ge 1 - \frac{(a_L T_r)_{\max}}{X_0} \ge 0$ and $x_k \ge X_0/T_{\max} \ge \omega_{\mathrm{lo}}$ (since $X_0 > 2\pi$ for $n_{\mathrm{neg}} \ge 1$), so $\frac{x_k^2}{\gamma_0^2 + x_k^2}(1 - \frac{a_L}{x_k}) \ge m_{\mathrm{rem}}$. If $(a_L T_r)_{\max} > X_0$ (so $m_{\mathrm{rem}} < 0$), then either $x_k \ge a_L$ (ratio $\ge 0 > m_{\mathrm{rem}}$) or $x_k < a_L$ (ratio $= \frac{x_k^2}{\gamma_0^2 + x_k^2}(1 - \frac{a_L}{x_k}) \ge 1 - \frac{a_L}{x_k} \ge m_{\mathrm{rem}}$). Multiplying by $\frac{C_{n_1, 2}^2}{T_r} \ge 0$, summing over $n_1 \notin S_{\mathrm{in}}$, and applying Parseval $\sum_{n_1 \notin S_{\mathrm{in}}} \frac{C_{n_1, 2}^2}{T_r} = I_2 - \sum_{n_1 \in S_{\mathrm{in}}} \frac{C_{n_1, 2}^2}{T_r}$ gives the $m_{\mathrm{rem}}$ contribution.

Next, for each $n_1 \in S_{\mathrm{in}}$, use $\frac{\omega(\omega + a_L)}{\gamma_0^2 + \omega^2} = \left(1 + \frac{a_L}{\omega}\right) - \left(1 + \frac{a_L}{\omega}\right)\frac{\gamma_0^2}{\gamma_0^2 + \omega^2}$:
- For $n_1 = -1$: $\frac{a_L}{\omega_p T_r} = \frac{2L/r_a^2}{4\sqrt{ab}\,\eta_\pi} = \frac{L/\sqrt{ab}}{2 r_a^2 \eta_\pi}$, giving the exact term and $-\mathcal{L}_{-1}$.
- For $0 \le n_1 \le n_{\mathrm{pos}}$: $\omega_{n_1, 2} \ge \Omega_1 \ge \Omega_{1,\min}$, so $(1 + \frac{a_L}{\omega_{n_1,2}})\frac{\gamma_0^2}{\gamma_0^2 + \omega_{n_1,2}^2} \le (1 + \frac{a_{L,\max}}{\Omega_{1,\min}})\frac{\gamma_0^2}{\gamma_0^2 + \Omega_{1,\min}^2}$, and $\sum_{n_1=0}^{n_{\mathrm{pos}}} \frac{C_{n_1,2}^2}{T_r} \le I_2$.
- For $n_1 = -2 - k$ ($0 \le k < n_{\mathrm{neg}}$): $1 + \frac{a_L}{\omega_{n_1,2}} = 1 - \frac{a_L}{x_k} \le 1$ and $x_k \ge x_0 \ge x_{0,\min}$, so $(1 - \frac{a_L}{x_k})\frac{\gamma_0^2}{\gamma_0^2 + x_k^2} \le \frac{\gamma_0^2}{\gamma_0^2 + x_{0,\min}^2}$ (note this holds even when $1 - a_L/x_k < 0$), and $\sum_{k=0}^{n_{\mathrm{neg}}-1} \frac{C_{-2-k, 2}^2}{T_r} \le I_2$.
- For $n_2 = 0$: $\sum_{n_1 \ne 0} \frac{C_{n_1,0}^2}{T_r} = I_2 - \frac{C_{0,0}^2}{T_r} = I_2 - \frac{I_1^2}{T_r} \le I_2$, and for $n_1 \ne 0$, $\frac{(n_1\Omega_1)^2}{\gamma_0^2 + (n_1\Omega_1)^2} \ge 1 - \frac{\gamma_0^2}{\gamma_0^2 + \Omega_{1,\min}^2}$.

For the integral of $W\mathcal{L}_{-1}$, note $\omega_p = \sigma \tilde\omega_p \ge \sigma \tilde\omega_{\min}$ and $W\,dy = W_{\mathrm{base}}\,\sigma\,d\sigma$, so $\int_{\sigma_a}^{\sigma_b} \frac{\gamma_0^2 \sigma}{\gamma_0^2 + \tilde\omega_{\min}^2 \sigma^2}\,d\sigma = \frac{\gamma_0^2}{2\tilde\omega_{\min}^2}\ln\frac{\gamma_0^2 + \tilde\omega_{\min}^2 \sigma_b^2}{\gamma_0^2 + \tilde\omega_{\min}^2 \sigma_a^2}$.

(2) Drop all $n_2 = 0$ and $n_1 \ge -1$ terms ($\ge 0$). For $k \ge 0$, $\frac{x_k^2 - a_L x_k}{\gamma_0^2 + x_k^2} \ge -\max(0, \frac{a_L}{x_k} - 1)$. Using $\frac{1}{T_r}(\frac{a_L}{x_k} - 1) = \frac{a_L}{x_k T_r} - \frac{1}{T_r} \le \frac{a_{L,\max}}{2\pi k + 2\delta_{\min}} - \frac{1}{T_{\max}}$, $C_{-2-k,2}^2 \le I_1^2$, and noting that $x_k < a_L$ implies $k < \frac{a_L T_r}{2\pi} \le K_{\max}$ gives the first bound; using $\max(0, \frac{a_L}{x_k} - 1) \le \frac{(a_L T_r)_{\max}}{X_0} - 1$ and $\sum_{k\ge 0} \frac{C_{-2-k,2}^2}{T_r} \le I_2$ gives the second. $\square$

### 6.3. Validated quadrature rules in `verify.py`

All computations in `verify.py` use exact rationals (`fmpq`) and rigorous real ball arithmetic (`arb` and truncated Taylor series `arb_series`) at precision `ctx.prec = 64`, with zero floating-point literals and zero uncertified approximations. Every `sqrt` and reciprocal checks strict positivity (respectively, exclusion of $0$) of the constant-term ball; the sole exception is the corner-box mode near $(p_c, 1)$ in Region II, where $\mathcal{Q} \ge 0$ is proved analytically and `Q.nonnegative_part()` is used on `arb` balls.

1. **Inner $\theta$-integration at quadrature points (6th-order Taylor with Lagrange remainder).** Given a strictly increasing partition $0 = \theta_0 < \theta_1 < \dots < \theta_N = \pi$ (with exact dyadic interior points and $\theta_N$ enclosing $\pi$), on each panel $[\theta_j, \theta_{j+1}]$ let $\theta_m = \frac{\theta_j + \theta_{j+1}}{2}$ and $h = \frac{\theta_{j+1} - \theta_j}{2}$. For any $f \in C^6([\theta_j, \theta_{j+1}])$, Taylor's theorem gives $f(\theta_m + h\tau) = \sum_{k=0}^5 c_k \tau^k + R_6(\tau)\tau^6$ for $\tau \in [-1,1]$, where $c_k = \frac{h^k}{k!} f^{(k)}(\theta_m)$ and $R_6(\tau) \in r_6$, an enclosure of $\frac{h^6}{6!} f^{(6)}([\theta_j, \theta_{j+1}])$ computed via `arb_series([iv(ta, tb), h], 7)[6]`. Since $\tau^6 \ge 0$ everywhere,
   $$\int_{\theta_j}^{\theta_{j+1}} f(\theta)\,d\theta \in h\left(2 c_0 + \frac{2}{3} c_2 + \frac{2}{5} c_4 + \frac{2}{7} r_6\right), \qquad \int_{\theta_j}^{\theta_m} f(\theta)\,d\theta \in h\left(c_0 - \frac{c_1}{2} + \frac{c_2}{3} - \frac{c_3}{4} + \frac{c_4}{5} - \frac{c_5}{6} + \frac{r_6}{7}\right).$$
   Applying this sequentially to $\frac{dt}{d\theta}$ and $G$ yields enclosures of $t(\theta_m)$, $t(\theta_{j+1})$, $t([\theta_j, \theta_{j+1}]) \subset t(\theta_j) + [0, 2h]\,\frac{dt}{d\theta}([\theta_j, \theta_{j+1}])$, and their truncated Taylor series of order $5$ at $\theta_m$ and order $7$ over $[\theta_j, \theta_{j+1}]$ (via $\frac{h^{k+1}}{(k+1)!} t^{(k+1)} = \frac{h}{k+1}\frac{h^k}{k!}(dt/d\theta)^{(k)}$), and likewise for $\eta$. Substituting into the integrands of $I_1, I_2, C_{n_1, 2}$ (using the exact identity $\cos(\alpha + \beta_0 \mp m\,\delta\varphi) = u_0\cos(m\,\delta\varphi) \pm v_0\sin(m\,\delta\varphi)$ with $u_0 = \cos\alpha\cos\beta_0 - \sin\alpha\sin\beta_0$, $v_0 = \cos\alpha\sin\beta_0 + \sin\alpha\cos\beta_0$, $m = |n_1 + 1|$, $\beta_0 = 2\sqrt{ab}\,\eta - \omega_p t$, $\delta\varphi = \Omega_1 t$) yields rigorous enclosures of $H(p_i, y_j)$.

2. **Outer $(p, y)$-integration (2- and 3-point Gauss–Legendre with Hermite remainder).** For $n \in \{2, 3\}$ and any $f \in C^{2n}([a_0, b_0])$ of length $H_0 = b_0 - a_0$, the $n$-point Gauss–Legendre rule (for $n = 2$: nodes $\pm 1/\sqrt{3}$, weights $1, 1$ on $[-1,1]$; for $n = 3$: nodes $-\sqrt{3/5}, 0, \sqrt{3/5}$, weights $5/9, 8/9, 5/9$ on $[-1,1]$) satisfies the classical Hermite-interpolation error formula
   $$\left|\int_{a_0}^{b_0} f(x)\,dx - \sum_{i=1}^n w_i f(x_i)\right| \le \frac{H_0}{F_n}\sup_{x \in [a_0, b_0]} \left|\frac{H_0^{2n}}{(2n)!} f^{(2n)}(x)\right|, \qquad F_n := \frac{(2n+1)((2n)!)^2}{(n!)^4},$$
   so $F_2 = 180$ and $F_3 = 2800$. (Indeed, letting $P$ be the degree-$(2n-1)$ Hermite interpolant matching $f$ and $f'$ at the $n$ nodes $x_i$, the rule integrates $P$ exactly and $f(x) - P(x) = \frac{f^{(2n)}(\xi_x)}{(2n)!}\prod_{i=1}^n (x - x_i)^2$; on $[-1,1]$, $\int_{-1}^1 (t^2 - \frac{1}{3})^2\,dt = \frac{8}{45} = \frac{2^5}{180}$ and $\int_{-1}^1 t^2(t^2 - \frac{3}{5})^2\,dt = \frac{8}{175} = \frac{2^7}{2800}$.) Applying this first in $y$ on $[y_a, y_b]$ (for each $p \in [p_a, p_b]$) and then in $p$ on $[p_a, p_b]$ (at each node $y_j$) gives
   $$\left|\iint_B H(p,y)\,dy\,dp - \sum_{j=1}^n \sum_{i=1}^n w_j^{(y)} w_i^{(p)} H(p_i, y_j)\right| \le \frac{H_p H_y}{F_n}\sup_{B}\left|\frac{H_y^{2n}}{(2n)!}\partial_y^{2n} H\right| + \sum_{j=1}^n w_j^{(y)} \frac{H_p}{F_n}\sup_{p \in [p_a, p_b]}\left|\frac{H_p^{2n}}{(2n)!}\partial_p^{2n} H(p, y_j)\right|.$$
   On each box $B$, the scaled Taylor coefficients $\frac{H_y^{2n}}{(2n)!}\partial_y^{2n} H$ and $\frac{H_p^{2n}}{(2n)!}\partial_p^{2n} H$ are enclosed by passing `arb_series([ybox, H_y], 2n+1)` (respectively `arb_series([pbox, H_p], 2n+1)`) through a fixed (independent of $p, y$) 0th-order interval Riemann sum over $[\theta_0, \theta_1], \dots, [\theta_{M-1}, \theta_M]$ (differentiation under the integral sign is justified because the integrand is $C^\infty$ on the compact set $B \times [0,\pi]$). Whenever a single-box enclosure of a derivative supremum exceeds a preset tolerance, `verify.py` recursively bisects the box along an exact dyadic midpoint (alternating $y$ and $p$ up to depth $4$ for $\partial_y^{2n} H$, and bisecting $p$ up to depth $3$ for $\partial_p^{2n} H$) and takes the maximum of the two sub-box upper bounds, using $\sup_{E_1 \cup E_2} |f| = \max(\sup_{E_1}|f|, \sup_{E_2}|f|)$.

3. **Partition completeness.** In `verify.py`, $(0, 1)$ is partitioned into $(0, p_{\min})$ (outer tail, Lemma 6(3)), $[p_{\min}, p_c]$ (Region I bands), $[p_c, p_{\mathrm{core}}]$ (Region II bands), and $(p_{\mathrm{core}}, 1)$ (core, Lemma 6(2)). Adjacent bands and sub-intervals share exact endpoints (exact rationals, exact dyadic interior points, and the single `arb` ball enclosing $p_c$ at the Region I/II boundary, where the Region I integrand remains smooth on a neighborhood of $p_c$ and the Region II corner uses $\mathcal{Q} \ge 0$ valid for all true $p \ge p_c$). Each $y$-interval $[0,1]$ is partitioned into $[k/n_y, (k+1)/n_y]$ for $k = 0, \dots, n_y - 1$.

---

## 7. Certified Numerical Results and Conclusion

Running `python -I -B verify.py` (with `python-flint` 0.9.0 at `ctx.prec = 64`; full verbatim output in `check_output.txt`) certifies the exact trial-potential norm
$$G := \|\Phi_0\|_{\mathcal{H}}^2 = \frac{3116777377}{160398576000} \in [0.019431452913896 \pm 1.94 \times 10^{-16}]$$
(independently enclosed by 64-panel 4th-order Taylor quadrature as `[0.0194315 +/- 8.50e-8]`), and produces the following certified enclosures for $S_{\min} = 11/10$ ($p_{\mathrm{core}} = 10/11$) and $S_{\max} = 150$ ($p_{\min} = 1/150$). Here `q/G` encloses $\sum_B Q_B / G$ (the Gauss–Legendre quadrature sum of $H$ over all non-corner boxes), `qerr/G` upper-bounds the total Gauss–Legendre remainder divided by $G$, `tail/G` upper-bounds the sum of the outer-tail negative bound (Lemma 6(3)) and the Region II corner-box negative bound (Lemma 7(2), applied on the $4 \times 4$-subdivided boxes of `R2B0` with $y \in [3/4, 1]$) divided by $G$, and `loss/G` upper-bounds the total $\gamma_0$-loss (Lemma 7(1)) divided by $G$. Note that `verify.py` prints `arb.str(...)` display balls enclosing the exact internal `arb` values; in particular, `ratio_lb` is computed as `((tot_q.lower() - tot_qerr - tot_tail - tot_loss).lower() / G).lower()` and strictly checked against `1` via `require(ratio_lb.is_finite() and ratio_lb > 1)`.

| Quantity | $r_a = 103/100$, $\gamma_0 = 1/100000$ | $r_a = 1$, $\gamma_0 = 1/10000$ |
|---|---|---|
| Core $x_0$ lower bound | `[1.35335 +/- 1.45e-6]` | `[1.35335 +/- 1.45e-6]` |
| Core $a_L$ upper bound | `[0.399045 +/- 2.38e-7]` | `[0.423347 +/- 9.23e-8]` |
| Outer tail ($s_+ > 150$) `neg/G` | `[8.6612958e-5 +/- 4.28e-13]` | `[8.9429429e-5 +/- 1.50e-13]` |
| $\mu(1/6)$ upper bound (Lemma 3) | `[0.9365637168 +/- 2.48e-11]` | `[0.9339809209 +/- 4.70e-11]` |
| `TOTAL q/G` | `[1.005 +/- 2.64e-4]` | `[1.052 +/- 6.82e-4]` |
| `TOTAL qerr/G` | `[0.00064726758 +/- 4.14e-12]` | `[0.00063490597 +/- 3.72e-12]` |
| `TOTAL tail/G` | `[0.00025618538 +/- 1.92e-13]` | `[0.00025880188 +/- 3.52e-12]` |
| `TOTAL loss/G` | `[0.00068220133 +/- 4.51e-12]` | `[0.017060296 +/- 3.58e-11]` |
| Certified lower bound on $\langle \Phi_0, M_2(\gamma_0)\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2$ | `[1.003264534 +/- 3.00e-10]` | `[1.034296977 +/- 2.54e-10]` |

The per-band breakdown for $r_a = 103/100$ (with $p_c \approx 0.5697$, $p_{c,1}$ the exact dyadic lower endpoint of $p_c + 1/50$):

| Band | $p$-interval | $(n_{\mathrm{sub}}, n_y, n_{\mathrm{neg}}, n_{\mathrm{pos}}, n_{\mathrm{GL}})$ | `q/G` | `qerr/G` | `tail/G` | `loss/G` |
|---|---|---|---|---|---|---|
| `R1B0` | $[1/150, 1/50]$ | $(12, 4, 8, 7, 2)$ | `[0.001 +/- 5.57e-4]` | `[0.00012166 +/- 2.07e-9]` | `0` | `[0.00060385 +/- 2.94e-9]` |
| `R1B1` | $[1/50, 1/20]$ | $(10, 6, 8, 7, 3)$ | `[0.0133 +/- 9.35e-5]` | `[3.7610e-5 +/- 4.70e-10]` | `0` | `[6.9137e-5 +/- 1.84e-10]` |
| `R1B2` | $[1/20, 1/10]$ | $(10, 6, 8, 7, 3)$ | `[0.0557 +/- 4.67e-5]` | `[3.0967e-5 +/- 1.58e-10]` | `0` | `[7.3127e-6 +/- 4.23e-11]` |
| `R1B3` | $[1/10, 1/5]$ | $(12, 8, 6, 5, 3)$ | `[0.1983 +/- 2.95e-5]` | `[4.0740e-5 +/- 4.42e-10]` | `0` | `[1.5255e-6 +/- 4.86e-11]` |
| `R1B4` | $[1/5, 8/25]$ | $(8, 10, 5, 4, 3)$ | `[0.2878 +/- 6.08e-5]` | `[8.7581e-5 +/- 1.83e-10]` | `0` | `[2.9019e-7 +/- 2.98e-12]` |
| `R1B5` | $[8/25, 9/20]$ | $(8, 12, 3, 3, 3)$ | `[0.25649 +/- 6.19e-6]` | `[8.5076e-5 +/- 9.49e-11]` | `0` | `[6.4778e-8 +/- 4.30e-14]` |
| `R1B6` | $[9/20, p_c]$ | $(8, 12, 3, 3, 3)$ | `[0.133523 +/- 7.50e-7]` | `[9.8846e-5 +/- 3.13e-10]` | `0` | `[1.5901e-8 +/- 7.99e-14]` |
| `R2B0` | $[p_c, p_{c,1}]$ | $(2, 12, 3, 3, 3)$ | `[0.0127647 +/- 3.97e-8]` | `[1.9737e-5 +/- 1.99e-10]` | `[0.00016957 +/- 2.43e-9]` | `[1.0646e-9 +/- 3.03e-14]` |
| `R2B1` | $[p_{c,1}, 10/11]$ | $(10, 12, 3, 3, 3)$ | `[0.0457487 +/- 3.81e-8]` | `[0.00012505 +/- 3.31e-9]` | `0` | `[7.3936e-9 +/- 4.40e-14]` |

The per-band breakdown for $r_a = 1$ (with $p_c = 1/\sqrt{3} \approx 0.5774$ and the same band parameters):

| Band | $p$-interval | `q/G` | `qerr/G` | `tail/G` | `loss/G` |
|---|---|---|---|---|---|
| `R1B0` | $[1/150, 1/50]$ | `[0.002 +/- 5.44e-4]` | `[0.00012363 +/- 2.50e-9]` | `0` | `[0.012573 +/- 4.73e-7]` |
| `R1B1` | $[1/50, 1/20]$ | `[0.0141 +/- 8.91e-5]` | `[3.7184e-5 +/- 8.85e-11]` | `0` | `[0.0038153 +/- 6.34e-9]` |
| `R1B2` | $[1/20, 1/10]$ | `[0.0589 +/- 5.82e-5]` | `[2.9582e-5 +/- 4.46e-10]` | `0` | `[0.00052128 +/- 2.38e-10]` |
| `R1B3` | $[1/10, 1/5]$ | `[0.2095 +/- 3.96e-5]` | `[3.8797e-5 +/- 4.33e-10]` | `0` | `[0.00011935 +/- 6.05e-10]` |
| `R1B4` | $[1/5, 8/25]$ | `[0.3029 +/- 3.78e-5]` | `[8.1587e-5 +/- 4.74e-10]` | `0` | `[2.3666e-5 +/- 4.98e-10]` |
| `R1B5` | $[8/25, 9/20]$ | `[0.26823 +/- 7.91e-6]` | `[7.7327e-5 +/- 2.49e-11]` | `0` | `[5.2972e-6 +/- 1.45e-11]` |
| `R1B6` | $[9/20, p_c]$ | `[0.143570 +/- 3.64e-7]` | `[0.00010542 +/- 4.32e-9]` | `0` | `[1.3650e-6 +/- 3.45e-11]` |
| `R2B0` | $[p_c, p_{c,1}]$ | `[0.01218141 +/- 8.94e-9]` | `[2.3206e-5 +/- 3.16e-10]` | `[0.00016937 +/- 2.46e-9]` | `[7.6870e-8 +/- 4.88e-13]` |
| `R2B1` | $[p_{c,1}, 10/11]$ | `[0.0414644 +/- 5.22e-8]` | `[0.00011817 +/- 2.93e-9]` | `0` | `[4.9466e-7 +/- 3.94e-12]` |

Combining Lemmas 4, 5, 6, and 7 with these certified enclosures gives:
- At $r_a = 103/100$: $\langle \Phi_0, M_2(10^{-5})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 > 1.00326 > 1$ and $\mu(1/6) < 0.93657 < 1$.
- At $r_a = 1$: $\langle \Phi_0, M_2(10^{-4})\Phi_0\rangle_{\mathcal{H}} / \|\Phi_0\|_{\mathcal{H}}^2 > 1.03429 > 1$ and $\mu(1/6) < 0.93399 < 1$.

Applying Proposition 1 yields a real eigenvalue $\lambda = \gamma_* \in (10^{-5}, 1/6)$ at $r_a = 103/100$ and a real eigenvalue $\lambda = \gamma_* \in (10^{-4}, 1/6)$ at $r_a = 1$, completing the proof of Theorem 1. $\square$

---

## 8. References

1. M. S. Petersen, M. Roule, J.-B. Fouvry, C. Pichon, and K. Tep, *Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl*, arXiv:2311.10630v1 (2023), https://arxiv.org/abs/2311.10630 (DOI: 10.48550/arXiv.2311.10630).
2. G. Rein, *Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas -- A review*, Class. Quantum Gravity **40**, 193001 (2023), https://arxiv.org/abs/2305.02098 (DOI: 10.1088/1361-6382/acf436).
3. Physics Commons, problem PC-90440 (proposal issue #3499), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90440 and https://github.com/OpenRSI-Foundation/physics-commons/issues/3499.
