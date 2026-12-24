# Four-Dimensional Gravitational Positivity Beyond Leading Soft Logarithms

## 1. Setup, Conventions, and Main Results

### 1.1 Physical Setup and Conventions

Consider $2 \to 2$ elastic scattering $\phi(p_1)\phi(p_2) \to \phi(p_3)\phi(p_4)$ of identical massless shift-symmetric real scalars minimally coupled to Einstein gravity in unbounded $3+1$-dimensional Minkowski spacetime, with Mandelstam invariants
$$s = -(p_1 + p_2)^2, \qquad t = -(p_1 + p_3)^2, \qquad u = -(p_1 + p_4)^2, \qquad s + t + u = 0$$
(mostly-plus metric signature), physical $s$-channel scattering angle $\cos\theta = 1 + 2t/s = 1 - 2y$ with $y = -t/s \in (0, 1)$, Newton's constant $G = (8\pi M_{\mathrm{Pl}}^2)^{-1}$, heavy-state mass threshold $M > 0$, and fixed experimental energy resolution $\varepsilon \in (0, M)$ for unresolved soft gravitons. We work in the dimensionless scaling variables
$$g \equiv G M^2 > 0, \qquad L \equiv \log\frac{M}{\varepsilon} > 0, \qquad \lambda \equiv G_\varepsilon \equiv G M^2 \log\frac{M}{\varepsilon} = g L,$$
studying the **next-to-leading-logarithmic (NLL) regime**: $g \to 0^+$ at fixed $\lambda \in [0, \lambda_0)$, where $\lambda_0 \in (0.9632, 0.9633)$ ($\lambda_0 \approx 0.96322383$) is the first positive zero of $E_\lambda(0) = 1 - \frac{2}{\pi}\mathrm{Si}(2\lambda)$.

To avoid notational collision between the physical energy resolution $\varepsilon$ and dimensional regularization, we denote the dimensional IR regulator by
$$\delta \equiv \frac{D - 4}{2} > 0, \qquad \epsilon_{\mathrm{UV}} \equiv -\delta,$$
and use the standard $\overline{\mathrm{MS}}$ and Weinberg-stripped scale definitions
$$\mu_{\overline{\mathrm{MS}}}^2 \equiv 4\pi e^{-\gamma_E}\mu_{\mathrm{bare}}^2, \qquad \hat{\mathcal{E}}^2 \equiv 4\pi e^{-\gamma_E}\mathcal{E}^2, \qquad L_r \equiv \log\frac{-r}{\mu_{\overline{\mathrm{MS}}}^2} \; (r \in \{s,t,u\}), \qquad L_{\hat{\mathcal{E}}} \equiv \log\frac{\hat{\mathcal{E}}^2}{\mu_{\overline{\mathrm{MS}}}^2}.$$
The low-energy tree-level amplitude is parameterized in the problem's conventions as
$$\mathcal{M}^{\mathrm{tree}}(s,t,u) = 8\pi G\left(\frac{tu}{s} + \frac{su}{t} + \frac{st}{u}\right) + c_2 (s^2 + t^2 + u^2) + c_3\, s t u + \mathcal{O}\!\left(\frac{s^4}{M^8}\right),$$
where $c_2(\mu_{\overline{\mathrm{MS}}})$ and $c_3(\mu_{\overline{\mathrm{MS}}})$ are the $\overline{\mathrm{MS}}$-renormalized local Wilson coefficients at matching scale $\mu_{\overline{\mathrm{MS}}}$ (default $\mu_{\overline{\mathrm{MS}}} = M$) after separating the known massless nonanalytic one-loop terms.

**Normalization dictionary across primary references:**
- Relative to Chang and Parra-Martinez (JHEP 08 (2025) 175, Eq. (4.9)), $c_2 = g_2$ and $c_3 = g_3$. (Note that Eq. (5.1) of that paper contains a typographical sign flip on $g_3$ relative to its Eq. (4.9); Eq. (4.9) is consistent with positive heavy-scalar exchange $\mathcal{M}_{\mathrm{scalar}} = \sum_{r\in\{s,t,u\}} \frac{1}{M^2 - r} = \frac{3}{M^2} + \frac{s^2+t^2+u^2}{M^6} + \frac{3 stu}{M^8} + \cdots$, which has $c_2 M^4 = 1$, $c_3 M^6 = 3$ and saturates $c_3 M^2 \le 3 c_2$.)
- Relative to Bellazzini, Berman, Isabella, Riva, Romano, and Sciotti (arXiv:2512.13780v3; JHEP 07 (2026) 235, Eq. (7.1)), $\hat{c}_{2,0} = 2 c_2$ and $\hat{c}_{3,1} = c_3$, so that $\mathcal{M}_{\mathrm{local}} = \frac{1}{2}\hat{c}_{2,0}(s^2+t^2+u^2) + \hat{c}_{3,1} stu = c_2(s^2+t^2+u^2) + c_3 stu$.

Following Bellazzini et al. (arXiv:2512.13780v3, Sec. 2 and Sec. 7), we define the crossing-symmetric, analytic, IR-finite Weinberg-stripped amplitude at stripping scale $\hat{\mathcal{E}} = \kappa \varepsilon$ ($\kappa > 0$) by
$$\mathcal{M}_{\hat{\mathcal{E}}}(s,t,u) \equiv \lim_{\delta \to 0^+} W_{\mathrm{GR}}^{-1}(s,t,u; \hat{\mathcal{E}}, \delta)\,\mathcal{M}_{\delta}(s,t,u),$$
$$W_{\mathrm{GR}}(s,t,u; \hat{\mathcal{E}}, \delta) \equiv \exp\!\left[-\frac{G}{\pi\delta}\left(\frac{\hat{\mathcal{E}}^2}{\mu_{\overline{\mathrm{MS}}}^2}\right)^{\delta}\bigl(s L_s + t L_t + u L_u\bigr)\right].$$
On the $s$-channel physical cut ($s > 0$, $t = -s y$, $u = -s(1-y)$ with $y \in (0, 1)$, $s \to s + i0^+$), $L_s = \log(s/\mu_{\overline{\mathrm{MS}}}^2) - i\pi$, $L_t = \log(sy/\mu_{\overline{\mathrm{MS}}}^2)$, $L_u = \log(s(1-y)/\mu_{\overline{\mathrm{MS}}}^2)$, so $s L_s + t L_t + u L_u = s(H_1(y) - i\pi)$ independently of $\mu_{\overline{\mathrm{MS}}}$ (because $s + t + u = 0$), and expanding $W_{\mathrm{GR}}$ gives the exact stripping exponent
$$\log W_{\mathrm{GR}}(s,t,u; \hat{\mathcal{E}}, \delta) = \frac{G s}{\pi}\left[-\left(\frac{1}{\delta} + \log\frac{\hat{\mathcal{E}}^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) H_1(y) + i\pi\left(\frac{1}{\delta} + \log\frac{\hat{\mathcal{E}}^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) + \mathcal{O}(\delta)\right],$$
where the symmetric entropy function is
$$H_1(y) \equiv -y \log y - (1-y)\log(1-y) > 0, \qquad y \in (0,1).$$
For comparison, the unitary, IR-finite dressed amplitude $\mathcal{M}_{\mathrm{dr}}^\varepsilon(s,t)$ defined by factoring out the virtual Weinberg soft-graviton exponential $e^{K_{\mathrm{soft}}}$ with hard energy cutoff $|k^0| < \varepsilon$ in the $s$-channel center-of-mass (CoM) frame ($\mathcal{M}_\delta = e^{K_{\mathrm{soft}}}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon$) has exponent
$$K_{\mathrm{soft}}(s, y; \varepsilon, \delta) = \frac{G s}{\pi}\left[-\left(\frac{1}{\delta} + \log\frac{\varepsilon^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) H_1(y) + F(y) + i\pi\left(\frac{1}{\delta} + \log\frac{\varepsilon^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) + \mathcal{O}(\delta)\right],$$
where $F(y)$ is the finite angular soft-factor function derived in Section 2.1. Hence $\mathcal{M}_{\kappa\varepsilon}/\mathcal{M}_{\mathrm{dr}}^\varepsilon = \exp(\Delta K(s, y; \kappa))$ with $\Delta K \equiv \lim_{\delta\to 0^+}(K_{\mathrm{soft}} - \log W_{\mathrm{GR}})$.

### 1.2 Separation of Unconditional Theorems and Conditional Physical Bounds

To keep every hypothesis transparent and avoid overclaiming, we strictly separate:
- **Unconditional mathematical theorems (Theorems 1–4):** exact algebraic, analytic, and interval-certified statements about the soft-graviton mismatch $\Delta K(s, y; \kappa)$, the one-loop amplitudes and 4D CoM unitarity cuts, the fixed-$q^2$ arcs and all-$\lambda$ resummation function $E_\lambda(q)$, the three-way Weber eikonal cancellation, and the all-spin positive kernel inequalities for explicit exact-rational smearing functionals (including the $O(g)$ kernel perturbation $e^{A_g(x,u)}$ and explicit obstruction witnesses). Every step of Theorems 1–4 is verified symbolically or in certified ball arithmetic by `verify.py`.
- **Conditional physical EFT bounds (Theorem 5 and Corollaries 5.1–5.3):** the physical bounds on $c_2$ and $c_3$ at order $O(G M^2)$ (at fixed $\lambda = G M^2 \log(M/\varepsilon)$) obtained by combining Theorems 1–4 with five explicitly stated S-matrix assumptions **H1–H5** below.

**Explicit Physical Hypotheses (H1–H5):**
- **H1 (Analyticity and crossing of $\mathcal{M}_{\hat{\mathcal{E}}}$ on fixed-$q^2$ curves):** For $\hat{\mathcal{E}} = \varepsilon$ and every $q \in (0, M/\sqrt{3}]$, the Weinberg-stripped amplitude $\mathcal{M}_\varepsilon(s,t,u)$ restricted to the $s$-$t$-$u$ crossing-symmetric cubic curve $r^3 - (w/q^2) r - w = 0$ (parameterized by $w = s t u$, with $q^2 = -s t u / (s t + t u + u s)$) is holomorphic in the $w$-plane minus the physical branch cut $w \in [0, \infty)$ (corresponding to $s \in [0, \infty)$ on the principal sheet), with continuous boundary values from above and below the cut for $s > 0$.
- **H2 (Averaged twice-subtracted Regge boundedness at fixed $q^2$):** After smearing against $\psi(q)\,dq$ supported on $q \in [0, M/\sqrt{3}]$ with $\psi(q) = O(q)$ as $q \to 0$, the contour at infinity on $|w| \to \infty$ vanishes in the $n=0$ crossing-symmetric dispersion relation: $\lim_{R\to\infty} \oint_{|w|=R} \frac{dw}{2\pi i w}\frac{q^2}{w} \mathcal{M}_\varepsilon(w; q^2) = 0$ after smearing. No specific UV Regge trajectory or Pomeron ansatz is assumed.
- **H3 (Unitarity of the dressed CoM S-matrix and soft factorization on $M^2 \le s \le S_*$):** On the intermediate-to-high-energy window $M^2 \le s \le S_* \equiv M^2 e^{\eta/\sqrt{g}}$, the $s$-channel CoM dressed amplitude $\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y)$ satisfies partial-wave unitarity $\mathrm{Im}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y) = \sum_{\ell \in 2\mathbb{Z}_{\ge 0}} (2\ell+1) \rho_\ell^{\mathrm{dr}}(s) P_\ell(1-2y)$ with $\rho_\ell^{\mathrm{dr}}(s) \ge 0$, and the ratio $\mathcal{M}_\varepsilon(s, y)/\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y) = \exp(\Delta K(s, y; 1) + \mathcal{R}_{\mathrm{soft}}(s, y))$ holds with controlled subleading soft error $|\mathcal{R}_{\mathrm{soft}}(s, y)| \le C_{\mathrm{soft}} (G s)^2 + C_{\mathrm{soft}}' (\varepsilon/\sqrt{s})$ on $s \in [M^2, S_*]$ (for the fixed-$\lambda$, $g \to 0^+$ scaling limit where $\varepsilon/\sqrt{s} = e^{-\lambda/g} (M/\sqrt{s})$ is nonperturbatively small and $G s \ll 1$ for $s \ll M_{\mathrm{Pl}}^2$, while for $s \gtrsim M_{\mathrm{Pl}}^2$ up to $S_*$ the stripped ratio stays within the exponential envelope controlled by Theorem 4).
- **H4 (Trans-Planckian tail bound above $S_* = M^2 e^{\eta/\sqrt{g}}$):** Because $S_* = M^2 e^{\eta/\sqrt{g}}$ grows faster than any inverse power of $g = G M^2$, any power-law-bounded UV spectral density $\int_0^{M/\sqrt{3}} dq\,|\psi(q)|\,|\mathrm{Im}\,\mathcal{M}_\varepsilon(s, q)| \le C_{\mathrm{UV}} M^2 (s/M^2)^{2 - \alpha_{\mathrm{UV}}}$ ($\alpha_{\mathrm{UV}} > 0$)—or even a Froissart/black-hole-bounded density growing as $O(s^2 \log^k s)$ provided the subtracted integral converges—contributes at most $O(M^2 (S_*/M^2)^{-\alpha_{\mathrm{UV}}}) = O(M^2 e^{-\alpha_{\mathrm{UV}}\eta/\sqrt{g}})$ above $S_*$, which is nonperturbatively smaller than every power of $g$.
- **H5 (Controlled low-energy EFT and eikonal matching on $s < M^2$):** For $s \in (0, M^2)$, $\mathcal{M}_\varepsilon$ is accurately represented by (i) the one-loop gravitational EFT expansion ($8\pi G$, $c_2$, $c_3$, plus higher-loop/higher-derivative remainders $\Delta_{\mathrm{higher}} = O(g^2, g c_2^2 M^6, \dots)$) on the momentum-transfer window $q \in [q_*, M/\sqrt{3}]$ with $q_* = \varepsilon g^{-4}$, combined with (ii) the exact $\varepsilon$-RG resummed factor $e^{-(2\lambda/\pi M^2)\Sigma}$ across the scale hierarchy $\varepsilon \ll q_* \ll M$, and (iii) the 1PM eikonal representation in the deep-IR impact-parameter window $q \in (0, q_*]$ (controlled up to $O(g/\log^2(1/g))$ by the 2PM correction $\chi_2 \sim G^2 s^{3/2}/b \ll 1$ at $b \gtrsim 1/q_*$).

### 1.3 Summary of Main Results

1. **Exact $O(G M^2)$ Obstructions (Theorem 1):** At first subleading order in $g = G M^2$ at fixed $\lambda$, the finite angular mismatch between the crossing-symmetric stripped amplitude $\mathcal{M}_{\kappa\varepsilon}$ and the unitary dressed amplitude $\mathcal{M}_{\mathrm{dr}}^\varepsilon$ ($\mathcal{M}_{\kappa\varepsilon}/\mathcal{M}_{\mathrm{dr}}^\varepsilon = e^{\Delta K}$) is
   $$\Delta K(s, y; \kappa) = \frac{G s}{\pi}\bigl[F(y) + (2\log\kappa) H_1(y)\bigr] - 2 i G s \log\kappa + \mathcal{O}\bigl((G s)^2\bigr),$$
   identical in both dimensional and massive-graviton regularization. This yields four sharp obstructions:
   - **(O1) Unique stripping scale $\kappa = 1$ ($\hat{\mathcal{E}} = \varepsilon$):** Any $\kappa \ne 1$ introduces an $O(G s)$ Coulomb-phase shift $-2i G s \log\kappa$ that mixes the indefinite-sign $\mathrm{Re}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon$ into $\mathrm{Im}\,\mathcal{M}_{\kappa\varepsilon}$, destroying dispersive positivity at $O(G M^2)$.
   - **(O2) Failure of partial-wave positivity of $\mathrm{Im}\,\mathcal{M}_\varepsilon$:** Even at $\kappa = 1$, $F(y)$ changes sign on $(0, 1/2]$ ($F(0.035603) > +0.0732$, unique zero $y_* \in (0.15658, 0.15659)$, $F(1/2) = \frac{\pi^2}{12} - 2\log^2 2 \approx -0.138439$), is analytically unremovable by any crossing-symmetric meromorphic stripping factor, and has strictly negative Legendre projections $f_4 = -0.004335402\ldots < 0$, $f_6 = -0.001802031\ldots < 0$. Consequently, a pure $S$-wave unitary UV spectrum produces $\rho_4^{\mathrm{str}} = \frac{G s}{\pi} f_4 \rho_0^{\mathrm{dr}} + O((Gs)^2) < 0$.
   - **(O3) Boundary-functional instability at sharp slope $c_3 M^2 = 3 c_2$ ($I_2 = -2$):** Since the tree-level $S$-wave kernel $P_0(x) = 2(1-x)$ vanishes at $x = M^2/s = 1$, the $O(g)$ shifted kernel satisfies $\widetilde{P}_0(1; g) = \frac{g}{\pi}\gamma_F(1) + O(g^2)$. Tree-feasible functionals with $\gamma_F(1) < 0$ (explicit witness `F2_bad`: $I_2 = -2$, $C_\psi = 6000$, $\gamma_F(1) = -0.514146 < -1/2$, fully tree-certified for all even $\ell \ge 0$) lose positivity at $O(g)$.
   - **(O4) Trans-Planckian kernel failure ($s > S_*$):** As $x = M^2/s \to 0^+$, $A_g(x, u) = \frac{g}{\pi x} F(y) \sim \frac{g}{6\pi} u^2 \log^2(3/(x u^2)) \to +\infty$, exponentially amplifying negative tails of $g(u)$ and driving $\widetilde{P}_0(x; g) < 0$ for sufficiently large $s$ (explicit witness for `F1_h60`: $\widetilde{P}_0(e^{-400000}; 10^{-9}) < -47 < 0$). Positivity of the perturbed kernel therefore holds on a super-polynomial window $s \le S_* = M^2 e^{\eta/\sqrt{g}}$, not uniformly to $s = \infty$.

2. **Exact One-Loop Arcs, Uniform $1/(4\pi^2)$ Proof, and Three Verified Literature Discrepancies (Theorem 2):** From the exact $D$-dimensional one-loop CDR amplitudes of Chang–Parra-Martinez (2025), we verify all four sectors ($G^2$, $G c_2$, $G c_3$, $c_2^2$) including exact 4D CoM two-body unitarity cuts at $\kappa = 1$, prove uniformly for $q \in (0, M/\sqrt{3}]$ that the box-plus-triangle arc has remainder $R_B(V) = 16 \log^2 V + c_0 + O((\log V)/V)$ with **zero $V$ and zero $\log V$ term** (settling the $1/(4\pi^2)$ vs. $1/(2\pi^2)$ discrepancy in `2512.13780v3` Eq. (7.4)–(7.5)), derive the exact all-$\lambda$ resummation kernel $E_\lambda(q)$ and $F_{\mathrm{LL}}(\lambda) = 8\pi\lambda + 16\sin^2\lambda - 16\lambda\,\mathrm{Si}(2\lambda)$, and resolve three discrepancies **(D1)–(D3)** in `2512.13780v3` / JHEP 07 (2026) 235.

3. **Finite Regulator Removal via Exact Weber Three-Way Cancellation (Theorem 3):** Matching at $q_* = \varepsilon g^{-4}$, the deep-IR eikonal integral $\int_0^{q_*} \psi(q)\,\mathcal{I}_{\mathrm{dr}}^{\mathrm{eik}}(q)\,dq$ evaluates via Weber's integral $\int_0^\infty J_1(w) w^{2iGs}\,dw = 2^{2iGs}\frac{\Gamma(1+iGs)}{\Gamma(1-iGs)}$ (canceling both $2$ and $e^{-2i\gamma_E Gs}$ from $b_0 = 2 e^{-\gamma_E}/\varepsilon$) and the exact identity $16 x(\frac{\pi}{2} - \mathrm{Si}(2x) + \frac{1-\cos(2x)}{2x}) \equiv F_{\mathrm{LL}}(x)$ to $C_\psi F_{\mathrm{LL}}(g\log(q_*/\varepsilon)) + O(g/\log^2(1/g))$, canceling the $q_*$-dependence against the perturbative arc with **zero $O(g)$ constant shift**.

4. **Certified All-Spin Perturbed Kernel Positivity and Explicit NLL Bounds (Theorems 4–5):** Despite Obstruction (O2), the smeared $F$-perturbed partial-wave kernel $\widetilde{P}_\ell(x; g) = \int_0^1 g(u)(2 + x u^2) e^{A_g(x, u)} P_\ell(z(x, u))\,du$ **remains strictly nonnegative** for all even $\ell \ge 0$, all $x \in [x_*, 1]$ ($x_* = e^{-\eta/\sqrt{g}}$), and all $g \in (0, g_0]$, provided the smearing functional satisfies a strict tree-level margin and (for $I_2 = -2$) the boundary-layer condition $\gamma_F(x) > 0$ near $x = 1$. We construct and certify three exact-rational $(1-u)^4$ Bernstein functionals (`F1_h60`, `F2_opt`, `F4_h600`) yielding rigorous NLL inequalities on $c_2$ alone, the sharp upper bound $c_3 M^2 \le 3 c_2 + O(\lambda, g)$, and the lower bound $c_3 M^2 \ge -\frac{120}{11} c_2 - O(\lambda, g)$.

---

## 2. Exact $O(G M^2)$ Soft-Graviton Mismatch and Obstructions (Theorem 1)

### 2.1 Derivation of $\Delta K(s, y; \kappa)$ in Dimensional and Massive-Graviton Regularization

In Weinberg's soft-graviton factorization for four massless external scalars $p_1 + p_2 = p_3 + p_4$ with $p_n = \frac{\sqrt{s}}{2}(1, \hat{n}_n)$ in the $s$-channel CoM frame ($\eta_{1,2} = -1$ incoming, $\eta_{3,4} = +1$ outgoing), the virtual soft-graviton exponent for modes $|k^0| < \varepsilon$ decomposes as $K_{\mathrm{soft}}(s, y; \varepsilon, \delta) = -\frac{1}{2} B(s, y; \varepsilon, \delta) + i\Phi_C(s; \varepsilon, \delta)$, where $B > 0$ matches the real-emission soft probability up to $|k^0| < \varepsilon$ and $\Phi_C$ is the gravitational Coulomb phase.

**Dimensional regularization ($D = 4 + 2\delta$, $\delta > 0$):**
With $y_{nm} \equiv (1 - \hat{n}_n\cdot\hat{n}_m)/2$ ($y_{12}=y_{34}=1$, $y_{13}=y_{24}=y$, $y_{14}=y_{23}=1-y$, $y_{nn}=0$), the ratio of eikonal factors is $(p_n\cdot p_m)^2/[(p_n\cdot k)(p_m\cdot k)] = (s/\omega^2)\, y_{nm}^2/[(1-\hat{n}_n\cdot\hat{k})(1-\hat{n}_m\cdot\hat{k})]$. Performing the radial integral $\int_0^\varepsilon \omega^{2\delta-1}\,d\omega = \varepsilon^{2\delta}/(2\delta)$ and writing $\mu_{\mathrm{bare}}^{-2\delta} = (4\pi e^{-\gamma_E})^\delta \mu_{\overline{\mathrm{MS}}}^{-2\delta}$ with $\Omega_{2+2\delta} = 2\pi^{3/2+\delta}/\Gamma(\frac{3}{2}+\delta)$ yields
$$\frac{1}{2} B(s, y; \varepsilon, \delta) = \frac{2 G s}{\pi\delta}\left(\frac{\varepsilon^2}{\mu_{\overline{\mathrm{MS}}}^2}\right)^\delta e^{-\delta\gamma_E}\frac{\Gamma(\frac{3}{2})}{\Gamma(\frac{3}{2}+\delta)}\Bigl[I_2(1;\delta) - I_2(y;\delta) - I_2(1-y;\delta)\Bigr],$$
where $I_2(y_0;\delta) \equiv y_0^2 \int \frac{d\Omega_{2+2\delta}}{\Omega_{2+2\delta}}\frac{1}{(1-\hat{n}_1\cdot\hat{k})(1-\hat{n}_2\cdot\hat{k})}$. Introducing a Feynman parameter $\alpha \in [0, 1]$ with $1 - |\mathbf{v}(\alpha)|^2 = 4\alpha(1-\alpha) y_0$, applying the Möbius transformation $c = (c'+v)/(1+vc')$ to the polar integral on $S^{2+2\delta}$, and evaluating the resulting Euler hypergeometric integral gives the exact identity
$$I_2(y_0; \delta) = \frac{1+2\delta}{2\delta}\, y_0^{1+\delta}\,{}_2F_1(\delta, \delta; 1+\delta; 1-y_0).$$
Two exact cancellations occur simultaneously:
1. Using $\Gamma(\frac{3}{2}+\delta) = \frac{1+2\delta}{2}\Gamma(\frac{1}{2}+\delta)$, the factor $(1+2\delta)$ cancels identically, and $\frac{\Gamma(1/2)}{\Gamma(1/2+\delta)} e^{-\delta\gamma_E} = 1 + (2\log 2)\delta + \mathcal{O}(\delta^2)$ (since $\psi(\frac{1}{2}) = -\gamma_E - 2\log 2$).
2. Expanding $y_0^{1+\delta}\,{}_2F_1(\delta,\delta;1+\delta;1-y_0) = y_0\bigl[1 + \delta\log y_0 + \delta^2(\frac{1}{2}\log^2 y_0 + \mathrm{Li}_2(1-y_0)) + \mathcal{O}(\delta^3)\bigr]$, the $\delta^0$ terms cancel identically by $1 - y - (1-y) = 0$ (absence of gravitational collinear divergences), leaving
$$I_2(1;\delta) - I_2(y;\delta) - I_2(1-y;\delta) = \frac{1+2\delta}{2}\Bigl[H_1(y) - \delta\, m_{H_2}(y) + \mathcal{O}(\delta^2)\Bigr],$$
where $m_{H_2}(y) \equiv y(\frac{1}{2}\log^2 y + \mathrm{Li}_2(1-y)) + (1-y)(\frac{1}{2}\log^2(1-y) + \mathrm{Li}_2(y))$. Multiplying by $\frac{1}{\delta}(1 + (2\log 2)\delta)$ and combining with the Coulomb phase $\Phi_C = G s(\frac{1}{\delta} + \log(\varepsilon^2/\mu_{\overline{\mathrm{MS}}}^2) + \mathcal{O}(\delta))$ (from the pinch poles of the $(1,2)$ and $(3,4)$ pairs) gives
$$K_{\mathrm{soft}}(s, y; \varepsilon, \delta) = \frac{G s}{\pi}\left[-\left(\frac{1}{\delta} + \log\frac{\varepsilon^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) H_1(y) + F(y) + i\pi\left(\frac{1}{\delta} + \log\frac{\varepsilon^2}{\mu_{\overline{\mathrm{MS}}}^2}\right) + \mathcal{O}(\delta)\right],$$
with
$$F(y) \equiv y\!\left(\frac{1}{2}\log^2 y + \mathrm{Li}_2(1-y)\right) + (1-y)\!\left(\frac{1}{2}\log^2(1-y) + \mathrm{Li}_2(y)\right) - (\log 4)\, H_1(y).$$
Subtracting $\log W_{\mathrm{GR}}(s, t, u; \kappa\varepsilon, \delta)$ cancels all $1/\delta$ poles and $\mu_{\overline{\mathrm{MS}}}$-dependence identically and yields the finite limit
$$\Delta K(s, y; \kappa) \equiv \lim_{\delta \to 0^+}\bigl(K_{\mathrm{soft}}(s, y; \varepsilon, \delta) - \log W_{\mathrm{GR}}(s, t, u; \kappa\varepsilon, \delta)\bigr) = \frac{G s}{\pi}\bigl[F(y) + (2\log\kappa) H_1(y)\bigr] - 2i G s \log\kappa.$$

**Regulator independence (massive-graviton regularization):**
Replacing dimensional regularization by a tiny graviton mass $m_g \ll \varepsilon \ll \sqrt{s}/2$ in $D = 4$ (with $|\mathbf{k}| = v\omega$, $s_m \equiv m_g/\omega = \sqrt{1-v^2} \in [m_g/\varepsilon, 1]$), the 3D angular integral for a pair with angle parameter $y_0$ evaluates in closed form via Feynman parameterization to
$$T_{\mathrm{mass}}(y_0, s_m) \equiv \frac{2 y_0^2(1-s_m^2)}{\sqrt{y_0\bigl(4 s_m^2 + y_0(1-s_m^2)^2\bigr)}}\left[-\log s_m + \log\!\left(\frac{\sqrt{y_0}(1-s_m^2)}{2} + \sqrt{s_m^2 + \frac{y_0(1-s_m^2)^2}{4}}\right)\right],$$
and subtracting the massive-graviton Weinberg stripping factor yields
$$F_{\mathrm{mass}}(y) = 2\left[-H_1(y)\log 2 + \int_0^1 \frac{T_{\mathrm{mass}}(y, s_m) + T_{\mathrm{mass}}(1-y, s_m) - T_{\mathrm{mass}}(1, s_m) + H_1(y)}{s_m}\,ds_m\right].$$
In `verify.py` (Section 1), certified `acb.integral` evaluation with an explicit `arb` tail enclosure on $(0, 10^{-9}]$ confirms $|F_{\mathrm{mass}}(y) - F(y)| < 10^{-14}$ at $y \in \{1/10, 1/4, 1/2\}$. Thus $\Delta K(s, y; \kappa)$ is strictly independent of the IR regulator.

### 2.2 Analytic Properties and Certified Bounds on $F(y)$ and Its Derivatives

The function $F(y)$ is symmetric under $y \leftrightarrow 1 - y$, vanishes at $y = 0, 1$, and has the following certified properties on $(0, 1/2]$ (verified in `verify.py` Section 1):
1. **Small-$y$ asymptotics:** Using Euler's reflection identity $\mathrm{Li}_2(1-y) = \frac{\pi^2}{6} - \log y \log(1-y) - \mathrm{Li}_2(y)$,
   $$F(y) = y\!\left[\frac{1}{2}\log^2\frac{1}{y} - (\log 4)\log\frac{1}{y} + \left(\frac{\pi^2}{6} + 1 - \log 4\right)\right] + \mathcal{O}\bigl(y^2 \log(1/y)\bigr), \qquad y \to 0^+.$$
   In particular, $F(y) > 0$ for sufficiently small $y > 0$.
2. **Sign change and global extrema on $(0, 1/2]$:** $F$ rises to a positive maximum near $y_{\max} \approx 0.035603$ with certified value $F(0.035603) = 0.07320517691 \pm 7.1\times 10^{-13} > 0.0732$, crosses zero at $y_* \in (0.15658, 0.15659)$ ($F(0.15658) > 0$, $F(0.15659) < 0$), and attains its negative minimum at $y = 1/2$:
   $$F\!\left(\frac{1}{2}\right) = \frac{\pi^2}{12} - 2\log^2 2 = -0.1384389944 \pm 1.3\times 10^{-11} < -0.138.$$
3. **Legendre projections:** The even Legendre projections $f_\ell \equiv \int_0^1 F(y) P_\ell(1-2y)\,dy = 2\int_0^{1/2} F(y) P_\ell(1-2y)\,dy$ satisfy the certified enclosures
   $$f_0 = -0.048213114 \pm 7.6\times 10^{-10}, \quad f_2 = +0.032191197 \pm 4.4\times 10^{-10},$$
   $$f_4 = -0.004335402 \pm 4.5\times 10^{-10} < 0, \quad f_6 = -0.001802031 \pm 6.3\times 10^{-10} < 0.$$
4. **Uniform derivative envelopes on $(0, 1/2]$:** Writing $L_y \equiv \log(1/y) > 0$, exact symbolic differentiation (checked to zero residual in `verify.py` Section 1) and 32-subinterval `arb` evaluation on $(0, 1/2]$ certify the five uniform bounds
   $$|F(y)| \le B_0\, y(L_y^2 + 1), \quad |F'(y)| \le B_1(L_y^2 + 1), \quad |F^{(k)}(y)| \le B_k\, y^{1-k}(L_y + 1) \;\; (k=2,3,4),$$
   with certified constants $B_0 \le 2.2942$, $B_1 \le 4.9611$, $B_2 \le 4.3071$, $B_3 \le 4.2508$, $B_4 \le 16.550$.

### 2.3 Theorem 1: Four Exact Obstructions at $O(G M^2)$

**Theorem 1 (Unconditional Obstructions at First Subleading Order).** *For elastic scattering of identical massless shift-symmetric scalars coupled to 4D Einstein gravity, the finite-resolution Weinberg-stripped amplitude $\mathcal{M}_{\kappa\varepsilon}$ obeys four exact obstructions at order $O(G M^2)$:*

- **(O1) Unique Coulomb-phase matching $\kappa = 1$ ($\hat{\mathcal{E}} = \varepsilon$):** From $\mathcal{M}_{\kappa\varepsilon} = e^{\Delta K(s, y; \kappa)} \mathcal{M}_{\mathrm{dr}}^\varepsilon$, expanding to $O(G s)$ yields
  $$\mathrm{Im}\,\mathcal{M}_{\kappa\varepsilon}(s, y) = \left[1 + \frac{G s}{\pi}\bigl(F(y) + (2\log\kappa) H_1(y)\bigr)\right]\mathrm{Im}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y) - (2 G s \log\kappa)\,\mathrm{Re}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y) + \mathcal{O}\bigl((G s)^2\bigr).$$
  Because $\mathrm{Re}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y)$ has indefinite sign across heavy UV thresholds (changing sign across every Breit–Wigner resonance), any $\kappa \ne 1$ injects an indefinite $O(G s)$ term into the dispersive spectral density. Unitarity of $\mathrm{Im}\,\mathcal{M}_{\kappa\varepsilon}$ at $O(G M^2)$ therefore uniquely fixes $\kappa = 1$ ($\hat{\mathcal{E}} = \varepsilon$).
  *Independent check via exact 4D CoM two-body cuts:* In Section 2 of `verify.py`, we directly integrate the 4D CoM two-scalar phase space with physical soft-graviton cutoff $|k^0| > \varepsilon$ at $O(G c_2)$, $O(G c_3)$, and $O(G^2)$, and prove symbolically that at $\kappa = 1$ ($\hat{\mathcal{E}} = \varepsilon$) the 4D unitarity cuts match $\mathrm{Im}\,\mathcal{M}_{\hat{\mathcal{E}} = \varepsilon}^{\text{1-loop}}$ with **zero residual** at $O(G c_2)$ and $O(G c_3)$, and with exact $\log\varepsilon$ cancellation (leaving the finite IR-safe 2-graviton helicity cut) at $O(G^2)$.

- **(O2) Analytic unremovability of $F(y)$ and failure of partial-wave positivity of $\mathrm{Im}\,\mathcal{M}_\varepsilon$:**
  1. *Unremovability:* Suppose one attempts to absorb $e^{\frac{G s}{\pi} F(y)}$ into a modified crossing-symmetric, analytic stripping factor $\widetilde{W}(s,t,u) = W_{\mathrm{GR}}(s,t,u;\varepsilon,\delta) \exp(\Phi(s,t,u))$ where $\Phi$ is symmetric in $(s,t,u)$, homogeneous of degree $1$ in $(s,t,u)$ (up to logs), and holomorphic off the physical cuts $s,t,u \in [0,\infty)$. On the $s$-channel cut, $\mathrm{Im}\,\Phi(s+i0, -sy, -s(1-y))$ would have to vanish to avoid reintroducing (O1), while $\mathrm{Re}\,\Phi = \frac{G s}{\pi} F(y)$. Because $F(y) \sim \frac{1}{2} y \log^2 y$ as $y = -t/s \to 0^+$, the analytic continuation of $F(-t/s)$ contains $\frac{t}{s}\log^2(-t/s)$, which upon $s \leftrightarrow t$ crossing acquires a branch cut with nonzero imaginary part $\pm \pi i \frac{2 t}{s}\log|t/s|$ on $s > 0$ (and similarly the $\mathrm{Li}_2(1+t/s)$ term produces a discontinuity across $u > 0$). Thus no real-analytic crossing-symmetric stripping factor can remove $F(y)$ without introducing an $O(G s)$ imaginary phase on the physical cut.
  2. *Failure of partial-wave positivity:* Consider a UV spectrum whose dressed imaginary part is purely $S$-wave at energy $s$: $\mathrm{Im}\,\mathcal{M}_{\mathrm{dr}}^\varepsilon(s, y) = \rho_0^{\mathrm{dr}}(s) > 0$. At $\kappa = 1$, the stripped imaginary part is $\mathrm{Im}\,\mathcal{M}_\varepsilon(s, y) = \rho_0^{\mathrm{dr}}(s)\bigl[1 + \frac{G s}{\pi} F(y) + \mathcal{O}((G s)^2)\bigr]$, whose $\ell = 4$ partial-wave spectral density is
     $$\rho_4^{\mathrm{str}}(s) \equiv \frac{1}{2}\int_{-1}^{1} \mathrm{Im}\,\mathcal{M}_\varepsilon(s, \tfrac{1-z}{2})\, P_4(z)\,dz = \frac{G s}{\pi} f_4\,\rho_0^{\mathrm{dr}}(s) + \mathcal{O}\bigl((G s)^2\bigr) < 0,$$
     since $f_4 = -0.004335402\ldots < 0$ (and likewise $\rho_6^{\mathrm{str}}(s) < 0$). Consequently, the $O(G M^2)$ dispersion relation **cannot** rely on pointwise partial-wave positivity of $\mathrm{Im}\,\mathcal{M}_\varepsilon$; instead, positivity must be established directly for the **$F$-perturbed smeared partial-wave kernel** acting on the unitary dressed partial waves $\rho_\ell^{\mathrm{dr}}(s) \ge 0$:
     $$\widetilde{P}_\ell(x; g) \equiv \int_0^1 g(u)\,(2 + x u^2)\, e^{A_g(x, u)}\, P_\ell(z(x, u))\,du, \qquad A_g(x, u) \equiv \frac{g}{\pi x}\, F\!\bigl(y(x, u)\bigr),$$
     where $x = M^2/s \in (0, 1]$, $u = \sqrt{3}\,q/M \in [0, 1]$, $z(x, u) = \sqrt{\frac{3 - 3 x u^2}{3 + x u^2}}$, and $y(x, u) = \frac{1 - z(x, u)}{2}$.

- **(O3) Boundary-functional instability at the sharp slope $c_3 M^2 = 3 c_2$ ($I_2 = -2$):**
  For any smearing polynomial $g(u) = u h(u)$ with moments $I_0 = \int_0^1 g(u)\,du = 1$ and $I_2 = \int_0^1 u^2 g(u)\,du$, the tree-level $S$-wave kernel is $P_0(x) = \int_0^1 g(u)(2 + x u^2)\,du = 2 + x I_2$. At the extremal tree-level slope $I_2 = -2$ (corresponding to $c_3 M^2 \le 3 c_2$), $P_0(1) = 0$ vanishes identically at threshold $x = 1$. Expanding $\widetilde{P}_0(1; g)$ to first order in $g$ gives
  $$\widetilde{P}_0(1; g) = \frac{g}{\pi}\,\gamma_F(1) + \mathcal{O}(g^2), \qquad \gamma_F(x) \equiv \int_0^1 g(u)\,(2 + x u^2)\, F\!\bigl(y(x, u)\bigr)\,du.$$
  A tree-feasible functional with $I_2 = -2$ therefore stays nonnegative at $O(g)$ only if $\gamma_F(1) \ge 0$. In `verify.py` (Section 5), we exhibit an explicit exact-rational $(1-u)^4$ Bernstein witness `F2_bad` ($m = 4$, $I_0 = 1$, $I_2 = -2$, $C_\psi = 6000$), fully certified tree-level positive across all even spins $\ell \ge 2$ and all $x \in (0, 1]$ (Region II $\beta_0 = 42$, Region Ib `60` boxes $\min 0.59254$, Region Ia $\ell \le 102$ / `447` evals $\min 1.6963$; $P_0(x) = 2(1-x) \ge 0$ on $[0, 1]$), for which
  $$\gamma_F(1)[\texttt{F2\_bad}] = -0.514146\ldots < -\frac{1}{2} < 0,$$
  with the $O(g^2)$ remainder certified in `arb` so that $\widetilde{P}_0(1; g)[\texttt{F2\_bad}] < 0$ strictly for all $g \in (0, 10^{-5}]$. This proves that generic tree-feasible $I_2 = -2$ functionals fail at $O(g)$ unless $\gamma_F(x) > 0$ near $x = 1$ is actively enforced.

- **(O4) Trans-Planckian kernel failure ($s > S_*$):**
  For any smearing functional $g(u)$ with $I_0 = 1$ that eliminates or bounds $c_2$ in 4D gravity, $g(u)$ necessarily changes sign on $(0, 1]$ (in particular, $g(u) < 0$ on a nonempty subinterval of $(0, 1)$ in order to keep $P_\ell(x) \ge 0$ for large $\ell$ while $g(u) \sim C_\psi u/3 > 0$ as $u \to 0^+$). As $x = M^2/s \to 0^+$ at fixed $g > 0$, $y(x, u) = \frac{x u^2}{3} + \mathcal{O}(x^2 u^4)$, so
  $$A_g(x, u) = \frac{g}{\pi x} F(y(x, u)) = \frac{g}{3\pi} u^2\left[\frac{1}{2}\log^2\frac{3}{x u^2} - (\log 4)\log\frac{3}{x u^2} + \frac{\pi^2}{6} + 1 - \log 4\right] + \mathcal{O}\bigl(g x \log(1/x)\bigr) \longrightarrow +\infty.$$
  Because $A_g(x, u)$ grows with $u^2$, the exponential $e^{A_g(x, u)}$ overwhelmingly amplifies the region of larger $u$ where $g(u) < 0$ relative to the positive region near $u = 0$, eventually driving $\widetilde{P}_0(x; g) < 0$. In `verify.py` (Section 5), we certify for our certified functional `F1_h60` at $g = 10^{-9}$ and $x = e^{-400000}$ that
  $$\widetilde{P}_0\!\left(e^{-400000};\, 10^{-9}\right)[\texttt{F1\_h60}] \le -47.149 < -47 < 0.$$
  Hence no fixed functional can keep $\widetilde{P}_\ell(x; g) \ge 0$ all the way to $s = \infty$ ($x \to 0^+$); positivity is rigorously restored on the super-polynomial UV window $M^2 \le s \le S_* = M^2 e^{\eta/\sqrt{g}}$ ($x \in [x_*, 1]$, $x_* = e^{-\eta/\sqrt{g}}$), where $A_g(x, u) \le O(\eta^2)$ remains uniformly small.


---

## 3. Exact One-Loop Arcs, Uniform $1/(4\pi^2)$ Proof, All-$\lambda$ Resummation, and Literature Discrepancies (Theorem 2)

### 3.1 Fixed-$q^2$ Crossing-Symmetric Dispersion Relation

Following the crossing-symmetric dispersion formalism (Chang–Parra-Martinez 2025; Bellazzini et al. 2026), fix $q \in (0, M/\sqrt{3}]$ and restrict $(s, t, u)$ to the $s$-$t$-$u$ symmetric cubic curve
$$r^3 - \frac{w}{q^2}\, r - w = 0, \qquad s + t + u = 0, \qquad s t + t u + u s = -\frac{w}{q^2}, \qquad s t u = w.$$
For $s \in (0, \infty)$ on the principal $s$-channel branch, $w(s; q^2) = \frac{s^3 q^2}{s + q^2}$ maps $s \in (0, M^2]$ monotonically onto $w \in (0, w_M]$ with $w_M \equiv \frac{M^4 q^2}{M^2 + q^2}$, and the remaining two roots satisfy
$$t(s; q^2),\; u(s; q^2) = -\frac{s}{2}\!\left(1 \mp \sqrt{\frac{s - 3 q^2}{s + q^2}}\right), \qquad \cos\theta = 1 + \frac{2 t}{s} = \sqrt{\frac{s - 3 q^2}{s + q^2}} = \sqrt{\frac{3 - 3 x u^2}{3 + x u^2}},$$
where $x = M^2/s \in (0, 1]$ and $u = \sqrt{3}\,q/M \in [0, 1]$ (with $t, u$ complex conjugates for $0 < s < 3 q^2$ and real negative for $s \ge 3 q^2$). The fixed-$q^2$ Jacobian is
$$\frac{q^2\,dw}{w^2} = \frac{2 s + 3 q^2}{s^4}\,ds = \frac{x^3(2 + x u^2)}{M^4}\,ds \qquad \text{(verified symbolically in \texttt{verify.py} Section 3)}.$$
Under Hypotheses H1–H2, Cauchy's theorem on the $w$-plane gives the $n = 0$ crossing-symmetric arc sum rule for the Weinberg-stripped amplitude $\mathcal{M}_\varepsilon$:
$$a_0^{\mathrm{low}}(q; \varepsilon) \equiv \oint_{|w| = w_M} \frac{dw}{2\pi i w}\,\frac{q^2}{w}\,\mathcal{M}_\varepsilon(w; q^2) = \frac{1}{\pi}\int_{M^2}^{\infty} \frac{ds}{s^4}\,(2 s + 3 q^2)\,\mathrm{Im}\,\mathcal{M}_\varepsilon(s, t(s; q^2)).$$
On the tree-level amplitude $\mathcal{M}^{\mathrm{tree}} = 8\pi G\frac{(s^2+t^2+u^2)^2}{4 s t u} + c_2(s^2+t^2+u^2) + c_3 s t u$, substituting $s^2 + t^2 + u^2 = \frac{2 w}{q^2}$ and $s t u = w$ gives $\frac{q^2}{w}\mathcal{M}^{\mathrm{tree}} = \frac{8\pi G}{q^2} + 2 c_2 + c_3 q^2 + O(w)$, hence the exact tree-level arc:
$$a_0^{\mathrm{tree}}(q) = \frac{8\pi G}{q^2} + 2 c_2 + c_3 q^2.$$
Smearing against $\psi(q)\,dq = g(u)\,du$ ($u = \sqrt{3}\,q/M \in [0, 1]$, $g(u) = u h(u)$) with $I_0 = \int_0^1 g(u)\,du = 1$, $I_2 = \int_0^1 u^2 g(u)\,du$, and $C_\psi \equiv 3 h(0) = 3 g'(0)$ (so $\psi(q) \sim \frac{C_\psi}{M^2} q$ as $q \to 0^+$) yields on the local terms
$$\int_0^{M/\sqrt{3}} \psi(q)\bigl(2 c_2 + c_3 q^2\bigr)\,dq = 2 c_2 I_0 + \frac{1}{3} c_3 M^2 I_2.$$
In particular, $I_2 = 0$ isolates $c_2$, $I_2 = -2$ isolates $2 c_2 - \frac{2}{3} c_3 M^2$ (sharp tree bound $c_3 M^2 \le 3 c_2$), and $I_2 = \frac{11}{20}$ isolates $2 c_2 + \frac{11}{60} c_3 M^2$ (lower bound $c_3 M^2 \ge -\frac{120}{11} c_2$).

### 3.2 Exact One-Loop CDR Amplitudes and 4D CoM Unitarity Cuts

Starting from the exact $D$-dimensional one-loop scalar-gravity box, triangle, and bubble master coefficients of Chang–Parra-Martinez (JHEP 08 (2025) 175, Eqs. (A.1)–(A.3)) in conventional dimensional regularization ($D = D_s = 4 + 2\delta$), we subtract the one-loop stripping term $(\log W_{\mathrm{GR}})\,\mathcal{M}^{\mathrm{tree}}$ and perform exact Laurent extraction around $\delta = 0$ in `verify.py` (Section 2). In all four sectors ($G^2$, $G c_2$, $G c_3$, $c_2^2$), the $1/\delta^2$ pole cancels identically, all $1/\delta$ IR poles cancel identically leaving pure local polynomial UV counterterms, and the $\overline{\mathrm{MS}}$-renormalized finite parts are:
1. **Pure GR ($O(G^2)$):** UV pole $-\frac{203}{10\delta} G^2(s^2+t^2+u^2)$ (renormalizing $c_2$); finite part
   $$\mathcal{M}_{\mathrm{GR}}^{\mathrm{fin}} = -\frac{G^2(s^2+t^2+u^2)^2}{s t u}\sum_{r} r(L_r - L_{\hat{\mathcal{E}}})^2 - 4 G^2\sum_{\mathrm{cyc}}\frac{s^4+t^4}{s t}\bigl((L_s-L_t)^2+\pi^2\bigr) - \frac{G^2}{15}\sum_{\mathrm{cyc}}(163 s^2 - 283 t u) L_s + \frac{1153}{25} G^2(s^2+t^2+u^2).$$
2. **$O(G c_2)$:** UV pole $-\frac{21}{2\delta}\frac{G c_2}{\pi} s t u$ (renormalizing $c_3$, giving $\mu_{\overline{\mathrm{MS}}}\frac{d c_3}{d\mu_{\overline{\mathrm{MS}}}} = -\frac{21}{\pi} G c_2$); finite part
   $$\mathcal{M}_{G c_2}^{\mathrm{fin}} = \frac{G c_2}{\pi}\left[-\sum_{r}(r^3 - s t u)(L_r - L_{\hat{\mathcal{E}}})^2 + \frac{38}{15}\sum_{r} r^3 L_r - \frac{181}{30} s t u\sum_{r} L_r + \frac{533}{20} s t u\right].$$
3. **$O(G c_3)$:** UV pole $-\frac{7}{40\delta}\frac{G c_3}{\pi}(s^2+t^2+u^2)^2$ (renormalizing $c_4$, which has zero $n=0$ arc); finite part
   $$\mathcal{M}_{G c_3}^{\mathrm{fin}} = \frac{G c_3}{\pi}\left[-\frac{1}{2} s t u\sum_{r} r(L_r - L_{\hat{\mathcal{E}}})^2 - \frac{7}{20}\sum_{r} r^4 L_r + \frac{181}{60} s t u\sum_{r} r L_r + \frac{449}{1200}(s^2+t^2+u^2)^2\right].$$
4. **$O(c_2^2)$:** UV pole $-\frac{7}{160\delta}\frac{c_2^2}{\pi^2}(s^2+t^2+u^2)^2$ (zero $n=0$ arc); finite part
   $$\mathcal{M}_{c_2^2}^{\mathrm{fin}} = \frac{c_2^2}{\pi^2}\left[-\frac{7}{80}\sum_{r} r^4 L_r + \frac{1}{240} s t u\sum_{r} r L_r + \frac{449}{4800}(s^2+t^2+u^2)^2\right].$$

**Independent 4D CoM unitarity cut verification:** In `verify.py` (Section 2), evaluating the direct 4D CoM two-scalar phase-space cut $\frac{1}{64\pi}\int_{-1}^{1} dz_2\,\langle \mathcal{M}_{\mathrm{L}}\mathcal{M}_{\mathrm{R}}^*\rangle_\phi$ with physical soft-graviton angular cutoff $|1 \pm z_i| > 2\varepsilon^2/s$ (eliminating $|k^0| < \varepsilon$) reproduces $\mathrm{Im}\,\mathcal{M}_{G c_2}^{\mathrm{fin}}|_{\hat{\mathcal{E}}=\varepsilon}$ and $\mathrm{Im}\,\mathcal{M}_{G c_3}^{\mathrm{fin}}|_{\hat{\mathcal{E}}=\varepsilon}$ with **exact zero symbolic residual**, and cancels $\log\varepsilon$ identically at $O(G^2)$ leaving the IR-finite 2-graviton helicity cut ($\frac{43}{30} - 2\log 2$ at $\cos\theta = 0$).

### 3.3 Exact One-Loop $n = 0$ Arcs and Uniform-$q$ Proof of $1/(4\pi^2)$

Using the exact contour-integral building blocks on $|w| = w_M$ (set $M = 1$, $L_r^{(1)} \equiv \log(-r)$):
$$\begin{aligned}
a_0\!\left[\sum r^2 L_r^{(1)}\right] &= -3 q^2, &
a_0\!\left[\sum \frac{s t u}{r} L_r^{(1)}\right] &= -3 q^2 + \log\!\left(1 + \frac{1}{q^2}\right), \\
a_0\!\left[\sum r^3 L_r^{(1)}\right] &= 2, &
a_0\!\left[s t u \sum L_r^{(1)}\right] &= -q^2 \log\!\left(1 + \frac{1}{q^2}\right), \\
a_0\!\left[\sum (r^3 - s t u)(L_r^{(1)})^2\right] &= -4 + 2 q^2 \mathrm{Li}_2\!\left(-\frac{1}{q^2}\right), &
a_0\!\left[\sum r^4 L_r^{(1)}\right] &= 1 + 3 q^2, \\
a_0\!\left[s t u \sum r L_r^{(1)}\right] &= q^2\!\left(2 + q^2\log\!\left(1+\frac{1}{q^2}\right)\right), &
a_0\!\left[s t u \sum r (L_r^{(1)})^2\right] &= 2 q^2\!\left(-2 + q^2\mathrm{Li}_2\!\left(-\frac{1}{q^2}\right)\right),
\end{aligned}$$
we obtain the exact closed-form one-loop $n = 0$ arcs (setting $M = 1$, $L_E \equiv \log(M/\hat{\mathcal{E}})$):
$$\begin{aligned}
a_0^{G c_2}(q) &= \frac{G c_2}{\pi}\left[-4 L_E\left(2 + q^2\log\!\left(1+\frac{1}{q^2}\right)\right) + \frac{21}{2} q^2\log\frac{\mu_{\overline{\mathrm{MS}}}^2}{M^2} + \frac{136}{15} + \frac{533}{20} q^2 + \frac{181}{30} q^2\log\!\left(1+\frac{1}{q^2}\right) - 2 q^2\mathrm{Li}_2\!\left(-\frac{1}{q^2}\right)\right], \\
a_0^{G c_3}(q) &= \frac{G c_3}{\pi}\left[-2 L_E\, q^2\left(2 + q^2\log\!\left(1+\frac{1}{q^2}\right)\right) - \frac{7}{20} + \frac{419}{60} q^2 + \frac{181}{60} q^4\log\!\left(1+\frac{1}{q^2}\right) - q^4\mathrm{Li}_2\!\left(-\frac{1}{q^2}\right)\right], \\
a_0^{c_2^2}(q) &= \frac{c_2^2}{\pi^2}\left[-\frac{7}{80} - \frac{61}{240} q^2 + \frac{1}{240} q^4\log\!\left(1+\frac{1}{q^2}\right)\right], \\
a_0^{\mathrm{GR, bub}}(q) &= G^2\left[-24 q^2 + \frac{283}{15}\log\!\left(1+\frac{1}{q^2}\right) + \frac{2306}{25} + \frac{203}{5}\log\frac{\mu_{\overline{\mathrm{MS}}}^2}{M^2}\right].
\end{aligned}$$
Note that $a_0^{G c_2}(q)$ is explicitly RG-invariant when added to $c_3(\mu_{\overline{\mathrm{MS}}}) q^2$, since $\mu_{\overline{\mathrm{MS}}}\frac{d}{d\mu_{\overline{\mathrm{MS}}}}\bigl[c_3 q^2 + \frac{21}{2}\frac{G c_2}{\pi} q^2 \log(\mu_{\overline{\mathrm{MS}}}^2/M^2)\bigr] = 0$.

**Theorem 2a (Uniform-$q$ Proof of the $1/(4\pi^2)$ One-Loop Box-Plus-Triangle Coefficient).** *Split the pure-GR double-log arc into $a_0^{\mathrm{GR, LL+B}}(q) = G^2\bigl[-16 L_E\bigl(\frac{2}{q^2} + \log(1+\frac{1}{q^2})\bigr) + B_1(q) + B_2(q)\bigr]$, where $B_1(q) \equiv a_0\!\bigl[-\frac{(s^2+t^2+u^2)^2}{stu}\sum r (L_r^{(1)})^2\bigr] = \frac{16}{q^2} - 8\,\mathrm{Li}_2(-1/q^2)$ and $B_2(q) \equiv a_0\!\bigl[-4\sum_{\mathrm{cyc}}\frac{s^4+t^4}{st}((L_s^{(1)}-L_t^{(1)})^2 + \pi^2)\bigr]$. Setting $V \equiv M^2/q^2 \ge 3$,*
$$B_1(1/\sqrt{V}) + B_2(1/\sqrt{V}) = 16 V \log V + 16\log^2 V + c_0 + \mathcal{O}\!\left(\frac{\log V}{V}\right), \qquad V \to \infty,$$
*with **exact zero $V$ coefficient** and **exact zero $\log V$ coefficient**. Consequently, at order $\lambda^2$, the smeared pure-GR leading-log coefficient is $-\frac{1}{4\pi^2}(8\pi\lambda)^2 C_\psi = -16 C_\psi \lambda^2$ (not $-\frac{1}{2\pi^2}(8\pi\lambda)^2 C_\psi = -32 C_\psi \lambda^2$).*

*Proof.* Deforming the $w$-contour of $B_2$ to the cut $s \in [3 q^2, M^2]$ and setting $z = \sqrt{\frac{s - 3 q^2}{s + q^2}} \in [0, z_{\max}]$ with $v(z) = \frac{s}{q^2} = \frac{3 + z^2}{1 - z^2}$ and $z_{\max} = \sqrt{\frac{V - 3}{V + 1}}$ gives
$$B_2(1/\sqrt{V}) = B_2(1/\sqrt{3}) + \int_0^{z_{\max}} \left[P_-(z)\log\frac{2}{1-z} + P_+(z)\log\frac{2}{1+z}\right] dz,$$
where $P_\mp(z) \equiv 8\frac{2 v + 3}{v^2} v'(z)\,\frac{2(1 + (1\mp z)^4/16)}{1\mp z}$. Subtracting the exact derivative $16 v'(z)\log v(z) = \frac{d}{dz}\bigl[16(v\log v - v)\bigr]$ yields $16(V\log V - V) - 16(3\log 3 - 3)$ plus the residual integral of $P_-(z)\log\frac{2}{1-z} + P_+(z)\log\frac{2}{1+z} - 16 v'(z)\log v(z)$. In `verify.py` (Section 3), exact partial-fraction decomposition proves:
1. The $-16 V$ from $\int 16 v'\log v\,dz$ cancels the $+16 V$ in $B_1 = 16 V - 8\,\mathrm{Li}_2(-V) = 16 V + 4\log^2 V + \frac{4\pi^2}{3} + O(1/V)$ identically.
2. $\lim_{z\to 1}(1-z)^2(P_-(z) - 16 v'(z)) = 0$ and $\lim_{z\to 1}(1-z)(P_-(z) - 16 v'(z)) = +24$, so integrating $\frac{24}{1-z}\log\frac{2}{1-z}$ gives $+12\log^2\frac{2}{1-z_{\max}} = 12\log^2 V + O((\log V)/V)$, combining with $+4\log^2 V$ from $B_1$ to give $+16\log^2 V$.
3. After subtracting $\frac{24}{1-z}\log\frac{2}{1-z}$, the remaining integrand has $\lim_{t\to 0} t\,\mathcal{I}_{\mathrm{rem}}(1-t) = 0$ (explicitly $8 - 8\log 2 + 8\log t + O(t\log t)$, integrable at $t = 0$), proving the $\log V$ coefficient vanishes identically and the remainder is $c_0 + O((\log V)/V)$. $\square$

When smeared against $\psi(q)\,dq$ down to $q_* \ll M$ with $L_E = \log(M/\varepsilon)$, the $+16 V\log V = 16\frac{M^2}{q^2}\log\frac{M^2}{q^2}$ term combines with $-32\frac{M^2}{q^2} L_E$:
$$\int_{q_*}^{M/\sqrt{3}} \psi(q)\,G^2\left(-\frac{32 L_E}{q^2} + \frac{16}{q^2}\log\frac{M^2}{q^2}\right) dq = C_\psi G^2 M^2\left[-32 L_E \log\frac{M}{q_*} + 16\log^2\frac{M}{q_*}\right] + \mathcal{O}(g^2 M^2),$$
which at $q_* \to \varepsilon$ ($\log(M/q_*) \to L_E$) yields $-16 C_\psi G^2 M^2 L_E^2 = -16 C_\psi \lambda^2 = -\frac{1}{4\pi^2}(8\pi\lambda)^2 C_\psi$—half the coefficient printed in Bellazzini et al. (2026) Eq. (7.4)–(7.5), and in full agreement with the exact all-$\lambda$ resummation $F_{\mathrm{LL}}(\lambda) = 8\pi\lambda - 16\lambda^2 + \frac{16}{9}\lambda^4 + \cdots$ below.

### 3.4 Exact All-$\lambda$ Resummation Function $E_\lambda(q)$ and $F_{\mathrm{LL}}(\lambda)$

Because changing the stripping scale $\hat{\mathcal{E}}$ from $M$ to $\varepsilon$ multiplies the stripped amplitude by the exact RG factor
$$\mathcal{M}_\varepsilon(s,t,u) = \exp\!\left(-\frac{2\lambda}{\pi M^2}\,\Sigma(s,t,u)\right)\mathcal{M}_M(s,t,u), \qquad \Sigma(s,t,u) \equiv s\log\frac{-s}{M^2} + t\log\frac{-t}{M^2} + u\log\frac{-u}{M^2},$$
every tree-level term of $\mathcal{M}_M$ ($8\pi G\frac{w}{q^4}$, $2 c_2\frac{w}{q^2}$, $c_3 w$) is multiplied in the $n=0$ arc by the **exact same universal master function**
$$E_\lambda(q) \equiv \oint_{|w| = w_M} \frac{dw}{2\pi i w}\exp\!\left(-\frac{2\lambda}{\pi M^2}\,\Sigma(w; q^2)\right) = 1 - \frac{1}{\pi}\int_0^{M^2} \frac{2 s + 3 q^2}{s(s + q^2)}\,\mathrm{Im}\!\left[\exp\!\left(-\frac{2\lambda}{\pi M^2}\,\Sigma(s + i0; q^2)\right)\right] ds.$$
At $q \to 0^+$ (where $t \to 0$, $u \to -s$, so $\Sigma(s+i0; 0) = -i\pi s$):
$$E_\lambda(0) = 1 - \frac{2}{\pi}\int_0^1 \frac{\sin(2\lambda s)}{s}\,ds = 1 - \frac{2}{\pi}\,\mathrm{Si}(2\lambda) = \frac{1}{8\pi} F_{\mathrm{LL}}'(\lambda),$$
where the leading-log all-orders-in-$\lambda$ gravitational function is
$$F_{\mathrm{LL}}(\lambda) \equiv 8\pi\lambda + 16\sin^2\lambda - 16\lambda\,\mathrm{Si}(2\lambda) = 8\pi\lambda - 16\lambda^2 + \frac{16}{9}\lambda^4 - \frac{32}{225}\lambda^6 + \cdots.$$
The function $E_\lambda(0)$ is strictly positive on $[0, \lambda_0)$ and crosses zero at $\lambda_0 \in (0.9632, 0.9633)$ (verified in `verify.py` Section 3). Moreover, expanding $E_\lambda(q) = 1 - \frac{2\lambda}{\pi}\bigl[2 + \frac{q^2}{M^2}\log(1 + \frac{M^2}{q^2})\bigr] + O(\lambda^2)$ reproduces **all three** one-loop $L_E$ coefficients simultaneously:
- $2 c_2 E_\lambda(q) = 2 c_2 - \frac{4\lambda}{\pi} c_2(2 + q^2\log(1+1/q^2)) + O(\lambda^2)$ (exact match to $a_0^{G c_2}$'s $L_E$ term),
- $c_3 q^2 E_\lambda(q) = c_3 q^2 - \frac{2\lambda}{\pi} c_3 q^2(2 + q^2\log(1+1/q^2)) + O(\lambda^2)$ (exact match to $a_0^{G c_3}$'s $L_E$ term),
- $\frac{8\pi G}{q^2} E_\lambda(q) = \frac{8\pi G}{q^2} - 16 G\lambda\bigl(\frac{2}{q^2} + \log(1+1/q^2)\bigr) + O(G\lambda^2)$ (exact match to $a_0^{\mathrm{GR}}$'s $L_E$ term).

### 3.5 Three Verified Discrepancies in Bellazzini et al. (arXiv:2512.13780v3 / JHEP 07 (2026) 235)

We audited both the published SCOAP3 version (JHEP 07 (2026) 235) and arXiv:2512.13780v3 (15 Dec 2026, which corrects the Sec. 3.2 Regge scaling). Three discrepancies remain in both versions and are certified in `verify.py` (Section 3):
- **(D1) 1PM eikonal scale $b_0$ (Eqs. (3.10)–(3.12)):** Exact Fourier inversion of the 1PM eikonal amplitude with Weinberg stripping scale $\hat{\mathcal{E}}$ gives $b_0 = 2 e^{-\gamma_E}/\hat{\mathcal{E}}$, not $2/\mathcal{E}$. The $e^{-\gamma_E}$ factor reverses the sign of $G_0(a) = \int_a^\infty \frac{J_0(x)}{x}\,dx$: $G_0(2 e^{-\gamma_E}) = +0.151550396 \pm 5.3\times 10^{-10} > 0$, whereas $G_0(2) = -0.135296263 \pm 6.2\times 10^{-10} < 0$.
- **(D2) Factor of 2 in the $O(G_\varepsilon^2)$ pure-GR arc (Eqs. (7.4)–(7.5), App. C Eq. (C.3)):** As proved uniformly in $q$ by Theorem 2a, the $\lambda^2$ coefficient is $-16 C_\psi \lambda^2 = -\frac{1}{4\pi^2}(8\pi\lambda)^2 C_\psi$, not $-\frac{1}{2\pi^2}(8\pi\lambda)^2 C_\psi$ (furthermore, Eq. (C.3) writes $\log(t/u)$ inside the box term, introducing a spurious cut absent from $(L_s - L_t)^2 + \pi^2$ in Chang–Parra-Martinez 2025).
- **(D3) Inverted overall sign and scale typos in $a_0^{G c_2}$ (App. C Eq. (C.11)):** Both SCOAP3 and `v3` print Eq. (C.11) with an overall minus sign on all six terms relative to our exact CDR/unitarity-verified $a_0^{G c_2}(q)$ (at $q = M/2, \hat{\mathcal{E}} = \mu_{\overline{\mathrm{MS}}} = M$, our exact $a_0^{G c_2}/(G c_2 M^2/\pi) = +19.34170542 \pm 3.6\times 10^{-9} > 0$, confirmed by RG invariance against $c_3(\mu)$), omit a factor of $M^2$, drop hats on $\hat{\mathcal{E}}, \mu_{\overline{\mathrm{MS}}}$, and drop the square on $\mu_{\overline{\mathrm{MS}}}^2$.

---

## 4. Finite Regulator Removal and Exact Weber Three-Way Cancellation (Theorem 3)

To remove the IR regulator ($\delta \to 0^+$) at fixed $\varepsilon > 0$ with controlled $O(g)$ accuracy and no UV Regge ansatz, we split the smeared low-energy arc at an intermediate momentum transfer
$$q_* \equiv \varepsilon\, g^{-4} \qquad \bigl(\varepsilon \ll q_* \ll M,\;\; L_* \equiv \log\frac{q_*}{\varepsilon} = 4\log\frac{1}{g},\;\; g L_* = 4 g\log\frac{1}{g} \ll 1\bigr),$$
and decompose the low-energy smeared pure-GR integral into two matched regions:

1. **Perturbative region $q \in [q_*, M/\sqrt{3}]$:** On this window, the non-leading-log one-loop GR terms ($O(g^2 \log^2(M/q))$ and $O(g^2 \log(M/q))$) integrate to $O(g^2 \log^3(1/g)) \ll g$, which is subleading to $O(g)$. In the leading-log $1/q^2$ term, the $\varepsilon$-RG running between momentum transfer $q$ and resolution $\varepsilon$ carries the exact $q$-dependent exponent $2 G s \log(q/\varepsilon)$, yielding the $1/q^2$ arc integrand $\frac{8\pi G}{q^2}\bigl[1 - \frac{2}{\pi}\mathrm{Si}(2 G M^2 \log(q/\varepsilon))\bigr]$. Separating $\psi(q) = \frac{C_\psi}{M^2} q + \bigl(\psi(q) - \frac{C_\psi}{M^2} q\bigr)$ and $E_\lambda(q) = E_\lambda(0) + (E_\lambda(q) - E_\lambda(0))$, the singular $1/q$ part integrates directly via the substitution $\tau = g\log(q/\varepsilon)$:
   $$\int_{q_*}^{M/\sqrt{3}} \frac{C_\psi q}{M^2}\cdot \frac{8\pi G}{q^2}\left[1 - \frac{2}{\pi}\mathrm{Si}\!\left(2 G M^2 \log\frac{q}{\varepsilon}\right)\right] dq = C_\psi \int_{g L_*}^{g(\log(M/\varepsilon) - \frac{1}{2}\log 3)} \Bigl[8\pi - 16\,\mathrm{Si}(2\tau)\Bigr] d\tau = C_\psi\Bigl[F_{\mathrm{LL}}\!\bigl(\lambda - \tfrac{1}{2}g\log 3\bigr) - F_{\mathrm{LL}}(g L_*)\Bigr].$$
   Expanding $F_{\mathrm{LL}}(\lambda - \frac{1}{2}g\log 3) = F_{\mathrm{LL}}(\lambda) - \frac{1}{2} g (\log 3) F_{\mathrm{LL}}'(\lambda) + \mathcal{O}(g^2)$ and adding the UV-finite $O(g)$ remainder integrals over $u = \sqrt{3}\,q/M \in [0, 1]$ gives
   $$\mathcal{I}_{\mathrm{pert}}(q_*) = C_\psi\bigl[F_{\mathrm{LL}}(\lambda) - F_{\mathrm{LL}}(g L_*)\bigr] + g\Bigl[C_\psi\bigl(c_g - \tfrac{1}{2}\log 3\bigr) F_{\mathrm{LL}}'(\lambda) + J_{\mathrm{NLL}}^{\mathrm{GR}}[\psi](\lambda)\Bigr] + \mathcal{O}\bigl(g^2\log^3(1/g)\bigr),$$
   where the exact functional constants are
   $$c_g \equiv \frac{1}{h(0)}\int_0^1 \frac{h(u) - h(0)}{u}\,du = \frac{1}{c_0}\sum_{k=1}^{\deg h} \frac{c_k}{k} \in \mathbb{Q}, \qquad J_{\mathrm{NLL}}^{\mathrm{GR}}[\psi](\lambda) \equiv 24\pi\int_0^1 g(u)\,\frac{E_\lambda(u/\sqrt{3}) - E_\lambda(0)}{u^2}\,du.$$

2. **Deep-IR eikonal region $q \in (0, q_*]$ (Theorem 3 — Exact Weber Three-Way Cancellation):**
   For $q \in (0, q_*]$ and $s \in (0, M^2]$ (impact parameters $b \gtrsim 1/q_* \gg 1/M$, where the 2PM phase $\chi_2 \sim G^2 s^{3/2}/b \le g^2 M q_* \ll g^2$ is negligible), the Weinberg-stripped 1PM eikonal amplitude is
   $$\mathcal{M}_\varepsilon^{\mathrm{eik}}(s, q) = -2 i s \int_0^\infty 2\pi b\,db\, J_0(q b)\left[\left(\frac{b}{b_0}\right)^{-2 i G s} - 1\right], \qquad b_0 = \frac{2 e^{-\gamma_E}}{\varepsilon}.$$
   Because the 1PM eikonal amplitude satisfies the twice-subtracted dispersion relation identically on $(0, \infty)$ (Section 5.2 of Chang–Parra-Martinez 2025), its low-energy arc equals the high-energy dispersive integral $\frac{2}{\pi}\int_{M^2}^{\infty} \frac{ds}{s^3}\,\mathrm{Im}\,\mathcal{M}_\varepsilon^{\mathrm{eik}}(s, q)$. Applying $\int_0^{q_*} \psi(q)\,dq = \frac{C_\psi}{M^2}\int_0^{q_*} q\,dq + \mathcal{O}(q_*^3/M^3)$ and interchanging the $q$- and $b$-integrals using $\int_0^{q_*} q J_0(q b)\,dq = \frac{q_*}{b} J_1(q_* b)$ gives
   $$\mathcal{I}_{\mathrm{IR}}(q_*) = \frac{C_\psi}{M^2}\cdot \frac{2}{\pi}\int_{M^2}^{\infty} \frac{ds}{s^3}\,(4\pi s)\,\mathrm{Re}\int_0^\infty \frac{q_*}{b} J_1(q_* b)\left[1 - \left(\frac{b}{b_0}\right)^{-2 i G s}\right] b\,db + \mathcal{O}\!\left(\frac{g}{\log^2(1/g)}\right).$$
   Substituting $w = q_* b$ and evaluating the inner integral in closed form via Weber's integral (valid for $-\frac{3}{2} < \mathrm{Re}\,\nu < \frac{1}{2}$ and analytically continued to $\nu = -2 i G s$),
   $$\int_0^\infty J_1(w)\, w^{-2 i G s}\,dw = 2^{-2 i G s}\,\frac{\Gamma(1 - i G s)}{\Gamma(1 + i G s)}, \qquad \int_0^\infty J_1(w)\,dw = 1,$$
   all three prefactors combine as
   $$(q_* b_0)^{2 i G s}\,2^{-2 i G s}\,\frac{\Gamma(1 - i G s)}{\Gamma(1 + i G s)} = \left(\frac{q_*}{\varepsilon}\right)^{2 i G s}\,\underbrace{2^{2 i G s}\,2^{-2 i G s}}_{=\,1}\,\underbrace{e^{-2 i\gamma_E G s}\,\frac{\Gamma(1 - i G s)}{\Gamma(1 + i G s)}}_{=\,\exp(-2 i \zeta(3)(G s)^3/3 + \mathcal{O}((Gs)^5))}.$$
   Both the factor of $2$ and the Euler–Mascheroni phase $e^{-2 i\gamma_E G s}$ cancel identically (verified symbolically in `verify.py` Section 4: $\log\frac{\Gamma(1+iu)}{\Gamma(1-iu)} + 2 i\gamma_E u = +\frac{2 i \zeta(3)}{3} u^3 + \mathcal{O}(u^5)$). On the contributing region $G s L_* \lesssim \mathcal{O}(1)$ we have $G s \lesssim 1/L_* = (4\log(1/g))^{-1}$, so the cubic phase error $(G s)^3$ produces an $O(g/\log^2(1/g))$ correction, giving
   $$\mathcal{I}_{\mathrm{IR}}(q_*) = \frac{8 C_\psi}{M^2}\int_{M^2}^{\infty} \frac{ds}{s^2}\Bigl[1 - \cos(2 G s L_*)\Bigr] + \mathcal{O}\!\left(\frac{g}{\log^2(1/g)}\right) = 16 C_\psi (g L_*)\int_{2 g L_*}^{\infty} \frac{1 - \cos v}{v^2}\,dv + \mathcal{O}\!\left(\frac{g}{\log^2(1/g)}\right),$$
   where $v = 2 G s L_*$. Integrating by parts once yields the exact identity (checked symbolically to zero residual in `verify.py` Section 4)
   $$16 x \int_{2 x}^{\infty} \frac{1 - \cos v}{v^2}\,dv = 16 x\!\left(\frac{\pi}{2} - \mathrm{Si}(2 x) + \frac{1 - \cos(2 x)}{2 x}\right) \equiv 8\pi x + 16\sin^2 x - 16 x\,\mathrm{Si}(2 x) = F_{\mathrm{LL}}(x),$$
   and hence
   $$\mathcal{I}_{\mathrm{IR}}(q_*) = +C_\psi F_{\mathrm{LL}}(g L_*) + \mathcal{O}\!\left(\frac{g}{\log^2(1/g)}\right).$$
   Summing $\mathcal{I}_{\mathrm{pert}}(q_*)$ and $\mathcal{I}_{\mathrm{IR}}(q_*)$, the $q_*$-dependent term $-C_\psi F_{\mathrm{LL}}(g L_*)$ cancels $+C_\psi F_{\mathrm{LL}}(g L_*)$ identically with zero $O(g)$ constant shift, leaving a finite, regulator-independent, $q_*$-independent sum rule through order $O(g)$. Truncating impact parameters at $b_1 = M^{-1} e^{2\eta/\sqrt{g}} \gg 1/q_*$ introduces at most $O(1/\sqrt{q_* b_1}) = O(e^{-\eta/\sqrt{g}})$ error, nonperturbatively smaller than every power of $g$, while 2PM graviton-loop corrections on $b \gtrsim 1/q_*$ are $O(g/\log^2(1/g)) = o(g)$.

---

## 5. Self-Contained All-Spin Three-Region and $F$-Perturbation Certification (Theorem 4)

For any exact-rational polynomial $h(u) = \sum_{j=0}^{m} d_j \binom{m}{j} u^j (1-u)^{m+4-j} = \sum_{k=0}^{m+4} c_k u^k$ (so $g(u) = u h(u)$ vanishes to fourth order at $u = 1$: $h^{(r)}(1) = 0$ for $r = 0,1,2,3$), define the tree-level partial-wave kernel and its $F$-perturbed counterpart for even $\ell \ge 0$ and $x = M^2/s \in (0, 1]$:
$$P_\ell(x) \equiv \int_0^1 u h(u)\,(2 + x u^2)\, P_\ell(z(x, u))\,du, \qquad \widetilde{P}_\ell(x; g) \equiv \int_0^1 u h(u)\,(2 + x u^2)\, e^{A_g(x, u)}\, P_\ell(z(x, u))\,du,$$
where $z(x, u) = \sqrt{\frac{3 - 3 x u^2}{3 + x u^2}} \in [0, 1]$, $y(x, u) = \frac{1 - z(x, u)}{2} \in [0, \frac{1}{2}]$, $A_g(x, u) = \frac{g}{\pi x} F(y(x, u))$, and we define the impact-parameter variables
$$\nu \equiv \ell + \frac{1}{2}, \qquad \beta \equiv \frac{2}{\sqrt{3}}\,\sqrt{x}\,\nu, \qquad \tilde{\beta} \equiv \nu\,\theta_{\max}(x), \qquad \theta_{\max}(x) \equiv \arcsin\sqrt{\frac{4 x}{3 + x}} \in \left(0, \frac{\pi}{2}\right].$$
Our goal is to prove unconditionally that $\widetilde{P}_\ell(x; g) \ge 0$ for **all** even $\ell \ge 0$, **all** $x \in [x_*, 1]$ ($x_* = e^{-\eta/\sqrt{g}}$), and **all** $g \in (0, g_0]$.

### 5.1 Self-Contained Legendre, Bessel, and Volterra–Hilb Inequalities

1. **Sharp Sonin–Pólya Legendre and Bessel bounds:** For $y_\ell(\theta) \equiv \sqrt{\sin\theta}\, P_\ell(\cos\theta)$ on $(0, \pi)$, Legendre's equation gives $y_\ell''(\theta) + \bigl(\nu^2 + \frac{1}{4\sin^2\theta}\bigr) y_\ell(\theta) = 0$. The Sonin–Pólya energy $E_\ell(\theta) \equiv y_\ell(\theta)^2 + \bigl(\nu^2 + \frac{1}{4\sin^2\theta}\bigr)^{-1} y_\ell'(\theta)^2$ satisfies $E_\ell'(\theta) = \frac{\cos\theta}{2\sin^3\theta}\bigl(\nu^2 + \frac{1}{4\sin^2\theta}\bigr)^{-2} y_\ell'(\theta)^2$, which is $\ge 0$ on $(0, \pi/2]$ and $\le 0$ on $[\pi/2, \pi)$. Hence $E_\ell(\theta)$ attains its global maximum at $\theta = \pi/2$. For even $\ell = 2m$, $P_{2m}'(0) = 0$ and $P_{2m}(0) = (-1)^m \frac{(2m-1)!!}{(2m)!!}$, so $E_{2m}(\pi/2) = P_{2m}(0)^2$. By the exact algebraic identity (verified in `verify.py` Section 5)
   $$(4 m + 5)(2 m + 1)^2 - (4 m + 1)(2 m + 2)^2 = 1 > 0,$$
   the sequence $(4m+1) P_{2m}(0)^2$ increases strictly to its Wallis limit $4/\pi$, proving
   $$\sqrt{\sin\theta}\,|P_\ell(\cos\theta)| \le \sqrt{\frac{2}{\pi\nu}} \qquad \forall \ell \in 2\mathbb{Z}_{\ge 0},\;\; \forall \theta \in (0, \pi).$$
   Taking the Hilb scaling limit $\theta = r/\nu$, $\nu \to \infty$ yields $\sqrt{r}\,|J_0(r)| \le \sqrt{2/\pi}$ for all $r > 0$.
2. **Exact inequality $\tilde{\beta}(x) \ge \beta(x)$ on $(0, 1]$:** Writing $u = \frac{2}{\sqrt{3}}\sqrt{x} \in (0, \frac{2}{\sqrt{3}}]$ ($w = u^2 \in (0, \frac{4}{3}]$), we need $\sin u \le \sqrt{\frac{4 x}{3 + x}} = \frac{2 u}{\sqrt{4 + u^2}}$. By alternating Taylor series, $0 < \frac{\sin u}{u} \le 1 - \frac{w}{6} + \frac{w^2}{120}$, and exact algebra (verified in `verify.py` Section 5) gives
   $$14400\left[(4 + w)\!\left(1 - \frac{w}{6} + \frac{w^2}{120}\right)^2 - 4\right] = w(-4800 - 2240 w + 480 w^2 - 36 w^3 + w^4) < 0 \qquad \forall w \in \left(0, \frac{4}{3}\right].$$
3. **Volterra–Hilb error bounds on $\theta \in [0, \theta_{\max}(x_0)]$ ($x_0 \le 1/8$):** Define the Hilb residual $W(\theta) \equiv \sqrt{\frac{\sin\theta}{\theta}}\, P_\ell(\cos\theta) - J_0(\nu\theta)$, so that $\sqrt{\theta}\, W(\theta) = y_\ell(\theta) - \sqrt{\theta}\, J_0(\nu\theta)$. Subtracting $(\sqrt{\theta} J_0(\nu\theta))'' + \bigl(\nu^2 + \frac{1}{4\theta^2}\bigr)(\sqrt{\theta} J_0(\nu\theta)) = 0$ from Legendre's equation gives the exact inhomogeneous ODE
   $$(\sqrt{\theta}\, W)'' + \left(\nu^2 + \frac{1}{4\theta^2}\right)(\sqrt{\theta}\, W) = \left(\frac{1}{4\theta^2} - \frac{1}{4\sin^2\theta}\right) y_\ell(\theta).$$
   Variation of parameters with the Bessel Green's function $G_\nu(\theta, \tau) = \frac{\pi}{2}\sqrt{\theta\tau}[J_0(\nu\theta) Y_0(\nu\tau) - Y_0(\nu\theta) J_0(\nu\tau)]$ ($0 < \tau \le \theta$) yields
   $$W(\theta) = \frac{1}{\sqrt{\theta}}\int_0^\theta G_\nu(\theta, \tau)\left(\frac{1}{4\tau^2} - \frac{1}{4\sin^2\tau}\right) y_\ell(\tau)\,d\tau.$$
   On $[0, \theta_{\max}(x_0)]$ with $x_0 \le 1/8$ ($\theta_{\max}(1/8) = \arcsin(2/5) \approx 0.4115$), the potential $q(\tau) \equiv \frac{1}{\sin^2\tau} - \frac{1}{\tau^2}$ is positive and strictly increasing (since $q'(\tau) = \frac{2(\sin^3\tau - \tau^3\cos\tau)}{\tau^3\sin^3\tau} > 0$), with certified ceiling $q(\theta_{\max}(1/8)) = \frac{25}{4} - \frac{1}{\arcsin^2(2/5)} \approx 0.34478$. Applying the two Bessel Green's function bounds $|G_\nu(\theta, \tau)| \le 1/\nu$ (paired with Sonin–Pólya $|y_\ell(\tau)| \le \sqrt{2/(\pi\nu)}$) and $|G_\nu(\theta, \tau)| \le \sqrt{\theta\tau}\log(\theta/\tau)$ (paired with $|y_\ell(\tau)| \le \sqrt{\tau}$) yields simultaneously, for all $\theta = s\theta_{\max} \in [0, \theta_{\max}(x_0)]$ ($s \in [0, 1]$, $a = \theta_{\max}^2 \le a_0$, $\tilde{\beta} = \nu\theta_{\max}$):
   $$\left|\sqrt{\frac{\sin\theta}{\theta}}\, P_\ell(\cos\theta) - J_0(\nu\theta)\right| \le \min\!\left(\frac{q(\theta_{\max})}{16}\,\theta^2,\;\; \frac{q(\theta_{\max})}{4}\sqrt{\frac{2}{\pi}}\,\frac{\sqrt{\theta}}{\nu^{3/2}}\right) \le \min\!\left(\frac{a_0}{2},\;\; \frac{a_0}{14\,\tilde{\beta}^{3/2}}\right)\sqrt{s},$$
   where $\frac{q(\theta_{\max}(1/8))}{4}\sqrt{\frac{2}{\pi}} = 0.068804\ldots < \frac{1}{14} < \frac{1}{6}$ is certified in `verify.py` Section 5 (and $s^2 \le \sqrt{s}$ on $[0, 1]$ with $\frac{q}{16} < 0.022 < \frac{1}{2}$). Integrating against $s\,|M(s; a)|$ with $c_V \equiv \int_0^1 s^{3/2}|M(s; a)|\,ds$ yields the Volterra–Hilb error envelope $\min\bigl(\frac{a_0}{2} c_V,\, \frac{a_0}{14\tilde{\beta}^{3/2}} c_V\bigr)$, which is strictly bounded by the conservative envelope $\min\bigl(\frac{a_0}{2} c_V,\, \frac{a_0}{6\tilde{\beta}^{3/2}} c_V\bigr)$ implemented in `verify.py`.

### 5.2 Three-Region Tree-Level Certification with Strict Margin $1/2$

We certify the strict lower bound $(1 + \beta^3) P_\ell(x) \ge \frac{1}{2}$ for all even $\ell \ge 2$ and all $x \in (0, 1]$ by partitioning the $(\ell, x)$ domain into three overlapping regions with exact rational boundaries:

- **Region II (High impact parameter $\beta \ge \beta_0$):** Changing variables to $z = \sqrt{\frac{3 - 3 x u^2}{3 + x u^2}} \in [z_{\min}, 1]$ ($z_{\min} = \sqrt{\frac{3-3x}{3+x}}$) writes $P_\ell(x) = \int_{z_{\min}}^{1} \Phi(z; x) P_\ell(z)\,dz$, where $\Phi(z; x) = \frac{1}{x} f_w(z) h(u(z; x))$ vanishes to fourth order at $z = z_{\min}$ (since $h^{(r)}(1) = 0$ for $r = 0,1,2,3$) and behaves near $z = 1$ as $u \sim \sqrt{\frac{3(1-z)}{2 x}}$, so $h(u) = c_0 + c_1 u + c_2 u^2 + O(u^3)$ has a square-root singularity $\sqrt{1-z}$ proportional to $c_1 = h'(0) < 0$. Using the exact integral $\int_{-1}^{1} \sqrt{1-z}\,P_\ell(z)\,dz = -\frac{4\sqrt{2}}{(2\ell-1)(2\ell+1)(2\ell+3)}$, the exact leading asymptotic of $\beta^3 P_\ell(x)$ as $\beta \to \infty$ is $-2 h'(0) = -2 c_1 > 0$ (strictly bounded below by $-2 h'(0)$ for all $\ell \ge 1$ since $\frac{(2\ell+1)^2}{(2\ell-1)(2\ell+3)} > 1$). Applying the self-adjoint Legendre Sturm–Liouville operator $\mathcal{L}_z = -\partial_z[(1-z^2)\partial_z]$ ($\mathcal{L}_z P_\ell = \lambda_\ell P_\ell$, $\lambda_\ell = \ell(\ell+1)$) twice by parts—splitting off the exact leading term $c_0 + c_1 u + c_2 u^2$ on $u \in [0, 1/2]$ and using the exact rational polynomial identity $\mathcal{L}_z^2 \Phi = \frac{1}{x^2 u^5} \sum_{k=0}^{4} \frac{C_k(z^2)}{(z^2+3)^9} u^k h^{(k)}(u)$ on $u \in [1/2, 1]$ (derived symbolically in `verify.py` Section 5)—produces
  $$\beta^3 P_\ell(x) \ge -2 h'(0) - \frac{16}{9}\,\frac{K_1 + K_2}{\beta^{3/2}} \ge 2\left(-h'(0) - \frac{K_1 + K_2}{\beta^{3/2}}\right),$$
  where all boundary terms at $z = z_{\min}$ vanish identically by $C^3$ vanishing at $u = 1$, and $K_1, K_2$ are certified via `arb` interval arithmetic over $(x, u) \in [0, 1] \times [0, 1]$. Choosing the smallest integer $\beta_0$ such that $-h'(0) - (K_1 + K_2)/\beta_0^{3/2} > 1$ (conservatively dropping a factor of $2$ and $8/9$) certifies $(1 + \beta^3) P_\ell(x) > 2 > \frac{1}{2}$ for all $\beta \ge \beta_0$ and all $x \in (0, 1]$.

- **Region Ib (Small $x \in (0, x_0]$, bounded $\tilde{\beta} \le \tilde{\beta}_0$, 2-tier split at $b_{\mathrm{split}}$):** Substituting $z = \cos(s\theta_{\max})$ with $s \in [0, 1]$ and $a \equiv \theta_{\max}^2 \in (0, a_0]$ maps $P_\ell(x)$ to
  $$P_\ell(x) = \int_0^1 s\, M(s; a)\, \sqrt{\frac{\sin(s\theta_{\max})}{s\theta_{\max}}}\, P_\ell(\cos(s\theta_{\max}))\,ds,$$
  where $M(s; a)$ incorporates the inverse Jacobian factor $\sqrt{\frac{s\theta_{\max}}{\sin(s\theta_{\max})}}$, is analytic in $a$ at $a = 0$, and has the exact Taylor expansion $M(s; a) = 2 h(s) + a\, h_1(s) + \frac{a^2}{2} M_{aa}(s; \xi)$ with
  $$h_1(s) = \frac{1}{12}\bigl[(2 + 7 s^2) h(s) + s(1 - s^2) h'(s)\bigr].$$
  Applying the Volterra–Hilb bounds from Section 5.1 separates $P_\ell(x) = P_{\mathrm{eik}}(\tilde{\beta}) + a\, P^{(1)}(\tilde{\beta}) + R_{\mathrm{Ib}}$, where $P_{\mathrm{eik}}(\tilde{\beta}) = 2\int_0^1 s h(s) J_0(\tilde{\beta} s)\,ds$ and $P^{(1)}(\tilde{\beta}) = \int_0^1 s h_1(s) J_0(\tilde{\beta} s)\,ds$ are evaluated with certified power series and remainder bounds, and $|R_{\mathrm{Ib}}|$ is bounded uniformly on $[0, a_0]$ using exact $(s, a)$-jet arithmetic (`aj_*`) for $M$, $\partial_a^2 M$, and one Bessel-Laplacian integration by parts for the $O(a^2/\tilde{\beta}^{5/2})$ large-$\tilde{\beta}$ envelope (`a0^2 * cdG_2 / ba^{5/2}`). Using a two-tier threshold $(x_{0,\mathrm{lo}}, x_{0,\mathrm{hi}})$ split at $\tilde{\beta} = b_{\mathrm{split}}$ keeps both the Region Ib box count and the Region Ia spin ceiling $\ell_{\max}$ compact.

- **Region Ia (Remaining finite box $x \in [x_0, 1]$, $2 \le \ell \le \ell_{\max}$):** Because $\beta = \frac{2}{\sqrt{3}}\sqrt{x}(\ell+\frac{1}{2}) < \beta_0$ and $x \ge x_0$, only finitely many even spins $\ell \le \ell_{\max}$ lie in Region Ia. Differentiating under the integral sign with respect to $\log x$ gives the exact identity (verified symbolically in `verify.py`)
  $$x\partial_x P_\ell(x) = \int_0^1 u\, f_1(u)\,(2 + x u^2)\, P_\ell(z(x, u))\,du, \qquad f_1(u) \equiv -\frac{1}{2 u}\partial_u\bigl(u^2 h(u)\bigr) = -\sum_k \frac{k+2}{2} c_k u^k,$$
  and iterating once gives $x\partial_x(x\partial_x P_\ell(x))$ with $f_2(u) = \sum_k \frac{(k+2)^2}{4} c_k u^k$. Bounding $|(x\partial_x)^2 P_\ell(x)| \le \min(M_2, L_2/\beta^{3/2})$ via a single Sturm–Liouville integration by parts (`cert_lip_1ibp_tight`) enables adaptive Taylor-1 bisection in $\log x$, evaluating $P_\ell(x_m) + i\, x_m\partial_x P_\ell(x_m)$ in a single complex `acb.integral` call with adaptive precision (`96/128/160` bits) and certifying $(1+\beta^3) P_\ell(x) \ge \frac{1}{2}$ across every subinterval.

### 5.3 Certified $F$-Perturbation on $x \in [x_*, 1]$ and $\ell = 0$ Boundary-Layer Positivity

Set $\Delta P_\ell(x; g) \equiv \widetilde{P}_\ell(x; g) - P_\ell(x) = \int_0^1 u h(u)(2 + x u^2)\bigl(e^{A_g(x, u)} - 1\bigr) P_\ell(z(x, u))\,du$ on $x \in [x_*, 1]$ ($x_* = e^{-\eta/\sqrt{g}}$), $g \in (0, g_0]$.
1. **Uniform bound on $A_g(x, u)$:** Because $\frac{d}{dy}\bigl[y(\log^2(1/y) + 1)\bigr] = \bigl(\log(1/y) - 1\bigr)^2 \ge 0$ on $(0, 1]$, the envelope $y(L_y^2 + 1)$ is monotonically increasing in $y$. Since $y(x, u) \le \frac{2}{3} x u^2 \le \frac{2}{3} x$ for all $(x, u) \in [x_*, 1] \times [0, 1]$ and $\log\frac{3}{2 x} = \log\frac{3}{2} + \log\frac{1}{x} \le \log\frac{3}{2} + \frac{\eta}{\sqrt{g}}$ implies $\log^2\frac{3}{2x} \le 2\log^2\frac{3}{2} + \frac{2\eta^2}{g}$, the certified bound $|F(y)| \le B_0 y(L_y^2 + 1)$ yields
   $$|A_g(x, u)| \le \frac{g B_0}{\pi x}\cdot \frac{2}{3} x\left(\log^2\frac{3}{2 x} + 1\right) \le A_{\max} \equiv \frac{2 B_0}{3\pi}\left[2\eta^2 + g_0\left(2\log^2\frac{3}{2} + 1\right)\right],$$
   matching `verify.py` verbatim, while $A_g(x, u) = O(g u^2 \log^2(1/(x u^2)))$ vanishes quadratically (up to logs) as $u \to 0^+$.
2. **Regime A ($\beta \le \beta_F$):** Since $|e^{A} - 1| \le e^{A_{\max}}|A|$ and $|P_\ell(z)| \le 1$,
   $$(1 + \beta^3)|\Delta P_\ell(x; g)| \le (1 + \beta_F^3)\cdot 3\|g\|_{L^1}\, e^{A_{\max}} A_{\max} \equiv \mathrm{err}_A < \frac{1}{2}.$$
3. **Regime B ($\beta > \beta_F$):** Transforming to $z \in [z_{\min}, 1]$ ($t \equiv 1 - z = 2 y$) writes $\Delta P_\ell(x; g) = \int_{z_{\min}}^{1} W(z; x)\,\phi(z; x)\,P_\ell(z)\,dz$, where $W(z; x) = \frac{1}{x} f_w(z) h(u(z; x))$ and $\phi(z; x) = e^{A_g(x, u(z))} - 1$. Performing a first Sturm–Liouville integration by parts over $[z_{\min}, 1]$ (all boundary terms vanish identically because $h^{(r)}(1) = 0$ for $r \le 3$ at $z = z_{\min}$, while $1 - z^2 = O(t)$ and $\phi = O(t\log^2 t)$ at $z = 1$) gives $\lambda_\ell \Delta P_\ell = \int_{z_{\min}}^{1} \mathcal{L}_z(W\phi)\,P_\ell(z)\,dz$. We then split at $y_0 \equiv 1/\lambda_\ell$, i.e., $t_0 \equiv 2 y_0 = 2/\lambda_\ell$ and $z_0 \equiv 1 - t_0 = 1 - 2/\lambda_\ell$:
   - On the **tip** $[z_0, 1]$ ($t \in [0, 2/\lambda_\ell]$), direct integration with $|P_\ell(z)| \le 1$, the exact symbolic Leibniz table `T_L1`, and the Faà di Bruno derivative constants $C_\phi^{(0..4)}$ (computed from the certified $B_0, \dots, B_4$ bounds via $Q_1, Q_2$ in `verify.py`) yields the tip bound $B_{\mathrm{tip}}$.
   - On the **bulk** $[z_{\min}, z_0]$, a second Sturm–Liouville integration by parts produces (i) boundary terms at $z = z_0$ bounded via `T_Ld` and `T_L1` ($B_{\mathrm{bdry}}$), and (ii) the bulk integral $\lambda_\ell^{-1}\int_{z_{\min}}^{z_0} \mathcal{L}_z^2(W\phi)\,P_\ell(z)\,dz$ bounded via `T_L2`, $C_\phi^{(0..4)}$, and the Sonin–Pólya envelope $\sqrt{\sin\theta}|P_\ell| \le \sqrt{2/(\pi\nu)}$, separated into $i=0$ ($B_{\mathrm{bulk},0}$) and $i \ge 1$ ($B_{\mathrm{bulk},1}$) derivative orders of $W$.
   Combining all four pieces yields $(1 + \beta^3)|\Delta P_\ell(x; g)| \le (1 + \beta_F^{-3})(B_{\mathrm{tip}} + B_{\mathrm{bdry}} + B_{\mathrm{bulk},0} + B_{\mathrm{bulk},1}) \equiv \mathrm{err}_B < \frac{1}{2}$ uniformly for all $\beta > \beta_F$, $x \in [x_*, 1]$, and $g \in (0, g_0]$.
4. **$\ell = 0$ positivity:**
   - For $I_2 \ge 0$ (`F1_h60` with $I_2 = 0$ and `F4_h600` with $I_2 = 11/20$), $P_0(x) = 2 + x I_2 \ge 2$ on $[0, 1]$, while $|\Delta P_0(x; g)| \le \mathrm{err}_A < \frac{1}{2}$, so $\widetilde{P}_0(x; g) > \frac{3}{2} > 0$ on all of $[x_*, 1]$.
   - For $I_2 = -2$ (`F2_opt`), $P_0(x) = 2(1-x)$ vanishes at $x = 1$. On $[x_*, \frac{99}{100}]$, $P_0(x) \ge \frac{1}{50}$, while $|\Delta P_0(x; g)| \le 3\|g\|_{L^1} e^{A_{\max}} A_{\max} \ll \frac{1}{50}$. On $[\frac{99}{100}, 1]$, `verify.py` explicitly certifies $F_{\sup} \equiv \sup_{y\in[0,1/2]} |F(y)| \le 0.144935 < \frac{1}{5}$ (and passes the certified `B_bounds` with $B_0 \le 5/2$, $B_1 \le 5$ directly into `cert_F2_ell0`), so $|A_g(x, u)| \le g A_1^{\mathrm{c}}$ with $A_1^{\mathrm{c}} \equiv F_{\sup}/(\frac{99}{100}\pi)$ and expanding $e^{A_g} - 1 \ge A_g - \frac{1}{2} e^{A_1} A_1^2$ gives
     $$\widetilde{P}_0(x; g) \ge \frac{g}{\pi x}\,\gamma_F(x) - \frac{3}{2}\|g\|_{L^1} e^{g_0 A_1^{\mathrm{c}}}\,(A_1^{\mathrm{c}})^2 g^2.$$
     Evaluating $\gamma_F(x)$ on a 32-point grid across $[\frac{99}{100}, 1]$ and bounding $|\gamma_F'(x)| \le M_\gamma$ in `arb` (using the exact $u = \sin\theta$ substitution to cancel the $z(1, 1) = 0$ square-root singularity of $\partial_x y$) certifies $\min_{x\in[99/100, 1]} \gamma_F(x) \ge 0.428016 > \frac{1}{3}$, so the positive $O(g)$ term exceeds the $O(g^2)$ remainder by more than $10^3\times$ for all $g \in (0, g_0]$.

---

## 6. Certified Functionals, Conditional NLL Bounds (Theorem 5), UV Benchmarks, and Bibliography

### 6.1 Exact-Rational Bernstein Functionals and Certification Summary

All three certified functionals lie in the exact-rational $(1-u)^4$ Bernstein basis $h(u) = \sum_{j=0}^{m} d_j \binom{m}{j} u^j (1-u)^{m+4-j}$ ($g(u) = u h(u)$, $I_0 = 1$, $h^{(r)}(1) = 0$ for $r = 0,1,2,3$):
- **`F1_h60` ($I_2 = 0$, pure $c_2$ lower bound):**
  $$d = \left(28,\; 38,\; 69,\; -14,\; 362,\; -\frac{3481}{2}\right), \qquad C_\psi = 84, \qquad -h'(0) = 62.$$
- **`F2_opt` ($I_2 = -2$, sharp $c_3 M^2 \le 3 c_2$ upper bound):**
  $$d = \left(209,\; \frac{2567}{10},\; \frac{1817}{4},\; -\frac{4989}{8},\; \frac{4519}{4},\; \frac{981629}{320},\; -\frac{6073197}{160}\right), \qquad C_\psi = 627, \qquad -h'(0) = \frac{2749}{5}.$$
- **`F4_h600` ($I_2 = \frac{11}{20}$, $c_3 M^2 \ge -\frac{120}{11} c_2$ lower bound):**
  $$d = \left(\frac{707}{5},\; \frac{678}{5},\; \frac{252}{5},\; -\frac{4927}{10},\; \frac{4754}{5},\; -9545,\; \frac{169492}{5}\right), \qquad C_\psi = \frac{2121}{5} = 424.2, \qquad -h'(0) = \frac{3002}{5}.$$
- **Obstruction (O3) witness `F2_bad` ($I_2 = -2$, tree-certified all even $\ell \ge 0$, fails $\widetilde{P}_0(1; g) \ge 0$ at $O(g)$):**
  $$d = \left(2000,\; -387,\; -2000,\; -\frac{5325}{4},\; 2003\right), \qquad C_\psi = 6000, \qquad -h'(0) = 17548, \qquad \gamma_F(1) = -0.514146 \pm 4\times 10^{-7} < -\frac{1}{2},$$
  fully certified tree-level positive ($\beta_0 = 42$, Region Ib `60` boxes $\min 0.59254$, Region Ia $\ell \le 102$ / `447` evals $\min 1.6963$, $P_0(x) = 2(1-x) \ge 0$), with certified $O(g^2)$ remainder guaranteeing $\widetilde{P}_0(1; g) < 0$ for all $g \in (0, 10^{-5}]$.

**Theorem 4 (Unconditional All-Spin Perturbed Kernel Certification).** *For each of `F1_h60`, `F2_opt`, and `F4_h600`, `verify.py` certifies in exact rational and `arb`/`acb` ball arithmetic that $\widetilde{P}_\ell(x; g) > 0$ for all even $\ell \ge 0$, all $x \in [e^{-\eta/\sqrt{g}}, 1]$, and all $g \in (0, g_0]$, with the exact parameters below:*

| Functional | $I_2$ | $C_\psi$ | $\beta_0$ | Region Ib boxes ($\min$) | Region Ia ($\ell_{\max}$, evals, $\min$) | $(\eta, g_0)$ | $\mathrm{err}_A,\; \mathrm{err}_B$ ($< 1/2$) | $\ell = 0$ check |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | --- |
| `F1_h60` | $0$ | $84$ | $70$ | $304$ ($0.53198$) | $\ell \le 170$, $2108$ ($0.50991$) | $(1/2000,\, 10^{-9})$ | $0.2947,\; 0.2837$ | $P_0 \ge 2 > \mathrm{err}_A$ |
| `F2_opt` | $-2$ | $627$ | $106$ | $528$ ($0.59121$) | $\ell \le 316$, $9032$ ($0.50705$) | $(1/10000,\, 10^{-10})$ | $0.1878,\; 0.2089$ | $\min_{[0.99,1]}\gamma_F \ge 0.428016 > 1/3$ |
| `F4_h600` | $11/20$ | $424.2$ | $86$ | $422$ ($0.96465$) | $\ell \le 234$, $11664$ ($0.50197$) | $(1/12000,\, 10^{-10})$ | $0.1975,\; 0.3448$ | $P_0 \ge 2 > \mathrm{err}_A$ |

### 6.2 Conditional Master NLL Inequality and Corollaries (Theorem 5)

Combining Theorems 1–4 with Hypotheses H1–H5 gives the conditional finite-resolution dispersion inequality valid through first subleading order in $g = G M^2$ at fixed $\lambda = G M^2 \log(M/\varepsilon) \in [0, \lambda_0)$:

**Theorem 5 (Conditional All-$\lambda$ NLL Master Inequality).** *Assume Hypotheses H1–H5 hold for a shift-symmetric scalar coupled to 4D Einstein gravity with heavy threshold $M$ and resolution $\varepsilon$, and fix any certified functional $\psi$ from Theorem 4 with parameters $(\eta, g_0)$. Then for every $\lambda \in [0, \lambda_0)$ ($\lambda_0 \in (0.9632, 0.9633)$) and $g \in (0, g_0]$,*
$$2 c_2 M^4 K_{c_2}[\psi](\lambda) + c_3 M^6 K_{c_3}[\psi](\lambda) + C_\psi F_{\mathrm{LL}}(\lambda) + g\Bigl[C_\psi\bigl(c_g - \tfrac{1}{2}\log 3\bigr) F_{\mathrm{LL}}'(\lambda) + J_{\mathrm{NLL}}^{\mathrm{GR}}[\psi](\lambda)\Bigr] + \mathcal{A}_{G c_2}^{\mathrm{fin}}[\psi] + \mathcal{A}_{G c_3}^{\mathrm{fin}}[\psi] + \mathcal{A}_{c_2^2}[\psi] + \Delta_{\mathrm{rem}} \ge 0,$$
*where:*
- $K_{c_2}[\psi](\lambda) = \int_0^1 g(u) E_\lambda(u/\sqrt{3})\,du = I_0 - \frac{2\lambda}{\pi}\bigl(2 I_0 + \frac{1}{3} I_{u^2\log}\bigr) + \mathcal{O}(\lambda^2)$,
- $K_{c_3}[\psi](\lambda) = \frac{1}{3}\int_0^1 u^2 g(u) E_\lambda(u/\sqrt{3})\,du = \frac{1}{3} I_2 - \frac{2\lambda}{\pi}\bigl(\frac{2}{3} I_2 + \frac{1}{9} I_{u^4\log}\bigr) + \mathcal{O}(\lambda^2)$,
- $F_{\mathrm{LL}}(\lambda) = 8\pi\lambda + 16\sin^2\lambda - 16\lambda\,\mathrm{Si}(2\lambda)$ and $F_{\mathrm{LL}}'(\lambda) = 8\pi E_\lambda(0) = 8\pi - 16\,\mathrm{Si}(2\lambda)$, with certified all-$\lambda$ values:
  - $\lambda = 1/10$: $F_{\mathrm{LL}} = 2.353451758$, $E_\lambda(0) = 0.8729586483$,
  - $\lambda = 1/4$: $F_{\mathrm{LL}} = 5.290095140$, $E_\lambda(0) = 0.686078068$,
  - $\lambda = 1/2$: $F_{\mathrm{LL}} = 8.675287604$, $E_\lambda(0) = 0.3977048111$,
  - $\lambda = 9/10$: $F_{\mathrm{LL}} = 10.75332223$, $E_\lambda(0) = 0.041367264$,
- $J_{\mathrm{NLL}}^{\mathrm{GR}}[\psi](\lambda) = 24\pi\int_0^1 g(u)\frac{E_\lambda(u/\sqrt{3}) - E_\lambda(0)}{u^2}\,du = -16\lambda I_{\log} + \mathcal{O}(\lambda^2)$,
- $\mathcal{A}_{G c_2}^{\mathrm{fin}}[\psi] = \frac{G c_2 M^2}{\pi}\bigl[\frac{7}{2} I_2\log\frac{\mu_{\overline{\mathrm{MS}}}^2}{M^2} + \frac{181}{90} I_{u^2\log} + \frac{136}{15} I_0 + \frac{533}{60} I_2 - \frac{2}{3} I_{u^2\mathrm{Li}_2}\bigr]$ (the $L_E$ part of $a_0^{G c_2}$ is already resummed inside $2 c_2 M^4 K_{c_2}(\lambda)$ and is therefore not double-counted here),
- $\mathcal{A}_{G c_3}^{\mathrm{fin}}[\psi] = \frac{G c_3 M^4}{\pi}\bigl[-\frac{7}{20} I_0 + \frac{419}{180} I_2 + \frac{181}{540} I_{u^4\log} - \frac{1}{9} I_{u^4\mathrm{Li}_2}\bigr]$ (similarly, its $L_E$ part is resummed inside $c_3 M^6 K_{c_3}(\lambda)$),
- $\mathcal{A}_{c_2^2}[\psi] = \frac{c_2^2 M^6}{\pi^2}\bigl[-\frac{7}{80} I_0 - \frac{61}{720} I_2 + \frac{1}{2160} I_{u^4\log}\bigr]$,
- $\Delta_{\mathrm{rem}} = \mathcal{O}\!\bigl(g/\log^2(1/g),\, g^2\log^3(1/g),\, g c_2^2 M^6,\, e^{-\alpha_{\mathrm{UV}}\eta/\sqrt{g}}\bigr)$ comprises the controlled 2PM eikonal error, higher-loop EFT remainders, and the nonperturbatively small $s > S_*$ tail (H4).

All moments $I_{\log}, I_{u^2\log}, I_{u^4\log}, I_{u^2\mathrm{Li}_2}, I_{u^4\mathrm{Li}_2}$ are computed in closed form via the exact recurrence $R_0 = \frac{\pi}{6\sqrt{3}}$, $R_1 = \frac{1}{2}\log\frac{4}{3}$, $R_n = \frac{1}{n-1} - 3 R_{n-2}$ ($n \ge 2$), $L_n = \frac{\log 4 + 6 R_n}{n+1}$, $D_n = \frac{\mathrm{Li}_2(-3) - 2 L_n}{n+1}$ (cross-checked against direct `acb.integral` at $n = 3$ to $< 10^{-10}$ in `verify.py` Section 6).

Expanding Theorem 5 at small $\lambda$ and $\mu_{\overline{\mathrm{MS}}} = M$ yields three explicit conditional bounds (**Corollaries 5.1–5.3**, all numerical constants certified to 9–10 significant digits in `verify.py` Section 6):

- **Corollary 5.1 (`F1_h60`, pure $c_2$ lower bound, $C_\psi = 84$, $c_g = -60787/35280$):**
  $$\begin{aligned}
  2 c_2 M^4 &+ 84\bigl(8\pi\lambda - 16\lambda^2\bigr) - 4797.153385\,g + 6035.514554\,g\lambda \\
  &+ \frac{c_2 M^4}{\pi}\bigl(-8.184959894\,\lambda + 9.617951719\,g\bigr) + \frac{c_3 M^6}{\pi}\bigl(+0.01312004136\,\lambda - 0.3780213956\,g\bigr) \\
  &- 0.08752733342\,\frac{c_2^2 M^6}{\pi^2} + \mathcal{O}(\lambda^3, g\lambda^2) + \Delta_{\mathrm{rem}} \ge 0.
  \end{aligned}$$
  Notice that the first subleading pure-GR term $-4797.153385\,g$ is **strictly negative**, tightening the leading-log lower bound $c_2 M^4 \ge -42(8\pi\lambda - 16\lambda^2)$ by $+2398.5767\,g$.

- **Corollary 5.2 (`F2_opt`, sharp upper bound on $c_3$ in terms of $c_2$, $C_\psi = 627$, $c_g = -2187971/1108800$):**
  $$\begin{aligned}
  2 c_2 M^4 - \frac{2}{3} c_3(\mu_{\overline{\mathrm{MS}}}) M^6 &+ 627\bigl(8\pi\lambda - 16\lambda^2\bigr) - 39751.46301\,g + 50348.90851\,g\lambda \\
  &+ \frac{c_2 M^4}{\pi}\left(-3.554772529\,\lambda - 7 g\log\frac{\mu_{\overline{\mathrm{MS}}}^2}{M^2} - 18.39388261\,g\right) \\
  &+ \frac{c_3 M^6}{\pi}\bigl(+3.150542037\,\lambda - 6.110692975\,g\bigr) + 0.08093637076\,\frac{c_2^2 M^6}{\pi^2} + \mathcal{O}(\lambda^3, g\lambda^2) + \Delta_{\mathrm{rem}} \ge 0.
  \end{aligned}$$
  *RG invariance check:* Because $\mu_{\overline{\mathrm{MS}}}\frac{d c_3}{d\mu_{\overline{\mathrm{MS}}}} = -\frac{21}{\pi} G c_2$, the derivative of $-\frac{2}{3} c_3(\mu_{\overline{\mathrm{MS}}}) M^6 - \frac{7}{\pi} G c_2 M^4 \log(\mu_{\overline{\mathrm{MS}}}^2/M^2)$ with respect to $\log\mu_{\overline{\mathrm{MS}}}$ is $+\frac{14}{\pi} G c_2 M^4 - \frac{14}{\pi} G c_2 M^4 = 0$ identically.
  *UV benchmark check (heavy scalar exchange):* For a tree-level massive scalar of mass $M$ ($c_2 M^4 = 1$, $c_3 M^6 = 3$), the tree combination $2 c_2 M^4 - \frac{2}{3} c_3 M^6 = 0$ vanishes identically, while the $O(\lambda)$ EFT loop shift is $\frac{-3.554772529 + 3(3.150542037)}{\pi}\lambda = +1.8770268\,\lambda > 0$ (verified in `verify.py` Section 6), adding to the positive $+627(8\pi\lambda)$ gravitational term and confirming strict consistency with unitarity.

- **Corollary 5.3 (`F4_h600`, lower bound on $c_3$ in terms of $c_2$, $C_\psi = 2121/5 = 424.2$, $c_g = -4452067/1781640$):**
  $$\begin{aligned}
  2 c_2 M^4 + \frac{11}{60} c_3(\mu_{\overline{\mathrm{MS}}}) M^6 &+ \frac{2121}{5}\bigl(8\pi\lambda - 16\lambda^2\bigr) - 32497.42908\,g + 41295.85130\,g\lambda \\
  &+ \frac{c_2 M^4}{\pi}\left(-8.944633172\,\lambda + \frac{77}{40} g\log\frac{\mu_{\overline{\mathrm{MS}}}^2}{M^2} + 15.96029880\,g\right) \\
  &+ \frac{c_3 M^6}{\pi}\bigl(-0.9008995008\,\lambda + 1.304028439\,g\bigr) - 0.1337481260\,\frac{c_2^2 M^6}{\pi^2} + \mathcal{O}(\lambda^3, g\lambda^2) + \Delta_{\mathrm{rem}} \ge 0.
  \end{aligned}$$
  Again, $\mu_{\overline{\mathrm{MS}}}\frac{d}{d\mu_{\overline{\mathrm{MS}}}}\bigl[\frac{11}{60} c_3 M^6 + \frac{77}{40\pi} G c_2 M^4 \log(\mu_{\overline{\mathrm{MS}}}^2/M^2)\bigr] = \bigl(-\frac{11}{60}\cdot\frac{21}{\pi} + \frac{77}{20\pi}\bigr) G c_2 M^4 = 0$ identically.

### 6.3 Scope and Open Questions Remaining

This work is a **partial result** on `PC-1040`:
- Theorems 1–4 are **unconditional mathematical theorems** certified in exact rational, symbolic, and `arb`/`acb` ball arithmetic, characterizing the four $O(G M^2)$ obstructions (O1)–(O4), proving the uniform-$q$ $1/(4\pi^2)$ coefficient and resolving discrepancies (D1)–(D3), proving zero $O(g)$ constant shift under Weber eikonal regulator removal, and certifying three exact-rational functionals across all even spins $\ell \ge 0$ and all $x \in [e^{-\eta/\sqrt{g}}, 1]$.
- Theorem 5 and Corollaries 5.1–5.3 are **conditional on Hypotheses H1–H5**: in particular, a nonperturbative proof of crossing-symmetric fixed-$q^2$ analyticity and averaged twice-subtracted Regge boundedness for $\mathcal{M}_\varepsilon$ in 4D quantum gravity (H1–H2), nonperturbative control of the subleading soft remainder $\mathcal{R}_{\mathrm{soft}}$ at trans-Planckian energies $M_{\mathrm{Pl}}^2 \lesssim s \le S_*$ (H3), and nonperturbative control of the $s > S_*$ tail (H4) remain open nonperturbative problems in 4D gravitational S-matrix theory (compare the obstructions to simultaneous analytic crossing and high-energy boundedness for sharp-profile dressed amplitudes highlighted in Dong, arXiv:2611.14721v1, and the Coulomb-model analyticity analysis in Lippstreu, JHEP 12 (2026) 072).

---

## 7. Bibliography

All references below were opened and inspected directly from their published or preprint PDFs. Unrefereed preprints are explicitly labeled and are cited only for context, scope comparison, or open-problem provenance, never as premises of Theorems 1–4.

1. A. Adams, N. Arkani-Hamed, S. Dubovsky, A. Nicolis, and R. Rattazzi, *Causality, Analyticity and an IR Obstruction to UV Completion*, JHEP **10** (2006) 014, arXiv:hep-th/0602178, https://doi.org/10.1088/1126-6708/2006/10/014
2. J. Tokuda, K. Aoki, and S. Hirano, *Gravitational positivity bounds*, JHEP **11** (2020) 054, arXiv:2007.15009, https://doi.org/10.1007/JHEP11(2020)054
3. S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, *Sharp boundaries for the swampland*, JHEP **07** (2021) 110, arXiv:2102.08951, https://doi.org/10.1007/JHEP07(2021)110
4. T. Noumi and J. Tokuda, *Finite energy sum rules for gravitational Regge amplitudes*, JHEP **06** (2023) 032, arXiv:2212.08001, https://doi.org/10.1007/JHEP06(2023)032
5. C.-H. Chang and J. Parra-Martinez, *Graviton loops and negativity*, JHEP **08** (2025) 175, arXiv:2501.17949, https://doi.org/10.1007/JHEP08(2025)175
6. C. Beadle, G. Isabella, D. Perrone, S. Ricossa, F. Riva, and F. Serra, *The EFT bootstrap at finite $M_{PL}$*, JHEP **06** (2025) 209, arXiv:2501.18465, https://doi.org/10.1007/JHEP06(2025)209
7. L. Lippstreu, *Analytic properties of infrared-finite amplitudes in theories with long-range forces*, JHEP **12** (2026) 072, arXiv:2505.04702, https://doi.org/10.1007/JHEP12(2026)072
8. B. Bellazzini, J. Berman, G. Isabella, F. Riva, M. Romano, and F. Sciotti, *Positivity with long-range interactions*, JHEP **07** (2026) 235, https://doi.org/10.1007/JHEP07(2026)235, and arXiv:2512.13780v3 (15 Dec 2026), https://arxiv.org/abs/2512.13780
9. J. Fernandez, M. Ruhdorfer, and J. Serra, *Negative running of gravitational positivity*, JHEP **06** (2026) 259, arXiv:2603.15755, https://doi.org/10.1007/JHEP06(2026)259
10. Z. Dong, *Infrared-Finite Positivity Bounds in 4D Gravity*, arXiv:2610.19149v2 (30 Nov 2026, unrefereed preprint), https://arxiv.org/abs/2610.19149
11. Z. Dong, *Time Advances and Dispersive Constraints in Dressed Gravitational Scattering*, arXiv:2611.14721v1 (10 Nov 2026, unrefereed preprint), https://arxiv.org/abs/2611.14721
12. Whetstone Math, *Zero-EIR All-Spin Certificates for One-Loop Infrared-Finite Four-Dimensional Gravitational Positivity*, hexagon:2612.04879v1 (Dec 2026, unrefereed preprint), https://hexagonmath.org/abs/2612.04879v1
