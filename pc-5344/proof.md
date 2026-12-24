# Critical Behavior of the Massless Four-Flavor QCD Chiral LGW Theory with Quartic Axial-Anomaly Coupling (PC-5344)

**Status of claim:** `partial result`. The full nonperturbative $d = 3$ existence or nonexistence of an infrared (IR) critical fixed point with only the thermal relevant direction remains open.

---

## 1. Problem Statement, Summary of Results, and Prior-Art Comparison

### 1.1 Problem statement and scope

Problem PC-5344 (`PC-005344`) considers the three-dimensional chiral Landau–Ginzburg–Wilson (LGW) effective theory for a complex $4 \times 4$ meson matrix $\Phi$ transforming as $\Phi \mapsto U_L \Phi U_R^\dagger$ under $SU(4)_L \times SU(4)_R$, with a quadratic mass term and quartic couplings $(\operatorname{tr}\Phi^\dagger\Phi)^2$, $\operatorname{tr}[(\Phi^\dagger\Phi)^2]$, and $\operatorname{Re}\det\Phi$ (the leading axial $U(1)_A$-breaking interaction, which is quartic uniquely at $N_f = 4$ [1, Sec. IV; 3, Sec. 4.2; 20]). Starting from bounded potentials with a nonzero coefficient of $\operatorname{Re}\det\Phi$ and allowing the renormalization group (RG) to generate all other interactions consistent with the chiral and parity symmetries, the problem asks whether there exists an IR critical fixed point with only the thermal relevant direction and a basin of attraction reached from an open set of such potentials after tuning the mass, and, if so, asks to identify its universality class.

The catalog entry point proposes carrying out a six-loop $\epsilon$-expansion or a functional RG (FRG) search for stable fixed points including the determinant term. This work carries out both within their rigorous domains of validity, together with exact symmetry, stability-cone, and truncated RG-flow theorems. Throughout, we separate:

- **Exact algebraic and variational statements** (Proposition 1, Theorem 1, and the graph-theoretic part of Proposition 2), which hold without perturbative truncation under their stated hypotheses.
- **Conditional statements** (Corollary 1, assuming $\Delta_S < 3$ and $\Delta_{T_4} < 3$; Theorem 3 and the $L \le 6$ transcendental identities of Proposition 2, assuming the correctness of the published per-graph counterterms in `Z.mpl` of [6, 7]; and the general remainder-bound statement of Theorem 4(b)).
- **Exact theorems for truncated RG flows** (Theorem 2 for one-loop $\overline{\mathrm{MS}}$; Theorem 4(a) for truncated two-loop $\overline{\mathrm{MS}}$ and two-loop 3D massive zero-momentum (MZM) flows; Theorem 4(b) instantiated for truncated $L = 2, \dots, 6$ $\overline{\mathrm{MS}}$ flows; Theorem 5 for origin-expanded $d = 3$ local-potential-approximation (LPA) $O(\phi^4)$ and $O(\phi^6)$ FRG flows).
- **Formal, convergence-unchecked series and heuristic resummations** (the six-loop $\epsilon$-expansions in Section 5.4 and the conformal-Borel–Leroy (CBL) approximants in Section 8).

None of these results proves or disproves the existence of a nonperturbative $d = 3$ ($\epsilon = 1$) IR-stable fixed point. In particular, finite-order $\epsilon$-expansions cannot detect nonperturbative $d = 3$ fixed points lacking a $d \to 4$ counterpart [5, Sec. II], finite-order CBL resummations carry no rigorous truncation-error bound, and origin-expanded LPA $O(\phi^6)$ truncations omit $O(\phi^8)$ and higher potential terms, the anomalous dimension $\eta$, and higher-derivative operators.

### 1.2 Summary of main results

Every computational assertion below is reproduced offline by `verify.py` (exact integer/rational arithmetic and certified `arb`/`acb` ball arithmetic; 82,146 `require()` checks, recorded in `check_output.txt`).

1. **Symmetry and invariant ring (Proposition 1, Corollary 1).** For $G_P = [(SU(4)_L \times SU(4)_R)/\mathbb{Z}_4] \rtimes \mathbb{Z}_2^P$, the phase rotation $\tau(\Phi) = e^{i\pi/4}\Phi$ normalizes $G_P$ and flips $x \mapsto -x$. Moreover $\operatorname{End}_{G_P}(\mathbb{R}^{32}) = \mathbb{R} I_{32}$, forcing $\gamma^\phi_{ij} = \gamma_\phi \delta_{ij}$, $S_{ij} = 0$, and $B_{ijkl} = \beta_{ijkl}$ to all loop orders. The local-potential invariant ring is the free polynomial algebra $\mathbb{R}[I_1, \tilde I_2, \tilde I_3, \tilde I_4, I_{\det}]$ (automatically charge-conjugation invariant), with Hilbert series $1 + t^2 + 3t^4 + 4t^6 + 8t^8 + 10t^{10} + O(t^{12})$, $\dim T_4^{G_P} = 2$, and $\dim T_6^{G_P} = 1$. Conditionally on $\Delta_S < 3$ and $\Delta_{T_4} < 3$, any 3D $O(32)$ CFT has at least three relevant $G_P$-singlet scalar operators.
2. **Stability cone, vacua, and Lipatov bound (Theorem 1).** The quartic stability cone $\mathcal{C} = \{f_1, f_2, f_3 \ge 0\}$ is simplicial with three extreme rays $(1,-1,6)$, $(1,-1,-6)$, $(-1,4,0)$, and obeys $\hat w = y_0/R \in [1/4, 3/5]$ on $\partial\mathcal{C}\setminus\{0\}$. We classify all tree-level vacua (including exact two-orbit coexistence on $u_2 + |x|/6 = 0$, $x \neq 0$), compute all 32-mode Hessians, and prove via Kato's inequality and the Nehari identity that every nontrivial real finite-action Euclidean saddle of the negative-coupling action satisfies $S_-[\Phi] \ge S_1^{\min}/(6\kappa q_{\max})$, giving $A_{\overline{\mathrm{MS}}}(\hat g) = 6 q_{\max}(\hat g)$ in $d = 4$, $m = 0$ and reproducing the $d = 3$ formula of [3, Eq. (4.9)].
3. **One-loop RG flow (Theorem 2).** We determine all 8 complex one-loop fixed points (Gaussian, $O(32)$, a $U(4)\times U(4)$ conjugate pair, and an $SU(4)\times SU(4)$ quartet on $\hat x = \pm 2\sqrt{7}\,\hat u_2$) and their exact stability eigenvalues. A uniform Lyapunov gap $\max C_3^2/R^6 = 61952/3825 < 1344/17$ ($q_* \in [1.55492050528, 1.55492050530]$) implies that for all $\epsilon \ge 0$, every trajectory starting in $\mathcal{C}$ with $(\hat u_2, \hat x) \neq (0, 0)$ exits $\mathcal{C}$ transversely in finite IR time without re-entry. The angular equation $dq/dt = -2\hat x(28 q^2 - 1)$ partitions exit facets at $q = -1/6$ and $q = -1/(2\sqrt{7})$.
4. **Six-loop $\overline{\mathrm{MS}}$ RG functions and $K_{4,4}$ selection rule (Theorem 3, Proposition 2).** Conditional on the published per-graph counterterms `Z.mpl` [6, 7], we obtain all 273 exact nonzero monomials of $\beta_{\hat u_1}, \beta_{\hat u_2}, \beta_{\hat x}, \gamma_\phi, \gamma_{m^2}$ for $L = 1, \dots, 6$ (112 with $x = 0$, 4 $x$-dependent at $L = 1$, and 157 $x$-dependent at $L = 2, \dots, 6$; complete untruncated listing in Appendix A). The one-loop invariant planes $\hat x = \pm 2\sqrt{7}\,\hat u_2$ are broken at two loops by $\pm 576\sqrt{7}\,\hat u_2^3$. We tabulate the formal, convergence-unchecked six-loop $\epsilon$-expansions of $O(32)$, $U(4)\times U(4)$, and $SU(4)\times SU(4)$, and cross-check $n_+(4, 4 - \epsilon)$ through $O(\epsilon^5)$. Proposition 2 proves that primitive 4-point pure-$x$ contributions to $\beta_{\hat x}^{(L)}$ ($L \ge 2$) require even $L \ge 6$, realized uniquely at $L = 6$ by $K_{3,4}$ (completion $K_{4,4}$, group factor $24^2 = 576$ from 24 even $4\times 4$ Latin squares), accounting for the entire weight-8 part of $\beta_{\hat x}^{(6)}|_{\hat x^7}$, while primitive 4-point pure-$x$ terms in $\beta_{\hat u_i}^{(L)}$ and $\hat u_i \hat x^L$ terms in $\beta_{\hat x}^{(L)}$ for odd $L \ge 3$ require $L \ge 7$.
5. **Truncated two-loop stability and weak-coupling persistence (Theorem 4).** The truncated two-loop $\overline{\mathrm{MS}}$ flow satisfies $G\beta^{\le 2} = \nabla A_2$ and has zero strictly IR-stable real fixed points in $\mathbb{R}^3$ for all $\epsilon \ge 0$; the truncated two-loop 3D MZM flow at $\epsilon = 1$ likewise has zero strictly IR-stable real fixed points in $\mathbb{R}^3$. A conditional weak-coupling persistence theorem, instantiated for all truncated $\overline{\mathrm{MS}}$ flows $L \in \{2, 3, 4, 5, 6\}$ at $\rho_0 = 3/200$ and $\epsilon_0 = 9/200$ (and $L = 2$ at $\rho_2 = 1/50$, $\epsilon_2 = 59/1000$), proves that (in $G$-orthonormal $y$-coordinates) $\overline{B_{\rho_0}}$ contains no non-$O(32)$ real fixed point for any $\epsilon \in \mathbb{R}$, and that for $0 \le \epsilon \le \epsilon_0$ every trajectory starting in $\mathcal{K} = \mathcal{C} \cap \{y_0 \le \rho_0/\sqrt{17}\}$ with $R(0) > 0$ remains in $\mathcal{K}$ until exiting $\mathcal{C}$ in finite IR time.
6. **Exhaustive $d = 3$ LPA $O(\phi^4)$ and $O(\phi^6)$ FRG (Theorem 5).** We derive all 8 exact $O(\phi^6)$ flow equations (35 coupling monomials), reduce the quartic-sextic fixed-point equations to a single regulator ratio $\kappa = \mathcal{I}_2 \mathcal{I}_4 / \mathcal{I}_3^2 \ge 1$, classify the $T_6$-harmonic Gaussian line (4 or 6 relevant directions), and exhaustively classify all real fixed points for Litim ($\kappa = 1$, $\bar m^2 \neq -1$), Wegner–Houghton sharp cutoff ($\kappa = 4/3$, $\bar m^2 \neq -1$), and Callan–Symanzik masslike cutoff ($\kappa = 2$, $\bar m^2 > -1$). None has a single relevant direction. For Litim, the 4 nontrivial orbits match [2, Sec. IV.B, Table IV] to all 5 printed digits and reproduce the $4\times 4$ Schur-complement relevant-direction counts $(3, 2, 2, 2)$, whereas the full $8\times 8$ Jacobian yields $(3, 4, 3, 2)$: $\tilde C_2^4$ has $4$ (and $3$ in the $U(4)\times U(4)$ sector) instead of $2$ ($1$), and $A_2^{4,\pm}$ has $3$ instead of $2$ and is unbounded below in both $V_4$ and $V_6$. For Wegner–Houghton, the full $8\times 8$ counts are $(3, 2, 3, 2)$; for Callan–Symanzik, zero nontrivial real fixed points lie in $\bar m^2 > -1$.
7. **Heuristic $d = 3$ CBL resummation (Section 8, not a proof).** Certified `arb` evaluations of CBL approximants give consistent $O(32)$ estimates in 3D $\overline{\mathrm{MS}}$ and 3D MZM, show that two strong-coupling 3D $\overline{\mathrm{MS}}$ near-zeros are unconverged resummation artifacts ($\nu^{-1} < 0$ and large $(L, b, \alpha)$ swings), and show that the resummed $\beta_{\bar w}$ of [3, Table 3] changes sign inside $\operatorname{int}\mathcal{C}$ between $(2, -9/5, 1)$ and $(13/6, -2, 5/6)$ — so it vanishes at some $\bar v \in (-2, -9/5)$ near the boundary of the approximate $-2 \lesssim \bar u, \bar v \lesssim 4$ window of [3, Sec. 3.3] — and remains positive at the further collinear point $(5/2, -12/5, 1/2)$ (which lies just past $\bar v = -2$), while $\beta_{\bar u} < -0.5$ and $\beta_{\bar v} > 1.7$ at all three tested points ($\beta_{\bar u} < -0.7$ and $\beta_{\bar v} > 2.8$ at $(5/2, -12/5, 1/2)$).

### 1.3 Per-theorem prior-art comparison

| Result | Classification | Closest prior work (exact locator) | What is added or refined here |
| --- | --- | --- | --- |
| Proposition 1(a),(c) | `generalization/refinement` | [2, Sec. II, Eqs. (7), (12)]; [3, Sec. 4.2, p. 20] | Explicit $\tau$-normalization of $G_P$; self-contained proof of freeness of $\mathbb{R}[I_1,\tilde I_2,\tilde I_3,\tilde I_4,I_{\det}]$, automatic $C$-invariance, Hilbert series, and complex vs. real degree-8 rank (8 vs. 7). |
| Proposition 1(b),(d) | `generalization/refinement` | [8, Sec. 1, Eq. (1.3); Sec. 2, fn. 3]; [11, Sec. 4, Eqs. (27), (30); Sec. 6]; [3, Sec. 3.1] | Proof that $\operatorname{End}_{G_P}(\mathbb{R}^{32}) = \mathbb{R} I_{32}$ implies $S_{ij} = 0$ and $B_{ijkl} = \beta_{ijkl}$ to all orders; explicit Gram matrix, $Q_1, Q_2$, and unique $T_6$ harmonic $H_6$. |
| Corollary 1 | `restatement of known/textbook result` | [3, Sec. 3.1, p. 12]; [14, Eq. (2.57)] | Stated explicitly as a conditional bound (assuming $\Delta_S < 3$, $\Delta_{T_4} < 3$) with exact $T_4$ multiplicity 2 ($\ge 3$ relevant $G_P$-singlets). |
| Theorem 1 | `generalization/refinement` | [3, Sec. 4.2, Eqs. (4.9)–(4.10)]; [20]; [21] | Barycentric AM–GM proof of $\mathcal{C}$, $\hat w \in [1/4, 3/5]$ on $\partial\mathcal{C}\setminus\{0\}$, exact two-orbit coexistence on $u_2 + \lvert x\rvert/6 = 0$, all 32-mode Hessians, and un-decoupled Kato–Nehari proof of the real-saddle Lipatov bound (including $d = 4$, $m = 0$). |
| Theorem 2 | `generalization/refinement` | [4, App. A, Eq. (A2)]; [12, Sec. 2, Eq. (2.4); Sec. 5, Eq. (5.2)]; [21]; [24] | All 8 complex 1-loop fixed points and exact eigenvalues, Lyapunov gap $61952/3825 < 1344/17$ and $q_*$, finite-time transverse exit for all $\epsilon \ge 0$, and exit-facet partition at $q = -1/6$ and $-1/(2\sqrt{7})$. |
| Theorem 3 ($x = 0$; $L = 1$ $x \neq 0$) | `independent re-derivation / rigorous certification of known result` | [4, Eqs. (9)–(10), (13), App. A Eq. (A2)]; [6, Eqs. (16), (18), (19)]; [8, Sec. 3.2.4]; [9, Eq. (22), Table A.12]; [10, Eqs. (4.8), (4.12)]; [14]; [15] | Re-derived directly from [7] in exact rational arithmetic; notes minor printed typos in [4, Eq. (13)] (`9.6089` vs. `9.6086`) and [9, Eqs. (22), (A.3)] (`38.975` vs. `38.974`, or `38.9737` in Table A.12). |
| Theorem 3 ($x \neq 0$, $L = 2, \dots, 6$) | `new` | [3, Sec. 4.2, Eqs. (4.5)–(4.7), Table 3] (3D MZM, not $\overline{\mathrm{MS}}$); [6, 7] (per-graph counterterms); [8, Sec. 2, Eq. (2.1)] (general 6-loop template, not specialized to $SU(4)$ with $\det\Phi$) | All 157 exact $x$-dependent $\overline{\mathrm{MS}}$ monomials at $L = 2, \dots, 6$ (conditional on [7]), 2-loop breaking $\pm 576\sqrt{7}\,\hat u_2^3$, and 6-loop formal $\epsilon$-expansions of $SU(4)\times SU(4)$ and $\omega_x$ at $U(4)\times U(4)$. |
| Proposition 2 | `new` | [6, 7] (primitive $\phi^4$ counterterms) | All-order bipartiteness bounds ($L \ge 6$ even, uniquely $K_{3,4}$ at $L = 6$; $L \ge 7$ odd), $24^2 = 576$ Latin-square group factor, and exact weight-8 / absent-zeta consequences at $L \le 6$. |
| Theorem 4 | `new` | [4, App. A]; [3, Eqs. (4.5)–(4.7)] | Exact flat-metric potential $A_2$, absence of strictly IR-stable real fixed points in $\mathbb{R}^3$ for truncated 2-loop $\overline{\mathrm{MS}}$ (all $\epsilon \ge 0$) and 2-loop 3D MZM ($\epsilon = 1$), and conditional weak-coupling persistence certified for truncated $L = 2, \dots, 6$. |
| Theorem 5 | `generalization/refinement` | [2, Sec. III, Eqs. (17a)–(17f); Sec. IV.B, Table IV]; [25]; [26]; [27] | All-regulator LPA $O(\phi^4)$, explicit general-regulator 8-coupling $O(\phi^6)$ anomaly equations (Litim expressions omitted from the main text of [2, Sec. III.B, p. 5] and placed in its unopened Supplemental Material), $\kappa \ge 1$ reduction and $\kappa_c = 460/261$, $T_6$ line, exhaustive algebraic classification, full $8\times 8$ vs. $4\times 4$ spectra, exact $V_6$ bounds, and $\kappa = 4/3, 2$ regulators. |

Note on catalog locators: in [2] (`arXiv:2404.00554v3`), the $N_f = 4$ discussion and table appear in Sec. IV.B (pp. 6–7) and Table IV (p. 6); in [18] (`arXiv:2610.00472v1`, unrefereed preprint, not used as a premise), the $N_f = 4$ analysis appears in Sec. V.D (pp. 24–25, Eq. (48)); in [1] (`arXiv:2401.06130v2`), the $N_f = 4$ remark appears in Sec. IV.

---

## 2. Conventions, Symmetry, and Invariant Ring

### 2.1 Action and coupling dictionaries

Write the complex $4 \times 4$ matrix $\Phi \in M_4(\mathbb{C})$ in terms of 32 canonically normalized real scalars $\phi = (\phi_0, \dots, \phi_{31}) \in \mathbb{R}^{32}$ as
$$\Phi_{a\alpha} = \frac{X_{a\alpha} + i Y_{a\alpha}}{\sqrt{2}}, \qquad X_{a\alpha} = \phi_{4a+\alpha}, \quad Y_{a\alpha} = \phi_{16+4a+\alpha} \qquad (a, \alpha \in \{0, 1, 2, 3\}).$$
Define the polynomial invariants
$$I_1 = \operatorname{tr}(\Phi^\dagger\Phi) = \frac{1}{2}\sum_{i=0}^{31} \phi_i^2, \qquad \tilde I_k = \operatorname{tr}\!\bigl[(\Phi^\dagger\Phi)^k\bigr] \;\; (k = 2, 3, 4), \qquad I_{\det} = \det\Phi + \det\Phi^\dagger = 2\operatorname{Re}\det\Phi.$$
The Euclidean LGW Lagrangian density (with spacetime coordinate $r \in \mathbb{R}^d$) is
$$\mathcal{L} = \operatorname{tr}(\partial_\mu \Phi^\dagger \partial_\mu \Phi) + m^2 I_1 + V_4(\Phi) = \frac{1}{2}(\partial_\mu \phi_i)^2 + \frac{m^2}{2}\phi_i^2 + \frac{1}{4!}\lambda_{ijkl}\phi_i\phi_j\phi_k\phi_l,$$
where
$$V_4(\Phi) = u_1 I_1^2 + u_2 \tilde I_2 + x I_{\det}, \qquad \lambda_{ijkl} = u_1 T^{(0)}_{ijkl} + u_2 T^{(1)}_{ijkl} + x T^{(2)}_{ijkl},$$
and $T^{(r)}_{ijkl} = \partial_i \partial_j \partial_k \partial_l (I_1^2, \tilde I_2, I_{\det})_r$.

In dimensional regularization with minimal subtraction ($d = 4 - \epsilon$, so $\epsilon_{\mathrm{KP}} = (4 - d)/2 = \epsilon/2$ in [6]), we rescale the renormalized dimensionless quartic couplings by
$$\hat g = (\hat u_1, \hat u_2, \hat x) = \frac{1}{16\pi^2}(u_1, u_2, x),$$
and define
$$\beta_{\hat g_i} = \mu \frac{\partial \hat g_i}{\partial \mu} = -\epsilon \hat g_i + \sum_{L=1}^{6} \beta_{\hat g_i}^{(L)}(\hat g) + O(\hat g^8), \qquad \gamma_\phi = \frac{1}{2}\mu\frac{\partial \ln Z_2}{\partial \mu}, \qquad \gamma_{m^2} = \mu\frac{\partial \ln m^2}{\partial \mu} = -\gamma_{m^2}^{\mathrm{KP}}.$$
Thus $\mu \partial_\mu (m^2/\mu^2) = (-2 + \gamma_{m^2})(m^2/\mu^2)$, and at a fixed point $\eta = 2\gamma_\phi$ and $\nu^{-1} = 2 - \gamma_{m^2}$. Along the IR RG time $t = -\ln(\mu/\mu_0)$, the flow is $d\hat g_i/dt = -\beta_{\hat g_i}(\hat g)$, so an eigenvalue $\omega$ of the stability matrix $J_{ij} = \partial \beta_i / \partial g_j$ is IR-relevant when $\operatorname{Re}\omega < 0$ and IR-irrelevant when $\operatorname{Re}\omega > 0$.

Dictionaries to the conventions of the cited literature are:
- Kompaniets–Panzer [6] ($O(32)$, $\hat u_2 = \hat x = 0$): $g_{\mathrm{KP}} = 6\hat u_1$ (since $\frac{g}{4!}(\phi^2)^2 = \frac{g}{6} I_1^2$).
- Calabrese–Parruccini [4, Eqs. (9)–(10), (A2)]: $u = 4\hat u_1$, $v = 4\hat u_2$, $w = \hat x$.
- Butti–Pelissetto–Vicari [3, Eqs. (3.7), (4.4)–(4.7)] (3D MZM, $N = 4$): $u = 4 u_1 = \frac{4\pi}{5}\bar u$, $v = 4 u_2 = \frac{4\pi}{5}\bar v$, $w = x = \frac{4\pi}{5}\bar w$, so $u_1 = \frac{\pi}{5}\bar u$, $u_2 = \frac{\pi}{5}\bar v$, $x = \frac{4\pi}{5}\bar w$. In one-loop-normalized units (matching $\beta_{\bar u}^{(1)}|_{\bar u^2} = 1$ to $\beta_{\hat u_1}^{(1)}|_{\hat u_1^2} = 80$), $\hat u_1 \leftrightarrow \bar u/80$, $\hat u_2 \leftrightarrow \bar v/80$, $\hat x \leftrightarrow \bar w/20$.
- Steudtner [10, Sec. 4] ($n = 4$, $\hat x = 0$): $\alpha_u = 4\hat u_2$, $\alpha_v = 16\hat u_1$.
- Fejős–Hatsuda [2, Sec. II, Eqs. (7), (12)] ($N_f = 4$): $I_2 = \tilde I_2 - \frac{1}{4} I_1^2$, $I_3 = \tilde I_3 - \frac{3}{4} I_1 \tilde I_2 + \frac{1}{8} I_1^3$, $g_1 = u_1 + \frac{1}{4} u_2$, $g_2 = u_2$, $a = x$, and $V_6 = \lambda_1 I_1^3 + \lambda_2 I_1 I_2 + g_3 I_3 + b I_1 I_{\det}$.

### 2.2 Symmetry group, invariant ring, and $O(32)$ branching

The chiral group $SU(4)_L \times SU(4)_R$ acts on $V = M_4(\mathbb{C}) \cong \mathbb{R}^{32}$ by $(U_L, U_R) \cdot \Phi = U_L \Phi U_R^\dagger$. Its kernel is $\mathbb{Z}_4 = \{(\omega I_4, \omega I_4) : \omega^4 = 1\}$ (evaluating on $\Phi = I_4$ gives $U_L = U_R$, and commuting with all of $M_4(\mathbb{C})$ forces $U_L = \omega I_4$ with $\omega^4 = 1$), so the faithful chiral group is $G_0 = (SU(4)_L \times SU(4)_R)/\mathbb{Z}_4$. Internal parity $P(\Phi) = \Phi^\dagger$ is $\mathbb{C}$-antilinear (hence $P \notin G_0$) and satisfies $P(U_L \Phi U_R^\dagger) = U_R \Phi^\dagger U_L^\dagger$, forming $G_P = G_0 \rtimes \mathbb{Z}_2^P \subset O(32)$. (In the Euclidean field theory, physical parity acts as $\Phi(r) \mapsto \Phi^\dagger(-r)$. On derivative-free local operators this coincides with $P$; moreover, the starting action $\int \mathcal{L}\,d^d r$ preserves spatial reflection $r \mapsto -r$, internal $P$, and charge conjugation $C(\Phi) = \Phi^T$ separately, so a symmetry-preserving RG starting from $\mathcal{L}$ preserves all three.)

**Proposition 1.**
*(a) Sign-flip automorphism.* The orthogonal map $\tau(\Phi) = e^{i\pi/4}\Phi$ commutes with $G_0$, normalizes $G_P$ via $\tau^{-1} P \tau = [(-i I_4, I_4)] P \in G_P$, satisfies $\tau^2 = [(i I_4, I_4)] \in G_0$, preserves $I_1, \tilde I_2, \tilde I_3, \tilde I_4$ and the kinetic term, and sends $I_{\det} \mapsto -I_{\det}$. Thus any $\tau$-covariant (in particular, any $O(32)$-covariant) $G_P$-preserving RG flow is equivariant under $x \mapsto -x$ (and $b \mapsto -b$ at degree 6); by part (b), every $G_P$-invariant quadratic regulator is automatically $O(32)$-invariant and hence $\tau$-covariant.

*(b) Real irreducibility and vanishing of $S_{ij}$.* $\operatorname{End}_{G_P}(\mathbb{R}^{32}) = \mathbb{R} I_{32}$. Hence $\dim \operatorname{Sym}^2(\mathbb{R}^{32})^{G_P} = 1$ and $\dim \Lambda^2(\mathbb{R}^{32})^{G_P} = 0$. To all loop orders, every $G_P$-equivariant two-index tensor is scalar: $\gamma^\phi_{ij} = \gamma_\phi \delta_{ij}$, the antisymmetric counterterm tensor $S_{ij} = S_{[ij]}$ of [11, Eq. (27)] vanishes identically, and $B_{ijkl} = \beta_{ijkl}$ on the $G_P$-invariant subspace.

*(c) Free local-potential invariant ring.* The algebra of real $G_P$-invariant polynomials on $M_4(\mathbb{C})$ is freely generated by five homogeneous invariants of degrees $(2, 4, 6, 8, 4)$:
$$\mathbb{R}[\Phi, \Phi^\dagger]^{G_P} = \mathbb{R}[I_1, \tilde I_2, \tilde I_3, \tilde I_4, I_{\det}].$$
Every element is automatically invariant under $C(\Phi) = \Phi^T$. Its Hilbert series is
$$H(t) = \frac{1}{(1 - t^2)(1 - t^4)^2(1 - t^6)(1 - t^8)} = 1 + t^2 + 3 t^4 + 4 t^6 + 8 t^8 + 10 t^{10} + O(t^{12}).$$
On real diagonal matrices, the identity $I_{\det}^2 = 4 e_4(p)$ reduces the rank of the 8 degree-8 basis invariants to 7, whereas on complex diagonal matrices their rank is 8.

*(d) $O(32)$ branching at degrees 4 and 6.* Writing $\mathcal{P}_k = \operatorname{Sym}^k(\mathbb{R}^{32})$ and $T_k$ for the rank-$k$ symmetric traceless $O(32)$ representation, we have $\dim T_2^{G_P} = 0$, $\dim T_4^{G_P} = 2$, and $\dim T_6^{G_P} = 1$. In the basis $(T^{(0)}, T^{(1)}, T^{(2)})$, the single traces are $T^{(r)}_{ijkk} = c_r \delta_{ij}$ with $(c_0, c_1, c_2) = (68, 32, 0)$, and the Gram matrix is
$$T^{(r)}_{ijkl} T^{(s)}_{ijkl} = 384\, G_{rs}, \qquad G = \begin{pmatrix} 34 & 16 & 0 \\ 16 & 34 & 0 \\ 0 & 0 & 3 \end{pmatrix}.$$
An orthogonal basis of $T_4^{G_P}$ is $Q_1 = \tilde I_2 - \frac{8}{17} I_1^2$ (with $\|Q_1\|^2 / 384 = 450/17$) and $Q_2 = I_{\det}$ (with $\|Q_2\|^2 / 384 = 3$). The unique (up to scale) harmonic sextic spanning $T_6^{G_P}$ is
$$H_6 = -\frac{5}{36} I_1^3 + I_1 I_2 - \frac{20}{9} I_3,$$
which satisfies $\Delta_\phi H_6 = 0$, $H_6(\tfrac{1}{2} I_4) = -\frac{5}{36} < 0$, and $H_6(\operatorname{diag}(\tfrac{1}{\sqrt{2}}, \tfrac{1}{\sqrt{2}}, 0, 0)) = \frac{1}{9} > 0$.

*Proof.* (a) Direct computation gives $(\tau^{-1} P \tau)(\Phi) = e^{-i\pi/4}(e^{i\pi/4}\Phi)^\dagger = -i \Phi^\dagger = (-i I_4)(P\Phi) I_4^\dagger$, and $\det(-i I_4) = (-i)^4 = 1$, so $(-i I_4, I_4) \in SU(4)_L \times SU(4)_R$. Similarly $\tau^2(\Phi) = i\Phi$ with $\det(i I_4) = 1$, $\tau(\Phi)^\dagger \tau(\Phi) = \Phi^\dagger\Phi$, and $\det(e^{i\pi/4}\Phi) = e^{i\pi}\det\Phi = -\det\Phi$.

(b) Let $J(\Phi) = i\Phi$. As a $\mathbb{C}[G_0]$-module, $V \cong (\mathbf{4}, \bar{\mathbf{4}})$ is irreducible, so $V \otimes_{\mathbb{R}} \mathbb{C} \cong (\mathbf{4}, \bar{\mathbf{4}}) \oplus (\bar{\mathbf{4}}, \mathbf{4})$. Because $i I_4 \in SU(4)$ acts as $+i$ on $\mathbf{4}$ and $-i$ on $\bar{\mathbf{4}}$, the two summands are non-isomorphic. By Schur's lemma, $\operatorname{End}_{\mathbb{C}[G_0]}(V \otimes_{\mathbb{R}} \mathbb{C}) \cong \mathbb{C} \oplus \mathbb{C}$, hence $\dim_{\mathbb{R}} \operatorname{End}_{G_0}(V) = 2$ and $\operatorname{End}_{G_0}(V) = \mathbb{R} I_{32} \oplus \mathbb{R} J$. Since $P(J\Phi) = -i\Phi^\dagger = -J(P\Phi)$, only $\mathbb{R} I_{32}$ commutes with $P$. Because $G_P \subset O(32)$, identifying $\operatorname{End}(V) = \operatorname{Sym}^2(V) \oplus \Lambda^2(V)$ forces every $G_P$-equivariant two-index tensor to be a scalar multiple of $\delta_{ij}$ and every antisymmetric one to vanish. In particular, the antisymmetric $\gamma^\phi_{[ij]}$ ambiguity beginning at five loops [8, Sec. 1, Eq. (1.3); Sec. 2, fn. 3] and the shift $S_{im}\lambda_{mjkl} + \text{perms.}$ in $B_{ijkl}$ [11, Sec. 4, Eq. (27)] vanish identically.

(c) Every $\Phi \in M_4(\mathbb{C})$ has a singular value decomposition $\Phi = W_L \operatorname{diag}(s_1, s_2, s_3, s_4) W_R^\dagger$ with $W_L, W_R \in U(4)$ and $s_j \ge 0$. Setting $\alpha = \det W_L$, $\beta = \det W_R$, $U_L = W_L \operatorname{diag}(1,1,1,\alpha^{-1}) \in SU(4)$, and $U_R = W_R \operatorname{diag}(1,1,1,\beta^{-1}) \in SU(4)$ gives $U_L^\dagger \Phi U_R = \operatorname{diag}(s_1, s_2, s_3, \alpha\bar\beta s_4)$. Hence every $G_0$-orbit meets the complex diagonal subspace $\mathcal{D} = \{\operatorname{diag}(z_1, z_2, z_3, z_4) : z_j \in \mathbb{C}\}$, so restriction of $f \in \mathbb{R}[\Phi, \Phi^\dagger]^{G_P}$ to $\mathcal{D}$ is injective. Under left multiplication by $\operatorname{diag}(e^{i\theta_1}, \dots, e^{i\theta_4}) \in SU(4)$ ($\sum_j \theta_j = 0$), a monomial $\prod_{j=1}^4 z_j^{a_j} \bar z_j^{b_j}$ is invariant if and only if $a_1 - b_1 = \dots = a_4 - b_4 =: k \in \mathbb{Z}$. Writing $p_j = z_j \bar z_j$ and $D = z_1 z_2 z_3 z_4$, each such monomial is uniquely $p^c D^k$ ($k \ge 0$, $c_j = b_j$) or $p^c \bar D^{|k|}$ ($k < 0$, $c_j = a_j$), so $f|_{\mathcal{D}} = h_0(p) + \sum_{k \ge 1} (h_k(p) D^k + \tilde h_k(p) \bar D^k)$ uniquely. For any $\sigma \in S_4$, setting $S_\sigma = P_\sigma \operatorname{diag}(1,1,1,\operatorname{sgn}\sigma) \in SU(4)$ gives $S_\sigma \operatorname{diag}(z) S_\sigma^\dagger = P_\sigma \operatorname{diag}(z) P_\sigma^\dagger$, permuting $(z_1, \dots, z_4)$ while fixing $D$ and $\bar D$. By uniqueness and Newton's identities, $h_0, h_k, \tilde h_k \in \mathbb{C}[p]^{S_4} = \mathbb{C}[I_1, \tilde I_2, \tilde I_3, \tilde I_4]$. Parity $P$ maps $z_j \mapsto \bar z_j$, giving $\tilde h_k = h_k$, and reality $\overline{f(z)} = f(z)$ gives $h_0, h_k \in \mathbb{R}[I_1, \tilde I_2, \tilde I_3, \tilde I_4]$. Setting $T_k = D^k + \bar D^k$, we have $T_0 = 2$, $T_1 = I_{\det}$, and $T_{k+1} = I_{\det} T_k - e_4(p) T_{k-1}$ for $k \ge 1$, where $e_4(p) = p_1 p_2 p_3 p_4 = \frac{1}{24}(I_1^4 - 6 I_1^2 \tilde I_2 + 8 I_1 \tilde I_3 + 3 \tilde I_2^2 - 6 \tilde I_4)$. Induction yields $f \in \mathbb{R}[I_1, \tilde I_2, \tilde I_3, \tilde I_4, I_{\det}]$.

For algebraic independence, evaluate on $\Phi = \operatorname{diag}(\sqrt{p_1}, \sqrt{p_2}, \sqrt{p_3}, \sqrt{p_4}\,e^{i\theta})$ for $(p_1, p_2, p_3, p_4, \theta) \in (0, \infty)^4 \times (0, \pi)$. The Jacobian of $(I_1, \tilde I_2, \tilde I_3, \tilde I_4, I_{\det})$ is block lower-triangular with determinant
$$24 \Bigl(\prod_{1 \le i < j \le 4} (p_j - p_i)\Bigr)\bigl(-2\sqrt{p_1 p_2 p_3 p_4}\sin\theta\bigr) \neq 0$$
whenever the $p_i$ are distinct. Thus the image contains a nonempty open subset of $\mathbb{R}^5$, so no nonzero polynomial relation exists. Since $\operatorname{tr}[(\Phi^*\Phi^T)^k] = \operatorname{tr}[(\Phi\Phi^\dagger)^k] = \tilde I_k$ and $\det(\Phi^T) = \det\Phi$, every generator is $C$-invariant. The Hilbert series follows from the degrees $(2, 4, 4, 6, 8)$. On real diagonal matrices $D = \bar D$, so $I_{\det}^2 = 4 D^2 = 4 e_4(p)$ gives a linear relation among the 8 degree-8 monomials; exact evaluation on 8 real and 8 complex diagonal matrices in `verify.py` section `[1]` confirms ranks 7 and 8.

(d) By the $O(32)$ harmonic decomposition $\mathcal{P}_{2m} = I_1 \mathcal{P}_{2m-2} \oplus T_{2m}$ and the Hilbert series, $\dim T_2^{G_P} = 1 - 1 = 0$, $\dim T_4^{G_P} = 3 - 1 = 2$, and $\dim T_6^{G_P} = 4 - 3 = 1$. The traces $(68, 32, 0)$ and Gram matrix $384\,G$ are verified by exact integer summation over all 32-component tensors in `verify.py` section `[1]`. Then $T^{(1)}_{ijkk} - \frac{8}{17} T^{(0)}_{ijkk} = (32 - \frac{8}{17}\cdot 68)\delta_{ij} = 0$, $G_{01} - \frac{8}{17} G_{00} = 0$, and $G_{11} - \frac{16}{17} G_{01} + \frac{64}{289} G_{00} = \frac{450}{17}$. Since $\Delta_\phi H_6 \in \mathcal{P}_4^{G_P}$ and $\Delta_\phi H_6$ vanishes on 3 complex diagonal backgrounds whose $3\times 3$ degree-4 evaluation matrix is invertible (verified on all 8 backgrounds in `verify.py` section `[1]`, matching $\Delta_\phi(I_1^3, I_1 I_2, I_3) = (108 I_1^2, 15 I_1^2 + 40 I_2, 18 I_2)$ from Section 7), $\Delta_\phi H_6 \equiv 0$. At $p = (\frac{1}{4},\frac{1}{4},\frac{1}{4},\frac{1}{4})$, $(I_1, I_2, I_3) = (1, 0, 0)$ gives $H_6 = -\frac{5}{36}$; at $p = (\frac{1}{2},\frac{1}{2},0,0)$, $(I_1, I_2, I_3) = (1, \frac{1}{4}, 0)$ gives $H_6 = -\frac{5}{36} + \frac{1}{4} = \frac{1}{9}$. $\square$

*Remark (six-loop gradient property, conditional on [11]).* Pannell and Stergiou [11, Sec. 4, Eq. (30); Sec. 6] show that in $\overline{\mathrm{MS}}$ (in both $d = 4$ and $d = 4 - \epsilon$) the general multiscalar $B$-function obeys $B^I = G^{IJ}\partial_J A$ through six loops with a symmetric $O(N)$-equivariant $G^{IJ}$ provided the uncomputed $S_{ij}$ coefficients satisfy the four linear equations of [11, Eq. (30)] in twelve unknowns (${}^5 s_2$, ${}^5 s_3$, ${}^6 s_8$, ${}^6 s_6$ serve as independent pivots, so the system is consistent). Choosing any auxiliary solution of Eq. (30) defines an $O(32)$-equivariant $B^{\mathrm{aux},I} = G^{IJ}\partial_J A$. On $W = \mathcal{P}_4^{G_P}$, Proposition 1(b) gives $S^{\mathrm{aux}}_{ij} = 0$, so $B^{\mathrm{aux}}|_W = \beta|_W$; by $G_P$-equivariance, $\partial A(\lambda) \in W$ and $G^{IJ}(\lambda)$ preserves the orthogonal splitting $W \oplus W^\perp$, so $\beta|_W$ is gradient through six loops (conditional on [11]) regardless of the physical values of the $S_{ij}$ coefficients. We do not use this remark as a premise in any theorem below; at $L = 1, 2$ we prove the flat-metric gradient identity directly.

**Corollary 1 (conditional $O(32)$ instability).** *Let $\mathcal{F}$ be a three-dimensional $O(32)$-symmetric CFT (with $G_P \subset O(32)$ embedded as above) possessing a spatially parity-even scalar $O(32)$-singlet primary $S$ with $\Delta_S < 3$ and a spatially parity-even scalar $T_4$ primary multiplet with $\Delta_{T_4} < 3$. Then $\mathcal{F}$ contains at least three linearly independent relevant scalar primaries invariant under $G_P$, $C$, and spatial parity (one from $S$ and two degenerate ones from $T_4$, with scaling dimension $\Delta_{T_4}$), and therefore cannot be a critical fixed point with only the thermal relevant direction.*

*Proof.* Restricting $S \oplus T_4$ to $G_P$ yields $1 + \dim T_4^{G_P} = 3$ linearly independent $G_P$-invariant (and, by Proposition 1(c), $C$-invariant) components, each of dimension strictly less than $3$. $\square$

For context (not used as a rigorous proof of $\Delta_{T_4} < 3$ in $d = 3$), [3, Sec. 3.1, p. 12] estimates $y_{4,4} = 3 - \Delta_{T_4} = 0.808(5)$ for $O(32)$, and the large-$N$ expansion of [14, Eq. (2.57)],
$$\Delta_{\varphi^4_{T_4}} = 2 + \frac{160}{3\pi^2 N} - \left(-\frac{128}{\pi^2} + \frac{42496}{27\pi^4}\right)\frac{1}{N^2} + O(N^{-3}),$$
truncated at $O(N^{-2})$ and evaluated at $N = 32$, gives $\Delta_{T_4} \approx 2.165754592$ and $y_{4,4} \approx 0.8342454076$ (`verify.py` section `[1]`).

---

## 3. Stability Cone, Tree-Level Vacua, Hessians, and Lipatov Bound

Introduce the $O(32)$-orthogonal coordinates $(v_0, v_1, v_2)$ and $G$-orthonormal coordinates $(y_0, y_1, y_2)$ via $V_4 = v_0 I_1^2 + v_1 Q_1 + v_2 Q_2$:
$$v_0 = u_1 + \frac{8}{17} u_2, \quad v_1 = u_2, \quad v_2 = x, \qquad y_0 = \sqrt{34}\,v_0, \quad y_1 = \sqrt{\frac{450}{17}}\,u_2, \quad y_2 = \sqrt{3}\,x,$$
so that $g^T G g = y_0^2 + R^2$ with $R^2 = y_1^2 + y_2^2 = \frac{450}{17} u_2^2 + 3 x^2$, and set $\hat w = y_0 / R$ for $R > 0$. Define the three linear functionals
$$f_1(g) = u_1 + u_2, \qquad f_2(g) = u_1 + \frac{1}{4} u_2 - \frac{1}{8} x, \qquad f_3(g) = u_1 + \frac{1}{4} u_2 + \frac{1}{8} x.$$

**Theorem 1.**
*(a) Exact extrema and simplicial stability cone.* For every $g = (u_1, u_2, x) \in \mathbb{R}^3$,
$$q_{\min}(g) := \min_{I_1(\Phi)=1} V_4(\Phi) = \min(f_1, f_2, f_3), \qquad q_{\max}(g) := \max_{I_1(\Phi)=1} V_4(\Phi) = \max(f_1, f_2, f_3).$$
Thus $V_4 \ge 0$ on $M_4(\mathbb{C})$ if and only if $g \in \mathcal{C} := \{f_1 \ge 0, f_2 \ge 0, f_3 \ge 0\}$, and $m^2 I_1 + V_4$ is bounded below for all $m^2 \in \mathbb{R}$ if and only if $g \in \operatorname{int}\mathcal{C} = \{f_1, f_2, f_3 > 0\}$. The cone $\mathcal{C}$ is simplicial (facet-matrix determinant $-3/16$), generated by the three extreme rays $(1, -1, 6)$, $(1, -1, -6)$, and $(-1, 4, 0)$. Moreover $v_0 = \frac{5}{17} f_1 + \frac{6}{17} f_2 + \frac{6}{17} f_3$, every $g \in \partial\mathcal{C}\setminus\{0\}$ has $R > 0$ and $\hat w \in [1/4, 3/5]$ (with both endpoints attained), and every $g \in \mathcal{C}$ satisfies $R \le 4 y_0$ (so $\hat w \ge 1/4$ whenever $R > 0$).

*(b) Tree-level vacua and 32-mode Hessians.* Let $D_- = \operatorname{diag}(1, 1, 1, -1)$. For $g \in \operatorname{int}\mathcal{C}$ and $m^2 < 0$, the global minimum of $V = m^2 I_1 + V_4$ is $-m^4/(4 q_{\min})$, attained at $I_1 = -m^2/(2 q_{\min})$ with $\Phi / \sqrt{I_1}$ lying in:
1. For $x < 0$ and $u_2 + |x|/6 > 0$: the single $G_0$-orbit of $\Phi_0 = \frac{1}{2} I_4$, with $G_0$-stabilizer $\{(U, U)\}/\mathbb{Z}_4 \cong SU(4)_V/\mathbb{Z}_4$ (dimension 15, $P$-even, 15 Nambu–Goldstone bosons).
2. For $x > 0$ and $u_2 + |x|/6 > 0$: the single $G_0$-orbit of $\Phi_0 = \frac{1}{2} D_-$, with $G_0$-stabilizer $\{(U, D_- U D_-)\}/\mathbb{Z}_4 \cong SU(4)/\mathbb{Z}_4$ (dimension 15, $P$-even, 15 Nambu–Goldstone bosons).
3. For $u_2 + |x|/6 < 0$ (any $x$): the single $G_0$-orbit of $\Phi_0 = \operatorname{diag}(1, 0, 0, 0)$, with $G_0$-stabilizer $\{(\operatorname{diag}(e^{i\psi}, V_L), \operatorname{diag}(e^{i\psi}, V_R)) : V_L, V_R \in U(3),\, \det V_L = \det V_R = e^{-i\psi}\}/\mathbb{Z}_4$ (dimension 17, $P$-even, 13 Nambu–Goldstone bosons).
4. For $x \neq 0$ and $u_2 + |x|/6 = 0$: the exact disjoint union of the rank-1 orbit in (3) and the $SU(4)_V$-type orbit in (1) (if $x < 0$) or (2) (if $x > 0$), with no intermediate singular-value configurations.
5. (For $x = 0$: if $u_2 > 0$, all $\Phi_0$ with singular values $(\frac{1}{2})^4$ and arbitrary $\det\Phi_0 \in \frac{1}{16} S^1$, 16 massless modes; if $u_2 = 0$, the entire sphere $I_1 = 1$, 31 massless modes.)

The exact eigenvalues (with multiplicities) of the $32 \times 32$ real Hessian $H_{ij}(\Phi_0) = \partial_{\phi_i}\partial_{\phi_j} V_4(\Phi_0)$ at $I_1 = 1$ are:
- At $\frac{1}{2} I_4$ (upper sign) and $\frac{1}{2} D_-$ (lower sign): $(6 u_1 + \frac{3}{2} u_2 \pm \frac{3}{4} x)^1$, $(2 u_1 + \frac{3}{2} u_2 \mp \frac{1}{4} x)^{15}$, $(2 u_1 + \frac{1}{2} u_2 \pm \frac{1}{4} x)^{15}$, $(2 u_1 + \frac{1}{2} u_2 \mp \frac{3}{4} x)^1$. On the corresponding facet $f_3 = 0$ ($x \le 0$) or $f_2 = 0$ ($x \ge 0$), this reduces to $\{0^{16}, (u_2 + |x|/2)^{15}, |x|^1\}$, with $\operatorname{tr}(H^2) = 15(u_2 + |x|/2)^2 + x^2 = \frac{1}{4}(60 u_2^2 + 60 u_2 |x| + 19 x^2)$.
- At $\operatorname{diag}(1, 0, 0, 0)$: $(6(u_1 + u_2))^1$, $(2(u_1 + u_2))^{13}$, $(2 u_1)^{18}$. On the facet $f_1 = 0$, this reduces to $\{0^{14}, (-2 u_2)^{18}\}$, with $\operatorname{tr}(H^2) = 72 u_2^2$.

*(c) Sharp real-saddle Lipatov bound.* Let $\kappa > 0$ and $q_{\max}(g) > 0$, and consider $S_-[\Phi] = \int_{\mathbb{R}^d} (\frac{1}{2}|\nabla\phi|^2 + \frac{m^2}{2}|\phi|^2 - \kappa V_4(\Phi))\,d^d r$ on $\mathcal{X} = H^1(\mathbb{R}^3; \mathbb{R}^{32})$ ($d = 3$, $m > 0$) or $\mathcal{X} = D^{1,2}(\mathbb{R}^4; \mathbb{R}^{32}) := \{\phi \in L^4(\mathbb{R}^4; \mathbb{R}^{32}) : \nabla\phi \in L^2(\mathbb{R}^4)\}$ ($d = 4$, $m = 0$, excluding nonzero constants). Set $K[\rho] = \int_{\mathbb{R}^d} (|\nabla\rho|^2 + m^2 \rho^2)\,d^d r$ and $S_1^{\min} := \inf_{\rho \neq 0} \frac{3 K[\rho]^2}{2 \|\rho\|_{L^4}^4}$ over the corresponding scalar space. Every nontrivial real stationary point $\phi \in \mathcal{X}$ of $S_-$ satisfies
$$S_-[\Phi] \ge \frac{S_1^{\min}}{6 \kappa q_{\max}(g)}.$$
Whenever $\rho_*$ is a scalar minimizer normalized by $(-\Delta + m^2)\rho_* = \frac{1}{6}\rho_*^3$ (so $S_1[\rho_*] = S_1^{\min}$) and $\Phi_0$ satisfies $I_1(\Phi_0) = 1$, $V_4(\Phi_0) = q_{\max}(g)$, equality is attained by the exact 32-component stationary point $\Phi_* = (12 \kappa q_{\max}(g))^{-1/2} \rho_* \Phi_0$. In $d = 4$, $m = 0$, the Fubini–Lipatov profile $\rho_*(r) = 4\sqrt{3}/(1 + |r|^2)$ yields $S_1^{\min} = 16\pi^2$ (by the sharp Sobolev inequality on $D^{1,2}(\mathbb{R}^4)$), hence $S_-[\Phi_*] = [6\kappa q_{\max}(\hat g)]^{-1}$ and $A_{\overline{\mathrm{MS}}}(\hat g) = 6 q_{\max}(\hat g)$. In $d = 3$, $m = 1$, setting $a = 1/S_1^{\min}$ gives $A(\bar u, \bar v, \bar w) = \frac{6\pi a}{5}\max(\bar u + \bar v, \bar u + \frac{\bar v}{4} + \frac{|\bar w|}{2})$. (This bound controls only real finite-action saddles of $S_-$; it does not prove Borel summability or exclude complex saddles or renormalons.)

*Proof.* (a) For $I_1(\Phi) = 1$, let $s_1, \dots, s_4 \ge 0$ be the singular values of $\Phi$, $p_i = s_i^2$ ($\sum_i p_i = 1$), $S = \tilde I_2 = \sum_i p_i^2$, $P_0 = s_1 s_2 s_3 s_4 = \sqrt{p_1 p_2 p_3 p_4}$, and $c = I_{\det} = 2 P_0 \cos\theta$. Cauchy–Schwarz gives $S \ge \frac{1}{4}$, with equality iff $p = (\frac{1}{4})^4$. The six-term AM–GM inequality gives
$$1 - S = 2 \sum_{1 \le i < j \le 4} p_i p_j \ge 12 \Bigl(\prod_{1 \le i < j \le 4} p_i p_j\Bigr)^{1/6} = 12 (p_1 p_2 p_3 p_4)^{1/2} = 12 P_0 \ge 6 |c|.$$
Equality in $1 - S = 12 P_0$ holds iff all six products $p_i p_j$ share a common value $c_0 \ge 0$: if $c_0 = 0$, at most one $p_i$ is nonzero, so $p$ is a permutation of $(1, 0, 0, 0)$; if $c_0 > 0$, all $p_i > 0$ and $p_i p_k = p_j p_k$ forces $p = (\frac{1}{4})^4$. Define
$$\mu_1 = \frac{4}{3}\Bigl(S - \frac{1}{4}\Bigr) \ge 0, \qquad \mu_2 = \frac{2}{3}(1 - S) - 4 c \ge 0, \qquad \mu_3 = \frac{2}{3}(1 - S) + 4 c \ge 0.$$
Then $\mu_1 + \mu_2 + \mu_3 = 1$ and $V_4(\Phi) = u_1 + u_2 S + x c = \mu_1 f_1 + \mu_2 f_2 + \mu_3 f_3$, so $(S, c)$ lies in the triangle $\mathcal{T} = \operatorname{conv}\{(1,0), (\frac{1}{4}, -\frac{1}{8}), (\frac{1}{4}, \frac{1}{8})\}$. All three vertices are attained at $\operatorname{diag}(1,0,0,0)$, $\frac{1}{2} D_-$, and $\frac{1}{2} I_4$, respectively, giving $q_{\min} = \min(f_1, f_2, f_3)$ and $q_{\max} = \max(f_1, f_2, f_3)$. The facet-matrix determinant, extreme rays, and $v_0 = \frac{5}{17} f_1 + \frac{6}{17} f_2 + \frac{6}{17} f_3$ are immediate linear algebra (checked in `verify.py` section `[2]`).

For $g \in \partial\mathcal{C}\setminus\{0\}$, if $R = 0$ then $u_2 = x = 0$ and $0 = q_{\min} = u_1$, impossible; so $R > 0$. By $\tau$-symmetry take $x \ge 0$, so $q_{\min} = \min(f_1, f_2)$ and $f_1 - f_2 = \frac{3}{4}(u_2 + x/6)$. If $x = 0$, then $u_2 > 0$ gives $u_1 = -u_2/4$, $v_0 = \frac{15}{68} u_2$, $\hat w^2 = 34 \cdot \frac{1}{544} = \frac{1}{16}$ ($\hat w = \frac{1}{4}$), while $u_2 < 0$ gives $u_1 = -u_2$, $v_0 = -\frac{9}{17} u_2 > 0$, $\hat w^2 = 34 \cdot \frac{9}{850} = \frac{9}{25}$ ($\hat w = \frac{3}{5}$). If $x > 0$, put $q = u_2 / x$ and $w^2 = v_0^2 / R^2 = \hat w^2 / 34$:
- On $f_2 = 0$ ($q \ge -\frac{1}{6}$): $v_0/x = \frac{1}{8} + \frac{15}{68} q > 0$ and $(16 y_0^2 - R^2)/x^2 = 30 q + \frac{11}{2} \ge \frac{1}{2} > 0$. The critical points of $w^2_{\mathrm{iso}}(q)$ are $q = -\frac{17}{30} < -\frac{1}{6}$ and $q = \frac{1}{5}$, with $w^2_{\mathrm{iso}}(-\frac{1}{6}) = \frac{9}{4318}$, $w^2_{\mathrm{iso}}(\frac{1}{5}) = \frac{23}{3264} < \frac{9}{850}$, and $\lim_{q\to+\infty} w^2_{\mathrm{iso}}(q) = \frac{1}{544}$.
- On $f_1 = 0$ ($q \le -\frac{1}{6}$): $v_0/x = -\frac{9}{17} q > 0$ and $(16 y_0^2 - R^2)/x^2 = 126 q^2 - 3 \ge \frac{1}{2} > 0$. Here $w^2_{\mathrm{r1}}(q)$ has unique critical point $q = 0$, decreases on $(-\infty, -\frac{1}{6}]$ from $\lim_{q\to-\infty} w^2_{\mathrm{r1}}(q) = \frac{9}{850}$ to $w^2_{\mathrm{r1}}(-\frac{1}{6}) = \frac{9}{4318}$.

Thus $\hat w \in [\frac{1}{4}, \frac{3}{5}]$ on $\partial\mathcal{C}\setminus\{0\}$. For any $g \in \mathcal{C}$ with $R > 0$, shifting $u_1 \mapsto u_1 - q_{\min}(g)$ fixes $R$, places $g$ on $\partial\mathcal{C}\setminus\{0\}$, and lowers $v_0$ by $q_{\min}(g) \ge 0$, so $y_0 \ge R/4$ (and trivially $R \le 4 y_0$ when $R = 0$).

(b) Writing $V(\Phi) = m^2 I_1 + I_1^2 V_4(\Phi/\sqrt{I_1})$ reduces minimization to $V_4$ on $\{I_1 = 1\}$. The barycentric identity $V_4 = \mu_1 f_1 + \mu_2 f_2 + \mu_3 f_3$ and the SVD $U_L^\dagger \Phi_0 U_R = \operatorname{diag}(s_1, s_2, s_3, e^{i\theta} s_4)$ determine the orbits directly: for $p = (\frac{1}{4})^4$ and $c = \pm \frac{1}{8}$, $\cos\theta = \pm 1$ fixes $e^{i\theta} = \pm 1$, giving $\frac{1}{2} I_4$ or $\frac{1}{2} D_-$; for $p = (1, 0, 0, 0)$, $s_4 = 0$ absorbs $e^{i\theta}$, giving $\operatorname{diag}(1, 0, 0, 0)$. For $x > 0$ and $u_2 + x/6 = 0$, $f_1 = f_2 < f_3$, so $V_4 = f_1$ iff $\mu_3 = 0$, i.e., $c = -(1 - S)/6$, forcing $1 - S = 12 P_0$ and (if $P_0 > 0$) $\cos\theta = -1$; by the AM–GM equality case, only $(1, 0)$ and $(\frac{1}{4}, -\frac{1}{8})$ occur (and symmetrically for $x < 0$). All three representatives are Hermitian ($P$-even); the stabilizer dimensions are $15$ and $1 + 8 + 8 = 17$, giving $30 - 15 = 15$ and $30 - 17 = 13$ broken generators. The three $32 \times 32$ symbolic Hessians decompose into connected-component blocks of size at most 4, and their exact characteristic polynomials over $\mathbb{Q}[u_1, u_2, x]$ (together with the facet reductions and $\operatorname{tr}(H^2)$) are verified in `verify.py` section `[2]`. (In the broken phase, normalized to $I_1 = 1$ where $m^2 = -2 q_{\min}$, adding $m^2 I_{32} = -2 q_{\min} I_{32}$ yields the stated massless multiplicities and strictly positive remaining masses: $4 f_i$, $u_2 + |x|/2 > u_2 + |x|/6 > 0$, $|x|$, and $-2 u_2 > 0$; for general $m^2 < 0$, the full Hessian rescales by $I_1 = -m^2/(2 q_{\min})$.)

(c) Let $W[\phi] = \int V_4(\Phi)\,d^d r$. Stationarity of $\lambda \mapsto S_-[\lambda \Phi]$ at $\lambda = 1$ gives $K[\phi] = 4\kappa W[\phi]$. Since $\phi \neq 0$ implies $K[\phi] > 0$, we have $W[\phi] > 0$ and $S_-[\Phi] = \frac{1}{4} K[\phi] = \frac{K[\phi]^2}{16\kappa W[\phi]}$. Set $\rho = |\phi| = \sqrt{2 I_1} \ge 0$. By part (a), $V_4(\Phi) \le q_{\max} I_1^2 = \frac{1}{4} q_{\max} \rho^4$, so $W[\phi] \le \frac{1}{4} q_{\max} \|\rho\|_{L^4}^4$. For $\delta > 0$, $\rho_\delta = (|\phi|^2 + \delta^2)^{1/2} - \delta$ (which satisfies $0 \le \rho_\delta \le |\phi|$, so $\rho_\delta \in H^1(\mathbb{R}^3)$ in $d = 3$ and $\rho_\delta \in D^{1,2}(\mathbb{R}^4)$ in $d = 4$) obeys $|\nabla\rho_\delta| = |\sum_i \phi_i \nabla\phi_i|/(|\phi|^2 + \delta^2)^{1/2} \le |\nabla\phi|$ by Cauchy–Schwarz; letting $\delta \downarrow 0$ gives $|\nabla\rho| \le |\nabla\phi|$ a.e. and $K[\rho] \le K[\phi]$. Hence
$$S_-[\Phi] \ge \frac{K[\rho]^2}{4\kappa q_{\max} \|\rho\|_{L^4}^4} = \frac{1}{6\kappa q_{\max}} \cdot \frac{3 K[\rho]^2}{2 \|\rho\|_{L^4}^4} \ge \frac{S_1^{\min}}{6\kappa q_{\max}}.$$
For $\hat n = \phi_0/\sqrt{2}$ ($|\hat n| = 1$), $\hat n$ (i.e., $\Phi_0/\sqrt{2}$) maximizes $V_4$ on $|\phi| = 1$ with $V_4(\hat n) = \frac{1}{4} q_{\max}$, so Lagrange multipliers and Euler's theorem give $\nabla_\phi V_4(\hat n) = q_{\max} \hat n$. Setting $\phi_* = c \rho_* \hat n$ with $c = (6\kappa q_{\max})^{-1/2}$ (so $\Phi_* = (12\kappa q_{\max})^{-1/2} \rho_* \Phi_0$) gives $\kappa \nabla_\phi V_4(\phi_*) = \kappa c^3 q_{\max} \rho_*^3 \hat n = \frac{1}{6} c \rho_*^3 \hat n = (-\Delta + m^2)\phi_*$, with $S_-[\Phi_*] = c^2 S_1^{\min}$. In $d = 4$, $m = 0$, $\Delta \rho_* + \frac{1}{6}\rho_*^3 = 0$ and $S_1[\rho_*] = 16\pi^2$ are verified symbolically in `verify.py` section `[2]`; for $\hat u_2 = \hat x = 0$, $A_{\overline{\mathrm{MS}}} = 6\hat u_1 = g_{\mathrm{KP}}$ matches [6, Sec. IV.B] ($\beta_k^{\mathrm{MS}} \sim k!\,k^{3+n/2} C_\beta$). In $d = 3$, $m = 1$, substituting $u_1 = \frac{\pi}{5}\bar u$, $u_2 = \frac{\pi}{5}\bar v$, $x = \frac{4\pi}{5}\bar w$ reproduces [3, Eq. (4.9)] (where $a = 0.00881962\dots$ [3, Sec. 2.3]). $\square$

---

## 4. Exact One-Loop RG Flow in $d = 4 - \epsilon$

At one loop, $\beta_{\hat g_i}^{\le 1} = -\epsilon \hat g_i + \beta_{\hat g_i}^{(1)}(\hat g)$ with
$$\beta_{\hat u_1}^{(1)} = 80 \hat u_1^2 + 64 \hat u_1 \hat u_2 + 12 \hat u_2^2 + 2 \hat x^2, \qquad \beta_{\hat u_2}^{(1)} = 24 \hat u_1 \hat u_2 + 32 \hat u_2^2 - 2 \hat x^2, \qquad \beta_{\hat x}^{(1)} = 24 \hat x (\hat u_1 - \hat u_2),$$
which under $(u, v, w) = (4\hat u_1, 4\hat u_2, \hat x)$ matches [4, App. A, Eq. (A2)]. In the $O(32)$-orthogonal coordinates $(\hat v_0, \hat v_1, \hat v_2) = (\hat u_1 + \frac{8}{17}\hat u_2, \hat u_2, \hat x)$ with $R^2 = \frac{450}{17}\hat v_1^2 + 3 \hat v_2^2$,
$$\beta_{\hat v_0}^{(1)} = 80 \hat v_0^2 + \frac{6}{17} R^2, \qquad \beta_{\hat v_1}^{(1)} = 24 \hat v_0 \hat v_1 + \frac{352}{17} \hat v_1^2 - 2 \hat v_2^2, \qquad \beta_{\hat v_2}^{(1)} = 24 \hat v_0 \hat v_2 - \frac{600}{17} \hat v_1 \hat v_2,$$
and $\frac{450}{17}\hat v_1 \beta_{\hat v_1}^{(1)} + 3 \hat v_2 \beta_{\hat v_2}^{(1)} = 24 \hat v_0 R^2 + C_3(\hat v_1, \hat v_2)$ with $C_3 = \frac{158400}{289}\hat v_1^3 - \frac{2700}{17}\hat v_1 \hat v_2^2$. Throughout Sections 4 and 6, $y = (\sqrt{34}\,\hat v_0, \sqrt{450/17}\,\hat v_1, \sqrt{3}\,\hat v_2)$ denotes the $G$-orthonormal rescaled couplings, $\|y\|^2 = y_0^2 + R^2$, and $\hat w = y_0/R$.

**Theorem 2 (one-loop $\overline{\mathrm{MS}}$ flow).**
*(a) Complete complex fixed-point classification.* For $\epsilon \neq 0$, the system $\beta^{\le 1}(\hat g) = 0$ has exactly 8 solutions in $\mathbb{C}^3$ (saturating the Bézout bound $2^3 = 8$), all simple, given in units of $\tilde g = \hat g / \epsilon$ and $\tilde\omega = \omega / \epsilon$:
1. **Gaussian** (1, real): $(0, 0, 0)$, $\tilde\omega = (-1, -1, -1)$.
2. **$O(32)$** (1, real): $(\frac{1}{80}, 0, 0)$, $\tilde\omega = (1, -\frac{7}{10}, -\frac{7}{10})$, with Rychkov–Stergiou invariant $S = \tilde\lambda_{ijkl}^2 = \frac{384 \cdot 34}{80^2} = \frac{51}{25} < \frac{32}{8} = 4$ [12, Sec. 5, Eq. (5.2)].
3. **$U(4)\times U(4)$ pair** (2, non-real, $\sigma \in \{+1, -1\}$): $\tilde u_1 = -\frac{7}{1240} + \sigma \frac{i\sqrt{26}}{310}$, $\tilde u_2 = \frac{11}{310} - \sigma \frac{3i\sqrt{26}}{1240}$, $\tilde x = 0$ (roots of $4960 \tilde u_2^2 - 352 \tilde u_2 + 7 = 0$), with $\tilde\omega = \bigl(1,\, \frac{78}{155} + \sigma\frac{44 i\sqrt{26}}{155},\, -\frac{308}{155} + \sigma\frac{21 i\sqrt{26}}{155}\bigr)$.
4. **$SU(4)\times SU(4)$ quartet** (4, non-real, $\sigma, \sigma_x \in \{+1, -1\}$): $\tilde u_1 = \frac{7}{318} + \sigma\frac{i\sqrt{13}}{424}$, $\tilde u_2 = -\frac{25}{1272} + \sigma\frac{i\sqrt{13}}{424}$, $\tilde x = 2\sigma_x \sqrt{7}\,\tilde u_2$ (roots of $15264 \tilde u_2^2 + 600 \tilde u_2 + 7 = 0$), with $\tilde\omega = \bigl(1,\, \frac{39}{53} + \sigma\frac{25 i\sqrt{13}}{53},\, -\frac{350}{159} + \sigma\frac{14 i\sqrt{13}}{53}\bigr)$.

In particular, for $\epsilon > 0$ there is no IR-stable real one-loop fixed point (consistent with Michel's bound of at most one [24]). (For $\epsilon = 0$, the unique real fixed point is the origin.)

*(b) Uniform Lyapunov gap and finite-time transverse exit.* For all $y \in \mathbb{R}^3$ with $R > 0$,
$$\max_{R > 0} \frac{C_3^2}{R^6} = \frac{61952}{3825} < \frac{1344}{17}, \qquad N^{(1)}(y) := R^2 \beta_{y_0}^{(1)} - y_0(y_1 \beta_{y_1}^{(1)} + y_2 \beta_{y_2}^{(1)}) \ge q_* R^2 \|y\|^2,$$
where
$$q_* = \frac{1}{2}\left(\frac{68}{\sqrt{34}} - \sqrt{\frac{279752}{3825}}\right) = [1.55492050529 \pm 2.09 \times 10^{-12}] > 0.$$
For every $\epsilon \ge 0$ and every initial point $\hat g_0 \in \mathcal{C}$ with $(\hat u_{2,0}, \hat x_0) \neq (0, 0)$, the IR trajectory $d\hat g/dt = -\beta^{\le 1}(\hat g)$ stays bounded in $\mathcal{C} \cap \{y_0 \le \max(y_0(0), \frac{\sqrt{34}}{80}\epsilon)\}$ without hitting the $O(32)$ axis, reaches $\partial\mathcal{C}\setminus\{0\}$ at a finite time $t_{\mathrm{exit}} \ge 0$ (with $t_{\mathrm{exit}} > 0$ if $\hat g_0 \in \operatorname{int}\mathcal{C}$), exits $\mathcal{C}$ transversely with $df_i/dt = -\beta^{(1)}(f_i) = -\frac{1}{2}\operatorname{tr}(\hat H_i^2) < 0$ on every active facet $f_i = 0$, and never re-enters $\mathcal{C}$ for any $t > t_{\mathrm{exit}}$ in its maximal interval of existence.

*(c) Exit-facet partition.* For $\hat x_0 > 0$, $\hat x(t) > 0$ along the flow and $q = \hat u_2 / \hat x$ obeys $dq/dt = -2\hat x(28 q^2 - 1)$, so $\hat x = \pm 2\sqrt{7}\,\hat u_2$ are invariant planes. For $\epsilon \ge 0$ and $\hat g_0 \in \operatorname{int}\mathcal{C}$ with $\hat x_0 > 0$:
- if $q_0 \ge -\frac{1}{6}$, the trajectory exits strictly through the open $SU(4)_V$-type facet $\{f_2 = 0 < \min(f_1, f_3)\}$;
- if $q_0 \le -\frac{1}{2\sqrt{7}}$ ($\approx -0.188982$), the trajectory exits strictly through the open rank-1 facet $\{f_1 = 0 < \min(f_2, f_3)\}$;
- the intermediate wedge $\operatorname{int}\mathcal{C} \cap \{\hat x > 0,\, -\frac{1}{2\sqrt{7}} < q < -\frac{1}{6}\}$ contains nonempty open subsets exiting strictly through $\{f_2 = 0\}$ and nonempty open subsets exiting strictly through $\{f_1 = 0\}$ (as well as trajectories hitting the ridge $f_1 = f_2 = 0$, where $\beta^{(1)}(f_1) = \hat x^2$, $\beta^{(1)}(f_2) = \frac{4}{3}\hat x^2$, and $dq/dt = \frac{4}{9}\hat x$).

For $\hat x_0 < 0$, the same partition holds with $q = \hat u_2 / |\hat x|$ and $f_2$ replaced by $f_3$.

*Proof.* (a) Rescale to $\epsilon = 1$. If $\tilde x = 0$ and $\tilde u_2 = 0$, $-\tilde u_1 + 80\tilde u_1^2 = 0$ gives $\tilde u_1 \in \{0, \frac{1}{80}\}$. If $\tilde x = 0$ and $\tilde u_2 \neq 0$, $\beta_{\tilde u_2}/\tilde u_2 = 0$ gives $\tilde u_1 = (1 - 32\tilde u_2)/24$, and $72\beta_{\tilde u_1} = 4960\tilde u_2^2 - 352\tilde u_2 + 7 = 0$ gives the $U(4)\times U(4)$ pair. If $\tilde x \neq 0$, $\beta_{\tilde x}/\tilde x = 0$ gives $\tilde u_1 = \tilde u_2 + \frac{1}{24}$; substituting into $\beta_{\tilde u_2} = 0$ gives $56\tilde u_2^2 - 2\tilde x^2 = 0$, i.e., $\tilde x = \pm 2\sqrt{7}\,\tilde u_2$; substituting into $72\beta_{\tilde u_1} = 0$ gives $15264\tilde u_2^2 + 600\tilde u_2 + 7 = 0$, yielding the quartet (both roots have $\tilde u_2 \neq 0$, so $\tilde x \neq 0$). All residuals and exact characteristic polynomials are checked in `verify.py` section `[2]`. For $\epsilon = 0$, $\beta_{\hat v_0}^{(1)} = 80\hat v_0^2 + \frac{6}{17} R^2 = 0$ forces $\hat v_0 = R = 0$.

(b) For $\hat v_1 = 0$, $C_3 = 0$. For $\hat v_1 \neq 0$, set $z = \hat v_2^2 / \hat v_1^2 \ge 0$ and $\varphi(z) = C_3^2 / R^6 = (\frac{158400}{289} - \frac{2700}{17} z)^2 / (\frac{450}{17} + 3 z)^3$. The roots of $\varphi'(z) = 0$ are $z = \frac{176}{51}$ and $z = 28$, with $\varphi(0) = \frac{61952}{3825}$, $\varphi(\frac{176}{51}) = 0$, $\varphi(28) = \frac{60000}{5321} < \frac{61952}{3825}$, and $\lim_{z\to\infty}\varphi(z) = 0$. Hence $|C_3|/R^3 \le c_q := \sqrt{61952/3825}$. In $y$-coordinates, $\beta_{y_0}^{(1)} = \frac{80}{\sqrt{34}} y_0^2 + \frac{12}{\sqrt{34}} R^2$ and $y_1 \beta_{y_1}^{(1)} + y_2 \beta_{y_2}^{(1)} = \frac{24}{\sqrt{34}} y_0 R^2 + C_3$, so
$$\frac{N^{(1)}(y)}{R^2} = a_q y_0^2 - \frac{C_3}{R^3} y_0 R + b_q R^2, \qquad a_q = \frac{56}{\sqrt{34}}, \quad b_q = \frac{12}{\sqrt{34}}.$$
Since $4 a_q b_q = \frac{1344}{17} > c_q^2$ (discriminant gaps $-\frac{14144}{225}$ at $z = 0$ and $-\frac{21216}{313}$ at $z = 28$), the smaller eigenvalue of $\bigl(\begin{smallmatrix} a_q & -c/2 \\ -c/2 & b_q \end{smallmatrix}\bigr)$ for $|c| \le c_q$ is bounded below by $\frac{1}{2}(a_q + b_q - \sqrt{(a_q - b_q)^2 + c_q^2}) = q_*$, using $\frac{44^2}{34} + \frac{61952}{3825} = \frac{279752}{3825}$.

Because the linear $-\epsilon y$ term cancels in $R^2 \beta_{y_0}^{\le 1} - y_0(y_1 \beta_{y_1}^{\le 1} + y_2 \beta_{y_2}^{\le 1}) = N^{(1)}(y)$, while $y(t) \in \mathcal{C}$ and $R(t) > 0$ we have:
1. $dy_0/dt = \epsilon y_0 - \frac{80}{\sqrt{34}} y_0^2 - \frac{12}{\sqrt{34}} R^2 \le y_0(\epsilon - \frac{80}{\sqrt{34}} y_0)$, so $y_0(t) \le M := \max(y_0(0), \frac{\sqrt{34}}{80}\epsilon)$. By Theorem 1(a), $R(t) \le 4 y_0(t) \le 4 M$, so $y(t)$ lies in a compact set and cannot blow up inside $\mathcal{C}$.
2. $\frac{d\hat w}{dt} = -\frac{N^{(1)}(y)}{R^3} \le -q_* \frac{\|y\|^2}{R} = -q_* R (1 + \hat w^2) < 0$.
3. Since $\epsilon \ge 0$, $\frac{d\ln R}{dt} = \epsilon - \frac{24}{\sqrt{34}} y_0 - \frac{C_3}{R^2} \ge -K_1 \|y\|$ with $K_1 = \frac{24}{\sqrt{34}} + c_q$. Dividing by $-\frac{d\hat w}{dt} \ge q_* \|y\| \sqrt{1 + \hat w^2}$ yields $\frac{d\ln R}{d(-\hat w)} \ge -\frac{K_1}{q_* \sqrt{1 + \hat w^2}}$. Integrating from $\hat w(0)$ down to $\hat w(t) \ge \frac{1}{4}$ gives
$$R(t) \ge R_{\min} := R(0) \exp\!\left(-\frac{K_1}{q_*}\bigl(\operatorname{arsinh}\hat w(0) - \operatorname{arsinh}\tfrac{1}{4}\bigr)\right) > 0.$$
4. Therefore $\frac{d}{dt}\arctan\hat w(t) \le -q_* R_{\min}$. Since $\hat w \ge \frac{1}{4}$ on $\mathcal{C}\setminus\{R=0\}$, the trajectory cannot remain in $\mathcal{C}$ past $t_{\max} = (\arctan\hat w(0) - \arctan\frac{1}{4})/(q_* R_{\min})$.

For any fixed $\Phi_0$ with $I_1(\Phi_0) = 1$, contracting $\beta^{(1)}_{ijkl} = \hat\lambda_{ijmn}\hat\lambda_{mnkl} + \text{2 perms.}$ with $\frac{1}{24}\phi_{0,i}\phi_{0,j}\phi_{0,k}\phi_{0,l}$ gives $\beta^{(1)}(V_4(\Phi_0)) = \frac{1}{8}(\hat\lambda_{ijmn}\phi_{0,m}\phi_{0,n})^2 = \frac{1}{2}\operatorname{tr}(\hat H(\Phi_0)^2) \ge 0$ (cf. [12, Sec. 2, Eq. (2.4)]). Applying this to the three vertex matrices of Theorem 1(b), on $\partial\mathcal{C}\setminus\{0\}$ each active facet has $\operatorname{tr}(\hat H_i^2) > 0$: on $f_2 = 0$ ($x \ge 0$), $15(\hat u_2 + \hat x/2)^2 + \hat x^2 = 0$ forces $\hat x = \hat u_2 = \hat u_1 = 0$; on $f_1 = 0$ ($\hat u_2 \le -|\hat x|/6$), $72\hat u_2^2 = 0$ forces $\hat u_2 = \hat x = \hat u_1 = 0$. Hence at the first boundary time $t_{\mathrm{exit}}$, $df_i/dt = -\frac{1}{2}\operatorname{tr}(\hat H_i^2) < 0$ on every active facet, so $f_i(\hat g(t_1)) < 0$ for $t_1$ slightly above $t_{\mathrm{exit}}$. Since $\frac{d}{dt}(e^{-\epsilon t} f_i(\hat g(t))) = -\frac{1}{2} e^{-\epsilon t} \operatorname{tr}(\hat H(\Phi_0)^2) \le 0$ for all $t$, we have $f_i(\hat g(t)) \le e^{\epsilon(t-t_1)} f_i(\hat g(t_1)) < 0$ for all $t \ge t_1$, excluding re-entry.

(c) Since $d\hat x/dt = \hat x(\epsilon - 24(\hat u_1 - \hat u_2))$, $\hat x_0 > 0$ implies $\hat x(t) > 0$ and $f_3 - f_2 = \hat x/4 > 0$. Direct differentiation yields $dq/dt = -(\beta_{\hat u_2}^{(1)}\hat x - \hat u_2 \beta_{\hat x}^{(1)})/\hat x^2 = -2\hat x(28 q^2 - 1)$, and $f_1 - f_2 = \frac{3}{4}\hat x(q + \frac{1}{6})$. Since $28 < 36$, $-\frac{1}{2\sqrt{7}} < -\frac{1}{6} < \frac{1}{2\sqrt{7}}$. At $q = -\frac{1}{6}$, $dq/dt = \frac{4}{9}\hat x > 0$, so $q_0 \ge -\frac{1}{6}$ implies $q(t) > -\frac{1}{6}$ for all $t > 0$, hence $f_1 > f_2$ at $t_{\mathrm{exit}} > 0$. Since $q = -\frac{1}{2\sqrt{7}}$ is invariant, $q_0 \le -\frac{1}{2\sqrt{7}}$ implies $q(t) \le -\frac{1}{2\sqrt{7}} < -\frac{1}{6}$ for all $t \ge 0$, hence $f_1 < f_2$ at $t_{\mathrm{exit}}$. For the intermediate wedge, take $\hat g_* = (1, -1, 6)$ on the ridge $f_1 = f_2 = 0 < f_3 = \frac{3}{2}$, where $df_1/dt = -36 < 0$, $df_2/dt = -48 < 0$, and $dq/dt = \frac{8}{3} > 0$. Fix $\delta > 0$ small enough that the backward orbit $\hat g(s)$ ($s \in [-\delta, 0)$) stays in $\operatorname{int}\mathcal{C}$ with $q(-\delta) \in (-\frac{1}{2\sqrt{7}}, -\frac{1}{6})$. For sufficiently small $\eta > 0$, the nearby boundary points $\hat g_+^{(\eta)} = (1 - \eta/4, -1 + \eta, 6)$ (with $f_2 = 0 < f_1 = \frac{3}{4}\eta < f_3$) and $\hat g_-^{(\eta)} = (1 + \eta, -1 - \eta, 6)$ (with $f_1 = 0 < f_2 = \frac{3}{4}\eta < f_3$) satisfy $df_2/dt < 0$ and $df_1/dt < 0$, respectively, and by continuous dependence their backward orbits for $s \in [-\delta, 0)$ lie in $\operatorname{int}\mathcal{C}$ (since $e^{-\epsilon s} f_i$ decreases in $s$) with $q(-\delta) \in (-\frac{1}{2\sqrt{7}}, -\frac{1}{6})$. By transversality and continuous dependence, small open balls around $\hat g_\pm^{(\eta)}(-\delta)$ exit strictly through $\{f_2 = 0\}$ and $\{f_1 = 0\}$, respectively. The case $\hat x_0 < 0$ follows from $\tau$. $\square$

*Remark (Gildener–Weinberg interpretation and caveat).* In $d = 4$, along a flat ray $\Phi = \frac{\varphi}{\sqrt{2}}\Phi_0$ ($I_1 = \varphi^2/2$) at the scale $\mu$ where $f_i(\mu) = 0$, the one-loop Coleman–Weinberg / Gildener–Weinberg effective potential [21, 22, 23] has $M^2(\varphi) = \frac{\varphi^2}{2} H_i$ and positive coefficient $B = \frac{1}{256\pi^2}\operatorname{tr}(H_i^2) > 0$ (in unrescaled couplings), matching $\mu\partial_\mu f_i = \frac{1}{32\pi^2}\operatorname{tr}(H_i^2)$ and signaling a fluctuation-induced first-order transition into the $SU(4)_V$-type or rank-1 phase when the exit occurs at weak coupling ($\epsilon \ll 1$). This does not by itself prove a first-order transition at $\epsilon = 1$ ($d = 3$).

---

## 5. Exact Six-Loop $\overline{\mathrm{MS}}$ RG Functions and the $K_{4,4}$ Selection Rule

### 5.1 Contraction method and renormalization-constant assembly

In the Wirtinger basis $(\Phi_{a\alpha}, \bar\Phi_{a\alpha})$, the free contraction is $\langle \Phi_{a\alpha} \bar\Phi_{b\beta} \rangle = \delta_{ab}\delta_{\alpha\beta}$, so each internal edge of a 1PI $\phi^4$ graph is oriented from a $\Phi$ half-edge to a $\bar\Phi$ half-edge. Writing $\hat V_4 = V_4 / (16\pi^2)$, only three vertex types are nonzero:
- $(2, 2)$ vertices (2 $\Phi$, 2 $\bar\Phi$): $\frac{\partial^4 \hat V_4}{\partial\Phi_{a_0\alpha_0}\partial\Phi_{a_1\alpha_1}\partial\bar\Phi_{b_0\beta_0}\partial\bar\Phi_{b_1\beta_1}} = \sum_{\sigma, \tau \in \{0,1\}} 2\bigl(\hat u_1 \mathbf{1}_{\sigma=\tau} + \hat u_2 \mathbf{1}_{\sigma\neq\tau}\bigr)\,\delta_{a_0 b_\sigma}\delta_{a_1 b_{1-\sigma}}\delta_{\alpha_0 \beta_\tau}\delta_{\alpha_1 \beta_{1-\tau}}$;
- $(4, 0)$ vertices (4 $\Phi$): $\hat x\,\epsilon_{a_0 a_1 a_2 a_3}\epsilon_{\alpha_0 \alpha_1 \alpha_2 \alpha_3}$;
- $(0, 4)$ vertices (4 $\bar\Phi$): $\hat x\,\epsilon_{b_0 b_1 b_2 b_3}\epsilon_{\beta_0 \beta_1 \beta_2 \beta_3}$.

For a fixed valid orientation with $k$ vertices of type $(2, 2)$, $n_+$ of type $(4, 0)$, and $n_-$ of type $(0, 4)$, the left ($SU(4)_L$) and right ($SU(4)_R$) index contractions decouple into functions $F_L(\sigma)$ and $F_R(\tau)$ on $\mathbb{F}_2^k$, evaluated by tracing index strands (each closed loop contributes a factor of $4$) and contracting the resulting bipartite multigraph of $n_+$ and $n_-$ Levi–Civita tensors exactly. Using $2(\hat u_1 \mathbf{1}_{\sigma_v=\tau_v} + \hat u_2 \mathbf{1}_{\sigma_v\neq\tau_v}) = \sum_{t_v \in \{0,1\}} (-1)^{t_v(\sigma_v+\tau_v)}(\hat u_1 + (-1)^{t_v}\hat u_2)$, the sum over $\sigma, \tau \in \mathbb{F}_2^k$ becomes
$$\sum_{t \in \mathbb{F}_2^k} \widehat{F}_L(t)\,\widehat{F}_R(t)\,(\hat u_1 + \hat u_2)^{k-|t|}(\hat u_1 - \hat u_2)^{|t|} = \sum_{r=0}^{k} \hat u_1^{k-r}\hat u_2^r \sum_{w=0}^{k} K_r(w; k) \sum_{|t|=w} \widehat{F}_L(t)\,\widehat{F}_R(t),$$
where $\widehat{F}(t) = \sum_{\sigma \in \mathbb{F}_2^k} (-1)^{t\cdot\sigma} F(\sigma)$ is the unnormalized Walsh–Hadamard transform and $K_r(w; k) = \sum_j (-1)^j \binom{w}{j}\binom{k-w}{r-j}$ is the Krawtchouk polynomial.

From `Z.mpl` in the published Kompaniets–Panzer dataset [7] (accompanying [6, App. A]; 67 $Z_2$ graphs and 788 $Z_4$ graphs, with $\pi^4 = 90\zeta_4$, $\pi^6 = 945\zeta_6$, $\pi^8 = 9450\zeta_8$, and $\zeta_{3,5} = \sum_{1 \le m < n} m^{-3} n^{-5} = [0.0377076729848475440113047822937 \pm 4.01 \times 10^{-32}]$), we assemble the minimal-subtraction counterterms (computed in the $G$-scheme of [6, App. A, Eq. (A2)], whose minimal-subtraction $Z$-factors and RG functions coincide with MS and $\overline{\mathrm{MS}}$):
$$Z_2 = 1 + \sum_{L=1}^{6}\sum_{k=1}^{L} \frac{C_k^{(L)}}{\epsilon_{\mathrm{KP}}^k}, \qquad Z_1 = 1 + \sum_{L=1}^{6}\sum_{k=1}^{L} \frac{D_k^{(L)}}{\epsilon_{\mathrm{KP}}^k}, \qquad \hat g_{0,i} = \mu^{2\epsilon_{\mathrm{KP}}} Z_2^{-2}\!\left(\hat g_i + \sum_{L=1}^{6}\sum_{k=1}^{L} \frac{F_{i,k}^{(L)}}{\epsilon_{\mathrm{KP}}^k}\right),$$
with $m_0^2 = m^2 Z_1 Z_2^{-1}$. Here $Z_1$ is obtained from $Z_4$ by the exact dummy-field method [8, Sec. 2, App. A]: introducing a non-propagating scalar $\chi$ with $\lambda_{ij\chi\chi} = m^2 \delta_{ij}$, each vertex $v_m$ of a $Z_4$ graph carrying 2 external legs receives weight $1/\binom{4}{2} = 1/6$ and contracts into a single internal propagator. By Proposition 1(b), $Z_2$ and $Z_1$ are exact multiples of $\delta_{ij}$ with no antisymmetric ambiguity. Differentiating $\hat g_{0,i}$, $Z_2$, and $Z_1$ with respect to $\ln\mu$ at fixed bare parameters gives
$$\gamma_\phi^{(L)} = -L C_1^{(L)}, \qquad \gamma_1^{(L)} = -2L D_1^{(L)}, \qquad \gamma_{m^2}^{(L)} = -\gamma_1^{(L)} + 2\gamma_\phi^{(L)}, \qquad \beta_{\hat g_i}^{(L)} = 2L F_{i,1}^{(L)} + 4\gamma_\phi^{(L)} \hat g_i,$$
and, for every $2 \le L \le 6$ and $1 \le k \le L - 1$, the 75 't Hooft pole equations ($15 \times 5$):
$$\begin{aligned}
2L F_{i,k+1}^{(L)} &= \sum_{\ell=1}^{L-k}\!\left(\sum_{m=1}^{3} \beta_{\hat g_m}^{(\ell)} \partial_{\hat g_m} F_{i,k}^{(L-\ell)} - 4\gamma_\phi^{(\ell)} F_{i,k}^{(L-\ell)}\right) \quad (i = 1, 2, 3), \\
2L C_{k+1}^{(L)} &= \sum_{\ell=1}^{L-k}\!\left(\sum_{m=1}^{3} \beta_{\hat g_m}^{(\ell)} \partial_{\hat g_m} C_k^{(L-\ell)} - 2\gamma_\phi^{(\ell)} C_k^{(L-\ell)}\right), \\
2L D_{k+1}^{(L)} &= \sum_{\ell=1}^{L-k}\!\left(\sum_{m=1}^{3} \beta_{\hat g_m}^{(\ell)} \partial_{\hat g_m} D_k^{(L-\ell)} - \gamma_1^{(\ell)} D_k^{(L-\ell)}\right).
\end{aligned}$$

### 5.2 Exact six-loop RG functions and verification

**Theorem 3 (conditional on the published counterterms [7]).** *Assuming the exactness of the 67 $Z_2$ and 788 $Z_4$ per-graph minimal-subtraction counterterms in `Z.mpl` of [7] (SHA-256 `246a98241344d6244690af96e8b90004488bdfa116674f169695184f81f63f92`), the exact one- through six-loop $\overline{\mathrm{MS}}$ RG functions $\beta_{\hat u_1}^{(L)}, \beta_{\hat u_2}^{(L)}, \beta_{\hat x}^{(L)}, \gamma_\phi^{(L)}, \gamma_{m^2}^{(L)}$ of the $G_P$-invariant $N_f = 4$ chiral LGW theory are given over the 13-element basis $\{1, \zeta_3, \zeta_4, \zeta_5, \zeta_6, \zeta_3^2, \zeta_7, \zeta_3\zeta_4, \zeta_8, \zeta_3\zeta_5, \zeta_{3,5}, \zeta_9, \zeta_3^3\}$ by the 273 nonzero monomials listed verbatim in Appendix A (SHA-256 `bbebb4f6f8fa467c86a6406477da495d40ccb1f616946ec16409143d7bd42ae6`). The per-loop nonzero monomial counts $(\beta_{\hat u_1}, \beta_{\hat u_2}, \beta_{\hat x}, \gamma_\phi, \gamma_{m^2})$ are $(4,3,2,0,2)$, $(6,5,4,4,4)$, $(9,8,6,6,6)$, $(12,11,9,9,9)$, $(16,15,12,12,12)$, and $(20,19,16,16,16)$ for $L = 1, \dots, 6$ (total 273: 112 with $\hat x = 0$, 4 $\hat x$-dependent at $L = 1$, and 157 $\hat x$-dependent at $L = 2, \dots, 6$). Moreover, the one-loop invariant planes $\hat x = \pm 2\sqrt{7}\,\hat u_2$ are broken at two loops:*
$$\left.\bigl(\beta_{\hat x}^{(2)} \mp 2\sqrt{7}\,\beta_{\hat u_2}^{(2)}\bigr)\right|_{\hat x = \pm 2\sqrt{7}\,\hat u_2} = \pm 576\sqrt{7}\,\hat u_2^3.$$

For readability, the exact one- through three-loop expressions are:

$$\begin{aligned}
\beta_{\hat u_1}^{(1)} &= 80\,\hat u_1^2 + 64\,\hat u_1\hat u_2 + 12\,\hat u_2^2 + 2\,\hat x^2, \\
\beta_{\hat u_2}^{(1)} &= 24\,\hat u_1\hat u_2 + 32\,\hat u_2^2 - 2\,\hat x^2, \\
\beta_{\hat x}^{(1)} &= 24\,\hat u_1\hat x - 24\,\hat u_2\hat x, \\
\gamma_{m^2}^{(1)} &= 68\,\hat u_1 + 32\,\hat u_2, \qquad \gamma_\phi^{(1)} = 0, \\
\beta_{\hat u_1}^{(2)} &= -1320\,\hat u_1^3 - 1408\,\hat u_1^2\hat u_2 - 968\,\hat u_1\hat u_2^2 - 108\,\hat u_1\hat x^2 - 384\,\hat u_2^3 - 16\,\hat u_2\hat x^2, \\
\beta_{\hat u_2}^{(2)} &= -968\,\hat u_1^2\hat u_2 - 1408\,\hat u_1\hat u_2^2 + 48\,\hat u_1\hat x^2 - 504\,\hat u_2^3 + 28\,\hat u_2\hat x^2, \\
\beta_{\hat x}^{(2)} &= -968\,\hat u_1^2\hat x - 64\,\hat u_1\hat u_2\hat x + 232\,\hat u_2^2\hat x + 12\,\hat x^3, \\
\gamma_\phi^{(2)} &= 34\,\hat u_1^2 + 32\,\hat u_1\hat u_2 + 34\,\hat u_2^2 + 3\,\hat x^2, \\
\gamma_{m^2}^{(2)} &= -340\,\hat u_1^2 - 320\,\hat u_1\hat u_2 - 340\,\hat u_2^2 - 30\,\hat x^2, \\
\beta_{\hat u_1}^{(3)} &= (66256 + 17472\zeta_3)\,\hat u_1^4 + (123072 + 24576\zeta_3)\,\hat u_1^3\hat u_2 + (120428 + 26496\zeta_3)\,\hat u_1^2\hat u_2^2 + (6706 + 2880\zeta_3)\,\hat u_1^2\hat x^2 \\
  &\quad + (69120 + 18432\zeta_3)\,\hat u_1\hat u_2^3 + (-932 + 768\zeta_3)\,\hat u_1\hat u_2\hat x^2 + (14052 + 7680\zeta_3)\,\hat u_2^4 + (-3236 - 384\zeta_3)\,\hat u_2^2\hat x^2 \\
  &\quad - 79\,\hat x^4, \\
\beta_{\hat u_2}^{(3)} &= (3496 + 17664\zeta_3)\,\hat u_1^3\hat u_2 + (32992 + 36864\zeta_3)\,\hat u_1^2\hat u_2^2 + (-2710 - 1152\zeta_3)\,\hat u_1^2\hat x^2 + (53344 + 30720\zeta_3)\,\hat u_1\hat u_2^3 \\
  &\quad + (-400 - 768\zeta_3)\,\hat u_1\hat u_2\hat x^2 + (16096 + 4608\zeta_3)\,\hat u_2^4 + (1598 + 384\zeta_3)\,\hat u_2^2\hat x^2 + 43\,\hat x^4, \\
\beta_{\hat x}^{(3)} &= (3496 + 17664\zeta_3)\,\hat u_1^3\hat x + (-42888 + 4608\zeta_3)\,\hat u_1^2\hat u_2\hat x + (-23712 - 4608\zeta_3)\,\hat u_1\hat u_2^2\hat x + 2064\,\hat u_1\hat x^3 \\
  &\quad + (-5096 + 1536\zeta_3)\,\hat u_2^3\hat x + 2736\,\hat u_2\hat x^3, \\
\gamma_\phi^{(3)} &= -680\,\hat u_1^3 - 960\,\hat u_1^2\hat u_2 - 690\,\hat u_1\hat u_2^2 - 27\,\hat u_1\hat x^2 - 320\,\hat u_2^3 + 27\,\hat u_2\hat x^2, \\
\gamma_{m^2}^{(3)} &= 40188\,\hat u_1^3 + 56736\,\hat u_1^2\hat u_2 + 42264\,\hat u_1\hat u_2^2 + 1764\,\hat u_1\hat x^2 + 18912\,\hat u_2^3 - 1314\,\hat u_2\hat x^2.
\end{aligned}$$

The complete, untruncated one- through six-loop table (all 273 monomials) is in Appendix A.

*Proof and checks.* Every graph factor is computed in exact rational arithmetic by the Wirtinger / Levi–Civita / Krawtchouk algorithm of Section 5.1 inside `verify.py` section `[3]` (from the embedded `KP6_DATA`, SHA-256 `c1c46c485ba899c0b6e705fc6d7e7486949844942d589dd0b0607f5292f0e689`). The following exact (items 1–7) and certified-ball (item 8) checks all pass inside `verify.py`:
1. **Graph symmetry and structure counts:** $\operatorname{Sym}(G) = E_G!/|\operatorname{Aut}(G)|$ on all 855 graphs (67 $Z_2$ + 788 $Z_4$); nonzero-$1/\epsilon$ $Z_4$ counts $(1, 1, 6, 19, 95, 502)$, asymmetric $Z_2$ counts $(0, 0, 0, 0, 4, 19)$, and total leg-oriented counts $n_\ell = (1, 2, 7, 23, 110, 571)$ matching [8, Sec. 2, Eq. (2.1)].
2. **Per-graph $O(32)$ group factors:** all 855/855 graphs match $C_G(32) \cdot 6^L$ from `Z.mpl` with vanishing $\hat u_2$ projection at $\hat u_2 = \hat x = 0$.
3. **'t Hooft pole equations:** all 75/75 exact polynomial identities ($L = 2, \dots, 6$, poles $\epsilon_{\mathrm{KP}}^{-2}, \dots, \epsilon_{\mathrm{KP}}^{-6}$, for $F_1, F_2, F_3, C, D$) hold identically over all 13 transcendental basis elements.
4. **$O(32)$ symmetry identities ($L = 1, \dots, 6$):** exact $T_4$ degeneracy $[\hat u_1^L \hat u_2]\beta_{\hat u_2}^{(L)} = [\hat u_1^L \hat x]\beta_{\hat x}^{(L)}$; exact $\frac{8}{17}$ shift identities for $\gamma_\phi^{(L)}$, $\gamma_{m^2}^{(L)}$, and $\beta_{\hat v_0}^{(L)}$ (reflecting $\dim T_4^{O(32)} = 0$ so $Q_1$ cannot enter $O(32)$-singlets linearly); and exact $\hat x$-parity.
5. **Published exact series:** $O(32)$ $\beta_{\hat u_1}, \gamma_\phi, \gamma_{m^2}$ ($L = 1, \dots, 6$) against `expanded.mpl` of [7] ([6, Eqs. (16), (18), (19)]); $\Delta_{T_4}(N = 32) = 4 - 2\epsilon + \sum_{L=1}^6 ([\hat u_1^L \hat x]\beta_{\hat x}^{(L)})(\hat u_1^*)^L$ through $O(\epsilon^6)$ against `ONdata.m` [14] (cf. [15]); three-loop $U(4)\times U(4)$ $\beta_u, \beta_v$ against [4, Eqs. (9)–(10)]; three- and four-loop $U(4)\times U(4)$ $\gamma_\phi$ against [10, Eqs. (4.8), (4.12)]; and all 15/15 two-loop 3D MZM coefficients (including all $\hat x \neq 0$ terms) of [3, Eqs. (4.5)–(4.7)] via the exact two-loop scheme-weight conversion $\frac{2}{3}(4 F_{i,1}^{(2)}) + \frac{16}{27}(4\gamma_\phi^{(2)} \hat g_i)$.
6. **Flat-metric gradient checks:** $\partial_j (G\beta)_i = \partial_i (G\beta)_j$ holds identically for full $\beta^{(1)}$ and $\beta^{(2)}$, for the primitive 4-point part $\beta_{\mathrm{prim}}^{(L)}$ at all $L = 1, \dots, 6$, and for the maximal-weight slices $\zeta_3$ ($L = 3$), $\zeta_5$ ($L = 4$), $\zeta_7$ ($L = 5$), and $\zeta_9, \zeta_3^3$ ($L = 6$).
7. **Independent 32-real-scalar contraction:** exact-integer sparse contraction directly of $\lambda_{ijkl}$ agrees on all 5 tensor probes for all 8 nonzero-$1/\epsilon$ $L \le 3$ graphs at $(\hat u_1, \hat u_2, \hat x) = (1, -2, 3)$ and $(2, 3, -1)$, for the 4-loop primitive $W_4$ at $(1, -2, 3)$, and for all 19 nonzero-$1/\epsilon$ $L = 4$ graphs at pure-$\hat x$ $(0, 0, 1)$ (180 probe evaluations in total).
8. **$U(n)\times U(4)$ and six-loop $n_+(4, 4 - \epsilon)$:** evaluating the $\hat x = 0$ sector at $n \in \{1, \dots, 7\}$ (verifying that every $L$-loop graph has at most $L$ closed left-index loops, so exact degree-6 Vandermonde interpolation recovers the exact polynomial in $n$) verifies the $U(1)\times U(4) = O(8)$ reduction in certified `arb` arithmetic ($|\text{diff}| < 10^{-30}$) for $L = 1, \dots, 6$ — checking both the binomial collapse $[\hat u_1^{L+1-r}\hat u_2^r](\beta_{\hat u_1}^{(L)} + \beta_{\hat u_2}^{(L)}) = c_0 \binom{L+1}{r}$ for $0 \le r \le L + 1$ (with $c_0 = [\hat u_1^{L+1}]\beta_{\hat u_1}^{(L)}$ and $[\hat u_1^{L+1}]\beta_{\hat u_2}^{(L)} = 0$) and agreement of $c_0$ with the $O(8)$ beta function from `expanded.mpl` of [7] (`KP_O8_DATA`, rescaled by $6^L$) — and yields the certified saddle-node series around $n_0 = 20 + 6\sqrt{10}$:
$$n_+(4, 4 - \epsilon) = 38.97366596 - 40.23857703\,\epsilon + 9.608553834\,\epsilon^2 + 3.050490738\,\epsilon^3 - 0.6155691374\,\epsilon^4 - 1.369657718\,\epsilon^5 + O(\epsilon^6).$$
Its partial sums at $\epsilon = 1$ are `38.973666`, `-1.2649111`, `8.3436428`, `11.394134`, `10.778564`, `9.4089067`, matching all six entries (`38.9737`, `-1.2649`, `8.3436`, `11.3941`, `10.7786`, `9.4089`) of the $M = 0$ row (columns $L = 0, \dots, 5$) of [9, Table A.12] (labeled `M=0..5` for truncation degree in `check_output.txt`) (and noting that `9.6089` in [4, Eq. (13)] is a last-digit typo for `9.6086`, and `38.975` in [9, Eq. (22)] (repeated in Eq. (A.3)) is a last-digit typo for `38.974`, i.e., `38.9737` to four decimal places).

(As auxiliary development-time cross-checks outside standalone `verify.py`, all 21 $(L, k)$ poles of dummy-field $Z_1$ matched direct contraction of all 621 $Z_1$ entries of `Z.mpl`, and $L = 1, \dots, 5$ matched the general five-loop $\overline{\mathrm{MS}}$ files `beta.m`, `gammaphi.m`, and `gamma2spin0.m` of `EFT-RGE` [16, 17] as well as `MS5loop.py` from `batya239/rg-graph`.) Finally, substituting $\hat x = 2\sqrt{7}\,\hat u_2$ into $\beta_{\hat x}^{(2)} - 2\sqrt{7}\,\beta_{\hat u_2}^{(2)}$ cancels all $\hat u_1^2 \hat u_2$ and $\hat u_1 \hat u_2^2$ terms and yields $576\sqrt{7}\,\hat u_2^3$ (and $-576\sqrt{7}\,\hat u_2^3$ for $\hat x = -2\sqrt{7}\,\hat u_2$ by $\hat x$-parity). $\square$

### 5.3 Bipartiteness and the primitive $K_{4,4}$ selection rule

**Proposition 2.** *Let $G$ be a primitive (subdivergence-free) 1PI 4-point $\phi^4$ graph at loop order $L \ge 2$ ($L + 1$ vertices, $2L$ internal edges).*
1. *If $G$ contributes to the pure-$\hat x$ monomial $\hat x^{L+1}$ in $\beta_{\hat x}^{(L)}$, then $L$ is even and $L \ge 6$. At $L = 6$, the unique such graph is $G = K_{3,4}$ (completion $\hat G = K_{4,4}$, `Z4[6,153]`, Nickel index `e123|456|456|456|e|e|e|`, $\operatorname{Sym}(G) = 1/6$), with exact group factor $24^2 = 576$.*
2. *If $G$ contributes to $\hat x^{L+1}$ in $\beta_{\hat u_i}^{(L)}$ ($i = 1, 2$) or to $\hat u_i \hat x^L$ in $\beta_{\hat x}^{(L)}$, then $L$ is odd and $L \ge 7$.*
3. *Conditional on [7], among the 624 nonzero-$1/\epsilon$ $Z_4$ graphs for $L = 1, \dots, 6$, the primitive counts are $(1, 0, 1, 1, 3, 10)$ and the bipartite counts are $(1, 0, 3, 2, 20, 21)$. The monomial $\hat x^7$ in $\beta_{\hat x}^{(6)}$ is*
$$[\hat x^7]\beta_{\hat x}^{(6)} = \frac{490572}{5} + \frac{16224}{5}\zeta_3 + \frac{149184}{5}\zeta_4 - \frac{382848}{5}\zeta_5 + 11904\zeta_6 + \frac{58368}{5}\zeta_3^2 - \frac{10752}{5}\zeta_7 - \frac{3207168}{5}\zeta_8 + 497664\zeta_3\zeta_5 + \frac{1327104}{5}\zeta_{3,5},$$
*whose entire weight-8 part ($-\frac{3207168}{5}\zeta_8 + 497664\zeta_3\zeta_5 + \frac{1327104}{5}\zeta_{3,5}$) comes solely from $K_{3,4}$, with $\zeta_9, \zeta_3^3, \zeta_3\zeta_4$ absent. Likewise, $\zeta_3$ is absent from $[\hat x^4]\beta_{\hat u_i}^{(3)}$ and $[\hat u_i \hat x^3]\beta_{\hat x}^{(3)}$, $\zeta_4$ and $\zeta_5$ are absent from $[\hat x^5]\beta_{\hat x}^{(4)}$, and $\zeta_7$ is absent from $[\hat x^6]\beta_{\hat u_i}^{(5)}$ and $[\hat u_i \hat x^5]\beta_{\hat x}^{(5)}$.*

*Proof.* Attach all 4 external legs of $G$ to a new vertex $v_\infty$ to obtain a 4-regular multigraph $\hat G$ on $L + 2$ vertices. We first verify that $\hat G$ is simple for $L \ge 2$. A self-loop in $G$ is a tadpole subdivergence; a pair of parallel edges between distinct $u, v \in V(G)$ has $2 < L + 1$ vertices and at most $4$ external half-edges (a proper bubble or sunset subdivergence); and if some $v \in V(G)$ carried $k \ge 2$ external legs, then $S = V(G)\setminus\{v\}$ would have $|S| = L \ge 2$ and $2(4 - k) \le 4$ boundary half-edges. Choosing a minimal subset $C \subseteq S$ with $|C| \ge 2$ and at most $4$ boundary half-edges, $C$ is connected and 1PI (since every vertex has degree 4 and no self-loops, any component or side of a bridge has an even boundary count $\ge 2$; splitting a 4-boundary $C$ into two components gives two 2-boundary subsets of size $\ge 2$, and splitting across a bridge gives external counts $1 + 1$ or $1 + 3$, yielding a 2-boundary side of size $\ge 2$, contradicting minimality), so $C$ is a proper 2- or 4-point subdivergence. Thus $\hat G$ is a simple 4-regular graph.

(1) A pure-$\hat x$ contribution to the $(4, 0)$ amplitude uses $n_+$ vertices of type $(4, 0)$ and $n_-$ of type $(0, 4)$ with $n_+ + n_- = L + 1$ and $4 n_+ - 4 n_- = 4$, so $L$ is even, $n_+ = (L + 2)/2$, and $n_- = L/2$. Every internal edge joins a $+$ vertex to a $-$ vertex, and all 4 external legs attach to $+$ vertices. Placing $v_\infty$ on the $-$ side makes $\hat G$ a simple 4-regular bipartite graph with parts of size $(L + 2)/2$. Hence $(L + 2)/2 \ge 4$, i.e., $L \ge 6$. At $L = 6$, both parts have size 4, forcing $\hat G = K_{4,4}$ and $G = \hat G - v_\infty = K_{3,4}$, with $|\operatorname{Aut}(K_{3,4})| = 4!\,3!$ and $\operatorname{Sym}(K_{3,4}) = 4!/(4!\,3!) = 1/6$.

For the group factor, label the 4 $+$ vertices (rows) $i \in \{0, 1, 2, 3\}$ and the 3 $-$ vertices (columns) $j \in \{0, 1, 2\}$, and assign external $\Phi$ index $(i, i)$ to row $i$. Left and right contractions factorize as $\mathcal{F}_L \mathcal{F}_R = \mathcal{F}_L^2$, where, setting $M_{i3} = i$,
$$\mathcal{F}_L = \sum_{M} \Bigl(\prod_{i=0}^{3} \epsilon_{M_{i0} M_{i1} M_{i2} M_{i3}}\Bigr)\Bigl(\prod_{j=0}^{3} \epsilon_{M_{0j} M_{1j} M_{2j} M_{3j}}\Bigr)$$
runs over all $4 \times 4$ Latin squares $M$ with fourth column $(0, 1, 2, 3)$ (since $\epsilon_{0123} = +1$). Swapping any two columns negates all 4 row signs, multiplying the summand by $(-1)^4 = +1$. Swapping column 3 to column 0 and permuting the remaining 3 columns (in $3! = 6$ ways) to put row 0 in order $(0, 1, 2, 3)$ maps these squares $6$-to-$1$ onto the 4 reduced $4 \times 4$ Latin squares: $(0123; 1032; 2301; 3210)$, $(0123; 1032; 2310; 3201)$, $(0123; 1230; 2301; 3012)$, and $(0123; 1302; 2031; 3210)$. All 4 are symmetric matrices, so $\prod_j \operatorname{sgn}(\text{col}_j) = \prod_i \operatorname{sgn}(\text{row}_i)$ and every summand equals $(\pm 1)^2 = +1$. Hence all $4 \times 6 = 24$ squares have sign $+1$, giving $\mathcal{F}_L = 24$ and $\mathcal{F}_L^2 = 576$ (also checked by exhaustive enumeration in `verify.py` section `[3]`).

(2) For $\hat x^{L+1}$ in $\beta_{\hat u_i}^{(L)}$ (a $(2, 2)$ amplitude), $n_+ + n_- = L + 1$ and $4 n_+ - 4 n_- = 0$, so $L$ is odd and $G$ is a simple bipartite graph with parts of size $(L + 1)/2$ and $2L$ edges. For $\hat u_i \hat x^L$ in $\beta_{\hat x}^{(L)}$ (one $(2, 2)$ vertex $v_u$, $L$ vertices of type $\pm$, and 4 external $\Phi$ legs), $n_+ + n_- = L$ and $4 n_+ - 4 n_- = 4$, so $L$ is odd, $n_+ = (L + 1)/2$, and $n_- = (L - 1)/2$; deleting $v_u$ from $\hat G$ and placing $v_\infty$ on the $-$ side again yields a simple bipartite graph $\hat G - v_u$ with parts of size $(L + 1)/2$ and $2(L + 2) - 4 = 2L$ edges. In both cases $2L \le ((L + 1)/2)^2$, i.e., $L^2 - 6L + 1 \ge 0$, which for odd $L \ge 3$ forces $L \ge 7$.

(3) Verified directly in `verify.py` section `[3]` (including checking graph-theoretic primitivity $4|S| - 2 e(S) \ge 6$ for every subset $2 \le |S| \le n - 1$, together with absence of self-loops and at most 2 external legs per vertex, across all 788 $Z_4$ graphs, confirming that primitivity holds if and only if the graph has only a simple $\epsilon_{\mathrm{KP}}^{-1}$ pole: 16 of 788 graphs). In particular, `Z4[6,153]` has $\epsilon_{\mathrm{KP}}^{-1}$ residue $\frac{2784}{5}\zeta_8 - 432\zeta_3\zeta_5 - \frac{1152}{5}\zeta_{3,5}$; multiplying by $2L (-1)^{L+1} \operatorname{Sym}(G) \cdot 576 = -1152$ reproduces the exact weight-8 part of $[\hat x^7]\beta_{\hat x}^{(6)}$ (note also that $\gamma_\phi^{(6)}$ contains only weights $\le 6$, and $[\hat x^6]\gamma_\phi^{(6)}$ only weights $\le 4$). $\square$

### 5.4 Formal six-loop $\epsilon$-expansions (convergence-unchecked)

Solving $\beta(\hat g(\epsilon)) = 0$ and $\det(\omega I_3 - J(\hat g(\epsilon))) = 0$ order by order in $\epsilon$ around the simple one-loop fixed points of Theorem 2(a) produces **formal, convergence-unchecked** asymptotic power series through $O(\epsilon^6)$. Every printed entry below is the midpoint of a certified `arb`/`acb` ball in `check_output.txt` section `[3]` whose radius is strictly at most one unit in the last displayed digit. (The conjugate and $\hat x \mapsto -\hat x$ partners are obtained by complex conjugation and negating $\hat x^*$.)

**$O(32)$ fixed point** ($\hat u_2^* = \hat x^* = 0$, $\omega_{T_4}$ doubly degenerate, $y_{4,4} = -\omega_{T_4}$):

| Quantity | $\epsilon^0$ | $\epsilon^1$ | $\epsilon^2$ | $\epsilon^3$ | $\epsilon^4$ | $\epsilon^5$ | $\epsilon^6$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $\hat u_1^*$ | `0` | `0.01250000000` | `0.002578125000` | `-0.001066853960` | `0.0009247308375` | `-0.001338836945` | `0.001879821087` |
| $\omega_S$ | `0` | `1.000000000` | `-0.2062500000` | `0.2557747586` | `-0.3802517600` | `0.7118037441` | `-1.329050369` |
| $\omega_{T_4}$ | `0` | `-0.7000000000` | `-0.08937500000` | `-0.03969603189` | `-0.01509247513` | `0.01210461862` | `-0.01528172623` |
| $\eta$ | `0` | `0` | `0.010625000` | `0.0017265625` | `-0.0037273968` | `0.00012349636` | `-0.0019271736` |
| $\nu^{-1}$ | `2.0000000` | `-0.85000000` | `-0.12218750` | `0.015967944` | `-0.045085630` | `0.079196977` | `-0.11703970` |

**$U(4)\times U(4)$ complex fixed point ($\sigma = +1$, $\hat x^* = 0$):**

| Quantity | $\epsilon^1$ | $\epsilon^2$ | $\epsilon^3$ | $\epsilon^4$ | $\epsilon^5$ | $\epsilon^6$ |
| --- | --- | --- | --- | --- | --- | --- |
| $\hat u_1^*$ | `-0.005645161 + 0.01644845 i` | `-0.01262095 - 0.009011724 i` | `0.02238008 + 0.004783908 i` | `-0.03446350 + 0.01880607 i` | `0.04184373 - 0.02985788 i` | `-0.09934677 - 0.01254490 i` |
| $\hat u_2^*$ | `0.03548387 - 0.01233634 i` | `0.01979398 + 0.01609727 i` | `-0.03594626 - 0.02369947 i` | `0.08248567 - 0.01201165 i` | `-0.1083546 + 0.05058479 i` | `0.1822973 + 0.01702843 i` |
| $\omega_1$ | `1.000000` | `-0.5237466 - 0.5022324 i` | `2.018588 + 2.584655 i` | `-8.160211 - 6.782159 i` | `25.95464 + 23.88200 i` | `-95.17797 - 104.6716 i` |
| $\omega_2$ | `0.5032258 + 1.447464 i` | `-0.8484576 + 0.3115323 i` | `0.9443133 - 3.153783 i` | `0.7060725 + 9.052335 i` | `-4.036024 - 23.38222 i` | `7.765051 + 81.96088 i` |
| $\omega_x$ | `-1.987097 + 0.6908349 i` | `-0.2902736 - 0.6677729 i` | `1.632602 + 0.6673918 i` | `-3.045713 + 0.5293705 i` | `3.779137 - 1.961342 i` | `-6.234128 - 1.555040 i` |
| $\eta$ | `0` | `0.0592066 - 0.0303500 i` | `0.0777024 + 0.0352670 i` | `-0.139557 + 0.0115265 i` | `0.194382 - 0.205610 i` | `-0.110470 + 0.348323 i` |
| $\nu^{-1} - 2$ | `-0.751613 - 0.723732 i` | `0.520850 - 0.0540655 i` | `-0.358539 + 0.761309 i` | `-0.937716 - 1.06625 i` | `1.67444 - 0.406664 i` | `0.580124 + 1.76783 i` |

**$SU(4)\times SU(4)$ complex fixed point ($\sigma = +1$, $\sigma_x = +1$):**

| Quantity | $\epsilon^1$ | $\epsilon^2$ | $\epsilon^3$ | $\epsilon^4$ | $\epsilon^5$ | $\epsilon^6$ |
| --- | --- | --- | --- | --- | --- | --- |
| $\hat u_1^*$ | `0.02201258 + 0.008503659 i` | `-0.003908265 + 0.006116805 i` | `-0.01081029 - 0.02702728 i` | `0.07184043 + 0.01646261 i` | `-0.1170782 + 0.09392632 i` | `-0.05661078 - 0.2602319 i` |
| $\hat u_2^*$ | `-0.01965409 + 0.008503659 i` | `-0.01175816 - 0.01694736 i` | `0.04362352 + 0.01759587 i` | `-0.09972668 + 0.04943831 i` | `0.06269193 - 0.2093491 i` | `0.2352863 + 0.2106093 i` |
| $\hat x^*$ | `-0.1039997 + 0.04499713 i` | `-0.06649043 - 0.08512879 i` | `0.2229961 + 0.09897356 i` | `-0.5339464 + 0.2595278 i` | `0.3480135 - 1.120479 i` | `1.240646 + 1.188774 i` |
| $\omega_1$ | `1.000000` | `-0.4545613 - 0.8819414 i` | `2.821562 + 4.473160 i` | `-12.90221 - 12.57474 i` | `41.29302 + 48.66795 i` | `-153.9177 - 249.6866 i` |
| $\omega_2$ | `0.7358491 + 1.700732 i` | `-1.737677 + 0.6201737 i` | `1.643316 - 7.156765 i` | `4.057413 + 21.20028 i` | `-17.73536 - 54.32680 i` | `21.56018 + 211.2146 i` |
| $\omega_{\mathrm{tr}}$ | `-2.201258 + 0.9524098 i` | `-0.4905315 - 1.386779 i` | `3.669115 + 1.097089 i` | `-7.731631 + 4.557811 i` | `3.253582 - 15.92487 i` | `20.98058 + 10.55954 i` |
| $\eta$ | `0` | `0.0698128 - 0.0521451 i` | `0.137993 + 0.0887716 i` | `-0.394275 + 0.119278 i` | `0.359285 - 0.981877 i` | `1.26596 + 1.85829 i` |
| $\nu^{-1} - 2$ | `-0.867925 - 0.850366 i` | `0.991087 - 0.134353 i` | `-0.433559 + 1.99486 i` | `-3.66819 - 2.67037 i` | `8.29822 - 4.20703 i` | `2.39037 + 19.6103 i` |

Note that at both complex fixed points the coefficients grow rapidly with alternating/rotating phases by $O(\epsilon^6)$ (e.g., $|\omega_1|$ coefficients exceed $10^2$), and the leading crossover/transverse eigenvalues have negative real part ($\operatorname{Re}\omega_x = -\frac{308}{155}\epsilon + O(\epsilon^2)$ and $\operatorname{Re}\omega_{\mathrm{tr}} = -\frac{350}{159}\epsilon + O(\epsilon^2)$). Because these are non-real, strongly divergent formal series, they do not establish whether the complex pairs merge onto the real axis before $\epsilon = 1$.

---

## 6. Truncated Two-Loop Stability and Weak-Coupling Persistence

**Theorem 4 (truncated-flow stability and conditional persistence).**
*(a) Truncated two-loop flows.* The truncated two-loop $\overline{\mathrm{MS}}$ flow $\beta^{\le 2}(\hat g) = -\epsilon \hat g + \beta^{(1)}(\hat g) + \beta^{(2)}(\hat g)$ is an exact flat-metric gradient flow $G \beta^{\le 2} = \nabla A_2$ with
$$\begin{aligned}
A_2(\hat u_1, \hat u_2, \hat x) &= -\epsilon\!\left(17 \hat u_1^2 + 16 \hat u_1 \hat u_2 + 17 \hat u_2^2 + \frac{3}{2}\hat x^2\right) \\
&\quad + \frac{2720}{3}\hat u_1^3 + 1280 \hat u_1^2 \hat u_2 + 920 \hat u_1 \hat u_2^2 + \frac{1280}{3}\hat u_2^3 + 36 \hat u_1 \hat x^2 - 36 \hat u_2 \hat x^2 \\
&\quad - 11220 \hat u_1^4 - 21120 \hat u_1^3 \hat u_2 - 27720 \hat u_1^2 \hat u_2^2 - 21120 \hat u_1 \hat u_2^3 - 5820 \hat u_2^4 \\
&\quad - 1452 \hat u_1^2 \hat x^2 - 96 \hat u_1 \hat u_2 \hat x^2 + 348 \hat u_2^2 \hat x^2 + 9 \hat x^4.
\end{aligned}$$
For **all** $\epsilon \ge 0$, $\beta^{\le 2}$ has zero strictly IR-stable real fixed points in $\mathbb{R}^3$ (i.e., no real zero whose Jacobian $J$ has all three eigenvalues strictly positive). Likewise, the truncated two-loop 3D MZM flow of [3, Eqs. (4.5)–(4.7)] at $\epsilon = 1$ is a flat-metric gradient flow with respect to $G_{\mathrm{MZM}} = \bigl(\begin{smallmatrix} 34 & 16 & 0 \\ 16 & 34 & 0 \\ 0 & 0 & 48 \end{smallmatrix}\bigr)$ and has zero strictly IR-stable real fixed points in $\mathbb{R}^3$: the Gaussian fixed point has 3 negative eigenvalues, and all 5 nontrivial real orbits (counting $\pm\bar w$ as one orbit) have at least 2 strictly negative eigenvalues, with the unique $\bar w \neq 0$ pair lying outside $\mathcal{C}$.

*(b) Conditional weak-coupling persistence and $L = 2, \dots, 6$ instantiation.* Let $\beta(y) = -\epsilon y + \beta^{(1)}(y) + r(y)$ be any $C^1$ vector field defined on an open neighborhood of the closed ball $\overline{B_\rho} = \{y \in \mathbb{R}^3 : \|y\| \le \rho\}$ ($\rho > 0$) preserving the $O(32)$ axis ($r_1 = r_2 = 0$ when $R = 0$) and satisfying, for all $y \in \overline{B_\rho}$,
$$|R^2 r_0 - y_0(y_1 r_1 + y_2 r_2)| \le \eta_N R^2 \|y\|^2, \qquad |r_0(y)| \le \eta_0 \|y\|^2, \qquad |y_1 r_1 + y_2 r_2| \le \eta_R R^2 \|y\|,$$
with $\eta_N < q_*$ and $\eta_0 < b_q = \frac{12}{\sqrt{34}}$ ($\approx 2.057983$). Set $y_{0,*} = \rho/\sqrt{17}$, $\mathcal{K} = \mathcal{C} \cap \{y_0 \le y_{0,*}\} \subset \overline{B_\rho}$, and $\epsilon_* = (\frac{80}{\sqrt{34}} - \eta_0) y_{0,*} > 0$. Then:
1. For every $\epsilon \in \mathbb{R}$, $\beta$ has no real fixed point in $\overline{B_\rho}$ with $R > 0$.
2. For every $0 \le \epsilon < \epsilon_*$ and every $y(0) \in \mathcal{K}$ with $R(0) > 0$, the IR trajectory $dy/dt = -\beta(y)$ cannot cross the top cap $\{y_0 = y_{0,*}\}$ or reach $\{R = 0\}$ while in $\mathcal{K}$, and leaves $\mathcal{C}$ in finite IR time.
3. If in addition $h(y_0) := \beta_{y_0}(y_0, 0, 0)/y_0$ (extended to $h(0) = -\epsilon$) satisfies $h'(y_0) > 0$ on $(0, y_{0,*}]$, then for every $0 < \epsilon < \epsilon_*$ there is a unique nonzero fixed point $(y_0^*, 0, 0)$ in $\mathcal{K}$, and its eigenvalues obey $\omega_S > 0$ and (for every transverse eigenvalue) $\operatorname{Re}\omega_\perp \le -(q_* - \eta_N) y_0^* < 0$ (in particular, $\omega_{T_4} < 0$ when $O(32)$-symmetric).

Conditional on [7], all hypotheses hold for the truncated $\overline{\mathrm{MS}}$ flows $\beta^{\le L}$ at $L = 2$ with $(\rho_2, \epsilon_2) = (\frac{1}{50}, \frac{59}{1000})$ and at every $L \in \{2, 3, 4, 5, 6\}$ with $(\rho_0, \epsilon_0) = (\frac{3}{200}, \frac{9}{200})$ (so $\epsilon_0 < \epsilon_*$ and $0 \le \epsilon \le \epsilon_0$ is covered), with the certified bounds in Table 1.

*Proof.* (a) Since $G$ is symmetric positive definite ($\det G = 3(34^2 - 16^2) = 2700 > 0$) and $G J = \nabla^2 A_2$ is symmetric, $J$ is similar to the real symmetric matrix $G^{-1/2}(GJ)G^{-1/2}$, so all eigenvalues of $J$ are real everywhere in $\mathbb{R}^3$.

We use an elementary resultant lemma. Let $P, Q \in \mathbb{R}[u_1, u_2]$ have nonzero constant leading coefficients in $u_1$ of degrees $m, n \ge 1$, and let $R(u_2) = \operatorname{Res}_{u_1}(P, Q) = \det S(u_2)$, where $S(u_2)$ is the $(m + n)\times(m + n)$ Sylvester matrix. If $R(u_2^*) = 0$ and $R'(u_2^*) \neq 0$, then: (i) $d := \gcd(P(\cdot, u_2^*), Q(\cdot, u_2^*))$ has degree 1 (if $\deg d \ge 2$, then $(Q/d, -P/d)$ and $(u_1 Q/d, -u_1 P/d)$ give two linearly independent null vectors of $S(u_2^*)$, so $\operatorname{adj} S(u_2^*) = 0$ and Jacobi's formula $R'(u_2^*) = \operatorname{tr}(\operatorname{adj}(S(u_2^*)) S'(u_2^*)) = 0$, contradiction); hence $P(\cdot, u_2^*)$ and $Q(\cdot, u_2^*)$ share a unique common root $u_1^* \in \mathbb{C}$, which is real by conjugation symmetry, and $(P_{u_1}, Q_{u_1})(u_1^*, u_2^*) \neq (0, 0)$; (ii) writing the Bézout identity $R(u_2) = A P + B Q$ and differentiating at $(u_1^*, u_2^*)$ gives $(A, B) J_{P,Q}(u_1^*, u_2^*) = (0, R'(u_2^*))$, which forces $\det J_{P,Q}(u_1^*, u_2^*) \neq 0$ (otherwise the second column of $J_{P,Q}$ would be a scalar multiple of the nonzero first column, giving $R'(u_2^*) = 0$).

Now drop hats and write $s = x^2$, $\beta_x^{\le 2} = x b_{x,s}(u_1, u_2, s)$ with $b_{x,s} = -\epsilon + 24(u_1 - u_2) - 968 u_1^2 - 64 u_1 u_2 + 232 u_2^2 + 12 s$.
- *$O(32)$ axis ($u_2 = x = 0$):* $J$ is upper-triangular. At $u_1 = 0$, the eigenvalues are $(-\epsilon, -\epsilon, -\epsilon)$. At $u_1 \neq 0$, $\epsilon = 80 u_1 - 1320 u_1^2$ (real roots exist for $\epsilon \le \frac{40}{33}$), $\omega_S = u_1(80 - 2640 u_1)$, and $\omega_{T_4} = u_1(-56 + 352 u_1)$. If $u_1 > 0$, $\omega_S > 0$ requires $u_1 < \frac{1}{33}$ while $\omega_{T_4} > 0$ requires $u_1 > \frac{7}{44}$, impossible; if $u_1 < 0$, $\omega_S < 0$.
- *No $s = 0$ or $u_2 = 0$ crossings for $\epsilon > 0$:* Set $e_{10} = \beta_1^{\le 2}|_{s=0}$ and $e_{20} = (\beta_2^{\le 2}|_{s=0})/u_2$. If $b_{x,s}(u_1, 0, 0) = e_{10}(u_1, 0) = 0$, either $u_1 = 0$ ($\epsilon = 0$) or $56 u_1 - 352 u_1^2 = 0$, giving $u_1 = \frac{7}{44}$ and $\epsilon = -\frac{455}{22} < 0$. (Since $e_{20}(u_1, 0) = b_{x,s}(u_1, 0, 0)$, the only roots of $R_0(0, \epsilon) = 0$ are likewise $\epsilon \in \{-\frac{455}{22}, 0\}$.) If $u_2 \neq 0$ and $b_{x,s}|_{s=0} = e_{10} = e_{20} = 0$, eliminating $\epsilon$ in $e_{20}$ gives $-8 u_2(168 u_1 + 92 u_2 - 7) = 0$, so $u_1 = (7 - 92 u_2)/168$; substituting into $e_{10}$ gives the primitive cubic $10683200 u_2^3 + 3150000 u_2^2 + 32340 u_2 - 10633 = 0$, whose 3 real roots all satisfy $\epsilon < -\frac{1}{2}$.
- *Branch $x \neq 0$ ($s > 0$):* Solve $b_{x,s} = 0$ uniquely for $s = s_{\mathrm{sol}}(u_1, u_2, \epsilon)$ and set $e_i = 6 \beta_i^{\le 2}|_{s=s_{\mathrm{sol}}}$ ($i = 1, 2$). Then $\operatorname{lc}_{u_1}(e_1) = -60192$, $\operatorname{lc}_{u_1}(e_2) = 23232$, and on $x^2 = s_{\mathrm{sol}}$ we have $\det J = \frac{2}{3} s_{\mathrm{sol}} \det \frac{\partial(e_1, e_2)}{\partial(u_1, u_2)}$. The primitive resultant $R(u_2, \epsilon) \propto \operatorname{Res}_{u_1}(e_1, e_2)$ has degree 9 in $u_2$ with nonzero constant integer leading coefficient, and $\operatorname{disc}_{u_2}(R)$ is nonzero with exactly 5 positive real roots (isolated by exact Sturm/Vincent intervals in `verify.py` section `[4]`): `0.164857`, `0.529344`, `1.537637`, `5.316265`, and `64.15246` (full `arb` balls in `check_output.txt`).
- *Branch $x = 0$, $u_2 \neq 0$:* Here $\operatorname{lc}_{u_1}(e_{10}) = -1320$, $\operatorname{lc}_{u_1}(e_{20}) = -968$, and on $x = 0$, $e_{20} = 0$ we have $\det J = u_2 b_{x,s}(u_1, u_2, 0) \det \frac{\partial(e_{10}, e_{20})}{\partial(u_1, u_2)}$. The primitive resultant $R_0(u_2, \epsilon) \propto \operatorname{Res}_{u_1}(e_{10}, e_{20})$ has degree 6 in $u_2$ with nonzero constant integer leading coefficient, and $\operatorname{disc}_{u_2}(R_0)$ is nonzero with exactly 2 positive real roots: `0.495802` and `121.7977`.

The 7 positive discriminant roots partition $(0, \infty)$ into 8 open intervals. On each interval $I$, because $\operatorname{lc}_{u_2}(R)$ and $\operatorname{lc}_{u_2}(R_0)$ are nonzero constants and the discriminants never vanish, the number of real roots of $R$ (resp. $R_0$) is constant, and by the resultant lemma and the implicit function theorem (IFT) each traces a unique smooth branch $(u_1(\epsilon), u_2(\epsilon))$ with $\det J_{P,Q} \neq 0$. Since neither $s_{\mathrm{sol}}$ nor $u_2$ (on $R_0$) vanishes for $\epsilon > 0$, the sign of $s_{\mathrm{sol}}$ and the nonvanishing of $\det J$ persist on $I$, so the count $n_{\mathrm{neg}}$ of strictly negative real eigenvalues of $J$ is constant on $I$. Certified evaluation at 8 separating rational samples in `verify.py` section `[4]` gives $n_{\mathrm{neg}} \ge 1$ for every real fixed point:

| Sample $\epsilon$ | `1/10` | `1/4` | `51/100` | `1` | `3` | `10` | `100` | `200` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $x > 0$ orbits ($n_{\mathrm{neg}}$) | `(2, 1, 2)` | `(2)` | `(2)` | `(2)` | `(2)` | `(2)` | `(2, 1, 2)` | `(2, 1, 2)` |
| $x = 0, u_2 \neq 0$ ($n_{\mathrm{neg}}$) | `(2, 3)` | `(2, 3)` | `(2, 3)` | `(2, 3)` | `(2, 3)` | `(2, 3)` | `(2, 3)` | none |

(At $\epsilon = 1$, the unique $x > 0$ zero is `(0.0144238, -0.0221859, 0.125194)` with $f_1 = -0.00776212 < 0$, $f_2 = -0.00677196 < 0$, and $n_{\mathrm{neg}} = 2$, strictly outside $\mathcal{C}$.) Finally, if a strictly IR-stable real fixed point $g_*$ existed at $\epsilon_* = 0$ or at any of the 7 positive discriminant roots, then $\det J(g_*, \epsilon_*) > 0$, so by the IFT and eigenvalue continuity a strictly IR-stable real fixed point would exist at some $\epsilon > \epsilon_*$ inside one of the 8 open intervals, a contradiction.

For the truncated two-loop 3D MZM flow at $\epsilon = 1$, `verify.py` section `[4]` verifies $G_{\mathrm{MZM}} J = (G_{\mathrm{MZM}} J)^T$, nonzero constant leading coefficients in $\bar u$ for both branches, and isolates all real roots of the $O(32)$ quadratic and both resultants: two $O(32)$ roots ($n_{\mathrm{neg}} = 2, 3$), two $\bar w = 0, \bar v \neq 0$ roots ($n_{\mathrm{neg}} = 2, 3$), and one $\bar w > 0$ orbit at `(1.58201, -1.86624, 2.58811)` with $\bar u + \bar v = -0.284230 < 0$ (outside $\mathcal{C}$) and $n_{\mathrm{neg}} = 2$.

(b) For $y \in \mathcal{K}$, Theorem 1(a) gives $R \le 4 y_0$, so $\|y\|^2 = y_0^2 + R^2 \le 17 y_0^2 \le 17 y_{0,*}^2 = \rho^2$, hence $\mathcal{K} \subset \overline{B_\rho}$. For any $y \in \overline{B_\rho}$ and $\epsilon \in \mathbb{R}$,
$$N(y) := R^2 \beta_{y_0} - y_0(y_1 \beta_{y_1} + y_2 \beta_{y_2}) \ge (q_* - \eta_N) R^2 \|y\|^2.$$
If $R > 0$, then $N(y) > 0$, so $\beta(y) \neq 0$, proving (1). For (2), on the top cap $\mathcal{K} \cap \{y_0 = y_{0,*}\}$,
$$\beta_{y_0}(y) \ge -\epsilon y_{0,*} + \Bigl(\frac{80}{\sqrt{34}} - \eta_0\Bigr) y_{0,*}^2 + (b_q - \eta_0) R^2 \ge y_{0,*}(\epsilon_* - \epsilon) > 0,$$
so $dy_0/dt = -\beta_{y_0} < 0$ and no trajectory can exit $\mathcal{K}$ through $y_0 = y_{0,*}$. While in $\mathcal{K}$ with $R > 0$, we have $d\hat w/dt \le -(q_* - \eta_N)\|y\|^2/R$ and $d\ln R/dt \ge -K_R \|y\|$ with $K_R = \frac{24}{\sqrt{34}} + c_q + \eta_R$. Repeating the exact integration of Theorem 2(b) yields $R(t) \ge R(0)\exp\bigl(-\frac{K_R}{q_* - \eta_N}(\operatorname{arsinh}\hat w(0) - \operatorname{arsinh}\frac{1}{4})\bigr) =: R_{\min} > 0$ and forces the trajectory to leave $\mathcal{C}$ within time $(\arctan\hat w(0) - \arctan\frac{1}{4})/((q_* - \eta_N) R_{\min})$. For (3), $h(0) = -\epsilon < 0$, $h(y_{0,*}) \ge \epsilon_* - \epsilon > 0$, and $h' > 0$ give a unique $y_0^* \in (0, y_{0,*})$ with $h(y_0^*) = 0$, and $\omega_S = \partial_{y_0}\beta_{y_0}(y_0^*, 0, 0) = y_0^* h'(y_0^*) > 0$. Setting $y = (y_0^*, \delta u)$ for a real unit vector $u \in \mathbb{R}^2$, dividing $N(y) \ge (q_* - \eta_N) \delta^2 \|y\|^2$ by $\delta^2$, and letting $\delta \downarrow 0$ gives $-y_0^* u^T J_\perp u \ge (q_* - \eta_N)(y_0^*)^2$, so the symmetric part of the $2\times 2$ transverse Jacobian $J_\perp$ is bounded above by $-(q_* - \eta_N) y_0^* I_2$, forcing every eigenvalue of $J_\perp$ to obey $\operatorname{Re}\omega_\perp \le -(q_* - \eta_N) y_0^* < 0$.

For $\beta^{\le L}$, each $L$-loop monomial $y_0^a y_1^b y_2^c$ is bounded by the exact weighted AM–GM factor $\alpha(a, b, c) = \sqrt{a^a b^b c^c / (a+b+c)^{a+b+c}}$ (with $0^0 = 1$): $|y_0^a y_1^b y_2^c| \le \alpha(a, b, c) \|y\|^{a+b+c}$, and for $b + c \ge 2$, $|y_0^a y_1^b y_2^c| \le \alpha(b, c, 0)\alpha(a, b + c - 2, 0) R^2 \|y\|^{a+b+c-2}$. Summing over monomials gives certified constants $M_N^{(\ell)}, M_0^{(\ell)}, M_R^{(\ell)}$, and $\eta_X = \sum_{\ell=2}^L M_X^{(\ell)} \rho^{\ell-1}$ on $\overline{B_\rho}$, together with $h'(y_0) \ge \frac{80}{\sqrt{34}} - \sum_{\ell=2}^L \ell |[\hat u_1^{\ell+1}]\beta_{\hat u_1}^{(\ell)}| 34^{-\ell/2} y_{0,*}^{\ell-1} > 0$, all verified in `verify.py` section `[4]`. $\square$

**Table 1.** Certified loop-wise AM–GM bounds and cumulative persistence thresholds (all entries from `check_output.txt` section `[4]`; radii are at most 1 unit in the last displayed digit; compare $q_* = 1.55492050529$ and $b_q = 12/\sqrt{34} \approx 2.057983$).

| $\ell$ | $M_N^{(\ell)}$ | $M_0^{(\ell)}$ | $M_R^{(\ell)}$ |
| --- | --- | --- | --- |
| 2 | `72.988008` | `71.695652` | `80.383507` |
| 3 | `1215.1451` | `866.32618` | `699.41944` |
| 4 | `17114.963` | `14442.140` | `11669.375` |
| 5 | `339497.61` | `302268.78` | `253715.71` |
| 6 | `7884747.7` | `7341312.0` | `6233475.3` |

| Truncation | $\rho$ | $\eta_N$ | $\eta_0$ | $\eta_R$ | $\epsilon_*$ | Certified $\epsilon_0 < \epsilon_*$ |
| --- | --- | --- | --- | --- | --- | --- |
| $L \le 2$ | `1/50` | `1.45976` | `1.43391` | `1.60767` | `0.05959573` | `59/1000` |
| $L \le 2$ | `3/200` | `1.09482` | `1.07543` | `1.20575` | `0.04600095` | `9/200` |
| $L \le 3$ | `3/200` | `1.36823` | `1.27036` | `1.36312` | `0.04529181` | `9/200` |
| $L \le 4$ | `3/200` | `1.42599` | `1.31910` | `1.40251` | `0.04511449` | `9/200` |
| $L \le 5$ | `3/200` | `1.44318` | `1.33440` | `1.41535` | `0.04505882` | `9/200` |
| $L \le 6$ | `3/200` | `1.44917` | `1.33998` | `1.42008` | `0.04503854` | `9/200` |

Note that at $\rho_0 = 3/200$, the six-loop increment $M_N^{(6)} \rho_0^5 \approx 0.0060$ is small compared with the remaining gap $q_* - \eta_N \approx 0.1058$, yet because the full $\overline{\mathrm{MS}}$ series is asymptotic, Theorem 4(b) certifies the *truncated* flows $\beta^{\le L}$ (and only applies to an exact flow if its $O(\|y\|^8)$ remainder fits inside the remaining margin).

---

## 7. Exhaustive $d = 3$ Functional RG in the Origin-Expanded LPA $O(\phi^4)$ and $O(\phi^6)$ Truncations

In $d = 3$, consider the Wetterich equation [25] in the local potential approximation (LPA, $\eta = 0$, no higher-derivative operators) for the dimensionless effective potential $\bar U_k(\bar\Phi) = k^{-3} U_k(k^{1/2}\bar\Phi)$, truncated at degree 6 around $\bar\Phi = 0$ in the complete 8-coupling $G_P$-invariant basis of Proposition 1(c) and [2, Sec. II, Eq. (12)]:
$$\bar U_k = \bar m^2 I_1 + \bar g_1 I_1^2 + \bar g_2 I_2 + \bar a I_{\det} + \bar\lambda_1 I_1^3 + \bar\lambda_2 I_1 I_2 + \bar g_3 I_3 + \bar b I_1 I_{\det}.$$
Writing $\bar U_k'' = \bar m^2 I_{32} + \bar H_2 + \bar H_4$ (with $\bar H_2, \bar H_4$ homogeneous of degrees 2 and 4 in $\bar\phi$) and defining the dimensionless threshold integrals (for a scale-invariant regulator $R_k(q) = k^2 r_0(q^2/k^2)$ with $\partial_t = k\partial_k$)
$$\mathcal{I}_n(\bar m^2) = k^{2n-5} \int \frac{d^3 q}{(2\pi)^3} \frac{\partial_t R_k(q)}{\bigl(q^2 + R_k(q) + k^2 \bar m^2\bigr)^n} \qquad (n \ge 2),$$
expanding $\frac{1}{2}\operatorname{tr}[(P_k + k^2 \bar m^2 + k^2 \bar H)^{-1}\partial_t R_k]$ through $O(\bar\phi^6)$ gives $\partial_t \bar U_k = -3 \bar U_k + \frac{1}{2}\bar\phi_i \partial_i \bar U_k + \text{const} - \frac{1}{2}\mathcal{I}_2 \operatorname{tr}(\bar H_2 + \bar H_4) + \frac{1}{2}\mathcal{I}_3 \operatorname{tr}(\bar H_2^2 + 2\bar H_2 \bar H_4) - \frac{1}{2}\mathcal{I}_4 \operatorname{tr}(\bar H_2^3) + O(\bar\phi^8)$. Here $\mathrm{RD}$ counts eigenvalues of the Jacobian $J = \partial\beta/\partial\bar g$ with $\operatorname{Re}\lambda < 0$ (IR-relevant directions). With $D = 1 + \bar m^2$, we consider three standard regulators:
- **Litim** [26] ($R_k = (k^2 - q^2)\theta(k^2 - q^2)$): $\mathcal{I}_n = \frac{1}{3\pi^2} D^{-n}$, so $(c_2, c_3, c_4) = (1, 1, 1)$, $p_0 = 2$, $\kappa = 1$.
- **Wegner–Houghton (WH) sharp cutoff** [27] ($\partial_t U_k = -\frac{k^3}{4\pi^2}\operatorname{tr}\ln(k^2 + U_k'')$, equivalently the $c \to \infty$ limit of $R_k = c k^2 \theta(k^2 - q^2)$): $\mathcal{I}_n = \frac{1}{2\pi^2(n-1)} D^{-(n-1)}$, so $(c_2, c_3, c_4) = (1, \frac{1}{2}, \frac{1}{3})$, $p_0 = 1$, $\kappa = \frac{4}{3}$.
- **Callan–Symanzik (CS) masslike cutoff** ($R_k = k^2$, convergent for $n \ge 2$ in $d = 3$ and $\bar m^2 > -1$): $\mathcal{I}_2 = \frac{1}{4\pi} D^{-1/2}$, $\mathcal{I}_3 = \frac{1}{16\pi} D^{-3/2}$, $\mathcal{I}_4 = \frac{1}{32\pi} D^{-5/2}$, so $(c_2, c_3, c_4) = (1, \frac{1}{4}, \frac{1}{8})$, $p_0 = \frac{1}{2}$, $\kappa = 2$.

**Theorem 5 (origin-expanded $d = 3$ LPA $O(\phi^4)$ and $O(\phi^6)$).**
*(a) All-regulator LPA $O(\phi^4)$.* Setting $\bar\lambda_1 = \bar\lambda_2 = \bar g_3 = \bar b = 0$, for any regulator with $\mathcal{I}_2(\bar m^2), \mathcal{I}_3(\bar m^2) > 0$, the only real fixed points are Gaussian ($\bar m^2 = 0$, $\bar g = 0$, $\mathrm{RD} = 4$) and $O(32)$ ($\mathcal{I}_3 \bar g_1 = \frac{1}{80}$, $\bar g_2 = \bar a = 0$, at any root of $2\bar m^2 + \frac{17}{40}\mathcal{I}_2/\mathcal{I}_3 = 0$). Every $O(32)$ fixed point has a doubly degenerate $T_4$ eigenvalue $-\frac{7}{10}$ (so $\mathrm{RD} \ge 2$); whenever $\mathcal{I}_n' = -n \mathcal{I}_{n+1}$ and $\kappa \ge 1$ (in particular for every Wetterich regulator with $\partial_t R_k \ge 0$, as well as WH and CS), $\det J_{(\bar m^2, \bar g_1)} = -2 - \frac{17}{40}(3\kappa - 2) < 0$, so $\mathrm{RD} = 3$.

*(b) Exact 8-coupling LPA $O(\phi^6)$ flow and $\kappa$-reduction.* Dropping bars on the right-hand side, the exact flow equations are
$$\begin{aligned}
\beta_{m^2} &= -2 m^2 + \mathcal{I}_2\!\left(-34 g_1 - \tfrac{15}{2} g_2\right), \\
\beta_{g_1} &= -g_1 + \mathcal{I}_3\!\left(80 g_1^2 + 30 g_1 g_2 + \tfrac{15}{2} g_2^2 + \tfrac{3}{2} a^2\right) + \mathcal{I}_2\!\left(-54 \lambda_1 - \tfrac{15}{2} \lambda_2\right), \\
\beta_{g_2} &= -g_2 + \mathcal{I}_3\!\left(24 g_1 g_2 + 26 g_2^2 - 2 a^2\right) + \mathcal{I}_2\!\left(-20 \lambda_2 - 9 g_3\right), \\
\beta_{a} &= -a + \mathcal{I}_3\!\left(24 a g_1 - 30 a g_2\right) - 20 \mathcal{I}_2 b, \\
\beta_{\lambda_1} &= \mathcal{I}_3\!\left(276 g_1 \lambda_1 + 30 g_1 \lambda_2 + 45 g_2 \lambda_1 + 15 g_2 \lambda_2 + \tfrac{15}{4} a b\right) \\
&\quad + \mathcal{I}_4\!\left(-232 g_1^3 - 90 g_1^2 g_2 - 45 g_1 g_2^2 - \tfrac{15}{2} g_2^3 - \tfrac{99}{8} a^2 g_1 - \tfrac{45}{32} a^2 g_2\right), \\
\beta_{\lambda_2} &= \mathcal{I}_3\!\left(140 g_1 \lambda_2 + 36 g_1 g_3 + 72 g_2 \lambda_1 + 79 g_2 \lambda_2 + 45 g_2 g_3 - 7 a b\right) \\
&\quad + \mathcal{I}_4\!\left(-288 g_1^2 g_2 - 210 g_1 g_2^2 - \tfrac{147}{2} g_2^3 + \tfrac{51}{2} a^2 g_1 + \tfrac{93}{8} a^2 g_2\right), \\
\beta_{g_3} &= \mathcal{I}_3\!\left(60 g_1 g_3 + 48 g_2 \lambda_2 + 45 g_2 g_3 + 4 a b\right) + \mathcal{I}_4\!\left(-216 g_1 g_2^2 - 10 g_2^3 - 18 a^2 g_1 - \tfrac{39}{2} a^2 g_2\right), \\
\beta_{b} &= \mathcal{I}_3\!\left(72 a \lambda_1 - 30 a \lambda_2 + 140 b g_1 - 15 b g_2\right) + \mathcal{I}_4\!\left(-288 a g_1^2 + 180 a g_1 g_2 + 45 a g_2^2\right).
\end{aligned}$$
Under $\hat g = \mathcal{I}_3 \bar g$ and $\hat\lambda = \mathcal{I}_2 \mathcal{I}_3 \bar\lambda$ (for $\mathcal{I}_2, \mathcal{I}_3 \neq 0$), the seven equations $\beta_g = \beta_\lambda = 0$ depend on the regulator only through $\kappa := \mathcal{I}_2 \mathcal{I}_4 / \mathcal{I}_3^2$. For every Wetterich regulator with $\partial_t R_k \ge 0$, $\partial_t R_k > 0$ on a set of positive measure, $q^2 + R_k + k^2 \bar m^2 > 0$, and finite $\mathcal{I}_2, \mathcal{I}_4$, Cauchy–Schwarz gives $\kappa \ge 1$ (equality iff $q^2 + R_k$ is constant a.e. on $\{\partial_t R_k > 0\}$). On the $O(32)$ axis, $\hat g_1^{-1} = 80 - \frac{1044}{23}\kappa$, which changes sign at $\kappa_c = \frac{460}{261} \approx 1.7624521$.

*(c) $T_6$-harmonic Gaussian line.* For any regulator with $\mathcal{I}_2(0), \mathcal{I}_3(0) > 0$, the real fixed points with $\bar g_1 = \bar g_2 = \bar a = 0$ form precisely the line $\bar m^2 = 0$, $(\bar\lambda_1, \bar\lambda_2, \bar g_3, \bar b) = \bar\lambda_2 (-\frac{5}{36}, 1, -\frac{20}{9}, 0)$ ($\bar\lambda_2 \in \mathbb{R}$, i.e., $\bar U_k = \bar\lambda_2 H_6$). With $v = \mathcal{I}_2(0)\mathcal{I}_3(0)\bar\lambda_2$, the characteristic polynomial of the full $8\times 8$ Jacobian is
$$\det(\lambda I_8 - J_8) = \lambda^2 (\lambda + 1)(\lambda + 2)(\lambda^2 + \lambda - 800 v)(\lambda^2 + \lambda - 1088 v),$$
giving $\mathrm{RD}_8 = 4$ for $\bar\lambda_2 \ge 0$ and $\mathrm{RD}_8 = 6$ for $\bar\lambda_2 < 0$. For $\bar\lambda_2 \neq 0$, $\bar U_k$ is unbounded below (Proposition 1(d)).

*(d) Exhaustive real fixed points for $\kappa \in \{1, \frac{4}{3}, 2\}$.* Let $J_4 = J_{rr} - J_{rm} J_{mm}^{-1} J_{mr}$ be the $4\times 4$ Schur-complement Jacobian obtained by eliminating the four marginal sextic couplings $(\bar\lambda_1, \bar\lambda_2, \bar g_3, \bar b)$ (the procedure of [2, Sec. IV, p. 6]). Apart from the $T_6$ line of (c):
- **Litim ($\kappa = 1$, on all of $\mathbb{R}^8 \setminus \{\bar m^2 = -1\}$):** there are exactly 6 isolated real fixed points (4 orbits under $(\bar a, \bar b) \mapsto (-\bar a, -\bar b)$), all with $\bar m^2 > -1$, listed in Table 2. None has $\mathrm{RD}_8 = 1$ or $\mathrm{RD}_4 = 1$. In particular, $\tilde C_2^4$ has $\mathrm{RD}_8 = 4$ ($3$ in the $U(4)\times U(4)$ sector) vs. $\mathrm{RD}_4 = 2$ ($1$), and $A_2^{4,\pm}$ has $\mathrm{RD}_8 = 3$ vs. $\mathrm{RD}_4 = 2$. At $I_1 = 1$, $V_6 > 0$ globally for $O(32)$, $\tilde C_2^4$ ($V_6 \ge 0.049310229$), and $\tilde A_2^{4,\pm}$ ($V_6 \ge 0.028077608$), whereas $A_2^{4,\pm}$ is unbounded below in both $V_6$ ($V_6 = [-2.1998926 \pm 4.94 \times 10^{-8}] < 0$ at $\frac{1}{2} I_4$ for $\bar a < 0$, or $\frac{1}{2} D_-$ for $\bar a > 0$) and $V_4$ ($V_4(\operatorname{diag}(1,0,0,0)) = [-0.66002463 \pm 2.27 \times 10^{-9}] < 0$).
- **WH ($\kappa = \frac{4}{3}$, on $\mathbb{R}^8 \setminus \{\bar m^2 = -1\}$):** there are exactly 6 isolated real fixed points (4 orbits), all with $\bar m^2 > -1$, listed in Table 3, with $\mathrm{RD}_8 = (3, 2, 3, 2)$ and $\mathrm{RD}_4 = (3, 2, 2, 2)$. None has $\mathrm{RD}_8 = 1$ or $\mathrm{RD}_4 = 1$.
- **CS ($\kappa = 2$, on $\bar m^2 > -1$):** there are **zero** nontrivial real fixed points (all 4 algebraic orbits yield $t = \hat g_1 < 0$ and $D = 1 + \bar m^2 < 0$; Table 3).

*Proof.* (a) Under $g_1 = u_1 + u_2/4$, $g_2 = u_2$, $a = x$ and $\hat g = \mathcal{I}_3 \bar g$, $\beta_g = 0$ is identical to the one-loop system of Theorem 2(a) at $\epsilon = 1$. At $O(32)$, $\beta_{g_2}$ and $\beta_a$ vanish identically for $\bar g_2 = \bar a = 0$, so $J$ is block upper-triangular with $(\bar g_2, \bar a)$ block $\operatorname{diag}(-1 + \frac{24}{80}, -1 + \frac{24}{80}) = \operatorname{diag}(-\frac{7}{10}, -\frac{7}{10})$, and $(\bar m^2, \bar g_1)$ determinant $(-2 - \frac{17}{40}\frac{\mathcal{I}_2'}{\mathcal{I}_3})(1) - (-34\mathcal{I}_2)(\frac{\mathcal{I}_3'}{80\mathcal{I}_3^2}) = -2 - \frac{17}{40}(\mathcal{I}_2/\mathcal{I}_3)' = -2 - \frac{17}{40}(3\kappa - 2) < 0$.

(b) By $G_P$-invariance, each of the $3 + 4 + 6 + 12 + 10 = 35$ coupling-monomial traces ($-\frac{1}{2}\operatorname{tr}\bar H_2$, $-\frac{1}{2}\operatorname{tr}\bar H_4$, $\frac{1}{2}\operatorname{tr}\bar H_2^2$, $\operatorname{tr}(\bar H_2\bar H_4)$, $-\frac{1}{2}\operatorname{tr}\bar H_2^3$) lies in $\mathcal{P}_2^{G_P}$, $\mathcal{P}_4^{G_P}$, or $\mathcal{P}_6^{G_P}$ (dimensions $1, 3, 4$). In `verify.py` section `[5]`, all 35 monomials are matched identically in exact rational arithmetic on 8 complex diagonal backgrounds containing invertible $1\times 1$, $3\times 3$, and $4\times 4$ evaluation matrices; the $a = b = 0$ sector also matches [2, Eqs. (17a)–(17f)] at $N_f = 4$. Multiplying $\beta_g = 0$ by $\mathcal{I}_3$ and $\beta_\lambda = 0$ by $\mathcal{I}_2 \mathcal{I}_3$ leaves only $\kappa = \mathcal{I}_2 \mathcal{I}_4 / \mathcal{I}_3^2$. With $d\mu = \partial_t R_k \, d^3q/(2\pi)^3 \ge 0$ and $Q = q^2 + R_k + k^2 \bar m^2 > 0$, Cauchy–Schwarz on $\int Q^{-1} Q^{-2}\,d\mu$ gives $\mathcal{I}_3^2 \le \mathcal{I}_2 \mathcal{I}_4$. At $g_2 = a = \lambda_2 = g_3 = b = 0$, $\hat\lambda_1 = \frac{232}{276}\kappa \hat g_1^2 = \frac{58}{69}\kappa \hat g_1^2$, so $\hat g_1^{-1} = 80 - 54\cdot\frac{58}{69}\kappa = 80 - \frac{1044}{23}\kappa = 0$ at $\kappa_c = \frac{460}{261}$.

(c) When $\bar g = 0$, $\beta_{m^2} = 0$ gives $\bar m^2 = 0$, and $\beta_g = 0$ gives $-54\bar\lambda_1 - \frac{15}{2}\bar\lambda_2 = -20\bar\lambda_2 - 9\bar g_3 = -20\bar b = 0$, yielding the $H_6$ line. Because the coefficients of $\mathcal{I}_2, \mathcal{I}_3, \mathcal{I}_4$ all vanish along this line, $\mathcal{I}_n'(0)$ drops out of $J_8$, and the symbolic characteristic polynomial is verified in `verify.py` section `[5]`. For $c \in \{800, 1088\}$, the roots of $\lambda^2 + \lambda - c v = 0$ have sum $-1$ and product $-c v$: one has $\operatorname{Re}\lambda < 0$ when $v \ge 0$, and both have $\operatorname{Re}\lambda < 0$ when $v < 0$.

(d) For $\hat g \neq 0$, scale out a nonzero quartic coupling (using homogeneity $\hat g \mapsto t \hat g$, $\hat\lambda \mapsto t^2 \hat\lambda$). For each $\kappa \in \{1, \frac{4}{3}, 2\}$, `verify.py` section `[5]` checks all four cases without assuming $\det J_{mm} \neq 0$ (using augmented-matrix minors, which must all vanish whenever a linear system in $\tilde\lambda$ is consistent):
1. $\hat g_1 = \hat g_2 = 0$, $\hat a = 1$: $\beta_{\lambda_1} = 0$ gives $\frac{15}{4}\tilde b = 0$, then $\beta_a = 0$ gives $0 = 1$, impossible.
2. $\hat g_1 = 0$, $\hat g_2 = 1$, $\hat a = 0$: $\beta_a = 0$ forces $\tilde b = 0$; the $4\times 4$ augmented determinant of $(\beta_{\lambda_1}, \beta_{\lambda_2}, \beta_{g_3}, \beta_{g_1})$ in $(\tilde\lambda_1, \tilde\lambda_2, \tilde g_3)$ is nonzero.
3. $\hat g_1 = 0$, $\hat g_2 = 1$, $\hat a = \sigma \neq 0$ ($s = \sigma^2 > 0$, $\tilde b = \sigma \hat b$): the $\gcd$ in $\mathbb{Q}[s]$ of two $5\times 5$ minors of the $6\times 5$ augmented matrix has degree 0.
4. $\hat g_1 = 1$, $\hat g_2 = r$:
   - If $\hat a = 0$ ($\tilde b = 0$), the $4\times 4$ augmented determinant factors as $r f_5(r)$ with $\deg f_5 = 5$, $\gcd(f_5, \det M_3) = 1$, $\det M_3(0) \neq 0$, and $f_5$ has a unique (simple) real root. For Litim,
     $$f_5(r) = 477225 r^5 + 293580 r^4 + 5933088 r^3 + 19295104 r^2 + 65897728 r + 44416000.$$
   - If $\hat a = \sigma \neq 0$ ($s = \sigma^2 > 0$, $\tilde b = \sigma \hat b$), three $5\times 5$ minors $P_1, P_2, P_3 \in \mathbb{Q}[r, s]$ of the $6\times 5$ augmented matrix (with $\deg_s P_1 = \deg_s P_2 = 2$ and $\gcd(\operatorname{lc}_s P_1, \operatorname{lc}_s P_2) = \gcd(\operatorname{lc}_s P_1, \operatorname{lc}_s P_3) = 1$) satisfy $f_9(r) := \gcd(\operatorname{Res}_s(P_1, P_2), \operatorname{Res}_s(P_1, P_3))$ of degree 9, with exactly 3 simple real roots. For Litim,
     $$\begin{aligned}
     f_9(r) &= 194976790710975 r^9 + 1029146069114100 r^8 + 2474120103554880 r^7 \\
     &\quad + 4604178997866240 r^6 + 5742963154598400 r^5 + 4666071585208320 r^4 \\
     &\quad + 1295804190375936 r^3 - 2961190204538880 r^2 - 4427235106816000 r - 1782677733376000.
     \end{aligned}$$
     At each real root of $f_9$, eliminating $s^2$ between $P_1$ and $P_2$ yields a unique $s$: one root has $s < 0$ (rejected: Litim $r = -0.73338417$, $s = -26.642158$; WH $r = -0.65544773$, $s = -43.656592$; CS $r = -0.56570046$, $s = -88.785266$) and two have $s > 0$ with $\det M_4 \neq 0$, giving unique $\tilde\lambda$.

For each of the 4 orbits, $t = 1/q_0$ is unique and nonzero, and $\beta_{m^2} = 0$ with $\mathcal{I}_2/\mathcal{I}_3 = (c_2/c_3)(1 + \bar m^2)$ gives $\bar m^2 = -c_m/(2 + c_m)$ and $D = 2/(2 + c_m)$, where $c_m = (c_2/c_3)(34\hat g_1 + \frac{15}{2}\hat g_2)$ (at $O(32)$, $\bar m^2 = -\frac{391}{1187}$ for Litim, $-\frac{391}{615}$ for WH, and $-\frac{391}{329}$ with $D = -\frac{62}{329} < 0$ for CS). Writing $\mathcal{I}_n = K^{-1} c_n D^{-(p_0 + n - 2)}$ (e.g., $K = 3\pi^2$ for Litim and $K = 2\pi^2$ for WH), scaling out $K^{-1}$ is a diagonal similarity on $J_8$ (since $\bar g \propto K$, $\bar\lambda \propto K^2$), preserving all eigenvalues. For $a = b = 0$, $J_8$ decouples symbolically into a $6\times 6$ $U(4)\times U(4)$ block and a $2\times 2$ anomalous block. All eigenvalues are enclosed via `acb_poly.roots` with strict sign of $\operatorname{Re}\lambda$; every root counted as real has its real-part ball strictly disjoint from all other roots of its real characteristic polynomial (meaning each decoupled $6\times 6$ or $2\times 2$ block's characteristic polynomial when $a = b = 0$, and likewise each decoupled $3\times 3$ block (plus the scalar $1\times 1$ entry) of $J_4$ and $J_{mm}$, since $O(32)$ has degenerate eigenvalues shared across the two blocks; so no such root can belong to a conjugate pair), and every root counted as non-real has $|\operatorname{Im}\lambda| > 0$.

For the Litim $V_6$ lower bounds on $\{I_1 = 1\}$, write $p_i = \frac{1}{4} + \delta_i$ with $\delta_i \in [-\frac{1}{4}, \frac{3}{4}]$ and $\sum_i \delta_i = 0$, so $I_2 = \sum_i \delta_i^2 = S - \frac{1}{4}$ and $I_3 = \sum_i \delta_i^3$. By Theorem 1(a), $|I_{\det}| \le \frac{1 - S}{6} = \frac{1}{8} - \frac{1}{6} I_2$, so
$$V_6(\Phi) \ge c_0 + \sum_{i=1}^{4} h(\delta_i), \qquad c_0 = \bar\lambda_1 - \frac{|\bar b|}{8}, \quad h(\delta) = \alpha \delta^2 + \beta \delta^3, \quad \alpha = \bar\lambda_2 + \frac{|\bar b|}{6}, \quad \beta = \bar g_3.$$
At both $\tilde C_2^4$ and $\tilde A_2^{4,\pm}$, $\alpha < 0$ and $\beta > 0$, so $h'(\delta) = \delta(2\alpha + 3\beta\delta)$ implies $\min_{\delta \ge -1/4} h(\delta) = \min\bigl(h(-\frac{1}{4}), h(-\frac{2\alpha}{3\beta})\bigr) = \min\bigl(\frac{\alpha}{16} - \frac{\beta}{64}, \frac{4\alpha^3}{27\beta^2}\bigr)$. In both cases `verify.py` certifies $h(-\frac{1}{4}) < \frac{4\alpha^3}{27\beta^2}$ and $c_0 + 4 h(-\frac{1}{4}) > 0$. $\square$

**Table 2.** Litim ($\kappa = 1$) nontrivial real fixed-point orbits (showing the $\bar a \le 0$ representative; full `arb`/`acb` balls in `check_output.txt` section `[5]`, radii $\le 1$ ulp). Parentheses in $\mathrm{RD}$ denote the $U(4)\times U(4)$ sector; $n_{\mathrm{cplx}}$ counts non-real eigenvalues of $J_8$; $n_{mm}^-$ counts negative eigenvalues of $J_{mm}$.

| Orbit | $\bar m^2$ | $\bar g_1$ | $\bar g_2$ | $\bar a$ | $\bar\lambda_1$ | $\bar\lambda_2$ | $\bar g_3$ | $\bar b$ | $\mathrm{RD}_8$ ($n_{\mathrm{cplx}}$) | $\mathrm{RD}_4$ | $n_{mm}^-$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $O(32)$ | `-0.32940185` | `0.25800185` | `0` | `0` | `0.083437673` | `0` | `0` | `0` | `3 (2)` (`0`) | `3 (2)` | `0` |
| $\tilde C_2^4$ | `-0.38128969` | `0.31042151` | `-0.25480105` | `0` | `0.13253351` | `-0.16850052` | `0.65757035` | `0` | `4 (3)` (`4`) | `2 (1)` | `0` |
| $A_2^{4,\pm}$ | `-0.34948812` | `0.63991763` | `-1.7332563` | `-3.8205163` | `-0.026658710` | `8.1232349` | `-11.830289` | `-17.385871` | `3` (`4`) | `2` | `1` |
| $\tilde A_2^{4,\pm}$ | `-0.40273170` | `0.21167940` | `0.17472996` | `-0.73656739` | `0.18149243` | `-0.32412913` | `0.62617714` | `0.39895764` | `2` (`4`) | `2` | `0` |

Complete Litim spectra (and ratios $(r, s)$: $\tilde C_2^4$ `(-0.82082279, 0)`, $A_2^{4,\pm}$ `(-2.7085616, 35.644782)`, $\tilde A_2^{4,\pm}$ `(0.82544625, 12.107872)`):
- $O(32)$: $J_8$: `-1.239128`, `-1.051756` ($\times 2$), `1.733668`, `1.734280`, `4.790449` ($\times 2$), `11.06766`; $J_4$: `-1.310667`, `-1.245513` ($\times 2$), `2.275491`; $J_{mm}$: `1.733668`, `4.045226` ($\times 2$), `7.974874`.
- $\tilde C_2^4$: $J_8$: `-1.139920`, `-0.5278259`, `-0.1500702 ± 2.849010 i`, `2.807475 ± 0.3592560 i`, `8.422473`, `14.38569`; $J_4$: `-1.208895`, `2.673956`, `8.876032`, `-0.6593659`; $J_{mm}$: `0.9925097`, `3.649776`, `10.28774`, `6.742234`. ($V_4(\mathrm{iso}) = 0.3104215$, $V_4(\mathrm{r1}) = 0.1193207$, $V_6 \ge 0.049310229$.)
- $A_2^{4,\pm}$: $J_8$: `-15.49874 ± 2.195651 i`, `-1.018248`, `1.846686`, `2.301995 ± 7.456139 i`, `10.75371`, `32.84744`; $J_4$: `-111.8912`, `-1.270642`, `2.419645`, `19.74685`; $J_{mm}$: `-14.14928`, `0.7890111`, `5.587704`, `23.38720`. ($V_4(\mathrm{iso}) = 0.1623531$, $V_4(\mathrm{r1}) = -0.66002463$, $V_6(\mathrm{iso}) = -2.1998926$.)
- $\tilde A_2^{4,\pm}$: $J_8$: `-1.096756`, `-0.3134085`, `0.05258566 ± 3.395425 i`, `3.182465 ± 0.2409935 i`, `9.995009`, `15.99667`; $J_4$: `-1.168514`, `-0.3958774`, `2.865672`, `8.740935`; $J_{mm}$: `1.506977`, `4.082309`, `7.940371`, `11.40523`. ($V_4(\mathrm{iso}) = 0.1196085$, $V_4(\mathrm{r1}) = 0.3427269$, $V_6 \ge 0.028077608$.)

**Table 3.** Wegner–Houghton ($\kappa = 4/3$) and Callan–Symanzik ($\kappa = 2$) orbits (`check_output.txt` section `[5]`).

| Regulator | Orbit | $r$ | $s$ | $\bar m^2$ (or $t$, $D$) | $\mathrm{RD}_8$ ($n_{\mathrm{cplx}}$) | $\mathrm{RD}_4$ | $n_{mm}^-$ | Full $J_8$ spectrum (WH) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WH | $O(32)$ | `0` | `0` | `-0.6357724` | `3 (2)` (`0`) | `3 (2)` | `0` | `-1.58950` ($\times 2$), `-1.30278`, `2.79278`, `3.08036`, `9.00914` ($\times 2$), `21.3850` |
| WH | $\tilde C_2^4$ | `-0.7434110` | `0` | `-0.7168423` | `2 (1)` (`2`) | `2 (1)` | `0` | `-1.22758`, `-1.21499`, `0.419760 ± 5.28695 i`, `4.77402`, `6.77823`, `17.8136`, `32.0498` |
| WH | $A_2^{4,\pm}$ | `-2.296795` | `30.06445` | `-0.7965123` | `3` (`4`) | `2` | `1` | `-36.7789 ± 11.4651 i`, `-0.983128`, `4.73496`, `13.7380 ± 17.5112 i`, `22.5970`, `104.436` |
| WH | $\tilde A_2^{4,\pm}$ | `0.6404153` | `9.100088` | `-0.7471826` | `2` (`2`) | `2` | `0` | `-1.17435`, `-1.04462`, `1.06022 ± 6.67249 i`, `5.60272`, `8.07921`, `22.2591`, `37.8760` |
| CS | $O(32)$ | `0` | `0` | $t = -0.09274194$, $D = -0.1884498$ | — | — | — | outside $\bar m^2 > -1$ |
| CS | $\tilde C_2^4$ | `-0.5934843` | `0` | $t = -0.07618860$, $D = -0.2855043$ | — | — | — | outside $\bar m^2 > -1$ |
| CS | $A_2^{4,\pm}$ | `-1.640982` | `21.26635` | $t = -0.04532202$, $D = -1.034866$ | — | — | — | outside $\bar m^2 > -1$ |
| CS | $\tilde A_2^{4,\pm}$ | `0.4369817` | `4.863135` | $t = -0.05587498$, $D = -0.3158816$ | — | — | — | outside $\bar m^2 > -1$ |

*Why $\mathrm{RD}_8$ differs from $\mathrm{RD}_4$.* For a non-symmetric real matrix $J_8$, the Schur determinant identity $\det J_8 = \det J_{mm} \det J_4$ preserves only the parity $\mathrm{RD}_8 \equiv \mathrm{RD}_4 + n_{mm}^- \pmod 2$ (inertia additivity holds for symmetric matrices, not general non-symmetric ones). At $A_2^{4,\pm}$, eliminating the sextic sector drops a strictly relevant mode of $J_{mm}$ (`-14.14928` for Litim), giving $\mathrm{RD}_8 = 2 + 1 = 3$. At Litim $\tilde C_2^4$, $J_{mm}$ has all four eigenvalues strictly positive, yet the $6\times 6$ $U(4)\times U(4)$ block of $J_8$ acquires a complex-conjugate pair `-0.1500702 ± 2.849010 i` in the open left half-plane (leaving $\operatorname{sgn}\det J_8$ unchanged), shifting $\mathrm{RD}_8$ from `2 (1)` to `4 (3)`. Under WH, that pair moves to `+0.419760 ± 5.28695 i`, restoring $\mathrm{RD}_8 = 2$ (`1` in $U(4)\times U(4)$). Note also that all three non-$O(32)$ orbits carry non-real $J_8$ eigenvalues under both Litim and WH (and vanish together with $O(32)$ under CS at $\kappa = 2 > \kappa_c$); since a unitary 3D CFT has real scaling dimensions, these features signal strong sensitivity to the origin-expanded $O(\phi^6)$ truncation, though they do not rule out a genuine fixed point in the untruncated theory.

---

## 8. Heuristic Six-Loop $d = 3$ Resummation and Open Questions

**Caveat:** Everything in Sections 8.1–8.2 is a **heuristic** finite-order resummation, **not** a proof at $d = 3$. The `arb` intervals certify only the numerical values of the specified finite-order Padé and conformal-Borel–Leroy (CBL) approximants (with exact integral tails and `acb.integral` using `analytic=True` on the square-root branch cut), not the error relative to any exact nonperturbative $d = 3$ RG function.

For a series $\sum_{k=0}^{K} c_k g^k$ with Lipatov parameter $A > 0$, the CBL approximant with parameters $(b, \alpha)$ is
$$\mathcal{S}_{K,b,\alpha}(g) = \sum_{m=0}^{K} u_m \int_0^\infty t^b e^{-t} \frac{w(A g t)^m}{\bigl(1 - w(A g t)\bigr)^{2\alpha}}\,dt, \qquad w(z) = \frac{\sqrt{1 + z} - 1}{\sqrt{1 + z} + 1},$$
where $u_m = \sum_{k=0}^{m} \frac{4^k}{(k+b)!} \binom{2k - 2\alpha + m - k - 1}{m - k} \frac{c_k}{A^k}$ (with $\binom{p+r-1}{r} = \prod_{j=0}^{r-1}\frac{p+j}{j+1}$). Along a ray $\hat g = q_{\max} d$ with $q_{\max}(d) = 1$, Theorem 1(c) gives $A = 6$ in $\overline{\mathrm{MS}}$. Specifically, with expansion variable $g = q_{\max}$ (so $g = \hat u_1$ on the $O(32)$ axis), we apply $\mathcal{S}_{K,b,\alpha}$ to the normalized series $\beta_i / q_{\max}$ with $K = L$ (multiplied back by $q_{\max}$ when reporting $(\beta_{\bar u}, \beta_{\bar v}, \beta_{\bar w})$ in Section 8.2), to $\omega_{T_4} = \partial_{\hat x}\beta_{\hat x}|_{\hat u_2 = \hat x = 0}$ with $K = L$ (analogously $\partial_{\bar w}\beta_{\bar w}|_{\bar v = \bar w = 0}$ in Section 8.2, reporting $y_{4,4} = -\omega_{T_4}$), to $\nu^{-1} = 2 - \gamma_{m^2}$ with $K = L$, and to $\eta / q_{\max}^2$ with $K = L - 2$ (multiplied back by $q_{\max}^2$).

### 8.1 Six-loop $\epsilon$-expansion and 3D $\overline{\mathrm{MS}}$ ($\epsilon = 1$)

For $O(32)$, the partial sums of $y_{4,4}(\epsilon) = -\omega_{T_4}(\epsilon)$ at $\epsilon = 1$ ($L = 1, \dots, 6$) are `0.7000000`, `0.7893750`, `0.8290710`, `0.8441635`, `0.8320589`, `0.8473406`. The Padé approximants $[m/n] = P/Q$ (normalized by $Q(0) = 1$) of $C(\epsilon) = y_{4,4}(\epsilon)$ at $\epsilon = 1$ (with $[3/2]$ and $[2/3]$ using the $O(\epsilon^5)$ series and $[3/3]$, $[4/2]$, and $[2/4]$ using the $O(\epsilon^6)$ series; all $Q C - P$ residuals through order $m + n$ certified finite, containing $0$, and below $10^{-20}$) are $[3/2] = 0.8621796$ (defective: certified uncancelled simple real pole at $\epsilon = [0.1436707 \pm 7.27 \times 10^{-9}] \in (0, 1)$, where $P(\epsilon) = [-1.1553 \times 10^{-6} \pm 1.22 \times 10^{-11}]$), $[2/3] = 0.8440390$, $[3/3] = 0.8401283$, $[4/2] = 0.8389961$, and $[2/4] = 0.8393344$ (the latter four certified free of real poles in $[0, 1]$).

Resumming the 3D $\overline{\mathrm{MS}}$ series at fixed $\epsilon = 1$ on the $O(32)$ axis (`check_output.txt` section `[6]`, `arb` bisection brackets; radii $\le 1$ ulp) gives:

| $(L, b, \alpha)$ | $\hat u_1^*$ | $y_{4,4}$ | $\eta$ | $\nu^{-1}$ |
| --- | --- | --- | --- | --- |
| `(5, 15, 0)` | `0.0144357` | `0.82461` | `0.0090163` | `1.03340` |
| `(5, 20, 0)` | `0.0144867` | `0.81956` | `0.0093295` | `1.03498` |
| `(6, 10, 0)` | `0.0144293` | `0.83580` | `0.0083478` | `1.02839` |
| `(6, 15, 0)` | `0.0144075` | `0.83198` | `0.0084696` | `1.03096` |
| `(6, 20, 0)` | `0.0144234` | `0.82860` | `0.0086438` | `1.03201` |
| `(6, 25, 0)` | `0.0144484` | `0.82504` | `0.0088304` | `1.03318` |
| `(6, 20, 1)` | `0.0143881` | `0.83446` | `0.0082223` | `1.03046` |

Away from the $O(32)$ ray, on a discrete grid of 171 distinct rays in $\mathcal{C} \cap \{\hat x \ge 0\}$ normalized by $q_{\max}(d) = 1$, restricting to the 163 rays with $|d_2| + |d_3| \ge \frac{1}{2}$ and the four moderate radii $q_{\max} \in \{0.008, 0.015, 0.03, 0.06\}$ (up to roughly $4 \hat u_1^*$), the minimum of $\|\beta\|/\|\hat g\|$ (Euclidean norm in $(\hat u_1, \hat u_2, \hat x)$) at $L = 6$, $\alpha = 0$ is `[0.13453 ± 2.70e-6]` for $b = 15$ and `[0.14683 ± 1.63e-6]` for $b = 20$ (this is a pointwise grid check, not a continuous exclusion).

At much stronger coupling ($q_{\max} \approx 6\text{--}7\,\hat u_1^*$), two near-zeros of the single $(L, b, \alpha) = (6, 20, 0)$ approximant, `cand_A` $= (0.04406, 0.05611, 0.34613)$ ($q_{\max} = 0.10135$) and `cand_U4` $= (0.12115, -0.11480, 0)$ ($q_{\max} = 0.092450$), fail basic convergence and unitarity/physicality checks (values below are $\beta / q_{\max}$):

| Point | `(5, 20, 0)` | `(6, 20, 0)` | `(6, 12, 0)` | `(6, 20, 1)` | $(\eta, \nu^{-1})$ at `(6, 12, 0)` | $(\eta, \nu^{-1})$ at `(6, 20, 0)` |
| --- | --- | --- | --- | --- | --- | --- |
| `cand_A` | `(0.8691, -0.3770, -1.291)` | `(0.0003988, -3.381e-5, -0.0006666)` | `(-0.9310, 0.4131, 0.9179)` | `(-2.736, 1.171, 3.526)` | `(-0.62882, -1.2387)` | `(0.0060371, -0.69352)` |
| `cand_U4` | `(0.4317, 0.9114, 0)` | `(0.0002376, 0.0003031, 0)` | `(-0.8607, -1.294, 0)` | `(-1.515, -2.933, 0)` | `(-0.29166, -0.53419)` | `(0.18870, -0.43510)` |

Both exhibit $O(1)$ sign-reversing swings across $(L, b, \alpha)$, negative $\nu^{-1}$ at both $b = 12$ and $b = 20$, and negative $\eta$ at $b = 12$; they are therefore unconverged resummation artifacts rather than credible fixed-point candidates. (For the $x = 0$ $U(n)\times U(4)$ theory, [9, App. A.2] also reports six-loop resummed estimates $n_+(4, 3) = 10.001(15)$ from Padé and $9.978(98)$ from Padé–Borel–Leroy, well above $n = 4$.)

### 8.2 Comparison with the six-loop 3D MZM series of Butti, Pelissetto, and Vicari (2003)

We also evaluate CBL approximants of the exact printed decimal coefficients of [3, Table 3, p. 28] (57 $(b^u, b^v)$ and 43 $b^w$ entries for $L = 3, \dots, 6$, combined with the exact $L = 1, 2$ coefficients of [3, Eqs. (4.5)–(4.7)]), with $a \in [0.00881961, 0.00881963]$ and $A_0 = \frac{6\pi a}{5}$ (note: the `arb` balls enclose the CBL integral of the printed decimals and the interval for $a$, without adding table-rounding uncertainty; the 153 nonzero printed entries carry 8 to 13 decimal places, while the 4 entries $b^v_{L+1,0,0}$ for $L = 3, \dots, 6$ are exact `0`). All six loops obey exact printed $T_4$ degeneracy and the $\frac{8}{17}$ shift identity to within $10^{-10}$. On the $O(32)$ axis at $L = 6$, $\alpha = 0$, we obtain:
- $b = 10$: $\bar u^* = [1.122 \pm 1.88 \times 10^{-4}]$, $y_{4,4} = [0.8061 \pm 8.28 \times 10^{-5}]$;
- $b = 15$: $\bar u^* = [1.122 \pm 3.44 \times 10^{-4}]$, $y_{4,4} = [0.8040 \pm 3.19 \times 10^{-5}]$;
- $b = 20$: $\bar u^* = [1.1225 \pm 5.86 \times 10^{-5}]$, $y_{4,4} = [0.80196 \pm 8.38 \times 10^{-6}]$.

In [3, Sec. 4.2, p. 21], it is reported that $\beta_{\bar w}$ vanishes only for $\bar w = 0$ (using the method of [3, Sec. 3.3, p. 16], where the stated reliability window is $-2 \lesssim \bar u, \bar v \lesssim 4$). Evaluating $(\beta_{\bar u}, \beta_{\bar v}, \beta_{\bar w})$ at three collinear points inside $\operatorname{int}\mathcal{C}$ — `neg_v1` $= (2, -\frac{9}{5}, 1)$ (inside that window), `neg_v_bd` $= (\frac{13}{6}, -2, \frac{5}{6}) = \frac{2}{3}(2, -\frac{9}{5}, 1) + \frac{1}{3}(\frac{5}{2}, -\frac{12}{5}, \frac{1}{2})$ (on $\bar v = -2$), and `neg_v2` $= (\frac{5}{2}, -\frac{12}{5}, \frac{1}{2})$ (just past $\bar v = -2$) — as well as at the one-loop-matched counterparts of `cand_A` and `cand_U4` (note that MZM and $\overline{\mathrm{MS}}$ are distinct schemes at strong coupling, so this comparison is only qualitative) gives (`check_output.txt` section `[6]`):

| Point $(\bar u, \bar v, \bar w)$ | `(4, 15)` | `(5, 15)` | `(6, 10)` | `(6, 15)` | `(6, 20)` |
| --- | --- | --- | --- | --- | --- |
| `(2, -9/5, 1)` | `(-0.5040, 1.710, -0.05980)` | `(-0.5021, 1.718, -0.06432)` | `(-0.5026, 1.740, -0.07149)` | `(-0.5021, 1.732, -0.06917)` | `(-0.5021, 1.726, -0.06720)` |
| `(13/6, -2, 5/6)` | `(-0.5947, 2.093, 0.01508)` | `(-0.5937, 2.099, 0.01056)` | `(-0.5961, 2.129, 0.00326)` | `(-0.5950, 2.118, 0.00564)` | `(-0.5945, 2.110, 0.00764)` |
| `(5/2, -12/5, 1/2)` | `(-0.7145, 2.815, 0.08735)` | `(-0.7159, 2.816, 0.08331)` | `(-0.7230, 2.876, 0.07666)` | `(-0.7201, 2.852, 0.07886)` | `(-0.7185, 2.838, 0.08070)` |
| `(88/25, 449/100, 173/25)` | `(15.88, -5.874, -5.422)` | `(18.29, -7.410, -8.288)` | `(48.52, -31.68, -42.08)` | `(31.42, -17.68, -22.79)` | `(23.88, -11.81, -14.46)` |
| `(969/100, -459/50, 0)` | `(6.908, 13.30, 0)` | `(6.285, 15.15, 0)` | `(0.61, 51.38, 0)` | `(3.89, 30.56, 0)` | `(5.244, 21.95, 0)` |

Across all five $(L, b)$ approximants (with $\alpha = 0$), $\beta_{\bar w} < 0$ at $(2, -\frac{9}{5}, 1)$ and $\beta_{\bar w} > 0$ already at $(\frac{13}{6}, -2, \frac{5}{6})$, so by continuity of each CBL approximant along the subsegment joining them (which lies strictly in $\operatorname{int}\mathcal{C}$ with $\bar w \ge \frac{5}{6}$), $\beta_{\bar w}$ vanishes for $\bar w > 0$ at some $\bar v \in (-2, -\frac{9}{5})$ — near the $\bar v = -2$ boundary of the approximate $-2 \lesssim \bar u, \bar v \lesssim 4$ window of [3, Sec. 3.3] — and remains positive at the further collinear endpoint $(\frac{5}{2}, -\frac{12}{5}, \frac{1}{2})$ (which lies just past $\bar v = -2$), paralleling the one-loop surface $\epsilon = 6(u - v)$ noted in [4, App. A, pp. 9–10]. However, every approximant satisfies $\beta_{\bar u} < -0.5$ and $\beta_{\bar v} > 1.7$ at all three tested points (with $\beta_{\bar v} > 2$ at $(\frac{13}{6}, -2, \frac{5}{6})$, and $\beta_{\bar u} < -0.7$ and $\beta_{\bar v} > 2.8$ at $(\frac{5}{2}, -\frac{12}{5}, \frac{1}{2})$), so there is no common zero at those tested points.

### 8.3 Remaining open questions and limitations

1. **Nonperturbative $d = 3$ existence or nonexistence.** A rigorous resolution of PC-5344 at $d = 3$ remains open. Possible routes include dedicated $SU(4)_L \times SU(4)_R$ conformal-bootstrap bounds incorporating the additional Levi–Civita sum rules and singlet-gap assumptions (as noted in [13, Sec. 1], $SU(4)\times SU(4)$ has extra sum rules relative to $U(4)\times U(4)$ that require further assumptions to tighten the bounds obtained there), non-polynomial / higher-derivative FRG (LPA$'$ and $O(\partial^2)$, as well as $O(\phi^8)$ and higher expansions, noting from Proposition 1(c) that complex diagonal backgrounds are mandatory starting at $O(\phi^8)$ to separate all 8 invariants), and high-precision 3D lattice Monte Carlo simulations of the $N_f = 4$ LGW model with $\operatorname{Re}\det\Phi$.
2. **Higher-loop fixed-dimension series.** Extending the 3D MZM series past six loops with the $\det\Phi$ coupling included would sharpen the heuristic resummation (an unrefereed preprint [19] reports ten-loop 3D fixed-dimension series for $U(n)\times U(m)$ without the axial-anomaly determinant term; it is not used as a premise here).
3. **Strong-coupling and $L \ge 3$ truncated $\overline{\mathrm{MS}}$ flows.** Theorem 4(a) covers all $\epsilon \ge 0$ and all of $\mathbb{R}^3$ only at $L = 2$ (and excludes strictly IR-stable, not necessarily degenerate, fixed points at $\epsilon = 0$ and the 7 discriminant roots); Theorem 4(b) covers $L = 2, \dots, 6$ only inside $\overline{B_{3/200}}$ (in $G$-orthonormal $y$-coordinates) and, for runaway, on $\mathcal{K} = \mathcal{C} \cap \{y_0 \le (3/200)/\sqrt{17}\}$ with $R(0) > 0$ and $0 \le \epsilon \le 9/200$.
4. **Non-polynomial fractional-instanton terms and QCD matching.** The unrefereed preprint [18, Sec. V.D, Eq. (48)] (not used as a premise) discusses a distinct model containing non-analytic fractional powers of $\det\Phi$ motivated by $Q = 1/3$ and $Q = 2/3$ fractional instantons, outside the polynomial LGW framework analyzed here. Likewise, establishing where massless four-flavor QCD at finite temperature lands inside the LGW coupling space is separate from the LGW fixed-point question.

---

## Appendix A. Complete Exact One- to Six-Loop $\overline{\mathrm{MS}}$ RG Coefficients

Each line below gives the exact coefficient of $\hat u_1^a \hat u_2^b \hat x^c$ in `bu1` $= \beta_{\hat u_1}^{(L)}$, `bu2` $= \beta_{\hat u_2}^{(L)}$, `bx` $= \beta_{\hat x}^{(L)}$, `gam` $= \gamma_\phi^{(L)}$, and `gam_m2` $= \gamma_{m^2}^{(L)}$, in the convention $(\hat u_1, \hat u_2, \hat x) = (u_1, u_2, x)/(16\pi^2)$, $d = 4 - \epsilon$, $\beta_{\hat g_i} = -\epsilon \hat g_i + \sum_{L=1}^6 \beta_{\hat g_i}^{(L)}$, $\eta = 2\gamma_\phi$, $\nu^{-1} = 2 - \gamma_{m^2}$. Here `z3`..`z9` denote $\zeta_3, \dots, \zeta_9$ and `z35` denotes $\zeta_{3,5} = \sum_{1 \le m < n} m^{-3} n^{-5}$. All 273 nonzero monomials are reproduced verbatim from `check_output.txt` section `[7]` (SHA-256 of the 273 newline-joined lines below: `bbebb4f6f8fa467c86a6406477da495d40ccb1f616946ec16409143d7bd42ae6`). *Attribution and license notice:* this table is computed from (and contains information derived from) *6loop phi^4 theory* by E. Panzer and M. V. Kompaniets (University of Oxford, copyright 2017, `https://doi.org/10.5287/bodleian:pvx4nMyQr`), made available under the Open Data Commons Attribution License (ODC-By) v1.0 (`https://opendatacommons.org/licenses/by/1-0/`). Original text and original derived data in this submission are licensed under CC BY 4.0 and original code in `verify.py` under Apache-2.0, while the embedded reformatted extracts `KP6_DATA`, `KP_O32_DATA`, and `KP_O8_DATA` in `verify.py` remain conveyed strictly under ODC-By 1.0 (not sublicensed or relicensed). For reference cross-checks, `verify.py` also embeds `ON_T4_DATA` (7 exact mathematical coefficients from `ONdata.m` of [14], no repository license file) and `BPV_T3_DATA` (100 rows: 153 nonzero printed decimal entries and 4 exact zeros from [3, Table 3]).

```text
  bu1 L=1 (2,0,0): 80
  bu1 L=1 (1,1,0): 64
  bu1 L=1 (0,2,0): 12
  bu1 L=1 (0,0,2): 2
  bu1 L=2 (3,0,0): -1320
  bu1 L=2 (2,1,0): -1408
  bu1 L=2 (1,2,0): -968
  bu1 L=2 (1,0,2): -108
  bu1 L=2 (0,3,0): -384
  bu1 L=2 (0,1,2): -16
  bu1 L=3 (4,0,0): 66256 + 17472*z3
  bu1 L=3 (3,1,0): 123072 + 24576*z3
  bu1 L=3 (2,2,0): 120428 + 26496*z3
  bu1 L=3 (2,0,2): 6706 + 2880*z3
  bu1 L=3 (1,3,0): 69120 + 18432*z3
  bu1 L=3 (1,1,2): -932 + 768*z3
  bu1 L=3 (0,4,0): 14052 + 7680*z3
  bu1 L=3 (0,2,2): -3236 - 384*z3
  bu1 L=3 (0,0,4): -79
  bu1 L=4 (5,0,0): -3026360 - 2921344*z3 + 698880*z4 - 2556160*z5
  bu1 L=4 (4,1,0): -6153472 - 6551552*z3 + 1195008*z4 - 5242880*z5
  bu1 L=4 (3,2,0): -24361904/3 - 7789824*z3 + 814848*z4 - 5900800*z5
  bu1 L=4 (3,0,2): -1266184/3 - 396160*z3 + 57984*z4 - 372480*z5
  bu1 L=4 (2,3,0): -23905024/3 - 5435392*z3 + 319488*z4 - 4648960*z5
  bu1 L=4 (2,1,2): 48400/3 - 284928*z3 + 34944*z4 - 53760*z5
  bu1 L=4 (1,4,0): -3547616 - 2568448*z3 + 220416*z4 - 2741760*z5
  bu1 L=4 (1,2,2): 897616/3 - 80640*z3 + 22272*z4 + 122880*z5
  bu1 L=4 (1,0,4): 3146/3 - 4960*z3 + 2496*z4 - 3200*z5
  bu1 L=4 (0,5,0): -479488 - 640000*z3 + 150528*z4 - 593920*z5
  bu1 L=4 (0,3,2): 107632 - 12864*z3 - 3072*z4 + 2560*z5
  bu1 L=4 (0,1,4): -8696 + 672*z3 + 768*z4 - 2560*z5
  bu1 L=5 (6,0,0): 184943424 + 239415872*z3 - 137226240*z4 + 638337920*z5 - 191712000*z6 - 22990848*z3**2 + 295081920*z7
  bu1 L=5 (5,1,0): 511213312 + 644754944*z3 - 370066944*z4 + 1659033600*z5 - 473164800*z6 - 61126656*z3**2 + 723437568*z7
  bu1 L=5 (4,2,0): 791086672 + 1023665120*z3 - 467385504*z4 + 2095164672*z5 - 540360000*z6 - 64096896*z3**2 + 1070677440*z7
  bu1 L=5 (4,0,2): 29865976 + 46514768*z3 - 15116400*z4 + 66923904*z5 - 21093600*z6 - 1096128*z3**2 + 61598880*z7
  bu1 L=5 (3,3,0): 2523524480/3 + 1034913792*z3 - 348192768*z4 + 1714266112*z5 - 371097600*z6 - 44531712*z3**2 + 1134379008*z7
  bu1 L=5 (3,1,2): -206960/3 + 53992512*z3 - 18834624*z4 + 48981504*z5 - 20073600*z6 - 1185024*z3**2 + 39174912*z7
  bu1 L=5 (2,4,0): 1670020144/3 + 655089600*z3 - 174746688*z4 + 1010972288*z5 - 196662400*z6 - 24325888*z3**2 + 822419136*z7
  bu1 L=5 (2,2,2): -111621584/3 + 28919232*z3 - 11500992*z4 + 6520192*z5 - 7958400*z6 - 1095936*z3**2 - 84672*z7
  bu1 L=5 (2,0,4): 304684/3 + 840464*z3 - 328848*z4 + 1418784*z5 - 504800*z6 - 11072*z3**2 + 1248912*z7
  bu1 L=5 (1,5,0): 180331488 + 246061568*z3 - 70576128*z4 + 399478784*z5 - 97484800*z6 - 6209536*z3**2 + 364428288*z7
  bu1 L=5 (1,3,2): -21101044 + 7374144*z3 - 1871808*z4 - 4515328*z5 + 1638400*z6 - 35840*z3**2 - 5362560*z7
  bu1 L=5 (1,1,4): 931650 + 45728*z3 + 29664*z4 + 743936*z5 + 220800*z6 - 177408*z3**2 + 874944*z7
  bu1 L=5 (0,6,0): 20876430 + 39882720*z3 - 17911488*z4 + 70121728*z5 - 22713600*z6 - 1078272*z3**2 + 68951232*z7
  bu1 L=5 (0,4,2): -3522661 + 226928*z3 + 524256*z4 - 1075072*z5 + 619200*z6 + 886656*z3**2 - 987840*z7
  bu1 L=5 (0,2,4): 629510/3 + 50688*z3 + 13392*z4 - 79104*z5 + 311200*z6 - 104384*z3**2 + 28224*z7
  bu1 L=5 (0,0,6): -1987/6 + 2456*z3 - 1536*z4 - 1504*z5 - 400*z6 - 544*z3**2
  bu1 L=6 (7,0,0): -9480291704 - 19063698560*z3 + 12938027136*z4 - 77115493120*z5 + 52057657600*z6 + 1946704384*z3**2 - 93884390912*z7 - 2207121408*z3*z4 + 231053755392/5*z8 - 4342824960*z3*z5 - 27230846976/5*z35 - 390676787200/9*z9 - 1976532992*z3**3
  bu1 L=6 (6,1,0): -28450135424 - 296603631616/5*z3 + 204694831104/5*z4 - 244607662080*z5 + 159500974080*z6 + 29420949504/5*z3**2 - 1397636985856/5*z7 - 34468872192/5*z3*z4 + 660988210176/5*z8 - 11896455168*z3*z5 - 77640450048/5*z35 - 1165419790336/9*z9 - 5859049472*z3**3
  bu1 L=6 (5,2,0): -159791870456/3 - 562707230592/5*z3 + 333712178304/5*z4 - 1861335367168/5*z5 + 229749904896*z6 - 9898758144/5*z3**2 - 436463959168*z7 - 45344360448/5*z3*z4 + 5012797885056/25*z8 - 23400861696*z3*z5 - 635837257728/25*z35 - 215758481408*z9 - 9874685952*z3**3
  bu1 L=6 (5,0,2): -32176474244/15 - 23809698624/5*z3 + 10159096512/5*z4 - 37782271232/5*z5 + 5149030656*z6 - 5415948288/5*z3**2 - 75830047168/5*z7 - 132553728*z3*z4 + 210536680896/25*z8 - 1562720256*z3*z5 - 31520130048/25*z35 - 27131745280/3*z9 - 435462144*z3**3
  bu1 L=6 (4,3,0): -77469205632 - 719406076928/5*z3 + 349341960192/5*z4 - 1777783246848/5*z5 + 203883591680*z6 - 98384494592/5*z3**2 - 2314350839808/5*z7 - 35840212992/5*z3*z4 + 5268318861312/25*z8 - 30980161536*z3*z5 - 752442310656/25*z35 - 765699162112/3*z9 - 11882987520*z3**3
  bu1 L=6 (4,1,2): -5631805904/5 - 31867894272/5*z3 + 3311720064*z4 - 8714283776*z5 + 7574862336*z6 - 4714047744/5*z3**2 - 95288624384/5*z7 - 1532454912/5*z3*z4 + 243948166848/25*z8 - 1934315520*z3*z5 - 32410727424/25*z35 - 67341440000/9*z9 - 369516544*z3**3
  bu1 L=6 (3,4,0): -1071991645792/15 - 611016302976/5*z3 + 49665330816*z4 - 1201469481472/5*z5 + 126239481344*z6 - 133179413504/5*z3**2 - 349309734784*z7 - 20444292096/5*z3*z4 + 4136007073536/25*z8 - 27172558848*z3*z5 - 661371015168/25*z35 - 222844002304*z9 - 10549002240*z3**3
  bu1 L=6 (3,2,2): 1376234064 - 17880093824/5*z3 + 13619359872/5*z4 - 19647026176/5*z5 + 5097306112*z6 + 581777408/5*z3**2 - 43566796672/5*z7 - 1749390336/5*z3*z4 + 113934166272/25*z8 - 1427380224*z3*z5 - 10731073536/25*z35 - 7889444864/9*z9 - 52756480*z3**3
  bu1 L=6 (3,0,4): -745238354/15 - 127656096*z3 + 307595808/5*z4 - 1307140096/5*z5 + 141621504*z6 - 119718144/5*z3**2 - 347893600*z7 - 21674496/5*z3*z4 + 6661406016/25*z8 - 63300096*z3*z5 - 995908608/25*z35 - 345874432*z9 - 16220160*z3**3
  bu1 L=6 (2,5,0): -562094797952/15 - 66139023360*z3 + 123461658624/5*z4 - 116767913984*z5 + 59007037440*z6 - 85017182208/5*z3**2 - 923074750464/5*z7 - 1752023040*z3*z4 + 2400173033472/25*z8 - 18216419328*z3*z5 - 408129601536/25*z35 - 134364348416*z9 - 6439698432*z3**3
  bu1 L=6 (2,3,2): 8348192904/5 - 5512841088/5*z3 + 5954859648/5*z4 - 3103770368/5*z5 + 1415914240*z6 + 1635831296/5*z3**2 - 268596224/5*z7 - 833659392/5*z3*z4 + 2783517696/5*z8 - 711401472*z3*z5 - 20348928/5*z35 + 8240674816/9*z9 + 33505280*z3**3
  bu1 L=6 (2,1,4): -1854858916/15 - 166217664/5*z3 + 142810944/5*z4 - 177511296*z5 + 41303168*z6 - 91572992/5*z3**2 - 657553792/5*z7 - 60996864/5*z3*z4 + 3647856384/25*z8 - 2359296*z3*z5 - 696840192/25*z35 - 2489709568/9*z9 - 13033472*z3**3
  bu1 L=6 (1,6,0): -49520143856/5 - 100719769216/5*z3 + 41577307776/5*z4 - 36659770368*z5 + 19815032832*z6 - 5155510272*z3**2 - 314391731712/5*z7 - 2042483712/5*z3*z4 + 911494014336/25*z8 - 7722412032*z3*z5 - 150437357568/25*z35 - 431058464768/9*z9 - 2298314752*z3**3
  bu1 L=6 (1,4,2): 14440233368/15 - 175100736*z3 + 1117932096/5*z4 + 1188438016/5*z5 - 88358016*z6 + 33883392*z3**2 + 1278447488*z7 - 101113344/5*z3*z4 - 9435880512/25*z8 - 191437824*z3*z5 + 945478656/25*z35 + 3389772800/9*z9 + 11493376*z3**3
  bu1 L=6 (1,2,4): -45170396/3 + 72901728/5*z3 + 5445888*z4 - 174255616/5*z5 - 1790656*z6 - 104678528/5*z3**2 + 331161216/5*z7 - 47856384/5*z3*z4 + 115265952/5*z8 + 41734656*z3*z5 - 6206976/5*z35 - 395489792/9*z9 - 2387968*z3**3
  bu1 L=6 (1,0,6): 16134638/15 - 1451664/5*z3 + 1237056/5*z4 + 1529728/5*z5 + 977504*z6 - 3252416/5*z3**2 - 1131904*z7 + 465792/5*z3*z4 + 7367184/5*z8 + 228096*z3*z5 - 698112/5*z35 - 2993408/9*z9 - 22528*z3**3
  bu1 L=6 (0,7,0): -5150155264/5 - 12509461504/5*z3 + 6818838528/5*z4 - 26874621952/5*z5 + 3280906240*z6 - 2500182016/5*z3**2 - 50354531328/5*z7 - 275447808/5*z3*z4 + 160905894912/25*z8 - 1310392320*z3*z5 - 24404115456/25*z35 - 66335383552/9*z9 - 349896704*z3**3
  bu1 L=6 (0,5,2): 1113570984/5 - 244683648/5*z3 + 36344832/5*z4 + 755554432/5*z5 - 72335232*z6 - 138907392/5*z3**2 + 1302207168/5*z7 + 70179072/5*z3*z4 - 1419928128/25*z8 - 60460032*z3*z5 - 373441536/25*z35 + 266380288/9*z9 - 139264*z3**3
  bu1 L=6 (0,3,4): 326768656/15 + 6597888/5*z3 + 6237312/5*z4 - 20429696/5*z5 + 1188096*z6 - 23127552/5*z3**2 + 78922112/5*z7 - 19488768/5*z3*z4 + 257278464/25*z8 + 6248448*z3*z5 - 5087232/25*z35 + 43446272/9*z9 + 163840*z3**3
  bu1 L=6 (0,1,6): 13812002/15 - 432480*z3 - 315936/5*z4 + 3219104/5*z5 + 468032*z6 - 1789568/5*z3**2 - 4405824/5*z7 + 205056/5*z3*z4 + 14557536/25*z8 + 13824*z3*z5 - 96768/25*z35 - 544256/3*z9 - 12288*z3**3
  bu2 L=1 (1,1,0): 24
  bu2 L=1 (0,2,0): 32
  bu2 L=1 (0,0,2): -2
  bu2 L=2 (2,1,0): -968
  bu2 L=2 (1,2,0): -1408
  bu2 L=2 (1,0,2): 48
  bu2 L=2 (0,3,0): -504
  bu2 L=2 (0,1,2): 28
  bu2 L=3 (3,1,0): 3496 + 17664*z3
  bu2 L=3 (2,2,0): 32992 + 36864*z3
  bu2 L=3 (2,0,2): -2710 - 1152*z3
  bu2 L=3 (1,3,0): 53344 + 30720*z3
  bu2 L=3 (1,1,2): -400 - 768*z3
  bu2 L=3 (0,4,0): 16096 + 4608*z3
  bu2 L=3 (0,2,2): 1598 + 384*z3
  bu2 L=3 (0,0,4): 43
  bu2 L=4 (4,1,0): -2055672 - 684672*z3 + 955008*z4 - 1639680*z5
  bu2 L=4 (3,2,0): -13275904/3 - 3088384*z3 + 2254848*z4 - 4915200*z5
  bu2 L=4 (3,0,2): 161056/3 + 173824*z3 - 44160*z4 + 176640*z5
  bu2 L=4 (2,3,0): -13532624/3 - 4876032*z3 + 2162688*z4 - 6466560*z5
  bu2 L=4 (2,1,2): 10280/3 + 136320*z3 - 52224*z4 + 122880*z5
  bu2 L=4 (1,4,0): -3228416 - 2710528*z3 + 930816*z4 - 3368960*z5
  bu2 L=4 (1,2,2): 35936/3 - 7488*z3 - 15360*z4 - 53760*z5
  bu2 L=4 (1,0,4): 18040/3 - 800*z3 - 768*z4 - 2560*z5
  bu2 L=4 (0,5,0): -751648 - 409344*z3 + 119808*z4 - 718080*z5
  bu2 L=4 (0,3,2): -73648 - 8448*z3 + 3072*z4 - 2560*z5
  bu2 L=4 (0,1,4): 9206 - 2688*z3 - 768*z4 - 3200*z5
  bu2 L=5 (5,1,0): 23332256 + 66390976*z3 - 36965184*z4 + 304581120*z5 - 144796800*z6 - 8050944*z3**2 + 233186688*z7
  bu2 L=5 (4,2,0): 124819712 + 280733440*z3 - 179791104*z4 + 1036188672*z5 - 480960000*z6 - 33893376*z3**2 + 772208640*z7
  bu2 L=5 (4,0,2): -6753664 - 12027440*z3 + 8965008*z4 - 30863424*z5 + 13548000*z6 + 1444032*z3**2 - 21591360*z7
  bu2 L=5 (3,3,0): 1001015920/3 + 514719232*z3 - 310311168*z4 + 1533760512*z5 - 695577600*z6 - 33411072*z3**2 + 1204939008*z7
  bu2 L=5 (3,1,2): 7634120/3 - 12627456*z3 + 13186944*z4 - 39350784*z5 + 17280000*z6 + 4187136*z3**2 - 20377728*z7
  bu2 L=5 (2,4,0): 1114955264/3 + 477112320*z3 - 244927488*z4 + 1171237888*z5 - 503782400*z6 - 14931968*z3**2 + 1023515136*z7
  bu2 L=5 (2,2,2): 43737896/3 - 5603616*z3 + 7333056*z4 - 18750976*z5 + 5971200*z6 + 5581824*z3**2 - 6011712*z7
  bu2 L=5 (2,0,4): -771712/3 - 331280*z3 + 70080*z4 - 66048*z5 + 8000*z6 + 2432*z3**2 - 296352*z7
  bu2 L=5 (1,5,0): 199093932 + 207841600*z3 - 90355968*z4 + 458543104*z5 - 184236800*z6 - 5057024*z3**2 + 424545408*z7
  bu2 L=5 (1,3,2): 10938316 + 144576*z3 + 1224960*z4 - 2825216*z5 + 32000*z6 + 1118720*z3**2 + 2822400*z7
  bu2 L=5 (1,1,4): -311886 - 128384*z3 + 33408*z4 - 262400*z5 - 4800*z6 + 249984*z3**2 - 620928*z7
  bu2 L=5 (0,6,0): 35200656 + 32930048*z3 - 11413248*z4 + 81937408*z5 - 29721600*z6 - 1204224*z3**2 + 64576512*z7
  bu2 L=5 (0,4,2): 4834999 - 583280*z3 - 307536*z4 - 276800*z5 - 79200*z6 - 801984*z3**2 + 2257920*z7
  bu2 L=5 (0,2,4): -82211/3 - 71856*z3 + 15120*z4 - 59136*z5 - 16000*z6 + 139520*z3**2 - 282240*z7
  bu2 L=5 (0,0,6): 10717/6 - 2960*z3 + 132*z4 - 800*z5 + 400*z6 + 544*z3**2
  bu2 L=6 (6,1,0): -5905504152 - 36946732416/5*z3 + 17854433664/5*z4 - 20017169920*z5 + 25464033280*z6 + 5615135744/5*z3**2 - 315975086976/5*z7 - 4002895872/5*z3*z4 + 42555268224*z8 - 5119807488*z3*z5 - 5125994496*z35 - 86073485312/3*z9 - 1385250816*z3**3
  bu2 L=6 (5,2,0): -56579215744/3 - 152007432192/5*z3 + 88324276224/5*z4 - 434245357568/5*z5 + 99367120896*z6 + 15758094336/5*z3**2 - 235790882816*z7 - 18766430208/5*z3*z4 + 3926141162496/25*z8 - 18794151936*z3*z5 - 482517762048/25*z35 - 338677940224/3*z9 - 5424414720*z3**3
  bu2 L=6 (5,0,2): 633261760/3 + 4606154496/5*z3 - 3661931136/5*z4 + 14648013056/5*z5 - 2653224192*z6 + 1862400*z3**2 + 27701254912/5*z7 + 144193536*z3*z4 - 89079988032/25*z8 + 419033088*z3*z5 + 11656866816/25*z35 + 9238623232/3*z9 + 146153472*z3**3
  bu2 L=6 (4,3,0): -27279347992 - 317050921728/5*z3 + 178078833792/5*z4 - 857627842048/5*z5 + 170215668480*z6 - 5910984192/5*z3**2 - 2021675009408/5*z7 - 25865736192/5*z3*z4 + 6765342861312/25*z8 - 37851150336*z3*z5 - 869614534656/25*z35 - 1953498177536/9*z9 - 10417930240*z3**3
  bu2 L=6 (4,1,2): 1633208156/5 + 3609212928/5*z3 - 1317135168*z4 + 4093907456*z5 - 4678257024*z6 - 2066275584/5*z3**2 + 42361802816/5*z7 + 2282047488/5*z3*z4 - 129443046912/25*z8 + 116597760*z3*z5 + 15390867456/25*z35 + 30605496320/9*z9 + 160792576*z3**3
  bu2 L=6 (3,4,0): -497616670592/15 - 370431512576/5*z3 + 38587693056*z4 - 915580803072/5*z5 + 160306182144*z6 - 40672456704/5*z3**2 - 395373579264*z7 - 17259626496/5*z3*z4 + 6714845070336/25*z8 - 46715240448*z3*z5 - 905925869568/25*z35 - 2186389569536/9*z9 - 11604459520*z3**3
  bu2 L=6 (3,2,2): 1278080040 - 2616711424/5*z3 - 5656900608/5*z4 + 7797877504/5*z5 - 3223591168*z6 - 4014182912/5*z3**2 + 26202416128/5*z7 + 2945124864/5*z3*z4 - 77755051008/25*z8 - 188534784*z3*z5 + 7576879104/25*z35 + 12155549696/9*z9 + 56442880*z3**3
  bu2 L=6 (3,0,4): 185714236/3 + 223886208/5*z3 - 109426176/5*z4 + 44620928*z5 - 31496064*z6 + 34562304/5*z3**2 + 459445376/5*z7 + 15861504/5*z3*z4 - 1879990272/25*z8 + 33426432*z3*z5 + 293953536/25*z35 + 87307264*z9 + 4055040*z3**3
  bu2 L=6 (2,5,0): -420286299712/15 - 50097636480*z3 + 118247973504/5*z4 - 113954243584*z5 + 87837085440*z6 - 40292325888/5*z3**2 - 1138452186624/5*z7 - 1312785408*z3*z4 + 3888018997632/25*z8 - 30579775488*z3*z5 - 541185878016/25*z35 - 473762050048/3*z9 - 7440728064*z3**3
  bu2 L=6 (2,3,2): 3303507024/5 - 2742684288/5*z3 - 2727718272/5*z4 - 1532904448/5*z5 - 866241280*z6 - 3472822784/5*z3**2 + 5032376576/5*z7 + 1327991808/5*z3*z4 - 3875257728/5*z8 + 93247488*z3*z5 + 258729984/5*z35 + 429664256/9*z9 - 4014080*z3**3
  bu2 L=6 (2,1,4): 1577343682/15 - 11653728/5*z3 - 78110304/5*z4 + 79878912/5*z5 - 41179328*z6 - 90027136/5*z3**2 + 122080256*z7 + 93179136/5*z3*z4 - 2960792352/25*z8 + 61125120*z3*z5 + 590962176/25*z35 + 961277440/9*z9 + 4886528*z3**3
  bu2 L=6 (1,6,0): -58652210816/5 - 89193302016/5*z3 + 38159855616/5*z4 - 40285216768*z5 + 26995167232*z6 - 3428003840*z3**2 - 353671201792/5*z7 - 1744453632/5*z3*z4 + 1215430742016/25*z8 - 9711501312*z3*z5 - 171663556608/25*z35 - 493838163968/9*z9 - 2533163008*z3**3
  bu2 L=6 (1,4,2): -7858825112/15 + 44820864*z3 - 846130944/5*z4 - 350594944/5*z5 - 38422656*z6 - 267936000*z3**2 - 606715712*z7 + 146393856/5*z3*z4 + 3281197248/25*z8 + 205648896*z3*z5 - 466228224/25*z35 - 2626411520/9*z9 - 11935744*z3**3
  bu2 L=6 (1,2,4): 181078672/15 - 35414208/5*z3 - 23080512/5*z4 - 39195008/5*z5 - 14447360*z6 - 58883584/5*z3**2 + 206281344/5*z7 + 69359616/5*z3*z4 - 1896712704/25*z8 + 42992640*z3*z5 + 487268352/25*z35 + 393420800/9*z9 + 2424832*z3**3
  bu2 L=6 (1,0,6): -6072584/15 + 2246112/5*z3 - 203712/5*z4 - 665312*z5 + 79168*z6 + 613504*z3**2 - 4347328/5*z7 - 676608/5*z3*z4 - 2078496/25*z8 + 207360*z3*z5 + 1064448/25*z35 + 544256/9*z9 + 4096*z3**3
  bu2 L=6 (0,7,0): -8244461184/5 - 12473243904/5*z3 + 4859284608/5*z4 - 33330698752/5*z5 + 3858013440*z6 - 3251498496/5*z3**2 - 43091980288/5*z7 - 283419648/5*z3*z4 + 154508412672/25*z8 - 1110343680*z3*z5 - 21552500736/25*z35 - 23510749184/3*z9 - 353796096*z3**3
  bu2 L=6 (0,5,2): -1402470864/5 + 710437632/5*z3 - 17863104*z4 + 143500544/5*z5 - 17136384*z6 - 21697536*z3**2 - 1468336512/5*z7 - 44418048/5*z3*z4 - 27347904*z8 + 129690624*z3*z5 + 40338432*z35 - 1004328448/9*z9 - 2478080*z3**3
  bu2 L=6 (0,3,4): -297066928/15 - 2147520*z3 + 3847296/5*z4 + 40227968/5*z5 - 635136*z6 - 2488320*z3**2 + 25822336/5*z7 + 16703232/5*z3*z4 - 762334848/25*z8 + 22533120*z3*z5 + 280295424/25*z35 + 54519808/9*z9 + 573440*z3**3
  bu2 L=6 (0,1,6): -1489976/15 + 2413824/5*z3 + 371232/5*z4 - 2465408/5*z5 - 64832*z6 + 1344896/5*z3**2 - 2522016/5*z7 - 198144/5*z3*z4 + 1484352/25*z8 - 138240*z3*z5 - 1022976/25*z35 + 544256/3*z9 + 12288*z3**3
  bx L=1 (1,0,1): 24
  bx L=1 (0,1,1): -24
  bx L=2 (2,0,1): -968
  bx L=2 (1,1,1): -64
  bx L=2 (0,2,1): 232
  bx L=2 (0,0,3): 12
  bx L=3 (3,0,1): 3496 + 17664*z3
  bx L=3 (2,1,1): -42888 + 4608*z3
  bx L=3 (1,2,1): -23712 - 4608*z3
  bx L=3 (1,0,3): 2064
  bx L=3 (0,3,1): -5096 + 1536*z3
  bx L=3 (0,1,3): 2736
  bx L=4 (4,0,1): -2055672 - 684672*z3 + 955008*z4 - 1639680*z5
  bx L=4 (3,1,1): -2922112 + 1778688*z3 + 1018368*z4 + 30720*z5
  bx L=4 (2,2,1): -2032432 + 2458368*z3 + 258048*z4 + 1105920*z5
  bx L=4 (2,0,3): -66664 - 94848*z3 - 99840*z5
  bx L=4 (1,3,1): 244288 + 645888*z3 - 18432*z4 + 30720*z5
  bx L=4 (1,1,3): 98128 - 117504*z3 - 184320*z5
  bx L=4 (0,4,1): 119328 - 22272*z3 + 4608*z4 - 7680*z5
  bx L=4 (0,2,3): 177136 - 85248*z3 - 99840*z5
  bx L=4 (0,0,5): 398 - 768*z3
  bx L=5 (5,0,1): 23332256 + 66390976*z3 - 36965184*z4 + 304581120*z5 - 144796800*z6 - 8050944*z3**2 + 233186688*z7
  bx L=5 (4,1,1): -64282880 - 56034880*z3 + 71229120*z4 + 172012800*z5 - 101616000*z6 + 6539520*z3**2 + 167650560*z7
  bx L=5 (3,2,1): -38048240 - 164157440*z3 + 183394560*z4 - 185318400*z5 + 56832000*z6 + 43100160*z3**2 - 22014720*z7
  bx L=5 (3,0,3): 15197368 + 8597760*z3 - 2934144*z4 + 16530432*z5 - 6489600*z6 + 1708032*z3**2 + 16765056*z7
  bx L=5 (2,3,1): -13056160 - 117752960*z3 + 122845440*z4 - 169267200*z5 + 54528000*z6 + 36464640*z3**2 - 45722880*z7
  bx L=5 (2,1,3): 18157296 + 1920*z3 - 2746368*z4 + 19490304*z5 - 11251200*z6 + 3784704*z3**2 + 13208832*z7
  bx L=5 (1,4,1): -20360820 - 34621120*z3 + 29690880*z4 - 31065600*z5 + 4896000*z6 + 3617280*z3**2 + 1693440*z7
  bx L=5 (1,2,3): 6664004 - 2185920*z3 - 1544832*z4 + 3703296*z5 - 6508800*z6 + 6391296*z3**2 - 4741632*z7
  bx L=5 (1,0,5): -77872 + 146784*z3 - 22176*z4 - 53376*z5 - 4800*z6 - 6528*z3**2
  bx L=5 (0,5,1): -11239756 + 3922624*z3 + 1406784*z4 - 2392320*z5 - 1123200*z6 - 3315456*z3**2 + 8128512*z7
  bx L=5 (0,3,3): 2402732 - 2324160*z3 - 233856*z4 - 248832*z5 - 1190400*z6 + 2592768*z3**2 - 4064256*z7
  bx L=5 (0,1,5): 55822 - 29184*z3 + 18576*z4 - 61824*z5 + 4800*z6 + 6528*z3**2
  bx L=6 (6,0,1): -5905504152 - 36946732416/5*z3 + 17854433664/5*z4 - 20017169920*z5 + 25464033280*z6 + 5615135744/5*z3**2 - 315975086976/5*z7 - 4002895872/5*z3*z4 + 42555268224*z8 - 5119807488*z3*z5 - 5125994496*z35 - 86073485312/3*z9 - 1385250816*z3**3
  bx L=6 (5,1,1): -12949295488 - 23035106304/5*z3 - 14209795584/5*z4 - 4820198400*z5 + 25076843520*z6 + 16018830336/5*z3**2 - 403319276544/5*z7 + 1420664832/5*z3*z4 + 57276059904*z8 - 7061225472*z3*z5 - 6245019648*z35 - 26665496576*z9 - 1332117504*z3**3
  bx L=6 (4,2,1): -12352333240 + 949174272*z3 - 14965262208*z4 + 30451891200*z5 - 11776569600*z6 + 122767872*z3**2 - 20142530688*z7 + 4361416704*z3*z4 + 21697818624*z8 - 7278520320*z3*z5 - 1915011072*z35 - 4097351680/3*z9 - 148439040*z3**3
  bx L=6 (4,0,3): -754848052/5 - 6726859392/5*z3 + 1649232576/5*z4 - 2726827776*z5 + 1386434688*z6 - 1888790784/5*z3**2 - 19887948096/5*z7 + 688932864/5*z3*z4 + 65790157824/25*z8 - 788290560*z3*z5 - 9741606912/25*z35 - 3454271488*z9 - 162201600*z3**3
  bx L=6 (3,3,1): -150742560 + 3396025344*z3 - 16040580096*z4 + 33126845440*z5 - 27765222400*z6 - 3331127296*z3**2 + 19871944704*z7 + 6022268928*z3*z4 - 3477602304*z8 - 6187376640*z3*z5 + 497221632*z35 + 7087841280*z9 + 238878720*z3**3
  bx L=6 (3,1,3): 10204549808/5 - 6796472832/5*z3 - 301250304/5*z4 - 4150542336*z5 + 1994946048*z6 - 2003825664/5*z3**2 - 24100770816/5*z7 + 1699282944/5*z3*z4 + 69146901504/25*z8 - 241551360*z3*z5 - 8776138752/25*z35 - 3420725248*z9 - 162201600*z3**3
  bx L=6 (2,4,1): 3865787200 + 5408529792*z3 - 8183622528*z4 + 15407232000*z5 - 14744467200*z6 - 2810915328*z3**2 + 12454547712*z7 + 3174534144*z3*z4 - 2719191168*z8 - 2497259520*z3*z5 + 269236224*z35 + 8136632320/3*z9 + 66600960*z3**3
  bx L=6 (2,2,3): 16720635088/5 - 6528250752/5*z3 - 1103842944/5*z4 - 3038923776*z5 + 977219328*z6 - 3034043904/5*z3**2 - 7127429376/5*z7 + 2715485184/5*z3*z4 + 1530140544/25*z8 + 1062512640*z3*z5 + 3886921728/25*z35 - 1589315584/3*z9 - 28262400*z3**3
  bx L=6 (2,0,5): -72038762/5 - 13000224*z3 + 36151776/5*z4 - 90181248/5*z5 + 6120000*z6 - 12521088*z3**2 - 162107904/5*z7 + 2780928/5*z3*z4 + 438460128/25*z8 + 12123648*z3*z5 - 47153664/25*z35 - 10340864*z9 - 700416*z3**3
  bx L=6 (1,5,1): 3108400672 + 8956855296/5*z3 - 8639645184/5*z4 + 2585341440*z5 - 2674414080*z6 - 2029630464/5*z3**2 + 121549056/5*z7 + 1799212032/5*z3*z4 + 746889984*z8 + 515248128*z3*z5 - 70668288*z35 - 1558294528/3*z9 - 29589504*z3**3
  bx L=6 (1,3,3): 7443417408/5 - 3023336832/5*z3 - 525573504/5*z4 - 1423735296*z5 + 251778048*z6 - 1183064064/5*z3**2 - 462114816/5*z7 + 1586847744/5*z3*z4 - 21568605696/25*z8 + 1015511040*z3*z5 + 6933454848/25*z35 + 1044217856/3*z9 + 19660800*z3**3
  bx L=6 (1,1,5): -347752976/5 + 27707328*z3 + 1798848/5*z4 - 60530304/5*z5 + 9465600*z6 - 720384*z3**2 - 288379392/5*z7 + 1234944/5*z3*z4 + 281660544/25*z8 + 15151104*z3*z5 + 13436928/25*z35 - 6531072*z9 - 442368*z3**3
  bx L=6 (0,6,1): 578982048 + 185347584/5*z3 + 310683264/5*z4 + 295016960*z5 - 30974720*z6 + 807878144/5*z3**2 - 5734776576/5*z7 - 735132672/5*z3*z4 + 187562880*z8 + 646182912*z3*z5 + 98482176*z35 - 1106854912/3*z9 - 9609216*z3**3
  bx L=6 (0,4,3): 2276918048/5 - 1119652992/5*z3 - 144402624/5*z4 - 419978496*z5 + 40754688*z6 - 108201984/5*z3**2 + 55183104/5*z7 + 301515264/5*z3*z4 - 10333426176/25*z8 + 382371840*z3*z5 + 3363545088/25*z35 + 94400512*z9 + 7372800*z3**3
  bx L=6 (0,2,5): -227291112/5 + 30222336*z3 + 5904576/5*z4 + 17261952/5*z5 + 2726400*z6 - 365568*z3**2 - 105002304/5*z7 + 3875328/5*z3*z4 + 126534528/25*z8 - 2045952*z3*z5 - 25380864/25*z35 + 3265536*z9 + 221184*z3**3
  bx L=6 (0,0,7): 490572/5 + 16224/5*z3 + 149184/5*z4 - 382848/5*z5 + 11904*z6 + 58368/5*z3**2 - 10752/5*z7 - 3207168/5*z8 + 497664*z3*z5 + 1327104/5*z35
  gam L=2 (2,0,0): 34
  gam L=2 (1,1,0): 32
  gam L=2 (0,2,0): 34
  gam L=2 (0,0,2): 3
  gam L=3 (3,0,0): -680
  gam L=3 (2,1,0): -960
  gam L=3 (1,2,0): -690
  gam L=3 (1,0,2): -27
  gam L=3 (0,3,0): -320
  gam L=3 (0,1,2): 27
  gam L=4 (4,0,0): -14790
  gam L=4 (3,1,0): -27840
  gam L=4 (2,2,0): 19260
  gam L=4 (2,0,2): 4410
  gam L=4 (1,3,0): 44160
  gam L=4 (1,1,2): 180
  gam L=4 (0,4,0): 9960
  gam L=4 (0,2,2): -2340
  gam L=4 (0,0,4): -225/2
  gam L=5 (5,0,0): -3380416 + 1962208*z3 - 297024*z4
  gam L=5 (4,1,0): -7953920 + 4616960*z3 - 698880*z4
  gam L=5 (3,2,0): -8017960 + 3256480*z3 - 1242240*z4
  gam L=5 (3,0,2): -60284 - 123408*z3 - 66240*z4
  gam L=5 (2,3,0): -5967040 + 939520*z3 - 1397760*z4
  gam L=5 (2,1,2): 405552 - 299376*z3 - 17280*z4
  gam L=5 (1,4,0): -3388880 + 321440*z3 - 837120*z4
  gam L=5 (1,2,2): 326748 - 165024*z3 + 17280*z4
  gam L=5 (1,0,4): -8211/2 + 1584*z3
  gam L=5 (0,5,0): -657184 + 59392*z3 - 139776*z4
  gam L=5 (0,3,2): 17134 - 9792*z3 - 5760*z4
  gam L=5 (0,1,4): -12807 + 5616*z3
  gam L=6 (6,0,0): -13889442 + 2320704*z3 + 163890336*z4 - 73265920*z5 + 54318400*z6 - 4345472*z3**2
  gam L=6 (5,1,0): -39217248 + 6552576*z3 + 462749184*z4 - 206868480*z5 + 153369600*z6 - 12269568*z3**2
  gam L=6 (4,2,0): 153985410 + 91405440*z3 + 566946720*z4 - 355732800*z5 + 261816000*z6 - 20945280*z3**2
  gam L=6 (4,0,2): 113403231/5 + 47428032/5*z3 + 12770352/5*z4 - 12733920*z5 + 9223200*z6 - 737856*z3**2
  gam L=6 (3,3,0): 451925760 + 162984960*z3 + 426347520*z4 - 416768000*z5 + 326912000*z6 - 26152960*z3**2
  gam L=6 (3,1,2): 62533476/5 + 88404672/5*z3 - 37300608/5*z4 - 8737920*z5 - 172800*z6 + 13824*z3**2
  gam L=6 (2,4,0): 411645960 + 149523840*z3 + 239317920*z4 - 311510400*z5 + 275856000*z6 - 22068480*z3**2
  gam L=6 (2,2,2): -78366564/5 + 97857792/5*z3 - 48312288/5*z4 - 213120*z5 - 6220800*z6 + 497664*z3**2
  gam L=6 (2,0,4): -3549969/10 + 2122416/5*z3 + 1112616/5*z4 - 223776*z5 + 280800*z6 - 22464*z3**2
  gam L=6 (1,5,0): 190118592 + 56941056*z3 + 90123264*z4 - 130145280*z5 + 118809600*z6 - 9504768*z3**2
  gam L=6 (1,3,2): -88925724/5 + 63226272/5*z3 - 15463008/5*z4 + 852480*z5 - 172800*z6 + 13824*z3**2
  gam L=6 (1,1,4): -3797406/5 + 2793168/5*z3 + 1014768/5*z4 - 85248*z5 + 518400*z6 - 41472*z3**2
  gam L=6 (0,6,0): 32611668 + 6940224*z3 + 13493856*z4 - 19985920*z5 + 21198400*z6 - 1695872*z3**2
  gam L=6 (0,4,2): -6890094/5 + 1614432/5*z3 - 621648/5*z4 - 213120*z5 + 43200*z6 - 3456*z3**2
  gam L=6 (0,2,4): -4520547/5 + 3591216/5*z3 + 146016/5*z4 + 42624*z5 + 280800*z6 - 22464*z3**2
  gam L=6 (0,0,6): 17307/10 + 5832/5*z3 - 1728/5*z4
  gam_m2 L=1 (1,0,0): 68
  gam_m2 L=1 (0,1,0): 32
  gam_m2 L=2 (2,0,0): -340
  gam_m2 L=2 (1,1,0): -320
  gam_m2 L=2 (0,2,0): -340
  gam_m2 L=2 (0,0,2): -30
  gam_m2 L=3 (3,0,0): 40188
  gam_m2 L=3 (2,1,0): 56736
  gam_m2 L=3 (1,2,0): 42264
  gam_m2 L=3 (1,0,2): 1764
  gam_m2 L=3 (0,3,0): 18912
  gam_m2 L=3 (0,1,2): -1314
  gam_m2 L=4 (4,0,0): -1544348 - 941120*z3 - 297024*z4
  gam_m2 L=4 (3,1,0): -2907008 - 1771520*z3 - 559104*z4
  gam_m2 L=4 (2,2,0): -4132488 - 1067520*z3 - 745344*z4
  gam_m2 L=4 (2,0,2): -235788 + 20736*z3 - 39744*z4
  gam_m2 L=4 (1,3,0): -3396608 - 158720*z3 - 559104*z4
  gam_m2 L=4 (1,1,2): 8376 + 1728*z3 - 6912*z4
  gam_m2 L=4 (0,4,0): -863648 - 77120*z3 - 167424*z4
  gam_m2 L=4 (0,2,2): 83112 - 22464*z3 + 3456*z4
  gam_m2 L=4 (0,0,4): 2475 - 1440*z3
  gam_m2 L=5 (5,0,0): 119938672 + 123360160*z3 - 16249824*z4 - 5004800*z5 + 54318400*z6 - 7909760*z3**2
  gam_m2 L=5 (4,1,0): 282208640 + 290259200*z3 - 38234880*z4 - 11776000*z5 + 127808000*z6 - 18611200*z3**2
  gam_m2 L=5 (3,2,0): 374966920 + 351212800*z3 + 5765760*z4 - 29369600*z5 + 174544000*z6 - 28870400*z3**2
  gam_m2 L=5 (3,0,2): 12393996 + 8843136*z3 + 4731840*z4 - 2072448*z5 + 6148800*z6 - 1286784*z3**2
  gam_m2 L=5 (2,3,0): 367982080 + 241139200*z3 + 57623040*z4 - 32768000*z5 + 163456000*z6 - 29849600*z3**2
  gam_m2 L=5 (2,1,2): -8176788 + 11781792*z3 + 2155680*z4 - 2422656*z5 - 86400*z6 - 200448*z3**2
  gam_m2 L=5 (1,4,0): 208164410 + 92684000*z3 + 46428480*z4 - 13734400*z5 + 91952000*z6 - 17401600*z3**2
  gam_m2 L=5 (1,2,2): -13344462 + 6175008*z3 - 17280*z4 - 313344*z5 - 2073600*z6 + 373248*z3**2
  gam_m2 L=5 (1,0,4): 51000 + 76608*z3 + 57024*z4 + 49536*z5 + 93600*z6 - 7488*z3**2
  gam_m2 L=5 (0,5,0): 38051728 + 18999040*z3 + 9805824*z4 - 512000*z5 + 19801600*z6 - 3261440*z3**2
  gam_m2 L=5 (0,3,2): -1473396 + 528864*z3 + 264960*z4 - 29952*z5 - 28800*z6 - 66816*z3**2
  gam_m2 L=5 (0,1,4): 465450 - 217008*z3 + 50976*z4 + 36864*z5 + 86400*z6 - 6912*z3**2
  gam_m2 L=6 (6,0,0): -4945542012 - 53947619392/5*z3 + 24960907968/5*z4 - 10105679104*z5 - 10469693440*z6 - 10666821632/5*z3**2 + 38674386368/5*z7 - 2400789504/5*z3*z4 - 42240073536/5*z8 + 3717199872*z3*z5 + 2948410368/5*z35
  gam_m2 L=6 (5,1,0): -13963883328 - 152322690048/5*z3 + 70477857792/5*z4 - 28533682176*z5 - 29561487360*z6 - 30118084608/5*z3**2 + 109198267392/5*z7 - 6778699776/5*z3*z4 - 119266089984/5*z8 + 10495623168*z3*z5 + 8324923392/5*z35
  gam_m2 L=6 (4,2,0): -28438496100 - 49700986176*z3 + 16267391424*z4 - 30300789120*z5 - 43969660800*z6 - 9001234176*z3**2 + 31568031744*z7 - 2611832832*z3*z4 - 41056538688*z8 + 18022625280*z3*z5 + 2865798144*z35
  gam_m2 L=6 (4,0,2): -6805892238/5 - 1570840032*z3 - 178859232/5*z4 + 1852007616/5*z5 - 1041696576*z6 - 1084954752/5*z3**2 + 3328782336/5*z7 - 576211968/5*z3*z4 - 7363226592/5*z8 + 643147776*z3*z5 + 513962496/5*z35
  gam_m2 L=6 (3,3,0): -38637108480 - 52263411712*z3 + 8718471168*z4 - 16385699840*z5 - 43708620800*z6 - 9428344832*z3**2 + 31165380608*z7 - 3333586944*z3*z4 - 48710301696*z8 + 21581660160*z3*z5 + 3400040448*z35
  gam_m2 L=6 (3,1,2): -4521455448/5 - 1889035392*z3 + 1246105728/5*z4 + 5622875136/5*z5 - 632100096*z6 - 45960192/5*z3**2 + 490352256/5*z7 - 477923328/5*z3*z4 - 4235058432/5*z8 + 297271296*z3*z5 + 295612416/5*z35
  gam_m2 L=6 (2,4,0): -30143716800 - 34845635136*z3 + 959488704*z4 - 5750384640*z5 - 29167612800*z6 - 6605189376*z3**2 + 21183077184*z7 - 2596902912*z3*z4 - 37334820672*z8 + 16855188480*z3*z5 + 2606017536*z35
  gam_m2 L=6 (2,2,2): 1478799672/5 - 1110969792*z3 + 1521091008/5*z4 + 4633168896/5*z5 + 51836544*z6 + 999122688/5*z3**2 - 2157816384/5*z7 - 151953408/5*z3*z4 + 417089088/5*z8 - 120351744*z3*z5 - 29113344/5*z35
  gam_m2 L=6 (2,0,4): -16057959/5 - 145115568/5*z3 - 18086544/5*z4 - 76074048/5*z5 - 23431392*z6 - 15599808/5*z3**2 + 80586864/5*z7 - 11943936/5*z3*z4 - 794073456/25*z8 + 14494464*z3*z5 + 55427328/25*z35
  gam_m2 L=6 (1,5,0): -12306949248 - 66190184448/5*z3 - 4353527808/5*z4 - 1941374976*z5 - 11452968960*z6 - 12555153408/5*z3**2 + 41077051392/5*z7 - 5797195776/5*z3*z4 - 80765558784/5*z8 + 7211040768*z3*z5 + 5637537792/5*z35
  gam_m2 L=6 (1,3,2): 1547596152/5 - 380350272*z3 + 497406528/5*z4 + 1687182336/5*z5 + 80008704*z6 + 423710208/5*z3**2 - 840985344/5*z7 + 5225472/5*z3*z4 + 577507968/5*z8 - 38651904*z3*z5 - 40310784/5*z35
  gam_m2 L=6 (1,1,4): -124746132/5 + 3066336/5*z3 - 18129312/5*z4 - 57371904/5*z5 - 17231616*z6 - 27005184/5*z3**2 + 97414272/5*z7 + 1769472/5*z3*z4 - 417089088/25*z8 + 13519872*z3*z5 + 29113344/25*z35
  gam_m2 L=6 (0,6,0): -1812019032 - 10237225792/5*z3 - 692893632/5*z4 - 751266304*z5 - 1905639040*z6 - 1904306432/5*z3**2 + 6645301568/5*z7 - 928187904/5*z3*z4 - 14220242496/5*z8 + 1228879872*z3*z5 + 992590848/5*z35
  gam_m2 L=6 (0,4,2): 134404212/5 - 27283872*z3 + 56926368/5*z4 + 206274816/5*z5 + 10641024*z6 - 49738752/5*z3**2 + 31981536/5*z7 - 53319168/5*z3*z4 - 10694592/5*z8 + 4478976*z3*z5 + 746496/5*z35
  gam_m2 L=6 (0,2,4): 29290116/5 - 19489968/5*z3 + 9334656/5*z4 - 26538048/5*z5 - 1406592*z6 - 12244608/5*z3**2 + 29416464/5*z7 + 6200064/5*z3*z4 + 74862144/25*z8 + 3608064*z3*z5 - 5225472/25*z35
  gam_m2 L=6 (0,0,6): 583578/5 - 171288/5*z3 + 278208/5*z4 - 82944*z5 + 52992*z6 - 234432/5*z3**2 - 27144/5*z7 + 27648/5*z3*z4
```

---

## References

*Directly opened published works, datasets, and preprints ([1]–[19]):*

[1] R. D. Pisarski and F. Rennecke, *Conjectures about the Chiral Phase Transition in QCD from Anomalous Multi-Instanton Interactions*, Phys. Rev. Lett. **132**, 251903 (2024), doi:10.1103/PhysRevLett.132.251903, arXiv:2401.06130v2 (arXiv title: *The chiral phase transition and the axial anomaly*).

[2] G. Fejős and T. Hatsuda, *Order of the $SU(N_f) \times SU(N_f)$ chiral transition via the functional renormalization group*, Phys. Rev. D **110**, 016021 (2024), doi:10.1103/PhysRevD.110.016021, arXiv:2404.00554v3.

[3] A. Butti, A. Pelissetto, and E. Vicari, *On the nature of the finite-temperature transition in QCD*, JHEP **08** (2003) 029, doi:10.1088/1126-6708/2003/08/029, arXiv:hep-ph/0307036v2.

[4] P. Calabrese and P. Parruccini, *Five-loop epsilon expansion for $U(n) \times U(m)$ models: finite-temperature phase transition in light QCD*, JHEP **05** (2004) 018, doi:10.1088/1126-6708/2004/05/018, arXiv:hep-ph/0403140v1.

[5] A. Pelissetto and E. Vicari, *Relevance of the axial anomaly at the finite-temperature chiral transition in QCD*, Phys. Rev. D **88**, 105018 (2013), doi:10.1103/PhysRevD.88.105018, arXiv:1309.5446v4.

[6] M. V. Kompaniets and E. Panzer, *Minimally subtracted six-loop renormalization of $O(n)$-symmetric $\phi^4$ theory and critical exponents*, Phys. Rev. D **96**, 036016 (2017), doi:10.1103/PhysRevD.96.036016, arXiv:1705.06483v2.

[7] E. Panzer and M. V. Kompaniets, *6loop phi^4 theory* (dataset, copyright 2017, ODC-By 1.0, `https://opendatacommons.org/licenses/by/1-0/`), University of Oxford (2017), doi:10.5287/bodleian:pvx4nMyQr.

[8] A. Bednyakov and A. Pikelner, *Six-loop beta functions in general scalar theory*, JHEP **04** (2021) 233, doi:10.1007/JHEP04(2021)233, arXiv:2102.12832v2.

[9] L. Ts. Adzhemyan, E. V. Ivanova, M. V. Kompaniets, A. Kudlis, and A. I. Sokolov, *Six-loop $\varepsilon$ expansion of three-dimensional $U(n) \times U(m)$ models*, Nucl. Phys. B **975**, 115680 (2022), doi:10.1016/j.nuclphysb.2022.115680, arXiv:2104.12195v1.

[10] T. Steudtner, *General scalar renormalisation group equations at three-loop order*, JHEP **12** (2020) 012, doi:10.1007/JHEP12(2020)012, arXiv:2007.06591v4.

[11] W. H. Pannell and A. Stergiou, *Gradient properties of perturbative multiscalar RG flows to six loops*, Phys. Lett. B **853**, 138701 (2024), doi:10.1016/j.physletb.2024.138701, arXiv:2402.17817v2.

[12] S. Rychkov and A. Stergiou, *General properties of multiscalar RG Flows in $d=4-\varepsilon$*, SciPost Phys. **6**, 008 (2019), doi:10.21468/SciPostPhys.6.1.008, arXiv:1810.10541v4.

[13] S. R. Kousvos and A. Stergiou, *CFTs with $U(m) \times U(n)$ global symmetry in 3D and the chiral phase transition of QCD*, SciPost Phys. **15**, 075 (2023), doi:10.21468/SciPostPhys.15.2.075, arXiv:2209.02837v3.

[14] J. Henriksson, *The critical $O(N)$ CFT: Methods and conformal data*, Phys. Rept. **1002**, 1–72 (2023), doi:10.1016/j.physrep.2022.12.002, arXiv:2201.09520v4 (companion repository `https://github.com/johhen1/ON-model`, commit `57cc41dd59525b9f75e5f9587316c56043d777bb`).

[15] A. Bednyakov and A. Pikelner, *Six-loop anomalous dimension of the $\phi^Q$ operator in the $O(N)$ symmetric model*, Phys. Rev. D **106**, 076015 (2022), doi:10.1103/PhysRevD.106.076015, arXiv:2208.04612v1.

[16] J. Henriksson, F. Herzog, S. R. Kousvos, and J. Roosmale Nepveu, *Multiloop spectra in general scalar EFTs and CFTs*, Phys. Lett. B **874**, 140235 (2026), doi:10.1016/j.physletb.2026.140235, arXiv:2507.12518v2.

[17] J. Henriksson, S. R. Kousvos, and J. Roosmale Nepveu, *EFT meets CFT: multiloop renormalization of higher-dimensional operators in general $\phi^4$ theories*, JHEP **05** (2026) 005, doi:10.1007/JHEP05(2026)005, arXiv:2511.16740v2 (companion repository `https://github.com/jasperrn/EFT-RGE`, commit `3d00a38897eaab2ea7fada548d5eb6993d86edf3`).

[18] R. D. Pisarski, *Fractional anomalous determinants and the chiral phase transition*, arXiv:2610.00472v1 (2026) [unrefereed preprint; not used as a premise].

[19] P. Ribeca, *Ten-loop fixed-dimension renormalization-group functions of three-dimensional $\phi^4$ theories with $O(N)$, cubic, $O(n) \times O(m)$ and $U(n) \times U(m)$ symmetry from distributed GPU-accelerated parametric integration*, arXiv:2610.39307v2 (2026) [unrefereed preprint; not used as a premise].

*Classic published works cited via bibliography (full PDFs not opened; metadata and zero updates/errata verified via Crossref; [20]–[27]):*

[20] R. D. Pisarski and F. Wilczek, *Remarks on the chiral phase transition in chromodynamics*, Phys. Rev. D **29**, 338–341 (1984), doi:10.1103/PhysRevD.29.338.

[21] A. J. Paterson, *Coleman-Weinberg symmetry breaking in the chiral $SU(n) \times SU(n)$ linear $\sigma$ model*, Nucl. Phys. B **190**, 188–204 (1981), doi:10.1016/0550-3213(81)90489-2.

[22] S. Coleman and E. Weinberg, *Radiative Corrections as the Origin of Spontaneous Symmetry Breaking*, Phys. Rev. D **7**, 1888–1910 (1973), doi:10.1103/PhysRevD.7.1888.

[23] E. Gildener and S. Weinberg, *Symmetry breaking and scalar bosons*, Phys. Rev. D **13**, 3333–3341 (1976), doi:10.1103/PhysRevD.13.3333.

[24] L. Michel, *Renormalization-group fixed points of general $n$-vector models*, Phys. Rev. B **29**, 2777–2783 (1984), doi:10.1103/PhysRevB.29.2777.

[25] C. Wetterich, *Exact evolution equation for the effective potential*, Phys. Lett. B **301**, 90–94 (1993), doi:10.1016/0370-2693(93)90726-X.

[26] D. F. Litim, *Optimized renormalization group flows*, Phys. Rev. D **64**, 105007 (2001), doi:10.1103/PhysRevD.64.105007.

[27] F. J. Wegner and A. Houghton, *Renormalization Group Equation for Critical Phenomena*, Phys. Rev. A **8**, 401–412 (1973), doi:10.1103/PhysRevA.8.401.
