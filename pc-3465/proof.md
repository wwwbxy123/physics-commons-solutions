# Unconditional Removal of Horizon Analyticity, Global Linearized Gutowski--Reall Rigidity, and Non-Separable Toric Uniqueness Theorems in Five-Dimensional Minimal Gauged Supergravity

**Problem:** PC-3465 (`PC-003465`) — *Uniqueness of toric supersymmetric black holes in five-dimensional minimal gauged supergravity*
**Claim:** `partial result`

---

## 1. Summary of Main Results and Scope

In five-dimensional minimal gauged supergravity with cosmological constant $\Lambda = -6/\ell^2$ ($\ell > 0$), timelike supersymmetric solutions are determined by a four-dimensional Kähler base $(B, h, J)$ together with a scalar function $f > 0$ and a one-form $\omega$ satisfying the Gauntlett--Gutowski system [GG03]. On the Kähler base, $f = -24/(\ell^2 R)$ (requiring $R < 0$) and the integrability condition for the Maxwell/Chern--Simons equation reduces to a single eighth-order nonlinear scalar partial differential equation for the Kähler metric $h$:
$$E[h] := \Delta_h\!\left(\frac{1}{2}\Delta_h R + \frac{2}{3} R_{ab} R^{ab} - \frac{1}{3} R^2\right) + \nabla^a\!\bigl(R_{ab}\nabla^b R\bigr) = 0. \tag{1.1}$$
For spacetimes admitting a $U(1)^2$ rotational isometry commuting with the supersymmetric Killing field $V$ (toric symmetry), Kunduri, Lucietti, and Reall [KLR07, KL13] classified all smooth compact supersymmetric near-horizon geometries as a two-parameter family (`NH-CCLP`) parameterized by $(A^2, B^2)$ in the admissible domain
$$\mathcal{D} := \Bigl\{(A^2, B^2) \in (0, 1)^2 : \kappa^2(A^2, B^2) > 0\Bigr\}, \tag{1.2}$$
where $\kappa^2(A^2, B^2) := -9 A^4 B^4 + 6 A^2 B^2(A^2 + B^2 + 1)^2 - (A^2 + B^2 + 1)^3(A^2 + B^2 - \frac{1}{3})$ [LNO22, eqs. (52)--(53)], with enhanced $SU(2) \times U(1)$ near-horizon symmetry on the diagonal $A^2 = B^2 \in (0, 1)$ (`NH-GR`, where $\kappa^2(A^2, A^2) = \frac{1}{3}(1 - A^2)^3(1 + 3 A^2) > 0$). All known regular toric asymptotically $\mathrm{AdS}_5$ black holes in this theory belong to the two-parameter Chong--Cvetič--Lü--Pope (`CCLP`) family [CCLP05] (reducing to Gutowski--Reall (`GR`) [GR04] when $A^2 = B^2$).

Published uniqueness theorems establish local uniqueness to `CCLP` or `NH-CCLP` under either (i) spatial $SU(2)$ symmetry [LO21, Theorem 1], (ii) a toric Kähler base of Calabi type [LNO22, Theorem 1], or (iii) any separable toric Kähler base [LNO24, Theorem 2 & Proposition 4], **all requiring an analytic horizon whenever $A^2 = B^2$** (explicitly left open in [LO21, p. 25]). An unrefereed preprint [Ovc26, Theorem 1] (13 Dec 2026; explicitly flagged as unrefereed and **not** relied upon here as an unconditional premise) reduces uniqueness to the Calabi-type theorem under the existence of a non-trivial $C^2$ conformal Killing--Yano (CKY) 2-form on the exterior base, again requiring an analytic horizon in the enhanced-symmetry case $A^2 = B^2$.

This paper establishes five unconditional theorems that strictly extend past both the analytic-horizon restriction and the separability / CKY classes, without assuming any unrefereed result:

1. **Proposition 1 (Exact Cubic Symplectic Representation & Divergence Structure).** In toric symplectic coordinates $(x^1, x^2, \varphi_1, \varphi_2)$, the inverse Hessian $M = (\nabla^2 g)^{-1}$ satisfies an exact $H$-free cubic 6th-order PDE $E[M] = 0$ (8th-order in $g$) that vanishes identically on the full two-parameter `CCLP` family with vanishing radial divergence flux. Although $E[h] = 0$ is not generically variational on arbitrary toric Kähler metrics, its linearization $\delta E$ is formally self-adjoint in $L^2(B, \mathrm{vol}_h)$ on the full Gutowski--Reall family.
2. **Theorem 1 (Unconditional Removal of Horizon Analyticity for $SU(2)$ and $A^2 = B^2$ Uniqueness).** By rewriting the twice-integrated fourth-order enhanced-symmetry ODE of [LO21, LNO22] in logarithmic radial coordinate $t = \ln\rho$, it becomes an autonomous real-analytic ODE whose linearization at the horizon has hyperbolic eigenvalues $\{-\alpha_+, -1, +1, +\alpha_+\}$ with $\alpha_+ = \sqrt{(4+8A^2)/3} \in (2/\sqrt{3}, 2)$ for all $A^2 \in (0, 1)$. An elementary exponential-weight energy monotonicity argument eliminates all smooth ($C^4$ in $\rho$, hence every smooth $C^\infty$ horizon) deviations from Gutowski--Reall without analyticity, unconditionally closing the analyticity gap in [LO21, Theorem 1], [LNO22, Theorem 1], and the minimal-supergravity case of [LNO24, Theorem 2 & Proposition 4]. The exact threshold $\alpha_+ < 2$ also explains the $C^1$-not-$C^2$ squashed-$S^3$ horizon branch of [CLM16, LO21] at $A^2 = 11/32$ ($\alpha_+ = 3/2$).
3. **Theorem 2 (All-Orders Non-Separable Uniqueness for $A^2 \ne B^2$ Abreu-Smooth Horizons).** We clarify a regularity distinction in [LNO22, Lemma 5 & Theorem 2] between **Class I** (where the horizon remainder $\tilde{g}(x_1, x_2) = g - g_{\mathrm{NH}}$ is smooth/analytic at the horizon corner $(x_1, x_2) = (0, 0)$, as literally stated in [LNO22, eq. (67)]) and **Class II** (general Gaussian-null-coordinate smooth horizons, where $\tilde{g}$ is smooth only in blown-up polar coordinates $(\rho, \eta)$). For every $(A^2, B^2) \in \mathcal{D}$ with $A^2 \ne B^2$, with **no separability and no CKY assumption**, every Class I Taylor jet of $\tilde{g}$ at $(0, 0)$ is uniquely forced to `CCLP`; hence every Class I real-analytic toric solution with $A^2 \ne B^2$ is locally isometric to `CCLP` or `NH-CCLP`, unconditionally ruling out real-analytic non-`CCLP` black lenses and multi-black holes with an $A^2 \ne B^2$ component inside the ansatz of [LNO22, Theorem 2].
4. **Theorem 3 (Exact Non-Separable Transverse-Jet Spectrum at $A^2 = B^2$ in Class II, Sharp Resonance Bounds, and Unobstructed Formal Deformation at $A^2 = 1/6$).** For general Class II GNC-smooth horizons with $A^2 = B^2 \in (0, 1)$ (no polynomial, separability, CKY, or exterior $SU(2)$ assumption), the transverse-jet operator acts diagonally on Legendre harmonics $\rho^{\alpha+1} P_\ell(\eta)$ ($L = \ell(\ell+1)$) with an explicit closed-form eigenvalue $P(\alpha, L; A^2)$. We prove $P(\alpha, L; A^2) > 0$ whenever $A^2 L \ge 4\alpha^2 + 4$, deduce that the full resonance set $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}} \subset (0, 1)$ is countable (Lebesgue measure zero), and prove all-orders jet rigidity (hence local GNC-analytic uniqueness) for every $A^2 \in (0, 1) \setminus \mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$. We also prove the sharp first-order ($k=2$) resonance ceiling $A^2_{\max}(k=2) = (16+\sqrt{106})/75 \approx 0.3506084$, and prove via a number-theoretic perfect-square sandwich that at the first rational resonance $A^2 = 1/6$ ($k=2, \ell=2$), $P(k-1, L; 1/6) \ne 0$ for every integer $k \ge 3$ and $L \ge 1$; thus the $k=2, \ell=2$ resonant mode extends uniquely and without obstruction to all orders $k \ge 3$ as a formal non-Calabi-type (non-separable) Class II series, while its unique $k=3$ component $\frac{39}{119} c_2^2 P_4(\eta)$ breaks $(x_1, x_2)$-smoothness (proving Class I is strictly stronger than Class II).
5. **Theorem 4 (Global Linearized Non-Separable Rigidity of Full Gutowski--Reall for All $A^2 \in (0, 1)$ and All $\ell \ge 0$).** Around the full Gutowski--Reall black hole ($s > 0$, rescaled to $s = 1$), the eighth-order linearized PDE decouples on Legendre modes $\delta g = \rho\psi_\ell(\rho) P_\ell(\eta)$ into formally self-adjoint operators $\mathcal{A}_\ell = \sum_{m=0}^4 \rho^m C_m(\theta)$ on $L^2(\mathbb{R}, dt)$. We construct an explicit exact rational **7-square operator factorization** of $\mathcal{A}_\ell$ whose six remainder weights are certified strictly positive on all $\epsilon = 1 - A^2 \in (0, 1)$ and $T = A^2\ell(\ell+1) \ge 0$ by 15 strictly positive rational Bernstein vectors, and prove via the exact Lagrange concomitant that all boundary terms vanish at both $\rho \to 0^+$ (for any smooth GNC horizon perturbation) and $\rho \to \infty$ (for all asymptotically $\mathrm{AdS}_5$ perturbations decaying as $\delta g = c(\eta)\rho^{-1} + O(\rho^{-1-\delta})$, strictly covering all normalizable perturbations $\delta g = O(\rho^{-2})$). This yields the uniform coercive bound
   $$\langle \psi_\ell, \mathcal{A}_\ell \psi_\ell\rangle_{L^2(\mathbb{R}, dt)} \ge \frac{71}{4320}(1 - A^2)\int_0^\infty |\psi_\ell(\rho)|^2\,d\rho + \frac{11}{18}(1 - A^2)\int_{-\infty}^\infty |\theta\psi_\ell|^2\,dt,$$
   proving $\delta g \equiv 0$ for **every** $A^2 \in (0, 1)$ and **every** $\ell \ge 0$ — including at $A^2 = 1/6, \ell = 2$ and every other horizon resonance in $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$.
6. **Theorem 5 (Non-CKY Curvature-Class Impossibility and Unconditional Uniqueness).** (a) No constant-scalar-curvature (`cscK`) or extremal toric Kähler surface can serve as the Kähler base of a regular supersymmetric black hole in 5D minimal gauged supergravity. (b) Any GNC-analytic toric solution whose scalar curvature $R$ (equivalently Killing norm $f$) depends only on a single affine moment coordinate $c_1 x_1 + c_2 x_2$ near the horizon must satisfy $A^2 = B^2$ and is locally isometric to Gutowski--Reall or `NH-GR` **for every $A^2 \in (0, 1)$ with zero resonance exclusions**, proved via the exact resultant $\operatorname{Res}_L(q_0, 6P) = 64 A^{16}\alpha^4(A^2-1)^2(\alpha+1)^2 \mathcal{W}(\alpha, A^2)$ with $\mathcal{W}(1+x, A^2) \ge 63 > 0$.

**What remains open.** Full unrestricted nonlinear global uniqueness for non-separable, non-CKY, Class II GNC-smooth (non-analytic or non-perturbative) toric exteriors — and ruling out large-amplitude multi-black-hole or black-lens exteriors outside Class I real-analyticity and outside the linearized neighborhood of Gutowski--Reall — remains open. Accordingly, this work is submitted as a `partial result`.

---

## 2. Exact Cubic Symplectic Representation of the Gutowski--Reall PDE

Let $(B, h, J)$ be a four-dimensional toric Kähler base written in Abreu symplectic coordinates $(x^1, x^2, \varphi_1, \varphi_2)$ [Abr00, LNO22], where $\partial_{\varphi_1}, \partial_{\varphi_2}$ are the commuting $2\pi$-periodic holomorphic Killing fields, $g(x^1, x^2)$ is the strictly convex symplectic potential, $H_{ij} = \partial_i\partial_j g$ is its Hessian, and $M = H^{-1}$ is its inverse:
$$h = H_{ij}\,dx^i dx^j + M^{ij}\,d\varphi_i d\varphi_j, \qquad \det h = \det(H)\det(M) = 1. \tag{2.1}$$

**Proposition 1 (Cubic $H$-Free Symplectic PDE and CCLP Flux).**
*Define the vector $P_j := -\frac{1}{2}\partial_k M^{kj}$ and the matrix $Q_{ij} := \partial_i P_j = -\frac{1}{2}\partial_i\partial_k M^{kj}$ (summation over $i,j,k \in \{1,2\}$). Then:*
1. *The Ricci tensor, scalar curvature, and squared Ricci norm of $(B, h)$ are given identically by*
   $$R_{x^i x^j} = (QH)_{ij}, \qquad R_{\varphi_i\varphi_j} = (MQ)_{ij}, \qquad R_{x^i\varphi_j} = 0, \qquad R^{x^i x^j} = (MQ)_{ij}, \tag{2.2}$$
   $$R = 2\operatorname{tr}(Q) = -\partial_i\partial_j M^{ij}, \qquad R_{ab}R^{ab} = 2\operatorname{tr}(Q^2). \tag{2.3}$$
2. *The Gutowski--Reall scalar PDE (1.1) takes the $H$-free divergence form*
   $$E[M] := \partial_i\Xi^i = 0, \qquad \Xi^i := M^{ij}\partial_j\lambda_1 + (MQ)^{ij}\partial_j R, \tag{2.4}$$
   $$\lambda_1 := \frac{1}{2}\partial_i\!\bigl(M^{ij}\partial_j R\bigr) + \frac{4}{3}\operatorname{tr}(Q^2) - \frac{1}{3} R^2, \tag{2.5}$$
   *which is a homogeneous cubic differential polynomial of order $6$ in $M$ (order $8$ in $g$).*
3. *In Calabi-adapted affine symplectic coordinates $(X, Y) := (\rho, \rho\eta)$, where*
   $$\begin{aligned}
   \rho &:= \frac{A^2 x^1 + B^2 x^2}{2}, & \eta &:= \frac{-A^2 x^1 + B^2 x^2}{A^2 x^1 + B^2 x^2}, \\
   \partial_X &= \partial_\rho - \frac{\eta}{\rho}\partial_\eta, & \partial_Y &= \frac{1}{\rho}\partial_\eta,
   \end{aligned} \tag{2.6}$$
   *the two-parameter `CCLP` Kähler base ($F(\rho) = \rho^2 + s\rho^3$, $G(\eta) = (1-\eta^2)\Delta_1(\eta)$, with $\Delta_1(\eta) = \frac{1+\eta}{2}A^2 + \frac{1-\eta}{2}B^2$ and $\Delta_2(\eta) = 1 - \frac{1+3\eta}{2}A^2 - \frac{1-3\eta}{2}B^2$) has polynomial inverse Hessian*
   $$M_{\mathrm{CCLP}} = \begin{pmatrix} F/\rho & \eta F/\rho \\ \eta F/\rho & \eta^2 F/\rho + \rho G(\eta) \end{pmatrix}, \tag{2.7}$$
   *satisfies $E[M_{\mathrm{CCLP}}] \equiv 0$ and $R_{\mathrm{CCLP}} = -6s - \frac{2\Delta_2(\eta)}{\rho}$ identically for all $(A^2, B^2, s)$, and has identically vanishing radial and axis divergence fluxes:*
   $$\Phi_{\mathrm{CCLP}}(\rho) := \int_{-1}^{1} \rho\,\Xi^X_{\mathrm{CCLP}}(\rho, \eta)\,d\eta = 0, \qquad \bigl(\Xi^Y_{\mathrm{CCLP}} - \eta\,\Xi^X_{\mathrm{CCLP}}\bigr)\Big|_{\eta=\pm 1} = 0. \tag{2.8}$$

*Proof.* By Abreu's formula for toric Kähler metrics [Abr00], the Ricci potential in $(x^i, \varphi_i)$ coordinates is $\rho_{\mathrm{Ric}} = -\frac{1}{2}\ln\det H = \frac{1}{2}\ln\det M$, and the Ricci form is $P_{\mathrm{Ric}} = d(P_j d\varphi_j)$ with $P_j = -\frac{1}{2}\partial_k M^{kj}$. Using the Kähler complex structure $J(\partial_{x^i}) = H_{ij}\partial_{\varphi_j}$ and $J(\partial_{\varphi_i}) = -M^{ij}\partial_{x^j}$, the symmetric Ricci tensor $R_{ab} = P_{\mathrm{Ric}}(a, Jb)$ gives $R_{x^i x^j} = (\partial_i P_k) H_{kj} = (QH)_{ij}$ and $R_{\varphi_i\varphi_j} = M^{ik}(\partial_k P_j) = (MQ)_{ij}$, with $R_{x^i\varphi_j} = 0$. Raising indices with $h^{-1} = \operatorname{diag}(M, H)$ yields $R^{x^i x^j} = M^{ik}(QH)_{kl} M^{lj} = (MQ)_{ij}$, $R = M^{ij}(QH)_{ij} + H_{ij}(MQ)_{ij} = 2\operatorname{tr}(Q)$, and $R_{ab}R^{ab} = \operatorname{tr}(M(QH)M(QH)) + \operatorname{tr}(H(MQ)H(MQ)) = 2\operatorname{tr}(Q^2)$. Because $\det h = 1$ and all functions are $\varphi_i$-independent, $\Delta_h u = \partial_i(M^{ij}\partial_j u)$ and $\nabla^a(R_{ab}\nabla^b R) = \partial_i(R^{x^i x^j}\partial_j R) = \partial_i((MQ)^{ij}\partial_j R)$, giving (2.4)--(2.5). Under the linear transformation $(x^1, x^2) \mapsto (X, Y)$ in (2.6), the Kähler volume form scales by a constant and the symplectic formulation is preserved; direct substitution of (2.7) into (2.4)--(2.5) and integration over $\eta \in [-1, 1]$ verifies $E[M_{\mathrm{CCLP}}] = 0$, $R_{\mathrm{CCLP}} = -6s - 2\Delta_2/\rho$, and (2.8) (all verified symbolically from first principles against the 4D Christoffel-symbol Ricci tensor in `verify.py`, Step 1). $\square$

*Remark 2.2 (Non-variationality vs. self-adjointness on CCLP).* Exploratory spectral tests on periodic non-solution toric metrics $M_0(X, Y)$ confirm that $E[h] = 0$ is **not** globally the Euler--Lagrange equation of an action functional ($\langle u, \delta E[v]\rangle \ne \langle v, \delta E[u]\rangle$ generically). Remarkably, however, $\delta E$ is formally self-adjoint in $L^2(B, \mathrm{vol}_h)$ on the full Gutowski--Reall family (proved symbolically in Theorem 4) and was also found to have exact zero adjoint defect on tested two-parameter `CCLP` backgrounds with $A^2 \ne B^2$.

---

## 3. Unconditional Removal of Horizon Analyticity for $SU(2)$ and $A^2 = B^2$ Uniqueness

**Theorem 1 (Smooth-Horizon Uniqueness for $SU(2)$ and Enhanced-Symmetry $A^2 = B^2$ Bases).**
*Let $(M, g, F)$ be a timelike supersymmetric solution of five-dimensional minimal gauged supergravity containing a **smooth** ($C^\infty$) horizon with compact cross-sections, satisfying either:*
- *(i) spatial $SU(2)$ isometry (as in [LO21, Theorem 1]), or*
- *(ii) toric symmetry with a Calabi-type or separable Kähler base (as in [LNO22, Theorem 1] and [LNO24, Theorem 2 & Proposition 4]) whose near-horizon geometry has enhanced $SU(2) \times U(1)$ symmetry ($A^2 = B^2 \in (0, 1)$).*

*Then the radial metric function $\mathcal{F}(\rho) := A^{-2}\rho^{-2} F(\rho)$ satisfies $\mathcal{F}(\rho) = A^{-2} + F_1\rho$ identically on the entire maximal open exterior interval $(0, \rho_{\max})$ on which $\mathcal{F} > 0$, without any analyticity assumption. In particular, if $f > 0$ is smooth throughout the exterior (which forces $F_1 \ge 0$), then $(M, g, F)$ is locally isometric to the Gutowski--Reall black hole ($F_1 > 0$) or its near-horizon geometry ($F_1 = 0$).*

*Proof.*
**Step 1 (Reduction to $C^4([0, \rho_0))$ regularity of $\mathcal{F}$ and the exact fourth-order ODE).**
In case (i), [LO21, Proposition 5] proves (using only a smooth horizon, no analyticity) that the solution enhances to $U(1) \times SU(2)$ symmetry, and [LO21, Corollary 1] proves that $V(r) > 0$ is a smooth function of $r^2$ at $r = 0$ with $V(0) = A^{-2} > 1$. Setting $\rho := \frac{A^2}{4} r^2$ and $\mathcal{F}(\rho) := V(r)$ yields $\mathcal{F} \in C^\infty([0, \rho_0))$ with $\mathcal{F}(0) = A^{-2} > 1$. In case (ii), [LNO24, Section 4, Lemmas 4--6] reduces any separable base with a smooth horizon to Calabi type, and [LNO22, Lemma 7] yields $G(\eta) = A^2(1-\eta^2)$ and $\rho = \frac{\ell\kappa}{4(1-A^2)}\lambda + O(\lambda^2)$ smooth in Gaussian null coordinate $\lambda \ge 0$ with $\partial_\lambda \rho|_{\lambda=0} > 0$. Fixing $\hat{\eta} = 0$, the smooth inverse function theorem makes $\lambda(\rho)$ smooth at $\rho = 0$, and $M^{XX}(\rho) = \frac{A^4}{4}(G_{11} + 2G_{12} + G_{22}) = A^2\rho\mathcal{F}(\rho)$ is smooth in $\rho$ and vanishes at $\rho = 0$ (since $G_{ij} = O(\lambda)$); by Hadamard's lemma, $\mathcal{F} \in C^\infty([0, \rho_0))$ with $\mathcal{F}(0) = A^{-2} > 1$. (In fact, $\mathcal{F} \in C^4([0, \rho_0))$ suffices for everything below.)

Substituting $M_{\mathrm{SU(2)}}$ with $F(\rho) = A^2\rho^2\mathcal{F}(\rho)$ and $G(\eta) = A^2(1-\eta^2)$ into (2.4) yields identically (`verify.py`, Step 2):
$$E[M_{\mathrm{SU(2)}}] = -\frac{A^6}{18\rho}\frac{d^2}{d\rho^2} B[\mathcal{F}], \tag{3.1}$$
where
$$\begin{aligned}
B[\mathcal{F}] &:= \mathcal{F}^2\!\left(12 + 4\mathcal{F} + 9\rho^2\bigl(\rho(\rho\mathcal{F})''\bigr)''\right) \\
&\quad - 4\rho^2(\mathcal{F}')^2(\rho\mathcal{F}' - 3) + 12\rho\mathcal{F}(\rho\mathcal{F}' - \mathcal{F} - 2)(\rho\mathcal{F}')'
\end{aligned} \tag{3.2}$$
is the bracket of [LNO22, eq. (116)--(117)]. Moreover, under $\rho = \frac{A^2}{4}r^2$ and $V(r) = \mathcal{F}(\rho)$, the fifth-order ODE [LO21, eq. (65)] equals $\frac{32\sqrt{\rho}}{3\mathcal{F}(\rho)}\frac{d}{d\rho}B[\mathcal{F}]$ identically (`verify.py`, Step 2).

Thus in either case $B[\mathcal{F}](\rho) = C_0 + C_1\rho$ on $(0, \rho_0)$ for constants $C_0, C_1$. For any $\mathcal{F} \in C^4([0, \rho_0))$ with $\mathcal{F}(0) = A^{-2}$, expanding $\mathcal{F}(\rho) = A^{-2} + F_1\rho + \frac{1}{2}F_2\rho^2 + \frac{1}{6}F_3\rho^3 + \frac{1}{24}F_4\rho^4 + o(\rho^4)$ into (3.2) yields (`verify.py`, Step 2):
$$B[\mathcal{F}](\rho) = 4 A^{-4}(3 + A^{-2}) + \frac{36(1 - A^2)}{A^4} F_2\,\rho^2 + o(\rho^2) \qquad (\rho \to 0^+). \tag{3.3}$$
Notice that the $O(\rho)$ term vanishes identically for arbitrary $F_1 = \mathcal{F}'(0)$ and every derivative $\mathcal{F}''', \mathcal{F}^{(4)}$ is multiplied by at least $\rho^3$. Hence $C_0 = 4A^{-4}(3 + A^{-2})$ and $C_1 = 0$ follow purely from $\mathcal{F} \in C^4([0, \rho_0))$ with no analyticity assumption, giving
$$B[\mathcal{F}](\rho) = 4 A^{-4}(3 + A^{-2}) \qquad \text{on } (0, \rho_{\max}). \tag{3.4}$$

**Step 2 (Autonomous logarithmic formulation and hyperbolic linearization).**
Change variables to $t := \ln\rho \in (-\infty, \ln\rho_{\max})$ and write dots for $\theta := \frac{d}{dt} = \rho\frac{d}{d\rho}$. Using the Stirling identities $\rho\mathcal{F}' = \dot{\mathcal{F}}$, $\rho^2\mathcal{F}'' = \ddot{\mathcal{F}} - \dot{\mathcal{F}}$, $\rho^3\mathcal{F}''' = \dddot{\mathcal{F}} - 3\ddot{\mathcal{F}} + 2\dot{\mathcal{F}}$, and $\rho^4\mathcal{F}^{(4)} = \mathcal{F}^{(4)} - 6\dddot{\mathcal{F}} + 11\ddot{\mathcal{F}} - 6\dot{\mathcal{F}}$, equation (3.4) becomes **strictly autonomous** (`verify.py`, Step 2):
$$9\mathcal{F}^2\mathcal{F}^{(4)} + \bigl(-21\mathcal{F}^2 + 12\mathcal{F}\dot{\mathcal{F}} - 24\mathcal{F}\bigr)\ddot{\mathcal{F}} - 4\dot{\mathcal{F}}^3 + 12\dot{\mathcal{F}}^2 + 4\mathcal{F}^3 + 12\mathcal{F}^2 = 4 A^{-4}(3 + A^{-2}). \tag{3.5}$$
Setting $e(t) := F_1 e^t$ and decomposing $\mathcal{F}(t) = A^{-2} + e(t) + u(t)$ (note $\mathcal{F}_{\mathrm{GR}}(t) = A^{-2} + e(t)$ solves (3.5) identically for every $F_1 \in \mathbb{R}$), solving (3.5) for $u^{(4)}$ on the open set $\{A^{-2} + e + u > 0\}$ yields
$$u^{(4)} = \frac{7 + 8 A^2}{3}\ddot{u} - \frac{4 + 8 A^2}{3} u + N(e, u, \dot{u}, \ddot{u}, \dddot{u}), \tag{3.6}$$
where $N(e, Y)$ is a rational function with denominator $9(1 + A^2 e + A^2 u)^2$ satisfying $N(e, 0) \equiv 0$ and $\nabla_Y N(0, 0) = 0$ identically (`verify.py`, Step 2). Consequently, there exist $\delta_0 > 0$ and $C_0 > 0$ such that
$$|N(e, Y)| \le C_0(|e| + \|Y\|)\|Y\| \qquad \text{whenever } |e| + \|Y\| \le \delta_0. \tag{3.7}$$

Let $Y := (u, \dot{u}, \ddot{u}, \dddot{u})^T \in \mathbb{R}^4$, so $\dot{Y} = M_{\mathrm{lin}} Y + (0, 0, 0, N(e, Y))^T$. The characteristic polynomial of $M_{\mathrm{lin}}$ is
$$\lambda^4 - \frac{7 + 8A^2}{3}\lambda^2 + \frac{4 + 8A^2}{3} = (\lambda^2 - 1)(\lambda^2 - \alpha_+^2), \qquad \alpha_+ := \sqrt{\frac{4 + 8A^2}{3}}. \tag{3.8}$$
Since $0 < A^2 < 1$, we have the strict bounds
$$\frac{2}{\sqrt{3}} < \alpha_+ < 2. \tag{3.9}$$
The four eigenvalues $\{-\alpha_+, -1, +1, +\alpha_+\}$ are real and distinct, and the Vandermonde eigenvector matrix $P_{jk} = \lambda_k^j$ ($0 \le j, k \le 3$) has determinant $\det P = 4\alpha_+(\alpha_+^2 - 1)^2 > 0$, diagonalizing $P^{-1} M_{\mathrm{lin}} P = D := \operatorname{diag}(-\alpha_+, -1, +1, +\alpha_+)$ (`verify.py`, Step 2). Setting $Z(t) := P^{-1} Y(t)$ gives
$$\dot{Z} = D Z + R(t, Z), \qquad \|R(t, Z)\| \le C_1\bigl(e^t + \|Z\|\bigr)\|Z\| \quad (t \le t_0), \tag{3.10}$$
for constants $t_0 \in \mathbb{R}$ and $C_1 > 0$.

**Step 3 (Exponential-weight energy monotonicity and global Picard--Lindelöf extension).**
Since $u \in C^4([0, \rho_0))$ satisfies $u(0) = u'(0) = 0$, Taylor's theorem at $\rho = 0$ gives $u(\rho) = O(\rho^2)$, $u'(\rho) = O(\rho)$, $u''(\rho) = O(1)$, and $u'''(\rho) = O(1)$. Hence $\theta^m u = O(\rho^2) = O(e^{2t})$ for each $m \in \{0, 1, 2, 3\}$, so $\|Y(t)\| = O(e^{2t})$ and $\|Z(t)\| = O(e^{2t})$ as $t \to -\infty$.

Fix $\gamma := \frac{\alpha_+ + 2}{2} \in (\alpha_+, 2)$ and $\mu := \gamma - \alpha_+ = \frac{2 - \alpha_+}{2} > 0$, and define $W(t) := e^{-\gamma t} Z(t)$. Then:
1. $\|W(t)\| = e^{-\gamma t}\|Z(t)\| = O(e^{(2-\gamma)t}) = O(e^{\mu t}) \to 0$ as $t \to -\infty$.
2. Every diagonal entry of $D - \gamma I$ is at most $\alpha_+ - \gamma = -\mu < 0$, so by (3.10),
   $$\begin{aligned}
   \frac{1}{2}\frac{d}{dt}\|W(t)\|^2 &= W^T(D - \gamma I) W + e^{-\gamma t} W^T R(t, Z(t)) \\
   &\le \Bigl(-\mu + C_1\bigl(e^t + \|Z(t)\|\bigr)\Bigr)\|W(t)\|^2.
   \end{aligned} \tag{3.11}$$
Choose $T \le t_0$ sufficiently negative so that $C_1(e^t + \|Z(t)\|) \le \mu/2$ for all $t \le T$. Then $\frac{d}{dt}\|W(t)\|^2 \le -\mu\|W(t)\|^2 \le 0$ for all $t \le T$, so $\|W(t)\|^2$ is non-increasing on $(-\infty, T]$. For any $t \le T$ and any $s < t$,
$$0 \le \|W(t)\|^2 \le \|W(s)\|^2 \xrightarrow{s \to -\infty} 0,$$
hence $W(t) \equiv 0$ on $(-\infty, T]$, i.e., $u(\rho) \equiv 0$ on $(0, e^T]$. On the entire maximal open interval $(0, \rho_{\max})$ where $\mathcal{F} > 0$, the leading coefficient $9\mathcal{F}^2 > 0$ of (3.5) never vanishes, so (3.5) is locally Lipschitz in $(\mathcal{F}, \dot{\mathcal{F}}, \ddot{\mathcal{F}}, \dddot{\mathcal{F}})$. By Picard--Lindelöf uniqueness, $\mathcal{F}(\rho) = A^{-2} + F_1\rho$ on all of $(0, \rho_{\max})$.

Finally, by [LNO22, Corollary 1] (and [LO21, eq. (119)]), $f = \frac{12\rho}{\ell^2(3 A^2 F_1 \rho + 1 - A^2)}$; if $F_1 < 0$, then $f$ blows up at $\rho = \frac{1 - A^2}{3 A^2 |F_1|} < \frac{1}{A^2 |F_1|} = \rho_{\max}$, contradicting exterior smoothness of $f$. Hence $F_1 \ge 0$, and [LNO22, Lemma 9] (or [LO21, Section 4.1]) determines $\omega$ and $F$ uniquely as `GR` ($F_1 > 0$) or `NH-GR` ($F_1 = 0$). $\square$

*Remark 3.2 (Sharpness of the regularity threshold and connection to Branch C).* Because $\alpha_+ \in (2/\sqrt{3}, 2)$ for every $A^2 \in (0, 1)$, the equilibrium $\mathcal{F} = A^{-2}$ always possesses a one-dimensional unstable manifold of $C^{1, \alpha_+ - 1}$ (not $C^2$) solutions $\mathcal{F}(\rho) = A^{-2} + F_1\rho + c\,\rho^{\alpha_+} + \dots$. At $A^2 = 11/32$ ($V_0 = 32/11$), $\alpha_+ = \sqrt{(4 + 11/4)/3} = 3/2$, reproducing the $C^1$-not-$C^2$ squashed-$S^3$ horizon Branch C ($V \sim V_0 + \frac{1}{2}V_2 r^2 + \frac{1}{6}V_3 r^3 \propto \rho^{3/2}$) of [CLM16, LO21]. Thus $C^2$-versus-$C^{1, \alpha_+ - 1}$ is the exact sharp regularity boundary.

*Remark 3.3 (Interaction with the unrefereed CKY preprint [Ovc26]).* As explicitly noted in [Ovc26, p. 2], the only step in the unrefereed CKY uniqueness argument of [Ovc26, Theorem 1] requiring horizon analyticity is the final application of the enhanced-symmetry $A^2 = B^2$ Calabi-type ODE [LNO22, Lemma 8]. Theorem 1 removes that analyticity requirement unconditionally; however, Theorem 1 itself relies exclusively on published results [LO21, LNO22, LNO24].

---

## 4. Class I vs. Class II Regularity and All-Orders Non-Separable Uniqueness for $A^2 \ne B^2$

In [LNO22, eqs. (62)--(67)], the symplectic potential near a compact toric horizon takes the form
$$g(x^1, x^2) = g_{\mathrm{NH}}(x^1, x^2) + \tilde{g}(x^1, x^2), \tag{4.1}$$
where $g_{\mathrm{NH}} = \frac{1}{2}x^1\ln x^1 + \frac{1}{2}x^2\ln x^2 - \frac{1}{2}(x^1+x^2)\ln(x^1+x^2) + \frac{1}{2}(A^2 x^1 + B^2 x^2)\ln(A^2 x^1 + B^2 x^2)$. In Gaussian null coordinates $(\lambda, \hat{\eta})$, one has $\rho = \frac{\ell\kappa}{4\Delta_2(\hat{\eta})}\lambda + O(\lambda^2)$ and $\eta = \hat{\eta} + O(\lambda)$. Because $\eta = \frac{B^2 x^2 - A^2 x^1}{A^2 x^1 + B^2 x^2}$ is homogeneous of degree zero in $(x^1, x^2)$ and not smooth at $(x^1, x^2) = (0, 0)$, we distinguish two regularity classes for the horizon remainder $\tilde{g}$ (normalized modulo affine functions of $(x^1, x^2)$ so $\tilde{g} = O(\rho^2)$):

- **Class I (Abreu-smooth at the horizon corner $(0, 0)$):** $\tilde{g}(x^1, x^2)$ is $C^\infty$ (or real-analytic) as a function of $(x^1, x^2)$ at $(0, 0)$, as literally stated in [LNO22, Theorem 2, eq. (67)] and used in the multi-black-hole and black-lens ansätze [LNO22, eqs. (80)--(81)]. Equivalently, in $(\rho, \eta)$ coordinates, $\tilde{g} \sim \sum_{k \ge 2} \rho^k f_k(\eta)$ where each $f_k(\eta)$ is a **polynomial of degree at most $k$**. Notice that `CCLP` itself lies in Class I and is real-analytic at $(0, 0)$, with
  $$\tilde{g}_{\mathrm{CCLP}}^{(s)}(x^1, x^2) = -\frac{1}{s}(1 + s\rho)\ln(1 + s\rho) + \rho = \sum_{k=2}^\infty \frac{(-1)^{k-1} s^{k-1}}{k(k-1)}\rho^k \qquad (|s\rho| < 1). \tag{4.2}$$
- **Class II (GNC-smooth in blown-up coordinates $(\rho, \eta)$):** $\tilde{g}(\rho, \eta) \sim \sum_{k \ge 2} \rho^k f_k(\eta)$ with general $f_k \in C^\infty([-1, 1])$ (allowing non-polynomial $\eta$-dependence at each order $\rho^k$, e.g., smooth rational/analytic functions of $\eta$).

**Theorem 2 (All-Orders Non-Separable Uniqueness for $A^2 \ne B^2$ in Class I).**
*Let $(A^2, B^2) \in \mathcal{D}$ with $A^2 \ne B^2$ (so $d := \frac{1}{2}(A^2 - B^2) \ne 0$), and let $\mathcal{L}_k^{(A^2, B^2)}$ denote the linearization of $E[M]$ around `NH-CCLP` acting on homogeneous perturbations $\rho^k f_k(\eta)$. Then:*
1. *For all integers $k \ge 2$ and $j \ge 0$, $\rho^{4-k}\mathcal{L}_k^{(A^2, B^2)}[\rho^k \eta^j]$ is a polynomial in $\eta$ whose exact degree and leading term are:*
   $$\rho^{4-k}\mathcal{L}_k^{(A^2, B^2)}[\rho^k \eta^j] = \begin{cases} \dfrac{d^4}{2}\!\left(\prod_{m=-1}^{6}(j+m)\right)\eta^{j+4} + O(\eta^{j+3}), & j \ge 2, \\[8pt] -360\,d^3 (k-1)^2\,\eta^4 + O(\eta^3), & j = 1, \\[6pt] 12\,d^2 k(k-2)(k-1)^2\,\eta^2 + O(\eta), & j = 0, \end{cases} \tag{4.3}$$
   *and $\mathcal{L}_2^{(A^2, B^2)}[\rho^2] \equiv 0$.*
2. *Consequently, for any toric solution of (1.1) with $A^2 \ne B^2$ whose formal $\rho$-jet $\tilde{g} \sim \sum_{k \ge 2} \rho^k f_k(\eta)$ has polynomial coefficients $f_k(\eta)$ of arbitrary finite degree $D_k$ (in particular, every Class I solution with smooth $\tilde{g}(x^1, x^2)$ at $(0, 0)$), **no separability and no CKY 2-form assumed**, there exists a unique $s \in \mathbb{R}$ such that $\tilde{g} - \tilde{g}_{\mathrm{CCLP}}^{(s)} = O(\rho^\infty)$ to all orders at $(0, 0)$.*
3. *If in addition $\tilde{g}(x^1, x^2)$ is real-analytic at $(0, 0)$, then $g \equiv g_{\mathrm{CCLP}}^{(s)}$ on a neighborhood of the horizon (and on a globally smooth timelike exterior, $s \ge 0$ by the positivity of $f = \frac{12\rho}{\ell^2(3s\rho + \Delta_2(\eta))}$), so the spacetime is locally isometric to `CCLP` ($s > 0$) or `NH-CCLP` ($s = 0$).*

*Proof.*
Part (1) is established by direct symbolic evaluation of $\delta E[\rho^k \eta^j]$ around $M_0 = M_{\mathrm{CCLP}}|_{s=0}$ in $(X, Y) = (\rho, \rho\eta)$ coordinates for symbolic $(k, j, a, d)$ with $a = (A^2+B^2)/2$, $d = (A^2-B^2)/2$ (`verify.py`, Step 3). In particular, the degree in $\eta$ is strictly $j + 4$ for every $j \ge 2$, strictly $4$ for $j = 1$, and strictly $2$ for $j = 0$ (with $k \ge 3$).

For Part (2), write $f_2(\eta) = \sum_{j=0}^{D_2} c_{2,j} \eta^j$. At leading order $\rho^{-2}$, $E[g_{\mathrm{NH}} + \tilde{g}] = 0$ requires $\mathcal{L}_2^{(A^2, B^2)}[\rho^2 f_2(\eta)] = 0$. Since $d \ne 0$ and the leading degrees $j + 4$ ($j \ge 2$), $4$ ($j = 1$), and $2$ ($j = 0$) are strictly ordered, descending induction on $j = D_2, \dots, 2$ forces $c_{2,j} = 0$ for all $j \ge 2$, and then the $\eta^4$ coefficient forces $-360 d^3 c_{2,1} = 0 \implies c_{2,1} = 0$. Thus $f_2(\eta) = c_{2,0}$ is constant.

Set $s := -2 c_{2,0} \in \mathbb{R}$ and form the difference $\hat{g} := g - g_{\mathrm{CCLP}}^{(s)} = \tilde{g} - \tilde{g}_{\mathrm{CCLP}}^{(s)}$, which satisfies $\hat{g} = O(\rho^3)$ with polynomial jet coefficients $\hat{f}_k(\eta)$ of finite degree. Suppose for contradiction that $\hat{g}$ is not flat at $\rho = 0$, and let $k_0 \ge 3$ be the lowest order with $\hat{f}_{k_0} \not\equiv 0$. Because $M_{\mathrm{CCLP}}^{(s)} = M_0 + O(\rho^2)$ differs from $M_0$ at one higher order in $\rho$, expanding $E[g_{\mathrm{CCLP}}^{(s)} + \hat{g}] - E[g_{\mathrm{CCLP}}^{(s)}] = 0$ at leading order $\rho^{k_0 - 4}$ gives identically
$$\mathcal{L}_{k_0}^{(A^2, B^2)}\bigl[\rho^{k_0} \hat{f}_{k_0}(\eta)\bigr] = 0. \tag{4.4}$$
Descending induction on $j$ using (4.3) again forces every coefficient of $\hat{f}_{k_0}$ with $j \ge 2$ to vanish, then $j = 1$ to vanish (since $-360 d^3 (k_0 - 1)^2 \ne 0$), and finally $j = 0$ to vanish because $12 d^2 k_0(k_0 - 2)(k_0 - 1)^2 \ne 0$ for all $k_0 \ge 3$. Thus $\hat{f}_{k_0} \equiv 0$, a contradiction. Hence $\hat{g} = O(\rho^\infty)$, proving Part (2). Part (3) follows immediately from real-analyticity of $\tilde{g}$ and $\tilde{g}_{\mathrm{CCLP}}^{(s)}$ at $(0, 0)$ together with [LNO22, Corollary 1 & Lemma 9]: on any connected open exterior region $\{H = \nabla^2 g > 0\}$, the Gutowski--Reall equation (1.1) is a real-analytic, strictly elliptic eighth-order PDE with principal symbol $+\frac{1}{2}(M^{ij}\xi_i\xi_j)^4 > 0$, so by Morrey--Nirenberg interior elliptic regularity any smooth solution $g$ is real-analytic throughout the connected open exterior. Unique continuation therefore extends $g \equiv g_{\mathrm{CCLP}}^{(s)}$ from the horizon neighborhood to the entire connected exterior adjoining the horizon, where smoothness and positivity of $f = \frac{12\rho}{\ell^2(3s\rho + \Delta_2(\eta))}$ force $s \ge 0$ (since $s < 0$ makes $3s\rho + \Delta_2(\eta) = 0$ at $\rho = \Delta_2/(3|s|) < 2/(3|s|) < 1/|s|$, strictly inside $\{F(\rho) > 0\}$). $\square$

*Remark 4.2 (Implications for candidate black lenses and multi-black holes).* Theorem 2 shows that no real-analytic non-`CCLP` toric black hole, black lens, or multi-black hole with an $A^2 \ne B^2$ horizon component can exist within the literal Class I symplectic-potential ansatz of [LNO22, Theorem 2, eqs. (67), (80)--(81)]. Any hypothetical non-`CCLP` $A^2 \ne B^2$ solution must either fail analyticity at the horizon corner or belong strictly to Class II (possessing non-polynomial $\eta$-dependence in $\tilde{g}$ at finite order in $\rho$).

---

## 5. Exact Non-Separable Transverse-Jet Spectrum at $A^2 = B^2$ (Class II) and the $A^2 = 1/6$ Formal Series

When $A^2 = B^2 \in (0, 1)$, $G(\eta) = A^2(1 - \eta^2)$ is the Legendre weight, and the `NH-GR` linearized operator commutes with the Legendre operator $\mathcal{L}_\eta := \partial_\eta((1-\eta^2)\partial_\eta)$. We can therefore analyze **all** Class II GNC-smooth perturbations ($f_k \in C^\infty([-1, 1])$, without any polynomial, separability, CKY, or exterior $SU(2)$ assumption) via Legendre expansion $f_k(\eta) = \sum_{\ell=0}^\infty c_{k,\ell} P_\ell(\eta)$.

**Theorem 3 (Exact Non-Separable NH-GR Spectrum, Generic Class II Rigidity, Sharp $k=2$ Ceiling, and Unobstructed Formal Series at $A^2 = 1/6$).**
*Let $A^2 = B^2 \in (0, 1)$, $\alpha := k - 1 \ge 1$, and $L := \ell(\ell + 1)$ for $\ell \in \mathbb{Z}_{\ge 0}$.*
1. *(Exact closed-form eigenvalue.)* *On $\delta g = \rho^{\alpha+1} P_\ell(\eta)$, the `NH-GR` linearized operator satisfies $\delta E[\rho^{\alpha+1} P_\ell(\eta)] = \rho^{\alpha-3} P(\alpha, L; A^2) P_\ell(\eta)$, where*
   $$\begin{aligned}
   6 P(\alpha, L; A^2) &= 3 A^8 L^2(L-2)^2 - 4 A^6 L^2(3L-4)\alpha^2 \\
   &\quad + 2 A^4 L\bigl((9L+2)\alpha^4 - (5L+2)\alpha^2\bigr) \\
   &\quad - 4 A^2\bigl((3L+2)\alpha^6 - (5L+4)\alpha^4 + 2(L+1)\alpha^2\bigr) \\
   &\quad + \alpha^2(\alpha^2-1)^2(3\alpha^2-4).
   \end{aligned} \tag{5.1}$$
   *At $A^2 = 1$, $6P(\alpha, \ell(\ell+1); 1) = 3(\alpha-\ell)(\alpha+\ell)(\alpha-\ell-2)(\alpha-\ell-1)(\alpha-\ell+1)(\alpha+\ell-1)(\alpha+\ell+1)(\alpha+\ell+2)$.*
2. *(Explicit large-$\ell$ positivity and generic Class II rigidity.)* *For every integer $k = \alpha + 1 \ge 2$ and every $A^2 \in (0, 1)$, $P(\alpha, L; A^2) > 0$ strictly whenever $A^2 L \ge 4\alpha^2 + 4$. Consequently, the full resonance set*
   $$\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}} := \bigcup_{k=2}^\infty \bigcup_{\ell=1}^\infty \Bigl\{A^2 \in (0, 1) : P\bigl(k-1, \ell(\ell+1); A^2\bigr) = 0\Bigr\} \tag{5.2}$$
   *is countable (Lebesgue measure zero). For every $A^2 \in (0, 1) \setminus \mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$, every Class II GNC-smooth toric solution with `NH-GR` horizon has every jet $f_k(\eta) \in C^\infty([-1, 1])$ uniquely forced to the `GR` jet $\tilde{g}_{\mathrm{GR}}^{(s)}(\rho)$; if the solution is GNC-analytic at the horizon (and globally regular outside), it is locally isometric to `GR` or `NH-GR` (no separability, CKY, or exterior $SU(2)$ symmetry assumed).*
3. *(Sharp first-order resonance ceiling.)* *For $k = 2$ ($\alpha = 1$),*
   $$6 P(1, L; A^2) = A^4 L^2\Bigl(3(L-2)^2 A^4 - 4(3L-4) A^2 + 8\Bigr), \tag{5.3}$$
   *whose roots in $(0, 1)$ occur for $\ell \ge 2$ at $A^2_\pm(\ell) = \frac{2(3L-4) \pm 2\sqrt{3L^2-8}}{3(L-2)^2}$ (with $A^2_+(2) = 1 \notin (0, 1)$, $A^2_-(2) = 1/6$) and satisfy the exact sharp bound*
   $$A^2 \le A^2_{\max}(k = 2) := A^2_+(3) = \frac{16 + \sqrt{106}}{75} \in (0.350608, 0.350609). \tag{5.4}$$
4. *(Unobstructed all-orders formal non-GR Class II series at $A^2 = 1/6$ and separation of Class I from Class II.)* *At $A^2 = 1/6$,*
   $$\begin{aligned}
   432 \cdot 6 P(\alpha, L; \tfrac{1}{6}) &= Q_+(\alpha, L)\,Q_-(\alpha, L), \\
   Q_\pm(\alpha, L) &= \bigl(L - 6\alpha^2 \mp 4\alpha - 1\bigr)^2 - (64\alpha^2 \pm 56\alpha + 1).
   \end{aligned} \tag{5.5}$$
   *For every integer $\alpha \ge 2$, both $64\alpha^2 + 56\alpha + 1$ and $64\alpha^2 - 56\alpha + 1$ lie strictly between consecutive perfect squares, so $P(k-1, L; 1/6) \ne 0$ for **all** integers $k \ge 3$ and **all** integers $L \ge 1$. Consequently, the two-parameter $k=2$ kernel $f_2(\eta) = c_0 + c_2 P_2(\eta)$ extends uniquely and without obstruction to all orders $k \ge 3$ as a formal non-Calabi-type (and, for $c_2 \ne 0$, outside the smooth separable horizon class of [LNO24]) Class II solution $\tilde{g} = \sum_{k=2}^\infty \rho^k f_k(\eta)$ of (1.1). At $k = 3$, its unique coefficient is*
   $$f_3(\eta) = \frac{24 c_0^2 + 5 c_2^2}{36} P_0(\eta) + \frac{c_2(28 c_0 + 3 c_2)}{21} P_2(\eta) + \frac{39}{119} c_2^2 P_4(\eta). \tag{5.6}$$
   *Since $\frac{39}{119} c_2^2 \ne 0$ for $c_2 \ne 0$, the term $\rho^3 P_4(\eta)$ contains $\rho^3\eta^4 = Y^4/X$, which is singular at $(x^1, x^2) = (0, 0)$ — proving that Class I nonlinearly obstructs $c_2 \ne 0$ at $k = 3$ and is strictly stronger than Class II.*

*Proof.*
(1) Direct symbolic evaluation of $\delta E[\rho^{\alpha+1} f(\eta)]$ using the Legendre relation $(1-\eta^2)f'' = 2\eta f' - L f$ eliminates all $f'(\eta)$ terms and yields (5.1) (`verify.py`, Step 4).

(2) Substituting $L = T/A^2$, $T = 4\alpha^2 + 4 + u$ ($u \ge 0$), and $\alpha = 1 + x$ ($x \ge 0$) into $6 P(\alpha, L; A^2)$ yields a polynomial in $(u, x, A^2)$ whose every $(u^i x^j)$-coefficient has all Bernstein coefficients on $A^2 \in [0, 1]$ nonnegative, with the constant $u^0 x^0$ coefficient strictly positive (`verify.py`, Step 4). Thus $P(\alpha, L; A^2) > 0$ for all $A^2 L \ge 4\alpha^2 + 4$. For each fixed $(k, \ell)$ with $k \ge 2, \ell \ge 1$, $P(k-1, \ell(\ell+1); A^2)$ is a non-identically-zero polynomial of degree at most $4$ in $A^2$ (for $\ell \ge 2$, the $A^8$ coefficient is $\frac{1}{2}L^2(L-2)^2 > 0$; for $\ell = 1$, $L=2$, the $A^6$ coefficient is $-\frac{16}{3}\alpha^2 \ne 0$), so it has at most $4$ roots in $(0, 1)$; hence $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$ is countable. For $A^2 \notin \mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$, every mode $\ell \ge 1$ is invertible at every order $k \ge 2$, and the $\ell = 0$ mode has $6 P(\alpha, 0; A^2) = \alpha^2(\alpha^2-1)^2(3\alpha^2 - 4 - 8A^2) \ne 0$ for all $\alpha \ge 2$ and $A^2 \in (0, 1)$ (while vanishing at $\alpha = 1$, leaving only the 1-parameter `GR` mode $c_{2,0} = -s/2$). Subtracting $\tilde{g}_{\mathrm{GR}}^{(s)}$ and inducting on $k \ge 3$ forces $c_{k,\ell} = 0$ for all $k \ge 3, \ell \ge 0$, since $f_k \in C^\infty([-1, 1])$ is uniquely determined by its Legendre coefficients. For a GNC-analytic horizon, this yields $g \equiv g_{\mathrm{GR}}^{(s)}$ on a neighborhood of the horizon; as in the proof of Theorem 2(3), strict ellipticity and real-analyticity of (1.1) on $\{H > 0\}$ (Morrey--Nirenberg) plus unique continuation extend $g \equiv g_{\mathrm{GR}}^{(s)}$ across the connected smooth exterior, forcing $s \ge 0$.

(3) Setting $\alpha = 1$ in (5.1) gives (5.3). For $L \ge 6$, differentiating $A^2_+(L)$ gives
$$\frac{d A^2_+}{dL} = \frac{2\bigl[(-3L^2 - 6L + 16) + (2 - 3L)\sqrt{3L^2 - 8}\bigr]}{3(L - 2)^3 \sqrt{3L^2 - 8}} < 0,$$
since $-3L^2 - 6L + 16 < 0$ and $2 - 3L < 0$ for all $L \ge 6$. Because $A^2_+(6) = 1 \notin (0, 1)$ and $A^2_-(L) < A^2_+(L)$, the maximum root in $(0, 1)$ over all $\ell \ge 2$ is $A^2_+(12) = (16+\sqrt{106})/75$ (with exact integer-squaring enclosure $0.350608 < (16+\sqrt{106})/75 < 0.350609$ verified in `verify.py`, Step 4).

(4) Identity (5.5) holds symbolically (`verify.py`, Step 4). For every integer $\alpha \ge 2$,
$$(8\alpha + 3)^2 = 64\alpha^2 + 48\alpha + 9 < 64\alpha^2 + 56\alpha + 1 < 64\alpha^2 + 64\alpha + 16 = (8\alpha + 4)^2,$$
$$(8\alpha - 4)^2 = 64\alpha^2 - 64\alpha + 16 < 64\alpha^2 - 56\alpha + 1 < 64\alpha^2 - 48\alpha + 9 = (8\alpha - 3)^2,$$
since $8\alpha - 8 \ge 8 > 0$, $8\alpha + 15 > 0$, $8\alpha - 15 \ge 1 > 0$, and $8\alpha + 8 > 0$. Hence neither discriminant is a perfect square for any integer $\alpha \ge 2$, so $Q_\pm(\alpha, L) \ne 0$ for all integers $\alpha \ge 2, L \ge 1$. Because $P(\alpha, 0; 1/6) = \frac{1}{6}\alpha^2(\alpha^2-1)^2(3\alpha^2 - \frac{16}{3}) \ne 0$ for all $\alpha \ge 2$ as well, $\mathcal{L}_k^{(1/6, 1/6)}$ is invertible on all polynomials (and on all $C^\infty([-1, 1])$) for every $k \ge 3$. Thus at each order $k \ge 3$, the nonlinear PDE uniquely determines an even polynomial $f_k(\eta)$ of degree $\le 2k - 2$, yielding an unobstructed formal power series for arbitrary $(c_0, c_2)$. For $c_2 \ne 0$, because every smooth separable toric horizon solution of minimal gauged supergravity reduces to Calabi type [LNO24, Section 4, Lemmas 4--6] (for which $\tilde{g} = \tilde{g}(\rho)$ has zero $\eta$-dependence), this formal series is non-Calabi-type and lies outside the smooth separable horizon class of [LNO24]. Expanding $E[M_0 + M_1 + M_2]$ to $O(\rho^{-1})$ and dividing each Legendre component by $P(2, L; 1/6) \in \{40, -10/3, 850/81\}$ yields (5.6) (`verify.py`, Step 4). $\square$

---

## 6. Global Linearized Non-Separable Rigidity of the Full Gutowski--Reall Black Hole

Theorem 3(4) shows that local near-horizon jet analysis genuinely fails at the resonance set $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$, allowing an unobstructed all-orders formal non-GR series at $A^2 = 1/6, \ell = 2$. We now prove that imposing global asymptotically $\mathrm{AdS}_5$ regularity on the full Gutowski--Reall exterior eliminates **every** linearized non-GR perturbation — **including at $A^2 = 1/6, \ell = 2$ and every other horizon resonance** — via an exact 7-square coercive operator identity.

Rescale the full Gutowski--Reall black hole ($A^2 = B^2 \in (0, 1)$, $s > 0$) to $s = 1$, so $F(\rho) = \rho^2 + \rho^3$, $G(\eta) = A^2(1 - \eta^2)$, and $R_0 = -6 - \frac{2(1 - A^2)}{\rho}$. Write any smooth toric symplectic-potential perturbation on the exterior $(0, \infty) \times [-1, 1]$ as $\delta g(\rho, \eta) = \rho\,\psi(\rho, \eta)$ with Legendre modes $\psi_\ell(\rho) := \frac{2\ell+1}{2}\int_{-1}^1 \psi(\rho, \eta) P_\ell(\eta)\,d\eta$, and set $t := \ln\rho \in \mathbb{R}$, $\theta := \rho\partial_\rho = \partial_t$, $\epsilon := 1 - A^2 \in (0, 1)$, and $T := A^2 \ell(\ell + 1) \ge 0$.

**Theorem 4 (Global Linearized Non-Separable Rigidity of Full Gutowski--Reall).**
1. *(Exact decoupled self-adjoint 8th-order operator.)* *For every $\ell \ge 0$, the linearized Gutowski--Reall operator acts on $\delta g = \rho\psi(\rho) P_\ell(\eta)$ as $\delta E[\rho\psi P_\ell] = \rho^{-3} \mathcal{A}_\ell[\psi] P_\ell(\eta)$, where $\mathcal{A}_\ell = \sum_{m=0}^4 \rho^m C_m(\theta; A^2, L)$ has exact closed-form polynomials*
   $$\begin{aligned}
   C_4(p) &= \frac{1}{2} p(p+1)^2(p+2)^2(p+3)^2(p+4), \\
   C_3(p) &= \frac{2}{3} p(p+1)^2(p+2)^2(p+3)\bigl(3p^2 + 9p + 8 - 3A^2 L - 2A^2\bigr), \\
   C_2(p) &= \frac{1}{3} p(p+1)^2(p+2)\bigl(9A^4 L^2 + 2A^4 L - 18 A^2 L(p+1)^2 - 2 A^2 L \\
          &\qquad - 12 A^2(p+1)^2 + 9p^4 + 36p^3 + 57p^2 + 42p + 12\bigr), \\
   C_1(p) &= \frac{2}{3} p(p+1)(p^2 + p - A^2 L)\bigl(3 A^4 L^2 - 4 A^4 L - 6 A^2 L(p^2+p) \\
          &\qquad - 2 A^2 L - 6 A^2(p^2+p) + 3(p^2+p)^2\bigr), \\
   C_0(p) &= P(p, L; A^2).
   \end{aligned} \tag{6.1}$$
   *Each $C_m$ satisfies the exact formal self-adjointness identity $C_m(p) = C_m(-p - m)$ on $L^2(\mathbb{R}, dt)$, and for any smooth $\delta g = \rho\psi$ on $(0, \infty) \times [-1, 1]$, the Legendre modes $\psi_\ell$ satisfy $\mathcal{A}_\ell[\psi_\ell] = 0$ with zero $\eta = \pm 1$ boundary terms and exact 4D pairing*
   $$\int_0^\infty d\rho \int_{-1}^1 d\eta\;\rho\,\delta g\,\delta E[\delta g] = \sum_{\ell=0}^\infty \frac{2}{2\ell+1}\int_{-\infty}^\infty \psi_\ell(t)\,\mathcal{A}_\ell[\psi_\ell](t)\,dt. \tag{6.2}$$
2. *(Exact 7-square coercive factorization.)* *Define the fourth-order operator $\mathcal{B} := b_0(\theta) + \rho\, b_1(\theta) + \rho^2\, b_2(\theta)$ by*
   $$\begin{aligned}
   b_2(p) &= p(p+1)^2(p+2), \\
   b_1(p) &= 2p(p+1)\bigl((p+1)(p+2) - T\bigr) + \frac{4}{3}\epsilon\, p(p+1) \\
          &\quad - \frac{\epsilon(2+\epsilon)}{3}\, p(p+1)(2p+3), \\
   b_0(p) &= (p^2+p-T)\bigl((p+1)(p+2)-T\bigr) - \frac{2\epsilon(2+\epsilon)}{3} p^3 \\
          &\quad + \frac{2\epsilon(\epsilon^3 + 4\epsilon^2 - 8\epsilon - 18)}{9} p^2 + \frac{7\epsilon(T - 1)}{3} p + 2 T\epsilon,
   \end{aligned} \tag{6.3}$$
   *together with $\mathcal{Q}_2 := \rho\,\theta(\theta+1)$ and $M_k\psi := \theta^k(\rho^{1/2}\psi)$ ($k = 0, 1, 2$). Then in $L^2(\mathbb{R}, dt)$ (where $\theta^* = -\theta$ and $\rho^* = \rho$), $\mathcal{A}_\ell$ satisfies the exact operator identity*
   $$\mathcal{A}_\ell = \frac{1}{2}\mathcal{B}^*\mathcal{B} + c_2\,\mathcal{Q}_2^*\mathcal{Q}_2 + c_{12}\,M_2^* M_2 + c_{11}\,M_1^* M_1 + c_{10}\,M_0^* M_0 + d_2\,(\theta^2)^*\theta^2 + d_1\,\theta^*\theta, \tag{6.4}$$
   *where the six scalar polynomial weights $c_2, c_{12}, c_{11}, c_{10}, d_2, d_1 \in \mathbb{Q}[T, \epsilon]$ are strictly positive for all $\epsilon \in (0, 1)$ and all $T \ge 0$, with uniform exact lower bounds*
   $$c_2 \ge \frac{5}{18}\epsilon, \quad c_{12} \ge \frac{17}{9}\epsilon, \quad c_{11} \ge \frac{5}{9}\epsilon, \quad c_{10} \ge \frac{71}{4320}\epsilon, \quad d_2 \ge \frac{10}{9}\epsilon, \quad d_1 \ge \frac{11}{18}\epsilon. \tag{6.5}$$
3. *(Global linearized rigidity across all $A^2 \in (0, 1)$ and all $\ell \ge 0$.)* *Let $\delta g(\rho, \eta) = \rho\,\psi(\rho, \eta)$ be any smooth solution of $\delta E[\delta g] = 0$ on $(0, \infty) \times [-1, 1]$ such that for some $\delta > 0$:*
   - *(Horizon regularity:) $\sup_{\eta \in [-1,1]}|\theta^k\psi(\rho, \eta)| = O(\rho^\delta)$ as $\rho \to 0^+$ for $0 \le k \le 7$ (automatically satisfied with $\delta = 1$ by every smooth GNC horizon perturbation $\delta g = O(\rho^2)$);*
   - *(Asymptotic $\mathrm{AdS}_5$ decay:) $\psi(\rho, \eta) = c(\eta)\rho^{-2} + r(\rho, \eta)$ with $c \in C^\infty([-1,1])$ and $\sup_{\eta \in [-1,1]}|\theta^k r(\rho, \eta)| = O(\rho^{-2-\delta})$ as $\rho \to \infty$ for $0 \le k \le 7$ (equivalently $\delta g = c(\eta)\rho^{-1} + O(\rho^{-1-\delta})$, which strictly contains all normalizable asymptotically global $\mathrm{AdS}_5$ perturbations $h^{-1}\delta h = O(\hat{r}^{-4}) = O(\rho^{-2})$, $\psi = O(\rho^{-3})$).*

   *Then every integration-by-parts boundary term vanishes at both $\rho \to 0^+$ and $\rho \to \infty$, giving*
   $$0 = \langle \psi_\ell, \mathcal{A}_\ell \psi_\ell\rangle_{L^2(\mathbb{R}, dt)} \ge \frac{71}{4320}(1 - A^2)\int_0^\infty |\psi_\ell(\rho)|^2\,d\rho + \frac{11}{18}(1 - A^2)\int_{-\infty}^\infty |\theta\psi_\ell|^2\,dt, \tag{6.6}$$
   *and hence $\delta g \equiv 0$ identically on $(0, \infty) \times [-1, 1]$ for **every** $A^2 \in (0, 1)$ and **every** $\ell \ge 0$ — including at $A^2 = 1/6, \ell = 2$ and every other horizon resonance in $\mathcal{R}_{\mathrm{GR}}^{\mathrm{full}}$.*

*Proof.*
(1) Evaluating $\delta E[\rho^{p+1} f(\eta)]$ symbolically on $M_0 = M_{\mathrm{CCLP}}|_{B^2=A^2, s=1}$ using $(1-\eta^2)f'' = 2\eta f' - Lf$ eliminates $f'(\eta)$ identically and yields (6.1) (`verify.py`, Step 5). Because $(r^m C_m(\theta))^* = C_m(-\theta) r^m = r^m C_m(-\theta - m)$ in $L^2(\mathbb{R}, dt)$, formal self-adjointness is equivalent to $C_m(p) = C_m(-p-m)$ for $m = 0,\dots,4$, which holds identically. Because $\mathcal{L}_\eta$ is self-adjoint on $[-1, 1]$ with vanishing boundary weight $1 - \eta^2$ at $\eta = \pm 1$, integrating $\rho^3 \delta E[\rho\psi] = 0$ against $P_\ell(\eta)$ gives $\mathcal{A}_\ell[\psi_\ell] = 0$ with zero $\eta = \pm 1$ boundary terms, and $\mathrm{vol}_h = \rho\,d\rho\,d\eta\,d\psi\,d\phi$ gives $\rho\,\delta g\,\delta E[\delta g]\,d\rho = \psi\,\mathcal{A}_\ell[\psi]\,\frac{d\rho}{\rho} = \psi\,\mathcal{A}_\ell[\psi]\,dt$, yielding (6.2).

(2) At $A^2 = 1$ ($\epsilon = 0$, the Kähler--Einstein Bergman metric on $\mathbb{C}H^2$), $\mathcal{A}_\ell$ collapses to the single square $\frac{1}{2}\mathcal{B}_{\mathrm{KE}}^*\mathcal{B}_{\mathrm{KE}}$ where $\mathcal{B}_{\mathrm{KE}} = \mathcal{B}|_{\epsilon=0}$. Deforming $\mathcal{B}_{\mathrm{KE}}$ to (6.3) cancels the $m = 4$ and $m = 3$ terms identically and reduces the remainder to $m \in \{0, 1, 2\}$ of order at most $4$ in $\theta$ (`verify.py`, Step 5):
- At $m = 2$, $\mathcal{Q}_2^*\mathcal{Q}_2$ has symbol $p(p+1)^2(p+2)$, matching the $m = 2$ remainder with weight
  $$c_2 = \epsilon\Bigl[\Bigl(1 - \frac{2}{3}\epsilon\Bigr) T + \Bigl(\frac{1}{3} + \frac{8}{9}\epsilon - \frac{2}{3}\epsilon^2 - \frac{5}{18}\epsilon^3\Bigr)\Bigr].$$
- At $m = 1$, since $M_k^* M_k(\rho^p) = \rho\bigl(-(p+\frac{1}{2})^2\bigr)^k \rho^p$, substituting $p = -\frac{1}{2} + i\omega$ into the $m = 1$ remainder gives an even quartic $c_{12}\omega^4 + c_{11}\omega^2 + c_{10}$ with explicit rational polynomials $c_{12}, c_{11}, c_{10} \in \mathbb{Q}[T, \epsilon]$.
- At $m = 0$, substituting $p = i\omega$ into the $m = 0$ remainder gives $d_2\omega^4 + d_1\omega^2$ (with **identically zero** $\omega^0$ term).

Identity (6.4) is verified algebraically by expanding all seven operators (`verify.py`, Step 5). To certify strict positivity of all six weights for all $\epsilon \in (0, 1)$ and $T \ge 0$, write each weight as $\epsilon\sum_{j} T^j P_{w,j}(\epsilon)$ (15 univariate polynomials in total) and express each $P_{w,j}(\epsilon)$ of degree $n$ in the Bernstein basis on $[0, 1]$,
$$P_{w,j}(\epsilon) = \sum_{m=0}^n \beta_m \binom{n}{m}\epsilon^m(1-\epsilon)^{n-m}.$$
Every single one of the 15 polynomials has **all Bernstein coefficients $\beta_m$ strictly positive** (`verify.py`, Step 5), establishing (6.5) purely by exact rational arithmetic (for instance, the $T^0$ Bernstein vectors are $[\frac{1}{3}, \frac{17}{27}, \frac{19}{27}, \frac{5}{18}]$ for $c_2$, $[\frac{1}{16}, \frac{1}{24}, \frac{17}{720}, \frac{71}{4320}, \frac{1}{48}, \frac{1}{48}]$ for $c_{10}$, and $[\frac{10}{3}, \frac{11}{18}]$ for $d_1$).

(3) For any operator $\mathcal{O} = \sum_{k=0}^N a_k(t)\partial_t^k$, integration by parts gives the exact identity $u\,\mathcal{O}^*(v) - v\,\mathcal{O}(u) = \partial_t J_{\mathcal{O}}(u, v)$ where
$$J_{\mathcal{O}}(u, v) := -\sum_{k=1}^N \sum_{j=0}^{k-1} (-1)^{k-1-j}\,\partial_t^{k-1-j}(a_k v)\,\partial_t^j u.$$
Applying this to all seven operators in (6.4) with $u = \psi_\ell$ and $v = \mathcal{O}\psi_\ell$:
- As $t \to -\infty$ ($\rho \to 0^+$), every $a_k(t) = O(1)$ and $\partial_t^m \psi_\ell = O(\rho^\delta)$, so every $J_{\mathcal{O}}(\psi_\ell, \mathcal{O}\psi_\ell) = O(\rho^{2\delta}) \to 0$.
- As $t \to +\infty$ ($\rho \to \infty$), write $\psi_\ell = c_\ell\rho^{-2} + r_\ell$ with $\theta^m r_\ell = O(\rho^{-2-\delta})$. For the six remainder operators $\mathcal{Q}_2, M_2, M_1, M_0, \theta^2, \theta$, the coefficients grow at most like $\rho^1$ (for $\mathcal{Q}_2$, giving $J_{\mathcal{Q}_2} = O(\rho^2 \cdot \rho^{-4}) = O(\rho^{-2}) \to 0$), $\rho^{1/2}$ (for $M_k$, giving $O(\rho^{-3}) \to 0$), or $O(1)$ (giving $O(\rho^{-4}) \to 0$). For the fourth-order operator $\mathcal{B}$, because $b_2(-2) = 0$, symbolic computation of the exact Lagrange concomitant verifies (`verify.py`, Step 5) that:
  - $J_{\mathcal{B}}(\rho^{-2}, \mathcal{B}[\rho^{-2}]) = O(\rho^{-2}) \to 0$ (the $\rho^0$ and $\rho^{-1}$ terms cancel identically);
  - the cross-term $J_{\mathcal{B}}(\rho^{-2}, \mathcal{B}[\rho^{-2-\delta}]) + J_{\mathcal{B}}(\rho^{-2-\delta}, \mathcal{B}[\rho^{-2}])$ has all exponents $\le -\delta$ (hence vanishes as $O(\rho^{-\delta}) \to 0$ for any $r_\ell$ with $\theta^m r_\ell = O(\rho^{-2-\delta})$);
  - $J_{\mathcal{B}}(r_\ell, \mathcal{B}[r_\ell]) = O(\rho^4 \cdot \rho^{-2-\delta} \cdot \rho^{-2-\delta}) = O(\rho^{-2\delta}) \to 0$.

Integrating (6.4) paired with $\psi_\ell$ over $(-\infty, \infty)$ therefore drops all boundary terms identically, yielding (6.6) since $\int_{-\infty}^\infty \rho|\psi_\ell|^2\,dt = \int_0^\infty |\psi_\ell(\rho)|^2\,d\rho$. Since $\frac{71}{4320}(1-A^2) > 0$, $\psi_\ell \equiv 0$ for every $\ell \ge 0$, hence $\delta g \equiv 0$. $\square$

---

## 7. Non-CKY Curvature-Class Impossibility and Unconditional Uniqueness

Finally, we establish two curvature-class theorems that are independent of separability and CKY 2-forms (and not subsumed by [Ovc25] or the unrefereed preprint [Ovc26]).

**Theorem 5 (Curvature-Class Obstructions and Single-Affine-Coordinate Uniqueness).**
1. *(No `cscK` or extremal toric Kähler bases.)* *No constant-scalar-curvature (`cscK`) or extremal toric Kähler surface can serve as the Kähler base of a timelike supersymmetric black hole with a smooth compact horizon in five-dimensional minimal gauged supergravity.*
2. *(Single-affine-moment-coordinate scalar curvature — zero resonance exclusions.)* *Let $(M, g, F)$ be a timelike supersymmetric toric solution of five-dimensional minimal gauged supergravity with a GNC-analytic horizon ($(A^2, B^2) \in \mathcal{D}$) such that, on a neighborhood of the horizon, the Kähler-base scalar curvature $R$ (equivalently the Killing norm $f = -24/(\ell^2 R)$) is a function of a single affine combination $u = c_1 x^1 + c_2 x^2$ of the moment coordinates (no separability, CKY 2-form, $SU(2)$ symmetry, or Class I assumption). Then $A^2 = B^2$, $u$ is proportional to $\rho = \frac{A^2}{2}(x^1 + x^2)$, and $(M, g, F)$ is locally isometric to `GR` or `NH-GR` (on a globally smooth timelike exterior) **for every $A^2 \in (0, 1)$, without any resonance exclusions**.*

*Proof.*
(1) On a toric Kähler surface, the extremal Kähler condition ($\nabla_h R$ real holomorphic) holds if and only if $R$ is an affine function $R = a_0 + a_1 x^1 + a_2 x^2$ of the moment coordinates, which is bounded at the horizon corner $(x^1, x^2) = (0, 0)$. However, on any admissible smooth compact supersymmetric horizon $(A^2, B^2) \in \mathcal{D}$, $\Delta_2(\eta) > 0$ strictly on $[-1, 1]$ [LNO22, eq. (58)], so $R = -\frac{2\Delta_2(\eta)}{\rho} + O(1) \to -\infty$ uniformly as $\rho \to 0^+$, a contradiction.

(2) Write the affine coordinate $u = c_1 x^1 + c_2 x^2$ in $(\rho, \eta)$ coordinates as $u = \rho(\gamma_0 + \gamma_1 \eta)$ with $(\gamma_0, \gamma_1) \ne (0, 0)$. Since $R = -\frac{2\Delta_2(\eta)}{\rho} + O(1)$ with $\Delta_2(\eta) = 1 - \frac{A^2+B^2}{2} - \frac{3(A^2-B^2)}{2}\eta > 0$ on $[-1, 1]$, the level curves of $R$ as $\rho \to 0^+$ obey $\rho/\Delta_2(\eta) = \text{const}$, which coincide with $\rho(\gamma_0 + \gamma_1\eta) = \text{const}$ if and only if $\Delta_2(\eta)(\gamma_0 + \gamma_1\eta)$ is constant on $[-1, 1]$. Because $\Delta_2$ is linear and positive on $[-1, 1]$, the product of two linear functions on $[-1, 1]$ is a nonzero constant if and only if both are constant: hence $\gamma_1 = 0$ (so $u \propto \rho$) and $A^2 = B^2$.

Thus $R = R(\rho)$ is independent of $\eta$ near the horizon, and the near-horizon geometry is `NH-GR` with $A^2 \in (0, 1)$. Expanding $\tilde{g} = \sum_{k \ge 2}\rho^k f_k(\eta)$ with $f_k(\eta) = \sum_{\ell=0}^\infty c_{k,\ell} P_\ell(\eta)$, subtract $\tilde{g}_{\mathrm{GR}}^{(s)}$ ($s = -2 c_{2,0}$) and suppose by induction that all $\ell \ge 1$ modes vanish below order $k = \alpha + 1 \ge 2$ (and at $k = 2$, $c_{2,0}$ is already absorbed). At order $k$, every $\ell \ge 1$ mode $c_{k,\ell}$ must simultaneously annihilate both the linearized `NH-GR` scalar curvature $\partial_\eta \delta R = 0$ and the linearized Gutowski--Reall PDE $\delta E = 0$. Direct symbolic calculation (`verify.py`, Step 4) gives $\delta R[\rho^{\alpha+1} P_\ell(\eta)] = \rho^{\alpha-1} q_0(\alpha, L; A^2) P_\ell(\eta)$ where
$$q_0(\alpha, L; A^2) = A^4 L(L - 2) - 2 A^2 L\,\alpha(\alpha + 2) + \alpha(\alpha + 1)^2(\alpha + 2). \tag{7.1}$$
Therefore any nonzero mode $c_{k,\ell}$ with $\ell \ge 1$ requires $q_0(\alpha, L; A^2) = 0$ and $P(\alpha, L; A^2) = 0$ simultaneously, which implies $\operatorname{Res}_L\bigl(q_0(\alpha, L; A^2),\, 6 P(\alpha, L; A^2)\bigr) = 0$. Direct exact computation (`verify.py`, Step 6) gives
$$\operatorname{Res}_L\bigl(q_0(\alpha, L; A^2),\, 6 P(\alpha, L; A^2)\bigr) = 64\, A^{16}\,\alpha^4\,(A^2 - 1)^2\,(\alpha + 1)^2\,\mathcal{W}(\alpha, A^2), \tag{7.2}$$
where, writing $\alpha = 1 + x$ ($x \ge 0$),
$$\begin{aligned}
\mathcal{W}(1 + x, A^2) &= \bigl[52(1 - A^2)^2 + 48 A^2(1 - A^2)\bigr] x^2 \\
&\quad + \bigl[168(1 - A^2) + 72 A^2\bigr] x + \bigl[117(1 - A^2) + 63 A^2\bigr] \ge 63 > 0
\end{aligned} \tag{7.3}$$
for all $A^2 \in (0, 1)$ and all $\alpha \ge 1$. Hence $\operatorname{Res}_L(q_0, 6P) > 0$ strictly for all $A^2 \in (0, 1)$ and all integers $\alpha \ge 1$, forcing $c_{k,\ell} = 0$ for every $k \ge 2$ and every $\ell \ge 1$ without exception. (Note that $q_0$ alone does have roots in $(0, 1)$, e.g. $q_0(2, 12; 3/5) = 0$, so the result genuinely uses the joint system $\partial_\eta R = 0$ and $E[h] = 0$.) By GNC-analyticity, $\tilde{g} = \tilde{g}(\rho)$ is purely radial on a neighborhood of the horizon, and as in Theorem 2(3) interior elliptic real-analyticity of (1.1) on $\{H > 0\}$ (Morrey--Nirenberg) plus unique continuation extend $\partial_\eta \tilde{g} \equiv 0$ throughout the connected smooth exterior; hence the Kähler base has $U(1) \times SU(2)$ symmetry (Calabi type with $A^2 = B^2$), and Theorem 1 completes the proof. $\square$

---

## 8. Machine-Checked Verification Summary

All symbolic derivations, operator factorizations, resultant identities, Lagrange concomitants, and Bernstein positivity certificates in Sections 2--7 are independently verified from first principles by the standalone offline script `verify.py` (exact `sympy` and `fractions.Fraction` arithmetic; zero uncertified floats; zero `assert` statements). See `check_output.txt` and `README.md` for exact replay commands.

---

## References

- **[Abr00]** M. Abreu, *Kähler geometry of toric manifolds in symplectic coordinates*, `arXiv:math/0004122` (verified via [LNO22, Ref. 28]).
- **[CCLP05]** Z.-W. Chong, M. Cvetič, H. Lü, and C. N. Pope, *General non-extremal rotating black holes in minimal five-dimensional gauged supergravity*, Phys. Rev. Lett. **95** (2005) 161301, `arXiv:hep-th/0506029` (verified via [LNO22, Ref. 9]).
- **[CLM16]** D. Cassani, J. Lorenzen, and D. Martelli, *Comments on supersymmetric solutions of minimal gauged supergravity in five dimensions*, Class. Quant. Grav. **33** (2016) 115013, `arXiv:1510.01380` (verified via [Ovc25, Ref. 3]).
- **[GG03]** J. P. Gauntlett and J. B. Gutowski, *All supersymmetric solutions of minimal gauged supergravity in five dimensions*, Phys. Rev. D **68** (2003) 105009; Erratum, Phys. Rev. D **70** (2004) 089901, `arXiv:hep-th/0304064` (verified via [Ovc25, Ref. 2] and [Ovc26, Ref. 9]).
- **[GR04]** J. B. Gutowski and H. S. Reall, *Supersymmetric $\mathrm{AdS}_5$ black holes*, JHEP **02** (2004) 006, `arXiv:hep-th/0401042` (verified via [LNO22, Ref. 7]).
- **[KL13]** H. K. Kunduri and J. Lucietti, *Classification of near-horizon geometries of extremal black holes*, Living Rev. Rel. **16** (2013) 8, `arXiv:1306.2517` (published PDF fetched and inspected).
- **[KLR07]** H. K. Kunduri, J. Lucietti, and H. S. Reall, *Do supersymmetric anti-de Sitter black rings exist?*, JHEP **02** (2007) 026, `arXiv:hep-th/0611351` (verified via [LNO22, Ref. 14]).
- **[LO21]** J. Lucietti and S. G. Ovchinnikov, *Uniqueness of supersymmetric $\mathrm{AdS}_5$ black holes with $SU(2)$ symmetry*, Class. Quant. Grav. **38** (2021) 195019, `arXiv:2105.08542` (published v2 PDF fetched and inspected in full).
- **[LNO22]** J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, *On the uniqueness of supersymmetric $\mathrm{AdS}_5$ black holes with toric symmetry*, Class. Quant. Grav. **39** (2022) 245006, `arXiv:2208.00896` (published v2 PDF fetched and inspected in full).
- **[LNO24]** J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, *All separable supersymmetric $\mathrm{AdS}_5$ black holes*, JHEP **05** (2024) 062, `arXiv:2311.06124` (published v2 PDF fetched and inspected).
- **[Ovc25]** S. G. Ovchinnikov, *All toric Kähler surfaces with twistor 2-forms*, Commun. Math. Phys. **406** (2025) 291, `arXiv:2412.21114` (published v2 PDF fetched and inspected in full).
- **[Ovc26]** S. G. Ovchinnikov, *Uniqueness of toric supersymmetric $\mathrm{AdS}_5$ black holes with hidden symmetry*, `arXiv:2612.21238v1` (13 Dec 2026; **unrefereed preprint**, fetched and inspected in full; disclosed for prior-art positioning and not used as an unconditional premise).
- **[Zho26]** Y. Zhou, *Finite Determination of Einstein Metrics near Degenerate Killing Horizons*, `arXiv:2611.11495v2` (13 Dec 2026; **unrefereed preprint**, fetched and inspected; strictly addresses $\Lambda > 0$ vacuum cosmological horizons, disjoint from timelike $\Lambda < 0$ supersymmetric $\mathrm{AdS}_5$ black holes).
