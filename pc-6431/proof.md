# Failure of Domain Monotonicity for the Bartnik Mass under the Exterior No-Horizon Condition (PC-6431)

## Summary

We answer **PC-6431** in the **negative**: domain monotonicity $m_B(\gamma_1, H_1) \le m_B(\gamma_2, H_2)$ does **not** hold for every inclusion of nested compact domains $\Omega_1 \subset \operatorname{int} \Omega_2$ with smooth two-sphere boundaries of strictly positive outward mean curvature in a time-symmetric Riemannian three-manifold of nonnegative scalar curvature, when the no-horizon condition is imposed on the exterior of each boundary separately.

The proof consists of two parts. First (Theorem 1), we prove an unconditional strict positivity lower bound $m_B(d\omega^2, \eta) \ge c(\eta) > 0$ for every $\eta \in (0, 2)$ over all smooth, connected, orientable, complete, one-ended asymptotically flat exteriors $(E, g_E)$ of nonnegative integrable scalar curvature with boundary isometric to the unit round sphere $(S^2, d\omega^2)$ and inward mean curvature $H_E \le \eta$ (covering both exact matching $H_E = \eta$ and the inequality $H_E \le \eta$), provided $\operatorname{int}(E)$ contains no finite disjoint union of smooth embedded minimal two-spheres separating $\partial E$ from the asymptotically flat end; whenever $b_1(E) = 0$ (in particular when $E \cong \mathbb{R}^3 \setminus B^3$), this holds as soon as $\operatorname{int}(E)$ contains no single embedded (hence no single immersed) minimal two-sphere separating $\partial E$ from the end. By scaling, the coordinate sphere $\partial \Omega_1 = \{r = 8/3\}$ of mass-one spatial Schwarzschild, which has $\gamma_1 = (8/3)^2 d\omega^2$ and $H_1 = 3/8$ ($r_1 H_1 = 1$), satisfies $m_B(\gamma_1, H_1) \ge \frac{8}{3} c(1) > 0$.

Second, for any $\varepsilon \in (0, 1)$, we construct two smooth inclusions $\Omega_1 \subset \operatorname{int} \Omega_2$ with both admissible classes nonempty and $m_B(\gamma_2, H_2) < \varepsilon$. Choosing $\varepsilon = \min(\frac{4}{3} c(1), \frac{1}{2})$ gives $m_B(\gamma_2, H_2) < m_B(\gamma_1, H_1)$ in both settings:

1. **Rotationally symmetric bag-of-gold counterexample (Theorem 2):** Both $\partial \Omega_1$ and $\partial \Omega_2$ are round two-spheres ($K_1, K_2 > 0$, $H_1, H_2 > 0$), and $\partial \Omega_2$ admits an exact Schwarzschild exterior of mass $\mu \in (0, \varepsilon)$ containing no closed immersed minimal surface at all (and in which $\partial \Omega_2$ is strictly outer-minimizing). Here $\Omega_2 \setminus \Omega_1$ contains a minimal two-sphere neck.
2. **Horizon-free ambient counterexample (Theorem 3):** The ambient manifold $(M_A, g_A) \cong \mathbb{R}^3$ is a smooth, complete, asymptotically flat, capped-off mass-one Schwarzschild manifold containing no closed immersed minimal surface anywhere, and $\Omega_1$ is strictly outer-minimizing in $M_A$ (hence also in $\Omega_2$). Adapting the small-neck tube-restoration and thin-protrusion construction of Bo Chen's accepted Physics Commons submission `#2882` for PC-11052 [10] (proved independently and in full in Section 5), we construct a smooth domain $\Omega_2 \supset \Omega_1$ with $H_2 > 0$ admitting a smooth asymptotically flat exterior $E_2 \cong \mathbb{R}^3 \setminus B^3$ of mass $\mu \in (0, \varepsilon)$ that matches $g_A$ on a full collar of $\partial \Omega_2$ and contains no closed immersed minimal surface (connected or disconnected) separating $\partial \Omega_2$ from infinity.

The narrow literal-wording corner case in which exteriors with $b_1(E) > 0$ are permitted *and* a disconnected union of minimal two-spheres is allowed to separate $\partial E$ from infinity while only a single connected immersed minimal two-sphere is excluded is not covered by Theorem 1; see Remark 1.1 and Section 6 for a complete discussion of scope.

---

## 1. Problem statement, conventions, and main results

### 1.1. Geometric conventions and admissible classes

Throughout, all manifolds are smooth ($C^\infty$) and orientable, and $d\omega^2$ denotes the standard round metric of Gauss curvature $1$ and area $4\pi$ on $S^2$. Our curvature convention is $R^\ell{}_{ijk} = \partial_j \Gamma^\ell_{ik} - \partial_k \Gamma^\ell_{ij} + \Gamma^\ell_{jm}\Gamma^m_{ik} - \Gamma^\ell_{km}\Gamma^m_{ij}$, $\operatorname{Ric}_{ik} = R^j{}_{ijk}$, and $R_g = g^{ik}\operatorname{Ric}_{ik}$, so the unit round three-sphere $S^3$ has $R = 6$. For a smooth two-sided surface $\Sigma$ in a Riemannian three-manifold $(M, g)$ with a chosen unit normal $\nu$, the second fundamental form is $II(X, Y) = \langle \nabla_X \nu, Y \rangle_g$ and the mean curvature is the trace $H = \operatorname{tr}_\Sigma II = \operatorname{div}_\Sigma \nu$. Under this convention, a Euclidean sphere of radius $r$ has $H = 2/r$ with respect to the outward unit normal. For a compact domain $\Omega \subset M$, the outward mean curvature of $\partial \Omega$ is computed with respect to the unit normal pointing out of $\Omega$; for an exterior manifold $E$ with boundary $\partial E$, the boundary mean curvature $H_E$ is computed with respect to the unit normal pointing into $E$ (toward the asymptotically flat end). The Laplace--Beltrami operator is $\Delta_g u = \operatorname{div}_g(\nabla_g u)$, and $b_1(X) = \dim_{\mathbb{Q}} H_1(X; \mathbb{Q})$ denotes the first Betti number.

Following Jauregui [1, Definitions 6 and 7] and McCormick [3, Definitions 2.1 and 2.2], a smooth, connected, orientable, complete Riemannian three-manifold $(E, g_E)$ with compact (possibly empty) boundary is **asymptotically flat (AF) with one end** if there exist a compact subset $K \subset E$, a closed Euclidean ball $\overline{B} \subset \mathbb{R}^3$, a diffeomorphism $\Phi : E \setminus K \to \mathbb{R}^3 \setminus \overline{B}$, and a decay exponent $p > 1/2$ such that in the induced coordinates $x = (x^1, x^2, x^3)$,
$$
g_{E,ij}(x) - \delta_{ij} = O(|x|^{-p}), \qquad \partial_k g_{E,ij}(x) = O(|x|^{-p-1}), \qquad \partial_k \partial_\ell g_{E,ij}(x) = O(|x|^{-p-2})
\tag{1.1}
$$
as $|x| \to \infty$, and $R_{g_E} \in L^1(E, g_E)$. (Note that replacing $p$ by $\min(p, 3/4)$ preserves (1.1), so one may assume $1/2 < p < 1$ without loss of generality, matching [1, Definition 6].) Its **ADM mass** is
$$
m_{\mathrm{ADM}}(E, g_E) = \frac{1}{16\pi} \lim_{r \to \infty} \int_{S_r} \sum_{i,j=1}^3 \bigl(\partial_j g_{E,ij} - \partial_i g_{E,jj}\bigr) \frac{x^i}{r} \, dS,
\tag{1.2}
$$
where $S_r = \{|x| = r\}$ and $dS$ is the Euclidean area element on $S_r$.

A subset $Z \subset E$ (in particular, the image of a closed immersed surface in $E$) is said to **separate $\partial E$ from the asymptotically flat end** if every continuous path in $E$ starting on $\partial E$ and escaping every compact subset of $E$ (equivalently, reaching $S_r$ for all sufficiently large $r$) intersects $Z$.

Given smooth Bartnik data $(\gamma, H)$ on $S^2$ (a Riemannian metric $\gamma$ and a function $H \in C^\infty(S^2)$), let $\mathcal{P}_2(\gamma, H)$ denote the class of smooth, connected, orientable, complete, one-ended AF three-manifolds $(E, g_E)$ with $R_{g_E} \ge 0$, $R_{g_E} \in L^1(E)$, and boundary $\partial E$ admitting an isometry $\iota : (S^2, \gamma) \to (\partial E, g_E|_{\partial E})$ such that $H_E \circ \iota = H$ (Type 2 / exact matching in [1, Definition 2], [2, Eq. (1.3)], and [3, §3.2]). Let $\mathcal{P}_3(\gamma, H)$ denote the larger class with $H_E \circ \iota \le H$ (Type 3). We consider the following exterior no-horizon subclasses (for $j \in \{2, 3\}$):

- $\mathcal{A}_j^{\mathrm{union}}(\gamma, H)$: those $(E, g_E) \in \mathcal{P}_j(\gamma, H)$ such that $\operatorname{int}(E)$ contains no finite disjoint union of smooth embedded minimal two-spheres separating $\partial E$ from the AF end;
- $\mathcal{A}_j^{\mathrm{imm}}(\gamma, H)$: those $(E, g_E) \in \mathcal{P}_j(\gamma, H)$ such that $E$ contains no (possibly disconnected) closed immersed minimal surface separating $\partial E$ from the AF end (matching [1, §5(iv)] and [3, §3.3, condition (A)]);
- $\mathcal{A}_j^{0}(\gamma, H)$: those $(E, g_E) \in \mathcal{P}_j(\gamma, H)$ with $b_1(E) = 0$ such that $E$ contains no (single, connected) closed immersed minimal two-sphere separating $\partial E$ from the AF end (and the smaller fixed-topology subclass $\mathcal{A}_j^{\mathrm{std}}(\gamma, H)$ requiring $E \cong \mathbb{R}^3 \setminus B^3$, matching [4, §1] and the exterior-of-a-ball setting of [2, Eq. (1.3)]);
- $\mathcal{A}_j^{\mathrm{none}}(\gamma, H)$: those $(E, g_E) \in \mathcal{P}_j(\gamma, H)$ such that $E$ contains no closed immersed minimal surface at all (matching [1, §5(iii)]).

Clearly $\mathcal{A}_j^{\mathrm{none}} \subset \mathcal{A}_j^{\mathrm{imm}} \subset \mathcal{A}_j^{\mathrm{union}}$, and by Lemma 2.3(a) below, $\mathcal{A}_j^{\mathrm{std}} \subset \mathcal{A}_j^{0} \subset \mathcal{A}_j^{\mathrm{union}}$ (even if in $\mathcal{A}_j^{0}$ one only forbids a single embedded minimal two-sphere in $\operatorname{int}(E)$ separating $\partial E$ from the end). For any admissible class $\mathcal{A}(\gamma, H)$, we write $m_B^{\mathcal{A}}(\gamma, H) := \inf \{ m_{\mathrm{ADM}}(E, g_E) : (E, g_E) \in \mathcal{A}(\gamma, H) \}$. We also write $\mathcal{A}_1$ when a domain $\Omega \subset M$ is fixed and the exterior is additionally required to glue smoothly (in fact, identically on a collar of $\partial \Omega$) to $\Omega$ (Type 1 in [1, Definition 2]).

### 1.2. Main results

**Theorem 1 (Strict positivity for round spheres under the exterior no-horizon condition).**
*For every $\eta \in (0, 2)$, there exists a constant $c(\eta) > 0$ such that every $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$ satisfies*
$$
m_{\mathrm{ADM}}(E, g_E) \ge c(\eta).
\tag{1.3}
$$
*In particular, if $(E, g_E) \in \mathcal{P}_3(d\omega^2, \eta)$ satisfies $b_1(E) = 0$ (for example, $E \cong \mathbb{R}^3 \setminus B^3$) and $\operatorname{int}(E)$ contains no single smooth embedded minimal two-sphere separating $\partial E$ from the AF end, then $m_{\mathrm{ADM}}(E, g_E) \ge c(\eta)$. By homothety $g_E \mapsto r_1^{-2} g_E$, for every $r_1 > 0$ and every $H_1 \in (0, 2/r_1)$, every $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(r_1^2 d\omega^2, H_1)$ satisfies $m_{\mathrm{ADM}}(E, g_E) \ge r_1 c(r_1 H_1) > 0$.*

Note that in Theorem 1, the inequality $m_{\mathrm{ADM}}(E, g_E) \ge c(\eta)$ holds in particular for $\mathcal{A}_2^{\mathrm{union}}$, $\mathcal{A}_2^{\mathrm{imm}}$, $\mathcal{A}_2^{0}$, $\mathcal{A}_2^{\mathrm{std}}$, $\mathcal{A}_2^{\mathrm{none}}$, and their Type 1 and Type 3 counterparts, because every one of these classes is contained in $\mathcal{A}_3^{\mathrm{union}}$. Note also that we do not assume $m_{\mathrm{ADM}}(E, g_E) \ge 0$ a priori; it follows from the proof.

**Theorem 2 (Bag-of-gold counterexample with round convex boundaries).**
*Let $c(1) > 0$ be given by Theorem 1, and fix $\varepsilon := \min\bigl(\frac{4}{3} c(1), \frac{1}{2}\bigr)$. There exist a smooth, complete, connected, orientable, one-ended AF three-manifold $(M_B, g_B)$ diffeomorphic to $\mathbb{R}^3$ with compactly supported scalar curvature $R_{g_B} \ge 0$ and ADM mass $\mu \in (0, \varepsilon)$, and nested compact three-balls $\Omega_1 \subset \operatorname{int} \Omega_2 \subset M_B$ with smooth round two-sphere boundaries $(\gamma_i, H_i)$ such that:*
1. *$\gamma_1 = (8/3)^2 d\omega^2$ ($K_1 = 9/64 > 0$), $H_1 = 3/8 > 0$, and $\gamma_2 = r_2^2 d\omega^2$ ($K_2 = r_2^{-2} > 0$), $H_2 > 0$ for some $r_2 > 2\mu$;*
2. *the exact mass-one Schwarzschild region $\{r \ge 8/3\}$ belongs to $\mathcal{A}_2^{\mathrm{none}}(\gamma_1, H_1) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_1, H_1)$ (and matches $g_B$ on a collar of $\partial \Omega_1$), while $E_2 := M_B \setminus \operatorname{int} \Omega_2$ is isometric to the exact mass-$\mu$ Schwarzschild region $\{r \ge r_2\}$, belongs to $\mathcal{A}_2^{\mathrm{none}}(\gamma_2, H_2) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_2, H_2)$, has $\partial E_2$ strictly outer-minimizing in $E_2$, and has $m_{\mathrm{ADM}}(E_2, g_B) = \mu$;*
3. *for every admissible class $\mathcal{A}$ satisfying $\mathcal{A}_2^{\mathrm{none}} \cap \mathcal{A}_2^{\mathrm{std}} \subset \mathcal{A} \subset \mathcal{A}_3^{\mathrm{union}}$ (including Type 1, 2, and 3 versions of $\mathcal{A}^{\mathrm{none}}$, $\mathcal{A}^{\mathrm{imm}}$, $\mathcal{A}^{\mathrm{union}}$, $\mathcal{A}^0$, and $\mathcal{A}^{\mathrm{std}}$), both $\mathcal{A}(\gamma_1, H_1)$ and $\mathcal{A}(\gamma_2, H_2)$ are nonempty and*
$$
m_B^{\mathcal{A}}(\gamma_2, H_2) \le \mu < \varepsilon \le \frac{4}{3} c(1) < \frac{8}{3} c(1) \le m_B^{\mathcal{A}}(\gamma_1, H_1).
\tag{1.4}
$$

In Theorem 2, the region $\Omega_2 \setminus \Omega_1$ contains a minimal two-sphere (the neck of $g_B$), and $\Omega_1$ is not outer-minimizing in $\Omega_2$. Although the statement of PC-6431 does not exclude minimal surfaces in $\Omega_2$, both [1, §5(v)] and [3, §4, property (III)] note that under the outer-minimizing condition (B) monotonicity holds when $\Omega_1$ is outer-minimizing in $\Omega_2$, and one often restricts to horizon-free ambient manifolds. Our next theorem shows that monotonicity under the exterior no-horizon condition fails even under those additional hypotheses.

**Theorem 3 (Horizon-free ambient counterexample with $\Omega_1$ strictly outer-minimizing).**
*Let $c(1) > 0$ be given by Theorem 1, and fix $\varepsilon := \min\bigl(\frac{4}{3} c(1), \frac{1}{2}\bigr)$. There exist a smooth, complete, connected, orientable, one-ended AF three-manifold $(M_A, g_A)$ diffeomorphic to $\mathbb{R}^3$ with compactly supported scalar curvature $R_{g_A} \ge 0$ (equal to mass-one spatial Schwarzschild for area radius $r \ge 5/2$) and nested compact three-balls $\Omega_1 \subset \operatorname{int} \Omega_2 \subset M_A$ with smooth two-sphere boundaries $(\gamma_i, H_i)$ such that:*
1. *$(M_A, g_A)$ contains no closed immersed minimal surface at all (in particular, $\Omega_2$ and $\Omega_2 \setminus \Omega_1$ are horizon-free), and $\Omega_1 = \{r \le 8/3\}$ is strictly outer-minimizing in $(M_A, g_A)$ and hence in $\Omega_2$;*
2. *$\gamma_1 = (8/3)^2 d\omega^2$, $H_1 = 3/8 > 0$, and $H_2 > 0$ everywhere on $\partial \Omega_2$;*
3. *$\partial \Omega_2$ admits a smooth exterior $(E_2, G) \in \mathcal{A}_2^{\mathrm{imm}}(\gamma_2, H_2) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_2, H_2)$ with compactly supported $R_G \ge 0$, matching $g_A$ isometrically on an open collar neighborhood of $\partial \Omega_2$ (so $\Omega_2 \cup E_2$ is smooth, Type 1), and having $m_{\mathrm{ADM}}(E_2, G) = \mu \in (0, \varepsilon)$;*
4. *for every admissible class $\mathcal{A}$ satisfying $\mathcal{A}_2^{\mathrm{imm}} \cap \mathcal{A}_2^{\mathrm{std}} \subset \mathcal{A} \subset \mathcal{A}_3^{\mathrm{union}}$ (including Type 1, 2, and 3 versions of $\mathcal{A}^{\mathrm{imm}}$, $\mathcal{A}^{\mathrm{union}}$, $\mathcal{A}^0$, and $\mathcal{A}^{\mathrm{std}}$), both $\mathcal{A}(\gamma_1, H_1)$ and $\mathcal{A}(\gamma_2, H_2)$ are nonempty and (1.4) holds.*

**Corollary 1.** *For the Bartnik mass $m_B(\gamma, H)$ defined with exact matching ($j = 2$) and the exterior no-horizon condition (in any of the classes $\mathcal{A}_2^{\mathrm{std}}$, $\mathcal{A}_2^{0}$, $\mathcal{A}_2^{\mathrm{imm}}$, $\mathcal{A}_2^{\mathrm{union}}$, as well as $\mathcal{A}_2^{\mathrm{none}}$ via Theorem 2), the inequality $m_B(\gamma_1, H_1) \le m_B(\gamma_2, H_2)$ does not hold for every inclusion $\Omega_1 \subset \operatorname{int} \Omega_2$.*

**Remark 1.1 (Scope, conventions, and verification).**
(i) In the three catalog sources, [4, §1] fixes $E \cong \overline{\mathbb{R}^3 \setminus \overline{B}}$ and excludes immersed compact minimal surfaces surrounding the boundary; [2, Eq. (1.3)] defines $\mathcal{P}_{(\gamma, H)}^0$ as having "no horizons, i.e. immersed minimal 2-spheres, surrounding $\partial M$" (and uses $M \simeq \mathbb{R}^3 \setminus B$ in its discussion of extensions); [1, §5(iv)] excludes compact minimal surfaces surrounding $\partial M$ and explicitly notes that the resulting outermost minimal surface is a (possibly disconnected) union of stable embedded minimal two-spheres; and [3, §3.3, condition (A)] excludes closed minimal surfaces enclosing the Bartnik data. All of these are covered by $\mathcal{A}_2^{\mathrm{std}}$, $\mathcal{A}_2^0$, $\mathcal{A}_2^{\mathrm{imm}}$, and $\mathcal{A}_2^{\mathrm{union}}$. The sole literal reading not covered by Theorem 1 is when $b_1(E) > 0$ is allowed (for example $E \cong (\mathbb{R}^3 \setminus B^3) \# (S^2 \times S^1)$) and a *disconnected* union of minimal two-spheres (such as two tiny minimal spheres cutting both arms of a handle) is permitted to separate $\partial E$ from infinity while only a single connected immersed minimal two-sphere is excluded. Non-orientable, multi-ended, and non-smooth exteriors are likewise outside our standard class (1.1).
(ii) The constant $c(\eta) > 0$ in Theorem 1 is proved by explicit quantitative estimates combined with standard qualitative elliptic/Sobolev constants on fixed bounded domains; we do not compute a numerical value for $c(1)$.
(iii) In Theorem 3, the construction of the small-neck metric $g_B$, the two-annulus tube-restoration metric $G$, and the protruding sphere $\partial \Omega_2$ is adapted from [10] (Bo Chen, PC-11052, issue `#2882`, commit `0c61c1243798d3aaa396349573ea01ea52c70c9e`), where it was used on mass-$m$ Schwarzschild outside the horizon to disprove $m_B(\Sigma) = m$ for non-round spheres. Here we cap off the interior horizon smoothly to obtain a horizon-free ambient manifold, place $\Omega_1 = \{r \le 8/3\}$ strictly inside the base sphere at isotropic radius $7/4$, and give a complete, self-contained proof of every step. Note that in Theorem 3 we do not claim $E_2$ is free of *non-separating* closed minimal surfaces; Theorem 2 handles $\mathcal{A}_2^{\mathrm{none}}$.
(iv) The companion script `verify.py` checks all algebraic and differential-geometric identities (directly from 3D Christoffel symbols), all exact rational exponent inequalities and explicit barrier constants, deterministic test cases of Lemma 2.6, and all profile/quadrature bounds using exact arithmetic (`fractions.Fraction`, `sympy`) and 256-bit certified ball arithmetic (`python-flint` `arb`). It is not a formal proof-assistant verification of the analytic PDE, topological, or geometric-measure-theory arguments below.

### 1.3. Overview of the proof of Theorem 1

Suppose $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$ has very small ADM mass $m_{\mathrm{ADM}}(E, g_E) < \epsilon / (16\sqrt{\pi})$. We glue to $\partial E$ a fixed smooth rotationally symmetric three-ball $(F, g_F)$ with $R_{g_F} \ge 0$, boundary $(S^2, d\omega^2)$ of mean curvature $\eta_+ = (\eta + 2)/2 > \eta \ge H_E$, an interior minimal sphere at $t = -t_0$, and a strictly inner-trapped sphere ($H < 0$) at $t = -t_1 < -t_0$. Smoothing the corner across $\Sigma = \partial E$ (following Miao [6]) and flattening the end to a harmonically flat metric $g_k$ with $R_{g_k} \ge 0$ (strictly positive on a compact core) and $m_{\mathrm{ADM}}(g_k) \to m_{\mathrm{ADM}}(E, g_E)$, we minimize perimeter between $\{t \le -t_1\}$ and a large coordinate sphere $S_{R_E}$ to obtain a smooth outer-minimizing horizon $S_k = \partial \Omega_k$. By Bray's Riemannian Penrose inequality [7, Theorem 1], $|S_k|_{g_k} \le 16\pi m_{\mathrm{ADM}}(g_k)^2 \le \epsilon^2/4$.

If $S_k$ stays bounded away from $F$ inside $\operatorname{int}(E)$ as $k \to \infty$, it converges smoothly to a finite disjoint union of embedded minimal two-spheres in $\operatorname{int}(E)$ separating $\Sigma$ from infinity (a single sphere when $b_1(E) = 0$), contradicting admissibility. Otherwise, either $S_k$ dips strictly into $F$ (bounded away from $-t_0$ by the monotonicity formula), or $S_k$ converges to a limit $S_\infty \subset E$ touching $\Sigma$ at some point $p$. In the latter case, one-sided variations across $\Sigma$ and the strict jump $\eta_+ - H_E > 0$ show that $S_\infty$ is a smooth $g_E$-minimal graph $t = h(x) \ge 0$ near $p$, so $h(x) \le A |x - p|^2$. In either case, quadratic tangency makes the electrostatic capacity between a nearby parallel sphere $\Sigma_{-\rho} \subset F$ and $S_k$ diverge logarithmically as $\rho \to 0^+$. (When $b_1(E) > 0$, we cut $\Omega_k$ along non-separating minimal two-spheres using White's maximum principles [9], pass to a finite subtree of the resulting free-group cover, and cap extraneous boundary spheres with positive-scalar-curvature three-balls following Mantoulidis--Schoen [8] to reduce to $b_1(\Omega) = 0$ and a single minimal boundary sphere $S$ of area at most $\epsilon^2$.)

Theorem 2.1 rules out any such compact $(\Omega, g)$ for $\epsilon \le \epsilon_0(\eta)$. Using the harmonic capacitary potential $u$ between $\Sigma_{-\rho}$ and $S$, the Stern/Bray--Kazaras--Khuri--Stern (BKKS) level-set inequality [5] (together with $b_1(\Omega) = 0$, which forces every regular level set to be connected) yields both $\int |\nabla^2 u|^2 / v \, dV \le 28$ and $\int_S v^2 - \int_{\Sigma_{-\rho}} v_0^2 \le 2\pi$ (where $v = |\nabla u|$). Selecting a scale $\rho \le 8 H_* \epsilon^2$ with $C(\rho) \asymp 1/H_*$ and $\int_{\Sigma_0} v_0^2 \ge (H_* \rho L_0^2)^{-1}$ ($L_0 = \log(1/\rho)$), the gap region $W_\rho$ behaves like a thin sheet of thickness $\sim \rho$ over a patch of radius $r_1 \sim \sqrt{\rho}$. If the tangential metric of the level sets $\Sigma_t$ stayed comparable to that of $\Sigma_0$, then $\int |\nabla^2 u|^2 / v \, dV \approx \int_{\Sigma_0} |\nabla \log v_0|^2 \, dA_0$, which would contradict the logarithmic growth $\gtrsim L_0$ of the 2-capacity needed for $v_0$ to drop from $\sim (L_0^2 \rho)^{-1}$ on a ball of radius $r_0 = r_1 / L_0^3$ to $\sim (K \rho)^{-1}$ at radius $R = K r_1$ ($K = \rho^{-1/10000}$). To defeat arbitrary thin-ring shearing of $\Sigma_t$ inside $W_\rho$, on each "good" ball $B_d(p) \subset \Sigma_0$ we solve for three auxiliary $g$-harmonic functions $w_1, w_2, w_3$ (two dipoles and a localization potential) anchored on small balls inside $F$ below $\Sigma_0$ with homogeneous Neumann data on $S$. Their BKKS Hessian bounds $\int |\nabla^2 w_i|^2 / |\nabla w_i| \, dV \le C_0$ force them to be nearly Neumann on $B_d(p)$ (hence close to explicit flat reference dipoles), force $(w_1, w_2)$ to give bi-Lipschitz coordinates on a good open subset $U_t$ of a chosen slice $\Sigma_{t_0}$, and bound the perimeter of $\partial U_t$ by $C d N$ with $N \sim \sqrt{d/\rho} \approx \rho^{-1/4}$. Because the typical vertical jump of $\log v$ along gradient-flow lines of $u$ is $\delta_{\mathrm{jump}} = \rho^{7/20} \ll N^{-1}$, a 1D greedy jump lemma transfers the slice Dirichlet energy of $\log v$ back to a local median-oscillation bound on $\Sigma_0$ for $\log \max(v_0, M)$. Summing over a finitely colored grid (using pairwise disjointness of $\{w_{3, p_j} > 1/2\}$ for $3d$-separated centers) yields a uniformly bounded Dirichlet energy for a piecewise-linear interpolant, contradicting the radial 2-capacity lower bound $\frac{\pi}{80000} L_0$ for small $\epsilon$.

---

## 2. The fill-in ball, the core compact theorem, and preliminary lemmas

### 2.1. Smooth step function and radial quadrature

Define the standard smooth symmetric transition function $\chi : \mathbb{R} \to [0, 1]$ by
$$
\chi(v) := \frac{1}{Z_\chi} \int_{-\infty}^v \varphi_0(\tau) \, d\tau, \qquad
\varphi_0(\tau) := \begin{cases} \exp\bigl(-\frac{1}{\tau(1-\tau)}\bigr), & 0 < \tau < 1, \\ 0, & \tau \le 0 \text{ or } \tau \ge 1, \end{cases}
\tag{2.1}
$$
where $Z_\chi := \int_0^1 \varphi_0(\tau) \, d\tau > 0$. Then $\chi \in C^\infty(\mathbb{R})$, $\chi \equiv 0$ on $(-\infty, 0]$, $\chi \equiv 1$ on $[1, \infty)$, $\chi' > 0$ on $(0, 1)$, and because $\varphi_0(1 - \tau) = \varphi_0(\tau)$, we have $\chi(1 - v) = 1 - \chi(v)$, $\chi(1/2) = 1/2$, and $\int_0^1 \chi(v) \, dv = 1/2$. On $(0, 1)$,
$$
\frac{\chi''(v)}{\chi'(v)} = \frac{1 - 2v}{v^2(1 - v)^2},
\tag{2.2}
$$
so $\chi'' \ge 0$ on $(0, 1/2]$, $\chi'' \le 0$ on $[1/2, 1)$, and $\lim_{v \to 0^+} \chi''(v)/\chi'(v) = +\infty$.

**Lemma 2.1 (Radial quadrature).**
*Let $\kappa \in C^\infty([0, \infty))$, $r_0 > 0$, $s_0 \in \mathbb{R}$, and $h_0 \in \mathbb{R}$. Define smooth functions $h, \varrho, s : [0, \infty) \to \mathbb{R}$ by*
$$
h(u) = h_0 + \frac{1}{2} \int_0^u \kappa(\tau) \, d\tau, \qquad
\varrho(u) = r_0 \exp\!\left(\int_0^u \tanh h(\tau) \, d\tau\right), \qquad
s(u) = s_0 + \int_0^u \varrho(\tau) \, d\tau.
\tag{2.3}
$$
*Then $\varrho(u) > 0$ and $ds/du = \varrho(u) > 0$ on $[0, \infty)$, so $u \mapsto s(u)$ is a smooth strictly increasing diffeomorphism onto $[s_0, s_\infty)$ where $s_\infty = \lim_{u \to \infty} s(u)$. Writing $\varrho$ as a function of $s$, primes for $d/ds$, $w := \varrho' = \tanh h \in (-1, 1)$, $b := \varrho'/\varrho$, and $Q := \varrho^{-2} - 3b^2 - 2b'$, the warped-product metric $ds^2 + \varrho(s)^2 d\omega^2$ has scalar curvature $2Q$, and*
$$
\varrho'' = \frac{\kappa}{2\varrho}(1 - w^2), \qquad
Q = \frac{(1 - \kappa)(1 - w^2)}{\varrho^2}, \qquad
\frac{d}{ds}\!\left(\frac{\varrho(1 - w^2)}{2}\right) = \frac{w(1 - \kappa)(1 - w^2)}{2}.
\tag{2.4}
$$

*Proof.* Since $\varrho > 0$, the chain rule gives $\varrho' = \varrho^{-1} (d\varrho/du) = \tanh h = w$ and $\varrho'' = \varrho^{-1} (dw/du) = \varrho^{-1} (1 - w^2) (dh/du) = \frac{\kappa}{2\varrho}(1 - w^2)$. Next, $b' = \varrho''/\varrho - w^2/\varrho^2$, so
$$
Q = \frac{1}{\varrho^2} - \frac{3w^2}{\varrho^2} - \frac{2\varrho''}{\varrho} + \frac{2w^2}{\varrho^2} = \frac{1 - w^2 - 2\varrho \varrho''}{\varrho^2} = \frac{(1 - \kappa)(1 - w^2)}{\varrho^2}.
$$
Differentiating $\frac{1}{2}\varrho(1 - w^2)$ gives $\frac{1}{2}w(1 - w^2) - \varrho w \varrho'' = \frac{1}{2}w(1 - \kappa)(1 - w^2)$. Finally, for $ds^2 + \varrho(s)^2 d\omega^2$, the slices $\{s = \text{const}\}$ have Gauss curvature $K = \varrho^{-2}$, second fundamental form $II = b \, (\varrho^2 d\omega^2)$, $|II|^2 = 2b^2$, and $H = 2b$, so the Fermi-collar scalar curvature identity $R = 2K - |II|^2 - H^2 - 2\partial_s H$ (derived in Lemma 4.1 and verified directly from Christoffel symbols in `verify.py`) yields $R = 2\varrho^{-2} - 2b^2 - 4b^2 - 4b' = 2Q$. $\square$

### 2.2. The explicit fill-in ball $(F, g_F)$

**Lemma 2.2 (Fill-in ball).**
*For every $\eta \in (0, 2)$, set $\eta_+ := \frac{\eta + 2}{2} \in (\max(\eta, 1), 2)$, $f_0 := 1 - \frac{\eta_+^2}{4} \in (0, 1)$, and $H_* := \frac{2}{f_0} > 2$. There exist a smooth compact Riemannian three-ball $(F, g_F) \cong \overline{B^3}$, numbers $0 < t_0 < t_1 < t_{\mathrm{orig}}$, and a smooth function $f : (-t_{\mathrm{orig}}, 0] \to (0, \infty)$ such that $F \setminus \{o\} \cong S^2 \times (-t_{\mathrm{orig}}, 0]$ with $g_F = dt^2 + f(t)^2 d\omega^2$ (where $o$ is the center, and $g_F$ is isometric to a geodesic ball of a round three-sphere on a neighborhood of $o$), and:*
1. *$R_{g_F} \ge 0$ everywhere on $F$;*
2. *$f(0) = 1$ and $f'(0) = \eta_+/2$, so $\partial F = \{t = 0\}$ is isometric to $(S^2, d\omega^2)$ with outward mean curvature $H_F(0) = \eta_+ > \eta$;*
3. *$t_0 = f_0 \operatorname{arctanh}(\eta_+/2) + \eta_+/2 > 1/2$, $f(-t_0) = f_0$, $f'(-t_0) = 0$, and on $[-t_0, 0]$ we have $f(t) \in [f_0, 1]$, $f'(t) = \sqrt{1 - f_0/f(t)}$, and $0 \le H_F(t) = 2f'(t)/f(t) \le \frac{4}{3\sqrt{3}\, f_0} < \frac{1}{f_0} = \frac{H_*}{2}$;*
4. *on $[-t_1, -t_0)$, $f'(t) < 0$ strictly, so $H_F(t) = 2f'(t)/f(t) < 0$ strictly (with respect to $+\partial_t$).*

*Proof.* On $s \in [0, 2\pi/3]$, set $\tilde f(s) := \sin s$; the metric $ds^2 + \sin^2 s \, d\omega^2$ extends smoothly across $s = 0$ as a geodesic ball in the unit round three-sphere $S^3$ (with $R = 6 > 0$). At $s_0 = 2\pi/3$, we have $\tilde f(s_0) = \sqrt{3}/2$ and $\tilde f'(s_0) = -1/2$. Apply Lemma 2.1 with $r_0 = \sqrt{3}/2$, $s_0 = 2\pi/3$, $h_0 = \operatorname{arctanh}(-1/2) = -\frac{1}{2}\log 3$, and $\kappa_F(u) := -2 + 3\chi(u)$ (using (2.1)) to define $\tilde f(s) := \varrho(u(s))$ for $s \ge 2\pi/3$. Notice that on $(0, 2\pi/3]$, $\sin s$ satisfies $(\sin s)'' = -\sin s = \frac{-2}{2\sin s}(1 - \cos^2 s)$, matching the first equation of (2.4) for $\kappa \equiv -2$. Since $\kappa_F(u) + 2 = 3\chi(u)$ vanishes to all orders at $u = 0$, all derivatives of $\tilde f$ from the left and right agree at $s = 2\pi/3$ by induction on the ODE $\tilde f'' = \frac{\kappa_F}{2\tilde f}(1 - (\tilde f')^2)$. Thus $\tilde f$ is smooth on $(0, s_\infty)$. Because $\kappa_F \le 1$ everywhere, (2.4) gives $R = 2Q \ge 0$ everywhere.

Since $\int_0^1 \chi = 1/2$, we have $\int_0^1 \kappa_F = -2 + 3/2 = -1/2$, so (2.3) gives
$$
h(1) = -\frac{1}{2}\log 3 - \frac{1}{4} < 0.
$$
For $u \ge 1$, $\kappa_F(u) \equiv 1$, hence $h(u) = \frac{1}{2}(u - u_0)$ with $u_0 := \frac{3}{2} + \log 3 > 1$. In particular, $h(u) < 0$ on $[1, u_0)$, $h(u_0) = 0$, and $h(u) > 0$ on $(u_0, \infty)$. Put $\tilde f_0 := \varrho(u_0) > 0$. Integrating $\frac{d}{du}\log \varrho = \tanh\bigl(\frac{u - u_0}{2}\bigr)$ for $u \ge 1$ yields $\varrho(u) = \tilde f_0 \cosh^2\bigl(\frac{u - u_0}{2}\bigr)$, so $\varrho(u)(1 - w(u)^2) = \tilde f_0$.

Set $h_e := \operatorname{arctanh}(\eta_+/2) > 0$ and $u_{\mathrm{end}} := u_0 + 2h_e > u_0$. At $u_{\mathrm{end}}$, $w(u_{\mathrm{end}}) = \tanh h_e = \eta_+/2$ and $\Lambda_F := \varrho(u_{\mathrm{end}}) = \tilde f_0 / (1 - \eta_+^2/4) = \tilde f_0 / f_0 > 0$. Rescale by setting $t := (s - s(u_{\mathrm{end}}))/\Lambda_F$, $f(t) := \tilde f(s)/\Lambda_F$, $t_{\mathrm{orig}} := s(u_{\mathrm{end}})/\Lambda_F$, $t_1 := (s(u_{\mathrm{end}}) - s(1))/\Lambda_F$, and $t_0 := (s(u_{\mathrm{end}}) - s(u_0))/\Lambda_F$. Then $g_F = \Lambda_F^{-2}(ds^2 + \tilde f(s)^2 d\omega^2) = dt^2 + f(t)^2 d\omega^2$ is smooth on the closed three-ball $F = \{0 \le s \le s(u_{\mathrm{end}})\}$ with $R_{g_F} \ge 0$, $f(0) = 1$, $f'(0) = w(u_{\mathrm{end}}) = \eta_+/2$, $f(-t_0) = f_0$, and $f'(-t_0) = 0$. Moreover,
$$
t_0 = \frac{\tilde f_0}{\Lambda_F} \int_0^{2h_e} \cosh^2(v/2) \, dv = f_0 \left(h_e + \frac{1}{2}\sinh(2h_e)\right) = f_0 h_e + f_0 \frac{\tanh h_e}{1 - \tanh^2 h_e} = f_0 \operatorname{arctanh}(\eta_+/2) + \frac{\eta_+}{2} > \frac{1}{2},
$$
since $\eta_+ > 1$. On $[-t_0, 0]$, $w \ge 0$ and $f(1 - w^2) = f_0$, so $f' = \sqrt{1 - f_0/f}$ and $f \in [f_0, 1]$. Writing $q := f_0/f \in (0, 1]$, the algebraic identity
$$
\frac{16}{27} - 4q^2(1 - q) = \frac{4}{27}(3q - 2)^2(3q + 1) \ge 0
$$
gives $H_F(t)^2 = \frac{4}{f_0^2} q^2(1 - q) \le \frac{16}{27 f_0^2} < \frac{1}{f_0^2}$. Finally, on $[-t_1, -t_0)$, $u \in [1, u_0)$, so $f'(t) = \tanh h(u) < 0$. $\square$

### 2.3. Statement of the core compact theorem

Fix $\eta \in (0, 2)$ and the fill-in ball $(F, g_F)$ of Lemma 2.2, together with $f_0$, $H_* = 2/f_0$, $t_0$, and $\rho_{\max} := \min\bigl(t_0/8, 1/(2H_*)\bigr)$. For $t_{\mathrm{top}} \in [-t_0/4, 0)$, write $F_{\mathrm{top}} := F \setminus \{t > t_{\mathrm{top}}\}$ and $\Sigma_{\mathrm{top}} := \partial F_{\mathrm{top}} = \{t = t_{\mathrm{top}}\}$. Notice that $t_{\mathrm{top}} - t_0/2 \ge -3t_0/4 > -t_0$, so in $(F, g_F)$ the inward normal exponential map from $\Sigma_{\mathrm{top}}$ is a smooth diffeomorphism onto $S^2 \times [t_{\mathrm{top}} - t_0/2, t_{\mathrm{top}}]$ with uniformly bounded geometry independent of $t_{\mathrm{top}} \in [-t_0/4, 0)$.

Consequently, there exists $\tau_0 = \tau_0(\eta) \in (0, 1/10)$ such that whenever $g$ is a smooth Riemannian metric on $F_{\mathrm{top}}$ satisfying $\|g - g_F\|_{C^7(F_{\mathrm{top}}, g_F)} \le \tau_0$:
- the inward unit-speed $g$-normal exponential map $\mathcal{E} : \Sigma_{\mathrm{top}} \times [0, t_0/2] \to F_{\mathrm{top}}$ is a smooth embedding onto a collar neighborhood of $\Sigma_{\mathrm{top}}$ in $F_{\mathrm{top}}$, in which $g = d\tilde z^2 + h_{\tilde z}$ ($\tilde z \in [0, t_0/2]$, $\tilde z = 0$ on $\Sigma_{\mathrm{top}}$), and $h_{\tilde z}$ is uniformly close in $C^5$ (depending only on $\eta$) to $f(t_{\mathrm{top}} - \tilde z)^2 d\omega^2$;
- for every $\tilde z \in [0, t_0/2]$, the smooth two-sphere $\Sigma_{-\tilde z} := \mathcal{E}(\Sigma_{\mathrm{top}} \times \{\tilde z\})$ bounds a smooth closed three-ball $F_{-\tilde z} := F_{\mathrm{top}} \setminus \mathcal{E}(\Sigma_{\mathrm{top}} \times [0, \tilde z))$, satisfies $\frac{1}{2} f_0^2 d\omega^2 \le h_{\tilde z} \le 2 d\omega^2$, has injectivity radius at least $f_0/2$, and has mean curvature (with respect to $-\partial_{\tilde z}$, pointing toward $\Sigma_{\mathrm{top}}$) satisfying $|H_{\Sigma_{-\tilde z}}| \le H_*$ (since $0 \le H_F \le H_*/2$ on $[-t_0, 0]$);
- along every $g_F$-coordinate ray $(x, t)$ near $\Sigma_{\mathrm{top}}$, for every $\rho \in (0, \rho_{\max}]$, the sphere $\Sigma_{-\rho}$ is contained in $\{t_{\mathrm{top}} - \frac{6}{5}\rho \le t \le t_{\mathrm{top}} - \frac{4}{5}\rho\}$.

Given a smooth compact connected orientable three-manifold $(\Omega, g)$ with boundary $\partial \Omega = S$ and $F_{\mathrm{top}} \subset \operatorname{int}(\Omega)$ as above, for each $\rho \in (0, t_0/4)$ set $W_\rho := \Omega \setminus \operatorname{int}(F_{-\rho})$, so $\partial W_\rho = \Sigma_{-\rho} \sqcup S$. Let $u_\rho \in C^\infty(W_\rho)$ be the unique $g$-harmonic function with $u_\rho = 0$ on $\Sigma_{-\rho}$ and $u_\rho = 1$ on $S$, and define the capacity
$$
C(\rho) := \int_{W_\rho} |\nabla_g u_\rho|_g^2 \, dV_g.
\tag{2.5}
$$

**Theorem 2.1 (Core compact nonexistence theorem).**
*For every $\eta \in (0, 2)$, with $(F, g_F)$, $H_*$, $\rho_{\max}$, and $\tau_0(\eta)$ as above, there exists $\epsilon_0 = \epsilon_0(\eta) > 0$ such that no smooth compact connected orientable Riemannian three-manifold $(\Omega, g)$ satisfies all of the following:*
1. *$R_g \ge 0$ on $\Omega$, $b_1(\Omega) = 0$, and $\partial \Omega = S$ is a single smooth two-sphere with outward mean curvature $H_S \ge 0$ (with respect to the unit normal pointing out of $\Omega$) and area $|S|_g \le \epsilon^2$ for some $\epsilon \in (0, \epsilon_0]$;*
2. *for some $t_{\mathrm{top}} \in [-t_0/4, 0)$, $F_{\mathrm{top}}$ is smoothly embedded in $\operatorname{int}(\Omega)$ and $\|g - g_F\|_{C^7(F_{\mathrm{top}}, g_F)} \le \tau_0(\eta)$;*
3. *there exists $\rho_{\mathrm{in}} \in (0, \rho_{\max})$ such that $C(\rho_{\mathrm{in}}) \ge 1/H_*$.*

### 2.4. Preliminary topological, geometric, and analytic lemmas

**Lemma 2.3 (Separation and connectedness of harmonic level sets).**
*(a) Let $X$ be a closed, connected, orientable smooth three-manifold with $b_1(X) = 0$. Every closed, connected, embedded, orientable smooth surface $\widehat C \subset X$ separates $X$ into exactly two connected open subsets, each containing one side of a tubular neighborhood of $\widehat C$. Consequently, if $Z = \bigsqcup_{j=1}^m C_j \subset X$ is a finite disjoint union of such surfaces separating two connected subsets $A, B \subset X \setminus Z$, then at least one single component $C_j$ separates $A$ from $B$ in $X$.*

*(b) Let $(\Omega, g)$ be a smooth compact connected orientable Riemannian three-manifold with $b_1(\Omega) = 0$ and $\partial \Omega = S \cong S^2$.*
- *(i) If $B_0 \subset \operatorname{int}(\Omega)$ is a smooth closed three-ball and $u \in C^\infty(\Omega \setminus \operatorname{int} B_0)$ is $g$-harmonic with $u = 0$ on $\partial B_0$ and $u = 1$ on $S$, then for every regular value $t \in (0, 1)$ of $u$, the level set $\Sigma_t = u^{-1}(t)$ is a nonempty, closed, connected, orientable smooth surface in $\operatorname{int}(\Omega \setminus B_0)$, so $\chi(\Sigma_t) \le 2$.*
- *(ii) If $B_1, B_2 \subset \operatorname{int}(\Omega)$ are pairwise disjoint smooth closed three-balls and $w \in C^\infty(\Omega \setminus (\operatorname{int} B_1 \cup \operatorname{int} B_2))$ is $g$-harmonic with $w = 1$ on $\partial B_1$, $w = 0$ on $\partial B_2$, and $\partial_\upsilon w = 0$ on $S$ (where $\upsilon$ is the outward unit normal to $S$), then $0 < w < 1$ away from $\partial B_1 \cup \partial B_2$, $|\nabla w| > 0$ on $\partial B_1 \cup \partial B_2$, and for every regular value $t \in (0, 1)$ of $w$, the level set $\Sigma_t = w^{-1}(t)$ is a nonempty, compact, connected, orientable smooth surface properly embedded in $\Omega \setminus (B_1 \cup B_2)$ with $\partial \Sigma_t = \Sigma_t \cap S$ meeting $S$ orthogonally, so $\chi(\Sigma_t) \le 2$.*

*Proof.* (a) Since both $X$ and $\widehat C$ are orientable, $\widehat C$ is two-sided and admits an open tubular neighborhood $N \cong \widehat C \times (-1, 1)$ with $\widehat C = \widehat C \times \{0\}$. The reduced Mayer--Vietoris sequence with $\mathbb{Q}$-coefficients for $X = (X \setminus \widehat C) \cup N$, whose overlap $N \setminus \widehat C \simeq \widehat C \times \{-1, 1\}$ has two components, gives
$$
0 = H_1(X; \mathbb{Q}) \to \widetilde H_0(N \setminus \widehat C; \mathbb{Q}) \to \widetilde H_0(X \setminus \widehat C; \mathbb{Q}) \oplus \widetilde H_0(N; \mathbb{Q}) \to \widetilde H_0(X; \mathbb{Q}) = 0.
$$
Since $\widetilde H_0(N; \mathbb{Q}) = 0$ and $\widetilde H_0(N \setminus \widehat C; \mathbb{Q}) \cong \mathbb{Q}$, we obtain $\widetilde H_0(X \setminus \widehat C; \mathbb{Q}) \cong \mathbb{Q}$, and the map is an isomorphism, so $X \setminus \widehat C$ has exactly two connected components and the two sides $\widehat C \times (-1, 0)$ and $\widehat C \times (0, 1)$ lie in distinct components. (Notice that torsion in $H_1(X; \mathbb{Z})$ plays no role.) For the second claim, suppose for contradiction that no $C_j$ separates $A$ from $B$. For each $j$, write $X \setminus C_j = U_j \sqcup V_j$ with $A \cup B \subset U_j$. We prove by induction on $m$ that $U := \bigcap_{j=1}^m U_j$ is connected (and since $U \subset X \setminus Z$ contains $A \cup B$, this yields a contradiction). For $m = 1$ this holds. For $m \ge 2$, choose $C_k$ with $V_k$ minimal under inclusion among $\{V_1, \dots, V_m\}$ (for any $i \neq j$, since $C_i$ is connected and disjoint from $C_j$, either $C_i \subset V_j$ — giving $V_i \subset V_j$ because $A \subset U_i \cap U_j$ — or $C_i \subset U_j$, giving either $V_j \subset V_i$ or $\overline{V_i} \cap \overline{V_j} = \emptyset$). By minimality, $\overline{V_k}$ is disjoint from $C_j$ for all $j \neq k$; if $V_k \subset V_j$ for some $j \neq k$, then $U_j \subset U_k$ and we drop $C_k$. Otherwise $\overline{V_k} \subset U' := \bigcap_{j \neq k} U_j$. By the induction hypothesis $U'$ is connected; any path in $U'$ between two points of $U' \setminus \overline{V_k}$ that enters $\overline{V_k}$ can be rerouted between its first entry and last exit along the connected collar side of $C_k$ in $U' \setminus \overline{V_k}$. Thus $U = U' \setminus \overline{V_k}$ is connected.

(b) Cap $S$ with a smooth closed three-ball $B_S$ to form a closed connected orientable three-manifold $\widehat \Omega = \Omega \cup_S B_S$. By Mayer--Vietoris (since $H_1(S^2; \mathbb{Q}) = H_1(B_S; \mathbb{Q}) = \widetilde H_0(S^2; \mathbb{Q}) = 0$), $b_1(\widehat \Omega) = b_1(\Omega) = 0$.

We prove (ii) first. Let $M := \Omega \setminus (\operatorname{int} B_1 \cup \operatorname{int} B_2)$; $M$ is connected (removing disjoint balls from a connected three-manifold preserves connectedness). Since $w$ is nonconstant, the strong maximum principle rules out interior extrema in $(0, 1)^c$, and the Hopf boundary point lemma rules out extrema on $S$ (since $\partial_\upsilon w = 0$ on $S$). Hence $0 < w < 1$ on $M \setminus (\partial B_1 \cup \partial B_2)$, and the Hopf lemma gives $|\nabla w| > 0$ on $\partial B_1 \cup \partial B_2$. Let $t \in (0, 1)$ be a regular value of $w$ on $M$ (so $|\nabla w| > 0$ everywhere on $\Sigma_t$). Along $S$, $\partial_\upsilon w = 0$ implies $|\nabla_S(w|_S)| = |\nabla w| > 0$ on $\Sigma_t \cap S$, so $t$ is also a regular value of $w|_S$. Thus $\Sigma_t$ is a nonempty (by connectedness of $M$), compact, smooth, properly embedded surface in $M$ disjoint from $\partial B_1 \cup \partial B_2$, with $\partial \Sigma_t = \Sigma_t \cap S$ meeting $S$ orthogonally, and oriented by the unit normal $\nabla w / |\nabla w|$.

For any connected component $C$ of $\Sigma_t$, the boundary $\partial C$ is a finite (possibly empty) disjoint union of smooth simple closed curves $\gamma_1, \dots, \gamma_\ell$ in $S$. Fix $q_* \in S \setminus \partial C$ and identify $S \setminus \{q_*\} \cong \mathbb{R}^2$; by the smooth Jordan--Schönflies theorem, each $\gamma_a$ bounds a smooth closed disk $D_a \subset S \setminus \{q_*\}$, and any two such disks are either disjoint or strictly nested. Pushing the interiors of $D_1, \dots, D_\ell$ radially into a collar $S \times [0, 1/2) \subset B_S$ with depth strictly increasing with the number of disks $D_b$ strictly contained in $D_a$ (so innermost disks are shallowest and outermost disks are deepest, and smoothing orthogonally along $\partial C$), we obtain pairwise disjoint smooth properly embedded disks $\widetilde D_a \subset B_S$ with $\partial \widetilde D_a = \gamma_a$ such that $\widehat C := C \cup \bigcup_{a=1}^\ell \widetilde D_a$ is a closed, connected, embedded, orientable smooth surface in $\widehat \Omega$ with $\widehat C \cap \Omega = C$. By (a), $\widehat \Omega \setminus \widehat C = \widehat V_1 \sqcup \widehat V_2$, with each $\widehat V_i$ containing one side of $C$. Set $V_i := \widehat V_i \cap \Omega$; then $\Omega \setminus C = V_1 \sqcup V_2$ are disjoint nonempty open subsets of $\Omega$ (each containing one side of $C \cap \operatorname{int} \Omega$), and $\overline{V_i}$ is a compact domain with piecewise-smooth boundary (smooth pieces in $C$ and $S$ meeting orthogonally along $\partial C$).

If, say, $V_1$ contained neither $B_1$ nor $B_2$, then $w$ would be smooth and harmonic on $\overline{V_1}$ with $w = t$ on $C$ and $\partial_\upsilon w = 0$ on $\partial V_1 \cap S$, so the divergence theorem yields $\int_{V_1} |\nabla w|^2 \, dV_g = \int_{\partial V_1} (w - t) \partial_\upsilon w \, dA_g = 0$. Since $V_1$ contains a nonempty open one-sided collar of $C \cap \operatorname{int} \Omega$, this contradicts $|\nabla w| > 0$ on $C$. Hence, after relabeling, $B_1 \subset V_1$ and $B_2 \subset V_2$.

Suppose $C^{(1)}$ and $C^{(2)}$ are two distinct connected components of $\Sigma_t$, yielding decompositions $\Omega \setminus C^{(k)} = V_1^{(k)} \sqcup V_2^{(k)}$ with $B_1 \subset V_1^{(k)}$ and $B_2 \subset V_2^{(k)}$ ($k = 1, 2$). Since $C^{(2)}$ is connected and disjoint from $C^{(1)}$, without loss of generality $C^{(2)} \subset V_1^{(1)}$ (otherwise swap the roles of $B_1$ and $B_2$). Set $U := V_1^{(1)} \cap V_2^{(2)}$. Then $U$ is disjoint from $B_1 \cup B_2$, is nonempty because $V_1^{(1)}$ is open around $C^{(2)}$ and $V_2^{(2)}$ contains one side of $C^{(2)}$, and has piecewise-smooth boundary contained in $C^{(1)} \cup C^{(2)} \cup S$ (with $C^{(1)}, C^{(2)}$ disjoint and orthogonal to $S$). Again $\int_U |\nabla w|^2 \, dV_g = \int_{\partial U} (w - t)\partial_\upsilon w \, dA_g = 0$, contradicting $|\nabla w| > 0$ on $C^{(2)}$. Therefore $\Sigma_t$ is connected. A compact connected orientable surface of genus $g_\Sigma \ge 0$ with $b_\Sigma \ge 0$ boundary components satisfies $\chi(\Sigma_t) = 2 - 2g_\Sigma - b_\Sigma \le 2$.

Case (i) is identical and simpler: every component $C$ of $u^{-1}(t)$ already satisfies $\partial C = \emptyset$ and lies in $\operatorname{int}(\Omega \setminus B_0)$, so (a) applies directly to $C \subset \widehat \Omega$ with $B_S$ and $B_0$ playing the roles of $B_1$ and $B_2$. $\square$

*(In particular, for any $(E, g_E) \in \mathcal{P}_3(\gamma, H)$ with $b_1(E) = 0$, capping $\partial E \cong S^2$ with a ball $B_0$ and replacing the end $\{|x| \ge R\}$ with a ball $B_\infty$ gives a closed connected orientable three-manifold $X$ with $b_1(X) = 0$, so Lemma 2.3(a) proves that $\mathcal{A}_j^0(\gamma, H) \subset \mathcal{A}_j^{\mathrm{union}}(\gamma, H)$.)*

**Lemma 2.4 (Stern--BKKS level-set inequalities; cf. [5, Lemma 4.1 and Proposition 4.2]).**
*Let $(M, g)$ be a smooth compact connected orientable Riemannian three-manifold with $R_g \ge 0$ and boundary $\partial M = P_1 \sqcup P_0 \sqcup P_+$ (a disjoint union of closed smooth surfaces, with $P_0, P_+$ nonempty and $P_1$ possibly empty). Let $\upsilon$ be the outward unit normal to $\partial M$, and assume $H_{P_1} \ge 0$ (with respect to $\upsilon$). Let $w \in C^\infty(M)$ be $g$-harmonic with $w = 0$ on $P_0$, $w = 1$ on $P_+$, and $\partial_\upsilon w = 0$ on $P_1$, and assume every regular level set $\Sigma_t = w^{-1}(t)$ ($t \in (0, 1)$) satisfies $\chi(\Sigma_t) \le 2$. Write $v := |\nabla_g w|_g$. Then:*
$$
\int_{M \cap \{v > 0\}} \frac{|\nabla_g^2 w|_g^2}{2v} \, dV_g \le 4\pi + \int_{P_0 \cup P_+} \partial_\upsilon v \, dA_g.
\tag{2.6}
$$
*Moreover, when $P_1 = \emptyset$ and $H_{P_+} \ge 0$ (with respect to $\upsilon$), we also have*
$$
\int_{P_+} v^2 \, dA_g - \int_{P_0} v^2 \, dA_g \le 2\pi.
\tag{2.7}
$$
*On $P_0$ and $P_+$, one has $\partial_\upsilon v = -H_{\partial M, \upsilon} v$ (equivalently, $\partial_\upsilon v = +H_{P_0, -\upsilon} v$ on $P_0$ and $\partial_\upsilon v = -H_{P_+, \upsilon} v$ on $P_+$).*

*Proof.* We give the short self-contained proof following [5, Lemma 4.1 and Proposition 4.2], explicitly placing the endpoint values $\{0, 1\}$ in the excluded open set $\mathcal{A}$ so that $\Sigma_t \cap (P_0 \cup P_+) = \emptyset$ for all $t \in \mathcal{B}$ (and $v > 0$ on $P_0 \cup P_+$ by the Hopf lemma, since $0 < w < 1$ on $M \setminus (P_0 \cup P_+)$).

At any point where $v > 0$, set $\nu := \nabla w / v$ and choose a local orthonormal frame $\{e_1, e_2, \nu\}$. The level set $\Sigma$ has $II(e_a, e_b) = v^{-1} \nabla^2 w(e_a, e_b)$ and, since $\Delta_g w = 0$, $H_{\Sigma, \nu} = -v^{-1} \nabla^2 w(\nu, \nu) = -v^{-1} \partial_\nu v$. (On $P_+$, $\upsilon = \nu$, so $\partial_\upsilon v = -H_{P_+, \upsilon} v$; on $P_0$, $\upsilon = -\nu$, so $\partial_\upsilon v = -\partial_\nu v = H_{P_0, \nu} v = -H_{P_0, \upsilon} v$.) Since $\nabla v = \nabla^2 w(\nu, \cdot)$, we have $|\nabla v|^2 = \sum_{a=1}^2 (\nabla^2 w(e_a, \nu))^2 + (\nabla^2 w(\nu, \nu))^2$, and therefore
$$
|II|^2 - H_{\Sigma, \nu}^2 = v^{-2}\bigl(|\nabla^2 w|^2 - 2|\nabla v|^2\bigr).
$$
Combining this with the traced Gauss equation $R_g - 2\operatorname{Ric}(\nu, \nu) = 2K_\Sigma + |II|^2 - H_{\Sigma, \nu}^2$ gives $\operatorname{Ric}(\nabla w, \nabla w) = \frac{1}{2} v^2 (R_g - 2K_\Sigma) + |\nabla v|^2 - \frac{1}{2}|\nabla^2 w|^2$.

For $\varepsilon > 0$, set $\phi := \sqrt{v^2 + \varepsilon} \in C^\infty(M)$. By Bochner's identity $\frac{1}{2}\Delta_g(v^2) = |\nabla^2 w|^2 + \operatorname{Ric}(\nabla w, \nabla w)$,
$$
\Delta_g \phi = \phi^{-1}\!\left(|\nabla^2 w|^2 + \operatorname{Ric}(\nabla w, \nabla w) - \frac{|\nabla(v^2)|^2}{4\phi^2}\right).
$$
Since $|\nabla(v^2)| = 2|\nabla^2 w(\nabla w, \cdot)| \le 2 v |\nabla^2 w| \le 2 \phi |\nabla^2 w|$ everywhere on $M$, we have $\Delta_g \phi \ge \phi^{-1}\operatorname{Ric}(\nabla w, \nabla w) \ge -C_M v$ everywhere on $M$ for a constant $C_M$ depending only on $(M, g)$. At points where $v > 0$, $|\nabla(v^2)|^2 = 4 v^2 |\nabla v|^2$, and substituting the Gauss--Bochner identity above together with $R_g \ge 0$ yields
$$
\Delta_g \phi = \frac{1}{2}\phi^{-1}\bigl(|\nabla^2 w|^2 + v^2(R_g - 2K_\Sigma)\bigr) + \frac{\varepsilon}{\phi^3}|\nabla v|^2 \ge \frac{1}{2}\phi^{-1}|\nabla^2 w|^2 - \phi^{-1} v^2 K_\Sigma.
$$

Let $\mathcal{C} \subset [0, 1]$ be the compact set consisting of $\{0, 1\}$ and all critical values of $w$ on $M$ (including critical points on $P_1$). By Sard's theorem (applied to $w|_{\operatorname{int} M}$ and to $w|_{P_1}$, noting $|\nabla_{P_1}(w|_{P_1})| = v$ on $P_1$), $|\mathcal{C}| = 0$. Let $\mathcal{A} \subset [0, 1]$ be any relatively open set containing $\mathcal{C}$, and set $\mathcal{B} := [0, 1] \setminus \mathcal{A}$, a compact subset of $(0, 1)$ consisting solely of regular values.

For (2.6), integrate $\Delta_g \phi$ over $M$ and apply the coarea formula (with Jacobian $v$) on $w^{-1}(\mathcal{A})$ and $w^{-1}(\mathcal{B})$:
$$
\int_{\mathcal{B}} \int_{\Sigma_t} \frac{v}{\phi}\!\left(\frac{|\nabla^2 w|^2}{2v^2} - K_{\Sigma_t}\right) dA \, dt
\le \int_{P_0 \cup P_+} \partial_\upsilon \phi \, dA + \int_{P_1} \partial_\upsilon \phi \, dA + C_M \int_{\mathcal{A}} \mathcal{H}^2(\Sigma_t) \, dt.
$$
Along $P_1$, $\langle \nabla w, \upsilon \rangle \equiv 0$, so $\nabla w \in TP_1$ and symmetry of $\nabla^2 w$ gives $\partial_\upsilon \phi = \phi^{-1}\langle \nabla_{\nabla w}\nabla w, \upsilon \rangle = -\phi^{-1}\langle \nabla w, \nabla_{\nabla w}\upsilon \rangle$. Hence $|\partial_\upsilon \phi| \le \|II_{P_1}\|_\infty v$ everywhere on $P_1$. Where $v > 0$ on $P_1$, let $\tau$ be a unit tangent to $\partial \Sigma_t = \Sigma_t \cap P_1$; since $\upsilon$ is the outward unit conormal of $\partial \Sigma_t$ in $\Sigma_t$, the geodesic curvature of $\partial \Sigma_t \subset \Sigma_t$ in the Gauss--Bonnet theorem is $\kappa_g = \langle \nabla_\tau \tau, -\upsilon \rangle = II_{P_1}(\tau, \tau) = H_{P_1} - II_{P_1}(\nu, \nu)$, so $\partial_\upsilon \phi = \phi^{-1} v^2 (\kappa_g - H_{P_1})$. Applying the coarea formula to $w|_{P_1}$ gives
$$
\int_{P_1} \partial_\upsilon \phi \, dA \le \int_{\mathcal{B}} \int_{\partial \Sigma_t} \frac{v}{\phi}(\kappa_g - H_{P_1}) \, ds \, dt + \|II_{P_1}\|_\infty \int_{\mathcal{A}} \mathcal{H}^1(\Sigma_t \cap P_1) \, dt.
$$
Because $v$ is uniformly bounded away from $0$ on the compact sets $w^{-1}(\mathcal{B})$ and $P_0 \cup P_+$, letting $\varepsilon \to 0^+$ (so $v/\phi \to 1$ uniformly and $\partial_\upsilon \phi = (v/\phi)\partial_\upsilon v \to \partial_\upsilon v$ uniformly on $P_0 \cup P_+$), applying Gauss--Bonnet $\int_{\Sigma_t} K_{\Sigma_t} dA + \int_{\partial \Sigma_t} \kappa_g ds = 2\pi \chi(\Sigma_t) \le 4\pi$, and dropping $-\int_{\partial \Sigma_t} H_{P_1} ds \le 0$ yields
$$
\int_{\mathcal{B}} \int_{\Sigma_t} \frac{|\nabla^2 w|^2}{2v^2} \, dA \, dt \le 4\pi + \int_{P_0 \cup P_+} \partial_\upsilon v \, dA + C'_M \int_{\mathcal{A}} \bigl(\mathcal{H}^2(\Sigma_t) + \mathcal{H}^1(\Sigma_t \cap P_1)\bigr) \, dt.
$$
By the coarea formula, $t \mapsto \mathcal{H}^2(\Sigma_t) + \mathcal{H}^1(\Sigma_t \cap P_1)$ is in $L^1(0, 1)$. Taking a decreasing sequence of open sets $\mathcal{A}_j \supset \mathcal{C}$ with $|\mathcal{A}_j| \to 0$, the remainder vanishes by dominated convergence and the left-hand side converges by monotone convergence to $\int_{(0,1) \setminus \mathcal{C}} \int_{\Sigma_t} \frac{|\nabla^2 w|^2}{2v^2} \, dA \, dt = \int_{M \cap \{v > 0\}} \frac{|\nabla^2 w|^2}{2v} \, dV_g$ (by the coarea formula, since $|\mathcal{C}| = 0$). This proves (2.6).

For (2.7), assume $P_1 = \emptyset$ and $H_{P_+} \ge 0$. By Green's second identity (since $\Delta_g w = 0$),
$$
\int_M w \Delta_g \phi \, dV_g = \int_{P_+} (\partial_\upsilon \phi - \phi v) \, dA_g + \int_{P_0} \phi v \, dA_g,
$$
because $\partial_\upsilon w = v$ on $P_+$ and $\partial_\upsilon w = -v$ on $P_0$. Since $0 \le w \le 1$, splitting $M = w^{-1}(\mathcal{A}) \cup w^{-1}(\mathcal{B})$ and using $\Delta_g \phi \ge -\phi^{-1} v^2 K_{\Sigma_t}$ on $w^{-1}(\mathcal{B})$ and $\Delta_g \phi \ge -C_M v$ on $w^{-1}(\mathcal{A})$ gives
$$
\int_{P_+} \phi v \, dA_g - \int_{P_0} \phi v \, dA_g \le \int_{P_+} \partial_\upsilon \phi \, dA_g + \int_{\mathcal{B}} t \int_{\Sigma_t} \frac{v}{\phi} K_{\Sigma_t} \, dA \, dt + C_M \int_{\mathcal{A}} \mathcal{H}^2(\Sigma_t) \, dt.
$$
Letting $\varepsilon \to 0^+$, using $\partial_\upsilon v = -H_{P_+} v \le 0$ on $P_+$ and $\int_{\Sigma_t} K_{\Sigma_t} dA = 2\pi \chi(\Sigma_t) \le 4\pi$, we get $\int_{\mathcal{B}} 4\pi t \, dt \le \int_0^1 4\pi t \, dt = 2\pi$. Letting $|\mathcal{A}| \to 0$ gives (2.7). $\square$

**Lemma 2.5 (Elementary real-analysis inequalities).**
*(a) (Critical-set Hessian.) For any $w \in C^2(M)$ on a Riemannian manifold $(M, g)$, $\nabla_g^2 w = 0$ almost everywhere on $\{\nabla_g w = 0\}$.*

*(b) (Maximal and Hajłasz inequalities.) Let $0 < r_a < s_0$ and let $F \in L^1(B_{r_a + s_0}(0))$ on $\mathbb{R}^2$ (Euclidean balls and Lebesgue measure). Define $\mathcal{M}_{s_0} F(x) := \sup_{0 < s < s_0} |B_s(x)|^{-1} \int_{B_s(x)} |F(z)| \, dz$ for $x \in B_{r_a}(0)$. Then $\mathcal{M}_{s_0} F$ is lower semicontinuous and for every $\lambda > 0$,*
$$
\bigl|\{x \in B_{r_a}(0) : \mathcal{M}_{s_0} F(x) > \lambda\}\bigr| \le \frac{25}{\lambda} \int_{B_{r_a + s_0}(0)} |F(z)| \, dz.
\tag{2.8}
$$
*Moreover, if $4 r_a < s_0$ and $f \in W^{1,\infty}(B_{r_a + s_0}(0))$, then for all $x, y \in B_{r_a}(0)$,*
$$
|f(x) - f(y)| \le 96 \, |x - y| \bigl(\mathcal{M}_{s_0} |\nabla f|(x) + \mathcal{M}_{s_0} |\nabla f|(y)\bigr).
\tag{2.9}
$$

*(c) (Two-dimensional logarithmic oscillation inequality.) There exists a universal constant $c_{\mathrm{iso}} > 0$ such that for every smooth function $f$ on a closed Euclidean disk $\overline{B_r(0)} \subset \mathbb{R}^2$ and all $a < b$, setting $V(t) := |B_r(0) \cap \{f < t\}|$, if $V(a) > 0$ and $V(b) < |B_r(0)|$, then*
$$
(b - a)^2 \le \frac{1}{c_{\mathrm{iso}}^2} \left(\int_{B_r(0)} |\nabla f|^2 \, dx\right) \left(\log \frac{|B_r(0)|}{V(a)} + \log \frac{|B_r(0)|}{|B_r(0)| - V(b)}\right).
\tag{2.10}
$$

*Proof.* (a) In local coordinates, each $\partial_i w$ is $C^1$ and vanishes on $Z := \{\nabla_g w = 0\}$. By Fubini's theorem, for each $j$ and a.e. line parallel to the $j$-th axis, at every accumulation point of $Z$ on that line we have $\partial_j \partial_i w = 0$, while the isolated points of $Z$ on a line are countable (measure zero). Thus $\partial_j \partial_i w = 0$ a.e. on $Z$, and since $\partial_k w = 0$ on $Z$, $(\nabla_g^2 w)_{ij} = \partial_i \partial_j w - \Gamma^k_{ij} \partial_k w = 0$ a.e. on $Z$.

(b) For each $x$ in $E_\lambda := \{x \in B_{r_a}(0) : \mathcal{M}_{s_0} F(x) > \lambda\}$, choose $s_x \in (0, s_0)$ with $\int_{B_{s_x}(x)} |F| > \lambda |B_{s_x}(x)|$. By the Vitali $5r$-covering lemma, there is a countable pairwise disjoint subfamily $\{B_{s_k}(x_k)\}$ with $E_\lambda \subset \bigcup_k B_{5 s_k}(x_k)$, so $|E_\lambda| \le \sum_k 25 |B_{s_k}(x_k)| \le \frac{25}{\lambda} \int_{B_{r_a + s_0}(0)} |F|$, giving (2.8). Next, for any smooth $f$ on a Euclidean disk $B_s$ (and hence any $f \in W^{1,\infty}(B_s)$ by mollification), writing $f(u) - f(v) = \int_0^1 \nabla f((1-\tau)v + \tau u) \cdot (u - v) \, d\tau$ with $|u - v| \le 2s$, splitting $\tau$ at $1/2$, and substituting $z = (1-\tau)v + \tau u$ ($du = \tau^{-2} dz$ on $[1/2, 1]$, $dv = (1-\tau)^{-2} dz$ on $[0, 1/2]$, noting $\int_{1/2}^1 \tau^{-2} d\tau = 1$) gives
$$
\frac{1}{|B_s|} \int_{B_s} |f - \bar f_{B_s}| \, du \le \frac{1}{|B_s|^2} \iint_{B_s \times B_s} |f(u) - f(v)| \, du \, dv \le \frac{4s}{|B_s|} \int_{B_s} |\nabla f| \, dz,
$$
where $\bar f_{B_s} := |B_s|^{-1} \int_{B_s} f$. For distinct $x, y \in B_{r_a}(0)$, set $r := |x - y| < 2 r_a$, so $2r < s_0$ and $B_r(y) \subset B_{2r}(x)$. For every integer $k \ge -1$, $|\bar f_{B_{2^{-k-1}r}(x)} - \bar f_{B_{2^{-k}r}(x)}| \le 4 |B_{2^{-k}r}|^{-1} \int_{B_{2^{-k}r}(x)} |f - \bar f_{B_{2^{-k}r}(x)}| \le 16 \cdot 2^{-k} r \mathcal{M}_{s_0}|\nabla f|(x)$. Summing over $k \ge -1$ and using continuity of $f$ yields $|f(x) - \bar f_{B_{2r}(x)}| \le 64 r \mathcal{M}_{s_0}|\nabla f|(x)$. Similarly $|\bar f_{B_r(y)} - \bar f_{B_{2r}(x)}| \le 32 r \mathcal{M}_{s_0}|\nabla f|(x)$ and $|f(y) - \bar f_{B_r(y)}| \le 32 r \mathcal{M}_{s_0}|\nabla f|(y)$. Since $64 + 32 = 96$, the triangle inequality yields (2.9).

(c) By scaling, assume $r = 1$. First, on the open unit square $Q = (0, 1)^2$, let $E \subset Q$ be open with $|E| \le 1/2$ and $|Q \cap \partial E| = 0$. Put $A_1 := \{x_1 \in (0, 1) : E_{x_1} \neq \emptyset\}$ and $F_1 := \{x_1 \in (0, 1) : |E_{x_1}| = 1\}$, where $E_{x_1} = \{x_2 \in (0, 1) : (x_1, x_2) \in E\}$, and define $A_2, F_2$ symmetrically. Since $E \subset A_1 \times A_2$, $\max(|A_1|, |A_2|) \ge \sqrt{|E|}$; assume $|A_1| \ge \sqrt{|E|}$. By Fubini, $|F_1| \le |E| \le \sqrt{|E|/2}$. For every $x_1 \in A_1 \setminus F_1$, the open set $E_{x_1}$ is a nonempty proper subset of $(0, 1)$, so $\{x_1\} \times (0, 1)$ meets $Q \cap \partial E$. Since projection onto the first axis is $1$-Lipschitz, $\mathcal{H}^1(Q \cap \partial E) \ge |A_1 \setminus F_1| \ge (1 - 2^{-1/2})\sqrt{|E|} \ge \frac{1}{4}\sqrt{|E|}$. Applying the same argument to $Q \setminus \overline{E}$ when $|E| > 1/2$ gives $\mathcal{H}^1(Q \cap \partial E) \ge \frac{1}{4}\min(|E|, 1 - |E|)^{1/2}$. The radial map $\Psi : B_1(0) \to (-1, 1)^2$, $\Psi(x) = \frac{|x|}{\|x\|_\infty} x$ ($\Psi(0) = 0$), is bi-Lipschitz (on the sector $0 \le x_2 \le x_1$, $\Psi(x_1, x_2) = (\sqrt{x_1^2 + x_2^2}, \frac{x_2}{x_1}\sqrt{x_1^2 + x_2^2})$ and $\Psi^{-1}(y_1, y_2) = \frac{y_1}{\sqrt{y_1^2 + y_2^2}}(y_1, y_2)$ both have uniformly bounded Jacobians, and the eight sectors agree along their boundaries). Pulling back from $(0, 1)^2$ via $\frac{1}{2}(\Psi + (1, 1))$ yields a universal $c_{\mathrm{iso}} > 0$ such that for every open $E \subset B_1(0)$ with smooth relative boundary, $\mathcal{H}^1(B_1(0) \cap \partial E) \ge c_{\mathrm{iso}} \min(|E|, |B_1(0)| - |E|)^{1/2}$.

Now set $M_0 := |B_1(0)| = \pi$ and $\mu(t) := \min(V(t), M_0 - V(t))$. For every $t \in (a, b)$, $\mu(t) \ge \min(V(a), M_0 - V(b)) > 0$. By the coarea formula, for all $a \le t_1 < t_2 \le b$, $V(t_2) - V(t_1) \ge \int_{t_1}^{t_2} \int_{B_1 \cap \{f = t\}} |\nabla f|^{-1} \, d\mathcal{H}^1 \, dt$, so the nondecreasing function $V$ is differentiable a.e. and satisfies $V'(t) \ge \int_{B_1 \cap \{f = t\}} |\nabla f|^{-1} \, d\mathcal{H}^1$ for a.e. $t \in (a, b)$. For a.e. $t \in (a, b)$ (in particular, every regular value of $f$ where $V'(t)$ exists and is finite), setting $I(t) := \int_{B_1 \cap \{f = t\}} |\nabla f| \, d\mathcal{H}^1$, Cauchy--Schwarz gives
$$
0 < c_{\mathrm{iso}}^2 \mu(t) \le \bigl(\mathcal{H}^1(B_1 \cap \{f = t\})\bigr)^2 \le I(t) \int_{B_1 \cap \{f = t\}} \frac{d\mathcal{H}^1}{|\nabla f|} \le I(t) V'(t).
$$
In particular $I(t) > 0$ and $I(t)^{-1} \le c_{\mathrm{iso}}^{-2} V'(t)/\mu(t)$ a.e. on $(a, b)$. Define the strictly increasing $C^1$ function $\Phi(s) := \int_{M_0/2}^s \frac{d\tau}{\min(\tau, M_0 - \tau)}$ on $(0, M_0)$. Since $\Phi \circ V$ is nondecreasing on $[a, b]$, Lebesgue's differentiation theorem gives $\int_a^b \frac{V'(t)}{\mu(t)} \, dt = \int_a^b (\Phi \circ V)'(t) \, dt \le \Phi(V(b)) - \Phi(V(a))$. Evaluating $\Phi$ explicitly, $\Phi(s) = -\log\frac{M_0}{2s} \le 0$ for $s \le M_0/2$ and $\Phi(s) = \log\frac{M_0}{2(M_0 - s)} \ge 0$ for $s \ge M_0/2$, so in all cases $\Phi(V(b)) \le \log\frac{M_0}{M_0 - V(b)}$ and $-\Phi(V(a)) \le \log\frac{M_0}{V(a)}$. Applying Cauchy--Schwarz $(b - a)^2 \le \bigl(\int_a^b I(t) \, dt\bigr)\bigl(\int_a^b I(t)^{-1} \, dt\bigr)$ and $\int_a^b I(t) \, dt \le \int_{B_1} |\nabla f|^2 \, dx$ (by coarea) gives (2.10). $\square$

**Lemma 2.6 (Greedy 1D jump lemma).**
*Let $q_1 \le q_2$, let $J_1, \dots, J_N \subset [q_1, q_2]$ be finitely many nonempty subsets (not necessarily disjoint or connected), set $J := \bigcup_{j=1}^N J_j$, and assume $q_1, q_2 \in J$ and $J$ is Lebesgue measurable. Let $g : J \to \mathbb{R}$ be $L$-Lipschitz ($L \ge 0$). Then*
$$
|g(q_2) - g(q_1)| \le \sum_{j=1}^N \operatorname{osc}_{J_j}(g) + L \, \bigl|[q_1, q_2] \setminus J\bigr|,
\tag{2.11}
$$
*where $\operatorname{osc}_{J_j}(g) := \sup_{x, y \in J_j} |g(x) - g(y)|$.*

*Proof.* If $q_1 = q_2$, (2.11) is trivial; assume $q_1 < q_2$. Since $g$ is $L$-Lipschitz on $J$, it extends uniquely by continuity to an $L$-Lipschitz function $\bar g$ on the compact set $\overline{J} = \bigcup_{j=1}^N K_j$, where $K_j := \overline{J_j} \subset [q_1, q_2]$ is nonempty and compact, and $\operatorname{osc}_{K_j}(\bar g) = \operatorname{osc}_{J_j}(g)$.

Construct points $p_0, r_0, p_1, r_1, \dots$ and indices $j_0, j_1, \dots \in \{1, \dots, N\}$ inductively as follows. Set $p_0 := q_1 \in \overline{J}$. Given $p_m \in \overline{J}$, choose $j_m \in \{j : p_m \in K_j\}$ maximizing $r_m := \max K_{j_m}$. Then $p_m \le r_m \le q_2$. If $r_m = q_2$, terminate with $k := m$. Otherwise $r_m < q_2$, and the set $S_{m+1} := \{j \in \{1, \dots, N\} : \max K_j > r_m\}$ is nonempty because $q_2 \in \overline{J}$. For every $j \in S_{m+1}$, the compact set $K_j \cap [r_m, q_2]$ is nonempty (it contains $\max K_j$), so we may set
$$
p_{m+1} := \min \bigcup_{j \in S_{m+1}} \bigl(K_j \cap [r_m, q_2]\bigr) \in [r_m, q_2] \cap \overline{J}.
$$
Since $p_{m+1} \in K_j$ for some $j \in S_{m+1}$, the next step satisfies $r_{m+1} \ge \max K_j > r_m$. Thus $r_0 < r_1 < \dots$ is strictly increasing, so the indices $j_0, j_1, \dots$ are pairwise distinct (as $\max K_{j_m} = r_m$) and the procedure terminates at some $k \le N - 1$ with $r_k = q_2$.

Moreover, for each $0 \le m \le k - 1$, the open interval $(r_m, p_{m+1})$ (empty if $p_{m+1} = r_m$) is disjoint from $\overline{J}$: if $x \in (r_m, p_{m+1}) \cap K_j$, then $\max K_j \ge x > r_m$, so $j \in S_{m+1}$ and $x \in K_j \cap [r_m, q_2]$, contradicting the minimality of $p_{m+1}$. Because $r_0 \le p_1 \le r_1 \le \dots \le p_k \le r_k = q_2$, these open intervals are pairwise disjoint subsets of $[q_1, q_2] \setminus \overline{J} \subset [q_1, q_2] \setminus J$. Therefore
$$
|g(q_2) - g(q_1)| \le \sum_{m=0}^k |\bar g(r_m) - \bar g(p_m)| + \sum_{m=0}^{k-1} |\bar g(p_{m+1}) - \bar g(r_m)|
\le \sum_{m=0}^k \operatorname{osc}_{K_{j_m}}(\bar g) + L \sum_{m=0}^{k-1} (p_{m+1} - r_m),
$$
which gives (2.11) since $j_0, \dots, j_k$ are distinct. $\square$

---

## 3. Proof of Theorem 2.1

Throughout Section 3, fix $\eta \in (0, 2)$ and suppose for contradiction that $(\Omega, g)$ satisfies hypotheses 1--3 of Theorem 2.1 with $\epsilon \in (0, \epsilon_0]$, where $\epsilon_0 = \epsilon_0(\eta) > 0$ will be chosen sufficiently small (depending only on $\eta$). Unless explicitly indicated otherwise (such as $C_\Omega$ in the proof of Lemma 3.1), every constant $C, C_0, C_1, \dots, c > 0$ depends only on $\eta$ (and never on $\Omega, g, t_{\mathrm{top}}, \epsilon, \rho, p$, or the chosen slice level).

Recall the Fermi collar $\mathcal{E} : \Sigma_{\mathrm{top}} \times [0, t_0/2] \to F_{\mathrm{top}}$ with $g = d\tilde z^2 + h_{\tilde z}$ and $h_{\tilde z}$ uniformly bounded in $C^5$ (since $\|g - g_F\|_{C^7(F_{\mathrm{top}}, g_F)} \le \tau_0$). For any fixed $\rho \in (0, \rho_{\max}]$, set $z := \rho - \tilde z \in [-t_0/4, \rho]$ (since $\rho + t_0/4 \le 3t_0/8 < t_0/2$), so that $\Sigma_{-\rho} = \{z = 0\}$, $\Sigma_{\mathrm{top}} = \{z = \rho\}$, and $g = dz^2 + h_{\rho - z}$ with $|\nabla_g z|_g \equiv 1$ and $\partial_z$ pointing into $W_\rho$. For any point $p \in \Sigma_{-\rho}$, choosing $h_\rho$-normal coordinates $x = (x_1, x_2)$ on the geodesic ball $B_{f_0/4}^{\Sigma_{-\rho}}(p)$ (so $d_{\Sigma_{-\rho}}(x, p) = |x|$) and extending them constantly along the $z$-lines produces **Fermi-normal coordinates** $(x_1, x_2, z)$ on $B_{f_0/4}(0) \times [-t_0/4, \rho]$ in which
$$
g = dz^2 + h_{ab}(x, z) \, dx^a dx^b, \qquad h_{ab}(0, 0) = \delta_{ab}, \qquad \partial_{x_c} h_{ab}(0, 0) = 0, \qquad \|h\|_{C^3} \le C_F,
\tag{3.1}
$$
for a constant $C_F = C_F(\eta)$ (because $h_\rho \in C^5$ gives Christoffel symbols in $C^4$, hence $\exp_p^{\Sigma_{-\rho}}$ uniformly bounded in $C^4$, hence pulled-back metric components $h_{ab}$ uniformly bounded in $C^3$).

### 3.1. Capacity bounds, Hadamard formula, and selection of the scale $\rho$

**Lemma 3.1 (Selection of $\rho$).**
*For $\epsilon_0(\eta)$ sufficiently small, there exists $\rho \in [\rho_{\mathrm{in}}, \rho_{\max}]$ with $\rho \le 8 H_* \epsilon^2 < e^{-2}$ such that, writing $\Sigma_0 := \Sigma_{-\rho}$, $u := u_\rho$, $v := |\nabla_g u|_g$, $v_0 := v|_{\Sigma_0} = \partial_z u|_{\Sigma_0}$, $L_0 := \log(1/\rho) > 2$, and $r_1 := \sqrt{\rho / H_*}$, we have:*
$$
\frac{1}{2 H_*} \le C(\rho) \le \frac{1}{H_*}, \qquad 0 < v_0 < \frac{2}{\rho} \text{ on } \Sigma_0,
\tag{3.2}
$$
$$
\int_{W_\rho \cap \{v > 0\}} \frac{|\nabla_g^2 u|_g^2}{v} \, dV_g \le 28, \qquad
\int_{\Sigma_0} v_0^2 \, dA_g \ge \frac{1}{H_* \rho L_0^2}.
\tag{3.3}
$$

*Proof.* First consider an arbitrary $\rho \in (0, \rho_{\max}]$. Since $u_\rho = 0$ on $\Sigma_{-\rho}$ and $u_\rho = 1$ on $S$, the strong maximum principle and Hopf lemma give $0 < u_\rho < 1$ in $\operatorname{int} W_\rho$ and $v_\rho := |\nabla_g u_\rho|_g > 0$ on $\Sigma_{-\rho} \cup S$. By the divergence theorem and (2.5), $C(\rho) = \int_S v_\rho \, dA_g = \int_{\Sigma_{-\rho}} v_{\rho, 0} \, dA_g$, where $v_{\rho, 0} := v_\rho|_{\Sigma_{-\rho}}$.

On the slab $F_\rho := \{0 \le z \le \rho\} \subset W_\rho$, consider $\beta(z) := \frac{z}{\rho} + \frac{H_* z(\rho - z)}{\rho}$. Then $\beta(0) = 0 = u_\rho|_{z=0}$ and $\beta(\rho) = 1 \ge u_\rho|_{z=\rho}$. Since $\Delta_g z = \operatorname{div}_g(\partial_z) = H_{\Sigma_{-(\rho - z)}}$ satisfies $|\Delta_g z| \le H_*$, and $H_* \rho \le H_* \rho_{\max} \le 1/2$, we have on $F_\rho$:
$$
\Delta_g \beta = -\frac{2 H_*}{\rho} + (\Delta_g z)\!\left(\frac{1}{\rho} + \frac{H_*(\rho - 2z)}{\rho}\right)
\le -\frac{2 H_*}{\rho} + H_*\!\left(\frac{1}{\rho} + H_*\right) \le -\frac{H_*}{2\rho} < 0.
$$
By the maximum principle, $u_\rho \le \beta$ on $F_\rho$, whence $v_{\rho, 0} = \partial_z u_\rho|_{z=0} \le \beta'(0) = \frac{1}{\rho} + H_* \le \frac{3}{2\rho} < \frac{2}{\rho}$.

By Lemma 2.3(b)(i), every regular level set of $u_\rho$ in $(0, 1)$ satisfies $\chi(\Sigma_t) \le 2$. Applying Lemma 2.4 (specifically (2.7)) on $W_\rho$ with $P_1 = \emptyset$, $P_0 = \Sigma_{-\rho}$, $P_+ = S$ (since $H_S \ge 0$), we get $\int_S v_\rho^2 \, dA_g \le \int_{\Sigma_{-\rho}} v_{\rho, 0}^2 \, dA_g + 2\pi \le \frac{2}{\rho} C(\rho) + 2\pi$. By Cauchy--Schwarz on $S$ and $|S|_g \le \epsilon^2$,
$$
C(\rho)^2 = \left(\int_S v_\rho \, dA_g\right)^2 \le |S|_g \int_S v_\rho^2 \, dA_g \le \frac{2\epsilon^2}{\rho} C(\rho) + 2\pi \epsilon^2,
$$
which implies $C(\rho) \le \frac{2\epsilon^2}{\rho} + \sqrt{2\pi}\,\epsilon$ (since if $x > a + b$ with $a, b \ge 0$, then $x^2 > ax + bx > ax + b^2$).

Next we prove that $C \in C^1([\rho_{\mathrm{in}}, \rho_{\max}])$ with $-C'(\rho) = \int_{\Sigma_{-\rho}} v_{\rho, 0}^2 \, dA_g$. For every $\rho \in [\rho_{\mathrm{in}}, \rho_{\max}]$, $u_\rho$ is $g$-harmonic with $0 \le u_\rho \le 1$ on the slab $\{\rho - \rho_{\mathrm{in}}/2 \le \tilde z \le \rho\}$ and vanishes at $\tilde z = \rho$; by standard boundary Schauder estimates, $\|u_\rho\|_{C^{2,1/2}}$ on $\{\rho - \rho_{\mathrm{in}}/4 \le \tilde z \le \rho\}$ is bounded by a constant $C_\Omega$ independent of $\rho \in [\rho_{\mathrm{in}}, \rho_{\max}]$. Take $\rho_a < \rho_b$ in $[\rho_{\mathrm{in}}, \rho_{\max}]$ with $h := \rho_b - \rho_a < \rho_{\mathrm{in}}/8$, and write $u_a := u_{\rho_a}$, $u_b := u_{\rho_b}$. Applying Green's second identity to $u_b \Delta_g u_a - u_a \Delta_g u_b = 0$ on $W_{\rho_a}$ (where $u_a = u_b = 1$ on $S$, $u_a = 0$ on $\Sigma_{-\rho_a}$, and the outward normal to $W_{\rho_a}$ on $\Sigma_{-\rho_a}$ is $+\partial_{\tilde z} = -\nu_a$) gives
$$
C(\rho_a) - C(\rho_b) = \int_S (\partial_\upsilon u_a - \partial_\upsilon u_b) \, dA_g = \int_{\Sigma_{-\rho_a}} u_b \, \partial_{\nu_a} u_a \, dA_g.
$$
Since $u_b(\cdot, \rho_b) = 0$ and $\partial_{\nu_a} = -\partial_{\tilde z}$, Taylor's theorem gives $\|u_b(\cdot, \rho_a) - h \, \partial_{\nu_a} u_b(\cdot, \rho_a)\|_{L^\infty(\Sigma_{-\rho_a})} \le C_\Omega h^2$, and $\|u_b(\cdot, \rho_a)\|_{C^{1,1/2}(\Sigma_{-\rho_a})} \le C_\Omega h$. On $W_{\rho_a}$, $u_b - u_a$ is harmonic and vanishes on $S$, so $\|u_b - u_a\|_{L^\infty(W_{\rho_a})} \le C_\Omega h$ by the maximum principle, and boundary Schauder estimates on $\{\rho_a - \rho_{\mathrm{in}}/4 \le \tilde z \le \rho_a\}$ give $\|\partial_{\nu_a}(u_b - u_a)\|_{L^\infty(\Sigma_{-\rho_a})} \le C'_\Omega h$. Thus $C(\rho_a) - C(\rho_b) = h \int_{\Sigma_{-\rho_a}} v_{\rho_a, 0}^2 \, dA_g + O(h^2)$ uniformly on $[\rho_{\mathrm{in}}, \rho_{\max}]$, and $\rho \mapsto \int_{\Sigma_{-\rho}} v_{\rho, 0}^2 \, dA_g$ is continuous (since $|\partial_{\tilde z} u_b(\cdot, \rho_b) - \partial_{\tilde z} u_a(\cdot, \rho_a)| \le C''_\Omega h$). Hence $C \in C^1([\rho_{\mathrm{in}}, \rho_{\max}])$ and $-C'(\rho) = \int_{\Sigma_{-\rho}} v_{\rho, 0}^2 \, dA_g > 0$.

Choose $\epsilon_0$ small enough that $\sqrt{2\pi}\,\epsilon_0 \le \frac{1}{4 H_*}$, $\frac{2\epsilon_0^2}{\rho_{\max}} < \frac{1}{4 H_*}$, and $8 H_* \epsilon_0^2 < e^{-2}$. Then $C(\rho_{\max}) < \frac{1}{2 H_*}$, while $C(\rho_{\mathrm{in}}) \ge \frac{1}{H_*}$. Since $C$ is continuous and strictly decreasing, there exist unique $\rho_{\mathrm{in}} \le \rho_1 < \rho_2 < \rho_{\max}$ with $C(\rho_1) = \frac{1}{H_*}$ and $C(\rho_2) = \frac{1}{2 H_*}$. From $\frac{1}{2 H_*} = C(\rho_2) \le \frac{2\epsilon^2}{\rho_2} + \frac{1}{4 H_*}$ we obtain $\rho_2 \le 8 H_* \epsilon^2 < e^{-2}$. Integrating $-C'$ over $[\rho_1, \rho_2]$ gives
$$
\int_{\rho_1}^{\rho_2} \!\left(\int_{\Sigma_{-s}} v_{s, 0}^2 \, dA_g\right) ds = \frac{1}{2 H_*} > \frac{1}{H_* \log(1/\rho_2)} > \int_{\rho_1}^{\rho_2} \frac{ds}{H_* s (\log(1/s))^2},
$$
since $\frac{d}{ds}\bigl((\log(1/s))^{-1}\bigr) = \frac{1}{s(\log(1/s))^2}$ and $\log(1/\rho_2) > 2$. Hence there exists $\rho \in [\rho_1, \rho_2]$ satisfying (3.2) and the second inequality in (3.3). Finally, applying (2.6) on $W_\rho$ (using $\partial_\upsilon v = -H_S v \le 0$ on $S$, $\partial_\upsilon v = H_{\Sigma_0} v_0 \le H_* v_0$ on $\Sigma_0$, and $C(\rho) \le 1/H_*$) yields
$$
\int_{W_\rho \cap \{v > 0\}} \frac{|\nabla_g^2 u|_g^2}{2v} \, dV_g \le 4\pi + H_* C(\rho) \le 4\pi + 1 < 14,
$$
giving the first inequality in (3.3). $\square$

From now on, fix $\rho, \Sigma_0, u, v, v_0, L_0, r_1$ as in Lemma 3.1. Note that by shrinking $\epsilon_0(\eta)$, we may make $\rho \le 8 H_* \epsilon_0^2$ as small as desired (and $L_0 = \log(1/\rho)$ as large as desired) in terms of $\eta$ alone.

### 3.2. Slab gradient bound for $\psi = \sqrt{\rho v_0}$

**Lemma 3.2 (Dirichlet energy of $\psi$).**
*Set $\psi := \sqrt{\rho v_0} \in C^\infty(\Sigma_0)$. For $\epsilon_0(\eta)$ sufficiently small, there exists a constant $C_1 = C_1(\eta) > 0$ such that*
$$
0 < \psi < \sqrt{2}, \qquad \frac{1}{2} r_1^2 \le \int_{\Sigma_0} \psi^2 \, dA_g \le r_1^2, \qquad \int_{\Sigma_0} \psi^4 \, dA_g \ge \frac{r_1^2}{L_0^2},
\tag{3.4}
$$
*and*
$$
\int_{\Sigma_0} \frac{|\nabla_{\Sigma_0} v_0|_g^2}{v_0} \, dA_g \le \frac{4 C_1}{\rho}, \qquad \text{equivalently} \qquad \int_{\Sigma_0} |\nabla_{\Sigma_0} \psi|_g^2 \, dA_g \le C_1.
\tag{3.5}
$$

*Proof.* The three bounds in (3.4) follow directly from (3.2), (3.3), $\int_{\Sigma_0} v_0 \, dA_g = C(\rho)$, and $r_1^2 = \rho / H_*$. Since $|\nabla_{\Sigma_0} \psi|^2 = \frac{\rho}{4 v_0} |\nabla_{\Sigma_0} v_0|^2$, it remains to prove the first inequality in (3.5).

Assume $\rho < \min(f_0/8, 1)$. Fix $x_0 \in \Sigma_0$, take Fermi-normal coordinates $(y_1, y_2, z)$ centered at $(x_0, 0)$ as in (3.1), and rescale by $Y = y/\rho$, $Z = z/\rho$ on $\mathcal{Q}_1 := B_1(0) \times [0, 1] \subset \mathbb{R}^3$. The rescaled metric $\hat g := \rho^{-2} g = dZ^2 + \hat h_{ab}(Y, Z) \, dY^a dY^b$ has $\hat h_{ab}(Y, Z) = h_{ab}(\rho Y, \rho Z)$, so $\|\hat h - \delta\|_{C^3(\mathcal{Q}_1)} \le C \rho$. The function $\hat u(Y, Z) := u(\rho Y, \rho Z)$ is smooth and $\hat g$-harmonic on $\mathcal{Q}_1$, satisfies $\hat u > 0$ on $B_1(0) \times (0, 1]$ and $\hat u(Y, 0) = 0$, and has $\hat v_0(Y) := \partial_Z \hat u(Y, 0) = \rho v_0(\rho Y) > 0$.

*Step 1 (Quantitative Hopf and Carleson bounds).* We claim $\sup_{B_{1/4}(0) \times [0, 1/4]} |\nabla_{\hat g} \hat u|_{\hat g} \le C \hat v_0(0)$ for $\rho$ sufficiently small. Write $\Delta_{\hat g} = \partial_Z^2 + \hat h^{ab} \partial_{Y_a} \partial_{Y_b} + \hat b^Z \partial_Z + \hat b^a \partial_{Y_a}$, where $|\hat h^{ab} - \delta^{ab}| + |\hat b^Z| + |\hat b^a| \le C \rho$.

First, by the interior Harnack inequality on a fixed finite chain of balls in $B_1(0) \times (0, 1)$, $\inf_{\partial B_{1/8}(0, 1/4)} \hat u \ge c_a \hat u(0, 1/2)$ for a universal $c_a > 0$ (once $C\rho \le 1/10$). On the annulus $A := B_{1/4}(0, 1/4) \setminus \overline{B_{1/8}(0, 1/4)}$, put $r^2 := |Y|^2 + (Z - 1/4)^2$ and $\beta_H := e^{-200 r^2} - e^{-200/16}$. Its Euclidean Laplacian is $(4 \cdot 200^2 r^2 - 6 \cdot 200) e^{-200 r^2} \ge 1300 e^{-200 r^2}$ on $A$, so $\Delta_{\hat g} \beta_H > 0$ on $A$ for $\rho$ small enough. Since $\beta_H = 0 \le \hat u$ on $\partial B_{1/4}(0, 1/4)$ and $\beta_H \le 1$ on $\partial B_{1/8}(0, 1/4)$, the maximum principle gives $\hat u \ge c_a \hat u(0, 1/2) \beta_H$ on $A$. Differentiating in $Z$ at $(0, 0)$ (where $\hat u = \beta_H = 0$ and $\partial_Z \beta_H(0, 0) = 100 e^{-200/16} > 0$) yields $\hat u(0, 1/2) \le C \hat v_0(0)$.

Second, we show $\sup_{B_{1/2}(0) \times [0, 1/2]} \hat u \le M_* \hat u(0, 1/2)$ for a universal $M_* > 0$. By scaling, normalize temporarily so $\hat u(0, 1/2) = 1$. On $\overline{B_{3/4}(0)} \times [1/8, 3/4]$, a finite Harnack chain gives $\hat u \le C_0$. For any $(Y, z) \in \overline{B_{3/4}(0)} \times (0, 1/8]$, the Euclidean ball $B_z(Y, z)$ lies in $B_1(0) \times (0, 1)$ and contains $(Y, 3z/4)$ in $B_{z/2}(Y, z)$; rescaling $B_z(Y, z)$ to the unit ball and applying the interior Harnack inequality gives $\sup_{B_{z/2}(Y, z)} \hat u \le K_H \inf_{B_{z/2}(Y, z)} \hat u$ for a universal $K_H > 1$. Iterating along $z_j = \frac{1}{8}(3/4)^j$ gives $\hat u(Y, Z) \le C_H Z^{-\gamma}$ on $\overline{B_{3/4}(0)} \times (0, 3/4]$ with $\gamma := \log K_H / \log(4/3) > 0$. Next, for any $(Y_0, Z_0)$ and $r \in (0, 1/4]$ with $\overline{B_r(Y_0)} \times [0, r] \subset \mathcal{Q}_1$ and $Z_0 \in (0, r]$, let $S_r := \sup_{\overline{B_r(Y_0)} \times [0, r]} \hat u$ and set
$$
\beta_C(Y, Z) := S_r \!\left(\frac{4|Y - Y_0|^2}{r^2} + \frac{Z}{r} + \frac{10 Z(r - Z)}{r^2}\right).
$$
On $B_r(Y_0) \times (0, r)$, $\Delta_0 \beta_C = (16 - 20) S_r / r^2 = -4 S_r / r^2$, while $|D^2 \beta_C| \le C S_r / r^2$ and $|D \beta_C| \le C S_r / r \le C S_r / r^2$, so $\Delta_{\hat g} \beta_C < 0$ for $\rho$ small. Since $\beta_C \ge 0 = \hat u$ at $Z = 0$, $\beta_C \ge S_r$ at $Z = r$, and $\beta_C \ge 4 S_r$ at $|Y - Y_0| = r$, the maximum principle gives $\hat u(Y_0, Z_0) \le \beta_C(Y_0, Z_0) \le \frac{11 Z_0}{r} S_r$. Choose $M_* > 1$ so large that $22 (C_H / M_*)^{1/\gamma} \sum_{k=0}^\infty 2^{-k/\gamma} < 1/8$. If $\hat u(p_0) \ge M_*$ for some $p_0 = (Y_0, Z_0) \in B_{1/2}(0) \times (0, 1/2)$, we inductively find $p_k = (Y_k, Z_k) \in \overline{B_{5/8}(0)} \times (0, 5/8]$ with $\hat u(p_k) \ge 2^k M_*$: indeed, $Z_k \le (C_H / (2^k M_*))^{1/\gamma}$, so $r_k := 22 Z_k$ satisfies $\sum_{j=0}^k r_j < 1/8$, hence $\overline{B_{r_k}(Y_k)} \times [0, r_k] \subset \overline{B_{5/8}(0)} \times [0, 1/8] \subset \mathcal{Q}_1$, and the barrier yields $S_{r_k} \ge 2 \hat u(p_k) \ge 2^{k+1} M_*$, attained at some $p_{k+1} \in \overline{B_{r_k}(Y_k)} \times (0, r_k]$ (since $\hat u = 0$ on $Z = 0$). Then $\hat u(p_k) \to \infty$, contradicting continuity of $\hat u$ on $\mathcal{Q}_1$.

Restoring the normalization, $\sup_{B_{1/2}(0) \times [0, 1/2]} \hat u \le C \hat v_0(0)$. Since $\hat u = 0$ on $Z = 0$ and $\|\hat h - \delta\|_{C^3} \le C \rho$, standard boundary $C^{1,1/2}$ (Schauder) elliptic regularity yields $\sup_{B_{1/4}(0) \times [0, 1/4]} |\nabla_{\hat g} \hat u|_{\hat g} \le C \hat v_0(0)$.

*Step 2 (Pointwise Hessian bound and integration).* Set $Q := B_{1/4}(0) \times (0, 1/4)$, $\bar a := |Q|^{-1} \int_Q \partial_Z \hat u \, dY dZ$ (so $|\bar a| \le C \hat v_0(0)$), and $\tilde u(Y, Z) := \hat u(Y, Z) - \bar a Z$. Then $\tilde u(Y, 0) = 0$, $\partial_{Y_a} \tilde u(Y, 0) = 0$ ($a = 1, 2$), $D^2 \tilde u = D^2 \hat u$, $\partial_{Y_a} \partial_Z \tilde u(0, 0) = \partial_{Y_a} \hat v_0(0)$, and $\Delta_{\hat g} \tilde u = -\bar a \Delta_{\hat g} Z = -\frac{\bar a}{2} \hat h^{ab} \partial_Z \hat h_{ab} =: \hat f$, which satisfies $\|\hat f\|_{C^2(\overline{Q})} \le C \rho \hat v_0(0)$. Since $\int_Q \partial_Z \tilde u = 0$ and $\tilde u|_{Z=0} = 0$, Poincaré's inequality on $Q$ gives $\|\tilde u\|_{L^2(Q)} \le C \|\partial_Z \tilde u\|_{L^2(Q)} \le C \|D^2 \tilde u\|_{L^2(Q)} = C \|D^2 \hat u\|_{L^2(Q)}$. By standard boundary $H^4$ elliptic regularity for $\Delta_{\hat g} \tilde u = \hat f$ with $\tilde u|_{Z=0} = 0$ on $B_{1/8}(0) \times [0, 1/8] \subset Q$ (as $\hat g$ is uniformly bounded in $C^3$) and the 3D Sobolev embedding $H^4 \hookrightarrow C^2$,
$$
|\nabla_Y \hat v_0(0)| \le |D^2 \tilde u(0, 0)| \le C \bigl(\|\tilde u\|_{L^2(Q)} + \|\hat f\|_{H^2(Q)}\bigr) \le C \|D^2 \hat u\|_{L^2(Q)} + C \rho \hat v_0(0).
$$
Since $|D^2 \hat u| \le C |\nabla_{\hat g}^2 \hat u|_{\hat g} + C \rho |\nabla_{\hat g} \hat u|_{\hat g} \le C |\nabla_{\hat g}^2 \hat u|_{\hat g} + C \rho \hat v_0(0)$ on $Q$, squaring, dividing by $\hat v_0(0)$, and using $|\nabla_{\hat g} \hat u|_{\hat g} \le C \hat v_0(0)$ together with Lemma 2.5(a) (so $\nabla_{\hat g}^2 \hat u = 0$ a.e. on $\{\nabla_{\hat g} \hat u = 0\}$) gives
$$
\frac{|\nabla_Y \hat v_0(0)|^2}{\hat v_0(0)} \le C \int_{Q \cap \{|\nabla_{\hat g} \hat u| > 0\}} \frac{|\nabla_{\hat g}^2 \hat u|_{\hat g}^2}{|\nabla_{\hat g} \hat u|_{\hat g}} \, dV_{\hat g} + C \rho^2 \hat v_0(0).
$$
Rescaling back to $g$ (noting $|\nabla_Y \hat v_0(0)|^2 / \hat v_0(0) = \rho^3 |\nabla_{\Sigma_0} v_0(x_0)|_g^2 / v_0(x_0)$, while $|\nabla_{\hat g}^2 \hat u|^2 |\nabla_{\hat g} \hat u|^{-1} dV_{\hat g} = |\nabla_g^2 u|^2 v^{-1} dV_g$ is scale-invariant, and $Q$ corresponds to $B_{\rho/4}^{\Sigma_0}(x_0) \times (0, \rho/4)$), dividing by $\rho^3$, and integrating over $x_0 \in \Sigma_0$ via Fubini's theorem yields
$$
\int_{\Sigma_0} \frac{|\nabla_{\Sigma_0} v_0|_g^2}{v_0} \, dA_g
\le \frac{C}{\rho^3} \int_{F_\rho \cap \{v > 0\}} \bigl|B_{\rho/4}^{\Sigma_0}(\pi_0(q))\bigr|_g \frac{|\nabla_g^2 u|_g^2}{v} \, dV_g(q) + C \int_{\Sigma_0} v_0 \, dA_g,
$$
where $\pi_0$ is projection along $z$-lines onto $\Sigma_0$. Since $|B_{\rho/4}^{\Sigma_0}|_g \le C \rho^2$, (3.2) and (3.3) give $\int_{\Sigma_0} |\nabla_{\Sigma_0} v_0|^2 / v_0 \, dA_g \le C/\rho + C/H_* \le 4 C_1 / \rho$. $\square$

### 3.3. Gradient-flow tubes of $u$

**Lemma 3.3 (Forward and backward flow tubes).**
*On the open set $W_\rho^+ := W_\rho \cap \{v > 0\}$, consider the smooth vector field $X_u := \nabla_g u / v^2$ (so $X_u(u) \equiv 1$).*

*(a) (Forward flow.) For each $x \in \Sigma_0$, let $\gamma_x(t) = \Phi(x, t)$ be the integral curve of $X_u$ with $\gamma_x(0) = x$, and let $t_{\max}(x) \in (0, 1]$ be the supremum of $T \in (0, 1]$ such that $\gamma_x$ exists on $[0, T]$ and satisfies $v(\gamma_x(t)) \in \bigl(\frac{1}{2} v_0(x), 2 v_0(x)\bigr)$ for all $t \in [0, T]$. Define the open subset $G := \{x \in \Sigma_0 : t_{\max}(x) = 1 \text{ and } v(\gamma_x(1)) \in (\frac{1}{2} v_0(x), 2 v_0(x))\} \subset \Sigma_0$ and $B := \Sigma_0 \setminus G$. Then:*
1. *On the open domain $\mathcal{D} := \{(x, t) \in \Sigma_0 \times [0, 1] : t < t_{\max}(x), \text{ or } (x \in G \text{ and } t = 1)\}$, $\Phi : \mathcal{D} \to W_\rho^+$ is a smooth embedding with $u(\Phi(x, t)) = t$ (in particular $\Phi(x, 1) \in S$ for $x \in G$), and*
$$
\Phi^*(v^2 \, dV_g) = v_0(x) \, dA_0(x) \, dt, \qquad \Phi_t^*(v \, dA_t) = v_0(x) \, dA_0(x)
\tag{3.6}
$$
*for every regular value $t \in (0, 1)$ (and $t = 1$), where $\Phi_t(x) := \Phi(x, t)$, $dA_0$ is the area measure on $\Sigma_0$, and $dA_t$ is the area measure on $\Sigma_t = u^{-1}(t)$. In particular, for any Borel set $E \subset G$, $\frac{1}{2}|E|_{g} \le |\Phi_t(E)|_{g} \le 2 |E|_{g}$.*
2. *We have*
$$
\int_B v_0^2 \, dA_0 \le 120, \qquad
\int_G \!\left(\int_0^1 \frac{|\nabla_g^2 u(\Phi(x, t))|_g^2}{v(\Phi(x, t))^4} \, dt\right) v_0(x)^2 \, dA_0(x) \le 60,
\tag{3.7}
$$
*and for every $x \in G$, $\sup_{t \in [0, 1]} |\log v(\Phi(x, t)) - \log v_0(x)|^2 \le \int_0^1 \frac{|\nabla_g^2 u(\Phi(x, t))|_g^2}{v(\Phi(x, t))^4} \, dt$.*

*(b) (Backward flow.) For any regular value $t_0 \in (0, 1)$ of $u$ (a local variable, distinct from the collar depth $t_0$ of Lemma 2.2), running $X_u$ backward from $y \in \Sigma_{t_0}$ defines the open set $G^-_{t_0} \subset \Sigma_{t_0}$ of points whose trajectory $\gamma_y^-(t) = \Phi^-(y, t)$ reaches $t = 0$ (hence $\Sigma_0$) with $v(\gamma_y^-(t)) \in \bigl(\frac{1}{2} v(y), 2 v(y)\bigr)$ for all $t \in [0, t_0]$, and $B^-_{t_0} := \Sigma_{t_0} \setminus G^-_{t_0}$. On $G^-_{t_0} \times [0, t_0]$, $(\Phi^-)^*(v^2 \, dV_g) = v(y) \, dA_{t_0}(y) \, dt$, $(\Phi^-_0)^*(v_0 \, dA_0) = v(y) \, dA_{t_0}(y)$, and $\int_{B^-_{t_0}} v(y)^2 \, dA_{t_0}(y) \le 120$.*

*Proof.* (a) Since $v_0(x) > 0$, $W_\rho$ is compact, and $u(\gamma_x(t)) = t \in [0, 1]$, as long as $v(\gamma_x(t)) \ge \frac{1}{2} v_0(x)$ the curve stays inside the compact subset $\{v \ge \frac{1}{2} v_0(x)\} \subset W_\rho^+$ and cannot hit $\partial W_\rho = \Sigma_0 \sqcup S$ for $t \in (0, 1)$. Thus $\gamma_x$ extends smoothly up to $t_{\max}(x)$ itself, and for every $x \in B$ we have $v(\gamma_x(t_{\max}(x))) \in \{\frac{1}{2} v_0(x), 2 v_0(x)\}$. By continuous dependence and uniqueness for ODEs, $\mathcal{D}$ is open in $\Sigma_0 \times [0, 1]$, $G$ is open in $\Sigma_0$, and $\Phi$ is an injective smooth immersion (since $X_u$ is transverse to every level set of $u$ on $W_\rho^+$), hence a smooth embedding onto an open subset of $W_\rho^+$.

For (3.6), let $\omega := \iota_{\nabla_g u} dV_g$. Since $\Delta_g u = 0$, $d\omega = (\operatorname{div}_g \nabla_g u) \, dV_g = 0$. Moreover $\iota_{X_u} \omega = v^{-2} \iota_{\nabla u} \iota_{\nabla u} dV_g = 0$, so by Cartan's formula $\mathcal{L}_{X_u} \omega = d(\iota_{X_u} \omega) + \iota_{X_u} d\omega = 0$. Thus $\Phi_t^* \omega = \Phi_0^* \omega$ on $\Sigma_0$. Since $\omega|_{\Sigma_t} = v \, dA_t$ (with the orientation induced by $\nu = \nabla u / v$), this yields $\Phi_t^*(v \, dA_t) = v_0 \, dA_0$. Also $du \wedge \omega = v^2 \, dV_g$ (since $du(X_u) = 1$ and $\iota_{X_u}(v^2 dV_g) = \omega$), so pulling back by $\Phi$ gives $\Phi^*(v^2 \, dV_g) = dt \wedge v_0 \, dA_0$, proving (3.6). On $G$, $v_0(x)/v(\Phi_t(x)) \in (1/2, 2)$, giving the area comparison.

Along any trajectory $\gamma_x$ in $\mathcal{D}$, $\partial_t v = \langle \nabla v, \nabla u \rangle / v^2 = \nabla^2 u(\nu, \nu) / v$, so $|\partial_t (v^{1/2})| = \frac{|\partial_t v|}{2 v^{1/2}} \le \frac{|\nabla^2 u|}{2 v^{3/2}}$ and $|\partial_t \log v| \le \frac{|\nabla^2 u|}{v^2}$. For $x \in B$, since $\min(1 - 2^{-1/2}, \sqrt{2} - 1) = 1 - 2^{-1/2} > 1/4$, Cauchy--Schwarz on $[0, t_{\max}(x)]$ gives
$$
\frac{1}{16} v_0(x) \le \bigl|v(\gamma_x(t_{\max}(x)))^{1/2} - v_0(x)^{1/2}\bigr|^2 \le \frac{t_{\max}(x)}{4} \int_0^{t_{\max}(x)} \frac{|\nabla_g^2 u|^2}{v^3} \, dt \le \frac{1}{4} \int_0^{t_{\max}(x)} \frac{|\nabla_g^2 u|^2}{v^3} \, dt.
$$
Multiplying by $16 v_0(x) \, dA_0(x)$, integrating over $B$, and using (3.6) and (3.3) yields
$$
\int_B v_0^2 \, dA_0 \le 4 \int_{\Phi(\mathcal{D})} \frac{|\nabla_g^2 u|^2}{v^3} v^2 \, dV_g \le 4 \int_{W_\rho^+} \frac{|\nabla_g^2 u|^2}{v} \, dV_g \le 4 \cdot 28 = 112 < 120.
$$
For the second inequality in (3.7), on $G \times [0, 1]$ we have $v_0(x) < 2 v(\Phi(x, t))$, so by (3.6) and (3.3),
$$
\int_G \int_0^1 \frac{|\nabla_g^2 u|^2}{v^4} v_0^2 \, dt \, dA_0 \le 2 \int_G \int_0^1 \frac{|\nabla_g^2 u|^2}{v^3} v_0 \, dt \, dA_0 \le 2 \int_{W_\rho^+} \frac{|\nabla_g^2 u|^2}{v} \, dV_g \le 56 < 60.
$$
The bound on $\sup_t |\log v(\Phi(x, t)) - \log v_0(x)|^2$ follows from Cauchy--Schwarz on $|\partial_t \log v| \le |\nabla_g^2 u|/v^2$.

(b) The proof is identical, integrating $X_u$ backward on $[t_{\min}(y), t_0]$ from the regular level set $\Sigma_{t_0}$ (where $v > 0$ everywhere) and using the same identity $\mathcal{L}_{X_u} \omega = 0$. $\square$

### 3.4. Parameter choices and the three auxiliary harmonic functions

Fix the universal constants $\delta_0 := 10^{-5}$ and $c_1 := 10^{-5}$, and define the $\rho$-dependent scales
$$
\begin{aligned}
K &:= \rho^{-1/10000}, & M &:= (K\rho)^{-1} = \rho^{-9999/10000}, & R &:= K r_1 = H_*^{-1/2} \rho^{4999/10000}, \\
r_b &:= \rho^{5/10000} r_1 = H_*^{-1/2} \rho^{1001/2000}, & d &:= (c_1 \delta_0)^{-1} r_b = 10^{10} r_b, & \kappa &:= \rho^{1/10}, \\
\delta_{\mathrm{jump}} &:= \rho^{7/20}, & \Lambda_g &:= \rho^{-1/500}, & r_0 &:= r_1 / L_0^3.
\end{aligned}
\tag{3.8}
$$
Note the exact exponent relations (all verified in `verify.py`, Suite 1):
$$
M d = 10^{10} H_*^{-1/2} \rho^{-2497/5000}, \qquad \sqrt{d/\rho} = 10^5 H_*^{-1/4} \rho^{-999/4000}, \qquad \frac{R}{r_b} = \rho^{-3/5000}.
$$
For $\epsilon_0(\eta)$ sufficiently small, we have $0 < \rho < r_b < d < r_0 < r_1 < R$, $4R + 4d < \min(f_0/16, t_0/8)$, and $M d > 1$.

Call a point $p \in \Sigma_0$ (or its geodesic ball $B_d(p) := B_d^{\Sigma_0}(p)$) **good** if
$$
|S_d(p)|_g \le \kappa d^2, \qquad \text{where } S_d(p) := \{x \in B_d(p) : v_0(x) < M\},
\tag{3.9}
$$
and **bad** otherwise.

For any $p \in \Sigma_0$, work in Fermi-normal coordinates $(x_1, x_2, z)$ centered at $(p, 0)$ as in (3.1), so $d_{\Sigma_0}(x, p) = |x|$ on $B_{4d}(p)$ and $z = \rho - \tilde z$ is the global $g$-signed distance above $\Sigma_0$ (independent of $p$). Define the following smooth closed three-balls in $\operatorname{int}(F_{-\rho}) = \{z < 0\}$ (using Euclidean coordinate balls in $(x_1, x_2, z)$):
- $B_{1,1}(p) := \overline{B_{\delta_0 d/2}(-\delta_0 d, 0, -\delta_0 d)}$ and $B_{1,2}(p) := \overline{B_{\delta_0 d/2}(+\delta_0 d, 0, -\delta_0 d)}$;
- $B_{2,1}(p) := \overline{B_{\delta_0 d/2}(0, -\delta_0 d, -\delta_0 d)}$ and $B_{2,2}(p) := \overline{B_{\delta_0 d/2}(0, +\delta_0 d, -\delta_0 d)}$;
- $B_{3,1}(p) := \overline{B_{4\delta_0 d/5}(0, 0, -\delta_0 d)}$ and
  $$
  B_{3,2}(p) := F_{\mathrm{top}} \setminus \bigl\{(x, z) \in \Sigma_0 \times (-t_0/4, \rho] : z > -\zeta_p(x)\bigr\},
  $$
  where $\zeta_p \in C^\infty(\Sigma_0)$ is defined by $\zeta_p(x) := d - \bigl(d - \frac{3}{20}\delta_0 d\bigr) \chi\bigl(\frac{2 d_{\Sigma_0}(x, p)}{d} - 1\bigr)$ (using (2.1)).

Note that $\zeta_p$ is smooth everywhere on $\Sigma_0$ (it is identically $d$ on $B_{d/2}(p)$ and identically $\frac{3}{20}\delta_0 d$ on $\Sigma_0 \setminus B_d(p)$, and $d < f_0/16$ is well below the injectivity radius of $\Sigma_0$), and since $\frac{3}{20}\delta_0 d \le \zeta_p \le d < t_0/8$, $B_{3,2}(p)$ is a smooth closed three-ball in $\operatorname{int}(F_{-\rho})$ with boundary $\partial B_{3,2}(p) = \{z = -\zeta_p(x)\}$. For each $i \in \{1, 2, 3\}$, $B_{i,1}(p)$ and $B_{i,2}(p)$ are disjoint and both lie in $\{z \le -\frac{3}{20}\delta_0 d\}$, hence strictly below $z = -\frac{1}{10}\delta_0 d$ (since $B_{3,1}(p) \subset \{z \le -\frac{1}{5}\delta_0 d\} \cap \{|x| \le \frac{4}{5}\delta_0 d < d/2\} \cap \{z \ge -\frac{9}{5}\delta_0 d > -d\}$).

Set $M_{i,p} := \Omega \setminus \bigl(\operatorname{int} B_{i,1}(p) \cup \operatorname{int} B_{i,2}(p)\bigr)$. By minimizing Dirichlet energy over $H^1(M_{i,p})$ with prescribed Dirichlet traces on $\partial B_{i,1}(p) \cup \partial B_{i,2}(p)$ and standard elliptic regularity (the boundary components are pairwise disjoint and smooth), there exists a unique $w_{i,p} \in C^\infty(M_{i,p})$ satisfying
$$
\Delta_g w_{i,p} = 0 \text{ in } M_{i,p}, \qquad w_{i,p}|_{\partial B_{i,1}(p)} = 1, \qquad w_{i,p}|_{\partial B_{i,2}(p)} = 0, \qquad \partial_\upsilon w_{i,p}|_S = 0.
$$
When $p$ is fixed, we abbreviate $w_i := w_{i,p}$ and $M_i := M_{i,p}$.

**Lemma 3.4 (Properties of $w_1, w_2, w_3$).**
*For $\epsilon_0(\eta)$ sufficiently small, there exists $C = C(\eta) > 0$ such that:*
1. *(Energy and Stern bounds.) For every $p \in \Sigma_0$ and $i \in \{1, 2, 3\}$, $0 \le w_i \le 1$, and*
$$
\int_{M_i} |\nabla_g w_i|_g^2 \, dV_g \le C d, \qquad
\int_{M_i \cap \{|\nabla_g w_i| > 0\}} \frac{|\nabla_g^2 w_i|_g^2}{|\nabla_g w_i|_g} \, dV_g \le C.
\tag{3.10}
$$
2. *(Pairwise disjointness.) For any finite collection $\{p_1, \dots, p_k\} \subset \Sigma_0$ with $d_{\Sigma_0}(p_a, p_b) \ge 3d$ for all $a \neq b$, we have $\sum_{a=1}^k w_{3, p_a} \le 1$ on $W_\rho$. In particular, the sets $W_\rho \cap \{w_{3, p_a} > 1/2\}$ are pairwise disjoint.*
3. *(Sobolev and trace bounds.) On the slab $Q_d := B_d(0) \times [-\frac{1}{10}\delta_0 d, 0] \subset M_i$ (in Fermi-normal coordinates at $p$),*
$$
\int_{B_d(p)} |\nabla_g w_i|_g^2 \, dA_0 \le C, \qquad
\int_{Q_d} |\nabla_g w_i|_g^3 \, dV_g \le C, \qquad
\int_{Q_d} |\nabla_g^2 w_i|_g^{3/2} \, dV_g \le C.
\tag{3.11}
$$
4. *(Almost-Neumann bound on good balls.) If $p \in \Sigma_0$ is good (i.e., (3.9) holds), then for each $i \in \{1, 2, 3\}$,*
$$
\int_{B_d(p)} |\partial_z w_i| \, dA_0 \le C d \bigl((Md)^{-1/3} + \kappa^{1/2}\bigr) \le C d \mu, \qquad \text{where } \mu := \rho^{1/20}.
\tag{3.12}
$$

*Proof.* (1) By Lemma 2.3(b)(ii), $0 \le w_i \le 1$ and every regular level set of $w_i$ in $(0, 1)$ satisfies $\chi(\Sigma_t) \le 2$. For the energy bound, $w_i$ minimizes $\int_{M_i} |\nabla_g \varphi|_g^2 \, dV_g$ among $\varphi \in H^1(M_i)$ with $\varphi = 1$ on $\partial B_{i,1}$ and $\varphi = 0$ on $\partial B_{i,2}$. Let $\varphi$ be a smooth radial cutoff equal to $1$ on $B_{i,1}$ and $0$ outside the concentric coordinate ball of radius $\frac{9}{10}\delta_0 d$ (which lies strictly inside $\{z \le -\frac{1}{10}\delta_0 d\} \cap (M_i \cup B_{i,1})$, disjoint from $B_{i,2}$ and $S$). Then $|\nabla_g \varphi|_g \le C / (\delta_0 d)$ on a region of volume at most $C (\delta_0 d)^3$, giving $\int_{M_i} |\nabla_g w_i|^2 \, dV_g \le C d$ (recall $\delta_0 = 10^{-5}$ is fixed).

By the divergence theorem (using $\partial_\upsilon w_i = 0$ on $S$, $\partial_\upsilon w_i = |\nabla_g w_i|$ on $\partial B_{i,1}$, and $\partial_\upsilon w_i = -|\nabla_g w_i|$ on $\partial B_{i,2}$),
$$
\int_{\partial B_{i,2}} |\nabla_g w_i| \, dA_g = \int_{\partial B_{i,1}} |\nabla_g w_i| \, dA_g = \int_{M_i} |\nabla_g w_i|^2 \, dV_g \le C d.
$$
By (3.1), the coordinate spheres $\partial B_{1,1}, \partial B_{1,2}, \partial B_{2,1}, \partial B_{2,2}, \partial B_{3,1}$ have $|H| \le C/d$. Likewise, $|\nabla_{\Sigma_0} \zeta_p| \le C$ and $|\nabla_{\Sigma_0}^2 \zeta_p| \le C/d$, so the graph $\partial B_{3,2} = \{z = -\zeta_p(x)\}$ has $|H_{\partial B_{3,2}}| \le C/d$ everywhere (the ambient curvature of $F_{\mathrm{top}}$ is $O(1) \le C/d$). Applying Lemma 2.4 (specifically (2.6)) with $P_1 = S$ ($H_S \ge 0$), $P_+ = \partial B_{i,1}$, $P_0 = \partial B_{i,2}$ gives
$$
\int_{M_i \cap \{|\nabla_g w_i| > 0\}} \frac{|\nabla_g^2 w_i|_g^2}{2|\nabla_g w_i|_g} \, dV_g \le 4\pi + \frac{C}{d} \int_{\partial B_{i,1} \cup \partial B_{i,2}} |\nabla_g w_i| \, dA_g \le C',
$$
proving (3.10).

(2) For $a \neq b$, every point $(x, z) \in B_{3,1}(p_b)$ has $d_{\Sigma_0}(x, p_b) \le \frac{4}{5}\delta_0 d < d$, hence $d_{\Sigma_0}(x, p_a) \ge 3d - d = 2d > d$ (so $\zeta_{p_a}(x) = \frac{3}{20}\delta_0 d$), and $z \le -\frac{1}{5}\delta_0 d < -\frac{3}{20}\delta_0 d$. Thus $B_{3,1}(p_b) \subset \operatorname{int} B_{3,2}(p_a)$ for all $a \neq b$. Set $U := \Omega \setminus \bigcup_{b=1}^k \operatorname{int} B_{3,1}(p_b)$ (connected), and extend each $w_{3, p_a}$ by $0$ on $B_{3,2}(p_a)$ to obtain $\tilde w_a \in H^1(U) \cap C^0(U)$. For any nonnegative $\varphi \in H^1(U)$ vanishing on $\bigcup_{b=1}^k \partial B_{3,1}(p_b)$, since $M_{3, p_a} \subset U$ and $\tilde w_a \equiv 0$ on $U \setminus M_{3, p_a}$, Green's identity on $M_{3, p_a}$ yields
$$
\int_U \langle \nabla_g \tilde w_a, \nabla_g \varphi \rangle_g \, dV_g = \int_{\partial B_{3,2}(p_a)} \varphi \, \partial_\upsilon w_{3, p_a} \, dA_g \le 0,
$$
because $\varphi = 0$ on $\partial B_{3,1}(p_a)$, $\partial_\upsilon w_{3, p_a} = 0$ on $S$, and $\partial_\upsilon w_{3, p_a} = -|\nabla_g w_{3, p_a}| \le 0$ on $\partial B_{3,2}(p_a)$. Put $W := \sum_{a=1}^k \tilde w_a \in H^1(U) \cap C^0(U)$. On each $\partial B_{3,1}(p_b)$, $\tilde w_b = 1$ and $\tilde w_a = 0$ for $a \neq b$, so $W = 1$. Testing with $\varphi := (W - 1)_+$ gives $\int_U |\nabla_g (W - 1)_+|_g^2 \, dV_g = \int_U \langle \nabla_g W, \nabla_g (W - 1)_+ \rangle_g \, dV_g \le 0$. Since $U$ is connected and $(W - 1)_+ = 0$ on $\partial B_{3,1}(p_1)$, we obtain $W \le 1$ on $U \supset W_\rho$.

(3) Rescale by $X = (Y, Z) = (x/d, z/d)$ and $\hat g := d^{-2} g$ on the fixed cylinder $Q_1 := B_1(0) \times [-h, 0]$, where $h := \frac{1}{10}\delta_0$. By (3.1), $\|\hat g - \delta\|_{C^3(Q_1)} \le C d$. Note that all three integrals in (3.11) are scale-invariant under $(g, w_i) \mapsto (\hat g, \hat w_i)$ with $\hat w_i(X) := w_i(d X)$, while (3.10) becomes $\int_{Q_1} |\nabla_{\hat g} \hat w_i|^2 \, dV_{\hat g} \le C$ and $\int_{Q_1 \cap \{|\nabla_{\hat g} \hat w_i| > 0\}} |\nabla_{\hat g}^2 \hat w_i|^2 / |\nabla_{\hat g} \hat w_i| \, dV_{\hat g} \le C$. For $\varepsilon > 0$, set $\hat f_\varepsilon := (|\nabla_{\hat g} \hat w_i|_{\hat g}^2 + \varepsilon^2)^{1/4} \in C^\infty(\overline{Q_1})$. Since $|\nabla_{\hat g}(|\nabla_{\hat g} \hat w_i|^2)| \le 2 |\nabla_{\hat g} \hat w_i| |\nabla_{\hat g}^2 \hat w_i|$, we have pointwise everywhere on $Q_1$:
$$
|\nabla_{\hat g} \hat f_\varepsilon|_{\hat g}^2 = \frac{|\nabla_{\hat g}(|\nabla_{\hat g} \hat w_i|^2)|_{\hat g}^2}{16 (|\nabla_{\hat g} \hat w_i|_{\hat g}^2 + \varepsilon^2)^{3/2}}
\le \frac{|\nabla_{\hat g}^2 \hat w_i|_{\hat g}^2}{4 |\nabla_{\hat g} \hat w_i|_{\hat g}} \, \mathbf{1}_{\{|\nabla_{\hat g} \hat w_i| > 0\}}.
\tag{3.13}
$$
Thus $\|\nabla_0 \hat f_\varepsilon\|_{L^2(Q_1)} \le C$, and for $\varepsilon \in (0, 1]$, $\|\hat f_\varepsilon\|_{L^2(Q_1)}^2 \le \int_{Q_1} (|\nabla_{\hat g} \hat w_i| + 1) \, dX \le C$ by Cauchy--Schwarz. By the 3D Sobolev embedding $H^1(Q_1) \hookrightarrow L^6(Q_1)$, $\|\hat f_\varepsilon\|_{L^6(Q_1)} \le C$ uniformly in $\varepsilon \in (0, 1]$. For every $Y \in B_1(0)$ and $Z \in [-h, 0]$, $\hat f_\varepsilon(Y, 0)^4 \le \hat f_\varepsilon(Y, Z)^4 + 4 \int_{-h}^0 \hat f_\varepsilon^3 |\partial_Z \hat f_\varepsilon| \, d\tau$; averaging over $Z \in [-h, 0]$, integrating over $Y \in B_1(0)$, and applying Cauchy--Schwarz yields
$$
\int_{B_1(0)} \hat f_\varepsilon(Y, 0)^4 \, dY \le \frac{1}{h} \|\hat f_\varepsilon\|_{L^4(Q_1)}^4 + 4 \|\hat f_\varepsilon\|_{L^6(Q_1)}^3 \|\partial_Z \hat f_\varepsilon\|_{L^2(Q_1)} \le C.
$$
Letting $\varepsilon \to 0^+$ gives the first two bounds in (3.11) (since $\hat f_\varepsilon^4 \to |\nabla_{\hat g} \hat w_i|^2$ and $\hat f_\varepsilon^6 \to |\nabla_{\hat g} \hat w_i|^3$). For the third, by Lemma 2.5(a) and Hölder's inequality with exponents $4/3$ and $4$,
$$
\int_{Q_1} |\nabla_{\hat g}^2 \hat w_i|^{3/2} \, dV_{\hat g}
\le \left(\int_{Q_1 \cap \{|\nabla_{\hat g} \hat w_i| > 0\}} \frac{|\nabla_{\hat g}^2 \hat w_i|^2}{|\nabla_{\hat g} \hat w_i|} \, dV_{\hat g}\right)^{3/4}
\left(\int_{Q_1} |\nabla_{\hat g} \hat w_i|^3 \, dV_{\hat g}\right)^{1/4} \le C.
$$

(4) First observe a general flow estimate for $f_i := |\nabla_g w_i|_g^{1/2}$: setting $f_{i,\varepsilon} := (|\nabla_g w_i|_g^2 + \varepsilon^2)^{1/4}$, for $x \in G$ we have $|\partial_t f_{i,\varepsilon}(\Phi(x, t))| \le |\nabla_g f_{i,\varepsilon}| / v$, so by Cauchy--Schwarz, (3.6), (3.13) (in unscaled form), (3.10), and Fatou's lemma as $\varepsilon \to 0^+$,
$$
\int_{G \cap \{v_0 \ge M\}} \!\left(\sup_{t \in [0, 1]} \bigl|f_i(\Phi(x, t)) - f_i(x)\bigr|\right)^2 dA_0(x)
\le \frac{1}{M} \int_{W_\rho \cap \{|\nabla_g w_i| > 0\}} \frac{|\nabla_g^2 w_i|_g^2}{4|\nabla_g w_i|_g} \, dV_g \le \frac{C}{M}.
\tag{3.14}
$$
Now set $\Lambda := (Md)^{1/3} > 1$ and partition $B_d(p)$ into $E_1 := S_d(p)$, $E_2 := B \cap (B_d(p) \setminus S_d(p))$, $E_3 := \{x \in G \cap B_d(p) \setminus S_d(p) : |\nabla_g w_i(x)|_g > \Lambda / (4d)\}$, $E_4 := \{x \in G \cap B_d(p) \setminus S_d(p) : |\nabla_g w_i(x)|_g \le \Lambda / (4d) \text{ and } \sup_{t \in [0, 1]} |\nabla_g w_i(\Phi(x, t))|_g > \Lambda / d\}$, and $G' := (G \cap B_d(p) \setminus S_d(p)) \setminus (E_3 \cup E_4)$.

Using (3.9), (3.7), and (3.11), we have $|E_1|_g \le \kappa d^2$, $|E_2|_g \le 120 / M^2$, so Cauchy--Schwarz gives $\int_{E_1 \cup E_2} |\partial_z w_i| \, dA_0 \le C (|E_1|_g + |E_2|_g)^{1/2} \le C d (\kappa^{1/2} + (Md)^{-1})$. On $E_3$, $\int_{E_3} |\partial_z w_i| \, dA_0 \le \frac{4d}{\Lambda} \int_{B_d(p)} |\nabla_g w_i|^2 \, dA_0 \le C d \Lambda^{-1}$. On $E_4$, $\sup_t |f_i(\Phi(x, t)) - f_i(x)| \ge \frac{1}{2}\sqrt{\Lambda/d}$, so (3.14) gives $|E_4|_g \le \frac{C d}{\Lambda M} = \frac{C d^2}{\Lambda M d}$, and Cauchy--Schwarz with (3.11) gives $\int_{E_4} |\partial_z w_i| \, dA_0 \le C d (\Lambda M d)^{-1/2}$.

On $G'$, let $\nu := \nabla_g u / v$. At $t = 0$, $\nu(x) = \partial_z$, so $\langle \nabla_g w_i, \nu \rangle(x) = \partial_z w_i(x)$; at $t = 1$, $\Phi(x, 1) \in S$ and $\nu(\Phi(x, 1)) = \upsilon$, so $\langle \nabla_g w_i, \nu \rangle(\Phi(x, 1)) = \partial_\upsilon w_i(\Phi(x, 1)) = 0$. Since $\nabla_X \nu = v^{-1}\bigl(\nabla_X \nabla u - \langle \nabla_X \nabla u, \nu \rangle \nu\bigr)$, we have $|\nabla_g \nu|_g \le |\nabla_g^2 u|_g / v$. Differentiating along $\Phi(x, t)$ (where $|\dot\gamma_x|_g = 1/v$ and $|\nabla_g w_i|_g \le \Lambda / d$) gives
$$
|\partial_z w_i(x)| \le \int_0^1 \!\left(\frac{|\nabla_g^2 w_i|_g}{v} + \frac{\Lambda}{d} \frac{|\nabla_g^2 u|_g}{v^2}\right) dt.
$$
Squaring, integrating over $G'$ (using $v_0 \ge M$, (3.6), Lemma 2.5(a), $|\nabla_g^2 w_i|^2 \le \frac{\Lambda}{d} \frac{|\nabla_g^2 w_i|^2}{|\nabla_g w_i|} \mathbf{1}_{\{|\nabla_g w_i| > 0\}}$ a.e. on $\Phi(G' \times [0, 1])$, (3.10), and (3.7)) yields
$$
\int_{G'} |\partial_z w_i|^2 \, dA_0 \le \frac{2}{M} \cdot \frac{\Lambda}{d} C + \frac{2 \Lambda^2}{d^2 M^2} \cdot 60 \le C' \!\left(\frac{\Lambda}{Md} + \frac{\Lambda^2}{(Md)^2}\right).
$$
Since $|G'|_g \le C d^2$ and $\Lambda = (Md)^{1/3}$ with $Md > 1$, Cauchy--Schwarz gives $\int_{G'} |\partial_z w_i| \, dA_0 \le C d (Md)^{-1/3}$. Combining all five pieces and noting $(Md)^{-1/3} \le C \rho^{2497/15000} \le C \rho^{1/20} = C \kappa^{1/2}$ (since $2497/15000 > 750/15000 = 1/20$) proves (3.12). $\square$

Next we compare $w_1, w_2, w_3$ on a good ball with Neumann reference functions and derive explicit dipole and localization bounds.

**Lemma 3.5 (Reference functions and error bounds).**
*There exists a universal constant $c_0 \in \bigl[\frac{3}{8\sqrt{2}}, \frac{10}{3}\bigr] \subset \bigl(\frac{1}{4}, \frac{10}{3}\bigr]$ (set $a_0 := c_0 / \delta_0$) such that, for $\epsilon_0(\eta)$ sufficiently small and every good point $p \in \Sigma_0$, there exist functions $w_i^{\mathrm{ref}} \in C^\infty\bigl(\overline{B_{d/4}(0)} \times [-\frac{1}{10}\delta_0 d, 0]\bigr)$ ($i = 1, 2, 3$, in Fermi-normal coordinates $(x_1, x_2, z)$ at $p$) satisfying $\partial_z w_i^{\mathrm{ref}}(x, 0) = 0$ and, for $e_i := w_i - w_i^{\mathrm{ref}}$:*
1. *For $i \in \{1, 2\}$ and all $x \in \overline{B_{r_b}(0)}$ (where $\nabla_0$ is the Euclidean gradient in $(x_1, x_2, z)$ and $\{\hat e_1, \hat e_2\}$ is the Gram--Schmidt $g$-orthonormalization of $\{\partial_{x_1}, \partial_{x_2}\}$ at $(x, 0)$),*
$$
\left|\nabla_0 w_i^{\mathrm{ref}}(x, 0) + \frac{a_0}{d} \partial_{x_i}\right| \le \frac{a_0}{40 d}, \qquad
\left|\nabla_g w_i^{\mathrm{ref}}(x, 0) + \frac{a_0}{d} \hat e_i\right|_g \le \frac{a_0}{40 d}.
\tag{3.15}
$$
2. *For all $x \in \overline{B_{r_b}(0)}$, $w_3^{\mathrm{ref}}(x, 0) \ge \frac{17}{20}$.*
3. *For each $i \in \{1, 2, 3\}$, with $\mu = \rho^{1/20}$,*
$$
\frac{1}{d^2} \int_{B_{d/4}(0)} |e_i(x, 0)| \, dx \le C \mu^{1/2} = C \rho^{1/40}, \qquad
\frac{1}{d} \int_{B_{d/4}(0)} |\nabla_0 e_i(x, 0)| \, dx \le C \mu^{1/5} = C \rho^{1/100}.
\tag{3.16}
$$

*Proof.* Work in rescaled Fermi-normal coordinates $X = (Y_1, Y_2, Z) = (x_1/d, x_2/d, z/d)$ with $\hat g := d^{-2} g$ and $\hat w_i(X) := w_i(dX)$. By (3.1), $\|\hat g - \delta\|_{C^3} \le C d$ on $\overline{B_{1/2}^-} := \{|X| \le 1/2, \, Z \le 0\}$. Set $\hat B_{i,j} := d^{-1} B_{i,j}(p)$ for $(i, j) \neq (3, 2)$, and define the bounded Lipschitz domains $D_i := B_{1/2}^- \setminus (\hat B_{i,1} \cup \hat B_{i,2})$ ($i = 1, 2$) and $D_3 := B_{1/2}^- \setminus \hat B_{3,1}$ (note $\overline{D_3}$ is disjoint from $d^{-1} B_{3,2}(p)$ since $\zeta_p \equiv d > d/2$ on $B_{d/2}(p)$). Put $\Gamma_N := B_{1/2}(0) \times \{0\}$ and $\Gamma_{D, i} := \partial D_i \setminus \Gamma_N$, and let $H^1_{0, \Gamma_{D, i}}(D_i)$ be the subspace of $H^1(D_i)$ with zero trace on $\Gamma_{D, i}$.

*Step 1 (Definition of $\hat w_i^{\mathrm{ref}}$ and error bounds (3.16)).* Let $\hat w_i^{\mathrm{ref}}$ be the unique minimizer of $\int_{D_i} |\nabla_{\hat g} \varphi|_{\hat g}^2 \, dV_{\hat g}$ in $\hat w_i + H^1_{0, \Gamma_{D, i}}(D_i)$. By truncation $\min(\max(\varphi, 0), 1)$, we have $0 \le \hat w_i^{\mathrm{ref}} \le 1$, and by minimality and (3.10), $\int_{D_i} |\nabla_{\hat g} \hat w_i^{\mathrm{ref}}|_{\hat g}^2 \, dV_{\hat g} \le \int_{D_i} |\nabla_{\hat g} \hat w_i|_{\hat g}^2 \, dV_{\hat g} \le C$. Set $\hat e_i := \hat w_i - \hat w_i^{\mathrm{ref}} \in H^1_{0, \Gamma_{D, i}}(D_i)$, so $|\hat e_i| \le 1$. Because $\hat w_i \in C^\infty(\overline{D_i})$ is $\hat g$-harmonic and $\hat w_i^{\mathrm{ref}}$ is weakly $\hat g$-harmonic against $H^1_{0, \Gamma_{D, i}}(D_i)$, Green's identity and (3.12) yield
$$
\int_{D_i} |\nabla_{\hat g} \hat e_i|_{\hat g}^2 \, dV_{\hat g}
= \int_{D_i} \langle \nabla_{\hat g} \hat w_i, \nabla_{\hat g} \hat e_i \rangle_{\hat g} \, dV_{\hat g}
= \int_{\Gamma_N} \hat e_i \, \partial_Z \hat w_i \, dA_{\hat g}
\le \int_{\Gamma_N} |\partial_Z \hat w_i| \, dA_{\hat g} \le C \mu.
$$
By Poincaré's inequality on $D_i$ (as $\hat e_i = 0$ on $\Gamma_{D, i}$), $\|\hat e_i\|_{L^2(D_i)} \le C \|\nabla_0 \hat e_i\|_{L^2(D_i)} \le C \mu^{1/2}$.

Consider the nested slabs $Q_0 := B_{1/4}(0) \times [-\frac{1}{10}\delta_0, 0] \subset Q'_0 := B_{3/8}(0) \times [-\frac{3}{20}\delta_0, 0] \subset Q''_0 := B_{7/16}(0) \times [-\frac{9}{50}\delta_0, 0]$. Since $(7/16)^2 + (9\delta_0/50)^2 < 1/4$ and every $\hat B_{i,j}$ has $Z \le -\frac{1}{5}\delta_0 < -\frac{9}{50}\delta_0$, $\overline{Q''_0}$ lies in $D_i \cup \Gamma_N$ at fixed positive distance from $\Gamma_{D, i}$ (and from the corner $\partial B_{1/2}(0) \times \{0\}$). Since $\hat w_i^{\mathrm{ref}}$ satisfies $\Delta_{\hat g} \hat w_i^{\mathrm{ref}} = 0$ and $\partial_Z \hat w_i^{\mathrm{ref}} = 0$ on $Z = 0$ (recall $\hat g_{Za} = 0$, $\hat g_{ZZ} = 1$) with $0 \le \hat w_i^{\mathrm{ref}} \le 1$, standard boundary Neumann elliptic regularity implies $\hat w_i^{\mathrm{ref}} \in C^\infty(\overline{Q'_0})$ and $\|\hat w_i^{\mathrm{ref}}\|_{C^3(\overline{Q'_0})} \le C$.

Combining this with (3.11) (and $|D^2 \hat w_i| \le C |\nabla_{\hat g}^2 \hat w_i| + C d |\nabla_{\hat g} \hat w_i|$) gives $\|D^2 \hat e_i\|_{L^{3/2}(Q_0)} \le C$. For $h = \frac{1}{10}\delta_0$, averaging $|\hat e_i(Y, 0)| \le |\hat e_i(Y, Z)| + \int_{-h}^0 |\partial_Z \hat e_i| \, d\tau$ over $Z \in [-h, 0]$ and integrating over $Y \in B_{1/4}(0)$ gives $\int_{B_{1/4}} |\hat e_i(Y, 0)| \, dY \le C (\|\hat e_i\|_{L^2(Q_0)} + \|\nabla_0 \hat e_i\|_{L^2(Q_0)}) \le C \mu^{1/2}$. Next, set $s := \mu^{3/5} = \rho^{3/100} < h$ (for $\rho$ small). Averaging $|\nabla_0 \hat e_i(Y, 0)| \le |\nabla_0 \hat e_i(Y, Z)| + \int_{-s}^0 |D^2 \hat e_i(Y, \tau)| \, d\tau$ over $Z \in [-s, 0]$, integrating over $Y \in B_{1/4}(0)$, and applying Hölder's inequality on $Q_s := B_{1/4}(0) \times [-s, 0]$ (of volume $\frac{\pi}{16} s$) yields
$$
\int_{B_{1/4}(0)} |\nabla_0 \hat e_i(Y, 0)| \, dY
\le \frac{|Q_s|^{1/2}}{s} \|\nabla_0 \hat e_i\|_{L^2(Q_s)} + |Q_s|^{1/3} \|D^2 \hat e_i\|_{L^{3/2}(Q_s)}
\le C \bigl(s^{-1/2} \mu^{1/2} + s^{1/3}\bigr) = 2 C \mu^{1/5}.
$$
Rescaling $w_i^{\mathrm{ref}}(x, z) := \hat w_i^{\mathrm{ref}}(x/d, z/d)$ yields (3.16).

*Step 2 (Comparison with the Euclidean reference function).* Let $w_i^0$ minimize $\int_{D_i} |\nabla_0 \varphi|^2 \, dX$ in $\hat w_i + H^1_{0, \Gamma_{D, i}}(D_i)$, and put $\eta_i := \hat w_i^{\mathrm{ref}} - w_i^0 \in H^1_{0, \Gamma_{D, i}}(D_i)$. Subtracting the two weak equations and testing with $\eta_i$ gives
$$
\int_{D_i} |\nabla_0 \eta_i|^2 \, dX = \int_{D_i} \bigl(\delta^{jk} - \sqrt{\det \hat g}\,\hat g^{jk}\bigr) \partial_j \hat w_i^{\mathrm{ref}} \, \partial_k \eta_i \, dX
\le C d \, \|\nabla_0 \hat w_i^{\mathrm{ref}}\|_{L^2(D_i)} \|\nabla_0 \eta_i\|_{L^2(D_i)},
$$
so $\|\eta_i\|_{L^2(D_i)} \le C \|\nabla_0 \eta_i\|_{L^2(D_i)} \le C d$. On $Q'_0$, $\partial_Z \eta_i|_{Z=0} = 0$ and $\Delta_0 \eta_i = (\Delta_0 - \Delta_{\hat g}) \hat w_i^{\mathrm{ref}}$ satisfies $\|\Delta_0 \eta_i\|_{C^1(\overline{Q'_0})} \le C d \|\hat w_i^{\mathrm{ref}}\|_{C^3(\overline{Q'_0})} \le C d$. By boundary Neumann elliptic regularity on $Q_0 \subset Q'_0$, $\|\eta_i\|_{C^1(\overline{Q_0})} \le C d$.

*Step 3 (Explicit Euclidean dipole and localization bounds).* Recall the elementary mean-value gradient estimate for any Euclidean-harmonic function $h$ on $B_r(X_0) \subset \mathbb{R}^3$: $|\nabla_0 h(X_0)| = \bigl||B_r|^{-1} \int_{\partial B_r(X_0)} h \nu \, dS\bigr| \le \frac{3}{r} \|h\|_{L^\infty(B_r(X_0))}$.

Even reflection $\tilde w_i^0(Y, Z) := w_i^0(Y, -|Z|)$ yields a classical Euclidean-harmonic function (with $0 \le \tilde w_i^0 \le 1$) on the reflected domain in $B_{1/2}(0)$ with continuous boundary data $g_b(Y, Z) := \hat w_i(Y, -|Z|) \in [0, 1]$ on $\partial B_{1/2}(0)$.

Consider $i = 1$ (the case $i = 2$ follows identically by rotating $(Y_1, Y_2)$ by $\pi/2$). In $\mathbb{R}^3$, put $q_1 := (-1, 0, -1)$, $q_1^* := (-1, 0, 1)$, $q_2 := (1, 0, -1)$, $q_2^* := (1, 0, 1)$, $U_1 := \overline{B_{1/2}(q_1)} \cup \overline{B_{1/2}(q_1^*)}$, and $U_2 := \overline{B_{1/2}(q_2)} \cup \overline{B_{1/2}(q_2^*)}$. These four closed balls are pairwise disjoint, lie in $B_2(0)$ (since $\sqrt{2} + 1/2 < 2$), and are disjoint from $\overline{B_{9/10}(0)}$ (since $\sqrt{2} - 1/2 > 9/10$). Let $w_{\mathrm{dip}}^\infty$ be the harmonic function on $\mathbb{R}^3 \setminus (U_1 \cup U_2)$ equal to $1$ on $\partial U_1$, $0$ on $\partial U_2$, and vanishing at infinity (obtained as the increasing limit as $L \to \infty$ of the Dirichlet solutions on $B_L(0) \setminus (U_1 \cup U_2)$ vanishing on $\partial B_L(0)$). Comparing with $\frac{1}{2}|X - q_1|^{-1} + \frac{1}{2}|X - q_1^*|^{-1}$ gives $0 \le w_{\mathrm{dip}}^\infty(X) \le 2/|X|$ for $|X| \ge 4$ (since $|X - q_1|, |X - q_1^*| \ge |X| - \sqrt{2} > |X|/2$). By reflection symmetry in $X_2$ and $X_3$, $\partial_{X_2} w_{\mathrm{dip}}^\infty(0) = \partial_{X_3} w_{\mathrm{dip}}^\infty(0) = 0$. Define $c_0 := -\partial_{X_1} w_{\mathrm{dip}}^\infty(0)$. Since $0 \le w_{\mathrm{dip}}^\infty \le 1$ on $B_{9/10}(0)$, we have $c_0 \le \frac{3}{9/10} = \frac{10}{3}$. For the lower bound, on $\{X_1 < 0\} \setminus U_1$ set $\alpha(X) := w_{\mathrm{dip}}^\infty(X_1, X_2, X_3) - w_{\mathrm{dip}}^\infty(-X_1, X_2, X_3)$ and
$$
\beta_{\mathrm{dip}}(X) := \frac{3}{8}\!\left(\frac{1}{|X - q_1|} + \frac{1}{|X - q_1^*|} - \frac{1}{|X - q_2|} - \frac{1}{|X - q_2^*|}\right).
$$
Both are harmonic on $\{X_1 < 0\} \setminus U_1$, vanish on $\{X_1 = 0\}$, and tend to $0$ at infinity. On $\partial B_{1/2}(q_1)$, $|X - q_1| = 1/2$ and $|X - q_1^*| \ge 3/2$, so $\beta_{\mathrm{dip}} \le \frac{3}{8}(2 + \frac{2}{3}) = 1 = \alpha$, and symmetrically on $\partial B_{1/2}(q_1^*)$. By the maximum principle, $\alpha \ge \beta_{\mathrm{dip}}$ on $\{X_1 < 0\} \setminus U_1$. Since $\alpha(0) = \beta_{\mathrm{dip}}(0) = 0$, differentiating at $0$ gives $2 c_0 = -\partial_{X_1} \alpha(0) \ge -\partial_{X_1} \beta_{\mathrm{dip}}(0) = \frac{3}{8} \cdot \frac{4}{2^{3/2}} = \frac{3}{4\sqrt{2}}$, so $c_0 \ge \frac{3}{8\sqrt{2}} > \frac{1}{4}$.

Now put $\hat U := \delta_0 (U_1 \cup U_2) \subset B_{2\delta_0}(0)$ and let $H_{g_b}$ be the harmonic extension of $g_b$ to $B_{1/2}(0)$, with $\bar g := H_{g_b}(0) \in [0, 1]$. Decompose $\tilde w_1^0$ on $B_{1/2}(0) \setminus \hat U$ as
$$
\tilde w_1^0 = w_{\mathrm{dip}} + \bar g h_0 + (H_{g_b} - \bar g - \tilde r),
$$
where $w_{\mathrm{dip}}, h_0, \tilde r$ are harmonic on $B_{1/2}(0) \setminus \hat U$ with: $w_{\mathrm{dip}} = 1$ on $\delta_0 \partial U_1$ and $0$ on $\delta_0 \partial U_2 \cup \partial B_{1/2}$; $h_0 = 0$ on $\partial \hat U$ and $1$ on $\partial B_{1/2}$; $\tilde r = H_{g_b} - \bar g$ on $\partial \hat U$ and $0$ on $\partial B_{1/2}$. By symmetry of $\hat U$ and $B_{1/2}$ in all three coordinate axes, $h_0$ is even in each variable, so $\nabla_0 h_0(0) = 0$. Since $1/(2\delta_0) = 50000 \ge 4$, we have $0 \le w_{\mathrm{dip}}^\infty(\cdot/\delta_0) \le 4\delta_0$ on $\partial B_{1/2}$, so $|w_{\mathrm{dip}}(X) - w_{\mathrm{dip}}^\infty(X/\delta_0)| \le 4\delta_0$ on $B_{1/2} \setminus \hat U$. Since $0 \le H_{g_b} \le 1$ on $B_{1/2}$, $|\nabla_0 H_{g_b}| \le \frac{3}{1/4} = 12$ on $B_{1/4}$, hence $|H_{g_b} - \bar g| \le 24\delta_0$ on $B_{2\delta_0}$; by the maximum principle $|\tilde r| \le 24\delta_0$ on $B_{1/2} \setminus \hat U$, so $|H_{g_b} - \bar g - \tilde r| \le 48\delta_0$ on $B_{9\delta_0/10}(0)$. Applying the gradient estimate on $B_{9\delta_0/10}(0)$ to $w_{\mathrm{dip}} - w_{\mathrm{dip}}^\infty(\cdot/\delta_0) + H_{g_b} - \bar g - \tilde r$ (bounded by $52\delta_0$) yields
$$
\bigl|\nabla_0 \tilde w_1^0(0) + a_0 \partial_{Y_1}\bigr| \le \frac{3}{9\delta_0/10} \cdot 52\delta_0 = \frac{520}{3} < 250 = \frac{1}{400 \delta_0} < \frac{a_0}{100},
$$
since $\delta_0 = 10^{-5}$ and $c_0 > 1/4$. Moreover, since $0 \le \tilde w_1^0 \le 1$ is harmonic on $B_{9\delta_0/10}(0)$, on $B_{9\delta_0/20}(0)$ each $|\partial_j \tilde w_1^0| \le \frac{20}{3\delta_0}$, and on $B_{\delta_0/10}(0)$ each $|\partial_k \partial_j \tilde w_1^0| \le \frac{3}{7\delta_0/20} \cdot \frac{20}{3\delta_0} = \frac{400}{7\delta_0^2}$, so $|D^2 \tilde w_1^0| \le \frac{1200}{7\delta_0^2} < \frac{180}{\delta_0^2}$. Thus for $|Y| \le c_1 \delta_0$ ($c_1 = 10^{-5}$), $|\nabla_0 \tilde w_1^0(Y, 0) - \nabla_0 \tilde w_1^0(0)| \le \frac{180 c_1}{\delta_0} < \frac{1}{400\delta_0} < \frac{a_0}{100}$. Since $\|\eta_1\|_{C^1(Q_0)} \le C d$ and $\|\hat g - \delta\|_{C^0(Q_0)} \le C d$, for $\rho$ (hence $d$) sufficiently small the perturbation and Gram--Schmidt terms are at most $\frac{a_0}{200}$. As $\frac{1}{100} + \frac{1}{100} + \frac{1}{200} = \frac{1}{40}$, both inequalities in (3.15) follow upon rescaling.

For $i = 3$, put $q_0 := (0, 0, -\delta_0)$ and $q_0^* := (0, 0, \delta_0)$, and compare $\tilde w_3^0$ on $B_{1/2}(0) \setminus (\overline{B_{4\delta_0/5}(q_0)} \cup \overline{B_{4\delta_0/5}(q_0^*)})$ with the harmonic function
$$
\beta_3(X) := \frac{3}{5}\!\left(\frac{4\delta_0/5}{|X - q_0|} + \frac{4\delta_0/5}{|X - q_0^*|}\right) - 4\delta_0.
$$
On $\partial B_{4\delta_0/5}(q_0)$, $|X - q_0^*| \ge \frac{6}{5}\delta_0$, so $\beta_3 \le \frac{3}{5}(1 + \frac{2}{3}) - 4\delta_0 < 1 = \tilde w_3^0$ (and symmetrically on $\partial B_{4\delta_0/5}(q_0^*)$). On $\partial B_{1/2}(0)$, $|X - q_0|, |X - q_0^*| \ge \frac{1}{2} - \delta_0 > \frac{1}{4}$, so $\beta_3 < \frac{96}{25}\delta_0 - 4\delta_0 < 0 \le \tilde w_3^0$. By the maximum principle $\tilde w_3^0 \ge \beta_3$. For $|Y| \le c_1 \delta_0$, $|(Y, 0) - q_0| \le (1 + c_1)\delta_0$, so $\tilde w_3^0(Y, 0) \ge \frac{24}{25(1 + c_1)} - 4\delta_0 > \frac{9}{10}$. Subtracting $|\eta_3| \le C d < \frac{1}{20}$ (for small $\rho$) gives $w_3^{\mathrm{ref}}(x, 0) \ge \frac{17}{20}$. $\square$

### 3.5. Local median-oscillation lemma on good balls

Define $g_0 := \log \max(v_0, M) \in W^{1,\infty}(\Sigma_0)$. Since $\nabla_{\Sigma_0} g_0 = v_0^{-1} \nabla_{\Sigma_0} v_0$ a.e. on $\{v_0 > M\}$ and $0$ a.e. on $\{v_0 \le M\}$, (3.5) and (3.8) give
$$
\int_{\Sigma_0} |\nabla_{\Sigma_0} g_0|_g^2 \, dA_0 \le \frac{1}{M} \int_{\Sigma_0} \frac{|\nabla_{\Sigma_0} v_0|_g^2}{v_0} \, dA_0 \le \frac{4 C_1}{M \rho} = 4 C_1 K.
\tag{3.17}
$$
For any Borel subset $Q \subset \Sigma_0$ with $|Q|_g > 0$, define its median $\operatorname{med}_Q(g_0) := \inf\{t \in \mathbb{R} : |Q \cap \{g_0 \le t\}|_g \ge \frac{1}{2}|Q|_g\}$; by continuity of measure, both $|Q \cap \{g_0 \le \operatorname{med}_Q(g_0)\}|_g \ge \frac{1}{2}|Q|_g$ and $|Q \cap \{g_0 \ge \operatorname{med}_Q(g_0)\}|_g \ge \frac{1}{2}|Q|_g$. For each $p \in \Sigma_0$, set
$$
E_p := \int_{W_\rho \cap \{w_{3, p} > 1/2\} \cap \{v > 0\}} \frac{|\nabla_g^2 u|_g^2}{v} \, dV_g \le 28.
\tag{3.18}
$$

**Lemma 3.6 (Local median oscillation).**
*For $\epsilon_0(\eta)$ sufficiently small, there exists $C = C(\eta) > 0$ such that for every good point $p \in \Sigma_0$ and any two Borel subsets $Q, Q' \subset B_{r_b/2}^{\Sigma_0}(p)$ with $|Q|_g, |Q'|_g \ge \frac{1}{128} r_b^2$,*
$$
\bigl|\operatorname{med}_Q(g_0) - \operatorname{med}_{Q'}(g_0)\bigr| \le C \sqrt{E_p} + C \rho^{19/10000}.
\tag{3.19}
$$

*Proof.* Fix a good point $p \in \Sigma_0$ and work in Fermi-normal coordinates $(x_1, x_2, z)$ centered at $(p, 0)$ (so $B_r^{\Sigma_0}(p) = B_r(0)$ for $r \le 4d$, and $(1 - Cd)\delta \le h_\rho \le (1 + Cd)\delta$ on $B_{4d}(0)$). Write $w_i := w_{i,p}$ and $\nu := \nabla_g u / v$ on $W_\rho^+$.

*Step 1 (Slice area bound).* For any regular value $t_0 \in (0, 1)$ of $u$ (again a local variable, distinct from the collar depth of Lemma 2.2), let $V_{t_0} := \{y \in \Sigma_{t_0} : M/4 < v(y) < 8/\rho, \, w_3(y) > 1/2\}$, equipped with the induced metric $h_{t_0}$ and area element $dA_{t_0}$. We claim $|V_{t_0}|_{h_{t_0}} \le C d^2$. Using Lemma 3.3(b), split $V_{t_0}$ into $V_{t_0} \cap B^-_{t_0}$ and $V_{t_0} \cap G^-_{t_0}$. First, $|V_{t_0} \cap B^-_{t_0}|_{h_{t_0}} \le \frac{120}{(M/4)^2} = \frac{1920}{M^2} \le C d^2$ (since $Md > 1$). For $y \in V_{t_0} \cap G^-_{t_0}$, let $x := \Phi^-_0(y) \in \Sigma_0$; recall $dA_{t_0}(y) = \frac{v_0(x)}{v(y)} dA_0(x) \le 2 dA_0(x)$.
- Those $y$ with $x \in B_{2d}(p)$ have area at most $2 |B_{2d}(p)|_g \le C d^2$.
- For $x \in \Sigma_0 \setminus B_{2d}(p)$, we have $w_3(x, -\frac{3}{20}\delta_0 d) = 0$. If $w_3(x, 0) > \frac{2}{5}$, Cauchy--Schwarz gives $\frac{4}{25} \le \frac{3}{20}\delta_0 d \int_{-3\delta_0 d/20}^0 |\partial_z w_3(x, z)|^2 \, dz$. Integrating over $\Sigma_0 \setminus B_{2d}(p)$ (using $dV_g \ge \frac{1}{2} dA_0 \, dz$ for small $d$) and applying (3.10) gives $|\{x \notin B_{2d}(p) : w_3(x, 0) > 2/5\}|_g \le C d \int_{M_3} |\nabla_g w_3|^2 \, dV_g \le C d^2$, so the corresponding $y$ have area at most $C d^2$.
- For $y \in V_{t_0} \cap G^-_{t_0}$ with $w_3(x, 0) \le \frac{2}{5}$, we have $w_3(y) - w_3(x, 0) > \frac{1}{10}$, so $\frac{1}{100} \le \int_0^{t_0} |\nabla_g w_3(\Phi^-(y, t))|^2 v^{-2} \, dt$. Multiplying by $v(y) \, dA_{t_0}(y)$, using $v(y) > M/4$, $(\Phi^-)^*(v^2 dV_g) = v(y) \, dA_{t_0} \, dt$, and (3.10) bounds their area by $\frac{400}{M} \int_{W_\rho} |\nabla_g w_3|^2 \, dV_g \le \frac{C d}{M} \le C d^2$.

Thus $|V_{t_0}|_{h_{t_0}} \le C d^2$.

*Step 2 (Selection of $t_0$ and the good open set $U_t \subset \Sigma_{t_0}$).* For $t \in (0, 1)$, consider the four nonnegative slice integrals
$$
I_1(t) := \int_{\Sigma_t \cap \{w_3 > 1/2\}} \frac{|\nabla_g^2 u|^2}{v^2} \, dA_t, \qquad
I_2(t) := \int_{\Sigma_t \cap \{v \le 8/\rho\}} |\nabla_g w_3|^2 \, dA_t,
$$
and, for $i = 1, 2$, $I_{2+i}(t) := \int_{\Sigma_t \cap \{v \le 8/\rho, \, |\nabla_g w_i| \le 2 a_0 / d\}} d^2 |\nabla_g^2 w_i|^2 \, dA_t$. By the coarea formula for $u$ (whose Jacobian is $v$), Lemma 2.5(a), (3.10), and (3.18),
$$
\int_0^1 I_1(t) \, dt = E_p, \qquad
\int_0^1 I_2(t) \, dt \le \frac{8}{\rho} \int_{W_\rho} |\nabla_g w_3|^2 \, dV_g \le \frac{C d}{\rho},
$$
$$
\int_0^1 I_{2+i}(t) \, dt \le \frac{8}{\rho} \cdot 2 a_0 d \int_{W_\rho \cap \{|\nabla_g w_i| > 0\}} \frac{|\nabla_g^2 w_i|^2}{|\nabla_g w_i|} \, dV_g \le \frac{C d}{\rho}.
$$
By Markov's inequality, for each $m \in \{1, 2, 3, 4\}$ the set $\{t \in (0, 1) : I_m(t) > 8 \int_0^1 I_m\}$ has measure at most $1/8$ (and $0$ if $\int_0^1 I_m = 0$). Since the critical values of $u$ have measure $0$ by Sard's theorem, there exists a regular value $t_0 \in (0, 1)$ such that $I_1(t_0) \le 8 E_p$ and $I_2(t_0), I_3(t_0), I_4(t_0) \le C d / \rho$.

On the closed smooth surface $\Sigma_{t_0}$ (where $v > 0$ everywhere), define the smooth functions
$$
q_i := d^2 |\nabla_g w_i|_g^2, \qquad
q_3 := d^4 \bigl(|\nabla_g w_1|_g^2 |\nabla_g w_2|_g^2 - \langle \nabla_g w_1, \nabla_g w_2 \rangle_g^2\bigr), \qquad
s_i := d^2 \langle \nabla_g w_i, \nu \rangle_g^2 \quad (i = 1, 2),
$$
and put $V'_{t_0} := V_{t_0} \cap \{q_1 < 4 a_0^2, \, q_2 < 4 a_0^2\}$. On $V'_{t_0}$, we have $|\nabla_g w_i| \le 2 a_0 / d$, hence:
- $|\nabla \log v| \le |\nabla_g^2 u| / v$;
- $|\nabla q_i| \le 4 a_0 d |\nabla_g^2 w_i|$ and $|\nabla q_3| \le C d (|\nabla_g^2 w_1| + |\nabla_g^2 w_2|)$;
- $|\nabla s_i| \le 4 a_0 \bigl(d |\nabla_g^2 w_i| + 2 a_0 |\nabla_g^2 u| / v\bigr)$ (using $|\nabla_g \nu| \le |\nabla_g^2 u|/v$).

Set $N := \sqrt{d/\rho} + 1 \le C \rho^{-999/4000}$. By Cauchy--Schwarz on $V'_{t_0}$ (using $|V'_{t_0}|_{h_{t_0}} \le C d^2$, $I_1(t_0) \le 8 E_p \le 224$, and $I_2(t_0), I_3(t_0), I_4(t_0) \le C d / \rho$), each of the seven smooth functions $\log v, w_3, q_1, q_2, q_3, s_1, s_2$ has $L^1(V'_{t_0}, dA_{t_0})$ tangential-gradient norm at most $C d N$. Applying Sard's theorem and the coarea formula on $\Sigma_{t_0}$ over the ten open intervals
$$
\begin{gathered}
\log c_v \in \bigl(\log(M/4), \log(M/2)\bigr), \quad \log C_v \in \bigl(\log(4/\rho), \log(8/\rho)\bigr), \quad c_5 \in (1/2, 3/5), \\
c_i^- \in (a_0^2/4, a_0^2/2), \quad c_i^+ \in (2 a_0^2, 4 a_0^2), \quad c_3 \in (a_0^4/4, a_0^4/2), \quad c_{4, i} \in (a_0^2/400, a_0^2/100) \quad (i = 1, 2),
\end{gathered}
$$
each of which has length bounded below by a fixed universal constant, we choose ten regular values of the respective restrictions to $\Sigma_{t_0}$ whose level sets $\Gamma_1, \dots, \Gamma_{10} \subset \Sigma_{t_0}$ (smooth embedded 1-manifolds) satisfy $\sum_{m=1}^{10} \mathcal{H}^1_{h_{t_0}}(\Gamma_m \cap V'_{t_0}) \le C d N$. Define the open subset
$$
U_t := \bigl\{y \in \Sigma_{t_0} : c_v < v < C_v, \; w_3 > c_5, \; c_i^- < q_i < c_i^+, \; q_3 > c_3, \; s_i < c_{4, i} \text{ for } i = 1, 2\bigr\}.
$$
Because $\Sigma_{t_0}$ has no boundary and every threshold lies strictly inside its interval, $\overline{U_t} \subset V'_{t_0}$ and $\partial U_t \subset \bigcup_{m=1}^{10} (\Gamma_m \cap \overline{U_t})$, so $\sum_{m=1}^{10} \mathcal{H}^1_{h_{t_0}}(\Gamma_m \cap \overline{U_t}) \le C d N$.

*Step 3 (Flat pullback metric, shadow sets, and shift sets).* Write $\mathbf{w} := (w_1, w_2)|_{\Sigma_{t_0}}$ and $\nabla^T w_i := \nabla_g w_i - \langle \nabla_g w_i, \nu \rangle \nu$. By the orthogonal decomposition $|\nabla w_1 \wedge \nabla w_2|^2 = |\nabla^T w_1 \wedge \nabla^T w_2|^2 + |\langle \nabla w_1, \nu \rangle \nabla^T w_2 - \langle \nabla w_2, \nu \rangle \nabla^T w_1|^2$, on $\overline{U_t}$ (where $d |\nabla^T w_i| \le 2 a_0$, $d |\langle \nabla w_i, \nu \rangle| \le a_0/10$, and $q_3 \ge a_0^4/4$) we have
$$
d^4 |\nabla^T w_1 \wedge \nabla^T w_2|^2 \ge \left(\frac{1}{4} - \left(2 \cdot \frac{1}{10} \cdot 2\right)^2\right) a_0^4 = \frac{9}{100} a_0^4.
$$
The $2 \times 2$ Gram matrix $G_{ij} := d^2 \langle \nabla^T w_i, \nabla^T w_j \rangle$ (which has the same eigenvalues as $d^2 (d\mathbf{w})^T d\mathbf{w}$ relative to $h_{t_0}$) satisfies $\operatorname{tr} G \le 8 a_0^2$ and $\det G \ge \frac{9}{100} a_0^4$, so its eigenvalues lie in $[\frac{9}{800} a_0^2, 8 a_0^2]$. Hence, on an open neighborhood $O \subset \Sigma_{t_0}$ of $\overline{U_t}$, $\mathbf{w} : O \to \mathbb{R}^2$ is a smooth local diffeomorphism and the flat pullback metric $g^* := \mathbf{w}^*(ds^2 + dq^2)$ satisfies
$$
\frac{1}{100} a_0^2 d^{-2} h_{t_0} \le g^* \le 9 a_0^2 d^{-2} h_{t_0}.
\tag{3.20}
$$
In particular, $|U_t|_{g^*} \le C d^{-2} |V_{t_0}|_{h_{t_0}} \le C$ and $\int_{U_t} |\nabla_{g^*} \log v|_{g^*}^2 \, dA_{g^*} \le C \int_{U_t} |\nabla_{h_{t_0}} \log v|_{h_{t_0}}^2 \, dA_{t_0} \le C I_1(t_0) \le C E_p$.

Let $X_1, X_2$ be the unique smooth vector fields on $O$ with $d\mathbf{w}(X_1) = \partial_s$ and $d\mathbf{w}(X_2) = \partial_q$, with local flows $\Psi^1_\xi, \Psi^2_\xi$. For each $q \in \mathbb{R}$, set $R_q := U_t \cap \{w_2 = q\}$. Every connected component $I$ of $R_q$ is a maximal integral curve of $X_1$ in $U_t$; since $X_1(w_1) = 1$ and $w_1 \in [0, 1]$, $I$ cannot be a circle and is parametrized by $\alpha_I : (a_I, b_I) \to U_t$ with $w_1(\alpha_I(\tau)) = \tau$ and $\alpha_I' = X_1(\alpha_I)$. Because $|X_1|_{h_{t_0}} \le C d$ and $\overline{U_t} \subset O$ is compact, $y_I^- := \lim_{\tau \to a_I^+} \alpha_I(\tau)$ exists in $\partial U_t \cap \{w_2 = q\}$. By ODE uniqueness for $X_1$ on $O$, the map $I \mapsto y_I^-$ is injective, so the number $N'_q$ of connected components of $R_q$ satisfies $N'_q \le M'_q := \sum_{m=1}^{10} \#(\Gamma_m \cap \overline{U_t} \cap \{w_2 = q\})$. By the 1D area formula on each smooth 1-manifold $\Gamma_m$ (using $|dw_2|_{h_{t_0}} \le 2 a_0 / d$ on $\overline{U_t}$), $q \mapsto M'_q$ is measurable and
$$
\int_{\mathbb{R}} M'_q \, dq \le \sum_{m=1}^{10} \int_{\Gamma_m \cap \overline{U_t}} |\nabla_{\Gamma_m} w_2|_{h_{t_0}} \, d\mathcal{H}^1_{h_{t_0}} \le \frac{2 a_0}{d} \cdot C d N = C' N.
$$
Symmetrically, for $C_s := U_t \cap \{w_1 = s\}$, the number $N_s$ of connected components of $C_s$ satisfies $N_s \le M_s := \sum_{m=1}^{10} \#(\Gamma_m \cap \overline{U_t} \cap \{w_1 = s\})$ with $\int_{\mathbb{R}} M_s \, ds \le C' N$.

Set $\sigma := \frac{4 a_0}{M d} \le C \rho^{2497/5000}$. Define the horizontal shadow set $H_\sigma := \{y \in U_t : \Psi^1_\xi(y) \text{ does not stay in } U_t \text{ for all } \xi \in [-\sigma, \sigma]\}$ (relatively closed in $U_t$). On each component $I = \alpha_I((a_I, b_I))$ of $R_q$, $H_\sigma \cap I = \alpha_I\bigl(((a_I, a_I + \sigma] \cup [b_I - \sigma, b_I)) \cap (a_I, b_I)\bigr)$ has $\mathcal{H}^1_{g^*}$-measure at most $2\sigma$. By the coarea formula on $(U_t, g^*)$ (since $|\nabla_{g^*} w_2|_{g^*} \equiv 1$),
$$
|H_\sigma|_{g^*} = \int_{\mathbb{R}} \mathcal{H}^1_{g^*}(H_\sigma \cap R_q) \, dq \le 2\sigma \int_{\mathbb{R}} M'_q \, dq \le C \sigma N \le C \rho^{4993/20000}.
$$
Next define the open set $H_{\mathrm{shift}} := \{y \in U_t \setminus H_\sigma : \sup_{|\xi| \le \sigma} |\log v(\Psi^1_\xi(y)) - \log v(y)| > \delta_{\mathrm{jump}}\}$. For $\tau \in (a_I + \sigma, b_I - \sigma)$, Cauchy--Schwarz gives $\sup_{|\xi| \le \sigma} |\log v(\alpha_I(\tau + \xi)) - \log v(\alpha_I(\tau))|^2 \le 2\sigma \int_{\tau - \sigma}^{\tau + \sigma} |\nabla_{g^*} \log v(\alpha_I(s))|_{g^*}^2 \, ds$. Integrating over $\tau$ (each $s$ is covered for length at most $2\sigma$), summing over components $I$ of $R_q$, and integrating over $q$ via coarea gives
$$
|H_{\mathrm{shift}}|_{g^*} \le \frac{4\sigma^2}{\delta_{\mathrm{jump}}^2} \int_{U_t} |\nabla_{g^*} \log v|_{g^*}^2 \, dA_{g^*} \le \frac{C \sigma^2 E_p}{\delta_{\mathrm{jump}}^2} \le C \rho^{747/2500}.
$$
Define the vertical analogues $V_\sigma$ and $V_{\mathrm{shift}}$ using $\Psi^2_\xi$; they satisfy the same bounds. By (3.20) and Lemma 3.3(a)(1), setting $Z_{\mathrm{sh}} := \{x \in G \cap B_{r_b}(0) : \Phi_{t_0}(x) \in H_\sigma \cup H_{\mathrm{shift}} \cup V_\sigma \cup V_{\mathrm{shift}}\}$, we obtain $|Z_{\mathrm{sh}}|_g \le C d^2 (\rho^{4993/20000} + \rho^{747/2500})$.

*Step 4 (The good set $K_{\mathrm{good}} \subset B_{r_b}(0)$ and its image).* Let $\mathbf{w}_0(x) := (w_1(x, 0), w_2(x, 0))$ and $\mathbf{w}^{\mathrm{ref}}(x) := (w_1^{\mathrm{ref}}(x, 0), w_2^{\mathrm{ref}}(x, 0))$ on $B_{r_b}(0)$. Note $4 r_b < d/8$ and $r_b + d/8 < d/4$. Remove from $B_{r_b}(0)$ the following Borel subsets:
1. $S_d(p) \cap B_{r_b}(0)$ (area $\le \kappa d^2 = d^2 \rho^{1/10}$ by (3.9)) and $B \cap (B_{r_b}(0) \setminus S_d(p))$ (area $\le 120 / M^2 \le C d^2 \rho^{2497/2500}$ by (3.7));
2. $Z_0 := \{x \in B_{r_b}(0) : \mathcal{M}_{d/8}(|\nabla_0 e_1(\cdot, 0)| + |\nabla_0 e_2(\cdot, 0)|)(x) > \frac{a_0}{2000 d}\}$ (area $\le C d^2 \rho^{1/100}$ by (2.8) and (3.16));
3. $Z_e := \{x \in B_{r_b}(0) : |e_1(x, 0)| > \rho^{1/100} \text{ or } |e_2(x, 0)| > \rho^{1/100} \text{ or } |e_3(x, 0)| > \frac{1}{10}\}$ (area $\le C d^2 (\rho^{1/40 - 1/100} + \rho^{1/40}) \le C d^2 \rho^{3/200}$ by (3.16));
4. $H_{\mathrm{bad}} := \{x \in B_{r_b}(0) : \mathcal{M}_{d/8}(|\nabla_x g_0|^2)(x) > (\Lambda_g / d)^2\}$ (area $\le C d^2 K \Lambda_g^{-2} = C d^2 \rho^{39/10000}$ by (2.8) and (3.17));
5. $Z_f := \{x \in G \cap B_{r_b}(0) \setminus (S_d(p) \cup Z_0) : \exists i \in \{1, 2\}, \, \sup_{t \in [0, 1]} |f_i(\Phi(x, t)) - f_i(x)| > \frac{1}{15}\sqrt{a_0/d}\}$ (area $\le C d / M \le C d^2 \rho^{2497/5000}$ by (3.14));
6. setting $G_w := G \cap B_{r_b}(0) \setminus (S_d(p) \cup Z_0 \cup Z_e \cup Z_f)$, let $Z_{\mathrm{fl}}$ be the set of $x \in G_w$ where $|w_3(\Phi_{t_0}(x)) - w_3(x, 0)| > \frac{1}{10}$, or $|q_3(\Phi_{t_0}(x)) - q_3(x, 0)| > \frac{1}{5} a_0^4$, or $\exists i \in \{1, 2\}$ with $d |\langle \nabla_g w_i, \nu \rangle(\Phi_{t_0}(x)) - \langle \nabla_g w_i, \nu \rangle(x, 0)| > \frac{a_0}{50}$;
7. $G_{\mathrm{bad}} := \{x \in G \cap B_{r_b}(0) \setminus S_d(p) : |\log v(\Phi_{t_0}(x)) - \log v_0(x)| > \delta_{\mathrm{jump}}\}$ (area $\le \frac{60}{M^2 \delta_{\mathrm{jump}}^2} \le C d^2 \rho^{747/2500}$ by (3.7));
8. $Z_{\mathrm{sh}}$ (area $\le C d^2 \rho^{4993/20000}$ from Step 3).

Let us check $G_w$ and $|Z_{\mathrm{fl}}|_g$. For $x \in B_{r_b}(0) \setminus Z_0$, continuity of $\nabla_0 e_i$ gives $|\nabla_0 e_i(x, 0)| \le \frac{a_0}{2000 d}$, so for small $d$ we have $|\nabla_g e_i(x, 0)|_g \le \frac{a_0}{1000 d} < \frac{a_0}{40 d}$. Together with (3.15) and $\partial_z w_i^{\mathrm{ref}}(x, 0) = 0$, this gives $d |\nabla_g w_i(x, 0) + \frac{a_0}{d} \hat e_i|_g \le \frac{a_0}{20}$, hence $d |\nabla_g w_i(x, 0)|_g \in [\frac{19}{20} a_0, \frac{21}{20} a_0]$, $d^2 |\langle \nabla_g w_1, \nabla_g w_2 \rangle(x, 0)| \le (\frac{1}{20} + \frac{1}{20} + \frac{1}{400}) a_0^2 = \frac{41}{400} a_0^2$, $q_3(x, 0) \ge \bigl((\frac{361}{400})^2 - (\frac{41}{400})^2\bigr) a_0^4 = \frac{201}{250} a_0^4 > \frac{4}{5} a_0^4$, and $d |\langle \nabla_g w_i, \nu \rangle(x, 0)| = d |\partial_z e_i(x, 0)| \le \frac{a_0}{40}$. Since $\sqrt{19/20} - \sqrt{4/5} > 1/15$ and $\sqrt{6/5} - \sqrt{21/20} > 1/15$, every $x \in G_w$ satisfies $d |\nabla_g w_i(\Phi(x, t))|_g \in [\frac{4}{5} a_0, \frac{6}{5} a_0]$ for all $t \in [0, 1]$ (in particular $|\nabla_g w_i| > 0$ and $|\nabla_g w_i| \le 2 a_0 / d$, and $q_i(\Phi_{t_0}(x)) \in [\frac{16}{25} a_0^2, \frac{36}{25} a_0^2] \subset (c_i^-, c_i^+)$). Also $v(\Phi(x, t)) \in (M/2, 4/\rho) \subset (c_v, C_v)$, so $|w_i(\Phi_{t_0}(x)) - w_i(x, 0)| \le \int_0^{t_0} \frac{2 a_0 / d}{M/2} \, dt \le \frac{4 a_0}{M d} = \sigma$ for $i = 1, 2$. Integrating $|\partial_t w_3|^2 \le |\nabla w_3|^2 / v^2$, $|\partial_t q_3|^2 \le C d^2 (|\nabla^2 w_1|^2 + |\nabla^2 w_2|^2) / v^2$, and $|\partial_t (d \langle \nabla w_i, \nu \rangle)|^2 \le 2 d^2 |\nabla^2 w_i|^2 / v^2 + 8 a_0^2 |\nabla^2 u|^2 / v^4$ over $G_w \times [0, t_0]$ and applying (3.6), (3.7), (3.10), and $v_0 \ge M$ gives $|Z_{\mathrm{fl}}|_g \le C (d/M + 1/M^2) \le C d^2 \rho^{2497/5000}$. And for every $x \in G_w \setminus Z_{\mathrm{fl}}$, we have $w_3(\Phi_{t_0}(x)) \ge (\frac{17}{20} - \frac{1}{10}) - \frac{1}{10} = \frac{13}{20} > c_5$, $q_3(\Phi_{t_0}(x)) > \frac{3}{5} a_0^4 > c_3$, and $d |\langle \nabla_g w_i, \nu \rangle(\Phi_{t_0}(x))| \le \frac{a_0}{40} + \frac{a_0}{50} = \frac{9}{200} a_0 < \frac{a_0}{20}$ (so $s_i < c_{4, i}$), whence $\Phi_{t_0}(x) \in U_t$.

Let $G_{\mathrm{good}}$ be the remainder of $B_{r_b}(0)$. Every excluded exponent is at least $39/10000$, so $|B_{r_b}(0) \setminus G_{\mathrm{good}}|_g \le C d^2 \rho^{39/10000}$. By inner regularity, choose a compact subset $K_{\mathrm{good}} \subset G_{\mathrm{good}}$ with $|G_{\mathrm{good}} \setminus K_{\mathrm{good}}|_g \le d^2 \rho^{1/100}$, so $|B_{r_b}(0) \setminus K_{\mathrm{good}}|_g \le C d^2 \rho^{39/10000}$, and set $A_{\mathrm{good}} := \mathbf{w}_0(K_{\mathrm{good}})$ (compact).

By (3.15), on $\overline{B_{r_b}(0)}$ the matrix $d\mathbf{w}^{\mathrm{ref}} + \frac{a_0}{d} I_2$ has each row of Euclidean norm at most $\frac{a_0}{40 d}$, hence operator norm at most $\frac{\sqrt{2}}{40}\frac{a_0}{d} < \frac{1}{20}\frac{a_0}{d}$. Therefore $\frac{19}{20}\frac{a_0}{d}|x - y| \le |\mathbf{w}^{\mathrm{ref}}(x) - \mathbf{w}^{\mathrm{ref}}(y)| \le \frac{21}{20}\frac{a_0}{d}|x - y|$ for all $x, y \in \overline{B_{r_b}(0)}$, and by the Banach contraction principle (solving $x = -\frac{d}{a_0}(z - \mathbf{w}^{\mathrm{ref}}(0)) + \bigl(\frac{d}{a_0}(\mathbf{w}^{\mathrm{ref}}(x) - \mathbf{w}^{\mathrm{ref}}(0)) + x\bigr)$ on $\overline{B_{9 r_b / 10}(0)}$), $\mathbf{w}^{\mathrm{ref}}(B_{9 r_b / 10}(0))$ contains the open disk of radius $\frac{19}{20} \cdot \frac{9}{10} \frac{a_0 r_b}{d} = \frac{171}{200} c_1 c_0$ around $\mathbf{w}^{\mathrm{ref}}(0)$. Let $Q^* = I_s \times I_q$ be the closed square centered at $\mathbf{w}^{\mathrm{ref}}(0)$ of side $s_Q := \frac{11}{10} c_1 c_0$. Its half-diagonal is $\frac{11}{20}\sqrt{2}\, c_1 c_0 < \frac{4}{5} c_1 c_0 < \frac{171}{200} c_1 c_0$, so $D_0 := (\mathbf{w}^{\mathrm{ref}}|_{B_{r_b}(0)})^{-1}(Q^*) \subset B_{9 r_b / 10}(0)$. Conversely, for $x \in B_{r_b/2}(0) \cap K_{\mathrm{good}}$, $|\mathbf{w}^{\mathrm{ref}}(x) - \mathbf{w}^{\mathrm{ref}}(0)| \le \frac{21}{40} c_1 c_0 = (\frac{11}{20} - \frac{1}{40}) c_1 c_0$, so for $\rho^{1/100} < \frac{1}{40} c_1 c_0$ we have $\mathbf{w}_0(x) \in Q^*$.

For any $x, y \in K_{\mathrm{good}}$, (2.9) gives $|e_i(x, 0) - e_i(y, 0)| \le 96 |x - y| \cdot \frac{2 a_0}{2000 d}$ ($i = 1, 2$), so $|\mathbf{w}_0(x) - \mathbf{w}_0(y) - (\mathbf{w}^{\mathrm{ref}}(x) - \mathbf{w}^{\mathrm{ref}}(y))| \le \frac{192}{1000}\frac{a_0}{d}|x - y| < \frac{1}{5}\frac{a_0}{d}|x - y|$, and hence
$$
\frac{3}{4}\frac{a_0}{d}|x - y| \le |\mathbf{w}_0(x) - \mathbf{w}_0(y)| \le \frac{5}{4}\frac{a_0}{d}|x - y|.
$$
In particular, $\mathbf{w}_0|_{K_{\mathrm{good}}}$ is a bi-Lipschitz homeomorphism onto $A_{\mathrm{good}}$. Moreover, since $\mathcal{M}_{d/8}|\nabla_x g_0|(x) \le (\mathcal{M}_{d/8}(|\nabla_x g_0|^2)(x))^{1/2} \le \Lambda_g / d$ on $K_{\mathrm{good}}$, (2.9) shows that $\tilde g := g_0 \circ (\mathbf{w}_0|_{K_{\mathrm{good}}})^{-1} : A_{\mathrm{good}} \to \mathbb{R}$ is Lipschitz with constant $L := \frac{192 \Lambda_g}{d} \cdot \frac{4 d}{3 a_0} = \frac{256 \Lambda_g}{a_0}$. Also, on $K_{\mathrm{good}}$, $|\nabla_x w_i + \frac{a_0}{d}\partial_{x_i}| \le \frac{a_0}{20 d}$, so $|\det d\mathbf{w}_0| \ge \frac{1}{2} a_0^2 d^{-2}$ and $|\det d\mathbf{w}_0 - \det d\mathbf{w}^{\mathrm{ref}}| \le \frac{C}{d}(|\nabla_0 e_1| + |\nabla_0 e_2|)$.

Setting $\tau_e := \rho^{1/100}$, we have $\mathbf{w}_0(D_0 \cap K_{\mathrm{good}}) \subset Q^*_{\tau_e} := Q^* + [-\tau_e, \tau_e]^2$. By the area formula (since $\mathbf{w}_0$ is smooth and injective on $D_0 \cap K_{\mathrm{good}}$) and (3.16),
$$
\begin{aligned}
|Q^* \setminus A_{\mathrm{good}}| &\le |Q^*_{\tau_e}| - |\mathbf{w}_0(D_0 \cap K_{\mathrm{good}})| \\
&= (4 s_Q \tau_e + 4 \tau_e^2) + \int_{D_0} |\det d\mathbf{w}^{\mathrm{ref}}| \, dx - \int_{D_0 \cap K_{\mathrm{good}}} |\det d\mathbf{w}_0| \, dx \\
&\le C \tau_e + \frac{C}{d^2} |D_0 \setminus K_{\mathrm{good}}| + \frac{C}{d} \int_{D_0} \bigl(|\nabla_0 e_1| + |\nabla_0 e_2|\bigr) \, dx \le C \rho^{39/10000}.
\end{aligned}
$$

*Step 5 (Slicing, greedy jump lemma, and median bound).* For any $s \in I_s$ with $M_s < \infty$ and any $q_1, q_2 \in I_q$ with $(s, q_1), (s, q_2) \in A_{\mathrm{good}}$ (say $q_1 \le q_2$), let $J := \{q \in [q_1, q_2] : (s, q) \in A_{\mathrm{good}}\}$ (compact). For each $q \in J$, let $x := (\mathbf{w}_0|_{K_{\mathrm{good}}})^{-1}(s, q)$ and $y := \Phi_{t_0}(x) \in U_t \setminus (H_\sigma \cup H_{\mathrm{shift}})$. Since $|s - w_1(y)| \le \sigma$, the point $\tilde y(q) := \Psi^1_{s - w_1(y)}(y)$ lies in $C_s = U_t \cap \{w_1 = s\}$ and satisfies (since $x \notin S_d(p) \cup G_{\mathrm{bad}}$, so $g_0(x) = \log v_0(x)$)
$$
|\log v(\tilde y(q)) - \tilde g(s, q)| \le |\log v(\tilde y(q)) - \log v(y)| + |\log v(y) - \log v_0(x)| \le 2 \delta_{\mathrm{jump}}.
$$
Partition $J$ into the nonempty sets $J_j := \{q \in J : \tilde y(q) \in \gamma_j\}$ indexed by the connected components $\gamma_j$ of $C_s$ (at most $N_s \le M_s$ of them). On each $J_j$, $\operatorname{osc}_{J_j}(\tilde g(s, \cdot)) \le 4 \delta_{\mathrm{jump}} + \int_{\gamma_j} |\nabla_{g^*} \log v|_{g^*} \, d\mathcal{H}^1_{g^*}$. By Lemma 2.6 (specifically (2.11)),
$$
|\tilde g(s, q_2) - \tilde g(s, q_1)| \le \Phi_V(s) := 4 M_s \delta_{\mathrm{jump}} + \int_{C_s} |\nabla_{g^*} \log v|_{g^*} \, d\mathcal{H}^1_{g^*} + L \, \bigl|\{q \in I_q : (s, q) \notin A_{\mathrm{good}}\}\bigr|.
$$
Integrating over $s \in I_s$ and using the coarea formula on $(U_t, g^*)$ plus Cauchy--Schwarz gives
$$
\int_{I_s} \Phi_V(s) \, ds \le C N \delta_{\mathrm{jump}} + |U_t|_{g^*}^{1/2} \!\left(\int_{U_t} |\nabla_{g^*} \log v|_{g^*}^2 \, dA_{g^*}\right)^{1/2} + L |Q^* \setminus A_{\mathrm{good}}|
\le C \sqrt{E_p} + C \rho^{19/10000},
$$
since $N \delta_{\mathrm{jump}} \le C \rho^{401/4000} \le C \rho^{19/10000}$ and $L |Q^* \setminus A_{\mathrm{good}}| \le C \rho^{-1/500 + 39/10000} = C \rho^{19/10000}$. Symmetrically, using $\Psi^2_\xi$, $V_\sigma$, and $V_{\mathrm{shift}}$, for a.e. $q \in I_q$ and all $(s_1, q), (s_2, q) \in A_{\mathrm{good}} \cap Q^*$, $|\tilde g(s_2, q) - \tilde g(s_1, q)| \le \Phi_H(q)$ with $\int_{I_q} \Phi_H(q) \, dq \le C \sqrt{E_p} + C \rho^{19/10000}$.

Finally, assume without loss of generality that $\operatorname{med}_Q(g_0) \ge \operatorname{med}_{Q'}(g_0)$. Set $A_Q^+ := \mathbf{w}_0\bigl(Q \cap K_{\mathrm{good}} \cap \{g_0 \ge \operatorname{med}_Q(g_0)\}\bigr) \subset A_{\mathrm{good}} \cap Q^*$ and $A_{Q'}^- := \mathbf{w}_0\bigl(Q' \cap K_{\mathrm{good}} \cap \{g_0 \le \operatorname{med}_{Q'}(g_0)\}\bigr) \subset A_{\mathrm{good}} \cap Q^*$ (both Borel, since $\mathbf{w}_0|_{K_{\mathrm{good}}}$ is a homeomorphism). For $\rho$ small, $|Q \cap K_{\mathrm{good}} \cap \{g_0 \ge \operatorname{med}_Q(g_0)\}|_g \ge \frac{1}{256} r_b^2 - C d^2 \rho^{39/10000} \ge \frac{1}{512} r_b^2$, so by the area formula and $|\det d\mathbf{w}_0| \ge \frac{1}{2} a_0^2 d^{-2}$, $|A_Q^+| \ge c_A$ and likewise $|A_{Q'}^-| \ge c_A$ for a universal constant $c_A > 0$. Let $P := \{((s_1, q_1), (s_2, q_2)) \in A_Q^+ \times A_{Q'}^- : (s_1, q_2) \in A_{\mathrm{good}}\}$. By Fubini, $|(A_Q^+ \times A_{Q'}^-) \setminus P| \le s_Q^2 |Q^* \setminus A_{\mathrm{good}}| \le C \rho^{39/10000} \le \frac{1}{2} c_A^2$ for small $\rho$, so $|P| \ge \frac{1}{2} c_A^2$. For a.e. $((s_1, q_1), (s_2, q_2)) \in P$,
$$
0 \le \operatorname{med}_Q(g_0) - \operatorname{med}_{Q'}(g_0) \le \tilde g(s_1, q_1) - \tilde g(s_2, q_2) \le \Phi_V(s_1) + \Phi_H(q_2).
$$
Integrating over $P \subset Q^* \times Q^*$ yields
$$
\frac{1}{2} c_A^2 \bigl(\operatorname{med}_Q(g_0) - \operatorname{med}_{Q'}(g_0)\bigr) \le s_Q^3 \!\left(\int_{I_s} \Phi_V(s) \, ds + \int_{I_q} \Phi_H(q) \, dq\right),
$$
which gives (3.19). $\square$

### 3.6. Concentration ball, grid triangulation, and 2-capacity contradiction

*Proof of Theorem 2.1.* Assume $\epsilon_0(\eta)$ is small enough that Lemmas 3.1--3.6 apply and all small-$\rho$ inequalities below hold.

*Step 1 (Concentration ball $B_{r_0}(p_0)$).* Put $A := \{x \in \Sigma_0 : \psi(x) \ge \frac{1}{2 L_0}\}$. By (3.4), $\int_{\Sigma_0 \setminus A} \psi^4 \, dA_0 \le \frac{1}{4 L_0^2} \int_{\Sigma_0} \psi^2 \, dA_0 \le \frac{r_1^2}{4 L_0^2}$, so $\int_A \psi^4 \, dA_0 \ge \frac{3 r_1^2}{4 L_0^2}$. Since $\psi^4 < 4$, we obtain $|A|_g \ge \frac{3 r_1^2}{16 L_0^2}$. Set $r_{\mathrm{loc}} := f_0 / 10$. On $(\Sigma_0, h_\rho)$, geodesic balls satisfy $|B_{5r}^{\Sigma_0}(x)|_g \le C_d |B_r^{\Sigma_0}(x)|_g$ for all $r \in (0, r_{\mathrm{loc}})$ and a constant $C_d = C_d(\eta)$. By the Vitali $5r$-covering lemma and (3.5), for $\lambda := \frac{16 C_d C_1 L_0^2}{r_1^2}$, the set of $x \in \Sigma_0$ with $\sup_{0 < r < r_{\mathrm{loc}}} |B_r^{\Sigma_0}(x)|_g^{-1} \int_{B_r^{\Sigma_0}(x)} |\nabla_{\Sigma_0} \psi|_g^2 \, dA_0 > \lambda$ has $g$-area at most $\frac{C_d C_1}{\lambda} = \frac{r_1^2}{16 L_0^2} < |A|_g$. Pick $p_0 \in A$ outside this set.

Work in $h_\rho$-normal coordinates $x = (x_1, x_2)$ centered at $p_0$ on $B_{4R}(0)$ (so $B_r^{\Sigma_0}(p_0) = B_r(0)$ and $(1 - C R^2) \delta \le h_\rho \le (1 + C R^2) \delta$; in particular, for small $\rho$, $\frac{9}{10} \delta \le h_\rho \le \frac{11}{10} \delta$). For every $r \in (0, r_0]$, we have $|B_r(0)|^{-1} \int_{B_r(0)} |\nabla_x \psi|^2 \, dx \le C L_0^2 / r_1^2$, hence $|B_r(0)|^{-1} \int_{B_r(0)} |\nabla_x \psi| \, dx \le C L_0 / r_1$ by Cauchy--Schwarz. By the 1-Poincaré inequality on Euclidean disks (from the proof of Lemma 2.5(b)) summed over $r_k = 2^{-k} r_0$ ($k \ge 0$),
$$
|\psi(p_0) - \bar\psi_{B_{r_0}}| \le C r_0 \frac{L_0}{r_1} = \frac{C}{L_0^2} \le \frac{1}{10 L_0}
$$
for large $L_0$, so $\bar\psi_{B_{r_0}} \ge \frac{2}{5 L_0}$. Likewise $|B_{r_0}|^{-1} \int_{B_{r_0}} |\psi - \bar\psi_{B_{r_0}}| \, dx \le C / L_0^2$, so Markov's inequality gives $|B_{r_0}(0) \cap \{\psi < \frac{3}{10 L_0}\}| \le \frac{C}{L_0} |B_{r_0}(0)| \le \frac{1}{2} |B_{r_0}(0)|$ for large $L_0$. Also $\int_{B_{r_0}(0)} |\nabla_x \psi|^2 \, dx \le C \frac{L_0^2}{r_1^2} r_0^2 = \frac{C}{L_0^4}$.

Set $M_0 := (16 L_0^2 \rho)^{-1}$, so $\{v_0 < M_0\} = \{\psi < \frac{1}{4 L_0}\}$. Applying Lemma 2.5(c) (specifically (2.10)) to $\psi$ on $B_{r_0}(0)$ with $a = \frac{1}{4 L_0}$ and $b = \frac{3}{10 L_0}$ ($b - a = \frac{1}{20 L_0}$), whenever $V(a) := |B_{r_0}(0) \cap \{v_0 < M_0\}| > 0$ we get
$$
\frac{1}{400 L_0^2} \le \frac{C}{c_{\mathrm{iso}}^2 L_0^4} \!\left(\log \frac{|B_{r_0}(0)|}{V(a)} + \log 2\right),
$$
whence $V(a) \le 2 e^{-c_2 L_0^2} |B_{r_0}(0)|$ for a constant $c_2 = c_2(\eta) > 0$.

*Step 2 (Square grid, bad squares, and coloring).* Set $h_g := r_b / 8$. For each lattice point $n = (n_1, n_2) \in \mathbb{Z}^2$ with $p_n := h_g n \in B_{2R}(0)$, define the closed coordinate square $Q_n := p_n + [-h_g/2, h_g/2]^2$ and set $m_n := \operatorname{med}_{Q_n}(g_0)$ and $G_n := \max(m_n, \log(2M))$. Since $\frac{9}{10} \delta \le h_\rho \le \frac{11}{10} \delta$, we have $|Q_n|_g \ge \frac{9}{10} h_g^2 = \frac{9}{640} r_b^2 > \frac{1}{128} r_b^2$.

Whenever $Q_n \subset B_{r_0}(0)$, since $|Q_n|_g / |B_{r_0}(0)| \ge c (r_b / r_0)^2 = c e^{-L_0/1000} L_0^6 \gg e^{-c_2 L_0^2}$, for large $L_0$ we have $|Q_n \cap \{v_0 < M_0\}|_g \le \frac{11}{10} V(a) < \frac{1}{4} |Q_n|_g$, hence $m_n \ge \log M_0$ and $G_n \ge \log M_0$.

Let $\mathcal{I} := \{n \in \mathbb{Z}^2 : p_n \in B_{2R}(0)\}$, so $\#\mathcal{I} \le C (R / h_g)^2 \le C \rho^{-6/5000}$. Define
$$
T_{\mathrm{bad}} := \{n \in \mathcal{I} : p_n \text{ is bad and } m_n > \log(2M)\}.
$$
For each $n \in T_{\mathrm{bad}}$, work in $h_\rho$-normal coordinates centered at $p_n$ on $B_d(p_n) = B_d(0)$ and apply (2.10) to $\psi$ with $a = K^{-1/2}$ (so $\{\psi < a\} = \{v_0 < M\}$) and $b = \sqrt{2} K^{-1/2}$ (so $\{\psi \ge b\} = \{v_0 \ge 2M\}$). Because $p_n$ is bad, $|B_d(0) \cap \{\psi < a\}| \ge \frac{1}{2} \kappa d^2 = \frac{1}{2\pi} \rho^{1/10} |B_d(0)|$. Because $m_n > \log(2M)$ and $Q_n \subset B_{r_b/2}^{\Sigma_0}(p_n) \subset B_d(p_n)$, $|B_d(0) \cap \{\psi \ge b\}| \ge \frac{1}{4} |Q_n|_g \ge c_Q |B_d(0)|$ for a universal $c_Q > 0$. Thus (2.10) gives
$$
\frac{(\sqrt{2} - 1)^2}{K} \le \frac{C}{c_{\mathrm{iso}}^2} \!\left(\int_{B_d(p_n)} |\nabla_{\Sigma_0} \psi|_g^2 \, dA_0\right) \!\left(\frac{1}{10} L_0 + \log(2\pi) + \log(1/c_Q)\right),
$$
so $\int_{B_d(p_n)} |\nabla_{\Sigma_0} \psi|_g^2 \, dA_0 \ge \frac{c_3}{K L_0}$. Every point of $\Sigma_0$ belongs to at most $C (d/h_g)^2 = C$ balls $B_d(p_n)$ ($n \in \mathcal{I}$), so summing over $n \in T_{\mathrm{bad}}$ and using (3.5) yields $\# T_{\mathrm{bad}} \le C K L_0$.

Next, set $q_{\mathrm{col}} := 4 d / h_g = 32 \cdot 10^{10} \in \mathbb{Z}_{>0}$ and partition $\mathcal{I}$ into $q_{\mathrm{col}}^2$ color classes according to $(n_1 \bmod q_{\mathrm{col}}, n_2 \bmod q_{\mathrm{col}})$. Any two distinct $n, n' \in \mathcal{I}$ in the same color class satisfy $|p_n - p_{n'}| \ge q_{\mathrm{col}} h_g = 4d$, hence $d_{\Sigma_0}(p_n, p_{n'}) \ge \sqrt{9/10} \cdot 4d > 3d$ (note any curve leaving $B_{4R}(0)$ has length at least $2R > 3d$). By Lemma 3.4(2) and (3.3), within each color class $\mathcal{C}$ we have $\sum_{n \in \mathcal{C}} E_{p_n} \le 28$, and therefore
$$
\sum_{n \in \mathcal{I}} E_{p_n} \le 28 \, q_{\mathrm{col}}^2.
\tag{3.21}
$$

*Step 3 (Piecewise-linear interpolation and radial 2-capacity).* Subdivide every dual square $[n_1 h_g, (n_1 + 1) h_g] \times [n_2 h_g, (n_2 + 1) h_g]$ meeting $\overline{B_R(0)}$ (all of whose vertices lie in $\mathcal{I}$) along the diagonal of slope $+1$ (from $(n_1 h_g, n_2 h_g)$ to $((n_1 + 1) h_g, (n_2 + 1) h_g)$) into two closed right isosceles triangles of leg $h_g$ and area $h_g^2/2$. Let $\mathcal{T}$ be the resulting collection of triangles, and let $\widetilde G$ be the continuous piecewise-affine function on $\bigcup_{\Delta \in \mathcal{T}} \Delta \supset \overline{B_R(0)}$ interpolating the vertex values $\widetilde G(p_n) = G_n$.

Call $\Delta \in \mathcal{T}$ **good** if none of its three vertices belongs to $T_{\mathrm{bad}}$, and **bad** otherwise. On a good triangle $\Delta$ with vertices $p_n, p_{n'}, p_{n''}$:
- if all three vertices are bad, then $m_n, m_{n'}, m_{n''} \le \log(2M)$, so $\widetilde G \equiv \log(2M)$ and $\nabla_x \widetilde G = 0$ on $\Delta$;
- otherwise at least one vertex, say $p_n$, is good. Every point of $Q_n \cup Q_{n'} \cup Q_{n''}$ has Euclidean distance from $p_n$ at most $\frac{3\sqrt{2}}{2} h_g = \frac{3\sqrt{2}}{16} r_b < \frac{2}{5} r_b$, hence $h_\rho$-distance at most $\sqrt{11/10} \cdot \frac{2}{5} r_b < \frac{1}{2} r_b$. Thus $Q_n, Q_{n'}, Q_{n''} \subset B_{r_b/2}^{\Sigma_0}(p_n)$. Since $t \mapsto \max(t, \log(2M))$ is $1$-Lipschitz, Lemma 3.6 (specifically (3.19)) gives $|G_{n'} - G_n|, |G_{n''} - G_n| \le C \sqrt{E_{p_n}} + C \rho^{19/10000}$. On a right isosceles triangle of leg $h_g$ with vertex values $a, b, c$ ($a$ at the right angle), $\int_\Delta |\nabla_x \widetilde G|^2 \, dx = \frac{1}{2}\bigl((b - a)^2 + (c - a)^2\bigr) \le C (E_{p_n} + \rho^{38/10000})$.

Since each vertex $p_n$ belongs to at most $6$ triangles, summing over all good triangles $\Delta \in \mathcal{T}_{\mathrm{good}}$ and using (3.21) and $\#\mathcal{I} \le C \rho^{-6/5000}$ gives
$$
\sum_{\Delta \in \mathcal{T}_{\mathrm{good}}} \int_\Delta |\nabla_x \widetilde G|^2 \, dx
\le C \sum_{n \in \mathcal{I}} E_{p_n} + C (\#\mathcal{I}) \rho^{38/10000}
\le C \cdot 28 q_{\mathrm{col}}^2 + C \rho^{13/5000} \le C_{\mathrm{tot}},
\tag{3.22}
$$
for a constant $C_{\mathrm{tot}} = C_{\mathrm{tot}}(\eta)$ independent of $\rho$ and $\epsilon$.

Now examine the radial segments $\{(r\cos\theta, r\sin\theta) : r \in [r_0/2, R']\}$ in $\overline{B_R(0)}$:
- *Inner circle:* Every triangle meeting $\{|x| = r_0/2\}$ has all vertices $p_n$ with $Q_n \subset B_{r_0/2 + 2\sqrt{2} h_g}(0) \subset B_{r_0}(0)$ (for small $\rho$), so $\widetilde G(r_0/2, \theta) \ge \log M_0$ for all $\theta \in [0, 2\pi)$.
- *Outer circle:* Let $\mathcal{I}_{\mathrm{hi}} := \{n \in \mathcal{I} : m_n > \log(2M)\}$. For each $n \in \mathcal{I}_{\mathrm{hi}}$, $|Q_n \cap \{v_0 \ge 2M\}|_g \ge \frac{1}{2}|Q_n|_g \ge \frac{1}{4} h_g^2$. Since the squares $Q_n$ have pairwise disjoint interiors and $|\{v_0 \ge 2M\}|_g \le \frac{C(\rho)}{2M} \le \frac{1}{2 M H_*} = \frac{1}{2} K r_1^2$, we have $\#\mathcal{I}_{\mathrm{hi}} \le 2 K r_1^2 / h_g^2$. The union $Z_{\mathrm{hi}}$ of all triangles in $\mathcal{T}$ with at least one vertex in $\mathcal{I}_{\mathrm{hi}}$ has Euclidean area at most $6 \cdot \frac{h_g^2}{2} \#\mathcal{I}_{\mathrm{hi}} \le 6 K r_1^2$. Since $\frac{R}{2} \int_{R/2}^R \bigl|\{\theta : (r, \theta) \in Z_{\mathrm{hi}}\}\bigr| \, dr \le |Z_{\mathrm{hi}}| \le 6 K r_1^2$, there exists $R' \in [R/2, R]$ such that $\Theta_{\mathrm{hi}} := \{\theta \in [0, 2\pi) : (R', \theta) \in Z_{\mathrm{hi}}\}$ satisfies $|\Theta_{\mathrm{hi}}| \le \frac{24 K r_1^2}{R^2} = \frac{24}{K} = 24 \rho^{1/10000} < \frac{1}{10}$. For $\theta \notin \Theta_{\mathrm{hi}}$, $\widetilde G(R', \theta) = \log(2M)$.
- *Bad triangles:* Every bad triangle $\Delta$ with a vertex $p_n$ ($n \in T_{\mathrm{bad}}$) lies in $\overline{B_{\sqrt{2} h_g}(p_n)}$. If $\Delta$ meets $\{|x| \ge r_0/2\}$, then $|p_n| \ge r_0/2 - \sqrt{2} h_g \ge r_0/4$ (for small $\rho$, with $\sqrt{2} h_g < r_0/8$), so the set of angles $\theta \in [0, 2\pi)$ whose ray meets $\overline{B_{\sqrt{2} h_g}(p_n)}$ has measure $2 \arcsin(\sqrt{2} h_g / |p_n|) \le \frac{\pi \sqrt{2} h_g}{r_0/4} < \frac{18 h_g}{r_0}$. Thus the set $\Theta_{\mathrm{bad}}$ of angles whose segment $[r_0/2, R']$ meets any bad triangle satisfies $|\Theta_{\mathrm{bad}}| \le \frac{18 h_g}{r_0} \# T_{\mathrm{bad}} \le C K L_0 \frac{r_b}{r_0} = C \rho^{1/2500} L_0^4 < \frac{1}{10}$ for small $\rho$.

Set $\Theta_{\mathrm{good}} := [0, 2\pi) \setminus (\Theta_{\mathrm{hi}} \cup \Theta_{\mathrm{bad}})$, so $|\Theta_{\mathrm{good}}| \ge 2\pi - \frac{1}{5} > \pi$. For large $L_0$, we have
$$
\log \frac{M_0}{2M} = \log \frac{K}{32 L_0^2} = \frac{L_0}{10000} - \log(32 L_0^2) \ge \frac{L_0}{20000}, \qquad
\log \frac{2 R'}{r_0} \le \log(2 K L_0^3) = \frac{L_0}{10000} + \log(2 L_0^3) \le \frac{2 L_0}{10000}.
$$
For every $\theta \in \Theta_{\mathrm{good}}$, the function $r \mapsto \widetilde G(r, \theta)$ is Lipschitz on $[r_0/2, R']$ and stays inside $\bigcup_{\Delta \in \mathcal{T}_{\mathrm{good}}} \Delta$ (avoiding all closed bad triangles), with $|\partial_r \widetilde G(r, \theta)| \le |\nabla_x \widetilde G(r, \theta)|$ for a.e. $r$ (for a.e. $\theta$, the ray meets the finitely many triangle edges transversely in finitely many points). By Cauchy--Schwarz,
$$
\int_{r_0/2}^{R'} |\partial_r \widetilde G(r, \theta)|^2 r \, dr
\ge \frac{\bigl(\widetilde G(r_0/2, \theta) - \widetilde G(R', \theta)\bigr)^2}{\int_{r_0/2}^{R'} r^{-1} \, dr}
\ge \frac{(L_0 / 20000)^2}{2 L_0 / 10000} = \frac{L_0}{80000}.
$$
Integrating over $\theta \in \Theta_{\mathrm{good}}$ and comparing with (3.22) yields $\frac{\pi}{80000} L_0 \le C_{\mathrm{tot}}$. Since $L_0 = \log(1/\rho) \ge \log\bigl(1/(8 H_* \epsilon_0^2)\bigr)$, choosing $\epsilon_0(\eta)$ small enough that $\frac{\pi}{80000} \log\bigl(1/(8 H_* \epsilon_0^2)\bigr) > C_{\mathrm{tot}}$ yields a contradiction. This completes the proof of Theorem 2.1. $\square$

---

## 4. Proof of Theorem 1 (reduction to Theorem 2.1)

### 4.1. Smooth corner mollification and harmonic flattening

**Lemma 4.1 (Smooth corner mollification; cf. [6, Proposition 3.1]).**
*Let $\Sigma$ be a closed smooth orientable surface, and let $g = dt^2 + h(x, t)$ be a continuous Riemannian metric on $\Sigma \times [-t_c, t_c]$ ($t_c > 0$) such that $h|_{\Sigma \times [-t_c, 0]}$ and $h|_{\Sigma \times [0, t_c]}$ are smooth up to $t = 0$ and agree at $t = 0$. Let $H_\pm(x) := \frac{1}{2} \operatorname{tr}_{h(x, 0)}(\partial_t h(x, 0^\pm))$ be the one-sided mean curvatures of $\Sigma \times \{0\}$ with respect to $+\partial_t$, and assume $H_-(x) \ge H_+(x)$ everywhere on $\Sigma$. Then there exist a constant $C_0 > 0$ and, for every $\delta \in (0, \min(t_c, 1))$, a smooth ($C^\infty$) Riemannian metric $\hat g_\delta = dt^2 + \hat h_\delta(x, t)$ on $\Sigma \times [-t_c, t_c]$ such that:*
1. *$\hat g_\delta = g$ for $|t| \ge \delta/2$;*
2. *$\|\hat h_\delta - h\|_{C^0} \le C_0 \delta^2$, and the family $\{\hat g_\delta\}$ is uniformly equivalent and uniformly Lipschitz (i.e., uniformly bounded in $C^{0,1}$) on $\Sigma \times [-t_c, t_c]$;*
3. *$R_{\hat g_\delta}(x, t) \ge -C_0$ on $\Sigma \times [-\delta/2, \delta/2]$.*

*Proof.* First recall that for any smooth metric $dt^2 + \gamma(x, t)$ on $\Sigma \times I$, the slices have $II = \frac{1}{2}\dot\gamma$ and $H = \frac{1}{2}\operatorname{tr}_\gamma \dot\gamma$ (dots denoting $\partial_t$). Combining the traced Gauss equation $R - 2\operatorname{Ric}(\partial_t, \partial_t) = 2K_\gamma + |II|^2 - H^2$ with the Riccati equation $\partial_t H = -|II|^2 - \operatorname{Ric}(\partial_t, \partial_t)$ (and $\partial_t \gamma^{ab} = -\gamma^{ac}\dot\gamma_{cd}\gamma^{db}$) gives
$$
R = 2K_\gamma - |II|^2 - H^2 - 2\partial_t H = 2K_\gamma - \operatorname{tr}_\gamma \ddot\gamma - \frac{1}{4}(\operatorname{tr}_\gamma \dot\gamma)^2 + \frac{3}{4}|\dot\gamma|_\gamma^2
\tag{4.1}
$$
(verified directly from 3D Christoffel symbols for a general $2 \times 2$ metric $\gamma$ in `verify.py`, Suite 3).

Fix a smooth even function $\phi \in C_c^\infty((-1, 1))$ with $\phi \ge 0$ and $\int_{-1}^1 \phi = 1$, and a smooth cutoff $\sigma_0 \in C_c^\infty((-1/2, 1/2))$ with $0 \le \sigma_0 \le 1$ and $\sigma_0 \equiv 1$ on $[-1/4, 1/4]$. For $\delta \in (0, \min(t_c, 1))$, put $\varepsilon := \delta^2 / 100$ (so $\varepsilon < \delta / 100$), $\phi_\varepsilon(s) := \varepsilon^{-1}\phi(s/\varepsilon)$, and define
$$
\hat h_\delta(x, t) := \bigl(1 - \sigma_0(t/\delta)\bigr) h(x, t) + \sigma_0(t/\delta) (h * \phi_\varepsilon)(x, t), \qquad
(h * \phi_\varepsilon)(x, t) := \int_{-\varepsilon}^{\varepsilon} h(x, t - s) \phi_\varepsilon(s) \, ds
$$
(for $|t| \le \delta/2$, and $\hat h_\delta := h$ for $|t| \ge \delta/2$). Since $\hat h_\delta(x, t)$ is a convex combination of positive-definite bilinear forms $h(x, \tau)$ with $|\tau - t| \le \varepsilon$, it is positive definite, uniformly equivalent to $h$, and satisfies $\|\hat h_\delta - h\|_{C^0} \le C \varepsilon = C \delta^2 / 100$. On $|t| < \delta/4$, $\hat h_\delta = h * \phi_\varepsilon$ is $C^\infty$ (since $h$ is smooth in $x$ uniformly on $[-t_c, 0]$ and $[0, t_c]$, and $\phi_\varepsilon$ is smooth in $t$); on $|t| > \delta/8$, both $h$ and $h * \phi_\varepsilon$ are $C^\infty$ (since $[t - \varepsilon, t + \varepsilon]$ avoids $0$). Hence $\hat h_\delta \in C^\infty$. Moreover, tangential derivatives of $\hat h_\delta$ up to order $2$ are bounded uniformly in $\delta$, so $|K_{\hat h_\delta}| \le C$.

On $|t| \le \delta/4$, $\partial_t \hat h_\delta(x, t) = \int_{t-\varepsilon}^{t+\varepsilon} \partial_\tau h(x, \tau) \phi_\varepsilon(t - \tau) \, d\tau$ is uniformly bounded. Differentiating once more and integrating by parts separately on $(t - \varepsilon, 0)$ and $(0, t + \varepsilon)$ (using $\partial_t \phi_\varepsilon(t - \tau) = -\partial_\tau \phi_\varepsilon(t - \tau)$) gives
$$
\partial_t^2 \hat h_\delta(x, t) = \int_{t-\varepsilon}^{t+\varepsilon} (\partial_\tau^2 h)_{\mathrm{reg}}(x, \tau) \phi_\varepsilon(t - \tau) \, d\tau + \bigl(\partial_t h(x, 0^+) - \partial_t h(x, 0^-)\bigr) \phi_\varepsilon(t).
$$
On $|t| \le \varepsilon$, $|\hat h_\delta^{-1}(x, t) - h^{-1}(x, 0)| \le C \varepsilon$ and $0 \le \phi_\varepsilon(t) \le \|\phi\|_\infty \varepsilon^{-1}$, so $-\operatorname{tr}_{\hat h_\delta} \partial_t^2 \hat h_\delta = 2(H_-(x) - H_+(x)) \phi_\varepsilon(t) + O(1)$ uniformly in $\delta$. Since $H_- \ge H_+$ and $\phi_\varepsilon \ge 0$, (4.1) gives $R_{\hat g_\delta} \ge -C$ on $|t| \le \delta/4$.

On $\delta/4 \le |t| \le \delta/2$, $h$ is smooth on $[t - \varepsilon, t + \varepsilon]$. Because $\phi_\varepsilon$ is even, Taylor's theorem gives $|\partial_t^j (h * \phi_\varepsilon - h)(x, t)| \le C \varepsilon^2 = O(\delta^4)$ for $j = 0, 1, 2$. Since $|\partial_t^j (\sigma_0(t/\delta))| \le C \delta^{-j}$, the product rule gives $|\partial_t(\hat h_\delta - h)| = O(\delta^3)$ and $|\partial_t^2(\hat h_\delta - h)| = O(\delta^2)$. Thus $\hat g_\delta$ is uniformly Lipschitz on $\Sigma \times [-t_c, t_c]$ and (4.1) gives $|R_{\hat g_\delta}| \le C$ on $\delta/4 \le |t| \le \delta/2$. $\square$

Now fix $\eta \in (0, 2)$, let $(F, g_F)$ be the fill-in ball of Lemma 2.2, and let $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$ with AF decay exponent $p \in (1/2, 1)$ in (1.1). Choose $t_c \in (0, \min(t_0/8, 1))$ small enough that the inward unit-speed $g_E$-normal exponential map from $\partial E$ embeds $\Sigma \times [0, t_c]$ into $E$ (where $\Sigma := S^2$ is identified with $\partial F$ and $\partial E$ via the boundary isometry). Glue $F$ and $E$ along $\Sigma$ using the two Fermi collars to give $M := F \cup_\Sigma E$ a smooth, connected, orientable three-manifold structure without boundary, carrying a collar $\Sigma \times [-t_c, t_c]$ on which the glued metric $g$ takes the form $dt^2 + h(x, t)$ ($t \le 0$ agreeing with $F$'s coordinate $t$, $t \ge 0$ in $E$), with $H_- = H_F(0) = \eta_+ > \eta \ge H_E = H_+$.

**Lemma 4.2 (Harmonically flat smoothing of $(M, g)$).**
*There exist a sufficiently large radius $R_E > 4$ (so that $M \setminus K_E \cong \{|x| > R_E/4\}$ lies in the AF chart of $E$ and is disjoint from $F \cup (\Sigma \times [0, t_c])$, where we write $B^{\mathrm{AF}}_r := M \setminus \{|x| > r\}$ for $r \ge R_E/4$), an integer $k_0 \ge 1$, and a sequence of smooth Riemannian metrics $\{g_k\}_{k \ge k_0}$ on $M$ (with $\delta_k := t_c / (4k)$ and $R_k := 8 R_E + k$) such that:*
1. *each $(M, g_k)$ is complete, satisfies $R_{g_k} \ge 0$ everywhere on $M$, $R_{g_k} \ge c_k > 0$ strictly on $B^{\mathrm{AF}}_{R_E}$ (for some $c_k > 0$), and is harmonically flat at infinity in the sense of [7, Definition 1]: on $\{|x| \ge 2 R_k\}$, $g_k = u_k^4 \delta_{\mathrm{Eucl}}$ with $u_k > 0$ Euclidean-harmonic and $u_k(x) = 1 + A_k / |x| + O(|x|^{-2})$;*
2. *its total mass $m_k := 2 A_k = m_{\mathrm{ADM}}(M, g_k)$ satisfies $\lim_{k \to \infty} m_k = m_{\mathrm{ADM}}(E, g_E)$;*
3. *on $B^{\mathrm{AF}}_{2 R_E}$, $g_k = u_k^4 \hat g_{\delta_k}$ is uniformly equivalent and uniformly Lipschitz (independent of $k$), $g_k \to g$ uniformly in $C^0(B^{\mathrm{AF}}_{2 R_E})$, and $g_k \to g$ in $C^\infty_{\mathrm{loc}}(M \setminus \Sigma)$;*
4. *for all $k \ge k_0$ and every $r \ge R_E - 1$, the coordinate sphere $S_r = \{|x| = r\}$ has strictly positive outward mean curvature $H_{S_r}(g_k) > 0$.*

*Proof.* Apply Lemma 4.1 on $\Sigma \times [-t_c, t_c]$ to obtain $\hat g_{\delta_k}$ with $R_{\hat g_{\delta_k}} \ge -C_E$ on $\Sigma \times [-\delta_k/2, \delta_k/2]$ and $\hat g_{\delta_k} = g$ elsewhere. Set $\chi_k(x) := \chi(|x|/R_k - 1)$ on the AF end (extended by $0$ inside) and $\bar g_k := (1 - \chi_k) \hat g_{\delta_k} + \chi_k \delta_{\mathrm{Eucl}}$. By (1.1), on $\{|x| > R_E/4\}$ we have $|\bar g_{k, ij} - \delta_{ij}| \le C |x|^{-p}$, $|\partial \bar g_k| \le C |x|^{-p-1}$, and $|\partial^2 \bar g_k| \le C |x|^{-p-2}$ with $C$ independent of $k$ (since $|\partial^j \chi_k| \le C R_k^{-j}$ on $[R_k, 2 R_k]$). Hence $H_{S_r}(\bar g_k) = \frac{2}{r} + O(r^{-1-p})$ uniformly in $k$; fix $R_E > 4$ large enough that $H_{S_r}(\bar g_k) \ge \frac{1}{r}$ for all $r \ge R_E - 1$ and all $k$ (and $\bar g_k$ is uniformly equivalent to $\delta_{\mathrm{Eucl}}$ on $\{|x| > R_E/4\}$).

Fix $\eta_0 \in C_c^\infty(\operatorname{int} B^{\mathrm{AF}}_{2 R_E})$ with $0 \le \eta_0 \le 1$ and $\eta_0 \equiv 1$ on $B^{\mathrm{AF}}_{R_E}$. Choose $\theta_k \in C_c^\infty(\Sigma \times (-\delta_k, \delta_k))$ with $0 \le \theta_k \le 1$ and $\theta_k \equiv 1$ on $\Sigma \times [-\delta_k/2, \delta_k/2]$, put $\psi_k := (C_E + 1)\theta_k + \delta_k \eta_0$, and put $\zeta_k(x) := \chi(2|x|/R_k - 1)$ ($0$ on $B^{\mathrm{AF}}_{R_k/2}$, $1$ on $\{|x| \ge R_k\}$). Define $f_k := \zeta_k R_{\bar g_k} - \psi_k \in C_c^\infty(M)$ (supported in $B^{\mathrm{AF}}_{2 R_k}$, since $R_{\bar g_k} = 0$ on $\{|x| \ge 2 R_k\}$). Note that $R_{\bar g_k} - f_k$ equals $R_{\hat g_{\delta_k}} + \psi_k \ge 0$ on $B^{\mathrm{AF}}_{R_k/2}$ (and $\ge \delta_k > 0$ on $B^{\mathrm{AF}}_{R_E}$), equals $(1 - \zeta_k) R_{g_E} \ge 0$ on $\{R_k/2 \le |x| \le R_k\}$, and vanishes on $\{|x| \ge R_k\}$.

Since $|R_{\bar g_k}| \le C R_k^{-p-2}$ on $\{R_k/2 \le |x| \le 2 R_k\}$ (volume $\le C R_k^3$) and $p > 1/2$, we have
$$
\|f_k\|_{L^{3/2}(M, \bar g_k)} \le C \bigl(\delta_k^{2/3} + R_k^{-p}\bigr) \to 0, \qquad
\|f_k\|_{L^{6/5}(M, \bar g_k)} \le C \bigl(\delta_k^{5/6} + R_k^{1/2 - p}\bigr) \to 0.
$$
Next, we have a uniform Sobolev inequality $\|w\|_{L^6(M, \bar g_k)} \le C_S \|\nabla_{\bar g_k} w\|_{L^2(M, \bar g_k)}$ for all $w \in C_c^\infty(M)$: since $\bar g_k$ is uniformly bi-Lipschitz to a fixed smooth AF metric, it suffices to note that on $A := \{R_E \le |x| \le 2 R_E\}$, integrating $w(r, \omega) = -\int_r^\infty \partial_s w(s, \omega) \, ds$ gives $|w(r, \omega)|^2 \le r^{-1} \int_r^\infty |\partial_s w|^2 s^2 \, ds$ and hence $\|w\|_{L^2(A)} \le C \|\nabla w\|_{L^2(\{|x| \ge R_E\})}$; then the Euclidean Sobolev inequality applied to $(1 - \eta_0) w$ and the Poincaré--Sobolev inequality $H^1(B^{\mathrm{AF}}_{2 R_E}) \hookrightarrow L^6(B^{\mathrm{AF}}_{2 R_E})$ (as $B^{\mathrm{AF}}_{2 R_E}$ is connected and contains $A$) yield the bound.

Let $\dot H^1(M)$ be the completion of $C_c^\infty(M)$ under $\|\nabla_{\bar g_k} \cdot\|_{L^2}$. By Hölder's inequality, $\bigl|\int_M f_k w^2 \, dV_{\bar g_k}\bigr| \le C_S^2 \|f_k\|_{L^{3/2}} \|\nabla w\|_{L^2}^2$, so for all sufficiently large $k \ge k_0$, the bilinear form $\mathcal{B}_k(w, \varphi) := \int_M \bigl(\langle \nabla w, \nabla \varphi \rangle_{\bar g_k} + \frac{1}{8} f_k w \varphi\bigr) dV_{\bar g_k}$ satisfies $\mathcal{B}_k(w, w) \ge \frac{1}{2} \|\nabla w\|_{L^2}^2$. By Lax--Milgram, there is a unique $w_k \in \dot H^1(M)$ solving $-\Delta_{\bar g_k} w_k + \frac{1}{8} f_k w_k = -\frac{1}{8} f_k$, with $\|\nabla w_k\|_{L^2} + \|w_k\|_{L^6} \le C \|f_k\|_{L^{6/5}} \to 0$. Since $\bar g_k, f_k \in C^\infty(M)$, elliptic regularity gives $w_k \in C^\infty(M)$.

On $B^{\mathrm{AF}}_{3 R_E}$, $\bar g_k$ is uniformly Lipschitz (so $\Delta_{\bar g_k}$ has uniformly equicontinuous principal coefficients and uniformly $L^\infty$ first-order coefficients), and $\|f_k(1 + w_k)\|_{L^6} \le \|f_k\|_{L^6} + \|f_k\|_{L^\infty} \|w_k\|_{L^6} \le C(\delta_k^{1/6} + \|w_k\|_{L^6}) \to 0$. Interior Calderón--Zygmund $W^{2,6}$ estimates and Morrey's embedding $W^{2,6} \hookrightarrow C^{1,1/2}$ give $\|w_k\|_{C^{1,1/2}(B^{\mathrm{AF}}_{2 R_E})} \to 0$. Similarly, for any $r \ge R_E - 1$, rescaling $Y = x/r$ on $A_1 := \{1/2 \le |Y| \le 2\}$ (note $(R_E - 1)/2 > R_E/4$, so $\{r/2 \le |x| \le 2r\} \subset \{|x| > R_E/4\}$ lies in the AF chart and is disjoint from $\Sigma \times [-t_c, t_c]$), $\tilde w(Y) := w_k(r Y)$ satisfies $\Delta_{\tilde g_k} \tilde w = \frac{1}{8} \tilde f (1 + \tilde w)$ with $\tilde f(Y) := r^2 f_k(r Y)$, $\|\tilde w\|_{L^6(A_1)} = r^{-1/2} \|w_k\|_{L^6(\{r/2 \le |x| \le 2r\})} \le r^{-1/2} \|w_k\|_{L^6(M)}$, and $\|\tilde f\|_{L^\infty(A_1)} \le C (R_E^2 \delta_k + R_k^{-p})$ (and $\tilde f \equiv 0$ for $r > 4 R_k$). Interior $W^{2,6}$ and Morrey's embedding on $\{3/4 \le |Y| \le 3/2\}$ yield
$$
\sup_{|x| \ge R_E - 1} \bigl(|w_k(x)| + |x| |\nabla w_k(x)|\bigr) \to 0 \quad (k \to \infty), \qquad
|w_k(x)| \le C |x|^{-1/2} \|w_k\|_{L^6(M)} \quad (|x| > 4 R_k).
$$
Set $u_k := 1 + w_k$ and $g_k := u_k^4 \bar g_k$. For large $k$, $u_k \ge 1/2$ everywhere, so $g_k$ is smooth and complete, and $R_{g_k} = u_k^{-5}(-8\Delta_{\bar g_k} u_k + R_{\bar g_k} u_k) = u_k^{-4}(R_{\bar g_k} - f_k) \ge 0$, with $R_{g_k} \ge c_k > 0$ on $B^{\mathrm{AF}}_{R_E}$. On $\{|x| > 2 R_k\}$, $\Delta_0 w_k = 0$ and $w_k(x) = O(|x|^{-1/2})$, so its Kelvin transform $\hat w_k(y) := |y|^{-1} w_k(y/|y|^2)$ is harmonic on $B_{1/(2 R_k)}(0) \setminus \{0\}$ with $\hat w_k(y) = o(|y|^{-1})$ as $y \to 0$; hence $0$ is a removable singularity (comparing $\hat w_k$ with the harmonic extension of $\hat w_k|_{\partial B_\delta}$ plus $\pm \varepsilon |y|^{-1}$ and letting $\varepsilon \to 0$). Setting $A_k := \hat w_k(0)$ gives $u_k(x) = 1 + A_k/|x| + O(|x|^{-2})$ and $\partial_r u_k(x) = -A_k/|x|^2 + O(|x|^{-3})$. (Rescaling $y = x/(2 R_k)$ matches [7, Definitions 1 and 2] with $a = (2 R_k)^{1/2}$, $b = A_k (2 R_k)^{-1/2}$, and total mass $2ab = 2 A_k = m_{\mathrm{ADM}}(M, g_k)$.)

For (2), integrating $\Delta_{\bar g_k} u_k = \frac{1}{8} f_k u_k$ over $B^{\mathrm{AF}}_\Lambda$ and letting $\Lambda \to \infty$ gives $-4\pi A_k = \frac{1}{8} \int_M f_k u_k \, dV_{\bar g_k}$, so
$$
m_k = 2 A_k = -\frac{1}{16\pi} \int_M f_k \, dV_{\bar g_k} - \frac{1}{16\pi} \int_M f_k w_k \, dV_{\bar g_k}.
$$
Here $\bigl|\int_M f_k w_k\bigr| \le \|f_k\|_{L^{6/5}} \|w_k\|_{L^6} \to 0$, $\int_M \psi_k \le C \delta_k \to 0$, and $\int_{R_k/2 \le |x| \le R_k} \zeta_k R_{g_E} \, dV_{g_E} \to 0$ because $R_{g_E} \in L^1(E)$. On $\{R_k \le |x| \le 2 R_k\}$, expanding the scalar curvature around $\delta_{\mathrm{Eucl}}$ gives $R_{\bar g_k} = \sum_{i,j} \partial_i(\partial_j \bar g_{k, ij} - \partial_i \bar g_{k, jj}) + O(R_k^{-2p-2})$ and $\sqrt{\det \bar g_k} = 1 + O(R_k^{-p})$, so $R_{\bar g_k} \, dV_{\bar g_k} = \sum_{i,j} \partial_i(\partial_j \bar g_{k, ij} - \partial_i \bar g_{k, jj}) \, dx + O(R_k^{-2p-2}) \, dx$. Since $p > 1/2$, $R_k^3 \cdot R_k^{-2p-2} = R_k^{1 - 2p} \to 0$. Since $\bar g_k = \delta_{\mathrm{Eucl}}$ to all orders at $S_{2 R_k}$ and $\bar g_k = g_E$ to all orders at $S_{R_k}$, the divergence theorem and (1.2) give
$$
-\frac{1}{16\pi} \int_{R_k \le |x| \le 2 R_k} \sum_{i,j=1}^3 \partial_i\bigl(\partial_j \bar g_{k, ij} - \partial_i \bar g_{k, jj}\bigr) \, dx
= \frac{1}{16\pi} \int_{S_{R_k}} \sum_{i,j=1}^3 \bigl(\partial_j g_{E, ij} - \partial_i g_{E, jj}\bigr) \frac{x^i}{|x|} \, dS \to m_{\mathrm{ADM}}(E, g_E).
$$

For (3), $\|w_k\|_{C^{1,1/2}(B^{\mathrm{AF}}_{2 R_E})} \to 0$ and Lemma 4.1(2) give uniform Lipschitz bounds and $C^0$ convergence on $B^{\mathrm{AF}}_{2 R_E}$. On any compact $K \subset M \setminus \Sigma$, for large $k$ we have $\bar g_k = g$ and $f_k = -\delta_k \eta_0 \to 0$ in $C^\infty$ on a neighborhood of $K$, while $w_k \to 0$ in $L^\infty$, so interior Schauder bootstrapping yields $w_k \to 0$ in $C^\infty(K)$. For (4), $H_{S_r}(g_k) = u_k^{-2}\bigl(H_{S_r}(\bar g_k) + 4 u_k^{-1} \partial_\nu u_k\bigr) \ge u_k^{-2}\bigl(\frac{1}{r} - \frac{o_k(1)}{r}\bigr) > 0$ for all $r \ge R_E - 1$ and all large $k$. $\square$

### 4.2. Monotonicity formula and outer-minimizing horizons

**Lemma 4.3 (Area monotonicity in uniformly Lipschitz smooth metrics).**
*Let $\tilde g$ be a smooth Riemannian metric on the Euclidean ball $B_{s_1}(0) \subset \mathbb{R}^3$ satisfying $\tilde g_{ab}(0) = \delta_{ab}$ and $\max_{a,b,c} |\partial_c \tilde g_{ab}(y)| \le L$ on $B_{s_1}(0)$. There exists $s_* = s_*(L) \in (0, 1)$ (depending only on $L$, not on second derivatives of $\tilde g$) such that for every $s_0 \in (0, \min(s_1, s_*)]$ and every smooth $\tilde g$-minimal surface $\Sigma$ properly embedded in $B_{s_0}(0)$ (with $\partial \Sigma = \emptyset$ in $B_{s_0}(0)$) containing $0$, we have $|\Sigma|_{\tilde g} \ge \frac{\pi}{8} s_0^2$.*

*Proof.* Set $r(y) := |y|$ and $X(y) := \sum_{a=1}^3 y^a \partial_a$. For $s_*$ small enough that $\frac{1}{2}\delta \le \tilde g \le 2\delta$ on $B_{s_0}(0)$, we have $|\tilde g_{ab}(y) - \delta_{ab}| \le C L r$ and $|\Gamma^a_{bd}(y)| \le C L$. For any $\tilde g$-unit vector $e = e^b \partial_b$, $\langle \nabla^{\tilde g}_e X, e \rangle_{\tilde g} = \tilde g_{ac}(e^a + \Gamma^a_{bd} e^b y^d) e^c = 1 + O(L r)$, so $\operatorname{div}_\Sigma X \ge 2 - C_1 r$ on $\Sigma$ for $C_1 = C_1(L)$. Also $|\nabla_\Sigma r|_{\tilde g} |X|_{\tilde g} \le |\nabla_{\tilde g} r|_{\tilde g} |X|_{\tilde g} \le (1 + C_2 r) r$ for $C_2 = C_2(L)$.

Put $\phi(u) := 1 - \chi(2u - 1)$ (so $\phi \equiv 1$ on $[0, 1/2]$, $\phi \equiv 0$ on $[1, \infty)$, $\phi' \le 0$), and for $s \in (0, s_0)$ set $\mu_\phi(s) := \int_\Sigma \phi(r/s) \, dA_{\tilde g} > 0$. Since $\phi(r/s) X$ is smooth and compactly supported in $B_s(0)$ and $\Sigma$ is $\tilde g$-minimal, the first variation formula gives
$$
0 = \int_\Sigma \operatorname{div}_\Sigma\bigl(\phi(r/s) X\bigr) \, dA_{\tilde g}
= \int_\Sigma \phi(r/s) \operatorname{div}_\Sigma X \, dA_{\tilde g} + \frac{1}{s} \int_\Sigma \phi'(r/s) \langle \nabla_\Sigma r, X \rangle_{\tilde g} \, dA_{\tilde g}.
$$
Since $-\phi'(r/s) \ge 0$ and $\mu'_\phi(s) = -s^{-2} \int_\Sigma r \phi'(r/s) \, dA_{\tilde g}$, this implies $(2 - C_1 s) \mu_\phi(s) \le (1 + C_2 s) s \mu'_\phi(s)$. With $C_3 := C_1 + 2 C_2$, we have $\frac{2 - C_1 s}{1 + C_2 s} \ge 2 - C_3 s$, so $\frac{d}{ds}\log\bigl(e^{C_3 s} s^{-2} \mu_\phi(s)\bigr) \ge 0$ on $(0, s_0)$. Because $\Sigma$ is smooth at $0$ and $\tilde g(0) = \delta$, $\lim_{s \to 0^+} s^{-2} \mu_\phi(s) = \int_{\mathbb{R}^2} \phi(|z|) \, dz \ge \pi/4$. Choosing $s_*(L)$ with $C_3 s_* \le \log 2$ and letting $s \uparrow s_0$ gives $|\Sigma|_{\tilde g} \ge \lim_{s \uparrow s_0} \mu_\phi(s) \ge \frac{\pi}{4} e^{-C_3 s_0} s_0^2 \ge \frac{\pi}{8} s_0^2$. $\square$

**Lemma 4.4 (Outer-minimizing horizons $S_k$).**
*Fix $\eta \in (0, 2)$ and let $\epsilon_0(\eta)$ be given by Theorem 2.1. There exists $\epsilon = \epsilon(\eta) \in (0, \epsilon_0(\eta)]$ (depending only on $\eta$) such that if $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$ satisfies $m_{\mathrm{ADM}}(E, g_E) < \epsilon / (16\sqrt{\pi})$, then for all sufficiently large $k$ (with $g_k$ as in Lemma 4.2 and $F_1 := F \setminus \{t > -t_1\}$), there exists a compact connected smooth domain $\Omega_k \subset M$ with boundary $S_k := \partial \Omega_k$ satisfying:*
1. *$F \setminus \{t > -t_0/8\} \subset \operatorname{int}(\Omega_k)$ and $\Omega_k \subset B^{\mathrm{AF}}_{R_E - 1}$;*
2. *$\Omega_k$ minimizes $g_k$-perimeter $P_{g_k}(\Omega; M)$ among all bounded Caccioppoli sets $\Omega \subset M$ containing $F_1$;*
3. *$S_k$ is a nonempty, smooth, closed, embedded, stable $g_k$-minimal surface, every connected component $S'$ of $S_k$ is diffeomorphic to $S^2$ and satisfies $\lambda_1(-\Delta_{S'} + K_{S'}) \ge c_k / 2 > 0$, and $|S_k|_{g_k} \le \epsilon^2 / 4$;*
4. *if $b_1(E) = 0$, then $S_k$ is a single connected two-sphere and $b_1(\Omega_k) = 0$.*

*Proof.* Put $t_{1/2} := (t_0 + t_1)/2 \in (t_0, t_1)$. By Lemma 2.2(4) and Lemma 4.2(3), for all large $k$ the spheres $\{t = \text{const}\}$ satisfy $H_t(g_k) < 0$ (with respect to $+\nabla_{g_k} t / |\nabla_{g_k} t|_{g_k}$) on $[-t_1, -t_{1/2}]$. By BV compactness and lower semicontinuity of perimeter, there exists a Caccioppoli set $\Omega_k$ minimizing $P_{g_k}(\Omega; M)$ among all Caccioppoli sets with $F_1 \subset \Omega \subset B^{\mathrm{AF}}_{R_E}$.

On $\{|x| \ge R_E - 1\}$, the smooth unit vector field $X := \nabla_{g_k} |x| / |\nabla_{g_k} |x||_{g_k}$ satisfies $\operatorname{div}_{g_k} X = H_{S_{|x|}}(g_k) > 0$ by Lemma 4.2(4). For any bounded Caccioppoli set $\Omega \subset M$ and a.e. $r_0 \in (R_E - 1, R_E)$ (so $\mathcal{H}^2(\partial^* \Omega \cap S_{r_0}) = 0$), applying the Gauss--Green theorem to $X$ on $\Omega \cap \{|x| > r_0\}$ gives
$$
\int_{\Omega \cap \{|x| > r_0\}} \operatorname{div}_{g_k} X \, dV_{g_k}
= \int_{\partial^* \Omega \cap \{|x| > r_0\}} \langle X, \nu_\Omega \rangle_{g_k} \, d\mathcal{H}^2_{g_k} - \mathcal{H}^2_{g_k}(\Omega^{(1)} \cap S_{r_0})
\le P_{g_k}(\Omega; M) - P_{g_k}(\Omega \cap B^{\mathrm{AF}}_{r_0}; M).
$$
Hence $\Omega_k$ minimizes $P_{g_k}$ among *all* bounded Caccioppoli sets containing $F_1$, and $|\Omega_k \cap \{|x| > R_E - 1\}| = 0$. By the identical argument applied to $Y := -\nabla_{g_k} t / |\nabla_{g_k} t|_{g_k}$ (which has $\operatorname{div}_{g_k} Y = -H_t(g_k) > 0$) on $\{t < t_a\} \setminus \Omega_k$ for a.e. $t_a \in (-t_1, -t_{1/2})$, we have $|\{t < -t_{1/2}\} \setminus \Omega_k| = 0$.

Thus $\Omega_k$ is an unconstrained local perimeter minimizer in the open smooth three-manifold $\operatorname{int}(B^{\mathrm{AF}}_{R_E}) \setminus F_1$. By the classical De Giorgi--Fleming--Almgren interior regularity theorem for area-minimizing boundaries in dimension $3$, passing to the canonical closed representative, $S_k = \partial \Omega_k$ is a smooth, closed, embedded, stable $g_k$-minimal surface contained in $B^{\mathrm{AF}}_{R_E - 1} \setminus \{t < -t_{1/2}\}$. Since $F_1 \subset \Omega_k$ and $S_{R_E} \cap \Omega_k = \emptyset$, $S_k$ is nonempty. Dropping any connected component of $\Omega_k$ not containing $F_1$ would preserve $F_1 \subset \Omega_k$ and strictly decrease $|S_k|_{g_k}$, so $\Omega_k$ is connected.

For any component $S'$ of $S_k$ and any $\varphi \in C^\infty(S')$, the second variation of area and the traced Gauss equation $\operatorname{Ric}_{g_k}(\nu, \nu) + |II|^2 = \frac{1}{2} R_{g_k} - K_{S'} + \frac{1}{2}|II|^2$ (since $H_{S'} = 0$) give
$$
0 \le \int_{S'} \bigl(|\nabla_{S'} \varphi|^2 - (|II|^2 + \operatorname{Ric}_{g_k}(\nu, \nu)) \varphi^2\bigr) \, dA_{g_k}
\le \int_{S'} \bigl(|\nabla_{S'} \varphi|^2 + K_{S'} \varphi^2\bigr) \, dA_{g_k} - \frac{c_k}{2} \int_{S'} \varphi^2 \, dA_{g_k},
$$
so $\lambda_1(-\Delta_{S'} + K_{S'}) \ge c_k / 2 > 0$. Setting $\varphi \equiv 1$ gives $2\pi \chi(S') = \int_{S'} K_{S'} \, dA_{g_k} > 0$; since $S'$ is closed, connected, and orientable, $S' \cong S^2$.

Moreover, $(M, g_k)$ is complete, smooth, harmonically flat at infinity (hence asymptotically flat with $R_{g_k} \equiv 0$ outside $B^{\mathrm{AF}}_{R_k}$), has $R_{g_k} \ge 0$, and $S_k$ is an outer-minimizing horizon in the sense of [7, Definitions 3--6] (by (2)). By Bray's Riemannian Penrose inequality [7, Theorem 1], $m_k \ge \sqrt{|S_k|_{g_k} / (16\pi)} > 0$. Since $m_k \to m_{\mathrm{ADM}}(E, g_E) < \epsilon / (16\sqrt{\pi})$, for all large $k$ we have $0 < m_k < \epsilon / (8\sqrt{\pi})$, hence $|S_k|_{g_k} \le 16\pi m_k^2 < \epsilon^2 / 4$.

On the compact set $F \setminus \{t > -t_0/16\}$, $g_k \to g_F$ in $C^\infty$, so applying Lemma 4.3 (in $g_F$-normal coordinates centered at any $q \in F \setminus \{t > -t_0/8\}$, linearly normalized so $g_k(q) = \delta$) yields a constant $a_F = a_F(\eta) > 0$ such that any point of $S_k$ in $F \setminus \{t > -t_0/8\}$ forces $|S_k|_{g_k} \ge a_F$ for all large $k$. Fix $\epsilon := \min(\epsilon_0(\eta), \sqrt{a_F})$. Then $|S_k|_{g_k} < \epsilon^2/4 < a_F$, so $S_k$ is disjoint from $F \setminus \{t > -t_0/8\}$; since this set is connected and contains $F_1 \subset \operatorname{int}(\Omega_k)$, it lies in $\operatorname{int}(\Omega_k)$.

Finally, suppose $b_1(E) = 0$. Replace $\{|x| \ge R_E\}$ by a closed three-ball $B_\infty$ to obtain a closed connected orientable three-manifold $\widehat M = B^{\mathrm{AF}}_{R_E} \cup_{S_{R_E}} B_\infty$. Since $F$ and $B_\infty$ are three-balls glued along $S^2$, Mayer--Vietoris gives $b_1(\widehat M) = b_1(E) = 0$. By Lemma 2.3(a), each component $S_k^{(j)}$ of $S_k$ separates $\widehat M$ into two connected open sets $A_j \sqcup B_j$ with $B_\infty \subset B_j$ (so $A_j \subset \operatorname{int} B^{\mathrm{AF}}_{R_E}$). If $F_1 \subset B_j$, then depending on whether $\Omega_k$ lies on the $A_j$-side or the $B_j$-side of $S_k^{(j)}$ near $S_k^{(j)}$, either $\Omega_k \setminus \overline{A_j}$ or $\Omega_k \cup \overline{A_j}$ contains $F_1$, lies in $B^{\mathrm{AF}}_{R_E}$, and has boundary contained in $S_k \setminus \overline{A_j}$, hence strictly smaller perimeter than $\Omega_k$ (since $S_k^{(j)}$ is removed), a contradiction. Hence $F_1 \subset A_1$, so $\overline{A_1}$ is a valid competitor with $\partial A_1 = S_k^{(1)}$, giving $|S_k^{(1)}|_{g_k} \ge |S_k|_{g_k}$. Thus $S_k = S_k^{(1)}$ is connected and $\Omega_k = \overline{A_1}$. Mayer--Vietoris for $\widehat M = \Omega_k \cup_{S_k} \overline{B_1}$ (using $H_1(S^2; \mathbb{Q}) = 0$) gives $b_1(\Omega_k) = 0$. $\square$

### 4.3. Topological reduction and capping (used only when $b_1(E) > 0$)

When $b_1(E) = 0$, Lemma 4.4(4) already gives $b_1(\Omega_k) = 0$ and a single boundary sphere $S_k$, so Lemmas 4.5 and 4.6 are not needed. The next two lemmas reduce the general case $b_1(E) > 0$ to the same hypotheses.

**Lemma 4.5 (Minimal-sphere cuts and free-group cover).**
*Let $\Omega_k \subset (M, g_k)$ be as in Lemma 4.4, and set $r := b_1(\Omega_k) \ge 0$. There exist $r$ pairwise disjoint smooth closed embedded two-spheres $T_1, \dots, T_r \subset \operatorname{int}(\Omega_k)$, each $g_k$-minimal with $\lambda_1(-\Delta_{T_i} + K_{T_i}) \ge c_k / 2 > 0$, such that cutting $\Omega_k$ along $T_1, \dots, T_r$ yields a compact connected orientable three-manifold $P_r$ with $b_1(P_r) = 0$. Consequently, there exist a smooth connected covering map $\pi : \widetilde M \to M$ (with deck group the free group $\mathbb{F}_r$) and an exhaustion of $\widetilde \Omega_k := \pi^{-1}(\Omega_k)$ by compact connected smooth submanifolds $K_0 \subset K_1 \subset \dots$ (with $\bigcup_{n=0}^\infty \operatorname{int}_{\widetilde \Omega_k}(K_n) = \widetilde \Omega_k$) such that each $K_n$ has $b_1(K_n) = 0$ and $\partial K_n$ is a finite disjoint union of smooth $(\pi^* g_k)$-minimal two-spheres (each a lift of a component of $S_k$ or of some $T_i$) satisfying $\lambda_1(-\Delta + K) \ge c_k / 2 > 0$.*

*Proof.* Set $P_0 := \Omega_k$. Inductively, suppose $P_j$ ($0 \le j < r$) is a compact connected orientable three-manifold obtained by cutting $\Omega_k$ along pairwise disjoint minimal spheres $T_1, \dots, T_j \subset \operatorname{int}(\Omega_k)$, with $b_1(P_j) = r - j \ge 1$ and $\partial P_j$ a finite disjoint union of smooth $g_k$-minimal two-spheres. By Poincaré--Lefschetz duality and the universal coefficient theorem, $H_2(P_j, \partial P_j; \mathbb{Z}) \cong H^1(P_j; \mathbb{Z}) \cong \mathbb{Z}^{r - j} \neq 0$. Since $H_1(\partial P_j; \mathbb{Z}) = 0$, the map $H_2(P_j; \mathbb{Z}) \to H_2(P_j, \partial P_j; \mathbb{Z})$ is surjective; choose $\alpha \in H_2(P_j; \mathbb{Z})$ with nonzero image in $H_2(P_j, \partial P_j; \mathbb{Z})$, represented by a fixed integral $2$-cycle $Z_0$ in $P_j$.

Choose a smooth function $\rho_P \in C^\infty(P_j)$ supported in a small collar of $\partial P_j$ with $\rho_P = 0$ and $\partial_\upsilon \rho_P = 1$ on $\partial P_j$ ($\upsilon$ outward to $P_j$), and set $h_m := (1 + m^{-1}\rho_P)^4 g_k$ for large integers $m$. Then $h_m \to g_k$ in $C^\infty(P_j)$ and $H_{\partial P_j, \upsilon}(h_m) = 4/m > 0$ (so in the convention of White [9], where principal curvatures are taken with respect to the inward normal $\nu_P = -\upsilon$ via $\kappa_1 + \kappa_2 = -\operatorname{tr}(\nabla \nu_P) = H_{\partial P_j, \upsilon}$, $(P_j, h_m)$ is strongly $2$-convex at every point of $\partial P_j$). By Federer--Fleming compactness and the isoperimetric inequality for integral currents (so the homology class $\alpha$ is closed in the flat topology), there exists an integral $2$-cycle $Z_m$ in $P_j$ representing $\alpha$ of least $h_m$-mass. For every $C^1$ vector field $X$ on $P_j$ with $\langle X, \nu_P \rangle \ge 0$ on $\partial P_j$, its flow $\phi_t$ ($t \ge 0$) maps $P_j$ into $P_j$ and preserves the homology class of $Z_m$, so the associated integral $2$-varifold $V_m := |Z_m|$ minimizes area to first order in $(P_j, h_m)$. By White [9, Theorem 1], $\operatorname{spt} Z_m \cap \partial P_j = \emptyset$.

Extend $(P_j, g_k)$ and $\rho_P$ smoothly across $\partial P_j$ to a slightly larger open three-manifold $\widetilde P_j$, setting $\tilde h_m := (1 + m^{-1}\tilde \rho_P)^4 \tilde g_k \to \tilde g_k$ in $C^\infty(\widetilde P_j)$. Since $\operatorname{spt} Z_m \subset \operatorname{int}(P_j)$, each $Z_m$ is locally $h_m$-mass-minimizing in $\operatorname{int}(P_j)$, hence a finite integer combination of smooth $h_m$-minimal surfaces; by the conformal mean curvature formula, its $\tilde g_k$-mean curvature satisfies $|H_{\tilde g_k}| = 4 |\partial_\nu \log(1 + m^{-1}\tilde \rho_P)| = O(1/m) \to 0$, and $\mathbf{M}_{h_m}(Z_m) \le \mathbf{M}_{h_m}(Z_0) \le C$. Passing to a subsequence, by Federer--Fleming compactness and Allard's compactness theorem for integral varifolds in the fixed metric $(\widetilde P_j, \tilde g_k)$, $Z_m \to Z$ in the flat topology on $P_j$ (with $Z$ an integral $2$-cycle representing $\alpha$) and the associated $\tilde g_k$-integral $2$-varifolds $\widetilde V_m$ of $Z_m$ converge to $V$, a stationary integral $2$-varifold in $(\widetilde P_j, \tilde g_k)$ supported in $P_j$. For each connected component $C$ of $\partial P_j$, applying White [9, Theorem 4(2)] to $V$ on $N_C := P_j \setminus (\partial P_j \setminus C)$ inside the open manifold $\widetilde P_j \setminus (\partial P_j \setminus C)$ (so $N_C$ has connected minimal boundary $C$) splits $V|_{N_C} = W_C + W'_C$ with $\operatorname{spt} W_C \subset C$ and $\operatorname{spt} W'_C \cap C = \emptyset$. Thus there is an open neighborhood $U_C$ of $C$ in $P_j$ with $\operatorname{spt} V \cap (U_C \setminus C) = \emptyset$. By lower semicontinuity of $g_k$-mass on open sets $O \Subset U_C \setminus C$, $\|Z\|_{g_k}(O) \le \liminf_m \|Z_m\|_{g_k}(O) = \liminf_m \mu_{\widetilde V_m}(O) \le \mu_V(\overline{O}) = 0$, so $\operatorname{spt} Z \cap (U_C \setminus C) = \emptyset$.

Hence $Z = Z_\partial + Z_{\mathrm{int}}$, where $Z_\partial := Z \llcorner \partial P_j$ and $Z_{\mathrm{int}} := Z \llcorner \operatorname{int}(P_j)$ are integral $2$-cycles with disjoint compact supports. Since $[Z_\partial] = 0$ in $H_2(P_j, \partial P_j; \mathbb{Z})$, $[Z_{\mathrm{int}}]$ equals the image of $\alpha$ and is nonzero. For any integral $2$-cycle $Z'$ in $P_j$ representing $\alpha$, $\mathbf{M}_{g_k}(Z) \le \liminf_m \mathbf{M}_{h_m}(Z_m) \le \liminf_m \mathbf{M}_{h_m}(Z') = \mathbf{M}_{g_k}(Z')$; since $\mathbf{M}_{g_k}(Z) = \mathbf{M}_{g_k}(Z_\partial) + \mathbf{M}_{g_k}(Z_{\mathrm{int}})$, $Z_{\mathrm{int}}$ is mass-minimizing in its homology class in $\operatorname{int}(P_j)$. By classical interior regularity for area-minimizing codimension-one integral currents in a smooth orientable three-manifold (Federer--Fleming, De Giorgi, Almgren), $Z_{\mathrm{int}} = \sum_{\ell=1}^q n_\ell [\Sigma_\ell]$ ($n_\ell \in \mathbb{Z}_{>0}$) for pairwise disjoint smooth closed connected embedded orientable stable $g_k$-minimal surfaces $\Sigma_\ell \subset \operatorname{int}(P_j)$. As in Lemma 4.4, each $\Sigma_\ell$ is an $S^2$ with $\lambda_1(-\Delta + K) \ge c_k / 2 > 0$. At least one component, call it $T_{j+1}$, has nonzero class in $H_2(P_j, \partial P_j; \mathbb{Z})$, so $T_{j+1}$ does not separate $P_j$ (otherwise it would bound one piece modulo $\partial P_j$). Cutting $P_j$ along $T_{j+1}$ yields a connected $P_{j+1}$ with two new minimal boundary spheres $T_{j+1}^\pm$. Mayer--Vietoris for $P_j = (P_j \setminus T_{j+1}) \cup (T_{j+1} \times (-1, 1))$ gives $0 \to H_1(P_{j+1}; \mathbb{Q}) \to H_1(P_j; \mathbb{Q}) \to \widetilde H_0(S^2 \sqcup S^2; \mathbb{Q}) \to 0$, so $b_1(P_{j+1}) = b_1(P_j) - 1$. After $r$ steps we obtain $P_r$ with $b_1(P_r) = 0$.

Now cut all of $M$ along $T_1, \dots, T_r \subset \operatorname{int}(\Omega_k)$ to obtain a smooth manifold $M_c$ with boundary $\bigsqcup_{i=1}^r (T_i^+ \sqcup T_i^-)$ containing $P_r$ (connected, since every path in $M$ to $P_r$ stopped at its first intersection with $\bigcup_i T_i$ lies in $M_c$, and $P_r$ is connected). Let $\mathbb{F}_r = \langle e_1, \dots, e_r \rangle$ be the free group on $r$ generators, and form $\widetilde M := (\mathbb{F}_r \times M_c) / {\sim}$ by gluing $(w, x) \in \{w\} \times T_i^+$ to $(w e_i, x) \in \{w e_i\} \times T_i^-$ (using the original smooth two-sided collars of $T_i$ in $M$) for all $w \in \mathbb{F}_r$ and $i = 1, \dots, r$. Then $\pi : \widetilde M \to M$, $[w, x] \mapsto x$, is a smooth connected regular covering map, and $\widetilde \Omega_k = \pi^{-1}(\Omega_k) = (\mathbb{F}_r \times P_r) / {\sim}$. Let $\mathcal{B}_n \subset \mathbb{F}_r$ be the finite set of reduced words of length at most $n$ (a finite connected subtree of the Cayley tree of $\mathbb{F}_r$), and set $K_n := (\mathcal{B}_n \times P_r) / {\sim}$. Adding one leaf of $\mathcal{B}_n$ at a time glues a copy of $P_r$ along a single two-sphere $T_i$, so Mayer--Vietoris (using $b_1(P_r) = 0$ and $\widetilde H_0(S^2; \mathbb{Q}) = 0$) gives $b_1(K_n) = 0$ by induction. The boundary $\partial K_n$ consists of all copies $\{w\} \times S'$ ($w \in \mathcal{B}_n$, $S' \subset S_k$) together with the unglued spheres $\{w\} \times T_i^\pm$ corresponding to edges leaving $\mathcal{B}_n$, and $\bigcup_{n=0}^\infty \operatorname{int}_{\widetilde \Omega_k}(K_n) = \widetilde \Omega_k$. $\square$

**Lemma 4.6 (Positive-scalar-curvature capping; cf. [8, Proposition 1.1, Lemma 1.3, Lemma A.1]).**
*Let $(K, g_K)$ be a smooth compact connected orientable Riemannian three-manifold with $R_{g_K} > 0$ everywhere, $b_1(K) = 0$, and $\partial K = S_1 \sqcup P_1$, where $S_1 \cong S^2$ is minimal ($H_{S_1} = 0$) and $P_1$ is a finite (possibly empty) disjoint union of smooth minimal two-spheres ($H = 0$), each satisfying $\lambda_1(-\Delta + K) > 0$. Then there exist a smooth compact connected orientable three-manifold $\widehat K \supset K$ with $b_1(\widehat K) = 0$ and $\partial \widehat K = S_1$, and for all sufficiently small $\sigma > 0$ a smooth metric $\tilde g_\sigma$ on $\widehat K$ such that:*
1. *$R_{\tilde g_\sigma} > 0$ everywhere on $\widehat K$, $H_{S_1}(\tilde g_\sigma) \equiv 0$, and $|S_1|_{\tilde g_\sigma} \le (11/10)^4 |S_1|_{g_K}$;*
2. *on $K \setminus N_\sigma(P_1)$ (where $N_\sigma(P_1) := \{q \in K : \operatorname{dist}_{g_K}(q, P_1) < \sigma\}$), $\tilde g_\sigma = v_\sigma^4 g_K$ with $9/10 \le v_\sigma \le 11/10$;*
3. *as $\sigma \to 0^+$, $\tilde g_\sigma \to g_K$ in $C^\infty$ on every compact subset of $K \setminus P_1$.*

*Proof.* If $P_1 = \emptyset$, take $\widehat K = K$ and $\tilde g_\sigma = g_K$. Otherwise, for each component $(S', \gamma')$ of $P_1$, by the uniformization theorem write $\gamma' = e^{2w} g_*$ for a round metric $g_*$ on $S^2$ of Gauss curvature $1$ and area $4\pi$, with $w \in C^\infty(S^2)$. Define $\zeta(t) := 1 - \chi(2t - 1/2)$ on $(-1/4, 5/4)$ (so $\zeta \equiv 1$ on $(-1/4, 1/4]$ and $\zeta \equiv 0$ on $[3/4, 5/4)$), and set $h(t) := e^{2\zeta(t) w} g_*$. As in [8, Proposition 1.1], for every nonzero $f \in C^\infty(S^2)$, $\int_{S^2} (|\nabla^{h(t)} f|^2 + K_{h(t)} f^2) \, dA_{h(t)} = \int_{S^2} (|\nabla^{g_*} f|^2 + (1 - \zeta(t)\Delta_{g_*} w) f^2) \, dA_{g_*}$ is a convex combination of its strictly positive values at $\zeta = 0$ and $\zeta = 1$, so $\lambda(t) := \lambda_1(-\Delta_{h(t)} + K_{h(t)}) > 0$ for all $t \in (-1/4, 5/4)$. By [8, Appendix A, Lemma A.1] (normalizing the one-dimensional, nowhere-vanishing first eigenspace to be strictly positive and have unit $L^2(h(t))$ norm, which patches the local smooth families uniquely), there is a smooth function $u : [0, 1] \times S^2 \to (0, \infty)$ with $(-\Delta_{h(t)} + K_{h(t)}) u(t, \cdot) = \lambda(t) u(t, \cdot)$, and $\lambda$ is smooth.

For $A > 0$, equip $S^2 \times [0, 1]$ with $g_D := h(t) + v(t, x)^2 dt^2$, where $v := A u$. By the warped-product scalar curvature formula from the proof of [8, Lemma 1.3] (verified directly from 3D Christoffel symbols in `verify.py`, Suite 3),
$$
R_{g_D} = 2 K_h - 2 v^{-1} \Delta_h v + v^{-2}\!\left(-\operatorname{tr}_h \ddot h - \frac{1}{4}(\operatorname{tr}_h \dot h)^2 + \frac{\partial_t v}{v} \operatorname{tr}_h \dot h + \frac{3}{4}|\dot h|_h^2\right)
= 2 \lambda(t) + A^{-2} \mathcal{R}(t, x),
$$
where $\mathcal{R}$ is smooth and independent of $A$ (since $\partial_t v / v = \partial_t u / u$). Choosing $A$ sufficiently large gives $R_{g_D} \ge \min_{[0,1]} \lambda > 0$ on $S^2 \times [0, 1]$. Since $\dot h \equiv 0$ on $[0, 1/4]$ and $[3/4, 1]$, both $\{t = 0\}$ (isometric to $(S', \gamma')$) and $\{t = 1\}$ (isometric to $(S^2, g_*)$) are totally geodesic ($H = 0$). Glue $\{t = 0\}$ to $S'$ and glue $\{t = 1\}$ to the closed unit round hemisphere $S^3_+(1)$ (which has $R = 6 > 0$, boundary isometric to $(S^2, g_*)$, and $H = 0$), using Fermi collars along each seam. Doing this for every component of $P_1$ yields a smooth compact connected orientable three-manifold $\widehat K \supset K$ with $\partial \widehat K = S_1$ and $b_1(\widehat K) = 0$ (capping $S^2$ boundary components with three-balls preserves $b_1$ by Mayer--Vietoris).

Let $\mathcal{S}$ be the finite disjoint union of all gluing seams ($P_1$ and the $\{t = 1\}$ spheres); $\mathcal{S}$ is strictly disjoint from $S_1$, and $H_- = H_+ = 0$ along every seam. Let $c_0 > 0$ be the minimum of the scalar curvature on $\widehat K \setminus \mathcal{S}$. For small $\sigma > 0$, apply Lemma 4.1 at scale $\sigma$ along each seam to obtain a smooth metric $\hat g_\sigma$ on $\widehat K$, uniformly equivalent and uniformly Lipschitz in $\sigma$, equal to the unmollified metric outside the $\sigma/2$-collar $U_{\sigma/2}$ of $\mathcal{S}$ (with $U_\sigma \cap K \subset N_\sigma(P_1)$), and satisfying $R_{\hat g_\sigma} \ge -C_m$ on $U_{\sigma/2}$ for a constant $C_m \ge 0$ independent of $\sigma$. Choose $\psi_\sigma \in C_c^\infty(U_\sigma)$ with $0 \le \psi_\sigma \le 2 C_m + c_0$ and $\psi_\sigma \equiv 2 C_m + c_0$ on $U_{\sigma/2}$.

By Lax--Milgram on $H^1(\widehat K)$ and elliptic regularity, there is a unique $w_\sigma \in C^\infty(\widehat K)$ solving
$$
-\Delta_{\hat g_\sigma} w_\sigma + \frac{c_0}{16} w_\sigma = \frac{1}{8} \psi_\sigma \text{ in } \widehat K, \qquad \partial_\upsilon w_\sigma = 0 \text{ on } S_1.
$$
Testing with $w_\sigma$ yields $\|w_\sigma\|_{H^1(\widehat K)} \le C \|\psi_\sigma\|_{L^2(\widehat K)} \le C \sigma^{1/2} \to 0$. Since $\hat g_\sigma$ is uniformly Lipschitz (and fixed near $S_1$, where $\psi_\sigma \equiv 0$), interior and boundary Neumann $W^{2,2}$ estimates together with the 3D Sobolev embedding $W^{2,2} \hookrightarrow C^{0,1/2}$ give $\|w_\sigma\|_{L^\infty(\widehat K)} \le C (\|w_\sigma\|_{L^2} + \|\psi_\sigma\|_{L^2}) \to 0$ as $\sigma \to 0^+$. On any compact subset $Q \subset K \setminus P_1$, for small $\sigma$ we have $\hat g_\sigma = g_K$ and $\psi_\sigma = 0$ on a neighborhood of $Q$, so interior (and, near $S_1$, boundary Neumann) Schauder estimates give $w_\sigma \to 0$ in $C^\infty(Q)$.

For $\sigma$ small enough that $\|w_\sigma\|_{L^\infty(\widehat K)} \le 1/10$ (in particular $\le 1/4$), set $v_\sigma := 1 + w_\sigma$ and $\tilde g_\sigma := v_\sigma^4 \hat g_\sigma$. Then $H_{S_1}(\tilde g_\sigma) = v_\sigma^{-2}(0 + 4 v_\sigma^{-1} \partial_\upsilon w_\sigma) \equiv 0$, $|S_1|_{\tilde g_\sigma} \le (11/10)^4 |S_1|_{g_K}$, and
$$
v_\sigma^5 R_{\tilde g_\sigma} = -8 \Delta_{\hat g_\sigma} w_\sigma + R_{\hat g_\sigma}(1 + w_\sigma) = \psi_\sigma - \frac{c_0}{2} w_\sigma + R_{\hat g_\sigma}(1 + w_\sigma).
$$
Outside $U_{\sigma/2}$, this is at least $\frac{3}{4} c_0 - \frac{1}{8} c_0 = \frac{5}{8} c_0 > 0$; on $U_{\sigma/2}$, it is at least $(2 C_m + c_0) - \frac{1}{8} c_0 - \frac{5}{4} C_m = \frac{3}{4} C_m + \frac{7}{8} c_0 > 0$. This proves (1)--(3). $\square$

### 4.4. The three cases and completion of the proof of Theorem 1

*Proof of Theorem 1.* Fix $\eta \in (0, 2)$, let $\epsilon = \epsilon(\eta) \in (0, \epsilon_0(\eta)]$ be as in Lemma 4.4, and set $c(\eta) := \epsilon / (16\sqrt{\pi}) > 0$. Suppose for contradiction that some $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$ satisfies $m_{\mathrm{ADM}}(E, g_E) < c(\eta)$. Apply Lemmas 4.2 and 4.4 to obtain $g_k$, $\Omega_k$, and $S_k = \partial \Omega_k$ for all large $k$. Let $U_c := F \cup (\Sigma \times [0, t_c])$, and define
$$
t_k := \begin{cases} \min\{t(q) : q \in S_k \cap U_c\}, & \text{if } S_k \cap U_c \neq \emptyset, \\ t_c, & \text{if } S_k \cap U_c = \emptyset. \end{cases}
$$
By Lemma 4.4(1), $t_k \in (-t_0/8, t_c]$ for all large $k$. Set $t_* := \liminf_{k \to \infty} t_k \in [-t_0/8, t_c]$, and pass to a subsequence with $t_k \to t_*$.

First record a uniform volume-density bound for $\Omega_k$ (and any $L^1$ limit $\Omega_\infty$) inside $D := \operatorname{int}(B^{\mathrm{AF}}_{R_E}) \setminus F_1$. In any fixed coordinate chart of $D$ where the metrics $g_k$ are uniformly bi-Lipschitz to $\delta_{\mathrm{Eucl}}$, for any $x \in S_k$ and small Euclidean ball $B_r(x) \Subset D$, set $V(r) := |\Omega_k \cap B_r(x)|$. Comparing $\Omega_k$ with $\Omega_k \setminus B_r(x)$ for a.e. $r$ gives $P_{\mathrm{Eucl}}(\Omega_k; B_r(x)) \le C \mathcal{H}^2(\Omega_k \cap \partial B_r(x)) = C V'(r)$, so $P_{\mathrm{Eucl}}(\Omega_k \cap B_r(x)) \le (C + 1) V'(r)$. By the 3D Euclidean isoperimetric inequality, $V(r)^{2/3} \le C' V'(r)$, so $(V(r)^{1/3})' \ge c_v > 0$ and $V(r) \ge c_v^3 r^3$. Comparing with $\Omega_k \cup B_r(x)$ similarly yields $|B_r(x) \setminus \Omega_k| \ge c_v^3 r^3$.

Also record the standard $L^1$-limit property: since $P_{g_k}(\Omega_k; M) \le \epsilon^2/4$, passing to a further subsequence gives $\mathbf{1}_{\Omega_k} \to \mathbf{1}_{\Omega_\infty}$ in $L^1(D)$ for a Caccioppoli set $\Omega_\infty$ with $F \setminus \{t > -t_0/8\} \subset \Omega_\infty \subset B^{\mathrm{AF}}_{R_E - 1}$. Because $g_k \to g$ uniformly in $C^0(\overline{D})$, $\Omega_\infty$ minimizes $P_g$ in $D$: for any Caccioppoli set $Y$ agreeing with $\Omega_\infty$ outside a compact subset $K \subset D$, choosing an open set $U$ with $K \Subset U \Subset D$ and smooth boundary (via coarea/slicing on a distance function) such that $\int_{\partial U} |\mathbf{1}_{\Omega_k} - \mathbf{1}_{\Omega_\infty}| \, d\mathcal{H}^2 \to 0$ along a subsequence and $\mathcal{H}^2(\partial^* \Omega_\infty \cap \partial U) = \mathcal{H}^2(\partial^* \Omega_k \cap \partial U) = 0$, comparing $\Omega_k$ with $(Y \cap U) \cup (\Omega_k \setminus U)$ and using lower semicontinuity of $P_g$ yields
$$
P_g(\Omega_\infty; U) \le \liminf_{k \to \infty} P_{g_k}(\Omega_k; U) \le \limsup_{k \to \infty} P_{g_k}(\Omega_k; U) \le P_g(Y; U).
\tag{4.2}
$$
Taking $Y = \Omega_\infty$ also shows that the perimeter measures $\|D_{g_k} \mathbf{1}_{\Omega_k}\|$ converge weakly to $\|D_g \mathbf{1}_{\Omega_\infty}\|$. Choosing the canonical representative of $\Omega_\infty$ (points of density $1$) with $S_\infty := \partial \Omega_\infty = \operatorname{spt} \|D_g \mathbf{1}_{\Omega_\infty}\|$, the uniform two-sided volume-density bounds hold for $\Omega_\infty$ as well and imply that $S_k \to S_\infty$ in Hausdorff distance and that every compact subset of $D \setminus \overline{\Omega_\infty}$ is disjoint from $\Omega_k$ for all sufficiently large $k$.

We now rule out each of the three cases $t_* > 0$, $t_* < 0$, and $t_* = 0$.

*Case 1: $t_* > 0$.* For all large $k$, $S_k$ lies in the compact subset $B^{\mathrm{AF}}_{R_E - 1} \setminus \bigl(F \cup (\Sigma \times [0, t_*/2))\bigr) \subset \operatorname{int}(E)$, and $F \cup (\Sigma \times [0, t_*/2)) \subset \operatorname{int}(\Omega_k)$. On the open neighborhood $W := \operatorname{int}(B^{\mathrm{AF}}_{R_E}) \setminus \bigl(F \cup (\Sigma \times [0, t_*/4])\bigr) \subset \operatorname{int}(E)$, $g_k \to g_E$ in $C^\infty$. By (4.2), $\Omega_\infty$ minimizes $P_{g_E}$ in $W$, so by De Giorgi--Fleming--Almgren interior regularity in dimension $3$, $S_\infty = \partial \Omega_\infty$ is a nonempty, smooth, closed, embedded $g_E$-minimal surface in $W \subset \operatorname{int}(E)$. Since $F \subset \operatorname{int}(\Omega_\infty)$ and $S_{R_E} \cap \overline{\Omega_\infty} = \emptyset$, $S_\infty$ separates $\partial E$ from the AF end. Moreover, at every $q \in S_\infty$ the density of $\|D_{g_E} \mathbf{1}_{\Omega_\infty}\|$ is $1$, and $\|D_{g_k} \mathbf{1}_{\Omega_k}\| \to \|D_{g_E} \mathbf{1}_{\Omega_\infty}\|$ weakly while $S_k \to S_\infty$ in Hausdorff distance. By Allard's interior regularity theorem (applied in the fixed metric $(W, g_E)$, where for large $k$ we have $g_k = u_k^4 g_E$ so $|H_{S_k, g_E}| = 4 |\partial_\nu \log u_k| \to 0$ uniformly, together with a finite cover of $S_\infty$), for sufficiently large $k$ the surface $S_k$ is a single-sheeted $C^{1,\alpha}$ normal graph over $S_\infty$, hence diffeomorphic to $S_\infty$. Since every component of $S_k$ is a two-sphere by Lemma 4.4(3), $S_\infty$ is a finite disjoint union of smooth embedded minimal two-spheres in $\operatorname{int}(E)$ separating $\partial E$ from the AF end, contradicting $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$.

*Case 2: $t_* < 0$.* Fix a single sufficiently large $k$ such that $t_k \in (-t_0/8, t_*/2)$, $\delta_k < |t_*|/4$, and $\|g_k - g_F\|_{C^7(F \setminus \{t > t_*/4\}, g_F)} \le \tau_0(\eta)/2$, with $u_k \ge 9/10$ on $F \setminus \{t > t_*/4\}$. Pick $p_* = (x_*, t_k) \in S_k$ attaining $t_k$, lying on a component $S_k^{(1)}$ of $S_k$. Since $S_k$ is smooth and embedded and $t|_{S_k} \ge t_k$ with $t(p_*) = t_k$, $T_{p_*} S_k = T_{p_*} \{t = t_k\}$. Hence there exist $r_s \in (0, \min(t_0/16, |t_*|/4, 1/4))$ and $A \ge 1$ such that, in the closed cylinder $Q_s := \overline{B_{r_s}^{S^2}(x_*)} \times [t_k - r_s, t_k + r_s] \subset F \setminus \{t > t_*/4\}$, $S_k \cap Q_s = S_k^{(1)} \cap Q_s$ is a smooth graph $t = h_k(x)$ with $0 \le h_k(x) - t_k \le A d_{S^2}(x, x_*)^2 < r_s/2$, and $\{(x, t) \in Q_s : t < h_k(x)\} \subset \operatorname{int}(\Omega_k)$. Since $f(t) \ge f_0$ on $[-t_0, 0]$, choose $\rho_1 \in (0, \min(\rho_{\max}, r_s/4, t_0/8))$ so small that
$$
\frac{f_0^2}{4} \int_{B_{r_s}^{S^2}(x_*)} \frac{d\omega(x)}{3\rho_1 + A d_{S^2}(x, x_*)^2} \ge \frac{2}{H_*}
$$
(possible since the integral diverges like $\frac{\pi}{A}\log(1/\rho_1)$ as $\rho_1 \to 0^+$). Set $t_{\mathrm{top}} := t_k - \rho_1/2 \in [-t_0/4, 0)$, so $F_{\mathrm{top}} \subset \operatorname{int}(\Omega_k)$.

Apply Lemma 4.5 to get $\pi : \widetilde M \to M$ (if $b_1(E) = 0$, simply take $\widetilde M = M$, $K_n = \Omega_k$, $P_1 = \emptyset$). Since $F_{\mathrm{top}}$ and $Q_s$ are simply connected with connected nonempty overlap $B_{r_s}^{S^2}(x_*) \times [t_k - r_s, t_{\mathrm{top}}]$, lift $F_{\mathrm{top}}$ to $\widetilde F_{\mathrm{top}} \subset \widetilde \Omega_k$ and $Q_s$ to $\widetilde Q_s \subset \widetilde M$ compatibly (so $\pi|_{\widetilde Q_s}$ is an isometry). The connected disk $\widetilde Q_s \cap \pi^{-1}(S_k)$ lies in a single lift $\widetilde S_1$ of $S_k^{(1)}$. Choose $n$ so that $\widetilde F_{\mathrm{top}} \cup \widetilde S_1 \cup (\widetilde Q_s \cap \widetilde \Omega_k) \subset \operatorname{int}_{\widetilde \Omega_k}(K_n)$, and apply Lemma 4.6 to $(K_n, \pi^* g_k)$ with $S_1 = \widetilde S_1$ and $P_1 = \partial K_n \setminus \widetilde S_1$. Note that $\widetilde F_{\mathrm{top}}$ and $\widetilde Q_s \cap \widetilde \Omega_k$ are at strictly positive distance from $P_1$. Choose $\sigma > 0$ small enough that $\widetilde Q_s \cap \widetilde \Omega_k$ is disjoint from $N_\sigma(P_1)$ and $\|\tilde g_\sigma - g_F\|_{C^7(\widetilde F_{\mathrm{top}}, g_F)} \le \tau_0(\eta)$. Then $|\widetilde S_1|_{\tilde g_\sigma} \le (11/10)^4 (\epsilon^2/4) < \epsilon^2$, $H_{\widetilde S_1}(\tilde g_\sigma) = 0$, $R_{\tilde g_\sigma} > 0$, and $b_1(\widehat K_n) = 0$. On $\widetilde Q_s \cap \widetilde \Omega_k$, $\tilde g_\sigma = v_\sigma^4 u_k^4 (dt^2 + f(t)^2 d\omega^2)$ with $v_\sigma u_k \ge (9/10)^2$, so $|\nabla_{\tilde g_\sigma} u_{\rho_1}|^2 dV_{\tilde g_\sigma} \ge (v_\sigma u_k)^2 f_0^2 (\partial_t u_{\rho_1})^2 \, d\omega \, dt \ge \frac{f_0^2}{4} (\partial_t u_{\rho_1})^2 \, d\omega \, dt$. For each $x \in B_{r_s}^{S^2}(x_*)$, let $t_-(x) := \max\{t \in [t_k - 2\rho_1, t_{\mathrm{top}}] : (x, t) \in \Sigma_{-\rho_1}\} \in [t_{\mathrm{top}} - \frac{6}{5}\rho_1, t_{\mathrm{top}} - \frac{4}{5}\rho_1]$ (upper semicontinuous, hence Borel). Then $h_k(x) - t_-(x) \le \frac{17}{10}\rho_1 + A d_{S^2}(x, x_*)^2 < 3\rho_1 + A d_{S^2}(x, x_*)^2$, $u_{\rho_1}(x, t_-(x)) = 0$, and $u_{\rho_1}(x, h_k(x)) = 1$. By Fubini and Cauchy--Schwarz,
$$
C(\rho_1) \ge \frac{f_0^2}{4} \int_{B_{r_s}^{S^2}(x_*)} \int_{t_-(x)}^{h_k(x)} (\partial_t u_{\rho_1})^2 \, dt \, d\omega(x)
\ge \frac{f_0^2}{4} \int_{B_{r_s}^{S^2}(x_*)} \frac{d\omega(x)}{3\rho_1 + A d_{S^2}(x, x_*)^2} \ge \frac{2}{H_*} > \frac{1}{H_*},
$$
contradicting Theorem 2.1.

*Case 3: $t_* = 0$.* Since $t_k \to 0$ and $S_k \to S_\infty$ in Hausdorff distance, we have $S_\infty \subset E$ (i.e., $S_\infty \cap \operatorname{int}(F) = \emptyset$), $\operatorname{int}(F) \subset \Omega_\infty$, and there exists a point $p = (x_0, 0) \in S_\infty \cap \Sigma$.

*Substep 3a (Smoothness and quadratic tangency of $S_\infty$ near $p$).* On the collar $\Sigma \times [-t_c, t_c]$, let $g_0 = dt^2 + h_0(x, t)$ be a smooth extension of $g_E|_{\Sigma \times [0, t_c]}$ across $t = 0$ to $[-t_c, t_c]$ (shrinking $t_c > 0$ if needed so that $h_0$ remains positive definite; then $g_0 = g_E = g$ on $\{t \ge 0\}$ and $|g - g_0| \le C |t|$ on $\{t < 0\}$). Let $V_\infty$ be the multiplicity-one integral $2$-varifold in $(\Sigma \times (-t_c, t_c), g_0)$ associated to the reduced boundary $\partial^* \Omega_\infty$, so $\operatorname{spt} \|V_\infty\| = S_\infty \cap (\Sigma \times (-t_c, t_c)) \subset \{t \ge 0\}$. For any $X \in C_c^1(\Sigma \times (-t_c, t_c))$ with flow $\Phi_\tau$ and small $\tau > 0$, every $y \in S_\infty$ satisfies $t(\Phi_\tau(y)) \ge -\tau |X(y)|_{g_0} - C_X \tau^2$, so $g(\Phi_\tau(y)) \le (1 + C \tau |X(y)|_{g_0} + C'_X \tau^2) g_0(\Phi_\tau(y))$ (with $C$ independent of $X$). Because $g = g_0$ on $S_\infty$ and $\Omega_\infty$ minimizes $P_g$,
$$
P_{g_0}(\Omega_\infty; U) = P_g(\Omega_\infty; U) \le P_g(\Phi_\tau(\Omega_\infty); U)
\le P_{g_0}(\Phi_\tau(\Omega_\infty); U) + C' \tau \int_{\partial^* \Omega_\infty} |X|_{g_0} \, d\mathcal{H}^2_{g_0} + O_X(\tau^2)
$$
(where $U = \Sigma \times (-t_c, t_c)$). Dividing by $\tau \to 0^+$ and replacing $X$ by $-X$ gives $|\delta_{g_0} V_\infty(X)| \le C' \int |X|_{g_0} \, d\|V_\infty\|$, so $V_\infty$ has $L^\infty$-bounded generalized mean curvature in $(U, g_0)$.

Next, work in $d\omega^2$-normal coordinates $x = (x_1, x_2)$ centered at $x_0$ together with $t$ (so $p = (0, 0, 0)$ and $g(0) = g_0(0) = \delta_{\mathrm{Eucl}}$). For any sequence $r_j \to 0^+$, the blow-ups $\Omega^{(j)} := r_j^{-1} \Omega_\infty$ minimize perimeter with respect to $g^{(j)}(y) := g(r_j y) \to \delta_{\mathrm{Eucl}}$ locally uniformly. By the same BV compactness, slicing comparison (4.2), and uniform volume-density bounds, a subsequence converges in $L^1_{\mathrm{loc}}(\mathbb{R}^3)$ to a Euclidean perimeter-minimizing Caccioppoli set $\bar \Omega \subset \mathbb{R}^3$ containing $\{t < 0\}$ with $0 \in \partial \bar \Omega$, and $\|D_{g_0^{(j)}} \mathbf{1}_{\Omega^{(j)}}\| \to \|D \mathbf{1}_{\bar \Omega}\|$ weakly. By the classical De Giorgi--Fleming theorem, every nontrivial perimeter-minimizing boundary in $\mathbb{R}^3$ is a single flat plane (so $\bar \Omega$ is a half-space); since $\{t < 0\} \subset \bar \Omega$ and $0 \in \partial \bar \Omega$, necessarily $\bar \Omega = \{t < 0\}$. Because $\mathcal{H}^2(\{t = 0\} \cap \partial B_1(0)) = 0$ and the limit is unique, $\lim_{r \to 0^+} (\pi r^2)^{-1} \|V_\infty\|(B_r^{g_0}(p)) = 1$. Isometrically embedding a small neighborhood of $p$ in $(U, g_0)$ into Euclidean space (by Nash's embedding theorem, keeping the generalized mean curvature of $V_\infty$ bounded in $L^\infty$) and applying Allard's interior regularity theorem yields that $S_\infty$ is a $C^{1,\alpha}$ embedded surface near $p$ (for some $\alpha \in (0, 1)$).

Since $S_\infty \subset \{t \ge 0\}$ passes through $p = (0, 0)$, we have $T_p S_\infty = T_p \Sigma$. Thus there exists $r_* \in (0, \min(t_c/4, 1/8))$ such that on $Q_{2r_*} := B_{2r_*}(0) \times [-2r_*, 2r_*]$, $S_\infty \cap Q_{2r_*}$ is a $C^{1,\alpha}$ graph $t = h_\infty(x) \ge 0$ with $h_\infty(0) = 0$, $\nabla h_\infty(0) = 0$, $h_\infty < r_*/2$, $|\nabla h_\infty| \le 1/2$, and $\Omega_\infty \cap Q_{2r_*} = \{t < h_\infty(x)\}$. Write the $g$-area integrand of a graph $t = w(x)$ as $L(x, t, q) := \sqrt{\det h(x, t)} \sqrt{1 + h^{ab}(x, t) q_a q_b}$, with smooth branches $L_F$ ($t \le 0$) and $L_E$ ($t \ge 0$). Note that $L$ is locally Lipschitz in $(t, q)$, $L_{F, q}(x, 0, 0) = L_{E, q}(x, 0, 0) = 0$, and $L_{F, t}(x, 0, 0) - L_{E, t}(x, 0, 0) = (\eta_+ - H_E(x)) \sqrt{\det h(x, 0)} \ge (\eta_+ - \eta) \sqrt{\det h(x, 0)} > 0$. For any $\varphi \in C_c^\infty(B_{2r_*}(0))$ with $\varphi \ge 0$ and small $\tau > 0$, minimality of $\Omega_\infty$ gives $\int L(x, h_\infty \pm \tau \varphi, \nabla h_\infty \pm \tau \nabla \varphi) \, dx \ge \int L(x, h_\infty, \nabla h_\infty) \, dx$. Setting $I(\varphi) := \int_{B_{2r_*}(0)} \bigl(L_{E, q}(x, h_\infty, \nabla h_\infty) \cdot \nabla \varphi + L_{E, t}(x, h_\infty, \nabla h_\infty) \varphi\bigr) \, dx$, the upward variation ($+\tau \varphi$, staying in $\{t \ge 0\}$) gives $I(\varphi) \ge 0$. For the downward variation ($-\tau \varphi$), since $\nabla h_\infty(x) = 0$ whenever $h_\infty(x) = 0$, dominated convergence as $\tau \to 0^+$ gives
$$
0 \le -I(\varphi) - \int_{\{h_\infty = 0\}} \bigl(\eta_+ - H_E(x)\bigr) \sqrt{\det h(x, 0)} \, \varphi(x) \, dx.
$$
Since $I(\varphi) \ge 0$ and $\eta_+ - H_E > 0$, we obtain $|\{h_\infty = 0\}| = 0$ and $I(\varphi) = 0$ for all nonnegative $\varphi \in C_c^\infty(B_{2r_*}(0))$, hence for all $\varphi \in C_c^\infty(B_{2r_*}(0))$ (writing $\varphi = (\varphi + C\chi_0) - C\chi_0$ with $\chi_0 \in C_c^\infty(B_{2r_*}(0))$, $\chi_0 \ge 0$, $\chi_0 \equiv 1$ on $\operatorname{spt} \varphi$). Thus $h_\infty \in C^{1,\alpha}(B_{2r_*}(0))$ is a weak solution of the smooth uniformly elliptic divergence-form minimal-surface equation $\operatorname{div}\bigl(L_{E, q}(x, h_\infty, \nabla h_\infty)\bigr) = L_{E, t}(x, h_\infty, \nabla h_\infty)$. By standard elliptic regularity (difference quotients and Schauder estimates), $h_\infty \in C^\infty(B_{2r_*}(0))$. Since $h_\infty(0) = 0$ and $\nabla h_\infty(0) = 0$, Taylor's theorem yields $A \ge 1$ such that $0 \le h_\infty(x) \le A |x|^2$ on $\overline{B_{r_*}(0)}$. Shrinking $r_*$ if needed (to less than $1/(2A)$, which keeps $h_\infty(x) \le A r_*^2 < r_*/2$ on $\overline{B_{r_*}(0)}$), we also ensure $\sqrt{\det h(x, t)} \ge \frac{3}{4}$ on $Q_{2r_*}$.

*Substep 3b (Pigeonhole over lifts and capacity lower bound).* Because $\{g_k\}$ is uniformly equivalent and uniformly Lipschitz on $Q_{2r_*}$ (Lemma 4.2(3)), there exists $s_0 = s_0(E, F, r_*) > 0$ (independent of $k$) such that for every $k$ and every $q \in Q_{r_*} := \overline{B_{r_*}(0)} \times [-r_*, r_*]$, after a constant linear change of coordinates $y = T_{k, q}(z - q)$ with $g_k(q) = \delta$, the ball $\{|y| < s_0\}$ lies inside $\operatorname{int}(Q_{2r_*})$ and Lemma 4.3 applies to it. Set $M_E := \max\bigl(1, \lfloor 2 \epsilon^2 / (\pi s_0^2) \rfloor\bigr)$ (independent of $k$; when $b_1(E) = 0$, one may take $M_E = 1$). Choose $\rho_1 \in (0, \min(\rho_{\max}, r_*/4))$ so small that
$$
\frac{1}{4} \int_{B_{r_*}(0)} \frac{dx}{3\rho_1 + A |x|^2} \ge \frac{2 M_E}{H_*},
$$
and set $t_{\mathrm{top}} := -\rho_1 / 2 \in [-t_0/4, 0)$. Now fix a single $k$ so large that:
- $t_k > -\rho_1 / 4 > t_{\mathrm{top}}$ (so $F_{\mathrm{top}} \subset \operatorname{int}(\Omega_k)$) and $\delta_k < \rho_1 / 8$;
- $\|g_k - g_F\|_{C^7(F_{\mathrm{top}}, g_F)} \le \tau_0(\eta)/2$;
- $u_k^2 \sqrt{\det \hat h_{\delta_k}(x, t)} \ge \frac{1}{2}$ on $Q_{r_*}$;
- the compact set $\{(x, h_\infty(x) + \rho_1/4) : x \in \overline{B_{r_*}(0)}\} \subset Q_{r_*} \setminus \overline{\Omega_\infty}$ (note $h_\infty + \rho_1/4 < 3r_*/4 < r_*$) is disjoint from $\Omega_k$.

Apply Lemma 4.5 to $(M, g_k, \Omega_k)$ to obtain $\pi : \widetilde M \to M$. Lift $F_{\mathrm{top}}$ to $\widetilde F_{\mathrm{top}} \subset \widetilde \Omega_k$ and lift the simply connected cylinder $Q_{2r_*}$ to $\widetilde Q_{2r_*} \subset \widetilde M$ agreeing with $\widetilde F_{\mathrm{top}}$ on their connected overlap $B_{2r_*}(0) \times [-2r_*, t_{\mathrm{top}}]$; then $\pi|_{\widetilde Q_{2r_*}}$ is an isometry. Write $\widetilde Q_{r_*} := (\pi|_{\widetilde Q_{2r_*}})^{-1}(Q_{r_*})$, and let $\widetilde S^{(1)}, \dots, \widetilde S^{(J)}$ be the distinct connected components of $\partial \widetilde \Omega_k = \pi^{-1}(S_k)$ meeting $\widetilde Q_{r_*}$. For each $j$, pick $\tilde q_j \in \widetilde S^{(j)} \cap \widetilde Q_{r_*}$ and let $U_j \subset \operatorname{int}(Q_{2r_*})$ be the ball $\{|T_{k, \pi(\tilde q_j)}(z - \pi(\tilde q_j))| < s_0\}$. Because the sets $\widetilde S^{(j)} \cap \widetilde Q_{2r_*}$ are pairwise disjoint and $\pi|_{\widetilde Q_{2r_*}}$ is injective, the surfaces $\Sigma_j := \pi\bigl(\widetilde S^{(j)} \cap (\pi|_{\widetilde Q_{2r_*}})^{-1}(U_j)\bigr) \subset S_k$ are pairwise disjoint smooth $g_k$-minimal surfaces properly embedded in $U_j$ passing through $\pi(\tilde q_j)$. By Lemma 4.3, $|\Sigma_j|_{g_k} \ge \frac{\pi}{8} s_0^2$, so $J \cdot \frac{\pi}{8} s_0^2 \le |S_k|_{g_k} \le \frac{\epsilon^2}{4}$, giving $J \le M_E$.

For each $x \in B_{r_*}(0)$, let $\tilde \gamma_x(t) \in \widetilde Q_{r_*}$ be the lift of $(x, t)$ for $t \in [-2\rho_1, r_*]$. Since $\tilde \gamma_x(t_{\mathrm{top}}) \in \widetilde F_{\mathrm{top}} \subset \operatorname{int}(\widetilde \Omega_k)$ and $(x, h_\infty(x) + \rho_1/4) \notin \Omega_k$, the first hitting time $t_+(x) := \inf\{t \in [t_{\mathrm{top}}, r_*] : \tilde \gamma_x(t) \in \partial \widetilde \Omega_k\}$ satisfies $t_+(x) \le h_\infty(x) + \rho_1/4 \le A |x|^2 + \rho_1/4$. For each $j \in \{1, \dots, J\}$, $t_j(x) := \inf\{t \in [t_{\mathrm{top}}, r_*] : \tilde \gamma_x(t) \in \widetilde S^{(j)}\}$ (with $\inf \emptyset = +\infty$) is lower semicontinuous, hence Borel, so the pairwise disjoint sets $E_j := \{x \in B_{r_*}(0) : t_j(x) = t_+(x)\}$ are Borel and partition $B_{r_*}(0)$. By the pigeonhole principle, after relabeling,
$$
\frac{1}{4} \int_{E_1} \frac{dx}{3\rho_1 + A |x|^2} \ge \frac{2}{H_*}.
$$
Choose $n$ so that the compact set $\widetilde F_{\mathrm{top}} \cup \widetilde S^{(1)} \cup (\widetilde Q_{r_*} \cap \widetilde \Omega_k)$ lies in $\operatorname{int}_{\widetilde \Omega_k}(K_n)$, and set $P_1 := \partial K_n \setminus \widetilde S^{(1)}$. For every $x \in E_1$, the compact segment $\tilde \gamma_x([-2\rho_1, t_+(x)])$ lies in $K_n \setminus P_1$ (it avoids all cut-sphere lifts in $P_1$ since it lies in $\operatorname{int}_{\widetilde \Omega_k}(K_n)$, and avoids all $\widetilde S^{(j)}$ for $j \neq 1$ by definition of $t_+(x)$). For $\sigma > 0$, the Borel sets $E_{1, \sigma} := \{x \in E_1 : t_{P_1, \sigma}(x) > t_+(x)\}$, where $t_{P_1, \sigma}(x) := \inf\{t \in [-2\rho_1, r_*] : \tilde \gamma_x(t) \in K_n \text{ and } \operatorname{dist}_{\pi^* g_k}(\tilde \gamma_x(t), P_1) \le \sigma\}$ (lower semicontinuous), increase to $E_1$ as $\sigma \downarrow 0$. By monotone convergence and Lemma 4.6, choose $\sigma > 0$ small enough that $\frac{1}{4} \int_{E_{1, \sigma}} (3\rho_1 + A|x|^2)^{-1} \, dx \ge \frac{3}{2 H_*}$ and $\|\tilde g_\sigma - g_F\|_{C^7(\widetilde F_{\mathrm{top}}, g_F)} \le \tau_0(\eta)$.

On $(\widehat K_n, \tilde g_\sigma)$, we have $R_{\tilde g_\sigma} > 0$, $b_1(\widehat K_n) = 0$, $\partial \widehat K_n = \widetilde S^{(1)}$ with $H_{\widetilde S^{(1)}}(\tilde g_\sigma) = 0$ and $|\widetilde S^{(1)}|_{\tilde g_\sigma} \le (11/10)^4 (\epsilon^2/4) < \epsilon^2$. For each $x \in E_{1, \sigma}$, let $t_-(x) := \max\{t \in [-2\rho_1, t_{\mathrm{top}}] : \tilde \gamma_x(t) \in \Sigma_{-\rho_1}\} \in [-\frac{17}{10}\rho_1, -\frac{13}{10}\rho_1]$. Then $t_+(x) - t_-(x) \le (\frac{17}{10} + \frac{1}{4})\rho_1 + A|x|^2 < 3\rho_1 + A|x|^2$, and along $\tilde \gamma_x([t_-(x), t_+(x)])$ we have $\tilde g_\sigma = v_\sigma^4 u_k^4 (dt^2 + \hat h_{\delta_k}(x, t))$ with $v_\sigma^2 u_k^2 \sqrt{\det \hat h_{\delta_k}} \ge (9/10)^2 \cdot \frac{1}{2} = \frac{81}{200} > \frac{1}{4}$. By Fubini and Cauchy--Schwarz,
$$
C(\rho_1) \ge \frac{1}{4} \int_{E_{1, \sigma}} \int_{t_-(x)}^{t_+(x)} (\partial_t u_{\rho_1})^2 \, dt \, dx
\ge \frac{1}{4} \int_{E_{1, \sigma}} \frac{dx}{3\rho_1 + A|x|^2} \ge \frac{3}{2 H_*} > \frac{1}{H_*},
$$
again contradicting Theorem 2.1.

This proves (1.3). The $b_1(E) = 0$ specialization follows from Lemma 2.3(a) (and directly from Lemma 4.4(4) without Lemmas 4.5--4.6). Finally, for $r_1 > 0$ and $H_1 \in (0, 2/r_1)$, rescaling $\tilde g_E := r_1^{-2} g_E$ (and AF coordinates $\tilde x := r_1^{-1} x$) gives boundary metric $d\omega^2$, mean curvature $r_1 H_E \le r_1 H_1 \in (0, 2)$, scalar curvature $r_1^2 R_{g_E} \ge 0$ (integrable), unchanged minimal surfaces, and $m_{\mathrm{ADM}}(E, \tilde g_E) = r_1^{-1} m_{\mathrm{ADM}}(E, g_E)$, so $m_{\mathrm{ADM}}(E, g_E) \ge r_1 c(r_1 H_1)$. $\square$

---

## 5. Counterexamples to domain monotonicity (Theorems 2 and 3)

In this section we prove Theorems 2 and 3 (and thereby Corollary 1). Throughout, let $c(1) > 0$ be given by Theorem 1, and fix $\varepsilon := \min\bigl(\frac{4}{3} c(1), \frac{1}{2}\bigr) \in (0, 1/2]$. The small-neck profile in Section 5.2, the two-annulus tube-restoration metric in Section 5.3, and the protruding mean-convex sphere in Section 5.4 adapt the construction of [10] (PC-11052, issue `#2882`, commit `0c61c1243798d3aaa396349573ea01ea52c70c9e`) to our capped-off ambient manifold $(M_A, g_A)$ and inner domain $\Omega_1$; every step is proved independently below and all algebraic/curvature identities are checked in `verify.py` (Suites 6 and 7).

### 5.1. Capped-off mass-one Schwarzschild $(M_A, g_A)$ and the inner domain $\Omega_1$

Using the smooth step $\chi$ of (2.1), define the radial density and mass profile
$$
\rho_0(t) := c_A \bigl(1 - \chi(2t - 4)\bigr), \qquad
m(r) := \int_0^r \rho_0(t) t^2 \, dt, \qquad
c_A := \left(\int_0^{5/2} \bigl(1 - \chi(2t - 4)\bigr) t^2 \, dt\right)^{-1}.
\tag{5.1}
$$
Then $\rho_0 \in C^\infty([0, \infty))$ is nonnegative, equals $c_A$ on $[0, 2]$, and vanishes on $[5/2, \infty)$, so $m(r) = 1$ for all $r \ge 5/2$. Because $\int_0^2 t^2 \, dt = 8/3$ and $\int_2^{5/2} (1 - \chi(2t - 4)) t^2 \, dt \ge 4 \cdot \frac{1}{2} \int_0^1 (1 - \chi(v)) \, dv = 1$, while $\int_0^{5/2} t^2 \, dt = 125/24$, we have $\frac{24}{125} \le c_A \le \frac{3}{11}$. Hence:
- for $r \in (0, 11/5]$, $m(r) \le c_A r^3 / 3 \le r^3 / 11$, so $2m(r)/r \le \frac{2}{11} r^2 \le \frac{22}{25} < 1$;
- for $r \in [11/5, \infty)$, $m(r) \le 1$, so $2m(r)/r \le \frac{2}{11/5} = \frac{10}{11} < 1$.

Thus $1 - 2m(r)/r \ge 1/11 > 0$ on all of $(0, \infty)$. On $M_A := \mathbb{R}^3$ (with spherical coordinates $(r, \omega)$ on $\mathbb{R}^3 \setminus \{0\}$), define
$$
g_A := \frac{dr^2}{1 - 2m(r)/r} + r^2 d\omega^2.
\tag{5.2}
$$
On $(0, 2]$, $2m(r)/r = r^2 / R_A^2$ where $R_A := \sqrt{3/(2 c_A)} \ge \sqrt{11/2} > 2$. Substituting $r = R_A \sin(\sigma / R_A)$ for $\sigma \in [0, R_A \arcsin(2/R_A)]$ gives $g_A = d\sigma^2 + R_A^2 \sin^2(\sigma/R_A) \, d\omega^2$, which is isometric to a geodesic ball in the round three-sphere of radius $R_A$ (equivalently, in Cartesian coordinates $x \in \mathbb{R}^3$, $g_A = dx^2 + \frac{(x \cdot dx)^2}{R_A^2 - |x|^2}$ on $|x| < 2$), so $g_A$ extends smoothly across the origin. For $r > 0$, a direct Christoffel-symbol computation (also immediate from (2.4), since $m(r) = \frac{1}{2} r (1 - (dr/ds)^2)$ gives $m'(r) = \frac{1}{2} r^2 Q$) yields $R_{g_A} = 4 m'(r) / r^2 = 4 \rho_0(r) \ge 0$ (using (5.1)), supported in $\{r \le 5/2\}$. On $\{r \ge 5/2\}$, $g_A$ is the exact mass-one spatial Schwarzschild metric $(1 - 2/r)^{-1} dr^2 + r^2 d\omega^2$.

Record the general ADM mass of the Schwarzschild metric $g_{\mathrm{Sch}, \mu} = (1 - 2\mu/r)^{-1} dr^2 + r^2 d\omega^2$ ($\mu > 0$) for $r > 2\mu$: in Cartesian coordinates $x \in \mathbb{R}^3$ ($r = |x|$, $n_i = x_i / r$), $g_{ij} = \delta_{ij} + B(r) n_i n_j$ with $B(r) := (1 - 2\mu/r)^{-1} - 1 = 2\mu / (r - 2\mu)$, which satisfies (1.1) with $p = 1$ and $R \equiv 0$. A direct differentiation (verified in `verify.py`, Suite 2) gives $\sum_{i,j} (\partial_j g_{ij} - \partial_i g_{jj}) n_i = 2 B(r) / r$, so (1.2) yields $m_{\mathrm{ADM}}(g_{\mathrm{Sch}, \mu}) = \lim_{r \to \infty} \frac{1}{16\pi} \cdot 4\pi r^2 \cdot \frac{2 B(r)}{r} = \lim_{r \to \infty} \frac{r B(r)}{2} = \mu$.

Also record a standard maximum-principle lemma used repeatedly below.

**Lemma 5.1 (Mean-convex foliation barrier).**
*Let $(N, \tilde g)$ be a smooth Riemannian three-manifold and let $s : U \to \mathbb{R}$ be a smooth function on an open subset $U \subset N$ satisfying $|\nabla_{\tilde g} s|_{\tilde g} \equiv 1$ and $\operatorname{div}_{\tilde g}(\nabla_{\tilde g} s) > 0$ (i.e., every level set of $s$ has strictly positive mean curvature with respect to $\nabla_{\tilde g} s$). If $\iota : \Sigma \to N$ is a smooth minimal immersion of a (possibly disconnected) closed surface without boundary and $s \circ \iota$ attains a local maximum at a point $q \in \iota^{-1}(U)$, then a contradiction arises.*

*Proof.* At $q$, $d(s \circ \iota)_q = 0$, so $d\iota_q(T_q \Sigma)$ is orthogonal to $\nabla_{\tilde g} s(\iota(q))$. Choosing an orthonormal basis $\{e_1, e_2\}$ of $d\iota_q(T_q \Sigma)$, the Laplacian of $s \circ \iota$ in the pullback metric satisfies $\Delta_\Sigma (s \circ \iota)(q) = \sum_{a=1}^2 \operatorname{Hess}_{\tilde g} s(e_a, e_a) + \langle \nabla_{\tilde g} s, \vec H_\iota(q) \rangle_{\tilde g}$. Minimality gives $\vec H_\iota(q) = 0$, and since $|\nabla_{\tilde g} s| \equiv 1$ implies $\nabla_{\nabla s} \nabla s = 0$, we have $\sum_{a=1}^2 \operatorname{Hess}_{\tilde g} s(e_a, e_a) = \operatorname{div}_{\tilde g}(\nabla_{\tilde g} s)(\iota(q)) > 0$, contradicting $\Delta_\Sigma (s \circ \iota)(q) \le 0$ at a local maximum. $\square$

Let $s$ denote proper $g_A$-radial distance normalized so that $s = 0$ at $r = 3$, i.e., $s(r) := \int_3^r (1 - 2m(\tau)/\tau)^{-1/2} \, d\tau$ (with $s_{\mathrm{orig}} := s(0) < 0$). On $M_A \setminus \{0\}$, (5.2) reads $g_A = ds^2 + f_A(s)^2 d\omega^2$ with $f_A(s) = r > 0$, $f_A'(s) = \sqrt{1 - 2m(r)/r} > 0$, $|\nabla_{g_A} s| \equiv 1$, and $\operatorname{div}_{g_A}(\nabla_{g_A} s) = 2 f_A'/f_A > 0$. Consequently:
- $(M_A, g_A)$ contains no closed immersed minimal surface at all (for any such $\iota : \Sigma \to M_A$, $\iota(\Sigma)$ cannot be $\{0\}$, so the global maximum of $s \circ \iota$ lies in $M_A \setminus \{0\}$, contradicting Lemma 5.1).
- Define the inner compact three-ball $\Omega_1 := \{r \le 8/3\} \subset M_A$. For any bounded Caccioppoli set $\Omega \subset M_A$ strictly containing $\Omega_1$ (i.e., $|\Omega \setminus \Omega_1| > 0$), applying the Gauss--Green theorem to $X = \nabla_{g_A} s$ on $\Omega \setminus \Omega_1$ gives $P_{g_A}(\Omega) - |\partial \Omega_1|_{g_A} \ge \int_{\Omega \setminus \Omega_1} \operatorname{div}_{g_A} X \, dV_{g_A} > 0$, so $\Omega_1$ is strictly outer-minimizing in $(M_A, g_A)$ (and in every domain $\Omega_2 \supset \Omega_1$).
- Since $8/3 > 5/2$, $\partial \Omega_1$ lies in the exact mass-one Schwarzschild zone and has induced metric $\gamma_1 = (8/3)^2 d\omega^2$ ($K_1 = 9/64 > 0$) and outward mean curvature $H_1 = \frac{2}{8/3}\sqrt{1 - \frac{2}{8/3}} = \frac{3}{4} \cdot \frac{1}{2} = \frac{3}{8} > 0$. Since $r_1 H_1 = \frac{8}{3} \cdot \frac{3}{8} = 1 \in (0, 2)$, Theorem 1 gives $m_{\mathrm{ADM}}(E, g_E) \ge \frac{8}{3} c(1) > 0$ for every $(E, g_E) \in \mathcal{A}_3^{\mathrm{union}}(\gamma_1, H_1)$.
- The exterior $E_1 := M_A \setminus \operatorname{int} \Omega_1 = \{r \ge 8/3\} \cong \mathbb{R}^3 \setminus B^3$ belongs to $\mathcal{A}_2^{\mathrm{none}}(\gamma_1, H_1) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_1, H_1)$ (and matches $g_A$ smoothly across $\partial \Omega_1$), since any closed immersed minimal surface in $E_1$ would lie in $M_A \setminus \{0\}$ and violate Lemma 5.1.

### 5.2. The small-neck metric $g_B$ and proof of Theorem 2

On $\{s \ge 0\}$, $f_A(s)$ satisfies $f_A(0) = 3$, $f_A' = \sqrt{1 - 2/f_A}$, and $f_A'' = 1/f_A^2 = \frac{1}{2 f_A}(1 - (f_A')^2)$. Set $a := f_A'/f_A$; then $f_A^{-2} - 3a^2 - 2a' = 0$ and $2 f_A f_A'' + (f_A')^2 = 1$.

**Lemma 5.2 (Small-neck radial profile; cf. [10, §1]).**
*For every $\varepsilon \in (0, 1)$, there exist a smooth function $g : (s_{\mathrm{orig}}, \infty) \to (0, \infty)$ equal to $f_A$ on $(s_{\mathrm{orig}}, 0]$, numbers $0 < s_* < S < s_2$, and a mass $\mu \in (0, \varepsilon)$ such that, writing $b := g'/g$, $\delta := b - a$, $P := g^{-2} - f_A^{-2}$, and $Q := g^{-2} - 3b^2 - 2b'$ on $[0, \infty)$, the metric $g_B := ds^2 + g(s)^2 d\omega^2$ (extended by $g_A$ at the origin) is smooth and complete on $M_B := \mathbb{R}^3$ and satisfies:*
1. *$R_{g_B} \ge 0$ everywhere (compactly supported), $Q \ge 0$ on $[0, \infty)$, and $P > 0$, $Q > 0$ on $(0, S]$;*
2. *there exists $s_0 \in (0, s_*)$ such that on $(0, s_0]$, $\delta < 0$, $\delta' < 0$, $Q \ge 3\delta^2$, and $a, b$ are bounded below by a common positive constant;*
3. *$0 < b < a$ on $[s_*, S]$, and $b > 0$ for all $s \ge s_*$;*
4. *on $[s_2 - \delta_2, \infty)$ (for some $\delta_2 > 0$ with $s_2 - \delta_2 > S$), $g_B$ is isometric (via $r = g(s)$) to the exact spatial Schwarzschild region $\{r \ge g(s_2 - \delta_2)\}$ of mass $\mu \in (0, \varepsilon)$, with $g(s_2) > 2\mu$.*

*Proof.* Set $h_0 := \operatorname{arctanh}(1/\sqrt{3})$; note $\frac{13}{20} < h_0 < \frac{2}{3}$ (certified in `verify.py`, Suite 7). For a parameter $T > 0$ to be chosen, put $h_4 := h_0 - \frac{11}{4} < -2$, $h_5 := h_4 + \frac{1}{8} = h_0 - \frac{21}{8} < -\frac{3}{2}$, and $u_{\mathrm{neck}} := 5 + T - 4 h_5 > 5 + T + 6$. Define $\kappa \in C^\infty([0, \infty))$ piecewise using $\chi$ from (2.1):
$$
\kappa(u) := \begin{cases}
1 - 3\chi(u), & 0 \le u \le 1, \\
-2, & 1 \le u \le 3, \\
-2\bigl(1 - \chi(u - 3)\bigr), & 3 \le u \le 4, \\
0, & 4 \le u \le 4 + T, \\
\frac{1}{2}\chi(u - 4 - T), & 4 + T \le u \le 5 + T, \\
\frac{1}{2}, & 5 + T \le u \le u_{\mathrm{neck}} + 1, \\
\frac{1}{2} + \frac{1}{2}\chi(u - u_{\mathrm{neck}} - 1), & u_{\mathrm{neck}} + 1 \le u \le u_{\mathrm{neck}} + 2, \\
1, & u \ge u_{\mathrm{neck}} + 2.
\end{cases}
$$
Apply Lemma 2.1 with initial values $r_0 = 3$, $s(0) = 0$, and $h_0 = \operatorname{arctanh}(1/\sqrt{3})$ to obtain $h, \varrho, s$ on $[0, \infty)$, and set $g(s) := \varrho(u(s))$ for $s \ge 0$ and $g(s) := f_A(s)$ for $s \le 0$. Since $\kappa(u) - 1$ vanishes to all orders at $u = 0$ and $f_A$ satisfies $f_A'' = \frac{1}{2 f_A}(1 - (f_A')^2)$ with $f_A(0) = 3$ and $f_A'(0) = 1/\sqrt{3} = \tanh h_0$, $g$ agrees with $f_A$ to all orders at $s = 0$, so $g$ is smooth.

Using $\int_0^1 \chi = 1/2$, we compute $h(4) = h_0 + \frac{1}{2}(-\frac{1}{2} - 4 - 1) = h_4 < -2$ (so $\tanh h_4 < -1/2$), $h \equiv h_4$ on $[4, 4 + T]$, and $h(5 + T) = h_4 + \frac{1}{8} = h_5 < -\frac{3}{2}$. On $[5 + T, u_{\mathrm{neck}} + 1]$, $h(u) = h_5 + \frac{1}{4}(u - 5 - T)$, so $h$ vanishes uniquely at $u = u_{\mathrm{neck}}$, is strictly negative on $[4, u_{\mathrm{neck}})$, and is strictly positive (and strictly increasing) on $(u_{\mathrm{neck}}, \infty)$. Note that $\varrho(4)$ is independent of $T$. Since $h \equiv h_4$ on $[4, 4 + T]$ and $h < 0$ on $[4 + T, u_{\mathrm{neck}})$, we have $\varrho(u_{\mathrm{neck}}) < \varrho(4) e^{T \tanh h_4} < \varrho(4) e^{-T/2}$. Fix $T > 0$ large enough that $\varrho(u_{\mathrm{neck}}) < \varepsilon e^{-2}$.

For $u \ge u_{\mathrm{neck}}$, $\varrho(u) \ge \varrho(u_{\mathrm{neck}}) > 0$, so $s(u) \to +\infty$ as $u \to +\infty$, and $g_B$ is complete. Since $\kappa \le 1$ everywhere and $\kappa < 1$ strictly on $(0, u_{\mathrm{neck}} + 2)$, (2.4) gives $Q \ge 0$ on $[0, \infty)$, $Q > 0$ on $(0, s(u_{\mathrm{neck}} + 2))$, and $Q \equiv 0$ on $[s(u_{\mathrm{neck}} + 2), \infty)$. On $[0, 4]$, $h'$ changes sign once from positive to negative (inside $(0, 1)$, where $\chi(u) = 1/3$) and stays nonpositive on $[1, 4]$; since $h(0) > 0$ and $h(4) < 0$, $h$ has a unique zero $u_{\max} \in (0, 4)$. On $(0, s(u_{\max}))$, $w = g' > 0$ and $1 - \kappa > 0$, so by (2.4) we have $g(1 - w^2)/2 > 1$ (and $g > 3$), hence $g' < \sqrt{1 - 2/g}$. Therefore $\int_3^{g(s)} (1 - 2/r)^{-1/2} \, dr < s = \int_3^{f_A(s)} (1 - 2/r)^{-1/2} \, dr$, giving $g(s) < f_A(s)$ on $(0, s(u_{\max})]$. On $[s(u_{\max}), s(u_{\mathrm{neck}})]$, $g$ is decreasing while $f_A$ is strictly increasing, so $g < f_A$ there as well. At $s_{\mathrm{neck}} := s(u_{\mathrm{neck}})$, $b = 0 < a$ and $g < f_A$, while $b > 0$ for all $s > s_{\mathrm{neck}}$. By continuity, pick $s_{\mathrm{neck}} < s_* < S < s(u_{\mathrm{neck}} + 1)$ such that $0 < b < a$ on $[s_*, S]$ and $g < f_A$ on $[s_{\mathrm{neck}}, S]$. This gives $P > 0$ on $(0, S]$, proving (1) and (3).

For (4), since $d\log \varrho / du = \tanh h < 1$, $\varrho(u_{\mathrm{neck}} + 2) < e^2 \varrho(u_{\mathrm{neck}}) < \varepsilon$. By (2.4), on $[s(u_{\mathrm{neck}} + 2), \infty)$ the quantity $\mu := \frac{1}{2} g(1 - w^2)$ is constant, strictly positive (as $|w| < 1$), and satisfies $\mu < \frac{1}{2}\varrho(u_{\mathrm{neck}} + 2) < \varepsilon/2 < \varepsilon$. There $g' = w = \sqrt{1 - 2\mu/g} > 0$ and $g(s) \to \infty$ (since $h(u) \to \infty$), so $r = g(s) > 2\mu$ puts $g_B$ into the exact form $(1 - 2\mu/r)^{-1} dr^2 + r^2 d\omega^2$. Set $s_2 := s(u_{\mathrm{neck}} + 3)$ and $\delta_2 := s_2 - s(u_{\mathrm{neck}} + 2) > 0$.

For (2), on $(0, s(1)]$ put $B_0(s) := 1 - \kappa(u(s)) = 3\chi(u(s))$, which is strictly positive and nondecreasing, with $c B_0(s) \le Q(s) \le C B_0(s)$. Both $(f_A, f_A')$ and $(g, g')$ satisfy the first-order system $y_1' = y_2$, $y_2' = \frac{1}{2 y_1}(1 - y_2^2)$ up to the forcing $-\frac{B_0(s)}{2g}(1 - (g')^2)$ in $g''$, with identical initial data at $s = 0$. Since the right-hand side is Lipschitz on a compact neighborhood of $(3, 1/\sqrt{3})$ and $B_0$ is nondecreasing, $D(s) := \sup_{[0, s]} (|g - f_A| + |g' - f_A'|)$ satisfies $D(s) \le C s D(s) + C s B_0(s)$, so $D(s) \le 2 C s B_0(s) \le C' s Q(s)$ for small $s > 0$. In particular $|\delta(s)| \le C'' s Q(s)$ and $|P(s)| + |b(s)^2 - a(s)^2| \le C'' s Q(s)$. Subtracting $f_A^{-2} - 3a^2 - 2a' = 0$ from $Q = g^{-2} - 3b^2 - 2b'$ gives $2\delta' = P - 3(b^2 - a^2) - Q = -Q + O(s Q)$. Since $Q > 0$, $\delta(0) = 0$, $Q(s) \to 0$, and $a(0) = b(0) = 1/(3\sqrt{3}) > 0$, for sufficiently small $s_0 \in (0, \min(s(1), s_*))$ we have $\delta' < 0$, $\delta < 0$, $3\delta^2 \le 3 (C'')^2 s^2 Q^2 \le Q$, and $a, b \ge \frac{1}{2} a(0) > 0$ on $(0, s_0]$. $\square$

*Proof of Theorem 2.* Apply Lemma 5.2 with $\varepsilon = \min(\frac{4}{3} c(1), \frac{1}{2})$ to obtain $(M_B, g_B)$, $s_2$, and $\mu \in (0, \varepsilon)$. Since $g_B = g_A$ on $\{s \le 0\} = \{r \le 3\}$ and $8/3 < 3$, the ball $\Omega_1 = \{r \le 8/3\}$ lies strictly inside $\{s < 0\} \subset \operatorname{int} \Omega_2$, where $\Omega_2 := \{s \le s_2\} \subset M_B$ (including the origin). Put $r_2 := g(s_2) > 2\mu$. Then $\partial \Omega_2$ has $\gamma_2 = r_2^2 d\omega^2$ ($K_2 = r_2^{-2} > 0$) and outward mean curvature $H_2 = 2 g'(s_2) / g(s_2) = \frac{2}{r_2}\sqrt{1 - 2\mu/r_2} > 0$. The exterior $E_2 := M_B \setminus \operatorname{int} \Omega_2 = \{s \ge s_2\} \cong \mathbb{R}^3 \setminus B^3$ is isometric to the exact mass-$\mu$ Schwarzschild region $\{r \ge r_2\}$, so $m_{\mathrm{ADM}}(E_2, g_B) = \mu \in (0, \varepsilon)$ and $R_{g_B} \equiv 0$ on $E_2$. Since $\operatorname{div}_{g_B}(\nabla_{g_B} s) = 2b > 0$ on the open set $\{s > s_*\} \supset E_2$, Lemma 5.1 shows that $E_2$ contains no closed immersed minimal surface at all (even touching $\partial E_2$), and the Gauss--Green theorem applied to $\nabla_{g_B} s$ shows that $\partial E_2$ is strictly outer-minimizing in $E_2$. Thus $E_2 \in \mathcal{A}_2^{\mathrm{none}}(\gamma_2, H_2) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_2, H_2)$ (and glues smoothly to $\Omega_2$). Meanwhile, $E_1 = \{r \ge 8/3\} \subset M_A$ matches $g_B$ on the collar $\{8/3 \le r < 3\}$ and belongs to $\mathcal{A}_2^{\mathrm{none}}(\gamma_1, H_1) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_1, H_1)$. Combining $m_B^{\mathcal{A}}(\gamma_2, H_2) \le \mu$ with Theorem 1 ($m_B^{\mathcal{A}}(\gamma_1, H_1) \ge \frac{8}{3} c(1)$) yields (1.4). $\square$

### 5.3. Tube-restoration metric $G$

Keep $f_A, g, a, b, \delta, P, Q, s_0, s_*, S, \mu$ from Lemma 5.2, and write $\lambda(s) := f_A(s) / g(s)$ on $[0, S]$ (so $\lambda(0) = 1$, $\lambda > 1$ on $(0, S]$, $\lambda' = -\delta \lambda$, and $\lambda'' = (\delta^2 - \delta')\lambda$). Put $\lambda_{\max} := \max_{[0, S]} \lambda$. Let $(\theta, \phi)$ be standard spherical coordinates on $S^2$ with $\theta = 0$ at the north pole. Near the north pole on $[0, S]$, introduce the rescaled polar angle $y := \theta / \lambda(s) \in [0, Y]$, with $Y > 0$ small enough that $\lambda_{\max} Y < \pi/2$. Since $d\theta = \lambda(dy - \delta y \, ds)$ and $g \lambda = f_A$, we have $g_B = ds^2 + f_A^2 (dy - \delta y \, ds)^2 + W_B^2 d\phi^2$ with $W_B(s, y) := g(s) \sin(\lambda(s) y)$, whereas $g_A$ with polar angle $y$ is $ds^2 + f_A^2 dy^2 + W_A^2 d\phi^2$ with $W_A(s, y) := f_A(s) \sin y$.

**Lemma 5.3 (Two-annulus tube restoration; cf. [10, §§2--5]).**
*There exist numbers $s_T \in (s_*, S)$, $Y \in (0, \pi / (2\lambda_{\max}))$, and $L > 1$, and a smooth complete Riemannian metric $G$ on $M_B = \mathbb{R}^3$ such that:*
1. *$G = g_B$ on $\{s \le 0\}$, on $\{s \ge S\}$, and outside $\{\theta < \lambda(s) Y\}$ on $[0, S]$; in particular, $(M_B, G)$ is one-ended AF of ADM mass $\mu \in (0, \varepsilon)$ with compactly supported scalar curvature;*
2. *on $\{0 \le s \le s_\tau, \, 0 \le y < Y e^{-3L}\}$ (for some $s_\tau \in (s_T, S)$), $G = ds^2 + f_A(s)^2 (dy^2 + \sin^2 y \, d\phi^2)$ (isometric to $g_A$ with polar angle $y$);*
3. *$R_G \ge 0$ everywhere on $M_B$;*
4. *on $\{s \ge s_*\}$, $|\nabla_G s|_G \equiv 1$ and $\operatorname{div}_G(\nabla_G s) > 0$ everywhere.*

*Proof.* On $[0, S] \times (0, Y]$, consider metrics of the form
$$
G = ds^2 + f_A(s)^2 \bigl(dy - \delta(s) p(s, y) y \, ds\bigr)^2 + W(s, y)^2 \, d\phi^2,
\tag{5.3}
$$
with $p, W$ smooth and $W > 0$. Set $D := \partial_s + \delta p y \, \partial_y$, $E_y := f_A^{-1} \partial_y$, $V_\phi := W^{-1} \partial_\phi$, $K_1 := a + \delta(p + y p_y)$, and $K_2 := DW / W$. Then $\{D, E_y, V_\phi\}$ is a $G$-orthonormal frame with $D = \nabla_G s$ (so $|\nabla_G s|_G = 1$), $\sqrt{\det G} = f_A W$, and $\operatorname{div}_G D = (f_A W)^{-1}\bigl(\partial_s(f_A W) + \partial_y(f_A W \delta p y)\bigr) = K_1 + K_2$. A direct computation from the Lie brackets $[D, E_y] = -K_1 E_y$, $[D, V_\phi] = -K_2 V_\phi$, $[E_y, V_\phi] = -(E_y W / W) V_\phi$ (equivalently, directly from the 3D Christoffel symbols of (5.3), verified in `verify.py`, Suite 7) gives the sectional curvatures $-D K_1 - K_1^2$, $-D K_2 - K_2^2$, and $-W_{yy}/(f_A^2 W) - K_1 K_2$, hence
$$
\frac{R_G}{2} = -\frac{W_{yy}}{f_A^2 W} - K_1^2 - K_1 K_2 - K_2^2 - D K_1 - D K_2.
\tag{5.4}
$$

Fix points $s_* < s_T < s_\tau < s_{\tau, 1} < s_{\sigma, 0} < s_{\sigma, 1} < S$, and set $\tau(s) := \chi\bigl(\frac{s - s_\tau}{s_{\tau, 1} - s_\tau}\bigr)$ and $\sigma(s) := \chi\bigl(\frac{s - s_{\sigma, 0}}{s_{\sigma, 1} - s_{\sigma, 0}}\bigr)$. By (2.2), $\tau''(s)/\tau'(s) \to +\infty$ as $s \downarrow s_\tau$, so for any fixed $A > 0$ there is $\nu_A > 0$ with $\tau'' - A \tau' \ge 0$ on $(-\infty, s_\tau + \nu_A]$; on $[s_\tau + \nu_A, S]$, $\tau$ is bounded strictly away from $0$, so there exists $C_A > 0$ such that $\tau'' - A \tau' \ge -C_A \tau$ on all of $[0, S]$.

For parameters $Y \in (0, \pi / (2\lambda_{\max}))$ and $L > 1$ to be chosen, define for $y > 0$ (and extend by $0$ at $y = 0$):
$$
\zeta(y) := \chi\!\left(\frac{\log(y/Y) + 3L}{L}\right), \qquad
\eta_c(y) := \chi\!\left(\frac{\log(y/Y) + L}{L}\right).
$$
Then $\zeta \equiv 0$ on $[0, Y e^{-3L}]$, $\zeta \equiv 1$ on $[Y e^{-2L}, Y]$, $\eta_c \equiv 0$ on $[0, Y e^{-L}]$, and $\eta_c \equiv 1$ on $[Y, \infty)$. Moreover, $0 \le y \zeta', y \eta_c' \le \|\chi'\|_\infty / L$ and $|(y\partial_y)^2 \zeta|, |(y\partial_y)^2 \eta_c| \le \|\chi''\|_\infty / L^2$, uniformly in $Y$. Since $\chi'' \ge 0$ on $[0, 1/2]$ and $\chi \ge 1/2$ on $[1/2, 1]$, we have $(y\partial_y)^2 \zeta \ge -\zeta$ whenever $L^2 \ge 2 \|\chi''\|_\infty$. Now put
$$
U := \zeta + (1 - \zeta)\tau, \qquad W := W_A - U (W_A - W_B), \qquad p := \eta_c + (1 - \eta_c)\sigma.
\tag{5.5}
$$
Observe that $0 \le U, p \le 1$, so $W \ge \min(W_A, W_B) > 0$ on $[0, S] \times (0, Y]$. Whenever $p(s, y) > 0$, either $y > Y e^{-L} > Y e^{-2L}$ (so $\zeta \equiv 1$ near $y$) or $s > s_{\sigma, 0} > s_{\tau, 1}$ (so $\tau \equiv 1$ near $s$); hence $W \equiv W_B$ on an open neighborhood of $\operatorname{spt} p$. Conversely, on $\{p = 0\}$, all derivatives of $p$ vanish (since $\eta_c, \sigma$ are flat at the boundaries of their supports).

Extend $G$ by $g_B$ outside $[0, S] \times [0, Y)$. Smooth matching holds across $y = Y$ (as $U = p = 1$ to all orders), across $s = S$ (as $\tau = \sigma = 1$ on $[s_{\sigma, 1}, S]$), and across $s = 0$ (as $f_A - g$ and $\delta$ vanish to all orders at $s = 0$). Near the axis ($y < Y e^{-3L}$), $\zeta = \eta_c = 0$, so $p = \sigma(s)$ and $U = \tau(s)$ are independent of $y$. In local Cartesian coordinates $(X_1, X_2) = (y\cos\phi, y\sin\phi)$ (which depend smoothly on the standard north-pole coordinates $(\theta\cos\phi, \theta\sin\phi) = \lambda(s)(X_1, X_2)$ since $\lambda \ge 1$ is smooth), $dy^2 + y^2 d\phi^2 = dX_1^2 + dX_2^2$, $y \, dy = X_1 dX_1 + X_2 dX_2$, $y^2 d\phi = X_1 dX_2 - X_2 dX_1$, and $W_A = f_A y \operatorname{sinc}(y)$, $W_B = f_A y \operatorname{sinc}(\lambda y)$ where $\operatorname{sinc}(v) = \sum_{n=0}^\infty \frac{(-1)^n v^{2n}}{(2n+1)!}$ is a smooth function of $v^2$ equal to $1$ at $0$. Hence $(W^2 - f_A^2 y^2)/y^4$ is a smooth function of $(s, X_1^2 + X_2^2)$, so $G$ is smooth across $y = 0$ and equals $ds^2 + f_A^2(dX_1^2 + dX_2^2)$ at $y = 0$ (positive definite). On $\{0 \le s \le s_\tau, \, y < Y e^{-3L}\}$, $U = p = 0$, giving (1) and (2).

*Region I ($p = 0$, $s \in (0, S]$, $y \in (0, Y]$).* Here $K_1 = a$, $K_2 = W_s / W$, and (5.4) simplifies to $R_G / 2 = -W^{-1} \mathcal{L}(W)$ where $\mathcal{L}(W) := W_{ss} + a W_s + f_A^{-2} W_{yy} + (f_A'' / f_A) W$. Since $2 f_A f_A'' + (f_A')^2 = 1$, $\mathcal{L}(W_A) = 0$. Writing $F_W := W_A - W_B$ and $T_W := U F_W$, we have $R_G / 2 = W^{-1} \mathcal{L}(T_W)$. Factor $F_W = f_A y^3 B(\lambda, y)$ with $B(\lambda, y) := y^{-3}(\sin y - \lambda^{-1}\sin(\lambda y)) = \sum_{n=1}^\infty \frac{(-1)^{n-1}}{(2n+1)!}(\lambda^{2n} - 1) y^{2n-2}$, which is smooth on $[1, \lambda_{\max}] \times [0, \infty)$ with $B(\lambda, 0) = (\lambda^2 - 1)/6$, $B_\lambda(\lambda, 0) = \lambda/3 > 0$, and $B_{\lambda\lambda}(\lambda, 0) = 1/3 > 0$. Writing $B(\lambda, y) = (\lambda - 1) \widetilde B(\lambda, y)$ with $\widetilde B(\lambda, y) := \int_0^1 B_\lambda(1 + \theta(\lambda - 1), y) \, d\theta$, for all sufficiently small $Y \le Y_1$ we have $B_\lambda, B_{\lambda\lambda}, \widetilde B > 0$ uniformly on $[1, \lambda_{\max}] \times [0, Y]$, and (since $\widetilde B_y, \widetilde B_{yy}$ are bounded while $y F_{W, y}/F_W = 3 + y \widetilde B_y / \widetilde B$ and $y^2 F_{W, yy}/F_W = 6 + 6 y \widetilde B_y / \widetilde B + y^2 \widetilde B_{yy} / \widetilde B$) we have $F_W > 0$, $y F_{W, y} / F_W \ge 1$, and $y^2 F_{W, yy} / F_W \ge 5$ on $(0, S] \times (0, Y]$. With $q_0 := y \zeta' \ge 0$ and $k_0 := y \partial_y q_0 \ge -\zeta$ (for $L^2 \ge 2 \|\chi''\|_\infty$), since $(1 - \tau)\zeta \le U$,
$$
\frac{y^2 T_{W, yy}}{F_W} = U \frac{y^2 F_{W, yy}}{F_W} + (1 - \tau)\!\left[\left(2 \frac{y F_{W, y}}{F_W} - 1\right) q_0 + k_0\right] \ge 5 U - (1 - \tau)\zeta \ge 4 U.
$$
On $(0, s_0]$, Lemma 5.2(2) gives $\delta, \delta' < 0$, so $\lambda' = -\delta \lambda > 0$ and $\lambda'' = (\delta^2 - \delta')\lambda > 0$. Since $f_A, f_A', f_A'', B, B_\lambda, B_{\lambda\lambda} > 0$, we have $F_{W, s}, F_{W, ss} \ge 0$; as $\tau \equiv 0$ on $[0, s_0]$, $\mathcal{L}(T_W) \ge 0$. On $[s_0, S]$, $\lambda - 1$ has a strictly positive minimum, so $|F_{W, s}| + |F_{W, ss}| \le C_1 F_W$ uniformly in $Y \le Y_1$. Using $\tau'' - A \tau' \ge -C_A \tau$ (with $A := 2 C_1 + \max_{[s_0, S]} a$) and $(1 - \zeta)\tau \le U$,
$$
T_{W, ss} + a T_{W, s} + \frac{f_A''}{f_A} T_W
= U\!\left(F_{W, ss} + a F_{W, s} + \frac{f_A''}{f_A} F_W\right) + (1 - \zeta)\bigl(\tau'' F_W + \tau'(2 F_{W, s} + a F_W)\bigr)
\ge -C' U F_W,
$$
with $C'$ independent of $Y, L$. Requiring $4 / (Y^2 \max_{[0, S]} f_A^2) \ge C'$ yields $\mathcal{L}(T_W) \ge 0$, so $R_G \ge 0$ in Region I.

*Region II ($W \equiv W_B$, $s \in (0, S]$, $y \in (0, Y]$).* Put $z := \lambda y \in (0, \pi/2)$, $C_z := z \cot z$, $C'_z := \frac{d}{dz}(z\cot z) = (\sin z \cos z - z)/\sin^2 z \le 0$ (since $\sin(2z) \le 2z$), $\bar t := a + \delta p = (1 - p)a + p b$, $q := y p_y$, $k := y \partial_y q$, $j := \delta q$, and $e := (1 - C_z)\delta(1 - p)$. Note $0 < C_z < 1$ and (for $Y \le \pi / (4\lambda_{\max})$) $0 < 1 - C_z \le C Y^2$. Since $Dz = (\bar t - b) z$ and $-W_{B, yy}/(f_A^2 W_B) = g^{-2}$, we have $K_1 = \bar t + j$, $K_2 = b + (\bar t - b) C_z = \bar t + e$, and substituting into (5.4) (using $f_A^{-2} - 3a^2 - 2a' = 0$; verified symbolically in `verify.py`, Suite 7) gives the exact identity
$$
\begin{aligned}
\frac{R_G}{2} ={}& (1 - p) P + p Q + 3 p (1 - p) \delta^2
- \delta'\bigl(q + (1 - C_z)(1 - p)\bigr)
- \delta\bigl((1 + C_z) p_s + q_s\bigr) \\
&- \delta^2 p \bigl((1 + C_z) q + k\bigr)
- 3 \bar t (j + e) - j^2 - e^2 - j e - (\bar t - b)^2 z C'_z.
\end{aligned}
\tag{5.6}
$$
By (5.5), $q = (1 - \sigma) y \eta_c' \ge 0$, $q_s = -\sigma' y \eta_c'$, and $q + |k| + |q_s| \le C_2 / L$ uniformly in $Y$. Also $p_s = (1 - \eta_c)\sigma' \ge 0$ is supported in $[s_{\sigma, 0}, s_{\sigma, 1}] \subset (s_*, S)$, where $\delta < 0$, so $-\delta(1 + C_z) p_s \ge 0$ everywhere; and $-(\bar t - b)^2 z C'_z \ge 0$ everywhere.

On $(0, s_0]$, $\delta, \delta' < 0$, $Q \ge 3\delta^2$, $p_s = q_s = 0$, and $\bar t \ge \min(a, b) \ge c_0 > 0$. Hence $j \le 0$, $e \le 0$, and $-\delta'(q + (1 - C_z)(1 - p)) \ge 0$. Taking $L$ large and $Y$ small so that $(1 + C_z) q + k \le 3$ and $3 \bar t + j + e \ge 0$, we have $p Q - \delta^2 p ((1 + C_z) q + k) \ge 0$ and $-3\bar t(j + e) - j^2 - e^2 - je = -(j + e)(3\bar t + j + e) + je \ge 0$, so every term in (5.6) is nonnegative.

On $[s_0, S]$, $P$ and $Q$ share a positive lower bound $d_0 > 0$ by Lemma 5.2(1), so $(1 - p)P + pQ \ge d_0$. For $q \le 1$, all remaining possibly negative terms in (5.6) are bounded in magnitude by $C_3 (q + |k| + |q_s| + 1 - C_z)$ with $C_3$ independent of $Y, L$. Taking $L$ large and $Y$ small makes this less than $d_0 / 2$, so $R_G \ge d_0 > 0$ on $[s_0, S]$ in Region II. By continuity at $s = 0$ and $y = 0$ (and $R_{g_B} \ge 0$ outside the patch), (3) holds.

Finally, for (4), outside $[s_*, S] \times [0, Y)$ (for $s \ge s_*$) we have $\operatorname{div}_G(\nabla_G s) = 2b > 0$. On $[s_*, S]$, $a$ and $b$ share a positive minimum $c_* > 0$. In Region II, $K_1 + K_2 = 2\bar t + j + e \ge 2 c_* - |j| - |e| \ge c_*$ for $L$ large and $Y$ small. In Region I ($p = 0$), $W = f_A y + O(y^3)$ and $W_s = f_A' y + O(y^3)$ uniformly in $Y, L$ (since $|\tau'|$ is fixed and $F_W, F_{W, s} = O(y^3)$), so $K_1 + K_2 = a + W_s / W = 2a + O(Y^2) \ge c_*$ for $Y$ small. By continuity this extends to $y = 0$. Since all constraints simply ask for $Y$ sufficiently small and $L$ sufficiently large (independently of each other), fix such a pair $(Y, L)$. $\square$

### 5.4. The protruding sphere $\Sigma_2$ and proof of Theorem 3

*Proof of Theorem 3.* Keep $(M_A, g_A)$ and $\Omega_1 = \{r \le 8/3\}$ from Section 5.1, and $(M_B, G)$, $s_* < s_T < s_\tau < S$, $Y, L, \mu \in (0, \varepsilon)$ from Lemma 5.3.

On $\{r \ge 5/2\} \subset M_A$, pass to isotropic coordinates $(\rho, \omega)$ for mass-one Schwarzschild, in which $g_A = \Psi(\rho)^4 (d\rho^2 + \rho^2 d\omega^2)$ with $\Psi(\rho) := 1 + \frac{1}{2\rho}$ ($\rho > 1/2$), $r = \rho \Psi(\rho)^2$, and $ds = \Psi(\rho)^2 d\rho$ (indeed, $(dr/ds)^2 = 1 - 2/r$). Write $\rho(s)$ for the strictly increasing isotropic radius as a function of $s$. Note the exact values (verified in `verify.py`, Suite 6):
- $\partial \Omega_1$ ($r = 8/3$) sits at $\rho_1 = \frac{3}{2}$ (since $\frac{3}{2}(1 + \frac{1}{3})^2 = \frac{8}{3}$);
- $R_{\mathrm{iso}} := \frac{7}{4}$ corresponds to $r = \frac{7}{4}(1 + \frac{2}{7})^2 = \frac{81}{28} \in (\frac{8}{3}, 3)$;
- $s = 0$ ($r = 3$) sits at $\rho(0) = 1 + \frac{\sqrt{3}}{2} > \frac{7}{4} = R_{\mathrm{iso}}$.

For any smooth surface $\Sigma \subset \{\rho \ge R_{\mathrm{iso}}\}$ with Euclidean outward unit normal $\nu_0$, the conformal mean curvature formula gives $H_{g_A} = \Psi^{-2}(H_{\mathrm{Eucl}} + 4 \nu_0(\log \Psi))$. Since $4 |\nabla_{\mathrm{Eucl}} \log \Psi| = \frac{2}{\rho(\rho + 1/2)} \le \frac{2}{R_{\mathrm{iso}}(R_{\mathrm{iso}} + 1/2)} = \frac{32}{63}$ for $\rho \ge R_{\mathrm{iso}}$, we have $H_{g_A} > 0$ at every point of $\Sigma$ where $\rho \ge R_{\mathrm{iso}}$ and
$$
H_{\mathrm{Eucl}} > \frac{32}{63}.
\tag{5.7}
$$
On the round sphere $\{\rho = R_{\mathrm{iso}}\}$, $H_{\mathrm{Eucl}} = \frac{2}{R_{\mathrm{iso}}} = \frac{8}{7} = \frac{72}{63} > \frac{32}{63}$.

Use Euclidean cylindrical coordinates $(\xi, \phi, Z)$ in isotropic space aligned with the north ray ($y = 0$), so $\rho^2 = \xi^2 + Z^2$ and $\xi = \rho \sin y$, $Z = \rho \cos y$. Fix $\xi_0 := \frac{1}{4} < \frac{R_{\mathrm{iso}}}{4} = \frac{7}{16}$, and put $\beta(v) := 1 - \chi(2v - 1)$ (so $\beta \equiv 1$ on $[0, 1/2]$, $\beta \equiv 0$ on $[1, \infty)$, nonincreasing). For small $d \in (0, \xi_0 / 2)$, replace the northern spherical cap $\{0 \le \xi \le \xi_0, \, Z = \sqrt{R_{\mathrm{iso}}^2 - \xi^2}\}$ on $(d, \xi_0]$ by the graph $Z = h_d(\xi)$ defined by
$$
h_d(\xi_0) = \sqrt{R_{\mathrm{iso}}^2 - \xi_0^2}, \qquad
h_d'(\xi) = -\frac{J(\xi)}{\sqrt{\xi^2 - J(\xi)^2}}, \qquad
J(\xi) := \frac{\xi^2}{R_{\mathrm{iso}}} + d\!\left(1 - \frac{d}{R_{\mathrm{iso}}}\right) \beta(\xi / \xi_0).
$$
Since $\beta$ vanishes to all orders at $1$, $h_d$ matches $\sqrt{R_{\mathrm{iso}}^2 - \xi^2}$ smoothly to all orders at $\xi = \xi_0$. For $\xi \in (d, \xi_0]$, $0 < \xi^2 / R_{\mathrm{iso}} \le J(\xi) \le \xi^2 / R_{\mathrm{iso}} + d(1 - d/R_{\mathrm{iso}})$, so
$$
\xi - J(\xi) \ge (\xi - d)\!\left(1 - \frac{\xi + d}{R_{\mathrm{iso}}}\right) \ge \frac{5}{8}(\xi - d) > \frac{\xi - d}{2} > 0,
$$
and $J(d) = d$. Because $J(\xi) \ge \xi^2 / R_{\mathrm{iso}}$ (strictly on $(d, \xi_0/2]$), $-h_d'(\xi) \ge \xi / \sqrt{R_{\mathrm{iso}}^2 - \xi^2}$ (strictly on $(d, \xi_0/2]$), so $h_d(\xi) \ge \sqrt{R_{\mathrm{iso}}^2 - \xi^2}$ on $(d, \xi_0]$ with strict inequality on $(d, \xi_0/2]$, and the excess $h_d(\xi) - \sqrt{R_{\mathrm{iso}}^2 - \xi^2}$ is nonincreasing in $\xi$. Using $\xi^2 - J^2 = (\xi + J)(\xi - J) \ge \frac{1}{2}\xi(\xi - d)$, we have $|h_d'(\xi)| \le \sqrt{2}\, (\xi^2 / R_{\mathrm{iso}} + d) / \sqrt{\xi(\xi - d)}$. Its integral over $[d, 2d]$ is $O(d)$, while on $[2d, \xi_0]$ (where $\xi - d \ge \xi/2$) the bound is at most $2(\xi / R_{\mathrm{iso}} + 1)$, so by dominated convergence $Z_0(d) := \lim_{\xi \downarrow d} h_d(\xi)$ is finite, satisfies $Z_0(d) > \sqrt{R_{\mathrm{iso}}^2 - d^2}$ (so $\sqrt{d^2 + Z_0(d)^2} > R_{\mathrm{iso}}$ strictly), and converges to $R_{\mathrm{iso}}$ as $d \downarrow 0$. In particular, for small $d$, the entire graph $\{(\xi, h_d(\xi)) : d \le \xi \le \xi_0\}$ satisfies $R_{\mathrm{iso}} \le \rho < \rho(0)$. Since $1 + (h_d')^2 = \xi^2 / (\xi^2 - J^2)$, the Euclidean mean curvature with upward normal is
$$
H_{\mathrm{Eucl}} = -\frac{1}{\xi} \frac{d}{d\xi}\!\left(\frac{\xi h_d'}{\sqrt{1 + (h_d')^2}}\right) = \frac{J'(\xi)}{\xi} = \frac{2}{R_{\mathrm{iso}}} + O(d / \xi_0^2),
$$
because $\beta'(\xi/\xi_0)$ is supported on $[\xi_0/2, \xi_0]$. Thus $H_{\mathrm{Eucl}} \ge 1 > \frac{32}{63}$ on $(d, \xi_0]$ for small $d$.

Near $\xi = d$ (where $\beta \equiv 1$), $\xi^2 - J(\xi)^2$ vanishes simply at $\xi = d$ with derivative $2d(1 - 2d/R_{\mathrm{iso}}) > 0$. Setting $\xi = d + v^2$ ($v \ge 0$), $dZ/dv = -2 J(d + v^2) \bigl(((\xi^2 - J^2)/v^2)\bigr)^{-1/2}$ extends smoothly across $v = 0$ and is strictly negative there, so by the inverse function theorem the curve is a smooth graph $\xi = \xi(Z)$ up to $Z = Z_0(d)^-$ with $\xi(Z_0(d)) = d$, $\xi'(Z_0(d)^-) = 0$, and $\xi''(Z_0(d)^-) = \frac{1}{d} - \frac{2}{R_{\mathrm{iso}}}$.

Put $\rho_T := \rho(s_T) > \rho(0)$ and $Z_1(d) := \rho_T - d$. For $d$ sufficiently small, $Z_0(d) < \rho(0) < Z_1(d)$ and $d < 1/2$; attach the vertical cylinder $\xi = d$ for $Z \in [Z_0(d), Z_1(d)]$ ($H_{\mathrm{Eucl}} = 1/d > 2$) and the upper hemisphere $\xi = \sqrt{d^2 - (Z - Z_1(d))^2}$ for $Z \in [Z_1(d), \rho_T]$ ($H_{\mathrm{Eucl}} = 2/d > 4$). On the hemisphere, $\rho_T^2 - (\xi^2 + Z^2) = 2 Z_1(d)(\rho_T - Z) > 0$ for $Z < \rho_T$, and on the cylinder $\rho \le \sqrt{d^2 + Z_1(d)^2} < \rho_T$, so the north tip $(0, \rho_T)$ is the unique point of maximum $\rho$ (namely $s = s_T$). Wherever $\rho \ge \rho(0)$ on the cylinder or hemisphere, $Z > 0$ and $\sin y = \xi / \rho \le d / \rho(0)$; choose $d$ small enough that $d / \rho(0) < \sin(\frac{1}{2} Y e^{-3L})$ (and also keep the lower join strictly inside $\{\rho < \rho(0)\}$ and the upper join strictly inside $\{y < \frac{1}{2} Y e^{-3L}, \, \rho > R_{\mathrm{iso}}\}$).

Smooth the two $C^1$ joins at $Z_0(d)$ and $Z_1(d)$ as follows. Around each join $Z_* \in \{Z_0(d), Z_1(d)\}$, pick a small closed interval $[Z_* - 2\alpha, Z_* + 2\alpha]$ (disjoint from the other join, from $\rho_T$, and staying strictly in $\{\rho > R_{\mathrm{iso}}\}$, and in $\{\rho < \rho(0)\}$ for $Z_0(d)$ or $\{y < \frac{1}{2} Y e^{-3L}, \, \rho < \rho_T\}$ for $Z_1(d)$) on which the profile is a positive $C^1$, piecewise-smooth graph $\xi = \xi(Z)$ with $\xi' \le 0$, bounded piecewise-continuous $\xi''$, and Euclidean mean curvature
$$
H_{\mathrm{Eucl}}(Z) = \frac{1}{\xi\sqrt{1 + (\xi')^2}} - \frac{\xi''}{(1 + (\xi')^2)^{3/2}} \ge 1
$$
on both sides of $Z_*$. Let $\xi_\nu := \xi * \phi_\nu$ be convolution with a smooth nonnegative even mollifier of support $[-\nu, \nu]$ and integral $1$ ($0 < \nu \ll \alpha$), and set $\tilde \xi_\nu := (1 - \psi_*)\xi + \psi_* \xi_\nu$ for a fixed $\psi_* \in C_c^\infty((Z_* - \alpha, Z_* + \alpha))$ with $0 \le \psi_* \le 1$ and $\psi_* \equiv 1$ on $[Z_* - \alpha/2, Z_* + \alpha/2]$. As $\nu \to 0^+$, $\xi_\nu \to \xi$ uniformly in $C^1$, $\xi_\nu'' = \xi'' * \phi_\nu$ (since $\xi'$ is continuous), and $\xi_\nu \to \xi$ in $C^2$ on $\operatorname{spt} \psi_*'$ (which avoids $Z_*$). Hence on $[Z_* - \alpha/2, Z_* + \alpha/2]$, the mean curvature of $\tilde \xi_\nu$ differs uniformly by $o_\nu(1)$ from $H_{\mathrm{Eucl}} * \phi_\nu \ge 1$, while on $[Z_* - \alpha, Z_* + \alpha] \setminus (Z_* - \alpha/2, Z_* + \alpha/2)$ it converges uniformly to $H_{\mathrm{Eucl}} \ge 1$. Also $\tilde \xi_\nu' \le 0$ up to $o_\nu(1)$, so $Z \tilde \xi_\nu' - \tilde \xi_\nu < 0$ persists (meaning $\frac{d}{dZ}(\tilde \xi_\nu / Z) < 0$, so the polar angle $y$ decreases strictly with $Z$). Fixing $\nu > 0$ sufficiently small and revolving around the $Z$-axis yields a smooth embedded two-sphere $\Sigma_2 \subset M_A$ that is a smooth radial graph over $S^2$, bounds a compact three-ball $\Omega_2 \subset M_A$ containing $\{r < 81/28\}$ (and hence $\Omega_1 = \{r \le 8/3\}$, since $\rho_1 = 3/2 < 7/4 = R_{\mathrm{iso}}$) in its interior, satisfies (5.7) (hence $H_2 > 0$ everywhere), attains its unique maximum of $s$ at the north tip $q_T = (s_T, \text{north pole})$, and lies strictly inside the open set
$$
\mathcal{O} := \{s < 0\} \cup \{0 \le s < s_\tau, \; 0 \le y < Y e^{-3L}\}.
$$

To embed $\Omega_2$ and define $E_2$ with standard topology, choose a smooth cutoff $\xi_p \in C^\infty([0, \pi])$ with $0 \le \xi_p \le 1$, $\xi_p \equiv 1$ on $[0, Y e^{-3L}]$, and $\operatorname{spt} \xi_p \subset [0, Y_p]$ where $Y_p \in (Y e^{-3L}, \min(\pi/2, \pi / \lambda_{\max}))$ (possible since $Y < \pi / (2\lambda_{\max})$), so $I_p := \int_0^\pi \xi_p(y) \, dy < \pi / \lambda_{\max}$. Set $\tilde \lambda(s) := 1 + (\lambda(s) - 1)\bigl(1 - \chi(\frac{s - s_\tau}{S - s_\tau})\bigr)$ for $s \in [0, S]$ and $\tilde \lambda(s) := 1$ for $s \le 0$ and $s \ge S$ (smooth, since $\lambda - 1$ vanishes to all orders at $s = 0$, with $1 \le \tilde \lambda \le \lambda_{\max}$). Define $\Theta : M_A \to M_B$ by $\Theta(s, y, \phi) := (s, \theta(s, y), \phi)$ (and the identity on $\{s \le 0\}$), where
$$
\theta(s, y) := \int_0^y \!\left(\tilde \lambda(s) \xi_p(v) + \frac{\pi - \tilde \lambda(s) I_p}{\pi - I_p}\bigl(1 - \xi_p(v)\bigr)\right) dv.
$$
For every $s$, $\partial_y \theta > 0$, $\theta(s, 0) = 0$, $\theta(s, \pi) = \pi$, $\theta(s, y) = \tilde \lambda(s) y$ near $y = 0$, and $\pi - \theta(s, y) = \frac{\pi - \tilde \lambda(s) I_p}{\pi - I_p}(\pi - y)$ near $y = \pi$ (so $\Theta$ is smooth at both poles, and a global diffeomorphism $M_A \to M_B$ preserving $s$ and fixing the north ray). By Lemma 5.3(1)--(2), $\Theta|_{\mathcal{O}} : (\mathcal{O}, g_A) \to (\Theta(\mathcal{O}), G)$ is an isometry, and $\mathcal{O}$ is an open neighborhood of $\Omega_2$ (including a full collar of $\Sigma_2$).

Set $E_2 := M_B \setminus \Theta(\operatorname{int} \Omega_2) = \Theta(M_A \setminus \operatorname{int} \Omega_2) \cong \mathbb{R}^3 \setminus B^3$, equipped with $G|_{E_2}$. Then $(E_2, G)$ is smooth, connected, orientable, complete, one-ended AF of ADM mass $\mu \in (0, \varepsilon)$, with compactly supported $R_G \ge 0$, and matches $g_A$ isometrically on an open collar of $\Sigma_2$ (so $\gamma_2$ and $H_2$ match exactly, and $\Omega_2 \cup E_2$ is smooth). Because $\Sigma_2$ is a radial graph with unique maximum $s = s_T$ at the north pole, the north ray $\gamma(s) := (s, \text{north pole})$ for $s \in [s_T, \infty)$ starts at $\Theta(q_T) \in \partial E_2$, lies entirely in $E_2$, and escapes to infinity. If $\iota : \Sigma \to E_2$ is any (possibly disconnected) closed immersed $G$-minimal surface separating $\partial E_2$ from the AF end, then $\iota(\Sigma)$ must intersect $\gamma$, so $\max_\Sigma (s \circ \iota) \ge s_T > s_*$. Applying Lemma 5.1 to $(M_B, G)$ on the open set $U := \{s > s_*\}$ (using Lemma 5.3(4)) at a global maximum of $s \circ \iota$ yields a contradiction (even if $\iota(\Sigma)$ touches $\partial E_2$ or self-intersects). Hence $(E_2, G) \in \mathcal{A}_2^{\mathrm{imm}}(\gamma_2, H_2) \cap \mathcal{A}_2^{\mathrm{std}}(\gamma_2, H_2)$. Together with Section 5.1 and Theorem 1, (1.4) holds for every admissible class $\mathcal{A}$ with $\mathcal{A}_2^{\mathrm{imm}} \cap \mathcal{A}_2^{\mathrm{std}} \subset \mathcal{A} \subset \mathcal{A}_3^{\mathrm{union}}$. $\square$

*(Proof of Corollary 1: immediate from Theorems 2 and 3.)*

---

## 6. Scope, limitations, and relation to prior work

1. **What is proved.** For every $\eta \in (0, 2)$, Theorem 1 proves $m_B(d\omega^2, \eta) \ge c(\eta) > 0$ over $\mathcal{A}_3^{\mathrm{union}}(d\omega^2, \eta)$, i.e., without requiring $\partial E$ to be outer-minimizing and without forbidding minimal surfaces that cross $\partial E$ into a fill-in (or even touch $\partial E$ from the outside). Combined with Theorem 2 (bag-of-gold, round boundaries $K_1, K_2 > 0$, $E_2$ exact Schwarzschild with no closed immersed minimal surfaces at all) and Theorem 3 (horizon-free ambient $(M_A, g_A) \cong \mathbb{R}^3$, $\Omega_1$ strictly outer-minimizing in $M_A$ and $\Omega_2$, $E_2 \cong \mathbb{R}^3 \setminus B^3$ with no separating closed immersed minimal surface), this resolves PC-6431 negatively for all standard formulations of the exterior no-horizon Bartnik mass in [1, §5(iii)--(iv)], [2, Eq. (1.3)], [3, §3.3 condition (A) and §4 property (III)], and [4, §1], including Type 1, Type 2 (exact matching), and Type 3 ($H_E \le H$) boundary matching.
2. **Comparison with the outer-minimizing condition and with [10].** Under the outer-minimizing condition (B) of [3, §3.3] (i.e., [1, §5(v)] and [2, Eq. (3.1)]), monotonicity *does* hold when $\Omega_1$ is outer-minimizing in $\Omega_2$. In Theorem 3, $\Omega_1$ is strictly outer-minimizing in $\Omega_2$, and monotonicity fails precisely because $\partial E_2$ is *not* outer-minimizing in $(E_2, G)$: the glued manifold $\Omega_2 \cup E_2 = (M_B, G)$ contains a small neck crossing $\partial \Omega_2$ (outside $\Omega_1$), so $(\Omega_2 \setminus \operatorname{int} \Omega_1) \cup E_2$ fails the no-horizon condition for $\partial \Omega_1$. Note that [10] alone proved $m_B(\partial \Omega_2) < \varepsilon m$ for a protruding sphere $\partial \Omega_2$ in mass-$m$ Schwarzschild, which did not by itself refute monotonicity because $m_B(\gamma_1, H_1) > 0$ (even for a round Schwarzschild sphere) was not previously established under the exterior-only no-horizon condition (indeed, had $m_B(\gamma, H) = 0$ held for all fillable $(\gamma, H)$, monotonicity $0 \le 0$ would have held vacuously). Theorem 1 supplies that missing strict positivity lower bound.
3. **Explicit limitations and uncovered variants.**
   - *Disconnected separating horizons when $b_1(E) > 0$:* If an admissible class simultaneously allows exteriors with $b_1(E) > 0$ (such as $(\mathbb{R}^3 \setminus B^3) \# (S^2 \times S^1)$) and interprets "no immersed minimal two-sphere separating the boundary from the AF end" as forbidding only a *single connected* minimal two-sphere while permitting a *disconnected* union of two or more minimal two-spheres to separate $\partial E$ from infinity, then Case 1 of Theorem 1 does not apply (since $S_\infty$ may have multiple spherical components, none of which individually separates $\partial E$ from infinity). When $b_1(E) = 0$ (in particular $E \cong \mathbb{R}^3 \setminus B^3$), Lemma 2.3(a) eliminates this distinction; when $b_1(E) > 0$, forbidding any (possibly disconnected) separating closed minimal surface (as in [1, §5(iv)] and [3, §3.3, condition (A)]) likewise eliminates it.
   - *Regularity, orientability, and ends:* We work in the standard class of smooth ($C^\infty$), connected, orientable, complete, one-ended AF three-manifolds satisfying (1.1) with $p > 1/2$ and $R_{g_E} \in L^1$. Non-orientable exteriors, exteriors with multiple AF ends (or extra inner boundary components), and low-regularity (e.g., Sobolev-weighted) exteriors are not treated here.
   - *Non-separating minimal surfaces in Theorem 3:* Theorem 3 proves that $(E_2, G)$ has no *separating* closed immersed minimal surface; it does not rule out non-separating closed minimal surfaces in $(E_2, G)$. Thus, for the stricter rule $\mathcal{A}_2^{\mathrm{none}}$ of [1, §5(iii)], monotonicity is refuted by Theorem 2 (whose $\Omega_2$ contains a minimal neck), while a horizon-free-$\Omega_2$ counterexample for $\mathcal{A}_2^{\mathrm{none}}$ is not claimed here.
   - *Convexity of $\partial \Omega_2$ in Theorem 3 and sharpness of $c(\eta)$:* In Theorem 2 both $\partial \Omega_1$ and $\partial \Omega_2$ have strictly positive Gauss curvature; in Theorem 3, $\partial \Omega_2$ has negative Gauss curvature near the neck joining the cap to the cylinder. Also, Theorem 1 proves $c(\eta) > 0$ (not the sharp Hawking mass $\frac{1}{2}(1 - \eta^2/4)$, and without an explicit numerical evaluation of $c(1)$); whether $m_B(d\omega^2, \eta) = \frac{1}{2}(1 - \eta^2/4)$ under condition (A) remains open.
   - *Global no-horizon condition (Bartnik's original rule):* Our counterexamples do not affect the global condition [1, §5(i)] forbidding minimal surfaces in the entire glued manifold $\Omega \cup E$, where monotonicity holds for Type 1 extensions because $\Omega_2 \cup E_2$ is itself an admissible extension of $\Omega_1$.
4. **Classical background results and source-access disclosure.** For references [1]--[9], we opened and verified the arXiv TeX e-prints (and checked Crossref metadata and `updates:` for errata, finding none); the typeset published journal PDFs were not separately opened, so all section, theorem, and equation numbers are anchored to the stated arXiv versions. In addition, the proof invokes standard classical theorems whose original monographs were not separately opened during this work (hence cited without specific theorem numbers): standard linear elliptic theory (strong maximum principle, Hopf lemma, interior Harnack inequality, Lax--Milgram, interior/boundary Schauder and $H^4$/$W^{2,2}$ Neumann/Dirichlet regularity, interior Calderón--Zygmund $W^{2,6}$ estimates, Sobolev/Morrey/Poincaré inequalities, and removable singularities for harmonic functions), Sard's theorem, the coarea/area formulas, the 3D Euclidean isoperimetric inequality, the smooth Jordan--Schönflies theorem, the uniformization theorem for $S^2$, Nash's isometric embedding theorem, BV compactness and the Gauss--Green theorem for Caccioppoli sets, De Giorgi--Fleming--Almgren interior regularity of area-minimizing codimension-one boundaries and integral currents in dimension $3$ (and the De Giorgi--Fleming flatness of minimizing boundaries in $\mathbb{R}^3$), Federer--Fleming compactness and the isoperimetric inequality for integral currents (used only when $b_1(E) > 0$), and Allard's interior regularity and integral-varifold compactness theorems.

---

## References

- [1] J. L. Jauregui, "Smoothing the Bartnik boundary conditions and other results on Bartnik's quasi-local mass", *J. Geom. Phys.* 136 (2019), 228--243, DOI 10.1016/j.geomphys.2018.11.005, arXiv:1806.08348v2 (8 Oct 2019), https://arxiv.org/abs/1806.08348
- [2] M. T. Anderson, "Recent progress and problems on the Bartnik quasi-local mass", *Pure Appl. Math. Q.* 15 (2019), no. 3, 851--873, DOI 10.4310/pamq.2019.v15.n3.a4, arXiv:1903.03822v1 (9 Mar 2019), https://arxiv.org/abs/1903.03822
- [3] S. McCormick, "An Overview of Bartnik's Quasi-Local Mass", *Beijing J. Pure Appl. Math.* 1 (2024), no. 2, 455--487, DOI 10.4310/bpam.2024.v1.n2.a2, arXiv:2401.05128v1 (10 Jan 2024), https://arxiv.org/abs/2401.05128
- [4] M. T. Anderson and J. L. Jauregui, "Embeddings, immersions and the Bartnik quasi-local mass conjectures", *Ann. Henri Poincaré* 20 (2019), no. 5, 1651--1698, DOI 10.1007/s00023-019-00786-3, arXiv:1611.08755v2 (27 Feb 2019), https://arxiv.org/abs/1611.08755
- [5] H. L. Bray, D. P. Kazaras, M. A. Khuri, and D. L. Stern, "Harmonic Functions and The Mass of 3-Dimensional Asymptotically Flat Riemannian Manifolds", *J. Geom. Anal.* 32 (2022), no. 6, article 184, DOI 10.1007/s12220-022-00924-0, arXiv:1911.06754v1 (15 Nov 2019), https://arxiv.org/abs/1911.06754
- [6] P. Miao, "Positive Mass Theorem on Manifolds admitting Corners along a Hypersurface", *Adv. Theor. Math. Phys.* 6 (2002), no. 6, 1163--1182, DOI 10.4310/atmp.2002.v6.n6.a4, arXiv:math-ph/0212025v3 (24 Dec 2003), https://arxiv.org/abs/math-ph/0212025
- [7] H. L. Bray, "Proof of the Riemannian Penrose Conjecture Using the Positive Mass Theorem" (published as "Proof of the Riemannian Penrose Inequality Using the Positive Mass Theorem"), *J. Differential Geom.* 59 (2001), 177--267, DOI 10.4310/jdg/1090349428, arXiv:math/9911173v1 (23 Nov 1999), https://arxiv.org/abs/math/9911173
- [8] C. Mantoulidis and R. Schoen, "On the Bartnik mass of apparent horizons", *Class. Quantum Grav.* 32 (2015), no. 20, 205002, DOI 10.1088/0264-9381/32/20/205002, arXiv:1412.0382v3 (25 Aug 2015), https://arxiv.org/abs/1412.0382
- [9] B. White, "The Maximum Principle for Minimal Varieties of Arbitrary Codimension", *Comm. Anal. Geom.* 18 (2010), no. 3, 421--432, DOI 10.4310/cag.2010.v18.n3.a1, arXiv:0906.0189v3 (12 Nov 2010), https://arxiv.org/abs/0906.0189
- [10] B. Chen (`@bochencs`), "Counterexample to Schwarzschild Bartnik mass equality under the exterior no-horizon rule", OpenRSI Physics Commons issue `#2882` for PC-11052 (accepted 2026-12-19, grade B), https://github.com/OpenRSI-Foundation/physics-commons/issues/2882 — materials at commit `0c61c1243798d3aaa396349573ea01ea52c70c9e`: https://github.com/bochencs/pc11052-schwarzschild-bartnik-mass-exterior-no-horizon/tree/0c61c1243798d3aaa396349573ea01ea52c70c9e — archive: https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-011052/i2882
